//! High-precision 1D NMR peak picking, integration, first-order multiplet/J-coupling
//! analysis, and journal experimental text generation (`ACS`, `Nature`, `RSC`).
//!
//! Peak positions use 3-point parabolic sub-bin interpolation in full `f64` Hz precision
//! (`hz_unrounded`) before any J-coupling calculation so scalar couplings are never corrupted
//! by premature `0.001 ppm` rounding.

use serde::{Deserialize, Serialize};

use crate::phase::is_phase_edited_pulprog;
use crate::reference::{Solvent, parse_solvent, stride4_mad_sigma};

/// Deterministic finite upper bound applied to signal-to-noise ratios (`snr`) when the
/// estimated baseline noise `sigma` vanishes on noiseless synthetic or quantized spectra,
/// guaranteeing JSON-serializable finite floats (`serde_json` never emits `null`).
pub const MAX_FINITE_SNR: f64 = 1.0e9;

/// A picked 1D NMR peak with full-precision sub-bin frequency in both `ppm` and unrounded `Hz`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Peak1D {
    /// Nearest discrete spectrum bin index.
    pub index: usize,
    /// Sub-bin parabolically interpolated chemical shift (ppm).
    pub ppm: f64,
    /// Full-precision unrounded frequency (`ppm * sf_mhz`, Hz) used for J-coupling math.
    pub hz_unrounded: f64,
    /// Peak height (intensity).
    pub intensity: f64,
    /// Peak signal-to-noise ratio (`intensity / sigma`).
    pub snr: f64,
}

/// An integrated chemical-shift region `[k_start..=k_end]`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct IntegralRegion1D {
    /// Leftmost (highest-ppm) inclusive bin index.
    pub k_start: usize,
    /// Rightmost (lowest-ppm) inclusive bin index.
    pub k_end: usize,
    /// High-ppm boundary (`ppm_at(k_start)`).
    pub ppm_high: f64,
    /// Low-ppm boundary (`ppm_at(k_end)`).
    pub ppm_low: f64,
    /// Trapezoidal area in `intensity * ppm` units (invariant to zero-fill size).
    pub raw_area: f64,
    /// Calibrated proton count (when normalized against a reference region or total H count).
    pub normalized_h: Option<f64>,
}

/// A clustered and classified 1D NMR multiplet with extracted first-order `J` couplings.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Multiplet1D {
    /// Sequential multiplet identifier (`"M1"`, `"M2"`, ...).
    pub id: String,
    /// Leftmost (highest-ppm) inclusive integration bin index.
    pub k_start: usize,
    /// Rightmost (lowest-ppm) inclusive integration bin index.
    pub k_end: usize,
    /// Center chemical shift (ppm).
    pub ppm_center: f64,
    /// High-ppm bound (ppm).
    pub ppm_high: f64,
    /// Low-ppm bound (ppm).
    pub ppm_low: f64,
    /// Raw trapezoidal integral area (`intensity * ppm`).
    pub raw_area: f64,
    /// Normalized proton count when calibrated.
    pub normalized_h: Option<f64>,
    /// Unrounded constituent line frequencies (Hz), sorted descending (high-ppm to low-ppm).
    pub lines_hz: Vec<f64>,
    /// First-order multiplicity label (`s`, `d`, `t`, `q`, `dd`, `p`, `dt`, `td`, `sext`, `sept`, `m`).
    pub multiplicity: String,
    /// Extracted scalar coupling constants (Hz), sorted descending.
    pub j_hz: Vec<f64>,
}

/// Configuration for 1D peak picking, solvent exclusion, multiplet clustering, and integration.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MultipletConfig {
    /// Minimum peak signal-to-noise ratio (`|intensity| / sigma`).
    pub snr_threshold: f64,
    /// Minimum peak height as a fraction of the tallest non-excluded analyte peak.
    pub min_rel_height: f64,
    /// Maximum spacing (Hz) between adjacent lines in the same multiplet cluster.
    pub max_cluster_hz: f64,
    /// Tolerance (Hz) for matching equal spacings in first-order multiplet classification.
    pub j_tolerance_hz: f64,
    /// Exclude standard internal reference (DSS/TMS) and residual solvent/water windows.
    pub exclude_solvent_and_ref: bool,
    /// Optional known total number of protons for automatic integral calibration.
    pub expected_total_h: Option<f64>,
    /// Optional observed nucleus (e.g. `"1H"`, `"13C"`). When `None`, defaults to `1H` behavior.
    #[serde(default)]
    pub nucleus: Option<String>,
    /// Optional pulse program name (e.g. `"zg30"`, `"dept135"`, `"apt"`, `"jmod"`).
    #[serde(default)]
    pub pulprog: Option<String>,
}

impl Default for MultipletConfig {
    fn default() -> Self {
        Self {
            snr_threshold: 10.0,
            min_rel_height: 0.02,
            max_cluster_hz: 18.5,
            j_tolerance_hz: 0.6,
            exclude_solvent_and_ref: true,
            expected_total_h: None,
            nucleus: None,
            pulprog: None,
        }
    }
}

impl MultipletConfig {
    /// Build a nucleus- and pulse-program-aware [`MultipletConfig`].
    ///
    /// For `13C` experiments, disables proton multiplet clustering (`max_cluster_hz = 0.0`)
    /// and selects `13C` solvent exclusion windows. For phase-edited pulse programs
    /// (`DEPT`, `APT`, `JMOD`), enables bipolar peak picking so inverted `CH2` peaks are
    /// detected alongside positive `CH`/`CH3` resonances.
    #[must_use]
    pub fn for_experiment(nucleus: &str, pulprog: &str) -> Self {
        let nuc_clean = nucleus.trim().trim_matches(['<', '>']);
        let pp_clean = pulprog.trim().trim_matches(['<', '>']);
        let mut cfg = Self {
            nucleus: (!nuc_clean.is_empty()).then(|| nuc_clean.to_string()),
            pulprog: (!pp_clean.is_empty()).then(|| pp_clean.to_string()),
            ..Self::default()
        };
        if is_c13_nucleus(cfg.nucleus.as_deref()) {
            cfg.max_cluster_hz = 0.0;
            cfg.snr_threshold = 6.0;
        } else if is_phase_edited_peak_picking(cfg.pulprog.as_deref()) {
            cfg.snr_threshold = 6.0;
        }
        cfg
    }
}

fn is_c13_nucleus(nucleus: Option<&str>) -> bool {
    let Some(raw) = nucleus else {
        return false;
    };
    let n = raw.trim().trim_matches(['<', '>']).to_ascii_lowercase();
    n == "c" || n.contains("13c") || n.contains("c13")
}

fn is_h1_or_unspecified_nucleus(nucleus: Option<&str>) -> bool {
    let Some(raw) = nucleus else {
        return true;
    };
    let n = raw.trim().trim_matches(['<', '>']).to_ascii_lowercase();
    n.is_empty() || n == "h" || n.contains("1h") || n.contains("h1")
}

fn is_phase_edited_peak_picking(pulprog: Option<&str>) -> bool {
    let Some(raw) = pulprog else {
        return false;
    };
    is_phase_edited_pulprog(raw)
}

/// Target journal formatting convention for experimental NMR text.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ExperimentalStyle {
    /// American Chemical Society (`1H NMR (500 MHz, D2O) δ ...`).
    #[default]
    Acs,
    /// Nature Portfolio (`1H NMR (500 MHz, D2O): δ ...`).
    Nature,
    /// Royal Society of Chemistry (`δH (500 MHz, D2O) ...`).
    Rsc,
}

/// Input parameters for formatting a journal-ready 1D NMR experimental paragraph.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ExperimentalFormatInput {
    /// Observed nucleus (e.g. `"1H"`, `"13C"`).
    pub nucleus: String,
    /// Spectrometer observe frequency (MHz, e.g. `499.84`).
    pub spectrometer_mhz: f64,
    /// Solvent name displayed in the experimental line (e.g. `"D2O"`, `"CDCl3"`).
    pub solvent: String,
    /// Analyzed multiplets (or 13C peaks).
    pub multiplets: Vec<Multiplet1D>,
    /// Target journal style.
    pub style: ExperimentalStyle,
}

/// Return inclusive `(low_ppm, high_ppm)` `1H` exclusion windows for internal references
/// (DSS/TMS) and residual solvent/water signals.
///
/// For nucleus-aware exclusion (e.g. `13C` solvent windows), use
/// [`solvent_exclusion_windows_for_nucleus`].
#[must_use]
pub fn solvent_exclusion_windows(solvent: &str) -> Vec<(f64, f64)> {
    solvent_exclusion_windows_for_nucleus(solvent, Some("1H"))
}

/// Return nucleus-aware inclusive `(low_ppm, high_ppm)` exclusion windows for internal
/// references (DSS/TMS) and residual solvent/water signals.
///
/// * When `nucleus` is `13C` (case-insensitive contains `"13c"` or `"c13"`), returns `13C`
///   solvent windows (never `1H` windows such as `CDCl3` `7.21..=7.31`).
/// * When `nucleus` is `None` or `1H`, returns `1H` solvent/water windows.
/// * For other heteronuclei (`19F`, `31P`, `15N`, etc.), returns an empty vector so `1H`/`13C`
///   windows are never misapplied.
#[must_use]
pub fn solvent_exclusion_windows_for_nucleus(
    solvent: &str,
    nucleus: Option<&str>,
) -> Vec<(f64, f64)> {
    if is_c13_nucleus(nucleus) {
        let mut windows = vec![(-0.5, 0.5)]; // TMS / DSS 13C reference
        if let Some(sv) = parse_solvent(solvent) {
            match sv {
                Solvent::CdCl3 => windows.push((76.5, 77.8)),
                Solvent::DmsoD6 => windows.push((38.8, 40.3)),
                Solvent::Cd3Od => windows.push((48.2, 49.8)),
                Solvent::D2O => {}
                Solvent::AcetoneD6 => {
                    windows.push((29.2, 30.5));
                    windows.push((205.5, 207.2));
                }
                Solvent::C6D6 => windows.push((127.4, 128.7)),
                Solvent::Cd2Cl2 => windows.push((53.1, 54.6)),
                Solvent::Cd3Cn => {
                    windows.push((0.65, 2.0));
                    windows.push((117.5, 119.0));
                }
                Solvent::ThfD8 => {
                    windows.push((66.5, 67.9));
                    windows.push((24.6, 26.0));
                }
                Solvent::DmfD7 => {
                    windows.push((162.4, 163.9));
                    windows.push((34.1, 35.7));
                    windows.push((29.0, 30.5));
                }
                Solvent::TolueneD8 => {
                    windows.push((19.7, 21.2));
                    windows.push((136.9, 138.1));
                    windows.push((127.3, 129.5));
                    windows.push((124.5, 125.8));
                }
                Solvent::PyridineD5 => {
                    windows.push((149.6, 151.1));
                    windows.push((135.2, 136.6));
                    windows.push((123.1, 124.6));
                }
            }
        }
        return windows;
    }

    if !is_h1_or_unspecified_nucleus(nucleus) {
        return Vec::new();
    }

    let mut windows = vec![(-0.12, 0.12)]; // DSS / TMS reference
    if let Some(sv) = parse_solvent(solvent) {
        match sv {
            Solvent::D2O => windows.push((4.55, 4.95)),
            Solvent::CdCl3 => windows.push((7.21, 7.31)),
            Solvent::DmsoD6 => {
                windows.push((2.46, 2.54));
                windows.push((3.28, 3.38));
            }
            Solvent::Cd3Od => {
                windows.push((3.26, 3.36));
                windows.push((4.78, 4.95));
            }
            Solvent::AcetoneD6 => windows.push((2.00, 2.10)),
            Solvent::C6D6 => windows.push((7.11, 7.21)),
            Solvent::Cd2Cl2 => windows.push((5.27, 5.37)),
            Solvent::Cd3Cn => windows.push((1.90, 1.98)),
            Solvent::ThfD8 => {
                windows.push((3.53, 3.63));
                windows.push((1.67, 1.78));
            }
            Solvent::DmfD7 => {
                windows.push((7.98, 8.08));
                windows.push((2.87, 2.97));
                windows.push((2.70, 2.80));
            }
            Solvent::TolueneD8 => {
                windows.push((2.03, 2.13));
                windows.push((6.92, 7.15));
            }
            Solvent::PyridineD5 => {
                windows.push((8.68, 8.80));
                windows.push((7.52, 7.64));
                windows.push((7.16, 7.28));
            }
        }
    }
    windows
}

fn is_in_windows(ppm: f64, windows: &[(f64, f64)]) -> bool {
    windows.iter().any(|&(lo, hi)| ppm >= lo && ppm <= hi)
}

/// 3-point parabolic interpolation around local extremum `idx` (maximum if `!inverted`, minimum
/// if `inverted`), returning `(sub_idx, signed_peak_val)`. Rejects non-finite neighbors so
/// `NaN`/`Inf` never leaks out.
fn parabolic_peak(spec: &[f64], idx: usize, inverted: bool) -> Option<(f64, f64)> {
    if spec.is_empty() || idx >= spec.len() {
        return None;
    }
    let y1 = spec[idx];
    if !y1.is_finite() {
        return None;
    }
    if idx == 0 || idx + 1 >= spec.len() {
        return Some((idx as f64, y1));
    }
    let y0 = spec[idx - 1];
    let y2 = spec[idx + 1];
    if !y0.is_finite() || !y2.is_finite() {
        return None;
    }
    let denom = y0 - 2.0 * y1 + y2;
    if !denom.is_finite() || denom.abs() < 1e-30 {
        return Some((idx as f64, y1));
    }
    let raw_delta = 0.5 * (y0 - y2) / denom;
    if !raw_delta.is_finite() {
        return Some((idx as f64, y1));
    }
    let delta = raw_delta.clamp(-0.5, 0.5);
    let y_interp = y1 - 0.25 * (y0 - y2) * delta;
    let peak_val = if y_interp.is_finite() {
        if inverted { y_interp.min(y1) } else { y_interp.max(y1) }
    } else {
        y1
    };
    let sub_idx = idx as f64 + delta;
    (sub_idx.is_finite() && peak_val.is_finite()).then_some((sub_idx, peak_val))
}

/// Local topographic prominence of peak `k` (or inverted trough when `inverted` is `true`)
/// within `radius` bins on each side (stopping at any strictly taller same-sign neighbor so
/// adjacent multiplet lines remain distinct while tiny noise wiggles on Lorentzian skirts are
/// rejected).
fn local_prominence(spec: &[f64], k: usize, radius: usize, inverted: bool) -> f64 {
    let sign = if inverted { -1.0 } else { 1.0 };
    let v = sign * spec[k];
    if !v.is_finite() {
        return 0.0;
    }
    let n = spec.len();

    let mut left_min = v;
    let l_lim = k.saturating_sub(radius);
    for j in (l_lim..k).rev() {
        let raw = spec[j];
        if !raw.is_finite() {
            break;
        }
        let s = sign * raw;
        if s > v {
            break;
        }
        if s < left_min {
            left_min = s;
        }
    }

    let mut right_min = v;
    let r_lim = (k + radius).min(n - 1);
    for &raw in &spec[(k + 1)..=r_lim] {
        if !raw.is_finite() {
            break;
        }
        let s = sign * raw;
        if s > v {
            break;
        }
        if s < right_min {
            right_min = s;
        }
    }

    let ref_valley = left_min.max(right_min).max(0.0);
    (v - ref_valley).max(0.0)
}

/// Pick peaks on a Bruker-ordered real 1D spectrum (`index 0 = offset_ppm`, decreasing linearly
/// by `sw_hz / (sf_mhz * N)` per bin) with 3-point parabolic sub-bin interpolation in unrounded
/// `Hz`.
///
/// Respects nucleus-aware solvent exclusion (`cfg.nucleus`) and, for phase-edited pulse
/// programs (`DEPT`, `APT`, `JMOD` via `cfg.pulprog`), picks both positive (`CH`/`CH3`) and
/// negative (`CH2`) peaks using `|v|` against noise sigma while preserving signed intensity.
#[must_use]
pub fn pick_peaks_1d(
    spec: &[f64],
    offset_ppm: f64,
    sw_hz: f64,
    sf_mhz: f64,
    solvent: &str,
    cfg: &MultipletConfig,
) -> Vec<Peak1D> {
    let n = spec.len();
    let sw_ppm = sw_hz / sf_mhz;
    if n < 3
        || !(sw_hz.is_finite() && sw_hz > 0.0)
        || !(sf_mhz.is_finite() && sf_mhz > 0.0)
        || !(sw_ppm.is_finite() && sw_ppm > 0.0)
        || !offset_ppm.is_finite()
    {
        return Vec::new();
    }

    let ppm_per_bin = sw_ppm / n as f64;
    let hz_per_bin = sw_hz / n as f64;
    if !(ppm_per_bin.is_finite() && ppm_per_bin > 0.0)
        || !(hz_per_bin.is_finite() && hz_per_bin > 0.0)
    {
        return Vec::new();
    }
    let ppm_of = |sub_k: f64| offset_ppm - sub_k * ppm_per_bin;

    let sigma = stride4_mad_sigma(spec);
    if !sigma.is_finite() {
        return Vec::new();
    }
    let snr_thresh = if cfg.snr_threshold.is_finite() {
        cfg.snr_threshold.max(0.0)
    } else {
        0.0
    };
    let snr_floor = if sigma > 0.0 { snr_thresh * sigma } else { 0.0 };
    let windows = if cfg.exclude_solvent_and_ref {
        solvent_exclusion_windows_for_nucleus(solvent, cfg.nucleus.as_deref())
    } else {
        Vec::new()
    };
    let phase_edited = is_phase_edited_peak_picking(cfg.pulprog.as_deref());

    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let prom_radius = (15.0 / hz_per_bin).clamp(4.0, (n / 8).max(4) as f64) as usize;

    let mut raw_peaks: Vec<Peak1D> = Vec::new();
    let mut max_analyte = 0.0_f64;

    for k in 1..(n - 1) {
        let prev = spec[k - 1];
        let v = spec[k];
        let next = spec[k + 1];
        if !prev.is_finite() || !v.is_finite() || !next.is_finite() {
            continue;
        }
        let is_pos_peak = v > 0.0 && v >= prev && v > next;
        let is_neg_peak = phase_edited && v < 0.0 && v <= prev && v < next;
        if !is_pos_peak && !is_neg_peak {
            continue;
        }
        let inverted = is_neg_peak;
        let Some((sub_k, intensity)) = parabolic_peak(spec, k, inverted) else {
            continue;
        };
        let ppm = ppm_of(sub_k);
        let hz_unrounded = ppm * sf_mhz;
        if !ppm.is_finite() || !hz_unrounded.is_finite() || !intensity.is_finite() {
            continue;
        }
        if cfg.exclude_solvent_and_ref && is_in_windows(ppm, &windows) {
            continue;
        }
        let mag = intensity.abs();
        if mag < snr_floor {
            continue;
        }
        if sigma > 0.0 {
            let prom = local_prominence(spec, k, prom_radius, inverted);
            let min_prom = (3.0 * sigma).min(0.25 * mag);
            if prom < min_prom {
                continue;
            }
        }
        if mag > max_analyte {
            max_analyte = mag;
        }
        let snr = if sigma > 0.0 {
            let ratio = mag / sigma;
            if ratio.is_finite() {
                ratio.min(MAX_FINITE_SNR)
            } else {
                MAX_FINITE_SNR
            }
        } else if mag > 0.0 {
            MAX_FINITE_SNR
        } else {
            0.0
        };
        raw_peaks.push(Peak1D {
            index: k,
            ppm,
            hz_unrounded,
            intensity,
            snr,
        });
    }

    if max_analyte <= 0.0 {
        return Vec::new();
    }
    let min_rel = if cfg.min_rel_height.is_finite() {
        cfg.min_rel_height.max(0.0)
    } else {
        0.0
    };
    let rel_floor = min_rel * max_analyte;
    let filtered: Vec<Peak1D> =
        raw_peaks.into_iter().filter(|p| p.intensity.abs() >= rel_floor).collect();

    // Suppress sub-resolution duplicate picks closer than 0.30 Hz by keeping the taller one.
    let min_sep_hz = 0.30_f64;
    let mut deduped: Vec<Peak1D> = Vec::with_capacity(filtered.len());
    for pk in filtered {
        if let Some(last) = deduped.last_mut()
            && (last.hz_unrounded - pk.hz_unrounded).abs() < min_sep_hz
        {
            if pk.intensity.abs() > last.intensity.abs() {
                *last = pk;
            }
            continue;
        }
        deduped.push(pk);
    }

    deduped
}

/// Integrate a real 1D spectrum over inclusive bin bounds `[k_start..=k_end]` using the
/// trapezoidal rule, with optional linear edge baseline tilt correction so tilted feet do not
/// bias relative integrals.
#[must_use]
pub fn integrate_region(
    spec: &[f64],
    offset_ppm: f64,
    sw_hz: f64,
    sf_mhz: f64,
    k_start: usize,
    k_end: usize,
    edge_baseline_correct: bool,
) -> IntegralRegion1D {
    let n = spec.len();
    let sw_ppm = sw_hz / sf_mhz;
    if n == 0
        || !offset_ppm.is_finite()
        || !(sw_hz.is_finite() && sw_hz > 0.0)
        || !(sf_mhz.is_finite() && sf_mhz > 0.0)
        || !(sw_ppm.is_finite() && sw_ppm > 0.0)
    {
        return IntegralRegion1D {
            k_start: 0,
            k_end: 0,
            ppm_high: 0.0,
            ppm_low: 0.0,
            raw_area: 0.0,
            normalized_h: None,
        };
    }
    let lo = k_start.min(k_end).min(n - 1);
    let hi = k_start.max(k_end).min(n - 1);
    let ppm_per_bin = sw_ppm / n as f64;
    let ppm_high = offset_ppm - lo as f64 * ppm_per_bin;
    let ppm_low = offset_ppm - hi as f64 * ppm_per_bin;
    let ppm_high = if ppm_high.is_finite() { ppm_high } else { 0.0 };
    let ppm_low = if ppm_low.is_finite() { ppm_low } else { 0.0 };

    if lo == hi {
        return IntegralRegion1D {
            k_start: lo,
            k_end: hi,
            ppm_high,
            ppm_low,
            raw_area: 0.0,
            normalized_h: None,
        };
    }

    let y_lo = if spec[lo].is_finite() { spec[lo] } else { 0.0 };
    let y_hi = if spec[hi].is_finite() { spec[hi] } else { 0.0 };
    let mut sum = 0.5 * (y_lo + y_hi);
    for &v in &spec[(lo + 1)..hi] {
        if v.is_finite() {
            sum += v;
        }
    }
    if edge_baseline_correct {
        let span = (hi - lo) as f64;
        sum -= 0.5 * (y_lo + y_hi) * span;
    }

    let raw_area = sum * ppm_per_bin;
    IntegralRegion1D {
        k_start: lo,
        k_end: hi,
        ppm_high,
        ppm_low,
        raw_area: if raw_area.is_finite() { raw_area } else { 0.0 },
        normalized_h: None,
    }
}

/// Calibrate a slice of [`IntegralRegion1D`] entries so `regions[ref_idx]` integrates to `ref_h`.
///
/// Rejects non-finite or non-positive `ref_h` / `ref_area` and never emits negative, `Inf`, or
/// `NaN` proton counts.
pub fn calibrate_integrals(regions: &mut [IntegralRegion1D], ref_idx: usize, ref_h: f64) {
    if ref_idx >= regions.len() || !(ref_h.is_finite() && ref_h > 0.0) {
        return;
    }
    let ref_area = regions[ref_idx].raw_area;
    if !(ref_area.is_finite() && ref_area > 1e-30) {
        return;
    }
    let scale = ref_h / ref_area;
    if !(scale.is_finite() && scale > 0.0) {
        return;
    }
    for r in regions.iter_mut() {
        if !r.raw_area.is_finite() {
            r.normalized_h = None;
            continue;
        }
        let scaled = r.raw_area * scale;
        if scaled.is_finite() && scaled >= 0.0 {
            r.normalized_h = Some(scaled);
        } else {
            r.normalized_h = None;
        }
    }
}

/// Classify a sorted (descending Hz) multiplet cluster into `(multiplicity, j_hz)`.
fn classify_multiplet(lines_hz: &[f64], heights: &[f64], j_tol: f64) -> (String, Vec<f64>) {
    let m = lines_hz.len();
    if m == 0 {
        return ("m".to_string(), Vec::new());
    }
    if m == 1 {
        return ("s".to_string(), Vec::new());
    }

    let d: Vec<f64> = lines_hz.windows(2).map(|w| (w[0] - w[1]).abs()).collect();
    let max_h = heights.iter().copied().fold(0.0_f64, f64::max).max(1e-30);
    let min_h = heights.iter().copied().fold(f64::INFINITY, f64::min);

    let all_spacings_equal = |spacings: &[f64]| -> bool {
        let mn = spacings.iter().copied().fold(f64::INFINITY, f64::min);
        let mx = spacings.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        (mx - mn) <= j_tol
    };

    match m {
        2 => {
            if d[0] <= 18.5 && min_h / max_h >= 0.35 {
                ("d".to_string(), vec![d[0]])
            } else {
                ("m".to_string(), Vec::new())
            }
        }
        3 => {
            let equal = (d[0] - d[1]).abs() <= j_tol;
            // Approx 1:2:1 triplet (center taller than both wings; generous bounds for
            // AA'BB' magnetic inequivalence, roofing, and shimming).
            let shape_ok = heights[1] > heights[0]
                && heights[1] > heights[2]
                && (heights[0] / heights[1]) >= 0.22
                && (heights[2] / heights[1]) >= 0.22
                && (heights[0] / heights[1]) <= 0.92
                && (heights[2] / heights[1]) <= 0.92;
            if equal && shape_ok {
                ("t".to_string(), vec![0.5 * (d[0] + d[1])])
            } else {
                ("m".to_string(), Vec::new())
            }
        }
        4 => {
            // 1. Check quartet (q): 3 equal spacings & 1:3:3:1 inner > outer
            let eq3 = all_spacings_equal(&d);
            let q_shape = heights[1] > heights[0] * 1.4
                && heights[2] > heights[3] * 1.4
                && (heights[0] / heights[1]) >= 0.12
                && (heights[3] / heights[2]) >= 0.12
                && (heights[1].min(heights[2]) / heights[1].max(heights[2])) >= 0.50;
            if eq3 && q_shape {
                let j = (d[0] + d[1] + d[2]) / 3.0;
                return ("q".to_string(), vec![j]);
            }

            // 2. Check doublet of doublets (dd): d12 ≈ d34 and d13 ≈ d24, roughly 1:1:1:1
            let d12 = d[0];
            let d34 = d[2];
            let d13 = (lines_hz[0] - lines_hz[2]).abs();
            let d24 = (lines_hz[1] - lines_hz[3]).abs();
            if (d12 - d34).abs() <= j_tol
                && (d13 - d24).abs() <= j_tol
                && min_h / max_h >= 0.25
            {
                let mut j_big = 0.5 * (d13 + d24);
                let mut j_small = 0.5 * (d12 + d34);
                if j_small > j_big {
                    std::mem::swap(&mut j_big, &mut j_small);
                }
                if (j_big - j_small).abs() > j_tol {
                    return ("dd".to_string(), vec![j_big, j_small]);
                }
            }
            ("m".to_string(), Vec::new())
        }
        5 => {
            // Quintet (p): 4 equal spacings & approx 1:4:6:4:1 bell profile
            let eq4 = all_spacings_equal(&d);
            let bell = heights[1] > heights[0] * 1.3
                && heights[3] > heights[4] * 1.3
                && heights[2] >= heights[1] * 0.90
                && heights[2] >= heights[3] * 0.90
                && heights[2] > heights[0] * 2.0
                && heights[2] > heights[4] * 2.0;
            if eq4 && bell {
                let j = d.iter().sum::<f64>() / 4.0;
                ("p".to_string(), vec![j])
            } else {
                ("m".to_string(), Vec::new())
            }
        }
        6 => {
            // 1. Check sextet (sext): 5 equal spacings & 1:5:10:10:5:1 bell profile
            if all_spacings_equal(&d)
                && heights[1] > heights[0] * 1.5
                && heights[4] > heights[5] * 1.5
                && heights[2] > heights[1] * 1.2
                && heights[3] > heights[4] * 1.2
            {
                let j = d.iter().sum::<f64>() / 5.0;
                return ("sext".to_string(), vec![j]);
            }

            // 2. Check td (J_t > J_d): lines = {-Jt-Jd/2, -Jt+Jd/2, -Jd/2, +Jd/2, +Jt-Jd/2, +Jt+Jd/2}
            //    Spacings: d[0] ≈ d[2] ≈ d[4] = J_d, and (l0-l2) ≈ (l1-l3) ≈ (l2-l4) ≈ (l3-l5) = J_t
            //    Heights: 1:1:2:2:1:1 (middle pair taller than outer pairs).
            let td_d = [d[0], d[2], d[4]];
            let td_t = [
                (lines_hz[0] - lines_hz[2]).abs(),
                (lines_hz[1] - lines_hz[3]).abs(),
                (lines_hz[2] - lines_hz[4]).abs(),
                (lines_hz[3] - lines_hz[5]).abs(),
            ];
            let td_shape = heights[2] > heights[0] * 1.2
                && heights[2] > heights[4] * 1.2
                && heights[3] > heights[1] * 1.2
                && heights[3] > heights[5] * 1.2;
            if all_spacings_equal(&td_d) && all_spacings_equal(&td_t) && td_shape {
                let jt = td_t.iter().sum::<f64>() / 4.0;
                let jd = td_d.iter().sum::<f64>() / 3.0;
                if jt > jd + j_tol {
                    return ("td".to_string(), vec![jt, jd]);
                }
            }

            // 3. Check non-overlapping dt (J_d > 2 * J_t): two 1:2:1 triplets
            //    d[0] ≈ d[1] ≈ d[3] ≈ d[4] = J_t; (l0-l3) ≈ (l1-l4) ≈ (l2-l5) = J_d
            //    Heights: 1:2:1:1:2:1 (h[1] and h[4] are the triplet centers).
            let dt_nonov_t = [d[0], d[1], d[3], d[4]];
            let dt_nonov_d = [
                (lines_hz[0] - lines_hz[3]).abs(),
                (lines_hz[1] - lines_hz[4]).abs(),
                (lines_hz[2] - lines_hz[5]).abs(),
            ];
            let dt_shape = heights[1] > heights[0] * 1.2
                && heights[1] > heights[2] * 1.2
                && heights[4] > heights[3] * 1.2
                && heights[4] > heights[5] * 1.2;
            if all_spacings_equal(&dt_nonov_t) && all_spacings_equal(&dt_nonov_d) && dt_shape {
                let jd = dt_nonov_d.iter().sum::<f64>() / 3.0;
                let jt = dt_nonov_t.iter().sum::<f64>() / 4.0;
                if jd > jt + j_tol {
                    return ("dt".to_string(), vec![jd, jt]);
                }
            }

            // 4. Check overlapping dt (J_t < J_d < 2 * J_t):
            //    Ordered lines: {-Jd/2-Jt, -Jd/2, +Jd/2-Jt, -Jd/2+Jt, +Jd/2, +Jd/2+Jt}
            //    Triplet 1 = {l0, l1, l3} (spacing J_t), Triplet 2 = {l2, l4, l5} (spacing J_t),
            //    Doublet pairs = (l0, l2), (l1, l4), (l3, l5) (spacing J_d).
            //    Heights: 1:2:1:1:2:1 (h[1] and h[4] are the triplet centers).
            let dt_ov_t = [
                (lines_hz[0] - lines_hz[1]).abs(),
                (lines_hz[1] - lines_hz[3]).abs(),
                (lines_hz[2] - lines_hz[4]).abs(),
                (lines_hz[4] - lines_hz[5]).abs(),
            ];
            let dt_ov_d = [
                (lines_hz[0] - lines_hz[2]).abs(),
                (lines_hz[1] - lines_hz[4]).abs(),
                (lines_hz[3] - lines_hz[5]).abs(),
            ];
            let dt_ov_shape = heights[1] > heights[0] * 1.2
                && heights[1] > heights[3] * 1.2
                && heights[4] > heights[2] * 1.2
                && heights[4] > heights[5] * 1.2;
            if all_spacings_equal(&dt_ov_t) && all_spacings_equal(&dt_ov_d) && dt_ov_shape {
                let jd = dt_ov_d.iter().sum::<f64>() / 3.0;
                let jt = dt_ov_t.iter().sum::<f64>() / 4.0;
                if jd > jt + j_tol {
                    return ("dt".to_string(), vec![jd, jt]);
                }
            }

            ("m".to_string(), Vec::new())
        }
        7 => {
            if all_spacings_equal(&d)
                && heights[3] > heights[0] * 3.0
                && heights[3] > heights[6] * 3.0
                && heights[2] > heights[1]
                && heights[4] > heights[5]
            {
                let j = d.iter().sum::<f64>() / 6.0;
                ("sept".to_string(), vec![j])
            } else if let Some(res) = try_second_order_binomial_lattice(lines_hz, heights, j_tol) {
                res
            } else {
                ("m".to_string(), Vec::new())
            }
        }
        _ => try_second_order_binomial_lattice(lines_hz, heights, j_tol)
            .unwrap_or_else(|| ("m".to_string(), Vec::new())),
    }
}

/// Detect a pseudo-first-order symmetric binomial multiplet (`p` quintet or `t` triplet) when
/// magnetic inequivalence (e.g. `AA'X4` in 1,3-diaminopropane) splits an inner transition into
/// subordinate symmetric sub-lines flanking the main lattice positions.
fn try_second_order_binomial_lattice(
    lines_hz: &[f64],
    heights: &[f64],
    j_tol: f64,
) -> Option<(String, Vec<f64>)> {
    let m = lines_hz.len();
    if !(5..=9).contains(&m) {
        return None;
    }
    let span = (lines_hz[0] - lines_hz[m - 1]).abs();

    for &(k_lines, label) in &[(5usize, "p"), (3usize, "t")] {
        if m <= k_lines {
            continue;
        }
        let j_est = span / (k_lines - 1) as f64;
        if !(1.5..=20.0).contains(&j_est) {
            continue;
        }
        let mut matched: Vec<usize> = Vec::with_capacity(k_lines);
        let mut ok = true;
        for r in 0..k_lines {
            let target = lines_hz[0] - r as f64 * j_est;
            let best = lines_hz
                .iter()
                .enumerate()
                .min_by(|(_, a), (_, b)| (*a - target).abs().total_cmp(&(*b - target).abs()));
            if let Some((idx, &hz)) = best
                && (hz - target).abs() <= j_tol
                && !matched.contains(&idx)
            {
                matched.push(idx);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }

        // Every unmatched line must be a subordinate inner sub-line closely flanking one of
        // the matched lattice lines (strictly interior and <= 65% of the parent line height).
        let mut extras_ok = true;
        for u in 0..m {
            if matched.contains(&u) {
                continue;
            }
            if u == 0 || u == m - 1 {
                extras_ok = false;
                break;
            }
            let nearest = matched
                .iter()
                .copied()
                .min_by(|&a, &b| {
                    (lines_hz[a] - lines_hz[u])
                        .abs()
                        .total_cmp(&(lines_hz[b] - lines_hz[u]).abs())
                })?;
            let dist = (lines_hz[nearest] - lines_hz[u]).abs();
            if dist > 0.42 * j_est || heights[u] > 0.65 * heights[nearest] {
                extras_ok = false;
                break;
            }
        }
        if !extras_ok {
            continue;
        }

        let mh: Vec<f64> = matched.iter().map(|&i| heights[i]).collect();
        let shape_ok = match k_lines {
            5 => {
                mh[1] > mh[0] * 1.3
                    && mh[3] > mh[4] * 1.3
                    && mh[2] >= mh[1] * 0.90
                    && mh[2] >= mh[3] * 0.90
                    && mh[2] > mh[0] * 2.0
                    && mh[2] > mh[4] * 2.0
            }
            3 => {
                mh[1] > mh[0]
                    && mh[1] > mh[2]
                    && (mh[0] / mh[1]) >= 0.22
                    && (mh[2] / mh[1]) >= 0.22
            }
            _ => false,
        };
        if shape_ok {
            return Some((label.to_string(), vec![j_est]));
        }
    }
    None
}

/// Find valley-bounded integration indices `(k_start, k_end)` for a cluster of peaks, never
/// crossing the hard valley limits `(hard_left, hard_right)` separating neighboring clusters.
fn find_cluster_bounds(
    spec: &[f64],
    cluster: &[Peak1D],
    hard_left: usize,
    hard_right: usize,
    hz_per_bin: f64,
    sigma: f64,
) -> (usize, usize) {
    let n = spec.len();
    let k_first = cluster.first().map_or(0, |p| p.index);
    let k_last = cluster.last().map_or(0, |p| p.index);
    let inverted = cluster.first().is_some_and(|p| p.intensity < 0.0);
    let sign = if inverted { -1.0 } else { 1.0 };
    let max_h = cluster.iter().map(|p| p.intensity.abs()).fold(0.0_f64, f64::max);
    let foot_thresh = (3.0 * sigma.max(0.0)).max(0.015 * max_h);

    let span_hz = (cluster.first().map_or(0.0, |p| p.hz_unrounded)
        - cluster.last().map_or(0.0, |p| p.hz_unrounded))
    .abs();
    let max_wing_hz = (span_hz * 1.5).clamp(18.0, 45.0);
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let max_wing_bins = (max_wing_hz / hz_per_bin.max(1e-9)).ceil().max(4.0) as usize;

    let left_stop = hard_left.max(k_first.saturating_sub(max_wing_bins));
    let mut k_start = k_first;
    let mut min_seen = sign * spec[k_first];
    while k_start > left_stop {
        let next = k_start - 1;
        let raw = spec[next];
        if !raw.is_finite() {
            break;
        }
        let v = sign * raw;
        if v <= foot_thresh {
            k_start = next;
            break;
        }
        if v < min_seen {
            min_seen = v;
        } else if v > min_seen + (2.5 * sigma.max(0.0)).max(0.02 * max_h) {
            break;
        }
        k_start = next;
    }

    let right_stop = hard_right.min((k_last + max_wing_bins).min(n - 1));
    let mut k_end = k_last;
    let mut min_seen_r = sign * spec[k_last];
    while k_end < right_stop {
        let next = k_end + 1;
        let raw = spec[next];
        if !raw.is_finite() {
            break;
        }
        let v = sign * raw;
        if v <= foot_thresh {
            k_end = next;
            break;
        }
        if v < min_seen_r {
            min_seen_r = v;
        } else if v > min_seen_r + (2.5 * sigma.max(0.0)).max(0.02 * max_h) {
            break;
        }
        k_end = next;
    }

    (k_start, k_end)
}

/// Pick peaks, group them into valley-bounded multiplets, integrate each multiplet, classify
/// first-order multiplicities and extract `J` couplings from unrounded Hz line positions.
///
/// Nucleus- and pulse-program-aware:
/// * For `13C` (`cfg.nucleus`), disables proton multiplet clustering, leaves `normalized_h = None`
///   and `j_hz = vec![]`, and applies `13C` solvent exclusion windows.
/// * For phase-edited pulse programs (`DEPT`, `APT`, `JMOD` via `cfg.pulprog`), detects both
///   positive (`CH`/`CH3`) and negative (`CH2`) peaks, labeling inverted `13C` signals as
///   `"CH2 (inv)"` (and inverted `1H` signals with `" (neg)"`).
#[must_use]
pub fn analyze_multiplets(
    spec: &[f64],
    offset_ppm: f64,
    sw_hz: f64,
    sf_mhz: f64,
    solvent: &str,
    cfg: &MultipletConfig,
) -> Vec<Multiplet1D> {
    let peaks = pick_peaks_1d(spec, offset_ppm, sw_hz, sf_mhz, solvent, cfg);
    if peaks.is_empty() {
        return Vec::new();
    }

    let n = spec.len();
    let hz_per_bin = sw_hz / n as f64;
    let sigma = stride4_mad_sigma(spec).max(0.0);
    let is_c13 = is_c13_nucleus(cfg.nucleus.as_deref());
    let phase_edited = is_phase_edited_peak_picking(cfg.pulprog.as_deref());
    let max_cluster_hz = if is_c13 || !cfg.max_cluster_hz.is_finite() {
        0.0
    } else {
        cfg.max_cluster_hz.max(0.0)
    };

    // Group adjacent peaks within `max_cluster_hz` (disabled for 13C so adjacent resonances
    // are never merged into bogus doublets, and never merging opposite-polarity peaks).
    let mut clusters: Vec<Vec<Peak1D>> = Vec::new();
    if max_cluster_hz <= 0.0 {
        for pk in peaks {
            clusters.push(vec![pk]);
        }
    } else {
        let mut current: Vec<Peak1D> = vec![peaks[0].clone()];
        for pk in peaks.into_iter().skip(1) {
            let (prev_hz, prev_neg) = current
                .last()
                .map_or((pk.hz_unrounded, pk.intensity < 0.0), |p| (p.hz_unrounded, p.intensity < 0.0));
            let same_polarity = !phase_edited || (prev_neg == (pk.intensity < 0.0));
            if same_polarity && (prev_hz - pk.hz_unrounded).abs() <= max_cluster_hz {
                current.push(pk);
            } else {
                clusters.push(current);
                current = vec![pk];
            }
        }
        clusters.push(current);
    }

    // Precompute hard valley indices separating adjacent clusters.
    let mut valleys: Vec<usize> = Vec::with_capacity(clusters.len().saturating_sub(1));
    for pair in clusters.windows(2) {
        let a = pair[0].last().map_or(0, |p| p.index);
        let b = pair[1].first().map_or(n - 1, |p| p.index);
        let mut best_k = a;
        let mut best_v = f64::INFINITY;
        for (k, &v) in spec.iter().enumerate().take(b + 1).skip(a) {
            if !v.is_finite() {
                continue;
            }
            let metric = if phase_edited { v.abs() } else { v };
            if metric < best_v {
                best_v = metric;
                best_k = k;
            }
        }
        valleys.push(best_k);
    }

    let mut out: Vec<Multiplet1D> = Vec::with_capacity(clusters.len());
    for (ci, cluster) in clusters.iter().enumerate() {
        let hard_left = if ci == 0 { 0 } else { valleys[ci - 1] };
        let hard_right = if ci + 1 == clusters.len() { n - 1 } else { valleys[ci] };
        let (k_start, k_end) =
            find_cluster_bounds(spec, cluster, hard_left, hard_right, hz_per_bin, sigma);
        let reg = integrate_region(spec, offset_ppm, sw_hz, sf_mhz, k_start, k_end, true);

        let lines_hz: Vec<f64> = cluster.iter().map(|p| p.hz_unrounded).collect();
        let is_inverted = cluster.first().is_some_and(|p| p.intensity < 0.0);

        let (multiplicity, j_hz) = if is_c13 {
            let mult = if phase_edited && is_inverted {
                "CH2 (inv)".to_string()
            } else {
                "s".to_string()
            };
            (mult, Vec::new())
        } else {
            let heights: Vec<f64> = cluster.iter().map(|p| p.intensity.abs()).collect();
            let (mut mult, js) = classify_multiplet(&lines_hz, &heights, cfg.j_tolerance_hz);
            if phase_edited && is_inverted {
                mult = format!("{mult} (neg)");
            }
            (mult, js)
        };

        // Center ppm: midpoint of outer lines for symmetric first-order patterns (exact to
        // sub-bin precision); intensity-weighted centroid for complex `m`.
        let ppm_center = if is_c13 && !cluster.is_empty() {
            cluster[0].ppm
        } else if multiplicity != "m" && !lines_hz.is_empty() {
            0.5 * (lines_hz[0] + lines_hz[lines_hz.len() - 1]) / sf_mhz
        } else {
            let w_sum: f64 = cluster.iter().map(|p| p.intensity.abs()).sum();
            if w_sum > 0.0 {
                cluster.iter().map(|p| p.ppm * p.intensity.abs()).sum::<f64>() / w_sum
            } else {
                0.5 * (reg.ppm_high + reg.ppm_low)
            }
        };

        if !ppm_center.is_finite() {
            continue;
        }

        out.push(Multiplet1D {
            id: format!("M{}", out.len() + 1),
            k_start: reg.k_start,
            k_end: reg.k_end,
            ppm_center,
            ppm_high: reg.ppm_high,
            ppm_low: reg.ppm_low,
            raw_area: reg.raw_area,
            normalized_h: None,
            lines_hz,
            multiplicity,
            j_hz,
        });
    }

    if !is_c13
        && let Some(total_h) = cfg.expected_total_h
        && total_h.is_finite()
        && total_h > 0.0
    {
        let total_area: f64 = out
            .iter()
            .filter_map(|m| (m.raw_area.is_finite() && m.raw_area > 0.0).then_some(m.raw_area))
            .sum();
        if total_area.is_finite() && total_area > 1e-30 {
            let scale = total_h / total_area;
            if scale.is_finite() && scale > 0.0 {
                for m in &mut out {
                    let area = if m.raw_area.is_finite() { m.raw_area.max(0.0) } else { 0.0 };
                    let scaled = area * scale;
                    if scaled.is_finite() && scaled >= 0.0 {
                        m.normalized_h = Some(scaled);
                    }
                }
            }
        }
    }

    out
}

/// Severity level for 1D NMR multiplet & integration metrology diagnostics.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MultipletQcSeverity {
    /// Quantitative warning (e.g., overlapping Lorentzian wings or moderate baseline roll).
    Warning,
    /// Hard quantitative defect (e.g., negative/non-finite integral in absorption mode or severe overlap).
    Error,
}

/// Machine-readable diagnostic code for 1D NMR multiplet & integral QC checks.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MultipletQcCode {
    /// Two integration windows overlap in ppm/bin space or meet at an elevated unresolved valley saddle.
    RegionOverlap,
    /// Severe local baseline offset or linear tilt/roll beneath an integrated region.
    BaselineRoll,
    /// Non-finite, zero, or negative integral ratio in a positive-absorption 1D spectrum.
    InvalidIntegralRatio,
}

/// A single multiplet / integration QC diagnostic finding.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MultipletQcIssue {
    /// Diagnostic code (`region_overlap`, `baseline_roll`, `invalid_integral_ratio`).
    pub code: MultipletQcCode,
    /// Severity (`warning` or `error`).
    pub severity: MultipletQcSeverity,
    /// Multiplet or region IDs involved (e.g. `["M1", "M2"]` or `["M1"]`).
    pub region_ids: Vec<String>,
    /// Chemical shift bounds `[ppm_high, ppm_low]` spanned by the issue.
    pub ppm_range: [f64; 2],
    /// Finite quantitative metric (overlap width in ppm / saddle ratio, baseline tilt ratio, or integral value).
    pub metric: f64,
    /// Human-readable scientific explanation and remediation guidance.
    pub message: String,
}

/// Aggregated QC report over a set of 1D NMR multiplets or integration windows.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MultipletQcReport {
    /// Overall status: `"pass"`, `"warn"`, or `"fail"`.
    pub status: String,
    /// Number of overlapping multiplet / integration window pairs detected.
    pub overlapping_pairs: usize,
    /// Number of regions exhibiting severe local baseline roll or tilt.
    pub baseline_roll_regions: usize,
    /// Number of regions with non-finite, zero, or negative integral ratios.
    pub invalid_integral_regions: usize,
    /// Worst observed local baseline tilt / offset relative to peak amplitude (`0.0` when clean).
    pub max_baseline_tilt_ratio: f64,
    /// Worst observed inter-multiplet saddle / overlap ratio (`0.0` when well-separated).
    pub max_saddle_overlap_ratio: f64,
    /// Ordered list of QC issues.
    pub issues: Vec<MultipletQcIssue>,
}

#[derive(Debug, Clone)]
struct QcWindowEntry {
    id: String,
    k_start: usize,
    k_end: usize,
    has_explicit_bins: bool,
    ppm_high: f64,
    ppm_low: f64,
    raw_area: f64,
    normalized_h: Option<f64>,
}

fn ppm_to_clamped_bin(ppm: f64, offset_ppm: f64, sw_ppm: f64, n: usize) -> usize {
    if n <= 1 || !ppm.is_finite() || !offset_ppm.is_finite() || !(sw_ppm.is_finite() && sw_ppm > 0.0) {
        return 0;
    }
    let frac = ((offset_ppm - ppm) / sw_ppm) * (n as f64);
    if !frac.is_finite() || frac <= 0.0 {
        0
    } else if frac >= (n - 1) as f64 {
        n - 1
    } else {
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let idx = frac.round() as usize;
        idx.min(n - 1)
    }
}

fn run_qc_on_windows(
    spec: &[f64],
    offset_ppm: f64,
    sw_hz: f64,
    sf_mhz: f64,
    entries: &[QcWindowEntry],
    phase_edited: bool,
) -> MultipletQcReport {
    let n = spec.len();
    let sw_ppm = if sf_mhz.is_finite() && sf_mhz > 0.0 && sw_hz.is_finite() && sw_hz > 0.0 {
        sw_hz / sf_mhz
    } else {
        0.0
    };
    let sigma = if n >= 8 {
        let s = stride4_mad_sigma(spec);
        if s.is_finite() && s >= 0.0 { s } else { 0.0 }
    } else {
        0.0
    };

    let mut issues: Vec<MultipletQcIssue> = Vec::new();
    let mut overlapping_pairs = 0usize;
    let mut baseline_roll_regions = 0usize;
    let mut invalid_integral_regions = 0usize;
    let mut max_baseline_tilt_ratio = 0.0_f64;
    let mut max_saddle_overlap_ratio = 0.0_f64;

    // Resolve effective bin bounds for every entry so ppm-only windows still inspect `spec` baseline/saddles.
    let resolved_bins: Vec<(usize, usize)> = entries
        .iter()
        .map(|e| {
            if n == 0 {
                (0, 0)
            } else if e.has_explicit_bins && e.k_end < n && e.k_start <= e.k_end && (e.k_start > 0 || e.k_end > 0) {
                (e.k_start, e.k_end)
            } else if sw_ppm > 0.0 {
                let hi = e.ppm_high.max(e.ppm_low);
                let lo = e.ppm_high.min(e.ppm_low);
                let a = ppm_to_clamped_bin(hi, offset_ppm, sw_ppm, n);
                let b = ppm_to_clamped_bin(lo, offset_ppm, sw_ppm, n);
                (a.min(b), a.max(b))
            } else {
                (0, 0)
            }
        })
        .collect();

    // 1. Per-region integral validity & local baseline-roll / tilt inspection
    for (idx, entry) in entries.iter().enumerate() {
        let hi_ppm = if entry.ppm_high.is_finite() && entry.ppm_low.is_finite() {
            entry.ppm_high.max(entry.ppm_low)
        } else {
            0.0
        };
        let lo_ppm = if entry.ppm_high.is_finite() && entry.ppm_low.is_finite() {
            entry.ppm_high.min(entry.ppm_low)
        } else {
            0.0
        };

        let non_finite_area = !entry.raw_area.is_finite();
        let bad_norm_h = entry
            .normalized_h
            .is_some_and(|h| !h.is_finite() || (!phase_edited && h <= 0.0));
        let non_positive_absorption = !phase_edited && entry.raw_area <= 0.0;

        if non_finite_area || bad_norm_h || non_positive_absorption {
            invalid_integral_regions += 1;
            let metric = if entry.raw_area.is_finite() {
                entry.raw_area
            } else {
                0.0
            };
            issues.push(MultipletQcIssue {
                code: MultipletQcCode::InvalidIntegralRatio,
                severity: MultipletQcSeverity::Error,
                region_ids: vec![entry.id.clone()],
                ppm_range: [hi_ppm, lo_ppm],
                metric,
                message: format!(
                    "Region {} ({:.3}..{:.3} ppm) has non-positive or non-finite integral (raw_area={:?}, normalized_h={:?}); verify phase/baseline correction before stoichiometric integration.",
                    entry.id, hi_ppm, lo_ppm, entry.raw_area, entry.normalized_h
                ),
            });
        }

        if n >= 4 && sw_ppm > 0.0 {
            let (lo_k, hi_k) = resolved_bins[idx];
            if hi_k > lo_k && hi_k < n {
                let y_lo = if spec[lo_k].is_finite() { spec[lo_k] } else { 0.0 };
                let y_hi = if spec[hi_k].is_finite() { spec[hi_k] } else { 0.0 };
                let peak_amp = spec[lo_k..=hi_k]
                    .iter()
                    .copied()
                    .filter(|v| v.is_finite())
                    .map(f64::abs)
                    .fold(0.0_f64, f64::max);
                if peak_amp > 1e-30 {
                    let edge_tilt = (y_hi - y_lo).abs();
                    let edge_offset = 0.5 * (y_lo + y_hi).abs();
                    let worst_edge = edge_tilt.max(edge_offset);
                    let tilt_ratio = (worst_edge / peak_amp).min(1.0e6);
                    if tilt_ratio > max_baseline_tilt_ratio {
                        max_baseline_tilt_ratio = tilt_ratio;
                    }

                    let uncorr = integrate_region(spec, offset_ppm, sw_hz, sf_mhz, lo_k, hi_k, false).raw_area;
                    let corr = integrate_region(spec, offset_ppm, sw_hz, sf_mhz, lo_k, hi_k, true).raw_area;
                    let area_denom = corr.abs().max(uncorr.abs()).max(1e-30);
                    let area_bias_frac = ((uncorr - corr).abs() / area_denom).min(1.0e6);

                    let noise_guard = (6.0 * sigma).max(1e-12);
                    let severe_edge = worst_edge > noise_guard && tilt_ratio >= 0.15;
                    let severe_area_bias =
                        worst_edge > (4.0 * sigma).max(1e-12) && area_bias_frac >= 0.25 && tilt_ratio >= 0.08;

                    if severe_edge || severe_area_bias {
                        baseline_roll_regions += 1;
                        let severity = if tilt_ratio >= 0.35 || area_bias_frac >= 0.50 {
                            MultipletQcSeverity::Error
                        } else {
                            MultipletQcSeverity::Warning
                        };
                        issues.push(MultipletQcIssue {
                            code: MultipletQcCode::BaselineRoll,
                            severity,
                            region_ids: vec![entry.id.clone()],
                            ppm_range: [hi_ppm, lo_ppm],
                            metric: tilt_ratio.max(area_bias_frac),
                            message: format!(
                                "Region {} ({:.3}..{:.3} ppm) exhibits local baseline roll/tilt (edge/peak={:.1}%, edge-tilt integral bias={:.1}%); re-phase or apply arPLS/Whittaker baseline correction.",
                                entry.id,
                                hi_ppm,
                                lo_ppm,
                                tilt_ratio * 100.0,
                                area_bias_frac * 100.0
                            ),
                        });
                    }
                }
            }
        }
    }

    // 2. Pairwise window overlap & unresolved elevated valley-saddle detection
    let mut order: Vec<usize> = (0..entries.len()).collect();
    order.sort_by(|&a, &b| {
        let hi_a = entries[a].ppm_high.max(entries[a].ppm_low);
        let hi_b = entries[b].ppm_high.max(entries[b].ppm_low);
        hi_b.total_cmp(&hi_a)
    });

    let ppm_bin_tol = if n > 0 && sw_ppm > 0.0 {
        (1.25 * sw_ppm / n as f64).max(1e-6)
    } else {
        1e-5
    };

    for i_ord in 0..order.len() {
        let i = order[i_ord];
        let a = &entries[i];
        let hi_a = a.ppm_high.max(a.ppm_low);
        let lo_a = a.ppm_high.min(a.ppm_low);
        let (ka_lo, ka_hi) = resolved_bins[i];

        for &j in &order[(i_ord + 1)..] {
            let b = &entries[j];
            let hi_b = b.ppm_high.max(b.ppm_low);
            let lo_b = b.ppm_high.min(b.ppm_low);
            let (kb_lo, kb_hi) = resolved_bins[j];

            let overlap_ppm = hi_a.min(hi_b) - lo_a.max(lo_b);
            let interior_bin_overlap = ka_hi > ka_lo
                && kb_hi > kb_lo
                && ka_hi.min(kb_hi) > ka_lo.max(kb_lo);

            if overlap_ppm > ppm_bin_tol || interior_bin_overlap {
                overlapping_pairs += 1;
                let width_a = (hi_a - lo_a).max(1e-9);
                let width_b = (hi_b - lo_b).max(1e-9);
                let overlap_frac = (overlap_ppm.max(0.0) / width_a.min(width_b)).clamp(0.0, 1.0);
                if overlap_frac > max_saddle_overlap_ratio {
                    max_saddle_overlap_ratio = overlap_frac;
                }
                let severity = if overlap_frac >= 0.25 {
                    MultipletQcSeverity::Error
                } else {
                    MultipletQcSeverity::Warning
                };
                issues.push(MultipletQcIssue {
                    code: MultipletQcCode::RegionOverlap,
                    severity,
                    region_ids: vec![a.id.clone(), b.id.clone()],
                    ppm_range: [hi_a.min(hi_b), lo_a.max(lo_b)],
                    metric: overlap_ppm.max(overlap_frac),
                    message: format!(
                        "Integration windows {} ({:.3}..{:.3} ppm) and {} ({:.3}..{:.3} ppm) overlap by {:.4} ppm ({:.1}% of narrower window), double-counting shared spectral density.",
                        a.id,
                        hi_a,
                        lo_a,
                        b.id,
                        hi_b,
                        lo_b,
                        overlap_ppm.max(0.0),
                        overlap_frac * 100.0
                    ),
                });
                continue;
            }

            // Check shared/adjacent valley boundary for unresolved multiplet saddle overlap
            if n >= 4 && ka_hi > ka_lo && kb_hi > kb_lo {
                let (left_hi, right_lo) = if ka_lo <= kb_lo {
                    (ka_hi, kb_lo)
                } else {
                    (kb_hi, ka_lo)
                };
                if right_lo <= left_hi.saturating_add(2) && right_lo < n && left_hi < n {
                    let saddle_lo = left_hi.min(right_lo);
                    let saddle_hi = left_hi.max(right_lo);
                    let saddle_amp = spec[saddle_lo..=saddle_hi]
                        .iter()
                        .copied()
                        .filter(|v| v.is_finite())
                        .map(f64::abs)
                        .fold(f64::INFINITY, f64::min);
                    let peak_a = spec[ka_lo..=ka_hi.min(n - 1)]
                        .iter()
                        .copied()
                        .filter(|v| v.is_finite())
                        .map(f64::abs)
                        .fold(0.0_f64, f64::max);
                    let peak_b = spec[kb_lo..=kb_hi.min(n - 1)]
                        .iter()
                        .copied()
                        .filter(|v| v.is_finite())
                        .map(f64::abs)
                        .fold(0.0_f64, f64::max);
                    let min_peak = peak_a.min(peak_b);
                    if saddle_amp.is_finite()
                        && min_peak > 1e-30
                        && saddle_amp > (5.0 * sigma).max(1e-12)
                    {
                        let saddle_ratio = (saddle_amp / min_peak).min(1.0e6);
                        if saddle_ratio >= 0.18 {
                            overlapping_pairs += 1;
                            if saddle_ratio > max_saddle_overlap_ratio {
                                max_saddle_overlap_ratio = saddle_ratio;
                            }
                            let saddle_ppm = if sw_ppm > 0.0 && offset_ppm.is_finite() {
                                offset_ppm - (saddle_lo as f64 / n as f64) * sw_ppm
                            } else {
                                0.5 * (lo_a + hi_b)
                            };
                            let severity = if saddle_ratio >= 0.45 {
                                MultipletQcSeverity::Error
                            } else {
                                MultipletQcSeverity::Warning
                            };
                            issues.push(MultipletQcIssue {
                                code: MultipletQcCode::RegionOverlap,
                                severity,
                                region_ids: vec![a.id.clone(), b.id.clone()],
                                ppm_range: [hi_a.max(hi_b), lo_a.min(lo_b)],
                                metric: saddle_ratio,
                                message: format!(
                                    "Adjacent multiplets {} and {} share an unresolved valley saddle at {:.3} ppm ({:.1}% of smaller multiplet height); use Lorentzian/Voigt deconvolution for accurate individual integrals.",
                                    a.id,
                                    b.id,
                                    saddle_ppm,
                                    saddle_ratio * 100.0
                                ),
                            });
                        }
                    }
                }
            }
        }
    }

    let has_error = issues
        .iter()
        .any(|iss| iss.severity == MultipletQcSeverity::Error);
    let status = if has_error {
        "fail".to_string()
    } else if !issues.is_empty() {
        "warn".to_string()
    } else {
        "pass".to_string()
    };

    MultipletQcReport {
        status,
        overlapping_pairs,
        baseline_roll_regions,
        invalid_integral_regions,
        max_baseline_tilt_ratio,
        max_saddle_overlap_ratio,
        issues,
    }
}

/// Run quantitative metrology QC diagnostics over 1D [`Multiplet1D`] entries, detecting
/// overlapping integration windows / unresolved valley saddles, severe local baseline roll/tilt,
/// and non-finite or non-positive integral ratios.
#[must_use]
pub fn audit_multiplet_qc(
    spec: &[f64],
    offset_ppm: f64,
    sw_hz: f64,
    sf_mhz: f64,
    multiplets: &[Multiplet1D],
    phase_edited: bool,
) -> MultipletQcReport {
    let entries: Vec<QcWindowEntry> = multiplets
        .iter()
        .map(|m| QcWindowEntry {
            id: m.id.clone(),
            k_start: m.k_start,
            k_end: m.k_end,
            has_explicit_bins: m.k_end > m.k_start,
            ppm_high: m.ppm_high,
            ppm_low: m.ppm_low,
            raw_area: m.raw_area,
            normalized_h: m.normalized_h,
        })
        .collect();
    run_qc_on_windows(spec, offset_ppm, sw_hz, sf_mhz, &entries, phase_edited)
}

/// Run quantitative metrology QC diagnostics over explicit [`IntegralRegion1D`] windows.
#[must_use]
pub fn audit_integral_regions_qc(
    spec: &[f64],
    offset_ppm: f64,
    sw_hz: f64,
    sf_mhz: f64,
    regions: &[IntegralRegion1D],
    phase_edited: bool,
) -> MultipletQcReport {
    let entries: Vec<QcWindowEntry> = regions
        .iter()
        .enumerate()
        .map(|(idx, r)| QcWindowEntry {
            id: format!("R{}", idx + 1),
            k_start: r.k_start,
            k_end: r.k_end,
            has_explicit_bins: r.k_end > r.k_start,
            ppm_high: r.ppm_high,
            ppm_low: r.ppm_low,
            raw_area: r.raw_area,
            normalized_h: r.normalized_h,
        })
        .collect();
    run_qc_on_windows(spec, offset_ppm, sw_hz, sf_mhz, &entries, phase_edited)
}

fn format_c13_multiplicity_note(raw: &str) -> Option<String> {
    let trimmed = raw.trim();
    if trimmed.is_empty() || trimmed == "s" {
        return None;
    }
    // Flatten parenthesized qualifiers like "CH2 (inv)" -> "CH2, inv" so we never
    // emit awkward nested parentheses such as `57.1 (CH2 (inv))`.
    let cleaned = if let Some(inner) = trimmed.strip_prefix('(').and_then(|s| s.strip_suffix(')')) {
        inner.trim().to_string()
    } else if let Some((prefix, rest)) = trimmed.split_once('(')
        && let Some(inner) = rest.strip_suffix(')')
    {
        let prefix = prefix.trim().trim_end_matches(',');
        let inner = inner.trim();
        if prefix.is_empty() {
            inner.to_string()
        } else if inner.is_empty() {
            prefix.to_string()
        } else {
            format!("{prefix}, {inner}")
        }
    } else {
        trimmed.to_string()
    };
    (!cleaned.is_empty() && cleaned != "s").then_some(cleaned)
}

/// Format a journal-ready 1D NMR experimental text line (`ACS`, `Nature`, or `RSC` style).
///
/// * `1H` example (`Acs`):
///   `1H NMR (500 MHz, D2O) δ 3.10 (t, J = 7.7 Hz, 4H), 2.08 (p, J = 7.7 Hz, 2H).`
/// * Complex multiplet (`m`) range:
///   `7.38–7.27 (m, 5H)`
/// * `13C` example (`Acs`):
///   `13C NMR (126 MHz, CDCl3) δ 170.2, 134.5.`
/// * Empty signals:
///   `1H NMR (500 MHz, CDCl3): no signals picked.`
#[must_use]
pub fn format_experimental_1d(input: &ExperimentalFormatInput) -> String {
    let nuc_raw = input.nucleus.trim().trim_matches(['<', '>']);
    let nuc_upper = nuc_raw.to_ascii_uppercase();
    let is_c13 = is_c13_nucleus(Some(nuc_raw));
    let nuc_label = if is_c13 {
        "13C"
    } else if nuc_upper == "1H" || nuc_upper == "H1" || nuc_upper == "H" {
        "1H"
    } else {
        nuc_raw
    };
    let mhz_str = if input.spectrometer_mhz.is_finite() && input.spectrometer_mhz > 0.0 {
        let rounded = input.spectrometer_mhz.round();
        if (1.0..=1_000_000.0).contains(&rounded) {
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let mhz = rounded as u64;
            Some(format!("{mhz} MHz"))
        } else {
            None
        }
    } else {
        None
    };
    let solvent = input.solvent.trim();
    let meta = match (mhz_str, !solvent.is_empty()) {
        (Some(m), true) => Some(format!("{m}, {solvent}")),
        (Some(m), false) => Some(m),
        (None, true) => Some(solvent.to_string()),
        (None, false) => None,
    };

    // Standard journal ordering: descending chemical shift (downfield -> upfield), skipping
    // any non-finite shifts so `NaN`/`Inf` never leaks into experimental text.
    let mut sorted: Vec<&Multiplet1D> = input
        .multiplets
        .iter()
        .filter(|m| m.ppm_center.is_finite())
        .collect();
    sorted.sort_by(|a, b| b.ppm_center.total_cmp(&a.ppm_center));

    if sorted.is_empty() {
        let prefix = match input.style {
            ExperimentalStyle::Acs | ExperimentalStyle::Nature => match meta {
                Some(m) => format!("{nuc_label} NMR ({m})"),
                None => format!("{nuc_label} NMR"),
            },
            ExperimentalStyle::Rsc => {
                let sym = if is_c13 { "δC" } else if nuc_label == "1H" { "δH" } else { "δ" };
                match meta {
                    Some(m) => format!("{sym} ({m})"),
                    None => sym.to_string(),
                }
            }
        };
        return format!("{prefix}: no signals picked.");
    }

    let header = match input.style {
        ExperimentalStyle::Acs => match meta {
            Some(m) => format!("{nuc_label} NMR ({m}) δ"),
            None => format!("{nuc_label} NMR δ"),
        },
        ExperimentalStyle::Nature => match meta {
            Some(m) => format!("{nuc_label} NMR ({m}): δ"),
            None => format!("{nuc_label} NMR: δ"),
        },
        ExperimentalStyle::Rsc => {
            let sym = if is_c13 { "δC" } else if nuc_label == "1H" { "δH" } else { "δ" };
            match meta {
                Some(m) => format!("{sym} ({m})"),
                None => sym.to_string(),
            }
        }
    };

    let items: Vec<String> = if is_c13 {
        sorted
            .iter()
            .map(|m| {
                if let Some(note) = format_c13_multiplicity_note(&m.multiplicity) {
                    format!("{:.1} ({note})", m.ppm_center)
                } else {
                    format!("{:.1}", m.ppm_center)
                }
            })
            .collect()
    } else {
        sorted
            .iter()
            .map(|m| {
                let mut parts: Vec<String> = vec![m.multiplicity.clone()];
                let mut finite_js: Vec<f64> = m
                    .j_hz
                    .iter()
                    .copied()
                    .filter(|j| j.is_finite() && *j > 0.0)
                    .collect();
                finite_js.sort_by(|a, b| b.total_cmp(a));
                let formatted_js: Vec<String> =
                    finite_js.into_iter().map(|j| format!("{j:.1}")).collect();
                if !formatted_js.is_empty() {
                    parts.push(format!("J = {} Hz", formatted_js.join(", ")));
                }
                if let Some(h) = m.normalized_h
                    && h.is_finite()
                    && h > 0.0
                {
                    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                    let h_int = h.round().max(1.0) as usize;
                    parts.push(format!("{h_int}H"));
                }
                if m.multiplicity == "m" && m.ppm_high.is_finite() && m.ppm_low.is_finite() {
                    let hi = m.ppm_high.max(m.ppm_low);
                    let lo = m.ppm_high.min(m.ppm_low);
                    format!("{hi:.2}–{lo:.2} ({})", parts.join(", "))
                } else {
                    format!("{:.2} ({})", m.ppm_center, parts.join(", "))
                }
            })
            .collect()
    };

    format!("{header} {}.", items.join(", "))
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;

    use spectra_io::Bruker1D;

    use super::*;
    use crate::pipeline::{DspRecipe1D, Pipeline1D};

    fn synth_lorentzian_spectrum(
        n: usize,
        offset_ppm: f64,
        sw_hz: f64,
        sf_mhz: f64,
        lines: &[(f64, f64, f64)], // (ppm, height, fwhm_hz)
    ) -> Vec<f64> {
        let sw_ppm = sw_hz / sf_mhz;
        let ppm_per_bin = sw_ppm / n as f64;
        let hz_per_bin = sw_hz / n as f64;
        let mut spec = vec![0.0_f64; n];
        for &(ppm, height, fwhm_hz) in lines {
            let center_k = (offset_ppm - ppm) / ppm_per_bin;
            let gamma_bins = (0.5 * fwhm_hz) / hz_per_bin;
            for (k, dst) in spec.iter_mut().enumerate() {
                let x = (k as f64 - center_k) / gamma_bins;
                *dst += height / (1.0 + x * x);
            }
        }
        spec
    }

    #[test]
    fn synthetic_dd_and_complex_multiplet_classification_and_formatting() {
        let n = 65_536usize;
        let sf = 500.0;
        let sw_hz = 6000.0; // 12 ppm, 0.0915 Hz/bin
        let offset_ppm = 10.0;

        // 1) Clean dd at 4.25 ppm with J = 8.4, 2.2 Hz (1H)
        let j1 = 8.4;
        let j2 = 2.2;
        let c_dd_hz = 4.25 * sf;
        let dd_lines = [
            c_dd_hz + 0.5 * (j1 + j2),
            c_dd_hz + 0.5 * (j1 - j2),
            c_dd_hz - 0.5 * (j1 - j2),
            c_dd_hz - 0.5 * (j1 + j2),
        ];

        // 2) Overlapping aromatic multiplet spanning ~7.38-7.27 ppm (5H)
        let mut lines: Vec<(f64, f64, f64)> = dd_lines
            .iter()
            .map(|&hz| (hz / sf, 25.0, 1.0))
            .collect();
        for &(ppm, h) in &[
            (7.375, 45.0),
            (7.358, 70.0),
            (7.340, 62.0),
            (7.318, 55.0),
            (7.298, 68.0),
            (7.282, 48.0),
            (7.272, 35.0),
        ] {
            lines.push((ppm, h, 1.8));
        }

        let spec = synth_lorentzian_spectrum(n, offset_ppm, sw_hz, sf, &lines);
        let cfg = MultipletConfig {
            exclude_solvent_and_ref: false,
            expected_total_h: Some(6.0),
            ..MultipletConfig::default()
        };
        let multiplets = analyze_multiplets(&spec, offset_ppm, sw_hz, sf, "CDCl3", &cfg);
        assert_eq!(multiplets.len(), 2, "expected m + dd, got {multiplets:?}");

        let m_arom = &multiplets[0];
        assert_eq!(m_arom.multiplicity, "m");
        assert!(m_arom.ppm_high > 7.36 && m_arom.ppm_low < 7.29);
        assert!(m_arom.j_hz.is_empty());

        let m_dd = &multiplets[1];
        assert_eq!(m_dd.multiplicity, "dd", "expected dd, got {m_dd:?}");
        assert_eq!(m_dd.j_hz.len(), 2);
        assert!((m_dd.ppm_center - 4.25).abs() < 1e-3);
        assert!((m_dd.j_hz[0] - 8.4).abs() < 0.05, "J1 got {}", m_dd.j_hz[0]);
        assert!((m_dd.j_hz[1] - 2.2).abs() < 0.05, "J2 got {}", m_dd.j_hz[1]);

        let text = format_experimental_1d(&ExperimentalFormatInput {
            nucleus: "1H".into(),
            spectrometer_mhz: 500.0,
            solvent: "CDCl3".into(),
            multiplets: multiplets.clone(),
            style: ExperimentalStyle::Acs,
        });
        assert!(text.starts_with("1H NMR (500 MHz, CDCl3) δ "));
        assert!(text.contains("–"), "m range must use en-dash: {text}");
        assert!(text.contains("(m, "), "m entry missing: {text}");
        assert!(text.contains("4.25 (dd, J = 8.4, 2.2 Hz, "), "dd formatting wrong: {text}");

        // 13C formatting check
        let c13_text = format_experimental_1d(&ExperimentalFormatInput {
            nucleus: "13C".into(),
            spectrometer_mhz: 125.76,
            solvent: "CDCl3".into(),
            multiplets: vec![
                Multiplet1D {
                    id: "M1".into(),
                    k_start: 10,
                    k_end: 20,
                    ppm_center: 170.24,
                    ppm_high: 170.3,
                    ppm_low: 170.2,
                    raw_area: 1.0,
                    normalized_h: None,
                    lines_hz: vec![170.24 * 125.76],
                    multiplicity: "s".into(),
                    j_hz: vec![],
                },
                Multiplet1D {
                    id: "M2".into(),
                    k_start: 100,
                    k_end: 110,
                    ppm_center: 134.51,
                    ppm_high: 134.6,
                    ppm_low: 134.4,
                    raw_area: 1.0,
                    normalized_h: None,
                    lines_hz: vec![134.51 * 125.76],
                    multiplicity: "s".into(),
                    j_hz: vec![],
                },
            ],
            style: ExperimentalStyle::Acs,
        });
        assert_eq!(c13_text, "13C NMR (126 MHz, CDCl3) δ 170.2, 134.5.");
    }

    #[test]
    fn synthetic_dt_td_q_sext_and_calibrate_integrals() {
        let n = 65_536usize;
        let sf = 500.0;
        let sw_hz = 6000.0;
        let offset_ppm = 10.0;

        // Quartet (q, J = 7.1 Hz) at 4.10 ppm, dt (J = 15.0, 6.5 Hz) at 6.50 ppm, td (J = 9.0, 2.4 Hz) at 2.50 ppm
        let mut lines = Vec::new();
        // Quartet: 1:3:3:1
        for &(off, h) in &[(-1.5, 10.0), (-0.5, 30.0), (0.5, 30.0), (1.5, 10.0)] {
            lines.push(((4.10 * sf + off * 7.1) / sf, h, 0.9));
        }
        // dt: J_d = 15.0, J_t = 6.5
        for &sd in &[-7.5, 7.5] {
            for &(st, h) in &[(-6.5, 12.0), (0.0, 24.0), (6.5, 12.0)] {
                lines.push(((6.50 * sf + sd + st) / sf, h, 0.9));
            }
        }
        // td: J_t = 9.0, J_d = 2.4
        for &(st, h) in &[(-9.0, 12.0), (0.0, 24.0), (9.0, 12.0)] {
            for &sd in &[-1.2, 1.2] {
                lines.push(((2.50 * sf + st + sd) / sf, h, 0.7));
            }
        }

        let spec = synth_lorentzian_spectrum(n, offset_ppm, sw_hz, sf, &lines);
        let cfg = MultipletConfig {
            exclude_solvent_and_ref: false,
            ..MultipletConfig::default()
        };
        let mults = analyze_multiplets(&spec, offset_ppm, sw_hz, sf, "CDCl3", &cfg);
        assert_eq!(mults.len(), 3, "got {mults:?}");
        assert_eq!(mults[0].multiplicity, "dt");
        assert!((mults[0].j_hz[0] - 15.0).abs() < 0.1 && (mults[0].j_hz[1] - 6.5).abs() < 0.1);
        assert_eq!(mults[1].multiplicity, "q");
        assert!((mults[1].j_hz[0] - 7.1).abs() < 0.1);
        assert_eq!(mults[2].multiplicity, "td");
        assert!((mults[2].j_hz[0] - 9.0).abs() < 0.1 && (mults[2].j_hz[1] - 2.4).abs() < 0.1);

        // Verify calibrate_integrals on regions
        let mut regs: Vec<IntegralRegion1D> = mults
            .iter()
            .map(|m| integrate_region(&spec, offset_ppm, sw_hz, sf, m.k_start, m.k_end, true))
            .collect();
        calibrate_integrals(&mut regs, 1, 2.0);
        assert!((regs[1].normalized_h.unwrap() - 2.0).abs() < 1e-12);
        assert!(regs[0].normalized_h.unwrap() > 0.0);
    }

    fn bmrb_dir(id: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/oracle/fixtures/bmrb")
            .join(id)
    }

    #[test]
    fn real_bmrb_bmse000001_1h_extracts_triplet_and_quintet_with_acs_text() {
        let exp = Bruker1D::read(bmrb_dir("bmse000001_1H")).expect("read bmse000001_1H");
        let mut pipe = Pipeline1D::new();
        let proc = pipe.process_bruker(&exp, &DspRecipe1D::default()).expect("process");

        let cfg = MultipletConfig {
            expected_total_h: Some(6.0),
            ..MultipletConfig::default()
        };
        let multiplets = analyze_multiplets(
            &proc.real,
            proc.offset_ppm,
            proc.sw_hz,
            proc.sf_mhz,
            &exp.acqus.solvent,
            &cfg,
        );
        assert_eq!(
            multiplets.len(),
            2,
            "bmse000001_1H (1,3-diaminopropane) must exclude DSS and find 2 multiplets, got: {multiplets:?}"
        );

        let m_t = &multiplets[0];
        let m_p = &multiplets[1];
        assert!(
            (m_t.ppm_center - 3.10).abs() < 0.05,
            "expected triplet near 3.10 ppm, got {}",
            m_t.ppm_center
        );
        assert_eq!(m_t.multiplicity, "t", "expected triplet at 3.10 ppm, got {m_t:?}");
        assert!(
            m_t.j_hz.len() == 1 && (7.0..=8.5).contains(&m_t.j_hz[0]),
            "triplet J out of 7.0..=8.5 Hz: {:?}",
            m_t.j_hz
        );
        assert!(
            (m_t.normalized_h.unwrap() - 4.0).abs() < 0.4,
            "triplet integral expected ~4H, got {:?}",
            m_t.normalized_h
        );

        assert!(
            (m_p.ppm_center - 2.08).abs() < 0.05,
            "expected quintet near 2.08 ppm, got {}",
            m_p.ppm_center
        );
        assert_eq!(m_p.multiplicity, "p", "expected quintet at 2.08 ppm, got {m_p:?}");
        assert!(
            m_p.j_hz.len() == 1 && (7.0..=8.5).contains(&m_p.j_hz[0]),
            "quintet J out of 7.0..=8.5 Hz: {:?}",
            m_p.j_hz
        );
        assert!(
            (m_p.normalized_h.unwrap() - 2.0).abs() < 0.4,
            "quintet integral expected ~2H, got {:?}",
            m_p.normalized_h
        );

        let acs = format_experimental_1d(&ExperimentalFormatInput {
            nucleus: "1H".into(),
            spectrometer_mhz: proc.sf_mhz,
            solvent: "D2O".into(),
            multiplets: multiplets.clone(),
            style: ExperimentalStyle::Acs,
        });
        eprintln!("bmse000001_1H ACS: {acs}");
        assert!(acs.starts_with("1H NMR (500 MHz, D2O) δ "));
        assert!(acs.contains("(t, J = ") && acs.contains("4H)"), "ACS missing triplet 4H: {acs}");
        assert!(acs.contains("(p, J = ") && acs.contains("2H)"), "ACS missing quintet 2H: {acs}");
    }

    #[test]
    fn real_bmrb_bmse000427_1h_excludes_hod_water_and_dss() {
        let exp = Bruker1D::read(bmrb_dir("bmse000427_1H")).expect("read bmse000427_1H");
        let mut pipe = Pipeline1D::new();
        let proc = pipe.process_bruker(&exp, &DspRecipe1D::default()).expect("process");

        let cfg = MultipletConfig::default();
        let peaks = pick_peaks_1d(
            &proc.real,
            proc.offset_ppm,
            proc.sw_hz,
            proc.sf_mhz,
            &exp.acqus.solvent,
            &cfg,
        );
        assert!(!peaks.is_empty(), "bmse000427_1H should have analyte peaks");
        for p in &peaks {
            assert!(
                !(-0.12..=0.12).contains(&p.ppm),
                "DSS peak at {:.4} ppm was not excluded",
                p.ppm
            );
            assert!(
                !(4.55..=4.95).contains(&p.ppm),
                "HOD water peak at {:.4} ppm was not excluded",
                p.ppm
            );
        }
        let mults = analyze_multiplets(
            &proc.real,
            proc.offset_ppm,
            proc.sw_hz,
            proc.sf_mhz,
            &exp.acqus.solvent,
            &cfg,
        );
        assert!(!mults.is_empty(), "bmse000427_1H should yield analyte multiplets");
        for m in &mults {
            assert!(
                !(-0.12..=0.12).contains(&m.ppm_center) && !(4.55..=4.95).contains(&m.ppm_center),
                "excluded solvent/DSS multiplet leaked at {:.4} ppm",
                m.ppm_center
            );
        }
    }

    #[test]
    fn real_bmrb_bmse000427_dept135_detects_negative_ch2_peak_at_57_051_ppm() {
        let exp = Bruker1D::read(bmrb_dir("bmse000427_DEPT135")).expect("read DEPT135");
        let recipe = DspRecipe1D::for_experiment(&exp);
        let mut pipe = Pipeline1D::new();
        let proc = pipe.process_bruker(&exp, &recipe).expect("process DEPT135");

        let cfg = MultipletConfig::for_experiment(&exp.acqus.nuc1, &exp.acqus.pulprog);
        let mults = analyze_multiplets(
            &proc.real,
            proc.offset_ppm,
            proc.sw_hz,
            proc.sf_mhz,
            &exp.acqus.solvent,
            &cfg,
        );
        let ch2 = mults
            .iter()
            .find(|m| (m.ppm_center - 57.051).abs() < 0.05)
            .unwrap_or_else(|| {
                panic!("DEPT-135 negative CH2 peak at 57.051 ppm not detected! got: {mults:?}")
            });
        assert!(
            ch2.multiplicity.contains("inv") || ch2.multiplicity.contains("neg"),
            "CH2 peak at 57.051 ppm must preserve inverted polarity, got: {:?}",
            ch2.multiplicity
        );
        assert!(ch2.j_hz.is_empty(), "13C DEPT-135 must not emit proton J couplings");
        assert!(ch2.normalized_h.is_none(), "13C DEPT-135 must not emit proton counts");
    }

    #[test]
    fn synthetic_13c_cdcl3_excludes_77_16_preserves_7_25_and_separates_close_carbons() {
        let n = 65_536usize;
        let sf = 125.76;
        let sw_hz = 30_000.0; // ~238.5 ppm
        let offset_ppm = 220.0;
        let j_cdcl3_ppm = 32.0 / sf;

        let lines = vec![
            // Close aromatic carbons 17.6 Hz apart (< 24 Hz 1H cluster window!)
            (130.00, 100.0, 2.0),
            (129.86, 95.0, 2.0),
            // CDCl3 13C 1:1:1 triplet at 77.16 ppm -> MUST be excluded
            (77.16 + j_cdcl3_ppm, 80.0, 2.0),
            (77.16, 80.0, 2.0),
            (77.16 - j_cdcl3_ppm, 80.0, 2.0),
            // Upfield methyl carbon at 7.25 ppm (inside 1H CDCl3 7.21..=7.31!) -> MUST be preserved!
            (7.25, 90.0, 2.0),
            // TMS at 0.00 ppm -> MUST be excluded
            (0.00, 70.0, 2.0),
        ];
        let spec = synth_lorentzian_spectrum(n, offset_ppm, sw_hz, sf, &lines);

        // Even if caller sets expected_total_h, 13C must never emit normalized_h or J couplings.
        let mut cfg = MultipletConfig::for_experiment("13C", "zgpg30");
        cfg.expected_total_h = Some(10.0);
        let mults = analyze_multiplets(&spec, offset_ppm, sw_hz, sf, "CDCl3", &cfg);

        assert_eq!(
            mults.len(),
            3,
            "expected 3 13C signals (130.00, 129.86, 7.25) with CDCl3 triplet & TMS excluded, got: {mults:?}"
        );
        assert!((mults[0].ppm_center - 130.00).abs() < 0.02);
        assert!((mults[1].ppm_center - 129.86).abs() < 0.02);
        assert!((mults[2].ppm_center - 7.25).abs() < 0.02);
        for m in &mults {
            assert_eq!(m.multiplicity, "s");
            assert!(m.j_hz.is_empty(), "13C signal must not have J couplings: {m:?}");
            assert!(m.normalized_h.is_none(), "13C signal must not have n_h: {m:?}");
            assert!(!(76.5..=77.8).contains(&m.ppm_center), "CDCl3 13C triplet leaked: {m:?}");
        }

        // Verify nucleus-aware solvent windows directly for all supported 13C solvents.
        let c13_cdcl3 = solvent_exclusion_windows_for_nucleus("CDCl3", Some("13C"));
        assert!(c13_cdcl3.contains(&(-0.5, 0.5)));
        assert!(c13_cdcl3.contains(&(76.5, 77.8)));
        assert!(!c13_cdcl3.contains(&(7.21, 7.31)));
    }

    #[test]
    fn non_finite_neighbors_calibrate_integrals_and_format_guards() {
        // 1. NaN / -Inf neighbors in pick_peaks_1d must never leak NaN ppm/hz_unrounded.
        let mut spec = vec![0.0_f64; 1024];
        // Valid peak at index 300
        for (k, dst) in spec.iter_mut().enumerate().take(311).skip(290) {
            let x = (k as f64 - 300.0) / 2.0;
            *dst = 100.0 / (1.0 + x * x);
        }
        // Hostile NaN neighbor next to a huge value
        spec[500] = f64::NAN;
        spec[501] = 500.0;
        spec[502] = 10.0;
        // Hostile -Inf neighbor next to a huge value
        spec[700] = f64::NEG_INFINITY;
        spec[701] = 500.0;
        spec[702] = 10.0;

        let cfg = MultipletConfig {
            exclude_solvent_and_ref: false,
            ..MultipletConfig::default()
        };
        let peaks = pick_peaks_1d(&spec, 10.0, 6000.0, 500.0, "CDCl3", &cfg);
        assert_eq!(peaks.len(), 1, "only valid peak at k=300 must be picked, got: {peaks:?}");
        assert_eq!(peaks[0].index, 300);
        assert!(peaks.iter().all(|p| {
            p.ppm.is_finite() && p.hz_unrounded.is_finite() && p.intensity.is_finite()
        }));

        // 2. integrate_region rejects non-finite offset_ppm / sw_ppm without leaking NaN/Inf.
        let bad_reg = integrate_region(&spec, f64::NAN, 6000.0, 500.0, 290, 310, true);
        assert!(bad_reg.ppm_high.is_finite() && bad_reg.ppm_low.is_finite() && bad_reg.raw_area.is_finite());
        let ov_reg = integrate_region(&spec, 10.0, 1e308, 1e-10, 290, 310, true);
        assert!(ov_reg.ppm_high.is_finite() && ov_reg.ppm_low.is_finite() && ov_reg.raw_area.is_finite());

        // 3. calibrate_integrals rejects negative, zero, NaN, and overflowing scales/areas.
        let mk = |area: f64| IntegralRegion1D {
            k_start: 0,
            k_end: 10,
            ppm_high: 5.0,
            ppm_low: 4.0,
            raw_area: area,
            normalized_h: None,
        };
        // Negative reference area -> no calibration emitted
        let mut neg_ref = vec![mk(-10.0), mk(20.0)];
        calibrate_integrals(&mut neg_ref, 0, 2.0);
        assert!(neg_ref.iter().all(|r| r.normalized_h.is_none()));
        // Zero reference area -> no calibration emitted
        let mut zero_ref = vec![mk(0.0), mk(20.0)];
        calibrate_integrals(&mut zero_ref, 0, 2.0);
        assert!(zero_ref.iter().all(|r| r.normalized_h.is_none()));
        // Negative / zero / NaN ref_h -> no calibration emitted
        for bad_h in [0.0, -3.0, f64::NAN, f64::INFINITY] {
            let mut regs = vec![mk(10.0), mk(20.0)];
            calibrate_integrals(&mut regs, 0, bad_h);
            assert!(regs.iter().all(|r| r.normalized_h.is_none()), "bad ref_h={bad_h}");
        }
        // Overflowing scale (ref_h / ref_area -> Inf) -> no calibration emitted
        let mut ov_scale = vec![mk(1e-20), mk(10.0)];
        calibrate_integrals(&mut ov_scale, 0, 1e308);
        assert!(ov_scale.iter().all(|r| r.normalized_h.is_none()));
        // Mixed valid ref + negative/NaN/overflowing sibling regions: never emit negative/Inf/NaN!
        let mut mixed = vec![mk(1e-10), mk(-5.0), mk(f64::NAN), mk(1e308), mk(2e-10)];
        calibrate_integrals(&mut mixed, 0, 1e20);
        assert!((mixed[0].normalized_h.unwrap() - 1e20).abs() / 1e20 < 1e-12);
        assert!(mixed[1].normalized_h.is_none(), "negative area must not emit negative n_h");
        assert!(mixed[2].normalized_h.is_none(), "NaN area must not emit NaN n_h");
        assert!(mixed[3].normalized_h.is_none(), "overflow area must not emit Inf n_h");
        assert!((mixed[4].normalized_h.unwrap() - 2e20).abs() / 2e20 < 1e-12);

        // 4. format_experimental_1d guards non-finite/<=0 MHz, non-finite shifts, and empty multiplets.
        let empty_text = format_experimental_1d(&ExperimentalFormatInput {
            nucleus: "1H".into(),
            spectrometer_mhz: 500.0,
            solvent: "CDCl3".into(),
            multiplets: vec![],
            style: ExperimentalStyle::Acs,
        });
        assert_eq!(empty_text, "1H NMR (500 MHz, CDCl3): no signals picked.");

        let bad_mhz_and_nan = format_experimental_1d(&ExperimentalFormatInput {
            nucleus: "1H".into(),
            spectrometer_mhz: f64::NAN,
            solvent: "CDCl3".into(),
            multiplets: vec![Multiplet1D {
                id: "M1".into(),
                k_start: 0,
                k_end: 1,
                ppm_center: f64::NAN,
                ppm_high: f64::INFINITY,
                ppm_low: f64::NEG_INFINITY,
                raw_area: f64::NAN,
                normalized_h: Some(f64::NAN),
                lines_hz: vec![f64::NAN],
                multiplicity: "s".into(),
                j_hz: vec![f64::NAN],
            }],
            style: ExperimentalStyle::Acs,
        });
        assert_eq!(bad_mhz_and_nan, "1H NMR (CDCl3): no signals picked.");
        assert!(!bad_mhz_and_nan.contains("NaN") && !bad_mhz_and_nan.contains("0 MHz"));
    }

    #[test]
    fn format_experimental_1d_c13_decoupled_dept_inv_sorted_j_swapped_bounds_and_cd3cn_window() {
        // 1. "13C{1H}" must be recognized via `is_c13_nucleus` (no bogus `s`, `J`, or `H` counts)
        //    and DEPT-135 inverted peaks must format as `57.1 (CH2, inv)` with no nested parens.
        let c13_h_dec = format_experimental_1d(&ExperimentalFormatInput {
            nucleus: "13C{1H}".into(),
            spectrometer_mhz: 125.76,
            solvent: "CDCl3".into(),
            multiplets: vec![
                Multiplet1D {
                    id: "M1".into(),
                    k_start: 10,
                    k_end: 20,
                    ppm_center: 170.24,
                    ppm_high: 170.3,
                    ppm_low: 170.2,
                    raw_area: 1.0,
                    normalized_h: Some(2.0),
                    lines_hz: vec![170.24 * 125.76],
                    multiplicity: "s".into(),
                    j_hz: vec![7.5],
                },
                Multiplet1D {
                    id: "M2".into(),
                    k_start: 100,
                    k_end: 110,
                    ppm_center: 57.051,
                    ppm_high: 57.1,
                    ppm_low: 57.0,
                    raw_area: -1.0,
                    normalized_h: None,
                    lines_hz: vec![57.051 * 125.76],
                    multiplicity: "CH2 (inv)".into(),
                    j_hz: vec![],
                },
            ],
            style: ExperimentalStyle::Acs,
        });
        assert_eq!(
            c13_h_dec,
            "13C NMR (126 MHz, CDCl3) δ 170.2, 57.1 (CH2, inv)."
        );
        assert!(!c13_h_dec.contains("((") && !c13_h_dec.contains("))"));

        // 2. 1H: unsorted j_hz sorted descending; swapped `m` bounds normalized high->low.
        let h1_text = format_experimental_1d(&ExperimentalFormatInput {
            nucleus: "1H".into(),
            spectrometer_mhz: 500.0,
            solvent: "CDCl3".into(),
            multiplets: vec![
                Multiplet1D {
                    id: "M1".into(),
                    k_start: 10,
                    k_end: 30,
                    ppm_center: 7.32,
                    ppm_high: 7.27, // intentionally swapped
                    ppm_low: 7.38,  // intentionally swapped
                    raw_area: 5.0,
                    normalized_h: Some(5.0),
                    lines_hz: vec![7.38 * 500.0, 7.27 * 500.0],
                    multiplicity: "m".into(),
                    j_hz: vec![],
                },
                Multiplet1D {
                    id: "M2".into(),
                    k_start: 100,
                    k_end: 120,
                    ppm_center: 4.25,
                    ppm_high: 4.27,
                    ppm_low: 4.23,
                    raw_area: 1.0,
                    normalized_h: Some(1.0),
                    lines_hz: vec![4.25 * 500.0],
                    multiplicity: "dd".into(),
                    j_hz: vec![2.2, f64::NAN, -1.0, 8.4, 5.1],
                },
            ],
            style: ExperimentalStyle::Acs,
        });
        assert_eq!(
            h1_text,
            "1H NMR (500 MHz, CDCl3) δ 7.38–7.27 (m, 5H), 4.25 (dd, J = 8.4, 5.1, 2.2 Hz, 1H)."
        );

        // 3. CD3CN 13C methyl septet window covers 100 MHz outer lines (1.32 +/- 3*21/100 = 0.69..1.95).
        let cd3cn_c13 = solvent_exclusion_windows_for_nucleus("CD3CN", Some("13C{1H}"));
        assert!(
            cd3cn_c13.contains(&(0.65, 2.0)),
            "expected widened (0.65, 2.0) CD3CN 13C methyl window, got {cd3cn_c13:?}"
        );
        assert!(is_in_windows(0.69, &cd3cn_c13));
        assert!(is_in_windows(1.95, &cd3cn_c13));
    }
}

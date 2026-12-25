//! High-precision 1D NMR peak picking, integration, first-order multiplet/J-coupling
//! analysis, and journal experimental text generation (`ACS`, `Nature`, `RSC`).
//!
//! Peak positions use 3-point parabolic sub-bin interpolation in full `f64` Hz precision
//! (`hz_unrounded`) before any J-coupling calculation so scalar couplings are never corrupted
//! by premature `0.001 ppm` rounding.

use serde::{Deserialize, Serialize};

use crate::deconv::{
    DeconvConfig, DeconvPeak, LineShapeModel, MAX_DECONV_PEAKS, deconvolve_region,
    detect_active_signal_regions, subtract_deconv_components,
};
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
    /// * For `13C` experiments (`13C`, `13C{1H}`), selects `13C` solvent exclusion windows and
    ///   enables heteronuclear `19F`/`31P` multiplet detection (`-CF3` quartets, `-CF2-` triplets,
    ///   `C–F`/`C–P` doublets across `18–320 Hz`) while keeping uncoupled close aromatic/aliphatic
    ///   carbon singlets separated. When `nucleus` or `pulprog` explicitly flags heteronuclear
    ///   coupling without `19F`/`31P` decoupling, widens `max_cluster_hz = 320.0`.
    /// * For `1H` experiments with explicit heteronuclear `19F`/`31P` coupling annotations, widens
    ///   `max_cluster_hz = 65.0` to capture `2J_HF` (`~42–58 Hz`) and `3J_HF` splittings directly.
    /// * For phase-edited pulse programs (`DEPT`, `APT`, `JMOD`), enables bipolar peak picking so
    ///   inverted `CH2` peaks are detected alongside positive `CH`/`CH3` resonances.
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
            cfg.max_cluster_hz = if is_explicit_hetero_coupled_c13(nuc_clean, pp_clean) {
                320.0
            } else {
                0.0
            };
            cfg.j_tolerance_hz = 1.2;
            cfg.snr_threshold = 6.0;
        } else {
            if is_explicit_hetero_coupled_h1(nuc_clean, pp_clean) {
                cfg.max_cluster_hz = 65.0;
            }
            if is_phase_edited_peak_picking(cfg.pulprog.as_deref()) {
                cfg.snr_threshold = 6.0;
            }
        }
        cfg
    }

    /// Build a `1H` [`MultipletConfig`] with heteronuclear `19F`/`31P` coupling clustering
    /// enabled (`max_cluster_hz = 65.0` Hz, covering `2J_HF ≈ 42–58 Hz` and `3J_HF`).
    #[must_use]
    pub fn hetero_coupled_1h() -> Self {
        Self {
            max_cluster_hz: 65.0,
            nucleus: Some("1H".to_string()),
            ..Self::default()
        }
    }

    /// Enable or disable wide `1H` heteronuclear (`2J_HF` / `J_HP`) multiplet clustering.
    #[must_use]
    pub fn with_hetero_coupled_1h(mut self, enabled: bool) -> Self {
        if enabled {
            self.max_cluster_hz = self.max_cluster_hz.max(65.0);
        } else if (self.max_cluster_hz - 65.0).abs() < 1e-9 {
            self.max_cluster_hz = 18.5;
        }
        self
    }
}

fn is_explicit_hetero_coupled_c13(nucleus: &str, pulprog: &str) -> bool {
    let n = nucleus.to_ascii_lowercase();
    let p = pulprog.to_ascii_lowercase();
    let f_or_p_dec = n.contains("19f}")
        || n.contains(",19f")
        || n.contains("31p}")
        || n.contains(",31p")
        || p.contains("fdec")
        || p.contains("19fdec")
        || p.contains("31pdec");
    if f_or_p_dec {
        return false;
    }
    n.contains("+19f")
        || n.contains("+31p")
        || n.contains("cf")
        || n.contains("cp")
        || p.contains("19f")
        || p.contains("31p")
        || p.contains("_cf")
        || p.contains("_cp")
}

fn is_explicit_c13_f_p_decoupled(nucleus: Option<&str>, pulprog: Option<&str>) -> bool {
    let n = nucleus.unwrap_or("").to_ascii_lowercase();
    let p = pulprog.unwrap_or("").to_ascii_lowercase();
    (n.contains("19f}") || n.contains(",19f") || p.contains("19fdec") || p.contains("fdec"))
        && (n.contains("31p}") || n.contains(",31p") || !n.contains("31p"))
}

fn is_explicit_hetero_coupled_h1(nucleus: &str, pulprog: &str) -> bool {
    let n = nucleus.to_ascii_lowercase();
    let p = pulprog.to_ascii_lowercase();
    if n.contains("{19f}") || n.contains("{31p}") || p.contains("fdec") || p.contains("ig") {
        return false;
    }
    n.contains("hf")
        || n.contains("hp")
        || n.contains("+19f")
        || n.contains("+31p")
        || p.contains("hf")
        || p.contains("19f")
        || p.contains("31p")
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
#[must_use]
pub fn classify_multiplet(lines_hz: &[f64], heights: &[f64], j_tol: f64) -> (String, Vec<f64>) {
    classify_multiplet_with_max_j(lines_hz, heights, j_tol, 18.5)
}

/// Classify a sorted (descending Hz) multiplet cluster into `(multiplicity, j_hz)` with
/// configurable upper scalar coupling bound `max_j_hz` (supporting both `1H` homonuclear
/// multiplets up to 32 lines via recursive $2^k$ multiplet-tree peeling and heteronuclear
/// `2J_HF` / `1J_CF` / `1J_CP` splittings).
#[must_use]
pub fn classify_multiplet_with_max_j(
    lines_hz: &[f64],
    heights: &[f64],
    j_tol: f64,
    max_j_hz: f64,
) -> (String, Vec<f64>) {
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
    let max_j_cap = if max_j_hz.is_finite() && max_j_hz > 0.0 {
        max_j_hz
    } else {
        18.5
    };

    let all_spacings_equal = |spacings: &[f64]| -> bool {
        let mn = spacings.iter().copied().fold(f64::INFINITY, f64::min);
        let mx = spacings.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        (mx - mn) <= j_tol
    };

    match m {
        2 => {
            if d[0] <= max_j_cap && min_h / max_h >= 0.35 {
                ("d".to_string(), vec![d[0]])
            } else {
                ("m".to_string(), Vec::new())
            }
        }
        3 => {
            let equal = (d[0] - d[1]).abs() <= j_tol && 0.5 * (d[0] + d[1]) <= max_j_cap;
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
            let j_q = (d[0] + d[1] + d[2]) / 3.0;
            if eq3 && q_shape && j_q <= max_j_cap {
                return ("q".to_string(), vec![j_q]);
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
                if (j_big - j_small).abs() > j_tol && j_big <= max_j_cap {
                    return ("dd".to_string(), vec![j_big, j_small]);
                }
            }
            peel_multiplet_tree(lines_hz, heights, j_tol, max_j_cap)
                .unwrap_or_else(|| ("m".to_string(), Vec::new()))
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
            let j_p = d.iter().sum::<f64>() / 4.0;
            if eq4 && bell && j_p <= max_j_cap {
                ("p".to_string(), vec![j_p])
            } else {
                peel_multiplet_tree(lines_hz, heights, j_tol, max_j_cap)
                    .unwrap_or_else(|| ("m".to_string(), Vec::new()))
            }
        }
        6 => {
            // 1. Check sextet (sext): 5 equal spacings & 1:5:10:10:5:1 bell profile
            let j_sext = d.iter().sum::<f64>() / 5.0;
            if all_spacings_equal(&d)
                && j_sext <= max_j_cap
                && heights[1] > heights[0] * 1.5
                && heights[4] > heights[5] * 1.5
                && heights[2] > heights[1] * 1.2
                && heights[3] > heights[4] * 1.2
            {
                return ("sext".to_string(), vec![j_sext]);
            }

            // 2. Check td (J_t > J_d): lines = {-Jt-Jd/2, -Jt+Jd/2, -Jd/2, +Jd/2, +Jt-Jd/2, +Jt+Jd/2}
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
                if jt > jd + j_tol && jt <= max_j_cap {
                    return ("td".to_string(), vec![jt, jd]);
                }
            }

            // 3. Check non-overlapping dt (J_d > 2 * J_t): two 1:2:1 triplets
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
                if jd > jt + j_tol && jd <= max_j_cap {
                    return ("dt".to_string(), vec![jd, jt]);
                }
            }

            // 4. Check overlapping dt (J_t < J_d < 2 * J_t):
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
                if jd > jt + j_tol && jd <= max_j_cap {
                    return ("dt".to_string(), vec![jd, jt]);
                }
            }

            peel_multiplet_tree(lines_hz, heights, j_tol, max_j_cap)
                .unwrap_or_else(|| ("m".to_string(), Vec::new()))
        }
        7 => {
            let j_sept = d.iter().sum::<f64>() / 6.0;
            if all_spacings_equal(&d)
                && j_sept <= max_j_cap
                && heights[3] > heights[0] * 3.0
                && heights[3] > heights[6] * 3.0
                && heights[2] > heights[1]
                && heights[4] > heights[5]
            {
                ("sept".to_string(), vec![j_sept])
            } else if let Some(res) = try_second_order_binomial_lattice(lines_hz, heights, j_tol) {
                res
            } else if let Some(res) = peel_multiplet_tree(lines_hz, heights, j_tol, max_j_cap) {
                res
            } else {
                ("m".to_string(), Vec::new())
            }
        }
        _ => peel_multiplet_tree(lines_hz, heights, j_tol, max_j_cap)
            .or_else(|| try_second_order_binomial_lattice(lines_hz, heights, j_tol))
            .unwrap_or_else(|| ("m".to_string(), Vec::new())),
    }
}

/// Recursive $2^k$ multiplet-tree peel classifier for 4..=32 line first-order multiplets
/// (`ddd`, `dddd`, `dq`, `qd`, `tt`, `ddt`, `dtd`, `tdd`, `tdt`, etc.).
///
/// Peels the smallest coupling constant $J_{\min}$ first using roof-cancelled centrosymmetric
/// integer binomial weights ($\sum w_i = 2^K$), averages all $2^{k-1}$ peeled doublet intervals
/// at every tree level for sub-0.05 Hz precision, and forward-verifies the reconstructed stick
/// spectrum against the input lines.
fn peel_multiplet_tree(
    lines_hz: &[f64],
    heights: &[f64],
    j_tol: f64,
    max_j_hz: f64,
) -> Option<(String, Vec<f64>)> {
    let m = lines_hz.len();
    if !(2..=32).contains(&m) || heights.len() != m {
        return None;
    }
    if !lines_hz.iter().all(|v| v.is_finite())
        || !heights.iter().all(|h| h.is_finite() && *h > 0.0)
    {
        return None;
    }
    let tol = if j_tol.is_finite() && j_tol > 0.0 {
        j_tol.max(0.15)
    } else {
        0.6
    };

    for w in lines_hz.windows(2) {
        if w[0] - w[1] < 0.12 {
            return None;
        }
    }

    let h_first = heights[0];
    let h_last = heights[m - 1];
    if h_first.min(h_last) / h_first.max(h_last).max(1e-30) < 0.30 {
        return None;
    }

    let center_hz = 0.5 * (lines_hz[0] + lines_hz[m - 1]);
    for i in 0..m {
        let mirror = lines_hz[m - 1 - i];
        if ((lines_hz[i] - center_hz) + (mirror - center_hz)).abs() > 1.65 * tol {
            return None;
        }
    }

    let sym_h: Vec<f64> = (0..m)
        .map(|i| 0.5 * (heights[i] + heights[m - 1 - i]))
        .collect();
    let u0 = sym_h[0].max(1e-30);
    let raw_total_w = sym_h.iter().sum::<f64>() / u0;

    let mut cand_ks: Vec<u32> = (1u32..=6)
        .filter(|&k| {
            let cap = 1usize << k;
            let cap_f = cap as f64;
            cap >= m && raw_total_w >= 0.52 * cap_f && raw_total_w <= 1.70 * cap_f
        })
        .collect();
    cand_ks.sort_by(|&a, &b| {
        let da = (raw_total_w - (1u32 << a) as f64).abs();
        let db = (raw_total_w - (1u32 << b) as f64).abs();
        da.total_cmp(&db)
    });

    for k in cand_ks {
        let target_sum = 1u32 << k;
        let Some(weights) = quantize_centrosymmetric_weights(&sym_h, target_sum) else {
            continue;
        };
        let init_nodes: Vec<(f64, u32)> = lines_hz.iter().copied().zip(weights).collect();
        let mut budget = 256usize;
        let Some(mut peeled_js) = peel_tree_recursive(&init_nodes, tol, max_j_hz, &mut budget)
        else {
            continue;
        };
        if peeled_js.len() != k as usize {
            continue;
        }
        peeled_js.sort_by(|a, b| b.total_cmp(a));
        let (label, grouped_js) = group_peeled_couplings(&peeled_js, tol);
        if label.is_empty() || label == "m" {
            continue;
        }
        if verify_forward_stick_lattice(center_hz, &peeled_js, lines_hz, tol) {
            return Some((label, grouped_js));
        }
    }
    None
}

fn quantize_centrosymmetric_weights(sym_h: &[f64], target_sum: u32) -> Option<Vec<u32>> {
    let m = sym_h.len();
    if m < 2 || target_sum < m as u32 {
        return None;
    }
    let total_h: f64 = sym_h.iter().sum();
    let unit = (total_h / f64::from(target_sum)).max(1e-30);
    if (sym_h[0] / unit) < 0.45 || (sym_h[0] / unit) > 1.85 {
        return None;
    }

    let mut w = vec![1u32; m];
    let half = m / 2;
    for i in 1..half {
        let est = (sym_h[i] / unit).round().clamp(1.0, f64::from(target_sum));
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let wi = est as u32;
        w[i] = wi;
        w[m - 1 - i] = wi;
    }
    if m % 2 == 1 {
        let raw_mid = (sym_h[half] / unit).clamp(2.0, f64::from(target_sum));
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let mut even_mid = ((raw_mid * 0.5).round() as u32).max(1) * 2;
        if even_mid >= target_sum {
            even_mid = 2;
        }
        w[half] = even_mid;
    }

    for _ in 0..16 {
        let cur: u32 = w.iter().sum();
        if cur == target_sum {
            break;
        }
        if cur < target_sum {
            let mut best_idx = None;
            let mut best_residual = f64::NEG_INFINITY;
            for i in 1..=half {
                if i == half && m.is_multiple_of(2) {
                    continue;
                }
                let res = (sym_h[i] / unit) - f64::from(w[i]);
                if res > best_residual {
                    best_residual = res;
                    best_idx = Some(i);
                }
            }
            let Some(bi) = best_idx else { break };
            if m % 2 == 1 && bi == half {
                w[half] += 2;
            } else {
                w[bi] += 1;
                w[m - 1 - bi] += 1;
            }
        } else {
            let mut best_idx = None;
            let mut best_residual = f64::INFINITY;
            for i in 1..=half {
                if i == half && m.is_multiple_of(2) {
                    continue;
                }
                let min_allowed = if m % 2 == 1 && i == half { 2 } else { 1 };
                if w[i] <= min_allowed {
                    continue;
                }
                let res = (sym_h[i] / unit) - f64::from(w[i]);
                if res < best_residual {
                    best_residual = res;
                    best_idx = Some(i);
                }
            }
            let Some(bi) = best_idx else { break };
            if m % 2 == 1 && bi == half {
                w[half] -= 2;
            } else {
                w[bi] -= 1;
                w[m - 1 - bi] -= 1;
            }
        }
    }

    if w.iter().sum::<u32>() != target_sum {
        return None;
    }

    for i in 0..m {
        let obs_norm = sym_h[i] / unit;
        let wf = f64::from(w[i]);
        if (obs_norm - wf).abs() > 0.55 + 0.28 * wf {
            return None;
        }
    }
    Some(w)
}

fn peel_tree_recursive(
    nodes: &[(f64, u32)],
    tol: f64,
    max_j_hz: f64,
    budget: &mut usize,
) -> Option<Vec<f64>> {
    if *budget == 0 {
        return None;
    }
    *budget -= 1;

    if nodes.len() == 1 && nodes[0].1 == 1 {
        return Some(Vec::new());
    }
    let len = nodes.len();
    if len < 2 || nodes[0].1 != 1 || nodes[len - 1].1 != 1 {
        return None;
    }

    let j_left = nodes[0].0 - nodes[1].0;
    let j_right = nodes[len - 2].0 - nodes[len - 1].0;
    if (j_left - j_right).abs() > 1.45 * tol {
        return None;
    }
    let j_cand = 0.5 * (j_left + j_right);
    if !(0.20..=max_j_hz).contains(&j_cand) {
        return None;
    }

    let mut rem: Vec<u32> = nodes.iter().map(|n| n.1).collect();
    let mut parents: Vec<(f64, u32)> = Vec::with_capacity(len);
    let mut j_weighted_sum = 0.0_f64;
    let mut j_weight_total = 0u32;

    match_step_pairs(
        nodes,
        &mut rem,
        0,
        j_cand,
        tol,
        max_j_hz,
        &mut parents,
        &mut j_weighted_sum,
        &mut j_weight_total,
        budget,
    )
}

#[allow(clippy::too_many_arguments)]
fn match_step_pairs(
    nodes: &[(f64, u32)],
    rem: &mut [u32],
    start_idx: usize,
    j_cand: f64,
    tol: f64,
    max_j_hz: f64,
    parents: &mut Vec<(f64, u32)>,
    j_weighted_sum: &mut f64,
    j_weight_total: &mut u32,
    budget: &mut usize,
) -> Option<Vec<f64>> {
    let mut idx = start_idx;
    while idx < rem.len() && rem[idx] == 0 {
        idx += 1;
    }
    if idx >= rem.len() {
        if *j_weight_total == 0 {
            return None;
        }
        let j_step = *j_weighted_sum / f64::from(*j_weight_total);
        if !(0.20..=max_j_hz).contains(&j_step) {
            return None;
        }
        let merged = merge_parent_nodes(parents, 0.45 * tol);
        let mut tail = peel_tree_recursive(&merged, tol, max_j_hz, budget)?;
        tail.push(j_step);
        return Some(tail);
    }

    let need = rem[idx];
    let f_hi = nodes[idx].0;
    let mut cands: Vec<(usize, f64)> = Vec::new();
    for p in (idx + 1)..nodes.len() {
        if rem[p] < need {
            continue;
        }
        let diff = f_hi - nodes[p].0;
        if diff > j_cand + 1.45 * tol {
            break;
        }
        if (diff - j_cand).abs() <= 1.45 * tol {
            cands.push((p, (diff - j_cand).abs()));
        }
    }
    cands.sort_by(|a, b| a.1.total_cmp(&b.1));

    for (p, _) in cands.into_iter().take(2) {
        let step_j = f_hi - nodes[p].0;
        let mid_f = 0.5 * (f_hi + nodes[p].0);
        rem[idx] = 0;
        rem[p] -= need;
        parents.push((mid_f, need));
        *j_weighted_sum += step_j * f64::from(need);
        *j_weight_total += need;

        if let Some(res) = match_step_pairs(
            nodes,
            rem,
            idx + 1,
            j_cand,
            tol,
            max_j_hz,
            parents,
            j_weighted_sum,
            j_weight_total,
            budget,
        ) {
            return Some(res);
        }

        *j_weight_total -= need;
        *j_weighted_sum -= step_j * f64::from(need);
        parents.pop();
        rem[p] += need;
        rem[idx] = need;
    }
    None
}

fn merge_parent_nodes(raw: &[(f64, u32)], merge_tol: f64) -> Vec<(f64, u32)> {
    let mut sorted = raw.to_vec();
    sorted.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut out: Vec<(f64, u32)> = Vec::with_capacity(sorted.len());
    for (f, w) in sorted {
        if w == 0 {
            continue;
        }
        if let Some(last) = out.last_mut()
            && (last.0 - f).abs() <= merge_tol
        {
            let tot = last.1 + w;
            last.0 = (last.0 * f64::from(last.1) + f * f64::from(w)) / f64::from(tot);
            last.1 = tot;
            continue;
        }
        out.push((f, w));
    }
    out
}

fn group_peeled_couplings(sorted_desc_js: &[f64], tol: f64) -> (String, Vec<f64>) {
    if sorted_desc_js.is_empty() {
        return ("m".to_string(), Vec::new());
    }
    let mut groups: Vec<Vec<f64>> = Vec::new();
    for &j in sorted_desc_js {
        if let Some(last_grp) = groups.last_mut() {
            let mean = last_grp.iter().sum::<f64>() / last_grp.len() as f64;
            if (mean - j).abs() <= tol {
                last_grp.push(j);
                continue;
            }
        }
        groups.push(vec![j]);
    }

    let mut label = String::new();
    let mut out_js = Vec::with_capacity(groups.len());
    for grp in &groups {
        let mean_j = grp.iter().sum::<f64>() / grp.len() as f64;
        let token = match grp.len() {
            1 => "d",
            2 => "t",
            3 => "q",
            4 => "p",
            5 => "sext",
            6 => "sept",
            7 => "oct",
            8 => "non",
            _ => return ("m".to_string(), Vec::new()),
        };
        label.push_str(token);
        out_js.push(mean_j);
    }
    (label, out_js)
}

fn verify_forward_stick_lattice(
    center_hz: f64,
    couplings_hz: &[f64],
    observed_lines_hz: &[f64],
    tol: f64,
) -> bool {
    let mut sticks: Vec<(f64, u32)> = vec![(center_hz, 1)];
    for &j in couplings_hz {
        let half = 0.5 * j;
        let mut next = Vec::with_capacity(sticks.len() * 2);
        for &(f, w) in &sticks {
            next.push((f + half, w));
            next.push((f - half, w));
        }
        sticks = merge_parent_nodes(&next, 0.30_f64.min(0.45 * tol));
    }
    if sticks.len() != observed_lines_hz.len() {
        return false;
    }
    sticks
        .iter()
        .zip(observed_lines_hz)
        .all(|((f_sim, _), &f_obs)| (*f_sim - f_obs).abs() <= 1.50 * tol)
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

/// Detected `13C` heteronuclear multiplet group (`-CF3` quartet, `-CF2-` triplet,
/// `C–F`/`C–P` doublet, or `dd`) or ordinary uncoupled carbon singlet.
#[derive(Debug, Clone)]
struct C13ClusterSpec {
    peak_indices: Vec<usize>,
    is_contiguous: bool,
    multiplicity: String,
    j_hz: Vec<f64>,
}

/// Detect heteronuclear `19F`/`31P`-coupled `13C` multiplets (`18.0..=max_hz` Hz, default up to
/// `320.0 Hz`) on a sorted (descending Hz) `13C` peak list without shattering `-CF3` (`q`),
/// `-CF2-` (`t`), or `C–F`/`C–P` (`d`/`dd`) signals into fake carbon singlets, even when an
/// unrelated carbon singlet is interleaved inside a wide `-CF3` quartet.
fn group_c13_heteronuclear_clusters(
    peaks: &[Peak1D],
    cfg: &MultipletConfig,
    phase_edited: bool,
) -> Vec<C13ClusterSpec> {
    let m = peaks.len();
    if m == 0 {
        return Vec::new();
    }
    if is_explicit_c13_f_p_decoupled(cfg.nucleus.as_deref(), cfg.pulprog.as_deref()) {
        return (0..m)
            .map(|i| C13ClusterSpec {
                peak_indices: vec![i],
                is_contiguous: true,
                multiplicity: "s".to_string(),
                j_hz: Vec::new(),
            })
            .collect();
    }

    let min_j_hz = 18.0_f64;
    let max_j_hz = if cfg.max_cluster_hz.is_finite() && cfg.max_cluster_hz > 320.0 {
        cfg.max_cluster_hz
    } else {
        320.0
    };
    let j_tol = if cfg.j_tolerance_hz.is_finite() && cfg.j_tolerance_hz > 0.0 {
        cfg.j_tolerance_hz.max(1.0)
    } else {
        1.2
    };
    let explicit_hetero = cfg.max_cluster_hz >= 18.0
        || is_explicit_hetero_coupled_c13(
            cfg.nucleus.as_deref().unwrap_or(""),
            cfg.pulprog.as_deref().unwrap_or(""),
        );

    let same_sign = |a: usize, b: usize| -> bool {
        !phase_edited || ((peaks[a].intensity < 0.0) == (peaks[b].intensity < 0.0))
    };

    let mut claimed = vec![false; m];
    let mut specs: Vec<C13ClusterSpec> = Vec::new();

    // 1. 4-line 1:3:3:1 quartets (-CF3, 1J_CF ~ 245-290 Hz or 2J_CF ~ 28-45 Hz).
    loop {
        let mut best_q: Option<([usize; 4], f64, f64)> = None;
        for i0 in 0..m {
            if claimed[i0] {
                continue;
            }
            for i1 in (i0 + 1)..m {
                if claimed[i1] || !same_sign(i0, i1) {
                    continue;
                }
                let d01 = peaks[i0].hz_unrounded - peaks[i1].hz_unrounded;
                if d01 < min_j_hz {
                    continue;
                }
                if d01 > max_j_hz {
                    break;
                }
                for i2 in (i1 + 1)..m {
                    if claimed[i2] || !same_sign(i0, i2) {
                        continue;
                    }
                    let d12 = peaks[i1].hz_unrounded - peaks[i2].hz_unrounded;
                    if d12 > d01 + j_tol {
                        break;
                    }
                    if (d12 - d01).abs() > j_tol || !(min_j_hz..=max_j_hz).contains(&d12) {
                        continue;
                    }
                    for i3 in (i2 + 1)..m {
                        if claimed[i3] || !same_sign(i0, i3) {
                            continue;
                        }
                        let d23 = peaks[i2].hz_unrounded - peaks[i3].hz_unrounded;
                        if d23 > d01 + j_tol {
                            break;
                        }
                        let d_min = d01.min(d12).min(d23);
                        let d_max = d01.max(d12).max(d23);
                        if d_max - d_min > j_tol || !(min_j_hz..=max_j_hz).contains(&d23) {
                            continue;
                        }
                        let h0 = peaks[i0].intensity.abs();
                        let h1 = peaks[i1].intensity.abs();
                        let h2 = peaks[i2].intensity.abs();
                        let h3 = peaks[i3].intensity.abs();
                        let outer = 0.5 * (h0 + h3);
                        let inner = 0.5 * (h1 + h2);
                        let ratio = inner / outer.max(1e-30);
                        let inner_sym = h1.min(h2) / h1.max(h2).max(1e-30);
                        let outer_sym = h0.min(h3) / h0.max(h3).max(1e-30);
                        if (1.75..=4.80).contains(&ratio) && inner_sym >= 0.60 && outer_sym >= 0.45
                        {
                            let j_mean = (d01 + d12 + d23) / 3.0;
                            let err = (d_max - d_min) / j_tol + ((ratio - 3.0).abs() / 3.0);
                            if best_q.is_none_or(|(_, _, b_err)| err < b_err) {
                                best_q = Some(([i0, i1, i2, i3], j_mean, err));
                            }
                        }
                    }
                }
            }
        }
        let Some((idxs, j_mean, _)) = best_q else {
            break;
        };
        for &idx in &idxs {
            claimed[idx] = true;
        }
        let is_contig = idxs[3] - idxs[0] == 3;
        specs.push(C13ClusterSpec {
            peak_indices: idxs.to_vec(),
            is_contiguous: is_contig,
            multiplicity: "q".to_string(),
            j_hz: vec![j_mean],
        });
    }

    // 2. 3-line 1:2:1 triplets (-CF2-, 1J_CF ~ 230-265 Hz or 2J_CF ~ 18-40 Hz;
    //    strictly excludes 1:1:1 deuterated solvent triplets whose wing/center ratio is ~1.0).
    loop {
        let mut best_t: Option<([usize; 3], f64, f64)> = None;
        for i0 in 0..m {
            if claimed[i0] {
                continue;
            }
            for i1 in (i0 + 1)..m {
                if claimed[i1] || !same_sign(i0, i1) {
                    continue;
                }
                let d01 = peaks[i0].hz_unrounded - peaks[i1].hz_unrounded;
                if d01 < min_j_hz {
                    continue;
                }
                if d01 > max_j_hz {
                    break;
                }
                for i2 in (i1 + 1)..m {
                    if claimed[i2] || !same_sign(i0, i2) {
                        continue;
                    }
                    let d12 = peaks[i1].hz_unrounded - peaks[i2].hz_unrounded;
                    if d12 > d01 + j_tol {
                        break;
                    }
                    if (d01 - d12).abs() > j_tol || !(min_j_hz..=max_j_hz).contains(&d12) {
                        continue;
                    }
                    let h0 = peaks[i0].intensity.abs();
                    let h1 = peaks[i1].intensity.abs();
                    let h2 = peaks[i2].intensity.abs();
                    let r0 = h0 / h1.max(1e-30);
                    let r2 = h2 / h1.max(1e-30);
                    let wing_sym = h0.min(h2) / h0.max(h2).max(1e-30);
                    if (0.28..=0.72).contains(&r0)
                        && (0.28..=0.72).contains(&r2)
                        && wing_sym >= 0.55
                    {
                        let j_mean = 0.5 * (d01 + d12);
                        let err = (d01 - d12).abs() / j_tol
                            + (0.5 * (r0 + r2) - 0.5).abs() * 2.0;
                        if best_t.is_none_or(|(_, _, b_err)| err < b_err) {
                            best_t = Some(([i0, i1, i2], j_mean, err));
                        }
                    }
                }
            }
        }
        let Some((idxs, j_mean, _)) = best_t else {
            break;
        };
        for &idx in &idxs {
            claimed[idx] = true;
        }
        let is_contig = idxs[2] - idxs[0] == 2;
        specs.push(C13ClusterSpec {
            peak_indices: idxs.to_vec(),
            is_contiguous: is_contig,
            multiplicity: "t".to_string(),
            j_hz: vec![j_mean],
        });
    }

    // 3. 4-line 1:1:1:1 `dd` and 2-line 1:1 `d` (C-F / C-P doublets in 13C{1H} or explicit mode).
    if !phase_edited || explicit_hetero {
        // 3a. Contiguous 4-line 1:1:1:1 `dd`
        let mut i = 0usize;
        while i + 3 < m {
            if !claimed[i]
                && !claimed[i + 1]
                && !claimed[i + 2]
                && !claimed[i + 3]
                && same_sign(i, i + 1)
                && same_sign(i, i + 2)
                && same_sign(i, i + 3)
            {
                let d12 = peaks[i].hz_unrounded - peaks[i + 1].hz_unrounded;
                let d34 = peaks[i + 2].hz_unrounded - peaks[i + 3].hz_unrounded;
                let d13 = peaks[i].hz_unrounded - peaks[i + 2].hz_unrounded;
                let d24 = peaks[i + 1].hz_unrounded - peaks[i + 3].hz_unrounded;
                let hs = [
                    peaks[i].intensity.abs(),
                    peaks[i + 1].intensity.abs(),
                    peaks[i + 2].intensity.abs(),
                    peaks[i + 3].intensity.abs(),
                ];
                let h_min = hs.iter().copied().fold(f64::INFINITY, f64::min);
                let h_max = hs.iter().copied().fold(0.0_f64, f64::max).max(1e-30);
                let mut j_big = 0.5 * (d13 + d24);
                let mut j_small = 0.5 * (d12 + d34);
                if j_small > j_big {
                    std::mem::swap(&mut j_big, &mut j_small);
                }
                if (d12 - d34).abs() <= j_tol
                    && (d13 - d24).abs() <= j_tol
                    && (min_j_hz..=max_j_hz).contains(&j_small)
                    && (min_j_hz..=max_j_hz).contains(&j_big)
                    && (j_big - j_small) > j_tol
                    && h_min / h_max >= 0.78
                {
                    for slot in &mut claimed[i..=(i + 3)] {
                        *slot = true;
                    }
                    specs.push(C13ClusterSpec {
                        peak_indices: vec![i, i + 1, i + 2, i + 3],
                        is_contiguous: true,
                        multiplicity: "dd".to_string(),
                        j_hz: vec![j_big, j_small],
                    });
                    i += 4;
                    continue;
                }
            }
            i += 1;
        }

        // 3b. Symmetric 1:1 `C-F` / `C-P` doublets (`18..=320 Hz`), matched greedily by best 1:1 ratio.
        let min_doublet_sym = if explicit_hetero { 0.65 } else { 0.82 };
        let mut doublet_cands: Vec<(usize, usize, f64, f64)> = Vec::new();
        for a in 0..(m.saturating_sub(1)) {
            if claimed[a] {
                continue;
            }
            // Allow skipping at most 1 already-claimed or interleaved peak when explicit_hetero,
            // otherwise require adjacent unclaimed peaks in 13C{1H}.
            let max_b = if explicit_hetero {
                (a + 2).min(m - 1)
            } else {
                a + 1
            };
            for b in (a + 1)..=max_b {
                if claimed[b] || !same_sign(a, b) {
                    continue;
                }
                let d = peaks[a].hz_unrounded - peaks[b].hz_unrounded;
                if !(min_j_hz..=max_j_hz).contains(&d) {
                    continue;
                }
                let ha = peaks[a].intensity.abs();
                let hb = peaks[b].intensity.abs();
                let sym = ha.min(hb) / ha.max(hb).max(1e-30);
                if sym >= min_doublet_sym {
                    doublet_cands.push((a, b, d, sym));
                }
            }
        }
        doublet_cands.sort_by(|x, y| y.3.total_cmp(&x.3).then_with(|| x.2.total_cmp(&y.2)));
        for (a, b, d, _) in doublet_cands {
            if claimed[a] || claimed[b] {
                continue;
            }
            claimed[a] = true;
            claimed[b] = true;
            specs.push(C13ClusterSpec {
                peak_indices: vec![a, b],
                is_contiguous: b - a == 1,
                multiplicity: "d".to_string(),
                j_hz: vec![d],
            });
        }
    }

    // 4. Remaining unclaimed 13C singlets.
    for (idx, &is_claimed) in claimed.iter().enumerate() {
        if !is_claimed {
            let mult = if phase_edited && peaks[idx].intensity < 0.0 {
                "CH2 (inv)".to_string()
            } else {
                "s".to_string()
            };
            specs.push(C13ClusterSpec {
                peak_indices: vec![idx],
                is_contiguous: true,
                multiplicity: mult,
                j_hz: Vec::new(),
            });
        }
    }

    // Sort descending by multiplet center frequency so M1, M2, ... follow high->low ppm order.
    specs.sort_by(|a, b| {
        let ca = 0.5
            * (peaks[a.peak_indices[0]].hz_unrounded
                + peaks[*a.peak_indices.last().unwrap()].hz_unrounded);
        let cb = 0.5
            * (peaks[b.peak_indices[0]].hz_unrounded
                + peaks[*b.peak_indices.last().unwrap()].hz_unrounded);
        cb.total_cmp(&ca)
    });
    specs
}

/// Adaptive `1H` `2J_HF` (`~40–62 Hz`) isomorphic sub-multiplet merger.
///
/// Merges two adjacent `1H` sub-clusters separated by `40.0..=62.0 Hz` with matching internal
/// splittings and `1:1` symmetric amplitude (`-CH2F` / `-CHF-`), or three isomorphic sub-clusters
/// with equal `40.0..=62.0 Hz` spacings and `1:2:1` amplitude (`-CHF2`), even when default
/// `max_cluster_hz = 18.5` was used. Returns `(merged_clusters, was_hf_merged)`.
fn merge_adaptive_1h_hf_clusters(
    clusters: Vec<Vec<Peak1D>>,
    j_tol: f64,
    phase_edited: bool,
) -> (Vec<Vec<Peak1D>>, Vec<bool>) {
    let tol = if j_tol.is_finite() && j_tol > 0.0 {
        j_tol.max(0.4)
    } else {
        0.6
    };
    let center_of = |c: &[Peak1D]| -> f64 {
        0.5 * (c.first().map_or(0.0, |p| p.hz_unrounded)
            + c.last().map_or(0.0, |p| p.hz_unrounded))
    };
    let amp_of = |c: &[Peak1D]| -> f64 { c.iter().map(|p| p.intensity.abs()).sum() };
    let isomorphic = |a: &[Peak1D], b: &[Peak1D]| -> bool {
        if a.len() != b.len() || a.is_empty() {
            return false;
        }
        if phase_edited && ((a[0].intensity < 0.0) != (b[0].intensity < 0.0)) {
            return false;
        }
        a.windows(2)
            .zip(b.windows(2))
            .all(|(wa, wb)| ((wa[0].hz_unrounded - wa[1].hz_unrounded) - (wb[0].hz_unrounded - wb[1].hz_unrounded)).abs() <= 1.5 * tol)
    };

    let mut out: Vec<Vec<Peak1D>> = Vec::with_capacity(clusters.len());
    let mut flags: Vec<bool> = Vec::with_capacity(clusters.len());
    let mut i = 0usize;
    while i < clusters.len() {
        // 1. Check 3-way 1:2:1 `-CHF2` (`2J_HF` ~ 40..62 Hz)
        if i + 2 < clusters.len()
            && isomorphic(&clusters[i], &clusters[i + 1])
            && isomorphic(&clusters[i + 1], &clusters[i + 2])
        {
            let d1 = center_of(&clusters[i]) - center_of(&clusters[i + 1]);
            let d2 = center_of(&clusters[i + 1]) - center_of(&clusters[i + 2]);
            let a0 = amp_of(&clusters[i]);
            let a1 = amp_of(&clusters[i + 1]).max(1e-30);
            let a2 = amp_of(&clusters[i + 2]);
            if (40.0..=62.0).contains(&d1)
                && (40.0..=62.0).contains(&d2)
                && (d1 - d2).abs() <= 1.5 * tol
                && (0.28..=0.75).contains(&(a0 / a1))
                && (0.28..=0.75).contains(&(a2 / a1))
            {
                let mut merged = clusters[i].clone();
                merged.extend_from_slice(&clusters[i + 1]);
                merged.extend_from_slice(&clusters[i + 2]);
                merged.sort_by(|x, y| y.hz_unrounded.total_cmp(&x.hz_unrounded));
                out.push(merged);
                flags.push(true);
                i += 3;
                continue;
            }
        }

        // 2. Check 2-way 1:1 `-CH2F` / `-CHF-` (`2J_HF` ~ 40..62 Hz)
        if i + 1 < clusters.len() && isomorphic(&clusters[i], &clusters[i + 1]) {
            let d = center_of(&clusters[i]) - center_of(&clusters[i + 1]);
            let a0 = amp_of(&clusters[i]);
            let a1 = amp_of(&clusters[i + 1]);
            let min_sym = if clusters[i].len() >= 2 { 0.68 } else { 0.80 };
            if (40.0..=62.0).contains(&d) && a0.min(a1) / a0.max(a1).max(1e-30) >= min_sym {
                let mut merged = clusters[i].clone();
                merged.extend_from_slice(&clusters[i + 1]);
                merged.sort_by(|x, y| y.hz_unrounded.total_cmp(&x.hz_unrounded));
                out.push(merged);
                flags.push(true);
                i += 2;
                continue;
            }
        }

        out.push(clusters[i].clone());
        flags.push(false);
        i += 1;
    }
    (out, flags)
}

/// Pick peaks, group them into valley-bounded multiplets, integrate each multiplet, classify
/// first-order multiplicities and extract `J` couplings from unrounded Hz line positions.
///
/// Nucleus- and pulse-program-aware:
/// * For `13C` (`cfg.nucleus`), applies `13C` solvent exclusion windows, detects heteronuclear
///   `19F`/`31P`-coupled `-CF3` (`q`), `-CF2-` (`t`), and `C–F`/`C–P` (`d`/`dd`) carbon multiplets
///   (`18–320 Hz`) while keeping uncoupled close carbon singlets separated, and leaves
///   `normalized_h = None`.
/// * For `1H`, supports up to 32-line recursive $2^k$ multiplet trees (`ddd`, `dddd`, `dq`, `qd`,
///   `tt`, `ddt`, `tdt`) plus adaptive `2J_HF` (`~42–58 Hz`) and configured `hetero_coupled_1h`
///   clustering.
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
    analyze_multiplets_from_peaks(spec, peaks, offset_ppm, sw_hz, sf_mhz, cfg)
}

fn analyze_multiplets_from_peaks(
    spec: &[f64],
    peaks: Vec<Peak1D>,
    offset_ppm: f64,
    sw_hz: f64,
    sf_mhz: f64,
    cfg: &MultipletConfig,
) -> Vec<Multiplet1D> {
    if peaks.is_empty() {
        return Vec::new();
    }

    let n = spec.len();
    let hz_per_bin = sw_hz / n as f64;
    let sigma = stride4_mad_sigma(spec).max(0.0);
    let is_c13 = is_c13_nucleus(cfg.nucleus.as_deref());
    let is_h1 = is_h1_or_unspecified_nucleus(cfg.nucleus.as_deref());
    let phase_edited = is_phase_edited_peak_picking(cfg.pulprog.as_deref());

    if is_c13 {
        // Precompute individual peak valley boundaries so interleaved heteronuclear quartets
        // never overlap an interior carbon singlet's integration window.
        let mut peak_valleys: Vec<usize> = Vec::with_capacity(peaks.len().saturating_sub(1));
        for pair in peaks.windows(2) {
            let a = pair[0].index;
            let b = pair[1].index;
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
            peak_valleys.push(best_k);
        }

        let c13_specs = group_c13_heteronuclear_clusters(&peaks, cfg, phase_edited);
        let mut out: Vec<Multiplet1D> = Vec::with_capacity(c13_specs.len());
        for spec_grp in c13_specs {
            let first_pi = spec_grp.peak_indices[0];
            let last_pi = *spec_grp.peak_indices.last().unwrap();
            let cluster: Vec<Peak1D> = spec_grp
                .peak_indices
                .iter()
                .map(|&pi| peaks[pi].clone())
                .collect();
            let lines_hz: Vec<f64> = cluster.iter().map(|p| p.hz_unrounded).collect();

            let (k_start, k_end, ppm_high, ppm_low, raw_area) = if spec_grp.is_contiguous {
                let hard_left = if first_pi == 0 {
                    0
                } else {
                    peak_valleys[first_pi - 1]
                };
                let hard_right = if last_pi + 1 >= peaks.len() {
                    n - 1
                } else {
                    peak_valleys[last_pi]
                };
                let (ks, ke) = find_cluster_bounds(
                    spec,
                    &cluster,
                    hard_left,
                    hard_right,
                    hz_per_bin,
                    sigma,
                );
                let reg = integrate_region(spec, offset_ppm, sw_hz, sf_mhz, ks, ke, true);
                (reg.k_start, reg.k_end, reg.ppm_high, reg.ppm_low, reg.raw_area)
            } else {
                let mut area_sum = 0.0_f64;
                let mut ks_min = usize::MAX;
                let mut ke_max = 0usize;
                let mut hi_ppm = f64::NEG_INFINITY;
                let mut lo_ppm = f64::INFINITY;
                for &pi in &spec_grp.peak_indices {
                    let hl = if pi == 0 { 0 } else { peak_valleys[pi - 1] };
                    let hr = if pi + 1 >= peaks.len() {
                        n - 1
                    } else {
                        peak_valleys[pi]
                    };
                    let single = std::slice::from_ref(&peaks[pi]);
                    let (ks, ke) = find_cluster_bounds(spec, single, hl, hr, hz_per_bin, sigma);
                    let reg = integrate_region(spec, offset_ppm, sw_hz, sf_mhz, ks, ke, true);
                    ks_min = ks_min.min(reg.k_start);
                    ke_max = ke_max.max(reg.k_end);
                    hi_ppm = hi_ppm.max(reg.ppm_high);
                    lo_ppm = lo_ppm.min(reg.ppm_low);
                    area_sum += reg.raw_area;
                }
                (ks_min, ke_max, hi_ppm, lo_ppm, area_sum)
            };

            let ppm_center = if cluster.len() == 1 {
                cluster[0].ppm
            } else {
                0.5 * (lines_hz[0] + lines_hz[lines_hz.len() - 1]) / sf_mhz
            };
            if !ppm_center.is_finite() {
                continue;
            }
            let is_inverted = cluster.first().is_some_and(|p| p.intensity < 0.0);
            let multiplicity = if phase_edited
                && is_inverted
                && spec_grp.multiplicity != "CH2 (inv)"
            {
                format!("{} (inv)", spec_grp.multiplicity)
            } else {
                spec_grp.multiplicity
            };

            out.push(Multiplet1D {
                id: format!("M{}", out.len() + 1),
                k_start,
                k_end,
                ppm_center,
                ppm_high,
                ppm_low,
                raw_area,
                normalized_h: None,
                lines_hz,
                multiplicity,
                j_hz: spec_grp.j_hz,
            });
        }
        return out;
    }

    let max_cluster_hz = if !cfg.max_cluster_hz.is_finite() {
        0.0
    } else {
        cfg.max_cluster_hz.max(0.0)
    };

    let mut raw_clusters: Vec<Vec<Peak1D>> = Vec::new();
    if max_cluster_hz <= 0.0 {
        for pk in peaks {
            raw_clusters.push(vec![pk]);
        }
    } else {
        let mut current: Vec<Peak1D> = vec![peaks[0].clone()];
        for pk in peaks.into_iter().skip(1) {
            let (prev_hz, prev_neg) = current.last().map_or(
                (pk.hz_unrounded, pk.intensity < 0.0),
                |p| (p.hz_unrounded, p.intensity < 0.0),
            );
            let same_polarity = !phase_edited || (prev_neg == (pk.intensity < 0.0));
            if same_polarity && (prev_hz - pk.hz_unrounded).abs() <= max_cluster_hz {
                current.push(pk);
            } else {
                raw_clusters.push(current);
                current = vec![pk];
            }
        }
        raw_clusters.push(current);
    }

    let (clusters, hf_merged_flags) = if is_h1 && max_cluster_hz > 0.0 {
        merge_adaptive_1h_hf_clusters(raw_clusters, cfg.j_tolerance_hz, phase_edited)
    } else {
        let len = raw_clusters.len();
        (raw_clusters, vec![false; len])
    };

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

        let max_allowed_j = if is_h1 {
            if hf_merged_flags[ci] {
                max_cluster_hz.max(62.0)
            } else if max_cluster_hz >= 38.0 {
                max_cluster_hz
            } else {
                18.5
            }
        } else {
            max_cluster_hz.max(18.5)
        };

        let heights: Vec<f64> = cluster.iter().map(|p| p.intensity.abs()).collect();
        let (mut multiplicity, j_hz) =
            classify_multiplet_with_max_j(&lines_hz, &heights, cfg.j_tolerance_hz, max_allowed_j);
        if phase_edited && is_inverted {
            multiplicity = format!("{multiplicity} (neg)");
        }

        // Center ppm: midpoint of outer lines for symmetric first-order patterns (exact to
        // sub-bin precision); intensity-weighted centroid for complex `m`.
        let ppm_center = if multiplicity != "m" && !lines_hz.is_empty() {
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

    if let Some(total_h) = cfg.expected_total_h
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

/// Line-shape deconvolution-coupled 1D multiplet extractor wiring
/// [`crate::deconv::deconvolve_region`] into [`analyze_multiplets`].
///
/// Fits analytical pseudo-Voigt/Lorentzian line-shape components across active overlapping regions
/// so a residual solvent or trace-impurity singlet sitting inside an analyte multiplet window
/// (whether inside `impurity_windows` / solvent exclusion windows or detected blind via
/// centrosymmetric multiplet-tree restoration) is cleanly subtracted before peak picking,
/// integration, and recursive $2^k$ multiplet-tree classification.
#[must_use]
pub fn extract_multiplets_with_gsd(
    spec: &[f64],
    offset_ppm: f64,
    sw_hz: f64,
    sf_mhz: f64,
    solvent: &str,
    cfg: &MultipletConfig,
    impurity_windows: &[(f64, f64)],
) -> Vec<Multiplet1D> {
    let n = spec.len();
    let sw_ppm = sw_hz / sf_mhz;
    if n < 8
        || !offset_ppm.is_finite()
        || !(sw_hz.is_finite() && sw_hz > 0.0)
        || !(sf_mhz.is_finite() && sf_mhz > 0.0)
        || !(sw_ppm.is_finite() && sw_ppm > 0.0)
    {
        return Vec::new();
    }

    let ppm_per_bin = sw_ppm / n as f64;
    let ppm_axis: Vec<f64> = (0..n).map(|k| offset_ppm - k as f64 * ppm_per_bin).collect();

    let mut target_windows: Vec<(f64, f64)> = impurity_windows
        .iter()
        .copied()
        .filter(|(a, b)| a.is_finite() && b.is_finite())
        .map(|(a, b)| (a.min(b), a.max(b)))
        .collect();
    if cfg.exclude_solvent_and_ref {
        for (lo, hi) in solvent_exclusion_windows_for_nucleus(solvent, cfg.nucleus.as_deref()) {
            target_windows.push((lo.min(hi), lo.max(hi)));
        }
    }

    let min_snr = if cfg.snr_threshold.is_finite() {
        cfg.snr_threshold.clamp(3.0, 6.0)
    } else {
        5.0
    };
    let pad_ppm = (20.0 / sf_mhz).clamp(0.015, 0.25);
    let active_regions = detect_active_signal_regions(&ppm_axis, spec, min_snr, pad_ppm);
    if active_regions.is_empty() {
        return analyze_multiplets(spec, offset_ppm, sw_hz, sf_mhz, solvent, cfg);
    }

    let is_c13 = is_c13_nucleus(cfg.nucleus.as_deref());
    let is_h1 = is_h1_or_unspecified_nucleus(cfg.nucleus.as_deref());
    let max_j_for_tree = if is_c13 {
        320.0
    } else if is_h1 {
        if cfg.max_cluster_hz >= 38.0 {
            cfg.max_cluster_hz
        } else {
            18.5
        }
    } else {
        cfg.max_cluster_hz.max(18.5)
    };

    let deconv_cfg = DeconvConfig {
        model: LineShapeModel::PseudoVoigt,
        max_peaks: MAX_DECONV_PEAKS,
        min_snr,
        max_iterations: 80,
        sfo1_mhz: sf_mhz,
    };

    let mut to_subtract: Vec<DeconvPeak> = Vec::new();
    let mut gsd_rescued_regions: Vec<(f64, f64, Vec<DeconvPeak>)> = Vec::new();

    for &(reg_lo, reg_hi) in &active_regions {
        let touches_target = target_windows
            .iter()
            .any(|&(w_lo, w_hi)| reg_hi >= w_lo && reg_lo <= w_hi);
        let deconv = deconvolve_region(&ppm_axis, spec, (reg_lo, reg_hi), &deconv_cfg);
        let comps = &deconv.components;
        if comps.is_empty() {
            continue;
        }

        if comps.len() == 1 {
            if touches_target && is_in_windows(comps[0].center_ppm, &target_windows) {
                to_subtract.push(comps[0]);
            }
            continue;
        }

        let lines_all: Vec<f64> = comps.iter().map(|c| c.center_ppm * sf_mhz).collect();
        let amps_all: Vec<f64> = comps.iter().map(|c| c.amplitude).collect();
        let (all_mult, _) =
            classify_multiplet_with_max_j(&lines_all, &amps_all, cfg.j_tolerance_hz, max_j_for_tree);

        // If all components already form a clean multiplet and don't touch any exclusion window,
        // leave the multiplet intact!
        let all_in_target = !comps.is_empty()
            && comps
                .iter()
                .all(|c| is_in_windows(c.center_ppm, &target_windows));
        if all_mult != "m" && !touches_target {
            continue;
        }
        // Pure uncorrupted solvent multiplet (e.g. CDCl3 13C 1:1:1 triplet or DMSO-d5 1:2:3:2:1
        // quintet) sitting wholly inside a solvent exclusion window.
        if all_in_target && all_mult != "m" {
            to_subtract.extend_from_slice(comps);
            continue;
        }

        // Try removing a single contaminant singlet component `drop_idx` (prioritizing components
        // inside `target_windows`, or blind outlier components when `all_mult == "m"`) BEFORE
        // bulk window subtraction so an analyte multiplet straddling a wide solvent window
        // (such as 7.21..7.31 ppm in CDCl3) has only the intrusive CHCl3 singlet subtracted!
        if comps.len() >= 3 && (touches_target || all_mult == "m") {
            let mut candidate_drops: Vec<(usize, f64)> = Vec::new();
            let center_est = 0.5 * (lines_all[0] + lines_all[lines_all.len() - 1]);
            let median_fwhm = {
                let mut ws: Vec<f64> = comps.iter().map(|c| c.fwhm_hz).collect();
                ws.sort_by(|a, b| a.total_cmp(b));
                ws[ws.len() / 2].max(1e-6)
            };

            for (idx, c) in comps.iter().enumerate() {
                let in_win = is_in_windows(c.center_ppm, &target_windows);
                let f_hz = c.center_ppm * sf_mhz;
                let has_mirror = lines_all.iter().enumerate().any(|(j, &fj)| {
                    j != idx && ((f_hz - center_est) + (fj - center_est)).abs() <= 1.5 * cfg.j_tolerance_hz.max(0.5)
                });
                let width_ratio = (c.fwhm_hz / median_fwhm).max(median_fwhm / c.fwhm_hz.max(1e-6));
                if in_win || !has_mirror || width_ratio >= 1.25 || c.amplitude >= 1.35 * amps_all[0].min(*amps_all.last().unwrap()) {
                    let priority = (if in_win { 100.0 } else { 0.0 })
                        + (if !has_mirror { 10.0 } else { 0.0 })
                        + c.amplitude / amps_all[0].max(1e-30);
                    candidate_drops.push((idx, priority));
                }
            }
            candidate_drops.sort_by(|a, b| b.1.total_cmp(&a.1));

            let mut rescued_single = false;
            for (drop_idx, _) in candidate_drops {
                let retained: Vec<DeconvPeak> = comps
                    .iter()
                    .enumerate()
                    .filter_map(|(i, &c)| (i != drop_idx).then_some(c))
                    .collect();
                let rem_lines: Vec<f64> = retained.iter().map(|c| c.center_ppm * sf_mhz).collect();
                let rem_amps: Vec<f64> = retained.iter().map(|c| c.amplitude).collect();
                let (rem_mult, _) = classify_multiplet_with_max_j(
                    &rem_lines,
                    &rem_amps,
                    cfg.j_tolerance_hz,
                    max_j_for_tree,
                );
                if rem_mult != "m" {
                    to_subtract.push(comps[drop_idx]);
                    gsd_rescued_regions.push((reg_lo, reg_hi, retained));
                    rescued_single = true;
                    break;
                }
            }
            if rescued_single {
                continue;
            }
        }

        // Otherwise, subtract any components that explicitly fall inside `target_windows`.
        if touches_target {
            let mut retained = Vec::new();
            for &c in comps {
                if is_in_windows(c.center_ppm, &target_windows) {
                    to_subtract.push(c);
                } else {
                    retained.push(c);
                }
            }
            if !retained.is_empty() {
                gsd_rescued_regions.push((reg_lo, reg_hi, retained));
            }
        }
    }

    if to_subtract.is_empty() {
        return analyze_multiplets(spec, offset_ppm, sw_hz, sf_mhz, solvent, cfg);
    }

    let cleaned_spec = subtract_deconv_components(&ppm_axis, spec, &to_subtract);

    // Pick peaks on `cleaned_spec` WITHOUT dropping peaks in regions already cleaned by deconvolution
    // (so an analyte multiplet line sitting at 7.26 ppm in CDCl3 is preserved after CHCl3 subtraction!),
    // while still excluding un-rescued solvent/reference peaks elsewhere in the spectrum.
    let mut gsd_pick_cfg = cfg.clone();
    gsd_pick_cfg.exclude_solvent_and_ref = false;
    let raw_cleaned_peaks = pick_peaks_1d(
        &cleaned_spec,
        offset_ppm,
        sw_hz,
        sf_mhz,
        solvent,
        &gsd_pick_cfg,
    );

    let sigma = stride4_mad_sigma(&cleaned_spec).max(1e-30);
    let in_rescued = |ppm: f64| -> bool {
        gsd_rescued_regions
            .iter()
            .any(|&(lo, hi, _)| ppm >= lo && ppm <= hi)
    };

    let mut final_peaks: Vec<Peak1D> = raw_cleaned_peaks
        .into_iter()
        .filter(|p| {
            if in_rescued(p.ppm) {
                true
            } else {
                !is_in_windows(p.ppm, &target_windows)
            }
        })
        .collect();

    // For any deconvolution-rescued region where overlapping Lorentzian shoulders merged two analyte lines
    // on `cleaned_spec`, substitute the sub-bin deconvolved component centers & amplitudes directly.
    for (lo, hi, retained) in &gsd_rescued_regions {
        let picked_in_reg = final_peaks
            .iter()
            .filter(|p| p.ppm >= *lo && p.ppm <= *hi)
            .count();
        if picked_in_reg != retained.len() {
            final_peaks.retain(|p| !(p.ppm >= *lo && p.ppm <= *hi));
            for c in retained {
                let idx = ppm_to_clamped_bin(c.center_ppm, offset_ppm, sw_ppm, n);
                let snr = (c.amplitude.abs() / sigma).min(MAX_FINITE_SNR);
                final_peaks.push(Peak1D {
                    index: idx,
                    ppm: c.center_ppm,
                    hz_unrounded: c.center_ppm * sf_mhz,
                    intensity: c.amplitude,
                    snr,
                });
            }
        }
    }
    final_peaks.sort_by(|a, b| b.hz_unrounded.total_cmp(&a.hz_unrounded));

    analyze_multiplets_from_peaks(&cleaned_spec, final_peaks, offset_ppm, sw_hz, sf_mhz, cfg)
}

/// Resolution-aware reciprocal scalar-coupling closure audit (`|J_A - J_B| <= max(0.3, 1.5 * digital_res_hz)`).
///
/// Verifies whether two coupled spin partners report mutually consistent scalar coupling constants
/// within the spectrometer digital resolution (`sw_hz / n_points`). Rejects non-finite, zero, or
/// negative couplings and negative digital resolutions.
#[must_use]
pub fn check_reciprocal_j_closure(j_a_hz: f64, j_b_hz: f64, digital_res_hz: f64) -> bool {
    if !j_a_hz.is_finite()
        || !j_b_hz.is_finite()
        || !digital_res_hz.is_finite()
        || j_a_hz <= 0.0
        || j_b_hz <= 0.0
        || digital_res_hz < 0.0
    {
        return false;
    }
    let tol_hz = 0.3_f64.max(1.5 * digital_res_hz);
    (j_a_hz - j_b_hz).abs() <= tol_hz
}

/// Solvent/reference-masked spectral cosine similarity in `[-1.0, 1.0]`.
///
/// Excludes any bin whose chemical shift in `ppm_grid` lies inside `exclusion_windows`
/// (e.g. residual `CHCl3`, `H2O`, `DMSO-d5`, or `TMS`/`DSS`) so anti-duplication audits never
/// false-alarm on two distinct dilute spectra dominated by the same residual solvent peak.
/// Scale-normalized prior to accumulation so extreme finite amplitudes never overflow `f64`.
#[must_use]
pub fn spectral_cosine_masked(
    spec_a: &[f64],
    spec_b: &[f64],
    ppm_grid: &[f64],
    exclusion_windows: &[(f64, f64)],
) -> f64 {
    let n = spec_a.len().min(spec_b.len()).min(ppm_grid.len());
    if n == 0 {
        return 0.0;
    }
    let norm_windows: Vec<(f64, f64)> = exclusion_windows
        .iter()
        .copied()
        .filter(|(a, b)| a.is_finite() && b.is_finite())
        .map(|(a, b)| (a.min(b), a.max(b)))
        .collect();

    let mut max_a = 0.0_f64;
    let mut max_b = 0.0_f64;
    for i in 0..n {
        let ppm = ppm_grid[i];
        let a = spec_a[i];
        let b = spec_b[i];
        if !ppm.is_finite() || !a.is_finite() || !b.is_finite() {
            continue;
        }
        if is_in_windows(ppm, &norm_windows) {
            continue;
        }
        max_a = max_a.max(a.abs());
        max_b = max_b.max(b.abs());
    }
    if max_a <= 0.0 || max_b <= 0.0 {
        return 0.0;
    }

    let mut dot = 0.0_f64;
    let mut norm_a2 = 0.0_f64;
    let mut norm_b2 = 0.0_f64;
    for i in 0..n {
        let ppm = ppm_grid[i];
        let a = spec_a[i];
        let b = spec_b[i];
        if !ppm.is_finite() || !a.is_finite() || !b.is_finite() {
            continue;
        }
        if is_in_windows(ppm, &norm_windows) {
            continue;
        }
        let sa = a / max_a;
        let sb = b / max_b;
        dot += sa * sb;
        norm_a2 += sa * sa;
        norm_b2 += sb * sb;
    }

    let denom = norm_a2.sqrt() * norm_b2.sqrt();
    if !(denom.is_finite() && denom > 0.0 && dot.is_finite()) {
        return 0.0;
    }
    (dot / denom).clamp(-1.0, 1.0)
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
                    let mut finite_js: Vec<f64> = m
                        .j_hz
                        .iter()
                        .copied()
                        .filter(|j| j.is_finite() && *j > 0.0)
                        .collect();
                    finite_js.sort_by(|a, b| b.total_cmp(a));
                    if !finite_js.is_empty() && !note.contains("inv") {
                        let js_str: Vec<String> =
                            finite_js.into_iter().map(|j| format!("{j:.1}")).collect();
                        format!("{:.1} ({note}, J = {} Hz)", m.ppm_center, js_str.join(", "))
                    } else {
                        format!("{:.1} ({note})", m.ppm_center)
                    }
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

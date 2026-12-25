//! Nucleus-aware 1D heteronuclear NMR configuration, multiplet analysis, and publication-grade
//! experimental text formatting for `1H`, `13C`, `19F`, `31P`, `11B`, `15N`, and `29Si`.

use std::path::PathBuf;

use num_complex::Complex64;
use serde::{Deserialize, Serialize};

use crate::fft::FftCache;
use crate::multiplet::{
    ExperimentalFormatInput, ExperimentalStyle, Multiplet1D, MultipletConfig, Peak1D,
    analyze_multiplets, format_experimental_1d, integrate_region, pick_peaks_1d,
};
use crate::pipeline::{DspRecipe1D, Pipeline1D};
use crate::reference::{
    IUPAC_XI_1H, IUPAC_XI_11B, IUPAC_XI_13C, IUPAC_XI_15N, IUPAC_XI_19F, IUPAC_XI_29SI,
    IUPAC_XI_31P, iupac_xi_ratio, propagate_iupac_xi_sf, stride4_mad_sigma,
};

/// Characteristic scalar coupling (`J`) window for a specific spin-spin coupling pathway.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TypicalJWindow {
    /// Coupling pathway label (e.g. `"^3J_HH"`, `"^1J_CF"`, `"^2J_FF"`, `"^1J_PH"`).
    pub label: String,
    /// Lower bound of typical coupling magnitude (Hz).
    pub min_hz: f64,
    /// Upper bound of typical coupling magnitude (Hz).
    pub max_hz: f64,
}

/// Spectroscopic metadata and 1D processing defaults for an NMR-active nucleus.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NucleusSpec {
    /// Canonical ASCII nucleus label (`"1H"`, `"13C"`, `"19F"`, `"31P"`, `"11B"`, `"15N"`, `"29Si"`).
    pub canonical_label: String,
    /// Publication Unicode superscript label (`"¹H"`, `"¹³C"`, `"¹⁹F"`, `"³¹P"`, `"¹¹B"`, `"¹⁵N"`, `"²⁹Si"`).
    pub pretty_unicode: String,
    /// Exact IUPAC 2001 `Xi` frequency ratio (%) relative to `1H` TMS (`100.000000`).
    pub xi_ratio: f64,
    /// Default chemical-shift display/acquisition range `(low_ppm, high_ppm)`.
    pub default_ppm_range: (f64, f64),
    /// Default maximum line spacing (Hz) for multiplet clustering (`0.0` disables clustering).
    pub default_cluster_hz: f64,
    /// Whether quantitative proton-style integral reporting (`nH`) applies by default.
    pub supports_proton_integration: bool,
    /// IUPAC primary reference standard (e.g. `"TMS"`, `"CFCl3"`, `"85% H3PO4"`, `"BF3·OEt2"`).
    pub default_reference_compound: String,
    /// Representative scalar coupling windows (Hz) for this nucleus.
    pub typical_j_windows: Vec<TypicalJWindow>,
}

fn j_win(label: &str, min_hz: f64, max_hz: f64) -> TypicalJWindow {
    TypicalJWindow {
        label: label.to_string(),
        min_hz,
        max_hz,
    }
}

fn replace_unicode_superscripts(raw: &str) -> String {
    raw.chars()
        .map(|c| match c {
            '⁰' => '0',
            '¹' => '1',
            '²' => '2',
            '³' => '3',
            '⁴' => '4',
            '⁵' => '5',
            '⁶' => '6',
            '⁷' => '7',
            '⁸' => '8',
            '⁹' => '9',
            other => other,
        })
        .collect()
}

/// Normalize raw spectrometer/user nucleus strings into canonical ASCII isotope notation.
///
/// Examples:
/// * `"F19"`, `"19F"`, `"19f"`, `"<19F>"`, `"19F{1H}"`, `"¹⁹F"` -> `"19F"`
/// * `"P31"`, `"31P{1H}"`, `"³¹P"` -> `"31P"`
/// * `"B11"`, `"11b"`, `"¹¹B"` -> `"11B"`
/// * `"N15"`, `"15n"`, `"¹⁵N"` -> `"15N"`
/// * `"Si29"`, `"29si"`, `"29SI"`, `"²⁹Si"` -> `"29Si"`
/// * `"C13"`, `"13C{1H}"`, `"¹³C"` -> `"13C"`
/// * `"H1"`, `"1H"`, `"¹H"` -> `"1H"`
#[must_use]
pub fn normalize_nucleus(raw: &str) -> String {
    let ascii = replace_unicode_superscripts(raw);
    let trimmed = ascii.trim().trim_matches(['<', '>']).trim();
    if trimmed.is_empty() {
        return String::new();
    }
    // Strip optional decoupling annotation like `{1H}` or `{19F}`.
    let base = trimmed.split('{').next().unwrap_or(trimmed).trim();
    let compact: String = base
        .chars()
        .filter(|c| c.is_ascii_alphanumeric())
        .collect();
    match compact.to_ascii_uppercase().as_str() {
        "1H" | "H1" | "H" | "PROTON" => "1H".to_string(),
        "2H" | "H2" | "D" | "DEUTERIUM" => "2H".to_string(),
        "7LI" | "LI7" | "LI" | "LITHIUM" => "7Li".to_string(),
        "11B" | "B11" | "B" | "BORON" => "11B".to_string(),
        "13C" | "C13" | "C" | "CARBON" => "13C".to_string(),
        "15N" | "N15" | "N" | "NITROGEN" => "15N".to_string(),
        "19F" | "F19" | "F" | "FLUORINE" => "19F".to_string(),
        "29SI" | "SI29" | "SI" | "SILICON" => "29Si".to_string(),
        "31P" | "P31" | "P" | "PHOSPHORUS" => "31P".to_string(),
        _ => base.to_string(),
    }
}

/// Look up the full [`NucleusSpec`] for any supported 1D NMR nucleus
/// (`1H`, `13C`, `19F`, `31P`, `11B`, `15N`, `29Si`).
#[must_use]
pub fn nucleus_spec(nucleus: &str) -> Option<NucleusSpec> {
    match normalize_nucleus(nucleus).as_str() {
        "1H" => Some(NucleusSpec {
            canonical_label: "1H".to_string(),
            pretty_unicode: "¹H".to_string(),
            xi_ratio: IUPAC_XI_1H,
            default_ppm_range: (-1.0, 14.0),
            default_cluster_hz: 18.5,
            supports_proton_integration: true,
            default_reference_compound: "TMS".to_string(),
            typical_j_windows: vec![
                j_win("^3J_HH (vicinal)", 2.0, 18.0),
                j_win("^2J_HH (geminal)", 8.0, 18.5),
                j_win("^4J_HH (long-range)", 0.5, 3.0),
            ],
        }),
        "13C" => Some(NucleusSpec {
            canonical_label: "13C".to_string(),
            pretty_unicode: "¹³C".to_string(),
            xi_ratio: IUPAC_XI_13C,
            default_ppm_range: (-10.0, 220.0),
            default_cluster_hz: 0.0,
            supports_proton_integration: false,
            default_reference_compound: "TMS".to_string(),
            typical_j_windows: vec![
                j_win("^1J_CH", 120.0, 250.0),
                j_win("^1J_CF", 160.0, 350.0),
                j_win("^1J_CP", 30.0, 200.0),
            ],
        }),
        "19F" => Some(NucleusSpec {
            canonical_label: "19F".to_string(),
            pretty_unicode: "¹⁹F".to_string(),
            xi_ratio: IUPAC_XI_19F,
            default_ppm_range: (-250.0, 50.0),
            default_cluster_hz: 280.0,
            supports_proton_integration: false,
            default_reference_compound: "CFCl3".to_string(),
            typical_j_windows: vec![
                j_win("^2J_FF (geminal)", 150.0, 280.0),
                j_win("^1J_CF", 160.0, 280.0),
                j_win("^2J_HF", 42.0, 58.0),
                j_win("^3J_HF", 4.0, 35.0),
                j_win("^3J_FF", 5.0, 25.0),
            ],
        }),
        "31P" => Some(NucleusSpec {
            canonical_label: "31P".to_string(),
            pretty_unicode: "³¹P".to_string(),
            xi_ratio: IUPAC_XI_31P,
            default_ppm_range: (-200.0, 250.0),
            default_cluster_hz: 800.0,
            supports_proton_integration: false,
            default_reference_compound: "85% H3PO4".to_string(),
            typical_j_windows: vec![
                j_win("^1J_PH", 180.0, 800.0),
                j_win("^1J_PF", 600.0, 1000.0),
                j_win("^2J_PP", 10.0, 80.0),
                j_win("^2J_PH", 5.0, 35.0),
                j_win("^3J_PH", 4.0, 25.0),
            ],
        }),
        "11B" => Some(NucleusSpec {
            canonical_label: "11B".to_string(),
            pretty_unicode: "¹¹B".to_string(),
            xi_ratio: IUPAC_XI_11B,
            default_ppm_range: (-80.0, 100.0),
            default_cluster_hz: 0.0,
            supports_proton_integration: false,
            default_reference_compound: "BF3·OEt2".to_string(),
            typical_j_windows: vec![
                j_win("^1J_BH", 75.0, 150.0),
                j_win("^1J_BF", 1.0, 40.0),
            ],
        }),
        "15N" => Some(NucleusSpec {
            canonical_label: "15N".to_string(),
            pretty_unicode: "¹⁵N".to_string(),
            xi_ratio: IUPAC_XI_15N,
            default_ppm_range: (0.0, 450.0),
            default_cluster_hz: 110.0,
            supports_proton_integration: false,
            default_reference_compound: "liq. NH3".to_string(),
            typical_j_windows: vec![
                j_win("^1J_NH", 65.0, 110.0),
                j_win("^2J_NH", 1.0, 15.0),
                j_win("^1J_NC", 5.0, 25.0),
            ],
        }),
        "29Si" => Some(NucleusSpec {
            canonical_label: "29Si".to_string(),
            pretty_unicode: "²⁹Si".to_string(),
            xi_ratio: IUPAC_XI_29SI,
            default_ppm_range: (-150.0, 60.0),
            default_cluster_hz: 0.0,
            supports_proton_integration: false,
            default_reference_compound: "TMS".to_string(),
            typical_j_windows: vec![
                j_win("^1J_SiH", 180.0, 380.0),
                j_win("^1J_SiF", 160.0, 350.0),
                j_win("^2J_SiH", 4.0, 12.0),
            ],
        }),
        _ => None,
    }
}

/// Return the [`NucleusSpec`] catalog for all 7 supported 1D NMR nuclei
/// (`1H`, `13C`, `19F`, `31P`, `11B`, `15N`, `29Si`).
#[must_use]
pub fn supported_nuclei() -> Vec<NucleusSpec> {
    ["1H", "13C", "19F", "31P", "11B", "15N", "29Si"]
        .into_iter()
        .filter_map(nucleus_spec)
        .collect()
}

/// Propagate a `1H` 0-ppm reference frequency (MHz) to any normalized heteronucleus via the
/// unified IUPAC 2001 `Xi` scale.
#[must_use]
pub fn iupac_indirect_reference_sf(sf_1h_mhz: f64, target_nucleus: &str) -> Option<f64> {
    if !(sf_1h_mhz.is_finite() && sf_1h_mhz > 0.0) {
        return None;
    }
    let canon = normalize_nucleus(target_nucleus);
    propagate_iupac_xi_sf(sf_1h_mhz, &canon)
}

/// Result of unified IUPAC 2001/2008 `Xi`-scale indirect chemical-shift referencing
/// propagated from a `1H` reference experiment across sibling Bruker `expno` folders.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct IupacXiReferenceResult {
    /// Canonical target nucleus label (e.g. `"19F"`, `"31P"`, `"11B"`, `"15N"`, `"29Si"`, `"13C"`).
    pub target_nucleus: String,
    /// Exact IUPAC 2001/2008 `Xi` frequency ratio (%) relative to `1H` TMS (`100.000000`).
    pub xi_ratio_pct: f64,
    /// IUPAC primary reference compound for `target_nucleus` (e.g. `"CFCl3"`, `"85% H3PO4"`).
    pub reference_compound: String,
    /// Locked `1H` 0-ppm reference frequency `SF(1H)` (MHz).
    pub sf_1h_mhz: f64,
    /// Basic `1H` transmitter base frequency `BF1(1H)` (MHz), when supplied.
    pub bf1_1h_mhz: Option<f64>,
    /// Exact IUPAC `Xi`-locked 0-ppm reference frequency `SF(X) = SF(1H) * (Xi_X / 100)` (MHz).
    pub sf_x_mhz: f64,
    /// Prior uncalibrated reference frequency `SF(X)` or `BF1(X)` (MHz) of the target experiment.
    pub previous_sf_x_mhz: f64,
    /// Reference offset shift `SR(X) = (sf_x_mhz - previous_sf_x_mhz) * 1e6` (Hz).
    pub sr_x_hz: f64,
    /// Additive chemical-shift correction (ppm) to add to the target spectrum's `offset_ppm`:
    /// `((previous_sf_x_mhz - sf_x_mhz) / sf_x_mhz) * 1e6`.
    pub delta_ppm_correction: f64,
}

/// Propagate a calibrated `1H` 0-ppm reference frequency (`sf_1h_mhz`, plus optional `bf1_1h_mhz`)
/// to any heteronucleus (`19F`, `31P`, `11B`, `15N`, `29Si`, `13C`, `2H`, `7Li`, `1H`), returning
/// the exact IUPAC 2001/2008 `Xi`-locked `sf_x_mhz` and additive `delta_ppm_correction`.
///
/// When `current_sf_x_mhz` (the target experiment's `procs.sf` or `acqus.bf1`) is `None`, falls
/// back to `bf1_1h_mhz * (Xi_X / 100.0)` if `bf1_1h_mhz` is `Some`, or `sf_x_mhz` (`0.0 ppm`
/// delta) otherwise.
#[must_use]
pub fn propagate_iupac_xi_reference(
    sf_1h_mhz: f64,
    bf1_1h_mhz: Option<f64>,
    target_nucleus: &str,
    current_sf_x_mhz: Option<f64>,
) -> Option<IupacXiReferenceResult> {
    if !(sf_1h_mhz.is_finite() && sf_1h_mhz > 0.0) {
        return None;
    }
    let canon = normalize_nucleus(target_nucleus);
    let xi = iupac_xi_ratio(&canon)?;
    let sf_x_mhz = sf_1h_mhz * (xi / 100.0);
    if !(sf_x_mhz.is_finite() && sf_x_mhz > 0.0) {
        return None;
    }
    let clean_bf1_1h = bf1_1h_mhz.filter(|&v| v.is_finite() && v > 0.0);
    let previous_sf_x_mhz = if let Some(cur) = current_sf_x_mhz.filter(|&v| v.is_finite() && v > 0.0)
    {
        cur
    } else if let Some(b1h) = clean_bf1_1h {
        b1h * (xi / 100.0)
    } else {
        sf_x_mhz
    };
    let delta_ppm_correction = ((previous_sf_x_mhz - sf_x_mhz) / sf_x_mhz) * 1.0e6;
    let sr_x_hz = (sf_x_mhz - previous_sf_x_mhz) * 1.0e6;
    if !(delta_ppm_correction.is_finite() && sr_x_hz.is_finite()) {
        return None;
    }
    let reference_compound = nucleus_spec(&canon)
        .map(|s| s.default_reference_compound)
        .unwrap_or_else(|| "TMS (Xi)".to_string());

    Some(IupacXiReferenceResult {
        target_nucleus: canon,
        xi_ratio_pct: xi,
        reference_compound,
        sf_1h_mhz,
        bf1_1h_mhz: clean_bf1_1h,
        sf_x_mhz,
        previous_sf_x_mhz,
        sr_x_hz,
        delta_ppm_correction,
    })
}

/// Propagate IUPAC `Xi` indirect referencing from a `1H` [`spectra_io::Bruker1D`] experiment
/// (optionally shifted by an additional Fulmer solvent residual `delta_1h_ppm`) to a sibling
/// heteronuclear [`spectra_io::Bruker1D`] experiment (`19F`, `31P`, `11B`, `15N`, `29Si`, `13C`).
#[must_use]
pub fn propagate_iupac_xi_between_experiments(
    ref_1h: &spectra_io::Bruker1D,
    delta_1h_ppm: Option<f64>,
    target_x: &spectra_io::Bruker1D,
) -> Option<IupacXiReferenceResult> {
    if normalize_nucleus(&ref_1h.acqus.nuc1) != "1H" {
        return None;
    }
    let base_sf_1h = ref_1h
        .procs()
        .map(|p| p.sf)
        .or(ref_1h.acq_params.sf_mhz)
        .unwrap_or(ref_1h.acqus.bf1);
    if !(base_sf_1h.is_finite() && base_sf_1h > 0.0) {
        return None;
    }
    let sf_1h_locked = match delta_1h_ppm.filter(|d| d.is_finite()) {
        Some(d) => {
            let denom = 1.0 + d * 1.0e-6;
            if denom <= 0.0 {
                return None;
            }
            base_sf_1h / denom
        }
        None => base_sf_1h,
    };
    let current_sf_x = target_x
        .procs()
        .map(|p| p.sf)
        .or(target_x.acq_params.sf_mhz)
        .unwrap_or(target_x.acqus.bf1);
    propagate_iupac_xi_reference(
        sf_1h_locked,
        Some(ref_1h.acqus.bf1),
        &target_x.acqus.nuc1,
        Some(current_sf_x),
    )
}

/// Automatically discover a sibling `1H` Bruker `expno` folder under the same parent study
/// directory (`<study>/<expno>`) and propagate its IUPAC 2001/2008 `Xi`-locked reference frequency
/// and `delta_ppm_correction` to `target_exp`.
///
/// When the sibling `1H` experiment lacks calibrated `pdata/<n>/procs` (`SF`), runs `Pipeline1D`
/// Fulmer solvent auto-referencing on the sibling `1H` FID first so raw acquisition folders lock
/// accurately too.
#[must_use]
pub fn propagate_iupac_xi_from_sibling_expno(
    target_exp: &spectra_io::Bruker1D,
) -> Option<(PathBuf, IupacXiReferenceResult)> {
    let study_dir = target_exp.dir.parent()?;
    let entries = std::fs::read_dir(study_dir).ok()?;
    let mut candidates: Vec<(Option<u32>, PathBuf)> = entries
        .filter_map(Result::ok)
        .filter_map(|e| {
            let p = e.path();
            if p == target_exp.dir {
                return None;
            }
            let sym = std::fs::symlink_metadata(&p).ok()?;
            if sym.file_type().is_symlink() || !sym.is_dir() {
                return None;
            }
            let num = e.file_name().to_str().and_then(|s| s.parse::<u32>().ok());
            Some((num, p))
        })
        .collect();

    // Prefer lowest numeric expno (e.g. `1`), then deterministic lexicographic order.
    candidates.sort_by(|(na, pa), (nb, pb)| match (na, nb) {
        (Some(a), Some(b)) => a.cmp(b).then_with(|| pa.cmp(pb)),
        (Some(_), None) => std::cmp::Ordering::Less,
        (None, Some(_)) => std::cmp::Ordering::Greater,
        (None, None) => pa.cmp(pb),
    });

    for (_, sib_dir) in candidates {
        let Ok(sib_exp) = spectra_io::Bruker1D::read_fast(&sib_dir) else {
            continue;
        };
        if normalize_nucleus(&sib_exp.acqus.nuc1) != "1H" {
            continue;
        }
        let delta_1h_ppm = if sib_exp.procs().is_some() {
            None
        } else if sib_exp.has_fid() {
            let mut pipe = Pipeline1D::new();
            pipe.process_bruker(&sib_exp, &DspRecipe1D::default())
                .ok()
                .and_then(|proc_1h| proc_1h.solvent_ref.map(|r| r.delta_ppm))
        } else {
            None
        };
        if let Some(res) =
            propagate_iupac_xi_between_experiments(&sib_exp, delta_1h_ppm, target_exp)
        {
            return Some((sib_dir, res));
        }
    }
    None
}

// ============================================================================
// 11B Probe/Borosilicate Glass Background Removal via Backward LP (`LPbr`)
// ============================================================================

/// Default `FWHM` threshold (Hz) inside the `-20..+20 ppm` borosilicate glass band triggering
/// the `ADV-4` non-quantitative overlap guardrail.
pub const DEFAULT_11B_NON_QUANT_FWHM_HZ: f64 = 300.0;

/// Default borosilicate glass background chemical-shift band `(low_ppm, high_ppm)`.
pub const DEFAULT_11B_GLASS_BAND_PPM: (f64, f64) = (-20.0, 20.0);

/// Configuration for `11B` probe/borosilicate glass background removal via first-points
/// backward Linear Prediction (`LPbr`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Lpbr11BConfig {
    /// Spectral width in Hz (`SW_h`).
    pub sw_hz: f64,
    /// `11B` spectrometer reference/observe frequency in MHz (`SF` or `SFO1`, e.g. `160.42`).
    pub sf_mhz: f64,
    /// Leftmost chemical shift (ppm) of the Bruker-ordered spectrum (`OFFSET`, highest ppm).
    pub offset_ppm: f64,
    /// Number of initial complex FID points corrupted by probe/borosilicate glass ringdown to
    /// reconstruct backward (`None` = auto-compute `round(0.50 ms * sw_hz)` clamped to `4..=64`).
    pub replace_points: Option<usize>,
    /// Number of clean tail complex FID points immediately after `replace_points` used to fit the
    /// AR model (`None` = `min(512, available_tail)`).
    pub fit_points: Option<usize>,
    /// Autoregressive model order (`None` = `12` clamped to `fit_points / 4`).
    pub ar_order: Option<usize>,
    /// Linewidth threshold (Hz) inside `glass_band_ppm` triggering the `ADV-4` non-quantitative
    /// overlap guardrail (default `300.0 Hz`).
    pub non_quant_fwhm_threshold_hz: f64,
    /// Borosilicate glass background chemical-shift band `(low_ppm, high_ppm)` (default `(-20.0, 20.0)`).
    pub glass_band_ppm: (f64, f64),
}

impl Default for Lpbr11BConfig {
    fn default() -> Self {
        Self {
            sw_hz: 32_084.0,
            sf_mhz: 160.419_87,
            offset_ppm: 100.0,
            replace_points: None,
            fit_points: None,
            ar_order: None,
            non_quant_fwhm_threshold_hz: DEFAULT_11B_NON_QUANT_FWHM_HZ,
            glass_band_ppm: DEFAULT_11B_GLASS_BAND_PPM,
        }
    }
}

impl Lpbr11BConfig {
    /// Build a [`Lpbr11BConfig`] from `sw_hz`, `sf_mhz`, and transmitter `carrier_ppm` (`O1P`).
    #[must_use]
    pub fn from_carrier(sw_hz: f64, sf_mhz: f64, carrier_ppm: f64) -> Self {
        let sw_ppm = if sf_mhz.is_finite() && sf_mhz > 0.0 {
            sw_hz / sf_mhz
        } else {
            200.0
        };
        Self {
            sw_hz,
            sf_mhz,
            offset_ppm: carrier_ppm + 0.5 * sw_ppm,
            ..Self::default()
        }
    }

    /// Build a [`Lpbr11BConfig`] directly from a [`spectra_io::Bruker1D`] experiment.
    #[must_use]
    pub fn for_bruker(exp: &spectra_io::Bruker1D) -> Self {
        let (offset_ppm, sw_hz, sf_mhz) = if let Some(pr) = exp.procs() {
            (pr.offset_ppm, pr.sw_p_hz, pr.sf)
        } else {
            let (left, _) = exp.acqus.raw_ppm_limits();
            (left, exp.acqus.sw_hz, exp.acqus.bf1)
        };
        Self {
            sw_hz,
            sf_mhz,
            offset_ppm,
            ..Self::default()
        }
    }
}

/// Broad `11B` analyte peak detected overlapping the borosilicate glass background region (`ADV-4`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GlassOverlapPeak11B {
    /// Observed peak center chemical shift (ppm).
    pub ppm: f64,
    /// Measured Lorentzian full-width at half-maximum (Hz).
    pub fwhm_hz: f64,
    /// Relative magnitude height (normalized to strongest peak in reconstructed spectrum).
    pub rel_height: f64,
}

/// Result of `11B` probe/borosilicate glass background stripping via first-points backward
/// Linear Prediction (`LPbr`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Lpbr11BResult {
    /// Complex FID with its first `replaced_points` regenerated by `LPbr`.
    pub cleaned_fid: Vec<Complex64>,
    /// Number of initial complex FID points replaced (`K`).
    pub replaced_points: usize,
    /// Number of clean tail points used for AR fitting (`L`).
    pub fit_points: usize,
    /// Effective AR model order (`p`).
    pub ar_order: usize,
    /// Number of unstable backward AR roots reflected inside the unit circle.
    pub reflected_roots: usize,
    /// `true` whenever an analyte peak with `FWHM > non_quant_fwhm_threshold_hz` (`300 Hz`)
    /// overlaps the borosilicate glass background band (`-20 to +20 ppm`, `ADV-4` guardrail).
    pub is_non_quantitative: bool,
    /// Broad peaks detected overlapping `glass_band_ppm` above the `FWHM` threshold.
    pub overlapping_broad_peaks: Vec<GlassOverlapPeak11B>,
    /// Diagnostic and `ADV-4` non-quantitative warnings.
    pub warnings: Vec<String>,
}

/// Pure-Rust Burg + Levinson-Durbin minimum-phase AR solver on a normalized complex slice `x`.
/// Fits `x[n] ≈ -sum_{j=0}^{order-1} coeffs[j] * x[n - 1 - j]` with guaranteed `|k_m| <= 1`.
fn fit_burg_levinson_durbin(x: &[Complex64], order: usize) -> Vec<Complex64> {
    if x.len() <= 2 || order == 0 {
        return Vec::new();
    }
    let eff_order = order.min(x.len() - 1);
    let mut forward = x.to_vec();
    let mut backward = x.to_vec();
    let power: f64 = forward.iter().map(Complex64::norm_sqr).sum();
    if !(power.is_finite() && power > 0.0) {
        return Vec::new();
    }
    let mut coeffs: Vec<Complex64> = Vec::with_capacity(eff_order);
    let mut prev: Vec<Complex64> = Vec::with_capacity(eff_order);

    for m in 1..=eff_order {
        let f = &mut forward[m..];
        let b = &mut backward[m - 1..x.len() - 1];
        let mut cross = Complex64::new(0.0, 0.0);
        let mut energy = 0.0_f64;
        for (fi, bi) in f.iter().zip(b.iter()) {
            cross += *fi * bi.conj();
            energy += fi.norm_sqr() + bi.norm_sqr();
        }
        if !energy.is_finite() || energy <= 1e-14 * power {
            break;
        }
        let mut k = (cross * -2.0) / energy;
        if !(k.re.is_finite() && k.im.is_finite()) {
            break;
        }
        let kn = k.norm();
        if kn > 1.0 {
            k /= kn;
        }
        for (fi, bi) in f.iter_mut().zip(b.iter_mut()) {
            let (f0, b0) = (*fi, *bi);
            *fi = f0 + k * b0;
            *bi = b0 + k.conj() * f0;
        }
        backward.copy_within(m - 1..x.len() - 1, m);

        prev.clear();
        prev.extend_from_slice(&coeffs);
        for (a, mirrored) in coeffs.iter_mut().zip(prev.iter().rev()) {
            *a += k * mirrored.conj();
        }
        coeffs.push(k);
    }
    coeffs
}

/// Fit backward covariance normal equations `u[j] ≈ -sum_{m=1}^p b[m-1] * u[j + m]` via Hermitian
/// Cholesky factorization (`L L^H b = -r`) with gentle Tikhonov regularization.
fn fit_backward_covariance_cholesky(u: &[Complex64], p: usize) -> Option<Vec<Complex64>> {
    let n = u.len();
    if p == 0 || n <= p + 2 {
        return None;
    }
    let rows = n - p;
    let mut g = vec![Complex64::new(0.0, 0.0); p * p];
    let mut rhs = vec![Complex64::new(0.0, 0.0); p];

    for j in 0..rows {
        let target = u[j];
        for r in 0..p {
            let ur_conj = u[j + 1 + r].conj();
            rhs[r] -= ur_conj * target;
            for c in r..p {
                g[r * p + c] += ur_conj * u[j + 1 + c];
            }
        }
    }
    let mut trace = 0.0_f64;
    for r in 0..p {
        trace += g[r * p + r].re.max(0.0);
    }
    if !(trace.is_finite() && trace > 0.0) {
        return None;
    }
    let ridge = (1.0e-8 * trace / p as f64).max(1.0e-15);
    for r in 0..p {
        g[r * p + r].re += ridge;
        g[r * p + r].im = 0.0;
        for c in 0..r {
            g[r * p + c] = g[c * p + r].conj();
        }
    }

    // Hermitian Cholesky G = L * L^H
    let mut l = vec![Complex64::new(0.0, 0.0); p * p];
    for i in 0..p {
        for j in 0..=i {
            let mut sum = g[i * p + j];
            for k in 0..j {
                sum -= l[i * p + k] * l[j * p + k].conj();
            }
            if i == j {
                if !(sum.re.is_finite() && sum.re > 1e-18) {
                    return None;
                }
                l[i * p + i] = Complex64::new(sum.re.sqrt(), 0.0);
            } else {
                l[i * p + j] = sum / l[j * p + j].re;
            }
        }
    }

    // Forward solve L * y = rhs
    let mut y = vec![Complex64::new(0.0, 0.0); p];
    for i in 0..p {
        let mut s = rhs[i];
        for k in 0..i {
            s -= l[i * p + k] * y[k];
        }
        y[i] = s / l[i * p + i].re;
    }

    // Backward solve L^H * b = y
    let mut b = vec![Complex64::new(0.0, 0.0); p];
    for i in (0..p).rev() {
        let mut s = y[i];
        for k in (i + 1)..p {
            s -= l[k * p + i].conj() * b[k];
        }
        let bi = s / l[i * p + i].re;
        if !(bi.re.is_finite() && bi.im.is_finite()) {
            return None;
        }
        b[i] = bi;
    }
    Some(b)
}

/// Evaluate monic complex polynomial `P(z) = z^p + c[0] z^{p-1} + ... + c[p-1]` and `P'(z)` via Horner.
fn eval_monic_poly_and_deriv(coeffs: &[Complex64], z: Complex64) -> (Complex64, Complex64) {
    let mut val = Complex64::new(1.0, 0.0);
    let mut deriv = Complex64::new(0.0, 0.0);
    for &c in coeffs {
        deriv = deriv * z + val;
        val = val * z + c;
    }
    (val, deriv)
}

/// Find all complex roots of `P(z) = z^p + c[0] z^{p-1} + ... + c[p-1]` via Aberth-Ehrlich iteration.
fn find_monic_poly_roots_aberth(coeffs: &[Complex64]) -> Option<Vec<Complex64>> {
    let p = coeffs.len();
    if p == 0 {
        return Some(Vec::new());
    }
    if p == 1 {
        return Some(vec![-coeffs[0]]);
    }
    let max_c = coeffs.iter().map(|c| c.norm()).fold(0.0_f64, f64::max);
    if !max_c.is_finite() {
        return None;
    }
    if max_c <= 1e-30 {
        return Some(vec![Complex64::new(0.0, 0.0); p]);
    }
    let radius = (1.0 + max_c).powf(1.0 / p as f64).clamp(0.25, 4.0);
    let mut roots: Vec<Complex64> = (0..p)
        .map(|k| {
            let angle =
                2.0 * std::f64::consts::PI * (k as f64) / (p as f64) + 0.137_29 * (k as f64 + 1.0);
            let r = radius * (0.85 + 0.3 * ((k % 3) as f64) / 2.0);
            Complex64::from_polar(r, angle)
        })
        .collect();

    for _ in 0..64 {
        let mut max_step = 0.0_f64;
        for i in 0..p {
            let zi = roots[i];
            let (pz, dpz) = eval_monic_poly_and_deriv(coeffs, zi);
            if pz.norm() <= 1e-14 {
                continue;
            }
            if dpz.norm() <= 1e-30 {
                continue;
            }
            let ratio = pz / dpz;
            let mut sum_inv = Complex64::new(0.0, 0.0);
            for (j, &zj) in roots.iter().enumerate() {
                if j != i {
                    let diff = zi - zj;
                    if diff.norm_sqr() > 1e-30 {
                        sum_inv += Complex64::new(1.0, 0.0) / diff;
                    }
                }
            }
            let denom = Complex64::new(1.0, 0.0) - ratio * sum_inv;
            let step = if denom.norm_sqr() > 1e-30 {
                ratio / denom
            } else {
                ratio
            };
            if !(step.re.is_finite() && step.im.is_finite()) {
                return None;
            }
            roots[i] -= step;
            max_step = max_step.max(step.norm());
        }
        if max_step <= 1e-12 {
            break;
        }
    }

    let tol = 1e-4 * (1.0 + max_c);
    for &r in &roots {
        if !(r.re.is_finite() && r.im.is_finite()) {
            return None;
        }
        let (pz, _) = eval_monic_poly_and_deriv(coeffs, r);
        if !pz.norm().is_finite() || pz.norm() > tol {
            return None;
        }
    }
    Some(roots)
}

/// Reconstruct monic polynomial coefficients `[c_1, ..., c_p]` from roots `[w_1, ..., w_p]`.
fn poly_coeffs_from_roots(roots: &[Complex64]) -> Vec<Complex64> {
    let p = roots.len();
    let mut poly = vec![Complex64::new(0.0, 0.0); p + 1];
    poly[0] = Complex64::new(1.0, 0.0);
    for (deg, &r) in roots.iter().enumerate() {
        for k in (1..=(deg + 1)).rev() {
            poly[k] = poly[k] - r * poly[k - 1];
        }
    }
    poly[1..].to_vec()
}

/// Audit the reconstructed `11B` spectrum for broad analyte peaks (`FWHM > threshold_hz`)
/// overlapping `glass_band_ppm` (`-20..+20 ppm`, `ADV-4` non-quantitative guardrail).
fn detect_11b_glass_band_broad_peaks(
    cleaned_fid: &[Complex64],
    cfg: &Lpbr11BConfig,
) -> Vec<GlassOverlapPeak11B> {
    let n_td = cleaned_fid.len();
    if n_td < 16
        || !(cfg.sw_hz.is_finite() && cfg.sw_hz > 0.0)
        || !(cfg.sf_mhz.is_finite() && cfg.sf_mhz > 0.0)
        || !cfg.offset_ppm.is_finite()
    {
        return Vec::new();
    }
    let si = (n_td.saturating_mul(2)).next_power_of_two().clamp(1024, 65_536);
    let mut fft = FftCache::new();
    let spec = fft.bruker_spectrum(cleaned_fid, si);
    let sw_ppm = cfg.sw_hz / cfg.sf_mhz;
    let ppm_per_bin = sw_ppm / si as f64;
    let hz_per_bin = cfg.sw_hz / si as f64;
    if !(ppm_per_bin.is_finite() && ppm_per_bin > 0.0 && hz_per_bin.is_finite() && hz_per_bin > 0.0)
    {
        return Vec::new();
    }

    // Complex stride-4 MAD noise estimate on real component.
    let inv_sqrt2 = std::f64::consts::FRAC_1_SQRT_2;
    let mut diffs: Vec<f64> = (0..spec.len().saturating_sub(4))
        .step_by(4)
        .map(|i| ((spec[i + 4].re - spec[i].re) * inv_sqrt2).abs())
        .filter(|v| v.is_finite())
        .collect();
    let sigma_re = if diffs.is_empty() {
        0.0
    } else {
        let mid = diffs.len() / 2;
        1.4826 * *diffs.select_nth_unstable_by(mid, f64::total_cmp).1
    };

    // Light complex boxcar smooth (~6 Hz half-width) suppresses white noise ripples on broad tops
    // while keeping peak width >= 300 Hz virtually unaltered (< 0.1% broadening).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let sm_half = (6.0 / hz_per_bin).round().clamp(1.0, 32.0) as usize;
    let mut sm_mag = vec![0.0_f64; si];
    let mut prefix = Vec::with_capacity(si + 1);
    prefix.push(Complex64::new(0.0, 0.0));
    let mut acc = Complex64::new(0.0, 0.0);
    for &z in &spec {
        acc += z;
        prefix.push(acc);
    }
    let mut max_mag = 0.0_f64;
    for (i, dst) in sm_mag.iter_mut().enumerate() {
        let lo = i.saturating_sub(sm_half);
        let hi = (i + sm_half + 1).min(si);
        let z_avg = (prefix[hi] - prefix[lo]) / (hi - lo) as f64;
        let m = z_avg.norm();
        *dst = m;
        if m > max_mag {
            max_mag = m;
        }
    }
    if !(max_mag.is_finite() && max_mag > 0.0) {
        return Vec::new();
    }

    // Power spectrum P[k] = |Z_smooth[k]|^2: for any Lorentzian A * e^{i phi} / (1 - i df/gamma),
    // |Z(df)|^2 = |A|^2 / (1 + (df/gamma)^2) has the EXACT absorption FWHM = 2 * gamma regardless
    // of arbitrary zero- or first-order phase!
    let power: Vec<f64> = sm_mag.iter().map(|&m| m * m).collect();
    let mut power_sorted: Vec<f64> = power.iter().copied().step_by(4).collect();
    let p_floor = if power_sorted.is_empty() {
        0.0
    } else {
        let idx15 = (power_sorted.len() * 15) / 100;
        *power_sorted.select_nth_unstable_by(idx15, f64::total_cmp).1
    };

    let mag_floor = (6.0 * sigma_re).max(0.04 * max_mag);
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let dom_half = (20.0 / hz_per_bin).round().clamp(3.0, 96.0) as usize;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let prom_half = (1200.0 / hz_per_bin).round().clamp(24.0, (si / 3) as f64) as usize;

    let glass_lo = cfg.glass_band_ppm.0.min(cfg.glass_band_ppm.1);
    let glass_hi = cfg.glass_band_ppm.0.max(cfg.glass_band_ppm.1);
    let fwhm_thresh = if cfg.non_quant_fwhm_threshold_hz.is_finite()
        && cfg.non_quant_fwhm_threshold_hz > 0.0
    {
        cfg.non_quant_fwhm_threshold_hz
    } else {
        DEFAULT_11B_NON_QUANT_FWHM_HZ
    };

    let mut cands: Vec<usize> = Vec::new();
    for k in 2..(si - 2) {
        let m = sm_mag[k];
        if m < mag_floor || m < sm_mag[k - 1] || m <= sm_mag[k + 1] {
            continue;
        }
        let d_lo = k.saturating_sub(dom_half);
        let d_hi = (k + dom_half).min(si - 1);
        let tol_m = m * (1.0 + 1e-12);
        if !sm_mag[d_lo..=d_hi].iter().all(|&v| v <= tol_m) {
            continue;
        }
        if let Some(&prev) = cands.last()
            && k.saturating_sub(prev) <= dom_half
        {
            if sm_mag[k] > sm_mag[prev] {
                *cands.last_mut().expect("non-empty") = k;
            }
            continue;
        }
        cands.push(k);
    }

    let mut hits = Vec::new();
    for k in cands {
        let pk_p = power[k];
        if pk_p <= p_floor {
            continue;
        }
        // Prominence check on power spectrum so minor wing ripples never trigger false positives.
        let mut l_min = pk_p;
        for j in (k.saturating_sub(prom_half)..k).rev() {
            if power[j] > pk_p * 1.05 {
                break;
            }
            l_min = l_min.min(power[j]);
        }
        let mut r_min = pk_p;
        for &pj in &power[(k + 1)..=(k + prom_half).min(si - 1)] {
            if pj > pk_p * 1.05 {
                break;
            }
            r_min = r_min.min(pj);
        }
        let prom_p = pk_p - l_min.max(r_min).max(p_floor);
        if prom_p < 0.35 * (pk_p - p_floor) {
            continue;
        }

        let half_p = p_floor + 0.5 * (pk_p - p_floor);
        let mut left_cross: Option<f64> = None;
        for j in (0..k).rev() {
            if power[j] > pk_p * 1.10 {
                break;
            }
            if power[j] <= half_p {
                let p_hi = power[j + 1];
                let p_lo = power[j];
                let frac = if (p_hi - p_lo).abs() > 1e-30 {
                    (half_p - p_lo) / (p_hi - p_lo)
                } else {
                    0.5
                };
                left_cross = Some(j as f64 + frac.clamp(0.0, 1.0));
                break;
            }
        }
        let mut right_cross: Option<f64> = None;
        for j in (k + 1)..si {
            if power[j] > pk_p * 1.10 {
                break;
            }
            if power[j] <= half_p {
                let p_hi = power[j - 1];
                let p_lo = power[j];
                let frac = if (p_hi - p_lo).abs() > 1e-30 {
                    (p_hi - half_p) / (p_hi - p_lo)
                } else {
                    0.5
                };
                right_cross = Some((j - 1) as f64 + frac.clamp(0.0, 1.0));
                break;
            }
        }

        let width_bins = match (left_cross, right_cross) {
            (Some(l), Some(r)) if r > l => r - l,
            (Some(l), None) => 2.0 * (k as f64 - l),
            (None, Some(r)) => 2.0 * (r - k as f64),
            _ => continue,
        };
        let fwhm_hz = width_bins * hz_per_bin;
        if !(fwhm_hz.is_finite() && fwhm_hz > fwhm_thresh) {
            continue;
        }
        let ppm_center = cfg.offset_ppm - (k as f64) * ppm_per_bin;
        let half_fwhm_ppm = 0.5 * (fwhm_hz / cfg.sf_mhz);
        let peak_lo_ppm = ppm_center - half_fwhm_ppm;
        let peak_hi_ppm = ppm_center + half_fwhm_ppm;
        if peak_hi_ppm >= glass_lo && peak_lo_ppm <= glass_hi {
            hits.push(GlassOverlapPeak11B {
                ppm: ppm_center,
                fwhm_hz,
                rel_height: sm_mag[k] / max_mag,
            });
        }
    }
    hits
}

/// Strip broad borosilicate probe/glass humps from a `11B` complex FID using pure-Rust
/// first-points backward Linear Prediction (`LPbr`, Burg/Levinson-Durbin + backward covariance
/// with Zhu-Bax root reflection), and enforce the `ADV-4` non-quantitative guardrail whenever an
/// analyte peak with `FWHM > 300 Hz` overlaps the `-20 to +20 ppm` glass background band.
#[must_use]
pub fn apply_11b_probe_background_lpbr(
    fid: &[Complex64],
    cfg: &Lpbr11BConfig,
) -> Lpbr11BResult {
    let n = fid.len();
    if n < 24 || !fid.iter().all(|z| z.re.is_finite() && z.im.is_finite()) {
        return Lpbr11BResult {
            cleaned_fid: fid.to_vec(),
            replaced_points: 0,
            fit_points: 0,
            ar_order: 0,
            reflected_roots: 0,
            is_non_quantitative: false,
            overlapping_broad_peaks: Vec::new(),
            warnings: vec![
                "LPbr skipped: FID has fewer than 24 finite complex samples".to_string(),
            ],
        };
    }

    let eff_sw = if cfg.sw_hz.is_finite() && cfg.sw_hz > 0.0 {
        cfg.sw_hz
    } else {
        32_084.0
    };
    let max_replace = (n / 6).max(2);
    let k_replace = cfg
        .replace_points
        .unwrap_or_else(|| {
            // ~0.70 ms skips > 99.97% of ~3000-5000 Hz borosilicate probe ringdown.
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let auto_k = (0.0007 * eff_sw).round().clamp(4.0, 64.0) as usize;
            auto_k
        })
        .clamp(1, max_replace);

    let avail_tail = n.saturating_sub(k_replace);
    let fit_len = cfg
        .fit_points
        .unwrap_or_else(|| avail_tail.min(256))
        .clamp(8.min(avail_tail), avail_tail);
    let order = cfg
        .ar_order
        .unwrap_or(12)
        .clamp(1, (fit_len / 4).clamp(1, 24));

    let tail = &fid[k_replace..k_replace + fit_len];
    let scale = tail
        .iter()
        .fold(0.0_f64, |m, z| m.max(z.re.abs().max(z.im.abs())));

    let mut cleaned_fid = fid.to_vec();
    let mut reflected_roots = 0usize;

    if !(scale.is_finite() && scale > 0.0) {
        cleaned_fid[..k_replace].fill(Complex64::new(0.0, 0.0));
        return Lpbr11BResult {
            cleaned_fid,
            replaced_points: k_replace,
            fit_points: fit_len,
            ar_order: 0,
            reflected_roots: 0,
            is_non_quantitative: false,
            overlapping_broad_peaks: Vec::new(),
            warnings: Vec::new(),
        };
    }

    let u_tail: Vec<Complex64> = tail
        .iter()
        .map(|z| Complex64::new(z.re / scale, z.im / scale))
        .collect();

    // Always compute guaranteed-stable Burg/Levinson-Durbin coefficients on the reversed tail as
    // our rock-solid minimum-phase baseline/fallback.
    let u_rev: Vec<Complex64> = u_tail.iter().rev().copied().collect();
    let burg_coeffs = fit_burg_levinson_durbin(&u_rev, order);

    // Compute backward covariance coefficients + Zhu & Bax (1992) TopSpin `LPbr` root reflection:
    // keep physical damped analyte growth roots `1 < |w| <= R_max` (`FWHM <= 900 Hz`), while
    // reflecting unstable noise/ringdown roots `|w| > R_max` inside the unit circle (`1 / conj(w)`).
    let max_recoverable_fwhm_hz = cfg.non_quant_fwhm_threshold_hz.max(300.0) * 3.0;
    let r_max = ((std::f64::consts::PI * max_recoverable_fwhm_hz) / eff_sw)
        .min(0.35)
        .exp();

    let (eff_coeffs, eff_order) = if let Some(cov_b) = fit_backward_covariance_cholesky(&u_tail, order)
        && let Some(mut roots) = find_monic_poly_roots_aberth(&cov_b)
    {
        for w in &mut roots {
            let wn = w.norm();
            if wn > r_max && wn > 1e-12 {
                // Zhu-Bax root reflection inside the unit circle: w -> 1 / conj(w).
                *w = Complex64::new(1.0, 0.0) / w.conj();
                reflected_roots += 1;
            }
        }
        let stabilized = poly_coeffs_from_roots(&roots);
        if stabilized.iter().all(|c| c.re.is_finite() && c.im.is_finite()) {
            let len = stabilized.len();
            (stabilized, len)
        } else {
            let len = burg_coeffs.len();
            (burg_coeffs, len)
        }
    } else {
        let len = burg_coeffs.len();
        (burg_coeffs, len)
    };

    if eff_order > 0 {
        let mut u_work = vec![Complex64::new(0.0, 0.0); k_replace + fit_len];
        u_work[k_replace..].copy_from_slice(&u_tail);
        for idx in (0..k_replace).rev() {
            let mut pred = Complex64::new(0.0, 0.0);
            for (m, &bm) in eff_coeffs.iter().enumerate() {
                pred -= bm * u_work[idx + 1 + m];
            }
            if pred.re.is_finite() && pred.im.is_finite() {
                u_work[idx] = pred;
            }
        }
        for (dst, &u_val) in cleaned_fid[..k_replace].iter_mut().zip(&u_work[..k_replace]) {
            let z = u_val * scale;
            *dst = if z.re.is_finite() && z.im.is_finite() {
                z
            } else {
                Complex64::new(0.0, 0.0)
            };
        }
    }

    let overlapping_broad_peaks = detect_11b_glass_band_broad_peaks(&cleaned_fid, cfg);
    let is_non_quantitative = !overlapping_broad_peaks.is_empty();
    let mut warnings = Vec::new();
    let glass_lo = cfg.glass_band_ppm.0.min(cfg.glass_band_ppm.1);
    let glass_hi = cfg.glass_band_ppm.0.max(cfg.glass_band_ppm.1);
    for hit in &overlapping_broad_peaks {
        warnings.push(format!(
            "ADV-4 non-quantitative 11B warning: broad analyte peak at {:.1} ppm (FWHM = {:.1} Hz > {:.1} Hz) overlaps the {:.0} to {:+.0} ppm borosilicate glass background band; LPbr first-points backward prediction partially attenuates fast-relaxing quadrupolar integrals",
            hit.ppm,
            hit.fwhm_hz,
            cfg.non_quant_fwhm_threshold_hz,
            glass_lo,
            glass_hi
        ));
    }

    Lpbr11BResult {
        cleaned_fid,
        replaced_points: k_replace,
        fit_points: fit_len,
        ar_order: eff_order,
        reflected_roots,
        is_non_quantitative,
        overlapping_broad_peaks,
        warnings,
    }
}

fn is_proton_decoupled_annotation(raw: &str) -> bool {
    let ascii = replace_unicode_superscripts(raw);
    if let Some((_, rest)) = ascii.split_once('{') {
        let inside = rest.split('}').next().unwrap_or(rest);
        let compact: String = inside
            .chars()
            .filter(|c| c.is_ascii_alphanumeric())
            .collect();
        return matches!(
            compact.to_ascii_uppercase().as_str(),
            "1H" | "H1" | "H" | "PROTON"
        );
    }
    false
}

/// Build a nucleus- and field-aware [`MultipletConfig`] for 1D peak picking and multiplet
/// clustering.
///
/// * `1H`: standard proton defaults (`max_cluster_hz = 18.5`, `j_tolerance_hz = 0.6`).
/// * `13C`: disables clustering (`max_cluster_hz = 0.0`), lowers SNR threshold to `6.0`,
///   and enables `13C` solvent exclusion.
/// * `19F`: allows large scalar couplings up to `280.0 Hz` (`^2J_FF`, `^1J_CF`, `^2J_HF`),
///   scales `j_tolerance_hz` modestly with spectrometer frequency, and disables `1H`/`13C`
///   solvent exclusion.
/// * `31P`: allows large scalar couplings up to `800.0 Hz` (`^1J_PH`, `^2J_PP`, `^3J_PH`)
///   for coupled `31P` or `80.0 Hz` (`^nJ_PP`) for proton-decoupled `31P{1H}`,
///   and disables `1H`/`13C` solvent exclusion.
/// * `11B`: tuned for quadrupolar broad singlets (`max_cluster_hz = 0.0`, `snr_threshold = 5.0`,
///   `min_rel_height = 0.01`, `j_tolerance_hz = 3.0`) with `exclude_solvent_and_ref = false`.
/// * `15N`: allows `^1J_NH` couplings up to `110.0 Hz` with lowered SNR floor (`5.0`).
/// * `29Si`: proton-decoupled singlets (`max_cluster_hz = 0.0`, `snr_threshold = 5.0`).
#[must_use]
pub fn nucleus_multiplet_config(nucleus: &str, sfo1_mhz: f64) -> MultipletConfig {
    let canon = normalize_nucleus(nucleus);
    let proton_decoupled = is_proton_decoupled_annotation(nucleus);
    let freq = if sfo1_mhz.is_finite() && sfo1_mhz > 0.0 {
        sfo1_mhz
    } else {
        0.0
    };

    match canon.as_str() {
        "1H" => MultipletConfig {
            snr_threshold: 10.0,
            min_rel_height: 0.02,
            max_cluster_hz: 18.5,
            j_tolerance_hz: 0.6,
            exclude_solvent_and_ref: true,
            expected_total_h: None,
            nucleus: Some(canon),
            pulprog: None,
        },
        "13C" => MultipletConfig {
            snr_threshold: 6.0,
            min_rel_height: 0.02,
            max_cluster_hz: 0.0,
            j_tolerance_hz: 0.6,
            exclude_solvent_and_ref: true,
            expected_total_h: None,
            nucleus: Some(canon),
            pulprog: None,
        },
        "19F" => MultipletConfig {
            snr_threshold: 8.0,
            min_rel_height: 0.015,
            max_cluster_hz: 280.0,
            j_tolerance_hz: if freq > 0.0 {
                (0.0025 * freq).clamp(1.0, 2.5)
            } else {
                1.2
            },
            exclude_solvent_and_ref: false,
            expected_total_h: None,
            nucleus: Some(canon),
            pulprog: None,
        },
        "31P" => MultipletConfig {
            snr_threshold: 7.0,
            min_rel_height: 0.015,
            max_cluster_hz: if proton_decoupled { 80.0 } else { 800.0 },
            j_tolerance_hz: if freq > 0.0 {
                (0.004 * freq).clamp(1.0, 2.5)
            } else {
                1.2
            },
            exclude_solvent_and_ref: false,
            expected_total_h: None,
            nucleus: Some(canon),
            pulprog: None,
        },
        "11B" => MultipletConfig {
            snr_threshold: 5.0,
            min_rel_height: 0.01,
            max_cluster_hz: 0.0,
            j_tolerance_hz: 3.0,
            exclude_solvent_and_ref: false,
            expected_total_h: None,
            nucleus: Some(canon),
            pulprog: None,
        },
        "15N" => MultipletConfig {
            snr_threshold: 5.0,
            min_rel_height: 0.015,
            max_cluster_hz: 110.0,
            j_tolerance_hz: 1.0,
            exclude_solvent_and_ref: false,
            expected_total_h: None,
            nucleus: Some(canon),
            pulprog: None,
        },
        "29Si" => MultipletConfig {
            snr_threshold: 5.0,
            min_rel_height: 0.015,
            max_cluster_hz: 0.0,
            j_tolerance_hz: 1.0,
            exclude_solvent_and_ref: false,
            expected_total_h: None,
            nucleus: Some(canon),
            pulprog: None,
        },
        _ => MultipletConfig {
            snr_threshold: 6.0,
            min_rel_height: 0.02,
            max_cluster_hz: 0.0,
            j_tolerance_hz: 1.0,
            exclude_solvent_and_ref: false,
            expected_total_h: None,
            nucleus: (!canon.is_empty()).then_some(canon),
            pulprog: None,
        },
    }
}

/// Classify a sorted (descending Hz) heteronuclear multiplet cluster into `(multiplicity, j_hz)`
/// allowing scalar couplings up to `max_j_hz` (e.g. `280 Hz` for `19F`, `800 Hz` for `31P`).
#[must_use]
pub fn classify_heteronuclear_multiplet(
    lines_hz: &[f64],
    heights: &[f64],
    max_j_hz: f64,
    j_tol_hz: f64,
) -> (String, Vec<f64>) {
    let m = lines_hz.len();
    if m == 0 || heights.len() != m {
        return ("m".to_string(), Vec::new());
    }
    if !lines_hz.iter().all(|x| x.is_finite())
        || !heights.iter().all(|h| h.is_finite() && *h > 0.0)
    {
        return ("m".to_string(), Vec::new());
    }
    if m == 1 {
        return ("s".to_string(), Vec::new());
    }

    let j_tol = if j_tol_hz.is_finite() && j_tol_hz > 0.0 {
        j_tol_hz
    } else {
        1.0
    };
    let max_j = if max_j_hz.is_finite() && max_j_hz > 0.0 {
        max_j_hz
    } else {
        18.5
    };

    let d: Vec<f64> = lines_hz.windows(2).map(|w| (w[0] - w[1]).abs()).collect();
    if d.iter().any(|&x| !x.is_finite() || x <= 0.0) {
        return ("m".to_string(), Vec::new());
    }
    let max_h = heights.iter().copied().fold(0.0_f64, f64::max).max(1e-30);
    let min_h = heights.iter().copied().fold(f64::INFINITY, f64::min);

    let all_spacings_equal = |spacings: &[f64]| -> bool {
        let mn = spacings.iter().copied().fold(f64::INFINITY, f64::min);
        let mx = spacings.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        (mx - mn) <= j_tol
    };

    match m {
        2 => {
            if d[0] <= max_j && min_h / max_h >= 0.35 {
                ("d".to_string(), vec![d[0]])
            } else {
                ("m".to_string(), Vec::new())
            }
        }
        3 => {
            let j_avg = 0.5 * (d[0] + d[1]);
            let equal = (d[0] - d[1]).abs() <= j_tol && j_avg <= max_j;
            let shape_ok = heights[1] > heights[0]
                && heights[1] > heights[2]
                && (heights[0] / heights[1]) >= 0.22
                && (heights[2] / heights[1]) >= 0.22
                && (heights[0] / heights[1]) <= 0.92
                && (heights[2] / heights[1]) <= 0.92;
            if equal && shape_ok {
                ("t".to_string(), vec![j_avg])
            } else {
                ("m".to_string(), Vec::new())
            }
        }
        4 => {
            let eq3 = all_spacings_equal(&d);
            let q_j = (d[0] + d[1] + d[2]) / 3.0;
            let q_shape = heights[1] > heights[0] * 1.4
                && heights[2] > heights[3] * 1.4
                && (heights[0] / heights[1]) >= 0.12
                && (heights[3] / heights[2]) >= 0.12
                && (heights[1].min(heights[2]) / heights[1].max(heights[2])) >= 0.50;
            if eq3 && q_j <= max_j && q_shape {
                return ("q".to_string(), vec![q_j]);
            }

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
                if j_big <= max_j && (j_big - j_small).abs() > j_tol {
                    return ("dd".to_string(), vec![j_big, j_small]);
                }
            }
            ("m".to_string(), Vec::new())
        }
        5 => {
            let eq4 = all_spacings_equal(&d);
            let j_avg = d.iter().sum::<f64>() / 4.0;
            let bell = heights[1] > heights[0] * 1.3
                && heights[3] > heights[4] * 1.3
                && heights[2] >= heights[1] * 0.90
                && heights[2] >= heights[3] * 0.90
                && heights[2] > heights[0] * 2.0
                && heights[2] > heights[4] * 2.0;
            if eq4 && j_avg <= max_j && bell {
                ("p".to_string(), vec![j_avg])
            } else {
                ("m".to_string(), Vec::new())
            }
        }
        6 => {
            let j_sext = d.iter().sum::<f64>() / 5.0;
            if all_spacings_equal(&d)
                && j_sext <= max_j
                && heights[1] > heights[0] * 1.5
                && heights[4] > heights[5] * 1.5
                && heights[2] > heights[1] * 1.2
                && heights[3] > heights[4] * 1.2
            {
                return ("sext".to_string(), vec![j_sext]);
            }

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
                if jt <= max_j && jt > jd + j_tol {
                    return ("td".to_string(), vec![jt, jd]);
                }
            }

            let dt_t = [d[0], d[1], d[3], d[4]];
            let dt_d = [
                (lines_hz[0] - lines_hz[3]).abs(),
                (lines_hz[1] - lines_hz[4]).abs(),
                (lines_hz[2] - lines_hz[5]).abs(),
            ];
            let dt_shape = heights[1] > heights[0] * 1.2
                && heights[1] > heights[2] * 1.2
                && heights[4] > heights[3] * 1.2
                && heights[4] > heights[5] * 1.2;
            if all_spacings_equal(&dt_t) && all_spacings_equal(&dt_d) && dt_shape {
                let jd = dt_d.iter().sum::<f64>() / 3.0;
                let jt = dt_t.iter().sum::<f64>() / 4.0;
                if jd <= max_j && jd > jt + j_tol {
                    return ("dt".to_string(), vec![jd, jt]);
                }
            }

            // Overlapping dt (J_t < J_d < 2 * J_t):
            // Triplet 1 = {l0, l1, l3} (spacing J_t), Triplet 2 = {l2, l4, l5} (spacing J_t),
            // Doublet pairs = (l0, l2), (l1, l4), (l3, l5) (spacing J_d).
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
                if jd <= max_j && jd > jt + j_tol {
                    return ("dt".to_string(), vec![jd, jt]);
                }
            }

            ("m".to_string(), Vec::new())
        }
        7 => {
            let j_avg = d.iter().sum::<f64>() / 6.0;
            if all_spacings_equal(&d)
                && j_avg <= max_j
                && heights[3] > heights[0] * 3.0
                && heights[3] > heights[6] * 3.0
                && heights[2] > heights[1]
                && heights[4] > heights[5]
            {
                ("sept".to_string(), vec![j_avg])
            } else {
                ("m".to_string(), Vec::new())
            }
        }
        _ => ("m".to_string(), Vec::new()),
    }
}

/// Measure full-width at half-maximum (Hz) of a positive peak around bin `k`.
fn estimate_peak_fwhm_hz(spec: &[f64], k: usize, hz_per_bin: f64) -> f64 {
    let n = spec.len();
    if n < 3 || k >= n || !(hz_per_bin.is_finite() && hz_per_bin > 0.0) {
        return 0.0;
    }
    let peak_h = spec[k];
    if !(peak_h.is_finite() && peak_h > 0.0) {
        return 0.0;
    }
    let half = 0.5 * peak_h;

    let mut left = k;
    while left > 0 && spec[left].is_finite() && spec[left] > half {
        left -= 1;
    }
    let mut right = k;
    while right + 1 < n && spec[right].is_finite() && spec[right] > half {
        right += 1;
    }
    (right.saturating_sub(left)) as f64 * hz_per_bin
}

/// Symmetric finite-only local boxcar moving average of half-width `half`.
/// Computes each window directly to avoid global prefix-sum cancellation across high dynamic range.
fn smooth_boxcar_finite(src: &[f64], half: usize) -> Vec<f64> {
    let n = src.len();
    if n == 0 || half == 0 {
        return src.to_vec();
    }
    let mut out = vec![0.0_f64; n];
    for i in 0..n {
        if !src[i].is_finite() {
            out[i] = f64::NAN;
            continue;
        }
        let lo = i.saturating_sub(half);
        let hi = (i + half).min(n - 1);
        let mut sum = 0.0_f64;
        let mut cnt = 0usize;
        for &v in &src[lo..=hi] {
            if v.is_finite() {
                sum += v;
                cnt += 1;
            }
        }
        if cnt == 0 {
            out[i] = f64::NAN;
        } else if sum.is_finite() {
            out[i] = sum / cnt as f64;
        } else {
            let denom = cnt as f64;
            out[i] = src[lo..=hi]
                .iter()
                .filter(|v| v.is_finite())
                .map(|&v| v / denom)
                .sum();
        }
    }
    out
}

/// Pick broad quadrupolar peaks (e.g. `11B` singlets with FWHM 20-500 Hz) where a narrow
/// `15 Hz` proton prominence window would underestimate prominence on the peak top.
fn pick_broad_peaks_1d(
    spec: &[f64],
    offset_ppm: f64,
    sw_hz: f64,
    sf_mhz: f64,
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
    let sigma = stride4_mad_sigma(spec);
    if !sigma.is_finite() {
        return Vec::new();
    }
    let snr_thresh = if cfg.snr_threshold.is_finite() {
        cfg.snr_threshold.max(0.0)
    } else {
        5.0
    };
    let snr_floor = if sigma > 0.0 { snr_thresh * sigma } else { 0.0 };

    // Light 2-pass triangular smooth (~10-12 Hz half-width) suppresses noise ripples across
    // broad 100-400 Hz 11B tops without erasing genuine quadrupolar singlets.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let smooth_half = (10.0 / hz_per_bin).clamp(1.0, 48.0) as usize;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let dom_half = (12.0 / hz_per_bin).clamp(1.0, 64.0) as usize;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let prom_half = (200.0 / hz_per_bin).clamp(16.0, (n / 4).max(16) as f64) as usize;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let min_sep_bins = (25.0 / hz_per_bin).clamp(2.0, (n / 16).max(2) as f64) as usize;

    let pass1 = smooth_boxcar_finite(spec, smooth_half);
    let smoothed = smooth_boxcar_finite(&pass1, smooth_half);
    let min_prom = if sigma > 0.0 { 3.0 * sigma } else { 0.0 };

    let mut raw: Vec<Peak1D> = Vec::new();
    let mut max_h = 0.0_f64;

    for k in 1..(n - 1) {
        let v = smoothed[k];
        if !(v.is_finite() && v > 0.0 && v >= snr_floor) {
            continue;
        }
        if !(smoothed[k - 1].is_finite() && smoothed[k + 1].is_finite()) {
            continue;
        }
        if v < smoothed[k - 1] || v <= smoothed[k + 1] {
            continue;
        }
        // Scale-relative neighborhood dominance (works at arbitrarily small scales < 1e-12).
        let lo = k.saturating_sub(dom_half);
        let hi = (k + dom_half).min(n - 1);
        let dom_tol = v * (1.0 + 1e-12);
        let is_local_dom = smoothed[lo..=hi]
            .iter()
            .all(|&s| s.is_finite() && s <= dom_tol);
        if !is_local_dom {
            continue;
        }

        // Wide-window prominence check rejects noise ripples on broad peak tops and shoulders.
        if min_prom > 0.0 {
            let l_lim = k.saturating_sub(prom_half);
            let mut l_min = v;
            for j in (l_lim..k).rev() {
                let s = smoothed[j];
                if !s.is_finite() || s > v {
                    break;
                }
                if s < l_min {
                    l_min = s;
                }
            }
            let r_lim = (k + prom_half).min(n - 1);
            let mut r_min = v;
            for &s in &smoothed[(k + 1)..=r_lim] {
                if !s.is_finite() || s > v {
                    break;
                }
                if s < r_min {
                    r_min = s;
                }
            }
            let prom = v - l_min.max(r_min).max(0.0);
            if prom < min_prom {
                continue;
            }
        }

        let ppm = offset_ppm - k as f64 * ppm_per_bin;
        let hz_unrounded = ppm * sf_mhz;
        if !(ppm.is_finite() && hz_unrounded.is_finite()) {
            continue;
        }
        if v > max_h {
            max_h = v;
        }
        let snr = if sigma > 0.0 { v / sigma } else { f64::INFINITY };
        raw.push(Peak1D {
            index: k,
            ppm,
            hz_unrounded,
            intensity: v,
            snr,
        });
    }

    if max_h <= 0.0 {
        return Vec::new();
    }
    let min_rel = if cfg.min_rel_height.is_finite() {
        cfg.min_rel_height.max(0.0)
    } else {
        0.01
    };
    let rel_floor = min_rel * max_h;
    let filtered: Vec<Peak1D> = raw.into_iter().filter(|p| p.intensity >= rel_floor).collect();

    // Merge close sub-maxima on the apex of a broad line.
    let mut deduped: Vec<Peak1D> = Vec::with_capacity(filtered.len());
    for pk in filtered {
        if let Some(last) = deduped.last_mut()
            && pk.index.saturating_sub(last.index) < min_sep_bins
        {
            if pk.intensity > last.intensity {
                *last = pk;
            }
            continue;
        }
        deduped.push(pk);
    }
    deduped
}

/// Perform nucleus-aware 1D NMR peak picking, clustering, integration, and heteronuclear
/// multiplet classification across `1H`, `13C`, `19F`, `31P`, `11B`, `15N`, and `29Si`.
///
/// * `1H` and `13C` delegate directly to [`analyze_multiplets`].
/// * `19F`, `31P`, `15N`, and `29Si` cluster and classify multiplets using the full
///   heteronuclear coupling window in `cfg.max_cluster_hz` (e.g. `J = 47.2 Hz` `19F` doublets,
///   `J = 18.4 Hz` or `J = 680 Hz` `31P` multiplets) without proton integration counts.
/// * `11B` detects broad quadrupolar resonances and labels lines with `FWHM >= 20 Hz` as
///   `"br s"`.
#[must_use]
pub fn analyze_heteronuclear_multiplets(
    spec: &[f64],
    offset_ppm: f64,
    sw_hz: f64,
    sf_mhz: f64,
    solvent: &str,
    nucleus: &str,
    cfg_override: Option<&MultipletConfig>,
) -> Vec<Multiplet1D> {
    let canon = normalize_nucleus(nucleus);
    let mut cfg = cfg_override
        .cloned()
        .unwrap_or_else(|| nucleus_multiplet_config(nucleus, sf_mhz));
    if cfg.nucleus.is_none() && !canon.is_empty() {
        cfg.nucleus = Some(canon.clone());
    }

    if canon == "1H" || canon == "13C" {
        return analyze_multiplets(spec, offset_ppm, sw_hz, sf_mhz, solvent, &cfg);
    }

    let n = spec.len();
    if n < 3
        || !(sw_hz.is_finite() && sw_hz > 0.0)
        || !(sf_mhz.is_finite() && sf_mhz > 0.0)
        || !offset_ppm.is_finite()
    {
        return Vec::new();
    }

    let hz_per_bin = sw_hz / n as f64;
    let sigma = stride4_mad_sigma(spec).max(0.0);
    let peaks = if canon == "11B" {
        let std_pks = pick_peaks_1d(spec, offset_ppm, sw_hz, sf_mhz, solvent, &cfg);
        let broad_pks = pick_broad_peaks_1d(spec, offset_ppm, sw_hz, sf_mhz, &cfg);

        // Filter `std_pks` against a median wing baseline (~8-25 Hz away) when noise is present
        // so noise ripples perched on top of a broad 100-400 Hz quadrupolar peak are rejected,
        // while true sharp tetrahedral 11B peaks (FWHM ~5-15 Hz) are kept cleanly.
        let snr_thresh = if cfg.snr_threshold.is_finite() {
            cfg.snr_threshold.max(0.0)
        } else {
            5.0
        };
        let min_sharp_height = snr_thresh * sigma;
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let wing_inner = (8.0 / hz_per_bin).clamp(2.0, 64.0) as usize;
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let wing_outer = (25.0 / hz_per_bin).clamp((wing_inner + 2) as f64, 192.0) as usize;
        let mut wing_buf: Vec<f64> = Vec::with_capacity(2 * wing_outer);

        let mut merged: Vec<Peak1D> = std_pks
            .into_iter()
            .filter(|sp| {
                if sigma <= 0.0 || min_sharp_height <= 0.0 {
                    return true;
                }
                let k = sp.index;
                wing_buf.clear();
                let l_lo = k.saturating_sub(wing_outer);
                let l_hi = k.saturating_sub(wing_inner);
                if l_lo < l_hi {
                    wing_buf.extend(spec[l_lo..l_hi].iter().copied().filter(|v| v.is_finite()));
                }
                let r_lo = (k + wing_inner + 1).min(n);
                let r_hi = (k + wing_outer + 1).min(n);
                if r_lo < r_hi {
                    wing_buf.extend(spec[r_lo..r_hi].iter().copied().filter(|v| v.is_finite()));
                }
                if wing_buf.is_empty() {
                    return true;
                }
                let mid = wing_buf.len() / 2;
                let (_, med_ref, _) = wing_buf.select_nth_unstable_by(mid, f64::total_cmp);
                let local_floor = (*med_ref).max(0.0);
                sp.intensity - local_floor >= min_sharp_height
            })
            .collect();

        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let merge_sep_bins = (25.0 / hz_per_bin).clamp(2.0, (n / 16).max(2) as f64) as usize;
        for bpk in broad_pks {
            let near_existing = merged
                .iter()
                .any(|sp| sp.index.abs_diff(bpk.index) <= merge_sep_bins);
            if !near_existing {
                merged.push(bpk);
            }
        }
        merged.sort_by_key(|p| p.index);
        merged
    } else {
        pick_peaks_1d(spec, offset_ppm, sw_hz, sf_mhz, solvent, &cfg)
    };
    if peaks.is_empty() {
        return Vec::new();
    }
    let max_cluster_hz = if cfg.max_cluster_hz.is_finite() {
        cfg.max_cluster_hz.max(0.0)
    } else {
        0.0
    };

    // Group adjacent peaks within `max_cluster_hz`.
    let mut clusters: Vec<Vec<Peak1D>> = Vec::new();
    if max_cluster_hz <= 0.0 {
        for pk in peaks {
            clusters.push(vec![pk]);
        }
    } else {
        let mut current = vec![peaks[0].clone()];
        for pk in peaks.into_iter().skip(1) {
            let prev_hz = current.last().map_or(pk.hz_unrounded, |p| p.hz_unrounded);
            if (prev_hz - pk.hz_unrounded).abs() <= max_cluster_hz {
                current.push(pk);
            } else {
                clusters.push(current);
                current = vec![pk];
            }
        }
        clusters.push(current);
    }

    // Hard valleys separating neighboring clusters.
    let mut valleys: Vec<usize> = Vec::with_capacity(clusters.len().saturating_sub(1));
    for pair in clusters.windows(2) {
        let a = pair[0].last().map_or(0, |p| p.index);
        let b = pair[1].first().map_or(n - 1, |p| p.index);
        let mut best_k = a;
        let mut best_v = f64::INFINITY;
        for (k, &v) in spec.iter().enumerate().take(b + 1).skip(a) {
            if v.is_finite() && v < best_v {
                best_v = v;
                best_k = k;
            }
        }
        valleys.push(best_k);
    }

    let mut out: Vec<Multiplet1D> = Vec::with_capacity(clusters.len());
    for (ci, cluster) in clusters.iter().enumerate() {
        let hard_left = if ci == 0 { 0 } else { valleys[ci - 1] };
        let hard_right = if ci + 1 == clusters.len() { n - 1 } else { valleys[ci] };
        let k_first = cluster.first().map_or(0, |p| p.index);
        let k_last = cluster.last().map_or(0, |p| p.index);
        let max_h = cluster.iter().map(|p| p.intensity.abs()).fold(0.0_f64, f64::max);
        let foot_thresh = (3.0 * sigma).max(0.015 * max_h);

        let extra_wing_hz = if canon == "11B" { 400.0 } else { 60.0 };
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let max_wing_bins = (extra_wing_hz / hz_per_bin.max(1e-9)).ceil().max(4.0) as usize;

        let left_stop = hard_left.max(k_first.saturating_sub(max_wing_bins));
        let mut k_start = k_first;
        while k_start > left_stop {
            let next = k_start - 1;
            if !spec[next].is_finite() {
                break;
            }
            k_start = next;
            if spec[next] <= foot_thresh {
                break;
            }
        }

        let right_stop = hard_right.min((k_last + max_wing_bins).min(n - 1));
        let mut k_end = k_last;
        while k_end < right_stop {
            let next = k_end + 1;
            if !spec[next].is_finite() {
                break;
            }
            k_end = next;
            if spec[next] <= foot_thresh {
                break;
            }
        }

        let reg = integrate_region(spec, offset_ppm, sw_hz, sf_mhz, k_start, k_end, true);
        let lines_hz: Vec<f64> = cluster.iter().map(|p| p.hz_unrounded).collect();
        let heights: Vec<f64> = cluster.iter().map(|p| p.intensity.abs()).collect();

        let (mut multiplicity, j_hz) = if max_cluster_hz <= 0.0 || lines_hz.len() == 1 {
            ("s".to_string(), Vec::new())
        } else {
            classify_heteronuclear_multiplet(&lines_hz, &heights, max_cluster_hz, cfg.j_tolerance_hz)
        };

        if canon == "11B" && multiplicity == "s" && cluster.len() == 1 {
            let fwhm_hz = estimate_peak_fwhm_hz(spec, cluster[0].index, hz_per_bin);
            if fwhm_hz >= 20.0 {
                multiplicity = "br s".to_string();
            }
        }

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

    out
}

fn rsc_delta_symbol(canonical_nucleus: &str) -> &'static str {
    match canonical_nucleus {
        "1H" => "δH",
        "13C" => "δC",
        "19F" => "δF",
        "31P" => "δP",
        "11B" => "δB",
        "15N" => "δN",
        "29Si" => "δSi",
        "2H" => "δD",
        "7Li" => "δLi",
        _ => "δ",
    }
}

fn shift_decimal_places(canonical_nucleus: &str) -> usize {
    match canonical_nucleus {
        "1H" | "19F" | "31P" => 2,
        "13C" | "11B" | "15N" | "29Si" => 1,
        _ => 2,
    }
}

/// Format a publication-grade 1D NMR experimental text line (`ACS`, `Nature`, or `RSC`) for
/// `1H`, `13C`, `19F`, `31P`, `11B`, `15N`, or `29Si`.
///
/// Examples (`ExperimentalStyle::Acs`):
/// * `19F NMR (471 MHz, CDCl3) δ -113.45 (d, J = 47.2 Hz).`
/// * `31P NMR (202 MHz, CDCl3) δ 24.60 (t, J = 18.4 Hz).`
/// * `11B NMR (160 MHz, CDCl3) δ 29.4 (br s).`
///
/// Examples (`ExperimentalStyle::Nature`):
/// * `19F NMR (471 MHz, CDCl3): δ -113.45 (d, J = 47.2 Hz).`
///
/// Examples (`ExperimentalStyle::Rsc`):
/// * `δF (471 MHz, CDCl3) -113.45 (d, J = 47.2 Hz).`
/// * `δP (202 MHz, CDCl3) 24.60 (t, J = 18.4 Hz).`
#[must_use]
pub fn format_heteronuclear_experimental(
    nucleus: &str,
    freq_mhz: f64,
    solvent: &str,
    multiplets: &[Multiplet1D],
    style: ExperimentalStyle,
) -> String {
    let canon = normalize_nucleus(nucleus);

    // Delegate 1H and 13C to `format_experimental_1d` for exact parity with existing output.
    if canon == "1H" || canon == "13C" {
        return format_experimental_1d(&ExperimentalFormatInput {
            nucleus: canon,
            spectrometer_mhz: freq_mhz,
            solvent: solvent.to_string(),
            multiplets: multiplets.to_vec(),
            style,
        });
    }

    let nuc_label = if canon.is_empty() {
        nucleus.trim().to_string()
    } else {
        canon.clone()
    };

    let mhz_str = if freq_mhz.is_finite() && freq_mhz > 0.0 {
        let rounded = freq_mhz.round();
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

    let solv = solvent.trim();
    let meta = match (mhz_str, !solv.is_empty()) {
        (Some(m), true) => Some(format!("{m}, {solv}")),
        (Some(m), false) => Some(m),
        (None, true) => Some(solv.to_string()),
        (None, false) => None,
    };

    let mut sorted: Vec<&Multiplet1D> = multiplets
        .iter()
        .filter(|m| m.ppm_center.is_finite())
        .collect();
    sorted.sort_by(|a, b| b.ppm_center.total_cmp(&a.ppm_center));

    if sorted.is_empty() {
        let prefix = match style {
            ExperimentalStyle::Acs | ExperimentalStyle::Nature => match meta {
                Some(m) => format!("{nuc_label} NMR ({m})"),
                None => format!("{nuc_label} NMR"),
            },
            ExperimentalStyle::Rsc => {
                let sym = rsc_delta_symbol(&nuc_label);
                match meta {
                    Some(m) => format!("{sym} ({m})"),
                    None => sym.to_string(),
                }
            }
        };
        return format!("{prefix}: no signals picked.");
    }

    let header = match style {
        ExperimentalStyle::Acs => match meta {
            Some(m) => format!("{nuc_label} NMR ({m}) δ"),
            None => format!("{nuc_label} NMR δ"),
        },
        ExperimentalStyle::Nature => match meta {
            Some(m) => format!("{nuc_label} NMR ({m}): δ"),
            None => format!("{nuc_label} NMR: δ"),
        },
        ExperimentalStyle::Rsc => {
            let sym = rsc_delta_symbol(&nuc_label);
            match meta {
                Some(m) => format!("{sym} ({m})"),
                None => sym.to_string(),
            }
        }
    };

    let prec = shift_decimal_places(&nuc_label);
    #[allow(clippy::cast_possible_truncation, clippy::cast_possible_wrap)]
    let zero_eps = 0.5 * 10_f64.powi(-(prec as i32));
    let clean_zero = |v: f64| if v.abs() < zero_eps { 0.0 } else { v };
    let items: Vec<String> = sorted
        .iter()
        .map(|m| {
            let mult = m.multiplicity.trim();
            let mult_label = if mult.is_empty() { "s" } else { mult };
            let mut finite_js: Vec<f64> = m
                .j_hz
                .iter()
                .copied()
                .filter(|j| j.is_finite() && *j > 0.0)
                .collect();
            finite_js.sort_by(|a, b| b.total_cmp(a));

            let mut parts: Vec<String> = vec![mult_label.to_string()];
            if !finite_js.is_empty() {
                let formatted_js: Vec<String> =
                    finite_js.into_iter().map(|j| format!("{j:.1}")).collect();
                parts.push(format!("J = {} Hz", formatted_js.join(", ")));
            }

            // Heteronuclei never emit proton `nH` counts.
            if mult_label == "m" && m.ppm_high.is_finite() && m.ppm_low.is_finite() {
                let hi = clean_zero(m.ppm_high.max(m.ppm_low));
                let lo = clean_zero(m.ppm_high.min(m.ppm_low));
                format!("{hi:.prec$}–{lo:.prec$} ({})", parts.join(", "))
            } else {
                let center = clean_zero(m.ppm_center);
                format!("{center:.prec$} ({})", parts.join(", "))
            }
        })
        .collect();

    format!("{header} {}.", items.join(", "))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn normalize_nucleus_maps_all_common_variants() {
        assert_eq!(normalize_nucleus("F19"), "19F");
        assert_eq!(normalize_nucleus("19F"), "19F");
        assert_eq!(normalize_nucleus("19f"), "19F");
        assert_eq!(normalize_nucleus("<19F>"), "19F");
        assert_eq!(normalize_nucleus("19F{1H}"), "19F");
        assert_eq!(normalize_nucleus("¹⁹F"), "19F");
        assert_eq!(normalize_nucleus("P31"), "31P");
        assert_eq!(normalize_nucleus("³¹P"), "31P");
        assert_eq!(normalize_nucleus("B11"), "11B");
        assert_eq!(normalize_nucleus("¹¹B"), "11B");
        assert_eq!(normalize_nucleus("N15"), "15N");
        assert_eq!(normalize_nucleus("¹⁵N"), "15N");
        assert_eq!(normalize_nucleus("Si29"), "29Si");
        assert_eq!(normalize_nucleus("29si"), "29Si");
        assert_eq!(normalize_nucleus("²⁹Si"), "29Si");
        assert_eq!(normalize_nucleus("C13"), "13C");
        assert_eq!(normalize_nucleus("H1"), "1H");
        assert_eq!(normalize_nucleus("2H"), "2H");
        assert_eq!(normalize_nucleus("Li7"), "7Li");
    }

    #[test]
    fn supported_nuclei_catalog_contains_all_seven_nuclei() {
        let specs = supported_nuclei();
        assert_eq!(specs.len(), 7);
        let labels: Vec<&str> = specs.iter().map(|s| s.canonical_label.as_str()).collect();
        assert_eq!(labels, vec!["1H", "13C", "19F", "31P", "11B", "15N", "29Si"]);
        assert!(specs[0].supports_proton_integration);
        for spec in &specs[1..] {
            assert!(!spec.supports_proton_integration);
            assert!(!spec.typical_j_windows.is_empty());
        }
    }
}

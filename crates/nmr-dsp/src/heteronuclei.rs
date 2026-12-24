//! Nucleus-aware 1D heteronuclear NMR configuration, multiplet analysis, and publication-grade
//! experimental text formatting for `1H`, `13C`, `19F`, `31P`, `11B`, `15N`, and `29Si`.

use serde::{Deserialize, Serialize};

use crate::multiplet::{
    ExperimentalFormatInput, ExperimentalStyle, Multiplet1D, MultipletConfig, Peak1D,
    analyze_multiplets, format_experimental_1d, integrate_region, pick_peaks_1d,
};
use crate::reference::{
    IUPAC_XI_1H, IUPAC_XI_11B, IUPAC_XI_13C, IUPAC_XI_15N, IUPAC_XI_19F, IUPAC_XI_29SI,
    IUPAC_XI_31P, propagate_iupac_xi_sf, stride4_mad_sigma,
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

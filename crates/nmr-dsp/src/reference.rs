//! Fulmer (2010) / Gottlieb (1997) / Babij (2016) solvent residual auto-referencing,
//! temperature-corrected `D2O` HOD shift, and IUPAC `Xi`-scale heteronuclear propagation.

use serde::{Deserialize, Serialize};

use crate::phase::haar_mad_sigma;

/// Robust stride-`k` MAD noise estimate on a real 1D spectrum (`1.4826 * median(|(x[i+k]-x[i])/sqrt(2)|)`).
/// Stride 4+ avoids adjacent-bin correlation introduced by 2×–4× zero-filling and EM apodization.
fn strided_mad_sigma(data: &[f64], stride: usize) -> f64 {
    if data.len() < stride * 4 {
        return haar_mad_sigma(data);
    }
    let inv_sqrt2 = std::f64::consts::FRAC_1_SQRT_2;
    let mut details: Vec<f64> = (0..(data.len() - stride))
        .step_by(stride)
        .map(|i| ((data[i + stride] - data[i]) * inv_sqrt2).abs())
        .filter(|v| v.is_finite())
        .collect();
    if details.is_empty() {
        return f64::NAN;
    }
    let mid = details.len() / 2;
    let (_, med, _) = details.select_nth_unstable_by(mid, f64::total_cmp);
    1.4826 * *med
}

/// Robust stride-4 MAD noise estimate on a real 1D spectrum, immune to 2×/4× zero-filling
/// adjacent-bin correlation.
#[must_use]
pub fn stride4_mad_sigma(data: &[f64]) -> f64 {
    strided_mad_sigma(data, 4)
}

/// Minimum solvent-residual peak height, in units of the robust noise sigma, required before
/// [`auto_reference_solvent`] will re-reference the axis. A pure-Gaussian-noise window of a few
/// thousand bins essentially never exceeds `~4.5 sigma`, so `6 sigma` rejects noise-only
/// windows while every real residual (typically SNR >> 20) still locks.
const MIN_SOLVENT_PEAK_SNR: f64 = 6.0;

/// Maximum singlet re-referencing shift (ppm) accepted when calibrated `procs` metadata
/// narrows the search window, preventing nearby aromatic peaks from hijacking `CDCl3`/`C6D6`
/// or `D2O` when the residual solvent signal is absent or below SNR.
const MAX_TIGHT_SINGLET_SHIFT_PPM: f64 = 0.02;

/// Canonical deuterated NMR solvent identifier.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Solvent {
    /// Chloroform-d (`CDCl3`).
    CdCl3,
    /// Dimethyl sulfoxide-d6 (`DMSO-d6`).
    DmsoD6,
    /// Methanol-d4 (`CD3OD`).
    Cd3Od,
    /// Deuterium oxide (`D2O`).
    D2O,
    /// Acetone-d6.
    AcetoneD6,
    /// Benzene-d6 (`C6D6`).
    C6D6,
    /// Dichloromethane-d2 (`CD2Cl2`).
    Cd2Cl2,
    /// Acetonitrile-d3 (`CD3CN`).
    Cd3Cn,
    /// Tetrahydrofuran-d8 (`THF-d8`).
    ThfD8,
    /// N,N-Dimethylformamide-d7 (`DMF-d7`).
    DmfD7,
    /// Toluene-d8.
    TolueneD8,
    /// Pyridine-d5.
    PyridineD5,
}

/// Deuterium spin-1 residual solvent multiplet pattern.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SolventMultiplet {
    /// Singlet (1 line).
    Singlet,
    /// 1:1:1 triplet (1 deuterium, `I = 1`).
    DeuteriumTriplet,
    /// 1:2:3:2:1 quintet (2 deuteriums).
    DeuteriumQuintet,
    /// 1:3:6:7:6:3:1 septet (3 deuteriums).
    DeuteriumSeptet,
    /// Complex/overlapping multiplet.
    Multiplet,
}

/// Fulmer (2010) / Gottlieb (1997) reference entry for a solvent + nucleus.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolventReferenceEntry {
    /// Solvent.
    pub solvent: Solvent,
    /// Expected `1H` residual shift (ppm) at 298 K.
    pub h1_ppm: f64,
    /// Expected `1H` residual multiplet.
    pub h1_mult: SolventMultiplet,
    /// `^2J_HD` coupling (Hz) for `1H` residual (`0.0` for singlet).
    pub h1_j_hz: f64,
    /// Expected `H2O` peak in this solvent (ppm).
    pub h1_water_ppm: f64,
    /// Expected `13C` solvent shift (ppm), if applicable (`None` for `D2O`).
    pub c13_ppm: Option<f64>,
    /// Expected `13C` multiplet.
    pub c13_mult: Option<SolventMultiplet>,
    /// `^1J_CD` coupling (Hz) for `13C`.
    pub c13_j_hz: Option<f64>,
}

/// Embedded Fulmer (2010) / Gottlieb (1997) / Babij (2016) solvent reference table.
pub const FULMER_SOLVENT_TABLE: &[SolventReferenceEntry] = &[
    SolventReferenceEntry {
        solvent: Solvent::CdCl3,
        h1_ppm: 7.26,
        h1_mult: SolventMultiplet::Singlet,
        h1_j_hz: 0.0,
        h1_water_ppm: 1.56,
        c13_ppm: Some(77.16),
        c13_mult: Some(SolventMultiplet::DeuteriumTriplet),
        c13_j_hz: Some(32.0),
    },
    SolventReferenceEntry {
        solvent: Solvent::DmsoD6,
        h1_ppm: 2.50,
        h1_mult: SolventMultiplet::DeuteriumQuintet,
        h1_j_hz: 1.9,
        h1_water_ppm: 3.33,
        c13_ppm: Some(39.52),
        c13_mult: Some(SolventMultiplet::DeuteriumSeptet),
        c13_j_hz: Some(21.0),
    },
    SolventReferenceEntry {
        solvent: Solvent::Cd3Od,
        h1_ppm: 3.31,
        h1_mult: SolventMultiplet::DeuteriumQuintet,
        h1_j_hz: 1.6,
        h1_water_ppm: 4.87,
        c13_ppm: Some(49.00),
        c13_mult: Some(SolventMultiplet::DeuteriumSeptet),
        c13_j_hz: Some(21.4),
    },
    SolventReferenceEntry {
        solvent: Solvent::D2O,
        h1_ppm: 4.79,
        h1_mult: SolventMultiplet::Singlet,
        h1_j_hz: 0.0,
        h1_water_ppm: 4.79,
        c13_ppm: None,
        c13_mult: None,
        c13_j_hz: None,
    },
    SolventReferenceEntry {
        solvent: Solvent::AcetoneD6,
        h1_ppm: 2.05,
        h1_mult: SolventMultiplet::DeuteriumQuintet,
        h1_j_hz: 2.2,
        h1_water_ppm: 2.84,
        c13_ppm: Some(29.84),
        c13_mult: Some(SolventMultiplet::DeuteriumSeptet),
        c13_j_hz: Some(19.5),
    },
    SolventReferenceEntry {
        solvent: Solvent::C6D6,
        h1_ppm: 7.16,
        h1_mult: SolventMultiplet::Singlet,
        h1_j_hz: 0.0,
        h1_water_ppm: 0.40,
        c13_ppm: Some(128.06),
        c13_mult: Some(SolventMultiplet::DeuteriumTriplet),
        c13_j_hz: Some(24.3),
    },
    SolventReferenceEntry {
        solvent: Solvent::Cd2Cl2,
        h1_ppm: 5.32,
        h1_mult: SolventMultiplet::DeuteriumTriplet,
        h1_j_hz: 1.1,
        h1_water_ppm: 1.52,
        c13_ppm: Some(53.84),
        c13_mult: Some(SolventMultiplet::DeuteriumQuintet),
        c13_j_hz: Some(27.2),
    },
    SolventReferenceEntry {
        solvent: Solvent::Cd3Cn,
        h1_ppm: 1.94,
        h1_mult: SolventMultiplet::DeuteriumQuintet,
        h1_j_hz: 2.5,
        h1_water_ppm: 2.13,
        c13_ppm: Some(1.32),
        c13_mult: Some(SolventMultiplet::DeuteriumSeptet),
        c13_j_hz: Some(21.0),
    },
    SolventReferenceEntry {
        solvent: Solvent::ThfD8,
        h1_ppm: 3.58,
        h1_mult: SolventMultiplet::Multiplet,
        h1_j_hz: 0.0,
        h1_water_ppm: 2.46,
        c13_ppm: Some(67.21),
        c13_mult: Some(SolventMultiplet::DeuteriumQuintet),
        c13_j_hz: Some(22.2),
    },
    SolventReferenceEntry {
        solvent: Solvent::DmfD7,
        h1_ppm: 8.03,
        h1_mult: SolventMultiplet::Singlet,
        h1_j_hz: 0.0,
        h1_water_ppm: 3.50,
        c13_ppm: Some(163.15),
        c13_mult: Some(SolventMultiplet::DeuteriumTriplet),
        c13_j_hz: Some(29.8),
    },
    SolventReferenceEntry {
        solvent: Solvent::TolueneD8,
        h1_ppm: 2.08,
        h1_mult: SolventMultiplet::DeuteriumQuintet,
        h1_j_hz: 2.2,
        h1_water_ppm: 0.43,
        c13_ppm: Some(20.43),
        c13_mult: Some(SolventMultiplet::DeuteriumSeptet),
        c13_j_hz: Some(19.5),
    },
    SolventReferenceEntry {
        solvent: Solvent::PyridineD5,
        h1_ppm: 8.74,
        h1_mult: SolventMultiplet::Multiplet,
        h1_j_hz: 0.0,
        h1_water_ppm: 4.90,
        c13_ppm: Some(150.35),
        c13_mult: Some(SolventMultiplet::DeuteriumTriplet),
        c13_j_hz: Some(27.5),
    },
];

/// Exact IUPAC `Xi` ratios (%) from Harris et al., *Pure Appl. Chem.* 2001/2008.
pub const IUPAC_XI_1H: f64 = 100.000_000;
/// `13C` TMS `Xi` ratio (%).
pub const IUPAC_XI_13C: f64 = 25.145_020;
/// `19F` `CFCl3` `Xi` ratio (%).
pub const IUPAC_XI_19F: f64 = 94.094_011;
/// `31P` 85% `H3PO4` `Xi` ratio (%).
pub const IUPAC_XI_31P: f64 = 40.480_742;
/// `15N` liquid `NH3` `Xi` ratio (%).
pub const IUPAC_XI_15N: f64 = 10.132_912;
/// `11B` `BF3·OEt2` (15% in `CDCl3`) `Xi` ratio (%).
pub const IUPAC_XI_11B: f64 = 32.083_974;
/// `29Si` `TMS` `Xi` ratio (%).
pub const IUPAC_XI_29SI: f64 = 19.867_187;
/// `2H` `TMS-d12` `Xi` ratio (%).
pub const IUPAC_XI_2H: f64 = 15.350_609;
/// `7Li` `LiCl` (9.7 mol/kg in `D2O`) `Xi` ratio (%).
pub const IUPAC_XI_7LI: f64 = 38.863_797;

fn normalize_nucleus_token(nucleus: &str) -> String {
    let ascii: String = nucleus
        .chars()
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
        .collect();
    let trimmed = ascii.trim().trim_matches(['<', '>']);
    trimmed
        .split('{')
        .next()
        .unwrap_or(trimmed)
        .trim()
        .to_ascii_uppercase()
}

/// Look up the IUPAC `Xi` ratio (%) for a nucleus string
/// (`"1H"`, `"2H"`, `"7Li"`, `"11B"`, `"13C"`, `"15N"`, `"19F"`, `"29Si"`, `"31P"`).
#[must_use]
pub fn iupac_xi_ratio(nucleus: &str) -> Option<f64> {
    let base = normalize_nucleus_token(nucleus);
    match base.as_str() {
        "1H" | "H1" => Some(IUPAC_XI_1H),
        "2H" | "H2" | "D" => Some(IUPAC_XI_2H),
        "7LI" | "LI7" => Some(IUPAC_XI_7LI),
        "11B" | "B11" => Some(IUPAC_XI_11B),
        "13C" | "C13" => Some(IUPAC_XI_13C),
        "15N" | "N15" => Some(IUPAC_XI_15N),
        "19F" | "F19" => Some(IUPAC_XI_19F),
        "29SI" | "SI29" => Some(IUPAC_XI_29SI),
        "31P" | "P31" => Some(IUPAC_XI_31P),
        _ => None,
    }
}

/// Propagate a locked `1H` 0-ppm reference frequency `sf_1h_mhz` (MHz) to any heteronucleus
/// via the unified IUPAC `Xi` scale: `sf_x = sf_1h * (Xi_x / 100.0)`.
#[must_use]
pub fn propagate_iupac_xi_sf(sf_1h_mhz: f64, target_nucleus: &str) -> Option<f64> {
    if !(sf_1h_mhz.is_finite() && sf_1h_mhz > 0.0) {
        return None;
    }
    let xi = iupac_xi_ratio(target_nucleus)?;
    let out = sf_1h_mhz * (xi / 100.0);
    out.is_finite().then_some(out)
}

/// Temperature-corrected `D2O` HOD chemical shift (Gottlieb/Wishart):
/// `delta_HOD(T) = 5.060 - 0.0122 * T_C + 2.11e-5 * T_C^2` (where `T_C = temp_k - 273.15`).
#[must_use]
pub fn d2o_hod_ppm(temp_k: f64) -> f64 {
    let t_c = temp_k - 273.15;
    5.060 - 0.0122 * t_c + 2.11e-5 * t_c * t_c
}

/// Parse common Bruker (`edlock`) / Varian / IUPAC solvent names into [`Solvent`].
///
/// Strips common suffixes (`+tms`, `_salt`, `+salt`, `_tms`, `+dss`, `+tsp`, `-d<n>`) and
/// recognizes standard deuterated formula aliases (`C5D5N`, `C7D8`, `C4D8O`, `C3D6O`,
/// `CD3SOCD3`, `D2O+H2O`, `MeOD-d4`, `Tol-d8`, `Pyr-d5`, etc.).
#[must_use]
pub fn parse_solvent(raw: &str) -> Option<Solvent> {
    let mut s = raw.trim().trim_matches(['<', '>']).trim().to_ascii_lowercase();
    if s.is_empty() {
        return None;
    }
    // Strip common Bruker `edlock` suffixes iteratively (e.g. `CDCl3+TMS`, `H2O+D2O_salt`, `MeOD-d4`).
    loop {
        let before = s.len();
        for suffix in ["_salt", "+salt", "+tms", "_tms", "+dss", "+tsp"] {
            if let Some(stripped) = s.strip_suffix(suffix) {
                s = stripped.trim().to_string();
            }
        }
        if let Some(pos) = s.rfind("-d") {
            let digits = &s[pos + 2..];
            if !digits.is_empty() && digits.chars().all(|c| c.is_ascii_digit()) {
                s.truncate(pos);
            }
        }
        if s.len() == before {
            break;
        }
    }
    match s.as_str() {
        "cdcl3" | "chloroform-d" | "chloroform" => Some(Solvent::CdCl3),
        "dmso" | "dmsod6" | "cd3socd3" | "h2o+dmso" | "dmso+h2o" => Some(Solvent::DmsoD6),
        "meod" | "cd3od" | "methanol" | "methanol-d" => Some(Solvent::Cd3Od),
        "d2o" | "h2o+d2o" | "d2o+h2o" | "water" => Some(Solvent::D2O),
        "acetone" | "aceton" | "acetoned6" | "c3d6o" | "cd3cocd3" => Some(Solvent::AcetoneD6),
        "c6d6" | "benzene" => Some(Solvent::C6D6),
        "cd2cl2" | "dcm" | "dichloromethane" => Some(Solvent::Cd2Cl2),
        "cd3cn" | "mecn" | "acetonitrile" => Some(Solvent::Cd3Cn),
        "thf" | "c4d8o" => Some(Solvent::ThfD8),
        "dmf" => Some(Solvent::DmfD7),
        "tol" | "toluene" | "c7d8" => Some(Solvent::TolueneD8),
        "pyr" | "pyridine" | "c5d5n" => Some(Solvent::PyridineD5),
        _ => None,
    }
}

/// Look up the [`SolventReferenceEntry`] for a [`Solvent`].
#[must_use]
pub fn solvent_entry(solvent: Solvent) -> &'static SolventReferenceEntry {
    FULMER_SOLVENT_TABLE
        .iter()
        .find(|e| e.solvent == solvent)
        .expect("all Solvent variants present in FULMER_SOLVENT_TABLE")
}

/// Output of solvent auto-referencing.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SolventReferenceResult {
    /// Matched solvent.
    pub solvent: Solvent,
    /// Target literature chemical shift (ppm).
    pub target_ppm: f64,
    /// Observed chemical shift before correction (ppm).
    pub observed_ppm: f64,
    /// Shift delta `target_ppm - observed_ppm` to add to `offset_ppm`.
    pub delta_ppm: f64,
    /// Multiplet pattern match confidence score in `[0.0, 1.0]`.
    pub pattern_score: f64,
    /// Whether multiplet pattern verification confirmed the expected deuterium splitting.
    pub multiplet_verified: bool,
}

/// Find sub-bin parabolic peak center around discrete local maximum `idx`.
fn parabolic_peak_index(spec: &[f64], idx: usize) -> f64 {
    if idx == 0 || idx + 1 >= spec.len() {
        return idx as f64;
    }
    let y0 = spec[idx - 1];
    let y1 = spec[idx];
    let y2 = spec[idx + 1];
    if !(y0.is_finite() && y1.is_finite() && y2.is_finite()) {
        return idx as f64;
    }
    let denom = y0 - 2.0 * y1 + y2;
    if !denom.is_finite() || denom.abs() < 1e-30 {
        return idx as f64;
    }
    let delta = 0.5 * (y0 - y2) / denom;
    if !delta.is_finite() {
        return idx as f64;
    }
    idx as f64 + delta.clamp(-0.5, 0.5)
}

/// Score how well a candidate center index `c` matches the expected deuterium multiplet
/// spacing `j_hz` (in bins `j_bins = j_hz / hz_per_bin`).
fn score_deuterium_multiplet(
    spec: &[f64],
    c: usize,
    mult: SolventMultiplet,
    j_bins: f64,
) -> (f64, bool) {
    let n = spec.len();
    let center_h = spec[c];
    if !(center_h.is_finite() && center_h > 0.0) {
        return (0.0, false);
    }

    let sample_peak = |offset_bins: f64| -> f64 {
        let pos = c as f64 + offset_bins;
        if !pos.is_finite() || pos < 1.0 || pos >= (n - 1) as f64 {
            return 0.0;
        }
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let base = pos.round() as usize;
        let lo = base.saturating_sub(2);
        let hi = (base + 2).min(n - 1);
        spec[lo..=hi]
            .iter()
            .copied()
            .filter(|v| v.is_finite())
            .fold(0.0_f64, f64::max)
    };

    match mult {
        SolventMultiplet::Singlet | SolventMultiplet::Multiplet => (1.0, true),
        SolventMultiplet::DeuteriumTriplet => {
            if j_bins < 1.5 {
                return (0.8, false);
            }
            let left = sample_peak(-j_bins);
            let right = sample_peak(j_bins);
            // Expect 1:1:1 triplet (left ~ center ~ right)
            let r_l = (left / center_h).clamp(0.0, 2.0);
            let r_r = (right / center_h).clamp(0.0, 2.0);
            let sym = 1.0 - 0.5 * ((r_l - 1.0).abs() + (r_r - 1.0).abs()).min(1.0);
            let verified = r_l > 0.45 && r_r > 0.45 && (r_l - r_r).abs() < 0.4;
            (sym.max(0.0), verified)
        }
        SolventMultiplet::DeuteriumQuintet => {
            if j_bins < 1.5 {
                // Unresolved quintet collapses into a sharp singlet; still valid!
                return (0.85, false);
            }
            // Expect 1:2:3:2:1 -> +/-1J ~ 2/3, +/-2J ~ 1/3
            let l1 = sample_peak(-j_bins) / center_h;
            let r1 = sample_peak(j_bins) / center_h;
            let l2 = sample_peak(-2.0 * j_bins) / center_h;
            let r2 = sample_peak(2.0 * j_bins) / center_h;
            let err1 = ((l1 - 2.0 / 3.0).abs() + (r1 - 2.0 / 3.0).abs()) * 0.5;
            let err2 = ((l2 - 1.0 / 3.0).abs() + (r2 - 1.0 / 3.0).abs()) * 0.5;
            let score = (1.0 - 0.65 * err1 - 0.35 * err2).clamp(0.0, 1.0);
            let verified = l1 > 0.35 && r1 > 0.35 && l2 > 0.12 && r2 > 0.12;
            (score, verified)
        }
        SolventMultiplet::DeuteriumSeptet => {
            if j_bins < 1.5 {
                return (0.85, false);
            }
            // Expect 1:3:6:7:6:3:1 -> +/-1J ~ 6/7, +/-2J ~ 3/7, +/-3J ~ 1/7
            let l1 = sample_peak(-j_bins) / center_h;
            let r1 = sample_peak(j_bins) / center_h;
            let l2 = sample_peak(-2.0 * j_bins) / center_h;
            let r2 = sample_peak(2.0 * j_bins) / center_h;
            let err1 = ((l1 - 6.0 / 7.0).abs() + (r1 - 6.0 / 7.0).abs()) * 0.5;
            let err2 = ((l2 - 3.0 / 7.0).abs() + (r2 - 3.0 / 7.0).abs()) * 0.5;
            let score = (1.0 - 0.6 * err1 - 0.4 * err2).clamp(0.0, 1.0);
            let verified = l1 > 0.45 && r1 > 0.45 && l2 > 0.20 && r2 > 0.20;
            (score, verified)
        }
    }
}

/// How far a residual singlet may be moved when it is a single line, much lower than the signals
/// of the compound around it. A tall one may just as well be the compound itself.
const MAX_CLEAR_SINGLET_SHIFT_PPM: f64 = 0.08;

/// Does a line look like a residual solvent singlet, or like a line of a multiplet?
#[derive(Clone, Copy, Debug, PartialEq)]
enum LineLook {
    Single,
    /// An equal line lies within a usual coupling.
    Paired,
    /// The top itself is split by a small coupling.
    Split,
}

/// Width of a line in bins at 60 % of its height.
fn line_width(spec: &[f64], k: usize) -> usize {
    let level = 0.6 * spec[k];
    let side = |step: isize| -> usize {
        let mut n = 0_usize;
        let mut at = k.checked_add_signed(step);
        while let Some(v) = at.and_then(|i| spec.get(i))
            && *v > level
            && n < 4096
        {
            n += 1;
            at = at.and_then(|i| i.checked_add_signed(step));
        }
        n
    };
    side(-1) + side(1) + 1
}

fn line_look(
    spec: &[f64],
    k: usize,
    maxima: &[(usize, f64)],
    hz_per_bin: f64,
    sigma: f64,
) -> LineLook {
    let height = spec[k];
    let width = line_width(spec, k) as f64;
    let mut look = LineLook::Single;
    for &(other, h) in maxima {
        let hz = other.abs_diff(k) as f64 * hz_per_bin;
        if other == k || hz > 12.0 || h < 0.5 * height || h > 2.0 * height {
            continue;
        }
        let valley = spec[k.min(other)..=k.max(other)].iter().copied().fold(f64::INFINITY, f64::min);
        let lower = h.min(height);
        if valley > 0.95 * lower || lower - valley < 4.0 * sigma {
            continue; // a ripple on one top
        }
        if hz <= 3.0 {
            return LineLook::Split;
        }
        let ratio = line_width(spec, other) as f64 / width;
        if (1.0 / 1.5..=1.5).contains(&ratio) {
            look = LineLook::Paired;
        }
    }
    look
}

/// How far HOD is looked for around its expected shift when it stands out by its height.
const D2O_HOD_REACH_PPM: f64 = 0.20;
/// How many times higher than every other signal it must be.
const D2O_HOD_DOMINANCE: f64 = 5.0;

/// The one candidate within [`D2O_HOD_REACH_PPM`] of the target that is far higher than every
/// other one in the search window.
fn dominant_candidate(
    candidates: &[(usize, f64)],
    ppm_of: impl Fn(usize) -> f64,
    target_ppm: f64,
) -> Option<usize> {
    let &(top, height) = candidates.iter().max_by(|a, b| a.1.total_cmp(&b.1))?;
    let at = ppm_of(top);
    // Ripples on its own top are not another signal.
    let alone = candidates
        .iter()
        .all(|&(k, h)| h * D2O_HOD_DOMINANCE <= height || (ppm_of(k) - at).abs() < 0.01);
    ((at - target_ppm).abs() <= D2O_HOD_REACH_PPM && alone).then_some(top)
}

/// Auto-reference a real 1D spectrum (`k = 0` at `offset_ppm`, decreasing by `sw_ppm / N` per bin)
/// against the Fulmer (2010) / Gottlieb (1997) solvent residual peak.
///
/// Uses multiplet-pattern verification (e.g., 1:1:1 `CDCl3` `13C` triplet, 1:2:3:2:1 `DMSO-d6`
/// quintet, 1:3:6:7:6:3:1 septet) so nearby compound singlets do not hijack the lock!
#[must_use]
pub fn auto_reference_solvent(
    spec: &[f64],
    offset_ppm: f64,
    sw_hz: f64,
    sf_mhz: f64,
    nucleus: &str,
    solvent_name: &str,
    temp_k: Option<f64>,
) -> Option<SolventReferenceResult> {
    auto_reference_solvent_with_window(
        spec,
        offset_ppm,
        sw_hz,
        sf_mhz,
        nucleus,
        solvent_name,
        temp_k,
        None,
    )
}

/// Variant of [`auto_reference_solvent`] accepting an optional `search_half_ppm_override`
/// (e.g., `Some(0.20)` for `1H` singlet solvents when calibrated `procs` metadata is present).
#[must_use]
#[allow(clippy::too_many_arguments)]
pub fn auto_reference_solvent_with_window(
    spec: &[f64],
    offset_ppm: f64,
    sw_hz: f64,
    sf_mhz: f64,
    nucleus: &str,
    solvent_name: &str,
    temp_k: Option<f64>,
    search_half_ppm_override: Option<f64>,
) -> Option<SolventReferenceResult> {
    let n = spec.len();
    if n < 16
        || !(sw_hz.is_finite() && sw_hz > 0.0)
        || !(sf_mhz.is_finite() && sf_mhz > 0.0)
        || !offset_ppm.is_finite()
    {
        return None;
    }
    let solvent = parse_solvent(solvent_name)?;
    let entry = solvent_entry(solvent);
    let nuc = normalize_nucleus_token(nucleus);

    let (target_ppm, mult, j_hz, default_search_half_ppm) = match nuc.as_str() {
        "1H" | "H1" => {
            let target = if solvent == Solvent::D2O {
                let t = temp_k
                    .filter(|t| t.is_finite() && (250.0..=400.0).contains(t))
                    .unwrap_or(298.15);
                d2o_hod_ppm(t)
            } else {
                entry.h1_ppm
            };
            (target, entry.h1_mult, entry.h1_j_hz, 0.50)
        }
        "13C" | "C13" => {
            let target = entry.c13_ppm?;
            (target, entry.c13_mult.unwrap_or(SolventMultiplet::Singlet), entry.c13_j_hz.unwrap_or(0.0), 3.0)
        }
        _ => return None,
    };
    if !target_ppm.is_finite() {
        return None;
    }

    let search_half_ppm = match search_half_ppm_override {
        Some(w) if w.is_finite() && w > 0.0 => w,
        _ => default_search_half_ppm,
    };

    let sw_ppm = sw_hz / sf_mhz;
    let ppm_per_bin = sw_ppm / n as f64;
    let hz_per_bin = sw_hz / n as f64;
    let j_bins = j_hz / hz_per_bin;

    let ppm_of = |idx: f64| -> f64 { offset_ppm - idx * ppm_per_bin };
    let idx_of = |ppm: f64| -> f64 { (offset_ppm - ppm) / ppm_per_bin };

    let hi_ppm = target_ppm + search_half_ppm;
    let lo_ppm = target_ppm - search_half_ppm;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let k_start = idx_of(hi_ppm).floor().max(1.0) as usize;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let k_end = (idx_of(lo_ppm).ceil().min((n - 2) as f64)) as usize;
    if k_start >= k_end {
        return None;
    }

    // Estimate noise floor using stride-4 / stride-8 MAD so 2x/4x zero-filling and EM
    // apodization do not underestimate sigma and cause pure-noise false locks.
    let sigma = strided_mad_sigma(spec, 4).max(strided_mad_sigma(spec, 8));
    if !sigma.is_finite() {
        return None;
    }
    let snr_floor = if sigma > 0.0 { MIN_SOLVENT_PEAK_SNR * sigma } else { 0.0 };

    // Collect local positive maxima inside the search window.
    let mut win_max = 0.0_f64;
    for &v in &spec[k_start..=k_end] {
        if v.is_finite() && v > win_max {
            win_max = v;
        }
    }
    if win_max <= 0.0 {
        return None;
    }

    // Gate all solvent candidates (both structured deuterium multiplets and singlets such as
    // 1H CDCl3, D2O, or C6D6) purely on the absolute SNR floor rather than a fraction of
    // `win_max`, so weak residual solvent peaks next to tall analyte signals are never discarded.
    let is_structured_multiplet = matches!(
        mult,
        SolventMultiplet::DeuteriumTriplet
            | SolventMultiplet::DeuteriumQuintet
            | SolventMultiplet::DeuteriumSeptet
    );
    let min_height = if snr_floor > 0.0 { snr_floor } else { 1.0e-4 * win_max };

    // Half-width (~15 Hz) for local wing-baseline prominence on singlet candidates: scan
    // outward from each local maximum until reaching a higher point or `wing_r` bins, and
    // take the median of the visited samples on each side. Stopping at `s > v` prevents
    // jumping over an adjacent parent peak, while using the median (rather than min) avoids
    // the `-2.5 sigma` extreme-value dip that lets noise ripples on Lorentzian skirts pass.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let wing_r = (15.0 / hz_per_bin).clamp(12.0, 128.0) as usize;
    let median_of = |vals: &mut Vec<f64>| -> f64 {
        if vals.is_empty() {
            return 0.0;
        }
        let mid = vals.len() / 2;
        let (_, med, _) = vals.select_nth_unstable_by(mid, f64::total_cmp);
        *med
    };

    let mut scratch: Vec<f64> = Vec::with_capacity(wing_r);
    let mut candidates: Vec<(usize, f64)> = Vec::new();
    for k in k_start..=k_end {
        let v = spec[k];
        if !(v.is_finite() && spec[k - 1].is_finite() && spec[k + 1].is_finite()) {
            continue;
        }
        if v >= min_height && v >= spec[k - 1] && v > spec[k + 1] {
            if !is_structured_multiplet && sigma > 0.0 {
                scratch.clear();
                let l_lim = k.saturating_sub(wing_r);
                for j in (l_lim..k).rev() {
                    let s = spec[j];
                    if !s.is_finite() || s > v {
                        break;
                    }
                    scratch.push(s);
                }
                let l_med = median_of(&mut scratch);

                scratch.clear();
                let r_lim = (k + wing_r).min(n - 1);
                for &s in &spec[(k + 1)..=r_lim] {
                    if !s.is_finite() || s > v {
                        break;
                    }
                    scratch.push(s);
                }
                let r_med = median_of(&mut scratch);

                let local_base = l_med.max(r_med).max(0.0);
                if v - local_base < min_height {
                    continue;
                }
            }
            candidates.push((k, v));
        }
    }
    if candidates.is_empty() {
        return None;
    }

    // Score each candidate by multiplet match, proximity to target_ppm, and log-amplitude.
    // For singlets (e.g. 1H CDCl3, D2O, C6D6), a sharp proximity kernel within ~±0.025 ppm
    // lets a weak on-target residual peak (down to ~1% of a nearby aromatic analyte) win, while
    // log-amplitude ensures genuine shifted solvent peaks beat tiny (1e-4) sinc truncation
    // ripples on unapodized spectra.
    let proton_singlet = mult == SolventMultiplet::Singlet && matches!(nuc.as_str(), "1H" | "H1");
    // Neighbours count also just outside the search window.
    let maxima: Vec<(usize, f64)> = if proton_singlet {
        let pad = (15.0 / hz_per_bin) as usize;
        (k_start.saturating_sub(pad).max(1)..=(k_end + pad).min(n - 2))
            .filter(|&k| spec[k] >= min_height && spec[k] >= spec[k - 1] && spec[k] > spec[k + 1])
            .map(|k| (k, spec[k]))
            .collect()
    } else {
        Vec::new()
    };
    let look_of = |k: usize| line_look(spec, k, &maxima, hz_per_bin, sigma);
    let mut best: Option<(f64, usize, f64, bool)> = None;
    for &(k, h) in &candidates {
        let (pat_score, verified) = score_deuterium_multiplet(spec, k, mult, j_bins);
        let dist_ppm = (ppm_of(k as f64) - target_ppm).abs();
        let dist_frac = (dist_ppm / search_half_ppm).min(1.0);
        let amp_norm = h / win_max;
        let total = if is_structured_multiplet {
            let verify_bonus = if verified { 2.5 } else { 0.0 };
            verify_bonus + 1.5 * pat_score + 0.8 * amp_norm - 0.35 * dist_frac
        } else {
            let near_bonus = 1.2 / (1.0 + (dist_ppm / 0.025).powi(2));
            let log_amp = amp_norm.max(1.0e-6).log10();
            // A line of a multiplet is no residual solvent, however near it lies.
            let multiplet_penalty = match if proton_singlet { look_of(k) } else { LineLook::Single } {
                LineLook::Single => 0.0,
                LineLook::Paired => 0.8,
                LineLook::Split => 1.1,
            };
            1.5 * pat_score + near_bonus + 0.5 * log_amp - 0.5 * dist_frac - multiplet_penalty
        };
        if !total.is_finite() {
            continue;
        }
        if best.is_none_or(|b| total > b.0) {
            best = Some((total, k, pat_score, verified));
        }
    }

    // HOD moves with temperature, pH and salt, so for D2O a small signal may sit closer to the
    // expected shift than the water itself. One signal far above all others here is the water.
    let water = (solvent == Solvent::D2O)
        .then(|| dominant_candidate(&candidates, |k| ppm_of(k as f64), target_ppm))
        .flatten();
    if let Some(k) = water {
        best = Some((0.0, k, 1.0, true));
    }

    let (_, best_k, pattern_score, multiplet_verified) = best?;

    if sigma > 0.0 && spec[best_k] < MIN_SOLVENT_PEAK_SNR * sigma {
        return None;
    }

    let sub_k = parabolic_peak_index(spec, best_k);
    let observed_ppm = ppm_of(sub_k);
    let delta_ppm = target_ppm - observed_ppm;
    if !(target_ppm.is_finite() && observed_ppm.is_finite() && delta_ppm.is_finite()) {
        return None;
    }

    // When calibrated `procs` metadata supplied a tight search window, prefer leaving the
    // axis unshifted over locking a singlet onto a nearby analyte peak > 0.02 ppm away.
    if mult == SolventMultiplet::Singlet
        && search_half_ppm_override.is_some()
        && water.is_none()
        && delta_ppm.abs()
            > if proton_singlet
                && spec[best_k] <= 0.5 * win_max
                && look_of(best_k) == LineLook::Single
            {
                MAX_CLEAR_SINGLET_SHIFT_PPM
            } else {
                MAX_TIGHT_SINGLET_SHIFT_PPM
            }
    {
        return None;
    }

    Some(SolventReferenceResult {
        solvent,
        target_ppm,
        observed_ppm,
        delta_ppm,
        pattern_score,
        multiplet_verified,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Aromatic region of a real mixture: residual CHCl3 at 7.216 between multiplets, one of them
    /// right at 7.26.
    #[test]
    fn chloroform_is_the_single_line_not_the_multiplet_at_7_26() {
        let (n, offset, sw_hz, sf) = (131_072_usize, 12.0, 8000.0, 400.0);
        let aromatic = [
            (7.3475, 150.0), (7.3285, 190.0), (7.3080, 110.0), (7.3025, 50.0), (7.2815, 78.0),
            (7.2787, 70.0), (7.2595, 76.0), (7.2570, 72.0), (7.1935, 330.0), (7.1905, 330.0),
            (7.1745, 450.0), (7.1720, 470.0), (7.1565, 340.0), (7.1030, 430.0), (7.0890, 430.0),
        ];
        let spectrum = |lines: &[(f64, f64)]| -> Vec<f64> {
            (0..n)
                .map(|i| {
                    let hz = (offset - i as f64 * (sw_hz / sf) / n as f64) * sf;
                    let noise = 0.05 * ((i * 7919 % 1000) as f64 / 500.0 - 1.0);
                    noise + lines.iter().map(|(ppm, h)| h / (1.0 + ((hz - ppm * sf) / 0.45).powi(2))).sum::<f64>()
                })
                .collect()
        };
        let lock = |lines: &[(f64, f64)], tight: Option<f64>| {
            auto_reference_solvent_with_window(&spectrum(lines), offset, sw_hz, sf, "1H", "CDCl3", None, tight)
                .map(|r| r.observed_ppm)
        };
        let with = [&aromatic[..], &[(7.2160, 150.0)]].concat();
        for tight in [None, Some(0.20)] {
            let found = lock(&with, tight);
            assert!((found.unwrap() - 7.216).abs() < 1e-3, "{found:?}");
        }
        // Without chloroform a calibrated axis is better left alone than moved to an aromatic line.
        assert!(lock(&aromatic, Some(0.20)).is_none_or(|ppm| (ppm - 7.26).abs() > 0.01));
    }

    #[test]
    fn d2o_locks_onto_the_big_water_signal_not_a_small_one_at_the_expected_shift() {
        let (n, offset, sw_hz, sf) = (32_768_usize, 12.0, 6400.0, 400.0);
        let spectrum = |lines: &[(f64, f64)]| -> Vec<f64> {
            (0..n)
                .map(|i| {
                    let hz = (offset - i as f64 * (sw_hz / sf) / n as f64) * sf;
                    let noise = 1e-4 * ((i * 7919 % 1000) as f64 / 500.0 - 1.0);
                    noise + lines.iter().map(|(ppm, h)| h / (1.0 + ((hz - ppm * sf) / 0.8).powi(2))).sum::<f64>()
                })
                .collect()
        };
        let lock = |lines: &[(f64, f64)], tight: Option<f64>| {
            auto_reference_solvent_with_window(&spectrum(lines), offset, sw_hz, sf, "1H", "D2O", None, tight)
                .map(|r| r.observed_ppm)
        };
        let target = d2o_hod_ppm(298.15);
        for tight in [None, Some(0.20)] {
            let found = lock(&[(target - 0.09, 1.0), (target, 0.035), (target + 0.17, 0.08)], tight);
            assert!((found.unwrap() - (target - 0.09)).abs() < 1e-3, "{found:?}");
            // Suppressed water beside taller signals: the expected shift still decides.
            let found = lock(&[(target - 0.12, 0.5), (target, 0.3), (target + 0.17, 0.4)], tight);
            assert!((found.unwrap() - target).abs() < 1e-3, "{found:?}");
        }
    }

    #[test]
    fn iupac_xi_ratios_propagate_accurately() {
        let sf_1h = 500.13;
        let sf_13c = propagate_iupac_xi_sf(sf_1h, "13C").unwrap();
        let sf_19f = propagate_iupac_xi_sf(sf_1h, "19F").unwrap();
        let sf_31p = propagate_iupac_xi_sf(sf_1h, "31P").unwrap();
        let sf_15n = propagate_iupac_xi_sf(sf_1h, "15N").unwrap();
        assert!((sf_13c - 125.757_788_526).abs() < 1e-9);
        assert!((sf_19f - 470.592_377_214_3).abs() < 1e-9);
        assert!((sf_31p - 202.456_334_964_6).abs() < 1e-9);
        assert!((sf_15n - 50.677_732_785_6).abs() < 1e-9);
    }

    #[test]
    fn iupac_xi_extended_nuclei_11b_29si_2h_7li_match_iupac_2001() {
        assert_eq!(iupac_xi_ratio("11B"), Some(IUPAC_XI_11B));
        assert_eq!(iupac_xi_ratio("B11"), Some(IUPAC_XI_11B));
        assert_eq!(iupac_xi_ratio("29Si"), Some(IUPAC_XI_29SI));
        assert_eq!(iupac_xi_ratio("Si29"), Some(IUPAC_XI_29SI));
        assert_eq!(iupac_xi_ratio("2H"), Some(IUPAC_XI_2H));
        assert_eq!(iupac_xi_ratio("H2"), Some(IUPAC_XI_2H));
        assert_eq!(iupac_xi_ratio("7Li"), Some(IUPAC_XI_7LI));
        assert_eq!(iupac_xi_ratio("Li7"), Some(IUPAC_XI_7LI));

        let sf_1h = 500.0;
        assert!((propagate_iupac_xi_sf(sf_1h, "11B").unwrap() - 160.419_870).abs() < 1e-9);
        assert!((propagate_iupac_xi_sf(sf_1h, "29Si").unwrap() - 99.335_935).abs() < 1e-9);
        assert!((propagate_iupac_xi_sf(sf_1h, "2H").unwrap() - 76.753_045).abs() < 1e-9);
        assert!((propagate_iupac_xi_sf(sf_1h, "7Li").unwrap() - 194.318_985).abs() < 1e-9);
    }

    #[test]
    fn d2o_temperature_formula_matches_gottlieb() {
        assert!((d2o_hod_ppm(298.15) - 4.768_187_5).abs() < 1e-6);
        assert!(d2o_hod_ppm(310.15) < d2o_hod_ppm(293.15));
    }
}

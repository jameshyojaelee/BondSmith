//! High-resolution IUPAC (CIAAW 2021 / AME2020) isotope pattern & ESI mass envelope simulator.
//!
//! Computes exact isotopic fine-structure clusters via polynomial convolution with binary
//! exponentiation and pruning (`1e-6` threshold, capped at the top 64 peaks), using exact
//! AME2020 nuclide masses from [`crate::mass::nuclide_mass`] and CODATA 2022 electron mass
//! corrections ([`ELECTRON_MASS_U`]).

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::mass::{Composition, ELECTRON_MASS_U, most_abundant_isotope, nuclide_mass};

/// Pruning threshold for final isotopic peaks (relative to total probability `1.0`).
const FINAL_PROB_THRESHOLD: f64 = 1e-6;
/// Intermediate pruning threshold during polynomial convolution.
const INTERMEDIATE_PROB_THRESHOLD: f64 = 1e-9;
/// Maximum number of peaks retained in [`IsotopePattern::peaks`].
const MAX_PEAKS: usize = 64;
/// `2 * sqrt(2 * ln(2))`, converting Gaussian FWHM to standard deviation `sigma = FWHM / FWHM_TO_SIGMA`.
const FWHM_TO_SIGMA: f64 = 2.354_820_045_030_949_3;

/// Supported ESI adduct ionization states for isotope pattern simulation.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum IsotopeAdduct {
    /// Neutral molecule `M` (or the composition's intrinsic charge).
    Neutral,
    /// Singly protonated `[M+H]+`.
    MPlusH,
    /// Sodiated `[M+Na]+`.
    MPlusNa,
    /// Potassiated `[M+K]+`.
    MPlusK,
    /// Deprotonated `[M-H]-`.
    MMinusH,
    /// Chloride adduct `[M+Cl]-`.
    MPlusCl,
    /// Doubly protonated `[M+2H]2+` (`z = +2`).
    MPlus2H,
}

impl IsotopeAdduct {
    /// Human-readable adduct notation (e.g. `"[M+H]+"`, `"[M+2H]2+"`).
    pub fn label(self) -> &'static str {
        match self {
            Self::Neutral => "M",
            Self::MPlusH => "[M+H]+",
            Self::MPlusNa => "[M+Na]+",
            Self::MPlusK => "[M+K]+",
            Self::MMinusH => "[M-H]-",
            Self::MPlusCl => "[M+Cl]-",
            Self::MPlus2H => "[M+2H]2+",
        }
    }

    /// Charge delta contributed by the adduct itself.
    pub fn charge_delta(self) -> i32 {
        match self {
            Self::Neutral => 0,
            Self::MPlusH | Self::MPlusNa | Self::MPlusK => 1,
            Self::MMinusH | Self::MPlusCl => -1,
            Self::MPlus2H => 2,
        }
    }
}

/// One simulated isotopic stick peak.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct IsotopePeak {
    /// Exact mass-to-charge ratio `m/z` (or exact mass in Da for neutral species).
    pub mz: f64,
    /// Relative intensity normalized so the base peak equals `100.0`.
    pub relative_intensity: f64,
    /// Absolute isotopic occurrence probability (`0.0..=1.0`).
    pub probability: f64,
    /// Nominal integer mass shift relative to the monoisotopic peak (can be negative, e.g. `-1` for `10B`).
    pub nominal_shift: i32,
}

/// Simulated isotopic stick spectrum and Gaussian-broadened mass envelope profile.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct IsotopePattern {
    /// Hill-system formula of the input composition.
    pub formula: String,
    /// Adduct notation (e.g. `"[M+H]+"`).
    pub adduct: String,
    /// Net ion charge `z` (`0` for neutral).
    pub charge: i32,
    /// Exact monoisotopic `m/z` (using most abundant isotope of each unlabelled element).
    pub monoisotopic_mz: f64,
    /// `m/z` of the highest-intensity peak (base peak).
    pub base_peak_mz: f64,
    /// Discrete isotopic stick peaks sorted by ascending `mz` (pruned at `1e-6`, capped at 64).
    pub peaks: Vec<IsotopePeak>,
    /// Sampled `m/z` axis for the Gaussian-broadened envelope (~160–240 points).
    pub profile_mz: Vec<f64>,
    /// Gaussian-broadened envelope intensity at each point of `profile_mz` (normalized to `0..=100`).
    pub profile_intensity: Vec<f64>,
}

/// Natural isotopic abundance entry `(mass_number, mole_fraction)` from CIAAW 2021.
#[derive(Clone, Copy, Debug)]
struct NaturalIsotope {
    mass_number: u16,
    abundance: f64,
}

/// Returns the CIAAW 2021 natural isotopic abundances `(A, mole_fraction)` for element `z`,
/// covering 50+ chemistry elements (including H, B, C, N, O, F, Na, Mg, Al, Si, P, S, Cl,
/// K, Ca, Ti, Fe, Co, Ni, Cu, Zn, Ge, As, Se, Br, Ru, Rh, Pd, Ag, Sn, I, Pt, Au, Hg, and more).
fn natural_isotopes(z: u8) -> Option<&'static [NaturalIsotope]> {
    macro_rules! iso {
        ($(($a:expr, $p:expr)),+ $(,)?) => {
            &[$(NaturalIsotope { mass_number: $a, abundance: $p }),+]
        };
    }
    match z {
        1 => Some(iso!((1, 0.999_885), (2, 0.000_115))), // H
        3 => Some(iso!((6, 0.0759), (7, 0.9241))),      // Li
        4 => Some(iso!((9, 1.0))),                      // Be
        5 => Some(iso!((10, 0.199), (11, 0.801))),      // B
        6 => Some(iso!((12, 0.9893), (13, 0.0107))),    // C
        7 => Some(iso!((14, 0.996_36), (15, 0.003_64))), // N
        8 => Some(iso!((16, 0.997_57), (17, 0.000_38), (18, 0.002_05))), // O
        9 => Some(iso!((19, 1.0))),                     // F
        11 => Some(iso!((23, 1.0))),                    // Na
        12 => Some(iso!((24, 0.7899), (25, 0.1000), (26, 0.1101))), // Mg
        13 => Some(iso!((27, 1.0))),                    // Al
        14 => Some(iso!((28, 0.922_23), (29, 0.046_85), (30, 0.030_92))), // Si
        15 => Some(iso!((31, 1.0))),                    // P
        16 => Some(iso!(
            (32, 0.9499),
            (33, 0.0075),
            (34, 0.0425),
            (36, 0.0001)
        )), // S
        17 => Some(iso!((35, 0.7576), (37, 0.2424))),   // Cl
        19 => Some(iso!((39, 0.932_581), (40, 0.000_117), (41, 0.067_302))), // K
        20 => Some(iso!(
            (40, 0.969_41),
            (42, 0.006_47),
            (43, 0.001_35),
            (44, 0.020_86),
            (46, 0.000_04),
            (48, 0.001_87)
        )), // Ca
        22 => Some(iso!(
            (46, 0.0825),
            (47, 0.0744),
            (48, 0.7372),
            (49, 0.0541),
            (50, 0.0518)
        )), // Ti
        23 => Some(iso!((50, 0.002_50), (51, 0.997_50))), // V
        24 => Some(iso!(
            (50, 0.043_45),
            (52, 0.837_89),
            (53, 0.095_01),
            (54, 0.023_65)
        )), // Cr
        25 => Some(iso!((55, 1.0))),                    // Mn
        26 => Some(iso!(
            (54, 0.058_45),
            (56, 0.917_54),
            (57, 0.021_19),
            (58, 0.002_82)
        )), // Fe
        27 => Some(iso!((59, 1.0))),                    // Co
        28 => Some(iso!(
            (58, 0.680_77),
            (60, 0.262_23),
            (61, 0.011_40),
            (62, 0.036_35),
            (64, 0.009_25)
        )), // Ni
        29 => Some(iso!((63, 0.6915), (65, 0.3085))),   // Cu
        30 => Some(iso!(
            (64, 0.4917),
            (66, 0.2773),
            (67, 0.0404),
            (68, 0.1845),
            (70, 0.0061)
        )), // Zn
        31 => Some(iso!((69, 0.601_08), (71, 0.398_92))), // Ga
        32 => Some(iso!(
            (70, 0.2057),
            (72, 0.2745),
            (73, 0.0775),
            (74, 0.3650),
            (76, 0.0773)
        )), // Ge
        33 => Some(iso!((75, 1.0))),                    // As
        34 => Some(iso!(
            (74, 0.0089),
            (76, 0.0937),
            (77, 0.0763),
            (78, 0.2377),
            (80, 0.4961),
            (82, 0.0873)
        )), // Se
        35 => Some(iso!((79, 0.5069), (81, 0.4931))),   // Br
        42 => Some(iso!(
            (92, 0.1453),
            (94, 0.0915),
            (95, 0.1584),
            (96, 0.1667),
            (97, 0.0960),
            (98, 0.2439),
            (100, 0.0982)
        )), // Mo
        44 => Some(iso!(
            (96, 0.0554),
            (98, 0.0187),
            (99, 0.1276),
            (100, 0.1260),
            (101, 0.1706),
            (102, 0.3155),
            (104, 0.1862)
        )), // Ru
        45 => Some(iso!((103, 1.0))),                   // Rh
        46 => Some(iso!(
            (102, 0.0102),
            (104, 0.1114),
            (105, 0.2233),
            (106, 0.2733),
            (108, 0.2646),
            (110, 0.1172)
        )), // Pd
        47 => Some(iso!((107, 0.518_39), (109, 0.481_61))), // Ag
        48 => Some(iso!(
            (106, 0.0125),
            (108, 0.0089),
            (110, 0.1249),
            (111, 0.1280),
            (112, 0.2413),
            (113, 0.1222),
            (114, 0.2873),
            (116, 0.0749)
        )), // Cd
        50 => Some(iso!(
            (112, 0.0097),
            (114, 0.0066),
            (115, 0.0034),
            (116, 0.1454),
            (117, 0.0768),
            (118, 0.2422),
            (119, 0.0859),
            (120, 0.3258),
            (122, 0.0463),
            (124, 0.0579)
        )), // Sn
        51 => Some(iso!((121, 0.5721), (123, 0.4279))), // Sb
        52 => Some(iso!(
            (120, 0.0009),
            (122, 0.0255),
            (123, 0.0089),
            (124, 0.0474),
            (125, 0.0707),
            (126, 0.1884),
            (128, 0.3174),
            (130, 0.3408)
        )), // Te
        53 => Some(iso!((127, 1.0))),                   // I
        55 => Some(iso!((133, 1.0))),                   // Cs
        56 => Some(iso!(
            (130, 0.001_06),
            (132, 0.001_01),
            (134, 0.024_17),
            (135, 0.065_92),
            (136, 0.078_54),
            (137, 0.112_32),
            (138, 0.716_98)
        )), // Ba
        74 => Some(iso!(
            (180, 0.0012),
            (182, 0.2650),
            (183, 0.1431),
            (184, 0.3064),
            (186, 0.2843)
        )), // W
        77 => Some(iso!((191, 0.373), (193, 0.627))),   // Ir
        78 => Some(iso!(
            (190, 0.000_12),
            (192, 0.007_82),
            (194, 0.328_64),
            (195, 0.337_75),
            (196, 0.252_11),
            (198, 0.073_56)
        )), // Pt
        79 => Some(iso!((197, 1.0))),                   // Au
        80 => Some(iso!(
            (196, 0.0015),
            (198, 0.0997),
            (199, 0.1687),
            (200, 0.2310),
            (201, 0.1318),
            (202, 0.2986),
            (204, 0.0687)
        )), // Hg
        82 => Some(iso!(
            (204, 0.014),
            (206, 0.241),
            (207, 0.221),
            (208, 0.524)
        )), // Pb
        83 => Some(iso!((209, 1.0))),                   // Bi
        _ => None,
    }
}

/// Polynomial term keyed by integer nominal mass shift `delta_a = A - A_mono`.
/// Stores `(probability, prob_weighted_exact_mass)`.
type IsoPoly = BTreeMap<i32, (f64, f64)>;

fn single_atom_poly(z: u8, isotope: u16) -> Option<(IsoPoly, f64)> {
    if isotope != 0 {
        let m = nuclide_mass(z, isotope)?;
        let mut poly = BTreeMap::new();
        poly.insert(0, (1.0, m));
        return Some((poly, m));
    }

    if let Some(table) = natural_isotopes(z) {
        let mono_a = most_abundant_isotope(z).unwrap_or_else(|| {
            table
                .iter()
                .max_by(|a, b| a.abundance.total_cmp(&b.abundance))
                .map_or(0, |x| x.mass_number)
        });
        let mono_mass = nuclide_mass(z, mono_a)?;
        let mut poly = BTreeMap::new();
        for entry in table {
            if let Some(m) = nuclide_mass(z, entry.mass_number) {
                let da = i32::from(entry.mass_number) - i32::from(mono_a);
                let slot = poly.entry(da).or_insert((0.0, 0.0));
                slot.0 += entry.abundance;
                slot.1 += entry.abundance * m;
            }
        }
        // Convert weighted sum into exact centroid mass per bin.
        for (prob, mass_sum) in poly.values_mut() {
            if *prob > 0.0 {
                *mass_sum /= *prob;
            }
        }
        Some((poly, mono_mass))
    } else {
        let mono_a = most_abundant_isotope(z)?;
        let m = nuclide_mass(z, mono_a)?;
        let mut poly = BTreeMap::new();
        poly.insert(0, (1.0, m));
        Some((poly, m))
    }
}

fn convolve(a: &IsoPoly, b: &IsoPoly) -> IsoPoly {
    let mut acc: BTreeMap<i32, (f64, f64)> = BTreeMap::new();
    for (&da1, &(p1, m1)) in a {
        for (&da2, &(p2, m2)) in b {
            let p = p1 * p2;
            if p < INTERMEDIATE_PROB_THRESHOLD {
                continue;
            }
            let entry = acc.entry(da1 + da2).or_insert((0.0, 0.0));
            entry.0 += p;
            entry.1 += p * (m1 + m2);
        }
    }
    let mut out = BTreeMap::new();
    for (da, (prob, mass_sum)) in acc {
        if prob >= INTERMEDIATE_PROB_THRESHOLD {
            out.insert(da, (prob, mass_sum / prob));
        }
    }
    out
}

fn poly_pow(base: &IsoPoly, mut exp: u32) -> IsoPoly {
    let mut result = BTreeMap::new();
    result.insert(0, (1.0, 0.0));
    if exp == 0 {
        return result;
    }
    let mut power = base.clone();
    while exp > 0 {
        if exp & 1 == 1 {
            result = convolve(&result, &power);
        }
        exp >>= 1;
        if exp > 0 {
            power = convolve(&power, &power);
        }
    }
    result
}

/// Simulates the high-resolution IUPAC isotope pattern and Gaussian-broadened ESI mass
/// envelope for `composition` under `adduct` at resolving power `resolution`
/// (`FWHM = mz / resolution`, e.g. `10_000.0` or `30_000.0`).
pub fn simulate_isotope_pattern(
    composition: &Composition,
    adduct: IsotopeAdduct,
    resolution: f64,
) -> IsotopePattern {
    let formula = composition.hill_formula();
    let adduct_label = adduct.label().to_string();
    let charge = composition.net_charge() + adduct.charge_delta();
    let z_abs = f64::from(charge.abs().max(1));
    let eff_resolution = if resolution.is_finite() && resolution > 0.0 {
        resolution
    } else {
        10_000.0
    };

    // Build effective nuclide counts after applying adduct atoms.
    let mut counts: BTreeMap<(u8, u16), u32> = BTreeMap::new();
    for (nuc, count) in composition.iter() {
        if nuc.z > 0 && count > 0 {
            *counts.entry((nuc.z, nuc.isotope)).or_insert(0) += count;
        }
    }

    let mass_offset = 0.0;
    match adduct {
        IsotopeAdduct::Neutral => {}
        IsotopeAdduct::MPlusH => {
            *counts.entry((1, 0)).or_insert(0) += 1;
        }
        IsotopeAdduct::MPlusNa => {
            *counts.entry((11, 0)).or_insert(0) += 1;
        }
        IsotopeAdduct::MPlusK => {
            *counts.entry((19, 0)).or_insert(0) += 1;
        }
        IsotopeAdduct::MPlusCl => {
            *counts.entry((17, 0)).or_insert(0) += 1;
        }
        IsotopeAdduct::MPlus2H => {
            *counts.entry((1, 0)).or_insert(0) += 2;
        }
        IsotopeAdduct::MMinusH => {
            if let Some(h_cnt) = counts.get_mut(&(1, 0))
                && *h_cnt > 0
            {
                *h_cnt -= 1;
            } else if let Some(h1_cnt) = counts.get_mut(&(1, 1))
                && *h1_cnt > 0
            {
                *h1_cnt -= 1;
            } else {
                // Physically impossible to deprotonate `[M-H]-` from an H-free/perdeuterated species.
                return IsotopePattern {
                    formula,
                    adduct: adduct_label,
                    charge,
                    monoisotopic_mz: 0.0,
                    base_peak_mz: 0.0,
                    peaks: Vec::new(),
                    profile_mz: Vec::new(),
                    profile_intensity: Vec::new(),
                };
            }
        }
    }

    const MAX_ISOTOPE_ATOM_COUNT: u32 = 20_000;
    let total_atoms: u64 = counts.values().map(|&c| u64::from(c)).sum();
    if counts.values().all(|&c| c == 0) || total_atoms > u64::from(MAX_ISOTOPE_ATOM_COUNT) {
        return IsotopePattern {
            formula,
            adduct: adduct_label,
            charge,
            monoisotopic_mz: 0.0,
            base_peak_mz: 0.0,
            peaks: Vec::new(),
            profile_mz: Vec::new(),
            profile_intensity: Vec::new(),
        };
    }

    // Exact polynomial convolution over all nuclide groups.
    let mut total_poly = BTreeMap::new();
    total_poly.insert(0, (1.0, 0.0));
    let mut mono_neutral_mass = mass_offset;

    for ((z, iso), count) in counts {
        if count == 0 {
            continue;
        }
        if let Some((atom_poly, atom_mono)) = single_atom_poly(z, iso) {
            mono_neutral_mass += atom_mono * f64::from(count);
            let elem_poly = poly_pow(&atom_poly, count);
            total_poly = convolve(&total_poly, &elem_poly);
        }
    }

    // Electron mass adjustment: cation (+z) loses z electrons, anion (-z) gains |z| electrons.
    let electron_correction = -f64::from(charge) * ELECTRON_MASS_U;
    let monoisotopic_mz = (mono_neutral_mass + electron_correction) / z_abs;

    // Collect peaks above threshold, cap at top 64 by probability, then sort by ascending mz.
    let mut raw_peaks: Vec<(i32, f64, f64)> = total_poly
        .into_iter()
        .filter(|&(_, (prob, _))| prob >= FINAL_PROB_THRESHOLD)
        .map(|(da, (prob, mass))| {
            let mz = (mass + mass_offset + electron_correction) / z_abs;
            (da, prob, mz)
        })
        .collect();

    if raw_peaks.len() > MAX_PEAKS {
        raw_peaks.sort_by(|a, b| b.1.total_cmp(&a.1));
        raw_peaks.truncate(MAX_PEAKS);
    }

    let max_prob = raw_peaks
        .iter()
        .map(|p| p.1)
        .fold(0.0_f64, f64::max)
        .max(1e-30);

    let mut peaks: Vec<IsotopePeak> = raw_peaks
        .into_iter()
        .map(|(da, prob, mz)| IsotopePeak {
            mz,
            relative_intensity: (prob / max_prob) * 100.0,
            probability: prob,
            nominal_shift: da,
        })
        .collect();

    peaks.sort_by(|a, b| a.mz.total_cmp(&b.mz));

    let base_peak_mz = peaks
        .iter()
        .max_by(|a, b| a.probability.total_cmp(&b.probability))
        .map_or(monoisotopic_mz, |p| p.mz);

    let (profile_mz, profile_intensity) =
        build_gaussian_profile(&peaks, monoisotopic_mz, z_abs, eff_resolution);

    IsotopePattern {
        formula,
        adduct: adduct_label,
        charge,
        monoisotopic_mz,
        base_peak_mz,
        peaks,
        profile_mz,
        profile_intensity,
    }
}

/// Builds a ~160–240 point Gaussian-broadened mass envelope (`FWHM = mz / resolution`),
/// placing adaptive samples around each prominent stick peak so peak apexes stay exact
/// even at high resolving power (e.g. `R = 30_000+`).
fn build_gaussian_profile(
    peaks: &[IsotopePeak],
    monoisotopic_mz: f64,
    z_abs: f64,
    resolution: f64,
) -> (Vec<f64>, Vec<f64>) {
    if peaks.is_empty() {
        return (Vec::new(), Vec::new());
    }

    let default_lo = (monoisotopic_mz - 0.5 / z_abs).max(0.0);
    let default_hi = monoisotopic_mz + 5.5 / z_abs;

    let mut lo = default_lo;
    let mut hi = default_hi;
    for p in peaks {
        if p.relative_intensity >= 0.5 {
            lo = lo.min((p.mz - 0.5 / z_abs).max(0.0));
            hi = hi.max(p.mz + 0.8 / z_abs);
        }
    }
    if hi <= lo {
        hi = lo + 1.0;
    }

    // Pick top 12 prominent peaks for fine local sampling (7 samples each = <=84 points),
    // merged with ~140 uniform background points -> ~180–220 total points.
    let mut prominent: Vec<&IsotopePeak> = peaks
        .iter()
        .filter(|p| p.relative_intensity >= 0.25 && p.mz >= lo && p.mz <= hi)
        .collect();
    prominent.sort_by(|a, b| b.relative_intensity.total_cmp(&a.relative_intensity));
    prominent.truncate(12);

    let mut grid: Vec<f64> = Vec::with_capacity(240);
    let n_uniform = 140usize;
    let step = (hi - lo) / (n_uniform - 1) as f64;
    for i in 0..n_uniform {
        grid.push(lo + step * i as f64);
    }

    const OFFSETS: [f64; 7] = [-2.5, -1.25, -0.5, 0.0, 0.5, 1.25, 2.5];
    for p in &prominent {
        let sigma = (p.mz.abs().max(1.0) / (resolution * FWHM_TO_SIGMA)).max(1e-6);
        for &k in &OFFSETS {
            let x = p.mz + k * sigma;
            if x >= lo && x <= hi {
                grid.push(x);
            }
        }
    }

    grid.sort_by(f64::total_cmp);
    // Deduplicate near-identical m/z points while keeping ~160–240 points.
    let min_sep = (hi - lo) * 1e-6;
    let mut profile_mz: Vec<f64> = Vec::with_capacity(grid.len());
    for x in grid {
        if profile_mz.last().is_none_or(|&prev| (x - prev) > min_sep) {
            profile_mz.push(x);
        }
    }

    let mut profile_intensity = vec![0.0_f64; profile_mz.len()];
    for p in peaks {
        if p.relative_intensity < 1e-3 {
            continue;
        }
        let sigma = (p.mz.abs().max(1.0) / (resolution * FWHM_TO_SIGMA)).max(1e-6);
        let inv_two_sigma_sq = 0.5 / (sigma * sigma);
        let cutoff = 6.0 * sigma;
        // Binary search to evaluate only within +-6 sigma of peak center.
        let start = profile_mz.partition_point(|&x| x < p.mz - cutoff);
        for i in start..profile_mz.len() {
            let dx = profile_mz[i] - p.mz;
            if dx > cutoff {
                break;
            }
            profile_intensity[i] += p.relative_intensity * (-dx * dx * inv_two_sigma_sq).exp();
        }
    }

    let max_val = profile_intensity
        .iter()
        .copied()
        .fold(0.0_f64, f64::max);
    if max_val > 0.0 {
        let scale = 100.0 / max_val;
        for v in &mut profile_intensity {
            *v *= scale;
        }
    }

    (profile_mz, profile_intensity)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn natural_abundance_tables_sum_to_one() {
        let required: &[u8] = &[
            1, 5, 6, 7, 8, 9, 11, 12, 13, 14, 15, 16, 17, 19, 20, 22, 26, 27, 28, 29, 30, 32, 33,
            34, 35, 44, 45, 46, 47, 50, 53, 78, 79, 80,
        ];
        for &z in required {
            let table = natural_isotopes(z).unwrap_or_else(|| panic!("missing element Z={z}"));
            let sum: f64 = table.iter().map(|e| e.abundance).sum();
            assert!(
                (sum - 1.0).abs() < 1e-4,
                "Z={z} abundances sum to {sum}, expected 1.0"
            );
            for e in table {
                assert!(
                    nuclide_mass(z, e.mass_number).is_some(),
                    "AME2020 missing nuclide ({z}, {})",
                    e.mass_number
                );
            }
        }
    }
}

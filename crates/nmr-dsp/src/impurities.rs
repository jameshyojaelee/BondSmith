//! Fulmer et al. (*Organometallics* **2010**, *29*, 2176–2179) NMR trace-impurity library
//! and multi-signal confirmation detector across the 10 major deuterated laboratory solvents.
//!
//! Covers 22 ubiquitous organic synthesis and organometallic trace contaminants (`H2O`,
//! `EtOAc`, `DCM`, `Et2O`, `THF`, `Hexanes`, `Toluene`, `Acetone`, `MeCN`, `DMF`, `DMSO`,
//! `MeOH`, `EtOH`, `iPrOH`, `CHCl3`, `AcOH`, `Et3N`, `H grease`, `Silicone grease`, `BHT`,
//! `1,4-Dioxane`, and `Pyridine`) across `CDCl3`, `DMSO-d6`, `CD3OD`, `D2O`, `Acetone-d6`,
//! `CD3CN`, `C6D6`, `CD2Cl2`, `THF-d8`, and `Toluene-d8` for both `1H` and `13C` NMR.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::multiplet::Peak1D;
use crate::reference::{Solvent, parse_solvent};

/// Default minimum confirmation confidence required before [`impurity_exclusion_windows`]
/// generates an exclusion window for a detected impurity.
///
/// Intrinsic single-resonance contaminants (e.g. `DCM`, `Silicone grease`, `H2O`) score
/// `>= 0.47` even at the tolerance boundary and are included, whereas unconfirmed 1-of-N
/// single-peak coincidences on multi-signal compounds score `<= 0.35` and are withheld so
/// genuine analyte signals are not accidentally masked.
pub const DEFAULT_EXCLUSION_MIN_CONFIDENCE: f64 = 0.45;

/// The 10 major deuterated NMR solvents tabulated in the embedded Fulmer (2010) library.
pub const FULMER_IMPURITY_SOLVENTS: [Solvent; 10] = [
    Solvent::CdCl3,
    Solvent::DmsoD6,
    Solvent::Cd3Od,
    Solvent::D2O,
    Solvent::AcetoneD6,
    Solvent::Cd3Cn,
    Solvent::C6D6,
    Solvent::Cd2Cl2,
    Solvent::ThfD8,
    Solvent::TolueneD8,
];

/// The 22 ubiquitous laboratory trace impurities tabulated in the embedded Fulmer (2010) library.
pub const FULMER_IMPURITY_COMPOUNDS: &[(&str, &str)] = &[
    ("Water", "H2O"),
    ("Ethyl acetate", "EtOAc"),
    ("Dichloromethane", "DCM"),
    ("Diethyl ether", "Et2O"),
    ("Tetrahydrofuran", "THF"),
    ("Hexanes", "n-hexane"),
    ("Toluene", "Toluene"),
    ("Acetone", "Acetone"),
    ("Acetonitrile", "MeCN"),
    ("N,N-Dimethylformamide", "DMF"),
    ("Dimethyl sulfoxide", "DMSO"),
    ("Methanol", "MeOH"),
    ("Ethanol", "EtOH"),
    ("Isopropanol", "iPrOH"),
    ("Chloroform", "CHCl3"),
    ("Acetic acid", "AcOH"),
    ("Triethylamine", "Et3N"),
    ("H grease", "H grease"),
    ("Silicone grease", "Silicone grease"),
    ("BHT", "BHT"),
    ("1,4-Dioxane", "1,4-Dioxane"),
    ("Pyridine", "Pyridine"),
];

/// A single Fulmer (2010) literature reference signal for a trace impurity in a specific
/// deuterated solvent and nucleus (`"1H"` or `"13C"`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ImpurityPeakRef {
    /// Full compound name (e.g. `"Ethyl acetate"`, `"Silicone grease"`).
    pub compound: String,
    /// Concise laboratory abbreviation (e.g. `"EtOAc"`, `"DCM"`, `"Et2O"`).
    pub short_name: String,
    /// Signal / group label (e.g. `"CH2 (q)"`, `"CH3CO (s)"`, `"CH3 (t)"`).
    pub signal_label: String,
    /// Canonical NMR nucleus (`"1H"` or `"13C"`).
    pub nucleus: String,
    /// Literature Fulmer (2010) chemical shift (ppm) in the target deuterated solvent.
    pub shift_ppm: f64,
    /// Expected multiplicity (`"s"`, `"d"`, `"t"`, `"q"`, `"sept"`, `"m"`, `"br s"`).
    pub multiplicity: String,
    /// Expected scalar coupling `J` (Hz), when resolved and characteristic.
    pub j_hz: Option<f64>,
}

/// Pairing between one Fulmer (2010) reference signal and an observed 1D NMR peak.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MatchedImpurityPeak {
    /// Literature reference signal from Fulmer (2010).
    pub reference: ImpurityPeakRef,
    /// Index of the matched observed [`Peak1D`] within the caller's `peaks` slice.
    pub observed_peak_index: usize,
    /// Observed chemical shift (ppm).
    pub observed_ppm: f64,
    /// Observed peak intensity.
    pub observed_intensity: f64,
    /// Signed chemical-shift residual `observed_ppm - reference.shift_ppm` (ppm).
    pub delta_ppm: f64,
}

/// Detection result for a single trace-impurity compound in a 1D NMR spectrum.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ImpurityMatch {
    /// Full compound name (e.g. `"Ethyl acetate"`).
    pub compound: String,
    /// Concise laboratory abbreviation (e.g. `"EtOAc"`).
    pub short_name: String,
    /// Target deuterated solvent.
    pub solvent: Solvent,
    /// Observed nucleus (`"1H"` or `"13C"`).
    pub nucleus: String,
    /// Matched literature/observed peak pairs (sorted downfield to upfield).
    pub matched_peaks: Vec<MatchedImpurityPeak>,
    /// Number of distinct reference signals matched for this compound.
    pub matched_signal_count: usize,
    /// Total number of observable reference signals for this compound in this solvent/nucleus.
    pub expected_signal_count: usize,
    /// Fraction of expected signals matched (`matched_signal_count / expected_signal_count`).
    pub coverage: f64,
    /// Mean absolute chemical-shift error across matched signals (ppm).
    pub mean_abs_delta_ppm: f64,
    /// Confirmation confidence score in `[0.0, 1.0]`.
    ///
    /// Multi-signal fingerprints where all characteristic peaks co-occur (e.g. `EtOAc`
    /// `4.12 q` + `2.05 s` + `1.26 t` in `CDCl3`) score strictly higher than intrinsic
    /// single-signal impurities (`DCM`, `Silicone grease`), which in turn score strictly
    /// higher than unconfirmed single-peak coincidences on multi-signal compounds.
    pub confidence: f64,
    /// `true` when at least two distinct signals of a multi-signal compound co-occur with
    /// `coverage >= 0.5`.
    pub multi_signal_confirmed: bool,
}

/// Compact static row encoding one impurity resonance across the 10 solvents in
/// [`FULMER_IMPURITY_SOLVENTS`] order:
/// `[CDCl3, DMSO-d6, CD3OD, D2O, Acetone-d6, CD3CN, C6D6, CD2Cl2, THF-d8, Toluene-d8]`.
struct RawFulmerRow {
    compound: &'static str,
    short_name: &'static str,
    signal_label: &'static str,
    nucleus: &'static str,
    multiplicity: &'static str,
    j_hz: Option<f64>,
    shifts: [Option<f64>; 10],
}

/// Complete Fulmer et al. (*Organometallics* 2010, 29, 2176–2179) trace-impurity table for
/// 22 ubiquitous lab impurities across 10 deuterated solvents (`1H` and `13C`).
const RAW_FULMER_TABLE: &[RawFulmerRow] = &[
    // =========================================================================
    // 1H NMR TRACE IMPURITIES (Fulmer 2010 Table 1)
    // Order: [CDCl3, DMSO-d6, CD3OD, D2O, Acetone-d6, CD3CN, C6D6, CD2Cl2, THF-d8, Toluene-d8]
    // =========================================================================

    // 1. Water (H2O)
    RawFulmerRow {
        compound: "Water",
        short_name: "H2O",
        signal_label: "OH (s)",
        nucleus: "1H",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(1.56), Some(3.33), Some(4.87), Some(4.79), Some(2.84),
            Some(2.13), Some(0.40), Some(1.52), Some(2.46), Some(0.43),
        ],
    },
    // 2. Ethyl acetate (EtOAc)
    RawFulmerRow {
        compound: "Ethyl acetate",
        short_name: "EtOAc",
        signal_label: "CH2 (q)",
        nucleus: "1H",
        multiplicity: "q",
        j_hz: Some(7.1),
        shifts: [
            Some(4.12), Some(4.03), Some(4.09), Some(4.14), Some(4.05),
            Some(4.06), Some(3.89), Some(4.08), Some(4.04), Some(3.87),
        ],
    },
    RawFulmerRow {
        compound: "Ethyl acetate",
        short_name: "EtOAc",
        signal_label: "CH3CO (s)",
        nucleus: "1H",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(2.05), Some(1.99), Some(2.01), Some(2.07), Some(1.97),
            Some(1.97), Some(1.65), Some(2.00), Some(1.94), Some(1.69),
        ],
    },
    RawFulmerRow {
        compound: "Ethyl acetate",
        short_name: "EtOAc",
        signal_label: "CH3 (t)",
        nucleus: "1H",
        multiplicity: "t",
        j_hz: Some(7.1),
        shifts: [
            Some(1.26), Some(1.17), Some(1.24), Some(1.24), Some(1.20),
            Some(1.20), Some(0.92), Some(1.23), Some(1.19), Some(0.94),
        ],
    },
    // 3. Dichloromethane (DCM)
    RawFulmerRow {
        compound: "Dichloromethane",
        short_name: "DCM",
        signal_label: "CH2 (s)",
        nucleus: "1H",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(5.30), Some(5.76), Some(5.49), None, Some(5.63),
            Some(5.44), Some(4.27), Some(5.33), Some(5.51), Some(4.32),
        ],
    },
    // 4. Diethyl ether (Et2O)
    RawFulmerRow {
        compound: "Diethyl ether",
        short_name: "Et2O",
        signal_label: "CH2 (q)",
        nucleus: "1H",
        multiplicity: "q",
        j_hz: Some(7.0),
        shifts: [
            Some(3.48), Some(3.38), Some(3.49), Some(3.56), Some(3.41),
            Some(3.42), Some(3.26), Some(3.43), Some(3.38), Some(3.25),
        ],
    },
    RawFulmerRow {
        compound: "Diethyl ether",
        short_name: "Et2O",
        signal_label: "CH3 (t)",
        nucleus: "1H",
        multiplicity: "t",
        j_hz: Some(7.0),
        shifts: [
            Some(1.21), Some(1.09), Some(1.18), Some(1.17), Some(1.11),
            Some(1.12), Some(1.11), Some(1.15), Some(1.12), Some(1.10),
        ],
    },
    // 5. Tetrahydrofuran (THF)
    RawFulmerRow {
        compound: "Tetrahydrofuran",
        short_name: "THF",
        signal_label: "OCH2 (m)",
        nucleus: "1H",
        multiplicity: "m",
        j_hz: None,
        shifts: [
            Some(3.76), Some(3.60), Some(3.71), Some(3.74), Some(3.63),
            Some(3.64), Some(3.57), Some(3.69), Some(3.62), Some(3.54),
        ],
    },
    RawFulmerRow {
        compound: "Tetrahydrofuran",
        short_name: "THF",
        signal_label: "CH2 (m)",
        nucleus: "1H",
        multiplicity: "m",
        j_hz: None,
        shifts: [
            Some(1.85), Some(1.76), Some(1.87), Some(1.88), Some(1.79),
            Some(1.80), Some(1.40), Some(1.82), Some(1.79), Some(1.43),
        ],
    },
    // 6. Hexanes (n-hexane)
    RawFulmerRow {
        compound: "Hexanes",
        short_name: "n-hexane",
        signal_label: "CH2 (m)",
        nucleus: "1H",
        multiplicity: "m",
        j_hz: None,
        shifts: [
            Some(1.26), Some(1.25), Some(1.29), None, Some(1.29),
            Some(1.28), Some(1.24), Some(1.27), Some(1.29), Some(1.22),
        ],
    },
    RawFulmerRow {
        compound: "Hexanes",
        short_name: "n-hexane",
        signal_label: "CH3 (t)",
        nucleus: "1H",
        multiplicity: "t",
        j_hz: Some(6.9),
        shifts: [
            Some(0.88), Some(0.86), Some(0.90), None, Some(0.88),
            Some(0.89), Some(0.89), Some(0.89), Some(0.89), Some(0.88),
        ],
    },
    // 7. Toluene
    RawFulmerRow {
        compound: "Toluene",
        short_name: "Toluene",
        signal_label: "ArH(3,5) (m)",
        nucleus: "1H",
        multiplicity: "m",
        j_hz: None,
        shifts: [
            Some(7.25), Some(7.25), Some(7.22), None, Some(7.22),
            Some(7.25), Some(7.13), Some(7.26), Some(7.18), Some(7.09),
        ],
    },
    RawFulmerRow {
        compound: "Toluene",
        short_name: "Toluene",
        signal_label: "ArH(2,4,6) (m)",
        nucleus: "1H",
        multiplicity: "m",
        j_hz: None,
        shifts: [
            Some(7.17), Some(7.18), Some(7.16), None, Some(7.15),
            Some(7.18), Some(7.02), Some(7.17), Some(7.10), Some(7.00),
        ],
    },
    RawFulmerRow {
        compound: "Toluene",
        short_name: "Toluene",
        signal_label: "CH3 (s)",
        nucleus: "1H",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(2.36), Some(2.30), Some(2.32), None, Some(2.32),
            Some(2.33), Some(2.11), Some(2.34), Some(2.31), Some(2.11),
        ],
    },
    // 8. Acetone
    RawFulmerRow {
        compound: "Acetone",
        short_name: "Acetone",
        signal_label: "CH3 (s)",
        nucleus: "1H",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(2.17), Some(2.09), Some(2.15), Some(2.22), Some(2.09),
            Some(2.08), Some(1.55), Some(2.12), Some(2.05), Some(1.57),
        ],
    },
    // 9. Acetonitrile (MeCN)
    RawFulmerRow {
        compound: "Acetonitrile",
        short_name: "MeCN",
        signal_label: "CH3 (s)",
        nucleus: "1H",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(2.10), Some(2.07), Some(2.03), Some(2.06), Some(2.05),
            Some(1.96), Some(0.58), Some(1.97), Some(1.95), Some(0.69),
        ],
    },
    // 10. N,N-Dimethylformamide (DMF)
    RawFulmerRow {
        compound: "N,N-Dimethylformamide",
        short_name: "DMF",
        signal_label: "CH (s)",
        nucleus: "1H",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(8.02), Some(7.95), Some(7.97), Some(7.92), Some(7.96),
            Some(7.92), Some(7.63), Some(7.96), Some(7.91), Some(7.57),
        ],
    },
    RawFulmerRow {
        compound: "N,N-Dimethylformamide",
        short_name: "DMF",
        signal_label: "CH3 trans (s)",
        nucleus: "1H",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(2.96), Some(2.89), Some(2.99), Some(3.01), Some(2.94),
            Some(2.89), Some(2.36), Some(2.91), Some(2.88), Some(2.37),
        ],
    },
    RawFulmerRow {
        compound: "N,N-Dimethylformamide",
        short_name: "DMF",
        signal_label: "CH3 cis (s)",
        nucleus: "1H",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(2.88), Some(2.73), Some(2.86), Some(2.85), Some(2.78),
            Some(2.77), Some(1.86), Some(2.82), Some(2.76), Some(1.96),
        ],
    },
    // 11. Dimethyl sulfoxide (DMSO)
    RawFulmerRow {
        compound: "Dimethyl sulfoxide",
        short_name: "DMSO",
        signal_label: "CH3 (s)",
        nucleus: "1H",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(2.62), Some(2.54), Some(2.65), Some(2.71), Some(2.52),
            Some(2.50), Some(1.68), Some(2.55), Some(2.45), Some(1.64),
        ],
    },
    // 12. Methanol (MeOH)
    RawFulmerRow {
        compound: "Methanol",
        short_name: "MeOH",
        signal_label: "CH3 (s)",
        nucleus: "1H",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(3.49), Some(3.16), Some(3.34), Some(3.34), Some(3.31),
            Some(3.28), Some(3.07), Some(3.42), Some(3.27), Some(3.03),
        ],
    },
    // 13. Ethanol (EtOH)
    RawFulmerRow {
        compound: "Ethanol",
        short_name: "EtOH",
        signal_label: "CH2 (q)",
        nucleus: "1H",
        multiplicity: "q",
        j_hz: Some(7.0),
        shifts: [
            Some(3.72), Some(3.44), Some(3.60), Some(3.65), Some(3.57),
            Some(3.54), Some(3.34), Some(3.66), Some(3.51), Some(3.36),
        ],
    },
    RawFulmerRow {
        compound: "Ethanol",
        short_name: "EtOH",
        signal_label: "CH3 (t)",
        nucleus: "1H",
        multiplicity: "t",
        j_hz: Some(7.0),
        shifts: [
            Some(1.25), Some(1.06), Some(1.18), Some(1.17), Some(1.12),
            Some(1.12), Some(0.96), Some(1.19), Some(1.10), Some(0.97),
        ],
    },
    // 14. Isopropanol (iPrOH)
    RawFulmerRow {
        compound: "Isopropanol",
        short_name: "iPrOH",
        signal_label: "CH (sept)",
        nucleus: "1H",
        multiplicity: "sept",
        j_hz: Some(6.1),
        shifts: [
            Some(4.04), Some(3.78), Some(3.92), Some(4.02), Some(3.90),
            Some(3.87), Some(3.67), Some(3.97), Some(3.82), Some(3.65),
        ],
    },
    RawFulmerRow {
        compound: "Isopropanol",
        short_name: "iPrOH",
        signal_label: "CH3 (d)",
        nucleus: "1H",
        multiplicity: "d",
        j_hz: Some(6.1),
        shifts: [
            Some(1.22), Some(1.04), Some(1.15), Some(1.17), Some(1.10),
            Some(1.09), Some(0.95), Some(1.17), Some(1.08), Some(0.95),
        ],
    },
    // 15. Chloroform (CHCl3)
    RawFulmerRow {
        compound: "Chloroform",
        short_name: "CHCl3",
        signal_label: "CH (s)",
        nucleus: "1H",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(7.26), Some(8.32), Some(7.90), None, Some(8.02),
            Some(7.58), Some(6.15), Some(7.32), Some(7.89), Some(6.10),
        ],
    },
    // 16. Acetic acid (AcOH)
    RawFulmerRow {
        compound: "Acetic acid",
        short_name: "AcOH",
        signal_label: "CH3 (s)",
        nucleus: "1H",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(2.10), Some(1.91), Some(1.99), Some(2.08), Some(1.96),
            Some(1.96), Some(1.55), Some(2.06), Some(1.89), Some(1.57),
        ],
    },
    // 17. Triethylamine (Et3N)
    RawFulmerRow {
        compound: "Triethylamine",
        short_name: "Et3N",
        signal_label: "CH2 (q)",
        nucleus: "1H",
        multiplicity: "q",
        j_hz: Some(7.3),
        shifts: [
            Some(2.53), Some(2.43), Some(2.58), Some(2.57), Some(2.45),
            Some(2.45), Some(2.40), Some(2.48), Some(2.46), Some(2.39),
        ],
    },
    RawFulmerRow {
        compound: "Triethylamine",
        short_name: "Et3N",
        signal_label: "CH3 (t)",
        nucleus: "1H",
        multiplicity: "t",
        j_hz: Some(7.3),
        shifts: [
            Some(1.03), Some(0.93), Some(1.05), Some(0.99), Some(0.96),
            Some(0.96), Some(0.96), Some(0.99), Some(0.97), Some(0.95),
        ],
    },
    // 18. H grease (hydrocarbon grease)
    RawFulmerRow {
        compound: "H grease",
        short_name: "H grease",
        signal_label: "CH2 (br s)",
        nucleus: "1H",
        multiplicity: "br s",
        j_hz: None,
        shifts: [
            Some(1.26), Some(1.24), Some(1.29), None, Some(1.29),
            Some(1.27), Some(1.36), Some(1.27), Some(1.29), Some(1.33),
        ],
    },
    RawFulmerRow {
        compound: "H grease",
        short_name: "H grease",
        signal_label: "CH3 (m)",
        nucleus: "1H",
        multiplicity: "m",
        j_hz: None,
        shifts: [
            Some(0.86), Some(0.85), Some(0.88), None, Some(0.87),
            Some(0.86), Some(0.92), Some(0.87), Some(0.89), Some(0.92),
        ],
    },
    // 19. Silicone grease (polydimethylsiloxane)
    RawFulmerRow {
        compound: "Silicone grease",
        short_name: "Silicone grease",
        signal_label: "CH3 (s)",
        nucleus: "1H",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(0.07), Some(-0.06), Some(0.10), None, Some(0.13),
            Some(0.08), Some(0.29), Some(0.09), Some(0.11), Some(0.26),
        ],
    },
    // 20. BHT (2,6-di-tert-butyl-4-methylphenol)
    RawFulmerRow {
        compound: "BHT",
        short_name: "BHT",
        signal_label: "ArH (s)",
        nucleus: "1H",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(6.98), Some(6.87), Some(6.92), None, Some(6.96),
            Some(6.97), Some(7.05), Some(6.97), Some(6.92), Some(6.99),
        ],
    },
    RawFulmerRow {
        compound: "BHT",
        short_name: "BHT",
        signal_label: "OH (s)",
        nucleus: "1H",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(5.01), Some(6.65), None, None, Some(5.81),
            Some(5.20), Some(4.79), Some(5.00), Some(5.81), Some(4.72),
        ],
    },
    RawFulmerRow {
        compound: "BHT",
        short_name: "BHT",
        signal_label: "ArCH3 (s)",
        nucleus: "1H",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(2.27), Some(2.18), Some(2.21), None, Some(2.22),
            Some(2.22), Some(2.24), Some(2.25), Some(2.21), Some(2.23),
        ],
    },
    RawFulmerRow {
        compound: "BHT",
        short_name: "BHT",
        signal_label: "t-Bu (s)",
        nucleus: "1H",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(1.43), Some(1.36), Some(1.40), None, Some(1.41),
            Some(1.39), Some(1.38), Some(1.42), Some(1.40), Some(1.34),
        ],
    },
    // 21. 1,4-Dioxane
    RawFulmerRow {
        compound: "1,4-Dioxane",
        short_name: "1,4-Dioxane",
        signal_label: "CH2 (s)",
        nucleus: "1H",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(3.71), Some(3.57), Some(3.66), Some(3.75), Some(3.59),
            Some(3.60), Some(3.35), Some(3.65), Some(3.56), Some(3.33),
        ],
    },
    // 22. Pyridine
    RawFulmerRow {
        compound: "Pyridine",
        short_name: "Pyridine",
        signal_label: "CH(2,6) (m)",
        nucleus: "1H",
        multiplicity: "m",
        j_hz: None,
        shifts: [
            Some(8.62), Some(8.58), Some(8.53), Some(8.52), Some(8.58),
            Some(8.57), Some(8.53), Some(8.59), Some(8.54), Some(8.47),
        ],
    },
    RawFulmerRow {
        compound: "Pyridine",
        short_name: "Pyridine",
        signal_label: "CH(4) (m)",
        nucleus: "1H",
        multiplicity: "m",
        j_hz: None,
        shifts: [
            Some(7.68), Some(7.79), Some(7.85), Some(7.87), Some(7.76),
            Some(7.73), Some(6.98), Some(7.68), Some(7.65), Some(6.99),
        ],
    },
    RawFulmerRow {
        compound: "Pyridine",
        short_name: "Pyridine",
        signal_label: "CH(3,5) (m)",
        nucleus: "1H",
        multiplicity: "m",
        j_hz: None,
        shifts: [
            Some(7.29), Some(7.39), Some(7.44), Some(7.45), Some(7.35),
            Some(7.33), Some(6.66), Some(7.28), Some(7.25), Some(6.67),
        ],
    },
    // =========================================================================
    // 13C NMR TRACE IMPURITIES (Fulmer 2010 Table 2)
    // Order: [CDCl3, DMSO-d6, CD3OD, D2O, Acetone-d6, CD3CN, C6D6, CD2Cl2, THF-d8, Toluene-d8]
    // =========================================================================

    // Ethyl acetate (EtOAc)
    RawFulmerRow {
        compound: "Ethyl acetate",
        short_name: "EtOAc",
        signal_label: "CO",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(171.36), Some(170.31), Some(172.89), Some(175.26), Some(170.96),
            Some(171.68), Some(170.44), Some(171.24), Some(170.32), Some(170.02),
        ],
    },
    RawFulmerRow {
        compound: "Ethyl acetate",
        short_name: "EtOAc",
        signal_label: "CH2",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(60.49), Some(59.74), Some(61.50), Some(62.32), Some(60.56),
            Some(60.98), Some(60.21), Some(60.63), Some(60.30), Some(60.08),
        ],
    },
    RawFulmerRow {
        compound: "Ethyl acetate",
        short_name: "EtOAc",
        signal_label: "CH3CO",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(21.04), Some(20.68), Some(20.88), Some(21.15), Some(20.83),
            Some(21.16), Some(20.56), Some(21.15), Some(20.45), Some(20.46),
        ],
    },
    RawFulmerRow {
        compound: "Ethyl acetate",
        short_name: "EtOAc",
        signal_label: "CH3",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(14.19), Some(14.40), Some(14.49), Some(13.92), Some(14.50),
            Some(14.54), Some(14.19), Some(14.37), Some(14.37), Some(14.23),
        ],
    },
    // Dichloromethane (DCM)
    RawFulmerRow {
        compound: "Dichloromethane",
        short_name: "DCM",
        signal_label: "CH2",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(53.52), Some(54.84), Some(54.78), None, Some(54.95),
            Some(55.32), Some(53.46), Some(54.24), Some(54.67), Some(53.47),
        ],
    },
    // Diethyl ether (Et2O)
    RawFulmerRow {
        compound: "Diethyl ether",
        short_name: "Et2O",
        signal_label: "CH2",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(65.91), Some(62.05), Some(66.88), Some(66.42), Some(66.12),
            Some(66.32), Some(65.94), Some(66.11), Some(66.14), Some(65.94),
        ],
    },
    RawFulmerRow {
        compound: "Diethyl ether",
        short_name: "Et2O",
        signal_label: "CH3",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(15.20), Some(15.12), Some(15.46), Some(14.77), Some(15.78),
            Some(15.63), Some(15.46), Some(15.44), Some(15.49), Some(15.47),
        ],
    },
    // Tetrahydrofuran (THF)
    RawFulmerRow {
        compound: "Tetrahydrofuran",
        short_name: "THF",
        signal_label: "OCH2",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(67.97), Some(67.03), Some(68.83), Some(68.68), Some(68.07),
            Some(68.33), Some(67.80), Some(68.16), Some(68.03), Some(67.75),
        ],
    },
    RawFulmerRow {
        compound: "Tetrahydrofuran",
        short_name: "THF",
        signal_label: "CH2",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(25.62), Some(25.14), Some(26.48), Some(25.67), Some(26.15),
            Some(26.27), Some(25.72), Some(25.98), Some(26.19), Some(25.79),
        ],
    },
    // Hexanes (n-hexane)
    RawFulmerRow {
        compound: "Hexanes",
        short_name: "n-hexane",
        signal_label: "CH2(3,4)",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(31.64), Some(30.95), Some(32.73), None, Some(32.30),
            Some(32.36), Some(31.96), Some(32.01), Some(32.45), Some(31.99),
        ],
    },
    RawFulmerRow {
        compound: "Hexanes",
        short_name: "n-hexane",
        signal_label: "CH2(2,5)",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(22.70), Some(22.06), Some(23.68), None, Some(23.28),
            Some(23.40), Some(23.04), Some(23.07), Some(23.33), Some(23.12),
        ],
    },
    RawFulmerRow {
        compound: "Hexanes",
        short_name: "n-hexane",
        signal_label: "CH3",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(14.14), Some(13.88), Some(14.45), None, Some(14.34),
            Some(14.43), Some(14.32), Some(14.28), Some(14.22), Some(14.34),
        ],
    },
    // Toluene
    RawFulmerRow {
        compound: "Toluene",
        short_name: "Toluene",
        signal_label: "C(i)",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(137.89), Some(137.35), Some(138.85), None, Some(138.48),
            Some(138.90), Some(137.91), Some(138.36), Some(138.24), Some(137.84),
        ],
    },
    RawFulmerRow {
        compound: "Toluene",
        short_name: "Toluene",
        signal_label: "CH(o)",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(129.07), Some(128.88), Some(129.91), None, Some(129.76),
            Some(129.94), Some(129.33), Some(129.35), Some(129.47), Some(129.33),
        ],
    },
    RawFulmerRow {
        compound: "Toluene",
        short_name: "Toluene",
        signal_label: "CH(m)",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(128.26), Some(128.18), Some(129.20), None, Some(129.03),
            Some(129.23), Some(128.56), Some(128.54), Some(128.71), Some(128.54),
        ],
    },
    RawFulmerRow {
        compound: "Toluene",
        short_name: "Toluene",
        signal_label: "CH(p)",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(125.33), Some(125.29), Some(126.29), None, Some(126.12),
            Some(126.28), Some(125.68), Some(125.62), Some(125.84), Some(125.68),
        ],
    },
    RawFulmerRow {
        compound: "Toluene",
        short_name: "Toluene",
        signal_label: "CH3",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(21.46), Some(20.99), Some(21.50), None, Some(21.46),
            Some(21.50), Some(21.10), Some(21.53), Some(21.29), Some(21.37),
        ],
    },
    // Acetone
    RawFulmerRow {
        compound: "Acetone",
        short_name: "Acetone",
        signal_label: "CO",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(207.07), Some(206.31), Some(209.67), Some(215.94), Some(205.87),
            Some(207.43), Some(204.43), Some(206.78), Some(204.19), Some(204.00),
        ],
    },
    RawFulmerRow {
        compound: "Acetone",
        short_name: "Acetone",
        signal_label: "CH3",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(30.92), Some(30.56), Some(30.67), Some(30.89), Some(30.60),
            Some(30.91), Some(30.14), Some(31.00), Some(30.17), Some(30.03),
        ],
    },
    // Acetonitrile (MeCN)
    RawFulmerRow {
        compound: "Acetonitrile",
        short_name: "MeCN",
        signal_label: "CN",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(116.43), Some(117.91), Some(118.06), Some(119.68), Some(117.60),
            Some(118.26), Some(116.02), Some(116.92), Some(116.79), Some(115.76),
        ],
    },
    RawFulmerRow {
        compound: "Acetonitrile",
        short_name: "MeCN",
        signal_label: "CH3",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(1.89), Some(1.03), Some(0.85), Some(1.47), Some(1.12),
            Some(1.79), Some(0.20), Some(2.03), Some(0.45), Some(0.03),
        ],
    },
    // N,N-Dimethylformamide (DMF)
    RawFulmerRow {
        compound: "N,N-Dimethylformamide",
        short_name: "DMF",
        signal_label: "CH",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(162.62), Some(162.29), Some(164.73), Some(165.53), Some(162.79),
            Some(163.31), Some(162.13), Some(162.57), Some(161.96), Some(161.93),
        ],
    },
    RawFulmerRow {
        compound: "N,N-Dimethylformamide",
        short_name: "DMF",
        signal_label: "CH3 trans",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(36.50), Some(35.73), Some(36.89), Some(37.54), Some(36.15),
            Some(36.57), Some(35.25), Some(36.56), Some(35.65), Some(35.22),
        ],
    },
    RawFulmerRow {
        compound: "N,N-Dimethylformamide",
        short_name: "DMF",
        signal_label: "CH3 cis",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(31.45), Some(30.73), Some(31.61), Some(32.03), Some(31.03),
            Some(31.32), Some(30.72), Some(31.39), Some(30.70), Some(30.64),
        ],
    },
    // Dimethyl sulfoxide (DMSO)
    RawFulmerRow {
        compound: "Dimethyl sulfoxide",
        short_name: "DMSO",
        signal_label: "CH3",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(40.76), Some(40.45), Some(40.45), Some(39.39), Some(41.23),
            Some(41.31), Some(40.03), Some(41.05), Some(41.15), Some(40.10),
        ],
    },
    // Methanol (MeOH)
    RawFulmerRow {
        compound: "Methanol",
        short_name: "MeOH",
        signal_label: "CH3",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(50.41), Some(48.59), Some(49.86), Some(49.50), Some(49.77),
            Some(49.90), Some(49.97), Some(50.45), Some(49.64), Some(49.90),
        ],
    },
    // Ethanol (EtOH)
    RawFulmerRow {
        compound: "Ethanol",
        short_name: "EtOH",
        signal_label: "CH2",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(58.28), Some(56.07), Some(58.26), Some(58.05), Some(57.72),
            Some(57.96), Some(57.86), Some(58.57), Some(57.60), Some(57.81),
        ],
    },
    RawFulmerRow {
        compound: "Ethanol",
        short_name: "EtOH",
        signal_label: "CH3",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(18.41), Some(18.51), Some(18.40), Some(17.47), Some(18.89),
            Some(18.80), Some(18.72), Some(18.69), Some(18.90), Some(18.72),
        ],
    },
    // Isopropanol (iPrOH)
    RawFulmerRow {
        compound: "Isopropanol",
        short_name: "iPrOH",
        signal_label: "CH",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(64.50), Some(62.00), Some(64.71), Some(64.88), Some(63.85),
            Some(64.30), Some(64.23), Some(64.67), Some(63.62), Some(64.06),
        ],
    },
    RawFulmerRow {
        compound: "Isopropanol",
        short_name: "iPrOH",
        signal_label: "CH3",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(25.14), Some(25.43), Some(25.27), Some(24.38), Some(25.67),
            Some(25.55), Some(25.18), Some(25.43), Some(25.70), Some(25.24),
        ],
    },
    // Chloroform (CHCl3)
    RawFulmerRow {
        compound: "Chloroform",
        short_name: "CHCl3",
        signal_label: "CH",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(77.36), Some(79.16), Some(79.44), None, Some(79.19),
            Some(79.17), Some(77.79), Some(77.99), Some(78.93), Some(77.89),
        ],
    },
    // Acetic acid (AcOH)
    RawFulmerRow {
        compound: "Acetic acid",
        short_name: "AcOH",
        signal_label: "CO",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(175.99), Some(171.93), Some(175.11), Some(177.21), Some(172.31),
            Some(173.21), Some(175.82), Some(175.85), Some(171.69), Some(175.30),
        ],
    },
    RawFulmerRow {
        compound: "Acetic acid",
        short_name: "AcOH",
        signal_label: "CH3",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(20.81), Some(20.95), Some(20.56), Some(21.03), Some(20.51),
            Some(20.73), Some(20.37), Some(20.91), Some(20.13), Some(20.27),
        ],
    },
    // Triethylamine (Et3N)
    RawFulmerRow {
        compound: "Triethylamine",
        short_name: "Et3N",
        signal_label: "CH2",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(46.25), Some(45.74), Some(46.96), Some(47.19), Some(47.07),
            Some(47.10), Some(46.77), Some(46.75), Some(47.08), Some(46.82),
        ],
    },
    RawFulmerRow {
        compound: "Triethylamine",
        short_name: "Et3N",
        signal_label: "CH3",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(11.61), Some(11.74), Some(11.09), Some(10.83), Some(12.49),
            Some(12.38), Some(12.35), Some(12.12), Some(12.48), Some(12.38),
        ],
    },
    // H grease (hydrocarbon grease)
    RawFulmerRow {
        compound: "H grease",
        short_name: "H grease",
        signal_label: "CH2",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(29.76), Some(29.20), Some(30.73), None, Some(30.40),
            Some(30.46), Some(30.21), Some(30.14), Some(30.45), Some(30.15),
        ],
    },
    // Silicone grease (polydimethylsiloxane)
    RawFulmerRow {
        compound: "Silicone grease",
        short_name: "Silicone grease",
        signal_label: "CH3",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(1.19), Some(1.10), Some(2.10), None, Some(1.40),
            Some(1.50), Some(1.38), Some(1.22), Some(1.22), Some(1.37),
        ],
    },
    // BHT
    RawFulmerRow {
        compound: "BHT",
        short_name: "BHT",
        signal_label: "C(1)",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(151.55), Some(151.47), Some(152.85), None, Some(152.51),
            Some(152.42), Some(152.05), Some(152.07), Some(152.21), Some(152.00),
        ],
    },
    RawFulmerRow {
        compound: "BHT",
        short_name: "BHT",
        signal_label: "C(2,6)",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(135.87), Some(139.12), Some(139.09), None, Some(138.19),
            Some(138.13), Some(136.08), Some(136.35), Some(138.17), Some(136.04),
        ],
    },
    RawFulmerRow {
        compound: "BHT",
        short_name: "BHT",
        signal_label: "C(4)",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(128.27), Some(127.64), Some(129.49), None, Some(129.05),
            Some(129.61), Some(128.52), Some(128.76), Some(128.57), Some(128.47),
        ],
    },
    RawFulmerRow {
        compound: "BHT",
        short_name: "BHT",
        signal_label: "CH(3,5)",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(125.55), Some(124.85), Some(126.11), None, Some(126.03),
            Some(126.38), Some(125.83), Some(125.80), Some(125.67), Some(125.80),
        ],
    },
    RawFulmerRow {
        compound: "BHT",
        short_name: "BHT",
        signal_label: "C(CH3)3",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(34.25), Some(34.49), Some(35.36), None, Some(35.05),
            Some(35.04), Some(34.35), Some(34.57), Some(35.00), Some(34.36),
        ],
    },
    RawFulmerRow {
        compound: "BHT",
        short_name: "BHT",
        signal_label: "C(CH3)3 (CH3)",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(30.33), Some(30.34), Some(30.85), None, Some(30.73),
            Some(30.54), Some(30.42), Some(30.48), Some(30.69), Some(30.40),
        ],
    },
    RawFulmerRow {
        compound: "BHT",
        short_name: "BHT",
        signal_label: "ArCH3",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(21.20), Some(20.97), Some(21.13), None, Some(21.20),
            Some(21.23), Some(21.34), Some(21.27), Some(21.19), Some(21.33),
        ],
    },
    // 1,4-Dioxane
    RawFulmerRow {
        compound: "1,4-Dioxane",
        short_name: "1,4-Dioxane",
        signal_label: "CH2",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(67.14), Some(66.36), Some(68.11), Some(67.19), Some(67.60),
            Some(67.72), Some(67.16), Some(67.47), Some(67.65), Some(67.17),
        ],
    },
    // Pyridine
    RawFulmerRow {
        compound: "Pyridine",
        short_name: "Pyridine",
        signal_label: "CH(2,6)",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(149.90), Some(149.58), Some(150.07), Some(149.18), Some(150.67),
            Some(150.76), Some(150.27), Some(150.27), Some(150.45), Some(150.25),
        ],
    },
    RawFulmerRow {
        compound: "Pyridine",
        short_name: "Pyridine",
        signal_label: "CH(4)",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(135.96), Some(136.05), Some(138.35), Some(138.27), Some(136.56),
            Some(136.89), Some(135.28), Some(136.28), Some(136.11), Some(135.19),
        ],
    },
    RawFulmerRow {
        compound: "Pyridine",
        short_name: "Pyridine",
        signal_label: "CH(3,5)",
        nucleus: "13C",
        multiplicity: "s",
        j_hz: None,
        shifts: [
            Some(123.75), Some(123.84), Some(125.53), Some(125.12), Some(124.57),
            Some(124.76), Some(123.58), Some(124.06), Some(124.03), Some(123.48),
        ],
    },
];

fn solvent_column_index(solvent: Solvent) -> Option<usize> {
    FULMER_IMPURITY_SOLVENTS.iter().position(|&s| s == solvent)
}

fn canonical_impurity_nucleus(nucleus: &str) -> Option<&'static str> {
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
    let base = trimmed.split('{').next().unwrap_or(trimmed).trim();
    match base.to_ascii_uppercase().as_str() {
        "1H" | "H1" | "H" => Some("1H"),
        "13C" | "C13" | "C" => Some("13C"),
        _ => None,
    }
}

/// Return the 10 deuterated solvents supported by the Fulmer (2010) trace-impurity library.
#[must_use]
pub fn supported_impurity_solvents() -> &'static [Solvent] {
    &FULMER_IMPURITY_SOLVENTS
}

/// Return the 22 `(compound, short_name)` trace impurities tabulated in the Fulmer (2010) library.
#[must_use]
pub fn supported_impurity_compounds() -> &'static [(&'static str, &'static str)] {
    FULMER_IMPURITY_COMPOUNDS
}

/// Return all Fulmer (2010) [`ImpurityPeakRef`] entries for a given [`Solvent`] and nucleus
/// (`"1H"` or `"13C"`).
#[must_use]
pub fn fulmer_impurity_table(solvent: Solvent, nucleus: &str) -> Vec<ImpurityPeakRef> {
    let Some(col) = solvent_column_index(solvent) else {
        return Vec::new();
    };
    let Some(canon_nuc) = canonical_impurity_nucleus(nucleus) else {
        return Vec::new();
    };

    RAW_FULMER_TABLE
        .iter()
        .filter(|row| row.nucleus == canon_nuc)
        .filter_map(|row| {
            let shift_ppm = row.shifts[col]?;
            Some(ImpurityPeakRef {
                compound: row.compound.to_string(),
                short_name: row.short_name.to_string(),
                signal_label: row.signal_label.to_string(),
                nucleus: canon_nuc.to_string(),
                shift_ppm,
                multiplicity: row.multiplicity.to_string(),
                j_hz: row.j_hz,
            })
        })
        .collect()
}

/// Convenience lookup accepting a raw solvent string (e.g. `"CDCl3"`, `"DMSO-d6"`, `"MeOD-d4"`).
#[must_use]
pub fn fulmer_impurities_for_solvent_name(solvent: &str, nucleus: &str) -> Vec<ImpurityPeakRef> {
    let Some(sv) = parse_solvent(solvent) else {
        return Vec::new();
    };
    fulmer_impurity_table(sv, nucleus)
}

/// Match observed 1D NMR peaks against the Fulmer (2010) trace-impurity table for `solvent`
/// and `nucleus` (`"1H"` or `"13C"`) within `tolerance_ppm`.
///
/// Uses 1-to-1 closest-peak assignment per compound so a single observed line cannot satisfy
/// multiple distinct reference signals of the same compound, and computes a multi-signal
/// confirmation score that rewards co-occurring diagnostic peaks (e.g. all 3 `EtOAc` signals
/// `4.12 q`, `2.05 s`, `1.26 t` in `CDCl3`) over single-peak coincidences.
///
/// Results are sorted by descending `confidence`, descending `matched_signal_count`,
/// ascending `mean_abs_delta_ppm`, and compound name.
#[must_use]
pub fn detect_trace_impurities(
    peaks: &[Peak1D],
    solvent: &str,
    nucleus: &str,
    tolerance_ppm: f64,
) -> Vec<ImpurityMatch> {
    if peaks.is_empty() || !(tolerance_ppm.is_finite() && tolerance_ppm > 0.0) {
        return Vec::new();
    }
    let Some(sv) = parse_solvent(solvent) else {
        return Vec::new();
    };
    let Some(canon_nuc) = canonical_impurity_nucleus(nucleus) else {
        return Vec::new();
    };

    let refs = fulmer_impurity_table(sv, canon_nuc);
    if refs.is_empty() {
        return Vec::new();
    }

    // Group reference signals by compound (deterministic BTreeMap ordering).
    let mut by_compound: BTreeMap<String, Vec<ImpurityPeakRef>> = BTreeMap::new();
    for r in refs {
        by_compound.entry(r.compound.clone()).or_default().push(r);
    }

    let valid_peaks: Vec<(usize, &Peak1D)> = peaks
        .iter()
        .enumerate()
        .filter(|(_, p)| p.ppm.is_finite() && p.intensity.is_finite())
        .collect();
    if valid_peaks.is_empty() {
        return Vec::new();
    }

    let mut matches: Vec<ImpurityMatch> = Vec::new();

    for (compound, sigs) in by_compound {
        let expected_signal_count = sigs.len();
        if expected_signal_count == 0 {
            continue;
        }
        let short_name = sigs[0].short_name.clone();

        // Collect all candidate `(ref_idx, obs_slice_idx, abs_delta, intensity)` pairs within tolerance
        // and assign greedily by smallest `|delta_ppm|` (breaking ties by larger `|intensity|`)
        // so each reference signal and each observed peak is used at most once per compound.
        let mut candidates: Vec<(usize, usize, f64, f64)> = Vec::new();
        for (ri, r) in sigs.iter().enumerate() {
            for &(pi, pk) in &valid_peaks {
                let abs_d = (pk.ppm - r.shift_ppm).abs();
                if abs_d <= tolerance_ppm {
                    candidates.push((ri, pi, abs_d, pk.intensity.abs()));
                }
            }
        }
        if candidates.is_empty() {
            continue;
        }
        candidates.sort_by(|a, b| {
            a.2.total_cmp(&b.2)
                .then_with(|| b.3.total_cmp(&a.3))
                .then_with(|| a.0.cmp(&b.0))
                .then_with(|| a.1.cmp(&b.1))
        });

        let mut used_ref = vec![false; expected_signal_count];
        let mut used_peak = vec![false; peaks.len()];
        let mut matched_peaks: Vec<MatchedImpurityPeak> = Vec::new();

        for (ri, pi, _abs_d, _mag) in candidates {
            if used_ref[ri] || used_peak[pi] {
                continue;
            }
            used_ref[ri] = true;
            used_peak[pi] = true;
            let r = &sigs[ri];
            let pk = &peaks[pi];
            matched_peaks.push(MatchedImpurityPeak {
                reference: r.clone(),
                observed_peak_index: pi,
                observed_ppm: pk.ppm,
                observed_intensity: pk.intensity,
                delta_ppm: pk.ppm - r.shift_ppm,
            });
        }

        if matched_peaks.is_empty() {
            continue;
        }

        // Sort matched peaks downfield -> upfield (standard NMR order).
        matched_peaks.sort_by(|a, b| b.reference.shift_ppm.total_cmp(&a.reference.shift_ppm));

        let matched_signal_count = matched_peaks.len();
        let coverage = matched_signal_count as f64 / expected_signal_count as f64;
        let mean_abs_delta_ppm = matched_peaks
            .iter()
            .map(|m| m.delta_ppm.abs())
            .sum::<f64>()
            / matched_signal_count as f64;

        let proximity = (1.0 - 0.30 * (mean_abs_delta_ppm / tolerance_ppm).clamp(0.0, 1.0))
            .clamp(0.60, 1.0);
        let multi_signal_confirmed = matched_signal_count >= 2 && coverage >= 0.5;
        let base = if multi_signal_confirmed {
            // Multi-signal fingerprint confirmation (>= 2 signals and >= 50% coverage):
            // 2/2 -> 0.90, 3/3 -> 0.96, 4/4 -> 0.984; partial confirmed scaled by coverage^0.75.
            #[allow(clippy::cast_possible_truncation, clippy::cast_possible_wrap)]
            let extra = (matched_signal_count - 2).min(6) as i32;
            let full_multi = 1.0 - 0.10 * 0.4_f64.powi(extra);
            full_multi * coverage.powf(0.75)
        } else if matched_signal_count >= 2 {
            // Unconfirmed partial multi-signal hit (coverage < 0.5): cap strictly below
            // DEFAULT_EXCLUSION_MIN_CONFIDENCE (0.45) so unrelated analyte signals are not masked.
            (0.90 * coverage.powf(0.75)).min(0.40)
        } else if expected_signal_count == 1 {
            // Intrinsic single-resonance impurity (DCM, silicone grease, H2O, acetone, etc.).
            0.68
        } else {
            // Single-peak coincidence on a multi-signal compound.
            (0.45 * coverage).clamp(0.15, 0.35)
        };
        let confidence = (base * proximity).clamp(0.0, 1.0);

        matches.push(ImpurityMatch {
            compound,
            short_name,
            solvent: sv,
            nucleus: canon_nuc.to_string(),
            matched_peaks,
            matched_signal_count,
            expected_signal_count,
            coverage,
            mean_abs_delta_ppm,
            confidence,
            multi_signal_confirmed,
        });
    }

    matches.sort_by(|a, b| {
        b.confidence
            .total_cmp(&a.confidence)
            .then_with(|| b.matched_signal_count.cmp(&a.matched_signal_count))
            .then_with(|| a.mean_abs_delta_ppm.total_cmp(&b.mean_abs_delta_ppm))
            .then_with(|| a.compound.cmp(&b.compound))
    });

    matches
}

fn default_signal_half_width_ppm(nucleus: &str, multiplicity: &str) -> f64 {
    if nucleus.eq_ignore_ascii_case("13C") {
        0.50
    } else {
        match multiplicity {
            "m" | "sept" | "br s" => 0.08,
            _ => 0.06,
        }
    }
}

/// Build sorted, merged inclusive `(low_ppm, high_ppm)` exclusion windows around matched
/// trace-impurity peaks.
///
/// Uses [`DEFAULT_EXCLUSION_MIN_CONFIDENCE`] (`0.45`) so confirmed multi-signal impurities and
/// intrinsic single-resonance impurities (e.g. `DCM`, `Silicone grease`, `H2O`) are excluded
/// while unconfirmed 1-of-N coincidences do not mask unrelated analyte resonances.
#[must_use]
pub fn impurity_exclusion_windows(matches: &[ImpurityMatch]) -> Vec<(f64, f64)> {
    impurity_exclusion_windows_with_options(matches, DEFAULT_EXCLUSION_MIN_CONFIDENCE, None)
}

/// Variant of [`impurity_exclusion_windows`] allowing a custom minimum confidence cutoff and
/// optional fixed half-width (ppm) override.
#[must_use]
pub fn impurity_exclusion_windows_with_options(
    matches: &[ImpurityMatch],
    min_confidence: f64,
    half_width_ppm_override: Option<f64>,
) -> Vec<(f64, f64)> {
    let min_conf = if min_confidence.is_finite() {
        min_confidence.clamp(0.0, 1.0)
    } else {
        DEFAULT_EXCLUSION_MIN_CONFIDENCE
    };
    let fixed_hw = half_width_ppm_override.filter(|w| w.is_finite() && *w > 0.0);

    let mut raw: Vec<(f64, f64)> = Vec::new();
    for m in matches {
        if !m.confidence.is_finite() || m.confidence < min_conf {
            continue;
        }
        for pk in &m.matched_peaks {
            if !pk.observed_ppm.is_finite() {
                continue;
            }
            let hw = fixed_hw.unwrap_or_else(|| {
                default_signal_half_width_ppm(&m.nucleus, &pk.reference.multiplicity)
            });
            let lo = pk.observed_ppm - hw;
            let hi = pk.observed_ppm + hw;
            if lo.is_finite() && hi.is_finite() {
                raw.push((lo, hi));
            }
        }
    }

    if raw.is_empty() {
        return Vec::new();
    }

    raw.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.total_cmp(&b.1)));
    let mut merged: Vec<(f64, f64)> = Vec::with_capacity(raw.len());
    for (lo, hi) in raw {
        if let Some(last) = merged.last_mut()
            && lo <= last.1
        {
            if hi > last.1 {
                last.1 = hi;
            }
            continue;
        }
        merged.push((lo, hi));
    }
    merged
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mk_peak(index: usize, ppm: f64, sf_mhz: f64, intensity: f64) -> Peak1D {
        Peak1D {
            index,
            ppm,
            hz_unrounded: ppm * sf_mhz,
            intensity,
            snr: 100.0,
        }
    }

    #[test]
    fn table_covers_all_10_solvents_and_22_compounds() {
        assert_eq!(supported_impurity_solvents().len(), 10);
        assert!(supported_impurity_compounds().len() >= 20);
        for &sv in supported_impurity_solvents() {
            let h1 = fulmer_impurity_table(sv, "1H");
            let c13 = fulmer_impurity_table(sv, "13C");
            assert!(!h1.is_empty(), "1H table empty for {sv:?}");
            assert!(!c13.is_empty(), "13C table empty for {sv:?}");
        }
        // CDCl3 should contain all 22 ubiquitous impurities in 1H.
        let cdcl3_h1 = fulmer_impurity_table(Solvent::CdCl3, "1H");
        let unique: std::collections::BTreeSet<&str> =
            cdcl3_h1.iter().map(|r| r.compound.as_str()).collect();
        assert_eq!(unique.len(), 22);
    }

    #[test]
    fn non_finite_tolerance_and_unknown_solvent_return_empty() {
        let pks = vec![mk_peak(10, 5.30, 500.0, 100.0)];
        assert!(detect_trace_impurities(&pks, "CDCl3", "1H", f64::NAN).is_empty());
        assert!(detect_trace_impurities(&pks, "CDCl3", "1H", 0.0).is_empty());
        assert!(detect_trace_impurities(&pks, "UnknownSolvent", "1H", 0.05).is_empty());
        assert!(detect_trace_impurities(&pks, "CDCl3", "19F", 0.05).is_empty());
    }
}

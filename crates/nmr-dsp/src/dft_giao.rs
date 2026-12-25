//! Local DFT-GIAO NMR bridge: input decks, output parsers, Boltzmann averaging, DP4+ scoring, and
//! simulated 1D overlays for ORCA, Gaussian, and xTB/CREST.
//!
//! The module never runs a quantum-chemistry program. It writes input decks, reads finished
//! outputs, and does the statistics in between.
//!
//! # Conventions
//!
//! * **Atom indices are 1-based everywhere** (deck atom maps, parsed shieldings, symmetry groups,
//!   experimental shifts). ORCA prints 0-based nuclei; [`parse_orca_nmr_output`] converts them.
//! * Energies are in Hartree, relative energies in kcal/mol, couplings in Hz, coordinates in
//!   Angstrom.
//! * `15N` shifts are on the liquid-`NH3` scale, matching [`crate::reference::IUPAC_XI_15N`].
//!
//! # Provenance of built-in constants
//!
//! * `1H`/`13C`/`15N`/`11B` linear scaling: CHESHIRE repository tables 1a, 1b, 5, 7, 10a, 11a, and
//!   11b (<http://cheshirenmr.info/ScalingFactors.htm>; Lodewyk, Siebert, Tantillo, *Chem. Rev.*
//!   2012, 112, 1839). CHESHIRE has no entry for some presets, and those use the nearest published
//!   level, marked [`ScalingProvenance::NearestLevelTransfer`].
//! * Absolute shieldings of `19F`/`29Si`/`31P`/`15N` references: *Molecules* 2024, 29, 2617,
//!   Table 1 (<https://doi.org/10.3390/molecules29112617>).
//! * DP4+ distributions and TMS shieldings: Grimblat, Zanardi, Sarotti, *J. Org. Chem.* 2015, 80,
//!   12526, as distributed in the authors' MIT-licensed DP4plus-App 2.2.4 parameter bank. All 48
//!   distributions and 8 TMS references were compared row by row with that bank.
//! * `15N`/`14N` coupling ratio: nuclear g factors from the moments -0.283189 (spin 1/2) and
//!   +0.403761 (spin 1) nuclear magnetons.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::{self, Write as _};
use std::path::{Component, Path, Prefix};

use serde::{Deserialize, Serialize};

use crate::error::NmrDspError;
use crate::heteronuclei::normalize_nucleus;
use crate::reference::IUPAC_XI_15N;

/// Largest program output accepted by the parsers (32 MiB).
pub const MAX_QM_OUTPUT_BYTES: usize = 32 * 1024 * 1024;
/// Largest molecule accepted by the deck writers and parsers.
pub const MAX_QM_ATOMS: usize = 512;
/// Largest conformer ensemble accepted by the deck writers, parsers, and averaging.
pub const MAX_QM_CONFORMERS: usize = 1024;
/// Hartree to kcal/mol.
pub const HARTREE_TO_KCAL_MOL: f64 = 627.509_474_063_1;
/// Molar gas constant (kcal/mol/K), `8.31446261815324 / 4184`.
pub const GAS_CONSTANT_KCAL_MOL_K: f64 = 8.314_462_618_153_24 / 4184.0;
/// Default Boltzmann temperature (K).
pub const DEFAULT_TEMPERATURE_K: f64 = 298.15;
/// Accepted Boltzmann temperature range (K).
pub const TEMPERATURE_RANGE_K: std::ops::RangeInclusive<f64> = 50.0..=1000.0;
/// Accepted number of DP4+ candidates.
pub const DP4_CANDIDATE_RANGE: std::ops::RangeInclusive<usize> = 2..=64;
/// Accepted number of points in a simulated spectrum.
pub const SPECTRUM_POINTS_RANGE: std::ops::RangeInclusive<usize> = 64..=65_536;
/// Accepted local-runner timeout (s).
pub const RUNNER_TIMEOUT_RANGE_S: std::ops::RangeInclusive<u64> = 1..=86_400;

const MAX_LABEL_CHARS: usize = 200;
const MAX_KEYWORD_CHARS: usize = 64;
/// Longest functional, basis, or solvent name. Keeps every Gaussian route item within 72 columns.
const MAX_LEVEL_NAME_CHARS: usize = 32;
const MAX_ABS_COORDINATE: f64 = 1.0e4;
const MIN_INTERATOMIC_DISTANCE: f64 = 0.3;
const MAX_ABS_ENERGY_HARTREE: f64 = 1.0e7;
const MAX_ABS_PPM: f64 = 1.0e6;
const MAX_DP4_OBSERVATIONS: usize = 1024;
/// Fewest assigned nuclei for which a two-parameter linear fit still leaves a residual.
const MIN_LINEAR_FIT_POINTS: usize = 3;
/// Regression slopes that a DP4+ candidate may be scaled by. A line outside this range does not
/// describe systematic error, and dividing by its slope would hide a wrong assignment.
const DP4_SLOPE_RANGE: std::ops::RangeInclusive<f64> = 0.5..=2.0;
/// Total stick lines evaluated against the full grid by the spectrum simulator.
const MAX_TOTAL_LINES: usize = 16_384;
/// Number of class pairs in the largest molecule.
const MAX_CLASS_COUPLINGS: usize = MAX_QM_ATOMS * (MAX_QM_ATOMS - 1) / 2;
/// Couplings closer than this are treated as equal when testing magnetic equivalence (Hz).
const MAGNETIC_EQUIVALENCE_HZ: f64 = 0.1;
/// `J(15N, X) / J(14N, X)`, the ratio of the nuclear g factors.
const N15_OVER_N14_COUPLING: f64 = -1.402_755;

fn invalid(param: &'static str, reason: impl Into<String>) -> NmrDspError {
    NmrDspError::InvalidParameter { param, reason: reason.into() }
}

fn check_finite(param: &'static str, value: f64, limit: f64) -> Result<f64, NmrDspError> {
    if value.is_finite() && value.abs() <= limit {
        Ok(value)
    } else {
        Err(invalid(param, format!("{value} is not a finite value within +/-{limit}")))
    }
}

/// Rejects control characters (including newlines and NUL) and over-long text.
fn check_text(param: &'static str, text: &str) -> Result<(), NmrDspError> {
    if text.chars().any(char::is_control) {
        return Err(invalid(param, "control characters and line breaks are not allowed"));
    }
    if text.chars().count() > MAX_LABEL_CHARS {
        return Err(invalid(param, format!("longer than {MAX_LABEL_CHARS} characters")));
    }
    Ok(())
}

// ---------------------------------------------------------------------------------------------
// Elements and nuclei
// ---------------------------------------------------------------------------------------------

/// Element symbols H through Rn; the index is `Z - 1`.
const ELEMENT_SYMBOLS: [&str; 86] = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl",
    "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As",
    "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In",
    "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb",
    "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl",
    "Pb", "Bi", "Po", "At", "Rn",
];

/// Canonical symbol and atomic number of an element, ignoring case.
fn element(symbol: &str) -> Option<(&'static str, u32)> {
    ELEMENT_SYMBOLS
        .iter()
        .zip(1..)
        .find(|(known, _)| known.eq_ignore_ascii_case(symbol))
        .map(|(known, z)| (*known, z))
}

/// NMR nuclei supported by the DFT-GIAO bridge.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum QmNucleus {
    /// Proton.
    #[serde(rename = "1H")]
    H1,
    /// Carbon-13.
    #[serde(rename = "13C")]
    C13,
    /// Nitrogen-15.
    #[serde(rename = "15N")]
    N15,
    /// Fluorine-19.
    #[serde(rename = "19F")]
    F19,
    /// Phosphorus-31.
    #[serde(rename = "31P")]
    P31,
    /// Boron-11.
    #[serde(rename = "11B")]
    B11,
    /// Silicon-29.
    #[serde(rename = "29Si")]
    Si29,
}

impl QmNucleus {
    /// All supported nuclei.
    pub const ALL: [Self; 7] =
        [Self::H1, Self::C13, Self::N15, Self::F19, Self::P31, Self::B11, Self::Si29];

    /// Isotope label (e.g. `"13C"`).
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::H1 => "1H",
            Self::C13 => "13C",
            Self::N15 => "15N",
            Self::F19 => "19F",
            Self::P31 => "31P",
            Self::B11 => "11B",
            Self::Si29 => "29Si",
        }
    }

    /// Element symbol (e.g. `"C"`).
    #[must_use]
    pub const fn element(self) -> &'static str {
        match self {
            Self::H1 => "H",
            Self::C13 => "C",
            Self::N15 => "N",
            Self::F19 => "F",
            Self::P31 => "P",
            Self::B11 => "B",
            Self::Si29 => "Si",
        }
    }

    /// Parses any spelling accepted by [`normalize_nucleus`] (`"13C"`, `"C13"`, `"carbon"`, ...).
    #[must_use]
    pub fn parse(text: &str) -> Option<Self> {
        let canonical = normalize_nucleus(text);
        Self::ALL.into_iter().find(|nucleus| nucleus.label() == canonical)
    }

    /// The observable nucleus of an element, if supported.
    #[must_use]
    pub fn from_element(symbol: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|nucleus| nucleus.element().eq_ignore_ascii_case(symbol))
    }

    /// Mass number of the observed isotope.
    const fn mass_number(self) -> u32 {
        match self {
            Self::H1 => 1,
            Self::B11 => 11,
            Self::C13 => 13,
            Self::N15 => 15,
            Self::F19 => 19,
            Self::Si29 => 29,
            Self::P31 => 31,
        }
    }

    /// Mass number to request explicitly for couplings when the most abundant isotope is not the
    /// observed spin-1/2 nucleus.
    const fn explicit_isotope(self) -> Option<u32> {
        match self {
            Self::C13 | Self::N15 | Self::Si29 => Some(self.mass_number()),
            Self::H1 | Self::F19 | Self::P31 | Self::B11 => None,
        }
    }

    /// Spin-1/2 nuclei abundant enough (about 100%) to split a neighbor's main line.
    const fn splits_neighbors(self) -> bool {
        matches!(self, Self::H1 | Self::F19 | Self::P31)
    }
}

impl fmt::Display for QmNucleus {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.label())
    }
}

// ---------------------------------------------------------------------------------------------
// Input decks
// ---------------------------------------------------------------------------------------------

/// Quantum-chemistry program family.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum QmEngine {
    /// ORCA 5 or 6.
    #[serde(alias = "orca5", alias = "orca6")]
    Orca,
    /// Gaussian 16.
    #[serde(alias = "gaussian16")]
    Gaussian,
    /// xTB optimization and CREST conformer search (energies and geometries only, no shieldings).
    XtbCrest,
}

/// Implicit solvation model.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SolventModel {
    /// SMD.
    Smd,
    /// Polarizable continuum (`IEFPCM` in Gaussian, `CPCM` in ORCA).
    Pcm,
}

/// Built-in level of theory for the shielding calculation.
///
/// The solvent model follows the level at which the matching linear scaling was fitted: SMD for the
/// chloroform presets, default PCM for `mPW1PW91` in DMSO.
#[allow(non_camel_case_types)]
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum DftFunctionalPreset {
    /// `mPW1PW91/6-311+G(2d,p)`, SMD chloroform.
    #[default]
    #[serde(rename = "mpw1pw91_6311g2dp_chcl3")]
    Mpw1pw91_6311g2dp_Chcl3,
    /// `mPW1PW91/6-311+G(2d,p)`, PCM DMSO.
    #[serde(rename = "mpw1pw91_6311g2dp_dmso")]
    Mpw1pw91_6311g2dp_Dmso,
    /// `mPW1PW91/6-311+G(2d,p)`, gas phase.
    #[serde(rename = "mpw1pw91_6311g2dp_gas")]
    Mpw1pw91_6311g2dp_Gas,
    /// `wB97XD/def2-TZVP`, SMD chloroform.
    #[serde(rename = "wb97xd_def2tzvp_chcl3")]
    Wb97xd_Def2Tzvp_Chcl3,
    /// `wB97XD/def2-TZVP`, SMD DMSO.
    #[serde(rename = "wb97xd_def2tzvp_dmso")]
    Wb97xd_Def2Tzvp_Dmso,
    /// `B3LYP/6-311+G(2d,p)`, SMD chloroform.
    #[serde(rename = "b3lyp_6311g2dp_chcl3")]
    B3lyp_6311g2dp_Chcl3,
    /// `PBE0/pcSseg-2`, SMD chloroform (ORCA only).
    #[serde(rename = "pbe0_pcsseg2_chcl3")]
    Pbe0_Pcsseg2_Chcl3,
    /// User-defined level; requires [`DftDeckRequest::custom_level`] and user-supplied scaling.
    #[serde(rename = "custom")]
    Custom,
}

impl DftFunctionalPreset {
    /// All presets.
    pub const ALL: [Self; 8] = [
        Self::Mpw1pw91_6311g2dp_Chcl3,
        Self::Mpw1pw91_6311g2dp_Dmso,
        Self::Mpw1pw91_6311g2dp_Gas,
        Self::Wb97xd_Def2Tzvp_Chcl3,
        Self::Wb97xd_Def2Tzvp_Dmso,
        Self::B3lyp_6311g2dp_Chcl3,
        Self::Pbe0_Pcsseg2_Chcl3,
        Self::Custom,
    ];

    /// Human-readable level of theory.
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::Mpw1pw91_6311g2dp_Chcl3 => "mPW1PW91/6-311+G(2d,p), SMD chloroform",
            Self::Mpw1pw91_6311g2dp_Dmso => "mPW1PW91/6-311+G(2d,p), PCM DMSO",
            Self::Mpw1pw91_6311g2dp_Gas => "mPW1PW91/6-311+G(2d,p), gas phase",
            Self::Wb97xd_Def2Tzvp_Chcl3 => "wB97XD/def2-TZVP, SMD chloroform",
            Self::Wb97xd_Def2Tzvp_Dmso => "wB97XD/def2-TZVP, SMD DMSO",
            Self::B3lyp_6311g2dp_Chcl3 => "B3LYP/6-311+G(2d,p), SMD chloroform",
            Self::Pbe0_Pcsseg2_Chcl3 => "PBE0/pcSseg-2, SMD chloroform",
            Self::Custom => "custom level",
        }
    }

    /// Geometry level used when the preset's linear scaling was fitted.
    #[must_use]
    pub const fn geometry_level(self) -> Option<&'static str> {
        match self {
            Self::Wb97xd_Def2Tzvp_Chcl3 | Self::Wb97xd_Def2Tzvp_Dmso => {
                Some("B3LYP/6-311+G(2d,p), gas phase")
            }
            Self::Custom => None,
            _ => Some("B3LYP/6-31+G(d,p), gas phase"),
        }
    }

    /// Functional as Gaussian names it on the `SCF Done:` line.
    const fn gaussian_functional(self) -> Option<&'static str> {
        match self {
            Self::Mpw1pw91_6311g2dp_Chcl3
            | Self::Mpw1pw91_6311g2dp_Dmso
            | Self::Mpw1pw91_6311g2dp_Gas => Some("mPW1PW91"),
            Self::Wb97xd_Def2Tzvp_Chcl3 | Self::Wb97xd_Def2Tzvp_Dmso => Some("wB97XD"),
            Self::B3lyp_6311g2dp_Chcl3 => Some("B3LYP"),
            Self::Pbe0_Pcsseg2_Chcl3 => Some("PBE1PBE"),
            Self::Custom => None,
        }
    }
}

/// User-defined level of theory. Names are passed to the selected program verbatim, so they must be
/// valid for that engine. Each is limited to 32 characters and to the characters listed below.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct CustomDftLevel {
    /// Functional keyword: letters, digits, and `+-_.`, plus `/` for ORCA (`B3LYP/G`).
    pub functional: String,
    /// Basis-set keyword: letters, digits, and `+-*_.`, plus `/` for ORCA, with at most one group of
    /// polarization functions such as `(2d,p)`.
    pub basis: String,
    /// Solvent name (letters, digits, `-`, and `_`), or `None` for the gas phase.
    #[serde(default)]
    pub solvent: Option<String>,
    /// Solvation model used when `solvent` is set.
    pub solvent_model: SolventModel,
}

/// One atom of the molecule, shared by every conformer.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct QmAtom {
    /// Element symbol, H through Rn.
    pub element: String,
    /// Prefixed `SceneGraph` atom id (e.g. `"a_104"`), kept as text because 64-bit ids do not
    /// survive a round trip through JavaScript numbers. `None` for atoms with no drawn counterpart,
    /// such as hydrogens added during 3D embedding.
    #[serde(default)]
    pub scene_atom_id: Option<String>,
}

/// One 3D geometry in the atom order of [`DftDeckRequest::atoms`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct QmConformerGeometry {
    /// Conformer label.
    pub label: String,
    /// Cartesian coordinates (Angstrom).
    pub coordinates_angstrom: Vec<[f64; 3]>,
}

/// Input-deck request for a molecule and its conformers.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DftDeckRequest {
    /// Job title; also used to build file names.
    pub title: String,
    /// Target program.
    pub engine: QmEngine,
    /// Level of theory.
    pub preset: DftFunctionalPreset,
    /// Level used with [`DftFunctionalPreset::Custom`]; must be `None` otherwise.
    #[serde(default)]
    pub custom_level: Option<CustomDftLevel>,
    /// Atoms in deck order.
    pub atoms: Vec<QmAtom>,
    /// Conformer geometries (at least one).
    pub conformers: Vec<QmConformerGeometry>,
    /// Total charge.
    #[serde(default)]
    pub charge: i32,
    /// Spin multiplicity.
    #[serde(default = "default_multiplicity")]
    pub multiplicity: u32,
    /// Parallel processes.
    #[serde(default = "default_nprocs")]
    pub nprocs: u32,
    /// Memory per process (MB).
    #[serde(default = "default_maxcore_mb")]
    pub maxcore_mb: u32,
    /// Also compute spin-spin couplings (much slower than shieldings alone).
    #[serde(default)]
    pub compute_j_couplings: bool,
    /// Nuclei of interest. Gaussian always computes every shielding.
    #[serde(default = "default_nuclei")]
    pub nuclei: Vec<QmNucleus>,
    /// Additional single-token keywords for the ORCA `!` line or the Gaussian route section.
    ///
    /// Keywords that start or load something outside the deck (such as `External` or `ExtOpt`) are
    /// rejected. Gaussian accepts only a fixed list of numerical, `Opt`, and `Freq` keywords.
    #[serde(default)]
    pub extra_keywords: Vec<String>,
}

const fn default_multiplicity() -> u32 {
    1
}
const fn default_nprocs() -> u32 {
    4
}
const fn default_maxcore_mb() -> u32 {
    2000
}
fn default_nuclei() -> Vec<QmNucleus> {
    vec![QmNucleus::H1, QmNucleus::C13]
}

impl DftDeckRequest {
    /// A neutral closed-shell `1H`/`13C` shielding request with default resources.
    #[must_use]
    pub fn new(
        title: impl Into<String>,
        engine: QmEngine,
        preset: DftFunctionalPreset,
        atoms: Vec<QmAtom>,
        conformers: Vec<QmConformerGeometry>,
    ) -> Self {
        Self {
            title: title.into(),
            engine,
            preset,
            custom_level: None,
            atoms,
            conformers,
            charge: 0,
            multiplicity: default_multiplicity(),
            nprocs: default_nprocs(),
            maxcore_mb: default_maxcore_mb(),
            compute_j_couplings: false,
            nuclei: default_nuclei(),
            extra_keywords: Vec::new(),
        }
    }
}

/// Correspondence between a drawn atom and its position in the deck.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct QmAtomMapping {
    /// Prefixed `SceneGraph` atom id, if the atom is drawn.
    pub scene_atom_id: Option<String>,
    /// Element symbol.
    pub element: String,
    /// 1-based index in the deck and in every parsed result.
    pub qm_index: usize,
}

/// Program invocation as an argument vector. It is never a shell string.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct QmCommand {
    /// Program name.
    pub program: String,
    /// Arguments, one element each.
    pub args: Vec<String>,
}

/// A generated input deck for one conformer.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct DftDeckOutput {
    /// Target program.
    pub engine: QmEngine,
    /// Level of theory.
    pub preset: DftFunctionalPreset,
    /// Conformer label from the request.
    pub conformer_label: String,
    /// 0-based position of the conformer in the request.
    pub conformer_index: usize,
    /// Suggested file name (`.inp`, `.gjf`, or `.xyz`), restricted to `[A-Za-z0-9_-]`.
    pub file_name: String,
    /// File contents.
    pub deck: String,
    /// Commands that run the deck from its own directory. ORCA must be started by its absolute path
    /// when `nprocs > 1`.
    pub commands: Vec<QmCommand>,
    /// Drawn atom to deck atom mapping, in deck order.
    pub atom_map: Vec<QmAtomMapping>,
    /// Issues the user should review before running.
    pub warnings: Vec<String>,
}

/// Level of theory spelled for one engine.
#[derive(Debug, Clone, Copy)]
struct ResolvedLevel<'a> {
    functional: &'a str,
    basis: &'a str,
    solvent: Option<(SolventModel, &'a str)>,
    /// Heaviest element covered by the basis set.
    max_z: u32,
}

/// Gaussian keywords accepted in [`DftDeckRequest::extra_keywords`]. Gaussian can run any program from
/// its route section (`External=`), and it accepts abbreviations, so an allowlist is used.
const GAUSSIAN_EXTRA_KEYWORDS: [&str; 26] = [
    "int",
    "integral",
    "scf",
    "cphf",
    "symmetry",
    "nosymm",
    "nosymmetry",
    "empiricaldispersion",
    "densityfit",
    "nodensityfit",
    "fmm",
    "nofmm",
    "dkh",
    "douglaskrollhess",
    "opt",
    "freq",
    "temperature",
    "pressure",
    "scale",
    "maxdisk",
    "gfinput",
    "gfprint",
    "5d",
    "6d",
    "7f",
    "10f",
];

/// ASCII letters, digits, and `extra`.
fn only_contains(text: &str, extra: &str) -> bool {
    text.chars().all(|c| c.is_ascii_alphanumeric() || extra.contains(c))
}

fn starts_alphanumeric(text: &str) -> bool {
    text.starts_with(|c: char| c.is_ascii_alphanumeric())
}

/// Splits `name(group)tail` at its only pair of parentheses. Without parentheses the group and tail
/// are empty; unbalanced, repeated, nested, and empty groups give `None`.
fn split_group(token: &str) -> Option<(&str, &str, &str)> {
    let parenthesis = ['(', ')'];
    let Some((name, rest)) = token.split_once('(') else {
        return (!token.contains(parenthesis)).then_some((token, "", ""));
    };
    let (group, tail) = rest.split_once(')')?;
    let valid = !group.is_empty() && ![name, group, tail].iter().any(|t| t.contains(parenthesis));
    valid.then_some((name, group, tail))
}

/// Whether any word of a token names a feature that runs another program or reads files the deck does
/// not contain. Words are compared by prefix because Gaussian accepts abbreviated keywords.
fn reaches_outside_deck(token: &str) -> bool {
    // External, ExtraLinks, ExtraOverlays, ExtraBasis, ExtOpt; NonStd; MORead; Compound; NBO; MRCC.
    const PREFIXES: [&str; 6] = ["ext", "nonst", "moread", "compound", "nbo", "mrcc"];
    token.split(|c: char| !c.is_ascii_alphanumeric()).any(|word| {
        let word = word.to_ascii_lowercase();
        PREFIXES.iter().any(|prefix| word.starts_with(prefix))
    })
}

/// Checks user-supplied names against the syntax of the place they are written to, so that none can
/// end its own item and begin another keyword.
fn check_custom_level(level: &CustomDftLevel, engine: QmEngine) -> Result<(), NmrDspError> {
    let check = |param, name: &str, valid: bool, expected: &str| {
        if !starts_alphanumeric(name) || name.len() > MAX_LEVEL_NAME_CHARS || !valid {
            let reason = format!(
                "{name:?} must be a single name of at most {MAX_LEVEL_NAME_CHARS} characters: \
                 {expected}"
            );
            return Err(invalid(param, reason));
        }
        if reaches_outside_deck(name) {
            return Err(invalid(param, format!("{name:?} would run or load an external program")));
        }
        Ok(())
    };
    // Gaussian reads `/` and `,` as separators between route items.
    let gaussian = engine == QmEngine::Gaussian;
    let slash = if gaussian { "" } else { "/" };

    let functional = level.functional.as_str();
    let valid = only_contains(functional, &format!("+-_.{slash}"));
    check("custom_level.functional", functional, valid, "letters, digits, or +-_. characters")?;

    let basis = level.basis.as_str();
    let valid = split_group(basis).is_some_and(|(name, group, tail)| {
        only_contains(name, &format!("+-*_.{slash}"))
            // Polarization functions such as `3df,3pd`, `-f`, and `T+d`.
            && group.chars().all(|c| c.is_ascii_digit() || "+-,spdfghiSPDFGHITQtq".contains(c))
            // `cc-pV(T+d)Z` is the only notation that continues after the group.
            && (tail.is_empty() || tail.eq_ignore_ascii_case("z"))
    });
    let expected = "letters, digits, or +-*_. characters and one group such as (2d,p)";
    check("custom_level.basis", basis, valid, expected)?;
    if gaussian && ["gen", "genecp", "chkbasis"].iter().any(|k| basis.eq_ignore_ascii_case(k)) {
        let reason = format!("{basis:?} needs basis-set input that the deck does not contain");
        return Err(invalid("custom_level.basis", reason));
    }

    if let Some(solvent) = level.solvent.as_deref() {
        let valid = only_contains(solvent, "-_");
        check("custom_level.solvent", solvent, valid, "letters, digits, or -_ characters")?;
    }
    Ok(())
}

/// Checks one entry of [`DftDeckRequest::extra_keywords`].
fn check_extra_keyword(token: &str, engine: QmEngine) -> Result<(), NmrDspError> {
    const PARAM: &str = "extra_keywords";
    if reaches_outside_deck(token) {
        return Err(invalid(PARAM, format!("{token:?} would run or load an external program")));
    }
    let (valid, expected) = if engine == QmEngine::Gaussian {
        (is_gaussian_extra_keyword(token), "of the form Key, Key=Value, or Key=(Option,Option)")
    } else {
        let valid = split_group(token).is_some_and(|(name, group, tail)| {
            [name, tail].iter().all(|text| only_contains(text, "+-*_./"))
                && only_contains(group, "+-*_./,")
        });
        (valid, "made of letters, digits, or +-*_./ characters and one group such as (2d,p)")
    };
    if !valid || !starts_alphanumeric(token) || token.len() > MAX_KEYWORD_CHARS {
        let mut reason = format!(
            "{token:?} must be a single keyword of at most {MAX_KEYWORD_CHARS} characters, \
             {expected}"
        );
        if engine == QmEngine::Gaussian {
            let _ = write!(reason, "; accepted keys: {}", GAUSSIAN_EXTRA_KEYWORDS.join(", "));
        }
        return Err(invalid(PARAM, reason));
    }
    Ok(())
}

/// `Key`, `Key=Value`, `Key(Options)`, or `Key=(Options)` with a key from
/// [`GAUSSIAN_EXTRA_KEYWORDS`]. Separators are allowed only inside the parentheses.
fn is_gaussian_extra_keyword(token: &str) -> bool {
    let end = token.find(|c: char| !c.is_ascii_alphanumeric()).unwrap_or(token.len());
    let (key, rest) = token.split_at(end);
    if !GAUSSIAN_EXTRA_KEYWORDS.iter().any(|known| known.eq_ignore_ascii_case(key)) {
        return false;
    }
    let value = rest.strip_prefix('=').unwrap_or(rest);
    match value.strip_prefix('(') {
        Some(group) => group
            .strip_suffix(')')
            .is_some_and(|options| !options.is_empty() && only_contains(options, "+-_.,=")),
        None => {
            rest.is_empty() || (rest != value && !value.is_empty() && only_contains(value, "+-_."))
        }
    }
}

fn resolve_level(req: &DftDeckRequest) -> Result<ResolvedLevel<'_>, NmrDspError> {
    use DftFunctionalPreset as P;
    if (req.preset == P::Custom) != req.custom_level.is_some() {
        return Err(invalid(
            "custom_level",
            "must be set for the custom preset and only for the custom preset",
        ));
    }
    if let Some(level) = &req.custom_level {
        check_custom_level(level, req.engine)?;
        return Ok(ResolvedLevel {
            functional: &level.functional,
            basis: &level.basis,
            solvent: level.solvent.as_deref().map(|name| (level.solvent_model, name)),
            max_z: ELEMENT_SYMBOLS.len() as u32,
        });
    }

    let orca = req.engine == QmEngine::Orca;
    let pick = |orca_name, gaussian_name| if orca { orca_name } else { gaussian_name };
    // ORCA's plain B3LYP uses VWN5; B3LYP/G is the variant the scaling was fitted with.
    let mpw1pw91 = pick("MPW1PW", "mPW1PW91");
    let b3lyp = pick("B3LYP/G", "B3LYP");
    let wb97xd = pick("wB97X-D3", "wB97XD");
    let pbe0 = pick("PBE0", "PBE1PBE");
    let def2_tzvp = pick("def2-TZVP", "Def2TZVP");
    let chcl3 = pick("chloroform", "Chloroform");
    let dmso = pick("dmso", "DiMethylSulfoxide");
    let pople = "6-311+G(2d,p)";

    let (functional, basis, solvent, max_z) = match req.preset {
        P::Mpw1pw91_6311g2dp_Chcl3 => (mpw1pw91, pople, Some((SolventModel::Smd, chcl3)), 36),
        P::Mpw1pw91_6311g2dp_Dmso => (mpw1pw91, pople, Some((SolventModel::Pcm, dmso)), 36),
        P::Mpw1pw91_6311g2dp_Gas => (mpw1pw91, pople, None, 36),
        P::Wb97xd_Def2Tzvp_Chcl3 => (wb97xd, def2_tzvp, Some((SolventModel::Smd, chcl3)), 86),
        P::Wb97xd_Def2Tzvp_Dmso => (wb97xd, def2_tzvp, Some((SolventModel::Smd, dmso)), 86),
        P::B3lyp_6311g2dp_Chcl3 => (b3lyp, pople, Some((SolventModel::Smd, chcl3)), 36),
        P::Pbe0_Pcsseg2_Chcl3 if req.engine == QmEngine::Gaussian => {
            return Err(invalid(
                "preset",
                "Gaussian 16 has no built-in pcSseg-2 basis; use ORCA for this preset or a custom \
                 level with a built-in basis",
            ));
        }
        P::Pbe0_Pcsseg2_Chcl3 => (pbe0, "pcSseg-2", Some((SolventModel::Smd, chcl3)), 36),
        P::Custom => return Err(invalid("custom_level", "missing custom level")),
    };
    Ok(ResolvedLevel { functional, basis, solvent, max_z })
}

/// ALPB solvent name understood by xTB and CREST.
fn alpb_solvent(name: &str) -> Option<&'static str> {
    const ALPB: [&str; 25] = [
        "acetone",
        "acetonitrile",
        "aniline",
        "benzaldehyde",
        "benzene",
        "ch2cl2",
        "chcl3",
        "cs2",
        "dioxane",
        "dmf",
        "dmso",
        "ethanol",
        "ether",
        "ethylacetate",
        "furane",
        "hexadecane",
        "hexane",
        "methanol",
        "nitromethane",
        "octanol",
        "phenol",
        "thf",
        "toluene",
        "water",
        "woctanol",
    ];
    let lower = name.to_ascii_lowercase();
    let canonical = match lower.as_str() {
        "chloroform" => "chcl3",
        "dimethylsulfoxide" => "dmso",
        "dichloromethane" => "ch2cl2",
        "tetrahydrofuran" => "thf",
        "diethylether" => "ether",
        other => other,
    };
    ALPB.into_iter().find(|known| *known == canonical)
}

/// A request that passed validation, with canonical element symbols.
struct ValidatedRequest<'a> {
    req: &'a DftDeckRequest,
    level: ResolvedLevel<'a>,
    elements: Vec<&'static str>,
    /// Requested nuclei present in the molecule, deduplicated and in a fixed order.
    nuclei: BTreeSet<QmNucleus>,
    title: String,
    warnings: Vec<String>,
}

fn validate_request(req: &DftDeckRequest) -> Result<ValidatedRequest<'_>, NmrDspError> {
    check_text("title", &req.title)?;
    if !(-20..=20).contains(&req.charge) {
        return Err(invalid("charge", format!("{} is outside -20..=20", req.charge)));
    }
    if !(1..=21).contains(&req.multiplicity) {
        return Err(invalid("multiplicity", format!("{} is outside 1..=21", req.multiplicity)));
    }
    if !(1..=1024).contains(&req.nprocs) {
        return Err(invalid("nprocs", format!("{} is outside 1..=1024", req.nprocs)));
    }
    if !(100..=1_048_576).contains(&req.maxcore_mb) {
        let reason = format!("{} MB is outside 100..=1048576 MB", req.maxcore_mb);
        return Err(invalid("maxcore_mb", reason));
    }
    if req.atoms.is_empty() || req.atoms.len() > MAX_QM_ATOMS {
        let reason = format!("{} atoms; expected 1..={MAX_QM_ATOMS}", req.atoms.len());
        return Err(invalid("atoms", reason));
    }
    if req.conformers.is_empty() || req.conformers.len() > MAX_QM_CONFORMERS {
        let reason =
            format!("{} conformers; expected 1..={MAX_QM_CONFORMERS}", req.conformers.len());
        return Err(invalid("conformers", reason));
    }
    if req.extra_keywords.len() > 32 {
        return Err(invalid("extra_keywords", "more than 32 keywords"));
    }
    for keyword in &req.extra_keywords {
        check_extra_keyword(keyword, req.engine)?;
    }
    let level = resolve_level(req)?;

    let mut elements = Vec::with_capacity(req.atoms.len());
    let mut protons = 0_i64;
    let mut scene_ids = BTreeSet::new();
    for (i, atom) in req.atoms.iter().enumerate() {
        let (symbol, z) = element(&atom.element).ok_or_else(|| {
            invalid("atoms", format!("atom {}: unknown element {:?}", i + 1, atom.element))
        })?;
        if req.engine != QmEngine::XtbCrest && z > level.max_z {
            let reason = format!("atom {}: basis {} does not cover {symbol}", i + 1, level.basis);
            return Err(invalid("atoms", reason));
        }
        if let Some(id) = &atom.scene_atom_id {
            check_text("scene_atom_id", id)?;
            if id.is_empty() || !scene_ids.insert(id.as_str()) {
                let reason = format!("atom {}: id {id:?} is empty or duplicated", i + 1);
                return Err(invalid("scene_atom_id", reason));
            }
        }
        elements.push(symbol);
        protons += i64::from(z);
    }
    let electrons = protons - i64::from(req.charge);
    let unpaired = i64::from(req.multiplicity) - 1;
    if electrons < unpaired.max(1) || (electrons - unpaired) % 2 != 0 {
        return Err(invalid(
            "multiplicity",
            format!(
                "charge {} leaves {electrons} electrons, incompatible with multiplicity {}",
                req.charge, req.multiplicity
            ),
        ));
    }

    for conformer in &req.conformers {
        check_text("conformers", &conformer.label)?;
        check_geometry(&conformer.label, &conformer.coordinates_angstrom, req.atoms.len())?;
    }

    let nuclei: BTreeSet<QmNucleus> =
        req.nuclei.iter().copied().filter(|n| elements.contains(&n.element())).collect();
    if nuclei.is_empty() && req.engine != QmEngine::XtbCrest {
        return Err(invalid("nuclei", "none of the requested nuclei occur in the molecule"));
    }
    if level.solvent.is_some_and(|(_, name)| alpb_solvent(name).is_none())
        && req.engine == QmEngine::XtbCrest
    {
        return Err(invalid("custom_level.solvent", "xTB has no ALPB parameters for this solvent"));
    }

    let mut validated = ValidatedRequest {
        req,
        level,
        elements,
        nuclei,
        title: safe_title(&req.title),
        warnings: Vec::new(),
    };
    validated.warnings = deck_warnings(&validated);
    Ok(validated)
}

fn check_geometry(label: &str, coords: &[[f64; 3]], atoms: usize) -> Result<(), NmrDspError> {
    if coords.len() != atoms {
        let reason =
            format!("conformer {label:?} has {} positions for {atoms} atoms", coords.len());
        return Err(invalid("conformers", reason));
    }
    for (i, a) in coords.iter().enumerate() {
        if a.iter().any(|v| !v.is_finite() || v.abs() > MAX_ABS_COORDINATE) {
            let reason =
                format!("conformer {label:?}, atom {}: non-finite or oversized coordinate", i + 1);
            return Err(invalid("conformers", reason));
        }
        for (j, b) in coords[..i].iter().enumerate() {
            let d2: f64 = a.iter().zip(b).map(|(p, q)| (p - q).powi(2)).sum();
            if d2 < MIN_INTERATOMIC_DISTANCE * MIN_INTERATOMIC_DISTANCE {
                let reason = format!(
                    "conformer {label:?}: atoms {} and {} are closer than \
                     {MIN_INTERATOMIC_DISTANCE} Angstrom",
                    j + 1,
                    i + 1
                );
                return Err(invalid("conformers", reason));
            }
        }
    }
    Ok(())
}

fn deck_warnings(v: &ValidatedRequest<'_>) -> Vec<String> {
    use DftFunctionalPreset as P;
    let mut warnings = Vec::new();
    let req = v.req;
    if req.engine == QmEngine::XtbCrest {
        warnings.push(
            "xTB and CREST give geometries and energies only; run an ORCA or Gaussian NMR deck on \
             the resulting conformers"
                .to_owned(),
        );
    } else {
        if let Some(geometry) = req.preset.geometry_level() {
            warnings.push(format!(
                "this is a single-point NMR job; the linear scaling expects {geometry} geometries"
            ));
        }
        if req.engine == QmEngine::Orca
            && matches!(req.preset, P::Wb97xd_Def2Tzvp_Chcl3 | P::Wb97xd_Def2Tzvp_Dmso)
        {
            warnings.push(
                "ORCA has no wB97XD; the closely related wB97X-D3 is used, while the linear \
                 scaling was fitted with wB97XD"
                    .to_owned(),
            );
        }
        if req.multiplicity > 1 {
            warnings.push(
                "open-shell system: the linear scaling does not include paramagnetic shifts"
                    .to_owned(),
            );
        }
        if req.engine == QmEngine::Orca && req.compute_j_couplings {
            warnings.push(
                "couplings use the shielding basis without the extra core functions that Gaussian \
                 adds with NMR=Mixed, so the Fermi-contact term may be poorly converged; prefer a \
                 basis designed for couplings"
                    .to_owned(),
            );
        }
        warnings.extend(heavy_atom_warnings(v.elements.iter().copied()));
    }
    if v.elements.contains(&"C") && !v.elements.contains(&"H") {
        warnings.push("no hydrogen atoms: add explicit hydrogens before computing".to_owned());
    }
    let is_flat = |c: &QmConformerGeometry| c.coordinates_angstrom.iter().all(|p| p[2] == 0.0);
    if req.atoms.len() > 3 && req.conformers.iter().any(is_flat) {
        warnings.push(
            "every z coordinate of a conformer is zero: check that it is a 3D geometry and not a \
             2D drawing"
                .to_owned(),
        );
    }
    warnings
}

/// Limits of the linear scaling next to third-row and heavier atoms.
fn heavy_atom_warnings<'a>(elements: impl Iterator<Item = &'a str>) -> Vec<String> {
    let present: BTreeSet<&str> = elements.collect();
    let mut warnings = Vec::new();
    if present.contains("C") && (present.contains("S") || present.contains("Cl")) {
        warnings.push(
            "carbons bonded to S or Cl do not follow the general 13C scaling (CHESHIRE table 8 fits \
             them separately); expect larger errors at those positions"
                .to_owned(),
        );
    }
    if present.iter().any(|symbol| element(symbol).is_some_and(|(_, z)| z >= 35)) {
        warnings.push(
            "atoms bonded to Br, I, or heavier elements need relativistic corrections that this \
             level omits"
                .to_owned(),
        );
    }
    warnings
}

/// Replaces characters that are special to either program (`#` closes an ORCA comment, `@` starts a
/// Gaussian include) or outside ASCII.
fn safe_title(title: &str) -> String {
    let keep = |c: char| c.is_ascii_alphanumeric() || " .,:()[]+-_/=".contains(c);
    let cleaned: String = title.chars().map(|c| if keep(c) { c } else { '_' }).collect();
    let cleaned = cleaned.trim();
    if cleaned.is_empty() { "BondSmith NMR".to_owned() } else { cleaned.to_owned() }
}

/// File stem limited to `[A-Za-z0-9_-]` that cannot be read as a command-line option.
fn file_stem(title: &str, conformer_index: usize) -> String {
    let mapped: String = title
        .chars()
        .map(|c| if c.is_ascii_alphanumeric() || c == '-' { c } else { '_' })
        .take(48)
        .collect();
    let base = mapped.trim_matches(['_', '-']);
    let base = if base.is_empty() { "molecule" } else { base };
    format!("{base}_conf{:03}", conformer_index + 1)
}

/// Writes the input deck for one conformer (`conformer_index` is 0-based).
///
/// # Errors
/// Returns [`NmrDspError::InvalidParameter`] for unknown elements, non-finite or overlapping
/// coordinates, inconsistent charge and multiplicity, text that could inject extra input lines, or a
/// level the engine does not support.
pub fn generate_dft_input_deck(
    req: &DftDeckRequest,
    conformer_index: usize,
) -> Result<DftDeckOutput, NmrDspError> {
    let validated = validate_request(req)?;
    if conformer_index >= req.conformers.len() {
        let reason = format!("{conformer_index} is out of range for {}", req.conformers.len());
        return Err(invalid("conformer_index", reason));
    }
    Ok(render_deck(&validated, conformer_index))
}

/// Writes one input deck per conformer, in request order.
///
/// # Errors
/// Same conditions as [`generate_dft_input_deck`].
pub fn generate_ensemble_dft_decks(
    req: &DftDeckRequest,
) -> Result<Vec<DftDeckOutput>, NmrDspError> {
    let validated = validate_request(req)?;
    Ok((0..req.conformers.len()).map(|i| render_deck(&validated, i)).collect())
}

fn render_deck(v: &ValidatedRequest<'_>, index: usize) -> DftDeckOutput {
    let stem = file_stem(&v.title, index);
    let conformer = &v.req.conformers[index];
    let header = format!("{} conformer {} {}", v.title, index + 1, safe_title(&conformer.label));
    let (extension, deck) = match v.req.engine {
        QmEngine::Orca => ("inp", render_orca(v, conformer, &header)),
        QmEngine::Gaussian => ("gjf", render_gaussian(v, conformer, &header)),
        QmEngine::XtbCrest => ("xyz", render_xyz(v, conformer, &header)),
    };
    let file_name = format!("{stem}.{extension}");
    let commands = match v.req.engine {
        QmEngine::Orca => vec![command("orca", [file_name.clone()])],
        QmEngine::Gaussian => vec![command("g16", [file_name.clone()])],
        QmEngine::XtbCrest => xtb_commands(v, &file_name),
    };
    let atom_map = v
        .req
        .atoms
        .iter()
        .zip(&v.elements)
        .enumerate()
        .map(|(i, (atom, symbol))| QmAtomMapping {
            scene_atom_id: atom.scene_atom_id.clone(),
            element: (*symbol).to_owned(),
            qm_index: i + 1,
        })
        .collect();
    DftDeckOutput {
        engine: v.req.engine,
        preset: v.req.preset,
        conformer_label: conformer.label.clone(),
        conformer_index: index,
        file_name,
        deck,
        commands,
        atom_map,
        warnings: v.warnings.clone(),
    }
}

fn command(program: &str, args: impl IntoIterator<Item = String>) -> QmCommand {
    QmCommand { program: program.to_owned(), args: args.into_iter().collect() }
}

fn push_xyz_line(out: &mut String, symbol: &str, [x, y, z]: [f64; 3]) {
    // Writing to a String cannot fail.
    let _ = writeln!(out, " {symbol:<11} {x:>16.8} {y:>16.8} {z:>16.8}");
}

fn render_orca(v: &ValidatedRequest<'_>, conformer: &QmConformerGeometry, header: &str) -> String {
    let req = v.req;
    let ResolvedLevel { functional, basis, solvent, .. } = v.level;
    let is_def2 = basis.get(..4).is_some_and(|prefix| prefix.eq_ignore_ascii_case("def2"));
    let auxiliary = if is_def2 { "def2/J" } else { "AutoAux" };
    let mut out = format!("# {header}\n! {functional} {basis} {auxiliary} TightSCF NMR");
    if let Some((SolventModel::Pcm, name)) = solvent {
        let _ = write!(out, " CPCM({name})");
    }
    for keyword in &req.extra_keywords {
        let _ = write!(out, " {keyword}");
    }
    let _ = write!(out, "\n%pal\n  nprocs {}\nend\n%maxcore {}\n", req.nprocs, req.maxcore_mb);
    if let Some((SolventModel::Smd, name)) = solvent {
        // The block form is accepted by both ORCA 5 and ORCA 6.
        let _ = write!(out, "%cpcm\n  smd true\n  SMDsolvent \"{name}\"\nend\n");
    }
    let _ = write!(out, "\n* xyz {} {}\n", req.charge, req.multiplicity);
    for (symbol, position) in v.elements.iter().zip(&conformer.coordinates_angstrom) {
        push_xyz_line(&mut out, symbol, *position);
    }
    // ORCA requires %eprnmr after the coordinates.
    out.push_str("*\n\n%eprnmr\n");
    for nucleus in &v.nuclei {
        let flags = match (req.compute_j_couplings, nucleus.explicit_isotope()) {
            (false, _) => "shift".to_owned(),
            (true, None) => "shift, ssall".to_owned(),
            (true, Some(isotope)) => format!("shift, ssall, ist = {isotope}"),
        };
        let _ = writeln!(out, "  Nuclei = all {} {{ {flags} }}", nucleus.element());
    }
    out.push_str("end\n");
    out
}

fn render_gaussian(
    v: &ValidatedRequest<'_>,
    conformer: &QmConformerGeometry,
    header: &str,
) -> String {
    let req = v.req;
    let ResolvedLevel { functional, basis, solvent, .. } = v.level;
    let nmr = if req.compute_j_couplings { "NMR=(GIAO,SpinSpin,Mixed)" } else { "NMR=GIAO" };
    let mut route = vec!["#p".to_owned(), format!("{functional}/{basis}"), nmr.to_owned()];
    if let Some((model, name)) = solvent {
        let model = match model {
            SolventModel::Smd => "SMD",
            SolventModel::Pcm => "IEFPCM",
        };
        route.push(format!("SCRF=({model},Solvent={name})"));
    }
    route.extend(req.extra_keywords.iter().cloned());

    let memory_mb = u64::from(req.nprocs) * u64::from(req.maxcore_mb);
    let mut out = format!("%nprocshared={}\n%mem={memory_mb}MB\n", req.nprocs);
    let mut column = 0;
    for token in &route {
        if column > 0 && column + token.len() + 1 > 72 {
            out.push('\n');
            column = 0;
        } else if column > 0 {
            out.push(' ');
            column += 1;
        }
        out.push_str(token);
        column += token.len();
    }
    // Gaussian advises against `-` and `_` in titles, and `--Link1--` would begin another job.
    let title = header.replace(['-', '_'], " ");
    let _ = write!(out, "\n\n{}\n\n{} {}\n", title.trim(), req.charge, req.multiplicity);
    for (symbol, position) in v.elements.iter().zip(&conformer.coordinates_angstrom) {
        // Gaussian couples every pair of atoms, whatever nuclei were requested, and its default 12C,
        // 14N, and 28Si are not the observed isotopes.
        let isotope = QmNucleus::from_element(symbol)
            .filter(|_| req.compute_j_couplings)
            .and_then(QmNucleus::explicit_isotope);
        match isotope {
            Some(mass) => push_xyz_line(&mut out, &format!("{symbol}(Iso={mass})"), *position),
            None => push_xyz_line(&mut out, symbol, *position),
        }
    }
    out.push('\n');
    out
}

fn render_xyz(v: &ValidatedRequest<'_>, conformer: &QmConformerGeometry, header: &str) -> String {
    // A title such as `Low energy: A` must not read as the energy of the frame.
    let comment = header.replace([':', '='], " ");
    let mut out = format!("{}\n{comment}\n", v.elements.len());
    for (symbol, position) in v.elements.iter().zip(&conformer.coordinates_angstrom) {
        push_xyz_line(&mut out, symbol, *position);
    }
    out
}

fn xtb_commands(v: &ValidatedRequest<'_>, file_name: &str) -> Vec<QmCommand> {
    let charge = v.req.charge.to_string();
    let unpaired = (v.req.multiplicity - 1).to_string();
    let threads = v.req.nprocs.to_string();
    let solvent = v.level.solvent.and_then(|(_, name)| alpb_solvent(name));
    let build = |program: &str, method: &[&str], thread_flag: &str| {
        let mut args = vec![file_name];
        args.extend_from_slice(method);
        args.extend(["--chrg", &charge, "--uhf", &unpaired]);
        if let Some(name) = solvent {
            args.extend(["--alpb", name]);
        }
        args.extend([thread_flag, &threads]);
        command(program, args.into_iter().map(str::to_owned))
    };
    vec![
        build("xtb", &["--gfn", "2", "--opt", "tight"], "--parallel"),
        build("crest", &["--gfn2"], "-T"),
    ]
}

// ---------------------------------------------------------------------------------------------
// Output parsers
// ---------------------------------------------------------------------------------------------

/// Isotropic shielding of one nucleus.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ShieldingEntry {
    /// 1-based atom index.
    pub atom_index: usize,
    /// Element symbol.
    pub element: String,
    /// Isotropic shielding (ppm).
    pub isotropic_ppm: f64,
    /// Shielding anisotropy (ppm).
    pub anisotropy_ppm: f64,
}

/// Scalar coupling between two nuclei.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SpinSpinCouplingEntry {
    /// 1-based index of the first atom (always the smaller one in parsed output).
    pub atom_a: usize,
    /// 1-based index of the second atom.
    pub atom_b: usize,
    /// Isotropic coupling (Hz): the sum of all computed contributions.
    pub j_hz: f64,
    /// Fermi-contact contribution (Hz), when printed separately.
    pub fermi_contact_hz: Option<f64>,
}

/// Data extracted from one conformer's output.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ParsedQmConformer {
    /// Conformer label. The parsers leave it empty for ORCA and Gaussian; set it to the file name.
    pub label: String,
    /// Program that produced the data.
    pub engine: QmEngine,
    /// Program version string, if printed.
    pub program_version: Option<String>,
    /// Shieldings in ascending atom order. Empty for geometry or frequency jobs.
    pub shieldings: Vec<ShieldingEntry>,
    /// Computed couplings in ascending `(atom_a, atom_b)` order. Pairs for which only the
    /// Fermi-contact term was printed are left out.
    pub couplings: Vec<SpinSpinCouplingEntry>,
    /// Mass numbers of the isotopes behind `couplings` by 1-based atom index, where the output states
    /// them. Without an entry, nitrogen couplings are not used because `14N` is the default isotope.
    #[serde(default)]
    pub isotopes: BTreeMap<usize, u32>,
    /// Method on the SCF line that precedes the last shielding table, as printed (e.g.
    /// `RmPW1PW91`); Gaussian only.
    #[serde(default)]
    pub scf_method: Option<String>,
    /// Last printed total electronic energy (Hartree).
    pub electronic_energy_hartree: Option<f64>,
    /// Last printed Gibbs free energy (Hartree). When the frequency job was separate from the NMR
    /// job, copy its value here before averaging.
    pub gibbs_energy_hartree: Option<f64>,
    /// Energy above the most stable frame of the same ensemble (kcal/mol); xTB/CREST only.
    pub relative_energy_kcal_mol: Option<f64>,
    /// Element symbols in atom order; xTB/CREST only.
    pub elements: Vec<String>,
    /// Coordinates in atom order (Angstrom); xTB/CREST only.
    pub coordinates_angstrom: Vec<[f64; 3]>,
    /// Whether the last job step in the file reported normal termination (always `true` for `.xyz`
    /// ensembles).
    pub terminated_normally: bool,
    /// Issues found while parsing.
    pub warnings: Vec<String>,
}

impl ParsedQmConformer {
    fn empty(engine: QmEngine) -> Self {
        Self {
            label: String::new(),
            engine,
            program_version: None,
            shieldings: Vec::new(),
            couplings: Vec::new(),
            isotopes: BTreeMap::new(),
            scf_method: None,
            electronic_energy_hartree: None,
            gibbs_energy_hartree: None,
            relative_energy_kcal_mol: None,
            elements: Vec::new(),
            coordinates_angstrom: Vec::new(),
            terminated_normally: false,
            warnings: Vec::new(),
        }
    }

    /// Gibbs free energy when available, otherwise the electronic energy (Hartree).
    #[must_use]
    pub fn preferred_energy_hartree(&self) -> Option<f64> {
        self.gibbs_energy_hartree.or(self.electronic_energy_hartree)
    }

    /// Shared end-of-file checks for the ORCA and Gaussian parsers.
    fn finish(mut self, param: &'static str) -> Result<Self, NmrDspError> {
        if self.shieldings.is_empty() && self.preferred_energy_hartree().is_none() {
            return Err(invalid(param, "no shielding table and no energy found"));
        }
        if self.shieldings.is_empty() {
            self.warnings.push("no shielding table found; only energies were read".to_owned());
        }
        if !self.terminated_normally {
            self.warnings.push(
                "no normal-termination message: the job may have failed or still be running"
                    .to_owned(),
            );
        }
        Ok(self)
    }
}

fn check_output_size(param: &'static str, text: &str) -> Result<(), NmrDspError> {
    if text.len() > MAX_QM_OUTPUT_BYTES {
        let reason = format!("{} bytes exceeds the {MAX_QM_OUTPUT_BYTES} byte limit", text.len());
        return Err(invalid(param, reason));
    }
    if text.trim().is_empty() {
        return Err(invalid(param, "empty output"));
    }
    Ok(())
}

fn malformed(param: &'static str, line_number: usize, what: &str, line: &str) -> NmrDspError {
    let excerpt: String = line.trim().chars().take(80).collect();
    invalid(param, format!("line {line_number}: malformed {what}: {excerpt:?}"))
}

/// Parses a decimal number in C (`1.2e1`) or Fortran (`1.2D+01`) notation. Overflow markers
/// (`****`), `NaN`, and `Inf` are rejected.
fn parse_number(token: &str) -> Option<f64> {
    let valid = |b: u8| b.is_ascii_digit() || b"+-.eEdD".contains(&b);
    if token.is_empty() || token.len() > MAX_KEYWORD_CHARS || !token.bytes().all(valid) {
        return None;
    }
    token.replace(['d', 'D'], "e").parse::<f64>().ok().filter(|v| v.is_finite())
}

fn parse_energy(text: &str) -> Option<f64> {
    let value = parse_number(text.split_whitespace().next()?)?;
    (value.abs() <= MAX_ABS_ENERGY_HARTREE).then_some(value)
}

/// Text after the first `=` that follows `key`.
fn after_key<'a>(line: &'a str, key: &str) -> Option<&'a str> {
    let rest = &line[line.find(key)? + key.len()..];
    Some(rest.trim_start().strip_prefix('=')?.trim_start())
}

/// One row of a shielding table. `entry` is `None` for a `Bq` ghost center, which has a position in
/// the table but is not an atom.
struct ShieldingRow {
    index: usize,
    entry: Option<ShieldingEntry>,
}

fn shielding_row(index: usize, symbol: &str, iso: f64, aniso: f64) -> Option<ShieldingRow> {
    let in_range = (1..=MAX_QM_ATOMS).contains(&index)
        && iso.abs() <= MAX_ABS_PPM
        && aniso.abs() <= MAX_ABS_PPM;
    if !in_range {
        return None;
    }
    if symbol.eq_ignore_ascii_case("Bq") {
        return Some(ShieldingRow { index, entry: None });
    }
    let (symbol, _) = element(symbol)?;
    let entry = ShieldingEntry {
        atom_index: index,
        element: symbol.to_owned(),
        isotropic_ppm: iso,
        anisotropy_ppm: aniso,
    };
    Some(ShieldingRow { index, entry: Some(entry) })
}

fn ghost_warning(count: usize) -> Option<String> {
    (count > 0).then(|| format!("{count} ghost centers (Bq) were skipped"))
}

/// Coupling value (Hz) within the range accepted by the averaging.
fn parse_coupling(token: &str) -> Option<f64> {
    parse_number(token).filter(|j| j.abs() <= MAX_ABS_PPM)
}

/// Couplings keyed by ordered 1-based pair, holding `(total, Fermi contact)`.
type CouplingMap = BTreeMap<(usize, usize), (Option<f64>, Option<f64>)>;

/// Keeps the pairs with a total coupling. The Fermi-contact term alone is not a coupling constant, so
/// it never takes the place of a missing total.
fn collect_couplings(map: CouplingMap, warnings: &mut Vec<String>) -> Vec<SpinSpinCouplingEntry> {
    let incomplete = map.values().filter(|(total, _)| total.is_none()).count();
    if incomplete > 0 {
        warnings.push(format!(
            "{incomplete} couplings left out: only the Fermi-contact term was found, not the total J"
        ));
    }
    map.into_iter()
        .filter_map(|((atom_a, atom_b), (total, fermi_contact_hz))| {
            Some(SpinSpinCouplingEntry { atom_a, atom_b, j_hz: total?, fermi_contact_hz })
        })
        .collect()
}

/// Added when a later job step replaced the shieldings but printed no couplings of its own.
const STALE_COUPLINGS: &str = "couplings from an earlier job step were discarded: the step with the \
     last shielding table has none";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum OrcaSection {
    None,
    /// Between the table title and the `Nucleus Element ...` column header.
    ShieldingHeader,
    ShieldingRows,
    CouplingSummary,
}

/// Parses an ORCA 5 or 6 output file.
///
/// Reads the last `CHEMICAL SHIELDING SUMMARY (ppm)` table, the last `FINAL SINGLE POINT ENERGY`,
/// the last `Final Gibbs free energy`, and the spin-spin couplings. Couplings come from the
/// per-pair blocks (total and Fermi-contact `iso=` values, and isotopes). If a file only has the
/// `SUMMARY OF ISOTROPIC COUPLING CONSTANTS` matrix, its nonzero elements are used instead, because
/// ORCA prints `0.000` for pairs it did not compute. ORCA's 0-based nuclei become 1-based.
///
/// In a multi-step file, a new shielding table discards the couplings of earlier steps, and only the
/// last step decides [`ParsedQmConformer::terminated_normally`].
///
/// # Errors
/// Returns [`NmrDspError::InvalidParameter`] when the file is empty or larger than
/// [`MAX_QM_OUTPUT_BYTES`], contains neither shieldings nor an energy, or has a malformed or
/// truncated recognized table.
pub fn parse_orca_nmr_output(text: &str) -> Result<ParsedQmConformer, NmrDspError> {
    const PARAM: &str = "orca_output";
    check_output_size(PARAM, text)?;

    let mut out = ParsedQmConformer::empty(QmEngine::Orca);
    let mut section = OrcaSection::None;
    let mut rows: BTreeSet<usize> = BTreeSet::new();
    // Atoms of the current pair block in printed order.
    let mut pair: Option<(usize, usize)> = None;
    let mut pairs = CouplingMap::new();
    let mut summary = OrcaCouplingSummary::default();
    let mut stale_couplings = false;
    let mut converged = true;

    for (n, line) in text.lines().enumerate().map(|(i, line)| (i + 1, line)) {
        let trimmed = line.trim();
        match section {
            OrcaSection::None => {}
            OrcaSection::ShieldingHeader => {
                if trimmed.starts_with("Nucleus") {
                    section = OrcaSection::ShieldingRows;
                } else if !trimmed.is_empty() && !is_rule(trimmed) {
                    return Err(malformed(PARAM, n, "shielding table header", line));
                }
                continue;
            }
            OrcaSection::ShieldingRows => {
                if trimmed.is_empty() && !rows.is_empty() {
                    section = OrcaSection::None;
                } else if !trimmed.is_empty() && !is_rule(trimmed) {
                    let row = parse_orca_shielding_row(trimmed)
                        .filter(|row| rows.insert(row.index))
                        .ok_or_else(|| malformed(PARAM, n, "shielding row", line))?;
                    out.shieldings.extend(row.entry);
                }
                continue;
            }
            OrcaSection::CouplingSummary => {
                if trimmed.is_empty() || is_rule(trimmed) {
                    continue;
                }
                if trimmed.starts_with(|c: char| c.is_ascii_digit()) {
                    summary
                        .read_line(trimmed)
                        .ok_or_else(|| malformed(PARAM, n, "coupling summary row", line))?;
                    continue;
                }
                summary
                    .finish()
                    .ok_or_else(|| malformed(PARAM, n, "coupling summary (missing rows)", line))?;
                section = OrcaSection::None;
            }
        }

        // ORCA prints nothing else after its termination message, so further results belong to a new
        // step that has yet to finish. Matching whole lines and line starts skips the echoed input,
        // whose lines begin with `|`.
        if trimmed.starts_with("CHEMICAL SHIELDING SUMMARY") {
            // Every step prints its shieldings before its couplings.
            stale_couplings |= !pairs.is_empty() || !summary.values.is_empty();
            pairs.clear();
            summary = OrcaCouplingSummary::default();
            pair = None;
            rows.clear();
            out.shieldings.clear();
            out.isotopes.clear();
            out.terminated_normally = false;
            section = OrcaSection::ShieldingHeader;
        } else if trimmed.starts_with("NMR SPIN-SPIN COUPLING CONSTANTS") {
            pairs.clear();
            summary = OrcaCouplingSummary::default();
            pair = None;
            out.isotopes.clear();
            out.terminated_normally = false;
        } else if trimmed.starts_with("SUMMARY OF ISOTROPIC COUPLING CONSTANTS") {
            summary = OrcaCouplingSummary::default();
            pair = None;
            out.terminated_normally = false;
            section = OrcaSection::CouplingSummary;
        } else if trimmed.starts_with("NUCLEUS A =") {
            let atoms = parse_orca_pair(trimmed)
                .ok_or_else(|| malformed(PARAM, n, "coupling pair", line))?;
            pair = Some(atoms);
            out.terminated_normally = false;
        } else if let (Some((a, b)), true) = (pair, trimmed.contains("gnA =")) {
            for (atom, key) in [(a, "gnA"), (b, "gnB")] {
                if let Some(mass) = parse_orca_isotope(trimmed, key) {
                    out.isotopes.insert(atom, mass);
                }
            }
        } else if let (Some((a, b)), Some((_, iso))) = (pair, trimmed.split_once("iso=")) {
            let is_fermi_contact = trimmed.starts_with("ssFC") || trimmed.contains("](FC)");
            let is_total = trimmed.starts_with("Total") || trimmed.contains("](Total)");
            if is_fermi_contact || is_total {
                let value = parse_coupling(iso.trim())
                    .ok_or_else(|| malformed(PARAM, n, "coupling value", line))?;
                let entry = pairs.entry((a.min(b), a.max(b))).or_default();
                if is_total {
                    entry.0 = Some(value);
                    pair = None;
                } else {
                    entry.1 = Some(value);
                }
            }
        } else if let Some(rest) = trimmed.strip_prefix("FINAL SINGLE POINT ENERGY") {
            let energy = parse_orca_final_energy(rest);
            out.electronic_energy_hartree =
                Some(energy.ok_or_else(|| malformed(PARAM, n, "single-point energy", line))?);
            converged = !["not fully converged", "not converged"].iter().any(|r| rest.contains(r));
            out.terminated_normally = false;
        } else if let Some(rest) = trimmed.strip_prefix("Final Gibbs free energy") {
            let value = rest.trim_start_matches(|c: char| c == '.' || c.is_whitespace());
            out.gibbs_energy_hartree =
                Some(parse_energy(value).ok_or_else(|| malformed(PARAM, n, "Gibbs energy", line))?);
            out.terminated_normally = false;
        } else if let Some(rest) = trimmed.strip_prefix("Program Version") {
            out.program_version =
                rest.split_whitespace().next().map(|version| version.chars().take(80).collect());
            out.terminated_normally = false;
        } else if trimmed == "****ORCA TERMINATED NORMALLY****" {
            out.terminated_normally = true;
        } else if trimmed.starts_with("ORCA finished by error termination")
            || trimmed.starts_with("ORCA finished with error return")
            || (trimmed.starts_with('$') && trimmed.contains("JOB NUMBER"))
        {
            out.terminated_normally = false;
        }
    }

    if section == OrcaSection::ShieldingHeader
        || (section == OrcaSection::ShieldingRows && rows.is_empty())
    {
        return Err(invalid(PARAM, "shielding table has no rows"));
    }
    if section == OrcaSection::CouplingSummary {
        summary.finish().ok_or_else(|| invalid(PARAM, "coupling summary has missing rows"))?;
    }
    if !converged {
        out.warnings.push("the final SCF energy is not fully converged".to_owned());
    }
    out.warnings.extend(ghost_warning(rows.len() - out.shieldings.len()));
    out.shieldings.sort_by_key(|entry| entry.atom_index);
    let has_totals = pairs.values().any(|(total, _)| total.is_some());
    let map = if has_totals || summary.values.is_empty() { pairs } else { summary.values };
    if stale_couplings && map.is_empty() {
        out.warnings.push(STALE_COUPLINGS.to_owned());
    }
    out.couplings = collect_couplings(map, &mut out.warnings);
    out.finish(PARAM)
}

/// Energy after `FINAL SINGLE POINT ENERGY`. Some jobs add a remark such as
/// `(SCF not converged after 125 cycles)`, so text in parentheses is skipped and the last decimal
/// number counts.
fn parse_orca_final_energy(rest: &str) -> Option<f64> {
    let mut depth = 0_usize;
    let mut plain = String::with_capacity(rest.len());
    for c in rest.chars() {
        match c {
            '(' => depth += 1,
            ')' => depth = depth.saturating_sub(1),
            _ if depth == 0 => plain.push(c),
            _ => {}
        }
    }
    parse_energy(plain.split_whitespace().rev().find(|token| token.contains('.'))?)
}

/// A line made only of dashes and spaces.
fn is_rule(trimmed: &str) -> bool {
    trimmed.starts_with('-') && trimmed.bytes().all(|b| b == b'-' || b == b' ')
}

fn parse_orca_index(token: &str) -> Option<usize> {
    token.parse::<usize>().ok().filter(|index| *index < MAX_QM_ATOMS).map(|index| index + 1)
}

/// `0  C  173.878  13.507`
fn parse_orca_shielding_row(trimmed: &str) -> Option<ShieldingRow> {
    let mut tokens = trimmed.split_whitespace();
    let index = parse_orca_index(tokens.next()?)?;
    let symbol = tokens.next()?;
    let iso = parse_number(tokens.next()?)?;
    let aniso = parse_number(tokens.next()?)?;
    if tokens.next().is_some() {
        return None;
    }
    shielding_row(index, symbol, iso, aniso)
}

/// `NUCLEUS A = H    0 NUCLEUS B = H    3`, in printed order.
fn parse_orca_pair(trimmed: &str) -> Option<(usize, usize)> {
    let (a, b) = trimmed.strip_prefix("NUCLEUS A =")?.split_once("NUCLEUS B =")?;
    let index = |text: &str| {
        let digits = text.trim().trim_start_matches(|c: char| c.is_ascii_alphabetic());
        parse_orca_index(digits.trim())
    };
    let (a, b) = (index(a)?, index(b)?);
    (a != b).then_some((a, b))
}

/// Mass number before `gnA` or `gnB` in `(  1H  gnA =  5.586   13C  gnB =  1.405) r(AB) = 1.0851`.
fn parse_orca_isotope(trimmed: &str, key: &str) -> Option<u32> {
    let label = trimmed.split_once(key)?.0.split_whitespace().next_back()?;
    let label = label.trim_start_matches('(');
    label.trim_end_matches(|c: char| c.is_ascii_alphabetic()).parse().ok()
}

fn ordered_pair(a: usize, b: usize) -> Option<(usize, usize)> {
    (a != b).then(|| (a.min(b), a.max(b)))
}

/// The coupling matrix, printed as blocks of columns that all have the same rows.
#[derive(Debug, Default)]
struct OrcaCouplingSummary {
    columns: Vec<usize>,
    /// Rows read so far in the current block.
    rows: usize,
    /// Rows in every finished block.
    rows_per_block: Option<usize>,
    values: CouplingMap,
}

impl OrcaCouplingSummary {
    /// Reads either column labels (`0 H  3 H  7 H`) or a row (`3 H  6.128  0.000  1.545`).
    fn read_line(&mut self, trimmed: &str) -> Option<()> {
        const MAX_TOKENS: usize = 2 * MAX_QM_ATOMS;
        let tokens: Vec<&str> = trimmed.split_whitespace().take(MAX_TOKENS + 1).collect();
        if tokens.len() > MAX_TOKENS {
            return None;
        }
        if !tokens.get(2).is_some_and(|token| token.contains('.')) {
            self.finish_block()?;
            for label in tokens.chunks(2) {
                let [index, symbol] = label else { return None };
                element(symbol)?;
                self.columns.push(parse_orca_index(index)?);
            }
            return Some(());
        }
        let row = parse_orca_index(tokens[0])?;
        element(tokens[1])?;
        if tokens.len() - 2 != self.columns.len() {
            return None;
        }
        for (column, token) in self.columns.iter().zip(&tokens[2..]) {
            let value = parse_coupling(token)?;
            if *column < row && value != 0.0 {
                self.values.insert((*column, row), (Some(value), None));
            }
        }
        self.rows += 1;
        Some(())
    }

    /// Closes the current block, if any. `None` when it has fewer rows than the others or none.
    fn finish_block(&mut self) -> Option<()> {
        if self.columns.is_empty() {
            return Some(());
        }
        let complete = self.rows > 0 && *self.rows_per_block.get_or_insert(self.rows) == self.rows;
        self.columns.clear();
        self.rows = 0;
        complete.then_some(())
    }

    /// Closes the matrix. `None` when it is empty or its last block is incomplete.
    fn finish(&mut self) -> Option<()> {
        self.finish_block()?;
        self.rows_per_block.map(|_| ())
    }
}

/// Which lower-triangular Gaussian matrix is being read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum GaussianSection {
    None,
    Shielding,
    TotalCoupling,
    FermiContact,
}

/// Parses a Gaussian 16 (or 09) output file.
///
/// Reads the last GIAO shielding tensor table, the last `SCF Done:` energy, the last
/// `Sum of electronic and thermal Free Energies=`, and the last
/// `Total nuclear spin-spin coupling J (Hz):` and Fermi-contact `J (Hz)` matrices in Fortran `D`
/// notation. The reduced-coupling `K` matrices are ignored, and ghost centers (`Bq`) are skipped.
///
/// In a multi-step file, including the two internal steps of `NMR=Mixed`, a new shielding table
/// discards the couplings of earlier steps, and only the last step decides
/// [`ParsedQmConformer::terminated_normally`].
///
/// # Errors
/// Returns [`NmrDspError::InvalidParameter`] when the file is empty or larger than
/// [`MAX_QM_OUTPUT_BYTES`], contains neither shieldings nor an energy, or has a malformed or
/// incomplete shielding table or coupling matrix.
pub fn parse_gaussian_nmr_output(text: &str) -> Result<ParsedQmConformer, NmrDspError> {
    const PARAM: &str = "gaussian_output";
    check_output_size(PARAM, text)?;

    let mut out = ParsedQmConformer::empty(QmEngine::Gaussian);
    let mut section = GaussianSection::None;
    // Rows of the current shielding table, including ghost centers.
    let mut rows = 0;
    let mut ghosts: BTreeSet<usize> = BTreeSet::new();
    let mut total: Option<LowerTriangle> = None;
    let mut fermi_contact: Option<LowerTriangle> = None;
    let mut stale_couplings = false;
    // Isotopes and method of the current step.
    let mut isotopes: BTreeMap<usize, u32> = BTreeMap::new();
    let mut scf_method: Option<String> = None;

    for (n, line) in text.lines().enumerate().map(|(i, line)| (i + 1, line)) {
        let trimmed = line.trim();
        let consumed = match section {
            GaussianSection::None => false,
            GaussianSection::Shielding => {
                if trimmed.contains("Isotropic") {
                    // Every center is listed, so indices must run 1, 2, 3, ...
                    let row = parse_gaussian_shielding_row(trimmed)
                        .filter(|row| row.index == rows + 1)
                        .ok_or_else(|| malformed(PARAM, n, "shielding row", line))?;
                    rows = row.index;
                    if row.entry.is_none() {
                        ghosts.insert(row.index);
                    }
                    out.shieldings.extend(row.entry);
                    true
                } else {
                    rows > 0 && is_tensor_detail(trimmed)
                }
            }
            GaussianSection::TotalCoupling => {
                read_gaussian_matrix(&mut total, trimmed, PARAM, n, line)?
            }
            GaussianSection::FermiContact => {
                read_gaussian_matrix(&mut fermi_contact, trimmed, PARAM, n, line)?
            }
        };
        if consumed {
            continue;
        }
        if section == GaussianSection::Shielding && rows == 0 {
            return Err(malformed(PARAM, n, "shielding table (no rows)", line));
        }
        section = GaussianSection::None;

        // Gaussian prints nothing else after its termination message, so further results belong to a
        // new step that has yet to finish.
        if trimmed.ends_with("Magnetic shielding tensor (ppm):") {
            // Every step prints its shieldings before its couplings.
            stale_couplings |= total.is_some() || fermi_contact.is_some();
            total = None;
            fermi_contact = None;
            rows = 0;
            ghosts.clear();
            out.shieldings.clear();
            out.isotopes.clear();
            out.scf_method.clone_from(&scf_method);
            out.terminated_normally = false;
            section = GaussianSection::Shielding;
        } else if trimmed.starts_with("Total nuclear spin-spin coupling J (Hz):") {
            total = Some(LowerTriangle::default());
            out.isotopes.clone_from(&isotopes);
            out.terminated_normally = false;
            section = GaussianSection::TotalCoupling;
        } else if trimmed.starts_with("Fermi Contact (FC) contribution to J (Hz):") {
            fermi_contact = Some(LowerTriangle::default());
            out.terminated_normally = false;
            section = GaussianSection::FermiContact;
        } else if let Some(rest) = trimmed.strip_prefix("SCF Done:") {
            let (method, value) = rest
                .split_once('=')
                .and_then(|(method, value)| Some((method, parse_energy(value)?)))
                .ok_or_else(|| malformed(PARAM, n, "SCF energy", line))?;
            out.electronic_energy_hartree = Some(value);
            let method = method.trim().strip_prefix("E(").and_then(|m| m.strip_suffix(')'));
            scf_method = method.map(|m| m.chars().take(80).collect());
            out.terminated_normally = false;
        } else if let Some(value) =
            after_key(trimmed, "Sum of electronic and thermal Free Energies")
        {
            out.gibbs_energy_hartree = Some(
                parse_energy(value)
                    .ok_or_else(|| malformed(PARAM, n, "thermal free energy", line))?,
            );
        } else if trimmed.starts_with("Isotopes and Nuclear Properties") {
            isotopes.clear();
        } else if let Some(masses) = trimmed.strip_prefix("IAtWgt=") {
            for token in masses.split_whitespace().take(MAX_QM_ATOMS - isotopes.len()) {
                let mass = token.parse().map_err(|_| malformed(PARAM, n, "isotope row", line))?;
                isotopes.insert(isotopes.len() + 1, mass);
            }
        } else if trimmed.starts_with("Gaussian ") && trimmed.contains("Revision") {
            out.program_version = Some(trimmed.trim_end_matches(',').chars().take(80).collect());
        } else if trimmed.starts_with("Normal termination of Gaussian") {
            out.terminated_normally = true;
        } else if trimmed.starts_with("Error termination")
            // A job of a `--Link1--` file, or an internal step of one route such as `NMR=Mixed`.
            || trimmed.starts_with("Entering Link 1 ")
            || trimmed.starts_with("Link1:")
        {
            out.terminated_normally = false;
        } else if rows > 0
            && trimmed.contains("Isotropic =")
            && parse_gaussian_shielding_row(trimmed).is_some()
        {
            // The table was interrupted by a line this parser does not know.
            return Err(malformed(PARAM, n, "shielding table (row after its end)", line));
        }
    }

    let empty_matrix = match section {
        GaussianSection::Shielding if rows == 0 => {
            return Err(invalid(PARAM, "shielding table has no rows"));
        }
        GaussianSection::TotalCoupling => total.as_ref().is_some_and(|m| m.size == 0),
        GaussianSection::FermiContact => fermi_contact.as_ref().is_some_and(|m| m.size == 0),
        _ => false,
    };
    if empty_matrix {
        return Err(invalid(PARAM, "coupling matrix has no rows"));
    }
    for (matrix, what) in [(&total, "total"), (&fermi_contact, "Fermi-contact")] {
        let Some(matrix) = matrix else { continue };
        if !matrix.is_complete() {
            return Err(invalid(PARAM, format!("incomplete {what} coupling matrix")));
        }
        if rows > 0 && matrix.size != rows {
            let reason = format!("{what} coupling matrix does not match the number of shieldings");
            return Err(invalid(PARAM, reason));
        }
    }
    let is_atom = |((a, b), _): &((usize, usize), f64)| !ghosts.contains(a) && !ghosts.contains(b);
    let mut map = CouplingMap::new();
    for (pair, value) in total.iter().flat_map(LowerTriangle::off_diagonal).filter(is_atom) {
        map.entry(pair).or_default().0 = Some(value);
    }
    for (pair, value) in fermi_contact.iter().flat_map(LowerTriangle::off_diagonal).filter(is_atom)
    {
        map.entry(pair).or_default().1 = Some(value);
    }
    out.warnings.extend(ghost_warning(ghosts.len()));
    if stale_couplings && total.is_none() {
        out.warnings.push(STALE_COUPLINGS.to_owned());
    }
    out.couplings = collect_couplings(map, &mut out.warnings);
    out.finish(PARAM)
}

/// Offers one line to a coupling matrix. `false` means that the matrix has ended.
fn read_gaussian_matrix(
    matrix: &mut Option<LowerTriangle>,
    trimmed: &str,
    param: &'static str,
    line_number: usize,
    line: &str,
) -> Result<bool, NmrDspError> {
    let matrix = matrix.get_or_insert_default();
    match matrix.read_line(trimmed) {
        Some(false) if matrix.size == 0 => {
            Err(malformed(param, line_number, "coupling matrix (no rows)", line))
        }
        Some(consumed) => Ok(consumed),
        None => Err(malformed(param, line_number, "coupling matrix row", line)),
    }
}

/// Tensor components, eigenvalues, and eigenvectors printed between the rows of a shielding table.
fn is_tensor_detail(trimmed: &str) -> bool {
    const LABELS: [&str; 5] = ["XX=", "XY=", "XZ=", "Eigenvalues", "Eigenvectors"];
    // `NMR=PrintEigenvectors` adds bare rows of numbers, with or without an index such as `(1)`.
    let is_number = |token: &str| parse_number(token.trim_matches(['(', ')', ':'])).is_some();
    LABELS.iter().any(|label| trimmed.starts_with(label))
        || (trimmed.contains('.') && trimmed.split_whitespace().all(is_number))
}

/// `1  C    Isotropic =   114.0880   Anisotropy =   147.6438`
fn parse_gaussian_shielding_row(trimmed: &str) -> Option<ShieldingRow> {
    let mut label = trimmed.split_whitespace();
    let index = label.next()?.parse().ok()?;
    let symbol = label.next()?;
    let value = |key| parse_number(after_key(trimmed, key)?.split_whitespace().next()?);
    shielding_row(index, symbol, value("Isotropic")?, value("Anisotropy")?)
}

/// Lower-triangular matrix printed by Gaussian in blocks of (usually) five columns.
#[derive(Debug, Default)]
struct LowerTriangle {
    first_column: usize,
    block_width: usize,
    last_column: usize,
    size: usize,
    values: BTreeMap<(usize, usize), f64>,
}

impl LowerTriangle {
    /// Consumes one line. `Some(false)` means the matrix has ended; `None` means malformed.
    fn read_line(&mut self, trimmed: &str) -> Option<bool> {
        // A row holds its index and at most one value per atom.
        const MAX_TOKENS: usize = MAX_QM_ATOMS + 1;
        let tokens: Vec<&str> = trimmed.split_whitespace().take(MAX_TOKENS + 1).collect();
        let Some(first) = tokens.first().and_then(|token| token.parse::<usize>().ok()) else {
            return Some(false);
        };
        if !(1..=MAX_QM_ATOMS).contains(&first) || tokens.len() > MAX_TOKENS {
            return None;
        }
        let integers: Option<Vec<usize>> = tokens.iter().map(|t| t.parse().ok()).collect();
        if let Some(columns) = integers {
            let contiguous = columns.iter().zip(self.last_column + 1..).all(|(c, want)| *c == want);
            if !contiguous {
                return None;
            }
            self.first_column = first;
            self.block_width = columns.len();
            self.last_column += columns.len();
            return Some(true);
        }
        let expected = (first + 1).checked_sub(self.first_column)?.min(self.block_width);
        if expected == 0 || tokens.len() - 1 != expected {
            return None;
        }
        for (column, token) in (self.first_column..).zip(&tokens[1..]) {
            self.values.insert((column, first), parse_coupling(token)?);
        }
        self.size = self.size.max(first);
        Some(true)
    }

    fn is_complete(&self) -> bool {
        self.values.len() == self.size * (self.size + 1) / 2 && self.last_column == self.size
    }

    fn off_diagonal(&self) -> impl Iterator<Item = ((usize, usize), f64)> + '_ {
        self.values.iter().filter(|((c, r), _)| c != r).map(|(pair, value)| (*pair, *value))
    }
}

/// Parses a multi-frame `.xyz` ensemble written by xTB or CREST.
///
/// The comment line of each frame may hold `energy: <Eh>` (xTB) or start with the bare energy
/// (CREST). When every frame has an energy, [`ParsedQmConformer::relative_energy_kcal_mol`] is set
/// relative to the most stable frame.
///
/// # Errors
/// Returns [`NmrDspError::InvalidParameter`] when the file is empty or larger than
/// [`MAX_QM_OUTPUT_BYTES`], a frame is truncated or malformed, an energy is not a finite number,
/// frames list different atoms, only some frames have an energy, or the atom or conformer limit is
/// exceeded.
pub fn parse_xtb_ensemble_xyz(text: &str) -> Result<Vec<ParsedQmConformer>, NmrDspError> {
    const PARAM: &str = "xyz_ensemble";
    check_output_size(PARAM, text)?;

    let mut frames: Vec<ParsedQmConformer> = Vec::new();
    let mut lines = text.lines().enumerate().map(|(i, line)| (i + 1, line));
    while let Some((n, line)) = lines.next() {
        if line.trim().is_empty() {
            continue;
        }
        if frames.len() == MAX_QM_CONFORMERS {
            return Err(invalid(PARAM, format!("more than {MAX_QM_CONFORMERS} conformers")));
        }
        let atoms = line
            .trim()
            .parse::<usize>()
            .ok()
            .filter(|count| (1..=MAX_QM_ATOMS).contains(count))
            .ok_or_else(|| malformed(PARAM, n, "atom count", line))?;
        let truncated = || invalid(PARAM, format!("frame starting at line {n} is truncated"));
        let (comment_number, comment) = lines.next().ok_or_else(truncated)?;

        let mut frame = ParsedQmConformer::empty(QmEngine::XtbCrest);
        frame.label = format!("conf{:03}", frames.len() + 1);
        frame.terminated_normally = true;
        frame.electronic_energy_hartree = parse_xyz_energy(comment)
            .map_err(|()| malformed(PARAM, comment_number, "energy", comment))?;
        for _ in 0..atoms {
            let (row, line) = lines.next().ok_or_else(truncated)?;
            let (symbol, position) =
                parse_xyz_atom(line).ok_or_else(|| malformed(PARAM, row, "atom row", line))?;
            frame.elements.push(symbol.to_owned());
            frame.coordinates_angstrom.push(position);
        }
        if frames.first().is_some_and(|first| first.elements != frame.elements) {
            let reason = format!("frame starting at line {n} lists different atoms than the first");
            return Err(invalid(PARAM, reason));
        }
        frames.push(frame);
    }

    let energies: Vec<f64> = frames.iter().filter_map(|f| f.electronic_energy_hartree).collect();
    if energies.is_empty() {
        for frame in &mut frames {
            frame.warnings.push("no energy in the comment line".to_owned());
        }
    } else if energies.len() == frames.len() {
        let lowest = energies.iter().copied().fold(f64::INFINITY, f64::min);
        for (frame, energy) in frames.iter_mut().zip(energies) {
            frame.relative_energy_kcal_mol = Some((energy - lowest) * HARTREE_TO_KCAL_MOL);
        }
    } else {
        let reason = format!("only {} of {} frames have an energy", energies.len(), frames.len());
        return Err(invalid(PARAM, reason));
    }
    Ok(frames)
}

/// Energy in a comment line: `energy: <Eh>` or `energy = <Eh>` (xTB) anywhere, or the bare total energy
/// first (CREST). `Ok(None)` means that the line has none, `Err` that its value is unusable.
fn parse_xyz_energy(comment: &str) -> Result<Option<f64>, ()> {
    let lower = comment.to_ascii_lowercase();
    let labelled =
        lower.split("energy").skip(1).find_map(|after| after.trim_start().strip_prefix([':', '=']));
    if let Some(value) = labelled {
        return parse_energy(value).map(Some).ok_or(());
    }
    // A bare total energy is always negative.
    let bare = lower.split_whitespace().next().filter(|first| {
        first.contains('.')
            && first.strip_prefix('-').is_some_and(|v| v.starts_with(|c: char| c.is_ascii_digit()))
    });
    bare.map(|value| parse_energy(value).ok_or(())).transpose()
}

fn parse_xyz_atom(line: &str) -> Option<(&'static str, [f64; 3])> {
    let mut tokens = line.split_whitespace();
    let (symbol, _) = element(tokens.next()?)?;
    let mut position = [0.0; 3];
    for value in &mut position {
        *value = parse_number(tokens.next()?).filter(|v| v.abs() <= MAX_ABS_COORDINATE)?;
    }
    Some((symbol, position))
}

// ---------------------------------------------------------------------------------------------
// Shielding to shift
// ---------------------------------------------------------------------------------------------

/// Where a shielding-to-shift conversion comes from, most to least reliable for its preset.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ScalingProvenance {
    /// Linear fit published for exactly this functional, basis, and solvent model.
    PublishedFit,
    /// Supplied by the caller.
    UserSupplied,
    /// Published fit for a different but similar level. Expect a systematic offset.
    NearestLevelTransfer,
    /// `sigma_ref - sigma_iso` with the experimental absolute shielding of the reference compound
    /// instead of a value computed at the same level. The offset can reach tens of ppm.
    AbsoluteShieldingScale,
}

/// Conversion from isotropic shielding to chemical shift,
/// `delta = (intercept - sigma_iso) / (-slope)` with `slope < 0`.
///
/// Plain referencing, `delta = sigma_ref - sigma_iso`, is the special case `slope = -1`,
/// `intercept = sigma_ref`; see [`LinearScalingParams::from_reference`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LinearScalingParams {
    /// Nucleus.
    pub nucleus: QmNucleus,
    /// Slope of computed shielding against experimental shift (negative).
    pub slope: f64,
    /// Shielding at 0 ppm.
    pub intercept: f64,
    /// Compound at 0 ppm.
    pub reference_compound: String,
    /// Reliability class.
    pub provenance: ScalingProvenance,
    /// Citation or description.
    pub source: String,
}

impl LinearScalingParams {
    /// Reference-compound mode, `delta = sigma_ref - sigma_iso`. `sigma_ref_ppm` should be computed
    /// at the same level of theory as the sample.
    #[must_use]
    pub fn from_reference(
        nucleus: QmNucleus,
        sigma_ref_ppm: f64,
        reference_compound: impl Into<String>,
    ) -> Self {
        Self {
            nucleus,
            slope: -1.0,
            intercept: sigma_ref_ppm,
            reference_compound: reference_compound.into(),
            provenance: ScalingProvenance::UserSupplied,
            source: "user-supplied reference shielding".to_owned(),
        }
    }

    /// Chemical shift (ppm) for an isotropic shielding (ppm).
    #[must_use]
    pub fn shift_ppm(&self, sigma_iso_ppm: f64) -> f64 {
        (self.intercept - sigma_iso_ppm) / -self.slope
    }

    fn validate(&self) -> Result<(), NmrDspError> {
        check_finite("scaling.intercept", self.intercept, MAX_ABS_PPM)?;
        // Published slopes lie near -1; anything far away is a sign or unit mistake.
        if !(-2.0..=-0.5).contains(&self.slope) {
            let reason = format!("{} slope {} is outside -2.0..=-0.5", self.nucleus, self.slope);
            return Err(invalid("scaling.slope", reason));
        }
        Ok(())
    }
}

/// `Xi` ratio (%) of liquid nitromethane, *Molecules* 2024, 29, 2617, Table 1.
const XI_15N_NITROMETHANE: f64 = 10.136_767;

/// Shift of nitromethane on the liquid-ammonia scale used by this crate (about 380.4 ppm).
fn nitromethane_on_ammonia_scale_ppm() -> f64 {
    (XI_15N_NITROMETHANE / IUPAC_XI_15N - 1.0) * 1.0e6
}

/// Built-in shielding-to-shift conversion for a preset and nucleus.
///
/// Check [`LinearScalingParams::provenance`]: only [`ScalingProvenance::PublishedFit`] was fitted at
/// the preset's own level.
///
/// # Errors
/// Returns [`NmrDspError::InvalidParameter`] for `1H` or `13C` with
/// [`DftFunctionalPreset::Custom`], which has no published fit.
pub fn scaling_params_for_preset(
    preset: DftFunctionalPreset,
    nucleus: QmNucleus,
) -> Result<LinearScalingParams, NmrDspError> {
    use DftFunctionalPreset as P;
    use QmNucleus as N;
    use ScalingProvenance::{AbsoluteShieldingScale, NearestLevelTransfer, PublishedFit};

    let is_mpw1pw91 = matches!(
        preset,
        P::Mpw1pw91_6311g2dp_Chcl3 | P::Mpw1pw91_6311g2dp_Dmso | P::Mpw1pw91_6311g2dp_Gas
    );
    let (slope, intercept, provenance, source) = match (nucleus, preset) {
        (N::H1 | N::C13, P::Custom) => {
            return Err(invalid(
                "scaling",
                format!("no built-in {nucleus} scaling for a custom level; supply an override"),
            ));
        }
        (N::H1, P::Mpw1pw91_6311g2dp_Chcl3) => {
            (-1.0936, 31.8018, PublishedFit, "CHESHIRE table 1b (SMD chloroform)")
        }
        (N::C13, P::Mpw1pw91_6311g2dp_Chcl3) => {
            (-1.0533, 186.5242, PublishedFit, "CHESHIRE table 1b (SMD chloroform)")
        }
        (N::H1, P::Mpw1pw91_6311g2dp_Dmso) => {
            (-1.0580, 31.7217, PublishedFit, "CHESHIRE table 5 (default PCM, DMSO)")
        }
        (N::C13, P::Mpw1pw91_6311g2dp_Dmso) => {
            (-1.0496, 186.2534, PublishedFit, "CHESHIRE table 5 (default PCM, DMSO)")
        }
        (N::H1, P::Mpw1pw91_6311g2dp_Gas) => {
            (-1.0734, 31.8996, PublishedFit, "CHESHIRE table 1a (gas phase)")
        }
        (N::C13, P::Mpw1pw91_6311g2dp_Gas) => {
            (-1.0306, 185.4855, PublishedFit, "CHESHIRE table 1a (gas phase)")
        }
        (N::H1, P::B3lyp_6311g2dp_Chcl3) => {
            (-1.0784, 31.8723, PublishedFit, "CHESHIRE table 1b (SMD chloroform)")
        }
        (N::C13, P::B3lyp_6311g2dp_Chcl3) => {
            (-1.0537, 181.7815, PublishedFit, "CHESHIRE table 1b (SMD chloroform)")
        }
        (N::H1, P::Wb97xd_Def2Tzvp_Chcl3) => {
            (-1.0988, 32.0004, PublishedFit, "CHESHIRE table 7 (SMD chloroform)")
        }
        (N::C13, P::Wb97xd_Def2Tzvp_Chcl3) => {
            (-1.0632, 187.2337, PublishedFit, "CHESHIRE table 7 (SMD chloroform)")
        }
        (N::H1, P::Wb97xd_Def2Tzvp_Dmso) => (
            -1.0988,
            32.0004,
            NearestLevelTransfer,
            "CHESHIRE table 7, wB97XD/Def2TZVP fitted in SMD chloroform, not DMSO",
        ),
        (N::C13, P::Wb97xd_Def2Tzvp_Dmso) => (
            -1.0632,
            187.2337,
            NearestLevelTransfer,
            "CHESHIRE table 7, wB97XD/Def2TZVP fitted in SMD chloroform, not DMSO",
        ),
        (N::H1, P::Pbe0_Pcsseg2_Chcl3) => (
            -1.0958,
            31.7532,
            NearestLevelTransfer,
            "CHESHIRE table 1b, PBE0/6-311+G(2d,p); no pcSseg-2 fit is published there",
        ),
        (N::C13, P::Pbe0_Pcsseg2_Chcl3) => (
            -1.0533,
            187.3123,
            NearestLevelTransfer,
            "CHESHIRE table 1b, PBE0/6-311+G(2d,p); no pcSseg-2 fit is published there",
        ),
        (N::N15, P::Mpw1pw91_6311g2dp_Chcl3) => {
            (-1.0180, -152.60, PublishedFit, "CHESHIRE table 11a (SMD chloroform)")
        }
        (N::N15, P::Mpw1pw91_6311g2dp_Gas) => (
            -1.0180,
            -152.60,
            NearestLevelTransfer,
            "CHESHIRE table 11a, fitted in SMD chloroform instead of the gas phase",
        ),
        (N::N15, P::Mpw1pw91_6311g2dp_Dmso) => (
            -0.9981,
            -145.37,
            NearestLevelTransfer,
            "CHESHIRE table 11b, fitted with SMD instead of PCM DMSO",
        ),
        (N::N15, P::Pbe0_Pcsseg2_Chcl3) => {
            (-1.0216, -150.45, NearestLevelTransfer, "CHESHIRE table 11a, PBE0/6-311+G(2d,p)")
        }
        (N::B11, P::Pbe0_Pcsseg2_Chcl3) => (
            -1.0959,
            106.32,
            NearestLevelTransfer,
            "CHESHIRE table 10a, PBE0/6-311+G(2d,p) in SMD THF",
        ),
        (N::B11, _) => (
            -1.0869,
            106.19,
            NearestLevelTransfer,
            if is_mpw1pw91 {
                "CHESHIRE table 10a, mPW1PW91/6-311+G(2d,p) in SMD THF"
            } else {
                "CHESHIRE table 10a, mPW1PW91/6-311+G(2d,p) in SMD THF (different functional)"
            },
        ),
        (N::N15, _) => (-1.0, -135.8, AbsoluteShieldingScale, MOLECULES_2024),
        (N::F19, _) => (-1.0, 188.7, AbsoluteShieldingScale, MOLECULES_2024),
        (N::P31, _) => (-1.0, 328.35, AbsoluteShieldingScale, MOLECULES_2024),
        (N::Si29, _) => (-1.0, 379.0, AbsoluteShieldingScale, MOLECULES_2024),
    };
    let reference_compound = match nucleus {
        N::H1 | N::C13 | N::Si29 => "TMS",
        N::N15 => "liquid NH3",
        N::F19 => "CFCl3",
        N::P31 => "85% H3PO4",
        N::B11 => "BF3-OEt2",
    };
    // The nitrogen sources use nitromethane; move 0 ppm to liquid ammonia.
    let intercept = if nucleus == N::N15 {
        intercept - slope * nitromethane_on_ammonia_scale_ppm()
    } else {
        intercept
    };
    Ok(LinearScalingParams {
        nucleus,
        slope,
        intercept,
        reference_compound: reference_compound.to_owned(),
        provenance,
        source: source.to_owned(),
    })
}

const MOLECULES_2024: &str =
    "experimental absolute shielding of the reference, doi:10.3390/molecules29112617 table 1";

// ---------------------------------------------------------------------------------------------
// Boltzmann averaging
// ---------------------------------------------------------------------------------------------

/// Energy used for conformer weights.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum EnergySource {
    /// Gibbs energies if every conformer has one, otherwise electronic energies for all of them.
    /// The two are never mixed.
    #[default]
    Auto,
    /// Gibbs free energies only.
    Gibbs,
    /// Electronic energies only.
    Electronic,
}

/// Measured shift assigned to an atom.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct ExperimentalShift {
    /// 1-based atom index. For a symmetry group, assigning one member is enough.
    pub atom_index: usize,
    /// Experimental shift (ppm).
    pub shift_ppm: f64,
}

/// Options for [`compute_boltzmann_dft_nmr`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct BoltzmannNmrOptions {
    /// Level at which the shieldings were computed; selects the built-in scaling.
    pub preset: DftFunctionalPreset,
    /// Boltzmann temperature (K).
    pub temperature_k: f64,
    /// Drop conformers further than this above the most stable one (kcal/mol).
    pub max_rel_energy_kcal_mol: Option<f64>,
    /// Energy used for the weights.
    pub energy_source: EnergySource,
    /// Groups of 1-based atom indices that share one shift, such as the three protons of a rotating
    /// methyl group or the two ortho protons of a para-substituted ring. Sharing a shift does not
    /// make nuclei magnetically equivalent; see [`BoltzmannCoupling`] for how couplings are treated.
    pub symmetry_groups: Vec<Vec<usize>>,
    /// Nuclei to report; empty means every supported nucleus in the molecule.
    pub nuclei: Vec<QmNucleus>,
    /// Conversions that replace the built-in ones, at most one per nucleus.
    pub scaling_overrides: Vec<LinearScalingParams>,
    /// Experimental shifts for error statistics.
    pub experimental_shifts: Vec<ExperimentalShift>,
}

impl Default for BoltzmannNmrOptions {
    fn default() -> Self {
        Self {
            preset: DftFunctionalPreset::default(),
            temperature_k: DEFAULT_TEMPERATURE_K,
            max_rel_energy_kcal_mol: None,
            energy_source: EnergySource::Auto,
            symmetry_groups: Vec::new(),
            nuclei: Vec::new(),
            scaling_overrides: Vec::new(),
            experimental_shifts: Vec::new(),
        }
    }
}

/// Population of one conformer.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ConformerPopulation {
    /// Conformer label.
    pub label: String,
    /// Energy used for the weight (Hartree); `None` only for a single conformer without energy.
    pub energy_hartree: Option<f64>,
    /// Energy above the most stable conformer (kcal/mol).
    pub relative_energy_kcal_mol: f64,
    /// Boltzmann weight; `0.0` when pruned. Weights sum to 1.
    pub weight: f64,
    /// Whether the conformer passed the energy window.
    pub retained: bool,
}

/// Boltzmann-averaged shielding and shift of one atom.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AtomBoltzmannShift {
    /// 1-based atom index.
    pub atom_index: usize,
    /// Element symbol.
    pub element: String,
    /// Nucleus.
    pub nucleus: QmNucleus,
    /// Smallest atom index of the atom's symmetry group (its own index when ungrouped).
    pub equivalence_class: usize,
    /// Averaged isotropic shielding (ppm). Use this, not `shift_ppm`, as DP4+ input.
    pub sigma_iso_ppm: f64,
    /// Scaled or referenced chemical shift (ppm).
    pub shift_ppm: f64,
    /// Experimental shift assigned to the atom's symmetry group (ppm).
    pub experimental_ppm: Option<f64>,
    /// `shift_ppm - experimental_ppm`.
    pub error_ppm: Option<f64>,
}

/// Averaged coupling between two symmetry-distinct positions.
///
/// Atoms of one class can couple differently to the same partner: in a para-substituted ring, an
/// ortho proton has about 8 Hz to one meta proton and 0.4 Hz to the other (an `AA'BB'` system), and
/// neither splits by the 4.2 Hz mean. Couplings are averaged only where the nuclei are magnetically
/// equivalent, that is, within rotating `CH3` and `CF3` groups (recognized by their geminal
/// couplings) or when either class is a single atom or rotor. Otherwise the distinct values are kept
/// in `splittings_a_hz` and `splittings_b_hz`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BoltzmannCoupling {
    /// Equivalence class of the first position.
    pub class_a: usize,
    /// Nucleus at the first position.
    pub nucleus_a: QmNucleus,
    /// Number of atoms in the first class.
    pub count_a: usize,
    /// Equivalence class of the second position.
    pub class_b: usize,
    /// Nucleus at the second position.
    pub nucleus_b: QmNucleus,
    /// Number of atoms in the second class.
    pub count_b: usize,
    /// Coupling averaged over conformers and over all atom pairs between the classes (Hz). It is the
    /// observable splitting only when `splittings_a_hz` and `splittings_b_hz` are empty.
    pub j_hz: f64,
    /// Distinct couplings of one atom of the first class to the second class, largest first, as
    /// `(J in Hz, number of partners)`. Empty when the classes are magnetically equivalent.
    #[serde(default)]
    pub splittings_a_hz: Vec<(f64, usize)>,
    /// The same for one atom of the second class.
    #[serde(default)]
    pub splittings_b_hz: Vec<(f64, usize)>,
}

/// Agreement with experiment for one nucleus. Each symmetry group counts once.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NucleusErrorStats {
    /// Nucleus.
    pub nucleus: QmNucleus,
    /// Number of assigned signals.
    pub count: usize,
    /// Mean absolute error (ppm).
    pub mae_ppm: f64,
    /// Root-mean-square deviation (ppm).
    pub rmsd_ppm: f64,
    /// Largest absolute error (ppm).
    pub max_abs_err_ppm: f64,
    /// Mean absolute error after removing the linear trend of computed against experimental shifts.
    /// `None` with fewer than three signals, without spread in the experimental shifts, or when the
    /// computed shifts do not increase with the experimental ones.
    pub corrected_mae_ppm: Option<f64>,
    /// Slope of that linear trend.
    pub fit_slope: Option<f64>,
    /// Intercept of that linear trend (ppm).
    pub fit_intercept_ppm: Option<f64>,
}

/// Result of [`compute_boltzmann_dft_nmr`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BoltzmannDftNmrReport {
    /// Level of theory.
    pub preset: DftFunctionalPreset,
    /// Boltzmann temperature (K).
    pub temperature_k: f64,
    /// Energy actually used; `None` for a single conformer without energy.
    pub energy_source: Option<EnergySource>,
    /// Conformer populations in input order.
    pub conformers: Vec<ConformerPopulation>,
    /// Averaged shifts in atom order.
    pub shifts: Vec<AtomBoltzmannShift>,
    /// Averaged couplings between different equivalence classes.
    pub couplings: Vec<BoltzmannCoupling>,
    /// Conversions applied, one per nucleus.
    pub scaling: Vec<LinearScalingParams>,
    /// Agreement with experiment, one entry per nucleus with assigned shifts.
    pub error_stats: Vec<NucleusErrorStats>,
    /// Issues that affect how far the result can be trusted.
    pub warnings: Vec<String>,
}

/// Averages shieldings and couplings over a conformer ensemble and converts them to shifts.
///
/// Weights are `exp(-dE / RT) / sum`, evaluated in log space relative to the most stable conformer.
///
/// # Errors
/// Returns [`NmrDspError::InvalidParameter`] when conformers list different atoms, energies are
/// missing or mixed, the temperature or energy window is out of range, or symmetry groups,
/// overrides, or experimental shifts are inconsistent with the molecule.
pub fn compute_boltzmann_dft_nmr(
    conformers: &[ParsedQmConformer],
    options: &BoltzmannNmrOptions,
) -> Result<BoltzmannDftNmrReport, NmrDspError> {
    if conformers.is_empty() || conformers.len() > MAX_QM_CONFORMERS {
        let reason = format!("{} conformers; expected 1..={MAX_QM_CONFORMERS}", conformers.len());
        return Err(invalid("conformers", reason));
    }
    if !TEMPERATURE_RANGE_K.contains(&options.temperature_k) {
        let reason = format!("{} K is outside 50..=1000 K", options.temperature_k);
        return Err(invalid("temperature_k", reason));
    }
    if options.max_rel_energy_kcal_mol.is_some_and(|w| !w.is_finite() || w < 0.0) {
        return Err(invalid("max_rel_energy_kcal_mol", "must be finite and non-negative"));
    }

    let mut warnings = Vec::new();
    let atoms = common_atoms(conformers)?;
    let (energy_source, populations) = populations(conformers, options, &mut warnings)?;
    let classes = EquivalenceClasses::new(&atoms, &options.symmetry_groups)?;

    // Conformer-averaged shielding per atom, then averaged over each symmetry group.
    let mut sigma: BTreeMap<usize, f64> = BTreeMap::new();
    for (conformer, population) in conformers.iter().zip(&populations) {
        for entry in &conformer.shieldings {
            *sigma.entry(classes.of(entry.atom_index)).or_default() +=
                population.weight * entry.isotropic_ppm;
        }
    }
    for (class, sum) in &mut sigma {
        *sum /= classes.size(*class) as f64;
    }

    let wanted = |n: &QmNucleus| options.nuclei.is_empty() || options.nuclei.contains(n);
    let nuclei: BTreeSet<QmNucleus> =
        atoms.values().filter_map(|e| QmNucleus::from_element(e)).filter(wanted).collect();
    if nuclei.is_empty() {
        return Err(invalid("nuclei", "none of the requested nuclei have shieldings"));
    }
    let from_orca = conformers.iter().any(|c| c.engine == QmEngine::Orca);
    let scaling = resolve_scaling(&nuclei, options, from_orca, &mut warnings)?;
    if scaling.values().any(|p| p.provenance != ScalingProvenance::UserSupplied) {
        warnings.extend(functional_mismatch(conformers, options.preset));
        warnings.extend(heavy_atom_warnings(atoms.values().map(String::as_str)));
    }
    let experimental = experimental_by_class(&options.experimental_shifts, &classes)?;

    let mut shifts = Vec::new();
    for (&atom_index, symbol) in &atoms {
        let Some(params) = QmNucleus::from_element(symbol).and_then(|n| scaling.get(&n)) else {
            continue;
        };
        let equivalence_class = classes.of(atom_index);
        let sigma_iso_ppm = sigma[&equivalence_class];
        let shift_ppm = params.shift_ppm(sigma_iso_ppm);
        let experimental_ppm = experimental.get(&equivalence_class).copied();
        shifts.push(AtomBoltzmannShift {
            atom_index,
            element: symbol.clone(),
            nucleus: params.nucleus,
            equivalence_class,
            sigma_iso_ppm,
            shift_ppm,
            experimental_ppm,
            error_ppm: experimental_ppm.map(|ppm| shift_ppm - ppm),
        });
    }
    let representatives: BTreeSet<usize> = shifts.iter().map(|s| s.equivalence_class).collect();
    if let Some(class) = experimental.keys().find(|class| !representatives.contains(class)) {
        let reason = format!("atom {class} has no computed shift for the selected nuclei");
        return Err(invalid("experimental_shifts", reason));
    }
    let error_stats = nuclei.iter().filter_map(|n| error_stats(*n, &shifts)).collect();
    let couplings = average_couplings(conformers, &populations, &classes, &mut warnings)?;

    if let Some(c) = conformers.iter().find(|c| !c.terminated_normally) {
        warnings.push(format!("conformer {:?} did not report normal termination", c.label));
    }
    Ok(BoltzmannDftNmrReport {
        preset: options.preset,
        temperature_k: options.temperature_k,
        energy_source,
        conformers: populations,
        shifts,
        couplings,
        scaling: scaling.into_values().collect(),
        error_stats,
        warnings,
    })
}

/// Warns when a Gaussian output names another functional than the preset that selects the scaling.
fn functional_mismatch(
    conformers: &[ParsedQmConformer],
    preset: DftFunctionalPreset,
) -> Option<String> {
    let expected = preset.gaussian_functional()?;
    // Gaussian prefixes the functional with R, U, or RO.
    let matches = |method: &str| {
        ["R", "U", "RO"].iter().any(|spin| {
            method.strip_prefix(spin).is_some_and(|name| name.eq_ignore_ascii_case(expected))
        })
    };
    let method = conformers.iter().filter_map(|c| c.scf_method.as_deref()).find(|m| !matches(m))?;
    Some(format!(
        "the output was computed with {method}, but the scaling belongs to {}; shifts may be off by \
         several ppm",
        preset.label()
    ))
}

/// Element of every shielded atom, after checking that all conformers agree.
fn common_atoms(conformers: &[ParsedQmConformer]) -> Result<BTreeMap<usize, String>, NmrDspError> {
    let mut common: Option<BTreeMap<usize, String>> = None;
    for conformer in conformers {
        let fail = |reason: &str| {
            Err(invalid("conformers", format!("conformer {:?}: {reason}", conformer.label)))
        };
        if conformer.shieldings.is_empty() || conformer.shieldings.len() > MAX_QM_ATOMS {
            return fail("no shieldings, or more atoms than supported");
        }
        let mut atoms = BTreeMap::new();
        for entry in &conformer.shieldings {
            let Some((symbol, _)) = element(&entry.element) else {
                return fail("unknown element");
            };
            check_finite("isotropic_ppm", entry.isotropic_ppm, MAX_ABS_PPM)?;
            if entry.atom_index == 0 || atoms.insert(entry.atom_index, symbol.to_owned()).is_some()
            {
                return fail("atom indices must be 1-based and unique");
            }
        }
        if common.as_ref().is_some_and(|first| *first != atoms) {
            return fail("atoms differ from the first conformer");
        }
        common.get_or_insert(atoms);
    }
    common.ok_or_else(|| invalid("conformers", "no conformers"))
}

fn populations(
    conformers: &[ParsedQmConformer],
    options: &BoltzmannNmrOptions,
    warnings: &mut Vec<String>,
) -> Result<(Option<EnergySource>, Vec<ConformerPopulation>), NmrDspError> {
    let gibbs: Option<Vec<f64>> = conformers.iter().map(|c| c.gibbs_energy_hartree).collect();
    let electronic: Option<Vec<f64>> =
        conformers.iter().map(|c| c.electronic_energy_hartree).collect();
    let selected = match options.energy_source {
        EnergySource::Gibbs => gibbs.map(|e| (EnergySource::Gibbs, e)),
        EnergySource::Electronic => electronic.map(|e| (EnergySource::Electronic, e)),
        EnergySource::Auto => gibbs
            .map(|e| (EnergySource::Gibbs, e))
            .or_else(|| electronic.map(|e| (EnergySource::Electronic, e))),
    };
    let Some((source, energies)) = selected else {
        if let ([only], EnergySource::Auto) = (conformers, options.energy_source) {
            let population = ConformerPopulation {
                label: only.label.clone(),
                energy_hartree: None,
                relative_energy_kcal_mol: 0.0,
                weight: 1.0,
                retained: true,
            };
            return Ok((None, vec![population]));
        }
        return Err(invalid(
            "conformers",
            "every conformer needs the same kind of energy (all Gibbs or all electronic)",
        ));
    };
    if source == EnergySource::Electronic && conformers.len() > 1 {
        let some_gibbs = conformers.iter().any(|c| c.gibbs_energy_hartree.is_some());
        warnings.push(if some_gibbs {
            "only some conformers have Gibbs energies; electronic energies were used for all"
                .to_owned()
        } else {
            "weights use electronic energies, without thermal corrections".to_owned()
        });
    }
    for energy in &energies {
        check_finite("energy_hartree", *energy, MAX_ABS_ENERGY_HARTREE)?;
    }

    let lowest = energies.iter().copied().fold(f64::INFINITY, f64::min);
    let window = options.max_rel_energy_kcal_mol.unwrap_or(f64::INFINITY);
    let rt = GAS_CONSTANT_KCAL_MOL_K * options.temperature_k;
    let relative: Vec<f64> = energies.iter().map(|e| (e - lowest) * HARTREE_TO_KCAL_MOL).collect();
    let log_weights: Vec<f64> = relative
        .iter()
        .map(|de| if *de <= window { -de / rt } else { f64::NEG_INFINITY })
        .collect();
    let log_total = log_sum_exp(&log_weights);
    let populations = conformers
        .iter()
        .zip(energies)
        .zip(relative.iter().zip(&log_weights))
        .map(|((conformer, energy), (de, log_weight))| ConformerPopulation {
            label: conformer.label.clone(),
            energy_hartree: Some(energy),
            relative_energy_kcal_mol: *de,
            weight: (log_weight - log_total).exp(),
            retained: log_weight.is_finite(),
        })
        .collect();
    Ok((Some(source), populations))
}

/// `ln(sum(exp(x)))` without overflow or underflow. The largest element must be finite.
fn log_sum_exp(values: &[f64]) -> f64 {
    let largest = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    largest + values.iter().map(|v| (v - largest).exp()).sum::<f64>().ln()
}

/// Partition of the atoms into symmetry-equivalent sets, each named by its smallest index.
struct EquivalenceClasses {
    class_of: BTreeMap<usize, usize>,
    sizes: BTreeMap<usize, usize>,
    nuclei: BTreeMap<usize, QmNucleus>,
}

impl EquivalenceClasses {
    fn new(atoms: &BTreeMap<usize, String>, groups: &[Vec<usize>]) -> Result<Self, NmrDspError> {
        let mut class_of: BTreeMap<usize, usize> = atoms.keys().map(|i| (*i, *i)).collect();
        let mut grouped = BTreeSet::new();
        for group in groups {
            let Some(&class) = group.iter().min() else {
                return Err(invalid("symmetry_groups", "empty group"));
            };
            for atom in group {
                if !grouped.insert(*atom) {
                    let reason = format!("atom {atom} is listed more than once");
                    return Err(invalid("symmetry_groups", reason));
                }
                if !atoms.contains_key(atom) || atoms.get(atom) != atoms.get(&class) {
                    let reason =
                        format!("atom {atom} is unknown or differs in element from atom {class}");
                    return Err(invalid("symmetry_groups", reason));
                }
                class_of.insert(*atom, class);
            }
        }
        let mut sizes = BTreeMap::new();
        for class in class_of.values() {
            *sizes.entry(*class).or_default() += 1;
        }
        let nuclei =
            atoms.iter().filter_map(|(i, e)| Some((*i, QmNucleus::from_element(e)?))).collect();
        Ok(Self { class_of, sizes, nuclei })
    }

    /// Class of an atom known to be in the molecule.
    fn of(&self, atom: usize) -> usize {
        self.class_of[&atom]
    }

    fn size(&self, class: usize) -> usize {
        self.sizes[&class]
    }
}

fn resolve_scaling(
    nuclei: &BTreeSet<QmNucleus>,
    options: &BoltzmannNmrOptions,
    from_orca: bool,
    warnings: &mut Vec<String>,
) -> Result<BTreeMap<QmNucleus, LinearScalingParams>, NmrDspError> {
    use DftFunctionalPreset as P;
    // ORCA decks for these presets run wB97X-D3, for which no fit is published.
    let substituted =
        from_orca && matches!(options.preset, P::Wb97xd_Def2Tzvp_Chcl3 | P::Wb97xd_Def2Tzvp_Dmso);
    let mut overrides = BTreeMap::new();
    for params in &options.scaling_overrides {
        params.validate()?;
        if overrides.insert(params.nucleus, params).is_some() {
            let reason = format!("more than one override for {}", params.nucleus);
            return Err(invalid("scaling_overrides", reason));
        }
    }
    let mut scaling = BTreeMap::new();
    for &nucleus in nuclei {
        let params = match overrides.get(&nucleus) {
            Some(params) => (*params).clone(),
            None => {
                let mut params = scaling_params_for_preset(options.preset, nucleus)?;
                if substituted && params.provenance == ScalingProvenance::PublishedFit {
                    params.provenance = ScalingProvenance::NearestLevelTransfer;
                    params.source.push_str(", fitted with wB97XD while ORCA runs wB97X-D3");
                }
                params
            }
        };
        match params.provenance {
            ScalingProvenance::PublishedFit | ScalingProvenance::UserSupplied => {}
            ScalingProvenance::NearestLevelTransfer => warnings.push(format!(
                "{nucleus} scaling was fitted at a different level and may carry a systematic \
                 offset: {}",
                params.source
            )),
            ScalingProvenance::AbsoluteShieldingScale => warnings.push(format!(
                "{nucleus} shifts are referenced to the experimental absolute shielding of {}, not \
                 to a value computed at this level; absolute shifts can be off by tens of ppm. \
                 Compute the reference compound at the same level and supply it as an override",
                params.reference_compound
            )),
        }
        scaling.insert(nucleus, params);
    }
    Ok(scaling)
}

fn experimental_by_class(
    shifts: &[ExperimentalShift],
    classes: &EquivalenceClasses,
) -> Result<BTreeMap<usize, f64>, NmrDspError> {
    let mut by_class = BTreeMap::new();
    for shift in shifts {
        check_finite("experimental_shifts", shift.shift_ppm, MAX_ABS_PPM)?;
        let Some(&class) = classes.class_of.get(&shift.atom_index) else {
            let reason = format!("atom {} has no shielding", shift.atom_index);
            return Err(invalid("experimental_shifts", reason));
        };
        let previous = by_class.insert(class, shift.shift_ppm);
        if previous.is_some_and(|ppm| ppm != shift.shift_ppm) {
            let reason = format!(
                "atom {} conflicts with another shift for the same atom or symmetry group",
                shift.atom_index
            );
            return Err(invalid("experimental_shifts", reason));
        }
    }
    Ok(by_class)
}

fn error_stats(nucleus: QmNucleus, shifts: &[AtomBoltzmannShift]) -> Option<NucleusErrorStats> {
    // One (experimental, computed) pair per equivalence class.
    let (exp, calc): (Vec<f64>, Vec<f64>) = shifts
        .iter()
        .filter(|s| s.nucleus == nucleus && s.atom_index == s.equivalence_class)
        .filter_map(|s| Some((s.experimental_ppm?, s.shift_ppm)))
        .unzip();
    if exp.is_empty() {
        return None;
    }
    let count = exp.len();
    let errors: Vec<f64> = calc.iter().zip(&exp).map(|(c, e)| c - e).collect();
    let fit = LinearFit::of(&exp, &calc);
    Some(NucleusErrorStats {
        nucleus,
        count,
        mae_ppm: mean_abs(&errors),
        rmsd_ppm: (errors.iter().map(|e| e * e).sum::<f64>() / count as f64).sqrt(),
        max_abs_err_ppm: errors.iter().map(|e| e.abs()).fold(0.0, f64::max),
        corrected_mae_ppm: fit.map(|fit| mean_abs(&fit.residuals(&exp, &calc))),
        fit_slope: fit.map(|fit| fit.slope),
        fit_intercept_ppm: fit.map(|fit| fit.intercept),
    })
}

fn mean(values: &[f64]) -> f64 {
    values.iter().sum::<f64>() / values.len() as f64
}

fn mean_abs(values: &[f64]) -> f64 {
    values.iter().map(|v| v.abs()).sum::<f64>() / values.len() as f64
}

/// Least-squares line `computed = intercept + slope * experimental`.
#[derive(Debug, Clone, Copy)]
struct LinearFit {
    slope: f64,
    intercept: f64,
}

impl LinearFit {
    /// Whether experimental shifts determine a line: enough points, and spread between them.
    fn is_determined_by(experimental: &[f64]) -> bool {
        experimental.len() >= MIN_LINEAR_FIT_POINTS && Self::spread(experimental) > 1.0e-12
    }

    /// Sum of squared deviations from the mean.
    fn spread(values: &[f64]) -> f64 {
        let mean = mean(values);
        values.iter().map(|v| (v - mean).powi(2)).sum()
    }

    /// `None` when the fit is underdetermined, or when its slope is not positive. Mapping shifts back
    /// through a negative slope would turn an inverted spectrum into a perfect match.
    fn of(experimental: &[f64], computed: &[f64]) -> Option<Self> {
        if !Self::is_determined_by(experimental) {
            return None;
        }
        let (mean_x, mean_y) = (mean(experimental), mean(computed));
        let sxy: f64 =
            experimental.iter().zip(computed).map(|(x, y)| (x - mean_x) * (y - mean_y)).sum();
        let slope = sxy / Self::spread(experimental);
        (slope > 1.0e-6).then_some(Self { slope, intercept: mean_y - slope * mean_x })
    }

    /// Line of unit slope through the means; it removes a constant offset and nothing else.
    fn offset_only(experimental: &[f64], computed: &[f64]) -> Self {
        Self { slope: 1.0, intercept: mean(computed) - mean(experimental) }
    }

    /// Errors of the computed shifts after mapping them back through the line.
    fn residuals(self, experimental: &[f64], computed: &[f64]) -> Vec<f64> {
        let scaled = computed.iter().map(|y| (y - self.intercept) / self.slope);
        scaled.zip(experimental).map(|(s, x)| s - x).collect()
    }
}

fn average_couplings(
    conformers: &[ParsedQmConformer],
    populations: &[ConformerPopulation],
    classes: &EquivalenceClasses,
    warnings: &mut Vec<String>,
) -> Result<Vec<BoltzmannCoupling>, NmrDspError> {
    let retained: Vec<(&ParsedQmConformer, f64)> = conformers
        .iter()
        .zip(populations)
        .filter(|(_, population)| population.retained)
        .map(|(conformer, population)| (conformer, population.weight))
        .collect();
    if retained.iter().any(|(c, _)| c.couplings.is_empty()) {
        if retained.iter().any(|(c, _)| !c.couplings.is_empty()) {
            warnings.push("couplings ignored: some conformers have none".to_owned());
        }
        return Ok(Vec::new());
    }

    let pairs = average_atom_pairs(&retained, classes, warnings)?;
    // Pairs a program skipped lie beyond its distance cutoff, so they count as zero.
    let j = |a: usize, b: usize| ordered_pair(a, b).and_then(|pair| pairs.get(&pair)).copied();
    let mut members: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (atom, class) in &classes.class_of {
        members.entry(*class).or_default().push(*atom);
    }
    let units: BTreeMap<usize, Vec<Vec<usize>>> = members
        .iter()
        .filter_map(|(class, atoms)| Some((*class, classes.nuclei.get(class)?, atoms)))
        .map(|(class, nucleus, atoms)| (class, rotor_units(*nucleus, atoms, &j)))
        .collect();
    // Couplings within a class do not split a first-order spectrum.
    let coupled: BTreeSet<(usize, usize)> =
        pairs.keys().filter_map(|(a, b)| ordered_pair(classes.of(*a), classes.of(*b))).collect();

    let mut couplings = Vec::with_capacity(coupled.len());
    let mut inequivalent: Vec<String> = Vec::new();
    for (class_a, class_b) in coupled {
        let (nucleus_a, nucleus_b) = (classes.nuclei[&class_a], classes.nuclei[&class_b]);
        let (units_a, units_b) = (&units[&class_a], &units[&class_b]);
        let (count_a, count_b) = (classes.size(class_a), classes.size(class_b));
        // Symmetry makes every atom of a class equal with respect to a lone atom or rotor.
        let (splittings_a_hz, splittings_b_hz) = if units_a.len() == 1 || units_b.len() == 1 {
            (Vec::new(), Vec::new())
        } else {
            let seen_from = (splittings(units_a, units_b, &j), splittings(units_b, units_a, &j));
            if seen_from.0.len() == 1 && seen_from.1.len() == 1 {
                Default::default()
            } else {
                seen_from
            }
        };
        if !splittings_a_hz.is_empty() {
            let values: Vec<String> = splittings_a_hz
                .iter()
                .map(|(value, count)| format!("{count} x {value:.1}"))
                .collect();
            inequivalent.push(format!(
                "{nucleus_a} class {class_a} to {nucleus_b} class {class_b}: {} Hz",
                values.join(", ")
            ));
        }
        let atom_pairs =
            members[&class_a].iter().flat_map(|a| members[&class_b].iter().map(move |b| (*a, *b)));
        let sum: f64 = atom_pairs.filter_map(|(a, b)| j(a, b)).sum();
        couplings.push(BoltzmannCoupling {
            class_a,
            nucleus_a,
            count_a,
            class_b,
            nucleus_b,
            count_b,
            j_hz: sum / (count_a * count_b) as f64,
            splittings_a_hz,
            splittings_b_hz,
        });
    }
    if let Some(example) = inequivalent.first() {
        warnings.push(format!(
            "{} pairs of symmetry groups are magnetically inequivalent (AA'BB' type), so their \
             couplings were not averaged; first: {example}",
            inequivalent.len()
        ));
    }
    Ok(couplings)
}

/// Boltzmann-averaged couplings (Hz) by ordered atom pair, for the isotopes named by [`QmNucleus`].
///
/// Couplings computed for `14N` are converted to `15N`. Couplings of nitrogen with unknown isotope and
/// of nuclei that were computed as another isotope are left out.
fn average_atom_pairs(
    retained: &[(&ParsedQmConformer, f64)],
    classes: &EquivalenceClasses,
    warnings: &mut Vec<String>,
) -> Result<BTreeMap<(usize, usize), f64>, NmrDspError> {
    let mut pairs: BTreeMap<(usize, usize), f64> = BTreeMap::new();
    let mut converted = false;
    // Atoms without a usable isotope in any conformer, with the reason.
    let mut unusable: BTreeMap<usize, String> = BTreeMap::new();
    // Whether a nucleus whose default isotope has no spin ever has a nonzero coupling.
    let mut has_spin: BTreeMap<QmNucleus, bool> = BTreeMap::new();
    for (conformer, weight) in retained {
        let mut seen = BTreeSet::new();
        for entry in &conformer.couplings {
            check_finite("j_hz", entry.j_hz, MAX_ABS_PPM)?;
            let pair = ordered_pair(entry.atom_a, entry.atom_b).filter(|pair| seen.insert(*pair));
            let Some(pair) = pair else {
                let reason = format!("pair {}-{} is repeated", entry.atom_a, entry.atom_b);
                return Err(invalid("couplings", reason));
            };
            let nucleus = |atom| classes.nuclei.get(&atom).copied();
            let (Some(nucleus_a), Some(nucleus_b)) = (nucleus(pair.0), nucleus(pair.1)) else {
                continue;
            };
            let mut value = weight * entry.j_hz;
            for (atom, nucleus) in [(pair.0, nucleus_a), (pair.1, nucleus_b)] {
                match (nucleus, conformer.isotopes.get(&atom).copied()) {
                    (_, Some(mass)) if mass == nucleus.mass_number() => {}
                    (QmNucleus::N15, Some(14)) => {
                        value *= N15_OVER_N14_COUPLING;
                        converted = true;
                    }
                    (_, Some(mass)) => {
                        let reason = format!("{nucleus} (computed as {mass}{})", nucleus.element());
                        unusable.entry(atom).or_insert(reason);
                    }
                    (QmNucleus::N15, None) => {
                        let reason = format!("{nucleus} (isotope not stated, 14N by default)");
                        unusable.entry(atom).or_insert(reason);
                    }
                    (QmNucleus::C13 | QmNucleus::Si29, None) => {
                        *has_spin.entry(nucleus).or_default() |= entry.j_hz != 0.0;
                    }
                    (_, None) => {}
                }
            }
            *pairs.entry(pair).or_default() += value;
        }
    }
    let spinless = |atom: &usize| {
        classes.nuclei.get(atom).is_some_and(|nucleus| has_spin.get(nucleus) == Some(&false))
    };
    pairs.retain(|(a, b), _| {
        ![a, b].iter().any(|atom| unusable.contains_key(atom) || spinless(atom))
    });

    if converted {
        warnings.push(format!(
            "couplings to 14N were converted to 15N (factor {N15_OVER_N14_COUPLING:.3})"
        ));
    }
    let mut reasons: BTreeSet<String> = unusable.into_values().collect();
    for (nucleus, _) in has_spin.iter().filter(|(_, spin)| !**spin) {
        reasons.insert(format!("{nucleus} (every value is zero, as for the spinless isotope)"));
    }
    if !reasons.is_empty() {
        let reasons: Vec<String> = reasons.into_iter().collect();
        warnings.push(format!(
            "couplings left out because of the isotope: {}. Request the isotope in the input deck, or \
             set `isotopes` on the parsed conformer",
            reasons.join(", ")
        ));
    }
    Ok(pairs)
}

/// Splits an equivalence class into sets of magnetically equivalent atoms.
///
/// Fast rotation makes the nuclei of a `CH3` or `CF3` group equivalent. Such a group is recognized by
/// its geminal couplings (about -10 to -17 Hz in `CH3`; ring and vinyl protons are above -5 Hz). Three
/// ring protons of a symmetric benzene, for example, stay separate, and so do the two methyl groups of
/// an isopropyl group.
fn rotor_units(
    nucleus: QmNucleus,
    atoms: &[usize],
    j: &impl Fn(usize, usize) -> Option<f64>,
) -> Vec<Vec<usize>> {
    let is_geminal = |a: usize, b: usize| {
        j(a, b).map(|value| match nucleus {
            QmNucleus::H1 => value < -5.0,
            QmNucleus::F19 => value.abs() > 60.0,
            _ => false,
        })
    };
    if let [a, b, c] = *atoms {
        // A program may skip a pair, so one geminal coupling is enough if no other contradicts it.
        let pairs = [is_geminal(a, b), is_geminal(a, c), is_geminal(b, c)];
        if pairs.contains(&Some(true)) && !pairs.contains(&Some(false)) {
            return vec![atoms.to_vec()];
        }
    }
    let mut units: Vec<Vec<usize>> = Vec::new();
    let mut assigned = BTreeSet::new();
    for &a in atoms {
        if assigned.contains(&a) {
            continue;
        }
        let geminal: Vec<usize> =
            atoms.iter().copied().filter(|b| is_geminal(a, *b) == Some(true)).collect();
        let unit = match geminal[..] {
            [b, c]
                if is_geminal(b, c) == Some(true)
                    && ![b, c].iter().any(|x| assigned.contains(x)) =>
            {
                vec![a, b, c]
            }
            _ => vec![a],
        };
        assigned.extend(unit.iter().copied());
        units.push(unit);
    }
    units
}

/// Couplings of one atom of the `observed` class to the `partners` class as `(J in Hz, number of
/// partners)`, largest first. Values are averaged within each rotor, then over the atoms of the
/// observed class rank by rank, because symmetry gives each atom the same set of values.
fn splittings(
    observed: &[Vec<usize>],
    partners: &[Vec<usize>],
    j: &impl Fn(usize, usize) -> Option<f64>,
) -> Vec<(f64, usize)> {
    let atoms: usize = observed.iter().map(Vec::len).sum();
    let mut ranked = vec![0.0; partners.iter().map(Vec::len).sum()];
    for unit in observed {
        let mut row = Vec::with_capacity(ranked.len());
        for partner in partners {
            let sum: f64 =
                unit.iter().flat_map(|a| partner.iter().filter_map(move |b| j(*a, *b))).sum();
            let average = sum / (unit.len() * partner.len()) as f64;
            row.extend(std::iter::repeat_n(average, partner.len()));
        }
        row.sort_by(|a: &f64, b| b.total_cmp(a));
        for (total, value) in ranked.iter_mut().zip(row) {
            *total += value * unit.len() as f64 / atoms as f64;
        }
    }
    let mut merged: Vec<(f64, usize)> = Vec::new();
    let mut largest = f64::INFINITY;
    for value in ranked {
        match merged.last_mut() {
            Some((center, count)) if largest - value <= MAGNETIC_EQUIVALENCE_HZ => {
                *center = (*center * *count as f64 + value) / (*count + 1) as f64;
                *count += 1;
            }
            _ => {
                merged.push((value, 1));
                largest = value;
            }
        }
    }
    merged
}

// ---------------------------------------------------------------------------------------------
// Student t distribution
// ---------------------------------------------------------------------------------------------

/// Accepted degrees of freedom for the Student t functions.
const NU_RANGE: std::ops::RangeInclusive<f64> = 0.1..=10_000.0;

/// `ln(Gamma(x))` for `x > 0`, Lanczos approximation with `g = 7`, `n = 9`.
fn ln_gamma(x: f64) -> f64 {
    const COEFFICIENTS: [f64; 8] = [
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if x < 0.5 {
        // Recurrence. Unlike the reflection formula, it cannot overflow for tiny x.
        return ln_gamma(x + 1.0) - x.ln();
    }
    let x = x - 1.0;
    let mut series = 0.999_999_999_999_809_9;
    for (i, coefficient) in (1_u32..).zip(COEFFICIENTS) {
        series += coefficient / (x + f64::from(i));
    }
    let t = x + 7.5;
    0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * t.ln() - t + series.ln()
}

/// Continued fraction of the incomplete beta function (modified Lentz method).
fn beta_continued_fraction(a: f64, b: f64, x: f64) -> Result<f64, NmrDspError> {
    const TINY: f64 = 1.0e-300;
    const MAX_ITERATIONS: u32 = 10_000;
    let guard = |v: f64| if v.abs() < TINY { TINY } else { v };
    let mut c = 1.0;
    let mut d = 1.0 / guard(1.0 - (a + b) * x / (a + 1.0));
    let mut h = d;
    for m in 1..=MAX_ITERATIONS {
        let m = f64::from(m);
        let a2m = a + 2.0 * m;
        let even = m * (b - m) * x / ((a2m - 1.0) * a2m);
        d = 1.0 / guard(1.0 + even * d);
        c = guard(1.0 + even / c);
        h *= d * c;
        let odd = -(a + m) * (a + b + m) * x / (a2m * (a2m + 1.0));
        d = 1.0 / guard(1.0 + odd * d);
        c = guard(1.0 + odd / c);
        let step = d * c;
        h *= step;
        if (step - 1.0).abs() <= 2.0 * f64::EPSILON {
            return Ok(h);
        }
    }
    Err(NmrDspError::Numerical {
        stage: "incomplete beta function",
        detail: format!("no convergence for a = {a}, b = {b}, x = {x}"),
    })
}

/// `ln(I_x(a, b))`. `x` and `y = 1 - x` are passed with their logarithms so that neither loses
/// precision near 0 or 1, and so that the result stays finite after `x` itself underflows. The result
/// is never positive; rounding can otherwise push a probability just above 1.
fn ln_beta_inc(a: f64, b: f64, x: f64, ln_x: f64, y: f64, ln_y: f64) -> Result<f64, NmrDspError> {
    let ln_front = ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * ln_x + b * ln_y;
    if x < (a + 1.0) / (a + b + 2.0) {
        Ok((ln_front - a.ln() + beta_continued_fraction(a, b, x)?.ln()).min(0.0))
    } else {
        let complement = (ln_front - b.ln()).exp() * beta_continued_fraction(b, a, y)?;
        Ok((-complement.clamp(0.0, 1.0)).ln_1p())
    }
}

/// Regularized incomplete beta function `I_x(a, b)`, always within `0..=1`.
///
/// The absolute error is below 1e-10. A result smaller than that, as for a tiny `b`, has no significant
/// digits.
///
/// # Errors
/// Returns [`NmrDspError::InvalidParameter`] unless `a` and `b` are finite and in `0 < v <= 10000`
/// and `x` is in `0..=1`.
pub fn regularized_incomplete_beta(a: f64, b: f64, x: f64) -> Result<f64, NmrDspError> {
    for (param, value) in [("a", a), ("b", b)] {
        if !(value > 0.0 && value <= 10_000.0) {
            return Err(invalid(param, format!("{value} is outside 0 < v <= 10000")));
        }
    }
    if !(0.0..=1.0).contains(&x) {
        return Err(invalid("x", format!("{x} is outside 0..=1")));
    }
    if x == 0.0 || x == 1.0 {
        return Ok(x);
    }
    Ok(ln_beta_inc(a, b, x, x.ln(), 1.0 - x, (-x).ln_1p())?.exp())
}

/// `ln(P(T > t))` for a Student t variable with `nu` degrees of freedom.
///
/// Stays finite and accurate far beyond the point where the probability underflows.
///
/// # Errors
/// Returns [`NmrDspError::InvalidParameter`] unless `t` is finite and `nu` is in `0.1..=10000`.
pub fn student_t_ln_survival(t: f64, nu: f64) -> Result<f64, NmrDspError> {
    if !t.is_finite() {
        return Err(invalid("t", "must be finite"));
    }
    if !NU_RANGE.contains(&nu) {
        return Err(invalid("nu", format!("{nu} is outside 0.1..=10000")));
    }
    // ln(|t| / sqrt(nu)); the quotient itself can overflow. It is -inf for t = 0.
    let ln_r = t.abs().ln() - 0.5 * nu.ln();
    let ln_half_tail = if ln_r < -345.0 {
        -std::f64::consts::LN_2
    } else {
        // x = nu / (nu + t^2) = 1 / (1 + r^2) and y = 1 - x = r^2 / (1 + r^2).
        let (ln_x, ln_y) = if ln_r < 0.0 {
            let ln_x = -(2.0 * ln_r).exp().ln_1p();
            (ln_x, 2.0 * ln_r + ln_x)
        } else {
            let ln_y = -(-2.0 * ln_r).exp().ln_1p();
            (ln_y - 2.0 * ln_r, ln_y)
        };
        ln_beta_inc(0.5 * nu, 0.5, ln_x.exp(), ln_x, ln_y.exp(), ln_y)? - std::f64::consts::LN_2
    };
    Ok(if t >= 0.0 { ln_half_tail } else { (-ln_half_tail.exp()).ln_1p() })
}

/// `P(T > t)` for a Student t variable with `nu` degrees of freedom.
///
/// # Errors
/// Same conditions as [`student_t_ln_survival`].
pub fn student_t_survival(t: f64, nu: f64) -> Result<f64, NmrDspError> {
    Ok(student_t_ln_survival(t, nu)?.exp())
}

/// `P(T <= t)` for a Student t variable with `nu` degrees of freedom.
///
/// # Errors
/// Same conditions as [`student_t_ln_survival`].
pub fn student_t_cdf(t: f64, nu: f64) -> Result<f64, NmrDspError> {
    student_t_survival(-t, nu)
}

// ---------------------------------------------------------------------------------------------
// DP4+
// ---------------------------------------------------------------------------------------------

/// Shifted and scaled Student t distribution of shift errors.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct StudentTParams {
    /// Degrees of freedom.
    pub nu: f64,
    /// Mean error (ppm).
    pub mu_ppm: f64,
    /// Scale (ppm).
    pub sigma_ppm: f64,
}

impl StudentTParams {
    fn ln_probability(&self, error_ppm: f64) -> Result<f64, NmrDspError> {
        student_t_ln_survival(((error_ppm - self.mu_ppm) / self.sigma_ppm).abs(), self.nu)
    }

    fn validate(&self) -> Result<(), NmrDspError> {
        let sigma_ok = (1.0e-6..=1.0e6).contains(&self.sigma_ppm);
        if !NU_RANGE.contains(&self.nu) || !sigma_ok || !(-1.0e4..=1.0e4).contains(&self.mu_ppm) {
            return Err(invalid("dp4_parameters", format!("out-of-range distribution {self:?}")));
        }
        Ok(())
    }
}

/// Error distributions and TMS shieldings for one level of theory.
///
/// Unscaled errors depend on carbon hybridization; scaled errors have one distribution per nucleus,
/// as in the original parameterization.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Dp4ParameterSet {
    /// Level of theory.
    pub level: String,
    /// Unscaled `13C` errors, sp2 carbon.
    pub c_sp2: StudentTParams,
    /// Unscaled `13C` errors, sp3 carbon.
    pub c_sp3: StudentTParams,
    /// Unscaled `1H` errors, protons on sp2 carbon.
    pub h_sp2: StudentTParams,
    /// Unscaled `1H` errors, protons on sp3 carbon.
    pub h_sp3: StudentTParams,
    /// Scaled `13C` errors.
    pub c_scaled: StudentTParams,
    /// Scaled `1H` errors.
    pub h_scaled: StudentTParams,
    /// `13C` shielding of TMS (ppm).
    pub tms_c_ppm: f64,
    /// `1H` shielding of TMS (ppm).
    pub tms_h_ppm: f64,
}

/// Levels with built-in DP4+ parameters. The original method uses `B3LYP/6-31G(d)` geometries.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Dp4Level {
    /// `B3LYP/6-31+G(d,p)`, gas phase.
    B3lyp631Gas,
    /// `B3LYP/6-311+G(d,p)`, gas phase.
    B3lyp6311Gas,
    /// `B3LYP/6-31+G(d,p)`, PCM chloroform.
    B3lyp631Pcm,
    /// `B3LYP/6-311+G(d,p)`, PCM chloroform.
    B3lyp6311Pcm,
    /// `mPW1PW91/6-31+G(d,p)`, gas phase.
    Mpw1pw91631Gas,
    /// `mPW1PW91/6-311+G(d,p)`, gas phase.
    Mpw1pw916311Gas,
    /// `mPW1PW91/6-31+G(d,p)`, PCM chloroform.
    #[default]
    Mpw1pw91631Pcm,
    /// `mPW1PW91/6-311+G(d,p)`, PCM chloroform.
    Mpw1pw916311Pcm,
}

impl Dp4Level {
    /// All built-in levels.
    pub const ALL: [Self; 8] = [
        Self::B3lyp631Gas,
        Self::B3lyp6311Gas,
        Self::B3lyp631Pcm,
        Self::B3lyp6311Pcm,
        Self::Mpw1pw91631Gas,
        Self::Mpw1pw916311Gas,
        Self::Mpw1pw91631Pcm,
        Self::Mpw1pw916311Pcm,
    ];

    /// Parameters for this level.
    #[must_use]
    pub fn parameters(self) -> Dp4ParameterSet {
        // Rows: [nu, mu, sigma] for C sp2, C sp3, H sp2, H sp3, scaled C, scaled H.
        //
        // The sigma of H sp3 is 0.111827 at every level. That is how the authors distribute it: all 24
        // levels of `data_base_QM.xlsx` in DP4plus-App 2.2.4 hold this value, while nu and mu differ.
        // It may be a mistake at the source, but the published scores depend on it, so it is kept.
        let (level, rows, tms_c_ppm, tms_h_ppm): (&str, [[f64; 3]; 6], f64, f64) = match self {
            Self::B3lyp631Gas => (
                "B3LYP/6-31+G(d,p), gas phase",
                [
                    [8.048_52, -2.681_91, 2.293_77],
                    [7.184_04, 3.584_32, 1.899_26],
                    [6.839, 0.138_598, 0.163_413],
                    [4.047_36, -0.059_972_9, 0.111_827],
                    [10.385_5, 0.0, 2.087_26],
                    [4.702_87, 0.0, 0.127_254],
                ],
                192.589_825,
                31.637_708,
            ),
            Self::B3lyp6311Gas => (
                "B3LYP/6-311+G(d,p), gas phase",
                [
                    [6.189_26, 7.371_13, 2.252_15],
                    [18.583_9, 5.157_11, 2.294_44],
                    [5.784_87, 0.162_719, 0.144_683],
                    [3.530_82, -0.050_942_4, 0.111_827],
                    [7.386_31, 0.0, 1.832_64],
                    [3.409_46, 0.0, 0.118_515],
                ],
                183.425_275,
                31.901_683,
            ),
            Self::B3lyp631Pcm => (
                "B3LYP/6-31+G(d,p), PCM chloroform",
                [
                    [6.562_01, -1.416_64, 1.993_89],
                    [7.359_41, 4.043_54, 1.895_24],
                    [5.346_57, 0.238_028, 0.131_95],
                    [3.971_76, -0.003_250_76, 0.111_827],
                    [10.172_2, 0.0, 2.034_19],
                    [4.273, 0.0, 0.110_343],
                ],
                193.071_425,
                31.635_367,
            ),
            Self::B3lyp6311Pcm => (
                "B3LYP/6-311+G(d,p), PCM chloroform",
                [
                    [77.024_1, 8.919_46, 3.064_11],
                    [23.235_1, 5.599_07, 2.395_01],
                    [5.195_93, 0.266_995, 0.118_743],
                    [3.032_66, 0.007_626_62, 0.111_827],
                    [7.943_2, 0.0, 1.802_68],
                    [2.929_19, 0.0, 0.099_094_9],
                ],
                183.888_775,
                31.901_642,
            ),
            Self::Mpw1pw91631Gas => (
                "mPW1PW91/6-31+G(d,p), gas phase",
                [
                    [6.550_87, -2.184_74, 2.104_8],
                    [6.039_28, 2.431_26, 1.605],
                    [5.840_44, 0.238_698, 0.148_632],
                    [3.683_68, -0.074_785_3, 0.111_827],
                    [6.113_38, 0.0, 1.597_81],
                    [4.318_43, 0.0, 0.121_682],
                ],
                196.095_475,
                31.566_092,
            ),
            Self::Mpw1pw916311Gas => (
                "mPW1PW91/6-311+G(d,p), gas phase",
                [
                    [4.839_31, 7.515_42, 1.965_13],
                    [8.744_23, 4.748_27, 1.814_47],
                    [5.394_22, 0.516_385, 0.137_882],
                    [3.387_58, 0.209_335, 0.111_827],
                    [5.761_23, 0.0, 1.581_5],
                    [3.393_77, 0.0, 0.117_42],
                ],
                188.678_675,
                32.066_05,
            ),
            Self::Mpw1pw91631Pcm => (
                "mPW1PW91/6-31+G(d,p), PCM chloroform",
                [
                    [5.364_32, -0.920_103, 1.748_36],
                    [6.269_33, 2.908_51, 1.600_02],
                    [4.911_04, 0.347_45, 0.117_602],
                    [3.651_12, -0.017_963_7, 0.111_827],
                    [6.227_41, 0.0, 1.556_88],
                    [3.893_49, 0.0, 0.104_352],
                ],
                196.609_475,
                31.559_992,
            ),
            Self::Mpw1pw916311Pcm => (
                "mPW1PW91/6-311+G(d,p), PCM chloroform",
                [
                    [46.562_5, 7.911_2, 2.701_64],
                    [11.156_4, 4.071_77, 1.935_21],
                    [4.879_78, 0.343_706, 0.111_844],
                    [2.891_14, -0.014_280_4, 0.111_827],
                    [6.671_08, 0.0, 1.574_91],
                    [2.891_25, 0.0, 0.098_340_6],
                ],
                188.018_525,
                31.779_392,
            ),
        };
        let [c_sp2, c_sp3, h_sp2, h_sp3, c_scaled, h_scaled] =
            rows.map(|[nu, mu_ppm, sigma_ppm]| StudentTParams { nu, mu_ppm, sigma_ppm });
        Dp4ParameterSet {
            level: level.to_owned(),
            c_sp2,
            c_sp3,
            h_sp2,
            h_sp3,
            c_scaled,
            h_scaled,
            tms_c_ppm,
            tms_h_ppm,
        }
    }
}

/// Hybridization of the carbon that is observed, or that carries the observed proton.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Dp4Hybridization {
    /// sp2 (and sp) carbon.
    Sp2,
    /// sp3 carbon.
    Sp3,
}

/// Computed value for one DP4+ observation.
///
/// DP4+ models the raw, level-specific offset between computed and experimental shifts. Never pass
/// shifts that already went through a linear scaling such as [`AtomBoltzmannShift::shift_ppm`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", content = "ppm", rename_all = "snake_case")]
pub enum Dp4Computed {
    /// Boltzmann-averaged isotropic shielding (ppm); referenced to TMS internally.
    Shielding(f64),
    /// Unscaled `sigma_TMS - sigma` shift (ppm), with TMS computed at the same level.
    UnscaledShift(f64),
}

/// One assigned signal of a candidate structure.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Dp4Observation {
    /// `1H` or `13C`.
    pub nucleus: QmNucleus,
    /// Carbon hybridization.
    pub hybridization: Dp4Hybridization,
    /// Experimental shift assigned to this position (ppm).
    pub experimental_ppm: f64,
    /// Computed value, averaged over symmetry-equivalent atoms.
    pub computed: Dp4Computed,
}

/// One candidate isomer with its assignment.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Dp4CandidateInput {
    /// Candidate name.
    pub label: String,
    /// Assigned signals. Every candidate must explain the same set of experimental shifts.
    pub observations: Vec<Dp4Observation>,
}

/// Shieldings of TMS computed at the same level as the candidates.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct TmsShielding {
    /// `1H` shielding (ppm).
    pub h_ppm: f64,
    /// `13C` shielding (ppm).
    pub c_ppm: f64,
}

/// Options for [`score_dp4_plus`].
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Dp4Options {
    /// Built-in parameter level. It should match the level of the shieldings.
    pub level: Dp4Level,
    /// Parameters that replace the built-in set.
    pub custom_parameters: Option<Dp4ParameterSet>,
    /// TMS shieldings that replace those of the parameter set.
    pub tms: Option<TmsShielding>,
    /// Preset at which the shieldings were computed, if one was used. No built-in preset matches a
    /// DP4+ parameterization, so setting one adds a warning unless `custom_parameters` is given. With
    /// the custom preset, state the level in `shielding_level`.
    pub shielding_preset: Option<DftFunctionalPreset>,
    /// DP4+ level at which the shieldings were computed. Unless this equals `level`, or
    /// `custom_parameters` is given, the report warns that the levels differ or are unknown.
    pub shielding_level: Option<Dp4Level>,
}

/// Normalized probabilities for one error model (percent).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Dp4Probability {
    /// From `1H` data alone; `None` without `1H` observations.
    pub h_pct: Option<f64>,
    /// From `13C` data alone; `None` without `13C` observations.
    pub c_pct: Option<f64>,
    /// From all data.
    pub all_pct: f64,
}

/// Linear regression of one candidate's unscaled shifts against experiment.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Dp4LinearFit {
    /// Slope.
    pub slope: f64,
    /// Intercept (ppm).
    pub intercept_ppm: f64,
    /// Mean absolute scaled error (ppm).
    pub corrected_mae_ppm: f64,
    /// Largest absolute scaled error (ppm).
    pub max_abs_err_ppm: f64,
}

/// Scores of one candidate.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Dp4CandidateResult {
    /// Candidate name.
    pub label: String,
    /// 1 for the most probable candidate.
    pub rank: usize,
    /// Probability from unscaled errors.
    pub udp4_plus: Dp4Probability,
    /// Probability from scaled errors.
    pub sdp4_plus: Dp4Probability,
    /// Combined DP4+ probability.
    pub dp4_plus: Dp4Probability,
    /// Natural logarithm of the unnormalized DP4+ probability. Differences between candidates stay
    /// meaningful when the percentages saturate at 0 or 100.
    pub ln_likelihood: f64,
    /// `1H` regression. `None` with fewer than three distinct signals, or when the slope is outside
    /// `0.5..=2.0`; the scaled errors then come from removing only the mean offset.
    pub h_fit: Option<Dp4LinearFit>,
    /// `13C` regression, under the same conditions.
    pub c_fit: Option<Dp4LinearFit>,
}

/// Result of [`score_dp4_plus`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Dp4Report {
    /// Level of the error distributions.
    pub parameter_level: String,
    /// Results in input order. Each kind of probability sums to 100 over the candidates.
    pub candidates: Vec<Dp4CandidateResult>,
    /// Name of the most probable candidate.
    pub best_label: String,
    /// Issues that affect how far the ranking can be trusted.
    pub warnings: Vec<String>,
}

/// Log-likelihood contributions of one candidate, indexed `[H, C]`.
#[derive(Debug, Clone, Copy, Default)]
struct Dp4LogTerms {
    unscaled: [f64; 2],
    scaled: [f64; 2],
}

const DP4_NUCLEI: [QmNucleus; 2] = [QmNucleus::H1, QmNucleus::C13];

/// Scores candidate isomers with DP4+ (Grimblat, Zanardi, Sarotti 2015).
///
/// Each error `e` contributes `P(T > |e - mu| / sigma)`. Unscaled errors use hybridization-specific
/// distributions; scaled errors come from regressing each candidate's shifts on experiment. The
/// products are formed and normalized in log space.
///
/// Scaling must not rescue a candidate whose shifts run against experiment. When the regression slope
/// is outside `0.5..=2.0`, that candidate's scaled errors are taken after removing only its mean
/// offset, which leaves the other candidates' scores untouched.
///
/// DP4+ only ranks the candidates it is given. The percentages sum to 100 even when none of them is
/// the true structure, so check the fit errors as well.
///
/// # Errors
/// Returns [`NmrDspError::InvalidParameter`] for fewer than 2 or more than 64 candidates, duplicate
/// names, non-finite values, nuclei other than `1H` and `13C`, or candidates that do not all assign
/// the same experimental shifts.
pub fn score_dp4_plus(
    candidates: &[Dp4CandidateInput],
    options: &Dp4Options,
) -> Result<Dp4Report, NmrDspError> {
    let parameters =
        options.custom_parameters.clone().unwrap_or_else(|| options.level.parameters());
    for distribution in [
        parameters.c_sp2,
        parameters.c_sp3,
        parameters.h_sp2,
        parameters.h_sp3,
        parameters.c_scaled,
        parameters.h_scaled,
    ] {
        distribution.validate()?;
    }
    check_text("dp4_parameters.level", &parameters.level)?;
    let tms = options
        .tms
        .unwrap_or(TmsShielding { h_ppm: parameters.tms_h_ppm, c_ppm: parameters.tms_c_ppm });
    check_finite("tms.h_ppm", tms.h_ppm, MAX_ABS_PPM)?;
    check_finite("tms.c_ppm", tms.c_ppm, MAX_ABS_PPM)?;
    validate_dp4_candidates(candidates)?;

    let mut warnings = Vec::new();
    if options.custom_parameters.is_none() {
        warnings.extend(dp4_level_warning(options, &parameters.level));
    }

    // Every candidate has the same experimental shifts, so whether a regression is possible at all
    // does not depend on the candidate.
    let mut has_nucleus = [false; 2];
    let mut can_scale = [false; 2];
    for (i, nucleus) in DP4_NUCLEI.into_iter().enumerate() {
        let of_nucleus = candidates[0].observations.iter().filter(|obs| obs.nucleus == nucleus);
        let experimental: Vec<f64> = of_nucleus.map(|obs| obs.experimental_ppm).collect();
        has_nucleus[i] = !experimental.is_empty();
        can_scale[i] = LinearFit::is_determined_by(&experimental);
        if has_nucleus[i] && !can_scale[i] {
            warnings.push(format!(
                "scaled {nucleus} errors were left out for all candidates: a regression needs at \
                 least {MIN_LINEAR_FIT_POINTS} signals with distinct shifts"
            ));
        }
    }

    let mut terms = Vec::with_capacity(candidates.len());
    let mut fits = Vec::with_capacity(candidates.len());
    let mut scaled_mae = Vec::with_capacity(candidates.len());
    let mut unscalable: [Vec<&str>; 2] = Default::default();
    for candidate in candidates {
        let mut term = Dp4LogTerms::default();
        let mut fit = [None; 2];
        let mut mae = [0.0; 2];
        for (i, nucleus) in DP4_NUCLEI.into_iter().enumerate() {
            let (sigma_tms, sp2, sp3, scaled) = if nucleus == QmNucleus::H1 {
                (tms.h_ppm, parameters.h_sp2, parameters.h_sp3, parameters.h_scaled)
            } else {
                (tms.c_ppm, parameters.c_sp2, parameters.c_sp3, parameters.c_scaled)
            };
            let mut exp = Vec::new();
            let mut calc = Vec::new();
            for obs in candidate.observations.iter().filter(|obs| obs.nucleus == nucleus) {
                let shift = match obs.computed {
                    Dp4Computed::Shielding(sigma) => sigma_tms - sigma,
                    Dp4Computed::UnscaledShift(ppm) => ppm,
                };
                let distribution = match obs.hybridization {
                    Dp4Hybridization::Sp2 => sp2,
                    Dp4Hybridization::Sp3 => sp3,
                };
                term.unscaled[i] += distribution.ln_probability(shift - obs.experimental_ppm)?;
                exp.push(obs.experimental_ppm);
                calc.push(shift);
            }
            if !can_scale[i] {
                continue;
            }
            let regression =
                LinearFit::of(&exp, &calc).filter(|line| DP4_SLOPE_RANGE.contains(&line.slope));
            let line = regression.unwrap_or_else(|| LinearFit::offset_only(&exp, &calc));
            let residuals = line.residuals(&exp, &calc);
            for error in &residuals {
                term.scaled[i] += scaled.ln_probability(*error)?;
            }
            mae[i] = mean_abs(&residuals);
            if regression.is_some() {
                fit[i] = Some(Dp4LinearFit {
                    slope: line.slope,
                    intercept_ppm: line.intercept,
                    corrected_mae_ppm: mae[i],
                    max_abs_err_ppm: residuals.iter().map(|e| e.abs()).fold(0.0, f64::max),
                });
            } else {
                unscalable[i].push(candidate.label.trim());
            }
        }
        terms.push(term);
        fits.push(fit);
        scaled_mae.push(mae);
    }
    for (nucleus, labels) in DP4_NUCLEI.into_iter().zip(&unscalable) {
        if let Some(first) = labels.first() {
            warnings.push(format!(
                "computed {nucleus} shifts of {} candidate(s) do not follow experiment (regression \
                 slope outside 0.5 to 2), so only their mean offset was removed; first: {first:?}",
                labels.len()
            ));
        }
    }

    let probability = |ln_terms: &dyn Fn(&Dp4LogTerms) -> [f64; 2]| -> Vec<Dp4Probability> {
        let column = |select: &dyn Fn([f64; 2]) -> f64| {
            normalize_to_percent(&terms.iter().map(|t| select(ln_terms(t))).collect::<Vec<f64>>())
        };
        let h = has_nucleus[0].then(|| column(&|[h, _]| h));
        let c = has_nucleus[1].then(|| column(&|[_, c]| c));
        let all = column(&|[h, c]| h + c);
        (0..terms.len())
            .map(|i| Dp4Probability {
                h_pct: h.as_ref().map(|v| v[i]),
                c_pct: c.as_ref().map(|v| v[i]),
                all_pct: all[i],
            })
            .collect()
    };
    let unscaled = probability(&|t| t.unscaled);
    let scaled = probability(&|t| t.scaled);
    let combined = probability(&|t| [t.unscaled[0] + t.scaled[0], t.unscaled[1] + t.scaled[1]]);

    let ln_likelihood: Vec<f64> = terms
        .iter()
        .map(|t| t.unscaled.iter().sum::<f64>() + t.scaled.iter().sum::<f64>())
        .collect();
    let mut order: Vec<usize> = (0..candidates.len()).collect();
    order.sort_by(|a, b| ln_likelihood[*b].total_cmp(&ln_likelihood[*a]));
    let best = order[0];
    for (i, limit) in [parameters.h_scaled, parameters.c_scaled].into_iter().enumerate() {
        let error = scaled_mae[best][i];
        if error > 3.0 * limit.sigma_ppm {
            warnings.push(format!(
                "the best candidate still has a mean scaled {} error of {error:.2} ppm, over 3 \
                 sigma of the model; none of the candidates may be correct",
                DP4_NUCLEI[i]
            ));
        }
    }

    let results = candidates
        .iter()
        .enumerate()
        .map(|(i, candidate)| Dp4CandidateResult {
            label: candidate.label.clone(),
            rank: order.iter().position(|c| *c == i).unwrap_or(i) + 1,
            udp4_plus: unscaled[i],
            sdp4_plus: scaled[i],
            dp4_plus: combined[i],
            ln_likelihood: ln_likelihood[i],
            h_fit: fits[i][0],
            c_fit: fits[i][1],
        })
        .collect();
    Ok(Dp4Report {
        parameter_level: parameters.level,
        candidates: results,
        best_label: candidates[best].label.clone(),
        warnings,
    })
}

/// Warning about the level of the shieldings; `None` only when it is confirmed to match.
fn dp4_level_warning(options: &Dp4Options, parameter_level: &str) -> Option<String> {
    // A deck at a DP4+ level can only be made with the custom preset, which names no level itself.
    let built_in = options.shielding_preset.filter(|p| *p != DftFunctionalPreset::Custom);
    let computed_at = match (built_in, options.shielding_level) {
        (Some(preset), _) => preset.label().to_owned(),
        (None, Some(level)) if level == options.level => return None,
        (None, Some(level)) => level.parameters().level,
        (None, None) => {
            return Some(format!(
                "the level of the shieldings was not stated, while the DP4+ error distributions and \
                 TMS references belong to {parameter_level}. Shieldings from any other level, such as \
                 the default deck level {}, bias the unscaled (uDP4+) errors and can reverse the \
                 ranking",
                DftFunctionalPreset::default().label()
            ));
        }
    };
    Some(format!(
        "shieldings were computed at {computed_at}, but the DP4+ error distributions and TMS \
         references belong to {parameter_level}; the unscaled (uDP4+) errors are biased and the \
         ranking can be wrong"
    ))
}

fn validate_dp4_candidates(candidates: &[Dp4CandidateInput]) -> Result<(), NmrDspError> {
    const PARAM: &str = "candidates";
    if !DP4_CANDIDATE_RANGE.contains(&candidates.len()) {
        return Err(invalid(PARAM, format!("{} candidates; expected 2..=64", candidates.len())));
    }
    let mut labels = BTreeSet::new();
    let mut reference: Option<[Vec<f64>; 2]> = None;
    for candidate in candidates {
        // Checked before trimming: the report repeats the label as given.
        check_text(PARAM, &candidate.label)?;
        let label = candidate.label.trim();
        if label.is_empty() || !labels.insert(label) {
            return Err(invalid(PARAM, format!("label {label:?} is empty or duplicated")));
        }
        let fail = |reason: String| Err(invalid(PARAM, format!("candidate {label:?}: {reason}")));
        let count = candidate.observations.len();
        if count == 0 || count > MAX_DP4_OBSERVATIONS {
            return fail(format!("{count} observations; expected 1..={MAX_DP4_OBSERVATIONS}"));
        }
        for obs in &candidate.observations {
            if !DP4_NUCLEI.contains(&obs.nucleus) {
                return fail(format!("DP4+ has no parameters for {}", obs.nucleus));
            }
            let (Dp4Computed::Shielding(value) | Dp4Computed::UnscaledShift(value)) = obs.computed;
            check_finite("computed", value, MAX_ABS_PPM)?;
            check_finite("experimental_ppm", obs.experimental_ppm, MAX_ABS_PPM)?;
        }
        // A candidate that explains fewer signals would win simply by multiplying fewer factors.
        let shifts = DP4_NUCLEI.map(|nucleus| {
            let of_nucleus = candidate.observations.iter().filter(|obs| obs.nucleus == nucleus);
            let mut shifts: Vec<f64> = of_nucleus.map(|obs| obs.experimental_ppm).collect();
            shifts.sort_by(f64::total_cmp);
            shifts
        });
        if reference.as_ref().is_some_and(|first| *first != shifts) {
            return fail("experimental shifts differ from those of the first candidate".to_owned());
        }
        reference.get_or_insert(shifts);
    }
    Ok(())
}

/// Softmax of log-likelihoods in percent. Rounding residue goes to the largest entry so that the
/// total is 100.
fn normalize_to_percent(ln_likelihoods: &[f64]) -> Vec<f64> {
    let log_total = log_sum_exp(ln_likelihoods);
    let mut percent: Vec<f64> =
        ln_likelihoods.iter().map(|ln| 100.0 * (ln - log_total).exp()).collect();
    let residue = 100.0 - percent.iter().sum::<f64>();
    if let Some(largest) = percent.iter_mut().max_by(|a, b| a.total_cmp(b)) {
        *largest += residue;
    }
    percent
}

// ---------------------------------------------------------------------------------------------
// Simulated spectrum
// ---------------------------------------------------------------------------------------------

/// Options for [`simulate_dft_spectrum_1d`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DftSpectrumOptions {
    /// Observed nucleus.
    pub nucleus: QmNucleus,
    /// Spectrometer frequency of the observed nucleus (MHz), `1..=10000`.
    pub bf_mhz: f64,
    /// Left edge (ppm).
    pub ppm_max: f64,
    /// Right edge (ppm).
    pub ppm_min: f64,
    /// Number of points, `64..=65536`.
    pub n_points: usize,
    /// Full width at half maximum of each line (Hz).
    pub linewidth_hz: f64,
    /// Split signals by the computed couplings.
    pub apply_j_couplings: bool,
    /// Remove couplings to `1H`. Has no effect on `1H` spectra.
    pub proton_decoupled: bool,
    /// Ignore couplings smaller than this (Hz).
    pub min_coupling_hz: f64,
}

impl DftSpectrumOptions {
    /// Options with 1 Hz lines and 32768 points. Couplings are applied, with proton decoupling for
    /// every nucleus except `1H` and `19F`.
    #[must_use]
    pub const fn new(nucleus: QmNucleus, bf_mhz: f64, ppm_max: f64, ppm_min: f64) -> Self {
        Self {
            nucleus,
            bf_mhz,
            ppm_max,
            ppm_min,
            n_points: 32_768,
            linewidth_hz: 1.0,
            apply_j_couplings: true,
            proton_decoupled: !matches!(nucleus, QmNucleus::H1 | QmNucleus::F19),
            min_coupling_hz: 0.5,
        }
    }
}

/// One multiplet of a simulated spectrum.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SimulatedSignal {
    /// Equivalence class of the observed atoms.
    pub equivalence_class: usize,
    /// Number of equivalent nuclei, equal to the integral.
    pub nuclei_count: usize,
    /// Multiplet center (ppm).
    pub shift_ppm: f64,
    /// Couplings applied, largest first, as `(J in Hz, number of equivalent partners)`.
    pub couplings_hz: Vec<(f64, usize)>,
}

/// Simulated 1D spectrum on a descending ppm axis.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SimulatedDftSpectrum1D {
    /// Observed nucleus.
    pub nucleus: QmNucleus,
    /// Spectrometer frequency of the observed nucleus (MHz).
    pub bf_mhz: f64,
    /// Chemical shift of each point, from `ppm_max` down to `ppm_min` inclusive.
    pub ppm: Vec<f64>,
    /// Intensity per Hz; integrating a signal over frequency gives its number of nuclei.
    pub intensity: Vec<f64>,
    /// Largest intensity, for scaling the overlay.
    pub max_intensity: f64,
    /// Simulated signals in descending ppm order.
    pub signals: Vec<SimulatedSignal>,
    /// Issues that affect the appearance of the trace.
    pub warnings: Vec<String>,
}

/// Simulates a 1D spectrum from averaged shifts and couplings.
///
/// Every signal is a sum of absorption Lorentzians. Splitting is first order (weak coupling), and
/// only `1H`, `19F`, and `31P` neighbors split a signal: satellites from dilute spins such as `13C`
/// and the broadening caused by quadrupolar nuclei are not modeled. Magnetically inequivalent
/// partners split by their distinct couplings, without the extra lines of a second-order spectrum.
///
/// # Errors
/// Returns [`NmrDspError::InvalidParameter`] for out-of-range options or non-finite shifts, when the
/// report has no shift for the observed nucleus, or when it lists a pair of classes twice, a class
/// coupled to itself, or more partners than a molecule can have.
pub fn simulate_dft_spectrum_1d(
    report: &BoltzmannDftNmrReport,
    options: &DftSpectrumOptions,
) -> Result<SimulatedDftSpectrum1D, NmrDspError> {
    check_finite("ppm_max", options.ppm_max, MAX_ABS_PPM)?;
    check_finite("ppm_min", options.ppm_min, MAX_ABS_PPM)?;
    if options.ppm_max <= options.ppm_min {
        return Err(invalid("ppm_max", "must be greater than ppm_min"));
    }
    if !SPECTRUM_POINTS_RANGE.contains(&options.n_points) {
        let reason = format!("{} is outside 64..=65536", options.n_points);
        return Err(invalid("n_points", reason));
    }
    if !(1.0..=1.0e4).contains(&options.bf_mhz) {
        return Err(invalid("bf_mhz", format!("{} is outside 1..=10000", options.bf_mhz)));
    }
    if !(1.0e-3..=1.0e5).contains(&options.linewidth_hz) {
        let reason = format!("{} is outside 0.001..=100000", options.linewidth_hz);
        return Err(invalid("linewidth_hz", reason));
    }
    if !(options.min_coupling_hz.is_finite() && options.min_coupling_hz >= 0.0) {
        return Err(invalid("min_coupling_hz", "must be finite and non-negative"));
    }

    let mut signals: BTreeMap<usize, SimulatedSignal> = BTreeMap::new();
    for shift in report.shifts.iter().filter(|s| s.nucleus == options.nucleus) {
        check_finite("shift_ppm", shift.shift_ppm, MAX_ABS_PPM)?;
        signals
            .entry(shift.equivalence_class)
            .and_modify(|signal| signal.nuclei_count += 1)
            .or_insert_with(|| SimulatedSignal {
                equivalence_class: shift.equivalence_class,
                nuclei_count: 1,
                shift_ppm: shift.shift_ppm,
                couplings_hz: Vec::new(),
            });
    }
    if signals.is_empty() || signals.len() > MAX_QM_ATOMS {
        let reason = format!("the report has {} {} signals", signals.len(), options.nucleus);
        return Err(invalid("nucleus", reason));
    }
    let mut warnings = Vec::new();
    if options.apply_j_couplings && attach_couplings(report, options, &mut signals)? {
        warnings.push(
            "some coupled groups are magnetically inequivalent (AA'BB' type); their real multiplets \
             have more lines than this first-order simulation"
                .to_owned(),
        );
    }
    let mut signals: Vec<SimulatedSignal> = signals.into_values().collect();
    signals.sort_by(|a, b| b.shift_ppm.total_cmp(&a.shift_ppm));

    let step_ppm = (options.ppm_max - options.ppm_min) / (options.n_points - 1) as f64;
    let ppm: Vec<f64> =
        (0..options.n_points).map(|i| options.ppm_max - step_ppm * i as f64).collect();
    let mut intensity = vec![0.0; options.n_points];
    let half_width = 0.5 * options.linewidth_hz;
    let max_lines = MAX_TOTAL_LINES / signals.len();
    for signal in &signals {
        let area = signal.nuclei_count as f64 * half_width / std::f64::consts::PI;
        for (offset_hz, weight) in multiplet_lines(signal, options.linewidth_hz, max_lines) {
            for (value, x) in intensity.iter_mut().zip(&ppm) {
                let distance_hz = (x - signal.shift_ppm) * options.bf_mhz - offset_hz;
                *value += area * weight / (distance_hz * distance_hz + half_width * half_width);
            }
        }
    }

    if options.linewidth_hz < 2.0 * step_ppm * options.bf_mhz {
        warnings.push(format!(
            "{:.2} Hz lines are sampled every {:.2} Hz; peak heights are unreliable. Use more \
             points, a narrower window, or broader lines",
            options.linewidth_hz,
            step_ppm * options.bf_mhz
        ));
    }
    let window = options.ppm_min..=options.ppm_max;
    let outside = signals.iter().filter(|s| !window.contains(&s.shift_ppm)).count();
    if outside > 0 {
        warnings.push(format!("{outside} of {} signals lie outside the window", signals.len()));
    }
    Ok(SimulatedDftSpectrum1D {
        nucleus: options.nucleus,
        bf_mhz: options.bf_mhz,
        max_intensity: intensity.iter().copied().fold(0.0, f64::max),
        ppm,
        intensity,
        signals,
        warnings,
    })
}

/// Adds the couplings that split each signal. Returns whether any of them connects magnetically
/// inequivalent nuclei. The report may come from outside this module, so its lists are checked: the
/// work and the accuracy of [`multiplet_lines`] depend on the number of partners.
fn attach_couplings(
    report: &BoltzmannDftNmrReport,
    options: &DftSpectrumOptions,
    signals: &mut BTreeMap<usize, SimulatedSignal>,
) -> Result<bool, NmrDspError> {
    const PARAM: &str = "couplings";
    if report.couplings.len() > MAX_CLASS_COUPLINGS {
        let reason =
            format!("{} entries; expected at most {MAX_CLASS_COUPLINGS}", report.couplings.len());
        return Err(invalid(PARAM, reason));
    }
    let mut inequivalent = false;
    let mut seen = BTreeSet::new();
    for c in &report.couplings {
        if !ordered_pair(c.class_a, c.class_b).is_some_and(|pair| seen.insert(pair)) {
            let reason =
                format!("classes {} and {} are the same or listed twice", c.class_a, c.class_b);
            return Err(invalid(PARAM, reason));
        }
        check_finite("j_hz", c.j_hz, MAX_ABS_PPM)?;
        let directions = [
            (c.class_a, c.nucleus_a, c.nucleus_b, c.count_b, &c.splittings_a_hz),
            (c.class_b, c.nucleus_b, c.nucleus_a, c.count_a, &c.splittings_b_hz),
        ];
        for (class, observed, partner, partners, distinct) in directions {
            let mean = [(c.j_hz, partners)];
            let splittings = if distinct.is_empty() { &mean[..] } else { distinct.as_slice() };
            let listed = splittings.iter().fold(0_usize, |sum, (_, n)| sum.saturating_add(*n));
            if partners > MAX_QM_ATOMS || listed != partners {
                let reason = format!("{partners} partners in class pair, {listed} with a coupling");
                return Err(invalid(PARAM, reason));
            }
            let decoupled = options.proton_decoupled
                && options.nucleus != QmNucleus::H1
                && partner == QmNucleus::H1;
            if observed != options.nucleus || !partner.splits_neighbors() || decoupled {
                continue;
            }
            let Some(signal) = signals.get_mut(&class) else { continue };
            for (j, count) in splittings {
                let j = check_finite("j_hz", *j, MAX_ABS_PPM)?.abs();
                if j >= options.min_coupling_hz && j > 0.0 && *count > 0 {
                    signal.couplings_hz.push((j, *count));
                    inequivalent |= !distinct.is_empty();
                }
            }
        }
    }
    for (class, signal) in signals {
        let partners =
            signal.couplings_hz.iter().fold(0_usize, |sum, (_, n)| sum.saturating_add(*n));
        if partners > MAX_QM_ATOMS {
            let reason = format!("class {class} has {partners} partners; limit {MAX_QM_ATOMS}");
            return Err(invalid(PARAM, reason));
        }
        signal.couplings_hz.sort_by(|a, b| b.0.total_cmp(&a.0));
    }
    Ok(inequivalent)
}

/// First-order stick pattern as `(offset in Hz, weight)`, with weights summing to 1.
///
/// Lines closer than a small fraction of the linewidth are merged at their centroid. The fraction
/// grows only if the pattern would otherwise exceed `max_lines`.
fn multiplet_lines(
    signal: &SimulatedSignal,
    linewidth_hz: f64,
    max_lines: usize,
) -> Vec<(f64, f64)> {
    let mut tolerance = 0.01 * linewidth_hz;
    let mut lines = vec![(0.0, 1.0)];
    for (j, partners) in &signal.couplings_hz {
        for _ in 0..*partners {
            // Shifting two copies of a sorted list and merging keeps the result sorted.
            let mut split: Vec<(f64, f64)> = lines
                .iter()
                .flat_map(|(x, w)| [(x - 0.5 * j, 0.5 * w), (x + 0.5 * j, 0.5 * w)])
                // Halving can underflow to zero; such a line has no area and no centroid.
                .filter(|(_, w)| *w > 0.0)
                .collect();
            split.sort_by(|a, b| a.0.total_cmp(&b.0));
            lines = merge_lines(&split, tolerance);
            while lines.len() > max_lines && tolerance.is_finite() {
                tolerance *= 2.0;
                lines = merge_lines(&lines, tolerance);
            }
        }
    }
    lines
}

fn merge_lines(sorted: &[(f64, f64)], tolerance: f64) -> Vec<(f64, f64)> {
    let mut merged: Vec<(f64, f64)> = Vec::with_capacity(sorted.len());
    let mut cluster_start = f64::NEG_INFINITY;
    for &(x, w) in sorted {
        match merged.last_mut() {
            Some((center, weight)) if x - cluster_start <= tolerance => {
                let total = *weight + w;
                if total > 0.0 {
                    *center = (*center * *weight + x * w) / total;
                    *weight = total;
                }
            }
            _ => {
                merged.push((x, w));
                cluster_start = x;
            }
        }
    }
    merged
}

// ---------------------------------------------------------------------------------------------
// Local program validation
// ---------------------------------------------------------------------------------------------

/// Programs a user may point BondSmith to.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum LocalQmProgram {
    /// ORCA (`orca`).
    Orca,
    /// xTB (`xtb`).
    Xtb,
    /// CREST (`crest`).
    Crest,
    /// Gaussian 16 (`g16`).
    G16,
}

impl LocalQmProgram {
    /// Expected executable name without extension.
    #[must_use]
    pub const fn executable(self) -> &'static str {
        match self {
            Self::Orca => "orca",
            Self::Xtb => "xtb",
            Self::Crest => "crest",
            Self::G16 => "g16",
        }
    }
}

/// User-configured local program. Running it is opt-in and left to the caller.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct LocalQmRunnerSpec {
    /// Program expected at `binary_path`.
    pub program: LocalQmProgram,
    /// Path to the executable.
    pub binary_path: String,
    /// Wall-clock limit (s), `1..=86400`.
    pub timeout_s: u64,
}

/// A runner specification that passed [`validate_local_qm_binary`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ValidatedQmBinary {
    /// Program.
    pub program: LocalQmProgram,
    /// Absolute path with symbolic links resolved.
    pub canonical_path: String,
    /// Wall-clock limit (s).
    pub timeout_s: u64,
}

/// Checks a user-configured program path without running anything.
///
/// The path must be absolute, without `..`, on a local drive, free of control and shell
/// metacharacters, and name an existing executable file called like the selected program. The same
/// rules apply to the file it resolves to when it is a symbolic link. Start the program with the
/// returned path and an argument vector, never through a shell. The file can still change between
/// validation and use.
///
/// # Errors
/// Returns [`NmrDspError::InvalidParameter`] when any check fails.
pub fn validate_local_qm_binary(
    spec: &LocalQmRunnerSpec,
) -> Result<ValidatedQmBinary, NmrDspError> {
    const PARAM: &str = "binary_path";
    if !RUNNER_TIMEOUT_RANGE_S.contains(&spec.timeout_s) {
        return Err(invalid("timeout_s", format!("{} is outside 1..=86400 s", spec.timeout_s)));
    }
    let path = spec.binary_path.as_str();
    let expected = spec.program.executable();
    // Everything that can be decided from the text is, before the filesystem is touched: opening a
    // network path would already contact its server.
    check_binary_path(path, expected).map_err(|reason| invalid(PARAM, reason))?;

    let cannot_open = |error| invalid(PARAM, format!("cannot open {path:?}: {error}"));
    let canonical = Path::new(path).canonicalize().map_err(cannot_open)?;
    let metadata = canonical.metadata().map_err(cannot_open)?;
    if !metadata.is_file() || !is_executable(&canonical, &metadata) {
        return Err(invalid(PARAM, format!("{path:?} is not an executable file")));
    }
    let canonical_path =
        canonical.to_str().ok_or_else(|| invalid(PARAM, "path is not valid UTF-8"))?.to_owned();
    // Checking the link target as well stops `orca -> /bin/sh` and `orca -> /tmp/$(id)/orca`. On
    // Windows, canonical paths carry a `\\?\` prefix.
    let plain = if cfg!(windows) {
        canonical_path.strip_prefix(r"\\?\").unwrap_or(&canonical_path)
    } else {
        &canonical_path
    };
    check_binary_path(plain, expected)
        .map_err(|reason| invalid(PARAM, format!("target of the path: {reason}")))?;
    Ok(ValidatedQmBinary { program: spec.program, canonical_path, timeout_s: spec.timeout_s })
}

/// Textual checks of [`validate_local_qm_binary`]; the error is the reason.
fn check_binary_path(path: &str, expected: &str) -> Result<(), String> {
    if path.trim().is_empty() || path.len() > 4096 {
        return Err("path is empty or longer than 4096 bytes".to_owned());
    }
    if path.chars().any(char::is_control) {
        return Err("control characters are not allowed".to_owned());
    }
    // Backslashes and parentheses are ordinary in Windows paths such as `C:\Program Files (x86)`.
    let is_shell_special =
        |c: char| "|&;$`<>\"'*?!{}[]~#^%".contains(c) || (!cfg!(windows) && "\\()".contains(c));
    if let Some(c) = path.chars().find(|c| is_shell_special(*c)) {
        return Err(format!("character {c:?} is not allowed"));
    }
    let parsed = Path::new(path);
    if !parsed.is_absolute() {
        return Err(
            "use the full path to the program, not a relative path or just its name".to_owned()
        );
    }
    for component in parsed.components() {
        match component {
            Component::ParentDir => return Err("`..` is not allowed".to_owned()),
            Component::Prefix(prefix) if !matches!(prefix.kind(), Prefix::Disk(_)) => {
                return Err("network and device paths are not allowed".to_owned());
            }
            _ => {}
        }
    }
    let name = parsed.file_name().and_then(|name| name.to_str()).unwrap_or_default();
    if !names_program(name, expected) {
        return Err(format!("{name:?} does not look like the {expected} program"));
    }
    Ok(())
}

/// `xtb`, `xtb-6.7.1`, and `orca_6` name their programs; `orca_plot`, `orca-0_pwn`, `orca.sh`, and
/// `orcas` do not. Only Windows has an extension to ignore.
fn names_program(file_name: &str, expected: &str) -> bool {
    let lower = file_name.to_ascii_lowercase();
    let name = if cfg!(windows) { lower.strip_suffix(".exe").unwrap_or(&lower) } else { &lower };
    name.strip_prefix(expected).is_some_and(|version| {
        let is_separator = |c: char| matches!(c, '-' | '_' | '.');
        version.is_empty()
            || (version.starts_with(is_separator)
                && version[1..].starts_with(|c: char| c.is_ascii_digit())
                && version.ends_with(|c: char| c.is_ascii_digit())
                && version.chars().all(|c| c.is_ascii_digit() || is_separator(c)))
    })
}

#[cfg(unix)]
fn is_executable(_path: &Path, metadata: &std::fs::Metadata) -> bool {
    use std::os::unix::fs::PermissionsExt;
    metadata.permissions().mode() & 0o111 != 0
}

#[cfg(not(unix))]
fn is_executable(path: &Path, _metadata: &std::fs::Metadata) -> bool {
    path.extension().is_some_and(|extension| extension.eq_ignore_ascii_case("exe"))
}

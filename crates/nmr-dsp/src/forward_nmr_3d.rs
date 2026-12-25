//! 3D-conformer geometry-aware forward NMR shift and vicinal `3J` coupling predictor, plus an
//! optional loopback-only sidecar contract for a user-run local 3D neural model.
//!
//! # Built-in physics engine
//!
//! [`predict_nmr_3d_conformer_ensemble`] decomposes every shift into four additive terms:
//!
//! ```text
//! predicted = base_hose + ring_current + bond_anisotropy + gamma_gauche
//! ```
//!
//! * **`base_hose`**: 3-sphere topological baseline. `1H` / `13C` start from the empirical
//!   increment engine in [`crate::predict`]; nucleobase and alpha-amino-acid motifs plus `19F`,
//!   `31P`, and `15N` environments are classified here. Because those increments were fitted to
//!   solution data that already contains *rotamer-averaged* through-space effects, the average is
//!   removed from the baseline wherever the same effect is evaluated explicitly in 3D.
//! * **`ring_current`**: point-dipole aromatic ring current,
//!   `-K (3 cos^2(theta) - 1) / r^3` from each ring centroid and normal (`1H` only).
//! * **`bond_anisotropy`**: McConnell dipolar term around `C=O` and non-aromatic `C=C` bonds,
//!   referenced to the local pi-plane normal (`1H` only, from three bonds outward).
//! * **`gamma_gauche`**: steric 1,4 compression of `sp3` carbons (`13C` only).
//!
//! Vicinal `3J(H,H)` uses the generalized Karplus equation of Haasnoot, de Leeuw and Altona
//! (Tetrahedron 1980, 36, 2783) with substituent electronegativity and orientation terms.
//! Shifts and couplings are evaluated per conformer and only then Boltzmann-averaged; geometry
//! is never averaged. All populated conformers are assumed to be in fast exchange.
//!
//! These are empirical estimates, not quantum-chemical shieldings: use the reported
//! `uncertainty_ppm` when comparing candidate structures.
//!
//! # Optional local sidecar
//!
//! This crate performs no network I/O. [`build_sidecar_request`], [`validate_sidecar_url`], and
//! [`parse_sidecar_response`] define a strict JSON contract that a host application can use to
//! query a model server on the same machine. Only literal loopback hosts are accepted.

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use serde::{Deserialize, Serialize};

use crate::error::NmrDspError;
use crate::predict::{PredictAtom, PredictBond, PredictBondOrder, PredictMolecule, predict_nmr_1d};
use crate::reference::Solvent;

// ============================================================================
// Limits and Physical Constants
// ============================================================================

/// Maximum number of atoms (including explicit hydrogens) accepted per input.
pub const MAX_FORWARD_3D_ATOMS: usize = 512;

/// Maximum number of conformers accepted per ensemble.
pub const MAX_FORWARD_3D_CONFORMERS: usize = 128;

/// Maximum number of covalent bonds accepted per input.
pub const MAX_FORWARD_3D_BONDS: usize = 1024;

/// Maximum number of per-conformer detail records returned in one report. Above this the
/// per-conformer vectors are left empty (averages are unaffected) and a warning is emitted.
pub const MAX_PER_CONFORMER_RECORDS: usize = 50_000;

/// Hard ceiling (8 MiB) on a sidecar request or response body.
pub const MAX_SIDECAR_PAYLOAD_BYTES: usize = 8 * 1024 * 1024;

/// Largest accepted sidecar transport timeout (five minutes).
pub const MAX_SIDECAR_TIMEOUT_MS: u64 = 300_000;

/// Version tag carried by every sidecar request and response.
pub const SIDECAR_PROTOCOL: &str = "bondsmith.nmr3d.v1";

/// Standard ensemble temperature (K).
pub const DEFAULT_TEMPERATURE_K: f64 = 298.15;

/// Dipoles closer than this distance (Å) are evaluated at this distance.
pub const NEAR_FIELD_CAP_ANGSTROM: f64 = 1.8;

/// Molar gas constant in kcal/(mol K).
const GAS_CONSTANT_KCAL_MOL_K: f64 = 0.001_987_204_258_640_831_6;

/// Largest accepted absolute coordinate (Å).
const MAX_ABS_COORDINATE: f64 = 10_000.0;

/// Bonded atoms closer than this (Å) indicate missing or collapsed coordinates.
const MIN_BONDED_DISTANCE: f64 = 0.4;

/// Conformers at or below this population cannot affect any reported average, so undefined
/// geometry in them is ignored.
const NEGLIGIBLE_POPULATION: f64 = 1e-12;

/// Smallest summed cross product (Å^2, twice the enclosed area) that defines a ring normal.
/// Benzene has about 10; a value this small means collapsed or collinear ring atoms, whose
/// normal would be coordinate rounding noise.
const MIN_RING_CROSS_PRODUCT: f64 = 0.5;
/// Same for the pi plane at one end of a double bond, where regular geometry gives 1.2 to 3.
const MIN_PI_CROSS_PRODUCT: f64 = 0.1;

/// Benzene ring-current dipole strength (ppm Å^3). Reproduces the extra deshielding of the
/// naphthalene alpha proton relative to benzene (about `+0.48 ppm` at `3.47 Å` in plane).
const K_RING_BENZENE: f64 = 20.0;

/// McConnell strengths (ppm Å^3) about the pi-plane normal.
const K_CARBONYL: f64 = 6.0;
const K_ALKENE: f64 = 3.5;

/// Mean in-plane ring-current contribution already contained in the empirical increments for a
/// proton two bonds from a ring atom (benzylic, aryl-CHO, aryl-OH, peri).
const EMBEDDED_RING_CURRENT_NEAR: f64 = 0.45;
/// Same, for an aromatic proton three bonds from a neighboring ring (fused `beta`, biaryl).
const EMBEDDED_RING_CURRENT_FAR: f64 = 0.19;

/// Mean pi-bond anisotropy (Å^-3, multiplied by the McConnell strength) already contained in
/// the empirical increments of a proton three bonds from the pi bond. Each value is the
/// McConnell term itself, averaged over the planar or staggered rotamers of an ideal fragment.
///
/// Aryl `ortho` proton of a planar aryl carbonyl or styrene, averaged over syn and anti.
const EMBEDDED_PI_ARYL: f64 = 0.045;
/// Vinyl `beta` proton of an enone or diene, averaged over `E`/`Z` and `s-cis`/`s-trans`.
const EMBEDDED_PI_VINYL: f64 = 0.031;
/// Alkyl proton whose carbon is held syn to the pi bond (`Z` ester or amide, ring enone).
const EMBEDDED_PI_LOCKED: f64 = 0.032;
/// Same for a methine, whose proton allylic strain keeps close to the pi bond. Averaged over
/// backbone angles `phi` from -60 to -150 degrees of an L-amino acid.
const EMBEDDED_PI_LOCKED_METHINE: f64 = 0.059;
/// Alkyl proton with free rotation toward the pi bond.
const EMBEDDED_PI_ROTOR: f64 = 0.013;

/// Gamma-gauche upfield limit (ppm) for a heavily crowded `sp3` carbon.
const GAMMA_LIMIT_PPM: f64 = 5.5;
/// Saturation rate: one ideal gauche partner gives about `-3.7 ppm`, two about `-4.9 ppm`.
const GAMMA_SATURATION: f64 = 1.14;
/// Gauche 1,4 distance (Å) at which the steric proximity factor equals one.
const GAMMA_REFERENCE_DISTANCE: f64 = 3.1;
/// Rotamer-averaged gauche contribution already contained in the topological gamma increment.
const EMBEDDED_GAMMA_PER_CARBON: f64 = 1.5;

/// Every element symbol accepted on input (`D` / `T` are handled separately).
const ELEMENTS: &[&str] = &[
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl",
    "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As",
    "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In",
    "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb",
    "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl",
    "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk",
    "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh",
    "Fl", "Mc", "Lv", "Ts", "Og",
];

// ============================================================================
// Public Input Types
// ============================================================================

/// NMR-active nucleus supported by the 3D forward predictor.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub enum Nucleus3D {
    /// Proton (`1H`, TMS scale).
    #[serde(rename = "1H")]
    H1,
    /// Carbon-13 (`13C`, TMS scale).
    #[serde(rename = "13C")]
    C13,
    /// Fluorine-19 (`19F`, CFCl3 scale).
    #[serde(rename = "19F")]
    F19,
    /// Phosphorus-31 (`31P`, 85% H3PO4 scale).
    #[serde(rename = "31P")]
    P31,
    /// Nitrogen-15 (`15N`, liquid NH3 scale).
    #[serde(rename = "15N")]
    N15,
}

impl Nucleus3D {
    /// All supported nuclei in report order.
    pub const ALL: [Self; 5] = [Self::H1, Self::C13, Self::F19, Self::P31, Self::N15];

    /// Canonical ASCII label, identical to the serialized form (`"1H"`, `"13C"`, ...).
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::H1 => "1H",
            Self::C13 => "13C",
            Self::F19 => "19F",
            Self::P31 => "31P",
            Self::N15 => "15N",
        }
    }

    fn from_label(label: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|n| n.label() == label)
    }

    /// Element symbol that carries this nucleus.
    #[must_use]
    pub const fn element(self) -> &'static str {
        match self {
            Self::H1 => "H",
            Self::C13 => "C",
            Self::F19 => "F",
            Self::P31 => "P",
            Self::N15 => "N",
        }
    }

    /// Shift window (ppm) outside which an external prediction is rejected as implausible.
    const fn plausible_range(self) -> (f64, f64) {
        match self {
            Self::H1 => (-60.0, 60.0),
            Self::C13 => (-400.0, 500.0),
            Self::F19 => (-700.0, 1000.0),
            Self::P31 => (-700.0, 1600.0),
            Self::N15 => (-300.0, 1300.0),
        }
    }
}

/// Atom node of the 3D molecular graph. Hydrogens must be explicit nodes.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Atom3DNode {
    /// Caller-assigned stable atom identifier, unique within one input.
    pub id: u64,
    /// Element symbol, case-insensitive (`"C"`, `"H"`, `"Cl"`; `"D"` / `"T"` are accepted).
    pub element: String,
    /// Formal charge.
    #[serde(default)]
    pub formal_charge: i8,
}

/// Covalent bond edge of the 3D molecular graph, using 0-based atom positions.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct Bond3DEdge {
    /// 0-based index of the begin atom.
    pub begin_idx: usize,
    /// 0-based index of the end atom.
    pub end_idx: usize,
    /// Bond order: `1` single, `2` double, `3` triple, `4` aromatic.
    pub order: u8,
}

/// One 3D conformer, ordered like [`ForwardNmr3DInput::atoms`].
///
/// Populations come from `boltzmann_weight` when every conformer provides one, otherwise from
/// `rel_energy_kcal_mol` when every conformer provides one. Mixing the two is an error.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Conformer3DFrame {
    /// Cartesian coordinates in Å, one entry per atom.
    pub coordinates_angstrom: Vec<[f64; 3]>,
    /// Optional non-negative population weight (normalized internally).
    #[serde(default)]
    pub boltzmann_weight: Option<f64>,
    /// Optional energy in kcal/mol; only differences between conformers matter.
    #[serde(default)]
    pub rel_energy_kcal_mol: Option<f64>,
}

/// Molecular graph plus conformer ensemble consumed by [`predict_nmr_3d_conformer_ensemble`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ForwardNmr3DInput {
    /// Atoms, including explicit hydrogens (at most [`MAX_FORWARD_3D_ATOMS`]).
    pub atoms: Vec<Atom3DNode>,
    /// Undirected covalent bonds (at most [`MAX_FORWARD_3D_BONDS`]).
    pub bonds: Vec<Bond3DEdge>,
    /// Conformers (between 1 and [`MAX_FORWARD_3D_CONFORMERS`]).
    pub conformers: Vec<Conformer3DFrame>,
}

/// Settings for the built-in 3D forward predictor.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct ForwardNmr3DConfig {
    /// Solvent, used for exchangeable-proton baselines. Nucleobase and peptide `N-H` motifs
    /// use one tabulated value and do not depend on it.
    pub solvent: Solvent,
    /// Ensemble temperature in K, used to convert energies into populations.
    pub temperature_k: f64,
    /// Nuclei to predict. `3J(C,H)` needs both `1H` and `13C`.
    pub nuclei: Vec<Nucleus3D>,
    /// Whether vicinal couplings are predicted.
    pub include_couplings: bool,
    /// Whether per-conformer contributions are returned alongside the averages.
    pub include_per_conformer: bool,
}

impl Default for ForwardNmr3DConfig {
    fn default() -> Self {
        Self {
            solvent: Solvent::CdCl3,
            temperature_k: DEFAULT_TEMPERATURE_K,
            nuclei: Nucleus3D::ALL.to_vec(),
            include_couplings: true,
            include_per_conformer: true,
        }
    }
}

// ============================================================================
// Public Output Types
// ============================================================================

/// Shift contributions of one atom in one conformer.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ConformerShiftContribution {
    /// 0-based conformer index.
    pub conformer_index: usize,
    /// Normalized population of this conformer.
    pub boltzmann_weight: f64,
    /// Aromatic ring-current term (ppm).
    pub ring_current_delta_ppm: f64,
    /// `C=O` / `C=C` magnetic anisotropy term (ppm).
    pub anisotropy_delta_ppm: f64,
    /// Steric gamma-gauche term (ppm).
    pub gamma_gauche_delta_ppm: f64,
    /// Total shift of this conformer (ppm).
    pub predicted_ppm: f64,
}

/// Boltzmann-averaged shift prediction for one atom.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AtomShift3DPrediction {
    /// 0-based atom index.
    pub atom_index: usize,
    /// Caller-assigned [`Atom3DNode::id`].
    pub atom_id: u64,
    /// Observed nucleus.
    pub nucleus: Nucleus3D,
    /// Topological baseline (ppm), without the effects reported in the delta fields.
    pub base_hose_ppm: f64,
    /// Averaged aromatic ring-current term (ppm; negative is upfield).
    pub ring_current_delta_ppm: f64,
    /// Averaged `C=O` / `C=C` anisotropy term (ppm).
    pub anisotropy_delta_ppm: f64,
    /// Averaged steric gamma-gauche term (ppm).
    pub gamma_gauche_delta_ppm: f64,
    /// Final averaged shift (ppm).
    pub predicted_ppm: f64,
    /// Population-weighted standard deviation across conformers (ppm).
    pub conformer_std_ppm: f64,
    /// Estimated prediction uncertainty (± ppm), combining baseline, geometry, and spread.
    pub uncertainty_ppm: f64,
    /// Whether this proton exchanges with protic solvent.
    pub exchangeable: bool,
    /// Whether the value was averaged over a freely rotating methyl group.
    pub rotor_averaged: bool,
    /// Human-readable environment.
    pub environment: String,
    /// Deterministic 3-sphere environment code, independent of atom numbering.
    pub hose_code: String,
    /// Per-conformer decomposition (empty when disabled or above the record limit).
    pub per_conformer: Vec<ConformerShiftContribution>,
}

/// Type of vicinal coupling.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub enum CouplingKind3D {
    /// `3J(H,H)` over `H-X-Y-H`.
    #[serde(rename = "3J_HH")]
    HH,
    /// `3J(C,H)` over `C-X-Y-H`.
    #[serde(rename = "3J_CH")]
    CH,
}

/// Coupling contribution of one conformer.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ConformerCouplingContribution {
    /// 0-based conformer index.
    pub conformer_index: usize,
    /// Normalized population of this conformer.
    pub boltzmann_weight: f64,
    /// Signed dihedral of the listed path (degrees, `-180..=180`).
    pub dihedral_deg: f64,
    /// Coupling in this conformer (Hz).
    pub j_hz: f64,
}

/// Boltzmann-averaged vicinal coupling between two atoms.
///
/// Across a four-membered ring two atoms can be joined by several three-bond paths. Their
/// contributions are summed into this one observable coupling.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Coupling3DPrediction {
    /// Coupled nuclei.
    pub kind: CouplingKind3D,
    /// 0-based atom indices of the path `[H or C, X, Y, H]` (the first one if there are several).
    pub path: [usize; 4],
    /// Caller-assigned ids of the two coupled atoms.
    pub atom_ids: [u64; 2],
    /// Parameterization applied, with the number of paths when there is more than one.
    pub pathway: String,
    /// Averaged coupling (Hz).
    pub j_hz: f64,
    /// Population-weighted standard deviation across conformers (Hz).
    pub conformer_std_hz: f64,
    /// Whether an exchangeable `O-H` / `N-H` / `S-H` proton is involved.
    pub exchangeable: bool,
    /// Whether the value was averaged over a freely rotating methyl group.
    pub rotor_averaged: bool,
    /// Per-conformer values (empty when disabled or above the record limit). An unpopulated
    /// conformer in which the dihedral is undefined has no entry.
    pub per_conformer: Vec<ConformerCouplingContribution>,
}

/// Aromatic ring that contributed a ring current.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AromaticRing3D {
    /// 0-based ring atom indices in ring order.
    pub atom_indices: Vec<usize>,
    /// Ring-current strength relative to benzene.
    pub relative_intensity: f64,
}

/// Full result of the built-in 3D forward predictor.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ForwardNmr3DReport {
    /// Solvent used for the baseline.
    pub solvent: Solvent,
    /// Ensemble temperature (K).
    pub temperature_k: f64,
    /// Normalized conformer populations, in input order.
    pub conformer_weights: Vec<f64>,
    /// Shifts ordered by nucleus, then atom index.
    pub shifts: Vec<AtomShift3DPrediction>,
    /// Vicinal couplings ordered by kind, then path.
    pub couplings: Vec<Coupling3DPrediction>,
    /// Detected aromatic rings.
    pub aromatic_rings: Vec<AromaticRing3D>,
    /// Non-fatal input or interpretation warnings.
    pub warnings: Vec<String>,
}

// ============================================================================
// Vector Helpers
// ============================================================================

type V3 = [f64; 3];

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn scale(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}

fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}

fn unit(a: V3) -> Option<V3> {
    let n = norm(a);
    (n > 1e-9).then(|| scale(a, 1.0 / n))
}

/// Signed IUPAC dihedral `a-b-c-d` in radians, or `None` when three atoms are collinear.
fn dihedral_rad(a: V3, b: V3, c: V3, d: V3) -> Option<f64> {
    let axis = unit(sub(c, b))?;
    let normal = |v: V3| {
        Some(cross(v, axis))
            .filter(|&n| norm(n) > 1e-6)
            .and_then(unit)
    };
    let (n1, n2) = (normal(sub(b, a))?, normal(sub(c, d))?);
    Some(dot(axis, cross(n1, n2)).atan2(dot(n1, n2)))
}

/// Axially symmetric point-dipole shift `-k (3 cos^2(theta) - 1) / r^3`.
///
/// Inside [`NEAR_FIELD_CAP_ANGSTROM`] both the distance and the in-plane offset are measured
/// against the cap. This keeps the field finite and continuous, and shielding in the interior
/// of a current loop, but it is not a substitute for a full loop integral.
fn dipolar_shift(k: f64, center: V3, normal: V3, probe: V3) -> f64 {
    let v = sub(probe, center);
    let r = norm(v).max(NEAR_FIELD_CAP_ANGSTROM);
    let sin2 = ((dot(v, v) - dot(v, normal).powi(2)) / (r * r)).clamp(0.0, 1.0);
    -k * (2.0 - 3.0 * sin2) / r.powi(3)
}

// ============================================================================
// Molecular Graph
// ============================================================================

const SINGLE: u8 = 1;
const DOUBLE: u8 = 2;
const TRIPLE: u8 = 3;
const AROMATIC: u8 = 4;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Hyb {
    Sp3,
    Sp2,
    Sp,
    Aromatic,
}

#[derive(Debug)]
struct Graph {
    el: Vec<&'static str>,
    charge: Vec<i8>,
    adj: Vec<Vec<(usize, u8)>>,
    hyb: Vec<Hyb>,
    rings: Vec<AromaticRing3D>,
    aromatic_bonds: BTreeSet<(usize, usize)>,
    /// Row-major all-pairs bond distance (`u16::MAX` when disconnected).
    dist: Vec<u16>,
}

fn invalid(param: &'static str, reason: impl Into<String>) -> NmrDspError {
    NmrDspError::InvalidParameter {
        param,
        reason: reason.into(),
    }
}

fn canonical_element(raw: &str) -> Option<&'static str> {
    let t = raw.trim();
    if t.eq_ignore_ascii_case("D") || t.eq_ignore_ascii_case("T") {
        return Some("D");
    }
    ELEMENTS.iter().copied().find(|e| e.eq_ignore_ascii_case(t))
}

fn max_degree(el: &str) -> usize {
    match el {
        "H" | "D" => 1,
        "F" => 2,
        "O" => 3,
        "C" | "N" => 4,
        "B" | "P" | "S" | "Si" => 6,
        _ => 12,
    }
}

/// Largest bond-order sum toward nonmetals, for elements where exceeding it is always an error.
fn max_valence(el: &str) -> Option<u32> {
    match el {
        "O" => Some(3),
        "C" => Some(4),
        // Pentavalent nitrogen is a common way to draw nitro groups, azides, and N-oxides.
        "N" => Some(5),
        _ => None,
    }
}

fn is_nonmetal(el: &str) -> bool {
    matches!(
        el,
        "H" | "D" | "B" | "C" | "N" | "O" | "F" | "Si" | "P" | "S" | "Cl" | "Se" | "Br" | "I"
    )
}

fn key(a: usize, b: usize) -> (usize, usize) {
    if a < b { (a, b) } else { (b, a) }
}

/// Bonds of a ring given in ring order.
fn ring_bonds(ring: &[usize]) -> impl Iterator<Item = (usize, usize)> + '_ {
    (0..ring.len()).map(|k| key(ring[k], ring[(k + 1) % ring.len()]))
}

impl Graph {
    fn build(atoms: &[Atom3DNode], bonds: &[Bond3DEdge]) -> Result<Self, NmrDspError> {
        let n = atoms.len();
        if n == 0 {
            return Err(NmrDspError::EmptyInput { what: "3D atom" });
        }
        if n > MAX_FORWARD_3D_ATOMS {
            return Err(invalid(
                "atoms",
                format!("{n} atoms exceed {MAX_FORWARD_3D_ATOMS}"),
            ));
        }
        if bonds.len() > MAX_FORWARD_3D_BONDS {
            return Err(invalid(
                "bonds",
                format!("{} bonds exceed {MAX_FORWARD_3D_BONDS}", bonds.len()),
            ));
        }
        let mut ids = BTreeSet::new();
        let mut el = Vec::with_capacity(n);
        for (i, a) in atoms.iter().enumerate() {
            if !ids.insert(a.id) {
                return Err(invalid("atoms", format!("duplicate atom id {}", a.id)));
            }
            el.push(
                canonical_element(&a.element)
                    .ok_or_else(|| invalid("atoms", format!("unknown element at index {i}")))?,
            );
        }
        let mut adj = vec![Vec::new(); n];
        let mut seen = BTreeSet::new();
        for (bi, b) in bonds.iter().enumerate() {
            let (u, v) = (b.begin_idx, b.end_idx);
            if u >= n || v >= n {
                return Err(invalid(
                    "bonds",
                    format!("bond {bi} references a missing atom"),
                ));
            }
            if u == v {
                return Err(invalid(
                    "bonds",
                    format!("bond {bi} connects an atom to itself"),
                ));
            }
            if !(SINGLE..=AROMATIC).contains(&b.order) {
                return Err(invalid(
                    "bonds",
                    format!("bond {bi} has unsupported order {}", b.order),
                ));
            }
            if b.order != SINGLE && [u, v].iter().any(|&i| matches!(el[i], "H" | "D")) {
                return Err(invalid(
                    "bonds",
                    format!("bond {bi} is a multiple bond to hydrogen"),
                ));
            }
            if !seen.insert(key(u, v)) {
                return Err(invalid(
                    "bonds",
                    format!("bond {bi} duplicates an earlier bond"),
                ));
            }
            adj[u].push((v, b.order));
            adj[v].push((u, b.order));
        }
        for (i, nbrs) in adj.iter_mut().enumerate() {
            if nbrs.len() > max_degree(el[i]) {
                return Err(invalid(
                    "bonds",
                    format!("{} at index {i} has {} bonds", el[i], nbrs.len()),
                ));
            }
            // An aromatic bond counts as one, its lower bound. Dative metal bonds are ignored.
            let valence: u32 = nbrs
                .iter()
                .filter(|&&(j, _)| is_nonmetal(el[j]))
                .map(|&(_, o)| if o == AROMATIC { 1 } else { u32::from(o) })
                .sum();
            if max_valence(el[i]).is_some_and(|max| valence > max) {
                return Err(invalid(
                    "bonds",
                    format!("{} at index {i} has valence {valence}", el[i]),
                ));
            }
            nbrs.sort_unstable();
        }
        let mut g = Self {
            charge: atoms.iter().map(|a| a.formal_charge).collect(),
            hyb: vec![Hyb::Sp3; n],
            rings: Vec::new(),
            aromatic_bonds: BTreeSet::new(),
            dist: Vec::new(),
            el,
            adj,
        };
        g.compute_distances();
        g.perceive_aromatic_rings();
        g.perceive_hybridization();
        Ok(g)
    }

    fn n(&self) -> usize {
        self.el.len()
    }

    fn compute_distances(&mut self) {
        let n = self.n();
        self.dist = vec![u16::MAX; n * n];
        let mut queue = VecDeque::new();
        for s in 0..n {
            self.dist[s * n + s] = 0;
            queue.push_back(s);
            while let Some(u) = queue.pop_front() {
                let d = self.dist[s * n + u];
                for &(v, _) in &self.adj[u] {
                    if self.dist[s * n + v] == u16::MAX {
                        self.dist[s * n + v] = d + 1;
                        queue.push_back(v);
                    }
                }
            }
        }
    }

    fn distance(&self, a: usize, b: usize) -> u16 {
        self.dist[a * self.n() + b]
    }

    fn is_h(&self, i: usize) -> bool {
        matches!(self.el[i], "H" | "D")
    }

    fn heavy(&self, i: usize) -> impl Iterator<Item = (usize, u8)> + '_ {
        self.adj[i].iter().copied().filter(|&(j, _)| !self.is_h(j))
    }

    fn heavy_count(&self, i: usize) -> usize {
        self.heavy(i).count()
    }

    /// Hydrogens on `i`, counting deuterium.
    fn h_count(&self, i: usize) -> usize {
        self.adj[i].len() - self.heavy_count(i)
    }

    fn count_neighbors(&self, i: usize, el: &str) -> usize {
        self.adj[i]
            .iter()
            .filter(|&&(j, _)| self.el[j] == el)
            .count()
    }

    fn has_order(&self, i: usize, order: u8) -> bool {
        self.adj[i].iter().any(|&(_, o)| o == order)
    }

    fn is_aromatic(&self, i: usize) -> bool {
        self.hyb[i] == Hyb::Aromatic
    }

    fn is_sp3_carbon(&self, i: usize) -> bool {
        self.el[i] == "C" && self.hyb[i] == Hyb::Sp3
    }

    /// Carbon with a double bond to a terminal oxygen (or sulfur).
    fn is_acyl(&self, i: usize) -> bool {
        self.el[i] == "C"
            && self.adj[i]
                .iter()
                .any(|&(j, o)| o == DOUBLE && matches!(self.el[j], "O" | "S"))
    }

    /// Methyl group, counting deuterium (`CH2D` rotates like `CH3`).
    fn is_methyl(&self, i: usize) -> bool {
        self.is_sp3_carbon(i) && self.h_count(i) == 3
    }

    /// Whether `start` reaches `goal` within `max_edges` without visiting `blocked`.
    fn connected_avoiding(
        &self,
        start: usize,
        goal: usize,
        blocked: &[usize],
        max_edges: usize,
    ) -> bool {
        let mut frontier = vec![start];
        let mut seen: BTreeSet<usize> = blocked.iter().copied().collect();
        seen.insert(start);
        for _ in 0..max_edges {
            let mut next = Vec::new();
            for &u in &frontier {
                for &(v, _) in &self.adj[u] {
                    if v == goal {
                        return true;
                    }
                    if seen.insert(v) {
                        next.push(v);
                    }
                }
            }
            frontier = next;
        }
        false
    }

    /// Smallest ring (up to 8 members) containing bond `a-b`.
    fn bond_ring_size(&self, a: usize, b: usize) -> Option<usize> {
        let mut depth = BTreeMap::from([(a, 0usize)]);
        let mut queue = VecDeque::from([a]);
        while let Some(u) = queue.pop_front() {
            let d = depth[&u];
            if d >= 7 {
                break;
            }
            for &(v, _) in &self.adj[u] {
                if key(u, v) == key(a, b) || depth.contains_key(&v) {
                    continue;
                }
                if v == b {
                    return Some(d + 2);
                }
                depth.insert(v, d + 1);
                queue.push_back(v);
            }
        }
        None
    }

    /// Whether resonance can bring the double bond `i=j`, which leaves `region` at `i`, into it.
    fn resonates_into(&self, i: usize, j: usize, region: &[usize]) -> bool {
        // Either the bond belongs to a neighboring ring already known to be aromatic, or a
        // parallel double bond `k=l` closes a four-membered ring (biphenylene drawn with both
        // inter-ring bonds double).
        self.aromatic_bonds.contains(&key(i, j))
            || self.adj[i].iter().any(|&(k, _)| {
                region.contains(&k)
                    && self.adj[k].iter().any(|&(l, o)| {
                        o == DOUBLE
                            && !region.contains(&l)
                            && self.adj[j].iter().any(|&(m, _)| m == l)
                    })
            })
    }

    /// Pi electrons donated by `i` to an aromatic candidate `region`, or `None` if it cannot
    /// join. The answer can only change from `None` to a number as more rings are accepted.
    fn pi_electrons(&self, i: usize, region: &[usize]) -> Option<u32> {
        let doubles = || {
            self.adj[i]
                .iter()
                .filter(|&&(_, o)| o == DOUBLE)
                .map(|&(j, _)| j)
        };
        let inside = doubles().filter(|j| region.contains(j)).count();
        // Endocyclic bonds first, so that the result does not depend on the neighbor order.
        let double = doubles()
            .find(|j| region.contains(j))
            .or_else(|| doubles().next());
        let delocalized = |j: usize| region.contains(&j) || self.resonates_into(i, j, region);
        let flagged = self.has_order(i, AROMATIC);
        match self.el[i] {
            "C" | "N" if inside > 1 => None,
            "C" => {
                if self.adj[i].len() > 3 || self.has_order(i, TRIPLE) {
                    return None;
                }
                match double {
                    Some(j) if delocalized(j) => Some(1),
                    // A truly exocyclic C=X donates nothing. Inside a non-aromatic ring it is a
                    // localized double bond, like an exocyclic C=C.
                    Some(j)
                        if matches!(self.el[j], "O" | "S" | "N")
                            && self.bond_ring_size(i, j).is_none_or(|s| s > 6) =>
                    {
                        Some(0)
                    }
                    Some(_) => None,
                    None if flagged => Some(1),
                    None => match self.charge[i] {
                        -1 => Some(2),
                        1 => Some(0),
                        _ => None,
                    },
                }
            }
            "N" | "P" => match double {
                Some(j) if delocalized(j) => Some(1),
                Some(_) => None,
                None if flagged && self.adj[i].len() == 2 && self.charge[i] >= 0 => Some(1),
                None if flagged && self.charge[i] > 0 => Some(1),
                None if self.adj[i].len() <= 3 && self.charge[i] <= 0 => Some(2),
                None => None,
            },
            "O" | "S" | "Se" if self.adj[i].len() == 2 => {
                Some(if double.is_some() || self.charge[i] > 0 {
                    1
                } else {
                    2
                })
            }
            "B" if self.adj[i].len() <= 3 => Some(0),
            _ => None,
        }
    }

    fn count_pi_electrons(&self, region: &[usize]) -> Option<u32> {
        region.iter().map(|&i| self.pi_electrons(i, region)).sum()
    }

    /// Whether two rings share exactly one bond, one end of which is a lone-pair nitrogen
    /// (indolizine type).
    fn fused_at_nitrogen(&self, a: &[usize], b: &[usize]) -> bool {
        let shared: Vec<usize> = a.iter().copied().filter(|i| b.contains(i)).collect();
        let [x, y] = shared[..] else { return false };
        self.adj[x].iter().any(|&(j, _)| j == y)
            && shared
                .iter()
                .any(|&i| self.el[i] == "N" && self.adj[i].len() == 3 && !self.has_order(i, DOUBLE))
    }

    /// Hueckel test of ring `c`, given the rings accepted so far.
    fn is_aromatic_candidate(&self, rings: &[Vec<usize>], c: usize) -> bool {
        let ring = &rings[c];
        let flagged = ring_bonds(ring).all(|(a, b)| {
            self.adj[a]
                .iter()
                .any(|&(j, order)| j == b && order == AROMATIC)
        });
        flagged
            || self.count_pi_electrons(ring) == Some(6)
            // The lone pair of a bridgehead nitrogen belongs to the ten-electron perimeter of
            // both rings, so neither ring alone has to hold a sextet.
            || rings.iter().enumerate().any(|(d, other)| {
                d != c && self.fused_at_nitrogen(ring, other) && {
                    let mut union = ring.clone();
                    union.extend(other.iter().filter(|i| !ring.contains(i)));
                    self.count_pi_electrons(&union) == Some(10)
                }
            })
    }

    fn perceive_aromatic_rings(&mut self) {
        let mut found: BTreeMap<Vec<usize>, Vec<usize>> = BTreeMap::new();
        // Only planar-capable atoms can join, which keeps the search at two branches per step.
        let eligible: Vec<bool> = (0..self.n())
            .map(|i| {
                self.adj[i].len() <= 3
                    && matches!(self.el[i], "C" | "N" | "O" | "S" | "Se" | "P" | "B")
                    && (self.el[i] != "C"
                        || self.has_order(i, DOUBLE)
                        || self.has_order(i, AROMATIC)
                        || self.charge[i] != 0)
            })
            .collect();
        for start in 0..self.n() {
            if eligible[start] {
                self.extend_ring(&mut vec![start], &eligible, &mut found);
            }
        }
        // Accept rings until nothing changes: a ring may rely on double bonds drawn in a
        // neighboring aromatic ring. Acceptance is monotonic, so the order cannot matter.
        let rings: Vec<Vec<usize>> = found.into_values().collect();
        let mut accepted = vec![false; rings.len()];
        loop {
            let hits: Vec<usize> = (0..rings.len())
                .filter(|&c| !accepted[c] && self.is_aromatic_candidate(&rings, c))
                .collect();
            if hits.is_empty() {
                break;
            }
            for c in hits {
                accepted[c] = true;
                self.aromatic_bonds.extend(ring_bonds(&rings[c]));
            }
        }
        for (ring, _) in rings.into_iter().zip(accepted).filter(|(_, ok)| *ok) {
            let relative_intensity = self.ring_intensity(&ring);
            self.rings.push(AromaticRing3D {
                atom_indices: ring,
                relative_intensity,
            });
        }
    }

    /// Collects chordless five- and six-membered rings of eligible atoms.
    fn extend_ring(
        &self,
        path: &mut Vec<usize>,
        eligible: &[bool],
        found: &mut BTreeMap<Vec<usize>, Vec<usize>>,
    ) {
        let (start, last) = (path[0], path[path.len() - 1]);
        if path.len() >= 5 && self.adj[last].iter().any(|&(j, _)| j == start) {
            // Without chords, every member has exactly two neighbors inside the ring.
            let chordless = path.iter().all(|&i| {
                self.adj[i]
                    .iter()
                    .filter(|&&(j, _)| path.contains(&j))
                    .count()
                    == 2
            });
            if chordless {
                let mut sorted = path.clone();
                sorted.sort_unstable();
                found.entry(sorted).or_insert_with(|| path.clone());
            }
        }
        if path.len() == 6 {
            return;
        }
        for &(j, _) in &self.adj[last] {
            if j > start && eligible[j] && !path.contains(&j) {
                path.push(j);
                self.extend_ring(path, eligible, found);
                path.pop();
            }
        }
    }

    /// Whether a ring carbon has a localized double bond that leaves the ring, as in pyridones.
    fn has_exocyclic_double(&self, ring: &[usize]) -> bool {
        ring.iter().any(|&i| {
            self.el[i] == "C"
                && self.adj[i].iter().any(|&(j, o)| {
                    o == DOUBLE && !ring.contains(&j) && !self.aromatic_bonds.contains(&key(i, j))
                })
        })
    }

    /// Approximate ring-current strength relative to benzene.
    fn ring_intensity(&self, ring: &[usize]) -> f64 {
        let count = |el: &str| ring.iter().filter(|&&i| self.el[i] == el).count();
        let cross_conjugated = ring.iter().any(|&i| {
            self.el[i] == "C"
                && self.adj[i]
                    .iter()
                    .any(|&(j, o)| o == DOUBLE && !ring.contains(&j) && matches!(self.el[j], "O" | "S"))
        });
        if cross_conjugated {
            return 0.35;
        }
        if ring.len() == 6 {
            return (1.0 - 0.05 * count("N") as f64).max(0.7);
        }
        if count("O") > 0 {
            0.6
        } else if count("S") + count("Se") > 0 {
            0.85
        } else {
            (0.95 - 0.05 * count("N") as f64).max(0.7)
        }
    }

    fn perceive_hybridization(&mut self) {
        let aromatic: BTreeSet<usize> = self
            .rings
            .iter()
            .flat_map(|r| r.atom_indices.iter().copied())
            .collect();
        for i in 0..self.n() {
            let doubles = self.adj[i].iter().filter(|&&(_, o)| o == DOUBLE).count();
            self.hyb[i] = if aromatic.contains(&i) {
                Hyb::Aromatic
            } else if self.has_order(i, TRIPLE) || (doubles >= 2 && matches!(self.el[i], "C" | "N"))
            {
                Hyb::Sp
            } else if doubles == 1
                || self.has_order(i, AROMATIC)
                || (self.el[i] == "C" && self.charge[i] > 0)
            {
                Hyb::Sp2
            } else {
                Hyb::Sp3
            };
        }
    }

    /// Deterministic 3-sphere environment code built from sorted token multisets.
    fn hose_code(&self, center: usize) -> String {
        let token = |from: usize, to: usize, order: u8| {
            let bond = if self.aromatic_bonds.contains(&key(from, to)) {
                "*"
            } else {
                match order {
                    DOUBLE => "=",
                    TRIPLE => "#",
                    AROMATIC => "*",
                    _ => "",
                }
            };
            let charge = match self.charge[to] {
                0 => "",
                c if c > 0 => "+",
                _ => "-",
            };
            format!("{bond}{}{}{charge}", self.el[to], self.h_count(to))
        };
        let mut code = format!("{}{}", self.el[center], self.h_count(center));
        for sphere in 1..=3u16 {
            let mut tokens = Vec::new();
            for u in 0..self.n() {
                if self.is_h(u) || self.distance(center, u) != sphere - 1 {
                    continue;
                }
                for (v, o) in self.heavy(u) {
                    if self.distance(center, v) == sphere {
                        tokens.push(token(u, v, o));
                    }
                }
            }
            tokens.sort_unstable();
            code.push(if sphere == 1 { ';' } else { '/' });
            code.push_str(&tokens.join(","));
        }
        code
    }
}

// ============================================================================
// Topological Baselines
// ============================================================================

#[derive(Clone, Debug)]
struct Baseline {
    ppm: f64,
    uncertainty: f64,
    environment: String,
    exchangeable: bool,
}

fn base(ppm: f64, uncertainty: f64, environment: impl Into<String>) -> Baseline {
    Baseline {
        ppm,
        uncertainty,
        environment: environment.into(),
        exchangeable: false,
    }
}

fn nucleus_of(el: &str) -> Option<Nucleus3D> {
    Nucleus3D::ALL.into_iter().find(|n| n.element() == el)
}

/// Extra downfield shift of a hydrogen-bond-donating proton in an acceptor solvent.
fn acceptor_solvent_shift(solvent: Solvent, parent: &str, donor_acidity: f64) -> f64 {
    let strength = match solvent {
        Solvent::DmsoD6 | Solvent::DmfD7 | Solvent::PyridineD5 => 1.0,
        Solvent::AcetoneD6 | Solvent::ThfD8 => 0.6,
        Solvent::Cd3Cn => 0.25,
        _ => 0.0,
    };
    let span = if parent == "S" { 0.4 } else { donor_acidity };
    strength * span
}

fn proton_baselines(
    g: &Graph,
    solvent: Solvent,
    by_parent: &BTreeMap<u64, (f64, f64, String)>,
    out: &mut [Option<Baseline>],
) {
    for h in 0..g.n() {
        if g.el[h] != "H" {
            continue;
        }
        let Some(&(p, _)) = g.adj[h].first() else {
            out[h] = Some(base(0.9, 5.0, "Unbonded proton"));
            continue;
        };
        let mut b = match by_parent.get(&(p as u64)) {
            Some((ppm, unc, env)) => base(*ppm, *unc, env.clone()),
            None => match g.el[p] {
                "Si" => base(3.8, 0.8, "Silane SiH"),
                "P" => base(if g.has_order(p, DOUBLE) { 6.9 } else { 4.0 }, 1.5, "PH"),
                "B" => base(1.5, 2.0, "Borane BH"),
                _ => base(0.9, 5.0, "Unparameterized XH"),
            },
        };
        if matches!(g.el[p], "O" | "N" | "S") {
            b.exchangeable = true;
            let conjugated = g.is_aromatic(p)
                || g.adj[p]
                    .iter()
                    .any(|&(j, _)| g.is_aromatic(j) && g.el[p] == "O");
            let acyl = g.adj[p].iter().any(|&(j, _)| g.is_acyl(j));
            let span = match (acyl, conjugated) {
                (true, _) => 0.4,
                (false, true) => 2.9,
                (false, false) if g.el[p] == "O" => 2.3,
                _ => 0.9,
            };
            b.ppm += acceptor_solvent_shift(solvent, g.el[p], span);
        }
        out[h] = Some(b);
    }
}

/// Corrections that the additive increments lack: steric branching of methyl and methine
/// carbons (Grant-Paul type), vicinal polyoxygenation, naphthalene-type fusion carbons, and
/// alkyl protons next to heteroaromatic nitrogen.
fn refine_carbon_environments(g: &Graph, out: &mut [Option<Baseline>]) {
    let hetero = |i: usize| matches!(g.el[i], "O" | "N");
    for i in (0..g.n()).filter(|&i| g.el[i] == "C") {
        let mut carbon = 0.0;
        if g.is_sp3_carbon(i) {
            let oxygenated = g.count_neighbors(i, "O") > 0;
            for (j, _) in g.heavy(i).filter(|&(j, _)| g.is_sp3_carbon(j)) {
                carbon += match (g.h_count(i), g.heavy_count(j)) {
                    (3, 3) => -1.1,
                    (3, 4) => -3.4,
                    (1, 3..) => -5.0,
                    _ => 0.0,
                };
                if oxygenated {
                    carbon -= 3.7 * g.heavy(j).filter(|&(k, _)| k != i && hetero(k)).count() as f64;
                }
            }
            let azoles: Vec<usize> = g
                .heavy(i)
                .map(|(j, _)| j)
                .filter(|&j| g.el[j] == "N" && g.is_aromatic(j))
                .collect();
            if !azoles.is_empty() {
                // One free (not acylated) nitrogen is enough for the full effect.
                let acylated = azoles
                    .iter()
                    .all(|&n| g.heavy(n).any(|(j, _)| g.is_acyl(j)));
                let geminal = g.heavy(i).filter(|&(j, _)| hetero(j)).count() > 1;
                let shift = match (acylated, geminal) {
                    (false, false) => 1.3,
                    (true, true) => 0.0,
                    _ => 0.5,
                };
                for &(h, _) in g.adj[i].iter().filter(|&&(h, _)| g.el[h] == "H") {
                    if let Some(b) = &mut out[h] {
                        b.ppm += shift;
                    }
                }
            }
        }
        let carbocycles = g.rings.iter().filter(|r| {
            r.atom_indices.len() == 6
                && r.atom_indices.contains(&i)
                && r.atom_indices.iter().all(|&j| g.el[j] == "C")
        });
        if carbocycles.count() >= 2 {
            carbon -= 7.0;
        }
        if let Some(b) = out[i].as_mut().filter(|_| carbon != 0.0) {
            b.ppm += carbon;
            b.uncertainty = b.uncertainty.max(5.0);
        }
    }
}

/// Sets the baseline of `i` (and its attached protons through `h_ppm`) for a recognized motif.
fn assign_motif(
    g: &Graph,
    out: &mut [Option<Baseline>],
    i: usize,
    ppm: f64,
    uncertainty: f64,
    h: Option<(f64, f64)>,
    label: &str,
) {
    if nucleus_of(g.el[i]).is_some() {
        out[i] = Some(base(ppm, uncertainty, label));
    }
    let Some((h_ppm, h_unc)) = h else { return };
    for &(j, _) in &g.adj[i] {
        if g.el[j] == "H" {
            let mut b = base(h_ppm, h_unc, label);
            b.exchangeable = g.el[i] != "C";
            out[j] = Some(b);
        }
    }
}

/// Exocyclic neighbor of ring atom `i` with element `el`.
fn exocyclic(g: &Graph, i: usize, ring: &[usize], el: &str) -> Option<usize> {
    g.adj[i]
        .iter()
        .map(|&(j, _)| j)
        .find(|&j| !ring.contains(&j) && g.el[j] == el)
}

/// Walks a 6-ring from `start` through `second` and returns all six atoms in order.
fn ring_order(ring: &[usize], start: usize, second: usize) -> Option<Vec<usize>> {
    let len = ring.len();
    let s = ring.iter().position(|&x| x == start)?;
    let forward = ring[(s + 1) % len] == second;
    if !forward && ring[(s + len - 1) % len] != second {
        return None;
    }
    Some(
        (0..len)
            .map(|k| {
                ring[if forward {
                    (s + k) % len
                } else {
                    (s + len - k) % len
                }]
            })
            .collect(),
    )
}

/// Purine-type bicycles: adenine, guanine, hypoxanthine, and xanthine.
fn purine_motifs(g: &Graph, out: &mut [Option<Baseline>]) {
    for r5 in g
        .rings
        .iter()
        .map(|r| &r.atom_indices)
        .filter(|r| r.len() == 5)
    {
        for r6 in g
            .rings
            .iter()
            .map(|r| &r.atom_indices)
            .filter(|r| r.len() == 6)
        {
            let shared: Vec<usize> = r5.iter().copied().filter(|i| r6.contains(i)).collect();
            let [a, b] = shared[..] else { continue };
            for (c4, c5) in [(a, b), (b, a)] {
                // Six-ring order: C4, C5, C6, N1, C2, N3. Five-ring order: C4, C5, N7, C8, N9.
                let (Some(six), Some(five)) = (ring_order(r6, c4, c5), ring_order(r5, c4, c5))
                else {
                    continue;
                };
                let elements = |v: &[usize]| v.iter().map(|&i| g.el[i]).collect::<String>();
                if elements(&six) != "CCCNCN" || elements(&five) != "CCNCN" {
                    continue;
                }
                let (c6, n1, c2, n3) = (six[2], six[3], six[4], six[5]);
                let (n7, c8, n9) = (five[2], five[3], five[4]);
                let amino6 = exocyclic(g, c6, r6, "N");
                let oxo6 = exocyclic(g, c6, r6, "O").is_some();
                let amino2 = exocyclic(g, c2, r6, "N");
                let oxo2 = exocyclic(g, c2, r6, "O").is_some();
                // Order: C2, C4, C5, C6, C8, N1, N3, H2, H8.
                let (name, v) = if let Some(n6) = amino6 {
                    assign_motif(g, out, n6, 82.0, 6.0, Some((6.6, 1.0)), "Adenine 6-NH2");
                    (
                        "Adenine",
                        [152.8, 149.5, 119.3, 156.0, 140.0, 223.0, 214.0, 8.2, 8.2],
                    )
                } else if oxo6 && oxo2 {
                    (
                        "Xanthine",
                        [151.6, 148.7, 107.5, 155.4, 141.5, 150.0, 113.0, 8.0, 7.6],
                    )
                } else if oxo6 && amino2.is_some() {
                    (
                        "Guanine",
                        [153.9, 151.5, 117.0, 157.5, 136.8, 147.0, 165.0, 8.0, 7.9],
                    )
                } else if oxo6 {
                    (
                        "Hypoxanthine",
                        [146.0, 148.4, 124.5, 157.0, 139.0, 175.0, 213.0, 8.1, 8.2],
                    )
                } else {
                    continue;
                };
                if let (Some(n2), true) = (amino2, name == "Guanine") {
                    assign_motif(g, out, n2, 74.0, 6.0, Some((6.4, 0.8)), "Guanine 2-NH2");
                }
                let mut set = |i: usize, atom: &str, ppm: f64, h: Option<(f64, f64)>| {
                    let unc = if g.el[i] == "N" { 10.0 } else { 2.5 };
                    assign_motif(g, out, i, ppm, unc, h, &format!("{name} {atom}"));
                };
                set(c2, "C2", v[0], Some((v[7], 0.25)));
                set(c4, "C4", v[1], None);
                set(c5, "C5", v[2], None);
                set(c6, "C6", v[3], None);
                set(c8, "C8", v[4], Some((v[8], 0.25)));
                set(n1, "N1", v[5], Some((11.5, 1.2)));
                set(n3, "N3", v[6], Some((11.5, 1.2)));
                for (i, atom) in [(n7, "N7"), (n9, "N9")] {
                    // The substituted nitrogen is pyrrole-like, the bare one pyridine-like.
                    let ppm = if g.adj[i].len() == 3 { 168.0 } else { 232.0 };
                    set(i, atom, ppm, Some((12.6, 1.0)));
                }
            }
        }
    }
}

/// Uracil, thymine, and cytosine.
fn pyrimidine_motifs(g: &Graph, out: &mut [Option<Baseline>]) {
    for ring in g
        .rings
        .iter()
        .map(|r| &r.atom_indices)
        .filter(|r| r.len() == 6)
    {
        for (&start, &second) in ring.iter().flat_map(|a| ring.iter().map(move |b| (a, b))) {
            // Order: N1, C2, N3, C4, C5, C6.
            let Some(p) = ring_order(ring, start, second) else {
                continue;
            };
            if p.iter().map(|&i| g.el[i]).collect::<String>() != "NCNCCC"
                || exocyclic(g, p[1], ring, "O").is_none()
                || p[3..].iter().any(|&i| {
                    g.adj[i].iter().any(|&(j, _)| {
                        // Benzo- or purine-fused rings are different chromophores.
                        !ring.contains(&j)
                            && g.is_aromatic(j)
                            && g.aromatic_bonds.contains(&key(i, j))
                    })
                })
                || g.heavy_count(p[5]) > 2
            {
                continue;
            }
            let oxo4 = exocyclic(g, p[3], ring, "O").is_some();
            let amino4 = exocyclic(g, p[3], ring, "N");
            let methyl5 = exocyclic(g, p[4], ring, "C").filter(|&c| g.is_methyl(c));
            // Order: N1, C2, N3, C4, C5, C6, H5, H6.
            let (name, v) = if oxo4 && methyl5.is_some() {
                (
                    "Thymine",
                    [143.0, 151.2, 157.0, 164.4, 110.6, 137.2, 0.0, 7.5],
                )
            } else if oxo4 {
                (
                    "Uracil",
                    [144.0, 151.4, 158.0, 164.3, 102.5, 141.6, 5.75, 7.7],
                )
            } else if let Some(n4) = amino4 {
                assign_motif(g, out, n4, 97.0, 6.0, Some((7.2, 0.9)), "Cytosine 4-NH2");
                (
                    "Cytosine",
                    [151.0, 156.6, 197.0, 166.0, 95.8, 142.0, 5.85, 7.7],
                )
            } else {
                continue;
            };
            if let Some(m) = methyl5 {
                assign_motif(g, out, m, 12.4, 1.5, Some((1.88, 0.15)), "Pyrimidine 5-CH3");
            }
            for (k, atom) in ["N1", "C2", "N3", "C4", "C5", "C6"].iter().enumerate() {
                if k == 4
                    && ["F", "Cl", "Br", "I", "N", "O", "S"]
                        .iter()
                        .any(|el| exocyclic(g, p[4], ring, el).is_some())
                {
                    continue;
                }
                let h = match k {
                    0 | 2 => Some((11.2, 1.2)),
                    4 => Some((v[6], 0.25)),
                    5 => Some((v[7], 0.25)),
                    _ => None,
                };
                let unc = if k == 0 || k == 2 { 8.0 } else { 2.5 };
                assign_motif(g, out, p[k], v[k], unc, h, &format!("{name} {atom}"));
            }
        }
    }
}

/// Alpha-amino-acid and peptide backbone motif (`N-CA(H)-C(=O)[O,N]`), random-coil values.
fn amino_acid_motifs(g: &Graph, out: &mut [Option<Baseline>]) {
    for ca in 0..g.n() {
        if !g.is_sp3_carbon(ca) || g.h_count(ca) == 0 {
            continue;
        }
        let nitrogen = g.heavy(ca).map(|(j, _)| j).find(|&j| {
            g.el[j] == "N" && g.hyb[j] == Hyb::Sp3 && g.heavy(j).all(|(k, _)| g.el[k] == "C")
        });
        let carbonyl = g.heavy(ca).map(|(j, _)| j).find(|&j| {
            g.is_acyl(j)
                && g.adj[j]
                    .iter()
                    .any(|&(k, o)| o == SINGLE && matches!(g.el[k], "O" | "N"))
        });
        let (Some(n), Some(co)) = (nitrogen, carbonyl) else {
            continue;
        };
        let ring = g.bond_ring_size(n, ca);
        if ring.is_some_and(|s| s < 5) {
            continue;
        }
        let side: Vec<usize> = g
            .heavy(ca)
            .map(|(j, _)| j)
            .filter(|&j| j != n && j != co)
            .collect();
        // (label, CA, HA, backbone 15N)
        let (label, ca_ppm, ha_ppm, n_ppm) = match side[..] {
            [] => ("Gly", 45.2, 3.96, 109.0),
            [cb] if g.is_sp3_carbon(cb) => {
                let beta: Vec<usize> = g.heavy(cb).map(|(j, _)| j).filter(|&j| j != ca).collect();
                let has = |el: &str| beta.iter().any(|&j| g.el[j] == el);
                if ring == Some(5) {
                    ("Pro", 63.3, 4.42, 136.0)
                } else if beta.is_empty() {
                    ("Ala", 52.5, 4.32, 124.0)
                } else if has("O") && beta.len() >= 2 {
                    ("Thr-type", 61.8, 4.35, 114.0)
                } else if has("O") {
                    ("Ser-type", 58.3, 4.47, 116.0)
                } else if has("S") {
                    ("Cys-type", 57.5, 4.6, 119.0)
                } else if beta.len() >= 2 {
                    ("Val/Ile-type", 61.7, 4.13, 120.0)
                } else if beta.iter().any(|&j| g.is_aromatic(j)) {
                    ("Phe/Tyr/Trp/His-type", 57.5, 4.63, 120.3)
                } else if beta.iter().any(|&j| g.is_acyl(j)) {
                    ("Asp/Asn-type", 53.8, 4.68, 120.0)
                } else {
                    ("Leu/Lys-type", 55.9, 4.34, 121.0)
                }
            }
            [cb] if g.is_aromatic(cb) => ("Phenylglycine-type", 57.5, 5.4, 120.0),
            _ => continue,
        };
        let acylated = g.heavy(n).any(|(j, _)| j != ca && g.is_acyl(j));
        let (d_ca, d_ha) = if acylated { (0.0, 0.0) } else { (-1.0, -0.5) };
        let h = Some((ha_ppm + d_ha, 0.25));
        assign_motif(
            g,
            out,
            ca,
            ca_ppm + d_ca,
            2.0,
            h,
            &format!("Amino acid CA/HA ({label})"),
        );
        if g.adj[co]
            .iter()
            .any(|&(k, o)| o == SINGLE && g.el[k] == "N")
        {
            assign_motif(g, out, co, 175.0, 2.5, None, "Peptide C=O");
        }
        if acylated {
            let amide = format!("Peptide backbone NH ({label})");
            assign_motif(g, out, n, n_ppm, 5.0, Some((8.1, 0.5)), &amide);
        }
    }
}

fn fluorine_baseline(g: &Graph, f: usize) -> Baseline {
    let Some(&(c, _)) = g.adj[f].first() else {
        return base(-120.0, 15.0, "Fluoride anion");
    };
    let hetero = |i: usize, el: &str| g.count_neighbors(i, el);
    match g.el[c] {
        "C" => {}
        "S" if hetero(c, "F") >= 4 => return base(68.0, 15.0, "SF5/SF6"),
        "S" => return base(62.0, 12.0, "Sulfonyl fluoride"),
        "P" => return base(-72.0, 12.0, "P-F"),
        "B" => return base(-150.0, 8.0, "B-F"),
        "Si" => return base(-160.0, 15.0, "Si-F"),
        "N" => return base(-20.0, 60.0, "N-F"),
        _ => return base(-150.0, 80.0, "Unparameterized X-F"),
    }
    if g.is_aromatic(c) {
        return aryl_fluoride_baseline(g, f, c);
    }
    let n_f = hetero(c, "F");
    let others: Vec<usize> = g
        .heavy(c)
        .map(|(j, _)| j)
        .filter(|&j| g.el[j] != "F")
        .collect();
    let aryl = others.iter().any(|&j| g.is_aromatic(j));
    let perfluoro = others
        .iter()
        .any(|&j| g.el[j] == "C" && hetero(j, "F") >= 2);
    let next = |el: &str| others.iter().any(|&j| g.el[j] == el);
    let acyl_next = others.iter().any(|&j| g.is_acyl(j));
    if g.is_acyl(c) {
        return base(if aryl { 17.0 } else { 40.0 }, 12.0, "Acyl fluoride");
    }
    if g.hyb[c] == Hyb::Sp2 {
        return if n_f >= 2 {
            base(-86.0, 12.0, "Vinylidene =CF2")
        } else {
            base(-115.0, 15.0, "Vinyl fluoride")
        };
    }
    match n_f {
        4 => base(-62.5, 3.0, "CF4"),
        3 if perfluoro => base(-81.5, 4.0, "Perfluoroalkyl CF3"),
        3 if aryl => base(-62.7, 2.0, "Aryl-CF3"),
        3 if acyl_next => base(-75.5, 3.0, "Trifluoroacetyl CF3"),
        3 if next("S") => {
            let sulfonyl = others
                .iter()
                .any(|&j| g.el[j] == "S" && g.has_order(j, DOUBLE));
            base(if sulfonyl { -77.0 } else { -42.0 }, 4.0, "S-CF3")
        }
        3 if next("O") => base(-58.0, 3.0, "O-CF3"),
        3 if next("N") => base(-58.0, 6.0, "N-CF3"),
        3 => {
            let geminal_o = others.iter().any(|&j| hetero(j, "O") + hetero(j, "N") > 0);
            base(if geminal_o { -76.5 } else { -66.0 }, 4.0, "Alkyl-CF3")
        }
        2 if perfluoro => base(-122.0, 7.0, "Perfluoroalkyl CF2"),
        2 if next("O") => base(-82.0, 6.0, "O-CF2"),
        2 if g.h_count(c) > 0 => base(if aryl { -111.0 } else { -116.0 }, 5.0, "CHF2"),
        2 => base(-97.0, 8.0, "Alkyl CF2"),
        _ => match others.len() {
            0 => base(-271.0, 5.0, "Fluoromethane"),
            1 if aryl => base(-207.0, 5.0, "Benzylic CH2F"),
            1 => base(-219.0, 7.0, "Primary alkyl fluoride"),
            2 => base(-175.0, 11.0, "Secondary alkyl fluoride"),
            _ => base(-140.0, 14.0, "Tertiary alkyl fluoride"),
        },
    }
}

fn aryl_fluoride_baseline(g: &Graph, f: usize, c: usize) -> Baseline {
    let mut ppm = -113.2;
    let Some(ring) = g
        .rings
        .iter()
        .map(|r| &r.atom_indices)
        .find(|r| r.contains(&c))
    else {
        return base(ppm, 12.0, "Aryl fluoride");
    };
    if ring.len() == 5 {
        return base(-130.0, 25.0, "5-ring heteroaryl fluoride");
    }
    let pos = ring.iter().position(|&i| i == c).unwrap_or(0);
    let mut heteroaryl = false;
    for (k, &i) in ring.iter().enumerate() {
        let d = pos.abs_diff(k).min(6 - pos.abs_diff(k));
        let slot = |ortho: f64, meta: f64, para: f64| match d {
            1 => ortho,
            2 => meta,
            3 => para,
            _ => 0.0,
        };
        if g.el[i] == "N" {
            heteroaryl = true;
            ppm += slot(45.0, -14.0, 9.0);
        }
        for (j, _) in g.heavy(i) {
            if ring.contains(&j) || j == f {
                continue;
            }
            let nitro = g.el[j] == "N" && g.count_neighbors(j, "O") >= 2;
            ppm += match g.el[j] {
                "F" => slot(-25.5, 3.0, -6.6),
                "Cl" | "Br" | "I" => slot(-2.5, 2.0, -2.5),
                "N" if nitro => slot(-6.0, 3.5, 10.5),
                "O" | "N" => slot(-22.0, 1.0, -12.0),
                "C" if g.is_acyl(j) || g.hyb[j] == Hyb::Sp || g.count_neighbors(j, "F") == 3 => {
                    slot(0.0, 1.5, 7.5)
                }
                "C" => slot(-4.5, 0.0, -4.5),
                _ => 0.0,
            };
        }
    }
    base(
        ppm,
        6.0,
        if heteroaryl {
            "Heteroaryl fluoride"
        } else {
            "Aryl fluoride"
        },
    )
}

fn phosphorus_baseline(g: &Graph, p: usize) -> Baseline {
    let count = |el: &str| g.count_neighbors(p, el);
    let chalcogen = |el: &str| {
        g.adj[p].iter().any(|&(j, o)| {
            g.el[j] == el && (o == DOUBLE || (g.charge[j] < 0 && g.adj[j].len() == 1))
        })
    };
    let aryl = g.heavy(p).filter(|&(j, _)| g.is_aromatic(j)).count();
    let degree = g.adj[p].len();
    let (n_o, n_n, n_c, n_h) = (count("O"), count("N"), count("C"), g.h_count(p));
    if g.is_aromatic(p) {
        return base(190.0, 40.0, "Phosphinine/phosphole P");
    }
    if count("F") == 6 {
        return base(-144.5, 3.0, "Hexafluorophosphate");
    }
    if chalcogen("S") || chalcogen("Se") {
        return match n_o + n_n {
            0 => base(43.0, 10.0, "Phosphine sulfide"),
            _ if n_c > 0 => base(85.0, 15.0, "Thiophosphonate"),
            _ => base(62.0, 10.0, "Thiophosphate"),
        };
    }
    if chalcogen("O") {
        if count("Cl") > 0 {
            return base(10.0, 20.0, "Phosphoryl chloride");
        }
        let anhydride = g
            .heavy(p)
            .filter(|&(o, _)| g.el[o] == "O" && g.heavy(o).any(|(q, _)| q != p && g.el[q] == "P"))
            .count();
        let aryl_ester = g
            .heavy(p)
            .filter(|&(o, _)| g.el[o] == "O" && g.heavy(o).any(|(q, _)| g.is_aromatic(q)))
            .count();
        let esters = g
            .heavy(p)
            .filter(|&(o, _)| g.el[o] == "O" && g.heavy_count(o) == 2)
            .count();
        return match (n_o, n_n, n_c) {
            (4, _, _) if anhydride >= 2 => base(-22.0, 3.0, "Polyphosphate (internal)"),
            (4, _, _) if anhydride == 1 => base(-10.5, 3.0, "Pyrophosphate"),
            (4, _, _) => {
                let ppm = if esters <= 1 { 2.0 } else { -0.5 } - 5.6 * aryl_ester as f64;
                base(ppm, 3.0, "Phosphate")
            }
            (3, _, 1) => base(if aryl > 0 { 19.0 } else { 31.0 }, 5.0, "Phosphonate"),
            (3, 0, 0) if n_h > 0 => base(7.5, 3.0, "H-phosphonate"),
            (_, 1.., 0) => base(6.0 + 9.0 * (n_n as f64 - 1.0), 6.0, "Phosphoramidate"),
            (2, _, 2) => base(if aryl > 0 { 33.0 } else { 53.0 }, 8.0, "Phosphinate"),
            _ if n_c == 3 => base(47.0 - 6.0 * aryl as f64, 6.0, "Phosphine oxide"),
            _ => base(25.0, 15.0, "Phosphoryl"),
        };
    }
    if degree == 4 && g.charge[p] > 0 && n_c == 4 {
        return base(33.0 - 2.5 * aryl as f64, 5.0, "Phosphonium");
    }
    if degree == 4 && g.has_order(p, DOUBLE) {
        return base(18.0, 10.0, "Phosphorus ylide / iminophosphorane");
    }
    if degree >= 5 {
        return base(-55.0, 30.0, "Pentacoordinate phosphorus");
    }
    if degree == 4 {
        return base(25.0, 30.0, "Four-coordinate phosphorus");
    }
    let n_cl = count("Cl");
    if n_cl > 0 {
        let ppm = match n_cl {
            1 => 85.0 + 45.0 * (n_o + n_n) as f64,
            2 => 165.0,
            _ => 219.0,
        };
        return base(ppm, 15.0, "Chlorophosphine");
    }
    match (n_o, n_n) {
        (3, 0) => base(140.0 - 4.0 * aryl as f64, 6.0, "Phosphite"),
        (2, 1) => base(148.0, 5.0, "Phosphoramidite"),
        (_, 1..) => base(122.0 - 25.0 * n_c as f64, 20.0, "Aminophosphine"),
        (2, 0) => base(165.0, 15.0, "Phosphonite"),
        (1, 0) => base(115.0, 15.0, "Phosphinite"),
        _ => {
            // Group contributions relative to trimethylphosphine (-62 ppm).
            let mut ppm = -62.0;
            for (j, _) in g.heavy(p) {
                ppm += if g.is_aromatic(j) {
                    18.8
                } else {
                    match g.heavy_count(j).saturating_sub(1) {
                        0 => 0.0,
                        1 => 11.0,
                        2 => 26.0,
                        _ => 41.5,
                    }
                };
            }
            ppm += [0.0, -37.0, -102.0, -178.0][n_h.min(3)];
            base(ppm, 9.0, "Phosphine")
        }
    }
}

fn nitrogen_baseline(g: &Graph, n: usize) -> Baseline {
    let heavy: Vec<(usize, u8)> = g.heavy(n).collect();
    let count = |el: &str| heavy.iter().filter(|&&(j, _)| g.el[j] == el).count();
    let n_h = g.h_count(n);
    let aryl = heavy.iter().filter(|&&(j, _)| g.is_aromatic(j)).count();
    if g.is_aromatic(n) {
        return aromatic_nitrogen_baseline(g, n);
    }
    let nitro_o = heavy
        .iter()
        .filter(|&&(j, o)| {
            g.el[j] == "O" && g.adj[j].len() == 1 && (o == DOUBLE || g.charge[j] < 0)
        })
        .count();
    if nitro_o >= 2 {
        return base(if aryl > 0 { 370.0 } else { 380.0 }, 6.0, "Nitro");
    }
    if g.has_order(n, TRIPLE) {
        return match (heavy.len(), count("C")) {
            (1, 1) => {
                let c = heavy[0].0;
                let conjugated = g.heavy(c).any(|(j, _)| j != n && g.hyb[j] != Hyb::Sp3);
                base(if conjugated { 256.0 } else { 245.0 }, 7.0, "Nitrile")
            }
            (_, 2) => base(168.0, 12.0, "Isonitrile"),
            _ => base(280.0, 50.0, "Diazonium/dinitrogen"),
        };
    }
    if count("N") > 0 && (g.hyb[n] == Hyb::Sp || heavy.iter().any(|&(j, _)| g.hyb[j] == Hyb::Sp)) {
        return if g.hyb[n] == Hyb::Sp {
            base(248.0, 15.0, "Azide (central N)")
        } else if heavy.len() == 1 {
            base(208.0, 15.0, "Azide (terminal N)")
        } else {
            base(75.0, 20.0, "Azide (attached N)")
        };
    }
    let doubles: Vec<usize> = heavy
        .iter()
        .filter(|&&(_, o)| o == DOUBLE)
        .map(|&(j, _)| j)
        .collect();
    if !doubles.is_empty() {
        if doubles.iter().any(|&j| g.el[j] == "N") {
            return base(505.0, 25.0, "Azo");
        }
        if doubles.iter().any(|&j| g.el[j] == "O") {
            return base(900.0, 80.0, "Nitroso");
        }
        if doubles.iter().any(|&j| g.el[j] == "C") {
            if doubles
                .iter()
                .any(|&j| g.el[j] == "C" && g.count_neighbors(j, "N") >= 2)
            {
                return base(150.0, 55.0, "Amidine/guanidine C=N");
            }
            if g.charge[n] > 0 {
                return base(220.0, 30.0, "Iminium");
            }
            if count("O") > 0 {
                return base(360.0, 20.0, "Oxime");
            }
            return base(320.0, 18.0, "Imine/hydrazone C=N");
        }
        return base(110.0, 60.0, "Unparameterized X=N");
    }
    let acyl: Vec<usize> = heavy
        .iter()
        .map(|&(j, _)| j)
        .filter(|&j| g.is_acyl(j))
        .collect();
    if acyl.len() >= 2 {
        return base(165.0, 18.0, "Imide");
    }
    if let Some(&c) = acyl.first() {
        let other = |el: &str| {
            g.adj[c]
                .iter()
                .any(|&(k, o)| k != n && o == SINGLE && g.el[k] == el)
        };
        if other("N") {
            return base(82.0, 14.0, "Urea");
        }
        if other("O") {
            return base(84.0, 10.0, "Carbamate");
        }
        let ppm = match (aryl, n_h) {
            (1.., _) => 133.0,
            (_, 2) => 108.0,
            (_, 1) => 118.0,
            _ => 112.0,
        };
        return base(ppm, 9.0, "Amide");
    }
    if heavy
        .iter()
        .any(|&(j, _)| g.el[j] == "S" && g.has_order(j, DOUBLE))
    {
        return base(98.0, 10.0, "Sulfonamide");
    }
    if heavy.iter().any(|&(j, _)| {
        g.el[j] == "C" && g.adj[j].iter().any(|&(k, o)| o == DOUBLE && g.el[k] == "N")
    }) {
        return base(82.0, 14.0, "Amidine/guanidine C-N");
    }
    if count("N") > 0 {
        return base(60.0, 25.0, "Hydrazine-type N-N");
    }
    if count("O") > 0 {
        return base(105.0, 20.0, "Hydroxylamine-type N-O");
    }
    if aryl > 0 {
        return base(57.0 + 16.0 * (aryl as f64 - 1.0), 9.0, "Aniline");
    }
    // Alkylamine: the shift grows with the number of beta carbons.
    let beta: usize = heavy
        .iter()
        .filter(|&&(j, _)| g.el[j] == "C")
        .map(|&(j, _)| {
            g.heavy(j)
                .filter(|&(k, _)| k != n && g.el[k] == "C")
                .count()
        })
        .sum();
    let (start, step) = match heavy.len() {
        0 => (0.0, 0.0),
        1 => (5.0, 18.0),
        2 => (8.0, 18.0),
        _ => (13.0, 12.0),
    };
    let protonated = if g.charge[n] > 0 {
        if heavy.is_empty() { 22.0 } else { 7.0 }
    } else {
        0.0
    };
    let label = if g.charge[n] > 0 { "Ammonium" } else { "Amine" };
    base(start + step * beta as f64 + protonated, 12.0, label)
}

fn aromatic_nitrogen_baseline(g: &Graph, n: usize) -> Baseline {
    let three_coordinate = g.adj[n].len() == 3;
    // A bridgehead nitrogen is described by its most nitrogen-rich five-membered ring.
    let priority = |r: &&Vec<usize>| {
        let nitrogens = r.iter().filter(|&&i| g.el[i] == "N").count();
        let adjacent = g.adj[n]
            .iter()
            .filter(|&&(j, _)| g.el[j] == "N" && r.contains(&j))
            .count();
        (r.len() == 5, nitrogens, adjacent)
    };
    let Some(ring) = g
        .rings
        .iter()
        .map(|r| &r.atom_indices)
        .filter(|r| r.contains(&n))
        .max_by_key(priority)
    else {
        return base(200.0, 80.0, "Aromatic N");
    };
    let ring_nbr = |el: &str| {
        g.adj[n]
            .iter()
            .any(|&(j, _)| ring.contains(&j) && g.el[j] == el)
    };
    let count = |el: &str| ring.iter().filter(|&&i| g.el[i] == el).count();
    if ring.len() == 5 {
        let fused = g.adj[n].iter().any(|&(j, _)| {
            g.rings
                .iter()
                .any(|r| r.atom_indices.len() == 6 && r.atom_indices.contains(&j))
        });
        if three_coordinate || g.charge[n] < 0 {
            return match (count("N"), ring_nbr("N")) {
                (1, _) => base(if fused { 133.0 } else { 146.0 }, 8.0, "Pyrrole-type N"),
                (2, true) => base(205.0, 12.0, "Pyrazole N1"),
                (2, false) => base(168.0, 10.0, "Imidazole N1"),
                _ => base(235.0, 30.0, "Azole N (substituted)"),
            };
        }
        return if count("N") >= 3 {
            base(335.0, 45.0, "Triazole/tetrazole N")
        } else if count("O") > 0 {
            base(
                if ring_nbr("O") { 380.0 } else { 253.0 },
                12.0,
                "Oxazole/isoxazole N",
            )
        } else if count("S") > 0 {
            base(
                if ring_nbr("S") { 298.0 } else { 323.0 },
                12.0,
                "Thiazole/isothiazole N",
            )
        } else if ring_nbr("N") {
            base(300.0, 12.0, "Pyrazole N2")
        } else {
            base(250.0, 12.0, "Imidazole N3")
        };
    }
    if three_coordinate {
        if ring_exocyclic_oxide(g, n) {
            return base(291.0, 12.0, "Azine N-oxide");
        }
        return if g.charge[n] > 0 {
            base(207.0, 14.0, "Pyridinium-type N")
        } else {
            base(162.0, 22.0, "Pyridone-type N")
        };
    }
    let pos = ring.iter().position(|&i| i == n).unwrap_or(0);
    let mut ppm = 317.0;
    for (k, &i) in ring.iter().enumerate() {
        if g.el[i] == "N" && i != n {
            ppm += match pos.abs_diff(k).min(6 - pos.abs_diff(k)) {
                1 => 83.0,
                2 => -20.0,
                _ => 17.0,
            };
        }
    }
    base(ppm, 14.0, "Azine N")
}

fn ring_exocyclic_oxide(g: &Graph, n: usize) -> bool {
    g.adj[n]
        .iter()
        .any(|&(j, _)| g.el[j] == "O" && g.adj[j].len() == 1)
}

/// Builds the complete topological baseline for every supported nucleus.
fn topological_baselines(g: &Graph, solvent: Solvent) -> Vec<Option<Baseline>> {
    let order = |o: u8| match o {
        DOUBLE => PredictBondOrder::Double,
        TRIPLE => PredictBondOrder::Triple,
        AROMATIC => PredictBondOrder::Aromatic,
        _ => PredictBondOrder::Single,
    };
    // Hydrogens are passed as counts. Deuterium counts too, because the increments describe the
    // substitution pattern and isotope shifts are far below their accuracy.
    let keep = |i: usize| !g.is_h(i);
    // The increment engine perceives rings by itself, so rings accepted here are passed as
    // aromatic to make both agree. Rings with an exocyclic C=X (pyridones, quinones) keep the
    // drawn bonds, which it treats as enones and lactams.
    let delocalized: BTreeSet<(usize, usize)> = g
        .rings
        .iter()
        .map(|r| &r.atom_indices)
        .filter(|r| !g.has_exocyclic_double(r))
        .flat_map(|r| ring_bonds(r))
        .collect();
    let mol = PredictMolecule {
        atoms: (0..g.n())
            .filter(|&i| keep(i))
            .map(|i| PredictAtom {
                id: i as u64,
                element: g.el[i].to_string(),
                formal_charge: g.charge[i],
                implicit_h: 0,
                explicit_h_count: g.h_count(i) as u8,
                is_aromatic: false,
            })
            .collect(),
        bonds: (0..g.n())
            .flat_map(|i| g.adj[i].iter().map(move |&(j, o)| (i, j, o)))
            .filter(|&(i, j, _)| i < j && keep(i) && keep(j))
            .map(|(i, j, o)| PredictBond {
                begin: i as u64,
                end: j as u64,
                order: if delocalized.contains(&key(i, j)) {
                    PredictBondOrder::Aromatic
                } else {
                    order(o)
                },
            })
            .collect(),
    };
    let topological = predict_nmr_1d(&mol);
    let mut out: Vec<Option<Baseline>> = vec![None; g.n()];
    for c in &topological.carbon_shifts {
        out[c.atom_id as usize] = Some(base(c.shift_ppm, c.uncertainty_ppm, c.environment.clone()));
    }
    let by_parent = topological
        .proton_shifts
        .into_iter()
        .map(|p| (p.atom_id, (p.shift_ppm, p.uncertainty_ppm, p.environment)))
        .collect();
    proton_baselines(g, solvent, &by_parent, &mut out);
    for i in 0..g.n() {
        match g.el[i] {
            "F" => out[i] = Some(fluorine_baseline(g, i)),
            "P" => out[i] = Some(phosphorus_baseline(g, i)),
            "N" => out[i] = Some(nitrogen_baseline(g, i)),
            _ => {}
        }
    }
    refine_carbon_environments(g, &mut out);
    amino_acid_motifs(g, &mut out);
    pyrimidine_motifs(g, &mut out);
    purine_motifs(g, &mut out);
    out
}

// ============================================================================
// Through-Space Shift Terms
// ============================================================================

/// How the magnetic axis of a [`Source`] follows from the coordinates.
#[derive(Debug)]
enum Shape {
    /// Aromatic ring, with its atoms in ring order.
    Ring,
    /// Double bond. Each entry holds two atoms whose separation spans the pi plane at one end
    /// together with the bond axis.
    PiBond(Vec<(usize, usize)>),
}

/// Aromatic ring, `C=O`, or non-aromatic `C=C` bond that shifts protons through space.
#[derive(Debug)]
struct Source {
    shape: Shape,
    atoms: Vec<usize>,
    /// Dipole strength (ppm Å^3).
    k: f64,
    /// Hydrogens evaluated explicitly in 3D, with the average effect (ppm) that their
    /// empirical increments already contain. All others carry the full effect there.
    exposed: Vec<(usize, f64)>,
}

/// Center and magnetic axes of a [`Source`] in one conformer.
#[derive(Debug)]
struct SourceFrame {
    center: V3,
    normals: Vec<V3>,
}

impl SourceFrame {
    /// The dipolar term is even in the normal, so averaging it over both ends of a twisted
    /// double bond needs no sign convention and treats the two ends alike.
    fn shift(&self, k: f64, probe: V3) -> f64 {
        let sum: f64 = self
            .normals
            .iter()
            .map(|&normal| dipolar_shift(k, self.center, normal, probe))
            .sum();
        sum / self.normals.len() as f64
    }
}

impl Source {
    /// `None` when the coordinates do not define a normal.
    fn frame(&self, xyz: &[V3]) -> Option<SourceFrame> {
        let pts: Vec<V3> = self.atoms.iter().map(|&i| xyz[i]).collect();
        let center = scale(
            pts.iter().fold([0.0; 3], |s, &p| add(s, p)),
            1.0 / pts.len() as f64,
        );
        let normals: Vec<V3> = match &self.shape {
            Shape::Ring => {
                // The summed cross products give the area vector of a slightly puckered ring.
                let area = (0..pts.len()).fold([0.0; 3], |s, k| {
                    let next = pts[(k + 1) % pts.len()];
                    add(s, cross(sub(pts[k], center), sub(next, center)))
                });
                Some(area)
                    .filter(|&a| norm(a) > MIN_RING_CROSS_PRODUCT)
                    .and_then(unit)
                    .into_iter()
                    .collect()
            }
            Shape::PiBond(spans) => spans
                .iter()
                .map(|&(p, q)| cross(sub(xyz[p], xyz[q]), sub(pts[1], pts[0])))
                .filter(|&n| norm(n) > MIN_PI_CROSS_PRODUCT)
                .filter_map(unit)
                .collect(),
        };
        (!normals.is_empty()).then_some(SourceFrame { center, normals })
    }
}

fn collect_sources(g: &Graph) -> Vec<Source> {
    let hydrogens = || (0..g.n()).filter(|&i| g.is_h(i));
    let mut out: Vec<Source> = g
        .rings
        .iter()
        .map(|ring| Source {
            shape: Shape::Ring,
            atoms: ring.atom_indices.clone(),
            k: K_RING_BENZENE * ring.relative_intensity,
            exposed: hydrogens()
                .filter_map(|h| Some((h, embedded_ring_current(g, h, ring)?)))
                .collect(),
        })
        .collect();
    for a in 0..g.n() {
        if g.el[a] != "C" || g.hyb[a] == Hyb::Sp {
            continue;
        }
        for &(b, order) in &g.adj[a] {
            let k = match g.el[b] {
                "O" => K_CARBONYL,
                "C" if a < b
                    && g.hyb[b] != Hyb::Sp
                    && !(g.hyb[a] == Hyb::Aromatic && g.hyb[b] == Hyb::Aromatic) =>
                {
                    K_ALKENE
                }
                _ => continue,
            };
            if order != DOUBLE || g.aromatic_bonds.contains(&key(a, b)) {
                continue;
            }
            let span = |(center, other): (usize, usize)| -> Option<(usize, usize)> {
                let mut nbrs = g.adj[center]
                    .iter()
                    .map(|&(j, _)| j)
                    .filter(|&j| j != other);
                let first = nbrs.next()?;
                Some((first, nbrs.next().unwrap_or(center)))
            };
            let spans: Vec<(usize, usize)> =
                [(a, b), (b, a)].into_iter().filter_map(span).collect();
            if !spans.is_empty() {
                out.push(Source {
                    shape: Shape::PiBond(spans),
                    atoms: vec![a, b],
                    k,
                    exposed: hydrogens()
                        .filter_map(|h| Some((h, k * embedded_pi_anisotropy(g, h, [a, b])?)))
                        .collect(),
                });
            }
        }
    }
    out
}

/// Average ring current contained in the baseline of `h`, or `None` for the ring's own protons,
/// whose baseline carries all of it.
fn embedded_ring_current(g: &Graph, h: usize, ring: &AromaticRing3D) -> Option<f64> {
    let nearest = ring.atom_indices.iter().map(|&i| g.distance(h, i)).min()?;
    let aryl = g.adj[h].first().is_some_and(|&(p, _)| g.is_aromatic(p));
    let average = match nearest {
        1 => return None,
        2 => EMBEDDED_RING_CURRENT_NEAR,
        3 if aryl => EMBEDDED_RING_CURRENT_FAR,
        _ => 0.0,
    };
    Some(ring.relative_intensity * average)
}

/// Average anisotropy of the pi bond `ends` contained in the baseline of `h`, per unit of
/// McConnell strength. `None` when the baseline carries all of it: within two bonds, or over
/// three bonds when a planar ring fixes the geometry (`beta` protons of cyclohexenones and
/// pyridones).
fn embedded_pi_anisotropy(g: &Graph, h: usize, ends: [usize; 2]) -> Option<f64> {
    let nearest = ends.iter().map(|&e| g.distance(h, e)).min()?;
    if nearest != 3 {
        return (nearest > 3).then_some(0.0);
    }
    let (p, _) = *g.adj[h].first()?;
    let planar = |i: usize| matches!(g.hyb[i], Hyb::Sp2 | Hyb::Aromatic);
    let mut average = 0.0f64;
    // Path `h-p-x-e`.
    for &(x, _) in &g.adj[p] {
        for e in ends.into_iter().filter(|&e| g.distance(x, e) == 1) {
            if x == h || g.distance(h, e) != 3 {
                continue;
            }
            if planar(p) && g.connected_avoiding(p, e, &[x], 5) {
                return None;
            }
            let locked = matches!(g.el[x], "N" | "O" | "S")
                || (planar(x) && g.bond_ring_size(x, e).is_some_and(|s| s <= 7));
            average = average.max(match g.hyb[p] {
                Hyb::Aromatic => EMBEDDED_PI_ARYL,
                Hyb::Sp2 => EMBEDDED_PI_VINYL,
                _ if locked && g.h_count(p) == 1 => EMBEDDED_PI_LOCKED_METHINE,
                _ if locked => EMBEDDED_PI_LOCKED,
                _ => EMBEDDED_PI_ROTOR,
            });
        }
    }
    Some(average)
}

/// 1,4-related `sp3` carbon pair with every connecting three-bond path.
#[derive(Debug)]
struct GammaPair {
    ends: (usize, usize),
    paths: Vec<(usize, usize)>,
}

/// Collects `C1-C2-C3-C4` paths whose torsion is conformationally or configurationally variable.
/// Torsions inside a common ring of up to 7 atoms are fixed by the ring and belong to the
/// ring-carbon baseline, so they are skipped.
fn collect_gamma_pairs(g: &Graph) -> Vec<GammaPair> {
    let mut pairs: BTreeMap<(usize, usize), Vec<(usize, usize)>> = BTreeMap::new();
    let carbons = |i: usize| {
        g.adj[i]
            .iter()
            .map(|&(j, _)| j)
            .filter(|&j| g.is_sp3_carbon(j))
    };
    for b in (0..g.n()).filter(|&i| g.is_sp3_carbon(i)) {
        for c in carbons(b) {
            for a in carbons(b).filter(|&a| a != c) {
                for d in carbons(c).filter(|&d| d != b && d > a) {
                    if g.distance(a, d) == 3 && !g.connected_avoiding(a, d, &[b, c], 4) {
                        pairs.entry((a, d)).or_default().push((b, c));
                    }
                }
            }
        }
    }
    pairs
        .into_iter()
        .map(|(ends, paths)| GammaPair { ends, paths })
        .collect()
}

/// Steric strength (dimensionless, about one for ideal gauche) of a 1,4 carbon contact.
/// A `cos^2` window closes at 80 degrees and is fully open below 70 degrees.
fn gauche_strength(dihedral: f64, distance: f64) -> f64 {
    if dihedral.abs() >= 80f64.to_radians() {
        return 0.0;
    }
    let edge = 80f64.to_radians().cos().powi(2);
    let full = 70f64.to_radians().cos().powi(2);
    let window = ((dihedral.cos().powi(2) - edge) / (full - edge)).clamp(0.0, 1.0);
    window
        * (GAMMA_REFERENCE_DISTANCE / distance.max(1.0))
            .powi(3)
            .clamp(0.5, 1.4)
}

#[derive(Clone, Copy, Debug, Default)]
struct Delta {
    ring: f64,
    anisotropy: f64,
    gamma: f64,
}

impl Delta {
    fn total(self) -> f64 {
        self.ring + self.anisotropy + self.gamma
    }
}

/// Evaluates all through-space terms of one conformer for every atom. `frames` holds one entry
/// per source and `usable` tells whether that source is defined in any populated conformer.
fn conformer_deltas(
    g: &Graph,
    sources: &[Source],
    frames: &[Option<SourceFrame>],
    usable: &[bool],
    gamma_pairs: &[GammaPair],
    xyz: &[V3],
) -> Vec<Delta> {
    let mut out = vec![Delta::default(); g.n()];
    for ((source, frame), _) in sources
        .iter()
        .zip(frames)
        .zip(usable)
        .filter(|(_, ok)| **ok)
    {
        for &(h, embedded) in &source.exposed {
            // A degenerate conformer falls back to the average that the baseline has lost.
            let value = frame
                .as_ref()
                .map_or(embedded, |f| f.shift(source.k, xyz[h]));
            match source.shape {
                Shape::Ring => out[h].ring += value,
                Shape::PiBond(_) => out[h].anisotropy += value,
            }
        }
    }
    let mut crowding = vec![0.0f64; g.n()];
    for pair in gamma_pairs {
        let (a, d) = pair.ends;
        let r = norm(sub(xyz[a], xyz[d]));
        let s = pair
            .paths
            .iter()
            .filter_map(|&(b, c)| dihedral_rad(xyz[a], xyz[b], xyz[c], xyz[d]))
            .map(|phi| gauche_strength(phi, r))
            .fold(0.0, f64::max);
        crowding[a] += s;
        crowding[d] += s;
    }
    for (delta, s) in out.iter_mut().zip(crowding) {
        if s > 0.0 {
            delta.gamma = GAMMA_LIMIT_PPM * (-GAMMA_SATURATION * s).exp_m1();
        }
    }
    average_methyl_rotors(g, &mut out);
    out
}

/// Methyl hydrogens interconvert faster than the NMR time scale in every conformer.
fn average_methyl_rotors(g: &Graph, deltas: &mut [Delta]) {
    for c in (0..g.n()).filter(|&i| g.is_methyl(i)) {
        let hs: Vec<usize> = g.adj[c]
            .iter()
            .map(|&(j, _)| j)
            .filter(|&j| g.is_h(j))
            .collect();
        let ring = hs.iter().map(|&h| deltas[h].ring).sum::<f64>() / 3.0;
        let anisotropy = hs.iter().map(|&h| deltas[h].anisotropy).sum::<f64>() / 3.0;
        for h in hs {
            deltas[h].ring = ring;
            deltas[h].anisotropy = anisotropy;
        }
    }
}

/// Removes the average through-space contributions that the empirical increments already
/// contain, so that the explicit 3D terms are not counted twice. Sources without a usable
/// geometry are not evaluated in 3D and therefore stay in the baseline.
fn remove_embedded_averages(
    sources: &[Source],
    usable: &[bool],
    gamma_pairs: &[GammaPair],
    out: &mut [Option<Baseline>],
) {
    for (source, _) in sources.iter().zip(usable).filter(|(_, ok)| **ok) {
        for &(h, embedded) in &source.exposed {
            if let Some(b) = &mut out[h] {
                b.ppm -= embedded;
            }
        }
    }
    for pair in gamma_pairs {
        for i in [pair.ends.0, pair.ends.1] {
            if let Some(b) = &mut out[i] {
                b.ppm += EMBEDDED_GAMMA_PER_CARBON;
            }
        }
    }
}

// ============================================================================
// Vicinal Couplings
// ============================================================================

/// Substituent electronegativity relative to hydrogen (Huggins scale).
fn relative_electronegativity(el: &str) -> f64 {
    match el {
        "H" | "D" => 0.0,
        "C" => 0.40,
        "N" => 0.85,
        "O" => 1.30,
        "F" => 1.70,
        "Cl" => 0.95,
        "Br" => 0.75,
        "I" => 0.45,
        "S" | "Se" => 0.40,
        "P" => -0.05,
        "Si" | "B" => -0.30,
        _ => 0.0,
    }
}

/// How the coupling across the central bond `X-Y` is parameterized.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Pathway {
    /// Saturated `H-C-C-H`: generalized Karplus with substituent terms.
    HhSaturated { scale: f64 },
    /// `H-C=C-H`: values at 180 and 0 degrees.
    HhAlkene { trans: f64, cis: f64 },
    /// Aromatic ortho coupling (planar value).
    HhAromatic { planar: f64 },
    /// `H-C(sp3)-C(sp2)-H`.
    HhAllylic,
    /// Three-term Karplus curve `A cos^2 + B cos + C`.
    Curve {
        a: f64,
        b: f64,
        c: f64,
        name: &'static str,
    },
}

impl Pathway {
    fn name(self) -> &'static str {
        match self {
            Self::HhSaturated { .. } => "sp3-sp3 generalized Karplus",
            Self::HhAlkene { .. } => "alkene cis/trans",
            Self::HhAromatic { .. } => "aromatic ortho",
            Self::HhAllylic => "sp3-sp2 vicinal",
            Self::Curve { name, .. } => name,
        }
    }
}

fn hh_pathway(g: &Graph, x: usize, y: usize) -> Option<Pathway> {
    let order = g.adj[x].iter().find(|&&(j, _)| j == y).map(|&(_, o)| o)?;
    if g.hyb[x] == Hyb::Sp || g.hyb[y] == Hyb::Sp {
        return None;
    }
    if g.aromatic_bonds.contains(&key(x, y)) {
        let ring = g
            .rings
            .iter()
            .map(|r| &r.atom_indices)
            .find(|r| r.contains(&x) && r.contains(&y))?;
        let beside = |el: &str| {
            ring.iter().any(|&i| {
                g.el[i] == el
                    && (i == x || i == y || g.distance(i, x) == 1 || g.distance(i, y) == 1)
            })
        };
        let planar = match (ring.len(), beside("O"), beside("S"), beside("N")) {
            (5, true, _, _) => 1.8,
            (5, _, true, _) => 5.0,
            (5, _, _, true) => 2.7,
            (5, ..) => 3.4,
            (_, _, _, true) => 5.0,
            _ => 7.7,
        };
        return Some(Pathway::HhAromatic { planar });
    }
    let pair = |a: &str, b: &str| (g.el[x] == a && g.el[y] == b) || (g.el[x] == b && g.el[y] == a);
    if g.el[x] == "C" && g.el[y] == "C" {
        if order == DOUBLE {
            // Vinyl couplings fall linearly with the summed substituent electronegativity.
            let chi: f64 = [(x, y), (y, x)]
                .iter()
                .flat_map(|&(c, other)| g.heavy(c).filter(move |&(j, _)| j != other))
                .map(|(j, _)| relative_electronegativity(g.el[j]))
                .sum();
            let ring = match g.bond_ring_size(x, y) {
                Some(3) => 0.15,
                Some(4) => 0.3,
                Some(5) => 0.6,
                _ => 1.0,
            };
            return Some(Pathway::HhAlkene {
                trans: (19.0 - 3.6 * chi).max(5.0),
                cis: ((11.6 - 3.8 * chi) * ring).max(0.5),
            });
        }
        return Some(match (g.hyb[x] == Hyb::Sp3, g.hyb[y] == Hyb::Sp3) {
            (true, true) => Pathway::HhSaturated {
                scale: if g.bond_ring_size(x, y) == Some(3) {
                    0.65
                } else {
                    1.0
                },
            },
            (false, false) => Pathway::Curve {
                a: 7.95,
                b: -2.45,
                c: 0.0,
                name: "sp2-sp2 single bond",
            },
            _ if g.is_acyl(x) || g.is_acyl(y) => Pathway::Curve {
                a: 5.0,
                b: -3.0,
                c: 0.5,
                name: "aldehyde vicinal",
            },
            _ => Pathway::HhAllylic,
        });
    }
    if pair("C", "O") || pair("C", "S") {
        return Some(Pathway::Curve {
            a: 10.4,
            b: -1.5,
            c: 0.2,
            name: "H-C-O-H Karplus",
        });
    }
    if pair("C", "N") {
        let n = if g.el[x] == "N" { x } else { y };
        let planar = g.adj[n].iter().any(|&(j, _)| g.is_acyl(j)) || g.hyb[n] != Hyb::Sp3;
        return Some(if planar {
            Pathway::Curve {
                a: 6.51,
                b: -1.76,
                c: 1.60,
                name: "H-N-C-H amide Karplus",
            }
        } else {
            Pathway::Curve {
                a: 12.0,
                b: 0.0,
                c: 0.2,
                name: "H-N-C-H amine Karplus",
            }
        });
    }
    None
}

fn ch_pathway(g: &Graph, x: usize, y: usize) -> Option<Pathway> {
    let supported = |i: usize| matches!(g.el[i], "C" | "N" | "O" | "S") && g.hyb[i] != Hyb::Sp;
    let order = g.adj[x].iter().find(|&&(j, _)| j == y).map(|&(_, o)| o)?;
    if !supported(x) || !supported(y) {
        return None;
    }
    Some(if g.aromatic_bonds.contains(&key(x, y)) {
        Pathway::Curve {
            a: 5.05,
            b: -1.55,
            c: 1.0,
            name: "aromatic 3J(C,H)",
        }
    } else if order == DOUBLE {
        Pathway::Curve {
            a: 8.5,
            b: -2.5,
            c: 1.0,
            name: "alkene 3J(C,H)",
        }
    } else if g.el[x] != "C" || g.el[y] != "C" {
        Pathway::Curve {
            a: 5.7,
            b: -0.6,
            c: 0.5,
            name: "C-X-C-H heteroatom Karplus",
        }
    } else {
        Pathway::Curve {
            a: 8.06,
            b: -0.87,
            c: 0.47,
            name: "C-C-C-H Karplus",
        }
    })
}

/// Coupling (Hz) and dihedral (radians) for the path `p = [first, X, Y, H]` in one conformer.
fn path_coupling(g: &Graph, xyz: &[V3], p: [usize; 4], pathway: Pathway) -> Option<(f64, f64)> {
    let [a, x, y, d] = p;
    let phi = dihedral_rad(xyz[a], xyz[x], xyz[y], xyz[d])?;
    let cos = phi.cos();
    let cos2 = cos * cos;
    let j = match pathway {
        Pathway::HhSaturated { scale } => {
            // Published 1980 constants for the form without a beta-substituent correction.
            let mut j = 13.88 * cos2 - 0.81 * cos;
            let on_x = g.adj[x]
                .iter()
                .filter(|&&(s, _)| s != y && s != a)
                .map(|&(s, _)| (s, true));
            let on_y = g.adj[y]
                .iter()
                .filter(|&&(s, _)| s != x && s != d)
                .map(|&(s, _)| (s, false));
            for (s, first) in on_x.chain(on_y) {
                let chi = relative_electronegativity(g.el[s]);
                if chi == 0.0 {
                    continue;
                }
                // Torsion from the substituent to the coupled proton on the other carbon.
                let tau = if first {
                    dihedral_rad(xyz[s], xyz[x], xyz[y], xyz[d])?
                } else {
                    dihedral_rad(xyz[a], xyz[x], xyz[y], xyz[s])?
                };
                // sin(tau - phi) < 0 means the substituent sits at about -120 degrees.
                let xi = if (tau - phi).sin() < 0.0 { 1.0 } else { -1.0 };
                let arg = xi * phi + 17.9f64.to_radians() * chi.abs();
                j += chi * (0.56 - 2.32 * arg.cos().powi(2));
            }
            scale * j
        }
        Pathway::HhAlkene { trans, cis } => {
            cos2 * (0.5 * (trans + cis) - 0.5 * (trans - cis) * cos)
        }
        Pathway::HhAromatic { planar } => planar * cos2,
        Pathway::HhAllylic => {
            let peak = if cos >= 0.0 { 6.6 } else { 11.6 };
            peak * cos2 + 2.6 * (1.0 - cos2)
        }
        Pathway::Curve { a, b, c, .. } => a * cos2 + b * cos + c,
    };
    Some((j.max(0.0), phi))
}

/// Hydrogen positions that `h` samples by methyl rotation (including its own).
fn rotor_set(g: &Graph, h: usize) -> Vec<usize> {
    match g.adj[h].first() {
        Some(&(c, _)) if g.el[h] == "H" && g.is_methyl(c) => g.adj[c]
            .iter()
            .map(|&(j, _)| j)
            .filter(|&j| g.is_h(j))
            .collect(),
        _ => vec![h],
    }
}

/// Three-bond path with its parameterization.
type CouplingLeg = ([usize; 4], Pathway);

#[derive(Debug)]
struct CouplingPath {
    kind: CouplingKind3D,
    /// Three-bond paths between the same two atoms, whose contributions add up. There is more
    /// than one only across a four-membered ring.
    legs: Vec<CouplingLeg>,
    /// Symmetry-averaged end atoms (a single entry unless the end is a methyl proton).
    ends: (Vec<usize>, Vec<usize>),
}

impl CouplingPath {
    /// Description that does not depend on the order of the legs.
    fn name(&self) -> String {
        let names: BTreeSet<&str> = self.legs.iter().map(|(_, p)| p.name()).collect();
        let names = names.into_iter().collect::<Vec<_>>().join(" + ");
        match self.legs.len() {
            1 => names,
            n => format!("{names} ({n} paths)"),
        }
    }

    /// Rotor-averaged coupling (Hz) and dihedral of the first leg (radians) in one conformer.
    fn evaluate(&self, g: &Graph, xyz: &[V3]) -> Option<(f64, f64)> {
        let (first, pathway) = self.legs[0];
        let (_, phi) = path_coupling(g, xyz, first, pathway)?;
        let mut sum = 0.0;
        for &([_, x, y, _], pathway) in &self.legs {
            for &a in &self.ends.0 {
                for &d in &self.ends.1 {
                    sum += path_coupling(g, xyz, [a, x, y, d], pathway)?.0;
                }
            }
        }
        Some((sum / (self.ends.0.len() * self.ends.1.len()) as f64, phi))
    }
}

fn collect_coupling_paths(g: &Graph, include_ch: bool) -> Vec<CouplingPath> {
    let mut out = Vec::new();
    let mut carbon_proton: BTreeMap<(usize, usize), Vec<CouplingLeg>> = BTreeMap::new();
    let protons = |i: usize| g.adj[i].iter().map(|&(j, _)| j).filter(|&j| g.el[j] == "H");
    for x in (0..g.n()).filter(|&i| !g.is_h(i)) {
        for (y, _) in g.heavy(x) {
            if x < y
                && let Some(pathway) = hh_pathway(g, x, y)
            {
                for a in protons(x) {
                    for d in protons(y) {
                        out.push(CouplingPath {
                            kind: CouplingKind3D::HH,
                            legs: vec![([a, x, y, d], pathway)],
                            ends: (rotor_set(g, a), rotor_set(g, d)),
                        });
                    }
                }
            }
            if include_ch && let Some(pathway) = ch_pathway(g, x, y) {
                let carbons = g
                    .heavy(x)
                    .map(|(j, _)| j)
                    .filter(|&j| j != y && g.el[j] == "C");
                for a in carbons {
                    for d in protons(y).filter(|&d| g.distance(a, d) == 3) {
                        let legs = carbon_proton.entry((a, d)).or_default();
                        legs.push(([a, x, y, d], pathway));
                    }
                }
            }
        }
    }
    out.extend(
        carbon_proton
            .into_iter()
            .map(|((a, d), legs)| CouplingPath {
                kind: CouplingKind3D::CH,
                legs,
                ends: (vec![a], rotor_set(g, d)),
            }),
    );
    out.sort_by_key(|c| (c.kind, c.legs[0].0));
    out
}

// ============================================================================
// Ensemble Engine
// ============================================================================

/// Normalized conformer populations from explicit weights or relative energies.
fn conformer_weights(
    frames: &[Conformer3DFrame],
    temperature_k: f64,
) -> Result<Vec<f64>, NmrDspError> {
    if frames.iter().any(|f| f.boltzmann_weight.is_some())
        && frames.iter().any(|f| f.rel_energy_kcal_mol.is_some())
    {
        return Err(invalid(
            "conformers",
            "provide either boltzmann_weight or rel_energy_kcal_mol, not both",
        ));
    }
    let weights: Vec<f64> = frames.iter().filter_map(|f| f.boltzmann_weight).collect();
    if weights.len() == frames.len() {
        if weights.iter().any(|w| !w.is_finite() || *w < 0.0) {
            return Err(invalid(
                "boltzmann_weight",
                "weights must be finite and non-negative",
            ));
        }
        // Dividing by the maximum first keeps very large and very small weights representable.
        let max = weights.iter().copied().fold(0.0, f64::max);
        if max <= 0.0 {
            return Err(invalid(
                "boltzmann_weight",
                "at least one weight must be positive",
            ));
        }
        let total: f64 = weights.iter().map(|w| w / max).sum();
        return Ok(weights.iter().map(|w| w / max / total).collect());
    }
    if !weights.is_empty() {
        return Err(invalid(
            "boltzmann_weight",
            "provide a weight for every conformer or for none",
        ));
    }
    let energies: Vec<f64> = frames
        .iter()
        .filter_map(|f| f.rel_energy_kcal_mol)
        .collect();
    if energies.is_empty() && frames.len() == 1 {
        return Ok(vec![1.0]);
    }
    if energies.len() != frames.len() {
        return Err(invalid(
            "rel_energy_kcal_mol",
            "every conformer needs a weight or an energy",
        ));
    }
    if energies.iter().any(|e| !e.is_finite()) {
        return Err(invalid("rel_energy_kcal_mol", "energies must be finite"));
    }
    let min = energies.iter().copied().fold(f64::INFINITY, f64::min);
    let rt = GAS_CONSTANT_KCAL_MOL_K * temperature_k;
    // Log-sum-exp with the largest exponent pinned at zero.
    let logs: Vec<f64> = energies.iter().map(|e| -(e - min) / rt).collect();
    let log_z = logs.iter().map(|l| l.exp()).sum::<f64>().ln();
    Ok(logs.iter().map(|l| (l - log_z).exp()).collect())
}

fn validate_geometry(input: &ForwardNmr3DInput) -> Result<(), NmrDspError> {
    let k = input.conformers.len();
    if k == 0 {
        return Err(NmrDspError::EmptyInput {
            what: "3D conformer",
        });
    }
    if k > MAX_FORWARD_3D_CONFORMERS {
        return Err(invalid(
            "conformers",
            format!("{k} conformers exceed {MAX_FORWARD_3D_CONFORMERS}"),
        ));
    }
    for (ci, frame) in input.conformers.iter().enumerate() {
        let xyz = &frame.coordinates_angstrom;
        if xyz.len() != input.atoms.len() {
            return Err(invalid(
                "coordinates_angstrom",
                format!(
                    "conformer {ci} has {} positions for {} atoms",
                    xyz.len(),
                    input.atoms.len()
                ),
            ));
        }
        if xyz
            .iter()
            .flatten()
            .any(|v| !v.is_finite() || v.abs() > MAX_ABS_COORDINATE)
        {
            return Err(invalid(
                "coordinates_angstrom",
                format!("conformer {ci} has a non-finite or out-of-range coordinate"),
            ));
        }
        for b in &input.bonds {
            if norm(sub(xyz[b.begin_idx], xyz[b.end_idx])) < MIN_BONDED_DISTANCE {
                return Err(invalid(
                    "coordinates_angstrom",
                    format!(
                        "conformer {ci}: bonded atoms {} and {} coincide",
                        b.begin_idx, b.end_idx
                    ),
                ));
            }
        }
    }
    Ok(())
}

fn validate_config(config: &ForwardNmr3DConfig) -> Result<BTreeSet<Nucleus3D>, NmrDspError> {
    if !config.temperature_k.is_finite() || !(1.0..=2000.0).contains(&config.temperature_k) {
        return Err(invalid(
            "temperature_k",
            "temperature must be between 1 and 2000 K",
        ));
    }
    if config.nuclei.is_empty() {
        return Err(invalid("nuclei", "request at least one nucleus"));
    }
    Ok(config.nuclei.iter().copied().collect())
}

/// Flags inputs that parse correctly but are probably not what the caller meant to send.
fn input_warnings(g: &Graph, input: &ForwardNmr3DInput, solvent: Solvent) -> Vec<String> {
    let mut out = Vec::new();
    let open: Vec<usize> = (0..g.n())
        .filter(|&i| {
            let target = match g.hyb[i] {
                Hyb::Sp3 => 4,
                Hyb::Sp2 | Hyb::Aromatic => 3,
                Hyb::Sp => 2,
            };
            g.el[i] == "C" && g.charge[i] == 0 && g.adj[i].len() < target
        })
        .collect();
    if let Some(first) = open.first() {
        out.push(format!(
            "{} carbon(s) have open valences (first at index {first}); add explicit hydrogens",
            open.len()
        ));
    }
    if (0..g.n()).any(|i| g.is_sp3_carbon(i) && g.adj[i].len() == 4) {
        for (ci, frame) in input.conformers.iter().enumerate() {
            let xyz = &frame.coordinates_angstrom;
            let flat = (0..3).any(|axis| {
                let v = xyz.iter().map(|p| p[axis]);
                v.clone().fold(f64::MIN, f64::max) - v.fold(f64::MAX, f64::min) < 0.05
            });
            if flat {
                out.push(format!(
                    "conformer {ci} is flat but contains sp3 carbons; is it a 2D layout?"
                ));
            }
        }
    }
    let exchangeable =
        (0..g.n()).any(|i| matches!(g.el[i], "O" | "N" | "S") && g.count_neighbors(i, "H") > 0);
    if exchangeable && matches!(solvent, Solvent::D2O | Solvent::Cd3Od) {
        out.push("exchangeable protons are normally not observed in this solvent".to_string());
    }
    out
}

fn weighted_mean(weights: &[f64], values: impl Iterator<Item = f64>) -> f64 {
    weights.iter().zip(values).map(|(w, v)| w * v).sum()
}

fn weighted_std(weights: &[f64], values: impl Iterator<Item = f64> + Clone) -> f64 {
    let mean = weighted_mean(weights, values.clone());
    weighted_mean(weights, values.map(|v| (v - mean).powi(2)))
        .max(0.0)
        .sqrt()
}

/// Predicts Boltzmann-averaged shifts and vicinal couplings for a 3D conformer ensemble.
///
/// # Errors
///
/// Returns [`NmrDspError`] for empty, oversized, non-finite, or inconsistent input: bad bond
/// indices, duplicate ids or bonds, impossible valences, coincident bonded atoms, or conformer
/// weights that are negative, all zero, given for only some conformers, or mixed with energies.
pub fn predict_nmr_3d_conformer_ensemble(
    input: &ForwardNmr3DInput,
    config: &ForwardNmr3DConfig,
) -> Result<ForwardNmr3DReport, NmrDspError> {
    let nuclei = validate_config(config)?;
    let g = Graph::build(&input.atoms, &input.bonds)?;
    validate_geometry(input)?;
    let weights = conformer_weights(&input.conformers, config.temperature_k)?;
    let mut warnings = input_warnings(&g, input, config.solvent);

    let frames: Vec<&[V3]> = input
        .conformers
        .iter()
        .map(|c| c.coordinates_angstrom.as_slice())
        .collect();
    let populated = |c: usize| weights[c] > NEGLIGIBLE_POPULATION;

    let sources = collect_sources(&g);
    let source_frames: Vec<Vec<Option<SourceFrame>>> = frames
        .iter()
        .map(|xyz| sources.iter().map(|s| s.frame(xyz)).collect())
        .collect();
    // Number of populated conformers in which a source has no defined normal.
    let populated_count = (0..frames.len()).filter(|&c| populated(c)).count();
    let missing: Vec<usize> = (0..sources.len())
        .map(|s| {
            (0..frames.len())
                .filter(|&c| populated(c) && source_frames[c][s].is_none())
                .count()
        })
        .collect();
    let usable: Vec<bool> = missing.iter().map(|&m| m < populated_count).collect();
    let undefined = |ring: bool| {
        sources
            .iter()
            .zip(&missing)
            .filter(|(s, m)| **m > 0 && matches!(s.shape, Shape::Ring) == ring)
            .count()
    };
    let (rings, planes) = (undefined(true), undefined(false));
    if rings > 0 {
        warnings.push(format!(
            "{rings} aromatic ring(s) collapsed to a line or point in a populated conformer; \
             their ring current was skipped there"
        ));
    }
    if planes > 0 {
        warnings.push(format!(
            "{planes} double bond(s) without a defined pi plane in a populated conformer; \
             their anisotropy was skipped there"
        ));
    }

    let gamma_pairs = collect_gamma_pairs(&g);
    let mut baselines = topological_baselines(&g, config.solvent);
    remove_embedded_averages(&sources, &usable, &gamma_pairs, &mut baselines);
    let deltas: Vec<Vec<Delta>> = frames
        .iter()
        .zip(&source_frames)
        .map(|(xyz, axes)| conformer_deltas(&g, &sources, axes, &usable, &gamma_pairs, xyz))
        .collect();

    let mut targets: Vec<(Nucleus3D, usize)> = (0..g.n())
        .filter_map(|i| nucleus_of(g.el[i]).map(|nucleus| (nucleus, i)))
        .filter(|(nucleus, _)| nuclei.contains(nucleus))
        .collect();
    targets.sort_unstable();
    let paths = if config.include_couplings && nuclei.contains(&Nucleus3D::H1) {
        collect_coupling_paths(&g, nuclei.contains(&Nucleus3D::C13))
    } else {
        Vec::new()
    };
    let records = (targets.len() + paths.len()) * frames.len();
    let detail = config.include_per_conformer && records <= MAX_PER_CONFORMER_RECORDS;
    if config.include_per_conformer && !detail {
        warnings.push(format!(
            "per-conformer detail omitted: {records} records exceed {MAX_PER_CONFORMER_RECORDS}"
        ));
    }

    let mut shifts = Vec::with_capacity(targets.len());
    for (nucleus, i) in targets {
        let Some(b) = &baselines[i] else { continue };
        let term = |f: fn(Delta) -> f64| deltas.iter().map(move |d| f(d[i]));
        let ring = weighted_mean(&weights, term(|d| d.ring));
        let anisotropy = weighted_mean(&weights, term(|d| d.anisotropy));
        let gamma = weighted_mean(&weights, term(|d| d.gamma));
        let spread = weighted_std(&weights, term(Delta::total));
        // The through-space terms are trusted to about 30%.
        let geometric = 0.3 * (ring.abs() + anisotropy.abs() + gamma.abs());
        let parent = g.adj[i].first().map(|&(j, _)| j);
        let hose_code = match (nucleus, parent) {
            (Nucleus3D::H1, Some(p)) => format!("H|{}", g.hose_code(p)),
            _ => g.hose_code(i),
        };
        let per_conformer = if detail {
            deltas
                .iter()
                .zip(&weights)
                .enumerate()
                .map(
                    |(conformer_index, (d, &boltzmann_weight))| ConformerShiftContribution {
                        conformer_index,
                        boltzmann_weight,
                        ring_current_delta_ppm: d[i].ring,
                        anisotropy_delta_ppm: d[i].anisotropy,
                        gamma_gauche_delta_ppm: d[i].gamma,
                        predicted_ppm: b.ppm + d[i].total(),
                    },
                )
                .collect()
        } else {
            Vec::new()
        };
        shifts.push(AtomShift3DPrediction {
            atom_index: i,
            atom_id: input.atoms[i].id,
            nucleus,
            base_hose_ppm: b.ppm,
            ring_current_delta_ppm: ring,
            anisotropy_delta_ppm: anisotropy,
            gamma_gauche_delta_ppm: gamma,
            predicted_ppm: b.ppm + ring + anisotropy + gamma,
            conformer_std_ppm: spread,
            uncertainty_ppm: (b.uncertainty.powi(2) + spread.powi(2) + geometric.powi(2)).sqrt(),
            exchangeable: b.exchangeable,
            rotor_averaged: nucleus == Nucleus3D::H1 && parent.is_some_and(|p| g.is_methyl(p)),
            environment: b.environment.clone(),
            hose_code,
            per_conformer,
        });
    }

    let mut couplings = Vec::with_capacity(paths.len());
    let mut degenerate = 0usize;
    for c in &paths {
        let values: Vec<Option<(f64, f64)>> =
            frames.iter().map(|xyz| c.evaluate(&g, xyz)).collect();
        if (0..frames.len()).any(|k| values[k].is_none() && populated(k)) {
            degenerate += 1;
            continue;
        }
        let records: Vec<ConformerCouplingContribution> = values
            .into_iter()
            .zip(&weights)
            .enumerate()
            .filter_map(|(conformer_index, (value, &boltzmann_weight))| {
                let (j_hz, phi) = value?;
                Some(ConformerCouplingContribution {
                    conformer_index,
                    boltzmann_weight,
                    dihedral_deg: phi.to_degrees(),
                    j_hz,
                })
            })
            .collect();
        let populations: Vec<f64> = records.iter().map(|r| r.boltzmann_weight).collect();
        let j = records.iter().map(|r| r.j_hz);
        let path = c.legs[0].0;
        let [a, x, y, d] = path;
        couplings.push(Coupling3DPrediction {
            kind: c.kind,
            path,
            atom_ids: [input.atoms[a].id, input.atoms[d].id],
            pathway: c.name(),
            j_hz: weighted_mean(&populations, j.clone()),
            conformer_std_hz: weighted_std(&populations, j),
            exchangeable: [(a, x), (d, y)]
                .iter()
                .any(|&(h, p)| g.el[h] == "H" && matches!(g.el[p], "O" | "N" | "S")),
            rotor_averaged: c.ends.0.len() * c.ends.1.len() > 1,
            per_conformer: if detail { records } else { Vec::new() },
        });
    }
    if degenerate > 0 {
        warnings.push(format!(
            "{degenerate} coupling path(s) skipped: collinear geometry"
        ));
    }

    if shifts
        .iter()
        .any(|s| !s.predicted_ppm.is_finite() || !s.uncertainty_ppm.is_finite())
        || couplings.iter().any(|c| !c.j_hz.is_finite())
    {
        return Err(NmrDspError::Numerical {
            stage: "forward_nmr_3d",
            detail: "non-finite prediction".to_string(),
        });
    }
    Ok(ForwardNmr3DReport {
        solvent: config.solvent,
        temperature_k: config.temperature_k,
        conformer_weights: weights,
        shifts,
        couplings,
        aromatic_rings: g.rings,
        warnings,
    })
}

// ============================================================================
// Optional Local Sidecar Contract
// ============================================================================

/// Settings for an optional user-run model server on the same machine. Disabled by default.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default)]
pub struct External3dNmrSidecarConfig {
    /// Whether the sidecar is consulted at all.
    pub enabled: bool,
    /// Loopback endpoint, validated by [`validate_sidecar_url`] on every use.
    pub endpoint_url: String,
    /// Transport timeout hint in milliseconds for the host application
    /// (between 1 and [`MAX_SIDECAR_TIMEOUT_MS`]).
    pub timeout_ms: u64,
    /// Largest accepted response body, never above [`MAX_SIDECAR_PAYLOAD_BYTES`].
    pub max_response_bytes: usize,
}

impl Default for External3dNmrSidecarConfig {
    fn default() -> Self {
        Self {
            enabled: false,
            endpoint_url: "http://127.0.0.1:8765/predict".to_string(),
            timeout_ms: 30_000,
            max_response_bytes: MAX_SIDECAR_PAYLOAD_BYTES,
        }
    }
}

/// Validated loopback endpoint.
///
/// The host application must connect to it directly: no proxy, no redirects, and `localhost`
/// resolved to a loopback address only. Otherwise this validation can be bypassed later.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub struct SidecarEndpoint {
    url: String,
    host: String,
    port: u16,
    path: String,
}

impl SidecarEndpoint {
    /// Canonical URL.
    #[must_use]
    pub fn url(&self) -> &str {
        &self.url
    }

    /// Loopback host: `127.0.0.1`, `localhost`, or `[::1]`.
    #[must_use]
    pub fn host(&self) -> &str {
        &self.host
    }

    /// TCP port.
    #[must_use]
    pub const fn port(&self) -> u16 {
        self.port
    }

    /// Absolute request path.
    #[must_use]
    pub fn path(&self) -> &str {
        &self.path
    }
}

/// Atom entry of a sidecar request. Caller ids and names are never sent.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ExternalAtom3D {
    /// Element symbol.
    pub element: String,
    /// Formal charge.
    pub formal_charge: i8,
}

/// Conformer entry of a sidecar request.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ExternalConformer3D {
    /// Coordinates in Å, one entry per atom.
    pub coordinates_angstrom: Vec<[f64; 3]>,
    /// Normalized population.
    pub boltzmann_weight: f64,
}

/// Request body sent to the local sidecar.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct External3dNmrRequest {
    /// Always [`SIDECAR_PROTOCOL`].
    pub protocol: String,
    /// Content hash that the response must echo.
    pub request_id: String,
    /// Atoms in index order.
    pub atoms: Vec<ExternalAtom3D>,
    /// Bonds, using the same encoding as [`Bond3DEdge`].
    pub bonds: Vec<Bond3DEdge>,
    /// Conformers with normalized populations.
    pub conformers: Vec<ExternalConformer3D>,
    /// Solvent.
    pub solvent: Solvent,
    /// Temperature (K).
    pub temperature_k: f64,
    /// Requested nuclei.
    pub nuclei: Vec<Nucleus3D>,
}

impl External3dNmrRequest {
    /// Serializes the request to JSON.
    ///
    /// # Errors
    ///
    /// Returns [`NmrDspError::InvalidParameter`] when a coordinate, weight, or the temperature
    /// is not finite, because JSON cannot represent it.
    pub fn to_json(&self) -> Result<String, NmrDspError> {
        let finite = self.temperature_k.is_finite()
            && self.conformers.iter().all(|c| {
                c.boltzmann_weight.is_finite()
                    && c.coordinates_angstrom
                        .iter()
                        .flatten()
                        .all(|v| v.is_finite())
            });
        if !finite {
            return Err(invalid(
                "sidecar_request",
                "coordinates, weights, and temperature must be finite",
            ));
        }
        Ok(format!(
            "{{\"protocol\":{},\"request_id\":{},{}}}",
            json_string(&self.protocol),
            json_string(&self.request_id),
            self.body_json()
        ))
    }

    fn body_json(&self) -> String {
        let list = |items: Vec<String>| format!("[{}]", items.join(","));
        let atoms = list(
            self.atoms
                .iter()
                .map(|a| {
                    let el = json_string(&a.element);
                    format!("{{\"element\":{el},\"formal_charge\":{}}}", a.formal_charge)
                })
                .collect(),
        );
        let bonds = list(
            self.bonds
                .iter()
                .map(|b| {
                    format!(
                        "{{\"begin_idx\":{},\"end_idx\":{},\"order\":{}}}",
                        b.begin_idx, b.end_idx, b.order
                    )
                })
                .collect(),
        );
        // `{:?}` prints the shortest form that parses back to the same f64.
        let conformers = list(
            self.conformers
                .iter()
                .map(|c| {
                    let xyz = list(
                        c.coordinates_angstrom
                            .iter()
                            .map(|p| format!("[{:?},{:?},{:?}]", p[0], p[1], p[2]))
                            .collect(),
                    );
                    format!(
                        "{{\"coordinates_angstrom\":{xyz},\"boltzmann_weight\":{:?}}}",
                        c.boltzmann_weight
                    )
                })
                .collect(),
        );
        let nuclei = list(self.nuclei.iter().map(|n| json_string(n.label())).collect());
        format!(
            "\"atoms\":{atoms},\"bonds\":{bonds},\"conformers\":{conformers},\
             \"solvent\":{},\"temperature_k\":{:?},\"nuclei\":{nuclei}",
            json_string(&format!("{:?}", self.solvent)),
            self.temperature_k
        )
    }
}

/// One externally predicted shift.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ExternalShift3D {
    /// 0-based atom index in the request.
    pub atom_index: usize,
    /// Predicted nucleus.
    pub nucleus: Nucleus3D,
    /// Predicted shift (ppm).
    pub shift_ppm: f64,
    /// Optional model uncertainty (ppm).
    #[serde(default)]
    pub uncertainty_ppm: Option<f64>,
}

/// One externally predicted coupling. A parsed response lists every pair once, with
/// `atom_a < atom_b`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ExternalCoupling3D {
    /// 0-based index of the first atom.
    pub atom_a: usize,
    /// 0-based index of the second atom.
    pub atom_b: usize,
    /// Predicted coupling (Hz).
    pub j_hz: f64,
}

/// Validated response of the local sidecar. It may cover only some of the requested atoms.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct External3dNmrResponse {
    /// Always [`SIDECAR_PROTOCOL`].
    pub protocol: String,
    /// Echo of [`External3dNmrRequest::request_id`].
    pub request_id: String,
    /// Model label chosen by the server.
    pub model: String,
    /// Predicted shifts.
    pub shifts: Vec<ExternalShift3D>,
    /// Optional predicted couplings.
    #[serde(default)]
    pub couplings: Vec<ExternalCoupling3D>,
}

/// Built-in report plus the optional sidecar result.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ForwardNmr3DOutcome {
    /// Built-in physics prediction, always present.
    pub report: ForwardNmr3DReport,
    /// Sidecar prediction, when enabled and valid.
    pub sidecar: Option<External3dNmrResponse>,
    /// Why an enabled sidecar was not used.
    pub sidecar_error: Option<String>,
}

/// Accepts only `http://127.0.0.1:<port>/...`, `http://localhost:<port>/...`, and
/// `http://[::1]:<port>/...`.
///
/// The host is compared literally, so alternative loopback spellings (`127.1`, decimal or
/// octal forms), credentials, queries, fragments, percent escapes, backslashes, whitespace,
/// parent-directory segments, and consecutive slashes are all rejected. The last rule matters
/// because a path such as `//evil.com/` is a protocol-relative URL to a URL joiner.
///
/// # Errors
///
/// Returns [`NmrDspError::InvalidParameter`] describing the violated rule.
pub fn validate_sidecar_url(raw: &str) -> Result<SidecarEndpoint, NmrDspError> {
    let reject = |reason: &str| Err(invalid("endpoint_url", reason));
    if raw.len() > 512 {
        return reject("URL is too long");
    }
    let Some(rest) = raw.strip_prefix("http://") else {
        return reject("only http:// loopback URLs are accepted");
    };
    if !rest
        .bytes()
        .all(|b| b.is_ascii_alphanumeric() || b"._~-/:[]".contains(&b))
    {
        return reject("credentials, queries, fragments, escapes, and spaces are not accepted");
    }
    let (authority, path) = match rest.find('/') {
        Some(i) => rest.split_at(i),
        None => (rest, "/"),
    };
    let Some((host, port)) = authority.rsplit_once(':') else {
        return reject("an explicit port is required");
    };
    let host = host.to_ascii_lowercase();
    if !matches!(host.as_str(), "127.0.0.1" | "localhost" | "[::1]") {
        return reject("host must be 127.0.0.1, localhost, or [::1]");
    }
    let canonical_port =
        !port.is_empty() && port.bytes().all(|b| b.is_ascii_digit()) && !port.starts_with('0');
    let Some(port) = port.parse::<u16>().ok().filter(|_| canonical_port) else {
        return reject("port must be between 1 and 65535");
    };
    if path.contains("//")
        || path.contains([':', '[', ']'])
        || path.split('/').any(|s| s == ".." || s == ".")
    {
        return reject("path contains an unsupported segment");
    }
    let path = path.to_string();
    Ok(SidecarEndpoint {
        url: format!("http://{host}:{port}{path}"),
        host,
        port,
        path,
    })
}

/// Builds the validated request body for the local sidecar.
///
/// # Errors
///
/// Fails when the sidecar is disabled, its URL is not loopback, its timeout is out of range, the
/// molecular input is invalid, or the encoded body would exceed [`MAX_SIDECAR_PAYLOAD_BYTES`].
pub fn build_sidecar_request(
    input: &ForwardNmr3DInput,
    config: &ForwardNmr3DConfig,
    sidecar: &External3dNmrSidecarConfig,
) -> Result<External3dNmrRequest, NmrDspError> {
    if !sidecar.enabled {
        return Err(invalid("enabled", "the local sidecar is disabled"));
    }
    validate_sidecar_url(&sidecar.endpoint_url)?;
    if !(1..=MAX_SIDECAR_TIMEOUT_MS).contains(&sidecar.timeout_ms) {
        return Err(invalid(
            "timeout_ms",
            format!("timeout must be between 1 and {MAX_SIDECAR_TIMEOUT_MS} ms"),
        ));
    }
    let nuclei = validate_config(config)?;
    let g = Graph::build(&input.atoms, &input.bonds)?;
    validate_geometry(input)?;
    let weights = conformer_weights(&input.conformers, config.temperature_k)?;
    let mut request = External3dNmrRequest {
        protocol: SIDECAR_PROTOCOL.to_string(),
        request_id: String::new(),
        atoms: (0..g.n())
            .map(|i| ExternalAtom3D {
                element: g.el[i].to_string(),
                formal_charge: g.charge[i],
            })
            .collect(),
        bonds: input.bonds.clone(),
        conformers: input
            .conformers
            .iter()
            .zip(weights)
            .map(|(c, boltzmann_weight)| ExternalConformer3D {
                coordinates_angstrom: c.coordinates_angstrom.clone(),
                boltzmann_weight,
            })
            .collect(),
        solvent: config.solvent,
        temperature_k: config.temperature_k,
        nuclei: nuclei.into_iter().collect(),
    };
    let body = request.body_json();
    if body.len() + 256 > MAX_SIDECAR_PAYLOAD_BYTES {
        return Err(invalid("sidecar_request", "encoded request exceeds 8 MiB"));
    }
    request.request_id = blake3::hash(body.as_bytes()).to_hex()[..32].to_string();
    Ok(request)
}

/// Parses and validates a sidecar response against the request it answers.
///
/// # Errors
///
/// Rejects bodies above the size limit, malformed JSON (including `NaN` / `Infinity` literals
/// and numbers that overflow `f64`), a wrong protocol, an empty or wrong request id, more
/// entries than atoms or atom pairs, out-of-range or duplicate atoms and pairs, nuclei that do
/// not match the element or were not requested (for shifts and both ends of a coupling), and
/// implausible values.
pub fn parse_sidecar_response(
    body: &[u8],
    request: &External3dNmrRequest,
    sidecar: &External3dNmrSidecarConfig,
) -> Result<External3dNmrResponse, NmrDspError> {
    let fail = |reason: String| invalid("sidecar_response", reason);
    let limit = sidecar.max_response_bytes.min(MAX_SIDECAR_PAYLOAD_BYTES);
    if body.len() > limit {
        return Err(fail(format!(
            "{} bytes exceed the {limit} byte limit",
            body.len()
        )));
    }
    let text = std::str::from_utf8(body).map_err(|_| fail("body is not UTF-8".to_string()))?;
    let root = JsonParser::parse(text).map_err(fail)?;
    let string = |name: &str| root.get(name).and_then(Json::as_str);
    if string("protocol") != Some(SIDECAR_PROTOCOL) {
        return Err(fail(format!("protocol must be {SIDECAR_PROTOCOL}")));
    }
    if request.request_id.is_empty() {
        return Err(fail("the request has no request_id to match".to_string()));
    }
    if string("request_id") != Some(request.request_id.as_str()) {
        return Err(fail("request_id does not match this request".to_string()));
    }
    let model = string("model")
        .filter(|m| !m.trim().is_empty() && m.len() <= 128 && !m.chars().any(char::is_control))
        .ok_or_else(|| fail("model must be a short printable label".to_string()))?;
    let n = request.atoms.len();
    let index = |item: &Json, name: &str| {
        item.get(name)
            .and_then(Json::as_f64)
            .filter(|v| v.fract() == 0.0 && *v >= 0.0 && *v < n as f64)
            .map(|v| v as usize)
            .ok_or_else(|| fail(format!("{name} must be an atom index below {n}")))
    };

    let entries = root
        .get("shifts")
        .and_then(Json::as_array)
        .filter(|a| !a.is_empty())
        .ok_or_else(|| fail("shifts must be a non-empty array".to_string()))?;
    // Every atom appears at most once, so the count is bounded before anything is allocated.
    if entries.len() > n {
        return Err(fail(format!("{} shifts exceed {n} atoms", entries.len())));
    }
    let mut seen = BTreeSet::new();
    let mut shifts = Vec::with_capacity(entries.len());
    for item in entries {
        let atom_index = index(item, "atom_index")?;
        let nucleus = item
            .get("nucleus")
            .and_then(Json::as_str)
            .and_then(Nucleus3D::from_label)
            .filter(|nuc| request.nuclei.contains(nuc))
            .filter(|nuc| request.atoms[atom_index].element == nuc.element())
            .ok_or_else(|| fail(format!("atom {atom_index} has an unexpected nucleus")))?;
        if !seen.insert(atom_index) {
            return Err(fail(format!("atom {atom_index} appears twice")));
        }
        let (low, high) = nucleus.plausible_range();
        let shift_ppm = item
            .get("shift_ppm")
            .and_then(Json::as_f64)
            .filter(|v| (low..=high).contains(v))
            .ok_or_else(|| fail(format!("atom {atom_index} has an implausible shift_ppm")))?;
        let uncertainty_ppm = match item.get("uncertainty_ppm") {
            None | Some(Json::Null) => None,
            Some(v) => Some(
                v.as_f64()
                    .filter(|u| (0.0..=1000.0).contains(u))
                    .ok_or_else(|| {
                        fail(format!("atom {atom_index} has an invalid uncertainty_ppm"))
                    })?,
            ),
        };
        shifts.push(ExternalShift3D {
            atom_index,
            nucleus,
            shift_ppm,
            uncertainty_ppm,
        });
    }
    shifts.sort_by_key(|s| (s.nucleus, s.atom_index));

    let items = match root.get("couplings") {
        None | Some(Json::Null) => &[][..],
        Some(v) => v
            .as_array()
            .ok_or_else(|| fail("couplings must be an array".to_string()))?,
    };
    let max_couplings = (n.saturating_mul(n.saturating_sub(1)) / 2).min(MAX_PER_CONFORMER_RECORDS);
    if items.len() > max_couplings {
        return Err(fail(format!(
            "{} couplings exceed the limit of {max_couplings}",
            items.len()
        )));
    }
    let observed = |i: usize| {
        nucleus_of(&request.atoms[i].element).is_some_and(|nuc| request.nuclei.contains(&nuc))
    };
    let mut seen_pairs = BTreeSet::new();
    let mut couplings = Vec::with_capacity(items.len());
    for item in items {
        let (atom_a, atom_b) = key(index(item, "atom_a")?, index(item, "atom_b")?);
        if atom_a == atom_b || !seen_pairs.insert((atom_a, atom_b)) {
            return Err(fail(format!(
                "coupling {atom_a}-{atom_b} is repeated or degenerate"
            )));
        }
        if !observed(atom_a) || !observed(atom_b) {
            return Err(fail(format!(
                "coupling {atom_a}-{atom_b} involves an unrequested or spinless nucleus"
            )));
        }
        let j_hz = item
            .get("j_hz")
            .and_then(Json::as_f64)
            .filter(|j| j.abs() <= 5000.0)
            .ok_or_else(|| {
                fail(format!(
                    "coupling {atom_a}-{atom_b} has an implausible j_hz"
                ))
            })?;
        couplings.push(ExternalCoupling3D {
            atom_a,
            atom_b,
            j_hz,
        });
    }
    couplings.sort_by_key(|c| (c.atom_a, c.atom_b));
    Ok(External3dNmrResponse {
        protocol: SIDECAR_PROTOCOL.to_string(),
        request_id: request.request_id.clone(),
        model: model.to_string(),
        shifts,
        couplings,
    })
}

/// Runs the built-in engine and, when enabled, consults the local sidecar through `transport`.
///
/// `transport` receives the validated loopback endpoint and the JSON body and returns the raw
/// response body. It is never called when the sidecar is disabled or its URL is rejected. Any
/// sidecar failure leaves the built-in report untouched and is described in `sidecar_error`.
///
/// # Errors
///
/// Only errors of the built-in engine are returned.
pub fn predict_nmr_3d_with_sidecar<F>(
    input: &ForwardNmr3DInput,
    config: &ForwardNmr3DConfig,
    sidecar: &External3dNmrSidecarConfig,
    transport: F,
) -> Result<ForwardNmr3DOutcome, NmrDspError>
where
    F: FnOnce(&SidecarEndpoint, &[u8]) -> Result<Vec<u8>, String>,
{
    let report = predict_nmr_3d_conformer_ensemble(input, config)?;
    if !sidecar.enabled {
        return Ok(ForwardNmr3DOutcome {
            report,
            sidecar: None,
            sidecar_error: None,
        });
    }
    let consult = || -> Result<External3dNmrResponse, String> {
        let endpoint = validate_sidecar_url(&sidecar.endpoint_url).map_err(|e| e.to_string())?;
        let request = build_sidecar_request(input, config, sidecar).map_err(|e| e.to_string())?;
        let json = request.to_json().map_err(|e| e.to_string())?;
        let body = transport(&endpoint, json.as_bytes())?;
        parse_sidecar_response(&body, &request, sidecar).map_err(|e| e.to_string())
    };
    Ok(match consult() {
        Ok(response) => ForwardNmr3DOutcome {
            report,
            sidecar: Some(response),
            sidecar_error: None,
        },
        Err(e) => ForwardNmr3DOutcome {
            report,
            sidecar: None,
            sidecar_error: Some(e),
        },
    })
}

// ============================================================================
// Minimal Strict JSON Reader
// ============================================================================
//
// `serde_json` is only a development dependency of this crate, and the response comes from an
// untrusted local process, so the reader is deliberately small, strict, and bounded.

const MAX_JSON_DEPTH: usize = 16;
const MAX_JSON_NODES: usize = 500_000;
const MAX_JSON_KEYS: usize = 64;

#[derive(Debug, PartialEq)]
enum Json {
    Null,
    Bool,
    Number(f64),
    String(String),
    Array(Vec<Json>),
    Object(Vec<(String, Json)>),
}

impl Json {
    fn get(&self, name: &str) -> Option<&Self> {
        match self {
            Self::Object(fields) => fields.iter().find(|(k, _)| k == name).map(|(_, v)| v),
            _ => None,
        }
    }

    fn as_str(&self) -> Option<&str> {
        if let Self::String(s) = self {
            Some(s)
        } else {
            None
        }
    }

    fn as_f64(&self) -> Option<f64> {
        if let Self::Number(v) = self {
            Some(*v)
        } else {
            None
        }
    }

    fn as_array(&self) -> Option<&[Self]> {
        if let Self::Array(v) = self {
            Some(v)
        } else {
            None
        }
    }
}

fn json_string(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            c if c.is_control() => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

struct JsonParser<'a> {
    text: &'a str,
    pos: usize,
    nodes: usize,
}

impl<'a> JsonParser<'a> {
    fn parse(text: &'a str) -> Result<Json, String> {
        let mut p = Self {
            text,
            pos: 0,
            nodes: 0,
        };
        let value = p.value(0)?;
        p.skip_space();
        if p.pos == text.len() {
            Ok(value)
        } else {
            Err(p.error("trailing content"))
        }
    }

    fn error(&self, what: &str) -> String {
        format!("malformed JSON at byte {}: {what}", self.pos)
    }

    fn peek(&self) -> Option<u8> {
        self.text.as_bytes().get(self.pos).copied()
    }

    fn skip_space(&mut self) {
        while matches!(self.peek(), Some(b' ' | b'\t' | b'\n' | b'\r')) {
            self.pos += 1;
        }
    }

    fn eat(&mut self, b: u8) -> bool {
        let hit = self.peek() == Some(b);
        self.pos += usize::from(hit);
        hit
    }

    fn literal(&mut self, word: &str, value: Json) -> Result<Json, String> {
        if self.text.as_bytes()[self.pos..].starts_with(word.as_bytes()) {
            self.pos += word.len();
            Ok(value)
        } else {
            Err(self.error("unexpected token"))
        }
    }

    fn value(&mut self, depth: usize) -> Result<Json, String> {
        self.nodes += 1;
        if depth > MAX_JSON_DEPTH || self.nodes > MAX_JSON_NODES {
            return Err(self.error("document is too deep or too large"));
        }
        self.skip_space();
        match self.peek() {
            Some(b'{') => self.object(depth),
            Some(b'[') => self.array(depth),
            Some(b'"') => self.string().map(Json::String),
            Some(b'-' | b'0'..=b'9') => self.number(),
            Some(b't') => self.literal("true", Json::Bool),
            Some(b'f') => self.literal("false", Json::Bool),
            Some(b'n') => self.literal("null", Json::Null),
            _ => Err(self.error("unexpected token")),
        }
    }

    fn array(&mut self, depth: usize) -> Result<Json, String> {
        self.pos += 1;
        let mut items = Vec::new();
        self.skip_space();
        if self.eat(b']') {
            return Ok(Json::Array(items));
        }
        loop {
            items.push(self.value(depth + 1)?);
            self.skip_space();
            if self.eat(b']') {
                return Ok(Json::Array(items));
            }
            if !self.eat(b',') {
                return Err(self.error("expected ',' or ']'"));
            }
        }
    }

    fn object(&mut self, depth: usize) -> Result<Json, String> {
        self.pos += 1;
        let mut fields: Vec<(String, Json)> = Vec::new();
        self.skip_space();
        if self.eat(b'}') {
            return Ok(Json::Object(fields));
        }
        loop {
            self.skip_space();
            if self.peek() != Some(b'"') {
                return Err(self.error("expected an object key"));
            }
            let name = self.string()?;
            if fields.len() >= MAX_JSON_KEYS || fields.iter().any(|(k, _)| *k == name) {
                return Err(self.error("duplicate key or too many keys"));
            }
            self.skip_space();
            if !self.eat(b':') {
                return Err(self.error("expected ':'"));
            }
            let value = self.value(depth + 1)?;
            fields.push((name, value));
            self.skip_space();
            if self.eat(b'}') {
                return Ok(Json::Object(fields));
            }
            if !self.eat(b',') {
                return Err(self.error("expected ',' or '}'"));
            }
        }
    }

    fn digits(&mut self) -> Result<(), String> {
        let start = self.pos;
        while matches!(self.peek(), Some(b'0'..=b'9')) {
            self.pos += 1;
        }
        if self.pos > start {
            Ok(())
        } else {
            Err(self.error("expected a digit"))
        }
    }

    fn number(&mut self) -> Result<Json, String> {
        let start = self.pos;
        self.eat(b'-');
        if !self.eat(b'0') {
            self.digits()?;
        }
        if self.eat(b'.') {
            self.digits()?;
        }
        if self.eat(b'e') || self.eat(b'E') {
            let _ = self.eat(b'+') || self.eat(b'-');
            self.digits()?;
        }
        self.text[start..self.pos]
            .parse::<f64>()
            .ok()
            .filter(|v| v.is_finite())
            .map(Json::Number)
            .ok_or_else(|| self.error("number is out of range"))
    }

    fn hex4(&mut self) -> Result<u32, String> {
        let unit = self
            .text
            .as_bytes()
            .get(self.pos..self.pos + 4)
            .filter(|h| h.iter().all(u8::is_ascii_hexdigit))
            .and_then(|h| std::str::from_utf8(h).ok())
            .and_then(|h| u32::from_str_radix(h, 16).ok())
            .ok_or_else(|| self.error("bad unicode escape"))?;
        self.pos += 4;
        Ok(unit)
    }

    fn string(&mut self) -> Result<String, String> {
        self.pos += 1;
        let mut out = String::new();
        loop {
            // Copy the run up to the next quote, escape, or control byte in one step.
            let run = self.text.as_bytes()[self.pos..]
                .iter()
                .position(|&b| b == b'"' || b == b'\\' || b < 0x20)
                .ok_or_else(|| self.error("unterminated string"))?;
            out.push_str(&self.text[self.pos..self.pos + run]);
            self.pos += run;
            if self.eat(b'"') {
                return Ok(out);
            }
            if !self.eat(b'\\') {
                return Err(self.error("control character in string"));
            }
            let escape = self
                .peek()
                .ok_or_else(|| self.error("unterminated escape"))?;
            self.pos += 1;
            out.push(match escape {
                b'"' => '"',
                b'\\' => '\\',
                b'/' => '/',
                b'b' => '\u{8}',
                b'f' => '\u{c}',
                b'n' => '\n',
                b'r' => '\r',
                b't' => '\t',
                b'u' => {
                    let mut code = self.hex4()?;
                    if (0xD800..0xDC00).contains(&code) {
                        if !(self.eat(b'\\') && self.eat(b'u')) {
                            return Err(self.error("unpaired surrogate"));
                        }
                        let low = self.hex4()?;
                        if !(0xDC00..0xE000).contains(&low) {
                            return Err(self.error("unpaired surrogate"));
                        }
                        code = 0x10000 + ((code - 0xD800) << 10) + (low - 0xDC00);
                    }
                    char::from_u32(code).ok_or_else(|| self.error("bad unicode escape"))?
                }
                _ => return Err(self.error("unknown escape")),
            });
        }
    }
}

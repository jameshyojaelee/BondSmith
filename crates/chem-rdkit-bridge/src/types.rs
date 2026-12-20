//! Typed mirror of the `libchem_rdkit` molecule JSON (ABI 1) plus derived properties.

use serde::{Deserialize, Serialize};

use crate::error::MassError;
use crate::mass::{AdductMasses, Composition};

/// How the coordinates in a [`Molecule2D`] were produced.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Layout {
    /// Fresh Schrodinger CoordGen 2D layout.
    Coordgen,
    /// Fresh RDKit native depictor (`RDDepict::compute2DCoords`) 2D layout, used instead of
    /// CoordGen for large macrocycles (largest SSSR ring > 32 atoms) on which CoordGen's
    /// macrocycle builder does not terminate.
    RdkitDepictor,
    /// Coordinates taken unchanged from the input molblock.
    Input,
}

/// IUPAC 2013 CIP descriptor as assigned by RDKit's `CIPLabeler`.
#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(try_from = "String", into = "String")]
pub enum CipLabel {
    /// Tetrahedral R.
    R,
    /// Tetrahedral S.
    S,
    /// Pseudoasymmetric r.
    PseudoR,
    /// Pseudoasymmetric s.
    PseudoS,
    /// Double bond E.
    E,
    /// Double bond Z.
    Z,
    /// Axial M.
    M,
    /// Axial P.
    P,
    /// Pseudoasymmetric axial m.
    PseudoM,
    /// Pseudoasymmetric axial p.
    PseudoP,
    /// Pseudoasymmetric double bond seqCis.
    SeqCis,
    /// Pseudoasymmetric double bond seqTrans.
    SeqTrans,
    /// Any label this crate does not model explicitly.
    Other(String),
}

impl From<String> for CipLabel {
    fn from(s: String) -> Self {
        match s.as_str() {
            "R" => Self::R,
            "S" => Self::S,
            "r" => Self::PseudoR,
            "s" => Self::PseudoS,
            "E" => Self::E,
            "Z" => Self::Z,
            "M" => Self::M,
            "P" => Self::P,
            "m" => Self::PseudoM,
            "p" => Self::PseudoP,
            "seqCis" => Self::SeqCis,
            "seqTrans" => Self::SeqTrans,
            _ => Self::Other(s),
        }
    }
}

impl From<CipLabel> for String {
    fn from(l: CipLabel) -> Self {
        match l {
            CipLabel::R => "R".into(),
            CipLabel::S => "S".into(),
            CipLabel::PseudoR => "r".into(),
            CipLabel::PseudoS => "s".into(),
            CipLabel::E => "E".into(),
            CipLabel::Z => "Z".into(),
            CipLabel::M => "M".into(),
            CipLabel::P => "P".into(),
            CipLabel::PseudoM => "m".into(),
            CipLabel::PseudoP => "p".into(),
            CipLabel::SeqCis => "seqCis".into(),
            CipLabel::SeqTrans => "seqTrans".into(),
            CipLabel::Other(s) => s,
        }
    }
}

/// RDKit chiral tag of an atom (parity relative to its neighbour order).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ChiralTag {
    /// No tetrahedral parity.
    None,
    /// Clockwise.
    Cw,
    /// Counter-clockwise.
    Ccw,
    /// Square-planar / trigonal-bipyramidal / octahedral.
    Nontetrahedral,
    /// Anything else.
    #[serde(other)]
    Other,
}

/// Kekule bond order used for drawing (aromaticity is reported separately).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BondKind {
    /// Single.
    Single,
    /// Double.
    Double,
    /// Triple.
    Triple,
    /// Quadruple.
    Quadruple,
    /// Aromatic (only if kekulization was impossible).
    Aromatic,
    /// Dative / coordinate.
    Dative,
    /// Zero-order.
    Zero,
    /// Hydrogen bond.
    Hydrogen,
    /// Anything else.
    #[serde(other)]
    Other,
}

/// Stereo wedge drawn on a single bond; the narrow end is at `Bond2D::begin`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum WedgeKind {
    /// Plain bond.
    None,
    /// Solid wedge (towards viewer).
    Wedge,
    /// Hashed wedge (away from viewer).
    Hash,
    /// Wavy bond (unknown configuration).
    Wavy,
}

/// RDKit bond stereo flag.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BondStereo {
    /// No stereo.
    None,
    /// Unknown / either.
    Any,
    /// Z.
    Z,
    /// E.
    E,
    /// Cis (relative to stereo atoms).
    Cis,
    /// Trans (relative to stereo atoms).
    Trans,
    /// Atropisomer clockwise.
    AtropCw,
    /// Atropisomer counter-clockwise.
    AtropCcw,
    /// Anything else.
    #[serde(other)]
    Other,
}

/// One atom with its 2D position.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Atom2D {
    /// Index in the molecule (== input order for molblocks).
    pub idx: u32,
    /// Element symbol (`*` for dummy atoms).
    pub symbol: String,
    /// Atomic number (0 for dummy atoms).
    pub atomic_num: u8,
    /// Mass number if isotopically labelled, else 0.
    pub isotope: u16,
    /// Formal charge.
    pub formal_charge: i32,
    /// Implicit + explicit-count hydrogens (H atoms present as graph nodes are NOT counted).
    pub num_hs: u32,
    /// Radical electrons.
    pub num_radical_electrons: u32,
    /// Aromatic flag of the sanitized molecule.
    pub aromatic: bool,
    /// X coordinate (CoordGen bond length is 1.0).
    pub x: f64,
    /// Y coordinate (Y up, molfile convention).
    pub y: f64,
    /// CIP label, if the atom is a stereocentre.
    pub cip: Option<CipLabel>,
    /// RDKit chiral tag.
    pub chiral_tag: ChiralTag,
}

/// One bond.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Bond2D {
    /// Bond index.
    pub idx: u32,
    /// Begin atom index (narrow end of a wedge).
    pub begin: u32,
    /// End atom index.
    pub end: u32,
    /// Kekule bond order.
    #[serde(rename = "type")]
    pub kind: BondKind,
    /// Aromatic flag of the sanitized molecule.
    pub aromatic: bool,
    /// Wedge to draw.
    pub wedge: WedgeKind,
    /// CIP label for stereo double bonds.
    pub cip: Option<CipLabel>,
    /// RDKit bond stereo flag.
    pub stereo: BondStereo,
    /// Draw as a crossed double bond (unknown E/Z).
    pub crossed: bool,
}

/// Whether a stereo element is an atom or a bond.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum StereoKind {
    /// Stereocentre.
    Atom,
    /// Stereo double bond / atropisomeric bond.
    Bond,
}

/// Whether a potential stereo element has a defined configuration.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum StereoSpecified {
    /// Configuration given.
    Specified,
    /// Could be stereogenic but no configuration given.
    Unspecified,
    /// Explicitly marked unknown (wavy / crossed).
    Unknown,
}

/// A potential stereo element found by RDKit's `findPotentialStereo`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct StereoElement {
    /// Atom or bond.
    pub kind: StereoKind,
    /// Atom or bond index.
    pub index: u32,
    /// Specification state.
    pub specified: StereoSpecified,
    /// CIP label if assigned.
    pub cip: Option<CipLabel>,
}

/// Full result of a bridge call (ABI 1 JSON).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Molecule2D {
    /// ABI revision that produced this payload.
    pub abi: u32,
    /// Where the coordinates came from.
    pub layout: Layout,
    /// RDKit canonical isomeric SMILES.
    pub canonical_smiles: String,
    /// Standard InChI (IUPAC InChI 1.07.3), if InChI generation succeeded.
    pub inchi: Option<String>,
    /// Standard InChIKey.
    pub inchikey: Option<String>,
    /// InChI API return code (0 = OK, 1 = warning).
    pub inchi_return_code: i32,
    /// InChI warning / error text.
    pub inchi_message: Option<String>,
    /// RDKit's own formula (cross-check only; use [`MoleculeProperties::hill_formula`]).
    pub rdkit_formula: String,
    /// RDKit's own average MW (cross-check only).
    pub rdkit_avg_mw: f64,
    /// RDKit's own exact MW (cross-check only; no electron-mass correction).
    pub rdkit_exact_mw: f64,
    /// Sum of formal charges.
    pub net_charge: i32,
    /// Number of disconnected fragments (salts > 1).
    pub num_fragments: u32,
    /// Potential stereo elements.
    pub stereo: Vec<StereoElement>,
    /// Atoms.
    pub atoms: Vec<Atom2D>,
    /// Bonds.
    pub bonds: Vec<Bond2D>,
    /// V3000 molblock of the same molecule (Kekule form, same atom order).
    pub molblock_v3000: String,
}

/// A CIP label attached to an atom or bond index.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CipAssignment {
    /// Atom or bond.
    pub kind: StereoKind,
    /// Atom or bond index.
    pub index: u32,
    /// Label.
    pub label: CipLabel,
}

/// Chemist-facing properties derived from a [`Molecule2D`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct MoleculeProperties {
    /// Hill-system formula (charge suffix when the net charge is non-zero).
    pub hill_formula: String,
    /// Average molecular weight from CIAAW standard atomic weights (Da).
    pub average_mw: f64,
    /// Monoisotopic mass (AME2020 nuclide masses, CODATA 2022 electron-mass correction for
    /// the net charge) (Da).
    pub monoisotopic_mass: f64,
    /// Sum of formal charges.
    pub net_charge: i32,
    /// Canonical isomeric SMILES.
    pub canonical_smiles: String,
    /// Standard InChI.
    pub inchi: Option<String>,
    /// Standard InChIKey.
    pub inchikey: Option<String>,
    /// All CIP labels (atoms first, then bonds), ordered by index.
    pub cip: Vec<CipAssignment>,
    /// ESI adducts of the neutral molecule (`None` when the net charge is non-zero).
    pub adducts: Option<AdductMasses>,
}

impl Molecule2D {
    /// Elemental / isotopic composition including implicit hydrogens.
    pub fn composition(&self) -> Composition {
        let mut c = Composition::new();
        for a in &self.atoms {
            c.add(a.atomic_num, a.isotope, 1);
            if a.num_hs > 0 {
                c.add(1, 0, a.num_hs);
            }
        }
        c.set_net_charge(self.net_charge);
        c
    }

    /// CIP labels of atoms (then bonds), by index.
    pub fn cip_assignments(&self) -> Vec<CipAssignment> {
        let atoms = self.atoms.iter().filter_map(|a| {
            a.cip.clone().map(|label| CipAssignment {
                kind: StereoKind::Atom,
                index: a.idx,
                label,
            })
        });
        let bonds = self.bonds.iter().filter_map(|b| {
            b.cip.clone().map(|label| CipAssignment {
                kind: StereoKind::Bond,
                index: b.idx,
                label,
            })
        });
        atoms.chain(bonds).collect()
    }

    /// CIP label of atom `idx`, if any.
    pub fn atom_cip(&self, idx: usize) -> Option<&CipLabel> {
        self.atoms.get(idx).and_then(|a| a.cip.as_ref())
    }

    /// Formula, masses, identifiers, CIP labels and adducts.
    pub fn properties(&self) -> Result<MoleculeProperties, MassError> {
        let comp = self.composition();
        let monoisotopic_mass = comp.monoisotopic_mass()?;
        Ok(MoleculeProperties {
            hill_formula: comp.hill_formula(),
            average_mw: comp.average_mass()?,
            monoisotopic_mass,
            net_charge: self.net_charge,
            canonical_smiles: self.canonical_smiles.clone(),
            inchi: self.inchi.clone(),
            inchikey: self.inchikey.clone(),
            cip: self.cip_assignments(),
            adducts: if self.net_charge == 0 {
                Some(AdductMasses::for_neutral_mass(monoisotopic_mass))
            } else {
                None
            },
        })
    }
}

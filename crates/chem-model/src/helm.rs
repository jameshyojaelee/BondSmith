//! Pure-Rust Biopolymer, Peptide, and Oligonucleotide (HELM) Builder.
//!
//! Parses 1-letter (`ACDEFGHIKLMNPQRSTVWY`, `Ac-GGRGDS-NH2`, `5'-mA*mG*C*U-3'`), 3-letter
//! (`Ala-Gly-Ser`), and simple HELM 1.0 strings (`PEPTIDE1{A.G.S.K}$$$$`,
//! `RNA1{R(A)P.R(G)P.R(U)}$$$$`) for:
//! - Peptides (20 canonical L-amino acids, D-variants `dA`..`dY` / `D-Ala`..`D-Tyr`,
//!   N/C-terminal caps `Ac-`, `For-`, `Boc-`, `Fmoc-`, `Bz-`, `-OH`, `-NH2`, `-OMe`, `-OEt`,
//!   head-to-tail cyclization, and Cys–Cys disulfide bridges)
//! - DNA (`A/C/G/T` or `dA/dC/dG/dT`)
//! - RNA (`A/C/G/U` or `rA/rC/rG/rU`)
//! - Modified oligonucleotides (`2'-OMe`, `2'-F`, `LNA`, and phosphorothioate `*` / `[sP]` linkages)
//!
//! Produces deterministic canonical SMILES, a clean 2D [`SceneGraph`], bead-view
//! [`MonomerBead`] descriptors, Hill molecular formula, exact neutral monoisotopic mass,
//! IUPAC average molecular weight, and a multi-charge ESI m/z envelope (`[M+H]+`..`[M+4H]4+`,
//! `[M-H]-`..`[M-3H]3-`) using the CODATA 2022 electron rest mass.

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::TAU;
use std::fmt::Write as _;

use serde::{Deserialize, Serialize};

use crate::ids::{AtomId, BondId};
use crate::naming::scene_from_smiles;
use crate::scene::{
    AtomBadge, BondOrder, DEFAULT_STYLE_ID, Point2D, SceneAtom, SceneBond, SceneGraph,
};

/// CODATA 2022 electron rest mass in unified atomic mass units (`u` / `Da`).
pub const CODATA_2022_ELECTRON_MASS_DA: f64 = 0.000_548_579_909_044_1;

/// Exact monoisotopic atomic mass of neutral ¹H (`Da`), consistent with `crate::stoich`.
const H_MONOISOTOPIC_DA: f64 = 1.007_825_032;

/// IUPAC standard average atomic weight of H (`Da`), consistent with `crate::stoich`.
const H_AVERAGE_DA: f64 = 1.008;

/// Exact proton mass (`m(¹H) − mₑ`) in Daltons using the CODATA 2022 electron mass.
pub const PROTON_MASS_DA: f64 = H_MONOISOTOPIC_DA - CODATA_2022_ELECTRON_MASS_DA;

/// Average proton mass (`AW(H) − mₑ`) in Daltons for average-mass ESI envelopes.
const PROTON_AVG_MASS_DA: f64 = H_AVERAGE_DA - CODATA_2022_ELECTRON_MASS_DA;

/// Default ACS 14.4 pt bond length used when depicting atomic 2D scenes.
const DEFAULT_BOND_LEN_PT: f64 = 14.4;

/// Center-to-center spacing (pt) between adjacent monomers in the bead schematic view.
const BEAD_STEP_PT: f64 = 36.0;

/// Maximum input sequence length to guard against pathological allocations.
const MAX_SEQUENCE_BYTES: usize = 16_384;

/// Polymer class built by [`build_biopolymer`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BiopolymerKind {
    Peptide,
    Dna,
    Rna,
    ModifiedOligo,
}

/// Sugar backbone chemistry for a monomer bead.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SugarModification {
    None,
    Deoxyribose,
    Ribose,
    TwoPrimeOMe,
    TwoPrimeF,
    Lna,
}

/// Covalent linkage connecting a monomer to the following monomer (or terminal end).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum LinkageKind {
    Peptide,
    Phosphodiester,
    Phosphorothioate,
    Disulfide,
    Terminal,
}

/// Single monomer descriptor for bead-view / HELM schematic rendering.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MonomerBead {
    /// 1-based monomer position along the biopolymer chain.
    pub index: usize,
    /// Display symbol on the bead (e.g. `"Ala"`, `"dPhe"`, `"mA"`, `"fG"`, `"LNA-T"`).
    pub symbol: String,
    /// Compact 1–3 character code (e.g. `"A"`, `"dF"`, `"mA"`).
    pub short_code: String,
    /// Full chemical monomer name.
    pub name: String,
    /// `true` for D-amino acid stereoisomers.
    pub is_d_isomer: bool,
    /// Pentose sugar chemistry for oligonucleotides (`SugarModification::None` for peptides).
    pub sugar: SugarModification,
    /// Linkage from this monomer to the next monomer (`Terminal` on the last linear residue).
    pub next_linkage: LinkageKind,
    /// Suggested hex color for bead rendering.
    pub color_hex: String,
    /// 2D schematic bead center in typographic points (`pt`).
    pub position: Point2D,
}

/// One charge state in the electrospray ionization (ESI) mass-to-charge envelope.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EsiIon {
    /// Standard adduct label (`"[M+H]+"`, `"[M+2H]2+"`, `"[M-2H]2-"`, etc.).
    pub label: String,
    /// Signed integer charge state (`+1..=+4`, `-1..=-3`).
    pub charge: i8,
    /// Exact monoisotopic `m/z` computed with CODATA 2022 electron mass.
    pub mz: f64,
    /// Average-mass `m/z` computed with IUPAC standard atomic weights.
    pub average_mz: f64,
}

/// Complete output produced by [`build_biopolymer`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BiopolymerBuildResult {
    pub kind: BiopolymerKind,
    pub normalized_sequence: String,
    pub helm: String,
    pub cyclic: bool,
    pub smiles: String,
    pub scene: SceneGraph,
    pub beads: Vec<MonomerBead>,
    pub monomer_count: usize,
    /// Neutral Hill-system molecular formula (e.g. `"C8H15N3O5"`, `"C39H50N15O22P3"`).
    pub formula: String,
    /// Neutral elemental composition map (`"C"`, `"H"`, `"N"`, `"O"`, `"F"`, `"P"`, `"S"`).
    pub element_counts: BTreeMap<String, u32>,
    /// Exact neutral monoisotopic mass (`Da`).
    pub monoisotopic_mass: f64,
    /// IUPAC average molecular weight (`Da`).
    pub average_mw: f64,
    /// Multi-charge positive and negative ESI `m/z` envelope.
    pub esi_envelope: Vec<EsiIon>,
    /// 1-based residue index pairs linked by disulfide bonds (peptides).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub disulfide_bridges: Vec<(usize, usize)>,
}

impl BiopolymerBuildResult {
    /// Looks up the exact monoisotopic `m/z` for a signed ESI charge state (`+1..=+4`, `-1..=-3`).
    #[must_use]
    pub fn esi_mz(&self, charge: i8) -> Option<f64> {
        self.esi_envelope
            .iter()
            .find(|ion| ion.charge == charge)
            .map(|ion| ion.mz)
    }

    /// Looks up an [`EsiIon`] by its exact label (e.g. `"[M+2H]2+"` or `"[M-2H]2-"`).
    #[must_use]
    pub fn esi_ion(&self, label: &str) -> Option<&EsiIon> {
        self.esi_envelope.iter().find(|ion| ion.label == label)
    }
}

/// Parses a peptide, DNA, RNA, or modified oligonucleotide sequence (1-letter, 3-letter, or
/// simple HELM 1.0 notation) and builds its canonical SMILES, 2D [`SceneGraph`], bead-view
/// descriptors, Hill formula, exact neutral monoisotopic mass, average MW, and ESI envelope.
pub fn build_biopolymer(
    sequence: &str,
    kind: BiopolymerKind,
    cyclic: bool,
) -> Result<BiopolymerBuildResult, String> {
    let trimmed = sequence.trim();
    if trimmed.is_empty() {
        return Err("biopolymer sequence must not be empty".to_owned());
    }
    if trimmed.len() > MAX_SEQUENCE_BYTES {
        return Err(format!(
            "biopolymer sequence exceeds maximum allowed length of {MAX_SEQUENCE_BYTES} bytes"
        ));
    }

    match kind {
        BiopolymerKind::Peptide => build_peptide(trimmed, cyclic),
        BiopolymerKind::Dna | BiopolymerKind::Rna | BiopolymerKind::ModifiedOligo => {
            build_oligonucleotide(trimmed, kind, cyclic)
        }
    }
}

// ============================================================================
// Elemental composition & mass engine (consistent with crate::stoich)
// ============================================================================

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
struct Composition {
    c: u32,
    h: u32,
    n: u32,
    o: u32,
    f: u32,
    p: u32,
    s: u32,
}

impl Composition {
    const fn new(c: u32, h: u32, n: u32, o: u32, f: u32, p: u32, s: u32) -> Self {
        Self {
            c,
            h,
            n,
            o,
            f,
            p,
            s,
        }
    }

    fn add(&mut self, other: Self) {
        self.c += other.c;
        self.h += other.h;
        self.n += other.n;
        self.o += other.o;
        self.f += other.f;
        self.p += other.p;
        self.s += other.s;
    }

    fn sub_h(&mut self, count: u32) -> Result<(), String> {
        if self.h < count {
            return Err("hydrogen count underflow during bond condensation".to_owned());
        }
        self.h -= count;
        Ok(())
    }

    fn to_map(self) -> BTreeMap<String, u32> {
        let mut m = BTreeMap::new();
        for (sym, cnt) in [
            ("C", self.c),
            ("F", self.f),
            ("H", self.h),
            ("N", self.n),
            ("O", self.o),
            ("P", self.p),
            ("S", self.s),
        ] {
            if cnt > 0 {
                m.insert(sym.to_owned(), cnt);
            }
        }
        m
    }

    fn hill_formula(self) -> String {
        let map = self.to_map();
        let mut out = String::new();
        if self.c > 0 {
            push_count(&mut out, "C", self.c);
            if self.h > 0 {
                push_count(&mut out, "H", self.h);
            }
            for (sym, cnt) in &map {
                if sym != "C" && sym != "H" {
                    push_count(&mut out, sym, *cnt);
                }
            }
        } else {
            for (sym, cnt) in &map {
                push_count(&mut out, sym, *cnt);
            }
        }
        out
    }

    fn monoisotopic_mass(self) -> f64 {
        f64::from(self.c) * 12.0
            + f64::from(self.h) * H_MONOISOTOPIC_DA
            + f64::from(self.n) * 14.003_074_004
            + f64::from(self.o) * 15.994_914_619
            + f64::from(self.f) * 18.998_403_163
            + f64::from(self.p) * 30.973_761_998
            + f64::from(self.s) * 31.972_071_174
    }

    fn average_mw(self) -> f64 {
        f64::from(self.c) * 12.011
            + f64::from(self.h) * H_AVERAGE_DA
            + f64::from(self.n) * 14.007
            + f64::from(self.o) * 15.999
            + f64::from(self.f) * 18.998
            + f64::from(self.p) * 30.974
            + f64::from(self.s) * 32.06
    }
}

fn push_count(out: &mut String, sym: &str, cnt: u32) {
    out.push_str(sym);
    if cnt > 1 {
        let _ = write!(out, "{cnt}");
    }
}

fn compute_esi_envelope(mono_mass: f64, avg_mass: f64) -> Vec<EsiIon> {
    let states: &[(i8, &str)] = &[
        (1, "[M+H]+"),
        (2, "[M+2H]2+"),
        (3, "[M+3H]3+"),
        (4, "[M+4H]4+"),
        (-1, "[M-H]-"),
        (-2, "[M-2H]2-"),
        (-3, "[M-3H]3-"),
    ];
    states
        .iter()
        .map(|&(z, label)| {
            let abs_z = f64::from(z.unsigned_abs());
            let signed_z = f64::from(z);
            let mz = ((mono_mass + signed_z * PROTON_MASS_DA) / abs_z).max(0.0);
            let average_mz = ((avg_mass + signed_z * PROTON_AVG_MASS_DA) / abs_z).max(0.0);
            EsiIon {
                label: label.to_owned(),
                charge: z,
                mz,
                average_mz,
            }
        })
        .collect()
}

// ============================================================================
// Ring closure allocator for deterministic SMILES assembly
// ============================================================================

#[derive(Default)]
struct RingAllocator {
    in_use: BTreeSet<u32>,
}

impl RingAllocator {
    fn acquire(&mut self) -> Result<u32, String> {
        for n in 1..=99u32 {
            if self.in_use.insert(n) {
                return Ok(n);
            }
        }
        Err("exceeded maximum simultaneous SMILES ring closures (99)".to_owned())
    }

    fn release(&mut self, n: u32) {
        self.in_use.remove(&n);
    }

    fn fmt_ring(n: u32) -> String {
        if n < 10 {
            format!("{n}")
        } else {
            format!("%{n:02}")
        }
    }
}

// ============================================================================
// Peptide builder
// ============================================================================

#[derive(Clone, Copy)]
struct AminoAcidDef {
    one: char,
    three: &'static str,
    name: &'static str,
    /// In-chain residue composition (`-NH-CHR-CO-`, free amino acid minus H2O).
    comp: Composition,
    color_hex: &'static str,
}

const AMINO_ACIDS: &[AminoAcidDef] = &[
    AminoAcidDef {
        one: 'A',
        three: "Ala",
        name: "Alanine",
        comp: Composition::new(3, 5, 1, 1, 0, 0, 0),
        color_hex: "#4b5563",
    },
    AminoAcidDef {
        one: 'R',
        three: "Arg",
        name: "Arginine",
        comp: Composition::new(6, 12, 4, 1, 0, 0, 0),
        color_hex: "#2563eb",
    },
    AminoAcidDef {
        one: 'N',
        three: "Asn",
        name: "Asparagine",
        comp: Composition::new(4, 6, 2, 2, 0, 0, 0),
        color_hex: "#0d9488",
    },
    AminoAcidDef {
        one: 'D',
        three: "Asp",
        name: "Aspartic acid",
        comp: Composition::new(4, 5, 1, 3, 0, 0, 0),
        color_hex: "#dc2626",
    },
    AminoAcidDef {
        one: 'C',
        three: "Cys",
        name: "Cysteine",
        comp: Composition::new(3, 5, 1, 1, 0, 0, 1),
        color_hex: "#ca8a04",
    },
    AminoAcidDef {
        one: 'E',
        three: "Glu",
        name: "Glutamic acid",
        comp: Composition::new(5, 7, 1, 3, 0, 0, 0),
        color_hex: "#dc2626",
    },
    AminoAcidDef {
        one: 'Q',
        three: "Gln",
        name: "Glutamine",
        comp: Composition::new(5, 8, 2, 2, 0, 0, 0),
        color_hex: "#0d9488",
    },
    AminoAcidDef {
        one: 'G',
        three: "Gly",
        name: "Glycine",
        comp: Composition::new(2, 3, 1, 1, 0, 0, 0),
        color_hex: "#6b7280",
    },
    AminoAcidDef {
        one: 'H',
        three: "His",
        name: "Histidine",
        comp: Composition::new(6, 7, 3, 1, 0, 0, 0),
        color_hex: "#2563eb",
    },
    AminoAcidDef {
        one: 'I',
        three: "Ile",
        name: "Isoleucine",
        comp: Composition::new(6, 11, 1, 1, 0, 0, 0),
        color_hex: "#4b5563",
    },
    AminoAcidDef {
        one: 'L',
        three: "Leu",
        name: "Leucine",
        comp: Composition::new(6, 11, 1, 1, 0, 0, 0),
        color_hex: "#4b5563",
    },
    AminoAcidDef {
        one: 'K',
        three: "Lys",
        name: "Lysine",
        comp: Composition::new(6, 12, 2, 1, 0, 0, 0),
        color_hex: "#2563eb",
    },
    AminoAcidDef {
        one: 'M',
        three: "Met",
        name: "Methionine",
        comp: Composition::new(5, 9, 1, 1, 0, 0, 1),
        color_hex: "#ca8a04",
    },
    AminoAcidDef {
        one: 'F',
        three: "Phe",
        name: "Phenylalanine",
        comp: Composition::new(9, 9, 1, 1, 0, 0, 0),
        color_hex: "#7c3aed",
    },
    AminoAcidDef {
        one: 'P',
        three: "Pro",
        name: "Proline",
        comp: Composition::new(5, 7, 1, 1, 0, 0, 0),
        color_hex: "#ea580c",
    },
    AminoAcidDef {
        one: 'S',
        three: "Ser",
        name: "Serine",
        comp: Composition::new(3, 5, 1, 2, 0, 0, 0),
        color_hex: "#0d9488",
    },
    AminoAcidDef {
        one: 'T',
        three: "Thr",
        name: "Threonine",
        comp: Composition::new(4, 7, 1, 2, 0, 0, 0),
        color_hex: "#0d9488",
    },
    AminoAcidDef {
        one: 'W',
        three: "Trp",
        name: "Tryptophan",
        comp: Composition::new(11, 10, 2, 1, 0, 0, 0),
        color_hex: "#7c3aed",
    },
    AminoAcidDef {
        one: 'Y',
        three: "Tyr",
        name: "Tyrosine",
        comp: Composition::new(9, 9, 1, 2, 0, 0, 0),
        color_hex: "#7c3aed",
    },
    AminoAcidDef {
        one: 'V',
        three: "Val",
        name: "Valine",
        comp: Composition::new(5, 9, 1, 1, 0, 0, 0),
        color_hex: "#4b5563",
    },
];

fn lookup_aa_one(c: char) -> Option<&'static AminoAcidDef> {
    AMINO_ACIDS.iter().find(|aa| aa.one == c)
}

fn lookup_aa_three(s: &str) -> Option<&'static AminoAcidDef> {
    AMINO_ACIDS
        .iter()
        .find(|aa| aa.three.eq_ignore_ascii_case(s))
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum NCatCap {
    FreeH,
    Acetyl,
    Formyl,
    Boc,
    Fmoc,
    Benzoyl,
}

impl NCatCap {
    fn comp(self) -> Composition {
        match self {
            Self::FreeH => Composition::new(0, 1, 0, 0, 0, 0, 0),
            Self::Acetyl => Composition::new(2, 3, 0, 1, 0, 0, 0),
            Self::Formyl => Composition::new(1, 1, 0, 1, 0, 0, 0),
            Self::Boc => Composition::new(5, 9, 0, 2, 0, 0, 0),
            Self::Fmoc => Composition::new(15, 11, 0, 2, 0, 0, 0),
            Self::Benzoyl => Composition::new(7, 5, 0, 1, 0, 0, 0),
        }
    }

    fn smiles_prefix(self, rings: &mut RingAllocator) -> Result<String, String> {
        match self {
            Self::FreeH => Ok(String::new()),
            Self::Acetyl => Ok("CC(=O)".to_owned()),
            Self::Formyl => Ok("O=C".to_owned()),
            Self::Boc => Ok("CC(C)(C)OC(=O)".to_owned()),
            Self::Fmoc => {
                let r1 = rings.acquire()?;
                let r2 = rings.acquire()?;
                let r3 = rings.acquire()?;
                let s1 = RingAllocator::fmt_ring(r1);
                let s2 = RingAllocator::fmt_ring(r2);
                let s3 = RingAllocator::fmt_ring(r3);
                // 9-fluorenylmethoxycarbonyl
                let out = format!("O=C(OCC{s1}c{s2}ccccc{s2}-c{s3}ccccc{s1}{s3})");
                rings.release(r3);
                rings.release(r2);
                rings.release(r1);
                Ok(out)
            }
            Self::Benzoyl => {
                let r = rings.acquire()?;
                let sr = RingAllocator::fmt_ring(r);
                let out = format!("O=C(c{sr}ccccc{sr})");
                rings.release(r);
                Ok(out)
            }
        }
    }

    fn helm_token(self) -> Option<&'static str> {
        match self {
            Self::FreeH => None,
            Self::Acetyl => Some("[ac]"),
            Self::Formyl => Some("[for]"),
            Self::Boc => Some("[Boc]"),
            Self::Fmoc => Some("[Fmoc]"),
            Self::Benzoyl => Some("[Bz]"),
        }
    }

    fn seq_prefix(self) -> &'static str {
        match self {
            Self::FreeH => "",
            Self::Acetyl => "Ac-",
            Self::Formyl => "For-",
            Self::Boc => "Boc-",
            Self::Fmoc => "Fmoc-",
            Self::Benzoyl => "Bz-",
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum CCatCap {
    FreeOh,
    AmideNh2,
    MethylEster,
    EthylEster,
}

impl CCatCap {
    fn comp(self) -> Composition {
        match self {
            Self::FreeOh => Composition::new(0, 1, 0, 1, 0, 0, 0),
            Self::AmideNh2 => Composition::new(0, 2, 1, 0, 0, 0, 0),
            Self::MethylEster => Composition::new(1, 3, 0, 1, 0, 0, 0),
            Self::EthylEster => Composition::new(2, 5, 0, 1, 0, 0, 0),
        }
    }

    fn smiles_suffix(self) -> &'static str {
        match self {
            Self::FreeOh => "O",
            Self::AmideNh2 => "N",
            Self::MethylEster => "OC",
            Self::EthylEster => "OCC",
        }
    }

    fn helm_token(self) -> Option<&'static str> {
        match self {
            Self::FreeOh => None,
            Self::AmideNh2 => Some("[am]"),
            Self::MethylEster => Some("[OMe]"),
            Self::EthylEster => Some("[OEt]"),
        }
    }

    fn seq_suffix(self) -> &'static str {
        match self {
            Self::FreeOh => "",
            Self::AmideNh2 => "-NH2",
            Self::MethylEster => "-OMe",
            Self::EthylEster => "-OEt",
        }
    }
}

#[derive(Clone)]
struct PeptideResidue {
    def: &'static AminoAcidDef,
    is_d: bool,
    disulfide_tag: Option<String>,
}

struct ParsedPeptide {
    n_cap: NCatCap,
    c_cap: CCatCap,
    residues: Vec<PeptideResidue>,
    cyclic: bool,
    explicit_disulfides: Vec<(usize, usize)>,
}

fn build_peptide(input: &str, cyclic_flag: bool) -> Result<BiopolymerBuildResult, String> {
    let mut parsed = if is_helm_string(input) {
        parse_helm_peptide(input)?
    } else {
        parse_text_peptide(input)?
    };
    parsed.cyclic = parsed.cyclic || cyclic_flag;

    if parsed.residues.is_empty() {
        return Err("peptide sequence contains no amino acid residues".to_owned());
    }
    if parsed.cyclic {
        if parsed.residues.len() < 2 {
            return Err("cyclic peptide requires at least 2 amino acid residues".to_owned());
        }
        if parsed.n_cap != NCatCap::FreeH || parsed.c_cap != CCatCap::FreeOh {
            return Err(
                "head-to-tail cyclic peptide cannot simultaneously carry N- or C-terminal caps"
                    .to_owned(),
            );
        }
    }

    // Collect disulfide bridges from explicit HELM connections and inline Cys(tag) markers.
    let mut bridges = parsed.explicit_disulfides.clone();
    let mut tagged: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for (idx, res) in parsed.residues.iter().enumerate() {
        if let Some(ref tag) = res.disulfide_tag {
            if res.def.one != 'C' {
                return Err(format!(
                    "disulfide bridge tag `{tag}` can only be applied to Cys, not {}",
                    res.def.three
                ));
            }
            tagged.entry(tag.clone()).or_default().push(idx + 1);
        }
    }
    for (tag, positions) in tagged {
        if positions.len() != 2 {
            return Err(format!(
                "disulfide bridge tag `{tag}` must link exactly 2 Cys residues (found {})",
                positions.len()
            ));
        }
        bridges.push((positions[0], positions[1]));
    }

    // Validate all disulfide bridges.
    let mut bridged_positions = BTreeSet::new();
    let mut normalized_bridges = Vec::with_capacity(bridges.len());
    for (a, b) in bridges {
        if a == 0 || b == 0 || a > parsed.residues.len() || b > parsed.residues.len() || a == b {
            return Err(format!(
                "invalid disulfide bridge between positions {a} and {b} in {}-residue peptide",
                parsed.residues.len()
            ));
        }
        if parsed.residues[a - 1].def.one != 'C' || parsed.residues[b - 1].def.one != 'C' {
            return Err(format!(
                "disulfide bridge ({a}, {b}) requires Cys at both positions"
            ));
        }
        let pair = if a < b { (a, b) } else { (b, a) };
        if !bridged_positions.insert(pair.0) || !bridged_positions.insert(pair.1) {
            return Err(format!(
                "Cys residue participates in multiple disulfide bridges near ({}, {})",
                pair.0, pair.1
            ));
        }
        normalized_bridges.push(pair);
    }
    normalized_bridges.sort();

    // Composition calculation.
    let mut comp = Composition::default();
    for res in &parsed.residues {
        comp.add(res.def.comp);
    }
    if !parsed.cyclic {
        comp.add(parsed.n_cap.comp());
        comp.add(parsed.c_cap.comp());
    }
    for _ in &normalized_bridges {
        comp.sub_h(2)?;
    }

    // Deterministic SMILES assembly.
    let mut rings = RingAllocator::default();
    let mut disulfide_rings: BTreeMap<usize, u32> = BTreeMap::new();
    for &(a, b) in &normalized_bridges {
        let r = rings.acquire()?;
        disulfide_rings.insert(a, r);
        disulfide_rings.insert(b, r);
    }
    let cyc_ring = if parsed.cyclic {
        Some(rings.acquire()?)
    } else {
        None
    };

    let mut smiles = String::new();
    if !parsed.cyclic {
        smiles.push_str(&parsed.n_cap.smiles_prefix(&mut rings)?);
    }

    let n_res = parsed.residues.len();
    for (idx, res) in parsed.residues.iter().enumerate() {
        let pos1 = idx + 1;
        let open_cyc = if idx == 0 { cyc_ring } else { None };
        let close_cyc = if idx + 1 == n_res { cyc_ring } else { None };
        let ss_ring = disulfide_rings.get(&pos1).copied();
        let frag = peptide_residue_smiles(res.def.one, res.is_d, open_cyc, close_cyc, ss_ring, &mut rings)?;
        smiles.push_str(&frag);
        // Release disulfide ring once its closing Cys has been emitted.
        if let Some(r) = ss_ring
            && normalized_bridges.iter().any(|&(_, b)| b == pos1)
        {
            rings.release(r);
        }
    }
    if !parsed.cyclic {
        smiles.push_str(parsed.c_cap.smiles_suffix());
    }
    if let Some(r) = cyc_ring {
        rings.release(r);
    }

    // Build beads.
    let beads = build_peptide_beads(&parsed.residues, parsed.cyclic);

    // Build 2D SceneGraph (full atomistic depiction via naming::scene_from_smiles,
    // falling back to coarse bead graph for >400-atom macromolecules).
    let scene = scene_from_smiles(&smiles, DEFAULT_STYLE_ID, DEFAULT_BOND_LEN_PT)
        .map(|d| d.scene)
        .unwrap_or_else(|| fallback_bead_scene(&beads, parsed.cyclic, &normalized_bridges));

    // Normalized sequence and HELM 1.0 string.
    let body_norm: String = parsed
        .residues
        .iter()
        .map(|r| {
            if r.is_d {
                format!("d{}", r.def.one)
            } else {
                r.def.one.to_string()
            }
        })
        .collect::<Vec<_>>()
        .join("-");
    let normalized_sequence = if parsed.cyclic {
        format!("cyclo({body_norm})")
    } else {
        format!(
            "{}{body_norm}{}",
            parsed.n_cap.seq_prefix(),
            parsed.c_cap.seq_suffix()
        )
    };

    let mut helm_monomers: Vec<String> = Vec::new();
    let offset = if let Some(ntok) = parsed.n_cap.helm_token() {
        helm_monomers.push(ntok.to_owned());
        1usize
    } else {
        0usize
    };
    for res in &parsed.residues {
        if res.is_d {
            helm_monomers.push(format!("[d{}]", res.def.one));
        } else {
            helm_monomers.push(res.def.one.to_string());
        }
    }
    if let Some(ctok) = parsed.c_cap.helm_token() {
        helm_monomers.push(ctok.to_owned());
    }
    let mut connections: Vec<String> = Vec::new();
    if parsed.cyclic {
        connections.push(format!(
            "PEPTIDE1,PEPTIDE1,{}:R1-{}:R2",
            1 + offset,
            n_res + offset
        ));
    }
    for &(a, b) in &normalized_bridges {
        connections.push(format!(
            "PEPTIDE1,PEPTIDE1,{}:R3-{}:R3",
            a + offset,
            b + offset
        ));
    }
    let helm = format!(
        "PEPTIDE1{{{}}}${}$$$",
        helm_monomers.join("."),
        connections.join("|")
    );

    let monoisotopic_mass = comp.monoisotopic_mass();
    let average_mw = comp.average_mw();
    let esi_envelope = compute_esi_envelope(monoisotopic_mass, average_mw);

    Ok(BiopolymerBuildResult {
        kind: BiopolymerKind::Peptide,
        normalized_sequence,
        helm,
        cyclic: parsed.cyclic,
        smiles,
        scene,
        beads,
        monomer_count: n_res,
        formula: comp.hill_formula(),
        element_counts: comp.to_map(),
        monoisotopic_mass,
        average_mw,
        esi_envelope,
        disulfide_bridges: normalized_bridges,
    })
}

fn peptide_residue_smiles(
    one: char,
    is_d: bool,
    open_cyc: Option<u32>,
    close_cyc: Option<u32>,
    disulfide_ring: Option<u32>,
    rings: &mut RingAllocator,
) -> Result<String, String> {
    let n_cyc = open_cyc.map(RingAllocator::fmt_ring).unwrap_or_default();
    let co_tail = match close_cyc {
        Some(r) => format!("C{}=O", RingAllocator::fmt_ring(r)),
        None => "C(=O)".to_owned(),
    };
    let chiral = if is_d { "[C@H]" } else { "[C@@H]" };

    if one == 'G' {
        return Ok(format!("N{n_cyc}C{co_tail}"));
    }
    if one == 'P' {
        let rp = rings.acquire()?;
        let sp = RingAllocator::fmt_ring(rp);
        let out = format!("N{n_cyc}{sp}{chiral}(CCC{sp}){co_tail}");
        rings.release(rp);
        return Ok(out);
    }

    let sidechain = match one {
        'A' => "C".to_owned(),
        'R' => "CCCNC(=N)N".to_owned(),
        'N' => "CC(=O)N".to_owned(),
        'D' => "CC(=O)O".to_owned(),
        'C' => match disulfide_ring {
            Some(r) => format!("CS{}", RingAllocator::fmt_ring(r)),
            None => "CS".to_owned(),
        },
        'E' => "CCC(=O)O".to_owned(),
        'Q' => "CCC(=O)N".to_owned(),
        'H' => {
            let r = rings.acquire()?;
            let s = RingAllocator::fmt_ring(r);
            let out = format!("Cc{s}cnc[nH]{s}");
            rings.release(r);
            out
        }
        'I' => {
            if is_d {
                "[C@H](C)CC".to_owned()
            } else {
                "[C@@H](C)CC".to_owned()
            }
        }
        'L' => "CC(C)C".to_owned(),
        'K' => "CCCCN".to_owned(),
        'M' => "CCSC".to_owned(),
        'F' => {
            let r = rings.acquire()?;
            let s = RingAllocator::fmt_ring(r);
            let out = format!("Cc{s}ccccc{s}");
            rings.release(r);
            out
        }
        'S' => "CO".to_owned(),
        'T' => {
            if is_d {
                "[C@@H](O)C".to_owned()
            } else {
                "[C@H](O)C".to_owned()
            }
        }
        'W' => {
            let r1 = rings.acquire()?;
            let r2 = rings.acquire()?;
            let s1 = RingAllocator::fmt_ring(r1);
            let s2 = RingAllocator::fmt_ring(r2);
            let out = format!("Cc{s1}c[nH]c{s2}ccccc{s1}{s2}");
            rings.release(r2);
            rings.release(r1);
            out
        }
        'Y' => {
            let r = rings.acquire()?;
            let s = RingAllocator::fmt_ring(r);
            let out = format!("Cc{s}ccc(O)cc{s}");
            rings.release(r);
            out
        }
        'V' => "C(C)C".to_owned(),
        _ => return Err(format!("unsupported amino acid code `{one}`")),
    };

    Ok(format!("N{n_cyc}{chiral}({sidechain}){co_tail}"))
}

fn build_peptide_beads(residues: &[PeptideResidue], cyclic: bool) -> Vec<MonomerBead> {
    let n = residues.len();
    residues
        .iter()
        .enumerate()
        .map(|(i, res)| {
            let position = bead_position(i, n, cyclic);
            let next_linkage = if cyclic || i + 1 < n {
                LinkageKind::Peptide
            } else {
                LinkageKind::Terminal
            };
            let symbol = if res.is_d {
                format!("d{}", res.def.three)
            } else {
                res.def.three.to_owned()
            };
            let short_code = if res.is_d {
                format!("d{}", res.def.one)
            } else {
                res.def.one.to_string()
            };
            let name = if res.def.one == 'G' {
                res.def.name.to_owned()
            } else if res.is_d {
                format!("D-{}", res.def.name)
            } else {
                format!("L-{}", res.def.name)
            };
            MonomerBead {
                index: i + 1,
                symbol,
                short_code,
                name,
                is_d_isomer: res.is_d,
                sugar: SugarModification::None,
                next_linkage,
                color_hex: res.def.color_hex.to_owned(),
                position,
            }
        })
        .collect()
}

fn parse_text_peptide(input: &str) -> Result<ParsedPeptide, String> {
    let mut s = input.trim();
    let mut cyclic = false;
    if let Some(inner) = strip_cyclo_wrapper(s) {
        cyclic = true;
        s = inner.trim();
    }
    if s.is_empty() {
        return Err("peptide sequence is empty".to_owned());
    }

    // Parse optional C-terminal cap (`-NH2`, `-OH`, `-OMe`, `-OEt`) BEFORE N-terminal cap
    // so short peptides like `AC-NH2` or `H-NH2` do not have their residue body misread as an N-cap.
    let mut c_cap = CCatCap::FreeOh;
    if let Some((rest, last)) = s.rsplit_once('-')
        && let Some(cap) = parse_c_cap(last.trim())
    {
        c_cap = cap;
        s = rest.trim();
    }

    // Parse optional N-terminal cap (`Ac-`, `For-`, `Boc-`, `Fmoc-`, `Bz-`, and `H-` only before
    // 3-letter amino acid notation such as `H-Ala-Gly-OH`, `H-ALA-OH`, `H-D-ALA-OH`, or `H-dALA-GLY-OH`).
    let mut n_cap = NCatCap::FreeH;
    let mut stripped_three_letter_h_cap = false;
    if let Some((first, rest)) = s.split_once('-') {
        let first_trimmed = first.trim();
        let rest_trimmed = rest.trim();
        if let Some(cap) = parse_n_cap(first_trimmed) {
            n_cap = cap;
            s = rest_trimmed;
        } else if first_trimmed == "H" && starts_with_three_letter_residue(rest_trimmed) {
            n_cap = NCatCap::FreeH;
            s = rest_trimmed;
            stripped_three_letter_h_cap = true;
        }
    }

    if s.is_empty() {
        return Err("peptide sequence contains caps but no residues".to_owned());
    }

    let residues = if s.contains('-') || stripped_three_letter_h_cap {
        parse_hyphenated_peptide_body(s)?
    } else {
        parse_compact_peptide_body(s)?
    };

    Ok(ParsedPeptide {
        n_cap,
        c_cap,
        residues,
        cyclic,
        explicit_disulfides: Vec::new(),
    })
}

fn strip_cyclo_wrapper(s: &str) -> Option<&str> {
    let rest = s
        .strip_prefix("cyclo(")
        .or_else(|| s.strip_prefix("Cyclo("))
        .or_else(|| s.strip_prefix("CYCLO("))
        .or_else(|| s.strip_prefix("c("))?;
    let inner = rest.strip_suffix(')')?;
    let mut depth = 1usize;
    for ch in inner.chars() {
        match ch {
            '(' => depth += 1,
            ')' => {
                depth -= 1;
                if depth == 0 {
                    return None;
                }
            }
            _ => {}
        }
    }
    if depth == 1 { Some(inner) } else { None }
}

fn parse_n_cap(tok: &str) -> Option<NCatCap> {
    match tok {
        "Ac" | "ac" => Some(NCatCap::Acetyl),
        "For" | "for" | "HCO" => Some(NCatCap::Formyl),
        "Boc" | "boc" | "BOC" => Some(NCatCap::Boc),
        "Fmoc" | "fmoc" | "FMOC" => Some(NCatCap::Fmoc),
        "Bz" | "bz" => Some(NCatCap::Benzoyl),
        _ => None,
    }
}

fn parse_helm_n_cap(raw_tok: &str) -> Option<NCatCap> {
    let bracketed = raw_tok.starts_with('[') && raw_tok.ends_with(']');
    let tok = strip_helm_brackets(raw_tok);
    match tok {
        "Ac" | "ac" => Some(NCatCap::Acetyl),
        "AC" if bracketed => Some(NCatCap::Acetyl),
        "For" | "for" | "HCO" => Some(NCatCap::Formyl),
        "Boc" | "boc" | "BOC" => Some(NCatCap::Boc),
        "Fmoc" | "fmoc" | "FMOC" => Some(NCatCap::Fmoc),
        "Bz" | "bz" => Some(NCatCap::Benzoyl),
        _ => None,
    }
}

fn is_title_case_three_letter(s: &str) -> bool {
    let b = s.as_bytes();
    b.len() == 3
        && b[0].is_ascii_uppercase()
        && b[1].is_ascii_lowercase()
        && b[2].is_ascii_lowercase()
}

fn is_plain_three_letter_residue_token(tok: &str) -> bool {
    let Ok((core, _)) = split_disulfide_tag(tok) else {
        return false;
    };
    core.len() == 3 && lookup_aa_three(core).is_some()
}

fn is_three_letter_residue_token(tok: &str) -> bool {
    let Ok((core, _)) = split_disulfide_tag(tok) else {
        return false;
    };
    let check_three = |s: &str| s.len() == 3 && lookup_aa_three(s).is_some();
    if check_three(core) {
        return true;
    }
    core.len() == 4 && core.starts_with('d') && check_three(&core[1..])
}

fn starts_with_three_letter_residue(rest: &str) -> bool {
    let parts: Vec<&str> = rest.split('-').map(str::trim).collect();
    let Some(&first) = parts.first() else {
        return false;
    };
    if (first.eq_ignore_ascii_case("D") || first.eq_ignore_ascii_case("L"))
        && let Some(&second) = parts.get(1)
    {
        return is_plain_three_letter_residue_token(second);
    }
    is_three_letter_residue_token(first)
}

fn parse_c_cap(tok: &str) -> Option<CCatCap> {
    match tok {
        "OH" | "oh" => Some(CCatCap::FreeOh),
        "NH2" | "nh2" | "am" | "CONH2" => Some(CCatCap::AmideNh2),
        "OMe" | "ome" => Some(CCatCap::MethylEster),
        "OEt" | "oet" => Some(CCatCap::EthylEster),
        _ => None,
    }
}

fn parse_hyphenated_peptide_body(body: &str) -> Result<Vec<PeptideResidue>, String> {
    let raw_parts: Vec<&str> = body.split('-').map(str::trim).collect();
    if raw_parts.iter().any(|p| p.is_empty()) {
        return Err(format!(
            "malformed peptide sequence `{body}` with empty hyphenated token"
        ));
    }

    let mut residues = Vec::new();
    let mut i = 0usize;
    while i < raw_parts.len() {
        let part = raw_parts[i];
        // Handle `D-Ala` / `d-Ala` / `L-Ala` two-token stereo prefix followed by a 3-letter AA.
        if (part.eq_ignore_ascii_case("D") || part.eq_ignore_ascii_case("L"))
            && i + 1 < raw_parts.len()
        {
            let (next_core, next_tag) = split_disulfide_tag(raw_parts[i + 1])?;
            if next_core.len() == 3
                && let Some(def) = lookup_aa_three(next_core)
            {
                let is_d = part.eq_ignore_ascii_case("D") && def.one != 'G';
                residues.push(PeptideResidue {
                    def,
                    is_d,
                    disulfide_tag: next_tag,
                });
                i += 2;
                continue;
            }
        }
        residues.push(parse_single_peptide_token(part)?);
        i += 1;
    }
    Ok(residues)
}

fn parse_compact_peptide_body(body: &str) -> Result<Vec<PeptideResidue>, String> {
    // Allow a single strict Title-case 3-letter code (`"Ala"`, `"Cys(1)"`, `"dAla"`, `"dCys(1)"`),
    // while keeping all-uppercase (`"ALA"`) and mixed-case D-tripeptides (`"ASp"`, `"AlA"`,
    // `"VAl"`, `"CYs"`, `"ala"`, `"dALA"`) as compact 1-letter sequences.
    if let Ok((core, tag)) = split_disulfide_tag(body) {
        if is_title_case_three_letter(core)
            && let Some(def) = lookup_aa_three(core)
        {
            return Ok(vec![PeptideResidue {
                def,
                is_d: false,
                disulfide_tag: tag,
            }]);
        }
        if core.len() == 4
            && core.starts_with('d')
            && is_title_case_three_letter(&core[1..])
            && let Some(def) = lookup_aa_three(&core[1..])
        {
            return Ok(vec![PeptideResidue {
                def,
                is_d: def.one != 'G',
                disulfide_tag: tag,
            }]);
        }
    }

    // Parse compact 1-letter stream (supporting `dA`..`dY`, lowercase D-amino acids `a`..`y`
    // such as `RGDfV`, and optional `(tag)`/`[tag]` on Cys).
    let chars: Vec<char> = body.chars().collect();
    let mut residues = Vec::new();
    let mut i = 0usize;
    while i < chars.len() {
        let ch = chars[i];
        if ch.is_whitespace() {
            i += 1;
            continue;
        }
        let (is_d, code_ch) = if ch == 'd'
            && i + 1 < chars.len()
            && chars[i + 1].is_ascii_uppercase()
        {
            i += 2;
            (true, chars[i - 1])
        } else if ch.is_ascii_uppercase() {
            i += 1;
            (false, ch)
        } else if ch.is_ascii_lowercase() {
            i += 1;
            (true, ch.to_ascii_uppercase())
        } else {
            return Err(format!(
                "invalid amino acid residue `{ch}` in peptide sequence `{body}`"
            ));
        };

        let Some(def) = lookup_aa_one(code_ch) else {
            return Err(format!(
                "invalid amino acid residue `{}` in peptide sequence `{body}`",
                if is_d {
                    format!("d{code_ch}")
                } else {
                    code_ch.to_string()
                }
            ));
        };

        let mut disulfide_tag = None;
        if i < chars.len() && (chars[i] == '(' || chars[i] == '[') {
            let close = if chars[i] == '(' { ')' } else { ']' };
            let start = i + 1;
            let mut j = start;
            while j < chars.len() && chars[j] != close {
                j += 1;
            }
            if j >= chars.len() || j == start {
                return Err(format!(
                    "unterminated disulfide annotation in peptide sequence `{body}`"
                ));
            }
            disulfide_tag = Some(chars[start..j].iter().collect());
            i = j + 1;
        }

        residues.push(PeptideResidue {
            def,
            is_d: is_d && def.one != 'G',
            disulfide_tag,
        });
    }
    Ok(residues)
}

fn parse_single_peptide_token(token: &str) -> Result<PeptideResidue, String> {
    let (core, disulfide_tag) = split_disulfide_tag(token)?;
    if core.is_empty() {
        return Err(format!("empty peptide residue token `{token}`"));
    }

    // 1-letter L-amino acid (`A`..`Y`) or lowercase single-letter D-amino acid (`a`..`y`).
    if core.len() == 1 {
        let ch = core.chars().next().unwrap();
        if ch.is_ascii_uppercase()
            && let Some(def) = lookup_aa_one(ch)
        {
            return Ok(PeptideResidue {
                def,
                is_d: false,
                disulfide_tag,
            });
        }
        if ch.is_ascii_lowercase()
            && let Some(def) = lookup_aa_one(ch.to_ascii_uppercase())
        {
            return Ok(PeptideResidue {
                def,
                is_d: def.one != 'G',
                disulfide_tag,
            });
        }
        return Err(format!("invalid amino acid residue `{token}`"));
    }

    // 2-character D-amino acid (`dA`..`dY`).
    if core.len() == 2 && core.starts_with('d') {
        let ch = core.as_bytes()[1] as char;
        if ch.is_ascii_uppercase()
            && let Some(def) = lookup_aa_one(ch)
        {
            return Ok(PeptideResidue {
                def,
                is_d: def.one != 'G',
                disulfide_tag,
            });
        }
        return Err(format!("invalid D-amino acid residue `{token}`"));
    }

    // 3-letter L-amino acid (`Ala`..`Tyr`).
    if core.len() == 3
        && let Some(def) = lookup_aa_three(core)
    {
        return Ok(PeptideResidue {
            def,
            is_d: false,
            disulfide_tag,
        });
    }

    // 4-character D-3-letter (`dAla`..`dTyr`).
    if core.len() == 4
        && core.starts_with('d')
        && let Some(def) = lookup_aa_three(&core[1..])
    {
        return Ok(PeptideResidue {
            def,
            is_d: def.one != 'G',
            disulfide_tag,
        });
    }

    Err(format!("invalid peptide residue `{token}`"))
}

fn split_disulfide_tag(tok: &str) -> Result<(&str, Option<String>), String> {
    if let Some(open) = tok.find('(') {
        if !tok.ends_with(')') || open + 1 >= tok.len() - 1 {
            return Err(format!("malformed annotation on residue `{tok}`"));
        }
        Ok((&tok[..open], Some(tok[open + 1..tok.len() - 1].to_owned())))
    } else if let Some(open) = tok.find('[') {
        if !tok.ends_with(']') || open + 1 >= tok.len() - 1 {
            return Err(format!("malformed annotation on residue `{tok}`"));
        }
        Ok((&tok[..open], Some(tok[open + 1..tok.len() - 1].to_owned())))
    } else {
        Ok((tok, None))
    }
}

fn parse_helm_peptide(input: &str) -> Result<ParsedPeptide, String> {
    let (polymer_id, body, conn_section) = split_helm(input)?;
    if !polymer_id.to_ascii_uppercase().starts_with("PEPTIDE") {
        return Err(format!(
            "HELM polymer `{polymer_id}` is incompatible with BiopolymerKind::Peptide"
        ));
    }

    let raw_tokens: Vec<&str> = body.split('.').map(str::trim).collect();
    if raw_tokens.is_empty() || raw_tokens.iter().any(|t| t.is_empty()) {
        return Err(format!("malformed HELM peptide monomer list `{body}`"));
    }

    let mut n_cap = NCatCap::FreeH;
    let mut c_cap = CCatCap::FreeOh;
    let mut start_idx = 0usize;
    let mut end_idx = raw_tokens.len();

    if let Some(cap) = parse_helm_n_cap(raw_tokens[0]) {
        n_cap = cap;
        start_idx = 1;
    }
    if end_idx > start_idx
        && let Some(cap) = parse_c_cap(strip_helm_brackets(raw_tokens[end_idx - 1]))
    {
        c_cap = cap;
        end_idx -= 1;
    }
    if start_idx >= end_idx {
        return Err("HELM peptide contains no amino acid residues".to_owned());
    }

    let mut residues = Vec::with_capacity(end_idx - start_idx);
    for &tok in &raw_tokens[start_idx..end_idx] {
        let unwrapped = strip_helm_brackets(tok);
        residues.push(parse_single_peptide_token(unwrapped)?);
    }

    let mut cyclic = false;
    let mut explicit_disulfides = Vec::new();
    let n_res = residues.len();

    if !conn_section.trim().is_empty() {
        for conn in conn_section.split('|') {
            let conn = conn.trim();
            if conn.is_empty() {
                continue;
            }
            let parts: Vec<&str> = conn.split(',').map(str::trim).collect();
            if parts.len() != 3 {
                return Err(format!("malformed HELM connection `{conn}`"));
            }
            let Some((left, right)) = parts[2].split_once('-') else {
                return Err(format!("malformed HELM attachment pair `{}`", parts[2]));
            };
            let (pos_a, att_a) = parse_helm_attachment(left)?;
            let (pos_b, att_b) = parse_helm_attachment(right)?;
            if pos_a <= start_idx || pos_b <= start_idx {
                return Err(format!(
                    "HELM connection `{conn}` references a terminal cap instead of a residue"
                ));
            }
            let res_a = pos_a - start_idx;
            let res_b = pos_b - start_idx;
            if res_a > n_res || res_b > n_res {
                return Err(format!(
                    "HELM connection `{conn}` residue index out of bounds (len {n_res})"
                ));
            }
            match (att_a.as_str(), att_b.as_str()) {
                ("R1", "R2") | ("R2", "R1")
                    if (res_a == 1 && res_b == n_res) || (res_b == 1 && res_a == n_res) =>
                {
                    cyclic = true;
                }
                ("R3", "R3") => {
                    explicit_disulfides.push((res_a, res_b));
                }
                _ => {
                    return Err(format!(
                        "unsupported HELM peptide connection `{conn}` (expected head-to-tail R1-R2 or disulfide R3-R3)"
                    ));
                }
            }
        }
    }

    Ok(ParsedPeptide {
        n_cap,
        c_cap,
        residues,
        cyclic,
        explicit_disulfides,
    })
}

// ============================================================================
// Oligonucleotide builder (DNA, RNA, ModifiedOligo)
// ============================================================================

#[derive(Clone, Copy, PartialEq, Eq)]
enum Nucleobase {
    Adenine,
    Cytosine,
    Guanine,
    Thymine,
    Uracil,
}

impl Nucleobase {
    fn code(self) -> char {
        match self {
            Self::Adenine => 'A',
            Self::Cytosine => 'C',
            Self::Guanine => 'G',
            Self::Thymine => 'T',
            Self::Uracil => 'U',
        }
    }

    fn name(self) -> &'static str {
        match self {
            Self::Adenine => "adenosine",
            Self::Cytosine => "cytidine",
            Self::Guanine => "guanosine",
            Self::Thymine => "thymidine",
            Self::Uracil => "uridine",
        }
    }

    /// Attached nucleobase composition (free nucleobase minus glycosidic N–H).
    fn comp(self) -> Composition {
        match self {
            Self::Adenine => Composition::new(5, 4, 5, 0, 0, 0, 0),
            Self::Cytosine => Composition::new(4, 4, 3, 1, 0, 0, 0),
            Self::Guanine => Composition::new(5, 4, 5, 1, 0, 0, 0),
            Self::Thymine => Composition::new(5, 5, 2, 2, 0, 0, 0),
            Self::Uracil => Composition::new(4, 3, 2, 2, 0, 0, 0),
        }
    }

    fn color_hex(self) -> &'static str {
        match self {
            Self::Adenine => "#16a34a",
            Self::Cytosine => "#2563eb",
            Self::Guanine => "#d97706",
            Self::Thymine | Self::Uracil => "#dc2626",
        }
    }

    fn smiles(self, rings: &mut RingAllocator) -> Result<String, String> {
        match self {
            Self::Adenine => {
                let r1 = rings.acquire()?;
                let r2 = rings.acquire()?;
                let s1 = RingAllocator::fmt_ring(r1);
                let s2 = RingAllocator::fmt_ring(r2);
                let out = format!("n{s1}cnc{s2}c(N)ncnc{s1}{s2}");
                rings.release(r2);
                rings.release(r1);
                Ok(out)
            }
            Self::Guanine => {
                let r1 = rings.acquire()?;
                let r2 = rings.acquire()?;
                let s1 = RingAllocator::fmt_ring(r1);
                let s2 = RingAllocator::fmt_ring(r2);
                // Kekulé 2-amino-6-oxopurine attached at N9.
                let out = format!("N{s1}C=NC{s2}=C{s1}N=C(N)NC{s2}=O");
                rings.release(r2);
                rings.release(r1);
                Ok(out)
            }
            Self::Cytosine => {
                let r = rings.acquire()?;
                let s = RingAllocator::fmt_ring(r);
                let out = format!("N{s}C=CC(N)=NC{s}=O");
                rings.release(r);
                Ok(out)
            }
            Self::Thymine => {
                let r = rings.acquire()?;
                let s = RingAllocator::fmt_ring(r);
                let out = format!("N{s}C=C(C)C(=O)NC{s}=O");
                rings.release(r);
                Ok(out)
            }
            Self::Uracil => {
                let r = rings.acquire()?;
                let s = RingAllocator::fmt_ring(r);
                let out = format!("N{s}C=CC(=O)NC{s}=O");
                rings.release(r);
                Ok(out)
            }
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum OligoLinker {
    Phosphodiester,
    Phosphorothioate,
}

impl OligoLinker {
    /// Internucleotide linker composition (`P(=O)(OH)` or `P(=S)(OH)`), sitting between
    /// the preceding sugar's `O3'` and the following sugar's `O5'`.
    fn comp(self) -> Composition {
        match self {
            Self::Phosphodiester => Composition::new(0, 1, 0, 2, 0, 1, 0),
            Self::Phosphorothioate => Composition::new(0, 1, 0, 1, 0, 1, 1),
        }
    }

    fn smiles(self) -> &'static str {
        match self {
            Self::Phosphodiester => "P(=O)(O)",
            Self::Phosphorothioate => "P(=S)(O)",
        }
    }

    fn helm_token(self) -> &'static str {
        match self {
            Self::Phosphodiester => "P",
            Self::Phosphorothioate => "[sP]",
        }
    }

    fn linkage_kind(self) -> LinkageKind {
        match self {
            Self::Phosphodiester => LinkageKind::Phosphodiester,
            Self::Phosphorothioate => LinkageKind::Phosphorothioate,
        }
    }
}

/// Bivalent pentose sugar unit `-O5'-[sugar]-O3'-` composition.
fn sugar_comp(sugar: SugarModification) -> Composition {
    match sugar {
        SugarModification::Deoxyribose => Composition::new(5, 7, 0, 3, 0, 0, 0),
        SugarModification::Ribose => Composition::new(5, 7, 0, 4, 0, 0, 0),
        SugarModification::TwoPrimeOMe => Composition::new(6, 9, 0, 4, 0, 0, 0),
        SugarModification::TwoPrimeF => Composition::new(5, 6, 0, 3, 1, 0, 0),
        SugarModification::Lna => Composition::new(6, 7, 0, 4, 0, 0, 0),
        SugarModification::None => Composition::default(),
    }
}

fn sugar_helm_token(sugar: SugarModification) -> &'static str {
    match sugar {
        SugarModification::Deoxyribose => "[dR]",
        SugarModification::Ribose => "R",
        SugarModification::TwoPrimeOMe => "[mR]",
        SugarModification::TwoPrimeF => "[fR]",
        SugarModification::Lna => "[LR]",
        SugarModification::None => "",
    }
}

fn sugar_prefix(sugar: SugarModification, kind: BiopolymerKind) -> &'static str {
    match (sugar, kind) {
        (SugarModification::Deoxyribose, BiopolymerKind::Dna) => "d",
        (SugarModification::Deoxyribose, _) => "d",
        (SugarModification::Ribose, _) => "",
        (SugarModification::TwoPrimeOMe, _) => "m",
        (SugarModification::TwoPrimeF, _) => "f",
        (SugarModification::Lna, _) => "LNA-",
        (SugarModification::None, _) => "",
    }
}

fn sugar_full_prefix(sugar: SugarModification) -> &'static str {
    match sugar {
        SugarModification::Deoxyribose => "2'-deoxy",
        SugarModification::Ribose => "",
        SugarModification::TwoPrimeOMe => "2'-O-methyl",
        SugarModification::TwoPrimeF => "2'-fluoro-2'-deoxy",
        SugarModification::Lna => "LNA-",
        SugarModification::None => "",
    }
}

struct NucleotideUnit {
    sugar: SugarModification,
    base: Nucleobase,
    /// Linker following this nucleotide (`None` only on the last residue of a linear oligo).
    next_linker: Option<OligoLinker>,
}

struct ParsedOligo {
    units: Vec<NucleotideUnit>,
    five_prime_cap: Option<OligoLinker>,
    three_prime_cap: Option<OligoLinker>,
    cyclic: bool,
}

fn build_oligonucleotide(
    input: &str,
    kind: BiopolymerKind,
    cyclic_flag: bool,
) -> Result<BiopolymerBuildResult, String> {
    let mut parsed = if is_helm_string(input) {
        parse_helm_oligo(input, kind)?
    } else {
        parse_text_oligo(input, kind)?
    };
    parsed.cyclic = parsed.cyclic || cyclic_flag;

    if parsed.units.is_empty() {
        return Err("oligonucleotide sequence contains no nucleotides".to_owned());
    }
    if parsed.cyclic {
        if parsed.units.len() < 2 {
            return Err("cyclic oligonucleotide requires at least 2 nucleotides".to_owned());
        }
        if parsed.five_prime_cap.is_some() || parsed.three_prime_cap.is_some() {
            return Err(
                "circular oligonucleotide cannot carry free 5'- or 3'-terminal phosphates"
                    .to_owned(),
            );
        }
    }

    let n = parsed.units.len();
    let closing_linker = if parsed.cyclic {
        Some(
            parsed.units[n - 1]
                .next_linker
                .unwrap_or(OligoLinker::Phosphodiester),
        )
    } else {
        None
    };

    // Exact elemental composition.
    let mut comp = Composition::default();
    for (idx, unit) in parsed.units.iter().enumerate() {
        comp.add(sugar_comp(unit.sugar));
        comp.add(unit.base.comp());
        if idx + 1 < n {
            let linker = unit.next_linker.unwrap_or(OligoLinker::Phosphodiester);
            comp.add(linker.comp());
        }
    }
    if let Some(cyc_lnk) = closing_linker {
        // Circular oligo: 3'-O linked directly to 5'-O via phosphodiester/phosphorothioate.
        comp.add(cyc_lnk.comp());
    } else {
        // Free 5'-OH (or 5'-OPO3H2 / 5'-OP(=S)(OH)2) and free 3'-OH (or 3'-OPO3H2 / 3'-OP(=S)(OH)2).
        match parsed.five_prime_cap {
            Some(OligoLinker::Phosphodiester) => comp.add(Composition::new(0, 2, 0, 3, 0, 1, 0)),
            Some(OligoLinker::Phosphorothioate) => comp.add(Composition::new(0, 2, 0, 2, 0, 1, 1)),
            None => comp.add(Composition::new(0, 1, 0, 0, 0, 0, 0)),
        }
        match parsed.three_prime_cap {
            Some(OligoLinker::Phosphodiester) => comp.add(Composition::new(0, 2, 0, 3, 0, 1, 0)),
            Some(OligoLinker::Phosphorothioate) => comp.add(Composition::new(0, 2, 0, 2, 0, 1, 1)),
            None => comp.add(Composition::new(0, 1, 0, 0, 0, 0, 0)),
        }
    }

    // Deterministic SMILES assembly (5' -> 3').
    let mut rings = RingAllocator::default();
    let cyc_ring = if parsed.cyclic {
        Some(rings.acquire()?)
    } else {
        None
    };

    let mut smiles = String::new();
    match parsed.five_prime_cap {
        Some(OligoLinker::Phosphodiester) => smiles.push_str("OP(=O)(O)"),
        Some(OligoLinker::Phosphorothioate) => smiles.push_str("OP(=S)(O)"),
        None => {}
    }

    for (idx, unit) in parsed.units.iter().enumerate() {
        let open_cyc = if idx == 0 { cyc_ring } else { None };
        let frag = nucleotide_smiles(unit.sugar, unit.base, open_cyc, &mut rings)?;
        smiles.push_str(&frag);
        if idx + 1 < n {
            let linker = unit.next_linker.unwrap_or(OligoLinker::Phosphodiester);
            smiles.push_str(linker.smiles());
        }
    }

    if let (Some(r), Some(lnk)) = (cyc_ring, closing_linker) {
        smiles.push_str(lnk.smiles());
        smiles.push_str(&RingAllocator::fmt_ring(r));
        rings.release(r);
    } else {
        match parsed.three_prime_cap {
            Some(OligoLinker::Phosphodiester) => smiles.push_str("P(=O)(O)O"),
            Some(OligoLinker::Phosphorothioate) => smiles.push_str("P(=S)(O)O"),
            None => {}
        }
    }

    // Build bead descriptors.
    let beads: Vec<MonomerBead> = parsed
        .units
        .iter()
        .enumerate()
        .map(|(i, unit)| {
            let position = bead_position(i, n, parsed.cyclic);
            let next_linkage = if i + 1 < n {
                unit.next_linker
                    .unwrap_or(OligoLinker::Phosphodiester)
                    .linkage_kind()
            } else if let Some(lnk) = closing_linker {
                lnk.linkage_kind()
            } else {
                LinkageKind::Terminal
            };
            let pref = sugar_prefix(unit.sugar, kind);
            let symbol = format!("{pref}{}", unit.base.code());
            let short_code = match unit.sugar {
                SugarModification::Lna => format!("+{}", unit.base.code()),
                _ => symbol.clone(),
            };
            let name = format!("{}{}", sugar_full_prefix(unit.sugar), unit.base.name());
            MonomerBead {
                index: i + 1,
                symbol,
                short_code,
                name,
                is_d_isomer: false,
                sugar: unit.sugar,
                next_linkage,
                color_hex: unit.base.color_hex().to_owned(),
                position,
            }
        })
        .collect();

    let scene = scene_from_smiles(&smiles, DEFAULT_STYLE_ID, DEFAULT_BOND_LEN_PT)
        .map(|d| d.scene)
        .unwrap_or_else(|| fallback_bead_scene(&beads, parsed.cyclic, &[]));

    // Normalized sequence string (5'->3').
    let mut norm_seq = String::new();
    if parsed.cyclic {
        norm_seq.push_str("cyclo(");
    } else {
        norm_seq.push_str("5'-");
    }
    match parsed.five_prime_cap {
        Some(OligoLinker::Phosphodiester) => norm_seq.push_str("p-"),
        Some(OligoLinker::Phosphorothioate) => norm_seq.push_str("ps-"),
        None => {}
    }
    for (i, unit) in parsed.units.iter().enumerate() {
        norm_seq.push_str(sugar_prefix(unit.sugar, kind));
        norm_seq.push(unit.base.code());
        if i + 1 < n {
            match unit.next_linker.unwrap_or(OligoLinker::Phosphodiester) {
                OligoLinker::Phosphodiester => norm_seq.push('-'),
                OligoLinker::Phosphorothioate => norm_seq.push('*'),
            }
        }
    }
    match parsed.three_prime_cap {
        Some(OligoLinker::Phosphodiester) => norm_seq.push_str("-p"),
        Some(OligoLinker::Phosphorothioate) => norm_seq.push_str("-ps"),
        None => {}
    }
    if parsed.cyclic {
        norm_seq.push(')');
    } else {
        norm_seq.push_str("-3'");
    }

    // HELM 1.0 notation (`RNA1{...}$...$$$`).
    let mut helm_parts = Vec::with_capacity(n);
    for (i, unit) in parsed.units.iter().enumerate() {
        let sugar_tok = sugar_helm_token(unit.sugar);
        let base_ch = unit.base.code();
        let lnk_tok = if i + 1 < n {
            unit.next_linker
                .unwrap_or(OligoLinker::Phosphodiester)
                .helm_token()
        } else if let Some(lnk) = closing_linker {
            lnk.helm_token()
        } else if let Some(cap) = parsed.three_prime_cap {
            cap.helm_token()
        } else {
            ""
        };
        if i == 0
            && let Some(cap) = parsed.five_prime_cap
        {
            helm_parts.push(format!("{}.{sugar_tok}({base_ch}){lnk_tok}", cap.helm_token()));
        } else {
            helm_parts.push(format!("{sugar_tok}({base_ch}){lnk_tok}"));
        }
    }
    let conn = if parsed.cyclic {
        format!("RNA1,RNA1,1:R1-{}:R2", n * 3)
    } else {
        String::new()
    };
    let helm = format!("RNA1{{{}}}${conn}$$$", helm_parts.join("."));

    let monoisotopic_mass = comp.monoisotopic_mass();
    let average_mw = comp.average_mw();
    let esi_envelope = compute_esi_envelope(monoisotopic_mass, average_mw);

    Ok(BiopolymerBuildResult {
        kind,
        normalized_sequence: norm_seq,
        helm,
        cyclic: parsed.cyclic,
        smiles,
        scene,
        beads,
        monomer_count: n,
        formula: comp.hill_formula(),
        element_counts: comp.to_map(),
        monoisotopic_mass,
        average_mw,
        esi_envelope,
        disulfide_bridges: Vec::new(),
    })
}

fn nucleotide_smiles(
    sugar: SugarModification,
    base: Nucleobase,
    open_cyc: Option<u32>,
    rings: &mut RingAllocator,
) -> Result<String, String> {
    let o5_cyc = open_cyc.map(RingAllocator::fmt_ring).unwrap_or_default();
    let r_fur = rings.acquire()?;
    let s_fur = RingAllocator::fmt_ring(r_fur);

    let out = match sugar {
        SugarModification::Deoxyribose => {
            let base_smi = base.smiles(rings)?;
            format!("O{o5_cyc}C[C@H]{s_fur}O[C@@H]({base_smi})C[C@@H]{s_fur}O")
        }
        SugarModification::Ribose => {
            let base_smi = base.smiles(rings)?;
            format!("O{o5_cyc}C[C@H]{s_fur}O[C@@H]({base_smi})[C@H](O)[C@@H]{s_fur}O")
        }
        SugarModification::TwoPrimeOMe => {
            let base_smi = base.smiles(rings)?;
            format!("O{o5_cyc}C[C@H]{s_fur}O[C@@H]({base_smi})[C@H](OC)[C@@H]{s_fur}O")
        }
        SugarModification::TwoPrimeF => {
            let base_smi = base.smiles(rings)?;
            format!("O{o5_cyc}C[C@H]{s_fur}O[C@@H]({base_smi})[C@H](F)[C@@H]{s_fur}O")
        }
        SugarModification::Lna => {
            let r_lna = rings.acquire()?;
            let s_lna = RingAllocator::fmt_ring(r_lna);
            let base_smi = base.smiles(rings)?;
            let smi = format!(
                "O{o5_cyc}C[C@@]{s_fur}{s_lna}O[C@@H]({base_smi})[C@H](OC{s_lna})[C@@H]{s_fur}O"
            );
            rings.release(r_lna);
            smi
        }
        SugarModification::None => {
            rings.release(r_fur);
            return Err("missing sugar modification for nucleotide".to_owned());
        }
    };

    rings.release(r_fur);
    Ok(out)
}

fn parse_text_oligo(input: &str, kind: BiopolymerKind) -> Result<ParsedOligo, String> {
    let mut s = input.trim();
    let mut cyclic = false;
    if let Some(inner) = strip_cyclo_wrapper(s) {
        cyclic = true;
        s = inner.trim();
    }

    // Strip optional `5'-` / `5′'-` prefix and `-3'` / `-3′` suffix.
    for prefix in ["5'-", "5′-", "5' ", "5′ ", "5'", "5′"] {
        if let Some(rest) = s.strip_prefix(prefix) {
            s = rest.trim_start();
            break;
        }
    }
    for suffix in ["-3'", "-3′", " 3'", " 3′", "3'", "3′"] {
        if let Some(rest) = s.strip_suffix(suffix) {
            s = rest.trim_end();
            break;
        }
    }

    // Optional terminal phosphates (`5'-PO4-` / `PO4-` / `p-` / `P-` / `p` at 5' end,
    // `-PO4` / `-p` / `-P` at 3' end).
    let mut five_prime_cap: Option<OligoLinker> = None;
    let mut three_prime_cap: Option<OligoLinker> = None;
    for po4_prefix in [
        "PO4-", "po4-", "PO₄-", "po₄-", "PO4 ", "po4 ", "PO₄ ", "po₄ ", "PO4", "po4", "PO₄", "po₄",
    ] {
        if let Some(rest) = s.strip_prefix(po4_prefix) {
            five_prime_cap = Some(OligoLinker::Phosphodiester);
            s = rest.trim_start();
            break;
        }
    }
    if five_prime_cap.is_none() {
        if let Some(rest) = s
            .strip_prefix("ps-")
            .or_else(|| s.strip_prefix("PS-"))
            .or_else(|| s.strip_prefix("Ps-"))
            .or_else(|| s.strip_prefix("pS-"))
            .or_else(|| s.strip_prefix("ps "))
            .or_else(|| s.strip_prefix("PS "))
        {
            five_prime_cap = Some(OligoLinker::Phosphorothioate);
            s = rest.trim_start();
        } else if let Some(rest) = s.strip_prefix("p-").or_else(|| s.strip_prefix("P-")) {
            five_prime_cap = Some(OligoLinker::Phosphodiester);
            s = rest.trim_start();
        } else if s.starts_with('p') && s.len() > 1 {
            five_prime_cap = Some(OligoLinker::Phosphodiester);
            s = &s[1..];
        }
    }
    for ps_suffix in ["-ps", "-PS", "-Ps", "-pS"] {
        if let Some(rest) = s.strip_suffix(ps_suffix) {
            three_prime_cap = Some(OligoLinker::Phosphorothioate);
            s = rest.trim_end();
            break;
        }
    }
    if three_prime_cap.is_none() {
        for po4_suffix in ["-PO4", "-po4", "-PO₄", "-po₄", "-p", "-P"] {
            if let Some(rest) = s.strip_suffix(po4_suffix) {
                three_prime_cap = Some(OligoLinker::Phosphodiester);
                s = rest.trim_end();
                break;
            }
        }
    }

    if s.is_empty() {
        return Err("oligonucleotide sequence contains no nucleotides".to_owned());
    }

    // Normalize verbose sugar modification tags into compact single-char prefixes:
    // `2'-OMe-` / `2'OMe-` / `OMe-` -> `m`, `2'-F-` / `2'F-` -> `f`, `LNA-` -> `+`.
    let normalized = s
        .replace("2'-OMe-", "m")
        .replace("2'-ome-", "m")
        .replace("2'OMe-", "m")
        .replace("OMe-", "m")
        .replace("2'-F-", "f")
        .replace("2'F-", "f")
        .replace("LNA-", "+")
        .replace("lna-", "+");

    let bytes = normalized.as_bytes();
    let mut units: Vec<NucleotideUnit> = Vec::new();
    let mut pending_linker: Option<OligoLinker> = None;
    let mut i = 0usize;

    while i < bytes.len() {
        let b = bytes[i];
        if b.is_ascii_whitespace() {
            i += 1;
            continue;
        }
        if b == b'*' {
            if units.is_empty() || pending_linker.is_some() {
                return Err(format!(
                    "misplaced phosphorothioate `*` linkage in oligonucleotide `{input}`"
                ));
            }
            pending_linker = Some(OligoLinker::Phosphorothioate);
            i += 1;
            continue;
        }
        if b == b'-' {
            if units.is_empty() || pending_linker.is_some() {
                return Err(format!(
                    "misplaced `-` linkage separator in oligonucleotide `{input}`"
                ));
            }
            pending_linker = Some(OligoLinker::Phosphodiester);
            i += 1;
            continue;
        }

        // Parse optional modification prefix: `d`, `r`, `m`, `f`, `l`, `+`.
        let (explicit_sugar, base_char) = match b {
            b'd' | b'r' | b'm' | b'f' | b'l' | b'+' => {
                if i + 1 >= bytes.len() {
                    return Err(format!(
                        "dangling nucleotide prefix `{}` in oligonucleotide `{input}`",
                        b as char
                    ));
                }
                let sugar = match b {
                    b'd' => SugarModification::Deoxyribose,
                    b'r' => SugarModification::Ribose,
                    b'm' => SugarModification::TwoPrimeOMe,
                    b'f' => SugarModification::TwoPrimeF,
                    b'l' | b'+' => SugarModification::Lna,
                    _ => unreachable!(),
                };
                let next_ch = bytes[i + 1] as char;
                i += 2;
                (Some(sugar), next_ch)
            }
            _ => {
                i += 1;
                (None, b as char)
            }
        };

        let base = parse_nucleobase_char(base_char).ok_or_else(|| {
            format!("invalid nucleobase `{base_char}` in oligonucleotide `{input}`")
        })?;

        let sugar = resolve_oligo_sugar(kind, explicit_sugar, base, input)?;

        if let Some(prev) = units.last_mut() {
            prev.next_linker = Some(pending_linker.unwrap_or(OligoLinker::Phosphodiester));
        }
        pending_linker = None;

        units.push(NucleotideUnit {
            sugar,
            base,
            next_linker: None,
        });
    }

    if pending_linker.is_some() {
        return Err(format!(
            "trailing linkage symbol at end of oligonucleotide `{input}`"
        ));
    }

    Ok(ParsedOligo {
        units,
        five_prime_cap,
        three_prime_cap,
        cyclic,
    })
}

fn parse_helm_oligo(input: &str, kind: BiopolymerKind) -> Result<ParsedOligo, String> {
    let (polymer_id, body, conn_section) = split_helm(input)?;
    let poly_upper = polymer_id.to_ascii_uppercase();
    if !poly_upper.starts_with("RNA") && !poly_upper.starts_with("DNA") {
        return Err(format!(
            "HELM polymer `{polymer_id}` is incompatible with oligonucleotide kind {kind:?}"
        ));
    }

    let raw_tokens: Vec<&str> = body.split('.').map(str::trim).collect();
    if raw_tokens.is_empty() || raw_tokens.iter().any(|t| t.is_empty()) {
        return Err(format!("malformed HELM oligonucleotide body `{body}`"));
    }

    let mut five_prime_cap: Option<OligoLinker> = None;
    let mut three_prime_cap: Option<OligoLinker> = None;
    let mut units: Vec<NucleotideUnit> = Vec::new();
    let mut start = 0usize;

    match strip_helm_brackets(raw_tokens[0]) {
        "P" => {
            five_prime_cap = Some(OligoLinker::Phosphodiester);
            start = 1;
        }
        "sP" | "*" => {
            five_prime_cap = Some(OligoLinker::Phosphorothioate);
            start = 1;
        }
        _ => {}
    }

    let slice = &raw_tokens[start..];
    if slice.is_empty() {
        return Err("HELM oligonucleotide contains no nucleotide units".to_owned());
    }

    for (idx, &tok) in slice.iter().enumerate() {
        let Some(open) = tok.find('(') else {
            return Err(format!(
                "invalid HELM nucleotide token `{tok}` (expected `<sugar>(<base>)<linker>`)"
            ));
        };
        let Some(close) = tok[open..].find(')').map(|p| open + p) else {
            return Err(format!("unclosed base parenthesis in HELM token `{tok}`"));
        };
        let sugar_str = strip_helm_brackets(tok[..open].trim());
        let base_str = strip_helm_brackets(tok[open + 1..close].trim());
        let linker_str = strip_helm_brackets(tok[close + 1..].trim());

        let parsed_sugar = match sugar_str {
            "R" => SugarModification::Ribose,
            "dR" | "d" => SugarModification::Deoxyribose,
            "mR" | "2'-OMe" => SugarModification::TwoPrimeOMe,
            "fR" | "2'-F" => SugarModification::TwoPrimeF,
            "LR" | "lR" | "LNA" => SugarModification::Lna,
            _ => {
                return Err(format!(
                    "unsupported HELM sugar monomer `{sugar_str}` in `{tok}`"
                ));
            }
        };

        if base_str.len() != 1 {
            return Err(format!(
                "invalid HELM nucleobase `{base_str}` in `{tok}`"
            ));
        }
        let base = parse_nucleobase_char(base_str.chars().next().unwrap())
            .ok_or_else(|| format!("invalid HELM nucleobase `{base_str}` in `{tok}`"))?;

        let sugar = resolve_oligo_sugar(kind, Some(parsed_sugar), base, input)?;

        let linker = match linker_str {
            "" => None,
            "P" => Some(OligoLinker::Phosphodiester),
            "sP" | "*" => Some(OligoLinker::Phosphorothioate),
            _ => {
                return Err(format!(
                    "unsupported HELM phosphate linker `{linker_str}` in `{tok}`"
                ));
            }
        };

        if idx + 1 == slice.len() && conn_section.trim().is_empty() {
            three_prime_cap = linker;
        }

        units.push(NucleotideUnit {
            sugar,
            base,
            next_linker: linker,
        });
    }

    let mut cyclic = false;
    if !conn_section.trim().is_empty() {
        for conn in conn_section.split('|') {
            let conn = conn.trim();
            if conn.is_empty() {
                continue;
            }
            let parts: Vec<&str> = conn.split(',').map(str::trim).collect();
            if parts.len() != 3 {
                return Err(format!("malformed HELM connection `{conn}`"));
            }
            let Some((left, right)) = parts[2].split_once('-') else {
                return Err(format!("malformed HELM attachment pair `{}`", parts[2]));
            };
            let (_, att_a) = parse_helm_attachment(left)?;
            let (_, att_b) = parse_helm_attachment(right)?;
            if matches!((att_a.as_str(), att_b.as_str()), ("R1", "R2") | ("R2", "R1")) {
                cyclic = true;
                three_prime_cap = None;
            } else {
                return Err(format!("unsupported HELM oligonucleotide connection `{conn}`"));
            }
        }
    }

    Ok(ParsedOligo {
        units,
        five_prime_cap,
        three_prime_cap,
        cyclic,
    })
}

fn parse_nucleobase_char(ch: char) -> Option<Nucleobase> {
    match ch {
        'A' => Some(Nucleobase::Adenine),
        'C' => Some(Nucleobase::Cytosine),
        'G' => Some(Nucleobase::Guanine),
        'T' => Some(Nucleobase::Thymine),
        'U' => Some(Nucleobase::Uracil),
        _ => None,
    }
}

fn resolve_oligo_sugar(
    kind: BiopolymerKind,
    explicit: Option<SugarModification>,
    base: Nucleobase,
    input: &str,
) -> Result<SugarModification, String> {
    match kind {
        BiopolymerKind::Dna => {
            if base == Nucleobase::Uracil {
                return Err(format!(
                    "uracil `U` is not a canonical DNA nucleobase in `{input}`"
                ));
            }
            match explicit {
                None | Some(SugarModification::Deoxyribose) => Ok(SugarModification::Deoxyribose),
                Some(other) => Err(format!(
                    "sugar modification {other:?} is not valid for canonical DNA (`{input}`); use BiopolymerKind::ModifiedOligo"
                )),
            }
        }
        BiopolymerKind::Rna => {
            if base == Nucleobase::Thymine {
                return Err(format!(
                    "thymine `T` is not a canonical RNA nucleobase in `{input}`"
                ));
            }
            match explicit {
                None | Some(SugarModification::Ribose) => Ok(SugarModification::Ribose),
                Some(other) => Err(format!(
                    "sugar modification {other:?} is not valid for canonical RNA (`{input}`); use BiopolymerKind::ModifiedOligo"
                )),
            }
        }
        BiopolymerKind::ModifiedOligo => Ok(match explicit {
            Some(s) => s,
            None => {
                if base == Nucleobase::Thymine {
                    SugarModification::Deoxyribose
                } else {
                    SugarModification::Ribose
                }
            }
        }),
        BiopolymerKind::Peptide => unreachable!(),
    }
}

// ============================================================================
// Shared HELM 1.0 & schematic fallback helpers
// ============================================================================

fn is_helm_string(s: &str) -> bool {
    let upper = s.to_ascii_uppercase();
    (upper.starts_with("PEPTIDE") || upper.starts_with("RNA") || upper.starts_with("DNA"))
        && s.contains('{')
        && s.contains('}')
}

fn split_helm(input: &str) -> Result<(&str, &str, &str), String> {
    let sections: Vec<&str> = input.split('$').collect();
    let poly_sec = sections[0].trim();
    let conn_sec = sections.get(1).copied().unwrap_or("").trim();

    if poly_sec.contains('|') {
        return Err("multi-chain HELM polymers are not supported in single-chain build_biopolymer".to_owned());
    }
    let Some(open) = poly_sec.find('{') else {
        return Err(format!("missing `{{` in HELM string `{input}`"));
    };
    let Some(close) = poly_sec.rfind('}') else {
        return Err(format!("missing `}}` in HELM string `{input}`"));
    };
    if close <= open + 1 {
        return Err(format!("empty polymer block in HELM string `{input}`"));
    }
    let polymer_id = poly_sec[..open].trim();
    let body = poly_sec[open + 1..close].trim();
    Ok((polymer_id, body, conn_sec))
}

fn strip_helm_brackets(tok: &str) -> &str {
    tok.strip_prefix('[')
        .and_then(|s| s.strip_suffix(']'))
        .unwrap_or(tok)
}

fn parse_helm_attachment(s: &str) -> Result<(usize, String), String> {
    let Some((pos_str, att)) = s.split_once(':') else {
        return Err(format!("malformed HELM attachment `{s}`"));
    };
    let pos = pos_str
        .trim()
        .parse::<usize>()
        .map_err(|_| format!("invalid HELM monomer index `{pos_str}`"))?;
    Ok((pos, att.trim().to_ascii_uppercase()))
}

fn bead_position(index: usize, count: usize, cyclic: bool) -> Point2D {
    if cyclic && count >= 2 {
        let radius = ((count as f64) * BEAD_STEP_PT / TAU).max(BEAD_STEP_PT * 0.75);
        let theta = TAU * (index as f64) / (count as f64);
        Point2D::new(radius * theta.cos(), radius * theta.sin())
    } else {
        let half = 0.5 * ((count.saturating_sub(1)) as f64) * BEAD_STEP_PT;
        Point2D::new((index as f64) * BEAD_STEP_PT - half, 0.0)
    }
}

/// Fallback coarse-grained 2D `SceneGraph` used when a macromolecule exceeds the 400-atom
/// threshold of [`scene_from_smiles`]. Every bead becomes a labeled badge node connected by
/// backbone (and disulfide) bonds, passing [`SceneGraph::validate`].
fn fallback_bead_scene(
    beads: &[MonomerBead],
    cyclic: bool,
    disulfides: &[(usize, usize)],
) -> SceneGraph {
    let mut scene = SceneGraph::new(DEFAULT_STYLE_ID);
    for bead in beads {
        let mut atom = SceneAtom::new(
            AtomId(bead.index as u64),
            "*",
            bead.position.x,
            bead.position.y,
        );
        atom.label_override = Some(bead.symbol.clone());
        atom.badge = Some(AtomBadge {
            radius_pt: 10.0,
            fill_hex: bead.color_hex.clone(),
            stroke_hex: Some("#111827".to_owned()),
            label: Some(bead.short_code.clone()),
            label_color_hex: Some("#ffffff".to_owned()),
        });
        scene.atoms.push(atom);
    }

    let mut next_bond_id = 1u64;
    let mut added_pairs: BTreeSet<(u64, u64)> = BTreeSet::new();
    for i in 0..beads.len().saturating_sub(1) {
        let a = beads[i].index as u64;
        let b = beads[i + 1].index as u64;
        if added_pairs.insert((a.min(b), a.max(b))) {
            scene.bonds.push(SceneBond::new(
                BondId(next_bond_id),
                AtomId(a),
                AtomId(b),
                BondOrder::Single,
            ));
            next_bond_id += 1;
        }
    }
    if cyclic && beads.len() >= 3 {
        let first = beads[0].index as u64;
        let last = beads[beads.len() - 1].index as u64;
        if added_pairs.insert((first.min(last), first.max(last))) {
            scene.bonds.push(SceneBond::new(
                BondId(next_bond_id),
                AtomId(last),
                AtomId(first),
                BondOrder::Single,
            ));
            next_bond_id += 1;
        }
    }
    for &(a, b) in disulfides {
        let u = a as u64;
        let v = b as u64;
        if added_pairs.insert((u.min(v), u.max(v))) {
            let mut bond = SceneBond::new(
                BondId(next_bond_id),
                AtomId(u),
                AtomId(v),
                BondOrder::Single,
            );
            bond.color = Some("#ca8a04".to_owned());
            scene.bonds.push(bond);
            next_bond_id += 1;
        }
    }
    scene
}

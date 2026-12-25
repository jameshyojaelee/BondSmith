//! 100% offline, pure-Rust ¹H and ¹³C NMR chemical shift predictor (`predict_nmr_1d`)
//! and optimal O(N³) Hungarian (Kuhn-Munkres) auto-assignment engine (`auto_assign_multiplets`).
//!
//! Chemical shift prediction uses textbook-grade empirical additive increment tables
//! (Pretsch / Shoolery / Curphy-Morrison / Grant-Paul / Lindeman-Adams / Tobey-Simon /
//! substituted benzene and heteroaromatic tables) paired with Morgan/Weisfeiler-Lehman
//! canonical topological symmetry perception for grouping chemically equivalent protons
//! and carbons.

use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};
use std::ops::Deref;

use serde::de::{self, Deserializer, MapAccess, Visitor};
use serde::ser::{SerializeStruct, Serializer};
use serde::{Deserialize, Serialize};

use crate::multiplet::Multiplet1D;
use crate::reference::{Solvent, parse_solvent};

/// Geometric `(E)` / `(Z)` (or `cis` / `trans`) double-bond configuration for stereo-exact
/// Tobey–Simon / Pascual–Meier–Simon ¹H and steric ¹³C alkene shift prediction.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AlkeneStereo {
    /// IUPAC `(E)` (*entgegen*: higher-CIP groups on opposite sides of `C=C`).
    #[serde(alias = "E")]
    E,
    /// IUPAC `(Z)` (*zusammen*: higher-CIP groups on the same side of `C=C`).
    #[serde(alias = "Z")]
    Z,
    /// Geometric `cis` configuration across `C=C`.
    #[serde(alias = "CIS", alias = "Cis")]
    Cis,
    /// Geometric `trans` configuration across `C=C`.
    #[serde(alias = "TRANS", alias = "Trans")]
    Trans,
}

impl AlkeneStereo {
    /// Returns `true` when the highest-priority vicinal substituents lie *trans* (`E` / `Trans`).
    #[must_use]
    pub const fn is_trans_configuration(self) -> bool {
        matches!(self, Self::E | Self::Trans)
    }

    /// Short human-readable label (`"E"` or `"Z"`).
    #[must_use]
    pub const fn iupac_label(self) -> &'static str {
        match self {
            Self::E | Self::Trans => "E",
            Self::Z | Self::Cis => "Z",
        }
    }
}

/// Bond order used by the standalone NMR shift predictor graph.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PredictBondOrder {
    /// Single covalent bond.
    Single,
    /// Double covalent bond (unspecified `(E)/(Z)` stereochemistry).
    Double,
    /// Stereo-annotated `(E)/(Z)` double covalent bond.
    DoubleStereo(AlkeneStereo),
    /// Triple covalent bond.
    Triple,
    /// Delocalized aromatic bond.
    Aromatic,
}

impl PredictBondOrder {
    /// Returns `true` for [`Self::Double`] and [`Self::DoubleStereo`].
    #[inline]
    #[must_use]
    pub const fn is_double(self) -> bool {
        matches!(self, Self::Double | Self::DoubleStereo(_))
    }

    /// Extract the optional `(E)/(Z)` alkene stereochemistry annotation, if present.
    #[inline]
    #[must_use]
    pub const fn alkene_stereo(self) -> Option<AlkeneStereo> {
        match self {
            Self::DoubleStereo(st) => Some(st),
            Self::Single | Self::Double | Self::Triple | Self::Aromatic => None,
        }
    }

    #[inline]
    fn order_units_x2(self) -> u8 {
        match self {
            Self::Single => 2,
            Self::Double | Self::DoubleStereo(_) => 4,
            Self::Triple => 6,
            Self::Aromatic => 3,
        }
    }

    #[inline]
    fn canonical_tag(self) -> u64 {
        match self {
            Self::Single => 1,
            Self::Double => 2,
            Self::Triple => 3,
            Self::Aromatic => 4,
            Self::DoubleStereo(AlkeneStereo::E | AlkeneStereo::Trans) => 5,
            Self::DoubleStereo(AlkeneStereo::Z | AlkeneStereo::Cis) => 6,
        }
    }
}

/// Atom node in a standalone [`PredictMolecule`] graph.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct PredictAtom {
    /// Caller-assigned stable atom identifier.
    pub id: u64,
    /// Element symbol (e.g. `"C"`, `"H"`, `"N"`, `"O"`, `"Br"`).
    pub element: String,
    /// Formal charge (e.g. `0`, `+1`, `-1`).
    pub formal_charge: i8,
    /// Precomputed implicit hydrogen count (or `0` to let [`infer_implicit_h`] infer it).
    pub implicit_h: u8,
    /// Number of explicit hydrogens attached to this atom (if not already represented as
    /// explicit `"H"` atom nodes in [`PredictMolecule::atoms`]).
    pub explicit_h_count: u8,
    /// Whether the atom is marked aromatic by the caller (Kekulé rings are also detected).
    pub is_aromatic: bool,
}

/// Bond edge in a standalone [`PredictMolecule`] graph.
///
/// Supports optional `"bond_stereo"` (`"e"`/`"z"`/`"cis"`/`"trans"`, `#[serde(default)]`) in JSON
/// while preserving 3-field struct-literal construction (`PredictBond { begin, end, order }`) in Rust.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PredictBond {
    /// First endpoint [`PredictAtom::id`].
    pub begin: u64,
    /// Second endpoint [`PredictAtom::id`].
    pub end: u64,
    /// Bond order (including optional [`PredictBondOrder::DoubleStereo`]).
    pub order: PredictBondOrder,
}

impl PredictBond {
    /// Construct a bond without explicit alkene stereochemistry.
    #[must_use]
    pub const fn new(begin: u64, end: u64, order: PredictBondOrder) -> Self {
        Self { begin, end, order }
    }

    /// Construct a stereo-annotated `(E)`/`(Z)` double bond.
    #[must_use]
    pub const fn double_with_stereo(begin: u64, end: u64, stereo: AlkeneStereo) -> Self {
        Self {
            begin,
            end,
            order: PredictBondOrder::DoubleStereo(stereo),
        }
    }

    /// Attach an [`AlkeneStereo`] configuration to a double bond.
    #[must_use]
    pub const fn with_stereo(mut self, stereo: AlkeneStereo) -> Self {
        if matches!(self.order, PredictBondOrder::Double | PredictBondOrder::DoubleStereo(_)) {
            self.order = PredictBondOrder::DoubleStereo(stereo);
        }
        self
    }

    /// Return the optional [`AlkeneStereo`] configuration on this bond.
    #[must_use]
    pub const fn bond_stereo(&self) -> Option<AlkeneStereo> {
        self.order.alkene_stereo()
    }
}

impl Serialize for PredictBond {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let stereo = self.bond_stereo();
        let field_count = if stereo.is_some() { 4 } else { 3 };
        let mut st = serializer.serialize_struct("PredictBond", field_count)?;
        st.serialize_field("begin", &self.begin)?;
        st.serialize_field("end", &self.end)?;
        let base_order = match self.order {
            PredictBondOrder::DoubleStereo(_) => PredictBondOrder::Double,
            other => other,
        };
        st.serialize_field("order", &base_order)?;
        if let Some(s) = stereo {
            st.serialize_field("bond_stereo", &s)?;
        }
        st.end()
    }
}

impl<'de> Deserialize<'de> for PredictBond {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        #[derive(Deserialize)]
        #[serde(field_identifier, rename_all = "snake_case")]
        enum Field {
            Begin,
            End,
            Order,
            BondStereo,
        }

        struct BondVisitor;

        impl<'de> Visitor<'de> for BondVisitor {
            type Value = PredictBond;

            fn expecting(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
                f.write_str("struct PredictBond")
            }

            fn visit_map<V: MapAccess<'de>>(self, mut map: V) -> Result<Self::Value, V::Error> {
                let mut begin: Option<u64> = None;
                let mut end: Option<u64> = None;
                let mut order: Option<PredictBondOrder> = None;
                let mut bond_stereo: Option<Option<AlkeneStereo>> = None;

                while let Some(key) = map.next_key()? {
                    match key {
                        Field::Begin => {
                            if begin.is_some() {
                                return Err(de::Error::duplicate_field("begin"));
                            }
                            begin = Some(map.next_value()?);
                        }
                        Field::End => {
                            if end.is_some() {
                                return Err(de::Error::duplicate_field("end"));
                            }
                            end = Some(map.next_value()?);
                        }
                        Field::Order => {
                            if order.is_some() {
                                return Err(de::Error::duplicate_field("order"));
                            }
                            order = Some(map.next_value()?);
                        }
                        Field::BondStereo => {
                            if bond_stereo.is_some() {
                                return Err(de::Error::duplicate_field("bond_stereo"));
                            }
                            bond_stereo = Some(map.next_value()?);
                        }
                    }
                }

                let begin = begin.ok_or_else(|| de::Error::missing_field("begin"))?;
                let end = end.ok_or_else(|| de::Error::missing_field("end"))?;
                let mut order = order.ok_or_else(|| de::Error::missing_field("order"))?;
                if let Some(Some(st)) = bond_stereo
                    && order.is_double()
                {
                    order = PredictBondOrder::DoubleStereo(st);
                }
                Ok(PredictBond { begin, end, order })
            }
        }

        const FIELDS: &[&str] = &["begin", "end", "order", "bond_stereo"];
        deserializer.deserialize_struct("PredictBond", FIELDS, BondVisitor)
    }
}

/// Standalone molecular graph input for [`predict_nmr_1d`].
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct PredictMolecule {
    /// Atoms in the molecule (heavy atoms, and optionally explicit hydrogens).
    pub atoms: Vec<PredictAtom>,
    /// Undirected covalent bonds referencing atom IDs in `atoms`.
    pub bonds: Vec<PredictBond>,
}

/// Extended molecular graph input carrying optional NMR `solvent` (`CDCl3`, `DMSO-d6`, `D2O`,
/// `CD3OD`, etc.) for solvent-aware `OH`/`NH` H-bond and H/D-exchange prediction via
/// [`predict_nmr_1d_stereo`].
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct StereoPredictMolecule {
    /// Atoms in the molecule.
    pub atoms: Vec<PredictAtom>,
    /// Undirected covalent bonds (with optional `bond_stereo` on double bonds).
    pub bonds: Vec<PredictBond>,
    /// Optional deuterated NMR solvent name (e.g. `"CDCl3"`, `"DMSO-d6"`, `"D2O"`, `"CD3OD"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solvent: Option<String>,
}

impl From<PredictMolecule> for StereoPredictMolecule {
    fn from(m: PredictMolecule) -> Self {
        Self {
            atoms: m.atoms,
            bonds: m.bonds,
            solvent: None,
        }
    }
}

/// Category of deterministic NMR physics / scope advisory emitted alongside chemical-shift
/// predictions.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PhysicsAdvisoryKind {
    /// Achiral solution NMR cannot distinguish `(R)` vs `(S)` enantiomers.
    EnantiomerIndistinguishability,
    /// Relativistic spin-orbit heavy-atom-on-light-atom (`SO-HALA` / `ZORA`) error (`10–40 ppm`)
    /// on carbons bonded to `Br`, `I`, or transition/heavy metals (`Pd`, `Pt`, `Au`, `Sn`, etc.).
    HeavyAtomSpinOrbit,
    /// Hindered `C(=O)–N` / carbamate (`Boc`/`Cbz`) rotation (`ΔG‡ ≈ 15–21 kcal/mol`) causing
    /// room-temperature line broadening or slow-exchange rotamer doubling.
    SlowExchangeRotamer,
    /// Prototropic tautomerism (keto–enol, annular imidazole/pyrazole NH, pyridone/hydroxypyridine,
    /// imine–enamine) causing solvent/temperature-dependent tautomeric averaging or doubling.
    PrototropicTautomer,
}

/// Deterministic physical-chemistry advisory warning attached to an NMR shift prediction.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PhysicsAdvisory {
    /// Structured advisory category.
    pub kind: PhysicsAdvisoryKind,
    /// Stable machine-readable advisory code.
    pub code: String,
    /// Sorted heavy-atom IDs directly involved in the physical effect.
    pub affected_atom_ids: Vec<u64>,
    /// Estimated unmodeled systematic shift uncertainty range `[min_ppm, max_ppm]`, when applicable.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub estimated_error_ppm: Option<[f64; 2]>,
    /// Plain-English scientific advisory message.
    pub message: String,
}

/// Complete offline 1D ¹H and ¹³C NMR chemical shift prediction report with deterministic
/// [`PhysicsAdvisory`] warnings and optional solvent provenance.
///
/// Dereferences transparently to [`NmrPredictionReport`] so it passes directly to
/// [`auto_assign_multiplets`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct StereoNmrPredictionReport {
    /// Core 1D ¹H and ¹³C prediction report (flattened in JSON so `proton_shifts`,
    /// `carbon_shifts`, and `grouped_proton_signals` appear at the top level).
    #[serde(flatten)]
    pub base: NmrPredictionReport,
    /// Deterministic physical-chemistry advisories (`#[serde(default)]`).
    #[serde(default)]
    pub advisories: Vec<PhysicsAdvisory>,
    /// Active NMR solvent used for exchangeable `OH`/`NH` shift modeling, if specified.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solvent: Option<String>,
}

impl Deref for StereoNmrPredictionReport {
    type Target = NmrPredictionReport;

    fn deref(&self) -> &Self::Target {
        &self.base
    }
}

impl From<StereoNmrPredictionReport> for NmrPredictionReport {
    fn from(r: StereoNmrPredictionReport) -> Self {
        r.base
    }
}

impl NmrPredictionReport {
    /// Evaluate deterministic [`PhysicsAdvisory`] warnings for `mol`.
    #[must_use]
    pub fn physics_advisories(&self, mol: &PredictMolecule) -> Vec<PhysicsAdvisory> {
        analyze_physics_advisories(mol)
    }
}

/// Predicted ¹H or ¹³C NMR chemical shift for a single heavy atom site.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PredictedShift {
    /// Heavy-atom ID (`C` for `C-H`/`13C`, or `O`/`N`/`S` for exchangeable `1H`).
    pub atom_id: u64,
    /// Nucleus label (`"1H"` or `"13C"`).
    pub nucleus: String,
    /// Predicted chemical shift in ppm (TMS = 0.0).
    pub shift_ppm: f64,
    /// Estimated prediction uncertainty (± ppm).
    pub uncertainty_ppm: f64,
    /// Number of attached hydrogens (`1H`: expected integral; `13C`: `0`=C, `1`=CH, `2`=CH2, `3`=CH3).
    pub h_count: u8,
    /// Estimated first-order multiplicity (`"s"`, `"d"`, `"t"`, `"q"`, `"dd"`, `"m"`, `"br s"`,
    /// or `"CH3"`, `"CH2"`, `"CH"`, `"C"` for `13C`).
    pub multiplicity_hint: String,
    /// Human-readable chemical environment description.
    pub environment: String,
    /// Canonical topological equivalence class ID (shared by symmetry-equivalent atoms).
    pub equivalent_group: u32,
}

/// Chemically equivalent proton signal formed by merging [`PredictedShift`]s that share the
/// same [`PredictedShift::equivalent_group`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct GroupedPredictedSignal {
    /// Canonical topological equivalence class ID.
    pub equivalent_group: u32,
    /// Constituent heavy-atom IDs contributing to this proton signal.
    pub atom_ids: Vec<u64>,
    /// Summed proton integral count across all equivalent atoms.
    pub total_h: u8,
    /// Predicted chemical shift in ppm.
    pub shift_ppm: f64,
    /// Estimated prediction uncertainty (± ppm).
    pub uncertainty_ppm: f64,
    /// Estimated first-order multiplicity hint.
    pub multiplicity_hint: String,
    /// Human-readable chemical environment description.
    pub environment: String,
}

/// Complete offline 1D ¹H and ¹³C NMR chemical shift prediction report.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NmrPredictionReport {
    /// Per-atom predicted ¹H chemical shifts, sorted descending by `shift_ppm`.
    pub proton_shifts: Vec<PredictedShift>,
    /// Per-atom predicted ¹³C chemical shifts, sorted descending by `shift_ppm`.
    pub carbon_shifts: Vec<PredictedShift>,
    /// Symmetry-grouped ¹H signals (summing equivalent protons), sorted descending by `shift_ppm`.
    pub grouped_proton_signals: Vec<GroupedPredictedSignal>,
}

/// Optimal 1-to-1 assignment linking an experimental [`Multiplet1D`] to predicted atom(s).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AutoAssignSuggestion {
    /// Zero-based index into the caller's `multiplets` slice.
    pub multiplet_index: usize,
    /// Experimental multiplet center chemical shift (ppm).
    pub multiplet_center_ppm: f64,
    /// Assigned heavy-atom IDs (multiple IDs for symmetry-equivalent groups).
    pub atom_ids: Vec<u64>,
    /// Predicted chemical shift (ppm) of the matched signal.
    pub predicted_ppm: f64,
    /// Signed chemical shift residual (`multiplet_center_ppm - predicted_ppm`, ppm).
    pub delta_ppm: f64,
    /// Calibrated assignment confidence in `0.0..=1.0`.
    pub confidence: f64,
    /// Human-readable explanation of shift, integral/multiplicity, or DEPT-135 match.
    pub rationale: String,
}

/// Normalize an element symbol to standard IUPAC capitalization (e.g. `"cl"` -> `"Cl"`).
fn normalize_element(raw: &str) -> String {
    let trimmed = raw.trim();
    let mut chars = trimmed.chars();
    match chars.next() {
        None => String::new(),
        Some(first) => {
            let mut out = String::with_capacity(trimmed.len());
            for c in first.to_uppercase() {
                out.push(c);
            }
            for c in chars {
                for lc in c.to_lowercase() {
                    out.push(lc);
                }
            }
            out
        }
    }
}

/// Infer the implicit hydrogen count for a single atom in `mol` using standard organic
/// valences and ring/aromatic context.
///
/// Accounts for explicit `"H"` neighbors, [`PredictAtom::explicit_h_count`], formal charge,
/// aromatic bonds, and 5-membered pyrrole/indole-like NH vs 6-membered pyridine-like N.
#[must_use]
pub fn infer_implicit_h(mol: &PredictMolecule, atom_id: u64) -> u8 {
    let Some(atom) = mol.atoms.iter().find(|a| a.id == atom_id) else {
        return 0;
    };
    let elem = normalize_element(&atom.element);
    if elem == "H" || elem == "D" || elem == "T" {
        return 0;
    }

    let id_to_elem: HashMap<u64, String> =
        mol.atoms.iter().map(|a| (a.id, normalize_element(&a.element))).collect();

    let mut bond_units_x2: u32 = 0;
    let mut explicit_h_bonds: u8 = 0;
    let mut heavy_degree: u8 = 0;
    let mut aromatic_bond_count: u8 = 0;
    let mut double_bond_count: u8 = 0;

    for b in &mol.bonds {
        if b.begin == b.end {
            continue;
        }
        let other = if b.begin == atom_id {
            b.end
        } else if b.end == atom_id {
            b.begin
        } else {
            continue;
        };
        let Some(other_elem) = id_to_elem.get(&other) else {
            continue;
        };
        bond_units_x2 += u32::from(b.order.order_units_x2());
        if b.order == PredictBondOrder::Aromatic {
            aromatic_bond_count = aromatic_bond_count.saturating_add(1);
        }
        if b.order.is_double() {
            double_bond_count = double_bond_count.saturating_add(1);
        }
        if other_elem == "H" || other_elem == "D" || other_elem == "T" {
            explicit_h_bonds = explicit_h_bonds.saturating_add(1);
        } else {
            heavy_degree = heavy_degree.saturating_add(1);
        }
    }

    // Add explicit_h_count only for hydrogens not already represented as explicit H atom nodes.
    let extra_explicit_h = atom.explicit_h_count.saturating_sub(explicit_h_bonds);
    bond_units_x2 += u32::from(extra_explicit_h) * 2;

    // Effective integer valence occupancy (for aromatic atoms with 2 aromatic bonds = 6/2 = 3;
    // with 2 aromatic + 1 single = 8/2 = 4; with 3 aromatic bonds = 9/2 -> 4).
    let used_valence: i16 = if aromatic_bond_count == 3 && bond_units_x2 == 9 {
        4
    } else {
        (bond_units_x2 / 2) as i16
    };

    let q = i16::from(atom.formal_charge);
    let target_valence: i16 = match elem.as_str() {
        "C" => 4 - q.abs(),
        "Si" => 4 - q.abs(),
        "B" => 3 - q,
        "N" => {
            // Pyridine-like aromatic N (in 6-ring) has 0 H when neutral, 1 H when +1.
            // Pyrrole-like aromatic N (in 5-ring) with 2 single/aromatic bonds and no double bond
            // needs 1 H when neutral.
            if (atom.is_aromatic || aromatic_bond_count >= 2)
                && heavy_degree == 2
                && double_bond_count == 0
                && q == 0
            {
                if is_atom_in_5_ring_raw(mol, atom_id) && !is_atom_in_6_ring_raw(mol, atom_id) {
                    // Pyrrole / indole / imidazole NH (if no ring double bond on N).
                    return 1u8.saturating_sub(explicit_h_bonds.max(atom.explicit_h_count));
                }
                return 0;
            }
            if q == 0 && used_valence > 3 {
                // Hypervalent nitro drawn as -N(=O)(=O) -> 5.
                5
            } else {
                3 + q
            }
        }
        "P" => {
            if used_valence <= 3 {
                3 + q
            } else {
                5 + q
            }
        }
        "O" => {
            if (atom.is_aromatic || aromatic_bond_count >= 2) && heavy_degree >= 2 && q == 0 {
                return 0;
            }
            2 + q
        }
        "S" => {
            if (atom.is_aromatic || aromatic_bond_count >= 2) && heavy_degree >= 2 && q == 0 {
                return 0;
            }
            if used_valence <= 2 {
                2 + q
            } else if used_valence <= 4 {
                4 + q
            } else {
                6 + q
            }
        }
        "F" | "Cl" | "Br" | "I" => 1 + q,
        _ => return 0,
    };

    (target_valence - used_valence).clamp(0, 8) as u8
}

/// Populate `implicit_h` on every heavy atom in `mol` using [`infer_implicit_h`].
pub fn populate_implicit_h(mol: &mut PredictMolecule) {
    let inferred: Vec<(u64, u8)> =
        mol.atoms.iter().map(|a| (a.id, infer_implicit_h(mol, a.id))).collect();
    for (atom, (_, h)) in mol.atoms.iter_mut().zip(inferred) {
        atom.implicit_h = h;
    }
}

fn is_atom_in_k_ring_raw(mol: &PredictMolecule, target_id: u64, ring_len: usize) -> bool {
    let mut adj: HashMap<u64, Vec<u64>> = HashMap::new();
    for b in &mol.bonds {
        if b.begin != b.end {
            adj.entry(b.begin).or_default().push(b.end);
            adj.entry(b.end).or_default().push(b.begin);
        }
    }
    let Some(nbrs) = adj.get(&target_id) else {
        return false;
    };
    if nbrs.len() < 2 {
        return false;
    }
    // DFS of exact length `ring_len` returning to `target_id`.
    let mut visited = HashSet::new();
    visited.insert(target_id);
    fn dfs(
        curr: u64,
        start: u64,
        depth: usize,
        target_len: usize,
        adj: &HashMap<u64, Vec<u64>>,
        visited: &mut HashSet<u64>,
    ) -> bool {
        let Some(ns) = adj.get(&curr) else {
            return false;
        };
        if depth == target_len - 1 {
            return ns.contains(&start);
        }
        for &nxt in ns {
            if !visited.contains(&nxt) {
                visited.insert(nxt);
                if dfs(nxt, start, depth + 1, target_len, adj, visited) {
                    return true;
                }
                visited.remove(&nxt);
            }
        }
        false
    }
    for &first in nbrs {
        visited.insert(first);
        if dfs(first, target_id, 1, ring_len, &adj, &mut visited) {
            return true;
        }
        visited.remove(&first);
    }
    false
}

fn is_atom_in_5_ring_raw(mol: &PredictMolecule, target_id: u64) -> bool {
    is_atom_in_k_ring_raw(mol, target_id, 5)
}

fn is_atom_in_6_ring_raw(mol: &PredictMolecule, target_id: u64) -> bool {
    is_atom_in_k_ring_raw(mol, target_id, 6)
}

// ============================================================================
// Internal Molecular Perception Graph
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Hybridization {
    Aromatic,
    Sp3,
    Sp2,
    Sp,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SubstituentKind {
    AlkylMe,
    AlkylEt,
    AlkylSec,
    AlkylTert,
    AlkylWithEwg,
    Trifluoromethyl,
    Vinyl,
    Alkynyl,
    Aryl,
    Aldehyde,
    Ketone,
    CarboxylicAcid,
    Carboxylate,
    EsterCarbonyl,
    ArylEsterCarbonyl,
    AmideCarbonyl,
    AcylHalide,
    Nitrile,
    Hydroxyl,
    Alkoxy,
    Aryloxy,
    Acyloxy,
    Amino,
    AlkylAmino,
    Amido,
    Nitro,
    Fluoro,
    Chloro,
    Bromo,
    Iodo,
    Thiol,
    Thioether,
    Sulfonyl,
    Sulfinyl,
    BoronicAcid,
    Silyl,
    Phosphoryl,
    Other,
}

impl SubstituentKind {
    fn is_plain_alkyl(self) -> bool {
        matches!(self, Self::AlkylMe | Self::AlkylEt | Self::AlkylSec | Self::AlkylTert)
    }

    fn short_label(self) -> &'static str {
        match self {
            Self::AlkylMe => "Me",
            Self::AlkylEt | Self::AlkylSec | Self::AlkylTert | Self::AlkylWithEwg => "alkyl",
            Self::Trifluoromethyl => "CF3",
            Self::Vinyl => "alkene",
            Self::Alkynyl => "alkyne",
            Self::Aryl => "Ar",
            Self::Aldehyde => "CHO",
            Self::Ketone => "C=O",
            Self::CarboxylicAcid => "CO2H",
            Self::Carboxylate => "CO2-",
            Self::EsterCarbonyl | Self::ArylEsterCarbonyl => "CO2R",
            Self::AmideCarbonyl => "CONR2",
            Self::AcylHalide => "COX",
            Self::Nitrile => "CN",
            Self::Hydroxyl => "OH",
            Self::Alkoxy => "OR",
            Self::Aryloxy => "OAr",
            Self::Acyloxy => "OAc",
            Self::Amino => "NH2",
            Self::AlkylAmino => "NR2",
            Self::Amido => "NHAc",
            Self::Nitro => "NO2",
            Self::Fluoro => "F",
            Self::Chloro => "Cl",
            Self::Bromo => "Br",
            Self::Iodo => "I",
            Self::Thiol => "SH",
            Self::Thioether => "SR",
            Self::Sulfonyl => "SO2R",
            Self::Sulfinyl => "SOR",
            Self::BoronicAcid => "B(OH)2",
            Self::Silyl => "SiR3",
            Self::Phosphoryl => "PR2",
            Self::Other => "R",
        }
    }
}

#[derive(Clone, Debug)]
struct HeavyAtom {
    id: u64,
    element: String,
    formal_charge: i8,
    h_count: u8,
    is_aromatic: bool,
    hybridization: Hybridization,
    smallest_ring: Option<usize>,
    equiv_group: u32,
}

#[derive(Clone, Copy, Debug)]
struct Edge {
    to: usize,
    order: PredictBondOrder,
}

#[derive(Clone, Debug)]
struct MolGraph {
    atoms: Vec<HeavyAtom>,
    adj: Vec<Vec<Edge>>,
    arom_rings_6: Vec<[usize; 6]>,
    arom_rings_5: Vec<[usize; 5]>,
    rings_4: Vec<[usize; 4]>,
    rings_3: Vec<[usize; 3]>,
}

impl MolGraph {
    fn from_predict(mol: &PredictMolecule) -> Self {
        let mut raw_elem: HashMap<u64, String> = HashMap::with_capacity(mol.atoms.len());
        let mut has_any_h_spec = false;

        for a in &mol.atoms {
            let elem = normalize_element(&a.element);
            if !matches!(elem.as_str(), "H" | "D" | "T")
                && (a.implicit_h > 0 || a.explicit_h_count > 0)
            {
                has_any_h_spec = true;
            }
            raw_elem.insert(a.id, elem);
        }

        // Count explicit protium ("H") nodes bonded to each heavy atom separately from
        // deuterium ("D") / tritium ("T"), which occupy valence in `infer_implicit_h`
        // without contributing to ¹H or DEPT-135 `h_count`.
        let mut explicit_protium_per_heavy: HashMap<u64, u8> = HashMap::new();
        for b in &mol.bonds {
            if b.begin == b.end {
                continue;
            }
            let (Some(ea), Some(eb)) = (raw_elem.get(&b.begin), raw_elem.get(&b.end)) else {
                continue;
            };
            let a_is_h_iso = matches!(ea.as_str(), "H" | "D" | "T");
            let b_is_h_iso = matches!(eb.as_str(), "H" | "D" | "T");
            if ea == "H" && !b_is_h_iso {
                let entry = explicit_protium_per_heavy.entry(b.end).or_insert(0);
                *entry = entry.saturating_add(1);
            } else if eb == "H" && !a_is_h_iso {
                let entry = explicit_protium_per_heavy.entry(b.begin).or_insert(0);
                *entry = entry.saturating_add(1);
            }
        }

        // Infer implicit H per-atom whenever no heavy atom carries pre-populated H counts,
        // even if one or more stereocenters carry explicit wedged H/D/T atom nodes.
        let auto_infer = !has_any_h_spec;

        let mut atoms: Vec<HeavyAtom> = Vec::new();
        let mut id_to_idx: HashMap<u64, usize> = HashMap::new();
        for a in &mol.atoms {
            let elem = normalize_element(&a.element);
            if matches!(elem.as_str(), "H" | "D" | "T") {
                continue;
            }
            if id_to_idx.contains_key(&a.id) {
                continue;
            }
            let attached_protium = explicit_protium_per_heavy.get(&a.id).copied().unwrap_or(0);
            let explicit_h = a.explicit_h_count.max(attached_protium);
            let implicit_h = if auto_infer {
                infer_implicit_h(mol, a.id)
            } else {
                a.implicit_h
            };
            let h_count = implicit_h.saturating_add(explicit_h);
            let idx = atoms.len();
            id_to_idx.insert(a.id, idx);
            atoms.push(HeavyAtom {
                id: a.id,
                element: elem,
                formal_charge: a.formal_charge,
                h_count,
                is_aromatic: a.is_aromatic,
                hybridization: Hybridization::Sp3,
                smallest_ring: None,
                equiv_group: 0,
            });
        }

        let n = atoms.len();
        let mut adj: Vec<Vec<Edge>> = vec![Vec::new(); n];
        let mut seen_pairs: HashSet<(usize, usize)> = HashSet::new();
        for b in &mol.bonds {
            if b.begin == b.end {
                continue;
            }
            let (Some(&u), Some(&v)) = (id_to_idx.get(&b.begin), id_to_idx.get(&b.end)) else {
                continue;
            };
            let pair = if u < v { (u, v) } else { (v, u) };
            if !seen_pairs.insert(pair) {
                continue;
            }
            adj[u].push(Edge { to: v, order: b.order });
            adj[v].push(Edge { to: u, order: b.order });
        }

        let mut g = Self {
            atoms,
            adj,
            arom_rings_6: Vec::new(),
            arom_rings_5: Vec::new(),
            rings_4: Vec::new(),
            rings_3: Vec::new(),
        };
        g.perceive_rings_and_aromaticity();
        g.perceive_hybridization();
        g.compute_equivalence_classes();
        g
    }

    fn bond_order(&self, u: usize, v: usize) -> Option<PredictBondOrder> {
        self.adj[u].iter().find(|e| e.to == v).map(|e| e.order)
    }

    fn has_exocyclic_double_to_hetero(&self, u: usize, ring_set: &[usize]) -> bool {
        self.adj[u].iter().any(|e| {
            e.order.is_double()
                && !ring_set.contains(&e.to)
                && matches!(self.atoms[e.to].element.as_str(), "O" | "S" | "N")
        })
    }

    fn has_ring_double_or_arom(&self, u: usize, ring_set: &[usize]) -> bool {
        self.adj[u].iter().any(|e| {
            ring_set.contains(&e.to)
                && (e.order.is_double() || e.order == PredictBondOrder::Aromatic)
        })
    }

    fn perceive_rings_and_aromaticity(&mut self) {
        let n = self.atoms.len();
        if n < 3 {
            return;
        }

        // Smallest ring size for each atom (3..=7) via BFS after removing each incident edge.
        for u in 0..n {
            let mut best: Option<usize> = None;
            for &edge in &self.adj[u] {
                let target = edge.to;
                if let Some(dist) = self.shortest_path_excluding_edge(u, target, 6) {
                    let ring_len = dist + 1;
                    best = Some(best.map_or(ring_len, |b| b.min(ring_len)));
                }
            }
            self.atoms[u].smallest_ring = best;
        }

        // Enumerate simple 6-, 5-, 4-, and 3-membered cycles cleanly.
        let rings_6 = self.find_simple_cycles(6);
        let rings_5 = self.find_simple_cycles(5);
        self.rings_4 = self
            .find_simple_cycles(4)
            .into_iter()
            .filter_map(|r| {
                if r.len() == 4 {
                    Some([r[0], r[1], r[2], r[3]])
                } else {
                    None
                }
            })
            .collect();
        self.rings_3 = self
            .find_simple_cycles(3)
            .into_iter()
            .filter_map(|r| {
                if r.len() == 3 {
                    Some([r[0], r[1], r[2]])
                } else {
                    None
                }
            })
            .collect();

        // Identify aromatic 6-membered rings (benzene, pyridine, pyrimidine, fused systems).
        let mut arom_6: Vec<[usize; 6]> = Vec::new();
        for ring in &rings_6 {
            let all_flagged = ring.iter().all(|&u| self.atoms[u].is_aromatic);
            let all_arom_bonds = (0..6).all(|i| {
                self.bond_order(ring[i], ring[(i + 1) % 6]) == Some(PredictBondOrder::Aromatic)
            });

            let kekule_aromatic = !all_flagged
                && !all_arom_bonds
                && ring.iter().all(|&u| {
                    matches!(self.atoms[u].element.as_str(), "C" | "N")
                        && !self.has_exocyclic_double_to_hetero(u, ring)
                        && self.adj[u].iter().any(|e| {
                            e.order.is_double() || e.order == PredictBondOrder::Aromatic
                        })
                })
                && {
                    let ring_dbl_count = (0..6)
                        .filter(|&i| {
                            self.bond_order(ring[i], ring[(i + 1) % 6])
                                .is_some_and(PredictBondOrder::is_double)
                        })
                        .count();
                    ring_dbl_count >= 2
                };

            if all_flagged || all_arom_bonds || kekule_aromatic {
                let mut arr = [0usize; 6];
                arr.copy_from_slice(ring);
                arom_6.push(arr);
            }
        }

        let arom_6_atoms: HashSet<usize> =
            arom_6.iter().flat_map(|r| r.iter().copied()).collect();

        // Identify heteroaromatic 5-membered rings (pyrrole, furan, thiophene, imidazole, indole).
        let mut arom_5: Vec<[usize; 5]> = Vec::new();
        for ring in &rings_5 {
            let all_flagged = ring.iter().all(|&u| self.atoms[u].is_aromatic);
            let all_arom_bonds = (0..5).all(|i| {
                self.bond_order(ring[i], ring[(i + 1) % 5]) == Some(PredictBondOrder::Aromatic)
            });

            let has_hetero_donor = ring.iter().any(|&u| {
                let el = self.atoms[u].element.as_str();
                matches!(el, "O" | "S")
                    || (el == "N" && !self.has_ring_double_or_arom(u, ring))
            });
            let ring_dbl_count = (0..5)
                .filter(|&i| {
                    self.bond_order(ring[i], ring[(i + 1) % 5])
                        .is_some_and(PredictBondOrder::is_double)
                })
                .count();
            let fused_to_arom_6 = ring.iter().filter(|u| arom_6_atoms.contains(u)).count() >= 2;
            let no_exocyclic_carbonyl =
                ring.iter().all(|&u| !self.has_exocyclic_double_to_hetero(u, ring));
            let valid_elements =
                ring.iter().all(|&u| matches!(self.atoms[u].element.as_str(), "C" | "N" | "O" | "S"));

            let kekule_hetero = valid_elements
                && no_exocyclic_carbonyl
                && has_hetero_donor
                && (ring_dbl_count == 2 || (ring_dbl_count >= 1 && fused_to_arom_6));

            if all_flagged || all_arom_bonds || kekule_hetero {
                let mut arr = [0usize; 5];
                arr.copy_from_slice(ring);
                arom_5.push(arr);
            }
        }

        for r in &arom_6 {
            for &u in r {
                self.atoms[u].is_aromatic = true;
            }
        }
        for r in &arom_5 {
            for &u in r {
                self.atoms[u].is_aromatic = true;
            }
        }

        // Normalize every edge belonging to a detected aromatic 6-ring or 5-ring to
        // `PredictBondOrder::Aromatic` before `compute_equivalence_classes()` runs so
        // Kekulé representations preserve exact topological symmetry.
        let mut arom_edges: HashSet<(usize, usize)> = HashSet::new();
        for r in &arom_6 {
            for i in 0..6 {
                let u = r[i];
                let v = r[(i + 1) % 6];
                arom_edges.insert(if u < v { (u, v) } else { (v, u) });
            }
        }
        for r in &arom_5 {
            for i in 0..5 {
                let u = r[i];
                let v = r[(i + 1) % 5];
                arom_edges.insert(if u < v { (u, v) } else { (v, u) });
            }
        }
        for (u, edges) in self.adj.iter_mut().enumerate() {
            for e in edges.iter_mut() {
                let pair = if u < e.to { (u, e.to) } else { (e.to, u) };
                if arom_edges.contains(&pair) {
                    e.order = PredictBondOrder::Aromatic;
                }
            }
        }

        self.arom_rings_6 = arom_6;
        self.arom_rings_5 = arom_5;
    }

    fn shortest_path_excluding_edge(
        &self,
        start: usize,
        goal: usize,
        max_depth: usize,
    ) -> Option<usize> {
        let mut dist = vec![usize::MAX; self.atoms.len()];
        let mut q = VecDeque::new();
        dist[start] = 0;
        q.push_back(start);
        while let Some(u) = q.pop_front() {
            let d = dist[u];
            if d >= max_depth {
                continue;
            }
            for &e in &self.adj[u] {
                if (u == start && e.to == goal) || (u == goal && e.to == start) {
                    continue;
                }
                if dist[e.to] == usize::MAX {
                    dist[e.to] = d + 1;
                    if e.to == goal {
                        return Some(d + 1);
                    }
                    q.push_back(e.to);
                }
            }
        }
        None
    }

    fn find_simple_cycles(&self, target_len: usize) -> Vec<Vec<usize>> {
        let n = self.atoms.len();
        struct CycleSearch<'a> {
            g: &'a MolGraph,
            target_len: usize,
            path: Vec<usize>,
            in_path: Vec<bool>,
            seen: HashSet<Vec<usize>>,
            out: Vec<Vec<usize>>,
        }

        fn dfs(ctx: &mut CycleSearch<'_>, start: usize, curr: usize) {
            if ctx.path.len() == ctx.target_len {
                if ctx.g.adj[curr].iter().any(|e| e.to == start) {
                    let mut key = ctx.path.clone();
                    key.sort_unstable();
                    if ctx.seen.insert(key) {
                        ctx.out.push(ctx.path.clone());
                    }
                }
                return;
            }
            let nbrs: Vec<usize> = ctx.g.adj[curr].iter().map(|e| e.to).collect();
            for nxt in nbrs {
                if nxt < start || ctx.in_path[nxt] {
                    continue;
                }
                ctx.in_path[nxt] = true;
                ctx.path.push(nxt);
                dfs(ctx, start, nxt);
                ctx.path.pop();
                ctx.in_path[nxt] = false;
            }
        }

        let mut ctx = CycleSearch {
            g: self,
            target_len,
            path: Vec::with_capacity(target_len),
            in_path: vec![false; n],
            seen: HashSet::new(),
            out: Vec::new(),
        };

        for start in 0..n {
            if self.adj[start].len() < 2 {
                continue;
            }
            ctx.in_path[start] = true;
            ctx.path.push(start);
            dfs(&mut ctx, start, start);
            ctx.path.pop();
            ctx.in_path[start] = false;
        }
        ctx.out
    }

    fn perceive_hybridization(&mut self) {
        for i in 0..self.atoms.len() {
            if self.atoms[i].is_aromatic {
                self.atoms[i].hybridization = Hybridization::Aromatic;
                continue;
            }
            let mut n_double = 0usize;
            let mut n_triple = 0usize;
            for &e in &self.adj[i] {
                match e.order {
                    PredictBondOrder::Double | PredictBondOrder::DoubleStereo(_) => n_double += 1,
                    PredictBondOrder::Triple => n_triple += 1,
                    PredictBondOrder::Single | PredictBondOrder::Aromatic => {}
                }
            }
            self.atoms[i].hybridization = if n_triple > 0 || n_double >= 2 {
                Hybridization::Sp
            } else if n_double == 1 {
                Hybridization::Sp2
            } else {
                Hybridization::Sp3
            };
        }
    }

    /// Weisfeiler-Lehman / Morgan canonical neighborhood hashing (6 rounds) to detect
    /// topologically symmetry-equivalent atoms (e.g. 2,6-aryl H's, t-Bu 9H, acetone 6H).
    fn compute_equivalence_classes(&mut self) {
        let n = self.atoms.len();
        if n == 0 {
            return;
        }
        let mut colors: Vec<u64> = self
            .atoms
            .iter()
            .enumerate()
            .map(|(i, a)| {
                let mut h = 0xcbf2_9ce4_8422_2325_u64;
                for &b in a.element.as_bytes() {
                    h = fnv_mix(h, u64::from(b));
                }
                h = fnv_mix(h, (a.formal_charge as i64 as u64).wrapping_add(16));
                h = fnv_mix(h, u64::from(a.h_count));
                h = fnv_mix(h, u64::from(a.is_aromatic));
                h = fnv_mix(h, self.adj[i].len() as u64);
                h = fnv_mix(h, a.smallest_ring.unwrap_or(0) as u64);
                splitmix64(h)
            })
            .collect();

        let mut next_colors = vec![0u64; n];
        for _round in 0..6 {
            for i in 0..n {
                let mut nbr_sig: Vec<(u64, u64)> = self.adj[i]
                    .iter()
                    .map(|e| (e.order.canonical_tag(), colors[e.to]))
                    .collect();
                nbr_sig.sort_unstable();
                let mut h = fnv_mix(0x9e37_79b9_7f4a_7c15_u64, colors[i]);
                for (tag, col) in nbr_sig {
                    h = fnv_mix(h, tag);
                    h = fnv_mix(h, col);
                }
                next_colors[i] = splitmix64(h);
            }
            colors.copy_from_slice(&next_colors);
        }

        // Assign deterministic sequential group IDs (1..=G) ordered by first atom_id appearance.
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by_key(|&i| self.atoms[i].id);
        let mut color_to_group: HashMap<u64, u32> = HashMap::new();
        let mut next_id = 1u32;
        for idx in order {
            let gid = *color_to_group.entry(colors[idx]).or_insert_with(|| {
                let cur = next_id;
                next_id = next_id.saturating_add(1);
                cur
            });
            self.atoms[idx].equiv_group = gid;
        }
    }

    /// Classify the functional substituent attached at `sub` when viewed from `root`.
    fn classify_substituent(&self, root: usize, sub: usize) -> SubstituentKind {
        self.classify_substituent_inner(root, sub, 0)
    }

    fn classify_substituent_inner(
        &self,
        root: usize,
        sub: usize,
        depth: usize,
    ) -> SubstituentKind {
        let a = &self.atoms[sub];
        let others: Vec<Edge> = self.adj[sub].iter().copied().filter(|e| e.to != root).collect();

        match a.element.as_str() {
            "F" => SubstituentKind::Fluoro,
            "Cl" => SubstituentKind::Chloro,
            "Br" => SubstituentKind::Bromo,
            "I" => SubstituentKind::Iodo,
            "B" => SubstituentKind::BoronicAcid,
            "Si" => SubstituentKind::Silyl,
            "P" => SubstituentKind::Phosphoryl,
            "O" => {
                if others.is_empty() {
                    return SubstituentKind::Hydroxyl;
                }
                let next = others[0].to;
                if self.atoms[next].is_aromatic {
                    return SubstituentKind::Aryloxy;
                }
                if self.atoms[next].element == "C" && self.is_carbonyl_carbon(next) {
                    return SubstituentKind::Acyloxy;
                }
                SubstituentKind::Alkoxy
            }
            "N" => {
                let o_neighbors = others
                    .iter()
                    .filter(|e| self.atoms[e.to].element == "O")
                    .count();
                if o_neighbors >= 2 {
                    return SubstituentKind::Nitro;
                }
                if others
                    .iter()
                    .any(|e| self.atoms[e.to].element == "C" && self.is_carbonyl_carbon(e.to))
                {
                    return SubstituentKind::Amido;
                }
                if others.is_empty() {
                    return SubstituentKind::Amino;
                }
                SubstituentKind::AlkylAmino
            }
            "S" => {
                let o_dbl = others
                    .iter()
                    .filter(|e| {
                        self.atoms[e.to].element == "O"
                            && (e.order.is_double() || self.atoms[e.to].formal_charge < 0)
                    })
                    .count();
                if o_dbl >= 2 {
                    SubstituentKind::Sulfonyl
                } else if o_dbl == 1 {
                    SubstituentKind::Sulfinyl
                } else if others.is_empty() {
                    SubstituentKind::Thiol
                } else {
                    SubstituentKind::Thioether
                }
            }
            "C" => {
                if a.is_aromatic {
                    return SubstituentKind::Aryl;
                }
                // Check triple bond -> nitrile or alkyne.
                if let Some(te) = others.iter().find(|e| e.order == PredictBondOrder::Triple) {
                    return if self.atoms[te.to].element == "N" {
                        SubstituentKind::Nitrile
                    } else {
                        SubstituentKind::Alkynyl
                    };
                }
                // Check carbonyl C=O.
                if let Some(oe) = others
                    .iter()
                    .find(|e| e.order.is_double() && self.atoms[e.to].element == "O")
                {
                    let non_o: Vec<Edge> =
                        others.iter().copied().filter(|e| e.to != oe.to).collect();
                    if non_o.is_empty() {
                        return SubstituentKind::Aldehyde;
                    }
                    for e in &non_o {
                        let na = &self.atoms[e.to];
                        match na.element.as_str() {
                            "O" => {
                                let o_other =
                                    self.adj[e.to].iter().find(|oe2| oe2.to != sub).map(|x| x.to);
                                return match o_other {
                                    None => {
                                        if na.formal_charge < 0 && na.h_count == 0 {
                                            SubstituentKind::Carboxylate
                                        } else {
                                            SubstituentKind::CarboxylicAcid
                                        }
                                    }
                                    Some(ester_r) => {
                                        if self.atoms[ester_r].is_aromatic {
                                            SubstituentKind::ArylEsterCarbonyl
                                        } else {
                                            SubstituentKind::EsterCarbonyl
                                        }
                                    }
                                };
                            }
                            "N" => return SubstituentKind::AmideCarbonyl,
                            "Cl" | "Br" | "F" => return SubstituentKind::AcylHalide,
                            _ => {}
                        }
                    }
                    return SubstituentKind::Ketone;
                }
                // Check alkene C=C.
                if others
                    .iter()
                    .any(|e| e.order.is_double() && self.atoms[e.to].element == "C")
                {
                    return SubstituentKind::Vinyl;
                }
                // Check CF3.
                let f_count = others
                    .iter()
                    .filter(|e| self.atoms[e.to].element == "F")
                    .count();
                if f_count == 3 {
                    return SubstituentKind::Trifluoromethyl;
                }
                // Check alkyl with EWG (e.g., -CH2-CHO, -CH(Me)-CO2H, -CH2-OH, -CH2-Cl).
                // Only perform β-EWG lookahead at depth == 0 so saturated carbocycles
                // (cyclohexane, cyclopentane, adamantane, norbornane) never recurse infinitely.
                if depth == 0 {
                    let has_ewg = others.iter().any(|e| {
                        let sub2 = self.classify_substituent_inner(sub, e.to, 1);
                        !sub2.is_plain_alkyl() && sub2 != SubstituentKind::Other
                    });
                    if has_ewg {
                        return SubstituentKind::AlkylWithEwg;
                    }
                }
                match others.len() {
                    0 => SubstituentKind::AlkylMe,
                    1 => SubstituentKind::AlkylEt,
                    2 => SubstituentKind::AlkylSec,
                    _ => SubstituentKind::AlkylTert,
                }
            }
            _ => SubstituentKind::Other,
        }
    }

    fn is_carbonyl_carbon(&self, idx: usize) -> bool {
        self.atoms[idx].element == "C"
            && self.adj[idx]
                .iter()
                .any(|e| e.order.is_double() && self.atoms[e.to].element == "O")
    }

    fn ring_4_for(&self, idx: usize) -> Option<&[usize; 4]> {
        self.rings_4.iter().find(|r| r.contains(&idx))
    }

    /// If `idx` is an aromatic 6-ring atom, return the first 6-ring containing `idx` and its
    /// position `0..6` inside that ring.
    fn aromatic_6_ring_for(&self, idx: usize) -> Option<(&[usize; 6], usize)> {
        for r in &self.arom_rings_6 {
            if let Some(pos) = r.iter().position(|&u| u == idx) {
                return Some((r, pos));
            }
        }
        None
    }

    /// If `idx` is an aromatic 5-ring atom, return the first 5-ring containing `idx` and its
    /// position `0..5` inside that ring.
    fn aromatic_5_ring_for(&self, idx: usize) -> Option<(&[usize; 5], usize)> {
        for r in &self.arom_rings_5 {
            if let Some(pos) = r.iter().position(|&u| u == idx) {
                return Some((r, pos));
            }
        }
        None
    }

    /// Check if `ring6` is fused to an aromatic 5-membered ring (indole / benzofuran / benzothiophene).
    fn fused_5_ring_for_6(&self, ring6: &[usize; 6]) -> Option<&[usize; 5]> {
        self.arom_rings_5
            .iter()
            .find(|r5| r5.iter().filter(|u| ring6.contains(u)).count() == 2)
    }
}

#[inline]
fn fnv_mix(hash: u64, val: u64) -> u64 {
    (hash ^ val).wrapping_mul(0x0000_0100_0000_01b3)
}

#[inline]
fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

// ============================================================================
// ¹H NMR Empirical Increment Tables (Pretsch / Curphy-Morrison / Tobey-Simon)
// ============================================================================

/// ¹H α-substituent increment for aliphatic `C(sp3)-H` (Curphy-Morrison / Pretsch).
fn h1_aliphatic_alpha(sub: SubstituentKind) -> f64 {
    match sub {
        SubstituentKind::AlkylMe
        | SubstituentKind::AlkylEt
        | SubstituentKind::AlkylSec
        | SubstituentKind::AlkylTert
        | SubstituentKind::AlkylWithEwg
        | SubstituentKind::Other => 0.0,
        SubstituentKind::Vinyl => 0.80,
        SubstituentKind::Alkynyl => 0.90,
        SubstituentKind::Aryl => 1.35,
        SubstituentKind::Aldehyde => 1.15,
        SubstituentKind::Ketone => 1.20,
        SubstituentKind::CarboxylicAcid => 1.15,
        SubstituentKind::Carboxylate => 1.05,
        SubstituentKind::EsterCarbonyl => 1.15,
        SubstituentKind::ArylEsterCarbonyl => 1.40,
        SubstituentKind::AmideCarbonyl => 1.10,
        SubstituentKind::AcylHalide => 1.70,
        SubstituentKind::Nitrile => 1.20,
        SubstituentKind::Trifluoromethyl => 1.10,
        SubstituentKind::Hydroxyl | SubstituentKind::Alkoxy => 2.35,
        SubstituentKind::Aryloxy => 2.90,
        SubstituentKind::Acyloxy => 3.00,
        SubstituentKind::Amino | SubstituentKind::AlkylAmino => 1.55,
        SubstituentKind::Amido => 2.10,
        SubstituentKind::Fluoro => 3.30,
        SubstituentKind::Chloro => 2.30,
        SubstituentKind::Bromo => 2.15,
        SubstituentKind::Iodo => 1.95,
        SubstituentKind::Nitro => 3.20,
        SubstituentKind::Thiol | SubstituentKind::Thioether => 1.30,
        SubstituentKind::Sulfonyl => 1.80,
        SubstituentKind::Sulfinyl => 1.50,
        SubstituentKind::BoronicAcid => 0.10,
        SubstituentKind::Silyl => -0.80,
        SubstituentKind::Phosphoryl => 0.80,
    }
}

/// ¹H β-substituent increment transmitted across an α-`C(sp3)` atom.
fn h1_aliphatic_beta(sub: SubstituentKind) -> f64 {
    match sub {
        SubstituentKind::AlkylMe
        | SubstituentKind::AlkylEt
        | SubstituentKind::AlkylSec
        | SubstituentKind::AlkylTert
        | SubstituentKind::AlkylWithEwg
        | SubstituentKind::Other => 0.0,
        SubstituentKind::Hydroxyl | SubstituentKind::Alkoxy => 0.35,
        SubstituentKind::Aryloxy | SubstituentKind::Acyloxy => 0.40,
        SubstituentKind::Aryl => 0.35,
        SubstituentKind::Aldehyde
        | SubstituentKind::Ketone
        | SubstituentKind::CarboxylicAcid
        | SubstituentKind::Carboxylate
        | SubstituentKind::EsterCarbonyl
        | SubstituentKind::ArylEsterCarbonyl
        | SubstituentKind::AmideCarbonyl => 0.30,
        SubstituentKind::AcylHalide => 0.45,
        SubstituentKind::Nitrile => 0.40,
        SubstituentKind::Vinyl | SubstituentKind::Alkynyl => 0.20,
        SubstituentKind::Amino | SubstituentKind::AlkylAmino => 0.15,
        SubstituentKind::Amido => 0.25,
        SubstituentKind::Fluoro => 0.40,
        SubstituentKind::Chloro => 0.55,
        SubstituentKind::Bromo => 0.60,
        SubstituentKind::Iodo => 0.50,
        SubstituentKind::Nitro => 0.60,
        SubstituentKind::Thiol | SubstituentKind::Thioether => 0.30,
        SubstituentKind::Sulfonyl | SubstituentKind::Sulfinyl => 0.40,
        SubstituentKind::Trifluoromethyl => 0.30,
        SubstituentKind::Silyl => -0.15,
        SubstituentKind::BoronicAcid | SubstituentKind::Phosphoryl => 0.10,
    }
}

/// Pretsch ¹H aromatic substituent increments `(ortho, meta, para)` relative to benzene (`7.27 ppm`).
fn h1_aryl_increments(sub: SubstituentKind) -> (f64, f64, f64) {
    match sub {
        SubstituentKind::AlkylMe => (-0.20, -0.12, -0.22),
        SubstituentKind::AlkylEt => (-0.14, -0.06, -0.17),
        SubstituentKind::AlkylSec => (-0.13, -0.08, -0.18),
        SubstituentKind::AlkylTert => (0.02, -0.08, -0.21),
        SubstituentKind::AlkylWithEwg => (-0.05, 0.02, -0.04),
        SubstituentKind::Alkoxy => (-0.48, -0.09, -0.44),
        SubstituentKind::Hydroxyl => (-0.56, -0.12, -0.45),
        SubstituentKind::Aryloxy => (-0.29, -0.05, -0.23),
        SubstituentKind::Acyloxy => (-0.25, 0.03, -0.13),
        SubstituentKind::Amino => (-0.75, -0.25, -0.65),
        SubstituentKind::AlkylAmino => (-0.66, -0.18, -0.67),
        SubstituentKind::Amido => (0.12, -0.07, -0.28),
        SubstituentKind::Fluoro => (-0.26, 0.00, -0.20),
        SubstituentKind::Chloro => (0.03, -0.02, -0.09),
        SubstituentKind::Bromo => (0.18, -0.08, -0.04),
        SubstituentKind::Iodo => (0.39, -0.21, 0.00),
        SubstituentKind::Nitro => (0.95, 0.26, 0.38),
        SubstituentKind::Nitrile => (0.36, 0.18, 0.28),
        SubstituentKind::Aldehyde => (0.56, 0.22, 0.29),
        SubstituentKind::Ketone => (0.62, 0.14, 0.21),
        SubstituentKind::CarboxylicAcid => (0.85, 0.14, 0.20),
        SubstituentKind::Carboxylate => (0.70, 0.10, 0.15),
        SubstituentKind::EsterCarbonyl | SubstituentKind::ArylEsterCarbonyl => (0.71, 0.11, 0.21),
        SubstituentKind::AmideCarbonyl => (0.61, 0.10, 0.17),
        SubstituentKind::AcylHalide => (0.84, 0.22, 0.36),
        SubstituentKind::Trifluoromethyl => (0.32, 0.14, 0.20),
        SubstituentKind::Aryl => (0.37, 0.20, 0.10),
        SubstituentKind::Vinyl => (0.06, -0.03, -0.10),
        SubstituentKind::Alkynyl => (0.15, -0.02, -0.01),
        SubstituentKind::BoronicAcid => (0.45, 0.10, 0.12),
        SubstituentKind::Thiol | SubstituentKind::Thioether => (-0.08, -0.16, -0.22),
        SubstituentKind::Sulfonyl => (0.64, 0.26, 0.36),
        SubstituentKind::Sulfinyl => (0.35, 0.18, 0.20),
        SubstituentKind::Silyl => (0.22, -0.02, -0.02),
        SubstituentKind::Phosphoryl => (0.25, 0.08, 0.12),
        SubstituentKind::Other => (0.0, 0.0, 0.0),
    }
}

/// Pascual-Meier-Simon / Tobey-Simon alkene `=CH` increments `(Z_gem, Z_cis, Z_trans)`.
fn h1_alkene_increments(sub: SubstituentKind) -> (f64, f64, f64) {
    match sub {
        SubstituentKind::AlkylMe
        | SubstituentKind::AlkylEt
        | SubstituentKind::AlkylSec
        | SubstituentKind::AlkylTert => (0.45, -0.22, -0.28),
        SubstituentKind::AlkylWithEwg => (0.60, -0.10, -0.15),
        SubstituentKind::Aryl => (1.38, 0.36, -0.07),
        SubstituentKind::Vinyl => (1.00, -0.09, -0.23),
        SubstituentKind::Alkynyl => (0.47, 0.38, 0.12),
        SubstituentKind::Aldehyde | SubstituentKind::Ketone => (1.10, 1.12, 0.87),
        SubstituentKind::CarboxylicAcid
        | SubstituentKind::Carboxylate
        | SubstituentKind::EsterCarbonyl
        | SubstituentKind::ArylEsterCarbonyl => (0.80, 0.98, 0.46),
        SubstituentKind::AmideCarbonyl => (1.37, 0.98, 0.46),
        SubstituentKind::AcylHalide => (1.11, 1.46, 1.01),
        SubstituentKind::Nitrile => (0.27, 0.75, 0.55),
        SubstituentKind::Alkoxy | SubstituentKind::Hydroxyl | SubstituentKind::Aryloxy => {
            (1.22, -1.07, -1.21)
        }
        SubstituentKind::Acyloxy => (2.11, -0.35, -0.64),
        SubstituentKind::Fluoro => (1.54, -0.40, -1.02),
        SubstituentKind::Chloro => (1.08, 0.18, 0.13),
        SubstituentKind::Bromo => (1.07, 0.45, 0.55),
        SubstituentKind::Iodo => (1.14, 0.81, 0.88),
        SubstituentKind::Nitro => (1.87, 1.30, 0.62),
        SubstituentKind::Amino | SubstituentKind::AlkylAmino => (0.80, -1.26, -1.21),
        SubstituentKind::Amido => (2.08, -0.57, -0.72),
        SubstituentKind::Thiol | SubstituentKind::Thioether => (1.11, -0.29, -0.13),
        SubstituentKind::Sulfonyl => (1.55, 1.16, 0.93),
        SubstituentKind::Trifluoromethyl => (0.66, 0.61, 0.32),
        SubstituentKind::Silyl => (0.45, 0.10, 0.0),
        SubstituentKind::BoronicAcid | SubstituentKind::Sulfinyl | SubstituentKind::Phosphoryl => {
            (0.60, 0.30, 0.20)
        }
        SubstituentKind::Other => (0.0, 0.0, 0.0),
    }
}

// ============================================================================
// ¹³C NMR Empirical Increment Tables (Grant-Paul / Lindeman-Adams / Pretsch)
// ============================================================================

/// ¹³C aliphatic functional group increments `(alpha, beta, gamma)` relative to methane `-2.3`.
fn c13_aliphatic_increments(sub: SubstituentKind) -> (f64, f64, f64) {
    match sub {
        SubstituentKind::AlkylMe
        | SubstituentKind::AlkylEt
        | SubstituentKind::AlkylSec
        | SubstituentKind::AlkylTert
        | SubstituentKind::AlkylWithEwg
        | SubstituentKind::Other => (9.1, 9.4, -2.5),
        SubstituentKind::Hydroxyl => (51.0, 10.5, -5.5),
        SubstituentKind::Alkoxy => (56.0, 10.0, -5.5),
        SubstituentKind::Aryloxy => (57.8, 9.5, -5.5),
        SubstituentKind::Acyloxy => (54.0, 7.0, -5.5),
        SubstituentKind::Aryl => (23.0, 9.0, -2.0),
        SubstituentKind::Aldehyde => (30.5, 2.0, -2.0),
        SubstituentKind::Ketone => (32.5, 1.0, -2.0),
        SubstituentKind::CarboxylicAcid => (23.5, 2.5, -2.0),
        SubstituentKind::Carboxylate => (26.0, 3.0, -2.0),
        SubstituentKind::EsterCarbonyl | SubstituentKind::ArylEsterCarbonyl => (23.5, 2.5, -2.0),
        SubstituentKind::AmideCarbonyl => (25.0, 2.0, -2.0),
        SubstituentKind::AcylHalide => (33.0, 2.5, -2.0),
        SubstituentKind::Nitrile => (4.0, 3.0, -3.0),
        SubstituentKind::Vinyl => (21.0, 6.5, -2.0),
        SubstituentKind::Alkynyl => (6.5, 5.5, -3.0),
        SubstituentKind::Amino => (29.0, 11.0, -4.5),
        SubstituentKind::AlkylAmino => (36.0, 10.5, -4.5),
        SubstituentKind::Amido => (28.0, 8.0, -4.5),
        SubstituentKind::Fluoro => (68.0, 9.0, -4.0),
        SubstituentKind::Chloro => (31.0, 10.5, -4.5),
        SubstituentKind::Bromo => (20.0, 11.0, -3.5),
        SubstituentKind::Iodo => (-6.0, 11.5, -1.5),
        SubstituentKind::Nitro => (64.5, 3.5, -4.5),
        SubstituentKind::Thiol => (11.0, 11.0, -3.0),
        SubstituentKind::Thioether => (17.0, 10.0, -3.0),
        SubstituentKind::Sulfonyl => (42.0, 2.0, -3.0),
        SubstituentKind::Sulfinyl => (36.0, 2.0, -3.0),
        SubstituentKind::Trifluoromethyl => (27.0, 2.0, -2.0),
        SubstituentKind::BoronicAcid => (14.0, 4.0, -2.0),
        SubstituentKind::Silyl => (2.0, 1.0, -1.0),
        SubstituentKind::Phosphoryl => (15.0, 4.0, -2.0),
    }
}

/// Pretsch ¹³C aromatic substituent increments `(ipso, ortho, meta, para)` relative to `128.5 ppm`.
fn c13_aryl_increments(sub: SubstituentKind) -> (f64, f64, f64, f64) {
    match sub {
        SubstituentKind::AlkylMe => (9.3, 0.7, -0.1, -2.9),
        SubstituentKind::AlkylEt => (15.6, -0.5, 0.0, -2.6),
        SubstituentKind::AlkylSec => (20.1, -2.0, 0.0, -2.5),
        SubstituentKind::AlkylTert => (22.4, -3.1, -0.4, -3.2),
        SubstituentKind::AlkylWithEwg => (5.5, 1.0, 0.3, -1.2),
        SubstituentKind::Alkoxy => (31.4, -14.4, 1.0, -7.7),
        SubstituentKind::Hydroxyl => (26.9, -12.7, 1.4, -7.3),
        SubstituentKind::Aryloxy => (29.1, -9.5, 1.3, -5.3),
        SubstituentKind::Acyloxy => (22.4, -7.1, 0.9, -2.8),
        SubstituentKind::Amino => (18.0, -13.3, 0.9, -9.8),
        SubstituentKind::AlkylAmino => (22.4, -15.7, 0.8, -11.8),
        SubstituentKind::Amido => (9.7, -8.1, 0.2, -4.4),
        SubstituentKind::Fluoro => (34.8, -12.9, 1.4, -4.5),
        SubstituentKind::Chloro => (6.2, 0.4, 1.3, -1.9),
        SubstituentKind::Bromo => (-5.5, 3.4, 1.7, -1.6),
        SubstituentKind::Iodo => (-34.1, 8.7, 1.4, -1.4),
        SubstituentKind::Nitro => (20.0, -4.8, 0.9, 5.8),
        SubstituentKind::Nitrile => (-15.4, 3.6, 0.6, 3.9),
        SubstituentKind::Aldehyde => (8.6, 1.3, 0.6, 5.5),
        SubstituentKind::Ketone => (9.1, 0.1, 0.0, 4.2),
        SubstituentKind::CarboxylicAcid => (2.1, 1.5, 0.0, 5.1),
        SubstituentKind::Carboxylate => (7.6, 0.8, -0.5, 2.8),
        SubstituentKind::EsterCarbonyl | SubstituentKind::ArylEsterCarbonyl => (2.0, 1.2, -0.1, 4.3),
        SubstituentKind::AmideCarbonyl => (5.0, -1.2, 0.0, 3.4),
        SubstituentKind::AcylHalide => (4.6, 2.9, 0.6, 7.0),
        SubstituentKind::Trifluoromethyl => (2.6, -3.3, 0.3, 3.2),
        SubstituentKind::Aryl => (13.1, -1.1, 0.4, -1.2),
        SubstituentKind::Vinyl => (9.5, -2.0, 0.2, -0.5),
        SubstituentKind::Alkynyl => (-6.1, 3.8, 0.4, -0.2),
        SubstituentKind::BoronicAcid => (5.5, 5.5, -0.8, 2.5),
        SubstituentKind::Thiol => (2.2, 0.7, 0.4, -3.1),
        SubstituentKind::Thioether => (10.2, -1.8, 0.4, -3.6),
        SubstituentKind::Sulfonyl => (12.3, -1.4, 0.8, 5.1),
        SubstituentKind::Sulfinyl => (17.5, -4.0, 0.8, 2.5),
        SubstituentKind::Silyl => (11.6, 4.9, -0.7, 0.4),
        SubstituentKind::Phosphoryl => (8.0, 3.0, 0.0, 1.0),
        SubstituentKind::Other => (0.0, 0.0, 0.0, 0.0),
    }
}

/// Pretsch ¹³C alkene increments `(alpha, beta)` relative to ethylene (`123.3 ppm`).
fn c13_alkene_increments(sub: SubstituentKind) -> (f64, f64) {
    match sub {
        SubstituentKind::AlkylMe
        | SubstituentKind::AlkylEt
        | SubstituentKind::AlkylSec
        | SubstituentKind::AlkylTert
        | SubstituentKind::AlkylWithEwg => (10.6, -7.9),
        SubstituentKind::Aryl => (12.5, -11.0),
        SubstituentKind::Vinyl => (13.6, -7.0),
        SubstituentKind::Alkynyl => (-7.5, 8.9),
        SubstituentKind::Alkoxy | SubstituentKind::Hydroxyl | SubstituentKind::Aryloxy => {
            (29.0, -39.0)
        }
        SubstituentKind::Acyloxy => (18.0, -27.0),
        SubstituentKind::Aldehyde | SubstituentKind::Ketone => (13.0, 14.0),
        SubstituentKind::CarboxylicAcid
        | SubstituentKind::Carboxylate
        | SubstituentKind::EsterCarbonyl
        | SubstituentKind::ArylEsterCarbonyl
        | SubstituentKind::AmideCarbonyl => (6.0, 8.0),
        SubstituentKind::Nitrile => (-15.0, 15.0),
        SubstituentKind::Fluoro => (24.9, -34.3),
        SubstituentKind::Chloro => (3.0, -6.0),
        SubstituentKind::Bromo => (-7.9, -1.4),
        SubstituentKind::Iodo => (-38.1, 7.0),
        SubstituentKind::Nitro => (22.3, -0.9),
        SubstituentKind::Amino | SubstituentKind::AlkylAmino => (18.0, -30.0),
        SubstituentKind::Thiol | SubstituentKind::Thioether => (10.0, -10.0),
        _ => (0.0, 0.0),
    }
}

// ============================================================================
// Core ¹H and ¹³C Prediction Logic
// ============================================================================

/// Predict 1D ¹H and ¹³C NMR chemical shifts offline from a standalone [`PredictMolecule`]
/// (default aprotic `CDCl3`-like exchangeable baseline).
#[must_use]
pub fn predict_nmr_1d(mol: &PredictMolecule) -> NmrPredictionReport {
    predict_nmr_1d_with_solvent(mol, None).base
}

/// Predict stereo-exact 1D ¹H and ¹³C NMR chemical shifts with solvent-aware `OH`/`NH`
/// H-bonding / H-D exchange modeling and deterministic [`PhysicsAdvisory`] warnings.
#[must_use]
pub fn predict_nmr_1d_with_solvent(
    mol: &PredictMolecule,
    solvent: Option<&str>,
) -> StereoNmrPredictionReport {
    let g = MolGraph::from_predict(mol);
    let clean_solvent = solvent
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(ToOwned::to_owned);
    if g.atoms.is_empty() {
        return StereoNmrPredictionReport {
            base: NmrPredictionReport {
                proton_shifts: Vec::new(),
                carbon_shifts: Vec::new(),
                grouped_proton_signals: Vec::new(),
            },
            advisories: Vec::new(),
            solvent: clean_solvent,
        };
    }

    let parsed_sv = clean_solvent.as_deref().and_then(parse_solvent);
    let mut proton_shifts: Vec<PredictedShift> = Vec::new();
    let mut carbon_shifts: Vec<PredictedShift> = Vec::new();

    for idx in 0..g.atoms.len() {
        let a = &g.atoms[idx];
        if a.h_count > 0
            && let Some(p) = predict_proton_site(&g, idx, parsed_sv)
        {
            proton_shifts.push(p);
        }
        if a.element == "C" {
            carbon_shifts.push(predict_carbon_site(&g, idx));
        }
    }

    proton_shifts.sort_by(|a, b| {
        b.shift_ppm
            .total_cmp(&a.shift_ppm)
            .then_with(|| a.atom_id.cmp(&b.atom_id))
    });
    carbon_shifts.sort_by(|a, b| {
        b.shift_ppm
            .total_cmp(&a.shift_ppm)
            .then_with(|| a.atom_id.cmp(&b.atom_id))
    });

    let grouped_proton_signals = group_proton_shifts(&proton_shifts);
    let advisories = compute_physics_advisories_from_graph(mol, &g);

    StereoNmrPredictionReport {
        base: NmrPredictionReport {
            proton_shifts,
            carbon_shifts,
            grouped_proton_signals,
        },
        advisories,
        solvent: clean_solvent,
    }
}

/// Predict stereo-exact 1D ¹H and ¹³C NMR chemical shifts and [`PhysicsAdvisory`] warnings
/// from a [`StereoPredictMolecule`] carrying optional `solvent`.
#[must_use]
pub fn predict_nmr_1d_stereo(mol: &StereoPredictMolecule) -> StereoNmrPredictionReport {
    let base_mol = PredictMolecule {
        atoms: mol.atoms.clone(),
        bonds: mol.bonds.clone(),
    };
    predict_nmr_1d_with_solvent(&base_mol, mol.solvent.as_deref())
}

/// Deterministically audit a [`PredictMolecule`] for fundamental NMR physics advisories:
/// (i) enantiomer indistinguishability in achiral NMR,
/// (ii) `C–Br`, `C–I`, and `Pd–C`/heavy-metal relativistic spin-orbit (`SO-HALA`/`ZORA`) errors (`10–40 ppm`),
/// (iii) amide/Boc slow-exchange rotamers and prototropic tautomers.
#[must_use]
pub fn analyze_physics_advisories(mol: &PredictMolecule) -> Vec<PhysicsAdvisory> {
    let g = MolGraph::from_predict(mol);
    if g.atoms.is_empty() {
        return Vec::new();
    }
    compute_physics_advisories_from_graph(mol, &g)
}

fn group_proton_shifts(proton_shifts: &[PredictedShift]) -> Vec<GroupedPredictedSignal> {
    let mut by_group: BTreeMap<u32, Vec<&PredictedShift>> = BTreeMap::new();
    for s in proton_shifts {
        by_group.entry(s.equivalent_group).or_default().push(s);
    }

    let mut grouped: Vec<GroupedPredictedSignal> = Vec::with_capacity(by_group.len());
    for (gid, members) in by_group {
        let mut atom_ids: Vec<u64> = members.iter().map(|m| m.atom_id).collect();
        atom_ids.sort_unstable();
        let total_h: u8 = members.iter().fold(0u8, |acc, m| acc.saturating_add(m.h_count));
        let avg_shift = members.iter().map(|m| m.shift_ppm).sum::<f64>() / members.len() as f64;
        let max_unc = members
            .iter()
            .map(|m| m.uncertainty_ppm)
            .fold(0.0_f64, f64::max);
        let first = members[0];
        grouped.push(GroupedPredictedSignal {
            equivalent_group: gid,
            atom_ids,
            total_h,
            shift_ppm: round3(avg_shift),
            uncertainty_ppm: round3(max_unc),
            multiplicity_hint: first.multiplicity_hint.clone(),
            environment: first.environment.clone(),
        });
    }

    grouped.sort_by(|a, b| {
        b.shift_ppm
            .total_cmp(&a.shift_ppm)
            .then_with(|| a.equivalent_group.cmp(&b.equivalent_group))
    });
    grouped
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ExchangeableSolventRegime {
    AproticNonPolar,
    StrongHBondAcceptor,
    ModerateHBondAcceptor,
    ProticD2O,
    ProticCd3Od,
}

fn classify_exchangeable_solvent(solvent: Option<Solvent>) -> ExchangeableSolventRegime {
    match solvent {
        None | Some(Solvent::CdCl3 | Solvent::Cd2Cl2 | Solvent::C6D6 | Solvent::TolueneD8) => {
            ExchangeableSolventRegime::AproticNonPolar
        }
        Some(Solvent::DmsoD6 | Solvent::DmfD7 | Solvent::PyridineD5) => {
            ExchangeableSolventRegime::StrongHBondAcceptor
        }
        Some(Solvent::AcetoneD6 | Solvent::ThfD8 | Solvent::Cd3Cn) => {
            ExchangeableSolventRegime::ModerateHBondAcceptor
        }
        Some(Solvent::D2O) => ExchangeableSolventRegime::ProticD2O,
        Some(Solvent::Cd3Od) => ExchangeableSolventRegime::ProticCd3Od,
    }
}

fn apply_exchangeable_solvent_model(
    base_cdcl3_ppm: f64,
    dmso_ppm: f64,
    base_unc: f64,
    base_env: &str,
    solvent: Option<Solvent>,
) -> (f64, f64, String, String) {
    match classify_exchangeable_solvent(solvent) {
        ExchangeableSolventRegime::AproticNonPolar => {
            (base_cdcl3_ppm, base_unc, "br s".to_string(), base_env.to_string())
        }
        ExchangeableSolventRegime::StrongHBondAcceptor => (
            dmso_ppm,
            (base_unc * 0.75).max(0.60),
            "br s".to_string(),
            format!("{base_env} (H-bonded downfield in DMSO-d6/polar acceptor)"),
        ),
        ExchangeableSolventRegime::ModerateHBondAcceptor => (
            0.40 * base_cdcl3_ppm + 0.60 * dmso_ppm,
            base_unc,
            "br s".to_string(),
            format!("{base_env} (partially H-bonded)"),
        ),
        ExchangeableSolventRegime::ProticD2O => (
            4.79,
            0.35,
            "exch".to_string(),
            format!("{base_env} (exchangeable in D2O; H/D exchange into HDO ~4.79 ppm)"),
        ),
        ExchangeableSolventRegime::ProticCd3Od => (
            4.87,
            0.35,
            "exch".to_string(),
            format!("{base_env} (exchangeable in CD3OD; H/D exchange into CD3OH ~4.87 ppm)"),
        ),
    }
}

fn predict_proton_site(
    g: &MolGraph,
    idx: usize,
    solvent: Option<Solvent>,
) -> Option<PredictedShift> {
    let a = &g.atoms[idx];
    let (shift, unc, mult, env) = match a.element.as_str() {
        "C" => predict_ch_proton(g, idx),
        "O" => predict_oh_proton(g, idx, solvent),
        "N" => predict_nh_proton(g, idx, solvent),
        "S" => predict_sh_proton(g, idx, solvent),
        _ => return None,
    };

    Some(PredictedShift {
        atom_id: a.id,
        nucleus: "1H".to_string(),
        shift_ppm: round3(shift),
        uncertainty_ppm: round3(unc),
        h_count: a.h_count,
        multiplicity_hint: mult,
        environment: env,
        equivalent_group: a.equiv_group,
    })
}

fn predict_oh_proton(
    g: &MolGraph,
    idx: usize,
    solvent: Option<Solvent>,
) -> (f64, f64, String, String) {
    let a = &g.atoms[idx];
    if let Some(edge) = g.adj[idx].first() {
        let nbr = edge.to;
        let na = &g.atoms[nbr];
        if na.element == "C" && g.is_carbonyl_carbon(nbr) {
            return apply_exchangeable_solvent_model(
                11.50,
                12.40,
                1.20,
                "Carboxylic OH",
                solvent,
            );
        }
        if na.element == "B" {
            return apply_exchangeable_solvent_model(
                6.00,
                7.85,
                1.50,
                "Boronic acid OH",
                solvent,
            );
        }
        if na.is_aromatic {
            // Check for ortho-carbonyl intramolecular hydrogen bonding (salicylic acid / salicylaldehyde).
            let ortho_carbonyl = g.adj[nbr].iter().any(|e| {
                e.to != idx
                    && g.atoms[e.to].is_aromatic
                    && g.adj[e.to].iter().any(|e2| g.is_carbonyl_carbon(e2.to))
            });
            let (cdcl3_s, dmso_s) = if ortho_carbonyl {
                (10.50, 10.95)
            } else {
                (6.20, 9.35)
            };
            return apply_exchangeable_solvent_model(cdcl3_s, dmso_s, 1.50, "Phenolic OH", solvent);
        }
    }
    let _ = a;
    apply_exchangeable_solvent_model(2.20, 4.55, 1.50, "Alcohol OH", solvent)
}

fn predict_nh_proton(
    g: &MolGraph,
    idx: usize,
    solvent: Option<Solvent>,
) -> (f64, f64, String, String) {
    let a = &g.atoms[idx];
    if a.formal_charge > 0 {
        return apply_exchangeable_solvent_model(7.50, 8.45, 1.20, "Ammonium NH", solvent);
    }
    if a.is_aromatic {
        if let Some((ring5, _)) = g.aromatic_5_ring_for(idx) {
            let n_count = ring5.iter().filter(|&&u| g.atoms[u].element == "N").count();
            if n_count >= 2 {
                return apply_exchangeable_solvent_model(11.50, 12.45, 1.20, "Imidazole NH", solvent);
            }
            return apply_exchangeable_solvent_model(
                8.15,
                10.90,
                0.80,
                "Pyrrole/Indole NH",
                solvent,
            );
        }
        return apply_exchangeable_solvent_model(8.50, 10.40, 1.00, "Heteroaromatic NH", solvent);
    }
    if g.adj[idx].iter().any(|e| g.is_carbonyl_carbon(e.to)) {
        // When explicit CDCl3 is passed vs None, keep 7.80 for None (backwards-compatible default)
        // and shift downfield to 8.35 in DMSO-d6 (vs 6.65 in explicit CDCl3).
        let cdcl3_base = if solvent == Some(Solvent::CdCl3) {
            6.65
        } else {
            7.80
        };
        return apply_exchangeable_solvent_model(cdcl3_base, 8.35, 0.90, "Amide NH", solvent);
    }
    if g.adj[idx].iter().any(|e| g.atoms[e.to].is_aromatic) {
        return apply_exchangeable_solvent_model(3.80, 5.05, 0.80, "Aniline NH", solvent);
    }
    apply_exchangeable_solvent_model(1.60, 2.35, 0.80, "Amine NH", solvent)
}

fn predict_sh_proton(
    g: &MolGraph,
    idx: usize,
    solvent: Option<Solvent>,
) -> (f64, f64, String, String) {
    if g.adj[idx].iter().any(|e| g.atoms[e.to].is_aromatic) {
        apply_exchangeable_solvent_model(3.40, 5.20, 0.60, "Thiophenol SH", solvent)
    } else {
        apply_exchangeable_solvent_model(1.50, 2.25, 0.50, "Thiol SH", solvent)
    }
}

fn cip_atomic_number(element: &str) -> u8 {
    match element {
        "H" | "D" | "T" => 1,
        "B" => 5,
        "C" => 6,
        "N" => 7,
        "O" => 8,
        "F" => 9,
        "Si" => 14,
        "P" => 15,
        "S" => 16,
        "Cl" => 17,
        "Se" => 34,
        "Br" => 35,
        "Pd" => 46,
        "Ag" => 47,
        "Sn" => 50,
        "Te" => 52,
        "I" => 53,
        "Pt" => 78,
        "Au" => 79,
        "Hg" => 80,
        "Pb" => 82,
        "Bi" => 83,
        _ => 20,
    }
}

/// Approximate hierarchical Cahn–Ingold–Prelog (CIP) substituent priority key for `sub` attached
/// to `center`, accounting for atomic number and duplicate virtual atoms on multiple bonds.
fn cip_substituent_priority_key(g: &MolGraph, center: usize, sub: usize) -> (u8, [u8; 6], [u8; 8]) {
    let z0 = cip_atomic_number(&g.atoms[sub].element);
    let mut shell1: Vec<u8> = Vec::with_capacity(6);
    let mut shell2: Vec<u8> = Vec::with_capacity(8);

    shell1.extend(std::iter::repeat_n(1u8, usize::from(g.atoms[sub].h_count)));
    for &e in &g.adj[sub] {
        let z_nbr = cip_atomic_number(&g.atoms[e.to].element);
        let copies: usize = if e.to == center {
            // Only duplicate phantom atoms if bond back to center were multiple (not the single attachment).
            match e.order {
                PredictBondOrder::Double | PredictBondOrder::DoubleStereo(_) => 1,
                PredictBondOrder::Triple => 2,
                PredictBondOrder::Single | PredictBondOrder::Aromatic => 0,
            }
        } else {
            match e.order {
                PredictBondOrder::Single => 1,
                PredictBondOrder::Aromatic | PredictBondOrder::Double | PredictBondOrder::DoubleStereo(_) => 2,
                PredictBondOrder::Triple => 3,
            }
        };
        shell1.extend(std::iter::repeat_n(z_nbr, copies));
        if e.to != center {
            for &e2 in &g.adj[e.to] {
                if e2.to != sub {
                    shell2.push(cip_atomic_number(&g.atoms[e2.to].element));
                }
            }
        }
    }
    shell1.sort_unstable_by(|a, b| b.cmp(a));
    shell2.sort_unstable_by(|a, b| b.cmp(a));
    let mut s1 = [0u8; 6];
    for (dst, &src) in s1.iter_mut().zip(&shell1) {
        *dst = src;
    }
    let mut s2 = [0u8; 8];
    for (dst, &src) in s2.iter_mut().zip(&shell2) {
        *dst = src;
    }
    (z0, s1, s2)
}

fn ring_4_h1_strain_ppm(g: &MolGraph, idx: usize) -> f64 {
    let Some(ring4) = g.ring_4_for(idx) else {
        return 0.0;
    };
    let has_carbonyl = ring4.iter().any(|&u| g.is_carbonyl_carbon(u));
    if has_carbonyl {
        return 0.45;
    }
    let o_nodes: Vec<usize> = ring4
        .iter()
        .copied()
        .filter(|&u| g.atoms[u].element == "O")
        .collect();
    if !o_nodes.is_empty() {
        let is_alpha_o = g.adj[idx].iter().any(|e| o_nodes.contains(&e.to));
        return if is_alpha_o {
            1.13 // Oxetane α-CH2 (~4.73 ppm experimental)
        } else {
            0.80 // Oxetane β-CH2 (~2.72 ppm experimental)
        };
    }
    let n_nodes: Vec<usize> = ring4
        .iter()
        .copied()
        .filter(|&u| g.atoms[u].element == "N")
        .collect();
    if !n_nodes.is_empty() {
        let is_alpha_n = g.adj[idx].iter().any(|e| n_nodes.contains(&e.to));
        return if is_alpha_n {
            0.78 // Azetidine α-CH2 (~3.54 ppm experimental)
        } else {
            0.60 // Azetidine β-CH2 (~2.22 ppm experimental)
        };
    }
    let has_s = ring4.iter().any(|&u| g.atoms[u].element == "S");
    if has_s {
        0.55 // Thietane
    } else {
        0.71 // Cyclobutane (~1.96 ppm experimental)
    }
}

fn ring_4_c13_strain_ppm(g: &MolGraph, idx: usize) -> f64 {
    let Some(ring4) = g.ring_4_for(idx) else {
        return 0.0;
    };
    let has_carbonyl = ring4.iter().any(|&u| g.is_carbonyl_carbon(u));
    if has_carbonyl {
        return -2.5;
    }
    let o_nodes: Vec<usize> = ring4
        .iter()
        .copied()
        .filter(|&u| g.atoms[u].element == "O")
        .collect();
    if !o_nodes.is_empty() {
        let is_alpha_o = g.adj[idx].iter().any(|e| o_nodes.contains(&e.to));
        return if is_alpha_o {
            5.9 // Oxetane α-CH2 (~72.6 ppm)
        } else {
            -13.0 // Oxetane β-CH2 (~22.9 ppm)
        };
    }
    let n_nodes: Vec<usize> = ring4
        .iter()
        .copied()
        .filter(|&u| g.atoms[u].element == "N")
        .collect();
    if !n_nodes.is_empty() {
        let is_alpha_n = g.adj[idx].iter().any(|e| n_nodes.contains(&e.to));
        return if is_alpha_n {
            0.5 // Azetidine α-CH2 (~48.2 ppm)
        } else {
            -17.5 // Azetidine β-CH2 (~19.4 ppm)
        };
    }
    -7.3 // Cyclobutane (~22.4 ppm)
}

fn predict_ch_proton(g: &MolGraph, idx: usize) -> (f64, f64, String, String) {
    let a = &g.atoms[idx];

    // 1. Aromatic C-H (6-membered or 5-membered).
    if a.hybridization == Hybridization::Aromatic {
        if let Some((ring6, pos)) = g.aromatic_6_ring_for(idx) {
            return predict_h1_aromatic_6(g, idx, ring6, pos);
        }
        if let Some((ring5, pos)) = g.aromatic_5_ring_for(idx) {
            return predict_h1_aromatic_5(g, idx, ring5, pos);
        }
    }

    // 2. Aldehyde / formate / formamide C(=O)H.
    if g.is_carbonyl_carbon(idx) {
        let non_o: Vec<usize> = g.adj[idx]
            .iter()
            .filter(|e| !(e.order.is_double() && g.atoms[e.to].element == "O"))
            .map(|e| e.to)
            .collect();
        let (shift, env) = if let Some(&other) = non_o.first() {
            match g.atoms[other].element.as_str() {
                "O" => (8.05, "Formate CHO".to_string()),
                "N" => (8.02, "Formamide CHO".to_string()),
                "C" if g.atoms[other].is_aromatic => (10.00, "Aromatic aldehyde CHO".to_string()),
                "C" if g.atoms[other].hybridization == Hybridization::Sp2 => {
                    (9.60, "Conjugated aldehyde CHO".to_string())
                }
                _ => (9.75, "Aldehyde CHO".to_string()),
            }
        } else {
            (9.60, "Aldehyde CHO".to_string())
        };
        let mult = estimate_aliphatic_multiplicity(g, idx);
        return (shift, 0.20, mult, env);
    }

    // 3. Alkyne ≡CH.
    if a.hybridization == Hybridization::Sp {
        let partner = g
            .adj[idx]
            .iter()
            .find(|e| e.order == PredictBondOrder::Triple)
            .map(|e| e.to);
        let shift = if let Some(p) = partner {
            let p_sub = g.adj[p]
                .iter()
                .find(|e| e.to != idx)
                .map(|e| g.classify_substituent(p, e.to));
            match p_sub {
                Some(SubstituentKind::Aryl) => 3.08,
                Some(
                    SubstituentKind::Ketone
                    | SubstituentKind::Aldehyde
                    | SubstituentKind::EsterCarbonyl
                    | SubstituentKind::CarboxylicAcid,
                ) => 3.00,
                Some(SubstituentKind::Alkoxy | SubstituentKind::Hydroxyl) => 2.50,
                Some(SubstituentKind::Silyl) => 2.40,
                _ => 1.95,
            }
        } else {
            2.00
        };
        return (shift, 0.25, "s".to_string(), "Terminal alkyne CH".to_string());
    }

    // 4. Alkene =CH (stereo-exact Tobey–Simon / Pascual–Meier–Simon).
    if a.hybridization == Hybridization::Sp2
        && let Some(dbl_edge) = g.adj[idx]
            .iter()
            .find(|e| e.order.is_double() && g.atoms[e.to].element == "C")
    {
        let partner = dbl_edge.to;
        let stereo = dbl_edge.order.alkene_stereo();
        let mut shift = 5.25;
        for &e in &g.adj[idx] {
            if e.to != partner {
                let sub = g.classify_substituent(idx, e.to);
                shift += h1_alkene_increments(sub).0;
            }
        }
        let partner_subs: Vec<(usize, SubstituentKind)> = g.adj[partner]
            .iter()
            .filter(|e| e.to != idx)
            .map(|e| (e.to, g.classify_substituent(partner, e.to)))
            .collect();

        match (partner_subs.as_slice(), stereo, a.h_count == 1) {
            (&[(_, sub_b)], Some(st), true) => {
                // 1,2-disubstituted alkene `R_a - CH(idx) = CH(partner) - R_b`:
                // R_a > H on `idx` and R_b > H on `partner`.
                // Under (E)/Trans, R_a and R_b are trans -> R_b is cis to H(idx) -> `z_cis`.
                // Under (Z)/Cis, R_a and R_b are cis -> R_b is trans to H(idx) -> `z_trans`.
                let (_, z_cis, z_trans) = h1_alkene_increments(sub_b);
                shift += if st.is_trans_configuration() {
                    z_cis
                } else {
                    z_trans
                };
            }
            (&[(u1, sub1), (u2, sub2)], Some(st), true) => {
                // Trisubstituted alkene `R_a - CH(idx) = C(partner)(R_b1)(R_b2)`:
                // Rank R_b1 vs R_b2 by CIP priority on `partner`.
                let p1 = cip_substituent_priority_key(g, partner, u1);
                let p2 = cip_substituent_priority_key(g, partner, u2);
                let (sub_high, sub_low) = if p1 >= p2 {
                    (sub1, sub2)
                } else {
                    (sub2, sub1)
                };
                let (_, cis_hi, trans_hi) = h1_alkene_increments(sub_high);
                let (_, cis_lo, trans_lo) = h1_alkene_increments(sub_low);
                if st.is_trans_configuration() {
                    // (E): R_a trans to sub_high -> H(idx) is cis to sub_high and trans to sub_low.
                    shift += cis_hi + trans_lo;
                } else {
                    // (Z): R_a cis to sub_high -> H(idx) is trans to sub_high and cis to sub_low.
                    shift += trans_hi + cis_lo;
                }
            }
            (&[(_, sub_b)], _, _) => {
                let (_, z_cis, z_trans) = h1_alkene_increments(sub_b);
                shift += 0.5 * (z_cis + z_trans);
            }
            (&[(_, sub1), (_, sub2)], _, _) => {
                let (_, c1, t1) = h1_alkene_increments(sub1);
                let (_, c2, t2) = h1_alkene_increments(sub2);
                shift += 0.5 * (c1 + t1) + 0.5 * (c2 + t2);
            }
            _ => {}
        }

        let mult = estimate_alkene_multiplicity(g, idx, partner);
        let unc = if stereo.is_some() { 0.20 } else { 0.35 };
        let env = if a.h_count >= 2 {
            "Terminal alkene =CH2".to_string()
        } else if let Some(st) = stereo {
            format!("Alkene =CH ({})", st.iupac_label())
        } else {
            "Alkene =CH".to_string()
        };
        return (shift, unc, mult, env);
    }

    // 4b. Imine / oxime / hydrazone sp2 CH=N.
    if a.hybridization == Hybridization::Sp2
        && let Some(dbl_n) = g.adj[idx]
            .iter()
            .find(|e| e.order.is_double() && g.atoms[e.to].element == "N")
    {
        let n_idx = dbl_n.to;
        let has_aryl_c = g.adj[idx]
            .iter()
            .any(|e| e.to != n_idx && g.atoms[e.to].is_aromatic);
        let n_has_o = g.adj[n_idx]
            .iter()
            .any(|e| e.to != idx && g.atoms[e.to].element == "O");
        let n_has_n = g.adj[n_idx]
            .iter()
            .any(|e| e.to != idx && g.atoms[e.to].element == "N");
        let shift = if has_aryl_c { 8.25 } else { 7.75 };
        let env = if n_has_o {
            "Oxime CH=N-O".to_string()
        } else if n_has_n {
            "Hydrazone CH=N-N".to_string()
        } else if has_aryl_c {
            "Aryl imine CH=N".to_string()
        } else {
            "Imine CH=N".to_string()
        };
        let mult = estimate_aliphatic_multiplicity(g, idx);
        return (shift, 0.35, mult, env);
    }

    // 5. Aliphatic C(sp3)-H (Curphy-Morrison / Shoolery + 3- & 4-membered ring strain).
    let o_cnt = g.adj[idx].iter().filter(|e| g.atoms[e.to].element == "O").count();
    if a.h_count == 1 && o_cnt >= 3 {
        return (5.00, 0.25, "s".to_string(), "Orthoformate HC(OR)3".to_string());
    }

    let base = match a.h_count {
        3 => 0.86,
        2 => 1.25,
        _ => 1.50,
    };

    let mut alpha_subs: Vec<SubstituentKind> = Vec::new();
    let mut alpha_sum = 0.0;
    let mut non_alkyl_alpha_count = 0usize;
    let mut beta_sum = 0.0;

    for &e in &g.adj[idx] {
        let nbr = e.to;
        let sub = g.classify_substituent(idx, nbr);
        let inc = h1_aliphatic_alpha(sub);
        if inc.abs() > 1e-9 {
            alpha_sum += inc;
            non_alkyl_alpha_count += 1;
        }
        alpha_subs.push(sub);

        // Transmit β-increments through α-sp3 carbons (non-aromatic, non-carbonyl).
        let na = &g.atoms[nbr];
        if na.element == "C" && na.hybridization == Hybridization::Sp3 {
            for &be in &g.adj[nbr] {
                if be.to == idx {
                    continue;
                }
                let bsub = g.classify_substituent(nbr, be.to);
                beta_sum += h1_aliphatic_beta(bsub);
            }
        }
    }

    // Curphy-Morrison attenuation when 2+ strong α-substituents share a methine/methylene center.
    let damped_alpha = if non_alkyl_alpha_count >= 2 {
        match a.h_count {
            1 => alpha_sum * 0.90,
            2 => alpha_sum * 0.96,
            _ => alpha_sum,
        }
    } else {
        alpha_sum
    };

    let ring_adj = match a.smallest_ring {
        Some(3) => {
            // Epoxide / aziridine 3-membered heterocycles experience smaller upfield shift (~2.6-2.9 ppm)
            // than cyclopropane carbocycles (-0.90 ppm -> ~0.2-0.7 ppm).
            let r3_hetero = g.rings_3.iter().any(|r| {
                r.contains(&idx) && r.iter().any(|&u| matches!(g.atoms[u].element.as_str(), "O" | "N"))
            });
            if r3_hetero { -0.75 } else { -0.90 }
        }
        Some(4) => ring_4_h1_strain_ppm(g, idx),
        _ => 0.0,
    };
    let shift = base + damped_alpha + beta_sum + ring_adj;
    let mult = estimate_aliphatic_multiplicity(g, idx);
    let env = describe_aliphatic_h_env(a.h_count, &alpha_subs);
    (shift, 0.25, mult, env)
}

fn predict_h1_aromatic_6(
    g: &MolGraph,
    _idx: usize,
    ring: &[usize; 6],
    pos: usize,
) -> (f64, f64, String, String) {
    let mut shift = 7.27;
    let mut ring_n_positions: Vec<usize> = Vec::new();
    let mut sub_labels: Vec<(usize, SubstituentKind)> = Vec::new();
    let mut sub_positions: Vec<usize> = Vec::new();

    // Check for pyridine / diazine ring nitrogens.
    for (j, &u) in ring.iter().enumerate() {
        if g.atoms[u].element == "N" {
            let dist = ring_distance_6(pos, j);
            ring_n_positions.push(dist);
            match dist {
                1 => shift += 1.33,
                2 => shift += 0.01,
                3 => shift += 0.41,
                _ => {}
            }
        }
    }

    // Check if fused to a 5-membered heteroaromatic ring (e.g. indole benzene ring).
    let fused_5 = g.fused_5_ring_for_6(ring);
    if let Some(r5) = fused_5 {
        let mut fusion_positions: Vec<usize> = Vec::new();
        for (j, &u) in ring.iter().enumerate() {
            if r5.contains(&u) {
                fusion_positions.push(j);
            }
        }
        // Identify which fusion carbon is adjacent to the 5-ring heteroatom (C7a in indole).
        let mut c7a_pos = None;
        for &fp in &fusion_positions {
            let u = ring[fp];
            if g.adj[u]
                .iter()
                .any(|e| r5.contains(&e.to) && g.atoms[e.to].element != "C")
            {
                c7a_pos = Some(fp);
            }
        }
        if let Some(fp_n) = c7a_pos {
            let d_to_c7a = ring_distance_6(pos, fp_n);
            let d_to_c3a = fusion_positions
                .iter()
                .find(|&&p| p != fp_n)
                .map_or(2, |&p| ring_distance_6(pos, p));
            // Indole benzene-ring shifts: C4 (adj C3a) 7.65, C5 7.12, C6 7.20, C7 (adj C7a) 7.40.
            shift = match (d_to_c3a, d_to_c7a) {
                (1, _) => 7.65,
                (_, 1) => 7.40,
                (2, 3) => 7.12,
                _ => 7.20,
            };
        }
    }

    // Add substituent increments from exocyclic attachments on the 6-ring.
    for (j, &u) in ring.iter().enumerate() {
        for &e in &g.adj[u] {
            if ring.contains(&e.to) {
                continue;
            }
            if fused_5.is_some_and(|r5| r5.contains(&e.to)) {
                continue;
            }
            let dist = ring_distance_6(pos, j);
            if dist == 0 {
                continue;
            }
            let sub = g.classify_substituent(u, e.to);
            let (o, m, p) = h1_aryl_increments(sub);
            shift += match dist {
                1 => o,
                2 => m,
                _ => p,
            };
            sub_labels.push((dist, sub));
            if !sub_positions.contains(&j) {
                sub_positions.push(j);
            }
        }
    }

    let mult = estimate_aryl_6_multiplicity(g, ring, pos, &sub_positions);
    let env = if let Some(&n_dist) = ring_n_positions.iter().min() {
        let pos_name = match n_dist {
            1 => "α",
            2 => "β",
            _ => "γ",
        };
        format!("Pyridine {pos_name}-CH")
    } else if fused_5.is_some() {
        "Indole/Benzofused aromatic CH".to_string()
    } else if let Some(&(dist, sub)) = sub_labels.iter().min_by_key(|(d, _)| *d) {
        let rel = match dist {
            1 => "ortho",
            2 => "meta",
            _ => "para",
        };
        format!("Aromatic CH ({rel} to {})", sub.short_label())
    } else {
        "Aromatic CH".to_string()
    };

    (shift, 0.20, mult, env)
}

fn predict_h1_aromatic_5(
    g: &MolGraph,
    idx: usize,
    ring: &[usize; 5],
    pos: usize,
) -> (f64, f64, String, String) {
    let n_count = ring.iter().filter(|&&u| g.atoms[u].element == "N").count();
    let has_o = ring.iter().any(|&u| g.atoms[u].element == "O");
    let has_s = ring.iter().any(|&u| g.atoms[u].element == "S");
    let is_fused = g
        .arom_rings_6
        .iter()
        .any(|r6| ring.iter().filter(|u| r6.contains(u)).count() == 2);

    let hetero_positions: Vec<usize> = ring
        .iter()
        .enumerate()
        .filter(|&(_, &u)| g.atoms[u].element != "C")
        .map(|(j, _)| j)
        .collect();
    let min_hetero_dist = hetero_positions
        .iter()
        .map(|&hp| ring_distance_5(pos, hp))
        .min()
        .unwrap_or(2);
    let between_two_n = n_count >= 2
        && hetero_positions
            .iter()
            .filter(|&&hp| ring_distance_5(pos, hp) == 1)
            .count()
            >= 2;

    let (mut shift, ring_name) = if n_count >= 2 {
        if between_two_n {
            (7.70, "Imidazole C2-H")
        } else {
            (7.10, "Imidazole CH")
        }
    } else if has_o {
        if min_hetero_dist == 1 {
            (7.42, "Furan α-CH")
        } else {
            (6.37, "Furan β-CH")
        }
    } else if has_s {
        if min_hetero_dist == 1 {
            (7.31, "Thiophene α-CH")
        } else {
            (7.10, "Thiophene β-CH")
        }
    } else if is_fused {
        if min_hetero_dist == 1 {
            (7.20, "Indole C2-H")
        } else {
            (6.54, "Indole C3-H")
        }
    } else if min_hetero_dist == 1 {
        (6.68, "Pyrrole α-CH")
    } else {
        (6.22, "Pyrrole β-CH")
    };

    // Add substituent increments for substituted 5-membered heteroaromatics.
    for (j, &u) in ring.iter().enumerate() {
        for &e in &g.adj[u] {
            if ring.contains(&e.to) {
                continue;
            }
            if g.arom_rings_6.iter().any(|r6| r6.contains(&e.to)) {
                continue;
            }
            let dist = ring_distance_5(pos, j);
            if dist == 0 {
                continue;
            }
            let sub = g.classify_substituent(u, e.to);
            let (o, m, _) = h1_aryl_increments(sub);
            shift += if dist == 1 { o } else { m };
        }
    }

    let ortho_h = [ring[(pos + 4) % 5], ring[(pos + 1) % 5]]
        .iter()
        .filter(|&&u| g.atoms[u].element == "C" && g.atoms[u].h_count > 0)
        .count();
    let mult = match ortho_h {
        0 => "s",
        1 => "d",
        _ => "t",
    }
    .to_string();
    let _ = idx;
    (shift, 0.25, mult, ring_name.to_string())
}

fn predict_carbon_site(g: &MolGraph, idx: usize) -> PredictedShift {
    let a = &g.atoms[idx];
    let mult_c13 = match a.h_count {
        0 => "C",
        1 => "CH",
        2 => "CH2",
        _ => "CH3",
    }
    .to_string();

    let (shift, unc, env) = if a.hybridization == Hybridization::Aromatic {
        if let Some((ring6, pos)) = g.aromatic_6_ring_for(idx) {
            predict_c13_aromatic_6(g, idx, ring6, pos)
        } else if let Some((ring5, pos)) = g.aromatic_5_ring_for(idx) {
            predict_c13_aromatic_5(g, idx, ring5, pos)
        } else {
            (128.5, 4.0, "Aromatic C".to_string())
        }
    } else if g.is_carbonyl_carbon(idx) {
        predict_c13_carbonyl(g, idx)
    } else if a.hybridization == Hybridization::Sp {
        predict_c13_sp(g, idx)
    } else if a.hybridization == Hybridization::Sp2 {
        predict_c13_alkene(g, idx)
    } else {
        predict_c13_aliphatic(g, idx)
    };

    PredictedShift {
        atom_id: a.id,
        nucleus: "13C".to_string(),
        shift_ppm: round2(shift),
        uncertainty_ppm: round2(unc),
        h_count: a.h_count,
        multiplicity_hint: mult_c13,
        environment: env,
        equivalent_group: a.equiv_group,
    }
}

fn predict_c13_carbonyl(g: &MolGraph, idx: usize) -> (f64, f64, String) {
    let a = &g.atoms[idx];
    let others: Vec<usize> = g.adj[idx]
        .iter()
        .filter(|e| !(e.order.is_double() && g.atoms[e.to].element == "O"))
        .map(|e| e.to)
        .collect();

    // Formamide / formate / formic acid / aldehyde C(=O)H.
    if a.h_count >= 1 {
        if others.iter().any(|&u| g.atoms[u].element == "N") {
            return (162.5, 3.0, "Formamide C=O".to_string());
        }
        if let Some(&o_idx) = others.iter().find(|&&u| g.atoms[u].element == "O") {
            let o_has_r = g.adj[o_idx].iter().any(|e| e.to != idx);
            return if o_has_r {
                (161.5, 3.0, "Formate ester C=O".to_string())
            } else {
                (166.0, 3.0, "Formic acid C=O".to_string())
            };
        }
        let is_aryl = others.iter().any(|&u| g.atoms[u].is_aromatic);
        let is_conj = others.iter().any(|&u| g.atoms[u].hybridization == Hybridization::Sp2);
        return if is_aryl {
            (192.4, 3.0, "Aromatic aldehyde C=O".to_string())
        } else if is_conj {
            (194.0, 3.5, "Conjugated aldehyde C=O".to_string())
        } else {
            (200.0, 3.0, "Aldehyde C=O".to_string())
        };
    }

    let o_count = others.iter().filter(|&&u| g.atoms[u].element == "O").count();
    let n_count = others.iter().filter(|&&u| g.atoms[u].element == "N").count();
    let has_hal = others
        .iter()
        .any(|&u| matches!(g.atoms[u].element.as_str(), "Cl" | "Br" | "F"));
    let has_aryl_c = others
        .iter()
        .any(|&u| g.atoms[u].element == "C" && g.atoms[u].is_aromatic);

    if o_count >= 2 || n_count >= 2 || (o_count >= 1 && n_count >= 1) {
        return (156.5, 4.0, "Carbonate/Urea/Carbamate C=O".to_string());
    }
    if let Some(&o_idx) = others.iter().find(|&&u| g.atoms[u].element == "O") {
        let o_has_r = g.adj[o_idx].iter().any(|e| e.to != idx);
        if !o_has_r {
            // Carboxylic acid or carboxylate.
            if g.atoms[o_idx].formal_charge < 0 && g.atoms[o_idx].h_count == 0 {
                let s = if has_aryl_c { 175.0 } else { 181.5 };
                return (s, 3.5, "Carboxylate C=O".to_string());
            }
            let s = if has_aryl_c {
                171.5
            } else {
                // Branched α-CH carboxylic acid (e.g. ibuprofen) shifts ~180 ppm; primary ~177.5.
                let alpha_branched = others.iter().any(|&u| {
                    g.atoms[u].element == "C" && g.adj[u].len() >= 3
                });
                if alpha_branched { 179.5 } else { 177.5 }
            };
            return (s, 3.0, "Carboxylic acid C=O".to_string());
        }
        // Ester.
        let s = if has_aryl_c { 167.0 } else { 170.5 };
        return (s, 3.0, "Ester C=O".to_string());
    }
    if n_count >= 1 {
        let s = if has_aryl_c { 168.5 } else { 172.0 };
        return (s, 3.5, "Amide C=O".to_string());
    }
    if has_hal {
        return (170.0, 4.0, "Acyl halide C=O".to_string());
    }

    // Ketone.
    let n_aryl = others.iter().filter(|&&u| g.atoms[u].is_aromatic).count();
    let is_conj = others.iter().any(|&u| g.atoms[u].hybridization == Hybridization::Sp2);
    let shift = if n_aryl >= 2 {
        196.5
    } else if n_aryl == 1 || is_conj {
        198.0
    } else if a.smallest_ring == Some(5) {
        218.0
    } else if a.smallest_ring == Some(6) {
        211.0
    } else {
        206.5
    };
    (shift, 3.5, "Ketone C=O".to_string())
}

fn predict_c13_sp(g: &MolGraph, idx: usize) -> (f64, f64, String) {
    if let Some(te) = g.adj[idx].iter().find(|e| e.order == PredictBondOrder::Triple) {
        if g.atoms[te.to].element == "N" {
            return (118.5, 3.0, "Nitrile CN".to_string());
        }
        let has_aryl = g.adj[idx].iter().any(|e| g.atoms[e.to].is_aromatic)
            || g.adj[te.to].iter().any(|e| g.atoms[e.to].is_aromatic);
        if g.atoms[idx].h_count > 0 {
            let s = if has_aryl { 77.2 } else { 69.5 };
            return (s, 3.5, "Terminal alkyne CH".to_string());
        }
        let s = if has_aryl { 83.5 } else { 81.0 };
        return (s, 3.5, "Internal alkyne C".to_string());
    }
    // Allene central carbon =C=.
    (205.0, 6.0, "Allene C".to_string())
}

fn predict_c13_alkene(g: &MolGraph, idx: usize) -> (f64, f64, String) {
    let mut shift = 123.3;
    if let Some(dbl) = g.adj[idx]
        .iter()
        .find(|e| e.order.is_double() && g.atoms[e.to].element == "C")
    {
        let partner = dbl.to;
        let stereo = dbl.order.alkene_stereo();
        let mut here_subs = 0usize;
        let mut there_subs = 0usize;
        for &e in &g.adj[idx] {
            if e.to != partner {
                here_subs += 1;
                let sub = g.classify_substituent(idx, e.to);
                shift += c13_alkene_increments(sub).0;
            }
        }
        for &e in &g.adj[partner] {
            if e.to != idx {
                there_subs += 1;
                let sub = g.classify_substituent(partner, e.to);
                shift += c13_alkene_increments(sub).1;
            }
        }
        if let Some(st) = stereo
            && here_subs >= 1
            && there_subs >= 1
        {
            // Pretsch (Z)-alkene cis-steric compression (~-1.2 ppm relative to (E)-alkene).
            shift += if st.is_trans_configuration() { 0.6 } else { -0.8 };
            return (
                shift,
                4.0,
                format!("Alkene C=C ({})", st.iupac_label()),
            );
        }
        return (shift, 4.5, "Alkene C=C".to_string());
    }
    // Imine C=N or other sp2 carbon.
    (160.0, 6.0, "Imine/Sp2 C".to_string())
}

fn predict_c13_aromatic_6(
    g: &MolGraph,
    idx: usize,
    ring: &[usize; 6],
    pos: usize,
) -> (f64, f64, String) {
    let mut shift = 128.5;
    let mut ring_n_dists: Vec<usize> = Vec::new();
    let mut ipso_sub: Option<SubstituentKind> = None;
    let mut nearest_sub: Option<(usize, SubstituentKind)> = None;

    for (j, &u) in ring.iter().enumerate() {
        if g.atoms[u].element == "N" {
            let d = ring_distance_6(pos, j);
            ring_n_dists.push(d);
            shift += match d {
                1 => 21.3,
                2 => -4.7,
                3 => 7.4,
                _ => 0.0,
            };
        }
    }

    let fused_5 = g.fused_5_ring_for_6(ring);
    if let Some(r5) = fused_5 {
        let mut fusion_positions: Vec<usize> = Vec::new();
        for (j, &u) in ring.iter().enumerate() {
            if r5.contains(&u) {
                fusion_positions.push(j);
            }
        }
        let c7a_pos = fusion_positions.iter().copied().find(|&fp| {
            let u = ring[fp];
            g.adj[u].iter().any(|e| r5.contains(&e.to) && g.atoms[e.to].element != "C")
        });
        if let Some(fp_n) = c7a_pos {
            let d_to_c7a = ring_distance_6(pos, fp_n);
            let d_to_c3a = fusion_positions
                .iter()
                .find(|&&p| p != fp_n)
                .map_or(2, |&p| ring_distance_6(pos, p));
            shift = match (d_to_c3a, d_to_c7a) {
                (0, _) => 127.9,
                (_, 0) => 135.9,
                (1, _) => 120.7,
                (_, 1) => 111.1,
                (2, 3) => 119.8,
                _ => 122.0,
            };
        }
    }

    for (j, &u) in ring.iter().enumerate() {
        for &e in &g.adj[u] {
            if ring.contains(&e.to) {
                continue;
            }
            if fused_5.is_some_and(|r5| r5.contains(&e.to)) {
                continue;
            }
            let d = ring_distance_6(pos, j);
            let sub = g.classify_substituent(u, e.to);
            let (ip, o, m, p) = c13_aryl_increments(sub);
            shift += match d {
                0 => {
                    ipso_sub = Some(sub);
                    ip
                }
                1 => o,
                2 => m,
                _ => p,
            };
            if d > 0 && nearest_sub.is_none_or(|(best_d, _)| d < best_d) {
                nearest_sub = Some((d, sub));
            }
        }
    }

    let env = if let Some(&nd) = ring_n_dists.iter().min() {
        let lbl = match nd {
            1 => "α",
            2 => "β",
            _ => "γ",
        };
        format!("Pyridine {lbl}-C")
    } else if let Some(sub) = ipso_sub {
        format!("Aromatic C-{}", sub.short_label())
    } else if fused_5.is_some() {
        "Indole/Benzofused aromatic C".to_string()
    } else if let Some((d, sub)) = nearest_sub {
        let rel = match d {
            1 => "ortho",
            2 => "meta",
            _ => "para",
        };
        format!("Aromatic CH ({rel} to {})", sub.short_label())
    } else {
        "Aromatic CH".to_string()
    };

    let _ = idx;
    (shift, 2.5, env)
}

fn predict_c13_aromatic_5(
    g: &MolGraph,
    idx: usize,
    ring: &[usize; 5],
    pos: usize,
) -> (f64, f64, String) {
    let n_count = ring.iter().filter(|&&u| g.atoms[u].element == "N").count();
    let has_o = ring.iter().any(|&u| g.atoms[u].element == "O");
    let has_s = ring.iter().any(|&u| g.atoms[u].element == "S");
    let is_fused = g
        .arom_rings_6
        .iter()
        .any(|r6| ring.iter().filter(|u| r6.contains(u)).count() == 2);

    let hetero_positions: Vec<usize> = ring
        .iter()
        .enumerate()
        .filter(|&(_, &u)| g.atoms[u].element != "C")
        .map(|(j, _)| j)
        .collect();
    let min_hetero_dist = hetero_positions
        .iter()
        .map(|&hp| ring_distance_5(pos, hp))
        .min()
        .unwrap_or(2);
    let between_two_n = n_count >= 2
        && hetero_positions
            .iter()
            .filter(|&&hp| ring_distance_5(pos, hp) == 1)
            .count()
            >= 2;

    let (mut shift, name) = if n_count >= 2 {
        if between_two_n {
            (135.4, "Imidazole C2")
        } else {
            (121.9, "Imidazole C4/C5")
        }
    } else if has_o {
        if min_hetero_dist == 1 {
            (142.8, "Furan α-C")
        } else {
            (109.6, "Furan β-C")
        }
    } else if has_s {
        if min_hetero_dist == 1 {
            (125.1, "Thiophene α-C")
        } else {
            (126.9, "Thiophene β-C")
        }
    } else if is_fused {
        if min_hetero_dist == 1 {
            (124.5, "Indole C2")
        } else {
            (102.5, "Indole C3")
        }
    } else if min_hetero_dist == 1 {
        (118.2, "Pyrrole α-C")
    } else {
        (107.6, "Pyrrole β-C")
    };

    for (j, &u) in ring.iter().enumerate() {
        for &e in &g.adj[u] {
            if ring.contains(&e.to) || g.arom_rings_6.iter().any(|r6| r6.contains(&e.to)) {
                continue;
            }
            let d = ring_distance_5(pos, j);
            let sub = g.classify_substituent(u, e.to);
            let (ip, o, m, _) = c13_aryl_increments(sub);
            shift += match d {
                0 => ip,
                1 => o,
                _ => m,
            };
        }
    }

    let _ = idx;
    (shift, 3.0, name.to_string())
}

fn predict_c13_aliphatic(g: &MolGraph, idx: usize) -> (f64, f64, String) {
    let a = &g.atoms[idx];

    // Special polyhalogenated and ortho-ester carbon cases (strong non-additive geminal
    // heavy-atom spin-orbit and anomeric interactions).
    let f_cnt = g.adj[idx].iter().filter(|e| g.atoms[e.to].element == "F").count();
    let cl_cnt = g.adj[idx].iter().filter(|e| g.atoms[e.to].element == "Cl").count();
    let br_cnt = g.adj[idx].iter().filter(|e| g.atoms[e.to].element == "Br").count();
    let i_cnt = g.adj[idx].iter().filter(|e| g.atoms[e.to].element == "I").count();
    let o_cnt = g.adj[idx].iter().filter(|e| g.atoms[e.to].element == "O").count();
    if f_cnt == 4 {
        return (121.6, 3.0, "Tetrafluoromethane CF4".to_string());
    }
    if f_cnt == 3 {
        return (124.0, 3.0, "Trifluoromethyl CF3".to_string());
    }
    if cl_cnt == 4 {
        return (96.1, 2.5, "Tetrachloromethane CCl4".to_string());
    }
    if cl_cnt == 3 {
        return if a.h_count == 1 {
            (77.2, 2.5, "Chloroformyl CHCl3".to_string())
        } else {
            (96.0, 3.5, "Trichloromethyl CCl3".to_string())
        };
    }
    if br_cnt == 4 {
        return (-28.5, 3.0, "Tetrabromomethane CBr4".to_string());
    }
    if br_cnt == 3 {
        return if a.h_count == 1 {
            (9.7, 2.5, "Bromoformyl CHBr3".to_string())
        } else {
            (30.0, 4.0, "Tribromomethyl CBr3".to_string())
        };
    }
    if br_cnt == 2 {
        return if a.h_count == 2 {
            (21.5, 2.5, "Dibromomethane CH2Br2".to_string())
        } else if a.h_count == 1 {
            (35.0, 4.0, "Gem-dibromo CHBr2".to_string())
        } else {
            (50.0, 5.0, "Gem-dibromo CBr2".to_string())
        };
    }
    if i_cnt == 4 {
        return (-292.5, 5.0, "Tetraiodomethane CI4".to_string());
    }
    if i_cnt == 3 {
        return if a.h_count == 1 {
            (-139.9, 3.5, "Iodoformyl CHI3".to_string())
        } else {
            (-115.0, 5.0, "Triiodomethyl CI3".to_string())
        };
    }
    if i_cnt == 2 {
        return if a.h_count == 2 {
            (-54.0, 3.0, "Diiodomethane CH2I2".to_string())
        } else {
            (-35.0, 5.0, "Gem-diiodo CI2".to_string())
        };
    }
    if o_cnt >= 3 {
        return if a.h_count == 1 {
            (114.2, 3.0, "Orthoformate HC(OR)3".to_string())
        } else {
            (115.0, 3.5, "Orthoester C(OR)3".to_string())
        };
    }

    let mut shift = -2.3;
    let mut alpha_subs: Vec<SubstituentKind> = Vec::new();
    let mut func_alpha_count = 0usize;
    let mut sp3_c_alpha_count = 0usize;
    let mut beta_branch_count = 0usize;

    for &e in &g.adj[idx] {
        let nbr = e.to;
        let na = &g.atoms[nbr];
        if na.element == "C" && na.hybridization == Hybridization::Sp3 && !g.is_carbonyl_carbon(nbr)
        {
            sp3_c_alpha_count += 1;
            shift += 9.1;
            alpha_subs.push(g.classify_substituent(idx, nbr));

            // β-neighbors of `idx` (attached to `nbr`).
            let mut nbr_heavy_others = 0usize;
            for &be in &g.adj[nbr] {
                if be.to == idx {
                    continue;
                }
                nbr_heavy_others += 1;
                let bn = be.to;
                let ba = &g.atoms[bn];
                if ba.element == "C"
                    && ba.hybridization == Hybridization::Sp3
                    && !g.is_carbonyl_carbon(bn)
                {
                    shift += 9.4;
                    // γ-neighbors of `idx` (attached to `bn`).
                    for &ge in &g.adj[bn] {
                        if ge.to == nbr {
                            continue;
                        }
                        let gsub = g.classify_substituent(bn, ge.to);
                        shift += c13_aliphatic_increments(gsub).2;
                    }
                } else {
                    let bsub = g.classify_substituent(nbr, bn);
                    shift += c13_aliphatic_increments(bsub).1;
                }
            }
            if nbr_heavy_others >= 2 {
                beta_branch_count += 1;
            }
        } else {
            let sub = g.classify_substituent(idx, nbr);
            shift += c13_aliphatic_increments(sub).0;
            alpha_subs.push(sub);
            func_alpha_count += 1;
        }
    }

    // Lindeman-Adams steric crowding corrections for branched / multi-substituted sp3 carbons.
    let total_heavy = sp3_c_alpha_count + func_alpha_count;
    if total_heavy >= 3 {
        shift -= 3.5 * (total_heavy - 2) as f64;
    }
    if func_alpha_count >= 2 && total_heavy >= 3 {
        shift -= 2.5;
    }
    if beta_branch_count > 0 && a.h_count == 2 {
        shift -= 3.0 * beta_branch_count as f64;
    }
    if a.smallest_ring == Some(3) {
        shift -= 18.0;
    } else if a.smallest_ring == Some(4) {
        shift += ring_4_c13_strain_ppm(g, idx);
    }

    let env = describe_aliphatic_c_env(a.h_count, &alpha_subs);
    (shift, 3.0, env)
}

// ============================================================================
// Deterministic Physics Advisories (Enantiomers, SO-HALA/ZORA, Rotamers/Tautomers)
// ============================================================================

fn is_spin_orbit_heavy_element(element: &str) -> bool {
    matches!(
        element,
        "Br" | "I"
            | "At"
            | "Se"
            | "Te"
            | "Sn"
            | "Pb"
            | "Bi"
            | "Hg"
            | "Tl"
            | "Pd"
            | "Pt"
            | "Au"
            | "Ag"
            | "Rh"
            | "Ir"
            | "Ru"
            | "Os"
            | "Re"
            | "W"
            | "Mo"
            | "Cu"
            | "Ni"
            | "Co"
            | "Fe"
    )
}

fn rooted_branch_signature(g: &MolGraph, root: usize, start: usize) -> u64 {
    // 6-layer rooted walk hash starting at `start` while blocking immediate step back to `root`
    // at depth 0, distinguishing asymmetric ring paths (e.g. 2-methylcyclohexanol) while keeping
    // symmetric ring paths (e.g. 4-methylcyclohexanol, cyclohexanol) identical.
    let n = g.atoms.len();
    let mut atom_base: Vec<u64> = g
        .atoms
        .iter()
        .map(|a| {
            let mut h = 0xcbf2_9ce4_8422_2325_u64;
            for &b in a.element.as_bytes() {
                h = fnv_mix(h, u64::from(b));
            }
            h = fnv_mix(h, (a.formal_charge as i64 as u64).wrapping_add(16));
            h = fnv_mix(h, u64::from(a.h_count));
            h = fnv_mix(h, u64::from(a.is_aromatic));
            splitmix64(h)
        })
        .collect();

    fn rec_sig(
        g: &MolGraph,
        curr: usize,
        parent: usize,
        root: usize,
        depth: usize,
        base: &[u64],
    ) -> u64 {
        let mut h = base[curr];
        if depth >= 6 {
            return h;
        }
        let mut child_sigs: Vec<(u64, u64)> = Vec::new();
        for &e in &g.adj[curr] {
            if e.to == parent {
                continue;
            }
            let sub_sig = if e.to == root {
                // Returning around a ring to `root` closes the cycle at this depth.
                0xdead_beef_cafe_0000_u64 ^ (depth as u64)
            } else {
                rec_sig(g, e.to, curr, root, depth + 1, base)
            };
            child_sigs.push((e.order.canonical_tag(), sub_sig));
        }
        child_sigs.sort_unstable();
        for (tag, cs) in child_sigs {
            h = fnv_mix(h, tag);
            h = fnv_mix(h, cs);
        }
        splitmix64(h)
    }

    let _ = n;
    atom_base[root] ^= 0x5555_aaaa_5555_aaaa;
    rec_sig(g, start, root, root, 0, &atom_base)
}

fn compute_physics_advisories_from_graph(
    raw_mol: &PredictMolecule,
    g: &MolGraph,
) -> Vec<PhysicsAdvisory> {
    let mut advisories: Vec<PhysicsAdvisory> = Vec::new();

    // Count explicit D and T isotopes attached to each heavy atom ID (for isotopic stereocenters).
    let mut raw_elem_by_id: HashMap<u64, String> = HashMap::with_capacity(raw_mol.atoms.len());
    for a in &raw_mol.atoms {
        raw_elem_by_id.insert(a.id, normalize_element(&a.element));
    }
    let mut explicit_d_per_heavy: HashMap<u64, u8> = HashMap::new();
    let mut explicit_t_per_heavy: HashMap<u64, u8> = HashMap::new();
    for b in &raw_mol.bonds {
        if b.begin == b.end {
            continue;
        }
        let (Some(ea), Some(eb)) = (raw_elem_by_id.get(&b.begin), raw_elem_by_id.get(&b.end)) else {
            continue;
        };
        if ea == "D" && !matches!(eb.as_str(), "H" | "D" | "T") {
            *explicit_d_per_heavy.entry(b.end).or_insert(0) += 1;
        } else if eb == "D" && !matches!(ea.as_str(), "H" | "D" | "T") {
            *explicit_d_per_heavy.entry(b.begin).or_insert(0) += 1;
        }
        if ea == "T" && !matches!(eb.as_str(), "H" | "D" | "T") {
            *explicit_t_per_heavy.entry(b.end).or_insert(0) += 1;
        } else if eb == "T" && !matches!(ea.as_str(), "H" | "D" | "T") {
            *explicit_t_per_heavy.entry(b.begin).or_insert(0) += 1;
        }
    }

    // (i) Enantiomer indistinguishability in achiral solution NMR.
    let mut chiral_centers: Vec<u64> = Vec::new();
    for (u, a) in g.atoms.iter().enumerate() {
        if a.element != "C" || a.hybridization != Hybridization::Sp3 {
            continue;
        }
        let n_h = a.h_count;
        let n_d = explicit_d_per_heavy.get(&a.id).copied().unwrap_or(0);
        let n_t = explicit_t_per_heavy.get(&a.id).copied().unwrap_or(0);
        let n_heavy = g.adj[u].len();
        if n_heavy + usize::from(n_h) + usize::from(n_d) + usize::from(n_t) != 4 {
            continue;
        }
        if n_h >= 2 || n_d >= 2 || n_t >= 2 {
            continue;
        }
        let mut branch_sigs: Vec<u64> = Vec::with_capacity(4);
        if n_h == 1 {
            branch_sigs.push(0x1111_0001);
        }
        if n_d == 1 {
            branch_sigs.push(0x1111_0002);
        }
        if n_t == 1 {
            branch_sigs.push(0x1111_0003);
        }
        for &e in &g.adj[u] {
            branch_sigs.push(rooted_branch_signature(g, u, e.to));
        }
        branch_sigs.sort_unstable();
        branch_sigs.dedup();
        if branch_sigs.len() == 4 {
            chiral_centers.push(a.id);
        }
    }
    chiral_centers.sort_unstable();
    if !chiral_centers.is_empty() {
        advisories.push(PhysicsAdvisory {
            kind: PhysicsAdvisoryKind::EnantiomerIndistinguishability,
            code: "achiral_enantiomer_indistinguishability".to_string(),
            affected_atom_ids: chiral_centers.clone(),
            estimated_error_ppm: None,
            message: format!(
                "Structure contains {} tetrahedral stereocenter(s) ({:?}): global (R)/(S) enantiomers produce identical spectra in achiral solution NMR and require a chiral solvating agent, Mosher ester, or VCD/chiral HPLC for absolute configuration.",
                chiral_centers.len(),
                chiral_centers
            ),
        });
    }

    // (ii) Heavy-atom relativistic spin-orbit (`SO-HALA` / `ZORA`) 13C errors (`C-Br`, `C-I`, `Pd-C`/heavy-metal).
    let mut so_atoms: Vec<u64> = Vec::new();
    let mut so_labels: Vec<String> = Vec::new();
    for (u, a) in g.atoms.iter().enumerate() {
        if a.element != "C" {
            continue;
        }
        for &e in &g.adj[u] {
            let nbr = &g.atoms[e.to];
            if is_spin_orbit_heavy_element(&nbr.element) {
                so_atoms.push(a.id);
                so_atoms.push(nbr.id);
                let bond_tag = format!("C–{}", nbr.element);
                if !so_labels.contains(&bond_tag) {
                    so_labels.push(bond_tag);
                }
            }
        }
    }
    so_atoms.sort_unstable();
    so_atoms.dedup();
    if !so_atoms.is_empty() {
        advisories.push(PhysicsAdvisory {
            kind: PhysicsAdvisoryKind::HeavyAtomSpinOrbit,
            code: "heavy_atom_spin_orbit_so_hala_zora".to_string(),
            affected_atom_ids: so_atoms,
            estimated_error_ppm: Some([10.0, 40.0]),
            message: format!(
                "Heavy-atom {} bond(s) detected: relativistic Spin-Orbit Heavy-Atom-on-Light-Atom (SO-HALA) shielding causes 10–40 ppm errors in non-relativistic GIAO-DFT and additive models; two-component relativistic ZORA-SO GIAO calculations are required for ipso 13C accuracy.",
                so_labels.join("/")
            ),
        });
    }

    // (iii-a) Amide / carbamate (`Boc` / `Cbz`) slow-exchange C(=O)-N rotamers.
    let mut rotamer_atoms: Vec<u64> = Vec::new();
    let mut has_boc_or_carbamate = false;
    for (u, a) in g.atoms.iter().enumerate() {
        if a.element != "C" {
            continue;
        }
        let has_acyl_chalcogen = g.adj[u].iter().any(|e| {
            e.order.is_double() && matches!(g.atoms[e.to].element.as_str(), "O" | "S")
        });
        if !has_acyl_chalcogen {
            continue;
        }
        let alkoxy_o: Vec<usize> = g.adj[u]
            .iter()
            .filter(|e| {
                !e.order.is_double()
                    && g.atoms[e.to].element == "O"
                    && g.adj[e.to].iter().any(|oe| oe.to != u)
            })
            .map(|e| e.to)
            .collect();

        for &e in &g.adj[u] {
            if e.order.is_double() || g.atoms[e.to].element != "N" {
                continue;
            }
            let n_idx = e.to;
            // N-substituted secondary or tertiary amide / carbamate (`N` bonded to >=1 non-acyl carbon/hetero).
            let n_substituents: Vec<usize> = g.adj[n_idx]
                .iter()
                .filter(|ne| ne.to != u)
                .map(|ne| ne.to)
                .collect();
            if !n_substituents.is_empty() && !g.atoms[n_idx].is_aromatic {
                if !alkoxy_o.is_empty() {
                    has_boc_or_carbamate = true;
                }
                rotamer_atoms.push(a.id);
                rotamer_atoms.push(g.atoms[n_idx].id);
            }
        }
    }
    rotamer_atoms.sort_unstable();
    rotamer_atoms.dedup();
    if !rotamer_atoms.is_empty() {
        let motif = if has_boc_or_carbamate {
            "Carbamate / N-Boc / amide C(=O)–N"
        } else {
            "Amide C(=O)–N"
        };
        advisories.push(PhysicsAdvisory {
            kind: PhysicsAdvisoryKind::SlowExchangeRotamer,
            code: "amide_boc_slow_exchange_rotamers".to_string(),
            affected_atom_ids: rotamer_atoms,
            estimated_error_ppm: None,
            message: format!(
                "{motif} motif detected: hindered C–N rotation (ΔG‡ ≈ 15–21 kcal/mol) frequently produces room-temperature peak broadening or doubled s-cis/s-trans rotamer resonances in 1H/13C NMR (coalescence verifiable via VT-NMR at 60–100 °C in DMSO-d6)."
            ),
        });
    }

    // (iii-b) Prototropic tautomerism (annular azole NH, pyridone/hydroxypyridine, 1,3-dicarbonyl/enol, amidine/guanidine).
    let mut tautomer_atoms: Vec<u64> = Vec::new();
    // 1. 5-membered aromatic azoles containing both `NH` and unprotonated pyridine-like `N` (imidazole, pyrazole, triazole).
    for r5 in &g.arom_rings_5 {
        let nh_nodes: Vec<usize> = r5
            .iter()
            .copied()
            .filter(|&u| g.atoms[u].element == "N" && g.atoms[u].h_count >= 1)
            .collect();
        let bare_n_nodes: Vec<usize> = r5
            .iter()
            .copied()
            .filter(|&u| {
                g.atoms[u].element == "N"
                    && g.atoms[u].h_count == 0
                    && g.atoms[u].formal_charge == 0
                    && g.adj[u].len() == 2
            })
            .collect();
        if !nh_nodes.is_empty() && !bare_n_nodes.is_empty() {
            for u in nh_nodes.into_iter().chain(bare_n_nodes) {
                tautomer_atoms.push(g.atoms[u].id);
            }
        }
    }
    // 2. 2-/4-Hydroxypyridine <-> pyridone (`OH` ortho or para to ring `N` in aromatic 6-ring).
    for r6 in &g.arom_rings_6 {
        let ring_ns: Vec<usize> = (0..6).filter(|&i| g.atoms[r6[i]].element == "N").collect();
        if ring_ns.is_empty() {
            continue;
        }
        for (pos, &u) in r6.iter().enumerate() {
            if g.atoms[u].element != "C" {
                continue;
            }
            let has_exo_oh = g.adj[u].iter().any(|e| {
                !r6.contains(&e.to) && g.atoms[e.to].element == "O" && g.atoms[e.to].h_count >= 1
            });
            if has_exo_oh && ring_ns.iter().any(|&np| matches!(ring_distance_6(pos, np), 1 | 3)) {
                tautomer_atoms.push(g.atoms[u].id);
                for &np in &ring_ns {
                    tautomer_atoms.push(g.atoms[r6[np]].id);
                }
            }
        }
    }
    // 3. Enols (`C(OH)=C`) and enolizable 1,3-dicarbonyls (`C(=O)-CH_n-C(=O)` with n >= 1).
    for (u, a) in g.atoms.iter().enumerate() {
        if a.element != "C" {
            continue;
        }
        if !a.is_aromatic
            && a.hybridization == Hybridization::Sp2
            && !g.is_carbonyl_carbon(u)
            && g.adj[u].iter().any(|e| e.order.is_double() && g.atoms[e.to].element == "C")
            && g.adj[u]
                .iter()
                .any(|e| !e.order.is_double() && g.atoms[e.to].element == "O" && g.atoms[e.to].h_count >= 1)
        {
            tautomer_atoms.push(a.id);
        }
        if a.hybridization == Hybridization::Sp3 && a.h_count >= 1 {
            let carbonyl_nbrs: Vec<usize> = g.adj[u]
                .iter()
                .filter(|e| g.is_carbonyl_carbon(e.to))
                .map(|e| e.to)
                .collect();
            if carbonyl_nbrs.len() >= 2 {
                tautomer_atoms.push(a.id);
                for c_idx in carbonyl_nbrs {
                    tautomer_atoms.push(g.atoms[c_idx].id);
                }
            }
        }
    }
    tautomer_atoms.sort_unstable();
    tautomer_atoms.dedup();
    if !tautomer_atoms.is_empty() {
        advisories.push(PhysicsAdvisory {
            kind: PhysicsAdvisoryKind::PrototropicTautomer,
            code: "prototropic_tautomer_equilibrium".to_string(),
            affected_atom_ids: tautomer_atoms,
            estimated_error_ppm: None,
            message: "Prototropic tautomeric motif (keto–enol, annular azole NH, or hydroxyheterocycle/lactam) detected: experimental spectra may display solvent-dependent tautomer mixtures or fast-exchange population-averaged chemical shifts.".to_string(),
        });
    }

    advisories
}

// ============================================================================
// First-Order Multiplicity & Environment Descriptions
// ============================================================================

fn estimate_aliphatic_multiplicity(g: &MolGraph, idx: usize) -> String {
    let my_group = g.atoms[idx].equiv_group;
    let mut group_counts: Vec<u8> = Vec::new();
    for &e in &g.adj[idx] {
        let na = &g.atoms[e.to];
        // Exchangeable O-H / N-H / S-H do not normally split C-H in routine 1H NMR.
        if na.element != "C" || na.h_count == 0 || na.equiv_group == my_group {
            continue;
        }
        if matches!(na.hybridization, Hybridization::Sp3 | Hybridization::Sp2) {
            group_counts.push(na.h_count);
        }
    }
    if group_counts.is_empty() {
        return "s".to_string();
    }
    let total_n: usize = group_counts.iter().map(|&c| usize::from(c)).sum();
    match total_n {
        0 => "s".to_string(),
        1 => "d".to_string(),
        2 => {
            if group_counts.len() == 2 && group_counts[0] == 1 && group_counts[1] == 1 {
                "dd".to_string()
            } else {
                "t".to_string()
            }
        }
        3 => "q".to_string(),
        _ => "m".to_string(),
    }
}

fn estimate_alkene_multiplicity(g: &MolGraph, idx: usize, partner: usize) -> String {
    let mut n_vicinal = 0usize;
    if g.atoms[partner].equiv_group != g.atoms[idx].equiv_group {
        n_vicinal += usize::from(g.atoms[partner].h_count);
    }
    for &e in &g.adj[idx] {
        if e.to == partner {
            continue;
        }
        let na = &g.atoms[e.to];
        if na.element == "C" && na.hybridization == Hybridization::Sp3 {
            n_vicinal += usize::from(na.h_count);
        }
    }
    match n_vicinal {
        0 => "s".to_string(),
        1 => "d".to_string(),
        2 => "dd".to_string(),
        _ => "m".to_string(),
    }
}

fn estimate_aryl_6_multiplicity(
    g: &MolGraph,
    ring: &[usize; 6],
    pos: usize,
    sub_positions: &[usize],
) -> String {
    // Mono-substituted phenyl ring typically appears as an overlapping multiplet `m`.
    let has_ring_n = ring.iter().any(|&u| g.atoms[u].element == "N");
    if !has_ring_n && sub_positions.len() == 1 {
        return "m".to_string();
    }
    // Para-disubstituted benzene (AA'BB' / AA'XX') gives clean apparent doublets (J ~ 8.5 Hz).
    if !has_ring_n
        && sub_positions.len() == 2
        && ring_distance_6(sub_positions[0], sub_positions[1]) == 3
    {
        return "d".to_string();
    }

    let ortho_h = [ring[(pos + 5) % 6], ring[(pos + 1) % 6]]
        .iter()
        .filter(|&&u| g.atoms[u].element == "C" && g.atoms[u].h_count > 0)
        .count();
    let meta_h = [ring[(pos + 4) % 6], ring[(pos + 2) % 6]]
        .iter()
        .filter(|&&u| g.atoms[u].element == "C" && g.atoms[u].h_count > 0)
        .count();

    match ortho_h {
        0 => "s".to_string(),
        1 => {
            if meta_h >= 1 && !has_ring_n && sub_positions.len() >= 2 {
                "dd".to_string()
            } else {
                "d".to_string()
            }
        }
        _ => "t".to_string(),
    }
}

fn describe_aliphatic_h_env(h_count: u8, alpha_subs: &[SubstituentKind]) -> String {
    let grp = match h_count {
        3 => "CH3",
        2 => "CH2",
        _ => "CH",
    };
    if h_count == 3
        && alpha_subs
            .iter()
            .any(|&s| matches!(s, SubstituentKind::Aryloxy | SubstituentKind::Alkoxy))
    {
        return "Methoxy OCH3".to_string();
    }
    if alpha_subs.contains(&SubstituentKind::Aryl) {
        return format!("Benzylic {grp}");
    }
    if let Some(&func) = alpha_subs.iter().find(|s| !s.is_plain_alkyl() && **s != SubstituentKind::Other)
    {
        return format!("Aliphatic {grp} (α to {})", func.short_label());
    }
    format!("Aliphatic {grp}")
}

fn describe_aliphatic_c_env(h_count: u8, alpha_subs: &[SubstituentKind]) -> String {
    let grp = match h_count {
        0 => "C",
        1 => "CH",
        2 => "CH2",
        _ => "CH3",
    };
    if h_count == 3
        && alpha_subs
            .iter()
            .any(|&s| matches!(s, SubstituentKind::Aryloxy | SubstituentKind::Alkoxy))
    {
        return "Methoxy OCH3".to_string();
    }
    if alpha_subs.contains(&SubstituentKind::Aryl) {
        return format!("Benzylic {grp}");
    }
    if let Some(&func) = alpha_subs.iter().find(|s| !s.is_plain_alkyl() && **s != SubstituentKind::Other)
    {
        return format!("Aliphatic {grp} (α to {})", func.short_label());
    }
    format!("Aliphatic {grp}")
}

#[inline]
fn ring_distance_6(a: usize, b: usize) -> usize {
    let d = a.abs_diff(b);
    d.min(6 - d)
}

#[inline]
fn ring_distance_5(a: usize, b: usize) -> usize {
    let d = a.abs_diff(b);
    d.min(5 - d)
}

#[inline]
fn round2(v: f64) -> f64 {
    (v * 100.0).round() / 100.0
}

#[inline]
fn round3(v: f64) -> f64 {
    (v * 1000.0).round() / 1000.0
}

// ============================================================================
// Optimal O(N³) Hungarian (Kuhn-Munkres) Auto-Assignment Engine
// ============================================================================

#[derive(Clone, Debug)]
struct CandidateSignal {
    atom_ids: Vec<u64>,
    shift_ppm: f64,
    h_count: u8,
    multiplicity_hint: String,
    environment: String,
}

fn is_c13_nucleus(nucleus: &str) -> bool {
    let n = nucleus.trim().trim_matches(['<', '>', '^']).to_ascii_lowercase();
    n == "c" || n.contains("13c") || n.contains("c13")
}

fn is_h1_nucleus(nucleus: &str) -> bool {
    let n = nucleus.trim().trim_matches(['<', '>', '^']).to_ascii_lowercase();
    n == "h"
        || n == "1h"
        || n == "h1"
        || n == "proton"
        || n.starts_with("1h ")
        || n.starts_with("1h-")
}

fn is_multiplet_inverted_ch2(m: &Multiplet1D) -> bool {
    let mult_low = m.multiplicity.to_ascii_lowercase();
    m.raw_area < 0.0 || mult_low.contains("inv") || mult_low.contains("neg")
}

fn normalize_mult_token(raw: &str) -> String {
    raw.trim()
        .to_ascii_lowercase()
        .replace("(neg)", "")
        .replace("(inv)", "")
        .trim()
        .to_string()
}

fn multiplicity_penalty(exp_mult: &str, pred_mult: &str) -> (f64, bool) {
    let e = normalize_mult_token(exp_mult);
    let p = normalize_mult_token(pred_mult);
    if e.is_empty() || p.is_empty() {
        return (0.05, false);
    }
    if e == p {
        return (0.0, true);
    }
    if e == "m" || p == "m" {
        return (0.05, false);
    }
    if (p == "br s" && e == "s") || (e == "br s" && p == "s") {
        return (0.02, true);
    }
    if (p == "dd" && matches!(e.as_str(), "d" | "t" | "dd" | "dt"))
        || (e == "dd" && matches!(p.as_str(), "d" | "t" | "dd" | "dt"))
    {
        return (0.06, false);
    }
    (0.25, false)
}

fn build_c13_candidates(
    carbon_shifts: &[PredictedShift],
    is_dept135: bool,
) -> Vec<CandidateSignal> {
    let mut grouped: BTreeMap<u32, Vec<&PredictedShift>> = BTreeMap::new();
    let mut ungrouped: Vec<&PredictedShift> = Vec::new();

    for c in carbon_shifts {
        if is_dept135 && c.h_count == 0 {
            // Quaternary carbons do not appear in DEPT-135 spectra.
            continue;
        }
        if c.equivalent_group == 0 {
            ungrouped.push(c);
        } else {
            grouped.entry(c.equivalent_group).or_default().push(c);
        }
    }

    let mut out: Vec<CandidateSignal> = Vec::with_capacity(grouped.len() + ungrouped.len());
    for members in grouped.values() {
        let mut atom_ids: Vec<u64> = members.iter().map(|m| m.atom_id).collect();
        atom_ids.sort_unstable();
        let avg_shift = members.iter().map(|m| m.shift_ppm).sum::<f64>() / members.len() as f64;
        let first = members[0];
        out.push(CandidateSignal {
            atom_ids,
            shift_ppm: avg_shift,
            h_count: first.h_count,
            multiplicity_hint: first.multiplicity_hint.clone(),
            environment: first.environment.clone(),
        });
    }
    for c in ungrouped {
        out.push(CandidateSignal {
            atom_ids: vec![c.atom_id],
            shift_ppm: c.shift_ppm,
            h_count: c.h_count,
            multiplicity_hint: c.multiplicity_hint.clone(),
            environment: c.environment.clone(),
        });
    }

    out.sort_by(|a, b| b.shift_ppm.total_cmp(&a.shift_ppm));
    out
}

/// Solve the rectangular minimum-cost linear assignment problem using the exact O(N³)
/// Hungarian (Kuhn-Munkres) algorithm.
///
/// Given an `n_rows × n_cols` finite cost matrix, returns a vector of `(row, col)` pairs
/// of length `min(n_rows, n_cols)` minimizing total assignment cost.
fn solve_hungarian(costs: &[Vec<f64>]) -> Vec<(usize, usize)> {
    let n_rows = costs.len();
    if n_rows == 0 {
        return Vec::new();
    }
    let n_cols = costs[0].len();
    if n_cols == 0 {
        return Vec::new();
    }

    let n = n_rows.max(n_cols);
    // 1-indexed square matrix padded with 0.0 dummy rows or columns.
    // Because every padded row/column has constant 0.0 across all columns/rows, any complete
    // assignment pays 0.0 on the dummy slots and strictly minimizes the sum of real matches.
    let mut a = vec![vec![0.0_f64; n + 1]; n + 1];
    for (r, row) in costs.iter().enumerate() {
        for (c, &val) in row.iter().enumerate() {
            a[r + 1][c + 1] = if val.is_finite() { val } else { 1e6 };
        }
    }

    let mut u = vec![0.0_f64; n + 1];
    let mut v = vec![0.0_f64; n + 1];
    let mut p = vec![0usize; n + 1];
    let mut way = vec![0usize; n + 1];

    for i in 1..=n {
        p[0] = i;
        let mut j0 = 0usize;
        let mut minv = vec![f64::INFINITY; n + 1];
        let mut used = vec![false; n + 1];

        loop {
            used[j0] = true;
            let i0 = p[j0];
            let mut delta = f64::INFINITY;
            let mut j1 = 0usize;

            for j in 1..=n {
                if !used[j] {
                    let cur = a[i0][j] - u[i0] - v[j];
                    if cur < minv[j] {
                        minv[j] = cur;
                        way[j] = j0;
                    }
                    if minv[j] < delta {
                        delta = minv[j];
                        j1 = j;
                    }
                }
            }

            for j in 0..=n {
                if used[j] {
                    u[p[j]] += delta;
                    v[j] -= delta;
                } else {
                    minv[j] -= delta;
                }
            }

            j0 = j1;
            if p[j0] == 0 {
                break;
            }
        }

        loop {
            let j1 = way[j0];
            p[j0] = p[j1];
            j0 = j1;
            if j0 == 0 {
                break;
            }
        }
    }

    let mut result: Vec<(usize, usize)> = Vec::with_capacity(n_rows.min(n_cols));
    for (col_1, &row_1) in p.iter().enumerate().skip(1) {
        if row_1 >= 1 && row_1 <= n_rows && col_1 <= n_cols {
            result.push((row_1 - 1, col_1 - 1));
        }
    }
    result.sort_by_key(|&(r, _)| r);
    result
}

/// Optimally match experimental [`Multiplet1D`] peaks against offline predicted signals
/// (`grouped_proton_signals` for `1H`; symmetry-grouped `carbon_shifts` for `13C`, excluding
/// quaternary carbons when `is_dept135 == true`).
///
/// Uses the exact O(N³) Hungarian (Kuhn-Munkres) algorithm over a composite cost combining:
/// 1. Normalized chemical shift distance (`|δ_exp - δ_pred| / scale`)
/// 2. For `1H`: integral compatibility penalty + multiplicity compatibility bonus
/// 3. For `13C` DEPT-135: heavy `+50.0` penalty whenever experimental `CH2` (inverted) vs
///    `CH/CH3` (positive) polarity contradicts predicted `h_count`
#[must_use]
pub fn auto_assign_multiplets(
    prediction: &NmrPredictionReport,
    multiplets: &[Multiplet1D],
    nucleus: &str,
    is_dept135: bool,
) -> Vec<AutoAssignSuggestion> {
    if multiplets.is_empty() {
        return Vec::new();
    }

    let is_c13 = is_c13_nucleus(nucleus);
    let is_h1 = !is_c13 && is_h1_nucleus(nucleus);
    if !is_c13 && !is_h1 {
        return Vec::new();
    }
    if is_dept135 && !is_c13 {
        return Vec::new();
    }
    let candidates: Vec<CandidateSignal> = if is_c13 {
        build_c13_candidates(&prediction.carbon_shifts, is_dept135)
    } else {
        prediction
            .grouped_proton_signals
            .iter()
            .map(|g| CandidateSignal {
                atom_ids: g.atom_ids.clone(),
                shift_ppm: g.shift_ppm,
                h_count: g.total_h,
                multiplicity_hint: g.multiplicity_hint.clone(),
                environment: g.environment.clone(),
            })
            .collect()
    };

    if candidates.is_empty() {
        return Vec::new();
    }

    let (scale, max_delta) = if is_c13 { (6.0_f64, 25.0_f64) } else { (0.6_f64, 2.5_f64) };
    const INELIGIBLE_COST: f64 = 1_000.0;

    let mut cost_matrix: Vec<Vec<f64>> = vec![vec![INELIGIBLE_COST; candidates.len()]; multiplets.len()];

    for (i, m) in multiplets.iter().enumerate() {
        if !m.ppm_center.is_finite() {
            continue;
        }
        let exp_is_ch2 = is_multiplet_inverted_ch2(m);

        for (j, cand) in candidates.iter().enumerate() {
            if !cand.shift_ppm.is_finite() {
                continue;
            }
            let abs_delta = (m.ppm_center - cand.shift_ppm).abs();
            if abs_delta > max_delta {
                cost_matrix[i][j] = INELIGIBLE_COST;
                continue;
            }

            let mut cost = abs_delta / scale;

            if is_c13 {
                if is_dept135 {
                    let pred_is_ch2 = cand.h_count == 2;
                    if exp_is_ch2 != pred_is_ch2 {
                        cost += 50.0;
                    }
                }
            } else {
                if let Some(exp_h) = m.normalized_h
                    && exp_h.is_finite()
                    && exp_h > 0.0
                {
                    cost += (exp_h - f64::from(cand.h_count)).abs() * 0.45;
                }
                let (m_pen, _) = multiplicity_penalty(&m.multiplicity, &cand.multiplicity_hint);
                cost += m_pen;
            }

            cost_matrix[i][j] = cost;
        }
    }

    let pairs = solve_hungarian(&cost_matrix);
    let mut suggestions: Vec<AutoAssignSuggestion> = Vec::with_capacity(pairs.len());

    for (i, j) in pairs {
        let m = &multiplets[i];
        let cand = &candidates[j];
        if !m.ppm_center.is_finite() || !cand.shift_ppm.is_finite() {
            continue;
        }
        let signed_delta = m.ppm_center - cand.shift_ppm;
        let abs_delta = signed_delta.abs();
        if abs_delta > max_delta {
            continue;
        }

        let exp_is_ch2 = is_multiplet_inverted_ch2(m);
        let pred_is_ch2 = cand.h_count == 2;
        if is_c13 && is_dept135 && exp_is_ch2 != pred_is_ch2 {
            // Reject forced DEPT-135 polarity contradictions.
            continue;
        }

        let shift_score = (-(abs_delta / (1.35 * scale)).powi(2)).exp();
        let mut confidence = shift_score;
        let mut notes: Vec<String> = vec![format!("Δδ = {abs_delta:.2} ppm")];

        if is_c13 {
            if is_dept135 {
                let pol_tag = if pred_is_ch2 {
                    "DEPT-135 CH2 inverted polarity match"
                } else {
                    "DEPT-135 CH/CH3 positive polarity match"
                };
                notes.push(pol_tag.to_string());
                confidence = (0.15 + 0.85 * shift_score).clamp(0.0, 1.0);
            } else {
                notes.push(format!("13C {} match", cand.multiplicity_hint));
            }
        } else {
            if let Some(exp_h) = m.normalized_h
                && exp_h.is_finite()
                && exp_h > 0.0
            {
                let int_err = (exp_h - f64::from(cand.h_count)).abs();
                if int_err <= 0.45 {
                    notes.push(format!("{}H integral match", cand.h_count));
                    confidence = (confidence * 1.05).min(1.0);
                } else {
                    notes.push(format!("integral {exp_h:.1}H vs {}H", cand.h_count));
                    confidence /= 1.0 + 0.25 * int_err;
                }
            }
            let (m_pen, exact_m) = multiplicity_penalty(&m.multiplicity, &cand.multiplicity_hint);
            if exact_m {
                notes.push(format!("multiplicity {}", cand.multiplicity_hint));
            } else if m_pen >= 0.20 {
                confidence *= 0.90;
            }
        }

        notes.push(cand.environment.clone());

        suggestions.push(AutoAssignSuggestion {
            multiplet_index: i,
            multiplet_center_ppm: m.ppm_center,
            atom_ids: cand.atom_ids.clone(),
            predicted_ppm: round3(cand.shift_ppm),
            delta_ppm: round3(signed_delta),
            confidence: round3(confidence.clamp(0.0, 1.0)),
            rationale: notes.join(", "),
        });
    }

    suggestions.sort_by_key(|s| s.multiplet_index);
    suggestions
}

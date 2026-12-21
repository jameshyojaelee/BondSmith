//! Scientific chemical structure linting (valence, formal charge, stereochemistry/wedges,
//! and 2D drawing geometry hygiene).
//!
//! All checks are non-blocking and deterministic so chemists can still draw transition states,
//! organometallic complexes, or teaching diagrams while catching accidental mistakes early.

use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::f64::consts::PI;

use serde::{Deserialize, Serialize};

use crate::ids::{AtomId, BondId};
use crate::scene::{BondOrder, BondStereo, Point2D, SceneAtom, SceneGraph};

/// Severity level for a chemical structure diagnostic.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum WarningSeverity {
    Error,
    Warning,
    Info,
}

/// Chemical / geometric category for a diagnostic.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum WarningCategory {
    Valence,
    Stereochemistry,
    Geometry,
    Sanitization,
    Aromaticity,
    Charge,
}

/// Actionable diagnostic anchored to offending atom(s) and/or bond(s) on a `SceneGraph`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StructureWarning {
    /// Stable deterministic identifier (e.g. `"valence:a_4"`, `"stereo:b_7"`).
    pub id: String,
    /// Machine-readable rule code (e.g. `"VALENCE_EXCEEDED"`, `"WEDGE_ON_SP2"`).
    pub code: String,
    pub severity: WarningSeverity,
    pub category: WarningCategory,
    /// Short plain-English headline for tooltips and Inspector rows.
    pub title: String,
    /// Scientific explanation and recommended correction.
    pub message: String,
    /// Offending atom string IDs (`"a_<n>"`).
    #[serde(default)]
    pub atom_ids: Vec<String>,
    /// Offending bond string IDs (`"b_<n>"`).
    #[serde(default)]
    pub bond_ids: Vec<String>,
    /// Scene-space centroid X (pt) for focus pan and overlay badges.
    pub x_pt: f64,
    /// Scene-space centroid Y (pt) for focus pan and overlay badges.
    pub y_pt: f64,
    /// True when a safe deterministic 1-click quick-fix is supported by the host.
    #[serde(default)]
    pub can_auto_fix: bool,
    /// Optional short label for the 1-click quick-fix button.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fix_hint: Option<String>,
}

/// Complete scientific validation report for a `SceneGraph`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct LintReport {
    #[serde(default)]
    pub warnings: Vec<StructureWarning>,
    #[serde(default)]
    pub error_count: usize,
    #[serde(default)]
    pub warning_count: usize,
    #[serde(default)]
    pub info_count: usize,
}

impl LintReport {
    pub fn from_warnings(mut warnings: Vec<StructureWarning>) -> Self {
        warnings.sort_by(|a, b| a.severity.cmp(&b.severity).then_with(|| a.id.cmp(&b.id)));
        let mut error_count = 0;
        let mut warning_count = 0;
        let mut info_count = 0;
        for w in &warnings {
            match w.severity {
                WarningSeverity::Error => error_count += 1,
                WarningSeverity::Warning => warning_count += 1,
                WarningSeverity::Info => info_count += 1,
            }
        }
        Self {
            warnings,
            error_count,
            warning_count,
            info_count,
        }
    }
}

/// Minimum Euclidean separation (pt) between two unbonded atoms before flagging overlap.
const OVERLAPPING_ATOM_THRESHOLD_PT: f64 = 3.5;

/// Minimum bond length (pt) before flagging a zero-length / collapsed bond.
const ZERO_LENGTH_BOND_THRESHOLD_PT: f64 = 2.0;

/// Minimum perpendicular distance (pt) from a non-endpoint atom to a bond interior.
const ATOM_ON_BOND_THRESHOLD_PT: f64 = 2.5;

/// Minimum angle (degrees) between two bonds sharing a vertex before flagging visual overlap.
const LINEAR_BOND_OVERLAP_DEG: f64 = 10.0;

/// Collinearity angle threshold (degrees) between two planar bonds at a 3-coordinate stereocenter.
const COLLINEAR_PLANAR_PAIR_DEG: f64 = 174.0;

/// Maximum cone span (degrees) for a one-sided "umbrella" 3-coordinate stereocenter.
const UMBRELLA_SPAN_DEG: f64 = 165.0;

/// Maximum ring size considered strained for endocyclic triple bonds and cyclic allenes.
const MAX_STRAINED_RING_SIZE: usize = 7;

#[derive(Clone, Copy, Debug)]
struct IncidentBond {
    bond_id: BondId,
    other: AtomId,
    order: BondOrder,
    stereo: BondStereo,
    is_begin: bool,
}

struct LintContext<'a> {
    scene: &'a SceneGraph,
    atoms: BTreeMap<AtomId, &'a SceneAtom>,
    adj: BTreeMap<AtomId, Vec<IncidentBond>>,
    arom_adj: BTreeMap<AtomId, Vec<AtomId>>,
    bonded_pairs: BTreeSet<(AtomId, AtomId)>,
    superatom_formulas: BTreeMap<AtomId, &'a str>,
    ring_component: BTreeMap<AtomId, usize>,
    ring_component_cyclomatic: BTreeMap<usize, usize>,
    ring_degree: BTreeMap<AtomId, usize>,
}

impl<'a> LintContext<'a> {
    fn build(scene: &'a SceneGraph) -> Self {
        let mut atoms = BTreeMap::new();
        for atom in &scene.atoms {
            atoms.insert(atom.id, atom);
        }

        let mut adj: BTreeMap<AtomId, Vec<IncidentBond>> = BTreeMap::new();
        let mut arom_adj: BTreeMap<AtomId, Vec<AtomId>> = BTreeMap::new();
        let mut bonded_pairs = BTreeSet::new();

        for bond in &scene.bonds {
            if bond.begin == bond.end
                || !atoms.contains_key(&bond.begin)
                || !atoms.contains_key(&bond.end)
            {
                continue;
            }
            adj.entry(bond.begin).or_default().push(IncidentBond {
                bond_id: bond.id,
                other: bond.end,
                order: bond.order,
                stereo: bond.stereo,
                is_begin: true,
            });
            adj.entry(bond.end).or_default().push(IncidentBond {
                bond_id: bond.id,
                other: bond.begin,
                order: bond.order,
                stereo: bond.stereo,
                is_begin: false,
            });
            if bond.order == BondOrder::Aromatic {
                arom_adj.entry(bond.begin).or_default().push(bond.end);
                arom_adj.entry(bond.end).or_default().push(bond.begin);
            }
            let pair = if bond.begin < bond.end {
                (bond.begin, bond.end)
            } else {
                (bond.end, bond.begin)
            };
            bonded_pairs.insert(pair);
        }

        let mut superatom_formulas = BTreeMap::new();
        for sup in &scene.superatoms {
            superatom_formulas.insert(sup.attachment_atom, sup.display_formula.as_str());
        }

        let (ring_component, ring_component_cyclomatic, ring_degree) =
            compute_ring_systems(&atoms, &adj);

        Self {
            scene,
            atoms,
            adj,
            arom_adj,
            bonded_pairs,
            superatom_formulas,
            ring_component,
            ring_component_cyclomatic,
            ring_degree,
        }
    }

    fn incidents(&self, id: AtomId) -> &[IncidentBond] {
        self.adj.get(&id).map_or(&[], Vec::as_slice)
    }

    fn degree(&self, id: AtomId) -> usize {
        self.incidents(id).len()
    }

    fn is_generic_or_dummy(&self, atom: &SceneAtom) -> bool {
        if self.superatom_formulas.contains_key(&atom.id) {
            return true;
        }
        let elem = atom.element.trim();
        if elem.is_empty() || elem == "*" || is_generic_symbol(elem) {
            return true;
        }
        if let Some(ref lbl) = atom.label_override {
            let trimmed = lbl.trim();
            if !trimmed.is_empty() && !is_strict_organic_element(trimmed) {
                return true;
            }
        }
        false
    }

    fn is_in_5_membered_aromatic_ring(&self, start: AtomId) -> bool {
        let Some(n1) = self.arom_adj.get(&start) else {
            return false;
        };
        if n1.len() < 2 {
            return false;
        }
        for &a in n1 {
            let Some(n2) = self.arom_adj.get(&a) else {
                continue;
            };
            for &b in n2 {
                if b == start {
                    continue;
                }
                let Some(n3) = self.arom_adj.get(&b) else {
                    continue;
                };
                for &c in n3 {
                    if c == start || c == a {
                        continue;
                    }
                    let Some(n4) = self.arom_adj.get(&c) else {
                        continue;
                    };
                    for &d in n4 {
                        if d == start || d == a || d == b {
                            continue;
                        }
                        if self
                            .arom_adj
                            .get(&d)
                            .is_some_and(|n5| n5.contains(&start))
                        {
                            return true;
                        }
                    }
                }
            }
        }
        false
    }

    /// Computes effective covalent bond-order sum for `atom`, accounting for aromatic ring
    /// delocalization (including 5-membered lone-pair heteroatoms like pyrrole N, furan O,
    /// thiophene S, and fused aromatic bridgehead carbons like naphthalene).
    fn effective_bond_order_sum(&self, atom: &SceneAtom) -> u32 {
        let mut non_arom: u32 = 0;
        let mut arom_count: u32 = 0;
        for inc in self.incidents(atom.id) {
            match inc.order {
                BondOrder::Single => non_arom += 1,
                BondOrder::Double => non_arom += 2,
                BondOrder::Triple => non_arom += 3,
                BondOrder::Quadruple => non_arom += 4,
                BondOrder::Aromatic => arom_count += 1,
            }
        }
        let arom_contrib = if arom_count == 0 {
            0
        } else if arom_count >= 2
            && matches!(atom.element.trim(), "N" | "O" | "S" | "P")
            && self.is_in_5_membered_aromatic_ring(atom.id)
        {
            // Heteroatom donates a lone pair into the 5-membered aromatic pi sextet,
            // so its ring bonds have single-bond Kekule order (e.g., pyrrole NH = 2 + 1 = 3,
            // furan O = 2, indolizine bridgehead N = 3).
            arom_count
        } else {
            // Standard Kekule rounding of 1.5 * arom_count:
            // benzene C (2 arom) -> 3 (+1 subst = 4); naphthalene bridgehead (3 arom) -> 4;
            // pyridine N (2 arom) -> 3.
            (arom_count * 3) / 2
        };
        non_arom + arom_contrib
    }

    fn has_multiple_bond(&self, id: AtomId) -> bool {
        self.incidents(id)
            .iter()
            .any(|b| !matches!(b.order, BondOrder::Single))
    }

    /// True if `id` is a terminal carbon of a cumulated allene (`R1R2C=C=CR3R4`),
    /// which may legitimately carry axial-chirality wedges.
    fn is_allene_terminal(&self, id: AtomId) -> bool {
        let Some(atom) = self.atoms.get(&id) else {
            return false;
        };
        if atom.element.trim() != "C" {
            return false;
        }
        let incs = self.incidents(id);
        let double_bonds: Vec<AtomId> = incs
            .iter()
            .filter(|b| b.order == BondOrder::Double)
            .map(|b| b.other)
            .collect();
        if double_bonds.len() != 1
            || incs
                .iter()
                .any(|b| matches!(b.order, BondOrder::Triple | BondOrder::Quadruple | BondOrder::Aromatic))
        {
            return false;
        }
        let mid_id = double_bonds[0];
        let Some(mid_atom) = self.atoms.get(&mid_id) else {
            return false;
        };
        if mid_atom.element.trim() != "C" {
            return false;
        }
        let mid_incs = self.incidents(mid_id);
        mid_incs.len() == 2 && mid_incs.iter().all(|b| b.order == BondOrder::Double)
    }

    /// True if `id` is a tetrahedral oxo/imido heteroatom stereocenter such as a chiral
    /// sulfoxide (`R1-S(=O)-R2`), sulfinamide, phosphine oxide (`R1R2R3P=O`), phosphate,
    /// or chiral sulfoximine (`R1-S(=O)(=NR3)-R2`).
    fn is_tetrahedral_oxo_heteroatom(&self, id: AtomId) -> bool {
        let Some(atom) = self.atoms.get(&id) else {
            return false;
        };
        let elem = atom.element.trim();
        if !matches!(elem, "S" | "P") {
            return false;
        }
        let incs = self.incidents(id);
        let mut double_oxo = 0usize;
        let mut single_count = 0usize;
        for inc in incs {
            match inc.order {
                BondOrder::Single => single_count += 1,
                BondOrder::Double => {
                    let is_oxo = self
                        .atoms
                        .get(&inc.other)
                        .is_some_and(|o| matches!(o.element.trim(), "O" | "S" | "N"));
                    if is_oxo {
                        double_oxo += 1;
                    } else {
                        return false;
                    }
                }
                _ => return false,
            }
        }
        (double_oxo == 1 && (3..=4).contains(&incs.len()))
            || (elem == "S" && double_oxo == 2 && single_count == 2)
    }

    fn is_bonded_to_d_or_f_metal(&self, id: AtomId) -> bool {
        self.incidents(id).iter().any(|inc| {
            self.atoms.get(&inc.other).is_some_and(|nb| {
                is_transition_lanthanide_or_actinide_metal(nb.element.trim())
            })
        })
    }

    /// Counts single-bonded degree-1 explicit protium (`H`, not `D`/`T`/`²H`) neighbors.
    fn explicit_h_neighbors(&self, id: AtomId) -> u32 {
        self.incidents(id)
            .iter()
            .filter(|inc| {
                inc.order == BondOrder::Single
                    && self.atoms.get(&inc.other).is_some_and(|nb| {
                        nb.element.trim() == "H"
                            && nb.isotope.is_none_or(|m| m == 1)
                            && nb.formal_charge == 0
                            && self.degree(nb.id) == 1
                    })
            })
            .count() as u32
    }

    /// Total protium hydrogens attached to `atom` (explicit `H` neighbor atoms + `implicit_h` + `explicit_h`).
    fn total_attached_h(&self, atom: &SceneAtom) -> u32 {
        self.explicit_h_neighbors(atom.id)
            + u32::from(atom.implicit_h)
            + u32::from(atom.explicit_h)
    }

    fn is_tetrahedral_candidate(&self, id: AtomId) -> bool {
        let Some(atom) = self.atoms.get(&id) else {
            return false;
        };
        if self.is_generic_or_dummy(atom) || is_metal_or_expanded_coordination(atom.element.trim())
        {
            return false;
        }
        let deg = self.degree(id);
        (3..=4).contains(&deg)
            && (!self.has_multiple_bond(id) || self.is_tetrahedral_oxo_heteroatom(id))
    }

    /// True if `id` is a genuine tetrahedral stereocenter candidate (degree 3..=4, not sp2/sp,
    /// not a carbon with >= 2 attached hydrogens, and without identical terminal substituents).
    fn is_real_tetrahedral_stereocenter(&self, id: AtomId) -> bool {
        let Some(atom) = self.atoms.get(&id) else {
            return false;
        };
        if !self.is_tetrahedral_candidate(id) {
            return false;
        }
        if atom.element.trim() == "C" && self.total_attached_h(atom) >= 2 {
            return false;
        }
        !self.has_identical_terminal_neighbors(id)
    }

    fn is_in_polycyclic_ring_system(&self, id: AtomId) -> bool {
        self.ring_component
            .get(&id)
            .and_then(|cid| self.ring_component_cyclomatic.get(cid))
            .is_some_and(|&cyc| cyc >= 2)
    }

    /// Returns `Some((keep_id, drop_id))` only when merging two overlapping unbonded atoms is
    /// provably safe and non-destructive.
    fn can_safely_auto_merge(&self, lo: &SceneAtom, hi: &SceneAtom) -> Option<(AtomId, AtomId)> {
        // 1. Neither atom may be a SuperatomGroup attachment atom.
        if self.superatom_formulas.contains_key(&lo.id)
            || self.superatom_formulas.contains_key(&hi.id)
        {
            return None;
        }

        // 2. Compatible chemical identity (identical OR one is a bare unlabelled neutral C).
        let (keep, drop) = if same_chemical_identity(lo, hi) {
            (lo, hi)
        } else if is_bare_neutral_carbon(lo) {
            (hi, lo)
        } else if is_bare_neutral_carbon(hi) {
            (lo, hi)
        } else {
            return None;
        };

        // 3. Both atoms must NOT be degree >= 2 ring atoms in the same ring/polycyclic system
        //    (prevents destructive auto-merges on bridged projections like camphor or morphine).
        if self.degree(lo.id) >= 2
            && self.degree(hi.id) >= 2
            && let (Some(c1), Some(c2)) =
                (self.ring_component.get(&lo.id), self.ring_component.get(&hi.id))
            && c1 == c2
        {
            return None;
        }

        // 4. Combined post-merge bond-order sum must not exceed the kept atom's standard valence.
        let max_valence = max_standard_valence_for_merge(keep)?;
        let mut seen_nb = BTreeSet::new();
        let mut non_arom: u32 = 0;
        let mut arom_count: u32 = 0;
        for inc in self.incidents(keep.id) {
            seen_nb.insert(inc.other);
            match inc.order {
                BondOrder::Single => non_arom += 1,
                BondOrder::Double => non_arom += 2,
                BondOrder::Triple => non_arom += 3,
                BondOrder::Quadruple => non_arom += 4,
                BondOrder::Aromatic => arom_count += 1,
            }
        }
        for inc in self.incidents(drop.id) {
            if inc.other == keep.id || !seen_nb.insert(inc.other) {
                continue;
            }
            match inc.order {
                BondOrder::Single => non_arom += 1,
                BondOrder::Double => non_arom += 2,
                BondOrder::Triple => non_arom += 3,
                BondOrder::Quadruple => non_arom += 4,
                BondOrder::Aromatic => arom_count += 1,
            }
        }
        let arom_contrib = if arom_count == 0 {
            0
        } else if arom_count >= 2
            && matches!(keep.element.trim(), "N" | "O" | "S" | "P")
            && self.is_in_5_membered_aromatic_ring(keep.id)
        {
            arom_count
        } else {
            (arom_count * 3) / 2
        };
        let combined_total =
            non_arom + arom_contrib + u32::from(keep.explicit_h) + u32::from(keep.radical_electrons);
        if combined_total > max_valence {
            return None;
        }
        if keep.element.trim() == "S"
            && keep.formal_charge == 0
            && keep.radical_electrons == 0
            && matches!(combined_total, 3 | 5)
        {
            return None;
        }

        Some((keep.id, drop.id))
    }

    /// Returns true if `atom_id` has two or more identical degree-1 terminal neighbors
    /// (e.g. `-C(Me)2-`, `-CF2-`, `-CH2-` with explicit H's).
    fn has_identical_terminal_neighbors(&self, atom_id: AtomId) -> bool {
        #[derive(PartialEq, Eq, PartialOrd, Ord)]
        struct TerminalKey<'b> {
            element: &'b str,
            formal_charge: i8,
            isotope: Option<u16>,
            label_override: Option<&'b str>,
            explicit_h: u8,
            radical_electrons: u8,
            superatom_formula: Option<&'b str>,
            bond_order: u8,
        }

        let mut seen = BTreeSet::new();
        for inc in self.incidents(atom_id) {
            if self.degree(inc.other) != 1 {
                continue;
            }
            let Some(nb) = self.atoms.get(&inc.other) else {
                continue;
            };
            let sup = self.superatom_formulas.get(&nb.id).copied();
            // Do not treat bare unlabelled dummy atoms ("*") as identical substituents.
            if nb.element.trim() == "*" && sup.is_none() && nb.label_override.is_none() {
                continue;
            }
            let key = TerminalKey {
                element: nb.element.trim(),
                formal_charge: nb.formal_charge,
                isotope: nb.isotope,
                label_override: nb.label_override.as_deref().map(str::trim),
                explicit_h: nb.explicit_h,
                radical_electrons: nb.radical_electrons,
                superatom_formula: sup,
                bond_order: bond_order_code(inc.order),
            };
            if !seen.insert(key) {
                return true;
            }
        }
        false
    }

    /// Shortest path length (in edges) from `start` to `goal` with at most `max_edges`,
    /// optionally excluding a single bond and/or a single vertex.
    fn shortest_path_len(
        &self,
        start: AtomId,
        goal: AtomId,
        excluded_bond: Option<BondId>,
        excluded_atom: Option<AtomId>,
        max_edges: usize,
    ) -> Option<usize> {
        if start == goal {
            return Some(0);
        }
        let mut queue = VecDeque::new();
        let mut visited = BTreeSet::new();
        visited.insert(start);
        queue.push_back((start, 0usize));

        while let Some((curr, dist)) = queue.pop_front() {
            if dist >= max_edges {
                continue;
            }
            for inc in self.incidents(curr) {
                if excluded_bond == Some(inc.bond_id) || excluded_atom == Some(inc.other) {
                    continue;
                }
                if inc.other == goal {
                    return Some(dist + 1);
                }
                if visited.insert(inc.other) {
                    queue.push_back((inc.other, dist + 1));
                }
            }
        }
        None
    }
}

/// Runs deterministic pure-Rust chemical structure validation on `scene`.
#[must_use]
pub fn lint_scene(scene: &SceneGraph) -> LintReport {
    let ctx = LintContext::build(scene);
    let mut warnings = Vec::new();

    check_valence_and_charge(&ctx, &mut warnings);
    check_stereochemistry(&ctx, &mut warnings);
    check_geometry(&ctx, &mut warnings);

    LintReport::from_warnings(warnings)
}

// ============================================================================
// 1. Valence & Formal Charge Rules
// ============================================================================

fn check_valence_and_charge(ctx: &LintContext<'_>, out: &mut Vec<StructureWarning>) {
    for atom in &ctx.scene.atoms {
        if ctx.is_generic_or_dummy(atom) {
            continue;
        }
        let elem = atom.element.trim();
        let charge = atom.formal_charge;

        // Main-group extreme formal charge check (|charge| > 3).
        if is_main_group_element(elem) && charge.abs() > 3 {
            out.push(StructureWarning {
                id: format!("charge:extreme:{}", atom.id),
                code: "EXTREME_FORMAL_CHARGE".to_owned(),
                severity: WarningSeverity::Warning,
                category: WarningCategory::Charge,
                title: format!("Extreme formal charge ({charge:+}) on {elem}"),
                message: format!(
                    "Main-group atom {elem} carries an unusual formal charge of {charge:+}; verify electron count and protonation state."
                ),
                atom_ids: vec![atom.id.to_string()],
                bond_ids: Vec::new(),
                x_pt: atom.position.x,
                y_pt: atom.position.y,
                can_auto_fix: false,
                fix_hint: None,
            });
        }

        if is_metal_or_expanded_coordination(elem) {
            continue;
        }

        // Skip valence errors on L-type / bridging ligand donor atoms coordinated to a
        // transition, lanthanide, or actinide metal (e.g. pyridine-Ir, NHC-Ru, mu-Cl-Pd, THF-Ti).
        if matches!(elem, "N" | "P" | "O" | "C" | "S" | "Cl" | "Br" | "I")
            && ctx.is_bonded_to_d_or_f_metal(atom.id)
        {
            continue;
        }

        let bond_sum = ctx.effective_bond_order_sum(atom);
        let total = bond_sum + u32::from(atom.explicit_h) + u32::from(atom.radical_electrons);

        match elem {
            "C" => {
                let max = 4_i32.saturating_sub(i32::from(charge).abs()).max(0) as u32;
                if total > max {
                    let title = if charge == 0 && total == 5 {
                        "Pentavalent carbon (5 bonds)".to_owned()
                    } else if charge == 0 {
                        format!("{total}-valent carbon ({total} bonds)")
                    } else {
                        format!("{total}-valent carbon (charge {charge:+}, max {max})")
                    };
                    let message = if charge == 0 {
                        format!(
                            "Carbon cannot exceed 4 covalent bonds in standard organic valence (found {total}). Remove a bond or reduce bond order."
                        )
                    } else {
                        format!(
                            "Carbon with formal charge {charge:+} cannot exceed {max} bonds (found {total}). Adjust formal charge or remove a bond."
                        )
                    };
                    push_valence_error(out, atom, "VALENCE_EXCEEDED", title, message, false, None);
                }
            }
            "H" | "D" | "T" => {
                let max = if charge == 0 { 1 } else { 0 };
                if total > max {
                    let title = format!("Hypervalent {elem} ({total} bonds)");
                    let message = if charge == 0 {
                        format!(
                            "{elem} can form at most 1 covalent bond (found {total}). Remove an extra bond."
                        )
                    } else {
                        format!(
                            "{elem} with formal charge {charge:+} cannot form covalent bonds (found {total})."
                        )
                    };
                    push_valence_error(out, atom, "VALENCE_EXCEEDED", title, message, false, None);
                }
            }
            "N" => match charge {
                0 => {
                    if total == 4 {
                        if atom.radical_electrons > 0 {
                            let bond_and_h = bond_sum + u32::from(atom.explicit_h);
                            push_valence_error(
                                out,
                                atom,
                                "HYPERVALENT_NITROGEN",
                                format!(
                                    "Neutral nitrogen radical exceeds octet ({bond_and_h} bonds + {} radical)",
                                    atom.radical_electrons
                                ),
                                format!(
                                    "Neutral nitrogen with {bond_and_h} covalent {} and {} unpaired radical {} exceeds the octet; verify radical electrons, bonds, or formal charge.",
                                    if bond_and_h == 1 { "bond" } else { "bonds" },
                                    atom.radical_electrons,
                                    if atom.radical_electrons == 1 { "electron" } else { "electrons" }
                                ),
                                false,
                                None,
                            );
                        } else {
                            push_valence_error(
                                out,
                                atom,
                                "HYPERVALENT_NITROGEN",
                                "Neutral nitrogen has 4 bonds".to_owned(),
                                "A 4-bond nitrogen normally carries a +1 formal charge (e.g. ammonium or nitro group).".to_owned(),
                                true,
                                Some("Add +1 formal charge".to_owned()),
                            );
                        }
                    } else if total >= 5 {
                        let title = if total == 5 {
                            "Pentavalent nitrogen (5 bonds)".to_owned()
                        } else {
                            format!("{total}-valent nitrogen ({total} bonds)")
                        };
                        let message = if total == 5 {
                            "Nitrogen cannot form 5 covalent bonds (octet rule); represent nitro groups as zwitterionic N⁺(=O)O⁻.".to_owned()
                        } else {
                            format!(
                                "Nitrogen cannot form {total} covalent bonds (octet rule); represent nitro groups as zwitterionic N⁺(=O)O⁻."
                            )
                        };
                        push_valence_error(
                            out,
                            atom,
                            "VALENCE_EXCEEDED",
                            title,
                            message,
                            false,
                            None,
                        );
                    }
                }
                1 => {
                    if total > 4 {
                        push_valence_error(
                            out,
                            atom,
                            "VALENCE_EXCEEDED",
                            format!("Overvalent N⁺ ({total} bonds)"),
                            format!("Positively charged nitrogen (N⁺) can form at most 4 covalent bonds (found {total})."),
                            false,
                            None,
                        );
                    }
                }
                -1 => {
                    if total > 2 {
                        push_valence_error(
                            out,
                            atom,
                            "VALENCE_EXCEEDED",
                            format!("Overvalent N⁻ ({total} bonds)"),
                            format!("Negatively charged nitrogen (N⁻) can form at most 2 covalent bonds (found {total})."),
                            false,
                            None,
                        );
                    }
                }
                -2 => {
                    if total > 1 {
                        push_valence_error(
                            out,
                            atom,
                            "VALENCE_EXCEEDED",
                            format!("Overvalent N²⁻ ({total} bonds)"),
                            format!("Nitrogen with charge -2 can form at most 1 covalent bond (found {total})."),
                            false,
                            None,
                        );
                    }
                }
                2 => {
                    if total > 3 {
                        push_valence_error(
                            out,
                            atom,
                            "VALENCE_EXCEEDED",
                            format!("Overvalent N²⁺ ({total} bonds)"),
                            format!("Nitrogen with charge +2 cannot exceed 3 covalent bonds (found {total})."),
                            false,
                            None,
                        );
                    }
                }
                _ => {
                    if total > 0 {
                        push_valence_error(
                            out,
                            atom,
                            "VALENCE_EXCEEDED",
                            format!("Overvalent N ({charge:+}, {total} bonds)"),
                            format!("Nitrogen with formal charge {charge:+} cannot form {total} covalent bonds."),
                            false,
                            None,
                        );
                    }
                }
            },
            "O" => {
                let max = match charge {
                    0 => 2,
                    1 => 3,
                    -1 => 1,
                    _ => 0,
                };
                if total > max {
                    let title = if charge == 0 {
                        format!("Neutral oxygen has {total} bonds")
                    } else {
                        format!("Overvalent oxygen (charge {charge:+}, {total} bonds)")
                    };
                    let message = if charge == 0 && total == 3 {
                        "Neutral oxygen has 3 bonds — add +1 charge (oxonium) or remove a bond."
                            .to_owned()
                    } else {
                        format!(
                            "Oxygen with formal charge {} cannot exceed {max} covalent {} (found {total}).",
                            format_charge(charge),
                            if max == 1 { "bond" } else { "bonds" }
                        )
                    };
                    push_valence_error(out, atom, "VALENCE_EXCEEDED", title, message, false, None);
                }
            }
            "F" => {
                let max = match charge {
                    0 => 1,
                    1 => 2,
                    _ => 0,
                };
                if total > max {
                    push_valence_error(
                        out,
                        atom,
                        "VALENCE_EXCEEDED",
                        format!("Overvalent fluorine ({total} bonds)"),
                        format!(
                            "Fluorine with formal charge {} cannot exceed {max} covalent {} (found {total}).",
                            format_charge(charge),
                            if max == 1 { "bond" } else { "bonds" }
                        ),
                        false,
                        None,
                    );
                }
            }
            "Cl" | "Br" | "I" => {
                let invalid = match charge {
                    0 => total > 7 || matches!(total, 2 | 4 | 6),
                    -1 => total > 0,
                    1 => total > 6,
                    _ => total > 0,
                };
                if invalid {
                    let title = if charge == 0 && total == 2 {
                        format!("Neutral {elem} has 2 bonds")
                    } else {
                        format!("Overvalent {elem} ({total} bonds)")
                    };
                    let message = if charge == 0 && total == 2 {
                        format!(
                            "Neutral {elem} cannot form 2 covalent bonds; add +1 formal charge (halonium ion) or remove a bond."
                        )
                    } else if charge == 0 {
                        format!(
                            "Neutral {elem} supports valences 1, 3, 5, or 7 (found {total})."
                        )
                    } else {
                        format!(
                            "{elem} with formal charge {charge:+} has invalid valence {total}."
                        )
                    };
                    push_valence_error(out, atom, "VALENCE_EXCEEDED", title, message, false, None);
                }
            }
            "B" => {
                let max = match charge {
                    0 => 3,
                    -1 => 4,
                    1 => 2,
                    _ => 0,
                };
                if total > max {
                    push_valence_error(
                        out,
                        atom,
                        "VALENCE_EXCEEDED",
                        format!("Overvalent boron ({total} bonds)"),
                        format!(
                            "Boron with formal charge {} cannot exceed {max} bonds (found {total}; 4-coordinate borates carry a -1 formal charge).",
                            format_charge(charge)
                        ),
                        false,
                        None,
                    );
                }
            }
            "Si" => {
                let max = match charge {
                    0 => 4,
                    -1 => 5,
                    -2 => 6,
                    1 => 3,
                    _ => 0,
                };
                if total > max {
                    push_valence_error(
                        out,
                        atom,
                        "VALENCE_EXCEEDED",
                        format!("Overvalent silicon ({total} bonds)"),
                        format!(
                            "Silicon with formal charge {} cannot exceed {max} bonds (found {total}).",
                            format_charge(charge)
                        ),
                        false,
                        None,
                    );
                }
            }
            "P" => {
                let max = match charge {
                    0 => 5,
                    1 => 4,
                    -1 => 6,
                    _ => 0,
                };
                if total > max {
                    push_valence_error(
                        out,
                        atom,
                        "VALENCE_EXCEEDED",
                        format!("Overvalent phosphorus ({total} bonds)"),
                        format!(
                            "Phosphorus with formal charge {} cannot exceed {max} bonds (found {total}).",
                            format_charge(charge)
                        ),
                        false,
                        None,
                    );
                }
            }
            "S" => {
                let invalid = match charge {
                    0 => total > 6 || (atom.radical_electrons == 0 && matches!(total, 3 | 5)),
                    1 => total > 5,
                    -1 => total > 5,
                    2 => total > 4,
                    _ => total > 0,
                };
                if invalid {
                    let title = if charge == 0 && total == 3 {
                        "Neutral sulfur has 3 bonds".to_owned()
                    } else {
                        format!("Overvalent sulfur ({total} bonds)")
                    };
                    let message = if charge == 0 && matches!(total, 3 | 5) {
                        format!(
                            "Neutral non-radical sulfur supports valences 2, 4, or 6 (found {total}); add +1 charge for a sulfonium/sulfoxonium center or adjust bonds."
                        )
                    } else {
                        format!(
                            "Sulfur with formal charge {} has invalid valence {total}.",
                            format_charge(charge)
                        )
                    };
                    push_valence_error(out, atom, "VALENCE_EXCEEDED", title, message, false, None);
                }
            }
            _ => {}
        }
    }
}

fn push_valence_error(
    out: &mut Vec<StructureWarning>,
    atom: &SceneAtom,
    code: &str,
    title: String,
    message: String,
    can_auto_fix: bool,
    fix_hint: Option<String>,
) {
    out.push(StructureWarning {
        id: format!("valence:{}", atom.id),
        code: code.to_owned(),
        severity: WarningSeverity::Error,
        category: WarningCategory::Valence,
        title,
        message,
        atom_ids: vec![atom.id.to_string()],
        bond_ids: Vec::new(),
        x_pt: atom.position.x,
        y_pt: atom.position.y,
        can_auto_fix,
        fix_hint,
    });
}

// ============================================================================
// 2. Stereochemistry & Wedge/Hash Rules
// ============================================================================

fn check_stereochemistry(ctx: &LintContext<'_>, out: &mut Vec<StructureWarning>) {
    // Per-bond wedge/hash rules.
    for bond in &ctx.scene.bonds {
        if !is_wedge_stereo(bond.stereo) {
            continue;
        }
        let (Some(begin), Some(end)) = (ctx.atoms.get(&bond.begin), ctx.atoms.get(&bond.end))
        else {
            continue;
        };
        let (cx, cy) = midpoint(begin.position, end.position);

        // Rule 2a: Wedge/hash on double, triple, quadruple, or aromatic bond.
        if bond.order != BondOrder::Single {
            out.push(StructureWarning {
                id: format!("stereo:wedge_multiple:{}", bond.id),
                code: "WEDGE_ON_DOUBLE_BOND".to_owned(),
                severity: WarningSeverity::Error,
                category: WarningCategory::Stereochemistry,
                title: format!("Wedge/hash on {} bond", bond_order_label(bond.order)),
                message: "Wedged and hashed stereo bonds denote 3D tetrahedral geometry and are only valid on single bonds.".to_owned(),
                atom_ids: vec![bond.begin.to_string(), bond.end.to_string()],
                bond_ids: vec![bond.id.to_string()],
                x_pt: cx,
                y_pt: cy,
                can_auto_fix: true,
                fix_hint: Some("Clear wedge on multiple bond".to_owned()),
            });
            continue;
        }

        let deg_begin = ctx.degree(bond.begin);

        // Rule 2b: Reversed wedge direction (narrow tip on a non-stereogenic / terminal / deg-2 /
        // sp2 / explicit-H CH3 substituent while wide end sits on a real tetrahedral stereocenter).
        let begin_can_host_wedge = is_metal_or_expanded_coordination(begin.element.trim())
            || deg_begin >= 5
            || ctx.is_allene_terminal(bond.begin)
            || ctx.is_real_tetrahedral_stereocenter(bond.begin)
            || (ctx.is_generic_or_dummy(begin) && deg_begin >= 3);
        if !begin_can_host_wedge && ctx.is_real_tetrahedral_stereocenter(bond.end) {
            out.push(StructureWarning {
                id: format!("stereo:reversed_wedge:{}", bond.id),
                code: "REVERSED_WEDGE_DIRECTION".to_owned(),
                severity: WarningSeverity::Warning,
                category: WarningCategory::Stereochemistry,
                title: "Reversed wedge direction".to_owned(),
                message: "The narrow tip of a wedged/hashed bond should sit at the tetrahedral stereocenter and widen toward the substituent.".to_owned(),
                atom_ids: vec![bond.begin.to_string(), bond.end.to_string()],
                bond_ids: vec![bond.id.to_string()],
                x_pt: cx,
                y_pt: cy,
                can_auto_fix: true,
                fix_hint: Some("Flip wedge direction".to_owned()),
            });
            continue;
        }

        // Skip metal / generic / superatom / hypercoordinate (deg >= 5, e.g. SF6, PCl5, PF6-)
        // centers for sp2 & non-stereogenic organic rules.
        if ctx.is_generic_or_dummy(begin)
            || is_metal_or_expanded_coordination(begin.element.trim())
            || deg_begin >= 5
        {
            continue;
        }

        // Rule 2c: Wedge on a planar sp2 or sp center (excluding axial allene terminals and
        // tetrahedral sulfoxide/sulfoximine/phosphine oxide centers).
        if ctx.has_multiple_bond(bond.begin)
            && !ctx.is_allene_terminal(bond.begin)
            && !ctx.is_tetrahedral_oxo_heteroatom(bond.begin)
        {
            out.push(StructureWarning {
                id: format!("stereo:wedge_sp2:{}", bond.id),
                code: "WEDGE_ON_SP2".to_owned(),
                severity: WarningSeverity::Warning,
                category: WarningCategory::Stereochemistry,
                title: "Wedge/hash on planar sp²/sp center".to_owned(),
                message: "A planar sp² or sp hybridized atom cannot be a tetrahedral stereocenter; remove the wedged/hashed bond.".to_owned(),
                atom_ids: vec![bond.begin.to_string()],
                bond_ids: vec![bond.id.to_string()],
                x_pt: cx,
                y_pt: cy,
                can_auto_fix: true,
                fix_hint: Some("Remove wedge on sp²/sp center".to_owned()),
            });
            continue;
        }

        // Rule 2d: Wedge on a non-stereogenic sp3 center (deg <= 2, CH2/CH3 including explicit H
        // neighbors + implicit H, or >= 2 identical terminal neighbors).
        let is_ch2_or_ch3 =
            begin.element.trim() == "C" && ctx.total_attached_h(begin) >= 2;
        let non_stereo_reason = if deg_begin <= 2 {
            Some("An sp³ atom with degree ≤ 2 cannot be a tetrahedral stereocenter.")
        } else if is_ch2_or_ch3 {
            Some("A carbon with two or more attached hydrogens (CH₂/CH₃) cannot be a tetrahedral stereocenter.")
        } else if ctx.has_identical_terminal_neighbors(bond.begin) {
            Some("An atom with two or more identical terminal substituents cannot be a tetrahedral stereocenter.")
        } else {
            None
        };

        if let Some(reason) = non_stereo_reason {
            out.push(StructureWarning {
                id: format!("stereo:non_stereogenic:{}", bond.id),
                code: "WEDGE_ON_NON_STEREOGENIC".to_owned(),
                severity: WarningSeverity::Warning,
                category: WarningCategory::Stereochemistry,
                title: "Wedge/hash on non-stereogenic atom".to_owned(),
                message: reason.to_owned(),
                atom_ids: vec![bond.begin.to_string()],
                bond_ids: vec![bond.id.to_string()],
                x_pt: cx,
                y_pt: cy,
                can_auto_fix: true,
                fix_hint: Some("Remove unnecessary wedge".to_owned()),
            });
        }
    }

    // Per-atom tetrahedral stereocenter consistency & geometry rules.
    for atom in &ctx.scene.atoms {
        if !ctx.is_tetrahedral_candidate(atom.id) {
            continue;
        }
        let incs = ctx.incidents(atom.id);
        let outgoing_wedges: Vec<&IncidentBond> = incs
            .iter()
            .filter(|b| b.is_begin && b.order == BondOrder::Single && is_wedge_stereo(b.stereo))
            .collect();
        if outgoing_wedges.is_empty() {
            continue;
        }

        let deg = incs.len();
        let solid_count = outgoing_wedges
            .iter()
            .filter(|b| b.stereo == BondStereo::SolidWedge)
            .count();
        let hash_count = outgoing_wedges
            .iter()
            .filter(|b| b.stereo == BondStereo::HashedWedge)
            .count();
        let wedge_count = solid_count + hash_count;

        // Rule 2e: Conflicting / over-specified wedges on one stereocenter.
        let mut conflicting_msg: Option<(String, String)> = None;
        if wedge_count >= 3 {
            conflicting_msg = Some((
                format!("Over-specified stereocenter ({wedge_count} wedges/hashes)"),
                "A tetrahedral stereocenter should carry at most 2 wedged/hashed bonds; 3 or more wedges/hashes are geometrically over-specified.".to_owned(),
            ));
        } else if deg == 3 && wedge_count == 2 && (solid_count == 2 || hash_count == 2) {
            conflicting_msg = Some((
                "Conflicting wedges on 3-coordinate stereocenter".to_owned(),
                "Two bonds of the same stereo type (both solid or both hashed) on a 3-coordinate stereocenter with an implicit hydrogen create a contradictory 3D assignment.".to_owned(),
            ));
        } else if deg == 4
            && wedge_count == 2
            && (solid_count == 2 || hash_count == 2)
            && has_adjacent_same_side_wedges(ctx, atom, incs)
        {
            conflicting_msg = Some((
                "Conflicting adjacent wedges on stereocenter".to_owned(),
                "Two cyclically adjacent bonds of the same stereo type (both solid or both hashed) on the same side of a tetrahedral center are geometrically incompatible (use opposite wedges for Fischer projections or one solid and one hashed bond).".to_owned(),
            ));
        }

        if let Some((title, message)) = conflicting_msg {
            let mut bond_ids: Vec<String> = outgoing_wedges
                .iter()
                .map(|b| b.bond_id.to_string())
                .collect();
            bond_ids.sort();
            out.push(StructureWarning {
                id: format!("stereo:conflicting:{}", atom.id),
                code: "CONFLICTING_STEREO_WEDGES".to_owned(),
                severity: WarningSeverity::Error,
                category: WarningCategory::Stereochemistry,
                title,
                message,
                atom_ids: vec![atom.id.to_string()],
                bond_ids,
                x_pt: atom.position.x,
                y_pt: atom.position.y,
                can_auto_fix: false,
                fix_hint: None,
            });
            continue;
        }

        // Rule 2f: Collinear or one-sided ambiguous projection at a degree-3 stereocenter.
        if deg == 3 && atom.position.is_finite() {
            check_collinear_deg3_stereocenter(ctx, atom, incs, &outgoing_wedges, out);
        }
    }
}

/// Returns true if a degree-4 center has 2 same-type outgoing wedges that are cyclically
/// adjacent (not opposite as in a Fischer projection) and subtend `< 170°`.
fn has_adjacent_same_side_wedges(
    ctx: &LintContext<'_>,
    center: &SceneAtom,
    incs: &[IncidentBond],
) -> bool {
    if incs.len() != 4 || !center.position.is_finite() {
        return false;
    }
    let mut dirs: Vec<(f64, bool)> = Vec::with_capacity(4);
    for inc in incs {
        let Some(other) = ctx.atoms.get(&inc.other) else {
            return false;
        };
        if !other.position.is_finite() {
            return false;
        }
        let dx = other.position.x - center.position.x;
        let dy = other.position.y - center.position.y;
        if dx.hypot(dy) < 1e-6 {
            return false;
        }
        let angle = dy.atan2(dx).rem_euclid(2.0 * PI);
        let is_out_wedge =
            inc.is_begin && inc.order == BondOrder::Single && is_wedge_stereo(inc.stereo);
        dirs.push((angle, is_out_wedge));
    }
    dirs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let wedge_indices: Vec<usize> = dirs
        .iter()
        .enumerate()
        .filter_map(|(i, &(_, is_w))| is_w.then_some(i))
        .collect();
    if wedge_indices.len() != 2 {
        return false;
    }
    let (i0, i1) = (wedge_indices[0], wedge_indices[1]);
    let cyclic_step = i1 - i0;
    let is_adjacent = cyclic_step == 1 || cyclic_step == 3;
    if !is_adjacent {
        return false;
    }
    let raw_diff = (dirs[i1].0 - dirs[i0].0).abs();
    let sep_deg = raw_diff.min(2.0 * PI - raw_diff).to_degrees();
    sep_deg < 170.0
}

fn check_collinear_deg3_stereocenter(
    ctx: &LintContext<'_>,
    atom: &SceneAtom,
    incs: &[IncidentBond],
    outgoing_wedges: &[&IncidentBond],
    out: &mut Vec<StructureWarning>,
) {
    let mut vectors: Vec<(BondId, AtomId, bool, f64, f64, f64)> = Vec::with_capacity(3);
    for inc in incs {
        let Some(other) = ctx.atoms.get(&inc.other) else {
            return;
        };
        if !other.position.is_finite() {
            return;
        }
        let dx = other.position.x - atom.position.x;
        let dy = other.position.y - atom.position.y;
        let len = dx.hypot(dy);
        if len < 1e-6 {
            return;
        }
        let ux = dx / len;
        let uy = dy / len;
        let theta = uy.atan2(ux).rem_euclid(2.0 * PI);
        let is_out_wedge =
            inc.is_begin && inc.order == BondOrder::Single && is_wedge_stereo(inc.stereo);
        vectors.push((inc.bond_id, inc.other, is_out_wedge, ux, uy, theta));
    }

    let in_polycyclic = ctx.is_in_polycyclic_ring_system(atom.id);
    let planar: Vec<_> = vectors.iter().filter(|v| !v.2).collect();
    // Bridged bicyclic bridgehead/exo depictions (e.g. bicyclo[2.2.1], bicyclo[2.2.2]) often
    // project two ring bonds of a 5- or 6-membered ring nearly collinearly or as a bridgehead cone.
    let planar_pair_in_bridged_5_or_6_ring = in_polycyclic
        && planar.len() == 2
        && matches!(
            ctx.shortest_path_len(planar[0].1, planar[1].1, None, Some(atom.id), 4),
            Some(3 | 4)
        );
    let is_polycyclic_bridgehead =
        in_polycyclic && ctx.ring_degree.get(&atom.id).copied().unwrap_or(0) >= 3;

    // Check 1: Two planar (non-wedged) bonds are nearly collinear (>= 174 deg).
    if outgoing_wedges.len() == 1 && planar.len() == 2 && !planar_pair_in_bridged_5_or_6_ring {
        let dot = (planar[0].3 * planar[1].3 + planar[0].4 * planar[1].4).clamp(-1.0, 1.0);
        let angle_deg = dot.acos().to_degrees();
        if angle_deg >= COLLINEAR_PLANAR_PAIR_DEG {
            let mut bond_ids = vec![
                planar[0].0.to_string(),
                planar[1].0.to_string(),
                outgoing_wedges[0].bond_id.to_string(),
            ];
            bond_ids.sort();
            let fourth_group = if atom.implicit_h > 0 || atom.element.trim() == "C" {
                "the implicit hydrogen"
            } else {
                "the lone pair / tetrahedral configuration"
            };
            out.push(StructureWarning {
                id: format!("stereo:collinear:{}", atom.id),
                code: "COLLINEAR_STEREOCENTER".to_owned(),
                severity: WarningSeverity::Warning,
                category: WarningCategory::Stereochemistry,
                title: "Ambiguous collinear stereocenter".to_owned(),
                message: format!(
                    "Two planar bonds at this 3-coordinate stereocenter are nearly collinear ({angle_deg:.1}°), making the 3D orientation of {fourth_group} ambiguous."
                ),
                atom_ids: vec![atom.id.to_string()],
                bond_ids,
                x_pt: atom.position.x,
                y_pt: atom.position.y,
                can_auto_fix: false,
                fix_hint: None,
            });
            return;
        }
    }

    // Check 2: All 3 bonds lie strictly inside a narrow (< 165 deg) cone (umbrella projection).
    if is_polycyclic_bridgehead || planar_pair_in_bridged_5_or_6_ring {
        return;
    }
    let mut angles: Vec<f64> = vectors.iter().map(|v| v.5).collect();
    angles.sort_by(f64::total_cmp);
    let g0 = angles[1] - angles[0];
    let g1 = angles[2] - angles[1];
    let g2 = 2.0 * PI - (angles[2] - angles[0]);
    let max_gap_deg = g0.max(g1).max(g2).to_degrees();
    let span_deg = 360.0 - max_gap_deg;
    if span_deg < UMBRELLA_SPAN_DEG {
        let mut bond_ids: Vec<String> = vectors.iter().map(|v| v.0.to_string()).collect();
        bond_ids.sort();
        out.push(StructureWarning {
            id: format!("stereo:collinear:{}", atom.id),
            code: "COLLINEAR_STEREOCENTER".to_owned(),
            severity: WarningSeverity::Warning,
            category: WarningCategory::Stereochemistry,
            title: "Ambiguous one-sided stereocenter geometry".to_owned(),
            message: format!(
                "All three bonds at this stereocenter fall within a {span_deg:.1}° cone (< {UMBRELLA_SPAN_DEG:.0}°), making the tetrahedral configuration ambiguous."
            ),
            atom_ids: vec![atom.id.to_string()],
            bond_ids,
            x_pt: atom.position.x,
            y_pt: atom.position.y,
            can_auto_fix: false,
            fix_hint: None,
        });
    }
}

// ============================================================================
// 3. 2D Drawing & Geometry Hygiene Rules
// ============================================================================

fn check_geometry(ctx: &LintContext<'_>, out: &mut Vec<StructureWarning>) {
    check_overlapping_atoms(ctx, out);
    check_zero_length_bonds_and_atom_collisions(ctx, out);
    check_linear_bond_overlap(ctx, out);
    check_strained_small_rings(ctx, out);
}

fn check_overlapping_atoms(ctx: &LintContext<'_>, out: &mut Vec<StructureWarning>) {
    let atoms = &ctx.scene.atoms;
    for i in 0..atoms.len() {
        let a = &atoms[i];
        if !a.position.is_finite() {
            continue;
        }
        for b in atoms.iter().skip(i + 1) {
            if !b.position.is_finite() {
                continue;
            }
            let dx = a.position.x - b.position.x;
            if dx.abs() >= OVERLAPPING_ATOM_THRESHOLD_PT {
                continue;
            }
            let dy = a.position.y - b.position.y;
            if dy.abs() >= OVERLAPPING_ATOM_THRESHOLD_PT {
                continue;
            }
            let pair = if a.id < b.id {
                (a.id, b.id)
            } else {
                (b.id, a.id)
            };
            if ctx.bonded_pairs.contains(&pair) {
                continue;
            }
            let dist = dx.hypot(dy);
            if dist < OVERLAPPING_ATOM_THRESHOLD_PT {
                let (lo, hi) = if a.id < b.id { (a, b) } else { (b, a) };
                let (cx, cy) = midpoint(lo.position, hi.position);
                let safe_merge = ctx.can_safely_auto_merge(lo, hi);
                let (atom_ids, can_auto_fix, fix_hint) = match safe_merge {
                    Some((keep_id, drop_id)) => (
                        vec![keep_id.to_string(), drop_id.to_string()],
                        true,
                        Some("Merge overlapping atoms".to_owned()),
                    ),
                    None => (vec![lo.id.to_string(), hi.id.to_string()], false, None),
                };
                out.push(StructureWarning {
                    id: format!("geometry:overlap:{}:{}", lo.id, hi.id),
                    code: "OVERLAPPING_ATOMS".to_owned(),
                    severity: WarningSeverity::Warning,
                    category: WarningCategory::Geometry,
                    title: "Overlapping unbonded atoms".to_owned(),
                    message: format!(
                        "Atoms {} and {} are only {dist:.1} pt apart (< {OVERLAPPING_ATOM_THRESHOLD_PT:.1} pt) with no connecting bond.",
                        lo.id, hi.id
                    ),
                    atom_ids,
                    bond_ids: Vec::new(),
                    x_pt: cx,
                    y_pt: cy,
                    can_auto_fix,
                    fix_hint,
                });
            }
        }
    }
}

fn check_zero_length_bonds_and_atom_collisions(
    ctx: &LintContext<'_>,
    out: &mut Vec<StructureWarning>,
) {
    for bond in &ctx.scene.bonds {
        let (Some(a), Some(b)) = (ctx.atoms.get(&bond.begin), ctx.atoms.get(&bond.end)) else {
            continue;
        };
        if !a.position.is_finite() || !b.position.is_finite() {
            continue;
        }
        let vx = b.position.x - a.position.x;
        let vy = b.position.y - a.position.y;
        let len_sq = vx * vx + vy * vy;
        let len = len_sq.sqrt();
        let (cx, cy) = midpoint(a.position, b.position);

        if len < ZERO_LENGTH_BOND_THRESHOLD_PT {
            out.push(StructureWarning {
                id: format!("geometry:zero_bond:{}", bond.id),
                code: "ZERO_LENGTH_BOND".to_owned(),
                severity: WarningSeverity::Error,
                category: WarningCategory::Geometry,
                title: "Zero-length or collapsed bond".to_owned(),
                message: format!(
                    "Bond {} has length {len:.2} pt (< {ZERO_LENGTH_BOND_THRESHOLD_PT:.1} pt); its endpoints are collapsed onto the same point.",
                    bond.id
                ),
                atom_ids: vec![bond.begin.to_string(), bond.end.to_string()],
                bond_ids: vec![bond.id.to_string()],
                x_pt: cx,
                y_pt: cy,
                can_auto_fix: false,
                fix_hint: None,
            });
            continue;
        }

        let min_x = a.position.x.min(b.position.x) - ATOM_ON_BOND_THRESHOLD_PT;
        let max_x = a.position.x.max(b.position.x) + ATOM_ON_BOND_THRESHOLD_PT;
        let min_y = a.position.y.min(b.position.y) - ATOM_ON_BOND_THRESHOLD_PT;
        let max_y = a.position.y.max(b.position.y) + ATOM_ON_BOND_THRESHOLD_PT;

        for atom in &ctx.scene.atoms {
            if atom.id == bond.begin || atom.id == bond.end || !atom.position.is_finite() {
                continue;
            }
            if atom.position.x < min_x
                || atom.position.x > max_x
                || atom.position.y < min_y
                || atom.position.y > max_y
            {
                continue;
            }
            let wx = atom.position.x - a.position.x;
            let wy = atom.position.y - a.position.y;
            let t = (wx * vx + wy * vy) / len_sq;
            if !(0.15..=0.85).contains(&t) {
                continue;
            }
            let proj_x = a.position.x + t * vx;
            let proj_y = a.position.y + t * vy;
            let dist = (atom.position.x - proj_x).hypot(atom.position.y - proj_y);
            if dist < ATOM_ON_BOND_THRESHOLD_PT {
                out.push(StructureWarning {
                    id: format!("geometry:atom_on_bond:{}:{}", atom.id, bond.id),
                    code: "ATOM_ON_BOND_COLLISION".to_owned(),
                    severity: WarningSeverity::Warning,
                    category: WarningCategory::Geometry,
                    title: "Atom collides with bond interior".to_owned(),
                    message: format!(
                        "Atom {} lies {dist:.1} pt from the middle of bond {} (< {ATOM_ON_BOND_THRESHOLD_PT:.1} pt), which can look falsely attached.",
                        atom.id, bond.id
                    ),
                    atom_ids: vec![atom.id.to_string()],
                    bond_ids: vec![bond.id.to_string()],
                    x_pt: atom.position.x,
                    y_pt: atom.position.y,
                    can_auto_fix: false,
                    fix_hint: None,
                });
            }
        }
    }
}

fn check_linear_bond_overlap(ctx: &LintContext<'_>, out: &mut Vec<StructureWarning>) {
    let cos_threshold = LINEAR_BOND_OVERLAP_DEG.to_radians().cos();
    for atom in &ctx.scene.atoms {
        if !atom.position.is_finite() {
            continue;
        }
        let incs = ctx.incidents(atom.id);
        if incs.len() < 2 {
            continue;
        }
        let mut dirs: Vec<(BondId, f64, f64)> = Vec::with_capacity(incs.len());
        for inc in incs {
            let Some(other) = ctx.atoms.get(&inc.other) else {
                continue;
            };
            if !other.position.is_finite() {
                continue;
            }
            let dx = other.position.x - atom.position.x;
            let dy = other.position.y - atom.position.y;
            let len = dx.hypot(dy);
            if len < ZERO_LENGTH_BOND_THRESHOLD_PT {
                continue;
            }
            dirs.push((inc.bond_id, dx / len, dy / len));
        }

        for i in 0..dirs.len() {
            let (b1, ux1, uy1) = dirs[i];
            for &(b2, ux2, uy2) in dirs.iter().skip(i + 1) {
                let dot = (ux1 * ux2 + uy1 * uy2).clamp(-1.0, 1.0);
                if dot > cos_threshold {
                    let angle_deg = dot.acos().to_degrees();
                    let (lo, hi) = if b1 < b2 { (b1, b2) } else { (b2, b1) };
                    out.push(StructureWarning {
                        id: format!("geometry:bond_overlap:{}:{}:{}", atom.id, lo, hi),
                        code: "LINEAR_BOND_OVERLAP".to_owned(),
                        severity: WarningSeverity::Warning,
                        category: WarningCategory::Geometry,
                        title: "Overlapping collinear bonds".to_owned(),
                        message: format!(
                            "Bonds {lo} and {hi} at atom {} are separated by only {angle_deg:.1}° (< {LINEAR_BOND_OVERLAP_DEG:.0}°), causing them to visually overlap.",
                            atom.id
                        ),
                        atom_ids: vec![atom.id.to_string()],
                        bond_ids: vec![lo.to_string(), hi.to_string()],
                        x_pt: atom.position.x,
                        y_pt: atom.position.y,
                        can_auto_fix: false,
                        fix_hint: None,
                    });
                }
            }
        }
    }
}

fn check_strained_small_rings(ctx: &LintContext<'_>, out: &mut Vec<StructureWarning>) {
    // 1. Triple bond inside any ring of size <= 7 (e.g. cyclohexyne, cycloheptyne).
    for bond in &ctx.scene.bonds {
        if bond.order != BondOrder::Triple {
            continue;
        }
        let (Some(a), Some(b)) = (ctx.atoms.get(&bond.begin), ctx.atoms.get(&bond.end)) else {
            continue;
        };
        if let Some(alt_edges) = ctx.shortest_path_len(
            bond.begin,
            bond.end,
            Some(bond.id),
            None,
            MAX_STRAINED_RING_SIZE - 1,
        ) {
            let ring_size = alt_edges + 1;
            if (3..=MAX_STRAINED_RING_SIZE).contains(&ring_size) {
                let (cx, cy) = midpoint(a.position, b.position);
                out.push(StructureWarning {
                    id: format!("geometry:strained_ring:triple:{}", bond.id),
                    code: "STRAINED_SMALL_RING".to_owned(),
                    severity: WarningSeverity::Warning,
                    category: WarningCategory::Geometry,
                    title: format!("Strained triple bond in {ring_size}-membered ring"),
                    message: format!(
                        "A linear sp-hybridized triple bond inside a {ring_size}-membered ring introduces severe angle strain (cyclooctyne is the smallest isolable cycloalkyne)."
                    ),
                    atom_ids: vec![bond.begin.to_string(), bond.end.to_string()],
                    bond_ids: vec![bond.id.to_string()],
                    x_pt: cx,
                    y_pt: cy,
                    can_auto_fix: false,
                    fix_hint: None,
                });
            }
        }
    }

    // 2. Endocyclic cumulated allene (=C=) inside any ring of size <= 7.
    for atom in &ctx.scene.atoms {
        if atom.element.trim() != "C" {
            continue;
        }
        let double_incs: Vec<&IncidentBond> = ctx
            .incidents(atom.id)
            .iter()
            .filter(|b| b.order == BondOrder::Double)
            .collect();
        if double_incs.len() < 2 {
            continue;
        }

        let mut smallest_allene_ring: Option<(usize, BondId, BondId)> = None;
        for i in 0..double_incs.len() {
            for j in (i + 1)..double_incs.len() {
                let b1 = double_incs[i];
                let b2 = double_incs[j];
                if b1.other == b2.other {
                    continue;
                }
                if let Some(alt_edges) = ctx.shortest_path_len(
                    b1.other,
                    b2.other,
                    None,
                    Some(atom.id),
                    MAX_STRAINED_RING_SIZE - 2,
                ) {
                    let ring_size = alt_edges + 2;
                    if (3..=MAX_STRAINED_RING_SIZE).contains(&ring_size) {
                        let (lo, hi) = if b1.bond_id < b2.bond_id {
                            (b1.bond_id, b2.bond_id)
                        } else {
                            (b2.bond_id, b1.bond_id)
                        };
                        if smallest_allene_ring.is_none_or(|(best, _, _)| ring_size < best) {
                            smallest_allene_ring = Some((ring_size, lo, hi));
                        }
                    }
                }
            }
        }

        if let Some((ring_size, lo, hi)) = smallest_allene_ring {
            out.push(StructureWarning {
                id: format!("geometry:strained_ring:allene:{}", atom.id),
                code: "STRAINED_SMALL_RING".to_owned(),
                severity: WarningSeverity::Warning,
                category: WarningCategory::Geometry,
                title: format!("Strained cyclic allene in {ring_size}-membered ring"),
                message: format!(
                    "A linear cumulated allene (=C=) inside a {ring_size}-membered ring introduces extreme angle strain."
                ),
                atom_ids: vec![atom.id.to_string()],
                bond_ids: vec![lo.to_string(), hi.to_string()],
                x_pt: atom.position.x,
                y_pt: atom.position.y,
                can_auto_fix: false,
                fix_hint: None,
            });
        }
    }
}

// ============================================================================
// Element Classification & Formatting Helpers
// ============================================================================

fn is_wedge_stereo(stereo: BondStereo) -> bool {
    matches!(stereo, BondStereo::SolidWedge | BondStereo::HashedWedge)
}

fn bond_order_code(order: BondOrder) -> u8 {
    match order {
        BondOrder::Single => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Quadruple => 4,
        BondOrder::Aromatic => 5,
    }
}

fn bond_order_label(order: BondOrder) -> &'static str {
    match order {
        BondOrder::Single => "single",
        BondOrder::Double => "double",
        BondOrder::Triple => "triple",
        BondOrder::Quadruple => "quadruple",
        BondOrder::Aromatic => "aromatic",
    }
}

fn format_charge(charge: i8) -> String {
    if charge == 0 {
        "0".to_owned()
    } else {
        format!("{charge:+}")
    }
}

fn midpoint(a: Point2D, b: Point2D) -> (f64, f64) {
    ((a.x + b.x) * 0.5, (a.y + b.y) * 0.5)
}

fn is_strict_organic_element(sym: &str) -> bool {
    matches!(
        sym,
        "C" | "H" | "D" | "T" | "N" | "O" | "F" | "Cl" | "Br" | "I" | "B" | "Si" | "P" | "S"
    )
}

fn is_generic_symbol(sym: &str) -> bool {
    if matches!(
        sym,
        "*" | "A"
            | "Q"
            | "X"
            | "M"
            | "L"
            | "R"
            | "Ar"
            | "Het"
            | "PG"
            | "Nu"
            | "LG"
            | "E"
            | "G"
            | "Z"
            | "FG"
            | "DG"
            | "EWG"
            | "EDG"
            | "Hal"
            | "Cat"
            | "Ln"
            | "Ph"
            | "Me"
            | "Et"
            | "Pr"
            | "iPr"
            | "Bu"
            | "tBu"
            | "Ac"
            | "Boc"
            | "Cbz"
            | "Fmoc"
            | "Bn"
            | "Bz"
            | "Ts"
            | "Ms"
            | "Tf"
            | "TMS"
            | "TBS"
            | "TIPS"
    ) {
        return true;
    }
    if let Some(rest) = sym.strip_prefix('R')
        && !rest.is_empty()
        && rest.chars().all(|c| {
            c.is_ascii_digit()
                || matches!(
                    c,
                    '⁰' | '¹'
                        | '²'
                        | '³'
                        | '⁴'
                        | '⁵'
                        | '⁶'
                        | '⁷'
                        | '⁸'
                        | '⁹'
                        | '₀'
                        | '₁'
                        | '₂'
                        | '₃'
                        | '₄'
                        | '₅'
                        | '₆'
                        | '₇'
                        | '₈'
                        | '₉'
                        | '\''
                        | '′'
                        | '"'
                        | '″'
                        | '_'
                        | '-'
                )
        })
    {
        return true;
    }
    false
}

/// Transition metals (d-block), lanthanides, and actinides.
fn is_transition_lanthanide_or_actinide_metal(sym: &str) -> bool {
    matches!(
        sym,
        // Transition metals
        "Sc" | "Ti" | "V" | "Cr" | "Mn" | "Fe" | "Co" | "Ni" | "Cu" | "Zn"
        | "Y" | "Zr" | "Nb" | "Mo" | "Tc" | "Ru" | "Rh" | "Pd" | "Ag" | "Cd"
        | "Hf" | "Ta" | "W" | "Re" | "Os" | "Ir" | "Pt" | "Au" | "Hg"
        | "Rf" | "Db" | "Sg" | "Bh" | "Hs" | "Mt" | "Ds" | "Rg" | "Cn"
        // Lanthanides
        | "La" | "Ce" | "Pr" | "Nd" | "Pm" | "Sm" | "Eu" | "Gd" | "Tb" | "Dy"
        | "Ho" | "Er" | "Tm" | "Yb" | "Lu"
        // Actinides
        | "Ac" | "Th" | "Pa" | "U" | "Np" | "Pu" | "Am" | "Cm" | "Bk" | "Cf"
        | "Es" | "Fm" | "Md" | "No" | "Lr"
    )
}

/// Metals, lanthanides, actinides, and heavier p-block elements allowed broader coordination.
fn is_metal_or_expanded_coordination(sym: &str) -> bool {
    is_transition_lanthanide_or_actinide_metal(sym)
        || matches!(
            sym,
            // Alkali & alkaline earth metals
            "Li" | "Na" | "K" | "Rb" | "Cs" | "Fr" | "Be" | "Mg" | "Ca" | "Sr" | "Ba" | "Ra"
            // Post-transition metals & heavier p-block metalloids/chalcogens
            | "Al" | "Ga" | "In" | "Tl" | "Nh" | "Ge" | "Sn" | "Pb" | "Fl"
            | "As" | "Sb" | "Bi" | "Mc" | "Se" | "Te" | "Po" | "Lv"
        )
}

fn is_bare_neutral_carbon(atom: &SceneAtom) -> bool {
    atom.element.trim() == "C"
        && atom.formal_charge == 0
        && atom.isotope.is_none()
        && atom.label_override.as_deref().is_none_or(|s| s.trim().is_empty())
        && atom.badge.is_none()
        && atom.radical_lobe.is_none()
        && atom.radical_electrons == 0
        && atom.explicit_h == 0
}

fn same_chemical_identity(a: &SceneAtom, b: &SceneAtom) -> bool {
    a.element.trim() == b.element.trim()
        && a.formal_charge == b.formal_charge
        && a.isotope == b.isotope
        && a.label_override.as_deref().map(str::trim)
            == b.label_override.as_deref().map(str::trim)
        && a.badge == b.badge
        && a.radical_lobe == b.radical_lobe
        && a.radical_electrons == b.radical_electrons
        && a.explicit_h == b.explicit_h
}

fn max_standard_valence_for_merge(atom: &SceneAtom) -> Option<u32> {
    let charge = atom.formal_charge;
    Some(match atom.element.trim() {
        "C" => 4_i32.saturating_sub(i32::from(charge).abs()).max(0) as u32,
        "H" | "D" | "T" => {
            if charge == 0 {
                1
            } else {
                0
            }
        }
        "N" => match charge {
            0 => 3,
            1 => 4,
            -1 => 2,
            -2 => 1,
            2 => 3,
            _ => 0,
        },
        "O" => match charge {
            0 => 2,
            1 => 3,
            -1 => 1,
            _ => 0,
        },
        "F" => match charge {
            0 => 1,
            1 => 2,
            _ => 0,
        },
        "Cl" | "Br" | "I" => match charge {
            0 => 1,
            1 => 2,
            _ => 0,
        },
        "B" => match charge {
            0 => 3,
            -1 => 4,
            1 => 2,
            _ => 0,
        },
        "Si" => match charge {
            0 => 4,
            -1 => 5,
            -2 => 6,
            1 => 3,
            _ => 0,
        },
        "P" => match charge {
            0 => 5,
            1 => 4,
            -1 => 6,
            _ => 0,
        },
        "S" => match charge {
            0 => 6,
            1 | -1 => 5,
            2 => 4,
            _ => 0,
        },
        _ => return None,
    })
}

/// Iterative Tarjan bridge-finding + ring-system component extraction (`O(V + E)`).
///
/// Returns `(atom -> ring_component_id, ring_component_id -> cyclomatic_number, atom -> ring_degree)`.
fn compute_ring_systems(
    atoms: &BTreeMap<AtomId, &SceneAtom>,
    adj: &BTreeMap<AtomId, Vec<IncidentBond>>,
) -> (
    BTreeMap<AtomId, usize>,
    BTreeMap<usize, usize>,
    BTreeMap<AtomId, usize>,
) {
    let mut disc: BTreeMap<AtomId, usize> = BTreeMap::new();
    let mut low: BTreeMap<AtomId, usize> = BTreeMap::new();
    let mut parent_bond: BTreeMap<AtomId, Option<BondId>> = BTreeMap::new();
    let mut bridges: BTreeSet<BondId> = BTreeSet::new();
    let mut timer = 0usize;

    for &start in atoms.keys() {
        if disc.contains_key(&start) {
            continue;
        }
        disc.insert(start, timer);
        low.insert(start, timer);
        timer += 1;
        parent_bond.insert(start, None);
        let mut stack: Vec<(AtomId, usize)> = vec![(start, 0)];

        while let Some((u, idx)) = stack.last_mut() {
            let u_id = *u;
            let incs = adj.get(&u_id).map_or(&[][..], Vec::as_slice);
            if *idx < incs.len() {
                let inc = incs[*idx];
                *idx += 1;
                if parent_bond.get(&u_id).copied().flatten() == Some(inc.bond_id) {
                    continue;
                }
                if let Some(&d_other) = disc.get(&inc.other) {
                    if let Some(lu) = low.get_mut(&u_id) {
                        *lu = (*lu).min(d_other);
                    }
                } else {
                    disc.insert(inc.other, timer);
                    low.insert(inc.other, timer);
                    timer += 1;
                    parent_bond.insert(inc.other, Some(inc.bond_id));
                    stack.push((inc.other, 0));
                }
            } else {
                stack.pop();
                if let Some(&(parent, _)) = stack.last() {
                    let lu = low[&u_id];
                    if let Some(lp) = low.get_mut(&parent) {
                        *lp = (*lp).min(lu);
                    }
                    if lu > disc[&parent]
                        && let Some(Some(bid)) = parent_bond.get(&u_id)
                    {
                        bridges.insert(*bid);
                    }
                }
            }
        }
    }

    // Build ring-edge adjacency (all edges except bridges).
    let mut ring_adj: BTreeMap<AtomId, Vec<AtomId>> = BTreeMap::new();
    for (&u, incs) in adj {
        for inc in incs {
            if !bridges.contains(&inc.bond_id) {
                ring_adj.entry(u).or_default().push(inc.other);
            }
        }
    }

    let mut ring_degree: BTreeMap<AtomId, usize> = BTreeMap::new();
    for (&u, nbrs) in &ring_adj {
        ring_degree.insert(u, nbrs.len());
    }

    let mut ring_component: BTreeMap<AtomId, usize> = BTreeMap::new();
    let mut ring_component_cyclomatic: BTreeMap<usize, usize> = BTreeMap::new();
    let mut next_cid = 0usize;

    for &start in ring_adj.keys() {
        if ring_component.contains_key(&start) {
            continue;
        }
        let cid = next_cid;
        next_cid += 1;
        let mut queue = VecDeque::new();
        ring_component.insert(start, cid);
        queue.push_back(start);
        let mut v_cnt = 0usize;
        let mut deg_sum = 0usize;
        while let Some(u) = queue.pop_front() {
            v_cnt += 1;
            if let Some(nbrs) = ring_adj.get(&u) {
                deg_sum += nbrs.len();
                for &v in nbrs {
                    if let std::collections::btree_map::Entry::Vacant(e) = ring_component.entry(v) {
                        e.insert(cid);
                        queue.push_back(v);
                    }
                }
            }
        }
        let e_cnt = deg_sum / 2;
        let cyclomatic = e_cnt.saturating_add(1).saturating_sub(v_cnt);
        ring_component_cyclomatic.insert(cid, cyclomatic);
    }

    (ring_component, ring_component_cyclomatic, ring_degree)
}

fn is_main_group_element(sym: &str) -> bool {
    matches!(
        sym,
        "H" | "D"
            | "T"
            | "He"
            | "Li"
            | "Be"
            | "B"
            | "C"
            | "N"
            | "O"
            | "F"
            | "Ne"
            | "Na"
            | "Mg"
            | "Al"
            | "Si"
            | "P"
            | "S"
            | "Cl"
            | "Ar"
            | "K"
            | "Ca"
            | "Ga"
            | "Ge"
            | "As"
            | "Se"
            | "Br"
            | "Kr"
            | "Rb"
            | "Sr"
            | "In"
            | "Sn"
            | "Sb"
            | "Te"
            | "I"
            | "Xe"
            | "Cs"
            | "Ba"
            | "Tl"
            | "Pb"
            | "Bi"
            | "Po"
            | "At"
            | "Rn"
    )
}

// ============================================================================
// Comprehensive Unit Tests (Zero False Positives + Every Rule Detected)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ids::SuperatomId;
    use crate::scene::{SceneBond, SuperatomGroup, SuperatomSubgraph};
    use crate::scheme::RingCrossingBond;

    const L: f64 = 14.4;

    fn regular_polygon_coords(n: usize, bond_len: f64, cx: f64, cy: f64) -> Vec<(f64, f64)> {
        let r = bond_len / (2.0 * (PI / n as f64).sin());
        (0..n)
            .map(|i| {
                let angle = PI / 2.0 + 2.0 * PI * (i as f64) / (n as f64);
                (cx + r * angle.cos(), cy + r * angle.sin())
            })
            .collect()
    }

    fn build_benzene(aromatic: bool) -> SceneGraph {
        let mut g = SceneGraph::default();
        let coords = regular_polygon_coords(6, L, 0.0, 0.0);
        for (i, &(x, y)) in coords.iter().enumerate() {
            let mut c = SceneAtom::new(AtomId((i + 1) as u64), "C", x, y);
            c.implicit_h = 1;
            g.atoms.push(c);
        }
        for i in 0..6 {
            let order = if aromatic {
                BondOrder::Aromatic
            } else if i % 2 == 0 {
                BondOrder::Double
            } else {
                BondOrder::Single
            };
            g.bonds.push(SceneBond::new(
                BondId((i + 1) as u64),
                AtomId((i + 1) as u64),
                AtomId(((i + 1) % 6 + 1) as u64),
                order,
            ));
        }
        g
    }

    fn unit_dir(from: Point2D, to: Point2D) -> (f64, f64) {
        let dx = to.x - from.x;
        let dy = to.y - from.y;
        let d = dx.hypot(dy);
        (dx / d, dy / d)
    }

    fn rot(dx: f64, dy: f64, deg: f64) -> (f64, f64) {
        let r = deg.to_radians();
        (dx * r.cos() - dy * r.sin(), dx * r.sin() + dy * r.cos())
    }

    // ---- Zero-False-Positive Scientific Chemistry Tests ----

    #[test]
    fn zero_warnings_on_benzene_kekule_and_aromatic() {
        let rep_kekule = lint_scene(&build_benzene(false));
        assert_eq!(rep_kekule.warnings, vec![], "Kekule benzene must have 0 warnings");

        let rep_arom = lint_scene(&build_benzene(true));
        assert_eq!(rep_arom.warnings, vec![], "Aromatic benzene must have 0 warnings");
    }

    #[test]
    fn zero_warnings_on_aspirin() {
        let mut g = build_benzene(false);
        // C1 = a_1 (top), C2 = a_2 (upper-left)
        g.atoms[0].implicit_h = 0;
        g.atoms[1].implicit_h = 0;

        let c1 = g.atoms[0].position;
        let c2 = g.atoms[1].position;

        // Carboxylic acid at C1 (outward straight up)
        let c7 = Point2D::new(c1.x, c1.y + L);
        let (o8x, o8y) = rot(0.0, L, -60.0);
        let (o9x, o9y) = rot(0.0, L, 60.0);
        g.atoms.push(SceneAtom::new(AtomId(7), "C", c7.x, c7.y));
        g.atoms.push(SceneAtom::new(AtomId(8), "O", c7.x + o8x, c7.y + o8y));
        let mut oh = SceneAtom::new(AtomId(9), "O", c7.x + o9x, c7.y + o9y);
        oh.implicit_h = 1;
        g.atoms.push(oh);
        g.bonds.push(SceneBond::new(BondId(7), AtomId(1), AtomId(7), BondOrder::Single));
        g.bonds.push(SceneBond::new(BondId(8), AtomId(7), AtomId(8), BondOrder::Double));
        g.bonds.push(SceneBond::new(BondId(9), AtomId(7), AtomId(9), BondOrder::Single));

        // Acetoxy group -O-C(=O)-CH3 at C2 (outward along radial vector from origin)
        let (ux, uy) = unit_dir(Point2D::new(0.0, 0.0), c2);
        let o10 = Point2D::new(c2.x + ux * L, c2.y + uy * L);
        let (d11x, d11y) = rot(ux * L, uy * L, 60.0);
        let c11 = Point2D::new(o10.x + d11x, o10.y + d11y);
        let (d12x, d12y) = rot(d11x, d11y, -60.0);
        let (d13x, d13y) = rot(d11x, d11y, 60.0);
        g.atoms.push(SceneAtom::new(AtomId(10), "O", o10.x, o10.y));
        g.atoms.push(SceneAtom::new(AtomId(11), "C", c11.x, c11.y));
        g.atoms.push(SceneAtom::new(AtomId(12), "O", c11.x + d12x, c11.y + d12y));
        let mut me = SceneAtom::new(AtomId(13), "C", c11.x + d13x, c11.y + d13y);
        me.implicit_h = 3;
        g.atoms.push(me);
        g.bonds.push(SceneBond::new(BondId(10), AtomId(2), AtomId(10), BondOrder::Single));
        g.bonds.push(SceneBond::new(BondId(11), AtomId(10), AtomId(11), BondOrder::Single));
        g.bonds.push(SceneBond::new(BondId(12), AtomId(11), AtomId(12), BondOrder::Double));
        g.bonds.push(SceneBond::new(BondId(13), AtomId(11), AtomId(13), BondOrder::Single));

        let rep = lint_scene(&g);
        assert_eq!(rep.warnings, vec![], "Aspirin must produce 0 warnings");
    }

    #[test]
    fn zero_warnings_on_s_ibuprofen_with_valid_wedge() {
        let mut g = build_benzene(true);
        // Para positions: a_1 (top, 90 deg) and a_4 (bottom, 270 deg).
        g.atoms[0].implicit_h = 0;
        g.atoms[3].implicit_h = 0;
        let c1 = g.atoms[0].position;
        let c4 = g.atoms[3].position;

        // Chiral alpha-carbon at top: Ph - CH(Me) - COOH
        let chiral_pos = Point2D::new(c1.x, c1.y + L);
        let mut chiral = SceneAtom::new(AtomId(7), "C", chiral_pos.x, chiral_pos.y);
        chiral.implicit_h = 1;
        g.atoms.push(chiral);

        // Methyl (solid wedge from chiral C -> Me) at +60 deg from +Y
        let (mex, mey) = rot(0.0, L, 60.0);
        let mut me = SceneAtom::new(AtomId(8), "C", chiral_pos.x + mex, chiral_pos.y + mey);
        me.implicit_h = 3;
        g.atoms.push(me);

        // Carboxyl C at -60 deg from +Y
        let (cx, cy) = rot(0.0, L, -60.0);
        let cooh_c = Point2D::new(chiral_pos.x + cx, chiral_pos.y + cy);
        g.atoms.push(SceneAtom::new(AtomId(9), "C", cooh_c.x, cooh_c.y));
        let (o1x, o1y) = rot(cx, cy, 60.0);
        let (o2x, o2y) = rot(cx, cy, -60.0);
        g.atoms.push(SceneAtom::new(AtomId(10), "O", cooh_c.x + o1x, cooh_c.y + o1y));
        let mut oh = SceneAtom::new(AtomId(11), "O", cooh_c.x + o2x, cooh_c.y + o2y);
        oh.implicit_h = 1;
        g.atoms.push(oh);

        g.bonds.push(SceneBond::new(BondId(7), AtomId(1), AtomId(7), BondOrder::Single));
        let mut wedge = SceneBond::new(BondId(8), AtomId(7), AtomId(8), BondOrder::Single);
        wedge.stereo = BondStereo::SolidWedge;
        g.bonds.push(wedge);
        g.bonds.push(SceneBond::new(BondId(9), AtomId(7), AtomId(9), BondOrder::Single));
        g.bonds.push(SceneBond::new(BondId(10), AtomId(9), AtomId(10), BondOrder::Double));
        g.bonds.push(SceneBond::new(BondId(11), AtomId(9), AtomId(11), BondOrder::Single));

        // Isobutyl chain at bottom (a_4): -CH2-CH(Me)2
        let ch2_pos = Point2D::new(c4.x, c4.y - L);
        let mut ch2 = SceneAtom::new(AtomId(12), "C", ch2_pos.x, ch2_pos.y);
        ch2.implicit_h = 2;
        let (chx, chy) = rot(0.0, -L, 60.0);
        let ch_pos = Point2D::new(ch2_pos.x + chx, ch2_pos.y + chy);
        let mut ch = SceneAtom::new(AtomId(13), "C", ch_pos.x, ch_pos.y);
        ch.implicit_h = 1;
        let (m1x, m1y) = rot(chx, chy, 60.0);
        let (m2x, m2y) = rot(chx, chy, -60.0);
        let mut m1 = SceneAtom::new(AtomId(14), "C", ch_pos.x + m1x, ch_pos.y + m1y);
        m1.implicit_h = 3;
        let mut m2 = SceneAtom::new(AtomId(15), "C", ch_pos.x + m2x, ch_pos.y + m2y);
        m2.implicit_h = 3;
        g.atoms.extend([ch2, ch, m1, m2]);
        g.bonds.push(SceneBond::new(BondId(12), AtomId(4), AtomId(12), BondOrder::Single));
        g.bonds.push(SceneBond::new(BondId(13), AtomId(12), AtomId(13), BondOrder::Single));
        g.bonds.push(SceneBond::new(BondId(14), AtomId(13), AtomId(14), BondOrder::Single));
        g.bonds.push(SceneBond::new(BondId(15), AtomId(13), AtomId(15), BondOrder::Single));

        let rep = lint_scene(&g);
        assert_eq!(rep.warnings, vec![], "(S)-Ibuprofen must produce 0 warnings");
    }

    #[test]
    fn zero_warnings_on_nitrobenzene_zwitterion() {
        let mut g = build_benzene(true);
        g.atoms[0].implicit_h = 0;
        let c1 = g.atoms[0].position;
        let n_pos = Point2D::new(c1.x, c1.y + L);
        let mut n = SceneAtom::new(AtomId(7), "N", n_pos.x, n_pos.y);
        n.formal_charge = 1;
        let (o1x, o1y) = rot(0.0, L, -60.0);
        let (o2x, o2y) = rot(0.0, L, 60.0);
        let o1 = SceneAtom::new(AtomId(8), "O", n_pos.x + o1x, n_pos.y + o1y);
        let mut o2 = SceneAtom::new(AtomId(9), "O", n_pos.x + o2x, n_pos.y + o2y);
        o2.formal_charge = -1;
        g.atoms.extend([n, o1, o2]);
        g.bonds.push(SceneBond::new(BondId(7), AtomId(1), AtomId(7), BondOrder::Single));
        g.bonds.push(SceneBond::new(BondId(8), AtomId(7), AtomId(8), BondOrder::Double));
        g.bonds.push(SceneBond::new(BondId(9), AtomId(7), AtomId(9), BondOrder::Single));

        let rep = lint_scene(&g);
        assert_eq!(rep.warnings, vec![], "Zwitterionic nitrobenzene must produce 0 warnings");
    }

    #[test]
    fn zero_warnings_on_sulfone_phosphate_borate() {
        // Dimethyl sulfone (Me-SO2-Me)
        let mut sulfone = SceneGraph::default();
        sulfone.atoms.extend([
            SceneAtom::new(AtomId(1), "S", 0.0, 0.0),
            SceneAtom::new(AtomId(2), "C", -L, 0.0),
            SceneAtom::new(AtomId(3), "C", L, 0.0),
            SceneAtom::new(AtomId(4), "O", 0.0, L),
            SceneAtom::new(AtomId(5), "O", 0.0, -L),
        ]);
        sulfone.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
            SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single),
            SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Double),
            SceneBond::new(BondId(4), AtomId(1), AtomId(5), BondOrder::Double),
        ]);
        assert_eq!(lint_scene(&sulfone).warnings, vec![], "Sulfone must have 0 warnings");

        // Phosphate (PO4^3-)
        let mut po4 = SceneGraph::default();
        let mut o2 = SceneAtom::new(AtomId(3), "O", L, 0.0);
        o2.formal_charge = -1;
        let mut o3 = SceneAtom::new(AtomId(4), "O", -L, 0.0);
        o3.formal_charge = -1;
        let mut o4 = SceneAtom::new(AtomId(5), "O", 0.0, -L);
        o4.formal_charge = -1;
        po4.atoms.extend([
            SceneAtom::new(AtomId(1), "P", 0.0, 0.0),
            SceneAtom::new(AtomId(2), "O", 0.0, L),
            o2,
            o3,
            o4,
        ]);
        po4.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Double),
            SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single),
            SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single),
            SceneBond::new(BondId(4), AtomId(1), AtomId(5), BondOrder::Single),
        ]);
        assert_eq!(lint_scene(&po4).warnings, vec![], "Phosphate must have 0 warnings");

        // Tetrafluoroborate (BF4-)
        let mut bf4 = SceneGraph::default();
        let mut b = SceneAtom::new(AtomId(1), "B", 0.0, 0.0);
        b.formal_charge = -1;
        bf4.atoms.extend([
            b,
            SceneAtom::new(AtomId(2), "F", 0.0, L),
            SceneAtom::new(AtomId(3), "F", L, 0.0),
            SceneAtom::new(AtomId(4), "F", 0.0, -L),
            SceneAtom::new(AtomId(5), "F", -L, 0.0),
        ]);
        bf4.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
            SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single),
            SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single),
            SceneBond::new(BondId(4), AtomId(1), AtomId(5), BondOrder::Single),
        ]);
        assert_eq!(lint_scene(&bf4).warnings, vec![], "Borate BF4- must have 0 warnings");
    }

    #[test]
    fn zero_warnings_on_organometallic_catalysts_and_r_groups() {
        // Octahedral Ir(III) & square-planar Pd(II) complexes with 6 and 4 ligands + wedges.
        let mut cat = SceneGraph::default();
        let mut ir = SceneAtom::new(AtomId(1), "Ir", 0.0, 0.0);
        ir.formal_charge = 3;
        cat.atoms.push(ir);
        for i in 0..6 {
            let ang = (i as f64) * 60.0 * PI / 180.0;
            let mut l = SceneAtom::new(
                AtomId((i + 2) as u64),
                if i % 2 == 0 { "N" } else { "C" },
                L * ang.cos(),
                L * ang.sin(),
            );
            l.label_override = Some("L".to_owned());
            cat.atoms.push(l);
            let mut bond = SceneBond::new(
                BondId((i + 1) as u64),
                AtomId(1),
                AtomId((i + 2) as u64),
                BondOrder::Single,
            );
            if i == 0 {
                bond.stereo = BondStereo::SolidWedge;
            }
            cat.bonds.push(bond);
        }

        // PdCl2(PMe3)2 offset to the right
        let pd_x = 80.0;
        cat.atoms.extend([
            SceneAtom::new(AtomId(20), "Pd", pd_x, 0.0),
            SceneAtom::new(AtomId(21), "Cl", pd_x - L, 0.0),
            SceneAtom::new(AtomId(22), "Cl", pd_x + L, 0.0),
            SceneAtom::new(AtomId(23), "P", pd_x, L),
            SceneAtom::new(AtomId(24), "P", pd_x, -L),
        ]);
        cat.bonds.extend([
            SceneBond::new(BondId(20), AtomId(20), AtomId(21), BondOrder::Single),
            SceneBond::new(BondId(21), AtomId(20), AtomId(22), BondOrder::Single),
            SceneBond::new(BondId(22), AtomId(20), AtomId(23), BondOrder::Single),
            SceneBond::new(BondId(23), AtomId(20), AtomId(24), BondOrder::Single),
        ]);
        assert_eq!(lint_scene(&cat).warnings, vec![], "Pd/Ir organometallic catalysts must have 0 warnings");

        // R-group generic (R¹, PG, and collapsed Boc superatom)
        let mut r_scene = build_benzene(true);
        let c1 = r_scene.atoms[0].position;
        let c3 = r_scene.atoms[2].position;
        let c5 = r_scene.atoms[4].position;

        let mut r1 = SceneAtom::new(AtomId(7), "R¹", c1.x, c1.y + L);
        r1.label_override = Some("R¹".to_owned());
        let (u3x, u3y) = unit_dir(Point2D::new(0.0, 0.0), c3);
        let mut pg = SceneAtom::new(AtomId(8), "C", c3.x + u3x * L, c3.y + u3y * L);
        pg.label_override = Some("PG".to_owned());
        let (u5x, u5y) = unit_dir(Point2D::new(0.0, 0.0), c5);
        let sup_attach = SceneAtom::new(AtomId(9), "*", c5.x + u5x * L, c5.y + u5y * L);
        r_scene.atoms.extend([r1, pg, sup_attach]);
        r_scene.bonds.extend([
            SceneBond::new(BondId(7), AtomId(1), AtomId(7), BondOrder::Single),
            SceneBond::new(BondId(8), AtomId(3), AtomId(8), BondOrder::Single),
            SceneBond::new(BondId(9), AtomId(5), AtomId(9), BondOrder::Single),
        ]);
        r_scene.superatoms.push(SuperatomGroup {
            id: SuperatomId(1),
            attachment_atom: AtomId(9),
            display_formula: "Boc".to_owned(),
            collapsed: true,
            auto_rtl: true,
            internal_subgraph: SuperatomSubgraph {
                atoms: vec![SceneAtom::new(AtomId(100), "C", 0.0, 0.0)],
                bonds: Vec::new(),
                internal_attachment_atom: AtomId(100),
            },
        });
        assert_eq!(lint_scene(&r_scene).warnings, vec![], "R¹ / PG / Boc superatom scene must have 0 warnings");
    }

    #[test]
    fn zero_warnings_on_aromatic_heterocycles_and_naphthalene_and_cyclooctyne() {
        // Aromatic pyrrole NH (5-membered aromatic ring + explicit H)
        let mut pyrrole = SceneGraph::default();
        let coords = regular_polygon_coords(5, L, 0.0, 0.0);
        for (i, &(x, y)) in coords.iter().enumerate() {
            let mut a = SceneAtom::new(AtomId((i + 1) as u64), if i == 0 { "N" } else { "C" }, x, y);
            if i == 0 {
                a.explicit_h = 1;
            }
            pyrrole.atoms.push(a);
        }
        for i in 0..5 {
            pyrrole.bonds.push(SceneBond::new(
                BondId((i + 1) as u64),
                AtomId((i + 1) as u64),
                AtomId(((i + 1) % 5 + 1) as u64),
                BondOrder::Aromatic,
            ));
        }
        assert_eq!(lint_scene(&pyrrole).warnings, vec![], "Aromatic pyrrole NH must have 0 warnings");

        // Aromatic pyridine
        let mut pyridine = build_benzene(true);
        pyridine.atoms[0].element = "N".to_owned();
        pyridine.atoms[0].implicit_h = 0;
        assert_eq!(lint_scene(&pyridine).warnings, vec![], "Aromatic pyridine must have 0 warnings");

        // Cyclooctyne (8-membered ring with triple bond is isolable -> no strained small ring warning)
        let mut octyne = SceneGraph::default();
        let oct_coords = regular_polygon_coords(8, L, 0.0, 0.0);
        for (i, &(x, y)) in oct_coords.iter().enumerate() {
            octyne.atoms.push(SceneAtom::new(AtomId((i + 1) as u64), "C", x, y));
        }
        for i in 0..8 {
            octyne.bonds.push(SceneBond::new(
                BondId((i + 1) as u64),
                AtomId((i + 1) as u64),
                AtomId(((i + 1) % 8 + 1) as u64),
                if i == 0 { BondOrder::Triple } else { BondOrder::Single },
            ));
        }
        assert_eq!(lint_scene(&octyne).warnings, vec![], "Cyclooctyne (8-ring) must have 0 warnings");
    }

    // ---- Rule Detection Tests: Valence & Formal Charge ----

    #[test]
    fn detects_pentavalent_carbon() {
        let mut g = SceneGraph::default();
        g.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
        for i in 0..5 {
            let ang = (i as f64) * 72.0 * PI / 180.0;
            g.atoms.push(SceneAtom::new(
                AtomId((i + 2) as u64),
                "C",
                L * ang.cos(),
                L * ang.sin(),
            ));
            g.bonds.push(SceneBond::new(
                BondId((i + 1) as u64),
                AtomId(1),
                AtomId((i + 2) as u64),
                BondOrder::Single,
            ));
        }
        let rep = lint_scene(&g);
        assert_eq!(rep.error_count, 1);
        let w = &rep.warnings[0];
        assert_eq!(w.code, "VALENCE_EXCEEDED");
        assert_eq!(w.severity, WarningSeverity::Error);
        assert_eq!(w.category, WarningCategory::Valence);
        assert!(w.title.contains("Pentavalent carbon"));
        assert_eq!(w.atom_ids, vec!["a_1"]);
        assert!(!w.can_auto_fix);
    }

    #[test]
    fn detects_neutral_4_bond_nitrogen_with_autofix_and_pentavalent_nitrogen() {
        // 4-bond neutral N (missing +1 charge)
        let mut g4 = SceneGraph::default();
        g4.atoms.extend([
            SceneAtom::new(AtomId(1), "N", 0.0, 0.0),
            SceneAtom::new(AtomId(2), "C", L, 0.0),
            SceneAtom::new(AtomId(3), "C", -L, 0.0),
            SceneAtom::new(AtomId(4), "C", 0.0, L),
            SceneAtom::new(AtomId(5), "C", 0.0, -L),
        ]);
        g4.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
            SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single),
            SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single),
            SceneBond::new(BondId(4), AtomId(1), AtomId(5), BondOrder::Single),
        ]);
        let rep4 = lint_scene(&g4);
        assert_eq!(rep4.error_count, 1);
        let w4 = &rep4.warnings[0];
        assert_eq!(w4.code, "HYPERVALENT_NITROGEN");
        assert_eq!(w4.severity, WarningSeverity::Error);
        assert_eq!(w4.title, "Neutral nitrogen has 4 bonds");
        assert!(w4.can_auto_fix);
        assert_eq!(w4.fix_hint.as_deref(), Some("Add +1 formal charge"));

        // Pentavalent nitro R-N(=O)=O
        let mut g5 = SceneGraph::default();
        g5.atoms.extend([
            SceneAtom::new(AtomId(1), "N", 0.0, 0.0),
            SceneAtom::new(AtomId(2), "C", -L, 0.0),
            SceneAtom::new(AtomId(3), "O", L * 0.5, L * 0.866),
            SceneAtom::new(AtomId(4), "O", L * 0.5, -L * 0.866),
        ]);
        g5.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
            SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Double),
            SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Double),
        ]);
        let rep5 = lint_scene(&g5);
        assert_eq!(rep5.error_count, 1);
        let w5 = &rep5.warnings[0];
        assert_eq!(w5.code, "VALENCE_EXCEEDED");
        assert_eq!(w5.title, "Pentavalent nitrogen (5 bonds)");
        assert!(!w5.can_auto_fix);
    }

    #[test]
    fn detects_neutral_3_bond_oxygen_and_halogen_and_extreme_charge() {
        let mut g = SceneGraph::default();
        g.atoms.extend([
            SceneAtom::new(AtomId(1), "O", 0.0, 0.0),
            SceneAtom::new(AtomId(2), "C", -L, 0.0),
            SceneAtom::new(AtomId(3), "C", L * 0.5, L * 0.866),
            SceneAtom::new(AtomId(4), "C", L * 0.5, -L * 0.866),
        ]);
        g.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
            SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single),
            SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single),
        ]);
        let rep = lint_scene(&g);
        assert_eq!(rep.error_count, 1);
        assert_eq!(rep.warnings[0].code, "VALENCE_EXCEEDED");
        assert!(rep.warnings[0].message.contains("oxonium"));

        // Neutral divalent Cl (illegal without +1 charge)
        let mut cl_g = SceneGraph::default();
        cl_g.atoms.extend([
            SceneAtom::new(AtomId(1), "Cl", 0.0, 0.0),
            SceneAtom::new(AtomId(2), "C", -L, 0.0),
            SceneAtom::new(AtomId(3), "C", L, 0.0),
        ]);
        cl_g.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
            SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single),
        ]);
        let cl_rep = lint_scene(&cl_g);
        assert_eq!(cl_rep.error_count, 1);
        assert_eq!(cl_rep.warnings[0].code, "VALENCE_EXCEEDED");

        // Extreme formal charge on main-group atom
        let mut ch_g = SceneGraph::default();
        let mut c = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
        c.formal_charge = 4;
        ch_g.atoms.push(c);
        let ch_rep = lint_scene(&ch_g);
        assert_eq!(ch_rep.warning_count, 1);
        assert_eq!(ch_rep.warnings[0].code, "EXTREME_FORMAL_CHARGE");
        assert_eq!(ch_rep.warnings[0].category, WarningCategory::Charge);
    }

    // ---- Rule Detection Tests: Stereochemistry ----

    #[test]
    fn detects_wedge_on_double_bond_with_autofix() {
        let mut g = SceneGraph::default();
        g.atoms.extend([
            SceneAtom::new(AtomId(1), "C", 0.0, 0.0),
            SceneAtom::new(AtomId(2), "C", L, 0.0),
        ]);
        let mut b = SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Double);
        b.stereo = BondStereo::SolidWedge;
        g.bonds.push(b);

        let rep = lint_scene(&g);
        assert_eq!(rep.error_count, 1);
        let w = &rep.warnings[0];
        assert_eq!(w.code, "WEDGE_ON_DOUBLE_BOND");
        assert_eq!(w.severity, WarningSeverity::Error);
        assert!(w.can_auto_fix);
        assert_eq!(w.fix_hint.as_deref(), Some("Clear wedge on multiple bond"));
    }

    #[test]
    fn detects_reversed_wedge_direction_with_autofix() {
        let mut g = SceneGraph::default();
        // Stereocenter a_1 (deg 3, sp3) with wedge drawn BACKWARDS from terminal F (a_2) to a_1.
        let mut c = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
        c.implicit_h = 1;
        g.atoms.extend([
            c,
            SceneAtom::new(AtomId(2), "F", 0.0, L),
            SceneAtom::new(AtomId(3), "Cl", -L * 0.866, -L * 0.5),
            SceneAtom::new(AtomId(4), "Br", L * 0.866, -L * 0.5),
        ]);
        let mut rev = SceneBond::new(BondId(1), AtomId(2), AtomId(1), BondOrder::Single);
        rev.stereo = BondStereo::SolidWedge;
        g.bonds.extend([
            rev,
            SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single),
            SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single),
        ]);

        let rep = lint_scene(&g);
        assert_eq!(rep.warnings.len(), 1);
        let w = &rep.warnings[0];
        assert_eq!(w.code, "REVERSED_WEDGE_DIRECTION");
        assert_eq!(w.severity, WarningSeverity::Warning);
        assert!(w.can_auto_fix);
        assert_eq!(w.fix_hint.as_deref(), Some("Flip wedge direction"));
    }

    #[test]
    fn detects_wedge_on_sp2_carbon_with_autofix() {
        let mut g = SceneGraph::default();
        g.atoms.extend([
            SceneAtom::new(AtomId(1), "C", 0.0, 0.0),
            SceneAtom::new(AtomId(2), "C", L, 0.0),
            SceneAtom::new(AtomId(3), "F", -L * 0.5, L * 0.866),
            SceneAtom::new(AtomId(4), "Cl", -L * 0.5, -L * 0.866),
        ]);
        let mut w_bond = SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single);
        w_bond.stereo = BondStereo::HashedWedge;
        g.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Double),
            w_bond,
            SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single),
        ]);

        let rep = lint_scene(&g);
        assert_eq!(rep.warnings.len(), 1);
        let w = &rep.warnings[0];
        assert_eq!(w.code, "WEDGE_ON_SP2");
        assert!(w.can_auto_fix);
        assert_eq!(w.fix_hint.as_deref(), Some("Remove wedge on sp²/sp center"));
    }

    #[test]
    fn detects_wedge_on_non_stereogenic_ch2_and_gem_dimethyl() {
        // CH2 (deg 2) with wedge
        let mut g_ch2 = SceneGraph::default();
        let mut c2 = SceneAtom::new(AtomId(2), "C", L, 0.0);
        c2.implicit_h = 2;
        g_ch2.atoms.extend([
            SceneAtom::new(AtomId(1), "C", 0.0, 0.0),
            c2,
            SceneAtom::new(AtomId(3), "O", 2.0 * L, 0.0),
        ]);
        let mut w_bond = SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Single);
        w_bond.stereo = BondStereo::SolidWedge;
        g_ch2.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
            w_bond,
        ]);
        let rep = lint_scene(&g_ch2);
        assert_eq!(rep.warnings.len(), 1);
        assert_eq!(rep.warnings[0].code, "WEDGE_ON_NON_STEREOGENIC");
        assert!(rep.warnings[0].can_auto_fix);

        // Isopropanol CH(Me)2OH (deg 3, two identical terminal Me neighbors)
        let mut g_ipr = SceneGraph::default();
        let mut center = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
        center.implicit_h = 1;
        g_ipr.atoms.extend([
            center,
            SceneAtom::new(AtomId(2), "O", 0.0, L),
            SceneAtom::new(AtomId(3), "C", -L * 0.866, -L * 0.5),
            SceneAtom::new(AtomId(4), "C", L * 0.866, -L * 0.5),
        ]);
        let mut wb = SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single);
        wb.stereo = BondStereo::SolidWedge;
        g_ipr.bonds.extend([
            wb,
            SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single),
            SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single),
        ]);
        let rep_ipr = lint_scene(&g_ipr);
        assert_eq!(rep_ipr.warnings.len(), 1);
        assert_eq!(rep_ipr.warnings[0].code, "WEDGE_ON_NON_STEREOGENIC");
        assert!(rep_ipr.warnings[0].can_auto_fix);
    }

    #[test]
    fn detects_conflicting_stereo_wedges_and_collinear_stereocenter() {
        // 3 wedges on one tetrahedral center -> CONFLICTING_STEREO_WEDGES (Error)
        let mut g3 = SceneGraph::default();
        g3.atoms.extend([
            SceneAtom::new(AtomId(1), "C", 0.0, 0.0),
            SceneAtom::new(AtomId(2), "F", 0.0, L),
            SceneAtom::new(AtomId(3), "Cl", L, 0.0),
            SceneAtom::new(AtomId(4), "Br", 0.0, -L),
            SceneAtom::new(AtomId(5), "I", -L, 0.0),
        ]);
        let mut b1 = SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single);
        b1.stereo = BondStereo::SolidWedge;
        let mut b2 = SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single);
        b2.stereo = BondStereo::HashedWedge;
        let mut b3 = SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single);
        b3.stereo = BondStereo::SolidWedge;
        let b4 = SceneBond::new(BondId(4), AtomId(1), AtomId(5), BondOrder::Single);
        g3.bonds.extend([b1, b2, b3, b4]);

        let rep3 = lint_scene(&g3);
        assert_eq!(rep3.error_count, 1);
        assert_eq!(rep3.warnings[0].code, "CONFLICTING_STEREO_WEDGES");
        assert_eq!(rep3.warnings[0].severity, WarningSeverity::Error);

        // Degree-3 stereocenter with two collinear (180 deg) planar bonds -> COLLINEAR_STEREOCENTER
        let mut g_col = SceneGraph::default();
        let mut c = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
        c.implicit_h = 1;
        g_col.atoms.extend([
            c,
            SceneAtom::new(AtomId(2), "F", -L, 0.0),
            SceneAtom::new(AtomId(3), "Cl", L, 0.0),
            SceneAtom::new(AtomId(4), "Br", 0.0, L),
        ]);
        let mut wb = SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single);
        wb.stereo = BondStereo::SolidWedge;
        g_col.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
            SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single),
            wb,
        ]);
        let rep_col = lint_scene(&g_col);
        assert_eq!(rep_col.warning_count, 1);
        assert_eq!(rep_col.warnings[0].code, "COLLINEAR_STEREOCENTER");
    }

    // ---- Rule Detection Tests: 2D Drawing & Geometry Hygiene ----

    #[test]
    fn detects_overlapping_unbonded_atoms_with_autofix() {
        let mut g = SceneGraph::default();
        g.atoms.extend([
            SceneAtom::new(AtomId(5), "C", 10.0, 10.0),
            SceneAtom::new(AtomId(2), "C", 11.5, 10.5),
        ]);
        let rep = lint_scene(&g);
        assert_eq!(rep.warning_count, 1);
        let w = &rep.warnings[0];
        assert_eq!(w.code, "OVERLAPPING_ATOMS");
        assert_eq!(w.id, "geometry:overlap:a_2:a_5");
        assert_eq!(w.atom_ids, vec!["a_2", "a_5"]);
        assert!(w.can_auto_fix);
        assert_eq!(w.fix_hint.as_deref(), Some("Merge overlapping atoms"));
    }

    #[test]
    fn detects_zero_length_bond() {
        let mut g = SceneGraph::default();
        g.atoms.extend([
            SceneAtom::new(AtomId(1), "C", 0.0, 0.0),
            SceneAtom::new(AtomId(2), "C", 0.5, 0.5),
        ]);
        g.bonds.push(SceneBond::new(
            BondId(1),
            AtomId(1),
            AtomId(2),
            BondOrder::Single,
        ));
        let rep = lint_scene(&g);
        assert_eq!(rep.error_count, 1);
        assert_eq!(rep.warnings[0].code, "ZERO_LENGTH_BOND");
        assert_eq!(rep.warnings[0].severity, WarningSeverity::Error);
    }

    #[test]
    fn detects_atom_on_bond_collision_and_skips_ring_crossing_bonds() {
        let mut g = SceneGraph::default();
        g.atoms.extend([
            SceneAtom::new(AtomId(1), "C", 0.0, 0.0),
            SceneAtom::new(AtomId(2), "C", 20.0, 0.0),
            SceneAtom::new(AtomId(3), "O", 10.0, 1.0),
        ]);
        g.bonds.push(SceneBond::new(
            BondId(1),
            AtomId(1),
            AtomId(2),
            BondOrder::Single,
        ));
        let rep = lint_scene(&g);
        assert_eq!(rep.warning_count, 1);
        assert_eq!(rep.warnings[0].code, "ATOM_ON_BOND_COLLISION");
        assert_eq!(rep.warnings[0].atom_ids, vec!["a_3"]);
        assert_eq!(rep.warnings[0].bond_ids, vec!["b_1"]);

        // Ring-crossing bonds must not trigger atom-on-bond collision.
        let mut g_rcb = build_benzene(true);
        g_rcb.atoms.push(SceneAtom::new(AtomId(7), "Cl", 30.0, 0.0));
        g_rcb.ring_crossing_bonds.push(RingCrossingBond {
            id: BondId(99),
            ring_atom_ids: vec![
                AtomId(1),
                AtomId(2),
                AtomId(3),
                AtomId(4),
                AtomId(5),
                AtomId(6),
            ],
            external_atom: AtomId(7),
            order: BondOrder::Single,
            color: None,
        });
        assert_eq!(lint_scene(&g_rcb).warnings, vec![]);
    }

    #[test]
    fn detects_linear_bond_overlap() {
        let mut g = SceneGraph::default();
        g.atoms.extend([
            SceneAtom::new(AtomId(1), "C", 0.0, 0.0),
            SceneAtom::new(AtomId(2), "C", L, 0.0),
            SceneAtom::new(AtomId(3), "O", L * 1.4, L * 0.05),
        ]);
        g.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
            SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single),
        ]);
        let rep = lint_scene(&g);
        assert!(
            rep.warnings.iter().any(|w| w.code == "LINEAR_BOND_OVERLAP"),
            "expected LINEAR_BOND_OVERLAP, got {:?}",
            rep.warnings
        );
    }

    #[test]
    fn detects_strained_cyclohexyne_and_cyclic_allene() {
        // Cyclohexyne (6-membered ring with triple bond)
        let mut hexyne = SceneGraph::default();
        let coords = regular_polygon_coords(6, L, 0.0, 0.0);
        for (i, &(x, y)) in coords.iter().enumerate() {
            hexyne.atoms.push(SceneAtom::new(AtomId((i + 1) as u64), "C", x, y));
        }
        for i in 0..6 {
            hexyne.bonds.push(SceneBond::new(
                BondId((i + 1) as u64),
                AtomId((i + 1) as u64),
                AtomId(((i + 1) % 6 + 1) as u64),
                if i == 0 { BondOrder::Triple } else { BondOrder::Single },
            ));
        }
        let rep_hex = lint_scene(&hexyne);
        assert_eq!(rep_hex.warning_count, 1);
        assert_eq!(rep_hex.warnings[0].code, "STRAINED_SMALL_RING");
        assert!(rep_hex.warnings[0].title.contains("triple bond"));

        // 1,2-Cyclohexadiene (6-membered cyclic allene)
        let mut allene = SceneGraph::default();
        for (i, &(x, y)) in coords.iter().enumerate() {
            allene.atoms.push(SceneAtom::new(AtomId((i + 1) as u64), "C", x, y));
        }
        for i in 0..6 {
            allene.bonds.push(SceneBond::new(
                BondId((i + 1) as u64),
                AtomId((i + 1) as u64),
                AtomId(((i + 1) % 6 + 1) as u64),
                if i == 0 || i == 1 {
                    BondOrder::Double
                } else {
                    BondOrder::Single
                },
            ));
        }
        let rep_allene = lint_scene(&allene);
        assert_eq!(rep_allene.warning_count, 1);
        assert_eq!(rep_allene.warnings[0].code, "STRAINED_SMALL_RING");
        assert!(rep_allene.warnings[0].title.contains("cyclic allene"));
        assert_eq!(rep_allene.warnings[0].atom_ids, vec!["a_2"]);
    }

    #[test]
    fn detects_main_group_valence_errors_for_h_f_b_si_p_s() {
        // Divalent H
        let mut g_h = SceneGraph::default();
        g_h.atoms.extend([
            SceneAtom::new(AtomId(1), "H", 0.0, 0.0),
            SceneAtom::new(AtomId(2), "C", -L, 0.0),
            SceneAtom::new(AtomId(3), "C", L, 0.0),
        ]);
        g_h.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
            SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single),
        ]);
        assert_eq!(lint_scene(&g_h).warnings[0].code, "VALENCE_EXCEEDED");

        // Divalent neutral F
        let mut g_f = g_h.clone();
        g_f.atoms[0].element = "F".to_owned();
        assert_eq!(lint_scene(&g_f).warnings[0].code, "VALENCE_EXCEEDED");

        // Neutral 4-bond B (missing -1 borate charge)
        let mut g_b = SceneGraph::default();
        g_b.atoms.extend([
            SceneAtom::new(AtomId(1), "B", 0.0, 0.0),
            SceneAtom::new(AtomId(2), "F", 0.0, L),
            SceneAtom::new(AtomId(3), "F", L, 0.0),
            SceneAtom::new(AtomId(4), "F", 0.0, -L),
            SceneAtom::new(AtomId(5), "F", -L, 0.0),
        ]);
        g_b.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
            SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single),
            SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single),
            SceneBond::new(BondId(4), AtomId(1), AtomId(5), BondOrder::Single),
        ]);
        assert_eq!(lint_scene(&g_b).warnings[0].code, "VALENCE_EXCEEDED");

        // Neutral 5-bond Si (missing -1 silicate charge)
        let mut g_si = SceneGraph::default();
        g_si.atoms.push(SceneAtom::new(AtomId(1), "Si", 0.0, 0.0));
        for i in 0..5 {
            let ang = (i as f64) * 72.0 * PI / 180.0;
            g_si.atoms.push(SceneAtom::new(
                AtomId((i + 2) as u64),
                "F",
                L * ang.cos(),
                L * ang.sin(),
            ));
            g_si.bonds.push(SceneBond::new(
                BondId((i + 1) as u64),
                AtomId(1),
                AtomId((i + 2) as u64),
                BondOrder::Single,
            ));
        }
        assert_eq!(lint_scene(&g_si).warnings[0].code, "VALENCE_EXCEEDED");

        // Neutral 6-bond P and 7-bond S
        let mut g_p = SceneGraph::default();
        g_p.atoms.push(SceneAtom::new(AtomId(1), "P", 0.0, 0.0));
        for i in 0..6 {
            let ang = (i as f64) * 60.0 * PI / 180.0;
            g_p.atoms.push(SceneAtom::new(
                AtomId((i + 2) as u64),
                "F",
                L * ang.cos(),
                L * ang.sin(),
            ));
            g_p.bonds.push(SceneBond::new(
                BondId((i + 1) as u64),
                AtomId(1),
                AtomId((i + 2) as u64),
                BondOrder::Single,
            ));
        }
        assert_eq!(lint_scene(&g_p).warnings[0].code, "VALENCE_EXCEEDED");

        let mut g_s = SceneGraph::default();
        g_s.atoms.push(SceneAtom::new(AtomId(1), "S", 0.0, 0.0));
        for i in 0..7 {
            let ang = (i as f64) * (360.0 / 7.0) * PI / 180.0;
            g_s.atoms.push(SceneAtom::new(
                AtomId((i + 2) as u64),
                "F",
                L * ang.cos(),
                L * ang.sin(),
            ));
            g_s.bonds.push(SceneBond::new(
                BondId((i + 1) as u64),
                AtomId(1),
                AtomId((i + 2) as u64),
                BondOrder::Single,
            ));
        }
        assert_eq!(lint_scene(&g_s).warnings[0].code, "VALENCE_EXCEEDED");
    }

    #[test]
    fn valid_fischer_and_wedge_hash_and_chiral_sulfoxide_and_allene_have_zero_warnings() {
        // Fischer projection: deg-4 center with 2 opposite solid wedges (left/right) and 2 opposite hashed (top/bottom)
        let mut fischer = SceneGraph::default();
        fischer.atoms.extend([
            SceneAtom::new(AtomId(1), "C", 0.0, 0.0),
            SceneAtom::new(AtomId(2), "F", L, 0.0),
            SceneAtom::new(AtomId(3), "Cl", -L, 0.0),
            SceneAtom::new(AtomId(4), "Br", 0.0, L),
            SceneAtom::new(AtomId(5), "I", 0.0, -L),
        ]);
        let mut b1 = SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single);
        b1.stereo = BondStereo::SolidWedge;
        let mut b2 = SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single);
        b2.stereo = BondStereo::SolidWedge;
        let b3 = SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single);
        let b4 = SceneBond::new(BondId(4), AtomId(1), AtomId(5), BondOrder::Single);
        fischer.bonds.extend([b1, b2, b3, b4]);
        assert_eq!(lint_scene(&fischer).warnings, vec![], "Fischer projection must have 0 warnings");

        // Degree-4 standard V + 1 solid + 1 hashed
        let mut v_stereo = SceneGraph::default();
        v_stereo.atoms.extend([
            SceneAtom::new(AtomId(1), "C", 0.0, 0.0),
            SceneAtom::new(AtomId(2), "F", -L * 0.866, L * 0.5),
            SceneAtom::new(AtomId(3), "Cl", L * 0.866, L * 0.5),
            SceneAtom::new(AtomId(4), "Br", -L * 0.5, -L * 0.866),
            SceneAtom::new(AtomId(5), "I", L * 0.5, -L * 0.866),
        ]);
        let mut sb = SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single);
        sb.stereo = BondStereo::SolidWedge;
        let mut hb = SceneBond::new(BondId(4), AtomId(1), AtomId(5), BondOrder::Single);
        hb.stereo = BondStereo::HashedWedge;
        v_stereo.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
            SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single),
            sb,
            hb,
        ]);
        assert_eq!(lint_scene(&v_stereo).warnings, vec![], "Standard deg-4 wedge+hash must have 0 warnings");

        // Chiral sulfoxide R1-S(=O)-R2 with wedge on S
        let mut sulf = SceneGraph::default();
        sulf.atoms.extend([
            SceneAtom::new(AtomId(1), "S", 0.0, 0.0),
            SceneAtom::new(AtomId(2), "O", 0.0, L),
            SceneAtom::new(AtomId(3), "C", -L * 0.866, -L * 0.5),
            SceneAtom::new(AtomId(4), "F", L * 0.866, -L * 0.5),
        ]);
        let mut sw = SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single);
        sw.stereo = BondStereo::SolidWedge;
        sulf.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Double),
            sw,
            SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single),
        ]);
        assert_eq!(lint_scene(&sulf).warnings, vec![], "Chiral sulfoxide must have 0 warnings");

        // Axial chiral allene F(Cl)C=C=C(Br)I with wedge on terminal allene C
        let mut allene = SceneGraph::default();
        allene.atoms.extend([
            SceneAtom::new(AtomId(1), "C", -L, 0.0),
            SceneAtom::new(AtomId(2), "C", 0.0, 0.0),
            SceneAtom::new(AtomId(3), "C", L, 0.0),
            SceneAtom::new(AtomId(4), "F", -L * 1.5, L * 0.866),
            SceneAtom::new(AtomId(5), "Cl", -L * 1.5, -L * 0.866),
            SceneAtom::new(AtomId(6), "Br", L * 1.5, L * 0.866),
            SceneAtom::new(AtomId(7), "I", L * 1.5, -L * 0.866),
        ]);
        let mut aw = SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single);
        aw.stereo = BondStereo::SolidWedge;
        allene.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Double),
            SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Double),
            aw,
            SceneBond::new(BondId(4), AtomId(1), AtomId(5), BondOrder::Single),
            SceneBond::new(BondId(5), AtomId(3), AtomId(6), BondOrder::Single),
            SceneBond::new(BondId(6), AtomId(3), AtomId(7), BondOrder::Single),
        ]);
        assert_eq!(lint_scene(&allene).warnings, vec![], "Axial chiral allene must have 0 warnings");
    }

    #[test]
    fn detects_deg3_two_solid_wedges_and_deg4_adjacent_solid_wedges_and_umbrella_cone() {
        // Deg-3 with 2 solid wedges -> CONFLICTING_STEREO_WEDGES
        let mut g3 = SceneGraph::default();
        let mut c = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
        c.implicit_h = 1;
        g3.atoms.extend([
            c,
            SceneAtom::new(AtomId(2), "F", 0.0, L),
            SceneAtom::new(AtomId(3), "Cl", -L * 0.866, -L * 0.5),
            SceneAtom::new(AtomId(4), "Br", L * 0.866, -L * 0.5),
        ]);
        let mut w1 = SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single);
        w1.stereo = BondStereo::SolidWedge;
        let mut w2 = SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single);
        w2.stereo = BondStereo::SolidWedge;
        g3.bonds.extend([
            w1,
            w2,
            SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single),
        ]);
        let rep3 = lint_scene(&g3);
        assert_eq!(rep3.error_count, 1);
        assert_eq!(rep3.warnings[0].code, "CONFLICTING_STEREO_WEDGES");

        // Deg-4 with 2 adjacent solid wedges -> CONFLICTING_STEREO_WEDGES
        let mut g4 = SceneGraph::default();
        g4.atoms.extend([
            SceneAtom::new(AtomId(1), "C", 0.0, 0.0),
            SceneAtom::new(AtomId(2), "F", -L * 0.866, L * 0.5),
            SceneAtom::new(AtomId(3), "Cl", L * 0.866, L * 0.5),
            SceneAtom::new(AtomId(4), "Br", -L * 0.5, -L * 0.866),
            SceneAtom::new(AtomId(5), "I", L * 0.5, -L * 0.866),
        ]);
        let mut a1 = SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single);
        a1.stereo = BondStereo::SolidWedge;
        let mut a2 = SceneBond::new(BondId(4), AtomId(1), AtomId(5), BondOrder::Single);
        a2.stereo = BondStereo::SolidWedge;
        g4.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
            SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single),
            a1,
            a2,
        ]);
        let rep4 = lint_scene(&g4);
        assert_eq!(rep4.error_count, 1);
        assert_eq!(rep4.warnings[0].code, "CONFLICTING_STEREO_WEDGES");

        // Deg-3 umbrella cone (all 3 bonds within 120 deg upward) -> COLLINEAR_STEREOCENTER
        let mut g_umb = SceneGraph::default();
        let mut cu = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
        cu.implicit_h = 1;
        g_umb.atoms.extend([
            cu,
            SceneAtom::new(AtomId(2), "F", L * (30.0_f64.to_radians()).cos(), L * (30.0_f64.to_radians()).sin()),
            SceneAtom::new(AtomId(3), "Cl", L * (90.0_f64.to_radians()).cos(), L * (90.0_f64.to_radians()).sin()),
            SceneAtom::new(AtomId(4), "Br", L * (150.0_f64.to_radians()).cos(), L * (150.0_f64.to_radians()).sin()),
        ]);
        let mut uw = SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single);
        uw.stereo = BondStereo::SolidWedge;
        g_umb.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
            uw,
            SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single),
        ]);
        let rep_umb = lint_scene(&g_umb);
        assert_eq!(rep_umb.warning_count, 1);
        assert_eq!(rep_umb.warnings[0].code, "COLLINEAR_STEREOCENTER");
    }

    // ---- Pre-Launch Track P1 Regression Tests ----

    #[test]
    fn p0_1_overlapping_atoms_safety_gate_blocks_destructive_autofix() {
        // 1. Bare neutral C overlapping O -> safe auto-fix, keeping O first in atom_ids.
        let mut bare_c_o = SceneGraph::default();
        bare_c_o.atoms.extend([
            SceneAtom::new(AtomId(1), "C", 0.0, 0.0),
            SceneAtom::new(AtomId(2), "O", 1.0, 0.0),
            SceneAtom::new(AtomId(3), "C", -L, 0.0),
        ]);
        bare_c_o.bonds.push(SceneBond::new(
            BondId(1),
            AtomId(1),
            AtomId(3),
            BondOrder::Single,
        ));
        let rep = lint_scene(&bare_c_o);
        let ov = rep
            .warnings
            .iter()
            .find(|w| w.code == "OVERLAPPING_ATOMS")
            .expect("OVERLAPPING_ATOMS");
        assert!(ov.can_auto_fix);
        assert_eq!(ov.atom_ids, vec!["a_2", "a_1"]);

        // 2. Incompatible identities (O overlapping N) -> can_auto_fix = false.
        let mut o_n = SceneGraph::default();
        o_n.atoms.extend([
            SceneAtom::new(AtomId(1), "O", 0.0, 0.0),
            SceneAtom::new(AtomId(2), "N", 1.0, 0.0),
        ]);
        let ov_on = lint_scene(&o_n)
            .warnings
            .into_iter()
            .find(|w| w.code == "OVERLAPPING_ATOMS")
            .expect("OVERLAPPING_ATOMS");
        assert!(!ov_on.can_auto_fix);
        assert!(ov_on.fix_hint.is_none());

        // 3. Superatom attachment atom overlapping bare C -> can_auto_fix = false.
        let mut sup_g = SceneGraph::default();
        sup_g.atoms.extend([
            SceneAtom::new(AtomId(1), "*", 0.0, 0.0),
            SceneAtom::new(AtomId(2), "C", 1.0, 0.0),
        ]);
        sup_g.superatoms.push(SuperatomGroup {
            id: SuperatomId(1),
            attachment_atom: AtomId(1),
            display_formula: "Boc".to_owned(),
            collapsed: true,
            auto_rtl: true,
            internal_subgraph: SuperatomSubgraph {
                atoms: vec![SceneAtom::new(AtomId(100), "C", 0.0, 0.0)],
                bonds: Vec::new(),
                internal_attachment_atom: AtomId(100),
            },
        });
        let ov_sup = lint_scene(&sup_g)
            .warnings
            .into_iter()
            .find(|w| w.code == "OVERLAPPING_ATOMS")
            .expect("OVERLAPPING_ATOMS");
        assert!(!ov_sup.can_auto_fix);

        // 4. Combined post-merge valence > 4 (deg-3 C + deg-2 C = 5 bonds) -> can_auto_fix = false.
        let mut val_g = SceneGraph::default();
        val_g.atoms.extend([
            SceneAtom::new(AtomId(1), "C", 0.0, 0.0),
            SceneAtom::new(AtomId(2), "C", 1.0, 0.0),
            SceneAtom::new(AtomId(3), "C", -L, L),
            SceneAtom::new(AtomId(4), "C", -L, -L),
            SceneAtom::new(AtomId(5), "C", 0.0, L),
            SceneAtom::new(AtomId(6), "C", L, L),
            SceneAtom::new(AtomId(7), "C", L, -L),
        ]);
        val_g.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(3), BondOrder::Single),
            SceneBond::new(BondId(2), AtomId(1), AtomId(4), BondOrder::Single),
            SceneBond::new(BondId(3), AtomId(1), AtomId(5), BondOrder::Single),
            SceneBond::new(BondId(4), AtomId(2), AtomId(6), BondOrder::Single),
            SceneBond::new(BondId(5), AtomId(2), AtomId(7), BondOrder::Single),
        ]);
        let ov_val = lint_scene(&val_g)
            .warnings
            .into_iter()
            .find(|w| w.code == "OVERLAPPING_ATOMS")
            .expect("OVERLAPPING_ATOMS");
        assert!(!ov_val.can_auto_fix);

        // 5. Bridged bicyclic system (bicyclo[2.2.1]) where two deg>=2 ring atoms project within
        //    3.5 pt (like CoordGen camphor / morphine) -> can_auto_fix = false!
        let mut bridged = SceneGraph::default();
        bridged.atoms.extend([
            SceneAtom::new(AtomId(1), "C", 0.0, L),      // bridgehead C1
            SceneAtom::new(AtomId(2), "C", -L, 0.5 * L), // C2
            SceneAtom::new(AtomId(3), "C", -L, -0.5 * L),// C3
            SceneAtom::new(AtomId(4), "C", 0.0, -L),     // bridgehead C4
            SceneAtom::new(AtomId(5), "C", L, -0.5 * L), // C5
            SceneAtom::new(AtomId(6), "C", 0.5, 0.5),    // C6 overlapping C7!
            SceneAtom::new(AtomId(7), "C", 0.0, 0.0),    // C7 bridge
        ]);
        bridged.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
            SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Single),
            SceneBond::new(BondId(3), AtomId(3), AtomId(4), BondOrder::Single),
            SceneBond::new(BondId(4), AtomId(4), AtomId(5), BondOrder::Single),
            SceneBond::new(BondId(5), AtomId(5), AtomId(6), BondOrder::Single),
            SceneBond::new(BondId(6), AtomId(6), AtomId(1), BondOrder::Single),
            SceneBond::new(BondId(7), AtomId(1), AtomId(7), BondOrder::Single),
            SceneBond::new(BondId(8), AtomId(7), AtomId(4), BondOrder::Single),
        ]);
        let ov_br = lint_scene(&bridged)
            .warnings
            .into_iter()
            .find(|w| w.code == "OVERLAPPING_ATOMS")
            .expect("OVERLAPPING_ATOMS on projected bicyclic");
        assert!(
            !ov_br.can_auto_fix,
            "bridged polycyclic ring atoms must NEVER offer destructive auto-merge"
        );
    }

    #[test]
    fn p1_1_to_p1_4_zero_false_positives_pf6_sf6_pcl5_ligands_sulfoximine_bicyclics() {
        // PF6- with 6 bonds and octahedral wedges -> 0 warnings.
        let mut pf6 = SceneGraph::default();
        let mut p = SceneAtom::new(AtomId(1), "P", 0.0, 0.0);
        p.formal_charge = -1;
        pf6.atoms.push(p);
        for i in 0..6 {
            let ang = (i as f64) * 60.0 * PI / 180.0;
            pf6.atoms.push(SceneAtom::new(
                AtomId((i + 2) as u64),
                "F",
                L * ang.cos(),
                L * ang.sin(),
            ));
            let mut b = SceneBond::new(
                BondId((i + 1) as u64),
                AtomId(1),
                AtomId((i + 2) as u64),
                BondOrder::Single,
            );
            b.stereo = match i {
                0 | 1 => BondStereo::SolidWedge,
                3 | 4 => BondStereo::HashedWedge,
                _ => BondStereo::None,
            };
            pf6.bonds.push(b);
        }
        assert_eq!(lint_scene(&pf6).warnings, vec![], "PF6- with wedges must have 0 warnings");

        // Octahedral SF6 with 4 wedges -> 0 warnings.
        let mut sf6 = pf6.clone();
        sf6.atoms[0].element = "S".to_owned();
        sf6.atoms[0].formal_charge = 0;
        assert_eq!(lint_scene(&sf6).warnings, vec![], "SF6 with wedges must have 0 warnings");

        // Trigonal bipyramidal PCl5 with 2 wedges -> 0 warnings.
        let mut pcl5 = SceneGraph::default();
        pcl5.atoms.push(SceneAtom::new(AtomId(1), "P", 0.0, 0.0));
        for i in 0..5 {
            let ang = (i as f64) * 72.0 * PI / 180.0;
            pcl5.atoms.push(SceneAtom::new(
                AtomId((i + 2) as u64),
                "Cl",
                L * ang.cos(),
                L * ang.sin(),
            ));
            let mut b = SceneBond::new(
                BondId((i + 1) as u64),
                AtomId(1),
                AtomId((i + 2) as u64),
                BondOrder::Single,
            );
            if i == 0 {
                b.stereo = BondStereo::SolidWedge;
            } else if i == 1 {
                b.stereo = BondStereo::HashedWedge;
            }
            pcl5.bonds.push(b);
        }
        assert_eq!(lint_scene(&pcl5).warnings, vec![], "PCl5 with wedges must have 0 warnings");

        // L-type pyridine N -> Ir and bridging mu-Cl between two Pd atoms -> 0 warnings.
        let mut ir_py = build_benzene(true);
        ir_py.atoms[0].element = "N".to_owned();
        ir_py.atoms[0].implicit_h = 0;
        let n_pos = ir_py.atoms[0].position;
        ir_py
            .atoms
            .push(SceneAtom::new(AtomId(7), "Ir", n_pos.x, n_pos.y + L));
        ir_py.bonds.push(SceneBond::new(
            BondId(7),
            AtomId(1),
            AtomId(7),
            BondOrder::Single,
        ));
        assert_eq!(
            lint_scene(&ir_py).warnings,
            vec![],
            "pyridine N coordinated to Ir must have 0 warnings"
        );

        let mut mu_cl = SceneGraph::default();
        mu_cl.atoms.extend([
            SceneAtom::new(AtomId(1), "Pd", -L, 0.0),
            SceneAtom::new(AtomId(2), "Cl", 0.0, L * 0.5),
            SceneAtom::new(AtomId(3), "Pd", L, 0.0),
        ]);
        mu_cl.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
            SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Single),
        ]);
        assert_eq!(
            lint_scene(&mu_cl).warnings,
            vec![],
            "bridging mu-Cl on Pd must have 0 warnings"
        );

        // Chiral sulfoximine R1-S(=O)(=NMe)-R2 with wedge -> 0 warnings.
        let mut sulfoximine = SceneGraph::default();
        sulfoximine.atoms.extend([
            SceneAtom::new(AtomId(1), "S", 0.0, 0.0),
            SceneAtom::new(AtomId(2), "O", -L * 0.7, L * 0.7),
            SceneAtom::new(AtomId(3), "N", L * 0.7, L * 0.7),
            SceneAtom::new(AtomId(4), "C", L * 1.4, L * 1.4),
            SceneAtom::new(AtomId(5), "C", -L * 0.7, -L * 0.7),
            SceneAtom::new(AtomId(6), "F", L * 0.7, -L * 0.7),
        ]);
        let mut sw = SceneBond::new(BondId(4), AtomId(1), AtomId(5), BondOrder::Single);
        sw.stereo = BondStereo::SolidWedge;
        sulfoximine.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Double),
            SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Double),
            SceneBond::new(BondId(3), AtomId(3), AtomId(4), BondOrder::Single),
            sw,
            SceneBond::new(BondId(5), AtomId(1), AtomId(6), BondOrder::Single),
        ]);
        assert_eq!(
            lint_scene(&sulfoximine).warnings,
            vec![],
            "chiral sulfoximine must have 0 warnings"
        );

        // Bridged bicyclo[2.2.2]octane with collinear planar ring bonds at exo-C2 & bridgehead C1
        // must NOT trigger COLLINEAR_STEREOCENTER.
        let mut b222 = SceneGraph::default();
        b222.atoms.extend([
            SceneAtom::new(AtomId(1), "C", 0.0, 1.5 * L),      // bridgehead C1
            SceneAtom::new(AtomId(2), "C", -L, 0.5 * L),       // C2 (exo-OH)
            SceneAtom::new(AtomId(3), "C", -L, -0.5 * L),      // C3
            SceneAtom::new(AtomId(4), "C", 0.0, -1.5 * L),     // bridgehead C4
            SceneAtom::new(AtomId(5), "C", L, -0.5 * L),       // C5
            SceneAtom::new(AtomId(6), "C", L, 0.5 * L),        // C6
            SceneAtom::new(AtomId(7), "C", 0.0, 0.5 * L),      // C7 (collinear with C1-C4!)
            SceneAtom::new(AtomId(8), "C", 0.0, -0.5 * L),     // C8
            SceneAtom::new(AtomId(9), "O", -2.0 * L, 0.5 * L), // exo-OH on C2
        ]);
        // Make C1-C2-C3 collinear (180 deg) at C2 by placing C1 directly above C2 -> test exo-C2
        b222.atoms[1].position = Point2D::new(-L, 0.0);
        b222.atoms[2].position = Point2D::new(-L, -L);
        b222.atoms[0].position = Point2D::new(-L, L);
        b222.atoms[1].implicit_h = 1;
        b222.atoms[0].implicit_h = 1;
        let mut exo_w = SceneBond::new(BondId(10), AtomId(2), AtomId(9), BondOrder::Single);
        exo_w.stereo = BondStereo::SolidWedge;
        let mut bh_w = SceneBond::new(BondId(7), AtomId(1), AtomId(7), BondOrder::Single);
        bh_w.stereo = BondStereo::SolidWedge;
        b222.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
            SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Single),
            SceneBond::new(BondId(3), AtomId(3), AtomId(4), BondOrder::Single),
            SceneBond::new(BondId(4), AtomId(4), AtomId(5), BondOrder::Single),
            SceneBond::new(BondId(5), AtomId(5), AtomId(6), BondOrder::Single),
            SceneBond::new(BondId(6), AtomId(6), AtomId(1), BondOrder::Single),
            bh_w,
            SceneBond::new(BondId(8), AtomId(7), AtomId(8), BondOrder::Single),
            SceneBond::new(BondId(9), AtomId(8), AtomId(4), BondOrder::Single),
            exo_w,
        ]);
        let rep_b222 = lint_scene(&b222);
        assert!(
            !rep_b222
                .warnings
                .iter()
                .any(|w| w.code == "COLLINEAR_STEREOCENTER"),
            "bicyclo[2.2.2] bridgehead/exo depictions must not false-positive COLLINEAR_STEREOCENTER: {:?}",
            rep_b222.warnings
        );
    }

    #[test]
    fn p1_5_p1_6_p2_6_starburst_explicit_h_ch2_reversed_wedges_nitrogen_radical_and_sulfoxide() {
        // 1. 13-bond oxygen starburst with wedges pointing INTO O must emit 0 REVERSED_WEDGE_DIRECTION.
        let mut star = SceneGraph::default();
        star.atoms.push(SceneAtom::new(AtomId(1), "O", 0.0, 0.0));
        for i in 0..13 {
            let ang = (i as f64) * (360.0 / 13.0) * PI / 180.0;
            star.atoms.push(SceneAtom::new(
                AtomId((i + 2) as u64),
                "C",
                L * 2.0 * ang.cos(),
                L * 2.0 * ang.sin(),
            ));
            let mut b = SceneBond::new(
                BondId((i + 1) as u64),
                AtomId((i + 2) as u64),
                AtomId(1),
                BondOrder::Single,
            );
            b.stereo = BondStereo::SolidWedge;
            star.bonds.push(b);
        }
        let rep_star = lint_scene(&star);
        assert!(
            !rep_star
                .warnings
                .iter()
                .any(|w| w.code == "REVERSED_WEDGE_DIRECTION"),
            "13-bond oxygen starburst must not offer REVERSED_WEDGE_DIRECTION"
        );

        // 2. Wedged CH2 with 1 explicit H atom + 1 implicit_h -> WEDGE_ON_NON_STEREOGENIC.
        let mut ch2_exp = SceneGraph::default();
        let mut c = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
        c.implicit_h = 1;
        ch2_exp.atoms.extend([
            c,
            SceneAtom::new(AtomId(2), "H", 0.0, L),
            SceneAtom::new(AtomId(3), "F", -L * 0.866, -L * 0.5),
            SceneAtom::new(AtomId(4), "Cl", L * 0.866, -L * 0.5),
        ]);
        let mut wb = SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single);
        wb.stereo = BondStereo::SolidWedge;
        ch2_exp.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
            wb,
            SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single),
        ]);
        let rep_ch2 = lint_scene(&ch2_exp);
        assert_eq!(rep_ch2.warnings.len(), 1);
        assert_eq!(rep_ch2.warnings[0].code, "WEDGE_ON_NON_STEREOGENIC");

        // Chiral CHD (1 explicit D + 1 implicit_h) -> 0 warnings.
        let mut chd = ch2_exp.clone();
        chd.atoms[1].element = "D".to_owned();
        assert_eq!(lint_scene(&chd).warnings, vec![], "chiral CHD must have 0 warnings");

        // 3. Reversed wedges from (a) deg-2 CH2, (b) sp2 C=O, and (c) explicit-H CH3 into a real
        //    sp3 stereocenter -> REVERSED_WEDGE_DIRECTION (Flip wedge direction), NOT deleting stereo.
        let mut rev_cases = SceneGraph::default();
        let mut stereo_c = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
        stereo_c.implicit_h = 1;
        let mut deg2_ch2 = SceneAtom::new(AtomId(2), "C", 0.0, L);
        deg2_ch2.implicit_h = 2;
        rev_cases.atoms.extend([
            stereo_c,
            deg2_ch2,
            SceneAtom::new(AtomId(3), "O", 0.0, 2.0 * L),
            SceneAtom::new(AtomId(4), "F", -L * 0.866, -L * 0.5),
            SceneAtom::new(AtomId(5), "Cl", L * 0.866, -L * 0.5),
        ]);
        let mut rev_deg2 = SceneBond::new(BondId(1), AtomId(2), AtomId(1), BondOrder::Single);
        rev_deg2.stereo = BondStereo::SolidWedge;
        rev_cases.bonds.extend([
            rev_deg2,
            SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Single),
            SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single),
            SceneBond::new(BondId(4), AtomId(1), AtomId(5), BondOrder::Single),
        ]);
        let rep_deg2 = lint_scene(&rev_cases);
        assert_eq!(rep_deg2.warnings.len(), 1);
        assert_eq!(rep_deg2.warnings[0].code, "REVERSED_WEDGE_DIRECTION");
        assert_eq!(rep_deg2.warnings[0].fix_hint.as_deref(), Some("Flip wedge direction"));

        // (b) sp2 carbonyl C -> real sp3 stereocenter
        let mut rev_sp2 = rev_cases.clone();
        rev_sp2.atoms[1].implicit_h = 0;
        rev_sp2.bonds[1].order = BondOrder::Double;
        let rep_sp2 = lint_scene(&rev_sp2);
        assert_eq!(rep_sp2.warnings.len(), 1);
        assert_eq!(rep_sp2.warnings[0].code, "REVERSED_WEDGE_DIRECTION");

        // (c) explicit-H CH3 (deg-4 with 3 explicit H atoms) -> real sp3 stereocenter
        let mut rev_me = SceneGraph::default();
        let mut sc = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
        sc.implicit_h = 1;
        rev_me.atoms.extend([
            sc,
            SceneAtom::new(AtomId(2), "C", 0.0, L),
            SceneAtom::new(AtomId(3), "H", -L * 0.8, L * 1.6),
            SceneAtom::new(AtomId(4), "H", 0.0, L * 2.0),
            SceneAtom::new(AtomId(5), "H", L * 0.8, L * 1.6),
            SceneAtom::new(AtomId(6), "F", -L * 0.866, -L * 0.5),
            SceneAtom::new(AtomId(7), "Cl", L * 0.866, -L * 0.5),
        ]);
        let mut rev_b = SceneBond::new(BondId(1), AtomId(2), AtomId(1), BondOrder::Single);
        rev_b.stereo = BondStereo::HashedWedge;
        rev_me.bonds.extend([
            rev_b,
            SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Single),
            SceneBond::new(BondId(3), AtomId(2), AtomId(4), BondOrder::Single),
            SceneBond::new(BondId(4), AtomId(2), AtomId(5), BondOrder::Single),
            SceneBond::new(BondId(5), AtomId(1), AtomId(6), BondOrder::Single),
            SceneBond::new(BondId(6), AtomId(1), AtomId(7), BondOrder::Single),
        ]);
        let rep_me = lint_scene(&rev_me);
        assert_eq!(rep_me.warnings.len(), 1);
        assert_eq!(rep_me.warnings[0].code, "REVERSED_WEDGE_DIRECTION");

        // 4. 3-bond neutral nitrogen radical -> HYPERVALENT_NITROGEN with radical wording and NO auto-fix.
        let mut n_rad = SceneGraph::default();
        let mut n = SceneAtom::new(AtomId(1), "N", 0.0, 0.0);
        n.radical_electrons = 1;
        n_rad.atoms.extend([
            n,
            SceneAtom::new(AtomId(2), "C", 0.0, L),
            SceneAtom::new(AtomId(3), "C", -L * 0.866, -L * 0.5),
            SceneAtom::new(AtomId(4), "C", L * 0.866, -L * 0.5),
        ]);
        n_rad.bonds.extend([
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
            SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single),
            SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single),
        ]);
        let rep_nr = lint_scene(&n_rad);
        assert_eq!(rep_nr.error_count, 1);
        assert_eq!(rep_nr.warnings[0].code, "HYPERVALENT_NITROGEN");
        assert!(rep_nr.warnings[0].title.contains("radical"));
        assert!(!rep_nr.warnings[0].can_auto_fix);
        assert!(rep_nr.warnings[0].fix_hint.is_none());

        // 5. Collinear 3-coordinate chiral sulfoxide mentions lone pair, not implicit hydrogen.
        let mut sulf_col = SceneGraph::default();
        sulf_col.atoms.extend([
            SceneAtom::new(AtomId(1), "S", 0.0, 0.0),
            SceneAtom::new(AtomId(2), "O", 0.0, L),
            SceneAtom::new(AtomId(3), "C", -L, 0.0),
            SceneAtom::new(AtomId(4), "F", L, 0.0),
        ]);
        let mut sw = SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Double);
        sw.stereo = BondStereo::None;
        let mut cw = SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single);
        cw.stereo = BondStereo::None;
        let mut fw = SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single);
        fw.stereo = BondStereo::None;
        // Put the wedge on S-F and make S=O & S-C collinear at 180 deg.
        sulf_col.atoms[1].position = Point2D::new(-L, 0.0);
        sulf_col.atoms[2].position = Point2D::new(L, 0.0);
        sulf_col.atoms[3].position = Point2D::new(0.0, L);
        fw.stereo = BondStereo::SolidWedge;
        sulf_col.bonds.extend([sw, cw, fw]);
        let rep_sc = lint_scene(&sulf_col);
        assert_eq!(rep_sc.warning_count, 1);
        assert_eq!(rep_sc.warnings[0].code, "COLLINEAR_STEREOCENTER");
        assert!(rep_sc.warnings[0].message.contains("lone pair"));
        assert!(!rep_sc.warnings[0].message.contains("implicit hydrogen"));
    }
}

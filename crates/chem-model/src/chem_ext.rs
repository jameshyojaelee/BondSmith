//! Extended chemical representation primitives:
//!
//! - **Polymers & repeat-unit S-groups** ([`PolymerBracket`], [`BracketKind`], [`RepeatPattern`],
//!   [`CrossingBondTopology`], [`compute_repeat_unit_mw`], V3000 `BEGIN SGROUP` / `END SGROUP`
//!   serialization & parsing).
//! - **Markush & R-group enumeration** ([`RGroupTable`], [`RGroupDef`], [`RGroupMember`],
//!   [`enumerate_markush_combinations`] safely capped at [`MAX_MARKUSH_PRODUCTS`] = 512).
//! - **Enhanced stereochemistry** ([`EnhancedStereoGroup`], [`EnhancedStereoKind`], V3000
//!   `MDLV30/STEABS` / `STEREL` / `STERAC` — plus `STEOR` / `STEAND` parser aliases).
//! - **Organometallic & coordination chemistry** ([`CoordinationBond`], [`Hapticity`] `η²`–`η⁸`,
//!   [`HapticGroup`], [`SandwichComplex`], [`WavyBond`], [`FrontUndercutBond`],
//!   [`is_transition_metal`], and metal-aware valence validation [`validate_organometallic_valence`]).
//! - **2D NMR connectivity overlay arcs** ([`ConnectivityOverlayArc`], [`CorrelationKind`]).
//! - **Rich-text scientific markup spans** ([`RichMarkup`], [`RichMarkupSpan`], [`RichSpanKind`],
//!   deterministic parser [`parse_rich_markup`], serializer [`serialize_rich_markup`], plain-text
//!   extractor [`extract_plain_text`], and XML/SVG-safe escaping).

use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::fmt::Write as _;

use serde::{Deserialize, Serialize};
use thiserror::Error;

use crate::ids::{AtomId, BondId};
use crate::scene::{BondOrder, Point2D, SceneAtom, SceneBond, SceneGraph};
use crate::stoich::calculate_component_formula;

/// Hard upper bound on enumerated Markush library size to prevent combinatorial blowup.
pub const MAX_MARKUSH_PRODUCTS: usize = 512;

/// Maximum input bytes accepted by V3000 block parsers in this module.
const MAX_V3000_INPUT_BYTES: usize = 4 * 1024 * 1024;

/// Errors returned by extended chemistry parsers, validators, and Markush enumerators.
#[derive(Debug, Clone, PartialEq, Eq, Error, Serialize, Deserialize)]
pub enum ChemExtError {
    #[error("invalid V3000 SGROUP record at line {line}: {detail}")]
    InvalidV3000Sgroup { line: usize, detail: String },
    #[error("invalid V3000 enhanced stereo record at line {line}: {detail}")]
    InvalidEnhancedStereo { line: usize, detail: String },
    #[error("invalid Markush specification: {detail}")]
    InvalidMarkushSpec { detail: String },
    #[error("invalid polymer bracket: {detail}")]
    InvalidPolymerBracket { detail: String },
    #[error("invalid coordination or haptic specification: {detail}")]
    InvalidCoordination { detail: String },
    #[error("invalid 2D NMR overlay arc: {detail}")]
    InvalidOverlayArc { detail: String },
}

// ============================================================================
// 1. Polymers & Repeat-Unit S-Groups
// ============================================================================

/// Visual bracket style enclosing a structural repeat unit (SRU).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BracketKind {
    #[default]
    Square,
    Curly,
    Round,
}

impl BracketKind {
    /// CTfile V3000 `BRKTYP=` keyword value.
    #[must_use]
    pub const fn as_v3000_brktyp(self) -> &'static str {
        match self {
            Self::Square => "BRACKET",
            Self::Curly => "CURLY",
            Self::Round => "PAREN",
        }
    }

    /// Parses a CTfile V3000 `BRKTYP=` keyword value (case-insensitive).
    #[must_use]
    pub fn from_v3000_brktyp(code: &str) -> Option<Self> {
        match code.trim().to_ascii_uppercase().as_str() {
            "BRACKET" | "SQUARE" => Some(Self::Square),
            "CURLY" | "BRACE" => Some(Self::Curly),
            "PAREN" | "ROUND" => Some(Self::Round),
            _ => None,
        }
    }
}

/// Polymer repeat-unit head/tail connectivity specification.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PolymerConnectivity {
    #[default]
    HeadToTail,
    HeadToHead,
    EitherUnknown,
}

impl PolymerConnectivity {
    /// CTfile V3000 `CONNECT=` code (`HT`, `HH`, or `EU`).
    #[must_use]
    pub const fn as_v3000_code(self) -> &'static str {
        match self {
            Self::HeadToTail => "HT",
            Self::HeadToHead => "HH",
            Self::EitherUnknown => "EU",
        }
    }

    /// Parses a CTfile V3000 `CONNECT=` code (`HT`, `HH`, or `EU`).
    #[must_use]
    pub fn from_v3000_code(code: &str) -> Option<Self> {
        match code.trim().to_ascii_uppercase().as_str() {
            "HT" | "HEAD_TO_TAIL" => Some(Self::HeadToTail),
            "HH" | "HEAD_TO_HEAD" => Some(Self::HeadToHead),
            "EU" | "EITHER_UNKNOWN" => Some(Self::EitherUnknown),
            _ => None,
        }
    }
}

/// Polymer repeat-unit sequence or bracket classification (SRU, head-to-tail, head-to-head,
/// random/alternating/block copolymer, or Markush generic repeat bracket).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RepeatPattern {
    /// Generic structural repeat unit (`SRU`).
    #[default]
    Sru,
    /// Head-to-tail regioregular polymer repeat unit (`ht`).
    HeadToTail,
    /// Head-to-head / tail-to-tail polymer repeat unit (`hh`).
    HeadToHead,
    /// Random / statistical copolymer (`ran`).
    Random,
    /// Alternating copolymer (`alt`).
    Alternating,
    /// Block copolymer (`block`).
    Block,
    /// Markush / generic repeat-group bracket (`gen`).
    Markush,
}

impl RepeatPattern {
    /// CTfile V3000 S-group type keyword (`SRU`, `COP`, or `GEN`).
    #[must_use]
    pub const fn as_v3000_sgroup_type(self) -> &'static str {
        match self {
            Self::Sru | Self::HeadToTail | Self::HeadToHead => "SRU",
            Self::Random | Self::Alternating | Self::Block => "COP",
            Self::Markush => "GEN",
        }
    }

    /// Optional CTfile V3000 `SUBTYPE=` token distinguishing repeat patterns cleanly.
    #[must_use]
    pub const fn as_v3000_subtype(self) -> Option<&'static str> {
        match self {
            Self::Sru | Self::Markush => None,
            Self::HeadToTail => Some("HT"),
            Self::HeadToHead => Some("HH"),
            Self::Random => Some("RAN"),
            Self::Alternating => Some("ALT"),
            Self::Block => Some("BLO"),
        }
    }

    /// Parses a CTfile V3000 S-group type + optional `SUBTYPE=` keyword into a [`RepeatPattern`].
    #[must_use]
    pub fn from_v3000(sgroup_type: &str, subtype: Option<&str>) -> Option<Self> {
        let ty = sgroup_type.trim().to_ascii_uppercase();
        let sub = subtype.map(|s| s.trim().to_ascii_uppercase());
        match ty.as_str() {
            "GEN" => Some(Self::Markush),
            "COP" => match sub.as_deref() {
                Some("RAN" | "RANDOM" | "STAT") | None => Some(Self::Random),
                Some("ALT" | "ALTERNATING") => Some(Self::Alternating),
                Some("BLO" | "BLOCK") => Some(Self::Block),
                _ => None,
            },
            "SRU" => match sub.as_deref() {
                None => Some(Self::Sru),
                Some("HT" | "HEAD_TO_TAIL") => Some(Self::HeadToTail),
                Some("HH" | "HEAD_TO_HEAD") => Some(Self::HeadToHead),
                Some("RAN" | "RANDOM") => Some(Self::Random),
                Some("ALT" | "ALTERNATING") => Some(Self::Alternating),
                Some("BLO" | "BLOCK") => Some(Self::Block),
                _ => None,
            },
            _ => None,
        }
    }

    /// Default superscript annotation label rendered at the upper-right of the closing bracket.
    #[must_use]
    pub const fn default_superscript_label(self) -> Option<&'static str> {
        match self {
            Self::Sru | Self::Markush => None,
            Self::HeadToTail => Some("ht"),
            Self::HeadToHead => Some("hh"),
            Self::Random => Some("ran"),
            Self::Alternating => Some("alt"),
            Self::Block => Some("block"),
        }
    }

    /// Default [`PolymerConnectivity`] paired with this pattern.
    #[must_use]
    pub const fn default_connectivity(self) -> PolymerConnectivity {
        match self {
            Self::HeadToTail => PolymerConnectivity::HeadToTail,
            Self::HeadToHead => PolymerConnectivity::HeadToHead,
            Self::Sru | Self::Random | Self::Alternating | Self::Block | Self::Markush => {
                PolymerConnectivity::EitherUnknown
            }
        }
    }
}

const fn is_default_repeat_pattern(p: &RepeatPattern) -> bool {
    matches!(p, RepeatPattern::Sru)
}

/// Directed topology of a bond crossing a [`PolymerBracket`] boundary, resolved against a
/// [`SceneGraph`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct CrossingBondTopology {
    pub bond_id: BondId,
    pub inside_atom: AtomId,
    pub outside_atom: AtomId,
    pub bond_order: BondOrder,
}

/// Structural repeat unit (SRU) or Markush polymer bracket referencing atoms and crossing bonds
/// in a [`SceneGraph`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PolymerBracket {
    pub id: String,
    #[serde(default)]
    pub kind: BracketKind,
    /// Subscript repeat label (e.g., `"n"`, `"m"`, `"10–20"`).
    pub repeat_label: String,
    #[serde(default)]
    pub connectivity: PolymerConnectivity,
    /// Repeat-unit / copolymer / Markush bracket pattern classification.
    #[serde(default, skip_serializing_if = "is_default_repeat_pattern")]
    pub repeat_pattern: RepeatPattern,
    /// Optional explicit superscript label on the closing bracket (e.g., `"ht"`, `"hh"`, `"ran"`,
    /// `"stat"`, `"2+"`). When `None`, [`Self::effective_superscript_label`] falls back to the
    /// pattern's canonical superscript.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub superscript_label: Option<String>,
    /// Bonds crossed by the bracket boundary.
    #[serde(default)]
    pub crossed_bond_ids: Vec<BondId>,
    /// Atoms enclosed inside the repeat unit.
    #[serde(default)]
    pub atom_ids: Vec<AtomId>,
    /// Optional numeric repeat-count hint (e.g., `Some(15.0)` for `"10–20"` or `Some(100.0)`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub repeat_count_hint: Option<f64>,
}

impl PolymerBracket {
    /// Creates a new [`PolymerBracket`] with the given bracket style, subscript repeat label,
    /// enclosed atoms, and crossing bonds.
    #[must_use]
    pub fn new(
        id: impl Into<String>,
        kind: BracketKind,
        repeat_label: impl Into<String>,
        atom_ids: Vec<AtomId>,
        crossed_bond_ids: Vec<BondId>,
    ) -> Self {
        Self {
            id: id.into(),
            kind,
            repeat_label: repeat_label.into(),
            connectivity: PolymerConnectivity::HeadToTail,
            repeat_pattern: RepeatPattern::Sru,
            superscript_label: None,
            crossed_bond_ids,
            atom_ids,
            repeat_count_hint: None,
        }
    }

    /// Sets [`RepeatPattern`] and synchronizes `connectivity` for head-to-tail / head-to-head
    /// patterns.
    #[must_use]
    pub fn with_pattern(mut self, pattern: RepeatPattern) -> Self {
        self.repeat_pattern = pattern;
        match pattern {
            RepeatPattern::HeadToTail => self.connectivity = PolymerConnectivity::HeadToTail,
            RepeatPattern::HeadToHead => self.connectivity = PolymerConnectivity::HeadToHead,
            RepeatPattern::Random
            | RepeatPattern::Alternating
            | RepeatPattern::Block
            | RepeatPattern::Markush => self.connectivity = PolymerConnectivity::EitherUnknown,
            RepeatPattern::Sru => {}
        }
        self
    }

    /// Sets explicit [`PolymerConnectivity`].
    #[must_use]
    pub fn with_connectivity(mut self, connectivity: PolymerConnectivity) -> Self {
        self.connectivity = connectivity;
        self
    }

    /// Sets an explicit superscript label on the closing bracket.
    #[must_use]
    pub fn with_superscript(mut self, label: impl Into<String>) -> Self {
        let s = label.into();
        self.superscript_label = if s.is_empty() { None } else { Some(s) };
        self
    }

    /// Sets a numeric degree-of-polymerization hint for repeat-unit MW estimation.
    #[must_use]
    pub fn with_repeat_count_hint(mut self, count: f64) -> Self {
        self.repeat_count_hint = Some(count);
        self
    }

    /// Returns the subscript repeat label (e.g., `"n"`, `"m"`, `"10–20"`).
    #[must_use]
    pub fn subscript_label(&self) -> &str {
        &self.repeat_label
    }

    /// Returns the effective superscript label on the closing bracket: explicit
    /// `superscript_label` when present, otherwise the canonical label from `repeat_pattern`.
    #[must_use]
    pub fn effective_superscript_label(&self) -> Option<&str> {
        self.superscript_label
            .as_deref()
            .filter(|s| !s.is_empty())
            .or_else(|| self.repeat_pattern.default_superscript_label())
    }

    /// Infers all bonds in `scene` that have exactly one endpoint inside `self.atom_ids` and one
    /// endpoint outside.
    #[must_use]
    pub fn infer_crossing_bonds(&self, scene: &SceneGraph) -> Vec<CrossingBondTopology> {
        let inside: BTreeSet<AtomId> = self.atom_ids.iter().copied().collect();
        let mut out = Vec::new();
        for bond in &scene.bonds {
            let begin_in = inside.contains(&bond.begin);
            let end_in = inside.contains(&bond.end);
            if begin_in && !end_in {
                out.push(CrossingBondTopology {
                    bond_id: bond.id,
                    inside_atom: bond.begin,
                    outside_atom: bond.end,
                    bond_order: bond.order,
                });
            } else if end_in && !begin_in {
                out.push(CrossingBondTopology {
                    bond_id: bond.id,
                    inside_atom: bond.end,
                    outside_atom: bond.begin,
                    bond_order: bond.order,
                });
            }
        }
        out
    }

    /// Resolves and validates the directed inside->outside topology of every bond in
    /// `self.crossed_bond_ids` (or infers boundary-crossing bonds when `crossed_bond_ids` is
    /// empty).
    ///
    /// # Errors
    /// Returns [`ChemExtError::InvalidPolymerBracket`] if any declared crossed bond does not
    /// exist in `scene` or fails to cross between an enclosed atom and an external atom.
    pub fn crossing_bond_topology(
        &self,
        scene: &SceneGraph,
    ) -> Result<Vec<CrossingBondTopology>, ChemExtError> {
        if self.crossed_bond_ids.is_empty() {
            return Ok(self.infer_crossing_bonds(scene));
        }
        let inside: BTreeSet<AtomId> = self.atom_ids.iter().copied().collect();
        let bond_map: BTreeMap<BondId, &SceneBond> = scene.bonds.iter().map(|b| (b.id, b)).collect();
        let mut seen = BTreeSet::new();
        let mut out = Vec::with_capacity(self.crossed_bond_ids.len());

        for &bid in &self.crossed_bond_ids {
            if !seen.insert(bid) {
                return Err(ChemExtError::InvalidPolymerBracket {
                    detail: format!("bracket `{}` lists duplicate crossed bond `{bid}`", self.id),
                });
            }
            let Some(bond) = bond_map.get(&bid) else {
                return Err(ChemExtError::InvalidPolymerBracket {
                    detail: format!("bracket `{}` references unknown bond `{bid}`", self.id),
                });
            };
            let begin_in = inside.contains(&bond.begin);
            let end_in = inside.contains(&bond.end);
            if begin_in == end_in {
                return Err(ChemExtError::InvalidPolymerBracket {
                    detail: format!(
                        "bond `{bid}` in bracket `{}` does not cross the bracket boundary",
                        self.id
                    ),
                });
            }
            let (inside_atom, outside_atom) = if begin_in {
                (bond.begin, bond.end)
            } else {
                (bond.end, bond.begin)
            };
            out.push(CrossingBondTopology {
                bond_id: bond.id,
                inside_atom,
                outside_atom,
                bond_order: bond.order,
            });
        }

        Ok(out)
    }

    /// Strictly validates bracket metadata, atom membership, crossing-bond topology, and numeric
    /// repeat hints against `scene`.
    ///
    /// # Errors
    /// Returns [`ChemExtError::InvalidPolymerBracket`] on empty ID/atoms, duplicate or missing
    /// atoms/bonds, non-crossing bonds, or invalid `repeat_count_hint`.
    pub fn validate_against_scene(&self, scene: &SceneGraph) -> Result<(), ChemExtError> {
        if self.id.trim().is_empty() {
            return Err(ChemExtError::InvalidPolymerBracket {
                detail: "polymer bracket id must not be empty".to_owned(),
            });
        }
        if self.atom_ids.is_empty() {
            return Err(ChemExtError::InvalidPolymerBracket {
                detail: format!("bracket `{}` must enclose at least one atom", self.id),
            });
        }
        let mut seen_atoms = BTreeSet::new();
        for &aid in &self.atom_ids {
            if !seen_atoms.insert(aid) {
                return Err(ChemExtError::InvalidPolymerBracket {
                    detail: format!("bracket `{}` contains duplicate atom `{aid}`", self.id),
                });
            }
            if scene.atom(aid).is_none() {
                return Err(ChemExtError::InvalidPolymerBracket {
                    detail: format!("bracket `{}` references unknown atom `{aid}`", self.id),
                });
            }
        }
        if let Some(hint) = self.repeat_count_hint
            && (!hint.is_finite() || hint < 0.0)
        {
            return Err(ChemExtError::InvalidPolymerBracket {
                detail: format!(
                    "bracket `{}` has invalid repeat_count_hint `{hint}` (must be finite and >= 0)",
                    self.id
                ),
            });
        }
        let _ = self.crossing_bond_topology(scene)?;
        Ok(())
    }
}

/// Molecular formula and weight breakdown computed for a [`PolymerBracket`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RepeatUnitMw {
    /// Hill-system molecular formula of one repeat unit (e.g., `"C2H4O"` for PEG).
    pub repeat_unit_formula: String,
    /// IUPAC average molecular weight of one repeat unit (Da / g·mol⁻¹).
    pub unit_average_mw: f64,
    /// Monoisotopic exact mass of one repeat unit (Da).
    pub unit_exact_mass: f64,
    /// Elemental composition of one repeat unit.
    pub element_counts: BTreeMap<String, u32>,
    /// Net formal charge of one repeat unit.
    pub net_charge: i32,
    /// Average molecular weight of non-dummy end groups attached via crossed bonds (Da).
    pub end_group_average_mw: f64,
    /// Estimated polymer repeat-unit MW (`unit_average_mw * repeat_count_hint`), when available.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub estimated_polymer_mw: Option<f64>,
    /// Estimated total polymer MW (`estimated_polymer_mw + end_group_average_mw`), when available.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub estimated_total_mw: Option<f64>,
}

/// Computes the repeat-unit formula, average MW, monoisotopic exact mass, end-group MW, and
/// optional degree-of-polymerization MW estimate for `bracket` in `scene`.
///
/// Bonds crossing the bracket boundary keep their bond orders on enclosed atoms so implicit
/// hydrogen counts reflect the true divalent/multivalent repeat unit (e.g. `-[CH2-CH2]-` gives
/// `C2H4`, MW ≈ 28.054 Da rather than `C2H6`).
#[must_use]
pub fn compute_repeat_unit_mw(scene: &SceneGraph, bracket: &PolymerBracket) -> RepeatUnitMw {
    let inside_set: BTreeSet<AtomId> = bracket.atom_ids.iter().copied().collect();
    if inside_set.is_empty() {
        return RepeatUnitMw {
            repeat_unit_formula: String::new(),
            unit_average_mw: 0.0,
            unit_exact_mass: 0.0,
            element_counts: BTreeMap::new(),
            net_charge: 0,
            end_group_average_mw: 0.0,
            estimated_polymer_mw: None,
            estimated_total_mw: None,
        };
    }

    let atom_map: BTreeMap<AtomId, &SceneAtom> =
        scene.atoms.iter().map(|a| (a.id, a)).collect();

    // Build an isolated subgraph containing every enclosed atom plus "*" dummy caps for
    // external endpoints of any bond crossing the bracket boundary.
    let mut sub_scene = SceneGraph::new(scene.style_id.clone());
    let mut included_ids: BTreeSet<AtomId> = BTreeSet::new();

    for &aid in &inside_set {
        if let Some(atom) = atom_map.get(&aid) {
            sub_scene.atoms.push((*atom).clone());
            included_ids.insert(aid);
        }
    }

    for sup in &scene.superatoms {
        if inside_set.contains(&sup.attachment_atom) {
            sub_scene.superatoms.push(sup.clone());
        }
    }

    for bond in &scene.bonds {
        if bond.begin == bond.end
            || !atom_map.contains_key(&bond.begin)
            || !atom_map.contains_key(&bond.end)
        {
            continue;
        }
        let begin_in = inside_set.contains(&bond.begin);
        let end_in = inside_set.contains(&bond.end);
        if begin_in || end_in {
            if !begin_in && included_ids.insert(bond.begin) {
                sub_scene
                    .atoms
                    .push(SceneAtom::new(bond.begin, "*", 0.0, 0.0));
            }
            if !end_in && included_ids.insert(bond.end) {
                sub_scene.atoms.push(SceneAtom::new(bond.end, "*", 0.0, 0.0));
            }
            sub_scene.bonds.push(bond.clone());
        }
    }

    for rcb in &scene.ring_crossing_bonds {
        if inside_set.contains(&rcb.external_atom) {
            sub_scene.ring_crossing_bonds.push(rcb.clone());
        }
    }

    let sub_ids: Vec<AtomId> = sub_scene.atoms.iter().map(|a| a.id).collect();
    let unit = calculate_component_formula(&sub_scene, &sub_ids);

    // Compute end-group MW for non-dummy external fragments connected through crossing bonds.
    let end_group_average_mw = compute_end_group_mw(scene, bracket, &inside_set, &atom_map);

    let repeat_count = bracket
        .repeat_count_hint
        .filter(|n| n.is_finite() && *n >= 0.0);
    let estimated_polymer_mw = repeat_count.map(|n| unit.average_mw * n);
    let estimated_total_mw = estimated_polymer_mw.map(|poly| poly + end_group_average_mw);

    RepeatUnitMw {
        repeat_unit_formula: unit.formula,
        unit_average_mw: unit.average_mw,
        unit_exact_mass: unit.exact_mass,
        element_counts: unit.element_counts,
        net_charge: unit.net_charge,
        end_group_average_mw,
        estimated_polymer_mw,
        estimated_total_mw,
    }
}

fn compute_end_group_mw(
    scene: &SceneGraph,
    bracket: &PolymerBracket,
    inside_set: &BTreeSet<AtomId>,
    atom_map: &BTreeMap<AtomId, &SceneAtom>,
) -> f64 {
    let crossed_set: BTreeSet<BondId> = bracket.crossed_bond_ids.iter().copied().collect();
    let mut external_seeds: BTreeSet<AtomId> = BTreeSet::new();

    for bond in &scene.bonds {
        let is_crossing = crossed_set.contains(&bond.id)
            || (crossed_set.is_empty()
                && (inside_set.contains(&bond.begin) ^ inside_set.contains(&bond.end)));
        if !is_crossing {
            continue;
        }
        if inside_set.contains(&bond.begin)
            && !inside_set.contains(&bond.end)
            && atom_map.contains_key(&bond.end)
        {
            external_seeds.insert(bond.end);
        } else if inside_set.contains(&bond.end)
            && !inside_set.contains(&bond.begin)
            && atom_map.contains_key(&bond.begin)
        {
            external_seeds.insert(bond.begin);
        }
    }

    if external_seeds.is_empty() {
        return 0.0;
    }

    // BFS across external atoms without re-entering `inside_set`.
    let mut adj: BTreeMap<AtomId, Vec<AtomId>> = BTreeMap::new();
    for bond in &scene.bonds {
        if bond.begin == bond.end
            || inside_set.contains(&bond.begin)
            || inside_set.contains(&bond.end)
            || !atom_map.contains_key(&bond.begin)
            || !atom_map.contains_key(&bond.end)
        {
            continue;
        }
        adj.entry(bond.begin).or_default().push(bond.end);
        adj.entry(bond.end).or_default().push(bond.begin);
    }

    let mut end_atoms: BTreeSet<AtomId> = BTreeSet::new();
    let mut queue: VecDeque<AtomId> = external_seeds.iter().copied().collect();
    for &seed in &external_seeds {
        end_atoms.insert(seed);
    }
    while let Some(curr) = queue.pop_front() {
        if let Some(neighbors) = adj.get(&curr) {
            for &next in neighbors {
                if end_atoms.insert(next) {
                    queue.push_back(next);
                }
            }
        }
    }

    // Build mini-scene for end-group atoms, capping bracket attachment points with "*" dummies.
    let mut end_scene = SceneGraph::new(scene.style_id.clone());
    let mut included: BTreeSet<AtomId> = BTreeSet::new();
    for &aid in &end_atoms {
        if let Some(atom) = atom_map.get(&aid) {
            end_scene.atoms.push((*atom).clone());
            included.insert(aid);
        }
    }
    for sup in &scene.superatoms {
        if end_atoms.contains(&sup.attachment_atom) {
            end_scene.superatoms.push(sup.clone());
        }
    }
    for bond in &scene.bonds {
        if bond.begin == bond.end
            || !atom_map.contains_key(&bond.begin)
            || !atom_map.contains_key(&bond.end)
        {
            continue;
        }
        let b_end = end_atoms.contains(&bond.begin);
        let e_end = end_atoms.contains(&bond.end);
        if b_end || e_end {
            if !b_end && included.insert(bond.begin) {
                end_scene
                    .atoms
                    .push(SceneAtom::new(bond.begin, "*", 0.0, 0.0));
            }
            if !e_end && included.insert(bond.end) {
                end_scene
                    .atoms
                    .push(SceneAtom::new(bond.end, "*", 0.0, 0.0));
            }
            end_scene.bonds.push(bond.clone());
        }
    }

    let all_ids: Vec<AtomId> = end_scene.atoms.iter().map(|a| a.id).collect();
    calculate_component_formula(&end_scene, &all_ids).average_mw
}

/// Serializes polymer repeat-unit brackets as a CTfile V3000 `BEGIN SGROUP` / `END SGROUP` block.
///
/// Uses each [`AtomId`] / [`BondId`] numeric value directly as the 1-based V3000 index.
/// For scenes with non-sequential IDs, see [`format_v3000_sgroup_block_for_scene`].
#[must_use]
pub fn format_v3000_sgroup_block(brackets: &[PolymerBracket]) -> String {
    if brackets.is_empty() {
        return String::new();
    }
    let mut out = String::from("M  V30 BEGIN SGROUP\n");
    for (idx_zero, bracket) in brackets.iter().enumerate() {
        let sgroup_idx = idx_zero + 1;
        let atom_indices: Vec<u64> = bracket.atom_ids.iter().map(|a| a.raw()).collect();
        let bond_indices: Vec<u64> = bracket.crossed_bond_ids.iter().map(|b| b.raw()).collect();
        write_v3000_sgroup_line(&mut out, sgroup_idx, bracket, &atom_indices, &bond_indices);
    }
    out.push_str("M  V30 END SGROUP\n");
    out
}

/// Serializes polymer brackets as a CTfile V3000 `BEGIN SGROUP` / `END SGROUP` block using the
/// 1-based atom and bond positions in `scene`.
///
/// # Errors
/// Returns [`ChemExtError::InvalidPolymerBracket`] if any referenced atom or bond is absent from
/// `scene`.
pub fn format_v3000_sgroup_block_for_scene(
    scene: &SceneGraph,
    brackets: &[PolymerBracket],
) -> Result<String, ChemExtError> {
    if brackets.is_empty() {
        return Ok(String::new());
    }
    let atom_idx: BTreeMap<AtomId, u64> = scene
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| (a.id, (i + 1) as u64))
        .collect();
    let bond_idx: BTreeMap<BondId, u64> = scene
        .bonds
        .iter()
        .enumerate()
        .map(|(i, b)| (b.id, (i + 1) as u64))
        .collect();

    let mut out = String::from("M  V30 BEGIN SGROUP\n");
    for (idx_zero, bracket) in brackets.iter().enumerate() {
        let mut mapped_atoms = Vec::with_capacity(bracket.atom_ids.len());
        for &aid in &bracket.atom_ids {
            let Some(&pos) = atom_idx.get(&aid) else {
                return Err(ChemExtError::InvalidPolymerBracket {
                    detail: format!(
                        "bracket `{}` references unknown atom `{aid}`",
                        bracket.id
                    ),
                });
            };
            mapped_atoms.push(pos);
        }
        let mut mapped_bonds = Vec::with_capacity(bracket.crossed_bond_ids.len());
        for &bid in &bracket.crossed_bond_ids {
            let Some(&pos) = bond_idx.get(&bid) else {
                return Err(ChemExtError::InvalidPolymerBracket {
                    detail: format!(
                        "bracket `{}` references unknown bond `{bid}`",
                        bracket.id
                    ),
                });
            };
            mapped_bonds.push(pos);
        }
        write_v3000_sgroup_line(&mut out, idx_zero + 1, bracket, &mapped_atoms, &mapped_bonds);
    }
    out.push_str("M  V30 END SGROUP\n");
    Ok(out)
}

fn write_v3000_sgroup_line(
    out: &mut String,
    sgroup_idx: usize,
    bracket: &PolymerBracket,
    atom_indices: &[u64],
    bond_indices: &[u64],
) {
    let sg_type = bracket.repeat_pattern.as_v3000_sgroup_type();
    let _ = write!(out, "M  V30 {sgroup_idx} {sg_type} {sgroup_idx}");
    if !atom_indices.is_empty() {
        let _ = write!(out, " ATOMS=({}", atom_indices.len());
        for &a in atom_indices {
            let _ = write!(out, " {a}");
        }
        out.push(')');
    }
    if !bond_indices.is_empty() {
        let _ = write!(out, " XBONDS=({}", bond_indices.len());
        for &b in bond_indices {
            let _ = write!(out, " {b}");
        }
        out.push(')');
    }
    if let Some(subtype) = bracket.repeat_pattern.as_v3000_subtype() {
        let _ = write!(out, " SUBTYPE={subtype}");
    }
    let _ = write!(out, " CONNECT={}", bracket.connectivity.as_v3000_code());
    if !bracket.repeat_label.is_empty() {
        let _ = write!(out, " LABEL={}", format_v3000_value(&bracket.repeat_label));
    }
    if let Some(ref sup) = bracket.superscript_label
        && !sup.is_empty()
    {
        let _ = write!(out, " SUP={}", format_v3000_value(sup));
    }
    let _ = write!(out, " BRKTYP={}", bracket.kind.as_v3000_brktyp());
    if let Some(hint) = bracket.repeat_count_hint
        && hint.is_finite()
        && hint >= 0.0
    {
        let _ = write!(out, " MULT={}", format_compact_f64(hint));
    }
    let default_id = format!("sru_{sgroup_idx}");
    if !bracket.id.is_empty() && bracket.id != default_id {
        let _ = write!(out, " ID={}", format_v3000_value(&bracket.id));
    }
    out.push('\n');
}

/// Parses polymer `SRU` brackets from a CTfile V3000 `BEGIN SGROUP` / `END SGROUP` block
/// (or a full V3000 molblock containing one).
///
/// Maps 1-based V3000 atom and bond indices directly to [`AtomId`] and [`BondId`].
///
/// # Errors
/// Returns [`ChemExtError::InvalidV3000Sgroup`] on malformed S-group syntax or mismatched counts.
pub fn parse_v3000_sgroup_block(text: &str) -> Result<Vec<PolymerBracket>, ChemExtError> {
    if text.len() > MAX_V3000_INPUT_BYTES {
        return Err(ChemExtError::InvalidV3000Sgroup {
            line: 1,
            detail: format!("V3000 input exceeds {MAX_V3000_INPUT_BYTES} bytes"),
        });
    }

    let statements = join_v3000_statements(text);
    let mut in_sgroup = false;
    let mut brackets = Vec::new();

    for (line_no, stmt) in statements {
        let trimmed = stmt.trim();
        if trimmed == "BEGIN SGROUP" {
            in_sgroup = true;
            continue;
        }
        if trimmed == "END SGROUP" {
            in_sgroup = false;
            continue;
        }
        if !in_sgroup || trimmed.is_empty() {
            continue;
        }

        let tokens = tokenize_v3000_statement(trimmed).map_err(|detail| {
            ChemExtError::InvalidV3000Sgroup {
                line: line_no,
                detail,
            }
        })?;
        if tokens.len() < 3 {
            return Err(ChemExtError::InvalidV3000Sgroup {
                line: line_no,
                detail: format!("expected at least 3 SGROUP fields, got {}", tokens.len()),
            });
        }
        let sgroup_idx: u64 = tokens[0].parse().map_err(|_| ChemExtError::InvalidV3000Sgroup {
            line: line_no,
            detail: format!("invalid SGROUP index `{}`", tokens[0]),
        })?;
        if sgroup_idx == 0 {
            return Err(ChemExtError::InvalidV3000Sgroup {
                line: line_no,
                detail: "SGROUP index must be >= 1".to_owned(),
            });
        }

        let sgroup_type = tokens[1].to_ascii_uppercase();
        if !matches!(sgroup_type.as_str(), "SRU" | "COP" | "GEN") {
            // Skip non-bracket S-groups (e.g., SUP, MUL, MON, DAT) cleanly.
            continue;
        }

        let mut id = format!("sru_{sgroup_idx}");
        let mut kind = BracketKind::Square;
        let mut repeat_label = if sgroup_type == "GEN" {
            String::new()
        } else {
            "n".to_owned()
        };
        let mut connectivity = PolymerConnectivity::EitherUnknown;
        let mut subtype: Option<String> = None;
        let mut superscript_label: Option<String> = None;
        let mut atom_ids = Vec::new();
        let mut crossed_bond_ids = Vec::new();
        let mut repeat_count_hint = None;

        for token in &tokens[3..] {
            let Some((raw_key, raw_val)) = token.split_once('=') else {
                continue;
            };
            match raw_key.to_ascii_uppercase().as_str() {
                "ATOMS" => {
                    let nums = parse_v3000_index_list(raw_val).map_err(|detail| {
                        ChemExtError::InvalidV3000Sgroup {
                            line: line_no,
                            detail: format!("ATOMS: {detail}"),
                        }
                    })?;
                    atom_ids = nums.into_iter().map(AtomId).collect();
                }
                "XBONDS" => {
                    let nums = parse_v3000_index_list(raw_val).map_err(|detail| {
                        ChemExtError::InvalidV3000Sgroup {
                            line: line_no,
                            detail: format!("XBONDS: {detail}"),
                        }
                    })?;
                    crossed_bond_ids = nums.into_iter().map(BondId).collect();
                }
                "CONNECT" => {
                    connectivity = PolymerConnectivity::from_v3000_code(&unquote_v3000_value(
                        raw_val,
                    ))
                    .ok_or_else(|| ChemExtError::InvalidV3000Sgroup {
                        line: line_no,
                        detail: format!("unknown CONNECT code `{raw_val}`"),
                    })?;
                }
                "SUBTYPE" => {
                    subtype = Some(unquote_v3000_value(raw_val));
                }
                "LABEL" | "SMT" => {
                    repeat_label = unquote_v3000_value(raw_val);
                }
                "SUP" => {
                    let parsed_sup = unquote_v3000_value(raw_val);
                    if !parsed_sup.is_empty() {
                        superscript_label = Some(parsed_sup);
                    }
                }
                "BRKTYP" => {
                    kind = BracketKind::from_v3000_brktyp(&unquote_v3000_value(raw_val))
                        .ok_or_else(|| ChemExtError::InvalidV3000Sgroup {
                            line: line_no,
                            detail: format!("unknown BRKTYP `{raw_val}`"),
                        })?;
                }
                "MULT" => {
                    let unquoted = unquote_v3000_value(raw_val);
                    let val: f64 = unquoted.parse().map_err(|_| {
                        ChemExtError::InvalidV3000Sgroup {
                            line: line_no,
                            detail: format!("invalid MULT value `{unquoted}`"),
                        }
                    })?;
                    if !val.is_finite() || val < 0.0 {
                        return Err(ChemExtError::InvalidV3000Sgroup {
                            line: line_no,
                            detail: format!("MULT value `{unquoted}` must be finite and >= 0"),
                        });
                    }
                    repeat_count_hint = Some(val);
                }
                "ID" => {
                    let parsed_id = unquote_v3000_value(raw_val);
                    if !parsed_id.is_empty() {
                        id = parsed_id;
                    }
                }
                _ => {}
            }
        }

        let repeat_pattern = RepeatPattern::from_v3000(&sgroup_type, subtype.as_deref())
            .ok_or_else(|| ChemExtError::InvalidV3000Sgroup {
                line: line_no,
                detail: format!(
                    "unknown SGROUP subtype `{}` for type `{sgroup_type}`",
                    subtype.as_deref().unwrap_or("")
                ),
            })?;

        brackets.push(PolymerBracket {
            id,
            kind,
            repeat_label,
            connectivity,
            repeat_pattern,
            superscript_label,
            crossed_bond_ids,
            atom_ids,
            repeat_count_hint,
        });
    }

    if in_sgroup {
        return Err(ChemExtError::InvalidV3000Sgroup {
            line: 0,
            detail: "unterminated `BEGIN SGROUP` block (missing `END SGROUP`)".to_owned(),
        });
    }

    Ok(brackets)
}

/// Parses polymer `SRU` brackets from a V3000 SGROUP block and remaps 1-based atom/bond indices
/// onto `scene`'s actual [`AtomId`] / [`BondId`] values.
///
/// # Errors
/// Returns [`ChemExtError::InvalidV3000Sgroup`] on syntax errors or out-of-range indices.
pub fn parse_v3000_sgroup_block_for_scene(
    scene: &SceneGraph,
    text: &str,
) -> Result<Vec<PolymerBracket>, ChemExtError> {
    let mut brackets = parse_v3000_sgroup_block(text)?;
    for bracket in &mut brackets {
        for aid in &mut bracket.atom_ids {
            let pos = usize::try_from(aid.raw())
                .ok()
                .and_then(|n| n.checked_sub(1));
            let Some(atom) = pos.and_then(|i| scene.atoms.get(i)) else {
                return Err(ChemExtError::InvalidV3000Sgroup {
                    line: 0,
                    detail: format!("SGROUP atom index {} out of range for scene", aid.raw()),
                });
            };
            *aid = atom.id;
        }
        for bid in &mut bracket.crossed_bond_ids {
            let pos = usize::try_from(bid.raw())
                .ok()
                .and_then(|n| n.checked_sub(1));
            let Some(bond) = pos.and_then(|i| scene.bonds.get(i)) else {
                return Err(ChemExtError::InvalidV3000Sgroup {
                    line: 0,
                    detail: format!("SGROUP bond index {} out of range for scene", bid.raw()),
                });
            };
            *bid = bond.id;
        }
    }
    Ok(brackets)
}

// ============================================================================
// 2. Markush & R-Group Tables
// ============================================================================

/// One substituent choice in an [`RGroupDef`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RGroupMember {
    /// Human-readable substituent label (e.g., `"OMe"`, `"H"`, `"CF3"`, `"Ph"`).
    pub label: String,
    /// SMILES fragment for substitution (e.g., `"OC"`, `"H"`, `"[H]"`, `"c1ccccc1"`).
    pub smiles: String,
    /// Optional explicit code suffix override.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub code: Option<String>,
}

impl RGroupMember {
    #[must_use]
    pub fn new(label: impl Into<String>, smiles: impl Into<String>) -> Self {
        Self {
            label: label.into(),
            smiles: smiles.into(),
            code: None,
        }
    }
}

/// Definition of one numbered R-group attachment point (`R1`, `R2`, ...).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RGroupDef {
    /// 1-based attachment point number (`1` -> `R1`, `2` -> `R2`, ...).
    pub attachment_point: u16,
    /// Display label (typically `"R1"`, `"R2"`, ...).
    pub label: String,
    /// Candidate substituent fragments at this attachment point.
    pub members: Vec<RGroupMember>,
}

impl RGroupDef {
    /// Creates an [`RGroupDef`] with canonical label `"R{attachment_point}"`.
    #[must_use]
    pub fn new(attachment_point: u16, members: Vec<RGroupMember>) -> Self {
        Self {
            attachment_point,
            label: format!("R{attachment_point}"),
            members,
        }
    }
}

fn default_series_prefix() -> String {
    "1".to_owned()
}

/// Collection of numbered R-group definitions attached to a Markush core scaffold.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RGroupTable {
    /// Compound series prefix used when generating labels (e.g., `"1"` -> `"1a"`, `"1b"`, ...).
    #[serde(default = "default_series_prefix")]
    pub series_prefix: String,
    /// Numbered R-group definitions.
    #[serde(default)]
    pub groups: Vec<RGroupDef>,
}

impl Default for RGroupTable {
    fn default() -> Self {
        Self {
            series_prefix: default_series_prefix(),
            groups: Vec::new(),
        }
    }
}

impl RGroupTable {
    #[must_use]
    pub fn new(series_prefix: impl Into<String>, groups: Vec<RGroupDef>) -> Self {
        Self {
            series_prefix: series_prefix.into(),
            groups,
        }
    }
}

/// Single R-group substituent selection inside an enumerated [`MarkushProduct`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct MarkushAssignment {
    pub attachment_point: u16,
    pub group_label: String,
    pub member_label: String,
    pub member_smiles: String,
}

/// One deterministic enumerated product from a Markush library expansion.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct MarkushProduct {
    /// 1-based position in the enumerated library.
    pub index: usize,
    /// Deterministic compound code (e.g., `"1a"`, `"1b"`, ..., `"1aa"`).
    pub compound_code: String,
    /// Publication-ready substituent label (e.g., `"1a (R1=OMe, R2=H)"`).
    pub display_label: String,
    /// Substituted SMILES with ring-closure digits disambiguated.
    pub smiles: String,
    /// Substituent choices ordered by ascending `attachment_point`.
    pub assignments: Vec<MarkushAssignment>,
}

/// Output of [`enumerate_markush_combinations`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct MarkushEnumeration {
    pub core_smiles: String,
    /// Full Cartesian product size (saturating at `usize::MAX`).
    pub total_combinations: usize,
    /// Applied enumeration cap (`min(max_products, MAX_MARKUSH_PRODUCTS)`).
    pub effective_cap: usize,
    /// `true` when the library was truncated by `effective_cap`.
    pub truncated: bool,
    pub products: Vec<MarkushProduct>,
}

/// Deterministically enumerates Markush combinations for `core_smiles` and `table`, safely capped
/// at `min(max_products, MAX_MARKUSH_PRODUCTS)` (`<= 512`).
///
/// Supported core attachment placeholders for attachment point `k`:
/// `[*:k]`, `[k*]`, `[Rk]`, and `Rk`. Substituent fragments with ring closures have their ring
/// digits automatically remapped so they never collide with ring closures in `core_smiles` or
/// other substituents.
///
/// # Errors
/// Returns [`ChemExtError::InvalidMarkushSpec`] if `core_smiles` is empty, an attachment point is
/// `0` or duplicated, or any R-group has no members.
pub fn enumerate_markush_combinations(
    core_smiles: &str,
    table: &RGroupTable,
    max_products: usize,
) -> Result<MarkushEnumeration, ChemExtError> {
    let trimmed_core = core_smiles.trim();
    if trimmed_core.is_empty() {
        return Err(ChemExtError::InvalidMarkushSpec {
            detail: "core_smiles must not be empty".to_owned(),
        });
    }

    let mut groups: Vec<&RGroupDef> = table.groups.iter().collect();
    groups.sort_by_key(|g| g.attachment_point);

    let mut seen_points = BTreeSet::new();
    for g in &groups {
        if g.attachment_point == 0 {
            return Err(ChemExtError::InvalidMarkushSpec {
                detail: "R-group attachment_point must be >= 1".to_owned(),
            });
        }
        if !seen_points.insert(g.attachment_point) {
            return Err(ChemExtError::InvalidMarkushSpec {
                detail: format!("duplicate R-group attachment_point R{}", g.attachment_point),
            });
        }
        if g.members.is_empty() {
            return Err(ChemExtError::InvalidMarkushSpec {
                detail: format!("R-group R{} must have at least one member", g.attachment_point),
            });
        }
    }

    let effective_cap = max_products.min(MAX_MARKUSH_PRODUCTS);
    let prefix = if table.series_prefix.trim().is_empty() {
        "1"
    } else {
        table.series_prefix.trim()
    };

    if groups.is_empty() {
        let products = if effective_cap == 0 {
            Vec::new()
        } else {
            let code = format!("{prefix}{}", alphabetical_suffix(0));
            vec![MarkushProduct {
                index: 1,
                compound_code: code.clone(),
                display_label: code,
                smiles: trimmed_core.to_owned(),
                assignments: Vec::new(),
            }]
        };
        return Ok(MarkushEnumeration {
            core_smiles: trimmed_core.to_owned(),
            total_combinations: 1,
            effective_cap,
            truncated: products.is_empty(),
            products,
        });
    }

    let mut total_combinations: usize = 1;
    for g in &groups {
        total_combinations = total_combinations.saturating_mul(g.members.len());
    }

    let target_count = total_combinations.min(effective_cap);
    let mut products = Vec::with_capacity(target_count);
    let mut indices = vec![0usize; groups.len()];

    for prod_idx in 0..target_count {
        let mut assignments = Vec::with_capacity(groups.len());
        let mut subst_map: BTreeMap<u16, &str> = BTreeMap::new();
        let mut label_parts = Vec::with_capacity(groups.len());

        for (g_i, g) in groups.iter().enumerate() {
            let member = &g.members[indices[g_i]];
            let group_label = if g.label.trim().is_empty() {
                format!("R{}", g.attachment_point)
            } else {
                g.label.trim().to_owned()
            };
            label_parts.push(format!("{group_label}={}", member.label));
            subst_map.insert(g.attachment_point, member.smiles.as_str());
            assignments.push(MarkushAssignment {
                attachment_point: g.attachment_point,
                group_label,
                member_label: member.label.clone(),
                member_smiles: member.smiles.clone(),
            });
        }

        let compound_code = format!("{prefix}{}", alphabetical_suffix(prod_idx));
        let display_label = format!("{compound_code} ({})", label_parts.join(", "));
        let smiles = substitute_markush_smiles(trimmed_core, &subst_map);

        products.push(MarkushProduct {
            index: prod_idx + 1,
            compound_code,
            display_label,
            smiles,
            assignments,
        });

        // Advance mixed-radix odometer (rightmost R-group varies fastest).
        for pos in (0..groups.len()).rev() {
            indices[pos] += 1;
            if indices[pos] < groups[pos].members.len() {
                break;
            }
            indices[pos] = 0;
        }
    }

    Ok(MarkushEnumeration {
        core_smiles: trimmed_core.to_owned(),
        total_combinations,
        effective_cap,
        truncated: total_combinations > products.len(),
        products,
    })
}

/// Bijective base-26 lowercase lettering: 0 -> "a", 25 -> "z", 26 -> "aa", 27 -> "ab", ...
fn alphabetical_suffix(mut index: usize) -> String {
    let mut chars = Vec::new();
    loop {
        let rem = (index % 26) as u8;
        chars.push((b'a' + rem) as char);
        if index < 26 {
            break;
        }
        index = (index / 26) - 1;
    }
    chars.reverse();
    chars.into_iter().collect()
}

fn substitute_markush_smiles(core: &str, subst_map: &BTreeMap<u16, &str>) -> String {
    let mut max_ring = find_max_smiles_ring_digit(core);
    let bytes = core.as_bytes();
    let mut out = String::with_capacity(core.len() + 32);
    let mut i = 0usize;

    while i < bytes.len() {
        // Check parenthesized placeholder like `([*:1])`, `([1*])`, `([R1])`, `(R1)`
        if bytes[i] == b'('
            && let Some((ap, after_placeholder)) = parse_rgroup_placeholder(core, i + 1)
            && after_placeholder < bytes.len()
            && bytes[after_placeholder] == b')'
            && let Some(&raw_frag) = subst_map.get(&ap)
        {
            let cleaned = strip_leading_attachment_marker(raw_frag);
            if is_hydrogen_fragment(cleaned) && can_elide_hydrogen_branch(&out) {
                // Elide `([*:k])` completely when substituting implicit hydrogen on achiral atom.
                i = after_placeholder + 1;
                continue;
            }
            let normalized = normalize_fragment_smiles(cleaned, &mut max_ring);
            out.push('(');
            out.push_str(&normalized);
            out.push(')');
            i = after_placeholder + 1;
            continue;
        }

        // Check unparenthesized placeholder `[*:k]`, `[k*]`, `[Rk]`, or `Rk`.
        if let Some((ap, after_placeholder)) = parse_rgroup_placeholder(core, i)
            && let Some(&raw_frag) = subst_map.get(&ap)
        {
            let cleaned = strip_leading_attachment_marker(raw_frag);
            let at_end = after_placeholder == bytes.len();
            if is_hydrogen_fragment(cleaned)
                && !out.is_empty()
                && at_end
                && can_elide_hydrogen_branch(&out)
            {
                i = after_placeholder;
                continue;
            }
            let normalized = normalize_fragment_smiles(cleaned, &mut max_ring);
            let needs_parens = !out.is_empty()
                && !at_end
                && !out.ends_with('(')
                && bytes[after_placeholder] != b')'
                && normalized.len() > 1
                && !normalized.starts_with('[');
            if needs_parens {
                out.push('(');
                out.push_str(&normalized);
                out.push(')');
            } else {
                out.push_str(&normalized);
            }
            i = after_placeholder;
            continue;
        }

        // Copy regular UTF-8 char.
        let ch = core[i..].chars().next().unwrap_or_default();
        out.push(ch);
        i += ch.len_utf8();
    }

    out
}

fn parse_rgroup_placeholder(s: &str, start: usize) -> Option<(u16, usize)> {
    let rest = s.get(start..)?;
    if let Some(after_open) = rest.strip_prefix('[')
        && let Some(close_rel) = after_open.find(']')
    {
        let inner = &after_open[..close_rel];
        let end_pos = start + 1 + close_rel + 1;
        // `[*:k]`
        if let Some(digits) = inner.strip_prefix("*:")
            && !digits.is_empty()
            && digits.bytes().all(|b| b.is_ascii_digit())
            && let Ok(ap) = digits.parse::<u16>()
            && ap > 0
        {
            return Some((ap, end_pos));
        }
        // `[k*]`
        if let Some(digits) = inner.strip_suffix('*')
            && !digits.is_empty()
            && digits.bytes().all(|b| b.is_ascii_digit())
            && let Ok(ap) = digits.parse::<u16>()
            && ap > 0
        {
            return Some((ap, end_pos));
        }
        // `[Rk]`
        if let Some(digits) = inner.strip_prefix('R')
            && !digits.is_empty()
            && digits.bytes().all(|b| b.is_ascii_digit())
            && let Ok(ap) = digits.parse::<u16>()
            && ap > 0
        {
            return Some((ap, end_pos));
        }
    }

    // Bare `Rk` (outside `[...]`, followed by digits only).
    if let Some(after_r) = rest.strip_prefix('R') {
        let digit_len = after_r
            .bytes()
            .take_while(|b| b.is_ascii_digit())
            .count();
        if digit_len > 0
            && let Ok(ap) = after_r[..digit_len].parse::<u16>()
            && ap > 0
        {
            return Some((ap, start + 1 + digit_len));
        }
    }

    None
}

fn strip_leading_attachment_marker(frag: &str) -> &str {
    let trimmed = frag.trim();
    if let Some(rest) = trimmed.strip_prefix('[')
        && let Some(close) = rest.find(']')
    {
        let inner = &rest[..close];
        let is_dummy = inner == "*"
            || inner.starts_with("*:")
            || (inner.ends_with('*')
                && inner[..inner.len() - 1]
                    .bytes()
                    .all(|b| b.is_ascii_digit()));
        if is_dummy {
            return rest[close + 1..].trim_start_matches('-');
        }
    }
    if let Some(rest) = trimmed.strip_prefix('*') {
        return rest.trim_start_matches('-');
    }
    trimmed
}

fn is_hydrogen_fragment(frag: &str) -> bool {
    matches!(frag, "" | "H" | "[H]")
}

fn can_elide_hydrogen_branch(prefix: &str) -> bool {
    let Some(last) = prefix.chars().last() else {
        return false;
    };
    if matches!(last, '=' | '#' | '$' | '/' | '\\' | '-' | '.' | '(') {
        return false;
    }
    // Preserve explicit `[H]` on tetrahedral chiral bracket atoms (`[C@H]`, `[C@@]`).
    if last == ']'
        && let Some(open) = prefix.rfind('[')
        && prefix[open..].contains('@')
    {
        return false;
    }
    true
}

fn normalize_fragment_smiles(frag: &str, max_ring: &mut u32) -> String {
    if frag.is_empty() || frag == "H" {
        return "[H]".to_owned();
    }
    remap_smiles_ring_digits(frag, max_ring)
}

fn find_max_smiles_ring_digit(smiles: &str) -> u32 {
    let bytes = smiles.as_bytes();
    let mut max_id = 0u32;
    let mut in_bracket = false;
    let mut i = 0usize;
    while i < bytes.len() {
        match bytes[i] {
            b'[' => {
                in_bracket = true;
                i += 1;
            }
            b']' => {
                in_bracket = false;
                i += 1;
            }
            b'R' if !in_bracket => {
                // Skip bare `R<digits>` Markush placeholder.
                i += 1;
                while i < bytes.len() && bytes[i].is_ascii_digit() {
                    i += 1;
                }
            }
            b'%' if !in_bracket
                && i + 2 < bytes.len()
                && bytes[i + 1].is_ascii_digit()
                && bytes[i + 2].is_ascii_digit() =>
            {
                let d = u32::from(bytes[i + 1] - b'0') * 10 + u32::from(bytes[i + 2] - b'0');
                max_id = max_id.max(d);
                i += 3;
            }
            b if !in_bracket && b.is_ascii_digit() => {
                let d = u32::from(b - b'0');
                max_id = max_id.max(d);
                i += 1;
            }
            _ => {
                i += 1;
            }
        }
    }
    max_id
}

fn remap_smiles_ring_digits(frag: &str, max_ring: &mut u32) -> String {
    let bytes = frag.as_bytes();
    let mut remap: BTreeMap<u32, u32> = BTreeMap::new();
    let mut out = String::with_capacity(frag.len() + 4);
    let mut in_bracket = false;
    let mut i = 0usize;

    while i < bytes.len() {
        let b = bytes[i];
        if b == b'[' {
            in_bracket = true;
            out.push('[');
            i += 1;
            continue;
        }
        if b == b']' {
            in_bracket = false;
            out.push(']');
            i += 1;
            continue;
        }
        if !in_bracket {
            if b == b'%'
                && i + 2 < bytes.len()
                && bytes[i + 1].is_ascii_digit()
                && bytes[i + 2].is_ascii_digit()
            {
                let orig = u32::from(bytes[i + 1] - b'0') * 10 + u32::from(bytes[i + 2] - b'0');
                let mapped = *remap.entry(orig).or_insert_with(|| {
                    *max_ring = max_ring.saturating_add(1);
                    *max_ring
                });
                push_smiles_ring_token(&mut out, mapped);
                i += 3;
                continue;
            }
            if b.is_ascii_digit() {
                let orig = u32::from(b - b'0');
                let mapped = *remap.entry(orig).or_insert_with(|| {
                    *max_ring = max_ring.saturating_add(1);
                    *max_ring
                });
                push_smiles_ring_token(&mut out, mapped);
                i += 1;
                continue;
            }
        }
        let ch = frag[i..].chars().next().unwrap_or_default();
        out.push(ch);
        i += ch.len_utf8();
    }
    out
}

fn push_smiles_ring_token(out: &mut String, ring_id: u32) {
    if ring_id < 10 {
        let _ = write!(out, "{ring_id}");
    } else {
        let _ = write!(out, "%{ring_id:02}");
    }
}

// ============================================================================
// 3. Enhanced Stereochemistry (ABS / OR / AND)
// ============================================================================

/// Enhanced stereochemistry group classification.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum EnhancedStereoKind {
    /// Absolute known configuration (`abs`).
    Abs,
    /// Single enantiomer of unknown absolute configuration (`or<n>`, relative stereochemistry).
    Or { group_id: u16 },
    /// Mixture of both enantiomers (`&<n>`, racemic/enantiomeric mixture).
    And { group_id: u16 },
}

impl EnhancedStereoKind {
    /// Short 2D canvas annotation label (`"abs"`, `"or1"`, `"&1"`).
    #[must_use]
    pub fn canvas_label(self) -> String {
        match self {
            Self::Abs => "abs".to_owned(),
            Self::Or { group_id } => format!("or{group_id}"),
            Self::And { group_id } => format!("&{group_id}"),
        }
    }

    /// Canonical CTfile V3000 collection tag (`MDLV30/STEABS`, `MDLV30/STEREL<n>`,
    /// `MDLV30/STERAC<n>`).
    #[must_use]
    pub fn v3000_tag(self) -> String {
        self.ctfile_collection_tag()
    }

    /// Standard CTfile V3000 collection tag (`MDLV30/STEABS`, `MDLV30/STEREL<n>`,
    /// `MDLV30/STERAC<n>`).
    #[must_use]
    pub fn ctfile_collection_tag(self) -> String {
        match self {
            Self::Abs => "MDLV30/STEABS".to_owned(),
            Self::Or { group_id } => format!("MDLV30/STEREL{group_id}"),
            Self::And { group_id } => format!("MDLV30/STERAC{group_id}"),
        }
    }

    /// Parses a V3000 enhanced-stereo collection tag (`MDLV30/STEABS`, `MDLV30/STEREL<n>`,
    /// `MDLV30/STERAC<n>`, as well as `MDLV30/STEOR<n>` / `MDLV30/STEAND<n>` aliases).
    #[must_use]
    pub fn from_v3000_tag(tag: &str) -> Option<Self> {
        let upper = tag.trim().to_ascii_uppercase();
        let body = upper.strip_prefix("MDLV30/").unwrap_or(&upper);
        if body == "STEABS" {
            return Some(Self::Abs);
        }
        if let Some(num) = body
            .strip_prefix("STEOR")
            .or_else(|| body.strip_prefix("STEREL"))
            && let Ok(group_id) = num.parse::<u16>()
            && group_id >= 1
        {
            return Some(Self::Or { group_id });
        }
        if let Some(num) = body
            .strip_prefix("STEAND")
            .or_else(|| body.strip_prefix("STERAC"))
            && let Ok(group_id) = num.parse::<u16>()
            && group_id >= 1
        {
            return Some(Self::And { group_id });
        }
        None
    }
}

/// Enhanced stereochemistry group mapping an [`EnhancedStereoKind`] (`Abs`, `Or { group_id }`,
/// `And { group_id }`) to the stereocenter atoms in that group.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct EnhancedStereoGroup {
    pub kind: EnhancedStereoKind,
    pub atom_ids: Vec<AtomId>,
}

impl EnhancedStereoGroup {
    #[must_use]
    pub fn abs(atom_ids: Vec<AtomId>) -> Self {
        Self {
            kind: EnhancedStereoKind::Abs,
            atom_ids,
        }
    }

    #[must_use]
    pub fn or(group_id: u16, atom_ids: Vec<AtomId>) -> Self {
        Self {
            kind: EnhancedStereoKind::Or { group_id },
            atom_ids,
        }
    }

    #[must_use]
    pub fn and(group_id: u16, atom_ids: Vec<AtomId>) -> Self {
        Self {
            kind: EnhancedStereoKind::And { group_id },
            atom_ids,
        }
    }

    /// Short canvas annotation label (`"abs"`, `"or1"`, `"&1"`).
    #[must_use]
    pub fn canvas_label(&self) -> String {
        self.kind.canvas_label()
    }
}

/// Converts a slice of [`EnhancedStereoGroup`] records into an ordered map keyed by
/// [`EnhancedStereoKind`], merging atom lists for duplicate group keys deterministically.
#[must_use]
pub fn enhanced_stereo_map(
    groups: &[EnhancedStereoGroup],
) -> BTreeMap<EnhancedStereoKind, Vec<AtomId>> {
    let mut map: BTreeMap<EnhancedStereoKind, BTreeSet<AtomId>> = BTreeMap::new();
    for g in groups {
        let entry = map.entry(g.kind).or_default();
        for &aid in &g.atom_ids {
            entry.insert(aid);
        }
    }
    map.into_iter()
        .map(|(k, set)| (k, set.into_iter().collect()))
        .collect()
}

/// Formats enhanced stereochemistry groups as a V3000 `BEGIN COLLECTION` / `END COLLECTION`
/// block using standard CTfile tags `MDLV30/STEABS`, `MDLV30/STEREL<n>`, and
/// `MDLV30/STERAC<n>`.
///
/// # Errors
/// Returns [`ChemExtError::InvalidEnhancedStereo`] if a group has `group_id == 0` or no atoms.
pub fn format_v3000_enhanced_stereo(
    groups: &[EnhancedStereoGroup],
) -> Result<String, ChemExtError> {
    if groups.is_empty() {
        return Ok(String::new());
    }
    let mut out = String::from("M  V30 BEGIN COLLECTION\n");
    for (i, group) in groups.iter().enumerate() {
        validate_enhanced_stereo_group(group, i + 1)?;
        let _ = write!(
            out,
            "M  V30 {} ATOMS=({}",
            group.kind.ctfile_collection_tag(),
            group.atom_ids.len()
        );
        for aid in &group.atom_ids {
            let _ = write!(out, " {}", aid.raw());
        }
        out.push_str(")\n");
    }
    out.push_str("M  V30 END COLLECTION\n");
    Ok(out)
}

/// Formats enhanced stereochemistry groups as a V3000 `BEGIN COLLECTION` / `END COLLECTION`
/// block, mapping each [`AtomId`] to its 1-based position in `scene`.
///
/// # Errors
/// Returns [`ChemExtError::InvalidEnhancedStereo`] if a group is invalid or references an atom
/// absent from `scene`.
pub fn format_v3000_enhanced_stereo_for_scene(
    scene: &SceneGraph,
    groups: &[EnhancedStereoGroup],
) -> Result<String, ChemExtError> {
    if groups.is_empty() {
        return Ok(String::new());
    }
    let atom_idx: BTreeMap<AtomId, u64> = scene
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| (a.id, (i + 1) as u64))
        .collect();
    let mut remapped = Vec::with_capacity(groups.len());
    for (i, group) in groups.iter().enumerate() {
        validate_enhanced_stereo_group(group, i + 1)?;
        let mut ids = Vec::with_capacity(group.atom_ids.len());
        for &aid in &group.atom_ids {
            let Some(&pos) = atom_idx.get(&aid) else {
                return Err(ChemExtError::InvalidEnhancedStereo {
                    line: i + 1,
                    detail: format!("enhanced stereo group references unknown atom `{aid}`"),
                });
            };
            ids.push(AtomId(pos));
        }
        remapped.push(EnhancedStereoGroup {
            kind: group.kind,
            atom_ids: ids,
        });
    }
    format_v3000_enhanced_stereo(&remapped)
}

fn validate_enhanced_stereo_group(
    group: &EnhancedStereoGroup,
    idx: usize,
) -> Result<(), ChemExtError> {
    match group.kind {
        EnhancedStereoKind::Or { group_id: 0 } | EnhancedStereoKind::And { group_id: 0 } => {
            return Err(ChemExtError::InvalidEnhancedStereo {
                line: idx,
                detail: "enhanced stereo group_id must be >= 1".to_owned(),
            });
        }
        _ => {}
    }
    if group.atom_ids.is_empty() {
        return Err(ChemExtError::InvalidEnhancedStereo {
            line: idx,
            detail: format!(
                "enhanced stereo group `{}` must contain at least one atom",
                group.kind.ctfile_collection_tag()
            ),
        });
    }
    Ok(())
}

/// Parses enhanced stereochemistry groups from a V3000 `BEGIN COLLECTION` / `END COLLECTION`
/// block (or a full V3000 molblock containing one).
///
/// Accepts `MDLV30/STEABS`, `MDLV30/STEOR<n>`, `MDLV30/STEAND<n>`, as well as legacy CTfile
/// `MDLV30/STEREL<n>` (mapped to `Or`) and `MDLV30/STERAC<n>` (mapped to `And`).
///
/// # Errors
/// Returns [`ChemExtError::InvalidEnhancedStereo`] on malformed syntax or invalid atom lists.
pub fn parse_v3000_enhanced_stereo(text: &str) -> Result<Vec<EnhancedStereoGroup>, ChemExtError> {
    if text.len() > MAX_V3000_INPUT_BYTES {
        return Err(ChemExtError::InvalidEnhancedStereo {
            line: 1,
            detail: format!("V3000 input exceeds {MAX_V3000_INPUT_BYTES} bytes"),
        });
    }

    let statements = join_v3000_statements(text);
    let has_collection_block = statements
        .iter()
        .any(|(_, s)| s.trim() == "BEGIN COLLECTION");
    if !has_collection_block
        && statements.iter().any(|(_, s)| s.trim() == "BEGIN CTAB")
    {
        return Ok(Vec::new());
    }
    let mut in_collection = false;
    let mut groups = Vec::new();

    for (line_no, stmt) in statements {
        let trimmed = stmt.trim();
        if trimmed == "BEGIN COLLECTION" {
            in_collection = true;
            continue;
        }
        if trimmed == "END COLLECTION" {
            in_collection = false;
            continue;
        }
        // Allow parsing bare `M  V30 MDLV30/STE...` snippets only when no BEGIN COLLECTION
        // block exists; otherwise ignore all statements outside collection blocks.
        if has_collection_block && !in_collection {
            continue;
        }
        if trimmed.is_empty() {
            continue;
        }

        let tokens = tokenize_v3000_statement(trimmed).map_err(|detail| {
            ChemExtError::InvalidEnhancedStereo {
                line: line_no,
                detail,
            }
        })?;
        if tokens.is_empty() {
            continue;
        }
        let Some(kind) = EnhancedStereoKind::from_v3000_tag(&tokens[0]) else {
            // Skip unrelated V3000 collections (e.g. highlight, cluster, or query collections).
            let upper = tokens[0].to_ascii_uppercase();
            let body = upper.strip_prefix("MDLV30/").unwrap_or(&upper);
            if in_collection && body.starts_with("STE") {
                return Err(ChemExtError::InvalidEnhancedStereo {
                    line: line_no,
                    detail: format!("unrecognized enhanced stereo tag `{}`", tokens[0]),
                });
            }
            continue;
        };

        let mut atom_ids = Vec::new();
        for token in &tokens[1..] {
            if let Some((raw_key, raw_val)) = token.split_once('=')
                && raw_key.eq_ignore_ascii_case("ATOMS")
            {
                let nums = parse_v3000_index_list(raw_val).map_err(|detail| {
                    ChemExtError::InvalidEnhancedStereo {
                        line: line_no,
                        detail: format!("ATOMS: {detail}"),
                    }
                })?;
                atom_ids = nums.into_iter().map(AtomId).collect();
            }
        }
        if atom_ids.is_empty() {
            return Err(ChemExtError::InvalidEnhancedStereo {
                line: line_no,
                detail: format!("enhanced stereo record `{}` missing non-empty ATOMS=(...)", tokens[0]),
            });
        }
        groups.push(EnhancedStereoGroup { kind, atom_ids });
    }

    if in_collection {
        return Err(ChemExtError::InvalidEnhancedStereo {
            line: 0,
            detail: "unterminated `BEGIN COLLECTION` block (missing `END COLLECTION`)".to_owned(),
        });
    }

    Ok(groups)
}

/// Parses enhanced stereochemistry groups and maps 1-based V3000 atom indices onto `scene`.
///
/// # Errors
/// Returns [`ChemExtError::InvalidEnhancedStereo`] on malformed syntax or out-of-range indices.
pub fn parse_v3000_enhanced_stereo_for_scene(
    scene: &SceneGraph,
    text: &str,
) -> Result<Vec<EnhancedStereoGroup>, ChemExtError> {
    let mut groups = parse_v3000_enhanced_stereo(text)?;
    for group in &mut groups {
        for aid in &mut group.atom_ids {
            let pos = usize::try_from(aid.raw())
                .ok()
                .and_then(|n| n.checked_sub(1));
            let Some(atom) = pos.and_then(|i| scene.atoms.get(i)) else {
                return Err(ChemExtError::InvalidEnhancedStereo {
                    line: 0,
                    detail: format!(
                        "enhanced stereo atom index {} out of range for scene",
                        aid.raw()
                    ),
                });
            };
            *aid = atom.id;
        }
    }
    Ok(groups)
}

// ============================================================================
// 4. Organometallic & Coordination Primitives
// ============================================================================

/// Visual stroke style for zero-order non-covalent interactions (H-bonds, π-stacking, agostic).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ZeroOrderStyle {
    #[default]
    Dashed,
    Dotted,
}

/// Coordination (dative) or zero-order non-covalent bond connecting two atoms in a [`SceneGraph`].
#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum CoordinationBond {
    /// Coordinate / dative 2-electron donor bond from ligand donor `from_atom` to `to_metal`.
    Dative {
        from_atom: AtomId,
        to_metal: AtomId,
    },
    /// Zero-order non-covalent bond (hydrogen bond, π-stacking, agostic contact).
    ZeroOrder {
        a: AtomId,
        b: AtomId,
        #[serde(default)]
        style: ZeroOrderStyle,
    },
}

impl CoordinationBond {
    /// Creates a dative 2-electron donor bond from ligand donor `from_atom` to `to_metal`.
    #[must_use]
    pub const fn dative(from_atom: AtomId, to_metal: AtomId) -> Self {
        Self::Dative {
            from_atom,
            to_metal,
        }
    }

    /// Creates a validated dative bond against `scene`, verifying both atoms exist, are distinct,
    /// and `to_metal` is a recognized coordination metal (e.g., `Pd`, `Fe`, `Ru`, `Rh`).
    ///
    /// # Errors
    /// Returns [`ChemExtError::InvalidCoordination`] if either atom is missing, they are equal,
    /// or `to_metal` is not a coordination metal.
    pub fn try_dative(
        scene: &SceneGraph,
        from_atom: AtomId,
        to_metal: AtomId,
    ) -> Result<Self, ChemExtError> {
        if from_atom == to_metal {
            return Err(ChemExtError::InvalidCoordination {
                detail: format!("dative bond cannot connect atom `{from_atom}` to itself"),
            });
        }
        if scene.atom(from_atom).is_none() {
            return Err(ChemExtError::InvalidCoordination {
                detail: format!("dative bond donor atom `{from_atom}` not found in scene"),
            });
        }
        let Some(metal) = scene.atom(to_metal) else {
            return Err(ChemExtError::InvalidCoordination {
                detail: format!("dative bond acceptor metal `{to_metal}` not found in scene"),
            });
        };
        if !is_coordination_metal(&metal.element) {
            return Err(ChemExtError::InvalidCoordination {
                detail: format!(
                    "dative bond acceptor `{to_metal}` (`{}`) is not a recognized coordination metal",
                    metal.element
                ),
            });
        }
        Ok(Self::Dative {
            from_atom,
            to_metal,
        })
    }

    /// Creates a zero-order non-covalent bond (H-bond, π-stacking, agostic contact).
    #[must_use]
    pub const fn zero_order(a: AtomId, b: AtomId, style: ZeroOrderStyle) -> Self {
        Self::ZeroOrder { a, b, style }
    }

    /// Returns the `(first, second)` endpoint atom identifiers.
    #[must_use]
    pub const fn endpoints(&self) -> (AtomId, AtomId) {
        match *self {
            Self::Dative {
                from_atom,
                to_metal,
            } => (from_atom, to_metal),
            Self::ZeroOrder { a, b, .. } => (a, b),
        }
    }

    /// CTfile V3000 bond type code (`9` = coordination/dative, `10` = hydrogen/zero-order).
    #[must_use]
    pub const fn v3000_bond_type(&self) -> u8 {
        match self {
            Self::Dative { .. } => 9,
            Self::ZeroOrder { .. } => 10,
        }
    }
}

/// Standard multi-center π-hapticity order (`η²` through `η⁸`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Hapticity {
    /// η² (e.g., alkene, alkyne, dihydrogen π-complex).
    Eta2 = 2,
    /// η³ (e.g., π-allyl complex).
    Eta3 = 3,
    /// η⁴ (e.g., 1,3-butadiene, cyclobutadiene complex).
    Eta4 = 4,
    /// η⁵ (e.g., cyclopentadienyl / ferrocene sandwich complex).
    Eta5 = 5,
    /// η⁶ (e.g., benzene / arene piano-stool or bis-arene complex).
    Eta6 = 6,
    /// η⁷ (e.g., cycloheptatrienyl / tropylium complex).
    Eta7 = 7,
    /// η⁸ (e.g., cyclooctatetraene / uranocene complex).
    Eta8 = 8,
}

impl Hapticity {
    /// All supported multi-center hapticity orders (`η²`..=`η⁸`).
    pub const ALL: &'static [Self] = &[
        Self::Eta2,
        Self::Eta3,
        Self::Eta4,
        Self::Eta5,
        Self::Eta6,
        Self::Eta7,
        Self::Eta8,
    ];

    /// Number of contiguous coordinated donor atoms (`2`..=`8`).
    #[must_use]
    pub const fn count(self) -> usize {
        self as usize
    }

    /// Converts an atom count in `2..=8` into its typed [`Hapticity`].
    #[must_use]
    pub const fn from_count(count: usize) -> Option<Self> {
        match count {
            2 => Some(Self::Eta2),
            3 => Some(Self::Eta3),
            4 => Some(Self::Eta4),
            5 => Some(Self::Eta5),
            6 => Some(Self::Eta6),
            7 => Some(Self::Eta7),
            8 => Some(Self::Eta8),
            _ => None,
        }
    }

    /// Unicode publication hapticity label (`"η²"`..=`"η⁸"`).
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::Eta2 => "η²",
            Self::Eta3 => "η³",
            Self::Eta4 => "η⁴",
            Self::Eta5 => "η⁵",
            Self::Eta6 => "η⁶",
            Self::Eta7 => "η⁷",
            Self::Eta8 => "η⁸",
        }
    }

    /// ASCII hapticity descriptor (`"eta-2"`..=`"eta-8"`).
    #[must_use]
    pub const fn ascii_label(self) -> &'static str {
        match self {
            Self::Eta2 => "eta-2",
            Self::Eta3 => "eta-3",
            Self::Eta4 => "eta-4",
            Self::Eta5 => "eta-5",
            Self::Eta6 => "eta-6",
            Self::Eta7 => "eta-7",
            Self::Eta8 => "eta-8",
        }
    }

    /// Parses common hapticity strings (`"η5"`, `"η⁵"`, `"eta-5"`, `"eta5"`, `"h5"`).
    #[must_use]
    pub fn from_label(raw: &str) -> Option<Self> {
        let trimmed = raw.trim();
        let rest = trimmed
            .strip_prefix('η')
            .or_else(|| trimmed.strip_prefix('Η'))
            .or_else(|| {
                let lower = trimmed.to_ascii_lowercase();
                if lower.starts_with("eta-") {
                    return Some(&trimmed[4..]);
                }
                if lower.starts_with("eta") {
                    return Some(&trimmed[3..]);
                }
                if lower.starts_with('h') {
                    return Some(&trimmed[1..]);
                }
                None
            })?;
        let digit = match rest.trim() {
            "2" | "²" => 2,
            "3" | "³" => 3,
            "4" | "⁴" => 4,
            "5" | "⁵" => 5,
            "6" | "⁶" => 6,
            "7" | "⁷" => 7,
            "8" | "⁸" => 8,
            _ => return None,
        };
        Self::from_count(digit)
    }
}

/// Multi-center haptic π-coordination group (e.g., ferrocene `η⁵-Cp`, arene `η⁶-C6H6`, allyl `η³`).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct HapticGroup {
    pub metal_atom: AtomId,
    pub ring_atoms: Vec<AtomId>,
    /// Hapticity descriptor string (e.g., `"η⁵"`, `"η⁶"`, `"η³"`).
    pub hapticity_label: String,
}

impl HapticGroup {
    /// Creates a [`HapticGroup`] with an automatically formatted Unicode hapticity label
    /// (e.g., 5 ring atoms -> `"η⁵"`).
    #[must_use]
    pub fn new(metal_atom: AtomId, ring_atoms: Vec<AtomId>) -> Self {
        let hapticity_label = format_hapticity_label(ring_atoms.len());
        Self {
            metal_atom,
            ring_atoms,
            hapticity_label,
        }
    }

    /// Creates a [`HapticGroup`] with an explicit hapticity label.
    #[must_use]
    pub fn with_label(
        metal_atom: AtomId,
        ring_atoms: Vec<AtomId>,
        hapticity_label: impl Into<String>,
    ) -> Self {
        Self {
            metal_atom,
            ring_atoms,
            hapticity_label: hapticity_label.into(),
        }
    }

    /// Creates a validated [`HapticGroup`] for a typed [`Hapticity`] (`η²`..=`η⁸`), verifying
    /// exact ring atom count, uniqueness, and exclusion of `metal_atom`.
    ///
    /// # Errors
    /// Returns [`ChemExtError::InvalidCoordination`] if `ring_atoms.len() != hapticity.count()`,
    /// `metal_atom` appears in `ring_atoms`, or duplicate ring atoms are provided.
    pub fn try_eta(
        metal_atom: AtomId,
        hapticity: Hapticity,
        ring_atoms: Vec<AtomId>,
    ) -> Result<Self, ChemExtError> {
        if ring_atoms.len() != hapticity.count() {
            return Err(ChemExtError::InvalidCoordination {
                detail: format!(
                    "{} haptic group requires exactly {} coordinated atoms (got {})",
                    hapticity.label(),
                    hapticity.count(),
                    ring_atoms.len()
                ),
            });
        }
        let mut seen = BTreeSet::new();
        for &aid in &ring_atoms {
            if aid == metal_atom {
                return Err(ChemExtError::InvalidCoordination {
                    detail: format!(
                        "haptic metal atom `{metal_atom}` cannot also appear in ring_atoms"
                    ),
                });
            }
            if !seen.insert(aid) {
                return Err(ChemExtError::InvalidCoordination {
                    detail: format!("duplicate ring atom `{aid}` in {} haptic group", hapticity.label()),
                });
            }
        }
        Ok(Self {
            metal_atom,
            ring_atoms,
            hapticity_label: hapticity.label().to_owned(),
        })
    }

    /// Convenience constructor for an `η²` π-complex (2 coordinated atoms).
    ///
    /// # Errors
    /// Returns [`ChemExtError::InvalidCoordination`] if atom count or uniqueness checks fail.
    pub fn eta2(metal_atom: AtomId, ring_atoms: Vec<AtomId>) -> Result<Self, ChemExtError> {
        Self::try_eta(metal_atom, Hapticity::Eta2, ring_atoms)
    }

    /// Convenience constructor for an `η³` allyl complex (3 coordinated atoms).
    ///
    /// # Errors
    /// Returns [`ChemExtError::InvalidCoordination`] if atom count or uniqueness checks fail.
    pub fn eta3(metal_atom: AtomId, ring_atoms: Vec<AtomId>) -> Result<Self, ChemExtError> {
        Self::try_eta(metal_atom, Hapticity::Eta3, ring_atoms)
    }

    /// Convenience constructor for an `η⁴` diene complex (4 coordinated atoms).
    ///
    /// # Errors
    /// Returns [`ChemExtError::InvalidCoordination`] if atom count or uniqueness checks fail.
    pub fn eta4(metal_atom: AtomId, ring_atoms: Vec<AtomId>) -> Result<Self, ChemExtError> {
        Self::try_eta(metal_atom, Hapticity::Eta4, ring_atoms)
    }

    /// Convenience constructor for an `η⁵` cyclopentadienyl complex (5 coordinated atoms).
    ///
    /// # Errors
    /// Returns [`ChemExtError::InvalidCoordination`] if atom count or uniqueness checks fail.
    pub fn eta5(metal_atom: AtomId, ring_atoms: Vec<AtomId>) -> Result<Self, ChemExtError> {
        Self::try_eta(metal_atom, Hapticity::Eta5, ring_atoms)
    }

    /// Convenience constructor for an `η⁶` arene/benzene complex (6 coordinated atoms).
    ///
    /// # Errors
    /// Returns [`ChemExtError::InvalidCoordination`] if atom count or uniqueness checks fail.
    pub fn eta6(metal_atom: AtomId, ring_atoms: Vec<AtomId>) -> Result<Self, ChemExtError> {
        Self::try_eta(metal_atom, Hapticity::Eta6, ring_atoms)
    }

    /// Convenience constructor for an `η⁷` tropylium complex (7 coordinated atoms).
    ///
    /// # Errors
    /// Returns [`ChemExtError::InvalidCoordination`] if atom count or uniqueness checks fail.
    pub fn eta7(metal_atom: AtomId, ring_atoms: Vec<AtomId>) -> Result<Self, ChemExtError> {
        Self::try_eta(metal_atom, Hapticity::Eta7, ring_atoms)
    }

    /// Convenience constructor for an `η⁸` cyclooctatetraene complex (8 coordinated atoms).
    ///
    /// # Errors
    /// Returns [`ChemExtError::InvalidCoordination`] if atom count or uniqueness checks fail.
    pub fn eta8(metal_atom: AtomId, ring_atoms: Vec<AtomId>) -> Result<Self, ChemExtError> {
        Self::try_eta(metal_atom, Hapticity::Eta8, ring_atoms)
    }

    /// Number of contiguous π-donor atoms coordinated to `metal_atom`.
    #[must_use]
    pub fn hapticity(&self) -> usize {
        self.ring_atoms.len()
    }

    /// Returns the typed [`Hapticity`] when `ring_atoms.len()` lies in `2..=8`.
    #[must_use]
    pub fn eta_order(&self) -> Option<Hapticity> {
        Hapticity::from_count(self.ring_atoms.len())
    }

    /// Geometric centroid of `ring_atoms` in `scene`, used as the anchor for the metal-to-ring
    /// coordination line.
    #[must_use]
    pub fn ring_centroid(&self, scene: &SceneGraph) -> Option<Point2D> {
        compute_ring_centroid(scene, &self.ring_atoms)
    }
}

/// Computes the 2D arithmetic centroid of `atom_ids` in `scene`.
///
/// Returns `None` if `atom_ids` is empty, any atom is missing, or any coordinate is non-finite.
#[must_use]
pub fn compute_ring_centroid(scene: &SceneGraph, atom_ids: &[AtomId]) -> Option<Point2D> {
    if atom_ids.is_empty() {
        return None;
    }
    let mut sum_x = 0.0;
    let mut sum_y = 0.0;
    for &aid in atom_ids {
        let atom = scene.atom(aid)?;
        if !atom.position.is_finite() {
            return None;
        }
        sum_x += atom.position.x;
        sum_y += atom.position.y;
    }
    let n = atom_ids.len() as f64;
    Some(Point2D::new(sum_x / n, sum_y / n))
}

/// Resolved 2D centroid geometry for a metallocene / sandwich complex (e.g., ferrocene,
/// bis(benzene)chromium, uranocene).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct SandwichCentroidGeometry {
    pub metal_atom: AtomId,
    pub metal_position: Point2D,
    pub upper_centroid: Point2D,
    pub lower_centroid: Point2D,
    /// Midpoint between `upper_centroid` and `lower_centroid` (ideal symmetric metal position).
    pub axis_midpoint: Point2D,
    pub upper_distance_pt: f64,
    pub lower_distance_pt: f64,
    /// Angle `upper_centroid – metal – lower_centroid` in degrees (`180.0°` for linear metallocenes).
    pub centroid_angle_deg: f64,
}

/// Two-ring sandwich metallocene descriptor (e.g., ferrocene `[Fe(η⁵-Cp)2]`,
/// `[Cr(η⁶-C6H6)2]`, or mixed-ring `[Mn(η⁵-Cp)(η⁶-C6H6)]+`).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SandwichComplex {
    pub metal_atom: AtomId,
    pub upper_ring: HapticGroup,
    pub lower_ring: HapticGroup,
}

impl SandwichComplex {
    /// Creates a validated sandwich complex from two disjoint `η²`..=`η⁸` rings coordinated to the
    /// same `metal_atom`.
    ///
    /// # Errors
    /// Returns [`ChemExtError::InvalidCoordination`] if either ring fails `η²`..=`η⁸` validation
    /// or the two rings share any atom.
    pub fn new(
        metal_atom: AtomId,
        upper_ring_atoms: Vec<AtomId>,
        lower_ring_atoms: Vec<AtomId>,
    ) -> Result<Self, ChemExtError> {
        let upper_eta = Hapticity::from_count(upper_ring_atoms.len()).ok_or_else(|| {
            ChemExtError::InvalidCoordination {
                detail: format!(
                    "sandwich upper ring must have 2..=8 atoms (got {})",
                    upper_ring_atoms.len()
                ),
            }
        })?;
        let lower_eta = Hapticity::from_count(lower_ring_atoms.len()).ok_or_else(|| {
            ChemExtError::InvalidCoordination {
                detail: format!(
                    "sandwich lower ring must have 2..=8 atoms (got {})",
                    lower_ring_atoms.len()
                ),
            }
        })?;
        let upper_ring = HapticGroup::try_eta(metal_atom, upper_eta, upper_ring_atoms)?;
        let lower_ring = HapticGroup::try_eta(metal_atom, lower_eta, lower_ring_atoms)?;

        let upper_set: BTreeSet<AtomId> = upper_ring.ring_atoms.iter().copied().collect();
        for &aid in &lower_ring.ring_atoms {
            if upper_set.contains(&aid) {
                return Err(ChemExtError::InvalidCoordination {
                    detail: format!(
                        "sandwich complex rings must be disjoint (shared atom `{aid}`)"
                    ),
                });
            }
        }
        Ok(Self {
            metal_atom,
            upper_ring,
            lower_ring,
        })
    }

    /// Creates a ferrocene-style `bis-(η⁵-Cp)` metallocene sandwich complex.
    ///
    /// # Errors
    /// Returns [`ChemExtError::InvalidCoordination`] if either ring does not contain 5 distinct
    /// atoms disjoint from the other ring and `fe_atom`.
    pub fn ferrocene(
        fe_atom: AtomId,
        upper_cp_atoms: Vec<AtomId>,
        lower_cp_atoms: Vec<AtomId>,
    ) -> Result<Self, ChemExtError> {
        let upper = HapticGroup::eta5(fe_atom, upper_cp_atoms)?;
        let lower = HapticGroup::eta5(fe_atom, lower_cp_atoms)?;
        let upper_set: BTreeSet<AtomId> = upper.ring_atoms.iter().copied().collect();
        for &aid in &lower.ring_atoms {
            if upper_set.contains(&aid) {
                return Err(ChemExtError::InvalidCoordination {
                    detail: format!(
                        "ferrocene Cp rings must be disjoint (shared atom `{aid}`)"
                    ),
                });
            }
        }
        Ok(Self {
            metal_atom: fe_atom,
            upper_ring: upper,
            lower_ring: lower,
        })
    }

    /// Creates a `bis-(η⁶-arene)` sandwich complex (e.g., `Cr(η⁶-C6H6)2`).
    ///
    /// # Errors
    /// Returns [`ChemExtError::InvalidCoordination`] if either ring does not contain 6 distinct
    /// atoms disjoint from the other ring and `metal_atom`.
    pub fn bis_arene(
        metal_atom: AtomId,
        upper_arene_atoms: Vec<AtomId>,
        lower_arene_atoms: Vec<AtomId>,
    ) -> Result<Self, ChemExtError> {
        let upper = HapticGroup::eta6(metal_atom, upper_arene_atoms)?;
        let lower = HapticGroup::eta6(metal_atom, lower_arene_atoms)?;
        let upper_set: BTreeSet<AtomId> = upper.ring_atoms.iter().copied().collect();
        for &aid in &lower.ring_atoms {
            if upper_set.contains(&aid) {
                return Err(ChemExtError::InvalidCoordination {
                    detail: format!(
                        "bis-arene rings must be disjoint (shared atom `{aid}`)"
                    ),
                });
            }
        }
        Ok(Self {
            metal_atom,
            upper_ring: upper,
            lower_ring: lower,
        })
    }

    /// Returns the pair of [`HapticGroup`]s representing both sandwich rings.
    #[must_use]
    pub fn haptic_groups(&self) -> [HapticGroup; 2] {
        [self.upper_ring.clone(), self.lower_ring.clone()]
    }

    /// Returns the ideal symmetric metal center coordinates halfway between the upper and lower
    /// ring centroids in `scene`.
    #[must_use]
    pub fn ideal_metal_position(&self, scene: &SceneGraph) -> Option<Point2D> {
        let u = self.upper_ring.ring_centroid(scene)?;
        let l = self.lower_ring.ring_centroid(scene)?;
        Some(Point2D::new((u.x + l.x) * 0.5, (u.y + l.y) * 0.5))
    }

    /// Computes both ring centroids, metal-to-centroid distances, axis midpoint, and the
    /// `upper_centroid – metal – lower_centroid` angle in degrees.
    ///
    /// # Errors
    /// Returns [`ChemExtError::InvalidCoordination`] if the metal or any ring atom is missing or
    /// has non-finite coordinates.
    pub fn centroid_geometry(
        &self,
        scene: &SceneGraph,
    ) -> Result<SandwichCentroidGeometry, ChemExtError> {
        let Some(metal) = scene.atom(self.metal_atom) else {
            return Err(ChemExtError::InvalidCoordination {
                detail: format!("sandwich metal atom `{}` not found in scene", self.metal_atom),
            });
        };
        if !metal.position.is_finite() {
            return Err(ChemExtError::InvalidCoordination {
                detail: format!(
                    "sandwich metal atom `{}` has non-finite coordinates",
                    self.metal_atom
                ),
            });
        }
        let upper_centroid = self.upper_ring.ring_centroid(scene).ok_or_else(|| {
            ChemExtError::InvalidCoordination {
                detail: "unable to compute upper sandwich ring centroid in scene".to_owned(),
            }
        })?;
        let lower_centroid = self.lower_ring.ring_centroid(scene).ok_or_else(|| {
            ChemExtError::InvalidCoordination {
                detail: "unable to compute lower sandwich ring centroid in scene".to_owned(),
            }
        })?;

        let ux = upper_centroid.x - metal.position.x;
        let uy = upper_centroid.y - metal.position.y;
        let lx = lower_centroid.x - metal.position.x;
        let ly = lower_centroid.y - metal.position.y;
        let upper_distance_pt = ux.hypot(uy);
        let lower_distance_pt = lx.hypot(ly);
        let denom = upper_distance_pt * lower_distance_pt;
        let centroid_angle_deg = if denom > 1e-12 {
            ((ux * lx + uy * ly) / denom).clamp(-1.0, 1.0).acos().to_degrees()
        } else {
            0.0
        };

        Ok(SandwichCentroidGeometry {
            metal_atom: self.metal_atom,
            metal_position: metal.position,
            upper_centroid,
            lower_centroid,
            axis_midpoint: Point2D::new(
                (upper_centroid.x + lower_centroid.x) * 0.5,
                (upper_centroid.y + lower_centroid.y) * 0.5,
            ),
            upper_distance_pt,
            lower_distance_pt,
            centroid_angle_deg,
        })
    }
}

/// Chemical meaning of a [`WavyBond`] overlay.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum WavyBondPurpose {
    /// Unspecified stereocenter / `E`/`Z` double-bond mixture ("either" wavy bond).
    #[default]
    StereoUnspecified,
    /// Perpendicular wavy attachment-point cut across an open ligand / R-group valence.
    AttachmentCut,
}

const fn default_wavy_amplitude_pt() -> f64 {
    1.6
}

/// Wavy bond annotation (undefined stereochemistry or fragment/ligand attachment cut).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct WavyBond {
    pub a: AtomId,
    pub b: AtomId,
    #[serde(default)]
    pub purpose: WavyBondPurpose,
    #[serde(default = "default_wavy_amplitude_pt")]
    pub amplitude_pt: f64,
}

impl WavyBond {
    /// Creates a [`WavyBond`] between two distinct atoms with default publication amplitude.
    #[must_use]
    pub const fn new(a: AtomId, b: AtomId, purpose: WavyBondPurpose) -> Self {
        Self {
            a,
            b,
            purpose,
            amplitude_pt: default_wavy_amplitude_pt(),
        }
    }

    /// Validates that both endpoints exist in `scene`, are distinct, and `amplitude_pt` is finite
    /// and positive.
    ///
    /// # Errors
    /// Returns [`ChemExtError::InvalidCoordination`] on missing/identical endpoints or invalid
    /// amplitude.
    pub fn validate_against_scene(&self, scene: &SceneGraph) -> Result<(), ChemExtError> {
        if self.a == self.b {
            return Err(ChemExtError::InvalidCoordination {
                detail: format!("wavy bond cannot connect atom `{}` to itself", self.a),
            });
        }
        if scene.atom(self.a).is_none() {
            return Err(ChemExtError::InvalidCoordination {
                detail: format!("wavy bond references unknown atom `{}`", self.a),
            });
        }
        if scene.atom(self.b).is_none() {
            return Err(ChemExtError::InvalidCoordination {
                detail: format!("wavy bond references unknown atom `{}`", self.b),
            });
        }
        if !self.amplitude_pt.is_finite() || self.amplitude_pt <= 0.0 {
            return Err(ChemExtError::InvalidCoordination {
                detail: format!(
                    "wavy bond amplitude_pt `{}` must be finite and > 0",
                    self.amplitude_pt
                ),
            });
        }
        Ok(())
    }
}

const fn default_undercut_gap_pt() -> f64 {
    3.2
}

/// Front-over-back bond crossing undercut (whiteout bridge gap on `back_bond` where `front_bond`
/// passes over it in 2D projection, e.g., bridged organometallics and metallocenes).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FrontUndercutBond {
    pub front_bond: BondId,
    pub back_bond: BondId,
    /// Total gap width carved out of `back_bond` around the crossing point in points (`pt`).
    #[serde(default = "default_undercut_gap_pt")]
    pub gap_pt: f64,
}

impl FrontUndercutBond {
    /// Creates a [`FrontUndercutBond`] pairing a foreground bond over an undercut background bond.
    #[must_use]
    pub const fn new(front_bond: BondId, back_bond: BondId) -> Self {
        Self {
            front_bond,
            back_bond,
            gap_pt: default_undercut_gap_pt(),
        }
    }

    /// Validates that `front_bond` and `back_bond` are distinct, exist in `scene`, and `gap_pt`
    /// is finite and positive.
    ///
    /// # Errors
    /// Returns [`ChemExtError::InvalidCoordination`] on missing/identical bonds or invalid gap.
    pub fn validate_against_scene(&self, scene: &SceneGraph) -> Result<(), ChemExtError> {
        if self.front_bond == self.back_bond {
            return Err(ChemExtError::InvalidCoordination {
                detail: format!(
                    "front-undercut cannot reference the same bond `{}` as both front and back",
                    self.front_bond
                ),
            });
        }
        if !scene.bonds.iter().any(|b| b.id == self.front_bond) {
            return Err(ChemExtError::InvalidCoordination {
                detail: format!(
                    "front-undercut references unknown front_bond `{}`",
                    self.front_bond
                ),
            });
        }
        if !scene.bonds.iter().any(|b| b.id == self.back_bond) {
            return Err(ChemExtError::InvalidCoordination {
                detail: format!(
                    "front-undercut references unknown back_bond `{}`",
                    self.back_bond
                ),
            });
        }
        if !self.gap_pt.is_finite() || self.gap_pt <= 0.0 {
            return Err(ChemExtError::InvalidCoordination {
                detail: format!(
                    "front-undercut gap_pt `{}` must be finite and > 0",
                    self.gap_pt
                ),
            });
        }
        Ok(())
    }

    /// Computes the interior 2D intersection point where `front_bond` crosses `back_bond` in
    /// `scene`, returning `None` if the two segments are parallel, collinear, or do not cross
    /// strictly between their endpoints.
    #[must_use]
    pub fn crossing_point(&self, scene: &SceneGraph) -> Option<Point2D> {
        let fb = scene.bonds.iter().find(|b| b.id == self.front_bond)?;
        let bb = scene.bonds.iter().find(|b| b.id == self.back_bond)?;
        let p1 = scene.atom(fb.begin)?.position;
        let p2 = scene.atom(fb.end)?.position;
        let p3 = scene.atom(bb.begin)?.position;
        let p4 = scene.atom(bb.end)?.position;
        if !(p1.is_finite() && p2.is_finite() && p3.is_finite() && p4.is_finite()) {
            return None;
        }
        let d1x = p2.x - p1.x;
        let d1y = p2.y - p1.y;
        let d2x = p4.x - p3.x;
        let d2y = p4.y - p3.y;
        let denom = d1x * d2y - d1y * d2x;
        if denom.abs() < 1e-9 {
            return None;
        }
        let t = ((p3.x - p1.x) * d2y - (p3.y - p1.y) * d2x) / denom;
        let u = ((p3.x - p1.x) * d1y - (p3.y - p1.y) * d1x) / denom;
        let eps = 1e-6;
        if t > eps && t < 1.0 - eps && u > eps && u < 1.0 - eps {
            Some(Point2D::new(p1.x + t * d1x, p1.y + t * d1y))
        } else {
            None
        }
    }
}

/// Formats an integer hapticity count using Unicode superscript digits (e.g., `5` -> `"η⁵"`).
#[must_use]
pub fn format_hapticity_label(count: usize) -> String {
    let mut out = String::from("η");
    for ch in count.to_string().chars() {
        let sup = match ch {
            '0' => '⁰',
            '1' => '¹',
            '2' => '²',
            '3' => '³',
            '4' => '⁴',
            '5' => '⁵',
            '6' => '⁶',
            '7' => '⁷',
            '8' => '⁸',
            '9' => '⁹',
            other => other,
        };
        out.push(sup);
    }
    out
}

/// Returns `true` if `symbol` is a d-block transition metal (Groups 3–12, Periods 4–7).
#[must_use]
pub fn is_transition_metal(symbol: &str) -> bool {
    matches!(
        symbol.trim(),
        // Period 4 (3d)
        "Sc" | "Ti" | "V" | "Cr" | "Mn" | "Fe" | "Co" | "Ni" | "Cu" | "Zn"
        // Period 5 (4d)
        | "Y" | "Zr" | "Nb" | "Mo" | "Tc" | "Ru" | "Rh" | "Pd" | "Ag" | "Cd"
        // Period 6 (5d)
        | "Hf" | "Ta" | "W" | "Re" | "Os" | "Ir" | "Pt" | "Au" | "Hg"
        // Period 7 (6d)
        | "Rf" | "Db" | "Sg" | "Bh" | "Hs" | "Mt" | "Ds" | "Rg" | "Cn"
    )
}

/// Returns `true` if `symbol` is a lanthanide or actinide (f-block) metal.
#[must_use]
pub fn is_lanthanide_or_actinide(symbol: &str) -> bool {
    matches!(
        symbol.trim(),
        // Lanthanides
        "La" | "Ce" | "Pr" | "Nd" | "Pm" | "Sm" | "Eu" | "Gd" | "Tb" | "Dy"
        | "Ho" | "Er" | "Tm" | "Yb" | "Lu"
        // Actinides
        | "Ac" | "Th" | "Pa" | "U" | "Np" | "Pu" | "Am" | "Cm" | "Bk" | "Cf"
        | "Es" | "Fm" | "Md" | "No" | "Lr"
    )
}

/// Returns `true` if `symbol` is a transition, lanthanide, actinide, alkali, alkaline-earth,
/// or post-transition metal eligible for coordination bonding.
#[must_use]
pub fn is_coordination_metal(symbol: &str) -> bool {
    is_transition_metal(symbol)
        || is_lanthanide_or_actinide(symbol)
        || matches!(
            symbol.trim(),
            "Li" | "Na" | "K" | "Rb" | "Cs" | "Fr"
            | "Be" | "Mg" | "Ca" | "Sr" | "Ba" | "Ra"
            | "Al" | "Ga" | "In" | "Tl" | "Sn" | "Pb" | "Bi"
        )
}

/// Single atom-level valence issue reported by [`validate_organometallic_valence`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct OrganometallicValenceIssue {
    pub atom_id: AtomId,
    pub element: String,
    pub covalent_valence: u32,
    pub max_allowed_valence: u32,
    pub message: String,
}

/// Result of metal-aware valence validation across a [`SceneGraph`] plus its coordination
/// and haptic primitives.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct OrganometallicValenceReport {
    pub valid: bool,
    pub metal_centers: Vec<AtomId>,
    pub issues: Vec<OrganometallicValenceIssue>,
}

/// Validates chemical valences on `scene` with full awareness of transition metals,
/// [`CoordinationBond`]s (dative & zero-order), and [`HapticGroup`]s.
///
/// - Transition/f-block/coordination metals (`Fe`, `Pd`, `Ru`, `Rh`, etc.) permit expanded
///   coordination numbers without triggering organic octet errors.
/// - Zero-order bonds (H-bonds, π-stacking) and dative `L -> M` bonds do not inflate organic
///   covalent valence on ligand donor atoms (e.g., `PPh3` in `Pd(PPh3)4` or Wilkinson's catalyst,
///   carbene/phosphine donors in Grubbs catalysts, and `η⁵-Cp` rings in ferrocene).
/// - Standard covalent bonds drawn directly between a d/f-block metal and an L/X/π donor atom
///   (`C`, `N`, `P`, `O`, `S`, `Cl`, `Br`, `I`) are excluded from the donor's organic valence sum
///   while still catching genuine organic hypervalency (e.g., pentavalent non-metal carbon).
///
/// # Errors
/// Returns [`ChemExtError::InvalidCoordination`] if any [`CoordinationBond`] or [`HapticGroup`]
/// has broken atom references, self-loops, fewer than 2 ring atoms, or a non-metal haptic center.
pub fn validate_organometallic_valence(
    scene: &SceneGraph,
    coordination_bonds: &[CoordinationBond],
    haptic_groups: &[HapticGroup],
) -> Result<OrganometallicValenceReport, ChemExtError> {
    let atom_map: BTreeMap<AtomId, &SceneAtom> = scene.atoms.iter().map(|a| (a.id, a)).collect();

    let mut coord_pairs: BTreeSet<(AtomId, AtomId)> = BTreeSet::new();
    for cb in coordination_bonds {
        let (a, b) = cb.endpoints();
        if !atom_map.contains_key(&a) {
            return Err(ChemExtError::InvalidCoordination {
                detail: format!("coordination bond references unknown atom `{a}`"),
            });
        }
        if !atom_map.contains_key(&b) {
            return Err(ChemExtError::InvalidCoordination {
                detail: format!("coordination bond references unknown atom `{b}`"),
            });
        }
        if a == b {
            return Err(ChemExtError::InvalidCoordination {
                detail: format!("coordination bond cannot connect atom `{a}` to itself"),
            });
        }
        coord_pairs.insert((a.min(b), a.max(b)));
    }

    for hg in haptic_groups {
        let Some(metal) = atom_map.get(&hg.metal_atom) else {
            return Err(ChemExtError::InvalidCoordination {
                detail: format!("haptic group references unknown metal atom `{}`", hg.metal_atom),
            });
        };
        if !is_coordination_metal(&metal.element) {
            return Err(ChemExtError::InvalidCoordination {
                detail: format!(
                    "haptic group center `{}` (`{}`) is not a recognized metal",
                    hg.metal_atom, metal.element
                ),
            });
        }
        if hg.ring_atoms.len() < 2 {
            return Err(ChemExtError::InvalidCoordination {
                detail: format!(
                    "haptic group on `{}` must coordinate at least 2 atoms (got {})",
                    hg.metal_atom,
                    hg.ring_atoms.len()
                ),
            });
        }
        let mut seen = BTreeSet::new();
        for &ra in &hg.ring_atoms {
            if !atom_map.contains_key(&ra) {
                return Err(ChemExtError::InvalidCoordination {
                    detail: format!("haptic group references unknown ring atom `{ra}`"),
                });
            }
            if ra == hg.metal_atom {
                return Err(ChemExtError::InvalidCoordination {
                    detail: format!(
                        "haptic group metal `{}` cannot also appear in ring_atoms",
                        hg.metal_atom
                    ),
                });
            }
            if !seen.insert(ra) {
                return Err(ChemExtError::InvalidCoordination {
                    detail: format!("haptic group contains duplicate ring atom `{ra}`"),
                });
            }
        }
    }

    let mut metal_centers = Vec::new();
    let mut d_or_f_metals: BTreeSet<AtomId> = BTreeSet::new();
    for atom in &scene.atoms {
        let elem = atom.element.trim();
        if is_coordination_metal(elem) {
            metal_centers.push(atom.id);
        }
        if is_transition_metal(elem) || is_lanthanide_or_actinide(elem) {
            d_or_f_metals.insert(atom.id);
        }
    }

    let superatom_attachments: BTreeSet<AtomId> =
        scene.superatoms.iter().map(|s| s.attachment_atom).collect();

    // Index incident covalent SceneBonds per atom.
    let mut incident_bonds: BTreeMap<AtomId, Vec<&SceneBond>> = BTreeMap::new();
    for bond in &scene.bonds {
        if bond.begin == bond.end
            || !atom_map.contains_key(&bond.begin)
            || !atom_map.contains_key(&bond.end)
        {
            continue;
        }
        incident_bonds.entry(bond.begin).or_default().push(bond);
        incident_bonds.entry(bond.end).or_default().push(bond);
    }

    let mut issues = Vec::new();

    for atom in &scene.atoms {
        if superatom_attachments.contains(&atom.id) {
            continue;
        }
        let elem = atom.element.trim();
        if elem.is_empty()
            || elem == "*"
            || is_coordination_metal(elem)
            || is_generic_or_abbrev_symbol(elem)
        {
            continue;
        }
        if let Some(ref lbl) = atom.label_override {
            let trimmed = lbl.trim();
            if !trimmed.is_empty() && !is_organic_checked_element(trimmed) {
                continue;
            }
        }

        let is_donor_elem = matches!(elem, "C" | "N" | "P" | "O" | "S" | "Cl" | "Br" | "I");
        let bonds = incident_bonds.get(&atom.id).map_or(&[][..], Vec::as_slice);

        // Compute organic covalent bond-order sum (x2 for aromatic 1.5 bonds), excluding direct
        // donor-to-d/f-metal bonds so L-type / X-type / carbene ligands validate cleanly.
        let mut bo_x2: u32 = 0;
        let mut bonded_to_df_metal = false;
        for bond in bonds {
            let other = if bond.begin == atom.id {
                bond.end
            } else {
                bond.begin
            };
            let pair = (bond.begin.min(bond.end), bond.begin.max(bond.end));
            if coord_pairs.contains(&pair) {
                if is_donor_elem && d_or_f_metals.contains(&other) {
                    bonded_to_df_metal = true;
                }
                continue;
            }
            if is_donor_elem && d_or_f_metals.contains(&other) {
                bonded_to_df_metal = true;
                continue;
            }
            bo_x2 += match bond.order {
                BondOrder::Single => 2,
                BondOrder::Double => 4,
                BondOrder::Triple => 6,
                BondOrder::Quadruple => 8,
                BondOrder::Aromatic => 3,
            };
        }
        for rcb in &scene.ring_crossing_bonds {
            if rcb.external_atom == atom.id {
                bo_x2 += match rcb.order {
                    BondOrder::Single => 2,
                    BondOrder::Double => 4,
                    BondOrder::Triple => 6,
                    BondOrder::Quadruple => 8,
                    BondOrder::Aromatic => 3,
                };
            }
        }

        let bond_sum = bo_x2.div_ceil(2);
        let total = bond_sum + u32::from(atom.explicit_h) + u32::from(atom.radical_electrons);

        if let Some(max_allowed) = max_organic_valence(elem, atom.formal_charge, bonded_to_df_metal)
            && total > max_allowed
        {
            issues.push(OrganometallicValenceIssue {
                atom_id: atom.id,
                element: elem.to_owned(),
                covalent_valence: total,
                max_allowed_valence: max_allowed,
                message: format!(
                    "Atom {} ({elem}, charge {:+}) has covalent valence {total}, exceeding maximum {max_allowed}",
                    atom.id, atom.formal_charge
                ),
            });
        }
    }

    Ok(OrganometallicValenceReport {
        valid: issues.is_empty(),
        metal_centers,
        issues,
    })
}

/// Counts the total coordination sites on `metal_atom` across direct covalent bonds, dative bonds,
/// and haptic π-groups (counting each [`HapticGroup`] as 1 η-ligand binding site).
#[must_use]
pub fn metal_coordination_site_count(
    scene: &SceneGraph,
    metal_atom: AtomId,
    coordination_bonds: &[CoordinationBond],
    haptic_groups: &[HapticGroup],
) -> usize {
    let mut dative_pairs: BTreeSet<(AtomId, AtomId)> = BTreeSet::new();
    let mut zero_order_pairs: BTreeSet<(AtomId, AtomId)> = BTreeSet::new();
    for cb in coordination_bonds {
        match *cb {
            CoordinationBond::Dative {
                from_atom,
                to_metal,
            } if to_metal == metal_atom => {
                dative_pairs.insert((from_atom.min(to_metal), from_atom.max(to_metal)));
            }
            CoordinationBond::Dative { .. } => {}
            CoordinationBond::ZeroOrder { a, b, .. } if a == metal_atom || b == metal_atom => {
                zero_order_pairs.insert((a.min(b), a.max(b)));
            }
            CoordinationBond::ZeroOrder { .. } => {}
        }
    }
    let direct = scene
        .bonds
        .iter()
        .filter(|b| {
            if b.begin != metal_atom && b.end != metal_atom {
                return false;
            }
            let pair = (b.begin.min(b.end), b.begin.max(b.end));
            !dative_pairs.contains(&pair) && !zero_order_pairs.contains(&pair)
        })
        .count();
    let haptic = haptic_groups
        .iter()
        .filter(|hg| hg.metal_atom == metal_atom)
        .count();
    direct + dative_pairs.len() + haptic
}

fn is_organic_checked_element(sym: &str) -> bool {
    matches!(
        sym,
        "C" | "H" | "D" | "T" | "N" | "O" | "F" | "Cl" | "Br" | "I" | "B" | "Si" | "P" | "S"
    )
}

fn is_generic_or_abbrev_symbol(sym: &str) -> bool {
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
            | "Ph"
            | "Me"
            | "Et"
            | "Pr"
            | "iPr"
            | "Bu"
            | "tBu"
            | "Cy"
            | "Mes"
            | "IMes"
            | "Cp"
            | "Cp*"
            | "Ac"
            | "Boc"
            | "Bn"
            | "Bz"
            | "Ts"
            | "Tf"
            | "TMS"
            | "TBS"
    ) {
        return true;
    }
    sym.strip_prefix('R')
        .is_some_and(|rest| !rest.is_empty() && rest.bytes().all(|b| b.is_ascii_digit()))
}

fn max_organic_valence(elem: &str, charge: i8, bonded_to_df_metal: bool) -> Option<u32> {
    let max = match elem {
        "C" => 4_i32.saturating_sub(i32::from(charge).abs()).max(0) as u32,
        "H" | "D" | "T" => u32::from(charge == 0),
        "N" => match charge {
            0 => 3,
            1 => 4,
            -1 => 2,
            -2 => 1,
            _ => return None,
        },
        "O" => match charge {
            0 => 2,
            1 => 3,
            -1 => 1,
            _ => return None,
        },
        "F" => match charge {
            0 => 1,
            1 => 2,
            _ => return None,
        },
        "Cl" | "Br" | "I" => match charge {
            0 => 7,
            1 => 2,
            -1 => 0,
            _ => return None,
        },
        "B" => match charge {
            0 => 3,
            -1 => 4,
            1 => 2,
            _ => return None,
        },
        "Si" => match charge {
            0 => 4,
            -1 => 5,
            -2 => 6,
            1 => 3,
            _ => return None,
        },
        "P" => match charge {
            0 => 5,
            1 => 4,
            -1 => 6,
            _ => return None,
        },
        "S" => match charge {
            0 => 6,
            1 | -1 => 5,
            _ => return None,
        },
        _ => return None,
    };

    // For halogen X-type ligands (`Cl-`, etc.) drawn with formal_charge -1 on a metal, allow 0
    // organic bonds (already satisfied by excluding the metal bond).
    if bonded_to_df_metal && elem == "N" && charge == 0 {
        return Some(3);
    }
    Some(max)
}

// ============================================================================
// 5. 2D NMR Connectivity Overlay Primitives
// ============================================================================

/// 2D NMR correlation experiment type represented by a [`ConnectivityOverlayArc`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CorrelationKind {
    /// Homonuclear ¹H–¹H J-coupling correlation (`COSY`).
    Cosy,
    /// One-bond heteronuclear single-quantum correlation (`HSQC`).
    Hsqc,
    /// Multiple-bond heteronuclear correlation (`HMBC`).
    Hmbc,
    /// Through-space nuclear Overhauser effect (`NOESY`).
    Noesy,
    /// Rotating-frame nuclear Overhauser effect (`ROESY`).
    Roesy,
}

impl CorrelationKind {
    /// Canonical uppercase spectroscopy acronym.
    #[must_use]
    pub const fn as_label(self) -> &'static str {
        match self {
            Self::Cosy => "COSY",
            Self::Hsqc => "HSQC",
            Self::Hmbc => "HMBC",
            Self::Noesy => "NOESY",
            Self::Roesy => "ROESY",
        }
    }

    /// Returns `true` for dipolar through-space correlations (`NOESY`, `ROESY`).
    #[must_use]
    pub const fn is_through_space(self) -> bool {
        matches!(self, Self::Noesy | Self::Roesy)
    }

    /// Returns `true` for directional correlations conventionally rendered with a single-headed
    /// curved arrow (`HMBC`: proton -> carbon/heteroatom).
    #[must_use]
    pub const fn is_directional(self) -> bool {
        matches!(self, Self::Hmbc)
    }

    /// Colorblind-safe default stroke color hex for 2D NMR structure overlay figures.
    #[must_use]
    pub const fn default_color_hex(self) -> &'static str {
        match self {
            Self::Cosy => "#0072B2",  // bold blue
            Self::Hsqc => "#009E73",  // bluish green
            Self::Hmbc => "#D55E00",  // vermillion
            Self::Noesy => "#CC79A7", // reddish purple
            Self::Roesy => "#E69F00", // amber orange
        }
    }
}

/// Curved correlation arc overlaid on a 2D chemical structure to illustrate 2D NMR assignments
/// (`COSY`, `HSQC`, `HMBC`, `NOESY`, `ROESY`).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ConnectivityOverlayArc {
    pub from_atom: AtomId,
    pub to_atom: AtomId,
    pub kind: CorrelationKind,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub label: Option<String>,
}

impl ConnectivityOverlayArc {
    #[must_use]
    pub fn new(
        from_atom: AtomId,
        to_atom: AtomId,
        kind: CorrelationKind,
        label: Option<String>,
    ) -> Self {
        Self {
            from_atom,
            to_atom,
            kind,
            label,
        }
    }

    /// Validates that both endpoints exist in `scene` and that non-HSQC arcs connect distinct atoms.
    ///
    /// # Errors
    /// Returns [`ChemExtError::InvalidOverlayArc`] if either endpoint is missing or if a non-HSQC
    /// arc connects an atom to itself.
    pub fn validate_against_scene(&self, scene: &SceneGraph) -> Result<(), ChemExtError> {
        if scene.atom(self.from_atom).is_none() {
            return Err(ChemExtError::InvalidOverlayArc {
                detail: format!("overlay arc references unknown from_atom `{}`", self.from_atom),
            });
        }
        if scene.atom(self.to_atom).is_none() {
            return Err(ChemExtError::InvalidOverlayArc {
                detail: format!("overlay arc references unknown to_atom `{}`", self.to_atom),
            });
        }
        if self.kind != CorrelationKind::Hsqc && self.from_atom == self.to_atom {
            return Err(ChemExtError::InvalidOverlayArc {
                detail: format!(
                    "{} correlation arc cannot connect atom `{}` to itself",
                    self.kind.as_label(),
                    self.from_atom
                ),
            });
        }
        Ok(())
    }
}

/// Optional bundle collecting all extended chemistry annotations associated with a [`SceneGraph`].
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct ChemExtOverlay {
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub polymer_brackets: Vec<PolymerBracket>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub r_group_table: Option<RGroupTable>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub enhanced_stereo: Vec<EnhancedStereoGroup>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub coordination_bonds: Vec<CoordinationBond>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub haptic_groups: Vec<HapticGroup>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub wavy_bonds: Vec<WavyBond>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub front_undercut_bonds: Vec<FrontUndercutBond>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub nmr_overlays: Vec<ConnectivityOverlayArc>,
}

// ============================================================================
// 6. Rich-Text Scientific Markup Spans
// ============================================================================

/// Maximum nesting depth tracked by [`parse_rich_markup`] (strictly bounded, iterative `O(N)`).
pub const MAX_RICH_MARKUP_DEPTH: usize = 32;

/// Maximum input byte length accepted by [`parse_rich_markup`] before graceful plain-text fallback.
pub const MAX_RICH_MARKUP_BYTES: usize = 1024 * 1024;

const fn is_false(v: &bool) -> bool {
    !*v
}

const fn is_normal_markup_script(s: &MarkupScript) -> bool {
    matches!(s, MarkupScript::Normal)
}

/// Vertical script positioning for a [`RichMarkupSpan`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MarkupScript {
    #[default]
    Normal,
    Sub,
    Sup,
}

/// Classification of rich-text scientific formatting attributes (`Bold`, `Italic`, `Sub`, `Sup`,
/// `Color`, `Greek`, `Symbol`).
#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum RichSpanKind {
    Plain,
    Bold,
    Italic,
    Sub,
    Sup,
    Color(String),
    Greek,
    Symbol,
}

/// One uniformly styled span within a [`RichMarkup`] document.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RichMarkupSpan {
    pub text: String,
    #[serde(default, skip_serializing_if = "is_false")]
    pub bold: bool,
    #[serde(default, skip_serializing_if = "is_false")]
    pub italic: bool,
    #[serde(default, skip_serializing_if = "is_normal_markup_script")]
    pub script: MarkupScript,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub color: Option<String>,
    #[serde(default, skip_serializing_if = "is_false")]
    pub greek_symbol: bool,
}

impl RichMarkupSpan {
    /// Creates an unstyled plain-text span.
    #[must_use]
    pub fn plain(text: impl Into<String>) -> Self {
        Self {
            text: text.into(),
            bold: false,
            italic: false,
            script: MarkupScript::Normal,
            color: None,
            greek_symbol: false,
        }
    }

    /// Creates a span styled with a single [`RichSpanKind`] attribute.
    ///
    /// Invalid color strings passed via [`RichSpanKind::Color`] are safely ignored (leaving
    /// `color: None`) to prevent CSS/XML injection.
    #[must_use]
    pub fn from_kind(kind: RichSpanKind, text: impl Into<String>) -> Self {
        let mut span = Self::plain(text);
        match kind {
            RichSpanKind::Plain => {}
            RichSpanKind::Bold => span.bold = true,
            RichSpanKind::Italic => span.italic = true,
            RichSpanKind::Sub => span.script = MarkupScript::Sub,
            RichSpanKind::Sup => span.script = MarkupScript::Sup,
            RichSpanKind::Color(hex) => span.color = normalize_hex_color(&hex),
            RichSpanKind::Greek | RichSpanKind::Symbol => span.greek_symbol = true,
        }
        span
    }

    /// Creates a Greek/Symbol span, resolving known symbol names (e.g., `"alpha"` -> `"α"`,
    /// `"Delta"` -> `"Δ"`, `"eta"` -> `"η"`) or preserving an already-Unicode glyph.
    #[must_use]
    pub fn greek(name_or_glyph: &str) -> Self {
        let text = lookup_greek_or_symbol(name_or_glyph.trim())
            .unwrap_or(name_or_glyph)
            .to_owned();
        Self {
            text,
            bold: false,
            italic: false,
            script: MarkupScript::Normal,
            color: None,
            greek_symbol: true,
        }
    }

    /// Lists all active formatting kinds on this span (or `[RichSpanKind::Plain]` if unstyled).
    #[must_use]
    pub fn active_kinds(&self) -> Vec<RichSpanKind> {
        let mut kinds = Vec::new();
        if let Some(ref c) = self.color {
            kinds.push(RichSpanKind::Color(c.clone()));
        }
        if self.bold {
            kinds.push(RichSpanKind::Bold);
        }
        if self.italic {
            kinds.push(RichSpanKind::Italic);
        }
        match self.script {
            MarkupScript::Normal => {}
            MarkupScript::Sub => kinds.push(RichSpanKind::Sub),
            MarkupScript::Sup => kinds.push(RichSpanKind::Sup),
        }
        if self.greek_symbol {
            if self.text.chars().any(is_greek_char) {
                kinds.push(RichSpanKind::Greek);
            } else {
                kinds.push(RichSpanKind::Symbol);
            }
        }
        if kinds.is_empty() {
            kinds.push(RichSpanKind::Plain);
        }
        kinds
    }

    /// Returns `true` if this span has the requested [`RichSpanKind`] active.
    #[must_use]
    pub fn has_style(&self, kind: &RichSpanKind) -> bool {
        match kind {
            RichSpanKind::Plain => {
                !self.bold
                    && !self.italic
                    && self.script == MarkupScript::Normal
                    && self.color.is_none()
                    && !self.greek_symbol
            }
            RichSpanKind::Bold => self.bold,
            RichSpanKind::Italic => self.italic,
            RichSpanKind::Sub => self.script == MarkupScript::Sub,
            RichSpanKind::Sup => self.script == MarkupScript::Sup,
            RichSpanKind::Color(c) => self.color.as_deref() == normalize_hex_color(c).as_deref(),
            RichSpanKind::Greek | RichSpanKind::Symbol => self.greek_symbol,
        }
    }

    fn style_eq(&self, other: &RichSpanStyle) -> bool {
        self.bold == other.bold
            && self.italic == other.italic
            && self.script == other.script
            && self.color == other.color
            && self.greek_symbol == other.greek_symbol
    }
}

/// Parsed rich-text scientific markup document consisting of coalesced [`RichMarkupSpan`]s.
///
/// Supported deterministic markup syntax:
/// - `<b>...</b>` (bold)
/// - `<i>...</i>` (italic)
/// - `<sub>...</sub>` (subscript)
/// - `<sup>...</sup>` (superscript)
/// - `<color=#RRGGBB>...</color>` (also `#RGB` / `#RRGGBBAA`, or quoted `<color="#RRGGBB">`)
/// - `<sym>...</sym>` / `<greek>...</greek>` (Greek letters & scientific symbols, e.g.
///   `<sym>alpha</sym>` -> `α`, `<greek>Delta</greek>` -> `Δ`)
/// - Named Greek & chemistry shorthands (`\alpha`, `\Delta`, `\eta`, `\mu`, `\deg`, `\pm`,
///   `\rightleftharpoons`, ...) and XML/Greek entities (`&alpha;`, `&lt;`, `&gt;`, `&amp;`,
///   `&quot;`, `&apos;`).
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct RichMarkup {
    #[serde(default)]
    pub spans: Vec<RichMarkupSpan>,
}

impl RichMarkup {
    /// Deterministically parses `input` into coalesced [`RichMarkupSpan`]s in strictly linear
    /// `O(N)` time without recursion or panics.
    #[must_use]
    pub fn parse(input: &str) -> Self {
        parse_rich_markup(input)
    }

    /// Builds a normalized [`RichMarkup`] by dropping empty spans, sanitizing colors, and
    /// coalescing adjacent spans with identical styles.
    #[must_use]
    pub fn from_spans(spans: Vec<RichMarkupSpan>) -> Self {
        let mut normalized: Vec<RichMarkupSpan> = Vec::with_capacity(spans.len());
        for span in spans {
            if span.text.is_empty() {
                continue;
            }
            let style = RichSpanStyle {
                bold: span.bold,
                italic: span.italic,
                script: span.script,
                color: span.color.as_deref().and_then(normalize_hex_color),
                greek_symbol: span.greek_symbol,
            };
            push_rich_str(&mut normalized, &span.text, &style);
        }
        Self { spans: normalized }
    }

    /// Serializes this document back into canonical deterministic markup such that
    /// `RichMarkup::parse(&doc.serialize()) == RichMarkup::from_spans(doc.spans.clone())`.
    #[must_use]
    pub fn serialize(&self) -> String {
        serialize_rich_markup(self)
    }

    /// Extracts plain unformatted text across all spans.
    #[must_use]
    pub fn plain_text(&self) -> String {
        let mut out = String::new();
        for span in &self.spans {
            out.push_str(&span.text);
        }
        out
    }

    /// Returns `true` when the document has no non-empty text spans.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.spans.iter().all(|s| s.text.is_empty())
    }

    /// Renders this document as an XSS/XML-safe HTML/XML fragment with strict escaping and
    /// hex-color allowlisting.
    #[must_use]
    pub fn to_escaped_html(&self) -> String {
        let mut out = String::new();
        for span in &self.spans {
            if span.text.is_empty() {
                continue;
            }
            let safe_color = span.color.as_deref().and_then(normalize_hex_color);
            if let Some(ref hex) = safe_color {
                let _ = write!(out, "<span style=\"color:{hex}\">");
            }
            if span.bold {
                out.push_str("<b>");
            }
            if span.italic {
                out.push_str("<i>");
            }
            match span.script {
                MarkupScript::Normal => {}
                MarkupScript::Sub => out.push_str("<sub>"),
                MarkupScript::Sup => out.push_str("<sup>"),
            }
            if span.greek_symbol {
                out.push_str("<span class=\"chem-symbol\">");
            }
            out.push_str(&escape_xml_strict(&span.text));
            if span.greek_symbol {
                out.push_str("</span>");
            }
            match span.script {
                MarkupScript::Normal => {}
                MarkupScript::Sub => out.push_str("</sub>"),
                MarkupScript::Sup => out.push_str("</sup>"),
            }
            if span.italic {
                out.push_str("</i>");
            }
            if span.bold {
                out.push_str("</b>");
            }
            if safe_color.is_some() {
                out.push_str("</span>");
            }
        }
        out
    }

    /// Renders this document as XML/XSS-safe SVG `<tspan>` elements suitable for embedding inside
    /// a publication SVG `<text>` element.
    #[must_use]
    pub fn to_svg_tspans(&self) -> String {
        let mut out = String::new();
        for span in &self.spans {
            if span.text.is_empty() {
                continue;
            }
            out.push_str("<tspan");
            if span.bold {
                out.push_str(" font-weight=\"700\"");
            }
            if span.italic {
                out.push_str(" font-style=\"italic\"");
            }
            if span.greek_symbol {
                out.push_str(" font-family=\"'STIX Two Math', 'Arimo', sans-serif\"");
            }
            if let Some(ref hex) = span.color.as_deref().and_then(normalize_hex_color) {
                let _ = write!(out, " fill=\"{hex}\"");
            }
            match span.script {
                MarkupScript::Normal => {}
                MarkupScript::Sub => out.push_str(" baseline-shift=\"sub\" font-size=\"72%\""),
                MarkupScript::Sup => out.push_str(" baseline-shift=\"super\" font-size=\"72%\""),
            }
            out.push('>');
            out.push_str(&escape_xml_strict(&span.text));
            out.push_str("</tspan>");
        }
        out
    }
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
struct RichSpanStyle {
    bold: bool,
    italic: bool,
    script: MarkupScript,
    color: Option<String>,
    greek_symbol: bool,
}

#[derive(Debug, Clone, PartialEq, Eq)]
enum StyleFrame {
    Bold,
    Italic,
    Sub,
    Sup,
    Color(String),
    GreekSymbol,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum CloseFrameKind {
    Bold,
    Italic,
    Sub,
    Sup,
    Color,
    GreekSymbol,
}

impl StyleFrame {
    const fn matches_close(&self, close: CloseFrameKind) -> bool {
        matches!(
            (self, close),
            (Self::Bold, CloseFrameKind::Bold)
                | (Self::Italic, CloseFrameKind::Italic)
                | (Self::Sub, CloseFrameKind::Sub)
                | (Self::Sup, CloseFrameKind::Sup)
                | (Self::Color(_), CloseFrameKind::Color)
                | (Self::GreekSymbol, CloseFrameKind::GreekSymbol)
        )
    }
}

fn compute_active_style(stack: &[StyleFrame]) -> RichSpanStyle {
    let mut style = RichSpanStyle::default();
    for frame in stack {
        match frame {
            StyleFrame::Bold => style.bold = true,
            StyleFrame::Italic => style.italic = true,
            StyleFrame::Sub => style.script = MarkupScript::Sub,
            StyleFrame::Sup => style.script = MarkupScript::Sup,
            StyleFrame::Color(hex) => style.color = Some(hex.clone()),
            StyleFrame::GreekSymbol => style.greek_symbol = true,
        }
    }
    style
}

fn push_rich_char(spans: &mut Vec<RichMarkupSpan>, ch: char, style: &RichSpanStyle) {
    if let Some(last) = spans.last_mut()
        && last.style_eq(style)
    {
        last.text.push(ch);
        return;
    }
    let mut text = String::new();
    text.push(ch);
    spans.push(RichMarkupSpan {
        text,
        bold: style.bold,
        italic: style.italic,
        script: style.script,
        color: style.color.clone(),
        greek_symbol: style.greek_symbol,
    });
}

fn push_rich_str(spans: &mut Vec<RichMarkupSpan>, text: &str, style: &RichSpanStyle) {
    if text.is_empty() {
        return;
    }
    if let Some(last) = spans.last_mut()
        && last.style_eq(style)
    {
        last.text.push_str(text);
        return;
    }
    spans.push(RichMarkupSpan {
        text: text.to_owned(),
        bold: style.bold,
        italic: style.italic,
        script: style.script,
        color: style.color.clone(),
        greek_symbol: style.greek_symbol,
    });
}

/// Strictly validates and normalizes a CSS hex color (`#RGB`, `#RRGGBB`, or `#RRGGBBAA`) to
/// lowercase. Returns `None` for any non-hex or potentially hostile input.
#[must_use]
fn normalize_hex_color(raw: &str) -> Option<String> {
    let trimmed = raw.trim();
    let hex = trimmed.strip_prefix('#')?;
    if matches!(hex.len(), 3 | 6 | 8) && hex.bytes().all(|b| b.is_ascii_hexdigit()) {
        Some(trimmed.to_ascii_lowercase())
    } else {
        None
    }
}

fn is_greek_char(ch: char) -> bool {
    matches!(ch, '\u{0370}'..='\u{03FF}' | '\u{1F00}'..='\u{1FFF}')
}

/// Looks up a Greek letter or scientific/chemistry symbol by canonical ASCII name (case-sensitive
/// for uppercase vs. lowercase Greek, e.g. `"Delta"` -> `"Δ"`, `"delta"` -> `"δ"`, `"eta"` -> `"η"`).
#[must_use]
pub fn lookup_greek_or_symbol(name: &str) -> Option<&'static str> {
    match name {
        // Lowercase Greek
        "alpha" => Some("α"),
        "beta" => Some("β"),
        "gamma" => Some("γ"),
        "delta" => Some("δ"),
        "epsilon" => Some("ε"),
        "varepsilon" => Some("ε"),
        "zeta" => Some("ζ"),
        "eta" => Some("η"),
        "theta" => Some("θ"),
        "iota" => Some("ι"),
        "kappa" => Some("κ"),
        "lambda" => Some("λ"),
        "mu" => Some("μ"),
        "nu" => Some("ν"),
        "xi" => Some("ξ"),
        "omicron" => Some("ο"),
        "pi" => Some("π"),
        "rho" => Some("ρ"),
        "sigma" => Some("σ"),
        "tau" => Some("τ"),
        "upsilon" => Some("υ"),
        "phi" | "varphi" => Some("φ"),
        "chi" => Some("χ"),
        "psi" => Some("ψ"),
        "omega" => Some("ω"),
        // Uppercase Greek
        "Alpha" => Some("Α"),
        "Beta" => Some("Β"),
        "Gamma" => Some("Γ"),
        "Delta" => Some("Δ"),
        "Epsilon" => Some("Ε"),
        "Zeta" => Some("Ζ"),
        "Eta" => Some("Η"),
        "Theta" => Some("Θ"),
        "Iota" => Some("Ι"),
        "Kappa" => Some("Κ"),
        "Lambda" => Some("Λ"),
        "Mu" => Some("Μ"),
        "Nu" => Some("Ν"),
        "Xi" => Some("Ξ"),
        "Omicron" => Some("Ο"),
        "Pi" => Some("Π"),
        "Rho" => Some("Ρ"),
        "Sigma" => Some("Σ"),
        "Tau" => Some("Τ"),
        "Upsilon" => Some("Υ"),
        "Phi" => Some("Φ"),
        "Chi" => Some("Χ"),
        "Psi" => Some("Ψ"),
        "Omega" => Some("Ω"),
        // Chemistry & mathematical symbols
        "pm" | "plusmn" => Some("±"),
        "mp" => Some("∓"),
        "deg" => Some("°"),
        "angstrom" | "Aring" => Some("Å"),
        "cdot" | "middot" => Some("·"),
        "times" => Some("×"),
        "div" => Some("÷"),
        "le" | "leq" => Some("≤"),
        "ge" | "geq" => Some("≥"),
        "neq" | "ne" => Some("≠"),
        "equiv" => Some("≡"),
        "approx" => Some("≈"),
        "infty" | "infin" => Some("∞"),
        "rightarrow" | "to" | "rarr" => Some("→"),
        "leftarrow" | "larr" => Some("←"),
        "leftrightarrow" | "harr" => Some("↔"),
        "rightleftharpoons" => Some("⇌"),
        "ddagger" => Some("‡"),
        "dagger" => Some("†"),
        "micro" => Some("µ"),
        "bullet" => Some("•"),
        "prime" => Some("′"),
        _ => None,
    }
}

/// Strictly escapes text for XML/HTML/SVG element bodies and attribute values, stripping
/// forbidden XML 1.0 control characters.
#[must_use]
pub fn escape_xml_strict(input: &str) -> String {
    let mut out = String::with_capacity(input.len());
    for ch in input.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            c if matches!(
                c as u32,
                0x00..=0x08 | 0x0B | 0x0C | 0x0E..=0x1F | 0xFFFE | 0xFFFF
            ) => {}
            other => out.push(other),
        }
    }
    out
}

fn escape_markup_body(input: &str) -> String {
    let mut out = String::with_capacity(input.len());
    for ch in input.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '\\' => out.push_str("\\\\"),
            other => out.push(other),
        }
    }
    out
}

#[derive(Debug, Clone, PartialEq, Eq)]
enum ParsedTag {
    Open(StyleFrame),
    Close(CloseFrameKind),
}

/// Attempts to parse an allowlisted rich-text tag starting at `input[start]` (`'<'`).
/// Returns `(ParsedTag, tag_end_exclusive, optional_sym_tag_name)` only for valid allowlisted tags.
/// Unknown or malformed tags (including `<script>`, `<img ...>`, invalid `<color=...>`) return
/// `None` so they are emitted safely as literal text.
fn try_parse_markup_tag(input: &str, start: usize) -> Option<(ParsedTag, usize, Option<&'static str>)> {
    let rest = input.get(start..)?;
    if !rest.starts_with('<') {
        return None;
    }
    // Bound tag scan to 48 bytes (`<color value="#RRGGBBAA">` is 25 bytes) so malformed `<` never
    // causes quadratic scanning across long strings.
    let scan_limit = rest.len().min(48);
    let close_rel = rest.as_bytes()[..scan_limit]
        .iter()
        .position(|&b| b == b'>')?;
    let inner = rest[1..close_rel].trim();
    if inner.is_empty() || inner.contains('<') {
        return None;
    }
    let end_pos = start + close_rel + 1;

    if let Some(closing) = inner.strip_prefix('/') {
        let name = closing.trim().to_ascii_lowercase();
        let kind = match name.as_str() {
            "b" | "strong" => CloseFrameKind::Bold,
            "i" | "em" => CloseFrameKind::Italic,
            "sub" => CloseFrameKind::Sub,
            "sup" => CloseFrameKind::Sup,
            "color" => CloseFrameKind::Color,
            "sym" | "greek" => CloseFrameKind::GreekSymbol,
            _ => return None,
        };
        return Some((ParsedTag::Close(kind), end_pos, None));
    }

    let lower = inner.to_ascii_lowercase();
    match lower.as_str() {
        "b" | "strong" => Some((ParsedTag::Open(StyleFrame::Bold), end_pos, None)),
        "i" | "em" => Some((ParsedTag::Open(StyleFrame::Italic), end_pos, None)),
        "sub" => Some((ParsedTag::Open(StyleFrame::Sub), end_pos, None)),
        "sup" => Some((ParsedTag::Open(StyleFrame::Sup), end_pos, None)),
        "sym" => Some((ParsedTag::Open(StyleFrame::GreekSymbol), end_pos, Some("sym"))),
        "greek" => Some((
            ParsedTag::Open(StyleFrame::GreekSymbol),
            end_pos,
            Some("greek"),
        )),
        _ => {
            // Color tag: `<color=#RRGGBB>`, `<color="#RRGGBB">`, or `<color value="#RRGGBB">`
            let after_color = lower.strip_prefix("color")?;
            let val_part = after_color.trim_start();
            let raw_val = if let Some(eq) = val_part.strip_prefix('=') {
                eq.trim()
            } else {
                let after_attr = val_part.strip_prefix("value")?;
                after_attr.trim_start().strip_prefix('=')?.trim()
            };
            let unquoted = raw_val
                .strip_prefix('"')
                .and_then(|s| s.strip_suffix('"'))
                .or_else(|| raw_val.strip_prefix('\'').and_then(|s| s.strip_suffix('\'')))
                .unwrap_or(raw_val);
            let normalized = normalize_hex_color(unquoted)?;
            Some((ParsedTag::Open(StyleFrame::Color(normalized)), end_pos, None))
        }
    }
}

/// Attempts `O(1)` resolution of a short named symbol directly enclosed in `<sym>name</sym>` or
/// `<greek>name</greek>` (e.g., `<sym>alpha</sym>` -> `"α"`).
fn try_parse_inline_sym_name(
    input: &str,
    after_open: usize,
    tag_name: &str,
) -> Option<(&'static str, usize)> {
    let rest = input.get(after_open..)?;
    // Longest supported name is 17 bytes + `</greek>` (8 bytes) = 25 bytes.
    let limit = rest.len().min(32);
    let close_lt = rest.as_bytes()[..limit].iter().position(|&b| b == b'<')?;
    let body = &rest[..close_lt];
    if body.is_empty() || body.contains(['>', '&', '\\']) {
        return None;
    }
    let after_lt = &rest[close_lt + 1..];
    let after_slash = after_lt.strip_prefix('/')?;
    let gt_rel = after_slash
        .as_bytes()
        .iter()
        .take(12)
        .position(|&b| b == b'>')?;
    let close_name = after_slash[..gt_rel].trim();
    if !close_name.eq_ignore_ascii_case(tag_name) {
        return None;
    }
    let glyph = lookup_greek_or_symbol(body.trim())?;
    let consumed_end = after_open + close_lt + 1 + 1 + gt_rel + 1;
    Some((glyph, consumed_end))
}

/// Deterministically parses rich scientific text markup into a [`RichMarkup`] document.
///
/// Guarantees:
/// - Strictly linear `O(N)` single-pass iterative execution (no recursion).
/// - Zero panics on arbitrary UTF-8, unclosed/mis-nested tags, deeply nested input, or XSS payloads.
/// - Unknown tags (e.g., `<script>`, `<img onerror=...>`) and invalid colors are preserved as
///   literal plain text and safely XML-escaped during serialization.
#[must_use]
pub fn parse_rich_markup(input: &str) -> RichMarkup {
    if input.is_empty() {
        return RichMarkup::default();
    }
    if input.len() > MAX_RICH_MARKUP_BYTES {
        return RichMarkup {
            spans: vec![RichMarkupSpan::plain(input)],
        };
    }

    let bytes = input.as_bytes();
    let mut stack: Vec<StyleFrame> = Vec::new();
    let mut style = RichSpanStyle::default();
    let mut spans: Vec<RichMarkupSpan> = Vec::new();
    let mut i = 0usize;

    while i < bytes.len() {
        match bytes[i] {
            b'<' => {
                if let Some((tag, end_pos, sym_tag)) = try_parse_markup_tag(input, i) {
                    match tag {
                        ParsedTag::Open(frame) => {
                            if let Some(tag_name) = sym_tag
                                && let Some((glyph, consumed_end)) =
                                    try_parse_inline_sym_name(input, end_pos, tag_name)
                            {
                                let mut sym_style = style.clone();
                                sym_style.greek_symbol = true;
                                push_rich_str(&mut spans, glyph, &sym_style);
                                i = consumed_end;
                                continue;
                            }
                            if stack.len() < MAX_RICH_MARKUP_DEPTH {
                                stack.push(frame);
                                style = compute_active_style(&stack);
                                i = end_pos;
                                continue;
                            }
                        }
                        ParsedTag::Close(close_kind) => {
                            if let Some(pos) =
                                stack.iter().rposition(|f| f.matches_close(close_kind))
                            {
                                stack.remove(pos);
                                style = compute_active_style(&stack);
                                i = end_pos;
                                continue;
                            }
                        }
                    }
                }
                push_rich_char(&mut spans, '<', &style);
                i += 1;
            }
            b'\\' => {
                if i + 1 < bytes.len() && bytes[i + 1] == b'\\' {
                    push_rich_char(&mut spans, '\\', &style);
                    i += 2;
                    continue;
                }
                let after = &input[i + 1..];
                let name_len = after
                    .bytes()
                    .take(24)
                    .take_while(|b| b.is_ascii_alphabetic())
                    .count();
                if name_len > 0
                    && let Some(glyph) = lookup_greek_or_symbol(&after[..name_len])
                {
                    let mut sym_style = style.clone();
                    sym_style.greek_symbol = true;
                    push_rich_str(&mut spans, glyph, &sym_style);
                    i += 1 + name_len;
                    continue;
                }
                push_rich_char(&mut spans, '\\', &style);
                i += 1;
            }
            b'&' => {
                let after = &input[i + 1..];
                let scan = after.len().min(24);
                if let Some(semi_rel) = after.as_bytes()[..scan].iter().position(|&b| b == b';') {
                    let entity = &after[..semi_rel];
                    if !entity.is_empty() && entity.bytes().all(|b| b.is_ascii_alphanumeric()) {
                        match entity {
                            "amp" => {
                                push_rich_char(&mut spans, '&', &style);
                                i += semi_rel + 2;
                                continue;
                            }
                            "lt" => {
                                push_rich_char(&mut spans, '<', &style);
                                i += semi_rel + 2;
                                continue;
                            }
                            "gt" => {
                                push_rich_char(&mut spans, '>', &style);
                                i += semi_rel + 2;
                                continue;
                            }
                            "quot" => {
                                push_rich_char(&mut spans, '"', &style);
                                i += semi_rel + 2;
                                continue;
                            }
                            "apos" => {
                                push_rich_char(&mut spans, '\'', &style);
                                i += semi_rel + 2;
                                continue;
                            }
                            other => {
                                if let Some(glyph) = lookup_greek_or_symbol(other) {
                                    let mut sym_style = style.clone();
                                    sym_style.greek_symbol = true;
                                    push_rich_str(&mut spans, glyph, &sym_style);
                                    i += semi_rel + 2;
                                    continue;
                                }
                            }
                        }
                    }
                }
                push_rich_char(&mut spans, '&', &style);
                i += 1;
            }
            _ => {
                let ch = input[i..].chars().next().unwrap_or_default();
                push_rich_char(&mut spans, ch, &style);
                i += ch.len_utf8();
            }
        }
    }

    RichMarkup { spans }
}

/// Serializes a [`RichMarkup`] document into canonical, deterministic tag-based markup with
/// fixed nesting order (`color > b > i > sub/sup > sym`) and escaped literal text.
#[must_use]
pub fn serialize_rich_markup(doc: &RichMarkup) -> String {
    let mut out = String::new();
    let mut open: Vec<StyleFrame> = Vec::new();

    for span in &doc.spans {
        if span.text.is_empty() {
            continue;
        }
        let mut target: Vec<StyleFrame> = Vec::with_capacity(5);
        if let Some(hex) = span.color.as_deref().and_then(normalize_hex_color) {
            target.push(StyleFrame::Color(hex));
        }
        if span.bold {
            target.push(StyleFrame::Bold);
        }
        if span.italic {
            target.push(StyleFrame::Italic);
        }
        match span.script {
            MarkupScript::Normal => {}
            MarkupScript::Sub => target.push(StyleFrame::Sub),
            MarkupScript::Sup => target.push(StyleFrame::Sup),
        }
        if span.greek_symbol {
            target.push(StyleFrame::GreekSymbol);
        }

        let common = open
            .iter()
            .zip(target.iter())
            .take_while(|(a, b)| a == b)
            .count();

        while open.len() > common {
            if let Some(frame) = open.pop() {
                write_close_frame(&mut out, &frame);
            }
        }
        for frame in &target[common..] {
            write_open_frame(&mut out, frame);
            open.push(frame.clone());
        }

        out.push_str(&escape_markup_body(&span.text));
    }

    while let Some(frame) = open.pop() {
        write_close_frame(&mut out, &frame);
    }

    out
}

fn write_open_frame(out: &mut String, frame: &StyleFrame) {
    match frame {
        StyleFrame::Color(hex) => {
            let _ = write!(out, "<color={hex}>");
        }
        StyleFrame::Bold => out.push_str("<b>"),
        StyleFrame::Italic => out.push_str("<i>"),
        StyleFrame::Sub => out.push_str("<sub>"),
        StyleFrame::Sup => out.push_str("<sup>"),
        StyleFrame::GreekSymbol => out.push_str("<sym>"),
    }
}

fn write_close_frame(out: &mut String, frame: &StyleFrame) {
    match frame {
        StyleFrame::Color(_) => out.push_str("</color>"),
        StyleFrame::Bold => out.push_str("</b>"),
        StyleFrame::Italic => out.push_str("</i>"),
        StyleFrame::Sub => out.push_str("</sub>"),
        StyleFrame::Sup => out.push_str("</sup>"),
        StyleFrame::GreekSymbol => out.push_str("</sym>"),
    }
}

/// Parses `input` as rich scientific text markup and returns its plain unformatted text.
#[must_use]
pub fn extract_plain_text(input: &str) -> String {
    parse_rich_markup(input).plain_text()
}

// ============================================================================
// Shared V3000 Formatting & Parsing Helpers
// ============================================================================

fn join_v3000_statements(text: &str) -> Vec<(usize, String)> {
    let mut out = Vec::new();
    let mut current: Option<(usize, String)> = None;

    for (idx, raw_line) in text.lines().enumerate() {
        let line_no = idx + 1;
        let line = raw_line.trim_end_matches('\r');
        if line.trim_end() == "M  END" {
            if let Some(pending) = current.take() {
                out.push(pending);
            }
            break;
        }
        let body = if let Some(rest) = line.strip_prefix("M  V30 ") {
            rest
        } else if line == "M  V30" {
            ""
        } else {
            continue;
        };

        let continues = body.ends_with('-');
        let slice = if continues {
            &body[..body.len() - 1]
        } else {
            body
        };

        match current {
            Some((_, ref mut buf)) => {
                buf.push_str(slice);
            }
            None => {
                current = Some((line_no, slice.to_owned()));
            }
        }

        if !continues && let Some(done) = current.take() {
            out.push(done);
        }
    }

    if let Some(pending) = current {
        out.push(pending);
    }

    out
}

fn tokenize_v3000_statement(stmt: &str) -> Result<Vec<String>, String> {
    let mut tokens = Vec::new();
    let mut current = String::new();
    let mut in_quotes = false;
    let mut paren_depth: usize = 0;
    let mut chars = stmt.chars().peekable();

    while let Some(ch) = chars.next() {
        if in_quotes {
            current.push(ch);
            if ch == '"' {
                if chars.peek() == Some(&'"') {
                    // Escaped literal quote inside V3000 quoted string.
                    current.push(chars.next().unwrap_or('"'));
                } else {
                    in_quotes = false;
                }
            }
            continue;
        }

        match ch {
            '"' => {
                in_quotes = true;
                current.push(ch);
            }
            '(' => {
                paren_depth += 1;
                current.push(ch);
            }
            ')' => {
                if paren_depth == 0 {
                    return Err("unmatched closing parenthesis `)`".to_owned());
                }
                paren_depth -= 1;
                current.push(ch);
            }
            c if c.is_ascii_whitespace() && paren_depth == 0 => {
                if !current.is_empty() {
                    tokens.push(std::mem::take(&mut current));
                }
            }
            other => {
                current.push(other);
            }
        }
    }

    if in_quotes {
        return Err("unterminated quoted string in V3000 statement".to_owned());
    }
    if paren_depth != 0 {
        return Err("unterminated parenthesized list in V3000 statement".to_owned());
    }
    if !current.is_empty() {
        tokens.push(current);
    }
    Ok(tokens)
}

fn parse_v3000_index_list(raw: &str) -> Result<Vec<u64>, String> {
    let trimmed = raw.trim();
    let inner = trimmed
        .strip_prefix('(')
        .and_then(|s| s.strip_suffix(')'))
        .ok_or_else(|| format!("expected parenthesized list `(...)`, got `{raw}`"))?;
    let parts: Vec<&str> = inner.split_whitespace().collect();
    if parts.is_empty() {
        return Err("empty parenthesized index list".to_owned());
    }
    let expected_len: usize = parts[0]
        .parse()
        .map_err(|_| format!("invalid list length `{}`", parts[0]))?;
    let items = &parts[1..];
    if items.len() != expected_len {
        return Err(format!(
            "list count mismatch: declared {expected_len}, found {}",
            items.len()
        ));
    }
    let mut out = Vec::with_capacity(expected_len);
    for item in items {
        let val: u64 = item
            .parse()
            .map_err(|_| format!("invalid 1-based index `{item}`"))?;
        if val == 0 {
            return Err("1-based V3000 index must be >= 1".to_owned());
        }
        out.push(val);
    }
    Ok(out)
}

fn format_v3000_value(val: &str) -> String {
    let sanitized: String = val
        .chars()
        .filter(|&c| c != '\r' && c != '\n')
        .collect();
    let is_simple = !sanitized.is_empty()
        && !sanitized.ends_with('-')
        && sanitized.bytes().all(|b| {
            b.is_ascii_alphanumeric() || matches!(b, b'_' | b'-' | b'+' | b'.')
        });
    if is_simple {
        sanitized
    } else {
        format!("\"{}\"", sanitized.replace('"', "\"\""))
    }
}

fn unquote_v3000_value(raw: &str) -> String {
    let trimmed = raw.trim();
    if trimmed.len() >= 2 && trimmed.starts_with('"') && trimmed.ends_with('"') {
        trimmed[1..trimmed.len() - 1].replace("\"\"", "\"")
    } else {
        trimmed.to_owned()
    }
}

fn format_compact_f64(value: f64) -> String {
    let normalized = if value == 0.0 { 0.0 } else { value };
    if (0.0..=9_007_199_254_740_991.0).contains(&normalized)
        && (normalized - normalized.round()).abs() < 1e-9
    {
        format!("{}", normalized.round() as u64)
    } else if normalized.abs() > 1e15 {
        format!("{normalized}")
    } else {
        let s = format!("{normalized:.4}");
        let trimmed = s.trim_end_matches('0').trim_end_matches('.');
        if trimmed == "-0" {
            "0".to_owned()
        } else {
            trimmed.to_owned()
        }
    }
}

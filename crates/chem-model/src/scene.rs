//! Canonical chemical `SceneGraph` model (`structure.scene.json` — sole source of truth).

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

use serde::{Deserialize, Serialize};
use thiserror::Error;

use crate::ids::{AtomId, BondId, SuperatomId};

/// Default canonical style identifier (`styles/acs_journal_14_4pt.toml`).
pub const DEFAULT_STYLE_ID: &str = "acs_journal_14_4pt";

/// Errors returned while validating a [`SceneGraph`].
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum SceneError {
    #[error("unsupported scene schema_version `{0}` (expected 1)")]
    UnsupportedSchemaVersion(u32),
    #[error("duplicate atom id `{0}`")]
    DuplicateAtomId(AtomId),
    #[error("duplicate bond id `{0}`")]
    DuplicateBondId(BondId),
    #[error("duplicate superatom id `{0}`")]
    DuplicateSuperatomId(SuperatomId),
    #[error("bond `{bond}` references unknown {endpoint} atom `{atom}`")]
    MissingBondAtom {
        bond: BondId,
        endpoint: &'static str,
        atom: AtomId,
    },
    #[error("bond `{bond}` connects atom `{atom}` to itself")]
    SelfLoopBond { bond: BondId, atom: AtomId },
    #[error("atom `{0}` has non-finite 2D coordinates")]
    NonFiniteCoordinate(AtomId),
    #[error("atom `{0}` has an empty element symbol")]
    EmptyElement(AtomId),
    #[error("superatom `{sup}` references unknown attachment atom `{atom}`")]
    MissingSuperatomAttachment { sup: SuperatomId, atom: AtomId },
    #[error("superatom `{sup}` references unknown internal attachment atom `{atom}`")]
    MissingSuperatomInternalAttachment { sup: SuperatomId, atom: AtomId },
    #[error("superatom `{0}` has an empty display_formula")]
    EmptySuperatomFormula(SuperatomId),
}

/// 2D point in typographic points (`pt`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Point2D {
    pub x: f64,
    pub y: f64,
}

impl Point2D {
    #[must_use]
    pub const fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }

    #[must_use]
    pub fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite()
    }
}

/// Chemical bond order in the canonical drawing graph.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BondOrder {
    #[default]
    Single,
    Double,
    Triple,
    Quadruple,
    Aromatic,
}

/// Visual stereochemistry / style annotation on a bond.
/// For wedges (`SolidWedge`, `HashedWedge`), the narrow tip is anchored at [`SceneBond::begin`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BondStereo {
    #[default]
    None,
    SolidWedge,
    HashedWedge,
    Bold,
    Dashed,
    Wavy,
    FrontUndercut,
}

/// Placement of the secondary parallel bar on a double bond.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DoubleBondOffset {
    #[default]
    Auto,
    Left,
    Center,
    Right,
}

/// A single atom node in a [`SceneGraph`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SceneAtom {
    pub id: AtomId,
    /// 2D coordinates in typographic points (`pt`).
    pub position: Point2D,
    /// Element symbol (`"C"`, `"N"`, `"O"`, `"Cl"`, `"D"`, `"*"`, etc.).
    pub element: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub isotope: Option<u16>,
    #[serde(default)]
    pub formal_charge: i8,
    #[serde(default)]
    pub explicit_h: u8,
    #[serde(default)]
    pub implicit_h: u8,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub label_override: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cip: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub atom_number: Option<String>,
}

impl SceneAtom {
    /// Creates a neutral atom at `(x, y)` in typographic points (`pt`).
    #[must_use]
    pub fn new(id: AtomId, element: impl Into<String>, x_pt: f64, y_pt: f64) -> Self {
        Self {
            id,
            position: Point2D::new(x_pt, y_pt),
            element: element.into(),
            isotope: None,
            formal_charge: 0,
            explicit_h: 0,
            implicit_h: 0,
            label_override: None,
            cip: None,
            atom_number: None,
        }
    }
}

/// A single bond edge in a [`SceneGraph`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SceneBond {
    pub id: BondId,
    /// Begin atom (narrow end of a wedge).
    pub begin: AtomId,
    /// End atom (wide end of a wedge).
    pub end: AtomId,
    pub order: BondOrder,
    #[serde(default)]
    pub stereo: BondStereo,
    #[serde(default)]
    pub double_bond_offset: DoubleBondOffset,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cip: Option<String>,
}

impl SceneBond {
    /// Creates a plain bond between `begin` and `end`.
    #[must_use]
    pub const fn new(id: BondId, begin: AtomId, end: AtomId, order: BondOrder) -> Self {
        Self {
            id,
            begin,
            end,
            order,
            stereo: BondStereo::None,
            double_bond_offset: DoubleBondOffset::Auto,
            cip: None,
        }
    }
}

/// Internal chemical subgraph stored inside a non-destructive [`SuperatomGroup`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SuperatomSubgraph {
    pub atoms: Vec<SceneAtom>,
    pub bonds: Vec<SceneBond>,
    /// Internal atom that connects to the parent attachment atom when expanded.
    pub internal_attachment_atom: AtomId,
}

/// Non-destructive superatom / abbreviation S-group (`Boc`, `CO2Me`, `NHBoc`, `TMS`, etc.).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SuperatomGroup {
    pub id: SuperatomId,
    /// Atom in the parent [`SceneGraph`] representing the collapsed group attachment node.
    pub attachment_atom: AtomId,
    /// Canonical left-to-right display formula (e.g., `"CO2Me"`, `"NHBoc"`, `"OH"`).
    pub display_formula: String,
    /// When `true`, renders as `display_formula`; when `false`, renders `internal_subgraph`.
    pub collapsed: bool,
    /// Automatically invert label direction when attached from the right (`–OH` vs `HO–`).
    #[serde(default = "default_true")]
    pub auto_rtl: bool,
    pub internal_subgraph: SuperatomSubgraph,
}

const fn default_true() -> bool {
    true
}

const fn default_schema_version() -> u32 {
    1
}

fn default_style_id() -> String {
    DEFAULT_STYLE_ID.to_owned()
}

/// Optional per-scene or per-study overrides layered over a canonical `styles/*.toml` sheet.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct StyleOverrides {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fixed_bond_length_pt: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub plain_line_width_pt: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bold_wedge_width_pt: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hash_spacing_pt: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub margin_width_pt: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub double_bond_spacing_pct: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub atom_font_family: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub atom_font_size_pt: Option<f64>,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub extra: BTreeMap<String, serde_json::Value>,
}

/// Sole authoritative chemical structure graph stored in `structure.scene.json`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SceneGraph {
    #[serde(default = "default_schema_version")]
    pub schema_version: u32,
    #[serde(default = "default_style_id")]
    pub style_id: String,
    #[serde(default)]
    pub style_overrides: StyleOverrides,
    #[serde(default)]
    pub atoms: Vec<SceneAtom>,
    #[serde(default)]
    pub bonds: Vec<SceneBond>,
    #[serde(default)]
    pub superatoms: Vec<SuperatomGroup>,
}

impl Default for SceneGraph {
    fn default() -> Self {
        Self::new(DEFAULT_STYLE_ID)
    }
}

impl SceneGraph {
    /// Creates an empty [`SceneGraph`] referencing a canonical style sheet ID.
    #[must_use]
    pub fn new(style_id: impl Into<String>) -> Self {
        Self {
            schema_version: 1,
            style_id: style_id.into(),
            style_overrides: StyleOverrides::default(),
            atoms: Vec::new(),
            bonds: Vec::new(),
            superatoms: Vec::new(),
        }
    }

    /// Looks up an atom by [`AtomId`].
    #[must_use]
    pub fn atom(&self, id: AtomId) -> Option<&SceneAtom> {
        self.atoms.iter().find(|a| a.id == id)
    }

    /// Looks up a bond by [`BondId`].
    #[must_use]
    pub fn bond(&self, id: BondId) -> Option<&SceneBond> {
        self.bonds.iter().find(|b| b.id == id)
    }

    /// Computes `(min, max)` bounding box in `pt` across all top-level atoms.
    #[must_use]
    pub fn bounding_box(&self) -> Option<(Point2D, Point2D)> {
        let first = self.atoms.first()?;
        let mut min_x = first.position.x;
        let mut min_y = first.position.y;
        let mut max_x = first.position.x;
        let mut max_y = first.position.y;
        for a in &self.atoms[1..] {
            min_x = min_x.min(a.position.x);
            min_y = min_y.min(a.position.y);
            max_x = max_x.max(a.position.x);
            max_y = max_y.max(a.position.y);
        }
        Some((Point2D::new(min_x, min_y), Point2D::new(max_x, max_y)))
    }

    /// Validates referential integrity of all atoms, bonds, and non-destructive superatoms.
    pub fn validate(&self) -> Result<(), SceneError> {
        if self.schema_version != 1 {
            return Err(SceneError::UnsupportedSchemaVersion(self.schema_version));
        }

        let atom_ids = validate_atoms_and_bonds(&self.atoms, &self.bonds)?;

        let mut sup_ids = BTreeSet::new();
        for sup in &self.superatoms {
            if !sup_ids.insert(sup.id) {
                return Err(SceneError::DuplicateSuperatomId(sup.id));
            }
            if sup.display_formula.trim().is_empty() {
                return Err(SceneError::EmptySuperatomFormula(sup.id));
            }
            if !atom_ids.contains(&sup.attachment_atom) {
                return Err(SceneError::MissingSuperatomAttachment {
                    sup: sup.id,
                    atom: sup.attachment_atom,
                });
            }
            let internal_ids = validate_atoms_and_bonds(
                &sup.internal_subgraph.atoms,
                &sup.internal_subgraph.bonds,
            )?;
            if !internal_ids.contains(&sup.internal_subgraph.internal_attachment_atom) {
                return Err(SceneError::MissingSuperatomInternalAttachment {
                    sup: sup.id,
                    atom: sup.internal_subgraph.internal_attachment_atom,
                });
            }
        }

        Ok(())
    }

    /// Generates a compact, deterministic fallback vector preview SVG (`< 30 KB`)
    /// suitable for `.chem/preview.svg` when no high-level renderer preview is supplied.
    #[must_use]
    pub fn render_fallback_preview_svg(&self) -> String {
        let (min, max) = self
            .bounding_box()
            .unwrap_or((Point2D::new(0.0, 0.0), Point2D::new(60.0, 40.0)));
        let pad = 12.0;
        let width = ((max.x - min.x) + 2.0 * pad).max(40.0);
        let height = ((max.y - min.y) + 2.0 * pad).max(30.0);

        let atom_map: BTreeMap<AtomId, &SceneAtom> =
            self.atoms.iter().map(|a| (a.id, a)).collect();

        let mut svg = String::with_capacity(1024);
        let _ = write!(
            svg,
            "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {width:.2} {height:.2}\" width=\"{width:.2}pt\" height=\"{height:.2}pt\">\n<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n<g stroke=\"#000000\" stroke-width=\"0.60\" stroke-linecap=\"round\">\n"
        );

        // Keep fallback strictly well below 30 KB even for large biomolecules.
        let max_bonds = 220;
        for bond in self.bonds.iter().take(max_bonds) {
            if let (Some(a), Some(b)) = (atom_map.get(&bond.begin), atom_map.get(&bond.end)) {
                let x1 = a.position.x - min.x + pad;
                let y1 = max.y - a.position.y + pad;
                let x2 = b.position.x - min.x + pad;
                let y2 = max.y - b.position.y + pad;
                let _ = writeln!(
                    svg,
                    "<line x1=\"{x1:.2}\" y1=\"{y1:.2}\" x2=\"{x2:.2}\" y2=\"{y2:.2}\"/>"
                );
            }
        }
        svg.push_str("</g>\n<g fill=\"#000000\" font-family=\"Arimo, sans-serif\" font-size=\"9\" text-anchor=\"middle\" dominant-baseline=\"central\">\n");

        let max_labels = 120;
        let mut emitted = 0usize;
        for atom in &self.atoms {
            if emitted >= max_labels {
                break;
            }
            let label = atom
                .label_override
                .as_deref()
                .unwrap_or(atom.element.as_str());
            if label == "C" && atom.formal_charge == 0 && atom.isotope.is_none() {
                continue;
            }
            let x = atom.position.x - min.x + pad;
            let y = max.y - atom.position.y + pad;
            let escaped = escape_xml(label);
            let _ = writeln!(svg, "<text x=\"{x:.2}\" y=\"{y:.2}\">{escaped}</text>");
            emitted += 1;
        }
        svg.push_str("</g>\n</svg>\n");
        svg
    }
}

fn validate_atoms_and_bonds(
    atoms: &[SceneAtom],
    bonds: &[SceneBond],
) -> Result<BTreeSet<AtomId>, SceneError> {
    let mut atom_ids = BTreeSet::new();
    for atom in atoms {
        if !atom_ids.insert(atom.id) {
            return Err(SceneError::DuplicateAtomId(atom.id));
        }
        if !atom.position.is_finite() {
            return Err(SceneError::NonFiniteCoordinate(atom.id));
        }
        if atom.element.trim().is_empty() {
            return Err(SceneError::EmptyElement(atom.id));
        }
    }

    let mut bond_ids = BTreeSet::new();
    for bond in bonds {
        if !bond_ids.insert(bond.id) {
            return Err(SceneError::DuplicateBondId(bond.id));
        }
        if !atom_ids.contains(&bond.begin) {
            return Err(SceneError::MissingBondAtom {
                bond: bond.id,
                endpoint: "begin",
                atom: bond.begin,
            });
        }
        if !atom_ids.contains(&bond.end) {
            return Err(SceneError::MissingBondAtom {
                bond: bond.id,
                endpoint: "end",
                atom: bond.end,
            });
        }
        if bond.begin == bond.end {
            return Err(SceneError::SelfLoopBond {
                bond: bond.id,
                atom: bond.begin,
            });
        }
    }

    Ok(atom_ids)
}

fn escape_xml(input: &str) -> String {
    let mut out = String::with_capacity(input.len());
    for ch in input.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            other => out.push(other),
        }
    }
    out
}

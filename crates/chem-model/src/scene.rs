//! Canonical chemical `SceneGraph` model (`structure.scene.json` — sole source of truth).

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

use serde::{Deserialize, Serialize};
use thiserror::Error;

use crate::ids::{ArrowId, AtomId, BondId, RingFillId, ShapeId, StampId, SuperatomId, TextBoxId};
use crate::scheme::{ChemStamp, RingCrossingBond, RingFill, SchemeArrow, SchemeShape, SchemeShapeKind, TextBox};

/// Default canonical style identifier (`styles/acs_journal_14_4pt.toml`).
pub const DEFAULT_STYLE_ID: &str = "acs_journal_14_4pt";

/// Maximum finite coordinate magnitude in typographic points (`pt`) accepted by
/// [`SceneGraph::validate`] so `f64 -> f32` display lowering and downstream PDF/PNG bounds
/// stay well within safe limits.
pub const MAX_COORD_PT: f64 = 25_000.0;

/// Maximum overall bounding-box span (width or height in `pt`) accepted by
/// [`SceneGraph::validate`], keeping figures comfortably within PDF 1.4 (`32,767 pt`) limits
/// while supporting large poster layouts (~347 inches).
pub const MAX_SCENE_SPAN_PT: f64 = 25_000.0;

/// Maximum UTF-8 byte length allowed for any single text, label, badge, stamp, or formula
/// string in [`SceneGraph::validate`].
pub const MAX_LABEL_BYTES: usize = 16_384;

/// Maximum cumulative atoms (top-level + all superatom internal subgraphs) allowed in a scene.
pub const MAX_TOTAL_SCENE_ATOMS: usize = 20_000;

/// Maximum cumulative bonds (top-level + all superatom internal subgraphs) allowed in a scene.
pub const MAX_TOTAL_SCENE_BONDS: usize = 30_000;

/// Errors returned while validating a [`SceneGraph`].
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum SceneError {
    #[error("unsupported scene schema_version `{0}` (expected 1)")]
    UnsupportedSchemaVersion(u32),
    #[error("invalid style override `{field}`")]
    InvalidStyleOverride { field: &'static str },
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
    #[error("duplicate bond `{bond}` between atoms `{a}` and `{b}`")]
    DuplicateBondPair {
        bond: BondId,
        a: AtomId,
        b: AtomId,
    },
    #[error("atom `{0}` has non-finite or out-of-range 2D coordinates")]
    NonFiniteCoordinate(AtomId),
    #[error("atom `{0}` has an empty element symbol")]
    EmptyElement(AtomId),
    #[error("superatom `{sup}` references unknown attachment atom `{atom}`")]
    MissingSuperatomAttachment { sup: SuperatomId, atom: AtomId },
    #[error("superatom `{sup}` references unknown internal attachment atom `{atom}`")]
    MissingSuperatomInternalAttachment { sup: SuperatomId, atom: AtomId },
    #[error("superatom `{0}` has an empty display_formula")]
    EmptySuperatomFormula(SuperatomId),
    #[error("atom `{0}` has invalid radical_lobe or badge geometry")]
    InvalidAtomDecoration(AtomId),
    #[error("duplicate arrow id `{0}`")]
    DuplicateArrowId(ArrowId),
    #[error("arrow `{0}` has non-finite coordinates or invalid width")]
    InvalidArrowGeometry(ArrowId),
    #[error("duplicate text box id `{0}`")]
    DuplicateTextBoxId(TextBoxId),
    #[error("text box `{0}` has non-finite coordinates or non-positive font size")]
    InvalidTextBoxGeometry(TextBoxId),
    #[error("duplicate shape id `{0}`")]
    DuplicateShapeId(ShapeId),
    #[error("shape `{0}` has non-finite coordinates or invalid dimensions")]
    InvalidShapeGeometry(ShapeId),
    #[error("duplicate stamp id `{0}`")]
    DuplicateStampId(StampId),
    #[error("stamp `{0}` has non-finite coordinates or non-positive scale")]
    InvalidStampGeometry(StampId),
    #[error("duplicate ring fill id `{0}`")]
    DuplicateRingFillId(RingFillId),
    #[error("ring fill `{ring_fill}` references unknown atom `{atom}`")]
    MissingRingFillAtom {
        ring_fill: RingFillId,
        atom: AtomId,
    },
    #[error("ring fill `{0}` must have at least 3 atoms and opacity in [0.0, 1.0]")]
    InvalidRingFill(RingFillId),
    #[error("ring-crossing bond `{bond}` references unknown atom `{atom}`")]
    MissingRingCrossingAtom { bond: BondId, atom: AtomId },
    #[error("ring-crossing bond `{0}` must reference at least 3 ring atoms")]
    InvalidRingCrossingBond(BondId),
    #[error("scene bounding span exceeds maximum allowed {max_pt} pt")]
    SceneSpanExceeded { max_pt: u32 },
    #[error("text field `{field}` exceeds maximum allowed length of {max_bytes} bytes (got {len})")]
    LabelTooLong {
        field: &'static str,
        len: usize,
        max_bytes: usize,
    },
    #[error("scene {kind} count {count} exceeds maximum allowed {max}")]
    ResourceLimitExceeded {
        kind: &'static str,
        count: usize,
        max: usize,
    },
    #[error("invalid hex color `{value}` in `{field}`")]
    InvalidColor { field: &'static str, value: String },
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

    #[must_use]
    pub fn is_valid_coord(self) -> bool {
        self.is_finite() && self.x.abs() <= MAX_COORD_PT && self.y.abs() <= MAX_COORD_PT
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

const fn is_zero_u8(v: &u8) -> bool {
    *v == 0
}

const fn is_false(v: &bool) -> bool {
    !*v
}

/// Oriented p-orbital / radical lobe decoration attached to a [`SceneAtom`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RadicalLobe {
    pub angle_deg: f64,
    pub color_hex: String,
    #[serde(default = "default_true")]
    pub show_electron: bool,
}

/// Colored circular scaffold / protecting-group / R-group badge rendered on a [`SceneAtom`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AtomBadge {
    pub radius_pt: f64,
    pub fill_hex: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stroke_hex: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub label: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub label_color_hex: Option<String>,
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
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub color: Option<String>,
    #[serde(default, skip_serializing_if = "is_zero_u8")]
    pub radical_electrons: u8,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub radical_lobe: Option<RadicalLobe>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub badge: Option<AtomBadge>,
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
            color: None,
            radical_electrons: 0,
            radical_lobe: None,
            badge: None,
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
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub color: Option<String>,
    #[serde(default, skip_serializing_if = "is_false")]
    pub bold: bool,
    #[serde(default, skip_serializing_if = "is_false")]
    pub dashed_highlight: bool,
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
            color: None,
            bold: false,
            dashed_highlight: false,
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
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub arrows: Vec<SchemeArrow>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub text_boxes: Vec<TextBox>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub shapes: Vec<SchemeShape>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub stamps: Vec<ChemStamp>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub ring_fills: Vec<RingFill>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub ring_crossing_bonds: Vec<RingCrossingBond>,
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
            arrows: Vec::new(),
            text_boxes: Vec::new(),
            shapes: Vec::new(),
            stamps: Vec::new(),
            ring_fills: Vec::new(),
            ring_crossing_bonds: Vec::new(),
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

    /// Computes `(min, max)` bounding box in `pt` across all top-level atoms and scheme primitives.
    #[must_use]
    pub fn bounding_box(&self) -> Option<(Point2D, Point2D)> {
        let mut bounds: Option<(f64, f64, f64, f64)> = None;
        let mut include = |p: Point2D| {
            if !p.is_finite() {
                return;
            }
            bounds = Some(match bounds {
                Some((min_x, min_y, max_x, max_y)) => (
                    min_x.min(p.x),
                    min_y.min(p.y),
                    max_x.max(p.x),
                    max_y.max(p.y),
                ),
                None => (p.x, p.y, p.x, p.y),
            });
        };

        for a in &self.atoms {
            include(a.position);
            if let Some(ref badge) = a.badge
                && badge.radius_pt.is_finite()
                && badge.radius_pt > 0.0
            {
                include(Point2D::new(
                    a.position.x - badge.radius_pt,
                    a.position.y - badge.radius_pt,
                ));
                include(Point2D::new(
                    a.position.x + badge.radius_pt,
                    a.position.y + badge.radius_pt,
                ));
            }
        }
        for arr in &self.arrows {
            include(arr.start);
            include(arr.end);
            if let Some(ctrl) = arr.control {
                include(ctrl);
            }
        }
        for tb in &self.text_boxes {
            include(tb.pos);
        }
        for stm in &self.stamps {
            include(stm.pos);
        }
        for shp in &self.shapes {
            match &shp.kind {
                SchemeShapeKind::CalloutBox { min, max, .. }
                | SchemeShapeKind::HeaderBar { min, max, .. } => {
                    include(*min);
                    include(*max);
                }
                SchemeShapeKind::ArcBracket {
                    center, radius_pt, ..
                } => {
                    if radius_pt.is_finite() && *radius_pt >= 0.0 {
                        include(Point2D::new(center.x - radius_pt, center.y - radius_pt));
                        include(Point2D::new(center.x + radius_pt, center.y + radius_pt));
                    } else {
                        include(*center);
                    }
                }
            }
        }

        bounds.map(|(min_x, min_y, max_x, max_y)| {
            (Point2D::new(min_x, min_y), Point2D::new(max_x, max_y))
        })
    }

    /// Validates referential integrity of all atoms, bonds, superatoms, style overrides,
    /// and reaction-scheme primitives.
    pub fn validate(&self) -> Result<(), SceneError> {
        if self.schema_version != 1 {
            return Err(SceneError::UnsupportedSchemaVersion(self.schema_version));
        }

        validate_style_overrides(&self.style_overrides)?;

        let (atom_ids, mut bond_ids) = validate_atoms_and_bonds(&self.atoms, &self.bonds)?;

        let mut total_atoms = self.atoms.len();
        let mut total_bonds = self.bonds.len();
        if total_atoms > MAX_TOTAL_SCENE_ATOMS {
            return Err(SceneError::ResourceLimitExceeded {
                kind: "atom",
                count: total_atoms,
                max: MAX_TOTAL_SCENE_ATOMS,
            });
        }
        if total_bonds > MAX_TOTAL_SCENE_BONDS {
            return Err(SceneError::ResourceLimitExceeded {
                kind: "bond",
                count: total_bonds,
                max: MAX_TOTAL_SCENE_BONDS,
            });
        }

        let mut sup_ids = BTreeSet::new();
        for sup in &self.superatoms {
            if !sup_ids.insert(sup.id) {
                return Err(SceneError::DuplicateSuperatomId(sup.id));
            }
            check_str_len(&sup.display_formula, "superatom.display_formula")?;
            if sup.display_formula.trim().is_empty() {
                return Err(SceneError::EmptySuperatomFormula(sup.id));
            }
            if !atom_ids.contains(&sup.attachment_atom) {
                return Err(SceneError::MissingSuperatomAttachment {
                    sup: sup.id,
                    atom: sup.attachment_atom,
                });
            }
            total_atoms = total_atoms.saturating_add(sup.internal_subgraph.atoms.len());
            if total_atoms > MAX_TOTAL_SCENE_ATOMS {
                return Err(SceneError::ResourceLimitExceeded {
                    kind: "atom",
                    count: total_atoms,
                    max: MAX_TOTAL_SCENE_ATOMS,
                });
            }
            total_bonds = total_bonds.saturating_add(sup.internal_subgraph.bonds.len());
            if total_bonds > MAX_TOTAL_SCENE_BONDS {
                return Err(SceneError::ResourceLimitExceeded {
                    kind: "bond",
                    count: total_bonds,
                    max: MAX_TOTAL_SCENE_BONDS,
                });
            }
            let (internal_ids, _) = validate_atoms_and_bonds(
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

        let mut arrow_ids = BTreeSet::new();
        for arr in &self.arrows {
            if !arrow_ids.insert(arr.id) {
                return Err(SceneError::DuplicateArrowId(arr.id));
            }
            let ctrl_ok = arr.control.is_none_or(Point2D::is_valid_coord);
            let width_ok = arr
                .width_pt
                .is_none_or(|w| w.is_finite() && w > 0.0 && w <= MAX_COORD_PT);
            if !arr.start.is_valid_coord()
                || !arr.end.is_valid_coord()
                || !ctrl_ok
                || !width_ok
                || !arr.above_offset_pt.is_finite()
                || arr.above_offset_pt.abs() > MAX_COORD_PT
                || !arr.below_offset_pt.is_finite()
                || arr.below_offset_pt.abs() > MAX_COORD_PT
            {
                return Err(SceneError::InvalidArrowGeometry(arr.id));
            }
            if let Some(ref c) = arr.color {
                check_hex_color(c, "arrow.color")?;
            }
            if let Some(ref f) = arr.fill_hex {
                check_hex_color(f, "arrow.fill_hex")?;
            }
            if let Some(ref lbl) = arr.above_label {
                check_rich_text_len(lbl, "arrow.above_label")?;
            }
            if let Some(ref lbl) = arr.below_label {
                check_rich_text_len(lbl, "arrow.below_label")?;
            }
        }

        let mut text_box_ids = BTreeSet::new();
        for tb in &self.text_boxes {
            if !text_box_ids.insert(tb.id) {
                return Err(SceneError::DuplicateTextBoxId(tb.id));
            }
            if !tb.pos.is_valid_coord()
                || !tb.font_size_pt.is_finite()
                || tb.font_size_pt <= 0.0
                || tb.font_size_pt > MAX_COORD_PT
                || !tb.padding_pt.is_finite()
                || tb.padding_pt < 0.0
                || tb.padding_pt > MAX_COORD_PT
            {
                return Err(SceneError::InvalidTextBoxGeometry(tb.id));
            }
            check_rich_text_len(&tb.content, "text_box.content")?;
            if let Some(ref bg) = tb.bg_fill_hex {
                check_hex_color(bg, "text_box.bg_fill_hex")?;
            }
        }

        let mut shape_ids = BTreeSet::new();
        for shp in &self.shapes {
            if !shape_ids.insert(shp.id) {
                return Err(SceneError::DuplicateShapeId(shp.id));
            }
            let valid = match &shp.kind {
                SchemeShapeKind::CalloutBox {
                    min,
                    max,
                    stroke_hex,
                    fill_hex,
                    stroke_width_pt,
                    corner_radius_pt,
                    top_badge,
                } => {
                    check_str_len(stroke_hex, "shape.stroke_hex")?;
                    if let Some(f) = fill_hex {
                        check_str_len(f, "shape.fill_hex")?;
                    }
                    if let Some(badge) = top_badge {
                        check_rich_text_len(badge, "shape.top_badge")?;
                    }
                    min.is_valid_coord()
                        && max.is_valid_coord()
                        && stroke_width_pt.is_finite()
                        && *stroke_width_pt >= 0.0
                        && *stroke_width_pt <= MAX_COORD_PT
                        && corner_radius_pt.is_finite()
                        && *corner_radius_pt >= 0.0
                        && *corner_radius_pt <= MAX_COORD_PT
                }
                SchemeShapeKind::HeaderBar {
                    min,
                    max,
                    fill_hex,
                    text,
                } => {
                    check_str_len(fill_hex, "shape.fill_hex")?;
                    check_rich_text_len(text, "shape.text")?;
                    min.is_valid_coord() && max.is_valid_coord()
                }
                SchemeShapeKind::ArcBracket {
                    center,
                    radius_pt,
                    start_deg,
                    end_deg,
                    stroke_hex,
                    stroke_width_pt,
                } => {
                    check_str_len(stroke_hex, "shape.stroke_hex")?;
                    center.is_valid_coord()
                        && radius_pt.is_finite()
                        && *radius_pt > 0.0
                        && *radius_pt <= MAX_COORD_PT
                        && start_deg.is_finite()
                        && end_deg.is_finite()
                        && start_deg.abs() <= 3600.0
                        && end_deg.abs() <= 3600.0
                        && (end_deg - start_deg).abs() <= 360.0
                        && stroke_width_pt.is_finite()
                        && *stroke_width_pt > 0.0
                        && *stroke_width_pt <= MAX_COORD_PT
                }
            };
            if !valid {
                return Err(SceneError::InvalidShapeGeometry(shp.id));
            }
        }

        let mut stamp_ids = BTreeSet::new();
        for stm in &self.stamps {
            if !stamp_ids.insert(stm.id) {
                return Err(SceneError::DuplicateStampId(stm.id));
            }
            if !stm.pos.is_valid_coord()
                || !stm.scale.is_finite()
                || stm.scale <= 0.0
                || stm.scale > MAX_COORD_PT
            {
                return Err(SceneError::InvalidStampGeometry(stm.id));
            }
            if let Some(ref lbl) = stm.label {
                check_str_len(lbl, "stamp.label")?;
            }
            if let Some(ref c) = stm.color {
                check_str_len(c, "stamp.color")?;
            }
            if let Some(ref f) = stm.fill_hex {
                check_str_len(f, "stamp.fill_hex")?;
            }
        }

        let mut ring_fill_ids = BTreeSet::new();
        for rf in &self.ring_fills {
            if !ring_fill_ids.insert(rf.id) {
                return Err(SceneError::DuplicateRingFillId(rf.id));
            }
            check_str_len(&rf.fill_hex, "ring_fill.fill_hex")?;
            if rf.atom_ids.len() < 3
                || !rf.opacity.is_finite()
                || !(0.0..=1.0).contains(&rf.opacity)
            {
                return Err(SceneError::InvalidRingFill(rf.id));
            }
            for &aid in &rf.atom_ids {
                if !atom_ids.contains(&aid) {
                    return Err(SceneError::MissingRingFillAtom {
                        ring_fill: rf.id,
                        atom: aid,
                    });
                }
            }
        }

        for rcb in &self.ring_crossing_bonds {
            if !bond_ids.insert(rcb.id) {
                return Err(SceneError::DuplicateBondId(rcb.id));
            }
            if let Some(ref c) = rcb.color {
                check_str_len(c, "ring_crossing_bond.color")?;
            }
            if rcb.ring_atom_ids.len() < 3 {
                return Err(SceneError::InvalidRingCrossingBond(rcb.id));
            }
            for &aid in &rcb.ring_atom_ids {
                if !atom_ids.contains(&aid) {
                    return Err(SceneError::MissingRingCrossingAtom {
                        bond: rcb.id,
                        atom: aid,
                    });
                }
            }
            if !atom_ids.contains(&rcb.external_atom) {
                return Err(SceneError::MissingRingCrossingAtom {
                    bond: rcb.id,
                    atom: rcb.external_atom,
                });
            }
        }

        if let Some((min, max)) = self.bounding_box() {
            let span_x = max.x - min.x;
            let span_y = max.y - min.y;
            if !span_x.is_finite()
                || !span_y.is_finite()
                || span_x > MAX_SCENE_SPAN_PT
                || span_y > MAX_SCENE_SPAN_PT
            {
                return Err(SceneError::SceneSpanExceeded {
                    max_pt: MAX_SCENE_SPAN_PT as u32,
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

fn validate_style_overrides(ov: &StyleOverrides) -> Result<(), SceneError> {
    let check_pos = |opt: Option<f64>, field: &'static str| -> Result<(), SceneError> {
        if let Some(v) = opt
            && (!v.is_finite() || v <= 0.0 || v > MAX_COORD_PT)
        {
            return Err(SceneError::InvalidStyleOverride { field });
        }
        Ok(())
    };
    check_pos(ov.fixed_bond_length_pt, "fixed_bond_length_pt")?;
    check_pos(ov.plain_line_width_pt, "plain_line_width_pt")?;
    check_pos(ov.bold_wedge_width_pt, "bold_wedge_width_pt")?;
    check_pos(ov.hash_spacing_pt, "hash_spacing_pt")?;
    check_pos(ov.atom_font_size_pt, "atom_font_size_pt")?;
    if let Some(v) = ov.margin_width_pt
        && (!v.is_finite() || v < 0.0 || v > MAX_COORD_PT)
    {
        return Err(SceneError::InvalidStyleOverride {
            field: "margin_width_pt",
        });
    }
    if let Some(v) = ov.double_bond_spacing_pct
        && (!v.is_finite() || !(5.0..=50.0).contains(&v))
    {
        return Err(SceneError::InvalidStyleOverride {
            field: "double_bond_spacing_pct",
        });
    }
    Ok(())
}

fn check_str_len(s: &str, field: &'static str) -> Result<(), SceneError> {
    if s.len() > MAX_LABEL_BYTES {
        return Err(SceneError::LabelTooLong {
            field,
            len: s.len(),
            max_bytes: MAX_LABEL_BYTES,
        });
    }
    Ok(())
}

fn check_rich_text_len(rt: &crate::scheme::RichText, field: &'static str) -> Result<(), SceneError> {
    let total: usize = rt.runs.iter().map(|r| r.text.len()).sum();
    if total > MAX_LABEL_BYTES {
        return Err(SceneError::LabelTooLong {
            field,
            len: total,
            max_bytes: MAX_LABEL_BYTES,
        });
    }
    if rt.runs.len() > MAX_LABEL_BYTES {
        return Err(SceneError::LabelTooLong {
            field,
            len: rt.runs.len(),
            max_bytes: MAX_LABEL_BYTES,
        });
    }
    for run in &rt.runs {
        if let Some(ref c) = run.color {
            check_hex_color(c, field)?;
        }
    }
    Ok(())
}

fn check_hex_color(value: &str, field: &'static str) -> Result<(), SceneError> {
    check_str_len(value, field)?;
    let trimmed = value.trim();
    let hex = trimmed.strip_prefix('#');
    let valid = hex.is_some_and(|h| {
        matches!(h.len(), 3 | 6 | 8) && h.bytes().all(|b| b.is_ascii_hexdigit())
    });
    if !valid {
        return Err(SceneError::InvalidColor {
            field,
            value: value.chars().take(32).collect(),
        });
    }
    Ok(())
}

fn validate_atoms_and_bonds(
    atoms: &[SceneAtom],
    bonds: &[SceneBond],
) -> Result<(BTreeSet<AtomId>, BTreeSet<BondId>), SceneError> {
    let mut atom_ids = BTreeSet::new();
    for atom in atoms {
        if !atom_ids.insert(atom.id) {
            return Err(SceneError::DuplicateAtomId(atom.id));
        }
        if !atom.position.is_valid_coord() {
            return Err(SceneError::NonFiniteCoordinate(atom.id));
        }
        check_str_len(&atom.element, "atom.element")?;
        if atom.element.trim().is_empty() {
            return Err(SceneError::EmptyElement(atom.id));
        }
        if let Some(ref lbl) = atom.label_override {
            check_str_len(lbl, "atom.label_override")?;
        }
        if let Some(ref cip) = atom.cip {
            check_str_len(cip, "atom.cip")?;
        }
        if let Some(ref num) = atom.atom_number {
            check_str_len(num, "atom.atom_number")?;
        }
        if let Some(ref c) = atom.color {
            check_str_len(c, "atom.color")?;
        }
        if let Some(ref lobe) = atom.radical_lobe {
            check_str_len(&lobe.color_hex, "atom.radical_lobe.color_hex")?;
            if !lobe.angle_deg.is_finite() {
                return Err(SceneError::InvalidAtomDecoration(atom.id));
            }
        }
        if let Some(ref badge) = atom.badge {
            check_str_len(&badge.fill_hex, "atom.badge.fill_hex")?;
            if let Some(ref s) = badge.stroke_hex {
                check_str_len(s, "atom.badge.stroke_hex")?;
            }
            if let Some(ref l) = badge.label {
                check_str_len(l, "atom.badge.label")?;
            }
            if let Some(ref lc) = badge.label_color_hex {
                check_str_len(lc, "atom.badge.label_color_hex")?;
            }
            if !badge.radius_pt.is_finite()
                || badge.radius_pt <= 0.0
                || badge.radius_pt > MAX_COORD_PT
            {
                return Err(SceneError::InvalidAtomDecoration(atom.id));
            }
        }
    }

    let mut bond_ids = BTreeSet::new();
    let mut bond_pairs: BTreeSet<(AtomId, AtomId)> = BTreeSet::new();
    for bond in bonds {
        if !bond_ids.insert(bond.id) {
            return Err(SceneError::DuplicateBondId(bond.id));
        }
        if let Some(ref cip) = bond.cip {
            check_str_len(cip, "bond.cip")?;
        }
        if let Some(ref c) = bond.color {
            check_str_len(c, "bond.color")?;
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
        let pair = if bond.begin < bond.end {
            (bond.begin, bond.end)
        } else {
            (bond.end, bond.begin)
        };
        if !bond_pairs.insert(pair) {
            return Err(SceneError::DuplicateBondPair {
                bond: bond.id,
                a: pair.0,
                b: pair.1,
            });
        }
    }

    Ok((atom_ids, bond_ids))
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
            c if matches!(
                c as u32,
                0x00..=0x08 | 0x0B | 0x0C | 0x0E..=0x1F | 0xFFFE | 0xFFFF
            ) => {}
            other => out.push(other),
        }
    }
    out
}

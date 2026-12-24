//! Clean-room chemical structure exporters: `CDXML`, CTfile `MOL` (V2000 / V3000), and
//! multi-record `SDF`.
//!
//! Every exporter validates the [`SceneGraph`] first and returns a typed [`ExportError`] whenever
//! the target format cannot represent the chemistry (quadruple bonds in CTfiles, more than two
//! unpaired electrons, ring-crossing Markush bonds) instead of silently writing a different
//! molecule. One case cannot be detected: an atom whose custom label names a larger group than
//! its element (a carbon labelled `Et` without a superatom) is written to CTfiles as that element.
//!
//! Purely decorative content has no counterpart in these formats and is omitted: callout shapes,
//! stamps, ring fills, atom badges, radical lobes, and text-box backgrounds. CTfiles additionally
//! omit arrows and text. Atoms and bonds are renumbered sequentially from 1.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

use thiserror::Error;

use crate::ids::{AtomId, BondId, TextBoxId};
use crate::import::DEFAULT_IMPORT_BOND_LENGTH_PT;
use crate::scene::{
    BondOrder, BondStereo, DoubleBondOffset, Point2D, SceneAtom, SceneBond, SceneError, SceneGraph,
    SuperatomGroup,
};
use crate::scheme::{ArrowKind, RichText, SchemeArrow, TextAlign, TextBox, TextScript};

/// Nominal carbon-carbon bond length (`Å`) that [`DEFAULT_IMPORT_BOND_LENGTH_PT`] maps to in
/// exported connection tables.
pub const CTFILE_BOND_LENGTH_ANGSTROM: f64 = 1.5;

/// Largest atom or bond count representable by the three-digit V2000 counts line.
pub const MAX_V2000_COUNT: usize = 999;

/// Largest absolute formal charge defined by the CTfile format.
const MAX_CTFILE_CHARGE: i8 = 15;
/// Largest isotope mass that fits the three-digit CTfile property column.
const MAX_CTFILE_MASS: u16 = 999;
/// Maximum CTfile title-line width in characters.
const MAX_CTFILE_TITLE_CHARS: usize = 80;
/// Blank margin (`pt`) kept around the drawing on exported pages.
const PAGE_MARGIN_PT: f64 = 36.0;
/// Font size (`pt`) used for arrow condition labels.
const ARROW_LABEL_SIZE_PT: f64 = 7.0;

/// Errors returned by the chemical file exporters.
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum ExportError {
    /// The scene failed referential-integrity or geometry validation.
    #[error("scene failed validation: {0}")]
    InvalidScene(#[from] SceneError),
    /// The scene exceeds the three-digit V2000 counts line; use V3000 instead.
    #[error(
        "V2000 supports at most 999 atoms and bonds (got {atoms} atoms, {bonds} bonds); use V3000"
    )]
    TooLargeForV2000 { atoms: usize, bonds: usize },
    /// The bond order has no representation in the target format.
    #[error("{format} cannot represent the order of bond `{bond}`")]
    UnsupportedBondOrder { bond: BondId, format: &'static str },
    /// More unpaired electrons than the singlet/doublet/triplet encoding supports.
    #[error("atom `{atom}` has {electrons} radical electrons; at most 2 can be exported")]
    UnsupportedRadical { atom: AtomId, electrons: u8 },
    /// A numeric property is outside the range defined by the target format.
    #[error("{field} {value} on atom `{atom}` is outside the range supported by the target format")]
    ValueOutOfRange {
        atom: AtomId,
        field: &'static str,
        value: i64,
    },
    /// The scene contains chemistry that the target format cannot express.
    #[error("cannot export {0}")]
    UnsupportedFeature(&'static str),
    /// A coordinate does not fit the fixed-point range of the target format.
    #[error("a coordinate is outside the range supported by the target format")]
    CoordinateOutOfRange,
    /// An SDF export was requested without any records.
    #[error("SDF export requires at least one record")]
    NoRecords,
    /// An SDF record name, property key, or property value would corrupt the record structure.
    #[error("invalid SDF field: {0}")]
    InvalidSdfField(String),
}

// =================================================================================================
// Shared scene -> interchange lowering (used by both the CDXML and the binary CDX writer)
// =================================================================================================

/// Element symbols indexed by `atomic number - 1`.
const ELEMENT_SYMBOLS: [&str; 118] = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl",
    "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As",
    "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In",
    "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb",
    "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl",
    "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk",
    "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh",
    "Fl", "Mc", "Lv", "Ts", "Og",
];

pub(crate) fn atomic_number(symbol: &str) -> Option<u8> {
    ELEMENT_SYMBOLS
        .iter()
        .position(|&s| s == symbol)
        .and_then(|i| u8::try_from(i + 1).ok())
}

pub(crate) fn element_symbol(z: i64) -> Option<&'static str> {
    let index = usize::try_from(z).ok()?.checked_sub(1)?;
    ELEMENT_SYMBOLS.get(index).copied()
}

/// How an atom is typed in the interchange formats.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum NodeKind {
    /// A chemical element (`atomic_number` is set).
    Element,
    /// A named group whose structure is not stored in the scene.
    Nickname,
    /// A superatom whose structure is written as a nested fragment.
    Fragment,
    /// A query / attachment placeholder (`*`, `R`, bonded `Ar` = aryl, ...).
    Generic,
}

/// Interchange description of one atom.
#[derive(Clone, Debug)]
pub(crate) struct NodeSpec {
    pub kind: NodeKind,
    pub atomic_number: Option<u8>,
    pub isotope: Option<u16>,
    /// Label text; element nodes only carry one when the author overrode the default label.
    pub label: Option<String>,
}

pub(crate) fn describe_node(
    atom: &SceneAtom,
    superatom: Option<&SuperatomGroup>,
    bonded: bool,
) -> NodeSpec {
    let own_label = atom.label_override.as_deref().filter(|l| !l.trim().is_empty());
    let charged = |label: &str| label_with_charge(label, atom.formal_charge);

    if let Some(sup) = superatom {
        return NodeSpec {
            kind: NodeKind::Fragment,
            atomic_number: None,
            isotope: None,
            label: Some(sup.display_formula.clone()),
        };
    }

    let symbol = atom.element.trim();
    let (atomic_number, default_isotope) = match symbol {
        // Hydrogen isotopes must be written as `H` plus a mass: readers treat a node without an
        // atomic number as carbon regardless of its label.
        "D" => (Some(1), Some(2)),
        "T" => (Some(1), Some(3)),
        // Argon forms no covalent bonds; a bonded `Ar` is the organic aryl placeholder.
        "Ar" if bonded => (None, None),
        other => (atomic_number(other), None),
    };
    if atomic_number.is_some() {
        return NodeSpec {
            kind: NodeKind::Element,
            atomic_number,
            isotope: atom.isotope.or(default_isotope),
            label: own_label.map(charged),
        };
    }
    match own_label {
        Some(label) => NodeSpec {
            kind: NodeKind::Nickname,
            atomic_number: None,
            isotope: None,
            label: Some(charged(label)),
        },
        None => NodeSpec {
            kind: NodeKind::Generic,
            atomic_number: None,
            isotope: None,
            label: Some(symbol.to_owned()),
        },
    }
}

/// Appends the charge sign that other programs expect inside the literal label text.
/// Importers strip it again because the charge is also stored as a property.
fn label_with_charge(label: &str, charge: i8) -> String {
    let already_signed = label
        .trim_end()
        .ends_with(['+', '-', '\u{2212}', '\u{207A}', '\u{207B}']);
    if charge == 0 || already_signed {
        return label.to_owned();
    }
    let sign = if charge > 0 { '+' } else { '-' };
    match charge.unsigned_abs() {
        1 => format!("{label}{sign}"),
        n => format!("{label}{n}{sign}"),
    }
}

/// Atom and bond indices of one connected molecule.
#[derive(Debug, Default)]
pub(crate) struct Component {
    pub atoms: Vec<usize>,
    pub bonds: Vec<usize>,
}

/// Splits a graph into connected components, ordered by their first atom.
pub(crate) fn connected_components(atoms: &[SceneAtom], bonds: &[SceneBond]) -> Vec<Component> {
    fn find(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }

    let index: BTreeMap<AtomId, usize> = atoms.iter().enumerate().map(|(i, a)| (a.id, i)).collect();
    let mut parent: Vec<usize> = (0..atoms.len()).collect();
    for bond in bonds {
        if let (Some(&a), Some(&b)) = (index.get(&bond.begin), index.get(&bond.end)) {
            let (ra, rb) = (find(&mut parent, a), find(&mut parent, b));
            parent[ra.max(rb)] = ra.min(rb);
        }
    }

    let mut slot_of_root: BTreeMap<usize, usize> = BTreeMap::new();
    let mut components: Vec<Component> = Vec::new();
    for i in 0..atoms.len() {
        let root = find(&mut parent, i);
        let slot = *slot_of_root.entry(root).or_insert_with(|| {
            components.push(Component::default());
            components.len() - 1
        });
        components[slot].atoms.push(i);
    }
    for (i, bond) in bonds.iter().enumerate() {
        if let Some(&a) = index.get(&bond.begin) {
            let root = find(&mut parent, a);
            if let Some(&slot) = slot_of_root.get(&root) {
                components[slot].bonds.push(i);
            }
        }
    }
    components
}

/// First superatom attached to each atom.
pub(crate) fn superatoms_by_atom(scene: &SceneGraph) -> BTreeMap<AtomId, &SuperatomGroup> {
    let mut map = BTreeMap::new();
    for sup in &scene.superatoms {
        map.entry(sup.attachment_atom).or_insert(sup);
    }
    map
}

/// Absolute scene position of a superatom's internal atom. The internal attachment atom is
/// anchored exactly on the parent attachment atom.
pub(crate) fn internal_position(sup: &SuperatomGroup, anchor: Point2D, atom: &SceneAtom) -> Point2D {
    let sub = &sup.internal_subgraph;
    let origin = sub
        .atoms
        .iter()
        .find(|a| a.id == sub.internal_attachment_atom)
        .map_or(Point2D::new(0.0, 0.0), |a| a.position);
    Point2D::new(
        anchor.x + atom.position.x - origin.x,
        anchor.y + atom.position.y - origin.y,
    )
}

/// Page placement: maps y-up scene coordinates onto a y-down page with its origin at top left.
#[derive(Clone, Copy, Debug)]
pub(crate) struct PageFrame {
    pub origin: Point2D,
    pub width: f64,
    pub height: f64,
}

impl PageFrame {
    pub fn for_scene(scene: &SceneGraph) -> Self {
        let (min, max) = scene
            .bounding_box()
            .unwrap_or((Point2D::default(), Point2D::default()));
        Self {
            origin: Point2D::new(min.x - PAGE_MARGIN_PT, max.y + PAGE_MARGIN_PT),
            width: max.x - min.x + 2.0 * PAGE_MARGIN_PT,
            height: max.y - min.y + 2.0 * PAGE_MARGIN_PT,
        }
    }

    pub fn to_page(self, p: Point2D) -> Point2D {
        Point2D::new(p.x - self.origin.x, self.origin.y - p.y)
    }
}

/// Index of the default (black) foreground color.
pub(crate) const DEFAULT_COLOR_INDEX: u16 = 3;

/// Color palette. Indices 0 and 1 are implicit; the first two stored entries (2 and 3) are the
/// default background and foreground.
#[derive(Debug)]
pub(crate) struct ColorTable {
    pub entries: Vec<[u8; 3]>,
}

impl ColorTable {
    pub fn new() -> Self {
        Self {
            entries: vec![[255, 255, 255], [0, 0, 0]],
        }
    }

    /// Palette index for a `#RGB`, `#RRGGBB`, or `#RRGGBBAA` color (alpha is ignored).
    /// Returns `None` for absent, unparseable, and default (black) colors.
    pub fn index_of(&mut self, hex: Option<&str>) -> Option<u16> {
        let rgb = parse_hex_rgb(hex?)?;
        if rgb == [0, 0, 0] {
            return None;
        }
        let slot = match self.entries.iter().position(|&e| e == rgb) {
            Some(slot) => slot,
            None => {
                self.entries.push(rgb);
                self.entries.len() - 1
            }
        };
        u16::try_from(slot + 2).ok()
    }
}

fn parse_hex_rgb(hex: &str) -> Option<[u8; 3]> {
    let digits = hex.trim().strip_prefix('#')?;
    if !digits.bytes().all(|b| b.is_ascii_hexdigit()) {
        return None;
    }
    let channel = |i: usize| match digits.len() {
        3 => u8::from_str_radix(&digits[i..=i], 16).ok().map(|v| v * 17),
        6 | 8 => u8::from_str_radix(&digits[2 * i..2 * i + 2], 16).ok(),
        _ => None,
    };
    Some([channel(0)?, channel(1)?, channel(2)?])
}

/// Returns `true` for the electron-pushing / byproduct arrow family drawn as arcs.
pub(crate) const fn is_curved(kind: ArrowKind) -> bool {
    matches!(
        kind,
        ArrowKind::CurvedMechanism | ArrowKind::CurvedByproduct | ArrowKind::CurvedFishhook
    )
}

/// Circular-arc approximation of a curved arrow, in page coordinates.
#[derive(Clone, Copy, Debug)]
pub(crate) struct ArcGeometry {
    /// Signed sweep from tail to head in degrees; positive is counter-clockwise on screen.
    pub sweep_deg: f64,
    pub center: Point2D,
    pub radius: f64,
}

/// Default control-point offset (fraction of the chord) used when a curved arrow has none.
const DEFAULT_BULGE: f64 = 0.32;

/// Control point of `arrow` in its chord frame: the fraction along the chord, and the offset to
/// the right of travel as a fraction of the chord length. `None` for zero-length arrows.
pub(crate) fn chord_frame(arrow: &SchemeArrow) -> Option<(f64, f64)> {
    let (dx, dy) = (arrow.end.x - arrow.start.x, arrow.end.y - arrow.start.y);
    let len2 = dx * dx + dy * dy;
    if len2 < 1e-12 {
        return None;
    }
    let Some(ctrl) = arrow.control else {
        // The layout engine bulges towards the traveller's left when no control is given.
        return Some((0.5, -DEFAULT_BULGE));
    };
    let (cx, cy) = (ctrl.x - arrow.start.x, ctrl.y - arrow.start.y);
    Some(((cx * dx + cy * dy) / len2, (cx * dy - cy * dx) / len2))
}

/// Inverse of [`chord_frame`].
pub(crate) fn control_from_chord_frame(
    start: Point2D,
    end: Point2D,
    along: f64,
    right: f64,
) -> Point2D {
    let (dx, dy) = (end.x - start.x, end.y - start.y);
    Point2D::new(
        start.x + along * dx + right * dy,
        start.y + along * dy - right * dx,
    )
}

/// Sweep (degrees) of the arc whose apex matches a quadratic curve bulging by `right`.
pub(crate) fn sweep_from_bulge(right: f64) -> f64 {
    let magnitude = (4.0 * right.abs().atan()).to_degrees().clamp(1.0, 350.0);
    if right < 0.0 { -magnitude } else { magnitude }
}

/// Inverse of [`sweep_from_bulge`].
pub(crate) fn bulge_from_sweep(sweep_deg: f64) -> f64 {
    (sweep_deg.clamp(-350.0, 350.0).to_radians() / 4.0).tan()
}

pub(crate) fn arc_geometry(arrow: &SchemeArrow, frame: PageFrame) -> Option<ArcGeometry> {
    let (_, right) = chord_frame(arrow)?;
    let sweep_deg = sweep_from_bulge(right);
    let (start, end) = (frame.to_page(arrow.start), frame.to_page(arrow.end));
    let (dx, dy) = (end.x - start.x, end.y - start.y);
    let half_chord = 0.5 * dx.hypot(dy);
    let half_sweep = 0.5 * sweep_deg.to_radians();
    // Distance from the chord midpoint to the center, measured to the traveller's left.
    let left = half_chord / half_sweep.tan();
    let (ux, uy) = (dx / (2.0 * half_chord), dy / (2.0 * half_chord));
    // On a y-down page the traveller's left is `(uy, -ux)`.
    let center = Point2D::new(
        0.5 * (start.x + end.x) + left * uy,
        0.5 * (start.y + end.y) - left * ux,
    );
    Some(ArcGeometry {
        sweep_deg,
        center,
        radius: half_chord / half_sweep.sin().abs(),
    })
}

/// Which side of an arrow a condition label belongs to.
#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub(crate) enum LabelSide {
    Above,
    Below,
}

/// Lowers the condition labels of an arrow to free-standing text boxes placed beside its shaft,
/// because the interchange formats have no arrow-label concept.
pub(crate) fn arrow_label_boxes(arrow: &SchemeArrow) -> Vec<(LabelSide, TextBox)> {
    let mut mid = Point2D::new(
        0.5 * (arrow.start.x + arrow.end.x),
        0.5 * (arrow.start.y + arrow.end.y),
    );
    if is_curved(arrow.kind)
        && let Some((along, right)) = chord_frame(arrow)
    {
        let ctrl = control_from_chord_frame(arrow.start, arrow.end, along, right);
        mid = Point2D::new(0.5 * (mid.x + ctrl.x), 0.5 * (mid.y + ctrl.y));
    }
    let (dx, dy) = (arrow.end.x - arrow.start.x, arrow.end.y - arrow.start.y);
    let steep = dy.abs() > dx.abs();

    let place = |side: LabelSide, content: &RichText, extra: f64| {
        let clearance = extra.max(0.0) + if steep { 4.0 } else { 3.0 + 0.5 * ARROW_LABEL_SIZE_PT };
        let sign = match side {
            LabelSide::Above => 1.0,
            LabelSide::Below => -1.0,
        };
        let (pos, align) = if steep {
            // Vertical arrows carry their "above" label on the traveller's left.
            let to_right = sign * -dy > 0.0;
            let x = if to_right { mid.x + clearance } else { mid.x - clearance };
            let align = if to_right { TextAlign::Left } else { TextAlign::Right };
            (Point2D::new(x, mid.y), align)
        } else {
            (Point2D::new(mid.x, mid.y + sign * clearance), TextAlign::Center)
        };
        TextBox {
            id: TextBoxId(0),
            pos,
            content: content.clone(),
            font_size_pt: ARROW_LABEL_SIZE_PT,
            align,
            bg_fill_hex: None,
            padding_pt: 0.0,
        }
    };

    let mut out = Vec::new();
    for (side, label, extra) in [
        (LabelSide::Above, &arrow.above_label, arrow.above_offset_pt),
        (LabelSide::Below, &arrow.below_label, arrow.below_offset_pt),
    ] {
        if let Some(content) = label.as_ref().filter(|l| !l.is_empty()) {
            out.push((side, place(side, content, extra)));
        }
    }
    out
}

/// Font-face bits shared by CDXML `face` attributes and binary style runs.
pub(crate) const FACE_BOLD: u16 = 1;
pub(crate) const FACE_ITALIC: u16 = 2;
pub(crate) const FACE_SUBSCRIPT: u16 = 32;
pub(crate) const FACE_SUPERSCRIPT: u16 = 64;
/// "Formula" face: digits and charge signs are scripted automatically by the reader.
pub(crate) const FACE_FORMULA: u16 = FACE_SUBSCRIPT | FACE_SUPERSCRIPT;

pub(crate) fn face_bits(bold: bool, italic: bool, script: TextScript) -> u16 {
    let mut face = 0;
    if bold {
        face |= FACE_BOLD;
    }
    if italic {
        face |= FACE_ITALIC;
    }
    face | match script {
        TextScript::Normal => 0,
        TextScript::Sub => FACE_SUBSCRIPT,
        TextScript::Super => FACE_SUPERSCRIPT,
    }
}

/// Font identifiers written to exported font tables.
pub(crate) const FONT_ID: u16 = 3;
pub(crate) const FONT_NAME: &str = "Arial";
/// Label font size (`pt`) for atom labels.
pub(crate) const LABEL_SIZE_PT: f64 = 10.0;

/// Approximate text anchor (left end of the baseline) for an atom label centered on its node.
pub(crate) fn label_anchor(node: Point2D) -> Point2D {
    Point2D::new(node.x - 3.6, node.y + 3.6)
}

/// Rejects chemistry that would otherwise be dropped or altered without notice.
pub(crate) fn check_exportable(scene: &SceneGraph) -> Result<(), ExportError> {
    scene.validate()?;
    if !scene.ring_crossing_bonds.is_empty() {
        return Err(ExportError::UnsupportedFeature(
            "ring-crossing (variable attachment) bonds",
        ));
    }
    let internal = scene.superatoms.iter().flat_map(|s| &s.internal_subgraph.atoms);
    for atom in scene.atoms.iter().chain(internal) {
        if atom.radical_electrons > 2 {
            return Err(ExportError::UnsupportedRadical {
                atom: atom.id,
                electrons: atom.radical_electrons,
            });
        }
    }
    Ok(())
}

// =================================================================================================
// CDXML
// =================================================================================================

struct CdxmlWriter {
    out: String,
    next_id: u32,
    frame: PageFrame,
    colors: ColorTable,
}

impl CdxmlWriter {
    /// Allocates `count` consecutive object ids and returns the first.
    fn reserve_ids(&mut self, count: usize) -> u32 {
        let first = self.next_id;
        self.next_id += count as u32;
        first
    }

    fn id(&mut self) -> u32 {
        self.reserve_ids(1)
    }

    fn id_list(&mut self, name: &str, ids: impl Iterator<Item = u32>) {
        let ids: Vec<String> = ids.map(|id| id.to_string()).collect();
        self.attr(name, &ids.join(" "));
    }

    fn attr(&mut self, name: &str, value: &str) {
        self.out.push(' ');
        self.out.push_str(name);
        self.out.push_str("=\"");
        push_xml_escaped(&mut self.out, value);
        self.out.push('"');
    }

    fn color(&mut self, hex: Option<&str>) {
        if let Some(index) = self.colors.index_of(hex) {
            self.attr("color", &index.to_string());
        }
    }

    fn run(&mut self, text: &str, size: f64, face: u16, color: Option<&str>) {
        let _ = write!(self.out, "<s font=\"{FONT_ID}\" size=\"{}\"", num(size));
        if face != 0 {
            self.attr("face", &face.to_string());
        }
        self.color(color);
        self.out.push('>');
        push_xml_escaped(&mut self.out, text);
        self.out.push_str("</s>");
    }

    fn text_box(&mut self, tb: &TextBox) {
        if tb.content.is_empty() {
            return;
        }
        let id = self.id();
        let p = xy(self.frame.to_page(tb.pos));
        let _ = write!(self.out, "<t id=\"{id}\" p=\"{p}\"");
        self.attr(
            "Justification",
            match tb.align {
                TextAlign::Left => "Left",
                TextAlign::Center => "Center",
                TextAlign::Right => "Right",
            },
        );
        self.out.push('>');
        for run in tb.content.runs.iter().filter(|r| !r.text.is_empty()) {
            let face = face_bits(run.bold, run.italic, run.script);
            self.run(&run.text, tb.font_size_pt, face, run.color.as_deref());
        }
        self.out.push_str("</t>\n");
    }

    fn node(
        &mut self,
        atom: &SceneAtom,
        position: Point2D,
        bonded: bool,
        superatom: Option<(&SuperatomGroup, &[OuterBond])>,
    ) -> u32 {
        let id = self.id();
        let spec = describe_node(atom, superatom.map(|(sup, _)| sup), bonded);
        let p = self.frame.to_page(position);
        let _ = write!(self.out, "<n id=\"{id}\" p=\"{}\"", xy(p));
        match spec.kind {
            NodeKind::Element => {}
            NodeKind::Nickname => self.attr("NodeType", "Nickname"),
            NodeKind::Fragment => self.attr("NodeType", "Fragment"),
            NodeKind::Generic => {
                self.attr("NodeType", "GenericNickname");
                let name = spec.label.clone().unwrap_or_default();
                self.attr("GenericNickname", &name);
            }
        }
        // Carbon is the default, but a labelled carbon must say so: readers take a bare label such as
        // `Ac` or `Pr` for an element symbol.
        if let Some(z) = spec.atomic_number.filter(|&z| z != 6 || spec.label.is_some()) {
            self.attr("Element", &z.to_string());
        }
        let hydrogens = u16::from(atom.implicit_h) + u16::from(atom.explicit_h);
        if spec.kind == NodeKind::Element && hydrogens > 0 {
            self.attr("NumHydrogens", &hydrogens.to_string());
        }
        if atom.formal_charge != 0 {
            self.attr("Charge", &atom.formal_charge.to_string());
        }
        if let Some(mass) = spec.isotope {
            self.attr("Isotope", &mass.to_string());
        }
        match atom.radical_electrons {
            1 => self.attr("Radical", "Doublet"),
            2 => self.attr("Radical", "Triplet"),
            _ => {}
        }
        if let Some(cip @ ("R" | "S" | "r" | "s")) = atom.cip.as_deref() {
            self.attr("AS", cip);
        }
        self.color(atom.color.as_deref());
        if let Some((_, outer)) = superatom.filter(|(_, outer)| outer.len() > 1) {
            // Pairs each outer bond with the connection point at the same index of the nested
            // fragment's connection order.
            self.id_list("BondOrdering", outer.iter().map(|b| b.object_id));
        }

        // Label deuterium / tritium so readers show the symbol the author drew.
        let label = spec.label.or_else(|| {
            (spec.atomic_number == Some(1))
                .then_some(spec.isotope)
                .flatten()
                .and_then(|mass| match mass {
                    2 => Some("D".to_owned()),
                    3 => Some("T".to_owned()),
                    _ => None,
                })
        });

        if label.is_none() && superatom.is_none() {
            self.out.push_str("/>\n");
            return id;
        }
        self.out.push('>');
        if let Some((sup, outer)) = superatom {
            self.out.push('\n');
            self.superatom_fragment(sup, position, outer);
        }
        if let Some(label) = &label {
            let _ = write!(self.out, "<t p=\"{}\">", xy(label_anchor(p)));
            self.run(label, LABEL_SIZE_PT, FACE_FORMULA, atom.color.as_deref());
            self.out.push_str("</t>");
        }
        self.out.push_str("</n>\n");
        id
    }

    /// Writes the structure of a superatom with one external connection point per outer bond.
    fn superatom_fragment(&mut self, sup: &SuperatomGroup, anchor: Point2D, outer: &[OuterBond]) {
        let id = self.id();
        // A group drawn unattached still gets one connection point.
        let points = outer.len().max(1);
        let first_point = self.reserve_ids(points);
        let _ = write!(self.out, "<fragment id=\"{id}\"");
        if points > 1 {
            self.id_list("ConnectionOrder", (first_point..).take(points));
        }
        self.out.push_str(">\n");
        let sub = &sup.internal_subgraph;
        let mut bonded = bonded_atoms(&sub.bonds);
        bonded.insert(sub.internal_attachment_atom);
        let mut ids = BTreeMap::new();
        for atom in &sub.atoms {
            let position = internal_position(sup, anchor, atom);
            let id = self.node(atom, position, bonded.contains(&atom.id), None);
            ids.insert(atom.id, id);
        }
        for bond in &sub.bonds {
            let id = self.id();
            self.bond(bond, id, ids[&bond.begin], ids[&bond.end]);
        }
        let attachment = ids[&sub.internal_attachment_atom];
        for (i, point) in (first_point..).take(points).enumerate() {
            let p = self.frame.to_page(Point2D::new(
                anchor.x - DEFAULT_IMPORT_BOND_LENGTH_PT,
                anchor.y,
            ));
            let _ = writeln!(
                self.out,
                "<n id=\"{point}\" p=\"{}\" NodeType=\"ExternalConnectionPoint\"/>",
                xy(p)
            );
            let order = outer.get(i).map_or(BondOrder::Single, |b| b.order);
            let link = SceneBond::new(BondId(0), AtomId(0), AtomId(0), order);
            let id = self.id();
            self.bond(&link, id, attachment, point);
        }
        self.out.push_str("</fragment>");
    }

    fn bond(&mut self, bond: &SceneBond, id: u32, begin: u32, end: u32) {
        let _ = write!(self.out, "<b id=\"{id}\" B=\"{begin}\" E=\"{end}\"");
        match bond.order {
            BondOrder::Single => {}
            BondOrder::Double => self.attr("Order", "2"),
            BondOrder::Triple => self.attr("Order", "3"),
            BondOrder::Quadruple => self.attr("Order", "4"),
            BondOrder::Aromatic => self.attr("Order", "1.5"),
        }
        let display = match effective_stereo(bond) {
            BondStereo::None | BondStereo::FrontUndercut => None,
            BondStereo::SolidWedge => Some("WedgeBegin"),
            BondStereo::HashedWedge => Some("WedgedHashBegin"),
            BondStereo::Bold => Some("Bold"),
            BondStereo::Dashed => Some("Dash"),
            BondStereo::Wavy => Some("Wavy"),
        };
        if let Some(display) = display {
            self.attr("Display", display);
        }
        match bond.double_bond_offset {
            DoubleBondOffset::Auto => {}
            DoubleBondOffset::Left => self.attr("DoublePosition", "Left"),
            DoubleBondOffset::Center => self.attr("DoublePosition", "Center"),
            DoubleBondOffset::Right => self.attr("DoublePosition", "Right"),
        }
        if let Some(cip @ ("E" | "Z")) = bond.cip.as_deref() {
            self.attr("BS", cip);
        }
        self.color(bond.color.as_deref());
        self.out.push_str("/>\n");
    }

    fn arrow(&mut self, arrow: &SchemeArrow) {
        let id = self.id();
        let (tail, head) = (self.frame.to_page(arrow.start), self.frame.to_page(arrow.end));
        let arc = is_curved(arrow.kind)
            .then(|| arc_geometry(arrow, self.frame))
            .flatten();
        if let Some(arc) = arc {
            let _ = write!(self.out, "<arrow id=\"{id}\"");
            self.attr(
                "BoundingBox",
                &format!(
                    "{} {} {} {}",
                    num(tail.x.min(head.x)),
                    num(tail.y.min(head.y)),
                    num(tail.x.max(head.x)),
                    num(tail.y.max(head.y))
                ),
            );
            self.attr("FillType", "None");
            let head_style = match arrow.kind {
                ArrowKind::CurvedFishhook if arc.sweep_deg < 0.0 => "HalfLeft",
                ArrowKind::CurvedFishhook => "HalfRight",
                _ => "Full",
            };
            self.attr("ArrowheadHead", head_style);
            self.attr("ArrowheadType", "Solid");
            self.attr("HeadSize", "1000");
            self.attr("ArrowheadCenterSize", "875");
            self.attr("ArrowheadWidth", "250");
            self.attr("AngularSize", &num(arc.sweep_deg));
            self.attr("Head3D", &format!("{} 0", xy(head)));
            self.attr("Tail3D", &format!("{} 0", xy(tail)));
            self.attr("Center3D", &format!("{} 0", xy(arc.center)));
            let major = Point2D::new(arc.center.x + arc.radius, arc.center.y);
            let minor = Point2D::new(arc.center.x, arc.center.y + arc.radius);
            self.attr("MajorAxisEnd3D", &format!("{} 0", xy(major)));
            self.attr("MinorAxisEnd3D", &format!("{} 0", xy(minor)));
        } else {
            // Line graphics store the head first and the tail second in `BoundingBox`.
            let _ = write!(
                self.out,
                "<graphic id=\"{id}\" BoundingBox=\"{} {}\"",
                xy(head),
                xy(tail)
            );
            self.attr("GraphicType", "Line");
            self.attr(
                "ArrowType",
                match arrow.kind {
                    ArrowKind::Equilibrium => "Equilibrium",
                    ArrowKind::Resonance => "Resonance",
                    ArrowKind::Retrosynthetic => "RetroSynthetic",
                    ArrowKind::BlockWide => "Hollow",
                    _ => "FullHead",
                },
            );
            self.attr("HeadSize", "1000");
        }
        if let Some(width) = arrow.width_pt {
            self.attr("LineWidth", &num(width));
        }
        self.color(arrow.color.as_deref());
        self.out.push_str("/>\n");
        for (_, label) in arrow_label_boxes(arrow) {
            self.text_box(&label);
        }
    }
}

/// Exports a scene as a standards-compliant `CDXML` document that
/// [`import_cdxml`](crate::import::import_cdxml) reads back.
///
/// Each connected molecule becomes one `<fragment>`. The drawing is translated onto a page with a
/// blank margin, so absolute scene offsets are not preserved (the importer recenters on the
/// origin). Arrow condition labels are written as free-standing text beside the arrow.
///
/// The importer reads only part of what is written: it ignores colors, CIP labels, double-bond
/// placement, and arrow curvature, width, and block style. Use
/// [`export_cdx`](crate::cdx::export_cdx) when the drawing has to come back unchanged.
///
/// # Errors
/// Returns [`ExportError`] when the scene is invalid or contains chemistry that `CDXML` output
/// cannot represent.
pub fn export_cdxml(scene: &SceneGraph) -> Result<String, ExportError> {
    check_exportable(scene)?;
    let mut w = CdxmlWriter {
        out: String::new(),
        next_id: 1,
        frame: PageFrame::for_scene(scene),
        colors: ColorTable::new(),
    };

    let page = w.id();
    let (width, height) = (num(w.frame.width), num(w.frame.height));
    let _ = writeln!(w.out, "<page id=\"{page}\" BoundingBox=\"0 0 {width} {height}\">");

    let superatoms = superatoms_by_atom(scene);
    let first_bond = w.reserve_ids(scene.bonds.len());
    let outer = outer_bonds_by_atom(&scene.bonds, first_bond);
    for component in connected_components(&scene.atoms, &scene.bonds) {
        let id = w.id();
        let _ = writeln!(w.out, "<fragment id=\"{id}\">");
        let mut ids = BTreeMap::new();
        for &i in &component.atoms {
            let atom = &scene.atoms[i];
            let bonds = outer.get(&atom.id).map_or(&[][..], Vec::as_slice);
            let sup = superatoms.get(&atom.id).map(|&sup| (sup, bonds));
            ids.insert(atom.id, w.node(atom, atom.position, !bonds.is_empty(), sup));
        }
        for &i in &component.bonds {
            let bond = &scene.bonds[i];
            w.bond(bond, first_bond + i as u32, ids[&bond.begin], ids[&bond.end]);
        }
        w.out.push_str("</fragment>\n");
    }
    for arrow in &scene.arrows {
        w.arrow(arrow);
    }
    for tb in &scene.text_boxes {
        w.text_box(tb);
    }
    w.out.push_str("</page>\n");

    let mut doc = String::with_capacity(w.out.len() + 1024);
    doc.push_str("<?xml version=\"1.0\" encoding=\"UTF-8\" ?>\n");
    doc.push_str("<!DOCTYPE CDXML SYSTEM \"http://www.cambridgesoft.com/xml/cdxml.dtd\" >\n");
    let _ = writeln!(
        doc,
        "<CDXML CreationProgram=\"BondSmith\" BondLength=\"14.40\" BondSpacing=\"18\" \
         BoldWidth=\"2\" LineWidth=\"0.60\" MarginWidth=\"1.60\" HashSpacing=\"2.50\" \
         LabelFont=\"{FONT_ID}\" LabelSize=\"10\" LabelFace=\"{FACE_FORMULA}\" \
         CaptionFont=\"{FONT_ID}\" CaptionSize=\"10\">"
    );
    doc.push_str("<colortable>");
    for [r, g, b] in &w.colors.entries {
        let unit = |c: u8| num(f64::from(c) / 255.0);
        let _ = write!(doc, "<color r=\"{}\" g=\"{}\" b=\"{}\"/>", unit(*r), unit(*g), unit(*b));
    }
    doc.push_str("</colortable>\n");
    let _ = writeln!(
        doc,
        "<fonttable><font id=\"{FONT_ID}\" charset=\"utf-8\" name=\"{FONT_NAME}\"/></fonttable>"
    );
    doc.push_str(&w.out);
    doc.push_str("</CDXML>\n");
    Ok(doc)
}

/// Bond display after folding the independent `bold` / `dashed_highlight` flags into the single
/// display slot available in the interchange formats. Explicit stereo always wins.
pub(crate) fn effective_stereo(bond: &SceneBond) -> BondStereo {
    match bond.stereo {
        BondStereo::None if bond.bold => BondStereo::Bold,
        BondStereo::None if bond.dashed_highlight => BondStereo::Dashed,
        stereo => stereo,
    }
}

/// A bond as seen from one of its atoms.
#[derive(Clone, Copy, Debug)]
pub(crate) struct OuterBond {
    pub order: BondOrder,
    /// Id of the bond object in the exported file.
    pub object_id: u32,
}

/// Bonds around each atom, given that bond objects are numbered consecutively from `first_id`.
pub(crate) fn outer_bonds_by_atom(
    bonds: &[SceneBond],
    first_id: u32,
) -> BTreeMap<AtomId, Vec<OuterBond>> {
    let mut map: BTreeMap<AtomId, Vec<OuterBond>> = BTreeMap::new();
    for (bond, object_id) in bonds.iter().zip(first_id..) {
        let outer = OuterBond {
            order: bond.order,
            object_id,
        };
        map.entry(bond.begin).or_default().push(outer);
        map.entry(bond.end).or_default().push(outer);
    }
    map
}

pub(crate) fn bonded_atoms(bonds: &[SceneBond]) -> BTreeSet<AtomId> {
    bonds.iter().flat_map(|b| [b.begin, b.end]).collect()
}

/// Formats a number with up to four decimals and no trailing zeros or negative zero.
fn num(value: f64) -> String {
    let mut s = format!("{value:.4}");
    while s.ends_with('0') {
        s.pop();
    }
    if s.ends_with('.') {
        s.pop();
    }
    if s == "-0" { "0".to_owned() } else { s }
}

fn xy(p: Point2D) -> String {
    format!("{} {}", num(p.x), num(p.y))
}

/// Escapes markup, normalizes line endings, and drops characters that XML 1.0 forbids.
fn push_xml_escaped(out: &mut String, text: &str) {
    let mut chars = text.chars().peekable();
    while let Some(ch) = chars.next() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\r' => {
                if chars.peek() != Some(&'\n') {
                    out.push('\n');
                }
            }
            '\t' | '\n' => out.push(ch),
            '\0'..='\u{1F}' | '\u{FFFE}' | '\u{FFFF}' => {}
            _ => out.push(ch),
        }
    }
}

// =================================================================================================
// CTfile: MOL V2000 / V3000 and SDF
// =================================================================================================

struct CtAtom {
    symbol: String,
    x: f64,
    y: f64,
    charge: i8,
    mass: Option<u16>,
    radical: u8,
    hydrogens: u8,
}

/// CTfile bond type for aromatic bonds.
const CT_AROMATIC: u8 = 4;
/// Largest aromatic system (atoms) and search effort spent on localizing its bonds.
const MAX_LOCALIZED_ATOMS: usize = 512;
const MAX_LOCALIZE_STEPS: usize = 4_000;

struct CtBond {
    begin: usize,
    end: usize,
    order: u8,
    stereo: BondStereo,
}

impl CtAtom {
    /// Double bonds this ring atom still needs beyond its `used` valence; `None` if its bonding is
    /// not understood.
    fn free_valence(&self, used: i32) -> Option<i32> {
        let charge = i32::from(self.charge);
        let radical = i32::from(self.radical != 0);
        if self.symbol == "C" {
            // Hydrogen counts on ring carbons are often left unset, so infer them: a neutral
            // three-connected (or CH) carbon needs a double bond unless it already has one.
            return Some(i32::from(charge == 0 && radical == 0 && used < 4));
        }
        let valence = match self.symbol.as_str() {
            "N" | "P" | "As" => 3 + charge,
            "O" | "S" | "Se" | "Te" => 2 + charge,
            "B" => 3 - charge,
            _ => return None,
        };
        let free = valence - used - i32::from(self.hydrogens) - radical;
        (0..=1).contains(&free).then_some(free)
    }
}

/// Finds a perfect matching of the `open` atoms, always extending the most constrained atom first.
/// Gives up when `steps` runs out.
fn pair_up(
    neighbors: &BTreeMap<usize, Vec<usize>>,
    open: &mut BTreeSet<usize>,
    pairs: &mut BTreeSet<(usize, usize)>,
    steps: &mut usize,
) -> bool {
    let choices = |atom: usize, open: &BTreeSet<usize>| -> Vec<usize> {
        let around = neighbors[&atom].iter().copied();
        around.filter(|n| open.contains(n)).collect()
    };
    let Some((atom, partners)) = open
        .iter()
        .map(|&atom| (atom, choices(atom, open)))
        .min_by_key(|(_, partners)| partners.len())
    else {
        return true;
    };
    if *steps == 0 {
        return false;
    }
    *steps -= 1;
    open.remove(&atom);
    for partner in partners {
        let key = (atom.min(partner), atom.max(partner));
        open.remove(&partner);
        pairs.insert(key);
        if pair_up(neighbors, open, pairs, steps) {
            return true;
        }
        pairs.remove(&key);
        open.insert(partner);
    }
    open.insert(atom);
    false
}

/// Connection table with superatoms expanded and every value range-checked.
struct Ctab {
    atoms: Vec<CtAtom>,
    bonds: Vec<CtBond>,
}

impl Ctab {
    fn build(scene: &SceneGraph) -> Result<Self, ExportError> {
        check_exportable(scene)?;
        let superatoms = superatoms_by_atom(scene);
        let bonded = bonded_atoms(&scene.bonds);
        let mut table = Self {
            atoms: Vec::with_capacity(scene.atoms.len()),
            bonds: Vec::with_capacity(scene.bonds.len()),
        };
        let mut index: BTreeMap<AtomId, usize> = BTreeMap::new();
        let mut internal_bonds: Vec<(BTreeMap<AtomId, usize>, &[SceneBond])> = Vec::new();

        for atom in &scene.atoms {
            let Some(sup) = superatoms.get(&atom.id) else {
                index.insert(atom.id, table.atoms.len());
                table.push_atom(
                    atom,
                    atom.position,
                    (atom.formal_charge, atom.radical_electrons),
                    bonded.contains(&atom.id),
                )?;
                continue;
            };
            let sub = &sup.internal_subgraph;
            let mut sub_bonded = bonded_atoms(&sub.bonds);
            sub_bonded.insert(sub.internal_attachment_atom);
            // A charge or radical drawn on the collapsed group belongs to its structure; add it only
            // when the internal atoms do not already account for it.
            let internal_is_neutral = sub.atoms.iter().all(|a| a.formal_charge == 0);
            let internal_is_closed_shell = sub.atoms.iter().all(|a| a.radical_electrons == 0);
            let mut local = BTreeMap::new();
            for inner in &sub.atoms {
                let mut charge = inner.formal_charge;
                let mut radical = inner.radical_electrons;
                if inner.id == sub.internal_attachment_atom {
                    index.insert(atom.id, table.atoms.len());
                    if internal_is_neutral {
                        charge = atom.formal_charge;
                    }
                    if internal_is_closed_shell {
                        radical = atom.radical_electrons;
                    }
                }
                local.insert(inner.id, table.atoms.len());
                let position = internal_position(sup, atom.position, inner);
                table.push_atom(
                    inner,
                    position,
                    (charge, radical),
                    sub_bonded.contains(&inner.id),
                )?;
            }
            internal_bonds.push((local, &sub.bonds));
        }

        for bond in &scene.bonds {
            table.push_bond(bond, &index)?;
        }
        for (local, bonds) in &internal_bonds {
            for bond in *bonds {
                table.push_bond(bond, local)?;
            }
        }
        table.localize_aromatic_nh();
        Ok(table)
    }

    /// Rewrites aromatic systems that contain a hydrogen-bearing heteroatom (pyrrole, indole) with
    /// alternating single and double bonds. The aromatic bond type has no way to say where the
    /// hydrogen sits, so readers could not reconstruct those rings. Systems without a valid
    /// alternating pattern stay as they are.
    fn localize_aromatic_nh(&mut self) {
        let mut neighbors: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for bond in self.bonds.iter().filter(|b| b.order == CT_AROMATIC) {
            neighbors.entry(bond.begin).or_default().push(bond.end);
            neighbors.entry(bond.end).or_default().push(bond.begin);
        }
        // Sigma bonds, and whether a localized multiple bond is already present, per atom.
        let mut degree = vec![0i32; self.atoms.len() + 1];
        let mut extra_order = vec![0i32; self.atoms.len() + 1];
        for bond in &self.bonds {
            for atom in [bond.begin, bond.end] {
                degree[atom] += 1;
                if bond.order != CT_AROMATIC {
                    extra_order[atom] += i32::from(bond.order) - 1;
                }
            }
        }

        let mut seen: BTreeSet<usize> = BTreeSet::new();
        for &root in neighbors.keys() {
            if !seen.insert(root) {
                continue;
            }
            let mut system = vec![root];
            let mut next = 0;
            while let Some(&atom) = system.get(next) {
                next += 1;
                system.extend(neighbors[&atom].iter().copied().filter(|&n| seen.insert(n)));
            }
            let ambiguous = system.iter().any(|&i| {
                let atom = &self.atoms[i - 1];
                atom.hydrogens > 0 && atom.symbol != "C"
            });
            if !ambiguous || system.len() > MAX_LOCALIZED_ATOMS {
                continue;
            }

            // Atoms that must take part in exactly one double bond.
            let mut open = BTreeSet::new();
            let mut understood = true;
            for &i in &system {
                match self.atoms[i - 1].free_valence(degree[i] + extra_order[i]) {
                    Some(0) => {}
                    Some(1) => {
                        open.insert(i);
                    }
                    _ => understood = false,
                }
            }
            let mut pairs = BTreeSet::new();
            let mut steps = MAX_LOCALIZE_STEPS;
            let pairable = understood && open.len().is_multiple_of(2);
            if !pairable || !pair_up(&neighbors, &mut open, &mut pairs, &mut steps) {
                continue;
            }
            let system: BTreeSet<usize> = system.into_iter().collect();
            for bond in &mut self.bonds {
                if bond.order == CT_AROMATIC && system.contains(&bond.begin) {
                    let key = (bond.begin.min(bond.end), bond.begin.max(bond.end));
                    bond.order = if pairs.contains(&key) { 2 } else { 1 };
                    // A display on an aromatic bond has no stereochemical meaning.
                    bond.stereo = BondStereo::None;
                }
            }
        }
    }

    fn push_atom(
        &mut self,
        atom: &SceneAtom,
        position: Point2D,
        (charge, radical_electrons): (i8, u8),
        bonded: bool,
    ) -> Result<(), ExportError> {
        let out_of_range = |field, value| ExportError::ValueOutOfRange {
            atom: atom.id,
            field,
            value,
        };
        if charge.unsigned_abs() > MAX_CTFILE_CHARGE.unsigned_abs() {
            return Err(out_of_range("formal charge", i64::from(charge)));
        }
        let mass = atom.isotope.filter(|&m| m > 0);
        if let Some(m) = mass.filter(|&m| m > MAX_CTFILE_MASS) {
            return Err(out_of_range("isotope mass", i64::from(m)));
        }
        let symbol = match atom.element.trim() {
            "Ar" if bonded => "*",
            s @ ("D" | "T" | "R" | "A" | "Q" | "*") => s,
            s if atomic_number(s).is_some() => s,
            _ => "*",
        };
        let scale = CTFILE_BOND_LENGTH_ANGSTROM / DEFAULT_IMPORT_BOND_LENGTH_PT;
        self.atoms.push(CtAtom {
            symbol: symbol.to_owned(),
            x: position.x * scale,
            y: position.y * scale,
            charge,
            mass,
            // CTfile codes: 2 = doublet (one electron), 3 = triplet (two electrons).
            radical: match radical_electrons {
                0 => 0,
                1 => 2,
                _ => 3,
            },
            hydrogens: atom.implicit_h.saturating_add(atom.explicit_h),
        });
        Ok(())
    }

    fn push_bond(
        &mut self,
        bond: &SceneBond,
        index: &BTreeMap<AtomId, usize>,
    ) -> Result<(), ExportError> {
        let order = match bond.order {
            BondOrder::Single => 1,
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            BondOrder::Aromatic => CT_AROMATIC,
            BondOrder::Quadruple => {
                return Err(ExportError::UnsupportedBondOrder {
                    bond: bond.id,
                    format: "CTfile",
                });
            }
        };
        self.bonds.push(CtBond {
            begin: index[&bond.begin] + 1,
            end: index[&bond.end] + 1,
            order,
            stereo: bond.stereo,
        });
        Ok(())
    }

    fn fits_v2000(&self) -> bool {
        self.atoms.len() <= MAX_V2000_COUNT && self.bonds.len() <= MAX_V2000_COUNT
    }

    fn write_v2000(&self, out: &mut String, title: &str) -> Result<(), ExportError> {
        if !self.fits_v2000() {
            return Err(ExportError::TooLargeForV2000 {
                atoms: self.atoms.len(),
                bonds: self.bonds.len(),
            });
        }
        write_ctfile_header(out, title);
        let _ = writeln!(
            out,
            "{:>3}{:>3}  0  0  0  0  0  0  0  0999 V2000",
            self.atoms.len(),
            self.bonds.len()
        );
        for atom in &self.atoms {
            let _ = writeln!(
                out,
                "{:>10}{:>10}{:>10} {:<3} 0  0  0  0  0  0  0  0  0  0  0  0",
                fixed4(atom.x),
                fixed4(atom.y),
                "0.0000",
                atom.symbol
            );
        }
        for bond in &self.bonds {
            let stereo = match (bond.order, bond.stereo) {
                (1, BondStereo::SolidWedge) => 1,
                (1, BondStereo::Wavy) => 4,
                (1, BondStereo::HashedWedge) => 6,
                (2, BondStereo::Wavy) => 3,
                _ => 0,
            };
            let _ = writeln!(
                out,
                "{:>3}{:>3}{:>3}{:>3}  0  0  0",
                bond.begin, bond.end, bond.order, stereo
            );
        }
        self.write_property_lines(out, "CHG", |a| i32::from(a.charge));
        self.write_property_lines(out, "ISO", |a| a.mass.map_or(0, i32::from));
        self.write_property_lines(out, "RAD", |a| i32::from(a.radical));
        out.push_str("M  END\n");
        Ok(())
    }

    /// Writes `M  <tag>` lines (at most eight `atom value` pairs each) for non-zero values.
    fn write_property_lines(&self, out: &mut String, tag: &str, value: impl Fn(&CtAtom) -> i32) {
        let entries: Vec<(usize, i32)> = self
            .atoms
            .iter()
            .enumerate()
            .map(|(i, a)| (i + 1, value(a)))
            .filter(|&(_, v)| v != 0)
            .collect();
        for chunk in entries.chunks(8) {
            let _ = write!(out, "M  {tag}{:>3}", chunk.len());
            for (atom, v) in chunk {
                let _ = write!(out, " {atom:>3} {v:>3}");
            }
            out.push('\n');
        }
    }

    fn write_v3000(&self, out: &mut String, title: &str) {
        write_ctfile_header(out, title);
        out.push_str("  0  0  0     0  0            999 V3000\n");
        out.push_str("M  V30 BEGIN CTAB\n");
        let _ = writeln!(out, "M  V30 COUNTS {} {} 0 0 0", self.atoms.len(), self.bonds.len());
        out.push_str("M  V30 BEGIN ATOM\n");
        for (i, atom) in self.atoms.iter().enumerate() {
            let _ = write!(
                out,
                "M  V30 {} {} {} {} 0 0",
                i + 1,
                atom.symbol,
                fixed4(atom.x),
                fixed4(atom.y)
            );
            if atom.charge != 0 {
                let _ = write!(out, " CHG={}", atom.charge);
            }
            if atom.radical != 0 {
                let _ = write!(out, " RAD={}", atom.radical);
            }
            if let Some(mass) = atom.mass {
                let _ = write!(out, " MASS={mass}");
            }
            out.push('\n');
        }
        out.push_str("M  V30 END ATOM\n");
        if !self.bonds.is_empty() {
            out.push_str("M  V30 BEGIN BOND\n");
            for (i, bond) in self.bonds.iter().enumerate() {
                let _ = write!(
                    out,
                    "M  V30 {} {} {} {}",
                    i + 1,
                    bond.order,
                    bond.begin,
                    bond.end
                );
                match (bond.order, bond.stereo) {
                    (1, BondStereo::SolidWedge) => out.push_str(" CFG=1"),
                    (1 | 2, BondStereo::Wavy) => out.push_str(" CFG=2"),
                    (1, BondStereo::HashedWedge) => out.push_str(" CFG=3"),
                    _ => {}
                }
                out.push('\n');
            }
            out.push_str("M  V30 END BOND\n");
        }
        out.push_str("M  V30 END CTAB\nM  END\n");
    }
}

/// Title, program stamp (`2D` in the dimensionality columns), and an empty comment line.
fn write_ctfile_header(out: &mut String, title: &str) {
    out.push_str(title);
    out.push_str("\n  BondSmit          2D\n\n");
}

/// Four-decimal coordinate without a negative zero.
fn fixed4(value: f64) -> String {
    let s = format!("{value:.4}");
    if s == "-0.0000" { "0.0000".to_owned() } else { s }
}

/// Exports a CTfile V2000 molblock with coordinates scaled so that 14.4 pt equals 1.5 Å.
///
/// Superatoms are expanded to their stored structure. Generic placeholders are written as `*`.
/// Hydrogen counts and custom labels are omitted, so a labelled atom is written as its element.
/// Aromatic rings with a hydrogen-bearing heteroatom (pyrrole, indole) are written with
/// alternating single and double bonds, because the aromatic bond type would lose that hydrogen.
/// Bold, dashed, and undercut bond styles have no CTfile code and become plain bonds.
///
/// # Errors
/// Returns [`ExportError::TooLargeForV2000`] beyond 999 atoms or bonds, and other
/// [`ExportError`] variants for invalid scenes or chemistry that CTfiles cannot represent.
pub fn export_mol_v2000(scene: &SceneGraph) -> Result<String, ExportError> {
    let mut out = String::new();
    Ctab::build(scene)?.write_v2000(&mut out, "")?;
    Ok(out)
}

/// Exports a CTfile V3000 molblock; see [`export_mol_v2000`] for scaling and superatom handling.
///
/// # Errors
/// Returns [`ExportError`] for invalid scenes or chemistry that CTfiles cannot represent.
pub fn export_mol_v3000(scene: &SceneGraph) -> Result<String, ExportError> {
    let mut out = String::new();
    Ctab::build(scene)?.write_v3000(&mut out, "");
    Ok(out)
}

/// One [`export_sdf`] record: the structure, its name, and `(key, value)` data fields.
pub type SdfRecord<'a> = (&'a SceneGraph, &'a str, &'a [(String, String)]);

/// Exports `(scene, name, properties)` records as a multi-record SDF.
///
/// Each record uses V2000 when it fits and V3000 otherwise. The name becomes the molblock title;
/// names that do not fit the title line are additionally written as a `NAME` property unless the
/// caller supplies one (importers prefer `NAME` over the title). Blank lines inside a property
/// value are removed because they terminate the value.
///
/// # Errors
/// Returns [`ExportError::NoRecords`] for an empty slice, [`ExportError::InvalidSdfField`] when a
/// key or value would corrupt the record structure, and the molblock errors otherwise.
pub fn export_sdf(records: &[SdfRecord<'_>]) -> Result<String, ExportError> {
    if records.is_empty() {
        return Err(ExportError::NoRecords);
    }
    let mut out = String::new();
    for &(scene, name, properties) in records {
        let full_name = name
            .chars()
            .map(|c| if c.is_control() { ' ' } else { c })
            .collect::<String>();
        let full_name = full_name.trim();
        reject_record_separator(full_name)?;
        let mut title: String = full_name.chars().take(MAX_CTFILE_TITLE_CHARS).collect();
        if title.trim_end() == "M  END" {
            title.clear();
        }

        let table = Ctab::build(scene)?;
        if table.fits_v2000() {
            table.write_v2000(&mut out, &title)?;
        } else {
            table.write_v3000(&mut out, &title);
        }

        let has_name = properties.iter().any(|(k, _)| k.trim().eq_ignore_ascii_case("NAME"));
        if title != full_name && !has_name {
            write_sdf_property(&mut out, "NAME", full_name)?;
        }
        for (key, value) in properties {
            write_sdf_property(&mut out, key, value)?;
        }
        out.push_str("$$$$\n");
    }
    Ok(out)
}

fn write_sdf_property(out: &mut String, key: &str, value: &str) -> Result<(), ExportError> {
    let key = key.trim();
    if key.is_empty() || key.contains(|c: char| c == '<' || c == '>' || c.is_control()) {
        return Err(ExportError::InvalidSdfField(format!(
            "property key {key:?} must be non-empty and free of `<`, `>`, and control characters"
        )));
    }
    let _ = writeln!(out, "> <{key}>");
    for line in value.split(['\n', '\r']).filter(|l| !l.trim().is_empty()) {
        reject_record_separator(line)?;
        // `> 99 %` is an ordinary value, but `> <KEY>` would start a new data field.
        let tag = line.trim_start().strip_prefix('>').and_then(|l| l.split_once('<'));
        if tag.is_some_and(|(_, rest)| rest.contains('>')) {
            return Err(ExportError::InvalidSdfField(format!(
                "value line {line:?} would be read as a data header"
            )));
        }
        out.push_str(line);
        out.push('\n');
    }
    out.push('\n');
    Ok(())
}

fn reject_record_separator(line: &str) -> Result<(), ExportError> {
    if line.trim_start().starts_with("$$$$") {
        return Err(ExportError::InvalidSdfField(
            "names and values must not contain a line starting with `$$$$`".to_owned(),
        ));
    }
    Ok(())
}

//! Clean-room reader and writer for the binary CDX interchange format (`VjCD0100`).
//!
//! Implemented from the publicly published CDX binary specification (archived via the IUPAC
//! FAIRSpec project) and public open-source cheminformatics documentation (RDKit and OpenBabel).
//! No proprietary source code or reverse-engineered assets were used.
//!
//! # Wire format
//! - The document object starts inside the 28-byte preamble: 8-byte magic, `04 03 02 01`, ten
//!   zero bytes, then the document tag `0x8000` and its 4-byte id. Document content therefore
//!   always begins at byte 28. Some writers leave the last six bytes zero.
//! - Objects are `tag (bit 15 set) | u32 id | content | 0x0000`; properties are
//!   `tag | u16 length | data`, where a length of `0xFFFF` is followed by the real `u32` length.
//! - Coordinates are little-endian 16.16 fixed-point points with y pointing down. Points are
//!   stored y first, rectangles as top/left/bottom/right, and 3D points as x/y/z.
//! - Arrow objects use tag `0x8021` as documented in public open-source CDX documentation
//!   (OpenBabel / RDKit), while the published tag table also lists `0x8027`. Both are accepted
//!   on import; `0x8021` is emitted on export.
//!
//! # Round trips
//! [`export_cdx`] moves the drawing onto a page with positive coordinates and records the shift,
//! together with the few attributes the format lacks, in a user-defined property (a tag range the
//! format reserves for third parties). [`import_cdx`] uses it to restore the original scene;
//! files from other programs are scaled to the 14.4 pt bond length and centered on the origin.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};

use crate::export::{
    ColorTable, DEFAULT_COLOR_INDEX, ExportError, FACE_BOLD, FACE_FORMULA, FACE_ITALIC,
    FACE_SUBSCRIPT, FACE_SUPERSCRIPT, FONT_ID, FONT_NAME, LABEL_SIZE_PT, LabelSide, NodeKind,
    OuterBond, PageFrame, arc_geometry, arrow_label_boxes, atomic_number, bonded_atoms,
    bulge_from_sweep, check_exportable, chord_frame, connected_components,
    control_from_chord_frame, describe_node, effective_stereo, element_symbol, face_bits,
    internal_position, is_curved, label_anchor, outer_bonds_by_atom, superatoms_by_atom,
    sweep_from_bulge,
};
use crate::ids::{ArrowId, AtomId, BondId, SuperatomId, TextBoxId};
use crate::import::{
    DEFAULT_IMPORT_BOND_LENGTH_PT, ImportError, MAX_IMPORT_ARROWS, MAX_IMPORT_ATOMS,
    MAX_IMPORT_BONDS, MAX_IMPORT_TEXT_BOXES,
};
use crate::scene::{
    BondOrder, BondStereo, DEFAULT_STYLE_ID, DoubleBondOffset, Point2D, SceneAtom, SceneBond,
    SceneGraph, SuperatomGroup, SuperatomSubgraph,
};
use crate::scheme::{ArrowKind, RichRun, RichText, SchemeArrow, TextAlign, TextBox, TextScript};

/// Maximum input size accepted by [`import_cdx`] (`16 MiB`).
pub const MAX_CDX_BYTES: usize = 16 * 1024 * 1024;
/// Maximum object nesting depth accepted by [`import_cdx`].
pub const MAX_CDX_DEPTH: usize = 64;
/// Maximum combined number of objects and properties accepted by [`import_cdx`].
const MAX_CDX_ITEMS: usize = 1_000_000;
/// Largest [`Extension`] payload that is parsed. Longer data cannot come from [`export_cdx`].
const MAX_EXTENSION_BYTES: usize = 256 * 1024;

const MAGIC: &[u8; 8] = b"VjCD0100";
const PREAMBLE_LEN: usize = 28;
const FIXED_ONE: f64 = 65_536.0;
/// Declared length that announces a 32-bit extended length.
const EXTENDED_LEN: u16 = 0xFFFF;

const OBJ_DOCUMENT: u16 = 0x8000;
const OBJ_PAGE: u16 = 0x8001;
const OBJ_GROUP: u16 = 0x8002;
const OBJ_FRAGMENT: u16 = 0x8003;
const OBJ_NODE: u16 = 0x8004;
const OBJ_BOND: u16 = 0x8005;
const OBJ_TEXT: u16 = 0x8006;
const OBJ_GRAPHIC: u16 = 0x8007;
const OBJ_ALTERNATIVE_GROUP: u16 = 0x800A;
const OBJ_TABLE: u16 = 0x8016;
const OBJ_BRACKETED_GROUP: u16 = 0x8017;
const OBJ_ARROW: u16 = 0x8021;
/// Arrow tag listed in the published object table but not used by observed files.
const OBJ_ARROW_DOCUMENTED: u16 = 0x8027;

const PROP_CREATION_PROGRAM: u16 = 0x0003;
const PROP_SUPERSEDED_BY_DOCUMENTED: u16 = 0x0012;
const PROP_SUPERSEDED_BY: u16 = 0x0013;
const PROP_FONT_TABLE: u16 = 0x0100;
const PROP_POSITION: u16 = 0x0200;
const PROP_BOUNDING_BOX: u16 = 0x0204;
const PROP_HEAD_3D: u16 = 0x0207;
const PROP_TAIL_3D: u16 = 0x0208;
const PROP_CENTER_3D: u16 = 0x020D;
const PROP_MAJOR_AXIS_3D: u16 = 0x020E;
const PROP_MINOR_AXIS_3D: u16 = 0x020F;
const PROP_COLOR_TABLE: u16 = 0x0300;
const PROP_FOREGROUND_COLOR: u16 = 0x0301;
const PROP_NODE_TYPE: u16 = 0x0400;
const PROP_ELEMENT: u16 = 0x0402;
const PROP_ISOTOPE: u16 = 0x0420;
const PROP_CHARGE: u16 = 0x0421;
const PROP_RADICAL: u16 = 0x0422;
const PROP_NUM_HYDROGENS: u16 = 0x042B;
const PROP_BOND_ORDERING: u16 = 0x0431;
const PROP_GENERIC_NICKNAME: u16 = 0x0433;
const PROP_ATOM_CIP: u16 = 0x0437;
const PROP_CONNECTION_ORDER: u16 = 0x0505;
const PROP_BOND_ORDER: u16 = 0x0600;
const PROP_BOND_DISPLAY: u16 = 0x0601;
const PROP_DOUBLE_POSITION: u16 = 0x0603;
const PROP_BOND_BEGIN: u16 = 0x0604;
const PROP_BOND_END: u16 = 0x0605;
const PROP_BOND_CIP: u16 = 0x060A;
const PROP_TEXT: u16 = 0x0700;
const PROP_JUSTIFICATION: u16 = 0x0701;
/// UTF-8 variant of [`PROP_TEXT`] written by recent programs; same layout.
const PROP_TEXT_UTF8: u16 = 0x0709;
const PROP_BOND_SPACING: u16 = 0x0804;
const PROP_BOND_LENGTH: u16 = 0x0805;
const PROP_BOLD_WIDTH: u16 = 0x0806;
const PROP_LINE_WIDTH: u16 = 0x0807;
const PROP_MARGIN_WIDTH: u16 = 0x0808;
const PROP_HASH_SPACING: u16 = 0x0809;
const PROP_LABEL_STYLE: u16 = 0x080A;
const PROP_CAPTION_STYLE: u16 = 0x080B;
const PROP_GRAPHIC_TYPE: u16 = 0x0A00;
const PROP_ARROW_TYPE: u16 = 0x0A02;
const PROP_HEAD_SIZE: u16 = 0x0A20;
const PROP_ANGULAR_SIZE: u16 = 0x0A21;
const PROP_HEAD_TYPE: u16 = 0x0A2F;
const PROP_HEAD_CENTER_SIZE: u16 = 0x0A30;
const PROP_HEAD_WIDTH: u16 = 0x0A31;
const PROP_SHAFT_SPACING: u16 = 0x0A33;
const PROP_HEAD_STYLE: u16 = 0x0A35;
const PROP_TAIL_STYLE: u16 = 0x0A36;
const PROP_FILL_TYPE: u16 = 0x0A37;
/// User-defined property (bit 14 set) holding [`Extension`] data.
const PROP_EXTENSION: u16 = 0x4253;
const EXTENSION_PREFIX: &[u8] = b"BondSmith1:";

const NODE_ELEMENT: i64 = 1;
const NODE_NICKNAME: i64 = 4;
const NODE_FRAGMENT: i64 = 5;
const NODE_GENERIC: i64 = 7;
const NODE_EXTERNAL_POINT: i64 = 12;

const GRAPHIC_LINE: i64 = 1;
const GRAPHIC_ARC: i64 = 2;

const ARROW_HALF_HEAD: i64 = 1;
const ARROW_FULL_HEAD: i64 = 2;
const ARROW_RESONANCE: i64 = 4;
const ARROW_EQUILIBRIUM: i64 = 8;
const ARROW_HOLLOW: i64 = 16;
const ARROW_RETROSYNTHETIC: i64 = 32;

const HEAD_FULL: i64 = 2;
const HEAD_HALF_LEFT: i64 = 3;
const HEAD_HALF_RIGHT: i64 = 4;

const CHARSET_UTF8: u16 = 65_001;
const CHARSET_MAC_ROMAN: u16 = 10_000;

/// Data the format has no field for, stored as JSON in [`PROP_EXTENSION`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "t", rename_all = "snake_case")]
enum Extension {
    /// Scene coordinates of the page's top-left corner.
    Page { x: f64, y: f64 },
    /// Arrow attributes. `control` is expressed in the chord frame, so it stays correct when
    /// another program moves, rotates, or scales the arrow.
    Arrow {
        kind: ArrowKind,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        control: Option<(f64, f64)>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        fill_hex: Option<String>,
        #[serde(default)]
        above_offset_pt: f64,
        #[serde(default)]
        below_offset_pt: f64,
    },
    /// Marks a text object as the condition label of an arrow.
    ArrowLabel { arrow: u32, side: LabelSide },
    /// Text box background.
    Text {
        bg_fill_hex: Option<String>,
        padding_pt: f64,
    },
    /// Superatom presentation flags.
    Superatom { collapsed: bool, auto_rtl: bool },
}

// =================================================================================================
// Writer
// =================================================================================================

/// Append-only tag stream.
#[derive(Default)]
struct TagWriter {
    out: Vec<u8>,
}

impl TagWriter {
    fn begin(&mut self, tag: u16, id: u32) {
        self.out.extend_from_slice(&tag.to_le_bytes());
        self.out.extend_from_slice(&id.to_le_bytes());
    }

    fn end(&mut self) {
        self.out.extend_from_slice(&[0, 0]);
    }

    fn prop(&mut self, tag: u16, data: &[u8]) -> Result<(), ExportError> {
        self.out.extend_from_slice(&tag.to_le_bytes());
        match u16::try_from(data.len()) {
            Ok(len) if len != EXTENDED_LEN => self.out.extend_from_slice(&len.to_le_bytes()),
            _ => {
                let len = u32::try_from(data.len())
                    .map_err(|_| ExportError::UnsupportedFeature("a property above 4 GiB"))?;
                self.out.extend_from_slice(&EXTENDED_LEN.to_le_bytes());
                self.out.extend_from_slice(&len.to_le_bytes());
            }
        }
        self.out.extend_from_slice(data);
        Ok(())
    }

    fn u8(&mut self, tag: u16, value: u8) -> Result<(), ExportError> {
        self.prop(tag, &[value])
    }

    fn u16(&mut self, tag: u16, value: u16) -> Result<(), ExportError> {
        self.prop(tag, &value.to_le_bytes())
    }

    fn object_ids(&mut self, tag: u16, ids: impl Iterator<Item = u32>) -> Result<(), ExportError> {
        let data: Vec<u8> = ids.flat_map(u32::to_le_bytes).collect();
        self.prop(tag, &data)
    }

    /// Writes consecutive 16.16 fixed-point coordinates.
    fn coords(&mut self, tag: u16, values: &[f64]) -> Result<(), ExportError> {
        let mut data = Vec::with_capacity(values.len() * 4);
        for &value in values {
            data.extend_from_slice(&to_fixed(value)?.to_le_bytes());
        }
        self.prop(tag, &data)
    }

    fn extension(&mut self, ext: &Extension) -> Result<(), ExportError> {
        let json = serde_json::to_vec(ext)
            .map_err(|_| ExportError::UnsupportedFeature("unserializable extension data"))?;
        self.prop(PROP_EXTENSION, &[EXTENSION_PREFIX, &json].concat())
    }
}

fn to_fixed(value: f64) -> Result<i32, ExportError> {
    let scaled = (value * FIXED_ONE).round();
    if scaled.is_finite() && scaled >= f64::from(i32::MIN) && scaled <= f64::from(i32::MAX) {
        Ok(scaled as i32)
    } else {
        Err(ExportError::CoordinateOutOfRange)
    }
}

fn font_style(face: u16, size_pt: f64, color: u16) -> [u8; 8] {
    // Sizes are stored in twentieths of a point.
    let size = (size_pt * 20.0).round().clamp(1.0, f64::from(u16::MAX)) as u16;
    let mut out = [0; 8];
    for (slot, value) in out.as_chunks_mut::<2>().0.iter_mut().zip([FONT_ID, face, size, color]) {
        *slot = value.to_le_bytes();
    }
    out
}

/// One styled run handed to [`SceneWriter::styled_text`].
struct StyledRun<'a> {
    text: &'a str,
    face: u16,
    color: Option<&'a str>,
}

struct SceneWriter {
    tags: TagWriter,
    next_id: u32,
    frame: PageFrame,
    colors: ColorTable,
}

impl SceneWriter {
    /// Allocates `count` consecutive object ids and returns the first.
    fn reserve_ids(&mut self, count: usize) -> u32 {
        let first = self.next_id;
        self.next_id += count as u32;
        first
    }

    fn begin(&mut self, tag: u16) -> u32 {
        let id = self.reserve_ids(1);
        self.tags.begin(tag, id);
        id
    }

    fn position(&mut self, page: Point2D) -> Result<(), ExportError> {
        self.tags.coords(PROP_POSITION, &[page.y, page.x])
    }

    fn color(&mut self, hex: Option<&str>) -> Result<(), ExportError> {
        match self.colors.index_of(hex) {
            Some(index) => self.tags.u16(PROP_FOREGROUND_COLOR, index),
            None => Ok(()),
        }
    }

    /// Writes the string property: run count, `(start byte, font style)` per run, then the text.
    fn styled_text(&mut self, runs: &[StyledRun<'_>], size_pt: f64) -> Result<(), ExportError> {
        let too_long = |_| ExportError::UnsupportedFeature("text longer than 65535 bytes");
        let count = u16::try_from(runs.len()).map_err(too_long)?;
        let mut data = count.to_le_bytes().to_vec();
        let mut text = String::new();
        for run in runs {
            let start = u16::try_from(text.len()).map_err(too_long)?;
            let color = self.colors.index_of(run.color).unwrap_or(DEFAULT_COLOR_INDEX);
            data.extend_from_slice(&start.to_le_bytes());
            data.extend_from_slice(&font_style(run.face, size_pt, color));
            // Lines are separated by a carriage return.
            text.push_str(&run.text.replace("\r\n", "\r").replace('\n', "\r"));
        }
        data.extend_from_slice(text.as_bytes());
        self.tags.prop(PROP_TEXT, &data)?;
        if text.is_ascii() {
            Ok(())
        } else {
            self.tags.prop(PROP_TEXT_UTF8, &data)
        }
    }

    fn text_box(&mut self, tb: &TextBox, ext: Option<&Extension>) -> Result<(), ExportError> {
        if tb.content.is_empty() {
            return Ok(());
        }
        self.begin(OBJ_TEXT);
        self.position(self.frame.to_page(tb.pos))?;
        self.tags.u8(
            PROP_JUSTIFICATION,
            match tb.align {
                TextAlign::Left => 0,
                TextAlign::Center => 1,
                TextAlign::Right => 0xFF,
            },
        )?;
        let runs: Vec<StyledRun<'_>> = tb
            .content
            .runs
            .iter()
            .filter(|r| !r.text.is_empty())
            .map(|r| StyledRun {
                text: &r.text,
                face: face_bits(r.bold, r.italic, r.script),
                color: r.color.as_deref(),
            })
            .collect();
        self.styled_text(&runs, tb.font_size_pt)?;
        if let Some(ext) = ext {
            self.tags.extension(ext)?;
        }
        self.tags.end();
        Ok(())
    }

    fn node(
        &mut self,
        atom: &SceneAtom,
        position: Point2D,
        bonded: bool,
        superatom: Option<(&SuperatomGroup, &[OuterBond])>,
    ) -> Result<u32, ExportError> {
        let id = self.begin(OBJ_NODE);
        let mut spec = describe_node(atom, superatom.map(|(sup, _)| sup), bonded);
        let page = self.frame.to_page(position);
        self.position(page)?;
        let node_type = match spec.kind {
            NodeKind::Element => None,
            NodeKind::Nickname => Some(NODE_NICKNAME),
            NodeKind::Fragment => Some(NODE_FRAGMENT),
            NodeKind::Generic => Some(NODE_GENERIC),
        };
        if let Some(node_type) = node_type {
            self.tags.u16(PROP_NODE_TYPE, node_type as u16)?;
        }
        // Carbon is the default, but a labelled carbon must say so: readers take a bare label such as
        // `Ac` or `Pr` for an element symbol.
        if let Some(z) = spec.atomic_number.filter(|&z| z != 6 || spec.label.is_some()) {
            self.tags.u16(PROP_ELEMENT, u16::from(z))?;
        }
        if let Some(mass) = spec.isotope {
            let mass = i16::try_from(mass).map_err(|_| ExportError::ValueOutOfRange {
                atom: atom.id,
                field: "isotope mass",
                value: i64::from(mass),
            })?;
            self.tags.prop(PROP_ISOTOPE, &mass.to_le_bytes())?;
        }
        if atom.formal_charge != 0 {
            self.tags.prop(PROP_CHARGE, &atom.formal_charge.to_le_bytes())?;
        }
        match atom.radical_electrons {
            1 => self.tags.u8(PROP_RADICAL, 2)?,
            2 => self.tags.u8(PROP_RADICAL, 3)?,
            _ => {}
        }
        let hydrogens = u16::from(atom.implicit_h) + u16::from(atom.explicit_h);
        if spec.kind == NodeKind::Element && hydrogens > 0 {
            self.tags.u16(PROP_NUM_HYDROGENS, hydrogens)?;
        }
        let cip = match atom.cip.as_deref() {
            Some("R") => Some(2),
            Some("S") => Some(3),
            Some("r") => Some(4),
            Some("s") => Some(5),
            _ => None,
        };
        if let Some(code) = cip {
            self.tags.u8(PROP_ATOM_CIP, code)?;
        }
        self.color(atom.color.as_deref())?;

        // Label deuterium / tritium so readers show the symbol the author drew.
        if spec.label.is_none() && matches!(atom.element.trim(), "D" | "T") {
            spec.label = Some(atom.element.trim().to_owned());
        }
        if spec.kind == NodeKind::Generic
            && let Some(name) = &spec.label
        {
            self.tags
                .prop(PROP_GENERIC_NICKNAME, &[&[0, 0], name.as_bytes()].concat())?;
        }
        if let Some((sup, outer)) = superatom {
            if outer.len() > 1 {
                // Pairs each outer bond with the connection point at the same index of the nested
                // fragment's connection order.
                self.tags
                    .object_ids(PROP_BOND_ORDERING, outer.iter().map(|b| b.object_id))?;
            }
            if !sup.collapsed || !sup.auto_rtl {
                self.tags.extension(&Extension::Superatom {
                    collapsed: sup.collapsed,
                    auto_rtl: sup.auto_rtl,
                })?;
            }
            self.superatom_fragment(sup, position, outer)?;
        }
        if let Some(label) = &spec.label {
            self.begin(OBJ_TEXT);
            self.position(label_anchor(page))?;
            let run = StyledRun {
                text: label,
                face: FACE_FORMULA,
                color: atom.color.as_deref(),
            };
            self.styled_text(&[run], LABEL_SIZE_PT)?;
            self.tags.end();
        }
        self.tags.end();
        Ok(id)
    }

    /// Writes the structure of a superatom with one external connection point per outer bond.
    fn superatom_fragment(
        &mut self,
        sup: &SuperatomGroup,
        anchor: Point2D,
        outer: &[OuterBond],
    ) -> Result<(), ExportError> {
        self.begin(OBJ_FRAGMENT);
        // A group drawn unattached still gets one connection point.
        let points = outer.len().max(1);
        let first_point = self.reserve_ids(points);
        if points > 1 {
            self.tags
                .object_ids(PROP_CONNECTION_ORDER, (first_point..).take(points))?;
        }
        let sub = &sup.internal_subgraph;
        let mut bonded = bonded_atoms(&sub.bonds);
        bonded.insert(sub.internal_attachment_atom);
        let mut ids = BTreeMap::new();
        for atom in &sub.atoms {
            let position = internal_position(sup, anchor, atom);
            let id = self.node(atom, position, bonded.contains(&atom.id), None)?;
            ids.insert(atom.id, id);
        }
        for bond in &sub.bonds {
            let id = self.reserve_ids(1);
            self.bond(bond, id, ids[&bond.begin], ids[&bond.end])?;
        }
        let attachment = ids[&sub.internal_attachment_atom];
        for (i, point) in (first_point..).take(points).enumerate() {
            self.tags.begin(OBJ_NODE, point);
            let outside = Point2D::new(anchor.x - DEFAULT_IMPORT_BOND_LENGTH_PT, anchor.y);
            self.position(self.frame.to_page(outside))?;
            self.tags.u16(PROP_NODE_TYPE, NODE_EXTERNAL_POINT as u16)?;
            self.tags.end();
            let order = outer.get(i).map_or(BondOrder::Single, |b| b.order);
            let link = SceneBond::new(BondId(0), AtomId(0), AtomId(0), order);
            let id = self.reserve_ids(1);
            self.bond(&link, id, attachment, point)?;
        }
        self.tags.end();
        Ok(())
    }

    fn bond(&mut self, bond: &SceneBond, id: u32, begin: u32, end: u32) -> Result<(), ExportError> {
        self.tags.begin(OBJ_BOND, id);
        self.tags.prop(PROP_BOND_BEGIN, &begin.to_le_bytes())?;
        self.tags.prop(PROP_BOND_END, &end.to_le_bytes())?;
        let order: u16 = match bond.order {
            BondOrder::Single => 0x0001,
            BondOrder::Double => 0x0002,
            BondOrder::Triple => 0x0004,
            BondOrder::Quadruple => 0x0008,
            BondOrder::Aromatic => 0x0080,
        };
        if order != 1 {
            self.tags.u16(PROP_BOND_ORDER, order)?;
        }
        let display = match effective_stereo(bond) {
            BondStereo::None | BondStereo::FrontUndercut => 0,
            BondStereo::Dashed => 1,
            BondStereo::HashedWedge => 3,
            BondStereo::Bold => 5,
            BondStereo::SolidWedge => 6,
            BondStereo::Wavy => 8,
        };
        if display != 0 {
            self.tags.u16(PROP_BOND_DISPLAY, display)?;
        }
        // Values from 256 mean "positioned manually", so readers must not re-place the bar.
        match bond.double_bond_offset {
            DoubleBondOffset::Auto => {}
            DoubleBondOffset::Center => self.tags.u16(PROP_DOUBLE_POSITION, 256)?,
            DoubleBondOffset::Right => self.tags.u16(PROP_DOUBLE_POSITION, 257)?,
            DoubleBondOffset::Left => self.tags.u16(PROP_DOUBLE_POSITION, 258)?,
        }
        match bond.cip.as_deref() {
            Some("E") => self.tags.u8(PROP_BOND_CIP, 2)?,
            Some("Z") => self.tags.u8(PROP_BOND_CIP, 3)?,
            _ => {}
        }
        self.color(bond.color.as_deref())?;
        self.tags.end();
        Ok(())
    }

    fn arrow(&mut self, arrow: &SchemeArrow) -> Result<(), ExportError> {
        let (tail, head) = (self.frame.to_page(arrow.start), self.frame.to_page(arrow.end));
        let arc = is_curved(arrow.kind)
            .then(|| arc_geometry(arrow, self.frame))
            .flatten();
        let id;
        if let Some(arc) = arc {
            id = self.begin(OBJ_ARROW);
            self.tags.coords(
                PROP_BOUNDING_BOX,
                &[
                    tail.y.min(head.y),
                    tail.x.min(head.x),
                    tail.y.max(head.y),
                    tail.x.max(head.x),
                ],
            )?;
            let head_style = match arrow.kind {
                ArrowKind::CurvedFishhook if arc.sweep_deg < 0.0 => HEAD_HALF_LEFT,
                ArrowKind::CurvedFishhook => HEAD_HALF_RIGHT,
                _ => HEAD_FULL,
            };
            self.tags.u16(PROP_FILL_TYPE, 1)?;
            self.tags.u16(PROP_HEAD_TYPE, 1)?;
            self.tags.u16(PROP_HEAD_STYLE, head_style as u16)?;
            self.tags.u16(PROP_HEAD_SIZE, 1000)?;
            self.tags.u16(PROP_HEAD_CENTER_SIZE, 875)?;
            self.tags.u16(PROP_HEAD_WIDTH, 250)?;
            let tenths = (arc.sweep_deg * 10.0).round() as i16;
            self.tags.prop(PROP_ANGULAR_SIZE, &tenths.to_le_bytes())?;
            self.tags.coords(PROP_HEAD_3D, &[head.x, head.y, 0.0])?;
            self.tags.coords(PROP_TAIL_3D, &[tail.x, tail.y, 0.0])?;
            // Nearly straight arcs can have a center beyond the coordinate range; head, tail, and
            // sweep already define the arc, so the redundant ellipse axes are optional.
            let c = arc.center;
            let axes = [
                (PROP_CENTER_3D, [c.x, c.y, 0.0]),
                (PROP_MAJOR_AXIS_3D, [c.x + arc.radius, c.y, 0.0]),
                (PROP_MINOR_AXIS_3D, [c.x, c.y + arc.radius, 0.0]),
            ];
            if axes.iter().flat_map(|(_, p)| p).all(|&v| to_fixed(v).is_ok()) {
                for (tag, point) in axes {
                    self.tags.coords(tag, &point)?;
                }
            }
        } else {
            id = self.begin(OBJ_GRAPHIC);
            // Line graphics store the head point first and the tail point second.
            self.tags
                .coords(PROP_BOUNDING_BOX, &[head.y, head.x, tail.y, tail.x])?;
            self.tags.u16(PROP_GRAPHIC_TYPE, GRAPHIC_LINE as u16)?;
            self.tags
                .u16(PROP_ARROW_TYPE, straight_arrow_code(arrow.kind) as u16)?;
            self.tags.u16(PROP_HEAD_SIZE, 1000)?;
        }
        if let Some(width) = arrow.width_pt {
            self.tags.coords(PROP_LINE_WIDTH, &[width])?;
        }
        self.color(arrow.color.as_deref())?;
        self.tags.extension(&Extension::Arrow {
            kind: arrow.kind,
            control: arrow.control.and_then(|_| chord_frame(arrow)),
            fill_hex: arrow.fill_hex.clone(),
            above_offset_pt: arrow.above_offset_pt,
            below_offset_pt: arrow.below_offset_pt,
        })?;
        self.tags.end();
        for (side, label) in arrow_label_boxes(arrow) {
            self.text_box(&label, Some(&Extension::ArrowLabel { arrow: id, side }))?;
        }
        Ok(())
    }
}

const fn straight_arrow_code(kind: ArrowKind) -> i64 {
    match kind {
        ArrowKind::Equilibrium => ARROW_EQUILIBRIUM,
        ArrowKind::Resonance => ARROW_RESONANCE,
        ArrowKind::Retrosynthetic => ARROW_RETROSYNTHETIC,
        ArrowKind::BlockWide => ARROW_HOLLOW,
        ArrowKind::Straight
        | ArrowKind::CurvedMechanism
        | ArrowKind::CurvedByproduct
        | ArrowKind::CurvedFishhook => ARROW_FULL_HEAD,
    }
}

/// Exports a scene as a binary CDX document that [`import_cdx`] reads back.
///
/// Atoms, bonds, stereo display, superatoms, arrows with their condition labels, rich text, and
/// colors are preserved; coordinates are exact to 1/65536 pt and font sizes to 1/20 pt. Atoms and
/// bonds are renumbered and grouped by connected molecule.
///
/// A few details are normalized: explicit and implicit hydrogens are stored as one total, the
/// `bold` and `dashed_highlight` flags become the bond's stereo display, colors are written as
/// opaque `#rrggbb` with black as the default, and a charged label that only repeats the element
/// and its hydrogens is dropped.
///
/// Callout shapes, stamps, ring fills, atom badges, radical lobes, atom numbers, front undercuts,
/// and style overrides have no counterpart in the format and are omitted.
///
/// # Errors
/// Returns [`ExportError`] when the scene is invalid or contains chemistry the format output
/// cannot represent.
pub fn export_cdx(scene: &SceneGraph) -> Result<Vec<u8>, ExportError> {
    check_exportable(scene)?;
    let mut w = SceneWriter {
        tags: TagWriter::default(),
        next_id: 1,
        frame: PageFrame::for_scene(scene),
        colors: ColorTable::new(),
    };

    w.begin(OBJ_PAGE);
    let frame = w.frame;
    w.tags
        .coords(PROP_BOUNDING_BOX, &[0.0, 0.0, frame.height, frame.width])?;
    w.tags.extension(&Extension::Page {
        x: frame.origin.x,
        y: frame.origin.y,
    })?;

    let superatoms = superatoms_by_atom(scene);
    let first_bond = w.reserve_ids(scene.bonds.len());
    let outer = outer_bonds_by_atom(&scene.bonds, first_bond);
    for component in connected_components(&scene.atoms, &scene.bonds) {
        w.begin(OBJ_FRAGMENT);
        let mut ids = BTreeMap::new();
        for &i in &component.atoms {
            let atom = &scene.atoms[i];
            let bonds = outer.get(&atom.id).map_or(&[][..], Vec::as_slice);
            let sup = superatoms.get(&atom.id).map(|&sup| (sup, bonds));
            ids.insert(atom.id, w.node(atom, atom.position, !bonds.is_empty(), sup)?);
        }
        for &i in &component.bonds {
            let bond = &scene.bonds[i];
            w.bond(bond, first_bond + i as u32, ids[&bond.begin], ids[&bond.end])?;
        }
        w.tags.end();
    }
    for arrow in &scene.arrows {
        w.arrow(arrow)?;
    }
    for tb in &scene.text_boxes {
        let ext = (tb.bg_fill_hex.is_some() || tb.padding_pt != 0.0).then(|| Extension::Text {
            bg_fill_hex: tb.bg_fill_hex.clone(),
            padding_pt: tb.padding_pt,
        });
        w.text_box(tb, ext.as_ref())?;
    }
    w.tags.end();

    let mut doc = TagWriter {
        out: Vec::with_capacity(w.tags.out.len() + 256),
    };
    doc.out.extend_from_slice(MAGIC);
    doc.out.extend_from_slice(&[4, 3, 2, 1]);
    doc.out.extend_from_slice(&[0; 10]);
    doc.begin(OBJ_DOCUMENT, 0);
    debug_assert_eq!(doc.out.len(), PREAMBLE_LEN);

    doc.prop(PROP_CREATION_PROGRAM, b"\0\0BondSmith")?;
    let font_name_len = FONT_NAME.len() as u16;
    let font_header: Vec<u8> = [1, 1, FONT_ID, CHARSET_UTF8, font_name_len]
        .iter()
        .flat_map(|v| v.to_le_bytes())
        .collect();
    doc.prop(PROP_FONT_TABLE, &[&font_header, FONT_NAME.as_bytes()].concat())?;
    let color_count = u16::try_from(w.colors.entries.len())
        .map_err(|_| ExportError::UnsupportedFeature("more than 65535 distinct colors"))?;
    let mut colors = color_count.to_le_bytes().to_vec();
    for channel in w.colors.entries.iter().flatten() {
        colors.extend_from_slice(&(u16::from(*channel) * 257).to_le_bytes());
    }
    doc.prop(PROP_COLOR_TABLE, &colors)?;
    // Spacing is a percentage of the bond length in tenths of a percent.
    doc.u16(PROP_BOND_SPACING, 180)?;
    doc.coords(PROP_BOND_LENGTH, &[DEFAULT_IMPORT_BOND_LENGTH_PT])?;
    doc.coords(PROP_BOLD_WIDTH, &[2.0])?;
    doc.coords(PROP_LINE_WIDTH, &[0.6])?;
    doc.coords(PROP_MARGIN_WIDTH, &[1.6])?;
    doc.coords(PROP_HASH_SPACING, &[2.5])?;
    let label_style = font_style(FACE_FORMULA, LABEL_SIZE_PT, DEFAULT_COLOR_INDEX);
    doc.prop(PROP_LABEL_STYLE, &label_style)?;
    let caption_style = font_style(0, LABEL_SIZE_PT, DEFAULT_COLOR_INDEX);
    doc.prop(PROP_CAPTION_STYLE, &caption_style)?;

    doc.out.extend_from_slice(&w.tags.out);
    doc.end();
    // End-of-file marker following the closed document object.
    doc.end();
    Ok(doc.out)
}

// =================================================================================================
// Tag-stream parser
// =================================================================================================

fn invalid(detail: impl Into<String>) -> ImportError {
    ImportError::InvalidFormat(detail.into())
}

fn limit(detail: impl Into<String>) -> ImportError {
    ImportError::ResourceLimitExceeded(detail.into())
}

/// Parsed object borrowing its property payloads from the input.
#[derive(Debug)]
struct Object<'a> {
    tag: u16,
    id: u32,
    props: Vec<(u16, &'a [u8])>,
    children: Vec<Object<'a>>,
}

impl<'a> Object<'a> {
    const fn new(tag: u16, id: u32) -> Self {
        Self {
            tag,
            id,
            props: Vec::new(),
            children: Vec::new(),
        }
    }

    fn prop(&self, tag: u16) -> Option<&'a [u8]> {
        self.props.iter().find(|(t, _)| *t == tag).map(|(_, data)| *data)
    }

    fn malformed(&self, tag: u16) -> ImportError {
        invalid(format!(
            "malformed property 0x{tag:04X} on object 0x{:04X} (id {})",
            self.tag, self.id
        ))
    }

    /// Signed integer of any stored width. The format asks readers to trust the actual size.
    fn int(&self, tag: u16) -> Result<Option<i64>, ImportError> {
        let Some(data) = self.prop(tag) else {
            return Ok(None);
        };
        Ok(Some(match *data {
            [a] => i64::from(a as i8),
            [a, b] => i64::from(i16::from_le_bytes([a, b])),
            [a, b, c, d] => i64::from(i32::from_le_bytes([a, b, c, d])),
            _ => return Err(self.malformed(tag)),
        }))
    }

    fn object_ref(&self, tag: u16) -> Result<Option<u32>, ImportError> {
        self.prop(tag)
            .map(|data| match *data {
                [a, b, c, d] => Ok(u32::from_le_bytes([a, b, c, d])),
                [a, b] => Ok(u32::from(u16::from_le_bytes([a, b]))),
                _ => Err(self.malformed(tag)),
            })
            .transpose()
    }

    /// `N` consecutive fixed-point coordinates in points.
    fn coords<const N: usize>(&self, tag: u16) -> Result<Option<[f64; N]>, ImportError> {
        let Some(data) = self.prop(tag) else {
            return Ok(None);
        };
        if data.len() != 4 * N {
            return Err(self.malformed(tag));
        }
        let mut out = [0.0; N];
        for (slot, bytes) in out.iter_mut().zip(data.as_chunks::<4>().0) {
            *slot = f64::from(i32::from_le_bytes(*bytes)) / FIXED_ONE;
        }
        Ok(Some(out))
    }

    /// 2D position converted to y-up coordinates.
    fn position(&self) -> Result<Option<Point2D>, ImportError> {
        Ok(self.coords(PROP_POSITION)?.map(|[y, x]| Point2D::new(x, -y)))
    }

    /// Projection of a 3D point (stored x, y, z) converted to y-up coordinates.
    fn point_3d(&self, tag: u16) -> Result<Option<Point2D>, ImportError> {
        Ok(self.coords(tag)?.map(|[x, y, _z]| Point2D::new(x, -y)))
    }

    /// BondSmith extension data; foreign or damaged payloads under the same tag are ignored.
    fn extension(&self) -> Option<Extension> {
        let json = self.prop(PROP_EXTENSION)?.strip_prefix(EXTENSION_PREFIX)?;
        if json.len() > MAX_EXTENSION_BYTES {
            return None;
        }
        serde_json::from_slice(json).ok()
    }

    fn child(&self, tag: u16) -> Option<&Object<'a>> {
        self.children.iter().find(|c| c.tag == tag)
    }
}

struct Cursor<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl<'a> Cursor<'a> {
    fn take(&mut self, len: usize) -> Result<&'a [u8], ImportError> {
        let end = self.pos.checked_add(len).filter(|&e| e <= self.bytes.len());
        let end = end.ok_or_else(|| {
            invalid(format!(
                "unexpected end of data at byte {} ({len} bytes requested)",
                self.pos
            ))
        })?;
        let out = &self.bytes[self.pos..end];
        self.pos = end;
        Ok(out)
    }

    fn u16(&mut self) -> Result<u16, ImportError> {
        self.take(2).map(|b| u16::from_le_bytes([b[0], b[1]]))
    }

    fn u32(&mut self) -> Result<u32, ImportError> {
        self.take(4).map(|b| u32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    }

    const fn at_end(&self) -> bool {
        self.pos >= self.bytes.len()
    }
}

/// Parses the whole tag stream into the document object without recursion.
fn parse_document(bytes: &[u8]) -> Result<Object<'_>, ImportError> {
    let mut cursor = Cursor {
        bytes,
        pos: PREAMBLE_LEN,
    };
    let mut current = Object::new(OBJ_DOCUMENT, 0);
    let mut open: Vec<Object<'_>> = Vec::new();
    let mut items = 0usize;
    loop {
        // Writers that spell out the document object after an all-zero preamble may omit the
        // final end marker of the implicit outer document.
        if cursor.at_end()
            && open.is_empty()
            && current.children.iter().any(|c| c.tag == OBJ_DOCUMENT)
        {
            return Ok(current);
        }
        let tag = cursor.u16()?;
        if tag == 0 {
            match open.pop() {
                Some(mut parent) => {
                    parent.children.push(current);
                    current = parent;
                    continue;
                }
                None => return Ok(current),
            }
        }
        items += 1;
        if items > MAX_CDX_ITEMS {
            return Err(limit(format!("more than {MAX_CDX_ITEMS} objects and properties")));
        }
        if tag & 0x8000 != 0 {
            if open.len() + 1 >= MAX_CDX_DEPTH {
                return Err(limit(format!("object nesting exceeds {MAX_CDX_DEPTH}")));
            }
            let child = Object::new(tag, cursor.u32()?);
            open.push(std::mem::replace(&mut current, child));
        } else {
            let len = match cursor.u16()? {
                EXTENDED_LEN => cursor.u32()? as usize,
                len => usize::from(len),
            };
            current.props.push((tag, cursor.take(len)?));
        }
    }
}

// =================================================================================================
// Scene builder
// =================================================================================================

/// Reads a binary CDX document into a validated [`SceneGraph`].
///
/// Files written by [`export_cdx`] are restored at their original position. Drawings from other
/// programs are scaled so that the median bond length is 14.4 pt and centered on the origin.
///
/// Abbreviated groups become superatoms. Linkers that attach through several of their atoms do
/// not fit that model and are kept as `*` atoms with their label.
///
/// # Errors
/// Returns [`ImportError`] for malformed, truncated, or oversized input, and for structures that
/// fail scene validation. No input causes a panic.
pub fn import_cdx(bytes: &[u8]) -> Result<SceneGraph, ImportError> {
    if bytes.is_empty() {
        return Err(ImportError::EmptyInput);
    }
    if bytes.len() > MAX_CDX_BYTES {
        return Err(limit(format!(
            "input size {} exceeds {MAX_CDX_BYTES} bytes",
            bytes.len()
        )));
    }
    if !bytes.starts_with(MAGIC) {
        return Err(invalid("missing `VjCD0100` CDX signature"));
    }
    if bytes.len() < PREAMBLE_LEN {
        return Err(invalid("truncated CDX header"));
    }
    let document = parse_document(bytes)?;

    let mut reader = SceneReader::new(&document)?;
    reader.collect_atoms(&document)?;
    reader.collect_supersessions(&document)?;
    let mut next_fragment = 0;
    reader.collect_rest(&document, None, &mut next_fragment)?;
    reader.finish()
}

struct SceneReader {
    scene: SceneGraph,
    /// Node ids of each fragment, in traversal order. Ids only need to be unique per container.
    fragment_nodes: Vec<BTreeMap<u32, AtomId>>,
    /// First node carrying each id anywhere in the document.
    all_nodes: BTreeMap<u32, AtomId>,
    bond_pairs: BTreeSet<(AtomId, AtomId)>,
    arrow_objects: BTreeSet<u32>,
    /// Arrow type of the legacy graphic replaced by each arrow object.
    superseded_types: BTreeMap<u32, i64>,
    arrow_index: BTreeMap<u32, usize>,
    pending_labels: Vec<(u32, LabelSide, TextBox)>,
    fonts: Fonts,
    colors: Vec<[u8; 3]>,
    page_origin: Option<Point2D>,
}

/// Chemical content of a node object, independent of where it is stored.
struct NodeData {
    atom: SceneAtom,
    has_position: bool,
    label: Option<String>,
}

impl SceneReader {
    fn new(document: &Object<'_>) -> Result<Self, ImportError> {
        // The tables live on the document, which may be nested once; see `parse_document`.
        let inner = document.child(OBJ_DOCUMENT);
        let table = |tag| document.prop(tag).or_else(|| inner.and_then(|d| d.prop(tag)));
        Ok(Self {
            scene: SceneGraph::new(DEFAULT_STYLE_ID),
            fragment_nodes: Vec::new(),
            all_nodes: BTreeMap::new(),
            bond_pairs: BTreeSet::new(),
            arrow_objects: BTreeSet::new(),
            superseded_types: BTreeMap::new(),
            arrow_index: BTreeMap::new(),
            pending_labels: Vec::new(),
            fonts: table(PROP_FONT_TABLE).map_or_else(|| Ok(Fonts::default()), Fonts::parse)?,
            colors: table(PROP_COLOR_TABLE).map_or_else(|| Ok(Vec::new()), parse_color_table)?,
            page_origin: None,
        })
    }

    fn color(&self, obj: &Object<'_>) -> Result<Option<String>, ImportError> {
        Ok(obj
            .int(PROP_FOREGROUND_COLOR)?
            .and_then(|index| self.color_hex(index)))
    }

    /// Hex color for a palette index; `None` for the default color, black, and unknown entries.
    fn color_hex(&self, index: i64) -> Option<String> {
        let slot = usize::try_from(index).ok()?.checked_sub(2)?;
        let [r, g, b] = *self.colors.get(slot)?;
        (index != i64::from(DEFAULT_COLOR_INDEX) && [r, g, b] != [0, 0, 0])
            .then(|| format!("#{r:02x}{g:02x}{b:02x}"))
    }

    // --- Pass 1: atoms ---------------------------------------------------------------------------

    fn collect_atoms(&mut self, container: &Object<'_>) -> Result<(), ImportError> {
        let fragment = (container.tag == OBJ_FRAGMENT).then(|| {
            self.fragment_nodes.push(BTreeMap::new());
            self.fragment_nodes.len() - 1
        });
        for child in &container.children {
            if child.tag == OBJ_NODE {
                self.import_atom(child, fragment)?;
            } else if is_container(child.tag) {
                self.collect_atoms(child)?;
            }
        }
        Ok(())
    }

    fn import_atom(&mut self, obj: &Object<'_>, fragment: Option<usize>) -> Result<(), ImportError> {
        if self.scene.atoms.len() >= MAX_IMPORT_ATOMS {
            return Err(limit(format!("atom count exceeds {MAX_IMPORT_ATOMS}")));
        }
        let id = AtomId(self.scene.atoms.len() as u64 + 1);
        let mut node = self.read_node(obj, id)?;
        if !node.has_position {
            return Err(invalid(format!("node {} has no 2D position", obj.id)));
        }

        // Id 0 means "unassigned": such nodes are valid but cannot be referenced.
        if obj.id != 0 {
            if let Some(slot) = fragment
                && self.fragment_nodes[slot].insert(obj.id, id).is_some()
            {
                return Err(invalid(format!("duplicate node id {}", obj.id)));
            }
            self.all_nodes.entry(obj.id).or_insert(id);
        }

        if let (Some(frag), Some(formula)) = (obj.child(OBJ_FRAGMENT), node.label.take())
            && let Some(internal_subgraph) = self.read_subgraph(frag, node.atom.position)?
        {
            node.atom.element = "*".to_owned();
            node.atom.label_override = None;
            let (collapsed, auto_rtl) = match obj.extension() {
                Some(Extension::Superatom { collapsed, auto_rtl }) => (collapsed, auto_rtl),
                _ => (true, true),
            };
            self.scene.superatoms.push(SuperatomGroup {
                id: SuperatomId(self.scene.superatoms.len() as u64 + 1),
                attachment_atom: id,
                display_formula: formula,
                collapsed,
                auto_rtl,
                internal_subgraph,
            });
        }
        self.scene.atoms.push(node.atom);
        Ok(())
    }

    fn read_node(&self, obj: &Object<'_>, id: AtomId) -> Result<NodeData, ImportError> {
        let label_obj = obj.child(OBJ_TEXT);
        let mut label = match label_obj {
            Some(text) => {
                let plain = self.rich_text(text)?.0.plain_text();
                Some(plain.trim().to_owned()).filter(|l| !l.is_empty())
            }
            None => None,
        };
        let mut position = obj.position()?;
        if position.is_none()
            && let Some(text) = label_obj
        {
            position = text.position()?;
        }

        let node_type = obj.int(PROP_NODE_TYPE)?;
        if label.is_none() && node_type == Some(NODE_GENERIC) {
            label = obj
                .prop(PROP_GENERIC_NICKNAME)
                .map(|data| self.fonts.decode_plain(data))
                .transpose()?
                .filter(|l| !l.is_empty());
        }
        let isotope = match obj.int(PROP_ISOTOPE)? {
            None | Some(0) => None,
            Some(mass) => Some(
                u16::try_from(mass)
                    .map_err(|_| invalid(format!("invalid isotope mass {mass} on node {}", obj.id)))?,
            ),
        };
        let element = match obj.int(PROP_ELEMENT)? {
            Some(z) => Some(element_symbol(z).ok_or_else(|| {
                invalid(format!("unknown atomic number {z} on node {}", obj.id))
            })?),
            None => None,
        };

        let has_structure = obj.child(OBJ_FRAGMENT).is_some();
        let p = position.unwrap_or_default();
        let mut atom = SceneAtom::new(id, "C", p.x, p.y);
        atom.isotope = isotope;
        atom.formal_charge = read_charge(obj)?;
        match element {
            Some(symbol) => {
                atom.element = symbol.to_owned();
                match (symbol, isotope, label.as_deref()) {
                    ("H", Some(2), Some("D")) | ("H", Some(3), Some("T")) => {
                        atom.element = label.clone().unwrap_or_default();
                        atom.isotope = None;
                    }
                    _ => atom.label_override.clone_from(&label),
                }
            }
            None => {
                let (symbol, label_override) =
                    classify_unspecified(node_type, has_structure, label.as_deref());
                atom.element = symbol;
                atom.label_override = label_override;
            }
        }
        if let Some(count) = obj.int(PROP_NUM_HYDROGENS)? {
            atom.implicit_h = u8::try_from(count)
                .map_err(|_| invalid(format!("invalid hydrogen count {count} on node {}", obj.id)))?;
        }
        if atom.formal_charge != 0
            && let Some(text) = atom.label_override.take()
        {
            let keep_base = element.is_some() || atom.element == "*";
            normalize_charged_label(&mut atom, &text, keep_base, obj.prop(PROP_NUM_HYDROGENS).is_some());
        }
        atom.radical_electrons = match obj.int(PROP_RADICAL)? {
            Some(2) => 1,
            Some(1 | 3) => 2,
            _ => 0,
        };
        atom.cip = match obj.int(PROP_ATOM_CIP)? {
            Some(2) => Some("R".to_owned()),
            Some(3) => Some("S".to_owned()),
            Some(4) => Some("r".to_owned()),
            Some(5) => Some("s".to_owned()),
            _ => None,
        };
        atom.color = self.color(obj)?;
        Ok(NodeData {
            atom,
            has_position: position.is_some(),
            label,
        })
    }

    /// Reads the structure behind a named group. Internal coordinates are stored relative to the
    /// attachment atom, matching the superatoms created inside BondSmith.
    ///
    /// Returns `None` for linkers (`OCH2`, `CONH`, peptide residues) that connect to the outside
    /// through different atoms. A [`SuperatomSubgraph`] has a single attachment, so keeping such a
    /// structure would silently describe another molecule; the caller keeps the label instead.
    fn read_subgraph(
        &self,
        frag: &Object<'_>,
        anchor: Point2D,
    ) -> Result<Option<SuperatomSubgraph>, ImportError> {
        let mut atoms = Vec::new();
        let mut ids: BTreeMap<u32, AtomId> = BTreeMap::new();
        let mut external: BTreeSet<u32> = BTreeSet::new();
        for child in frag.children.iter().filter(|c| c.tag == OBJ_NODE) {
            if child.int(PROP_NODE_TYPE)? == Some(NODE_EXTERNAL_POINT) {
                external.insert(child.id);
                continue;
            }
            let id = AtomId(atoms.len() as u64 + 1);
            let mut node = self.read_node(child, id)?;
            node.atom.position = if node.has_position {
                Point2D::new(
                    node.atom.position.x - anchor.x,
                    node.atom.position.y - anchor.y,
                )
            } else {
                Point2D::default()
            };
            if child.id != 0 && ids.insert(child.id, id).is_some() {
                return Err(invalid(format!("duplicate node id {}", child.id)));
            }
            atoms.push(node.atom);
        }
        if atoms.is_empty() {
            atoms.push(SceneAtom::new(AtomId(1), "*", 0.0, 0.0));
        }

        let mut bonds: Vec<SceneBond> = Vec::new();
        let mut pairs = BTreeSet::new();
        let mut attachments = BTreeSet::new();
        for child in frag.children.iter().filter(|c| c.tag == OBJ_BOND) {
            let (begin, end) = bond_endpoints(child)?;
            match (external.contains(&begin), external.contains(&end)) {
                (true, true) => continue,
                (true, false) => attachments.extend(ids.get(&end)),
                (false, true) => attachments.extend(ids.get(&begin)),
                (false, false) => {
                    let (Some(&a), Some(&b)) = (ids.get(&begin), ids.get(&end)) else {
                        return Err(invalid(format!(
                            "bond {} references an unknown node",
                            child.id
                        )));
                    };
                    let id = BondId(bonds.len() as u64 + 1);
                    bonds.push(self.read_bond(child, id, a, b, &mut pairs)?);
                }
            }
        }
        if attachments.len() > 1 {
            return Ok(None);
        }
        Ok(Some(SuperatomSubgraph {
            internal_attachment_atom: attachments.first().copied().unwrap_or(atoms[0].id),
            atoms,
            bonds,
        }))
    }

    // --- Pass 2: bonds, arrows, and text ---------------------------------------------------------

    /// Records which legacy graphics are duplicated by a full arrow object.
    fn collect_supersessions(&mut self, container: &Object<'_>) -> Result<(), ImportError> {
        for child in &container.children {
            match child.tag {
                OBJ_ARROW | OBJ_ARROW_DOCUMENTED => {
                    self.arrow_objects.insert(child.id);
                }
                OBJ_GRAPHIC => {
                    if let Some(target) = superseded_by(child)? {
                        let code = child.int(PROP_ARROW_TYPE)?.unwrap_or(0);
                        self.superseded_types.insert(target, code);
                    }
                }
                tag if is_container(tag) => self.collect_supersessions(child)?,
                _ => {}
            }
        }
        Ok(())
    }

    /// `next_fragment` replays the fragment numbering of [`Self::collect_atoms`].
    fn collect_rest(
        &mut self,
        container: &Object<'_>,
        enclosing: Option<usize>,
        next_fragment: &mut usize,
    ) -> Result<(), ImportError> {
        let fragment = if container.tag == OBJ_FRAGMENT {
            *next_fragment += 1;
            Some(*next_fragment - 1)
        } else {
            enclosing
        };
        if self.page_origin.is_none()
            && container.tag == OBJ_PAGE
            && let Some(Extension::Page { x, y }) = container.extension()
        {
            self.page_origin = Some(Point2D::new(x, y));
        }
        for child in &container.children {
            match child.tag {
                OBJ_BOND => self.import_bond(child, fragment)?,
                OBJ_TEXT => self.import_text(child)?,
                OBJ_ARROW | OBJ_ARROW_DOCUMENTED => {
                    if let Some(arrow) = self.read_arrow_object(child)? {
                        self.push_arrow(child, arrow)?;
                    }
                }
                OBJ_GRAPHIC => {
                    let duplicate =
                        superseded_by(child)?.is_some_and(|id| self.arrow_objects.contains(&id));
                    if !duplicate && let Some(arrow) = read_arrow_graphic(child)? {
                        self.push_arrow(child, arrow)?;
                    }
                }
                tag if is_container(tag) => self.collect_rest(child, fragment, next_fragment)?,
                _ => {}
            }
        }
        Ok(())
    }

    fn import_bond(&mut self, obj: &Object<'_>, fragment: Option<usize>) -> Result<(), ImportError> {
        if self.scene.bonds.len() >= MAX_IMPORT_BONDS {
            return Err(limit(format!("bond count exceeds {MAX_IMPORT_BONDS}")));
        }
        let (begin, end) = bond_endpoints(obj)?;
        let resolve = |id: u32| {
            fragment
                .and_then(|slot| self.fragment_nodes[slot].get(&id))
                .or_else(|| self.all_nodes.get(&id))
                .copied()
                .ok_or_else(|| invalid(format!("bond {} references unknown node {id}", obj.id)))
        };
        let (a, b) = (resolve(begin)?, resolve(end)?);
        let id = BondId(self.scene.bonds.len() as u64 + 1);
        let mut pairs = std::mem::take(&mut self.bond_pairs);
        let bond = self.read_bond(obj, id, a, b, &mut pairs);
        self.bond_pairs = pairs;
        self.scene.bonds.push(bond?);
        Ok(())
    }

    fn read_bond(
        &self,
        obj: &Object<'_>,
        id: BondId,
        a: AtomId,
        b: AtomId,
        pairs: &mut BTreeSet<(AtomId, AtomId)>,
    ) -> Result<SceneBond, ImportError> {
        if a == b {
            return Err(invalid(format!("bond {} connects a node to itself", obj.id)));
        }
        if !pairs.insert((a.min(b), a.max(b))) {
            return Err(invalid(format!("bond {} duplicates an existing bond", obj.id)));
        }
        let order = bond_order(obj)?;
        let mut side = match obj.int(PROP_DOUBLE_POSITION)? {
            Some(256) => DoubleBondOffset::Center,
            Some(257) => DoubleBondOffset::Right,
            Some(258) => DoubleBondOffset::Left,
            _ => DoubleBondOffset::Auto,
        };
        let (stereo, reversed) = match obj.int(PROP_BOND_DISPLAY)? {
            Some(1 | 13 | 14) => (BondStereo::Dashed, false),
            Some(2 | 3) => (BondStereo::HashedWedge, false),
            Some(4) => (BondStereo::HashedWedge, true),
            Some(5) => (BondStereo::Bold, false),
            Some(6) => (BondStereo::SolidWedge, false),
            Some(7) => (BondStereo::SolidWedge, true),
            Some(8) => (BondStereo::Wavy, false),
            _ => (BondStereo::None, false),
        };
        // Scene wedges always start at their narrow end; reversing a bond also mirrors its sides.
        let (begin, end) = if reversed { (b, a) } else { (a, b) };
        if reversed {
            side = match side {
                DoubleBondOffset::Left => DoubleBondOffset::Right,
                DoubleBondOffset::Right => DoubleBondOffset::Left,
                other => other,
            };
        }
        let mut bond = SceneBond::new(id, begin, end, order);
        bond.stereo = stereo;
        bond.double_bond_offset = side;
        bond.cip = match obj.int(PROP_BOND_CIP)? {
            Some(2) => Some("E".to_owned()),
            Some(3) => Some("Z".to_owned()),
            _ => None,
        };
        bond.color = self.color(obj)?;
        Ok(bond)
    }

    fn import_text(&mut self, obj: &Object<'_>) -> Result<(), ImportError> {
        let (content, font_size_pt) = self.rich_text(obj)?;
        let pos = match obj.position()? {
            Some(p) => Some(p),
            None => obj
                .coords(PROP_BOUNDING_BOX)?
                .map(|[top, left, bottom, right]| {
                    Point2D::new(0.5 * (left + right), -0.5 * (top + bottom))
                }),
        };
        let Some(pos) = pos.filter(|_| !content.is_empty()) else {
            return Ok(());
        };
        if self.scene.text_boxes.len() + self.pending_labels.len() >= MAX_IMPORT_TEXT_BOXES {
            return Err(limit(format!("text box count exceeds {MAX_IMPORT_TEXT_BOXES}")));
        }
        let mut tb = TextBox {
            id: TextBoxId(0),
            pos,
            content,
            font_size_pt,
            align: match obj.int(PROP_JUSTIFICATION)? {
                Some(-1) => TextAlign::Right,
                Some(1) => TextAlign::Center,
                _ => TextAlign::Left,
            },
            bg_fill_hex: None,
            padding_pt: 0.0,
        };
        match obj.extension() {
            Some(Extension::ArrowLabel { arrow, side }) => {
                self.pending_labels.push((arrow, side, tb));
                return Ok(());
            }
            Some(Extension::Text {
                bg_fill_hex,
                padding_pt,
            }) => {
                tb.bg_fill_hex = bg_fill_hex;
                tb.padding_pt = padding_pt;
            }
            _ => {}
        }
        self.scene.text_boxes.push(tb);
        Ok(())
    }

    fn push_arrow(&mut self, obj: &Object<'_>, mut arrow: SchemeArrow) -> Result<(), ImportError> {
        if self.scene.arrows.len() >= MAX_IMPORT_ARROWS {
            return Err(limit(format!("arrow count exceeds {MAX_IMPORT_ARROWS}")));
        }
        arrow.id = ArrowId(self.scene.arrows.len() as u64 + 1);
        arrow.color = self.color(obj)?;
        arrow.width_pt = obj
            .coords(PROP_LINE_WIDTH)?
            .map(|[w]| w)
            .filter(|&w| w > 0.0);
        if let Some(ext) = obj.extension() {
            apply_arrow_extension(&mut arrow, ext);
        }
        if obj.id != 0 {
            self.arrow_index.insert(obj.id, self.scene.arrows.len());
        }
        self.scene.arrows.push(arrow);
        Ok(())
    }

    fn read_arrow_object(&self, obj: &Object<'_>) -> Result<Option<SchemeArrow>, ImportError> {
        let (Some(head), Some(tail)) = (obj.point_3d(PROP_HEAD_3D)?, obj.point_3d(PROP_TAIL_3D)?)
        else {
            return Ok(None);
        };
        let has_head = |style: Option<i64>| {
            style.filter(|s| matches!(*s, HEAD_FULL | HEAD_HALF_LEFT | HEAD_HALF_RIGHT))
        };
        let head_style = has_head(obj.int(PROP_HEAD_STYLE)?);
        let tail_style = has_head(obj.int(PROP_TAIL_STYLE)?);
        let is_half = |s: i64| s != HEAD_FULL;
        let (start, end, style) = match (head_style, tail_style) {
            // Without any arrowhead this is a plain line or arc.
            (None, None) => return Ok(None),
            (None, Some(s)) => (head, tail, s),
            (Some(s), _) => (tail, head, s),
        };
        let reversed = head_style.is_none();
        let mut sweep = obj.int(PROP_ANGULAR_SIZE)?.unwrap_or(0) as f64 / 10.0;
        if reversed {
            sweep = -sweep;
        }
        if sweep != 0.0 {
            return Ok(curved_arrow(start, end, sweep, is_half(style)));
        }

        let legacy = self.superseded_types.get(&obj.id).copied().unwrap_or(0);
        let head_type = obj.int(PROP_HEAD_TYPE)?.unwrap_or(1);
        let spaced = obj.int(PROP_SHAFT_SPACING)?.is_some_and(|s| s > 0);
        let kind = match (head_style, tail_style) {
            _ if legacy & ARROW_RETROSYNTHETIC != 0 => ArrowKind::Retrosynthetic,
            _ if legacy & ARROW_EQUILIBRIUM != 0 => ArrowKind::Equilibrium,
            (Some(h), Some(t)) if is_half(h) && is_half(t) => ArrowKind::Equilibrium,
            (Some(_), Some(_)) if spaced => ArrowKind::Equilibrium,
            (Some(_), Some(_)) => ArrowKind::Resonance,
            _ if head_type == 3 && spaced => ArrowKind::Retrosynthetic,
            _ if head_type == 2 => ArrowKind::BlockWide,
            _ => ArrowKind::Straight,
        };
        Ok(new_arrow(kind, start, end))
    }

    // --- Text ------------------------------------------------------------------------------------

    fn rich_text(&self, obj: &Object<'_>) -> Result<(RichText, f64), ImportError> {
        let (tag, data, force_utf8) = match (obj.prop(PROP_TEXT_UTF8), obj.prop(PROP_TEXT)) {
            (Some(data), _) => (PROP_TEXT_UTF8, data, true),
            (None, Some(data)) => (PROP_TEXT, data, false),
            (None, None) => return Ok((RichText::default(), LABEL_SIZE_PT)),
        };
        let malformed = || obj.malformed(tag);
        let (count, rest) = data.split_first_chunk::<2>().ok_or_else(malformed)?;
        let count = usize::from(u16::from_le_bytes(*count));
        if rest.len() < count * 10 {
            return Err(malformed());
        }
        let (styles, text) = rest.split_at(count * 10);

        if count == 0 {
            let plain = self.fonts.decode(text, None, force_utf8)?;
            return Ok((RichText::plain(unify_newlines(&plain)), LABEL_SIZE_PT));
        }

        // Each style record: start offset, font id, face bits, size in 1/20 pt, color index.
        let records: Vec<[u16; 5]> = styles
            .as_chunks::<10>()
            .0
            .iter()
            .map(|r| std::array::from_fn(|i| u16::from_le_bytes([r[2 * i], r[2 * i + 1]])))
            .collect();
        let mut starts: Vec<usize> = records.iter().map(|r| usize::from(r[0])).collect();
        starts[0] = 0;
        if starts.windows(2).any(|w| w[1] < w[0]) || starts.iter().any(|&s| s > text.len()) {
            return Err(malformed());
        }
        // Offsets are bytes; tolerate UTF-8 writers that counted characters instead.
        if let Ok(utf8) = std::str::from_utf8(text)
            && starts.iter().any(|&s| !utf8.is_char_boundary(s))
        {
            // The offsets are sorted, so one pass over the text converts all of them.
            let mut offsets = utf8.char_indices().map(|(offset, _)| offset).enumerate().peekable();
            for start in &mut starts {
                while offsets.next_if(|&(index, _)| index < *start).is_some() {}
                *start = offsets.peek().map_or(text.len(), |&(_, offset)| offset);
            }
        }

        let mut runs = Vec::new();
        let mut size_pt = LABEL_SIZE_PT;
        for (i, &[_, font, face, size, color]) in records.iter().enumerate() {
            let end = starts.get(i + 1).copied().unwrap_or(text.len());
            let run = self.fonts.decode(&text[starts[i]..end], Some(font), force_utf8)?;
            if run.is_empty() {
                continue;
            }
            if size > 0 {
                size_pt = f64::from(size) / 20.0;
            }
            let script = match face & FACE_FORMULA {
                FACE_SUBSCRIPT => TextScript::Sub,
                FACE_SUPERSCRIPT => TextScript::Super,
                _ => TextScript::Normal,
            };
            runs.push(RichRun {
                text: unify_newlines(&run),
                bold: face & FACE_BOLD != 0,
                italic: face & FACE_ITALIC != 0,
                color: self.color_hex(i64::from(color)),
                script,
            });
        }
        Ok((RichText { runs }, size_pt))
    }

    // --- Finalization ----------------------------------------------------------------------------

    fn finish(mut self) -> Result<SceneGraph, ImportError> {
        for (arrow_id, side, label) in std::mem::take(&mut self.pending_labels) {
            let slot = self
                .arrow_index
                .get(&arrow_id)
                .map(|&i| &mut self.scene.arrows[i])
                .map(|arrow| match side {
                    LabelSide::Above => &mut arrow.above_label,
                    LabelSide::Below => &mut arrow.below_label,
                });
            match slot {
                Some(slot @ None) => *slot = Some(label.content),
                // The arrow is gone or already labelled: keep the text as an ordinary box.
                _ => self.scene.text_boxes.push(label),
            }
        }
        for (i, tb) in self.scene.text_boxes.iter_mut().enumerate() {
            tb.id = TextBoxId(i as u64 + 1);
        }

        if let Some(origin) = self.page_origin {
            transform(&mut self.scene, 1.0, origin);
        } else if let Some((min, max)) = self.scene.bounding_box() {
            let scale = median_bond_length(&self.scene).map_or(1.0, |m| {
                let ratio = DEFAULT_IMPORT_BOND_LENGTH_PT / m;
                // Leave drawings that already use the standard length untouched.
                if (ratio - 1.0).abs() < 0.02 { 1.0 } else { ratio }
            });
            let center = Point2D::new(
                -0.5 * scale * (min.x + max.x),
                -0.5 * scale * (min.y + max.y),
            );
            transform(&mut self.scene, scale, center);
        }
        self.scene.validate()?;
        Ok(self.scene)
    }
}

/// Containers whose children belong to the drawing. Text and graphics inside any other object
/// (object tags, spectra, plates) are indicators, not free-standing content.
const fn is_container(tag: u16) -> bool {
    matches!(
        tag,
        OBJ_DOCUMENT
            | OBJ_PAGE
            | OBJ_GROUP
            | OBJ_FRAGMENT
            | OBJ_ALTERNATIVE_GROUP
            | OBJ_TABLE
            | OBJ_BRACKETED_GROUP
    )
}

/// Element symbol and label for a node without an atomic number.
fn classify_unspecified(
    node_type: Option<i64>,
    has_structure: bool,
    label: Option<&str>,
) -> (String, Option<String>) {
    let placeholder = || ("*".to_owned(), label.map(str::to_owned));
    let node_type = node_type.unwrap_or(NODE_ELEMENT);
    if has_structure || matches!(node_type, NODE_NICKNAME | NODE_FRAGMENT) {
        return placeholder();
    }
    match (node_type, label) {
        // Placeholders BondSmith models as pseudo-elements.
        (NODE_GENERIC, Some(symbol @ ("*" | "R" | "Ar"))) => (symbol.to_owned(), None),
        // Element lists, formulas, alternative groups, and attachment points.
        (2 | 3 | 6..=12, _) => placeholder(),
        (_, None) => ("C".to_owned(), None),
        (_, Some(symbol)) if is_atom_symbol(symbol) => (symbol.to_owned(), None),
        // An explicitly unspecified node with an uninterpretable label is not a carbon.
        (0, Some(text)) if hydrogen_count(text, "C").is_none() => placeholder(),
        (_, Some(text)) => ("C".to_owned(), Some(text.to_owned())),
    }
}

fn is_atom_symbol(symbol: &str) -> bool {
    atomic_number(symbol).is_some() || matches!(symbol, "D" | "T" | "R" | "*")
}

/// The renderer prints the formal charge itself, so remove the charge sign (and the whole label
/// when nothing but `element + hydrogens` remains) from literal label text.
fn normalize_charged_label(
    atom: &mut SceneAtom,
    text: &str,
    keep_element: bool,
    has_hydrogen_count: bool,
) {
    let base = strip_charge_suffix(text, atom.formal_charge);
    if !keep_element && is_atom_symbol(base) {
        atom.element = base.to_owned();
    }
    if let Some(count) = hydrogen_count(base, &atom.element) {
        if !has_hydrogen_count {
            atom.implicit_h = count;
        }
    } else if !base.is_empty() {
        atom.label_override = Some(base.to_owned());
    }
}

/// Removes a trailing `+`, `-`, `2+`, ... that agrees with `charge`.
fn strip_charge_suffix(label: &str, charge: i8) -> &str {
    let label = label.trim();
    let signs: &[char] = if charge > 0 {
        &['+', '\u{207A}']
    } else {
        &['-', '\u{2212}', '\u{207B}']
    };
    let Some(base) = label.strip_suffix(signs) else {
        return label;
    };
    let magnitude = charge.unsigned_abs();
    let base = if magnitude > 1 {
        base.strip_suffix(magnitude.to_string().as_str()).unwrap_or(base)
    } else {
        base
    };
    base.trim_end()
}

/// Hydrogen count when `label` is just `element` with optional hydrogens (`N`, `NH2`, `H2N`).
fn hydrogen_count(label: &str, element: &str) -> Option<u8> {
    let hydrogens = |rest: &str| match rest {
        "" => Some(0),
        "H" => Some(1),
        _ => rest
            .strip_prefix('H')?
            .parse::<u8>()
            .ok()
            .filter(|n| (1..=9).contains(n)),
    };
    let prefix = label.strip_prefix(element).and_then(hydrogens);
    prefix.or_else(|| label.strip_suffix(element).and_then(hydrogens))
}

fn read_charge(obj: &Object<'_>) -> Result<i8, ImportError> {
    let raw = obj.int(PROP_CHARGE)?.unwrap_or(0);
    // One program generation stored the charge in the top byte of a 32-bit value,
    // while others store a standard little-endian INT32.
    let value = match obj.prop(PROP_CHARGE).map(<[u8]>::len) {
        Some(4) => {
            let le_i32 = raw as i32;
            if ((raw >> 24) == 0 || (raw >> 24) == -1)
                && (raw & 0x00FF_FFFF) != 0
                && (-15..=15).contains(&le_i32)
            {
                i64::from(le_i32)
            } else {
                raw >> 24
            }
        }
        _ => raw,
    };
    i8::try_from(value).map_err(|_| invalid(format!("invalid charge {value} on node {}", obj.id)))
}

fn bond_endpoints(obj: &Object<'_>) -> Result<(u32, u32), ImportError> {
    match (obj.object_ref(PROP_BOND_BEGIN)?, obj.object_ref(PROP_BOND_END)?) {
        (Some(begin), Some(end)) => Ok((begin, end)),
        _ => Err(invalid(format!("bond {} is missing an endpoint", obj.id))),
    }
}

fn bond_order(obj: &Object<'_>) -> Result<BondOrder, ImportError> {
    let Some(raw) = obj.int(PROP_BOND_ORDER)? else {
        return Ok(BondOrder::Single);
    };
    // Bit mask; several bits together form a query bond ("single or double").
    let bits = raw as u16;
    Ok(match bits {
        0xFFFF => BondOrder::Single,
        _ if bits & 0x0080 != 0 => BondOrder::Aromatic,
        _ if bits & 0x0001 != 0 => BondOrder::Single,
        _ if bits & 0x0002 != 0 => BondOrder::Double,
        _ if bits & 0x0004 != 0 => BondOrder::Triple,
        _ if bits & 0x0008 != 0 => BondOrder::Quadruple,
        // Dative bonds are drawn as single bonds in the scene model.
        _ if bits & 0x1000 != 0 => BondOrder::Single,
        _ => {
            return Err(invalid(format!(
                "unsupported bond order 0x{bits:04X} on bond {}",
                obj.id
            )));
        }
    })
}

fn superseded_by(obj: &Object<'_>) -> Result<Option<u32>, ImportError> {
    for tag in [PROP_SUPERSEDED_BY, PROP_SUPERSEDED_BY_DOCUMENTED] {
        if obj.prop(tag).is_some_and(|d| d.len() == 4) {
            return obj.object_ref(tag);
        }
    }
    Ok(None)
}

fn new_arrow(kind: ArrowKind, start: Point2D, end: Point2D) -> Option<SchemeArrow> {
    if (end.x - start.x).hypot(end.y - start.y) < 1e-3 {
        return None;
    }
    Some(SchemeArrow {
        id: ArrowId(0),
        kind,
        start,
        end,
        control: None,
        color: None,
        width_pt: None,
        fill_hex: None,
        above_label: None,
        below_label: None,
        above_offset_pt: 0.0,
        below_offset_pt: 0.0,
    })
}

fn curved_arrow(start: Point2D, end: Point2D, sweep: f64, half_head: bool) -> Option<SchemeArrow> {
    let kind = if half_head {
        ArrowKind::CurvedFishhook
    } else {
        ArrowKind::CurvedMechanism
    };
    let mut arrow = new_arrow(kind, start, end)?;
    arrow.control = Some(control_from_chord_frame(start, end, 0.5, bulge_from_sweep(sweep)));
    Some(arrow)
}

/// Reads an arrow stored only as a legacy line or arc graphic.
fn read_arrow_graphic(obj: &Object<'_>) -> Result<Option<SchemeArrow>, ImportError> {
    let code = obj.int(PROP_ARROW_TYPE)?.unwrap_or(0);
    let known = ARROW_HALF_HEAD
        | ARROW_FULL_HEAD
        | ARROW_RESONANCE
        | ARROW_EQUILIBRIUM
        | ARROW_HOLLOW
        | ARROW_RETROSYNTHETIC;
    if code & known == 0 {
        return Ok(None);
    }
    let Some([first_y, first_x, second_y, second_x]) = obj.coords(PROP_BOUNDING_BOX)? else {
        return Ok(None);
    };
    let head = Point2D::new(first_x, -first_y);
    let second = Point2D::new(second_x, -second_y);
    match obj.int(PROP_GRAPHIC_TYPE)? {
        Some(GRAPHIC_LINE) => {
            let kind = if code & ARROW_RETROSYNTHETIC != 0 {
                ArrowKind::Retrosynthetic
            } else if code & ARROW_EQUILIBRIUM != 0 {
                ArrowKind::Equilibrium
            } else if code & ARROW_RESONANCE != 0 {
                ArrowKind::Resonance
            } else if code & ARROW_HOLLOW != 0 {
                ArrowKind::BlockWide
            } else {
                ArrowKind::Straight
            };
            Ok(new_arrow(kind, second, head))
        }
        Some(GRAPHIC_ARC) => {
            // Legacy arcs store head and center, with the sweep measured from head to tail.
            let sweep = match obj.int(PROP_ANGULAR_SIZE)? {
                None | Some(0) => 90.0,
                Some(tenths) => tenths as f64 / 10.0,
            };
            let (sin, cos) = sweep.to_radians().sin_cos();
            let (rx, ry) = (head.x - second.x, head.y - second.y);
            let tail = Point2D::new(
                second.x + rx * cos - ry * sin,
                second.y + rx * sin + ry * cos,
            );
            Ok(curved_arrow(tail, head, -sweep, code & ARROW_HALF_HEAD != 0))
        }
        _ => Ok(None),
    }
}

/// Restores attributes the format lacks, but only while they agree with the arrow actually stored
/// in the file, which another program may have edited since export.
fn apply_arrow_extension(arrow: &mut SchemeArrow, ext: Extension) {
    let Extension::Arrow {
        kind,
        control,
        fill_hex,
        above_offset_pt,
        below_offset_pt,
    } = ext
    else {
        return;
    };
    let stored_bulge = chord_frame(arrow)
        .filter(|_| is_curved(arrow.kind))
        .map(|(_, right)| right);
    let same_kind = if is_curved(kind) {
        stored_bulge.is_some()
            && (kind == ArrowKind::CurvedFishhook) == (arrow.kind == ArrowKind::CurvedFishhook)
    } else {
        kind == arrow.kind
    };
    if !same_kind {
        return;
    }
    arrow.kind = kind;
    arrow.fill_hex = fill_hex;
    arrow.above_offset_pt = above_offset_pt;
    arrow.below_offset_pt = below_offset_pt;
    if let Some(stored) = stored_bulge {
        let stored = sweep_from_bulge(stored);
        let agrees = |right: f64| (sweep_from_bulge(right) - stored).abs() < 0.2;
        match control {
            None => {
                arrow.control = None;
                if !chord_frame(arrow).is_some_and(|(_, right)| agrees(right)) {
                    let bulge = bulge_from_sweep(stored);
                    arrow.control =
                        Some(control_from_chord_frame(arrow.start, arrow.end, 0.5, bulge));
                }
            }
            Some((along, right)) if along.is_finite() && agrees(right) => {
                arrow.control =
                    Some(control_from_chord_frame(arrow.start, arrow.end, along, right));
            }
            Some(_) => {}
        }
    } else if let Some((along, right)) = control {
        arrow.control = Some(control_from_chord_frame(arrow.start, arrow.end, along, right));
    }
}

/// Median length of all bonds with a meaningful length.
fn median_bond_length(scene: &SceneGraph) -> Option<f64> {
    let positions: BTreeMap<AtomId, Point2D> =
        scene.atoms.iter().map(|a| (a.id, a.position)).collect();
    let mut lengths: Vec<f64> = scene
        .bonds
        .iter()
        .map(|b| {
            let (p, q) = (positions[&b.begin], positions[&b.end]);
            (q.x - p.x).hypot(q.y - p.y)
        })
        .filter(|&d| d > 1e-3)
        .collect();
    lengths.sort_by(f64::total_cmp);
    lengths.get(lengths.len() / 2).copied()
}

/// Applies `p -> p * scale + shift` to the drawing. Superatom interiors are attachment-relative
/// and only scale.
fn transform(scene: &mut SceneGraph, scale: f64, shift: Point2D) {
    let map = |p: &mut Point2D| {
        p.x = p.x * scale + shift.x;
        p.y = p.y * scale + shift.y;
    };
    for atom in &mut scene.atoms {
        map(&mut atom.position);
    }
    for sup in &mut scene.superatoms {
        for atom in &mut sup.internal_subgraph.atoms {
            atom.position.x *= scale;
            atom.position.y *= scale;
        }
    }
    for arrow in &mut scene.arrows {
        map(&mut arrow.start);
        map(&mut arrow.end);
        if let Some(control) = &mut arrow.control {
            map(control);
        }
        if let Some(width) = &mut arrow.width_pt {
            *width *= scale;
        }
    }
    for tb in &mut scene.text_boxes {
        map(&mut tb.pos);
        tb.font_size_pt = if scale == 1.0 {
            tb.font_size_pt
        } else {
            (tb.font_size_pt * scale).clamp(4.0, 72.0)
        };
    }
}

fn parse_color_table(data: &[u8]) -> Result<Vec<[u8; 3]>, ImportError> {
    let malformed = || invalid("malformed color table");
    let (count, rest) = data.split_first_chunk::<2>().ok_or_else(malformed)?;
    let count = usize::from(u16::from_le_bytes(*count));
    if rest.len() < count * 6 {
        return Err(malformed());
    }
    // Channels are 16-bit; the high byte is the 8-bit value.
    Ok(rest
        .as_chunks::<6>()
        .0
        .iter()
        .take(count)
        .map(|c| [c[1], c[3], c[5]])
        .collect())
}

fn unify_newlines(text: &str) -> String {
    text.replace("\r\n", "\n").replace('\r', "\n")
}

/// Character sets of the document fonts.
#[derive(Debug, Default)]
struct Fonts {
    charsets: BTreeMap<u16, u16>,
}

impl Fonts {
    fn parse(data: &[u8]) -> Result<Self, ImportError> {
        let mut cursor = Cursor { bytes: data, pos: 0 };
        let _platform = cursor.u16()?;
        let count = cursor.u16()?;
        let mut charsets = BTreeMap::new();
        for _ in 0..count {
            let (id, charset, name_len) = (cursor.u16()?, cursor.u16()?, cursor.u16()?);
            cursor.take(usize::from(name_len))?;
            charsets.insert(id, charset);
        }
        Ok(Self { charsets })
    }

    /// Decodes text using the character set of `font`, or the document's first font.
    ///
    /// UTF-8 is required to be valid when the text is declared as UTF-8 or when nothing declares
    /// a legacy character set.
    fn decode(&self, text: &[u8], font: Option<u16>, utf8: bool) -> Result<String, ImportError> {
        if let Ok(valid) = std::str::from_utf8(text)
            && (utf8 || valid.is_ascii())
        {
            return Ok(valid.to_owned());
        }
        let charset = font
            .and_then(|id| self.charsets.get(&id))
            .or_else(|| self.charsets.values().next())
            .copied()
            .filter(|_| !utf8);
        match charset {
            None | Some(CHARSET_UTF8) => std::str::from_utf8(text)
                .map(str::to_owned)
                .map_err(|_| invalid("text is not valid UTF-8")),
            Some(CHARSET_MAC_ROMAN) => Ok(decode_single_byte(text, MAC_ROMAN_HIGH)),
            // Western Windows and unspecified character sets.
            Some(0 | 1 | 1252 | 28_591) => Ok(decode_single_byte(text, WINDOWS_1252_HIGH)),
            // Other code pages: keep ASCII and mark the rest as unknown rather than guessing.
            Some(_) => Ok(decode_single_byte(text, "")),
        }
    }

    /// Decodes a string property without looking at its style runs.
    fn decode_plain(&self, data: &[u8]) -> Result<String, ImportError> {
        let malformed = || invalid("malformed string property");
        let (count, rest) = data.split_first_chunk::<2>().ok_or_else(malformed)?;
        let skip = usize::from(u16::from_le_bytes(*count)) * 10;
        let text = rest.get(skip..).ok_or_else(malformed)?;
        Ok(self.decode(text, None, false)?.trim().to_owned())
    }
}

/// Decodes a single-byte character set given its upper 128 characters.
fn decode_single_byte(text: &[u8], high: &str) -> String {
    let table: Vec<char> = high.chars().collect();
    text.iter()
        .map(|&b| match b.checked_sub(0x80) {
            None => char::from(b),
            Some(i) => table
                .get(usize::from(i))
                .copied()
                .unwrap_or(char::REPLACEMENT_CHARACTER),
        })
        .collect()
}

/// Characters `0x80..=0xFF` of Windows code page 1252.
const WINDOWS_1252_HIGH: &str = "\
    €\u{FFFD}‚ƒ„…†‡ˆ‰Š‹Œ\u{FFFD}Ž\u{FFFD}\u{FFFD}‘’“”•–—˜™š›œ\u{FFFD}žŸ\
    \u{A0}¡¢£¤¥¦§¨©ª«¬\u{AD}®¯°±²³´µ¶·¸¹º»¼½¾¿\
    ÀÁÂÃÄÅÆÇÈÉÊËÌÍÎÏÐÑÒÓÔÕÖ×ØÙÚÛÜÝÞß\
    àáâãäåæçèéêëìíîïðñòóôõö÷øùúûüýþÿ";

/// Characters `0x80..=0xFF` of the Mac OS Roman character set.
const MAC_ROMAN_HIGH: &str = "\
    ÄÅÇÉÑÖÜáàâäãåçéèêëíìîïñóòôöõúùûü\
    †°¢£§•¶ß®©™´¨≠ÆØ∞±≤≥¥µ∂∑∏π∫ªºΩæø\
    ¿¡¬√ƒ≈∆«»…\u{A0}ÀÃÕŒœ–—“”‘’÷◊ÿŸ⁄€‹›ﬁﬂ\
    ‡·‚„‰ÂÊÁËÈÍÎÏÌÓÔ\u{F8FF}ÒÚÛÙıˆ˜¯˘˙˚¸˝˛ˇ";

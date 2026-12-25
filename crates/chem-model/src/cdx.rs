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

use crate::chem_ext::{
    BracketKind, CoordinationBond, EnhancedStereoGroup, EnhancedStereoKind, PolymerBracket,
    PolymerConnectivity, RepeatPattern, ZeroOrderStyle,
};
use crate::export::{
    ColorTable, DEFAULT_COLOR_INDEX, ExportBond, ExportError, FACE_BOLD, FACE_FORMULA,
    FACE_ITALIC, FACE_SUBSCRIPT, FACE_SUPERSCRIPT, FONT_ID, FONT_NAME, LABEL_SIZE_PT, LabelSide,
    MultiAttachmentLinker, NodeKind, OuterBond, PageFrame, arc_geometry, arrow_label_boxes,
    atomic_number, bonded_atoms, bulge_from_sweep, check_exportable, chord_frame,
    connected_components_with_ring_crossings, control_from_chord_frame, describe_node,
    effective_scene_bonds, effective_stereo, element_symbol, enhanced_stereo_by_atom, face_bits,
    internal_position, is_curved, is_haptic_ring_crossing, label_anchor, outer_bonds_by_atom,
    ring_crossing_centroid, scene_multi_attachment_linkers, scene_polymer_brackets,
    set_scene_coordination_bonds, set_scene_enhanced_stereo, set_scene_multi_attachment_linkers,
    set_scene_polymer_brackets, superatoms_by_atom, sweep_from_bulge,
};
use crate::ids::{ArrowId, AtomId, BondId, RingFillId, ShapeId, SuperatomId, TextBoxId};
use crate::import::{
    DEFAULT_IMPORT_BOND_LENGTH_PT, ImportError, MAX_BRACKETS, MAX_IMPORT_ARROWS, MAX_IMPORT_ATOMS,
    MAX_IMPORT_BONDS, MAX_IMPORT_BRACKETS, MAX_IMPORT_RING_FILLS, MAX_IMPORT_TEXT_BOXES,
    ordered_atoms_from_bonds,
};
use crate::scene::{
    BondOrder, BondStereo, DEFAULT_STYLE_ID, DoubleBondOffset, Point2D, SceneAtom, SceneBond,
    SceneGraph, SuperatomGroup, SuperatomSubgraph,
};
use crate::scheme::{
    ArrowKind, ExtendedArrowKind, ExtendedSchemeShape, ExtendedShapeKind, RichRun, RichText,
    RingCrossingBond, RingFill, SchemeArrow, SchemeShape, SchemeShapeKind, TextAlign, TextBox,
    TextScript, scene_extended_arrow_kinds, scene_extended_shapes, set_scene_extended_arrow_kinds,
    set_scene_extended_shapes,
};

/// Non-fatal diagnostic warning recorded during binary `.cdx` export or import.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CdxCompatWarning {
    /// Machine-readable warning category code.
    pub code: String,
    /// Human-readable description of the conversion or lowering applied.
    pub message: String,
    /// Optional scene or CDX object identifier (`"b_4"`, `"a_7"`, `"shp_1"`, etc.).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub object_id: Option<String>,
}

/// Structured reactant / product / agent link summary reconstructed from a CDX `OBJ_REACTION_STEP`.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct CdxReactionStepSummary {
    /// Scene arrow corresponding to `PROP_REACTION_STEP_ARROWS` (`0x0C04`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub arrow_id: Option<ArrowId>,
    /// Resolved reactant atoms from `PROP_REACTION_STEP_REACTANTS` (`0x0C01`).
    #[serde(default)]
    pub reactant_atoms: Vec<AtomId>,
    /// Resolved product atoms from `PROP_REACTION_STEP_PRODUCTS` (`0x0C02`).
    #[serde(default)]
    pub product_atoms: Vec<AtomId>,
    /// Resolved above-arrow agent atoms from `PROP_REACTION_STEP_OBJECTS_ABOVE` (`0x0C05`).
    #[serde(default)]
    pub above_agent_atoms: Vec<AtomId>,
    /// Resolved below-arrow agent atoms from `PROP_REACTION_STEP_OBJECTS_BELOW` (`0x0C06`).
    #[serde(default)]
    pub below_agent_atoms: Vec<AtomId>,
}

/// Fidelity and compatibility audit report produced by [`export_cdx_with_report`] and
/// [`import_cdx_with_report`].
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct CdxCompatReport {
    /// Structured warnings emitted when constructs are lowered gracefully (Markush / haptic
    /// ring-crossing bonds, multi-attachment linkers, ovals, etc.).
    #[serde(default)]
    pub warnings: Vec<CdxCompatWarning>,
    /// Number of atoms carrying enhanced stereochemistry (`ABS` / `OR<n>` / `AND<n>`) tags.
    #[serde(default)]
    pub enhanced_stereo_atoms: usize,
    /// Number of `OBJ_REACTION_STEP` records written or read.
    #[serde(default)]
    pub reaction_steps: usize,
    /// Resolved reactant / product / agent links per reaction step.
    #[serde(default)]
    pub reaction_step_links: Vec<CdxReactionStepSummary>,
    /// Number of Markush / η-organometallic ring-crossing bonds lowered or restored.
    #[serde(default)]
    pub ring_crossing_bonds: usize,
    /// Number of multi-attachment linkers preserved.
    #[serde(default)]
    pub multi_attachment_linkers: usize,
    /// Number of graphic shapes (rectangles, ovals, brackets) written or read.
    #[serde(default)]
    pub graphic_shapes: usize,
}

impl CdxCompatReport {
    /// Appends a structured compatibility warning to `self.warnings`.
    pub fn warn(
        &mut self,
        code: impl Into<String>,
        message: impl Into<String>,
        object_id: Option<String>,
    ) {
        self.warnings.push(CdxCompatWarning {
            code: code.into(),
            message: message.into(),
            object_id,
        });
    }
}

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
const OBJ_REACTION_SCHEME: u16 = 0x800D;
const OBJ_REACTION_STEP: u16 = 0x800E;
const OBJ_TABLE: u16 = 0x8016;
const OBJ_BRACKETED_GROUP: u16 = 0x8017;
const OBJ_BRACKET_ATTACHMENT: u16 = 0x8018;
const OBJ_CROSSING_BOND: u16 = 0x8019;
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
const PROP_BACKGROUND_COLOR: u16 = 0x0302;
const PROP_NODE_TYPE: u16 = 0x0400;
const PROP_ELEMENT: u16 = 0x0402;
const PROP_ISOTOPE: u16 = 0x0420;
const PROP_CHARGE: u16 = 0x0421;
const PROP_RADICAL: u16 = 0x0422;
const PROP_NUM_HYDROGENS: u16 = 0x042B;
const PROP_BOND_ORDERING: u16 = 0x0431;
const PROP_ATOM_ATTACHMENTS: u16 = 0x0432;
const PROP_GENERIC_NICKNAME: u16 = 0x0433;
const PROP_ENHANCED_STEREO_TYPE: u16 = 0x0435;
const PROP_ENHANCED_STEREO_GROUP_NUM: u16 = 0x0436;
const PROP_ATOM_CIP: u16 = 0x0437;
const PROP_CONNECTION_ORDER: u16 = 0x0505;
const PROP_BOND_ORDER: u16 = 0x0600;
const PROP_BOND_DISPLAY: u16 = 0x0601;
const PROP_DOUBLE_POSITION: u16 = 0x0603;
const PROP_BOND_BEGIN: u16 = 0x0604;
const PROP_BOND_END: u16 = 0x0605;
const PROP_BOND_CROSSING_BONDS: u16 = 0x0609;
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
const PROP_LINE_TYPE: u16 = 0x0A01;
const PROP_ARROW_TYPE: u16 = 0x0A02;
const PROP_RECTANGLE_TYPE: u16 = 0x0A03;
const PROP_OVAL_TYPE: u16 = 0x0A04;
const PROP_BRACKET_TYPE: u16 = 0x0A06;
const PROP_HEAD_SIZE: u16 = 0x0A20;
const PROP_ANGULAR_SIZE: u16 = 0x0A21;
const PROP_BRACKET_USAGE: u16 = 0x0A24;
const PROP_POLYMER_REPEAT_PATTERN: u16 = 0x0A25;
const PROP_BRACKETED_OBJECTS: u16 = 0x0A27;
const PROP_BRACKET_REPEAT_COUNT: u16 = 0x0A28;
const PROP_BRACKET_SRU_LABEL: u16 = 0x0A2A;
const PROP_BRACKET_GRAPHIC_ID: u16 = 0x0A2B;
const PROP_BRACKET_BOND_ID: u16 = 0x0A2C;
const PROP_BRACKET_INNER_ATOM_ID: u16 = 0x0A2D;
const PROP_HEAD_TYPE: u16 = 0x0A2F;
const PROP_HEAD_CENTER_SIZE: u16 = 0x0A30;
const PROP_HEAD_WIDTH: u16 = 0x0A31;
const PROP_ARROW_EQUILIBRIUM_RATIO: u16 = 0x0A32;
const PROP_SHAFT_SPACING: u16 = 0x0A33;
const PROP_HEAD_STYLE: u16 = 0x0A35;
const PROP_TAIL_STYLE: u16 = 0x0A36;
const PROP_FILL_TYPE: u16 = 0x0A37;
const PROP_ARROW_NOGO: u16 = 0x0A38;
const PROP_BASIS_OBJECTS: u16 = 0x0B82;
const PROP_REACTION_STEP_REACTANTS: u16 = 0x0C01;
const PROP_REACTION_STEP_PRODUCTS: u16 = 0x0C02;
const PROP_REACTION_STEP_ARROWS: u16 = 0x0C04;
const PROP_REACTION_STEP_OBJECTS_ABOVE: u16 = 0x0C05;
const PROP_REACTION_STEP_OBJECTS_BELOW: u16 = 0x0C06;
/// User-defined property (bit 14 set) holding [`Extension`] data.
const PROP_EXTENSION: u16 = 0x4253;
const EXTENSION_PREFIX: &[u8] = b"BondSmith1:";

const NODE_ELEMENT: i64 = 1;
const NODE_NICKNAME: i64 = 4;
const NODE_FRAGMENT: i64 = 5;
const NODE_GENERIC: i64 = 7;
const NODE_EXTERNAL_POINT: i64 = 12;
const NODE_VARIABLE_ATTACHMENT: i64 = 14;
const NODE_MULTI_ATTACHMENT: i64 = 15;

const ENHANCED_STEREO_ABSOLUTE: u8 = 2;
const ENHANCED_STEREO_OR: u8 = 3;
const ENHANCED_STEREO_AND: u8 = 4;

const GRAPHIC_LINE: i64 = 1;
const GRAPHIC_ARC: i64 = 2;
const GRAPHIC_RECTANGLE: i64 = 3;
const GRAPHIC_OVAL: i64 = 5;
const GRAPHIC_BRACKET: i64 = 6;

const LINE_TYPE_DASHED: u16 = 0x0001;
const RECT_TYPE_PLAIN: u16 = 0x0001;
const RECT_TYPE_ROUND_EDGE: u16 = 0x0002;
const RECT_TYPE_FILLED: u16 = 0x0010;
const OVAL_TYPE_FILLED: u16 = 0x0004;

const ARROW_NOGO_CROSS: u8 = 1;
const ARROW_NOGO_HASH: u8 = 2;
const ARROW_NO_GO_LEGACY: i64 = 64;

const BRACKET_TYPE_ROUND_PAIR: u16 = 0;
const BRACKET_TYPE_SQUARE_PAIR: u16 = 1;
const BRACKET_TYPE_CURLY_PAIR: u16 = 2;

const BRACKET_USAGE_SRU: u8 = 16;
const BRACKET_USAGE_COPOLYMER: u8 = 18;
const BRACKET_USAGE_COPOLYMER_ALT: u8 = 19;
const BRACKET_USAGE_COPOLYMER_RAN: u8 = 20;
const BRACKET_USAGE_COPOLYMER_BLOCK: u8 = 21;
const BRACKET_USAGE_GENERIC: u8 = 24;

const POLYMER_PATTERN_HEAD_TO_TAIL: u8 = 0;
const POLYMER_PATTERN_HEAD_TO_HEAD: u8 = 1;
const POLYMER_PATTERN_EITHER_UNKNOWN: u8 = 2;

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
        ext_kind: Option<ExtendedArrowKind>,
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
    /// Extended bond styles that have no dedicated CDX enum code.
    Bond {
        #[serde(default)]
        front_undercut: bool,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        zero_order: Option<ZeroOrderStyle>,
    },
    /// Exact polymer/Markush bracket metadata.
    Bracket {
        id: String,
        kind: BracketKind,
        repeat_label: String,
        connectivity: PolymerConnectivity,
        repeat_pattern: RepeatPattern,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        superscript_label: Option<String>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        repeat_count_hint: Option<f64>,
    },
    /// Translucent ring-fill highlight opacity.
    RingFill { opacity: f32 },
    /// Exact `SchemeShapeKind` or `ExtendedShapeKind` metadata for lossless rectangle/arc/bracket round-trips.
    Shape { shape: SchemeShapeKind },
    /// Extended transition-state / charged bracket graphic shape.
    ExtShape { shape: ExtendedShapeKind },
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

    fn text_box(&mut self, tb: &TextBox, ext: Option<&Extension>) -> Result<Option<u32>, ExportError> {
        if tb.content.is_empty() {
            return Ok(None);
        }
        let id = self.begin(OBJ_TEXT);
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
        Ok(Some(id))
    }

    #[allow(clippy::too_many_arguments)]
    fn node(
        &mut self,
        atom: &SceneAtom,
        position: Point2D,
        bonded: bool,
        superatom: Option<(&SuperatomGroup, &[OuterBond])>,
        linker: Option<(&MultiAttachmentLinker, &[OuterBond])>,
        enhanced_stereo: Option<EnhancedStereoKind>,
    ) -> Result<u32, ExportError> {
        let id = self.begin(OBJ_NODE);
        let mut spec = describe_node(atom, superatom.map(|(sup, _)| sup), bonded);
        if let Some((lnk, _)) = linker {
            spec.kind = NodeKind::Fragment;
            spec.atomic_number = None;
            spec.isotope = None;
            spec.label = Some(lnk.label.clone());
        }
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
        if let Some(est) = enhanced_stereo {
            match est {
                EnhancedStereoKind::Abs => {
                    self.tags
                        .u8(PROP_ENHANCED_STEREO_TYPE, ENHANCED_STEREO_ABSOLUTE)?;
                }
                EnhancedStereoKind::Or { group_id } => {
                    self.tags
                        .u8(PROP_ENHANCED_STEREO_TYPE, ENHANCED_STEREO_OR)?;
                    self.tags
                        .u16(PROP_ENHANCED_STEREO_GROUP_NUM, group_id.max(1))?;
                }
                EnhancedStereoKind::And { group_id } => {
                    self.tags
                        .u8(PROP_ENHANCED_STEREO_TYPE, ENHANCED_STEREO_AND)?;
                    self.tags
                        .u16(PROP_ENHANCED_STEREO_GROUP_NUM, group_id.max(1))?;
                }
            }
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
        } else if let Some((lnk, outer)) = linker {
            let ordered_outer = order_linker_outer_bonds(lnk, outer);
            if ordered_outer.len() > 1 {
                self.tags
                    .object_ids(PROP_BOND_ORDERING, ordered_outer.iter().map(|b| b.object_id))?;
            }
            self.multi_attachment_linker_fragment(lnk, position, &ordered_outer)?;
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
            let id = self.node(atom, position, bonded.contains(&atom.id), None, None, None)?;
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

    /// Writes a multi-attachment linker fragment (`-OCH2-`, `-CONH-`, etc.) with one external
    /// connection point per distinct internal attachment atom.
    fn multi_attachment_linker_fragment(
        &mut self,
        linker: &MultiAttachmentLinker,
        anchor: Point2D,
        outer: &[OuterBond],
    ) -> Result<(), ExportError> {
        self.begin(OBJ_FRAGMENT);
        let points = linker.attachment_atoms.len().max(outer.len()).max(1);
        let first_point = self.reserve_ids(points);
        if points > 1 {
            self.tags
                .object_ids(PROP_CONNECTION_ORDER, (first_point..).take(points))?;
        }
        let mut bonded = bonded_atoms(&linker.bonds);
        for &att in &linker.attachment_atoms {
            bonded.insert(att);
        }
        let mut ids = BTreeMap::new();
        for atom in &linker.atoms {
            let position = Point2D::new(anchor.x + atom.position.x, anchor.y + atom.position.y);
            let id = self.node(atom, position, bonded.contains(&atom.id), None, None, None)?;
            ids.insert(atom.id, id);
        }
        for bond in &linker.bonds {
            if let (Some(&b), Some(&e)) = (ids.get(&bond.begin), ids.get(&bond.end)) {
                let id = self.reserve_ids(1);
                self.bond(bond, id, b, e)?;
            }
        }
        let fallback_att = linker
            .atoms
            .first()
            .and_then(|a| ids.get(&a.id).copied());
        for (i, point) in (first_point..).take(points).enumerate() {
            self.tags.begin(OBJ_NODE, point);
            let offset = if i % 2 == 0 {
                -DEFAULT_IMPORT_BOND_LENGTH_PT
            } else {
                DEFAULT_IMPORT_BOND_LENGTH_PT
            };
            let outside = Point2D::new(anchor.x + offset, anchor.y);
            self.position(self.frame.to_page(outside))?;
            self.tags.u16(PROP_NODE_TYPE, NODE_EXTERNAL_POINT as u16)?;
            self.tags.end();
            let att_obj_id = linker
                .attachment_atoms
                .get(i)
                .and_then(|aid| ids.get(aid).copied())
                .or(fallback_att);
            if let Some(att) = att_obj_id {
                let order = outer.get(i).map_or(BondOrder::Single, |b| b.order);
                let link = SceneBond::new(BondId(0), AtomId(0), AtomId(0), order);
                let id = self.reserve_ids(1);
                self.bond(&link, id, att, point)?;
            }
        }
        self.tags.end();
        Ok(())
    }

    fn bond(&mut self, bond: &SceneBond, id: u32, begin: u32, end: u32) -> Result<(), ExportError> {
        self.bond_ext(
            &ExportBond {
                bond: bond.clone(),
                dative: false,
                zero_order: None,
            },
            id,
            begin,
            end,
        )
    }

    fn bond_ext(
        &mut self,
        eb: &ExportBond,
        id: u32,
        begin: u32,
        end: u32,
    ) -> Result<(), ExportError> {
        let bond = &eb.bond;
        self.tags.begin(OBJ_BOND, id);
        self.tags.prop(PROP_BOND_BEGIN, &begin.to_le_bytes())?;
        self.tags.prop(PROP_BOND_END, &end.to_le_bytes())?;
        if eb.dative {
            self.tags.u16(PROP_BOND_ORDER, 0x1000)?;
        } else if let Some(style) = eb.zero_order {
            self.tags.u16(PROP_BOND_ORDER, 0x4000)?;
            let display = match style {
                ZeroOrderStyle::Dashed => 1u16,
                ZeroOrderStyle::Dotted => 13u16,
            };
            self.tags.u16(PROP_BOND_DISPLAY, display)?;
            self.tags.extension(&Extension::Bond {
                front_undercut: false,
                zero_order: Some(style),
            })?;
        } else {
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
            let stereo = effective_stereo(bond);
            let display = match stereo {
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
            if stereo == BondStereo::FrontUndercut {
                self.tags.extension(&Extension::Bond {
                    front_undercut: true,
                    zero_order: None,
                })?;
            }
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

    fn arrow(
        &mut self,
        arrow: &SchemeArrow,
        ext_kind: Option<ExtendedArrowKind>,
    ) -> Result<CdxArrowStepLink, ExportError> {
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
        } else if matches!(
            ext_kind,
            Some(
                ExtendedArrowKind::NoReaction
                    | ExtendedArrowKind::Dashed
                    | ExtendedArrowKind::UnequalEquilibrium
            )
        ) {
            // Emit modern `OBJ_ARROW` so native CDX `kCDXProp_Arrow_NoGo` (`0x0A38`),
            // `kCDXProp_Line_Type` (`0x0A01`), and `kCDXProp_Arrow_EquilibriumRatio` (`0x0A32`)
            // interoperate cleanly with external CDX/CDXML editors, RDKit, and OpenBabel.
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
            self.tags.u16(PROP_FILL_TYPE, 1)?;
            self.tags.u16(PROP_HEAD_TYPE, 1)?;
            self.tags.u16(PROP_HEAD_SIZE, 1000)?;
            self.tags.u16(PROP_HEAD_CENTER_SIZE, 875)?;
            self.tags.u16(PROP_HEAD_WIDTH, 250)?;
            self.tags.coords(PROP_HEAD_3D, &[head.x, head.y, 0.0])?;
            self.tags.coords(PROP_TAIL_3D, &[tail.x, tail.y, 0.0])?;
            match ext_kind {
                Some(ExtendedArrowKind::NoReaction) => {
                    self.tags.u16(PROP_HEAD_STYLE, HEAD_FULL as u16)?;
                    self.tags.u8(PROP_ARROW_NOGO, ARROW_NOGO_CROSS)?;
                }
                Some(ExtendedArrowKind::Dashed) => {
                    self.tags.u16(PROP_HEAD_STYLE, HEAD_FULL as u16)?;
                    self.tags.u16(PROP_LINE_TYPE, LINE_TYPE_DASHED)?;
                }
                Some(ExtendedArrowKind::UnequalEquilibrium) => {
                    self.tags.u16(PROP_HEAD_STYLE, HEAD_HALF_LEFT as u16)?;
                    self.tags.u16(PROP_TAIL_STYLE, HEAD_HALF_LEFT as u16)?;
                    self.tags.u16(PROP_SHAFT_SPACING, 150)?;
                    self.tags
                        .prop(PROP_ARROW_EQUILIBRIUM_RATIO, &250i16.to_le_bytes())?;
                }
                _ => {
                    self.tags.u16(PROP_HEAD_STYLE, HEAD_FULL as u16)?;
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
            ext_kind,
            control: arrow.control.and_then(|_| chord_frame(arrow)),
            fill_hex: arrow.fill_hex.clone(),
            above_offset_pt: arrow.above_offset_pt,
            below_offset_pt: arrow.below_offset_pt,
        })?;
        self.tags.end();

        let mut above_ids = Vec::new();
        let mut below_ids = Vec::new();
        for (side, label) in arrow_label_boxes(arrow) {
            if let Some(tid) = self.text_box(&label, Some(&Extension::ArrowLabel { arrow: id, side }))? {
                match side {
                    LabelSide::Above => above_ids.push(tid),
                    LabelSide::Below => below_ids.push(tid),
                }
            }
        }
        Ok(CdxArrowStepLink {
            arrow_id: id,
            reactant_ids: Vec::new(),
            product_ids: Vec::new(),
            above_ids,
            below_ids,
        })
    }

    fn reaction_scheme(&mut self, links: &[CdxArrowStepLink]) -> Result<usize, ExportError> {
        let active: Vec<&CdxArrowStepLink> = links
            .iter()
            .filter(|l| {
                !l.reactant_ids.is_empty()
                    || !l.product_ids.is_empty()
                    || !l.above_ids.is_empty()
                    || !l.below_ids.is_empty()
            })
            .collect();
        if active.is_empty() {
            return Ok(0);
        }
        self.begin(OBJ_REACTION_SCHEME);
        for link in &active {
            self.begin(OBJ_REACTION_STEP);
            if !link.reactant_ids.is_empty() {
                self.tags.object_ids(
                    PROP_REACTION_STEP_REACTANTS,
                    link.reactant_ids.iter().copied(),
                )?;
            }
            if !link.product_ids.is_empty() {
                self.tags.object_ids(
                    PROP_REACTION_STEP_PRODUCTS,
                    link.product_ids.iter().copied(),
                )?;
            }
            self.tags
                .object_ids(PROP_REACTION_STEP_ARROWS, std::iter::once(link.arrow_id))?;
            if !link.above_ids.is_empty() {
                self.tags.object_ids(
                    PROP_REACTION_STEP_OBJECTS_ABOVE,
                    link.above_ids.iter().copied(),
                )?;
            }
            if !link.below_ids.is_empty() {
                self.tags.object_ids(
                    PROP_REACTION_STEP_OBJECTS_BELOW,
                    link.below_ids.iter().copied(),
                )?;
            }
            self.tags.end();
        }
        self.tags.end();
        Ok(active.len())
    }

    fn scheme_shape(&mut self, shape: &SchemeShape) -> Result<(), ExportError> {
        match &shape.kind {
            SchemeShapeKind::CalloutBox {
                min,
                max,
                stroke_hex,
                fill_hex,
                stroke_width_pt,
                corner_radius_pt,
                ..
            } => {
                let p_min = self.frame.to_page(*min);
                let p_max = self.frame.to_page(*max);
                self.begin(OBJ_GRAPHIC);
                self.tags.coords(
                    PROP_BOUNDING_BOX,
                    &[
                        p_min.y.min(p_max.y),
                        p_min.x.min(p_max.x),
                        p_min.y.max(p_max.y),
                        p_min.x.max(p_max.x),
                    ],
                )?;
                self.tags.u16(PROP_GRAPHIC_TYPE, GRAPHIC_RECTANGLE as u16)?;
                let mut rtype = RECT_TYPE_PLAIN;
                if *corner_radius_pt > 0.0 {
                    rtype |= RECT_TYPE_ROUND_EDGE;
                }
                if fill_hex.is_some() {
                    rtype |= RECT_TYPE_FILLED;
                }
                self.tags.u16(PROP_RECTANGLE_TYPE, rtype)?;
                if *stroke_width_pt > 0.0 {
                    self.tags.coords(PROP_LINE_WIDTH, &[*stroke_width_pt])?;
                }
                self.color(Some(stroke_hex.as_str()))?;
                if let Some(bg) = fill_hex.as_deref().and_then(|h| self.colors.index_of_any(h)) {
                    self.tags.u16(PROP_BACKGROUND_COLOR, bg)?;
                }
                self.tags.extension(&Extension::Shape {
                    shape: shape.kind.clone(),
                })?;
                self.tags.end();
            }
            SchemeShapeKind::HeaderBar {
                min,
                max,
                fill_hex,
                ..
            } => {
                let p_min = self.frame.to_page(*min);
                let p_max = self.frame.to_page(*max);
                self.begin(OBJ_GRAPHIC);
                self.tags.coords(
                    PROP_BOUNDING_BOX,
                    &[
                        p_min.y.min(p_max.y),
                        p_min.x.min(p_max.x),
                        p_min.y.max(p_max.y),
                        p_min.x.max(p_max.x),
                    ],
                )?;
                self.tags.u16(PROP_GRAPHIC_TYPE, GRAPHIC_RECTANGLE as u16)?;
                self.tags
                    .u16(PROP_RECTANGLE_TYPE, RECT_TYPE_PLAIN | RECT_TYPE_FILLED)?;
                if let Some(bg) = self.colors.index_of_any(fill_hex) {
                    self.tags.u16(PROP_BACKGROUND_COLOR, bg)?;
                }
                self.tags.extension(&Extension::Shape {
                    shape: shape.kind.clone(),
                })?;
                self.tags.end();
            }
            SchemeShapeKind::ArcBracket {
                center,
                radius_pt,
                start_deg,
                end_deg,
                stroke_hex,
                stroke_width_pt,
            } => {
                let c_page = self.frame.to_page(*center);
                let a0 = start_deg.to_radians();
                let start_pt = self.frame.to_page(Point2D::new(
                    center.x + radius_pt * a0.cos(),
                    center.y + radius_pt * a0.sin(),
                ));
                self.begin(OBJ_GRAPHIC);
                self.tags.coords(
                    PROP_BOUNDING_BOX,
                    &[start_pt.y, start_pt.x, c_page.y, c_page.x],
                )?;
                self.tags.u16(PROP_GRAPHIC_TYPE, GRAPHIC_ARC as u16)?;
                let tenths = ((end_deg - start_deg) * 10.0).round().clamp(-3600.0, 3600.0) as i16;
                self.tags.prop(PROP_ANGULAR_SIZE, &tenths.to_le_bytes())?;
                if *stroke_width_pt > 0.0 {
                    self.tags.coords(PROP_LINE_WIDTH, &[*stroke_width_pt])?;
                }
                self.color(Some(stroke_hex.as_str()))?;
                self.tags.extension(&Extension::Shape {
                    shape: shape.kind.clone(),
                })?;
                self.tags.end();
            }
        }
        Ok(())
    }

    fn extended_bracket_shape(&mut self, shape: &ExtendedSchemeShape) -> Result<(), ExportError> {
        let (min, max, stroke_hex, stroke_width_pt) = match &shape.kind {
            ExtendedShapeKind::TransitionStateBracket {
                min,
                max,
                stroke_hex,
                stroke_width_pt,
                ..
            }
            | ExtendedShapeKind::ChargedBracket {
                min,
                max,
                stroke_hex,
                stroke_width_pt,
                ..
            } => (*min, *max, stroke_hex.as_str(), *stroke_width_pt),
        };
        let p_min = self.frame.to_page(min);
        let p_max = self.frame.to_page(max);
        self.begin(OBJ_GRAPHIC);
        self.tags.coords(
            PROP_BOUNDING_BOX,
            &[
                p_min.y.min(p_max.y),
                p_min.x.min(p_max.x),
                p_min.y.max(p_max.y),
                p_min.x.max(p_max.x),
            ],
        )?;
        self.tags.u16(PROP_GRAPHIC_TYPE, GRAPHIC_BRACKET as u16)?;
        self.tags.u16(PROP_BRACKET_TYPE, BRACKET_TYPE_SQUARE_PAIR)?;
        if stroke_width_pt > 0.0 {
            self.tags.coords(PROP_LINE_WIDTH, &[stroke_width_pt])?;
        }
        self.color(Some(stroke_hex))?;
        self.tags.extension(&Extension::ExtShape {
            shape: shape.kind.clone(),
        })?;
        self.tags.end();
        Ok(())
    }

    fn polymer_bracket(
        &mut self,
        scene: &SceneGraph,
        bracket: &PolymerBracket,
        atom_obj_ids: &BTreeMap<AtomId, u32>,
        bond_obj_ids: &BTreeMap<BondId, u32>,
    ) -> Result<(), ExportError> {
        let enclosed: Vec<u32> = bracket
            .atom_ids
            .iter()
            .filter_map(|aid| atom_obj_ids.get(aid).copied())
            .collect();
        if enclosed.is_empty() {
            return Ok(());
        }
        let inside_set: BTreeSet<AtomId> = bracket.atom_ids.iter().copied().collect();
        let (mut min_x, mut min_y, mut max_x, mut max_y) = (
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        );
        for &aid in &bracket.atom_ids {
            if let Some(atom) = scene.atom(aid) {
                let p = self.frame.to_page(atom.position);
                min_x = min_x.min(p.x);
                min_y = min_y.min(p.y);
                max_x = max_x.max(p.x);
                max_y = max_y.max(p.y);
            }
        }
        if !min_x.is_finite() {
            (min_x, min_y, max_x, max_y) = (0.0, 0.0, 14.4, 14.4);
        }
        let pad = 4.0;
        let gfx_id = self.begin(OBJ_GRAPHIC);
        self.tags.coords(
            PROP_BOUNDING_BOX,
            &[min_y - pad, min_x - pad, max_y + pad, max_x + pad],
        )?;
        self.tags.u16(PROP_GRAPHIC_TYPE, GRAPHIC_BRACKET as u16)?;
        self.tags.u16(
            PROP_BRACKET_TYPE,
            match bracket.kind {
                BracketKind::Round => BRACKET_TYPE_ROUND_PAIR,
                BracketKind::Square => BRACKET_TYPE_SQUARE_PAIR,
                BracketKind::Curly => BRACKET_TYPE_CURLY_PAIR,
            },
        )?;
        self.tags.end();

        self.begin(OBJ_BRACKETED_GROUP);
        let usage = match bracket.repeat_pattern {
            RepeatPattern::Sru | RepeatPattern::HeadToTail | RepeatPattern::HeadToHead => {
                BRACKET_USAGE_SRU
            }
            RepeatPattern::Random => BRACKET_USAGE_COPOLYMER_RAN,
            RepeatPattern::Alternating => BRACKET_USAGE_COPOLYMER_ALT,
            RepeatPattern::Block => BRACKET_USAGE_COPOLYMER_BLOCK,
            RepeatPattern::Markush => BRACKET_USAGE_GENERIC,
        };
        self.tags.u8(PROP_BRACKET_USAGE, usage)?;
        self.tags.u8(
            PROP_POLYMER_REPEAT_PATTERN,
            match bracket.connectivity {
                PolymerConnectivity::HeadToTail => POLYMER_PATTERN_HEAD_TO_TAIL,
                PolymerConnectivity::HeadToHead => POLYMER_PATTERN_HEAD_TO_HEAD,
                PolymerConnectivity::EitherUnknown => POLYMER_PATTERN_EITHER_UNKNOWN,
            },
        )?;
        self.tags
            .object_ids(PROP_BRACKETED_OBJECTS, enclosed.into_iter())?;
        if let Some(hint) = bracket.repeat_count_hint
            && hint.is_finite()
            && hint >= 0.0
        {
            self.tags
                .prop(PROP_BRACKET_REPEAT_COUNT, &hint.to_le_bytes())?;
        }
        if !bracket.repeat_label.is_empty() {
            let mut label_bytes = vec![0u8, 0u8];
            label_bytes.extend_from_slice(bracket.repeat_label.as_bytes());
            self.tags.prop(PROP_BRACKET_SRU_LABEL, &label_bytes)?;
        }
        self.tags.extension(&Extension::Bracket {
            id: bracket.id.clone(),
            kind: bracket.kind,
            repeat_label: bracket.repeat_label.clone(),
            connectivity: bracket.connectivity,
            repeat_pattern: bracket.repeat_pattern,
            superscript_label: bracket.superscript_label.clone(),
            repeat_count_hint: bracket.repeat_count_hint,
        })?;

        self.begin(OBJ_BRACKET_ATTACHMENT);
        self.tags
            .prop(PROP_BRACKET_GRAPHIC_ID, &gfx_id.to_le_bytes())?;
        for &bid in &bracket.crossed_bond_ids {
            let Some(&bond_obj_id) = bond_obj_ids.get(&bid) else {
                continue;
            };
            self.begin(OBJ_CROSSING_BOND);
            self.tags
                .prop(PROP_BRACKET_BOND_ID, &bond_obj_id.to_le_bytes())?;
            if let Some(bond) = scene.bond(bid) {
                let inner_atom = if inside_set.contains(&bond.begin) {
                    Some(bond.begin)
                } else if inside_set.contains(&bond.end) {
                    Some(bond.end)
                } else {
                    None
                };
                if let Some(inner_id) = inner_atom.and_then(|aid| atom_obj_ids.get(&aid)) {
                    self.tags
                        .prop(PROP_BRACKET_INNER_ATOM_ID, &inner_id.to_le_bytes())?;
                }
            }
            self.tags.end();
        }
        self.tags.end();
        self.tags.end();
        Ok(())
    }

    fn ring_fill(
        &mut self,
        scene: &SceneGraph,
        rf: &RingFill,
        atom_obj_ids: &BTreeMap<AtomId, u32>,
    ) -> Result<(), ExportError> {
        let basis: Vec<u32> = rf
            .atom_ids
            .iter()
            .filter_map(|aid| atom_obj_ids.get(aid).copied())
            .collect();
        if basis.len() < 3 {
            return Ok(());
        }
        let Some(bg_idx) = self.colors.index_of_any(&rf.fill_hex) else {
            return Ok(());
        };
        let (mut min_x, mut min_y, mut max_x, mut max_y) = (
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        );
        for &aid in &rf.atom_ids {
            if let Some(atom) = scene.atom(aid) {
                let p = self.frame.to_page(atom.position);
                min_x = min_x.min(p.x);
                min_y = min_y.min(p.y);
                max_x = max_x.max(p.x);
                max_y = max_y.max(p.y);
            }
        }
        self.begin(OBJ_GRAPHIC);
        if min_x.is_finite() {
            self.tags
                .coords(PROP_BOUNDING_BOX, &[min_y, min_x, max_y, max_x])?;
        }
        self.tags.u16(PROP_BACKGROUND_COLOR, bg_idx)?;
        self.tags
            .object_ids(PROP_BASIS_OBJECTS, basis.into_iter())?;
        self.tags
            .extension(&Extension::RingFill { opacity: rf.opacity })?;
        self.tags.end();
        Ok(())
    }
}

struct CdxArrowStepLink {
    arrow_id: u32,
    reactant_ids: Vec<u32>,
    product_ids: Vec<u32>,
    above_ids: Vec<u32>,
    below_ids: Vec<u32>,
}

fn order_linker_outer_bonds(
    linker: &MultiAttachmentLinker,
    outer: &[OuterBond],
) -> Vec<OuterBond> {
    if linker.outer_bonds.len() != outer.len() || outer.len() <= 1 {
        return outer.to_vec();
    }
    let mut used = vec![false; outer.len()];
    let mut ordered = Vec::with_capacity(outer.len());
    for &bid in &linker.outer_bonds {
        if let Some(pos) = outer
            .iter()
            .enumerate()
            .position(|(i, ob)| !used[i] && ob.bond_id == bid)
        {
            used[pos] = true;
            ordered.push(outer[pos]);
        }
    }
    for (i, &ob) in outer.iter().enumerate() {
        if !used[i] {
            ordered.push(ob);
        }
    }
    ordered
}

fn assign_fragments_to_reaction_steps(
    arrows: &[SchemeArrow],
    fragments: &[(u32, Point2D, Vec<AtomId>)],
    step_links: &mut [CdxArrowStepLink],
    report: &mut CdxCompatReport,
) {
    let rxn_indices: Vec<usize> = arrows
        .iter()
        .enumerate()
        .filter(|(_, a)| {
            !is_curved(a.kind)
                && a.kind != ArrowKind::Resonance
                && (a.end.x - a.start.x).hypot(a.end.y - a.start.y) > 1e-3
        })
        .map(|(i, _)| i)
        .collect();
    if rxn_indices.is_empty() || fragments.is_empty() {
        return;
    }

    let mut summaries: BTreeMap<usize, CdxReactionStepSummary> = rxn_indices
        .iter()
        .map(|&idx| {
            (
                idx,
                CdxReactionStepSummary {
                    arrow_id: Some(arrows[idx].id),
                    ..CdxReactionStepSummary::default()
                },
            )
        })
        .collect();

    for (frag_id, centroid, frag_atoms) in fragments {
        // Associate each molecular fragment with its nearest reaction arrow midpoint.
        let best_idx = *rxn_indices
            .iter()
            .min_by(|&&ia, &&ib| {
                let ma = Point2D::new(
                    0.5 * (arrows[ia].start.x + arrows[ia].end.x),
                    0.5 * (arrows[ia].start.y + arrows[ia].end.y),
                );
                let mb = Point2D::new(
                    0.5 * (arrows[ib].start.x + arrows[ib].end.x),
                    0.5 * (arrows[ib].start.y + arrows[ib].end.y),
                );
                let da = (centroid.x - ma.x).hypot(centroid.y - ma.y);
                let db = (centroid.x - mb.x).hypot(centroid.y - mb.y);
                da.total_cmp(&db)
            })
            .expect("rxn_indices non-empty");

        let arr = &arrows[best_idx];
        let dx = arr.end.x - arr.start.x;
        let dy = arr.end.y - arr.start.y;
        let len = dx.hypot(dy);
        let (ux, uy) = (dx / len, dy / len);
        let (rx, ry) = (centroid.x - arr.start.x, centroid.y - arr.start.y);
        let t = (rx * ux + ry * uy) / len;
        // Signed left-normal offset in y-up coordinates: > 0 is above a left->right arrow.
        let perp_signed = rx * (-uy) + ry * ux;

        let link = &mut step_links[best_idx];
        let summary = summaries.get_mut(&best_idx).expect("summary exists");

        if (0.05..=0.95).contains(&t) && perp_signed.abs() > 5.0 && perp_signed.abs() <= 120.0 {
            if perp_signed >= 0.0 {
                link.above_ids.push(*frag_id);
                summary.above_agent_atoms.extend(frag_atoms.iter().copied());
            } else {
                link.below_ids.push(*frag_id);
                summary.below_agent_atoms.extend(frag_atoms.iter().copied());
            }
        } else {
            let is_reactant = if arr.kind == ArrowKind::Retrosynthetic {
                t >= 0.5
            } else {
                t < 0.5
            };
            if is_reactant {
                link.reactant_ids.push(*frag_id);
                summary.reactant_atoms.extend(frag_atoms.iter().copied());
            } else {
                link.product_ids.push(*frag_id);
                summary.product_atoms.extend(frag_atoms.iter().copied());
            }
        }
    }

    for idx in rxn_indices {
        if let Some(s) = summaries.remove(&idx)
            && (!s.reactant_atoms.is_empty()
                || !s.product_atoms.is_empty()
                || !s.above_agent_atoms.is_empty()
                || !s.below_agent_atoms.is_empty())
        {
            report.reaction_step_links.push(s);
        }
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
    export_cdx_with_report(scene).map(|(bytes, _)| bytes)
}

/// Exports `scene` as a binary CDX document together with a [`CdxCompatReport`] recording
/// enhanced stereochemistry counts, `OBJ_REACTION_STEP` reactant/product/agent links, and
/// structured warnings for Markush / η-organometallic ring-crossing bonds and multi-attachment linkers.
pub fn export_cdx_with_report(
    scene: &SceneGraph,
) -> Result<(Vec<u8>, CdxCompatReport), ExportError> {
    check_exportable(scene)?;
    let mut report = CdxCompatReport::default();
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

    let export_bonds = effective_scene_bonds(scene);
    let plain_bonds: Vec<SceneBond> = export_bonds.iter().map(|eb| eb.bond.clone()).collect();
    let superatoms = superatoms_by_atom(scene);
    let linkers_vec = scene_multi_attachment_linkers(scene);
    let linkers_by_atom: BTreeMap<AtomId, &MultiAttachmentLinker> = linkers_vec
        .iter()
        .map(|l| (l.placeholder_atom, l))
        .collect();
    let enhanced_map = enhanced_stereo_by_atom(scene);
    let ext_arrow_kinds = scene_extended_arrow_kinds(scene);
    let ext_shapes = scene_extended_shapes(scene);

    let first_bond = w.reserve_ids(export_bonds.len());
    let outer = outer_bonds_by_atom(&plain_bonds, first_bond);
    let mut all_atom_obj_ids: BTreeMap<AtomId, u32> = BTreeMap::new();
    let mut all_bond_obj_ids: BTreeMap<BondId, u32> = BTreeMap::new();
    let mut exported_fragments: Vec<(u32, Point2D, Vec<AtomId>)> = Vec::new();

    for (component, rc_indices) in connected_components_with_ring_crossings(
        &scene.atoms,
        &plain_bonds,
        &scene.ring_crossing_bonds,
    ) {
        let frag_obj_id = w.begin(OBJ_FRAGMENT);
        let mut ids = BTreeMap::new();
        let mut sum_x = 0.0;
        let mut sum_y = 0.0;
        let mut frag_atoms = Vec::with_capacity(component.atoms.len());
        for &i in &component.atoms {
            let atom = &scene.atoms[i];
            sum_x += atom.position.x;
            sum_y += atom.position.y;
            frag_atoms.push(atom.id);
            let bonds = outer.get(&atom.id).map_or(&[][..], Vec::as_slice);
            let has_rc = scene
                .ring_crossing_bonds
                .iter()
                .any(|rcb| rcb.external_atom == atom.id);
            let sup = superatoms.get(&atom.id).map(|&sup| (sup, bonds));
            let lnk = if sup.is_none() {
                linkers_by_atom.get(&atom.id).map(|&l| (l, bonds))
            } else {
                None
            };
            let est = enhanced_map.get(&atom.id).copied();
            if est.is_some() {
                report.enhanced_stereo_atoms += 1;
            }
            if let Some((linker_info, _)) = lnk {
                report.multi_attachment_linkers += 1;
                report.warn(
                    "multi_attachment_linker",
                    format!(
                        "Exported multi-attachment linker `{}` on atom `{}` as nested CDX fragment with ExternalConnectionPoints",
                        linker_info.label, atom.id
                    ),
                    Some(atom.id.to_string()),
                );
            }
            let obj_id = w.node(
                atom,
                atom.position,
                !bonds.is_empty() || has_rc,
                sup,
                lnk,
                est,
            )?;
            ids.insert(atom.id, obj_id);
            all_atom_obj_ids.insert(atom.id, obj_id);
        }
        for &i in &component.bonds {
            let eb = &export_bonds[i];
            let bond_obj_id = first_bond + i as u32;
            w.bond_ext(eb, bond_obj_id, ids[&eb.bond.begin], ids[&eb.bond.end])?;
            all_bond_obj_ids.insert(eb.bond.id, bond_obj_id);
        }
        for rc_idx in rc_indices {
            let rcb = &scene.ring_crossing_bonds[rc_idx];
            let Some(&ext_obj_id) = ids.get(&rcb.external_atom) else {
                continue;
            };
            let ring_obj_ids: Vec<u32> = rcb
                .ring_atom_ids
                .iter()
                .filter_map(|aid| ids.get(aid).copied())
                .collect();
            if ring_obj_ids.len() < 3 {
                continue;
            }
            let multi_node_id = w.begin(OBJ_NODE);
            let centroid = ring_crossing_centroid(scene, rcb);
            w.position(w.frame.to_page(centroid))?;
            w.tags.u16(PROP_NODE_TYPE, NODE_MULTI_ATTACHMENT as u16)?;
            w.tags
                .object_ids(PROP_ATOM_ATTACHMENTS, ring_obj_ids.iter().copied())?;
            w.tags
                .object_ids(PROP_BASIS_OBJECTS, ring_obj_ids.into_iter())?;
            w.tags.end();

            let is_haptic = is_haptic_ring_crossing(scene, rcb);
            let rc_bond_obj_id = w.reserve_ids(1);
            let mut syn_bond = SceneBond::new(rcb.id, AtomId(0), AtomId(0), rcb.order);
            syn_bond.color.clone_from(&rcb.color);
            let eb = ExportBond {
                bond: syn_bond,
                dative: is_haptic,
                zero_order: None,
            };
            w.bond_ext(&eb, rc_bond_obj_id, multi_node_id, ext_obj_id)?;
            all_bond_obj_ids.insert(rcb.id, rc_bond_obj_id);
            report.ring_crossing_bonds += 1;
            if is_haptic {
                report.warn(
                    "ring_crossing_haptic_dative",
                    format!(
                        "Exported η-organometallic ring-crossing bond `{}` to `{}` via CDX MultiAttachment centroid + dative bond",
                        rcb.id, rcb.external_atom
                    ),
                    Some(rcb.id.to_string()),
                );
            } else {
                report.warn(
                    "ring_crossing_markush_attachment",
                    format!(
                        "Exported Markush variable-attachment ring-crossing bond `{}` via CDX MultiAttachment node",
                        rcb.id
                    ),
                    Some(rcb.id.to_string()),
                );
            }
        }
        w.tags.end();

        if !frag_atoms.is_empty() {
            let n = frag_atoms.len() as f64;
            exported_fragments.push((
                frag_obj_id,
                Point2D::new(sum_x / n, sum_y / n),
                frag_atoms,
            ));
        }
    }

    let mut step_links = Vec::with_capacity(scene.arrows.len());
    for arrow in &scene.arrows {
        let ext_kind = ext_arrow_kinds.get(&arrow.id).copied();
        step_links.push(w.arrow(arrow, ext_kind)?);
    }
    assign_fragments_to_reaction_steps(
        &scene.arrows,
        &exported_fragments,
        &mut step_links,
        &mut report,
    );

    for tb in &scene.text_boxes {
        let ext = (tb.bg_fill_hex.is_some() || tb.padding_pt != 0.0).then(|| Extension::Text {
            bg_fill_hex: tb.bg_fill_hex.clone(),
            padding_pt: tb.padding_pt,
        });
        let _ = w.text_box(tb, ext.as_ref())?;
    }
    report.reaction_steps = w.reaction_scheme(&step_links)?;
    for shape in &scene.shapes {
        w.scheme_shape(shape)?;
        report.graphic_shapes += 1;
    }
    for ext_shape in &ext_shapes {
        w.extended_bracket_shape(ext_shape)?;
        report.graphic_shapes += 1;
    }
    for bracket in &scene_polymer_brackets(scene) {
        w.polymer_bracket(scene, bracket, &all_atom_obj_ids, &all_bond_obj_ids)?;
    }
    for rf in &scene.ring_fills {
        w.ring_fill(scene, rf, &all_atom_obj_ids)?;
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
    Ok((doc.out, report))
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

    /// Sequence of little-endian 32-bit object IDs (`CDXObjectIDArray`).
    fn object_id_array(&self, tag: u16) -> Result<Option<Vec<u32>>, ImportError> {
        let Some(data) = self.prop(tag) else {
            return Ok(None);
        };
        if !data.len().is_multiple_of(4) {
            return Err(self.malformed(tag));
        }
        Ok(Some(
            data.as_chunks::<4>()
                .0
                .iter()
                .map(|b| u32::from_le_bytes(*b))
                .collect(),
        ))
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
    import_cdx_with_report(bytes).map(|(scene, _)| scene)
}

/// Reads a binary CDX document into a validated [`SceneGraph`] together with a [`CdxCompatReport`]
/// detailing enhanced stereochemistry centers, resolved `OBJ_REACTION_STEP` reactant/product/agent
/// links, Markush / η-organometallic ring-crossing bonds, multi-attachment linkers, and graphics.
pub fn import_cdx_with_report(bytes: &[u8]) -> Result<(SceneGraph, CdxCompatReport), ImportError> {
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

struct CdxReactionStep {
    reactant_ids: Vec<u32>,
    product_ids: Vec<u32>,
    arrow_ids: Vec<u32>,
    above_ids: Vec<u32>,
    below_ids: Vec<u32>,
}

struct CdxBracketGraphic {
    obj_id: u32,
    kind: BracketKind,
    bbox_yup: Option<(f64, f64, f64, f64)>,
}

struct PendingBracketGroup {
    enclosed_obj_ids: Vec<u32>,
    graphic_ids: Vec<u32>,
    crossing_bond_ids: Vec<u32>,
    usage: Option<i64>,
    repeat_pattern_code: Option<i64>,
    repeat_count: Option<f64>,
    sru_label: Option<String>,
    ext: Option<Extension>,
}

struct PendingRingFill {
    basis_obj_ids: Vec<u32>,
    fill_hex: String,
    opacity: f32,
}

struct SceneReader {
    scene: SceneGraph,
    report: CdxCompatReport,
    /// Node ids of each fragment, in traversal order. Ids only need to be unique per container.
    fragment_nodes: Vec<BTreeMap<u32, AtomId>>,
    /// Maps fragment CDX object ID -> all [`AtomId`]s inside that fragment.
    fragment_atoms_by_id: BTreeMap<u32, Vec<AtomId>>,
    /// Maps CDX `NODE_MULTI_ATTACHMENT` / `NODE_VARIABLE_ATTACHMENT` node ID -> target ring node IDs.
    multi_attachment_nodes: BTreeMap<u32, Vec<u32>>,
    /// Enhanced stereochemistry (`0x0435`/`0x0436`) grouped by [`EnhancedStereoKind`].
    enhanced_stereo: BTreeMap<EnhancedStereoKind, Vec<AtomId>>,
    /// Multi-attachment linkers (`-OCH2-`, `-CONH-`, etc.) plus optional raw CDX `PROP_BOND_ORDERING`.
    multi_linkers: Vec<(MultiAttachmentLinker, Vec<u32>)>,
    /// Extended arrow styles (`NoReaction`, `Dashed`, `Convergent`, `UnequalEquilibrium`).
    ext_arrow_kinds: BTreeMap<ArrowId, ExtendedArrowKind>,
    /// Extended bracket shapes (`TransitionStateBracket`, `ChargedBracket`).
    ext_shapes: Vec<ExtendedSchemeShape>,
    /// Indices into `scene.shapes` imported from foreign CDX coordinates (requiring scale+shift).
    foreign_shape_indices: Vec<usize>,
    /// First node carrying each id anywhere in the document.
    all_nodes: BTreeMap<u32, AtomId>,
    /// First bond carrying each id anywhere in the document.
    all_bonds: BTreeMap<u32, BondId>,
    bond_pairs: BTreeSet<(AtomId, AtomId)>,
    coordination_bonds: Vec<CoordinationBond>,
    arrow_objects: BTreeSet<u32>,
    /// Arrow type of the legacy graphic replaced by each arrow object.
    superseded_types: BTreeMap<u32, i64>,
    /// Maps legacy superseded graphic id -> replacing arrow object id.
    superseded_redirect: BTreeMap<u32, u32>,
    arrow_index: BTreeMap<u32, usize>,
    pending_labels: Vec<(u32, LabelSide, TextBox)>,
    pending_text_boxes: Vec<(u32, TextBox)>,
    reaction_steps: Vec<CdxReactionStep>,
    bracket_graphics: Vec<CdxBracketGraphic>,
    pending_brackets: Vec<PendingBracketGroup>,
    pending_ring_fills: Vec<PendingRingFill>,
    fonts: Fonts,
    colors: Vec<[u8; 3]>,
    page_origin: Option<Point2D>,
    total_atoms: usize,
    total_bonds: usize,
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
            report: CdxCompatReport::default(),
            fragment_nodes: Vec::new(),
            fragment_atoms_by_id: BTreeMap::new(),
            multi_attachment_nodes: BTreeMap::new(),
            enhanced_stereo: BTreeMap::new(),
            multi_linkers: Vec::new(),
            ext_arrow_kinds: BTreeMap::new(),
            ext_shapes: Vec::new(),
            foreign_shape_indices: Vec::new(),
            all_nodes: BTreeMap::new(),
            all_bonds: BTreeMap::new(),
            bond_pairs: BTreeSet::new(),
            coordination_bonds: Vec::new(),
            arrow_objects: BTreeSet::new(),
            superseded_types: BTreeMap::new(),
            superseded_redirect: BTreeMap::new(),
            arrow_index: BTreeMap::new(),
            pending_labels: Vec::new(),
            pending_text_boxes: Vec::new(),
            reaction_steps: Vec::new(),
            bracket_graphics: Vec::new(),
            pending_brackets: Vec::new(),
            pending_ring_fills: Vec::new(),
            fonts: table(PROP_FONT_TABLE).map_or_else(|| Ok(Fonts::default()), Fonts::parse)?,
            colors: table(PROP_COLOR_TABLE).map_or_else(|| Ok(Vec::new()), parse_color_table)?,
            page_origin: None,
            total_atoms: 0,
            total_bonds: 0,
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

    /// Hex color for any explicit background/fill palette index, preserving black and white.
    fn color_hex_any(&self, index: i64) -> Option<String> {
        match index {
            0 => Some("#000000".to_owned()),
            1 => Some("#ffffff".to_owned()),
            n => {
                let slot = usize::try_from(n).ok()?.checked_sub(2)?;
                let [r, g, b] = *self.colors.get(slot)?;
                Some(format!("#{r:02x}{g:02x}{b:02x}"))
            }
        }
    }

    // --- Pass 1: atoms ---------------------------------------------------------------------------

    fn collect_atoms(&mut self, container: &Object<'_>) -> Result<(), ImportError> {
        let fragment = (container.tag == OBJ_FRAGMENT).then(|| {
            self.fragment_nodes.push(BTreeMap::new());
            self.fragment_nodes.len() - 1
        });
        for child in &container.children {
            if child.tag == OBJ_NODE {
                self.import_atom(child, fragment, container.id)?;
            } else if is_container(child.tag) {
                self.collect_atoms(child)?;
            }
        }
        Ok(())
    }

    fn import_atom(
        &mut self,
        obj: &Object<'_>,
        fragment: Option<usize>,
        container_obj_id: u32,
    ) -> Result<(), ImportError> {
        if matches!(
            obj.int(PROP_NODE_TYPE)?,
            Some(NODE_MULTI_ATTACHMENT | NODE_VARIABLE_ATTACHMENT)
        ) {
            let targets = obj
                .object_id_array(PROP_ATOM_ATTACHMENTS)?
                .or(obj.object_id_array(PROP_BASIS_OBJECTS)?)
                .unwrap_or_default();
            if obj.id != 0 && targets.len() >= 3 {
                self.multi_attachment_nodes.insert(obj.id, targets);
                return Ok(());
            }
        }
        if self.total_atoms >= MAX_IMPORT_ATOMS || self.scene.atoms.len() >= MAX_IMPORT_ATOMS {
            return Err(limit(format!("atom count exceeds {MAX_IMPORT_ATOMS}")));
        }
        self.total_atoms += 1;
        let id = AtomId(self.scene.atoms.len() as u64 + 1);
        let mut node = self.read_node(obj, id)?;
        if !node.has_position {
            return Err(invalid(format!("node {} has no 2D position", obj.id)));
        }

        if let Some(est_code) = obj.int(PROP_ENHANCED_STEREO_TYPE)? {
            let raw_grp = obj.int(PROP_ENHANCED_STEREO_GROUP_NUM)?.unwrap_or(1);
            let group_id = u16::try_from(raw_grp.clamp(1, i64::from(u16::MAX))).unwrap_or(1);
            let est_kind = match est_code {
                2 => Some(EnhancedStereoKind::Abs),
                3 => Some(EnhancedStereoKind::Or { group_id }),
                4 => Some(EnhancedStereoKind::And { group_id }),
                _ => None,
            };
            if let Some(kind) = est_kind {
                self.enhanced_stereo.entry(kind).or_default().push(id);
                self.report.enhanced_stereo_atoms += 1;
            }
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
        if fragment.is_some() && container_obj_id != 0 {
            self.fragment_atoms_by_id
                .entry(container_obj_id)
                .or_default()
                .push(id);
        }

        if let (Some(frag), Some(formula)) = (obj.child(OBJ_FRAGMENT), node.label.clone()) {
            match self.read_subgraph_or_linker(frag, node.atom.position)? {
                SubgraphKind::Single(internal_subgraph) => {
                    node.label = None;
                    node.atom.element = "*".to_owned();
                    node.atom.label_override = None;
                    let (collapsed, auto_rtl) = match obj.extension() {
                        Some(Extension::Superatom {
                            collapsed,
                            auto_rtl,
                        }) => (collapsed, auto_rtl),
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
                SubgraphKind::MultiLinker {
                    atoms,
                    bonds,
                    attachment_atoms,
                } => {
                    let raw_outer = obj.object_id_array(PROP_BOND_ORDERING)?.unwrap_or_default();
                    self.multi_linkers.push((
                        MultiAttachmentLinker {
                            placeholder_atom: id,
                            label: formula.clone(),
                            atoms,
                            bonds,
                            attachment_atoms,
                            outer_bonds: Vec::new(),
                        },
                        raw_outer,
                    ));
                    self.report.multi_attachment_linkers += 1;
                    self.report.warn(
                        "multi_attachment_linker",
                        format!(
                            "Preserved multi-attachment linker `{formula}` on placeholder atom `{id}`"
                        ),
                        Some(id.to_string()),
                    );
                }
            }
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

    /// Reads the structure behind a named group. Single-attachment groups become a
    /// [`SuperatomSubgraph`]; multi-attachment linkers (`-OCH2-`, `-CONH-`, peptide residues) keep
    /// their full internal chemical subgraph and ordered attachment points in [`SubgraphKind::MultiLinker`].
    fn read_subgraph_or_linker(
        &mut self,
        frag: &Object<'_>,
        anchor: Point2D,
    ) -> Result<SubgraphKind, ImportError> {
        let mut atoms = Vec::new();
        let mut ids: BTreeMap<u32, AtomId> = BTreeMap::new();
        let mut external: BTreeSet<u32> = BTreeSet::new();
        let mut external_doc_order: Vec<u32> = Vec::new();
        for child in frag.children.iter().filter(|c| c.tag == OBJ_NODE) {
            if child.int(PROP_NODE_TYPE)? == Some(NODE_EXTERNAL_POINT) {
                external.insert(child.id);
                external_doc_order.push(child.id);
                continue;
            }
            if self.total_atoms >= MAX_IMPORT_ATOMS {
                return Err(limit(format!("atom count exceeds {MAX_IMPORT_ATOMS}")));
            }
            self.total_atoms += 1;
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
            if self.total_atoms >= MAX_IMPORT_ATOMS {
                return Err(limit(format!("atom count exceeds {MAX_IMPORT_ATOMS}")));
            }
            self.total_atoms += 1;
            atoms.push(SceneAtom::new(AtomId(1), "*", 0.0, 0.0));
        }

        let mut bonds: Vec<SceneBond> = Vec::new();
        let mut pairs = BTreeSet::new();
        let mut distinct_attachments = BTreeSet::new();
        let mut ext_to_internal: BTreeMap<u32, AtomId> = BTreeMap::new();
        for child in frag.children.iter().filter(|c| c.tag == OBJ_BOND) {
            let (begin, end) = bond_endpoints(child)?;
            match (external.contains(&begin), external.contains(&end)) {
                (true, true) => continue,
                (true, false) => {
                    if let Some(&aid) = ids.get(&end) {
                        distinct_attachments.insert(aid);
                        ext_to_internal.insert(begin, aid);
                    }
                }
                (false, true) => {
                    if let Some(&aid) = ids.get(&begin) {
                        distinct_attachments.insert(aid);
                        ext_to_internal.insert(end, aid);
                    }
                }
                (false, false) => {
                    if self.total_bonds >= MAX_IMPORT_BONDS {
                        return Err(limit(format!("bond count exceeds {MAX_IMPORT_BONDS}")));
                    }
                    self.total_bonds += 1;
                    let (Some(&a), Some(&b)) = (ids.get(&begin), ids.get(&end)) else {
                        return Err(invalid(format!(
                            "bond {} references an unknown node",
                            child.id
                        )));
                    };
                    let id = BondId(bonds.len() as u64 + 1);
                    let (bond, _) = self.read_bond(child, id, a, b, &mut pairs)?;
                    bonds.push(bond);
                }
            }
        }
        if distinct_attachments.len() > 1 {
            let conn_order = frag
                .object_id_array(PROP_CONNECTION_ORDER)?
                .unwrap_or(external_doc_order);
            let mut attachment_atoms = Vec::new();
            for ext_id in conn_order {
                if let Some(&aid) = ext_to_internal.get(&ext_id) {
                    attachment_atoms.push(aid);
                }
            }
            for &aid in &distinct_attachments {
                if !attachment_atoms.contains(&aid) {
                    attachment_atoms.push(aid);
                }
            }
            return Ok(SubgraphKind::MultiLinker {
                atoms,
                bonds,
                attachment_atoms,
            });
        }
        Ok(SubgraphKind::Single(SuperatomSubgraph {
            internal_attachment_atom: distinct_attachments
                .first()
                .copied()
                .unwrap_or(atoms[0].id),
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
                        if child.id != 0 {
                            self.superseded_redirect.insert(child.id, target);
                        }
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
                    if let Some((arrow, ext_kind)) = self.read_arrow_object(child)? {
                        self.push_arrow(child, arrow, ext_kind)?;
                    }
                }
                OBJ_GRAPHIC => {
                    let gtype = child.int(PROP_GRAPHIC_TYPE)?;
                    if gtype == Some(GRAPHIC_BRACKET) {
                        if let Some(Extension::ExtShape { shape }) = child.extension() {
                            let sid = ShapeId((self.scene.shapes.len() + self.ext_shapes.len() + 1) as u64);
                            self.ext_shapes.push(ExtendedSchemeShape {
                                id: sid,
                                kind: shape,
                            });
                            self.report.graphic_shapes += 1;
                        } else {
                            if self.bracket_graphics.len() >= MAX_BRACKETS {
                                return Err(limit(format!(
                                    "bracket graphic count exceeds {MAX_BRACKETS}"
                                )));
                            }
                            let kind = match child.int(PROP_BRACKET_TYPE)? {
                                Some(0 | 5) => BracketKind::Round,
                                Some(2 | 4) => BracketKind::Curly,
                                _ => BracketKind::Square,
                            };
                            let bbox_yup = child.coords(PROP_BOUNDING_BOX)?.map(
                                |[top, left, bottom, right]| {
                                    (
                                        left.min(right),
                                        (-top).min(-bottom),
                                        left.max(right),
                                        (-top).max(-bottom),
                                    )
                                },
                            );
                            self.bracket_graphics.push(CdxBracketGraphic {
                                obj_id: child.id,
                                kind,
                                bbox_yup,
                            });
                        }
                    } else if matches!(gtype, Some(GRAPHIC_RECTANGLE | GRAPHIC_OVAL)) {
                        self.import_shape_graphic(child, gtype == Some(GRAPHIC_OVAL))?;
                    } else if child.prop(PROP_BASIS_OBJECTS).is_some()
                        && child.prop(PROP_ARROW_TYPE).is_none()
                        && (child.prop(PROP_BACKGROUND_COLOR).is_some()
                            || matches!(child.extension(), Some(Extension::RingFill { .. })))
                    {
                        self.import_ring_fill_object(child)?;
                    } else if gtype == Some(GRAPHIC_ARC)
                        && child.int(PROP_ARROW_TYPE)?.unwrap_or(0) == 0
                    {
                        self.import_arc_bracket_graphic(child)?;
                    } else {
                        let duplicate =
                            superseded_by(child)?.is_some_and(|id| self.arrow_objects.contains(&id));
                        if !duplicate && let Some((arrow, ext_kind)) = read_arrow_graphic(child)? {
                            self.push_arrow(child, arrow, ext_kind)?;
                        }
                    }
                }
                OBJ_REACTION_SCHEME => {
                    for step in &child.children {
                        if step.tag == OBJ_REACTION_STEP {
                            self.import_reaction_step(step)?;
                        }
                    }
                }
                OBJ_REACTION_STEP => self.import_reaction_step(child)?,
                OBJ_BRACKETED_GROUP => {
                    self.import_bracketed_group(child)?;
                    self.collect_rest(child, fragment, next_fragment)?;
                }
                tag if is_container(tag) => self.collect_rest(child, fragment, next_fragment)?,
                _ => {}
            }
        }
        Ok(())
    }

    fn import_reaction_step(&mut self, obj: &Object<'_>) -> Result<(), ImportError> {
        let reactant_ids = obj
            .object_id_array(PROP_REACTION_STEP_REACTANTS)?
            .unwrap_or_default();
        let product_ids = obj
            .object_id_array(PROP_REACTION_STEP_PRODUCTS)?
            .unwrap_or_default();
        let arrow_ids = obj
            .object_id_array(PROP_REACTION_STEP_ARROWS)?
            .unwrap_or_default();
        let above_ids = obj
            .object_id_array(PROP_REACTION_STEP_OBJECTS_ABOVE)?
            .unwrap_or_default();
        let below_ids = obj
            .object_id_array(PROP_REACTION_STEP_OBJECTS_BELOW)?
            .unwrap_or_default();
        if !arrow_ids.is_empty()
            || !reactant_ids.is_empty()
            || !product_ids.is_empty()
        {
            self.report.reaction_steps += 1;
            self.reaction_steps.push(CdxReactionStep {
                reactant_ids,
                product_ids,
                arrow_ids,
                above_ids,
                below_ids,
            });
        }
        Ok(())
    }

    fn import_shape_graphic(&mut self, obj: &Object<'_>, is_oval: bool) -> Result<(), ImportError> {
        let id = ShapeId(self.scene.shapes.len() as u64 + 1);
        if let Some(Extension::Shape { shape }) = obj.extension() {
            self.scene.shapes.push(SchemeShape { id, kind: shape });
            self.report.graphic_shapes += 1;
            return Ok(());
        }
        let Some([top, left, bottom, right]) = obj.coords(PROP_BOUNDING_BOX)? else {
            return Ok(());
        };
        let min = Point2D::new(left.min(right), (-top).min(-bottom));
        let max = Point2D::new(left.max(right), (-top).max(-bottom));
        let w = (max.x - min.x).abs();
        let h = (max.y - min.y).abs();
        let stroke_hex = self.color(obj)?.unwrap_or_else(|| "#000000".to_owned());
        let stroke_width_pt = obj
            .coords(PROP_LINE_WIDTH)?
            .map(|[lw]| lw)
            .filter(|lw| lw.is_finite() && *lw >= 0.0)
            .unwrap_or(0.75);
        let rtype = obj.int(PROP_RECTANGLE_TYPE)?.unwrap_or(0) as u16;
        let otype = obj.int(PROP_OVAL_TYPE)?.unwrap_or(0) as u16;
        let is_filled = if is_oval {
            otype & OVAL_TYPE_FILLED != 0 || obj.prop(PROP_BACKGROUND_COLOR).is_some()
        } else {
            rtype & RECT_TYPE_FILLED != 0 || obj.prop(PROP_BACKGROUND_COLOR).is_some()
        };
        let fill_hex = if is_filled {
            obj.int(PROP_BACKGROUND_COLOR)?
                .and_then(|idx| self.color_hex_any(idx))
        } else {
            None
        };
        let corner_radius_pt = if is_oval {
            self.report.warn(
                "oval_graphic_imported",
                format!(
                    "Imported CDX Oval graphic (id {}) as capsule-rounded CalloutBox",
                    obj.id
                ),
                Some(id.to_string()),
            );
            0.5 * w.min(h)
        } else if rtype & RECT_TYPE_ROUND_EDGE != 0 {
            4.0_f64.min(0.5 * w.min(h))
        } else {
            0.0
        };
        self.scene.shapes.push(SchemeShape {
            id,
            kind: SchemeShapeKind::CalloutBox {
                min,
                max,
                stroke_hex,
                fill_hex,
                stroke_width_pt,
                corner_radius_pt,
                top_badge: None,
            },
        });
        self.foreign_shape_indices.push(self.scene.shapes.len() - 1);
        self.report.graphic_shapes += 1;
        Ok(())
    }

    fn import_arc_bracket_graphic(&mut self, obj: &Object<'_>) -> Result<(), ImportError> {
        let id = ShapeId(self.scene.shapes.len() as u64 + 1);
        if let Some(Extension::Shape { shape }) = obj.extension() {
            self.scene.shapes.push(SchemeShape { id, kind: shape });
            self.report.graphic_shapes += 1;
            return Ok(());
        }
        let Some([first_y, first_x, second_y, second_x]) = obj.coords(PROP_BOUNDING_BOX)? else {
            return Ok(());
        };
        let p0 = Point2D::new(first_x, -first_y);
        let center = Point2D::new(second_x, -second_y);
        let radius_pt = (p0.x - center.x).hypot(p0.y - center.y);
        if !radius_pt.is_finite() || radius_pt <= 1e-3 {
            return Ok(());
        }
        let start_deg = (p0.y - center.y).atan2(p0.x - center.x).to_degrees();
        let sweep = obj
            .int(PROP_ANGULAR_SIZE)?
            .map(|t| t as f64 / 10.0)
            .filter(|s| s.is_finite() && s.abs() > 0.0 && s.abs() <= 360.0)
            .unwrap_or(90.0);
        let stroke_hex = self.color(obj)?.unwrap_or_else(|| "#000000".to_owned());
        let stroke_width_pt = obj
            .coords(PROP_LINE_WIDTH)?
            .map(|[lw]| lw)
            .filter(|lw| lw.is_finite() && *lw > 0.0)
            .unwrap_or(0.75);
        self.scene.shapes.push(SchemeShape {
            id,
            kind: SchemeShapeKind::ArcBracket {
                center,
                radius_pt,
                start_deg,
                end_deg: start_deg + sweep,
                stroke_hex,
                stroke_width_pt,
            },
        });
        self.foreign_shape_indices.push(self.scene.shapes.len() - 1);
        self.report.graphic_shapes += 1;
        Ok(())
    }

    fn import_bracketed_group(&mut self, obj: &Object<'_>) -> Result<(), ImportError> {
        if self.pending_brackets.len() >= MAX_IMPORT_BRACKETS {
            return Err(limit(format!(
                "bracketed group count exceeds {MAX_IMPORT_BRACKETS}"
            )));
        }
        let enclosed_obj_ids = obj
            .object_id_array(PROP_BRACKETED_OBJECTS)?
            .unwrap_or_default();
        let mut graphic_ids = Vec::new();
        let mut crossing_bond_ids = Vec::new();
        for child in &obj.children {
            if child.tag == OBJ_BRACKET_ATTACHMENT {
                if let Some(gid) = child.object_ref(PROP_BRACKET_GRAPHIC_ID)? {
                    graphic_ids.push(gid);
                }
                for cb in &child.children {
                    if cb.tag == OBJ_CROSSING_BOND
                        && let Some(bid) = cb.object_ref(PROP_BRACKET_BOND_ID)?
                    {
                        crossing_bond_ids.push(bid);
                    }
                }
            }
        }
        let usage = obj.int(PROP_BRACKET_USAGE)?;
        let repeat_pattern_code = obj.int(PROP_POLYMER_REPEAT_PATTERN)?;
        let repeat_count = obj.prop(PROP_BRACKET_REPEAT_COUNT).and_then(|d| {
            let arr: [u8; 8] = d.try_into().ok()?;
            let val = f64::from_le_bytes(arr);
            (val.is_finite() && val >= 0.0).then_some(val)
        });
        let sru_label = obj
            .prop(PROP_BRACKET_SRU_LABEL)
            .and_then(|d| self.fonts.decode_plain(d).ok())
            .filter(|s| !s.is_empty());
        let ext = obj
            .extension()
            .filter(|e| matches!(e, Extension::Bracket { .. }));
        self.pending_brackets.push(PendingBracketGroup {
            enclosed_obj_ids,
            graphic_ids,
            crossing_bond_ids,
            usage,
            repeat_pattern_code,
            repeat_count,
            sru_label,
            ext,
        });
        Ok(())
    }

    fn import_ring_fill_object(&mut self, obj: &Object<'_>) -> Result<(), ImportError> {
        if self.pending_ring_fills.len() >= MAX_IMPORT_RING_FILLS {
            return Err(limit(format!(
                "ring fill count exceeds {MAX_IMPORT_RING_FILLS}"
            )));
        }
        let Some(basis_obj_ids) = obj.object_id_array(PROP_BASIS_OBJECTS)? else {
            return Ok(());
        };
        let fill_hex = obj
            .int(PROP_BACKGROUND_COLOR)?
            .and_then(|idx| self.color_hex_any(idx))
            .or_else(|| {
                obj.int(PROP_FOREGROUND_COLOR)
                    .ok()
                    .flatten()
                    .and_then(|idx| self.color_hex_any(idx))
            });
        let Some(fill_hex) = fill_hex else {
            return Ok(());
        };
        let opacity = match obj.extension() {
            Some(Extension::RingFill { opacity })
                if opacity.is_finite() && (0.0..=1.0).contains(&opacity) =>
            {
                opacity
            }
            _ => 0.25,
        };
        self.pending_ring_fills.push(PendingRingFill {
            basis_obj_ids,
            fill_hex,
            opacity,
        });
        Ok(())
    }

    fn import_bond(&mut self, obj: &Object<'_>, fragment: Option<usize>) -> Result<(), ImportError> {
        if self.total_bonds >= MAX_IMPORT_BONDS || self.scene.bonds.len() >= MAX_IMPORT_BONDS {
            return Err(limit(format!("bond count exceeds {MAX_IMPORT_BONDS}")));
        }
        self.total_bonds += 1;
        let (begin, end) = bond_endpoints(obj)?;
        let resolve_atom = |id: u32| {
            fragment
                .and_then(|slot| self.fragment_nodes[slot].get(&id))
                .or_else(|| self.all_nodes.get(&id))
                .copied()
        };
        if let Some((ring_node_ids, ext_atom)) = self
            .multi_attachment_nodes
            .get(&begin)
            .and_then(|r| resolve_atom(end).map(|ext| (r.clone(), ext)))
            .or_else(|| {
                self.multi_attachment_nodes
                    .get(&end)
                    .and_then(|r| resolve_atom(begin).map(|ext| (r.clone(), ext)))
            })
        {
            let mut ring_atom_ids = Vec::with_capacity(ring_node_ids.len());
            for nid in ring_node_ids {
                if let Some(aid) = resolve_atom(nid)
                    && !ring_atom_ids.contains(&aid)
                {
                    ring_atom_ids.push(aid);
                }
            }
            if ring_atom_ids.len() >= 3 {
                let (order, _) = bond_order(obj)?;
                let rc_id = BondId(
                    (self.scene.bonds.len() + self.scene.ring_crossing_bonds.len() + 10_001) as u64,
                );
                if obj.id != 0 {
                    self.all_bonds.entry(obj.id).or_insert(rc_id);
                }
                self.scene.ring_crossing_bonds.push(RingCrossingBond {
                    id: rc_id,
                    ring_atom_ids,
                    external_atom: ext_atom,
                    order,
                    color: self.color(obj)?,
                });
                self.report.ring_crossing_bonds += 1;
                return Ok(());
            }
        }
        let resolve = |id: u32| {
            resolve_atom(id)
                .ok_or_else(|| invalid(format!("bond {} references unknown node {id}", obj.id)))
        };
        let (a, b) = (resolve(begin)?, resolve(end)?);
        let id = BondId(self.scene.bonds.len() as u64 + 1);
        let mut pairs = std::mem::take(&mut self.bond_pairs);
        let res = self.read_bond(obj, id, a, b, &mut pairs);
        self.bond_pairs = pairs;
        let (bond, coord) = res?;
        if obj.id != 0 {
            self.all_bonds.entry(obj.id).or_insert(id);
        }
        if let Some(cb) = coord {
            self.coordination_bonds.push(cb);
        }
        self.scene.bonds.push(bond);
        Ok(())
    }

    fn read_bond(
        &self,
        obj: &Object<'_>,
        id: BondId,
        a: AtomId,
        b: AtomId,
        pairs: &mut BTreeSet<(AtomId, AtomId)>,
    ) -> Result<(SceneBond, Option<CoordinationBond>), ImportError> {
        if a == b {
            return Err(invalid(format!("bond {} connects a node to itself", obj.id)));
        }
        if !pairs.insert((a.min(b), a.max(b))) {
            return Err(invalid(format!("bond {} duplicates an existing bond", obj.id)));
        }
        let (order, bond_kind) = bond_order(obj)?;
        let is_dative = bond_kind == CdxBondKind::Dative;
        let mut side = match obj.int(PROP_DOUBLE_POSITION)? {
            Some(256) => DoubleBondOffset::Center,
            Some(257) => DoubleBondOffset::Right,
            Some(258) => DoubleBondOffset::Left,
            _ => DoubleBondOffset::Auto,
        };
        let bond_ext = obj.extension();
        let (ext_undercut, ext_zero_order) = match bond_ext {
            Some(Extension::Bond {
                front_undercut,
                zero_order,
            }) => (front_undercut, zero_order),
            _ => (false, None),
        };
        let display_prop = obj.int(PROP_BOND_DISPLAY)?;
        let zero_order = ext_zero_order.or_else(|| {
            (bond_kind == CdxBondKind::ZeroOrder).then(|| {
                if display_prop == Some(13) {
                    ZeroOrderStyle::Dotted
                } else {
                    ZeroOrderStyle::Dashed
                }
            })
        });
        let (stereo, reversed) = if is_dative {
            (BondStereo::None, false)
        } else if zero_order.is_some() {
            (BondStereo::Dashed, false)
        } else {
            match display_prop {
                Some(1 | 13 | 14) => (BondStereo::Dashed, false),
                Some(2 | 3) => (BondStereo::HashedWedge, false),
                Some(4) => (BondStereo::HashedWedge, true),
                Some(5) => (BondStereo::Bold, false),
                Some(6 | 9) => (BondStereo::SolidWedge, false),
                Some(7 | 10) => (BondStereo::SolidWedge, true),
                Some(8 | 11) => (BondStereo::Wavy, false),
                Some(12) => (BondStereo::Wavy, true),
                None | Some(0) => {
                    let has_crossing = obj
                        .prop(PROP_BOND_CROSSING_BONDS)
                        .is_some_and(|d| !d.is_empty());
                    if ext_undercut || has_crossing {
                        (BondStereo::FrontUndercut, false)
                    } else {
                        (BondStereo::None, false)
                    }
                }
                _ => (BondStereo::None, false),
            }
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
        let coord = if is_dative {
            Some(CoordinationBond::Dative {
                from_atom: a,
                to_metal: b,
            })
        } else {
            zero_order.map(|style| CoordinationBond::ZeroOrder { a, b, style })
        };
        Ok((bond, coord))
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
        if self.pending_text_boxes.len() + self.pending_labels.len() >= MAX_IMPORT_TEXT_BOXES {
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
        self.pending_text_boxes.push((obj.id, tb));
        Ok(())
    }

    fn push_arrow(
        &mut self,
        obj: &Object<'_>,
        mut arrow: SchemeArrow,
        mut ext_kind: Option<ExtendedArrowKind>,
    ) -> Result<(), ImportError> {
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
            apply_arrow_extension(&mut arrow, &mut ext_kind, ext);
        }
        if let Some(ek) = ext_kind {
            self.ext_arrow_kinds.insert(arrow.id, ek);
        }
        if obj.id != 0 {
            self.arrow_index.insert(obj.id, self.scene.arrows.len());
        }
        self.scene.arrows.push(arrow);
        Ok(())
    }

    fn read_arrow_object(
        &self,
        obj: &Object<'_>,
    ) -> Result<Option<(SchemeArrow, Option<ExtendedArrowKind>)>, ImportError> {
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
        let nogo = obj
            .int(PROP_ARROW_NOGO)?
            .is_some_and(|v| v == i64::from(ARROW_NOGO_CROSS) || v == i64::from(ARROW_NOGO_HASH));
        let dashed = obj
            .int(PROP_LINE_TYPE)?
            .is_some_and(|v| (v as u16) & LINE_TYPE_DASHED != 0);
        let unequal_eq = obj
            .int(PROP_ARROW_EQUILIBRIUM_RATIO)?
            .is_some_and(|r| r > 0 && r != 100);

        if sweep != 0.0 {
            let ek = if nogo {
                Some(ExtendedArrowKind::NoReaction)
            } else if dashed {
                Some(ExtendedArrowKind::Dashed)
            } else {
                None
            };
            return Ok(curved_arrow(start, end, sweep, is_half(style)).map(|a| (a, ek)));
        }

        let legacy = self.superseded_types.get(&obj.id).copied().unwrap_or(0);
        let head_type = obj.int(PROP_HEAD_TYPE)?.unwrap_or(1);
        let spaced = obj.int(PROP_SHAFT_SPACING)?.is_some_and(|s| s > 0);
        let kind = match (head_style, tail_style) {
            _ if legacy & ARROW_RETROSYNTHETIC != 0 => ArrowKind::Retrosynthetic,
            _ if legacy & ARROW_EQUILIBRIUM != 0 || unequal_eq => ArrowKind::Equilibrium,
            (Some(h), Some(t)) if is_half(h) && is_half(t) => ArrowKind::Equilibrium,
            (Some(_), Some(_)) if spaced => ArrowKind::Equilibrium,
            (Some(_), Some(_)) => ArrowKind::Resonance,
            _ if head_type == 3 && spaced => ArrowKind::Retrosynthetic,
            _ if head_type == 2 => ArrowKind::BlockWide,
            _ => ArrowKind::Straight,
        };
        let ext_kind = if nogo || (legacy & ARROW_NO_GO_LEGACY != 0) {
            Some(ExtendedArrowKind::NoReaction)
        } else if unequal_eq && kind == ArrowKind::Equilibrium {
            Some(ExtendedArrowKind::UnequalEquilibrium)
        } else if dashed {
            Some(ExtendedArrowKind::Dashed)
        } else {
            None
        };
        Ok(new_arrow(kind, start, end).map(|a| (a, ext_kind)))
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

    fn finish(mut self) -> Result<(SceneGraph, CdxCompatReport), ImportError> {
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

        // Attach foreign `OBJ_REACTION_STEP` condition texts that were not already claimed by
        // `Extension::ArrowLabel`, and resolve reactant/product/agent fragment/atom links.
        let pending_texts = std::mem::take(&mut self.pending_text_boxes);
        let mut text_by_obj_id: BTreeMap<u32, usize> = BTreeMap::new();
        for (idx, &(obj_id, _)) in pending_texts.iter().enumerate() {
            if obj_id != 0 {
                text_by_obj_id.entry(obj_id).or_insert(idx);
            }
        }
        let resolve_step_atoms = |obj_ids: &[u32],
                                  frag_map: &BTreeMap<u32, Vec<AtomId>>,
                                  node_map: &BTreeMap<u32, AtomId>|
         -> Vec<AtomId> {
            let mut out = Vec::new();
            let mut seen = BTreeSet::new();
            for &oid in obj_ids {
                if let Some(f_atoms) = frag_map.get(&oid) {
                    for &aid in f_atoms {
                        if seen.insert(aid) {
                            out.push(aid);
                        }
                    }
                } else if let Some(&aid) = node_map.get(&oid)
                    && seen.insert(aid)
                {
                    out.push(aid);
                }
            }
            out
        };
        let mut claimed_texts: BTreeSet<usize> = BTreeSet::new();
        for step in std::mem::take(&mut self.reaction_steps) {
            let arrow_idx = step.arrow_ids.iter().find_map(|raw_id| {
                self.arrow_index.get(raw_id).copied().or_else(|| {
                    self.superseded_redirect
                        .get(raw_id)
                        .and_then(|target| self.arrow_index.get(target).copied())
                })
            });
            let summary = CdxReactionStepSummary {
                arrow_id: arrow_idx.map(|i| self.scene.arrows[i].id),
                reactant_atoms: resolve_step_atoms(
                    &step.reactant_ids,
                    &self.fragment_atoms_by_id,
                    &self.all_nodes,
                ),
                product_atoms: resolve_step_atoms(
                    &step.product_ids,
                    &self.fragment_atoms_by_id,
                    &self.all_nodes,
                ),
                above_agent_atoms: resolve_step_atoms(
                    &step.above_ids,
                    &self.fragment_atoms_by_id,
                    &self.all_nodes,
                ),
                below_agent_atoms: resolve_step_atoms(
                    &step.below_ids,
                    &self.fragment_atoms_by_id,
                    &self.all_nodes,
                ),
            };
            if summary.arrow_id.is_some()
                || !summary.reactant_atoms.is_empty()
                || !summary.product_atoms.is_empty()
                || !summary.above_agent_atoms.is_empty()
                || !summary.below_agent_atoms.is_empty()
            {
                self.report.reaction_step_links.push(summary);
            }
            let Some(arrow_idx) = arrow_idx else {
                continue;
            };
            for tid in step.above_ids {
                if let Some(&t_idx) = text_by_obj_id.get(&tid)
                    && claimed_texts.insert(t_idx)
                {
                    append_cdx_rich_text(
                        &mut self.scene.arrows[arrow_idx].above_label,
                        pending_texts[t_idx].1.content.clone(),
                    );
                }
            }
            for tid in step.below_ids {
                if let Some(&t_idx) = text_by_obj_id.get(&tid)
                    && claimed_texts.insert(t_idx)
                {
                    append_cdx_rich_text(
                        &mut self.scene.arrows[arrow_idx].below_label,
                        pending_texts[t_idx].1.content.clone(),
                    );
                }
            }
        }
        for (idx, (_, tb)) in pending_texts.into_iter().enumerate() {
            if !claimed_texts.contains(&idx) {
                self.scene.text_boxes.push(tb);
            }
        }
        for (i, tb) in self.scene.text_boxes.iter_mut().enumerate() {
            tb.id = TextBoxId(i as u64 + 1);
        }

        if !self.coordination_bonds.is_empty() {
            set_scene_coordination_bonds(&mut self.scene, &self.coordination_bonds);
        }
        if !self.enhanced_stereo.is_empty() {
            let groups: Vec<EnhancedStereoGroup> = std::mem::take(&mut self.enhanced_stereo)
                .into_iter()
                .map(|(kind, atom_ids)| EnhancedStereoGroup { kind, atom_ids })
                .collect();
            set_scene_enhanced_stereo(&mut self.scene, &groups);
        }
        if !self.ext_arrow_kinds.is_empty() {
            set_scene_extended_arrow_kinds(&mut self.scene, &self.ext_arrow_kinds);
        }

        // Resolve polymer / Markush brackets before scene coordinate transform.
        let mut brackets = Vec::new();
        let gfx_by_id: BTreeMap<u32, &CdxBracketGraphic> = self
            .bracket_graphics
            .iter()
            .filter(|g| g.obj_id != 0)
            .map(|g| (g.obj_id, g))
            .collect();
        let mut claimed_gfx: BTreeSet<u32> = BTreeSet::new();
        for (idx, pb) in self.pending_brackets.iter().enumerate() {
            let mut atom_ids = Vec::new();
            let mut seen_atoms = BTreeSet::new();
            for obj_id in &pb.enclosed_obj_ids {
                if let Some(&aid) = self.all_nodes.get(obj_id)
                    && seen_atoms.insert(aid)
                {
                    atom_ids.push(aid);
                }
            }
            if atom_ids.is_empty() {
                continue;
            }
            let mut crossed_bond_ids = Vec::new();
            let mut seen_bonds = BTreeSet::new();
            for b_obj_id in &pb.crossing_bond_ids {
                if let Some(&bid) = self.all_bonds.get(b_obj_id)
                    && seen_bonds.insert(bid)
                {
                    crossed_bond_ids.push(bid);
                }
            }
            let mut kind = BracketKind::Square;
            for &gid in &pb.graphic_ids {
                claimed_gfx.insert(gid);
                if let Some(gfx) = gfx_by_id.get(&gid) {
                    kind = gfx.kind;
                }
            }
            let bracket = if let Some(Extension::Bracket {
                id,
                kind: ext_kind,
                repeat_label,
                connectivity,
                repeat_pattern,
                superscript_label,
                repeat_count_hint,
            }) = pb.ext.clone()
            {
                PolymerBracket {
                    id,
                    kind: ext_kind,
                    repeat_label,
                    connectivity,
                    repeat_pattern,
                    superscript_label,
                    crossed_bond_ids,
                    atom_ids,
                    repeat_count_hint: repeat_count_hint.filter(|v| v.is_finite() && *v >= 0.0),
                }
            } else {
                let repeat_pattern = match pb.usage {
                    Some(x) if x == i64::from(BRACKET_USAGE_GENERIC) => RepeatPattern::Markush,
                    Some(x) if x == i64::from(BRACKET_USAGE_COPOLYMER_ALT) => {
                        RepeatPattern::Alternating
                    }
                    Some(x)
                        if x == i64::from(BRACKET_USAGE_COPOLYMER_RAN)
                            || x == i64::from(BRACKET_USAGE_COPOLYMER) =>
                    {
                        RepeatPattern::Random
                    }
                    Some(x) if x == i64::from(BRACKET_USAGE_COPOLYMER_BLOCK) => {
                        RepeatPattern::Block
                    }
                    _ => RepeatPattern::Sru,
                };
                let connectivity = match pb.repeat_pattern_code {
                    Some(x) if x == i64::from(POLYMER_PATTERN_HEAD_TO_TAIL) => {
                        PolymerConnectivity::HeadToTail
                    }
                    Some(x) if x == i64::from(POLYMER_PATTERN_HEAD_TO_HEAD) => {
                        PolymerConnectivity::HeadToHead
                    }
                    Some(x) if x == i64::from(POLYMER_PATTERN_EITHER_UNKNOWN) => {
                        PolymerConnectivity::EitherUnknown
                    }
                    _ => repeat_pattern.default_connectivity(),
                };
                let repeat_label = pb.sru_label.clone().unwrap_or_else(|| {
                    if repeat_pattern == RepeatPattern::Markush {
                        String::new()
                    } else {
                        "n".to_owned()
                    }
                });
                PolymerBracket {
                    id: format!("sru_{}", idx + 1),
                    kind,
                    repeat_label,
                    connectivity,
                    repeat_pattern,
                    superscript_label: None,
                    crossed_bond_ids,
                    atom_ids,
                    repeat_count_hint: pb.repeat_count,
                }
            };
            brackets.push(bracket);
        }
        // Unclaimed standalone bracket graphics enclose atoms within their bounding box.
        for gfx in &self.bracket_graphics {
            if gfx.obj_id != 0 && claimed_gfx.contains(&gfx.obj_id) {
                continue;
            }
            let Some((min_x, min_y, max_x, max_y)) = gfx.bbox_yup else {
                continue;
            };
            let atom_ids: Vec<AtomId> = self
                .scene
                .atoms
                .iter()
                .filter(|a| {
                    a.position.x >= min_x
                        && a.position.x <= max_x
                        && a.position.y >= min_y
                        && a.position.y <= max_y
                })
                .map(|a| a.id)
                .collect();
            if atom_ids.is_empty() {
                continue;
            }
            if brackets.len() >= MAX_IMPORT_BRACKETS {
                return Err(limit(format!(
                    "bracket count exceeds {MAX_IMPORT_BRACKETS}"
                )));
            }
            let mut bracket = PolymerBracket::new(
                format!("sru_{}", brackets.len() + 1),
                gfx.kind,
                "n",
                atom_ids,
                Vec::new(),
            );
            bracket.crossed_bond_ids = bracket
                .infer_crossing_bonds(&self.scene)
                .into_iter()
                .map(|c| c.bond_id)
                .collect();
            brackets.push(bracket);
        }
        if !brackets.is_empty() {
            set_scene_polymer_brackets(&mut self.scene, &brackets);
        }

        // Resolve ring fills from `PROP_BASIS_OBJECTS` (atom or bond IDs).
        for rf in std::mem::take(&mut self.pending_ring_fills) {
            let mut atom_ids = Vec::new();
            let mut seen_atoms = BTreeSet::new();
            let mut bond_ids = Vec::new();
            for obj_id in rf.basis_obj_ids {
                if let Some(&aid) = self.all_nodes.get(&obj_id) {
                    if seen_atoms.insert(aid) {
                        atom_ids.push(aid);
                    }
                } else if let Some(&bid) = self.all_bonds.get(&obj_id) {
                    bond_ids.push(bid);
                }
            }
            if atom_ids.len() < 3 && !bond_ids.is_empty() {
                atom_ids = ordered_atoms_from_bonds(&self.scene, &bond_ids);
            }
            if atom_ids.len() >= 3 && self.scene.ring_fills.len() < MAX_IMPORT_RING_FILLS {
                let id = RingFillId(self.scene.ring_fills.len() as u64 + 1);
                self.scene.ring_fills.push(RingFill {
                    id,
                    atom_ids,
                    fill_hex: rf.fill_hex,
                    opacity: rf.opacity,
                });
            }
        }

        let mut scale_used = 1.0_f64;
        let mut shift_used = Point2D::default();
        if let Some(origin) = self.page_origin {
            shift_used = origin;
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
            scale_used = scale;
            shift_used = center;
            transform(&mut self.scene, scale, center);
        }

        if !self.multi_linkers.is_empty() {
            let mut resolved_linkers = Vec::with_capacity(self.multi_linkers.len());
            for (mut lnk, raw_outer) in std::mem::take(&mut self.multi_linkers) {
                for a in &mut lnk.atoms {
                    a.position.x *= scale_used;
                    a.position.y *= scale_used;
                }
                for b_obj in raw_outer {
                    if let Some(&bid) = self.all_bonds.get(&b_obj) {
                        lnk.outer_bonds.push(bid);
                    }
                }
                resolved_linkers.push(lnk);
            }
            set_scene_multi_attachment_linkers(&mut self.scene, &resolved_linkers);
        }
        for &idx in &self.foreign_shape_indices {
            if let Some(shp) = self.scene.shapes.get_mut(idx) {
                match &mut shp.kind {
                    SchemeShapeKind::CalloutBox {
                        min,
                        max,
                        stroke_width_pt,
                        corner_radius_pt,
                        ..
                    } => {
                        min.x = min.x * scale_used + shift_used.x;
                        min.y = min.y * scale_used + shift_used.y;
                        max.x = max.x * scale_used + shift_used.x;
                        max.y = max.y * scale_used + shift_used.y;
                        *stroke_width_pt *= scale_used;
                        *corner_radius_pt *= scale_used;
                    }
                    SchemeShapeKind::ArcBracket {
                        center,
                        radius_pt,
                        stroke_width_pt,
                        ..
                    } => {
                        center.x = center.x * scale_used + shift_used.x;
                        center.y = center.y * scale_used + shift_used.y;
                        *radius_pt *= scale_used;
                        *stroke_width_pt *= scale_used;
                    }
                    SchemeShapeKind::HeaderBar { min, max, .. } => {
                        min.x = min.x * scale_used + shift_used.x;
                        min.y = min.y * scale_used + shift_used.y;
                        max.x = max.x * scale_used + shift_used.x;
                        max.y = max.y * scale_used + shift_used.y;
                    }
                }
            }
        }
        if !self.ext_shapes.is_empty() {
            set_scene_extended_shapes(&mut self.scene, &self.ext_shapes);
        }

        self.scene.validate()?;
        Ok((self.scene, self.report))
    }
}

enum SubgraphKind {
    Single(SuperatomSubgraph),
    MultiLinker {
        atoms: Vec<SceneAtom>,
        bonds: Vec<SceneBond>,
        attachment_atoms: Vec<AtomId>,
    },
}

fn append_cdx_rich_text(slot: &mut Option<RichText>, next: RichText) {
    if next.is_empty() {
        return;
    }
    match slot {
        None => *slot = Some(next),
        Some(existing) => {
            if !existing.is_empty() {
                existing.runs.push(RichRun::plain("\n"));
            }
            existing.runs.extend(next.runs);
        }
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

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum CdxBondKind {
    Standard,
    Dative,
    ZeroOrder,
}

fn bond_order(obj: &Object<'_>) -> Result<(BondOrder, CdxBondKind), ImportError> {
    let Some(raw) = obj.int(PROP_BOND_ORDER)? else {
        return Ok((BondOrder::Single, CdxBondKind::Standard));
    };
    // Bit mask; several bits together form a query bond ("single or double").
    let bits = raw as u16;
    Ok(match bits {
        0xFFFF => (BondOrder::Single, CdxBondKind::Standard),
        _ if bits & 0x0080 != 0 => (BondOrder::Aromatic, CdxBondKind::Standard),
        _ if bits & 0x0001 != 0 => (BondOrder::Single, CdxBondKind::Standard),
        _ if bits & 0x0002 != 0 => (BondOrder::Double, CdxBondKind::Standard),
        _ if bits & 0x0004 != 0 => (BondOrder::Triple, CdxBondKind::Standard),
        _ if bits & 0x0008 != 0 => (BondOrder::Quadruple, CdxBondKind::Standard),
        // Dative bonds are drawn as single bonds and recorded as `CoordinationBond::Dative`.
        _ if bits & 0x1000 != 0 => (BondOrder::Single, CdxBondKind::Dative),
        // Hydrogen / zero-order bonds (`kCDXBondOrder_Hydrogen`, 0x4000).
        _ if bits & 0x4000 != 0 => (BondOrder::Single, CdxBondKind::ZeroOrder),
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
fn read_arrow_graphic(
    obj: &Object<'_>,
) -> Result<Option<(SchemeArrow, Option<ExtendedArrowKind>)>, ImportError> {
    let code = obj.int(PROP_ARROW_TYPE)?.unwrap_or(0);
    let known = ARROW_HALF_HEAD
        | ARROW_FULL_HEAD
        | ARROW_RESONANCE
        | ARROW_EQUILIBRIUM
        | ARROW_HOLLOW
        | ARROW_RETROSYNTHETIC
        | ARROW_NO_GO_LEGACY;
    if code & known == 0 {
        return Ok(None);
    }
    let Some([first_y, first_x, second_y, second_x]) = obj.coords(PROP_BOUNDING_BOX)? else {
        return Ok(None);
    };
    let head = Point2D::new(first_x, -first_y);
    let second = Point2D::new(second_x, -second_y);
    let dashed = obj
        .int(PROP_LINE_TYPE)?
        .is_some_and(|v| (v as u16) & LINE_TYPE_DASHED != 0);
    let nogo = (code & ARROW_NO_GO_LEGACY != 0)
        || obj
            .int(PROP_ARROW_NOGO)?
            .is_some_and(|v| v == i64::from(ARROW_NOGO_CROSS) || v == i64::from(ARROW_NOGO_HASH));
    let ext_kind = if nogo {
        Some(ExtendedArrowKind::NoReaction)
    } else if dashed {
        Some(ExtendedArrowKind::Dashed)
    } else {
        None
    };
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
            Ok(new_arrow(kind, second, head).map(|a| (a, ext_kind)))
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
            Ok(curved_arrow(tail, head, -sweep, code & ARROW_HALF_HEAD != 0).map(|a| (a, ext_kind)))
        }
        _ => Ok(None),
    }
}

/// Restores attributes the format lacks, but only while they agree with the arrow actually stored
/// in the file, which another program may have edited since export.
fn apply_arrow_extension(
    arrow: &mut SchemeArrow,
    out_ext_kind: &mut Option<ExtendedArrowKind>,
    ext: Extension,
) {
    let Extension::Arrow {
        kind,
        ext_kind,
        control,
        fill_hex,
        above_offset_pt,
        below_offset_pt,
    } = ext
    else {
        return;
    };
    if ext_kind.is_some() {
        *out_ext_kind = ext_kind;
    }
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

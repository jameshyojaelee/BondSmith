//! Opt-in non-fighting smart scheme layout containers (`ReactionRow`, `CatalyticCycle`,
//! `ScopeGrid`) and total-synthesis / stereochemical projection geometry primitives.
//!
//! Design invariants:
//! - `fixed_bond_length_pt` (default `14.4 pt` ACS) is **strictly invariant**: structures are
//!   placed by pure rigid translation and are never scaled to cram a frame.
//! - Non-fighting pinning: every child carries `manual_pin_offset: Option<(f64, f64)>`,
//!   preserved verbatim across all reflows (`2-col <-> 1-col <-> TOC`, or insert/delete).
//! - All text measurements use the authoritative `parley` + `swash` typography engine so
//!   optical margins remain `>= 1.5 pt` (`MIN_LABEL_CLEARANCE_PT`) with zero ink overlaps.

use std::collections::HashMap;
use std::f64::consts::{FRAC_PI_2, TAU};

use chem_model::{
    ArrowId, ArrowKind, AtomId, BondId, BondOrder, BondStereo, JournalStyle, Point2D, RichText,
    RingFillId, SceneAtom, SceneBond, SceneGraph, SchemeArrow, SchemeShape, SchemeShapeKind,
    ShapeId, StampId, SuperatomId, TextAlign, TextBox, TextBoxId,
};
use parley::LayoutContext;
use serde::{Deserialize, Serialize};
use swash::scale::ScaleContext;
use thiserror::Error;

use crate::compiler::{LayoutOptions, compile_scene_interactive};
use crate::display::{
    DisplayLine, DisplayVectorPath, LineCap, MIN_LABEL_CLEARANCE_PT, VectorPathLayer,
};
use crate::fonts::FontRegistry;
use crate::scheme::{ARROW_LABEL_SIZE_PT, to_display};
use crate::text::{PathVerb, RichTextStyle, shape_rich_text_with_options};

/// Canonical ACS fixed bond length in typographic points (`0.20 in = 14.4 pt`).
pub const DEFAULT_ACS_BOND_LENGTH_PT: f64 = 14.4;
/// Minimum optical whitespace clearance required between distinct scheme elements (`1.5 pt`).
pub const MIN_OPTICAL_CLEARANCE_PT: f64 = MIN_LABEL_CLEARANCE_PT;

/// Target publication or presentation frame for smart scheme layout.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum JournalFrame {
    /// ACS single-column graphic (`3.25 in = 234.0 pt` wide).
    Acs1Col,
    /// ACS double-column graphic (`7.0 in = 504.0 pt` wide).
    Acs2Col,
    /// ACS Table-of-Contents graphic (`3.25 in x 1.75 in = 234.0 x 126.0 pt`).
    AcsToc,
    /// Angewandte Chemie double-column graphic (`17.5 cm = 496.063 pt` wide).
    Angewandte2Col,
    /// Widescreen 16:9 presentation slide (`960.0 x 540.0 pt`).
    Slide16x9,
}

impl JournalFrame {
    #[must_use]
    pub const fn width_pt(self) -> f64 {
        match self {
            Self::Acs1Col | Self::AcsToc => 3.25 * 72.0,
            Self::Acs2Col => 7.0 * 72.0,
            Self::Angewandte2Col => 17.5 / 2.54 * 72.0,
            Self::Slide16x9 => 960.0,
        }
    }

    #[must_use]
    pub const fn height_pt(self) -> Option<f64> {
        match self {
            Self::AcsToc => Some(1.75 * 72.0),
            Self::Slide16x9 => Some(540.0),
            Self::Acs1Col | Self::Acs2Col | Self::Angewandte2Col => None,
        }
    }

    #[must_use]
    pub const fn fixed_bond_length_pt(self) -> f64 {
        DEFAULT_ACS_BOND_LENGTH_PT
    }

    #[must_use]
    pub const fn is_compact_toc(self) -> bool {
        matches!(self, Self::AcsToc)
    }
}

/// Errors returned when validating or compiling a smart scheme container.
#[derive(Debug, Error, Clone, PartialEq)]
pub enum SmartSchemeError {
    #[error("smart scheme container `{0}` must contain at least one item")]
    EmptyContainer(&'static str),
    #[error("CatalyticCycle requires 3..=10 intermediates (got {count})")]
    InvalidCycleCount { count: usize },
    #[error("ReactionRow requires items.len() == arrows.len() + 1 (expected {expected}, got {actual})")]
    InvalidArrowCount { expected: usize, actual: usize },
    #[error("layout measurement failed: {0}")]
    LayoutCompile(String),
}

/// Model-space (`pt`, y-up) axis-aligned bounding rectangle.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct ModelRect {
    pub min_x: f64,
    pub min_y: f64,
    pub max_x: f64,
    pub max_y: f64,
}

impl ModelRect {
    #[must_use]
    pub const fn new(min_x: f64, min_y: f64, max_x: f64, max_y: f64) -> Self {
        Self { min_x, min_y, max_x, max_y }
    }

    #[must_use]
    pub const fn empty() -> Self {
        Self::new(f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY)
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        !(self.min_x <= self.max_x && self.min_y <= self.max_y)
    }

    #[must_use]
    pub fn width(&self) -> f64 {
        if self.is_empty() { 0.0 } else { self.max_x - self.min_x }
    }

    #[must_use]
    pub fn height(&self) -> f64 {
        if self.is_empty() { 0.0 } else { self.max_y - self.min_y }
    }

    #[must_use]
    pub fn center(&self) -> Point2D {
        Point2D::new((self.min_x + self.max_x) * 0.5, (self.min_y + self.max_y) * 0.5)
    }

    #[must_use]
    pub fn centered(c: Point2D, w: f64, h: f64) -> Self {
        Self::new(c.x - w * 0.5, c.y - h * 0.5, c.x + w * 0.5, c.y + h * 0.5)
    }

    #[must_use]
    pub fn translate(self, dx: f64, dy: f64) -> Self {
        if self.is_empty() { self } else { Self::new(self.min_x + dx, self.min_y + dy, self.max_x + dx, self.max_y + dy) }
    }

    #[must_use]
    pub fn union(self, o: Self) -> Self {
        if self.is_empty() { return o; }
        if o.is_empty() { return self; }
        Self::new(self.min_x.min(o.min_x), self.min_y.min(o.min_y), self.max_x.max(o.max_x), self.max_y.max(o.max_y))
    }

    #[must_use]
    pub fn inflate(self, pad: f64) -> Self {
        if self.is_empty() { self } else { Self::new(self.min_x - pad, self.min_y - pad, self.max_x + pad, self.max_y + pad) }
    }

    #[must_use]
    pub fn distance(&self, o: &Self) -> f64 {
        let dx = (self.min_x - o.max_x).max(o.min_x - self.max_x).max(0.0);
        let dy = (self.min_y - o.max_y).max(o.min_y - self.max_y).max(0.0);
        dx.hypot(dy)
    }
}

/// Recorded placement and pin preservation metadata for one child element.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PlacedBox {
    pub id: String,
    pub auto_origin: Point2D,
    pub placed_origin: Point2D,
    pub manual_pin_offset: Option<(f64, f64)>,
    pub bounds: ModelRect,
}

/// Complete output of a smart scheme container layout pass.
#[derive(Clone, Debug)]
pub struct SmartSchemeOutput {
    pub scene: SceneGraph,
    pub frame: JournalFrame,
    pub fixed_bond_length_pt: f64,
    pub placed_items: Vec<PlacedBox>,
    pub arrow_spans: Vec<(Point2D, Point2D)>,
    pub columns: usize,
    pub rows: usize,
    pub content_bounds: ModelRect,
    pub min_item_clearance_pt: f64,
    pub fits_frame_width: bool,
    pub fits_frame_height: bool,
}

impl SmartSchemeOutput {
    #[must_use]
    pub fn placed_item(&self, id: &str) -> Option<&PlacedBox> {
        self.placed_items.iter().find(|p| p.id == id)
    }

    /// Returns `true` when every bond inside `self.scene` matches `expected_pt` within `tol_pt`.
    #[must_use]
    pub fn all_bonds_match_length(&self, expected_pt: f64, tol_pt: f64) -> bool {
        let pos: HashMap<AtomId, Point2D> =
            self.scene.atoms.iter().map(|a| (a.id, a.position)).collect();
        self.scene.bonds.iter().all(|b| {
            pos.get(&b.begin).zip(pos.get(&b.end)).is_some_and(|(p0, p1)| {
                ((p1.x - p0.x).hypot(p1.y - p0.y) - expected_pt).abs() <= tol_pt
            })
        })
    }
}

// =================================================================================================
// Condition formatting & shared measurement/assembly helpers
// =================================================================================================

/// Formats multi-step reaction conditions with hanging-indent numbering (`1. ...`, `2. ...`).
/// Continuation lines inside any step align cleanly under the text column.
#[must_use]
pub fn format_hanging_indent_conditions(steps: &[&str]) -> String {
    let mut lines = Vec::new();
    let mut idx = 0usize;
    for raw in steps {
        let s = raw.trim();
        let digits = s.bytes().take_while(u8::is_ascii_digit).count();
        let cleaned = if digits > 0
            && let Some(a) = s[digits..].strip_prefix(". ").or_else(|| s[digits..].strip_prefix(") "))
        {
            a.trim()
        } else {
            s
        };
        if cleaned.is_empty() { continue; }
        idx += 1;
        let prefix = format!("{idx}. ");
        let indent = " ".repeat(prefix.len());
        for (li, line) in cleaned.lines().enumerate() {
            let t = line.trim();
            if li == 0 {
                lines.push(format!("{prefix}{t}"));
            } else if !t.is_empty() {
                lines.push(format!("{indent}{t}"));
            }
        }
    }
    lines.join("\n")
}

fn measure_scene_bounds(
    scene: &SceneGraph,
    style: &JournalStyle,
    fonts: &mut FontRegistry,
) -> Result<ModelRect, SmartSchemeError> {
    if scene.atoms.is_empty() && scene.arrows.is_empty() && scene.text_boxes.is_empty()
        && scene.shapes.is_empty() && scene.stamps.is_empty()
    {
        return Ok(ModelRect::new(0.0, 0.0, 0.0, 0.0));
    }
    let d = compile_scene_interactive(scene, style, fonts, LayoutOptions::default())
        .map_err(|e| SmartSchemeError::LayoutCompile(e.to_string()))?;
    let b = d.bounds;
    Ok(ModelRect::new(f64::from(b.min_x), -f64::from(b.max_y), f64::from(b.max_x), -f64::from(b.min_y)))
}

fn measure_rich_text(text: &RichText, size_pt: f64, align: TextAlign, fonts: &mut FontRegistry) -> (f64, f64) {
    if text.is_empty() { return (0.0, 0.0); }
    let (mut lcx, mut scx) = (LayoutContext::new(), ScaleContext::new());
    let mut st = RichTextStyle::arimo(size_pt);
    st.align = align;
    let shaped = shape_rich_text_with_options(fonts, &mut lcx, &mut scx, text, &st, false);
    let (e, p) = (shaped.extent(), shaped.placement_box());
    ((e.max_x - e.min_x).max(p.max_x - p.min_x).max(0.0), (e.max_y - e.min_y).max(p.max_y - p.min_y).max(0.0))
}

fn next_u64(slot: &mut u64) -> u64 {
    let v = *slot;
    *slot += 1;
    v
}

/// Deterministic ID allocator and pure-translation scene merger (never scales coordinates).
struct SceneAssembler {
    scene: SceneGraph,
    ids: [u64; 8], // atom, bond, superatom, arrow, text, shape, stamp, ring
}

impl SceneAssembler {
    fn new(style_id: &str) -> Self {
        Self { scene: SceneGraph::new(style_id), ids: [1; 8] }
    }

    fn merge_translated(&mut self, frag: &SceneGraph, dx: f64, dy: f64) {
        let sh = |p: Point2D| Point2D::new(p.x + dx, p.y + dy);
        let mut amap = HashMap::with_capacity(frag.atoms.len());
        for a in &frag.atoms {
            let id = AtomId(next_u64(&mut self.ids[0]));
            amap.insert(a.id, id);
            let mut c = a.clone();
            c.id = id;
            c.position = sh(c.position);
            self.scene.atoms.push(c);
        }
        for b in &frag.bonds {
            if let (Some(&na), Some(&nb)) = (amap.get(&b.begin), amap.get(&b.end)) {
                let mut c = b.clone();
                c.id = BondId(next_u64(&mut self.ids[1]));
                c.begin = na;
                c.end = nb;
                self.scene.bonds.push(c);
            }
        }
        for sup in &frag.superatoms {
            if let Some(&att) = amap.get(&sup.attachment_atom) {
                let mut c = sup.clone();
                c.id = SuperatomId(next_u64(&mut self.ids[2]));
                c.attachment_atom = att;
                let mut imap = HashMap::new();
                for a in &mut c.internal_subgraph.atoms {
                    let nid = AtomId(next_u64(&mut self.ids[0]));
                    imap.insert(a.id, nid);
                    a.id = nid;
                    a.position = sh(a.position);
                }
                for b in &mut c.internal_subgraph.bonds {
                    b.id = BondId(next_u64(&mut self.ids[1]));
                    if let Some(&na) = imap.get(&b.begin) { b.begin = na; }
                    if let Some(&nb) = imap.get(&b.end) { b.end = nb; }
                }
                if let Some(&ni) = imap.get(&c.internal_subgraph.internal_attachment_atom) {
                    c.internal_subgraph.internal_attachment_atom = ni;
                }
                self.scene.superatoms.push(c);
            }
        }
        for rf in &frag.ring_fills {
            let ids: Vec<_> = rf.atom_ids.iter().filter_map(|i| amap.get(i).copied()).collect();
            if ids.len() >= 3 {
                let mut c = rf.clone();
                c.id = RingFillId(next_u64(&mut self.ids[7]));
                c.atom_ids = ids;
                self.scene.ring_fills.push(c);
            }
        }
        for rcb in &frag.ring_crossing_bonds {
            let ids: Vec<_> = rcb.ring_atom_ids.iter().filter_map(|i| amap.get(i).copied()).collect();
            if ids.len() >= 3 && let Some(&ext) = amap.get(&rcb.external_atom) {
                let mut c = rcb.clone();
                c.id = BondId(next_u64(&mut self.ids[1]));
                c.ring_atom_ids = ids;
                c.external_atom = ext;
                self.scene.ring_crossing_bonds.push(c);
            }
        }
        for arr in &frag.arrows {
            let mut c = arr.clone();
            c.id = ArrowId(next_u64(&mut self.ids[3]));
            (c.start, c.end, c.control) = (sh(c.start), sh(c.end), c.control.map(sh));
            self.scene.arrows.push(c);
        }
        for tb in &frag.text_boxes {
            let mut c = tb.clone();
            (c.id, c.pos) = (TextBoxId(next_u64(&mut self.ids[4])), sh(c.pos));
            self.scene.text_boxes.push(c);
        }
        for shp in &frag.shapes {
            let mut c = shp.clone();
            c.id = ShapeId(next_u64(&mut self.ids[5]));
            match &mut c.kind {
                SchemeShapeKind::CalloutBox { min, max, .. }
                | SchemeShapeKind::HeaderBar { min, max, .. } => (*min, *max) = (sh(*min), sh(*max)),
                SchemeShapeKind::ArcBracket { center, .. } => *center = sh(*center),
            }
            self.scene.shapes.push(c);
        }
        for stm in &frag.stamps {
            let mut c = stm.clone();
            (c.id, c.pos) = (StampId(next_u64(&mut self.ids[6])), sh(c.pos));
            self.scene.stamps.push(c);
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn push_arrow(
        &mut self, kind: ArrowKind, start: Point2D, end: Point2D, control: Option<Point2D>,
        above_label: Option<RichText>, below_label: Option<RichText>, offset_pt: f64,
    ) {
        self.scene.arrows.push(SchemeArrow {
            id: ArrowId(next_u64(&mut self.ids[3])), kind, start, end, control,
            color: None, width_pt: None, fill_hex: None, above_label, below_label,
            above_offset_pt: offset_pt, below_offset_pt: offset_pt,
        });
    }

    fn push_text(&mut self, pos: Point2D, content: RichText, font_size_pt: f64, align: TextAlign) {
        if content.is_empty() { return; }
        self.scene.text_boxes.push(TextBox {
            id: TextBoxId(next_u64(&mut self.ids[4])),
            pos, content, font_size_pt, align, bg_fill_hex: None, padding_pt: 0.0,
        });
    }

    fn push_callout(&mut self, r: ModelRect, stroke_hex: &str, corner_radius_pt: f64) {
        self.scene.shapes.push(SchemeShape {
            id: ShapeId(next_u64(&mut self.ids[5])),
            kind: SchemeShapeKind::CalloutBox {
                min: Point2D::new(r.min_x, r.min_y), max: Point2D::new(r.max_x, r.max_y),
                stroke_hex: stroke_hex.to_owned(), fill_hex: None,
                stroke_width_pt: 0.5, corner_radius_pt, top_badge: None,
            },
        });
    }
}

#[allow(clippy::too_many_arguments)]
fn finalize_output(
    scene: SceneGraph, frame: JournalFrame, fixed_bond_length_pt: f64,
    placed_items: Vec<PlacedBox>, arrow_spans: Vec<(Point2D, Point2D)>,
    columns: usize, rows: usize, content_bounds: ModelRect,
) -> SmartSchemeOutput {
    let mut min_item_clearance_pt = f64::INFINITY;
    for (i, a) in placed_items.iter().enumerate() {
        for b in &placed_items[(i + 1)..] {
            min_item_clearance_pt = min_item_clearance_pt.min(a.bounds.distance(&b.bounds));
        }
    }
    let fits_frame_width = content_bounds.width() <= frame.width_pt() + 1e-6;
    let fits_frame_height = frame.height_pt().is_none_or(|h| content_bounds.height() <= h + 1e-6);
    SmartSchemeOutput {
        scene, frame, fixed_bond_length_pt, placed_items, arrow_spans,
        columns, rows, content_bounds, min_item_clearance_pt,
        fits_frame_width, fits_frame_height,
    }
}

// =================================================================================================
// Container 1: ReactionRow
// =================================================================================================

/// One chemical structure slot inside a [`ReactionRow`].
#[derive(Clone, Debug)]
pub struct ReactionItem {
    pub id: String,
    pub scene: SceneGraph,
    pub caption: Option<RichText>,
    pub manual_pin_offset: Option<(f64, f64)>,
}

impl ReactionItem {
    #[must_use]
    pub fn new(id: impl Into<String>, scene: SceneGraph) -> Self {
        Self { id: id.into(), scene, caption: None, manual_pin_offset: None }
    }
    #[must_use]
    pub fn with_caption(mut self, caption: RichText) -> Self { self.caption = Some(caption); self }
    #[must_use]
    pub const fn with_pin_offset(mut self, dx: f64, dy: f64) -> Self {
        self.manual_pin_offset = Some((dx, dy));
        self
    }
}

/// Reaction arrow specification between consecutive items in a [`ReactionRow`].
#[derive(Clone, Debug)]
pub struct ReactionArrowSpec {
    pub kind: ArrowKind,
    pub above_lines: Vec<String>,
    pub below_lines: Vec<String>,
    pub hanging_indent: bool,
    pub min_length_pt: f64,
    pub font_size_pt: f64,
    pub manual_pin_offset: Option<(f64, f64)>,
}

impl Default for ReactionArrowSpec {
    fn default() -> Self {
        Self {
            kind: ArrowKind::Straight,
            above_lines: Vec::new(),
            below_lines: Vec::new(),
            hanging_indent: false,
            min_length_pt: 28.0,
            font_size_pt: ARROW_LABEL_SIZE_PT,
            manual_pin_offset: None,
        }
    }
}

/// Horizontal reaction scheme container that auto-stretches arrows to fit 1–6 line or
/// hanging-indent numbered conditions while keeping `fixed_bond_length_pt` invariant.
#[derive(Clone, Debug)]
pub struct ReactionRow {
    pub frame: JournalFrame,
    pub items: Vec<ReactionItem>,
    pub arrows: Vec<ReactionArrowSpec>,
    pub horizontal_gap_pt: f64,
    pub arrow_text_pad_pt: f64,
    pub row_gap_pt: f64,
}

impl ReactionRow {
    #[must_use]
    pub fn new(frame: JournalFrame, items: Vec<ReactionItem>, arrows: Vec<ReactionArrowSpec>) -> Self {
        Self { frame, items, arrows, horizontal_gap_pt: 8.0, arrow_text_pad_pt: 7.0, row_gap_pt: 14.0 }
    }

    pub fn set_pin_offset(&mut self, id: &str, offset: Option<(f64, f64)>) -> bool {
        self.items.iter_mut().find(|it| it.id == id).is_some_and(|it| { it.manual_pin_offset = offset; true })
    }

    pub fn layout(&self, style: &JournalStyle, fonts: &mut FontRegistry) -> Result<SmartSchemeOutput, SmartSchemeError> {
        if self.items.is_empty() { return Err(SmartSchemeError::EmptyContainer("ReactionRow")); }
        let expected = self.items.len() - 1;
        if self.arrows.len() != expected {
            return Err(SmartSchemeError::InvalidArrowCount { expected, actual: self.arrows.len() });
        }

        let gap = self.horizontal_gap_pt.max(MIN_OPTICAL_CLEARANCE_PT * 2.0);
        let pad = self.arrow_text_pad_pt.max(MIN_OPTICAL_CLEARANCE_PT * 2.0);
        let row_gap = self.row_gap_pt.max(MIN_OPTICAL_CLEARANCE_PT * 3.0);
        let cap_gap = 3.5_f64.max(MIN_OPTICAL_CLEARANCE_PT);

        let mut m_items = Vec::with_capacity(self.items.len());
        for it in &self.items {
            let mr = measure_scene_bounds(&it.scene, style, fonts)?;
            let (cw, ch) = it.caption.as_ref().map_or((0.0, 0.0), |c| measure_rich_text(c, 7.5, TextAlign::Center, fonts));
            let hh = mr.height() * 0.5;
            m_items.push((mr, cw, ch, mr.width().max(cw), hh, hh + if ch > 0.0 { cap_gap + ch } else { 0.0 }));
        }

        let mut m_arrows = Vec::with_capacity(self.arrows.len());
        for arr in &self.arrows {
            let above_s = if arr.hanging_indent {
                let refs: Vec<&str> = arr.above_lines.iter().map(String::as_str).collect();
                format_hanging_indent_conditions(&refs)
            } else {
                arr.above_lines.iter().take(6).map(|s| s.trim()).filter(|s| !s.is_empty()).collect::<Vec<_>>().join("\n")
            };
            let below_s = arr.below_lines.iter().take(6).map(|s| s.trim()).filter(|s| !s.is_empty()).collect::<Vec<_>>().join("\n");
            let above = (!above_s.is_empty()).then(|| RichText::from_markup(&above_s));
            let below = (!below_s.is_empty()).then(|| RichText::from_markup(&below_s));
            let align = if arr.hanging_indent { TextAlign::Left } else { TextAlign::Center };
            let (aw, ah) = above.as_ref().map_or((0.0, 0.0), |t| measure_rich_text(t, arr.font_size_pt, align, fonts));
            let (bw, bh) = below.as_ref().map_or((0.0, 0.0), |t| measure_rich_text(t, arr.font_size_pt, TextAlign::Center, fonts));
            let len = arr.min_length_pt.max(aw.max(bw) + 2.0 * pad);
            m_arrows.push((above, below, len, if ah > 0.0 { ah + 4.0 } else { 3.0 }, if bh > 0.0 { bh + 4.0 } else { 3.0 }));
        }

        let max_w = self.frame.width_pt();
        let mut ranges = Vec::new();
        let (mut rs, mut cw) = (0usize, m_items[0].3);
        for i in 1..self.items.len() {
            let add = gap + m_arrows[i - 1].2 + gap + m_items[i].3;
            if cw + add > max_w && i > rs {
                ranges.push((rs, i));
                rs = i;
                cw = m_arrows[i - 1].2 + gap + m_items[i].3;
            } else {
                cw += add;
            }
        }
        ranges.push((rs, self.items.len()));

        let mut asm = SceneAssembler::new(&style.id);
        let mut placed = Vec::with_capacity(self.items.len());
        let mut spans = Vec::with_capacity(self.arrows.len());
        let (mut bounds, mut prev_bot) = (ModelRect::empty(), 0.0_f64);

        for (r_idx, &(start, end)) in ranges.iter().enumerate() {
            let (mut ma, mut mb) = (0.0_f64, 0.0_f64);
            for i in start..end {
                ma = ma.max(m_items[i].4);
                mb = mb.max(m_items[i].5);
                if i > 0 && (i > start || r_idx > 0) {
                    ma = ma.max(m_arrows[i - 1].3);
                    mb = mb.max(m_arrows[i - 1].4);
                }
            }
            let by = if r_idx == 0 { 0.0 } else { prev_bot - row_gap - ma };
            let mut x = 0.0_f64;
            for i in start..end {
                if i > 0 {
                    if i > start { x += gap; }
                    let spec = &self.arrows[i - 1];
                    let (ref above, ref below, len, ah, bh) = m_arrows[i - 1];
                    let (pdx, pdy) = spec.manual_pin_offset.unwrap_or((0.0, 0.0));
                    let (s, e) = (Point2D::new(x + pdx, by + pdy), Point2D::new(x + len + pdx, by + pdy));
                    spans.push((s, e));
                    asm.push_arrow(spec.kind, s, e, None, above.clone(), below.clone(), 0.5);
                    bounds = bounds.union(ModelRect::new(s.x, s.y - bh, e.x, e.y + ah));
                    x += len + gap;
                }
                let (mr, cap_w, cap_h, tot_w, _, _) = m_items[i];
                let it = &self.items[i];
                let auto = Point2D::new(x + tot_w * 0.5, by);
                let (pdx, pdy) = it.manual_pin_offset.unwrap_or((0.0, 0.0));
                let pos = Point2D::new(auto.x + pdx, auto.y + pdy);
                let mc = mr.center();
                asm.merge_translated(&it.scene, pos.x - mc.x, pos.y - mc.y);
                let mut ibox = mr.translate(pos.x - mc.x, pos.y - mc.y);
                if let Some(cap) = &it.caption && cap_h > 0.0 {
                    let cp = Point2D::new(pos.x, ibox.min_y - cap_gap - cap_h * 0.5);
                    asm.push_text(cp, cap.clone(), 7.5, TextAlign::Center);
                    ibox = ibox.union(ModelRect::centered(cp, cap_w, cap_h));
                }
                bounds = bounds.union(ibox);
                placed.push(PlacedBox { id: it.id.clone(), auto_origin: auto, placed_origin: pos, manual_pin_offset: it.manual_pin_offset, bounds: ibox });
                x += tot_w;
            }
            prev_bot = by - mb;
        }
        let cols = ranges.iter().map(|&(a, b)| b - a).max().unwrap_or(1);
        Ok(finalize_output(asm.scene, self.frame, style.geometry.fixed_bond_length_pt, placed, spans, cols, ranges.len(), bounds))
    }
}

// =================================================================================================
// Container 2: CatalyticCycle
// =================================================================================================

/// One intermediate around a [`CatalyticCycle`] ellipse.
#[derive(Clone, Debug)]
pub struct CycleIntermediate {
    pub id: String,
    pub scene: SceneGraph,
    pub label: Option<RichText>,
    pub entry_reagent: Option<RichText>,
    pub exit_byproduct: Option<RichText>,
    pub manual_pin_offset: Option<(f64, f64)>,
}

impl CycleIntermediate {
    #[must_use]
    pub fn new(id: impl Into<String>, scene: SceneGraph) -> Self {
        Self { id: id.into(), scene, label: None, entry_reagent: None, exit_byproduct: None, manual_pin_offset: None }
    }
    #[must_use]
    pub fn with_label(mut self, label: RichText) -> Self { self.label = Some(label); self }
    #[must_use]
    pub fn with_entry_reagent(mut self, reagent: RichText) -> Self { self.entry_reagent = Some(reagent); self }
    #[must_use]
    pub fn with_exit_byproduct(mut self, byproduct: RichText) -> Self { self.exit_byproduct = Some(byproduct); self }
    #[must_use]
    pub const fn with_pin_offset(mut self, dx: f64, dy: f64) -> Self {
        self.manual_pin_offset = Some((dx, dy));
        self
    }
}

/// Elliptical catalytic-cycle container for `3..=10` intermediates with tangent curved
/// entry/exit byproduct arcs and instant reflow on insert/delete.
#[derive(Clone, Debug)]
pub struct CatalyticCycle {
    pub frame: JournalFrame,
    pub intermediates: Vec<CycleIntermediate>,
    pub center_label: Option<RichText>,
    pub clockwise: bool,
    pub aspect_ratio: f64,
    pub min_clearance_pt: f64,
}

impl CatalyticCycle {
    #[must_use]
    pub fn new(frame: JournalFrame, intermediates: Vec<CycleIntermediate>) -> Self {
        Self { frame, intermediates, center_label: None, clockwise: true, aspect_ratio: 1.25, min_clearance_pt: 12.0 }
    }

    pub fn insert_intermediate(&mut self, index: usize, item: CycleIntermediate) {
        self.intermediates.insert(index.min(self.intermediates.len()), item);
    }

    pub fn remove_intermediate(&mut self, index: usize) -> Option<CycleIntermediate> {
        (index < self.intermediates.len()).then(|| self.intermediates.remove(index))
    }

    pub fn set_pin_offset(&mut self, id: &str, offset: Option<(f64, f64)>) -> bool {
        self.intermediates.iter_mut().find(|it| it.id == id).is_some_and(|it| { it.manual_pin_offset = offset; true })
    }

    pub fn layout(&self, style: &JournalStyle, fonts: &mut FontRegistry) -> Result<SmartSchemeOutput, SmartSchemeError> {
        let n = self.intermediates.len();
        if !(3..=10).contains(&n) { return Err(SmartSchemeError::InvalidCycleCount { count: n }); }

        let clearance = self.min_clearance_pt.max(MIN_OPTICAL_CLEARANCE_PT * 2.0);
        let aspect = self.aspect_ratio.clamp(0.75, 2.0);
        let label_gap = 3.0_f64.max(MIN_OPTICAL_CLEARANCE_PT);

        let mut nodes = Vec::with_capacity(n);
        for it in &self.intermediates {
            let mr = measure_scene_bounds(&it.scene, style, fonts)?;
            let (lw, lh) = it.label.as_ref().map_or((0.0, 0.0), |l| measure_rich_text(l, 7.5, TextAlign::Center, fonts));
            nodes.push((mr, lw, lh, mr.width().max(lw), mr.height() + if lh > 0.0 { label_gap + lh } else { 0.0 }));
        }

        let (cw, ch) = self.center_label.as_ref().map_or((0.0, 0.0), |c| measure_rich_text(c, 8.0, TextAlign::Center, fonts));
        let center_box = (cw > 0.0 || ch > 0.0).then(|| ModelRect::centered(Point2D::new(0.0, 0.0), cw, ch));

        let dir = if self.clockwise { -1.0 } else { 1.0 };
        let angles: Vec<f64> = (0..n).map(|i| FRAC_PI_2 + dir * TAU * (i as f64) / (n as f64)).collect();
        let sum_span: f64 = nodes.iter().map(|m| m.3.hypot(m.4) + clearance + 10.0).sum();
        let mut ry = (sum_span / (TAU * 0.5 * (1.0 + aspect))).max(32.0);
        let mut rx = ry * aspect;

        for _ in 0..80 {
            let rects: Vec<_> = (0..n)
                .map(|i| ModelRect::centered(Point2D::new(rx * angles[i].cos(), ry * angles[i].sin()), nodes[i].3, nodes[i].4))
                .collect();
            let clear = (0..n).all(|i| {
                ((i + 1)..n).all(|j| rects[i].distance(&rects[j]) >= clearance)
                    && center_box.is_none_or(|cb| rects[i].distance(&cb) >= clearance)
            });
            if clear { break; }
            ry *= 1.08;
            rx = ry * aspect;
        }

        let mut asm = SceneAssembler::new(&style.id);
        let (mut placed, mut spans, mut bounds) = (Vec::with_capacity(n), Vec::with_capacity(n * 2), ModelRect::empty());
        if let Some(cl) = &self.center_label && !cl.is_empty() {
            asm.push_text(Point2D::new(0.0, 0.0), cl.clone(), 8.0, TextAlign::Center);
            if let Some(cb) = center_box { bounds = bounds.union(cb); }
        }

        for i in 0..n {
            let it = &self.intermediates[i];
            let (mr, lw, lh, _, bh) = nodes[i];
            let auto = Point2D::new(rx * angles[i].cos(), ry * angles[i].sin());
            let (pdx, pdy) = it.manual_pin_offset.unwrap_or((0.0, 0.0));
            let pos = Point2D::new(auto.x + pdx, auto.y + pdy);
            let mc = mr.center();
            let (dx, dy) = (pos.x - mc.x, pos.y + bh * 0.5 - mr.height() * 0.5 - mc.y);
            asm.merge_translated(&it.scene, dx, dy);
            let mut ibox = mr.translate(dx, dy);
            if let Some(lbl) = &it.label && lh > 0.0 {
                let lp = Point2D::new(pos.x, ibox.min_y - label_gap - lh * 0.5);
                asm.push_text(lp, lbl.clone(), 7.5, TextAlign::Center);
                ibox = ibox.union(ModelRect::centered(lp, lw, lh));
            }
            bounds = bounds.union(ibox);
            placed.push(PlacedBox { id: it.id.clone(), auto_origin: auto, placed_origin: pos, manual_pin_offset: it.manual_pin_offset, bounds: ibox });
        }

        let arrow_margin = 3.5_f64.max(MIN_OPTICAL_CLEARANCE_PT * 2.0);
        for i in 0..n {
            let j = (i + 1) % n;
            let mid_t = angles[i] + dir * TAU / (n as f64) * 0.5;
            let p_mid = Point2D::new(rx * mid_t.cos(), ry * mid_t.sin());
            let start = ray_exit_rect(placed[i].placed_origin, p_mid, &placed[i].bounds.inflate(arrow_margin));
            let end = ray_exit_rect(placed[j].placed_origin, p_mid, &placed[j].bounds.inflate(arrow_margin));
            let ctrl = Point2D::new(2.0 * p_mid.x - 0.5 * (start.x + end.x), 2.0 * p_mid.y - 0.5 * (start.y + end.y));
            asm.push_arrow(ArrowKind::CurvedMechanism, start, end, Some(ctrl), None, None, 0.0);
            spans.push((start, end));

            let (tx, ty) = (-rx * mid_t.sin() * dir, ry * mid_t.cos() * dir);
            let tlen = tx.hypot(ty).max(1e-9);
            let nlen = p_mid.x.hypot(p_mid.y).max(1e-9);
            let (tang, out_n) = ((tx / tlen, ty / tlen), (p_mid.x / nlen, p_mid.y / nlen));
            let it = &self.intermediates[i];
            for (opt, is_entry) in [(&it.entry_reagent, true), (&it.exit_byproduct, false)] {
                if let Some(txt) = opt && !txt.is_empty() {
                    bounds = bounds.union(emit_byproduct_arc(&mut asm, &mut spans, p_mid, tang, out_n, txt, is_entry, fonts));
                }
            }
        }
        Ok(finalize_output(asm.scene, self.frame, style.geometry.fixed_bond_length_pt, placed, spans, n, 1, bounds))
    }
}

#[allow(clippy::too_many_arguments)]
fn emit_byproduct_arc(
    asm: &mut SceneAssembler, spans: &mut Vec<(Point2D, Point2D)>, p_mid: Point2D,
    tang: (f64, f64), out_n: (f64, f64), text: &RichText, is_entry: bool, fonts: &mut FontRegistry,
) -> ModelRect {
    let (tw, th) = measure_rich_text(text, 7.0, TextAlign::Center, fonts);
    let sgn = if is_entry { -1.0 } else { 1.0 };
    let outer = Point2D::new(p_mid.x + out_n.0 * 18.0 + sgn * tang.0 * 10.0, p_mid.y + out_n.1 * 18.0 + sgn * tang.1 * 10.0);
    let inner = Point2D::new(p_mid.x + out_n.0 * 2.5 + sgn * tang.0 * 2.5, p_mid.y + out_n.1 * 2.5 + sgn * tang.1 * 2.5);
    let ctrl = Point2D::new(p_mid.x + out_n.0 * 11.0 + sgn * tang.0 * 2.0, p_mid.y + out_n.1 * 11.0 + sgn * tang.1 * 2.0);
    let (s, e) = if is_entry { (outer, inner) } else { (inner, outer) };
    asm.push_arrow(ArrowKind::CurvedByproduct, s, e, Some(ctrl), None, None, 0.0);
    spans.push((s, e));
    let lpos = Point2D::new(outer.x + out_n.0 * (tw * 0.5 + 3.0), outer.y + out_n.1 * (th * 0.5 + 3.0));
    asm.push_text(lpos, text.clone(), 7.0, TextAlign::Center);
    ModelRect::centered(lpos, tw, th)
}

fn ray_exit_rect(origin: Point2D, target: Point2D, r: &ModelRect) -> Point2D {
    let (dx, dy) = (target.x - origin.x, target.y - origin.y);
    let mut t_min = f64::INFINITY;
    if dx.abs() > 1e-9 {
        let tx = if dx > 0.0 { (r.max_x - origin.x) / dx } else { (r.min_x - origin.x) / dx };
        if tx > 0.0 { t_min = t_min.min(tx); }
    }
    if dy.abs() > 1e-9 {
        let ty = if dy > 0.0 { (r.max_y - origin.y) / dy } else { (r.min_y - origin.y) / dy };
        if ty > 0.0 { t_min = t_min.min(ty); }
    }
    let t = if t_min.is_finite() { t_min.clamp(0.0, 0.9) } else { 0.0 };
    Point2D::new(origin.x + dx * t, origin.y + dy * t)
}

// =================================================================================================
// Container 3: ScopeGrid
// =================================================================================================

/// One substrate box inside a [`ScopeGrid`] (structure + live `@ref` label + yield/dr/ee caption).
#[derive(Clone, Debug)]
pub struct ScopeEntry {
    pub id: String,
    pub scene: SceneGraph,
    pub ref_label: String,
    pub metrics_caption: String,
    pub manual_pin_offset: Option<(f64, f64)>,
}

impl ScopeEntry {
    #[must_use]
    pub fn new(id: impl Into<String>, scene: SceneGraph, ref_label: impl Into<String>, metrics_caption: impl Into<String>) -> Self {
        Self { id: id.into(), scene, ref_label: ref_label.into(), metrics_caption: metrics_caption.into(), manual_pin_offset: None }
    }

    #[must_use]
    pub const fn with_pin_offset(mut self, dx: f64, dy: f64) -> Self {
        self.manual_pin_offset = Some((dx, dy));
        self
    }

    fn formatted_caption(&self, compact: bool) -> RichText {
        let r = self.ref_label.trim().trim_start_matches('@');
        let m = self.metrics_caption.trim();
        let markup = match (r.is_empty(), m.is_empty(), compact) {
            (true, _, _) => m.to_owned(),
            (false, true, _) => format!("**{r}**"),
            (false, false, true) => format!("**{r}**\n{m}"),
            (false, false, false) => format!("**{r}**, {m}"),
        };
        RichText::from_markup(&markup)
    }
}

/// Multi-column substrate scope grid that automatically balances columns across
/// `Acs2Col <-> Acs1Col <-> AcsToc` without ever scaling bond lengths.
#[derive(Clone, Debug)]
pub struct ScopeGrid {
    pub frame: JournalFrame,
    pub entries: Vec<ScopeEntry>,
    pub header: Option<RichText>,
    pub frame_cells: bool,
    pub min_clearance_pt: f64,
}

impl ScopeGrid {
    #[must_use]
    pub fn new(frame: JournalFrame, entries: Vec<ScopeEntry>) -> Self {
        Self { frame, entries, header: None, frame_cells: true, min_clearance_pt: 6.0 }
    }

    pub fn set_pin_offset(&mut self, id: &str, offset: Option<(f64, f64)>) -> bool {
        self.entries.iter_mut().find(|e| e.id == id).is_some_and(|e| { e.manual_pin_offset = offset; true })
    }

    /// Reflows this exact grid (preserving every manual pin offset) into a new target frame.
    pub fn reflow_to(&self, frame: JournalFrame, style: &JournalStyle, fonts: &mut FontRegistry) -> Result<SmartSchemeOutput, SmartSchemeError> {
        let mut cloned = self.clone();
        cloned.frame = frame;
        cloned.layout(style, fonts)
    }

    pub fn layout(&self, style: &JournalStyle, fonts: &mut FontRegistry) -> Result<SmartSchemeOutput, SmartSchemeError> {
        let n = self.entries.len();
        if n == 0 { return Err(SmartSchemeError::EmptyContainer("ScopeGrid")); }

        let compact = self.frame.is_compact_toc();
        let (cap_size, pad, tgap) = if compact { (6.0, 2.0, 2.0) } else { (7.0, 3.5, 3.0) };
        let gutter = if compact {
            self.min_clearance_pt.clamp(MIN_OPTICAL_CLEARANCE_PT * 1.5, 3.5)
        } else {
            self.min_clearance_pt.max(MIN_OPTICAL_CLEARANCE_PT * 2.0)
        };

        let mut cells = Vec::with_capacity(n);
        for e in &self.entries {
            let mr = measure_scene_bounds(&e.scene, style, fonts)?;
            let cap = e.formatted_caption(compact);
            let (cw, ch) = measure_rich_text(&cap, cap_size, TextAlign::Center, fonts);
            cells.push((mr, cap, cw, ch, mr.width().max(cw) + 2.0 * pad, mr.height() + if ch > 0.0 { tgap + ch } else { 0.0 } + 2.0 * pad));
        }

        let col_w = cells.iter().map(|c| c.4).fold(0.0_f64, f64::max);
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let max_cols = (((self.frame.width_pt() + gutter) / (col_w + gutter)).floor().max(1.0) as usize).min(n);
        let rows = n.div_ceil(max_cols);
        let cols = n.div_ceil(rows).min(max_cols).max(1);

        let mut row_h = vec![0.0_f64; rows];
        for (i, c) in cells.iter().enumerate() { row_h[i / cols] = row_h[i / cols].max(c.5); }

        let mut asm = SceneAssembler::new(&style.id);
        let (mut placed, mut bounds, mut y_cur) = (Vec::with_capacity(n), ModelRect::empty(), 0.0_f64);
        if let Some(hdr) = &self.header && !hdr.is_empty() {
            let (hw, hh) = measure_rich_text(hdr, 8.5, TextAlign::Left, fonts);
            let gw = cols as f64 * col_w + (cols.saturating_sub(1) as f64) * gutter;
            asm.push_text(Point2D::new(0.0, -hh * 0.5), hdr.clone(), 8.5, TextAlign::Left);
            bounds = bounds.union(ModelRect::new(0.0, -hh, hw.max(gw), 0.0));
            y_cur = -hh - gutter;
        }

        for (r, &rh) in row_h.iter().enumerate() {
            let (top, bot) = (y_cur, y_cur - rh);
            for c in 0..cols {
                let idx = r * cols + c;
                if idx >= n { break; }
                let e = &self.entries[idx];
                let (mr, ref cap, cw, ch, _, _) = cells[idx];
                let auto = Point2D::new(c as f64 * (col_w + gutter) + col_w * 0.5, (top + bot) * 0.5);
                let (pdx, pdy) = e.manual_pin_offset.unwrap_or((0.0, 0.0));
                let pos = Point2D::new(auto.x + pdx, auto.y + pdy);
                let brect = ModelRect::centered(pos, col_w, rh);
                if self.frame_cells { asm.push_callout(brect, "#d1d5db", 3.0); }

                let mol_bot = brect.min_y + pad + if ch > 0.0 { ch + tgap } else { 0.0 };
                let mol_cy = (brect.max_y - pad + mol_bot) * 0.5;
                let mc = mr.center();
                asm.merge_translated(&e.scene, pos.x - mc.x, mol_cy - mc.y);
                let cap_pos = Point2D::new(pos.x, brect.min_y + pad + ch * 0.5);
                if ch > 0.0 { asm.push_text(cap_pos, cap.clone(), cap_size, TextAlign::Center); }

                let actual = if self.frame_cells {
                    brect
                } else {
                    let mp = mr.translate(pos.x - mc.x, mol_cy - mc.y);
                    if ch > 0.0 { mp.union(ModelRect::centered(cap_pos, cw, ch)) } else { mp }
                };
                bounds = bounds.union(actual);
                placed.push(PlacedBox { id: e.id.clone(), auto_origin: auto, placed_origin: pos, manual_pin_offset: e.manual_pin_offset, bounds: actual });
            }
            y_cur = bot - gutter;
        }
        Ok(finalize_output(asm.scene, self.frame, style.geometry.fixed_bond_length_pt, placed, Vec::new(), cols, rows, bounds))
    }
}

// =================================================================================================
// Total-Synthesis & Projection Geometry Primitives
// =================================================================================================

fn display_line(p0: Point2D, p1: Point2D, width_pt: f32, color_rgba: u32) -> DisplayLine {
    let (a, b) = (to_display(p0), to_display(p1));
    DisplayLine {
        x1: a.x as f32, y1: a.y as f32, x2: b.x as f32, y2: b.y as f32,
        width_pt, color_rgba, cap: LineCap::Round, dashed: false,
    }
}

fn front_vpath(group_id: impl Into<String>, verbs: Vec<PathVerb>, width_pt: f32, color_rgba: u32) -> DisplayVectorPath {
    DisplayVectorPath {
        layer: VectorPathLayer::Front, group_id: group_id.into(), verbs,
        fill_rgba: None, stroke_rgba: Some(color_rgba), stroke_width_pt: width_pt,
        stroke_cap: LineCap::Round, dashed: false,
    }
}

/// Sampled sinusoidal vector stroke (in model space `pt`, y-up) with ready-to-emit display paths.
#[derive(Clone, Debug, PartialEq)]
pub struct WavyStrokeGeometry {
    pub points: Vec<Point2D>,
    pub segments: Vec<(Point2D, Point2D)>,
    pub path_verbs: Vec<PathVerb>,
    pub midpoint: Point2D,
    pub normal: (f64, f64),
    pub span_pt: f64,
}

impl WavyStrokeGeometry {
    #[must_use]
    pub fn to_display_lines(&self, width_pt: f32, color_rgba: u32) -> Vec<DisplayLine> {
        self.segments.iter().map(|&(a, b)| display_line(a, b, width_pt, color_rgba)).collect()
    }

    #[must_use]
    pub fn to_display_vector_path(&self, group_id: impl Into<String>, width_pt: f32, color_rgba: u32) -> DisplayVectorPath {
        front_vpath(group_id, self.path_verbs.clone(), width_pt, color_rgba)
    }
}

fn build_perpendicular_wave(
    center: Point2D, dir: (f64, f64), osc: (f64, f64),
    span_pt: f64, amplitude_pt: f64, cycles: f64, samples: usize,
) -> WavyStrokeGeometry {
    let steps = samples.max(8);
    let (mut points, mut path_verbs) = (Vec::with_capacity(steps + 1), Vec::with_capacity(steps + 1));
    for i in 0..=steps {
        let u = (i as f64) / (steps as f64);
        let (s, w) = ((u - 0.5) * span_pt, (u * cycles * TAU).sin() * amplitude_pt);
        let pt = Point2D::new(center.x + dir.0 * s + osc.0 * w, center.y + dir.1 * s + osc.1 * w);
        let d = to_display(pt);
        let xy = [d.x as f32, d.y as f32];
        path_verbs.push(if i == 0 { PathVerb::MoveTo(xy) } else { PathVerb::LineTo(xy) });
        points.push(pt);
    }
    let segments = points.windows(2).map(|w| (w[0], w[1])).collect();
    WavyStrokeGeometry { points, segments, path_verbs, midpoint: center, normal: dir, span_pt }
}

fn bond_frame(p0: Point2D, p1: Point2D) -> (f64, (f64, f64), (f64, f64)) {
    let (dx, dy) = (p1.x - p0.x, p1.y - p0.y);
    let len = dx.hypot(dy);
    let (ux, uy) = if len > 1e-9 { (dx / len, dy / len) } else { (1.0, 0.0) };
    (len, (ux, uy), (-uy, ux))
}

/// Builds a wavy perpendicular retrosynthetic bond-cleavage slash bisecting `bond_p0 -> bond_p1`.
#[must_use]
pub fn build_retrosynthetic_disconnection_slash(bond_p0: Point2D, bond_p1: Point2D) -> WavyStrokeGeometry {
    let (len, axis, perp) = bond_frame(bond_p0, bond_p1);
    let mid = Point2D::new((bond_p0.x + bond_p1.x) * 0.5, (bond_p0.y + bond_p1.y) * 0.5);
    build_perpendicular_wave(mid, perp, axis, (len * 0.85).clamp(8.0, 14.0), 1.5, 2.5, 24)
}

/// SAR / R-group table attachment bond (`p0 -> p1`) terminated by a perpendicular wavy cut at `p1`.
#[derive(Clone, Debug, PartialEq)]
pub struct WavyCutAttachment {
    pub bond_start: Point2D,
    pub bond_end: Point2D,
    pub wave: WavyStrokeGeometry,
}

impl WavyCutAttachment {
    #[must_use]
    pub fn to_display_lines(&self, width_pt: f32, color_rgba: u32) -> Vec<DisplayLine> {
        let mut lines = vec![display_line(self.bond_start, self.bond_end, width_pt, color_rgba)];
        lines.extend(self.wave.to_display_lines(width_pt, color_rgba));
        lines
    }

    #[must_use]
    pub fn to_display_vector_path(&self, group_id: impl Into<String>, width_pt: f32, color_rgba: u32) -> DisplayVectorPath {
        let (a, b) = (to_display(self.bond_start), to_display(self.bond_end));
        let mut verbs = vec![PathVerb::MoveTo([a.x as f32, a.y as f32]), PathVerb::LineTo([b.x as f32, b.y as f32])];
        verbs.extend(self.wave.path_verbs.iter().copied());
        front_vpath(group_id, verbs, width_pt, color_rgba)
    }
}

/// Builds a wavy-cut attachment bond from `p0` to `p1` (standard R-group / SAR attachment mark).
#[must_use]
pub fn build_wavy_cut_attachment_bond(p0: Point2D, p1: Point2D) -> WavyCutAttachment {
    let (len, axis, perp) = bond_frame(p0, p1);
    let wave = build_perpendicular_wave(p1, perp, axis, (len * 0.72).clamp(6.5, 11.5), 1.35, 2.0, 20);
    WavyCutAttachment { bond_start: p0, bond_end: p1, wave }
}

/// Builds a Newman projection (`SceneGraph`, `14.4 pt` spoke length) in staggered (`60 deg`) or
/// eclipsed (`20 deg` visual offset) conformation.
#[must_use]
pub fn build_newman_projection(front_substituents: [&str; 3], back_substituents: [&str; 3], staggered: bool) -> SceneGraph {
    let mut g = SceneGraph::new("acs_journal_14_4pt");
    let (bond_len, radius) = (DEFAULT_ACS_BOND_LENGTH_PT, DEFAULT_ACS_BOND_LENGTH_PT * 0.5);
    g.shapes.push(SchemeShape {
        id: ShapeId(1),
        kind: SchemeShapeKind::ArcBracket {
            center: Point2D::new(0.0, 0.0), radius_pt: radius, start_deg: 0.0, end_deg: 360.0,
            stroke_hex: "#000000".to_owned(), stroke_width_pt: 0.65,
        },
    });
    let (mut na, mut nb) = (1u64, 1u64);
    let front_c = AtomId(next_u64(&mut na));
    g.atoms.push(SceneAtom::new(front_c, "C", 0.0, 0.0));
    let front_angles = [90.0_f64, 210.0, 330.0];
    let back_offset = if staggered { -60.0 } else { -20.0 };

    for (deg, lbl) in front_angles.into_iter().zip(front_substituents) {
        let r = deg.to_radians();
        let aid = AtomId(next_u64(&mut na));
        let mut a = SceneAtom::new(aid, "C", bond_len * r.cos(), bond_len * r.sin());
        if !lbl.trim().is_empty() { a.label_override = Some(lbl.trim().to_owned()); }
        g.atoms.push(a);
        g.bonds.push(SceneBond::new(BondId(next_u64(&mut nb)), front_c, aid, BondOrder::Single));
    }
    for (deg, lbl) in front_angles.into_iter().zip(back_substituents) {
        let r = (deg + back_offset).to_radians();
        let (rim, tip) = (AtomId(next_u64(&mut na)), AtomId(next_u64(&mut na)));
        g.atoms.push(SceneAtom::new(rim, "C", radius * r.cos(), radius * r.sin()));
        let mut a = SceneAtom::new(tip, "C", (radius + bond_len) * r.cos(), (radius + bond_len) * r.sin());
        if !lbl.trim().is_empty() { a.label_override = Some(lbl.trim().to_owned()); }
        g.atoms.push(a);
        g.bonds.push(SceneBond::new(BondId(next_u64(&mut nb)), rim, tip, BondOrder::Single));
    }
    g
}

/// Builds a Haworth pyranose perspective projection (`SceneGraph`) for up to five `(up, down)`
/// axial substituent pairs on ring carbons `C1..=C5` (with ring oxygen at `O5`).
#[must_use]
pub fn build_haworth_pyranose(substituents: &[(&str, &str)]) -> SceneGraph {
    let mut g = SceneGraph::new("acs_journal_14_4pt");
    let ring: [(u64, &str, f64, f64); 6] = [
        (1, "C", 24.0, 0.0), (2, "C", 7.2, -11.0), (3, "C", -7.2, -11.0),
        (4, "C", -24.0, 0.0), (5, "C", -16.5, 11.5), (6, "O", 16.5, 11.5),
    ];
    for (id, el, x, y) in ring { g.atoms.push(SceneAtom::new(AtomId(id), el, x, y)); }
    let edges = [
        (1, 2, BondStereo::SolidWedge, false), (2, 3, BondStereo::None, true),
        (4, 3, BondStereo::SolidWedge, false), (4, 5, BondStereo::None, false),
        (5, 6, BondStereo::None, false), (6, 1, BondStereo::None, false),
    ];
    let (mut na, mut nb) = (7u64, 1u64);
    for (a, b, stereo, bold) in edges {
        let mut bond = SceneBond::new(BondId(next_u64(&mut nb)), AtomId(a), AtomId(b), BondOrder::Single);
        bond.stereo = stereo;
        bond.bold = bold;
        g.bonds.push(bond);
    }
    for (idx, &(up, down)) in substituents.iter().take(5).enumerate() {
        let (cid, _, cx, cy) = ring[idx];
        for (lbl, dy) in [(up, DEFAULT_ACS_BOND_LENGTH_PT), (down, -DEFAULT_ACS_BOND_LENGTH_PT)] {
            if !lbl.trim().is_empty() {
                let aid = AtomId(next_u64(&mut na));
                let mut a = SceneAtom::new(aid, "C", cx, cy + dy);
                a.label_override = Some(lbl.trim().to_owned());
                g.atoms.push(a);
                g.bonds.push(SceneBond::new(BondId(next_u64(&mut nb)), AtomId(cid), aid, BondOrder::Single));
            }
        }
    }
    g
}

/// Substituent specification for [`build_fischer_projection`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FischerSubstituents<'a> {
    pub top: &'a str,
    pub bottom: &'a str,
    pub centers: &'a [(&'a str, &'a str)],
}

/// Builds a vertical Fischer projection (`SceneGraph`, exact `14.4 pt` bond lengths).
#[must_use]
pub fn build_fischer_projection(substituents: &FischerSubstituents<'_>) -> SceneGraph {
    let mut g = SceneGraph::new("acs_journal_14_4pt");
    let step = DEFAULT_ACS_BOND_LENGTH_PT;
    let n = substituents.centers.len();
    let top_y = ((n + 1) as f64) * step * 0.5;
    let (mut na, mut nb) = (1u64, 1u64);

    let top_id = AtomId(next_u64(&mut na));
    let mut top_a = SceneAtom::new(top_id, "C", 0.0, top_y);
    if !substituents.top.trim().is_empty() { top_a.label_override = Some(substituents.top.trim().to_owned()); }
    g.atoms.push(top_a);
    let mut prev = top_id;

    for (i, &(left, right)) in substituents.centers.iter().enumerate() {
        let cy = top_y - ((i + 1) as f64) * step;
        let cid = AtomId(next_u64(&mut na));
        g.atoms.push(SceneAtom::new(cid, "C", 0.0, cy));
        g.bonds.push(SceneBond::new(BondId(next_u64(&mut nb)), prev, cid, BondOrder::Single));
        for (lbl, dx) in [(left, -step), (right, step)] {
            if !lbl.trim().is_empty() {
                let sid = AtomId(next_u64(&mut na));
                let mut sub = SceneAtom::new(sid, "C", dx, cy);
                sub.label_override = Some(lbl.trim().to_owned());
                g.atoms.push(sub);
                g.bonds.push(SceneBond::new(BondId(next_u64(&mut nb)), cid, sid, BondOrder::Single));
            }
        }
        prev = cid;
    }

    let bot_id = AtomId(next_u64(&mut na));
    let mut bot_a = SceneAtom::new(bot_id, "C", 0.0, top_y - ((n + 1) as f64) * step);
    if !substituents.bottom.trim().is_empty() { bot_a.label_override = Some(substituents.bottom.trim().to_owned()); }
    g.atoms.push(bot_a);
    g.bonds.push(SceneBond::new(BondId(next_u64(&mut nb)), prev, bot_id, BondOrder::Single));
    g
}

//! Authoritative `DisplayScene`, `HitIndexBuffer`, and `rstar` spatial index.

use chem_model::AtomId;
use rstar::{AABB, RTree, RTreeObject};
use serde::{Deserialize, Serialize};

use crate::geom::{Rect, RectF, Vec2, polygon_intersects_rect, segment_rect_distance};
use crate::text::GlyphOutline;

/// Line cap style matching `apps/desktop/src-tauri/src/ipc_wire.rs`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[repr(u8)]
pub enum LineCap {
    Round = 0,
    Butt = 1,
    Square = 2,
}

/// Font family enum matching `apps/desktop/src-tauri/src/ipc_wire.rs`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[repr(u8)]
pub enum FontFamilyId {
    Arimo = 0,
    StixTwoText = 1,
    StixTwoMath = 2,
    Inter = 3,
    JetBrainsMono = 4,
}

/// Interactive hit-target kind matching the `BSDS v2` contract shared with
/// `apps/desktop/src-tauri/src/ipc_wire.rs` (`u32` wire tags).
///
/// Scheme primitives carry prefixed string IDs: `"arr_*"` (arrows), `"txt_*"` (text boxes),
/// `"shp_*"` (framing shapes), `"stm_*"` (chemistry stamps).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[repr(u32)]
pub enum HitKind {
    Atom = 0,
    Bond = 1,
    Superatom = 2,
    Label = 3,
    Arrow = 4,
    TextBox = 5,
    Shape = 6,
    Stamp = 7,
}

impl HitKind {
    /// Decodes a `u32` wire tag.
    #[must_use]
    pub const fn from_wire(tag: u32) -> Option<Self> {
        match tag {
            0 => Some(Self::Atom),
            1 => Some(Self::Bond),
            2 => Some(Self::Superatom),
            3 => Some(Self::Label),
            4 => Some(Self::Arrow),
            5 => Some(Self::TextBox),
            6 => Some(Self::Shape),
            7 => Some(Self::Stamp),
            _ => None,
        }
    }
}

/// One vector stroke line segment in display space (`pt`, y-down).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DisplayLine {
    pub x1: f32,
    pub y1: f32,
    pub x2: f32,
    pub y2: f32,
    pub width_pt: f32,
    pub color_rgba: u32,
    pub cap: LineCap,
    pub dashed: bool,
}

/// One filled polygon (e.g., tapered 4-vertex solid wedge) in display space (`pt`, y-down).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DisplayPolygon {
    pub color_rgba: u32,
    pub points: Vec<[f32; 2]>,
}

/// One Rust-positioned text glyph run for Canvas2D / editable SVG (`pt`, y-down).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DisplayGlyphRun {
    pub x: f32,
    pub y: f32,
    pub font_size_pt: f32,
    pub color_rgba: u32,
    pub font_family: FontFamilyId,
    pub bold: bool,
    pub italic: bool,
    pub text: String,
    pub ink_width_pt: f32,
}

/// Flat hit-test AABB entry serialized into `HitIndexBuffer` for TS read-only `rbush`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HitEntry {
    pub kind: HitKind,
    /// Prefixed stable string ID (`"a_104"`, `"b_1"`, `"s_1"`).
    pub id: String,
    pub min_x: f32,
    pub min_y: f32,
    pub max_x: f32,
    pub max_y: f32,
    pub anchor_x: f32,
    pub anchor_y: f32,
    pub aux_x: f32,
    pub aux_y: f32,
}

/// Recorded tight-ink and margin-inflated label boxes for automated overlap QA (V7).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct LabelBox {
    pub atom_id: AtomId,
    pub tight_ink: RectF,
    pub margin_box: RectF,
}

/// Complete output of the single authoritative Rust layout compiler (`crates/chem-layout`).
///
/// Paint order (identical in Canvas2D, PDF, SVG and PNG):
/// `backdrop_polygons` -> `backdrop_lines` -> `lines` -> `polygons` -> glyphs.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DisplayScene {
    pub flags: u32,
    pub bounds: RectF,
    /// Layered fills painted strictly behind bonds (callout fills, header bars, ring fills,
    /// atom badges, radical-lobe fills, text-box backgrounds, block arrows).
    #[serde(default)]
    pub backdrop_polygons: Vec<DisplayPolygon>,
    /// Layered strokes painted behind bonds (callout borders, arc brackets, badge rims).
    #[serde(default)]
    pub backdrop_lines: Vec<DisplayLine>,
    pub lines: Vec<DisplayLine>,
    pub polygons: Vec<DisplayPolygon>,
    pub glyph_runs: Vec<DisplayGlyphRun>,
    pub glyph_outlines: Vec<GlyphOutline>,
    pub hit_entries: Vec<HitEntry>,
    pub label_boxes: Vec<LabelBox>,
}

impl DisplayScene {
    /// Builds an `rstar` spatial R-tree index over all hit targets in this display scene.
    #[must_use]
    pub fn build_spatial_index(&self) -> SpatialHitIndex {
        let items: Vec<IndexedHit> = self
            .hit_entries
            .iter()
            .cloned()
            .map(|entry| IndexedHit { entry })
            .collect();
        SpatialHitIndex {
            tree: RTree::bulk_load(items),
        }
    }

    /// Counts geometric overlaps between bond lines/wedge polygons and atom label tight-ink AABBs.
    /// A compliant publication layout must return `0`.
    #[must_use]
    pub fn count_bond_label_overlaps(&self) -> usize {
        let mut overlaps = 0usize;
        for lb in &self.label_boxes {
            let ink: Rect = lb.tight_ink.to_rect();
            for line in &self.lines {
                let a = Vec2::new(f64::from(line.x1), f64::from(line.y1));
                let b = Vec2::new(f64::from(line.x2), f64::from(line.y2));
                // The painted stroke extends `width/2` on each side of the centerline (and past
                // the ends for round/square caps), so ink overlaps when the centerline comes
                // closer than half the stroke width.
                let half_width = f64::from(line.width_pt) * 0.5;
                if segment_rect_distance(a, b, &ink) < half_width - 1e-4 {
                    overlaps += 1;
                }
            }
            for poly in &self.polygons {
                let pts: Vec<Vec2> = poly
                    .points
                    .iter()
                    .map(|p| Vec2::new(f64::from(p[0]), f64::from(p[1])))
                    .collect();
                if polygon_intersects_rect(&pts, &ink) {
                    overlaps += 1;
                }
            }
        }
        overlaps
    }
}

/// Wrapper implementing `rstar::RTreeObject` for [`HitEntry`].
#[derive(Clone, Debug, PartialEq)]
pub struct IndexedHit {
    pub entry: HitEntry,
}

impl RTreeObject for IndexedHit {
    type Envelope = AABB<[f32; 2]>;

    fn envelope(&self) -> Self::Envelope {
        AABB::from_corners(
            [self.entry.min_x, self.entry.min_y],
            [self.entry.max_x, self.entry.max_y],
        )
    }
}

/// Rust-side `rstar` spatial index over atoms, bonds, superatoms, and labels.
#[derive(Clone, Debug)]
pub struct SpatialHitIndex {
    tree: RTree<IndexedHit>,
}

impl SpatialHitIndex {
    /// Returns all hit entries whose AABB intersects a square of half-size `radius_pt` around `(x, y)`.
    #[must_use]
    pub fn query_point(&self, x: f32, y: f32, radius_pt: f32) -> Vec<&HitEntry> {
        let env = AABB::from_corners([x - radius_pt, y - radius_pt], [x + radius_pt, y + radius_pt]);
        self.tree
            .locate_in_envelope_intersecting(env)
            .map(|h| &h.entry)
            .collect()
    }

    /// Returns all hit entries whose AABB intersects `rect`.
    #[must_use]
    pub fn query_rect(&self, rect: RectF) -> Vec<&HitEntry> {
        let env = AABB::from_corners([rect.min_x, rect.min_y], [rect.max_x, rect.max_y]);
        self.tree
            .locate_in_envelope_intersecting(env)
            .map(|h| &h.entry)
            .collect()
    }

    #[must_use]
    pub fn len(&self) -> usize {
        self.tree.size()
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.tree.size() == 0
    }
}

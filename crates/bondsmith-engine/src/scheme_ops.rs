//! Freeform multi-molecule reaction-scheme artboard operations on the canonical `SceneGraph`.
//!
//! Everything here follows the same single-boundary coordinate contract as [`crate::draw_ops`]:
//! every UI payload carries display-space (`Y-down`) `pt`, converted exactly once to scene space
//! (`Y-up`). All authoritative geometry (fragment connectivity, duplication with fresh ids,
//! alignment / distribution, smallest-ring perception for ring fills) lives in Rust; TypeScript only
//! sends ids and pointer deltas.

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use chem_model::{
    ArrowId, ArrowKind, AtomBadge, AtomId, BondId, ChemStamp, ChemStampKind, Point2D, RadicalLobe,
    RichText, RingFill, RingFillId, SceneGraph, SchemeArrow, SchemeShape, SchemeShapeKind, ShapeId,
    StampId, SuperatomId, TextAlign, TextBox, TextBoxId,
};
use serde::{Deserialize, Serialize};

use crate::draw_ops::{display_to_scene, resolve_atom, resolve_bond};

/// Default subtle ring-fill opacity for the pre-tinted pastel swatches (`#dbeafe`, `#dcfce7`, ...).
pub const RING_FILL_OPACITY: f32 = 0.9;

/// Mixed selection of every first-class scene object (all ids are prefixed strings).
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct SchemeSelection {
    #[serde(default)]
    pub atom_ids: Vec<String>,
    #[serde(default)]
    pub bond_ids: Vec<String>,
    #[serde(default)]
    pub arrow_ids: Vec<String>,
    #[serde(default)]
    pub text_ids: Vec<String>,
    #[serde(default)]
    pub shape_ids: Vec<String>,
    #[serde(default)]
    pub stamp_ids: Vec<String>,
}

impl SchemeSelection {
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.atom_ids.is_empty()
            && self.bond_ids.is_empty()
            && self.arrow_ids.is_empty()
            && self.text_ids.is_empty()
            && self.shape_ids.is_empty()
            && self.stamp_ids.is_empty()
    }

    #[must_use]
    pub fn object_count(&self) -> usize {
        self.atom_ids.len()
            + self.bond_ids.len()
            + self.arrow_ids.len()
            + self.text_ids.len()
            + self.shape_ids.len()
            + self.stamp_ids.len()
    }
}

/// Resolved, validated selection.
#[derive(Clone, Debug, Default)]
pub struct Resolved {
    pub atoms: BTreeSet<AtomId>,
    pub bonds: BTreeSet<BondId>,
    pub arrows: BTreeSet<ArrowId>,
    pub texts: BTreeSet<TextBoxId>,
    pub shapes: BTreeSet<ShapeId>,
    pub stamps: BTreeSet<StampId>,
}

impl Resolved {
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty()
            && self.bonds.is_empty()
            && self.arrows.is_empty()
            && self.texts.is_empty()
            && self.shapes.is_empty()
            && self.stamps.is_empty()
    }

    /// Selected atoms plus both endpoints of every selected bond (including ring-crossing bonds).
    #[must_use]
    pub fn atoms_with_bond_ends(&self, g: &SceneGraph) -> BTreeSet<AtomId> {
        let mut out = self.atoms.clone();
        for b in &g.bonds {
            if self.bonds.contains(&b.id) {
                out.insert(b.begin);
                out.insert(b.end);
            }
        }
        for rc in &g.ring_crossing_bonds {
            if self.bonds.contains(&rc.id) {
                out.insert(rc.external_atom);
                out.extend(rc.ring_atom_ids.iter().copied());
            }
        }
        out
    }
}

fn parse_id<T: std::str::FromStr>(raw: &str, what: &str) -> Result<T, String>
where
    T::Err: std::fmt::Display,
{
    raw.trim()
        .parse::<T>()
        .map_err(|e| format!("invalid {what} id `{raw}`: {e}"))
}

/// Resolves and validates every id in `sel` against `g` (unknown ids are an explicit error).
pub fn resolve(g: &SceneGraph, sel: &SchemeSelection) -> Result<Resolved, String> {
    let mut r = Resolved::default();
    for raw in &sel.atom_ids {
        r.atoms.insert(resolve_atom(g, raw)?);
    }
    for raw in &sel.bond_ids {
        r.bonds.insert(resolve_bond(g, raw)?);
    }
    for raw in &sel.arrow_ids {
        let id: ArrowId = parse_id(raw, "arrow")?;
        if !g.arrows.iter().any(|a| a.id == id) {
            return Err(format!("arrow {id} not found"));
        }
        r.arrows.insert(id);
    }
    for raw in &sel.text_ids {
        let id: TextBoxId = parse_id(raw, "text box")?;
        if !g.text_boxes.iter().any(|t| t.id == id) {
            return Err(format!("text box {id} not found"));
        }
        r.texts.insert(id);
    }
    for raw in &sel.shape_ids {
        let id: ShapeId = parse_id(raw, "shape")?;
        if !g.shapes.iter().any(|s| s.id == id) {
            return Err(format!("shape {id} not found"));
        }
        r.shapes.insert(id);
    }
    for raw in &sel.stamp_ids {
        let id: StampId = parse_id(raw, "stamp")?;
        if !g.stamps.iter().any(|s| s.id == id) {
            return Err(format!("stamp {id} not found"));
        }
        r.stamps.insert(id);
    }
    Ok(r)
}

// ---------------------------------------------------------------------------
// Fresh ids
// ---------------------------------------------------------------------------

#[must_use]
pub fn next_atom_id(g: &SceneGraph) -> AtomId {
    AtomId(g.atoms.iter().map(|a| a.id.0).max().unwrap_or(0) + 1)
}
#[must_use]
pub fn next_bond_id(g: &SceneGraph) -> BondId {
    let top = g.bonds.iter().map(|b| b.id.0).max().unwrap_or(0);
    let cross = g
        .ring_crossing_bonds
        .iter()
        .map(|b| b.id.0)
        .max()
        .unwrap_or(0);
    BondId(top.max(cross) + 1)
}
#[must_use]
pub fn next_superatom_id(g: &SceneGraph) -> SuperatomId {
    SuperatomId(g.superatoms.iter().map(|s| s.id.0).max().unwrap_or(0) + 1)
}
#[must_use]
pub fn next_arrow_id(g: &SceneGraph) -> ArrowId {
    ArrowId(g.arrows.iter().map(|a| a.id.0).max().unwrap_or(0) + 1)
}
#[must_use]
pub fn next_text_id(g: &SceneGraph) -> TextBoxId {
    TextBoxId(g.text_boxes.iter().map(|t| t.id.0).max().unwrap_or(0) + 1)
}
#[must_use]
pub fn next_shape_id(g: &SceneGraph) -> ShapeId {
    ShapeId(g.shapes.iter().map(|s| s.id.0).max().unwrap_or(0) + 1)
}
#[must_use]
pub fn next_stamp_id(g: &SceneGraph) -> StampId {
    StampId(g.stamps.iter().map(|s| s.id.0).max().unwrap_or(0) + 1)
}
#[must_use]
pub fn next_ring_fill_id(g: &SceneGraph) -> RingFillId {
    RingFillId(g.ring_fills.iter().map(|r| r.id.0).max().unwrap_or(0) + 1)
}

// ---------------------------------------------------------------------------
// Geometry transforms over every primitive (scene space)
// ---------------------------------------------------------------------------

fn tp(p: Point2D, dx: f64, dy: f64) -> Point2D {
    Point2D::new(p.x + dx, p.y + dy)
}

pub fn translate_arrow(a: &mut SchemeArrow, dx: f64, dy: f64) {
    a.start = tp(a.start, dx, dy);
    a.end = tp(a.end, dx, dy);
    a.control = a.control.map(|c| tp(c, dx, dy));
}

pub fn translate_shape(s: &mut SchemeShape, dx: f64, dy: f64) {
    match &mut s.kind {
        SchemeShapeKind::CalloutBox { min, max, .. }
        | SchemeShapeKind::HeaderBar { min, max, .. } => {
            *min = tp(*min, dx, dy);
            *max = tp(*max, dx, dy);
        }
        SchemeShapeKind::ArcBracket { center, .. } => *center = tp(*center, dx, dy),
    }
}

/// Translates the resolved selection by a scene-space delta.
pub fn translate_resolved(g: &mut SceneGraph, r: &Resolved, dx: f64, dy: f64) {
    let atoms = r.atoms_with_bond_ends(g);
    for a in &mut g.atoms {
        if atoms.contains(&a.id) {
            a.position = tp(a.position, dx, dy);
        }
    }
    for a in &mut g.arrows {
        if r.arrows.contains(&a.id) {
            translate_arrow(a, dx, dy);
        }
    }
    for t in &mut g.text_boxes {
        if r.texts.contains(&t.id) {
            t.pos = tp(t.pos, dx, dy);
        }
    }
    for s in &mut g.shapes {
        if r.shapes.contains(&s.id) {
            translate_shape(s, dx, dy);
        }
    }
    for s in &mut g.stamps {
        if r.stamps.contains(&s.id) {
            s.pos = tp(s.pos, dx, dy);
        }
    }
}

/// Uniformly scales every coordinate (atoms + scheme primitives) about the origin.
pub fn scale_scene(g: &mut SceneGraph, s: f64) {
    let sp = |p: Point2D| Point2D::new(p.x * s, p.y * s);
    for a in &mut g.atoms {
        a.position = sp(a.position);
    }
    for a in &mut g.arrows {
        a.start = sp(a.start);
        a.end = sp(a.end);
        a.control = a.control.map(sp);
    }
    for t in &mut g.text_boxes {
        t.pos = sp(t.pos);
    }
    for sh in &mut g.shapes {
        match &mut sh.kind {
            SchemeShapeKind::CalloutBox { min, max, .. }
            | SchemeShapeKind::HeaderBar { min, max, .. } => {
                *min = sp(*min);
                *max = sp(*max);
            }
            SchemeShapeKind::ArcBracket {
                center, radius_pt, ..
            } => {
                *center = sp(*center);
                *radius_pt *= s;
            }
        }
    }
    for st in &mut g.stamps {
        st.pos = sp(st.pos);
    }
}

/// Mirrors every scheme primitive about `x = cx` (`horizontal`) or `y = cy` (vertical).
pub fn mirror_scheme(g: &mut SceneGraph, horizontal: bool, cx: f64, cy: f64) {
    let m = |p: Point2D| {
        if horizontal {
            Point2D::new(2.0 * cx - p.x, p.y)
        } else {
            Point2D::new(p.x, 2.0 * cy - p.y)
        }
    };
    for a in &mut g.arrows {
        a.start = m(a.start);
        a.end = m(a.end);
        a.control = a.control.map(m);
    }
    for t in &mut g.text_boxes {
        t.pos = m(t.pos);
    }
    for sh in &mut g.shapes {
        match &mut sh.kind {
            SchemeShapeKind::CalloutBox { min, max, .. }
            | SchemeShapeKind::HeaderBar { min, max, .. } => {
                let (a, b) = (m(*min), m(*max));
                *min = Point2D::new(a.x.min(b.x), a.y.min(b.y));
                *max = Point2D::new(a.x.max(b.x), a.y.max(b.y));
            }
            SchemeShapeKind::ArcBracket {
                center,
                start_deg,
                end_deg,
                ..
            } => {
                *center = m(*center);
                // Mirror the swept arc: horizontal reflects theta -> 180 - theta, vertical -> -theta.
                let (s0, e0) = (*start_deg, *end_deg);
                if horizontal {
                    *start_deg = 180.0 - e0;
                    *end_deg = 180.0 - s0;
                } else {
                    *start_deg = -e0;
                    *end_deg = -s0;
                }
            }
        }
    }
    for st in &mut g.stamps {
        st.pos = m(st.pos);
    }
    for a in &mut g.atoms {
        if let Some(lobe) = a.radical_lobe.as_mut() {
            lobe.angle_deg = if horizontal {
                180.0 - lobe.angle_deg
            } else {
                -lobe.angle_deg
            };
        }
    }
}

// ---------------------------------------------------------------------------
// Bounding boxes (scene space) for alignment units
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BBox {
    pub min_x: f64,
    pub min_y: f64,
    pub max_x: f64,
    pub max_y: f64,
}

impl BBox {
    fn of_points(pts: impl IntoIterator<Item = Point2D>) -> Option<Self> {
        let mut b: Option<Self> = None;
        for p in pts {
            if !p.is_finite() {
                continue;
            }
            b = Some(match b {
                None => Self {
                    min_x: p.x,
                    min_y: p.y,
                    max_x: p.x,
                    max_y: p.y,
                },
                Some(o) => Self {
                    min_x: o.min_x.min(p.x),
                    min_y: o.min_y.min(p.y),
                    max_x: o.max_x.max(p.x),
                    max_y: o.max_y.max(p.y),
                },
            });
        }
        b
    }
    #[must_use]
    pub fn cx(&self) -> f64 {
        0.5 * (self.min_x + self.max_x)
    }
    #[must_use]
    pub fn cy(&self) -> f64 {
        0.5 * (self.min_y + self.max_y)
    }
    #[must_use]
    pub fn width(&self) -> f64 {
        self.max_x - self.min_x
    }
    #[must_use]
    pub fn height(&self) -> f64 {
        self.max_y - self.min_y
    }
}

#[must_use]
pub fn arrow_bbox(a: &SchemeArrow) -> BBox {
    let mut pts = vec![a.start, a.end];
    if let Some(c) = a.control {
        pts.push(c);
    }
    BBox::of_points(pts).unwrap_or(BBox {
        min_x: 0.0,
        min_y: 0.0,
        max_x: 0.0,
        max_y: 0.0,
    })
}

#[must_use]
pub fn shape_bbox(s: &SchemeShape) -> BBox {
    match &s.kind {
        SchemeShapeKind::CalloutBox { min, max, .. }
        | SchemeShapeKind::HeaderBar { min, max, .. } => BBox {
            min_x: min.x.min(max.x),
            min_y: min.y.min(max.y),
            max_x: min.x.max(max.x),
            max_y: min.y.max(max.y),
        },
        SchemeShapeKind::ArcBracket {
            center, radius_pt, ..
        } => BBox {
            min_x: center.x - radius_pt,
            min_y: center.y - radius_pt,
            max_x: center.x + radius_pt,
            max_y: center.y + radius_pt,
        },
    }
}

/// One independently movable alignment unit (a connected molecule fragment or one scheme object).
#[derive(Clone, Debug)]
pub struct AlignUnit {
    pub members: Resolved,
    pub bbox: BBox,
}

/// Connected components of `atoms` using bonds and ring-crossing bonds whose endpoints are in `atoms`.
#[must_use]
pub fn atom_components(g: &SceneGraph, atoms: &BTreeSet<AtomId>) -> Vec<BTreeSet<AtomId>> {
    let mut adj: BTreeMap<AtomId, Vec<AtomId>> = BTreeMap::new();
    for b in &g.bonds {
        if atoms.contains(&b.begin) && atoms.contains(&b.end) {
            adj.entry(b.begin).or_default().push(b.end);
            adj.entry(b.end).or_default().push(b.begin);
        }
    }
    for rc in &g.ring_crossing_bonds {
        if atoms.contains(&rc.external_atom) {
            for &ra in &rc.ring_atom_ids {
                if atoms.contains(&ra) {
                    adj.entry(rc.external_atom).or_default().push(ra);
                    adj.entry(ra).or_default().push(rc.external_atom);
                }
            }
        }
    }
    let mut seen: BTreeSet<AtomId> = BTreeSet::new();
    let mut out = Vec::new();
    for &start in atoms {
        if seen.contains(&start) {
            continue;
        }
        let mut comp = BTreeSet::new();
        let mut queue = VecDeque::from([start]);
        seen.insert(start);
        while let Some(cur) = queue.pop_front() {
            comp.insert(cur);
            for &n in adj.get(&cur).map_or(&[][..], Vec::as_slice) {
                if seen.insert(n) {
                    queue.push_back(n);
                }
            }
        }
        out.push(comp);
    }
    out
}

/// Full connected molecule fragment containing `atom` (whole-scene connectivity).
#[must_use]
pub fn fragment_of(g: &SceneGraph, atom: AtomId) -> BTreeSet<AtomId> {
    let all: BTreeSet<AtomId> = g.atoms.iter().map(|a| a.id).collect();
    atom_components(g, &all)
        .into_iter()
        .find(|c| c.contains(&atom))
        .unwrap_or_default()
}

/// Persisted object group stored inside `SceneGraph::style_overrides.extra["groups"]`.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct SceneGroup {
    pub id: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    pub selection: SchemeSelection,
}

const SCENE_GROUPS_EXTRA_KEY: &str = "groups";

/// Lists all persisted object groups on `g`.
#[must_use]
pub fn list_groups(g: &SceneGraph) -> Vec<SceneGroup> {
    g.style_overrides
        .extra
        .get(SCENE_GROUPS_EXTRA_KEY)
        .and_then(|v| serde_json::from_value::<Vec<SceneGroup>>(v.clone()).ok())
        .unwrap_or_default()
}

fn save_groups(g: &mut SceneGraph, groups: &[SceneGroup]) {
    if groups.is_empty() {
        g.style_overrides.extra.remove(SCENE_GROUPS_EXTRA_KEY);
    } else if let Ok(val) = serde_json::to_value(groups) {
        g.style_overrides
            .extra
            .insert(SCENE_GROUPS_EXTRA_KEY.to_owned(), val);
    }
}

/// Groups the validated `selection` into a single named or auto-numbered [`SceneGroup`].
pub fn group_selection(
    g: &mut SceneGraph,
    selection: &SchemeSelection,
    name: Option<String>,
) -> Result<SceneGroup, String> {
    let resolved = resolve(g, selection)?;
    if resolved.is_empty() {
        return Err("select at least one object to group".to_owned());
    }
    let normalized = SchemeSelection {
        atom_ids: resolved.atoms.iter().map(ToString::to_string).collect(),
        bond_ids: resolved.bonds.iter().map(ToString::to_string).collect(),
        arrow_ids: resolved.arrows.iter().map(ToString::to_string).collect(),
        text_ids: resolved.texts.iter().map(ToString::to_string).collect(),
        shape_ids: resolved.shapes.iter().map(ToString::to_string).collect(),
        stamp_ids: resolved.stamps.iter().map(ToString::to_string).collect(),
    };
    let mut groups = list_groups(g);
    let next_idx = groups
        .iter()
        .filter_map(|grp| grp.id.strip_prefix("grp_")?.parse::<u64>().ok())
        .max()
        .unwrap_or(0)
        + 1;
    let group = SceneGroup {
        id: format!("grp_{next_idx}"),
        name: name
            .map(|n| n.trim().to_owned())
            .filter(|n| !n.is_empty()),
        selection: normalized,
    };
    groups.push(group.clone());
    save_groups(g, &groups);
    Ok(group)
}

/// Removes a [`SceneGroup`] by `group_id` or removes every group intersecting `selection`.
/// Returns the number of groups dissolved.
pub fn ungroup_selection(
    g: &mut SceneGraph,
    group_id: Option<&str>,
    selection: Option<&SchemeSelection>,
) -> Result<usize, String> {
    let mut groups = list_groups(g);
    let before = groups.len();
    if let Some(id) = group_id.map(str::trim).filter(|s| !s.is_empty()) {
        groups.retain(|grp| grp.id != id);
    } else if let Some(sel) = selection
        && !sel.is_empty()
    {
        let target_atoms: BTreeSet<&str> = sel.atom_ids.iter().map(String::as_str).collect();
        let target_bonds: BTreeSet<&str> = sel.bond_ids.iter().map(String::as_str).collect();
        let target_arrows: BTreeSet<&str> = sel.arrow_ids.iter().map(String::as_str).collect();
        let target_texts: BTreeSet<&str> = sel.text_ids.iter().map(String::as_str).collect();
        let target_shapes: BTreeSet<&str> = sel.shape_ids.iter().map(String::as_str).collect();
        let target_stamps: BTreeSet<&str> = sel.stamp_ids.iter().map(String::as_str).collect();
        groups.retain(|grp| {
            let overlaps = grp.selection.atom_ids.iter().any(|s| target_atoms.contains(s.as_str()))
                || grp.selection.bond_ids.iter().any(|s| target_bonds.contains(s.as_str()))
                || grp.selection.arrow_ids.iter().any(|s| target_arrows.contains(s.as_str()))
                || grp.selection.text_ids.iter().any(|s| target_texts.contains(s.as_str()))
                || grp.selection.shape_ids.iter().any(|s| target_shapes.contains(s.as_str()))
                || grp.selection.stamp_ids.iter().any(|s| target_stamps.contains(s.as_str()));
            !overlaps
        });
    } else {
        return Err("provide a group_id or non-empty selection to ungroup".to_owned());
    }
    let removed = before.saturating_sub(groups.len());
    if removed == 0 {
        return Err("no matching group found to ungroup".to_owned());
    }
    save_groups(g, &groups);
    Ok(removed)
}

fn resolved_overlaps(a: &Resolved, b: &Resolved) -> bool {
    !a.atoms.is_disjoint(&b.atoms)
        || !a.bonds.is_disjoint(&b.bonds)
        || !a.arrows.is_disjoint(&b.arrows)
        || !a.texts.is_disjoint(&b.texts)
        || !a.shapes.is_disjoint(&b.shapes)
        || !a.stamps.is_disjoint(&b.stamps)
}

fn merge_resolved(dst: &mut Resolved, src: &Resolved) {
    dst.atoms.extend(&src.atoms);
    dst.bonds.extend(&src.bonds);
    dst.arrows.extend(&src.arrows);
    dst.texts.extend(&src.texts);
    dst.shapes.extend(&src.shapes);
    dst.stamps.extend(&src.stamps);
}

fn merge_bbox(a: BBox, b: BBox) -> BBox {
    BBox {
        min_x: a.min_x.min(b.min_x),
        min_y: a.min_y.min(b.min_y),
        max_x: a.max_x.max(b.max_x),
        max_y: a.max_y.max(b.max_y),
    }
}

/// Splits a selection into alignment units (persisted groups, fragments, and scheme objects).
#[must_use]
pub fn align_units(g: &SceneGraph, r: &Resolved) -> Vec<AlignUnit> {
    let mut raw_units = Vec::new();
    let atoms = r.atoms_with_bond_ends(g);
    for comp in atom_components(g, &atoms) {
        let bbox = BBox::of_points(comp.iter().filter_map(|id| g.atom(*id)).map(|a| a.position));
        if let Some(bbox) = bbox {
            raw_units.push(AlignUnit {
                members: Resolved {
                    atoms: comp,
                    ..Resolved::default()
                },
                bbox,
            });
        }
    }
    for a in g.arrows.iter().filter(|a| r.arrows.contains(&a.id)) {
        raw_units.push(AlignUnit {
            members: Resolved {
                arrows: BTreeSet::from([a.id]),
                ..Resolved::default()
            },
            bbox: arrow_bbox(a),
        });
    }
    for t in g.text_boxes.iter().filter(|t| r.texts.contains(&t.id)) {
        let plain = t.content.plain_text();
        let max_chars = plain
            .lines()
            .map(|l| l.chars().count())
            .max()
            .unwrap_or(1)
            .max(1) as f64;
        let line_count = plain.lines().count().max(1) as f64;
        let fs = t.font_size_pt.max(4.0);
        let pad = t.padding_pt.max(0.0);
        let est_w = (max_chars * fs * 0.56 + 2.0 * pad).max(fs);
        let est_h = (line_count * fs * 1.25 + 2.0 * pad).max(fs);
        let (min_x, max_x) = match t.align {
            TextAlign::Left => (t.pos.x, t.pos.x + est_w),
            TextAlign::Center => (t.pos.x - 0.5 * est_w, t.pos.x + 0.5 * est_w),
            TextAlign::Right => (t.pos.x - est_w, t.pos.x),
        };
        raw_units.push(AlignUnit {
            members: Resolved {
                texts: BTreeSet::from([t.id]),
                ..Resolved::default()
            },
            bbox: BBox {
                min_x,
                min_y: t.pos.y - 0.5 * est_h,
                max_x,
                max_y: t.pos.y + 0.5 * est_h,
            },
        });
    }
    for s in g.shapes.iter().filter(|s| r.shapes.contains(&s.id)) {
        raw_units.push(AlignUnit {
            members: Resolved {
                shapes: BTreeSet::from([s.id]),
                ..Resolved::default()
            },
            bbox: shape_bbox(s),
        });
    }
    for s in g.stamps.iter().filter(|s| r.stamps.contains(&s.id)) {
        let half = 7.0 * s.scale.max(0.25);
        raw_units.push(AlignUnit {
            members: Resolved {
                stamps: BTreeSet::from([s.id]),
                ..Resolved::default()
            },
            bbox: BBox {
                min_x: s.pos.x - half,
                min_y: s.pos.y - half,
                max_x: s.pos.x + half,
                max_y: s.pos.y + half,
            },
        });
    }

    // Merge raw units that belong to the same persisted `SceneGroup` so grouped objects
    // align/distribute as a single rigid block.
    let groups = list_groups(g);
    if groups.is_empty() || raw_units.len() <= 1 {
        return raw_units;
    }
    let group_resolved: Vec<Resolved> = groups
        .iter()
        .filter_map(|grp| resolve(g, &grp.selection).ok())
        .collect();
    if group_resolved.is_empty() {
        return raw_units;
    }

    let mut consumed = vec![false; raw_units.len()];
    let mut merged = Vec::with_capacity(raw_units.len());
    for gr in &group_resolved {
        let mut combined: Option<AlignUnit> = None;
        for (i, u) in raw_units.iter().enumerate() {
            if !consumed[i] && resolved_overlaps(&u.members, gr) {
                consumed[i] = true;
                match &mut combined {
                    None => combined = Some(u.clone()),
                    Some(acc) => {
                        merge_resolved(&mut acc.members, &u.members);
                        acc.bbox = merge_bbox(acc.bbox, u.bbox);
                    }
                }
            }
        }
        if let Some(unit) = combined {
            merged.push(unit);
        }
    }
    for (i, u) in raw_units.into_iter().enumerate() {
        if !consumed[i] {
            merged.push(u);
        }
    }
    merged
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AlignMode {
    /// Aligns every unit's left edge (`min_x`) to the leftmost edge.
    Left,
    /// Aligns every unit's right edge (`max_x`) to the rightmost edge.
    Right,
    /// Aligns every unit's top edge (display top = scene `max_y`) to the topmost edge.
    Top,
    /// Aligns every unit's bottom edge (display bottom = scene `min_y`) to the bottommost edge.
    Bottom,
    /// Vertical column: every unit's horizontal centre snaps to the shared mean centre.
    CenterX,
    /// Horizontal reaction row: every unit's vertical centre snaps to the shared mean centre.
    CenterY,
    /// Equal horizontal gaps between unit bounding boxes (outermost units stay put).
    #[serde(alias = "distribute_horizontally")]
    DistributeH,
    /// Equal vertical gaps between unit bounding boxes (outermost units stay put).
    #[serde(alias = "distribute_vertically")]
    DistributeV,
}

/// Aligns / distributes the selection's units. Returns the number of units affected.
pub fn align(g: &mut SceneGraph, r: &Resolved, mode: AlignMode) -> Result<usize, String> {
    let units = align_units(g, r);
    let n = units.len();
    match mode {
        AlignMode::Left => {
            if n < 2 {
                return Err("select at least 2 molecules / objects to align".into());
            }
            let target = units
                .iter()
                .map(|u| u.bbox.min_x)
                .fold(f64::INFINITY, f64::min);
            for u in &units {
                translate_resolved(g, &u.members, target - u.bbox.min_x, 0.0);
            }
        }
        AlignMode::Right => {
            if n < 2 {
                return Err("select at least 2 molecules / objects to align".into());
            }
            let target = units
                .iter()
                .map(|u| u.bbox.max_x)
                .fold(f64::NEG_INFINITY, f64::max);
            for u in &units {
                translate_resolved(g, &u.members, target - u.bbox.max_x, 0.0);
            }
        }
        AlignMode::Top => {
            if n < 2 {
                return Err("select at least 2 molecules / objects to align".into());
            }
            // Scene space is Y-up, so display Top is maximum Y.
            let target = units
                .iter()
                .map(|u| u.bbox.max_y)
                .fold(f64::NEG_INFINITY, f64::max);
            for u in &units {
                translate_resolved(g, &u.members, 0.0, target - u.bbox.max_y);
            }
        }
        AlignMode::Bottom => {
            if n < 2 {
                return Err("select at least 2 molecules / objects to align".into());
            }
            // Scene space is Y-up, so display Bottom is minimum Y.
            let target = units
                .iter()
                .map(|u| u.bbox.min_y)
                .fold(f64::INFINITY, f64::min);
            for u in &units {
                translate_resolved(g, &u.members, 0.0, target - u.bbox.min_y);
            }
        }
        AlignMode::CenterY | AlignMode::CenterX => {
            if n < 2 {
                return Err("select at least 2 molecules / objects to align".into());
            }
            let target = units
                .iter()
                .map(|u| {
                    if mode == AlignMode::CenterY {
                        u.bbox.cy()
                    } else {
                        u.bbox.cx()
                    }
                })
                .sum::<f64>()
                / n as f64;
            for u in &units {
                if mode == AlignMode::CenterY {
                    translate_resolved(g, &u.members, 0.0, target - u.bbox.cy());
                } else {
                    translate_resolved(g, &u.members, target - u.bbox.cx(), 0.0);
                }
            }
        }
        AlignMode::DistributeH => {
            if n < 3 {
                return Err("select at least 3 molecules / objects to distribute".into());
            }
            let mut order: Vec<&AlignUnit> = units.iter().collect();
            order.sort_by(|a, b| {
                a.bbox
                    .cx()
                    .total_cmp(&b.bbox.cx())
                    .then_with(|| a.bbox.min_x.total_cmp(&b.bbox.min_x))
            });
            let first = order[0].bbox.min_x;
            let last = order[n - 1].bbox.max_x;
            let max_edge = order
                .iter()
                .map(|u| u.bbox.max_x)
                .fold(f64::NEG_INFINITY, f64::max);
            let span = last - first;
            let sum_w: f64 = order.iter().map(|u| u.bbox.width()).sum();
            if sum_w <= span && (last - max_edge).abs() < 1e-6 {
                let gap = (span - sum_w) / (n - 1) as f64;
                let mut cursor = first;
                for u in order {
                    translate_resolved(g, &u.members, cursor - u.bbox.min_x, 0.0);
                    cursor += u.bbox.width() + gap;
                }
            } else {
                let c_first = order[0].bbox.cx();
                let c_last = order[n - 1].bbox.cx();
                let step = (c_last - c_first) / (n - 1) as f64;
                for (i, u) in order.iter().enumerate() {
                    let target_cx = c_first + step * i as f64;
                    translate_resolved(g, &u.members, target_cx - u.bbox.cx(), 0.0);
                }
            }
        }
        AlignMode::DistributeV => {
            if n < 3 {
                return Err("select at least 3 molecules / objects to distribute".into());
            }
            let mut order: Vec<&AlignUnit> = units.iter().collect();
            order.sort_by(|a, b| {
                a.bbox
                    .cy()
                    .total_cmp(&b.bbox.cy())
                    .then_with(|| a.bbox.min_y.total_cmp(&b.bbox.min_y))
            });
            let first = order[0].bbox.min_y;
            let last = order[n - 1].bbox.max_y;
            let max_edge = order
                .iter()
                .map(|u| u.bbox.max_y)
                .fold(f64::NEG_INFINITY, f64::max);
            let span = last - first;
            let sum_h: f64 = order.iter().map(|u| u.bbox.height()).sum();
            if sum_h <= span && (last - max_edge).abs() < 1e-6 {
                let gap = (span - sum_h) / (n - 1) as f64;
                let mut cursor = first;
                for u in order {
                    translate_resolved(g, &u.members, 0.0, cursor - u.bbox.min_y);
                    cursor += u.bbox.height() + gap;
                }
            } else {
                let c_first = order[0].bbox.cy();
                let c_last = order[n - 1].bbox.cy();
                let step = (c_last - c_first) / (n - 1) as f64;
                for (i, u) in order.iter().enumerate() {
                    let target_cy = c_first + step * i as f64;
                    translate_resolved(g, &u.members, 0.0, target_cy - u.bbox.cy());
                }
            }
        }
    }
    Ok(n)
}

// ---------------------------------------------------------------------------
// Fragment extraction / merge (⌥-drag duplicate, ⌘D, canvas copy / paste)
// ---------------------------------------------------------------------------

/// Extracts the selected objects into a standalone `SceneGraph` fragment (ids preserved).
/// Bonds come along when both ends are selected; ring fills / ring-crossing bonds when all of their
/// atoms are selected; superatoms when their attachment atom is selected.
#[must_use]
pub fn extract_fragment(g: &SceneGraph, r: &Resolved) -> SceneGraph {
    let atoms = r.atoms_with_bond_ends(g);
    let mut f = SceneGraph::new(g.style_id.clone());
    f.style_overrides = g.style_overrides.clone();
    f.atoms = g
        .atoms
        .iter()
        .filter(|a| atoms.contains(&a.id))
        .cloned()
        .collect();
    f.bonds = g
        .bonds
        .iter()
        .filter(|b| atoms.contains(&b.begin) && atoms.contains(&b.end))
        .cloned()
        .collect();
    f.superatoms = g
        .superatoms
        .iter()
        .filter(|s| atoms.contains(&s.attachment_atom))
        .cloned()
        .collect();
    f.ring_fills = g
        .ring_fills
        .iter()
        .filter(|rf| rf.atom_ids.iter().all(|a| atoms.contains(a)))
        .cloned()
        .collect();
    f.ring_crossing_bonds = g
        .ring_crossing_bonds
        .iter()
        .filter(|rc| {
            atoms.contains(&rc.external_atom) && rc.ring_atom_ids.iter().all(|a| atoms.contains(a))
        })
        .cloned()
        .collect();
    f.arrows = g
        .arrows
        .iter()
        .filter(|a| r.arrows.contains(&a.id))
        .cloned()
        .collect();
    f.text_boxes = g
        .text_boxes
        .iter()
        .filter(|t| r.texts.contains(&t.id))
        .cloned()
        .collect();
    f.shapes = g
        .shapes
        .iter()
        .filter(|s| r.shapes.contains(&s.id))
        .cloned()
        .collect();
    f.stamps = g
        .stamps
        .iter()
        .filter(|s| r.stamps.contains(&s.id))
        .cloned()
        .collect();
    f
}

/// Merges `frag` into `g` with fresh ids for every object, offset by a scene-space delta.
/// Returns the ids of every newly created object.
pub fn merge_fragment(g: &mut SceneGraph, frag: &SceneGraph, dx: f64, dy: f64) -> SchemeSelection {
    let mut created = SchemeSelection::default();

    let mut atom_map: BTreeMap<AtomId, AtomId> = BTreeMap::new();
    for (next_atom, a) in (next_atom_id(g).0..).zip(frag.atoms.iter()) {
        let mut na = a.clone();
        na.id = AtomId(next_atom);
        na.position = tp(a.position, dx, dy);
        atom_map.insert(a.id, na.id);
        created.atom_ids.push(na.id.to_string());
        g.atoms.push(na);
    }

    let mut next_bond = next_bond_id(g).0;
    for b in &frag.bonds {
        let (Some(&u), Some(&v)) = (atom_map.get(&b.begin), atom_map.get(&b.end)) else {
            continue;
        };
        let mut nb = b.clone();
        nb.id = BondId(next_bond);
        next_bond += 1;
        nb.begin = u;
        nb.end = v;
        created.bond_ids.push(nb.id.to_string());
        g.bonds.push(nb);
    }
    for rc in &frag.ring_crossing_bonds {
        let Some(&ext) = atom_map.get(&rc.external_atom) else {
            continue;
        };
        let ring: Option<Vec<AtomId>> = rc
            .ring_atom_ids
            .iter()
            .map(|a| atom_map.get(a).copied())
            .collect();
        let Some(ring) = ring else { continue };
        let mut nrc = rc.clone();
        nrc.id = BondId(next_bond);
        next_bond += 1;
        nrc.external_atom = ext;
        nrc.ring_atom_ids = ring;
        g.ring_crossing_bonds.push(nrc);
    }

    let mut next_sup = next_superatom_id(g).0;
    for s in &frag.superatoms {
        let Some(&att) = atom_map.get(&s.attachment_atom) else {
            continue;
        };
        let mut ns = s.clone();
        ns.id = SuperatomId(next_sup);
        next_sup += 1;
        ns.attachment_atom = att;
        g.superatoms.push(ns);
    }

    let mut next_rf = next_ring_fill_id(g).0;
    for rf in &frag.ring_fills {
        let ring: Option<Vec<AtomId>> = rf
            .atom_ids
            .iter()
            .map(|a| atom_map.get(a).copied())
            .collect();
        let Some(ring) = ring else { continue };
        let mut nrf = rf.clone();
        nrf.id = RingFillId(next_rf);
        next_rf += 1;
        nrf.atom_ids = ring;
        g.ring_fills.push(nrf);
    }

    for (next_arrow, a) in (next_arrow_id(g).0..).zip(frag.arrows.iter()) {
        let mut na = a.clone();
        na.id = ArrowId(next_arrow);
        translate_arrow(&mut na, dx, dy);
        created.arrow_ids.push(na.id.to_string());
        g.arrows.push(na);
    }
    for (next_text, t) in (next_text_id(g).0..).zip(frag.text_boxes.iter()) {
        let mut nt = t.clone();
        nt.id = TextBoxId(next_text);
        nt.pos = tp(t.pos, dx, dy);
        created.text_ids.push(nt.id.to_string());
        g.text_boxes.push(nt);
    }
    for (next_shape, s) in (next_shape_id(g).0..).zip(frag.shapes.iter()) {
        let mut ns = s.clone();
        ns.id = ShapeId(next_shape);
        translate_shape(&mut ns, dx, dy);
        created.shape_ids.push(ns.id.to_string());
        g.shapes.push(ns);
    }
    for (next_stamp, s) in (next_stamp_id(g).0..).zip(frag.stamps.iter()) {
        let mut ns = s.clone();
        ns.id = StampId(next_stamp);
        ns.pos = tp(s.pos, dx, dy);
        created.stamp_ids.push(ns.id.to_string());
        g.stamps.push(ns);
    }
    created
}

/// Fragment is empty when it carries no drawable object.
#[must_use]
pub fn fragment_is_empty(f: &SceneGraph) -> bool {
    f.atoms.is_empty()
        && f.arrows.is_empty()
        && f.text_boxes.is_empty()
        && f.shapes.is_empty()
        && f.stamps.is_empty()
}

/// Ids present in `new` but absent from `old` (every object kind).
#[must_use]
pub fn created_between(old: &SceneGraph, new: &SceneGraph) -> SchemeSelection {
    let mut out = SchemeSelection::default();
    let oa: BTreeSet<_> = old.atoms.iter().map(|a| a.id).collect();
    let ob: BTreeSet<_> = old
        .bonds
        .iter()
        .map(|b| b.id)
        .chain(old.ring_crossing_bonds.iter().map(|rc| rc.id))
        .collect();
    let oar: BTreeSet<_> = old.arrows.iter().map(|a| a.id).collect();
    let ot: BTreeSet<_> = old.text_boxes.iter().map(|t| t.id).collect();
    let osh: BTreeSet<_> = old.shapes.iter().map(|s| s.id).collect();
    let ost: BTreeSet<_> = old.stamps.iter().map(|s| s.id).collect();
    out.atom_ids = new
        .atoms
        .iter()
        .filter(|a| !oa.contains(&a.id))
        .map(|a| a.id.to_string())
        .collect();
    out.bond_ids = new
        .bonds
        .iter()
        .filter(|b| !ob.contains(&b.id))
        .map(|b| b.id.to_string())
        .chain(
            new.ring_crossing_bonds
                .iter()
                .filter(|rc| !ob.contains(&rc.id))
                .map(|rc| rc.id.to_string()),
        )
        .collect();
    out.arrow_ids = new
        .arrows
        .iter()
        .filter(|a| !oar.contains(&a.id))
        .map(|a| a.id.to_string())
        .collect();
    out.text_ids = new
        .text_boxes
        .iter()
        .filter(|t| !ot.contains(&t.id))
        .map(|t| t.id.to_string())
        .collect();
    out.shape_ids = new
        .shapes
        .iter()
        .filter(|s| !osh.contains(&s.id))
        .map(|s| s.id.to_string())
        .collect();
    out.stamp_ids = new
        .stamps
        .iter()
        .filter(|s| !ost.contains(&s.id))
        .map(|s| s.id.to_string())
        .collect();
    out
}

// ---------------------------------------------------------------------------
// Delete (scheme objects; atoms / bonds are handled by `draw_ops::delete_selection`)
// ---------------------------------------------------------------------------

pub fn delete_scheme_objects(g: &mut SceneGraph, r: &Resolved) {
    g.arrows.retain(|a| !r.arrows.contains(&a.id));
    g.text_boxes.retain(|t| !r.texts.contains(&t.id));
    g.shapes.retain(|s| !r.shapes.contains(&s.id));
    g.stamps.retain(|s| !r.stamps.contains(&s.id));
}

/// Drops ring fills / ring-crossing bonds that reference missing atoms or broken ring cycles
/// (keeps `validate()` green and prevents undeletable ghost fills on open chains).
pub fn prune_scheme_dangling(g: &mut SceneGraph) {
    let ids: BTreeSet<AtomId> = g.atoms.iter().map(|a| a.id).collect();
    let edges: BTreeSet<(AtomId, AtomId)> = g
        .bonds
        .iter()
        .map(|b| (b.begin.min(b.end), b.begin.max(b.end)))
        .collect();
    let cycle_intact = |cycle: &[AtomId]| -> bool {
        let ring_set: BTreeSet<AtomId> = cycle.iter().copied().collect();
        if ring_set.len() < 3 || ring_set.len() != cycle.len() {
            return false;
        }
        if !ring_set.iter().all(|a| ids.contains(a)) {
            return false;
        }
        let mut adj: BTreeMap<AtomId, Vec<AtomId>> =
            ring_set.iter().map(|&a| (a, Vec::new())).collect();
        for &(u, v) in &edges {
            if u != v && ring_set.contains(&u) && ring_set.contains(&v) {
                adj.get_mut(&u).unwrap().push(v);
                adj.get_mut(&v).unwrap().push(u);
            }
        }
        if adj.values().any(|nbrs| nbrs.len() < 2) {
            return false;
        }
        let start = cycle[0];
        let mut visited: BTreeSet<AtomId> = BTreeSet::new();
        let mut stack = vec![start];
        visited.insert(start);
        while let Some(u) = stack.pop() {
            if let Some(nbrs) = adj.get(&u) {
                for &v in nbrs {
                    if visited.insert(v) {
                        stack.push(v);
                    }
                }
            }
        }
        visited.len() == ring_set.len()
    };
    g.ring_fills.retain(|rf| cycle_intact(&rf.atom_ids));
    g.ring_crossing_bonds.retain(|rc| {
        ids.contains(&rc.external_atom) && cycle_intact(&rc.ring_atom_ids)
    });
}

// ---------------------------------------------------------------------------
// Creation tools (all inputs display-space)
// ---------------------------------------------------------------------------

/// Parses inline markup; an empty / whitespace string means "no label".
#[must_use]
pub fn markup_opt(text: Option<&str>) -> Option<RichText> {
    let t = text?.trim();
    if t.is_empty() {
        None
    } else {
        Some(RichText::from_markup(t))
    }
}

/// Curved-arrow control point: perpendicular bow of 30% of the chord, toward display "up".
#[must_use]
pub fn curved_control(start: Point2D, end: Point2D) -> Point2D {
    let mx = 0.5 * (start.x + end.x);
    let my = 0.5 * (start.y + end.y);
    let (vx, vy) = (end.x - start.x, end.y - start.y);
    let len = vx.hypot(vy).max(1e-9);
    // Scene is Y-up: left normal (-vy, vx); choose the one pointing up (positive y) for a pleasant bow.
    let (mut nx, mut ny) = (-vy / len, vx / len);
    if ny < 0.0 || (ny.abs() < 1e-9 && nx > 0.0) {
        nx = -nx;
        ny = -ny;
    }
    Point2D::new(mx + nx * 0.3 * len, my + ny * 0.3 * len)
}

#[allow(clippy::too_many_arguments)]
pub fn add_arrow(
    g: &mut SceneGraph,
    kind: ArrowKind,
    (x1, y1): (f64, f64),
    (x2, y2): (f64, f64),
    above: Option<&str>,
    below: Option<&str>,
) -> Result<ArrowId, String> {
    let start = display_to_scene(x1, y1);
    let end = display_to_scene(x2, y2);
    if !start.is_finite() || !end.is_finite() {
        return Err("arrow coordinates must be finite".into());
    }
    if (end.x - start.x).hypot(end.y - start.y) < 2.0 {
        return Err("drag at least 2 pt to draw an arrow".into());
    }
    let id = next_arrow_id(g);
    let control = matches!(
        kind,
        ArrowKind::CurvedMechanism | ArrowKind::CurvedByproduct | ArrowKind::CurvedFishhook
    )
    .then(|| curved_control(start, end));
    g.arrows.push(SchemeArrow {
        id,
        kind,
        start,
        end,
        control,
        color: None,
        width_pt: None,
        fill_hex: None,
        above_label: markup_opt(above),
        below_label: markup_opt(below),
        above_offset_pt: 0.0,
        below_offset_pt: 0.0,
    });
    Ok(id)
}

pub fn add_text_box(
    g: &mut SceneGraph,
    x: f64,
    y: f64,
    markup: &str,
    font_size_pt: Option<f64>,
) -> Result<TextBoxId, String> {
    let content = RichText::from_markup(markup.trim());
    if content.is_empty() {
        return Err("text box is empty".into());
    }
    let size = font_size_pt.unwrap_or(10.0);
    if !(size.is_finite() && size > 0.0) {
        return Err("font size must be positive".into());
    }
    let id = next_text_id(g);
    g.text_boxes.push(TextBox {
        id,
        pos: display_to_scene(x, y),
        content,
        font_size_pt: size,
        align: TextAlign::Left,
        bg_fill_hex: None,
        padding_pt: 0.0,
    });
    Ok(id)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ShapeTool {
    CalloutBox,
    HeaderBar,
    ArcBracket,
}

impl ShapeTool {
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::CalloutBox => "callout box",
            Self::HeaderBar => "header bar",
            Self::ArcBracket => "arc bracket",
        }
    }
}

pub fn add_shape(
    g: &mut SceneGraph,
    tool: ShapeTool,
    (x1, y1): (f64, f64),
    (x2, y2): (f64, f64),
    title: Option<&str>,
) -> Result<ShapeId, String> {
    let a = display_to_scene(x1, y1);
    let b = display_to_scene(x2, y2);
    if !a.is_finite() || !b.is_finite() {
        return Err("shape coordinates must be finite".into());
    }
    let min = Point2D::new(a.x.min(b.x), a.y.min(b.y));
    let max = Point2D::new(a.x.max(b.x), a.y.max(b.y));
    if max.x - min.x < 2.0 || max.y - min.y < 2.0 {
        return Err("drag a rectangle at least 2 pt wide and tall".into());
    }
    let kind = match tool {
        ShapeTool::CalloutBox => SchemeShapeKind::CalloutBox {
            min,
            max,
            stroke_hex: "#2563eb".into(),
            fill_hex: None,
            stroke_width_pt: 0.75,
            corner_radius_pt: 4.0,
            top_badge: markup_opt(title),
        },
        ShapeTool::HeaderBar => SchemeShapeKind::HeaderBar {
            min,
            max,
            fill_hex: "#e5e7eb".into(),
            text: markup_opt(title).unwrap_or_default(),
        },
        ShapeTool::ArcBracket => SchemeShapeKind::ArcBracket {
            center: Point2D::new(0.5 * (min.x + max.x), 0.5 * (min.y + max.y)),
            radius_pt: 0.5 * (max.x - min.x).max(max.y - min.y),
            start_deg: 200.0,
            end_deg: 340.0,
            stroke_hex: "#111214".into(),
            stroke_width_pt: 0.75,
        },
    };
    let id = next_shape_id(g);
    g.shapes.push(SchemeShape { id, kind });
    Ok(id)
}

/// Places a chemistry stamp; when `on_arrow` is given the stamp sits centred just above the shaft.
pub fn add_stamp(
    g: &mut SceneGraph,
    kind: ChemStampKind,
    x: f64,
    y: f64,
    on_arrow: Option<&str>,
) -> Result<StampId, String> {
    let pos = match on_arrow {
        Some(raw) => {
            let aid: ArrowId = parse_id(raw, "arrow")?;
            let a = g
                .arrows
                .iter()
                .find(|a| a.id == aid)
                .ok_or_else(|| format!("arrow {aid} not found"))?;
            Point2D::new(
                0.5 * (a.start.x + a.end.x),
                0.5 * (a.start.y + a.end.y) + 9.0,
            )
        }
        None => display_to_scene(x, y),
    };
    if !pos.is_finite() {
        return Err("stamp coordinates must be finite".into());
    }
    let id = next_stamp_id(g);
    g.stamps.push(ChemStamp {
        id,
        kind,
        pos,
        scale: 1.0,
        color: None,
        fill_hex: None,
        label: None,
    });
    Ok(id)
}

// ---------------------------------------------------------------------------
// Context style patch (Inspector swatches / toggles / inline label editors)
// ---------------------------------------------------------------------------

/// Partial style update applied to every selected object that supports each field.
/// String fields: `""` resets to the default (removes the override / label).
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct StylePatch {
    /// Ink colour for atoms, bonds, arrows, stamps, shape strokes and text runs.
    #[serde(default)]
    pub color: Option<String>,
    #[serde(default)]
    pub bold: Option<bool>,
    #[serde(default)]
    pub dashed: Option<bool>,
    /// Single radical electron (`•`) on selected atoms.
    #[serde(default)]
    pub radical: Option<bool>,
    #[serde(default)]
    pub radical_lobe: Option<RadicalLobe>,
    #[serde(default)]
    pub clear_radical_lobe: bool,
    #[serde(default)]
    pub badge: Option<AtomBadge>,
    #[serde(default)]
    pub clear_badge: bool,
    #[serde(default)]
    pub arrow_kind: Option<ArrowKind>,
    #[serde(default)]
    pub above: Option<String>,
    #[serde(default)]
    pub below: Option<String>,
    /// Callout-box top badge / header-bar text.
    #[serde(default)]
    pub title: Option<String>,
    #[serde(default)]
    pub stroke_hex: Option<String>,
    #[serde(default)]
    pub fill_hex: Option<String>,
    /// Replaces a text box's rich content.
    #[serde(default)]
    pub markup: Option<String>,
    #[serde(default)]
    pub font_size_pt: Option<f64>,
}

fn hex_opt(raw: &str) -> Result<Option<String>, String> {
    let t = raw.trim();
    if t.is_empty() {
        return Ok(None);
    }
    let hex = t
        .strip_prefix('#')
        .ok_or_else(|| format!("colour `{t}` must start with #"))?;
    if !(matches!(hex.len(), 3 | 6 | 8) && hex.bytes().all(|b| b.is_ascii_hexdigit())) {
        return Err(format!("invalid hex colour `{t}`"));
    }
    Ok(Some(t.to_ascii_lowercase()))
}

fn recolor_rich(rt: &mut RichText, color: Option<&String>) {
    for run in &mut rt.runs {
        run.color = color.cloned();
    }
}

/// Applies `patch`; returns a short human description of what changed.
pub fn apply_style(g: &mut SceneGraph, r: &Resolved, patch: &StylePatch) -> Result<String, String> {
    if r.is_empty() {
        return Err("nothing selected".into());
    }
    let color = match patch.color.as_deref() {
        Some(c) => Some(hex_opt(c)?),
        None => None,
    };
    let stroke = match patch.stroke_hex.as_deref() {
        Some(c) => Some(hex_opt(c)?),
        None => None,
    };
    let fill = match patch.fill_hex.as_deref() {
        Some(c) => Some(hex_opt(c)?),
        None => None,
    };
    if let Some(lobe) = &patch.radical_lobe {
        hex_opt(&lobe.color_hex)?.ok_or("radical lobe needs a colour")?;
        if !lobe.angle_deg.is_finite() {
            return Err("radical lobe angle must be finite".into());
        }
    }
    if let Some(b) = &patch.badge {
        hex_opt(&b.fill_hex)?.ok_or("badge needs a fill colour")?;
        if !(b.radius_pt.is_finite() && b.radius_pt > 0.0) {
            return Err("badge radius must be positive".into());
        }
    }
    let mut touched = 0usize;

    for a in &mut g.atoms {
        if !r.atoms.contains(&a.id) {
            continue;
        }
        touched += 1;
        if let Some(c) = &color {
            a.color = c.clone();
        }
        if let Some(on) = patch.radical {
            a.radical_electrons = u8::from(on);
        }
        if patch.clear_radical_lobe {
            a.radical_lobe = None;
        } else if let Some(lobe) = &patch.radical_lobe {
            a.radical_lobe = Some(lobe.clone());
        }
        if patch.clear_badge {
            a.badge = None;
        } else if let Some(b) = &patch.badge {
            a.badge = Some(b.clone());
        }
    }
    for b in &mut g.bonds {
        if !r.bonds.contains(&b.id) {
            continue;
        }
        touched += 1;
        if let Some(c) = &color {
            b.color = c.clone();
        }
        if let Some(on) = patch.bold {
            b.bold = on;
        }
        if let Some(on) = patch.dashed {
            b.dashed_highlight = on;
        }
    }
    for rc in &mut g.ring_crossing_bonds {
        if !r.bonds.contains(&rc.id) {
            continue;
        }
        touched += 1;
        if let Some(c) = &color {
            rc.color = c.clone();
        }
    }
    for a in &mut g.arrows {
        if !r.arrows.contains(&a.id) {
            continue;
        }
        touched += 1;
        if let Some(c) = &color {
            a.color = c.clone();
        }
        if let Some(f) = &fill {
            a.fill_hex = f.clone();
        }
        if let Some(k) = patch.arrow_kind {
            a.kind = k;
            let curved = matches!(
                k,
                ArrowKind::CurvedMechanism | ArrowKind::CurvedByproduct | ArrowKind::CurvedFishhook
            );
            a.control = if curved {
                Some(a.control.unwrap_or_else(|| curved_control(a.start, a.end)))
            } else {
                None
            };
        }
        if let Some(t) = &patch.above {
            a.above_label = markup_opt(Some(t));
        }
        if let Some(t) = &patch.below {
            a.below_label = markup_opt(Some(t));
        }
    }
    for t in &mut g.text_boxes {
        if !r.texts.contains(&t.id) {
            continue;
        }
        touched += 1;
        if let Some(m) = &patch.markup {
            let content = RichText::from_markup(m.trim());
            if content.is_empty() {
                return Err("text box cannot be empty (delete it instead)".into());
            }
            t.content = content;
        }
        if let Some(sz) = patch.font_size_pt {
            if !(sz.is_finite() && sz > 0.0) {
                return Err("font size must be positive".into());
            }
            t.font_size_pt = sz;
        }
        if let Some(c) = &color {
            recolor_rich(&mut t.content, c.as_ref());
        }
        if let Some(f) = &fill {
            t.bg_fill_hex = f.clone();
        }
    }
    for s in &mut g.shapes {
        if !r.shapes.contains(&s.id) {
            continue;
        }
        touched += 1;
        match &mut s.kind {
            SchemeShapeKind::CalloutBox {
                stroke_hex,
                fill_hex,
                top_badge,
                ..
            } => {
                if let Some(c) = stroke.as_ref().or(color.as_ref()) {
                    *stroke_hex = c.clone().unwrap_or_else(|| "#111214".into());
                }
                if let Some(f) = &fill {
                    *fill_hex = f.clone();
                }
                if let Some(t) = &patch.title {
                    *top_badge = markup_opt(Some(t));
                }
            }
            SchemeShapeKind::HeaderBar { fill_hex, text, .. } => {
                if let Some(f) = fill.as_ref() {
                    *fill_hex = f.clone().unwrap_or_else(|| "#e5e7eb".into());
                }
                if let Some(t) = &patch.title {
                    *text = markup_opt(Some(t)).unwrap_or_default();
                }
                if let Some(c) = &color {
                    recolor_rich(text, c.as_ref());
                }
            }
            SchemeShapeKind::ArcBracket { stroke_hex, .. } => {
                if let Some(c) = stroke.as_ref().or(color.as_ref()) {
                    *stroke_hex = c.clone().unwrap_or_else(|| "#111214".into());
                }
            }
        }
    }
    for s in &mut g.stamps {
        if !r.stamps.contains(&s.id) {
            continue;
        }
        touched += 1;
        if let Some(c) = &color {
            s.color = c.clone();
        }
        if let Some(f) = &fill {
            s.fill_hex = f.clone();
        }
        if let Some(t) = &patch.title {
            let t = t.trim();
            s.label = (!t.is_empty()).then(|| t.to_owned());
        }
    }
    if touched == 0 {
        return Err("nothing selected".into());
    }
    Ok(format!(
        "Styled {touched} object{}",
        if touched == 1 { "" } else { "s" }
    ))
}

// ---------------------------------------------------------------------------
// Ring perception + translucent ring fills
// ---------------------------------------------------------------------------

/// Shortest path from `from` to `to` that does not use the direct bond `(from, to)`.
fn shortest_path_avoiding_edge(g: &SceneGraph, from: AtomId, to: AtomId) -> Option<Vec<AtomId>> {
    let mut adj: BTreeMap<AtomId, Vec<AtomId>> = BTreeMap::new();
    for b in &g.bonds {
        let skip = (b.begin == from && b.end == to) || (b.begin == to && b.end == from);
        if skip {
            continue;
        }
        adj.entry(b.begin).or_default().push(b.end);
        adj.entry(b.end).or_default().push(b.begin);
    }
    let mut prev: BTreeMap<AtomId, AtomId> = BTreeMap::new();
    let mut seen = BTreeSet::from([from]);
    let mut queue = VecDeque::from([from]);
    while let Some(cur) = queue.pop_front() {
        if cur == to {
            let mut path = vec![to];
            let mut c = to;
            while let Some(&p) = prev.get(&c) {
                path.push(p);
                c = p;
            }
            path.reverse();
            return Some(path);
        }
        for &n in adj.get(&cur).map_or(&[][..], Vec::as_slice) {
            if seen.insert(n) {
                prev.insert(n, cur);
                queue.push_back(n);
            }
        }
    }
    None
}

/// Smallest ring (ordered atom cycle) through `bond`.
#[must_use]
pub fn smallest_ring_through_bond(g: &SceneGraph, bond: BondId) -> Option<Vec<AtomId>> {
    let b = g.bond(bond)?;
    let path = shortest_path_avoiding_edge(g, b.begin, b.end)?;
    (path.len() >= 3).then_some(path)
}

/// Smallest ring containing `atom` (minimum over its incident bonds).
#[must_use]
pub fn smallest_ring_through_atom(g: &SceneGraph, atom: AtomId) -> Option<Vec<AtomId>> {
    g.bonds
        .iter()
        .filter(|b| b.begin == atom || b.end == atom)
        .filter_map(|b| smallest_ring_through_bond(g, b.id))
        .min_by_key(Vec::len)
}

/// Toggles a translucent fill on the smallest ring through `atom` / `bond`.
/// Re-shading an already-filled ring with the same colour removes the fill; a different colour recolours it.
pub fn shade_ring(
    g: &mut SceneGraph,
    atom: Option<AtomId>,
    bond: Option<BondId>,
    fill_hex: &str,
) -> Result<String, String> {
    let fill = hex_opt(fill_hex)?.ok_or("ring fill needs a colour")?;
    let ring = match (bond, atom) {
        (Some(b), _) => smallest_ring_through_bond(g, b),
        (None, Some(a)) => smallest_ring_through_atom(g, a),
        (None, None) => return Err("select an atom or bond inside a ring".into()),
    }
    .ok_or("selection is not part of a ring")?;
    let key: BTreeSet<AtomId> = ring.iter().copied().collect();
    if let Some(ix) = g
        .ring_fills
        .iter()
        .position(|rf| rf.atom_ids.iter().copied().collect::<BTreeSet<_>>() == key)
    {
        if g.ring_fills[ix].fill_hex.eq_ignore_ascii_case(&fill) {
            g.ring_fills.remove(ix);
            return Ok(format!("Removed {}-ring fill", ring.len()));
        }
        g.ring_fills[ix].fill_hex = fill;
        return Ok(format!("Recoloured {}-ring fill", ring.len()));
    }
    let id = next_ring_fill_id(g);
    let n = ring.len();
    g.ring_fills.push(RingFill {
        id,
        atom_ids: ring,
        fill_hex: fill,
        opacity: RING_FILL_OPACITY,
    });
    Ok(format!("Shaded {n}-ring"))
}

// ---------------------------------------------------------------------------
// Direct-manipulation transforms (v0.3: rotate, flip selection, arrow/shape/stamp handles)
// ---------------------------------------------------------------------------

fn rotate_pt(p: Point2D, pivot: Point2D, cos_a: f64, sin_a: f64) -> Point2D {
    let dx = p.x - pivot.x;
    let dy = p.y - pivot.y;
    Point2D::new(
        pivot.x + dx * cos_a - dy * sin_a,
        pivot.y + dx * sin_a + dy * cos_a,
    )
}

/// Rotates ONLY the selected atoms, arrows, text boxes, shapes, and stamps around
/// `(pivot_x, pivot_y)` (display space, clockwise `angle_deg` -> scene space `-angle_deg`).
pub fn rotate_resolved(
    g: &mut SceneGraph,
    r: &Resolved,
    angle_display_deg: f64,
    pivot_display: (f64, f64),
) -> Result<usize, String> {
    if r.is_empty() {
        return Err("nothing selected to rotate".into());
    }
    if !(angle_display_deg.is_finite()
        && pivot_display.0.is_finite()
        && pivot_display.1.is_finite())
    {
        return Err("rotation angle and pivot must be finite".into());
    }
    let pivot = display_to_scene(pivot_display.0, pivot_display.1);
    let scene_deg = -angle_display_deg;
    let rad = scene_deg.to_radians();
    let (sin_a, cos_a) = rad.sin_cos();

    let atoms = r.atoms_with_bond_ends(g);
    let mut count = 0usize;
    for a in &mut g.atoms {
        if atoms.contains(&a.id) {
            a.position = rotate_pt(a.position, pivot, cos_a, sin_a);
            if let Some(lobe) = a.radical_lobe.as_mut() {
                lobe.angle_deg += scene_deg;
            }
            count += 1;
        }
    }
    for a in &mut g.arrows {
        if r.arrows.contains(&a.id) {
            a.start = rotate_pt(a.start, pivot, cos_a, sin_a);
            a.end = rotate_pt(a.end, pivot, cos_a, sin_a);
            a.control = a.control.map(|c| rotate_pt(c, pivot, cos_a, sin_a));
            count += 1;
        }
    }
    for t in &mut g.text_boxes {
        if r.texts.contains(&t.id) {
            t.pos = rotate_pt(t.pos, pivot, cos_a, sin_a);
            count += 1;
        }
    }
    for sh in &mut g.shapes {
        if r.shapes.contains(&sh.id) {
            match &mut sh.kind {
                SchemeShapeKind::CalloutBox { min, max, .. }
                | SchemeShapeKind::HeaderBar { min, max, .. } => {
                    let old_c = Point2D::new(0.5 * (min.x + max.x), 0.5 * (min.y + max.y));
                    let new_c = rotate_pt(old_c, pivot, cos_a, sin_a);
                    let dx = new_c.x - old_c.x;
                    let dy = new_c.y - old_c.y;
                    *min = tp(*min, dx, dy);
                    *max = tp(*max, dx, dy);
                }
                SchemeShapeKind::ArcBracket {
                    center,
                    start_deg,
                    end_deg,
                    ..
                } => {
                    *center = rotate_pt(*center, pivot, cos_a, sin_a);
                    *start_deg += scene_deg;
                    *end_deg += scene_deg;
                }
            }
            count += 1;
        }
    }
    for st in &mut g.stamps {
        if r.stamps.contains(&st.id) {
            st.pos = rotate_pt(st.pos, pivot, cos_a, sin_a);
            count += 1;
        }
    }
    Ok(count)
}

/// Computes the scene-space bounding box of the resolved selection.
fn selection_bbox(g: &SceneGraph, r: &Resolved) -> Option<BBox> {
    let mut pts = Vec::new();
    let atoms = r.atoms_with_bond_ends(g);
    for a in &g.atoms {
        if atoms.contains(&a.id) {
            pts.push(a.position);
        }
    }
    for a in &g.arrows {
        if r.arrows.contains(&a.id) {
            pts.push(a.start);
            pts.push(a.end);
            if let Some(c) = a.control {
                pts.push(c);
            }
        }
    }
    for t in &g.text_boxes {
        if r.texts.contains(&t.id) {
            pts.push(t.pos);
        }
    }
    for sh in &g.shapes {
        if r.shapes.contains(&sh.id) {
            let bb = shape_bbox(sh);
            pts.push(Point2D::new(bb.min_x, bb.min_y));
            pts.push(Point2D::new(bb.max_x, bb.max_y));
        }
    }
    for st in &g.stamps {
        if r.stamps.contains(&st.id) {
            pts.push(st.pos);
        }
    }
    BBox::of_points(pts)
}

/// Mirrors ONLY the selected objects about the selection's bounding-box center.
pub fn flip_resolved(g: &mut SceneGraph, r: &Resolved, horizontal: bool) -> Result<usize, String> {
    let bb = selection_bbox(g, r).ok_or_else(|| "nothing selected to flip".to_owned())?;
    let cx = bb.cx();
    let cy = bb.cy();
    let mirror = |p: Point2D| {
        if horizontal {
            Point2D::new(2.0 * cx - p.x, p.y)
        } else {
            Point2D::new(p.x, 2.0 * cy - p.y)
        }
    };
    let atoms = r.atoms_with_bond_ends(g);
    let mut count = 0usize;
    for a in &mut g.atoms {
        if atoms.contains(&a.id) {
            a.position = mirror(a.position);
            if let Some(lobe) = a.radical_lobe.as_mut() {
                lobe.angle_deg = if horizontal {
                    180.0 - lobe.angle_deg
                } else {
                    -lobe.angle_deg
                };
            }
            count += 1;
        }
    }
    for b in &mut g.bonds {
        if atoms.contains(&b.begin) && atoms.contains(&b.end) {
            b.double_bond_offset = match b.double_bond_offset {
                chem_model::DoubleBondOffset::Left => chem_model::DoubleBondOffset::Right,
                chem_model::DoubleBondOffset::Right => chem_model::DoubleBondOffset::Left,
                other => other,
            };
        }
    }
    for a in &mut g.arrows {
        if r.arrows.contains(&a.id) {
            a.start = mirror(a.start);
            a.end = mirror(a.end);
            a.control = a.control.map(mirror);
            count += 1;
        }
    }
    for t in &mut g.text_boxes {
        if r.texts.contains(&t.id) {
            t.pos = mirror(t.pos);
            count += 1;
        }
    }
    for sh in &mut g.shapes {
        if r.shapes.contains(&sh.id) {
            match &mut sh.kind {
                SchemeShapeKind::CalloutBox { min, max, .. }
                | SchemeShapeKind::HeaderBar { min, max, .. } => {
                    let (a, b) = (mirror(*min), mirror(*max));
                    *min = Point2D::new(a.x.min(b.x), a.y.min(b.y));
                    *max = Point2D::new(a.x.max(b.x), a.y.max(b.y));
                }
                SchemeShapeKind::ArcBracket {
                    center,
                    start_deg,
                    end_deg,
                    ..
                } => {
                    *center = mirror(*center);
                    let (s0, e0) = (*start_deg, *end_deg);
                    if horizontal {
                        *start_deg = 180.0 - e0;
                        *end_deg = 180.0 - s0;
                    } else {
                        *start_deg = -e0;
                        *end_deg = -s0;
                    }
                }
            }
            count += 1;
        }
    }
    for st in &mut g.stamps {
        if r.stamps.contains(&st.id) {
            st.pos = mirror(st.pos);
            count += 1;
        }
    }
    Ok(count)
}

/// Updates an existing arrow's endpoints and optional quadratic control point (display `pt`).
pub fn set_arrow_geometry(
    g: &mut SceneGraph,
    id: &str,
    start_d: (f64, f64),
    end_d: (f64, f64),
    control_d: Option<(f64, f64)>,
) -> Result<String, String> {
    let aid: ArrowId = parse_id(id, "arrow")?;
    let start = display_to_scene(start_d.0, start_d.1);
    let end = display_to_scene(end_d.0, end_d.1);
    if !start.is_finite() || !end.is_finite() {
        return Err("arrow coordinates must be finite".into());
    }
    if (end.x - start.x).hypot(end.y - start.y) < 2.0 {
        return Err("arrow length must be at least 2 pt".into());
    }
    let ctrl = match control_d {
        Some((cx, cy)) => {
            let p = display_to_scene(cx, cy);
            if !p.is_finite() {
                return Err("arrow control point must be finite".into());
            }
            Some(p)
        }
        None => None,
    };
    let arrow = g
        .arrows
        .iter_mut()
        .find(|a| a.id == aid)
        .ok_or_else(|| format!("arrow {aid} not found"))?;
    let is_curved = matches!(
        arrow.kind,
        ArrowKind::CurvedMechanism | ArrowKind::CurvedByproduct | ArrowKind::CurvedFishhook
    );
    if !is_curved && ctrl.is_some() {
        return Err(format!(
            "control point only applies to curved arrows (arrow {aid} is {:?})",
            arrow.kind
        ));
    }
    arrow.start = start;
    arrow.end = end;
    arrow.control = match ctrl {
        Some(c) => Some(c),
        None if is_curved => Some(curved_control(start, end)),
        None => None,
    };
    Ok(format!("Updated geometry of arrow {aid}"))
}

/// Reflects a curved arrow's control point across its start->end chord.
pub fn flip_arrow_bow(g: &mut SceneGraph, id: &str) -> Result<String, String> {
    let aid: ArrowId = parse_id(id, "arrow")?;
    let arrow = g
        .arrows
        .iter_mut()
        .find(|a| a.id == aid)
        .ok_or_else(|| format!("arrow {aid} not found"))?;
    if !matches!(
        arrow.kind,
        ArrowKind::CurvedMechanism | ArrowKind::CurvedByproduct | ArrowKind::CurvedFishhook
    ) {
        return Err(format!(
            "flip_arrow_bow only applies to curved arrows (arrow {aid} is {:?})",
            arrow.kind
        ));
    }
    let s = arrow.start;
    let e = arrow.end;
    let vx = e.x - s.x;
    let vy = e.y - s.y;
    let len2 = vx * vx + vy * vy;
    if len2 < 1e-12 {
        return Err("arrow chord is degenerate".into());
    }
    let c = arrow.control.unwrap_or_else(|| curved_control(s, e));
    let t = ((c.x - s.x) * vx + (c.y - s.y) * vy) / len2;
    let fx = s.x + t * vx;
    let fy = s.y + t * vy;
    arrow.control = Some(Point2D::new(2.0 * fx - c.x, 2.0 * fy - c.y));
    Ok(format!("Flipped bow of arrow {aid}"))
}

/// Resizes / repositions a framing shape (display-space top-left `(x, y)` + `width` x `height`).
#[allow(clippy::too_many_arguments)]
pub fn set_shape_geometry(
    g: &mut SceneGraph,
    id: &str,
    x: f64,
    y: f64,
    width: f64,
    height: f64,
    arc_start_deg: Option<f64>,
    arc_end_deg: Option<f64>,
) -> Result<String, String> {
    let sid: ShapeId = parse_id(id, "shape")?;
    if !(x.is_finite() && y.is_finite() && width.is_finite() && height.is_finite()) {
        return Err("shape geometry must be finite".into());
    }
    if width < 2.0 || height < 2.0 {
        return Err("shape width and height must be at least 2 pt".into());
    }
    let a = display_to_scene(x, y);
    let b = display_to_scene(x + width, y + height);
    let new_min = Point2D::new(a.x.min(b.x), a.y.min(b.y));
    let new_max = Point2D::new(a.x.max(b.x), a.y.max(b.y));
    let shape = g
        .shapes
        .iter_mut()
        .find(|s| s.id == sid)
        .ok_or_else(|| format!("shape {sid} not found"))?;
    match &mut shape.kind {
        SchemeShapeKind::CalloutBox { min, max, .. }
        | SchemeShapeKind::HeaderBar { min, max, .. } => {
            *min = new_min;
            *max = new_max;
        }
        SchemeShapeKind::ArcBracket {
            center,
            radius_pt,
            start_deg,
            end_deg,
            ..
        } => {
            *center = Point2D::new(0.5 * (new_min.x + new_max.x), 0.5 * (new_min.y + new_max.y));
            *radius_pt = 0.5 * width.max(height);
            if let Some(sd) = arc_start_deg {
                if !sd.is_finite() {
                    return Err("arc_start_deg must be finite".into());
                }
                *start_deg = sd;
            }
            if let Some(ed) = arc_end_deg {
                if !ed.is_finite() {
                    return Err("arc_end_deg must be finite".into());
                }
                *end_deg = ed;
            }
        }
    }
    Ok(format!("Updated geometry of shape {sid}"))
}

/// Scales a chemistry stamp (safely clamped to `0.4..=3.0`).
pub fn set_stamp_scale(g: &mut SceneGraph, id: &str, scale: f64) -> Result<String, String> {
    let sid: StampId = parse_id(id, "stamp")?;
    if !scale.is_finite() || scale <= 0.0 {
        return Err("stamp scale must be finite and positive".into());
    }
    let clamped = scale.clamp(0.4, 3.0);
    let stamp = g
        .stamps
        .iter_mut()
        .find(|s| s.id == sid)
        .ok_or_else(|| format!("stamp {sid} not found"))?;
    stamp.scale = clamped;
    Ok(format!("Scaled stamp {sid} to {clamped:.2}x"))
}

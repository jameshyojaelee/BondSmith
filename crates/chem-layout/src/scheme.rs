//! Publication reaction-scheme primitive layout (`v0.2`): reaction / mechanism arrows,
//! rich-text boxes, chemistry stamps, framing shapes, ring fills, ring-crossing bonds, and
//! per-atom decorations (badges, radical dots, p-orbital radical lobes).
//!
//! Coordinate convention: every scheme coordinate (`start`, `end`, `control`, `pos`, `min`,
//! `max`, `center`) lives in the same model frame as `SceneAtom::position` (`pt`, y-up), and all
//! angles (`angle_deg`, `start_deg`, `end_deg`) are degrees counter-clockwise in that frame.
//! [`to_display`] applies the same `(x, -y)` flip the bond compiler uses for atoms.
//!
//! `TextBox::pos` anchors the box horizontally per its alignment (left edge / center / right
//! edge) and vertically at the optical center of the text block (cap height to last baseline).
//! `ChemStamp::pos` is the stamp center.

use std::collections::BTreeMap;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

use chem_model::{
    ArrowKind, AtomBadge, AtomId, BondId, BondOrder, ChemStamp, ChemStampKind, Point2D, RichText,
    RingCrossingBond, RingFill, SceneAtom, SchemeArrow, SchemeShape, SchemeShapeKind, TextAlign,
    TextBox,
};
use parley::LayoutContext;
use swash::scale::ScaleContext;

use crate::color::{hex_or, luminance, parse_hex_rgba, with_opacity};
use crate::display::{
    DisplayGlyphRun, DisplayLine, DisplayPolygon, DisplayVectorPath, HitEntry, HitKind, LineCap,
    SemanticGroup, SemanticGroupKind, VectorPathLayer,
};
use crate::fonts::{FontFace, FontRegistry};
use crate::geom::{Rect, Vec2};
use crate::text::{
    GlyphOutline, PathVerb, RichTextStyle, ShapedRichText, shape_rich_text_with_options,
};

/// Default publication ink (`#000000`).
const INK: u32 = 0x0000_00FF;
/// Default arrow-condition label size (`pt`).
pub const ARROW_LABEL_SIZE_PT: f64 = 7.0;
/// Default callout top-badge label size (`pt`).
pub const CALLOUT_BADGE_SIZE_PT: f64 = 8.0;

/// Maps a model-frame point (`pt`, y-up) into display space (`pt`, y-down).
#[must_use]
pub fn to_display(p: Point2D) -> Vec2 {
    Vec2::new(p.x, -p.y)
}

/// Display-space unit vector for a model-frame angle in degrees (counter-clockwise, y-up).
#[must_use]
pub fn display_dir_from_model_deg(deg: f64) -> Vec2 {
    let a = deg.to_radians();
    Vec2::new(a.cos(), -a.sin())
}

/// Target layer for emitted geometry.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Layer {
    Backdrop,
    Front,
}

/// Accumulated scheme geometry merged into the final `DisplayScene`.
#[derive(Debug, Default)]
pub(crate) struct SchemeLayer {
    pub backdrop_polygons: Vec<DisplayPolygon>,
    pub backdrop_lines: Vec<DisplayLine>,
    pub lines: Vec<DisplayLine>,
    pub polygons: Vec<DisplayPolygon>,
    pub glyph_runs: Vec<DisplayGlyphRun>,
    pub glyph_outlines: Vec<GlyphOutline>,
    pub hit_entries: Vec<HitEntry>,
    pub vector_paths: Vec<DisplayVectorPath>,
    pub shape_groups: Vec<SemanticGroup>,
    pub arrow_groups: Vec<SemanticGroup>,
    pub stamp_groups: Vec<SemanticGroup>,
    pub text_groups: Vec<SemanticGroup>,
    pub line_base: usize,
    pub poly_base: usize,
    pub run_base: usize,
    pub outline_base: usize,
}

/// Shared shaping context and style metrics for scheme layout.
pub(crate) struct SchemeCtx<'a> {
    pub fonts: &'a mut FontRegistry,
    pub layout_cx: &'a mut LayoutContext<()>,
    pub scale_cx: &'a mut ScaleContext,
    pub plain_w: f64,
    pub bond_len: f64,
    pub include_glyph_outlines: bool,
}

impl SchemeCtx<'_> {
    fn shape(&mut self, text: &RichText, style: &RichTextStyle) -> ShapedRichText {
        shape_rich_text_with_options(
            self.fonts,
            self.layout_cx,
            self.scale_cx,
            text,
            style,
            self.include_glyph_outlines,
        )
    }
}

impl SchemeLayer {
    pub(crate) fn with_bases(
        line_base: usize,
        poly_base: usize,
        run_base: usize,
        outline_base: usize,
    ) -> Self {
        Self {
            line_base,
            poly_base,
            run_base,
            outline_base,
            ..Self::default()
        }
    }

    fn vpath(&mut self, vp: DisplayVectorPath, group: &mut SemanticGroup) {
        if vp.verbs.is_empty() {
            return;
        }
        let idx = self.vector_paths.len();
        self.vector_paths.push(vp);
        group.vector_path_indices.push(idx);
    }

    fn seg_idx(
        &mut self,
        layer: Layer,
        a: Vec2,
        b: Vec2,
        width: f64,
        color: u32,
        cap: LineCap,
    ) -> (Rect, usize) {
        let line = DisplayLine {
            x1: a.x as f32,
            y1: a.y as f32,
            x2: b.x as f32,
            y2: b.y as f32,
            width_pt: width as f32,
            color_rgba: color,
            cap,
            dashed: false,
        };
        let idx = match layer {
            Layer::Backdrop => {
                let i = self.backdrop_lines.len();
                self.backdrop_lines.push(line);
                i
            }
            Layer::Front => {
                let i = self.line_base + self.lines.len();
                self.lines.push(line);
                i
            }
        };
        (Rect::from_point(a).include(b).inflate(width * 0.5), idx)
    }

    fn seg(
        &mut self,
        layer: Layer,
        a: Vec2,
        b: Vec2,
        width: f64,
        color: u32,
        cap: LineCap,
    ) -> Rect {
        self.seg_idx(layer, a, b, width, color, cap).0
    }

    /// Emits a polyline as round-capped segments (round caps give clean round joins).
    fn polyline(
        &mut self,
        layer: Layer,
        pts: &[Vec2],
        width: f64,
        color: u32,
        closed: bool,
    ) -> Rect {
        let mut r = Rect::empty();
        for w in pts.windows(2) {
            if w[1].sub(w[0]).length() > 1e-6 {
                r = r.union(self.seg(layer, w[0], w[1], width, color, LineCap::Round));
            }
        }
        if closed
            && pts.len() > 2
            && let (Some(&first), Some(&last)) = (pts.first(), pts.last())
            && last.sub(first).length() > 1e-6
        {
            r = r.union(self.seg(layer, last, first, width, color, LineCap::Round));
        }
        r
    }

    fn fill_idx(&mut self, layer: Layer, pts: &[Vec2], color: u32) -> (Rect, Option<usize>) {
        if pts.len() < 3 {
            return (Rect::empty(), None);
        }
        let mut r = Rect::empty();
        let points = pts
            .iter()
            .map(|p| {
                r = r.include(*p);
                [p.x as f32, p.y as f32]
            })
            .collect();
        let poly = DisplayPolygon {
            color_rgba: color,
            points,
        };
        let idx = match layer {
            Layer::Backdrop => {
                let i = self.backdrop_polygons.len();
                self.backdrop_polygons.push(poly);
                i
            }
            Layer::Front => {
                let i = self.poly_base + self.polygons.len();
                self.polygons.push(poly);
                i
            }
        };
        (r, Some(idx))
    }

    fn fill(&mut self, layer: Layer, pts: &[Vec2], color: u32) -> Rect {
        self.fill_idx(layer, pts, color).0
    }

    fn text_in(&mut self, shaped: ShapedRichText, group: &mut SemanticGroup) -> Rect {
        let r = shaped.extent();
        let run_start = self.run_base + self.glyph_runs.len();
        let out_start = self.outline_base + self.glyph_outlines.len();
        let n_runs = shaped.glyph_runs.len();
        let n_out = shaped.outlines.len();
        self.glyph_runs.extend(shaped.glyph_runs);
        self.glyph_outlines.extend(shaped.outlines);
        group.glyph_run_indices.extend(run_start..run_start + n_runs);
        group
            .glyph_outline_indices
            .extend(out_start..out_start + n_out);
        r
    }

    fn hit(&mut self, kind: HitKind, id: String, r: Rect, anchor: Vec2, aux: Vec2) {
        if r.is_empty() {
            return;
        }
        let f = r.inflate(1.0).to_f32();
        self.hit_entries.push(HitEntry {
            kind,
            id,
            min_x: f.min_x,
            min_y: f.min_y,
            max_x: f.max_x,
            max_y: f.max_y,
            anchor_x: anchor.x as f32,
            anchor_y: anchor.y as f32,
            aux_x: aux.x as f32,
            aux_y: aux.y as f32,
        });
    }
}

fn pt32(v: Vec2) -> [f32; 2] {
    [v.x as f32, v.y as f32]
}

fn push_cubic_arc(verbs: &mut Vec<PathVerb>, c: Vec2, r: f64, a0: f64, a1: f64, move_first: bool) {
    if !r.is_finite()
        || r <= 1e-6
        || !a0.is_finite()
        || !a1.is_finite()
        || (a1 - a0).abs() <= 1e-9
    {
        return;
    }
    let total = (a1 - a0).clamp(-TAU, TAU);
    let segs = ((total.abs() / FRAC_PI_2).ceil().clamp(1.0, 4.0)) as usize;
    let da = total / (segs as f64);
    let k = (4.0 / 3.0) * (da * 0.25).tan();
    for i in 0..segs {
        let t0 = a0 + da * (i as f64);
        let t1 = t0 + da;
        let (s0, c0) = t0.sin_cos();
        let (s1, c1) = t1.sin_cos();
        let p0 = Vec2::new(c.x + r * c0, c.y + r * s0);
        let p3 = Vec2::new(c.x + r * c1, c.y + r * s1);
        let cp1 = Vec2::new(p0.x - k * r * s0, p0.y + k * r * c0);
        let cp2 = Vec2::new(p3.x + k * r * s1, p3.y - k * r * c1);
        if i == 0 {
            let p0_32 = pt32(p0);
            if move_first {
                verbs.push(PathVerb::MoveTo(p0_32));
            } else {
                let already_at_p0 = verbs.last().is_some_and(|v| match *v {
                    PathVerb::MoveTo(q)
                    | PathVerb::LineTo(q)
                    | PathVerb::QuadTo(_, q)
                    | PathVerb::CurveTo(_, _, q) => {
                        (q[0] - p0_32[0]).abs() < 1e-4 && (q[1] - p0_32[1]).abs() < 1e-4
                    }
                    PathVerb::Close => false,
                });
                if !already_at_p0 {
                    verbs.push(PathVerb::LineTo(p0_32));
                }
            }
        }
        verbs.push(PathVerb::CurveTo(pt32(cp1), pt32(cp2), pt32(p3)));
    }
}

fn push_circle_verbs(verbs: &mut Vec<PathVerb>, c: Vec2, r: f64) {
    push_cubic_arc(verbs, c, r, 0.0, TAU, true);
    verbs.push(PathVerb::Close);
}

fn polyline_verbs(pts: &[Vec2], closed: bool) -> Vec<PathVerb> {
    if pts.is_empty() {
        return Vec::new();
    }
    let mut verbs = Vec::with_capacity(pts.len() + usize::from(closed));
    verbs.push(PathVerb::MoveTo(pt32(pts[0])));
    for &p in &pts[1..] {
        verbs.push(PathVerb::LineTo(pt32(p)));
    }
    if closed {
        verbs.push(PathVerb::Close);
    }
    verbs
}

fn rounded_rect_fill_verbs(r: Rect, rad: f64) -> Vec<PathVerb> {
    let mut verbs = Vec::with_capacity(14);
    if rad <= 1e-6 {
        return polyline_verbs(&rect_points(r), true);
    }
    verbs.push(PathVerb::MoveTo(pt32(Vec2::new(r.min_x + rad, r.min_y))));
    verbs.push(PathVerb::LineTo(pt32(Vec2::new(r.max_x - rad, r.min_y))));
    push_cubic_arc(
        &mut verbs,
        Vec2::new(r.max_x - rad, r.min_y + rad),
        rad,
        -FRAC_PI_2,
        0.0,
        false,
    );
    verbs.push(PathVerb::LineTo(pt32(Vec2::new(r.max_x, r.max_y - rad))));
    push_cubic_arc(
        &mut verbs,
        Vec2::new(r.max_x - rad, r.max_y - rad),
        rad,
        0.0,
        FRAC_PI_2,
        false,
    );
    verbs.push(PathVerb::LineTo(pt32(Vec2::new(r.min_x + rad, r.max_y))));
    push_cubic_arc(
        &mut verbs,
        Vec2::new(r.min_x + rad, r.max_y - rad),
        rad,
        FRAC_PI_2,
        PI,
        false,
    );
    verbs.push(PathVerb::LineTo(pt32(Vec2::new(r.min_x, r.min_y + rad))));
    push_cubic_arc(
        &mut verbs,
        Vec2::new(r.min_x + rad, r.min_y + rad),
        rad,
        PI,
        PI + FRAC_PI_2,
        false,
    );
    verbs.push(PathVerb::Close);
    verbs
}

fn rounded_rect_stroke_verbs(r: Rect, rad: f64, gap: Option<(f64, f64)>) -> Vec<PathVerb> {
    let Some((g0, g1)) = gap else {
        return rounded_rect_fill_verbs(r, rad);
    };
    let top_l = Vec2::new(r.min_x + rad, r.min_y);
    let top_r = Vec2::new(r.max_x - rad, r.min_y);
    let mut verbs = Vec::with_capacity(16);
    if g1 < top_r.x - 1e-3 {
        verbs.push(PathVerb::MoveTo(pt32(Vec2::new(g1.max(top_l.x), top_r.y))));
        verbs.push(PathVerb::LineTo(pt32(top_r)));
    } else {
        verbs.push(PathVerb::MoveTo(pt32(top_r)));
    }
    if rad > 1e-6 {
        push_cubic_arc(
            &mut verbs,
            Vec2::new(r.max_x - rad, r.min_y + rad),
            rad,
            -FRAC_PI_2,
            0.0,
            false,
        );
    }
    verbs.push(PathVerb::LineTo(pt32(Vec2::new(r.max_x, r.max_y - rad))));
    if rad > 1e-6 {
        push_cubic_arc(
            &mut verbs,
            Vec2::new(r.max_x - rad, r.max_y - rad),
            rad,
            0.0,
            FRAC_PI_2,
            false,
        );
    }
    verbs.push(PathVerb::LineTo(pt32(Vec2::new(r.min_x + rad, r.max_y))));
    if rad > 1e-6 {
        push_cubic_arc(
            &mut verbs,
            Vec2::new(r.min_x + rad, r.max_y - rad),
            rad,
            FRAC_PI_2,
            PI,
            false,
        );
    }
    verbs.push(PathVerb::LineTo(pt32(Vec2::new(r.min_x, r.min_y + rad))));
    if rad > 1e-6 {
        push_cubic_arc(
            &mut verbs,
            Vec2::new(r.min_x + rad, r.min_y + rad),
            rad,
            PI,
            PI + FRAC_PI_2,
            false,
        );
    }
    if g0 > top_l.x + 1e-3 {
        verbs.push(PathVerb::LineTo(pt32(Vec2::new(g0.min(top_r.x), top_l.y))));
    }
    verbs
}

fn quad_bezier_trimmed_verbs(s: Vec2, ctrl: Vec2, e: Vec2, t: f64) -> Vec<PathVerb> {
    let t = t.clamp(0.0, 1.0);
    if t <= 1e-4 {
        return Vec::new();
    }
    let q0 = s.lerp(ctrl, t);
    let q1 = ctrl.lerp(e, t);
    let p_end = q0.lerp(q1, t);
    vec![PathVerb::MoveTo(pt32(s)), PathVerb::QuadTo(pt32(q0), pt32(p_end))]
}

/// Smooth circle approximation (`n` vertices, display space).
#[must_use]
pub fn circle_points(c: Vec2, r: f64, n: usize) -> Vec<Vec2> {
    (0..n)
        .map(|i| {
            let a = TAU * (i as f64) / (n as f64);
            Vec2::new(c.x + r * a.cos(), c.y + r * a.sin())
        })
        .collect()
}

/// Arc from display angle `a0` to `a1` (radians, y-down frame) with `n` segments.
#[must_use]
pub fn arc_points(c: Vec2, r: f64, a0: f64, a1: f64, n: usize) -> Vec<Vec2> {
    let n = n.max(1);
    (0..=n)
        .map(|i| {
            let a = a0 + (a1 - a0) * (i as f64) / (n as f64);
            Vec2::new(c.x + r * a.cos(), c.y + r * a.sin())
        })
        .collect()
}

/// Barbed (concave-back) filled arrowhead with its tip at `tip` pointing along unit `u`.
fn barbed_head(tip: Vec2, u: Vec2, len: f64, half_w: f64) -> [Vec2; 4] {
    let n = u.left_normal();
    let back = tip.sub(u.scale(len));
    [
        tip,
        back.add(n.scale(half_w)),
        tip.sub(u.scale(len * 0.74)),
        back.sub(n.scale(half_w)),
    ]
}

/// Harpoon half-head: triangle on one side (`side = +1` left normal, `-1` right) of the shaft.
fn harpoon_head(tip: Vec2, u: Vec2, len: f64, half_w: f64, side: f64) -> [Vec2; 3] {
    let n = u.left_normal().scale(side);
    [
        tip,
        tip.sub(u.scale(len)).add(n.scale(half_w * 1.15)),
        tip.sub(u.scale(len * 0.82)),
    ]
}

fn head_dims(width: f64) -> (f64, f64) {
    let len = (4.4 + width * 1.4).clamp(4.0, 6.0);
    (len, len * 0.36)
}

fn quad_bezier(s: Vec2, c: Vec2, e: Vec2, t: f64) -> Vec2 {
    let mt = 1.0 - t;
    s.scale(mt * mt)
        .add(c.scale(2.0 * mt * t))
        .add(e.scale(t * t))
}

/// Lays out one reaction / mechanism arrow plus its above / below condition labels.
pub(crate) fn layout_arrow(ctx: &mut SchemeCtx<'_>, out: &mut SchemeLayer, arrow: &SchemeArrow) {
    let s = to_display(arrow.start);
    let e = to_display(arrow.end);
    let chord = e.sub(s);
    let len = chord.length();
    if len.is_nan() || len <= 1e-3 {
        return;
    }
    let u = chord.scale(1.0 / len);
    let n = u.left_normal();
    let color = hex_or(arrow.color.as_deref(), INK);
    let w = arrow
        .width_pt
        .filter(|v| v.is_finite() && *v > 0.0)
        .unwrap_or(ctx.plain_w.max(0.6));
    let (hl, hw) = head_dims(w);
    let mut bounds = Rect::empty();
    let group_id = format!("arrow_{}", arrow.id.raw());
    let mut group = SemanticGroup::new(group_id.clone(), SemanticGroupKind::Arrow);
    // Label anchor point and half-thickness of the drawn arrow around it.
    let mut label_mid = s.lerp(e, 0.5);
    let mut half_thick = hw;

    match arrow.kind {
        ArrowKind::Straight => {
            if len > hl * 0.6 {
                let (r, idx) = out.seg_idx(
                    Layer::Front,
                    s,
                    e.sub(u.scale(hl * 0.6)),
                    w,
                    color,
                    LineCap::Butt,
                );
                bounds = bounds.union(r);
                group.line_indices.push(idx);
            }
            let (r, pidx) = out.fill_idx(Layer::Front, &barbed_head(e, u, hl, hw), color);
            bounds = bounds.union(r);
            if let Some(i) = pidx {
                group.polygon_indices.push(i);
            }
        }
        ArrowKind::Resonance => {
            if len > hl * 1.2 {
                let (r, idx) = out.seg_idx(
                    Layer::Front,
                    s.add(u.scale(hl * 0.6)),
                    e.sub(u.scale(hl * 0.6)),
                    w,
                    color,
                    LineCap::Butt,
                );
                bounds = bounds.union(r);
                group.line_indices.push(idx);
            }
            let (r1, p1) = out.fill_idx(Layer::Front, &barbed_head(e, u, hl, hw), color);
            bounds = bounds.union(r1);
            if let Some(i) = p1 {
                group.polygon_indices.push(i);
            }
            let (r2, p2) = out.fill_idx(
                Layer::Front,
                &barbed_head(s, u.scale(-1.0), hl, hw),
                color,
            );
            bounds = bounds.union(r2);
            if let Some(i) = p2 {
                group.polygon_indices.push(i);
            }
        }
        ArrowKind::Equilibrium => {
            let off = (w * 1.2 + 1.0).max(1.6);
            let a0 = s.add(n.scale(off));
            let a1 = e.add(n.scale(off));
            let b0 = e.sub(n.scale(off));
            let b1 = s.sub(n.scale(off));
            let (r1, l1) = out.seg_idx(Layer::Front, a0, a1, w, color, LineCap::Butt);
            bounds = bounds.union(r1);
            group.line_indices.push(l1);
            let (r2, p1) = out.fill_idx(Layer::Front, &harpoon_head(a1, u, hl, hw, 1.0), color);
            bounds = bounds.union(r2);
            if let Some(i) = p1 {
                group.polygon_indices.push(i);
            }
            let (r3, l2) = out.seg_idx(Layer::Front, b0, b1, w, color, LineCap::Butt);
            bounds = bounds.union(r3);
            group.line_indices.push(l2);
            let (r4, p2) = out.fill_idx(
                Layer::Front,
                &harpoon_head(b1, u.scale(-1.0), hl, hw, 1.0),
                color,
            );
            bounds = bounds.union(r4);
            if let Some(i) = p2 {
                group.polygon_indices.push(i);
            }
            half_thick = off + hw * 1.15;
        }
        ArrowKind::Retrosynthetic => {
            let s_off = (w * 1.3 + 0.9).max(1.5);
            let c_hw = s_off * 2.4;
            let c_hl = c_hw * 1.15;
            let along = c_hl * s_off / c_hw;
            for sign in [1.0_f64, -1.0] {
                if len > along {
                    let a = s.add(n.scale(sign * s_off));
                    let b = e.sub(u.scale(along)).add(n.scale(sign * s_off));
                    let (r, idx) = out.seg_idx(Layer::Front, a, b, w, color, LineCap::Butt);
                    bounds = bounds.union(r);
                    group.line_indices.push(idx);
                }
                let barb = e.sub(u.scale(c_hl)).add(n.scale(sign * c_hw));
                let (r, idx) = out.seg_idx(Layer::Front, e, barb, w, color, LineCap::Round);
                bounds = bounds.union(r);
                group.line_indices.push(idx);
            }
            half_thick = c_hw;
        }
        ArrowKind::BlockWide => {
            let t = arrow
                .width_pt
                .filter(|v| v.is_finite() && *v > 0.0)
                .unwrap_or(6.0)
                .max(1.5);
            let head_hw = t * 1.05;
            let head_len = (t * 1.25).min(len * 0.6);
            let neck = e.sub(u.scale(head_len));
            let pts = [
                s.add(n.scale(t * 0.5)),
                neck.add(n.scale(t * 0.5)),
                neck.add(n.scale(head_hw)),
                e,
                neck.sub(n.scale(head_hw)),
                neck.sub(n.scale(t * 0.5)),
                s.sub(n.scale(t * 0.5)),
            ];
            let fill = hex_or(arrow.fill_hex.as_deref(), 0xE3E6_EAFF);
            bounds = bounds.union(out.fill(Layer::Backdrop, &pts, fill));
            let stroke = hex_or(arrow.color.as_deref(), 0x6B72_80FF);
            let sw = 0.6_f64.max(ctx.plain_w * 0.9);
            bounds = bounds.union(out.polyline(Layer::Backdrop, &pts, sw, stroke, true));
            out.vpath(
                DisplayVectorPath {
                    layer: VectorPathLayer::Backdrop,
                    group_id: group_id.clone(),
                    verbs: polyline_verbs(&pts, true),
                    fill_rgba: Some(fill),
                    stroke_rgba: Some(stroke),
                    stroke_width_pt: sw as f32,
                    stroke_cap: LineCap::Round,
                    dashed: false,
                },
                &mut group,
            );
            half_thick = head_hw;
        }
        ArrowKind::CurvedMechanism | ArrowKind::CurvedByproduct | ArrowKind::CurvedFishhook => {
            let ctrl = arrow
                .control
                .map(to_display)
                .unwrap_or_else(|| s.lerp(e, 0.5).add(n.scale(len * 0.32)));
            let byproduct = arrow.kind == ArrowKind::CurvedByproduct;
            let fishhook = arrow.kind == ArrowKind::CurvedFishhook;
            let (hl, hw) = if byproduct {
                (hl * 0.9, hw * 0.9)
            } else {
                (hl, hw)
            };
            const SEGS: usize = 24;
            let samples: Vec<Vec2> = (0..=SEGS)
                .map(|i| quad_bezier(s, ctrl, e, i as f64 / SEGS as f64))
                .collect();
            // Cut the polyline `hl * 0.7` (arc length) before the tip so the shaft hides
            // under the arrowhead, then aim the head along the cut-point -> tip chord.
            let cut = hl * 0.7;
            let mut shaft = vec![samples[0]];
            let mut remaining: f64 = samples.windows(2).map(|w| w[1].sub(w[0]).length()).sum();
            let mut head_base = e;
            let mut t_cut = 1.0_f64;
            for (seg_idx, w_pair) in samples.windows(2).enumerate() {
                let seg_len = w_pair[1].sub(w_pair[0]).length();
                if remaining - seg_len <= cut {
                    let keep = (remaining - cut).max(0.0);
                    let frac = if seg_len > 1e-9 {
                        (keep / seg_len).clamp(0.0, 1.0)
                    } else {
                        0.0
                    };
                    let p = w_pair[0].lerp(w_pair[1], frac);
                    shaft.push(p);
                    head_base = p;
                    t_cut = (seg_idx as f64 + frac) / (SEGS as f64);
                    break;
                }
                shaft.push(w_pair[1]);
                remaining -= seg_len;
            }
            bounds = bounds.union(out.polyline(Layer::Front, &shaft, w, color, false));
            out.vpath(
                DisplayVectorPath {
                    layer: VectorPathLayer::Front,
                    group_id: group_id.clone(),
                    verbs: quad_bezier_trimmed_verbs(s, ctrl, e, t_cut),
                    fill_rgba: None,
                    stroke_rgba: Some(color),
                    stroke_width_pt: w as f32,
                    stroke_cap: LineCap::Round,
                    dashed: false,
                },
                &mut group,
            );
            let hu = e.sub(head_base).normalized();
            let hu = if hu.length() > 0.5 { hu } else { u };
            let (hr, pidx) = if fishhook {
                // Place the single radical half-barb on the convex outside of the arc.
                let side = if ctrl.sub(s.lerp(e, 0.5)).dot(hu.left_normal()) >= 0.0 {
                    1.0
                } else {
                    -1.0
                };
                out.fill_idx(Layer::Front, &harpoon_head(e, hu, hl, hw, side), color)
            } else {
                out.fill_idx(Layer::Front, &barbed_head(e, hu, hl, hw), color)
            };
            bounds = bounds.union(hr);
            if let Some(i) = pidx {
                group.polygon_indices.push(i);
            }
            label_mid = quad_bezier(s, ctrl, e, 0.5);
            half_thick = w;
        }
    }

    let gap = 2.0;
    let steep = u.y.abs() > u.x.abs();
    // For steep/vertical arrows, offset `above_label` along the left-normal horizontal side
    // and `below_label` on the opposite side so labels never collide with the arrow shaft.
    let slope_ratio = if steep && u.y.abs() > 1e-9 {
        u.x.abs() / u.y.abs()
    } else {
        0.0
    };
    let above_side = if n.x != 0.0 { n.x.signum() } else { -1.0 };

    if let Some(label) = arrow.above_label.as_ref().filter(|t| !t.is_empty()) {
        let mut style = RichTextStyle::arimo(ARROW_LABEL_SIZE_PT);
        if steep {
            style.align = if above_side > 0.0 {
                TextAlign::Left
            } else {
                TextAlign::Right
            };
            let mut shaped = ctx.shape(label, &style);
            let ext = shaped.extent();
            let pb = shaped.placement_box();
            if !ext.is_empty() {
                let ext_h = (ext.max_y - ext.min_y).max(0.0);
                let clearance =
                    half_thick + gap + arrow.above_offset_pt.max(0.0) + ext_h * 0.5 * slope_ratio;
                let dx = if above_side > 0.0 {
                    label_mid.x + clearance - ext.min_x
                } else {
                    label_mid.x - clearance - ext.max_x
                };
                let cy = if pb.is_empty() {
                    ext.center().y
                } else {
                    pb.center().y
                };
                shaped.translate(Vec2::new(dx, label_mid.y - cy));
                bounds = bounds.union(out.text_in(shaped, &mut group));
            }
        } else {
            style.align = TextAlign::Center;
            let mut shaped = ctx.shape(label, &style);
            let bottom = if shaped.ink.is_empty() {
                shaped.cap_box.max_y
            } else {
                shaped.ink.max_y
            };
            let target = label_mid.y - half_thick - gap - arrow.above_offset_pt.max(0.0);
            shaped.translate(Vec2::new(label_mid.x, target - bottom));
            bounds = bounds.union(out.text_in(shaped, &mut group));
        }
    }
    if let Some(label) = arrow.below_label.as_ref().filter(|t| !t.is_empty()) {
        let mut style = RichTextStyle::arimo(ARROW_LABEL_SIZE_PT);
        if steep {
            let below_side = -above_side;
            style.align = if below_side > 0.0 {
                TextAlign::Left
            } else {
                TextAlign::Right
            };
            let mut shaped = ctx.shape(label, &style);
            let ext = shaped.extent();
            let pb = shaped.placement_box();
            if !ext.is_empty() {
                let ext_h = (ext.max_y - ext.min_y).max(0.0);
                let clearance =
                    half_thick + gap + arrow.below_offset_pt.max(0.0) + ext_h * 0.5 * slope_ratio;
                let dx = if below_side > 0.0 {
                    label_mid.x + clearance - ext.min_x
                } else {
                    label_mid.x - clearance - ext.max_x
                };
                let cy = if pb.is_empty() {
                    ext.center().y
                } else {
                    pb.center().y
                };
                shaped.translate(Vec2::new(dx, label_mid.y - cy));
                bounds = bounds.union(out.text_in(shaped, &mut group));
            }
        } else {
            style.align = TextAlign::Center;
            let mut shaped = ctx.shape(label, &style);
            let top = if shaped.ink.is_empty() {
                shaped.cap_box.min_y
            } else {
                shaped.ink.min_y
            };
            let target = label_mid.y + half_thick + gap + arrow.below_offset_pt.max(0.0);
            shaped.translate(Vec2::new(label_mid.x, target - top));
            bounds = bounds.union(out.text_in(shaped, &mut group));
        }
    }

    if !group.is_empty() {
        out.arrow_groups.push(group);
    }
    out.hit(HitKind::Arrow, arrow.id.to_string(), bounds, s, e);
}

/// Lays out one rich-text box (optional padded background fill in the backdrop layer).
pub(crate) fn layout_text_box(ctx: &mut SchemeCtx<'_>, out: &mut SchemeLayer, tb: &TextBox) {
    let p = to_display(tb.pos);
    let mut style = RichTextStyle::arimo(tb.font_size_pt.max(1.0));
    style.align = tb.align;
    let mut shaped = ctx.shape(&tb.content, &style);
    let pb = shaped.placement_box();
    let cy = if pb.is_empty() { 0.0 } else { pb.center().y };
    shaped.translate(Vec2::new(p.x, p.y - cy));
    let extent = shaped.extent();
    let mut bounds = extent;
    let group_id = format!("text_{}", tb.id.raw());
    let mut group = SemanticGroup::new(group_id.clone(), SemanticGroupKind::TextBox);
    if let Some(bg) = tb.bg_fill_hex.as_deref().and_then(parse_hex_rgba)
        && !extent.is_empty()
    {
        let r = extent.inflate(tb.padding_pt.max(0.0));
        let pts = rect_points(r);
        bounds = bounds.union(out.fill(Layer::Backdrop, &pts, bg));
        out.vpath(
            DisplayVectorPath {
                layer: VectorPathLayer::Backdrop,
                group_id,
                verbs: polyline_verbs(&pts, true),
                fill_rgba: Some(bg),
                stroke_rgba: None,
                stroke_width_pt: 0.0,
                stroke_cap: LineCap::Round,
                dashed: false,
            },
            &mut group,
        );
    }
    out.text_in(shaped, &mut group);
    if !group.is_empty() {
        out.text_groups.push(group);
    }
    out.hit(
        HitKind::TextBox,
        tb.id.to_string(),
        bounds,
        p,
        Vec2::new(0.0, 0.0),
    );
}

fn rect_points(r: Rect) -> [Vec2; 4] {
    [
        Vec2::new(r.min_x, r.min_y),
        Vec2::new(r.max_x, r.min_y),
        Vec2::new(r.max_x, r.max_y),
        Vec2::new(r.min_x, r.max_y),
    ]
}

fn display_rect(min: Point2D, max: Point2D) -> Rect {
    let a = to_display(min);
    let b = to_display(max);
    Rect::new(a.x.min(b.x), a.y.min(b.y), a.x.max(b.x), a.y.max(b.y))
}

/// Builds a rounded-rectangle outline with explicit top-edge endpoints `(top_l, top_r)` and
/// the clockwise side/bottom polyline `rest` running from `top_r` around TR/right/BR/bottom/BL/
/// left/TL back to `top_l`. `rad` must already be clamped to `[0, 0.5 * min(w, h)]`.
fn rounded_rect_parts(r: Rect, rad: f64) -> (Vec2, Vec2, Vec<Vec2>) {
    let top_l = Vec2::new(r.min_x + rad, r.min_y);
    let top_r = Vec2::new(r.max_x - rad, r.min_y);
    let mut rest = vec![top_r];
    let corner = |pts: &mut Vec<Vec2>, c: Vec2, a0: f64| {
        if rad > 1e-6 {
            pts.extend(
                arc_points(c, rad, a0, a0 + FRAC_PI_2, 8)
                    .into_iter()
                    .skip(1),
            );
        }
    };
    corner(
        &mut rest,
        Vec2::new(r.max_x - rad, r.min_y + rad),
        -FRAC_PI_2,
    );
    rest.push(Vec2::new(r.max_x, r.max_y - rad));
    corner(&mut rest, Vec2::new(r.max_x - rad, r.max_y - rad), 0.0);
    rest.push(Vec2::new(r.min_x + rad, r.max_y));
    corner(&mut rest, Vec2::new(r.min_x + rad, r.max_y - rad), FRAC_PI_2);
    rest.push(Vec2::new(r.min_x, r.min_y + rad));
    corner(&mut rest, Vec2::new(r.min_x + rad, r.min_y + rad), PI);
    rest.push(top_l);
    rest.dedup_by(|a, b| a.sub(*b).length() < 1e-9);
    (top_l, top_r, rest)
}

/// Lays out one framing shape (callout box, header bar, or arc bracket).
pub(crate) fn layout_shape(ctx: &mut SchemeCtx<'_>, out: &mut SchemeLayer, shape: &SchemeShape) {
    let mut bounds = Rect::empty();
    let anchor;
    let group_id = format!("shape_{}", shape.id.raw());
    let mut group = SemanticGroup::new(group_id.clone(), SemanticGroupKind::Shape);
    match &shape.kind {
        SchemeShapeKind::CalloutBox {
            min,
            max,
            stroke_hex,
            fill_hex,
            stroke_width_pt,
            corner_radius_pt,
            top_badge,
        } => {
            let r = display_rect(*min, *max);
            let box_w = r.max_x - r.min_x;
            let box_h = r.max_y - r.min_y;
            if !box_w.is_finite() || !box_h.is_finite() || box_w < 1e-6 || box_h < 1e-6 {
                return;
            }
            anchor = Vec2::new(r.min_x, r.min_y);
            let rad = corner_radius_pt.clamp(0.0, 0.5 * box_w.min(box_h));
            let (top_l, top_r, rest) = rounded_rect_parts(r, rad);
            if rest.len() < 2 {
                return;
            }
            let fill_opt = fill_hex.as_deref().and_then(parse_hex_rgba);
            if let Some(fill) = fill_opt {
                let mut fill_pts = rest.clone();
                if fill_pts.len() > 3
                    && let (Some(&first), Some(&last)) = (fill_pts.first(), fill_pts.last())
                    && first.sub(last).length() < 1e-9
                {
                    fill_pts.pop();
                }
                bounds = bounds.union(out.fill(Layer::Backdrop, &fill_pts, fill));
            }
            let stroke = hex_or(Some(stroke_hex), INK);
            let mut gap: Option<(f64, f64)> = None;
            if let Some(badge) = top_badge.as_ref().filter(|t| !t.is_empty()) {
                let mut style = RichTextStyle::arimo(CALLOUT_BADGE_SIZE_PT);
                style.color_rgba = stroke;
                let mut shaped = ctx.shape(badge, &style);
                let pb = shaped.placement_box();
                if !pb.is_empty() {
                    let x0 = r.min_x + rad + 7.0;
                    shaped.translate(Vec2::new(x0 - pb.min_x, r.min_y - pb.center().y));
                    let ext = shaped.extent();
                    gap = Some((ext.min_x - 3.0, ext.max_x + 3.0));
                    bounds = bounds.union(out.text_in(shaped, &mut group));
                }
            }
            let has_stroke = stroke_width_pt.is_finite() && *stroke_width_pt > 0.0;
            if has_stroke {
                let sw = *stroke_width_pt;
                bounds = bounds.union(out.polyline(Layer::Backdrop, &rest, sw, stroke, false));
                if top_r.x - top_l.x > 1e-3 {
                    match gap {
                        Some((g0, g1)) => {
                            if g0 > top_l.x + 1e-3 {
                                let b = Vec2::new(g0.min(top_r.x), top_l.y);
                                bounds = bounds.union(out.seg(
                                    Layer::Backdrop,
                                    top_l,
                                    b,
                                    sw,
                                    stroke,
                                    LineCap::Round,
                                ));
                            }
                            if g1 < top_r.x - 1e-3 {
                                let a = Vec2::new(g1.max(top_l.x), top_l.y);
                                bounds = bounds.union(out.seg(
                                    Layer::Backdrop,
                                    a,
                                    top_r,
                                    sw,
                                    stroke,
                                    LineCap::Round,
                                ));
                            }
                        }
                        None => {
                            bounds = bounds.union(out.seg(
                                Layer::Backdrop,
                                top_l,
                                top_r,
                                sw,
                                stroke,
                                LineCap::Round,
                            ));
                        }
                    }
                }
            }
            // Emit compact continuous vector path(s): 1 combined path when no top-badge gap,
            // or 1 fill path + 1 gapped stroke path when a badge breaks the top edge.
            if gap.is_none() && (fill_opt.is_some() || has_stroke) {
                out.vpath(
                    DisplayVectorPath {
                        layer: VectorPathLayer::Backdrop,
                        group_id: group_id.clone(),
                        verbs: rounded_rect_fill_verbs(r, rad),
                        fill_rgba: fill_opt,
                        stroke_rgba: has_stroke.then_some(stroke),
                        stroke_width_pt: if has_stroke { *stroke_width_pt as f32 } else { 0.0 },
                        stroke_cap: LineCap::Round,
                        dashed: false,
                    },
                    &mut group,
                );
            } else {
                if let Some(fill) = fill_opt {
                    out.vpath(
                        DisplayVectorPath {
                            layer: VectorPathLayer::Backdrop,
                            group_id: group_id.clone(),
                            verbs: rounded_rect_fill_verbs(r, rad),
                            fill_rgba: Some(fill),
                            stroke_rgba: None,
                            stroke_width_pt: 0.0,
                            stroke_cap: LineCap::Round,
                            dashed: false,
                        },
                        &mut group,
                    );
                }
                if has_stroke {
                    out.vpath(
                        DisplayVectorPath {
                            layer: VectorPathLayer::Backdrop,
                            group_id: group_id.clone(),
                            verbs: rounded_rect_stroke_verbs(r, rad, gap),
                            fill_rgba: None,
                            stroke_rgba: Some(stroke),
                            stroke_width_pt: *stroke_width_pt as f32,
                            stroke_cap: LineCap::Round,
                            dashed: false,
                        },
                        &mut group,
                    );
                }
            }
        }
        SchemeShapeKind::HeaderBar {
            min,
            max,
            fill_hex,
            text,
        } => {
            let r = display_rect(*min, *max);
            anchor = Vec2::new(r.min_x, r.min_y);
            let fill = hex_or(Some(fill_hex), 0xEEF0_F3FF);
            let pts = rect_points(r);
            bounds = bounds.union(out.fill(Layer::Backdrop, &pts, fill));
            out.vpath(
                DisplayVectorPath {
                    layer: VectorPathLayer::Backdrop,
                    group_id: group_id.clone(),
                    verbs: polyline_verbs(&pts, true),
                    fill_rgba: Some(fill),
                    stroke_rgba: None,
                    stroke_width_pt: 0.0,
                    stroke_cap: LineCap::Round,
                    dashed: false,
                },
                &mut group,
            );
            if !text.is_empty() {
                let h = r.max_y - r.min_y;
                let mut style = RichTextStyle::arimo((h * 0.58).clamp(6.0, 9.0));
                style.color_rgba = if luminance(fill) < 0.45 {
                    0xFFFF_FFFF
                } else {
                    0x1A1A_1AFF
                };
                let mut shaped = ctx.shape(text, &style);
                let pb = shaped.placement_box();
                if !pb.is_empty() {
                    let cy = (r.min_y + r.max_y) * 0.5;
                    shaped.translate(Vec2::new(r.min_x + 4.5 - pb.min_x, cy - pb.center().y));
                    bounds = bounds.union(out.text_in(shaped, &mut group));
                }
            }
        }
        SchemeShapeKind::ArcBracket {
            center,
            radius_pt,
            start_deg,
            end_deg,
            stroke_hex,
            stroke_width_pt,
        } => {
            let c = to_display(*center);
            anchor = c;
            let rad = radius_pt.max(0.0);
            let a0 = -start_deg.to_radians();
            let a1 = -end_deg.to_radians();
            // Model CCW degrees -> display radians (y-down flips the sense of rotation).
            let pts = arc_points(c, rad, a0, a1, 32);
            let stroke = hex_or(Some(stroke_hex), INK);
            let sw = stroke_width_pt.max(0.1);
            bounds = bounds.union(out.polyline(Layer::Backdrop, &pts, sw, stroke, false));
            let mut verbs = Vec::new();
            push_cubic_arc(&mut verbs, c, rad, a0, a1, true);
            out.vpath(
                DisplayVectorPath {
                    layer: VectorPathLayer::Backdrop,
                    group_id: group_id.clone(),
                    verbs,
                    fill_rgba: None,
                    stroke_rgba: Some(stroke),
                    stroke_width_pt: sw as f32,
                    stroke_cap: LineCap::Round,
                    dashed: false,
                },
                &mut group,
            );
        }
    }
    if !group.is_empty() {
        out.shape_groups.push(group);
    }
    out.hit(
        HitKind::Shape,
        shape.id.to_string(),
        bounds,
        anchor,
        Vec2::new(0.0, 0.0),
    );
}

/// Lays out one vector chemistry stamp centered on `stamp.pos`.
pub(crate) fn layout_stamp(ctx: &mut SchemeCtx<'_>, out: &mut SchemeLayer, stamp: &ChemStamp) {
    let c = to_display(stamp.pos);
    let k = if stamp.scale.is_finite() && stamp.scale > 0.0 {
        stamp.scale
    } else {
        1.0
    };
    let mut bounds = Rect::empty();
    let group_id = format!("stamp_{}", stamp.id.raw());
    let mut group = SemanticGroup::new(group_id.clone(), SemanticGroupKind::Stamp);
    match stamp.kind {
        ChemStampKind::RadicalDot => {
            let color = hex_or(stamp.color.as_deref(), INK);
            let r = 1.1 * k;
            bounds = out.fill(Layer::Front, &circle_points(c, r, 20), color);
            let mut verbs = Vec::new();
            push_circle_verbs(&mut verbs, c, r);
            out.vpath(
                DisplayVectorPath {
                    layer: VectorPathLayer::Front,
                    group_id: group_id.clone(),
                    verbs,
                    fill_rgba: Some(color),
                    stroke_rgba: None,
                    stroke_width_pt: 0.0,
                    stroke_cap: LineCap::Round,
                    dashed: false,
                },
                &mut group,
            );
        }
        ChemStampKind::PlusSign | ChemStampKind::MinusSign => {
            let color = hex_or(stamp.color.as_deref(), INK);
            let h = 3.6 * k;
            let w = 0.85 * k;
            let a = c.sub(Vec2::new(h, 0.0));
            let b = c.add(Vec2::new(h, 0.0));
            bounds = bounds.union(out.seg(Layer::Front, a, b, w, color, LineCap::Butt));
            let mut verbs = vec![PathVerb::MoveTo(pt32(a)), PathVerb::LineTo(pt32(b))];
            if stamp.kind == ChemStampKind::PlusSign {
                let va = c.sub(Vec2::new(0.0, h));
                let vb = c.add(Vec2::new(0.0, h));
                bounds = bounds.union(out.seg(Layer::Front, va, vb, w, color, LineCap::Butt));
                verbs.push(PathVerb::MoveTo(pt32(va)));
                verbs.push(PathVerb::LineTo(pt32(vb)));
            }
            out.vpath(
                DisplayVectorPath {
                    layer: VectorPathLayer::Front,
                    group_id: group_id.clone(),
                    verbs,
                    fill_rgba: None,
                    stroke_rgba: Some(color),
                    stroke_width_pt: w as f32,
                    stroke_cap: LineCap::Butt,
                    dashed: false,
                },
                &mut group,
            );
        }
        ChemStampKind::DeltaHeat => {
            let color = hex_or(stamp.color.as_deref(), INK);
            let side = 7.0 * k;
            let h = side * 3.0_f64.sqrt() * 0.5;
            // Centroid-centered equilateral triangle, apex up.
            let pts = [
                Vec2::new(c.x, c.y - h * 2.0 / 3.0),
                Vec2::new(c.x + side * 0.5, c.y + h / 3.0),
                Vec2::new(c.x - side * 0.5, c.y + h / 3.0),
            ];
            let fill_opt = stamp.fill_hex.as_deref().and_then(parse_hex_rgba);
            if let Some(fill) = fill_opt {
                out.fill(Layer::Backdrop, &pts, fill);
                out.vpath(
                    DisplayVectorPath {
                        layer: VectorPathLayer::Backdrop,
                        group_id: group_id.clone(),
                        verbs: polyline_verbs(&pts, true),
                        fill_rgba: Some(fill),
                        stroke_rgba: None,
                        stroke_width_pt: 0.0,
                        stroke_cap: LineCap::Round,
                        dashed: false,
                    },
                    &mut group,
                );
            }
            let sw = 0.8 * k;
            bounds = bounds.union(out.polyline(Layer::Front, &pts, sw, color, true));
            out.vpath(
                DisplayVectorPath {
                    layer: VectorPathLayer::Front,
                    group_id: group_id.clone(),
                    verbs: polyline_verbs(&pts, true),
                    fill_rgba: None,
                    stroke_rgba: Some(color),
                    stroke_width_pt: sw as f32,
                    stroke_cap: LineCap::Round,
                    dashed: false,
                },
                &mut group,
            );
        }
        ChemStampKind::PhotoCatCycle => {
            let color = hex_or(stamp.color.as_deref(), 0x2F7B_D3FF);
            let r = 7.0 * k;
            let fill = stamp
                .fill_hex
                .as_deref()
                .and_then(parse_hex_rgba)
                .unwrap_or_else(|| with_opacity(color, 0.12));
            bounds = bounds.union(out.fill(Layer::Backdrop, &circle_points(c, r, 48), fill));
            let mut disc_verbs = Vec::new();
            push_circle_verbs(&mut disc_verbs, c, r);
            out.vpath(
                DisplayVectorPath {
                    layer: VectorPathLayer::Backdrop,
                    group_id: group_id.clone(),
                    verbs: disc_verbs,
                    fill_rgba: Some(fill),
                    stroke_rgba: None,
                    stroke_width_pt: 0.0,
                    stroke_cap: LineCap::Round,
                    dashed: false,
                },
                &mut group,
            );
            // Clockwise (display) circular arrow from 115 deg to 425 deg leaving a gap at top-left.
            let a0 = (-60.0_f64).to_radians();
            let a1 = (235.0_f64).to_radians();
            let arc = arc_points(c, r, a0, a1, 40);
            let w = 0.9 * k;
            bounds = bounds.union(out.polyline(Layer::Front, &arc, w, color, false));
            let mut arc_v = Vec::new();
            push_cubic_arc(&mut arc_v, c, r, a0, a1, true);
            out.vpath(
                DisplayVectorPath {
                    layer: VectorPathLayer::Front,
                    group_id: group_id.clone(),
                    verbs: arc_v,
                    fill_rgba: None,
                    stroke_rgba: Some(color),
                    stroke_width_pt: w as f32,
                    stroke_cap: LineCap::Round,
                    dashed: false,
                },
                &mut group,
            );
            let tip = arc[arc.len() - 1];
            let tangent = Vec2::new(-a1.sin(), a1.cos());
            let (hl, hw) = (3.0 * k, 1.35 * k);
            // Pull the tip slightly forward along the tangent so the head sits on the arc end.
            let tip = tip.add(tangent.scale(hl * 0.55));
            let (hr, pidx) =
                out.fill_idx(Layer::Front, &barbed_head(tip, tangent, hl, hw), color);
            bounds = bounds.union(hr);
            if let Some(i) = pidx {
                group.polygon_indices.push(i);
            }
            let label = stamp.label.as_deref().unwrap_or("PC");
            let mut style = RichTextStyle::arimo(5.8 * k);
            style.force_bold = true;
            style.align = TextAlign::Center;
            style.color_rgba = darken(color, 0.55);
            let mut shaped = ctx.shape(&RichText::from_markup(label), &style);
            let pb = shaped.placement_box();
            if !pb.is_empty() {
                // Shrink to fit inside the ring.
                let max_w = r * 1.45;
                if pb.max_x - pb.min_x > max_w {
                    style.size_pt *= max_w / (pb.max_x - pb.min_x);
                    shaped = ctx.shape(&RichText::from_markup(label), &style);
                }
                let pb = shaped.placement_box();
                shaped.translate(c.sub(pb.center()));
                bounds = bounds.union(out.text_in(shaped, &mut group));
            }
        }
        ChemStampKind::LightbulbHv => {
            let color = hex_or(stamp.color.as_deref(), 0x2B2B_2BFF);
            let w = 0.75 * k;
            let br = 3.4 * k;
            let bc = c.add(Vec2::new(0.0, -1.6 * k));
            // Bulb: ~290 deg arc open at the bottom, joined to a tapered neck.
            let a_open = 55.0_f64.to_radians();
            let start = FRAC_PI_2 + a_open; // lower-left
            let end = FRAC_PI_2 - a_open + TAU; // lower-right (going through the top)
            let mut bulb = arc_points(bc, br, start, end, 36);
            let neck_y = bc.y + br * 1.28;
            let neck_l = Vec2::new(c.x - 1.55 * k, neck_y);
            let neck_r = Vec2::new(c.x + 1.55 * k, neck_y);
            bulb.insert(0, neck_l);
            bulb.push(neck_r);
            let mut bulb_stroke_verbs = vec![PathVerb::MoveTo(pt32(neck_l))];
            push_cubic_arc(&mut bulb_stroke_verbs, bc, br, start, end, false);
            bulb_stroke_verbs.push(PathVerb::LineTo(pt32(neck_r)));
            let fill_opt = stamp.fill_hex.as_deref().and_then(parse_hex_rgba);
            if let Some(fill) = fill_opt {
                out.fill(Layer::Backdrop, &bulb, fill);
                let mut bulb_fill_verbs = bulb_stroke_verbs.clone();
                bulb_fill_verbs.push(PathVerb::Close);
                out.vpath(
                    DisplayVectorPath {
                        layer: VectorPathLayer::Backdrop,
                        group_id: group_id.clone(),
                        verbs: bulb_fill_verbs,
                        fill_rgba: Some(fill),
                        stroke_rgba: None,
                        stroke_width_pt: 0.0,
                        stroke_cap: LineCap::Round,
                        dashed: false,
                    },
                    &mut group,
                );
            }
            bounds = bounds.union(out.polyline(Layer::Front, &bulb, w, color, false));
            out.vpath(
                DisplayVectorPath {
                    layer: VectorPathLayer::Front,
                    group_id: group_id.clone(),
                    verbs: bulb_stroke_verbs,
                    fill_rgba: None,
                    stroke_rgba: Some(color),
                    stroke_width_pt: w as f32,
                    stroke_cap: LineCap::Round,
                    dashed: false,
                },
                &mut group,
            );
            // Screw base + rounded cap + light rays share width `w` & `color` -> combine into
            // a single multi-subpath continuous `<path>`!
            let mut detail_verbs = Vec::new();
            for (i, dy) in [0.85_f64, 1.75].iter().enumerate() {
                let inset = 0.12 * k * i as f64;
                let y = neck_y + dy * k;
                let a = Vec2::new(neck_l.x + inset, y);
                let b = Vec2::new(neck_r.x - inset, y);
                bounds = bounds.union(out.seg(Layer::Front, a, b, w, color, LineCap::Round));
                detail_verbs.push(PathVerb::MoveTo(pt32(a)));
                detail_verbs.push(PathVerb::LineTo(pt32(b)));
            }
            let cap_c = Vec2::new(c.x, neck_y + 2.45 * k);
            bounds = bounds.union(out.polyline(
                Layer::Front,
                &arc_points(cap_c, 0.75 * k, 0.0, PI, 10),
                w,
                color,
                false,
            ));
            push_cubic_arc(&mut detail_verbs, cap_c, 0.75 * k, 0.0, PI, true);
            // Light rays.
            for deg in [-90.0_f64, -45.0, -135.0, 0.0, 180.0] {
                let d = Vec2::new(deg.to_radians().cos(), deg.to_radians().sin());
                let a = bc.add(d.scale(br + 1.2 * k));
                let b = bc.add(d.scale(br + 2.7 * k));
                bounds = bounds.union(out.seg(Layer::Front, a, b, w, color, LineCap::Round));
                detail_verbs.push(PathVerb::MoveTo(pt32(a)));
                detail_verbs.push(PathVerb::LineTo(pt32(b)));
            }
            out.vpath(
                DisplayVectorPath {
                    layer: VectorPathLayer::Front,
                    group_id: group_id.clone(),
                    verbs: detail_verbs,
                    fill_rgba: None,
                    stroke_rgba: Some(color),
                    stroke_width_pt: w as f32,
                    stroke_cap: LineCap::Round,
                    dashed: false,
                },
                &mut group,
            );
            // Filament zig-zag inside the bulb (narrower stroke).
            let fz = [
                Vec2::new(c.x - 1.1 * k, neck_y - 0.2 * k),
                Vec2::new(c.x - 0.9 * k, bc.y + 0.2 * k),
                Vec2::new(c.x - 0.3 * k, bc.y - 0.5 * k),
                Vec2::new(c.x + 0.3 * k, bc.y + 0.2 * k),
                Vec2::new(c.x + 0.9 * k, bc.y - 0.5 * k),
                Vec2::new(c.x + 1.1 * k, neck_y - 0.2 * k),
            ];
            bounds = bounds.union(out.polyline(Layer::Front, &fz, w * 0.7, color, false));
            out.vpath(
                DisplayVectorPath {
                    layer: VectorPathLayer::Front,
                    group_id: group_id.clone(),
                    verbs: polyline_verbs(&fz, false),
                    fill_rgba: None,
                    stroke_rgba: Some(color),
                    stroke_width_pt: (w * 0.7) as f32,
                    stroke_cap: LineCap::Round,
                    dashed: false,
                },
                &mut group,
            );
            if let Some(label) = stamp.label.as_deref().filter(|l| !l.is_empty()) {
                let mut style = RichTextStyle::arimo(5.5 * k.max(0.8));
                style.align = TextAlign::Center;
                style.color_rgba = color;
                let mut shaped = ctx.shape(&RichText::from_markup(label), &style);
                let pb = shaped.placement_box();
                if !pb.is_empty() {
                    shaped.translate(Vec2::new(c.x, cap_c.y + 1.8 * k - pb.min_y));
                    bounds = bounds.union(out.text_in(shaped, &mut group));
                }
            }
        }
    }
    if !group.is_empty() {
        out.stamp_groups.push(group);
    }
    out.hit(
        HitKind::Stamp,
        stamp.id.to_string(),
        bounds,
        c,
        Vec2::new(k, 0.0),
    );
}

fn darken(rgba: u32, f: f64) -> u32 {
    let ch =
        |shift: u32| -> u32 { ((f64::from((rgba >> shift) & 0xFF) * f).round() as u32).min(255) };
    (ch(24) << 24) | (ch(16) << 16) | (ch(8) << 8) | (rgba & 0xFF)
}

/// Orders ring vertices by angle around their centroid.
fn ordered_ring(points: &[Vec2]) -> (Vec<Vec2>, Vec2) {
    let n = points.len().max(1) as f64;
    let c = points
        .iter()
        .fold(Vec2::new(0.0, 0.0), |acc, p| acc.add(*p))
        .scale(1.0 / n);
    let mut pts = points.to_vec();
    pts.sort_by(|a, b| {
        let ta = (a.y - c.y).atan2(a.x - c.x);
        let tb = (b.y - c.y).atan2(b.x - c.x);
        ta.total_cmp(&tb)
    });
    (pts, c)
}

/// Lays out one translucent ring fill strictly behind bonds.
pub(crate) fn layout_ring_fill(
    out: &mut SchemeLayer,
    rf: &RingFill,
    atom_pos: &BTreeMap<AtomId, Vec2>,
    mol_group: Option<&mut SemanticGroup>,
) {
    let pts: Vec<Vec2> = rf
        .atom_ids
        .iter()
        .filter_map(|id| atom_pos.get(id).copied())
        .collect();
    if pts.len() < 3 {
        return;
    }
    let (ordered, _) = ordered_ring(&pts);
    let color = with_opacity(
        hex_or(Some(&rf.fill_hex), 0x9CA3_AFFF),
        f64::from(rf.opacity),
    );
    let (_, pidx) = out.fill_idx(Layer::Backdrop, &ordered, color);
    if let (Some(g), Some(i)) = (mol_group, pidx) {
        g.backdrop_polygon_indices.push(i);
    }
}

/// Computes the unclipped `(ext, end, rail_offsets)` geometry of a Markush ring-crossing bond
/// in display space (`pt`, y-down) so both layout and label collision scoring share identical rails.
pub(crate) fn ring_crossing_bond_geometry(
    rcb: &RingCrossingBond,
    atom_pos: &BTreeMap<AtomId, Vec2>,
    dbl_sep: f64,
) -> Option<(Vec2, Vec2, Vec<Vec2>)> {
    let &ext = atom_pos.get(&rcb.external_atom)?;
    let ring: Vec<Vec2> = rcb
        .ring_atom_ids
        .iter()
        .filter_map(|id| atom_pos.get(id).copied())
        .collect();
    if ring.len() < 3 {
        return None;
    }
    let (ordered, centroid) = ordered_ring(&ring);
    let mut t_edge = 0.0_f64;
    for i in 0..ordered.len() {
        let a = ordered[i];
        let b = ordered[(i + 1) % ordered.len()];
        if let Some((t, _)) = crate::geom::segment_intersection(ext, centroid, a, b) {
            t_edge = t_edge.max(t);
        }
    }
    let edge_pt = ext.lerp(centroid, t_edge);
    let end = edge_pt.lerp(centroid, 0.4);
    let dir = end.sub(ext);
    if dir.length() < 0.5 {
        return None;
    }
    let n = dir.normalized().left_normal();
    let offsets: &[f64] = match rcb.order {
        BondOrder::Double | BondOrder::Aromatic => &[-0.5, 0.5],
        BondOrder::Triple => &[-1.0, 0.0, 1.0],
        BondOrder::Quadruple => &[-1.5, -0.5, 0.5, 1.5],
        BondOrder::Single => &[0.0],
    };
    let rail_offsets = offsets.iter().map(|&o| n.scale(o * dbl_sep)).collect();
    Some((ext, end, rail_offsets))
}

/// Lays out one Markush ring-crossing bond from `external_atom` into the ring interior.
#[allow(clippy::too_many_arguments)]
pub(crate) fn layout_ring_crossing_bond(
    out: &mut SchemeLayer,
    rcb: &RingCrossingBond,
    atom_pos: &BTreeMap<AtomId, Vec2>,
    label_margin_boxes: &BTreeMap<AtomId, Rect>,
    ext_badge_r: Option<f64>,
    plain_w: f64,
    dbl_sep: f64,
    mol_group: Option<&mut SemanticGroup>,
) {
    let Some((ext, end, rail_offsets)) = ring_crossing_bond_geometry(rcb, atom_pos, dbl_sep) else {
        return;
    };
    let mut start = ext;
    if let Some(mbox) = label_margin_boxes.get(&rcb.external_atom)
        && let Some((_, exit_t)) = mbox.segment_overlap(ext, end)
    {
        start = ext.lerp(end, exit_t);
    }
    if end.sub(start).length() < 0.5 {
        return;
    }
    let color = hex_or(rcb.color.as_deref(), INK);
    let lines_start = out.lines.len();
    for off in rail_offsets {
        out.seg(
            Layer::Front,
            start.add(off),
            end.add(off),
            plain_w,
            color,
            LineCap::Round,
        );
    }
    if let Some(r) = ext_badge_r {
        let mut tail = out.lines.split_off(lines_start);
        clip_lines_outside_circle(&mut tail, ext, r);
        out.lines.extend(tail);
    }
    if let Some(g) = mol_group {
        for idx in lines_start..out.lines.len() {
            g.line_indices.push(out.line_base + idx);
        }
    }
    let mut bounds = Rect::empty();
    for line in &out.lines[lines_start..] {
        let half = f64::from(line.width_pt) * 0.5;
        bounds = bounds.union(
            Rect::from_point(Vec2::new(f64::from(line.x1), f64::from(line.y1)))
                .include(Vec2::new(f64::from(line.x2), f64::from(line.y2)))
                .inflate(half),
        );
    }
    if !bounds.is_empty() {
        let mid = start.lerp(end, 0.5);
        out.hit(HitKind::Bond, rcb.id.to_string(), bounds, mid, end);
    }
}

/// Lays out per-atom decorations: badge discs (+ centered labels), radical lobes, and
/// radical electron dots.
#[allow(clippy::too_many_arguments)]
pub(crate) fn layout_atom_decorations(
    ctx: &mut SchemeCtx<'_>,
    out: &mut SchemeLayer,
    atom: &SceneAtom,
    pos: Vec2,
    neighbor_dirs: &[Vec2],
    label_tight: Option<Rect>,
    mol_group: &mut SemanticGroup,
) {
    if let Some(badge) = atom.badge.as_ref() {
        layout_badge(ctx, out, badge, pos, mol_group);
    }

    let electrons = atom.radical_electrons.min(2);
    if let Some(lobe) = atom.radical_lobe.as_ref() {
        let d = display_dir_from_model_deg(lobe.angle_deg);
        let n = d.left_normal();
        let gap = label_tight.map_or(1.2, |r| ray_exit_distance(pos, d, &r) + 0.8);
        let base = pos.add(d.scale(gap));
        // Teardrop p-orbital lobe: pointed at the atom, bulbous outward
        // (x = L(1 - cos t)/2, y = W sin t (1 - cos t)/2, t in [0, 2pi)).
        let len = ctx.bond_len * 0.8;
        let half_w = len * 0.62;
        let mut pts = Vec::with_capacity(48);
        for i in 0..48 {
            let t = TAU * (i as f64) / 48.0;
            let x = len * (1.0 - t.cos()) * 0.5;
            let y = half_w * t.sin() * (1.0 - t.cos()) * 0.5;
            pts.push(base.add(d.scale(x)).add(n.scale(y)));
        }
        let color = hex_or(Some(&lobe.color_hex), 0x2F7B_D3FF);
        let opaque = color | 0xFF;
        let fill = with_opacity(opaque, 0.22);
        out.fill(Layer::Backdrop, &pts, fill);
        out.polyline(Layer::Backdrop, &pts, 0.6, opaque, true);
        out.vpath(
            DisplayVectorPath {
                layer: VectorPathLayer::Backdrop,
                group_id: mol_group.id.clone(),
                verbs: polyline_verbs(&pts, true),
                fill_rgba: Some(fill),
                stroke_rgba: Some(opaque),
                stroke_width_pt: 0.6,
                stroke_cap: LineCap::Round,
                dashed: false,
            },
            mol_group,
        );
        if lobe.show_electron {
            let center = base.add(d.scale(len * 0.66));
            let count = electrons.max(1);
            emit_electron_dots(out, center, n, count, mol_group);
        }
    } else if electrons > 0 {
        // Place dot(s) opposite the mean bond direction (or straight up for isolated atoms).
        let mean = neighbor_dirs
            .iter()
            .fold(Vec2::new(0.0, 0.0), |acc, d| acc.add(*d));
        let d = if mean.length() > 0.2 {
            mean.scale(-1.0).normalized()
        } else {
            Vec2::new(0.0, -1.0)
        };
        let dist = label_tight.map_or(3.2, |r| ray_exit_distance(pos, d, &r.inflate(1.35)) + 0.85);
        emit_electron_dots(
            out,
            pos.add(d.scale(dist)),
            d.left_normal(),
            electrons,
            mol_group,
        );
    }
}

fn emit_electron_dots(
    out: &mut SchemeLayer,
    center: Vec2,
    n: Vec2,
    count: u8,
    mol_group: &mut SemanticGroup,
) {
    let mut verbs = Vec::new();
    if count >= 2 {
        for s in [-1.0_f64, 1.0] {
            let dc = center.add(n.scale(s * 1.35));
            out.fill(Layer::Front, &circle_points(dc, 0.95, 20), INK);
            push_circle_verbs(&mut verbs, dc, 0.95);
        }
    } else {
        out.fill(Layer::Front, &circle_points(center, 1.05, 20), INK);
        push_circle_verbs(&mut verbs, center, 1.05);
    }
    out.vpath(
        DisplayVectorPath {
            layer: VectorPathLayer::Front,
            group_id: mol_group.id.clone(),
            verbs,
            fill_rgba: Some(INK),
            stroke_rgba: None,
            stroke_width_pt: 0.0,
            stroke_cap: LineCap::Round,
            dashed: false,
        },
        mol_group,
    );
}

/// Distance from `p` (inside `r`) along unit `d` to the boundary of `r`.
fn ray_exit_distance(p: Vec2, d: Vec2, r: &Rect) -> f64 {
    let far = p.add(d.scale(1000.0));
    r.segment_overlap(p, far).map_or(0.0, |(_, t1)| t1 * 1000.0)
}

fn layout_badge(
    ctx: &mut SchemeCtx<'_>,
    out: &mut SchemeLayer,
    badge: &AtomBadge,
    pos: Vec2,
    mol_group: &mut SemanticGroup,
) {
    let r = badge.radius_pt;
    if !(r.is_finite() && r > 0.0) {
        return;
    }
    let fill = hex_or(Some(&badge.fill_hex), 0x9CA3_AFFF);
    let disc = circle_points(pos, r, 32);
    out.fill(Layer::Backdrop, &disc, fill);
    let stroke_opt = badge.stroke_hex.as_deref().and_then(parse_hex_rgba);
    if let Some(stroke) = stroke_opt {
        out.polyline(Layer::Backdrop, &disc, 0.6, stroke, true);
    }
    let mut verbs = Vec::new();
    push_circle_verbs(&mut verbs, pos, r);
    out.vpath(
        DisplayVectorPath {
            layer: VectorPathLayer::Backdrop,
            group_id: mol_group.id.clone(),
            verbs,
            fill_rgba: Some(fill),
            stroke_rgba: stroke_opt,
            stroke_width_pt: if stroke_opt.is_some() { 0.6 } else { 0.0 },
            stroke_cap: LineCap::Round,
            dashed: false,
        },
        mol_group,
    );
    if let Some(label) = badge.label.as_deref().filter(|l| !l.is_empty()) {
        let default_ink = if luminance(fill) < 0.5 {
            0xFFFF_FFFF
        } else {
            INK
        };
        let mut style = RichTextStyle::arimo((r * 1.05).clamp(3.0, 10.0));
        style.face = FontFace::Arimo;
        style.force_bold = true;
        style.align = TextAlign::Center;
        style.color_rgba = hex_or(badge.label_color_hex.as_deref(), default_ink);
        let text = RichText::from_markup(label);
        let mut shaped = ctx.shape(&text, &style);
        let ink = shaped.ink;
        let max_w = r * 1.5;
        if !ink.is_empty() && ink.max_x - ink.min_x > max_w {
            style.size_pt *= max_w / (ink.max_x - ink.min_x);
            shaped = ctx.shape(&text, &style);
        }
        let pb = shaped.placement_box();
        if !pb.is_empty() {
            shaped.translate(pos.sub(pb.center()));
            out.text_in(shaped, mol_group);
        }
    }
}

/// Removes the parts of every line in `lines` that fall inside the circle `(c, r)` expanded
/// by half the stroke width (`r + line.width_pt * 0.5`) so round caps never poke onto the rim.
pub(crate) fn clip_lines_outside_circle(lines: &mut Vec<DisplayLine>, c: Vec2, r: f64) {
    let mut result = Vec::with_capacity(lines.len());
    for line in lines.drain(..) {
        let eff_r = r + f64::from(line.width_pt).max(0.0) * 0.5;
        let a = Vec2::new(f64::from(line.x1), f64::from(line.y1));
        let b = Vec2::new(f64::from(line.x2), f64::from(line.y2));
        let d = b.sub(a);
        let f = a.sub(c);
        let qa = d.dot(d);
        let qb = 2.0 * f.dot(d);
        let qc = f.dot(f) - eff_r * eff_r;
        let disc = qb * qb - 4.0 * qa * qc;
        if qa < 1e-12 {
            if qc >= 0.0 {
                result.push(line);
            }
            continue;
        }
        if disc <= 0.0 {
            result.push(line);
            continue;
        }
        let sq = disc.sqrt();
        let t0 = ((-qb - sq) / (2.0 * qa)).clamp(0.0, 1.0);
        let t1 = ((-qb + sq) / (2.0 * qa)).clamp(0.0, 1.0);
        for (lo, hi) in [(0.0, t0), (t1, 1.0)] {
            if hi - lo > 1e-4 && d.scale(hi - lo).length() > 0.15 {
                let p = a.lerp(b, lo);
                let q = a.lerp(b, hi);
                result.push(DisplayLine {
                    x1: p.x as f32,
                    y1: p.y as f32,
                    x2: q.x as f32,
                    y2: q.y as f32,
                    ..line.clone()
                });
            }
        }
    }
    *lines = result;
}

/// Unit vector bonded-neighbor directions for `id` in display space.
pub(crate) fn neighbor_dirs(
    id: AtomId,
    neighbors: &BTreeMap<AtomId, Vec<(AtomId, BondId)>>,
    atom_pos: &BTreeMap<AtomId, Vec2>,
) -> Vec<Vec2> {
    let Some(p) = atom_pos.get(&id) else {
        return Vec::new();
    };
    neighbors
        .get(&id)
        .map(|nb| {
            nb.iter()
                .filter_map(|(n, _)| atom_pos.get(n).map(|q| q.sub(*p).normalized()))
                .collect()
        })
        .unwrap_or_default()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn p0_2_push_cubic_arc_clamps_sweep_to_at_most_four_segments() {
        for (a0, a1) in [
            (0.0, 1e9),
            (0.0, -1e9),
            (-1e12, 1e12),
            (0.0, f64::MAX),
            (f64::NAN, 1.0),
            (0.0, f64::INFINITY),
        ] {
            let mut verbs = Vec::new();
            push_cubic_arc(&mut verbs, Vec2::new(0.0, 0.0), 10.0, a0, a1, true);
            let curve_count = verbs
                .iter()
                .filter(|v| matches!(v, PathVerb::CurveTo(_, _, _)))
                .count();
            assert!(
                curve_count <= 4,
                "arc ({a0}, {a1}) produced {curve_count} cubic segments (expected <= 4)"
            );
        }
    }
}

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
use crate::display::{DisplayGlyphRun, DisplayLine, DisplayPolygon, HitEntry, HitKind, LineCap};
use crate::fonts::{FontFace, FontRegistry};
use crate::geom::{Rect, Vec2};
use crate::text::{GlyphOutline, RichTextStyle, ShapedRichText, shape_rich_text};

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
}

/// Shared shaping context and style metrics for scheme layout.
pub(crate) struct SchemeCtx<'a> {
    pub fonts: &'a mut FontRegistry,
    pub layout_cx: &'a mut LayoutContext<()>,
    pub scale_cx: &'a mut ScaleContext,
    pub plain_w: f64,
    pub bond_len: f64,
}

impl SchemeCtx<'_> {
    fn shape(&mut self, text: &RichText, style: &RichTextStyle) -> ShapedRichText {
        shape_rich_text(self.fonts, self.layout_cx, self.scale_cx, text, style)
    }
}

impl SchemeLayer {
    fn seg(
        &mut self,
        layer: Layer,
        a: Vec2,
        b: Vec2,
        width: f64,
        color: u32,
        cap: LineCap,
    ) -> Rect {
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
        match layer {
            Layer::Backdrop => self.backdrop_lines.push(line),
            Layer::Front => self.lines.push(line),
        }
        Rect::from_point(a).include(b).inflate(width * 0.5)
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

    fn fill(&mut self, layer: Layer, pts: &[Vec2], color: u32) -> Rect {
        if pts.len() < 3 {
            return Rect::empty();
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
        match layer {
            Layer::Backdrop => self.backdrop_polygons.push(poly),
            Layer::Front => self.polygons.push(poly),
        }
        r
    }

    fn text(&mut self, shaped: ShapedRichText) -> Rect {
        let r = shaped.extent();
        self.glyph_runs.extend(shaped.glyph_runs);
        self.glyph_outlines.extend(shaped.outlines);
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
    // Label anchor point and half-thickness of the drawn arrow around it.
    let mut label_mid = s.lerp(e, 0.5);
    let mut half_thick = hw;

    match arrow.kind {
        ArrowKind::Straight => {
            if len > hl * 0.6 {
                bounds = bounds.union(out.seg(
                    Layer::Front,
                    s,
                    e.sub(u.scale(hl * 0.6)),
                    w,
                    color,
                    LineCap::Butt,
                ));
            }
            bounds = bounds.union(out.fill(Layer::Front, &barbed_head(e, u, hl, hw), color));
        }
        ArrowKind::Resonance => {
            if len > hl * 1.2 {
                bounds = bounds.union(out.seg(
                    Layer::Front,
                    s.add(u.scale(hl * 0.6)),
                    e.sub(u.scale(hl * 0.6)),
                    w,
                    color,
                    LineCap::Butt,
                ));
            }
            bounds = bounds.union(out.fill(Layer::Front, &barbed_head(e, u, hl, hw), color));
            bounds =
                bounds.union(out.fill(Layer::Front, &barbed_head(s, u.scale(-1.0), hl, hw), color));
        }
        ArrowKind::Equilibrium => {
            let off = (w * 1.2 + 1.0).max(1.6);
            let a0 = s.add(n.scale(off));
            let a1 = e.add(n.scale(off));
            let b0 = e.sub(n.scale(off));
            let b1 = s.sub(n.scale(off));
            bounds = bounds.union(out.seg(Layer::Front, a0, a1, w, color, LineCap::Butt));
            bounds = bounds.union(out.fill(Layer::Front, &harpoon_head(a1, u, hl, hw, 1.0), color));
            bounds = bounds.union(out.seg(Layer::Front, b0, b1, w, color, LineCap::Butt));
            bounds = bounds.union(out.fill(
                Layer::Front,
                &harpoon_head(b1, u.scale(-1.0), hl, hw, 1.0),
                color,
            ));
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
                    bounds = bounds.union(out.seg(Layer::Front, a, b, w, color, LineCap::Butt));
                }
                let barb = e.sub(u.scale(c_hl)).add(n.scale(sign * c_hw));
                bounds = bounds.union(out.seg(Layer::Front, e, barb, w, color, LineCap::Round));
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
            half_thick = head_hw;
        }
        ArrowKind::CurvedMechanism | ArrowKind::CurvedByproduct => {
            let ctrl = arrow
                .control
                .map(to_display)
                .unwrap_or_else(|| s.lerp(e, 0.5).add(n.scale(len * 0.32)));
            let byproduct = arrow.kind == ArrowKind::CurvedByproduct;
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
            for w in samples.windows(2) {
                let seg_len = w[1].sub(w[0]).length();
                if remaining - seg_len <= cut {
                    let keep = (remaining - cut).max(0.0);
                    let p = if seg_len > 1e-9 {
                        w[0].lerp(w[1], keep / seg_len)
                    } else {
                        w[0]
                    };
                    shaft.push(p);
                    head_base = p;
                    break;
                }
                shaft.push(w[1]);
                remaining -= seg_len;
            }
            bounds = bounds.union(out.polyline(Layer::Front, &shaft, w, color, false));
            let hu = e.sub(head_base).normalized();
            let hu = if hu.length() > 0.5 { hu } else { u };
            bounds = bounds.union(out.fill(Layer::Front, &barbed_head(e, hu, hl, hw), color));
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
                bounds = bounds.union(out.text(shaped));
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
            bounds = bounds.union(out.text(shaped));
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
                bounds = bounds.union(out.text(shaped));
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
            bounds = bounds.union(out.text(shaped));
        }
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
    if let Some(bg) = tb.bg_fill_hex.as_deref().and_then(parse_hex_rgba)
        && !extent.is_empty()
    {
        let r = extent.inflate(tb.padding_pt.max(0.0));
        bounds = bounds.union(out.fill(Layer::Backdrop, &rect_points(r), bg));
    }
    out.text(shaped);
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
            if let Some(fill) = fill_hex.as_deref().and_then(parse_hex_rgba) {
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
                    bounds = bounds.union(out.text(shaped));
                }
            }
            if stroke_width_pt.is_finite() && *stroke_width_pt > 0.0 {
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
            bounds = bounds.union(out.fill(Layer::Backdrop, &rect_points(r), fill));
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
                    bounds = bounds.union(out.text(shaped));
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
            // Model CCW degrees -> display radians (y-down flips the sense of rotation).
            let pts = arc_points(
                c,
                radius_pt.max(0.0),
                -start_deg.to_radians(),
                -end_deg.to_radians(),
                32,
            );
            let stroke = hex_or(Some(stroke_hex), INK);
            bounds = bounds.union(out.polyline(
                Layer::Backdrop,
                &pts,
                stroke_width_pt.max(0.1),
                stroke,
                false,
            ));
        }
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
    match stamp.kind {
        ChemStampKind::RadicalDot => {
            let color = hex_or(stamp.color.as_deref(), INK);
            bounds = out.fill(Layer::Front, &circle_points(c, 1.1 * k, 20), color);
        }
        ChemStampKind::PlusSign | ChemStampKind::MinusSign => {
            let color = hex_or(stamp.color.as_deref(), INK);
            let h = 3.6 * k;
            let w = 0.85 * k;
            bounds = bounds.union(out.seg(
                Layer::Front,
                c.sub(Vec2::new(h, 0.0)),
                c.add(Vec2::new(h, 0.0)),
                w,
                color,
                LineCap::Butt,
            ));
            if stamp.kind == ChemStampKind::PlusSign {
                bounds = bounds.union(out.seg(
                    Layer::Front,
                    c.sub(Vec2::new(0.0, h)),
                    c.add(Vec2::new(0.0, h)),
                    w,
                    color,
                    LineCap::Butt,
                ));
            }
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
            if let Some(fill) = stamp.fill_hex.as_deref().and_then(parse_hex_rgba) {
                out.fill(Layer::Backdrop, &pts, fill);
            }
            bounds = bounds.union(out.polyline(Layer::Front, &pts, 0.8 * k, color, true));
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
            // Clockwise (display) circular arrow from 115 deg to 425 deg leaving a gap at top-left.
            let a0 = (-60.0_f64).to_radians();
            let a1 = (235.0_f64).to_radians();
            let arc = arc_points(c, r, a0, a1, 40);
            let w = 0.9 * k;
            bounds = bounds.union(out.polyline(Layer::Front, &arc, w, color, false));
            let tip = arc[arc.len() - 1];
            let tangent = Vec2::new(-a1.sin(), a1.cos());
            let (hl, hw) = (3.0 * k, 1.35 * k);
            // Pull the tip slightly forward along the tangent so the head sits on the arc end.
            let tip = tip.add(tangent.scale(hl * 0.55));
            bounds =
                bounds.union(out.fill(Layer::Front, &barbed_head(tip, tangent, hl, hw), color));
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
                bounds = bounds.union(out.text(shaped));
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
            if let Some(fill) = stamp.fill_hex.as_deref().and_then(parse_hex_rgba) {
                out.fill(Layer::Backdrop, &bulb, fill);
            }
            bounds = bounds.union(out.polyline(Layer::Front, &bulb, w, color, false));
            // Screw base: two threads + rounded cap.
            for (i, dy) in [0.85_f64, 1.75].iter().enumerate() {
                let inset = 0.12 * k * i as f64;
                let y = neck_y + dy * k;
                bounds = bounds.union(out.seg(
                    Layer::Front,
                    Vec2::new(neck_l.x + inset, y),
                    Vec2::new(neck_r.x - inset, y),
                    w,
                    color,
                    LineCap::Round,
                ));
            }
            let cap_c = Vec2::new(c.x, neck_y + 2.45 * k);
            bounds = bounds.union(out.polyline(
                Layer::Front,
                &arc_points(cap_c, 0.75 * k, 0.0, PI, 10),
                w,
                color,
                false,
            ));
            // Filament zig-zag inside the bulb.
            let fz = [
                Vec2::new(c.x - 1.1 * k, neck_y - 0.2 * k),
                Vec2::new(c.x - 0.9 * k, bc.y + 0.2 * k),
                Vec2::new(c.x - 0.3 * k, bc.y - 0.5 * k),
                Vec2::new(c.x + 0.3 * k, bc.y + 0.2 * k),
                Vec2::new(c.x + 0.9 * k, bc.y - 0.5 * k),
                Vec2::new(c.x + 1.1 * k, neck_y - 0.2 * k),
            ];
            bounds = bounds.union(out.polyline(Layer::Front, &fz, w * 0.7, color, false));
            // Light rays.
            let ray_color = color;
            for deg in [-90.0_f64, -45.0, -135.0, 0.0, 180.0] {
                let d = Vec2::new(deg.to_radians().cos(), deg.to_radians().sin());
                let a = bc.add(d.scale(br + 1.2 * k));
                let b = bc.add(d.scale(br + 2.7 * k));
                bounds = bounds.union(out.seg(Layer::Front, a, b, w, ray_color, LineCap::Round));
            }
            if let Some(label) = stamp.label.as_deref().filter(|l| !l.is_empty()) {
                let mut style = RichTextStyle::arimo(5.5 * k.max(0.8));
                style.align = TextAlign::Center;
                style.color_rgba = color;
                let mut shaped = ctx.shape(&RichText::from_markup(label), &style);
                let pb = shaped.placement_box();
                if !pb.is_empty() {
                    shaped.translate(Vec2::new(c.x, cap_c.y + 1.8 * k - pb.min_y));
                    bounds = bounds.union(out.text(shaped));
                }
            }
        }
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
    out.fill(Layer::Backdrop, &ordered, color);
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
) {
    let Some(&ext) = atom_pos.get(&rcb.external_atom) else {
        return;
    };
    let ring: Vec<Vec2> = rcb
        .ring_atom_ids
        .iter()
        .filter_map(|id| atom_pos.get(id).copied())
        .collect();
    if ring.len() < 3 {
        return;
    }
    let (ordered, centroid) = ordered_ring(&ring);
    // Find where the ext -> centroid ray enters the ring polygon.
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
    let mut start = ext;
    if let Some(mbox) = label_margin_boxes.get(&rcb.external_atom)
        && let Some((_, exit_t)) = mbox.segment_overlap(ext, end)
    {
        start = ext.lerp(end, exit_t);
    }
    let dir = end.sub(start);
    if dir.length() < 0.5 {
        return;
    }
    let color = hex_or(rcb.color.as_deref(), INK);
    let n = dir.normalized().left_normal();
    let offsets: &[f64] = match rcb.order {
        BondOrder::Double | BondOrder::Aromatic => &[-0.5, 0.5],
        BondOrder::Triple => &[-1.0, 0.0, 1.0],
        BondOrder::Quadruple => &[-1.5, -0.5, 0.5, 1.5],
        BondOrder::Single => &[0.0],
    };
    let lines_start = out.lines.len();
    for &o in offsets {
        let off = n.scale(o * dbl_sep);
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
) {
    if let Some(badge) = atom.badge.as_ref() {
        layout_badge(ctx, out, badge, pos);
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
        out.fill(Layer::Backdrop, &pts, with_opacity(opaque, 0.22));
        out.polyline(Layer::Backdrop, &pts, 0.6, opaque, true);
        if lobe.show_electron {
            let center = base.add(d.scale(len * 0.66));
            let count = electrons.max(1);
            emit_electron_dots(out, center, n, count);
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
        let dist = label_tight.map_or(3.2, |r| ray_exit_distance(pos, d, &r) + 1.9);
        emit_electron_dots(out, pos.add(d.scale(dist)), d.left_normal(), electrons);
    }
}

fn emit_electron_dots(out: &mut SchemeLayer, center: Vec2, n: Vec2, count: u8) {
    if count >= 2 {
        for s in [-1.0_f64, 1.0] {
            out.fill(
                Layer::Front,
                &circle_points(center.add(n.scale(s * 1.35)), 0.95, 20),
                INK,
            );
        }
    } else {
        out.fill(Layer::Front, &circle_points(center, 1.05, 20), INK);
    }
}

/// Distance from `p` (inside `r`) along unit `d` to the boundary of `r`.
fn ray_exit_distance(p: Vec2, d: Vec2, r: &Rect) -> f64 {
    let far = p.add(d.scale(1000.0));
    r.segment_overlap(p, far).map_or(0.0, |(_, t1)| t1 * 1000.0)
}

fn layout_badge(ctx: &mut SchemeCtx<'_>, out: &mut SchemeLayer, badge: &AtomBadge, pos: Vec2) {
    let r = badge.radius_pt;
    if !(r.is_finite() && r > 0.0) {
        return;
    }
    let fill = hex_or(Some(&badge.fill_hex), 0x9CA3_AFFF);
    let disc = circle_points(pos, r, 32);
    out.fill(Layer::Backdrop, &disc, fill);
    if let Some(stroke) = badge.stroke_hex.as_deref().and_then(parse_hex_rgba) {
        out.polyline(Layer::Backdrop, &disc, 0.6, stroke, true);
    }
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
            out.text(shaped);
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

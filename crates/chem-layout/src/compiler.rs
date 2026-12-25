//! Single authoritative chemical CAD geometry & typography layout compiler.

use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::f64::consts::{FRAC_PI_4, PI, TAU};

use chem_model::{
    AtomId, BondId, BondOrder, BondStereo, DoubleBondOffset, FontWeight, JournalStyle, RichRun,
    RichText, SceneAtom, SceneBond, SceneError, SceneGraph, SuperatomGroup, TextAlign, TextScript,
};
use parley::LayoutContext;
use serde::{Deserialize, Serialize};
use swash::scale::ScaleContext;
use thiserror::Error;

use crate::color::parse_hex_rgba;
use crate::display::{
    DisplayGlyphRun, DisplayLine, DisplayPolygon, DisplayScene, DisplayVectorPath, HitEntry,
    HitKind, LabelBox, LineCap, MIN_LABEL_CLEARANCE_PT, SemanticGroup, SemanticGroupKind,
    VectorPathLayer,
};
use crate::fonts::{FontFace, FontRegistry};
use crate::geom::{
    Rect, Vec2, point_in_polygon, point_segment_distance, polygon_intersects_rect, rect_distance,
    segment_distance_to_polygon, segment_intersection, segment_rect_distance,
    segment_segment_distance, segments_intersect,
};
use crate::rings::{RingCycle, find_small_rings};
use crate::scheme::{
    SchemeCtx, SchemeLayer, clip_lines_outside_circle, layout_arrow, layout_atom_decorations,
    layout_ring_crossing_bond, layout_ring_fill, layout_shape, layout_stamp, layout_text_box,
    neighbor_dirs, ring_crossing_bond_geometry,
};
use crate::text::{
    GlyphOutline, PathVerb, RichTextStyle, ShapedLabel, ShapedRichText, build_atom_label_spans,
    invert_formula_rtl, shape_label_with_options, shape_rich_text_with_options,
};

/// Default publication black RGBA (`#000000FF`).
pub const COLOR_INK_BLACK: u32 = 0x0000_00FF;

/// Canonical 2D NMR `COSY` correlation arc color (emerald green `#16a34a`).
pub const COLOR_CORRELATION_COSY: u32 = 0x16A3_4AFF;
/// Canonical 2D NMR `HMBC` correlation arc color (amber `#d97706`).
pub const COLOR_CORRELATION_HMBC: u32 = 0xD977_06FF;
/// Canonical 2D NMR `NOESY` correlation arc color (violet `#7c3aed`).
pub const COLOR_CORRELATION_NOESY: u32 = 0x7C3A_EDFF;

const fn default_monochrome() -> bool {
    true
}

const fn default_padding_pt() -> f64 {
    6.0
}

const fn default_bracket_pad_pt() -> f64 {
    4.5
}

/// Errors returned by [`compile_scene`].
#[derive(Debug, Error)]
pub enum LayoutError {
    #[error("scene validation failed: {0}")]
    InvalidScene(#[from] SceneError),
}

/// Optional layout parameters controlling color scheme, viewport padding, and
/// on-canvas stereochemical / atom-numbering overlays.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct LayoutOptions {
    /// Strict monochrome ink (default `true` for publication-grade journal figures).
    #[serde(default = "default_monochrome")]
    pub monochrome: bool,
    /// Padding around final content bounding box in `pt`.
    #[serde(default = "default_padding_pt")]
    pub padding_pt: f64,
    /// Render italic CIP stereodescriptors (`(R)`, `(S)`, `(r)`, `(s)`, `(E)`, `(Z)`)
    /// from [`SceneAtom::cip`] and [`SceneBond::cip`] with collision avoidance.
    #[serde(default)]
    pub show_cip_labels: bool,
    /// Render compact atom numbers (`1`, `2`, ...) from [`SceneAtom::atom_number`]
    /// in the clearest open angular bisector (offset opposite CIP when both are shown).
    #[serde(default)]
    pub show_atom_numbers: bool,
}

impl Default for LayoutOptions {
    fn default() -> Self {
        Self {
            monochrome: true,
            padding_pt: 6.0,
            show_cip_labels: false,
            show_atom_numbers: false,
        }
    }
}

/// 2D NMR spin-spin or through-space correlation experiment kind for curved on-canvas overlays.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CorrelationOverlayKind {
    /// Homonuclear scalar coupling (`1H–1H COSY`, green `#16a34a`, solid double-headed arc).
    Cosy,
    /// Heteronuclear multiple-bond correlation (`1H→13C HMBC`, amber `#d97706`, solid single-headed arc).
    Hmbc,
    /// Through-space Nuclear Overhauser Effect (`NOESY`/`ROESY`, violet `#7c3aed`, dashed double-headed arc).
    Noesy,
}

impl CorrelationOverlayKind {
    /// Canonical hex color string for this 2D NMR correlation kind.
    #[must_use]
    pub const fn color_hex(self) -> &'static str {
        match self {
            Self::Cosy => "#16a34a",
            Self::Hmbc => "#d97706",
            Self::Noesy => "#7c3aed",
        }
    }

    /// Packed `0xRRGGBBAA` display color for this 2D NMR correlation kind.
    #[must_use]
    pub const fn color_rgba(self) -> u32 {
        match self {
            Self::Cosy => COLOR_CORRELATION_COSY,
            Self::Hmbc => COLOR_CORRELATION_HMBC,
            Self::Noesy => COLOR_CORRELATION_NOESY,
        }
    }

    /// Short lowercase identifier used in semantic group names.
    #[must_use]
    pub const fn slug(self) -> &'static str {
        match self {
            Self::Cosy => "cosy",
            Self::Hmbc => "hmbc",
            Self::Noesy => "noesy",
        }
    }

    /// Whether the arc carries arrowheads at both ends (`COSY`, `NOESY`) rather than one (`HMBC`).
    #[must_use]
    pub const fn is_bidirectional(self) -> bool {
        matches!(self, Self::Cosy | Self::Noesy)
    }

    /// Whether the arc stroke is dashed (`NOESY` dipolar through-space contact).
    #[must_use]
    pub const fn is_dashed(self) -> bool {
        matches!(self, Self::Noesy)
    }
}

/// One compiled outward-curving 2D NMR correlation arc overlay in display space (`pt`, y-down).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DisplayArrowOverlay {
    /// Source atom ID (`H` donor for directional `HMBC`).
    pub from: AtomId,
    /// Target atom ID (`C` acceptor for directional `HMBC`).
    pub to: AtomId,
    /// Experiment kind (`Cosy`, `Hmbc`, `Noesy`).
    pub kind: CorrelationOverlayKind,
    /// Packed `0xRRGGBBAA` color (`#16a34a` COSY, `#d97706` HMBC, `#7c3aed` NOESY).
    pub color_rgba: u32,
    /// Canonical hex color string (`"#16a34a"`, `"#d97706"`, `"#7c3aed"`).
    pub color_hex: String,
    /// Stroke width in typographic points (`pt`).
    pub stroke_width_pt: f32,
    /// `true` for dashed through-space `NOESY` arcs.
    pub dashed: bool,
    /// `true` for bidirectional (`COSY`, `NOESY`), `false` for directional (`HMBC`).
    pub bidirectional: bool,
    /// Display-space quadratic Bezier start point `[x, y]` (`pt`, y-down), inset from `from`.
    pub start: [f32; 2],
    /// Display-space quadratic Bezier control point `[x, y]` (`pt`, y-down), curving outward from molecule centroid.
    pub control: [f32; 2],
    /// Display-space quadratic Bezier end point `[x, y]` (`pt`, y-down), inset from `to`.
    pub end: [f32; 2],
    /// Continuous quadratic Bezier path primitive for crisp SVG / PDF export.
    pub vector_path: DisplayVectorPath,
    /// Tessellated shaft stroke segments for Canvas2D / BSDS wire rendering.
    pub shaft_lines: Vec<DisplayLine>,
    /// Filled barbed arrowheads (`1` for `HMBC`, `2` for `COSY` / `NOESY`).
    pub arrowheads: Vec<DisplayPolygon>,
}

/// Descriptor for rendering publication square brackets (`[ ... ]_n`, `[ML_4]^{2+}`)
/// around a set of atoms in a [`DisplayScene`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BracketOverlaySpec {
    /// Atoms enclosed by the left and right square brackets.
    pub atom_ids: Vec<AtomId>,
    /// Optional repeat-unit / stoichiometry subscript placed outside the bottom-right corner (e.g., `"n"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub subscript: Option<String>,
    /// Optional complex charge superscript placed outside the top-right corner (e.g., `"2+"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub superscript: Option<String>,
    /// Optional stroke/text color hex (defaults to publication ink black).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub color_hex: Option<String>,
    /// Extra clearance around enclosed atoms/labels in `pt` (defaults to `4.5 pt`).
    #[serde(default = "default_bracket_pad_pt")]
    pub padding_pt: f64,
}

/// Controls optional compilation work such as `swash` vector glyph outline tessellation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CompileOptions {
    /// When `true` (default), tessellates `swash` vector glyph outlines for PDF / outlined SVG.
    /// When `false`, skips `swash` outline tessellation while keeping exact glyph positions,
    /// metrics, bounding box, lines, polygons, backdrops, and hit targets.
    pub include_glyph_outlines: bool,
}

impl Default for CompileOptions {
    fn default() -> Self {
        Self {
            include_glyph_outlines: true,
        }
    }
}

/// Compiles a canonical [`SceneGraph`] under a [`JournalStyle`] into a single authoritative
/// [`DisplayScene`] (`lines`, `polygons`, `glyph_runs`, `glyph_outlines`, `hit_entries`, `label_boxes`).
pub fn compile_scene(
    scene: &SceneGraph,
    style: &JournalStyle,
    fonts: &mut FontRegistry,
    options: LayoutOptions,
) -> Result<DisplayScene, LayoutError> {
    compile_scene_with_options(scene, style, fonts, options, CompileOptions::default())
}

/// Fast outline-free interactive compiler (`include_glyph_outlines: false`), skipping `swash`
/// glyph outline tessellation for responsive live desktop frames.
pub fn compile_scene_interactive(
    scene: &SceneGraph,
    style: &JournalStyle,
    fonts: &mut FontRegistry,
    options: LayoutOptions,
) -> Result<DisplayScene, LayoutError> {
    compile_scene_with_options(
        scene,
        style,
        fonts,
        options,
        CompileOptions {
            include_glyph_outlines: false,
        },
    )
}

/// Compiles a canonical [`SceneGraph`] with explicit [`CompileOptions`].
pub fn compile_scene_with_options(
    scene: &SceneGraph,
    style: &JournalStyle,
    fonts: &mut FontRegistry,
    options: LayoutOptions,
    compile_opts: CompileOptions,
) -> Result<DisplayScene, LayoutError> {
    scene.validate()?;

    let g = &style.geometry;
    let t = &style.typography;
    let ov = &scene.style_overrides;

    let bond_len = ov.fixed_bond_length_pt.unwrap_or(g.fixed_bond_length_pt);
    let plain_w = ov.plain_line_width_pt.unwrap_or(g.plain_line_width_pt);
    let bold_w = ov.bold_wedge_width_pt.unwrap_or(g.bold_wedge_width_pt);
    let hash_step = ov.hash_spacing_pt.unwrap_or(g.hash_spacing_pt);
    let margin = ov.margin_width_pt.unwrap_or(g.margin_width_pt);
    let dbl_spacing_pct = ov
        .double_bond_spacing_pct
        .unwrap_or(g.double_bond_spacing_pct);
    let dbl_sep = bond_len * (dbl_spacing_pct / 100.0);

    let font_family_name = ov
        .atom_font_family
        .as_deref()
        .unwrap_or(t.atom_font_family.as_str());
    let face = FontFace::from_family_name(font_family_name).unwrap_or(FontFace::Arimo);
    let font_size = ov.atom_font_size_pt.unwrap_or(t.atom_font_size_pt);
    let bold_text = matches!(t.atom_font_weight, FontWeight::Bold | FontWeight::SemiBold);

    // Map molfile Y-up coordinates into display space Y-down coordinates (`pt`).
    let mut atom_pos: BTreeMap<AtomId, Vec2> = BTreeMap::new();
    let mut atom_map: BTreeMap<AtomId, &SceneAtom> = BTreeMap::new();
    for atom in &scene.atoms {
        atom_pos.insert(atom.id, Vec2::new(atom.position.x, -atom.position.y));
        atom_map.insert(atom.id, atom);
    }

    // Build adjacency list & collapsed superatom lookup.
    let mut neighbors: BTreeMap<AtomId, Vec<(AtomId, BondId)>> = BTreeMap::new();
    for b in &scene.bonds {
        neighbors.entry(b.begin).or_default().push((b.end, b.id));
        neighbors.entry(b.end).or_default().push((b.begin, b.id));
    }

    let mut collapsed_sup_by_atom: BTreeMap<AtomId, &SuperatomGroup> = BTreeMap::new();
    for sup in &scene.superatoms {
        if sup.collapsed {
            collapsed_sup_by_atom.insert(sup.attachment_atom, sup);
        }
    }

    // Partition atoms into deterministic connected molecular fragments (`mol_1`, `mol_2`, ...).
    let (atom_to_mol, mut mol_groups) = build_molecule_components(scene);

    // Step 1: Shape all visible atom / superatom labels using parley + fontique (+ optional swash),
    // then resolve any label-to-label collisions deterministically (in-place RTL/LTR side-flipping
    // such as `OH <-> HO` / `NH <-> HN` / `NH2 <-> H2N`, with small nudge fallback only if needed).
    let mut layout_cx: LayoutContext<()> = LayoutContext::new();
    let mut scale_cx = ScaleContext::new();
    let mut glyph_runs: Vec<DisplayGlyphRun> = Vec::new();
    let mut glyph_outlines: Vec<GlyphOutline> = Vec::new();
    let mut label_boxes_map: BTreeMap<AtomId, (Rect, Rect)> = BTreeMap::new();
    let mut label_boxes: Vec<LabelBox> = Vec::new();
    let mut placed_labels: Vec<PlacedAtomLabel<'_>> = Vec::new();

    for atom in &scene.atoms {
        let deg = neighbors.get(&atom.id).map_or(0, Vec::len);
        let collapsed_sup = collapsed_sup_by_atom.get(&atom.id).copied();
        let show_label = should_show_atom_label(atom, deg, collapsed_sup.is_some());
        // A labelled badge (`PG`, `R`) replaces the atom label with centered badge text.
        let badge_has_label = atom
            .badge
            .as_ref()
            .is_some_and(|b| b.label.as_deref().is_some_and(|l| !l.is_empty()));
        if !show_label || badge_has_label {
            continue;
        }

        let pos = atom_pos[&atom.id];
        let rtl = decide_rtl(atom.id, pos, &neighbors, &atom_pos, collapsed_sup);
        // Explicit per-atom color always wins; `monochrome` only gates automatic element colors.
        let color = atom
            .color
            .as_deref()
            .and_then(parse_hex_rgba)
            .unwrap_or_else(|| atom_color_rgba(&atom.element, options.monochrome));

        let override_label = collapsed_sup
            .map(|s| s.display_formula.as_str())
            .or(atom.label_override.as_deref());
        let effective_implicit_h = if collapsed_sup.is_some() {
            0
        } else {
            atom.implicit_h
        };
        let can_flip_rtl = if let Some(sup) = collapsed_sup {
            sup.auto_rtl
                && !sup.display_formula.contains(['(', ')'])
                && invert_formula_rtl(&sup.display_formula) != sup.display_formula
        } else if let Some(ov_str) = atom.label_override.as_deref() {
            !ov_str.contains('\n')
                && !ov_str.contains(['(', ')'])
                && invert_formula_rtl(ov_str) != ov_str
        } else {
            effective_implicit_h > 0
        };

        let spans = build_atom_label_spans(
            &atom.element,
            effective_implicit_h,
            atom.formal_charge,
            atom.isotope,
            override_label,
            rtl,
            bold_text,
        );

        let shaped = shape_label_with_options(
            fonts,
            &mut layout_cx,
            &mut scale_cx,
            &spans,
            pos,
            rtl,
            face,
            font_size,
            color,
            compile_opts.include_glyph_outlines,
        );

        placed_labels.push(PlacedAtomLabel {
            atom,
            pos,
            initial_rtl: rtl,
            rtl,
            can_flip_rtl,
            color,
            override_label,
            effective_implicit_h,
            offset: Vec2::new(0.0, 0.0),
            shaped,
        });
    }

    // Step 2: SSSR ring perception (3..=8 rings) for inward double-bond offset, mitering,
    // and accurate non-incident double-bond rail collision avoidance.
    let rings = find_small_rings(&scene.bonds);
    let bond_ring_map = build_bond_ring_lookup(&rings);

    let avoid_clearance = (font_size * 0.22).clamp(MIN_LABEL_CLEARANCE_PT + 0.25, 2.8);
    resolve_atom_label_collisions(
        &mut placed_labels,
        scene,
        &atom_pos,
        &neighbors,
        &bond_ring_map,
        &rings,
        plain_w,
        bold_w,
        dbl_sep,
        margin,
        font_size,
        avoid_clearance,
        face,
        bold_text,
        compile_opts.include_glyph_outlines,
        fonts,
        &mut layout_cx,
        &mut scale_cx,
    );

    for placed in placed_labels {
        let tight = placed.shaped.tight_ink_box;
        let margin_box = tight.inflate(margin);
        label_boxes_map.insert(placed.atom.id, (tight, margin_box));
        label_boxes.push(LabelBox {
            atom_id: placed.atom.id,
            tight_ink: tight.to_f32(),
            margin_box: margin_box.to_f32(),
        });
        let run_start = glyph_runs.len();
        let out_start = glyph_outlines.len();
        glyph_runs.extend(placed.shaped.glyph_runs);
        glyph_outlines.extend(placed.shaped.outlines);
        if let Some(&comp_idx) = atom_to_mol.get(&placed.atom.id) {
            mol_groups[comp_idx]
                .glyph_run_indices
                .extend(run_start..glyph_runs.len());
            mol_groups[comp_idx]
                .glyph_outline_indices
                .extend(out_start..glyph_outlines.len());
        }
    }

    // Collect all tight-ink boxes and safety-inflated clearance boxes for zero-overlap guarantee.
    let mut all_label_rects: Vec<(AtomId, Rect, Rect)> = label_boxes_map
        .iter()
        .map(|(&id, &(tight, mbox))| (id, tight, mbox))
        .collect();

    // Step 3: Detect bridged-ring crossing halos (both explicit `FrontUndercut` and automatic
    // interior crossings between non-adjacent single/double bonds).
    let crossing_blockers = detect_crossing_blockers(
        &scene.bonds,
        &atom_pos,
        &neighbors,
        &bond_ring_map,
        &rings,
        plain_w,
        bold_w,
        dbl_sep,
        margin,
    );

    // Step 4: Emit bond geometry primitives (trimmed strictly against label boxes & crossing halos).
    let mut lines: Vec<DisplayLine> = Vec::new();
    let mut polygons: Vec<DisplayPolygon> = Vec::new();

    for bond in &scene.bonds {
        let p0 = atom_pos[&bond.begin];
        let p1 = atom_pos[&bond.end];
        let dir_raw = p1.sub(p0);
        let len = dir_raw.length();
        if len < 1e-6 {
            continue;
        }
        let lines_start = lines.len();
        let polys_start = polygons.len();
        // Bold highlight bonds use the style's bold width (narrowed for multi-line orders so
        // parallel strokes never merge).
        let plain_w = if bond.bold {
            if matches!(bond.order, BondOrder::Single) {
                bold_w.max(plain_w)
            } else {
                (dbl_sep * 0.5).clamp(plain_w, bold_w.max(plain_w))
            }
        } else {
            plain_w
        };
        let u = dir_raw.scale(1.0 / len);
        let left_n = u.left_normal();

        // Trim main axis against incident begin/end label margin boxes.
        // Never drop `SolidWedge` stereobonds before `emit_solid_wedge`, which clamps dense/bulky
        // endpoint trims to a clean minimum visible tapered wedge length.
        let (a_trim, b_trim) = trim_segment_for_endpoints(
            p0,
            p1,
            label_boxes_map.get(&bond.begin).map(|(_, m)| *m),
            label_boxes_map.get(&bond.end).map(|(_, m)| *m),
        );
        if bond.stereo != BondStereo::SolidWedge && a_trim.sub(b_trim).length() <= 1e-3 {
            continue;
        }
        let (s0, s1) = (a_trim, b_trim);

        let blockers = crossing_blockers
            .get(&bond.id)
            .map(Vec::as_slice)
            .unwrap_or(&[]);

        match bond.stereo {
            BondStereo::SolidWedge => {
                let begin_badge_r = atom_map
                    .get(&bond.begin)
                    .and_then(|a| a.badge.as_ref())
                    .map(|b| b.radius_pt)
                    .filter(|r| r.is_finite() && *r > 0.0);
                let end_badge_r = atom_map
                    .get(&bond.end)
                    .and_then(|a| a.badge.as_ref())
                    .map(|b| b.radius_pt)
                    .filter(|r| r.is_finite() && *r > 0.0);
                emit_solid_wedge(
                    p0,
                    p1,
                    s0,
                    s1,
                    plain_w,
                    bold_w,
                    margin,
                    label_boxes_map.get(&bond.begin).map(|(t, _)| *t),
                    label_boxes_map.get(&bond.end).map(|(t, _)| *t),
                    begin_badge_r,
                    end_badge_r,
                    &all_label_rects,
                    &mut polygons,
                );
            }
            BondStereo::HashedWedge => {
                emit_hashed_wedge(
                    s0,
                    s1,
                    plain_w,
                    bold_w,
                    hash_step,
                    blockers,
                    &all_label_rects,
                    &mut lines,
                );
            }
            BondStereo::Bold => {
                emit_trimmed_line(
                    s0,
                    s1,
                    bold_w,
                    LineCap::Round,
                    false,
                    blockers,
                    &all_label_rects,
                    &mut lines,
                );
            }
            BondStereo::Dashed => {
                emit_trimmed_line(
                    s0,
                    s1,
                    plain_w,
                    LineCap::Butt,
                    true,
                    blockers,
                    &all_label_rects,
                    &mut lines,
                );
            }
            BondStereo::Wavy => {
                emit_wavy_bond(s0, s1, plain_w, bold_w * 0.55, &all_label_rects, &mut lines);
            }
            BondStereo::None | BondStereo::FrontUndercut => match bond.order {
                BondOrder::Single => {
                    emit_trimmed_line(
                        s0,
                        s1,
                        plain_w,
                        LineCap::Round,
                        false,
                        blockers,
                        &all_label_rects,
                        &mut lines,
                    );
                }
                BondOrder::Double => {
                    emit_double_bond(
                        bond,
                        p0,
                        p1,
                        s0,
                        s1,
                        u,
                        left_n,
                        dbl_sep,
                        plain_w,
                        &neighbors,
                        &atom_pos,
                        &label_boxes_map,
                        bond_ring_map.get(&bond.id).copied(),
                        &rings,
                        blockers,
                        &all_label_rects,
                        &mut lines,
                    );
                }
                BondOrder::Aromatic => {
                    emit_trimmed_line(
                        s0,
                        s1,
                        plain_w,
                        LineCap::Round,
                        false,
                        blockers,
                        &all_label_rects,
                        &mut lines,
                    );
                    let side = choose_ring_inward_sign(
                        bond,
                        p0,
                        p1,
                        left_n,
                        bond_ring_map.get(&bond.id).copied(),
                        &rings,
                        &atom_pos,
                    );
                    let off = left_n.scale(side * dbl_sep);
                    let inset = dbl_sep * 0.6;
                    let d0 = s0.add(u.scale(inset)).add(off);
                    let d1 = s1.sub(u.scale(inset)).add(off);
                    if d1.sub(d0).dot(u) > 1e-2 {
                        emit_trimmed_line(
                            d0,
                            d1,
                            plain_w,
                            LineCap::Butt,
                            true,
                            blockers,
                            &all_label_rects,
                            &mut lines,
                        );
                    }
                }
                BondOrder::Triple => {
                    emit_trimmed_line(
                        s0,
                        s1,
                        plain_w,
                        LineCap::Round,
                        false,
                        blockers,
                        &all_label_rects,
                        &mut lines,
                    );
                    let inset_begin = if label_boxes_map.contains_key(&bond.begin) {
                        0.0
                    } else {
                        dbl_sep * 0.35
                    };
                    let inset_end = if label_boxes_map.contains_key(&bond.end) {
                        0.0
                    } else {
                        dbl_sep * 0.35
                    };
                    for sign in [-1.0_f64, 1.0_f64] {
                        let off = left_n.scale(sign * dbl_sep);
                        let a = s0.add(u.scale(inset_begin)).add(off);
                        let b = s1.sub(u.scale(inset_end)).add(off);
                        if b.sub(a).dot(u) > 1e-2 {
                            emit_trimmed_line(
                                a,
                                b,
                                plain_w,
                                LineCap::Round,
                                false,
                                blockers,
                                &all_label_rects,
                                &mut lines,
                            );
                        }
                    }
                }
                BondOrder::Quadruple => {
                    for mult in [-1.5_f64, -0.5, 0.5, 1.5] {
                        let off = left_n.scale(mult * dbl_sep * 0.72);
                        emit_trimmed_line(
                            s0.add(off),
                            s1.add(off),
                            plain_w,
                            LineCap::Round,
                            false,
                            blockers,
                            &all_label_rects,
                            &mut lines,
                        );
                    }
                }
            },
        }

        // Per-bond color / dashed highlight / badge-perimeter clipping post-process.
        if let Some(color) = bond.color.as_deref().and_then(parse_hex_rgba) {
            for line in &mut lines[lines_start..] {
                line.color_rgba = color;
            }
            for poly in &mut polygons[polys_start..] {
                poly.color_rgba = color;
            }
        }
        if bond.dashed_highlight {
            for line in &mut lines[lines_start..] {
                line.dashed = true;
                line.cap = LineCap::Butt;
            }
        }
        for end_atom in [bond.begin, bond.end] {
            if let Some(badge) = atom_map.get(&end_atom).and_then(|a| a.badge.as_ref())
                && badge.radius_pt.is_finite()
                && badge.radius_pt > 0.0
            {
                let mut tail = lines.split_off(lines_start);
                clip_lines_outside_circle(&mut tail, atom_pos[&end_atom], badge.radius_pt);
                lines.extend(tail);
            }
        }
        if let Some(&comp_idx) = atom_to_mol.get(&bond.begin) {
            mol_groups[comp_idx]
                .line_indices
                .extend(lines_start..lines.len());
            mol_groups[comp_idx]
                .polygon_indices
                .extend(polys_start..polygons.len());
        }
    }

    // Step 4a: Explicit formyl/aldehyde `H` rendering (ACS/RSC/Nature organic chemistry convention).
    emit_explicit_aldehyde_hydrogens(
        scene,
        &atom_pos,
        &atom_map,
        &neighbors,
        &collapsed_sup_by_atom,
        &atom_to_mol,
        bond_len,
        plain_w,
        bold_w,
        dbl_sep,
        margin,
        face,
        font_size,
        bold_text,
        compile_opts.include_glyph_outlines,
        fonts,
        &mut layout_cx,
        &mut scale_cx,
        &mut all_label_rects,
        &mut label_boxes,
        &mut lines,
        &polygons,
        &mut glyph_runs,
        &mut glyph_outlines,
        &mut mol_groups,
    );

    // Step 4b: Publication scheme primitives (v0.2+).
    let mut layer = SchemeLayer::with_bases(
        lines.len(),
        polygons.len(),
        glyph_runs.len(),
        glyph_outlines.len(),
    );
    {
        let label_margin: BTreeMap<AtomId, Rect> =
            label_boxes_map.iter().map(|(&id, &(_, m))| (id, m)).collect();
        let mut ctx = SchemeCtx {
            fonts,
            layout_cx: &mut layout_cx,
            scale_cx: &mut scale_cx,
            plain_w,
            bond_len,
            include_glyph_outlines: compile_opts.include_glyph_outlines,
        };
        for shape in &scene.shapes {
            layout_shape(&mut ctx, &mut layer, shape);
        }
        for tb in &scene.text_boxes {
            layout_text_box(&mut ctx, &mut layer, tb);
        }
        for rf in &scene.ring_fills {
            let mg = rf
                .atom_ids
                .first()
                .and_then(|aid| atom_to_mol.get(aid).copied())
                .map(|idx| &mut mol_groups[idx]);
            layout_ring_fill(&mut layer, rf, &atom_pos, mg);
        }
        for rcb in &scene.ring_crossing_bonds {
            let ext_badge_r = atom_map
                .get(&rcb.external_atom)
                .and_then(|a| a.badge.as_ref())
                .map(|b| b.radius_pt)
                .filter(|r| r.is_finite() && *r > 0.0);
            let mg = atom_to_mol
                .get(&rcb.external_atom)
                .copied()
                .map(|idx| &mut mol_groups[idx]);
            layout_ring_crossing_bond(
                &mut layer,
                rcb,
                &atom_pos,
                &label_margin,
                ext_badge_r,
                plain_w,
                dbl_sep,
                mg,
            );
        }
        for arrow in &scene.arrows {
            layout_arrow(&mut ctx, &mut layer, arrow);
        }
        for stamp in &scene.stamps {
            layout_stamp(&mut ctx, &mut layer, stamp);
        }
        for atom in &scene.atoms {
            if atom.badge.is_none() && atom.radical_lobe.is_none() && atom.radical_electrons == 0 {
                continue;
            }
            let dirs = neighbor_dirs(atom.id, &neighbors, &atom_pos);
            if let Some(&comp_idx) = atom_to_mol.get(&atom.id) {
                layout_atom_decorations(
                    &mut ctx,
                    &mut layer,
                    atom,
                    atom_pos[&atom.id],
                    &dirs,
                    label_boxes_map.get(&atom.id).map(|(t, _)| *t),
                    &mut mol_groups[comp_idx],
                );
            }
        }
    }
    let SchemeLayer {
        backdrop_polygons,
        backdrop_lines,
        lines: scheme_lines,
        polygons: scheme_polygons,
        glyph_runs: scheme_runs,
        glyph_outlines: scheme_outlines,
        hit_entries: scheme_hits,
        vector_paths,
        shape_groups,
        arrow_groups,
        stamp_groups,
        text_groups,
        ..
    } = layer;
    lines.extend(scheme_lines);
    polygons.extend(scheme_polygons);
    let scheme_runs_start = glyph_runs.len();
    glyph_runs.extend(scheme_runs);
    glyph_outlines.extend(scheme_outlines);

    // Step 4c: Optional on-canvas CIP stereodescriptors (`(R)`, `(S)`, `(E)`, `(Z)`)
    // and synced atom numbering (`1`, `2`, ...) with strict zero-overlap collision avoidance.
    if options.show_cip_labels || options.show_atom_numbers {
        layout_cip_and_atom_numbers(
            scene,
            options,
            compile_opts.include_glyph_outlines,
            face,
            font_size,
            plain_w,
            dbl_sep,
            margin,
            scheme_runs_start,
            &atom_pos,
            &atom_map,
            &neighbors,
            &bond_ring_map,
            &rings,
            &label_boxes_map,
            &atom_to_mol,
            fonts,
            &mut layout_cx,
            &mut scale_cx,
            &lines,
            &polygons,
            &mut glyph_runs,
            &mut glyph_outlines,
            &mut label_boxes,
            &mut mol_groups,
        );
    }

    // Assemble semantic groups in clean paint order:
    // framing shapes -> molecular fragments -> reaction arrows -> chemistry stamps -> text boxes.
    let mut semantic_groups = Vec::with_capacity(
        shape_groups.len()
            + mol_groups.len()
            + arrow_groups.len()
            + stamp_groups.len()
            + text_groups.len(),
    );
    semantic_groups.extend(shape_groups);
    semantic_groups.extend(mol_groups.into_iter().filter(|g| !g.is_empty()));
    semantic_groups.extend(arrow_groups);
    semantic_groups.extend(stamp_groups);
    semantic_groups.extend(text_groups);

    // Step 5: Compute overall tight bounds and normalize to positive coordinates with padding.
    let mut raw_bounds = Rect::empty();
    for a in &scene.atoms {
        raw_bounds = raw_bounds.include(atom_pos[&a.id]);
    }
    for line in lines.iter().chain(&backdrop_lines) {
        let half = f64::from(line.width_pt) * 0.5;
        raw_bounds = raw_bounds.union(
            Rect::from_point(Vec2::new(f64::from(line.x1), f64::from(line.y1)))
                .include(Vec2::new(f64::from(line.x2), f64::from(line.y2)))
                .inflate(half),
        );
    }
    for poly in polygons.iter().chain(&backdrop_polygons) {
        for pt in &poly.points {
            raw_bounds = raw_bounds.include(Vec2::new(f64::from(pt[0]), f64::from(pt[1])));
        }
    }
    for outline in &glyph_outlines {
        for verb in &outline.verbs {
            let pts: &[[f32; 2]] = match verb {
                PathVerb::MoveTo(p) | PathVerb::LineTo(p) => std::slice::from_ref(p),
                PathVerb::QuadTo(_, p) | PathVerb::CurveTo(_, _, p) => std::slice::from_ref(p),
                PathVerb::Close => &[],
            };
            for p in pts {
                raw_bounds = raw_bounds.include(Vec2::new(f64::from(p[0]), f64::from(p[1])));
            }
        }
    }
    for lb in &label_boxes {
        raw_bounds = raw_bounds.union(lb.tight_ink.to_rect());
    }
    if !compile_opts.include_glyph_outlines {
        for run in &glyph_runs {
            let x0 = f64::from(run.x);
            let y_base = f64::from(run.y);
            let w = f64::from(run.ink_width_pt).max(0.0);
            let h = f64::from(run.font_size_pt);
            raw_bounds = raw_bounds.union(Rect::new(x0, y_base - h * 0.8, x0 + w, y_base + h * 0.25));
        }
    }
    if raw_bounds.is_empty() {
        raw_bounds = Rect::new(0.0, 0.0, 40.0, 30.0);
    }
    let padded_bounds = raw_bounds.inflate(options.padding_pt);

    // Step 6: Build HitIndexBuffer entries (Atom, Bond, Superatom, Label).
    let mut hit_entries: Vec<HitEntry> = Vec::new();
    let atom_hit_r = (bond_len * 0.25).clamp(3.0, 6.0) as f32;
    for atom in &scene.atoms {
        let p = atom_pos[&atom.id];
        let (min_x, min_y, max_x, max_y) = if let Some((tight, _)) = label_boxes_map.get(&atom.id) {
            let f = tight.inflate(1.5).to_f32();
            (f.min_x, f.min_y, f.max_x, f.max_y)
        } else {
            (
                p.x as f32 - atom_hit_r,
                p.y as f32 - atom_hit_r,
                p.x as f32 + atom_hit_r,
                p.y as f32 + atom_hit_r,
            )
        };
        hit_entries.push(HitEntry {
            kind: HitKind::Atom,
            id: atom.id.to_string(),
            min_x,
            min_y,
            max_x,
            max_y,
            anchor_x: p.x as f32,
            anchor_y: p.y as f32,
            aux_x: 0.0,
            aux_y: 0.0,
        });

        if let Some((tight, _)) = label_boxes_map.get(&atom.id) {
            let tf = tight.to_f32();
            hit_entries.push(HitEntry {
                kind: HitKind::Label,
                id: atom.id.to_string(),
                min_x: tf.min_x,
                min_y: tf.min_y,
                max_x: tf.max_x,
                max_y: tf.max_y,
                anchor_x: p.x as f32,
                anchor_y: p.y as f32,
                aux_x: tf.width(),
                aux_y: tf.height(),
            });
        }
    }

    let bond_hit_pad = (plain_w * 2.5).max(2.0) as f32;
    for bond in &scene.bonds {
        let p0 = atom_pos[&bond.begin];
        let p1 = atom_pos[&bond.end];
        let mid = p0.lerp(p1, 0.5);
        hit_entries.push(HitEntry {
            kind: HitKind::Bond,
            id: bond.id.to_string(),
            min_x: (p0.x.min(p1.x) as f32) - bond_hit_pad,
            min_y: (p0.y.min(p1.y) as f32) - bond_hit_pad,
            max_x: (p0.x.max(p1.x) as f32) + bond_hit_pad,
            max_y: (p0.y.max(p1.y) as f32) + bond_hit_pad,
            anchor_x: mid.x as f32,
            anchor_y: mid.y as f32,
            aux_x: p1.x as f32,
            aux_y: p1.y as f32,
        });
    }

    for sup in &scene.superatoms {
        if let Some(p) = atom_pos.get(&sup.attachment_atom) {
            let box_f = label_boxes_map
                .get(&sup.attachment_atom)
                .map(|(tight, _)| tight.inflate(1.5).to_f32())
                .unwrap_or_else(|| {
                    Rect::from_point(*p).inflate(f64::from(atom_hit_r)).to_f32()
                });
            hit_entries.push(HitEntry {
                kind: HitKind::Superatom,
                id: sup.id.to_string(),
                min_x: box_f.min_x,
                min_y: box_f.min_y,
                max_x: box_f.max_x,
                max_y: box_f.max_y,
                anchor_x: p.x as f32,
                anchor_y: p.y as f32,
                aux_x: 0.0,
                aux_y: 0.0,
            });
        }
    }

    hit_entries.extend(scheme_hits);

    Ok(DisplayScene {
        flags: 0,
        bounds: padded_bounds.to_f32(),
        backdrop_polygons,
        backdrop_lines,
        lines,
        polygons,
        glyph_runs,
        glyph_outlines,
        hit_entries,
        label_boxes,
        semantic_groups,
        vector_paths,
    })
}

/// Computes connected molecular fragments over `scene.bonds` and `scene.ring_crossing_bonds`,
/// returning `(atom_id -> component_index, mol_groups)` ordered deterministically by each
/// fragment's smallest [`AtomId`] (`mol_1`, `mol_2`, ...).
fn build_molecule_components(
    scene: &SceneGraph,
) -> (BTreeMap<AtomId, usize>, Vec<SemanticGroup>) {
    let mut adj: BTreeMap<AtomId, Vec<AtomId>> = BTreeMap::new();
    for a in &scene.atoms {
        adj.entry(a.id).or_default();
    }
    for b in &scene.bonds {
        adj.entry(b.begin).or_default().push(b.end);
        adj.entry(b.end).or_default().push(b.begin);
    }
    for rcb in &scene.ring_crossing_bonds {
        for &ra in &rcb.ring_atom_ids {
            adj.entry(rcb.external_atom).or_default().push(ra);
            adj.entry(ra).or_default().push(rcb.external_atom);
        }
    }

    let mut visited: BTreeSet<AtomId> = BTreeSet::new();
    let mut atom_to_mol: BTreeMap<AtomId, usize> = BTreeMap::new();
    let mut groups: Vec<SemanticGroup> = Vec::new();

    // Iterating `adj` keys in `BTreeMap` order visits components in strictly ascending order
    // of their minimum `AtomId`.
    let all_ids: Vec<AtomId> = adj.keys().copied().collect();
    for seed in all_ids {
        if !visited.insert(seed) {
            continue;
        }
        let comp_idx = groups.len();
        groups.push(SemanticGroup::new(
            format!("mol_{}", comp_idx + 1),
            SemanticGroupKind::Molecule,
        ));
        let mut queue = VecDeque::new();
        queue.push_back(seed);
        while let Some(curr) = queue.pop_front() {
            atom_to_mol.insert(curr, comp_idx);
            if let Some(nbrs) = adj.get(&curr) {
                for &nxt in nbrs {
                    if visited.insert(nxt) {
                        queue.push_back(nxt);
                    }
                }
            }
        }
    }

    (atom_to_mol, groups)
}

fn should_show_atom_label(atom: &SceneAtom, degree: usize, is_collapsed_superatom: bool) -> bool {
    if is_collapsed_superatom || atom.label_override.is_some() {
        return true;
    }
    if atom.element != "C" {
        return true;
    }
    atom.formal_charge != 0 || atom.isotope.is_some() || degree == 0
}

fn decide_rtl(
    atom_id: AtomId,
    pos: Vec2,
    neighbors: &BTreeMap<AtomId, Vec<(AtomId, BondId)>>,
    atom_pos: &BTreeMap<AtomId, Vec2>,
    collapsed_sup: Option<&SuperatomGroup>,
) -> bool {
    if let Some(sup) = collapsed_sup
        && !sup.auto_rtl
    {
        return false;
    }
    let Some(nbrs) = neighbors.get(&atom_id) else {
        return false;
    };
    if nbrs.is_empty() {
        return false;
    }
    // Average unit vector pointing from this atom toward its bonded neighbor(s).
    // If neighbors are predominantly to the right (+x), the bond approaches from the right -> RTL (`HO–`).
    let mut sum_x = 0.0;
    for &(nbr_id, _) in nbrs {
        if let Some(&npos) = atom_pos.get(&nbr_id) {
            let dir = npos.sub(pos).normalized();
            sum_x += dir.x;
        }
    }
    let avg_x = sum_x / (nbrs.len() as f64);
    avg_x > 0.25
}

fn atom_color_rgba(element: &str, monochrome: bool) -> u32 {
    if monochrome {
        return COLOR_INK_BLACK;
    }
    match element {
        "O" => 0xC628_28FF,
        "N" => 0x1565_C0FF,
        "S" => 0xB886_0BFF,
        "P" => 0xD843_15FF,
        "F" | "Cl" => 0x2E7D_32FF,
        "Br" => 0x8D28_18FF,
        "I" => 0x6A1B_9AFF,
        _ => COLOR_INK_BLACK,
    }
}

fn build_bond_ring_lookup(rings: &[RingCycle]) -> BTreeMap<BondId, usize> {
    let mut map = BTreeMap::new();
    for (ring_idx, ring) in rings.iter().enumerate() {
        for &bid in &ring.bonds {
            map.entry(bid).or_insert(ring_idx);
        }
    }
    map
}

fn choose_ring_inward_sign(
    bond: &SceneBond,
    p0: Vec2,
    p1: Vec2,
    left_n: Vec2,
    ring_idx: Option<usize>,
    rings: &[RingCycle],
    atom_pos: &BTreeMap<AtomId, Vec2>,
) -> f64 {
    match bond.double_bond_offset {
        DoubleBondOffset::Left => return 1.0,
        DoubleBondOffset::Right => return -1.0,
        DoubleBondOffset::Center => return 0.0,
        DoubleBondOffset::Auto => {}
    }
    if let Some(ridx) = ring_idx {
        let ring = &rings[ridx];
        let mut cx = 0.0;
        let mut cy = 0.0;
        let mut count = 0.0;
        for &aid in &ring.atoms {
            if let Some(&ap) = atom_pos.get(&aid) {
                cx += ap.x;
                cy += ap.y;
                count += 1.0;
            }
        }
        if count > 0.0 {
            let centroid = Vec2::new(cx / count, cy / count);
            let mid = p0.lerp(p1, 0.5);
            let to_center = centroid.sub(mid);
            return if to_center.dot(left_n) >= 0.0 {
                1.0
            } else {
                -1.0
            };
        }
    }
    1.0
}

struct PlacedAtomLabel<'a> {
    atom: &'a SceneAtom,
    pos: Vec2,
    initial_rtl: bool,
    rtl: bool,
    can_flip_rtl: bool,
    color: u32,
    override_label: Option<&'a str>,
    effective_implicit_h: u8,
    offset: Vec2,
    shaped: ShapedLabel,
}

#[allow(clippy::too_many_arguments)]
fn shape_placed_candidate(
    item: &PlacedAtomLabel<'_>,
    rtl: bool,
    offset: Vec2,
    face: FontFace,
    font_size: f64,
    bold_text: bool,
    include_outlines: bool,
    fonts: &mut FontRegistry,
    layout_cx: &mut LayoutContext<()>,
    scale_cx: &mut ScaleContext,
) -> ShapedLabel {
    let spans = build_atom_label_spans(
        &item.atom.element,
        item.effective_implicit_h,
        item.atom.formal_charge,
        item.atom.isotope,
        item.override_label,
        rtl,
        bold_text,
    );
    shape_label_with_options(
        fonts,
        layout_cx,
        scale_cx,
        &spans,
        item.pos.add(offset),
        rtl,
        face,
        font_size,
        item.color,
        include_outlines,
    )
}

/// Precomputed bond, multi-bond rail, wedge, and ring-crossing-bond geometry for accurate
/// non-incident collision scoring in [`score_label_placement`].
struct BondCollisionObstacles {
    /// `(incident_a, incident_b, seg_a, seg_b, half_width_pt)`.
    segments: Vec<(AtomId, AtomId, Vec2, Vec2, f64)>,
    /// `(incident_a, incident_b, 4-vertex wedge trapezoid)` for `SolidWedge` and `HashedWedge`.
    wedges: Vec<(AtomId, AtomId, [Vec2; 4])>,
}

#[allow(clippy::too_many_arguments)]
fn build_bond_obstacles_and_rail_anchors(
    scene: &SceneGraph,
    atom_pos: &BTreeMap<AtomId, Vec2>,
    neighbors: &BTreeMap<AtomId, Vec<(AtomId, BondId)>>,
    bond_ring_map: &BTreeMap<BondId, usize>,
    rings: &[RingCycle],
    plain_w: f64,
    bold_w: f64,
    dbl_sep: f64,
) -> (BondCollisionObstacles, BTreeMap<AtomId, Vec<Vec2>>) {
    let mut segments = Vec::with_capacity(scene.bonds.len() * 2 + scene.ring_crossing_bonds.len());
    let mut wedges = Vec::new();
    let mut rail_anchors: BTreeMap<AtomId, Vec<Vec2>> = BTreeMap::new();

    for b in &scene.bonds {
        let (Some(&p0), Some(&p1)) = (atom_pos.get(&b.begin), atom_pos.get(&b.end)) else {
            continue;
        };
        let axis = p1.sub(p0);
        let len = axis.length();
        if len < 1e-6 {
            continue;
        }
        let u = axis.scale(1.0 / len);
        let left_n = u.left_normal();
        let eff_plain_w = if b.bold {
            if matches!(b.order, BondOrder::Single) {
                bold_w.max(plain_w)
            } else {
                (dbl_sep * 0.5).clamp(plain_w, bold_w.max(plain_w))
            }
        } else {
            plain_w
        };

        match b.stereo {
            BondStereo::SolidWedge | BondStereo::HashedWedge => {
                let hw0 = plain_w * 0.5;
                let hwb = bold_w * 0.5;
                let pts = [
                    p0.add(left_n.scale(hw0)),
                    p1.add(left_n.scale(hwb)),
                    p1.sub(left_n.scale(hwb)),
                    p0.sub(left_n.scale(hw0)),
                ];
                wedges.push((b.begin, b.end, pts));
            }
            BondStereo::Bold => {
                segments.push((b.begin, b.end, p0, p1, bold_w * 0.5));
            }
            BondStereo::Wavy => {
                segments.push((b.begin, b.end, p0, p1, bold_w * 0.55 + eff_plain_w * 0.5));
            }
            BondStereo::Dashed => {
                segments.push((b.begin, b.end, p0, p1, eff_plain_w * 0.5));
            }
            BondStereo::None | BondStereo::FrontUndercut => match b.order {
                BondOrder::Single => {
                    segments.push((b.begin, b.end, p0, p1, eff_plain_w * 0.5));
                }
                BondOrder::Double => {
                    let ring_idx = bond_ring_map.get(&b.id).copied();
                    let deg0 = neighbors.get(&b.begin).map_or(0, Vec::len);
                    let deg1 = neighbors.get(&b.end).map_or(0, Vec::len);
                    let symmetric = match b.double_bond_offset {
                        DoubleBondOffset::Center => true,
                        DoubleBondOffset::Left | DoubleBondOffset::Right => false,
                        DoubleBondOffset::Auto => {
                            ring_idx.is_none()
                                && (deg0 == 1 || deg1 == 1 || (deg0 <= 2 && deg1 <= 2))
                        }
                    };
                    if symmetric {
                        let half = left_n.scale(dbl_sep * 0.5);
                        for sign in [-1.0_f64, 1.0_f64] {
                            let off = half.scale(sign);
                            let a = p0.add(off);
                            let c = p1.add(off);
                            segments.push((b.begin, b.end, a, c, eff_plain_w * 0.5));
                            rail_anchors.entry(b.begin).or_default().push(a);
                            rail_anchors.entry(b.end).or_default().push(c);
                        }
                    } else {
                        let side = choose_ring_inward_sign(
                            b, p0, p1, left_n, ring_idx, rings, atom_pos,
                        );
                        let off = left_n.scale(side * dbl_sep);
                        let a = p0.add(off);
                        let c = p1.add(off);
                        segments.push((b.begin, b.end, p0, p1, eff_plain_w * 0.5));
                        segments.push((b.begin, b.end, a, c, eff_plain_w * 0.5));
                        rail_anchors.entry(b.begin).or_default().push(a);
                        rail_anchors.entry(b.end).or_default().push(c);
                    }
                }
                BondOrder::Aromatic => {
                    let ring_idx = bond_ring_map.get(&b.id).copied();
                    let side =
                        choose_ring_inward_sign(b, p0, p1, left_n, ring_idx, rings, atom_pos);
                    let off = left_n.scale(side * dbl_sep);
                    let a = p0.add(off);
                    let c = p1.add(off);
                    segments.push((b.begin, b.end, p0, p1, eff_plain_w * 0.5));
                    segments.push((b.begin, b.end, a, c, eff_plain_w * 0.5));
                    rail_anchors.entry(b.begin).or_default().push(a);
                    rail_anchors.entry(b.end).or_default().push(c);
                }
                BondOrder::Triple => {
                    for sign in [-1.0_f64, 0.0, 1.0] {
                        let off = left_n.scale(sign * dbl_sep);
                        let a = p0.add(off);
                        let c = p1.add(off);
                        segments.push((b.begin, b.end, a, c, eff_plain_w * 0.5));
                        if sign != 0.0 {
                            rail_anchors.entry(b.begin).or_default().push(a);
                            rail_anchors.entry(b.end).or_default().push(c);
                        }
                    }
                }
                BondOrder::Quadruple => {
                    for mult in [-1.5_f64, -0.5, 0.5, 1.5] {
                        let off = left_n.scale(mult * dbl_sep * 0.72);
                        let a = p0.add(off);
                        let c = p1.add(off);
                        segments.push((b.begin, b.end, a, c, eff_plain_w * 0.5));
                        rail_anchors.entry(b.begin).or_default().push(a);
                        rail_anchors.entry(b.end).or_default().push(c);
                    }
                }
            },
        }
    }

    for rcb in &scene.ring_crossing_bonds {
        if let Some((ext, end, rail_offsets)) = ring_crossing_bond_geometry(rcb, atom_pos, dbl_sep) {
            for off in rail_offsets {
                let a = ext.add(off);
                let c = end.add(off);
                segments.push((rcb.external_atom, rcb.external_atom, a, c, plain_w * 0.5));
                rail_anchors.entry(rcb.external_atom).or_default().push(a);
            }
        }
    }

    (BondCollisionObstacles { segments, wedges }, rail_anchors)
}

/// Verifies that every required anchor (`atom_pos` and incident double/triple/quadruple rail
/// attachment points) remains strictly inside the label's `margin_box` (both `f64` and `f32`).
fn anchors_fit_in_margin_box(cand_tight: Rect, margin: f64, anchors: &[Vec2]) -> bool {
    let mbox = cand_tight.inflate(margin);
    let mbox_f32 = mbox.to_f32().to_rect();
    let guard = (margin * 0.15).clamp(0.0, 0.20);
    let shrink = |r: Rect| {
        let c = r.center();
        Rect::new(
            (r.min_x + guard).min(c.x),
            (r.min_y + guard).min(c.y),
            (r.max_x - guard).max(c.x),
            (r.max_y - guard).max(c.y),
        )
    };
    let safe64 = shrink(mbox);
    let safe32 = shrink(mbox_f32);
    anchors
        .iter()
        .all(|&a| safe64.contains(a) && safe32.contains(a))
}

#[allow(clippy::too_many_arguments)]
fn score_label_placement(
    idx: usize,
    cand_rect: Rect,
    rtl: bool,
    initial_rtl: bool,
    offset: Vec2,
    atom_id: AtomId,
    labels: &[PlacedAtomLabel<'_>],
    skip_other: Option<usize>,
    extra_rect: Option<Rect>,
    obstacles: &BondCollisionObstacles,
    badges: &[(AtomId, Vec2, f64)],
    avoid_clearance: f64,
) -> f64 {
    let cand_f32 = cand_rect.to_f32().to_rect();
    let mut pen = 0.0_f64;

    let mut penalize_other = |other: Rect| {
        let d = rect_distance(&cand_f32, &other);
        if d < MIN_LABEL_CLEARANCE_PT {
            let deficit = MIN_LABEL_CLEARANCE_PT - d;
            pen += 10_000.0 + (deficit + 1.0) * (deficit + 1.0) * 500.0;
        } else if d < avoid_clearance {
            // Smooth continuous zero-at-boundary soft preference term strictly smaller than
            // non-incident bond/wedge/badge collision penalty (>= 600.0).
            let deficit = avoid_clearance - d;
            pen += deficit * deficit * 20.0;
        }
    };

    for (j, other) in labels.iter().enumerate() {
        if j == idx || Some(j) == skip_other {
            continue;
        }
        penalize_other(other.shaped.tight_ink_box.to_f32().to_rect());
    }
    if let Some(er) = extra_rect {
        penalize_other(er.to_f32().to_rect());
    }

    // Strongly avoid colliding with non-incident bonds, double/triple rails, bold bonds,
    // solid/hashed wedges, ring-crossing bonds, and other atoms' badges (>= 600.0).
    for &(a_id, b_id, p0, p1, half_w) in &obstacles.segments {
        if a_id == atom_id || b_id == atom_id {
            continue;
        }
        let clear = half_w + 0.5;
        let d = segment_rect_distance(p0, p1, &cand_f32);
        if d < clear {
            pen += 600.0 + (clear - d) * 200.0;
        }
    }
    for &(a_id, b_id, ref wedge_pts) in &obstacles.wedges {
        if a_id == atom_id || b_id == atom_id {
            continue;
        }
        if polygon_intersects_rect(wedge_pts, &cand_f32.inflate(0.5)) {
            pen += 600.0;
        }
    }
    for &(bid, bc, br) in badges {
        if bid == atom_id {
            continue;
        }
        if rect_distance(&cand_f32, &Rect::from_point(bc).inflate(br)) < 0.75 {
            pen += 600.0;
        }
    }

    if rtl != initial_rtl {
        pen += 0.2;
    }
    pen += offset.length() * 3.0;
    pen
}

#[allow(clippy::too_many_arguments)]
fn resolve_atom_label_collisions(
    labels: &mut [PlacedAtomLabel<'_>],
    scene: &SceneGraph,
    atom_pos: &BTreeMap<AtomId, Vec2>,
    neighbors: &BTreeMap<AtomId, Vec<(AtomId, BondId)>>,
    bond_ring_map: &BTreeMap<BondId, usize>,
    rings: &[RingCycle],
    plain_w: f64,
    bold_w: f64,
    dbl_sep: f64,
    margin: f64,
    font_size: f64,
    avoid_clearance: f64,
    face: FontFace,
    bold_text: bool,
    include_outlines: bool,
    fonts: &mut FontRegistry,
    layout_cx: &mut LayoutContext<()>,
    scale_cx: &mut ScaleContext,
) {
    let n = labels.len();
    if n < 2 {
        return;
    }

    let has_any_collision = |labels: &[PlacedAtomLabel<'_>]| -> bool {
        for (i, li) in labels.iter().enumerate() {
            let ri = li.shaped.tight_ink_box.to_f32().to_rect();
            for lj in &labels[(i + 1)..] {
                let rj = lj.shaped.tight_ink_box.to_f32().to_rect();
                if rect_distance(&ri, &rj) < avoid_clearance {
                    return true;
                }
            }
        }
        false
    };

    // Fast path: non-colliding molecules stay 100% untouched.
    if !has_any_collision(labels) {
        return;
    }

    let (obstacles, rail_anchors_by_atom) = build_bond_obstacles_and_rail_anchors(
        scene,
        atom_pos,
        neighbors,
        bond_ring_map,
        rings,
        plain_w,
        bold_w,
        dbl_sep,
    );

    // For each label, record `atom_pos` plus every incident double/triple/quadruple/ring-crossing
    // rail attachment point that lies inside the un-nudged `margin_box`. Stage B MUST keep all of
    // these anchors strictly inside the label's `margin_box`.
    let label_anchors: Vec<Vec<Vec2>> = labels
        .iter()
        .map(|l| {
            let mut anchors = vec![l.pos];
            if let Some(rails) = rail_anchors_by_atom.get(&l.atom.id) {
                for &pt in rails {
                    if anchors_fit_in_margin_box(l.shaped.tight_ink_box, margin, &[pt]) {
                        anchors.push(pt);
                    }
                }
            }
            anchors
        })
        .collect();

    // Strict cap on total Stage B displacement per label so labels never float detached from their
    // atom vertex or let incident bond rails shoot past their `margin_box`.
    let max_total_offset = (font_size * 0.65).clamp(2.5, 6.5);

    let badges: Vec<(AtomId, Vec2, f64)> = scene
        .atoms
        .iter()
        .filter_map(|a| {
            let r = a
                .badge
                .as_ref()
                .map(|b| b.radius_pt)
                .filter(|r| r.is_finite() && *r > 0.0)?;
            let p = *atom_pos.get(&a.id)?;
            Some((a.id, p, r))
        })
        .collect();

    for _sweep in 0..4 {
        let mut changed = false;

        // Collect all pairs within `avoid_clearance` in deterministic index order.
        let mut pairs: Vec<(usize, usize)> = Vec::new();
        for (i, li) in labels.iter().enumerate() {
            let ri = li.shaped.tight_ink_box.to_f32().to_rect();
            for (offset_j, lj) in labels[(i + 1)..].iter().enumerate() {
                let rj = lj.shaped.tight_ink_box.to_f32().to_rect();
                if rect_distance(&ri, &rj) < avoid_clearance {
                    pairs.push((i, i + 1 + offset_j));
                }
            }
        }
        if pairs.is_empty() {
            break;
        }

        // Stage A: Deterministic in-place RTL/LTR side-flipping (`OH <-> HO`, `NH <-> HN`,
        // `NH2 <-> H2N`, non-parenthesized superatoms) with zero displacement of the atom center.
        for &(i, j) in &pairs {
            let ri = labels[i].shaped.tight_ink_box.to_f32().to_rect();
            let rj = labels[j].shaped.tight_ink_box.to_f32().to_rect();
            if rect_distance(&ri, &rj) >= avoid_clearance {
                continue;
            }
            if !labels[i].can_flip_rtl && !labels[j].can_flip_rtl {
                continue;
            }

            let cur_score = score_label_placement(
                i,
                labels[i].shaped.tight_ink_box,
                labels[i].rtl,
                labels[i].initial_rtl,
                labels[i].offset,
                labels[i].atom.id,
                labels,
                Some(j),
                Some(labels[j].shaped.tight_ink_box),
                &obstacles,
                &badges,
                avoid_clearance,
            ) + score_label_placement(
                j,
                labels[j].shaped.tight_ink_box,
                labels[j].rtl,
                labels[j].initial_rtl,
                labels[j].offset,
                labels[j].atom.id,
                labels,
                Some(i),
                None,
                &obstacles,
                &badges,
                avoid_clearance,
            );

            let mut flip_candidate = |idx: usize| -> Option<(Vec2, ShapedLabel)> {
                if !labels[idx].can_flip_rtl {
                    return None;
                }
                let next_rtl = !labels[idx].rtl;
                let sh_cur = shape_placed_candidate(
                    &labels[idx],
                    next_rtl,
                    labels[idx].offset,
                    face,
                    font_size,
                    bold_text,
                    include_outlines,
                    fonts,
                    layout_cx,
                    scale_cx,
                );
                if anchors_fit_in_margin_box(sh_cur.tight_ink_box, margin, &label_anchors[idx]) {
                    return Some((labels[idx].offset, sh_cur));
                }
                if labels[idx].offset.length() > 1e-6 {
                    let sh_zero = shape_placed_candidate(
                        &labels[idx],
                        next_rtl,
                        Vec2::new(0.0, 0.0),
                        face,
                        font_size,
                        bold_text,
                        include_outlines,
                        fonts,
                        layout_cx,
                        scale_cx,
                    );
                    if anchors_fit_in_margin_box(sh_zero.tight_ink_box, margin, &label_anchors[idx])
                    {
                        return Some((Vec2::new(0.0, 0.0), sh_zero));
                    }
                }
                None
            };
            let flip_i_shaped = flip_candidate(i);
            let flip_j_shaped = flip_candidate(j);

            let mut best_score = cur_score;
            let mut best_choice: u8 = 0; // 0 = keep, 1 = flip i, 2 = flip j, 3 = flip both

            for choice in 1u8..=3 {
                let (use_fi, use_fj) = (choice & 1 != 0, choice & 2 != 0);
                if (use_fi && flip_i_shaped.is_none()) || (use_fj && flip_j_shaped.is_none()) {
                    continue;
                }
                let (off_i, ci_rect) = if use_fi {
                    let (off, ref sh) = *flip_i_shaped.as_ref().unwrap();
                    (off, sh.tight_ink_box)
                } else {
                    (labels[i].offset, labels[i].shaped.tight_ink_box)
                };
                let (off_j, cj_rect) = if use_fj {
                    let (off, ref sh) = *flip_j_shaped.as_ref().unwrap();
                    (off, sh.tight_ink_box)
                } else {
                    (labels[j].offset, labels[j].shaped.tight_ink_box)
                };
                let rtl_i = if use_fi { !labels[i].rtl } else { labels[i].rtl };
                let rtl_j = if use_fj { !labels[j].rtl } else { labels[j].rtl };
                let s = score_label_placement(
                    i,
                    ci_rect,
                    rtl_i,
                    labels[i].initial_rtl,
                    off_i,
                    labels[i].atom.id,
                    labels,
                    Some(j),
                    Some(cj_rect),
                    &obstacles,
                    &badges,
                    avoid_clearance,
                ) + score_label_placement(
                    j,
                    cj_rect,
                    rtl_j,
                    labels[j].initial_rtl,
                    off_j,
                    labels[j].atom.id,
                    labels,
                    Some(i),
                    None,
                    &obstacles,
                    &badges,
                    avoid_clearance,
                );
                if s + 1e-6 < best_score {
                    best_score = s;
                    best_choice = choice;
                }
            }

            if best_choice & 1 != 0
                && let Some((off, sh)) = flip_i_shaped
            {
                labels[i].rtl = !labels[i].rtl;
                labels[i].offset = off;
                labels[i].shaped = sh;
                changed = true;
            }
            if best_choice & 2 != 0
                && let Some((off, sh)) = flip_j_shaped
            {
                labels[j].rtl = !labels[j].rtl;
                labels[j].offset = off;
                labels[j].shaped = sh;
                changed = true;
            }
        }

        // Stage B: Strictly bounded collision-avoiding offset fallback ONLY for pairs still
        // violating `MIN_LABEL_CLEARANCE_PT` after Stage A side-flipping. Clean labels spaced
        // `>= MIN_LABEL_CLEARANCE_PT` apart (e.g. `1.8-2.19 pt`) are never nudged.
        for &(i, j) in &pairs {
            let ri = labels[i].shaped.tight_ink_box.to_f32().to_rect();
            let rj = labels[j].shaped.tight_ink_box.to_f32().to_rect();
            let cur_d = rect_distance(&ri, &rj);
            if cur_d >= MIN_LABEL_CLEARANCE_PT {
                continue;
            }

            let delta_c = rj.center().sub(ri.center());
            let sep = if delta_c.length() > 1e-4 {
                delta_c.normalized()
            } else {
                Vec2::new(1.0, 0.0)
            };
            let perp = sep.left_normal();
            let diag_a = sep.add(perp).normalized();
            let diag_b = sep.sub(perp).normalized();
            let dirs = [sep, perp, perp.scale(-1.0), diag_a, diag_b];

            // Compute minimal separation needed to clear `MIN_LABEL_CLEARANCE_PT` without
            // over-nudging; total displacement per label is strictly bounded below.
            let overlap_x = (ri.max_x.min(rj.max_x) - ri.min_x.max(rj.min_x)).max(0.0);
            let overlap_y = (ri.max_y.min(rj.max_y) - ri.min_y.max(rj.min_y)).max(0.0);
            let needed = if cur_d == 0.0 {
                overlap_x.min(overlap_y) + MIN_LABEL_CLEARANCE_PT + 0.25
            } else {
                (MIN_LABEL_CLEARANCE_PT - cur_d) + 0.25
            };
            let max_pair_step = max_total_offset * 2.0;
            let steps = [
                (needed * 0.5).clamp(0.4, max_pair_step),
                needed.clamp(0.6, max_pair_step),
                (needed + 0.8).min(max_pair_step),
                (needed + 1.8).min(max_pair_step),
                max_total_offset,
            ];

            let cur_score = score_label_placement(
                i,
                labels[i].shaped.tight_ink_box,
                labels[i].rtl,
                labels[i].initial_rtl,
                labels[i].offset,
                labels[i].atom.id,
                labels,
                Some(j),
                Some(labels[j].shaped.tight_ink_box),
                &obstacles,
                &badges,
                avoid_clearance,
            ) + score_label_placement(
                j,
                labels[j].shaped.tight_ink_box,
                labels[j].rtl,
                labels[j].initial_rtl,
                labels[j].offset,
                labels[j].atom.id,
                labels,
                Some(i),
                None,
                &obstacles,
                &badges,
                avoid_clearance,
            );

            let mut best_score = cur_score;
            let mut best_move: Option<(Vec2, Vec2)> = None; // (delta_i, delta_j)

            let mut try_pair_delta = |di: Vec2, dj: Vec2| {
                let next_off_i = labels[i].offset.add(di);
                let next_off_j = labels[j].offset.add(dj);
                if next_off_i.length() > max_total_offset + 1e-6
                    || next_off_j.length() > max_total_offset + 1e-6
                {
                    return;
                }
                let ci_rect = labels[i].shaped.tight_ink_box.translate(di);
                let cj_rect = labels[j].shaped.tight_ink_box.translate(dj);
                if (di.length() > 1e-6
                    && !anchors_fit_in_margin_box(ci_rect, margin, &label_anchors[i]))
                    || (dj.length() > 1e-6
                        && !anchors_fit_in_margin_box(cj_rect, margin, &label_anchors[j]))
                {
                    return;
                }
                let s = score_label_placement(
                    i,
                    ci_rect,
                    labels[i].rtl,
                    labels[i].initial_rtl,
                    next_off_i,
                    labels[i].atom.id,
                    labels,
                    Some(j),
                    Some(cj_rect),
                    &obstacles,
                    &badges,
                    avoid_clearance,
                ) + score_label_placement(
                    j,
                    cj_rect,
                    labels[j].rtl,
                    labels[j].initial_rtl,
                    next_off_j,
                    labels[j].atom.id,
                    labels,
                    Some(i),
                    None,
                    &obstacles,
                    &badges,
                    avoid_clearance,
                );
                if s + 1e-6 < best_score {
                    best_score = s;
                    best_move = Some((di, dj));
                }
            };

            let zero = Vec2::new(0.0, 0.0);
            for &dir in &dirs {
                for &step in &steps {
                    // Symmetric half-nudge, asymmetric 25/75 splits, or single-label nudge.
                    try_pair_delta(dir.scale(-step * 0.5), dir.scale(step * 0.5));
                    try_pair_delta(dir.scale(-step * 0.25), dir.scale(step * 0.75));
                    try_pair_delta(dir.scale(-step * 0.75), dir.scale(step * 0.25));
                    try_pair_delta(dir.scale(-step), zero);
                    try_pair_delta(zero, dir.scale(step));
                }
            }

            if let Some((di, dj)) = best_move {
                if di.length() > 1e-6 {
                    labels[i].offset = labels[i].offset.add(di);
                    labels[i].shaped.translate(di);
                    changed = true;
                }
                if dj.length() > 1e-6 {
                    labels[j].offset = labels[j].offset.add(dj);
                    labels[j].shaped.translate(dj);
                    changed = true;
                }
            }
        }

        if !changed {
            break;
        }
    }
}

/// Foreground bond segment passing visually OVER an under-bond, producing a clean publication
/// halo gap centered on the exact geometric intersection with each rail of the under-bond.
#[derive(Clone, Copy, Debug)]
struct CrossingBlocker {
    p0: Vec2,
    p1: Vec2,
    /// Minimum perpendicular half-gap (in `pt`) around the foreground centerline.
    halo_half: f64,
}

#[allow(clippy::too_many_arguments)]
fn detect_crossing_blockers(
    bonds: &[SceneBond],
    atom_pos: &BTreeMap<AtomId, Vec2>,
    neighbors: &BTreeMap<AtomId, Vec<(AtomId, BondId)>>,
    bond_ring_map: &BTreeMap<BondId, usize>,
    rings: &[RingCycle],
    plain_w: f64,
    bold_w: f64,
    dbl_sep: f64,
    margin: f64,
) -> BTreeMap<BondId, Vec<CrossingBlocker>> {
    let mut blockers: BTreeMap<BondId, Vec<CrossingBlocker>> = BTreeMap::new();
    let explicit_halo = (plain_w * 1.5 + margin * 0.75).max(2.2 * plain_w);

    let eff_width = |b: &SceneBond| -> f64 {
        match b.stereo {
            BondStereo::Bold => bold_w.max(plain_w),
            BondStereo::SolidWedge => 0.5 * (plain_w + bold_w),
            _ if b.bold => {
                if matches!(b.order, BondOrder::Single) {
                    bold_w.max(plain_w)
                } else {
                    (dbl_sep * 0.5).clamp(plain_w, bold_w.max(plain_w))
                }
            }
            _ => plain_w,
        }
    };

    let auto_eligible = |b: &SceneBond| -> bool {
        matches!(
            b.order,
            BondOrder::Single | BondOrder::Double | BondOrder::Aromatic
        ) && !matches!(b.stereo, BondStereo::Wavy)
    };

    let stereo_depth_rank = |b: &SceneBond| -> u8 {
        if matches!(b.stereo, BondStereo::SolidWedge | BondStereo::Bold) || b.bold {
            3
        } else if matches!(b.stereo, BondStereo::HashedWedge | BondStereo::Dashed) {
            1
        } else {
            2
        }
    };

    let push_front_blockers =
        |map: &mut BTreeMap<BondId, Vec<CrossingBlocker>>,
         under_id: BondId,
         front: &SceneBond,
         fp0: Vec2,
         fp1: Vec2,
         halo_half: f64| {
            let entry = map.entry(under_id).or_default();
            if matches!(front.order, BondOrder::Double | BondOrder::Aromatic)
                && matches!(front.stereo, BondStereo::None | BondStereo::FrontUndercut)
            {
                let axis = fp1.sub(fp0);
                if axis.length() > 1e-6 {
                    let left_n = axis.normalized().left_normal();
                    let ring_idx = bond_ring_map.get(&front.id).copied();
                    let deg0 = neighbors.get(&front.begin).map_or(0, Vec::len);
                    let deg1 = neighbors.get(&front.end).map_or(0, Vec::len);
                    let symmetric = matches!(front.order, BondOrder::Double)
                        && match front.double_bond_offset {
                            DoubleBondOffset::Center => true,
                            DoubleBondOffset::Left | DoubleBondOffset::Right => false,
                            DoubleBondOffset::Auto => {
                                ring_idx.is_none()
                                    && (deg0 == 1 || deg1 == 1 || (deg0 <= 2 && deg1 <= 2))
                            }
                        };
                    if symmetric {
                        let half = left_n.scale(dbl_sep * 0.5);
                        entry.push(CrossingBlocker {
                            p0: fp0.add(half),
                            p1: fp1.add(half),
                            halo_half,
                        });
                        entry.push(CrossingBlocker {
                            p0: fp0.sub(half),
                            p1: fp1.sub(half),
                            halo_half,
                        });
                        return;
                    }
                    let side = choose_ring_inward_sign(
                        front, fp0, fp1, left_n, ring_idx, rings, atom_pos,
                    );
                    let off = left_n.scale(side * dbl_sep);
                    entry.push(CrossingBlocker {
                        p0: fp0,
                        p1: fp1,
                        halo_half,
                    });
                    entry.push(CrossingBlocker {
                        p0: fp0.add(off),
                        p1: fp1.add(off),
                        halo_half,
                    });
                    return;
                }
            }
            entry.push(CrossingBlocker {
                p0: fp0,
                p1: fp1,
                halo_half,
            });
        };

    for i in 0..bonds.len() {
        let ba = &bonds[i];
        let (Some(&ap0), Some(&ap1)) = (atom_pos.get(&ba.begin), atom_pos.get(&ba.end)) else {
            continue;
        };
        for bb in &bonds[(i + 1)..] {
            if ba.id == bb.id
                || ba.begin == bb.begin
                || ba.begin == bb.end
                || ba.end == bb.begin
                || ba.end == bb.end
            {
                continue;
            }
            let (Some(&bp0), Some(&bp1)) = (atom_pos.get(&bb.begin), atom_pos.get(&bb.end)) else {
                continue;
            };
            let Some((ta, tb)) = segment_intersection(ap0, ap1, bp0, bp1) else {
                continue;
            };

            let a_explicit = ba.stereo == BondStereo::FrontUndercut;
            let b_explicit = bb.stereo == BondStereo::FrontUndercut;

            if a_explicit != b_explicit {
                if ta > 0.05 && ta < 0.95 && tb > 0.05 && tb < 0.95 {
                    if a_explicit {
                        push_front_blockers(&mut blockers, bb.id, ba, ap0, ap1, explicit_halo);
                    } else {
                        push_front_blockers(&mut blockers, ba.id, bb, bp0, bp1, explicit_halo);
                    }
                }
                continue;
            }

            // Automatic bridged-ring bond crossing detection: strict interior crossings only.
            if !auto_eligible(ba) || !auto_eligible(bb) {
                continue;
            }
            if !(ta > 0.12 && ta < 0.88 && tb > 0.12 && tb < 0.88) {
                continue;
            }
            // Filled solid wedges are not line-split; skip if both crossing bonds are solid wedges.
            if ba.stereo == BondStereo::SolidWedge && bb.stereo == BondStereo::SolidWedge {
                continue;
            }

            // Choose foreground bond deterministically:
            // 1. Stereo depth (SolidWedge/Bold > plain > HashedWedge/Dashed)
            // 2. Exocyclic / bridge bond over larger-ring edge
            // 3. Lower display-Y midpoint (standard front-tilted 2D bridged projection)
            // 4. Higher BondId tie-breaker
            let rank_a = stereo_depth_rank(ba);
            let rank_b = stereo_depth_rank(bb);
            let a_is_front = if rank_a != rank_b {
                rank_a > rank_b
            } else {
                let ring_key = |b: &SceneBond| -> usize {
                    bond_ring_map
                        .get(&b.id)
                        .map_or(0, |&ridx| rings[ridx].atoms.len())
                };
                let rka = ring_key(ba);
                let rkb = ring_key(bb);
                if rka != rkb {
                    rka < rkb
                } else {
                    let mid_ay = 0.5 * (ap0.y + ap1.y);
                    let mid_by = 0.5 * (bp0.y + bp1.y);
                    if (mid_ay - mid_by).abs() > 1e-3 {
                        mid_ay > mid_by
                    } else {
                        ba.id > bb.id
                    }
                }
            };

            let (front, fp0, fp1, under) = if a_is_front {
                (ba, ap0, ap1, bb)
            } else {
                (bb, bp0, bp1, ba)
            };
            // Publication gap: ~2.2 * line_width on each side of the crossing for plain bonds
            // (= 0.5 * front_w + 0.5 * under_w + 1.2 * plain_w, scaling cleanly for bold/wedges).
            let halo_half = 0.5 * eff_width(front) + 0.5 * eff_width(under) + 1.2 * plain_w;
            push_front_blockers(&mut blockers, under.id, front, fp0, fp1, halo_half);
        }
    }

    blockers
}

/// Detects terminal formyl/aldehyde carbons (`R-CH=O`: neutral `C`, `implicit_h == 1`, no custom
/// alias/superatom/badge/radical, double-bonded to a terminal neutral `O`, single-bonded to a
/// heavy atom) and emits an explicit ACS-canonical `H` label with a trimmed single bond at the
/// `~120°` outward bisector away from `C=O` and `C-R`.
#[allow(clippy::too_many_arguments)]
fn emit_explicit_aldehyde_hydrogens(
    scene: &SceneGraph,
    atom_pos: &BTreeMap<AtomId, Vec2>,
    atom_map: &BTreeMap<AtomId, &SceneAtom>,
    neighbors: &BTreeMap<AtomId, Vec<(AtomId, BondId)>>,
    collapsed_sup_by_atom: &BTreeMap<AtomId, &SuperatomGroup>,
    atom_to_mol: &BTreeMap<AtomId, usize>,
    bond_len: f64,
    plain_w: f64,
    bold_w: f64,
    dbl_sep: f64,
    margin: f64,
    face: FontFace,
    font_size: f64,
    bold_text: bool,
    include_outlines: bool,
    fonts: &mut FontRegistry,
    layout_cx: &mut LayoutContext<()>,
    scale_cx: &mut ScaleContext,
    all_label_rects: &mut Vec<(AtomId, Rect, Rect)>,
    label_boxes: &mut Vec<LabelBox>,
    lines: &mut Vec<DisplayLine>,
    polygons: &[DisplayPolygon],
    glyph_runs: &mut Vec<DisplayGlyphRun>,
    glyph_outlines: &mut Vec<GlyphOutline>,
    mol_groups: &mut [SemanticGroup],
) {
    let bond_map: BTreeMap<BondId, &SceneBond> = scene.bonds.iter().map(|b| (b.id, b)).collect();
    let ring_crossing_ext: BTreeSet<AtomId> = scene
        .ring_crossing_bonds
        .iter()
        .map(|rcb| rcb.external_atom)
        .collect();
    let rcb_segments: Vec<(Vec2, Vec2)> = scene
        .ring_crossing_bonds
        .iter()
        .filter_map(|rcb| ring_crossing_bond_geometry(rcb, atom_pos, dbl_sep))
        .flat_map(|(ext, end, offs)| {
            offs.into_iter()
                .map(move |off| (ext.add(off), end.add(off)))
        })
        .collect();
    let poly_verts: Vec<Vec<Vec2>> = polygons
        .iter()
        .map(|p| {
            p.points
                .iter()
                .map(|pt| Vec2::new(f64::from(pt[0]), f64::from(pt[1])))
                .collect()
        })
        .collect();
    let all_badges: Vec<(Vec2, f64)> = scene
        .atoms
        .iter()
        .filter_map(|a| {
            let r = a
                .badge
                .as_ref()
                .map(|b| b.radius_pt)
                .filter(|r| r.is_finite() && *r > 0.0)?;
            let p = *atom_pos.get(&a.id)?;
            Some((p, r))
        })
        .collect();
    let comp_centroids =
        compute_component_centroids(scene, atom_pos, atom_to_mol, mol_groups.len());

    let h_spans = build_atom_label_spans("H", 0, 0, None, None, false, bold_text);
    const CANDIDATES: [(f64, f64); 27] = [
        // Canonical outward ~120 deg bisector
        (0.0, 0.90),
        (0.0, 0.82),
        (0.0, 0.75),
        (0.0, 0.68),
        // Gentle angular deflection
        (10.0, 0.88),
        (-10.0, 0.88),
        (10.0, 0.76),
        (-10.0, 0.76),
        (18.0, 0.84),
        (-18.0, 0.84),
        (18.0, 0.72),
        (-18.0, 0.72),
        // Full bond length outward probes
        (0.0, 1.00),
        (12.0, 0.98),
        (-12.0, 0.98),
        // Moderate angular deflections & shorter bond factors (0.68..1.00) for congested pockets
        (26.0, 0.82),
        (-26.0, 0.82),
        (26.0, 0.70),
        (-26.0, 0.70),
        (35.0, 0.80),
        (-35.0, 0.80),
        (35.0, 0.68),
        (-35.0, 0.68),
        (45.0, 0.76),
        (-45.0, 0.76),
        (45.0, 0.68),
        (-45.0, 0.68),
    ];

    for atom in &scene.atoms {
        if atom.element != "C"
            || atom.formal_charge != 0
            || atom.isotope.is_some()
            || atom.radical_electrons != 0
            || atom.implicit_h != 1
            || atom.label_override.is_some()
            || atom.badge.is_some()
            || collapsed_sup_by_atom.contains_key(&atom.id)
            || ring_crossing_ext.contains(&atom.id)
        {
            continue;
        }
        let Some(nbrs) = neighbors.get(&atom.id) else {
            continue;
        };
        if nbrs.len() != 2 {
            continue;
        }

        let mut carbonyl_o: Option<AtomId> = None;
        let mut heavy_r: Option<AtomId> = None;
        for &(nid, bid) in nbrs {
            let (Some(&n_atom), Some(&bond)) = (atom_map.get(&nid), bond_map.get(&bid)) else {
                continue;
            };
            let n_deg = neighbors.get(&nid).map_or(0, Vec::len);
            if bond.order == BondOrder::Double
                && !matches!(bond.stereo, BondStereo::Wavy | BondStereo::Dashed)
                && n_atom.element == "O"
                && n_atom.formal_charge == 0
                && n_atom.implicit_h == 0
                && n_atom.label_override.is_none()
                && !collapsed_sup_by_atom.contains_key(&nid)
                && n_deg == 1
            {
                carbonyl_o = Some(nid);
            } else if bond.order == BondOrder::Single
                && !matches!(n_atom.element.as_str(), "H" | "D" | "T")
            {
                heavy_r = Some(nid);
            }
        }
        let (Some(o_id), Some(r_id)) = (carbonyl_o, heavy_r) else {
            continue;
        };

        let p_c = atom_pos[&atom.id];
        let p_o = atom_pos[&o_id];
        let p_r = atom_pos[&r_id];
        let v_o = p_o.sub(p_c);
        let v_r = p_r.sub(p_c);
        let len_o = v_o.length();
        let len_r = v_r.length();
        if len_o < 1e-4 || len_r < 1e-4 {
            continue;
        }
        let u_o = v_o.scale(1.0 / len_o);
        let u_r = v_r.scale(1.0 / len_r);

        // Outward ~120 deg bisector away from C=O and C-R.
        let sum = u_o.add(u_r);
        let base_dir = if sum.length() > 1e-3 {
            sum.scale(-1.0).normalized()
        } else {
            let perp = u_r.left_normal();
            let centroid = atom_to_mol
                .get(&atom.id)
                .and_then(|&ci| comp_centroids.get(ci))
                .copied()
                .unwrap_or(p_c);
            let outward = p_c.sub(centroid);
            if outward.dot(perp) >= 0.0 {
                perp
            } else {
                perp.scale(-1.0)
            }
        };

        let local_len = (0.5 * (len_o + len_r)).clamp(bond_len * 0.75, bond_len * 1.25);
        let h_color = atom
            .color
            .as_deref()
            .and_then(parse_hex_rgba)
            .unwrap_or(COLOR_INK_BLACK);

        let template_h = shape_label_with_options(
            fonts,
            layout_cx,
            scale_cx,
            &h_spans,
            Vec2::new(0.0, 0.0),
            false,
            face,
            font_size,
            h_color,
            include_outlines,
        );

        let rotate = |v: Vec2, deg: f64| -> Vec2 {
            let rad = deg.to_radians();
            let (s, c) = rad.sin_cos();
            Vec2::new(v.x * c - v.y * s, v.x * s + v.y * c)
        };

        let mut chosen: Option<(Vec2, ShapedLabel)> = None;
        let mut best_fallback: Option<(f64, Vec2, ShapedLabel)> = None;

        for &(deg_off, len_mult) in &CANDIDATES {
            let dir = rotate(base_dir, deg_off);
            // Keep at least ~32 deg angular clearance from both incident C=O and C-R bonds.
            if dir.dot(u_o) > 0.85 || dir.dot(u_r) > 0.85 {
                continue;
            }
            let p_h = p_c.add(dir.scale(local_len * len_mult));
            let mut cand = template_h.clone();
            cand.translate(p_h);
            let h_tight = cand.tight_ink_box.to_f32().to_rect();
            let h_margin = cand.tight_ink_box.inflate(margin);

            let (seg_a, seg_b) = trim_segment_for_endpoints(p_c, p_h, None, Some(h_margin));
            if seg_b.sub(seg_a).length() < 1.2 {
                continue;
            }

            let mut min_label_clear = f64::INFINITY;
            let mut min_geom_clear = f64::INFINITY;
            let mut strict_ok = true;
            let mut fallback_safe = true;

            // 1. Validate `H` glyph clearance vs every existing `LabelBox`.
            for lb in label_boxes.iter() {
                let d = rect_distance(&h_tight, &lb.tight_ink.to_rect());
                min_label_clear = min_label_clear.min(d);
                if d < MIN_LABEL_CLEARANCE_PT + 0.15 {
                    strict_ok = false;
                }
                if d < MIN_LABEL_CLEARANCE_PT + 0.02 {
                    fallback_safe = false;
                }
            }
            if !fallback_safe {
                continue;
            }

            // 2. Validate `H` glyph AND `seg_a..seg_b` shaft vs every existing `DisplayLine`.
            let shaft_half_w = plain_w * 0.5;
            for line in lines.iter() {
                let a = Vec2::new(f64::from(line.x1), f64::from(line.y1));
                let b = Vec2::new(f64::from(line.x2), f64::from(line.y2));
                let half_w = f64::from(line.width_pt) * 0.5;

                let h_clear = segment_rect_distance(a, b, &h_tight) - half_w;
                min_geom_clear = min_geom_clear.min(h_clear);
                if h_clear < 0.30 {
                    strict_ok = false;
                }
                if h_clear < 0.15 {
                    fallback_safe = false;
                    break;
                }

                // Reject any C-H shaft crossing or grazing existing lines (while permitting the
                // shared vertex `p_c` of incident C-R and start offset of incident C=O rails).
                let touches_pc = a.sub(p_c).length() < 0.05 || b.sub(p_c).length() < 0.05;
                if touches_pc {
                    let other = if a.sub(p_c).length() < 0.05 { b } else { a };
                    let ldir = other.sub(p_c).normalized();
                    if dir.dot(ldir) > 0.85 {
                        fallback_safe = false;
                        break;
                    }
                    if let Some((t_seg, _)) = segment_intersection(seg_a, seg_b, a, b)
                        && t_seg > 0.02
                    {
                        fallback_safe = false;
                        break;
                    }
                } else {
                    if segments_intersect(seg_a, seg_b, a, b) {
                        fallback_safe = false;
                        break;
                    }
                    let lvec = b.sub(a);
                    let llen = lvec.length();
                    let is_incident_co_rail = llen > 1e-4
                        && lvec.scale(1.0 / llen).dot(u_o).abs() > 0.98
                        && (a.sub(p_c).length() < dbl_sep * 0.75 + 0.15
                            || b.sub(p_c).length() < dbl_sep * 0.75 + 0.15);
                    if is_incident_co_rail {
                        if dir.dot(u_o) > 0.85 {
                            fallback_safe = false;
                            break;
                        }
                        // Diverging incident C=O rail starts offset from `p_c` by `dbl_sep/2`,
                        // so its vertex end naturally sits within `0.25 * dbl_sep` of the
                        // canonical 120-degree C-H bisector; non-intersection is already verified.
                        continue;
                    }
                    let shaft_clear =
                        segment_segment_distance(seg_a, seg_b, a, b) - (half_w + shaft_half_w);
                    min_geom_clear = min_geom_clear.min(shaft_clear);
                    if shaft_clear < 0.25 {
                        strict_ok = false;
                    }
                    if shaft_clear < 0.15 {
                        fallback_safe = false;
                        break;
                    }
                }
            }
            if !fallback_safe {
                continue;
            }

            // 3. Validate `H` glyph AND `seg_a..seg_b` shaft vs `ring_crossing_bonds`.
            for &(ra, rb) in &rcb_segments {
                let h_clear = segment_rect_distance(ra, rb, &h_tight) - shaft_half_w;
                min_geom_clear = min_geom_clear.min(h_clear);
                if h_clear < 0.30 {
                    strict_ok = false;
                }
                if h_clear < 0.15 || segments_intersect(seg_a, seg_b, ra, rb) {
                    fallback_safe = false;
                    break;
                }
                let shaft_clear =
                    segment_segment_distance(seg_a, seg_b, ra, rb) - (shaft_half_w * 2.0);
                min_geom_clear = min_geom_clear.min(shaft_clear);
                if shaft_clear < 0.25 {
                    strict_ok = false;
                }
                if shaft_clear < 0.15 {
                    fallback_safe = false;
                    break;
                }
            }
            if !fallback_safe {
                continue;
            }

            // 4. Validate `H` glyph AND `seg_a..seg_b` shaft vs every existing polygon (solid wedges).
            for pts in &poly_verts {
                if polygon_intersects_rect(pts, &h_tight.inflate(0.15)) {
                    fallback_safe = false;
                    break;
                }
                if polygon_intersects_rect(pts, &h_tight.inflate(0.25)) {
                    strict_ok = false;
                }
                let incident_poly =
                    segment_distance_to_polygon(p_c, p_c, pts) < bold_w * 0.55 + 0.1;
                let check_start = if incident_poly {
                    seg_a.lerp(seg_b, 0.25)
                } else {
                    seg_a
                };
                let shaft_poly_clear =
                    segment_distance_to_polygon(check_start, seg_b, pts) - shaft_half_w;
                min_geom_clear = min_geom_clear.min(shaft_poly_clear);
                if shaft_poly_clear < 0.25 {
                    strict_ok = false;
                }
                if shaft_poly_clear < 0.15 {
                    fallback_safe = false;
                    break;
                }
            }
            if !fallback_safe {
                continue;
            }

            // 5. Validate `H` glyph AND `seg_a..seg_b` shaft vs every `AtomBadge`.
            for &(bc, br) in &all_badges {
                let d_h = rect_distance(&h_tight, &Rect::from_point(bc).inflate(br));
                min_geom_clear = min_geom_clear.min(d_h);
                if d_h < 0.50 {
                    strict_ok = false;
                }
                if d_h < 0.15 {
                    fallback_safe = false;
                    break;
                }
                let d_shaft = point_segment_distance(bc, seg_a, seg_b) - (br + shaft_half_w);
                min_geom_clear = min_geom_clear.min(d_shaft);
                if d_shaft < 0.25 {
                    strict_ok = false;
                }
                if d_shaft < 0.15 {
                    fallback_safe = false;
                    break;
                }
            }
            if !fallback_safe {
                continue;
            }

            // 6. Validate `seg_a..seg_b` shaft does not cut across any existing atom label.
            for &(_, tight, _) in all_label_rects.iter() {
                let t_f32 = tight.to_f32().to_rect();
                let d_lbl = segment_rect_distance(seg_a, seg_b, &t_f32) - shaft_half_w;
                min_geom_clear = min_geom_clear.min(d_lbl);
                if d_lbl < 0.25 {
                    strict_ok = false;
                }
                if d_lbl < 0.15 {
                    fallback_safe = false;
                    break;
                }
            }
            if !fallback_safe {
                continue;
            }

            if strict_ok {
                chosen = Some((p_h, cand));
                break;
            }
            // Only strictly collision-free candidates may become `best_fallback`.
            let score = min_label_clear.min(min_geom_clear);
            if best_fallback
                .as_ref()
                .is_none_or(|(best_c, _, _)| score > *best_c)
            {
                best_fallback = Some((score, p_h, cand));
            }
        }

        let Some((p_h, shaped_h)) = chosen.or_else(|| best_fallback.map(|(_, p, s)| (p, s))) else {
            continue;
        };

        let tight = shaped_h.tight_ink_box;
        let margin_box = tight.inflate(margin);
        all_label_rects.push((atom.id, tight, margin_box));
        label_boxes.push(LabelBox {
            atom_id: atom.id,
            tight_ink: tight.to_f32(),
            margin_box: margin_box.to_f32(),
        });

        let run_start = glyph_runs.len();
        let out_start = glyph_outlines.len();
        glyph_runs.extend(shaped_h.glyph_runs);
        glyph_outlines.extend(shaped_h.outlines);

        let lines_start = lines.len();
        let (s0, s1) = trim_segment_for_endpoints(p_c, p_h, None, Some(margin_box));
        if s1.sub(s0).length() > 0.15 {
            emit_trimmed_line(
                s0,
                s1,
                plain_w,
                LineCap::Round,
                false,
                &[],
                all_label_rects,
                lines,
            );
            for line in &mut lines[lines_start..] {
                line.color_rgba = h_color;
            }
        }

        if let Some(&comp_idx) = atom_to_mol.get(&atom.id) {
            mol_groups[comp_idx]
                .line_indices
                .extend(lines_start..lines.len());
            mol_groups[comp_idx]
                .glyph_run_indices
                .extend(run_start..glyph_runs.len());
            mol_groups[comp_idx]
                .glyph_outline_indices
                .extend(out_start..glyph_outlines.len());
        }
    }
}

fn trim_segment_for_endpoints(
    p0: Vec2,
    p1: Vec2,
    begin_box: Option<Rect>,
    end_box: Option<Rect>,
) -> (Vec2, Vec2) {
    let mut t0 = 0.0_f64;
    let mut t1 = 1.0_f64;
    if let Some(b) = begin_box
        && let Some((_, exit_t)) = b.segment_overlap(p0, p1)
    {
        t0 = t0.max(exit_t);
    }
    if let Some(e) = end_box
        && let Some((enter_t, _)) = e.segment_overlap(p0, p1)
    {
        t1 = t1.min(enter_t);
    }
    if t0 >= t1 {
        let mid = p0.lerp(p1, 0.5);
        (mid, mid)
    } else {
        (p0.lerp(p1, t0), p0.lerp(p1, t1))
    }
}

#[allow(clippy::too_many_arguments)]
fn emit_trimmed_line(
    a: Vec2,
    b: Vec2,
    width_pt: f64,
    cap: LineCap,
    dashed: bool,
    crossing_blockers: &[CrossingBlocker],
    all_labels: &[(AtomId, Rect, Rect)],
    out: &mut Vec<DisplayLine>,
) {
    // Collect blocked intervals [t_lo, t_hi] from crossing halos AND all label tight-ink boxes
    // (slightly inflated so f32 rounding never produces a grazing hit).
    let mut blocked: Vec<(f64, f64)> = Vec::new();
    let seg_vec = b.sub(a);
    let seg_len = seg_vec.length();
    if !crossing_blockers.is_empty() && seg_len > 1e-6 {
        let seg_u = seg_vec.scale(1.0 / seg_len);
        for blk in crossing_blockers {
            if let Some((t_seg, t_blk)) = segment_intersection(a, b, blk.p0, blk.p1)
                && t_seg > 0.02
                && t_seg < 0.98
                && t_blk > 0.02
                && t_blk < 0.98
            {
                let blk_u = blk.p1.sub(blk.p0).normalized();
                let sin_theta = seg_u.cross(blk_u).abs().clamp(0.45, 1.0);
                let gap_along = blk.halo_half / sin_theta;
                let dt = (gap_along / seg_len).clamp(0.02, 0.35);
                blocked.push(((t_seg - dt).max(0.0), (t_seg + dt).min(1.0)));
            }
        }
    }
    let safety_pad = (width_pt * 0.5).max(0.25);
    for &(_, tight, _) in all_labels {
        if let Some((t_lo, t_hi)) = tight.inflate(safety_pad).segment_overlap(a, b) {
            blocked.push((t_lo, t_hi));
        }
    }
    blocked.sort_by(|x, y| x.0.total_cmp(&y.0));

    // Subtract blocked intervals from [0.0, 1.0].
    let mut cursor = 0.0_f64;
    for (lo, hi) in blocked {
        if lo > cursor + 1e-4 {
            let seg_a = a.lerp(b, cursor);
            let seg_b = a.lerp(b, lo.min(1.0));
            if seg_b.sub(seg_a).length() > 0.15 {
                out.push(DisplayLine {
                    x1: seg_a.x as f32,
                    y1: seg_a.y as f32,
                    x2: seg_b.x as f32,
                    y2: seg_b.y as f32,
                    width_pt: width_pt as f32,
                    color_rgba: COLOR_INK_BLACK,
                    cap,
                    dashed,
                });
            }
        }
        cursor = cursor.max(hi);
        if cursor >= 1.0 {
            return;
        }
    }
    if 1.0 > cursor + 1e-4 {
        let seg_a = a.lerp(b, cursor);
        let seg_b = b;
        if seg_b.sub(seg_a).length() > 0.15 {
            out.push(DisplayLine {
                x1: seg_a.x as f32,
                y1: seg_a.y as f32,
                x2: seg_b.x as f32,
                y2: seg_b.y as f32,
                width_pt: width_pt as f32,
                color_rgba: COLOR_INK_BLACK,
                cap,
                dashed,
            });
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn emit_double_bond(
    bond: &SceneBond,
    p0: Vec2,
    p1: Vec2,
    s0: Vec2,
    s1: Vec2,
    u: Vec2,
    left_n: Vec2,
    dbl_sep: f64,
    plain_w: f64,
    neighbors: &BTreeMap<AtomId, Vec<(AtomId, BondId)>>,
    atom_pos: &BTreeMap<AtomId, Vec2>,
    label_boxes: &BTreeMap<AtomId, (Rect, Rect)>,
    ring_idx: Option<usize>,
    rings: &[RingCycle],
    blockers: &[CrossingBlocker],
    all_labels: &[(AtomId, Rect, Rect)],
    out: &mut Vec<DisplayLine>,
) {
    let deg0 = neighbors.get(&bond.begin).map_or(0, Vec::len);
    let deg1 = neighbors.get(&bond.end).map_or(0, Vec::len);
    let symmetric = match bond.double_bond_offset {
        DoubleBondOffset::Center => true,
        DoubleBondOffset::Left | DoubleBondOffset::Right => false,
        DoubleBondOffset::Auto => ring_idx.is_none() && (deg0 == 1 || deg1 == 1 || (deg0 <= 2 && deg1 <= 2)),
    };

    if symmetric {
        let half = left_n.scale(dbl_sep * 0.5);
        for sign in [-1.0_f64, 1.0_f64] {
            let off = half.scale(sign);
            let (a, b) = trim_segment_for_endpoints(
                p0.add(off),
                p1.add(off),
                label_boxes.get(&bond.begin).map(|(_, m)| *m),
                label_boxes.get(&bond.end).map(|(_, m)| *m),
            );
            if b.sub(a).dot(u) > 0.2 {
                emit_trimmed_line(
                    a, b, plain_w, LineCap::Round, false, blockers, all_labels, out,
                );
            }
        }
        return;
    }

    // Ring or explicit Left/Right offset: primary centerline + mitered offset secondary bar.
    emit_trimmed_line(
        s0, s1, plain_w, LineCap::Round, false, blockers, all_labels, out,
    );

    let side = choose_ring_inward_sign(bond, p0, p1, left_n, ring_idx, rings, atom_pos);
    let inward = left_n.scale(side);
    let seg_len = s1.sub(s0).length();

    let miter0 = if label_boxes.contains_key(&bond.begin) {
        0.0
    } else {
        compute_miter_inset(bond.begin, bond.end, u, inward, dbl_sep, neighbors, atom_pos)
            .min(seg_len * 0.32)
    };
    let miter1 = if label_boxes.contains_key(&bond.end) {
        0.0
    } else {
        compute_miter_inset(
            bond.end,
            bond.begin,
            u.scale(-1.0),
            inward,
            dbl_sep,
            neighbors,
            atom_pos,
        )
        .min(seg_len * 0.32)
    };

    let off = inward.scale(dbl_sep);
    let a = s0.add(u.scale(miter0)).add(off);
    let b = s1.sub(u.scale(miter1)).add(off);
    if b.sub(a).dot(u) > 0.2 {
        emit_trimmed_line(
            a, b, plain_w, LineCap::Round, false, blockers, all_labels, out,
        );
    }
}

fn compute_miter_inset(
    vertex: AtomId,
    other_end: AtomId,
    bond_dir_out: Vec2,
    inward: Vec2,
    dbl_sep: f64,
    neighbors: &BTreeMap<AtomId, Vec<(AtomId, BondId)>>,
    atom_pos: &BTreeMap<AtomId, Vec2>,
) -> f64 {
    let vpos = atom_pos[&vertex];
    let Some(nbrs) = neighbors.get(&vertex) else {
        return dbl_sep * 0.55;
    };
    let mut best_inset: Option<f64> = None;
    for &(nbr, _) in nbrs {
        if nbr == other_end {
            continue;
        }
        let dir_n = atom_pos[&nbr].sub(vpos).normalized();
        if dir_n.dot(inward) > 0.05 {
            let cos_theta = bond_dir_out.dot(dir_n).clamp(-0.98, 0.98);
            let theta = cos_theta.acos();
            let half_tan = (theta * 0.5).tan();
            if half_tan > 0.1 {
                let inset = dbl_sep / half_tan;
                best_inset = Some(best_inset.map_or(inset, |prev| prev.max(inset)));
            }
        }
    }
    best_inset.unwrap_or(dbl_sep * 0.55).clamp(dbl_sep * 0.25, dbl_sep * 1.8)
}

#[allow(clippy::too_many_arguments)]
fn emit_solid_wedge(
    p0: Vec2,
    p1: Vec2,
    s0: Vec2,
    s1: Vec2,
    plain_w: f64,
    bold_w: f64,
    margin: f64,
    begin_ink: Option<Rect>,
    end_ink: Option<Rect>,
    begin_badge_r: Option<f64>,
    end_badge_r: Option<f64>,
    all_labels: &[(AtomId, Rect, Rect)],
    out: &mut Vec<DisplayPolygon>,
) {
    let half_w0 = plain_w * 0.5;
    let half_wb = bold_w * 0.5;
    let axis = p1.sub(p0);
    let len = axis.length();
    if len < 1e-6 {
        return;
    }
    let u = axis.scale(1.0 / len);
    let n = u.left_normal();

    // Minimum visible tapered wedge span so dense/bulky labels can never silently omit a stereobond.
    let min_wedge_len = 2.4_f64.min(len * 0.35).max(0.8_f64.min(len * 0.75));
    let min_dt = (min_wedge_len / len).clamp(0.05, 0.90);

    let badge_t0 = begin_badge_r.map_or(0.0, |r| ((r + half_w0) / len).clamp(0.0, 0.95));
    let badge_t1 = end_badge_r.map_or(1.0, |r| (1.0 - (r + half_wb) / len).clamp(0.05, 1.0));

    // Track parametric trim along p0 -> p1 so both label clearance and incident AtomBadge
    // circle clearance are honored monotonically.
    let mut t0 = (s0.sub(p0).dot(u) / len).clamp(0.0, 1.0).max(badge_t0);
    let mut t1 = (s1.sub(p0).dot(u) / len).clamp(0.0, 1.0).min(badge_t1);
    if let Some(b_ink) = begin_ink
        && let Some((_, exit_t)) = b_ink.inflate(margin + half_w0).segment_overlap(p0, p1)
    {
        t0 = t0.max(exit_t);
    }
    if let Some(e_ink) = end_ink
        && let Some((enter_t, _)) = e_ink.inflate(margin + half_wb).segment_overlap(p0, p1)
    {
        t1 = t1.min(enter_t);
    }
    t0 = t0.max(badge_t0);
    t1 = t1.min(badge_t1);

    // If bulky endpoint margin boxes left less than `min_wedge_len`, tighten endpoint clearance
    // down toward tight glyph ink boxes first, then clamp around the midpoint so `t1 - t0 >= min_dt`.
    if t1 - t0 < min_dt {
        let mut tight_t0 = badge_t0;
        let mut tight_t1 = badge_t1;
        if let Some(b_ink) = begin_ink
            && let Some((_, exit_t)) = b_ink.inflate(0.15).segment_overlap(p0, p1)
        {
            tight_t0 = tight_t0.max(exit_t);
        }
        if let Some(e_ink) = end_ink
            && let Some((enter_t, _)) = e_ink.inflate(0.15).segment_overlap(p0, p1)
        {
            tight_t1 = tight_t1.min(enter_t);
        }
        if tight_t1 - tight_t0 >= min_dt {
            t0 = tight_t0;
            t1 = tight_t1;
        } else {
            let lo = badge_t0.min(0.45);
            let hi = badge_t1.max(lo + 0.10).min(1.0);
            let span = min_dt.min(hi - lo);
            let mid = (0.5 * (tight_t0 + tight_t1)).clamp(lo + 0.5 * span, hi - 0.5 * span);
            t0 = mid - 0.5 * span;
            t1 = mid + 0.5 * span;
        }
    }

    let w0 = p0.lerp(p1, t0);
    let w1 = p0.lerp(p1, t1);
    let avail_len = w1.sub(w0).length().max(1e-6);
    let min_scale = (min_wedge_len / avail_len).clamp(0.22, 1.0);

    // Iteratively back off wide end slightly if any non-incident dense label box touches the polygon,
    // clamping to `min_scale` so `0` stereowedges are ever dropped silently.
    let mut end_scale = 1.0_f64;
    for _ in 0..10 {
        let cur_scale = end_scale.max(min_scale);
        let cur_w1 = w0.lerp(w1, cur_scale);
        let pts = [
            w0.add(n.scale(half_w0)),
            cur_w1.add(n.scale(half_wb)),
            cur_w1.sub(n.scale(half_wb)),
            w0.sub(n.scale(half_w0)),
        ];
        let hits_any = all_labels
            .iter()
            .any(|&(_, tight, _)| polygon_intersects_rect(&pts, &tight.inflate(0.1)));
        if !hits_any {
            out.push(DisplayPolygon {
                color_rgba: COLOR_INK_BLACK,
                points: pts.iter().map(|p| [p.x as f32, p.y as f32]).collect(),
            });
            return;
        }
        if cur_scale <= min_scale + 1e-6 {
            break;
        }
        end_scale = (end_scale * 0.85).max(min_scale);
    }

    // Fallback under extreme dense bulky labels: try sliding a minimum-length tapered wedge window
    // with a slightly slimmer (yet unmistakably tapered) wide end before emitting unconditionally.
    let slim_half_wb = (half_w0 * 1.85).max(half_wb * 0.65).min(half_wb);
    for anchor_frac in [0.0_f64, 0.5, 1.0] {
        let start_frac = anchor_frac * (1.0 - min_scale);
        let end_frac = start_frac + min_scale;
        let cand_w0 = w0.lerp(w1, start_frac);
        let cand_w1 = w0.lerp(w1, end_frac);
        let pts = [
            cand_w0.add(n.scale(half_w0)),
            cand_w1.add(n.scale(slim_half_wb)),
            cand_w1.sub(n.scale(slim_half_wb)),
            cand_w0.sub(n.scale(half_w0)),
        ];
        let hits_any = all_labels
            .iter()
            .any(|&(_, tight, _)| polygon_intersects_rect(&pts, &tight.inflate(0.05)));
        if !hits_any {
            out.push(DisplayPolygon {
                color_rgba: COLOR_INK_BLACK,
                points: pts.iter().map(|p| [p.x as f32, p.y as f32]).collect(),
            });
            return;
        }
    }

    let clamped_w1 = w0.lerp(w1, min_scale);
    let clamped_pts = [
        w0.add(n.scale(half_w0)),
        clamped_w1.add(n.scale(slim_half_wb)),
        clamped_w1.sub(n.scale(slim_half_wb)),
        w0.sub(n.scale(half_w0)),
    ];
    out.push(DisplayPolygon {
        color_rgba: COLOR_INK_BLACK,
        points: clamped_pts.iter().map(|p| [p.x as f32, p.y as f32]).collect(),
    });
}

#[allow(clippy::too_many_arguments)]
fn emit_hashed_wedge(
    s0: Vec2,
    s1: Vec2,
    plain_w: f64,
    bold_w: f64,
    hash_step: f64,
    blockers: &[CrossingBlocker],
    all_labels: &[(AtomId, Rect, Rect)],
    out: &mut Vec<DisplayLine>,
) {
    let seg = s1.sub(s0);
    let len = seg.length();
    if len < 0.4 {
        return;
    }
    let n = seg.normalized().left_normal();
    let count = ((len / hash_step.max(0.8)).round() as usize).max(3);
    for i in 0..=count {
        let t = (i as f64) / (count as f64);
        let center = s0.lerp(s1, t);
        let half_w = 0.5 * (plain_w + (bold_w - plain_w) * t);
        let a = center.add(n.scale(half_w));
        let b = center.sub(n.scale(half_w));
        // Skip hash bars that sit directly under a crossing foreground bond's halo.
        let blocked_by_crossing = blockers.iter().any(|blk| {
            point_segment_distance(center, blk.p0, blk.p1) < blk.halo_half
        });
        if blocked_by_crossing {
            continue;
        }
        emit_trimmed_line(a, b, plain_w, LineCap::Butt, false, &[], all_labels, out);
    }
}

fn emit_wavy_bond(
    s0: Vec2,
    s1: Vec2,
    plain_w: f64,
    amplitude: f64,
    all_labels: &[(AtomId, Rect, Rect)],
    out: &mut Vec<DisplayLine>,
) {
    let seg = s1.sub(s0);
    let len = seg.length();
    if len < 0.5 {
        return;
    }
    let n = seg.normalized().left_normal();
    let half_waves = ((len / 2.4).round() as usize).max(4);
    let mut prev = s0;
    for i in 1..=half_waves {
        let t = (i as f64) / (half_waves as f64);
        let amp = if i == half_waves {
            0.0
        } else if i % 2 == 1 {
            amplitude
        } else {
            -amplitude
        };
        let curr = s0.lerp(s1, t).add(n.scale(amp));
        emit_trimmed_line(prev, curr, plain_w, LineCap::Round, false, &[], all_labels, out);
        prev = curr;
    }
}

// ---------------------------------------------------------------------------
// On-canvas CIP stereodescriptors (`(R)`, `(S)`, `(E)`, `(Z)`) & Atom Numbers
// ---------------------------------------------------------------------------

fn clean_annotation_text(raw: &str) -> Option<String> {
    let cleaned = raw.replace(['\r', '\n'], " ");
    let trimmed = cleaned.trim();
    if trimmed.is_empty() {
        None
    } else {
        Some(trimmed.to_owned())
    }
}

fn format_cip_label(raw: &str) -> Option<String> {
    let cleaned = clean_annotation_text(raw)?;
    if cleaned.starts_with('(') && cleaned.ends_with(')') && cleaned.len() >= 3 {
        Some(cleaned)
    } else {
        Some(format!("({cleaned})"))
    }
}

#[allow(clippy::too_many_arguments)]
fn shape_annotation_text(
    fonts: &mut FontRegistry,
    layout_cx: &mut LayoutContext<()>,
    scale_cx: &mut ScaleContext,
    text: String,
    face: FontFace,
    size_pt: f64,
    italic: bool,
    color_rgba: u32,
    include_outlines: bool,
) -> ShapedRichText {
    let rich = RichText {
        runs: vec![RichRun {
            text,
            bold: false,
            italic,
            color: None,
            script: TextScript::Normal,
        }],
    };
    let style = RichTextStyle {
        face,
        size_pt,
        color_rgba,
        align: TextAlign::Center,
        line_height: 1.25,
        force_bold: false,
    };
    shape_rich_text_with_options(fonts, layout_cx, scale_cx, &rich, &style, include_outlines)
}

fn compute_component_centroids(
    scene: &SceneGraph,
    atom_pos: &BTreeMap<AtomId, Vec2>,
    atom_to_mol: &BTreeMap<AtomId, usize>,
    num_groups: usize,
) -> Vec<Vec2> {
    let mut sums = vec![Vec2::new(0.0, 0.0); num_groups];
    let mut counts = vec![0usize; num_groups];
    for atom in &scene.atoms {
        if let (Some(&pos), Some(&ci)) = (atom_pos.get(&atom.id), atom_to_mol.get(&atom.id))
            && ci < num_groups
            && pos.x.is_finite()
            && pos.y.is_finite()
        {
            sums[ci] = sums[ci].add(pos);
            counts[ci] += 1;
        }
    }
    sums.into_iter()
        .zip(counts)
        .map(|(s, c)| {
            if c > 0 {
                s.scale(1.0 / (c as f64))
            } else {
                Vec2::new(0.0, 0.0)
            }
        })
        .collect()
}

fn normalize_angle(a: f64) -> f64 {
    a.rem_euclid(TAU)
}

fn angular_diff(a: f64, b: f64) -> f64 {
    let d = (a - b).abs().rem_euclid(TAU);
    d.min(TAU - d)
}

/// Computes prioritized unit-vector candidate directions around an atom.
///
/// - When `opposite_of` is `None`: ranks open angular sectors by gap width descending
///   (largest open angular bisector first), breaking near-ties outward away from the
///   molecule centroid.
/// - When `opposite_of` is `Some(cip_dir)`: prioritizes open bisectors on the side opposite
///   `cip_dir` so synced atom numbers sit cleanly across from CIP badges.
fn candidate_atom_directions(
    nbr_dirs: &[Vec2],
    outward_hint: Vec2,
    opposite_of: Option<Vec2>,
) -> Vec<Vec2> {
    let hint = if outward_hint.length() > 1e-6 {
        outward_hint.normalized()
    } else {
        Vec2::new(0.0, -1.0)
    };

    let mut angles: Vec<f64> = nbr_dirs
        .iter()
        .filter(|d| d.length() > 1e-6)
        .map(|d| normalize_angle(d.y.atan2(d.x)))
        .collect();
    angles.sort_by(f64::total_cmp);

    // Deduplicate nearly collinear neighbor rays.
    let mut unique_angles: Vec<f64> = Vec::with_capacity(angles.len());
    for a in angles {
        if unique_angles.last().is_none_or(|&prev| (a - prev) > 0.02) {
            unique_angles.push(a);
        }
    }
    if unique_angles.len() >= 2
        && (TAU - unique_angles[unique_angles.len() - 1] + unique_angles[0]) <= 0.02
    {
        unique_angles.pop();
    }

    // Build `(angle, effective_gap)` candidates from open sectors between consecutive bonds.
    let mut sectors: Vec<(f64, f64)> = Vec::new();
    match unique_angles.len() {
        0 => {
            let base = normalize_angle(hint.y.atan2(hint.x));
            for k in 0..8 {
                let a = normalize_angle(base + (k as f64) * FRAC_PI_4);
                sectors.push((a, TAU - (k as f64) * 0.15));
            }
        }
        1 => {
            let opp = normalize_angle(unique_angles[0] + PI);
            sectors.push((opp, TAU));
            for &(deg, weight) in &[
                (35.0_f64, 4.8_f64),
                (-35.0, 4.8),
                (70.0, 3.8),
                (-70.0, 3.8),
                (105.0, 2.8),
                (-105.0, 2.8),
                (135.0, 1.8),
                (-135.0, 1.8),
            ] {
                sectors.push((normalize_angle(opp + deg.to_radians()), weight));
            }
        }
        k => {
            for i in 0..k {
                let a0 = unique_angles[i];
                let a1 = if i + 1 < k {
                    unique_angles[i + 1]
                } else {
                    unique_angles[0] + TAU
                };
                let gap = a1 - a0;
                let bisector = normalize_angle(a0 + 0.5 * gap);
                sectors.push((bisector, gap));
                if gap > 2.2 {
                    for &off in &[-0.42_f64, 0.42] {
                        sectors.push((normalize_angle(bisector + off), gap * 0.65));
                    }
                    for &off in &[-0.84_f64, 0.84] {
                        sectors.push((normalize_angle(bisector + off), gap * 0.45));
                    }
                }
                if gap > 3.2 {
                    for &off in &[-1.22_f64, 1.22] {
                        sectors.push((normalize_angle(bisector + off), gap * 0.35));
                    }
                }
            }
        }
    }

    let mut ranked: Vec<(Vec2, f64)> = Vec::with_capacity(sectors.len() + 17);

    if let Some(cip_dir) = opposite_of {
        let opp_dir = cip_dir.scale(-1.0).normalized();
        let opp_angle = normalize_angle(opp_dir.y.atan2(opp_dir.x));
        let opp_clears_bonds = unique_angles
            .iter()
            .all(|&ba| angular_diff(opp_angle, ba) >= 0.35);
        if opp_clears_bonds {
            ranked.push((opp_dir, 10.0));
        }
        for (ang, gap) in sectors {
            let d = Vec2::new(ang.cos(), ang.sin());
            let opp_dot = d.dot(opp_dir);
            let score = opp_dot * 2.4 + (gap / PI) * 1.1 + 0.15 * d.dot(hint);
            ranked.push((d, score));
        }
    } else {
        for (ang, gap) in sectors {
            let d = Vec2::new(ang.cos(), ang.sin());
            let aesthetic = 0.03 * d.x - 0.04 * d.y;
            let score = gap * 4.0 + 0.35 * d.dot(hint) + aesthetic;
            ranked.push((d, score));
        }
    }

    ranked.sort_by(|a, b| b.1.total_cmp(&a.1));

    let mut dirs: Vec<Vec2> = Vec::with_capacity(ranked.len() + 16);
    let mut push_unique = |cand: Vec2| {
        if !dirs.iter().any(|existing| existing.dot(cand) > 0.995) {
            dirs.push(cand);
        }
    };
    for (d, _) in ranked {
        push_unique(d);
    }

    // Append 16 evenly spaced compass fallbacks starting from the preferred direction.
    let base_dir = opposite_of.map_or(hint, |c| c.scale(-1.0).normalized());
    let base_ang = normalize_angle(base_dir.y.atan2(base_dir.x));
    for i in 0..16 {
        let a = normalize_angle(base_ang + (i as f64) * (TAU / 16.0));
        push_unique(Vec2::new(a.cos(), a.sin()));
    }

    dirs
}

fn is_rect_collision_free(
    cand: Rect,
    lines: &[DisplayLine],
    poly_verts: &[Vec<Vec2>],
    label_occupied: &[Rect],
    extra_occupied: &[Rect],
    pad: f64,
) -> bool {
    // Check using the exact f32-rounded rect that `LabelBox` stores so
    // `DisplayScene::count_bond_label_overlaps()` is guaranteed 0 after f64->f32 conversion.
    let cand_f32 = cand.to_f32().to_rect();
    for occ in label_occupied {
        if rect_distance(&cand_f32, occ) < MIN_LABEL_CLEARANCE_PT + 0.08 {
            return false;
        }
    }
    let check = cand_f32.inflate(pad);
    for occ in extra_occupied {
        if check.intersects(occ) {
            return false;
        }
    }
    for line in lines {
        let a = Vec2::new(f64::from(line.x1), f64::from(line.y1));
        let b = Vec2::new(f64::from(line.x2), f64::from(line.y2));
        let half_w = f64::from(line.width_pt) * 0.5;
        if segment_rect_distance(a, b, &check) < half_w + 0.05 {
            return false;
        }
    }
    for pts in poly_verts {
        if polygon_intersects_rect(pts, &check) {
            return false;
        }
    }
    true
}

#[allow(clippy::too_many_arguments)]
fn find_annotation_placement(
    anchor: Vec2,
    base_ink: Rect,
    atom_box: Option<Rect>,
    badge_r: Option<f64>,
    plain_w: f64,
    dirs: &[Vec2],
    lines: &[DisplayLine],
    poly_verts: &[Vec<Vec2>],
    label_occupied: &[Rect],
    extra_occupied: &[Rect],
) -> Option<(Vec2, Vec2)> {
    let base_center = base_ink.center();
    let hx = (base_ink.max_x - base_ink.min_x) * 0.5;
    let hy = (base_ink.max_y - base_ink.min_y) * 0.5;

    let base_radius = |dir: Vec2| -> f64 {
        let proj = hx * dir.x.abs() + hy * dir.y.abs();
        if let Some(abox) = atom_box {
            let far = anchor.add(dir.scale(1000.0));
            let exit_d = abox
                .segment_overlap(anchor, far)
                .map_or(0.0, |(_, t1)| t1 * 1000.0);
            exit_d + 1.65 + proj
        } else if let Some(r) = badge_r {
            r + 1.65 + proj
        } else {
            plain_w * 0.5 + 1.6 + proj
        }
    };

    // Pass 1: Preferred tight neighborhood around the atom, prioritizing top bisectors first.
    let tight_extras = [0.0_f64, 1.0, 2.2, 3.6];
    for &dir in dirs {
        let r0 = base_radius(dir);
        for &extra in &tight_extras {
            let center = anchor.add(dir.scale(r0 + extra));
            let cand = base_ink.translate(center.sub(base_center));
            if is_rect_collision_free(cand, lines, poly_verts, label_occupied, extra_occupied, 0.7) {
                return Some((center, dir));
            }
        }
    }

    // Pass 2: Medium-distance expansion keeping label as close as possible.
    let medium_extras = [5.0_f64, 7.0, 9.5, 12.5, 16.0, 20.0];
    for &extra in &medium_extras {
        for &dir in dirs {
            let r0 = base_radius(dir);
            let center = anchor.add(dir.scale(r0 + extra));
            let cand = base_ink.translate(center.sub(base_center));
            if is_rect_collision_free(cand, lines, poly_verts, label_occupied, extra_occupied, 0.4) {
                return Some((center, dir));
            }
        }
    }

    // Pass 3: Guaranteed outer clearance fallback for extremely dense cages (e.g., Paclitaxel).
    for step in 0..24 {
        let extra = 24.0 + (step as f64) * 4.0;
        for &dir in dirs {
            let r0 = base_radius(dir);
            let center = anchor.add(dir.scale(r0 + extra));
            let cand = base_ink.translate(center.sub(base_center));
            if is_rect_collision_free(cand, lines, poly_verts, label_occupied, extra_occupied, 0.15) {
                return Some((center, dir));
            }
        }
    }

    None
}

#[allow(clippy::too_many_arguments)]
fn find_bond_cip_placement(
    p0: Vec2,
    p1: Vec2,
    base_ink: Rect,
    prefer_side: f64,
    bar_offset: f64,
    plain_w: f64,
    lines: &[DisplayLine],
    poly_verts: &[Vec<Vec2>],
    label_occupied: &[Rect],
    extra_occupied: &[Rect],
) -> Option<Vec2> {
    let axis = p1.sub(p0);
    let len = axis.length();
    if len < 1e-6 {
        return None;
    }
    let u = axis.scale(1.0 / len);
    let left_n = u.left_normal();
    let mid = p0.lerp(p1, 0.5);
    let base_center = base_ink.center();
    let hx = (base_ink.max_x - base_ink.min_x) * 0.5;
    let hy = (base_ink.max_y - base_ink.min_y) * 0.5;

    let prefer = if prefer_side.is_finite() && prefer_side.abs() > 0.5 {
        prefer_side.signum()
    } else {
        1.0
    };
    let sides = [prefer, -prefer];
    let along_shifts = [0.0_f64, len * 0.18, -len * 0.18];

    // Pass 1: Preferred side then opposite side close to the double bond.
    for &side in &sides {
        let n = left_n.scale(side);
        let proj = hx * n.x.abs() + hy * n.y.abs();
        let base_off = bar_offset + plain_w * 0.5 + 1.6 + proj;
        for &extra in &[0.0_f64, 1.2, 2.6, 4.2] {
            for &shift in &along_shifts {
                let center = mid.add(u.scale(shift)).add(n.scale(base_off + extra));
                let cand = base_ink.translate(center.sub(base_center));
                if is_rect_collision_free(
                    cand,
                    lines,
                    poly_verts,
                    label_occupied,
                    extra_occupied,
                    0.7,
                ) {
                    return Some(center);
                }
            }
        }
    }

    // Pass 2: Expanded perpendicular / radial clearance fallback.
    for step in 0..24 {
        let extra = 6.0 + (step as f64) * 3.5;
        for &side in &sides {
            let n = left_n.scale(side);
            let proj = hx * n.x.abs() + hy * n.y.abs();
            let base_off = bar_offset + plain_w * 0.5 + 1.6 + proj;
            let center = mid.add(n.scale(base_off + extra));
            let cand = base_ink.translate(center.sub(base_center));
            if is_rect_collision_free(
                cand,
                lines,
                poly_verts,
                label_occupied,
                extra_occupied,
                0.25,
            ) {
                return Some(center);
            }
        }
    }

    None
}

#[allow(clippy::too_many_arguments)]
fn layout_cip_and_atom_numbers(
    scene: &SceneGraph,
    options: LayoutOptions,
    include_outlines: bool,
    face: FontFace,
    font_size: f64,
    plain_w: f64,
    dbl_sep: f64,
    margin: f64,
    scheme_runs_start: usize,
    atom_pos: &BTreeMap<AtomId, Vec2>,
    atom_map: &BTreeMap<AtomId, &SceneAtom>,
    neighbors: &BTreeMap<AtomId, Vec<(AtomId, BondId)>>,
    bond_ring_map: &BTreeMap<BondId, usize>,
    rings: &[RingCycle],
    label_boxes_map: &BTreeMap<AtomId, (Rect, Rect)>,
    atom_to_mol: &BTreeMap<AtomId, usize>,
    fonts: &mut FontRegistry,
    layout_cx: &mut LayoutContext<()>,
    scale_cx: &mut ScaleContext,
    lines: &[DisplayLine],
    polygons: &[DisplayPolygon],
    glyph_runs: &mut Vec<DisplayGlyphRun>,
    glyph_outlines: &mut Vec<GlyphOutline>,
    label_boxes: &mut Vec<LabelBox>,
    mol_groups: &mut [SemanticGroup],
) {
    let poly_verts: Vec<Vec<Vec2>> = polygons
        .iter()
        .map(|p| {
            p.points
                .iter()
                .map(|pt| Vec2::new(f64::from(pt[0]), f64::from(pt[1])))
                .collect()
        })
        .collect();

    let comp_centroids = compute_component_centroids(scene, atom_pos, atom_to_mol, mol_groups.len());

    // Pre-populate exact tight-ink rects of existing atom/aldehyde labels (enforcing
    // >= MIN_LABEL_CLEARANCE_PT against all other LabelBoxes) and extra obstacles (badges, scheme text).
    let mut label_occupied: Vec<Rect> = Vec::with_capacity(label_boxes.len() + scene.atoms.len());
    for lb in label_boxes.iter() {
        label_occupied.push(lb.tight_ink.to_rect());
    }
    let mut extra_occupied: Vec<Rect> = Vec::with_capacity(scene.atoms.len());
    for atom in &scene.atoms {
        if let Some(badge) = atom.badge.as_ref()
            && badge.radius_pt.is_finite()
            && badge.radius_pt > 0.0
            && let Some(&pos) = atom_pos.get(&atom.id)
        {
            extra_occupied.push(Rect::from_point(pos).inflate(badge.radius_pt + 0.75));
        }
    }
    for run in &glyph_runs[scheme_runs_start..] {
        let x0 = f64::from(run.x);
        let y_base = f64::from(run.y);
        let w = f64::from(run.ink_width_pt).max(0.0);
        let h = f64::from(run.font_size_pt);
        extra_occupied.push(Rect::new(x0, y_base - h * 0.8, x0 + w, y_base + h * 0.25).inflate(0.5));
    }

    let mut cip_dir_by_atom: BTreeMap<AtomId, Vec2> = BTreeMap::new();

    // 1. Render italic CIP stereodescriptors (`(R)`, `(S)`, `(r)`, `(s)`, `(E)`, `(Z)`).
    if options.show_cip_labels {
        let cip_size = (font_size * 0.70).clamp(5.5, 7.5);
        let cip_color = if options.monochrome {
            COLOR_INK_BLACK
        } else {
            0x1D4E_D8FF
        };

        // 1a. Atom stereocenters (`SceneAtom.cip`).
        for atom in &scene.atoms {
            let Some(raw_cip) = atom.cip.as_deref() else {
                continue;
            };
            let Some(label_text) = format_cip_label(raw_cip) else {
                continue;
            };
            let Some(&pos) = atom_pos.get(&atom.id) else {
                continue;
            };

            let mut shaped = shape_annotation_text(
                fonts,
                layout_cx,
                scale_cx,
                label_text,
                face,
                cip_size,
                true,
                cip_color,
                include_outlines,
            );
            let base_ink = if shaped.ink.is_empty() {
                shaped.cap_box
            } else {
                shaped.ink
            };
            if base_ink.is_empty() {
                continue;
            }

            let nbr_dirs = neighbor_dirs(atom.id, neighbors, atom_pos);
            let outward_hint = atom_to_mol
                .get(&atom.id)
                .and_then(|&ci| comp_centroids.get(ci))
                .map(|c| pos.sub(*c))
                .unwrap_or_else(|| Vec2::new(0.0, -1.0));
            let dirs = candidate_atom_directions(&nbr_dirs, outward_hint, None);

            let atom_box = label_boxes_map.get(&atom.id).map(|(t, _)| *t);
            let badge_r = atom_map
                .get(&atom.id)
                .and_then(|a| a.badge.as_ref())
                .map(|b| b.radius_pt)
                .filter(|r| r.is_finite() && *r > 0.0);

            if let Some((center, chosen_dir)) = find_annotation_placement(
                pos,
                base_ink,
                atom_box,
                badge_r,
                plain_w,
                &dirs,
                lines,
                &poly_verts,
                &label_occupied,
                &extra_occupied,
            ) {
                let shift = center.sub(base_ink.center());
                shaped.translate(shift);
                let final_ink = base_ink.translate(shift);
                label_occupied.push(final_ink.to_f32().to_rect());
                label_boxes.push(LabelBox {
                    atom_id: atom.id,
                    tight_ink: final_ink.to_f32(),
                    margin_box: final_ink.inflate(margin).to_f32(),
                });
                let run_start = glyph_runs.len();
                let out_start = glyph_outlines.len();
                glyph_runs.extend(shaped.glyph_runs);
                glyph_outlines.extend(shaped.outlines);
                if let Some(&comp_idx) = atom_to_mol.get(&atom.id) {
                    mol_groups[comp_idx]
                        .glyph_run_indices
                        .extend(run_start..glyph_runs.len());
                    mol_groups[comp_idx]
                        .glyph_outline_indices
                        .extend(out_start..glyph_outlines.len());
                }
                cip_dir_by_atom.insert(atom.id, chosen_dir);
            }
        }

        // 1b. Double-bond / stereogenic-bond CIP labels (`SceneBond.cip`: `(E)`, `(Z)`).
        for bond in &scene.bonds {
            let Some(raw_cip) = bond.cip.as_deref() else {
                continue;
            };
            let Some(label_text) = format_cip_label(raw_cip) else {
                continue;
            };
            let (Some(&p0), Some(&p1)) = (atom_pos.get(&bond.begin), atom_pos.get(&bond.end))
            else {
                continue;
            };
            let axis = p1.sub(p0);
            if axis.length() < 1e-6 {
                continue;
            }

            let mut shaped = shape_annotation_text(
                fonts,
                layout_cx,
                scale_cx,
                label_text,
                face,
                cip_size,
                true,
                cip_color,
                include_outlines,
            );
            let base_ink = if shaped.ink.is_empty() {
                shaped.cap_box
            } else {
                shaped.ink
            };
            if base_ink.is_empty() {
                continue;
            }

            let left_n = axis.normalized().left_normal();
            let ring_idx = bond_ring_map.get(&bond.id).copied();
            let ring_inward = ring_idx
                .map(|_| choose_ring_inward_sign(bond, p0, p1, left_n, ring_idx, rings, atom_pos))
                .unwrap_or(0.0);
            let prefer_side = if ring_inward.abs() > 0.5 {
                -ring_inward
            } else {
                let mid = p0.lerp(p1, 0.5);
                let centroid = atom_to_mol
                    .get(&bond.begin)
                    .and_then(|&ci| comp_centroids.get(ci))
                    .copied()
                    .unwrap_or(mid);
                let dot = mid.sub(centroid).dot(left_n);
                if dot.abs() > 1e-3 {
                    dot.signum()
                } else if left_n.y <= 0.0 {
                    1.0
                } else {
                    -1.0
                }
            };
            let bar_offset = match bond.order {
                BondOrder::Double | BondOrder::Aromatic | BondOrder::Triple => dbl_sep,
                BondOrder::Quadruple => dbl_sep * 1.5,
                BondOrder::Single => 0.0,
            };

            if let Some(center) = find_bond_cip_placement(
                p0,
                p1,
                base_ink,
                prefer_side,
                bar_offset,
                plain_w,
                lines,
                &poly_verts,
                &label_occupied,
                &extra_occupied,
            ) {
                let shift = center.sub(base_ink.center());
                shaped.translate(shift);
                let final_ink = base_ink.translate(shift);
                label_occupied.push(final_ink.to_f32().to_rect());
                label_boxes.push(LabelBox {
                    atom_id: bond.begin,
                    tight_ink: final_ink.to_f32(),
                    margin_box: final_ink.inflate(margin).to_f32(),
                });
                let run_start = glyph_runs.len();
                let out_start = glyph_outlines.len();
                glyph_runs.extend(shaped.glyph_runs);
                glyph_outlines.extend(shaped.outlines);
                if let Some(&comp_idx) = atom_to_mol.get(&bond.begin) {
                    mol_groups[comp_idx]
                        .glyph_run_indices
                        .extend(run_start..glyph_runs.len());
                    mol_groups[comp_idx]
                        .glyph_outline_indices
                        .extend(out_start..glyph_outlines.len());
                }
            }
        }
    }

    // 2. Render synced compact atom numbers (`SceneAtom.atom_number`).
    if options.show_atom_numbers {
        let num_size = (font_size * 0.62).clamp(5.0, 6.8);
        let num_color = if options.monochrome {
            COLOR_INK_BLACK
        } else {
            0x4755_69FF
        };

        for atom in &scene.atoms {
            let Some(raw_num) = atom.atom_number.as_deref() else {
                continue;
            };
            let Some(num_text) = clean_annotation_text(raw_num) else {
                continue;
            };
            let Some(&pos) = atom_pos.get(&atom.id) else {
                continue;
            };

            let mut shaped = shape_annotation_text(
                fonts,
                layout_cx,
                scale_cx,
                num_text,
                face,
                num_size,
                false,
                num_color,
                include_outlines,
            );
            let base_ink = if shaped.ink.is_empty() {
                shaped.cap_box
            } else {
                shaped.ink
            };
            if base_ink.is_empty() {
                continue;
            }

            let nbr_dirs = neighbor_dirs(atom.id, neighbors, atom_pos);
            let outward_hint = atom_to_mol
                .get(&atom.id)
                .and_then(|&ci| comp_centroids.get(ci))
                .map(|c| pos.sub(*c))
                .unwrap_or_else(|| Vec2::new(0.0, -1.0));
            let opposite_of = cip_dir_by_atom.get(&atom.id).copied();
            let dirs = candidate_atom_directions(&nbr_dirs, outward_hint, opposite_of);

            let atom_box = label_boxes_map.get(&atom.id).map(|(t, _)| *t);
            let badge_r = atom_map
                .get(&atom.id)
                .and_then(|a| a.badge.as_ref())
                .map(|b| b.radius_pt)
                .filter(|r| r.is_finite() && *r > 0.0);

            if let Some((center, _)) = find_annotation_placement(
                pos,
                base_ink,
                atom_box,
                badge_r,
                plain_w,
                &dirs,
                lines,
                &poly_verts,
                &label_occupied,
                &extra_occupied,
            ) {
                let shift = center.sub(base_ink.center());
                shaped.translate(shift);
                let final_ink = base_ink.translate(shift);
                label_occupied.push(final_ink.to_f32().to_rect());
                label_boxes.push(LabelBox {
                    atom_id: atom.id,
                    tight_ink: final_ink.to_f32(),
                    margin_box: final_ink.inflate(margin).to_f32(),
                });
                let run_start = glyph_runs.len();
                let out_start = glyph_outlines.len();
                glyph_runs.extend(shaped.glyph_runs);
                glyph_outlines.extend(shaped.outlines);
                if let Some(&comp_idx) = atom_to_mol.get(&atom.id) {
                    mol_groups[comp_idx]
                        .glyph_run_indices
                        .extend(run_start..glyph_runs.len());
                    mol_groups[comp_idx]
                        .glyph_outline_indices
                        .extend(out_start..glyph_outlines.len());
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// 2D NMR Connectivity Overlay Arcs (`COSY`, `HMBC`, `NOESY`)
// ---------------------------------------------------------------------------

fn quad_bezier_pt(s: Vec2, ctrl: Vec2, e: Vec2, t: f64) -> Vec2 {
    let mt = 1.0 - t;
    s.scale(mt * mt)
        .add(ctrl.scale(2.0 * mt * t))
        .add(e.scale(t * t))
}

fn quad_bezier_subcurve(s: Vec2, ctrl: Vec2, e: Vec2, t0: f64, t1: f64) -> (Vec2, Vec2, Vec2) {
    let p0 = quad_bezier_pt(s, ctrl, e, t0);
    let p2 = quad_bezier_pt(s, ctrl, e, t1);
    let p1 = s
        .scale((1.0 - t0) * (1.0 - t1))
        .add(ctrl.scale((1.0 - t0) * t1 + t0 * (1.0 - t1)))
        .add(e.scale(t0 * t1));
    (p0, p1, p2)
}

fn overlay_barbed_head(tip: Vec2, u: Vec2, len: f64, half_w: f64, color_rgba: u32) -> DisplayPolygon {
    let n = u.left_normal();
    let back = tip.sub(u.scale(len));
    let pts = [
        tip,
        back.add(n.scale(half_w)),
        tip.sub(u.scale(len * 0.74)),
        back.sub(n.scale(half_w)),
    ];
    DisplayPolygon {
        color_rgba,
        points: pts.iter().map(|p| [p.x as f32, p.y as f32]).collect(),
    }
}

fn min_polyline_distance(a: &[Vec2], b: &[Vec2]) -> f64 {
    for sa in a.windows(2) {
        for sb in b.windows(2) {
            if segments_intersect(sa[0], sa[1], sb[0], sb[1]) {
                return 0.0;
            }
        }
    }
    let mut best = f64::INFINITY;
    for &p in a {
        for seg in b.windows(2) {
            best = best.min(point_segment_distance(p, seg[0], seg[1]));
        }
    }
    for &p in b {
        for seg in a.windows(2) {
            best = best.min(point_segment_distance(p, seg[0], seg[1]));
        }
    }
    best
}

fn polygon_hits_circle(pts: &[Vec2], center: Vec2, radius: f64) -> bool {
    if pts.is_empty() || !radius.is_finite() || radius <= 0.0 {
        return false;
    }
    if point_in_polygon(center, pts) {
        return true;
    }
    let n = pts.len();
    for i in 0..n {
        if point_segment_distance(center, pts[i], pts[(i + 1) % n]) < radius {
            return true;
        }
    }
    false
}

/// Tessellates a trimmed quadratic Bezier correlation arc into `DisplayLine` segments for
/// PDF/Canvas2D/BSDS. When `dashed` is `true`, emits explicit arc-length `[2.4, 1.8]` pt dash
/// intervals (`dashed: false` per piece) so per-segment dash phase resets cannot collapse
/// short Bezier chords into a solid stroke.
fn tessellate_correlation_shaft(
    sub_s: Vec2,
    sub_ctrl: Vec2,
    sub_e: Vec2,
    stroke_w: f64,
    color_rgba: u32,
    dashed: bool,
) -> Vec<DisplayLine> {
    if !dashed {
        const SEGS: usize = 20;
        let pts: Vec<Vec2> = (0..=SEGS)
            .map(|i| quad_bezier_pt(sub_s, sub_ctrl, sub_e, (i as f64) / (SEGS as f64)))
            .collect();
        return pts
            .windows(2)
            .filter(|w| w[1].sub(w[0]).length() > 1e-5)
            .map(|w| DisplayLine {
                x1: w[0].x as f32,
                y1: w[0].y as f32,
                x2: w[1].x as f32,
                y2: w[1].y as f32,
                width_pt: stroke_w as f32,
                color_rgba,
                cap: LineCap::Round,
                dashed: false,
            })
            .collect();
    }

    const DASH_SAMPLES: usize = 64;
    const DASH_ON: f64 = 2.4;
    const DASH_OFF: f64 = 1.8;
    const PERIOD: f64 = DASH_ON + DASH_OFF;

    let pts: Vec<Vec2> = (0..=DASH_SAMPLES)
        .map(|i| quad_bezier_pt(sub_s, sub_ctrl, sub_e, (i as f64) / (DASH_SAMPLES as f64)))
        .collect();
    let mut out = Vec::new();
    let mut arc_s = 0.0_f64;

    for w in pts.windows(2) {
        let seg_len = w[1].sub(w[0]).length();
        if seg_len <= 1e-6 {
            continue;
        }
        let mut local = 0.0_f64;
        while local < seg_len - 1e-9 {
            let phase = (arc_s + local).rem_euclid(PERIOD);
            if phase < DASH_ON - 1e-9 {
                let run = (DASH_ON - phase).min(seg_len - local);
                let p0 = w[0].lerp(w[1], local / seg_len);
                let p1 = w[0].lerp(w[1], (local + run) / seg_len);
                if p1.sub(p0).length() > 1e-4 {
                    out.push(DisplayLine {
                        x1: p0.x as f32,
                        y1: p0.y as f32,
                        x2: p1.x as f32,
                        y2: p1.y as f32,
                        width_pt: stroke_w as f32,
                        color_rgba,
                        cap: LineCap::Butt,
                        dashed: false,
                    });
                }
                local += run;
            } else {
                let skip = (PERIOD - phase).min(seg_len - local);
                local += skip;
            }
        }
        arc_s += seg_len;
    }
    out
}

/// Compiles non-overlapping, outward-curving quadratic Bezier 2D NMR correlation arcs
/// (`COSY` `#16a34a`, `HMBC` `#d97706`, `NOESY` `#7c3aed`) for a [`SceneGraph`].
///
/// Each arc curves outward away from its molecular fragment's centroid and stacks cleanly
/// at distinct heights when multiple correlations share endpoints or cross the same side
/// of a molecule.
#[must_use]
pub fn compile_2d_correlation_arcs(
    scene: &SceneGraph,
    pairs: &[(AtomId, AtomId, CorrelationOverlayKind)],
    style: &JournalStyle,
) -> Vec<DisplayArrowOverlay> {
    compile_2d_correlation_arcs_with_labels(scene, pairs, style, &[])
}

fn compile_2d_correlation_arcs_with_labels(
    scene: &SceneGraph,
    pairs: &[(AtomId, AtomId, CorrelationOverlayKind)],
    style: &JournalStyle,
    label_boxes: &[LabelBox],
) -> Vec<DisplayArrowOverlay> {
    if pairs.is_empty() || scene.atoms.is_empty() {
        return Vec::new();
    }

    let bond_len = scene
        .style_overrides
        .fixed_bond_length_pt
        .unwrap_or(style.geometry.fixed_bond_length_pt)
        .max(6.0);
    let plain_w = scene
        .style_overrides
        .plain_line_width_pt
        .unwrap_or(style.geometry.plain_line_width_pt)
        .max(0.4);
    let stroke_w = (plain_w * 1.15).clamp(0.65, 1.25);
    let head_len = (3.4 + stroke_w * 1.2).clamp(3.0, 4.8);
    let head_hw = head_len * 0.36;

    let mut atom_pos: BTreeMap<AtomId, Vec2> = BTreeMap::new();
    let mut atom_badges: BTreeMap<AtomId, f64> = BTreeMap::new();
    let mut all_badges: Vec<(Vec2, f64)> = Vec::new();
    let mut global_sum = Vec2::new(0.0, 0.0);
    let mut finite_atoms = 0usize;
    for a in &scene.atoms {
        let p = Vec2::new(a.position.x, -a.position.y);
        if !p.x.is_finite() || !p.y.is_finite() {
            continue;
        }
        atom_pos.insert(a.id, p);
        global_sum = global_sum.add(p);
        finite_atoms += 1;
        if let Some(badge) = a.badge.as_ref()
            && badge.radius_pt.is_finite()
            && badge.radius_pt > 0.0
        {
            atom_badges.insert(a.id, badge.radius_pt);
            all_badges.push((p, badge.radius_pt));
        }
    }
    if finite_atoms == 0 {
        return Vec::new();
    }
    let global_centroid = global_sum.scale(1.0 / (finite_atoms as f64));
    let (atom_to_mol, mol_groups) = build_molecule_components(scene);
    let comp_centroids =
        compute_component_centroids(scene, &atom_pos, &atom_to_mol, mol_groups.len());

    let all_labels: Vec<(AtomId, Rect, Rect)> = label_boxes
        .iter()
        .map(|lb| (lb.atom_id, lb.tight_ink.to_rect(), lb.margin_box.to_rect()))
        .collect();

    let endpoint_label = |aid: AtomId, pos: Vec2| -> Option<Rect> {
        label_boxes
            .iter()
            .find(|lb| lb.atom_id == aid && lb.tight_ink.to_rect().inflate(1e-3).contains(pos))
            .map(|lb| lb.margin_box.to_rect())
    };

    let compute_subcurve_and_heads =
        |s: Vec2, ctrl: Vec2, e: Vec2, u: Vec2, kind: CorrelationOverlayKind| {
            const SEGS: usize = 20;
            let samples: Vec<Vec2> = (0..=SEGS)
                .map(|i| quad_bezier_pt(s, ctrl, e, (i as f64) / (SEGS as f64)))
                .collect();
            let total_len: f64 = samples.windows(2).map(|w| w[1].sub(w[0]).length()).sum();
            let cut = (head_len * 0.68).min(total_len * 0.22);

            let t_end = if total_len > 1e-6 {
                let mut acc = 0.0_f64;
                let mut res = 1.0_f64;
                for (idx, w) in samples.windows(2).enumerate().rev() {
                    let seg_len = w[1].sub(w[0]).length();
                    if acc + seg_len >= cut {
                        let frac = if seg_len > 1e-9 {
                            ((cut - acc) / seg_len).clamp(0.0, 1.0)
                        } else {
                            0.0
                        };
                        res = ((idx + 1) as f64 - frac) / (SEGS as f64);
                        break;
                    }
                    acc += seg_len;
                }
                res.clamp(0.55, 1.0)
            } else {
                1.0
            };

            let t_start = if kind.is_bidirectional() && total_len > 1e-6 {
                let mut acc = 0.0_f64;
                let mut res = 0.0_f64;
                for (idx, w) in samples.windows(2).enumerate() {
                    let seg_len = w[1].sub(w[0]).length();
                    if acc + seg_len >= cut {
                        let frac = if seg_len > 1e-9 {
                            ((cut - acc) / seg_len).clamp(0.0, 1.0)
                        } else {
                            0.0
                        };
                        res = (idx as f64 + frac) / (SEGS as f64);
                        break;
                    }
                    acc += seg_len;
                }
                res.clamp(0.0, 0.45)
            } else {
                0.0
            };

            let (sub_s, sub_ctrl, sub_e) = quad_bezier_subcurve(s, ctrl, e, t_start, t_end);
            let color_rgba = kind.color_rgba();
            let end_dir_raw = e.sub(ctrl);
            let end_dir = if end_dir_raw.length() > 1e-6 {
                end_dir_raw.normalized()
            } else {
                u
            };
            let mut arrowheads = Vec::with_capacity(if kind.is_bidirectional() { 2 } else { 1 });
            arrowheads.push(overlay_barbed_head(e, end_dir, head_len, head_hw, color_rgba));
            if kind.is_bidirectional() {
                let start_dir_raw = s.sub(ctrl);
                let start_dir = if start_dir_raw.length() > 1e-6 {
                    start_dir_raw.normalized()
                } else {
                    u.scale(-1.0)
                };
                arrowheads.push(overlay_barbed_head(
                    s, start_dir, head_len, head_hw, color_rgba,
                ));
            }
            ((sub_s, sub_ctrl, sub_e), arrowheads)
        };

    let arc_clears_labels_and_badges =
        |sub_s: Vec2, sub_ctrl: Vec2, sub_e: Vec2, arrowheads: &[DisplayPolygon]| -> bool {
            if all_labels.is_empty() && all_badges.is_empty() {
                return true;
            }
            let min_line_clear = stroke_w * 0.5 + 0.15;
            const CHECK_SEGS: usize = 24;
            let pts: Vec<Vec2> = (0..=CHECK_SEGS)
                .map(|i| quad_bezier_pt(sub_s, sub_ctrl, sub_e, (i as f64) / (CHECK_SEGS as f64)))
                .collect();
            for w in pts.windows(2) {
                for &(_, tight, _) in &all_labels {
                    if segment_rect_distance(w[0], w[1], &tight) < min_line_clear {
                        return false;
                    }
                }
                for &(bc, br) in &all_badges {
                    if point_segment_distance(bc, w[0], w[1]) < br + min_line_clear {
                        return false;
                    }
                }
            }
            for poly in arrowheads {
                let ppts: Vec<Vec2> = poly
                    .points
                    .iter()
                    .map(|p| Vec2::new(f64::from(p[0]), f64::from(p[1])))
                    .collect();
                for &(_, tight, _) in &all_labels {
                    if polygon_intersects_rect(&ppts, &tight.inflate(0.15)) {
                        return false;
                    }
                }
                for &(bc, br) in &all_badges {
                    if polygon_hits_circle(&ppts, bc, br + 0.15) {
                        return false;
                    }
                }
            }
            true
        };

    let mut overlays: Vec<DisplayArrowOverlay> = Vec::with_capacity(pairs.len());
    let mut placed_interiors: Vec<Vec<Vec2>> = Vec::with_capacity(pairs.len());
    let mut pair_slot_counts: BTreeMap<(AtomId, AtomId), usize> = BTreeMap::new();
    let min_arc_sep = (stroke_w * 2.8).max(2.6);
    let tier_step = (bond_len * 0.38).max(5.5);

    for &(from, to, kind) in pairs {
        if from == to {
            continue;
        }
        let (Some(&p0), Some(&p1)) = (atom_pos.get(&from), atom_pos.get(&to)) else {
            continue;
        };
        let chord = p1.sub(p0);
        let dist = chord.length();
        if !dist.is_finite() || dist < 1e-3 {
            continue;
        }

        let u = chord.scale(1.0 / dist);
        let n_left = u.left_normal();
        let mid = p0.lerp(p1, 0.5);

        let centroid = match (atom_to_mol.get(&from), atom_to_mol.get(&to)) {
            (Some(&c0), Some(&c1)) if c0 == c1 => comp_centroids[c0],
            _ => global_centroid,
        };

        let out_vec = mid.sub(centroid);
        let dot_left = out_vec.dot(n_left);
        let out_n = if dot_left.abs() > 1e-4 {
            if dot_left > 0.0 {
                n_left
            } else {
                n_left.scale(-1.0)
            }
        } else if n_left.y.abs() > 1e-4 {
            if n_left.y < 0.0 {
                n_left
            } else {
                n_left.scale(-1.0)
            }
        } else if n_left.x >= 0.0 {
            n_left
        } else {
            n_left.scale(-1.0)
        };

        let key = if from <= to { (from, to) } else { (to, from) };
        let slot_entry = pair_slot_counts.entry(key).or_insert(0);
        let slot = *slot_entry;
        *slot_entry += 1;

        let base_h = (dist * 0.42).clamp(bond_len * 0.50, bond_len * 1.85)
            + (slot as f64) * tier_step;
        let base_inset = (bond_len * 0.22).clamp(2.4, 3.6).min(dist * 0.28);
        let from_lb = endpoint_label(from, p0);
        let to_lb = endpoint_label(to, p1);
        let from_badge = atom_badges.get(&from).copied();
        let to_badge = atom_badges.get(&to).copied();

        let endpoint_inset = |origin: Vec2, dir: Vec2, max_d: f64, lb: Option<Rect>, badge: Option<f64>| {
            let mut ins = base_inset;
            if let Some(mbox) = lb {
                let far = origin.add(dir.scale(1000.0));
                if let Some((_, exit_t)) = mbox
                    .inflate(stroke_w * 0.5 + 0.15)
                    .segment_overlap(origin, far)
                {
                    ins = ins.max(exit_t * 1000.0);
                }
            }
            if let Some(r) = badge {
                ins = ins.max(r + stroke_w * 0.5 + 0.25);
            }
            ins.min(max_d)
        };

        let mut chosen_start = p0;
        let mut chosen_ctrl = mid.add(out_n.scale(base_h));
        let mut chosen_end = p1;
        let mut chosen_interior = Vec::new();
        let mut chosen_sub = (p0, chosen_ctrl, p1);
        let mut chosen_heads = Vec::new();
        let mut found_clean_labels = false;

        let backoffs: &[f64] = if all_labels.is_empty() && all_badges.is_empty() {
            &[0.0]
        } else {
            &[0.0, 0.8, 1.6, 2.4]
        };

        'tier_search: for tier in 0..16 {
            let h = base_h + (tier as f64) * tier_step;
            let ctrl = mid.add(out_n.scale(h));
            let d0_raw = ctrl.sub(p0);
            let d1_raw = ctrl.sub(p1);
            let len0 = d0_raw.length();
            let len1 = d1_raw.length();
            if len0 < 1e-4 || len1 < 1e-4 {
                continue;
            }
            let d0 = d0_raw.scale(1.0 / len0);
            let d1 = d1_raw.scale(1.0 / len1);
            let ins0_base = endpoint_inset(p0, d0, len0 * 0.72, from_lb, from_badge);
            let ins1_base = endpoint_inset(p1, d1, len1 * 0.72, to_lb, to_badge);

            for &extra in backoffs {
                let s = p0.add(d0.scale((ins0_base + extra).min(len0 * 0.78)));
                let e = p1.add(d1.scale((ins1_base + extra).min(len1 * 0.78)));
                if e.sub(s).length() < 1.5 {
                    continue;
                }
                let interior: Vec<Vec2> = (0..=14)
                    .map(|i| {
                        let t = 0.15 + 0.70 * (i as f64) / 14.0;
                        quad_bezier_pt(s, ctrl, e, t)
                    })
                    .collect();

                let clears_prev = placed_interiors
                    .iter()
                    .all(|prev| min_polyline_distance(&interior, prev) >= min_arc_sep);

                let apex = quad_bezier_pt(s, ctrl, e, 0.5);
                let clears_atoms = tier >= 6
                    || atom_pos.iter().all(|(&aid, &ap)| {
                        aid == from || aid == to || apex.sub(ap).length() >= 2.5
                    });

                let (sub, heads) = compute_subcurve_and_heads(s, ctrl, e, u, kind);
                let clears_labels = arc_clears_labels_and_badges(sub.0, sub.1, sub.2, &heads);

                if !found_clean_labels || clears_labels {
                    chosen_start = s;
                    chosen_ctrl = ctrl;
                    chosen_end = e;
                    chosen_interior = interior;
                    chosen_sub = sub;
                    chosen_heads = heads;
                    if clears_labels {
                        found_clean_labels = true;
                    }
                }
                if clears_prev && clears_atoms && clears_labels {
                    break 'tier_search;
                }
                if clears_labels {
                    // This backoff already cleared labels; move up a tier to clear prev arcs/atoms.
                    break;
                }
            }
        }
        placed_interiors.push(chosen_interior);

        let (sub_s, sub_ctrl, sub_e) = chosen_sub;
        let color_rgba = kind.color_rgba();
        let dashed = kind.is_dashed();
        let cap = if dashed { LineCap::Butt } else { LineCap::Round };

        let mut shaft_lines =
            tessellate_correlation_shaft(sub_s, sub_ctrl, sub_e, stroke_w, color_rgba, dashed);
        let mut arrowheads = chosen_heads;
        if !found_clean_labels && (!all_labels.is_empty() || !all_badges.is_empty()) {
            // Final safety trim so `count_bond_label_overlaps() == 0` even on degenerate scenes.
            let mut safe_lines = Vec::with_capacity(shaft_lines.len());
            for seg in &shaft_lines {
                let a = Vec2::new(f64::from(seg.x1), f64::from(seg.y1));
                let b = Vec2::new(f64::from(seg.x2), f64::from(seg.y2));
                let start_idx = safe_lines.len();
                emit_trimmed_line(a, b, stroke_w, seg.cap, seg.dashed, &[], &all_labels, &mut safe_lines);
                for s in &mut safe_lines[start_idx..] {
                    s.color_rgba = color_rgba;
                }
            }
            for &(bc, br) in &all_badges {
                clip_lines_outside_circle(&mut safe_lines, bc, br);
            }
            shaft_lines = safe_lines;
            arrowheads.retain(|poly| {
                let ppts: Vec<Vec2> = poly
                    .points
                    .iter()
                    .map(|p| Vec2::new(f64::from(p[0]), f64::from(p[1])))
                    .collect();
                let hits_label = all_labels
                    .iter()
                    .any(|&(_, tight, _)| polygon_intersects_rect(&ppts, &tight.inflate(0.1)));
                let hits_badge = all_badges
                    .iter()
                    .any(|&(bc, br)| polygon_hits_circle(&ppts, bc, br + 0.1));
                !hits_label && !hits_badge
            });
        }

        let group_id = format!("nmr_{}_{}_{}", kind.slug(), from.raw(), to.raw());
        let vector_path = DisplayVectorPath {
            layer: VectorPathLayer::Front,
            group_id,
            verbs: vec![
                PathVerb::MoveTo([sub_s.x as f32, sub_s.y as f32]),
                PathVerb::QuadTo(
                    [sub_ctrl.x as f32, sub_ctrl.y as f32],
                    [sub_e.x as f32, sub_e.y as f32],
                ),
            ],
            fill_rgba: None,
            stroke_rgba: Some(color_rgba),
            stroke_width_pt: stroke_w as f32,
            stroke_cap: cap,
            dashed,
        };

        overlays.push(DisplayArrowOverlay {
            from,
            to,
            kind,
            color_rgba,
            color_hex: kind.color_hex().to_owned(),
            stroke_width_pt: stroke_w as f32,
            dashed,
            bidirectional: kind.is_bidirectional(),
            start: [chosen_start.x as f32, chosen_start.y as f32],
            control: [chosen_ctrl.x as f32, chosen_ctrl.y as f32],
            end: [chosen_end.x as f32, chosen_end.y as f32],
            vector_path,
            shaft_lines,
            arrowheads,
        });
    }

    overlays
}

/// Compiles 2D NMR correlation arcs via [`compile_2d_correlation_arcs`] and appends their
/// lines, arrowheads, continuous vector paths, semantic groups, and expanded bounds directly
/// onto `display`.
pub fn append_2d_correlation_arcs(
    display: &mut DisplayScene,
    scene: &SceneGraph,
    pairs: &[(AtomId, AtomId, CorrelationOverlayKind)],
    style: &JournalStyle,
) -> Vec<DisplayArrowOverlay> {
    let overlays = compile_2d_correlation_arcs_with_labels(scene, pairs, style, &display.label_boxes);
    let mut bounds = display.bounds.to_rect();

    for ov in &overlays {
        let mut group = SemanticGroup::new(
            format!(
                "nmr_overlay_{}_{}",
                ov.kind.slug(),
                display.semantic_groups.len() + 1
            ),
            SemanticGroupKind::Arrow,
        );
        // Populate `display.lines` for PDF/Canvas2D/BSDS without adding them to `group.line_indices`
        // so SVG/PNG render only the single continuous `vector_path` (no double-stroking).
        display.lines.extend(ov.shaft_lines.iter().cloned());

        let poly_start = display.polygons.len();
        display.polygons.extend(ov.arrowheads.iter().cloned());
        group
            .polygon_indices
            .extend(poly_start..display.polygons.len());

        let vp_idx = display.vector_paths.len();
        let mut vp = ov.vector_path.clone();
        vp.group_id = group.id.clone();
        display.vector_paths.push(vp);
        group.vector_path_indices.push(vp_idx);

        for line in &ov.shaft_lines {
            let half = f64::from(line.width_pt) * 0.5;
            bounds = bounds.union(
                Rect::from_point(Vec2::new(f64::from(line.x1), f64::from(line.y1)))
                    .include(Vec2::new(f64::from(line.x2), f64::from(line.y2)))
                    .inflate(half + 2.0),
            );
        }
        for poly in &ov.arrowheads {
            for pt in &poly.points {
                bounds = bounds.include(Vec2::new(f64::from(pt[0]), f64::from(pt[1])));
            }
        }
        display.semantic_groups.push(group);
    }

    if !bounds.is_empty() {
        display.bounds = bounds.to_f32();
    }
    overlays
}

// ---------------------------------------------------------------------------
// Organometallic / Polymer Bracket & Dative Coordination Bond Overlay Helpers
// ---------------------------------------------------------------------------

/// Appends publication square brackets (`[ ... ]_n`, `[ML_4]^{2+}`) enclosing `spec.atom_ids`
/// onto `display`, returning `true` if at least one valid atom was framed.
pub fn append_bracket_overlay(
    display: &mut DisplayScene,
    scene: &SceneGraph,
    spec: &BracketOverlaySpec,
    style: &JournalStyle,
    fonts: &mut FontRegistry,
) -> bool {
    let mut inner = Rect::empty();
    for &aid in &spec.atom_ids {
        if let Some(atom) = scene.atom(aid) {
            let p = Vec2::new(atom.position.x, -atom.position.y);
            if !p.x.is_finite() || !p.y.is_finite() {
                continue;
            }
            inner = inner.include(p);
            if let Some(badge) = atom.badge.as_ref()
                && badge.radius_pt.is_finite()
                && badge.radius_pt > 0.0
            {
                inner = inner.union(Rect::from_point(p).inflate(badge.radius_pt));
            }
            for lb in &display.label_boxes {
                if lb.atom_id == aid {
                    inner = inner.union(lb.tight_ink.to_rect());
                }
            }
        }
    }
    if inner.is_empty() {
        return false;
    }

    let pad = if spec.padding_pt.is_finite() {
        spec.padding_pt.clamp(1.5, 40.0)
    } else {
        default_bracket_pad_pt()
    };
    let frame = inner.inflate(pad);
    let height = (frame.max_y - frame.min_y).max(10.0);
    let frame_w = (frame.max_x - frame.min_x).max(0.0);
    let tick = (height * 0.16).clamp(3.0, 6.5).min(frame_w * 0.35);
    let plain_w = scene
        .style_overrides
        .plain_line_width_pt
        .unwrap_or(style.geometry.plain_line_width_pt)
        .max(0.5);
    let stroke_w = (plain_w * 1.15).clamp(0.6, 1.4);
    let color = spec
        .color_hex
        .as_deref()
        .and_then(parse_hex_rgba)
        .unwrap_or(COLOR_INK_BLACK);

    let left_pts = [
        Vec2::new(frame.min_x + tick, frame.min_y),
        Vec2::new(frame.min_x, frame.min_y),
        Vec2::new(frame.min_x, frame.max_y),
        Vec2::new(frame.min_x + tick, frame.max_y),
    ];
    let right_pts = [
        Vec2::new(frame.max_x - tick, frame.min_y),
        Vec2::new(frame.max_x, frame.min_y),
        Vec2::new(frame.max_x, frame.max_y),
        Vec2::new(frame.max_x - tick, frame.max_y),
    ];

    let group_id = format!("bracket_{}", display.semantic_groups.len() + 1);
    let mut group = SemanticGroup::new(group_id.clone(), SemanticGroupKind::Shape);

    let mut verbs = Vec::with_capacity(8);
    for bracket in [&left_pts, &right_pts] {
        verbs.push(PathVerb::MoveTo([bracket[0].x as f32, bracket[0].y as f32]));
        for &p in &bracket[1..] {
            verbs.push(PathVerb::LineTo([p.x as f32, p.y as f32]));
        }
        // Populate `display.backdrop_lines` for PDF/Canvas2D/BSDS without adding them to
        // `group.backdrop_line_indices` so SVG/PNG render only the single `vector_path`.
        for seg in bracket.windows(2) {
            display.backdrop_lines.push(DisplayLine {
                x1: seg[0].x as f32,
                y1: seg[0].y as f32,
                x2: seg[1].x as f32,
                y2: seg[1].y as f32,
                width_pt: stroke_w as f32,
                color_rgba: color,
                cap: LineCap::Square,
                dashed: false,
            });
        }
    }

    let vp_idx = display.vector_paths.len();
    display.vector_paths.push(DisplayVectorPath {
        layer: VectorPathLayer::Backdrop,
        group_id,
        verbs,
        fill_rgba: None,
        stroke_rgba: Some(color),
        stroke_width_pt: stroke_w as f32,
        stroke_cap: LineCap::Square,
        dashed: false,
    });
    group.vector_path_indices.push(vp_idx);

    let mut bounds = display.bounds.to_rect().union(frame.inflate(stroke_w + 2.0));
    let font_size = scene
        .style_overrides
        .atom_font_size_pt
        .unwrap_or(style.typography.atom_font_size_pt);
    let face = FontFace::from_family_name(
        scene
            .style_overrides
            .atom_font_family
            .as_deref()
            .unwrap_or(style.typography.atom_font_family.as_str()),
    )
    .unwrap_or(FontFace::Arimo);
    let include_outlines = !display.glyph_outlines.is_empty() || display.glyph_runs.is_empty();
    let mut layout_cx: LayoutContext<()> = LayoutContext::new();
    let mut scale_cx = ScaleContext::new();
    let script_size = (font_size * 0.72).clamp(5.5, 8.0);

    if let Some(sub) = spec.subscript.as_deref().and_then(clean_annotation_text) {
        let mut shaped = shape_annotation_text(
            fonts,
            &mut layout_cx,
            &mut scale_cx,
            sub,
            face,
            script_size,
            true,
            color,
            include_outlines,
        );
        let ink = if shaped.ink.is_empty() {
            shaped.cap_box
        } else {
            shaped.ink
        };
        if !ink.is_empty() {
            let target = Vec2::new(frame.max_x + 2.0 - ink.min_x, frame.max_y + 1.2 - ink.center().y);
            shaped.translate(target);
            bounds = bounds.union(shaped.extent().inflate(2.0));
            let rs = display.glyph_runs.len();
            let os = display.glyph_outlines.len();
            display.glyph_runs.extend(shaped.glyph_runs);
            display.glyph_outlines.extend(shaped.outlines);
            group.glyph_run_indices.extend(rs..display.glyph_runs.len());
            group
                .glyph_outline_indices
                .extend(os..display.glyph_outlines.len());
        }
    }

    if let Some(sup) = spec.superscript.as_deref().and_then(clean_annotation_text) {
        let mut shaped = shape_annotation_text(
            fonts,
            &mut layout_cx,
            &mut scale_cx,
            sup,
            face,
            script_size,
            false,
            color,
            include_outlines,
        );
        let ink = if shaped.ink.is_empty() {
            shaped.cap_box
        } else {
            shaped.ink
        };
        if !ink.is_empty() {
            let target = Vec2::new(frame.max_x + 2.0 - ink.min_x, frame.min_y - 1.2 - ink.center().y);
            shaped.translate(target);
            bounds = bounds.union(shaped.extent().inflate(2.0));
            let rs = display.glyph_runs.len();
            let os = display.glyph_outlines.len();
            display.glyph_runs.extend(shaped.glyph_runs);
            display.glyph_outlines.extend(shaped.outlines);
            group.glyph_run_indices.extend(rs..display.glyph_runs.len());
            group
                .glyph_outline_indices
                .extend(os..display.glyph_outlines.len());
        }
    }

    display.semantic_groups.push(group);
    display.bounds = bounds.to_f32();
    true
}

/// Appends an organometallic coordinate/dative bond arrow (`donor → acceptor`) trimmed cleanly
/// outside endpoint atom labels and badges so `count_bond_label_overlaps()` remains `0`.
pub fn append_dative_bond_overlay(
    display: &mut DisplayScene,
    scene: &SceneGraph,
    donor: AtomId,
    acceptor: AtomId,
    color_hex: Option<&str>,
    style: &JournalStyle,
) -> bool {
    if donor == acceptor {
        return false;
    }
    let (Some(a0), Some(a1)) = (scene.atom(donor), scene.atom(acceptor)) else {
        return false;
    };
    let p0 = Vec2::new(a0.position.x, -a0.position.y);
    let p1 = Vec2::new(a1.position.x, -a1.position.y);
    if !p0.x.is_finite() || !p0.y.is_finite() || !p1.x.is_finite() || !p1.y.is_finite() {
        return false;
    }
    let axis = p1.sub(p0);
    let axis_len = axis.length();
    if !axis_len.is_finite() || axis_len < 1e-3 {
        return false;
    }
    let u = axis.scale(1.0 / axis_len);
    let plain_w = scene
        .style_overrides
        .plain_line_width_pt
        .unwrap_or(style.geometry.plain_line_width_pt)
        .max(0.4);
    let color = color_hex
        .and_then(parse_hex_rgba)
        .unwrap_or(COLOR_INK_BLACK);

    // Match each endpoint's own chemical label box (covering the atom position), ignoring any
    // offset CIP or atom-number `LabelBox`es that share the same `atom_id`.
    let endpoint_label = |aid: AtomId, pos: Vec2| -> Option<&LabelBox> {
        display
            .label_boxes
            .iter()
            .find(|lb| lb.atom_id == aid && lb.tight_ink.to_rect().inflate(1e-3).contains(pos))
    };
    let donor_lb = endpoint_label(donor, p0);
    let acceptor_lb = endpoint_label(acceptor, p1);
    let donor_badge_r = a0
        .badge
        .as_ref()
        .map(|b| b.radius_pt)
        .filter(|r| r.is_finite() && *r > 0.0);
    let acceptor_badge_r = a1
        .badge
        .as_ref()
        .map(|b| b.radius_pt)
        .filter(|r| r.is_finite() && *r > 0.0);

    // Prefer full style `margin_box` clearance (without double-inflating `margin`); if that
    // leaves < 1 pt on a compact bond whose tight ink boxes still clear each other, fall back
    // to a tight non-overlapping ink clearance.
    let tight_pad = plain_w * 0.5 + 0.25;
    let margin_trim = trim_segment_for_endpoints(
        p0,
        p1,
        donor_lb.map(|lb| lb.margin_box.to_rect().inflate(0.1)),
        acceptor_lb.map(|lb| lb.margin_box.to_rect().inflate(0.1)),
    );
    let (mut s0, mut s1) = if margin_trim.1.sub(margin_trim.0).dot(u) >= 1.0 {
        margin_trim
    } else {
        trim_segment_for_endpoints(
            p0,
            p1,
            donor_lb.map(|lb| lb.tight_ink.to_rect().inflate(tight_pad)),
            acceptor_lb.map(|lb| lb.tight_ink.to_rect().inflate(tight_pad)),
        )
    };

    // Trim outside incident AtomBadge radii (`r + plain_w/2 + 0.25` at donor, `r + 0.25` at tip).
    if let Some(r) = donor_badge_r {
        let min_d = r + plain_w * 0.5 + 0.25;
        if s0.sub(p0).dot(u) < min_d {
            s0 = p0.add(u.scale(min_d));
        }
    }
    if let Some(r) = acceptor_badge_r {
        let max_d = axis_len - (r + 0.25);
        if s1.sub(p0).dot(u) > max_d {
            s1 = p0.add(u.scale(max_d));
        }
    }

    if s1.sub(s0).dot(u) < 1.0 {
        return false;
    }

    let all_labels: Vec<(AtomId, Rect, Rect)> = display
        .label_boxes
        .iter()
        .map(|lb| (lb.atom_id, lb.tight_ink.to_rect(), lb.margin_box.to_rect()))
        .collect();
    let all_badges: Vec<(Vec2, f64)> = scene
        .atoms
        .iter()
        .filter_map(|a| {
            let r = a
                .badge
                .as_ref()
                .map(|b| b.radius_pt)
                .filter(|r| r.is_finite() && *r > 0.0)?;
            let p = Vec2::new(a.position.x, -a.position.y);
            (p.x.is_finite() && p.y.is_finite()).then_some((p, r))
        })
        .collect();

    // Place the barbed arrowhead so it never intersects any recorded `LabelBox` or `AtomBadge`.
    // Up to 14 backoff steps (4.55 pt) handle shallow diagonal approaches onto wide labels (`NH3`, `CO2Me`).
    let mut head_choice: Option<(DisplayPolygon, f64)> = None;
    for attempt in 0..14 {
        let backoff = (attempt as f64) * 0.35;
        let tip = s1.sub(u.scale(backoff));
        let avail = tip.sub(s0).dot(u);
        if avail < 1.0 {
            break;
        }
        let head_len = (3.4 + plain_w * 1.4).clamp(3.0, 4.6).min(avail * 0.45);
        let head_hw = head_len * 0.36;
        let poly = overlay_barbed_head(tip, u, head_len, head_hw, color);
        let pts: Vec<Vec2> = poly
            .points
            .iter()
            .map(|p| Vec2::new(f64::from(p[0]), f64::from(p[1])))
            .collect();
        let hits_any_label = all_labels
            .iter()
            .any(|&(_, tight, _)| polygon_intersects_rect(&pts, &tight.inflate(0.1)));
        let hits_any_badge = all_badges
            .iter()
            .any(|&(bc, br)| polygon_hits_circle(&pts, bc, br + 0.15));
        if !hits_any_label && !hits_any_badge {
            s1 = tip;
            head_choice = Some((poly, head_len));
            break;
        }
    }
    let Some((head_poly, head_len)) = head_choice else {
        return false;
    };

    let shaft_end = s1.sub(u.scale(head_len * 0.72));
    let base_gid = format!("dative_{}_{}", donor.raw(), acceptor.raw());
    let group_id = if display.semantic_groups.iter().any(|g| g.id == base_gid) {
        format!("{base_gid}_{}", display.semantic_groups.len() + 1)
    } else {
        base_gid
    };
    let mut group = SemanticGroup::new(group_id.clone(), SemanticGroupKind::Arrow);

    if shaft_end.sub(s0).dot(u) > 0.2 {
        let mut shaft_segs: Vec<DisplayLine> = Vec::new();
        emit_trimmed_line(
            s0,
            shaft_end,
            plain_w,
            LineCap::Round,
            false,
            &[],
            &all_labels,
            &mut shaft_segs,
        );
        for seg in &mut shaft_segs {
            seg.color_rgba = color;
        }
        for &(bc, br) in &all_badges {
            clip_lines_outside_circle(&mut shaft_segs, bc, br);
        }
        if !shaft_segs.is_empty() {
            let mut verbs = Vec::with_capacity(shaft_segs.len() * 2);
            for seg in &shaft_segs {
                verbs.push(PathVerb::MoveTo([seg.x1, seg.y1]));
                verbs.push(PathVerb::LineTo([seg.x2, seg.y2]));
            }
            // Populate `display.lines` for PDF/Canvas2D/BSDS without adding them to
            // `group.line_indices` so SVG/PNG render only the single `vector_path`.
            display.lines.extend(shaft_segs);

            let vp_idx = display.vector_paths.len();
            display.vector_paths.push(DisplayVectorPath {
                layer: VectorPathLayer::Front,
                group_id,
                verbs,
                fill_rgba: None,
                stroke_rgba: Some(color),
                stroke_width_pt: plain_w as f32,
                stroke_cap: LineCap::Round,
                dashed: false,
            });
            group.vector_path_indices.push(vp_idx);
        }
    }

    let mut bounds = display
        .bounds
        .to_rect()
        .union(Rect::from_point(s0).include(s1).inflate(plain_w * 0.5));
    for pt in &head_poly.points {
        bounds = bounds.include(Vec2::new(f64::from(pt[0]), f64::from(pt[1])));
    }

    let p_idx = display.polygons.len();
    display.polygons.push(head_poly);
    group.polygon_indices.push(p_idx);
    display.semantic_groups.push(group);

    display.bounds = bounds.to_f32();
    true
}

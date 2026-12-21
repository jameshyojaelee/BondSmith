//! Single authoritative chemical CAD geometry & typography layout compiler.

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use chem_model::{
    AtomId, BondId, BondOrder, BondStereo, DoubleBondOffset, FontWeight, JournalStyle, SceneAtom,
    SceneBond, SceneError, SceneGraph, SuperatomGroup,
};
use parley::LayoutContext;
use swash::scale::ScaleContext;
use thiserror::Error;

use crate::color::parse_hex_rgba;
use crate::display::{
    DisplayGlyphRun, DisplayLine, DisplayPolygon, DisplayScene, HitEntry, HitKind, LabelBox,
    LineCap, SemanticGroup, SemanticGroupKind,
};
use crate::fonts::{FontFace, FontRegistry};
use crate::geom::{Rect, Vec2, polygon_intersects_rect, segment_intersection};
use crate::rings::{RingCycle, find_small_rings};
use crate::scheme::{
    SchemeCtx, SchemeLayer, clip_lines_outside_circle, layout_arrow, layout_atom_decorations,
    layout_ring_crossing_bond, layout_ring_fill, layout_shape, layout_stamp, layout_text_box,
    neighbor_dirs,
};
use crate::text::{
    GlyphOutline, PathVerb, build_atom_label_spans, shape_label_with_options,
};

/// Default publication black RGBA (`#000000FF`).
pub const COLOR_INK_BLACK: u32 = 0x0000_00FF;

/// Errors returned by [`compile_scene`].
#[derive(Debug, Error)]
pub enum LayoutError {
    #[error("scene validation failed: {0}")]
    InvalidScene(#[from] SceneError),
}

/// Optional layout parameters controlling color scheme and viewport padding.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LayoutOptions {
    /// Strict monochrome ink (default `true` for publication-grade journal figures).
    pub monochrome: bool,
    /// Padding around final content bounding box in `pt`.
    pub padding_pt: f64,
}

impl Default for LayoutOptions {
    fn default() -> Self {
        Self {
            monochrome: true,
            padding_pt: 6.0,
        }
    }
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

    // Step 1: Shape all visible atom / superatom labels using parley + fontique (+ optional swash).
    let mut layout_cx: LayoutContext<()> = LayoutContext::new();
    let mut scale_cx = ScaleContext::new();
    let mut glyph_runs: Vec<DisplayGlyphRun> = Vec::new();
    let mut glyph_outlines: Vec<GlyphOutline> = Vec::new();
    let mut label_boxes_map: BTreeMap<AtomId, (Rect, Rect)> = BTreeMap::new();
    let mut label_boxes: Vec<LabelBox> = Vec::new();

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

        let spans = build_atom_label_spans(
            &atom.element,
            if collapsed_sup.is_some() {
                0
            } else {
                atom.implicit_h
            },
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

        let tight = shaped.tight_ink_box;
        let margin_box = tight.inflate(margin);
        label_boxes_map.insert(atom.id, (tight, margin_box));
        label_boxes.push(LabelBox {
            atom_id: atom.id,
            tight_ink: tight.to_f32(),
            margin_box: margin_box.to_f32(),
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

    // Collect all tight-ink boxes and safety-inflated clearance boxes for zero-overlap guarantee.
    let all_label_rects: Vec<(AtomId, Rect, Rect)> = label_boxes_map
        .iter()
        .map(|(&id, &(tight, mbox))| (id, tight, mbox))
        .collect();

    // Step 2: SSSR ring perception (3..=8 rings) for inward double-bond offset & mitering.
    let rings = find_small_rings(&scene.bonds);
    let bond_ring_map = build_bond_ring_lookup(&rings);

    // Step 3: Detect bridged-ring crossing halos (`FrontUndercut` bonds crossing under-bonds).
    let crossing_gaps = detect_crossing_gaps(&scene.bonds, &atom_pos, plain_w, margin);

    // Step 4: Emit bond geometry primitives (trimmed strictly against label boxes).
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
        let (a_trim, b_trim) = trim_segment_for_endpoints(
            p0,
            p1,
            label_boxes_map.get(&bond.begin).map(|(_, m)| *m),
            label_boxes_map.get(&bond.end).map(|(_, m)| *m),
        );
        let Some((s0, s1)) = (a_trim.sub(b_trim).length() > 1e-3).then_some((a_trim, b_trim)) else {
            continue;
        };

        let gaps = crossing_gaps.get(&bond.id).map(Vec::as_slice).unwrap_or(&[]);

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
                    gaps,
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
                    gaps,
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
                        gaps,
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
                        gaps,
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
                        gaps,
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
                            &[],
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
                        gaps,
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
                                gaps,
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
                            gaps,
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
    glyph_runs.extend(scheme_runs);
    glyph_outlines.extend(scheme_outlines);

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

fn detect_crossing_gaps(
    bonds: &[SceneBond],
    atom_pos: &BTreeMap<AtomId, Vec2>,
    plain_w: f64,
    margin: f64,
) -> BTreeMap<BondId, Vec<(f64, f64)>> {
    let mut gaps: BTreeMap<BondId, Vec<(f64, f64)>> = BTreeMap::new();
    let halo_half = plain_w * 1.5 + margin * 0.75;

    for front in bonds {
        if front.stereo != BondStereo::FrontUndercut {
            continue;
        }
        let fp0 = atom_pos[&front.begin];
        let fp1 = atom_pos[&front.end];
        for under in bonds {
            if under.id == front.id
                || under.begin == front.begin
                || under.begin == front.end
                || under.end == front.begin
                || under.end == front.end
            {
                continue;
            }
            let up0 = atom_pos[&under.begin];
            let up1 = atom_pos[&under.end];
            if let Some((t_f, t_u)) = segment_intersection(fp0, fp1, up0, up1)
                && t_f > 0.05
                && t_f < 0.95
                && t_u > 0.05
                && t_u < 0.95
            {
                let u_len = up1.sub(up0).length();
                if u_len > 1e-6 {
                    let dt = (halo_half / u_len).clamp(0.02, 0.35);
                    gaps.entry(under.id)
                        .or_default()
                        .push(((t_u - dt).max(0.0), (t_u + dt).min(1.0)));
                }
            }
        }
    }
    gaps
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
    crossing_gaps: &[(f64, f64)],
    all_labels: &[(AtomId, Rect, Rect)],
    out: &mut Vec<DisplayLine>,
) {
    // Collect blocked intervals [t_lo, t_hi] from crossing halos AND all label tight-ink boxes
    // (slightly inflated so f32 rounding never produces a grazing hit).
    let mut blocked: Vec<(f64, f64)> = crossing_gaps.to_vec();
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
    gaps: &[(f64, f64)],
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
                emit_trimmed_line(a, b, plain_w, LineCap::Round, false, gaps, all_labels, out);
            }
        }
        return;
    }

    // Ring or explicit Left/Right offset: primary centerline + mitered offset secondary bar.
    emit_trimmed_line(s0, s1, plain_w, LineCap::Round, false, gaps, all_labels, out);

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
        emit_trimmed_line(a, b, plain_w, LineCap::Round, false, gaps, all_labels, out);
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

    // Track parametric trim along p0 -> p1 so both label clearance and incident AtomBadge
    // circle clearance are honored monotonically.
    let mut t0 = s0.sub(p0).dot(u) / len;
    let mut t1 = s1.sub(p0).dot(u) / len;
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
    if let Some(r) = begin_badge_r {
        t0 = t0.max((r + half_w0) / len);
    }
    if let Some(r) = end_badge_r {
        t1 = t1.min(1.0 - (r + half_wb) / len);
    }
    if t1 <= t0 {
        return;
    }
    let w0 = p0.lerp(p1, t0);
    let w1 = p0.lerp(p1, t1);

    let dir = w1.sub(w0);
    if dir.dot(axis) <= 0.25 {
        return;
    }
    let n = dir.normalized().left_normal();

    // Iteratively back off wide end slightly if any non-incident dense label box touches the polygon.
    let mut end_scale = 1.0_f64;
    for _ in 0..8 {
        let cur_w1 = w0.lerp(w1, end_scale);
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
        end_scale *= 0.85;
        if end_scale < 0.2 {
            return;
        }
    }
}

fn emit_hashed_wedge(
    s0: Vec2,
    s1: Vec2,
    plain_w: f64,
    bold_w: f64,
    hash_step: f64,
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

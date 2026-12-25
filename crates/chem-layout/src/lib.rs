//! `chem-layout`: Single authoritative BondSmith chemical typography and CAD geometry layout
//! compiler (`parley` + `fontique` + `swash` + `rstar`).

pub mod color;
pub mod compiler;
pub mod display;
pub mod fonts;
pub mod geom;
pub mod rdkit;
pub mod rings;
pub mod scheme;
pub mod smart_scheme;
pub mod text;
pub mod wire;

pub use compiler::{
    COLOR_INK_BLACK, CompileOptions, LayoutError, LayoutOptions, compile_scene,
    compile_scene_interactive, compile_scene_with_options,
};
pub use display::{
    DisplayGlyphRun, DisplayLine, DisplayPolygon, DisplayScene, DisplayVectorPath, FontFamilyId,
    HitEntry, HitKind, IndexedHit, LabelBox, LineCap, MIN_LABEL_CLEARANCE_PT, SemanticGroup,
    SemanticGroupKind, SpatialHitIndex, VectorPathLayer,
};
pub use fonts::{FONTS_DIR_ENV_VAR, FontFace, FontRegistry, discover_asset_fonts_dir};
pub use geom::{
    Rect, RectF, Vec2, point_in_polygon, point_segment_distance, polygon_intersects_rect,
    rect_distance, segment_distance_to_polygon, segment_intersection, segment_rect_distance,
    segment_segment_distance, segments_intersect,
};
pub use rdkit::{median_bond_length_pt, scene_from_molecule_2d};
pub use rings::{RingCycle, find_small_rings};
pub use color::{hex_or, luminance, parse_hex_rgba, with_opacity};
pub use scheme::{arc_points, circle_points, display_dir_from_model_deg, to_display};
pub use smart_scheme::{
    CatalyticCycle, CycleIntermediate, DEFAULT_ACS_BOND_LENGTH_PT, FischerSubstituents,
    JournalFrame, MIN_OPTICAL_CLEARANCE_PT, ModelRect, PlacedBox, ReactionArrowSpec, ReactionItem,
    ReactionRow, ScopeEntry, ScopeGrid, SmartSchemeError, SmartSchemeOutput, WavyCutAttachment,
    WavyStrokeGeometry, build_fischer_projection, build_haworth_pyranose, build_newman_projection,
    build_retrosynthetic_disconnection_slash, build_wavy_cut_attachment_bond,
    format_hanging_indent_conditions,
};
pub use text::{
    CAP_HEIGHT_EM, GlyphOutline, PathVerb, RichTextStyle, ScriptKind, ShapedLabel, ShapedRichText,
    TextShaper, TextSpan, build_atom_label_spans, font_face_to_wire_id, invert_formula_rtl,
    parse_formula_to_spans, shape_label, shape_label_with_options, shape_rich_text,
    shape_rich_text_with_options,
};
pub use wire::{
    BSDS_HEADER_BYTES, BSDS_LINE_BYTES, BSDS_MAGIC, BSDS_VERSION, BSDS_VERSION_V1, DecodedBsds, WireError, decode_bsds_binary,
    encode_bsds_binary,
};

#[cfg(test)]
mod tests {
    use std::path::PathBuf;

    use chem_model::{
        AtomId, BondId, BondOrder, BondStereo, JournalStyle, SceneAtom, SceneBond, SceneGraph,
        SuperatomGroup, SuperatomId, SuperatomSubgraph, load_styles_dir,
    };
    use chem_rdkit_bridge::RdkitBridge;

    use super::*;

    fn acs_style() -> JournalStyle {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
        let styles = load_styles_dir(&root.join("styles")).expect("load styles");
        styles["acs_journal_14_4pt"].clone()
    }

    #[test]
    fn bundled_permissive_fonts_load_with_zero_system_fonts() {
        let fonts = FontRegistry::new();
        assert!(fonts.has_face(FontFace::Arimo));
        assert!(fonts.has_face(FontFace::Inter));
        assert!(fonts.has_face(FontFace::LiberationSans));
        assert!(fonts.has_face(FontFace::StixTwoText));
        assert!(fonts.has_face(FontFace::StixTwoMath));
        assert!(fonts.has_face(FontFace::JetBrainsMono));
        for name in fonts.family_names() {
            assert!(
                !name.to_ascii_lowercase().contains("heros")
                    && !name.to_ascii_lowercase().contains("gyre"),
                "forbidden LPPL font detected: {name}"
            );
        }
    }

    #[test]
    fn rtl_superatom_inversions_match_organic_chemistry_conventions() {
        assert_eq!(invert_formula_rtl("OH"), "HO");
        assert_eq!(invert_formula_rtl("NHBoc"), "BocHN");
        assert_eq!(invert_formula_rtl("CO2Me"), "MeO2C");
        assert_eq!(invert_formula_rtl("CO₂Me"), "MeO2C");
        assert_eq!(invert_formula_rtl("NH2"), "H2N");
        assert_eq!(invert_formula_rtl("NO2"), "O2N");
        assert_eq!(invert_formula_rtl("CH2OH"), "HOH2C");
        assert_eq!(invert_formula_rtl("COOH"), "HO2C");
        // VFY-05 P2: parenthesized groups must never reverse parentheses.
        assert_eq!(invert_formula_rtl("N(Me)2"), "N(Me)2");
        assert_eq!(invert_formula_rtl("C(CH3)3"), "C(CH3)3");
        assert_eq!(invert_formula_rtl("CH(CH3)2"), "CH(CH3)2");
    }

    #[test]
    fn rtl_and_ltr_superatoms_wedges_and_crossing_halo_have_zero_ink_overlaps() {
        let style = acs_style();
        let mut fonts = FontRegistry::new();

        // Build a synthetic molecule combining:
        // - Left-side RTL superatoms (`HO–`, `BocHN–`)
        // - Right-side LTR superatoms (`–OH`, `–CO2Me`)
        // - Solid wedge + hashed wedge + bridged crossing halo (`FrontUndercut`)
        let mut g = SceneGraph::new(&style.id);
        let mut a1 = SceneAtom::new(AtomId(1), "O", -14.4, 0.0);
        a1.implicit_h = 1;
        let a2 = SceneAtom::new(AtomId(2), "C", 0.0, 0.0);
        let a3 = SceneAtom::new(AtomId(3), "C", 14.4, 0.0);
        let mut a4 = SceneAtom::new(AtomId(4), "O", 28.8, 0.0);
        a4.implicit_h = 1;
        let a5 = SceneAtom::new(AtomId(5), "*", -14.4, 14.4); // RTL BocHN-
        let a6 = SceneAtom::new(AtomId(6), "*", 28.8, 14.4); // LTR -CO2Me
        let a7 = SceneAtom::new(AtomId(7), "C", 0.0, 14.4);
        let a8 = SceneAtom::new(AtomId(8), "C", 14.4, 14.4);
        g.atoms.extend([a1, a2, a3, a4, a5, a6, a7, a8]);

        let b1 = SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single);
        let b2 = SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Double);
        let b3 = SceneBond::new(BondId(3), AtomId(3), AtomId(4), BondOrder::Single);
        let mut b4 = SceneBond::new(BondId(4), AtomId(7), AtomId(5), BondOrder::Single);
        b4.stereo = BondStereo::SolidWedge;
        let mut b5 = SceneBond::new(BondId(5), AtomId(8), AtomId(6), BondOrder::Single);
        b5.stereo = BondStereo::HashedWedge;
        // Crossing pair: (2 -> 8) crossed by FrontUndercut (3 -> 7)
        let b6 = SceneBond::new(BondId(6), AtomId(2), AtomId(8), BondOrder::Single);
        let mut b7 = SceneBond::new(BondId(7), AtomId(3), AtomId(7), BondOrder::Single);
        b7.stereo = BondStereo::FrontUndercut;
        g.bonds.extend([b1, b2, b3, b4, b5, b6, b7]);

        let dummy_sub = |base: u64| SuperatomSubgraph {
            atoms: vec![SceneAtom::new(AtomId(base), "C", 0.0, 0.0)],
            bonds: vec![],
            internal_attachment_atom: AtomId(base),
        };
        g.superatoms.push(SuperatomGroup {
            id: SuperatomId(1),
            attachment_atom: AtomId(5),
            display_formula: "NHBoc".to_owned(),
            collapsed: true,
            auto_rtl: true,
            internal_subgraph: dummy_sub(100),
        });
        g.superatoms.push(SuperatomGroup {
            id: SuperatomId(2),
            attachment_atom: AtomId(6),
            display_formula: "CO2Me".to_owned(),
            collapsed: true,
            auto_rtl: true,
            internal_subgraph: dummy_sub(200),
        });

        let display = compile_scene(&g, &style, &mut fonts, LayoutOptions::default())
            .expect("compile synthetic scene");

        assert_eq!(
            display.count_bond_label_overlaps(),
            0,
            "zero bond/label ink overlaps allowed"
        );
        assert!(display.polygons.len() == 1, "expected 1 solid wedge polygon");
        assert!(display.glyph_outlines.len() >= 8, "expected swash glyph outlines");

        // Verify RTL rendered text on left-attached OH and NHBoc, LTR on right-attached OH and CO2Me.
        let joined: String = display
            .glyph_runs
            .iter()
            .map(|r| r.text.as_str())
            .collect::<Vec<_>>()
            .join("|");
        assert!(joined.contains("HO"), "expected RTL HO label, got {joined}");
        assert!(joined.contains("OH"), "expected LTR OH label, got {joined}");
        assert!(joined.contains("BocHN"), "expected RTL BocHN label, got {joined}");
        assert!(joined.contains("CO") && joined.contains("Me"), "expected LTR CO2Me label, got {joined}");

        // Verify BSDS binary wire round-trip & rstar spatial index.
        let wire = encode_bsds_binary(&display);
        let decoded = decode_bsds_binary(&wire).expect("decode BSDS");
        assert_eq!(decoded.lines, display.lines);
        assert_eq!(decoded.polygons, display.polygons);
        assert_eq!(decoded.glyph_runs, display.glyph_runs);
        assert_eq!(decoded.hit_entries, display.hit_entries);

        let rtree = display.build_spatial_index();
        assert!(!rtree.is_empty());
        let near_origin = rtree.query_point(0.0, 0.0, 5.0);
        assert!(near_origin.iter().any(|h| h.id == "a_2"));
    }

    #[test]
    fn rdkit_canonical_molecules_including_paclitaxel_meet_acs_14_4pt_and_zero_overlaps() {
        let bridge = match RdkitBridge::discover() {
            Ok(b) => b,
            Err(e) if std::env::var("BONDSMITH_REQUIRE_RDKIT").as_deref() == Ok("1") => {
                panic!("BONDSMITH_REQUIRE_RDKIT=1 but libchem_rdkit failed to load: {e}");
            }
            Err(_) => return,
        };

        let style = acs_style();
        let mut fonts = FontRegistry::new();

        let cases = [
            ("Benzene", "c1ccccc1"),
            ("Aspirin", "CC(=O)Oc1ccccc1C(=O)O"),
            ("Ibuprofen", "CC(C)Cc1ccc(C(C)C(=O)O)cc1"),
            ("Caffeine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
            ("CyclohexaneWedges", "C[C@H]1CC[C@@H](O)CC1"),
            (
                "Paclitaxel",
                "CC1=C2[C@@]([C@]([C@H]([C@@H]3[C@]4([C@H](OC4)C[C@@H]([C@]3(C(=O)[C@@H]2OC(=O)C)C)O)OC(=O)C)OC(=O)c5ccccc5)(C[C@@H]1OC(=O)[C@H](O)[C@@H](NC(=O)c6ccccc6)c7ccccc7)O)(C)C",
            ),
        ];

        for (name, smiles) in cases {
            let mol = bridge
                .from_smiles(smiles)
                .unwrap_or_else(|e| panic!("RDKit failed on {name}: {e}"));
            let scene = scene_from_molecule_2d(&mol, &style);
            let median_len = median_bond_length_pt(&scene).expect("median bond length");
            assert!(
                (median_len - 14.4).abs() < 0.01,
                "{name}: median bond length {median_len:.4} pt deviates > 0.01 pt from 14.4 pt"
            );

            let display = compile_scene(&scene, &style, &mut fonts, LayoutOptions::default())
                .unwrap_or_else(|e| panic!("compile_scene failed on {name}: {e}"));
            assert_eq!(
                display.count_bond_label_overlaps(),
                0,
                "{name}: expected 0 bond/label ink overlaps"
            );
            assert!(!display.lines.is_empty(), "{name}: expected bond lines");

            let bsds = encode_bsds_binary(&display);
            let decoded = decode_bsds_binary(&bsds).expect("BSDS round-trip");
            assert_eq!(decoded.lines.len(), display.lines.len());
            assert_eq!(decoded.hit_entries.len(), display.hit_entries.len());
        }
    }
}

#[cfg(test)]
mod scheme_tests {
    use std::path::PathBuf;

    use chem_model::{
        ArrowId, ArrowKind, AtomBadge, AtomId, BondId, BondOrder, ChemStamp, ChemStampKind,
        JournalStyle, Point2D, RadicalLobe, RichText, RingCrossingBond, RingFill, RingFillId,
        SceneAtom, SceneBond, SceneGraph, SchemeArrow, SchemeShape, SchemeShapeKind, ShapeId,
        StampId, TextAlign, TextBox, TextBoxId, load_styles_dir,
    };

    use super::*;

    fn acs_style() -> JournalStyle {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
        load_styles_dir(&root.join("styles")).expect("styles")["acs_journal_14_4pt"].clone()
    }

    fn arrow(id: u64, kind: ArrowKind, x0: f64, x1: f64, y: f64) -> SchemeArrow {
        SchemeArrow {
            id: ArrowId(id),
            kind,
            start: Point2D::new(x0, y),
            end: Point2D::new(x1, y),
            control: None,
            color: None,
            width_pt: None,
            fill_hex: None,
            above_label: Some(RichText::from_markup("**Ir(ppy)_3** (1 mol%)")),
            below_label: Some(RichText::from_markup("MeCN, *h*ν, 25 °C")),
            above_offset_pt: 0.0,
            below_offset_pt: 0.0,
        }
    }

    /// Hexagon ring (atoms 1..=6) + external `R` atom (7) with every v0.2 decoration.
    fn full_scheme() -> SceneGraph {
        let mut g = SceneGraph::new("acs_journal_14_4pt");
        for i in 0..6_u64 {
            let a = std::f64::consts::FRAC_PI_3 * i as f64;
            let mut atom = SceneAtom::new(AtomId(i + 1), "C", 14.4 * a.cos(), 14.4 * a.sin());
            if i == 0 {
                atom.color = Some("#c81e32".to_owned());
                atom.radical_electrons = 1;
                atom.radical_lobe = Some(RadicalLobe {
                    angle_deg: 0.0,
                    color_hex: "#2563eb".to_owned(),
                    show_electron: true,
                });
            }
            if i == 3 {
                atom.badge = Some(AtomBadge {
                    radius_pt: 5.5,
                    fill_hex: "#0f766e".to_owned(),
                    stroke_hex: Some("#0f1116".to_owned()),
                    label: Some("PG".to_owned()),
                    label_color_hex: None,
                });
            }
            g.atoms.push(atom);
        }
        let mut n = SceneAtom::new(AtomId(8), "N", 0.0, 40.0);
        n.radical_electrons = 2;
        g.atoms.push(n);
        g.atoms.push(SceneAtom::new(AtomId(7), "R", -40.0, 0.0));
        for i in 0..6_u64 {
            let mut b = SceneBond::new(
                BondId(i + 1),
                AtomId(i + 1),
                AtomId((i + 1) % 6 + 1),
                if i % 2 == 0 { BondOrder::Double } else { BondOrder::Single },
            );
            if i == 1 {
                b.color = Some("#c81e32".to_owned());
                b.bold = true;
            }
            if i == 4 {
                b.dashed_highlight = true;
            }
            g.bonds.push(b);
        }
        g.ring_fills.push(RingFill {
            id: RingFillId(1),
            atom_ids: (1..=6).map(AtomId).collect(),
            fill_hex: "#7c3aed".to_owned(),
            opacity: 0.2,
        });
        g.ring_crossing_bonds.push(RingCrossingBond {
            id: BondId(100),
            ring_atom_ids: (1..=6).map(AtomId).collect(),
            external_atom: AtomId(7),
            order: BondOrder::Single,
            color: None,
        });
        let kinds = [
            ArrowKind::Straight,
            ArrowKind::Equilibrium,
            ArrowKind::Resonance,
            ArrowKind::Retrosynthetic,
            ArrowKind::BlockWide,
            ArrowKind::CurvedMechanism,
            ArrowKind::CurvedByproduct,
            ArrowKind::CurvedFishhook,
        ];
        for (i, k) in kinds.into_iter().enumerate() {
            g.arrows.push(arrow(i as u64 + 1, k, 40.0, 90.0, -30.0 * i as f64));
        }
        let stamp_kinds = [
            ChemStampKind::PhotoCatCycle,
            ChemStampKind::LightbulbHv,
            ChemStampKind::RadicalDot,
            ChemStampKind::PlusSign,
            ChemStampKind::MinusSign,
            ChemStampKind::DeltaHeat,
        ];
        for (i, k) in stamp_kinds.into_iter().enumerate() {
            g.stamps.push(ChemStamp {
                id: StampId(i as u64 + 1),
                kind: k,
                pos: Point2D::new(120.0, -25.0 * i as f64),
                scale: 1.0,
                color: None,
                fill_hex: None,
                label: None,
            });
        }
        g.text_boxes.push(TextBox {
            id: TextBoxId(1),
            pos: Point2D::new(0.0, -40.0),
            content: RichText::from_markup("[**R** = {#7c3aed|F} or NH_2]\n**72%** yield"),
            font_size_pt: 8.0,
            align: TextAlign::Center,
            bg_fill_hex: Some("#f7f6f2".to_owned()),
            padding_pt: 2.0,
        });
        g.shapes.push(SchemeShape {
            id: ShapeId(1),
            kind: SchemeShapeKind::CalloutBox {
                min: Point2D::new(-60.0, -200.0),
                max: Point2D::new(140.0, 60.0),
                stroke_hex: "#c81e32".to_owned(),
                fill_hex: Some("#fdf2f2".to_owned()),
                stroke_width_pt: 0.8,
                corner_radius_pt: 4.0,
                top_badge: Some(RichText::from_markup("**e** This work")),
            },
        });
        g.shapes.push(SchemeShape {
            id: ShapeId(2),
            kind: SchemeShapeKind::HeaderBar {
                min: Point2D::new(-60.0, 62.0),
                max: Point2D::new(140.0, 74.0),
                fill_hex: "#e5e7eb".to_owned(),
                text: RichText::from_markup("**c** *Photocatalytic reduction*"),
            },
        });
        g.shapes.push(SchemeShape {
            id: ShapeId(3),
            kind: SchemeShapeKind::ArcBracket {
                center: Point2D::new(0.0, 0.0),
                radius_pt: 24.0,
                start_deg: 200.0,
                end_deg: 340.0,
                stroke_hex: "#272c36".to_owned(),
                stroke_width_pt: 0.75,
            },
        });
        g
    }

    #[test]
    fn plain_molecules_emit_no_scheme_geometry() {
        let style = acs_style();
        let mut fonts = FontRegistry::new();
        let mut g = SceneGraph::new(&style.id);
        g.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
        g.atoms.push(SceneAtom::new(AtomId(2), "O", 14.4, 0.0));
        g.bonds.push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Double));
        let d = compile_scene(&g, &style, &mut fonts, LayoutOptions::default()).unwrap();
        assert!(d.backdrop_polygons.is_empty() && d.backdrop_lines.is_empty());
        assert!(d.polygons.is_empty());
        assert!(d.lines.iter().all(|l| l.color_rgba == COLOR_INK_BLACK && !l.dashed));
    }

    #[test]
    fn full_v02_scheme_compiles_every_primitive_into_layers_and_hits() {
        let style = acs_style();
        let mut fonts = FontRegistry::new();
        let g = full_scheme();
        g.validate().expect("valid scheme");
        let d = compile_scene(&g, &style, &mut fonts, LayoutOptions::default()).expect("compile");

        // Hit kinds and prefixed IDs for every scheme primitive.
        for (kind, n, prefix) in [
            (HitKind::Arrow, 8, "arr_"),
            (HitKind::TextBox, 1, "txt_"),
            (HitKind::Shape, 3, "shp_"),
            (HitKind::Stamp, 6, "stm_"),
        ] {
            let hits: Vec<_> = d.hit_entries.iter().filter(|h| h.kind == kind).collect();
            assert_eq!(hits.len(), n, "{kind:?}");
            assert!(hits.iter().all(|h| h.id.starts_with(prefix) && h.max_x > h.min_x));
        }
        assert!(d.hit_entries.iter().any(|h| h.kind == HitKind::Bond && h.id == "b_100"));

        // Backdrops: callout fill, header bar, text bg, ring fill (translucent), block arrow,
        // photocat disc, lobe fill, badge disc; borders/arcs in backdrop_lines.
        assert!(d.backdrop_polygons.len() >= 8, "{}", d.backdrop_polygons.len());
        assert!(
            d.backdrop_polygons.iter().any(|p| p.color_rgba == 0x7C3A_ED33 && p.points.len() == 6),
            "ring fill must be a 6-vertex translucent polygon"
        );
        assert!(d.backdrop_polygons.iter().any(|p| p.color_rgba == 0x0F76_6EFF && p.points.len() == 32));
        assert!(!d.backdrop_lines.is_empty());

        // Colored bold bond + dashed highlight bond.
        assert!(d.lines.iter().any(|l| l.color_rgba == 0xC81E_32FF && l.width_pt > 1.0));
        assert!(d.lines.iter().any(|l| l.dashed && l.color_rgba == COLOR_INK_BLACK));

        // Bonds incident to the badge atom (a_4 at (-14.4, 0) display) stop at the perimeter.
        let badge_c = (-14.4_f32, 0.0_f32);
        for l in &d.lines {
            for (x, y) in [(l.x1, l.y1), (l.x2, l.y2)] {
                let dist = (x - badge_c.0).hypot(y - badge_c.1);
                assert!(dist > 5.5 - 0.02, "line endpoint inside badge: {dist}");
            }
        }

        // Rich text glyphs exist and badge label replaced the atom label.
        assert!(d.glyph_runs.iter().any(|r| r.text == "PG" && r.bold));
        assert!(d.glyph_runs.iter().any(|r| r.text.contains("This work")));
        assert!(d.glyph_runs.iter().any(|r| r.text == "3" && r.font_size_pt < 7.0));

        // Atom color override survives monochrome mode (N stays black, R label black).
        assert_eq!(d.count_bond_label_overlaps(), 0);

        // Bounds cover the callout frame (model y -200..60 -> display -60..200).
        assert!(d.bounds.min_y <= -60.0 && d.bounds.max_y >= 200.0);
        assert!(d.bounds.min_x <= -60.0 && d.bounds.max_x >= 140.0);

        // Top border is broken behind the badge: no backdrop line crosses the badge text span.
        let badge_runs: Vec<_> = d.glyph_runs.iter().filter(|r| r.text.contains("This work")).collect();
        let bx = badge_runs[0].x;
        let top_y = -60.0_f32;
        let crossing = d.backdrop_lines.iter().any(|l| {
            (l.y1 - top_y).abs() < 0.01
                && (l.y2 - top_y).abs() < 0.01
                && l.x1.min(l.x2) < bx + 2.0
                && l.x1.max(l.x2) > bx + 2.0
        });
        assert!(!crossing, "callout top border must break behind the top badge");

        // BSDS v2 round-trip of the full scheme.
        let bytes = encode_bsds_binary(&d);
        let dec = decode_bsds_binary(&bytes).unwrap();
        assert_eq!(dec.backdrop_polygons, d.backdrop_polygons);
        assert_eq!(dec.backdrop_lines, d.backdrop_lines);
        assert_eq!(dec.hit_entries, d.hit_entries);
    }

    #[test]
    fn callout_box_handles_zero_size_capsule_unclamped_radius_and_borderless() {
        let style = acs_style();
        let mut fonts = FontRegistry::new();

        // Zero-size CalloutBox (min == max) must not panic.
        let mut zero = SceneGraph::new(&style.id);
        zero.shapes.push(SchemeShape {
            id: ShapeId(1),
            kind: SchemeShapeKind::CalloutBox {
                min: Point2D::new(10.0, 10.0),
                max: Point2D::new(10.0, 10.0),
                stroke_hex: "#000000".to_owned(),
                fill_hex: Some("#eeeeee".to_owned()),
                stroke_width_pt: 0.75,
                corner_radius_pt: 4.0,
                top_badge: Some(RichText::plain("Zero")),
            },
        });
        let d_zero = compile_scene(&zero, &style, &mut fonts, LayoutOptions::default())
            .expect("zero-size callout must compile cleanly");
        assert!(d_zero.backdrop_lines.is_empty());

        // Narrow capsule (w == 2 * rad) + unclamped huge corner_radius_pt.
        let mut capsule = SceneGraph::new(&style.id);
        capsule.shapes.push(SchemeShape {
            id: ShapeId(1),
            kind: SchemeShapeKind::CalloutBox {
                min: Point2D::new(0.0, 0.0),
                max: Point2D::new(10.0, 40.0),
                stroke_hex: "#2563eb".to_owned(),
                fill_hex: Some("#eff6ff".to_owned()),
                stroke_width_pt: 0.8,
                corner_radius_pt: 5.0,
                top_badge: Some(RichText::plain("A")),
            },
        });
        capsule.shapes.push(SchemeShape {
            id: ShapeId(2),
            kind: SchemeShapeKind::CalloutBox {
                min: Point2D::new(30.0, 0.0),
                max: Point2D::new(110.0, 30.0),
                stroke_hex: "#c81e32".to_owned(),
                fill_hex: None,
                stroke_width_pt: 0.8,
                corner_radius_pt: 100.0, // must clamp to 15.0, not push badge to x=137
                top_badge: Some(RichText::plain("Title")),
            },
        });
        let d_cap = compile_scene(&capsule, &style, &mut fonts, LayoutOptions::default())
            .expect("capsule + unclamped radius must compile");
        let title_run = d_cap
            .glyph_runs
            .iter()
            .find(|r| r.text == "Title")
            .expect("Title badge run");
        assert!(
            title_run.x >= 30.0 + 15.0 && title_run.x < 110.0,
            "badge x={} should use clamped rad=15, staying inside [45, 110)",
            title_run.x
        );

        // Zero stroke_width_pt produces a borderless filled box (0 backdrop_lines).
        let mut borderless = SceneGraph::new(&style.id);
        borderless.shapes.push(SchemeShape {
            id: ShapeId(1),
            kind: SchemeShapeKind::CalloutBox {
                min: Point2D::new(0.0, 0.0),
                max: Point2D::new(60.0, 30.0),
                stroke_hex: "#000000".to_owned(),
                fill_hex: Some("#eef2ff".to_owned()),
                stroke_width_pt: 0.0,
                corner_radius_pt: 3.0,
                top_badge: None,
            },
        });
        let d_bl = compile_scene(&borderless, &style, &mut fonts, LayoutOptions::default())
            .expect("borderless callout must compile");
        assert_eq!(d_bl.backdrop_polygons.len(), 1);
        assert!(d_bl.backdrop_lines.is_empty());
    }

    #[test]
    fn atom_badge_clips_solid_wedge_ring_crossing_bond_and_bold_round_caps() {
        use chem_model::BondStereo;

        let style = acs_style();
        let mut fonts = FontRegistry::new();

        let mut g = SceneGraph::new(&style.id);
        // Atom 1 at (0, 0), badged Atom 2 at (20, 0) with radius 6.0 (edge at x=14).
        g.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
        let mut badged = SceneAtom::new(AtomId(2), "C", 20.0, 0.0);
        badged.badge = Some(AtomBadge {
            radius_pt: 6.0,
            fill_hex: "#0f766e".to_owned(),
            stroke_hex: Some("#000000".to_owned()),
            label: Some("PG".to_owned()),
            label_color_hex: Some("#ffffff".to_owned()),
        });
        g.atoms.push(badged);
        // Atom 3 at (20, 20) connected to badged Atom 2 with a bold single bond.
        g.atoms.push(SceneAtom::new(AtomId(3), "C", 20.0, 20.0));

        // SolidWedge from Atom 1 -> badged Atom 2.
        let mut wedge = SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single);
        wedge.stereo = BondStereo::SolidWedge;
        g.bonds.push(wedge);

        // Bold regular bond from Atom 3 -> badged Atom 2.
        let mut bold_b = SceneBond::new(BondId(2), AtomId(3), AtomId(2), BondOrder::Single);
        bold_b.bold = true;
        g.bonds.push(bold_b);

        // Ring (atoms 10..13) + badged external atom 14 at (-24, 0) with RingCrossingBond.
        g.atoms.push(SceneAtom::new(AtomId(10), "C", -50.0, -8.0));
        g.atoms.push(SceneAtom::new(AtomId(11), "C", -36.0, -8.0));
        g.atoms.push(SceneAtom::new(AtomId(12), "C", -36.0, 8.0));
        g.atoms.push(SceneAtom::new(AtomId(13), "C", -50.0, 8.0));
        let mut ext = SceneAtom::new(AtomId(14), "R", -20.0, 0.0);
        ext.badge = Some(AtomBadge {
            radius_pt: 6.0,
            fill_hex: "#7c3aed".to_owned(),
            stroke_hex: None,
            label: Some("R".to_owned()),
            label_color_hex: Some("#ffffff".to_owned()),
        });
        g.atoms.push(ext);
        g.ring_crossing_bonds.push(RingCrossingBond {
            id: BondId(10),
            ring_atom_ids: vec![AtomId(10), AtomId(11), AtomId(12), AtomId(13)],
            external_atom: AtomId(14),
            order: BondOrder::Single,
            color: None,
        });

        let d = compile_scene(&g, &style, &mut fonts, LayoutOptions::default())
            .expect("compile badge clipping scene");

        // 1. SolidWedge polygon stays strictly outside badged Atom 2 at (20, 0) (r = 6.0).
        assert_eq!(d.polygons.len(), 1);
        for pt in &d.polygons[0].points {
            let dist = (f64::from(pt[0]) - 20.0).hypot(f64::from(pt[1]) - 0.0);
            assert!(
                dist >= 6.0 + 0.5,
                "SolidWedge vertex ({}, {}) intrudes into badge r=6 (dist={dist:.2})",
                pt[0],
                pt[1]
            );
        }

        // 2. Bold line endpoint stays at least r + width/2 away from badged Atom 2.
        let bold_line = d
            .lines
            .iter()
            .find(|l| l.width_pt > 1.5)
            .expect("bold line present");
        let half_w = f64::from(bold_line.width_pt) * 0.5;
        for (x, y) in [(bold_line.x1, bold_line.y1), (bold_line.x2, bold_line.y2)] {
            let dist = (f64::from(x) - 20.0).hypot(f64::from(y) - 0.0);
            assert!(
                dist >= 6.0 + half_w - 0.05,
                "Bold bond round cap intrudes onto badge rim (dist={dist:.2}, need >= {:.2})",
                6.0 + half_w
            );
        }

        // 3. RingCrossingBond stays outside badged external_atom at (-20, 0) (r = 6.0).
        let rcb_line = d
            .lines
            .iter()
            .find(|l| l.x1 < -20.0 || l.x2 < -20.0)
            .expect("ring-crossing line present");
        let rcb_half_w = f64::from(rcb_line.width_pt) * 0.5;
        for (x, y) in [(rcb_line.x1, rcb_line.y1), (rcb_line.x2, rcb_line.y2)] {
            let dist = (f64::from(x) - (-20.0)).hypot(f64::from(y) - 0.0);
            assert!(
                dist >= 6.0 + rcb_half_w - 0.05,
                "RingCrossingBond intrudes into external_atom badge (dist={dist:.2})"
            );
        }
    }

    #[test]
    fn equilibrium_and_implies_arrows_shape_without_notdef_tofu() {
        use parley::LayoutContext;
        use swash::scale::ScaleContext;

        let mut fonts = FontRegistry::new();
        assert!(fonts.has_face(FontFace::StixTwoMath));
        let mut lcx: LayoutContext<()> = LayoutContext::new();
        let mut scx = ScaleContext::new();
        let style = RichTextStyle::arimo(10.0);

        let tofu = shape_rich_text(&mut fonts, &mut lcx, &mut scx, &RichText::plain("\u{E000}"), &style);
        for sym in ["\u{21CC}", "\u{21D2}"] {
            let shaped =
                shape_rich_text(&mut fonts, &mut lcx, &mut scx, &RichText::plain(sym), &style);
            assert!(!shaped.outlines.is_empty(), "{sym}: expected vector outline");
            assert_ne!(
                shaped.outlines, tofu.outlines,
                "{sym}: rendered as .notdef tofu instead of STIX Two Math glyph"
            );
        }
    }

    #[test]
    fn short_arrows_vertical_arrow_labels_and_crlf_multiline_text() {
        let style = acs_style();
        let mut fonts = FontRegistry::new();

        // Short Straight / Resonance / Retrosynthetic arrows must not protrude behind start.
        for kind in [
            ArrowKind::Straight,
            ArrowKind::Resonance,
            ArrowKind::Retrosynthetic,
        ] {
            let mut g = SceneGraph::new(&style.id);
            g.arrows.push(SchemeArrow {
                id: ArrowId(1),
                kind,
                start: Point2D::new(0.0, 0.0),
                end: Point2D::new(1.5, 0.0),
                control: None,
                color: None,
                width_pt: None,
                fill_hex: None,
                above_label: None,
                below_label: None,
                above_offset_pt: 0.0,
                below_offset_pt: 0.0,
            });
            let d = compile_scene(&g, &style, &mut fonts, LayoutOptions::default()).unwrap();
            if kind == ArrowKind::Straight || kind == ArrowKind::Resonance {
                assert!(
                    d.lines.is_empty(),
                    "{kind:?} short arrow should skip inverted shaft, got {:?}",
                    d.lines
                );
            }
        }

        // Vertical arrow offsets above_label / below_label horizontally clear of x=0 shaft.
        let mut vert = SceneGraph::new(&style.id);
        vert.arrows.push(SchemeArrow {
            id: ArrowId(1),
            kind: ArrowKind::Straight,
            start: Point2D::new(0.0, 0.0),
            end: Point2D::new(0.0, -40.0),
            control: None,
            color: None,
            width_pt: None,
            fill_hex: None,
            above_label: Some(RichText::plain("hv")),
            below_label: Some(RichText::plain("rt")),
            above_offset_pt: 0.0,
            below_offset_pt: 0.0,
        });
        let dv = compile_scene(&vert, &style, &mut fonts, LayoutOptions::default()).unwrap();
        let hv = dv.glyph_runs.iter().find(|r| r.text == "hv").expect("hv run");
        let rt = dv.glyph_runs.iter().find(|r| r.text == "rt").expect("rt run");
        assert!(
            hv.x > 1.0 && (rt.x + rt.ink_width_pt) < -1.0,
            "vertical arrow labels must sit on opposite sides clear of x=0: hv={hv:?}, rt={rt:?}"
        );

        // CRLF stripped in shape_rich_text & multiline atom.label_override separates lines
        // even when digits split spans into subscripts (e.g. "Line1\r\nLine2").
        let mut multi = SceneGraph::new(&style.id);
        let mut a = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
        a.label_override = Some("Line1\r\nLine2".to_owned());
        multi.atoms.push(a);
        multi.text_boxes.push(TextBox {
            id: TextBoxId(1),
            pos: Point2D::new(40.0, 0.0),
            content: RichText::plain("RowA\r\nRowB"),
            font_size_pt: 8.0,
            align: TextAlign::Left,
            bg_fill_hex: None,
            padding_pt: 0.0,
        });
        let dm = compile_scene(&multi, &style, &mut fonts, LayoutOptions::default()).unwrap();
        assert!(
            dm.glyph_runs
                .iter()
                .all(|r| !r.text.contains('\r') && !r.text.contains('\n')),
            "glyph runs must not contain raw CR/LF: {:?}",
            dm.glyph_runs
        );
        let line_runs: Vec<_> = dm.glyph_runs.iter().filter(|r| r.text == "Line").collect();
        assert_eq!(line_runs.len(), 2, "expected 2 Line runs: {:?}", dm.glyph_runs);
        assert!(
            (line_runs[1].y - line_runs[0].y) > 5.0,
            "multiline atom override must separate line baselines: {:?}",
            line_runs
        );
        let sub1 = dm.glyph_runs.iter().find(|r| r.text == "1").expect("sub 1");
        let sub2 = dm.glyph_runs.iter().find(|r| r.text == "2").expect("sub 2");
        assert!(
            (sub2.y - sub1.y) > 5.0,
            "subscripts on line 1 vs line 2 must also separate vertically: {sub1:?} vs {sub2:?}"
        );
    }

    #[test]
    fn rdkit_conversion_preserves_radical_electrons() {
        use chem_rdkit_bridge::{Atom2D, ChiralTag, Layout, Molecule2D};

        let style = acs_style();
        let mol = Molecule2D {
            abi: 1,
            layout: Layout::Coordgen,
            canonical_smiles: "[CH3]".to_owned(),
            inchi: None,
            inchikey: None,
            inchi_return_code: 0,
            inchi_message: None,
            rdkit_formula: "CH3".to_owned(),
            rdkit_avg_mw: 15.035,
            rdkit_exact_mw: 15.023,
            net_charge: 0,
            num_fragments: 1,
            stereo: Vec::new(),
            atoms: vec![
                Atom2D {
                    idx: 0,
                    symbol: "C".to_owned(),
                    atomic_num: 6,
                    isotope: 0,
                    formal_charge: 0,
                    num_hs: 3,
                    num_radical_electrons: 1,
                    aromatic: false,
                    x: 0.0,
                    y: 0.0,
                    cip: None,
                    chiral_tag: ChiralTag::None,
                },
                Atom2D {
                    idx: 1,
                    symbol: "C".to_owned(),
                    atomic_num: 6,
                    isotope: 0,
                    formal_charge: 0,
                    num_hs: 2,
                    num_radical_electrons: 2,
                    aromatic: false,
                    x: 1.0,
                    y: 0.0,
                    cip: None,
                    chiral_tag: ChiralTag::None,
                },
            ],
            bonds: Vec::new(),
            molblock_v3000: String::new(),
        };

        let scene = scene_from_molecule_2d(&mol, &style);
        assert_eq!(scene.atoms[0].radical_electrons, 1);
        assert_eq!(scene.atoms[1].radical_electrons, 2);
    }

    #[test]
    fn curved_fishhook_arrow_emits_harpoon_head_and_continuous_bezier_path() {
        let style = acs_style();
        let mut fonts = FontRegistry::new();
        let mut g = SceneGraph::new(&style.id);
        g.arrows.push(SchemeArrow {
            id: ArrowId(5),
            kind: ArrowKind::CurvedFishhook,
            start: Point2D::new(0.0, 0.0),
            end: Point2D::new(30.0, 0.0),
            control: Some(Point2D::new(15.0, 14.0)),
            color: Some("#c81e32".to_owned()),
            width_pt: Some(0.75),
            fill_hex: None,
            above_label: None,
            below_label: None,
            above_offset_pt: 0.0,
            below_offset_pt: 0.0,
        });
        let d = compile_scene(&g, &style, &mut fonts, LayoutOptions::default()).unwrap();
        assert_eq!(d.polygons.len(), 1, "fishhook emits 1 harpoon half-head");
        assert_eq!(d.polygons[0].points.len(), 3, "harpoon head is a 3-vertex triangle");
        assert_eq!(d.polygons[0].color_rgba, 0xC81E_32FF);
        assert!(d.vector_paths.iter().any(|vp| vp.group_id == "arrow_5"));
        assert!(
            d.semantic_groups
                .iter()
                .any(|sg| sg.id == "arrow_5" && sg.kind == SemanticGroupKind::Arrow)
        );
    }

    #[test]
    fn interactive_compile_skips_glyph_outlines_while_preserving_runs_geometry_and_groups() {
        let style = acs_style();
        let mut fonts = FontRegistry::new();
        let g = full_scheme();

        let full = compile_scene(&g, &style, &mut fonts, LayoutOptions::default()).unwrap();
        let full_explicit = compile_scene_with_options(
            &g,
            &style,
            &mut fonts,
            LayoutOptions::default(),
            CompileOptions::default(),
        )
        .unwrap();
        assert_eq!(
            full, full_explicit,
            "compile_scene must be 100% identical to compile_scene_with_options(default)"
        );
        assert!(!full.glyph_outlines.is_empty());

        let fast =
            compile_scene_interactive(&g, &style, &mut fonts, LayoutOptions::default()).unwrap();
        assert!(
            fast.glyph_outlines.is_empty(),
            "interactive compile must skip swash glyph outline tessellation"
        );
        assert_eq!(fast.glyph_runs.len(), full.glyph_runs.len());
        assert_eq!(fast.polygons.len(), full.polygons.len());
        assert_eq!(fast.backdrop_polygons.len(), full.backdrop_polygons.len());
        assert_eq!(fast.hit_entries.len(), full.hit_entries.len());
        assert_eq!(fast.count_bond_label_overlaps(), 0);
        assert_eq!(fast.semantic_groups.len(), full.semantic_groups.len());

        // Verify semantic group IDs: two disconnected molecular fragments (`mol_1`, `mol_2`),
        // shapes, arrows, stamps, and text boxes.
        let ids: Vec<&str> = full.semantic_groups.iter().map(|sg| sg.id.as_str()).collect();
        assert!(ids.contains(&"mol_1"), "expected mol_1 in {ids:?}");
        assert!(ids.contains(&"mol_2"), "expected mol_2 in {ids:?}");
        assert!(ids.contains(&"arrow_1"), "expected arrow_1 in {ids:?}");
        assert!(ids.contains(&"shape_1"), "expected shape_1 in {ids:?}");
        assert!(ids.contains(&"stamp_1"), "expected stamp_1 in {ids:?}");
        assert!(ids.contains(&"text_1"), "expected text_1 in {ids:?}");
    }

    #[test]
    fn p1_4_find_small_rings_ignores_two_membered_parallel_edges() {
        let bonds = vec![
            SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
            SceneBond::new(BondId(2), AtomId(2), AtomId(1), BondOrder::Single),
        ];
        assert!(
            find_small_rings(&bonds).is_empty(),
            "parallel edges must not form a 2-membered ring"
        );
    }

    #[test]
    fn p1_5_interactive_text_shaping_skips_whitespace_glyphs_for_ink_anchor() {
        let mut fonts = FontRegistry::new();
        let mut layout_cx = parley::LayoutContext::new();
        let mut scale_cx = swash::scale::ScaleContext::new();

        let plain_spans = vec![TextSpan {
            text: "O".to_owned(),
            script: ScriptKind::Normal,
            bold: false,
            italic: false,
        }];
        let padded_ltr_spans = vec![TextSpan {
            text: "   O".to_owned(),
            script: ScriptKind::Normal,
            bold: false,
            italic: false,
        }];
        let padded_rtl_spans = vec![TextSpan {
            text: "O   ".to_owned(),
            script: ScriptKind::Normal,
            bold: false,
            italic: false,
        }];

        let anchor = Vec2::new(50.0, 20.0);
        let a_plain = shape_label_with_options(
            &mut fonts,
            &mut layout_cx,
            &mut scale_cx,
            &plain_spans,
            anchor,
            false,
            FontFace::Arimo,
            10.0,
            COLOR_INK_BLACK,
            false,
        );
        let a_ltr = shape_label_with_options(
            &mut fonts,
            &mut layout_cx,
            &mut scale_cx,
            &padded_ltr_spans,
            anchor,
            false,
            FontFace::Arimo,
            10.0,
            COLOR_INK_BLACK,
            false,
        );
        let a_rtl = shape_label_with_options(
            &mut fonts,
            &mut layout_cx,
            &mut scale_cx,
            &padded_rtl_spans,
            anchor,
            true,
            FontFace::Arimo,
            10.0,
            COLOR_INK_BLACK,
            false,
        );

        assert!(
            (a_ltr.tight_ink_box.center().x - anchor.x).abs() < 1e-4,
            "leading spaces shifted LTR anchor: {:?}",
            a_ltr.tight_ink_box
        );
        assert!(
            (a_rtl.tight_ink_box.center().x - anchor.x).abs() < 1e-4,
            "trailing spaces shifted RTL anchor: {:?}",
            a_rtl.tight_ink_box
        );
        assert!(
            ((a_ltr.tight_ink_box.max_x - a_ltr.tight_ink_box.min_x)
                - (a_plain.tight_ink_box.max_x - a_plain.tight_ink_box.min_x))
                .abs()
                < 1e-4,
            "spaces must not inflate tight_ink_box width"
        );

        let ws_rich = shape_rich_text_with_options(
            &mut fonts,
            &mut layout_cx,
            &mut scale_cx,
            &RichText::plain("   "),
            &RichTextStyle::arimo(10.0),
            false,
        );
        assert!(
            ws_rich.ink.is_empty(),
            "whitespace-only rich text must have empty ink in interactive mode"
        );
    }

    #[test]
    fn p2_5_lightbulb_and_delta_heat_fills_live_on_backdrop_layer() {
        let style = acs_style();
        let mut fonts = FontRegistry::new();
        let mut g = SceneGraph::new(&style.id);
        g.stamps.push(ChemStamp {
            id: StampId(1),
            kind: ChemStampKind::LightbulbHv,
            pos: Point2D::new(0.0, 0.0),
            scale: 1.0,
            color: Some("#2b2b2b".to_owned()),
            fill_hex: Some("#fef3c7".to_owned()),
            label: None,
        });
        g.stamps.push(ChemStamp {
            id: StampId(2),
            kind: ChemStampKind::DeltaHeat,
            pos: Point2D::new(30.0, 0.0),
            scale: 1.0,
            color: Some("#2b2b2b".to_owned()),
            fill_hex: Some("#fee2e2".to_owned()),
            label: None,
        });

        let d = compile_scene(&g, &style, &mut fonts, LayoutOptions::default()).unwrap();
        for gid in ["stamp_1", "stamp_2"] {
            let paths: Vec<_> = d
                .vector_paths
                .iter()
                .filter(|vp| vp.group_id == gid)
                .collect();
            let has_backdrop_fill = paths
                .iter()
                .any(|vp| vp.layer == VectorPathLayer::Backdrop && vp.fill_rgba.is_some());
            assert!(has_backdrop_fill, "{gid} must emit fill on Backdrop layer");
            let front_has_fill = paths
                .iter()
                .any(|vp| vp.layer == VectorPathLayer::Front && vp.fill_rgba.is_some());
            assert!(!front_has_fill, "{gid} Front stroke path must not carry fill");
        }
        // LightbulbHv backdrop fill path must be closed while its front neck stroke stays open.
        let bulb_fill = d
            .vector_paths
            .iter()
            .find(|vp| vp.group_id == "stamp_1" && vp.layer == VectorPathLayer::Backdrop)
            .expect("bulb fill");
        assert!(matches!(bulb_fill.verbs.last(), Some(PathVerb::Close)));
        let bulb_stroke = d
            .vector_paths
            .iter()
            .find(|vp| vp.group_id == "stamp_1" && vp.layer == VectorPathLayer::Front)
            .expect("bulb stroke");
        assert!(!matches!(bulb_stroke.verbs.last(), Some(PathVerb::Close)));
    }
}

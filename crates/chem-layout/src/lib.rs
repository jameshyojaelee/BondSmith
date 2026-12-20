//! `chem-layout`: Single authoritative BondSmith chemical typography and CAD geometry layout
//! compiler (`parley` + `fontique` + `swash` + `rstar`).

pub mod compiler;
pub mod display;
pub mod fonts;
pub mod geom;
pub mod rdkit;
pub mod rings;
pub mod text;
pub mod wire;

pub use compiler::{COLOR_INK_BLACK, LayoutError, LayoutOptions, compile_scene};
pub use display::{
    DisplayGlyphRun, DisplayLine, DisplayPolygon, DisplayScene, FontFamilyId, HitEntry, HitKind,
    IndexedHit, LabelBox, LineCap, SpatialHitIndex,
};
pub use fonts::{FONTS_DIR_ENV_VAR, FontFace, FontRegistry, discover_asset_fonts_dir};
pub use geom::{
    Rect, RectF, Vec2, point_in_polygon, point_segment_distance, polygon_intersects_rect,
    segment_intersection, segment_rect_distance, segments_intersect,
};
pub use rdkit::{median_bond_length_pt, scene_from_molecule_2d};
pub use rings::{RingCycle, find_small_rings};
pub use text::{
    GlyphOutline, PathVerb, ScriptKind, ShapedLabel, TextSpan, build_atom_label_spans,
    font_face_to_wire_id, invert_formula_rtl, parse_formula_to_spans, shape_label,
};
pub use wire::{
    BSDS_HEADER_BYTES, BSDS_MAGIC, BSDS_VERSION, DecodedBsds, WireError, decode_bsds_binary,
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

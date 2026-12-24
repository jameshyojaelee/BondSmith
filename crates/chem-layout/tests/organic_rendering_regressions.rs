//! Regression & showcase tests for:
//! 1. RED-13 `chem-layout` P1 & P2 fixes (ring `Center` CIP, overlay double-render & dashed NOESY,
//!    correlation arc label clearance, `AtomBadge` bracket/dative clearance, `NaN`/narrow bracket
//!    guards, unique group IDs, shallow diagonal dative backoff).
//! 2. Explicit ACS/RSC/Nature aldehyde `H` rendering (`O=CCc1ccccc1`, `O=Cc1ccccc1`).
//! 3. Label-to-label collision detection & avoidance (Paclitaxel `"OHO"` fix + synthetic cages).
//! 4. Bridged-ring bond-crossing halo breaks (Norbornane, Adamantane, bridged double bonds,
//!    Paclitaxel, and non-crossing Benzene bit-identity).

use std::collections::BTreeSet;
use std::f64::consts::{FRAC_PI_3, FRAC_PI_6, PI};
use std::path::PathBuf;

use chem_layout::compiler::{
    BracketOverlaySpec, CorrelationOverlayKind, append_2d_correlation_arcs, append_bracket_overlay,
    append_dative_bond_overlay, compile_2d_correlation_arcs,
};
use chem_layout::{
    DisplayScene, FontRegistry, LabelBox, LayoutOptions, MIN_LABEL_CLEARANCE_PT, RectF, Vec2,
    compile_scene, compile_scene_interactive, invert_formula_rtl, point_segment_distance,
    rect_distance, scene_from_molecule_2d, segment_distance_to_polygon, segment_intersection,
};
use chem_model::{
    AtomBadge, AtomId, BondId, BondOrder, BondStereo, DoubleBondOffset, JournalStyle,
    RingCrossingBond, SceneAtom, SceneBond, SceneGraph, SuperatomGroup, SuperatomId,
    SuperatomSubgraph, load_styles_dir,
};
use chem_rdkit_bridge::RdkitBridge;

fn acs_style() -> JournalStyle {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let styles = load_styles_dir(&root.join("styles")).expect("load styles");
    styles["acs_journal_14_4pt"].clone()
}

/// Exact pre-baked 62-atom CoordGen 14.4 pt Paclitaxel coordinates (C47H51NO14, 11 stereocenters)
/// matching the public showcase plate, where C1-OH (atom 60) sits directly left of C2-benzoate O (atom 28).
fn build_paclitaxel_fixture(style_id: &str) -> SceneGraph {
    const ATOMS: [(&str, f64, f64, u8, Option<&str>); 62] = [
        ("C", -13.9831, -41.8656, 3, None),
        ("C", -2.1371, -33.9770, 0, None),
        ("C", 11.0396, -39.8064, 0, None),
        ("C", 19.5993, -32.1020, 0, None),
        ("C", 22.1338, -20.8234, 0, Some("S")),
        ("C", 34.7546, -18.1967, 1, Some("S")),
        ("C", 45.2210, -29.5156, 1, Some("R")),
        ("C", 58.4092, -24.3976, 0, Some("S")),
        ("C", 69.8059, -33.4787, 1, Some("R")),
        ("O", 78.7285, -22.2375, 0, None),
        ("C", 67.4384, -13.1565, 2, None),
        ("C", 67.9424, -48.1847, 2, None),
        ("C", 54.6247, -54.1321, 1, Some("S")),
        ("C", 43.1704, -45.7884, 0, Some("S")),
        ("C", 29.5214, -55.7133, 0, None),
        ("O", 32.2662, -69.8663, 0, None),
        ("C", 14.7521, -52.0066, 1, Some("R")),
        ("O", 5.8035, -63.4033, 0, None),
        ("C", -8.1393, -62.8330, 0, None),
        ("O", -15.5441, -75.1456, 0, None),
        ("C", -14.8385, -50.4715, 3, None),
        ("C", 43.1704, -60.1862, 3, None),
        ("O", 53.1155, -68.4378, 1, None),
        ("O", 50.0424, -13.4675, 0, None),
        ("C", 55.3216, -0.7603, 0, None),
        ("O", 69.5985, 1.2989, 0, None),
        ("C", 46.5689, 9.9768, 3, None),
        ("O", 40.5408, -5.2303, 0, None),
        ("C", 33.7638, 6.4688, 0, None),
        ("O", 19.3977, 6.6877, 0, None),
        ("C", 41.3645, 18.6316, 0, None),
        ("C", 34.3168, 31.1256, 1, None),
        ("C", 41.6122, 43.5016, 1, None),
        ("C", 56.0100, 43.3576, 1, None),
        ("C", 63.1124, 30.8866, 1, None),
        ("C", 55.7710, 18.5308, 1, None),
        ("C", 10.5499, -12.1974, 2, None),
        ("C", -2.5835, -19.1385, 1, Some("S")),
        ("O", -15.3569, -11.7797, 0, None),
        ("C", -15.6651, 2.8715, 0, None),
        ("O", -3.3467, 10.2936, 0, None),
        ("C", -28.4817, 10.0430, 1, Some("R")),
        ("O", -40.8807, 2.6843, 1, None),
        ("C", -28.6948, 24.6425, 1, Some("S")),
        ("N", -41.2579, 31.8025, 1, None),
        ("C", -41.2810, 46.2953, 0, None),
        ("O", -28.8129, 53.4985, 0, None),
        ("C", -53.7865, 53.5446, 0, None),
        ("C", -66.2489, 46.3385, 1, None),
        ("C", -78.7285, 53.5417, 1, None),
        ("C", -78.7228, 67.9395, 1, None),
        ("C", -66.2604, 75.1456, 1, None),
        ("C", -53.7779, 67.9424, 1, None),
        ("C", -16.3592, 31.9321, 0, None),
        ("C", -16.3765, 46.3328, 1, None),
        ("C", -3.9314, 53.5677, 1, None),
        ("C", 8.5454, 46.3673, 1, None),
        ("C", 8.6001, 31.9666, 1, None),
        ("C", -3.8623, 24.7663, 1, None),
        ("O", 25.2444, -6.7626, 1, None),
        ("C", 25.4057, -45.2930, 3, None),
        ("C", 33.9424, -30.7022, 3, None),
    ];
    const BONDS: [(u64, u64, u8, u8); 68] = [
        (0, 1, 1, 0),
        (1, 2, 2, 0),
        (2, 3, 1, 0),
        (3, 4, 1, 0),
        (4, 5, 1, 0),
        (6, 5, 1, 2),
        (6, 7, 1, 0),
        (7, 8, 1, 0),
        (8, 9, 1, 0),
        (9, 10, 1, 0),
        (8, 11, 1, 2),
        (11, 12, 1, 0),
        (12, 13, 1, 0),
        (13, 14, 1, 0),
        (14, 15, 2, 0),
        (14, 16, 1, 0),
        (16, 17, 1, 2),
        (17, 18, 1, 0),
        (18, 19, 2, 0),
        (18, 20, 1, 0),
        (13, 21, 1, 2),
        (12, 22, 1, 2),
        (7, 23, 1, 1),
        (23, 24, 1, 0),
        (24, 25, 2, 0),
        (24, 26, 1, 0),
        (5, 27, 1, 1),
        (27, 28, 1, 0),
        (28, 29, 2, 0),
        (28, 30, 1, 0),
        (30, 31, 2, 0),
        (31, 32, 1, 0),
        (32, 33, 2, 0),
        (33, 34, 1, 0),
        (34, 35, 2, 0),
        (4, 36, 1, 0),
        (36, 37, 1, 0),
        (37, 38, 1, 1),
        (38, 39, 1, 0),
        (39, 40, 2, 0),
        (39, 41, 1, 0),
        (41, 42, 1, 2),
        (41, 43, 1, 0),
        (43, 44, 1, 1),
        (44, 45, 1, 0),
        (45, 46, 2, 0),
        (45, 47, 1, 0),
        (47, 48, 2, 0),
        (48, 49, 1, 0),
        (49, 50, 2, 0),
        (50, 51, 1, 0),
        (51, 52, 2, 0),
        (43, 53, 1, 0),
        (53, 54, 2, 0),
        (54, 55, 1, 0),
        (55, 56, 2, 0),
        (56, 57, 1, 0),
        (57, 58, 2, 0),
        (4, 59, 1, 2),
        (3, 60, 1, 0),
        (3, 61, 1, 0),
        (37, 1, 1, 0),
        (16, 2, 1, 0),
        (13, 6, 1, 0),
        (10, 7, 1, 0),
        (35, 30, 1, 0),
        (52, 47, 1, 0),
        (58, 53, 1, 0),
    ];

    let mut scene = SceneGraph::new(style_id);
    for (idx, &(el, x, y, imp_h, cip)) in ATOMS.iter().enumerate() {
        let mut atom = SceneAtom::new(AtomId(idx as u64 + 1), el, x, y);
        atom.implicit_h = imp_h;
        atom.cip = cip.map(str::to_owned);
        scene.atoms.push(atom);
    }
    for (idx, &(b, e, ord, st)) in BONDS.iter().enumerate() {
        let mut bond = SceneBond::new(
            BondId(idx as u64 + 1),
            AtomId(b + 1),
            AtomId(e + 1),
            if ord == 2 {
                BondOrder::Double
            } else {
                BondOrder::Single
            },
        );
        bond.stereo = match st {
            1 => BondStereo::SolidWedge,
            2 => BondStereo::HashedWedge,
            _ => BondStereo::None,
        };
        scene.bonds.push(bond);
    }
    scene
}

fn build_phenylacetaldehyde_fixture(style_id: &str) -> SceneGraph {
    let l = 14.4_f64;
    let mut g = SceneGraph::new(style_id);
    for i in 0..6u64 {
        let a = FRAC_PI_3 * (i as f64);
        let mut c = SceneAtom::new(AtomId(i + 1), "C", l * a.cos(), l * a.sin());
        c.implicit_h = if i == 0 { 0 } else { 1 };
        g.atoms.push(c);
    }
    for i in 0..6u64 {
        g.bonds.push(SceneBond::new(
            BondId(i + 1),
            AtomId(i + 1),
            AtomId((i + 1) % 6 + 1),
            if i % 2 == 0 {
                BondOrder::Double
            } else {
                BondOrder::Single
            },
        ));
    }
    // C7 (CH2) -> C8 (CH=O) = O9
    let mut c7 = SceneAtom::new(AtomId(7), "C", 2.0 * l, 0.0);
    c7.implicit_h = 2;
    let mut c8 = SceneAtom::new(
        AtomId(8),
        "C",
        2.0 * l + l * 0.5,
        l * (3.0_f64).sqrt() * 0.5,
    );
    c8.implicit_h = 1;
    let o9 = SceneAtom::new(AtomId(9), "O", 3.5 * l, l * (3.0_f64).sqrt() * 0.5);
    g.atoms.extend([c7, c8, o9]);
    g.bonds
        .push(SceneBond::new(BondId(7), AtomId(1), AtomId(7), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(8), AtomId(7), AtomId(8), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(9), AtomId(8), AtomId(9), BondOrder::Double));
    g
}

fn build_benzaldehyde_fixture(style_id: &str) -> SceneGraph {
    let l = 14.4_f64;
    let mut g = SceneGraph::new(style_id);
    for i in 0..6u64 {
        let a = FRAC_PI_3 * (i as f64);
        let mut c = SceneAtom::new(AtomId(i + 1), "C", l * a.cos(), l * a.sin());
        c.implicit_h = if i == 0 { 0 } else { 1 };
        g.atoms.push(c);
    }
    for i in 0..6u64 {
        g.bonds.push(SceneBond::new(
            BondId(i + 1),
            AtomId(i + 1),
            AtomId((i + 1) % 6 + 1),
            if i % 2 == 0 {
                BondOrder::Double
            } else {
                BondOrder::Single
            },
        ));
    }
    let mut c7 = SceneAtom::new(AtomId(7), "C", 2.0 * l, 0.0);
    c7.implicit_h = 1;
    let o8 = SceneAtom::new(AtomId(8), "O", 2.5 * l, l * (3.0_f64).sqrt() * 0.5);
    g.atoms.extend([c7, o8]);
    g.bonds
        .push(SceneBond::new(BondId(7), AtomId(1), AtomId(7), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(8), AtomId(7), AtomId(8), BondOrder::Double));
    g
}

/// Pure-Rust 2D projection of norbornane (bicyclo[2.2.1]heptane) where the methano bridge
/// (C1–C7–C4) visually crosses the back ethano edge (C5–C6).
fn build_crossed_norbornane_fixture(style_id: &str) -> SceneGraph {
    let mut g = SceneGraph::new(style_id);
    // C1..C6 base boat + C7 apical bridge such that C4–C7 crosses C5–C6 cleanly near midpoints.
    let coords: [(u64, f64, f64); 7] = [
        (1, -14.0, 0.0),   // bridgehead C1
        (2, -7.0, -12.0),  // front-left C2
        (3, 7.0, -12.0),   // front-right C3
        (4, 14.0, 0.0),    // bridgehead C4
        (5, 8.0, 11.0),    // back-right C5
        (6, -8.0, 11.0),   // back-left C6
        (7, 0.0, 18.0),    // apical methano C7 (C1–C7 crosses? Let's place C7 at (0, 22) and C5/C6 at y=8)
    ];
    let _ = coords;
    // Exact geometry: C5–C6 runs horizontally at y = 8 from x = -11 to x = +11;
    // C1(-14, -2) -> C7(0, 16) crosses C5–C6 at x ≈ -6.22 (t ≈ 0.56 on C1-C7, t ≈ 0.22 on C5-C6);
    // C4(+14, -2) -> C7(0, 16) crosses C5–C6 at x ≈ +6.22 (t ≈ 0.56 on C4-C7, t ≈ 0.78 on C5-C6).
    let pts: [(u64, f64, f64); 7] = [
        (1, -14.0, -2.0),
        (2, -7.2, -14.4),
        (3, 7.2, -14.4),
        (4, 14.0, -2.0),
        (5, 11.0, 8.0),
        (6, -11.0, 8.0),
        (7, 0.0, 16.0),
    ];
    for (id, x, y) in pts {
        g.atoms.push(SceneAtom::new(AtomId(id), "C", x, y));
    }
    let edges: [(u64, u64); 8] = [
        (1, 2),
        (2, 3),
        (3, 4),
        (4, 5),
        (5, 6),
        (6, 1),
        (1, 7),
        (4, 7),
    ];
    for (i, (a, b)) in edges.into_iter().enumerate() {
        g.bonds.push(SceneBond::new(
            BondId(i as u64 + 1),
            AtomId(a),
            AtomId(b),
            BondOrder::Single,
        ));
    }
    g
}

// ---------------------------------------------------------------------------
// Part 1: RED-13 chem-layout P1 & P2 Regression Tests
// ---------------------------------------------------------------------------

#[test]
fn red13_p1_5_ring_double_bond_with_center_offset_still_emits_cip_badge() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();
    let l = 14.4_f64;
    let mut g = SceneGraph::new(&style.id);
    for i in 0..6u64 {
        let a = FRAC_PI_3 * (i as f64);
        g.atoms
            .push(SceneAtom::new(AtomId(i + 1), "C", l * a.cos(), l * a.sin()));
    }
    for i in 0..6u64 {
        let mut b = SceneBond::new(
            BondId(i + 1),
            AtomId(i + 1),
            AtomId((i + 1) % 6 + 1),
            if i == 0 {
                BondOrder::Double
            } else {
                BondOrder::Single
            },
        );
        if i == 0 {
            b.double_bond_offset = DoubleBondOffset::Center;
            b.cip = Some("E".to_owned());
        }
        g.bonds.push(b);
    }

    let opts = LayoutOptions {
        show_cip_labels: true,
        ..LayoutOptions::default()
    };
    let d = compile_scene(&g, &style, &mut fonts, opts).expect("compile centered ring double bond");
    assert!(
        d.glyph_runs.iter().any(|r| r.text == "(E)" && r.italic),
        "ring double bond with DoubleBondOffset::Center must emit italic (E), got {:?}",
        d.glyph_runs.iter().map(|r| &r.text).collect::<Vec<_>>()
    );
    assert_eq!(d.count_bond_label_overlaps(), 0);
}

#[test]
fn red13_p1_6_overlays_do_not_double_render_and_noesy_arcs_have_real_dashes() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();
    let g = build_phenylacetaldehyde_fixture(&style.id);
    let mut d = compile_scene(&g, &style, &mut fonts, LayoutOptions::default()).expect("compile");

    // 1. 2D correlation arcs (COSY + NOESY): no group.line_indices alongside vector_path_indices,
    //    and NOESY shaft_lines have genuine dash gaps (total drawn length < 75% of curve length).
    let pairs = [
        (AtomId(2), AtomId(3), CorrelationOverlayKind::Cosy),
        (AtomId(2), AtomId(5), CorrelationOverlayKind::Noesy),
    ];
    let overlays = append_2d_correlation_arcs(&mut d, &g, &pairs, &style);
    assert_eq!(overlays.len(), 2);

    let noesy = &overlays[1];
    assert!(noesy.dashed && noesy.vector_path.dashed);
    let drawn_len: f64 = noesy
        .shaft_lines
        .iter()
        .map(|l| (f64::from(l.x2) - f64::from(l.x1)).hypot(f64::from(l.y2) - f64::from(l.y1)))
        .sum();
    // Measure gaps between disconnected dash segments in NOESY shaft_lines.
    let gap_count = noesy
        .shaft_lines
        .windows(2)
        .filter(|w| {
            let gap =
                (f64::from(w[1].x1) - f64::from(w[0].x2)).hypot(f64::from(w[1].y1) - f64::from(w[0].y2));
            gap >= 1.5
        })
        .count();
    assert!(
        gap_count >= 2 && drawn_len > 4.0,
        "NOESY shaft_lines must emit explicit >=1.5 pt dash gaps for PDF/Canvas2D (gaps={gap_count}, drawn={drawn_len:.2})"
    );
    for grp in d
        .semantic_groups
        .iter()
        .filter(|sg| sg.id.starts_with("nmr_overlay_"))
    {
        assert!(
            grp.line_indices.is_empty(),
            "nmr_overlay group {} must not populate line_indices alongside vector_path_indices",
            grp.id
        );
        assert_eq!(grp.vector_path_indices.len(), 1);
    }

    // 2. Repeated append_2d_correlation_arcs calls must emit strictly unique semantic group IDs (P2 #2).
    let _ = append_2d_correlation_arcs(&mut d, &g, &[(AtomId(4), AtomId(5), CorrelationOverlayKind::Hmbc)], &style);
    let ids: Vec<&str> = d.semantic_groups.iter().map(|sg| sg.id.as_str()).collect();
    let unique: BTreeSet<&str> = ids.iter().copied().collect();
    assert_eq!(
        ids.len(),
        unique.len(),
        "semantic group IDs must be unique across repeated overlay calls: {ids:?}"
    );

    // 3. Bracket overlay: vector_path only in group (no backdrop_line_indices duplication).
    assert!(append_bracket_overlay(
        &mut d,
        &g,
        &BracketOverlaySpec {
            atom_ids: vec![AtomId(1), AtomId(2), AtomId(3)],
            subscript: Some("n".to_owned()),
            superscript: None,
            color_hex: None,
            padding_pt: 4.5,
        },
        &style,
        &mut fonts,
    ));
    let br_grp = d
        .semantic_groups
        .iter()
        .find(|sg| sg.id.starts_with("bracket_"))
        .expect("bracket group");
    assert!(br_grp.backdrop_line_indices.is_empty());
    assert_eq!(br_grp.vector_path_indices.len(), 1);

    // 4. Dative overlay: vector_path only in group (no line_indices duplication).
    assert!(append_dative_bond_overlay(
        &mut d,
        &g,
        AtomId(1),
        AtomId(4),
        Some("#1d4ed8"),
        &style,
    ));
    let dat_grp = d
        .semantic_groups
        .iter()
        .find(|sg| sg.id.starts_with("dative_"))
        .expect("dative group");
    assert!(dat_grp.line_indices.is_empty());
    assert_eq!(dat_grp.vector_path_indices.len(), 1);
}

#[test]
fn red13_p1_7_correlation_arcs_on_heteroatoms_preserve_zero_overlaps() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();
    let mut g = SceneGraph::new(&style.id);
    // HO-C-C-NH2 chain with carbonyl O between them so arcs touch & pass near heteroatom labels.
    let mut o1 = SceneAtom::new(AtomId(1), "O", -21.6, 0.0);
    o1.implicit_h = 1;
    let c2 = SceneAtom::new(AtomId(2), "C", -7.2, 0.0);
    let c3 = SceneAtom::new(AtomId(3), "C", 7.2, 0.0);
    let mut n4 = SceneAtom::new(AtomId(4), "N", 21.6, 0.0);
    n4.implicit_h = 2;
    let o5 = SceneAtom::new(AtomId(5), "O", 0.0, -14.4);
    g.atoms.extend([o1, c2, c3, n4, o5]);
    g.bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(3), AtomId(3), AtomId(4), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(4), AtomId(2), AtomId(5), BondOrder::Double));

    let mut d = compile_scene(&g, &style, &mut fonts, LayoutOptions::default()).expect("compile");
    let pairs = [
        (AtomId(1), AtomId(4), CorrelationOverlayKind::Noesy),
        (AtomId(1), AtomId(5), CorrelationOverlayKind::Cosy),
        (AtomId(4), AtomId(5), CorrelationOverlayKind::Hmbc),
    ];
    let arcs = append_2d_correlation_arcs(&mut d, &g, &pairs, &style);
    assert_eq!(arcs.len(), 3);
    assert_eq!(
        d.count_bond_label_overlaps(),
        0,
        "2D correlation arcs involving heteroatoms must maintain 0 bond/label overlaps"
    );
}

#[test]
fn red13_p1_8_and_p2_1_2_5_badges_nan_brackets_nonfinite_arcs_and_shallow_dative() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();

    // 1. Dative bond & bracket onto labelled AtomBadges (`radius = 6.0`).
    let mut g = SceneGraph::new(&style.id);
    let mut donor = SceneAtom::new(AtomId(1), "N", 0.0, 0.0);
    donor.badge = Some(AtomBadge {
        radius_pt: 6.0,
        fill_hex: "#0f766e".to_owned(),
        stroke_hex: Some("#000000".to_owned()),
        label: Some("L".to_owned()),
        label_color_hex: Some("#ffffff".to_owned()),
    });
    let mut acc = SceneAtom::new(AtomId(2), "Pd", 28.0, 0.0);
    acc.badge = Some(AtomBadge {
        radius_pt: 6.0,
        fill_hex: "#1d4ed8".to_owned(),
        stroke_hex: Some("#000000".to_owned()),
        label: Some("M".to_owned()),
        label_color_hex: Some("#ffffff".to_owned()),
    });
    g.atoms.extend([donor, acc]);

    let mut d = compile_scene(&g, &style, &mut fonts, LayoutOptions::default()).expect("compile");
    let lines_before = d.lines.len();
    let polys_before = d.polygons.len();
    assert!(append_dative_bond_overlay(
        &mut d,
        &g,
        AtomId(1),
        AtomId(2),
        Some("#1d4ed8"),
        &style,
    ));
    // Every vertex of the dative shaft and arrowhead must lie strictly outside both r=6 badges.
    for l in &d.lines[lines_before..] {
        for (x, y) in [(l.x1, l.y1), (l.x2, l.y2)] {
            assert!(
                (f64::from(x) - 0.0).hypot(f64::from(y)) >= 6.0,
                "dative shaft entered donor badge: ({x}, {y})"
            );
            assert!(
                (f64::from(x) - 28.0).hypot(f64::from(y)) >= 6.0,
                "dative shaft entered acceptor badge: ({x}, {y})"
            );
        }
    }
    for poly in &d.polygons[polys_before..] {
        for pt in &poly.points {
            assert!(
                (f64::from(pt[0]) - 28.0).hypot(f64::from(pt[1])) >= 6.0,
                "dative arrowhead entered acceptor badge: {pt:?}"
            );
        }
    }

    // Bracket around a single badged atom with NaN padding_pt: must enclose badge, emit finite
    // coordinates, and keep left/right horizontal ticks strictly non-crossing.
    let bl_before = d.backdrop_lines.len();
    assert!(append_bracket_overlay(
        &mut d,
        &g,
        &BracketOverlaySpec {
            atom_ids: vec![AtomId(1)],
            subscript: None,
            superscript: None,
            color_hex: None,
            padding_pt: f64::NAN,
        },
        &style,
        &mut fonts,
    ));
    let new_bl = &d.backdrop_lines[bl_before..];
    assert_eq!(new_bl.len(), 6);
    assert!(
        new_bl
            .iter()
            .all(|l| l.x1.is_finite() && l.y1.is_finite() && l.x2.is_finite() && l.y2.is_finite()),
        "NaN padding_pt must not poison bracket coordinates"
    );
    let left_x = new_bl[1].x1;
    let right_x = new_bl[4].x1;
    assert!(
        left_x <= -6.0 && right_x >= 6.0,
        "bracket must expand outside badge r=6: left={left_x}, right={right_x}"
    );
    // Narrow single unbadged point bracket: left top tick must stop strictly left of right top tick.
    let mut g_narrow = SceneGraph::new(&style.id);
    g_narrow.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    let mut d_narrow = compile_scene(&g_narrow, &style, &mut fonts, LayoutOptions::default()).unwrap();
    assert!(append_bracket_overlay(
        &mut d_narrow,
        &g_narrow,
        &BracketOverlaySpec {
            atom_ids: vec![AtomId(1)],
            subscript: None,
            superscript: None,
            color_hex: None,
            padding_pt: 1.5,
        },
        &style,
        &mut fonts,
    ));
    let left_tick_end = d_narrow.backdrop_lines[0].x1;
    let right_tick_end = d_narrow.backdrop_lines[3].x1;
    assert!(
        left_tick_end < right_tick_end - 0.1,
        "narrow bracket ticks must not cross: left_tick_end={left_tick_end}, right_tick_end={right_tick_end}"
    );

    // Non-finite coordinates in compile_2d_correlation_arcs must be skipped without NaN output.
    let mut g_nan = SceneGraph::new(&style.id);
    g_nan.atoms.push(SceneAtom::new(AtomId(1), "C", f64::NAN, 0.0));
    g_nan.atoms.push(SceneAtom::new(AtomId(2), "C", 14.4, 0.0));
    assert!(
        compile_2d_correlation_arcs(&g_nan, &[(AtomId(1), AtomId(2), CorrelationOverlayKind::Cosy)], &style)
            .is_empty()
    );

    // P2 #5: Shallow diagonal dative bond onto wide label (`NH3`) must succeed with 0 overlaps.
    let mut g_diag = SceneGraph::new(&style.id);
    g_diag.atoms.push(SceneAtom::new(AtomId(1), "Pd", 0.0, 0.0));
    let mut wide_n = SceneAtom::new(AtomId(2), "N", 24.0, 6.0);
    wide_n.implicit_h = 3;
    g_diag.atoms.push(wide_n);
    let mut d_diag = compile_scene(&g_diag, &style, &mut fonts, LayoutOptions::default()).unwrap();
    assert!(append_dative_bond_overlay(
        &mut d_diag,
        &g_diag,
        AtomId(1),
        AtomId(2),
        Some("#1d4ed8"),
        &style,
    ));
    assert_eq!(d_diag.count_bond_label_overlaps(), 0);
}

// ---------------------------------------------------------------------------
// Part 2, Fix 1: Explicit Aldehyde `H` Rendering
// ---------------------------------------------------------------------------

#[test]
fn explicit_aldehyde_h_renders_on_phenylacetaldehyde_and_benzaldehyde_with_zero_overlaps() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();

    // 1. Pure-Rust fixtures (always run even without RDKit).
    for (name, scene, expected_min_lines) in [
        (
            "Phenylacetaldehyde (fixture)",
            build_phenylacetaldehyde_fixture(&style.id),
            14usize, // 9 benzene lines + 1 C-CH2 + 1 CH2-CHO + 2 C=O + 1 C-H = 14
        ),
        (
            "Benzaldehyde (fixture)",
            build_benzaldehyde_fixture(&style.id),
            13usize, // 9 benzene lines + 1 C-CHO + 2 C=O + 1 C-H = 13
        ),
    ] {
        let d = compile_scene(&scene, &style, &mut fonts, LayoutOptions::default())
            .unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(
            d.glyph_runs.iter().any(|r| r.text == "H"),
            "{name}: expected explicit aldehyde H glyph run, got {:?}",
            d.glyph_runs.iter().map(|r| &r.text).collect::<Vec<_>>()
        );
        assert!(
            d.lines.len() >= expected_min_lines,
            "{name}: expected explicit C-H bond line (>= {expected_min_lines} lines, got {})",
            d.lines.len()
        );
        assert_eq!(
            d.count_bond_label_overlaps(),
            0,
            "{name}: expected 0 bond/label and label/label overlaps"
        );
        assert_eq!(d.count_label_label_overlaps(MIN_LABEL_CLEARANCE_PT), 0);

        // Verify interactive mode also emits the explicit H with 0 overlaps.
        let fast = compile_scene_interactive(&scene, &style, &mut fonts, LayoutOptions::default())
            .unwrap();
        assert!(fast.glyph_runs.iter().any(|r| r.text == "H"));
        assert_eq!(fast.count_bond_label_overlaps(), 0);
    }

    // 2. RDKit CoordGen SMILES check for `O=CCc1ccccc1` and `O=Cc1ccccc1`.
    if let Ok(bridge) = RdkitBridge::discover() {
        for (name, smiles) in [
            ("Phenylacetaldehyde (RDKit)", "O=CCc1ccccc1"),
            ("Benzaldehyde (RDKit)", "O=Cc1ccccc1"),
        ] {
            let mol = bridge
                .from_smiles(smiles)
                .unwrap_or_else(|e| panic!("RDKit {name}: {e}"));
            let scene = scene_from_molecule_2d(&mol, &style);
            let d = compile_scene(&scene, &style, &mut fonts, LayoutOptions::default())
                .unwrap_or_else(|e| panic!("compile {name}: {e}"));
            let h_runs: Vec<_> = d.glyph_runs.iter().filter(|r| r.text == "H").collect();
            assert_eq!(
                h_runs.len(),
                1,
                "{name}: expected exactly 1 explicit aldehyde H glyph run, got {h_runs:?}"
            );
            assert_eq!(
                d.count_bond_label_overlaps(),
                0,
                "{name}: expected 0 overlaps with explicit aldehyde H"
            );
            assert_eq!(d.count_label_label_overlaps(MIN_LABEL_CLEARANCE_PT), 0);
        }

        // Negative controls: ketone, carboxylic acid, ester must NOT emit synthetic aldehyde H.
        for (name, smiles) in [
            ("Acetone", "CC(=O)C"),
            ("AceticAcid", "CC(=O)O"),
            ("MethylAcetate", "CC(=O)OC"),
        ] {
            let mol = bridge.from_smiles(smiles).unwrap();
            let scene = scene_from_molecule_2d(&mol, &style);
            let d = compile_scene(&scene, &style, &mut fonts, LayoutOptions::default()).unwrap();
            assert!(
                !d.glyph_runs.iter().any(|r| r.text == "H"),
                "{name} must not emit a standalone aldehyde H run: {:?}",
                d.glyph_runs.iter().map(|r| &r.text).collect::<Vec<_>>()
            );
        }
    }

    // Negative control: aldehyde carbon with an explicit H already drawn must not duplicate H.
    let mut with_explicit_h = build_benzaldehyde_fixture(&style.id);
    if let Some(c7) = with_explicit_h.atoms.iter_mut().find(|a| a.id == AtomId(7)) {
        c7.implicit_h = 0;
    }
    with_explicit_h.atoms.push(SceneAtom::new(
        AtomId(9),
        "H",
        2.5 * 14.4,
        -14.4 * (3.0_f64).sqrt() * 0.5,
    ));
    with_explicit_h
        .bonds
        .push(SceneBond::new(BondId(9), AtomId(7), AtomId(9), BondOrder::Single));
    let d_exp = compile_scene(&with_explicit_h, &style, &mut fonts, LayoutOptions::default()).unwrap();
    assert_eq!(
        d_exp.glyph_runs.iter().filter(|r| r.text == "H").count(),
        1,
        "must not emit a second H when an explicit H is already bonded"
    );
}

// ---------------------------------------------------------------------------
// Part 2, Fix 2: Label-to-Label Collision Detection & Avoidance (Paclitaxel OHO fix!)
// ---------------------------------------------------------------------------

#[test]
fn paclitaxel_eliminates_oho_collision_with_clean_label_spacing() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();

    // 1. Exact pre-baked showcase Paclitaxel coordinates (always runs deterministically).
    let pac = build_paclitaxel_fixture(&style.id);
    let d = compile_scene(&pac, &style, &mut fonts, LayoutOptions::default())
        .expect("compile Paclitaxel fixture");

    assert_eq!(
        d.count_bond_label_overlaps(),
        0,
        "Paclitaxel must have 0 bond/label and label/label overlaps"
    );
    assert_eq!(
        d.count_label_label_overlaps(MIN_LABEL_CLEARANCE_PT),
        0,
        "Paclitaxel must have 0 label-to-label collisions (< 1.5 pt)"
    );
    let min_gap = d
        .min_label_pair_clearance_pt()
        .expect("Paclitaxel has multiple heteroatom labels");
    assert!(
        min_gap >= MIN_LABEL_CLEARANCE_PT,
        "Paclitaxel minimum label-to-label spacing must be >= {MIN_LABEL_CLEARANCE_PT} pt, got {min_gap:.3} pt"
    );

    // Specifically verify C1-OH (AtomId 60) vs C2-benzoate O (AtomId 28) are cleanly separated
    // (C1-OH flips to RTL `HO` away from C2-O, giving > 5 pt clearance instead of `"OHO"`!).
    let lb_c1_oh = d
        .label_boxes
        .iter()
        .find(|lb| lb.atom_id == AtomId(60))
        .expect("C1-OH LabelBox");
    let lb_c2_o = d
        .label_boxes
        .iter()
        .find(|lb| lb.atom_id == AtomId(28))
        .expect("C2-O LabelBox");
    let c1_c2_gap = rect_distance(&lb_c1_oh.tight_ink.to_rect(), &lb_c2_o.tight_ink.to_rect());
    assert!(
        c1_c2_gap >= 5.0,
        "C1-OH and C2-benzoate O must be cleanly separated (flipped to HO), got gap {c1_c2_gap:.2} pt"
    );
    // Verify C1-OH flipped left (`min_x` extends well left of its oxygen anchor x = 25.24).
    assert!(
        lb_c1_oh.tight_ink.min_x < 19.0,
        "C1-OH should flip to RTL `HO` extending left of anchor x=25.24: {:?}",
        lb_c1_oh.tight_ink
    );

    // 2. Both Paclitaxel SMILES strings via RDKit CoordGen (including CIP labels & interactive mode).
    if let Ok(bridge) = RdkitBridge::discover() {
        for (name, smiles) in [
            (
                "Paclitaxel (showcase SMILES)",
                "CC(=O)O[C@H]1C(=O)[C@@]2(C)[C@@H](O)C[C@H]3OC[C@@]3(OC(C)=O)[C@H]2[C@H](OC(=O)c2ccccc2)[C@]2(O)C[C@H](OC(=O)[C@H](O)[C@@H](NC(=O)c3ccccc3)c3ccccc3)C(C)=C1C2(C)C",
            ),
            (
                "Paclitaxel (V7 canonical SMILES)",
                "CC1=C2[C@@]([C@]([C@H]([C@@H]3[C@]4([C@H](OC4)C[C@@H]([C@]3(C(=O)[C@@H]2OC(=O)C)C)O)OC(=O)C)OC(=O)c5ccccc5)(C[C@@H]1OC(=O)[C@H](O)[C@@H](NC(=O)c6ccccc6)c7ccccc7)O)(C)C",
            ),
        ] {
            let mol = bridge.from_smiles(smiles).expect("RDKit paclitaxel");
            let scene = scene_from_molecule_2d(&mol, &style);
            for (mode_name, opts, interactive) in [
                ("default", LayoutOptions::default(), false),
                (
                    "with_cip",
                    LayoutOptions {
                        show_cip_labels: true,
                        ..LayoutOptions::default()
                    },
                    false,
                ),
                ("interactive", LayoutOptions::default(), true),
            ] {
                let disp = if interactive {
                    compile_scene_interactive(&scene, &style, &mut fonts, opts).unwrap()
                } else {
                    compile_scene(&scene, &style, &mut fonts, opts).unwrap()
                };
                let gap = disp.min_label_pair_clearance_pt().unwrap_or(0.0);
                assert_eq!(
                    disp.count_bond_label_overlaps(),
                    0,
                    "{name} ({mode_name}): expected 0 overlaps (min_gap={gap:.3} pt)"
                );
                assert_eq!(
                    disp.count_label_label_overlaps(MIN_LABEL_CLEARANCE_PT),
                    0,
                    "{name} ({mode_name}): expected 0 label-to-label collisions (min_gap={gap:.3} pt)"
                );
                assert!(
                    gap >= MIN_LABEL_CLEARANCE_PT,
                    "{name} ({mode_name}): min label gap {gap:.3} pt < {MIN_LABEL_CLEARANCE_PT} pt"
                );
            }
        }
    }
}

#[test]
fn label_collision_detector_catches_tight_pairs_and_nudges_non_flippable_labels() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();

    // 1. Direct verification that `count_bond_label_overlaps` catches `< 1.5 pt` label-to-label pairs.
    let mut synthetic_display = DisplayScene {
        flags: 0,
        bounds: RectF::ZERO,
        backdrop_polygons: Vec::new(),
        backdrop_lines: Vec::new(),
        lines: Vec::new(),
        polygons: Vec::new(),
        glyph_runs: Vec::new(),
        glyph_outlines: Vec::new(),
        hit_entries: Vec::new(),
        label_boxes: vec![
            LabelBox {
                atom_id: AtomId(1),
                tight_ink: RectF::new(0.0, 0.0, 10.0, 7.0),
                margin_box: RectF::new(-1.6, -1.6, 11.6, 8.6),
            },
            LabelBox {
                atom_id: AtomId(2),
                tight_ink: RectF::new(10.8, 0.0, 17.8, 7.0), // 0.8 pt gap -> collides!
                margin_box: RectF::new(9.2, -1.6, 19.4, 8.6),
            },
        ],
        semantic_groups: Vec::new(),
        vector_paths: Vec::new(),
    };
    assert_eq!(synthetic_display.count_label_label_overlaps(1.5), 1);
    assert_eq!(synthetic_display.count_bond_label_overlaps(), 1);
    synthetic_display.label_boxes[1].tight_ink = RectF::new(11.6, 0.0, 18.6, 7.0); // 1.6 pt gap -> clean!
    assert_eq!(synthetic_display.count_label_label_overlaps(1.5), 0);
    assert_eq!(synthetic_display.count_bond_label_overlaps(), 0);

    // 2. Two non-flippable bare `O` labels placed only 7.5 pt apart (Stage B nudge resolution).
    let mut g = SceneGraph::new(&style.id);
    g.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 14.4));
    g.atoms.push(SceneAtom::new(AtomId(2), "O", 0.0, 0.0));
    g.atoms.push(SceneAtom::new(AtomId(3), "C", 7.5, 14.4));
    g.atoms.push(SceneAtom::new(AtomId(4), "O", 7.5, 0.0));
    g.bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Double));
    g.bonds
        .push(SceneBond::new(BondId(2), AtomId(3), AtomId(4), BondOrder::Double));

    let d = compile_scene(&g, &style, &mut fonts, LayoutOptions::default()).expect("compile crowded O pair");
    assert_eq!(d.count_bond_label_overlaps(), 0);
    assert_eq!(d.count_label_label_overlaps(MIN_LABEL_CLEARANCE_PT), 0);
    assert!(d.min_label_pair_clearance_pt().unwrap() >= MIN_LABEL_CLEARANCE_PT);
}

// ---------------------------------------------------------------------------
// Part 2, Fix 3: Bridged-Ring Bond-Crossing Halo Breaks
// ---------------------------------------------------------------------------

#[test]
fn bridged_ring_crossings_emit_clean_halo_gaps_while_benzene_remains_untouched() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();

    // 1. Crossed Norbornane fixture: C1–C7 and C4–C7 cross C5–C6 cleanly -> C5–C6 is split into
    //    3 segments with clean >= 2.0 * line_width halo gaps on each side of both crossings!
    let norb = build_crossed_norbornane_fixture(&style.id);
    let d_norb = compile_scene(&norb, &style, &mut fonts, LayoutOptions::default())
        .expect("compile crossed norbornane");
    assert_eq!(d_norb.count_bond_label_overlaps(), 0);
    assert!(
        d_norb.lines.len() >= 10,
        "norbornane (8 bonds with 2 crossings on C5-C6) must split under-bond into >= 10 line segments, got {}",
        d_norb.lines.len()
    );

    // Check that NO emitted segment of the horizontal C5–C6 edge (y = -8.0 in display coords)
    // passes within 1.1 pt of either crossing point (x = ±6.222, y = -8.0).
    let y_c5c6 = -8.0_f64;
    let c5c6_segs: Vec<_> = d_norb
        .lines
        .iter()
        .filter(|l| (f64::from(l.y1) - y_c5c6).abs() < 0.05 && (f64::from(l.y2) - y_c5c6).abs() < 0.05)
        .collect();
    assert_eq!(
        c5c6_segs.len(),
        3,
        "C5-C6 crossed twice must be split into 3 clean segments, got {c5c6_segs:?}"
    );
    let cross_x = 14.0 - 14.0 * (10.0 / 18.0); // 6.2222...
    for cx in [-cross_x, cross_x] {
        let cross_pt = Vec2::new(cx, y_c5c6);
        for seg in &c5c6_segs {
            let a = Vec2::new(f64::from(seg.x1), f64::from(seg.y1));
            let b = Vec2::new(f64::from(seg.x2), f64::from(seg.y2));
            let dist = point_segment_distance(cross_pt, a, b);
            assert!(
                dist >= 2.0 * style.geometry.plain_line_width_pt,
                "under-bond segment {seg:?} approaches crossing {cross_pt:?} too closely (dist={dist:.3} pt)"
            );
        }
    }

    // 2. Non-crossing Benzene: 6 outer ring edges + 3 mitered double-bond rails = exactly 9 lines,
    //    zero splits, completely untouched.
    let mut benz = SceneGraph::new(&style.id);
    let l = 14.4_f64;
    for i in 0..6u64 {
        let a = FRAC_PI_3 * (i as f64) + FRAC_PI_6;
        benz.atoms
            .push(SceneAtom::new(AtomId(i + 1), "C", l * a.cos(), l * a.sin()));
    }
    for i in 0..6u64 {
        benz.bonds.push(SceneBond::new(
            BondId(i + 1),
            AtomId(i + 1),
            AtomId((i + 1) % 6 + 1),
            if i % 2 == 0 {
                BondOrder::Double
            } else {
                BondOrder::Single
            },
        ));
    }
    let d_benz = compile_scene(&benz, &style, &mut fonts, LayoutOptions::default()).unwrap();
    assert_eq!(d_benz.lines.len(), 9, "non-crossing benzene must stay exactly 9 unbroken lines");

    // 3. Double bond crossing a single bond: both parallel rails of the double bond stay intact
    //    (never splitting each other!), and the crossed under-bond splits cleanly around the crossing.
    let mut xdbl = SceneGraph::new(&style.id);
    xdbl.atoms.push(SceneAtom::new(AtomId(1), "C", -10.0, -10.0));
    xdbl.atoms.push(SceneAtom::new(AtomId(2), "C", 10.0, 10.0));
    xdbl.atoms.push(SceneAtom::new(AtomId(3), "C", -10.0, 10.0));
    xdbl.atoms.push(SceneAtom::new(AtomId(4), "C", 10.0, -10.0));
    xdbl.bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Double));
    xdbl.bonds
        .push(SceneBond::new(BondId(2), AtomId(3), AtomId(4), BondOrder::Single));
    let d_xdbl = compile_scene(&xdbl, &style, &mut fonts, LayoutOptions::default()).unwrap();
    // 1 single bond + 2 double rails = 3 unsplit; with crossing halo, the under-bond splits
    // (either 2 + 2 = 4 lines if single is under, or 1 + 4 = 5 lines if double is under).
    assert!(
        d_xdbl.lines.len() == 4 || d_xdbl.lines.len() == 5,
        "double-crossing-single should split only the under-bond, got {} lines",
        d_xdbl.lines.len()
    );

    // 4. RDKit bridged polycycles (`norbornane`, `adamantane`, `cubane`, `paclitaxel`):
    //    whenever RDKit produces interior 2D crossings between non-adjacent bonds, verify ZERO
    //    interior line-line crossings remain in emitted DisplayLines!
    if let Ok(bridge) = RdkitBridge::discover() {
        for (name, smiles, expect_crossings) in [
            ("Norbornane (RDKit)", "C1CC2CCC1C2", false),
            ("Adamantane (RDKit)", "C1C2CC3CC1CC(C2)C3", true),
            ("Cubane (RDKit)", "C12C3C4C1C5C2C3C45", true),
            (
                "Paclitaxel (RDKit)",
                "CC(=O)O[C@H]1C(=O)[C@@]2(C)[C@@H](O)C[C@H]3OC[C@@]3(OC(C)=O)[C@H]2[C@H](OC(=O)c2ccccc2)[C@]2(O)C[C@H](OC(=O)[C@H](O)[C@@H](NC(=O)c3ccccc3)c3ccccc3)C(C)=C1C2(C)C",
                false,
            ),
        ] {
            let mol = bridge.from_smiles(smiles).unwrap();
            let scene = scene_from_molecule_2d(&mol, &style);
            let disp = compile_scene(&scene, &style, &mut fonts, LayoutOptions::default()).unwrap();
            assert_eq!(disp.count_bond_label_overlaps(), 0, "{name}");

            // Count interior crossings in the input graph (`0.12 < t < 0.88`).
            let mut graph_crossings = 0usize;
            for (i, ba) in scene.bonds.iter().enumerate() {
                let a0 = scene.atom(ba.begin).unwrap().position;
                let a1 = scene.atom(ba.end).unwrap().position;
                let p0 = Vec2::new(a0.x, -a0.y);
                let p1 = Vec2::new(a1.x, -a1.y);
                for bb in &scene.bonds[(i + 1)..] {
                    if ba.begin == bb.begin
                        || ba.begin == bb.end
                        || ba.end == bb.begin
                        || ba.end == bb.end
                    {
                        continue;
                    }
                    let b0 = scene.atom(bb.begin).unwrap().position;
                    let b1 = scene.atom(bb.end).unwrap().position;
                    let q0 = Vec2::new(b0.x, -b0.y);
                    let q1 = Vec2::new(b1.x, -b1.y);
                    if let Some((ta, tb)) = segment_intersection(p0, p1, q0, q1)
                        && ta > 0.12
                        && ta < 0.88
                        && tb > 0.12
                        && tb < 0.88
                    {
                        graph_crossings += 1;
                    }
                }
            }

            // Verify zero interior line-line crossings remain in emitted DisplayLines!
            let mut rendered_crossings = 0usize;
            for (i, la) in disp.lines.iter().enumerate() {
                let p0 = Vec2::new(f64::from(la.x1), f64::from(la.y1));
                let p1 = Vec2::new(f64::from(la.x2), f64::from(la.y2));
                if p1.sub(p0).length() < 3.5 {
                    continue; // ignore tiny hashed-wedge ticks
                }
                for lb in &disp.lines[(i + 1)..] {
                    let q0 = Vec2::new(f64::from(lb.x1), f64::from(lb.y1));
                    let q1 = Vec2::new(f64::from(lb.x2), f64::from(lb.y2));
                    if q1.sub(q0).length() < 3.5 {
                        continue;
                    }
                    if let Some((ta, tb)) = segment_intersection(p0, p1, q0, q1)
                        && ta > 0.08
                        && ta < 0.92
                        && tb > 0.08
                        && tb < 0.92
                    {
                        rendered_crossings += 1;
                    }
                }
            }
            assert_eq!(
                rendered_crossings, 0,
                "{name}: expected 0 remaining interior line crossings after halo breaks (graph had {graph_crossings})"
            );
            if expect_crossings {
                assert!(
                    graph_crossings > 0,
                    "{name}: expected RDKit bridged polycycle to have interior crossings"
                );
            }
        }
    }

    // Sanity check unused import silence for PI if needed.
    let _ = PI;
}

// ---------------------------------------------------------------------------
// Part 3: VFY-05 Surgical P1 & P2 Regression Tests
// ---------------------------------------------------------------------------

fn count_interior_line_crossings(disp: &DisplayScene) -> usize {
    let mut crossings = 0usize;
    for (i, la) in disp.lines.iter().enumerate() {
        let p0 = Vec2::new(f64::from(la.x1), f64::from(la.y1));
        let p1 = Vec2::new(f64::from(la.x2), f64::from(la.y2));
        if p1.sub(p0).length() < 1.0 {
            continue;
        }
        for lb in &disp.lines[(i + 1)..] {
            let q0 = Vec2::new(f64::from(lb.x1), f64::from(lb.y1));
            let q1 = Vec2::new(f64::from(lb.x2), f64::from(lb.y2));
            if q1.sub(q0).length() < 1.0 {
                continue;
            }
            if let Some((ta, tb)) = segment_intersection(p0, p1, q0, q1)
                && ta > 0.05
                && ta < 0.95
                && tb > 0.05
                && tb < 0.95
            {
                crossings += 1;
            }
        }
    }
    crossings
}

#[test]
fn vfy05_p1_3_aldehyde_h_blocks_bond_piercing_and_congested_peri_dicarbaldehyde() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();

    // 1. RDKit 1,8-naphthalenedicarbaldehyde (`O=Cc1cccc2cccc(C=O)c12`):
    //    must maintain 0 bond/label overlaps and 0 interior bond-piercing crossings in both modes.
    if let Ok(bridge) = RdkitBridge::discover() {
        let mol = bridge
            .from_smiles("O=Cc1cccc2cccc(C=O)c12")
            .expect("RDKit 1,8-naphthalenedicarbaldehyde");
        let scene = scene_from_molecule_2d(&mol, &style);
        for (mode, interactive) in [("default", false), ("interactive", true)] {
            let d = if interactive {
                compile_scene_interactive(&scene, &style, &mut fonts, LayoutOptions::default())
                    .unwrap()
            } else {
                compile_scene(&scene, &style, &mut fonts, LayoutOptions::default()).unwrap()
            };
            assert_eq!(
                d.count_bond_label_overlaps(),
                0,
                "1,8-naphthalenedicarbaldehyde ({mode}) must have 0 bond/label overlaps"
            );
            assert_eq!(
                d.count_label_label_overlaps(MIN_LABEL_CLEARANCE_PT),
                0,
                "1,8-naphthalenedicarbaldehyde ({mode}) must have 0 label-to-label collisions"
            );
            assert_eq!(
                count_interior_line_crossings(&d),
                0,
                "1,8-naphthalenedicarbaldehyde ({mode}) must have 0 bond-piercing crossings"
            );
        }
    }

    // 2. Pure-Rust congested peri-1,8-naphthalenedicarbaldehyde where BOTH aldehyde C-H bisectors
    //    point directly into the narrow peri bay between C1 and C8.
    let l = 14.4_f64;
    let dx = l * (3.0_f64).sqrt() * 0.5;
    let mut peri = SceneGraph::new(&style.id);
    let coords: [(u64, f64, f64); 10] = [
        (1, 0.0, 0.5 * l),
        (2, 0.0, -0.5 * l),
        (3, -dx, -l),
        (4, -2.0 * dx, -0.5 * l),
        (5, -2.0 * dx, 0.5 * l),
        (6, -dx, l), // C1 (peri left)
        (7, dx, -l),
        (8, 2.0 * dx, -0.5 * l),
        (9, 2.0 * dx, 0.5 * l),
        (10, dx, l), // C8 (peri right)
    ];
    for (id, x, y) in coords {
        peri.atoms.push(SceneAtom::new(AtomId(id), "C", x, y));
    }
    let ring_edges: [(u64, u64, BondOrder); 11] = [
        (1, 2, BondOrder::Double),
        (2, 3, BondOrder::Single),
        (3, 4, BondOrder::Double),
        (4, 5, BondOrder::Single),
        (5, 6, BondOrder::Double),
        (6, 1, BondOrder::Single),
        (2, 7, BondOrder::Single),
        (7, 8, BondOrder::Double),
        (8, 9, BondOrder::Single),
        (9, 10, BondOrder::Double),
        (10, 1, BondOrder::Single),
    ];
    for (idx, (a, b, ord)) in ring_edges.into_iter().enumerate() {
        peri.bonds
            .push(SceneBond::new(BondId(idx as u64 + 1), AtomId(a), AtomId(b), ord));
    }
    // Two peri formyl groups: C=O pointing outward so both C-H bisectors point inward at each other.
    let mut c11 = SceneAtom::new(AtomId(11), "C", -dx, 2.0 * l);
    c11.implicit_h = 1;
    let o12 = SceneAtom::new(AtomId(12), "O", -2.0 * dx, 2.5 * l);
    let mut c13 = SceneAtom::new(AtomId(13), "C", dx, 2.0 * l);
    c13.implicit_h = 1;
    let o14 = SceneAtom::new(AtomId(14), "O", 2.0 * dx, 2.5 * l);
    peri.atoms.extend([c11, o12, c13, o14]);
    peri.bonds
        .push(SceneBond::new(BondId(12), AtomId(6), AtomId(11), BondOrder::Single));
    peri.bonds
        .push(SceneBond::new(BondId(13), AtomId(11), AtomId(12), BondOrder::Double));
    peri.bonds
        .push(SceneBond::new(BondId(14), AtomId(10), AtomId(13), BondOrder::Single));
    peri.bonds
        .push(SceneBond::new(BondId(15), AtomId(13), AtomId(14), BondOrder::Double));

    let d_peri = compile_scene(&peri, &style, &mut fonts, LayoutOptions::default()).unwrap();
    assert_eq!(
        d_peri.count_bond_label_overlaps(),
        0,
        "synthetic peri-1,8-naphthalenedicarbaldehyde must have 0 overlaps"
    );
    assert_eq!(
        count_interior_line_crossings(&d_peri),
        0,
        "synthetic peri-1,8-naphthalenedicarbaldehyde must have 0 bond-piercing crossings"
    );

    // 3. Benzaldehyde with a closely placed adjacent substituent bond crossing directly across the
    //    canonical 120 deg C-H bisector: C-H must either cleanly deflect without piercing OR skip.
    let mut benz_sub = build_benzaldehyde_fixture(&style.id);
    // In build_benzaldehyde_fixture: C7 is at (2*l, 0), O8 is at (2.5*l, +0.866*l) (model y-up),
    // so the outward C-H bisector points along (+0.5, -0.866) (model y-up) from (2*l, 0) toward
    // ~(2.45*l, -0.78*l). Place an ortho substituent bond directly across that shaft!
    let c_ortho_a = SceneAtom::new(AtomId(20), "C", 1.85 * l, -0.45 * l);
    let c_ortho_b = SceneAtom::new(AtomId(21), "C", 2.75 * l, -0.45 * l);
    benz_sub.atoms.extend([c_ortho_a, c_ortho_b]);
    benz_sub.bonds.push(SceneBond::new(
        BondId(20),
        AtomId(20),
        AtomId(21),
        BondOrder::Single,
    ));
    let d_sub = compile_scene(&benz_sub, &style, &mut fonts, LayoutOptions::default()).unwrap();
    assert_eq!(
        d_sub.count_bond_label_overlaps(),
        0,
        "benzaldehyde with adjacent blocking bond must have 0 overlaps"
    );
    assert_eq!(
        count_interior_line_crossings(&d_sub),
        0,
        "synthetic aldehyde C-H must NEVER pierce an adjacent substituent bond"
    );

    // 4. Impossibly congested cage around benzaldehyde C7 (blocking bond + wedge + badge covering
    //    every probe angle): must gracefully skip emitting synthetic H rather than colliding!
    let mut caged = benz_sub;
    let c_w0 = SceneAtom::new(AtomId(22), "C", 1.65 * l, -0.90 * l);
    let c_w1 = SceneAtom::new(AtomId(23), "C", 2.95 * l, -0.90 * l);
    let mut b_wedge = SceneBond::new(BondId(21), AtomId(22), AtomId(23), BondOrder::Single);
    b_wedge.stereo = BondStereo::SolidWedge;
    let mut badge_atom = SceneAtom::new(AtomId(24), "C", 2.55 * l, -0.15 * l);
    badge_atom.badge = Some(AtomBadge {
        radius_pt: 4.5,
        fill_hex: "#0f766e".to_owned(),
        stroke_hex: None,
        label: Some("R".to_owned()),
        label_color_hex: Some("#ffffff".to_owned()),
    });
    caged.atoms.extend([c_w0, c_w1, badge_atom]);
    caged.bonds.push(b_wedge);
    let d_caged = compile_scene(&caged, &style, &mut fonts, LayoutOptions::default()).unwrap();
    assert_eq!(
        d_caged.count_bond_label_overlaps(),
        0,
        "impossibly congested aldehyde must skip synthetic H rather than causing overlaps"
    );
    assert_eq!(
        count_interior_line_crossings(&d_caged),
        0,
        "impossibly congested aldehyde must have 0 bond-piercing crossings"
    );
    // Verify no emitted line pierces the non-incident solid wedge polygon either.
    assert_eq!(d_caged.polygons.len(), 1);
    let wedge_pts: Vec<Vec2> = d_caged.polygons[0]
        .points
        .iter()
        .map(|p| Vec2::new(f64::from(p[0]), f64::from(p[1])))
        .collect();
    for line in &d_caged.lines {
        let a = Vec2::new(f64::from(line.x1), f64::from(line.y1));
        let b = Vec2::new(f64::from(line.x2), f64::from(line.y2));
        assert!(
            segment_distance_to_polygon(a, b, &wedge_pts) > 0.05,
            "line {line:?} pierced solid wedge polygon"
        );
    }
}

#[test]
fn vfy05_p1_4_clean_labels_1_8pt_apart_are_not_pushed_onto_non_incident_bonds() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();

    // Measure exact ACS tight-ink metrics for lone `O` and LTR `OH` / RTL `HO` anchored at (0, 0).
    let measure_atom = |el: &str, imp_h: u8, bond_right: bool, fonts: &mut FontRegistry| -> RectF {
        let mut g = SceneGraph::new(&style.id);
        let mut a = SceneAtom::new(AtomId(1), el, 0.0, 0.0);
        a.implicit_h = imp_h;
        let c = SceneAtom::new(
            AtomId(2),
            "C",
            if bond_right { 14.4 } else { 0.0 },
            if bond_right { 0.0 } else { 14.4 },
        );
        g.atoms.extend([a, c]);
        g.bonds
            .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));
        let d = compile_scene(&g, &style, fonts, LayoutOptions::default()).unwrap();
        d.label_boxes
            .iter()
            .find(|lb| lb.atom_id == AtomId(1))
            .unwrap()
            .tight_ink
    };
    let o_box = measure_atom("O", 0, false, &mut fonts);
    let oh_ltr = measure_atom("O", 1, false, &mut fonts);
    let ho_rtl = measure_atom("O", 1, true, &mut fonts);
    let o_w = f64::from(o_box.width());
    let dbl_sep = style.geometry.fixed_bond_length_pt * (style.geometry.double_bond_spacing_pct / 100.0);

    // 1. Two clean non-flippable `O` labels placed exactly 1.8 pt apart (inside [1.5, 2.2) pt),
    //    flanked closely by non-incident single bonds: Stage B must NOT nudge them at all.
    let o2_x = o_w + 1.8;
    let mut g_pair = SceneGraph::new(&style.id);
    g_pair.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 14.4));
    g_pair.atoms.push(SceneAtom::new(AtomId(2), "O", 0.0, 0.0));
    g_pair.atoms.push(SceneAtom::new(AtomId(3), "C", o2_x, 14.4));
    g_pair.atoms.push(SceneAtom::new(AtomId(4), "O", o2_x, 0.0));
    // Non-incident vertical bonds 1.1 pt outside each O's tight box.
    let left_bond_x = f64::from(o_box.min_x) - 1.1;
    let right_bond_x = o2_x + f64::from(o_box.max_x) + 1.1;
    g_pair.atoms.push(SceneAtom::new(AtomId(5), "C", left_bond_x, -10.0));
    g_pair.atoms.push(SceneAtom::new(AtomId(6), "C", left_bond_x, 10.0));
    g_pair.atoms.push(SceneAtom::new(AtomId(7), "C", right_bond_x, -10.0));
    g_pair.atoms.push(SceneAtom::new(AtomId(8), "C", right_bond_x, 10.0));
    g_pair.bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Double));
    g_pair.bonds
        .push(SceneBond::new(BondId(2), AtomId(3), AtomId(4), BondOrder::Double));
    g_pair.bonds
        .push(SceneBond::new(BondId(3), AtomId(5), AtomId(6), BondOrder::Single));
    g_pair.bonds
        .push(SceneBond::new(BondId(4), AtomId(7), AtomId(8), BondOrder::Single));

    let d_pair = compile_scene(&g_pair, &style, &mut fonts, LayoutOptions::default()).unwrap();
    assert_eq!(d_pair.count_bond_label_overlaps(), 0);
    let lb2 = d_pair.label_boxes.iter().find(|lb| lb.atom_id == AtomId(2)).unwrap();
    let lb4 = d_pair.label_boxes.iter().find(|lb| lb.atom_id == AtomId(4)).unwrap();
    let c2 = lb2.tight_ink.to_rect().center();
    let c4 = lb4.tight_ink.to_rect().center();
    assert!(
        c2.x.abs() < 0.05 && c2.y.abs() < 0.05 && (c4.x - o2_x).abs() < 0.05 && c4.y.abs() < 0.05,
        "clean 1.8 pt label pair must NOT be nudged onto neighboring bonds: c2={c2:?}, c4={c4:?}"
    );

    // Helper: flippable LTR `OH` at (0, 0) + `O` to its right with exact 1.8 pt initial gap,
    // plus a custom obstacle positioned strictly in the left zone where flipped `HO` would land.
    let oh_o_x = f64::from(oh_ltr.max_x) + 1.8 - f64::from(o_box.min_x);
    let ho_h_center_x = f64::from(ho_rtl.min_x) + 2.0; // strictly inside flipped `HO`, far left of `OH`
    let build_oh_o_base = || {
        let mut g = SceneGraph::new(&style.id);
        g.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 14.4));
        let mut oh = SceneAtom::new(AtomId(2), "O", 0.0, 0.0);
        oh.implicit_h = 1;
        g.atoms.push(oh);
        g.atoms.push(SceneAtom::new(AtomId(3), "C", oh_o_x, 14.4));
        g.atoms.push(SceneAtom::new(AtomId(4), "O", oh_o_x, 0.0));
        g.bonds
            .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));
        g.bonds
            .push(SceneBond::new(BondId(2), AtomId(3), AtomId(4), BondOrder::Double));
        g
    };

    // 2. Non-incident DOUBLE-BOND offset rail (`dbl_sep`) placed right through flipped `HO` zone
    //    while its centerline stays clear: `OH` must NOT flip onto the double-bond rail!
    let mut g_dbl = build_oh_o_base();
    let dbl_center_x = ho_h_center_x - dbl_sep * 0.5; // right rail lands directly on `ho_h_center_x`
    g_dbl.atoms.push(SceneAtom::new(AtomId(5), "C", dbl_center_x, -10.0));
    g_dbl.atoms.push(SceneAtom::new(AtomId(6), "C", dbl_center_x, 10.0));
    g_dbl.bonds
        .push(SceneBond::new(BondId(3), AtomId(5), AtomId(6), BondOrder::Double));
    let d_dbl = compile_scene(&g_dbl, &style, &mut fonts, LayoutOptions::default()).unwrap();
    assert_eq!(d_dbl.count_bond_label_overlaps(), 0);
    let lb_oh_dbl = d_dbl.label_boxes.iter().find(|lb| lb.atom_id == AtomId(2)).unwrap();
    assert!(
        lb_oh_dbl.tight_ink.min_x > f64::from(o_box.min_x) as f32 - 0.5,
        "1.8 pt OH must NOT flip onto non-incident double-bond rail: {:?}",
        lb_oh_dbl.tight_ink
    );

    // 3. Non-incident SolidWedge placed in the flipped `HO` zone (using `bold_w * 0.5` taper):
    //    `OH` must NOT flip onto the wedge!
    let mut g_wedge = build_oh_o_base();
    g_wedge.atoms.push(SceneAtom::new(AtomId(5), "C", ho_h_center_x - 1.2, -10.0));
    g_wedge.atoms.push(SceneAtom::new(AtomId(6), "C", ho_h_center_x - 1.2, 10.0));
    let mut wb = SceneBond::new(BondId(3), AtomId(5), AtomId(6), BondOrder::Single);
    wb.stereo = BondStereo::SolidWedge;
    g_wedge.bonds.push(wb);
    let d_wedge = compile_scene(&g_wedge, &style, &mut fonts, LayoutOptions::default()).unwrap();
    assert_eq!(d_wedge.count_bond_label_overlaps(), 0);
    let lb_oh_wedge = d_wedge.label_boxes.iter().find(|lb| lb.atom_id == AtomId(2)).unwrap();
    assert!(
        lb_oh_wedge.tight_ink.min_x > f64::from(o_box.min_x) as f32 - 0.5,
        "1.8 pt OH must NOT flip onto non-incident solid wedge: {:?}",
        lb_oh_wedge.tight_ink
    );

    // 4. Non-incident RingCrossingBond passing through the flipped `HO` zone:
    //    `OH` must NOT flip onto the ring-crossing bond!
    let mut g_rcb = build_oh_o_base();
    let rx = ho_h_center_x - 12.0;
    g_rcb.atoms.push(SceneAtom::new(AtomId(10), "C", rx - 8.0, -7.0));
    g_rcb.atoms.push(SceneAtom::new(AtomId(11), "C", rx + 8.0, -7.0));
    g_rcb.atoms.push(SceneAtom::new(AtomId(12), "C", rx + 8.0, 7.0));
    g_rcb.atoms.push(SceneAtom::new(AtomId(13), "C", rx - 8.0, 7.0));
    g_rcb.atoms.push(SceneAtom::new(AtomId(14), "C", ho_h_center_x + 1.0, 0.0));
    g_rcb.ring_crossing_bonds.push(RingCrossingBond {
        id: BondId(10),
        ring_atom_ids: vec![AtomId(10), AtomId(11), AtomId(12), AtomId(13)],
        external_atom: AtomId(14),
        order: BondOrder::Single,
        color: None,
    });
    let d_rcb = compile_scene(&g_rcb, &style, &mut fonts, LayoutOptions::default()).unwrap();
    assert_eq!(d_rcb.count_bond_label_overlaps(), 0);
    let lb_oh_rcb = d_rcb.label_boxes.iter().find(|lb| lb.atom_id == AtomId(2)).unwrap();
    assert!(
        lb_oh_rcb.tight_ink.min_x > f64::from(o_box.min_x) as f32 - 0.5,
        "1.8 pt OH must NOT flip onto non-incident ring-crossing bond: {:?}",
        lb_oh_rcb.tight_ink
    );
}

#[test]
fn vfy05_p1_5_bounded_stage_b_nudge_preserves_symmetric_carbonyl_rails_and_atom_pos() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();
    let dbl_sep =
        style.geometry.fixed_bond_length_pt * (style.geometry.double_bond_spacing_pct / 100.0);
    let half_sep = dbl_sep * 0.5;

    // 1. Crowded vertical carbonyl `C1=(0, 14.4) = O2=(0, 0)` right next to a second `O` across
    //    tight spacings (including asymmetric crowding with a third blocking label on the right!).
    for (case_name, o4_x, add_blocker) in [
        ("crowded 5.0 pt pair", 5.0_f64, false),
        ("crowded 3.5 pt pair with right blocker", 3.5_f64, true),
    ] {
        let mut g = SceneGraph::new(&style.id);
        g.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 14.4));
        g.atoms.push(SceneAtom::new(AtomId(2), "O", 0.0, 0.0));
        g.atoms.push(SceneAtom::new(AtomId(3), "C", o4_x, 14.4));
        g.atoms.push(SceneAtom::new(AtomId(4), "O", o4_x, 0.0));
        g.bonds
            .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Double));
        g.bonds
            .push(SceneBond::new(BondId(2), AtomId(3), AtomId(4), BondOrder::Double));
        if add_blocker {
            g.atoms.push(SceneAtom::new(AtomId(5), "C", o4_x + 8.5, 14.4));
            g.atoms.push(SceneAtom::new(AtomId(6), "O", o4_x + 8.5, 0.0));
            g.bonds
                .push(SceneBond::new(BondId(3), AtomId(5), AtomId(6), BondOrder::Double));
        }

        let d = compile_scene(&g, &style, &mut fonts, LayoutOptions::default()).unwrap();
        assert_eq!(
            d.count_bond_label_overlaps(),
            0,
            "{case_name}: expected 0 overlaps"
        );
        assert_eq!(
            d.count_label_label_overlaps(MIN_LABEL_CLEARANCE_PT),
            0,
            "{case_name}: expected 0 label-to-label collisions"
        );

        let lb_o2 = d
            .label_boxes
            .iter()
            .find(|lb| lb.atom_id == AtomId(2))
            .expect("O2 LabelBox");
        let mbox = lb_o2.margin_box.to_rect();
        assert!(
            mbox.contains(Vec2::new(0.0, 0.0)),
            "{case_name}: O2 atom_pos (0, 0) must stay inside margin_box {mbox:?}"
        );
        assert!(
            mbox.contains(Vec2::new(-half_sep, 0.0)) && mbox.contains(Vec2::new(half_sep, 0.0)),
            "{case_name}: both C=O rail anchors (±{half_sep:.3}, 0) must stay inside O2 margin_box {mbox:?}"
        );

        // Extract both vertical rails of C1=O2 (`x` near ±half_sep).
        let rails: Vec<_> = d
            .lines
            .iter()
            .filter(|l| {
                let x = f64::from(l.x1);
                (f64::from(l.x2) - x).abs() < 0.02
                    && ((x + half_sep).abs() < 0.05 || (x - half_sep).abs() < 0.05)
            })
            .collect();
        assert_eq!(
            rails.len(),
            2,
            "{case_name}: expected 2 symmetric C1=O2 rails, got {rails:?}"
        );
        let y_top_0 = f64::from(rails[0].y1.min(rails[0].y2));
        let y_bot_0 = f64::from(rails[0].y1.max(rails[0].y2));
        let y_top_1 = f64::from(rails[1].y1.min(rails[1].y2));
        let y_bot_1 = f64::from(rails[1].y1.max(rails[1].y2));
        assert!(
            (y_top_0 - y_top_1).abs() < 0.05 && (y_bot_0 - y_bot_1).abs() < 0.05,
            "{case_name}: C=O rails must stay symmetric: rail0=[{y_top_0:.2}, {y_bot_0:.2}], rail1=[{y_top_1:.2}, {y_bot_1:.2}]"
        );
        assert!(
            (y_bot_0 - mbox.min_y).abs() < 0.10,
            "{case_name}: both C=O rails must trim cleanly at O2 margin_box.min_y ({:.2}), got {y_bot_0:.2}",
            mbox.min_y
        );
    }

    // 2. Degenerate near-coincident O pair (`0.2 pt` apart): total Stage B nudge must STILL stay
    //    strictly capped so neither label detaches from its `atom_pos` or lets a C=O rail shoot past.
    let mut g_extreme = SceneGraph::new(&style.id);
    g_extreme.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 14.4));
    g_extreme.atoms.push(SceneAtom::new(AtomId(2), "O", 0.0, 0.0));
    g_extreme.atoms.push(SceneAtom::new(AtomId(3), "C", 0.2, -14.4));
    g_extreme.atoms.push(SceneAtom::new(AtomId(4), "O", 0.2, 0.0));
    g_extreme
        .bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Double));
    g_extreme
        .bonds
        .push(SceneBond::new(BondId(2), AtomId(3), AtomId(4), BondOrder::Double));
    let d_ext = compile_scene(&g_extreme, &style, &mut fonts, LayoutOptions::default()).unwrap();
    for (aid, ax) in [(AtomId(2), 0.0_f64), (AtomId(4), 0.2_f64)] {
        let lb = d_ext.label_boxes.iter().find(|lb| lb.atom_id == aid).unwrap();
        let mbox = lb.margin_box.to_rect();
        assert!(
            mbox.contains(Vec2::new(ax, 0.0)),
            "extreme overlap must keep {aid:?} atom_pos inside margin_box {mbox:?}"
        );
        assert!(
            mbox.contains(Vec2::new(ax - half_sep, 0.0))
                && mbox.contains(Vec2::new(ax + half_sep, 0.0)),
            "extreme overlap must keep {aid:?} C=O rail anchors inside margin_box {mbox:?}"
        );
    }

    // 3. Paclitaxel invariant check: 0 overlaps, >= 5 pt C1-HO / C2-O clearance, AND every
    //    heteroatom label's `atom_pos` remains strictly inside its `margin_box`.
    let pac = build_paclitaxel_fixture(&style.id);
    let d_pac = compile_scene(&pac, &style, &mut fonts, LayoutOptions::default()).unwrap();
    assert_eq!(d_pac.count_bond_label_overlaps(), 0);
    let lb_c1 = d_pac.label_boxes.iter().find(|lb| lb.atom_id == AtomId(60)).unwrap();
    let lb_c2 = d_pac.label_boxes.iter().find(|lb| lb.atom_id == AtomId(28)).unwrap();
    assert!(
        rect_distance(&lb_c1.tight_ink.to_rect(), &lb_c2.tight_ink.to_rect()) >= 5.0,
        "Paclitaxel C1-HO / C2-O clearance must remain >= 5.0 pt"
    );
    for lb in &d_pac.label_boxes {
        let atom = pac.atom(lb.atom_id).expect("paclitaxel atom");
        let p = Vec2::new(atom.position.x, -atom.position.y);
        assert!(
            lb.margin_box.to_rect().contains(p),
            "Paclitaxel {:?} atom_pos {p:?} fell outside margin_box {:?}",
            lb.atom_id,
            lb.margin_box
        );
    }
}

#[test]
fn vfy05_p2_parenthesized_labels_never_reverse_in_rtl_or_stage_a() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();

    // 1. Direct formula inverter check.
    for formula in ["N(Me)2", "C(CH3)3", "P(Ph)3", "CH(CH3)2"] {
        assert_eq!(
            invert_formula_rtl(formula),
            formula,
            "{formula} must never reverse parentheses in invert_formula_rtl"
        );
    }

    // 2. Left-attached `N(Me)2` (bond to the right -> initial RTL) via both `label_override` and
    //    collapsed `SuperatomGroup`, PLUS a colliding `C(CH3)3` / `N(Me)2` pair triggering Stage A.
    let mut g = SceneGraph::new(&style.id);
    // Fragment A: RTL-attached label_override "N(Me)2" (bond approaches from right).
    let mut a1 = SceneAtom::new(AtomId(1), "N", 0.0, 0.0);
    a1.label_override = Some("N(Me)2".to_owned());
    let a2 = SceneAtom::new(AtomId(2), "C", 14.4, 0.0);
    // Fragment B: RTL-attached collapsed superatom "N(Me)2" with auto_rtl = true.
    let a3 = SceneAtom::new(AtomId(3), "*", 0.0, 28.0);
    let a4 = SceneAtom::new(AtomId(4), "C", 14.4, 28.0);
    // Fragment C: Colliding LTR "N(Me)2" next to "O" and "C(CH3)3" to exercise Stage A.
    let mut a5 = SceneAtom::new(AtomId(5), "N", 60.0, 0.0);
    a5.label_override = Some("N(Me)2".to_owned());
    let a6 = SceneAtom::new(AtomId(6), "C", 45.6, 0.0);
    let a7 = SceneAtom::new(AtomId(7), "O", 72.0, 0.0);
    let a8 = SceneAtom::new(AtomId(8), "C", 72.0, 14.4);
    let mut a9 = SceneAtom::new(AtomId(9), "C", 60.0, 28.0);
    a9.label_override = Some("C(CH3)3".to_owned());
    let a10 = SceneAtom::new(AtomId(10), "C", 45.6, 28.0);
    let mut a11 = SceneAtom::new(AtomId(11), "O", 74.0, 28.0);
    a11.implicit_h = 1;
    let a12 = SceneAtom::new(AtomId(12), "C", 74.0, 42.4);

    g.atoms.extend([a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12]);
    g.bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(2), AtomId(3), AtomId(4), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(3), AtomId(5), AtomId(6), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(4), AtomId(7), AtomId(8), BondOrder::Double));
    g.bonds
        .push(SceneBond::new(BondId(5), AtomId(9), AtomId(10), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(6), AtomId(11), AtomId(12), BondOrder::Single));

    g.superatoms.push(SuperatomGroup {
        id: SuperatomId(1),
        attachment_atom: AtomId(3),
        display_formula: "N(Me)2".to_owned(),
        collapsed: true,
        auto_rtl: true,
        internal_subgraph: SuperatomSubgraph {
            atoms: vec![SceneAtom::new(AtomId(100), "N", 0.0, 0.0)],
            bonds: vec![],
            internal_attachment_atom: AtomId(100),
        },
    });

    let d = compile_scene(&g, &style, &mut fonts, LayoutOptions::default()).unwrap();
    let all_text: String = d
        .glyph_runs
        .iter()
        .map(|r| r.text.as_str())
        .collect::<Vec<_>>()
        .join("|");

    assert!(
        !all_text.contains(")Me(") && !all_text.contains("2)Me(N"),
        "N(Me)2 must never reverse parentheses, got runs: {all_text}"
    );
    assert!(
        all_text.contains("N(Me)"),
        "expected intact N(Me)2 glyph runs, got: {all_text}"
    );
    assert!(
        all_text.contains("C(CH"),
        "expected intact C(CH3)3 glyph runs, got: {all_text}"
    );
    // Check that every single glyph run containing parentheses keeps '(' before ')'.
    for run in &d.glyph_runs {
        if let (Some(open), Some(close)) = (run.text.find('('), run.text.find(')')) {
            assert!(
                open < close,
                "reversed parentheses in glyph run {:?} (all: {all_text})",
                run.text
            );
        }
    }
    assert_eq!(
        d.count_bond_label_overlaps(),
        0,
        "parenthesized label collision scene must still resolve to 0 overlaps"
    );
}

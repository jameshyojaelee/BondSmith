use std::f64::consts::PI;
use std::path::PathBuf;

use chem_layout::compiler::{
    BracketOverlaySpec, COLOR_CORRELATION_COSY, COLOR_CORRELATION_HMBC, COLOR_CORRELATION_NOESY,
    CorrelationOverlayKind, append_2d_correlation_arcs, append_bracket_overlay,
    append_dative_bond_overlay, compile_2d_correlation_arcs,
};
use chem_layout::{
    FontRegistry, LayoutOptions, PathVerb, compile_scene, compile_scene_interactive,
    scene_from_molecule_2d,
};
use chem_model::{
    AtomId, BondId, BondOrder, BondStereo, JournalStyle, SceneAtom, SceneBond, SceneGraph,
    load_styles_dir,
};
use chem_rdkit_bridge::RdkitBridge;

fn acs_style() -> JournalStyle {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let styles = load_styles_dir(&root.join("styles")).expect("load styles");
    styles["acs_journal_14_4pt"].clone()
}

/// Builds a clean 14.4 pt ACS-geometry `(S)`-ibuprofen scene with explicit stereocenter CIP `"S"`
/// and a solid wedge methyl group on the chiral benzylic carbon (`AtomId(10)`).
fn build_s_ibuprofen_scene(style_id: &str) -> SceneGraph {
    let l = 14.4_f64;
    let mut g = SceneGraph::new(style_id);

    // Para-phenylene ring centered at (0, 0) with vertices 1..=6 (C1 left, C4 right).
    // Standard flat-top hexagon rotated so C1 is at 180 deg and C4 is at 0 deg.
    for i in 0..6_u64 {
        let ang = PI - (i as f64) * (PI / 3.0);
        g.atoms.push(SceneAtom::new(
            AtomId(i + 1),
            "C",
            l * ang.cos(),
            l * ang.sin(),
        ));
    }
    for i in 0..6_u64 {
        let order = if i % 2 == 0 {
            BondOrder::Double
        } else {
            BondOrder::Single
        };
        g.bonds.push(SceneBond::new(
            BondId(i + 1),
            AtomId(i + 1),
            AtomId((i + 1) % 6 + 1),
            order,
        ));
    }

    // Isobutyl tail attached to C1 (-l, 0) extending left: C7 -> C8 -> (C9, C15)
    let c1 = (-l, 0.0);
    let c7 = (c1.0 - l * 0.866, c1.1 - l * 0.5);
    let c8 = (c7.0 - l * 0.866, c7.1 + l * 0.5);
    let c9 = (c8.0 - l * 0.866, c8.1 - l * 0.5);
    let c15 = (c8.0, c8.1 + l);
    g.atoms.push(SceneAtom::new(AtomId(7), "C", c7.0, c7.1));
    g.atoms.push(SceneAtom::new(AtomId(8), "C", c8.0, c8.1));
    g.atoms.push(SceneAtom::new(AtomId(9), "C", c9.0, c9.1));
    g.atoms.push(SceneAtom::new(AtomId(15), "C", c15.0, c15.1));
    g.bonds
        .push(SceneBond::new(BondId(7), AtomId(1), AtomId(7), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(8), AtomId(7), AtomId(8), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(9), AtomId(8), AtomId(9), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(10), AtomId(8), AtomId(15), BondOrder::Single));

    // Chiral propanoic acid side chain attached to C4 (+l, 0):
    // C10 (chiral methine, CIP = S) -> solid wedge C11 (Me) + C12(=O13)-O14H
    let c4 = (l, 0.0);
    let c10_pos = (c4.0 + l * 0.866, c4.1 + l * 0.5);
    let mut c10 = SceneAtom::new(AtomId(10), "C", c10_pos.0, c10_pos.1);
    c10.cip = Some("S".to_owned());
    c10.implicit_h = 1;
    g.atoms.push(c10);

    let c11_pos = (c10_pos.0, c10_pos.1 + l);
    g.atoms
        .push(SceneAtom::new(AtomId(11), "C", c11_pos.0, c11_pos.1));

    let c12_pos = (c10_pos.0 + l * 0.866, c10_pos.1 - l * 0.5);
    g.atoms
        .push(SceneAtom::new(AtomId(12), "C", c12_pos.0, c12_pos.1));

    let o13_pos = (c12_pos.0, c12_pos.1 - l);
    g.atoms
        .push(SceneAtom::new(AtomId(13), "O", o13_pos.0, o13_pos.1));

    let o14_pos = (c12_pos.0 + l * 0.866, c12_pos.1 + l * 0.5);
    let mut o14 = SceneAtom::new(AtomId(14), "O", o14_pos.0, o14_pos.1);
    o14.implicit_h = 1;
    g.atoms.push(o14);

    g.bonds
        .push(SceneBond::new(BondId(11), AtomId(4), AtomId(10), BondOrder::Single));
    let mut wedge = SceneBond::new(BondId(12), AtomId(10), AtomId(11), BondOrder::Single);
    wedge.stereo = BondStereo::SolidWedge;
    g.bonds.push(wedge);
    g.bonds
        .push(SceneBond::new(BondId(13), AtomId(10), AtomId(12), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(14), AtomId(12), AtomId(13), BondOrder::Double));
    g.bonds
        .push(SceneBond::new(BondId(15), AtomId(12), AtomId(14), BondOrder::Single));

    g
}

/// Builds a clean 14.4 pt ACS-geometry `(E)`-2-butene (`C/C=C/C`) scene with `bond.cip = Some("E")`.
fn build_e_2_butene_scene(style_id: &str) -> SceneGraph {
    let l = 14.4_f64;
    let dx = l * 0.866;
    let dy = l * 0.5;
    let mut g = SceneGraph::new(style_id);
    g.atoms
        .push(SceneAtom::new(AtomId(1), "C", -0.5 * l - dx, -dy));
    g.atoms.push(SceneAtom::new(AtomId(2), "C", -0.5 * l, 0.0));
    g.atoms.push(SceneAtom::new(AtomId(3), "C", 0.5 * l, 0.0));
    g.atoms
        .push(SceneAtom::new(AtomId(4), "C", 0.5 * l + dx, dy));

    g.bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));
    let mut dbl = SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Double);
    dbl.cip = Some("E".to_owned());
    g.bonds.push(dbl);
    g.bonds
        .push(SceneBond::new(BondId(3), AtomId(3), AtomId(4), BondOrder::Single));
    g
}

/// Builds a clean 14.4 pt ACS-geometry aspirin scene with `atom_number = Some("1".."9")`.
fn build_numbered_aspirin_scene(style_id: &str) -> SceneGraph {
    let l = 14.4_f64;
    let mut g = SceneGraph::new(style_id);

    // Benzene ring atoms 1..=6.
    for i in 0..6_u64 {
        let ang = (PI / 2.0) - (i as f64) * (PI / 3.0);
        let mut atom = SceneAtom::new(AtomId(i + 1), "C", l * ang.cos(), l * ang.sin());
        atom.atom_number = Some((i + 1).to_string());
        g.atoms.push(atom);
    }
    for i in 0..6_u64 {
        let order = if i % 2 == 0 {
            BondOrder::Double
        } else {
            BondOrder::Single
        };
        g.bonds.push(SceneBond::new(
            BondId(i + 1),
            AtomId(i + 1),
            AtomId((i + 1) % 6 + 1),
            order,
        ));
    }

    // Carboxylic acid at C1 (0, +l): C7(=O10)-O11H
    let c7_pos = (0.0, 2.0 * l);
    let mut c7 = SceneAtom::new(AtomId(7), "C", c7_pos.0, c7_pos.1);
    c7.atom_number = Some("7".to_owned());
    g.atoms.push(c7);

    let o10_pos = (-l * 0.866, 2.0 * l + l * 0.5);
    g.atoms
        .push(SceneAtom::new(AtomId(10), "O", o10_pos.0, o10_pos.1));

    let o11_pos = (l * 0.866, 2.0 * l + l * 0.5);
    let mut o11 = SceneAtom::new(AtomId(11), "O", o11_pos.0, o11_pos.1);
    o11.implicit_h = 1;
    g.atoms.push(o11);

    // Acetoxy group at C2 (l*cos(30), l*sin(30)): O8-C9(=O12)-C13
    let c2 = (l * 0.866, l * 0.5);
    let o8_pos = (c2.0 + l * 0.866, c2.1 - l * 0.5);
    let mut o8 = SceneAtom::new(AtomId(8), "O", o8_pos.0, o8_pos.1);
    o8.atom_number = Some("8".to_owned());
    g.atoms.push(o8);

    let c9_pos = (o8_pos.0 + l * 0.866, o8_pos.1 + l * 0.5);
    let mut c9 = SceneAtom::new(AtomId(9), "C", c9_pos.0, c9_pos.1);
    c9.atom_number = Some("9".to_owned());
    g.atoms.push(c9);

    let o12_pos = (c9_pos.0, c9_pos.1 + l);
    g.atoms
        .push(SceneAtom::new(AtomId(12), "O", o12_pos.0, o12_pos.1));

    let c13_pos = (c9_pos.0 + l * 0.866, c9_pos.1 - l * 0.5);
    g.atoms
        .push(SceneAtom::new(AtomId(13), "C", c13_pos.0, c13_pos.1));

    g.bonds
        .push(SceneBond::new(BondId(7), AtomId(1), AtomId(7), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(8), AtomId(7), AtomId(10), BondOrder::Double));
    g.bonds
        .push(SceneBond::new(BondId(9), AtomId(7), AtomId(11), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(10), AtomId(2), AtomId(8), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(11), AtomId(8), AtomId(9), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(12), AtomId(9), AtomId(12), BondOrder::Double));
    g.bonds
        .push(SceneBond::new(BondId(13), AtomId(9), AtomId(13), BondOrder::Single));

    g
}

#[test]
fn s_ibuprofen_and_e_2_butene_emit_italic_cip_labels_with_zero_overlaps() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();
    let opts = LayoutOptions {
        show_cip_labels: true,
        ..LayoutOptions::default()
    };

    // 1. (S)-ibuprofen stereocenter CIP badge.
    let ibu = build_s_ibuprofen_scene(&style.id);
    let d_ibu = compile_scene(&ibu, &style, &mut fonts, opts).expect("compile (S)-ibuprofen");
    let s_run = d_ibu
        .glyph_runs
        .iter()
        .find(|r| r.text == "(S)")
        .expect("expected italic (S) CIP glyph run on (S)-ibuprofen");
    assert!(s_run.italic, "CIP (S) badge must be italic");
    assert_eq!(
        d_ibu.count_bond_label_overlaps(),
        0,
        "(S)-ibuprofen with show_cip_labels=true must have 0 bond/label overlaps"
    );
    assert!(
        d_ibu.label_boxes.iter().any(|lb| lb.atom_id == AtomId(10)),
        "CIP label box must be recorded for overlap QA"
    );

    // Interactive mode must also emit `(S)` with zero outlines and zero overlaps.
    let d_ibu_fast = compile_scene_interactive(&ibu, &style, &mut fonts, opts)
        .expect("interactive compile (S)-ibuprofen");
    assert!(d_ibu_fast.glyph_outlines.is_empty());
    assert!(d_ibu_fast.glyph_runs.iter().any(|r| r.text == "(S)" && r.italic));
    assert_eq!(d_ibu_fast.count_bond_label_overlaps(), 0);

    // 2. (E)-2-butene double-bond CIP badge.
    let butene = build_e_2_butene_scene(&style.id);
    let d_but = compile_scene(&butene, &style, &mut fonts, opts).expect("compile (E)-2-butene");
    let e_run = d_but
        .glyph_runs
        .iter()
        .find(|r| r.text == "(E)")
        .expect("expected italic (E) CIP glyph run on (E)-2-butene");
    assert!(e_run.italic, "CIP (E) badge must be italic");
    assert_eq!(
        d_but.count_bond_label_overlaps(),
        0,
        "(E)-2-butene with show_cip_labels=true must have 0 bond/label overlaps"
    );

    // 3. If RDKit is available, verify end-to-end SMILES -> RDKit CIP -> on-canvas layout
    // on (S)-ibuprofen, (R)-ibuprofen, (E)/(Z)-2-butene, and multi-stereocenter Paclitaxel.
    if let Ok(bridge) = RdkitBridge::discover() {
        for (name, smiles, expected_cip) in [
            ("(S)-Ibuprofen", "CC(C)Cc1ccc([C@H](C)C(=O)O)cc1", "(S)"),
            ("(R)-Ibuprofen", "CC(C)Cc1ccc([C@@H](C)C(=O)O)cc1", "(R)"),
            ("(E)-2-Butene", "C/C=C/C", "(E)"),
            ("(Z)-2-Butene", "C/C=C\\C", "(Z)"),
        ] {
            let mol = bridge
                .from_smiles(smiles)
                .unwrap_or_else(|e| panic!("RDKit failed on {name}: {e}"));
            let scene = scene_from_molecule_2d(&mol, &style);
            let disp = compile_scene(&scene, &style, &mut fonts, opts)
                .unwrap_or_else(|e| panic!("compile_scene failed on {name}: {e}"));
            assert!(
                disp.glyph_runs
                    .iter()
                    .any(|r| r.text == expected_cip && r.italic),
                "{name}: expected italic {expected_cip} in {:?}",
                disp.glyph_runs.iter().map(|r| &r.text).collect::<Vec<_>>()
            );
            assert_eq!(
                disp.count_bond_label_overlaps(),
                0,
                "{name}: expected 0 bond/label overlaps with CIP badges"
            );
        }

        // Stress-test on 11-stereocenter Paclitaxel.
        let paclitaxel_smiles = "CC1=C2[C@@]([C@]([C@H]([C@@H]3[C@]4([C@H](OC4)C[C@@H]([C@]3(C(=O)[C@@H]2OC(=O)C)C)O)OC(=O)C)OC(=O)c5ccccc5)(C[C@@H]1OC(=O)[C@H](O)[C@@H](NC(=O)c6ccccc6)c7ccccc7)O)(C)C";
        let paclitaxel = bridge
            .from_smiles(paclitaxel_smiles)
            .expect("RDKit paclitaxel");
        let paclitaxel_scene = scene_from_molecule_2d(&paclitaxel, &style);
        let d_paclitaxel = compile_scene(&paclitaxel_scene, &style, &mut fonts, opts)
            .expect("compile paclitaxel with CIP");
        let cip_count = d_paclitaxel
            .glyph_runs
            .iter()
            .filter(|r| r.italic && (r.text == "(R)" || r.text == "(S)"))
            .count();
        assert!(
            cip_count >= 10,
            "expected >=10 CIP badges on Paclitaxel, got {cip_count}"
        );
        assert_eq!(
            d_paclitaxel.count_bond_label_overlaps(),
            0,
            "Paclitaxel with CIP labels must have 0 bond/label overlaps"
        );
    }
}

#[test]
fn numbered_aspirin_emits_all_atom_numbers_with_zero_overlaps() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();
    let aspirin = build_numbered_aspirin_scene(&style.id);

    let opts = LayoutOptions {
        show_atom_numbers: true,
        ..LayoutOptions::default()
    };
    let display =
        compile_scene(&aspirin, &style, &mut fonts, opts).expect("compile numbered aspirin");

    for n in 1..=9 {
        let expected = n.to_string();
        let found = display
            .glyph_runs
            .iter()
            .find(|r| r.text == expected && !r.italic && r.font_size_pt < 8.0);
        assert!(
            found.is_some(),
            "missing compact upright atom number `{expected}` in runs: {:?}",
            display
                .glyph_runs
                .iter()
                .map(|r| (&r.text, r.font_size_pt, r.italic))
                .collect::<Vec<_>>()
        );
    }
    assert_eq!(
        display.count_bond_label_overlaps(),
        0,
        "numbered aspirin must have 0 bond/label overlaps"
    );

    // Also verify RDKit-generated aspirin with atoms 1..=9 numbered.
    if let Ok(bridge) = RdkitBridge::discover() {
        let mol = bridge
            .from_smiles("CC(=O)Oc1ccccc1C(=O)O")
            .expect("RDKit aspirin");
        let mut scene = scene_from_molecule_2d(&mol, &style);
        for (idx, atom) in scene.atoms.iter_mut().take(9).enumerate() {
            atom.atom_number = Some((idx + 1).to_string());
        }
        let d_rdkit = compile_scene(&scene, &style, &mut fonts, opts)
            .expect("compile RDKit numbered aspirin");
        for n in 1..=9 {
            let expected = n.to_string();
            assert!(
                d_rdkit
                    .glyph_runs
                    .iter()
                    .any(|r| r.text == expected && !r.italic && r.font_size_pt < 8.0),
                "RDKit aspirin missing atom number `{expected}`"
            );
        }
        assert_eq!(d_rdkit.count_bond_label_overlaps(), 0);
    }
}

#[test]
fn dual_cip_and_atom_number_place_opposite_without_overlapping() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();
    let mut ibu = build_s_ibuprofen_scene(&style.id);

    // Put atom_number = "2" on the exact same chiral center AtomId(10) that carries cip = "S".
    let chiral = ibu
        .atoms
        .iter_mut()
        .find(|a| a.id == AtomId(10))
        .expect("chiral carbon");
    chiral.atom_number = Some("2".to_owned());
    let chiral_display_pos = (chiral.position.x as f32, -chiral.position.y as f32);

    let opts = LayoutOptions {
        show_cip_labels: true,
        show_atom_numbers: true,
        ..LayoutOptions::default()
    };
    let d = compile_scene(&ibu, &style, &mut fonts, opts).expect("compile dual CIP + numbering");

    let cip_boxes: Vec<_> = d
        .label_boxes
        .iter()
        .filter(|lb| lb.atom_id == AtomId(10))
        .collect();
    assert_eq!(
        cip_boxes.len(),
        2,
        "expected both CIP and atom-number LabelBoxes for chiral carbon"
    );
    assert!(d.glyph_runs.iter().any(|r| r.text == "(S)" && r.italic));
    assert!(
        d.glyph_runs
            .iter()
            .any(|r| r.text == "2" && !r.italic && r.font_size_pt < 8.0)
    );
    assert_eq!(d.count_bond_label_overlaps(), 0);

    // Verify CIP box and atom-number box do not overlap each other and sit on opposite sides.
    let r0 = cip_boxes[0].tight_ink.to_rect();
    let r1 = cip_boxes[1].tight_ink.to_rect();
    assert!(
        !r0.intersects(&r1),
        "CIP and atom-number boxes must not overlap: {r0:?} vs {r1:?}"
    );
    let c0 = r0.center();
    let c1 = r1.center();
    let v0 = (
        c0.x - f64::from(chiral_display_pos.0),
        c0.y - f64::from(chiral_display_pos.1),
    );
    let v1 = (
        c1.x - f64::from(chiral_display_pos.0),
        c1.y - f64::from(chiral_display_pos.1),
    );
    let dot = v0.0 * v1.0 + v0.1 * v1.1;
    assert!(
        dot < 0.0,
        "atom number should be offset opposite the CIP label (dot={dot:.2}, v0={v0:?}, v1={v1:?})"
    );
}

#[test]
fn default_layout_options_are_bit_identical_and_hide_annotations() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();

    let defaults = LayoutOptions::default();
    assert!(!defaults.show_cip_labels);
    assert!(!defaults.show_atom_numbers);
    let from_empty_json: LayoutOptions = serde_json::from_str("{}").expect("serde defaults");
    assert_eq!(from_empty_json, defaults);

    let mut annotated = build_s_ibuprofen_scene(&style.id);
    annotated.atoms[0].atom_number = Some("1".to_owned());
    annotated.bonds[0].cip = Some("E".to_owned());

    let mut plain = annotated.clone();
    for a in &mut plain.atoms {
        a.cip = None;
        a.atom_number = None;
    }
    for b in &mut plain.bonds {
        b.cip = None;
    }

    let d_annotated =
        compile_scene(&annotated, &style, &mut fonts, defaults).expect("compile annotated");
    let d_plain = compile_scene(&plain, &style, &mut fonts, defaults).expect("compile plain");

    assert_eq!(
        d_annotated, d_plain,
        "LayoutOptions::default() must produce bit-identical DisplayScene regardless of cip/atom_number fields"
    );
    assert!(
        !d_annotated
            .glyph_runs
            .iter()
            .any(|r| r.text == "(S)" || r.text == "(E)")
    );
}

#[test]
fn compile_2d_correlation_arcs_emits_distinct_colored_outward_non_overlapping_arcs() {
    let style = acs_style();
    let aspirin = build_numbered_aspirin_scene(&style.id);

    // Compute display-space molecule centroid.
    let n = aspirin.atoms.len() as f64;
    let centroid = aspirin.atoms.iter().fold((0.0_f64, 0.0_f64), |acc, a| {
        (acc.0 + a.position.x / n, acc.1 + (-a.position.y) / n)
    });

    // Include COSY, HMBC, and NOESY correlations — including two stacked on the same atom pair
    // (AtomId(3) <-> AtomId(4)) to prove non-overlapping outward stacking.
    let pairs = [
        (AtomId(3), AtomId(4), CorrelationOverlayKind::Cosy),
        (AtomId(3), AtomId(4), CorrelationOverlayKind::Noesy),
        (AtomId(4), AtomId(6), CorrelationOverlayKind::Hmbc),
        (AtomId(5), AtomId(6), CorrelationOverlayKind::Cosy),
    ];

    let arcs = compile_2d_correlation_arcs(&aspirin, &pairs, &style);
    assert_eq!(arcs.len(), 4, "expected 4 compiled 2D NMR arcs");

    // Verify canonical colors, dash styling, arrowhead counts, and quadratic Bezier paths.
    assert_eq!(arcs[0].kind, CorrelationOverlayKind::Cosy);
    assert_eq!(arcs[0].color_rgba, COLOR_CORRELATION_COSY);
    assert_eq!(arcs[0].color_hex, "#16a34a");
    assert!(!arcs[0].dashed);
    assert!(arcs[0].bidirectional);
    assert_eq!(arcs[0].arrowheads.len(), 2);

    assert_eq!(arcs[1].kind, CorrelationOverlayKind::Noesy);
    assert_eq!(arcs[1].color_rgba, COLOR_CORRELATION_NOESY);
    assert_eq!(arcs[1].color_hex, "#7c3aed");
    assert!(arcs[1].dashed);
    assert!(arcs[1].bidirectional);
    assert_eq!(arcs[1].arrowheads.len(), 2);

    assert_eq!(arcs[2].kind, CorrelationOverlayKind::Hmbc);
    assert_eq!(arcs[2].color_rgba, COLOR_CORRELATION_HMBC);
    assert_eq!(arcs[2].color_hex, "#d97706");
    assert!(!arcs[2].dashed);
    assert!(!arcs[2].bidirectional);
    assert_eq!(arcs[2].arrowheads.len(), 1);

    // Distinct colors for COSY / HMBC / NOESY.
    assert_ne!(arcs[0].color_rgba, arcs[1].color_rgba);
    assert_ne!(arcs[0].color_rgba, arcs[2].color_rgba);
    assert_ne!(arcs[1].color_rgba, arcs[2].color_rgba);

    // Every arc must carry a quadratic Bezier vector_path and curve strictly outward
    // away from the molecule centroid.
    for arc in &arcs {
        assert!(!arc.shaft_lines.is_empty());
        assert!(
            arc.vector_path
                .verbs
                .iter()
                .any(|v| matches!(v, PathVerb::QuadTo(_, _))),
            "expected quadratic Bezier verb in vector_path"
        );
        let a0 = aspirin.atom(arc.from).unwrap();
        let a1 = aspirin.atom(arc.to).unwrap();
        let mid = (
            (a0.position.x + a1.position.x) * 0.5,
            (-a0.position.y + -a1.position.y) * 0.5,
        );
        let apex = (
            0.25 * f64::from(arc.start[0])
                + 0.5 * f64::from(arc.control[0])
                + 0.25 * f64::from(arc.end[0]),
            0.25 * f64::from(arc.start[1])
                + 0.5 * f64::from(arc.control[1])
                + 0.25 * f64::from(arc.end[1]),
        );
        let d_mid = (mid.0 - centroid.0).hypot(mid.1 - centroid.1);
        let d_apex = (apex.0 - centroid.0).hypot(apex.1 - centroid.1);
        let d_ctrl = (f64::from(arc.control[0]) - centroid.0)
            .hypot(f64::from(arc.control[1]) - centroid.1);
        assert!(
            d_apex > d_mid + 1.0 && d_ctrl > d_mid + 2.0,
            "arc {:?} ({}->{}) must curve outward away from centroid: d_mid={d_mid:.2}, d_apex={d_apex:.2}, d_ctrl={d_ctrl:.2}",
            arc.kind,
            arc.from,
            arc.to
        );
    }

    // Stacked COSY + NOESY on the same pair (3 <-> 4) must have non-overlapping separated apexes.
    let apex0 = (
        0.25 * f64::from(arcs[0].start[0])
            + 0.5 * f64::from(arcs[0].control[0])
            + 0.25 * f64::from(arcs[0].end[0]),
        0.25 * f64::from(arcs[0].start[1])
            + 0.5 * f64::from(arcs[0].control[1])
            + 0.25 * f64::from(arcs[0].end[1]),
    );
    let apex1 = (
        0.25 * f64::from(arcs[1].start[0])
            + 0.5 * f64::from(arcs[1].control[0])
            + 0.25 * f64::from(arcs[1].end[0]),
        0.25 * f64::from(arcs[1].start[1])
            + 0.5 * f64::from(arcs[1].control[1])
            + 0.25 * f64::from(arcs[1].end[1]),
    );
    let sep = (apex1.0 - apex0.0).hypot(apex1.1 - apex0.1);
    assert!(
        sep >= 2.5,
        "stacked arcs between same atoms must be separated, got {sep:.2} pt"
    );

    // Also verify `append_2d_correlation_arcs` merges overlays cleanly onto a DisplayScene.
    let mut fonts = FontRegistry::new();
    let mut display =
        compile_scene(&aspirin, &style, &mut fonts, LayoutOptions::default()).expect("compile");
    let lines_before = display.lines.len();
    let polys_before = display.polygons.len();
    let vpaths_before = display.vector_paths.len();
    let appended = append_2d_correlation_arcs(&mut display, &aspirin, &pairs, &style);
    assert_eq!(appended.len(), 4);
    assert!(display.lines.len() > lines_before);
    assert_eq!(display.polygons.len(), polys_before + 7); // 2 + 2 + 1 + 2 arrowheads
    assert_eq!(display.vector_paths.len(), vpaths_before + 4);
}

#[test]
fn organometallic_brackets_and_dative_bond_overlays_render_with_zero_overlaps() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();

    // Coordination complex: horizontal NH3 -> Pd—Cl plus a compact 14.4 pt vertical NH3 -> Pd
    // donor inside square brackets `[ ... ]^{2+}_n`.
    // Note: an unbonded NH3 compiles LTR (extending ~14.5 pt right of its N coordinate) and Pd
    // bonded right to Cl compiles RTL (extending ~8.7 pt left of its Pd coordinate), so placing
    // the horizontal donor at (-32, 0) keeps the atom labels cleanly separated with room for the
    // dative arrow, while the vertical donor at (0, 14.4) exercises standard ACS 14.4 pt spacing.
    let mut g = SceneGraph::new(&style.id);
    g.atoms.push(SceneAtom::new(AtomId(1), "Pd", 0.0, 0.0));
    let mut n_horiz = SceneAtom::new(AtomId(2), "N", -32.0, 0.0);
    n_horiz.implicit_h = 3;
    g.atoms.push(n_horiz);
    g.atoms.push(SceneAtom::new(AtomId(3), "Cl", 20.0, 0.0));
    let mut n_vert = SceneAtom::new(AtomId(4), "N", 0.0, 14.4);
    n_vert.implicit_h = 3;
    g.atoms.push(n_vert);
    g.bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(3), BondOrder::Single));

    let mut d = compile_scene(&g, &style, &mut fonts, LayoutOptions::default()).expect("compile");
    let lines_before = d.lines.len();
    let polys_before = d.polygons.len();

    assert!(append_dative_bond_overlay(
        &mut d,
        &g,
        AtomId(2),
        AtomId(1),
        Some("#1d4ed8"),
        &style,
    ));
    assert!(append_dative_bond_overlay(
        &mut d,
        &g,
        AtomId(4),
        AtomId(1),
        Some("#1d4ed8"),
        &style,
    ));
    assert!(
        d.lines.len() >= lines_before + 2,
        "expected colored dative shafts for both coordination bonds"
    );
    assert_eq!(
        d.polygons.len(),
        polys_before + 2,
        "expected barbed arrowheads for both coordination bonds"
    );
    assert!(
        d.lines.iter().any(|l| l.color_rgba == 0x1D4E_D8FF),
        "expected #1d4ed8 dative shaft stroke"
    );

    assert!(append_bracket_overlay(
        &mut d,
        &g,
        &BracketOverlaySpec {
            atom_ids: vec![AtomId(1), AtomId(2), AtomId(3), AtomId(4)],
            subscript: Some("n".to_owned()),
            superscript: Some("2+".to_owned()),
            color_hex: None,
            padding_pt: 5.0,
        },
        &style,
        &mut fonts,
    ));

    assert_eq!(
        d.backdrop_lines.len(),
        6,
        "left + right square brackets should emit 6 backdrop line segments"
    );
    assert!(d.glyph_runs.iter().any(|r| r.text == "n" && r.italic));
    assert!(d.glyph_runs.iter().any(|r| r.text == "2+" && !r.italic));
    assert_eq!(
        d.count_bond_label_overlaps(),
        0,
        "dative arrows + brackets must preserve 0 bond/label overlaps"
    );
}

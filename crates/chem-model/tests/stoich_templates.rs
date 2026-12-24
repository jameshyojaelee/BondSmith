use std::collections::{BTreeMap, BTreeSet};

use chem_model::ids::{ArrowId, AtomId, BondId, SuperatomId, TextBoxId};
use chem_model::scene::{
    BondOrder, Point2D, SceneAtom, SceneBond, SceneGraph, SuperatomGroup, SuperatomSubgraph,
};
use chem_model::scheme::{ArrowKind, RichText, SchemeArrow, TextAlign, TextBox};
use chem_model::stoich::{
    StoichRole, StoichRowInput, calculate_component_formula, calculate_scene_formula,
    compute_stoichiometry, extract_arrow_conditions, extract_reaction_components,
};
use chem_model::templates::{
    all_templates, get_template, search_templates, template_categories, templates_by_category,
};

/// Helper: adds a 6-membered benzene ring centered at `(cx, cy)` and returns its 6 `AtomId`s.
fn add_benzene_ring(
    scene: &mut SceneGraph,
    next_atom: &mut u64,
    next_bond: &mut u64,
    cx: f64,
    cy: f64,
) -> [AtomId; 6] {
    let r = 14.4;
    let mut ids = [AtomId(0); 6];
    for (i, slot) in ids.iter_mut().enumerate() {
        let angle = (i as f64) * std::f64::consts::FRAC_PI_3;
        let id = AtomId(*next_atom);
        *next_atom += 1;
        scene.atoms.push(SceneAtom::new(
            id,
            "C",
            cx + r * angle.cos(),
            cy + r * angle.sin(),
        ));
        *slot = id;
    }
    for i in 0..6 {
        let order = if i % 2 == 0 {
            BondOrder::Double
        } else {
            BondOrder::Single
        };
        let bid = BondId(*next_bond);
        *next_bond += 1;
        scene
            .bonds
            .push(SceneBond::new(bid, ids[i], ids[(i + 1) % 6], order));
    }
    ids
}

/// Builds a full Suzuki-Miyaura reaction SceneGraph:
/// `4-bromoanisole (1a) + phenylboronic acid (1b) -> 4-methoxybiphenyl (2a (94%))`.
fn build_suzuki_scene() -> SceneGraph {
    let mut scene = SceneGraph::new("acs_journal_14_4pt");
    let mut next_atom = 1u64;
    let mut next_bond = 1u64;

    // Component 1 (left, x ~ 0): 4-bromoanisole (C7H7BrO, MW 187.036)
    // Drawn with explicit C, O, C(methyl), Br and default implicit_h = 0 so the calculator
    // must infer all implicit hydrogens cleanly.
    let ring1 = add_benzene_ring(&mut scene, &mut next_atom, &mut next_bond, 0.0, 0.0);
    let br = AtomId(next_atom);
    next_atom += 1;
    scene.atoms.push(SceneAtom::new(br, "Br", 28.8, 0.0));
    scene
        .bonds
        .push(SceneBond::new(BondId(next_bond), ring1[0], br, BondOrder::Single));
    next_bond += 1;

    let o_me = AtomId(next_atom);
    next_atom += 1;
    scene.atoms.push(SceneAtom::new(o_me, "O", -28.8, 0.0));
    scene
        .bonds
        .push(SceneBond::new(BondId(next_bond), ring1[3], o_me, BondOrder::Single));
    next_bond += 1;

    let c_me = AtomId(next_atom);
    next_atom += 1;
    scene.atoms.push(SceneAtom::new(c_me, "C", -41.0, 7.2));
    scene
        .bonds
        .push(SceneBond::new(BondId(next_bond), o_me, c_me, BondOrder::Single));
    next_bond += 1;

    // Component 2 (left, x ~ 85): phenylboronic acid (C6H7BO2, MW 121.930)
    // Drawn with benzene ring + superatom B(OH)2!
    let ring2 = add_benzene_ring(&mut scene, &mut next_atom, &mut next_bond, 85.0, 0.0);
    let b_attach = AtomId(next_atom);
    next_atom += 1;
    scene.atoms.push(SceneAtom::new(b_attach, "*", 113.8, 0.0));
    scene.bonds.push(SceneBond::new(
        BondId(next_bond),
        ring2[0],
        b_attach,
        BondOrder::Single,
    ));
    next_bond += 1;
    scene.superatoms.push(SuperatomGroup {
        id: SuperatomId(1),
        attachment_atom: b_attach,
        display_formula: "B(OH)2".to_owned(),
        collapsed: true,
        auto_rtl: true,
        internal_subgraph: SuperatomSubgraph {
            atoms: vec![SceneAtom::new(AtomId(901), "B", 0.0, 0.0)],
            bonds: vec![],
            internal_attachment_atom: AtomId(901),
        },
    });

    // Primary reaction arrow (x: 145 -> 215) with condition labels above and below.
    scene.arrows.push(SchemeArrow {
        id: ArrowId(1),
        kind: ArrowKind::Straight,
        start: Point2D::new(145.0, 0.0),
        end: Point2D::new(215.0, 0.0),
        control: None,
        color: None,
        width_pt: Some(0.75),
        fill_hex: None,
        above_label: Some(RichText::from_markup("**Pd(PPh_3)_4** (5 mol%), K_2CO_3")),
        below_label: Some(RichText::from_markup("THF/H_2O, 80 °C, 12 h")),
        above_offset_pt: 5.0,
        below_offset_pt: 5.0,
    });

    // Component 3 (right, x ~ 275..315): 4-methoxybiphenyl (C13H12O, MW 184.238)
    // Uses inline "OMe" atom label on one end and biaryl bond between two benzene rings.
    let ring3a = add_benzene_ring(&mut scene, &mut next_atom, &mut next_bond, 265.0, 0.0);
    let ring3b = add_benzene_ring(&mut scene, &mut next_atom, &mut next_bond, 308.2, 0.0);
    scene.bonds.push(SceneBond::new(
        BondId(next_bond),
        ring3a[0],
        ring3b[3],
        BondOrder::Single,
    ));
    next_bond += 1;

    let ome_inline = AtomId(next_atom);
    scene.atoms.push(SceneAtom::new(ome_inline, "OMe", 236.2, 0.0));
    scene.bonds.push(SceneBond::new(
        BondId(next_bond),
        ring3a[3],
        ome_inline,
        BondOrder::Single,
    ));

    // Nearby TextBox labels underneath each molecule + a "+" sign that should be ignored.
    scene.text_boxes.push(TextBox {
        id: TextBoxId(1),
        pos: Point2D::new(0.0, -28.0),
        content: RichText::from_markup("**1a**"),
        font_size_pt: 10.0,
        align: TextAlign::Center,
        bg_fill_hex: None,
        padding_pt: 0.0,
    });
    scene.text_boxes.push(TextBox {
        id: TextBoxId(2),
        pos: Point2D::new(45.0, 0.0),
        content: RichText::plain("+"),
        font_size_pt: 12.0,
        align: TextAlign::Center,
        bg_fill_hex: None,
        padding_pt: 0.0,
    });
    scene.text_boxes.push(TextBox {
        id: TextBoxId(3),
        pos: Point2D::new(85.0, -28.0),
        content: RichText::from_markup("**1b**"),
        font_size_pt: 10.0,
        align: TextAlign::Center,
        bg_fill_hex: None,
        padding_pt: 0.0,
    });
    scene.text_boxes.push(TextBox {
        id: TextBoxId(4),
        pos: Point2D::new(285.0, -28.0),
        content: RichText::from_markup("**2a** (94%)"),
        font_size_pt: 10.0,
        align: TextAlign::Center,
        bg_fill_hex: None,
        padding_pt: 0.0,
    });

    scene
}

#[test]
fn suzuki_miyaura_scene_extraction_and_stoichiometry() {
    let scene = build_suzuki_scene();
    scene.validate().expect("Suzuki SceneGraph must validate");

    // 1. Arrow conditions extraction
    let conds = extract_arrow_conditions(&scene);
    assert_eq!(conds.len(), 1);
    assert_eq!(
        conds[0].above.as_deref(),
        Some("Pd(PPh3)4 (5 mol%), K2CO3")
    );
    assert_eq!(conds[0].below.as_deref(), Some("THF/H2O, 80 °C, 12 h"));

    // 2. Reaction component extraction
    let mut rows = extract_reaction_components(&scene);
    assert_eq!(rows.len(), 3, "expected 2 reactants and 1 product");

    // 4-bromoanisole (1a)
    assert_eq!(rows[0].role, StoichRole::Reactant);
    assert_eq!(rows[0].name, "1a");
    assert_eq!(rows[0].formula, "C7H7BrO");
    assert!(
        (rows[0].mw - 187.03).abs() < 0.1,
        "4-bromoanisole MW {} should be within 0.1 Da of 187.03",
        rows[0].mw
    );
    assert!(rows[0].is_limiting);

    // phenylboronic acid (1b)
    assert_eq!(rows[1].role, StoichRole::Reactant);
    assert_eq!(rows[1].name, "1b");
    assert_eq!(rows[1].formula, "C6H7BO2");
    assert!(
        (rows[1].mw - 121.93).abs() < 0.1,
        "phenylboronic acid MW {} should be within 0.1 Da of 121.93",
        rows[1].mw
    );
    assert!(!rows[1].is_limiting);

    // 4-methoxybiphenyl (2a (94%))
    assert_eq!(rows[2].role, StoichRole::Product);
    assert_eq!(rows[2].name, "2a (94%)");
    assert_eq!(rows[2].formula, "C13H12O");
    assert!(
        (rows[2].mw - 184.23).abs() < 0.1,
        "4-methoxybiphenyl MW {} should be within 0.1 Da of 184.23",
        rows[2].mw
    );
    assert!(!rows[2].is_limiting);

    // 3. Configure realistic bench conditions at 0.50 mmol scale:
    //    - 4-bromoanisole: limiting, 1.0 equiv, liquid density 1.494 g/mL, 98% purity
    //    - phenylboronic acid: 1.2 equiv, solid, 97% purity
    //    - K2CO3 (2.0 M aq.): reagent, 2.0 equiv, molarity 2.0 M
    //    - 4-methoxybiphenyl: 1.0 equiv, isolated 86.6 mg
    rows[0].density_g_ml = Some(1.494);
    rows[0].purity_pct = 98.0;
    rows[1].equivalents = 1.2;
    rows[1].purity_pct = 97.0;

    rows.insert(
        2,
        StoichRowInput {
            component_id: "reagent_k2co3".to_owned(),
            name: "K2CO3 (2.0 M aq.)".to_owned(),
            role: StoichRole::Reagent,
            formula: "CK2O3".to_owned(),
            mw: 138.205,
            equivalents: 2.0,
            density_g_ml: None,
            molarity_m: Some(2.0),
            purity_pct: 100.0,
            is_limiting: false,
        },
    );

    let table = compute_stoichiometry(&rows, 0.50, Some(86.6));
    assert!((table.scale_mmol - 0.50).abs() < 1e-9);
    assert_eq!(table.limiting_id, rows[0].component_id);
    assert_eq!(table.rows.len(), 4);

    // Check 4-bromoanisole (limiting, liquid with density + 98% purity)
    let r0 = &table.rows[0];
    assert!(r0.is_limiting);
    assert!((r0.mmol - 0.50).abs() < 1e-9);
    let expected_mass_0 = 0.50 * rows[0].mw / 0.98;
    assert!((r0.mass_mg - expected_mass_0).abs() < 1e-6);
    let expected_vol_0 = expected_mass_0 / 1.494;
    assert!(
        (r0.volume_ul.expect("liquid volume_ul") - expected_vol_0).abs() < 1e-6,
        "liquid volume from density mismatch"
    );

    // Check phenylboronic acid (1.2 equiv = 0.60 mmol, solid, 97% purity)
    let r1 = &table.rows[1];
    assert!(!r1.is_limiting);
    assert!((r1.mmol - 0.60).abs() < 1e-9);
    let expected_mass_1 = 0.60 * rows[1].mw / 0.97;
    assert!((r1.mass_mg - expected_mass_1).abs() < 1e-6);
    assert!(r1.volume_ul.is_none());

    // Check K2CO3 stock solution (2.0 equiv = 1.00 mmol, 2.0 M -> 500.0 uL)
    let r2 = &table.rows[2];
    assert_eq!(r2.role, StoichRole::Reagent);
    assert!((r2.mmol - 1.00).abs() < 1e-9);
    assert!((r2.volume_ul.expect("solution volume_ul") - 500.0).abs() < 1e-6);

    // Check 4-methoxybiphenyl product (theoretical mass & % isolated yield)
    let r3 = &table.rows[3];
    assert_eq!(r3.role, StoichRole::Product);
    assert!((r3.mmol - 0.50).abs() < 1e-9);
    let expected_theo = 0.50 * rows[3].mw;
    assert!((r3.theoretical_mass_mg.expect("theoretical_mass_mg") - expected_theo).abs() < 1e-6);
    assert!((r3.isolated_mass_mg.expect("isolated_mass_mg") - 86.6).abs() < 1e-6);
    let expected_yield = (86.6 / expected_theo) * 100.0;
    assert!((r3.yield_pct.expect("yield_pct") - expected_yield).abs() < 1e-6);
    assert!((expected_yield - 94.0).abs() < 0.2);

    // 4. Verify Markdown, CSV, and TSV formatting
    assert!(table.markdown.contains("| Compound | Role | Formula |"));
    assert!(table.markdown.contains("Reactant (limiting)"));
    assert!(table.markdown.contains("C7H7BrO"));
    assert!(table.markdown.contains("C6H7BO2"));
    assert!(table.markdown.contains("C13H12O"));
    assert!(table.markdown.contains("500.0"));
    assert!(table.markdown.contains("94.0%"));

    let csv_lines: Vec<&str> = table.csv.lines().collect();
    assert_eq!(csv_lines.len(), 5, "header + 4 data rows in CSV");
    assert!(csv_lines[0].starts_with("Compound,Role,Limiting,Formula,MW (g/mol)"));

    let tsv_lines: Vec<&str> = table.tsv.lines().collect();
    assert_eq!(tsv_lines.len(), 5, "header + 4 data rows in TSV");
    for line in &tsv_lines {
        assert_eq!(
            line.split('\t').count(),
            13,
            "every TSV line must have 13 tab-separated columns: {line}"
        );
    }
}

#[test]
fn superatoms_isotopes_charges_and_implicit_h_calculations() {
    // Verify all prompt-required superatom abbreviations when attached to a methyl carbon (CH3-X).
    let expected_superatoms: &[(&str, &str)] = &[
        ("Ph", "C7H8"),        // toluene
        ("Me", "C2H6"),        // ethane
        ("Et", "C3H8"),        // propane
        ("iPr", "C4H10"),      // isobutane
        ("tBu", "C5H12"),      // neopentane
        ("Bn", "C8H10"),       // ethylbenzene
        ("Boc", "C6H12O2"),    // Me-Boc
        ("Fmoc", "C16H14O2"),  // Me-Fmoc
        ("Cbz", "C9H10O2"),    // Me-Cbz
        ("TBS", "C7H18Si"),    // Me-TBS
        ("TMS", "C4H12Si"),    // tetramethylsilane
        ("Ts", "C8H10O2S"),    // Me-Ts
        ("Ms", "C2H6O2S"),     // dimethyl sulfone
        ("Tf", "C2H3F3O2S"),   // Me-Tf
        ("Ac", "C3H6O"),       // acetone
        ("Bz", "C8H8O"),       // acetophenone
        ("OMe", "C2H6O"),      // dimethyl ether
        ("OEt", "C3H8O"),      // ethyl methyl ether
        ("CO2Me", "C3H6O2"),   // methyl acetate
        ("CO2Et", "C4H8O2"),   // ethyl acetate
        ("CF3", "C2H3F3"),     // 1,1,1-trifluoroethane
        ("CN", "C2H3N"),       // acetonitrile
        ("NO2", "CH3NO2"),     // nitromethane
        ("OH", "CH4O"),        // methanol
        ("NH2", "CH5N"),       // methylamine
        ("B(OH)2", "CH5BO2"),  // methylboronic acid
        ("Bpin", "C7H15BO2"),  // Me-Bpin
        ("OTs", "C8H10O3S"),   // methyl tosylate
        ("OTf", "C2H3F3O3S"),  // methyl triflate
        ("OBn", "C8H10O"),     // benzyl methyl ether
    ];

    for &(abbrev, expected_formula) in expected_superatoms {
        let mut g = SceneGraph::default();
        g.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
        g.atoms.push(SceneAtom::new(AtomId(2), abbrev, 14.4, 0.0));
        g.bonds
            .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));

        let summary = calculate_scene_formula(&g);
        assert_eq!(
            summary.formula, expected_formula,
            "superatom `{abbrev}` produced wrong formula"
        );
        assert!(summary.average_mw > 15.0 && summary.exact_mass > 15.0);
    }

    // Verify isotopes: 13CDCl3 (13C + D + 3 Cl)
    let mut iso = SceneGraph::default();
    let mut c13 = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
    c13.isotope = Some(13);
    let d = SceneAtom::new(AtomId(2), "D", 0.0, 14.4);
    let cl1 = SceneAtom::new(AtomId(3), "Cl", -12.0, -7.0);
    let cl2 = SceneAtom::new(AtomId(4), "Cl", 12.0, -7.0);
    let cl3 = SceneAtom::new(AtomId(5), "Cl", 0.0, -14.0);
    iso.atoms.extend([c13, d, cl1, cl2, cl3]);
    iso.bonds.extend([
        SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
        SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single),
        SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single),
        SceneBond::new(BondId(4), AtomId(1), AtomId(5), BondOrder::Single),
    ]);
    let iso_sum = calculate_scene_formula(&iso);
    assert_eq!(iso_sum.formula, "CCl3D");
    // Exact mass: 13.00335 + 2.01410 + 3 * 34.96885 = 119.92401
    assert!((iso_sum.exact_mass - 119.924).abs() < 0.01);

    // Verify formal charges: ammonium [NH4+] and tetrafluoroborate [BF4-]
    let mut nh4 = SceneGraph::default();
    let mut n_plus = SceneAtom::new(AtomId(1), "N", 0.0, 0.0);
    n_plus.formal_charge = 1;
    nh4.atoms.push(n_plus);
    let nh4_sum = calculate_scene_formula(&nh4);
    assert_eq!(nh4_sum.formula, "H4N+");
    assert_eq!(nh4_sum.net_charge, 1);

    let mut bf4 = SceneGraph::default();
    let mut b_minus = SceneAtom::new(AtomId(1), "B", 0.0, 0.0);
    b_minus.formal_charge = -1;
    bf4.atoms.push(b_minus);
    for i in 2..=5 {
        bf4.atoms
            .push(SceneAtom::new(AtomId(i), "F", (i as f64) * 10.0, 0.0));
        bf4.bonds.push(SceneBond::new(
            BondId(i),
            AtomId(1),
            AtomId(i),
            BondOrder::Single,
        ));
    }
    let bf4_sum = calculate_component_formula(&bf4, &[AtomId(1), AtomId(2), AtomId(3), AtomId(4), AtomId(5)]);
    assert_eq!(bf4_sum.formula, "BF4-");
    assert_eq!(bf4_sum.net_charge, -1);

    // Verify implicit H on P, S, Si: phosphine (PH3), thiol (CH3SH), silane (SiH4)
    let mut p_scene = SceneGraph::default();
    p_scene.atoms.push(SceneAtom::new(AtomId(1), "P", 0.0, 0.0));
    assert_eq!(calculate_scene_formula(&p_scene).formula, "H3P");

    let mut s_scene = SceneGraph::default();
    s_scene.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    s_scene.atoms.push(SceneAtom::new(AtomId(2), "S", 14.4, 0.0));
    s_scene
        .bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));
    assert_eq!(calculate_scene_formula(&s_scene).formula, "CH4S");

    let mut si_scene = SceneGraph::default();
    si_scene.atoms.push(SceneAtom::new(AtomId(1), "Si", 0.0, 0.0));
    assert_eq!(calculate_scene_formula(&si_scene).formula, "H4Si");
}

#[test]
fn hostile_zero_negative_and_non_finite_stoichiometry_inputs_are_guarded() {
    let hostile_rows = vec![
        StoichRowInput {
            component_id: "bad_1".to_owned(),
            name: "Zero|MW, \"Quoted\"\nName\tTab".to_owned(),
            role: StoichRole::Reactant,
            formula: "C6H6".to_owned(),
            mw: 0.0,
            equivalents: 1.0,
            density_g_ml: Some(0.0),
            molarity_m: Some(-2.0),
            purity_pct: 0.0,
            is_limiting: true,
        },
        StoichRowInput {
            component_id: "bad_2".to_owned(),
            name: "NonFinite Reagent".to_owned(),
            role: StoichRole::Reagent,
            formula: "NaCl".to_owned(),
            mw: f64::NAN,
            equivalents: f64::INFINITY,
            density_g_ml: Some(f64::NAN),
            molarity_m: Some(f64::INFINITY),
            purity_pct: -50.0,
            is_limiting: false,
        },
        StoichRowInput {
            component_id: "bad_3".to_owned(),
            name: "Negative Product".to_owned(),
            role: StoichRole::Product,
            formula: "C12H10".to_owned(),
            mw: -154.21,
            equivalents: -1.0,
            density_g_ml: Some(-1.0),
            molarity_m: None,
            purity_pct: f64::INFINITY,
            is_limiting: false,
        },
    ];

    for bad_scale in [0.0, -5.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for bad_iso in [
            None,
            Some(-10.0),
            Some(f64::NAN),
            Some(f64::INFINITY),
            Some(50.0),
        ] {
            let table = compute_stoichiometry(&hostile_rows, bad_scale, bad_iso);
            assert!(table.scale_mmol.is_finite() && table.scale_mmol >= 0.0);
            for r in &table.rows {
                assert!(r.mw.is_finite() && r.mw >= 0.0);
                assert!(r.equivalents.is_finite() && r.equivalents >= 0.0);
                assert!(r.purity_pct.is_finite() && r.purity_pct >= 0.0 && r.purity_pct <= 100.0);
                assert!(r.mmol.is_finite() && r.mmol >= 0.0);
                assert!(r.mass_mg.is_finite() && r.mass_mg >= 0.0);
                if let Some(v) = r.volume_ul {
                    assert!(v.is_finite() && v >= 0.0);
                }
                if let Some(t) = r.theoretical_mass_mg {
                    assert!(t.is_finite() && t >= 0.0);
                }
                if let Some(iso) = r.isolated_mass_mg {
                    assert!(iso.is_finite() && iso >= 0.0);
                }
                if let Some(y) = r.yield_pct {
                    assert!(y.is_finite() && y >= 0.0);
                }
            }
            assert!(!table.markdown.contains("NaN") && !table.markdown.contains("inf"));
            assert!(!table.csv.contains("NaN") && !table.csv.contains("inf"));
            assert!(!table.tsv.contains("NaN") && !table.tsv.contains("inf"));
        }
    }

    // Verify escaping of special characters in Markdown, CSV, and TSV.
    let escaped = compute_stoichiometry(&hostile_rows, 1.0, None);
    assert!(escaped.markdown.contains("\\|"));
    assert!(escaped.csv.contains("\"Zero|MW, \"\"Quoted\"\"\nName\tTab\""));
    for line in escaped.tsv.lines() {
        assert_eq!(line.split('\t').count(), 13);
    }

    // Empty inputs must not panic.
    let empty_scene = SceneGraph::default();
    assert!(extract_reaction_components(&empty_scene).is_empty());
    let empty_table = compute_stoichiometry(&[], 1.0, Some(10.0));
    assert!(empty_table.rows.is_empty());
    assert!(empty_table.limiting_id.is_empty());
}

/// Validates SMILES syntax balance: non-empty, no whitespace, balanced `()` and `[]` (no nested
/// brackets), balanced ring-closure indices outside brackets, and legal SMILES characters.
fn assert_valid_balanced_smiles(id: &str, smiles: &str) {
    assert!(!smiles.is_empty(), "template `{id}` has empty SMILES");
    assert!(
        !smiles.chars().any(char::is_whitespace),
        "template `{id}` SMILES contains whitespace: `{smiles}`"
    );

    let bytes = smiles.as_bytes();
    let mut paren_depth: i32 = 0;
    let mut in_bracket = false;
    let mut open_rings: BTreeMap<u16, usize> = BTreeMap::new();
    let mut i = 0;

    while i < bytes.len() {
        let b = bytes[i];
        if in_bracket {
            match b {
                b']' => in_bracket = false,
                b'[' => panic!("template `{id}` has nested `[` in SMILES `{smiles}`"),
                b'A'..=b'Z' | b'a'..=b'z' | b'0'..=b'9' | b'@' | b'+' | b'-' | b'*' | b':' => {}
                _ => panic!(
                    "template `{id}` has unexpected bracket char `{}` in SMILES `{smiles}`",
                    b as char
                ),
            }
            i += 1;
            continue;
        }

        match b {
            b'[' => in_bracket = true,
            b']' => panic!("template `{id}` has unmatched `]` in SMILES `{smiles}`"),
            b'(' => paren_depth += 1,
            b')' => {
                paren_depth -= 1;
                assert!(
                    paren_depth >= 0,
                    "template `{id}` has unmatched `)` in SMILES `{smiles}`"
                );
            }
            b'0'..=b'9' => {
                let ring = u16::from(b - b'0');
                if open_rings.remove(&ring).is_none() {
                    open_rings.insert(ring, i);
                }
            }
            b'%' => {
                assert!(
                    i + 2 < bytes.len()
                        && bytes[i + 1].is_ascii_digit()
                        && bytes[i + 2].is_ascii_digit(),
                    "template `{id}` has invalid `%nn` ring closure in SMILES `{smiles}`"
                );
                let ring = u16::from(bytes[i + 1] - b'0') * 10 + u16::from(bytes[i + 2] - b'0');
                if open_rings.remove(&ring).is_none() {
                    open_rings.insert(ring, i);
                }
                i += 3;
                continue;
            }
            b'A'..=b'Z'
            | b'a'..=b'z'
            | b'='
            | b'#'
            | b'$'
            | b'-'
            | b'/'
            | b'\\'
            | b'.'
            | b'*'
            | b':' => {}
            _ => panic!(
                "template `{id}` has illegal SMILES char `{}` in `{smiles}`",
                b as char
            ),
        }
        i += 1;
    }

    assert!(
        !in_bracket,
        "template `{id}` has unclosed `[` in SMILES `{smiles}`"
    );
    assert_eq!(
        paren_depth, 0,
        "template `{id}` has unclosed `(` in SMILES `{smiles}`"
    );
    assert!(
        open_rings.is_empty(),
        "template `{id}` has unclosed ring closures {open_rings:?} in SMILES `{smiles}`"
    );
}

#[test]
fn curated_templates_catalog_completeness_smiles_balance_and_search() {
    let templates = all_templates();
    assert!(
        templates.len() >= 45,
        "expected >= 45 templates, got {}",
        templates.len()
    );

    let known_categories: BTreeSet<&str> = template_categories().iter().copied().collect();
    let mut seen_ids = BTreeSet::new();
    let mut seen_categories = BTreeSet::new();

    for t in templates {
        assert!(!t.id.is_empty());
        assert!(
            seen_ids.insert(t.id),
            "duplicate template id `{}`",
            t.id
        );
        assert!(!t.name.is_empty(), "empty name on `{}`", t.id);
        assert!(!t.abbrev.is_empty(), "empty abbrev on `{}`", t.id);
        assert!(
            known_categories.contains(t.category),
            "unknown category `{}` on `{}`",
            t.category,
            t.id
        );
        seen_categories.insert(t.category);
        assert!(!t.formula_hint.is_empty(), "empty formula_hint on `{}`", t.id);
        assert!(!t.tags.is_empty(), "empty tags on `{}`", t.id);
        assert_valid_balanced_smiles(t.id, t.smiles);
    }

    // All 8 categories must be populated.
    assert_eq!(seen_categories.len(), 8);
    for &cat in template_categories() {
        let items = templates_by_category(cat);
        assert!(!items.is_empty(), "category `{cat}` must not be empty");
    }

    // Required showcase entries must be retrievable by ID and search.
    let must_have_ids = [
        "pg_boc",
        "pg_fmoc",
        "pg_cbz",
        "pg_tbs",
        "pg_tips",
        "pg_tms",
        "pg_pmb",
        "pg_mom",
        "pg_thp",
        "pg_ts",
        "pg_ms",
        "pg_tf",
        "pg_bn",
        "pg_ac",
        "pg_bz",
        "pg_piv",
        "lig_pph3",
        "lig_binap",
        "lig_xphos",
        "lig_sphos",
        "lig_dppf",
        "lig_dppp",
        "lig_bpy",
        "lig_phen",
        "lig_imes",
        "ring_adamantane",
        "ring_norbornane",
        "ring_decalin",
        "ring_bicyclo222",
        "ring_spiro45",
        "ring_gonane",
        "ring_porphyrin",
        "ring_crown6",
        "ring_naphthalene",
        "ring_anthracene",
        "ring_phenanthrene",
        "ring_pyrene",
        "aa_ala",
        "aa_phe",
        "aa_trp",
        "aa_pro",
        "aa_tyr",
        "aa_his",
        "aa_lys",
        "aa_glu",
        "nuc_adenine",
        "nuc_guanine",
        "nuc_cytosine",
        "nuc_thymine",
        "nuc_uracil",
        "sug_b_d_glucose",
        "sug_b_d_ribose",
    ];
    for id in must_have_ids {
        assert!(get_template(id).is_some(), "missing required template `{id}`");
    }
    assert!(get_template("does_not_exist").is_none());

    // Search tests: exact abbrev ranking, case-insensitivity, multi-token, tag, empty, non-matching.
    let boc_hits = search_templates("boc");
    assert!(!boc_hits.is_empty());
    assert_eq!(boc_hits[0].id, "pg_boc", "exact abbrev match must rank first");

    let silyl_hits = search_templates("protecting silyl");
    assert!(silyl_hits.len() >= 3);
    assert!(silyl_hits.iter().all(|t| t.category == "Protecting Groups"));

    let buchwald_hits = search_templates("BUCHWALD");
    assert!(buchwald_hits.iter().any(|t| t.id == "lig_xphos"));
    assert!(buchwald_hits.iter().any(|t| t.id == "lig_sphos"));

    assert_eq!(search_templates("   ").len(), templates.len());
    assert!(search_templates("nonexistent_xyz_999").is_empty());
}

// ============================================================================
// Wave 3 Regression Tests (P0-3, P1-3, P1-4)
// ============================================================================

#[test]
fn ring_porphyrin_template_has_verified_porphine_smiles() {
    let por = get_template("ring_porphyrin").expect("ring_porphyrin template");
    assert_eq!(
        por.smiles,
        "C1=CC2=CC3=NC(=CC4=CC=C(N4)C=C5C=CC(=N5)C=C1N2)C=C3"
    );
    assert_eq!(por.formula_hint, "C20H14N4");
}

#[test]
fn label_override_bare_element_preserves_implicit_h_and_isotopes() {
    // 1. Bare element label_override "O" on an atom must infer 2 implicit H (H2O), not bare O.
    let mut water = SceneGraph::default();
    let mut o_atom = SceneAtom::new(AtomId(1), "*", 0.0, 0.0);
    o_atom.label_override = Some("O".to_owned());
    water.atoms.push(o_atom);
    let w_sum = calculate_scene_formula(&water);
    assert_eq!(w_sum.formula, "H2O", "bare element label_override must keep implicit H");

    // 2. Bare element label_override "C" with isotope = Some(13) must preserve 13C mass + H4.
    let mut c13h4 = SceneGraph::default();
    let mut c_atom = SceneAtom::new(AtomId(1), "*", 0.0, 0.0);
    c_atom.label_override = Some("C".to_owned());
    c_atom.isotope = Some(13);
    c13h4.atoms.push(c_atom);
    let c_sum = calculate_scene_formula(&c13h4);
    assert_eq!(c_sum.formula, "CH4");
    // 13.00335 + 4 * 1.007825 ≈ 17.03465 (vs 16.0313 for 12CH4)
    assert!(
        (c_sum.exact_mass - 17.03465).abs() < 0.01,
        "13C isotope must be preserved on bare element label_override, got {}",
        c_sum.exact_mass
    );

    // 3. Priority organic superatoms (Ac, Ts, Pr) in label_override still expand as organic groups!
    let mut ac_scene = SceneGraph::default();
    let mut ac_atom = SceneAtom::new(AtomId(1), "*", 0.0, 0.0);
    ac_atom.label_override = Some("Ac".to_owned());
    ac_scene.atoms.push(ac_atom);
    assert_eq!(calculate_scene_formula(&ac_scene).formula, "C2H3O");
}

#[test]
fn bonded_ar_skipped_superatom_charge_not_double_counted_and_multirow_reagent_cap() {
    use chem_model::{SuperatomGroup, SuperatomId, SuperatomSubgraph};

    // 1. Bonded "Ar" (generic aryl) is skipped instead of adding noble-gas Argon (39.95 Da),
    //    while unbonded "Ar" remains Argon.
    let mut ar_br = SceneGraph::default();
    ar_br.atoms.push(SceneAtom::new(AtomId(1), "Ar", 0.0, 0.0));
    ar_br.atoms.push(SceneAtom::new(AtomId(2), "Br", 14.4, 0.0));
    ar_br.bonds.push(SceneBond::new(
        BondId(1),
        AtomId(1),
        AtomId(2),
        BondOrder::Single,
    ));
    let ar_br_sum = calculate_scene_formula(&ar_br);
    assert!(
        !ar_br_sum.element_counts.contains_key("Ar"),
        "bonded Ar must be treated as generic aryl, not Argon: {:?}",
        ar_br_sum.element_counts
    );

    let mut argon_gas = SceneGraph::default();
    argon_gas.atoms.push(SceneAtom::new(AtomId(1), "Ar", 0.0, 0.0));
    let ar_sum = calculate_scene_formula(&argon_gas);
    assert_eq!(ar_sum.formula, "Ar");
    assert!((ar_sum.average_mw - 39.95).abs() < 0.1);

    // 2. SuperatomGroup charge must not be double-counted when internal subgraph carries charge.
    let mut sup_scene = SceneGraph::default();
    let mut placeholder = SceneAtom::new(AtomId(1), "*", 0.0, 0.0);
    placeholder.formal_charge = -1;
    sup_scene.atoms.push(placeholder);
    let mut sub_o = SceneAtom::new(AtomId(2), "O", 14.4, 0.0);
    sub_o.formal_charge = -1;
    sup_scene.superatoms.push(SuperatomGroup {
        id: SuperatomId(1),
        attachment_atom: AtomId(1),
        display_formula: "CustomAnion".to_owned(),
        collapsed: true,
        auto_rtl: true,
        internal_subgraph: SuperatomSubgraph {
            atoms: vec![SceneAtom::new(AtomId(1), "C", 0.0, 0.0), sub_o],
            bonds: vec![SceneBond::new(
                BondId(1),
                AtomId(1),
                AtomId(2),
                BondOrder::Single,
            )],
            internal_attachment_atom: AtomId(1),
        },
    });
    let sup_sum = calculate_scene_formula(&sup_scene);
    assert_eq!(
        sup_sum.net_charge, -1,
        "SuperatomGroup with charged internal atom must not double-count placeholder charge"
    );

    // When internal subgraph atoms are all neutral, placeholder charge IS preserved.
    let mut sup_neutral_inner = SceneGraph::default();
    let mut ph2 = SceneAtom::new(AtomId(1), "*", 0.0, 0.0);
    ph2.formal_charge = -1;
    sup_neutral_inner.atoms.push(ph2);
    sup_neutral_inner.superatoms.push(SuperatomGroup {
        id: SuperatomId(2),
        attachment_atom: AtomId(1),
        display_formula: "CustomNeutralInner".to_owned(),
        collapsed: true,
        auto_rtl: true,
        internal_subgraph: SuperatomSubgraph {
            atoms: vec![SceneAtom::new(AtomId(1), "O", 0.0, 0.0)],
            bonds: Vec::new(),
            internal_attachment_atom: AtomId(1),
        },
    });
    assert_eq!(calculate_scene_formula(&sup_neutral_inner).net_charge, -1);

    // 3. Multi-row reaction scheme: component at perp = 250.0 (> 120.0) must NOT be classified
    //    as Reagent of the top arrow, whereas component at perp = 35.0 IS Reagent.
    let mut multi_row = SceneGraph::default();
    multi_row.arrows.push(SchemeArrow {
        id: ArrowId(1),
        kind: ArrowKind::Straight,
        start: Point2D::new(100.0, 0.0),
        end: Point2D::new(200.0, 0.0),
        control: None,
        color: None,
        width_pt: None,
        fill_hex: None,
        above_label: None,
        below_label: None,
        above_offset_pt: 5.0,
        below_offset_pt: 5.0,
    });
    // Near reagent above arrow (t = 0.5, perp = 35.0 <= 120.0)
    multi_row.atoms.push(SceneAtom::new(AtomId(1), "Pd", 150.0, 35.0));
    // Distant structure in second row below arrow (t = 0.3, perp = 250.0 > 120.0)
    multi_row.atoms.push(SceneAtom::new(AtomId(2), "Pt", 130.0, -250.0));
    let rows = extract_reaction_components(&multi_row);
    let pd_row = rows.iter().find(|r| r.formula == "Pd").expect("Pd row");
    let pt_row = rows.iter().find(|r| r.formula == "Pt").expect("Pt row");
    assert_eq!(pd_row.role, StoichRole::Reagent);
    assert_ne!(
        pt_row.role,
        StoichRole::Reagent,
        "far multi-row component (perp=250) must not be classified as Reagent"
    );
}

#[test]
fn aromatic_five_ring_nh_and_ion_electron_mass() {
    // 1. Pyrrole drawn with BondOrder::Aromatic and no explicit H -> C4H5N (~67.091)
    let mut pyrrole = SceneGraph::default();
    let elems = ["N", "C", "C", "C", "C"];
    for (i, el) in elems.iter().enumerate() {
        let a = std::f64::consts::TAU * (i as f64) / 5.0;
        pyrrole
            .atoms
            .push(SceneAtom::new(AtomId(i as u64 + 1), *el, a.cos() * 14.4, a.sin() * 14.4));
    }
    for i in 0..5u64 {
        pyrrole.bonds.push(SceneBond::new(
            BondId(i + 1),
            AtomId(i + 1),
            AtomId((i + 1) % 5 + 1),
            BondOrder::Aromatic,
        ));
    }
    let pyr = calculate_scene_formula(&pyrrole);
    assert_eq!(pyr.formula, "C4H5N");
    assert!((pyr.average_mw - 67.091).abs() < 0.01, "pyrrole MW={}", pyr.average_mw);

    // 2. Indole (5+6 fused aromatic) -> C8H7N
    let mut indole = pyrrole.clone();
    // Add 4 carbons fused to C2(id=2)-C3(id=3)
    for i in 6..=9u64 {
        indole
            .atoms
            .push(SceneAtom::new(AtomId(i), "C", 20.0 + (i as f64) * 5.0, 0.0));
    }
    for (idx, (u, v)) in [(2, 6), (6, 7), (7, 8), (8, 9), (9, 3)].into_iter().enumerate() {
        indole.bonds.push(SceneBond::new(
            BondId(6 + idx as u64),
            AtomId(u),
            AtomId(v),
            BondOrder::Aromatic,
        ));
    }
    let ind = calculate_scene_formula(&indole);
    assert_eq!(ind.formula, "C8H7N");

    // 3. Pyridine (6-ring aromatic) stays C5H5N (~79.10)
    let mut pyridine = SceneGraph::default();
    let p_elems = ["N", "C", "C", "C", "C", "C"];
    for (i, el) in p_elems.iter().enumerate() {
        let a = std::f64::consts::TAU * (i as f64) / 6.0;
        pyridine
            .atoms
            .push(SceneAtom::new(AtomId(i as u64 + 1), *el, a.cos() * 14.4, a.sin() * 14.4));
    }
    for i in 0..6u64 {
        pyridine.bonds.push(SceneBond::new(
            BondId(i + 1),
            AtomId(i + 1),
            AtomId((i + 1) % 6 + 1),
            BondOrder::Aromatic,
        ));
    }
    let py = calculate_scene_formula(&pyridine);
    assert_eq!(py.formula, "C5H5N");
    assert!((py.average_mw - 79.10).abs() < 0.02, "pyridine MW={}", py.average_mw);

    // 4. Oxazole (5-ring with O + N) keeps 0 H on N -> C3H3NO
    let mut oxazole = pyrrole.clone();
    oxazole.atoms[1].element = "O".to_owned();
    assert_eq!(calculate_scene_formula(&oxazole).formula, "C3H3NO");

    // 5. Ion exact_mass subtracts net_charge * ELECTRON_MASS_DA (NH4+ vs neutral NH4).
    let mut nh4_plus = SceneGraph::default();
    let mut n_pos = SceneAtom::new(AtomId(1), "N", 0.0, 0.0);
    n_pos.formal_charge = 1;
    nh4_plus.atoms.push(n_pos);
    let ion_sum = calculate_scene_formula(&nh4_plus);
    assert_eq!(ion_sum.formula, "H4N+");
    let expected_nh4_plus = 14.003_074_004_43 + 4.0 * 1.007_825_032_23 - 0.000_548_579_909_065;
    assert!(
        (ion_sum.exact_mass - expected_nh4_plus).abs() < 1e-6,
        "NH4+ exact_mass={}, expected={expected_nh4_plus}",
        ion_sum.exact_mass
    );
}

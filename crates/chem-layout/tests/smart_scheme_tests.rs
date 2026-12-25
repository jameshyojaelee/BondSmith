//! Verification tests for opt-in smart scheme containers (`ReactionRow`, `CatalyticCycle`,
//! `ScopeGrid`), non-fighting manual pinning, and total-synthesis / projection builders.

use std::f64::consts::FRAC_PI_3;
use std::path::PathBuf;

use chem_layout::{
    CatalyticCycle, CycleIntermediate, DEFAULT_ACS_BOND_LENGTH_PT, FischerSubstituents,
    FontRegistry, JournalFrame, LayoutOptions, MIN_OPTICAL_CLEARANCE_PT, ReactionArrowSpec,
    ReactionItem, ReactionRow, ScopeEntry, ScopeGrid, SmartSchemeError,
    build_fischer_projection, build_haworth_pyranose, build_newman_projection,
    build_retrosynthetic_disconnection_slash, build_wavy_cut_attachment_bond, compile_scene,
    format_hanging_indent_conditions,
};
use chem_model::{
    ArrowKind, AtomId, BondId, BondOrder, BondStereo, JournalStyle, Point2D, RichText, SceneAtom,
    SceneBond, SceneGraph, load_styles_dir,
};

fn acs_style() -> JournalStyle {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let styles = load_styles_dir(&root.join("styles")).expect("load styles");
    styles["acs_journal_14_4pt"].clone()
}

/// Builds a substituted benzene ring with exact `14.4 pt` ACS bond lengths.
fn aryl_substrate(para_substituent: &str) -> SceneGraph {
    let mut g = SceneGraph::new("acs_journal_14_4pt");
    let b = DEFAULT_ACS_BOND_LENGTH_PT;
    for i in 0..6u64 {
        let ang = FRAC_PI_3 * (i as f64);
        g.atoms
            .push(SceneAtom::new(AtomId(i + 1), "C", b * ang.cos(), b * ang.sin()));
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
    if !para_substituent.is_empty() {
        let mut sub = SceneAtom::new(AtomId(7), "C", 2.0 * b, 0.0);
        sub.label_override = Some(para_substituent.to_owned());
        g.atoms.push(sub);
        g.bonds
            .push(SceneBond::new(BondId(7), AtomId(1), AtomId(7), BondOrder::Single));
    }
    g
}

#[test]
fn reaction_row_auto_stretches_arrows_for_multiline_and_hanging_indent_conditions() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();

    let steps = [
        "Pd(OAc)2 (5 mol%), XPhos (10 mol%)",
        "K3PO4 (2.0 equiv), THF/H2O (4:1)\n80 °C, 12 h",
        "HCl (1 M), MeOH, 25 °C",
    ];
    let formatted = format_hanging_indent_conditions(&steps);
    assert!(formatted.starts_with("1. Pd(OAc)2"));
    assert!(formatted.contains("\n2. K3PO4"));
    assert!(formatted.contains("\n   80 °C, 12 h"));
    assert!(formatted.contains("\n3. HCl"));

    let mut arrow1 = ReactionArrowSpec {
        kind: ArrowKind::Straight,
        above_lines: steps.iter().map(|s| (*s).to_owned()).collect(),
        below_lines: vec!["89% yield, 97:3 er".to_owned()],
        hanging_indent: true,
        ..ReactionArrowSpec::default()
    };
    arrow1.min_length_pt = 24.0;

    let arrow2 = ReactionArrowSpec {
        kind: ArrowKind::Straight,
        above_lines: vec![
            "1. DIBAL-H (2.2 equiv)".to_owned(),
            "2. CH2Cl2, -78 °C, 1 h".to_owned(),
            "3. Rochelle salt workup".to_owned(),
        ],
        below_lines: vec!["94%".to_owned()],
        hanging_indent: false,
        ..ReactionArrowSpec::default()
    };

    let row = ReactionRow::new(
        JournalFrame::Acs2Col,
        vec![
            ReactionItem::new("sm", aryl_substrate("Br")).with_caption(RichText::from_markup("**1a**")),
            ReactionItem::new("int", aryl_substrate("CO2Me"))
                .with_caption(RichText::from_markup("**2a**"))
                .with_pin_offset(6.5, -4.0),
            ReactionItem::new("prod", aryl_substrate("CH2OH"))
                .with_caption(RichText::from_markup("**3a**")),
        ],
        vec![arrow1, arrow2],
    );

    let out = row.layout(&style, &mut fonts).expect("layout ReactionRow");
    assert_eq!(out.placed_items.len(), 3);
    assert_eq!(out.arrow_spans.len(), 2);
    // Arrow 1 must auto-stretch well beyond min_length_pt (24 pt) to fit long Pd/XPhos conditions.
    let len1 = (out.arrow_spans[0].1.x - out.arrow_spans[0].0.x).abs();
    assert!(
        len1 > 80.0,
        "expected arrow 1 to stretch for long hanging-indent conditions, got {len1:.2} pt"
    );
    assert!(
        out.all_bonds_match_length(DEFAULT_ACS_BOND_LENGTH_PT, 1e-6),
        "bond lengths must remain strictly invariant at 14.4 pt"
    );
    assert!(
        out.min_item_clearance_pt >= MIN_OPTICAL_CLEARANCE_PT,
        "item clearance {:.2} pt < 1.5 pt",
        out.min_item_clearance_pt
    );

    // Pin preservation check on intermediate `int`.
    let pinned = out.placed_item("int").expect("int placed");
    assert_eq!(pinned.manual_pin_offset, Some((6.5, -4.0)));
    assert!((pinned.placed_origin.x - (pinned.auto_origin.x + 6.5)).abs() < 1e-9);
    assert!((pinned.placed_origin.y - (pinned.auto_origin.y - 4.0)).abs() < 1e-9);

    // Compile full ReactionRow through the authoritative layout compiler and check 0 overlaps.
    out.scene.validate().expect("valid ReactionRow SceneGraph");
    let display = compile_scene(&out.scene, &style, &mut fonts, LayoutOptions::default())
        .expect("compile ReactionRow");
    assert_eq!(display.count_bond_label_overlaps(), 0);
}

#[test]
fn catalytic_cycle_5_intermediates_zero_overlaps_and_instant_reflow_preserves_pins() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();

    // Validate bounds check (3..=10).
    let too_few = CatalyticCycle::new(
        JournalFrame::Acs2Col,
        vec![
            CycleIntermediate::new("a", aryl_substrate("I")),
            CycleIntermediate::new("b", aryl_substrate("OH")),
        ],
    );
    assert_eq!(
        too_few.layout(&style, &mut fonts).unwrap_err(),
        SmartSchemeError::InvalidCycleCount { count: 2 }
    );

    // 5-intermediate catalytic cycle with tangent curved entry/exit byproduct arcs and manual pin.
    let mut cycle = CatalyticCycle::new(
        JournalFrame::Acs2Col,
        vec![
            CycleIntermediate::new("cat_a", aryl_substrate("Br"))
                .with_label(RichText::from_markup("**Int-A**"))
                .with_entry_reagent(RichText::from_markup("Ar–Br")),
            CycleIntermediate::new("cat_b", aryl_substrate("Pd"))
                .with_label(RichText::from_markup("**Int-B**"))
                .with_entry_reagent(RichText::from_markup("R–B(OH)_2")),
            CycleIntermediate::new("cat_c", aryl_substrate("Bpin"))
                .with_label(RichText::from_markup("**Int-C**"))
                .with_exit_byproduct(RichText::from_markup("NaBr"))
                .with_pin_offset(11.25, -7.5),
            CycleIntermediate::new("cat_d", aryl_substrate("OMe"))
                .with_label(RichText::from_markup("**Int-D**"))
                .with_exit_byproduct(RichText::from_markup("Ar–R")),
            CycleIntermediate::new("cat_e", aryl_substrate("CF3"))
                .with_label(RichText::from_markup("**Int-E**")),
        ],
    );
    cycle.center_label = Some(RichText::from_markup("**Pd(0)/L**"));

    let out5 = cycle.layout(&style, &mut fonts).expect("layout 5-node cycle");
    assert_eq!(out5.placed_items.len(), 5);
    assert!(
        out5.min_item_clearance_pt >= MIN_OPTICAL_CLEARANCE_PT,
        "5-node cycle clearance {:.2} pt < 1.5 pt",
        out5.min_item_clearance_pt
    );
    assert!(out5.all_bonds_match_length(DEFAULT_ACS_BOND_LENGTH_PT, 1e-6));
    // 5 main curved catalytic arrows + 2 entry arcs + 2 exit byproduct arcs = 9 arrows.
    assert_eq!(out5.scene.arrows.len(), 9);
    let p5 = out5.placed_item("cat_c").expect("cat_c");
    assert_eq!(p5.manual_pin_offset, Some((11.25, -7.5)));
    assert!((p5.placed_origin.x - (p5.auto_origin.x + 11.25)).abs() < 1e-9);
    assert!((p5.placed_origin.y - (p5.auto_origin.y - 7.5)).abs() < 1e-9);

    out5.scene.validate().expect("valid 5-node cycle scene");
    let disp5 = compile_scene(&out5.scene, &style, &mut fonts, LayoutOptions::default())
        .expect("compile 5-node cycle");
    assert_eq!(disp5.count_bond_label_overlaps(), 0);

    // Instant reflow on INSERT (5 -> 6): `cat_c` manual pin offset is 100% preserved!
    cycle.insert_intermediate(
        2,
        CycleIntermediate::new("cat_ins", aryl_substrate("CN"))
            .with_label(RichText::from_markup("**Int-New**")),
    );
    let out6 = cycle.layout(&style, &mut fonts).expect("layout 6-node cycle");
    assert_eq!(out6.placed_items.len(), 6);
    assert!(out6.min_item_clearance_pt >= MIN_OPTICAL_CLEARANCE_PT);
    assert!(out6.all_bonds_match_length(DEFAULT_ACS_BOND_LENGTH_PT, 1e-6));
    let p6 = out6.placed_item("cat_c").expect("cat_c after insert");
    assert_eq!(p6.manual_pin_offset, Some((11.25, -7.5)));
    assert!((p6.placed_origin.x - (p6.auto_origin.x + 11.25)).abs() < 1e-9);
    assert!((p6.placed_origin.y - (p6.auto_origin.y - 7.5)).abs() < 1e-9);
    // Auto origin moved during reflow while pin offset remained 100% intact.
    assert!((p6.auto_origin.x - p5.auto_origin.x).abs() > 1e-3);

    // Instant reflow on DELETE (6 -> 4): pin still 100% preserved!
    assert!(cycle.remove_intermediate(0).is_some());
    assert!(cycle.remove_intermediate(4).is_some());
    let out4 = cycle.layout(&style, &mut fonts).expect("layout 4-node cycle");
    assert_eq!(out4.placed_items.len(), 4);
    assert!(out4.min_item_clearance_pt >= MIN_OPTICAL_CLEARANCE_PT);
    let p4 = out4.placed_item("cat_c").expect("cat_c after delete");
    assert_eq!(p4.manual_pin_offset, Some((11.25, -7.5)));
    assert!((p4.placed_origin.x - (p4.auto_origin.x + 11.25)).abs() < 1e-9);
    assert!((p4.placed_origin.y - (p4.auto_origin.y - 7.5)).abs() < 1e-9);
}

#[test]
fn scope_grid_12_substrates_reflows_2col_1col_toc_zero_overlaps_invariant_bonds_and_pins() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();

    let subs = [
        ("3a", "OMe", "94%, 95:5 dr"),
        ("3b", "Me", "91%, 92:8 dr"),
        ("3c", "F", "88%, 94:6 dr"),
        ("3d", "Cl", "86%, 91:9 dr"),
        ("3e", "Br", "84%, 90:10 dr"),
        ("3f", "CF3", "79%, 89:11 dr"),
        ("3g", "CN", "82%, 93:7 dr"),
        ("3h", "NO2", "75%, 88:12 dr"),
        ("3i", "CO2Me", "90%, 96:4 dr"),
        ("3j", "OH", "87%, 94:6 dr"),
        ("3k", "NHAc", "85%, 92:8 dr"),
        ("3l", "OTBS", "93%, 97:3 dr"),
    ];

    let entries: Vec<ScopeEntry> = subs
        .iter()
        .enumerate()
        .map(|(idx, &(r, group, cap))| {
            let entry = ScopeEntry::new(
                format!("sub_{r}"),
                aryl_substrate(group),
                format!("@{r}"),
                cap,
            );
            if idx == 4 {
                entry.with_pin_offset(8.0, -5.25)
            } else {
                entry
            }
        })
        .collect();

    let grid = ScopeGrid::new(JournalFrame::Acs2Col, entries);

    // 1. ACS 2-column (7.0 in = 504 pt)
    let out_2col = grid.layout(&style, &mut fonts).expect("layout Acs2Col");
    // 2. ACS 1-column (3.25 in = 234 pt)
    let out_1col = grid
        .reflow_to(JournalFrame::Acs1Col, &style, &mut fonts)
        .expect("reflow Acs1Col");
    // 3. ACS TOC (3.25 x 1.75 in)
    let out_toc = grid
        .reflow_to(JournalFrame::AcsToc, &style, &mut fonts)
        .expect("reflow AcsToc");

    assert!(
        out_2col.columns > out_1col.columns,
        "expected more columns in 2-col ({}) than 1-col ({})",
        out_2col.columns,
        out_1col.columns
    );
    assert_eq!(out_2col.placed_items.len(), 12);
    assert_eq!(out_1col.placed_items.len(), 12);
    assert_eq!(out_toc.placed_items.len(), 12);

    // Verify invariants across ALL three frames (note: check unpinned clearance separately by
    // testing unpinned grid too, and verify pinned offset preservation on `sub_3e`).
    for (tag, out) in [
        ("Acs2Col", &out_2col),
        ("Acs1Col", &out_1col),
        ("AcsToc", &out_toc),
    ] {
        assert_eq!(out.fixed_bond_length_pt, DEFAULT_ACS_BOND_LENGTH_PT);
        assert!(
            out.all_bonds_match_length(DEFAULT_ACS_BOND_LENGTH_PT, 1e-6),
            "{tag}: bond lengths scaled instead of remaining invariant 14.4 pt"
        );
        assert!(
            out.fits_frame_width,
            "{tag}: width {:.2} pt exceeds frame width {:.2} pt",
            out.content_bounds.width(),
            out.frame.width_pt()
        );
        let pinned = out.placed_item("sub_3e").expect("sub_3e present");
        assert_eq!(
            pinned.manual_pin_offset,
            Some((8.0, -5.25)),
            "{tag}: manual pin offset lost during reflow"
        );
        assert!((pinned.placed_origin.x - (pinned.auto_origin.x + 8.0)).abs() < 1e-9);
        assert!((pinned.placed_origin.y - (pinned.auto_origin.y - 5.25)).abs() < 1e-9);

        out.scene.validate().expect("valid ScopeGrid SceneGraph");
        let disp = compile_scene(&out.scene, &style, &mut fonts, LayoutOptions::default())
            .expect("compile ScopeGrid");
        assert_eq!(
            disp.count_bond_label_overlaps(),
            0,
            "{tag}: expected 0 bond/label overlaps"
        );
    }

    // Verify strictly >= 1.5 pt pairwise cell clearance across unpinned 2-col -> 1-col -> TOC.
    let mut unpinned = grid.clone();
    assert!(unpinned.set_pin_offset("sub_3e", None));
    for frame in [
        JournalFrame::Acs2Col,
        JournalFrame::Acs1Col,
        JournalFrame::AcsToc,
        JournalFrame::Angewandte2Col,
        JournalFrame::Slide16x9,
    ] {
        let out = unpinned
            .reflow_to(frame, &style, &mut fonts)
            .expect("unpinned reflow");
        assert!(
            out.min_item_clearance_pt >= MIN_OPTICAL_CLEARANCE_PT,
            "{frame:?}: pairwise cell clearance {:.2} pt < 1.5 pt",
            out.min_item_clearance_pt
        );
    }
}

#[test]
fn retrosynthetic_slash_wavy_cut_and_projection_builders_are_geometrically_exact_and_overlap_free() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();

    // 1. Retrosynthetic disconnection slash perpendicular to bond midpoint.
    let p0 = Point2D::new(0.0, 0.0);
    let p1 = Point2D::new(14.4, 0.0);
    let slash = build_retrosynthetic_disconnection_slash(p0, p1);
    assert!((slash.midpoint.x - 7.2).abs() < 1e-9 && slash.midpoint.y.abs() < 1e-9);
    // Normal is perpendicular to x-axis bond -> (0, 1).
    assert!(slash.normal.0.abs() < 1e-9 && (slash.normal.1 - 1.0).abs() < 1e-9);
    assert_eq!(slash.segments.len(), 24);
    assert_eq!(slash.to_display_lines(0.75, 0xC81E_32FF).len(), 24);
    assert_eq!(
        slash
            .to_display_vector_path("retro_1", 0.75, 0xC81E_32FF)
            .verbs
            .len(),
        25
    );

    // 2. Wavy-cut attachment bond for SAR / R-group tables.
    let cut = build_wavy_cut_attachment_bond(Point2D::new(0.0, 0.0), Point2D::new(0.0, 14.4));
    assert_eq!(cut.bond_start, Point2D::new(0.0, 0.0));
    assert_eq!(cut.bond_end, Point2D::new(0.0, 14.4));
    assert!((cut.wave.midpoint.y - 14.4).abs() < 1e-9);
    // Bond along +y -> perpendicular wavy cut runs along (-1, 0).
    assert!((cut.wave.normal.0.abs() - 1.0).abs() < 1e-9 && cut.wave.normal.1.abs() < 1e-9);
    assert_eq!(cut.to_display_lines(0.65, 0x0000_00FF).len(), 21);
    assert_eq!(
        cut.to_display_vector_path("sar_1", 0.65, 0x0000_00FF)
            .verbs
            .len(),
        23
    );

    // 3. Newman projections (both staggered and eclipsed) compile with 0 overlaps.
    for staggered in [true, false] {
        let newman = build_newman_projection(["Me", "H", "OH"], ["Et", "H", "Br"], staggered);
        newman.validate().expect("valid Newman SceneGraph");
        assert_eq!(newman.shapes.len(), 1, "expected rear carbon circle");
        assert_eq!(newman.bonds.len(), 6, "expected 3 front + 3 back spokes");
        let d = compile_scene(&newman, &style, &mut fonts, LayoutOptions::default())
            .expect("compile Newman projection");
        assert_eq!(
            d.count_bond_label_overlaps(),
            0,
            "Newman (staggered={staggered}) must have 0 overlaps"
        );
    }

    // 4. Haworth pyranose (alpha-D-glucopyranose) compiles with 0 overlaps and perspective bonds.
    let haworth = build_haworth_pyranose(&[
        ("H", "OH"),    // C1 (alpha)
        ("H", "OH"),    // C2
        ("OH", "H"),    // C3
        ("H", "OH"),    // C4
        ("CH2OH", "H"), // C5
    ]);
    haworth.validate().expect("valid Haworth SceneGraph");
    assert_eq!(
        haworth
            .bonds
            .iter()
            .filter(|b| b.stereo == BondStereo::SolidWedge)
            .count(),
        2
    );
    assert_eq!(haworth.bonds.iter().filter(|b| b.bold).count(), 1);
    let dh = compile_scene(&haworth, &style, &mut fonts, LayoutOptions::default())
        .expect("compile Haworth pyranose");
    assert_eq!(dh.count_bond_label_overlaps(), 0);

    // 5. Fischer projection (D-glucose) compiles with 0 overlaps and exact 14.4 pt bonds.
    let fischer = build_fischer_projection(&FischerSubstituents {
        top: "CHO",
        bottom: "CH2OH",
        centers: &[("H", "OH"), ("OH", "H"), ("H", "OH"), ("H", "OH")],
    });
    fischer.validate().expect("valid Fischer SceneGraph");
    assert_eq!(fischer.bonds.len(), 13); // 5 vertical + 8 horizontal
    let df = compile_scene(&fischer, &style, &mut fonts, LayoutOptions::default())
        .expect("compile Fischer projection");
    assert_eq!(df.count_bond_label_overlaps(), 0);
}

//! Wedge integrity regression tests for `chem-layout`:
//! verifies that `emit_solid_wedge` never silently drops a `BondStereo::SolidWedge` stereobond
//! under dense or bulky superatom/heteroatom labels, crowded quaternary stereocenters, short
//! bonds, or conformational/bridged templates (`chair`, `chair_flipped`, `boat`, `norbornane`,
//! `bicyclo_222`, `bicyclo_321`, `cis_decalin`).

use std::path::PathBuf;

use chem_layout::{FontRegistry, LayoutOptions, compile_scene, median_bond_length_pt};
use chem_model::templates::build_template_scene;
use chem_model::{
    AtomId, BondId, BondOrder, BondStereo, JournalStyle, SceneAtom, SceneBond, SceneGraph,
    SuperatomGroup, SuperatomId, SuperatomSubgraph, load_styles_dir,
};

fn acs_style() -> JournalStyle {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let styles = load_styles_dir(&root.join("styles")).expect("load styles");
    styles["acs_journal_14_4pt"].clone()
}

fn dummy_superatom(id: u64, attach: AtomId, formula: &str) -> SuperatomGroup {
    SuperatomGroup {
        id: SuperatomId(id),
        attachment_atom: attach,
        display_formula: formula.to_owned(),
        collapsed: true,
        auto_rtl: true,
        internal_subgraph: SuperatomSubgraph {
            atoms: vec![SceneAtom::new(AtomId(1000 + id), "C", 0.0, 0.0)],
            bonds: Vec::new(),
            internal_attachment_atom: AtomId(1000 + id),
        },
    }
}

fn polygon_unsigned_area(pts: &[[f32; 2]]) -> f64 {
    if pts.len() < 3 {
        return 0.0;
    }
    let mut sum = 0.0_f64;
    for i in 0..pts.len() {
        let a = pts[i];
        let b = pts[(i + 1) % pts.len()];
        sum += f64::from(a[0]) * f64::from(b[1]) - f64::from(b[0]) * f64::from(a[1]);
    }
    0.5 * sum.abs()
}

#[test]
fn dense_bulky_labels_and_short_bonds_never_drop_solid_wedges() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();

    // Case 1: Two huge superatom labels (`NHFmoc` and `OTBDPS`) at both endpoints of a short
    // horizontal stereobond (previously `t1 <= t0` / `a_trim == b_trim` dropped the wedge!).
    let mut short_bulky = SceneGraph::new(&style.id);
    let mut a1 = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
    a1.label_override = Some("FmocHN".to_owned());
    let a2 = SceneAtom::new(AtomId(2), "*", 9.5, 0.0);
    short_bulky.atoms.extend([a1, a2]);
    let mut w1 = SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single);
    w1.stereo = BondStereo::SolidWedge;
    short_bulky.bonds.push(w1);
    short_bulky
        .superatoms
        .push(dummy_superatom(1, AtomId(2), "OTBDPS"));

    let disp_short = compile_scene(&short_bulky, &style, &mut fonts, LayoutOptions::default())
        .expect("compile short bulky wedge scene");
    assert_eq!(
        disp_short.polygons.len(),
        1,
        "short stereobond between bulky labels must never be dropped"
    );
    assert_eq!(disp_short.polygons[0].points.len(), 4);
    assert!(
        polygon_unsigned_area(&disp_short.polygons[0].points) > 0.5,
        "clamped wedge polygon must retain visible positive area"
    );

    // Case 2: Crowded quaternary chiral center surrounded by 4 bulky substituents + flanking
    // spectator labels forcing `end_scale` backoff past the old `< 0.2` / 8-step drop threshold.
    let mut crowded = SceneGraph::new(&style.id);
    crowded.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    let dirs: [(f64, &str, BondStereo); 4] = [
        (25.0, "CO2tBu", BondStereo::SolidWedge),
        (95.0, "NHFmoc", BondStereo::SolidWedge),
        (185.0, "OTBDPS", BondStereo::HashedWedge),
        (295.0, "SO2NMe2", BondStereo::SolidWedge),
    ];
    for (idx, (deg, formula, stereo)) in dirs.into_iter().enumerate() {
        let aid = AtomId((idx + 2) as u64);
        let rad = deg.to_radians();
        crowded
            .atoms
            .push(SceneAtom::new(aid, "*", 12.0 * rad.cos(), 12.0 * rad.sin()));
        let mut b = SceneBond::new(BondId((idx + 1) as u64), AtomId(1), aid, BondOrder::Single);
        b.stereo = stereo;
        crowded.bonds.push(b);
        crowded
            .superatoms
            .push(dummy_superatom((idx + 1) as u64, aid, formula));
    }
    // Add flanking bulky heteroatom labels right alongside the wedge tips to trigger dense backoff.
    for (idx, (x, y, lbl)) in [
        (7.5, 4.0, "N(iPr)2"),
        (-1.5, 8.0, "CF3SO2"),
        (4.5, -7.5, "P(tBu)3"),
    ]
    .into_iter()
    .enumerate()
    {
        let mut spectator = SceneAtom::new(AtomId((20 + idx) as u64), "N", x, y);
        spectator.label_override = Some(lbl.to_owned());
        crowded.atoms.push(spectator);
    }

    let expected_solid_wedges = crowded
        .bonds
        .iter()
        .filter(|b| b.stereo == BondStereo::SolidWedge)
        .count();
    let disp_crowded = compile_scene(&crowded, &style, &mut fonts, LayoutOptions::default())
        .expect("compile crowded quaternary stereocenter");
    assert_eq!(
        disp_crowded.polygons.len(),
        expected_solid_wedges,
        "expected 0 dropped solid wedges under dense bulky labels (got {} of {})",
        disp_crowded.polygons.len(),
        expected_solid_wedges
    );
    for (i, poly) in disp_crowded.polygons.iter().enumerate() {
        assert_eq!(poly.points.len(), 4, "wedge #{i} must have 4 vertices");
        let area = polygon_unsigned_area(&poly.points);
        assert!(
            area > 0.5,
            "wedge #{i} must have non-degenerate tapered area, got {area}"
        );
        // Verify taper: wide end (vertices 1..2) wider than narrow tip (vertices 0 & 3).
        let tip_w = (poly.points[0][0] - poly.points[3][0])
            .hypot(poly.points[0][1] - poly.points[3][1]);
        let end_w = (poly.points[1][0] - poly.points[2][0])
            .hypot(poly.points[1][1] - poly.points[2][1]);
        assert!(
            end_w > tip_w + 0.2,
            "wedge #{i} must remain visibly tapered (tip_w={tip_w}, end_w={end_w})"
        );
    }
}

#[test]
fn conformational_and_bridged_templates_compile_at_acs_14_4pt_with_all_wedges_intact() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();

    for id in [
        "chair",
        "chair_flipped",
        "boat",
        "norbornane",
        "bicyclo_222",
        "bicyclo_321",
        "cis_decalin",
    ] {
        let scene = build_template_scene(id)
            .unwrap_or_else(|| panic!("template `{id}` must provide an ACS 14.4 pt SceneGraph"));
        scene
            .validate()
            .unwrap_or_else(|e| panic!("template `{id}` failed SceneGraph validation: {e}"));

        let median = median_bond_length_pt(&scene).expect("median bond length");
        assert!(
            (median - 14.4).abs() < 0.01,
            "template `{id}` median bond length {median:.4} pt deviates from ACS 14.4 pt"
        );

        let solid_wedge_count = scene
            .bonds
            .iter()
            .filter(|b| b.stereo == BondStereo::SolidWedge)
            .count();
        assert!(
            solid_wedge_count >= 2,
            "template `{id}` should carry conformational/stereochemical wedges"
        );

        if matches!(id, "norbornane" | "bicyclo_222" | "bicyclo_321") {
            assert!(
                scene
                    .bonds
                    .iter()
                    .any(|b| b.stereo == BondStereo::FrontUndercut),
                "bridged bicyclic template `{id}` must use FrontUndercut crossing halo"
            );
        }

        let display = compile_scene(&scene, &style, &mut fonts, LayoutOptions::default())
            .unwrap_or_else(|e| panic!("compile_scene failed on template `{id}`: {e}"));
        assert_eq!(
            display.polygons.len(),
            solid_wedge_count,
            "template `{id}` dropped solid wedges"
        );
        assert_eq!(
            display.count_bond_label_overlaps(),
            0,
            "template `{id}` must have 0 bond/label ink overlaps"
        );
    }
}

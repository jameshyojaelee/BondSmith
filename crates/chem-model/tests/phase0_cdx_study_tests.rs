//! Phase 0 integration tests for `chem-model`:
//! - Lossless binary `.cdx` & `.cdxml` enhanced stereochemistry (`ABS`, `OR1`, `AND2`) via
//!   standard `0x0435` / `0x0436` properties (never degrading `OR`/`AND` to `ABS`).
//! - Graceful Markush variable-attachment & η⁵-organometallic ring-crossing `.cdx`/`.cdxml`
//!   interchange with `CdxCompatReport` warnings.
//! - `OBJ_REACTION_STEP` reactant/product/agent link round-trips, `NoReaction` / `Dashed` /
//!   `UnequalEquilibrium` / `Convergent` arrows, rectangle/oval/arc/TS/charged brackets, and
//!   multi-attachment linker (`-OCH2-`) preservation.
//! - Tag-preserving SAR `.sdf` (`IC50`, `Batch_ID`, `ELN_ID`, `Purity`) import & study export.
//! - Multi-compound `export_study_nmredata_sdf` exporting ALL compounds in a `Study` with
//!   per-record SHA-256 provenance verification.
//! - `StudyDAG` primitives: `CharacterizationRecord` strict `hrms_verified` (`|delta_ppm| <= 5.0`),
//!   `SpectrumViewState`, ALCOA+ hash-chained `ProvenanceEntry` JSONL, `@ref{cmpd_id}` symbolic
//!   resolution & atomic renumbering, and Parent+Salt (`1.4 equiv TFA`) stoichiometry.
//! - ACS `14.4 pt` conformational & bridged bicyclic templates (`chair`, `chair_flipped`, `boat`,
//!   `norbornane`, `bicyclo_222`, `bicyclo_321`, `cis_decalin`).
//! - `apply_mechanism_step` auto-Kekulization of RDKit `BondOrder::Aromatic` rings ($S_E\text{Ar}$ /
//!   $S_N\text{Ar}$) and clearing of stale `SolidWedge`/`HashedWedge` stereo on planarized $sp^2$
//!   intermediates.

use std::collections::BTreeMap;

use uuid::Uuid;

use chem_model::cdx::{export_cdx, export_cdx_with_report, import_cdx, import_cdx_with_report};
use chem_model::chem_ext::{EnhancedStereoGroup, EnhancedStereoKind};
use chem_model::export::{
    ExportError, export_cdxml, export_mol_v2000, export_sdf_with_properties, export_study_sdf,
    scene_enhanced_stereo, scene_multi_attachment_linkers, set_scene_enhanced_stereo,
};
use chem_model::import::{
    import_cdxml, import_sdf, import_sdf_compounds, import_sdf_with_properties,
};
use chem_model::mechanism::{
    ArrowElectronKind, ElectronSink, ElectronSource, MechanismArrow, apply_mechanism_step,
};
use chem_model::nmredata::{
    NmreDataNucleus, export_study_nmredata_sdf, import_nmredata_sdf_multi,
    verify_nmredata_provenance,
};
use chem_model::scheme::{
    ExtendedArrowKind, ExtendedSchemeShape, ExtendedShapeKind, scene_extended_arrow_kinds,
    scene_extended_shapes, set_arrow_extended_kind, set_scene_extended_shapes,
};
use chem_model::stoich::{
    StoichRole, calculate_scene_formula, compute_compound_masses, compute_parent_salt_masses,
    compute_stoichiometry, stoich_row_from_compound,
};
use chem_model::study::{
    CharacterizationRecord, SaltForm, SpectrumInsetWindow, SpectrumViewState,
    append_provenance_jsonl, parse_provenance_jsonl, verify_provenance_chain,
};
use chem_model::templates::{build_template_scene, get_template};
use chem_model::{
    ArrowId, ArrowKind, AssignmentLink, AssignmentProvenance, AtomId, BondId, BondOrder,
    BondStereo, ChemTargetId, Compound, CompoundMetadata, DEFAULT_STYLE_ID, DspRecipe, HSlot,
    MultipletRecord, Point2D, RichText, RingCrossingBond, SceneAtom, SceneBond, SceneGraph,
    SchemeArrow, SchemeShape, SchemeShapeKind, ShapeId, SpectralTargetId, SpectrumMeta,
    SpectrumRecord, Study, TextAlign, TextBox, TextBoxId, sha256_hex,
};

fn contains_subslice(haystack: &[u8], needle: &[u8]) -> bool {
    haystack.windows(needle.len()).any(|w| w == needle)
}

fn regular_polygon_ring(
    scene: &mut SceneGraph,
    n: usize,
    first_atom_id: u64,
    first_bond_id: u64,
    center: Point2D,
    bond_len_pt: f64,
    order: BondOrder,
) -> Vec<AtomId> {
    let radius = bond_len_pt / (2.0 * (std::f64::consts::PI / n as f64).sin());
    let mut ids = Vec::with_capacity(n);
    for k in 0..n {
        let theta = std::f64::consts::FRAC_PI_2 + 2.0 * std::f64::consts::PI * (k as f64) / (n as f64);
        let id = AtomId(first_atom_id + k as u64);
        scene.atoms.push(SceneAtom::new(
            id,
            "C",
            center.x + radius * theta.cos(),
            center.y + radius * theta.sin(),
        ));
        ids.push(id);
    }
    for k in 0..n {
        let next = (k + 1) % n;
        scene.bonds.push(SceneBond::new(
            BondId(first_bond_id + k as u64),
            ids[k],
            ids[next],
            order,
        ));
    }
    ids
}

// =================================================================================================
// 1. Lossless `.cdx` & `.cdxml` Enhanced Stereochemistry (`ABS` / `OR1` / `AND2`)
// =================================================================================================

#[test]
fn cdx_and_cdxml_enhanced_stereochemistry_roundtrip_preserves_abs_or_and_groups() {
    // 4-stereocenter polyol chain with ABS (a_2), OR1 racemic pair (a_4, a_5), and AND2 epimer (a_7).
    let mut scene = SceneGraph::new(DEFAULT_STYLE_ID);
    let backbone = [
        (1, "C", 0.0, 0.0),
        (2, "C", 12.47, 7.2),
        (3, "C", 24.94, 0.0),
        (4, "C", 37.41, 7.2),
        (5, "C", 49.88, 0.0),
        (6, "C", 62.35, 7.2),
        (7, "C", 74.82, 0.0),
        (8, "C", 87.29, 7.2),
        // Stereogenic substituents
        (9, "O", 12.47, 21.6),
        (10, "O", 37.41, 21.6),
        (11, "O", 49.88, -14.4),
        (12, "F", 74.82, -14.4),
    ];
    for (id, el, x, y) in backbone {
        scene.atoms.push(SceneAtom::new(AtomId(id), el, x, y));
    }
    for i in 1..=7u64 {
        scene.bonds.push(SceneBond::new(
            BondId(i),
            AtomId(i),
            AtomId(i + 1),
            BondOrder::Single,
        ));
    }
    let mut b_abs = SceneBond::new(BondId(8), AtomId(2), AtomId(9), BondOrder::Single);
    b_abs.stereo = BondStereo::SolidWedge;
    let mut b_or_a = SceneBond::new(BondId(9), AtomId(4), AtomId(10), BondOrder::Single);
    b_or_a.stereo = BondStereo::SolidWedge;
    let mut b_or_b = SceneBond::new(BondId(10), AtomId(5), AtomId(11), BondOrder::Single);
    b_or_b.stereo = BondStereo::HashedWedge;
    let mut b_and = SceneBond::new(BondId(11), AtomId(7), AtomId(12), BondOrder::Single);
    b_and.stereo = BondStereo::SolidWedge;
    scene.bonds.extend([b_abs, b_or_a, b_or_b, b_and]);

    let expected_groups = vec![
        EnhancedStereoGroup {
            kind: EnhancedStereoKind::Abs,
            atom_ids: vec![AtomId(2)],
        },
        EnhancedStereoGroup {
            kind: EnhancedStereoKind::Or { group_id: 1 },
            atom_ids: vec![AtomId(4), AtomId(5)],
        },
        EnhancedStereoGroup {
            kind: EnhancedStereoKind::And { group_id: 2 },
            atom_ids: vec![AtomId(7)],
        },
    ];
    set_scene_enhanced_stereo(&mut scene, &expected_groups);

    // Binary CDX export + wire-format verification (`0x0435` and `0x0436` tags).
    let (cdx_bytes, export_report) =
        export_cdx_with_report(&scene).expect("export enhanced stereo CDX");
    assert!(cdx_bytes.starts_with(b"VjCD0100"));
    assert_eq!(export_report.enhanced_stereo_atoms, 4);
    assert!(
        contains_subslice(&cdx_bytes, &0x0435u16.to_le_bytes()),
        "CDX stream must contain kCDXProp_Atom_EnhancedStereoType (0x0435)"
    );
    assert!(
        contains_subslice(&cdx_bytes, &0x0436u16.to_le_bytes()),
        "CDX stream must contain kCDXProp_Atom_EnhancedStereoGroupNum (0x0436)"
    );
    // Backwards-compatible `export_cdx` produces identical bytes.
    assert_eq!(export_cdx(&scene).expect("export_cdx"), cdx_bytes);

    let (reimported, import_report) =
        import_cdx_with_report(&cdx_bytes).expect("import enhanced stereo CDX");
    assert_eq!(import_report.enhanced_stereo_atoms, 4);
    assert_eq!(scene_enhanced_stereo(&reimported), expected_groups);
    assert_eq!(
        scene_enhanced_stereo(&import_cdx(&cdx_bytes).expect("import_cdx")),
        expected_groups
    );

    // CDXML round-trip must also preserve ABS, OR1, and AND2 losslessly.
    let cdxml = export_cdxml(&scene).expect("export enhanced stereo CDXML");
    assert!(cdxml.contains("EnhancedStereoType=\"Absolute\""));
    assert!(cdxml.contains("EnhancedStereoType=\"Or\""));
    assert!(cdxml.contains("EnhancedStereoGroupNum=\"1\""));
    assert!(cdxml.contains("EnhancedStereoType=\"And\""));
    assert!(cdxml.contains("EnhancedStereoGroupNum=\"2\""));

    let from_cdxml = import_cdxml(&cdxml).expect("import enhanced stereo CDXML");
    assert_eq!(scene_enhanced_stereo(&from_cdxml), expected_groups);
}

// =================================================================================================
// 2. Markush Variable-Attachment & η-Organometallic Ring-Crossing Bonds + `CdxCompatReport`
// =================================================================================================

#[test]
fn cdx_compat_report_gracefully_exports_and_restores_markush_and_haptic_organometallics() {
    // Part A: Markush variable-attachment `-R` on a phenyl ring.
    let mut markush = SceneGraph::new(DEFAULT_STYLE_ID);
    let ring_ids = regular_polygon_ring(
        &mut markush,
        6,
        1,
        1,
        Point2D::new(0.0, 0.0),
        14.4,
        BondOrder::Aromatic,
    );
    markush.atoms.push(SceneAtom::new(AtomId(7), "R", 28.8, 0.0));
    markush.ring_crossing_bonds.push(RingCrossingBond {
        id: BondId(101),
        ring_atom_ids: ring_ids.clone(),
        external_atom: AtomId(7),
        order: BondOrder::Single,
        color: None,
    });
    markush.validate().expect("valid Markush scene");

    // CTfile V2000 still properly rejects variable ring-crossing bonds, whereas CDX & CDXML succeed!
    assert!(matches!(
        export_mol_v2000(&markush),
        Err(ExportError::UnsupportedFeature(_))
    ));

    let (markush_cdx, markush_exp_rep) =
        export_cdx_with_report(&markush).expect("Markush CDX export succeeds");
    assert_eq!(markush_exp_rep.ring_crossing_bonds, 1);
    assert!(
        markush_exp_rep
            .warnings
            .iter()
            .any(|w| w.code == "ring_crossing_markush_attachment"),
        "expected ring_crossing_markush_attachment warning, got {:?}",
        markush_exp_rep.warnings
    );

    let (markush_rt, markush_imp_rep) =
        import_cdx_with_report(&markush_cdx).expect("Markush CDX import succeeds");
    assert_eq!(markush_imp_rep.ring_crossing_bonds, 1);
    assert_eq!(
        markush_rt.atoms.len(),
        7,
        "synthetic MultiAttachment node must not leak into SceneGraph atoms"
    );
    assert_eq!(markush_rt.ring_crossing_bonds.len(), 1);
    assert_eq!(markush_rt.ring_crossing_bonds[0].ring_atom_ids.len(), 6);
    assert_eq!(markush_rt.ring_crossing_bonds[0].external_atom, AtomId(7));

    let markush_cdxml = export_cdxml(&markush).expect("Markush CDXML export");
    assert!(markush_cdxml.contains("NodeType=\"MultiAttachment\""));
    let markush_from_xml = import_cdxml(&markush_cdxml).expect("Markush CDXML import");
    assert_eq!(markush_from_xml.atoms.len(), 7);
    assert_eq!(markush_from_xml.ring_crossing_bonds.len(), 1);

    // Part B: η⁵-organometallic Cp–Fe half-sandwich complex.
    let mut haptic = SceneGraph::new(DEFAULT_STYLE_ID);
    let cp_ids = regular_polygon_ring(
        &mut haptic,
        5,
        1,
        1,
        Point2D::new(0.0, 18.0),
        14.4,
        BondOrder::Aromatic,
    );
    haptic
        .atoms
        .push(SceneAtom::new(AtomId(6), "Fe", 0.0, -4.0));
    haptic.ring_crossing_bonds.push(RingCrossingBond {
        id: BondId(201),
        ring_atom_ids: cp_ids,
        external_atom: AtomId(6),
        order: BondOrder::Single,
        color: None,
    });
    haptic.validate().expect("valid haptic Cp-Fe scene");

    let (haptic_cdx, haptic_exp_rep) =
        export_cdx_with_report(&haptic).expect("haptic Cp-Fe CDX export succeeds");
    assert_eq!(haptic_exp_rep.ring_crossing_bonds, 1);
    assert!(
        haptic_exp_rep
            .warnings
            .iter()
            .any(|w| w.code == "ring_crossing_haptic_dative"),
        "expected ring_crossing_haptic_dative warning, got {:?}",
        haptic_exp_rep.warnings
    );
    // Verify dative bond order `0x1000` is present in raw CDX bytes for η-coordination.
    assert!(contains_subslice(&haptic_cdx, &0x1000u16.to_le_bytes()));

    let (haptic_rt, haptic_imp_rep) =
        import_cdx_with_report(&haptic_cdx).expect("haptic Cp-Fe CDX import succeeds");
    assert_eq!(haptic_imp_rep.ring_crossing_bonds, 1);
    assert_eq!(haptic_rt.atoms.len(), 6);
    assert_eq!(haptic_rt.ring_crossing_bonds.len(), 1);
    let fe_id = haptic_rt
        .atoms
        .iter()
        .find(|a| a.element == "Fe")
        .expect("Fe atom")
        .id;
    assert_eq!(haptic_rt.ring_crossing_bonds[0].external_atom, fe_id);
}

// =================================================================================================
// 3. `OBJ_REACTION_STEP`, Extended Arrows, Graphics & Multi-Attachment Linkers
// =================================================================================================

#[test]
fn cdx_reaction_step_extended_arrows_shapes_and_multi_attachment_linkers_roundtrip() {
    let mut scheme = SceneGraph::new(DEFAULT_STYLE_ID);
    // Reactant (left of arrow: x = -50..-35.6)
    scheme
        .atoms
        .push(SceneAtom::new(AtomId(1), "C", -50.0, 0.0));
    scheme
        .atoms
        .push(SceneAtom::new(AtomId(2), "Br", -35.6, 0.0));
    scheme
        .bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));

    // Catalyst agent molecule positioned above the arrow shaft (x = 0, y = 20)
    scheme
        .atoms
        .push(SceneAtom::new(AtomId(3), "Pd", 0.0, 20.0));

    // Product (right of arrow: x = 45..59.4)
    scheme
        .atoms
        .push(SceneAtom::new(AtomId(4), "C", 45.0, 0.0));
    scheme
        .atoms
        .push(SceneAtom::new(AtomId(5), "O", 59.4, 0.0));
    scheme
        .bonds
        .push(SceneBond::new(BondId(2), AtomId(4), AtomId(5), BondOrder::Single));

    // Primary arrow (NoReaction crossed-out) + Dashed + UnequalEquilibrium + Convergent arrows.
    scheme.arrows.push(SchemeArrow {
        id: ArrowId(1),
        kind: ArrowKind::Straight,
        start: Point2D::new(-20.0, 0.0),
        end: Point2D::new(25.0, 0.0),
        control: None,
        color: None,
        width_pt: Some(0.8),
        fill_hex: None,
        above_label: Some(RichText::from_markup("Pd(PPh_3)_4")),
        below_label: Some(RichText::from_markup("THF, 80 °C")),
        above_offset_pt: 0.0,
        below_offset_pt: 0.0,
    });
    scheme.arrows.push(SchemeArrow {
        id: ArrowId(2),
        kind: ArrowKind::Straight,
        start: Point2D::new(-20.0, -35.0),
        end: Point2D::new(25.0, -35.0),
        control: None,
        color: None,
        width_pt: None,
        fill_hex: None,
        above_label: None,
        below_label: None,
        above_offset_pt: 0.0,
        below_offset_pt: 0.0,
    });
    scheme.arrows.push(SchemeArrow {
        id: ArrowId(3),
        kind: ArrowKind::Equilibrium,
        start: Point2D::new(-20.0, -60.0),
        end: Point2D::new(25.0, -60.0),
        control: None,
        color: None,
        width_pt: None,
        fill_hex: None,
        above_label: None,
        below_label: None,
        above_offset_pt: 0.0,
        below_offset_pt: 0.0,
    });
    scheme.arrows.push(SchemeArrow {
        id: ArrowId(4),
        kind: ArrowKind::Straight,
        start: Point2D::new(-20.0, -85.0),
        end: Point2D::new(25.0, -85.0),
        control: None,
        color: None,
        width_pt: None,
        fill_hex: None,
        above_label: None,
        below_label: None,
        above_offset_pt: 0.0,
        below_offset_pt: 0.0,
    });
    set_arrow_extended_kind(&mut scheme, ArrowId(1), ExtendedArrowKind::NoReaction);
    set_arrow_extended_kind(&mut scheme, ArrowId(2), ExtendedArrowKind::Dashed);
    set_arrow_extended_kind(
        &mut scheme,
        ArrowId(3),
        ExtendedArrowKind::UnequalEquilibrium,
    );
    set_arrow_extended_kind(&mut scheme, ArrowId(4), ExtendedArrowKind::Convergent);

    // Graphic shapes + Extended TransitionStateBracket & ChargedBracket.
    scheme.shapes.push(SchemeShape {
        id: ShapeId(1),
        kind: SchemeShapeKind::CalloutBox {
            min: Point2D::new(-60.0, -15.0),
            max: Point2D::new(70.0, 35.0),
            stroke_hex: "#1f2937".to_owned(),
            fill_hex: None,
            stroke_width_pt: 0.75,
            corner_radius_pt: 4.0,
            top_badge: None,
        },
    });
    scheme.shapes.push(SchemeShape {
        id: ShapeId(2),
        kind: SchemeShapeKind::ArcBracket {
            center: Point2D::new(0.0, 0.0),
            radius_pt: 18.0,
            start_deg: -45.0,
            end_deg: 45.0,
            stroke_hex: "#000000".to_owned(),
            stroke_width_pt: 0.75,
        },
    });
    let ext_brackets = vec![
        ExtendedSchemeShape {
            id: ShapeId(3),
            kind: ExtendedShapeKind::TransitionStateBracket {
                min: Point2D::new(40.0, -10.0),
                max: Point2D::new(65.0, 10.0),
                stroke_hex: "#000000".to_owned(),
                stroke_width_pt: 0.75,
                dagger_label: "‡".to_owned(),
            },
        },
        ExtendedSchemeShape {
            id: ShapeId(4),
            kind: ExtendedShapeKind::ChargedBracket {
                min: Point2D::new(-55.0, -10.0),
                max: Point2D::new(-30.0, 10.0),
                charge_label: "+".to_owned(),
                stroke_hex: "#000000".to_owned(),
                stroke_width_pt: 0.75,
            },
        },
    ];
    set_scene_extended_shapes(&mut scheme, &ext_brackets);
    scheme.text_boxes.push(TextBox {
        id: TextBoxId(1),
        pos: Point2D::new(-43.0, -12.0),
        content: RichText::plain("1a"),
        font_size_pt: 10.0,
        align: TextAlign::Center,
        bg_fill_hex: None,
        padding_pt: 0.0,
    });

    let (cdx, exp_rep) = export_cdx_with_report(&scheme).expect("export scheme CDX");
    assert!(exp_rep.reaction_steps >= 1);
    assert_eq!(exp_rep.graphic_shapes, 4);
    // Verify `OBJ_REACTION_STEP` (`0x800E`), `PROP_ARROW_NOGO` (`0x0A38`), and
    // `PROP_ARROW_EQUILIBRIUM_RATIO` (`0x0A32`) tags in raw wire stream.
    assert!(contains_subslice(&cdx, &0x800Eu16.to_le_bytes()));
    assert!(contains_subslice(&cdx, &0x0A38u16.to_le_bytes()));
    assert!(contains_subslice(&cdx, &0x0A32u16.to_le_bytes()));

    let (rt, imp_rep) = import_cdx_with_report(&cdx).expect("import scheme CDX");
    assert_eq!(imp_rep.reaction_steps, exp_rep.reaction_steps);
    let primary_step = imp_rep
        .reaction_step_links
        .iter()
        .find(|s| s.arrow_id == Some(ArrowId(1)))
        .expect("primary reaction step link");
    assert_eq!(primary_step.reactant_atoms, vec![AtomId(1), AtomId(2)]);
    assert_eq!(primary_step.product_atoms, vec![AtomId(4), AtomId(5)]);
    assert_eq!(primary_step.above_agent_atoms, vec![AtomId(3)]);

    let rt_ext_arrows = scene_extended_arrow_kinds(&rt);
    assert_eq!(
        rt_ext_arrows.get(&ArrowId(1)),
        Some(&ExtendedArrowKind::NoReaction)
    );
    assert_eq!(
        rt_ext_arrows.get(&ArrowId(2)),
        Some(&ExtendedArrowKind::Dashed)
    );
    assert_eq!(
        rt_ext_arrows.get(&ArrowId(3)),
        Some(&ExtendedArrowKind::UnequalEquilibrium)
    );
    assert_eq!(
        rt_ext_arrows.get(&ArrowId(4)),
        Some(&ExtendedArrowKind::Convergent)
    );
    assert_eq!(rt.shapes.len(), 2);
    assert_eq!(scene_extended_shapes(&rt).len(), 2);

    // Foreign CDX containing an Oval graphic (`GRAPHIC_OVAL = 3`) and a 2-attachment `-OCH2-` linker.
    let foreign_cdx = build_foreign_cdx_with_oval_and_multi_linker();
    let (foreign_scene, foreign_rep) =
        import_cdx_with_report(&foreign_cdx).expect("import foreign oval + multi-linker CDX");
    assert_eq!(foreign_rep.multi_attachment_linkers, 1);
    assert!(
        foreign_rep
            .warnings
            .iter()
            .any(|w| w.code == "oval_graphic_imported")
    );
    assert_eq!(foreign_scene.shapes.len(), 1);
    let linkers = scene_multi_attachment_linkers(&foreign_scene);
    assert_eq!(linkers.len(), 1);
    assert_eq!(linkers[0].label, "OCH2");
    assert_eq!(linkers[0].atoms.len(), 2);
    assert_eq!(linkers[0].attachment_atoms.len(), 2);

    // Re-export and re-import the multi-attachment linker scene: internal O-C subgraph survives!
    let (re_cdx, re_exp_rep) =
        export_cdx_with_report(&foreign_scene).expect("re-export multi-linker CDX");
    assert_eq!(re_exp_rep.multi_attachment_linkers, 1);
    let (re_scene, re_imp_rep) =
        import_cdx_with_report(&re_cdx).expect("re-import multi-linker CDX");
    assert_eq!(re_imp_rep.multi_attachment_linkers, 1);
    let re_linkers = scene_multi_attachment_linkers(&re_scene);
    assert_eq!(re_linkers.len(), 1);
    assert_eq!(re_linkers[0].atoms.len(), 2);
    assert_eq!(re_linkers[0].bonds.len(), 1);
    assert_eq!(re_linkers[0].attachment_atoms.len(), 2);
}

fn push_cdx_prop(buf: &mut Vec<u8>, tag: u16, payload: &[u8]) {
    buf.extend_from_slice(&tag.to_le_bytes());
    buf.extend_from_slice(&(payload.len() as u16).to_le_bytes());
    buf.extend_from_slice(payload);
}

fn push_cdx_obj_begin(buf: &mut Vec<u8>, tag: u16, id: u32) {
    buf.extend_from_slice(&tag.to_le_bytes());
    buf.extend_from_slice(&id.to_le_bytes());
}

fn push_cdx_end(buf: &mut Vec<u8>) {
    buf.extend_from_slice(&0u16.to_le_bytes());
}

fn cdx_pt(x: f64, y_down: f64) -> [u8; 8] {
    let mut out = [0u8; 8];
    let yf = (y_down * 65_536.0).round() as i32;
    let xf = (x * 65_536.0).round() as i32;
    out[..4].copy_from_slice(&yf.to_le_bytes());
    out[4..].copy_from_slice(&xf.to_le_bytes());
    out
}

fn build_foreign_cdx_with_oval_and_multi_linker() -> Vec<u8> {
    let mut cdx = Vec::new();
    cdx.extend_from_slice(b"VjCD0100");
    cdx.extend_from_slice(&[0x04, 0x03, 0x02, 0x01]);
    cdx.extend_from_slice(&[0u8; 10]);
    push_cdx_obj_begin(&mut cdx, 0x8000, 0); // Document
    push_cdx_obj_begin(&mut cdx, 0x8001, 1); // Page

    // Fragment with CH3 - [OCH2] - CH3
    push_cdx_obj_begin(&mut cdx, 0x8003, 2); // Fragment
    // Node 10: left C at (20, 50)
    push_cdx_obj_begin(&mut cdx, 0x8004, 10);
    push_cdx_prop(&mut cdx, 0x0200, &cdx_pt(20.0, 50.0));
    push_cdx_prop(&mut cdx, 0x0402, &6u16.to_le_bytes());
    push_cdx_end(&mut cdx);

    // Node 11: multi-attachment Fragment node "OCH2" at (34.4, 50)
    push_cdx_obj_begin(&mut cdx, 0x8004, 11);
    push_cdx_prop(&mut cdx, 0x0200, &cdx_pt(34.4, 50.0));
    push_cdx_prop(&mut cdx, 0x0400, &5u16.to_le_bytes()); // NODE_FRAGMENT
    let mut bond_ord = Vec::new();
    bond_ord.extend_from_slice(&30u32.to_le_bytes());
    bond_ord.extend_from_slice(&31u32.to_le_bytes());
    push_cdx_prop(&mut cdx, 0x0431, &bond_ord); // PROP_BOND_ORDERING
    // Nested inner fragment
    push_cdx_obj_begin(&mut cdx, 0x8003, 20);
    let mut conn_ord = Vec::new();
    conn_ord.extend_from_slice(&23u32.to_le_bytes());
    conn_ord.extend_from_slice(&24u32.to_le_bytes());
    push_cdx_prop(&mut cdx, 0x0505, &conn_ord); // PROP_CONNECTION_ORDER
    // Inner O (21)
    push_cdx_obj_begin(&mut cdx, 0x8004, 21);
    push_cdx_prop(&mut cdx, 0x0200, &cdx_pt(30.0, 50.0));
    push_cdx_prop(&mut cdx, 0x0402, &8u16.to_le_bytes());
    push_cdx_end(&mut cdx);
    // Inner C (22)
    push_cdx_obj_begin(&mut cdx, 0x8004, 22);
    push_cdx_prop(&mut cdx, 0x0200, &cdx_pt(38.8, 50.0));
    push_cdx_prop(&mut cdx, 0x0402, &6u16.to_le_bytes());
    push_cdx_end(&mut cdx);
    // ExternalConnectionPoint 1 (23) -> attached to O (21)
    push_cdx_obj_begin(&mut cdx, 0x8004, 23);
    push_cdx_prop(&mut cdx, 0x0200, &cdx_pt(20.0, 50.0));
    push_cdx_prop(&mut cdx, 0x0400, &12u16.to_le_bytes());
    push_cdx_end(&mut cdx);
    // ExternalConnectionPoint 2 (24) -> attached to C (22)
    push_cdx_obj_begin(&mut cdx, 0x8004, 24);
    push_cdx_prop(&mut cdx, 0x0200, &cdx_pt(48.8, 50.0));
    push_cdx_prop(&mut cdx, 0x0400, &12u16.to_le_bytes());
    push_cdx_end(&mut cdx);
    // Inner bond 25: O(21)-C(22)
    push_cdx_obj_begin(&mut cdx, 0x8005, 25);
    push_cdx_prop(&mut cdx, 0x0604, &21u32.to_le_bytes());
    push_cdx_prop(&mut cdx, 0x0605, &22u32.to_le_bytes());
    push_cdx_end(&mut cdx);
    // Ext bond 26: O(21)-Ext1(23)
    push_cdx_obj_begin(&mut cdx, 0x8005, 26);
    push_cdx_prop(&mut cdx, 0x0604, &21u32.to_le_bytes());
    push_cdx_prop(&mut cdx, 0x0605, &23u32.to_le_bytes());
    push_cdx_end(&mut cdx);
    // Ext bond 27: C(22)-Ext2(24)
    push_cdx_obj_begin(&mut cdx, 0x8005, 27);
    push_cdx_prop(&mut cdx, 0x0604, &22u32.to_le_bytes());
    push_cdx_prop(&mut cdx, 0x0605, &24u32.to_le_bytes());
    push_cdx_end(&mut cdx);
    push_cdx_end(&mut cdx); // end inner fragment
    // Label text "OCH2"
    push_cdx_obj_begin(&mut cdx, 0x8006, 28);
    push_cdx_prop(&mut cdx, 0x0200, &cdx_pt(34.4, 50.0));
    push_cdx_prop(&mut cdx, 0x0700, b"\x00\x00OCH2");
    push_cdx_end(&mut cdx);
    push_cdx_end(&mut cdx); // end node 11

    // Node 12: right C at (48.8, 50)
    push_cdx_obj_begin(&mut cdx, 0x8004, 12);
    push_cdx_prop(&mut cdx, 0x0200, &cdx_pt(48.8, 50.0));
    push_cdx_prop(&mut cdx, 0x0402, &6u16.to_le_bytes());
    push_cdx_end(&mut cdx);

    // Outer bond 30: 10 - 11
    push_cdx_obj_begin(&mut cdx, 0x8005, 30);
    push_cdx_prop(&mut cdx, 0x0604, &10u32.to_le_bytes());
    push_cdx_prop(&mut cdx, 0x0605, &11u32.to_le_bytes());
    push_cdx_end(&mut cdx);
    // Outer bond 31: 11 - 12
    push_cdx_obj_begin(&mut cdx, 0x8005, 31);
    push_cdx_prop(&mut cdx, 0x0604, &11u32.to_le_bytes());
    push_cdx_prop(&mut cdx, 0x0605, &12u32.to_le_bytes());
    push_cdx_end(&mut cdx);
    push_cdx_end(&mut cdx); // end fragment

    // Foreign Oval graphic (OBJ_GRAPHIC 0x8007, PROP_GRAPHIC_TYPE = 5)
    push_cdx_obj_begin(&mut cdx, 0x8007, 40);
    let mut bbox = [0u8; 16];
    bbox[..4].copy_from_slice(&((30.0 * 65_536.0) as i32).to_le_bytes()); // top
    bbox[4..8].copy_from_slice(&((10.0 * 65_536.0) as i32).to_le_bytes()); // left
    bbox[8..12].copy_from_slice(&((70.0 * 65_536.0) as i32).to_le_bytes()); // bottom
    bbox[12..16].copy_from_slice(&((60.0 * 65_536.0) as i32).to_le_bytes()); // right
    push_cdx_prop(&mut cdx, 0x0204, &bbox);
    push_cdx_prop(&mut cdx, 0x0A00, &5u16.to_le_bytes()); // GRAPHIC_OVAL
    push_cdx_end(&mut cdx);

    push_cdx_end(&mut cdx); // end page
    push_cdx_end(&mut cdx); // end document
    cdx
}

// =================================================================================================
// 4. Tag-Preserving SAR `.sdf` & Multi-Compound NMReData v2.0 `.sdf`
// =================================================================================================

#[test]
fn sar_sdf_preserves_all_assay_tags_across_import_and_study_export() {
    let mut g1 = SceneGraph::new(DEFAULT_STYLE_ID);
    g1.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    g1.atoms.push(SceneAtom::new(AtomId(2), "O", 14.4, 0.0));
    g1.bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));

    let mut g2 = SceneGraph::new(DEFAULT_STYLE_ID);
    g2.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    g2.atoms.push(SceneAtom::new(AtomId(2), "N", 14.4, 0.0));
    g2.bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));

    let mut p1 = BTreeMap::new();
    p1.insert("IC50".to_owned(), "12.4 nM".to_owned());
    p1.insert("Batch_ID".to_owned(), "BATCH-2026-091".to_owned());
    p1.insert("ELN_ID".to_owned(), "ELN-JL-0442".to_owned());
    p1.insert("Purity".to_owned(), "99.4%".to_owned());
    p1.insert("Assay_Notes".to_owned(), "Kinase panel hit\nConfirmed n=3".to_owned());

    let mut p2 = BTreeMap::new();
    p2.insert("IC50".to_owned(), "84.0 nM".to_owned());
    p2.insert("Batch_ID".to_owned(), "BATCH-2026-092".to_owned());
    p2.insert("ELN_ID".to_owned(), "ELN-JL-0443".to_owned());
    p2.insert("Purity".to_owned(), "97.8%".to_owned());

    let sdf = export_sdf_with_properties(&[(&g1, "BS-001", &p1), (&g2, "BS-002", &p2)])
        .expect("export SAR SDF");

    // Backwards-compatible `import_sdf` still works cleanly.
    let legacy = import_sdf(&sdf).expect("legacy import_sdf");
    assert_eq!(legacy.len(), 2);
    assert_eq!(legacy[0].0, "BS-001");
    assert_eq!(legacy[1].0, "BS-002");

    // Property-preserving `import_sdf_with_properties` & `import_sdf_compounds`.
    let recs = import_sdf_with_properties(&sdf).expect("import_sdf_with_properties");
    assert_eq!(recs.len(), 2);
    assert_eq!(recs[0].properties.get("IC50").map(String::as_str), Some("12.4 nM"));
    assert_eq!(
        recs[0].properties.get("Batch_ID").map(String::as_str),
        Some("BATCH-2026-091")
    );
    assert_eq!(
        recs[0].properties.get("ELN_ID").map(String::as_str),
        Some("ELN-JL-0442")
    );
    assert_eq!(
        recs[0].properties.get("Purity").map(String::as_str),
        Some("99.4%")
    );
    assert_eq!(
        recs[0].properties.get("Assay_Notes").map(String::as_str),
        Some("Kinase panel hit\nConfirmed n=3")
    );
    assert_eq!(recs[1].properties.get("IC50").map(String::as_str), Some("84.0 nM"));

    let compounds = import_sdf_compounds(&sdf).expect("import_sdf_compounds");
    let mut study = Study::new("SAR Campaign");
    for cmpd in compounds {
        study.insert_compound(cmpd);
    }
    let study_sdf = export_study_sdf(&study).expect("export_study_sdf");
    let study_recs = import_sdf_with_properties(&study_sdf).expect("re-import study SDF");
    assert_eq!(study_recs.len(), 2);
    assert_eq!(study_recs[0].properties, p1);
    assert_eq!(study_recs[1].properties, p2);
}

#[test]
fn multi_compound_study_nmredata_sdf_exports_all_compounds_and_verifies_provenance() {
    let mut study = Study::new("Multi-Compound Suzuki Study");

    for (idx, (cid, label, el, shift_ppm, ic50)) in [
        ("cmpd_001", "4a", "O", 3.82, "8.5 nM"),
        ("cmpd_002", "4b", "N", 2.94, "21.0 nM"),
        ("cmpd_003", "4c", "S", 2.45, "63.2 nM"),
    ]
    .into_iter()
    .enumerate()
    {
        let mut g = SceneGraph::new(DEFAULT_STYLE_ID);
        let mut c1 = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
        c1.implicit_h = 3;
        let het = SceneAtom::new(AtomId(2), el, 14.4, 0.0);
        g.atoms.extend([c1, het]);
        g.bonds
            .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));

        let mut cmpd = Compound::new(cid, label, g);
        cmpd.meta.name = Some(format!("Analog-{label}"));
        cmpd.meta
            .properties
            .insert("IC50".to_owned(), ic50.to_owned());
        cmpd.meta
            .properties
            .insert("ELN_ID".to_owned(), format!("ELN-00{}", idx + 1));

        let mult_uuid = Uuid::from_u128(0x0194_0000_0000_7000_8000_0000_0000_0100 + idx as u128);
        let spec = SpectrumRecord {
            meta: SpectrumMeta {
                id: format!("spec_{label}_1H"),
                nucleus: "1H".to_owned(),
                spectrometer_mhz: 500.13,
                solvent: Some("CDCl3".to_owned()),
                pulse_program: Some("zg30".to_owned()),
                vendor: "bruker".to_owned(),
                raw_ref: Some(format!("raw/{label}/fid")),
                raw_sha256: sha256_hex(format!("fid-{label}").as_bytes()),
                folder_name: None,
                title: None,
                raw_blob_key: None,
            },
            recipe: DspRecipe::default(),
            multiplets: vec![MultipletRecord {
                fit: None,
                id: mult_uuid,
                k_start: 100,
                k_end: 120,
                ppm_center: shift_ppm,
                ppm_high: shift_ppm + 0.03,
                ppm_low: shift_ppm - 0.03,
                raw_area: 1000.0,
                n_h: Some(3.0),
                lines_hz: vec![shift_ppm * 500.13],
                multiplicity: "s".to_owned(),
                j_hz: Vec::new(),
                label: Some(format!("H1_{label}")),
            }],
            manual_peaks: Vec::new(),
            raw_files: BTreeMap::new(),
        };
        cmpd.spectra.insert(spec.meta.id.clone(), spec);
        cmpd.assignments.push(AssignmentLink {
            id: Uuid::from_u128(0x0194_0000_0000_7000_8000_0000_0000_0200 + idx as u128),
            compound_id: cid.to_owned(),
            targets: vec![ChemTargetId::AttachedHydrogens {
                parent: AtomId(1),
                slot: HSlot::All,
            }],
            spectrum_id: format!("spec_{label}_1H"),
            spectral_target: SpectralTargetId::Multiplet {
                multiplet_id: mult_uuid.to_string(),
            },
            provenance: AssignmentProvenance::Manual,
            confidence: 1.0,
            interchangeable_group: None,
        });
        study.insert_compound(cmpd);
    }

    let nmredata_sdf =
        export_study_nmredata_sdf(&study).expect("export all 3 compounds to NMReData SDF");
    assert_eq!(
        nmredata_sdf
            .lines()
            .filter(|l| l.trim() == "$$$$")
            .count(),
        3,
        "all 3 compounds in the study must be written, not only compound [0]"
    );
    assert!(
        verify_nmredata_provenance(&nmredata_sdf).expect("verify multi-record provenance"),
        "all 3 records must pass SHA-256 NMREDATA_ID provenance verification"
    );

    let parsed = import_nmredata_sdf_multi(&nmredata_sdf).expect("import multi-record NMReData");
    assert_eq!(parsed.len(), 3);
    assert!(parsed[0].title.contains("4a"));
    assert!(parsed[1].title.contains("4b"));
    assert!(parsed[2].title.contains("4c"));
    assert_eq!(
        parsed[2].extra_tags.get("IC50").map(String::as_str),
        Some("63.2 nM")
    );
    assert!(parsed[2].spectra_1d.contains_key(&NmreDataNucleus::H1));

    // Tampering with record #3 (`2.45` -> `2.49`) must invalidate `verify_nmredata_provenance`!
    let tampered = nmredata_sdf.replacen("2.45", "2.49", 1);
    assert!(
        !verify_nmredata_provenance(&tampered).expect("tampered provenance check"),
        "provenance verifier must inspect every record in a multi-compound NMReData SDF"
    );
}

// =================================================================================================
// 5. Reactive `StudyDAG` Primitives, HRMS Invariant, Provenance Chain & Parent+Salt Stoichiometry
// =================================================================================================

#[test]
fn study_dag_characterization_hrms_guard_provenance_chain_and_symbolic_ref_renumbering() {
    // 1. Strict `hrms_verified` invariant: false without found m/z, false when |delta| > 5.0 ppm,
    //    even if forged `"hrms_verified": true` in JSON!
    let forged_no_found: CharacterizationRecord = serde_json::from_str(
        r#"{"hrms_calcd_mz": 207.1492, "hrms_delta_ppm": 0.5, "hrms_verified": true}"#,
    )
    .expect("deserialize forged_no_found");
    assert!(!forged_no_found.hrms_verified);

    let forged_high_ppm: CharacterizationRecord = serde_json::from_str(
        r#"{"hrms_found_mz": 207.1506, "hrms_calcd_mz": 207.1492, "hrms_verified": true}"#,
    )
    .expect("deserialize forged_high_ppm");
    assert!(
        forged_high_ppm.hrms_delta_ppm.expect("computed delta").abs() > 5.0
            && !forged_high_ppm.hrms_verified,
        "6.76 ppm error must strictly force hrms_verified = false"
    );

    let valid_hrms = CharacterizationRecord::with_hrms(
        Some(207.1495),
        Some(207.1492),
        Some(sha256_hex(b"raw-orbitrap.mzML")),
    );
    assert!(valid_hrms.hrms_verified);
    assert!(valid_hrms.hrms_delta_ppm.expect("delta").abs() <= 5.0);

    // 2. Backwards-compatible `CompoundMetadata` serde + `SpectrumViewState`.
    let legacy_meta: CompoundMetadata =
        serde_json::from_str(r#"{"id":"cmpd_001","display_label":"4a"}"#)
            .expect("legacy CompoundMetadata JSON");
    assert!(legacy_meta.properties.is_empty());
    assert!(legacy_meta.characterization.is_none());
    assert!(legacy_meta.salt_forms.is_empty());
    assert!(legacy_meta.spectrum_views.is_empty());

    let mut meta = legacy_meta;
    meta.characterization = Some(valid_hrms);
    meta.spectrum_views.insert(
        "spec_01_1H".to_owned(),
        SpectrumViewState {
            ppm_high: 9.5,
            ppm_low: 0.5,
            vertical_scale: 2.25,
            inset_windows: vec![SpectrumInsetWindow {
                ppm_high: 7.45,
                ppm_low: 7.10,
                vertical_scale: 4.0,
            }],
            overlay_ids: vec!["spec_02_1H_crude".to_owned()],
            show_structure_overlay: true,
        },
    );
    let meta_json = serde_json::to_string(&meta).expect("serialize CompoundMetadata");
    let meta_rt: CompoundMetadata =
        serde_json::from_str(&meta_json).expect("round-trip CompoundMetadata");
    assert_eq!(meta_rt, meta);

    // 3. ALCOA+ hash-chained `ProvenanceEntry` JSONL.
    let mut study = Study::new("Provenance & Renumbering");
    study
        .manifest
        .append_provenance(
            "2026-12-25T10:00:00Z",
            "bruker-avance-500",
            "ingest_raw_fid",
            "cmpd_001/spec_01_1H",
            Some(sha256_hex(b"fid-1")),
            Some("zg30 500 MHz CDCl3".to_owned()),
        )
        .expect("append entry 1");
    study
        .manifest
        .append_provenance(
            "2026-12-25T10:05:00Z",
            "thermo-orbitrap",
            "verify_hrms",
            "cmpd_001",
            Some(sha256_hex(b"raw-orbitrap.mzML")),
            None,
        )
        .expect("append entry 2");
    let jsonl_2 = study
        .manifest
        .export_provenance_jsonl()
        .expect("export provenance jsonl");
    let (jsonl_3, entry3) = append_provenance_jsonl(
        &jsonl_2,
        "2026-12-25T10:10:00Z",
        "chemist@lab",
        "renumber_compound",
        "cmpd_001",
        None,
        Some("4a -> 5a".to_owned()),
    )
    .expect("append entry 3");
    assert_eq!(entry3.seq, 3);
    let parsed_chain = parse_provenance_jsonl(&jsonl_3).expect("parse provenance jsonl");
    assert_eq!(parsed_chain.len(), 3);
    assert!(verify_provenance_chain(&parsed_chain));

    let tampered_jsonl = jsonl_3.replacen("thermo-orbitrap", "forged-instrume", 1);
    let tampered_entries = parse_provenance_jsonl(&tampered_jsonl).expect("parse tampered");
    assert!(!verify_provenance_chain(&tampered_entries));
    assert!(
        append_provenance_jsonl(
            &tampered_jsonl,
            "2026-12-25T10:15:00Z",
            "chemist@lab",
            "noop",
            "cmpd_001",
            None,
            None,
        )
        .is_err()
    );

    // 4. Symbolic `@ref{cmpd_id}` resolution & atomic renumbering.
    let mut g = SceneGraph::new(DEFAULT_STYLE_ID);
    g.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    study.insert_compound(Compound::new("cmpd_001", "4a", g.clone()));
    study.insert_compound(Compound::new("cmpd_002", "4b", g.clone()));
    study.insert_compound(Compound::new("cmpd_003", "4c", g));

    let prose =
        "Coupling of @ref{cmpd_001} with @ref{cmpd_002} gave @ref{cmpd_003} (not @ref{unknown}).";
    assert_eq!(
        study.resolve_compound_refs(prose),
        "Coupling of 4a with 4b gave 4c (not @ref{unknown})."
    );

    // Collision is rejected atomically.
    assert!(study.renumber_compound("cmpd_001", "4b").is_err());
    assert_eq!(study.compounds["cmpd_001"].meta.display_label, "4a");

    // Single renumber + atomic swap `4a <-> 4b`.
    let prev = study
        .renumber_compound("cmpd_003", "5a")
        .expect("renumber cmpd_003");
    assert_eq!(prev, "4c");
    study
        .renumber_compounds_atomic(&[
            ("cmpd_001".to_owned(), "4b".to_owned()),
            ("cmpd_002".to_owned(), "4a".to_owned()),
        ])
        .expect("atomic swap 4a <-> 4b");
    assert_eq!(
        study.resolve_compound_refs(prose),
        "Coupling of 4b with 4a gave 5a (not @ref{unknown})."
    );
    assert_eq!(study.compounds["cmpd_001"].meta.display_label, "4b");
    assert_eq!(study.compounds["cmpd_002"].meta.display_label, "4a");
}

#[test]
fn parent_plus_salt_stoichiometry_separates_free_base_hrms_from_bench_salt_mw() {
    // Build parent amine C6H15N (triethylamine: 6 C + 1 N -> C6H15N, exact mass ~ 101.120449 Da,
    // average MW ~ 101.193 g/mol) isolated as a 1.4 equiv TFA salt determined by 19F qNMR.
    let mut amine = SceneGraph::new(DEFAULT_STYLE_ID);
    amine.atoms.push(SceneAtom::new(AtomId(1), "N", 0.0, 0.0));
    let arms = [
        (2, 14.4, 0.0, 3, 28.8, 0.0),
        (4, -7.2, 12.47, 5, -14.4, 24.94),
        (6, -7.2, -12.47, 7, -14.4, -24.94),
    ];
    let mut bid = 1u64;
    for (c_alpha, ax, ay, c_beta, bx, by) in arms {
        amine.atoms.push(SceneAtom::new(AtomId(c_alpha), "C", ax, ay));
        amine.atoms.push(SceneAtom::new(AtomId(c_beta), "C", bx, by));
        amine.bonds.push(SceneBond::new(
            BondId(bid),
            AtomId(1),
            AtomId(c_alpha),
            BondOrder::Single,
        ));
        bid += 1;
        amine.bonds.push(SceneBond::new(
            BondId(bid),
            AtomId(c_alpha),
            AtomId(c_beta),
            BondOrder::Single,
        ));
        bid += 1;
    }

    let mut cmpd = Compound::new("cmpd_salt", "7a", amine.clone());
    cmpd.meta.salt_forms.push(
        SaltForm::new("TFA", 1.4)
            .with_name("trifluoroacetate")
            .with_source("19F qNMR"),
    );

    let free_only = compute_parent_salt_masses(&amine, &[]).expect("free base masses");
    let salt_masses = compute_compound_masses(&cmpd).expect("parent + 1.4 equiv TFA masses");

    assert_eq!(salt_masses.parent_formula, "C6H15N");
    assert_eq!(salt_masses.salt_display_formula, "C6H15N·1.4TFA");
    // HRMS exact mass & [M + H]+ must equal the dissociated free base (ZERO TFA mass added!).
    assert!(
        (salt_masses.free_base_exact_mass - free_only.free_base_exact_mass).abs() < 1e-12,
        "HRMS exact mass must use dissociated free base"
    );
    assert!((salt_masses.free_base_exact_mass - 101.120_449).abs() < 1e-5);
    assert!((salt_masses.free_base_m_plus_h_mz - 102.127_726).abs() < 1e-5);

    // Experimental ESI-HRMS observes [M + H]+ = 102.1279 -> verifies within < 2 ppm!
    let hrms = CharacterizationRecord::with_hrms(
        Some(102.1279),
        Some(salt_masses.free_base_m_plus_h_mz),
        None,
    );
    assert!(hrms.hrms_verified);

    // Bench stoichiometry & isolated % yield MUST use salt MW (101.193 + 1.4 * 114.023 = 260.8252 g/mol)!
    assert!(
        (salt_masses.bench_salt_mw - (free_only.free_base_average_mw + 1.4 * 114.023)).abs()
            < 0.02,
        "expected ~260.83 g/mol bench salt MW, got {}",
        salt_masses.bench_salt_mw
    );

    let sm_row = chem_model::stoich::StoichRowInput {
        component_id: "sm_1".to_owned(),
        name: "Starting Bromide".to_owned(),
        role: StoichRole::Reactant,
        formula: "C6H13Br".to_owned(),
        mw: 165.07,
        equivalents: 1.0,
        density_g_ml: None,
        molarity_m: None,
        purity_pct: 100.0,
        is_limiting: true,
    };
    let prod_row =
        stoich_row_from_compound(&cmpd, StoichRole::Product, 1.0, false).expect("product row");
    // At 1.00 mmol scale, 234.74 mg of isolated 1.4x TFA salt is 90.0% true molar yield
    // (whereas dividing by free-base MW 101.19 would falsely claim a physically impossible 232% yield!).
    let table = compute_stoichiometry(&[sm_row, prod_row], 1.0, Some(234.7427));
    let yld = table.rows[1].yield_pct.expect("product yield");
    assert!(
        (yld - 90.0).abs() < 0.1,
        "expected 90.0% true salt-adjusted molar yield, got {yld:.2}%"
    );
}

// =================================================================================================
// 6. Conformational & 3D Bridged Templates (`chair`, `chair_flipped`, `boat`, `norbornane`, etc.)
// =================================================================================================

#[test]
fn conformational_and_bridged_bicyclic_templates_have_acs_14_4pt_geometry_and_undercuts() {
    let specs = [
        ("chair", "C6H12", true, false),
        ("chair_flipped", "C6H12", true, false),
        ("boat", "C6H12", true, false),
        ("norbornane", "C7H12", false, true),
        ("bicyclo_222", "C8H14", false, true),
        ("bicyclo_321", "C8H14", false, true),
        ("cis_decalin", "C10H18", true, false),
    ];

    for (id, expected_formula, expect_wedge, expect_undercut) in specs {
        let tmpl = get_template(id).unwrap_or_else(|| panic!("missing template `{id}`"));
        assert_eq!(tmpl.formula_hint, expected_formula);
        let scene = tmpl
            .prebuilt_scene()
            .unwrap_or_else(|| panic!("missing prebuilt ACS 14.4pt scene for `{id}`"));
        assert_eq!(build_template_scene(id).as_ref(), Some(&scene));
        scene
            .validate()
            .unwrap_or_else(|e| panic!("template `{id}` failed SceneGraph validation: {e}"));

        let formula = calculate_scene_formula(&scene);
        assert_eq!(
            formula.formula, expected_formula,
            "formula mismatch on template `{id}`"
        );

        if expect_wedge {
            assert!(
                scene
                    .bonds
                    .iter()
                    .any(|b| b.stereo == BondStereo::SolidWedge),
                "conformational template `{id}` must include perspective SolidWedge bonds"
            );
        }
        if expect_undercut {
            assert!(
                scene
                    .bonds
                    .iter()
                    .any(|b| b.stereo == BondStereo::FrontUndercut),
                "bridged bicyclic template `{id}` must include FrontUndercut crossing bond"
            );
        }

        // Chair and Chair-Flipped have exact 14.4 pt bonds across all 6 ring edges.
        if id == "chair" || id == "chair_flipped" {
            for bond in &scene.bonds {
                let a = scene.atom(bond.begin).expect("begin").position;
                let b = scene.atom(bond.end).expect("end").position;
                let len = (b.x - a.x).hypot(b.y - a.y);
                assert!(
                    (len - 14.4).abs() < 1e-3,
                    "`{id}` bond {} length {len:.4} pt != 14.4 pt",
                    bond.id
                );
            }
        }
    }
}

// =================================================================================================
// 7. `apply_mechanism_step` Aromatic Auto-Kekulization ($S_E\text{Ar}$ / $S_N\text{Ar}$) & $sp^2$ Wedge Clearing
// =================================================================================================

#[test]
fn mechanism_auto_kekulizes_rdkit_aromatics_for_sear_and_snar_across_kekule_phases() {
    // SEAr: RDKit-style `BondOrder::Aromatic` benzene + Br+ attacking via EITHER bond 1 (C1-C2)
    // OR bond 2 (C2-C3) — proving arrow-guided Kekulé matching aligns a pi bond with the arrow!
    for &(source_bond_id, attach_c, carbocation_c) in &[
        (BondId(1), AtomId(1), AtomId(2)),
        (BondId(2), AtomId(2), AtomId(3)),
    ] {
        let mut sear = SceneGraph::new(DEFAULT_STYLE_ID);
        regular_polygon_ring(
            &mut sear,
            6,
            1,
            1,
            Point2D::new(0.0, 0.0),
            14.4,
            BondOrder::Aromatic,
        );
        let mut br_plus = SceneAtom::new(AtomId(7), "Br", 28.8, 14.4);
        br_plus.formal_charge = 1;
        sear.atoms.push(br_plus);

        let res = apply_mechanism_step(
            &sear,
            &[MechanismArrow {
                kind: ArrowElectronKind::TwoElectron,
                source: ElectronSource::BondPair(source_bond_id),
                sink: ElectronSink::BondForm {
                    from: attach_c,
                    to: AtomId(7),
                },
            }],
        )
        .expect("SEAr on BondOrder::Aromatic benzene must auto-Kekulize cleanly");

        assert!(res.charge_conserved);
        assert_eq!(res.initial_net_charge, 1);
        assert_eq!(res.final_net_charge, 1);
        assert_eq!(res.formed_bonds.len(), 1);
        assert!(
            res.next_scene
                .bonds
                .iter()
                .all(|b| b.order != BondOrder::Aromatic),
            "Wheland intermediate must be Kekulized with explicit conjugated double bonds"
        );
        assert_eq!(
            res.next_scene
                .bonds
                .iter()
                .filter(|b| b.order == BondOrder::Double)
                .count(),
            2
        );
        assert_eq!(
            res.next_scene
                .atom(carbocation_c)
                .expect("carbocation C")
                .formal_charge,
            1
        );
        assert_eq!(
            res.next_scene.atom(AtomId(7)).expect("Br").formal_charge,
            0
        );
    }

    // SNAr: MeO- ipso attack onto BondOrder::Aromatic fluorobenzene pushing pi electrons to ortho C2-.
    let mut snar = SceneGraph::new(DEFAULT_STYLE_ID);
    regular_polygon_ring(
        &mut snar,
        6,
        1,
        1,
        Point2D::new(0.0, 0.0),
        14.4,
        BondOrder::Aromatic,
    );
    snar.atoms.push(SceneAtom::new(AtomId(7), "F", 0.0, 28.8));
    snar.bonds
        .push(SceneBond::new(BondId(7), AtomId(1), AtomId(7), BondOrder::Single));
    let mut ome = SceneAtom::new(AtomId(8), "O", 20.0, 28.8);
    ome.formal_charge = -1;
    snar.atoms.push(ome);
    snar.atoms.push(SceneAtom::new(AtomId(9), "C", 34.4, 28.8));
    snar.bonds
        .push(SceneBond::new(BondId(8), AtomId(8), AtomId(9), BondOrder::Single));

    let snar_res = apply_mechanism_step(
        &snar,
        &[
            MechanismArrow {
                kind: ArrowElectronKind::TwoElectron,
                source: ElectronSource::AtomLonePair(AtomId(8)),
                sink: ElectronSink::BondForm {
                    from: AtomId(8),
                    to: AtomId(1),
                },
            },
            MechanismArrow {
                kind: ArrowElectronKind::TwoElectron,
                source: ElectronSource::BondPair(BondId(1)),
                sink: ElectronSink::Atom(AtomId(2)),
            },
        ],
    )
    .expect("SNAr Meisenheimer step on BondOrder::Aromatic ring must succeed");
    assert!(snar_res.charge_conserved);
    assert_eq!(
        snar_res
            .next_scene
            .atom(AtomId(2))
            .expect("ortho carbanion")
            .formal_charge,
        -1
    );
}

#[test]
fn mechanism_clears_stale_wedges_and_cip_on_planarized_sp2_carbocations_and_alkenes() {
    // Chiral center C1 (R) with SolidWedge (C1-Me), HashedWedge (C1-Et), leaving group C1-Br,
    // plus an adjacent untouched sp3 chiral center C4 with its own SolidWedge (C4-F).
    let mut sn1 = SceneGraph::new(DEFAULT_STYLE_ID);
    let mut c1 = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
    c1.cip = Some("R".to_owned());
    let c2 = SceneAtom::new(AtomId(2), "C", -12.47, 7.2);
    let c3 = SceneAtom::new(AtomId(3), "C", -12.47, -7.2);
    let mut c4 = SceneAtom::new(AtomId(4), "C", 14.4, 0.0);
    c4.cip = Some("S".to_owned());
    let br5 = SceneAtom::new(AtomId(5), "Br", 0.0, 14.4);
    let f6 = SceneAtom::new(AtomId(6), "F", 21.6, 12.47);
    let c7 = SceneAtom::new(AtomId(7), "C", 21.6, -12.47);
    sn1.atoms.extend([c1, c2, c3, c4, br5, f6, c7]);

    let mut b_w1 = SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single);
    b_w1.stereo = BondStereo::SolidWedge;
    let mut b_h1 = SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single);
    b_h1.stereo = BondStereo::HashedWedge;
    let b_c1_c4 = SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single);
    let b_c1_br = SceneBond::new(BondId(4), AtomId(1), AtomId(5), BondOrder::Single);
    let mut b_adj_w = SceneBond::new(BondId(5), AtomId(4), AtomId(6), BondOrder::Single);
    b_adj_w.stereo = BondStereo::SolidWedge;
    let b_adj_c = SceneBond::new(BondId(6), AtomId(4), AtomId(7), BondOrder::Single);
    sn1.bonds
        .extend([b_w1, b_h1, b_c1_c4, b_c1_br, b_adj_w, b_adj_c]);

    // Step 1: SN1 heterolysis C1-Br -> Br- planarizes C1 into an sp2 carbocation!
    let carbocation_step = apply_mechanism_step(
        &sn1,
        &[MechanismArrow {
            kind: ArrowElectronKind::TwoElectron,
            source: ElectronSource::BondPair(BondId(4)),
            sink: ElectronSink::Atom(AtomId(5)),
        }],
    )
    .expect("SN1 heterolysis step");

    let c1_after = carbocation_step.next_scene.atom(AtomId(1)).expect("C1+");
    assert_eq!(c1_after.formal_charge, 1);
    assert_eq!(
        c1_after.cip, None,
        "planarized sp2 carbocation must clear stale tetrahedral (R) CIP label"
    );
    assert_eq!(
        carbocation_step
            .next_scene
            .bond(BondId(1))
            .expect("b1")
            .stereo,
        BondStereo::None,
        "stale SolidWedge on planarized sp2 carbocation must be cleared"
    );
    assert_eq!(
        carbocation_step
            .next_scene
            .bond(BondId(2))
            .expect("b2")
            .stereo,
        BondStereo::None,
        "stale HashedWedge on planarized sp2 carbocation must be cleared"
    );
    // Untouched adjacent sp3 chiral center C4 MUST retain its SolidWedge and (S) CIP!
    assert_eq!(
        carbocation_step
            .next_scene
            .bond(BondId(5))
            .expect("adjacent sp3 wedge")
            .stereo,
        BondStereo::SolidWedge
    );
    assert_eq!(
        carbocation_step
            .next_scene
            .atom(AtomId(4))
            .expect("C4")
            .cip
            .as_deref(),
        Some("S")
    );

    // Step 2: E1 deprotonation of explicit H on C4 -> C1=C4 alkene clears C4's wedge too!
    let mut e1_scene = carbocation_step.next_scene.clone();
    e1_scene
        .atoms
        .push(SceneAtom::new(AtomId(8), "H", 14.4, -14.4));
    e1_scene.bonds.push(SceneBond::new(
        BondId(7),
        AtomId(4),
        AtomId(8),
        BondOrder::Single,
    ));
    let alkene_step = apply_mechanism_step(
        &e1_scene,
        &[
            MechanismArrow {
                kind: ArrowElectronKind::TwoElectron,
                source: ElectronSource::AtomLonePair(AtomId(5)), // Br- acts as base
                sink: ElectronSink::BondForm {
                    from: AtomId(5),
                    to: AtomId(8),
                },
            },
            MechanismArrow {
                kind: ArrowElectronKind::TwoElectron,
                source: ElectronSource::BondPair(BondId(7)),
                sink: ElectronSink::BondForm {
                    from: AtomId(4),
                    to: AtomId(1),
                },
            },
        ],
    )
    .expect("E1 alkene formation step");

    assert_eq!(
        alkene_step.next_scene.bond(BondId(3)).expect("C1=C4").order,
        BondOrder::Double
    );
    assert_eq!(
        alkene_step
            .next_scene
            .bond(BondId(5))
            .expect("C4-F on newly planarized sp2 alkene carbon")
            .stereo,
        BondStereo::None
    );
    assert_eq!(alkene_step.next_scene.atom(AtomId(4)).expect("C4").cip, None);
}

#[test]
fn mechanism_step_preserves_tetrahedral_oxo_heteroatom_and_allene_stereobonds() {
    let mut scene = SceneGraph::new(DEFAULT_STYLE_ID);

    // Disconnected spectator chiral sulfoxide: Me-S(=O)-Et (S=1, O=2, C=3, C=4)
    let mut s1 = SceneAtom::new(AtomId(1), "S", 0.0, 0.0);
    s1.cip = Some("R".to_owned());
    let o2 = SceneAtom::new(AtomId(2), "O", 0.0, 14.4);
    let c3 = SceneAtom::new(AtomId(3), "C", -12.47, -7.2);
    let c4 = SceneAtom::new(AtomId(4), "C", 12.47, -7.2);

    // Spectator chiral selenoxide: Me-Se(=O)-Et (Se=5, O=6, C=7, C=8)
    let mut se5 = SceneAtom::new(AtomId(5), "Se", 50.0, 0.0);
    se5.cip = Some("S".to_owned());
    let o6 = SceneAtom::new(AtomId(6), "O", 50.0, 14.4);
    let c7 = SceneAtom::new(AtomId(7), "C", 37.53, -7.2);
    let c8 = SceneAtom::new(AtomId(8), "C", 62.47, -7.2);

    // Spectator chiral phosphine oxide: Me(Et)(F)P=O (P=9, O=10, C=11, C=12, F=13)
    let mut p9 = SceneAtom::new(AtomId(9), "P", 100.0, 0.0);
    p9.cip = Some("R".to_owned());
    let o10 = SceneAtom::new(AtomId(10), "O", 100.0, 14.4);
    let c11 = SceneAtom::new(AtomId(11), "C", 87.53, -7.2);
    let c12 = SceneAtom::new(AtomId(12), "C", 112.47, -7.2);
    let f13 = SceneAtom::new(AtomId(13), "F", 100.0, -14.4);

    // Spectator axial chiral allene: F(Me)C=C=C(H)Cl (C14=C15=C16, F=17, C=18, Cl=19)
    let c14 = SceneAtom::new(AtomId(14), "C", 150.0, 0.0);
    let c15 = SceneAtom::new(AtomId(15), "C", 164.4, 0.0);
    let c16 = SceneAtom::new(AtomId(16), "C", 178.8, 0.0);
    let f17 = SceneAtom::new(AtomId(17), "F", 142.8, 12.47);
    let c18 = SceneAtom::new(AtomId(18), "C", 142.8, -12.47);
    let cl19 = SceneAtom::new(AtomId(19), "Cl", 186.0, 12.47);

    // Reacting fragment: simple C20-Br21 heterolysis so apply_mechanism_step executes cleanly
    let c20 = SceneAtom::new(AtomId(20), "C", 220.0, 0.0);
    let br21 = SceneAtom::new(AtomId(21), "Br", 234.4, 0.0);

    scene.atoms.extend([
        s1, o2, c3, c4, se5, o6, c7, c8, p9, o10, c11, c12, f13, c14, c15, c16, f17, c18, cl19,
        c20, br21,
    ]);

    let mut b_s_c3 = SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single);
    b_s_c3.stereo = BondStereo::SolidWedge;
    let mut b_se_c7 = SceneBond::new(BondId(5), AtomId(5), AtomId(7), BondOrder::Single);
    b_se_c7.stereo = BondStereo::HashedWedge;
    let mut b_p_f13 = SceneBond::new(BondId(10), AtomId(9), AtomId(13), BondOrder::Single);
    b_p_f13.stereo = BondStereo::SolidWedge;
    let mut b_allene_f17 = SceneBond::new(BondId(13), AtomId(14), AtomId(17), BondOrder::Single);
    b_allene_f17.stereo = BondStereo::SolidWedge;
    let mut b_allene_c18 = SceneBond::new(BondId(14), AtomId(14), AtomId(18), BondOrder::Single);
    b_allene_c18.stereo = BondStereo::HashedWedge;

    scene.bonds.extend([
        // Sulfoxide
        SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Double),
        b_s_c3,
        SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single),
        // Selenoxide
        SceneBond::new(BondId(4), AtomId(5), AtomId(6), BondOrder::Double),
        b_se_c7,
        SceneBond::new(BondId(6), AtomId(5), AtomId(8), BondOrder::Single),
        // Phosphine oxide
        SceneBond::new(BondId(7), AtomId(9), AtomId(10), BondOrder::Double),
        SceneBond::new(BondId(8), AtomId(9), AtomId(11), BondOrder::Single),
        SceneBond::new(BondId(9), AtomId(9), AtomId(12), BondOrder::Single),
        b_p_f13,
        // Allene
        SceneBond::new(BondId(11), AtomId(14), AtomId(15), BondOrder::Double),
        SceneBond::new(BondId(12), AtomId(15), AtomId(16), BondOrder::Double),
        b_allene_f17,
        b_allene_c18,
        SceneBond::new(BondId(15), AtomId(16), AtomId(19), BondOrder::Single),
        // Reacting C-Br
        SceneBond::new(BondId(16), AtomId(20), AtomId(21), BondOrder::Single),
    ]);

    let res = apply_mechanism_step(
        &scene,
        &[MechanismArrow {
            kind: ArrowElectronKind::TwoElectron,
            source: ElectronSource::BondPair(BondId(16)),
            sink: ElectronSink::Atom(AtomId(21)),
        }],
    )
    .expect("mechanism step with spectator sulfoxide/selenoxide/phosphine oxide/allene");

    // Tetrahedral oxo heteroatom wedges and CIP labels must remain intact.
    assert_eq!(res.next_scene.bond(BondId(2)).unwrap().stereo, BondStereo::SolidWedge);
    assert_eq!(res.next_scene.atom(AtomId(1)).unwrap().cip.as_deref(), Some("R"));
    assert_eq!(res.next_scene.bond(BondId(5)).unwrap().stereo, BondStereo::HashedWedge);
    assert_eq!(res.next_scene.atom(AtomId(5)).unwrap().cip.as_deref(), Some("S"));
    assert_eq!(res.next_scene.bond(BondId(10)).unwrap().stereo, BondStereo::SolidWedge);
    assert_eq!(res.next_scene.atom(AtomId(9)).unwrap().cip.as_deref(), Some("R"));

    // Axial allene terminal wedges must remain intact.
    assert_eq!(res.next_scene.bond(BondId(13)).unwrap().stereo, BondStereo::SolidWedge);
    assert_eq!(res.next_scene.bond(BondId(14)).unwrap().stereo, BondStereo::HashedWedge);
}

//! Comprehensive unit and integration tests for `chem_model::chem_ext` and `chem_model::tlc`.
//!
//! Covers:
//! - Polymer & Markush repeat-unit brackets (`BracketKind`, `RepeatPattern`, crossing-bond
//!   topology, subscript/superscript repeat labels, repeat-unit MW, V3000 SGROUP & JSON
//!   round-trips, R-group Markush enumeration).
//! - Organometallic & coordination chemistry (`Hapticity` η²–η⁸, `η⁵-Cp` ferrocene and
//!   `η⁶-benzene` sandwich centroid helpers, dative Pd–P & zero-order bonds, wavy &
//!   front-undercut bonds, metal-aware valence validation, enhanced stereo, 2D NMR overlays).
//! - Rich-text scientific markup spans (`Bold`, `Italic`, `Sub`, `Sup`, `Color`, `Greek`/`Symbol`,
//!   deterministic parser/serializer round-trips, plain-text extraction, malformed/unclosed tags,
//!   adversarial nesting, and XSS/XML escaping).
//! - TLC plate model (`TlcPlate`, `TlcLane`, `TlcSpot`, `TlcStain`, `Rf` clamping/validation,
//!   lane/spot caps, stain palettes, standalone SVG output, and adversarial XML/color sanitization).

use std::f64::consts::PI;

use chem_model::chem_ext::{
    BracketKind, ChemExtError, ChemExtOverlay, ConnectivityOverlayArc, CoordinationBond,
    CorrelationKind, EnhancedStereoGroup, EnhancedStereoKind, FrontUndercutBond, HapticGroup,
    Hapticity, MAX_MARKUSH_PRODUCTS, MarkupScript, PolymerBracket, PolymerConnectivity, RGroupDef,
    RGroupMember, RGroupTable, RepeatPattern, RichMarkup, RichMarkupSpan, RichSpanKind,
    SandwichComplex, WavyBond, WavyBondPurpose, ZeroOrderStyle, compute_repeat_unit_mw,
    compute_ring_centroid, enhanced_stereo_map, enumerate_markush_combinations, escape_xml_strict,
    extract_plain_text, format_hapticity_label, format_v3000_enhanced_stereo,
    format_v3000_enhanced_stereo_for_scene, format_v3000_sgroup_block,
    format_v3000_sgroup_block_for_scene, is_coordination_metal, is_lanthanide_or_actinide,
    is_transition_metal, lookup_greek_or_symbol, metal_coordination_site_count, parse_rich_markup,
    parse_v3000_enhanced_stereo, parse_v3000_enhanced_stereo_for_scene, parse_v3000_sgroup_block,
    parse_v3000_sgroup_block_for_scene, serialize_rich_markup, validate_organometallic_valence,
};
use chem_model::tlc::{
    DEFAULT_TLC_HEIGHT_PT, DEFAULT_TLC_WIDTH_PT, MAX_SPOT_RADIUS_PT, MAX_SPOTS_PER_LANE,
    MAX_TLC_LANES, MIN_SPOT_RADIUS_PT, TlcLane, TlcPlate, TlcSpot, TlcSpotShape, TlcStain,
    TlcStainPreset, TlcValidationError, clamp_rf, render_tlc_svg,
};
use chem_model::{
    AtomId, BondId, BondOrder, DEFAULT_STYLE_ID, Point2D, SceneAtom, SceneBond, SceneGraph,
    to_canonical_json_string,
};

// ============================================================================
// Scene Builders
// ============================================================================

/// Builds `HO-[CH2-CH2-O]-H` (polyethylene glycol, PEG) for repeat-unit bracket testing.
///
/// Atom IDs:
/// - `a_1`: external left OH oxygen
/// - `a_2`: repeat-unit CH2 carbon
/// - `a_3`: repeat-unit CH2 carbon
/// - `a_4`: repeat-unit ether oxygen
/// - `a_5`: external right H cap
fn build_peg_scene() -> SceneGraph {
    let mut g = SceneGraph::new(DEFAULT_STYLE_ID);
    let mut o_left = SceneAtom::new(AtomId(1), "O", 0.0, 0.0);
    o_left.implicit_h = 1;
    let mut c1 = SceneAtom::new(AtomId(2), "C", 14.4, 0.0);
    c1.implicit_h = 2;
    let mut c2 = SceneAtom::new(AtomId(3), "C", 28.8, 0.0);
    c2.implicit_h = 2;
    let o_mid = SceneAtom::new(AtomId(4), "O", 43.2, 0.0);
    let h_right = SceneAtom::new(AtomId(5), "H", 57.6, 0.0);

    g.atoms.extend([o_left, c1, c2, o_mid, h_right]);
    g.bonds.extend([
        SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
        SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Single),
        SceneBond::new(BondId(3), AtomId(3), AtomId(4), BondOrder::Single),
        SceneBond::new(BondId(4), AtomId(4), AtomId(5), BondOrder::Single),
    ]);
    g.validate().expect("PEG scene must be valid");
    g
}

fn add_regular_polygon_ring(
    scene: &mut SceneGraph,
    start_atom_id: u64,
    start_bond_id: u64,
    center: Point2D,
    radius_pt: f64,
    sides: usize,
) -> Vec<AtomId> {
    let mut ids = Vec::with_capacity(sides);
    for i in 0..sides {
        let angle = 2.0 * PI * (i as f64) / (sides as f64);
        let aid = AtomId(start_atom_id + i as u64);
        let mut c = SceneAtom::new(
            aid,
            "C",
            center.x + radius_pt * angle.cos(),
            center.y + radius_pt * angle.sin(),
        );
        c.implicit_h = 1;
        scene.atoms.push(c);
        ids.push(aid);
    }
    for i in 0..sides {
        let next = (i + 1) % sides;
        scene.bonds.push(SceneBond::new(
            BondId(start_bond_id + i as u64),
            ids[i],
            ids[next],
            BondOrder::Aromatic,
        ));
    }
    ids
}

/// Builds a symmetric ferrocene `[Fe(η⁵-Cp)2]` scene with Fe at `(0, 0)`, upper Cp centered at
/// `(0, 20)`, and lower Cp centered at `(0, -20)`.
fn build_ferrocene_scene() -> (SceneGraph, AtomId, Vec<AtomId>, Vec<AtomId>) {
    let mut g = SceneGraph::new(DEFAULT_STYLE_ID);
    let fe = AtomId(1);
    g.atoms.push(SceneAtom::new(fe, "Fe", 0.0, 0.0));
    let upper = add_regular_polygon_ring(&mut g, 10, 10, Point2D::new(0.0, 20.0), 10.0, 5);
    let lower = add_regular_polygon_ring(&mut g, 20, 20, Point2D::new(0.0, -20.0), 10.0, 5);
    g.validate().expect("ferrocene scene must be valid");
    (g, fe, upper, lower)
}

/// Builds an `η⁶-benzene` chromium tricarbonyl / piano-stool scene.
fn build_eta6_benzene_scene() -> (SceneGraph, AtomId, Vec<AtomId>) {
    let mut g = SceneGraph::new(DEFAULT_STYLE_ID);
    let cr = AtomId(1);
    g.atoms.push(SceneAtom::new(cr, "Cr", 0.0, -18.0));
    let ring = add_regular_polygon_ring(&mut g, 10, 10, Point2D::new(0.0, 12.0), 14.4, 6);
    g.validate().expect("benzene-Cr scene must be valid");
    (g, cr, ring)
}

/// Builds `PdCl2(PPh3)2`-like complex using dative `P -> Pd` bonds and covalent `Pd-Cl` bonds.
fn build_pd_phosphine_scene() -> (SceneGraph, AtomId, AtomId, AtomId) {
    let mut g = SceneGraph::new(DEFAULT_STYLE_ID);
    let pd = AtomId(1);
    let p1 = AtomId(2);
    let p2 = AtomId(3);
    let cl1 = AtomId(4);
    let cl2 = AtomId(5);
    // Methyl groups on P1/P2 (representing simplified PMe3 donors)
    g.atoms.extend([
        SceneAtom::new(pd, "Pd", 0.0, 0.0),
        SceneAtom::new(p1, "P", -16.0, 0.0),
        SceneAtom::new(p2, "P", 16.0, 0.0),
        SceneAtom::new(cl1, "Cl", 0.0, 16.0),
        SceneAtom::new(cl2, "Cl", 0.0, -16.0),
        SceneAtom::new(AtomId(6), "C", -26.0, 10.0),
        SceneAtom::new(AtomId(7), "C", -26.0, 0.0),
        SceneAtom::new(AtomId(8), "C", -26.0, -10.0),
        SceneAtom::new(AtomId(9), "C", 26.0, 10.0),
        SceneAtom::new(AtomId(10), "C", 26.0, 0.0),
        SceneAtom::new(AtomId(11), "C", 26.0, -10.0),
    ]);
    g.bonds.extend([
        SceneBond::new(BondId(1), pd, cl1, BondOrder::Single),
        SceneBond::new(BondId(2), pd, cl2, BondOrder::Single),
        SceneBond::new(BondId(3), p1, AtomId(6), BondOrder::Single),
        SceneBond::new(BondId(4), p1, AtomId(7), BondOrder::Single),
        SceneBond::new(BondId(5), p1, AtomId(8), BondOrder::Single),
        SceneBond::new(BondId(6), p2, AtomId(9), BondOrder::Single),
        SceneBond::new(BondId(7), p2, AtomId(10), BondOrder::Single),
        SceneBond::new(BondId(8), p2, AtomId(11), BondOrder::Single),
    ]);
    g.validate().expect("Pd-phosphine scene must be valid");
    (g, pd, p1, p2)
}

// ============================================================================
// 1. Polymer & Markush Brackets
// ============================================================================

#[test]
fn polymer_brackets_patterns_labels_crossing_topology_and_json_roundtrip() {
    let scene = build_peg_scene();
    let unit_atoms = vec![AtomId(2), AtomId(3), AtomId(4)];
    let cross_bonds = vec![BondId(1), BondId(4)];

    let sru = PolymerBracket::new(
        "peg_sru",
        BracketKind::Square,
        "n",
        unit_atoms.clone(),
        cross_bonds.clone(),
    )
    .with_repeat_count_hint(10.0);

    let ht = PolymerBracket::new(
        "peg_ht",
        BracketKind::Square,
        "m",
        unit_atoms.clone(),
        cross_bonds.clone(),
    )
    .with_pattern(RepeatPattern::HeadToTail);

    let hh = PolymerBracket::new(
        "peg_hh",
        BracketKind::Round,
        "10–20",
        unit_atoms.clone(),
        cross_bonds.clone(),
    )
    .with_pattern(RepeatPattern::HeadToHead);

    let ran = PolymerBracket::new(
        "cop_ran",
        BracketKind::Curly,
        "x",
        unit_atoms.clone(),
        cross_bonds.clone(),
    )
    .with_pattern(RepeatPattern::Random)
    .with_superscript("stat");

    let alt = PolymerBracket::new(
        "cop_alt",
        BracketKind::Square,
        "y",
        unit_atoms.clone(),
        cross_bonds.clone(),
    )
    .with_pattern(RepeatPattern::Alternating);

    let blk = PolymerBracket::new(
        "cop_blk",
        BracketKind::Square,
        "z",
        unit_atoms.clone(),
        cross_bonds.clone(),
    )
    .with_pattern(RepeatPattern::Block);

    let markush = PolymerBracket::new(
        "mk_1",
        BracketKind::Curly,
        "0–3",
        unit_atoms.clone(),
        cross_bonds.clone(),
    )
    .with_pattern(RepeatPattern::Markush)
    .with_superscript("R1");

    // Check subscript & effective superscript repeat labels.
    assert_eq!(sru.subscript_label(), "n");
    assert_eq!(sru.effective_superscript_label(), None);
    assert_eq!(ht.connectivity, PolymerConnectivity::HeadToTail);
    assert_eq!(ht.effective_superscript_label(), Some("ht"));
    assert_eq!(hh.connectivity, PolymerConnectivity::HeadToHead);
    assert_eq!(hh.effective_superscript_label(), Some("hh"));
    assert_eq!(ran.effective_superscript_label(), Some("stat"));
    assert_eq!(alt.effective_superscript_label(), Some("alt"));
    assert_eq!(blk.effective_superscript_label(), Some("block"));
    assert_eq!(markush.effective_superscript_label(), Some("R1"));

    // Crossing-bond topology resolution & scene validation.
    let brackets = vec![sru.clone(), ht, hh, ran, alt, blk, markush];
    for b in &brackets {
        b.validate_against_scene(&scene)
            .expect("valid polymer/Markush bracket must pass validation");
        let topo = b
            .crossing_bond_topology(&scene)
            .expect("crossing-bond topology must resolve");
        assert_eq!(topo.len(), 2);
        assert_eq!(topo[0].bond_id, BondId(1));
        assert_eq!(topo[0].inside_atom, AtomId(2));
        assert_eq!(topo[0].outside_atom, AtomId(1));
        assert_eq!(topo[0].bond_order, BondOrder::Single);
        assert_eq!(topo[1].bond_id, BondId(4));
        assert_eq!(topo[1].inside_atom, AtomId(4));
        assert_eq!(topo[1].outside_atom, AtomId(5));
    }

    // Inferred crossing bonds when `crossed_bond_ids` is empty.
    let inferred = PolymerBracket::new("inferred", BracketKind::Square, "n", unit_atoms, vec![])
        .crossing_bond_topology(&scene)
        .expect("inferred topology must resolve");
    assert_eq!(inferred.len(), 2);

    // Repeat-unit MW calculation for PEG `-[CH2-CH2-O]-`: C2H4O ≈ 44.0526 Da, end groups H2O ≈ 18.015 Da.
    let mw = compute_repeat_unit_mw(&scene, &sru);
    assert_eq!(mw.repeat_unit_formula, "C2H4O");
    assert!((mw.unit_average_mw - 44.0526).abs() < 0.05);
    assert!((mw.end_group_average_mw - 18.015).abs() < 0.05);
    let est_poly = mw.estimated_polymer_mw.expect("10-mer MW estimate");
    assert!((est_poly - mw.unit_average_mw * 10.0).abs() < 1e-6);
    let est_total = mw.estimated_total_mw.expect("total MW estimate");
    assert!((est_total - (est_poly + mw.end_group_average_mw)).abs() < 1e-6);

    // Canonical JSON round-trip across all bracket patterns.
    let json = to_canonical_json_string(&brackets).expect("canonical JSON encode");
    let decoded: Vec<PolymerBracket> = serde_json::from_str(&json).expect("JSON decode");
    assert_eq!(decoded, brackets);

    // Legacy JSON without `repeat_pattern` or `superscript_label` deserializes cleanly.
    let legacy_json = r#"{
        "id": "legacy_sru",
        "kind": "square",
        "repeat_label": "n",
        "connectivity": "head_to_tail",
        "crossed_bond_ids": ["b_1", "b_4"],
        "atom_ids": ["a_2", "a_3", "a_4"]
    }"#;
    let legacy: PolymerBracket =
        serde_json::from_str(legacy_json).expect("legacy JSON must parse");
    assert_eq!(legacy.repeat_pattern, RepeatPattern::Sru);
    assert_eq!(legacy.superscript_label, None);

    // V3000 SGROUP round-trip for all patterns (direct and scene-mapped).
    let v3000 = format_v3000_sgroup_block(&brackets);
    assert!(v3000.contains("M  V30 BEGIN SGROUP"));
    assert!(v3000.contains("M  V30 END SGROUP"));
    let parsed = parse_v3000_sgroup_block(&v3000).expect("V3000 SGROUP must parse");
    assert_eq!(parsed, brackets);

    let v3000_scene =
        format_v3000_sgroup_block_for_scene(&scene, &brackets).expect("scene V3000 format");
    let parsed_scene =
        parse_v3000_sgroup_block_for_scene(&scene, &v3000_scene).expect("scene V3000 parse");
    assert_eq!(parsed_scene, brackets);
}

#[test]
fn polymer_bracket_validation_rejects_invalid_topology_and_adversarial_v3000() {
    let scene = build_peg_scene();

    // Internal bond (a_2-a_3 = b_2) listed as crossing bond must fail.
    let bad_internal = PolymerBracket::new(
        "bad_internal",
        BracketKind::Square,
        "n",
        vec![AtomId(2), AtomId(3), AtomId(4)],
        vec![BondId(2)],
    );
    assert!(matches!(
        bad_internal.validate_against_scene(&scene),
        Err(ChemExtError::InvalidPolymerBracket { .. })
    ));

    // Duplicate crossed bond must fail.
    let dup_bond = PolymerBracket::new(
        "dup_bond",
        BracketKind::Square,
        "n",
        vec![AtomId(2), AtomId(3), AtomId(4)],
        vec![BondId(1), BondId(1)],
    );
    assert!(matches!(
        dup_bond.validate_against_scene(&scene),
        Err(ChemExtError::InvalidPolymerBracket { .. })
    ));

    // Non-finite / negative repeat_count_hint must fail.
    let bad_hint = PolymerBracket::new(
        "bad_hint",
        BracketKind::Square,
        "n",
        vec![AtomId(2)],
        vec![BondId(1), BondId(2)],
    )
    .with_repeat_count_hint(f64::NAN);
    assert!(matches!(
        bad_hint.validate_against_scene(&scene),
        Err(ChemExtError::InvalidPolymerBracket { .. })
    ));

    // Adversarial V3000 inputs must return Err, never panic or OOM.
    for hostile in [
        "M  V30 BEGIN SGROUP\nM  V30 1 SRU 1 ATOMS=(99999999999 1)\nM  V30 END SGROUP\n",
        "M  V30 BEGIN SGROUP\nM  V30 0 SRU 0 ATOMS=(1 1)\nM  V30 END SGROUP\n",
        "M  V30 BEGIN SGROUP\nM  V30 1 SRU 1 CONNECT=BOGUS\nM  V30 END SGROUP\n",
        "M  V30 BEGIN SGROUP\nM  V30 1 SRU 1 MULT=-5\nM  V30 END SGROUP\n",
        "M  V30 BEGIN SGROUP\nM  V30 1 SRU 1 LABEL=\"unterminated\nM  V30 END SGROUP\n",
        "M  V30 BEGIN SGROUP\nM  V30 1 SRU 1 ATOMS=(1 1)\n", // missing END SGROUP
    ] {
        assert!(
            parse_v3000_sgroup_block(hostile).is_err(),
            "hostile V3000 SGROUP must be rejected: {hostile}"
        );
    }
}

#[test]
fn markush_rgroup_enumeration_remaps_rings_and_enforces_hard_cap() {
    let table = RGroupTable::new(
        "2",
        vec![
            RGroupDef::new(
                1,
                vec![
                    RGroupMember::new("Ph", "c1ccccc1"),
                    RGroupMember::new("H", "H"),
                ],
            ),
            RGroupDef::new(
                2,
                vec![
                    RGroupMember::new("OMe", "OC"),
                    RGroupMember::new("Cy", "C1CCCCC1"),
                ],
            ),
        ],
    );

    let res = enumerate_markush_combinations("c1ccc([*:1])cc1([*:2])", &table, 64)
        .expect("Markush enumeration must succeed");
    assert_eq!(res.total_combinations, 4);
    assert!(!res.truncated);
    assert_eq!(res.products.len(), 4);
    assert_eq!(res.products[0].compound_code, "2a");
    assert_eq!(res.products[0].display_label, "2a (R1=Ph, R2=OMe)");
    // Core uses ring `1`, so substituted phenyl ring digit must be remapped to `2`.
    assert!(res.products[0].smiles.contains("c2ccccc2"));
    // Both Ph (ring 2) and Cy (ring 3) must have distinct ring digits.
    assert!(res.products[1].smiles.contains("c2ccccc2"));
    assert!(res.products[1].smiles.contains("C3CCCCC3"));
    // Hydrogen branch `([*:1])` elides cleanly on achiral aromatic carbon.
    assert!(!res.products[2].smiles.contains("[*:1]"));
    assert!(!res.products[2].smiles.contains("[H]"));

    // Hard cap enforcement (`MAX_MARKUSH_PRODUCTS = 512`) even if caller requests usize::MAX.
    let big_members: Vec<RGroupMember> = (0..30)
        .map(|i| RGroupMember::new(format!("M{i}"), "C"))
        .collect();
    let big_table = RGroupTable::new(
        "3",
        vec![
            RGroupDef::new(1, big_members.clone()),
            RGroupDef::new(2, big_members),
        ],
    );
    let capped = enumerate_markush_combinations("c1ccc([*:1])cc1[*:2]", &big_table, usize::MAX)
        .expect("capped enumeration must succeed");
    assert_eq!(capped.total_combinations, 900);
    assert_eq!(capped.effective_cap, MAX_MARKUSH_PRODUCTS);
    assert!(capped.truncated);
    assert_eq!(capped.products.len(), MAX_MARKUSH_PRODUCTS);

    // Invalid Markush specs must return Err.
    assert!(enumerate_markush_combinations("   ", &table, 10).is_err());
    assert!(
        enumerate_markush_combinations(
            "CC[*:1]",
            &RGroupTable::new("1", vec![RGroupDef::new(0, vec![RGroupMember::new("Me", "C")])]),
            10,
        )
        .is_err()
    );
}

// ============================================================================
// 2. Organometallic Hapticity, Sandwich Centroids, Dative / Wavy / Undercut Bonds
// ============================================================================

#[test]
fn hapticity_eta2_through_eta8_helpers_and_label_parsing() {
    assert_eq!(Hapticity::ALL.len(), 7);
    let expected = [
        (Hapticity::Eta2, 2, "η²", "eta-2"),
        (Hapticity::Eta3, 3, "η³", "eta-3"),
        (Hapticity::Eta4, 4, "η⁴", "eta-4"),
        (Hapticity::Eta5, 5, "η⁵", "eta-5"),
        (Hapticity::Eta6, 6, "η⁶", "eta-6"),
        (Hapticity::Eta7, 7, "η⁷", "eta-7"),
        (Hapticity::Eta8, 8, "η⁸", "eta-8"),
    ];
    for (eta, count, unicode, ascii) in expected {
        assert_eq!(eta.count(), count);
        assert_eq!(Hapticity::from_count(count), Some(eta));
        assert_eq!(eta.label(), unicode);
        assert_eq!(eta.ascii_label(), ascii);
        assert_eq!(format_hapticity_label(count), unicode);
        assert_eq!(Hapticity::from_label(unicode), Some(eta));
        assert_eq!(Hapticity::from_label(ascii), Some(eta));
        assert_eq!(Hapticity::from_label(&format!("η{count}")), Some(eta));
        assert_eq!(Hapticity::from_label(&format!("ETA{count}")), Some(eta));
        assert_eq!(Hapticity::from_label(&format!("h{count}")), Some(eta));

        let ring: Vec<AtomId> = (10..10 + count as u64).map(AtomId).collect();
        let hg = HapticGroup::try_eta(AtomId(1), eta, ring.clone()).expect("valid eta group");
        assert_eq!(hg.hapticity(), count);
        assert_eq!(hg.eta_order(), Some(eta));
        assert_eq!(hg.hapticity_label, unicode);
    }

    assert_eq!(Hapticity::from_count(1), None);
    assert_eq!(Hapticity::from_count(9), None);
    assert_eq!(Hapticity::from_label("eta-9"), None);
    assert_eq!(Hapticity::from_label("bogus"), None);

    // Direct convenience constructors η²..η⁸.
    assert!(HapticGroup::eta2(AtomId(1), vec![AtomId(2), AtomId(3)]).is_ok());
    assert!(HapticGroup::eta3(AtomId(1), vec![AtomId(2), AtomId(3), AtomId(4)]).is_ok());
    assert!(HapticGroup::eta4(AtomId(1), (2..=5).map(AtomId).collect()).is_ok());
    assert!(HapticGroup::eta5(AtomId(1), (2..=6).map(AtomId).collect()).is_ok());
    assert!(HapticGroup::eta6(AtomId(1), (2..=7).map(AtomId).collect()).is_ok());
    assert!(HapticGroup::eta7(AtomId(1), (2..=8).map(AtomId).collect()).is_ok());
    assert!(HapticGroup::eta8(AtomId(1), (2..=9).map(AtomId).collect()).is_ok());

    // Wrong atom count, duplicates, and metal inside ring must error.
    assert!(HapticGroup::eta5(AtomId(1), vec![AtomId(2), AtomId(3)]).is_err());
    assert!(
        HapticGroup::eta5(
            AtomId(1),
            vec![AtomId(2), AtomId(2), AtomId(3), AtomId(4), AtomId(5)],
        )
        .is_err()
    );
    assert!(
        HapticGroup::eta5(
            AtomId(1),
            vec![AtomId(1), AtomId(2), AtomId(3), AtomId(4), AtomId(5)],
        )
        .is_err()
    );
}

#[test]
fn ferrocene_eta5_cp_and_eta6_benzene_sandwich_centroids_and_valence() {
    let (fc_scene, fe, upper_cp, lower_cp) = build_ferrocene_scene();
    assert!(is_transition_metal("Fe"));
    assert!(is_coordination_metal("Fe"));
    assert!(is_lanthanide_or_actinide("U"));
    assert!(!is_transition_metal("C"));

    let ferrocene =
        SandwichComplex::ferrocene(fe, upper_cp.clone(), lower_cp.clone()).expect("ferrocene");
    assert_eq!(ferrocene.upper_ring.hapticity_label, "η⁵");
    assert_eq!(ferrocene.lower_ring.hapticity_label, "η⁵");

    let geom = ferrocene
        .centroid_geometry(&fc_scene)
        .expect("ferrocene geometry must compute");
    assert!((geom.upper_centroid.x - 0.0).abs() < 1e-6);
    assert!((geom.upper_centroid.y - 20.0).abs() < 1e-6);
    assert!((geom.lower_centroid.x - 0.0).abs() < 1e-6);
    assert!((geom.lower_centroid.y - (-20.0)).abs() < 1e-6);
    assert!((geom.axis_midpoint.x - 0.0).abs() < 1e-6);
    assert!((geom.axis_midpoint.y - 0.0).abs() < 1e-6);
    assert!((geom.upper_distance_pt - 20.0).abs() < 1e-6);
    assert!((geom.lower_distance_pt - 20.0).abs() < 1e-6);
    assert!((geom.centroid_angle_deg - 180.0).abs() < 1e-6);
    let ideal = ferrocene
        .ideal_metal_position(&fc_scene)
        .expect("ideal metal center");
    assert!((ideal.x).abs() < 1e-6 && (ideal.y).abs() < 1e-6);

    let haptic_groups = ferrocene.haptic_groups();
    let valence = validate_organometallic_valence(&fc_scene, &[], &haptic_groups)
        .expect("ferrocene organometallic validation must succeed");
    assert!(valence.valid);
    assert_eq!(valence.metal_centers, vec![fe]);
    assert_eq!(
        metal_coordination_site_count(&fc_scene, fe, &[], &haptic_groups),
        2
    );

    // Overlapping rings in a sandwich complex must be rejected.
    let mut overlapping = lower_cp;
    overlapping[0] = upper_cp[0];
    assert!(SandwichComplex::ferrocene(fe, upper_cp, overlapping).is_err());

    // η⁶-benzene coordination to Cr.
    let (bz_scene, cr, bz_ring) = build_eta6_benzene_scene();
    let eta6 = HapticGroup::eta6(cr, bz_ring.clone()).expect("η⁶-benzene group");
    assert_eq!(eta6.hapticity_label, "η⁶");
    let centroid = eta6
        .ring_centroid(&bz_scene)
        .expect("benzene centroid must compute");
    assert!((centroid.x - 0.0).abs() < 1e-6);
    assert!((centroid.y - 12.0).abs() < 1e-6);
    assert_eq!(
        compute_ring_centroid(&bz_scene, &bz_ring),
        Some(centroid)
    );
    let bz_report = validate_organometallic_valence(&bz_scene, &[], &[eta6])
        .expect("η⁶-benzene-Cr must validate");
    assert!(bz_report.valid);
}

#[test]
fn dative_pd_p_bonds_wavy_and_front_undercut_bonds_and_overlay_roundtrip() {
    let (mut scene, pd, p1, p2) = build_pd_phosphine_scene();

    let d1 = CoordinationBond::try_dative(&scene, p1, pd).expect("P1 -> Pd dative bond");
    let d2 = CoordinationBond::try_dative(&scene, p2, pd).expect("P2 -> Pd dative bond");
    assert_eq!(d1.v3000_bond_type(), 9);
    assert_eq!(d1.endpoints(), (p1, pd));

    // Non-metal acceptor must be rejected by `try_dative`.
    assert!(CoordinationBond::try_dative(&scene, p1, AtomId(6)).is_err());
    // Self-loop must be rejected.
    assert!(CoordinationBond::try_dative(&scene, pd, pd).is_err());

    let hbond = CoordinationBond::zero_order(AtomId(4), AtomId(6), ZeroOrderStyle::Dashed);
    assert_eq!(hbond.v3000_bond_type(), 10);

    let coord_bonds = vec![d1, d2, hbond];
    let report = validate_organometallic_valence(&scene, &coord_bonds, &[])
        .expect("PdCl2(PMe3)2 validation must succeed");
    assert!(report.valid, "unexpected valence issues: {:?}", report.issues);
    assert_eq!(report.metal_centers, vec![pd]);
    // 2 direct Pd-Cl bonds + 2 dative P->Pd bonds = 4 coordination sites (zero-order excluded).
    assert_eq!(metal_coordination_site_count(&scene, pd, &coord_bonds, &[]), 4);

    // Wavy bond & front-undercut crossing bond geometry.
    let wavy = WavyBond::new(AtomId(6), AtomId(7), WavyBondPurpose::AttachmentCut);
    wavy.validate_against_scene(&scene)
        .expect("valid wavy bond");
    assert!(
        WavyBond::new(AtomId(6), AtomId(6), WavyBondPurpose::StereoUnspecified)
            .validate_against_scene(&scene)
            .is_err()
    );

    // Add two crossing diagonal bonds (0,0)-(10,10) and (0,10)-(10,0) intersecting at (5,5).
    scene.atoms.extend([
        SceneAtom::new(AtomId(50), "C", 0.0, 0.0),
        SceneAtom::new(AtomId(51), "C", 10.0, 10.0),
        SceneAtom::new(AtomId(52), "C", 0.0, 10.0),
        SceneAtom::new(AtomId(53), "C", 10.0, 0.0),
    ]);
    scene.bonds.extend([
        SceneBond::new(BondId(50), AtomId(50), AtomId(51), BondOrder::Single),
        SceneBond::new(BondId(51), AtomId(52), AtomId(53), BondOrder::Single),
    ]);
    let undercut = FrontUndercutBond::new(BondId(50), BondId(51));
    undercut
        .validate_against_scene(&scene)
        .expect("valid front-undercut bond");
    let pt = undercut
        .crossing_point(&scene)
        .expect("diagonal bonds must intersect");
    assert!((pt.x - 5.0).abs() < 1e-6 && (pt.y - 5.0).abs() < 1e-6);

    // Non-intersecting bonds return None for crossing_point.
    let non_crossing = FrontUndercutBond::new(BondId(3), BondId(6));
    assert!(non_crossing.crossing_point(&scene).is_none());
    assert!(
        FrontUndercutBond::new(BondId(50), BondId(50))
            .validate_against_scene(&scene)
            .is_err()
    );

    // Enhanced stereo V3000 round-trip: emits standard CTfile STEREL / STERAC tags
    // and retains STEOR / STEAND as parser aliases.
    let stereo_groups = vec![
        EnhancedStereoGroup::abs(vec![AtomId(6)]),
        EnhancedStereoGroup::or(1, vec![AtomId(7), AtomId(8)]),
        EnhancedStereoGroup::and(2, vec![AtomId(9)]),
    ];
    let stereo_block =
        format_v3000_enhanced_stereo(&stereo_groups).expect("format enhanced stereo");
    assert!(stereo_block.contains("MDLV30/STEABS"));
    assert!(stereo_block.contains("MDLV30/STEREL1"));
    assert!(stereo_block.contains("MDLV30/STERAC2"));
    let parsed_stereo = parse_v3000_enhanced_stereo(&stereo_block).expect("parse enhanced stereo");
    assert_eq!(parsed_stereo, stereo_groups);
    let alias_stereo = "M  V30 BEGIN COLLECTION\nM  V30 MDLV30/STEOR1 ATOMS=(1 2)\nM  V30 MDLV30/STEAND2 ATOMS=(1 3)\nM  V30 END COLLECTION\n";
    let parsed_alias = parse_v3000_enhanced_stereo(alias_stereo).expect("parse STEOR/STEAND alias");
    assert_eq!(parsed_alias[0].kind, EnhancedStereoKind::Or { group_id: 1 });
    assert_eq!(parsed_alias[1].kind, EnhancedStereoKind::And { group_id: 2 });
    let scene_stereo_block = format_v3000_enhanced_stereo_for_scene(&scene, &stereo_groups)
        .expect("scene-mapped stereo format");
    let scene_stereo_rt = parse_v3000_enhanced_stereo_for_scene(&scene, &scene_stereo_block)
        .expect("scene-mapped stereo parse");
    assert_eq!(scene_stereo_rt, stereo_groups);
    assert_eq!(enhanced_stereo_map(&stereo_groups).len(), 3);

    // 2D NMR overlay arcs validation.
    let hmbc = ConnectivityOverlayArc::new(
        AtomId(6),
        AtomId(7),
        CorrelationKind::Hmbc,
        Some("3J_CH".to_owned()),
    );
    hmbc.validate_against_scene(&scene).expect("valid HMBC arc");
    assert!(CorrelationKind::Hmbc.is_directional());
    assert!(CorrelationKind::Noesy.is_through_space());
    // Self-loop allowed only for HSQC.
    assert!(
        ConnectivityOverlayArc::new(AtomId(6), AtomId(6), CorrelationKind::Hsqc, None)
            .validate_against_scene(&scene)
            .is_ok()
    );
    assert!(
        ConnectivityOverlayArc::new(AtomId(6), AtomId(6), CorrelationKind::Cosy, None)
            .validate_against_scene(&scene)
            .is_err()
    );

    // Full `ChemExtOverlay` JSON round-trip.
    let overlay = ChemExtOverlay {
        polymer_brackets: Vec::new(),
        r_group_table: None,
        enhanced_stereo: stereo_groups,
        coordination_bonds: coord_bonds,
        haptic_groups: Vec::new(),
        wavy_bonds: vec![wavy],
        front_undercut_bonds: vec![undercut],
        nmr_overlays: vec![hmbc],
    };
    let json = to_canonical_json_string(&overlay).expect("overlay JSON");
    let decoded: ChemExtOverlay = serde_json::from_str(&json).expect("overlay decode");
    assert_eq!(decoded, overlay);
}

#[test]
fn organometallic_validator_still_catches_pentavalent_organic_carbon() {
    let mut g = SceneGraph::new(DEFAULT_STYLE_ID);
    let c0 = AtomId(1);
    g.atoms.push(SceneAtom::new(c0, "C", 0.0, 0.0));
    for i in 2..=6 {
        g.atoms.push(SceneAtom::new(AtomId(i), "C", i as f64 * 10.0, 0.0));
        g.bonds
            .push(SceneBond::new(BondId(i), c0, AtomId(i), BondOrder::Single));
    }
    let report = validate_organometallic_valence(&g, &[], &[]).expect("valence check runs");
    assert!(!report.valid);
    assert_eq!(report.issues.len(), 1);
    assert_eq!(report.issues[0].atom_id, c0);
    assert_eq!(report.issues[0].covalent_valence, 5);
    assert_eq!(report.issues[0].max_allowed_valence, 4);
}

// ============================================================================
// 3. Rich-Text Scientific Markup Spans
// ============================================================================

#[test]
fn rich_markup_nested_bold_italic_sub_sup_color_greek_roundtrips() {
    let cases = [
        "<b>H<sub>2</sub>SO<sub>4</sub></b>",
        "<color=#0f766e><b>Ru(bpy)<sub>3</sub><sup>2+</sup></b></color> <i><sym>Delta</sym>G<sup><sym>ddagger</sym></sup></i>",
        "<b><sym>eta</sym><sup>5</sup>-Cp</b>Fe(CO)<sub>2</sub>Me",
        "<i><b><color=#c81e32>k</color><sub>obs</sub></b></i> = 1.4 <sym>times</sym> 10<sup>-3</sup> s<sup>-1</sup> at 25 <sym>deg</sym>C (<sym>pm</sym>0.1)",
        "\\alpha-D-glucose \\rightleftharpoons \\beta-D-glucose (&Delta;H = -1.2 kcal/mol)",
        "2 < 3 & x > 1 \\\\ literal backslash",
        "plain chemistry text without tags",
    ];

    for input in cases {
        let doc = parse_rich_markup(input);
        let serialized = serialize_rich_markup(&doc);
        let reparsed = parse_rich_markup(&serialized);
        assert_eq!(
            reparsed, doc,
            "parse(serialize(parse(input))) must be lossless for `{input}` (serialized: `{serialized}`)"
        );
        // Canonical serialization is idempotent on second pass.
        assert_eq!(serialize_rich_markup(&reparsed), serialized);
        assert_eq!(doc.plain_text(), extract_plain_text(input));
        assert_eq!(reparsed.plain_text(), doc.plain_text());
    }

    // Verify exact parsed structure on rich chemistry formula with nested styles + Greek.
    let doc = RichMarkup::parse(
        "<color=#0F766E><b>\\eta<sup>5</sup>-Cp</b></color> <i><greek>Delta</greek></i>",
    );
    assert_eq!(doc.plain_text(), "η5-Cp Δ");
    assert_eq!(doc.spans.len(), 5);

    // Span 0: η (color=#0f766e, bold, greek_symbol)
    assert_eq!(doc.spans[0].text, "η");
    assert!(doc.spans[0].bold);
    assert!(doc.spans[0].greek_symbol);
    assert_eq!(doc.spans[0].color.as_deref(), Some("#0f766e"));
    assert!(doc.spans[0].has_style(&RichSpanKind::Bold));
    assert!(doc.spans[0].has_style(&RichSpanKind::Greek));
    assert!(doc.spans[0].has_style(&RichSpanKind::Color("#0f766e".to_owned())));
    assert!(doc.spans[0].active_kinds().contains(&RichSpanKind::Greek));

    // Span 1: 5 (color=#0f766e, bold, Sup)
    assert_eq!(doc.spans[1].text, "5");
    assert_eq!(doc.spans[1].script, MarkupScript::Sup);
    assert!(doc.spans[1].has_style(&RichSpanKind::Sup));

    // Span 2: -Cp (color=#0f766e, bold)
    assert_eq!(doc.spans[2].text, "-Cp");
    assert!(doc.spans[2].bold);

    // Span 3: space (plain)
    assert!(doc.spans[3].has_style(&RichSpanKind::Plain));

    // Span 4: Δ (italic, greek_symbol)
    assert_eq!(doc.spans[4].text, "Δ");
    assert!(doc.spans[4].italic);
    assert!(doc.spans[4].greek_symbol);

    // Canonical serialized markup uses lowercase normalized hex and compact tag diffing.
    assert_eq!(
        doc.serialize(),
        "<color=#0f766e><b><sym>η</sym><sup>5</sup>-Cp</b></color> <i><sym>Δ</sym></i>"
    );

    // Direct span construction + JSON round-trip.
    let manual = RichMarkup::from_spans(vec![
        RichMarkupSpan::from_kind(RichSpanKind::Bold, "H"),
        RichMarkupSpan::from_kind(RichSpanKind::Sub, "2"),
        RichMarkupSpan::plain("O "),
        RichMarkupSpan::greek("alpha"),
    ]);
    assert_eq!(manual.plain_text(), "H2O α");
    assert_eq!(lookup_greek_or_symbol("rightleftharpoons"), Some("⇌"));
    let json = to_canonical_json_string(&manual).expect("RichMarkup JSON");
    let decoded: RichMarkup = serde_json::from_str(&json).expect("RichMarkup decode");
    assert_eq!(decoded, manual);
}

#[test]
fn rich_markup_handles_malformed_unclosed_and_adversarial_tags_without_panicking() {
    // Unclosed tags auto-close cleanly at EOF and round-trip deterministically.
    let unclosed = parse_rich_markup("<b><i>unclosed bold italic");
    assert_eq!(unclosed.plain_text(), "unclosed bold italic");
    assert_eq!(unclosed.spans.len(), 1);
    assert!(unclosed.spans[0].bold && unclosed.spans[0].italic);
    assert_eq!(unclosed.serialize(), "<b><i>unclosed bold italic</i></b>");
    assert_eq!(parse_rich_markup(&unclosed.serialize()), unclosed);

    // Mis-nested overlapping tags unwind cleanly without panicking.
    let misnested = parse_rich_markup("<b><i>one</b>two</i>");
    assert_eq!(misnested.plain_text(), "onetwo");
    assert_eq!(misnested.spans.len(), 2);
    assert!(misnested.spans[0].bold && misnested.spans[0].italic);
    assert!(!misnested.spans[1].bold && misnested.spans[1].italic);
    assert_eq!(parse_rich_markup(&misnested.serialize()), misnested);

    // Stray closing tags and truncated `<` at EOF degrade to literal text safely.
    let stray = parse_rich_markup("foo</b>bar<sub>2<color=#123456");
    assert_eq!(stray.plain_text(), "foo</b>bar2<color=#123456");
    assert_eq!(parse_rich_markup(&stray.serialize()), stray);

    // Multi-byte UTF-8 directly adjacent to `<`, `\`, `&` never slices mid-codepoint.
    let utf8_edge = parse_rich_markup("αβγ<<b>δ\\</b>ε&;ζ<color=#ff00aa>η⁵");
    assert_eq!(parse_rich_markup(&utf8_edge.serialize()), utf8_edge);

    // Deeply nested adversarial payloads run in linear time with zero stack overflow.
    let deep_b = format!("{}X{}", "<b>".repeat(4_000), "</b>".repeat(4_000));
    let parsed_deep = parse_rich_markup(&deep_b);
    assert!(parsed_deep.plain_text().contains('X'));

    let deep_sym = "<sym>".repeat(4_000);
    let _ = parse_rich_markup(&deep_sym);

    let many_lt = "<".repeat(10_000);
    let parsed_lt = parse_rich_markup(&many_lt);
    assert_eq!(parsed_lt.plain_text().len(), 10_000);
}

#[test]
fn rich_markup_xss_and_xml_escaping_prevents_injection() {
    let payloads = [
        "<script>alert('xss')</script>",
        "<b><img src=x onerror=\"alert(1)\"></b>",
        "<color=\"red;onclick=alert(1)\">bad</color>",
        "<color=javascript:alert(1)>bad2</color>",
        "<svg onload=alert(1)>x</svg>",
        "a & b < c > d \"e\" 'f' \u{0000}\u{0007}",
    ];

    for payload in payloads {
        let doc = parse_rich_markup(payload);
        let html = doc.to_escaped_html();
        let tspans = doc.to_svg_tspans();

        for rendered in [&html, &tspans] {
            let lower = rendered.to_ascii_lowercase();
            assert!(
                !lower.contains("<script"),
                "raw <script tag leaked in `{rendered}`"
            );
            assert!(
                !lower.contains("<img"),
                "raw <img tag leaked in `{rendered}`"
            );
            assert!(
                !lower.contains("<svg"),
                "raw <svg tag leaked in `{rendered}`"
            );
            assert!(
                !lower.contains("style=\"color:red"),
                "unvalidated color attribute leaked in `{rendered}`"
            );
            assert!(
                !lower.contains("fill=\"javascript"),
                "javascript color attribute leaked in `{rendered}`"
            );
            assert!(!rendered.contains('\0'), "NUL byte leaked in `{rendered}`");
            assert!(!rendered.contains('\x07'), "BEL control char leaked in `{rendered}`");
        }
    }

    // Even a manually crafted hostile `RichMarkupSpan` struct must sanitize color & escape text.
    let hostile_struct = RichMarkup {
        spans: vec![RichMarkupSpan {
            text: "<script>alert(1)</script>".to_owned(),
            bold: true,
            italic: false,
            script: MarkupScript::Normal,
            color: Some("#ff0000\" onload=\"alert(1)".to_owned()),
            greek_symbol: false,
        }],
    };
    let tspans = hostile_struct.to_svg_tspans();
    assert!(!tspans.contains("onload"));
    assert!(!tspans.contains("<script>"));
    assert!(tspans.contains("&lt;script&gt;alert(1)&lt;/script&gt;"));

    let html = hostile_struct.to_escaped_html();
    assert!(!html.contains("onload"));
    assert!(!html.contains("<script>"));
    assert_eq!(escape_xml_strict("a<b&c\"'d\x00"), "a&lt;b&amp;c&quot;&apos;d");
}

// ============================================================================
// 4. TLC Plate Validation, Stain Palettes & Publication SVG Renderer
// ============================================================================

#[test]
fn tlc_plate_validation_rf_clamping_and_lane_spot_caps() {
    // `clamp_rf` boundary and special-float behavior.
    assert_eq!(clamp_rf(-0.5), 0.0);
    assert_eq!(clamp_rf(-0.0).to_bits(), 0.0_f64.to_bits());
    assert_eq!(clamp_rf(0.42), 0.42);
    assert_eq!(clamp_rf(1.75), 1.0);
    assert_eq!(clamp_rf(f64::NAN), 0.0);
    assert_eq!(clamp_rf(f64::INFINITY), 1.0);
    assert_eq!(clamp_rf(f64::NEG_INFINITY), 0.0);

    // `TlcSpot::new` clamps out-of-range Rf and radius automatically.
    let clamped_spot = TlcSpot::new(1.4, 99.0, TlcSpotShape::Round, "#2d2438", None);
    assert_eq!(clamped_spot.rf, 1.0);
    assert_eq!(clamped_spot.radius_pt, MAX_SPOT_RADIUS_PT);

    let tiny_spot = TlcSpot::new(-0.2, 0.1, TlcSpotShape::Streak, "#2d2438", None);
    assert_eq!(tiny_spot.rf, 0.0);
    assert_eq!(tiny_spot.radius_pt, MIN_SPOT_RADIUS_PT);

    // Direct struct construction with out-of-bounds Rf must fail `validate()`.
    for bad_rf in [-0.01, 1.01, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let plate = TlcPlate::new(
            TlcStain::Uv254,
            vec![TlcLane::new(
                "Rxn",
                vec![TlcSpot {
                    rf: bad_rf,
                    radius_pt: 4.0,
                    shape: TlcSpotShape::Round,
                    color_hex: "#2d2438".to_owned(),
                    label: None,
                }],
            )],
        );
        assert!(
            matches!(
                plate.validate(),
                Err(TlcValidationError::RfOutOfBounds {
                    lane_index: 0,
                    spot_index: 0,
                    ..
                })
            ),
            "bad Rf {bad_rf} must fail validation"
        );
        // Normalized copy always validates cleanly.
        assert!(plate.normalized().validate().is_ok());
    }

    // Invalid dimensions and spot radii must fail `validate()`.
    let bad_dim = TlcPlate {
        width_pt: 0.0,
        ..TlcPlate::default()
    };
    assert!(matches!(
        bad_dim.validate(),
        Err(TlcValidationError::InvalidDimensions { .. })
    ));
    let nan_dim = TlcPlate {
        height_pt: f64::NAN,
        ..TlcPlate::default()
    };
    assert!(matches!(
        nan_dim.validate(),
        Err(TlcValidationError::InvalidDimensions { .. })
    ));
    assert_eq!(nan_dim.normalized().height_pt, DEFAULT_TLC_HEIGHT_PT);
    assert_eq!(bad_dim.normalized().width_pt, DEFAULT_TLC_WIDTH_PT);

    let bad_radius_plate = TlcPlate::new(
        TlcStain::Kmno4,
        vec![TlcLane::new(
            "SM",
            vec![TlcSpot {
                rf: 0.5,
                radius_pt: -2.0,
                shape: TlcSpotShape::Round,
                color_hex: "#d99b26".to_owned(),
                label: None,
            }],
        )],
    );
    assert!(matches!(
        bad_radius_plate.validate(),
        Err(TlcValidationError::InvalidRadius {
            lane_index: 0,
            spot_index: 0,
            ..
        })
    ));

    // Lane cap enforcement (`MAX_TLC_LANES`).
    let too_many_lanes = TlcPlate::new(
        TlcStain::Uv254,
        (0..=MAX_TLC_LANES)
            .map(|i| TlcLane::new(format!("L{i}"), Vec::new()))
            .collect(),
    );
    assert!(matches!(
        too_many_lanes.validate(),
        Err(TlcValidationError::TooManyLanes {
            count,
            max
        }) if count == MAX_TLC_LANES + 1 && max == MAX_TLC_LANES
    ));
    let norm_lanes = too_many_lanes.normalized();
    assert_eq!(norm_lanes.lanes.len(), MAX_TLC_LANES);
    assert!(norm_lanes.validate().is_ok());

    // Spot-per-lane cap enforcement (`MAX_SPOTS_PER_LANE`).
    let too_many_spots = TlcPlate::new(
        TlcStain::Ninhydrin,
        vec![TlcLane::new(
            "Crude",
            (0..=MAX_SPOTS_PER_LANE)
                .map(|i| {
                    TlcSpot::new(
                        (i as f64) / (MAX_SPOTS_PER_LANE as f64),
                        3.5,
                        TlcSpotShape::Round,
                        "#7b2cbf",
                        None,
                    )
                })
                .collect(),
        )],
    );
    assert!(matches!(
        too_many_spots.validate(),
        Err(TlcValidationError::TooManySpots {
            lane_index: 0,
            count,
            max
        }) if count == MAX_SPOTS_PER_LANE + 1 && max == MAX_SPOTS_PER_LANE
    ));
    let norm_spots = too_many_spots.normalized();
    assert_eq!(norm_spots.lanes[0].spots.len(), MAX_SPOTS_PER_LANE);
    assert!(norm_spots.validate().is_ok());
}

#[test]
fn tlc_stain_palettes_svg_output_and_xss_sanitization() {
    // Verify all 6 stain presets expose distinct, valid hex palettes.
    assert_eq!(TlcStain::ALL.len(), 6);
    for &stain in TlcStain::ALL {
        let pal = stain.palette();
        assert!(!pal.display_name.is_empty());
        assert!(pal.background_hex.starts_with('#') && pal.background_hex.len() == 7);
        assert!(pal.default_spot_hex.starts_with('#') && pal.default_spot_hex.len() == 7);
        assert_eq!(pal.background_hex, stain.plate_background_hex());
        assert_eq!(pal.default_spot_hex, stain.default_spot_color_hex());
    }

    // Build a realistic 3-lane reaction monitoring plate with all 3 spot morphologies.
    let mut plate = TlcPlate::new(
        TlcStainPreset::Anisaldehyde,
        vec![
            TlcLane::new(
                "SM",
                vec![TlcSpot::new(
                    0.62,
                    4.2,
                    TlcSpotShape::Round,
                    "#9b2226",
                    Some("1a".to_owned()),
                )],
            ),
            TlcLane::new(
                "Co",
                vec![
                    TlcSpot::new(0.62, 4.0, TlcSpotShape::Round, "#9b2226", None),
                    TlcSpot::new(0.28, 4.5, TlcSpotShape::Streak, "#1d3557", None),
                ],
            ),
            TlcLane::new(
                "Rxn",
                vec![TlcSpot::new(
                    0.28,
                    4.8,
                    TlcSpotShape::Tailing,
                    "#1d3557",
                    Some("Prod".to_owned()),
                )],
            ),
        ],
    );
    plate.title = Some("Suzuki Coupling (2 h)".to_owned());
    plate.eluent = Some("30% EtOAc / Hexanes".to_owned());
    plate.validate().expect("valid 3-lane TLC plate");

    // JSON round-trip.
    let json = to_canonical_json_string(&plate).expect("TLC JSON");
    let decoded: TlcPlate = serde_json::from_str(&json).expect("TLC decode");
    assert_eq!(decoded, plate);

    // Publication SVG verification: baseline, solvent front, ticks, spots, lanes, eluent, stain.
    let svg = render_tlc_svg(&plate);
    assert!(svg.starts_with("<svg xmlns=\"http://www.w3.org/2000/svg\""));
    assert!(svg.trim_end().ends_with("</svg>"));
    assert!(svg.contains("class=\"tlc-plate\""));
    assert!(svg.contains(TlcStain::Anisaldehyde.plate_background_hex()));
    assert!(svg.contains("class=\"tlc-solvent-front\""));
    assert!(svg.contains("stroke-dasharray=\"3,2\""));
    assert!(svg.contains(">SF</text>"));
    assert!(svg.contains("class=\"tlc-baseline\""));
    assert!(svg.contains(">1.0</text>"));
    assert!(svg.contains(">0.5</text>"));
    assert!(svg.contains(">0.0</text>"));
    assert!(svg.contains("<ellipse class=\"tlc-spot\""));
    assert!(svg.contains("<path class=\"tlc-spot\""));
    assert!(svg.contains("1a (0.62)"));
    assert!(svg.contains("Prod (0.28)"));
    assert!(svg.contains(">SM</text>"));
    assert!(svg.contains(">Co</text>"));
    assert!(svg.contains(">Rxn</text>"));
    assert!(svg.contains("class=\"tlc-eluent\""));
    assert!(svg.contains("30% EtOAc / Hexanes · p-Anisaldehyde"));
    assert!(!svg.contains("NaN"));
    assert!(!svg.contains("-0.00"));

    // Adversarial XSS & extreme input test for `render_tlc_svg`: never panics, escapes XML,
    // sanitizes invalid color hexes to stain default, and caps oversized plates cleanly.
    let mut hostile = TlcPlate::new(
        TlcStain::Uv254,
        (0..100)
            .map(|i| {
                TlcLane::new(
                    format!("<script>L{i}</script>"),
                    vec![TlcSpot {
                        rf: if i == 0 { -0.0 } else { f64::NAN },
                        radius_pt: f64::INFINITY,
                        shape: TlcSpotShape::Tailing,
                        color_hex: "red\" onload=\"alert(1)".to_owned(),
                        label: Some("<img src=x onerror=alert(1)>".to_owned()),
                    }],
                )
            })
            .collect(),
    );
    hostile.title = Some("<script>alert('title')</script>".to_owned());
    hostile.eluent = Some("CH2Cl2 & MeOH <10%>".to_owned());
    hostile.width_pt = f64::NAN;
    hostile.height_pt = -100.0;

    let safe_svg = render_tlc_svg(&hostile);
    assert!(safe_svg.starts_with("<svg "));
    assert!(safe_svg.trim_end().ends_with("</svg>"));
    assert!(!safe_svg.contains("<script>"));
    assert!(!safe_svg.contains("<img "));
    assert!(!safe_svg.contains("onload="));
    assert!(!safe_svg.contains("NaN"));
    assert!(!safe_svg.contains("-0.00"));
    assert!(safe_svg.contains("&lt;script&gt;alert(&apos;title&apos;)&lt;/script&gt;"));
    assert!(safe_svg.contains("CH2Cl2 &amp; MeOH &lt;10%&gt;"));
    assert!(safe_svg.contains(TlcStain::Uv254.default_spot_color_hex()));
    // Rendered spot count is bounded by MAX_TLC_LANES (32).
    assert_eq!(safe_svg.matches("class=\"tlc-spot\"").count(), MAX_TLC_LANES);
}

#[test]
fn red10_p1_1_v3000_sgroup_quotes_trailing_hyphen_and_roundtrips() {
    let mut g = build_peg_scene();
    let mut bracket = PolymerBracket::new(
        "poly-",
        BracketKind::Square,
        "n-",
        vec![AtomId(2), AtomId(3), AtomId(4)],
        vec![BondId(1), BondId(4)],
    );
    bracket.superscript_label = Some("cis-".to_owned());

    let block = format_v3000_sgroup_block(&[bracket.clone()]);
    assert!(block.contains("ID=\"poly-\""), "ID must be quoted:\n{block}");
    assert!(block.contains("LABEL=\"n-\""), "LABEL must be quoted:\n{block}");
    assert!(block.contains("SUP=\"cis-\""), "SUP must be quoted:\n{block}");
    for line in block.lines() {
        assert!(
            !line.ends_with('-'),
            "V3000 line must not end in unquoted continuation hyphen: {line}"
        );
    }

    let parsed = parse_v3000_sgroup_block(&block).expect("trailing-hyphen SGROUP must parse");
    assert_eq!(parsed.len(), 1);
    assert_eq!(parsed[0].id, "poly-");
    assert_eq!(parsed[0].repeat_label, "n-");
    assert_eq!(parsed[0].superscript_label.as_deref(), Some("cis-"));

    // Full V3000 export/import round-trip with a subsequent BEGIN COLLECTION block must not
    // swallow `END SGROUP` or drop the collection.
    chem_model::export::set_scene_polymer_brackets(&mut g, &[bracket]);
    chem_model::export::set_scene_enhanced_stereo(&mut g, &[EnhancedStereoGroup::abs(vec![AtomId(2)])]);
    let v3000 = chem_model::export::export_mol_v3000(&g).expect("export V3000");
    let rt = chem_model::import_mol_v3000(&v3000).expect("re-import V3000");
    let rt_brackets = chem_model::export::scene_polymer_brackets(&rt);
    assert_eq!(rt_brackets.len(), 1);
    assert_eq!(rt_brackets[0].id, "poly-");
    assert_eq!(rt_brackets[0].repeat_label, "n-");
    assert_eq!(rt_brackets[0].superscript_label.as_deref(), Some("cis-"));
    let rt_stereo = chem_model::export::scene_enhanced_stereo(&rt);
    assert_eq!(rt_stereo.len(), 1);
    assert_eq!(rt_stereo[0].kind, EnhancedStereoKind::Abs);
}

#[test]
fn red10_p1_2_v3000_enhanced_stereo_skips_pre_collection_and_non_stereo_ste_tags() {
    // Unmatched `(` and `"` before BEGIN COLLECTION plus unrelated collections containing "STE"
    // as a substring (`CLUSTER`, `ESTER`, `MASTER`) must not fail enhanced stereo parsing.
    let v3000_with_noise = "\
M  V30 BEGIN CTAB
M  V30 COUNTS 2 1 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0 0 0 0 COMMENT=\"unterminated(
M  V30 2 C 1.5 0 0 0
M  V30 END ATOM
M  V30 BEGIN OTHER
M  V30 MDLV30/STEABS ATOMS=(1 2)
M  V30 UNMATCHED ( PAREN
M  V30 END OTHER
M  V30 BEGIN COLLECTION
M  V30 MDLV30/CLUSTER ATOMS=(1 1)
M  V30 MDLV30/ESTER ATOMS=(1 2)
M  V30 APP/MASTER ATOMS=(1 1)
M  V30 MDLV30/STEABS ATOMS=(1 1)
M  V30 END COLLECTION
M  V30 END CTAB
M  END
";
    let groups = parse_v3000_enhanced_stereo(v3000_with_noise)
        .expect("pre-collection lines and non-stereo STE-substring collections must be skipped");
    assert_eq!(groups, vec![EnhancedStereoGroup::abs(vec![AtomId(1)])]);

    // Full V3000 CTAB without BEGIN COLLECTION ignores unmatched syntax in non-collection sections.
    let v3000_no_collection = "\
M  V30 BEGIN CTAB
M  V30 BEGIN OTHER
M  V30 UNMATCHED ( PAREN
M  V30 END OTHER
M  V30 END CTAB
M  END
";
    assert_eq!(
        parse_v3000_enhanced_stereo(v3000_no_collection).expect("CTAB without collection"),
        Vec::new()
    );

    // Genuinely unrecognized `STE`-prefixed collection tag inside BEGIN COLLECTION still errors.
    let bad_ste = "\
M  V30 BEGIN COLLECTION
M  V30 MDLV30/STEFOO ATOMS=(1 1)
M  V30 END COLLECTION
";
    assert!(matches!(
        parse_v3000_enhanced_stereo(bad_ste),
        Err(ChemExtError::InvalidEnhancedStereo { .. })
    ));
}

#[test]
fn red10_p1_4_organometallic_valence_and_site_count_handle_dual_stored_coordination_bonds() {
    // 1. Imported ZeroOrder H-bond (O-H...O) stored in BOTH `scene.bonds` and `coordination_bonds`
    //    must NOT trigger a false trivalent oxygen error.
    let mut hbond_scene = SceneGraph::new(DEFAULT_STYLE_ID);
    hbond_scene.atoms.extend([
        SceneAtom::new(AtomId(1), "C", 0.0, 0.0),
        SceneAtom::new(AtomId(2), "O", 14.4, 0.0),
        SceneAtom::new(AtomId(3), "H", 28.8, 0.0),
        SceneAtom::new(AtomId(4), "O", 43.2, 0.0),
        SceneAtom::new(AtomId(5), "C", 57.6, 0.0),
        SceneAtom::new(AtomId(6), "C", 43.2, 14.4),
    ]);
    hbond_scene.bonds.extend([
        SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
        SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Single),
        SceneBond::new(BondId(3), AtomId(3), AtomId(4), BondOrder::Single), // ZeroOrder H-bond
        SceneBond::new(BondId(4), AtomId(4), AtomId(5), BondOrder::Single),
        SceneBond::new(BondId(5), AtomId(4), AtomId(6), BondOrder::Single),
    ]);
    let hbonds = vec![CoordinationBond::zero_order(
        AtomId(3),
        AtomId(4),
        ZeroOrderStyle::Dashed,
    )];
    let hb_report = validate_organometallic_valence(&hbond_scene, &hbonds, &[])
        .expect("H-bond valence check");
    assert!(
        hb_report.valid,
        "ZeroOrder H-bond must not inflate covalent valence: {:?}",
        hb_report.issues
    );

    // 2. Imported dative bond from ether oxygen to main-group metal (Et2O -> Mg) stored in BOTH
    //    `scene.bonds` and `coordination_bonds` must NOT trigger trivalent oxygen hypervalency.
    let mut mg_scene = SceneGraph::new(DEFAULT_STYLE_ID);
    mg_scene.atoms.extend([
        SceneAtom::new(AtomId(1), "Mg", 0.0, 0.0),
        SceneAtom::new(AtomId(2), "O", 14.4, 0.0),
        SceneAtom::new(AtomId(3), "C", 24.0, 10.0),
        SceneAtom::new(AtomId(4), "C", 24.0, -10.0),
    ]);
    mg_scene.bonds.extend([
        SceneBond::new(BondId(1), AtomId(2), AtomId(1), BondOrder::Single), // Dative O -> Mg
        SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Single),
        SceneBond::new(BondId(3), AtomId(2), AtomId(4), BondOrder::Single),
    ]);
    let dative_mg = CoordinationBond::try_dative(&mg_scene, AtomId(2), AtomId(1))
        .expect("O -> Mg dative bond");
    let mg_report = validate_organometallic_valence(&mg_scene, &[dative_mg], &[])
        .expect("Et2O -> Mg valence check");
    assert!(
        mg_report.valid,
        "main-group dative bond must not inflate oxygen valence: {:?}",
        mg_report.issues
    );

    // 3. `metal_coordination_site_count` must deduplicate imported dative bonds present in BOTH
    //    `scene.bonds` and `coordination_bonds`, and exclude ZeroOrder contacts touching the metal.
    let (mut pd_scene, pd, p1, p2) = build_pd_phosphine_scene();
    // Add the two P -> Pd dative bonds AND a ZeroOrder contact directly to `scene.bonds`
    // (mirroring what import_mol_v3000 / import_cdxml / import_cdx produce).
    pd_scene.bonds.push(SceneBond::new(
        BondId(90),
        p1,
        pd,
        BondOrder::Single,
    ));
    pd_scene.bonds.push(SceneBond::new(
        BondId(91),
        p2,
        pd,
        BondOrder::Single,
    ));
    pd_scene.bonds.push(SceneBond::new(
        BondId(92),
        pd,
        AtomId(6),
        BondOrder::Single,
    ));
    let pd_coords = vec![
        CoordinationBond::try_dative(&pd_scene, p1, pd).unwrap(),
        CoordinationBond::try_dative(&pd_scene, p2, pd).unwrap(),
        CoordinationBond::zero_order(pd, AtomId(6), ZeroOrderStyle::Dotted),
    ];
    // 2 direct Pd-Cl + 2 deduplicated P->Pd dative (ZeroOrder excluded) = 4 sites (not 6 or 7).
    assert_eq!(
        metal_coordination_site_count(&pd_scene, pd, &pd_coords, &[]),
        4
    );
}

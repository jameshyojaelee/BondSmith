use chem_model::helm::{
    BiopolymerBuildResult, BiopolymerKind, CODATA_2022_ELECTRON_MASS_DA, LinkageKind,
    PROTON_MASS_DA, SugarModification, build_biopolymer,
};
use chem_model::mechanism::{
    ArrowElectronKind, ElectronSink, ElectronSource, MechanismArrow, MechanismStepResult,
    apply_mechanism_step, snap_curved_arrow_endpoints, snap_curved_arrow_endpoints_with_kind,
};
use chem_model::naming::structure_to_name;
use chem_model::stoich::calculate_scene_formula;
use chem_model::{
    AtomId, BondId, BondOrder, DEFAULT_STYLE_ID, SceneAtom, SceneBond, SceneGraph, lint_scene,
};

const H_MONO: f64 = 1.007_825_032;
const O_MONO: f64 = 15.994_914_619;
const WATER_MONO: f64 = 2.0 * H_MONO + O_MONO;

fn build_sn2_scene() -> SceneGraph {
    let mut scene = SceneGraph::new(DEFAULT_STYLE_ID);
    let mut oh = SceneAtom::new(AtomId(1), "O", 0.0, 0.0);
    oh.formal_charge = -1;
    oh.implicit_h = 1;

    let mut c = SceneAtom::new(AtomId(2), "C", 24.0, 0.0);
    c.implicit_h = 3;

    let br = SceneAtom::new(AtomId(3), "Br", 38.4, 0.0);

    scene.atoms.extend([oh, c, br]);
    scene.bonds.push(SceneBond::new(
        BondId(1),
        AtomId(2),
        AtomId(3),
        BondOrder::Single,
    ));
    scene.validate().expect("SN2 starting scene must be valid");
    scene
}

fn build_carbonyl_addition_scene() -> SceneGraph {
    // HO- + H2C=O -> HO-CH2-O-
    let mut scene = SceneGraph::new(DEFAULT_STYLE_ID);
    let mut nu = SceneAtom::new(AtomId(1), "O", 0.0, 0.0);
    nu.formal_charge = -1;
    nu.implicit_h = 1;

    let mut c = SceneAtom::new(AtomId(2), "C", 20.0, 0.0);
    c.implicit_h = 2;

    let o = SceneAtom::new(AtomId(3), "O", 20.0, 14.4);

    scene.atoms.extend([nu, c, o]);
    scene.bonds.push(SceneBond::new(
        BondId(1),
        AtomId(2),
        AtomId(3),
        BondOrder::Double,
    ));
    scene
        .validate()
        .expect("carbonyl addition scene must be valid");
    scene
}

// ============================================================================
// Mechanism Checker Tests
// ============================================================================

#[test]
fn sn2_hydroxide_methyl_bromide_forms_methanol_and_bromide() {
    let scene = build_sn2_scene();
    let arrows = vec![
        MechanismArrow {
            kind: ArrowElectronKind::TwoElectron,
            source: ElectronSource::AtomLonePair(AtomId(1)),
            sink: ElectronSink::BondForm {
                from: AtomId(1),
                to: AtomId(2),
            },
        },
        MechanismArrow {
            kind: ArrowElectronKind::TwoElectron,
            source: ElectronSource::BondPair(BondId(1)),
            sink: ElectronSink::Atom(AtomId(3)),
        },
    ];

    let res = apply_mechanism_step(&scene, &arrows).expect("SN2 step must succeed");
    assert!(res.charge_conserved);
    assert_eq!(res.initial_net_charge, -1);
    assert_eq!(res.final_net_charge, -1);
    assert_eq!(res.cleaved_bonds, vec![BondId(1)]);
    assert_eq!(res.formed_bonds.len(), 1);
    assert!(res.updated_bonds.is_empty());

    let next = &res.next_scene;
    next.validate().expect("product scene must validate");
    assert_eq!(next.bonds.len(), 1, "only the newly formed O-C bond remains");
    let oc_bond = &next.bonds[0];
    assert_eq!(oc_bond.order, BondOrder::Single);
    assert_eq!(
        (oc_bond.begin.min(oc_bond.end), oc_bond.begin.max(oc_bond.end)),
        (AtomId(1), AtomId(2))
    );

    assert_eq!(next.atom(AtomId(1)).unwrap().formal_charge, 0);
    assert_eq!(next.atom(AtomId(2)).unwrap().formal_charge, 0);
    assert_eq!(next.atom(AtomId(3)).unwrap().formal_charge, -1);
    assert_eq!(lint_scene(next).error_count, 0);

    // Equivalent arrow pointing AtomLonePair(O) directly to Atom(C) must produce the same product.
    let arrows_direct = vec![
        MechanismArrow {
            kind: ArrowElectronKind::TwoElectron,
            source: ElectronSource::AtomLonePair(AtomId(1)),
            sink: ElectronSink::Atom(AtomId(2)),
        },
        arrows[1],
    ];
    let res2 = apply_mechanism_step(&scene, &arrows_direct).expect("Atom sink form must work");
    assert_eq!(res2.next_scene, res.next_scene);
}

#[test]
fn carbonyl_nucleophilic_addition_breaks_co_pi_bond_to_alkoxide() {
    let scene = build_carbonyl_addition_scene();
    let arrows = vec![
        MechanismArrow {
            kind: ArrowElectronKind::TwoElectron,
            source: ElectronSource::AtomLonePair(AtomId(1)),
            sink: ElectronSink::BondForm {
                from: AtomId(1),
                to: AtomId(2),
            },
        },
        MechanismArrow {
            kind: ArrowElectronKind::TwoElectron,
            source: ElectronSource::BondPair(BondId(1)),
            sink: ElectronSink::Atom(AtomId(3)),
        },
    ];

    let res = apply_mechanism_step(&scene, &arrows).expect("carbonyl addition must succeed");
    assert!(res.charge_conserved);
    assert_eq!(res.initial_net_charge, -1);
    assert_eq!(res.final_net_charge, -1);
    assert_eq!(res.formed_bonds.len(), 1);
    assert_eq!(res.updated_bonds, vec![BondId(1)]);
    assert!(res.cleaved_bonds.is_empty());

    let next = &res.next_scene;
    next.validate().expect("tetrahedral intermediate must validate");
    assert_eq!(next.bonds.len(), 2);
    assert_eq!(next.bond(BondId(1)).unwrap().order, BondOrder::Single);
    assert_eq!(next.atom(AtomId(1)).unwrap().formal_charge, 0);
    assert_eq!(next.atom(AtomId(2)).unwrap().formal_charge, 0);
    assert_eq!(next.atom(AtomId(3)).unwrap().formal_charge, -1);
    assert_eq!(lint_scene(next).error_count, 0);

    // Step 2: Reverse collapse of alkoxide O- back to C=O, expelling HO-.
    let new_oc_bond_id = res.formed_bonds[0];
    let collapse_arrows = vec![
        MechanismArrow {
            kind: ArrowElectronKind::TwoElectron,
            source: ElectronSource::AtomLonePair(AtomId(3)),
            sink: ElectronSink::BondForm {
                from: AtomId(3),
                to: AtomId(2),
            },
        },
        MechanismArrow {
            kind: ArrowElectronKind::TwoElectron,
            source: ElectronSource::BondPair(new_oc_bond_id),
            sink: ElectronSink::Atom(AtomId(1)),
        },
    ];
    let collapsed =
        apply_mechanism_step(next, &collapse_arrows).expect("tetrahedral collapse must succeed");
    assert!(collapsed.charge_conserved);
    assert_eq!(
        collapsed.next_scene.bond(BondId(1)).unwrap().order,
        BondOrder::Double
    );
    assert_eq!(
        collapsed.next_scene.atom(AtomId(1)).unwrap().formal_charge,
        -1
    );
    assert_eq!(
        collapsed.next_scene.atom(AtomId(3)).unwrap().formal_charge,
        0
    );
}

#[test]
fn homolytic_radical_cleavage_recombination_and_abstraction() {
    // 1. Homolytic cleavage of Br-Br -> Br• + Br•
    let mut br2 = SceneGraph::new(DEFAULT_STYLE_ID);
    br2.atoms.extend([
        SceneAtom::new(AtomId(1), "Br", 0.0, 0.0),
        SceneAtom::new(AtomId(2), "Br", 14.4, 0.0),
    ]);
    br2.bonds.push(SceneBond::new(
        BondId(1),
        AtomId(1),
        AtomId(2),
        BondOrder::Single,
    ));

    let homolysis = vec![
        MechanismArrow {
            kind: ArrowElectronKind::OneElectron,
            source: ElectronSource::BondPair(BondId(1)),
            sink: ElectronSink::Atom(AtomId(1)),
        },
        MechanismArrow {
            kind: ArrowElectronKind::OneElectron,
            source: ElectronSource::BondPair(BondId(1)),
            sink: ElectronSink::Atom(AtomId(2)),
        },
    ];

    let res = apply_mechanism_step(&br2, &homolysis).expect("homolytic cleavage must succeed");
    assert!(res.charge_conserved);
    assert_eq!(res.final_net_charge, 0);
    assert_eq!(res.cleaved_bonds, vec![BondId(1)]);
    assert!(res.next_scene.bonds.is_empty());
    assert_eq!(res.next_scene.atom(AtomId(1)).unwrap().radical_electrons, 1);
    assert_eq!(res.next_scene.atom(AtomId(2)).unwrap().radical_electrons, 1);
    assert_eq!(res.next_scene.atom(AtomId(1)).unwrap().formal_charge, 0);
    assert_eq!(res.next_scene.atom(AtomId(2)).unwrap().formal_charge, 0);

    // Unpaired single fishhook must be rejected.
    let err_unpaired = apply_mechanism_step(&br2, &homolysis[..1])
        .expect_err("single unpaired fishhook must be rejected");
    assert!(
        err_unpaired.to_lowercase().contains("unpaired fishhook"),
        "unexpected error: {err_unpaired}"
    );

    // Two fishhooks pointing to the same atom (attempting heterolysis with fishhooks) must be rejected.
    let bad_same_side = vec![homolysis[0], homolysis[0]];
    assert!(
        apply_mechanism_step(&br2, &bad_same_side).is_err(),
        "both fishhooks to the same endpoint must be rejected"
    );

    // 2. Radical recombination: Br• + Br• -> Br-Br
    let recombine = vec![
        MechanismArrow {
            kind: ArrowElectronKind::OneElectron,
            source: ElectronSource::AtomRadical(AtomId(1)),
            sink: ElectronSink::BondForm {
                from: AtomId(1),
                to: AtomId(2),
            },
        },
        MechanismArrow {
            kind: ArrowElectronKind::OneElectron,
            source: ElectronSource::AtomRadical(AtomId(2)),
            sink: ElectronSink::BondForm {
                from: AtomId(2),
                to: AtomId(1),
            },
        },
    ];
    let recombined = apply_mechanism_step(&res.next_scene, &recombine)
        .expect("radical recombination must succeed");
    assert!(recombined.charge_conserved);
    assert_eq!(recombined.next_scene.bonds.len(), 1);
    assert_eq!(
        recombined
            .next_scene
            .atom(AtomId(1))
            .unwrap()
            .radical_electrons,
        0
    );
    assert_eq!(
        recombined
            .next_scene
            .atom(AtomId(2))
            .unwrap()
            .radical_electrons,
        0
    );

    // 3. Radical hydrogen abstraction: Br• + H-CH3 -> Br-H + •CH3
    let mut hat = SceneGraph::new(DEFAULT_STYLE_ID);
    let mut br = SceneAtom::new(AtomId(1), "Br", 0.0, 0.0);
    br.radical_electrons = 1;
    let h = SceneAtom::new(AtomId(2), "H", 16.0, 0.0);
    let mut c = SceneAtom::new(AtomId(3), "C", 30.4, 0.0);
    c.implicit_h = 3;
    hat.atoms.extend([br, h, c]);
    hat.bonds.push(SceneBond::new(
        BondId(1),
        AtomId(2),
        AtomId(3),
        BondOrder::Single,
    ));

    let hat_arrows = vec![
        MechanismArrow {
            kind: ArrowElectronKind::OneElectron,
            source: ElectronSource::AtomRadical(AtomId(1)),
            sink: ElectronSink::BondForm {
                from: AtomId(1),
                to: AtomId(2),
            },
        },
        MechanismArrow {
            kind: ArrowElectronKind::OneElectron,
            source: ElectronSource::BondPair(BondId(1)),
            sink: ElectronSink::BondForm {
                from: AtomId(2),
                to: AtomId(1),
            },
        },
        MechanismArrow {
            kind: ArrowElectronKind::OneElectron,
            source: ElectronSource::BondPair(BondId(1)),
            sink: ElectronSink::Atom(AtomId(3)),
        },
    ];
    let hat_res = apply_mechanism_step(&hat, &hat_arrows).expect("H-abstraction must succeed");
    assert!(hat_res.charge_conserved);
    assert_eq!(hat_res.cleaved_bonds, vec![BondId(1)]);
    assert_eq!(hat_res.formed_bonds.len(), 1);
    assert_eq!(
        hat_res.next_scene.atom(AtomId(1)).unwrap().radical_electrons,
        0
    );
    assert_eq!(
        hat_res.next_scene.atom(AtomId(3)).unwrap().radical_electrons,
        1
    );
}

#[test]
fn octet_violation_rejects_pentavalent_carbon_and_invalid_pushes() {
    // 1. Pentavalent carbon: HO- attacks CH3-Br WITHOUT cleaving C-Br.
    let sn2 = build_sn2_scene();
    let bad_sn2 = vec![MechanismArrow {
        kind: ArrowElectronKind::TwoElectron,
        source: ElectronSource::AtomLonePair(AtomId(1)),
        sink: ElectronSink::BondForm {
            from: AtomId(1),
            to: AtomId(2),
        },
    }];
    let err = apply_mechanism_step(&sn2, &bad_sn2)
        .expect_err("pentavalent carbon must be rejected by octet check");
    assert!(
        err.to_lowercase().contains("octet") && err.to_lowercase().contains("pentavalent"),
        "expected octet/pentavalent diagnostic, got: {err}"
    );

    // 2. Pentavalent carbon on carbonyl: HO- attacks H2C=O WITHOUT breaking C=O pi bond.
    let carb = build_carbonyl_addition_scene();
    let bad_carb = vec![MechanismArrow {
        kind: ArrowElectronKind::TwoElectron,
        source: ElectronSource::AtomLonePair(AtomId(1)),
        sink: ElectronSink::BondForm {
            from: AtomId(1),
            to: AtomId(2),
        },
    }];
    let err_carb = apply_mechanism_step(&carb, &bad_carb)
        .expect_err("carbonyl attack without pi-bond cleavage must fail octet check");
    assert!(
        err_carb.to_lowercase().contains("octet"),
        "expected octet error, got: {err_carb}"
    );

    // 3. Overvalent nitrogen: HO- attacks NH4+ (already 4 bonds).
    let mut nh4_scene = SceneGraph::new(DEFAULT_STYLE_ID);
    let mut oh = SceneAtom::new(AtomId(1), "O", 0.0, 0.0);
    oh.formal_charge = -1;
    oh.implicit_h = 1;
    let mut n = SceneAtom::new(AtomId(2), "N", 20.0, 0.0);
    n.formal_charge = 1;
    n.implicit_h = 4;
    nh4_scene.atoms.extend([oh, n]);
    let err_n = apply_mechanism_step(
        &nh4_scene,
        &[MechanismArrow {
            kind: ArrowElectronKind::TwoElectron,
            source: ElectronSource::AtomLonePair(AtomId(1)),
            sink: ElectronSink::BondForm {
                from: AtomId(1),
                to: AtomId(2),
            },
        }],
    )
    .expect_err("5-bond nitrogen must violate octet");
    assert!(
        err_n.to_lowercase().contains("octet"),
        "expected nitrogen octet violation, got: {err_n}"
    );

    // 4. Insufficient bond order: cleaving a single C-Br bond twice.
    let double_cleave = vec![
        MechanismArrow {
            kind: ArrowElectronKind::TwoElectron,
            source: ElectronSource::BondPair(BondId(1)),
            sink: ElectronSink::Atom(AtomId(3)),
        },
        MechanismArrow {
            kind: ArrowElectronKind::TwoElectron,
            source: ElectronSource::BondPair(BondId(1)),
            sink: ElectronSink::Atom(AtomId(3)),
        },
    ];
    let err_bo = apply_mechanism_step(&sn2, &double_cleave)
        .expect_err("single bond cannot be cleaved twice");
    assert!(
        err_bo.to_lowercase().contains("bond order"),
        "expected bond-order error, got: {err_bo}"
    );

    // 5. Saturated carbon has no lone pair to push.
    let err_lp = apply_mechanism_step(
        &sn2,
        &[MechanismArrow {
            kind: ArrowElectronKind::TwoElectron,
            source: ElectronSource::AtomLonePair(AtomId(2)),
            sink: ElectronSink::Atom(AtomId(3)),
        }],
    )
    .expect_err("saturated carbon cannot source AtomLonePair");
    assert!(
        err_lp.to_lowercase().contains("lone-pair"),
        "expected lone-pair error, got: {err_lp}"
    );
}

#[test]
fn snap_curved_arrow_endpoints_snaps_atoms_and_bond_midpoints_end_to_end() {
    let scene = build_sn2_scene();
    // AtomId(1) O at (0, 0); AtomId(2) C at (24, 0); AtomId(3) Br at (38.4, 0)
    // BondId(1) C-Br midpoint at (31.2, 0).

    let a1 = snap_curved_arrow_endpoints(&scene, [1.0, -1.5], [23.2, 1.0], 5.0)
        .expect("O -> C should snap cleanly");
    assert_eq!(
        a1,
        MechanismArrow {
            kind: ArrowElectronKind::TwoElectron,
            source: ElectronSource::AtomLonePair(AtomId(1)),
            sink: ElectronSink::BondForm {
                from: AtomId(1),
                to: AtomId(2),
            },
        }
    );

    let a2 = snap_curved_arrow_endpoints(&scene, [31.0, 0.8], [38.0, -0.5], 5.0)
        .expect("C-Br midpoint -> Br should snap cleanly");
    assert_eq!(
        a2,
        MechanismArrow {
            kind: ArrowElectronKind::TwoElectron,
            source: ElectronSource::BondPair(BondId(1)),
            sink: ElectronSink::Atom(AtomId(3)),
        }
    );

    // Snapped arrows directly drive apply_mechanism_step to CH3-OH + Br-.
    let res = apply_mechanism_step(&scene, &[a1, a2]).expect("snapped SN2 arrows must execute");
    assert!(res.charge_conserved);
    assert_eq!(res.next_scene.atom(AtomId(3)).unwrap().formal_charge, -1);

    // Explicit fishhook tool snapping from bond midpoint -> endpoint.
    let fh = snap_curved_arrow_endpoints_with_kind(
        &scene,
        [31.2, 0.0],
        [38.4, 0.0],
        4.0,
        ArrowElectronKind::OneElectron,
    )
    .expect("fishhook snap should work");
    assert_eq!(fh.kind, ArrowElectronKind::OneElectron);
    assert_eq!(fh.source, ElectronSource::BondPair(BondId(1)));
    assert_eq!(fh.sink, ElectronSink::Atom(AtomId(3)));

    // Out-of-radius returns None.
    assert!(snap_curved_arrow_endpoints(&scene, [100.0, 100.0], [24.0, 0.0], 5.0).is_none());

    // Serde round-trip check on MechanismArrow and MechanismStepResult.
    let json = serde_json::to_string(&res).expect("serialize MechanismStepResult");
    let decoded: MechanismStepResult =
        serde_json::from_str(&json).expect("deserialize MechanismStepResult");
    assert_eq!(decoded, res);
}

#[test]
fn e2_elimination_and_diels_alder_bond_to_bond_pushing() {
    // E2 elimination: HO- + H-CH2-CH2-Br -> H2O + H2C=CH2 + Br-
    let mut e2 = SceneGraph::new(DEFAULT_STYLE_ID);
    let mut oh = SceneAtom::new(AtomId(1), "O", 0.0, 0.0);
    oh.formal_charge = -1;
    oh.implicit_h = 1;
    let h = SceneAtom::new(AtomId(2), "H", 14.4, 0.0);
    let mut c1 = SceneAtom::new(AtomId(3), "C", 28.8, 0.0);
    c1.implicit_h = 2;
    let mut c2 = SceneAtom::new(AtomId(4), "C", 43.2, 0.0);
    c2.implicit_h = 2;
    let br = SceneAtom::new(AtomId(5), "Br", 57.6, 0.0);
    e2.atoms.extend([oh, h, c1, c2, br]);
    e2.bonds.extend([
        SceneBond::new(BondId(1), AtomId(2), AtomId(3), BondOrder::Single), // H-C1
        SceneBond::new(BondId(2), AtomId(3), AtomId(4), BondOrder::Single), // C1-C2
        SceneBond::new(BondId(3), AtomId(4), AtomId(5), BondOrder::Single), // C2-Br
    ]);

    let arrows = vec![
        MechanismArrow {
            kind: ArrowElectronKind::TwoElectron,
            source: ElectronSource::AtomLonePair(AtomId(1)),
            sink: ElectronSink::BondForm {
                from: AtomId(1),
                to: AtomId(2),
            },
        },
        MechanismArrow {
            kind: ArrowElectronKind::TwoElectron,
            source: ElectronSource::BondPair(BondId(1)),
            sink: ElectronSink::BondForm {
                from: AtomId(3),
                to: AtomId(4),
            },
        },
        MechanismArrow {
            kind: ArrowElectronKind::TwoElectron,
            source: ElectronSource::BondPair(BondId(3)),
            sink: ElectronSink::Atom(AtomId(5)),
        },
    ];

    let res = apply_mechanism_step(&e2, &arrows).expect("E2 elimination must succeed");
    assert!(res.charge_conserved);
    assert_eq!(res.initial_net_charge, -1);
    assert_eq!(res.final_net_charge, -1);
    assert_eq!(res.cleaved_bonds, vec![BondId(1), BondId(3)]);
    assert_eq!(res.updated_bonds, vec![BondId(2)]);
    assert_eq!(res.formed_bonds.len(), 1);
    assert_eq!(
        res.next_scene.bond(BondId(2)).unwrap().order,
        BondOrder::Double
    );
    assert_eq!(res.next_scene.atom(AtomId(1)).unwrap().formal_charge, 0);
    assert_eq!(res.next_scene.atom(AtomId(5)).unwrap().formal_charge, -1);
    assert_eq!(lint_scene(&res.next_scene).error_count, 0);

    // Bond-midpoint to adjacent bond-midpoint snapping (H-C1 midpoint -> C1-C2 midpoint).
    let snapped_e2_mid = snap_curved_arrow_endpoints(&e2, [21.6, 0.0], [36.0, 0.0], 4.0)
        .expect("adjacent bond midpoints should snap");
    assert_eq!(snapped_e2_mid, arrows[1]);
}

#[test]
fn double_fishhook_from_same_lone_pair_tracks_modulo_two() {
    // 1. Singlet carbene :CH2 (1 lone pair = 2 LP electrons) + 2 Br• -> CH2Br2 via two
    //    OneElectron BondForm fishhooks from the same AtomLonePair(C).
    let mut carbene = SceneGraph::new(DEFAULT_STYLE_ID);
    let mut c = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
    c.implicit_h = 2;
    let mut br1 = SceneAtom::new(AtomId(2), "Br", -14.4, 0.0);
    br1.radical_electrons = 1;
    let mut br2 = SceneAtom::new(AtomId(3), "Br", 14.4, 0.0);
    br2.radical_electrons = 1;
    carbene.atoms.extend([c, br1, br2]);
    carbene.validate().expect("carbene scene must validate");

    let carbene_arrows = vec![
        MechanismArrow {
            kind: ArrowElectronKind::OneElectron,
            source: ElectronSource::AtomLonePair(AtomId(1)),
            sink: ElectronSink::BondForm {
                from: AtomId(1),
                to: AtomId(2),
            },
        },
        MechanismArrow {
            kind: ArrowElectronKind::OneElectron,
            source: ElectronSource::AtomRadical(AtomId(2)),
            sink: ElectronSink::BondForm {
                from: AtomId(2),
                to: AtomId(1),
            },
        },
        MechanismArrow {
            kind: ArrowElectronKind::OneElectron,
            source: ElectronSource::AtomLonePair(AtomId(1)),
            sink: ElectronSink::BondForm {
                from: AtomId(1),
                to: AtomId(3),
            },
        },
        MechanismArrow {
            kind: ArrowElectronKind::OneElectron,
            source: ElectronSource::AtomRadical(AtomId(3)),
            sink: ElectronSink::BondForm {
                from: AtomId(3),
                to: AtomId(1),
            },
        },
    ];
    let res = apply_mechanism_step(&carbene, &carbene_arrows)
        .expect("double fishhook from single lone pair must succeed");
    assert!(res.charge_conserved);
    assert_eq!(res.formed_bonds.len(), 2);
    assert_eq!(res.next_scene.atom(AtomId(1)).unwrap().radical_electrons, 0);
    assert_eq!(res.next_scene.atom(AtomId(1)).unwrap().formal_charge, 0);
    assert_eq!(res.next_scene.atom(AtomId(2)).unwrap().radical_electrons, 0);
    assert_eq!(res.next_scene.atom(AtomId(3)).unwrap().radical_electrons, 0);
    assert_eq!(lint_scene(&res.next_scene).error_count, 0);

    // 2. Two OneElectron SET fishhooks from a single lone pair on H3C:- (2 LP e⁻) to two
    //    radical acceptors Br• -> H3C+ (0 radicals) + 2 Br- (0 radicals).
    let mut set_scene = SceneGraph::new(DEFAULT_STYLE_ID);
    let mut ch3_minus = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
    ch3_minus.implicit_h = 3;
    ch3_minus.formal_charge = -1;
    let mut acc1 = SceneAtom::new(AtomId(2), "Br", -16.0, 0.0);
    acc1.radical_electrons = 1;
    let mut acc2 = SceneAtom::new(AtomId(3), "Br", 16.0, 0.0);
    acc2.radical_electrons = 1;
    set_scene.atoms.extend([ch3_minus, acc1, acc2]);

    let two_set_arrows = vec![
        MechanismArrow {
            kind: ArrowElectronKind::OneElectron,
            source: ElectronSource::AtomLonePair(AtomId(1)),
            sink: ElectronSink::Atom(AtomId(2)),
        },
        MechanismArrow {
            kind: ArrowElectronKind::OneElectron,
            source: ElectronSource::AtomLonePair(AtomId(1)),
            sink: ElectronSink::Atom(AtomId(3)),
        },
    ];
    let set_res = apply_mechanism_step(&set_scene, &two_set_arrows)
        .expect("double SET from 1 lone pair must succeed");
    assert!(set_res.charge_conserved);
    assert_eq!(set_res.next_scene.atom(AtomId(1)).unwrap().formal_charge, 1);
    assert_eq!(
        set_res.next_scene.atom(AtomId(1)).unwrap().radical_electrons,
        0
    );
    assert_eq!(set_res.next_scene.atom(AtomId(2)).unwrap().formal_charge, -1);
    assert_eq!(
        set_res.next_scene.atom(AtomId(2)).unwrap().radical_electrons,
        0
    );
    assert_eq!(set_res.next_scene.atom(AtomId(3)).unwrap().formal_charge, -1);
    assert_eq!(
        set_res.next_scene.atom(AtomId(3)).unwrap().radical_electrons,
        0
    );

    // 3. Single SET from AtomLonePair still leaves 1 unpaired radical on the donor.
    let single_set = apply_mechanism_step(&set_scene, &two_set_arrows[..1])
        .expect("single SET from lone pair must succeed");
    assert_eq!(
        single_set
            .next_scene
            .atom(AtomId(1))
            .unwrap()
            .formal_charge,
        0
    );
    assert_eq!(
        single_set
            .next_scene
            .atom(AtomId(1))
            .unwrap()
            .radical_electrons,
        1
    );

    // 4. Three OneElectron SET fishhooks from an atom with only 1 lone pair (2 LP e⁻) must fail
    //    because ceil(3/2) * 2 = 4 > 2 available LP electrons.
    let mut acc3 = SceneAtom::new(AtomId(4), "Br", 0.0, 16.0);
    acc3.radical_electrons = 1;
    set_scene.atoms.push(acc3);
    let mut three_set = two_set_arrows.clone();
    three_set.push(MechanismArrow {
        kind: ArrowElectronKind::OneElectron,
        source: ElectronSource::AtomLonePair(AtomId(1)),
        sink: ElectronSink::Atom(AtomId(4)),
    });
    let err = apply_mechanism_step(&set_scene, &three_set)
        .expect_err("3 fishhooks require 4 LP electrons");
    assert!(
        err.to_lowercase().contains("lone-pair"),
        "expected lone-pair capacity error, got: {err}"
    );
}

// ============================================================================
// HELM / Biopolymer Builder Tests
// ============================================================================

#[test]
fn peptide_ala_gly_ser_exact_formula_mass_esi_and_scene_parity() {
    let res = build_biopolymer("Ala-Gly-Ser", BiopolymerKind::Peptide, false)
        .expect("Ala-Gly-Ser must build");
    assert_eq!(res.kind, BiopolymerKind::Peptide);
    assert!(!res.cyclic);
    assert_eq!(res.monomer_count, 3);
    assert_eq!(res.beads.len(), 3);
    assert_eq!(res.beads[0].symbol, "Ala");
    assert_eq!(res.beads[1].symbol, "Gly");
    assert_eq!(res.beads[2].symbol, "Ser");
    assert_eq!(res.beads[0].next_linkage, LinkageKind::Peptide);
    assert_eq!(res.beads[2].next_linkage, LinkageKind::Terminal);

    // Exact formula: C8H15N3O5
    assert_eq!(res.formula, "C8H15N3O5");
    let expected_mono =
        8.0 * 12.0 + 15.0 * 1.007_825_032 + 3.0 * 14.003_074_004 + 5.0 * 15.994_914_619;
    assert!(
        (res.monoisotopic_mass - expected_mono).abs() < 1e-6,
        "got {}, expected {expected_mono}",
        res.monoisotopic_mass
    );
    assert!((res.monoisotopic_mass - 233.101_171).abs() < 1e-5);

    // Verify all 7 ESI charge states (+1..+4, -1..-3) with CODATA 2022 electron mass.
    assert_eq!(res.esi_envelope.len(), 7);
    let expected_mh = expected_mono + PROTON_MASS_DA;
    let expected_m2h = (expected_mono + 2.0 * PROTON_MASS_DA) / 2.0;
    assert!((res.esi_mz(1).unwrap() - expected_mh).abs() < 1e-9);
    assert!((res.esi_mz(2).unwrap() - expected_m2h).abs() < 1e-9);
    assert_eq!(res.esi_ion("[M+H]+").unwrap().charge, 1);
    assert_eq!(res.esi_ion("[M+2H]2+").unwrap().charge, 2);
    assert_eq!(res.esi_ion("[M+3H]3+").unwrap().charge, 3);
    assert_eq!(res.esi_ion("[M+4H]4+").unwrap().charge, 4);
    assert_eq!(res.esi_ion("[M-H]-").unwrap().charge, -1);
    assert_eq!(res.esi_ion("[M-2H]2-").unwrap().charge, -2);
    assert_eq!(res.esi_ion("[M-3H]3-").unwrap().charge, -3);

    // Cross-check CODATA 2022 electron mass contribution directly.
    assert!((CODATA_2022_ELECTRON_MASS_DA - 0.000_548_579_909).abs() < 1e-11);

    // Cross-check generated 2D SceneGraph against stoich::calculate_scene_formula.
    res.scene.validate().expect("Ala-Gly-Ser scene must validate");
    let scene_formula = calculate_scene_formula(&res.scene);
    assert_eq!(scene_formula.formula, "C8H15N3O5");
    assert!((scene_formula.exact_mass - res.monoisotopic_mass).abs() < 1e-6);

    // HELM 1.0 round-trip.
    assert_eq!(res.helm, "PEPTIDE1{A.G.S}$$$$");
    let rt = build_biopolymer(&res.helm, BiopolymerKind::Peptide, false)
        .expect("HELM round-trip must succeed");
    assert_eq!(rt.formula, res.formula);
    assert_eq!(rt.smiles, res.smiles);
    assert!((rt.monoisotopic_mass - res.monoisotopic_mass).abs() < 1e-9);
}

#[test]
fn peptide_ac_rgd_nh2_and_d_variants_exact_formula_mass_and_esi() {
    let res = build_biopolymer("Ac-RGD-NH2", BiopolymerKind::Peptide, false)
        .expect("Ac-RGD-NH2 must build");
    assert_eq!(res.monomer_count, 3);
    assert_eq!(res.formula, "C14H25N7O6");

    let expected_mono =
        14.0 * 12.0 + 25.0 * 1.007_825_032 + 7.0 * 14.003_074_004 + 6.0 * 15.994_914_619;
    assert!((res.monoisotopic_mass - expected_mono).abs() < 1e-6);
    assert!((res.monoisotopic_mass - 387.186_632).abs() < 1e-5);

    let mh = res.esi_mz(1).unwrap();
    let m2h = res.esi_mz(2).unwrap();
    assert!((mh - (expected_mono + PROTON_MASS_DA)).abs() < 1e-9);
    assert!((m2h - (expected_mono + 2.0 * PROTON_MASS_DA) / 2.0).abs() < 1e-9);

    res.scene.validate().expect("Ac-RGD-NH2 scene must validate");
    let sf = calculate_scene_formula(&res.scene);
    assert_eq!(sf.formula, "C14H25N7O6");
    assert!((sf.exact_mass - res.monoisotopic_mass).abs() < 1e-6);

    // Ac-GGRGDS-NH2 and all 20 canonical L-amino acids + D-variants.
    let ggrgds = build_biopolymer("Ac-GGRGDS-NH2", BiopolymerKind::Peptide, false)
        .expect("Ac-GGRGDS-NH2 must build");
    assert_eq!(ggrgds.monomer_count, 6);
    assert_eq!(calculate_scene_formula(&ggrgds.scene).formula, ggrgds.formula);

    let all20 = build_biopolymer("ACDEFGHIKLMNPQRSTVWY", BiopolymerKind::Peptide, false)
        .expect("all 20 canonical amino acids must build");
    assert_eq!(all20.monomer_count, 20);
    assert_eq!(calculate_scene_formula(&all20.scene).formula, all20.formula);

    let d_pep = build_biopolymer("dA-dF-dY", BiopolymerKind::Peptide, false)
        .expect("D-variant peptide must build");
    assert!(d_pep.beads.iter().all(|b| b.is_d_isomer));
    let l_pep = build_biopolymer("A-F-Y", BiopolymerKind::Peptide, false).unwrap();
    assert_eq!(d_pep.formula, l_pep.formula);
    assert_ne!(
        d_pep.smiles, l_pep.smiles,
        "D- and L-enantiomers must have distinct chiral SMILES"
    );

    // HELM PEPTIDE1{A.G.S.K}$$$$
    let helm_pep = build_biopolymer("PEPTIDE1{A.G.S.K}$$$$", BiopolymerKind::Peptide, false)
        .expect("HELM PEPTIDE1 must parse");
    assert_eq!(helm_pep.monomer_count, 4);
    assert_eq!(
        calculate_scene_formula(&helm_pep.scene).formula,
        helm_pep.formula
    );
}

#[test]
fn canonical_monomers_match_curated_stereochemistry_in_naming_engine() {
    for (seq, expected_name) in [
        ("Ala", "L-alanine"),
        (
            "Arg",
            "(2S)-2-amino-5-{[amino(imino)methyl]amino}pentanoic acid",
        ),
        ("Asn", "L-asparagine"),
        ("Asp", "L-aspartic acid"),
        ("Cys", "L-cysteine"),
        ("Glu", "L-glutamic acid"),
        ("Gln", "L-glutamine"),
        ("Gly", "glycine"),
        ("His", "L-histidine"),
        ("Ile", "L-isoleucine"),
        ("Leu", "L-leucine"),
        ("Lys", "L-lysine"),
        ("Met", "L-methionine"),
        ("Phe", "L-phenylalanine"),
        ("Pro", "L-proline"),
        ("Ser", "L-serine"),
        ("Thr", "L-threonine"),
        ("Trp", "L-tryptophan"),
        ("Tyr", "L-tyrosine"),
        ("Val", "L-valine"),
    ] {
        let res = build_biopolymer(seq, BiopolymerKind::Peptide, false)
            .unwrap_or_else(|e| panic!("failed {seq}: {e}"));
        let name = structure_to_name(&res.scene, Some(&res.smiles), None);
        assert_eq!(
            name.as_deref(),
            Some(expected_name),
            "monomer {seq} (SMILES {}) resolved to {name:?}",
            res.smiles
        );
    }

    // D-alanine must NOT match L-alanine.
    let d_ala = build_biopolymer("dA", BiopolymerKind::Peptide, false).unwrap();
    assert_ne!(
        structure_to_name(&d_ala.scene, Some(&d_ala.smiles), None).as_deref(),
        Some("L-alanine")
    );

    for (seq, kind, expected_name) in [
        ("A", BiopolymerKind::Rna, "adenosine"),
        ("G", BiopolymerKind::Rna, "guanosine"),
        ("C", BiopolymerKind::Rna, "cytidine"),
        ("U", BiopolymerKind::Rna, "uridine"),
        ("dA", BiopolymerKind::Dna, "2'-deoxyadenosine"),
        ("dG", BiopolymerKind::Dna, "2'-deoxyguanosine"),
        ("dT", BiopolymerKind::Dna, "thymidine"),
    ] {
        let res = build_biopolymer(seq, kind, false)
            .unwrap_or_else(|e| panic!("failed {seq}: {e}"));
        let name = structure_to_name(&res.scene, Some(&res.smiles), None);
        assert_eq!(
            name.as_deref(),
            Some(expected_name),
            "nucleoside {seq} (SMILES {}) resolved to {name:?}",
            res.smiles
        );
    }
}

#[test]
fn cyclic_peptide_water_loss_and_disulfide_bridge() {
    let linear = build_biopolymer("Ala-Gly-Ser", BiopolymerKind::Peptide, false).unwrap();
    let cyclic = build_biopolymer("Ala-Gly-Ser", BiopolymerKind::Peptide, true)
        .expect("cyclic Ala-Gly-Ser must build");

    assert!(cyclic.cyclic);
    assert_eq!(cyclic.formula, "C8H13N3O4");
    assert!(
        ((linear.monoisotopic_mass - cyclic.monoisotopic_mass) - WATER_MONO).abs() < 1e-6,
        "cyclic peptide must differ from linear by exactly H2O ({WATER_MONO} Da)"
    );
    cyclic.scene.validate().expect("cyclic scene must validate");
    assert_eq!(calculate_scene_formula(&cyclic.scene).formula, "C8H13N3O4");

    // HELM cyclic round-trip (even with cyclic_flag = false).
    let rt = build_biopolymer(&cyclic.helm, BiopolymerKind::Peptide, false)
        .expect("HELM cyclic peptide must round-trip");
    assert!(rt.cyclic);
    assert_eq!(rt.formula, "C8H13N3O4");

    // Disulfide bridge (`-H2` loss vs reduced linear CAGC).
    let reduced = build_biopolymer("CAGC", BiopolymerKind::Peptide, false).unwrap();
    let oxidized = build_biopolymer(
        "PEPTIDE1{C.A.G.C}$PEPTIDE1,PEPTIDE1,1:R3-4:R3$$$",
        BiopolymerKind::Peptide,
        false,
    )
    .expect("disulfide HELM peptide must build");
    assert_eq!(oxidized.disulfide_bridges, vec![(1, 4)]);
    assert_eq!(reduced.formula, "C11H20N4O5S2");
    assert_eq!(oxidized.formula, "C11H18N4O5S2");
    assert!(
        ((reduced.monoisotopic_mass - oxidized.monoisotopic_mass) - 2.0 * H_MONO).abs() < 1e-6
    );
    assert_eq!(
        calculate_scene_formula(&oxidized.scene).formula,
        "C11H18N4O5S2"
    );
}

#[test]
fn dna_atgc_and_phosphorothioate_rna_ma_mg_u_exact_formulas_and_negative_esi() {
    // DNA ATGC
    let dna = build_biopolymer("ATGC", BiopolymerKind::Dna, false).expect("DNA ATGC must build");
    assert_eq!(dna.monomer_count, 4);
    assert_eq!(dna.formula, "C39H50N15O22P3");
    let expected_dna_mono = 39.0 * 12.0
        + 50.0 * 1.007_825_032
        + 15.0 * 14.003_074_004
        + 22.0 * 15.994_914_619
        + 3.0 * 30.973_761_998;
    assert!((dna.monoisotopic_mass - expected_dna_mono).abs() < 1e-6);
    assert!((dna.monoisotopic_mass - 1_173.246_769).abs() < 1e-5);

    let dna_m2h_neg = dna.esi_mz(-2).unwrap();
    let expected_dna_m2h_neg = (expected_dna_mono - 2.0 * PROTON_MASS_DA) / 2.0;
    assert!((dna_m2h_neg - expected_dna_m2h_neg).abs() < 1e-9);

    dna.scene.validate().expect("DNA ATGC scene must validate");
    let dna_sf = calculate_scene_formula(&dna.scene);
    assert_eq!(dna_sf.formula, "C39H50N15O22P3");
    assert!((dna_sf.exact_mass - dna.monoisotopic_mass).abs() < 1e-5);

    // Explicit `dA-dT-dG-dC` notation must match `ATGC` identically.
    let dna_explicit =
        build_biopolymer("dA-dT-dG-dC", BiopolymerKind::Dna, false).expect("dA-dT-dG-dC");
    assert_eq!(dna_explicit.formula, dna.formula);
    assert_eq!(dna_explicit.smiles, dna.smiles);

    // Phosphorothioate 2'-OMe RNA `mA*mG*U`
    let ps_rna = build_biopolymer("mA*mG*U", BiopolymerKind::ModifiedOligo, false)
        .expect("mA*mG*U must build");
    assert_eq!(ps_rna.monomer_count, 3);
    assert_eq!(ps_rna.formula, "C31H40N12O17P2S2");
    assert_eq!(ps_rna.beads[0].sugar, SugarModification::TwoPrimeOMe);
    assert_eq!(ps_rna.beads[0].next_linkage, LinkageKind::Phosphorothioate);
    assert_eq!(ps_rna.beads[1].sugar, SugarModification::TwoPrimeOMe);
    assert_eq!(ps_rna.beads[1].next_linkage, LinkageKind::Phosphorothioate);
    assert_eq!(ps_rna.beads[2].sugar, SugarModification::Ribose);
    assert_eq!(ps_rna.beads[2].next_linkage, LinkageKind::Terminal);

    let expected_ps_mono = 31.0 * 12.0
        + 40.0 * 1.007_825_032
        + 12.0 * 14.003_074_004
        + 17.0 * 15.994_914_619
        + 2.0 * 30.973_761_998
        + 2.0 * 31.972_071_174;
    assert!((ps_rna.monoisotopic_mass - expected_ps_mono).abs() < 1e-6);
    assert!((ps_rna.monoisotopic_mass - 978.155_104).abs() < 1e-5);

    let ps_m2h_neg = ps_rna.esi_mz(-2).unwrap();
    let expected_ps_m2h_neg = (expected_ps_mono - 2.0 * PROTON_MASS_DA) / 2.0;
    assert!((ps_m2h_neg - expected_ps_m2h_neg).abs() < 1e-9);

    ps_rna
        .scene
        .validate()
        .expect("mA*mG*U scene must validate");
    let ps_sf = calculate_scene_formula(&ps_rna.scene);
    assert_eq!(ps_sf.formula, "C31H40N12O17P2S2");
    assert!((ps_sf.exact_mass - ps_rna.monoisotopic_mass).abs() < 1e-5);

    // 5'-.../3'- wrapper + mixed 2'-OMe, 2'-F, LNA + phosphorothioate
    let mixed = build_biopolymer("5'-mA*fC*+G*U-3'", BiopolymerKind::ModifiedOligo, false)
        .expect("mixed 2'-OMe / 2'-F / LNA oligo must build");
    assert_eq!(mixed.monomer_count, 4);
    assert_eq!(mixed.beads[1].sugar, SugarModification::TwoPrimeF);
    assert_eq!(mixed.beads[2].sugar, SugarModification::Lna);
    assert_eq!(
        calculate_scene_formula(&mixed.scene).formula,
        mixed.formula
    );

    // HELM RNA1{R(A)P.R(G)P.R(U)}$$$$
    let helm_rna = build_biopolymer("RNA1{R(A)P.R(G)P.R(U)}$$$$", BiopolymerKind::Rna, false)
        .expect("HELM RNA1 must build");
    assert_eq!(helm_rna.monomer_count, 3);
    assert_eq!(helm_rna.formula, "C29H36N12O19P2");
    assert_eq!(
        calculate_scene_formula(&helm_rna.scene).formula,
        "C29H36N12O19P2"
    );

    // Circular DNA (adds 4th phosphodiester closing 3'-O to 5'-O: +PO2 - H).
    let circ_dna =
        build_biopolymer("ATGC", BiopolymerKind::Dna, true).expect("circular DNA must build");
    assert!(circ_dna.cyclic);
    assert_eq!(circ_dna.formula, "C39H49N15O24P4");
    assert_eq!(
        calculate_scene_formula(&circ_dna.scene).formula,
        "C39H49N15O24P4"
    );
}

#[test]
fn helm_rgdfv_lowercase_d_aa_deoxy_d_po4_prefix_and_trailing_sp() {
    // 1. Lowercase single-letter D-amino acids (`RGDfV` = cilengitide core, `HelmBuilderModal` Preset #1).
    let rgdfv = build_biopolymer("RGDfV", BiopolymerKind::Peptide, true)
        .expect("cyclic RGDfV must build");
    assert!(rgdfv.cyclic);
    assert_eq!(rgdfv.monomer_count, 5);
    assert_eq!(rgdfv.formula, "C26H38N8O7");
    assert!(!rgdfv.beads[0].is_d_isomer);
    assert!(!rgdfv.beads[1].is_d_isomer);
    assert!(!rgdfv.beads[2].is_d_isomer);
    assert!(rgdfv.beads[3].is_d_isomer, "lowercase `f` must be D-Phe");
    assert_eq!(rgdfv.beads[3].symbol, "dPhe");
    assert_eq!(rgdfv.beads[3].short_code, "dF");
    assert!(!rgdfv.beads[4].is_d_isomer);
    rgdfv.scene.validate().expect("RGDfV scene must validate");
    assert_eq!(calculate_scene_formula(&rgdfv.scene).formula, rgdfv.formula);

    // Must match explicit `dF` and `Cyclo(RGDfV)` and hyphenated `R-G-D-f-V`, and differ from all-L `RGDFV`.
    let rgd_df_v = build_biopolymer("RGDdFV", BiopolymerKind::Peptide, true).unwrap();
    let cyclo_rgdfv = build_biopolymer("Cyclo(RGDfV)", BiopolymerKind::Peptide, false).unwrap();
    let hyphen_rgdfv = build_biopolymer("R-G-D-f-V", BiopolymerKind::Peptide, true).unwrap();
    let all_l = build_biopolymer("RGDFV", BiopolymerKind::Peptide, true).unwrap();
    assert_eq!(rgdfv.smiles, rgd_df_v.smiles);
    assert_eq!(rgdfv.smiles, cyclo_rgdfv.smiles);
    assert_eq!(rgdfv.smiles, hyphen_rgdfv.smiles);
    assert_ne!(
        rgdfv.smiles, all_l.smiles,
        "D-Phe in RGDfV must produce different chirality from L-Phe in RGDFV"
    );

    // 2. Standard Pistoia HELM deoxyribose sugar `"d"` alongside `"dR"` in `RNA1{d(A)P...}$$$$`.
    let helm_dna_d = build_biopolymer(
        "RNA1{d(A)P.d(C)P.d(G)P.d(T)}$$$$",
        BiopolymerKind::Dna,
        false,
    )
    .expect("HELM `d(...)` deoxyribose monomer must build");
    let text_dna = build_biopolymer("ACGT", BiopolymerKind::Dna, false).unwrap();
    assert_eq!(helm_dna_d.monomer_count, 4);
    assert_eq!(helm_dna_d.formula, text_dna.formula);
    assert_eq!(helm_dna_d.smiles, text_dna.smiles);
    assert_eq!(
        calculate_scene_formula(&helm_dna_d.scene).formula,
        helm_dna_d.formula
    );

    // 3. `5'-PO4-` and `5'-PO4 ` prefixes alongside `p-`/`P-`/`p`.
    let po4_dna = build_biopolymer("5'-PO4-ACGT", BiopolymerKind::Dna, false)
        .expect("5'-PO4-ACGT must build");
    let po4_space = build_biopolymer("5'-PO4 ACGT-3'", BiopolymerKind::Dna, false)
        .expect("5'-PO4 ACGT-3' must build");
    let p_dna = build_biopolymer("p-ACGT", BiopolymerKind::Dna, false).unwrap();
    assert_eq!(po4_dna.formula, p_dna.formula);
    assert_eq!(po4_dna.formula, "C39H51N15O25P4");
    assert_eq!(po4_dna.smiles, p_dna.smiles);
    assert_eq!(po4_space.smiles, p_dna.smiles);
    assert_eq!(
        calculate_scene_formula(&po4_dna.scene).formula,
        po4_dna.formula
    );

    // 4. Trailing 3'-[sP] in linear HELM oligos is preserved (not silently dropped).
    let linear_ag = build_biopolymer("RNA1{R(A)P.R(G)}$$$$", BiopolymerKind::Rna, false).unwrap();
    let trailing_sp = build_biopolymer(
        "RNA1{R(A)P.R(G)[sP]}$$$$",
        BiopolymerKind::ModifiedOligo,
        false,
    )
    .expect("trailing 3'-[sP] linear HELM oligo must build cleanly");
    assert_eq!(trailing_sp.element_counts.get("S").copied(), Some(1));
    assert_eq!(
        trailing_sp.element_counts.get("P").copied(),
        Some(linear_ag.element_counts["P"] + 1)
    );
    assert_ne!(
        trailing_sp.formula, linear_ag.formula,
        "trailing [sP] must not be silently dropped"
    );
    assert!(
        trailing_sp.smiles.ends_with("P(=S)(O)O"),
        "SMILES must carry 3'-phosphorothioate: {}",
        trailing_sp.smiles
    );
    assert_eq!(trailing_sp.helm, "RNA1{R(A)P.R(G)[sP]}$$$$");
    trailing_sp.scene.validate().expect("3'-[sP] scene must validate");
    assert_eq!(
        calculate_scene_formula(&trailing_sp.scene).formula,
        trailing_sp.formula
    );
    // Round-trip the emitted HELM back to identical SMILES and formula.
    let trailing_sp_rt = build_biopolymer(&trailing_sp.helm, BiopolymerKind::ModifiedOligo, false)
        .expect("trailing [sP] HELM round-trip");
    assert_eq!(trailing_sp_rt.formula, trailing_sp.formula);
    assert_eq!(trailing_sp_rt.smiles, trailing_sp.smiles);
}

#[test]
fn invalid_biopolymer_residues_are_rejected() {
    for (seq, kind, cyclic) in [
        ("", BiopolymerKind::Peptide, false),
        ("   ", BiopolymerKind::Rna, false),
        ("AXG", BiopolymerKind::Peptide, false),
        ("ABG", BiopolymerKind::Peptide, false),
        ("Ala-Foo-Ser", BiopolymerKind::Peptide, false),
        ("dX-A", BiopolymerKind::Peptide, false),
        ("A", BiopolymerKind::Peptide, true),
        ("Ac-AG-NH2", BiopolymerKind::Peptide, true),
        ("ATGU", BiopolymerKind::Dna, false),
        ("mA*mG", BiopolymerKind::Dna, false),
        ("AUGT", BiopolymerKind::Rna, false),
        ("dA-dG", BiopolymerKind::Rna, false),
        ("mX*mG*U", BiopolymerKind::ModifiedOligo, false),
        ("mA**mG", BiopolymerKind::ModifiedOligo, false),
        ("*mA*mG", BiopolymerKind::ModifiedOligo, false),
        ("PEPTIDE1{A.G}$$$$", BiopolymerKind::Rna, false),
        ("RNA1{R(A)P.R(G)}$$$$", BiopolymerKind::Peptide, false),
    ] {
        assert!(
            build_biopolymer(seq, kind, cyclic).is_err(),
            "expected error for invalid sequence `{seq}` ({kind:?}, cyclic={cyclic})"
        );
    }
}

#[test]
fn biopolymer_result_serde_and_large_polymer_bead_fallback() {
    let small = build_biopolymer("Ac-RGD-NH2", BiopolymerKind::Peptide, false).unwrap();
    let json = serde_json::to_string(&small).expect("serialize BiopolymerBuildResult");
    let decoded: BiopolymerBuildResult =
        serde_json::from_str(&json).expect("deserialize BiopolymerBuildResult");
    assert_eq!(decoded.kind, small.kind);
    assert_eq!(decoded.normalized_sequence, small.normalized_sequence);
    assert_eq!(decoded.helm, small.helm);
    assert_eq!(decoded.cyclic, small.cyclic);
    assert_eq!(decoded.smiles, small.smiles);
    assert_eq!(decoded.beads, small.beads);
    assert_eq!(decoded.monomer_count, small.monomer_count);
    assert_eq!(decoded.formula, small.formula);
    assert_eq!(decoded.element_counts, small.element_counts);
    assert_eq!(decoded.disulfide_bridges, small.disulfide_bridges);
    assert_eq!(decoded.scene.atoms.len(), small.scene.atoms.len());
    assert_eq!(decoded.scene.bonds, small.scene.bonds);
    assert!((decoded.monoisotopic_mass - small.monoisotopic_mass).abs() < 1e-12);
    assert!((decoded.average_mw - small.average_mw).abs() < 1e-12);
    for (a, b) in decoded.esi_envelope.iter().zip(&small.esi_envelope) {
        assert_eq!(a.label, b.label);
        assert_eq!(a.charge, b.charge);
        assert!((a.mz - b.mz).abs() < 1e-12);
        assert!((a.average_mz - b.average_mz).abs() < 1e-12);
    }
    for (a, b) in decoded.scene.atoms.iter().zip(&small.scene.atoms) {
        assert_eq!(a.id, b.id);
        assert_eq!(a.element, b.element);
        assert!((a.position.x - b.position.x).abs() < 1e-12);
        assert!((a.position.y - b.position.y).abs() < 1e-12);
    }

    // 60-mer peptide (>400 heavy atoms) cleanly falls back to valid bead-level 2D SceneGraph.
    let long_seq = "ACDEFGHIKLMNPQRSTVWY".repeat(3);
    let large = build_biopolymer(&long_seq, BiopolymerKind::Peptide, false)
        .expect("60-mer peptide must succeed via bead fallback");
    assert_eq!(large.monomer_count, 60);
    assert_eq!(large.beads.len(), 60);
    large
        .scene
        .validate()
        .expect("fallback bead SceneGraph must validate");
}

#[test]
fn red11_p0_n_terminal_histidine_and_short_capped_peptides_parse_and_roundtrip() {
    // 1. Compact `HAG` -> HELM `PEPTIDE1{H.A.G}$$$$` and `H-A-G` must both round-trip identically.
    let hag = build_biopolymer("HAG", BiopolymerKind::Peptide, false).expect("HAG");
    assert_eq!(hag.monomer_count, 3);
    assert_eq!(hag.helm, "PEPTIDE1{H.A.G}$$$$");
    assert_eq!(hag.normalized_sequence, "H-A-G");
    assert_eq!(hag.beads[0].symbol, "His");

    let helm_hag =
        build_biopolymer("PEPTIDE1{H.A.G}$$$$", BiopolymerKind::Peptide, false).expect("HELM H.A.G");
    assert_eq!(helm_hag.monomer_count, 3);
    assert_eq!(helm_hag.beads[0].symbol, "His");
    assert_eq!(helm_hag.formula, hag.formula);
    assert_eq!(helm_hag.smiles, hag.smiles);

    let text_hag = build_biopolymer("H-A-G", BiopolymerKind::Peptide, false).expect("H-A-G");
    assert_eq!(text_hag.monomer_count, 3);
    assert_eq!(text_hag.beads[0].symbol, "His");
    assert_eq!(text_hag.formula, hag.formula);
    assert_eq!(text_hag.smiles, hag.smiles);

    // Single N-terminal Histidine in HELM and cyclic N-terminal Histidine.
    let single_h = build_biopolymer("PEPTIDE1{H}$$$$", BiopolymerKind::Peptide, false)
        .expect("PEPTIDE1{H}$$$$");
    assert_eq!(single_h.monomer_count, 1);
    assert_eq!(single_h.beads[0].symbol, "His");

    let cyc_helm = build_biopolymer(
        "PEPTIDE1{H.A.G}$PEPTIDE1,PEPTIDE1,1:R1-3:R2$$$",
        BiopolymerKind::Peptide,
        false,
    )
    .expect("cyclic HELM H.A.G");
    assert!(cyc_helm.cyclic);
    assert_eq!(cyc_helm.monomer_count, 3);
    assert_eq!(cyc_helm.beads[0].symbol, "His");

    let cyc_text =
        build_biopolymer("cyclo(H-A-G)", BiopolymerKind::Peptide, false).expect("cyclo(H-A-G)");
    assert!(cyc_text.cyclic);
    assert_eq!(cyc_text.monomer_count, 3);
    assert_eq!(cyc_text.formula, cyc_helm.formula);

    // 2. 3-letter `H-` N-terminal free-amine notation still strips `H-` as FreeH cap.
    let h_ala_gly =
        build_biopolymer("H-Ala-Gly-OH", BiopolymerKind::Peptide, false).expect("H-Ala-Gly-OH");
    let ala_gly = build_biopolymer("Ala-Gly", BiopolymerKind::Peptide, false).expect("Ala-Gly");
    assert_eq!(h_ala_gly.monomer_count, 2);
    assert_eq!(h_ala_gly.formula, ala_gly.formula);

    let h_d_ala_gly =
        build_biopolymer("H-D-Ala-Gly-OH", BiopolymerKind::Peptide, false).expect("H-D-Ala-Gly-OH");
    assert_eq!(h_d_ala_gly.monomer_count, 2);
    assert!(h_d_ala_gly.beads[0].is_d_isomer);
    assert_eq!(h_d_ala_gly.beads[0].symbol, "dAla");

    let ac_ala_nh2 =
        build_biopolymer("Ac-Ala-NH2", BiopolymerKind::Peptide, false).expect("Ac-Ala-NH2");
    assert_eq!(ac_ala_nh2.monomer_count, 1);
    assert_eq!(ac_ala_nh2.normalized_sequence, "Ac-A-NH2");

    // 3. Short C-capped peptides `AC-NH2`, `AC-OH`, `H-NH2`, `H-OH` are accepted cleanly.
    let ac_nh2 = build_biopolymer("AC-NH2", BiopolymerKind::Peptide, false).expect("AC-NH2");
    assert_eq!(ac_nh2.monomer_count, 2);
    assert_eq!(ac_nh2.normalized_sequence, "A-C-NH2");

    let ac_oh = build_biopolymer("AC-OH", BiopolymerKind::Peptide, false).expect("AC-OH");
    assert_eq!(ac_oh.monomer_count, 2);
    assert_eq!(ac_oh.normalized_sequence, "A-C");

    let h_nh2 = build_biopolymer("H-NH2", BiopolymerKind::Peptide, false).expect("H-NH2");
    assert_eq!(h_nh2.monomer_count, 1);
    assert_eq!(h_nh2.normalized_sequence, "H-NH2");

    let h_oh = build_biopolymer("H-OH", BiopolymerKind::Peptide, false).expect("H-OH");
    assert_eq!(h_oh.monomer_count, 1);
    assert_eq!(h_oh.normalized_sequence, "H");
}

#[test]
fn red11_p1_2_and_p1_3_compact_disulfide_tail_and_mixed_case_d_tripeptides() {
    // P1-2: Oxytocin and compact inline disulfide tags with trailing residues.
    let oxytocin = build_biopolymer("C(1)YIQNC(1)PLG-NH2", BiopolymerKind::Peptide, false)
        .expect("oxytocin C(1)YIQNC(1)PLG-NH2");
    assert_eq!(oxytocin.monomer_count, 9);
    assert_eq!(oxytocin.disulfide_bridges, vec![(1, 6)]);
    assert!(oxytocin.normalized_sequence.ends_with("-NH2"));
    oxytocin.scene.validate().expect("oxytocin scene validates");

    let paren = build_biopolymer("C(1)AGC(1)G", BiopolymerKind::Peptide, false).expect("C(1)AGC(1)G");
    let brack = build_biopolymer("C[1]AGC[1]G", BiopolymerKind::Peptide, false).expect("C[1]AGC[1]G");
    assert_eq!(paren.monomer_count, 5);
    assert_eq!(paren.disulfide_bridges, vec![(1, 4)]);
    assert_eq!(paren.formula, brack.formula);
    assert_eq!(paren.smiles, brack.smiles);

    // P1-3: Mixed-case D-tripeptides must NOT collapse to a single 3-letter amino acid.
    for (seq, expected_d) in [
        ("ASp", [false, false, true]),
        ("AlA", [false, true, false]),
        ("VAl", [false, false, true]),
        ("CYs", [false, false, true]),
        ("ala", [true, true, true]),
        ("dALA", [true, false, false]),
    ] {
        let res = build_biopolymer(seq, BiopolymerKind::Peptide, false)
            .unwrap_or_else(|e| panic!("expected 3-mer `{seq}` to build: {e}"));
        assert_eq!(res.monomer_count, 3, "`{seq}` must parse as 3 residues");
        let got_d: Vec<bool> = res.beads.iter().map(|b| b.is_d_isomer).collect();
        assert_eq!(got_d, expected_d, "D-isomer flags for `{seq}`");
    }

    // Strict Title-case 3-letter single monomers still parse as 1 residue.
    let ala = build_biopolymer("Ala", BiopolymerKind::Peptide, false).expect("Ala");
    assert_eq!(ala.monomer_count, 1);
    assert!(!ala.beads[0].is_d_isomer);
    let d_ala = build_biopolymer("dAla", BiopolymerKind::Peptide, false).expect("dAla");
    assert_eq!(d_ala.monomer_count, 1);
    assert!(d_ala.beads[0].is_d_isomer);
}

#[test]
fn red11_p1_4_terminal_phosphorothioate_normalized_sequence_roundtrips() {
    let five_ps = build_biopolymer("RNA1{[sP].R(A)P.R(G)}$$$$", BiopolymerKind::ModifiedOligo, false)
        .expect("5'-[sP] HELM");
    assert_eq!(five_ps.normalized_sequence, "5'-ps-A-G-3'");
    let five_rt =
        build_biopolymer(&five_ps.normalized_sequence, BiopolymerKind::ModifiedOligo, false)
            .expect("round-trip 5'-ps-A-G-3'");
    assert_eq!(five_rt.formula, five_ps.formula);
    assert_eq!(five_rt.smiles, five_ps.smiles);
    assert_eq!(five_rt.helm, five_ps.helm);

    let three_ps = build_biopolymer("RNA1{R(A)P.R(G)[sP]}$$$$", BiopolymerKind::ModifiedOligo, false)
        .expect("3'-[sP] HELM");
    assert_eq!(three_ps.normalized_sequence, "5'-A-G-ps-3'");
    let three_rt =
        build_biopolymer(&three_ps.normalized_sequence, BiopolymerKind::ModifiedOligo, false)
            .expect("round-trip 5'-A-G-ps-3'");
    assert_eq!(three_rt.formula, three_ps.formula);
    assert_eq!(three_rt.smiles, three_ps.smiles);
    assert_eq!(three_rt.helm, three_ps.helm);

    let both_ps = build_biopolymer("5'-ps-A-G-ps-3'", BiopolymerKind::ModifiedOligo, false)
        .expect("5'-ps-A-G-ps-3'");
    assert_eq!(both_ps.normalized_sequence, "5'-ps-A-G-ps-3'");
    assert_eq!(both_ps.monomer_count, 2);
}

#[test]
fn red11_p1_5_mechanism_accepts_fused_aromatic_bridgeheads_and_5_ring_heterocycles() {
    // 1. 2-(bromomethyl)naphthalene (10 aromatic C atoms, bridgeheads have 3 aromatic bonds)
    //    undergoing side-chain SN2 with HO-.
    let mut naph = SceneGraph::new(DEFAULT_STYLE_ID);
    for i in 1..=10u64 {
        naph.atoms.push(SceneAtom::new(AtomId(i), "C", (i as f64) * 14.4, 0.0));
    }
    // Two fused 6-membered rings sharing bridgehead bond 5-10:
    // Ring 1: 1-2-3-4-5-10-1; Ring 2: 5-6-7-8-9-10-5
    let naph_arom_pairs = [
        (1, 2), (2, 3), (3, 4), (4, 5), (5, 10), (10, 1),
        (5, 6), (6, 7), (7, 8), (8, 9), (9, 10),
    ];
    for (idx, &(a, b)) in naph_arom_pairs.iter().enumerate() {
        naph.bonds.push(SceneBond::new(
            BondId((idx + 1) as u64),
            AtomId(a),
            AtomId(b),
            BondOrder::Aromatic,
        ));
    }
    // Side chain -CH2-Br on C2 + HO- nucleophile.
    naph.atoms.push(SceneAtom::new(AtomId(11), "C", 28.8, 14.4));
    naph.atoms.push(SceneAtom::new(AtomId(12), "Br", 43.2, 14.4));
    let mut oh = SceneAtom::new(AtomId(13), "O", 28.8, 28.8);
    oh.formal_charge = -1;
    oh.implicit_h = 1;
    naph.atoms.push(oh);
    naph.bonds.push(SceneBond::new(BondId(12), AtomId(2), AtomId(11), BondOrder::Single));
    naph.bonds.push(SceneBond::new(BondId(13), AtomId(11), AtomId(12), BondOrder::Single));

    let arrows = [
        MechanismArrow {
            kind: ArrowElectronKind::TwoElectron,
            source: ElectronSource::AtomLonePair(AtomId(13)),
            sink: ElectronSink::BondForm {
                from: AtomId(13),
                to: AtomId(11),
            },
        },
        MechanismArrow {
            kind: ArrowElectronKind::TwoElectron,
            source: ElectronSource::BondPair(BondId(13)),
            sink: ElectronSink::Atom(AtomId(12)),
        },
    ];
    let naph_res = apply_mechanism_step(&naph, &arrows)
        .expect("SN2 on 2-(bromomethyl)naphthalene must not fail on bridgehead aromatic C");
    assert_eq!(naph_res.cleaved_bonds, vec![BondId(13)]);

    // 2. Untouched aromatic furan (O) and pyrrole (NH) 5-membered heterocycles alongside SN2.
    for (hetero_elem, hetero_h) in [("O", 0u8), ("N", 1u8)] {
        let mut het = SceneGraph::new(DEFAULT_STYLE_ID);
        let mut h_atom = SceneAtom::new(AtomId(1), hetero_elem, 0.0, 0.0);
        h_atom.implicit_h = hetero_h;
        het.atoms.push(h_atom);
        for i in 2..=5u64 {
            het.atoms.push(SceneAtom::new(AtomId(i), "C", (i as f64) * 14.4, 0.0));
        }
        for (idx, &(a, b)) in [(1, 2), (2, 3), (3, 4), (4, 5), (5, 1)].iter().enumerate() {
            het.bonds.push(SceneBond::new(
                BondId((idx + 1) as u64),
                AtomId(a),
                AtomId(b),
                BondOrder::Aromatic,
            ));
        }
        // Separate CH3-Br + HO- undergoing SN2 in the same scene.
        het.atoms.push(SceneAtom::new(AtomId(6), "C", 0.0, 30.0));
        het.atoms.push(SceneAtom::new(AtomId(7), "Br", 14.4, 30.0));
        let mut nu = SceneAtom::new(AtomId(8), "O", -14.4, 30.0);
        nu.formal_charge = -1;
        nu.implicit_h = 1;
        het.atoms.push(nu);
        het.bonds.push(SceneBond::new(BondId(6), AtomId(6), AtomId(7), BondOrder::Single));

        let step = apply_mechanism_step(
            &het,
            &[
                MechanismArrow {
                    kind: ArrowElectronKind::TwoElectron,
                    source: ElectronSource::AtomLonePair(AtomId(8)),
                    sink: ElectronSink::BondForm {
                        from: AtomId(8),
                        to: AtomId(6),
                    },
                },
                MechanismArrow {
                    kind: ArrowElectronKind::TwoElectron,
                    source: ElectronSource::BondPair(BondId(6)),
                    sink: ElectronSink::Atom(AtomId(7)),
                },
            ],
        );
        assert!(
            step.is_ok(),
            "5-membered aromatic heterocycle ({hetero_elem}) must not fail octet check: {step:?}"
        );
    }
}

#[test]
fn red11_p1_6_mechanism_persists_frozen_inferred_h_and_conserves_formula() {
    // 1. CH3-NH-Br -> CH3-NH+ + Br- (all atoms constructed with SceneAtom::new, implicit_h == 0).
    let mut scene = SceneGraph::new(DEFAULT_STYLE_ID);
    scene.atoms.extend([
        SceneAtom::new(AtomId(1), "C", 0.0, 0.0),
        SceneAtom::new(AtomId(2), "N", 14.4, 0.0),
        SceneAtom::new(AtomId(3), "Br", 28.8, 0.0),
    ]);
    scene.bonds.extend([
        SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
        SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Single),
    ]);
    let before_formula = calculate_scene_formula(&scene).formula;
    assert_eq!(before_formula, "CH4BrN");

    let step1 = apply_mechanism_step(
        &scene,
        &[MechanismArrow {
            kind: ArrowElectronKind::TwoElectron,
            source: ElectronSource::BondPair(BondId(2)),
            sink: ElectronSink::Atom(AtomId(3)),
        }],
    )
    .expect("heterolysis of CH3-NH-Br must succeed");

    let n_after = step1
        .next_scene
        .atoms
        .iter()
        .find(|a| a.id == AtomId(2))
        .unwrap();
    assert_eq!(n_after.formal_charge, 1);
    assert_eq!(
        n_after.implicit_h, 1,
        "frozen attached_h must persist into next_scene.atoms[i].implicit_h"
    );
    assert_eq!(
        calculate_scene_formula(&step1.next_scene).formula,
        before_formula,
        "formula must be conserved without +2 phantom H"
    );

    // 2. Chained step: nucleophilic capture of CH3-NH+ by H2O must succeed cleanly.
    let mut chain_scene = step1.next_scene.clone();
    chain_scene.atoms.push(SceneAtom::new(AtomId(4), "O", 14.4, 24.0));
    let step2 = apply_mechanism_step(
        &chain_scene,
        &[MechanismArrow {
            kind: ArrowElectronKind::TwoElectron,
            source: ElectronSource::AtomLonePair(AtomId(4)),
            sink: ElectronSink::BondForm {
                from: AtomId(4),
                to: AtomId(2),
            },
        }],
    )
    .expect("chained nucleophilic capture of CH3-NH+ by H2O must succeed");
    assert_eq!(calculate_scene_formula(&step2.next_scene).formula, "CH6BrNO");

    // 3. H2P-Br -> H2P+ + Br- and HS-Br -> HS+ + Br- also conserve formula.
    for (elem, expected_h, expected_formula) in [("P", 2u8, "BrH2P"), ("S", 1u8, "BrHS")] {
        let mut s = SceneGraph::new(DEFAULT_STYLE_ID);
        s.atoms.extend([
            SceneAtom::new(AtomId(1), elem, 0.0, 0.0),
            SceneAtom::new(AtomId(2), "Br", 14.4, 0.0),
        ]);
        s.bonds.push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));
        assert_eq!(calculate_scene_formula(&s).formula, expected_formula);
        let res = apply_mechanism_step(
            &s,
            &[MechanismArrow {
                kind: ArrowElectronKind::TwoElectron,
                source: ElectronSource::BondPair(BondId(1)),
                sink: ElectronSink::Atom(AtomId(2)),
            }],
        )
        .expect("heterolysis must succeed");
        assert_eq!(res.next_scene.atoms[0].implicit_h, expected_h);
        assert_eq!(
            calculate_scene_formula(&res.next_scene).formula,
            expected_formula
        );
    }
}

#[test]
fn w5_clean2_vfy04_p1_1_uppercase_three_letter_h_cap_and_d_prefixed_residues() {
    // Uppercase single-residue 3-letter forms and `H-dXXX-...` must strip `H-` as the
    // free N-terminal cap instead of prepending a phantom Histidine (+137.059 Da).
    let ref_ala = build_biopolymer("Ala", BiopolymerKind::Peptide, false).expect("Ala");
    let h_ala_oh = build_biopolymer("H-ALA-OH", BiopolymerKind::Peptide, false).expect("H-ALA-OH");
    assert_eq!(h_ala_oh.monomer_count, 1);
    assert_eq!(h_ala_oh.beads[0].symbol, "Ala");
    assert!(!h_ala_oh.beads[0].is_d_isomer);
    assert_eq!(h_ala_oh.formula, ref_ala.formula);
    assert_eq!(h_ala_oh.smiles, ref_ala.smiles);
    assert!((h_ala_oh.monoisotopic_mass - ref_ala.monoisotopic_mass).abs() < 1e-9);

    let ref_his = build_biopolymer("His", BiopolymerKind::Peptide, false).expect("His");
    let h_his_oh = build_biopolymer("H-HIS-OH", BiopolymerKind::Peptide, false).expect("H-HIS-OH");
    assert_eq!(h_his_oh.monomer_count, 1);
    assert_eq!(h_his_oh.beads[0].symbol, "His");
    assert!(!h_his_oh.beads[0].is_d_isomer);
    assert_eq!(h_his_oh.formula, ref_his.formula);
    assert_eq!(h_his_oh.smiles, ref_his.smiles);
    assert!((h_his_oh.monoisotopic_mass - ref_his.monoisotopic_mass).abs() < 1e-9);

    let ref_d_ala = build_biopolymer("dAla", BiopolymerKind::Peptide, false).expect("dAla");
    let h_d_ala_oh =
        build_biopolymer("H-D-ALA-OH", BiopolymerKind::Peptide, false).expect("H-D-ALA-OH");
    assert_eq!(h_d_ala_oh.monomer_count, 1);
    assert_eq!(h_d_ala_oh.beads[0].symbol, "dAla");
    assert!(h_d_ala_oh.beads[0].is_d_isomer);
    assert_eq!(h_d_ala_oh.formula, ref_d_ala.formula);
    assert_eq!(h_d_ala_oh.smiles, ref_d_ala.smiles);

    let h_dala_oh =
        build_biopolymer("H-dALA-OH", BiopolymerKind::Peptide, false).expect("H-dALA-OH");
    assert_eq!(h_dala_oh.monomer_count, 1);
    assert_eq!(h_dala_oh.beads[0].symbol, "dAla");
    assert!(h_dala_oh.beads[0].is_d_isomer);
    assert_eq!(h_dala_oh.formula, ref_d_ala.formula);

    let ref_dala_gly =
        build_biopolymer("dAla-Gly", BiopolymerKind::Peptide, false).expect("dAla-Gly");
    let h_dala_gly_oh =
        build_biopolymer("H-dALA-GLY-OH", BiopolymerKind::Peptide, false).expect("H-dALA-GLY-OH");
    assert_eq!(h_dala_gly_oh.monomer_count, 2);
    assert_eq!(h_dala_gly_oh.beads[0].symbol, "dAla");
    assert!(h_dala_gly_oh.beads[0].is_d_isomer);
    assert_eq!(h_dala_gly_oh.beads[1].symbol, "Gly");
    assert!(!h_dala_gly_oh.beads[1].is_d_isomer);
    assert_eq!(h_dala_gly_oh.formula, ref_dala_gly.formula);
    assert_eq!(h_dala_gly_oh.smiles, ref_dala_gly.smiles);

    // Existing 1-letter N-terminal His, short C-capped forms, HELM, and 3-letter His-Ala remain unchanged.
    let hag = build_biopolymer("HAG", BiopolymerKind::Peptide, false).expect("HAG");
    let h_a_g = build_biopolymer("H-A-G", BiopolymerKind::Peptide, false).expect("H-A-G");
    let helm_hag =
        build_biopolymer("PEPTIDE1{H.A.G}$$$$", BiopolymerKind::Peptide, false).expect("HELM HAG");
    assert_eq!(h_a_g.monomer_count, 3);
    assert_eq!(h_a_g.beads[0].symbol, "His");
    assert_eq!(h_a_g.formula, hag.formula);
    assert_eq!(helm_hag.formula, hag.formula);

    let h_nh2 = build_biopolymer("H-NH2", BiopolymerKind::Peptide, false).expect("H-NH2");
    assert_eq!(h_nh2.monomer_count, 1);
    assert_eq!(h_nh2.beads[0].symbol, "His");
    assert_eq!(h_nh2.normalized_sequence, "H-NH2");

    let h_oh = build_biopolymer("H-OH", BiopolymerKind::Peptide, false).expect("H-OH");
    assert_eq!(h_oh.monomer_count, 1);
    assert_eq!(h_oh.beads[0].symbol, "His");
    assert_eq!(h_oh.formula, ref_his.formula);

    let ac_nh2 = build_biopolymer("AC-NH2", BiopolymerKind::Peptide, false).expect("AC-NH2");
    assert_eq!(ac_nh2.monomer_count, 2);
    assert_eq!(ac_nh2.normalized_sequence, "A-C-NH2");

    let ref_his_ala = build_biopolymer("His-Ala", BiopolymerKind::Peptide, false).expect("His-Ala");
    let h_his_ala_oh =
        build_biopolymer("H-His-Ala-OH", BiopolymerKind::Peptide, false).expect("H-His-Ala-OH");
    assert_eq!(h_his_ala_oh.monomer_count, 2);
    assert_eq!(h_his_ala_oh.beads[0].symbol, "His");
    assert_eq!(h_his_ala_oh.beads[1].symbol, "Ala");
    assert_eq!(h_his_ala_oh.formula, ref_his_ala.formula);
}

#[test]
fn w5_clean2_vfy04_p1_2_strip_cyclo_wrapper_preserves_d_cys_compact_disulfides() {
    // Compact 1-letter disulfide peptides starting with lowercase D-Cys `c(1)...(1)` must NOT be
    // misclassified as cyclic `c(...)` wrappers.
    let d_oxy = build_biopolymer("c(1)YIQNC(1)", BiopolymerKind::Peptide, false)
        .expect("c(1)YIQNC(1)");
    let l_oxy = build_biopolymer("C(1)YIQNC(1)", BiopolymerKind::Peptide, false)
        .expect("C(1)YIQNC(1)");
    assert!(!d_oxy.cyclic, "c(1)YIQNC(1) is disulfide-bridged linear, not head-to-tail cyclic");
    assert_eq!(d_oxy.monomer_count, 6);
    assert_eq!(d_oxy.disulfide_bridges, vec![(1, 6)]);
    assert_eq!(d_oxy.beads[0].symbol, "dCys");
    assert!(d_oxy.beads[0].is_d_isomer);
    assert_eq!(d_oxy.beads[5].symbol, "Cys");
    assert!(!d_oxy.beads[5].is_d_isomer);
    assert_eq!(d_oxy.formula, l_oxy.formula);
    d_oxy.scene.validate().expect("c(1)YIQNC(1) scene validates");

    let d_cagc = build_biopolymer("c(1)AGC(1)", BiopolymerKind::Peptide, false)
        .expect("c(1)AGC(1)");
    let l_cagc = build_biopolymer("C(1)AGC(1)", BiopolymerKind::Peptide, false)
        .expect("C(1)AGC(1)");
    assert!(!d_cagc.cyclic);
    assert_eq!(d_cagc.monomer_count, 4);
    assert_eq!(d_cagc.disulfide_bridges, vec![(1, 4)]);
    assert_eq!(d_cagc.beads[0].symbol, "dCys");
    assert!(d_cagc.beads[0].is_d_isomer);
    assert_eq!(d_cagc.beads[3].symbol, "Cys");
    assert!(!d_cagc.beads[3].is_d_isomer);
    assert_eq!(d_cagc.formula, l_cagc.formula);

    let d_cc = build_biopolymer("c(1)c(1)", BiopolymerKind::Peptide, false).expect("c(1)c(1)");
    assert!(!d_cc.cyclic);
    assert_eq!(d_cc.monomer_count, 2);
    assert_eq!(d_cc.disulfide_bridges, vec![(1, 2)]);
    assert!(d_cc.beads[0].is_d_isomer && d_cc.beads[1].is_d_isomer);

    // True `c(...)` cyclic wrappers (including nested disulfide parens) still parse as cyclic.
    let c_rgdfv = build_biopolymer("c(RGDfV)", BiopolymerKind::Peptide, false).expect("c(RGDfV)");
    let cyclo_rgdfv =
        build_biopolymer("cyclo(RGDfV)", BiopolymerKind::Peptide, false).expect("cyclo(RGDfV)");
    assert!(c_rgdfv.cyclic);
    assert_eq!(c_rgdfv.monomer_count, 5);
    assert_eq!(c_rgdfv.beads[3].symbol, "dPhe");
    assert!(c_rgdfv.beads[3].is_d_isomer);
    assert_eq!(c_rgdfv.formula, cyclo_rgdfv.formula);
    assert_eq!(c_rgdfv.smiles, cyclo_rgdfv.smiles);

    let cyc_disulfide = build_biopolymer("c(C(1)AGC(1))", BiopolymerKind::Peptide, false)
        .expect("c(C(1)AGC(1))");
    assert!(cyc_disulfide.cyclic);
    assert_eq!(cyc_disulfide.monomer_count, 4);
    assert_eq!(cyc_disulfide.disulfide_bridges, vec![(1, 4)]);
}

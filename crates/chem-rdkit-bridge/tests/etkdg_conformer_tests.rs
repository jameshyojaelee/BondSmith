//! Integration and scientific accuracy tests for the ETKDGv3 + MMFF94s/UFF conformer
//! ensemble bridge, deterministic pure-Rust torsion fallback, and 3D geometry / 2D NOESY
//! distance analytics.

use chem_rdkit_bridge::conformer_etkdg::{
    Atom3DCoord, Bond3DEdge, Conformer3DEntry, ConformerEnsemble, DihedralMeasurement,
    InterprotonNoeDistance, METHOD_ETKDGV3_MMFF94S, METHOD_PURE_RUST_FALLBACK, NoeIntensityClass,
    ROOM_TEMPERATURE_K, boltzmann_average_r6, boltzmann_weights_at_temperature,
    classify_noe_intensity, compute_boltzmann_noe_distances, generate_conformer_ensemble,
    generate_conformer_ensemble_pure_rust, measure_angle_deg, measure_dihedral,
    measure_dihedral_deg, measure_distance_angstrom, parse_native_conformer_json,
};
use chem_rdkit_bridge::{BridgeError, EXPECTED_ABI_VERSION};

fn atom(index: usize, atomic_num: u8, symbol: &str, x: f64, y: f64, z: f64) -> Atom3DCoord {
    Atom3DCoord {
        index,
        atomic_num,
        symbol: symbol.to_owned(),
        x,
        y,
        z,
    }
}

fn synthetic_conf(
    energy_kcal: f64,
    weight: f64,
    atoms: Vec<Atom3DCoord>,
    bonds: Vec<Bond3DEdge>,
) -> Conformer3DEntry {
    Conformer3DEntry {
        energy_kcal,
        rel_energy_kcal: 0.0,
        boltzmann_weight: weight,
        force_field: "synthetic".to_owned(),
        atoms,
        bonds,
    }
}

#[test]
fn boltzmann_weights_sum_to_one_and_rank_by_energy() {
    let energies = [10.0, 10.592_484_95, 12.0, 15.0];
    let weights = boltzmann_weights_at_temperature(&energies, ROOM_TEMPERATURE_K);
    assert_eq!(weights.len(), 4);
    let sum: f64 = weights.iter().sum();
    assert!((sum - 1.0).abs() < 1e-12, "weights sum = {sum}");
    // Strictly decreasing with increasing energy
    for pair in weights.windows(2) {
        assert!(pair[0] > pair[1], "weights not monotonic: {weights:?}");
    }
    // At deltaE = RT (0.59248495 kcal/mol at 298.15 K), ratio w1 / w0 == 1/e.
    let ratio = weights[1] / weights[0];
    let expected = (-1.0_f64).exp();
    assert!(
        (ratio - expected).abs() < 1e-6,
        "w1/w0 = {ratio} vs 1/e = {expected}"
    );
}

#[test]
fn r6_boltzmann_noe_averaging_beats_arithmetic_mean() {
    // 2.0 Å @ 50% + 4.0 Å @ 50%:
    //   arithmetic mean = 3.00 Å (WRONG for dipolar cross-relaxation)
    //   r^-6 average    = (0.5 * 2^-6 + 0.5 * 4^-6)^(-1/6) = 2.238396... Å (~2.24 Å)
    let r_direct = boltzmann_average_r6(&[(2.0, 0.5), (4.0, 0.5)]).unwrap();
    let expected = (0.5_f64 * 2.0_f64.powi(-6) + 0.5_f64 * 4.0_f64.powi(-6)).powf(-1.0 / 6.0);
    assert!((r_direct - expected).abs() < 1e-12);
    assert!(
        (r_direct - 2.24).abs() < 0.005,
        "expected ~2.24 Å, got {r_direct:.6}"
    );
    assert!(
        (r_direct - 3.0).abs() > 0.7,
        "must not be arithmetic mean 3.0 Å"
    );

    // End-to-end check through `compute_boltzmann_noe_distances` on a 2-conformer ensemble.
    let c0 = synthetic_conf(
        0.0,
        0.5,
        vec![
            atom(0, 1, "H", 0.0, 0.0, 0.0),
            atom(1, 1, "H", 2.0, 0.0, 0.0),
        ],
        vec![],
    );
    let c1 = synthetic_conf(
        0.0,
        0.5,
        vec![
            atom(0, 1, "H", 0.0, 0.0, 0.0),
            atom(1, 1, "H", 4.0, 0.0, 0.0),
        ],
        vec![],
    );
    let ensemble = ConformerEnsemble {
        smiles: "[H].[H]".to_owned(),
        method: "synthetic".to_owned(),
        temperature_k: ROOM_TEMPERATURE_K,
        conformers: vec![c0, c1],
    };

    let noes = compute_boltzmann_noe_distances(&ensemble, 5.0);
    assert_eq!(noes.len(), 1);
    let noe: &InterprotonNoeDistance = &noes[0];
    assert_eq!((noe.atom_i, noe.atom_j), (0, 1));
    assert!((noe.r_eff_angstrom - expected).abs() < 1e-12);
    assert!((noe.r_eff_angstrom - 2.24).abs() < 0.005);
    assert!((noe.min_distance_angstrom - 2.0).abs() < 1e-12);
    assert!((noe.max_distance_angstrom - 4.0).abs() < 1e-12);
    assert_eq!(noe.intensity_class, NoeIntensityClass::Strong);
    assert_eq!(classify_noe_intensity(2.24), NoeIntensityClass::Strong);
    assert_eq!(classify_noe_intensity(2.90), NoeIntensityClass::Medium);
    assert_eq!(classify_noe_intensity(4.10), NoeIntensityClass::Weak);
    assert_eq!(classify_noe_intensity(5.40), NoeIntensityClass::VeryWeak);
}

#[test]
fn exact_distance_angle_and_dihedral_measurements() {
    // Helper placing 4 atoms with j=(0,0,0), k=(0,0,1), i=(1,0,0), and l=(cos θ, sin θ, 1).
    let make_dihedral_conf = |theta_deg: f64| {
        let th = theta_deg.to_radians();
        synthetic_conf(
            0.0,
            1.0,
            vec![
                atom(0, 6, "C", 1.0, 0.0, 0.0),
                atom(1, 6, "C", 0.0, 0.0, 0.0),
                atom(2, 6, "C", 0.0, 0.0, 1.0),
                atom(3, 6, "C", th.cos(), th.sin(), 1.0),
            ],
            vec![
                Bond3DEdge {
                    begin_idx: 0,
                    end_idx: 1,
                    order: 1,
                },
                Bond3DEdge {
                    begin_idx: 1,
                    end_idx: 2,
                    order: 1,
                },
                Bond3DEdge {
                    begin_idx: 2,
                    end_idx: 3,
                    order: 1,
                },
            ],
        )
    };

    // Cis = 0°
    let cis = make_dihedral_conf(0.0);
    assert!((measure_distance_angstrom(&cis, 0, 1).unwrap() - 1.0).abs() < 1e-12);
    assert!((measure_distance_angstrom(&cis, 0, 3).unwrap() - 1.0).abs() < 1e-12);
    assert!((measure_angle_deg(&cis, 0, 1, 2).unwrap() - 90.0).abs() < 1e-12);
    assert!((measure_dihedral_deg(&cis, 0, 1, 2, 3).unwrap() - 0.0).abs() < 1e-10);
    let m_cis: DihedralMeasurement = measure_dihedral(&cis, 0, 1, 2, 3).unwrap();
    assert_eq!(m_cis.conformation_class, "synperiplanar");

    // +Gauche = +60° and -Gauche = -60°
    let g_plus = make_dihedral_conf(60.0);
    assert!((measure_dihedral_deg(&g_plus, 0, 1, 2, 3).unwrap() - 60.0).abs() < 1e-10);
    assert_eq!(
        measure_dihedral(&g_plus, 0, 1, 2, 3)
            .unwrap()
            .conformation_class,
        "synclinal"
    );

    let g_minus = make_dihedral_conf(-60.0);
    assert!((measure_dihedral_deg(&g_minus, 0, 1, 2, 3).unwrap() - (-60.0)).abs() < 1e-10);
    assert_eq!(
        measure_dihedral(&g_minus, 0, 1, 2, 3)
            .unwrap()
            .conformation_class,
        "synclinal"
    );

    // Anticlinal = +120°
    let ac = make_dihedral_conf(120.0);
    assert!((measure_dihedral_deg(&ac, 0, 1, 2, 3).unwrap() - 120.0).abs() < 1e-10);
    assert_eq!(
        measure_dihedral(&ac, 0, 1, 2, 3)
            .unwrap()
            .conformation_class,
        "anticlinal"
    );

    // Anti / trans = 180°
    let anti = make_dihedral_conf(180.0);
    assert!((measure_dihedral_deg(&anti, 0, 1, 2, 3).unwrap() - 180.0).abs() < 1e-10);
    assert_eq!(
        measure_dihedral(&anti, 0, 1, 2, 3)
            .unwrap()
            .conformation_class,
        "antiperiplanar"
    );

    // Out-of-bounds and degenerate collinear checks return None cleanly.
    assert!(measure_distance_angstrom(&cis, 0, 99).is_none());
    assert!(measure_angle_deg(&cis, 0, 1, 99).is_none());
    assert!(measure_dihedral_deg(&cis, 0, 1, 2, 99).is_none());
    let collinear = synthetic_conf(
        0.0,
        1.0,
        vec![
            atom(0, 6, "C", 0.0, 0.0, 0.0),
            atom(1, 6, "C", 1.0, 0.0, 0.0),
            atom(2, 6, "C", 2.0, 0.0, 0.0),
            atom(3, 6, "C", 3.0, 0.0, 0.0),
        ],
        vec![],
    );
    assert!((measure_angle_deg(&collinear, 0, 1, 2).unwrap() - 180.0).abs() < 1e-10);
    assert!(measure_dihedral_deg(&collinear, 0, 1, 2, 3).is_none());
}

#[test]
fn graceful_fallback_when_prebuilt_rdkit_lacks_optional_symbol() {
    // If libchem_rdkit is present, ABI 1 must still load cleanly with zero breakage.
    if let Ok(rd) = chem_rdkit_bridge::bridge() {
        assert_eq!(rd.abi_version(), EXPECTED_ABI_VERSION);
        let native_res = rd.embed_conformers_etkdg("CCCC", 6, 42, true).unwrap();
        if !rd.has_etkdg_conformers() {
            assert!(
                native_res.is_none(),
                "older prebuilt libchem_rdkit without chem_bridge_embed_conformers_json must return Ok(None)"
            );
        } else {
            assert!(native_res.is_some());
        }
    }

    // `generate_conformer_ensemble` always succeeds, choosing native ETKDGv3 when present
    // or pure-Rust torsion fallback when the optional symbol is absent.
    let ens = generate_conformer_ensemble("CCCC", 6, 42).unwrap();
    assert!(!ens.conformers.is_empty());
    assert!(
        ens.method == METHOD_ETKDGV3_MMFF94S || ens.method == METHOD_PURE_RUST_FALLBACK,
        "unexpected method: {}",
        ens.method
    );
    let w_sum: f64 = ens.conformers.iter().map(|c| c.boltzmann_weight).sum();
    assert!((w_sum - 1.0).abs() < 1e-9, "Boltzmann weight sum = {w_sum}");
}

#[test]
fn pure_rust_butane_ensemble_samples_anti_and_gauche_with_valid_boltzmann_weights() {
    let ens = generate_conformer_ensemble_pure_rust("CCCC", 8, 2026).unwrap();
    assert_eq!(ens.method, METHOD_PURE_RUST_FALLBACK);
    assert!((ens.temperature_k - ROOM_TEMPERATURE_K).abs() < 1e-9);
    assert!(
        ens.conformers.len() >= 2,
        "expected >= 2 conformers (anti + gauche) for butane, got {}",
        ens.conformers.len()
    );

    // Determinism check: identical inputs produce identical output.
    let ens2 = generate_conformer_ensemble_pure_rust("CCCC", 8, 2026).unwrap();
    assert_eq!(ens, ens2);

    // Boltzmann weights sum to 1.0, sorted ascending in energy, global minimum has rel_energy == 0.
    let w_sum: f64 = ens.conformers.iter().map(|c| c.boltzmann_weight).sum();
    assert!((w_sum - 1.0).abs() < 1e-12);
    assert!(ens.conformers[0].rel_energy_kcal.abs() < 1e-12);
    for pair in ens.conformers.windows(2) {
        assert!(pair[0].energy_kcal <= pair[1].energy_kcal + 1e-12);
        assert!(pair[0].boltzmann_weight >= pair[1].boltzmann_weight - 1e-12);
    }

    // Lowest-energy butane conformer must be antiperiplanar (~180°), with realistic C-C and C-H bonds.
    let lowest = &ens.conformers[0];
    assert_eq!(lowest.atoms.len(), 14); // C4H10
    assert_eq!(lowest.bonds.len(), 13);
    let c0_c1 = measure_distance_angstrom(lowest, 0, 1).unwrap();
    let c1_c2 = measure_distance_angstrom(lowest, 1, 2).unwrap();
    let c0_c1_c2 = measure_angle_deg(lowest, 0, 1, 2).unwrap();
    let dih0 = measure_dihedral_deg(lowest, 0, 1, 2, 3).unwrap().abs();
    assert!((c0_c1 - 1.54).abs() < 0.08, "C0-C1 = {c0_c1}");
    assert!((c1_c2 - 1.54).abs() < 0.08, "C1-C2 = {c1_c2}");
    assert!((c0_c1_c2 - 110.0).abs() < 6.0, "C0-C1-C2 = {c0_c1_c2}");
    assert!(
        dih0 > 155.0,
        "lowest-energy butane conformer should be anti (~180°), got {dih0:.2}°"
    );

    // At least one higher-energy conformer should be gauche (~60°).
    let has_gauche = ens.conformers[1..].iter().any(|c| {
        let d = measure_dihedral_deg(c, 0, 1, 2, 3).unwrap().abs();
        (35.0..=90.0).contains(&d)
    });
    assert!(has_gauche, "expected a gauche conformer in butane ensemble");

    // Boltzmann-averaged NOESY distances should contain strong geminal & vicinal H···H pairs.
    let noes = compute_boltzmann_noe_distances(&ens, 5.0);
    assert!(!noes.is_empty());
    assert!(
        noes.iter()
            .any(|n| n.intensity_class == NoeIntensityClass::Strong)
    );
    for pair in noes.windows(2) {
        assert!(pair[0].r_eff_angstrom <= pair[1].r_eff_angstrom + 1e-12);
    }
}

#[test]
fn pure_rust_alkene_e_z_benzene_ibuprofen_and_boronic_acid() {
    // (E)-2-butene vs (Z)-2-butene dihedral angles
    let e_butene = generate_conformer_ensemble_pure_rust("C/C=C/C", 4, 7).unwrap();
    let z_butene = generate_conformer_ensemble_pure_rust("C/C=C\\C", 4, 7).unwrap();
    let e_dih = measure_dihedral_deg(&e_butene.conformers[0], 0, 1, 2, 3)
        .unwrap()
        .abs();
    let z_dih = measure_dihedral_deg(&z_butene.conformers[0], 0, 1, 2, 3)
        .unwrap()
        .abs();
    assert!(e_dih > 160.0, "(E)-2-butene dihedral = {e_dih}");
    assert!(z_dih < 20.0, "(Z)-2-butene dihedral = {z_dih}");

    // Benzene: planar ring, 12 atoms (6 C + 6 H), ortho H···H strong/medium NOE.
    let benz = generate_conformer_ensemble_pure_rust("c1ccccc1", 4, 1).unwrap();
    let b0 = &benz.conformers[0];
    assert_eq!(b0.atoms.len(), 12);
    let ring_dih = measure_dihedral_deg(b0, 0, 1, 2, 3).unwrap().abs();
    assert!(ring_dih < 3.0, "benzene ring dihedral = {ring_dih}");
    let benz_noes = compute_boltzmann_noe_distances(&benz, 5.0);
    assert!(!benz_noes.is_empty());
    // Ortho H···H in benzene is ~2.48 Å
    let min_hh = benz_noes[0].r_eff_angstrom;
    assert!(
        (2.1..=2.8).contains(&min_hh),
        "benzene shortest H···H = {min_hh}"
    );

    // Drug-like and boron-containing molecules (MMFF fallback target) succeed cleanly.
    for smiles in [
        "CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O", // ibuprofen
        "CC(=O)Oc1ccccc1C(=O)O",         // aspirin
        "OB(O)c1ccccc1",                 // phenylboronic acid
        "C1CCCCC1",                      // cyclohexane
        "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",  // caffeine
    ] {
        let ens = generate_conformer_ensemble_pure_rust(smiles, 6, 13).unwrap();
        assert!(!ens.conformers.is_empty(), "{smiles}");
        let w_sum: f64 = ens.conformers.iter().map(|c| c.boltzmann_weight).sum();
        assert!((w_sum - 1.0).abs() < 1e-10, "{smiles}: weight sum = {w_sum}");
        for c in &ens.conformers {
            for a in &c.atoms {
                assert!(
                    a.x.is_finite() && a.y.is_finite() && a.z.is_finite(),
                    "{smiles}: non-finite atom coord"
                );
            }
        }
        let noes = compute_boltzmann_noe_distances(&ens, 5.0);
        assert!(!noes.is_empty(), "{smiles}: expected interproton NOEs");
    }
}

#[test]
fn native_json_schema_parses_and_serde_roundtrips() {
    // Matches the exact compact JSON schema serialized by `chem_bridge_embed_conformers_json`.
    let sample_native_json = r#"{
      "method": "etkdgv3_mmff94s",
      "temperature_k": 298.15,
      "conformers": [
        {
          "energy_kcal": 12.500000,
          "rel_energy_kcal": 0.600000,
          "boltzmann_weight": 0.266,
          "force_field": "mmff94s",
          "atoms": [
            {"index": 0, "atomic_num": 1, "symbol": "H", "x": 0.0, "y": 0.0, "z": 0.0},
            {"index": 1, "atomic_num": 1, "symbol": "H", "x": 4.0, "y": 0.0, "z": 0.0}
          ],
          "bonds": []
        },
        {
          "energy_kcal": 11.900000,
          "rel_energy_kcal": 0.000000,
          "boltzmann_weight": 0.734,
          "force_field": "mmff94s",
          "atoms": [
            {"index": 0, "atomic_num": 1, "symbol": "H", "x": 0.0, "y": 0.0, "z": 0.0},
            {"index": 1, "atomic_num": 1, "symbol": "H", "x": 2.0, "y": 0.0, "z": 0.0}
          ],
          "bonds": []
        }
      ]
    }"#;

    let ens = parse_native_conformer_json("[H].[H]", sample_native_json).unwrap();
    assert_eq!(ens.method, METHOD_ETKDGV3_MMFF94S);
    assert_eq!(ens.conformers.len(), 2);
    // Re-sorted so lowest energy (11.9) comes first!
    assert!((ens.conformers[0].energy_kcal - 11.9).abs() < 1e-9);
    assert!(ens.conformers[0].rel_energy_kcal.abs() < 1e-9);
    assert!((ens.conformers[1].rel_energy_kcal - 0.6).abs() < 1e-9);
    let w_sum: f64 = ens.conformers.iter().map(|c| c.boltzmann_weight).sum();
    assert!((w_sum - 1.0).abs() < 1e-12);

    // Serde round-trip check across all public structs.
    let encoded = serde_json::to_string(&ens).unwrap();
    let decoded: ConformerEnsemble = serde_json::from_str(&encoded).unwrap();
    assert_eq!(ens, decoded);

    let noes = compute_boltzmann_noe_distances(&ens, 5.0);
    assert_eq!(noes.len(), 1);
    let encoded_noes = serde_json::to_string(&noes).unwrap();
    let decoded_noes: Vec<InterprotonNoeDistance> = serde_json::from_str(&encoded_noes).unwrap();
    assert_eq!(noes, decoded_noes);
}

#[test]
fn invalid_inputs_return_typed_errors() {
    assert!(matches!(
        generate_conformer_ensemble("", 4, 1),
        Err(BridgeError::InvalidInput(_))
    ));
    assert!(matches!(
        generate_conformer_ensemble("CCCC", 0, 1),
        Err(BridgeError::InvalidInput(_))
    ));
    assert!(matches!(
        generate_conformer_ensemble_pure_rust("C1CC(", 4, 1),
        Err(BridgeError::InvalidInput(_))
    ));
    assert!(matches!(
        generate_conformer_ensemble_pure_rust("C1CCC", 4, 1),
        Err(BridgeError::InvalidInput(_))
    ));
}

fn signed_tet_volume(conf: &Conformer3DEntry, n0: usize, n1: usize, n2: usize, n3: usize) -> f64 {
    let p = |idx: usize| {
        let a = conf
            .atoms
            .iter()
            .find(|a| a.index == idx)
            .expect("atom index");
        [a.x, a.y, a.z]
    };
    let sub = |u: [f64; 3], v: [f64; 3]| [u[0] - v[0], u[1] - v[1], u[2] - v[2]];
    let cross = |u: [f64; 3], v: [f64; 3]| {
        [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]
    };
    let dot = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
    let p0 = p(n0);
    let p1 = p(n1);
    let p2 = p(n2);
    let p3 = p(n3);
    dot(sub(p0, p1), cross(sub(p2, p1), sub(p3, p1)))
}

fn methine_proton_of(conf: &Conformer3DEntry, heavy_idx: usize) -> usize {
    for b in &conf.bonds {
        let other = if b.begin_idx == heavy_idx {
            Some(b.end_idx)
        } else if b.end_idx == heavy_idx {
            Some(b.begin_idx)
        } else {
            None
        };
        if let Some(o) = other
            && conf.atoms.iter().any(|a| a.index == o && a.atomic_num == 1)
        {
            return o;
        }
    }
    panic!("no methine H attached to atom {heavy_idx}");
}

#[test]
fn pure_rust_tetrahedral_chirality_distinguishes_cis_and_trans_dimethylcyclohexane_noes() {
    // cis-1,2-dimethylcyclohexane: (1S, 2R) = C[C@H]1CCCC[C@H]1C (methine H's axial-equatorial)
    // trans-1,2-dimethylcyclohexane: (1S, 2S) = C[C@H]1CCCC[C@@H]1C (diequatorial chair: H's trans-diaxial)
    let cis = generate_conformer_ensemble_pure_rust("C[C@H]1CCCC[C@H]1C", 8, 42).unwrap();
    let trans = generate_conformer_ensemble_pure_rust("C[C@H]1CCCC[C@@H]1C", 8, 42).unwrap();

    // Verify exact Daylight tetrahedral signed parity is preserved on EVERY conformer (no inversion).
    for conf in &cis.conformers {
        let h1 = methine_proton_of(conf, 1);
        let h6 = methine_proton_of(conf, 6);
        // Atom 1 (`@`): SMILES neighbor order [0 (Me), h1, 6 (ring-open 1), 2] -> V > 0
        let v1 = signed_tet_volume(conf, 0, h1, 6, 2);
        // Atom 6 (`@`): SMILES neighbor order [5, h6, 1 (ring-close 1), 7 (Me)] -> V > 0
        let v6 = signed_tet_volume(conf, 5, h6, 1, 7);
        assert!(v1 > 1.0, "cis C1 '@' inverted/flattened: V = {v1}");
        assert!(v6 > 1.0, "cis C6 '@' inverted/flattened: V = {v6}");
    }
    for conf in &trans.conformers {
        let h1 = methine_proton_of(conf, 1);
        let h6 = methine_proton_of(conf, 6);
        // Atom 1 (`@`): V > 0; Atom 6 (`@@`): V < 0
        let v1 = signed_tet_volume(conf, 0, h1, 6, 2);
        let v6 = signed_tet_volume(conf, 5, h6, 1, 7);
        assert!(v1 > 1.0, "trans C1 '@' inverted/flattened: V = {v1}");
        assert!(v6 < -1.0, "trans C6 '@@' inverted/flattened: V = {v6}");
    }

    // Compare Boltzmann r^-6-averaged vicinal methine H(C1)···H(C6) NOE distance.
    let h1_cis = methine_proton_of(&cis.conformers[0], 1);
    let h6_cis = methine_proton_of(&cis.conformers[0], 6);
    let h1_trans = methine_proton_of(&trans.conformers[0], 1);
    let h6_trans = methine_proton_of(&trans.conformers[0], 6);

    let cis_noes = compute_boltzmann_noe_distances(&cis, 5.0);
    let trans_noes = compute_boltzmann_noe_distances(&trans, 5.0);
    let find_pair = |noes: &[InterprotonNoeDistance], a: usize, b: usize| {
        let (lo, hi) = if a < b { (a, b) } else { (b, a) };
        noes.iter()
            .find(|n| n.atom_i == lo && n.atom_j == hi)
            .expect("vicinal methine H···H pair within 5 Å")
            .r_eff_angstrom
    };

    let r_cis = find_pair(&cis_noes, h1_cis, h6_cis);
    let r_trans = find_pair(&trans_noes, h1_trans, h6_trans);
    assert!(
        r_cis < 2.75,
        "cis-1,2-dimethylcyclohexane methine H···H should be close (ax-eq), got {r_cis:.3} Å"
    );
    assert!(
        r_trans > 2.85,
        "trans-1,2-dimethylcyclohexane methine H···H should be farther (trans-diaxial), got {r_trans:.3} Å"
    );
    assert!(
        r_trans - r_cis > 0.25,
        "cis ({r_cis:.3} Å) and trans ({r_trans:.3} Å) diastereomers must produce distinct 3D NOE distances"
    );

    // Enantiomers F[C@H](Cl)Br vs F[C@@H](Cl)Br preserve opposite signed tetrahedral parity.
    let enant_ccw = generate_conformer_ensemble_pure_rust("F[C@H](Cl)Br", 4, 7).unwrap();
    let enant_cw = generate_conformer_ensemble_pure_rust("F[C@@H](Cl)Br", 4, 7).unwrap();
    let h_ccw = methine_proton_of(&enant_ccw.conformers[0], 1);
    let h_cw = methine_proton_of(&enant_cw.conformers[0], 1);
    let v_ccw = signed_tet_volume(&enant_ccw.conformers[0], 0, h_ccw, 2, 3);
    let v_cw = signed_tet_volume(&enant_cw.conformers[0], 0, h_cw, 2, 3);
    assert!(v_ccw > 2.0, "F[C@H](Cl)Br V = {v_ccw}");
    assert!(v_cw < -2.0, "F[C@@H](Cl)Br V = {v_cw}");
    assert!(
        (v_ccw + v_cw).abs() < 0.5,
        "enantiomer volumes should be equal and opposite: {v_ccw} vs {v_cw}"
    );

    // Acyclic diastereomers (2R,3R)- vs (2R,3S)-2,3-dichlorobutane preserve all stereocenters
    // across every sampled conformer without inversion.
    let rr = generate_conformer_ensemble_pure_rust("C[C@H](Cl)[C@H](Cl)C", 8, 19).unwrap();
    let rs = generate_conformer_ensemble_pure_rust("C[C@H](Cl)[C@@H](Cl)C", 8, 19).unwrap();
    for conf in &rr.conformers {
        let h1 = methine_proton_of(conf, 1);
        let h3 = methine_proton_of(conf, 3);
        assert!(signed_tet_volume(conf, 0, h1, 2, 3) > 1.0);
        assert!(signed_tet_volume(conf, 1, h3, 4, 5) > 1.0);
    }
    for conf in &rs.conformers {
        let h1 = methine_proton_of(conf, 1);
        let h3 = methine_proton_of(conf, 3);
        assert!(signed_tet_volume(conf, 0, h1, 2, 3) > 1.0);
        assert!(signed_tet_volume(conf, 1, h3, 4, 5) < -1.0);
    }
}

#[test]
fn pure_rust_butane_preserves_plus_and_minus_gauche_degeneracy() {
    let ens = generate_conformer_ensemble_pure_rust("CCCC", 8, 2026).unwrap();
    let dihedrals: Vec<f64> = ens
        .conformers
        .iter()
        .map(|c| measure_dihedral_deg(c, 0, 1, 2, 3).unwrap())
        .collect();

    let anti = ens
        .conformers
        .iter()
        .zip(&dihedrals)
        .find(|&(_, &d)| d.abs() > 155.0);
    let plus_gauche = ens
        .conformers
        .iter()
        .zip(&dihedrals)
        .find(|&(_, &d)| (35.0..=90.0).contains(&d));
    let minus_gauche = ens
        .conformers
        .iter()
        .zip(&dihedrals)
        .find(|&(_, &d)| (-90.0..=-35.0).contains(&d));

    assert!(anti.is_some(), "missing anti conformer: {dihedrals:?}");
    let (pg, _) = plus_gauche
        .expect("missing +gauche conformer (enantiomeric gauche must not be collapsed)");
    let (mg, _) = minus_gauche
        .expect("missing -gauche conformer (enantiomeric gauche must not be collapsed)");
    assert!(
        (pg.energy_kcal - mg.energy_kcal).abs() < 0.05,
        "+gauche ({:.4}) and -gauche ({:.4}) should be energetically degenerate",
        pg.energy_kcal,
        mg.energy_kcal
    );
    assert!(
        (pg.boltzmann_weight - mg.boltzmann_weight).abs() < 0.02,
        "+gauche ({:.4}) and -gauche ({:.4}) should have equal Boltzmann weights (2:1 gauche degeneracy)",
        pg.boltzmann_weight,
        mg.boltzmann_weight
    );
}

#[test]
fn pure_rust_ring_closure_slash_preserves_e_and_z_stereochemistry() {
    // Ring-closing slash only (`open_dir == None`, `pending_dir != None`):
    //   C1.C/C=C/1  -> (E)-2-butene (methyls 1 and 0 trans, ~180°)
    //   C1.C/C=C\1  -> (Z)-2-butene (methyls 1 and 0 cis,   ~0°)
    let e_close = generate_conformer_ensemble_pure_rust("C1.C/C=C/1", 4, 11).unwrap();
    let z_close = generate_conformer_ensemble_pure_rust("C1.C/C=C\\1", 4, 11).unwrap();
    let e_close_dih = measure_dihedral_deg(&e_close.conformers[0], 1, 2, 3, 0)
        .unwrap()
        .abs();
    let z_close_dih = measure_dihedral_deg(&z_close.conformers[0], 1, 2, 3, 0)
        .unwrap()
        .abs();
    assert!(
        e_close_dih > 160.0,
        "ring-closure (E)-2-butene C1.C/C=C/1 dihedral = {e_close_dih:.2}°"
    );
    assert!(
        z_close_dih < 20.0,
        "ring-closure (Z)-2-butene C1.C/C=C\\1 dihedral = {z_close_dih:.2}°"
    );

    // Ring-opening slash only (`open_dir != None`, `pending_dir == None`):
    //   C/1.C/C=C1  -> (Z)-2-butene (~0°)
    //   C\1.C/C=C1  -> (E)-2-butene (~180°)
    let z_open = generate_conformer_ensemble_pure_rust("C/1.C/C=C1", 4, 11).unwrap();
    let e_open = generate_conformer_ensemble_pure_rust("C\\1.C/C=C1", 4, 11).unwrap();
    let z_open_dih = measure_dihedral_deg(&z_open.conformers[0], 1, 2, 3, 0)
        .unwrap()
        .abs();
    let e_open_dih = measure_dihedral_deg(&e_open.conformers[0], 1, 2, 3, 0)
        .unwrap()
        .abs();
    assert!(
        z_open_dih < 20.0,
        "ring-open (Z)-2-butene C/1.C/C=C1 dihedral = {z_open_dih:.2}°"
    );
    assert!(
        e_open_dih > 160.0,
        "ring-open (E)-2-butene C\\1.C/C=C1 dihedral = {e_open_dih:.2}°"
    );
}

#[test]
fn native_rdkit_etkdg_mmff94s_dedup_atom_cap_and_diastereomers() {
    let Ok(rd) = chem_rdkit_bridge::bridge() else {
        return;
    };
    if !rd.has_etkdg_conformers() {
        return;
    }

    // 1. Butane: ETKDGv3 + MMFF94s with post-minimization proper-rotation RMSD dedup.
    let json = rd
        .embed_conformers_etkdg("CCCC", 24, 42, true)
        .unwrap()
        .expect("native symbol available");
    let ens = parse_native_conformer_json("CCCC", &json).unwrap();
    assert_eq!(ens.method, METHOD_ETKDGV3_MMFF94S);
    assert_eq!(ens.conformers[0].force_field, "mmff94s");
    // Post-minimization dedup must collapse redundant wells while retaining anti, +gauche, -gauche.
    assert!(
        (2..=4).contains(&ens.conformers.len()),
        "expected deduplicated butane conformers (2..=4), got {}",
        ens.conformers.len()
    );
    let dihs: Vec<f64> = ens
        .conformers
        .iter()
        .map(|c| measure_dihedral_deg(c, 0, 1, 2, 3).unwrap())
        .collect();
    assert!(
        dihs[0].abs() > 165.0,
        "lowest-energy MMFF94s butane must be anti (~180°), got {:.2}°",
        dihs[0]
    );
    assert!(
        dihs.iter().any(|&d| (40.0..=85.0).contains(&d)),
        "expected +gauche in native MMFF94s butane: {dihs:?}"
    );
    assert!(
        dihs.iter().any(|&d| (-85.0..=-40.0).contains(&d)),
        "expected -gauche in native MMFF94s butane: {dihs:?}"
    );

    // 2. Boron compound falls back cleanly from MMFF94s to UFF.
    let b_json = rd
        .embed_conformers_etkdg("OB(O)c1ccccc1", 6, 42, true)
        .unwrap()
        .expect("native symbol available");
    let b_ens = parse_native_conformer_json("OB(O)c1ccccc1", &b_json).unwrap();
    assert_eq!(b_ens.method, "etkdgv3_uff");
    assert_eq!(b_ens.conformers[0].force_field, "uff");

    // 3. 600-atom safety cap rejects oversized molecules cleanly before ETKDG.
    let huge = "C".repeat(601);
    let cap_err = rd.embed_conformers_etkdg(&huge, 4, 42, true);
    assert!(
        matches!(
            cap_err,
            Err(BridgeError::Native {
                code: chem_rdkit_bridge::StatusCode::InvalidArgument,
                ..
            })
        ),
        "expected InvalidArgument for >600-atom input, got {cap_err:?}"
    );

    // 4. Native ETKDGv3 + MMFF94s distinguishes cis vs trans 1,2-dimethylcyclohexane NOEs.
    let cis = generate_conformer_ensemble("C[C@H]1CCCC[C@H]1C", 12, 42).unwrap();
    let trans = generate_conformer_ensemble("C[C@H]1CCCC[C@@H]1C", 12, 42).unwrap();
    assert_eq!(cis.method, METHOD_ETKDGV3_MMFF94S);
    assert_eq!(trans.method, METHOD_ETKDGV3_MMFF94S);
    let h1_cis = methine_proton_of(&cis.conformers[0], 1);
    let h6_cis = methine_proton_of(&cis.conformers[0], 6);
    let h1_trans = methine_proton_of(&trans.conformers[0], 1);
    let h6_trans = methine_proton_of(&trans.conformers[0], 6);
    let cis_noes = compute_boltzmann_noe_distances(&cis, 5.0);
    let trans_noes = compute_boltzmann_noe_distances(&trans, 5.0);
    let find_pair = |noes: &[InterprotonNoeDistance], a: usize, b: usize| {
        let (lo, hi) = if a < b { (a, b) } else { (b, a) };
        noes.iter()
            .find(|n| n.atom_i == lo && n.atom_j == hi)
            .expect("vicinal methine H···H pair")
            .r_eff_angstrom
    };
    let r_cis = find_pair(&cis_noes, h1_cis, h6_cis);
    let r_trans = find_pair(&trans_noes, h1_trans, h6_trans);
    assert!(
        r_trans - r_cis > 0.25,
        "native MMFF94s cis ({r_cis:.3} Å) vs trans ({r_trans:.3} Å) methine NOE must differ"
    );
}

#[test]
fn pure_rust_rejects_non_ascii_smiles_without_panicking() {
    let cases = [
        "[é]",
        "[α]",
        "[−]",
        "[C@−]",
        "[13C@é]",
        "[C@THé]",
        "[C@ALé]",
        "CéC",
        "C[C@H](−)O",
        "🧪",
    ];
    for smiles in cases {
        let pure_res = generate_conformer_ensemble_pure_rust(smiles, 4, 42);
        assert!(
            matches!(pure_res, Err(BridgeError::InvalidInput(_))),
            "pure-Rust parser must reject non-ASCII {smiles:?} with InvalidInput, got {pure_res:?}"
        );
        let combined_res = generate_conformer_ensemble(smiles, 4, 42);
        assert!(
            combined_res.is_err(),
            "combined path must reject non-ASCII {smiles:?} cleanly, got {combined_res:?}"
        );
    }
}

#[test]
fn pure_rust_explicit_h_over_600_atoms_returns_error_not_truncation() {
    // 250 linear carbons => 250 C + 502 H = 752 atoms > 600 cap.
    // Must return Err(InvalidInput), never silently truncate hydrogens to 600 atoms.
    let over_cap = "C".repeat(250);
    let err = generate_conformer_ensemble_pure_rust(&over_cap, 2, 42);
    assert!(
        matches!(err, Err(BridgeError::InvalidInput(_))),
        "expected InvalidInput when explicit-H count exceeds 600, got {err:?}"
    );

    // 198 linear carbons => 198 C + 398 H = 596 atoms <= 600 cap (must succeed with all 596 atoms).
    let under_cap = "C".repeat(198);
    let ens = generate_conformer_ensemble_pure_rust(&under_cap, 1, 42).unwrap();
    assert_eq!(ens.conformers[0].atoms.len(), 596);
}

#[test]
fn pure_rust_quaternary_ammonium_enantiomers_preserve_tetrahedral_chirality() {
    // Quaternary ammonium bonded to an aromatic carbon: N is 4-coordinate so it must remain Sp3
    // (never conjugated Sp2) and preserve opposite signed tetrahedral parity for `@` vs `@@`.
    let ccw = generate_conformer_ensemble_pure_rust("c1ccccc1[N@+](C)(CC)CCC", 6, 42).unwrap();
    let cw = generate_conformer_ensemble_pure_rust("c1ccccc1[N@@+](C)(CC)CCC", 6, 42).unwrap();

    // Heavy-atom SMILES indices:
    //   0..=5: phenyl ring (atom 5 is ipso carbon bonded to N)
    //   6: [N@+] / [N@@+]
    //   7: methyl C
    //   8: ethyl alpha C (9 = beta)
    //   10: propyl alpha C (11, 12 = beta, gamma)
    for conf in &ccw.conformers {
        let v = signed_tet_volume(conf, 5, 7, 8, 10);
        assert!(
            v > 1.5,
            "c1ccccc1[N@+](C)(CC)CCC inverted or flattened: V = {v}"
        );
    }
    for conf in &cw.conformers {
        let v = signed_tet_volume(conf, 5, 7, 8, 10);
        assert!(
            v < -1.5,
            "c1ccccc1[N@@+](C)(CC)CCC inverted or flattened: V = {v}"
        );
    }
}

#[test]
fn leading_and_trailing_whitespace_consistent_between_native_and_fallback() {
    let padded = "  \tCCCC \n";
    let pure = generate_conformer_ensemble_pure_rust(padded, 6, 42).unwrap();
    assert!(pure.conformers.len() >= 2);
    let combined = generate_conformer_ensemble(padded, 6, 42).unwrap();
    assert!(combined.conformers.len() >= 2);
    let w_sum: f64 = combined.conformers.iter().map(|c| c.boltzmann_weight).sum();
    assert!((w_sum - 1.0).abs() < 1e-9, "weight sum = {w_sum}");
}

#[test]
fn pure_rust_chiral_fused_ring_does_not_leak_inverted_c0() {
    // trans-decalin bridgeheads: C1CCC[C@H]2CCCC[C@@H]12
    // Atom indices: 0(C1), 1(C), 2(C), 3(C), 4([C@H]2), 5(C), 6(C), 7(C), 8(C), 9([C@@H]12)
    // Atom 4 (`@`) SMILES neighbor order: [3, h4, 9 (ring-open 2), 5] -> V > 0
    // Atom 9 (`@@`) SMILES neighbor order: [8, h9, 0 (ring-close 1), 4 (ring-close 2)] -> V < 0
    for max_confs in [1usize, 8usize] {
        let ens =
            generate_conformer_ensemble_pure_rust("C1CCC[C@H]2CCCC[C@@H]12", max_confs, 42)
                .unwrap();
        assert!(!ens.conformers.is_empty());
        for conf in &ens.conformers {
            let h4 = methine_proton_of(conf, 4);
            let h9 = methine_proton_of(conf, 9);
            let v4 = signed_tet_volume(conf, 3, h4, 9, 5);
            let v9 = signed_tet_volume(conf, 8, h9, 0, 4);
            assert!(
                v4 > 0.5 && v9 < -0.5,
                "max_confs={max_confs}: bridgehead chirality leaked inverted candidate (v4={v4}, v9={v9})"
            );
        }
    }
}

#[test]
fn native_rdkit_seed_zero_and_high_bit_do_not_collapse_ensemble() {
    let Ok(rd) = chem_rdkit_bridge::bridge() else {
        assert!(
            std::env::var("BONDSMITH_REQUIRE_RDKIT").as_deref() != Ok("1"),
            "BONDSMITH_REQUIRE_RDKIT=1 but libchem_rdkit is unavailable"
        );
        return;
    };
    if !rd.has_etkdg_conformers() {
        assert!(
            std::env::var("BONDSMITH_REQUIRE_RDKIT").as_deref() != Ok("1"),
            "BONDSMITH_REQUIRE_RDKIT=1 but libchem_rdkit lacks chem_bridge_embed_conformers_json"
        );
        return;
    }

    for seed in [0u32, 0x8000_0000u32] {
        let json1 = rd
            .embed_conformers_etkdg("CCCC", 16, seed, true)
            .unwrap()
            .expect("native symbol available");
        let json2 = rd
            .embed_conformers_etkdg("CCCC", 16, seed, true)
            .unwrap()
            .expect("native symbol available");
        assert_eq!(json1, json2, "seed {seed:#x} must be deterministic");

        let ens = parse_native_conformer_json("CCCC", &json1).unwrap();
        assert!(
            ens.conformers.len() >= 2,
            "seed {seed:#x} collapsed native ETKDGv3 butane ensemble to {} conformer(s)",
            ens.conformers.len()
        );
        let dihs: Vec<f64> = ens
            .conformers
            .iter()
            .map(|c| measure_dihedral_deg(c, 0, 1, 2, 3).unwrap())
            .collect();
        assert!(
            dihs[0].abs() > 165.0,
            "seed {seed:#x}: lowest-energy butane must be anti, got {dihs:?}"
        );
        assert!(
            dihs.iter().any(|&d| (35.0..=90.0).contains(&d.abs())),
            "seed {seed:#x}: expected gauche conformer alongside anti, got {dihs:?}"
        );
    }

    // Native explicit-H > 600-atom rejection (250 carbons -> 752 atoms with H).
    let over_cap = "C".repeat(250);
    let err = rd.embed_conformers_etkdg(&over_cap, 2, 42, true);
    assert!(
        matches!(
            err,
            Err(BridgeError::Native {
                code: chem_rdkit_bridge::StatusCode::InvalidArgument,
                ..
            })
        ),
        "native bridge must reject explicit-H >600-atom input, got {err:?}"
    );
}

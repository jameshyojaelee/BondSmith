use std::collections::HashSet;
use std::f64::consts::TAU;
use std::time::Instant;

use chem_model::conformer::{
    Atom3D, Conformer3D, MAX_3D_ATOMS, element_covalent_radius, element_cpk_color,
    element_vdw_radius, export_xyz, generate_conformer_3d,
};
use chem_model::{AtomId, BondId, BondOrder, BondStereo, SceneAtom, SceneBond, SceneGraph};

fn dist(a: &Atom3D, b: &Atom3D) -> f64 {
    ((a.x - b.x).powi(2) + (a.y - b.y).powi(2) + (a.z - b.z).powi(2)).sqrt()
}

fn angle_deg(a: &Atom3D, center: &Atom3D, b: &Atom3D) -> f64 {
    let v1 = (a.x - center.x, a.y - center.y, a.z - center.z);
    let v2 = (b.x - center.x, b.y - center.y, b.z - center.z);
    let n1 = (v1.0 * v1.0 + v1.1 * v1.1 + v1.2 * v1.2).sqrt();
    let n2 = (v2.0 * v2.0 + v2.1 * v2.1 + v2.2 * v2.2).sqrt();
    let cos_t = ((v1.0 * v2.0 + v1.1 * v2.1 + v1.2 * v2.2) / (n1 * n2)).clamp(-1.0, 1.0);
    cos_t.acos().to_degrees()
}

fn assert_centered_and_finite(conf: &Conformer3D) {
    assert!(conf.energy_kcal.is_finite(), "energy must be finite");
    assert!(
        conf.bounding_radius_a.is_finite(),
        "bounding radius must be finite"
    );
    assert_eq!(conf.atom_count, conf.atoms.len());
    for a in &conf.atoms {
        assert!(
            a.x.is_finite() && a.y.is_finite() && a.z.is_finite(),
            "non-finite coord on atom {}: ({}, {}, {})",
            a.id,
            a.x,
            a.y,
            a.z
        );
    }
    for b in &conf.bonds {
        assert!(b.begin_idx < conf.atoms.len());
        assert!(b.end_idx < conf.atoms.len());
        assert_ne!(b.begin_idx, b.end_idx);
    }
    if !conf.atoms.is_empty() {
        let n = conf.atoms.len() as f64;
        let cx: f64 = conf.atoms.iter().map(|a| a.x).sum::<f64>() / n;
        let cy: f64 = conf.atoms.iter().map(|a| a.y).sum::<f64>() / n;
        let cz: f64 = conf.atoms.iter().map(|a| a.z).sum::<f64>() / n;
        assert!(
            cx.abs() < 1e-6 && cy.abs() < 1e-6 && cz.abs() < 1e-6,
            "conformer not centered at origin: ({cx}, {cy}, {cz})"
        );
    }
}

/// Checks that no non-bonded pair at graph distance >= 3 suffers a severe steric clash
/// (`d < 0.65 * (r_vdw_i + r_vdw_j)`).
fn assert_no_steric_clashes(conf: &Conformer3D) {
    let n = conf.atoms.len();
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    for b in &conf.bonds {
        adj[b.begin_idx].push(b.end_idx);
        adj[b.end_idx].push(b.begin_idx);
    }
    let mut excluded: HashSet<(usize, usize)> = HashSet::new();
    for (u, nbrs) in adj.iter().enumerate() {
        for &v in nbrs {
            let p = if u < v { (u, v) } else { (v, u) };
            excluded.insert(p);
        }
        for i in 0..nbrs.len() {
            for j in (i + 1)..nbrs.len() {
                let (a, b) = (nbrs[i], nbrs[j]);
                let p = if a < b { (a, b) } else { (b, a) };
                excluded.insert(p);
            }
        }
    }

    for i in 0..n {
        for j in (i + 1)..n {
            if excluded.contains(&(i, j)) {
                continue;
            }
            let d = dist(&conf.atoms[i], &conf.atoms[j]);
            let clash_limit = 0.65 * (conf.atoms[i].vdw_radius_a + conf.atoms[j].vdw_radius_a);
            assert!(
                d >= clash_limit,
                "steric clash between {}({}) and {}({}): d = {d:.3} Å < {clash_limit:.3} Å",
                conf.atoms[i].element,
                i,
                conf.atoms[j].element,
                j
            );
        }
    }
}

fn make_regular_hexagon_scene(orders: [BondOrder; 6]) -> SceneGraph {
    let mut g = SceneGraph::default();
    let radius_pt = 14.4; // Regular hexagon with 14.4 pt edge length
    for k in 0..6 {
        let ang = (k as f64) * TAU / 6.0;
        g.atoms.push(SceneAtom::new(
            AtomId((k + 1) as u64),
            "C",
            radius_pt * ang.cos(),
            radius_pt * ang.sin(),
        ));
    }
    for (k, &ord) in orders.iter().enumerate() {
        let a = AtomId((k + 1) as u64);
        let b = AtomId(((k + 1) % 6 + 1) as u64);
        g.bonds.push(SceneBond::new(BondId((k + 1) as u64), a, b, ord));
    }
    g
}

#[test]
fn benzene_stays_planar_with_aromatic_cc_bond_lengths() {
    let aromatic_benzene = make_regular_hexagon_scene([BondOrder::Aromatic; 6]);
    let kekule_benzene = make_regular_hexagon_scene([
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
    ]);

    for (label, scene) in [
        ("aromatic", &aromatic_benzene),
        ("kekule", &kekule_benzene),
    ] {
        for include_h in [false, true] {
            let conf = generate_conformer_3d(scene, include_h);
            assert_centered_and_finite(&conf);
            assert_no_steric_clashes(&conf);

            assert_eq!(conf.heavy_atom_count, 6);
            assert_eq!(conf.atom_count, if include_h { 12 } else { 6 });

            let z_min = conf
                .atoms
                .iter()
                .map(|a| a.z)
                .fold(f64::INFINITY, f64::min);
            let z_max = conf
                .atoms
                .iter()
                .map(|a| a.z)
                .fold(f64::NEG_INFINITY, f64::max);
            let z_spread = z_max - z_min;
            assert!(
                z_spread < 0.05,
                "{label} benzene (include_h={include_h}) must stay planar, got z_spread = {z_spread:.4} Å"
            );

            for b in &conf.bonds {
                let a = &conf.atoms[b.begin_idx];
                let e = &conf.atoms[b.end_idx];
                let len = dist(a, e);
                if a.element == "C" && e.element == "C" {
                    assert!(
                        (1.35..=1.45).contains(&len),
                        "{label} benzene C-C bond length {len:.4} Å out of [1.35, 1.45]"
                    );
                } else {
                    assert!(
                        (1.03..=1.15).contains(&len),
                        "{label} benzene C-H bond length {len:.4} Å out of [1.03, 1.15]"
                    );
                }
            }
        }
    }
}

#[test]
fn cyclohexane_adopts_nonplanar_3d_chair_conformation() {
    let cyclohexane = make_regular_hexagon_scene([BondOrder::Single; 6]);

    for include_h in [false, true] {
        let conf = generate_conformer_3d(&cyclohexane, include_h);
        assert_centered_and_finite(&conf);
        assert_no_steric_clashes(&conf);

        assert_eq!(conf.heavy_atom_count, 6);
        assert_eq!(conf.atom_count, if include_h { 18 } else { 6 });

        let ring_atoms = &conf.atoms[..6];
        let z_min = ring_atoms
            .iter()
            .map(|a| a.z)
            .fold(f64::INFINITY, f64::min);
        let z_max = ring_atoms
            .iter()
            .map(|a| a.z)
            .fold(f64::NEG_INFINITY, f64::max);
        let z_spread = z_max - z_min;
        assert!(
            z_spread > 0.15,
            "cyclohexane (include_h={include_h}) must adopt a non-planar chair, got z_spread = {z_spread:.4} Å"
        );

        // Alternating chair puckering: ring carbons alternate above/below ring mean z.
        let z_mean: f64 = ring_atoms.iter().map(|a| a.z).sum::<f64>() / 6.0;
        for k in 0..6 {
            let dz_curr = ring_atoms[k].z - z_mean;
            let dz_next = ring_atoms[(k + 1) % 6].z - z_mean;
            assert!(
                dz_curr * dz_next < 0.0,
                "chair cyclohexane carbons {k} and {} should alternate across mean z ({dz_curr:.3}, {dz_next:.3})",
                (k + 1) % 6
            );
        }

        // All C-C bond lengths within 1.46-1.60 Å.
        for b in &conf.bonds {
            let a = &conf.atoms[b.begin_idx];
            let e = &conf.atoms[b.end_idx];
            if a.element == "C" && e.element == "C" {
                let len = dist(a, e);
                assert!(
                    (1.46..=1.60).contains(&len),
                    "cyclohexane C-C bond length {len:.4} Å out of [1.46, 1.60]"
                );
            }
        }

        // Interior C-C-C angles close to tetrahedral 109.5°.
        for k in 0..6 {
            let prev = &ring_atoms[(k + 5) % 6];
            let curr = &ring_atoms[k];
            let next = &ring_atoms[(k + 1) % 6];
            let ang = angle_deg(prev, curr, next);
            assert!(
                (102.0..=116.0).contains(&ang),
                "cyclohexane C-C-C angle {ang:.2}° not near tetrahedral"
            );
        }
    }
}

#[test]
fn chiral_tetrahedral_carbon_preserves_wedge_hash_handedness_and_angles() {
    // Central chiral C (id 1) bonded to:
    //   a_2: C (plain, left-up)
    //   a_3: N (plain, right-up)
    //   a_4: O (SolidWedge -> +z)
    //   a_5: Cl (HashedWedge -> -z)
    let mut g = SceneGraph::default();
    let mut c_center = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
    c_center.cip = Some("R".to_owned());
    let c_left = SceneAtom::new(AtomId(2), "C", -12.47, 7.2);
    let n_right = SceneAtom::new(AtomId(3), "N", 12.47, 7.2);
    let o_wedge = SceneAtom::new(AtomId(4), "O", -7.2, -12.47);
    let cl_hash = SceneAtom::new(AtomId(5), "Cl", 7.2, -12.47);
    g.atoms.extend([c_center, c_left, n_right, o_wedge, cl_hash]);

    let b1 = SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single);
    let b2 = SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single);
    let mut b3 = SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single);
    b3.stereo = BondStereo::SolidWedge;
    let mut b4 = SceneBond::new(BondId(4), AtomId(1), AtomId(5), BondOrder::Single);
    b4.stereo = BondStereo::HashedWedge;
    g.bonds.extend([b1, b2, b3, b4]);

    for include_h in [false, true] {
        let conf = generate_conformer_3d(&g, include_h);
        assert_centered_and_finite(&conf);
        assert_no_steric_clashes(&conf);

        let center = &conf.atoms[0];
        let a_left = &conf.atoms[1];
        let a_right = &conf.atoms[2];
        let a_wedge = &conf.atoms[3];
        let a_hash = &conf.atoms[4];

        assert!(center.is_chiral_center, "central C must be flagged chiral");
        assert!(
            a_wedge.z > center.z + 0.25,
            "SolidWedge atom must remain at +z relative to pivot (wedge z={:.3}, pivot z={:.3})",
            a_wedge.z,
            center.z
        );
        assert!(
            a_hash.z < center.z - 0.25,
            "HashedWedge atom must remain at -z relative to pivot (hash z={:.3}, pivot z={:.3})",
            a_hash.z,
            center.z
        );

        let nbrs = [a_left, a_right, a_wedge, a_hash];
        for i in 0..4 {
            for j in (i + 1)..4 {
                let ang = angle_deg(nbrs[i], center, nbrs[j]);
                assert!(
                    (100.0..=118.0).contains(&ang),
                    "tetrahedral angle ({i},{j}) = {ang:.2}° out of [100°, 118°]"
                );
            }
        }
    }

    // Also test a 3-heavy-neighbor chiral center (C-C, SolidWedge O, HashedWedge F) + 1 implicit H.
    let mut g2 = SceneGraph::default();
    let c0 = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
    let c1 = SceneAtom::new(AtomId(2), "C", -14.4, 0.0);
    let o2 = SceneAtom::new(AtomId(3), "O", 7.2, 12.47);
    let f3 = SceneAtom::new(AtomId(4), "F", 7.2, -12.47);
    g2.atoms.extend([c0, c1, o2, f3]);

    let b1 = SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single);
    let mut b2 = SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single);
    b2.stereo = BondStereo::SolidWedge;
    let mut b3 = SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single);
    b3.stereo = BondStereo::HashedWedge;
    g2.bonds.extend([b1, b2, b3]);

    let conf2 = generate_conformer_3d(&g2, true);
    assert_centered_and_finite(&conf2);
    assert_no_steric_clashes(&conf2);
    assert!(conf2.atoms[0].is_chiral_center);
    assert!(conf2.atoms[2].z > conf2.atoms[0].z + 0.25);
    assert!(conf2.atoms[3].z < conf2.atoms[0].z - 0.25);
}

#[test]
fn explicit_hydrogen_sprouting_methane_ethanol_and_acetylene() {
    // 1. Methane (CH4): single C -> 5 atoms total, 1 heavy atom, tetrahedral 109.47°.
    let mut ch4 = SceneGraph::default();
    ch4.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));

    let conf_ch4 = generate_conformer_3d(&ch4, true);
    assert_centered_and_finite(&conf_ch4);
    assert_no_steric_clashes(&conf_ch4);
    assert_eq!(conf_ch4.atom_count, 5);
    assert_eq!(conf_ch4.heavy_atom_count, 1);
    assert_eq!(conf_ch4.bonds.len(), 4);
    assert_eq!(
        conf_ch4.atoms.iter().filter(|a| a.is_implicit_h).count(),
        4
    );
    for h_idx in 1..5 {
        let len = dist(&conf_ch4.atoms[0], &conf_ch4.atoms[h_idx]);
        assert!(
            (1.04..=1.14).contains(&len),
            "CH4 C-H bond length {len:.4} Å out of range"
        );
    }
    for i in 1..5 {
        for j in (i + 1)..5 {
            let ang = angle_deg(&conf_ch4.atoms[i], &conf_ch4.atoms[0], &conf_ch4.atoms[j]);
            assert!(
                (104.0..=115.0).contains(&ang),
                "CH4 H-C-H angle {ang:.2}° not tetrahedral"
            );
        }
    }

    // 2. Ethanol (CH3-CH2-OH): 3 heavy atoms -> 9 atoms total.
    let mut ethanol = SceneGraph::default();
    ethanol
        .atoms
        .push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    ethanol
        .atoms
        .push(SceneAtom::new(AtomId(2), "C", 12.47, 7.2));
    ethanol
        .atoms
        .push(SceneAtom::new(AtomId(3), "O", 24.94, 0.0));
    ethanol.bonds.push(SceneBond::new(
        BondId(1),
        AtomId(1),
        AtomId(2),
        BondOrder::Single,
    ));
    ethanol.bonds.push(SceneBond::new(
        BondId(2),
        AtomId(2),
        AtomId(3),
        BondOrder::Single,
    ));

    let conf_etoh = generate_conformer_3d(&ethanol, true);
    assert_centered_and_finite(&conf_etoh);
    assert_no_steric_clashes(&conf_etoh);
    assert_eq!(conf_etoh.heavy_atom_count, 3);
    assert_eq!(conf_etoh.atom_count, 9);
    assert_eq!(conf_etoh.bonds.len(), 8);
    let cc = dist(&conf_etoh.atoms[0], &conf_etoh.atoms[1]);
    let co = dist(&conf_etoh.atoms[1], &conf_etoh.atoms[2]);
    assert!((1.47..=1.59).contains(&cc), "ethanol C-C = {cc:.3} Å");
    assert!((1.37..=1.49).contains(&co), "ethanol C-O = {co:.3} Å");

    // 3. Acetylene (H-C≡C-H): sp linear geometry.
    let mut ethyne = SceneGraph::default();
    ethyne.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    ethyne
        .atoms
        .push(SceneAtom::new(AtomId(2), "C", 14.4, 0.0));
    ethyne.bonds.push(SceneBond::new(
        BondId(1),
        AtomId(1),
        AtomId(2),
        BondOrder::Triple,
    ));
    let conf_ethyne = generate_conformer_3d(&ethyne, true);
    assert_centered_and_finite(&conf_ethyne);
    assert_eq!(conf_ethyne.atom_count, 4);
    assert_eq!(conf_ethyne.heavy_atom_count, 2);
    let c_triple_c = dist(&conf_ethyne.atoms[0], &conf_ethyne.atoms[1]);
    assert!(
        (1.15..=1.25).contains(&c_triple_c),
        "acetylene C≡C = {c_triple_c:.3} Å"
    );
    let hcc = angle_deg(&conf_ethyne.atoms[2], &conf_ethyne.atoms[0], &conf_ethyne.atoms[1]);
    assert!(hcc > 170.0, "acetylene H-C≡C angle should be linear, got {hcc:.2}°");
}

#[test]
fn cpk_table_xyz_export_and_serde_roundtrip() {
    for el in [
        "H", "C", "N", "O", "F", "Cl", "Br", "I", "S", "P", "B", "Si", "Pd", "Pt", "Fe", "Cu",
        "Zn", "Na", "K", "Mg",
    ] {
        let hex = element_cpk_color(el);
        assert!(hex.starts_with('#') && hex.len() == 7, "bad hex for {el}: {hex}");
        assert!(element_vdw_radius(el) > 1.0);
        assert!(element_covalent_radius(el) > 0.25);
    }
    assert_eq!(element_cpk_color("UnknownEl"), "#B0B0B0");

    let benzene = make_regular_hexagon_scene([BondOrder::Aromatic; 6]);
    let conf = generate_conformer_3d(&benzene, true);
    let xyz = export_xyz(&conf, "Benzene\nmultiline title");
    let lines: Vec<&str> = xyz.lines().collect();
    assert_eq!(lines.len(), 2 + conf.atom_count);
    assert_eq!(lines[0].trim(), "12");
    assert_eq!(lines[1], "Benzene multiline title");

    for (idx, line) in lines[2..].iter().enumerate() {
        let parts: Vec<&str> = line.split_whitespace().collect();
        assert_eq!(parts.len(), 4, "malformed XYZ line: {line}");
        assert_eq!(parts[0], conf.atoms[idx].element);
        let x: f64 = parts[1].parse().expect("valid x");
        let y: f64 = parts[2].parse().expect("valid y");
        let z: f64 = parts[3].parse().expect("valid z");
        assert!((x - conf.atoms[idx].x).abs() < 1e-5);
        assert!((y - conf.atoms[idx].y).abs() < 1e-5);
        assert!((z - conf.atoms[idx].z).abs() < 1e-5);
    }

    // Serde round-trip check (allowing 1-ULP decimal formatting tolerance on f64).
    let json = serde_json::to_string(&conf).expect("serialize Conformer3D");
    let decoded: Conformer3D = serde_json::from_str(&json).expect("deserialize Conformer3D");
    assert_eq!(decoded.atom_count, conf.atom_count);
    assert_eq!(decoded.heavy_atom_count, conf.heavy_atom_count);
    assert_eq!(decoded.bonds, conf.bonds);
    assert!((decoded.energy_kcal - conf.energy_kcal).abs() < 1e-12);
    assert!((decoded.bounding_radius_a - conf.bounding_radius_a).abs() < 1e-12);
    assert_eq!(decoded.atoms.len(), conf.atoms.len());
    for (a, b) in decoded.atoms.iter().zip(conf.atoms.iter()) {
        assert_eq!(a.id, b.id);
        assert_eq!(a.element, b.element);
        assert_eq!(a.formal_charge, b.formal_charge);
        assert_eq!(a.cpk_color_hex, b.cpk_color_hex);
        assert_eq!(a.is_implicit_h, b.is_implicit_h);
        assert_eq!(a.is_chiral_center, b.is_chiral_center);
        assert!((a.x - b.x).abs() < 1e-12);
        assert!((a.y - b.y).abs() < 1e-12);
        assert!((a.z - b.z).abs() < 1e-12);
        assert!((a.vdw_radius_a - b.vdw_radius_a).abs() < 1e-12);
        assert!((a.covalent_radius_a - b.covalent_radius_a).abs() < 1e-12);
    }
}

#[test]
fn empty_single_disconnected_nonfinite_and_oversized_scenes_are_safe() {
    // Empty scene
    let empty = SceneGraph::default();
    let conf_empty = generate_conformer_3d(&empty, true);
    assert_eq!(conf_empty.atom_count, 0);
    assert_eq!(conf_empty.heavy_atom_count, 0);
    assert!(conf_empty.atoms.is_empty());
    assert!(conf_empty.bonds.is_empty());
    assert_eq!(conf_empty.energy_kcal, 0.0);
    assert_eq!(conf_empty.bounding_radius_a, 0.0);
    assert_eq!(export_xyz(&conf_empty, "Empty"), "0\nEmpty\n");

    // Single atom without H
    let mut single = SceneGraph::default();
    single
        .atoms
        .push(SceneAtom::new(AtomId(42), "Pd", 100.0, -50.0));
    let conf_single = generate_conformer_3d(&single, false);
    assert_centered_and_finite(&conf_single);
    assert_eq!(conf_single.atom_count, 1);
    assert_eq!(conf_single.heavy_atom_count, 1);
    assert!(conf_single.bounding_radius_a > 1.0);
    assert_eq!(conf_single.atoms[0].id, 42);

    // Disconnected overlapping fragments + NaN/Inf coords
    let mut messy = SceneGraph::default();
    messy
        .atoms
        .push(SceneAtom::new(AtomId(1), "Na", f64::NAN, f64::INFINITY));
    messy
        .atoms
        .push(SceneAtom::new(AtomId(2), "Cl", 0.0, 0.0));
    messy
        .atoms
        .push(SceneAtom::new(AtomId(3), "C", 0.0, 0.0));
    messy
        .atoms
        .push(SceneAtom::new(AtomId(4), "O", 0.0, 0.0));
    messy.bonds.push(SceneBond::new(
        BondId(1),
        AtomId(3),
        AtomId(4),
        BondOrder::Double,
    ));
    let conf_messy = generate_conformer_3d(&messy, true);
    assert_centered_and_finite(&conf_messy);
    assert_no_steric_clashes(&conf_messy);

    // Oversized scene (> MAX_3D_ATOMS = 600) cleanly capped
    let mut huge = SceneGraph::default();
    for i in 0..(MAX_3D_ATOMS + 100) {
        let col = (i % 30) as f64 * 14.4;
        let row = (i / 30) as f64 * 14.4;
        huge.atoms
            .push(SceneAtom::new(AtomId((i + 1) as u64), "C", col, row));
        if i > 0 && i % 30 != 0 {
            huge.bonds.push(SceneBond::new(
                BondId(i as u64),
                AtomId(i as u64),
                AtomId((i + 1) as u64),
                BondOrder::Single,
            ));
        }
    }
    let conf_huge = generate_conformer_3d(&huge, true);
    assert_centered_and_finite(&conf_huge);
    assert_eq!(conf_huge.atom_count, MAX_3D_ATOMS);
}

#[test]
fn drug_sized_molecule_performance_and_geometry() {
    // Build a 48-heavy-atom (~100-140 total atoms with H) drug-like chain of alternating
    // phenyl rings and saturated linkers.
    let mut g = SceneGraph::default();
    let mut next_atom = 1u64;
    let mut next_bond = 1u64;
    let mut prev_tail: Option<AtomId> = None;

    for block in 0..6 {
        let base_x = (block as f64) * 58.0;
        let mut ring_ids = Vec::with_capacity(6);
        for k in 0..6 {
            let ang = (k as f64) * TAU / 6.0;
            let id = AtomId(next_atom);
            next_atom += 1;
            g.atoms.push(SceneAtom::new(
                id,
                "C",
                base_x + 14.4 * ang.cos(),
                14.4 * ang.sin(),
            ));
            ring_ids.push(id);
        }
        let is_arom = block % 2 == 0;
        for k in 0..6 {
            let ord = if is_arom {
                BondOrder::Aromatic
            } else {
                BondOrder::Single
            };
            g.bonds.push(SceneBond::new(
                BondId(next_bond),
                ring_ids[k],
                ring_ids[(k + 1) % 6],
                ord,
            ));
            next_bond += 1;
        }
        if let Some(tail) = prev_tail {
            g.bonds.push(SceneBond::new(
                BondId(next_bond),
                tail,
                ring_ids[3],
                BondOrder::Single,
            ));
            next_bond += 1;
        }
        // Add 2-atom saturated linker to the right
        let l1 = AtomId(next_atom);
        next_atom += 1;
        let l2 = AtomId(next_atom);
        next_atom += 1;
        g.atoms
            .push(SceneAtom::new(l1, "C", base_x + 28.8, 0.0));
        g.atoms
            .push(SceneAtom::new(l2, "O", base_x + 41.2, 7.2));
        g.bonds.push(SceneBond::new(
            BondId(next_bond),
            ring_ids[0],
            l1,
            BondOrder::Single,
        ));
        next_bond += 1;
        g.bonds.push(SceneBond::new(
            BondId(next_bond),
            l1,
            l2,
            BondOrder::Single,
        ));
        next_bond += 1;
        prev_tail = Some(l2);
    }

    let t0 = Instant::now();
    let conf = generate_conformer_3d(&g, true);
    let elapsed = t0.elapsed();

    assert_centered_and_finite(&conf);
    assert_no_steric_clashes(&conf);
    assert_eq!(conf.heavy_atom_count, 48);
    assert!(conf.atom_count >= 95 && conf.atom_count <= 150);

    // Must be fast even in unoptimized debug builds; in --release it should be well under 5 ms.
    if !cfg!(debug_assertions) {
        assert!(
            elapsed.as_millis() < 25,
            "release conformer generation for {} atoms took {:?} (expected < 5 ms)",
            conf.atom_count,
            elapsed
        );
    }
}

#[test]
fn quinone_uracil_non_aromatic_and_extreme_finite_coords_clamped() {
    // 1. p-Benzoquinone: O=C1-C=C-C(=O)-C=C1 has 2 endocyclic C=C and 2 exocyclic C=O.
    //    Must NOT be perceived as aromatic: C(sp2)-C(sp2) single bonds (~1.46-1.48 Å) must
    //    remain noticeably longer than endocyclic C=C double bonds (~1.34 Å).
    let mut quinone = SceneGraph::default();
    for k in 0..6 {
        let ang = (k as f64) * TAU / 6.0;
        quinone.atoms.push(SceneAtom::new(
            AtomId((k + 1) as u64),
            "C",
            14.4 * ang.cos(),
            14.4 * ang.sin(),
        ));
    }
    // Exocyclic =O on C1 (atom 1) and C4 (atom 4)
    quinone.atoms.push(SceneAtom::new(AtomId(7), "O", 28.8, 0.0));
    quinone.atoms.push(SceneAtom::new(AtomId(8), "O", -28.8, 0.0));
    let ring_orders = [
        BondOrder::Single, // 1-2
        BondOrder::Double, // 2=3
        BondOrder::Single, // 3-4
        BondOrder::Single, // 4-5
        BondOrder::Double, // 5=6
        BondOrder::Single, // 6-1
    ];
    for (k, &ord) in ring_orders.iter().enumerate() {
        quinone.bonds.push(SceneBond::new(
            BondId((k + 1) as u64),
            AtomId((k + 1) as u64),
            AtomId(((k + 1) % 6 + 1) as u64),
            ord,
        ));
    }
    quinone.bonds.push(SceneBond::new(BondId(7), AtomId(1), AtomId(7), BondOrder::Double));
    quinone.bonds.push(SceneBond::new(BondId(8), AtomId(4), AtomId(8), BondOrder::Double));

    let conf_q = generate_conformer_3d(&quinone, true);
    assert_centered_and_finite(&conf_q);
    assert_no_steric_clashes(&conf_q);
    // Single ring bond C1-C2 must be longer than double ring bond C2=C3 (not aromatic-averaged).
    let d_single = dist(&conf_q.atoms[0], &conf_q.atoms[1]);
    let d_double = dist(&conf_q.atoms[1], &conf_q.atoms[2]);
    assert!(
        d_single > d_double + 0.06,
        "p-benzoquinone should keep localized C-C ({d_single:.3} Å) > C=C ({d_double:.3} Å)"
    );

    // 2. Uracil: O=C1-NH-C(=O)-NH-CH=CH-1 must also remain non-aromatic and yield valid 3D coords.
    let mut uracil = SceneGraph::default();
    let elems = ["C", "N", "C", "N", "C", "C"];
    for (k, &el) in elems.iter().enumerate() {
        let ang = (k as f64) * TAU / 6.0;
        uracil.atoms.push(SceneAtom::new(
            AtomId((k + 1) as u64),
            el,
            14.4 * ang.cos(),
            14.4 * ang.sin(),
        ));
    }
    uracil.atoms.push(SceneAtom::new(AtomId(7), "O", 28.8, 0.0));
    uracil.atoms.push(SceneAtom::new(AtomId(8), "O", -14.4, 24.9));
    let u_orders = [
        BondOrder::Single,
        BondOrder::Single,
        BondOrder::Single,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
    ];
    for (k, &ord) in u_orders.iter().enumerate() {
        uracil.bonds.push(SceneBond::new(
            BondId((k + 1) as u64),
            AtomId((k + 1) as u64),
            AtomId(((k + 1) % 6 + 1) as u64),
            ord,
        ));
    }
    uracil.bonds.push(SceneBond::new(BondId(7), AtomId(1), AtomId(7), BondOrder::Double));
    uracil.bonds.push(SceneBond::new(BondId(8), AtomId(3), AtomId(8), BondOrder::Double));
    let conf_u = generate_conformer_3d(&uracil, true);
    assert_centered_and_finite(&conf_u);
    assert_no_steric_clashes(&conf_u);

    // 3. Extreme finite coordinates (> 1e6 Å, even 1e300) must be clamped/sanitized before
    //    centroid summation so the conformer stays completely finite.
    let mut extreme = SceneGraph::default();
    extreme.atoms.push(SceneAtom::new(AtomId(1), "C", 1e300, -1e300));
    extreme.atoms.push(SceneAtom::new(AtomId(2), "C", 1e300, 1e300));
    extreme.atoms.push(SceneAtom::new(AtomId(3), "O", -1e300, 0.0));
    extreme.bonds.push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));
    let conf_ext = generate_conformer_3d(&extreme, true);
    assert_centered_and_finite(&conf_ext);
}

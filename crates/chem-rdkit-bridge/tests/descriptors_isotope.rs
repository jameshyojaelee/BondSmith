//! Comprehensive tests for pure-Rust medicinal chemistry descriptors (`descriptors.rs`)
//! and IUPAC high-resolution isotope pattern simulation (`isotope.rs`).
//!
//! Pure-Rust graph tests run unconditionally without requiring `libchem_rdkit`.
//! End-to-end SMILES tests run via `chem_rdkit_bridge::bridge()`, matching the
//! `BONDSMITH_REQUIRE_RDKIT=1` contract of `bridge_integration.rs`.

use chem_rdkit_bridge::descriptors::{
    DescriptorAtom, DescriptorGraph, PkaKind, compute_descriptors, compute_descriptors_from_graph,
};
use chem_rdkit_bridge::isotope::{IsotopeAdduct, IsotopePattern, simulate_isotope_pattern};
use chem_rdkit_bridge::{BondKind, Composition, ELECTRON_MASS_U, RdkitBridge, mass};

fn rd() -> Option<&'static RdkitBridge> {
    match chem_rdkit_bridge::bridge() {
        Ok(b) => Some(b),
        Err(e) => {
            if std::env::var("BONDSMITH_REQUIRE_RDKIT").as_deref() == Ok("1") {
                panic!("BONDSMITH_REQUIRE_RDKIT=1 but libchem_rdkit is unavailable: {e}");
            }
            eprintln!("SKIPPED (libchem_rdkit unavailable): {e}");
            None
        }
    }
}

fn comp(entries: &[(u8, u16, u32)]) -> Composition {
    let mut c = Composition::new();
    for &(z, iso, n) in entries {
        c.add(z, iso, n);
    }
    c
}

fn peak_at_shift(pat: &IsotopePattern, shift: i32) -> &chem_rdkit_bridge::isotope::IsotopePeak {
    pat.peaks
        .iter()
        .find(|p| p.nominal_shift == shift)
        .unwrap_or_else(|| panic!("no peak at nominal_shift={shift} in {:?}", pat.peaks))
}

// ============================================================================
// Pure-Rust DescriptorGraph builders (zero RDKit dependency)
// ============================================================================

/// Builds Aspirin (`CC(=O)Oc1ccccc1C(=O)O`) as a pure-Rust `DescriptorGraph`.
fn graph_aspirin() -> DescriptorGraph {
    let mut g = DescriptorGraph::new();
    // Benzene ring: 0..6
    let c0 = g.add_atom(DescriptorAtom::new(6, 0, true)); // attached to -O-Ac
    let c1 = g.add_atom(DescriptorAtom::new(6, 0, true)); // attached to -COOH
    let c2 = g.add_atom(DescriptorAtom::new(6, 1, true));
    let c3 = g.add_atom(DescriptorAtom::new(6, 1, true));
    let c4 = g.add_atom(DescriptorAtom::new(6, 1, true));
    let c5 = g.add_atom(DescriptorAtom::new(6, 1, true));
    g.add_bond(c0, c1, BondKind::Double, true);
    g.add_bond(c1, c2, BondKind::Single, true);
    g.add_bond(c2, c3, BondKind::Double, true);
    g.add_bond(c3, c4, BondKind::Single, true);
    g.add_bond(c4, c5, BondKind::Double, true);
    g.add_bond(c5, c0, BondKind::Single, true);
    // Ester -O-C(=O)-CH3
    let o_est = g.add_atom(DescriptorAtom::new(8, 0, false));
    let c_est = g.add_atom(DescriptorAtom::new(6, 0, false));
    let o_est_co = g.add_atom(DescriptorAtom::new(8, 0, false));
    let c_me = g.add_atom(DescriptorAtom::new(6, 3, false));
    g.add_bond(c0, o_est, BondKind::Single, false);
    g.add_bond(o_est, c_est, BondKind::Single, false);
    g.add_bond(c_est, o_est_co, BondKind::Double, false);
    g.add_bond(c_est, c_me, BondKind::Single, false);
    // Carboxylic acid -C(=O)-OH
    let c_acid = g.add_atom(DescriptorAtom::new(6, 0, false));
    let o_acid_co = g.add_atom(DescriptorAtom::new(8, 0, false));
    let o_acid_oh = g.add_atom(DescriptorAtom::new(8, 1, false));
    g.add_bond(c1, c_acid, BondKind::Single, false);
    g.add_bond(c_acid, o_acid_co, BondKind::Double, false);
    g.add_bond(c_acid, o_acid_oh, BondKind::Single, false);
    g
}

/// Builds Benzene (`c1ccccc1`) as a pure-Rust `DescriptorGraph`.
fn graph_benzene() -> DescriptorGraph {
    let mut g = DescriptorGraph::new();
    let cs: Vec<usize> = (0..6)
        .map(|_| g.add_atom(DescriptorAtom::new(6, 1, true)))
        .collect();
    for i in 0..6 {
        let kind = if i % 2 == 0 {
            BondKind::Double
        } else {
            BondKind::Single
        };
        g.add_bond(cs[i], cs[(i + 1) % 6], kind, true);
    }
    g
}

/// Builds Ethanol (`CCO`) as a pure-Rust `DescriptorGraph`.
fn graph_ethanol() -> DescriptorGraph {
    let mut g = DescriptorGraph::new();
    let c1 = g.add_atom(DescriptorAtom::new(6, 3, false));
    let c2 = g.add_atom(DescriptorAtom::new(6, 2, false));
    let o = g.add_atom(DescriptorAtom::new(8, 1, false));
    g.add_bond(c1, c2, BondKind::Single, false);
    g.add_bond(c2, o, BondKind::Single, false);
    g
}

/// Builds Acrolein (`C=CC=O`) as a pure-Rust `DescriptorGraph`.
fn graph_acrolein() -> DescriptorGraph {
    let mut g = DescriptorGraph::new();
    let c1 = g.add_atom(DescriptorAtom::new(6, 2, false));
    let c2 = g.add_atom(DescriptorAtom::new(6, 1, false));
    let c3 = g.add_atom(DescriptorAtom::new(6, 1, false));
    let o = g.add_atom(DescriptorAtom::new(8, 0, false));
    g.add_bond(c1, c2, BondKind::Double, false);
    g.add_bond(c2, c3, BondKind::Single, false);
    g.add_bond(c3, o, BondKind::Double, false);
    g
}

// ============================================================================
// Pure-Rust Descriptor Tests (always run, no RDKit required)
// ============================================================================

#[test]
fn pure_rust_aspirin_benzene_ethanol_acrolein() {
    // Aspirin
    let asp = compute_descriptors_from_graph(&graph_aspirin());
    assert!((asp.molecular_weight - 180.159).abs() < 0.05);
    assert!((asp.exact_mass - 180.042_259).abs() < 1e-4);
    assert!(
        (asp.tpsa - 63.60).abs() < 0.05,
        "aspirin TPSA = {}",
        asp.tpsa
    );
    assert!(
        (1.2..=1.4).contains(&asp.clogp),
        "aspirin cLogP = {}",
        asp.clogp
    );
    assert_eq!(asp.hbd, 1);
    assert_eq!(asp.hba, 4);
    assert_eq!(asp.rotatable_bonds, 3);
    assert_eq!(asp.heavy_atom_count, 13);
    assert_eq!(asp.ring_count, 1);
    assert_eq!(asp.aromatic_ring_count, 1);
    assert!((asp.fsp3 - 1.0 / 9.0).abs() < 1e-6);
    assert!((42.0..=48.0).contains(&asp.molar_refractivity));
    assert_eq!(asp.lipinski_violations, 0);
    assert!(asp.lipinski_pass);
    assert!(asp.veber_pass);
    assert!((0.50..=0.85).contains(&asp.qed), "aspirin QED = {}", asp.qed);
    assert!(
        asp.structural_alerts.is_empty(),
        "aspirin alerts = {:?}",
        asp.structural_alerts
    );
    let acid = asp
        .pka_estimates
        .iter()
        .find(|p| p.group_name == "carboxylic acid")
        .expect("aspirin should detect carboxylic acid pKa");
    assert_eq!(acid.kind, PkaKind::Acidic);
    assert!(
        (3.0..=3.8).contains(&acid.pka),
        "aspirin pKa = {}",
        acid.pka
    );

    // Benzene
    let benz = compute_descriptors_from_graph(&graph_benzene());
    assert!((benz.tpsa - 0.0).abs() < 1e-9);
    assert!(
        (1.7..=2.1).contains(&benz.clogp),
        "benzene cLogP = {}",
        benz.clogp
    );
    assert!((benz.molar_refractivity - 26.44).abs() < 0.5);
    assert_eq!(benz.ring_count, 1);
    assert_eq!(benz.aromatic_ring_count, 1);
    assert!((benz.fsp3 - 0.0).abs() < 1e-9);

    // Ethanol
    let etoh = compute_descriptors_from_graph(&graph_ethanol());
    assert!((etoh.tpsa - 20.23).abs() < 0.05);
    assert!(
        (-0.3..=0.0).contains(&etoh.clogp),
        "ethanol cLogP = {}",
        etoh.clogp
    );
    assert!((etoh.fsp3 - 1.0).abs() < 1e-9);
    assert_eq!(etoh.hbd, 1);
    assert_eq!(etoh.hba, 1);
    assert_eq!(etoh.rotatable_bonds, 0);

    // Acrolein: Michael acceptor + Aldehyde alerts
    let acr = compute_descriptors_from_graph(&graph_acrolein());
    assert!(
        acr.structural_alerts
            .iter()
            .any(|a| a.name.contains("Michael")),
        "acrolein missing Michael acceptor alert: {:?}",
        acr.structural_alerts
    );
    assert!(
        acr.structural_alerts
            .iter()
            .any(|a| a.name.contains("Aldehyde")),
        "acrolein missing Aldehyde alert: {:?}",
        acr.structural_alerts
    );
}

// ============================================================================
// End-to-End RDKit Molecule2D -> Physchem Descriptors Tests
// ============================================================================

#[test]
fn rdkit_medchem_benchmark_molecules() {
    let Some(rd) = rd() else { return };

    // 1. Aspirin
    let aspirin = rd.from_smiles("CC(=O)Oc1ccccc1C(=O)O").unwrap();
    let d_asp = compute_descriptors(&aspirin);
    assert!((d_asp.tpsa - 63.60).abs() <= 1.5, "aspirin TPSA={}", d_asp.tpsa);
    assert!((1.2..=1.4).contains(&d_asp.clogp), "aspirin cLogP={}", d_asp.clogp);
    assert_eq!(d_asp.hbd, 1);
    assert_eq!(d_asp.hba, 4);
    assert_eq!(d_asp.rotatable_bonds, 3);
    assert!(d_asp.lipinski_pass);
    assert!(d_asp.veber_pass);
    assert!((0.50..=0.85).contains(&d_asp.qed), "aspirin QED={}", d_asp.qed);
    assert!(d_asp.structural_alerts.is_empty());

    // 2. Ibuprofen
    let ibuprofen = rd.from_smiles("CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O").unwrap();
    let d_ibu = compute_descriptors(&ibuprofen);
    assert!((d_ibu.tpsa - 37.30).abs() <= 1.5, "ibuprofen TPSA={}", d_ibu.tpsa);
    assert!((3.0..=3.8).contains(&d_ibu.clogp), "ibuprofen cLogP={}", d_ibu.clogp);
    assert_eq!(d_ibu.hbd, 1);
    assert_eq!(d_ibu.hba, 2);
    assert_eq!(d_ibu.rotatable_bonds, 4);
    assert_eq!(d_ibu.ring_count, 1);
    assert_eq!(d_ibu.aromatic_ring_count, 1);
    assert!(d_ibu.lipinski_pass);
    assert!(d_ibu.veber_pass);
    assert!((0.70..=0.92).contains(&d_ibu.qed), "ibuprofen QED={}", d_ibu.qed);
    assert!(d_ibu.structural_alerts.is_empty());
    let ibu_pka = d_ibu
        .pka_estimates
        .iter()
        .find(|p| p.group_name == "carboxylic acid")
        .expect("ibuprofen carboxylic acid pKa");
    assert!((4.2..=4.8).contains(&ibu_pka.pka), "ibuprofen pKa={}", ibu_pka.pka);

    // 3. Caffeine
    let caffeine = rd.from_smiles("Cn1cnc2c1c(=O)n(C)c(=O)n2C").unwrap();
    let d_caf = compute_descriptors(&caffeine);
    assert!(
        (d_caf.tpsa - 61.82).abs() <= 1.5 || (d_caf.tpsa - 58.44).abs() <= 1.5,
        "caffeine TPSA={}",
        d_caf.tpsa
    );
    assert!((-0.8..=0.1).contains(&d_caf.clogp), "caffeine cLogP={}", d_caf.clogp);
    assert_eq!(d_caf.hbd, 0);
    assert_eq!(d_caf.hba, 6);
    assert_eq!(d_caf.rotatable_bonds, 0);
    assert_eq!(d_caf.ring_count, 2);
    assert!(d_caf.lipinski_pass);
    assert!(d_caf.veber_pass);
    assert!((0.40..=0.70).contains(&d_caf.qed), "caffeine QED={}", d_caf.qed);
    assert!(d_caf.structural_alerts.is_empty(), "caffeine alerts={:?}", d_caf.structural_alerts);

    // 4. Acetaminophen (Paracetamol)
    let acetaminophen = rd.from_smiles("CC(=O)Nc1ccc(O)cc1").unwrap();
    let d_apap = compute_descriptors(&acetaminophen);
    assert!((d_apap.tpsa - 49.33).abs() <= 1.5, "acetaminophen TPSA={}", d_apap.tpsa);
    assert_eq!(d_apap.hbd, 2);
    assert_eq!(d_apap.hba, 3);
    assert_eq!(d_apap.rotatable_bonds, 1);
    assert!(d_apap.lipinski_pass);
    assert!(d_apap.veber_pass);
    assert!(d_apap.structural_alerts.is_empty());
    let apap_phenol = d_apap
        .pka_estimates
        .iter()
        .find(|p| p.group_name == "phenol")
        .expect("acetaminophen phenol pKa");
    assert!((9.0..=10.0).contains(&apap_phenol.pka), "apap phenol pKa={}", apap_phenol.pka);

    // 5. Paclitaxel (large natural product: Lipinski fail, Veber fail, low QED)
    let paclitaxel = rd
        .from_smiles("CC1=C2[C@@]([C@]([C@H]([C@@H]3[C@]4([C@H](OC4)C[C@@H]([C@]3(C(=O)[C@@H]2OC(=O)C)C)O)OC(=O)C)OC(=O)c5ccccc5)(C[C@@H]1OC(=O)[C@H](O)[C@@H](NC(=O)c6ccccc6)c7ccccc7)O)(C)C")
        .unwrap();
    let d_tax = compute_descriptors(&paclitaxel);
    assert!(d_tax.molecular_weight > 850.0);
    assert!(d_tax.hba >= 14);
    assert!(d_tax.lipinski_violations >= 2, "paclitaxel violations={}", d_tax.lipinski_violations);
    assert!(!d_tax.lipinski_pass);
    assert!(!d_tax.veber_pass);
    assert!(d_tax.qed < 0.35, "paclitaxel QED={}", d_tax.qed);
    assert!(d_tax.ring_count >= 7, "paclitaxel rings={}", d_tax.ring_count);
    assert_eq!(d_tax.aromatic_ring_count, 3);
}

#[test]
fn rdkit_pka_functional_group_calibration() {
    let Some(rd) = rd() else { return };

    // Aniline (~4.6)
    let d = compute_descriptors(&rd.from_smiles("Nc1ccccc1").unwrap());
    let p = d.pka_estimates.iter().find(|e| e.group_name == "aniline").unwrap();
    assert_eq!(p.kind, PkaKind::Basic);
    assert!((4.3..=4.9).contains(&p.pka), "aniline pKa={}", p.pka);

    // Pyridine (~5.2)
    let d = compute_descriptors(&rd.from_smiles("c1ccncc1").unwrap());
    let p = d.pka_estimates.iter().find(|e| e.group_name == "pyridine").unwrap();
    assert_eq!(p.kind, PkaKind::Basic);
    assert!((5.0..=5.5).contains(&p.pka), "pyridine pKa={}", p.pka);

    // 4-Nitrophenol (shifted down from ~9.95 to ~7.15 by para-NO2) + Nitroaromatic alert
    let d_np = compute_descriptors(&rd.from_smiles("Oc1ccc(cc1)[N+](=O)[O-]").unwrap());
    let p_np = d_np.pka_estimates.iter().find(|e| e.group_name == "phenol").unwrap();
    assert_eq!(p_np.kind, PkaKind::Acidic);
    assert!((6.8..=7.5).contains(&p_np.pka), "4-nitrophenol pKa={}", p_np.pka);
    assert!(
        d_np.structural_alerts.iter().any(|a| a.name == "Nitroaromatic"),
        "4-nitrophenol alerts={:?}",
        d_np.structural_alerts
    );

    // Unsubstituted phenol (~9.95)
    let d_ph = compute_descriptors(&rd.from_smiles("Oc1ccccc1").unwrap());
    let p_ph = d_ph.pka_estimates.iter().find(|e| e.group_name == "phenol").unwrap();
    assert!((9.7..=10.2).contains(&p_ph.pka), "phenol pKa={}", p_ph.pka);
    assert!(p_np.pka < p_ph.pka - 2.0);

    // Imidazole (~7.0)
    let d = compute_descriptors(&rd.from_smiles("c1c[nH]cn1").unwrap());
    let p = d.pka_estimates.iter().find(|e| e.group_name == "imidazole").unwrap();
    assert_eq!(p.kind, PkaKind::Basic);
    assert!((6.7..=7.3).contains(&p.pka), "imidazole pKa={}", p.pka);

    // Guanidine (~12.5)
    let d = compute_descriptors(&rd.from_smiles("NC(=N)N").unwrap());
    assert_eq!(d.pka_estimates.len(), 1, "guanidine should not double-count Ns: {:?}", d.pka_estimates);
    assert_eq!(d.pka_estimates[0].group_name, "guanidine");
    assert_eq!(d.pka_estimates[0].kind, PkaKind::Basic);
    assert!((12.0..=13.0).contains(&d.pka_estimates[0].pka));

    // Benzamidine (~11.5)
    let d = compute_descriptors(&rd.from_smiles("NC(=N)c1ccccc1").unwrap());
    assert_eq!(d.pka_estimates.len(), 1);
    assert_eq!(d.pka_estimates[0].group_name, "amidine");
    assert!((11.0..=12.0).contains(&d.pka_estimates[0].pka));

    // 5-Phenyl-1H-tetrazole (~4.9)
    let d = compute_descriptors(&rd.from_smiles("c1ccc(cc1)c2nnn[nH]2").unwrap());
    let p = d.pka_estimates.iter().find(|e| e.group_name == "tetrazole").unwrap();
    assert_eq!(p.kind, PkaKind::Acidic);
    assert!((4.5..=5.3).contains(&p.pka));

    // Methanesulfonic acid (~-1.0)
    let d = compute_descriptors(&rd.from_smiles("CS(=O)(=O)O").unwrap());
    let p = d.pka_estimates.iter().find(|e| e.group_name == "sulfonic acid").unwrap();
    assert_eq!(p.kind, PkaKind::Acidic);
    assert!(p.pka <= 0.0);

    // Phenylboronic acid (~8.8)
    let d = compute_descriptors(&rd.from_smiles("OB(O)c1ccccc1").unwrap());
    let p = d.pka_estimates.iter().find(|e| e.group_name == "boronic acid").unwrap();
    assert_eq!(p.kind, PkaKind::Acidic);
    assert!((8.5..=9.1).contains(&p.pka));

    // Benzenesulfonamide (~10.1)
    let d = compute_descriptors(&rd.from_smiles("NS(=O)(=O)c1ccccc1").unwrap());
    let p = d.pka_estimates.iter().find(|e| e.group_name == "sulfonamide").unwrap();
    assert_eq!(p.kind, PkaKind::Acidic);
    assert!((9.7..=10.5).contains(&p.pka));

    // Succinimide (~9.5)
    let d = compute_descriptors(&rd.from_smiles("O=C1CCC(=O)N1").unwrap());
    let p = d.pka_estimates.iter().find(|e| e.group_name == "imide").unwrap();
    assert_eq!(p.kind, PkaKind::Acidic);
    assert!((9.0..=10.0).contains(&p.pka));

    // Aliphatic amines: 1° / 2° / 3° (~9.8–10.7)
    for (smi, expected_min, expected_max) in [
        ("CCN", 10.2, 10.9),
        ("CCNCC", 10.3, 11.0),
        ("CCN(CC)CC", 9.4, 10.2),
    ] {
        let d = compute_descriptors(&rd.from_smiles(smi).unwrap());
        assert_eq!(d.pka_estimates.len(), 1, "{smi}");
        assert_eq!(d.pka_estimates[0].kind, PkaKind::Basic);
        assert!(
            (expected_min..=expected_max).contains(&d.pka_estimates[0].pka),
            "{smi} pKa={}",
            d.pka_estimates[0].pka
        );
    }

    // Ethanethiol (~10.2)
    let d = compute_descriptors(&rd.from_smiles("CCS").unwrap());
    let p = d.pka_estimates.iter().find(|e| e.group_name == "thiol").unwrap();
    assert_eq!(p.kind, PkaKind::Acidic);
    assert!((9.9..=10.5).contains(&p.pka));

    // Salicylic acid (~3.0) & Trifluoroacetic acid (< 1.5)
    let d_sal = compute_descriptors(&rd.from_smiles("Oc1ccccc1C(=O)O").unwrap());
    let p_sal = d_sal.pka_estimates.iter().find(|e| e.group_name == "carboxylic acid").unwrap();
    assert!((2.7..=3.3).contains(&p_sal.pka), "salicylic pKa={}", p_sal.pka);

    let d_tfa = compute_descriptors(&rd.from_smiles("FC(F)(F)C(=O)O").unwrap());
    let p_tfa = d_tfa.pka_estimates.iter().find(|e| e.group_name == "carboxylic acid").unwrap();
    assert!(p_tfa.pka < 1.5, "TFA pKa={}", p_tfa.pka);
}

#[test]
fn rdkit_structural_alerts_coverage() {
    let Some(rd) = rd() else { return };

    let cases: &[(&str, &str)] = &[
        ("C=CC=O", "Michael acceptor"),
        ("C=CC=O", "Aldehyde"),
        ("CC(=O)Cl", "Acyl or sulfonyl halide"),
        ("C1CO1", "Epoxide / aziridine"),
        ("C1CN1", "Epoxide / aziridine"),
        ("Oc1ccc(cc1)[N+](=O)[O-]", "Nitroaromatic"),
        ("NNc1ccccc1", "Hydrazine / hydrazone"),
        ("O=C1C=CC(=O)C=C1", "Quinone"),
        ("O=C1CSC(=S)N1", "Rhodanine / ene-rhodanine"),
        ("Clc1cc(Cl)c(Cl)cc1", "Polyhalogenated aromatic"),
        ("NC(=S)Nc1ccccc1", "Thiourea"),
        ("CCOOCC", "Peroxide"),
        ("c1ccccc1N=[N+]=[N-]", "Organic azide"),
    ];

    for &(smi, expected_alert) in cases {
        let mol = rd.from_smiles(smi).unwrap();
        let d = compute_descriptors(&mol);
        assert!(
            d.structural_alerts.iter().any(|a| a.name == expected_alert),
            "SMILES `{smi}` expected alert `{expected_alert}`, got {:?}",
            d.structural_alerts
        );
    }
}

// ============================================================================
// High-Resolution IUPAC Isotope Pattern & ESI Envelope Tests (Pure Rust)
// ============================================================================

#[test]
fn isotope_aspirin_m_plus_h_and_adducts() {
    // Aspirin C9H8O4
    let aspirin = comp(&[(6, 0, 9), (1, 0, 8), (8, 0, 4)]);
    let pat = simulate_isotope_pattern(&aspirin, IsotopeAdduct::MPlusH, 10_000.0);

    assert_eq!(pat.formula, "C9H8O4");
    assert_eq!(pat.adduct, "[M+H]+");
    assert_eq!(pat.charge, 1);
    assert!(
        (pat.monoisotopic_mz - 181.049_535).abs() < 1e-4,
        "aspirin [M+H]+ = {}",
        pat.monoisotopic_mz
    );
    assert!((pat.base_peak_mz - pat.monoisotopic_mz).abs() < 1e-5);

    let m0 = peak_at_shift(&pat, 0);
    let m1 = peak_at_shift(&pat, 1);
    assert!((m0.relative_intensity - 100.0).abs() < 1e-6);
    // 9 * 1.07/98.93 + 9 * 0.0115/99.9885 + 4 * 0.038/99.757 ≈ 9.99%
    assert!(
        (9.5..=10.4).contains(&m1.relative_intensity),
        "aspirin M+1 = {}%",
        m1.relative_intensity
    );

    // Check [M+Na]+, [M-H]-, [M+K]+, [M+Cl]-
    let na = simulate_isotope_pattern(&aspirin, IsotopeAdduct::MPlusNa, 10_000.0);
    assert_eq!(na.charge, 1);
    assert!((na.monoisotopic_mz - 203.031_48).abs() < 1e-4);

    let mh = simulate_isotope_pattern(&aspirin, IsotopeAdduct::MMinusH, 10_000.0);
    assert_eq!(mh.charge, -1);
    assert!((mh.monoisotopic_mz - 179.034_98).abs() < 1e-4);

    let cl = simulate_isotope_pattern(&aspirin, IsotopeAdduct::MPlusCl, 10_000.0);
    assert_eq!(cl.charge, -1);
    // [M+Cl]- inherits the 32% M+2 chlorine fingerprint!
    let cl_m2 = peak_at_shift(&cl, 2);
    assert!(
        (31.5..=34.0).contains(&cl_m2.relative_intensity),
        "[M+Cl]- M+2 = {}%",
        cl_m2.relative_intensity
    );
}

#[test]
fn isotope_halogen_and_boron_fingerprints() {
    // 1. 4-Bromoanisole (C7H7BrO): iconic 1:1 M / M+2 doublet (M+2 ≈ 97.3–98.0% of M)
    let bromoanisole = comp(&[(6, 0, 7), (1, 0, 7), (35, 0, 1), (8, 0, 1)]);
    let pat_br = simulate_isotope_pattern(&bromoanisole, IsotopeAdduct::Neutral, 10_000.0);
    let m0 = peak_at_shift(&pat_br, 0);
    let m2 = peak_at_shift(&pat_br, 2);
    let ratio = m2.probability / m0.probability * 100.0;
    assert!(
        (96.8..=98.2).contains(&ratio),
        "4-bromoanisole M+2/M = {ratio:.2}%"
    );

    // 2. Chlorobenzene (C6H5Cl): iconic 3:1 M / M+2 (M+2 ≈ 32.0–32.5% of M)
    let chlorobenzene = comp(&[(6, 0, 6), (1, 0, 5), (17, 0, 1)]);
    let pat_cl = simulate_isotope_pattern(&chlorobenzene, IsotopeAdduct::Neutral, 10_000.0);
    let cl_m0 = peak_at_shift(&pat_cl, 0);
    let cl_m2 = peak_at_shift(&pat_cl, 2);
    let cl_ratio = cl_m2.probability / cl_m0.probability * 100.0;
    assert!(
        (31.8..=32.6).contains(&cl_ratio),
        "chlorobenzene M+2/M = {cl_ratio:.2}%"
    );

    // 3. Dibromobenzene (C6H4Br2): iconic 1:2:1 triplet — base peak is M+2 (≈195% of M)!
    let dibromobenzene = comp(&[(6, 0, 6), (1, 0, 4), (35, 0, 2)]);
    let pat_br2 = simulate_isotope_pattern(&dibromobenzene, IsotopeAdduct::Neutral, 10_000.0);
    let br2_m0 = peak_at_shift(&pat_br2, 0);
    let br2_m2 = peak_at_shift(&pat_br2, 2);
    let br2_m4 = peak_at_shift(&pat_br2, 4);
    assert!(
        (pat_br2.base_peak_mz - br2_m2.mz).abs() < 1e-6,
        "Br2 base peak must be M+2"
    );
    assert!((br2_m2.relative_intensity - 100.0).abs() < 1e-6);
    let m2_over_m0 = br2_m2.probability / br2_m0.probability * 100.0;
    assert!(
        (193.0..=197.0).contains(&m2_over_m0),
        "Br2 M+2/M = {m2_over_m0:.2}%"
    );
    assert!(
        (47.0..=52.0).contains(&br2_m4.relative_intensity),
        "Br2 M+4 rel = {:.2}%",
        br2_m4.relative_intensity
    );

    // 4. Phenylboronic acid (C6H7BO2): iconic 1:4 10B/11B (M-1 ≈ 24.8% of M!)
    let ph_b = comp(&[(6, 0, 6), (1, 0, 7), (5, 0, 1), (8, 0, 2)]);
    let pat_b = simulate_isotope_pattern(&ph_b, IsotopeAdduct::Neutral, 10_000.0);
    let b_m0 = peak_at_shift(&pat_b, 0);
    let b_m_minus_1 = peak_at_shift(&pat_b, -1);
    let b_ratio = b_m_minus_1.probability / b_m0.probability * 100.0;
    assert!(
        (24.3..=25.3).contains(&b_ratio),
        "phenylboronic acid (M-1)/M = {b_ratio:.2}%"
    );
}

#[test]
fn isotope_organometallics_pd_pt_and_doubly_charged() {
    // PdCl2: rich multi-peak Pd/Cl envelope with negative & positive nominal shifts
    let pdcl2 = comp(&[(46, 0, 1), (17, 0, 2)]);
    let pat_pd = simulate_isotope_pattern(&pdcl2, IsotopeAdduct::Neutral, 10_000.0);
    assert!(pat_pd.peaks.len() >= 9, "PdCl2 peaks = {}", pat_pd.peaks.len());
    assert!(pat_pd.peaks.iter().any(|p| p.nominal_shift == -4)); // 102Pd 35Cl2
    assert!(pat_pd.peaks.iter().any(|p| p.nominal_shift == 0));  // 106Pd 35Cl2
    assert!(pat_pd.peaks.iter().any(|p| p.nominal_shift == 2));  // 108Pd 35Cl2 + 106Pd 35Cl 37Cl
    let total_prob: f64 = pat_pd.peaks.iter().map(|p| p.probability).sum();
    assert!((total_prob - 1.0).abs() < 1e-4, "PdCl2 sum(prob) = {total_prob}");

    // Cisplatin Pt(NH3)2Cl2
    let cisplatin = comp(&[(78, 0, 1), (7, 0, 2), (1, 0, 6), (17, 0, 2)]);
    let pat_pt = simulate_isotope_pattern(&cisplatin, IsotopeAdduct::MPlusH, 30_000.0);
    assert!(pat_pt.peaks.len() >= 8);
    assert!(pat_pt.peaks.iter().any(|p| p.nominal_shift == -1)); // 194Pt

    // Doubly-charged [M+2H]2+ on a peptide-like composition (C40H60N10O12)
    let peptide = comp(&[(6, 0, 40), (1, 0, 60), (7, 0, 10), (8, 0, 12)]);
    let pat_2h = simulate_isotope_pattern(&peptide, IsotopeAdduct::MPlus2H, 30_000.0);
    assert_eq!(pat_2h.charge, 2);
    assert_eq!(pat_2h.adduct, "[M+2H]2+");

    let mono_neutral = peptide.neutral_monoisotopic_mass().unwrap();
    let h1 = mass::nuclide_mass(1, 1).unwrap();
    let expected_mz = (mono_neutral + 2.0 * h1 - 2.0 * ELECTRON_MASS_U) / 2.0;
    assert!(
        (pat_2h.monoisotopic_mz - expected_mz).abs() < 1e-7,
        "expected {expected_mz}, got {}",
        pat_2h.monoisotopic_mz
    );

    // Adjacent 13C peaks in z=2 must be spaced by ~0.5015 Da
    let p0 = peak_at_shift(&pat_2h, 0);
    let p1 = peak_at_shift(&pat_2h, 1);
    let spacing = p1.mz - p0.mz;
    assert!(
        (0.499..=0.503).contains(&spacing),
        "z=2 spacing = {spacing:.6} Da"
    );
}

#[test]
fn isotope_gaussian_profile_envelope_and_resolution() {
    let aspirin = comp(&[(6, 0, 9), (1, 0, 8), (8, 0, 4)]);
    let low_r = simulate_isotope_pattern(&aspirin, IsotopeAdduct::MPlusH, 10_000.0);
    let high_r = simulate_isotope_pattern(&aspirin, IsotopeAdduct::MPlusH, 30_000.0);

    for pat in [&low_r, &high_r] {
        assert_eq!(pat.profile_mz.len(), pat.profile_intensity.len());
        assert!(
            (140..=260).contains(&pat.profile_mz.len()),
            "profile length = {}",
            pat.profile_mz.len()
        );
        // Strictly ascending m/z grid
        assert!(pat.profile_mz.windows(2).all(|w| w[0] < w[1]));
        // Base peak reaches 100.0
        let max_i = pat
            .profile_intensity
            .iter()
            .copied()
            .fold(0.0_f64, f64::max);
        assert!((max_i - 100.0).abs() < 1e-6, "max profile intensity = {max_i}");
        // Covers monoisotopic_mz - 0.5 .. monoisotopic_mz + 5.5
        assert!(pat.profile_mz[0] <= pat.monoisotopic_mz - 0.49);
        assert!(*pat.profile_mz.last().unwrap() >= pat.monoisotopic_mz + 5.49);
    }

    // Integral (area) around base peak should be narrower at R=30_000 than R=10_000
    let area = |p: &IsotopePattern| -> f64 {
        p.profile_mz
            .windows(2)
            .zip(p.profile_intensity.windows(2))
            .map(|(x, y)| 0.5 * (y[0] + y[1]) * (x[1] - x[0]))
            .sum()
    };
    assert!(
        area(&high_r) < area(&low_r) * 0.5,
        "R=30000 area {} should be narrower than R=10000 area {}",
        area(&high_r),
        area(&low_r)
    );
}

#[test]
fn isotope_deuterated_labelled_species() {
    // CD4O: 1 C, 4 D (2H), 1 O -> monoisotopic mass uses 2H
    let cd4o = comp(&[(6, 0, 1), (1, 2, 4), (8, 0, 1)]);
    let pat = simulate_isotope_pattern(&cd4o, IsotopeAdduct::Neutral, 10_000.0);
    assert_eq!(pat.formula, "CD4O");
    let expected = cd4o.neutral_monoisotopic_mass().unwrap();
    assert!((pat.monoisotopic_mz - expected).abs() < 1e-8);
    // M+1 should come only from 13C (~1.08%) and 17O (~0.04%) ≈ 1.12% (no 2H natural shift on D!)
    let m1 = peak_at_shift(&pat, 1);
    assert!(
        (1.05..=1.20).contains(&m1.relative_intensity),
        "CD4O M+1 = {}%",
        m1.relative_intensity
    );
}

// ============================================================================
// Wave 3 Regression Tests (P0-2, P2-1)
// ============================================================================

#[test]
fn wildman_crippen_handles_out_of_range_bond_indices_without_panic() {
    let mut g = DescriptorGraph::new();
    let h = g.add_atom(DescriptorAtom::new(1, 0, false));
    let c = g.add_atom(DescriptorAtom::new(6, 3, false));
    // Out-of-range bond endpoints involving an explicit H atom must never panic.
    g.add_bond(h, 999, BondKind::Single, false);
    g.add_bond(888, h, BondKind::Single, false);
    g.add_bond(c, 777, BondKind::Single, false);

    let d = compute_descriptors_from_graph(&g);
    assert!(d.clogp.is_finite());
    assert!(d.molar_refractivity.is_finite());
    assert!(d.qed.is_finite());
}

#[test]
fn scientific_accuracy_formamide_empty_qed_and_pyridinium_clogp() {
    // 1. Empty DescriptorGraph must return qed == 0.0.
    let empty = DescriptorGraph::new();
    let d_empty = compute_descriptors_from_graph(&empty);
    assert_eq!(d_empty.qed, 0.0, "empty DescriptorGraph must have QED = 0.0");
    assert_eq!(d_empty.heavy_atom_count, 0);

    // 2. Formamide / DMF (HC(=O)N(CH3)2) must NOT trigger the aldehyde structural alert.
    let mut dmf = DescriptorGraph::new();
    let c_formyl = dmf.add_atom(DescriptorAtom::new(6, 1, false));
    let o_carb = dmf.add_atom(DescriptorAtom::new(8, 0, false));
    let n_amide = dmf.add_atom(DescriptorAtom::new(7, 0, false));
    let c_me1 = dmf.add_atom(DescriptorAtom::new(6, 3, false));
    let c_me2 = dmf.add_atom(DescriptorAtom::new(6, 3, false));
    dmf.add_bond(c_formyl, o_carb, BondKind::Double, false);
    dmf.add_bond(c_formyl, n_amide, BondKind::Single, false);
    dmf.add_bond(n_amide, c_me1, BondKind::Single, false);
    dmf.add_bond(n_amide, c_me2, BondKind::Single, false);
    let d_dmf = compute_descriptors_from_graph(&dmf);
    assert!(
        d_dmf.structural_alerts.iter().all(|a| a.name != "Aldehyde"),
        "DMF formamide must not trigger aldehyde alert: {:?}",
        d_dmf.structural_alerts
    );

    // 3. Pyridinium [nH+] must have strictly lower cLogP than neutral pyridine.
    let build_pyr = |protonated: bool| -> DescriptorGraph {
        let mut g = DescriptorGraph::new();
        let mut n_atom = DescriptorAtom::new(7, if protonated { 1 } else { 0 }, true);
        n_atom.formal_charge = if protonated { 1 } else { 0 };
        let n0 = g.add_atom(n_atom);
        let cs: Vec<usize> = (0..5)
            .map(|_| g.add_atom(DescriptorAtom::new(6, 1, true)))
            .collect();
        let ring = [n0, cs[0], cs[1], cs[2], cs[3], cs[4]];
        for i in 0..6 {
            let kind = if i % 2 == 0 {
                BondKind::Double
            } else {
                BondKind::Single
            };
            g.add_bond(ring[i], ring[(i + 1) % 6], kind, true);
        }
        g
    };
    let d_pyr = compute_descriptors_from_graph(&build_pyr(false));
    let d_pyrh = compute_descriptors_from_graph(&build_pyr(true));
    assert!(
        d_pyrh.clogp < d_pyr.clogp - 0.3,
        "pyridinium [nH+] cLogP ({}) must be lower than neutral pyridine ({})",
        d_pyrh.clogp,
        d_pyr.clogp
    );
}

#[test]
fn pyridine_substituent_pka_and_nitroaromatic_clogp() {
    let build_pyridine = |pos: Option<(usize, u8, u32)>| -> DescriptorGraph {
        let mut g = DescriptorGraph::new();
        let n0 = g.add_atom(DescriptorAtom::new(7, 0, true));
        let mut ring = vec![n0];
        for i in 1..6 {
            let has_sub = pos.is_some_and(|(p, _, _)| p == i);
            ring.push(g.add_atom(DescriptorAtom::new(6, u32::from(!has_sub), true)));
        }
        for i in 0..6 {
            let kind = if i % 2 == 0 {
                BondKind::Double
            } else {
                BondKind::Single
            };
            g.add_bond(ring[i], ring[(i + 1) % 6], kind, true);
        }
        if let Some((p, z, h)) = pos {
            let sub = g.add_atom(DescriptorAtom::new(z, h, false));
            g.add_bond(ring[p], sub, BondKind::Single, false);
        }
        g
    };

    // Unsubstituted pyridine (~5.23)
    let d_unsub = compute_descriptors_from_graph(&build_pyridine(None));
    let p_unsub = d_unsub
        .pka_estimates
        .iter()
        .find(|e| e.group_name == "pyridine")
        .unwrap();
    assert!((5.1..=5.35).contains(&p_unsub.pka), "pyridine pKa={}", p_unsub.pka);

    // 2-chloropyridine (~0.5–0.9, lit 0.49–0.72)
    let d_2cl = compute_descriptors_from_graph(&build_pyridine(Some((1, 17, 0))));
    let p_2cl = d_2cl
        .pka_estimates
        .iter()
        .find(|e| e.group_name == "pyridine")
        .unwrap();
    assert!((0.5..=0.9).contains(&p_2cl.pka), "2-chloropyridine pKa={}", p_2cl.pka);

    // 3-chloropyridine (~2.83) and 4-chloropyridine (~3.83)
    let p_3cl = compute_descriptors_from_graph(&build_pyridine(Some((2, 17, 0))))
        .pka_estimates
        .into_iter()
        .find(|e| e.group_name == "pyridine")
        .unwrap();
    assert!((2.6..=3.1).contains(&p_3cl.pka), "3-chloropyridine pKa={}", p_3cl.pka);

    let p_4cl = compute_descriptors_from_graph(&build_pyridine(Some((3, 17, 0))))
        .pka_estimates
        .into_iter()
        .find(|e| e.group_name == "pyridine")
        .unwrap();
    assert!((3.6..=4.1).contains(&p_4cl.pka), "4-chloropyridine pKa={}", p_4cl.pka);

    // 2-fluoropyridine (~-0.37)
    let p_2f = compute_descriptors_from_graph(&build_pyridine(Some((1, 9, 0))))
        .pka_estimates
        .into_iter()
        .find(|e| e.group_name == "pyridine")
        .unwrap();
    assert!((-0.8..=0.1).contains(&p_2f.pka), "2-fluoropyridine pKa={}", p_2f.pka);

    // DMAP (4-dimethylaminopyridine, lit ~9.6)
    let mut dmap = build_pyridine(Some((3, 7, 0)));
    let n_sub = 6;
    let me1 = dmap.add_atom(DescriptorAtom::new(6, 3, false));
    let me2 = dmap.add_atom(DescriptorAtom::new(6, 3, false));
    dmap.add_bond(n_sub, me1, BondKind::Single, false);
    dmap.add_bond(n_sub, me2, BondKind::Single, false);
    let p_dmap = compute_descriptors_from_graph(&dmap)
        .pka_estimates
        .into_iter()
        .find(|e| e.group_name == "pyridine")
        .unwrap();
    assert!((9.2..=9.7).contains(&p_dmap.pka), "DMAP pKa={}", p_dmap.pka);

    // 4-methoxypyridine (~6.53)
    let mut ome_py = build_pyridine(Some((3, 8, 0)));
    let me = ome_py.add_atom(DescriptorAtom::new(6, 3, false));
    ome_py.add_bond(6, me, BondKind::Single, false);
    let p_ome = compute_descriptors_from_graph(&ome_py)
        .pka_estimates
        .into_iter()
        .find(|e| e.group_name == "pyridine")
        .unwrap();
    assert!((6.3..=6.8).contains(&p_ome.pka), "4-methoxypyridine pKa={}", p_ome.pka);

    // 2-picoline / 4-picoline (~5.97 / ~5.98)
    let p_2me = compute_descriptors_from_graph(&build_pyridine(Some((1, 6, 3))))
        .pka_estimates
        .into_iter()
        .find(|e| e.group_name == "pyridine")
        .unwrap();
    assert!((5.7..=6.2).contains(&p_2me.pka), "2-picoline pKa={}", p_2me.pka);

    // Nitrobenzene cLogP (~1.65–1.90) identical in both zwitterionic and pentavalent forms.
    let build_nitrobenzene = |zwitterionic: bool| -> DescriptorGraph {
        let mut g = DescriptorGraph::new();
        let c0 = g.add_atom(DescriptorAtom::new(6, 0, true));
        let mut ring = vec![c0];
        for _ in 1..6 {
            ring.push(g.add_atom(DescriptorAtom::new(6, 1, true)));
        }
        for i in 0..6 {
            let kind = if i % 2 == 0 {
                BondKind::Double
            } else {
                BondKind::Single
            };
            g.add_bond(ring[i], ring[(i + 1) % 6], kind, true);
        }
        let mut n = DescriptorAtom::new(7, 0, false);
        let mut o2 = DescriptorAtom::new(8, 0, false);
        if zwitterionic {
            n.formal_charge = 1;
            o2.formal_charge = -1;
        }
        let n_id = g.add_atom(n);
        let o1_id = g.add_atom(DescriptorAtom::new(8, 0, false));
        let o2_id = g.add_atom(o2);
        g.add_bond(c0, n_id, BondKind::Single, false);
        g.add_bond(n_id, o1_id, BondKind::Double, false);
        g.add_bond(
            n_id,
            o2_id,
            if zwitterionic {
                BondKind::Single
            } else {
                BondKind::Double
            },
            false,
        );
        g
    };
    let d_nb_zw = compute_descriptors_from_graph(&build_nitrobenzene(true));
    let d_nb_pv = compute_descriptors_from_graph(&build_nitrobenzene(false));
    assert!(
        (1.65..=1.90).contains(&d_nb_zw.clogp),
        "nitrobenzene zwitterionic cLogP={}",
        d_nb_zw.clogp
    );
    assert!(
        (d_nb_zw.clogp - d_nb_pv.clogp).abs() < 1e-6,
        "zwitterionic ({}) and pentavalent ({}) nitrobenzene cLogP must match",
        d_nb_zw.clogp,
        d_nb_pv.clogp
    );
}

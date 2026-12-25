//! Loop 11 hardening regression tests for `chem-rdkit-bridge`.

use chem_rdkit_bridge::BondKind;
use chem_rdkit_bridge::conformer_etkdg::generate_conformer_ensemble_pure_rust;
use chem_rdkit_bridge::descriptors::{
    DescriptorAtom, DescriptorBond, DescriptorGraph, PkaKind, compute_descriptors_from_graph,
};
use chem_rdkit_bridge::isotope::{IsotopeAdduct, simulate_isotope_pattern};
use chem_rdkit_bridge::mass::Composition;

fn angle_deg(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> f64 {
    let u = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let v = [c[0] - b[0], c[1] - b[1], c[2] - b[2]];
    let dot = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
    let nu = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
    let nv = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    (dot / (nu * nv)).clamp(-1.0, 1.0).acos().to_degrees()
}

fn atom(atomic_num: u8, num_hs: u32, aromatic: bool) -> DescriptorAtom {
    DescriptorAtom {
        atomic_num,
        isotope: 0,
        formal_charge: 0,
        num_hs,
        aromatic,
    }
}

fn bond(begin: usize, end: usize, kind: BondKind, aromatic: bool) -> DescriptorBond {
    DescriptorBond {
        begin,
        end,
        kind,
        aromatic,
    }
}

#[test]
fn pure_rust_conformer_preserves_tetrahedral_sulfone_and_rejects_dos_smiles() {
    // Dimethyl sulfone: S(=O)(=O) must be ~tetrahedral (90..=135 deg), never 180 deg linear.
    let ens = generate_conformer_ensemble_pure_rust("CS(=O)(=O)C", 4, 42)
        .expect("dimethyl sulfone conformer generation");
    let conf = &ens.conformers[0];
    let s_idx = conf.atoms.iter().position(|a| a.symbol == "S").unwrap();
    let c_indices: Vec<usize> = conf
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, a)| a.symbol == "C")
        .map(|(i, _)| i)
        .collect();
    assert_eq!(c_indices.len(), 2);
    let pos = |i: usize| [conf.atoms[i].x, conf.atoms[i].y, conf.atoms[i].z];
    let csc = angle_deg(pos(c_indices[0]), pos(s_idx), pos(c_indices[1]));
    assert!(
        (90.0..=135.0).contains(&csc),
        "sulfone C-S-C angle must be tetrahedral, got {csc:.1} deg"
    );

    // Deep '(' branch nesting DoS must be rejected immediately.
    let bomb = format!("C{}", "(".repeat(200));
    assert!(
        generate_conformer_ensemble_pure_rust(&bomb, 4, 42).is_err(),
        "excessive branch nesting must be rejected"
    );

    // Parallel ring closure duplicate bond must be rejected.
    assert!(
        generate_conformer_ensemble_pure_rust("C12CC12", 4, 42).is_err(),
        "parallel ring closure duplicate bond must be rejected"
    );
}

#[test]
fn pka_alpha_halo_monotonic_and_naphthoquinone_alert_detected() {
    // CF3COOH (pKa ~ 0.23) must be strictly more acidic than CCl3COOH (pKa ~ 0.52).
    let build_trihalo_acetic = |hal_z: u8| -> DescriptorGraph {
        DescriptorGraph {
            atoms: vec![
                atom(6, 0, false),
                atom(6, 0, false),
                atom(8, 0, false),
                atom(8, 1, false),
                atom(hal_z, 0, false),
                atom(hal_z, 0, false),
                atom(hal_z, 0, false),
            ],
            bonds: vec![
                bond(0, 1, BondKind::Single, false),
                bond(1, 2, BondKind::Double, false),
                bond(1, 3, BondKind::Single, false),
                bond(0, 4, BondKind::Single, false),
                bond(0, 5, BondKind::Single, false),
                bond(0, 6, BondKind::Single, false),
            ],
            net_charge: 0,
        }
    };
    let tfa = compute_descriptors_from_graph(&build_trihalo_acetic(9));
    let tca = compute_descriptors_from_graph(&build_trihalo_acetic(17));
    let tfa_pka = tfa
        .pka_estimates
        .iter()
        .find(|e| e.kind == PkaKind::Acidic)
        .map(|e| e.pka)
        .expect("TFA acidic pKa");
    let tca_pka = tca
        .pka_estimates
        .iter()
        .find(|e| e.kind == PkaKind::Acidic)
        .map(|e| e.pka)
        .expect("TCA acidic pKa");
    assert!(
        tfa_pka < tca_pka && (tfa_pka - 0.23).abs() < 0.2,
        "CF3COOH pKa ({tfa_pka}) must be ~0.23 and strictly < CCl3COOH ({tca_pka})"
    );

    // 1,4-Naphthoquinone with aromatic benzene fusion bond must still trigger the quinone alert.
    let naphthoquinone = DescriptorGraph {
        atoms: vec![
            atom(6, 0, true),
            atom(6, 1, true),
            atom(6, 1, true),
            atom(6, 1, true),
            atom(6, 1, true),
            atom(6, 0, true),
            atom(6, 0, false),
            atom(6, 1, false),
            atom(6, 1, false),
            atom(6, 0, false),
            atom(8, 0, false),
            atom(8, 0, false),
        ],
        bonds: vec![
            bond(0, 1, BondKind::Aromatic, true),
            bond(1, 2, BondKind::Aromatic, true),
            bond(2, 3, BondKind::Aromatic, true),
            bond(3, 4, BondKind::Aromatic, true),
            bond(4, 5, BondKind::Aromatic, true),
            bond(5, 0, BondKind::Aromatic, true),
            bond(5, 6, BondKind::Single, false),
            bond(6, 7, BondKind::Single, false),
            bond(7, 8, BondKind::Double, false),
            bond(8, 9, BondKind::Single, false),
            bond(9, 0, BondKind::Single, false),
            bond(6, 10, BondKind::Double, false),
            bond(9, 11, BondKind::Double, false),
        ],
        net_charge: 0,
    };
    let nq_desc = compute_descriptors_from_graph(&naphthoquinone);
    assert!(
        nq_desc
            .structural_alerts
            .iter()
            .any(|a| a.name.eq_ignore_ascii_case("quinone")),
        "1,4-naphthoquinone must trigger quinone alert: {:?}",
        nq_desc.structural_alerts
    );
}

#[test]
fn isotope_rejects_impossible_m_minus_h_and_mass_handles_i32_min_charge() {
    // CCl4 has zero hydrogens -> [M-H]- must return empty peaks, not a fabricated ion.
    let mut ccl4 = Composition::new();
    ccl4.add(6, 0, 1);
    ccl4.add(17, 0, 4);
    let pat = simulate_isotope_pattern(&ccl4, IsotopeAdduct::MMinusH, 10_000.0);
    assert!(
        pat.peaks.is_empty(),
        "H-free CCl4 must not fabricate [M-H]- peaks"
    );

    // i32::MIN net charge must not panic in hill_formula.
    let mut extreme = Composition::new();
    extreme.add(6, 0, 1);
    extreme.set_net_charge(i32::MIN);
    let formula = extreme.hill_formula();
    assert!(formula.ends_with('-'), "unexpected formula: {formula}");
}

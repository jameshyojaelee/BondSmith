//! Integration tests for offline ¹H/¹³C chemical shift prediction (`predict_nmr_1d`)
//! and optimal Hungarian auto-assignment (`auto_assign_multiplets`), including end-to-end
//! verification on real BMRB `bmse000427` Bruker NMR fixtures.

use std::path::PathBuf;

use nmr_dsp::predict::{
    NmrPredictionReport, PredictAtom, PredictBond, PredictBondOrder, PredictMolecule,
    auto_assign_multiplets, infer_implicit_h, populate_implicit_h, predict_nmr_1d,
};
use nmr_dsp::{DspRecipe1D, Multiplet1D, MultipletConfig, Pipeline1D, analyze_multiplets};
use spectra_io::Bruker1D;

fn atom(id: u64, element: &str, implicit_h: u8, is_aromatic: bool) -> PredictAtom {
    PredictAtom {
        id,
        element: element.to_string(),
        formal_charge: 0,
        implicit_h,
        explicit_h_count: 0,
        is_aromatic,
    }
}

fn atom_no_h(id: u64, element: &str, is_aromatic: bool) -> PredictAtom {
    atom(id, element, 0, is_aromatic)
}

fn bond(begin: u64, end: u64, order: PredictBondOrder) -> PredictBond {
    PredictBond { begin, end, order }
}

fn find_h(rep: &NmrPredictionReport, atom_id: u64) -> &nmr_dsp::predict::PredictedShift {
    rep.proton_shifts
        .iter()
        .find(|s| s.atom_id == atom_id)
        .unwrap_or_else(|| panic!("missing 1H shift for atom {atom_id}: {:?}", rep.proton_shifts))
}

fn find_c(rep: &NmrPredictionReport, atom_id: u64) -> &nmr_dsp::predict::PredictedShift {
    rep.carbon_shifts
        .iter()
        .find(|s| s.atom_id == atom_id)
        .unwrap_or_else(|| panic!("missing 13C shift for atom {atom_id}: {:?}", rep.carbon_shifts))
}

fn make_multiplet(
    id: &str,
    ppm_center: f64,
    normalized_h: Option<f64>,
    multiplicity: &str,
    raw_area: f64,
) -> Multiplet1D {
    Multiplet1D {
        id: id.to_string(),
        k_start: 0,
        k_end: 10,
        ppm_center,
        ppm_high: ppm_center + 0.05,
        ppm_low: ppm_center - 0.05,
        raw_area,
        normalized_h,
        lines_hz: vec![ppm_center * 500.0],
        multiplicity: multiplicity.to_string(),
        j_hz: Vec::new(),
    }
}

fn bmrb_dir(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/oracle/fixtures/bmrb")
        .join(name)
}

// ============================================================================
// Molecule Constructors
// ============================================================================

/// Ethanol: CH3(1)-CH2(2)-OH(3)
fn build_ethanol(explicit_h_set: bool) -> PredictMolecule {
    let (h1, h2, h3) = if explicit_h_set { (3, 2, 1) } else { (0, 0, 0) };
    PredictMolecule {
        atoms: vec![
            atom(1, "C", h1, false),
            atom(2, "C", h2, false),
            atom(3, "O", h3, false),
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Single),
            bond(2, 3, PredictBondOrder::Single),
        ],
    }
}

/// Phenylacetaldehyde: Ph(1..6)-CH2(7)-CH(8)=O(9)
fn build_phenylacetaldehyde() -> PredictMolecule {
    PredictMolecule {
        atoms: vec![
            atom(1, "C", 0, true),  // ipso
            atom(2, "C", 1, true),  // ortho
            atom(3, "C", 1, true),  // meta
            atom(4, "C", 1, true),  // para
            atom(5, "C", 1, true),  // meta
            atom(6, "C", 1, true),  // ortho
            atom(7, "C", 2, false), // benzylic CH2
            atom(8, "C", 1, false), // aldehyde CHO
            atom(9, "O", 0, false), // =O
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Aromatic),
            bond(2, 3, PredictBondOrder::Aromatic),
            bond(3, 4, PredictBondOrder::Aromatic),
            bond(4, 5, PredictBondOrder::Aromatic),
            bond(5, 6, PredictBondOrder::Aromatic),
            bond(6, 1, PredictBondOrder::Aromatic),
            bond(1, 7, PredictBondOrder::Single),
            bond(7, 8, PredictBondOrder::Single),
            bond(8, 9, PredictBondOrder::Double),
        ],
    }
}

/// 4-Bromoanisole: Me(8)-O(7)-C1(1) ... C4(4)-Br(9)
fn build_4_bromoanisole(kekule: bool) -> PredictMolecule {
    let (a_flag, o1, o2) = if kekule {
        (false, PredictBondOrder::Double, PredictBondOrder::Single)
    } else {
        (true, PredictBondOrder::Aromatic, PredictBondOrder::Aromatic)
    };
    PredictMolecule {
        atoms: vec![
            atom(1, "C", 0, a_flag), // C-OMe
            atom(2, "C", 1, a_flag), // ortho to OMe
            atom(3, "C", 1, a_flag), // ortho to Br
            atom(4, "C", 0, a_flag), // C-Br
            atom(5, "C", 1, a_flag), // ortho to Br
            atom(6, "C", 1, a_flag), // ortho to OMe
            atom(7, "O", 0, false),
            atom(8, "C", 3, false), // OCH3
            atom(9, "Br", 0, false),
        ],
        bonds: vec![
            bond(1, 2, o1),
            bond(2, 3, o2),
            bond(3, 4, o1),
            bond(4, 5, o2),
            bond(5, 6, o1),
            bond(6, 1, o2),
            bond(1, 7, PredictBondOrder::Single),
            bond(7, 8, PredictBondOrder::Single),
            bond(4, 9, PredictBondOrder::Single),
        ],
    }
}

/// Aspirin (2-acetoxybenzoic acid):
/// Ring C1..C6; C1-C7(=O8)-O9H; C2-O10-C11(=O12)-C13H3
fn build_aspirin() -> PredictMolecule {
    PredictMolecule {
        atoms: vec![
            atom(1, "C", 0, true),  // C-CO2H
            atom(2, "C", 0, true),  // C-OAc
            atom(3, "C", 1, true),  // ortho to OAc, meta to CO2H
            atom(4, "C", 1, true),  // para to CO2H
            atom(5, "C", 1, true),  // para to OAc
            atom(6, "C", 1, true),  // ortho to CO2H
            atom(7, "C", 0, false), // CO2H carbonyl
            atom(8, "O", 0, false), // =O
            atom(9, "O", 1, false), // -OH
            atom(10, "O", 0, false), // ester -O-
            atom(11, "C", 0, false), // acetate C=O
            atom(12, "O", 0, false), // =O
            atom(13, "C", 3, false), // acetate CH3
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Aromatic),
            bond(2, 3, PredictBondOrder::Aromatic),
            bond(3, 4, PredictBondOrder::Aromatic),
            bond(4, 5, PredictBondOrder::Aromatic),
            bond(5, 6, PredictBondOrder::Aromatic),
            bond(6, 1, PredictBondOrder::Aromatic),
            bond(1, 7, PredictBondOrder::Single),
            bond(7, 8, PredictBondOrder::Double),
            bond(7, 9, PredictBondOrder::Single),
            bond(2, 10, PredictBondOrder::Single),
            bond(10, 11, PredictBondOrder::Single),
            bond(11, 12, PredictBondOrder::Double),
            bond(11, 13, PredictBondOrder::Single),
        ],
    }
}

/// Ibuprofen: (CH3)2CH-CH2-C4(Ar)C1-CH(CH3)-CO2H
fn build_ibuprofen() -> PredictMolecule {
    PredictMolecule {
        atoms: vec![
            atom(1, "C", 0, true),   // C1 (propanoic acid side)
            atom(2, "C", 1, true),   // ortho to C1
            atom(3, "C", 1, true),   // ortho to C4
            atom(4, "C", 0, true),   // C4 (isobutyl side)
            atom(5, "C", 1, true),   // ortho to C4
            atom(6, "C", 1, true),   // ortho to C1
            atom(7, "C", 1, false),  // α-CH
            atom(8, "C", 3, false),  // α-CH3
            atom(9, "C", 0, false),  // CO2H C=O
            atom(10, "O", 0, false), // =O
            atom(11, "O", 1, false), // -OH
            atom(12, "C", 2, false), // isobutyl CH2
            atom(13, "C", 1, false), // isobutyl CH
            atom(14, "C", 3, false), // isobutyl CH3 a
            atom(15, "C", 3, false), // isobutyl CH3 b
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Aromatic),
            bond(2, 3, PredictBondOrder::Aromatic),
            bond(3, 4, PredictBondOrder::Aromatic),
            bond(4, 5, PredictBondOrder::Aromatic),
            bond(5, 6, PredictBondOrder::Aromatic),
            bond(6, 1, PredictBondOrder::Aromatic),
            bond(1, 7, PredictBondOrder::Single),
            bond(7, 8, PredictBondOrder::Single),
            bond(7, 9, PredictBondOrder::Single),
            bond(9, 10, PredictBondOrder::Double),
            bond(9, 11, PredictBondOrder::Single),
            bond(4, 12, PredictBondOrder::Single),
            bond(12, 13, PredictBondOrder::Single),
            bond(13, 14, PredictBondOrder::Single),
            bond(13, 15, PredictBondOrder::Single),
        ],
    }
}

/// Acetone: CH3(1)-C(2)(=O3)-CH3(4)
fn build_acetone() -> PredictMolecule {
    PredictMolecule {
        atoms: vec![
            atom_no_h(1, "C", false),
            atom_no_h(2, "C", false),
            atom_no_h(3, "O", false),
            atom_no_h(4, "C", false),
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Single),
            bond(2, 3, PredictBondOrder::Double),
            bond(2, 4, PredictBondOrder::Single),
        ],
    }
}

/// Pyridine: N(1)-C(2)-C(3)-C(4)-C(5)-C(6)
fn build_pyridine() -> PredictMolecule {
    PredictMolecule {
        atoms: vec![
            atom_no_h(1, "N", true),
            atom_no_h(2, "C", true),
            atom_no_h(3, "C", true),
            atom_no_h(4, "C", true),
            atom_no_h(5, "C", true),
            atom_no_h(6, "C", true),
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Aromatic),
            bond(2, 3, PredictBondOrder::Aromatic),
            bond(3, 4, PredictBondOrder::Aromatic),
            bond(4, 5, PredictBondOrder::Aromatic),
            bond(5, 6, PredictBondOrder::Aromatic),
            bond(6, 1, PredictBondOrder::Aromatic),
        ],
    }
}

// ============================================================================
// Literature Accuracy Tests
// ============================================================================

#[test]
fn ethanol_1h_and_13c_shifts_and_implicit_h_inference() {
    let mut mol_inferred = build_ethanol(false);
    assert_eq!(infer_implicit_h(&mol_inferred, 1), 3);
    assert_eq!(infer_implicit_h(&mol_inferred, 2), 2);
    assert_eq!(infer_implicit_h(&mol_inferred, 3), 1);

    let rep_auto = predict_nmr_1d(&mol_inferred);
    populate_implicit_h(&mut mol_inferred);
    let rep_explicit = predict_nmr_1d(&build_ethanol(true));
    assert_eq!(rep_auto, rep_explicit, "auto-inferred H must match explicit implicit_h");

    // 1H: CH3 ~1.2 (t), CH2 ~3.6-3.7 (q), OH ~2.2 (br s)
    let h_me = find_h(&rep_explicit, 1);
    let h_ch2 = find_h(&rep_explicit, 2);
    let h_oh = find_h(&rep_explicit, 3);
    assert!((h_me.shift_ppm - 1.2).abs() < 0.25, "ethanol CH3 got {}", h_me.shift_ppm);
    assert_eq!(h_me.multiplicity_hint, "t");
    assert_eq!(h_me.h_count, 3);

    assert!((h_ch2.shift_ppm - 3.65).abs() < 0.25, "ethanol CH2 got {}", h_ch2.shift_ppm);
    assert_eq!(h_ch2.multiplicity_hint, "q");
    assert_eq!(h_ch2.h_count, 2);

    assert!((h_oh.shift_ppm - 2.2).abs() < 0.5, "ethanol OH got {}", h_oh.shift_ppm);
    assert_eq!(h_oh.multiplicity_hint, "br s");

    // 13C: CH3 ~18 ppm, CH2 ~58 ppm
    let c_me = find_c(&rep_explicit, 1);
    let c_ch2 = find_c(&rep_explicit, 2);
    assert!((c_me.shift_ppm - 18.0).abs() < 2.0, "ethanol 13C CH3 got {}", c_me.shift_ppm);
    assert_eq!(c_me.h_count, 3);
    assert_eq!(c_me.multiplicity_hint, "CH3");
    assert!((c_ch2.shift_ppm - 58.0).abs() < 2.0, "ethanol 13C CH2 got {}", c_ch2.shift_ppm);
    assert_eq!(c_ch2.h_count, 2);
    assert_eq!(c_ch2.multiplicity_hint, "CH2");
}

#[test]
fn phenylacetaldehyde_1h_13c_and_real_bmrb_bmse000427_auto_assign() {
    let mol = build_phenylacetaldehyde();
    let rep = predict_nmr_1d(&mol);

    // 1H: CHO ~9.75, Ar-H ~7.2-7.3, CH2 ~3.6-3.7
    let h_cho = find_h(&rep, 8);
    let h_ch2 = find_h(&rep, 7);
    let h_ar_o = find_h(&rep, 2);
    assert!((h_cho.shift_ppm - 9.75).abs() < 0.25, "CHO got {}", h_cho.shift_ppm);
    assert_eq!(h_cho.multiplicity_hint, "t");
    assert!((h_ch2.shift_ppm - 3.65).abs() < 0.25, "CH2 got {}", h_ch2.shift_ppm);
    assert_eq!(h_ch2.multiplicity_hint, "d");
    assert!((h_ar_o.shift_ppm - 7.25).abs() < 0.25, "Ar-H got {}", h_ar_o.shift_ppm);
    assert_eq!(h_ar_o.multiplicity_hint, "m");

    // 2,6 ortho and 3,5 meta must collapse into equivalent groups of 2H each.
    assert_eq!(find_h(&rep, 2).equivalent_group, find_h(&rep, 6).equivalent_group);
    assert_eq!(find_h(&rep, 3).equivalent_group, find_h(&rep, 5).equivalent_group);

    // 13C: CHO ~200, Ar ~127-134, CH2 ~50-51
    let c_cho = find_c(&rep, 8);
    let c_ch2 = find_c(&rep, 7);
    let c_ipso = find_c(&rep, 1);
    let c_ortho = find_c(&rep, 2);
    let c_para = find_c(&rep, 4);
    assert!((c_cho.shift_ppm - 200.0).abs() < 3.0, "13C CHO got {}", c_cho.shift_ppm);
    assert_eq!(c_cho.h_count, 1);
    assert!((c_ch2.shift_ppm - 50.6).abs() < 3.0, "13C CH2 got {}", c_ch2.shift_ppm);
    assert_eq!(c_ch2.h_count, 2);
    assert_eq!(c_ipso.h_count, 0);
    assert!((126.0..=136.0).contains(&c_ipso.shift_ppm));
    assert!((127.0..=132.0).contains(&c_ortho.shift_ppm));
    assert!((126.0..=130.0).contains(&c_para.shift_ppm));

    // End-to-end auto-assignment on REAL BMRB bmse000427_DEPT135 Bruker FID!
    let dept_exp = Bruker1D::read(bmrb_dir("bmse000427_DEPT135")).expect("read bmse000427_DEPT135");
    let recipe = DspRecipe1D::for_experiment(&dept_exp);
    let mut pipe = Pipeline1D::new();
    let proc = pipe.process_bruker(&dept_exp, &recipe).expect("process DEPT135");
    let cfg = MultipletConfig::for_experiment(&dept_exp.acqus.nuc1, &dept_exp.acqus.pulprog);
    let dept_mults = analyze_multiplets(
        &proc.real,
        proc.offset_ppm,
        proc.sw_hz,
        proc.sf_mhz,
        &dept_exp.acqus.solvent,
        &cfg,
    );
    assert!(!dept_mults.is_empty(), "bmse000427_DEPT135 should yield multiplets");

    let dept_assignments = auto_assign_multiplets(&rep, &dept_mults, "13C", true);
    assert!(!dept_assignments.is_empty(), "DEPT-135 auto-assign must produce matches");

    // The inverted CH2 peak at ~57.05 ppm MUST be assigned strictly to atom 7 (benzylic CH2)!
    let ch2_match = dept_assignments
        .iter()
        .find(|s| s.atom_ids == vec![7])
        .unwrap_or_else(|| {
            panic!(
                "DEPT-135 failed to assign CH2 atom 7! mults={dept_mults:?}\nassigns={dept_assignments:?}"
            )
        });
    assert!(
        (ch2_match.multiplet_center_ppm - 57.051).abs() < 0.15,
        "expected atom 7 matched to 57.051 ppm CH2 peak, got {}",
        ch2_match.multiplet_center_ppm
    );
    assert!(
        ch2_match.rationale.contains("DEPT-135 CH2 inverted"),
        "expected DEPT-135 CH2 rationale, got: {}",
        ch2_match.rationale
    );
    // Quaternary ipso C1 (atom 1) must NEVER be assigned in DEPT-135!
    assert!(
        dept_assignments.iter().all(|s| !s.atom_ids.contains(&1)),
        "quaternary C1 leaked into DEPT-135 assignments: {dept_assignments:?}"
    );

    // End-to-end auto-assignment on REAL BMRB bmse000427_1H Bruker FID!
    let h1_exp = Bruker1D::read(bmrb_dir("bmse000427_1H")).expect("read bmse000427_1H");
    let h1_proc = pipe.process_bruker(&h1_exp, &DspRecipe1D::default()).expect("process 1H");
    let h1_cfg = MultipletConfig {
        expected_total_h: Some(8.0),
        ..MultipletConfig::default()
    };
    let h1_mults = analyze_multiplets(
        &h1_proc.real,
        h1_proc.offset_ppm,
        h1_proc.sw_hz,
        h1_proc.sf_mhz,
        &h1_exp.acqus.solvent,
        &h1_cfg,
    );
    let h1_assigns = auto_assign_multiplets(&rep, &h1_mults, "1H", false);
    assert!(!h1_assigns.is_empty(), "bmse000427_1H auto-assign must match real peaks");
    assert!(
        h1_assigns.iter().any(|s| (7.0..=7.6).contains(&s.multiplet_center_ppm)),
        "expected aromatic 1H assignment in 7.0..7.6 ppm, got {h1_assigns:?}"
    );
}

#[test]
fn four_bromoanisole_accuracy_symmetry_and_kekule_invariance() {
    let rep_arom = predict_nmr_1d(&build_4_bromoanisole(false));
    let rep_kek = predict_nmr_1d(&build_4_bromoanisole(true));

    // Kekulé and aromatic representations must produce identical chemical shifts and groupings!
    assert_eq!(rep_arom.proton_shifts.len(), rep_kek.proton_shifts.len());
    for (a, k) in rep_arom.proton_shifts.iter().zip(&rep_kek.proton_shifts) {
        assert!((a.shift_ppm - k.shift_ppm).abs() < 1e-6);
    }
    for (a, k) in rep_arom.carbon_shifts.iter().zip(&rep_kek.carbon_shifts) {
        assert!((a.shift_ppm - k.shift_ppm).abs() < 1e-6);
    }

    // 1H: OMe ~3.8 (s, 3H), ortho-OMe ~6.7-6.8 (d, 2H), ortho-Br ~7.35-7.4 (d, 2H)
    assert_eq!(rep_arom.grouped_proton_signals.len(), 3, "4-bromoanisole has 3 unique 1H groups");
    let h_ome = find_h(&rep_arom, 8);
    let h_o_ome = find_h(&rep_arom, 2);
    let h_o_br = find_h(&rep_arom, 3);
    assert!((h_ome.shift_ppm - 3.78).abs() < 0.20, "OMe got {}", h_ome.shift_ppm);
    assert_eq!(h_ome.multiplicity_hint, "s");
    assert!((h_o_ome.shift_ppm - 6.78).abs() < 0.20, "ortho-OMe got {}", h_o_ome.shift_ppm);
    assert_eq!(h_o_ome.multiplicity_hint, "d");
    assert!((h_o_br.shift_ppm - 7.37).abs() < 0.20, "ortho-Br got {}", h_o_br.shift_ppm);
    assert_eq!(h_o_br.multiplicity_hint, "d");
    assert_eq!(h_o_ome.equivalent_group, find_h(&rep_arom, 6).equivalent_group);
    assert_eq!(h_o_br.equivalent_group, find_h(&rep_arom, 5).equivalent_group);

    // 13C: OMe ~55.5, C-OMe ~158-160, C-Br ~113-116, C2/6 ~115.8, C3/5 ~132.9
    let c_ome = find_c(&rep_arom, 8);
    let c_ipso_ome = find_c(&rep_arom, 1);
    let c_ipso_br = find_c(&rep_arom, 4);
    let c_o_ome = find_c(&rep_arom, 2);
    let c_o_br = find_c(&rep_arom, 3);
    assert!((c_ome.shift_ppm - 55.5).abs() < 1.5, "13C OMe got {}", c_ome.shift_ppm);
    assert!((c_ipso_ome.shift_ppm - 158.8).abs() < 2.5, "13C C-OMe got {}", c_ipso_ome.shift_ppm);
    assert!((c_ipso_br.shift_ppm - 113.0).abs() < 3.5, "13C C-Br got {}", c_ipso_br.shift_ppm);
    assert!((c_o_ome.shift_ppm - 115.8).abs() < 2.0, "13C C2/6 got {}", c_o_ome.shift_ppm);
    assert!((c_o_br.shift_ppm - 132.3).abs() < 2.0, "13C C3/5 got {}", c_o_br.shift_ppm);
}

#[test]
fn aspirin_1h_and_13c_literature_accuracy() {
    let rep = predict_nmr_1d(&build_aspirin());

    // 1H: CH3 ~2.3, Ar-H 7.1-8.15, CO2H ~11.5
    let h_me = find_h(&rep, 13);
    let h_co2h = find_h(&rep, 9);
    let h_c3 = find_h(&rep, 3); // ortho to OAc (~7.11)
    let h_c6 = find_h(&rep, 6); // ortho to CO2H (~8.12)
    assert!((h_me.shift_ppm - 2.30).abs() < 0.25, "Aspirin CH3 got {}", h_me.shift_ppm);
    assert_eq!(h_me.multiplicity_hint, "s");
    assert!((h_co2h.shift_ppm - 11.5).abs() < 0.5, "Aspirin CO2H got {}", h_co2h.shift_ppm);
    assert_eq!(h_co2h.multiplicity_hint, "br s");
    assert!((h_c3.shift_ppm - 7.12).abs() < 0.25, "Aspirin H3 got {}", h_c3.shift_ppm);
    assert!((h_c6.shift_ppm - 8.12).abs() < 0.25, "Aspirin H6 got {}", h_c6.shift_ppm);

    // 13C: ester & acid C=O ~170, acetate CH3 ~21
    let c_acid = find_c(&rep, 7);
    let c_ester = find_c(&rep, 11);
    let c_me = find_c(&rep, 13);
    assert!((c_acid.shift_ppm - 170.5).abs() < 3.5, "Aspirin CO2H C=O got {}", c_acid.shift_ppm);
    assert!((c_ester.shift_ppm - 170.0).abs() < 3.0, "Aspirin OAc C=O got {}", c_ester.shift_ppm);
    assert!((c_me.shift_ppm - 21.0).abs() < 2.0, "Aspirin CH3 got {}", c_me.shift_ppm);
}

#[test]
fn ibuprofen_acetone_and_pyridine_accuracy() {
    // Ibuprofen
    let ibu = predict_nmr_1d(&build_ibuprofen());
    assert!((find_h(&ibu, 14).shift_ppm - 0.90).abs() < 0.20, "ibu iBu CH3");
    assert_eq!(find_h(&ibu, 14).equivalent_group, find_h(&ibu, 15).equivalent_group);
    let ibu_me_grp = ibu
        .grouped_proton_signals
        .iter()
        .find(|g| g.atom_ids == vec![14, 15])
        .expect("ibuprofen 6H iBu methyl group");
    assert_eq!(ibu_me_grp.total_h, 6);
    assert_eq!(ibu_me_grp.multiplicity_hint, "d");

    assert!((find_h(&ibu, 8).shift_ppm - 1.50).abs() < 0.20, "ibu α-CH3");
    assert!((find_h(&ibu, 13).shift_ppm - 1.85).abs() < 0.25, "ibu iBu CH");
    assert!((find_h(&ibu, 12).shift_ppm - 2.50).abs() < 0.30, "ibu benzylic CH2");
    assert!((find_h(&ibu, 7).shift_ppm - 3.72).abs() < 0.30, "ibu α-CH");
    assert!((find_h(&ibu, 2).shift_ppm - 7.18).abs() < 0.25, "ibu Ar-H");
    assert!((find_h(&ibu, 11).shift_ppm - 11.5).abs() < 0.5, "ibu CO2H");
    assert!((find_c(&ibu, 9).shift_ppm - 180.0).abs() < 3.0, "ibu 13C CO2H");
    assert!((find_c(&ibu, 8).shift_ppm - 18.1).abs() < 2.5, "ibu 13C α-CH3");
    assert!((find_c(&ibu, 12).shift_ppm - 45.0).abs() < 3.5, "ibu 13C CH2");

    // Acetone
    let ace = predict_nmr_1d(&build_acetone());
    assert_eq!(ace.grouped_proton_signals.len(), 1, "acetone must collapse into single 6H signal");
    assert_eq!(ace.grouped_proton_signals[0].total_h, 6);
    assert_eq!(ace.grouped_proton_signals[0].multiplicity_hint, "s");
    assert!((ace.grouped_proton_signals[0].shift_ppm - 2.12).abs() < 0.20);
    assert!((find_c(&ace, 2).shift_ppm - 206.7).abs() < 3.0, "acetone C=O");
    assert!((find_c(&ace, 1).shift_ppm - 30.8).abs() < 2.5, "acetone CH3");

    // Pyridine
    let pyr = predict_nmr_1d(&build_pyridine());
    assert_eq!(pyr.grouped_proton_signals.len(), 3, "pyridine has 3 unique 1H groups (α, β, γ)");
    assert!((find_h(&pyr, 2).shift_ppm - 8.60).abs() < 0.20, "pyridine α-H");
    assert!((find_h(&pyr, 3).shift_ppm - 7.28).abs() < 0.20, "pyridine β-H");
    assert!((find_h(&pyr, 4).shift_ppm - 7.68).abs() < 0.20, "pyridine γ-H");
    assert!((find_c(&pyr, 2).shift_ppm - 149.8).abs() < 2.0, "pyridine α-C");
    assert!((find_c(&pyr, 3).shift_ppm - 123.8).abs() < 2.0, "pyridine β-C");
    assert!((find_c(&pyr, 4).shift_ppm - 135.9).abs() < 2.0, "pyridine γ-C");
}

#[test]
fn heteroaromatics_alkenes_and_alkynes_sanity() {
    // Furan: O(1)-C(2)=C(3)-C(4)=C(5)
    let furan = PredictMolecule {
        atoms: vec![
            atom_no_h(1, "O", false),
            atom_no_h(2, "C", false),
            atom_no_h(3, "C", false),
            atom_no_h(4, "C", false),
            atom_no_h(5, "C", false),
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Single),
            bond(2, 3, PredictBondOrder::Double),
            bond(3, 4, PredictBondOrder::Single),
            bond(4, 5, PredictBondOrder::Double),
            bond(5, 1, PredictBondOrder::Single),
        ],
    };
    let rf = predict_nmr_1d(&furan);
    assert!((find_h(&rf, 2).shift_ppm - 7.42).abs() < 0.20, "furan α-H");
    assert!((find_h(&rf, 3).shift_ppm - 6.37).abs() < 0.20, "furan β-H");
    assert!((find_c(&rf, 2).shift_ppm - 142.8).abs() < 2.0, "furan α-C");
    assert!((find_c(&rf, 3).shift_ppm - 109.6).abs() < 2.0, "furan β-C");

    // Phenylacetylene: Ph(1..6)-C(7)≡CH(8)
    let pa = PredictMolecule {
        atoms: vec![
            atom_no_h(1, "C", true),
            atom_no_h(2, "C", true),
            atom_no_h(3, "C", true),
            atom_no_h(4, "C", true),
            atom_no_h(5, "C", true),
            atom_no_h(6, "C", true),
            atom_no_h(7, "C", false),
            atom_no_h(8, "C", false),
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Aromatic),
            bond(2, 3, PredictBondOrder::Aromatic),
            bond(3, 4, PredictBondOrder::Aromatic),
            bond(4, 5, PredictBondOrder::Aromatic),
            bond(5, 6, PredictBondOrder::Aromatic),
            bond(6, 1, PredictBondOrder::Aromatic),
            bond(1, 7, PredictBondOrder::Single),
            bond(7, 8, PredictBondOrder::Triple),
        ],
    };
    let rpa = predict_nmr_1d(&pa);
    assert!((find_h(&rpa, 8).shift_ppm - 3.08).abs() < 0.20, "phenylacetylene ≡CH");
    assert!((find_c(&rpa, 8).shift_ppm - 77.2).abs() < 3.0, "phenylacetylene 13C ≡CH");
    assert!((find_c(&rpa, 7).shift_ppm - 83.5).abs() < 3.0, "phenylacetylene 13C ≡C-");
}

// ============================================================================
// Hungarian Auto-Assignment Tests
// ============================================================================

#[test]
fn hungarian_auto_assign_optimal_1_to_1_and_outlier_filtering() {
    // 4-Bromoanisole synthetic experimental 1H spectrum + 1 far impurity peak (0.05 ppm)
    let rep = predict_nmr_1d(&build_4_bromoanisole(false));
    let mults = vec![
        make_multiplet("M1", 7.38, Some(2.0), "d", 200.0), // ortho-Br
        make_multiplet("M2", 6.79, Some(2.0), "d", 200.0), // ortho-OMe
        make_multiplet("M3", 3.77, Some(3.0), "s", 300.0), // OMe
        make_multiplet("M4", 0.05, Some(1.0), "s", 50.0),  // TMS / grease outlier (>2.5 ppm away)
    ];

    let assigns = auto_assign_multiplets(&rep, &mults, "1H", false);
    assert_eq!(assigns.len(), 3, "outlier M4 must be filtered out: {assigns:?}");

    // M1 (7.38) -> atoms [3, 5] (ortho-Br)
    assert_eq!(assigns[0].multiplet_index, 0);
    assert_eq!(assigns[0].atom_ids, vec![3, 5]);
    assert!(assigns[0].confidence > 0.90);

    // M2 (6.79) -> atoms [2, 6] (ortho-OMe)
    assert_eq!(assigns[1].multiplet_index, 1);
    assert_eq!(assigns[1].atom_ids, vec![2, 6]);
    assert!(assigns[1].confidence > 0.90);

    // M3 (3.77) -> atom [8] (OMe)
    assert_eq!(assigns[2].multiplet_index, 2);
    assert_eq!(assigns[2].atom_ids, vec![8]);
    assert!(assigns[2].confidence > 0.95);
    assert!(assigns[2].rationale.contains("3H integral match"));
}

#[test]
fn hungarian_dept135_polarity_strictly_enforced() {
    // Ethanol 13C: CH2 predicted ~57.8 ppm, CH3 predicted ~17.3 ppm.
    // Give a synthetic DEPT-135 where a POSITIVE (CH/CH3) peak sits at 42.0 ppm (closer to CH2!)
    // and an INVERTED (CH2) peak sits at 46.0 ppm:
    // DEPT-135 polarity MUST still assign inverted M1 -> CH2 (atom 2) and positive M0 -> CH3 (atom 1)!
    let rep = predict_nmr_1d(&build_ethanol(true));
    let dept_mults = vec![
        make_multiplet("M0", 35.0, None, "s", 100.0),          // positive CH/CH3
        make_multiplet("M1", 52.0, None, "CH2 (inv)", -120.0), // negative CH2
    ];
    let assigns = auto_assign_multiplets(&rep, &dept_mults, "13C", true);
    assert_eq!(assigns.len(), 2);
    assert_eq!(assigns[0].multiplet_index, 0);
    assert_eq!(assigns[0].atom_ids, vec![1], "positive peak must map to CH3");
    assert_eq!(assigns[1].multiplet_index, 1);
    assert_eq!(assigns[1].atom_ids, vec![2], "inverted peak must map to CH2");

    // If ONLY a positive peak exists near CH2 (58.0 ppm) and no CH/CH3 predicted within 25 ppm,
    // DEPT-135 must reject the polarity-contradicting match rather than misassigning CH2!
    let contradicting = vec![make_multiplet("M0", 58.0, None, "s", 100.0)];
    let empty_or_no_ch2 = auto_assign_multiplets(&rep, &contradicting, "13C", true);
    assert!(
        empty_or_no_ch2.iter().all(|s| s.atom_ids != vec![2]),
        "positive DEPT-135 peak must never be assigned to CH2: {empty_or_no_ch2:?}"
    );
}

#[test]
fn empty_and_degenerate_inputs_handled_gracefully() {
    let empty_mol = PredictMolecule {
        atoms: Vec::new(),
        bonds: Vec::new(),
    };
    let empty_rep = predict_nmr_1d(&empty_mol);
    assert!(empty_rep.proton_shifts.is_empty());
    assert!(empty_rep.carbon_shifts.is_empty());
    assert!(empty_rep.grouped_proton_signals.is_empty());

    let mult = make_multiplet("M1", 7.25, Some(1.0), "s", 100.0);
    assert!(auto_assign_multiplets(&empty_rep, &[mult], "1H", false).is_empty());

    let eth_rep = predict_nmr_1d(&build_ethanol(true));
    assert!(auto_assign_multiplets(&eth_rep, &[], "1H", false).is_empty());
    assert!(auto_assign_multiplets(&eth_rep, &[], "13C", true).is_empty());

    let nan_mult = make_multiplet("M_nan", f64::NAN, Some(f64::NAN), "s", 0.0);
    assert!(auto_assign_multiplets(&eth_rep, &[nan_mult], "1H", false).is_empty());
}

#[test]
fn hungarian_beats_greedy_on_asymmetric_shift_and_integral_cost() {
    use nmr_dsp::predict::GroupedPredictedSignal;

    // Classic non-greedy case:
    // Predicted A = 2.00 ppm (3H, s), Predicted B = 3.00 ppm (1H, q)
    // Experimental M0 = 2.40 ppm (1H, q), Experimental M1 = 2.60 ppm (3H, s)
    // Even though M0 is slightly closer to A (0.40 vs 0.60) and M1 is slightly closer to B
    // (0.40 vs 0.60), the integral (3H vs 1H) + multiplicity (s vs q) makes global assignment
    // M0 -> B and M1 -> A strictly optimal!
    let synthetic_rep = NmrPredictionReport {
        proton_shifts: Vec::new(),
        carbon_shifts: Vec::new(),
        grouped_proton_signals: vec![
            GroupedPredictedSignal {
                equivalent_group: 1,
                atom_ids: vec![10],
                total_h: 3,
                shift_ppm: 2.00,
                uncertainty_ppm: 0.25,
                multiplicity_hint: "s".to_string(),
                environment: "Methyl CH3".to_string(),
            },
            GroupedPredictedSignal {
                equivalent_group: 2,
                atom_ids: vec![20],
                total_h: 1,
                shift_ppm: 3.00,
                uncertainty_ppm: 0.25,
                multiplicity_hint: "q".to_string(),
                environment: "Methine CH".to_string(),
            },
        ],
    };

    let mults = vec![
        make_multiplet("M0", 2.40, Some(1.0), "q", 100.0),
        make_multiplet("M1", 2.60, Some(3.0), "s", 300.0),
    ];

    let assigns = auto_assign_multiplets(&synthetic_rep, &mults, "1H", false);
    assert_eq!(assigns.len(), 2);
    assert_eq!(assigns[0].atom_ids, vec![20], "M0 (1H, q) must assign globally to B (atom 20)");
    assert_eq!(assigns[1].atom_ids, vec![10], "M1 (3H, s) must assign globally to A (atom 10)");
}

// ============================================================================
// Wave 3 Regression Tests (P0-1, P1-1, P1-2)
// ============================================================================

#[test]
fn saturated_carbocycles_predict_without_stack_overflow() {
    // Cyclohexane (C6H12)
    let cyclohexane = PredictMolecule {
        atoms: (1..=6).map(|id| atom_no_h(id, "C", false)).collect(),
        bonds: vec![
            bond(1, 2, PredictBondOrder::Single),
            bond(2, 3, PredictBondOrder::Single),
            bond(3, 4, PredictBondOrder::Single),
            bond(4, 5, PredictBondOrder::Single),
            bond(5, 6, PredictBondOrder::Single),
            bond(6, 1, PredictBondOrder::Single),
        ],
    };
    let cyc6 = predict_nmr_1d(&cyclohexane);
    assert_eq!(cyc6.proton_shifts.len(), 6);
    assert_eq!(cyc6.carbon_shifts.len(), 6);
    assert_eq!(cyc6.grouped_proton_signals.len(), 1, "cyclohexane has 1 equivalent 1H signal");
    assert_eq!(cyc6.grouped_proton_signals[0].total_h, 12);
    assert!((0.8..=2.0).contains(&cyc6.grouped_proton_signals[0].shift_ppm));
    assert!((15.0..=35.0).contains(&cyc6.carbon_shifts[0].shift_ppm));

    // Cyclopentane (C5H10)
    let cyclopentane = PredictMolecule {
        atoms: (1..=5).map(|id| atom_no_h(id, "C", false)).collect(),
        bonds: vec![
            bond(1, 2, PredictBondOrder::Single),
            bond(2, 3, PredictBondOrder::Single),
            bond(3, 4, PredictBondOrder::Single),
            bond(4, 5, PredictBondOrder::Single),
            bond(5, 1, PredictBondOrder::Single),
        ],
    };
    let cyc5 = predict_nmr_1d(&cyclopentane);
    assert_eq!(cyc5.proton_shifts.len(), 5);
    assert_eq!(cyc5.carbon_shifts.len(), 5);
    assert_eq!(cyc5.grouped_proton_signals.len(), 1);
    assert_eq!(cyc5.grouped_proton_signals[0].total_h, 10);

    // Adamantane (C10H16): 4 bridgehead CH (1,3,5,7) + 6 methylene CH2 (2,4,6,8,9,10)
    let adamantane = PredictMolecule {
        atoms: (1..=10).map(|id| atom_no_h(id, "C", false)).collect(),
        bonds: vec![
            bond(1, 2, PredictBondOrder::Single),
            bond(2, 3, PredictBondOrder::Single),
            bond(3, 4, PredictBondOrder::Single),
            bond(4, 5, PredictBondOrder::Single),
            bond(5, 6, PredictBondOrder::Single),
            bond(6, 1, PredictBondOrder::Single),
            bond(1, 8, PredictBondOrder::Single),
            bond(8, 7, PredictBondOrder::Single),
            bond(3, 9, PredictBondOrder::Single),
            bond(9, 7, PredictBondOrder::Single),
            bond(5, 10, PredictBondOrder::Single),
            bond(10, 7, PredictBondOrder::Single),
        ],
    };
    let adam = predict_nmr_1d(&adamantane);
    assert_eq!(adam.proton_shifts.len(), 10);
    assert_eq!(adam.carbon_shifts.len(), 10);
    assert_eq!(adam.grouped_proton_signals.len(), 2, "adamantane has 2 unique 1H groups (CH and CH2)");
    let total_adam_h: u8 = adam.grouped_proton_signals.iter().map(|g| g.total_h).sum();
    assert_eq!(total_adam_h, 16);

    // Norbornane (C7H12): bicyclo[2.2.1]heptane
    let norbornane = PredictMolecule {
        atoms: (1..=7).map(|id| atom_no_h(id, "C", false)).collect(),
        bonds: vec![
            bond(1, 2, PredictBondOrder::Single),
            bond(2, 3, PredictBondOrder::Single),
            bond(3, 4, PredictBondOrder::Single),
            bond(4, 5, PredictBondOrder::Single),
            bond(5, 6, PredictBondOrder::Single),
            bond(6, 1, PredictBondOrder::Single),
            bond(1, 7, PredictBondOrder::Single),
            bond(7, 4, PredictBondOrder::Single),
        ],
    };
    let norb = predict_nmr_1d(&norbornane);
    assert_eq!(norb.proton_shifts.len(), 7);
    assert_eq!(norb.carbon_shifts.len(), 7);
    let total_norb_h: u8 = norb.grouped_proton_signals.iter().map(|g| g.total_h).sum();
    assert_eq!(total_norb_h, 12);
}

#[test]
fn explicit_wedged_h_and_deuterium_tritium_handling() {
    // 1. Chiral 2-butanol with ONE explicit wedged H on C2 (atom 5) and implicit_h=0 on all atoms.
    //    All other heavy atoms MUST still infer their implicit H counts!
    let chiral_2_butanol = PredictMolecule {
        atoms: vec![
            atom_no_h(1, "C", false), // CH3
            atom_no_h(2, "C", false), // CH(OH)(H_explicit)
            atom_no_h(3, "C", false), // CH2
            atom_no_h(4, "C", false), // CH3
            atom_no_h(5, "O", false), // OH
            atom_no_h(6, "H", false), // explicit wedged H on C2
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Single),
            bond(2, 3, PredictBondOrder::Single),
            bond(3, 4, PredictBondOrder::Single),
            bond(2, 5, PredictBondOrder::Single),
            bond(2, 6, PredictBondOrder::Single),
        ],
    };
    let rep_chiral = predict_nmr_1d(&chiral_2_butanol);
    assert_eq!(find_h(&rep_chiral, 1).h_count, 3, "C1 CH3 must infer 3H");
    assert_eq!(find_h(&rep_chiral, 2).h_count, 1, "C2 chiral CH must have exactly 1H");
    assert_eq!(find_h(&rep_chiral, 3).h_count, 2, "C3 CH2 must infer 2H");
    assert_eq!(find_h(&rep_chiral, 4).h_count, 3, "C4 CH3 must infer 3H");
    assert_eq!(find_h(&rep_chiral, 5).h_count, 1, "O must infer 1H");
    assert_eq!(find_c(&rep_chiral, 2).h_count, 1);

    // 2. CDCl3: D occupies valence without contributing to 1H or DEPT-135 h_count!
    let cdcl3 = PredictMolecule {
        atoms: vec![
            atom_no_h(1, "C", false),
            atom_no_h(2, "D", false),
            atom_no_h(3, "Cl", false),
            atom_no_h(4, "Cl", false),
            atom_no_h(5, "Cl", false),
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Single),
            bond(1, 3, PredictBondOrder::Single),
            bond(1, 4, PredictBondOrder::Single),
            bond(1, 5, PredictBondOrder::Single),
        ],
    };
    let rep_cdcl3 = predict_nmr_1d(&cdcl3);
    assert!(rep_cdcl3.proton_shifts.is_empty(), "CDCl3 must have 0 1H shifts");
    assert_eq!(find_c(&rep_cdcl3, 1).h_count, 0, "CDCl3 carbon must have h_count=0");
    let dept_peak = vec![make_multiplet("M1", 77.2, None, "s", 100.0)];
    assert!(
        auto_assign_multiplets(&rep_cdcl3, &dept_peak, "13C", true).is_empty(),
        "CDCl3 carbon (h_count=0) must be excluded from DEPT-135"
    );

    // 3. Ph-CH2-CD3: CD3 has h_count=0 (no 1H signal, no splitting on CH2, excluded from DEPT-135),
    //    while Ph and CH2 still infer all protium hydrogens!
    let ph_ch2_cd3 = PredictMolecule {
        atoms: vec![
            atom_no_h(1, "C", true),
            atom_no_h(2, "C", true),
            atom_no_h(3, "C", true),
            atom_no_h(4, "C", true),
            atom_no_h(5, "C", true),
            atom_no_h(6, "C", true),
            atom_no_h(7, "C", false),  // CH2
            atom_no_h(8, "C", false),  // CD3
            atom_no_h(9, "D", false),
            atom_no_h(10, "D", false),
            atom_no_h(11, "T", false), // also verify T behaves identically to D
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Aromatic),
            bond(2, 3, PredictBondOrder::Aromatic),
            bond(3, 4, PredictBondOrder::Aromatic),
            bond(4, 5, PredictBondOrder::Aromatic),
            bond(5, 6, PredictBondOrder::Aromatic),
            bond(6, 1, PredictBondOrder::Aromatic),
            bond(1, 7, PredictBondOrder::Single),
            bond(7, 8, PredictBondOrder::Single),
            bond(8, 9, PredictBondOrder::Single),
            bond(8, 10, PredictBondOrder::Single),
            bond(8, 11, PredictBondOrder::Single),
        ],
    };
    let rep_deut = predict_nmr_1d(&ph_ch2_cd3);
    assert!(
        rep_deut.proton_shifts.iter().all(|s| s.atom_id != 8),
        "CD2T carbon must not produce a 1H signal"
    );
    assert_eq!(find_c(&rep_deut, 8).h_count, 0, "CD2T carbon must have h_count=0");
    let ch2 = find_h(&rep_deut, 7);
    assert_eq!(ch2.h_count, 2, "benzylic CH2 must still infer 2H");
    assert_eq!(ch2.multiplicity_hint, "s", "CH2 next to CD3 has 0 vicinal 1H -> singlet");
    let ar_h_total: u8 = rep_deut
        .proton_shifts
        .iter()
        .filter(|s| (1..=6).contains(&s.atom_id))
        .map(|s| s.h_count)
        .sum();
    assert_eq!(ar_h_total, 5, "phenyl ring must infer 5 aromatic H");
}

#[test]
fn auto_assign_nucleus_guard_and_dept135_rejection() {
    let rep = predict_nmr_1d(&build_ethanol(true));
    let h_mults = vec![
        make_multiplet("M1", 3.65, Some(2.0), "q", 200.0),
        make_multiplet("M2", 1.20, Some(3.0), "t", 300.0),
    ];

    // Unsupported nuclei must return empty Vec instead of silently assigning as 1H!
    for bad_nuc in ["19F", "31P", "15N", "11B", "2H", ""] {
        assert!(
            auto_assign_multiplets(&rep, &h_mults, bad_nuc, false).is_empty(),
            "unsupported nucleus {bad_nuc:?} must return empty assignments"
        );
        assert!(
            auto_assign_multiplets(&rep, &h_mults, bad_nuc, true).is_empty(),
            "unsupported nucleus {bad_nuc:?} with DEPT-135 must return empty"
        );
    }

    // is_dept135=true with 1H nucleus must be rejected!
    assert!(
        auto_assign_multiplets(&rep, &h_mults, "1H", true).is_empty(),
        "DEPT-135 must be rejected for 1H nucleus"
    );
    assert!(
        auto_assign_multiplets(&rep, &h_mults, "<1H>", true).is_empty(),
        "DEPT-135 must be rejected for <1H> nucleus"
    );

    // Valid 1H and 13C nucleus strings still work.
    assert_eq!(auto_assign_multiplets(&rep, &h_mults, "1H", false).len(), 2);
    assert_eq!(auto_assign_multiplets(&rep, &h_mults, "<1H>", false).len(), 2);
    assert_eq!(auto_assign_multiplets(&rep, &h_mults, "^1H", false).len(), 2);
    assert_eq!(auto_assign_multiplets(&rep, &h_mults, "H1", false).len(), 2);
}

// ============================================================================
// Launch-Eve Fix-4 Regression Tests (AR-6 P0-4, P1-1)
// ============================================================================

#[test]
fn kekule_pyridine_and_4_bromoanisole_preserve_exact_symmetry_groups() {
    // Kekulé pyridine: N1=C2-C3=C4-C5=C6-N1 (all is_aromatic = false)
    let kekule_pyridine = PredictMolecule {
        atoms: vec![
            atom_no_h(1, "N", false),
            atom_no_h(2, "C", false),
            atom_no_h(3, "C", false),
            atom_no_h(4, "C", false),
            atom_no_h(5, "C", false),
            atom_no_h(6, "C", false),
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Double),
            bond(2, 3, PredictBondOrder::Single),
            bond(3, 4, PredictBondOrder::Double),
            bond(4, 5, PredictBondOrder::Single),
            bond(5, 6, PredictBondOrder::Double),
            bond(6, 1, PredictBondOrder::Single),
        ],
    };
    let rep_pyr_kek = predict_nmr_1d(&kekule_pyridine);
    let rep_pyr_arom = predict_nmr_1d(&build_pyridine());
    assert_eq!(
        rep_pyr_kek.grouped_proton_signals.len(),
        3,
        "Kekulé pyridine must yield 3 equivalent 1H groups (2H, 1H, 2H), got: {:?}",
        rep_pyr_kek.grouped_proton_signals
    );
    let mut pyr_counts: Vec<u8> =
        rep_pyr_kek.grouped_proton_signals.iter().map(|g| g.total_h).collect();
    pyr_counts.sort_unstable();
    assert_eq!(pyr_counts, vec![1, 2, 2]);
    assert_eq!(
        find_h(&rep_pyr_kek, 2).equivalent_group,
        find_h(&rep_pyr_kek, 6).equivalent_group
    );
    assert_eq!(
        find_h(&rep_pyr_kek, 3).equivalent_group,
        find_h(&rep_pyr_kek, 5).equivalent_group
    );
    assert_eq!(rep_pyr_kek.grouped_proton_signals, rep_pyr_arom.grouped_proton_signals);

    // Kekulé 4-bromoanisole must also yield 3 groups (2H, 2H, 3H) matching aromatic form!
    let rep_ba_kek = predict_nmr_1d(&build_4_bromoanisole(true));
    let rep_ba_arom = predict_nmr_1d(&build_4_bromoanisole(false));
    assert_eq!(
        rep_ba_kek.grouped_proton_signals.len(),
        3,
        "Kekulé 4-bromoanisole must yield 3 equivalent 1H groups (2H, 2H, 3H), got: {:?}",
        rep_ba_kek.grouped_proton_signals
    );
    let mut ba_counts: Vec<u8> =
        rep_ba_kek.grouped_proton_signals.iter().map(|g| g.total_h).collect();
    ba_counts.sort_unstable();
    assert_eq!(ba_counts, vec![2, 2, 3]);
    assert_eq!(rep_ba_kek.grouped_proton_signals, rep_ba_arom.grouped_proton_signals);
}

#[test]
fn formamide_formate_imine_polyhalo_and_orthoformate_shifts() {
    // 1. DMF (HCON(CH3)2): formamide 13C C=O ~162.5 ppm (not aldehyde ~200 ppm)
    let dmf = PredictMolecule {
        atoms: vec![
            atom_no_h(1, "C", false), // CHO
            atom_no_h(2, "O", false), // =O
            atom_no_h(3, "N", false),
            atom_no_h(4, "C", false),
            atom_no_h(5, "C", false),
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Double),
            bond(1, 3, PredictBondOrder::Single),
            bond(3, 4, PredictBondOrder::Single),
            bond(3, 5, PredictBondOrder::Single),
        ],
    };
    let r_dmf = predict_nmr_1d(&dmf);
    assert!((find_c(&r_dmf, 1).shift_ppm - 162.5).abs() < 1.5, "DMF C=O: {:?}", find_c(&r_dmf, 1));
    assert!((find_h(&r_dmf, 1).shift_ppm - 8.02).abs() < 0.2, "DMF CHO: {:?}", find_h(&r_dmf, 1));

    // 2. Methyl formate (HCOOCH3): formate ester 13C C=O ~161.5 ppm
    let me_formate = PredictMolecule {
        atoms: vec![
            atom_no_h(1, "C", false),
            atom_no_h(2, "O", false),
            atom_no_h(3, "O", false),
            atom_no_h(4, "C", false),
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Double),
            bond(1, 3, PredictBondOrder::Single),
            bond(3, 4, PredictBondOrder::Single),
        ],
    };
    let r_mf = predict_nmr_1d(&me_formate);
    assert!((find_c(&r_mf, 1).shift_ppm - 161.5).abs() < 1.5, "Formate C=O: {:?}", find_c(&r_mf, 1));

    // 3. Formic acid (HCOOH): 13C C=O ~166.0 ppm
    let formic = PredictMolecule {
        atoms: vec![
            atom_no_h(1, "C", false),
            atom_no_h(2, "O", false),
            atom_no_h(3, "O", false),
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Double),
            bond(1, 3, PredictBondOrder::Single),
        ],
    };
    let r_fa = predict_nmr_1d(&formic);
    assert!((find_c(&r_fa, 1).shift_ppm - 166.0).abs() < 1.5, "Formic acid C=O: {:?}", find_c(&r_fa, 1));

    // 4. Aryl imine (Ph-CH=N-Me) -> ~8.25 ppm & alkyl imine (Me-CH=N-Me) -> ~7.75 ppm
    let aryl_imine = PredictMolecule {
        atoms: vec![
            atom_no_h(1, "C", true),
            atom_no_h(2, "C", true),
            atom_no_h(3, "C", true),
            atom_no_h(4, "C", true),
            atom_no_h(5, "C", true),
            atom_no_h(6, "C", true),
            atom_no_h(7, "C", false), // CH=N
            atom_no_h(8, "N", false),
            atom_no_h(9, "C", false),
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Aromatic),
            bond(2, 3, PredictBondOrder::Aromatic),
            bond(3, 4, PredictBondOrder::Aromatic),
            bond(4, 5, PredictBondOrder::Aromatic),
            bond(5, 6, PredictBondOrder::Aromatic),
            bond(6, 1, PredictBondOrder::Aromatic),
            bond(1, 7, PredictBondOrder::Single),
            bond(7, 8, PredictBondOrder::Double),
            bond(8, 9, PredictBondOrder::Single),
        ],
    };
    let r_aim = predict_nmr_1d(&aryl_imine);
    assert!((find_h(&r_aim, 7).shift_ppm - 8.25).abs() < 0.25, "Aryl imine CH=N: {:?}", find_h(&r_aim, 7));

    let alkyl_imine = PredictMolecule {
        atoms: vec![
            atom_no_h(1, "C", false),
            atom_no_h(2, "C", false),
            atom_no_h(3, "N", false),
            atom_no_h(4, "C", false),
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Single),
            bond(2, 3, PredictBondOrder::Double),
            bond(3, 4, PredictBondOrder::Single),
        ],
    };
    let r_alkim = predict_nmr_1d(&alkyl_imine);
    assert!((find_h(&r_alkim, 2).shift_ppm - 7.75).abs() < 0.25, "Alkyl imine CH=N: {:?}", find_h(&r_alkim, 2));

    // 5. Polyhalomethanes: CCl4 (~96.1), CH2Br2 (~21.5), CHBr3 (~9.7), CBr4 (~-28.5), CH2I2 (~-54.0), CHI3 (~-139.9)
    let make_cxn = |hal: &str, count: usize| {
        let mut atoms = vec![atom_no_h(1, "C", false)];
        let mut bonds = Vec::new();
        for i in 0..count {
            let id = (i + 2) as u64;
            atoms.push(atom_no_h(id, hal, false));
            bonds.push(bond(1, id, PredictBondOrder::Single));
        }
        PredictMolecule { atoms, bonds }
    };
    for (hal, cnt, want_ppm) in [
        ("Cl", 4, 96.1),
        ("Br", 2, 21.5),
        ("Br", 3, 9.7),
        ("Br", 4, -28.5),
        ("I", 2, -54.0),
        ("I", 3, -139.9),
    ] {
        let rep = predict_nmr_1d(&make_cxn(hal, cnt));
        let got = find_c(&rep, 1).shift_ppm;
        assert!(
            (got - want_ppm).abs() < 1.5,
            "C{hal}{cnt}: got {got} ppm, want ~{want_ppm} ppm"
        );
    }

    // 6. Trimethyl orthoformate HC(OCH3)3: 13C ~114.2 ppm and 1H ~5.0 ppm
    let orthoformate = PredictMolecule {
        atoms: vec![
            atom_no_h(1, "C", false), // central CH
            atom_no_h(2, "O", false),
            atom_no_h(3, "C", false),
            atom_no_h(4, "O", false),
            atom_no_h(5, "C", false),
            atom_no_h(6, "O", false),
            atom_no_h(7, "C", false),
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Single),
            bond(2, 3, PredictBondOrder::Single),
            bond(1, 4, PredictBondOrder::Single),
            bond(4, 5, PredictBondOrder::Single),
            bond(1, 6, PredictBondOrder::Single),
            bond(6, 7, PredictBondOrder::Single),
        ],
    };
    let r_of = predict_nmr_1d(&orthoformate);
    assert!(
        (find_c(&r_of, 1).shift_ppm - 114.2).abs() < 1.5,
        "Orthoformate 13C: {:?}",
        find_c(&r_of, 1)
    );
    assert!(
        (find_h(&r_of, 1).shift_ppm - 5.0).abs() < 0.25,
        "Orthoformate 1H: {:?}",
        find_h(&r_of, 1)
    );
}

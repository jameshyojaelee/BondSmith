//! Integration tests for the Joint 1D + 2D (`HSQC`/`COSY`/`HMBC`/`NOESY`/`ROESY`)
//! + 3D-Conformer Assignment & Structure Verification Engine (`nmr_dsp::assign2d`).

use nmr_dsp::assign2d::{
    CandidateStructureInput, CarbonSignalObs1D, CrossPeakObs2D, Experiment2DKind,
    JointAssignmentReport, JointNmrDataset, NoeDistance3D, NoeIntensityClass, ProtonSignalObs1D,
    boltzmann_effective_noe_distance, compute_bond_distance_matrix, rank_candidate_structures,
    solve_joint_1d_2d_assignment,
};
use nmr_dsp::predict::{
    NmrPredictionReport, PredictAtom, PredictBond, PredictBondOrder, PredictMolecule,
    predict_nmr_1d,
};

// ============================================================================
// Helpers & Molecule Builders
// ============================================================================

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

fn bond(begin: u64, end: u64, order: PredictBondOrder) -> PredictBond {
    PredictBond { begin, end, order }
}

fn pred_h(rep: &NmrPredictionReport, atom_id: u64) -> f64 {
    rep.proton_shifts
        .iter()
        .find(|s| s.atom_id == atom_id)
        .unwrap_or_else(|| panic!("missing predicted 1H for atom {atom_id}"))
        .shift_ppm
}

fn pred_c(rep: &NmrPredictionReport, atom_id: u64) -> f64 {
    rep.carbon_shifts
        .iter()
        .find(|s| s.atom_id == atom_id)
        .unwrap_or_else(|| panic!("missing predicted 13C for atom {atom_id}"))
        .shift_ppm
}

/// Build *ortho*-bromoanisole (1-bromo-2-methoxybenzene):
/// Ring C1..C6, C1-O7-C8(Me), C2-Br9.
fn build_ortho_bromoanisole() -> PredictMolecule {
    PredictMolecule {
        atoms: vec![
            atom(1, "C", 0, true),  // C-OMe
            atom(2, "C", 0, true),  // C-Br
            atom(3, "C", 1, true),  // ortho to Br, meta to OMe
            atom(4, "C", 1, true),  // meta to Br, para to OMe
            atom(5, "C", 1, true),  // para to Br, meta to OMe
            atom(6, "C", 1, true),  // ortho to OMe, meta to Br
            atom(7, "O", 0, false), // -O-
            atom(8, "C", 3, false), // -OCH3
            atom(9, "Br", 0, false),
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
            bond(2, 9, PredictBondOrder::Single),
        ],
    }
}

/// Build *meta*-bromoanisole (1-bromo-3-methoxybenzene):
/// Ring C1..C6, C1-O7-C8(Me), C3-Br9.
fn build_meta_bromoanisole() -> PredictMolecule {
    PredictMolecule {
        atoms: vec![
            atom(1, "C", 0, true),  // C-OMe
            atom(2, "C", 1, true),  // between OMe and Br (isolated aryl CH)
            atom(3, "C", 0, true),  // C-Br
            atom(4, "C", 1, true),  // ortho to Br, para to OMe
            atom(5, "C", 1, true),  // meta to both
            atom(6, "C", 1, true),  // ortho to OMe, para to Br
            atom(7, "O", 0, false), // -O-
            atom(8, "C", 3, false), // -OCH3
            atom(9, "Br", 0, false),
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
            bond(3, 9, PredictBondOrder::Single),
        ],
    }
}

/// Build *para*-bromoanisole (1-bromo-4-methoxybenzene):
/// Ring C1..C6, C1-O7-C8(Me), C4-Br9.
fn build_para_bromoanisole() -> PredictMolecule {
    PredictMolecule {
        atoms: vec![
            atom(1, "C", 0, true),  // C-OMe
            atom(2, "C", 1, true),  // ortho to OMe (equiv to C6)
            atom(3, "C", 1, true),  // ortho to Br (equiv to C5)
            atom(4, "C", 0, true),  // C-Br
            atom(5, "C", 1, true),  // ortho to Br (equiv to C3)
            atom(6, "C", 1, true),  // ortho to OMe (equiv to C2)
            atom(7, "O", 0, false), // -O-
            atom(8, "C", 3, false), // -OCH3
            atom(9, "Br", 0, false),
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
            bond(4, 9, PredictBondOrder::Single),
        ],
    }
}

/// Build a 1,2-disubstituted cyclohexane: 1-methoxy-2-methylcyclohexane.
/// Ring C1..C6; C1(CH)-O7-C8(OCH3), C2(CH)-C9(CH3), C3..C6 are CH2.
fn build_1_methoxy_2_methylcyclohexane() -> PredictMolecule {
    PredictMolecule {
        atoms: vec![
            atom(1, "C", 1, false), // CH-OMe
            atom(2, "C", 1, false), // CH-Me
            atom(3, "C", 2, false), // ring CH2
            atom(4, "C", 2, false), // ring CH2
            atom(5, "C", 2, false), // ring CH2
            atom(6, "C", 2, false), // ring CH2
            atom(7, "O", 0, false), // -O-
            atom(8, "C", 3, false), // -OCH3
            atom(9, "C", 3, false), // -CH3 on C2
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Single),
            bond(2, 3, PredictBondOrder::Single),
            bond(3, 4, PredictBondOrder::Single),
            bond(4, 5, PredictBondOrder::Single),
            bond(5, 6, PredictBondOrder::Single),
            bond(6, 1, PredictBondOrder::Single),
            bond(1, 7, PredictBondOrder::Single),
            bond(7, 8, PredictBondOrder::Single),
            bond(2, 9, PredictBondOrder::Single),
        ],
    }
}

struct RepAtomSpec {
    atom_id: u64,
    h_count: u8,
    total_h: u8,
    c_ppm: f64,
    h_ppm: Option<f64>,
    h_mult: Option<String>,
}

/// Synthesize a clean `1H + 13C + HSQC + HMBC (+ optional COSY)` dataset directly from a
/// reference molecule's graph and empirical predictions (with realistic small shift jitter).
fn synthesize_bromoanisole_dataset(
    mol: &PredictMolecule,
    h_jitter: f64,
    c_jitter: f64,
    include_cosy: bool,
) -> JointNmrDataset {
    let pred = predict_nmr_1d(mol);
    let dists = compute_bond_distance_matrix(mol, 6);

    // Group carbons by equivalence class so symmetric sites emit a single signal.
    let mut seen_c_groups = std::collections::BTreeSet::new();
    let mut rep_atoms: Vec<RepAtomSpec> = Vec::new();

    for c in &pred.carbon_shifts {
        if !seen_c_groups.insert(c.equivalent_group) {
            continue;
        }
        let h_match = pred.grouped_proton_signals.iter().find(|g| g.equivalent_group == c.equivalent_group);
        let total_h = h_match.map_or(0, |g| g.total_h);
        let h_ppm = h_match.map(|g| g.shift_ppm + h_jitter);
        let h_mult = h_match.map(|g| g.multiplicity_hint.clone());
        rep_atoms.push(RepAtomSpec {
            atom_id: c.atom_id,
            h_count: c.h_count,
            total_h,
            c_ppm: c.shift_ppm + c_jitter,
            h_ppm,
            h_mult,
        });
    }

    let mut proton_1d = Vec::new();
    let mut carbon_1d = Vec::new();
    let mut cross_peaks_2d = Vec::new();

    for rep in &rep_atoms {
        let aid = rep.atom_id;
        carbon_1d.push(CarbonSignalObs1D {
            id: format!("C_{aid}"),
            ppm: rep.c_ppm,
            h_count_hint: None,
            is_ch2: None,
        });
        if let Some(h_ppm) = rep.h_ppm {
            proton_1d.push(ProtonSignalObs1D {
                id: format!("H_{aid}"),
                ppm: h_ppm,
                integral_h: Some(f64::from(rep.total_h)),
                multiplicity: rep.h_mult.clone(),
            });
            cross_peaks_2d.push(CrossPeakObs2D {
                id: format!("HSQC_{aid}"),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(rep.h_count == 2) },
                f2_ppm: h_ppm,
                f1_ppm: rep.c_ppm,
                intensity: 100.0,
                is_negative: rep.h_count == 2,
            });
        }
    }

    // Add all true 2J (bond_dist == 1) and 3J (bond_dist == 2) HMBC correlations!
    for rep_h in &rep_atoms {
        let Some(h_ppm) = rep_h.h_ppm else {
            continue;
        };
        let aid_h = rep_h.atom_id;
        for rep_c in &rep_atoms {
            let aid_c = rep_c.atom_id;
            let c_ppm = rep_c.c_ppm;
            if aid_h == aid_c {
                // Check symmetry-equivalent distinct partner in the same group (e.g. C2 -> C6).
                let equiv_group = pred
                    .carbon_shifts
                    .iter()
                    .find(|s| s.atom_id == aid_h)
                    .map(|s| s.equivalent_group)
                    .unwrap_or(0);
                let partner_dist = pred
                    .carbon_shifts
                    .iter()
                    .filter(|s| s.equivalent_group == equiv_group && s.atom_id != aid_h)
                    .filter_map(|s| dists.get(&(aid_h, s.atom_id)).copied())
                    .min();
                if matches!(partner_dist, Some(1 | 2)) {
                    cross_peaks_2d.push(CrossPeakObs2D {
                        id: format!("HMBC_H{aid_h}_C{aid_c}_sym"),
                        kind: Experiment2DKind::Hmbc,
                        f2_ppm: h_ppm,
                        f1_ppm: c_ppm,
                        intensity: 60.0,
                        is_negative: false,
                    });
                }
                continue;
            }
            if let Some(&d) = dists.get(&(aid_h, aid_c))
                && (d == 1 || d == 2)
            {
                cross_peaks_2d.push(CrossPeakObs2D {
                    id: format!("HMBC_H{aid_h}_C{aid_c}"),
                    kind: Experiment2DKind::Hmbc,
                    f2_ppm: h_ppm,
                    f1_ppm: c_ppm,
                    intensity: if d == 2 { 85.0 } else { 55.0 },
                    is_negative: false,
                });
            }
        }
    }

    // Optionally add true 3J (bond_dist == 1) COSY correlations.
    if include_cosy {
        for (i, rep_a) in rep_atoms.iter().enumerate() {
            let Some(ha) = rep_a.h_ppm else {
                continue;
            };
            for rep_b in rep_atoms.iter().skip(i + 1) {
                let Some(hb) = rep_b.h_ppm else {
                    continue;
                };
                if dists.get(&(rep_a.atom_id, rep_b.atom_id)) == Some(&1) {
                    cross_peaks_2d.push(CrossPeakObs2D {
                        id: format!("COSY_{}_{}", rep_a.atom_id, rep_b.atom_id),
                        kind: Experiment2DKind::Cosy,
                        f2_ppm: ha,
                        f1_ppm: hb,
                        intensity: 90.0,
                        is_negative: false,
                    });
                }
            }
        }
    }

    JointNmrDataset {
        proton_1d,
        carbon_1d,
        cross_peaks_2d,
        noe_distances_3d: Vec::new(),
        hsqc_multiplicity_edited: true,
    }
}

fn bromoanisole_candidates() -> Vec<CandidateStructureInput> {
    vec![
        CandidateStructureInput {
            id: "ortho-bromoanisole".to_string(),
            name: "2-Bromoanisole (ortho)".to_string(),
            molecule: build_ortho_bromoanisole(),
            noe_distances_3d: Vec::new(),
        },
        CandidateStructureInput {
            id: "meta-bromoanisole".to_string(),
            name: "3-Bromoanisole (meta)".to_string(),
            molecule: build_meta_bromoanisole(),
            noe_distances_3d: Vec::new(),
        },
        CandidateStructureInput {
            id: "para-bromoanisole".to_string(),
            name: "4-Bromoanisole (para)".to_string(),
            molecule: build_para_bromoanisole(),
            noe_distances_3d: Vec::new(),
        },
    ]
}

// ============================================================================
// 1. Regioisomer Discrimination: ortho vs meta vs para Bromoanisole
// ============================================================================

#[test]
fn regioisomer_meta_bromoanisole_wins_with_hmbc_distinguishing_evidence() {
    let true_mol = build_meta_bromoanisole();
    let data = synthesize_bromoanisole_dataset(&true_mol, 0.04, 0.5, false);
    let candidates = bromoanisole_candidates();

    let ranked = rank_candidate_structures(&candidates, &data);
    assert_eq!(ranked.len(), 3);
    assert_eq!(
        ranked[0].candidate_id, "meta-bromoanisole",
        "expected meta-bromoanisole #1, got: {ranked:#?}"
    );
    assert_eq!(ranked[0].rank, 1);
    assert!(
        ranked[0].score_margin > 5.0,
        "expected decisive margin > 5.0, got {:.2} (scores: #1={:.2}, #2={:.2}, #3={:.2})",
        ranked[0].score_margin,
        ranked[0].overall_score,
        ranked[1].overall_score,
        ranked[2].overall_score
    );
    assert_eq!(ranked[0].contradiction_count, 0);
    assert_eq!(ranked[0].report.consistency_verdict, "strongly_consistent");
    assert!(
        ranked[0].matched_hmbc_count > ranked[1].matched_hmbc_count
            || ranked[0].distinguishing_evidence.iter().any(|d| {
                matches!(d.kind, Experiment2DKind::Hmbc) && d.score_delta > 0.5
            }),
        "expected decisive HMBC distinguishing evidence favoring meta over runner-up: {:?}",
        ranked[0].distinguishing_evidence
    );
    assert!(ranked[1].score_margin < 0.0);
    assert!(ranked[2].score_margin <= ranked[1].score_margin);
}

#[test]
fn regioisomer_para_bromoanisole_wins_clearly_over_ortho_and_meta() {
    let true_mol = build_para_bromoanisole();
    let data = synthesize_bromoanisole_dataset(&true_mol, -0.03, 0.4, true);
    let candidates = bromoanisole_candidates();

    let ranked = rank_candidate_structures(&candidates, &data);
    assert_eq!(ranked.len(), 3);
    assert_eq!(
        ranked[0].candidate_id, "para-bromoanisole",
        "expected para-bromoanisole #1, got: {ranked:#?}"
    );
    assert_eq!(ranked[0].contradiction_count, 0);
    assert_eq!(ranked[0].matched_hsqc_count, 3);
    assert!(ranked[0].matched_hmbc_count >= 7);
    assert!(ranked[0].matched_cosy_count >= 1);
    assert!(
        ranked[0].score_margin > 15.0,
        "expected large margin for symmetric para isomer, got {:.2}",
        ranked[0].score_margin
    );
}

#[test]
fn regioisomer_ortho_bromoanisole_wins_with_hmbc_evidence() {
    let true_mol = build_ortho_bromoanisole();
    let data = synthesize_bromoanisole_dataset(&true_mol, 0.05, -0.6, true);
    let candidates = bromoanisole_candidates();

    let ranked = rank_candidate_structures(&candidates, &data);
    assert_eq!(ranked.len(), 3);
    assert_eq!(
        ranked[0].candidate_id, "ortho-bromoanisole",
        "expected ortho-bromoanisole #1, got: {ranked:#?}"
    );
    assert_eq!(ranked[0].contradiction_count, 0);
    assert!(
        ranked[0].score_margin > 5.0,
        "expected decisive margin > 5.0 for ortho-bromoanisole, got {:.2}",
        ranked[0].score_margin
    );
    assert!(
        ranked[0]
            .distinguishing_evidence
            .iter()
            .any(|d| matches!(d.kind, Experiment2DKind::Hmbc | Experiment2DKind::Cosy) && d.score_delta > 0.5),
        "expected HMBC/COSY distinguishing evidence for ortho-bromoanisole: {:?}",
        ranked[0].distinguishing_evidence
    );
}

#[test]
fn regioisomer_hmbc_resolves_ortho_vs_meta_even_with_neutralized_1d_shifts() {
    // Use realistic experimental-like shifts midway between ortho and meta predictions so
    // HMBC + COSY graph connectivity is the decisive tie-breaker for meta-bromoanisole.
    let meta = build_meta_bromoanisole();
    let ortho = build_ortho_bromoanisole();
    let pred_meta = predict_nmr_1d(&meta);

    // Construct a dataset using meta's exact HMBC/COSY graph, with quaternary C-Br shifted
    // partway toward ortho (117.0 ppm) so 1D shift alone is inconclusive.
    let mut data = synthesize_bromoanisole_dataset(&meta, 0.0, 0.0, true);
    let c_br_meta = pred_c(&pred_meta, 3);
    for c in &mut data.carbon_1d {
        if (c.ppm - c_br_meta).abs() < 0.05 {
            c.ppm = 117.0;
        }
    }
    for p in &mut data.cross_peaks_2d {
        if matches!(p.kind, Experiment2DKind::Hmbc) && (p.f1_ppm - c_br_meta).abs() < 0.05 {
            p.f1_ppm = 117.0;
        }
    }

    let ranked = rank_candidate_structures(
        &[
            CandidateStructureInput {
                id: "ortho".to_string(),
                name: "ortho-bromoanisole".to_string(),
                molecule: ortho,
                noe_distances_3d: Vec::new(),
            },
            CandidateStructureInput {
                id: "meta".to_string(),
                name: "meta-bromoanisole".to_string(),
                molecule: meta,
                noe_distances_3d: Vec::new(),
            },
        ],
        &data,
    );

    assert_eq!(ranked[0].candidate_id, "meta");
    assert!(ranked[0].score_margin > 2.0, "margin = {:.2}", ranked[0].score_margin);
    assert!(
        ranked[0]
            .distinguishing_evidence
            .iter()
            .any(|d| matches!(d.kind, Experiment2DKind::Hmbc) && d.score_delta > 0.5),
        "expected HMBC distinguishing correlation: {:?}",
        ranked[0].distinguishing_evidence
    );
}

// ============================================================================
// 2. Diastereomer Discrimination: cis vs trans 1,2-Disubstituted Ring + 3D NOE
// ============================================================================

#[test]
fn diastereomer_cis_vs_trans_noesy_3d_picks_true_cis_isomer() {
    let ring = build_1_methoxy_2_methylcyclohexane();
    let pred = predict_nmr_1d(&ring);

    let h1 = pred_h(&pred, 1); // CH-OMe
    let c1 = pred_c(&pred, 1);
    let h2 = pred_h(&pred, 2); // CH-Me
    let c2 = pred_c(&pred, 2);
    let h8 = pred_h(&pred, 8); // OCH3
    let c8 = pred_c(&pred, 8);
    let h9 = pred_h(&pred, 9); // CH3 on C2
    let c9 = pred_c(&pred, 9);

    let data = JointNmrDataset {
        proton_1d: vec![
            ProtonSignalObs1D { id: "H1".into(), ppm: h1, integral_h: Some(1.0), multiplicity: Some("m".into()) },
            ProtonSignalObs1D { id: "H2".into(), ppm: h2, integral_h: Some(1.0), multiplicity: Some("m".into()) },
            ProtonSignalObs1D { id: "H8".into(), ppm: h8, integral_h: Some(3.0), multiplicity: Some("s".into()) },
            ProtonSignalObs1D { id: "H9".into(), ppm: h9, integral_h: Some(3.0), multiplicity: Some("d".into()) },
        ],
        carbon_1d: vec![
            CarbonSignalObs1D { id: "C1".into(), ppm: c1, h_count_hint: Some(1), is_ch2: Some(false) },
            CarbonSignalObs1D { id: "C2".into(), ppm: c2, h_count_hint: Some(1), is_ch2: Some(false) },
            CarbonSignalObs1D { id: "C8".into(), ppm: c8, h_count_hint: Some(3), is_ch2: Some(false) },
            CarbonSignalObs1D { id: "C9".into(), ppm: c9, h_count_hint: Some(3), is_ch2: Some(false) },
        ],
        cross_peaks_2d: vec![
            CrossPeakObs2D {
                id: "HSQC_1".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(false) },
                f2_ppm: h1,
                f1_ppm: c1,
                intensity: 100.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "HSQC_2".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(false) },
                f2_ppm: h2,
                f1_ppm: c2,
                intensity: 100.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "HSQC_8".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(false) },
                f2_ppm: h8,
                f1_ppm: c8,
                intensity: 100.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "HSQC_9".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(false) },
                f2_ppm: h9,
                f1_ppm: c9,
                intensity: 100.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "COSY_H1_H2".into(),
                kind: Experiment2DKind::Cosy,
                f2_ppm: h1,
                f1_ppm: h2,
                intensity: 70.0,
                is_negative: false,
            },
            // Diagnostic Strong NOESY between H1 and H2 (syn/cis = 2.3 Å; anti/trans = 4.4 Å).
            CrossPeakObs2D {
                id: "NOESY_H1_H2".into(),
                kind: Experiment2DKind::Noesy {
                    intensity_class: NoeIntensityClass::Strong,
                },
                f2_ppm: h1,
                f1_ppm: h2,
                intensity: 95.0,
                is_negative: false,
            },
        ],
        noe_distances_3d: Vec::new(),
        hsqc_multiplicity_edited: true,
    };

    let candidates = vec![
        CandidateStructureInput {
            id: "trans-diastereomer".to_string(),
            name: "trans-1-Methoxy-2-methylcyclohexane".to_string(),
            molecule: ring.clone(),
            noe_distances_3d: vec![NoeDistance3D {
                atom_a: 1,
                atom_b: 2,
                effective_dist_angstrom: 4.4,
            }],
        },
        CandidateStructureInput {
            id: "cis-diastereomer".to_string(),
            name: "cis-1-Methoxy-2-methylcyclohexane".to_string(),
            molecule: ring,
            noe_distances_3d: vec![NoeDistance3D {
                atom_a: 1,
                atom_b: 2,
                effective_dist_angstrom: 2.3,
            }],
        },
    ];

    let ranked = rank_candidate_structures(&candidates, &data);
    assert_eq!(ranked.len(), 2);
    assert_eq!(ranked[0].candidate_id, "cis-diastereomer");
    assert_eq!(ranked[1].candidate_id, "trans-diastereomer");
    assert_eq!(ranked[0].matched_noesy_count, 1);
    assert_eq!(ranked[1].matched_noesy_count, 0);
    assert_eq!(ranked[0].contradiction_count, 0);
    assert_eq!(ranked[1].contradiction_count, 1);
    assert!(
        ranked[0].score_margin > 10.0,
        "expected strong cis vs trans NOESY margin, got {:.2}",
        ranked[0].score_margin
    );
    assert!(
        ranked[0].distinguishing_evidence.iter().any(|d| {
            d.peak_id == "NOESY_H1_H2"
                && matches!(d.kind, Experiment2DKind::Noesy { .. })
                && d.score_delta > 4.0
        }),
        "expected NOESY_H1_H2 in distinguishing evidence: {:?}",
        ranked[0].distinguishing_evidence
    );
}

#[test]
fn diastereomer_roesy_picks_trans_when_h1_to_me_is_2_3_angstrom() {
    let ring = build_1_methoxy_2_methylcyclohexane();
    let pred = predict_nmr_1d(&ring);

    let h1 = pred_h(&pred, 1);
    let c1 = pred_c(&pred, 1);
    let h9 = pred_h(&pred, 9);
    let c9 = pred_c(&pred, 9);

    let data = JointNmrDataset {
        proton_1d: vec![],
        carbon_1d: vec![],
        cross_peaks_2d: vec![
            CrossPeakObs2D {
                id: "HSQC_1".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: None },
                f2_ppm: h1,
                f1_ppm: c1,
                intensity: 100.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "HSQC_9".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: None },
                f2_ppm: h9,
                f1_ppm: c9,
                intensity: 100.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "ROESY_H1_Me9".into(),
                kind: Experiment2DKind::Roesy {
                    intensity_class: NoeIntensityClass::Strong,
                },
                f2_ppm: h1,
                f1_ppm: h9,
                intensity: 88.0,
                is_negative: false,
            },
        ],
        noe_distances_3d: Vec::new(),
        hsqc_multiplicity_edited: false,
    };

    let candidates = vec![
        CandidateStructureInput {
            id: "cis".into(),
            name: "cis".into(),
            molecule: ring.clone(),
            noe_distances_3d: vec![NoeDistance3D {
                atom_a: 1,
                atom_b: 9,
                effective_dist_angstrom: 4.4,
            }],
        },
        CandidateStructureInput {
            id: "trans".into(),
            name: "trans".into(),
            molecule: ring,
            noe_distances_3d: vec![NoeDistance3D {
                atom_a: 1,
                atom_b: 9,
                effective_dist_angstrom: 2.3,
            }],
        },
    ];

    let ranked = rank_candidate_structures(&candidates, &data);
    assert_eq!(ranked[0].candidate_id, "trans");
    assert_eq!(ranked[0].matched_noesy_count, 1);
    assert_eq!(ranked[1].matched_noesy_count, 0);
    assert!(ranked[0].score_margin > 10.0);
}

#[test]
fn noesy_long_distance_over_5_5_angstrom_triggers_hard_contradiction() {
    let ring = build_1_methoxy_2_methylcyclohexane();
    let pred = predict_nmr_1d(&ring);

    let h1 = pred_h(&pred, 1);
    let c1 = pred_c(&pred, 1);
    let h9 = pred_h(&pred, 9);
    let c9 = pred_c(&pred, 9);

    let data = JointNmrDataset {
        proton_1d: vec![],
        carbon_1d: vec![],
        cross_peaks_2d: vec![
            CrossPeakObs2D {
                id: "HSQC_1".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: None },
                f2_ppm: h1,
                f1_ppm: c1,
                intensity: 100.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "HSQC_9".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: None },
                f2_ppm: h9,
                f1_ppm: c9,
                intensity: 100.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "NOE_FAR".into(),
                kind: Experiment2DKind::Noesy {
                    intensity_class: NoeIntensityClass::Weak,
                },
                f2_ppm: h1,
                f1_ppm: h9,
                intensity: 20.0,
                is_negative: false,
            },
        ],
        noe_distances_3d: vec![NoeDistance3D {
            atom_a: 1,
            atom_b: 9,
            effective_dist_angstrom: 6.1,
        }],
        hsqc_multiplicity_edited: false,
    };

    let report = solve_joint_1d_2d_assignment(&ring, &data);
    assert_eq!(report.consistency_verdict, "inconsistent");
    assert!(
        report
            .contradictions
            .iter()
            .any(|c| c.peak_id == "NOE_FAR" && c.noe_distance_angstrom == Some(6.1)),
        "expected NOE_FAR > 5.5 Å contradiction, got: {:?}",
        report.contradictions
    );
}

// ============================================================================
// 3. Multiplicity-Edited HSQC: Distinguishing CH2 from CH / CH3
// ============================================================================

#[test]
fn multiplicity_edited_hsqc_distinguishes_ch2_from_ch_and_ch3_even_with_swapped_shifts() {
    // 2-methyl-1-butanol: HO-CH2(1)-CH(2)(CH3(5))-CH2(3)-CH3(4)
    // Atom 2 is CH, Atom 3 is CH2 — both aliphatic with similar predicted shifts.
    let mol = PredictMolecule {
        atoms: vec![
            atom(1, "C", 2, false), // CH2-OH
            atom(2, "C", 1, false), // CH
            atom(3, "C", 2, false), // CH2
            atom(4, "C", 3, false), // CH3 (on C3)
            atom(5, "C", 3, false), // CH3 (on C2)
            atom(6, "O", 1, false), // -OH
        ],
        bonds: vec![
            bond(6, 1, PredictBondOrder::Single),
            bond(1, 2, PredictBondOrder::Single),
            bond(2, 3, PredictBondOrder::Single),
            bond(3, 4, PredictBondOrder::Single),
            bond(2, 5, PredictBondOrder::Single),
        ],
    };
    let pred = predict_nmr_1d(&mol);

    // Deliberately swap the observed shifts of CH(2) and CH2(3) slightly across each other's
    // predictions! Without multiplicity-edited HSQC, naive shift proximity would swap C2 and C3.
    let ch_pred_h = pred_h(&pred, 2);
    let ch_pred_c = pred_c(&pred, 2);
    let ch2_pred_h = pred_h(&pred, 3);
    let ch2_pred_c = pred_c(&pred, 3);

    // Put CH2 peak (`is_negative = true`) at CH's predicted shift and CH peak (`is_negative = false`)
    // at CH2's predicted shift (both aliphatic, within ~10 ppm / ~0.5 ppm).
    let data = JointNmrDataset {
        proton_1d: vec![],
        carbon_1d: vec![],
        cross_peaks_2d: vec![
            CrossPeakObs2D {
                id: "HSQC_CH2_OH".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: None },
                f2_ppm: pred_h(&pred, 1),
                f1_ppm: pred_c(&pred, 1),
                intensity: 100.0,
                is_negative: true, // CH2 inverted
            },
            CrossPeakObs2D {
                id: "HSQC_CH2_SWAPPED".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: None },
                f2_ppm: ch_pred_h,
                f1_ppm: ch_pred_c,
                intensity: 95.0,
                is_negative: true, // MUST assign to CH2 (atom 3), NOT CH (atom 2)!
            },
            CrossPeakObs2D {
                id: "HSQC_CH_SWAPPED".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: None },
                f2_ppm: ch2_pred_h,
                f1_ppm: ch2_pred_c,
                intensity: 90.0,
                is_negative: false, // MUST assign to CH (atom 2), NOT CH2 (atom 3)!
            },
            CrossPeakObs2D {
                id: "HSQC_CH3_4".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: None },
                f2_ppm: pred_h(&pred, 4),
                f1_ppm: pred_c(&pred, 4),
                intensity: 110.0,
                is_negative: false, // CH3 positive
            },
            CrossPeakObs2D {
                id: "HSQC_CH3_5".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: None },
                f2_ppm: pred_h(&pred, 5),
                f1_ppm: pred_c(&pred, 5),
                intensity: 110.0,
                is_negative: false, // CH3 positive
            },
        ],
        noe_distances_3d: Vec::new(),
        hsqc_multiplicity_edited: false, // Auto-inferred from is_negative == true!
    };

    let report = solve_joint_1d_2d_assignment(&mol, &data);
    assert_eq!(
        report.contradictions.len(),
        0,
        "unexpected contradictions: {:?}",
        report.contradictions
    );

    let assign_c2 = report
        .atom_assignments
        .iter()
        .find(|a| a.atom_id == 2)
        .expect("atom 2 assignment");
    let assign_c3 = report
        .atom_assignments
        .iter()
        .find(|a| a.atom_id == 3)
        .expect("atom 3 assignment");

    assert_eq!(assign_c2.h_count, 1);
    assert_eq!(assign_c2.hsqc_peak_id.as_deref(), Some("HSQC_CH_SWAPPED"));
    assert_eq!(assign_c2.hsqc_ch2_polarity_matched, Some(true));

    assert_eq!(assign_c3.h_count, 2);
    assert_eq!(assign_c3.hsqc_peak_id.as_deref(), Some("HSQC_CH2_SWAPPED"));
    assert_eq!(assign_c3.hsqc_ch2_polarity_matched, Some(true));
}

#[test]
fn multiplicity_edited_hsqc_flags_polarity_contradiction_when_molecule_lacks_ch2() {
    // para-bromoanisole has ONLY CH and CH3 carbons (zero CH2 carbons).
    let mol = build_para_bromoanisole();
    let pred = predict_nmr_1d(&mol);

    let data = JointNmrDataset {
        proton_1d: vec![],
        carbon_1d: vec![],
        cross_peaks_2d: vec![
            CrossPeakObs2D {
                id: "HSQC_BAD_CH2".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(true) },
                f2_ppm: pred_h(&pred, 8),
                f1_ppm: pred_c(&pred, 8),
                intensity: 100.0,
                is_negative: true,
            },
        ],
        noe_distances_3d: Vec::new(),
        hsqc_multiplicity_edited: true,
    };

    let report = solve_joint_1d_2d_assignment(&mol, &data);
    assert_eq!(report.consistency_verdict, "inconsistent");
    assert!(
        report
            .contradictions
            .iter()
            .any(|c| c.peak_id == "HSQC_BAD_CH2"),
        "expected HSQC CH2 polarity contradiction, got: {:?}",
        report.contradictions
    );
}

// ============================================================================
// 4. Graph-Consistency, Stage 2 Refinement, Utilities, & Edge Cases
// ============================================================================

#[test]
fn hmbc_contradiction_beyond_four_bonds_is_flagged() {
    // Linear n-hexane: C1-C2-C3-C4-C5-C6. bond_dist(C1, C6) = 5 > 4!
    // Break symmetry with an -OH on C1 -> 1-hexanol: HO(7)-C1-C2-C3-C4-C5-C6
    let mol = PredictMolecule {
        atoms: vec![
            atom(1, "C", 2, false),
            atom(2, "C", 2, false),
            atom(3, "C", 2, false),
            atom(4, "C", 2, false),
            atom(5, "C", 2, false),
            atom(6, "C", 3, false),
            atom(7, "O", 1, false),
        ],
        bonds: vec![
            bond(7, 1, PredictBondOrder::Single),
            bond(1, 2, PredictBondOrder::Single),
            bond(2, 3, PredictBondOrder::Single),
            bond(3, 4, PredictBondOrder::Single),
            bond(4, 5, PredictBondOrder::Single),
            bond(5, 6, PredictBondOrder::Single),
        ],
    };
    let pred = predict_nmr_1d(&mol);
    let dists = compute_bond_distance_matrix(&mol, 6);
    assert_eq!(dists.get(&(1, 6)), Some(&5));

    let data = JointNmrDataset {
        proton_1d: vec![],
        carbon_1d: vec![],
        cross_peaks_2d: vec![
            CrossPeakObs2D {
                id: "HSQC_1".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(true) },
                f2_ppm: pred_h(&pred, 1),
                f1_ppm: pred_c(&pred, 1),
                intensity: 100.0,
                is_negative: true,
            },
            CrossPeakObs2D {
                id: "HSQC_6".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(false) },
                f2_ppm: pred_h(&pred, 6),
                f1_ppm: pred_c(&pred, 6),
                intensity: 100.0,
                is_negative: false,
            },
            // Impossible 6J (5 heavy-atom bonds) HMBC from H1 to C6!
            CrossPeakObs2D {
                id: "HMBC_IMPOSSIBLE_1_6".into(),
                kind: Experiment2DKind::Hmbc,
                f2_ppm: pred_h(&pred, 1),
                f1_ppm: pred_c(&pred, 6),
                intensity: 50.0,
                is_negative: false,
            },
        ],
        noe_distances_3d: Vec::new(),
        hsqc_multiplicity_edited: true,
    };

    let report = solve_joint_1d_2d_assignment(&mol, &data);
    assert_eq!(report.consistency_verdict, "inconsistent");
    assert!(
        report.contradictions.iter().any(|c| {
            c.peak_id == "HMBC_IMPOSSIBLE_1_6" && c.bond_distance == Some(5)
        }),
        "expected HMBC dist=5 contradiction, got: {:?}",
        report.contradictions
    );
}

#[test]
fn stage2_swap_refinement_corrects_ambiguous_1d_hungarian_initialization_via_hmbc_and_cosy() {
    // 1-methoxy-3-bromobenzene (meta-bromoanisole):
    // Deliberately perturb observed shifts of H4/C4 and H6/C6 slightly toward each other's
    // predictions so 1D Hungarian alone picks the swapped pairing, then verify that Stage 2
    // coordinate-ascent + swap refinement flips them back to satisfy HMBC to C1(C-OMe) and C3(C-Br)!
    let mol = build_meta_bromoanisole();
    let pred = predict_nmr_1d(&mol);

    // True mapping for this test:
    //   Atom 4 (ortho to Br, para to OMe) -> observed at (h_obs_4, c_obs_4) slightly closer to pred(6)!
    //   Atom 6 (ortho to OMe, para to Br) -> observed at (h_obs_6, c_obs_6) slightly closer to pred(4)!
    let mid_h = 0.5 * (pred_h(&pred, 4) + pred_h(&pred, 6));
    let mid_c = 0.5 * (pred_c(&pred, 4) + pred_c(&pred, 6));
    // Nudge 4 slightly to the 6 side, and 6 slightly to the 4 side (small 0.05 ppm H / 0.8 ppm C inversion).
    let sign_h = if pred_h(&pred, 6) >= pred_h(&pred, 4) { 1.0 } else { -1.0 };
    let sign_c = if pred_c(&pred, 6) >= pred_c(&pred, 4) { 1.0 } else { -1.0 };
    let h_obs_4 = mid_h + 0.05 * sign_h;
    let c_obs_4 = mid_c + 0.80 * sign_c;
    let h_obs_6 = mid_h - 0.05 * sign_h;
    let c_obs_6 = mid_c - 0.80 * sign_c;

    let h2 = pred_h(&pred, 2);
    let c2 = pred_c(&pred, 2);
    let h5 = pred_h(&pred, 5);
    let c5 = pred_c(&pred, 5);
    let h8 = pred_h(&pred, 8);
    let c8 = pred_c(&pred, 8);
    let c1 = pred_c(&pred, 1); // C-OMe (~160 ppm)
    let c3 = pred_c(&pred, 3); // C-Br (~123 ppm)

    let data = JointNmrDataset {
        proton_1d: vec![],
        carbon_1d: vec![
            CarbonSignalObs1D { id: "C1".into(), ppm: c1, h_count_hint: Some(0), is_ch2: None },
            CarbonSignalObs1D { id: "C3".into(), ppm: c3, h_count_hint: Some(0), is_ch2: None },
        ],
        cross_peaks_2d: vec![
            CrossPeakObs2D {
                id: "HSQC_2".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(false) },
                f2_ppm: h2,
                f1_ppm: c2,
                intensity: 100.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "HSQC_TRUE_4".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(false) },
                f2_ppm: h_obs_4,
                f1_ppm: c_obs_4,
                intensity: 100.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "HSQC_5".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(false) },
                f2_ppm: h5,
                f1_ppm: c5,
                intensity: 100.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "HSQC_TRUE_6".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(false) },
                f2_ppm: h_obs_6,
                f1_ppm: c_obs_6,
                intensity: 100.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "HSQC_8".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(false) },
                f2_ppm: h8,
                f1_ppm: c8,
                intensity: 100.0,
                is_negative: false,
            },
            // Decisive 2J/3J HMBC & 3J COSY correlations uniquely locking C2, C4, C5, C6:
            //   H2 -> C1 (C-OMe) & C3 (C-Br): d = 1 to BOTH quaternary carbons
            //   H4 -> C3 (C-Br) + COSY H5 <-> H4: d = 1 (vs d = 3 for C6->C3 and C2->C5!)
            //   H6 -> C1 (C-OMe) + COSY H5 <-> H6: d = 1 (vs d = 3 for C4->C1 and C2->C5!)
            CrossPeakObs2D {
                id: "HMBC_H2_C1".into(),
                kind: Experiment2DKind::Hmbc,
                f2_ppm: h2,
                f1_ppm: c1,
                intensity: 80.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "HMBC_H2_C3".into(),
                kind: Experiment2DKind::Hmbc,
                f2_ppm: h2,
                f1_ppm: c3,
                intensity: 80.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "HMBC_H4_C3".into(),
                kind: Experiment2DKind::Hmbc,
                f2_ppm: h_obs_4,
                f1_ppm: c3,
                intensity: 80.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "COSY_H5_H4".into(),
                kind: Experiment2DKind::Cosy,
                f2_ppm: h5,
                f1_ppm: h_obs_4,
                intensity: 85.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "HMBC_H6_C1".into(),
                kind: Experiment2DKind::Hmbc,
                f2_ppm: h_obs_6,
                f1_ppm: c1,
                intensity: 80.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "COSY_H5_H6".into(),
                kind: Experiment2DKind::Cosy,
                f2_ppm: h5,
                f1_ppm: h_obs_6,
                intensity: 85.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "HMBC_H8_C1".into(),
                kind: Experiment2DKind::Hmbc,
                f2_ppm: h8,
                f1_ppm: c1,
                intensity: 90.0,
                is_negative: false,
            },
        ],
        noe_distances_3d: Vec::new(),
        hsqc_multiplicity_edited: true,
    };

    let report = solve_joint_1d_2d_assignment(&mol, &data);
    let a4 = report.atom_assignments.iter().find(|a| a.atom_id == 4).unwrap();
    let a6 = report.atom_assignments.iter().find(|a| a.atom_id == 6).unwrap();

    assert_eq!(
        a4.hsqc_peak_id.as_deref(),
        Some("HSQC_TRUE_4"),
        "Stage 2 HMBC refinement should assign HSQC_TRUE_4 to atom 4"
    );
    assert_eq!(
        a6.hsqc_peak_id.as_deref(),
        Some("HSQC_TRUE_6"),
        "Stage 2 HMBC refinement should assign HSQC_TRUE_6 to atom 6"
    );
    assert_eq!(report.contradictions.len(), 0);
}

#[test]
fn utilities_serde_roundtrip_and_edge_cases() {
    // Boltzmann r^-6 effective distance check.
    let single = boltzmann_effective_noe_distance(&[(1.0, 2.5)]).unwrap();
    assert!((single - 2.5).abs() < 1e-3);

    // Closer conformer dominates r^-6 average: 50% at 2.0 Å + 50% at 5.0 Å -> ~2.24 Å.
    let ensemble = boltzmann_effective_noe_distance(&[(0.5, 2.0), (0.5, 5.0)]).unwrap();
    assert!(ensemble > 2.20 && ensemble < 2.30, "ensemble = {ensemble}");
    assert!(boltzmann_effective_noe_distance(&[]).is_none());
    assert!(boltzmann_effective_noe_distance(&[(0.0, 2.0), (-1.0, 3.0)]).is_none());

    // Serde JSON roundtrip & determinism check.
    let mol = build_para_bromoanisole();
    let data = synthesize_bromoanisole_dataset(&mol, 0.02, -0.3, true);
    let r1 = solve_joint_1d_2d_assignment(&mol, &data);
    let r2 = solve_joint_1d_2d_assignment(&mol, &data);
    assert_eq!(r1, r2, "solver must be strictly deterministic");

    let json = serde_json::to_string(&r1).expect("serialize JointAssignmentReport");
    let decoded: JointAssignmentReport =
        serde_json::from_str(&json).expect("deserialize JointAssignmentReport");
    assert_eq!(r1, decoded);

    // Empty molecule & NaN resilience.
    let empty_mol = PredictMolecule {
        atoms: vec![],
        bonds: vec![],
    };
    let nan_data = JointNmrDataset {
        proton_1d: vec![ProtonSignalObs1D {
            id: "bad".into(),
            ppm: f64::NAN,
            integral_h: Some(f64::INFINITY),
            multiplicity: None,
        }],
        carbon_1d: vec![],
        cross_peaks_2d: vec![CrossPeakObs2D {
            id: "nan_peak".into(),
            kind: Experiment2DKind::Hmbc,
            f2_ppm: f64::NAN,
            f1_ppm: 120.0,
            intensity: 10.0,
            is_negative: false,
        }],
        noe_distances_3d: vec![NoeDistance3D {
            atom_a: 1,
            atom_b: 2,
            effective_dist_angstrom: f64::NAN,
        }],
        hsqc_multiplicity_edited: false,
    };
    let safe_report = solve_joint_1d_2d_assignment(&empty_mol, &nan_data);
    assert!(safe_report.overall_score.is_finite());
    assert_eq!(safe_report.overall_score, 0.0);
    assert!(rank_candidate_structures(&[], &nan_data).is_empty());
}

#[test]
fn multiplicity_edited_hsqc_ranks_butanol_constitutional_isomers() {
    // 1-butanol: HO(5)-CH2(1)-CH2(2)-CH2(3)-CH3(4) -> 3 CH2 + 1 CH3
    let butan_1_ol = PredictMolecule {
        atoms: vec![
            atom(1, "C", 2, false),
            atom(2, "C", 2, false),
            atom(3, "C", 2, false),
            atom(4, "C", 3, false),
            atom(5, "O", 1, false),
        ],
        bonds: vec![
            bond(5, 1, PredictBondOrder::Single),
            bond(1, 2, PredictBondOrder::Single),
            bond(2, 3, PredictBondOrder::Single),
            bond(3, 4, PredictBondOrder::Single),
        ],
    };
    // isobutanol: HO(5)-CH2(1)-CH(2)(CH3(3))(CH3(4)) -> 1 CH2 + 1 CH + 1 equiv CH3 group
    let isobutanol = PredictMolecule {
        atoms: vec![
            atom(1, "C", 2, false),
            atom(2, "C", 1, false),
            atom(3, "C", 3, false),
            atom(4, "C", 3, false),
            atom(5, "O", 1, false),
        ],
        bonds: vec![
            bond(5, 1, PredictBondOrder::Single),
            bond(1, 2, PredictBondOrder::Single),
            bond(2, 3, PredictBondOrder::Single),
            bond(2, 4, PredictBondOrder::Single),
        ],
    };
    // sec-butanol: CH3(1)-CH(2)(OH(5))-CH2(3)-CH3(4) -> 1 CH + 1 CH2 + 2 CH3
    let sec_butanol = PredictMolecule {
        atoms: vec![
            atom(1, "C", 3, false),
            atom(2, "C", 1, false),
            atom(3, "C", 2, false),
            atom(4, "C", 3, false),
            atom(5, "O", 1, false),
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Single),
            bond(2, 5, PredictBondOrder::Single),
            bond(2, 3, PredictBondOrder::Single),
            bond(3, 4, PredictBondOrder::Single),
        ],
    };

    let pred = predict_nmr_1d(&butan_1_ol);
    let data = JointNmrDataset {
        proton_1d: vec![],
        carbon_1d: vec![],
        cross_peaks_2d: vec![
            CrossPeakObs2D {
                id: "HSQC_1".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(true) },
                f2_ppm: pred_h(&pred, 1),
                f1_ppm: pred_c(&pred, 1),
                intensity: 100.0,
                is_negative: true,
            },
            CrossPeakObs2D {
                id: "HSQC_2".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(true) },
                f2_ppm: pred_h(&pred, 2),
                f1_ppm: pred_c(&pred, 2),
                intensity: 100.0,
                is_negative: true,
            },
            CrossPeakObs2D {
                id: "HSQC_3".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(true) },
                f2_ppm: pred_h(&pred, 3),
                f1_ppm: pred_c(&pred, 3),
                intensity: 100.0,
                is_negative: true,
            },
            CrossPeakObs2D {
                id: "HSQC_4".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(false) },
                f2_ppm: pred_h(&pred, 4),
                f1_ppm: pred_c(&pred, 4),
                intensity: 100.0,
                is_negative: false,
            },
        ],
        noe_distances_3d: Vec::new(),
        hsqc_multiplicity_edited: true,
    };

    let ranked = rank_candidate_structures(
        &[
            CandidateStructureInput {
                id: "isobutanol".into(),
                name: "Isobutanol".into(),
                molecule: isobutanol,
                noe_distances_3d: Vec::new(),
            },
            CandidateStructureInput {
                id: "sec-butanol".into(),
                name: "sec-Butanol".into(),
                molecule: sec_butanol,
                noe_distances_3d: Vec::new(),
            },
            CandidateStructureInput {
                id: "1-butanol".into(),
                name: "1-Butanol".into(),
                molecule: butan_1_ol,
                noe_distances_3d: Vec::new(),
            },
        ],
        &data,
    );

    assert_eq!(ranked[0].candidate_id, "1-butanol");
    assert_eq!(ranked[0].contradiction_count, 0);
    assert!(ranked[1].contradiction_count >= 1);
    assert!(ranked[0].score_margin > 25.0, "margin = {:.2}", ranked[0].score_margin);
}

#[test]
fn pure_2d_dataset_without_1d_lists_assigns_quaternary_carbons_and_explicit_h_noe() {
    // 1-bromo-2-methoxyethane with explicit H atom nodes to also test explicit-H NOE resolution.
    // C1(CH2-OMe) - C2(CH2-Br), O3 - C4(CH3), Br5, explicit H10 on C1, H20 on C2.
    let mol = PredictMolecule {
        atoms: vec![
            atom(1, "C", 1, false), // 1 implicit + 1 explicit H10 -> CH2
            atom(2, "C", 1, false), // 1 implicit + 1 explicit H20 -> CH2
            atom(3, "O", 0, false),
            atom(4, "C", 3, false), // OCH3
            atom(5, "Br", 0, false),
            atom(10, "H", 0, false),
            atom(20, "H", 0, false),
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Single),
            bond(1, 3, PredictBondOrder::Single),
            bond(3, 4, PredictBondOrder::Single),
            bond(2, 5, PredictBondOrder::Single),
            bond(1, 10, PredictBondOrder::Single),
            bond(2, 20, PredictBondOrder::Single),
        ],
    };
    let pred = predict_nmr_1d(&mol);

    // Pure 2D dataset (no proton_1d, no carbon_1d) + explicit-H NoeDistance3D (10, 20).
    let data = JointNmrDataset {
        proton_1d: vec![],
        carbon_1d: vec![],
        cross_peaks_2d: vec![
            CrossPeakObs2D {
                id: "HSQC_1".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(true) },
                f2_ppm: pred_h(&pred, 1),
                f1_ppm: pred_c(&pred, 1),
                intensity: 100.0,
                is_negative: true,
            },
            CrossPeakObs2D {
                id: "HSQC_2".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(true) },
                f2_ppm: pred_h(&pred, 2),
                f1_ppm: pred_c(&pred, 2),
                intensity: 100.0,
                is_negative: true,
            },
            CrossPeakObs2D {
                id: "HSQC_4".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(false) },
                f2_ppm: pred_h(&pred, 4),
                f1_ppm: pred_c(&pred, 4),
                intensity: 100.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "HMBC_H4_C1".into(),
                kind: Experiment2DKind::Hmbc,
                f2_ppm: pred_h(&pred, 4),
                f1_ppm: pred_c(&pred, 1),
                intensity: 80.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "NOE_H10_H20".into(),
                kind: Experiment2DKind::Noesy {
                    intensity_class: NoeIntensityClass::Strong,
                },
                f2_ppm: pred_h(&pred, 1),
                f1_ppm: pred_h(&pred, 2),
                intensity: 90.0,
                is_negative: false,
            },
        ],
        // Explicit H atom IDs (10, 20) automatically resolve to parent heavy atoms (1, 2)!
        noe_distances_3d: vec![NoeDistance3D {
            atom_a: 10,
            atom_b: 20,
            effective_dist_angstrom: 2.4,
        }],
        hsqc_multiplicity_edited: true,
    };

    let report = solve_joint_1d_2d_assignment(&mol, &data);
    assert_eq!(report.contradictions.len(), 0);
    assert_eq!(report.consistency_verdict, "strongly_consistent");
    assert!(
        report
            .satisfied_correlations
            .iter()
            .any(|c| c.peak_id == "NOE_H10_H20" && c.noe_distance_angstrom == Some(2.4)),
        "expected explicit-H NOE resolved to heavy atoms 1 & 2: {:?}",
        report.satisfied_correlations
    );

    // Also verify quaternary carbon discovery from pure HSQC+HMBC on para-bromoanisole (no 1D).
    let para = build_para_bromoanisole();
    let para_pred = predict_nmr_1d(&para);
    let para_2d_only = JointNmrDataset {
        proton_1d: vec![],
        carbon_1d: vec![],
        cross_peaks_2d: vec![
            CrossPeakObs2D {
                id: "HSQC_2".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(false) },
                f2_ppm: pred_h(&para_pred, 2),
                f1_ppm: pred_c(&para_pred, 2),
                intensity: 100.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "HSQC_3".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(false) },
                f2_ppm: pred_h(&para_pred, 3),
                f1_ppm: pred_c(&para_pred, 3),
                intensity: 100.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "HSQC_8".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(false) },
                f2_ppm: pred_h(&para_pred, 8),
                f1_ppm: pred_c(&para_pred, 8),
                intensity: 100.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "HMBC_H8_C1".into(),
                kind: Experiment2DKind::Hmbc,
                f2_ppm: pred_h(&para_pred, 8),
                f1_ppm: pred_c(&para_pred, 1),
                intensity: 90.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "HMBC_H2_C4".into(),
                kind: Experiment2DKind::Hmbc,
                f2_ppm: pred_h(&para_pred, 2),
                f1_ppm: pred_c(&para_pred, 4),
                intensity: 85.0,
                is_negative: false,
            },
        ],
        noe_distances_3d: Vec::new(),
        hsqc_multiplicity_edited: true,
    };

    let para_rep = solve_joint_1d_2d_assignment(&para, &para_2d_only);
    assert_eq!(para_rep.contradictions.len(), 0);
    let c1_assign = para_rep.atom_assignments.iter().find(|a| a.atom_id == 1).unwrap();
    let c4_assign = para_rep.atom_assignments.iter().find(|a| a.atom_id == 4).unwrap();
    assert!(c1_assign.assigned_c_ppm.is_some(), "quaternary C1 should be assigned via HMBC F1");
    assert!(c4_assign.assigned_c_ppm.is_some(), "quaternary C4 should be assigned via HMBC F1");
}

#[test]
fn unedited_hsqc_diastereotopic_ch2_shares_1d_carbon_without_false_contradiction() {
    // Regression for AR-V05-2 P1-10: sec-butanol CH3(1)-CH(2)(OH(5))-CH2(3)-CH3(4) has a chiral
    // center at C2, making the adjacent C3 methylene protons Ha and Hb diastereotopic!
    // In an UNEDITED HSQC (`hsqc_multiplicity_edited: false`, `is_ch2: None`), both HSQC peaks
    // at C3's single 1D 13C resonance must link to that 1D carbon and satisfy without a -4.50
    // unexplained-peak contradiction.
    let sec_butanol = PredictMolecule {
        atoms: vec![
            atom(1, "C", 3, false),
            atom(2, "C", 1, false),
            atom(3, "C", 2, false), // diastereotopic CH2
            atom(4, "C", 3, false),
            atom(5, "O", 1, false),
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Single),
            bond(2, 5, PredictBondOrder::Single),
            bond(2, 3, PredictBondOrder::Single),
            bond(3, 4, PredictBondOrder::Single),
        ],
    };
    let pred = predict_nmr_1d(&sec_butanol);
    let h1 = pred_h(&pred, 1);
    let c1 = pred_c(&pred, 1);
    let h2 = pred_h(&pred, 2);
    let c2 = pred_c(&pred, 2);
    let h3 = pred_h(&pred, 3);
    let c3 = pred_c(&pred, 3);
    let h4 = pred_h(&pred, 4);
    let c4 = pred_c(&pred, 4);

    let data = JointNmrDataset {
        proton_1d: vec![
            ProtonSignalObs1D {
                id: "H1".into(),
                ppm: h1,
                integral_h: Some(3.0),
                multiplicity: Some("d".into()),
            },
            ProtonSignalObs1D {
                id: "H2".into(),
                ppm: h2,
                integral_h: Some(1.0),
                multiplicity: Some("m".into()),
            },
            ProtonSignalObs1D {
                id: "H3a".into(),
                ppm: h3 + 0.14,
                integral_h: Some(1.0),
                multiplicity: Some("m".into()),
            },
            ProtonSignalObs1D {
                id: "H3b".into(),
                ppm: h3 - 0.14,
                integral_h: Some(1.0),
                multiplicity: Some("m".into()),
            },
            ProtonSignalObs1D {
                id: "H4".into(),
                ppm: h4,
                integral_h: Some(3.0),
                multiplicity: Some("t".into()),
            },
        ],
        // Only ONE 1D 13C resonance for the diastereotopic CH2 carbon C3!
        carbon_1d: vec![
            CarbonSignalObs1D {
                id: "C1".into(),
                ppm: c1,
                h_count_hint: None,
                is_ch2: None,
            },
            CarbonSignalObs1D {
                id: "C2".into(),
                ppm: c2,
                h_count_hint: None,
                is_ch2: None,
            },
            CarbonSignalObs1D {
                id: "C3".into(),
                ppm: c3,
                h_count_hint: None,
                is_ch2: None,
            },
            CarbonSignalObs1D {
                id: "C4".into(),
                ppm: c4,
                h_count_hint: None,
                is_ch2: None,
            },
        ],
        cross_peaks_2d: vec![
            CrossPeakObs2D {
                id: "HSQC_C1".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: None },
                f2_ppm: h1,
                f1_ppm: c1,
                intensity: 100.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "HSQC_C2".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: None },
                f2_ppm: h2,
                f1_ppm: c2,
                intensity: 100.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "HSQC_C3_Ha".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: None },
                f2_ppm: h3 + 0.14,
                f1_ppm: c3,
                intensity: 100.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "HSQC_C3_Hb".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: None },
                f2_ppm: h3 - 0.14,
                f1_ppm: c3,
                intensity: 100.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "HSQC_C4".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: None },
                f2_ppm: h4,
                f1_ppm: c4,
                intensity: 100.0,
                is_negative: false,
            },
        ],
        noe_distances_3d: Vec::new(),
        hsqc_multiplicity_edited: false,
    };

    let report = solve_joint_1d_2d_assignment(&sec_butanol, &data);
    assert_eq!(
        report.contradictions.len(),
        0,
        "unedited HSQC diastereotopic CH2 partner must NOT produce contradictions: {:?}",
        report.contradictions
    );
    assert!(
        report
            .satisfied_correlations
            .iter()
            .any(|c| c.peak_id == "HSQC_C3_Ha"),
        "HSQC_C3_Ha should be satisfied"
    );
    assert!(
        report
            .satisfied_correlations
            .iter()
            .any(|c| c.peak_id == "HSQC_C3_Hb"),
        "HSQC_C3_Hb should be satisfied as diastereotopic CH2 partner"
    );
    let c3_assign = report
        .atom_assignments
        .iter()
        .find(|a| a.atom_id == 3)
        .expect("atom 3 assignment");
    assert_eq!(
        c3_assign.carbon_1d_id.as_deref(),
        Some("C3"),
        "CH2 carbon must stay linked to the real 1D C3 resonance"
    );

    // Adding a bogus 3rd HSQC peak on the same CH2 carbon MUST still flag a contradiction
    // (a CH2 carbon has at most 2 protons).
    let mut data_excess = data;
    data_excess.cross_peaks_2d.push(CrossPeakObs2D {
        id: "HSQC_C3_EXCESS".into(),
        kind: Experiment2DKind::Hsqc { is_ch2: None },
        f2_ppm: h3 + 0.35,
        f1_ppm: c3,
        intensity: 100.0,
        is_negative: false,
    });
    let report_excess = solve_joint_1d_2d_assignment(&sec_butanol, &data_excess);
    assert_eq!(
        report_excess.contradictions.len(),
        1,
        "3rd HSQC peak on a single CH2 carbon must be flagged as 1 contradiction: {:?}",
        report_excess.contradictions
    );
}

#[test]
fn multi_proton_noe_distances_on_same_heavy_pair_combine_via_r_minus_6_mean() {
    // Regression for AR-V05-2 P1-10: multiple NoeDistance3D entries sharing the same
    // `(heavy_a, heavy_b)` pair (e.g. 3 methyl protons or multi-conformer distances) must be
    // combined via `((1/N) * sum(r_ij^-6))^(-1/6)` rather than collapsed with `.min()`.
    let mol = PredictMolecule {
        atoms: vec![
            atom(1, "C", 2, false), // CH2-OH
            atom(2, "C", 3, false), // CH3
            atom(3, "O", 1, false),
        ],
        bonds: vec![
            bond(3, 1, PredictBondOrder::Single),
            bond(1, 2, PredictBondOrder::Single),
        ],
    };
    let pred = predict_nmr_1d(&mol);
    let h1 = pred_h(&pred, 1);
    let c1 = pred_c(&pred, 1);
    let h2 = pred_h(&pred, 2);
    let c2 = pred_c(&pred, 2);

    let dists = [2.2_f64, 4.5_f64, 4.5_f64];
    let expected_r_eff = boltzmann_effective_noe_distance(&[
        (1.0, dists[0]),
        (1.0, dists[1]),
        (1.0, dists[2]),
    ])
    .expect("valid r^-6 mean");
    assert!(
        expected_r_eff > 2.55 && expected_r_eff < 2.70,
        "expected ~2.633 Å (not .min() = 2.2 Å), got {expected_r_eff}"
    );

    let data = JointNmrDataset {
        proton_1d: vec![],
        carbon_1d: vec![],
        cross_peaks_2d: vec![
            CrossPeakObs2D {
                id: "HSQC_1".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(true) },
                f2_ppm: h1,
                f1_ppm: c1,
                intensity: 100.0,
                is_negative: true,
            },
            CrossPeakObs2D {
                id: "HSQC_2".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: Some(false) },
                f2_ppm: h2,
                f1_ppm: c2,
                intensity: 100.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "NOE_MULTI_PROTON".into(),
                kind: Experiment2DKind::Noesy {
                    intensity_class: NoeIntensityClass::Medium,
                },
                f2_ppm: h1,
                f1_ppm: h2,
                intensity: 75.0,
                is_negative: false,
            },
        ],
        // Mix (1, 2) and (2, 1) ordering to verify undirected r^-6 accumulation.
        noe_distances_3d: vec![
            NoeDistance3D {
                atom_a: 1,
                atom_b: 2,
                effective_dist_angstrom: dists[0],
            },
            NoeDistance3D {
                atom_a: 2,
                atom_b: 1,
                effective_dist_angstrom: dists[1],
            },
            NoeDistance3D {
                atom_a: 1,
                atom_b: 2,
                effective_dist_angstrom: dists[2],
            },
        ],
        hsqc_multiplicity_edited: true,
    };

    let report = solve_joint_1d_2d_assignment(&mol, &data);
    assert_eq!(report.contradictions.len(), 0);
    let noe_ev = report
        .satisfied_correlations
        .iter()
        .find(|c| c.peak_id == "NOE_MULTI_PROTON")
        .expect("NOE_MULTI_PROTON satisfied");
    assert_eq!(
        noe_ev.noe_distance_angstrom,
        Some(expected_r_eff),
        "NOE distance must be r^-6 mean ({expected_r_eff} Å), NOT .min() ({} Å)",
        dists[0]
    );
}

#[test]
fn red08_diastereotopic_ch2_protects_nearby_quaternary_carbon_and_opposite_polarity() {
    // RED-08 P1-1: 2,2-dimethyl-1-butanol: HO(7)-CH2(1)-C(2)(CH3(5))(CH3(6))-CH2(3)-CH3(4).
    // C2 is a quaternary aliphatic carbon; C3 is a diastereotopic CH2 (make it asymmetric by
    // placing -OH on C3 instead, or use 2-methyl-2-butanol-like scaffold with chiral center:
    // C1(CH3)-C2(quat, Me, OH)-CH2(3)-CH(4)(Me)-CH3? Even simpler:
    // 2,2-dimethyl-3-butanol: C1(CH3)-CH(2)(OH)-C(3)(CH3(5), CH3(6))-CH2(4)-CH3(7) -> C3 is quat,
    // C4 is CH2 near chiral C2!)
    let mol = PredictMolecule {
        atoms: vec![
            atom(1, "C", 3, false), // CH3 on C2
            atom(2, "C", 1, false), // CH-OH (chiral)
            atom(3, "C", 0, false), // quaternary C3
            atom(4, "C", 2, false), // diastereotopic CH2
            atom(5, "C", 3, false), // equiv Me on C3
            atom(6, "C", 3, false), // equiv Me on C3
            atom(7, "C", 3, false), // CH3 on C4
            atom(8, "O", 1, false), // -OH on C2
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Single),
            bond(2, 8, PredictBondOrder::Single),
            bond(2, 3, PredictBondOrder::Single),
            bond(3, 5, PredictBondOrder::Single),
            bond(3, 6, PredictBondOrder::Single),
            bond(3, 4, PredictBondOrder::Single),
            bond(4, 7, PredictBondOrder::Single),
        ],
    };
    let pred = predict_nmr_1d(&mol);
    let c4 = pred_c(&pred, 4);
    let h4 = pred_h(&pred, 4);
    // Place the quaternary 1D 13C peak C3 deliberately just +0.40 ppm from CH2 C4!
    let c3_near = c4 + 0.40;

    let data = JointNmrDataset {
        proton_1d: vec![],
        carbon_1d: vec![
            CarbonSignalObs1D { id: "C1".into(), ppm: pred_c(&pred, 1), h_count_hint: Some(3), is_ch2: Some(false) },
            CarbonSignalObs1D { id: "C2".into(), ppm: pred_c(&pred, 2), h_count_hint: Some(1), is_ch2: Some(false) },
            CarbonSignalObs1D { id: "C3_QUAT".into(), ppm: c3_near, h_count_hint: Some(0), is_ch2: None },
            CarbonSignalObs1D { id: "C4_CH2".into(), ppm: c4, h_count_hint: Some(2), is_ch2: Some(true) },
            CarbonSignalObs1D { id: "C56".into(), ppm: pred_c(&pred, 5), h_count_hint: Some(3), is_ch2: Some(false) },
            CarbonSignalObs1D { id: "C7".into(), ppm: pred_c(&pred, 7), h_count_hint: Some(3), is_ch2: Some(false) },
        ],
        cross_peaks_2d: vec![
            CrossPeakObs2D { id: "HSQC_1".into(), kind: Experiment2DKind::Hsqc { is_ch2: Some(false) }, f2_ppm: pred_h(&pred, 1), f1_ppm: pred_c(&pred, 1), intensity: 100.0, is_negative: false },
            CrossPeakObs2D { id: "HSQC_2".into(), kind: Experiment2DKind::Hsqc { is_ch2: Some(false) }, f2_ppm: pred_h(&pred, 2), f1_ppm: pred_c(&pred, 2), intensity: 100.0, is_negative: false },
            // Two diastereotopic CH2 HSQC peaks on C4 (f1 = c4), while C3_QUAT sits 0.40 ppm away!
            CrossPeakObs2D { id: "HSQC_4a".into(), kind: Experiment2DKind::Hsqc { is_ch2: Some(true) }, f2_ppm: h4 + 0.18, f1_ppm: c4, intensity: 100.0, is_negative: true },
            CrossPeakObs2D { id: "HSQC_4b".into(), kind: Experiment2DKind::Hsqc { is_ch2: Some(true) }, f2_ppm: h4 - 0.18, f1_ppm: c4, intensity: 100.0, is_negative: true },
            CrossPeakObs2D { id: "HSQC_56".into(), kind: Experiment2DKind::Hsqc { is_ch2: Some(false) }, f2_ppm: pred_h(&pred, 5), f1_ppm: pred_c(&pred, 5), intensity: 100.0, is_negative: false },
            CrossPeakObs2D { id: "HSQC_7".into(), kind: Experiment2DKind::Hsqc { is_ch2: Some(false) }, f2_ppm: pred_h(&pred, 7), f1_ppm: pred_c(&pred, 7), intensity: 100.0, is_negative: false },
            // HMBC from C5/C6 methyls (2J) and C7 methyl (3J) into quaternary C3_QUAT!
            CrossPeakObs2D { id: "HMBC_Me56_C3".into(), kind: Experiment2DKind::Hmbc, f2_ppm: pred_h(&pred, 5), f1_ppm: c3_near, intensity: 90.0, is_negative: false },
            CrossPeakObs2D { id: "HMBC_Me7_C3".into(), kind: Experiment2DKind::Hmbc, f2_ppm: pred_h(&pred, 7), f1_ppm: c3_near, intensity: 85.0, is_negative: false },
        ],
        noe_distances_3d: Vec::new(),
        hsqc_multiplicity_edited: true,
    };

    let rep = solve_joint_1d_2d_assignment(&mol, &data);
    assert_eq!(rep.contradictions.len(), 0, "contradictions: {:?}", rep.contradictions);
    let c3_assign = rep.atom_assignments.iter().find(|a| a.atom_id == 3).unwrap();
    assert_eq!(
        c3_assign.carbon_1d_id.as_deref(),
        Some("C3_QUAT"),
        "quaternary C3 must not be stolen by diastereotopic CH2 HSQC peak"
    );
    assert!(rep.satisfied_correlations.iter().any(|c| c.peak_id == "HMBC_Me56_C3"));
    assert!(rep.satisfied_correlations.iter().any(|c| c.peak_id == "HMBC_Me7_C3"));
}

#[test]
fn red08_diastereotopic_hb_visible_in_2d_and_partner_shift_bounded() {
    // RED-08 P1-2: sec-butanol with |H3a - H3b| = 0.28 ppm (> H_MATCH_TOL_2D_PPM = 0.15 ppm).
    // Hb correlations in COSY (geminal + vicinal), HMBC, and NOESY must all satisfy cleanly!
    let sec_butanol = PredictMolecule {
        atoms: vec![
            atom(1, "C", 3, false),
            atom(2, "C", 1, false),
            atom(3, "C", 2, false),
            atom(4, "C", 3, false),
            atom(5, "O", 1, false),
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Single),
            bond(2, 5, PredictBondOrder::Single),
            bond(2, 3, PredictBondOrder::Single),
            bond(3, 4, PredictBondOrder::Single),
        ],
    };
    let pred = predict_nmr_1d(&sec_butanol);
    let (h1, c1) = (pred_h(&pred, 1), pred_c(&pred, 1));
    let (h2, c2) = (pred_h(&pred, 2), pred_c(&pred, 2));
    let (h3, c3) = (pred_h(&pred, 3), pred_c(&pred, 3));
    let (h4, c4) = (pred_h(&pred, 4), pred_c(&pred, 4));
    let h3a = h3 + 0.14;
    let h3b = h3 - 0.14; // 0.28 ppm away from h3a!

    let data = JointNmrDataset {
        proton_1d: vec![],
        carbon_1d: vec![
            CarbonSignalObs1D { id: "C1".into(), ppm: c1, h_count_hint: None, is_ch2: None },
            CarbonSignalObs1D { id: "C2".into(), ppm: c2, h_count_hint: None, is_ch2: None },
            CarbonSignalObs1D { id: "C3".into(), ppm: c3, h_count_hint: None, is_ch2: None },
            CarbonSignalObs1D { id: "C4".into(), ppm: c4, h_count_hint: None, is_ch2: None },
        ],
        cross_peaks_2d: vec![
            CrossPeakObs2D { id: "HSQC_1".into(), kind: Experiment2DKind::Hsqc { is_ch2: Some(false) }, f2_ppm: h1, f1_ppm: c1, intensity: 100.0, is_negative: false },
            CrossPeakObs2D { id: "HSQC_2".into(), kind: Experiment2DKind::Hsqc { is_ch2: Some(false) }, f2_ppm: h2, f1_ppm: c2, intensity: 100.0, is_negative: false },
            CrossPeakObs2D { id: "HSQC_3a".into(), kind: Experiment2DKind::Hsqc { is_ch2: Some(true) }, f2_ppm: h3a, f1_ppm: c3, intensity: 100.0, is_negative: true },
            CrossPeakObs2D { id: "HSQC_3b".into(), kind: Experiment2DKind::Hsqc { is_ch2: Some(true) }, f2_ppm: h3b, f1_ppm: c3, intensity: 100.0, is_negative: true },
            CrossPeakObs2D { id: "HSQC_4".into(), kind: Experiment2DKind::Hsqc { is_ch2: Some(false) }, f2_ppm: h4, f1_ppm: c4, intensity: 100.0, is_negative: false },
            // Geminal 2J COSY between H3a and H3b:
            CrossPeakObs2D { id: "COSY_GEM_3a_3b".into(), kind: Experiment2DKind::Cosy, f2_ppm: h3a, f1_ppm: h3b, intensity: 90.0, is_negative: false },
            // Vicinal COSY from Hb to H2:
            CrossPeakObs2D { id: "COSY_3b_2".into(), kind: Experiment2DKind::Cosy, f2_ppm: h3b, f1_ppm: h2, intensity: 85.0, is_negative: false },
            // HMBC from Hb to C1 (3J):
            CrossPeakObs2D { id: "HMBC_3b_C1".into(), kind: Experiment2DKind::Hmbc, f2_ppm: h3b, f1_ppm: c1, intensity: 80.0, is_negative: false },
            // NOESY from Hb to H2:
            CrossPeakObs2D { id: "NOESY_3b_2".into(), kind: Experiment2DKind::Noesy { intensity_class: NoeIntensityClass::Strong }, f2_ppm: h3b, f1_ppm: h2, intensity: 90.0, is_negative: false },
        ],
        noe_distances_3d: vec![NoeDistance3D {
            atom_a: 3,
            atom_b: 2,
            effective_dist_angstrom: 2.5,
        }],
        hsqc_multiplicity_edited: true,
    };

    let rep = solve_joint_1d_2d_assignment(&sec_butanol, &data);
    assert_eq!(rep.contradictions.len(), 0, "contradictions: {:?}", rep.contradictions);
    for pid in ["COSY_GEM_3a_3b", "COSY_3b_2", "HMBC_3b_C1", "NOESY_3b_2"] {
        assert!(
            rep.satisfied_correlations.iter().any(|c| c.peak_id == pid),
            "expected Hb correlation {pid} to be satisfied: {:?}",
            rep.satisfied_correlations
        );
    }

    // Conversely, an unrelated unedited HSQC peak at matching deltaC = c3 but 5.5 ppm away in 1H
    // must be rejected (flagged as contradiction), NOT awarded diastereotopic partner credit.
    let bad_partner_data = JointNmrDataset {
        proton_1d: vec![],
        carbon_1d: vec![],
        cross_peaks_2d: vec![
            CrossPeakObs2D { id: "HSQC_1".into(), kind: Experiment2DKind::Hsqc { is_ch2: None }, f2_ppm: h1, f1_ppm: c1, intensity: 100.0, is_negative: false },
            CrossPeakObs2D { id: "HSQC_2".into(), kind: Experiment2DKind::Hsqc { is_ch2: None }, f2_ppm: h2, f1_ppm: c2, intensity: 100.0, is_negative: false },
            CrossPeakObs2D { id: "HSQC_3a".into(), kind: Experiment2DKind::Hsqc { is_ch2: None }, f2_ppm: h3, f1_ppm: c3, intensity: 100.0, is_negative: false },
            CrossPeakObs2D { id: "HSQC_4".into(), kind: Experiment2DKind::Hsqc { is_ch2: None }, f2_ppm: h4, f1_ppm: c4, intensity: 100.0, is_negative: false },
            CrossPeakObs2D { id: "HSQC_WILD_FAR_H".into(), kind: Experiment2DKind::Hsqc { is_ch2: None }, f2_ppm: h3 + 5.5, f1_ppm: c3, intensity: 100.0, is_negative: false },
        ],
        noe_distances_3d: Vec::new(),
        hsqc_multiplicity_edited: false,
    };
    let bad_rep = solve_joint_1d_2d_assignment(&sec_butanol, &bad_partner_data);
    assert!(
        bad_rep.contradictions.iter().any(|c| c.peak_id == "HSQC_WILD_FAR_H"),
        "5.5 ppm away HSQC peak must NOT be accepted as diastereotopic CH2 partner: {:?}",
        bad_rep.contradictions
    );
}

#[test]
fn red08_extreme_finite_json_safety_3cycle_budget_and_symmetric_ch2_noe_r6() {
    // RED-08 P1-4: Extreme finite shifts / NOE distances (1e306) must round-trip through JSON
    // with all-finite values (never Inf -> null).
    let mol = build_para_bromoanisole();
    let pred = predict_nmr_1d(&mol);
    let extreme_data = JointNmrDataset {
        proton_1d: vec![ProtonSignalObs1D {
            id: "H_EXT".into(),
            ppm: 1e306,
            integral_h: Some(1.0),
            multiplicity: None,
        }],
        carbon_1d: vec![CarbonSignalObs1D {
            id: "C_EXT".into(),
            ppm: 1e306,
            h_count_hint: None,
            is_ch2: None,
        }],
        cross_peaks_2d: vec![
            CrossPeakObs2D { id: "HSQC_2".into(), kind: Experiment2DKind::Hsqc { is_ch2: Some(false) }, f2_ppm: pred_h(&pred, 2), f1_ppm: pred_c(&pred, 2), intensity: 100.0, is_negative: false },
            CrossPeakObs2D { id: "HSQC_3".into(), kind: Experiment2DKind::Hsqc { is_ch2: Some(false) }, f2_ppm: pred_h(&pred, 3), f1_ppm: pred_c(&pred, 3), intensity: 100.0, is_negative: false },
            CrossPeakObs2D { id: "NOE_EXT".into(), kind: Experiment2DKind::Noesy { intensity_class: NoeIntensityClass::Strong }, f2_ppm: pred_h(&pred, 2), f1_ppm: pred_h(&pred, 3), intensity: 50.0, is_negative: false },
        ],
        noe_distances_3d: vec![NoeDistance3D {
            atom_a: 2,
            atom_b: 3,
            effective_dist_angstrom: 1e306,
        }],
        hsqc_multiplicity_edited: true,
    };
    let ext_rep = solve_joint_1d_2d_assignment(&mol, &extreme_data);
    let json = serde_json::to_string(&ext_rep).expect("serialize extreme JointAssignmentReport");
    let decoded: JointAssignmentReport =
        serde_json::from_str(&json).expect("deserialize extreme JointAssignmentReport");
    assert_eq!(ext_rep, decoded);
    assert!(decoded.overall_score.is_finite());

    // RED-08 P1-6: Large 40-carbon chain with ambiguous shifts finishes quickly under MAX_3CYCLE_EVALS.
    let mut big_atoms = Vec::new();
    let mut big_bonds = Vec::new();
    for id in 1..=40u64 {
        big_atoms.push(atom(id, "C", if id == 1 || id == 40 { 3 } else { 2 }, false));
        if id > 1 {
            big_bonds.push(bond(id - 1, id, PredictBondOrder::Single));
        }
    }
    // Break symmetry with an -OH on C1.
    big_atoms.push(atom(41, "O", 1, false));
    big_bonds.push(bond(41, 1, PredictBondOrder::Single));
    let big_mol = PredictMolecule { atoms: big_atoms, bonds: big_bonds };
    let big_pred = predict_nmr_1d(&big_mol);
    let mut big_peaks = Vec::new();
    for id in 1..=40u64 {
        big_peaks.push(CrossPeakObs2D {
            id: format!("HSQC_{id}"),
            kind: Experiment2DKind::Hsqc { is_ch2: Some(id > 1 && id < 40) },
            f2_ppm: pred_h(&big_pred, id) + 0.02 * ((id % 3) as f64 - 1.0),
            f1_ppm: pred_c(&big_pred, id) + 0.3 * ((id % 5) as f64 - 2.0),
            intensity: 100.0,
            is_negative: id > 1 && id < 40,
        });
    }
    for id in 1..40u64 {
        big_peaks.push(CrossPeakObs2D {
            id: format!("COSY_{id}"),
            kind: Experiment2DKind::Cosy,
            f2_ppm: pred_h(&big_pred, id),
            f1_ppm: pred_h(&big_pred, id + 1),
            intensity: 80.0,
            is_negative: false,
        });
    }
    let big_data = JointNmrDataset {
        proton_1d: vec![],
        carbon_1d: vec![],
        cross_peaks_2d: big_peaks,
        noe_distances_3d: vec![],
        hsqc_multiplicity_edited: true,
    };
    let t0 = std::time::Instant::now();
    let big_rep = solve_joint_1d_2d_assignment(&big_mol, &big_data);
    assert!(big_rep.overall_score.is_finite());
    let max_secs = if cfg!(debug_assertions) { 20.0 } else { 5.0 };
    assert!(
        t0.elapsed().as_secs_f64() < max_secs,
        "40-carbon assignment stalled: {:?} (limit {max_secs}s)",
        t0.elapsed()
    );

    // RED-08 P2-1 & P2-2: Symmetric 4-methylcyclohexanol has equivalent CH2 pair {C2, C6}
    // (atom_ids.len() == 2). Geminal COSY on {C2, C6} must satisfy as geminal 2J(H,H), and
    // symmetry-group NOE distances must use r^-6 averaging instead of .min().
    let cyc = PredictMolecule {
        atoms: vec![
            atom(1, "C", 1, false), // CH-OH
            atom(2, "C", 2, false), // CH2 equiv to C6
            atom(3, "C", 2, false), // CH2 equiv to C5
            atom(4, "C", 1, false), // CH-Me
            atom(5, "C", 2, false), // CH2 equiv to C3
            atom(6, "C", 2, false), // CH2 equiv to C2
            atom(7, "O", 1, false), // -OH on C1
            atom(8, "C", 3, false), // -CH3 on C4
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Single),
            bond(2, 3, PredictBondOrder::Single),
            bond(3, 4, PredictBondOrder::Single),
            bond(4, 5, PredictBondOrder::Single),
            bond(5, 6, PredictBondOrder::Single),
            bond(6, 1, PredictBondOrder::Single),
            bond(1, 7, PredictBondOrder::Single),
            bond(4, 8, PredictBondOrder::Single),
        ],
    };
    let cyc_pred = predict_nmr_1d(&cyc);
    let (h1, c1) = (pred_h(&cyc_pred, 1), pred_c(&cyc_pred, 1));
    let (h2, c2) = (pred_h(&cyc_pred, 2), pred_c(&cyc_pred, 2));
    let (h2a, h2b) = (h2 + 0.20, h2 - 0.20);
    let cyc_data = JointNmrDataset {
        proton_1d: vec![],
        carbon_1d: vec![],
        cross_peaks_2d: vec![
            CrossPeakObs2D { id: "HSQC_1".into(), kind: Experiment2DKind::Hsqc { is_ch2: Some(false) }, f2_ppm: h1, f1_ppm: c1, intensity: 100.0, is_negative: false },
            CrossPeakObs2D { id: "HSQC_2a".into(), kind: Experiment2DKind::Hsqc { is_ch2: Some(true) }, f2_ppm: h2a, f1_ppm: c2, intensity: 100.0, is_negative: true },
            CrossPeakObs2D { id: "HSQC_2b".into(), kind: Experiment2DKind::Hsqc { is_ch2: Some(true) }, f2_ppm: h2b, f1_ppm: c2, intensity: 100.0, is_negative: true },
            CrossPeakObs2D { id: "COSY_SYM_GEM".into(), kind: Experiment2DKind::Cosy, f2_ppm: h2a, f1_ppm: h2b, intensity: 90.0, is_negative: false },
            CrossPeakObs2D { id: "NOE_1_26".into(), kind: Experiment2DKind::Noesy { intensity_class: NoeIntensityClass::Medium }, f2_ppm: h1, f1_ppm: h2a, intensity: 70.0, is_negative: false },
        ],
        // Asymmetric distances to the two equivalent carbons C2 (2.4 Å) and C6 (4.2 Å):
        // r^-6 average is ~2.69 Å (not .min() = 2.4 Å).
        noe_distances_3d: vec![
            NoeDistance3D { atom_a: 1, atom_b: 2, effective_dist_angstrom: 2.4 },
            NoeDistance3D { atom_a: 1, atom_b: 6, effective_dist_angstrom: 4.2 },
        ],
        hsqc_multiplicity_edited: true,
    };
    let cyc_rep = solve_joint_1d_2d_assignment(&cyc, &cyc_data);
    assert_eq!(cyc_rep.contradictions.len(), 0, "contradictions: {:?}", cyc_rep.contradictions);
    let gem = cyc_rep
        .satisfied_correlations
        .iter()
        .find(|c| c.peak_id == "COSY_SYM_GEM")
        .expect("symmetric CH2 geminal COSY must satisfy");
    assert_eq!(gem.bond_distance, Some(0));
    let noe = cyc_rep
        .satisfied_correlations
        .iter()
        .find(|c| c.peak_id == "NOE_1_26")
        .expect("symmetric group NOE must satisfy");
    let want_r6 = boltzmann_effective_noe_distance(&[(1.0, 2.4), (1.0, 4.2)]).unwrap();
    assert_eq!(noe.noe_distance_angstrom, Some(want_r6));
}

#[test]
fn vfy02_p1_2_unedited_hsqc_two_non_equivalent_aromatic_ch_peaks_assign_cleanly() {
    // Regression for VFY-02 P1-2: two non-equivalent aromatic CH carbons with close 13C shifts
    // (128.50 & 128.55 ppm, |ΔC| = 0.05 <= 0.08 ppm) and distinct 1H shifts (7.20 & 7.40 ppm)
    // in an UNEDITED HSQC (`hsqc_multiplicity_edited: false`, `carbon_1d: []`, `is_ch2: None`)
    // must NOT be pre-grouped into a synthetic CH2 anchor or stamped with `obs_c.is_ch2 = Some(true)`.

    // 1. 1,2-dichlorobenzene: 2 non-equivalent aromatic CH groups ({C3, C6} ortho to Cl and
    //    {C4, C5} meta to Cl) + 1 quaternary group ({C1, C2}).
    let o_dcb = PredictMolecule {
        atoms: vec![
            atom(1, "C", 0, true),  // C-Cl
            atom(2, "C", 0, true),  // C-Cl
            atom(3, "C", 1, true),  // aromatic CH (ortho to Cl)
            atom(4, "C", 1, true),  // aromatic CH (meta to Cl)
            atom(5, "C", 1, true),  // aromatic CH (meta to Cl)
            atom(6, "C", 1, true),  // aromatic CH (ortho to Cl)
            atom(7, "Cl", 0, false),
            atom(8, "Cl", 0, false),
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Aromatic),
            bond(2, 3, PredictBondOrder::Aromatic),
            bond(3, 4, PredictBondOrder::Aromatic),
            bond(4, 5, PredictBondOrder::Aromatic),
            bond(5, 6, PredictBondOrder::Aromatic),
            bond(6, 1, PredictBondOrder::Aromatic),
            bond(1, 7, PredictBondOrder::Single),
            bond(2, 8, PredictBondOrder::Single),
        ],
    };

    // 2. 1-bromo-2,3,4-trichlorobenzene: 2 single-atom non-equivalent aromatic CH carbons (C5, C6).
    let asym_aryl = PredictMolecule {
        atoms: vec![
            atom(1, "C", 0, true),  // C-Br
            atom(2, "C", 0, true),  // C-Cl
            atom(3, "C", 0, true),  // C-Cl
            atom(4, "C", 0, true),  // C-Cl
            atom(5, "C", 1, true),  // aromatic CH (ortho to Cl)
            atom(6, "C", 1, true),  // aromatic CH (ortho to Br)
            atom(7, "Br", 0, false),
            atom(8, "Cl", 0, false),
            atom(9, "Cl", 0, false),
            atom(10, "Cl", 0, false),
        ],
        bonds: vec![
            bond(1, 2, PredictBondOrder::Aromatic),
            bond(2, 3, PredictBondOrder::Aromatic),
            bond(3, 4, PredictBondOrder::Aromatic),
            bond(4, 5, PredictBondOrder::Aromatic),
            bond(5, 6, PredictBondOrder::Aromatic),
            bond(6, 1, PredictBondOrder::Aromatic),
            bond(1, 7, PredictBondOrder::Single),
            bond(2, 8, PredictBondOrder::Single),
            bond(3, 9, PredictBondOrder::Single),
            bond(4, 10, PredictBondOrder::Single),
        ],
    };

    let make_data = |c2_ppm: f64| JointNmrDataset {
        proton_1d: vec![],
        carbon_1d: vec![],
        cross_peaks_2d: vec![
            CrossPeakObs2D {
                id: "HSQC_AR1".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: None },
                f2_ppm: 7.20,
                f1_ppm: 128.50,
                intensity: 100.0,
                is_negative: false,
            },
            CrossPeakObs2D {
                id: "HSQC_AR2".into(),
                kind: Experiment2DKind::Hsqc { is_ch2: None },
                f2_ppm: 7.40,
                f1_ppm: c2_ppm,
                intensity: 100.0,
                is_negative: false,
            },
        ],
        noe_distances_3d: vec![],
        hsqc_multiplicity_edited: false,
    };

    for (label, mol, ch_a, ch_b) in [
        ("o_dichlorobenzene", &o_dcb, 3u64, 4u64),
        ("1_bromo_234_trichlorobenzene", &asym_aryl, 5u64, 6u64),
    ] {
        let close_rep = solve_joint_1d_2d_assignment(mol, &make_data(128.55));
        assert_eq!(
            close_rep.contradictions.len(),
            0,
            "{label}: unexpected contradictions on close unedited aromatic CH peaks: {:?}",
            close_rep.contradictions
        );
        assert_eq!(
            close_rep.satisfied_correlations.len(),
            2,
            "{label}: both HSQC_AR1 and HSQC_AR2 must be satisfied: {:?}",
            close_rep.satisfied_correlations
        );
        assert!(
            matches!(
                close_rep.consistency_verdict.as_str(),
                "consistent" | "strongly_consistent"
            ),
            "{label}: expected consistent verdict, got {:?} (score={})",
            close_rep.consistency_verdict,
            close_rep.overall_score
        );

        let a_assign = close_rep.atom_assignments.iter().find(|a| a.atom_id == ch_a).unwrap();
        let b_assign = close_rep.atom_assignments.iter().find(|a| a.atom_id == ch_b).unwrap();
        assert!(a_assign.hsqc_peak_id.is_some(), "{label}: atom {ch_a} unassigned");
        assert!(b_assign.hsqc_peak_id.is_some(), "{label}: atom {ch_b} unassigned");
        assert_ne!(
            a_assign.hsqc_peak_id, b_assign.hsqc_peak_id,
            "{label}: two non-equivalent CH carbons must take distinct HSQC peaks"
        );
        assert_eq!(a_assign.hsqc_ch2_polarity_matched, None);
        assert_eq!(b_assign.hsqc_ch2_polarity_matched, None);

        // Moving the second peak from 128.55 (|ΔC|=0.05) to 128.65 (|ΔC|=0.15 > 0.08) must NOT
        // jump the score by a fabricated c_is_ch2 != pred_ch2 (-5.00) penalty!
        let spaced_rep = solve_joint_1d_2d_assignment(mol, &make_data(128.65));
        assert!(
            (close_rep.overall_score - spaced_rep.overall_score).abs() < 1.5,
            "{label}: score discrepancy reveals fabricated CH2 penalty: close={} vs spaced={}",
            close_rep.overall_score,
            spaced_rep.overall_score
        );
    }
}

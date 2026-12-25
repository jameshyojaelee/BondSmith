//! Comprehensive integration tests for BondSmith v1.1's 25-gate deterministic
//! chemistry & spectroscopy verifier and closed-loop Proposer -> Critic -> Verifier -> Repair
//! CASE engine (`bondsmith_ai::rdkit_gates`).

use bondsmith_ai::AiError;
use bondsmith_ai::case_referee::{CaseRefereeRequest, compute_candidate_hrms_mh};
use bondsmith_ai::rdkit_gates::{
    CandidateProposal, CarbonMultiplicityCounts, CaseObservedEvidence, CaseVerificationLoopConfig,
    CaseVerificationLoopReport, CaseVerificationRequest, GateEvalContext, GateFamily, GateId,
    GateStatus, TOTAL_GATES, evaluate_25_chemistry_gates, evaluate_cohort_25_gates,
    format_verification_markdown, run_case_verification_request, run_closed_loop_case_verification,
};
use serde_json::Value;

fn assert_gate_status(smiles: &str, ctx: &GateEvalContext, gate: GateId, expected: GateStatus) {
    let report = evaluate_25_chemistry_gates(smiles, ctx);
    assert_eq!(report.outcomes.len(), TOTAL_GATES);
    if std::env::var("BONDSMITH_REQUIRE_RDKIT").as_deref() == Ok("1")
        && report.outcome(GateId::G01).map(|o| o.status) == Some(GateStatus::Pass)
    {
        assert!(
            report.used_rdkit,
            "BONDSMITH_REQUIRE_RDKIT=1 was set, but `{smiles}` did not use RDKit"
        );
    }
    let outcome = report
        .outcome(gate)
        .unwrap_or_else(|| panic!("missing outcome for {gate}"));
    assert_eq!(
        outcome.status, expected,
        "expected {gate} = {expected:?} for `{smiles}`, got {:?} ({}; remediation: {:?})",
        outcome.status, outcome.message, outcome.remediation
    );
    if expected == GateStatus::Fail {
        assert!(
            outcome.remediation.as_deref().is_some_and(|r| !r.is_empty()),
            "failed gate {gate} for `{smiles}` must include non-empty remediation"
        );
    }
    assert!(
        !outcome.message.contains('\u{2014}'),
        "gate {gate} message must not contain em dashes: {}",
        outcome.message
    );
    if let Some(ref rem) = outcome.remediation {
        assert!(
            !rem.contains('\u{2014}'),
            "gate {gate} remediation must not contain em dashes: {rem}"
        );
    }
}

// ============================================================================
// Family 1: Valence & Electronic Sanity (G01 - G05)
// ============================================================================

#[test]
fn family1_valence_electronic_gates_g01_to_g05() {
    let ctx = GateEvalContext::default();

    // G01: malformed SMILES fails parsing; valid molecule passes.
    assert_gate_status("", &ctx, GateId::G01, GateStatus::Fail);
    assert_gate_status("C(((C", &ctx, GateId::G01, GateStatus::Fail);
    assert_gate_status("C1CCC", &ctx, GateId::G01, GateStatus::Fail);
    assert_gate_status("CCO", &ctx, GateId::G01, GateStatus::Pass);

    // G02: pentavalent carbon, neutral trivalent oxygen, divalent fluorine, pentavalent N fail G02.
    assert_gate_status("C(C)(C)(C)(C)C", &ctx, GateId::G02, GateStatus::Fail);
    assert_gate_status("O(C)(C)C", &ctx, GateId::G02, GateStatus::Fail);
    assert_gate_status("CF(C)", &ctx, GateId::G02, GateStatus::Fail);
    assert_gate_status("N(C)(C)(C)(C)C", &ctx, GateId::G02, GateStatus::Fail);
    // Valid zwitterionic nitrobenzene, DMSO, and phosphoric acid pass G02.
    assert_gate_status("[O-][N+](=O)c1ccccc1", &ctx, GateId::G02, GateStatus::Pass);
    assert_gate_status("CS(=O)C", &ctx, GateId::G02, GateStatus::Pass);
    assert_gate_status("O=P(O)(O)O", &ctx, GateId::G02, GateStatus::Pass);

    // G03: wrong net charge, extreme charge, and adjacent like charges fail G03.
    assert_gate_status("[NH4+]", &ctx, GateId::G03, GateStatus::Fail);
    assert_gate_status("C[N+](C)(C)[N+](C)(C)C", &ctx, GateId::G03, GateStatus::Fail);
    // Valid net-zero zwitterion passes G03; +1 ammonium passes when expected_net_charge == 1.
    assert_gate_status("[O-][N+](=O)c1ccccc1", &ctx, GateId::G03, GateStatus::Pass);
    let cat_ctx = GateEvalContext {
        expected_net_charge: 1,
        ..GateEvalContext::default()
    };
    assert_gate_status("[NH4+]", &cat_ctx, GateId::G03, GateStatus::Pass);

    // G04: unpaired carbon radical fails by default, passes when allow_radicals == true.
    assert_gate_status("C[CH2]", &ctx, GateId::G04, GateStatus::Fail);
    let rad_ctx = GateEvalContext {
        allow_radicals: true,
        ..GateEvalContext::default()
    };
    assert_gate_status("C[CH2]", &rad_ctx, GateId::G04, GateStatus::Pass);

    // G05: 6-membered cyclohexyne and cyclic allene fail G05; 8-membered & acyclic pass.
    assert_gate_status("C1CCC#CC1", &ctx, GateId::G05, GateStatus::Fail);
    assert_gate_status("C1CC=C=CC1", &ctx, GateId::G05, GateStatus::Fail);
    assert_gate_status("C1CCCCC#CC1", &ctx, GateId::G05, GateStatus::Pass);
    assert_gate_status("CC=C=CC", &ctx, GateId::G05, GateStatus::Pass);
}

// ============================================================================
// Family 2: Formula, Mass & Unsaturation (G06 - G10)
// ============================================================================

#[test]
fn family2_formula_mass_unsaturation_gates_g06_to_g10() {
    let base = GateEvalContext::default();

    // G06: skipped when no target formula is given; fails on mismatch; passes on match.
    assert_gate_status("CC(=O)Oc1ccccc1C(=O)O", &base, GateId::G06, GateStatus::Skipped);
    let f_ctx = GateEvalContext {
        target_formula: Some("C9H8O4".to_owned()),
        ..GateEvalContext::default()
    };
    assert_gate_status("CC(=O)c1ccccc1", &f_ctx, GateId::G06, GateStatus::Fail);
    assert_gate_status("CC(=O)Oc1ccccc1C(=O)O", &f_ctx, GateId::G06, GateStatus::Pass);

    // G07: exact mass tolerance check (both neutral mass and [M+H]+).
    let (_, aspir_neutral, aspir_mh) =
        compute_candidate_hrms_mh("CC(=O)Oc1ccccc1C(=O)O").expect("aspirin exact mass");
    let m_ctx = GateEvalContext {
        target_exact_mass_da: Some(aspir_neutral),
        hrms_ppm_tol: 5.0,
        ..GateEvalContext::default()
    };
    assert_gate_status("CC(=O)Oc1ccccc1C(=O)O", &m_ctx, GateId::G07, GateStatus::Pass);
    assert_gate_status("CC(=O)c1ccccc1", &m_ctx, GateId::G07, GateStatus::Fail);

    let mh_ctx = GateEvalContext {
        observed_hrms_mh: Some(aspir_mh * (1.0 + 1.5e-6)),
        hrms_ppm_tol: 5.0,
        ..GateEvalContext::default()
    };
    assert_gate_status("CC(=O)Oc1ccccc1C(=O)O", &mh_ctx, GateId::G07, GateStatus::Pass);

    // G08: DBE parity against target formula.
    let dbe_ctx = GateEvalContext {
        target_formula: Some("C6H6".to_owned()), // DBE = 4.0
        ..GateEvalContext::default()
    };
    assert_gate_status("C1CCCCC1", &dbe_ctx, GateId::G08, GateStatus::Fail); // DBE = 1.0
    assert_gate_status("c1ccccc1", &dbe_ctx, GateId::G08, GateStatus::Pass); // DBE = 4.0

    // G09: Nitrogen Rule parity against odd neutral target mass (pyridine: 79.0422 Da, 1 N).
    let (_, pyr_neutral, _) = compute_candidate_hrms_mh("c1ccncc1").expect("pyridine exact mass");
    let nr_ctx = GateEvalContext {
        target_exact_mass_da: Some(pyr_neutral),
        ..GateEvalContext::default()
    };
    assert_gate_status("c1ccccc1", &nr_ctx, GateId::G09, GateStatus::Fail); // 0 N vs odd mass 79
    assert_gate_status("c1ccncc1", &nr_ctx, GateId::G09, GateStatus::Pass); // 1 N vs odd mass 79

    // G10: single connected component check.
    assert_gate_status("c1ccccc1.O", &base, GateId::G10, GateStatus::Fail);
    assert_gate_status("c1ccccc1", &base, GateId::G10, GateStatus::Pass);
    let mc_ctx = GateEvalContext {
        allow_multi_component: true,
        ..GateEvalContext::default()
    };
    assert_gate_status("c1ccccc1.O", &mc_ctx, GateId::G10, GateStatus::Pass);
}

// ============================================================================
// Family 3: Ring Strain, Bredt & Topology (G11 - G15)
// ============================================================================

#[test]
fn family3_ring_strain_bredt_topology_gates_g11_to_g15() {
    let ctx = GateEvalContext::default();

    // G11: Bredt's rule bridgehead alkenes in <= 8-atom bridged ring systems (and adamantene) fail G11.
    assert_gate_status("C1=C2CCC1CC2", &ctx, GateId::G11, GateStatus::Fail); // norborn-1-ene (7 atoms)
    assert_gate_status("C12=CCC(CC1)CC2", &ctx, GateId::G11, GateStatus::Fail); // bicyclo[2.2.2]oct-1-ene (8 atoms)
    assert_gate_status("C1=C2CC3CC1CC(C2)C3", &ctx, GateId::G11, GateStatus::Fail); // adamantene (6-6 bridgehead alkene)
    // Non-bridgehead norbornene and fused octalins / aromatics MUST pass G11.
    assert_gate_status("C1=CC2CCC1C2", &ctx, GateId::G11, GateStatus::Pass); // norbornene
    assert_gate_status("C1=CC2CCCCC2CC1", &ctx, GateId::G11, GateStatus::Pass); // delta-1,9-octalin (fused)
    assert_gate_status("C1CCC2=C(C1)CCCC2", &ctx, GateId::G11, GateStatus::Pass); // delta-9,10-octalin (fused)
    assert_gate_status("c1ccc2ccccc2c1", &ctx, GateId::G11, GateStatus::Pass); // naphthalene

    // G12: trans-cyclohexene (`C1CC/C=C/C1`), ring-closure trans, exocyclic-marked trans,
    // and trans-cycloheptene fail G12 even though RDKit strips small-ring trans markers;
    // cis-cyclohexene and trans-cyclooctene pass G12.
    assert_gate_status("C1CC/C=C/C1", &ctx, GateId::G12, GateStatus::Fail);
    assert_gate_status("C/1=C\\CCCC1", &ctx, GateId::G12, GateStatus::Fail);
    assert_gate_status("C1CC(/C)=C/C1", &ctx, GateId::G12, GateStatus::Fail);
    assert_gate_status("C1CCC/C=C/C1", &ctx, GateId::G12, GateStatus::Fail);
    assert_gate_status("C1CC/C=C\\C1", &ctx, GateId::G12, GateStatus::Pass);
    assert_gate_status("C/1=C/CCCC1", &ctx, GateId::G12, GateStatus::Pass);
    assert_gate_status("C1CC(/C)=C\\C1", &ctx, GateId::G12, GateStatus::Pass);
    assert_gate_status("C1CCCC/C=C/C1", &ctx, GateId::G12, GateStatus::Pass);
    assert_gate_status("C/C=C/C", &ctx, GateId::G12, GateStatus::Pass);

    // G13: cyclopropadiene, oxirene (4-pi 3-ring), and cyclobutadiene fail G13.
    assert_gate_status("C1=C=C1", &ctx, GateId::G13, GateStatus::Fail);
    assert_gate_status("C1=CO1", &ctx, GateId::G13, GateStatus::Fail);
    assert_gate_status("C1=CC=C1", &ctx, GateId::G13, GateStatus::Fail);
    // Stable small rings pass G13.
    assert_gate_status("C1CC1", &ctx, GateId::G13, GateStatus::Pass);
    assert_gate_status("C1CO1", &ctx, GateId::G13, GateStatus::Pass);
    assert_gate_status("C1=CCC1", &ctx, GateId::G13, GateStatus::Pass);
    assert_gate_status("O=C1CCN1", &ctx, GateId::G13, GateStatus::Pass);

    // G14: tetrahedrane, spiropentadiene, and unsaturated bicyclo[1.1.0]butene fail G14.
    assert_gate_status("C12C3C1C23", &ctx, GateId::G14, GateStatus::Fail);
    assert_gate_status("C1=CC12C=C2", &ctx, GateId::G14, GateStatus::Fail);
    assert_gate_status("C1C2=C1C2", &ctx, GateId::G14, GateStatus::Fail);
    // Saturated spiropentane and bicyclo[3.1.0]hexane pass G14.
    assert_gate_status("C1CC12CC2", &ctx, GateId::G14, GateStatus::Pass);
    assert_gate_status("C1CCC2CC12", &ctx, GateId::G14, GateStatus::Pass);

    // G15: un-kekulizable aromatic ring fails G15; valid pyrrole and benzene pass G15.
    assert_gate_status("c1cccc1", &ctx, GateId::G15, GateStatus::Fail);
    assert_gate_status("c1ccnc1", &ctx, GateId::G15, GateStatus::Fail);
    assert_gate_status("c1cc[nH]c1", &ctx, GateId::G15, GateStatus::Pass);
    assert_gate_status("c1ccccc1", &ctx, GateId::G15, GateStatus::Pass);
}

// ============================================================================
// Family 4: Stereochemistry & Symmetry (G16 - G20)
// ============================================================================

#[test]
fn family4_stereo_symmetry_gates_g16_to_g20() {
    let base = GateEvalContext::default();

    // G16: racemic Ibuprofen fails under 3D/NOESY context; (S)-Ibuprofen passes.
    let stereo_ctx = GateEvalContext {
        require_defined_stereo: true,
        ..GateEvalContext::default()
    };
    assert_gate_status(
        "CC(C)Cc1ccc(cc1)C(C)C(=O)O",
        &stereo_ctx,
        GateId::G16,
        GateStatus::Fail,
    );
    assert_gate_status(
        "CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O",
        &stereo_ctx,
        GateId::G16,
        GateStatus::Pass,
    );
    // Without 3D/NOESY enforcement, unspecified racemic center is Skipped.
    assert_gate_status(
        "CC(C)Cc1ccc(cc1)C(C)C(=O)O",
        &base,
        GateId::G16,
        GateStatus::Skipped,
    );

    // NOESY observations also activate G16 stereocenter completeness automatically.
    let noesy_ctx = GateEvalContext {
        observed_noesy: vec![(3.71, 1.50, "strong".to_owned())],
        ..GateEvalContext::default()
    };
    assert_gate_status(
        "CC(C)Cc1ccc(cc1)C(C)C(=O)O",
        &noesy_ctx,
        GateId::G16,
        GateStatus::Fail,
    );

    // G17: spurious `@` on achiral isopropanol / sp2 carbon and `/` on terminal =CH2,
    // symmetric alkene, or contradictory markers fail G17.
    assert_gate_status("C[C@H](C)O", &base, GateId::G17, GateStatus::Fail);
    assert_gate_status("C=[C@H]C", &base, GateId::G17, GateStatus::Fail);
    assert_gate_status("C/C=C", &base, GateId::G17, GateStatus::Fail);
    assert_gate_status("C/C=C(C)/C", &base, GateId::G17, GateStatus::Fail);
    assert_gate_status("C(/F)(/Cl)=C/C", &base, GateId::G17, GateStatus::Fail);
    assert_gate_status("C/CC", &base, GateId::G17, GateStatus::Fail);
    // Valid chiral center, valid acyclic E/Z-alkene, cyclic diastereomer, and cis-cyclohexene pass G17.
    assert_gate_status(
        "CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O",
        &base,
        GateId::G17,
        GateStatus::Pass,
    );
    assert_gate_status("C/C=C/C", &base, GateId::G17, GateStatus::Pass);
    assert_gate_status("C/C=C\\C", &base, GateId::G17, GateStatus::Pass);
    assert_gate_status("C[C@H]1CC[C@@H](C)CC1", &base, GateId::G17, GateStatus::Pass);
    assert_gate_status("C1CC/C=C\\C1", &base, GateId::G17, GateStatus::Pass);

    // G18: over-symmetric benzene (1 unique carbon class) fails against 4 non-solvent 13C peaks.
    let benz_ctx = GateEvalContext {
        solvent: Some("CDCl3".to_owned()),
        observed_13c_ppm: vec![135.2, 129.1, 128.4, 125.6, 77.16],
        ..GateEvalContext::default()
    };
    assert_gate_status("c1ccccc1", &benz_ctx, GateId::G18, GateStatus::Fail);

    // G18 CRITICAL: Chiral (S)-Ibuprofen has 10 2D topological carbon classes, PLUS 2
    // diastereotopic isobutyl geminal methyls that can split into 11 distinct 13C peaks!
    let ibu_ctx = GateEvalContext {
        solvent: Some("CDCl3".to_owned()),
        observed_13c_ppm: vec![
            180.8, 140.8, 137.0, 129.4, 127.3, 45.1, 45.0, 30.2, 22.4, 22.3, 18.1, 77.16,
        ],
        ..GateEvalContext::default()
    };
    assert_gate_status(
        "CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O",
        &ibu_ctx,
        GateId::G18,
        GateStatus::Pass,
    );

    // G19: total non-exchangeable 1H integral parity.
    let h1_ctx = GateEvalContext {
        observed_1h_integral_total: Some(7.0),
        h1_integral_tolerance: 1.0,
        ..GateEvalContext::default()
    };
    assert_gate_status("CC(=O)Oc1ccccc1C(=O)O", &h1_ctx, GateId::G19, GateStatus::Pass); // 7 C-H (+1 COOH)
    let h1_wrong = GateEvalContext {
        observed_1h_integral_total: Some(14.0),
        ..GateEvalContext::default()
    };
    assert_gate_status("CC(=O)Oc1ccccc1C(=O)O", &h1_wrong, GateId::G19, GateStatus::Fail);

    // G20: multiplicity-edited HSQC / DEPT-135 carbon-type compatibility.
    // Two diastereotopic CH2 cross-peaks sharing 13C = 50.6 ppm (within 0.6 ppm -> 1 CH2 carbon).
    let hsqc_ch2_ctx = GateEvalContext {
        observed_hsqc: vec![(3.70, 50.6, true), (3.65, 50.5, true), (9.74, 199.4, false)],
        ..GateEvalContext::default()
    };
    assert_gate_status("O=CCc1ccccc1", &hsqc_ch2_ctx, GateId::G20, GateStatus::Pass); // 1 CH2 -> pass
    assert_gate_status("COc1ccc(Br)cc1", &hsqc_ch2_ctx, GateId::G20, GateStatus::Fail); // 0 CH2 -> fail

    // Two distinct CH2 carbons (separated by > 0.6 ppm in 13C) exceed Phenylacetaldehyde's single CH2.
    let two_ch2_ctx = GateEvalContext {
        observed_hsqc: vec![(3.68, 50.6, true), (2.45, 31.2, true)],
        ..GateEvalContext::default()
    };
    assert_gate_status("O=CCc1ccccc1", &two_ch2_ctx, GateId::G20, GateStatus::Fail);

    let dept_ctx = GateEvalContext {
        observed_carbon_multiplicities: Some(CarbonMultiplicityCounts {
            ch2: Some(0),
            ch3: Some(1),
            ..CarbonMultiplicityCounts::default()
        }),
        ..GateEvalContext::default()
    };
    assert_gate_status("COc1ccc(Br)cc1", &dept_ctx, GateId::G20, GateStatus::Pass);
    assert_gate_status("O=CCc1ccccc1", &dept_ctx, GateId::G20, GateStatus::Fail);
}

// ============================================================================
// Family 5: Spectral & Functional-Group Consistency (G21 - G25)
// ============================================================================

#[test]
fn family5_spectral_functional_gates_g21_to_g25() {
    // G21: Carbonyl 13C (160-220 ppm) parity (with Acetone-d6 206.3 ppm solvent exclusion!).
    let co_ctx = GateEvalContext {
        observed_13c_ppm: vec![170.2, 130.0, 128.0, 21.0],
        ..GateEvalContext::default()
    };
    assert_gate_status("COc1ccccc1", &co_ctx, GateId::G21, GateStatus::Fail);
    assert_gate_status("CC(=O)Oc1ccccc1C(=O)O", &co_ctx, GateId::G21, GateStatus::Pass);

    let acetone_solv_ctx = GateEvalContext {
        solvent: Some("Acetone-d6".to_owned()),
        observed_13c_ppm: vec![206.3, 158.9, 132.3, 115.7, 112.9, 55.4, 29.8],
        ..GateEvalContext::default()
    };
    assert_gate_status("COc1ccc(Br)cc1", &acetone_solv_ctx, GateId::G21, GateStatus::Pass);

    // G22: Aldehyde 1H (9.2-10.5 ppm) / 13C (185-210 ppm) parity.
    let ald_ctx = GateEvalContext {
        observed_1h_ppm: vec![9.74, 7.36, 7.29, 7.21, 3.68],
        observed_13c_ppm: vec![199.4, 131.8, 129.6, 129.0, 127.4, 50.6],
        ..GateEvalContext::default()
    };
    // Acetophenone ketone lacks -CHO for the 9.74 ppm peak -> MUST fail G22!
    assert_gate_status("CC(=O)c1ccccc1", &ald_ctx, GateId::G22, GateStatus::Fail);
    // Phenylacetaldehyde has -CHO -> MUST pass G22!
    assert_gate_status("O=CCc1ccccc1", &ald_ctx, GateId::G22, GateStatus::Pass);
    // Real acetophenone spectrum (no 9.2-10.5 1H peak, ketone 13C at 198.1 ppm) -> ketone passes G22!
    let ket_ctx = GateEvalContext {
        observed_1h_ppm: vec![7.96, 7.56, 7.46, 2.60],
        observed_13c_ppm: vec![198.1, 137.1, 133.1, 128.6, 128.3, 26.6],
        ..GateEvalContext::default()
    };
    assert_gate_status("CC(=O)c1ccccc1", &ket_ctx, GateId::G22, GateStatus::Pass);
    assert_gate_status("O=CCc1ccccc1", &ket_ctx, GateId::G22, GateStatus::Fail);

    // G23: Aromatic region 1H (6.5-8.8 ppm) / 13C (110-160 ppm) parity.
    let arom_ctx = GateEvalContext {
        observed_1h_ppm: vec![7.37, 6.79, 3.78],
        observed_13c_ppm: vec![158.9, 132.3, 115.7, 112.9, 55.4],
        ..GateEvalContext::default()
    };
    assert_gate_status("C1CCCCC1", &arom_ctx, GateId::G23, GateStatus::Fail);
    assert_gate_status("COc1ccc(Br)cc1", &arom_ctx, GateId::G23, GateStatus::Pass);

    let aliph_ctx = GateEvalContext {
        observed_1h_ppm: vec![1.43],
        observed_13c_ppm: vec![26.9],
        ..GateEvalContext::default()
    };
    assert_gate_status("c1ccccc1", &aliph_ctx, GateId::G23, GateStatus::Fail);

    // G24: Oxygenated/heteroatom sp3 1H (3.2-5.5 ppm) / 13C (50-95 ppm) parity.
    assert_gate_status("Cc1ccc(Br)cc1", &arom_ctx, GateId::G24, GateStatus::Fail);
    assert_gate_status("COc1ccc(Br)cc1", &arom_ctx, GateId::G24, GateStatus::Pass);
    let no_oxy_ctx = GateEvalContext {
        observed_1h_ppm: vec![7.36, 7.05, 2.30],
        observed_13c_ppm: vec![136.8, 131.3, 130.8, 119.2, 21.0],
        ..GateEvalContext::default()
    };
    assert_gate_status("COc1ccc(Br)cc1", &no_oxy_ctx, GateId::G24, GateStatus::Fail);

    // G25: Canonical InChIKey deduplication catches Kekule duplicates AND mobile-H tautomers
    // (2-hydroxypyridine vs 2-pyridone share Standard InChIKey UBQKCCHYAOITMY-UHFFFAOYSA-N).
    let cohort = vec![
        CandidateProposal::new("taut_enol", "2-Hydroxypyridine", "Oc1ccccn1"),
        CandidateProposal::new("taut_keto", "2-Pyridone", "O=c1cccc[nH]1"),
        CandidateProposal::new("distinct_3oh", "3-Hydroxypyridine", "Oc1cccnc1"),
    ];
    let reports = evaluate_cohort_25_gates(&cohort, &GateEvalContext::default());
    assert_eq!(reports.len(), 3);
    assert_eq!(
        reports[0].outcome(GateId::G25).map(|o| o.status),
        Some(GateStatus::Pass)
    );
    assert_eq!(
        reports[1].outcome(GateId::G25).map(|o| o.status),
        Some(GateStatus::Fail),
        "2-pyridone must fail G25 as a mobile-H tautomer duplicate of 2-hydroxypyridine (keys: {:?} vs {:?})",
        reports[0].inchikey,
        reports[1].inchikey
    );
    assert_eq!(
        reports[2].outcome(GateId::G25).map(|o| o.status),
        Some(GateStatus::Pass)
    );

    // Direct peer check via cohort_smiles also flags Kekule benzene and Aspirin duplicates.
    let dup_ctx = GateEvalContext {
        cohort_smiles: vec!["c1ccccc1".to_owned()],
        ..GateEvalContext::default()
    };
    assert_gate_status("C1=CC=CC=C1", &dup_ctx, GateId::G25, GateStatus::Fail);
    let dup_asp_ctx = GateEvalContext {
        cohort_smiles: vec!["CC(=O)Oc1ccccc1C(=O)O".to_owned()],
        ..GateEvalContext::default()
    };
    assert_gate_status("O=C(O)C1=CC=CC=C1OC(=O)C", &dup_asp_ctx, GateId::G25, GateStatus::Fail);
}

// ============================================================================
// Reference Molecules: All 4 Valid Real Drugs/Compounds Pass 25/25 Gates
// ============================================================================

#[test]
fn valid_reference_molecules_pass_all_25_gates() {
    // 1. Aspirin (C9H8O4)
    {
        let smiles = "CC(=O)Oc1ccccc1C(=O)O";
        let (formula, neutral_da, _) = compute_candidate_hrms_mh(smiles).expect("aspirin mass");
        let ctx = GateEvalContext {
            target_formula: Some(formula),
            target_exact_mass_da: Some(neutral_da),
            hrms_ppm_tol: 5.0,
            solvent: Some("CDCl3".to_owned()),
            observed_1h_ppm: vec![11.4, 8.12, 7.62, 7.36, 7.14, 2.35],
            observed_13c_ppm: vec![
                169.8, 169.4, 151.1, 134.8, 132.4, 126.1, 123.9, 122.2, 21.0, 77.16,
            ],
            observed_1h_integral_total: Some(7.0),
            observed_carbon_multiplicities: Some(CarbonMultiplicityCounts {
                ch: Some(4),
                ch2: Some(0),
                ch3: Some(1),
                cq: Some(4),
                ch_or_ch3: None,
            }),
            ..GateEvalContext::default()
        };
        let rep = evaluate_25_chemistry_gates(smiles, &ctx);
        assert!(
            rep.all_25_passed(),
            "Aspirin must pass 25/25 gates; got {}/25 passed, {} failed, {} skipped; non-pass: {:?}",
            rep.passed_count,
            rep.failed_count,
            rep.skipped_count,
            rep.outcomes
                .iter()
                .filter(|o| o.status != GateStatus::Pass)
                .collect::<Vec<_>>()
        );
    }

    // 2. (S)-Ibuprofen (C13H18O2) with split diastereotopic isobutyl methyls
    {
        let smiles = "CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O";
        let (formula, neutral_da, _) = compute_candidate_hrms_mh(smiles).expect("ibuprofen mass");
        let ctx = GateEvalContext {
            require_defined_stereo: true,
            target_formula: Some(formula),
            target_exact_mass_da: Some(neutral_da),
            hrms_ppm_tol: 5.0,
            solvent: Some("CDCl3".to_owned()),
            observed_1h_ppm: vec![7.22, 7.10, 3.71, 2.45, 1.85, 1.50, 0.90],
            observed_13c_ppm: vec![
                180.8, 140.8, 137.0, 129.4, 127.3, 45.1, 45.0, 30.2, 22.4, 22.3, 18.1, 77.16,
            ],
            observed_1h_integral_total: Some(17.0),
            observed_hsqc: vec![
                (7.22, 127.3, false),
                (7.10, 129.4, false),
                (3.71, 45.1, false),
                (2.45, 45.0, true),
                (1.85, 30.2, false),
                (1.50, 18.1, false),
                (0.90, 22.4, false),
            ],
            ..GateEvalContext::default()
        };
        let rep = evaluate_25_chemistry_gates(smiles, &ctx);
        assert!(
            rep.all_25_passed(),
            "(S)-Ibuprofen must pass 25/25 gates; got {}/25 passed, {} failed, {} skipped; non-pass: {:?}",
            rep.passed_count,
            rep.failed_count,
            rep.skipped_count,
            rep.outcomes
                .iter()
                .filter(|o| o.status != GateStatus::Pass)
                .collect::<Vec<_>>()
        );
    }

    // 3. 4-Bromoanisole (C7H7BrO)
    {
        let smiles = "COc1ccc(Br)cc1";
        let (formula, neutral_da, _) =
            compute_candidate_hrms_mh(smiles).expect("4-bromoanisole mass");
        let ctx = GateEvalContext {
            target_formula: Some(formula),
            target_exact_mass_da: Some(neutral_da),
            hrms_ppm_tol: 5.0,
            solvent: Some("CDCl3".to_owned()),
            observed_1h_ppm: vec![7.37, 6.79, 3.78],
            observed_13c_ppm: vec![158.9, 132.3, 115.7, 112.9, 55.4, 77.16],
            observed_1h_integral_total: Some(7.0),
            observed_hsqc: vec![
                (7.37, 132.3, false),
                (6.79, 115.7, false),
                (3.78, 55.4, false),
            ],
            ..GateEvalContext::default()
        };
        let rep = evaluate_25_chemistry_gates(smiles, &ctx);
        assert!(
            rep.all_25_passed(),
            "4-Bromoanisole must pass 25/25 gates; non-pass: {:?}",
            rep.outcomes
                .iter()
                .filter(|o| o.status != GateStatus::Pass)
                .collect::<Vec<_>>()
        );
    }

    // 4. Phenylacetaldehyde (C8H8O)
    {
        let smiles = "O=CCc1ccccc1";
        let (formula, neutral_da, _) =
            compute_candidate_hrms_mh(smiles).expect("phenylacetaldehyde mass");
        let ctx = GateEvalContext {
            target_formula: Some(formula),
            target_exact_mass_da: Some(neutral_da),
            hrms_ppm_tol: 5.0,
            solvent: Some("CDCl3".to_owned()),
            observed_1h_ppm: vec![9.74, 7.36, 7.29, 7.21, 3.68],
            observed_13c_ppm: vec![199.4, 131.8, 129.6, 129.0, 127.4, 50.6, 77.16],
            observed_1h_integral_total: Some(8.0),
            observed_hsqc: vec![
                (9.74, 199.4, false),
                (7.36, 129.0, false),
                (7.29, 127.4, false),
                (7.21, 129.6, false),
                (3.68, 50.6, true),
            ],
            ..GateEvalContext::default()
        };
        let rep = evaluate_25_chemistry_gates(smiles, &ctx);
        assert!(
            rep.all_25_passed(),
            "Phenylacetaldehyde must pass 25/25 gates; non-pass: {:?}",
            rep.outcomes
                .iter()
                .filter(|o| o.status != GateStatus::Pass)
                .collect::<Vec<_>>()
        );
    }
}

// ============================================================================
// Closed-Loop Proposer -> Critic -> Verifier -> Repair CASE Engine
// ============================================================================

#[test]
fn closed_loop_repairs_wrong_formula_and_ketone_into_winning_aldehyde() {
    let target_smiles = "O=CCc1ccccc1"; // Phenylacetaldehyde (C8H8O)
    let (target_formula, target_neutral_da, target_mh) =
        compute_candidate_hrms_mh(target_smiles).expect("phenylacetaldehyde HRMS");

    let obs_1h = vec![9.74, 7.36, 7.29, 7.21, 3.68];
    let obs_13c = vec![199.4, 131.8, 129.6, 129.0, 127.4, 50.6];
    let obs_hsqc = vec![
        (9.74, 199.4, false),
        (7.36, 129.0, false),
        (7.29, 127.4, false),
        (7.21, 129.6, false),
        (3.68, 50.6, true),
    ];

    let ctx = GateEvalContext {
        target_formula: Some(target_formula),
        target_exact_mass_da: Some(target_neutral_da),
        observed_hrms_mh: Some(target_mh),
        hrms_ppm_tol: 5.0,
        solvent: Some("CDCl3".to_owned()),
        observed_1h_ppm: obs_1h.clone(),
        observed_13c_ppm: obs_13c.clone(),
        observed_hsqc: obs_hsqc.clone(),
        observed_1h_integral_total: Some(8.0),
        ..GateEvalContext::default()
    };

    let referee_template = CaseRefereeRequest {
        candidates: Vec::new(),
        observed_1h_ppm: obs_1h,
        observed_13c_ppm: obs_13c,
        observed_hsqc: obs_hsqc,
        observed_hmbc: vec![(3.68, 199.4), (3.68, 131.8)],
        observed_noesy: Vec::new(),
        observed_hrms_mh: Some(target_mh),
        hrms_tol_ppm: Some(5.0),
    };

    // Round 1 starts with defective candidates:
    // 1. Wrong formula (C8H8O2 instead of C8H8O) -> fails G06, G07
    // 2. Acetophenone ketone (C8H8O, missing -CHO for 9.74 ppm peak & 0 CH2) -> fails G22, G20
    // 3. Duplicate SMILES of acetophenone -> fails G25
    let initial = vec![
        CandidateProposal::new("cand_wrong_formula", "4-Hydroxyphenylacetaldehyde", "O=CCc1ccc(O)cc1"),
        CandidateProposal::new("cand_ketone", "Acetophenone (ketone)", "CC(=O)c1ccccc1"),
        CandidateProposal::new("cand_ketone_dup", "Acetophenone (alt SMILES)", "O=C(C)c1ccccc1"),
    ];

    let config = CaseVerificationLoopConfig {
        max_rounds: 4,
        target_score: 0.75,
        min_confidence_margin: 0.0,
    };

    let mut saw_g06_directive = false;
    let mut saw_g22_directive = false;
    let mut saw_g25_directive = false;

    let report = run_closed_loop_case_verification(
        initial,
        &ctx,
        Some(&referee_template),
        &config,
        |_defects, directives, round| {
            assert_eq!(round, 1, "expected early convergence on round 2");
            saw_g06_directive = directives.iter().any(|d| d.gate_id == Some(GateId::G06));
            saw_g22_directive = directives.iter().any(|d| d.gate_id == Some(GateId::G22));
            saw_g25_directive = directives.iter().any(|d| d.gate_id == Some(GateId::G25));

            // Proposer follows G06 + G22 repair directives and emits the true aldehyde
            // alongside an o-tolualdehyde isomer to test ranking.
            vec![
                CandidateProposal::new("cand_repaired_ald", "Phenylacetaldehyde", "O=CCc1ccccc1"),
                CandidateProposal::new("cand_toluald", "2-Methylbenzaldehyde", "Cc1ccccc1C=O"),
            ]
        },
    )
    .expect("closed-loop verification succeeds");

    assert!(saw_g06_directive, "Critic must emit G06 directive in Round 1");
    assert!(saw_g22_directive, "Critic must emit G22 directive in Round 1");
    assert!(saw_g25_directive, "Critic must emit G25 directive in Round 1");

    // Stopped early on Round 2 (before hitting max_rounds == 4).
    assert_eq!(report.rounds.len(), 2);
    assert_eq!(report.evidence_trail.rounds_executed, 2);
    assert_eq!(
        report.evidence_trail.winning_candidate_id.as_deref(),
        Some("cand_repaired_ald")
    );
    assert_eq!(report.evidence_trail.winning_round, Some(2));
    assert!(
        report
            .stop_reason
            .as_deref()
            .is_some_and(|r| r.contains("Converged in round 2"))
    );

    // Winner is Rank #1 Phenylacetaldehyde passing 25/25 gates!
    let winner = &report.ranked_candidates[0];
    assert_eq!(winner.rank, 1);
    assert_eq!(winner.id, "cand_repaired_ald");
    assert!(
        winner.gate_report.all_25_passed(),
        "winning repaired aldehyde must pass 25/25 gates; non-pass: {:?}",
        winner
            .gate_report
            .outcomes
            .iter()
            .filter(|o| o.status != GateStatus::Pass)
            .collect::<Vec<_>>()
    );
    assert!(
        winner.combined_score.unwrap_or(0.0) >= 0.75,
        "expected winner combined_score >= 0.75, got {:?}",
        winner.combined_score
    );

    // Markdown summary must contain zero em dashes and match format_verification_markdown.
    assert_eq!(report.markdown_summary, format_verification_markdown(&report));
    assert!(!report.markdown_summary.contains('\u{2014}'));
    assert!(report.markdown_summary.contains("Phenylacetaldehyde"));
    assert!(report.markdown_summary.contains("25/25"));

    // Verify exact JSON wire DTO contract matching CaseVerificationModal.tsx!
    let json_val: Value = serde_json::to_value(&report).expect("serialize loop report");
    assert!(json_val["rounds"].is_array());
    assert!(json_val["ranked_candidates"].is_array());
    assert!(json_val["stop_reason"].is_string());
    assert!(json_val["markdown_summary"].is_string());

    let top_json = &json_val["ranked_candidates"][0];
    assert_eq!(top_json["rank"], 1);
    assert!(top_json["combined_score"].is_number());
    assert!(top_json["gate_report"]["outcomes"].is_array());
    assert_eq!(top_json["gate_report"]["outcomes"].as_array().unwrap().len(), 25);

    let g01_json = &top_json["gate_report"]["outcomes"][0];
    assert_eq!(g01_json["gate_id"], "G01");
    assert_eq!(g01_json["family"], "valence_electronic");
    assert_eq!(g01_json["status"], "pass");
    assert!(g01_json["name"].is_string());
    assert!(g01_json["message"].is_string());

    // Serde round-trip check.
    let raw_json = serde_json::to_string(&report).expect("to_string");
    assert!(
        !raw_json.contains('\u{2014}'),
        "serialized report must contain zero em dashes"
    );
    let roundtrip: CaseVerificationLoopReport =
        serde_json::from_str(&raw_json).expect("deserialize loop report");
    assert_eq!(report, roundtrip);
}

#[test]
fn closed_loop_validates_bounds_and_gate_taxonomy() {
    let ctx = GateEvalContext::default();
    let cfg = CaseVerificationLoopConfig::default();

    // Empty initial cohort rejected.
    let err = run_closed_loop_case_verification(Vec::new(), &ctx, None, &cfg, |_, _, _| Vec::new())
        .expect_err("empty candidates must error");
    assert!(matches!(err, AiError::InvalidArgs { .. }));

    // > 64 initial candidates rejected.
    let too_many: Vec<CandidateProposal> = (0..65)
        .map(|i| CandidateProposal::new(format!("c_{i}"), format!("C{i}"), "CCO"))
        .collect();
    let err = run_closed_loop_case_verification(too_many, &ctx, None, &cfg, |_, _, _| Vec::new())
        .expect_err(">64 candidates must error");
    assert!(matches!(err, AiError::InvalidArgs { .. }));

    // max_rounds outside 1..=4 rejected.
    let bad_cfg = CaseVerificationLoopConfig {
        max_rounds: 5,
        ..CaseVerificationLoopConfig::default()
    };
    let err = run_closed_loop_case_verification(
        vec![CandidateProposal::new("c1", "Ethanol", "CCO")],
        &ctx,
        None,
        &bad_cfg,
        |_, _, _| Vec::new(),
    )
    .expect_err("max_rounds=5 must error");
    assert!(matches!(err, AiError::InvalidArgs { .. }));

    // All 5 gate families have exactly 5 orthogonal gates each (25 total).
    assert_eq!(GateId::ALL.len(), 25);
    for fam in [
        GateFamily::ValenceElectronic,
        GateFamily::FormulaMass,
        GateFamily::RingStrainTopology,
        GateFamily::StereoSymmetry,
        GateFamily::SpectralFunctional,
    ] {
        let count = GateId::ALL.iter().filter(|g| g.family() == fam).count();
        assert_eq!(count, 5, "family {fam:?} must contain exactly 5 gates");
    }
}

#[test]
fn closed_loop_handles_spectral_contradiction_repair_across_three_rounds() {
    // Experimental dataset for 4-bromoanisole (para, C7H7BrO).
    let (formula, neutral_da, exact_mh) =
        compute_candidate_hrms_mh("COc1ccc(Br)cc1").expect("4-bromoanisole mass");
    let obs_1h = vec![7.37, 6.79, 3.78];
    let obs_13c = vec![158.9, 132.3, 115.7, 112.9, 55.4];
    let obs_hsqc = vec![
        (7.37, 132.3, false),
        (6.79, 115.7, false),
        (3.78, 55.4, false),
    ];

    let ctx = GateEvalContext {
        target_formula: Some(formula),
        target_exact_mass_da: Some(neutral_da),
        observed_hrms_mh: Some(exact_mh),
        hrms_ppm_tol: 5.0,
        solvent: Some("CDCl3".to_owned()),
        observed_1h_ppm: obs_1h.clone(),
        observed_13c_ppm: obs_13c.clone(),
        observed_hsqc: obs_hsqc.clone(),
        observed_1h_integral_total: Some(7.0),
        ..GateEvalContext::default()
    };

    let referee_template = CaseRefereeRequest {
        candidates: Vec::new(),
        observed_1h_ppm: obs_1h,
        observed_13c_ppm: obs_13c,
        observed_hsqc: obs_hsqc,
        observed_hmbc: Vec::new(),
        observed_noesy: Vec::new(),
        observed_hrms_mh: Some(exact_mh),
        hrms_tol_ppm: Some(5.0),
    };

    let config = CaseVerificationLoopConfig {
        max_rounds: 4,
        target_score: 0.90,
        min_confidence_margin: 0.0,
    };

    // Round 1: wrong formula / missing OCH3 (4-bromotoluene -> fails G06, G07, G24)
    // Round 2: 2-bromoanisole (ortho -> passes 25/25 gates, but low spectral score < 0.90)
    // Round 3: 4-bromoanisole (para -> passes 25/25 gates and reaches >= 0.90 -> converges!)
    let mut saw_round2_spectral_feedback = false;
    let report = run_closed_loop_case_verification(
        vec![CandidateProposal::new(
            "cand_toluene",
            "4-Bromotoluene",
            "Cc1ccc(Br)cc1",
        )],
        &ctx,
        Some(&referee_template),
        &config,
        |defects, _directives, round| match round {
            1 => vec![CandidateProposal::new(
                "cand_ortho",
                "2-Bromoanisole (ortho)",
                "COc1ccccc1Br",
            )],
            2 => {
                saw_round2_spectral_feedback = defects.iter().any(|d| d.gate_id.is_none());
                vec![CandidateProposal::new(
                    "cand_para",
                    "4-Bromoanisole (para)",
                    "COc1ccc(Br)cc1",
                )]
            }
            _ => Vec::new(),
        },
    )
    .expect("3-round repair succeeds");

    assert_eq!(report.rounds.len(), 3);
    assert!(
        saw_round2_spectral_feedback,
        "Round 2 ortho isomer should produce spectral-contradiction defect (gate_id = None)"
    );
    assert_eq!(report.ranked_candidates[0].id, "cand_para");
    assert!(report.ranked_candidates[0].gate_report.all_25_passed());
    assert!(report.ranked_candidates[0].combined_score.unwrap_or(0.0) >= 0.90);
    assert_eq!(report.evidence_trail.winning_round, Some(3));
}

// ============================================================================
// Adversarial Audit Regression Tests (V11-RED-05 P0/P1/P2 & V11-RED-07)
// ============================================================================

#[test]
fn red05_p0_1_g17_conjugated_ez_alkenes_and_explicit_h() {
    let ctx = GateEvalContext::default();
    for valid in [
        "C/C=C/C(=O)O",                    // crotonic acid
        "O=C(O)/C=C/c1ccccc1",             // trans-cinnamic acid
        "O=C/C=C/c1ccccc1",                // trans-cinnamaldehyde
        "O=C(O)/C=C/C(=O)O",               // fumaric acid
        "C=C/C=C/C",                       // (E)-1,3-pentadiene
        "C/C=C/S(=O)(=O)C",                // vinyl sulfone
        "C/C=C/[N+](=O)[O-]",              // nitroalkene
        "C1=CC=C(/C=C/C2=CC=CC=C2)C=C1",   // Kekule trans-stilbene
        "C/C=C(F)/[H]",                    // explicit stereo-defining [H] on stereogenic alkene
        "C/C=C(C)/[H]",                    // (Z)-2-butene with explicit stereo-defining [H]
    ] {
        assert_gate_status(valid, &ctx, GateId::G17, GateStatus::Pass);
    }

    // Genuine incomplete, terminal =CH2, symmetric (including explicit-[H]), or contradictory
    // stereo markers must still fail G17.
    for invalid in [
        "C/C=C",
        "C/C=C/[H]",
        "C/C=C(C)/C",
        "[H]/C(C)=C(C)/C",
        "C(/F)(/Cl)=C/C",
        "C/CC",
    ] {
        assert_gate_status(invalid, &ctx, GateId::G17, GateStatus::Fail);
    }
}

#[test]
fn red05_p0_2_g09_high_mw_polyhalogenated_and_charged_ions() {
    // 1. Azithromycin (C38H72N2O12, 2 N, nominal 748 even, exact 748.5085 Da -> rounds to 749!)
    let azith = "CC[C@H]1OC(=O)[C@H](C)[C@@H](O[C@H]2C[C@@](C)(OC)[C@@H](O)[C@H](C)O2)[C@H](C)[C@@H](O[C@@H]2O[C@H](C)C[C@@H]([C@H]2O)N(C)C)[C@](C)(O)C[C@@H](C)CN(C)[C@H](C)[C@@H](O)[C@]1(C)O";
    let azith_rep = evaluate_25_chemistry_gates(azith, &GateEvalContext::default());
    let azith_mass = azith_rep
        .neutral_monoisotopic_mass_da
        .expect("azithromycin exact mass");
    assert!(azith_mass > 748.5 && azith_mass < 748.6);
    assert_gate_status(
        azith,
        &GateEvalContext {
            target_formula: Some("C38H72N2O12".to_owned()),
            target_exact_mass_da: Some(azith_mass),
            ..GateEvalContext::default()
        },
        GateId::G09,
        GateStatus::Pass,
    );
    // Even without target_formula, >450 Da mass-defect rounding must not falsely fail G09.
    assert_gate_status(
        azith,
        &GateEvalContext {
            target_exact_mass_da: Some(azith_mass),
            ..GateEvalContext::default()
        },
        GateId::G09,
        GateStatus::Pass,
    );

    // 2. Hexaiodobenzene (C6I6, 0 N, nominal 834 even, exact 833.4268 Da -> rounds to 833!)
    let c6i6 = "Ic1c(I)c(I)c(I)c(I)c1I";
    let c6i6_mass = evaluate_25_chemistry_gates(c6i6, &GateEvalContext::default())
        .neutral_monoisotopic_mass_da
        .expect("C6I6 mass");
    assert_gate_status(
        c6i6,
        &GateEvalContext {
            target_formula: Some("C6I6".to_owned()),
            target_exact_mass_da: Some(c6i6_mass),
            ..GateEvalContext::default()
        },
        GateId::G09,
        GateStatus::Pass,
    );
    assert_gate_status(
        c6i6,
        &GateEvalContext {
            target_exact_mass_da: Some(c6i6_mass),
            ..GateEvalContext::default()
        },
        GateId::G09,
        GateStatus::Pass,
    );

    // 3. Charged ion [NH4+] with expected_net_charge = +1 must pass with ionic (not neutral) wording.
    let nh4_ctx = GateEvalContext {
        expected_net_charge: 1,
        target_formula: Some("NH4+".to_owned()),
        ..GateEvalContext::default()
    };
    let nh4_rep = evaluate_25_chemistry_gates("[NH4+]", &nh4_ctx);
    let g09 = nh4_rep.outcome(GateId::G09).expect("G09");
    assert_eq!(g09.status, GateStatus::Pass);
    assert!(
        g09.message.contains("ionic nominal mass") && !g09.message.contains("neutral nominal mass"),
        "charged ion G09 must report ionic parity accurately, got: {}",
        g09.message
    );
}

#[test]
fn red05_p0_3_g06_g08_charged_formulas_and_isotopes() {
    for (smiles, formula, charge) in [
        ("CC(=O)[O-]", "C2H3O2-", -1),
        ("CC(=O)Oc1ccccc1C(=O)[O-]", "C9H7O4-", -1),
        ("[NH4+]", "NH4+", 1),
        ("[B-](F)(F)(F)F", "BF4-", -1),
        ("F[P-](F)(F)(F)(F)F", "PF6-", -1),
    ] {
        let ctx = GateEvalContext {
            expected_net_charge: charge,
            target_formula: Some(formula.to_owned()),
            ..GateEvalContext::default()
        };
        assert_gate_status(smiles, &ctx, GateId::G06, GateStatus::Pass);
        assert_gate_status(smiles, &ctx, GateId::G08, GateStatus::Pass);
    }

    // [13C]-labeled aspirin must match `C8[13C]H8O4` and MUST NOT falsely match unlabeled `C9H8O4`.
    let c13_aspirin = "CC(=O)Oc1ccccc1[13C](=O)O";
    assert_gate_status(
        c13_aspirin,
        &GateEvalContext {
            target_formula: Some("C8[13C]H8O4".to_owned()),
            ..GateEvalContext::default()
        },
        GateId::G06,
        GateStatus::Pass,
    );
    assert_gate_status(
        c13_aspirin,
        &GateEvalContext {
            target_formula: Some("C8[13C]H8O4".to_owned()),
            ..GateEvalContext::default()
        },
        GateId::G08,
        GateStatus::Pass,
    );
    assert_gate_status(
        c13_aspirin,
        &GateEvalContext {
            target_formula: Some("C9H8O4".to_owned()),
            ..GateEvalContext::default()
        },
        GateId::G06,
        GateStatus::Fail,
    );

    // Zero-count formula must fail G06 cleanly.
    assert_gate_status(
        "C",
        &GateEvalContext {
            target_formula: Some("C0H4".to_owned()),
            ..GateEvalContext::default()
        },
        GateId::G06,
        GateStatus::Fail,
    );
}

#[test]
fn red05_p0_4_g25_cross_round_dedup_duplicate_ids_and_no_regression_overwrite() {
    let ctx = GateEvalContext {
        target_formula: Some("C8H8O".to_owned()),
        observed_1h_ppm: vec![9.74, 7.36, 7.29, 7.21, 3.68],
        observed_13c_ppm: vec![199.4, 131.8, 129.6, 129.0, 127.4, 50.6],
        ..GateEvalContext::default()
    };
    let cfg = CaseVerificationLoopConfig {
        max_rounds: 3,
        target_score: 0.99, // force multiple rounds
        min_confidence_margin: 0.0,
    };

    // 1. Duplicate candidate IDs in initial cohort are rejected with InvalidArgs.
    let dup_id_err = run_closed_loop_case_verification(
        vec![
            CandidateProposal::new("same_id", "A", "CC(=O)c1ccccc1"),
            CandidateProposal::new("same_id", "B", "O=CCc1ccccc1"),
        ],
        &ctx,
        None,
        &cfg,
        |_, _, _| Vec::new(),
    )
    .expect_err("duplicate candidate IDs must fail with InvalidArgs");
    assert!(matches!(dup_id_err, AiError::InvalidArgs { .. }));

    // 2. Cross-round duplicate re-proposal fails G25 in round 2 AND does not duplicate in
    //    `ranked_candidates`; reusing `c1` with a worse SMILES does NOT overwrite round 1's better result.
    let rep = run_closed_loop_case_verification(
        vec![
            CandidateProposal::new("c1", "Phenylacetaldehyde", "O=CCc1ccccc1"),
            CandidateProposal::new("c_ket", "Acetophenone", "CC(=O)c1ccccc1"),
        ],
        &ctx,
        None,
        &cfg,
        |_, _, round| match round {
            1 => vec![
                // Re-propose Acetophenone under a new ID -> must fail G25 across rounds!
                CandidateProposal::new("c_ket_dup_r2", "Acetophenone alt", "O=C(C)c1ccccc1"),
                // Reuse `c1` with a regressed wrong-formula SMILES -> must not clobber Round 1's c1!
                CandidateProposal::new("c1", "Regressed c1", "CCO"),
            ],
            _ => Vec::new(),
        },
    )
    .expect("cross-round loop succeeds");

    assert_eq!(rep.rounds.len(), 2);
    let r2_dup = rep.rounds[1]
        .candidates
        .iter()
        .find(|c| c.id == "c_ket_dup_r2")
        .expect("round 2 dup present");
    assert_eq!(
        r2_dup.gate_report.outcome(GateId::G25).map(|o| o.status),
        Some(GateStatus::Fail),
        "re-proposed Acetophenone in Round 2 must fail G25 via cross-round InChIKey memory"
    );

    // Final `ranked_candidates` keeps Round 1's superior `c1` (0 failures, Phenylacetaldehyde),
    // and deduplicates Acetophenone so it appears only once.
    let top = &rep.ranked_candidates[0];
    assert_eq!(top.id, "c1");
    assert_eq!(top.smiles, "O=CCc1ccccc1");
    assert_eq!(top.gate_report.failed_count, 0);
    let acetophenone_entries = if r2_dup.gate_report.inchikey.is_some() {
        rep.ranked_candidates
            .iter()
            .filter(|c| c.gate_report.inchikey == r2_dup.gate_report.inchikey)
            .count()
    } else {
        rep.ranked_candidates
            .iter()
            .filter(|c| c.id.starts_with("c_ket"))
            .count()
    };
    assert_eq!(
        acetophenone_entries, 1,
        "final ranked_candidates must deduplicate identical canonical InChIKeys"
    );
}

#[test]
fn red05_p0_5_g21_to_g24_real_drug_and_organic_controls() {
    // G21: Caffeine, Boc-aniline, Diethyl carbonate, Diphenylurea, Thioketone, Fluorobenzene,
    // 2-Fluoropyridine, 1,3,5-Trimethoxybenzene, Melamine, Benzylideneaniline, 2,3-Pentadiene.
    for (smiles, c13) in [
        ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", vec![155.4, 151.7, 148.8, 141.5, 107.6, 33.6, 29.8, 27.9]),
        ("CC(C)(C)OC(=O)Nc1ccccc1", vec![152.9, 138.4, 129.0, 123.0, 118.6, 80.5, 28.4]),
        ("CCOC(=O)OCC", vec![155.3, 63.9, 14.3]),
        ("O=C(Nc1ccccc1)Nc1ccccc1", vec![152.6, 139.7, 128.8, 121.8, 118.2]),
        ("S=C(c1ccccc1)c1ccccc1", vec![238.5, 147.2, 131.9, 129.6, 128.2]),
        ("Fc1ccccc1", vec![162.9, 130.1, 124.1, 115.5]),
        ("Fc1ccccn1", vec![163.5, 147.7, 141.4, 121.2, 109.7]),
        ("COc1cc(OC)cc(OC)c1", vec![161.6, 93.0, 55.3]),
        ("Nc1nc(N)nc(N)n1", vec![167.2]),
        ("c1ccc(/C=N/c2ccccc2)cc1", vec![160.4, 152.1, 136.2, 131.4, 129.2, 128.8, 126.0, 120.9]),
        ("CC=C=CC", vec![206.0, 84.4, 14.8]),
    ] {
        assert_gate_status(
            smiles,
            &GateEvalContext {
                observed_13c_ppm: c13,
                ..GateEvalContext::default()
            },
            GateId::G21,
            GateStatus::Pass,
        );
    }

    // G22: Acetaminophen (DMSO-d6), Phenol, Acetanilide, Pyrimidine, 1,3,5-Trinitrobenzene,
    // Furfural, Pyrrole-2-carboxaldehyde, Thiophene-2-carboxaldehyde, Thioester, Allene.
    for (smiles, h1, c13) in [
        ("CC(=O)Nc1ccc(O)cc1", vec![9.66, 9.15, 7.34, 6.68, 1.98], vec![168.4, 153.5, 131.5, 121.2, 115.4, 24.1]),
        ("Oc1ccccc1", vec![9.35, 7.16, 6.79, 6.76], vec![157.8, 129.8, 119.3, 115.6]),
        ("CC(=O)Nc1ccccc1", vec![9.93, 7.58, 7.29, 7.03, 2.04], vec![168.8, 139.8, 129.1, 123.5, 119.5, 24.4]),
        ("c1cncnc1", vec![9.26, 8.78, 7.36], vec![158.9, 157.0, 121.9]),
        ("O=[N+]([O-])c1cc([N+](=O)[O-])cc([N+](=O)[O-])c1", vec![9.36], vec![149.1, 124.2]),
        ("O=Cc1ccco1", vec![9.68, 7.69, 7.25, 6.60], vec![177.8, 152.9, 148.1, 121.2, 112.6]),
        ("O=Cc1ccc[nH]1", vec![9.55, 7.15, 7.01, 6.35], vec![179.3, 133.0, 126.9, 121.4, 111.5]),
        ("O=Cc1cccs1", vec![9.93, 7.77, 7.75, 7.21], vec![183.0, 144.0, 136.4, 135.2, 128.4]),
        ("CC(=O)SCC", vec![2.88, 2.33, 1.25], vec![195.8, 30.6, 23.4, 14.8]),
        ("CC=C=CC", vec![5.05, 1.66], vec![206.0, 84.4, 14.8]),
    ] {
        assert_gate_status(
            smiles,
            &GateEvalContext {
                observed_1h_ppm: h1,
                observed_13c_ppm: c13,
                ..GateEvalContext::default()
            },
            GateId::G22,
            GateStatus::Pass,
        );
    }

    // G23: Electron-rich/poor aromatics & non-aromatic CF3/carbonate/crotononitrile.
    for (smiles, h1, c13) in [
        ("COc1cc(OC)cc(OC)c1", vec![6.09, 3.77], vec![161.6, 93.0, 55.3]),
        ("Oc1cc(O)cc(O)c1", vec![5.82], vec![160.1, 95.4]),
        ("Cc1ccc(C)o1", vec![5.83, 2.23], vec![150.2, 106.1, 13.5]),
        ("Cc1ccc(C)[nH]1", vec![5.78, 2.21], vec![127.0, 105.8, 13.0]),
        ("c1ncncn1", vec![9.25], vec![166.1]),
        ("Nc1nc(N)nc(N)n1", vec![], vec![167.2]),
        ("OCC(F)(F)F", vec![3.91], vec![124.2, 60.9]),
        ("CCOC(=O)OCC", vec![4.20, 1.31], vec![155.3, 63.9, 14.3]),
        ("C/C=C/C#N", vec![6.74, 5.34, 1.91], vec![150.1, 117.5, 100.3, 17.8]),
    ] {
        assert_gate_status(
            smiles,
            &GateEvalContext {
                observed_1h_ppm: h1,
                observed_13c_ppm: c13,
                ..GateEvalContext::default()
            },
            GateId::G23,
            GateStatus::Pass,
        );
    }

    // G24: Epoxides, acetals/ketals, steroids/terpenes, phenol/aniline CDCl3, alpha-CH, allene.
    for (smiles, h1, c13) in [
        ("CC1CO1", vec![2.99, 2.75, 2.43, 1.33], vec![47.9, 47.6, 17.8]),
        ("C1CO1", vec![2.54], vec![40.6]),
        ("COC(C)(C)OC", vec![3.17, 1.33], vec![100.1, 48.2, 24.9]),
        ("CC1OC(C)OC(C)O1", vec![5.01, 1.35], vec![98.6, 20.6]),
        ("CC(=O)[C@H]1CC[C@H]2[C@@H]3CCC4=CC(=O)CC[C@]4(C)[C@H]3CC[C@]12C", vec![5.73, 2.53, 2.12, 1.19, 0.67], vec![209.3, 199.5, 171.0, 123.9, 63.7, 56.1, 53.7, 44.0, 38.6, 35.8, 34.0, 31.5, 24.4, 22.9, 21.1, 17.4, 13.4]),
        ("CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2", vec![2.35, 2.09, 1.95, 0.96, 0.92, 0.84], vec![219.6, 57.7, 46.8, 43.3, 43.0, 29.9, 27.0, 19.8, 19.1, 9.2]),
        ("Oc1ccccc1", vec![7.24, 6.93, 6.84, 4.95], vec![155.4, 129.7, 120.8, 115.3]),
        ("Nc1ccccc1", vec![7.15, 6.75, 6.67, 3.63], vec![146.5, 129.3, 118.5, 115.1]),
        ("CC(C)C(=O)c1ccccc1", vec![7.96, 7.55, 7.46, 3.55, 1.22], vec![204.5, 136.3, 132.8, 128.6, 128.3, 35.4, 19.2]),
        ("CC=C=CC", vec![5.05, 1.66], vec![206.0, 84.4, 14.8]),
    ] {
        assert_gate_status(
            smiles,
            &GateEvalContext {
                observed_1h_ppm: h1,
                observed_13c_ppm: c13,
                ..GateEvalContext::default()
            },
            GateId::G24,
            GateStatus::Pass,
        );
    }
}

#[test]
fn red05_p0_6_p1_and_p2_edge_cases() {
    let base = GateEvalContext::default();

    // P0-6: Oversized SMILES, >512 heavy atoms, and non-ASCII SMILES fail G01 cleanly without panic/DoS.
    let huge_smiles = "C".repeat(20_000);
    assert_gate_status(&huge_smiles, &base, GateId::G01, GateStatus::Fail);
    let too_many_atoms = "C".repeat(600);
    assert_gate_status(&too_many_atoms, &base, GateId::G01, GateStatus::Fail);
    assert_gate_status("CC(=O)αβγ", &base, GateId::G01, GateStatus::Fail);

    // P1-7: Even-valent neutral halogens & bonded closed-shell anions fail G02 (and divalent
    // radical `C[I]C` fails G04); 5-ring heterocycles pass G02.
    for bad_val in [
        "CClC",
        "CBrC",
        "C[Cl](C)(C)C",
        "C[Br](C)(C)C",
        "[S-2](C)(C)",
        "[N-3](C)(C)C",
        "[P-3](C)(C)C",
    ] {
        assert_gate_status(bad_val, &base, GateId::G02, GateStatus::Fail);
    }
    assert_gate_status("C[I]C", &base, GateId::G04, GateStatus::Fail);
    for ok_het in ["c1ccoc1", "c1cc[nH]c1", "c1ccc2[nH]ccc2c1", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"] {
        assert_gate_status(ok_het, &base, GateId::G02, GateStatus::Pass);
    }

    // P1-8: Conflicting observed_hrms_mh is never ignored when target_exact_mass_da is also set;
    // cationic acetylcholine matches true ionic mass (M - m_e); 1e308 never formats `+inf ppm`.
    let (_, aspir_neutral, _) =
        compute_candidate_hrms_mh("CC(=O)Oc1ccccc1C(=O)O").expect("aspirin mass");
    assert_gate_status(
        "CC(=O)Oc1ccccc1C(=O)O",
        &GateEvalContext {
            target_exact_mass_da: Some(aspir_neutral),
            observed_hrms_mh: Some(250.0), // conflicting [M+H]+!
            hrms_ppm_tol: 5.0,
            ..GateEvalContext::default()
        },
        GateId::G07,
        GateStatus::Fail,
    );
    let ach = "CC(=O)OCC[N+](C)(C)C";
    let ach_neutral = evaluate_25_chemistry_gates(ach, &base)
        .neutral_monoisotopic_mass_da
        .expect("ACh mass");
    let ach_ionic = ach_neutral - 0.000_548_58;
    assert_gate_status(
        ach,
        &GateEvalContext {
            expected_net_charge: 1,
            target_exact_mass_da: Some(ach_ionic),
            hrms_ppm_tol: 5.0,
            ..GateEvalContext::default()
        },
        GateId::G07,
        GateStatus::Pass,
    );
    let huge_mass_rep = evaluate_25_chemistry_gates(
        "CCO",
        &GateEvalContext {
            target_exact_mass_da: Some(1.0e308),
            ..GateEvalContext::default()
        },
    );
    let g07_huge = huge_mass_rep.outcome(GateId::G07).expect("G07");
    assert_eq!(g07_huge.status, GateStatus::Fail);
    assert!(
        !g07_huge.message.contains("inf") && !g07_huge.message.contains("NaN"),
        "G07 must clamp ppm to finite values, got: {}",
        g07_huge.message
    );

    // P1-9: Boronic acids (trivalent B) and hypervalent SF5/SF6/PF5 do not falsely fail G08.
    for ok_g08 in [
        "OB(O)O",
        "CB(O)O",
        "FB(F)F",
        "OB(O)c1ccccc1",
        "CS(F)(F)(F)(F)F",
        "FS(F)(F)(F)(F)F",
        "FP(F)(F)(F)F",
    ] {
        let rep = evaluate_25_chemistry_gates(ok_g08, &base);
        assert_ne!(
            rep.outcome(GateId::G08).map(|o| o.status),
            Some(GateStatus::Fail),
            "`{ok_g08}` must not fail G08: {:?}",
            rep.outcome(GateId::G08)
        );
    }

    // P1-10: bicyclo[4.2.1]non-1(9)-ene (max_bridge_ring == 7) fails G11; peri-fused [5.4.4] passes G11.
    assert_gate_status("C1=C2CCCC(C1)CC2", &base, GateId::G11, GateStatus::Fail);
    assert_gate_status("C12C3=CCC1CC2C3", &base, GateId::G11, GateStatus::Pass);

    // P1-12: Diisopropyl L-tartrate (C2-symmetric 4-methyl class) & DEET / DMF (restricted amide C-N).
    assert_gate_status(
        "CC(C)OC(=O)[C@H](O)[C@H](O)C(=O)OC(C)C",
        &GateEvalContext {
            observed_13c_ppm: vec![171.2, 72.1, 70.1, 21.8, 21.6],
            observed_carbon_multiplicities: Some(CarbonMultiplicityCounts {
                ch3: Some(2),
                ..CarbonMultiplicityCounts::default()
            }),
            ..GateEvalContext::default()
        },
        GateId::G18,
        GateStatus::Pass,
    );
    assert_gate_status(
        "CC(C)OC(=O)[C@H](O)[C@H](O)C(=O)OC(C)C",
        &GateEvalContext {
            observed_carbon_multiplicities: Some(CarbonMultiplicityCounts {
                ch3: Some(2),
                ..CarbonMultiplicityCounts::default()
            }),
            ..GateEvalContext::default()
        },
        GateId::G20,
        GateStatus::Pass,
    );
    assert_gate_status(
        "CCN(CC)C(=O)c1cccc(C)c1",
        &GateEvalContext {
            observed_13c_ppm: vec![171.5, 138.2, 137.3, 129.9, 128.3, 127.0, 123.3, 43.3, 39.2, 21.4, 14.3, 12.9],
            ..GateEvalContext::default()
        },
        GateId::G18,
        GateStatus::Pass,
    );
    assert_gate_status(
        "CN(C)C=O",
        &GateEvalContext {
            observed_13c_ppm: vec![162.5, 36.5, 31.4],
            ..GateEvalContext::default()
        },
        GateId::G18,
        GateStatus::Pass,
    );

    // P1-13 & P2-17: Deuterium [2H] excluded from G19/G20; CDCl3 HSQC residual filtered;
    // all-NaN HSQC skipped; 3 closely spaced aliphatic CH2 carbons not under-counted.
    assert_gate_status(
        "CC(C)Cc1ccc(cc1)[C@H](C([2H])([2H])[2H])C(=O)O",
        &GateEvalContext {
            observed_1h_integral_total: Some(14.0),
            h1_integral_tolerance: 0.5,
            ..GateEvalContext::default()
        },
        GateId::G19,
        GateStatus::Pass,
    );
    assert_gate_status(
        "COc1ccc(Br)cc1",
        &GateEvalContext {
            solvent: Some("CDCl3".to_owned()),
            observed_hsqc: vec![
                (7.37, 132.3, false),
                (6.79, 115.7, false),
                (3.78, 55.4, false),
                (7.26, 77.16, false), // residual CHCl3 solvent cross-peak -> excluded!
            ],
            ..GateEvalContext::default()
        },
        GateId::G20,
        GateStatus::Pass,
    );
    assert_gate_status(
        "CCO",
        &GateEvalContext {
            observed_hsqc: vec![(f64::NAN, 50.0, true)],
            ..GateEvalContext::default()
        },
        GateId::G20,
        GateStatus::Skipped,
    );
    // 3 distinct CH2 carbons at 29.2, 29.6, 30.0 (>0.25 ppm apart) exceed butane-like 2 CH2 limit!
    assert_gate_status(
        "CCC(=O)CC", // 2 symmetry-equivalent CH2 -> max 1 CH2 signal; even 2 CH2 fails against 3!
        &GateEvalContext {
            observed_hsqc: vec![
                (1.25, 29.2, true),
                (1.26, 29.6, true),
                (1.27, 30.0, true),
            ],
            ..GateEvalContext::default()
        },
        GateId::G20,
        GateStatus::Fail,
    );

    // P2-15: Pentavalent aliphatic C attached to benzene must NOT falsely fail G15 Kekule gate.
    assert_gate_status("c1ccccc1C(C)(C)(C)(C)C", &base, GateId::G02, GateStatus::Fail);
    assert_gate_status("c1ccccc1C(C)(C)(C)(C)C", &base, GateId::G15, GateStatus::Skipped);

    // P2-16: Non-linear S(VI) ring passes G05; thiirene 1,1-dioxide passes G13.
    assert_gate_status("O=S1=NC=CN=1", &base, GateId::G05, GateStatus::Pass);
    assert_gate_status("O=S1(=O)C=C1", &base, GateId::G13, GateStatus::Pass);

    // P1-14: Invalid hrms_ppm_tol=0.0/NaN in closed loop is sanitized (does not crash referee into
    // premature convergence with combined_score == None); min_confidence_margin emits directive.
    let (_, asp_mass, asp_mh) =
        compute_candidate_hrms_mh("CC(=O)Oc1ccccc1C(=O)O").expect("aspirin");
    let bad_tol_ctx = GateEvalContext {
        target_exact_mass_da: Some(asp_mass),
        observed_hrms_mh: Some(asp_mh),
        hrms_ppm_tol: f64::NAN,
        observed_1h_ppm: vec![8.12, 7.62, 7.36, 7.14, 2.35],
        observed_13c_ppm: vec![169.8, 169.4, 151.1, 134.8, 132.4, 126.1, 123.9, 122.2, 21.0],
        ..GateEvalContext::default()
    };
    let rep_tol = run_closed_loop_case_verification(
        vec![CandidateProposal::new(
            "asp|pipe\nlabel",
            "Aspirin | pipe\nnewline",
            "CC(=O)Oc1ccccc1C(=O)O",
        )],
        &bad_tol_ctx,
        None,
        &CaseVerificationLoopConfig::default(),
        |_, _, _| Vec::new(),
    )
    .expect("sanitized NaN hrms_ppm_tol must still score cleanly");
    assert!(
        rep_tol.ranked_candidates[0].combined_score.is_some(),
        "referee must sanitize NaN hrms_ppm_tol and produce a real combined_score"
    );
    // P2-18: Markdown table cell escaping protects `|` and `\n`.
    assert!(
        rep_tol.markdown_summary.contains(r"Aspirin \| pipe newline"),
        "format_verification_markdown must escape `|` and newlines: {}",
        rep_tol.markdown_summary
    );

    // P1-14: min_confidence_margin unmet emits a disambiguation directive and invokes proposer.
    let mut margin_proposer_called = false;
    let margin_rep = run_closed_loop_case_verification(
        vec![
            CandidateProposal::new("para", "4-Bromoanisole", "COc1ccc(Br)cc1"),
            CandidateProposal::new("meta", "3-Bromoanisole", "COc1cccc(Br)c1"),
        ],
        &GateEvalContext {
            target_formula: Some("C7H7BrO".to_owned()),
            observed_1h_ppm: vec![7.37, 6.79, 3.78],
            observed_13c_ppm: vec![158.9, 132.3, 115.7, 112.9, 55.4],
            ..GateEvalContext::default()
        },
        None,
        &CaseVerificationLoopConfig {
            max_rounds: 2,
            target_score: 0.50,
            min_confidence_margin: 0.99, // intentionally unmet -> must emit directive & call proposer!
        },
        |_defects, directives, round| {
            assert_eq!(round, 1);
            margin_proposer_called = directives
                .iter()
                .any(|d| d.instruction.contains("Disambiguate"));
            Vec::new()
        },
    )
    .expect("margin loop succeeds");
    assert!(
        margin_proposer_called,
        "unmet min_confidence_margin must emit a disambiguation directive and invoke repair_proposer"
    );
    assert!(margin_rep.rounds[0].directives.iter().any(|d| d.instruction.contains("Disambiguate")));
}

#[test]
fn red07_rust_contract_and_real_3d_forward_nmr_scoring() {
    // 1. SSRF / non-loopback sidecar URLs are rejected strictly via `validate_sidecar_url`.
    for bad_url in [
        "http://127.0.0.1:80\\@evil.com/",
        "http://169.254.169.254:80/latest/meta-data",
        "http://127.0.0.1:8765/\r\nHost: evil.com",
        "http://127.0.0.1/predict",
    ] {
        let bad_req = CaseVerificationRequest {
            candidates: vec![CandidateProposal::new("c1", "Ethanol", "CCO")],
            target_formula: None,
            target_exact_mass_da: None,
            hrms_ppm_tol: 5.0,
            max_rounds: 1,
            target_score: 0.85,
            min_confidence_margin: 0.0,
            use_forward_nmr_3d: true,
            sidecar_url: Some(bad_url.to_owned()),
            expected_net_charge: 0,
            allow_radicals: false,
            allow_multi_component: false,
            require_defined_stereo: false,
            h1_integral_tolerance: 1.0,
            observed: CaseObservedEvidence::default(),
        };
        let err = run_case_verification_request(&bad_req, |_, _, _| Vec::new())
            .expect_err(&format!("SSRF/invalid sidecar_url `{bad_url}` must be rejected"));
        assert!(matches!(err, AiError::InvalidArgs { .. }));
    }

    // 2. Wire-compatible CaseVerificationRequest with `observed_1h_integral_total`, `observed_3j_hz`,
    //    and `use_forward_nmr_3d: true` populates real 3D forward NMR scores (`forward_3d: Some(...)`).
    let req = CaseVerificationRequest {
        candidates: vec![
            CandidateProposal::new("trans_butene", "(E)-2-Butene", "C/C=C/C"),
            CandidateProposal::new("cis_butene", "(Z)-2-Butene", "C/C=C\\C"),
        ],
        target_formula: Some("C4H8".to_owned()),
        target_exact_mass_da: None,
        hrms_ppm_tol: 5.0,
        max_rounds: 1,
        target_score: 0.85,
        min_confidence_margin: 0.0,
        use_forward_nmr_3d: true,
        sidecar_url: None,
        expected_net_charge: 0,
        allow_radicals: false,
        allow_multi_component: false,
        require_defined_stereo: true,
        h1_integral_tolerance: 1.0,
        observed: CaseObservedEvidence {
            observed_1h_ppm: vec![5.44, 1.60],
            observed_13c_ppm: vec![125.9, 17.8],
            observed_1h_integral_total: Some(8.0),
            observed_3j_hz: vec![15.2, 6.2],
            solvent: Some("CDCl3".to_owned()),
            ..CaseObservedEvidence::default()
        },
    };
    let rep = run_case_verification_request(&req, |_, _, _| Vec::new())
        .expect("3D forward NMR verification request succeeds");
    assert_eq!(rep.ranked_candidates.len(), 2);
    for cand in &rep.ranked_candidates {
        let f3d = cand
            .forward_3d
            .as_ref()
            .expect("use_forward_nmr_3d=true must populate real forward_3d score");
        assert!(
            f3d.score.is_finite() && (0.0..=1.0).contains(&f3d.score),
            "forward_3d.score must be finite in [0, 1], got {}",
            f3d.score
        );
        assert!(
            f3d.shift_mae_ppm.is_some_and(|v| v.is_finite() && v >= 0.0),
            "expected finite shift_mae_ppm, got {:?}",
            f3d.shift_mae_ppm
        );
        assert!(
            f3d.coupling_mae_hz.is_some_and(|v| v.is_finite() && v >= 0.0),
            "expected finite coupling_mae_hz for observed_3j_hz, got {:?}",
            f3d.coupling_mae_hz
        );
    }
}

#[test]
fn v11_vfy_04_p1_and_p2_regressions() {
    use bondsmith_ai::rdkit_gates::predict_nmr_3d_from_smiles;
    use nmr_dsp::{Solvent, forward_nmr_3d::Nucleus3D};

    // P1-1: CaseObservedEvidence carries 5 optional gate-policy overrides resolved over request defaults.
    let policy_json = serde_json::json!({
        "candidates": [
            { "id": "ac", "label": "Acetate salt", "smiles": "CC(=O)[O-].[Na+]" }
        ],
        "expected_net_charge": 0,
        "allow_multi_component": false,
        "observed": {
            "expected_net_charge": 0,
            "allow_radicals": true,
            "allow_multi_component": true,
            "require_defined_stereo": false,
            "h1_integral_tolerance": 2.5,
            "observed_1h_integral_total": 4.5
        }
    });
    let policy_req: CaseVerificationRequest =
        serde_json::from_value(policy_json).expect("deserialize CaseObservedEvidence policy overrides");
    assert_eq!(policy_req.observed.allow_multi_component, Some(true));
    assert_eq!(policy_req.observed.allow_radicals, Some(true));
    assert_eq!(policy_req.observed.h1_integral_tolerance, Some(2.5));
    let policy_rep = run_case_verification_request(&policy_req, |_, _, _| Vec::new())
        .expect("verification request with observed policy overrides succeeds");
    assert_eq!(
        policy_rep.ranked_candidates[0]
            .gate_report
            .outcome(GateId::G10)
            .expect("G10")
            .status,
        GateStatus::Pass,
        "observed.allow_multi_component=Some(true) must override top-level false"
    );
    assert_eq!(
        policy_rep.ranked_candidates[0]
            .gate_report
            .outcome(GateId::G19)
            .expect("G19")
            .status,
        GateStatus::Pass,
        "observed.h1_integral_tolerance=Some(2.5) must override top-level 1.0"
    );

    // P1-2: NaN / non-positive observed_hrms_mh is sanitized across request, referee, and evidence detection.
    for bad_mh in [f64::NAN, f64::INFINITY, 0.0, -181.05] {
        let req_bad_mh = CaseVerificationRequest {
            candidates: vec![CandidateProposal::new(
                "  asp_1  ",
                r"Aspirin \| slash",
                "CC(=O)Oc1ccccc1C(=O)O",
            )],
            target_formula: Some("C9H8O4".to_owned()),
            target_exact_mass_da: None,
            hrms_ppm_tol: 5.0,
            max_rounds: 1,
            target_score: 0.50,
            min_confidence_margin: 0.0,
            use_forward_nmr_3d: false,
            sidecar_url: None,
            expected_net_charge: 0,
            allow_radicals: false,
            allow_multi_component: false,
            require_defined_stereo: false,
            h1_integral_tolerance: 1.0,
            observed: CaseObservedEvidence {
                observed_hrms_mh: Some(bad_mh),
                observed_1h_ppm: vec![8.12, 7.62, 7.36, 7.14, 2.35],
                observed_13c_ppm: vec![169.8, 169.4, 151.1, 134.8, 132.4, 126.1, 123.9, 122.2, 21.0],
                ..CaseObservedEvidence::default()
            },
        };
        let rep = run_case_verification_request(&req_bad_mh, |_, _, _| Vec::new())
            .expect("NaN/non-positive observed_hrms_mh must not break verification");
        assert!(
            rep.ranked_candidates[0].combined_score.is_some(),
            "bad observed_hrms_mh ({bad_mh:?}) must not wipe out cohort spectral scores"
        );
        // P2: Trimmed IDs normalize cleanly across referee_scores, best_by_id, and winning_round.
        assert_eq!(rep.ranked_candidates[0].id, "asp_1");
        assert_eq!(rep.evidence_trail.winning_candidate_id.as_deref(), Some("asp_1"));
        assert_eq!(rep.evidence_trail.winning_round, Some(1));
        // P2: escape_md_cell escapes `\` before `|` so `\|` becomes `\\\|`.
        assert!(
            rep.markdown_summary.contains(r"Aspirin \\\| slash"),
            "escape_md_cell must escape backslash before pipe: {}",
            rep.markdown_summary
        );
    }

    // If ONLY NaN observed_hrms_mh was supplied (no NMR peaks), has_any_spectral_evidence must be false
    // so zero-failure candidates converge instead of getting stuck with combined_score == None.
    let nan_only_ctx = GateEvalContext {
        observed_hrms_mh: Some(f64::NAN),
        ..GateEvalContext::default()
    };
    let nan_only_rep = run_closed_loop_case_verification(
        vec![CandidateProposal::new("eth", "Ethanol", "CCO")],
        &nan_only_ctx,
        None,
        &CaseVerificationLoopConfig::default(),
        |_, _, _| Vec::new(),
    )
    .expect("NaN-only HRMS loop succeeds");
    assert!(
        nan_only_rep
            .stop_reason
            .as_deref()
            .is_some_and(|s| s.contains("Converged")),
        "NaN-only observed_hrms_mh must not falsely count as spectral evidence: {:?}",
        nan_only_rep.stop_reason
    );

    // P1-3: G17 deuterated alkenes & align_raw_to_mol_indices with [H] preceding [2H].
    let default_ctx = GateEvalContext::default();
    for valid_deut_alkene in [
        "C/C=C/[2H]",
        "[2H]/C=C/[2H]",
        "C/C=C([H])/[2H]",
        "[H]/C([2H])=C/C",
        "C/C=C([2H])/[3H]",
    ] {
        let rep = evaluate_25_chemistry_gates(valid_deut_alkene, &default_ctx);
        assert_eq!(
            rep.outcome(GateId::G17).expect("G17").status,
            GateStatus::Pass,
            "stereogenic deuterated alkene `{valid_deut_alkene}` must pass G17: {:?}",
            rep.outcome(GateId::G17)
        );
    }
    for invalid_alkene in ["C/C=C/[H]", "C/C=C([2H])/[2H]", "[2H]/C=C(C)/C"] {
        let rep = evaluate_25_chemistry_gates(invalid_alkene, &default_ctx);
        assert_eq!(
            rep.outcome(GateId::G17).expect("G17").status,
            GateStatus::Fail,
            "non-stereogenic alkene `{invalid_alkene}` must fail G17: {:?}",
            rep.outcome(GateId::G17)
        );
    }

    // P1-4 (G24): OH/NH protons explain 3.2-5.5 ppm when no sp3 hetero-CH exists,
    // and activated O-CH acylates pass up to 6.5 / 7.0 ppm.
    for (name, smi, h1, c13) in [
        ("tert-butanol", "CC(C)(C)O", vec![4.18, 1.11], vec![67.2, 31.1]),
        ("1-adamantanol", "OC12CC3CC(CC(C3)C1)C2", vec![4.30, 2.05, 1.62], vec![68.2, 45.4, 36.1, 30.8]),
        ("acetamide", "CC(=O)N", vec![5.45, 2.02], vec![173.4, 22.8]),
        ("benzamide", "NC(=O)c1ccccc1", vec![7.82, 7.51, 7.43, 5.50], vec![169.5, 133.4, 131.9, 128.6, 127.3]),
        ("1-phenylethyl acetate", "CC(=O)OC(C)c1ccccc1", vec![7.34, 5.88, 2.07, 1.54], vec![170.3, 141.7, 128.5, 127.9, 126.1, 72.3, 22.2, 21.3]),
        ("1-phenylethyl benzoate", "CC(OC(=O)c1ccccc1)c1ccccc1", vec![8.08, 7.45, 7.35, 6.14, 1.68], vec![165.8, 141.8, 132.9, 130.5, 129.6, 128.5, 128.3, 127.9, 126.1, 72.9, 22.4]),
        ("O-acetylmandelic acid", "CC(=O)OC(C(=O)O)c1ccccc1", vec![7.48, 7.39, 5.95, 2.19], vec![174.1, 170.5, 133.6, 129.3, 128.8, 127.7, 74.3, 20.6]),
        ("benzhydryl acetate", "CC(=O)OC(c1ccccc1)c1ccccc1", vec![7.34, 6.88, 2.16], vec![170.0, 140.2, 128.5, 127.9, 127.1, 76.9, 21.3]),
    ] {
        let ctx = GateEvalContext {
            observed_1h_ppm: h1,
            observed_13c_ppm: c13,
            ..GateEvalContext::default()
        };
        let rep = evaluate_25_chemistry_gates(smi, &ctx);
        assert_eq!(
            rep.outcome(GateId::G24).expect("G24").status,
            GateStatus::Pass,
            "real organic spectrum for {name} (`{smi}`) must pass G24: {:?}",
            rep.outcome(GateId::G24)
        );
    }

    // P1-4 (G22): Carboxylic acids & carboxylates exempt in 185-190 ppm (pivalic acid & sodium pivalate).
    for (name, smi, charge, c13) in [
        ("pivalic acid", "CC(C)(C)C(=O)O", 0, vec![185.9, 38.7, 27.1]),
        ("sodium pivalate", "CC(C)(C)C(=O)[O-]", -1, vec![188.2, 39.4, 28.0]),
    ] {
        let ctx = GateEvalContext {
            expected_net_charge: charge,
            observed_13c_ppm: c13,
            ..GateEvalContext::default()
        };
        let rep = evaluate_25_chemistry_gates(smi, &ctx);
        assert_eq!(
            rep.outcome(GateId::G22).expect("G22").status,
            GateStatus::Pass,
            "{name} must pass G22 in 185-190 ppm: {:?}",
            rep.outcome(GateId::G22)
        );
    }
    // Pivalic acid still fails G22 against a 205 ppm ketone peak, and ester still fails at 187 ppm.
    let piv_ketone = evaluate_25_chemistry_gates(
        "CC(C)(C)C(=O)O",
        &GateEvalContext {
            observed_13c_ppm: vec![205.0, 38.7, 27.1],
            ..GateEvalContext::default()
        },
    );
    assert_eq!(piv_ketone.outcome(GateId::G22).expect("G22").status, GateStatus::Fail);
    let ester_187 = evaluate_25_chemistry_gates(
        "CC(C)(C)C(=O)OC",
        &GateEvalContext {
            observed_13c_ppm: vec![187.0, 51.5, 38.7, 27.1],
            ..GateEvalContext::default()
        },
    );
    assert_eq!(ester_187.outcome(GateId::G22).expect("G22").status, GateStatus::Fail);

    // P1-5: G06 multivalent ionic formulas without disturbing monovalent element subscripts.
    for (smi, target, q) in [
        ("[O-]S(=O)(=O)[O-]", "[SO4]2-", -2),
        ("[O-]S(=O)(=O)[O-]", "SO4-2", -2),
        ("[O-]S(=O)(=O)[O-]", "O4S2-", -2),
        ("O=C([O-])[O-]", "CO32-", -2),
        ("O=C([O-])C(=O)[O-]", "C2O42-", -2),
        ("[Ca+2]", "Ca2+", 2),
        ("[Fe+3]", "Fe+3", 3),
        ("[Fe-4](C#N)(C#N)(C#N)(C#N)(C#N)C#N", "[Fe(CN)6]4-", -4),
        ("CC(=O)[O-]", "C2H3O2-", -1),
        ("[NH4+]", "NH4+", 1),
    ] {
        let ctx = GateEvalContext {
            target_formula: Some(target.to_owned()),
            expected_net_charge: q,
            ..GateEvalContext::default()
        };
        let rep = evaluate_25_chemistry_gates(smi, &ctx);
        assert_eq!(
            rep.outcome(GateId::G06).expect("G06").status,
            GateStatus::Pass,
            "formula `{target}` (q={q}) must match `{smi}`: {:?}",
            rep.outcome(GateId::G06)
        );
    }

    // P1-6: G08 Lewis adducts & Al/Sn organometallics must not fail negative organic DBE.
    for (name, smi) in [
        ("BF3.OEt2", "F[B-](F)(F)[O+](CC)CC"),
        ("BH3.NH3", "[BH3-][NH3+]"),
        ("BH3.NMe3", "[BH3-][N+](C)(C)C"),
        ("AlMe3", "C[Al](C)C"),
        ("SnMe4", "C[Sn](C)(C)C"),
    ] {
        let rep = evaluate_25_chemistry_gates(smi, &default_ctx);
        assert_ne!(
            rep.outcome(GateId::G08).expect("G08").status,
            GateStatus::Fail,
            "{name} (`{smi}`) must not fail G08: {:?}",
            rep.outcome(GateId::G08)
        );
    }

    // P1-7: cohort_smiles DoS gating, eval_g03_raw overflow guard, and G11 radius pruning.
    let hostile_peer_ctx = GateEvalContext {
        cohort_smiles: vec![
            "C(".repeat(5000),
            "not_a_valid_smiles!!!".to_owned(),
            "[C+999999999]".to_owned(),
            "CCO".to_owned(),
        ],
        ..GateEvalContext::default()
    };
    let dup_rep = evaluate_25_chemistry_gates("OCC", &hostile_peer_ctx);
    assert_eq!(
        dup_rep.outcome(GateId::G25).expect("G25").status,
        GateStatus::Fail,
        "valid peer `CCO` must still trigger G25 dedup after skipping invalid peers"
    );
    let huge_charge_rep =
        evaluate_25_chemistry_gates("[C+1000000000][C+1000000000][C+1000000000]", &default_ctx);
    assert_eq!(
        huge_charge_rep.outcome(GateId::G01).expect("G01").status,
        GateStatus::Fail,
        "absurd bracket charge > 32 must fail raw SMILES parse cleanly without i32 overflow"
    );
    let bredt_bad = evaluate_25_chemistry_gates("C1=C2CCC1CC2", &default_ctx);
    assert_eq!(
        bredt_bad.outcome(GateId::G11).expect("G11").status,
        GateStatus::Fail,
        "bicyclo[2.2.1]hept-1-ene must still fail G11 with tightened BFS radius"
    );

    // P2: G21 name reflects 150-225 ppm and predict_nmr_3d_from_smiles pre-guards heavy atoms.
    assert_eq!(GateId::G21.name(), "Carbonyl 13C (150-225 ppm) Parity");
    let huge_alkane = "C".repeat(520);
    let err_3d = predict_nmr_3d_from_smiles(
        &huge_alkane,
        1,
        42,
        Solvent::CdCl3,
        298.15,
        vec![Nucleus3D::H1],
        false,
        false,
    )
    .expect_err("520-heavy-atom SMILES must be rejected before ETKDGv3 embedding");
    assert!(matches!(err_3d, AiError::InvalidArgs { .. }));
}




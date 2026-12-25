//! Comprehensive unit, integration, end-to-end `.mzML`, and adversarial tests for the
//! BondSmith v1.1 LC-HRMS/MS Adductomics Builder and Diagnostic Fragment Screener.

use base64::Engine as _;
use base64::engine::general_purpose::STANDARD as BASE64_STANDARD;
use spectra_io::adductome::{
    ADE_PROTONATED_MZ, AdductBuildRequest, AdductConfidenceTier, AdductMechanism, AdductPanelKind,
    AdductScreenConfig, AdductomeError, CYT_PROTONATED_MZ, CustomElectrophile, CustomNucleophile,
    DEOXYRIBOSE_NEUTRAL_LOSS_DA, DiagnosticRuleKind, ELECTRON_MASS_DA, ElectrophileCategory,
    ElectrophileInput, Element, ElementalFormula, EsiChargeState, GSH_PROTONATED_MZ,
    GSH_PYROGLUTAMATE_NEUTRAL_LOSS_DA, GUA_PROTONATED_MZ, MAX_ESI_CHARGE, MAX_FORMULA_LEN,
    MAX_ISOTOPE_OFFSET, MAX_SCREEN_CANDIDATES, MAX_TOTAL_ATOMS, NucleophileClass,
    NucleophileInput, NucleophileSite, PROTON_MASS_DA, RIBOSE_NEUTRAL_LOSS_DA, SODIUM_ION_MASS_DA,
    THY_PROTONATED_MZ, average_molecular_weight, build_adduct_panel, build_covalent_adduct,
    builtin_electrophiles, builtin_nucleophiles, exact_monoisotopic_mass, format_formula_hill,
    isotope_envelope_to_mzml_pairs, lookup_electrophile, lookup_nucleophile, nucleophile_preset,
    parse_formula, screen_mzml_for_adducts, simulate_isotope_envelope,
};
use spectra_io::mzml::{
    ChromatogramKind, ChromatogramTrace, MsSpectrum, MzmlRun, Polarity, SpectrumRepresentation,
    match_hrms_isotope_envelope,
};

fn encode_f64_raw(values: &[f64]) -> String {
    let mut buf = Vec::with_capacity(values.len() * 8);
    for &v in values {
        buf.extend_from_slice(&v.to_le_bytes());
    }
    BASE64_STANDARD.encode(&buf)
}

#[derive(Clone)]
struct SyntheticScanSpec {
    ms_level: u8,
    rt_min: f64,
    polarity: Polarity,
    precursor_mz: Option<f64>,
    mz: Vec<f64>,
    intensities: Vec<f64>,
}

fn build_synthetic_mzml(run_id: &str, scans: &[SyntheticScanSpec]) -> MzmlRun {
    let mut spectra_xml = String::new();
    for (idx, scan) in scans.iter().enumerate() {
        let mz_b64 = encode_f64_raw(&scan.mz);
        let int_b64 = encode_f64_raw(&scan.intensities);
        let pol_cv = match scan.polarity {
            Polarity::Negative => {
                r#"<cvParam cvRef="MS" accession="MS:1000129" name="negative scan"/>"#
            }
            Polarity::Positive | Polarity::Unknown => {
                r#"<cvParam cvRef="MS" accession="MS:1000130" name="positive scan"/>"#
            }
        };
        let prec_xml = if let Some(pmz) = scan.precursor_mz {
            format!(
                r#"
          <precursorList count="1">
            <precursor>
              <selectedIonList count="1">
                <selectedIon>
                  <cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{pmz:.6}"/>
                </selectedIon>
              </selectedIonList>
            </precursor>
          </precursorList>"#
            )
        } else {
            String::new()
        };
        let tic: f64 = scan.intensities.iter().sum();
        spectra_xml.push_str(&format!(
            r#"
        <spectrum index="{idx}" id="scan={id}" defaultArrayLength="{n}">
          <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="{ms_level}"/>
          {pol_cv}
          <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum"/>
          <cvParam cvRef="MS" accession="MS:1000285" name="total ion current" value="{tic:.4}"/>
          <scanList count="1">
            <scan>
              <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{rt:.4}" unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"/>
            </scan>
          </scanList>{prec_xml}
          <binaryDataArrayList count="2">
            <binaryDataArray encodedLength="{mz_len}">
              <cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/>
              <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
              <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
              <binary>{mz_b64}</binary>
            </binaryDataArray>
            <binaryDataArray encodedLength="{int_len}">
              <cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/>
              <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
              <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
              <binary>{int_b64}</binary>
            </binaryDataArray>
          </binaryDataArrayList>
        </spectrum>"#,
            id = idx + 1,
            n = scan.mz.len(),
            ms_level = scan.ms_level,
            rt = scan.rt_min,
            mz_len = mz_b64.len(),
            int_len = int_b64.len(),
        ));
    }

    let xml = format!(
        r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="{run_id}" startTimeStamp="2026-12-24T12:00:00Z">
    <spectrumList count="{count}">{spectra_xml}
    </spectrumList>
  </run>
</mzML>"#,
        count = scans.len(),
    );
    MzmlRun::parse_bytes(xml.as_bytes()).expect("synthetic mzML must parse cleanly")
}

// ============================================================================
// 1. Formula Algebra, Hill Formatting & Exact Mass Tests
// ============================================================================

#[test]
fn formula_parsing_parentheses_isotopes_and_hill_formatting() {
    let cisplatin_frag = parse_formula("Pt(NH3)2").unwrap();
    assert_eq!(cisplatin_frag.count(Element::Pt), 1);
    assert_eq!(cisplatin_frag.count(Element::N), 2);
    assert_eq!(cisplatin_frag.count(Element::H), 6);
    assert_eq!(format_formula_hill(&cisplatin_frag), "H6N2Pt");

    let cisplatin_full = parse_formula("Pt(NH3)2Cl2").unwrap();
    assert_eq!(format_formula_hill(&cisplatin_full), "Cl2H6N2Pt");

    let nested = parse_formula("((CH2)2O)3").unwrap();
    assert_eq!(format_formula_hill(&nested), "C6H12O3");

    // Heavy isotope notations: bracketed, count-inside-brackets, leading prefix, and D.
    let c13_a = parse_formula("[13C]6H12O6").unwrap();
    let c13_b = parse_formula("[13C6]H12O6").unwrap();
    let c13_c = parse_formula("13C6H12O6").unwrap();
    assert_eq!(c13_a, c13_b);
    assert_eq!(c13_b, c13_c);
    assert_eq!(c13_a.count(Element::C13), 6);
    assert_eq!(c13_a.count(Element::C), 0);
    assert_eq!(format_formula_hill(&c13_a), "[13C]6H12O6");

    let labeled = parse_formula("C4H8[13C]2[15N]2[2H]4O2").unwrap();
    assert_eq!(labeled.count(Element::C), 4);
    assert_eq!(labeled.count(Element::C13), 2);
    assert_eq!(labeled.count(Element::N15), 2);
    assert_eq!(labeled.count(Element::D), 4);
    assert_eq!(format_formula_hill(&labeled), "C4[13C]2H8D4[15N]2O2");

    // Deuterium shorthand.
    let cd3od = parse_formula("CD3OD").unwrap();
    assert_eq!(cd3od.count(Element::C), 1);
    assert_eq!(cd3od.count(Element::D), 4);
    assert_eq!(cd3od.count(Element::O), 1);

    // Non-carbon Hill ordering (alphabetical including H).
    assert_eq!(format_formula_hill(&parse_formula("HCl").unwrap()), "ClH");
    assert_eq!(format_formula_hill(&parse_formula("HI").unwrap()), "HI");
    assert_eq!(format_formula_hill(&parse_formula("H2O").unwrap()), "H2O");

    // Programmatic ElementalFormula::from_counts matches parsed formula.
    let programmatic =
        ElementalFormula::from_counts([(Element::H, 2), (Element::O, 1)]).unwrap();
    assert_eq!(programmatic, parse_formula("H2O").unwrap());

    // All 19 elements parse and yield finite positive masses.
    let all_19 = parse_formula("CHNOSPFClBrISiBNaKPtSeD[13C][15N]").unwrap();
    assert_eq!(all_19.total_atoms(), 19);
    assert!(exact_monoisotopic_mass(&all_19) > 600.0);
    assert!(average_molecular_weight(&all_19) > 600.0);
}

#[test]
fn formula_addition_subtraction_and_diagnostic_mass_constants() {
    let dg = parse_formula("C10H13N5O4").unwrap();
    let dr = parse_formula("C5H8O3").unwrap();
    let gua = dg.checked_sub(&dr).unwrap();
    assert_eq!(format_formula_hill(&gua), "C5H5N5O");
    assert!((exact_monoisotopic_mass(&dr) - DEOXYRIBOSE_NEUTRAL_LOSS_DA).abs() < 1e-6);

    let rib = parse_formula("C5H8O4").unwrap();
    assert!((exact_monoisotopic_mass(&rib) - RIBOSE_NEUTRAL_LOSS_DA).abs() < 1e-6);

    let pyroglu = parse_formula("C5H7NO3").unwrap();
    assert!((exact_monoisotopic_mass(&pyroglu) - GSH_PYROGLUTAMATE_NEUTRAL_LOSS_DA).abs() < 1e-6);

    // Verify diagnostic protonated nucleobase ion constants against exact formula calculations.
    let gua_mh = exact_monoisotopic_mass(&parse_formula("C5H5N5O").unwrap()) + PROTON_MASS_DA;
    let ade_mh = exact_monoisotopic_mass(&parse_formula("C5H5N5").unwrap()) + PROTON_MASS_DA;
    let cyt_mh = exact_monoisotopic_mass(&parse_formula("C4H5N3O").unwrap()) + PROTON_MASS_DA;
    let thy_mh = exact_monoisotopic_mass(&parse_formula("C5H6N2O2").unwrap()) + PROTON_MASS_DA;
    assert!((gua_mh - GUA_PROTONATED_MZ).abs() < 1e-5);
    assert!((ade_mh - ADE_PROTONATED_MZ).abs() < 1e-5);
    assert!((cyt_mh - CYT_PROTONATED_MZ).abs() < 1e-5);
    assert!((thy_mh - THY_PROTONATED_MZ).abs() < 1e-5);

    // Every intact DNA/RNA nucleoside minus its sugar equals the exact free nucleobase!
    for nuc in builtin_nucleophiles() {
        match nuc.class {
            NucleophileClass::DnaNucleoside => {
                let base = nuc.formula.checked_sub(&dr).unwrap();
                let base_mh = exact_monoisotopic_mass(&base) + PROTON_MASS_DA;
                assert!((base_mh - nuc.diagnostic_base_ion_mz.unwrap()).abs() < 1e-5);
            }
            NucleophileClass::RnaNucleoside => {
                let base = nuc.formula.checked_sub(&rib).unwrap();
                let base_mh = exact_monoisotopic_mass(&base) + PROTON_MASS_DA;
                assert!((base_mh - nuc.diagnostic_base_ion_mz.unwrap()).abs() < 1e-5);
            }
            _ => {}
        }
    }
}

// ============================================================================
// 2. Isotope Envelope Simulation & mzml Compatibility Tests
// ============================================================================

#[test]
fn isotope_envelope_matches_brominated_reference_and_mzml_matcher() {
    // 4-bromoacetophenone (C8H7BrO), [M+H]+ = C8H8BrO+
    let formula = parse_formula("C8H7BrO").unwrap();
    let env = simulate_isotope_envelope(&formula, EsiChargeState::Protonated(1), 6).unwrap();
    assert!(env.len() >= 4);

    // Compare against exact reference values (198.975304, 199.978659, 200.973256, 201.976611).
    let expected = [
        (0_i16, 198.975_304, 100.0),
        (1_i16, 199.978_659, 8.78),
        (2_i16, 200.973_256, 97.30),
        (3_i16, 201.976_611, 8.54),
    ];
    for &(off, exp_mz, exp_rel) in &expected {
        let peak = env.iter().find(|p| p.nominal_offset == off).unwrap();
        let ppm = ((peak.mz - exp_mz) / exp_mz * 1e6).abs();
        assert!(ppm < 0.5, "offset {off}: got {:.6} vs {:.6} ({ppm:.3} ppm)", peak.mz, exp_mz);
        assert!(
            (peak.relative_intensity - exp_rel).abs() < 1.0,
            "offset {off}: rel {:.2} vs {exp_rel:.2}",
            peak.relative_intensity
        );
    }

    // Direct compatibility check with crate::mzml::match_hrms_isotope_envelope.
    let pairs = isotope_envelope_to_mzml_pairs(&env);
    let spec = MsSpectrum {
        id: "scan=1".to_string(),
        index: 0,
        ms_level: 1,
        retention_time_min: 1.0,
        polarity: Polarity::Positive,
        representation: SpectrumRepresentation::Centroid,
        tic: 1000.0,
        base_peak_mz: Some(pairs[0].0),
        base_peak_intensity: Some(1000.0),
        precursor_mz: None,
        mz: pairs.iter().map(|&(m, _)| m * (1.0 + 0.3e-6)).collect(),
        intensities: pairs.iter().map(|&(_, i)| i * 100.0).collect(),
    };
    let report = match_hrms_isotope_envelope(&spec, &pairs, 5.0);
    assert!(report.passed);
    assert!(report.isotope_cosine > 0.9999);
    assert!(report.monoisotopic_error_ppm.unwrap().abs() < 0.5);
}

#[test]
fn isotope_envelope_covers_pt_cl_b_si_and_multicharge() {
    // Cisplatin Pt(II)(NH3)2 + dG (-H2 stoichiometry): C10H17N7O4Pt,
    // [M+H]+ = 495.106270 (195Pt), [M+2H]2+ = 248.056773.
    // Verify 192Pt (-3), 194Pt (-1), 195Pt (0, base), 196Pt (+1), 198Pt (+3).
    let dg_pt = build_covalent_adduct(&AdductBuildRequest::new(
        NucleophileSite::DgN7,
        "cisplatin",
    ))
    .unwrap();
    assert_eq!(dg_pt.adduct_formula_hill, "C10H17N7O4Pt");
    let mh_env = dg_pt.envelope_for(EsiChargeState::Protonated(1)).unwrap();
    let m2h_pt_env = dg_pt.envelope_for(EsiChargeState::Protonated(2)).unwrap();
    assert!((mh_env.exact_mz - 495.106_270).abs() < 1e-5);
    assert!((m2h_pt_env.exact_mz - 248.056_773).abs() < 1e-5);

    let p_192 = mh_env
        .isotope_envelope
        .iter()
        .find(|p| p.nominal_offset == -3)
        .expect("192Pt peak must be present");
    let p_194 = mh_env
        .isotope_envelope
        .iter()
        .find(|p| p.nominal_offset == -1)
        .expect("194Pt peak must be present");
    let p_195 = mh_env
        .isotope_envelope
        .iter()
        .find(|p| p.nominal_offset == 0)
        .expect("195Pt monoisotopic peak must be present");
    let p_196 = mh_env
        .isotope_envelope
        .iter()
        .find(|p| p.nominal_offset == 1)
        .expect("196Pt peak must be present");
    let p_198 = mh_env
        .isotope_envelope
        .iter()
        .find(|p| p.nominal_offset == 3)
        .expect("198Pt peak must be present");

    assert!((p_192.relative_intensity - 2.0).abs() < 0.8);
    assert!((p_195.relative_intensity - 100.0).abs() < 1e-9);
    assert!((p_194.relative_intensity - 92.0).abs() < 8.0);
    assert!((p_196.relative_intensity - 81.0).abs() < 6.0);
    assert!((p_198.relative_intensity - 22.0).abs() < 4.0);
    // Coalesced 195Pt + (194Pt + 13C) centroid lies within < 0.5 ppm (~0.1 mDa) of pure 195Pt exact m/z.
    let pt_centroid_ppm = ((p_195.mz - mh_env.exact_mz) / mh_env.exact_mz * 1e6).abs();
    assert!(
        pt_centroid_ppm < 0.5,
        "195Pt coalesced centroid shift ({pt_centroid_ppm:.3} ppm) should be < 0.5 ppm"
    );

    // Chlorambucil -HCl monoadduct retains 1 Cl atom -> ~32% M+2 signature (+ 13C/18O).
    let dg_chl = build_covalent_adduct(&AdductBuildRequest::new(
        NucleophileSite::DgN7,
        "chlorambucil",
    ))
    .unwrap();
    assert_eq!(dg_chl.adduct_formula.count(Element::Cl), 1);
    let cl_env = dg_chl.envelope_for(EsiChargeState::Protonated(1)).unwrap();
    let m2 = cl_env
        .isotope_envelope
        .iter()
        .find(|p| p.nominal_offset == 2)
        .unwrap();
    assert!(m2.relative_intensity > 33.0 && m2.relative_intensity < 40.0);

    // Boron (10B/11B ~ 24.8 : 100.0) and Silicon (28/29/30Si).
    let b_env =
        simulate_isotope_envelope(&parse_formula("BH3O3").unwrap(), EsiChargeState::Neutral, 4)
            .unwrap();
    let b10 = b_env.iter().find(|p| p.nominal_offset == -1).unwrap();
    let b11 = b_env.iter().find(|p| p.nominal_offset == 0).unwrap();
    assert!((b11.relative_intensity - 100.0).abs() < 1e-9);
    assert!((b10.relative_intensity - 24.84).abs() < 0.5);

    let si_env =
        simulate_isotope_envelope(&parse_formula("SiH4").unwrap(), EsiChargeState::Neutral, 4)
            .unwrap();
    let si29 = si_env.iter().find(|p| p.nominal_offset == 1).unwrap();
    let si30 = si_env.iter().find(|p| p.nominal_offset == 2).unwrap();
    assert!((si29.relative_intensity - 5.12).abs() < 0.2);
    assert!((si30.relative_intensity - 3.35).abs() < 0.2);

    // Multi-charge [M+2H]2+ spacing is ~0.5017 Da per nominal unit.
    let m2h_env = dg_chl.envelope_for(EsiChargeState::Protonated(2)).unwrap();
    let z2_m0 = m2h_env.isotope_envelope.iter().find(|p| p.nominal_offset == 0).unwrap();
    let z2_m1 = m2h_env.isotope_envelope.iter().find(|p| p.nominal_offset == 1).unwrap();
    assert!(((z2_m1.mz - z2_m0.mz) - 0.5016).abs() < 0.002);
}

// ============================================================================
// 3. Curated Libraries & Exact Adduct Constructor Verification
// ============================================================================

#[test]
fn builtin_libraries_meet_coverage_and_lookup_requirements() {
    let nucs = builtin_nucleophiles();
    let protein_count = nucs
        .iter()
        .filter(|n| n.class == NucleophileClass::ProteinPeptide)
        .count();
    let dna_rna_count = nucs
        .iter()
        .filter(|n| {
            matches!(
                n.class,
                NucleophileClass::DnaNucleoside
                    | NucleophileClass::DnaDepurinatedBase
                    | NucleophileClass::RnaNucleoside
            )
        })
        .count();
    assert_eq!(protein_count, 8);
    assert_eq!(dna_rna_count, 10); // 9 sites + depurinating Gua_N7 variant

    assert_eq!(lookup_nucleophile("dG_N2").unwrap().site, NucleophileSite::DgN2);
    assert_eq!(lookup_nucleophile("dG-N7").unwrap().site, NucleophileSite::DgN7);
    assert_eq!(
        lookup_nucleophile("Gua_N7").unwrap().site,
        NucleophileSite::DgN7Depurinated
    );
    assert_eq!(
        lookup_nucleophile("GSH").unwrap().site,
        NucleophileSite::Glutathione
    );
    assert_eq!(lookup_nucleophile("Cys-SH").unwrap().site, NucleophileSite::CysSh);
    assert!(lookup_nucleophile("nonexistent_site").is_none());

    let elecs = builtin_electrophiles();
    assert!(elecs.len() >= 24, "expected >= 24 curated electrophiles, got {}", elecs.len());
    assert_eq!(
        elecs
            .iter()
            .filter(|e| e.category == ElectrophileCategory::OxidativeLipidPeroxidation)
            .count(),
        8
    );
    assert_eq!(
        elecs
            .iter()
            .filter(|e| e.category == ElectrophileCategory::MicroplasticPolymerAdditive)
            .count(),
        12
    );
    assert_eq!(
        elecs
            .iter()
            .filter(|e| e.category == ElectrophileCategory::EnvironmentalClinicalProbe)
            .count(),
        6
    );

    for slug in [
        "Acrolein",
        "4-HNE",
        "MDA",
        "Glyoxal",
        "Methylglyoxal",
        "Formaldehyde",
        "Acetaldehyde",
        "Crotonaldehyde",
        "Styrene oxide",
        "BADGE",
        "BPA-o-quinone",
        "BHET",
        "Terephthalic acid",
        "MEHP",
        "DBP",
        "Epsilon-caprolactam",
        "Acrylamide",
        "Vinyl chloride epoxide",
        "Ethylene oxide",
        "Propylene oxide",
        "BPDE",
        "N-Ethylmaleimide",
        "Iodoacetamide",
        "4-Vinylpyridine",
        "Cisplatin",
        "Chlorambucil",
    ] {
        assert!(
            lookup_electrophile(slug).is_some(),
            "electrophile lookup failed for '{slug}'"
        );
    }
}

#[test]
fn canonical_covalent_adduct_masses_and_ms2_rules_are_exact() {
    // 1. dG-N2 + Acrolein: C13H17N5O5, [M+H]+ = 324.130245, [M+H - dR]+ = 208.082901.
    let dg_acrolein =
        build_covalent_adduct(&AdductBuildRequest::new(NucleophileSite::DgN2, "Acrolein")).unwrap();
    assert_eq!(dg_acrolein.adduct_formula_hill, "C13H17N5O5");
    assert!((dg_acrolein.monoisotopic_neutral_mass - 323.122_969).abs() < 1e-5);
    assert!((dg_acrolein.mz_for(EsiChargeState::Protonated(1)).unwrap() - 324.130_245).abs() < 1e-5);
    assert!(
        (dg_acrolein.mz_for(EsiChargeState::Sodiated).unwrap()
            - (323.122_969 + SODIUM_ION_MASS_DA))
            .abs()
            < 1e-5
    );
    assert!(
        (dg_acrolein.mz_for(EsiChargeState::Deprotonated).unwrap()
            - (323.122_969 - PROTON_MASS_DA))
            .abs()
            < 1e-5
    );
    // Check full standard ESI charge table: [M+H]+..[M+6H]6+, [M+Na]+, [M-H]- (8 entries).
    assert_eq!(dg_acrolein.charge_envelopes.len(), 8);
    assert!(dg_acrolein.diagnostic_rules.iter().any(|r| {
        r.kind == DiagnosticRuleKind::NeutralLoss
            && r.is_signature
            && (r.target_da_or_mz - DEOXYRIBOSE_NEUTRAL_LOSS_DA).abs() < 1e-6
    }));
    assert!(dg_acrolein.diagnostic_rules.iter().any(|r| {
        r.kind == DiagnosticRuleKind::ProductIon
            && r.is_signature
            && (r.target_da_or_mz - 208.082_901).abs() < 1e-5
    }));

    // 2. dG-N7 + Styrene oxide (intact vs depurinated Gua-N7).
    let dg_so = build_covalent_adduct(&AdductBuildRequest::new(
        NucleophileSite::DgN7,
        "Styrene oxide",
    ))
    .unwrap();
    assert_eq!(dg_so.adduct_formula_hill, "C18H21N5O5");
    assert!((dg_so.mz_for(EsiChargeState::Protonated(1)).unwrap() - 388.161_545).abs() < 1e-5);

    let gua_so = build_covalent_adduct(&AdductBuildRequest::new(
        NucleophileSite::DgN7Depurinated,
        "Styrene oxide",
    ))
    .unwrap();
    assert_eq!(gua_so.adduct_formula_hill, "C13H13N5O2");
    assert!((gua_so.mz_for(EsiChargeState::Protonated(1)).unwrap() - 272.114_201).abs() < 1e-5);
    assert!(
        !gua_so
            .diagnostic_rules
            .iter()
            .any(|r| (r.target_da_or_mz - DEOXYRIBOSE_NEUTRAL_LOSS_DA).abs() < 1e-3),
        "depurinated Gua adduct must not require a -116 Da deoxyribose loss"
    );

    // 3. GSH + 4-HNE: C19H33N3O8S, [M+H]+ = 464.206113, -129.042593 Da pyroglutamate loss.
    let gsh_hne = build_covalent_adduct(&AdductBuildRequest::new(
        NucleophileSite::Glutathione,
        "4-HNE",
    ))
    .unwrap();
    assert_eq!(gsh_hne.adduct_formula_hill, "C19H33N3O8S");
    assert!((gsh_hne.mz_for(EsiChargeState::Protonated(1)).unwrap() - 464.206_113).abs() < 1e-5);
    assert!(gsh_hne.diagnostic_rules.iter().any(|r| {
        r.kind == DiagnosticRuleKind::NeutralLoss
            && (r.target_da_or_mz - GSH_PYROGLUTAMATE_NEUTRAL_LOSS_DA).abs() < 1e-6
    }));
    assert!(gsh_hne.diagnostic_rules.iter().any(|r| {
        r.kind == DiagnosticRuleKind::ProductIon
            && (r.target_da_or_mz - GSH_PROTONATED_MZ).abs() < 1e-5
    }));

    // 4. Cys + BADGE: C24H31NO6S, [M+H]+ = 462.194485.
    let cys_badge =
        build_covalent_adduct(&AdductBuildRequest::new(NucleophileSite::CysSh, "BADGE")).unwrap();
    assert_eq!(cys_badge.adduct_formula_hill, "C24H31NO6S");
    assert!((cys_badge.delta_mass_da - 340.167_459).abs() < 1e-5);
    assert!((cys_badge.mz_for(EsiChargeState::Protonated(1)).unwrap() - 462.194_485).abs() < 1e-5);

    // 5. Lys + MDA Schiff base (-H2O): C9H16N2O3, delta = +54.010565 Da.
    let lys_mda =
        build_covalent_adduct(&AdductBuildRequest::new(NucleophileSite::LysNh2, "MDA")).unwrap();
    assert_eq!(lys_mda.adduct_formula_hill, "C9H16N2O3");
    assert_eq!(lys_mda.mechanism, AdductMechanism::SchiffBaseImine);
    assert!((lys_mda.delta_mass_da - 54.010_565).abs() < 1e-5);
    assert!((lys_mda.mz_for(EsiChargeState::Protonated(1)).unwrap() - 201.123_369).abs() < 1e-5);

    // 6. Cys + IAM (-HI) = exact +57.021464 Da carbamidomethyl shift!
    let cys_iam =
        build_covalent_adduct(&AdductBuildRequest::new(NucleophileSite::CysSh, "IAM")).unwrap();
    assert_eq!(cys_iam.adduct_formula_hill, "C5H10N2O3S");
    assert!((cys_iam.delta_mass_da - 57.021_464).abs() < 1e-6);
    assert!((cys_iam.mz_for(EsiChargeState::Protonated(1)).unwrap() - 179.048_490).abs() < 1e-5);
    assert!(cys_iam.diagnostic_rules.iter().any(|r| {
        r.kind == DiagnosticRuleKind::ProductIon && (r.target_da_or_mz - 133.043_011).abs() < 1e-4
    }));

    // 7. RNA nucleoside (rG_N7 + Ethylene oxide): mandatory -132.042259 Da ribose neutral loss!
    let rg_eo = build_covalent_adduct(&AdductBuildRequest::new(
        NucleophileSite::RgN7,
        "Ethylene oxide",
    ))
    .unwrap();
    assert_eq!(rg_eo.adduct_formula_hill, "C12H17N5O6");
    assert!(rg_eo.diagnostic_rules.iter().any(|r| {
        r.kind == DiagnosticRuleKind::NeutralLoss
            && r.is_signature
            && (r.target_da_or_mz - RIBOSE_NEUTRAL_LOSS_DA).abs() < 1e-6
    }));

    // 8. Custom nucleophile + custom electrophile + JSON round-trip.
    let custom_nuc = CustomNucleophile {
        name: "HSA Cys34 Peptide (ALVLIAFAQYLQQCPFEDHVK)".to_string(),
        formula: parse_formula("C114H172N28O30S").unwrap(),
        smiles: None,
        class: NucleophileClass::Custom,
        diagnostic_neutral_losses_da: vec![63.998_285],
        diagnostic_product_ions_mz: vec![249.123_37],
    };
    let custom_elec = CustomElectrophile {
        name: "Custom Brominated Michael Probe".to_string(),
        formula: parse_formula("C5H5BrO2").unwrap(),
        smiles: None,
        category: ElectrophileCategory::Custom,
        default_mechanism: AdductMechanism::MichaelAddition,
    };
    let custom_adduct = build_covalent_adduct(&AdductBuildRequest::new(
        NucleophileInput::Custom(custom_nuc),
        ElectrophileInput::Custom(custom_elec),
    ))
    .unwrap();
    assert_eq!(custom_adduct.adduct_formula.count(Element::Br), 1);
    assert!(custom_adduct
        .diagnostic_rules
        .iter()
        .any(|r| (r.target_da_or_mz - 63.998_285).abs() < 1e-6));
    let json = serde_json::to_string(&custom_adduct).unwrap();
    let roundtrip: spectra_io::adductome::CovalentAdductSpec =
        serde_json::from_str(&json).unwrap();
    assert_eq!(roundtrip.adduct_formula_hill, custom_adduct.adduct_formula_hill);
}

#[test]
fn all_four_curated_screening_panels_build_cleanly() {
    for kind in [
        AdductPanelKind::DnaAdductome,
        AdductPanelKind::MicroplasticPolymerAdditives,
        AdductPanelKind::OxidativeLipidStress,
        AdductPanelKind::ProteinCysteineProbes,
    ] {
        let panel = build_adduct_panel(kind).unwrap();
        assert!(panel.len() >= 10, "panel {kind:?} should contain >= 10 adducts");
        assert!(panel.len() <= MAX_SCREEN_CANDIDATES);
        for spec in &panel {
            assert!(spec.monoisotopic_neutral_mass.is_finite());
            assert!(spec.monoisotopic_neutral_mass > 0.0);
            assert!(!spec.charge_envelopes.is_empty());
            assert!(!spec.diagnostic_rules.is_empty());
        }
    }
}

// ============================================================================
// 4. End-to-End Synthetic .mzML MS1 + MS2 Screening Tests
// ============================================================================

#[test]
fn end_to_end_mzml_screens_dg_acrolein_gsh_styrene_oxide_and_rejects_decoys() {
    let dg_acrolein =
        build_covalent_adduct(&AdductBuildRequest::new(NucleophileSite::DgN2, "Acrolein")).unwrap();
    let gsh_styrene = build_covalent_adduct(&AdductBuildRequest::new(
        NucleophileSite::Glutathione,
        "Styrene oxide",
    ))
    .unwrap();
    let lys_mda =
        build_covalent_adduct(&AdductBuildRequest::new(NucleophileSite::LysNh2, "MDA")).unwrap();
    let cys_badge =
        build_covalent_adduct(&AdductBuildRequest::new(NucleophileSite::CysSh, "BADGE")).unwrap();
    let absent_bpde =
        build_covalent_adduct(&AdductBuildRequest::new(NucleophileSite::DgN2, "BPDE")).unwrap();
    let absent_dg_so = build_covalent_adduct(&AdductBuildRequest::new(
        NucleophileSite::DgN7,
        "Styrene oxide",
    ))
    .unwrap();

    let dg_env = dg_acrolein.envelope_for(EsiChargeState::Protonated(1)).unwrap();
    let gsh_env = gsh_styrene.envelope_for(EsiChargeState::Protonated(1)).unwrap();
    let lys_env = lys_mda.envelope_for(EsiChargeState::Protonated(1)).unwrap();
    let badge_mz = cys_badge.mz_for(EsiChargeState::Protonated(1)).unwrap();

    // Verify exact textbook m/z targets before building synthetic LC-HRMS/MS data.
    assert!((dg_env.exact_mz - 324.130_245).abs() < 1e-5);
    assert!((gsh_env.exact_mz - 428.148_598).abs() < 1e-5);

    // Realistic sub-ppm instrument mass calibration offsets (+0.4 ppm and -0.5 ppm).
    let dg_drift = 1.0 + 0.4e-6;
    let gsh_drift = 1.0 - 0.5e-6;
    let lys_drift = 1.0 + 0.3e-6;

    let mut scans = Vec::new();
    for step in 0..25 {
        let rt = 2.0 + (step as f64) * 0.20; // 2.00 .. 6.80 min
        let mut mz = Vec::new();
        let mut inten = Vec::new();

        // Gaussian elution of dG-N2 + Acrolein centered at rt = 3.40 min.
        let g_dg = (-0.5 * ((rt - 3.40) / 0.20).powi(2)).exp();
        if g_dg > 0.01 {
            for p in &dg_env.isotope_envelope {
                mz.push(p.mz * dg_drift);
                inten.push(250_000.0 * g_dg * (p.relative_intensity / 100.0));
            }
        }

        // Gaussian elution of GSH + Styrene oxide centered at rt = 4.80 min.
        let g_gsh = (-0.5 * ((rt - 4.80) / 0.20).powi(2)).exp();
        if g_gsh > 0.01 {
            for p in &gsh_env.isotope_envelope {
                mz.push(p.mz * gsh_drift);
                inten.push(180_000.0 * g_gsh * (p.relative_intensity / 100.0));
            }
        }

        // Tier 2 Putative control: Lys + MDA with exact MS1 + isotope envelope at rt = 5.80 min, NO MS2.
        let g_lys = (-0.5 * ((rt - 5.80) / 0.20).powi(2)).exp();
        if g_lys > 0.01 {
            for p in &lys_env.isotope_envelope {
                mz.push(p.mz * lys_drift);
                inten.push(90_000.0 * g_lys * (p.relative_intensity / 100.0));
            }
        }

        // Decoy 1 (isobaric wrong-isotope interference at Cys+BADGE m/z): single peak ONLY (no M+1/M+2).
        if (rt - 4.00).abs() < 0.25 {
            mz.push(badge_mz);
            inten.push(50_000.0);
        }

        // Decoy 2 (off-mass background ion nowhere near dG-N7 + Styrene oxide 388.1615).
        mz.push(388.250_000);
        inten.push(75_000.0);

        scans.push(SyntheticScanSpec {
            ms_level: 1,
            rt_min: rt,
            polarity: Polarity::Positive,
            precursor_mz: None,
            mz,
            intensities: inten,
        });

        // Interleave MS2 for dG-Acrolein near its 3.40 min apex:
        // -116.047344 Da deoxyribose loss -> m/z 208.082901 [Gua+Acrolein+H]+, plus [Gua+H]+ 152.05669.
        if (rt - 3.40).abs() < 0.05 {
            let prec = dg_env.exact_mz * dg_drift;
            scans.push(SyntheticScanSpec {
                ms_level: 2,
                rt_min: rt + 0.02,
                polarity: Polarity::Positive,
                precursor_mz: Some(prec),
                mz: vec![
                    GUA_PROTONATED_MZ * dg_drift,
                    208.082_901 * dg_drift,
                    prec,
                ],
                intensities: vec![32_000.0, 115_000.0, 12_000.0],
            });
        }

        // Interleave MS2 for GSH-Styrene oxide near its 4.80 min apex:
        // -129.042593 Da pyroglutamic acid loss -> m/z 299.106005, plus [GSH+H]+ 308.091083.
        if (rt - 4.80).abs() < 0.05 {
            let prec = gsh_env.exact_mz * gsh_drift;
            scans.push(SyntheticScanSpec {
                ms_level: 2,
                rt_min: rt + 0.02,
                polarity: Polarity::Positive,
                precursor_mz: Some(prec),
                mz: vec![
                    299.106_005 * gsh_drift,
                    GSH_PROTONATED_MZ * gsh_drift,
                    prec,
                ],
                intensities: vec![88_000.0, 24_000.0, 9_000.0],
            });
        }
    }

    let run = build_synthetic_mzml("adductome_e2e_run", &scans);
    let candidates = vec![
        absent_bpde,
        absent_dg_so,
        cys_badge,
        lys_mda,
        gsh_styrene,
        dg_acrolein,
    ];
    let config = AdductScreenConfig {
        ms1_ppm_tol: 5.0,
        ms2_ppm_tol: 10.0,
        precursor_isolation_da: 1.0,
        rt_window_min: 0.5,
        min_ms1_intensity: 500.0,
        min_ms2_intensity: 100.0,
        min_isotope_cosine: 0.90,
        charge_states: vec![EsiChargeState::Protonated(1)],
        polarity: Polarity::Positive,
    };

    let report = screen_mzml_for_adducts(&run, &candidates, &config).unwrap();
    assert_eq!(report.candidates_screened, 6);
    assert_eq!(report.tier1_confirmed_count, 2);
    assert_eq!(report.tier2_putative_count, 1);
    assert_eq!(report.tier3_ms1_only_count, 1);
    assert_eq!(report.hits.len(), 4);

    // Top 2 hits must both be Tier1Confirmed with < 1 ppm MS1 error and exact MS2 matches.
    let top1 = &report.hits[0];
    let top2 = &report.hits[1];
    assert_eq!(top1.confidence_tier, AdductConfidenceTier::Tier1Confirmed);
    assert_eq!(top2.confidence_tier, AdductConfidenceTier::Tier1Confirmed);

    let dg_hit = report
        .hits
        .iter()
        .find(|h| h.adduct_id == "dG_N2+acrolein")
        .expect("dG-N2 + Acrolein hit must be present");
    assert_eq!(dg_hit.confidence_tier, AdductConfidenceTier::Tier1Confirmed);
    assert!(dg_hit.ms1_error_ppm.abs() < 1.0);
    assert!(dg_hit.isotope_cosine > 0.999);
    assert!((dg_hit.apex_rt_min - 3.40).abs() < 0.05);
    assert!(
        dg_hit.matched_ms2_diagnostics.iter().any(|d| {
            d.kind == DiagnosticRuleKind::NeutralLoss
                && (d.expected_da_or_mz - DEOXYRIBOSE_NEUTRAL_LOSS_DA).abs() < 1e-5
                && d.error_ppm.abs() < 1.0
        }),
        "dG-Acrolein must match the -116.0473 Da deoxyribose neutral loss"
    );
    assert!(
        dg_hit.matched_ms2_diagnostics.iter().any(|d| {
            d.kind == DiagnosticRuleKind::ProductIon
                && (d.expected_da_or_mz - 208.082_901).abs() < 1e-4
                && d.error_ppm.abs() < 1.0
        }),
        "dG-Acrolein must match m/z 208.0829 [Gua+Acrolein+H]+"
    );

    let gsh_hit = report
        .hits
        .iter()
        .find(|h| h.adduct_id == "Glutathione+styrene-oxide")
        .expect("GSH + Styrene oxide hit must be present");
    assert_eq!(gsh_hit.confidence_tier, AdductConfidenceTier::Tier1Confirmed);
    assert!(gsh_hit.ms1_error_ppm.abs() < 1.0);
    assert!(gsh_hit.isotope_cosine > 0.999);
    assert!(
        gsh_hit.matched_ms2_diagnostics.iter().any(|d| {
            d.kind == DiagnosticRuleKind::NeutralLoss
                && (d.expected_da_or_mz - GSH_PYROGLUTAMATE_NEUTRAL_LOSS_DA).abs() < 1e-5
                && d.error_ppm.abs() < 1.0
        }),
        "GSH-Styrene oxide must match the -129.0426 Da pyroglutamic acid neutral loss"
    );

    // Tier 2 Putative ranked #3, Tier 3 MS1-only wrong-isotope decoy ranked #4.
    assert_eq!(report.hits[2].adduct_id, "LysNh2+mda");
    assert_eq!(report.hits[2].confidence_tier, AdductConfidenceTier::Tier2Putative);
    assert_eq!(report.hits[3].adduct_id, "CysSh+badge");
    assert_eq!(report.hits[3].confidence_tier, AdductConfidenceTier::Tier3Ms1Only);

    // Absent adducts and off-mass decoy must NOT appear in hits.
    assert!(!report.hits.iter().any(|h| h.adduct_id == "dG_N2+bpde"));
    assert!(!report.hits.iter().any(|h| h.adduct_id == "dG_N7+styrene-oxide"));

    // All floats are finite and report round-trips cleanly through JSON.
    for h in &report.hits {
        assert!(h.composite_score.is_finite() && (0.0..=1.0).contains(&h.composite_score));
        assert!(h.ms1_error_ppm.is_finite());
        assert!(h.isotope_cosine.is_finite());
        assert!(h.eic_area.is_finite());
    }
    let serialized = serde_json::to_string(&report).unwrap();
    let decoded: spectra_io::adductome::AdductScreenReport =
        serde_json::from_str(&serialized).unwrap();
    assert_eq!(decoded.hits.len(), report.hits.len());
    assert_eq!(decoded.hits[0].adduct_id, report.hits[0].adduct_id);
}

#[test]
fn end_to_end_mzml_confirms_platinum_and_chlorine_isotope_adducts_and_multicharge_ms2() {
    let dg_pt = build_covalent_adduct(&AdductBuildRequest::new(
        NucleophileSite::DgN7,
        "cisplatin",
    ))
    .unwrap();
    let dg_chl = build_covalent_adduct(&AdductBuildRequest::new(
        NucleophileSite::DgN7,
        "chlorambucil",
    ))
    .unwrap();

    let pt_env_z1 = dg_pt.envelope_for(EsiChargeState::Protonated(1)).unwrap();
    let chl_env_z2 = dg_chl.envelope_for(EsiChargeState::Protonated(2)).unwrap();

    let pt_frag_mz = pt_env_z1.exact_mz - DEOXYRIBOSE_NEUTRAL_LOSS_DA;
    // For z = 2, a -116.047344 Da neutral loss shifts fragment m/z by -58.023672 m/z units!
    let chl_z2_frag_mz = chl_env_z2.exact_mz - (DEOXYRIBOSE_NEUTRAL_LOSS_DA / 2.0);

    let scans = vec![
        SyntheticScanSpec {
            ms_level: 1,
            rt_min: 2.0,
            polarity: Polarity::Positive,
            precursor_mz: None,
            mz: pt_env_z1.isotope_envelope.iter().map(|p| p.mz).collect(),
            intensities: pt_env_z1
                .isotope_envelope
                .iter()
                .map(|p| p.relative_intensity * 1000.0)
                .collect(),
        },
        SyntheticScanSpec {
            ms_level: 2,
            rt_min: 2.05,
            polarity: Polarity::Positive,
            precursor_mz: Some(pt_env_z1.exact_mz),
            mz: vec![pt_frag_mz, GUA_PROTONATED_MZ],
            intensities: vec![55_000.0, 18_000.0],
        },
        SyntheticScanSpec {
            ms_level: 1,
            rt_min: 4.5,
            polarity: Polarity::Positive,
            precursor_mz: None,
            mz: chl_env_z2.isotope_envelope.iter().map(|p| p.mz).collect(),
            intensities: chl_env_z2
                .isotope_envelope
                .iter()
                .map(|p| p.relative_intensity * 1200.0)
                .collect(),
        },
        SyntheticScanSpec {
            ms_level: 2,
            rt_min: 4.52,
            polarity: Polarity::Positive,
            precursor_mz: Some(chl_env_z2.exact_mz),
            mz: vec![chl_z2_frag_mz],
            intensities: vec![42_000.0],
        },
    ];

    let run = build_synthetic_mzml("pt_and_cl_z2_run", &scans);
    let config = AdductScreenConfig {
        charge_states: vec![EsiChargeState::Protonated(1), EsiChargeState::Protonated(2)],
        polarity: Polarity::Positive,
        ..AdductScreenConfig::default()
    };

    let report = screen_mzml_for_adducts(&run, &[dg_pt, dg_chl], &config).unwrap();
    assert_eq!(report.tier1_confirmed_count, 2);

    let pt_hit = report
        .hits
        .iter()
        .find(|h| h.adduct_id == "dG_N7+cisplatin")
        .unwrap();
    assert_eq!(pt_hit.adduct_formula_hill, "C10H17N7O4Pt");
    assert_eq!(pt_hit.charge_state, EsiChargeState::Protonated(1));
    assert!((pt_hit.theoretical_mz - 495.106_270).abs() < 5e-4);
    assert!(pt_hit.isotope_cosine > 0.999);
    assert!(pt_hit.matched_isotope_peaks >= 5);
    assert!(pt_hit.hrms_report.passed);
    assert_eq!(pt_hit.hrms_report.monoisotopic_error_ppm, Some(pt_hit.ms1_error_ppm));

    let chl_hit = report
        .hits
        .iter()
        .find(|h| h.adduct_id == "dG_N7+chlorambucil")
        .unwrap();
    assert_eq!(chl_hit.charge_state, EsiChargeState::Protonated(2));
    assert!(chl_hit.isotope_cosine > 0.999);
    assert!(chl_hit.matched_ms2_diagnostics.iter().any(|d| {
        d.kind == DiagnosticRuleKind::NeutralLoss
            && (d.observed_da_or_mz - DEOXYRIBOSE_NEUTRAL_LOSS_DA).abs() < 1e-4
    }));
}

#[test]
fn negative_mode_screening_respects_polarity_filtering() {
    let dg_acrolein =
        build_covalent_adduct(&AdductBuildRequest::new(NucleophileSite::DgN2, "Acrolein")).unwrap();
    let neg_env = dg_acrolein.envelope_for(EsiChargeState::Deprotonated).unwrap();

    let scans = vec![
        SyntheticScanSpec {
            ms_level: 1,
            rt_min: 3.0,
            polarity: Polarity::Negative,
            precursor_mz: None,
            mz: neg_env.isotope_envelope.iter().map(|p| p.mz).collect(),
            intensities: neg_env
                .isotope_envelope
                .iter()
                .map(|p| p.relative_intensity * 900.0)
                .collect(),
        },
        SyntheticScanSpec {
            ms_level: 2,
            rt_min: 3.02,
            polarity: Polarity::Negative,
            precursor_mz: Some(neg_env.exact_mz),
            mz: vec![neg_env.exact_mz - DEOXYRIBOSE_NEUTRAL_LOSS_DA],
            intensities: vec![30_000.0],
        },
    ];
    let run = build_synthetic_mzml("neg_mode_run", &scans);

    // Screening with Positive polarity must NOT falsely hit the Negative scan.
    let pos_cfg = AdductScreenConfig {
        charge_states: vec![EsiChargeState::Protonated(1), EsiChargeState::Deprotonated],
        polarity: Polarity::Positive,
        ..AdductScreenConfig::default()
    };
    let pos_report = screen_mzml_for_adducts(&run, std::slice::from_ref(&dg_acrolein), &pos_cfg).unwrap();
    assert!(pos_report.hits.is_empty());

    // Screening with Negative polarity confirms [M-H]- as Tier1Confirmed.
    let neg_cfg = AdductScreenConfig {
        charge_states: vec![EsiChargeState::Deprotonated],
        polarity: Polarity::Negative,
        ..AdductScreenConfig::default()
    };
    let neg_report = screen_mzml_for_adducts(&run, &[dg_acrolein], &neg_cfg).unwrap();
    assert_eq!(neg_report.tier1_confirmed_count, 1);
    assert_eq!(neg_report.hits[0].charge_state, EsiChargeState::Deprotonated);
}

// ============================================================================
// 5. Adversarial & Boundary Guard Tests
// ============================================================================

#[test]
fn adversarial_formula_subtraction_and_malformed_inputs_fail_cleanly() {
    let h2o = parse_formula("H2O").unwrap();
    let ch4 = parse_formula("CH4").unwrap();
    let err = h2o.checked_sub(&ch4).unwrap_err();
    assert!(matches!(err, AdductomeError::NegativeAtomCount { .. }));

    // Impossible mechanism loss: trying to subtract HCl from dG + Acrolein (contains zero Cl!).
    let impossible = AdductBuildRequest::new(NucleophileSite::DgN2, "Acrolein")
        .with_mechanism(AdductMechanism::Sn2Alkylation {
            leaving_group: "HCl".to_string(),
        });
    assert!(matches!(
        build_covalent_adduct(&impossible).unwrap_err(),
        AdductomeError::NegativeAtomCount { ref element, available: 0, required: 1 } if element == "Cl"
    ));

    // Deprotonating a hydrogen-free formula must fail cleanly.
    let ccl4 = parse_formula("CCl4").unwrap();
    assert!(matches!(
        simulate_isotope_envelope(&ccl4, EsiChargeState::Deprotonated, 4).unwrap_err(),
        AdductomeError::NegativeAtomCount { ref element, .. } if element == "H"
    ));

    // Malformed formula strings.
    for bad in [
        "",
        "   ",
        "C0H4",
        "C-1H4",
        "Xx2O",
        "C6(OH",
        "C6OH)",
        "C6()2",
        "[13C",
        "[99Z]2",
        "2C",
        "(((((((((C)))))))))", // depth > 8
    ] {
        assert!(
            parse_formula(bad).is_err(),
            "expected malformed formula '{bad}' to be rejected"
        );
    }

    // Length bound and atom-count explosion DoS guard.
    let too_long = "C".repeat(MAX_FORMULA_LEN + 1);
    assert!(matches!(
        parse_formula(&too_long).unwrap_err(),
        AdductomeError::InvalidFormula(_)
    ));
    assert!(matches!(
        parse_formula("(C1000)1000").unwrap_err(),
        AdductomeError::AtomCountOverflow(_)
    ));

    // Isotope offset and stoichiometry bounds.
    let gsh = nucleophile_preset(NucleophileSite::Glutathione).formula;
    assert!(matches!(
        simulate_isotope_envelope(&gsh, EsiChargeState::Neutral, MAX_ISOTOPE_OFFSET + 1)
            .unwrap_err(),
        AdductomeError::InvalidParameter(_)
    ));
    assert!(matches!(
        build_covalent_adduct(
            &AdductBuildRequest::new(NucleophileSite::CysSh, "Acrolein").with_stoichiometry(0)
        )
        .unwrap_err(),
        AdductomeError::InvalidParameter(_)
    ));
    assert!(matches!(
        build_covalent_adduct(
            &AdductBuildRequest::new(NucleophileSite::CysSh, "Acrolein").with_stoichiometry(7)
        )
        .unwrap_err(),
        AdductomeError::InvalidParameter(_)
    ));
}

#[test]
fn adversarial_screener_rejects_nonfinite_tolerances_candidate_overflow_and_handles_empty_run() {
    let empty_run = MzmlRun {
        run_id: "empty_run".to_string(),
        start_time_stamp: None,
        spectra: Vec::new(),
        chromatograms: Vec::new(),
        tic: ChromatogramTrace::from_points("TIC", ChromatogramKind::Tic, vec![], vec![], None),
        bpc: ChromatogramTrace::from_points("BPC", ChromatogramKind::Bpc, vec![], vec![], None),
        tic_synthesized: true,
        bpc_synthesized: true,
        sha256: "0".repeat(64),
    };

    let adduct =
        build_covalent_adduct(&AdductBuildRequest::new(NucleophileSite::DgN2, "Acrolein")).unwrap();

    // Empty .mzML run must succeed cleanly with zero hits.
    let empty_report =
        screen_mzml_for_adducts(&empty_run, std::slice::from_ref(&adduct), &AdductScreenConfig::default())
            .unwrap();
    assert_eq!(empty_report.ms1_scan_count, 0);
    assert_eq!(empty_report.ms2_scan_count, 0);
    assert!(empty_report.hits.is_empty());

    // Candidate cap: exactly 256 passes; 257 fails with TooManyCandidates.
    let at_cap = vec![adduct.clone(); MAX_SCREEN_CANDIDATES];
    assert!(screen_mzml_for_adducts(&empty_run, &at_cap, &AdductScreenConfig::default()).is_ok());

    let over_cap = vec![adduct.clone(); MAX_SCREEN_CANDIDATES + 1];
    assert!(matches!(
        screen_mzml_for_adducts(&empty_run, &over_cap, &AdductScreenConfig::default()).unwrap_err(),
        AdductomeError::TooManyCandidates {
            actual: 257,
            max: 256
        }
    ));

    // Non-finite and out-of-range configuration fields must all be rejected cleanly.
    let bad_configs = [
        AdductScreenConfig { ms1_ppm_tol: f64::NAN, ..AdductScreenConfig::default() },
        AdductScreenConfig { ms1_ppm_tol: f64::INFINITY, ..AdductScreenConfig::default() },
        AdductScreenConfig { ms1_ppm_tol: -1.0, ..AdductScreenConfig::default() },
        AdductScreenConfig { ms2_ppm_tol: f64::NAN, ..AdductScreenConfig::default() },
        AdductScreenConfig { precursor_isolation_da: f64::NEG_INFINITY, ..AdductScreenConfig::default() },
        AdductScreenConfig { rt_window_min: 0.0, ..AdductScreenConfig::default() },
        AdductScreenConfig { min_ms1_intensity: -10.0, ..AdductScreenConfig::default() },
        AdductScreenConfig { min_isotope_cosine: 1.5, ..AdductScreenConfig::default() },
        AdductScreenConfig { charge_states: Vec::new(), ..AdductScreenConfig::default() },
        AdductScreenConfig { charge_states: vec![EsiChargeState::Neutral], ..AdductScreenConfig::default() },
        AdductScreenConfig { charge_states: vec![EsiChargeState::Protonated(0)], ..AdductScreenConfig::default() },
        AdductScreenConfig { charge_states: vec![EsiChargeState::Protonated(7)], ..AdductScreenConfig::default() },
    ];
    for cfg in &bad_configs {
        assert!(
            matches!(
                screen_mzml_for_adducts(&empty_run, std::slice::from_ref(&adduct), cfg)
                    .unwrap_err(),
                AdductomeError::InvalidParameter(_)
            ),
            "expected invalid config {cfg:?} to be rejected"
        );
    }

    // Spectrum poisoned with NaN/Inf values must never panic or leak non-finite outputs.
    let poisoned_run = MzmlRun {
        spectra: vec![
            MsSpectrum {
                id: "scan=1".to_string(),
                index: 0,
                ms_level: 1,
                retention_time_min: 1.0,
                polarity: Polarity::Positive,
                representation: SpectrumRepresentation::Centroid,
                tic: f64::NAN,
                base_peak_mz: None,
                base_peak_intensity: None,
                precursor_mz: None,
                mz: vec![f64::NAN, 324.130_245, f64::INFINITY],
                intensities: vec![1e5, 5e4, f64::NAN],
            },
            MsSpectrum {
                id: "scan=2".to_string(),
                index: 1,
                ms_level: 2,
                retention_time_min: 1.05,
                polarity: Polarity::Positive,
                representation: SpectrumRepresentation::Centroid,
                tic: 1000.0,
                base_peak_mz: None,
                base_peak_intensity: None,
                precursor_mz: Some(f64::NAN),
                mz: vec![f64::NAN, 208.082_901],
                intensities: vec![1000.0, f64::INFINITY],
            },
        ],
        ..empty_run
    };
    let report = screen_mzml_for_adducts(
        &poisoned_run,
        &[adduct],
        &AdductScreenConfig {
            charge_states: vec![EsiChargeState::Protonated(1)],
            ..AdductScreenConfig::default()
        },
    )
    .unwrap();
    for h in &report.hits {
        assert!(h.composite_score.is_finite());
        assert!(h.ms1_error_ppm.is_finite());
        assert!(h.isotope_cosine.is_finite());
        assert!(h.eic_area.is_finite());
    }
}

// ============================================================================
// 6. V11-RED-04 Adversarial & Regression Tests (All P0, P1, and P2 Fixes)
// ============================================================================

#[test]
fn red04_p0_2_isotope_envelope_shifted_window_se10_se11_b65_b100_and_b32768_bounds() {
    // Se10 (mono_k = 60, max_offset = 8): must preserve M+0 AND M+4..M+8 (previously truncated at k=63).
    let se10 = parse_formula("Se10").unwrap();
    let se10_env = simulate_isotope_envelope(&se10, EsiChargeState::Neutral, 8).unwrap();
    let se10_m0 = se10_env
        .iter()
        .find(|p| p.nominal_offset == 0)
        .expect("Se10 must retain M+0");
    assert!((se10_m0.mz - exact_monoisotopic_mass(&se10)).abs() < 0.05);
    assert!(
        se10_env.iter().any(|p| p.nominal_offset == 4),
        "Se10 must retain M+4 above bin 63"
    );
    assert!(
        se10_env.iter().any(|p| p.nominal_offset == 6),
        "Se10 must retain M+6 above bin 63"
    );

    // Se11 (mono_k = 66, max_offset = 8): previously dropped M+0 completely!
    let se11 = parse_formula("Se11").unwrap();
    let se11_env = simulate_isotope_envelope(&se11, EsiChargeState::Neutral, 8).unwrap();
    assert!(
        se11_env.iter().any(|p| p.nominal_offset == 0),
        "Se11 must retain nominal_offset == 0"
    );
    let se11_base = se11_env
        .iter()
        .max_by(|a, b| a.relative_intensity.total_cmp(&b.relative_intensity))
        .unwrap();
    assert!((se11_base.relative_intensity - 100.0).abs() < 1e-9);
    assert!(
        (-14..=-8).contains(&se11_base.nominal_offset),
        "Se11 true base peak should lie around M-10, got {}",
        se11_base.nominal_offset
    );

    // B65 (mono_k = 65): true binomial base peak is at k=52 (nominal_offset = -13), NOT k=63!
    let b65 = parse_formula("B65").unwrap();
    let b65_env = simulate_isotope_envelope(&b65, EsiChargeState::Neutral, 8).unwrap();
    let b65_base = b65_env
        .iter()
        .max_by(|a, b| a.relative_intensity.total_cmp(&b.relative_intensity))
        .unwrap();
    assert_eq!(b65_base.nominal_offset, -13);
    assert!((b65_base.relative_intensity - 100.0).abs() < 1e-9);
    let b65_m0 = b65_env
        .iter()
        .find(|p| p.nominal_offset == 0)
        .expect("B65 must include M+0");
    assert!((b65_m0.mz - exact_monoisotopic_mass(&b65)).abs() < 1e-6);

    // B100 (mono_k = 100): true binomial base peak is at k=80 (nominal_offset = -20),
    // and total captured probability must be ~1.0 (not 5.5e-5!).
    let b100 = parse_formula("B100").unwrap();
    let b100_env = simulate_isotope_envelope(&b100, EsiChargeState::Neutral, 8).unwrap();
    let b100_base = b100_env
        .iter()
        .max_by(|a, b| a.relative_intensity.total_cmp(&b.relative_intensity))
        .unwrap();
    assert_eq!(b100_base.nominal_offset, -20);
    assert!((b100_base.relative_intensity - 100.0).abs() < 1e-9);
    let total_prob: f64 = b100_env.iter().map(|p| p.probability).sum();
    assert!(
        total_prob > 0.99,
        "B100 captured probability should be > 0.99, got {total_prob}"
    );
    let b100_m0 = b100_env
        .iter()
        .find(|p| p.nominal_offset == 0)
        .expect("B100 must include M+0");
    assert!((b100_m0.mz - exact_monoisotopic_mass(&b100)).abs() < 1e-6);

    // B32768 (mono_k = 32_768 > i16::MAX): must fail cleanly with InvalidParameter, NEVER wrap i16!
    let b32768 = parse_formula("B32768").unwrap();
    assert!(matches!(
        simulate_isotope_envelope(&b32768, EsiChargeState::Neutral, 8).unwrap_err(),
        AdductomeError::InvalidParameter(_)
    ));

    // Extremely broad distribution exceeding MAX_CONVOLUTION_WINDOW (256) fails cleanly.
    let b2000 = parse_formula("B2000").unwrap();
    assert!(matches!(
        simulate_isotope_envelope(&b2000, EsiChargeState::Neutral, 8).unwrap_err(),
        AdductomeError::InvalidParameter(_)
    ));
}

#[test]
fn red04_p0_3_selenium_without_74se_and_hrms_report_threshold_consistency() {
    // Selenocysteine (C3H7NO2Se) + 4-HNE (C9H16O2) = C12H23NO4Se.
    let sec_nuc = CustomNucleophile {
        name: "Selenocysteine (Sec-SeH)".to_string(),
        formula: parse_formula("C3H7NO2Se").unwrap(),
        smiles: Some("N[C@@H](C[SeH])C(=O)O".to_string()),
        class: NucleophileClass::ProteinPeptide,
        diagnostic_neutral_losses_da: Vec::new(),
        diagnostic_product_ions_mz: Vec::new(),
    };
    let sec_hne = build_covalent_adduct(&AdductBuildRequest::new(
        NucleophileInput::Custom(sec_nuc),
        "4-hne",
    ))
    .unwrap();
    assert_eq!(sec_hne.adduct_formula_hill, "C12H23NO4Se");

    let env = sec_hne.envelope_for(EsiChargeState::Protonated(1)).unwrap();
    // Confirm 74Se (nominal_offset == -6) is envelope[0] and >= 1% relative intensity.
    assert_eq!(env.isotope_envelope[0].nominal_offset, -6);
    assert!(env.isotope_envelope[0].relative_intensity > 1.0);

    // Omit sub-noise 74Se peak (nominal_offset == -6), keeping 76Se, 77Se, 78Se, 80Se, 82Se, 80Se+13C.
    let mut obs_mz = Vec::new();
    let mut obs_int = Vec::new();
    for p in &env.isotope_envelope {
        if p.nominal_offset == -6 {
            continue;
        }
        obs_mz.push(p.mz);
        obs_int.push(p.relative_intensity * 1000.0);
    }

    let immonium_mz = env.exact_mz - 46.005_479;
    let scans = vec![
        SyntheticScanSpec {
            ms_level: 1,
            rt_min: 3.0,
            polarity: Polarity::Positive,
            precursor_mz: None,
            mz: obs_mz,
            intensities: obs_int,
        },
        SyntheticScanSpec {
            ms_level: 2,
            rt_min: 3.02,
            polarity: Polarity::Positive,
            precursor_mz: Some(env.exact_mz),
            mz: vec![immonium_mz],
            intensities: vec![45_000.0],
        },
    ];
    let run = build_synthetic_mzml("sec_hne_no_74se", &scans);
    let cfg = AdductScreenConfig {
        charge_states: vec![EsiChargeState::Protonated(1)],
        polarity: Polarity::Positive,
        min_isotope_cosine: 0.90,
        ..AdductScreenConfig::default()
    };
    let report = screen_mzml_for_adducts(&run, &[sec_hne], &cfg).unwrap();
    assert_eq!(report.tier1_confirmed_count, 1);
    let hit = &report.hits[0];
    assert_eq!(hit.confidence_tier, AdductConfidenceTier::Tier1Confirmed);
    assert!(hit.isotope_cosine > 0.999);
    assert!(hit.hrms_report.passed);
    assert_eq!(hit.hrms_report.monoisotopic_error_ppm, Some(hit.ms1_error_ppm));
    assert!(hit.ms1_error_ppm.abs() < 0.01);

    // Cisplatin dG-N7 adduct omitting sub-3% 192Pt (envelope[0]) must also confirm as Tier1Confirmed.
    let dg_pt = build_covalent_adduct(&AdductBuildRequest::new(
        NucleophileSite::DgN7,
        "cisplatin",
    ))
    .unwrap();
    let pt_env = dg_pt.envelope_for(EsiChargeState::Protonated(1)).unwrap();
    assert_eq!(pt_env.isotope_envelope[0].nominal_offset, -3);
    let pt_no_192_mz: Vec<f64> = pt_env
        .isotope_envelope
        .iter()
        .filter(|p| p.nominal_offset != -3)
        .map(|p| p.mz)
        .collect();
    let pt_no_192_int: Vec<f64> = pt_env
        .isotope_envelope
        .iter()
        .filter(|p| p.nominal_offset != -3)
        .map(|p| p.relative_intensity * 1000.0)
        .collect();
    let pt_run = build_synthetic_mzml(
        "pt_no_192pt",
        &[
            SyntheticScanSpec {
                ms_level: 1,
                rt_min: 2.5,
                polarity: Polarity::Positive,
                precursor_mz: None,
                mz: pt_no_192_mz,
                intensities: pt_no_192_int,
            },
            SyntheticScanSpec {
                ms_level: 2,
                rt_min: 2.52,
                polarity: Polarity::Positive,
                precursor_mz: Some(pt_env.exact_mz),
                mz: vec![pt_env.exact_mz - DEOXYRIBOSE_NEUTRAL_LOSS_DA],
                intensities: vec![60_000.0],
            },
        ],
    );
    let pt_rep = screen_mzml_for_adducts(&pt_run, &[dg_pt], &cfg).unwrap();
    assert_eq!(pt_rep.tier1_confirmed_count, 1);
    assert!(pt_rep.hits[0].hrms_report.passed);
    assert_eq!(
        pt_rep.hits[0].hrms_report.monoisotopic_error_ppm,
        Some(pt_rep.hits[0].ms1_error_ppm)
    );

    // Verify config.min_isotope_cosine != 0.90 stays 100% consistent with hit.hrms_report.passed!
    let dg_acrolein =
        build_covalent_adduct(&AdductBuildRequest::new(NucleophileSite::DgN2, "Acrolein")).unwrap();
    let dg_env = dg_acrolein.envelope_for(EsiChargeState::Protonated(1)).unwrap();
    // Perturb M+1 intensity so cosine lies cleanly between 0.85 and 0.90 (~0.875).
    let distorted_run = build_synthetic_mzml(
        "cosine_threshold_consistency",
        &[SyntheticScanSpec {
            ms_level: 1,
            rt_min: 2.0,
            polarity: Polarity::Positive,
            precursor_mz: None,
            mz: vec![dg_env.isotope_envelope[0].mz, dg_env.isotope_envelope[1].mz],
            intensities: vec![100_000.0, 75_000.0],
        }],
    );

    let cfg_85 = AdductScreenConfig {
        min_isotope_cosine: 0.85,
        charge_states: vec![EsiChargeState::Protonated(1)],
        polarity: Polarity::Positive,
        ..AdductScreenConfig::default()
    };
    let rep_85 = screen_mzml_for_adducts(&distorted_run, std::slice::from_ref(&dg_acrolein), &cfg_85)
        .unwrap();
    let hit_85 = &rep_85.hits[0];
    assert!(
        hit_85.isotope_cosine >= 0.85 && hit_85.isotope_cosine < 0.90,
        "expected test cosine in [0.85, 0.90), got {}",
        hit_85.isotope_cosine
    );
    assert_eq!(hit_85.confidence_tier, AdductConfidenceTier::Tier2Putative);
    assert!(
        hit_85.hrms_report.passed,
        "hrms_report.passed must match config.min_isotope_cosine (0.85)"
    );

    let cfg_90 = AdductScreenConfig {
        min_isotope_cosine: 0.90,
        ..cfg_85
    };
    let rep_90 = screen_mzml_for_adducts(&distorted_run, &[dg_acrolein], &cfg_90).unwrap();
    let hit_90 = &rep_90.hits[0];
    assert_eq!(hit_90.confidence_tier, AdductConfidenceTier::Tier3Ms1Only);
    assert!(!hit_90.hrms_report.passed);
}

#[test]
fn red04_p1_1_polarity_switching_run_preserves_exact_eic_area_and_blocks_opposite_polarity_peak() {
    let dg_acrolein =
        build_covalent_adduct(&AdductBuildRequest::new(NucleophileSite::DgN2, "Acrolein")).unwrap();
    let dg_env = dg_acrolein.envelope_for(EsiChargeState::Protonated(1)).unwrap();

    // Baseline positive-only run: Gaussian elution centered at rt = 3.40 min.
    let mut pos_only_scans = Vec::new();
    let mut switching_scans = Vec::new();
    for step in 0..25 {
        let rt = 2.0 + (step as f64) * 0.20;
        let g = (-0.5 * ((rt - 3.40) / 0.20).powi(2)).exp();
        let (mz, inten) = if g > 0.01 {
            (
                dg_env.isotope_envelope.iter().map(|p| p.mz).collect(),
                dg_env
                    .isotope_envelope
                    .iter()
                    .map(|p| 200_000.0 * g * (p.relative_intensity / 100.0))
                    .collect(),
            )
        } else {
            (vec![100.0], vec![10.0])
        };
        let pos_scan = SyntheticScanSpec {
            ms_level: 1,
            rt_min: rt,
            polarity: Polarity::Positive,
            precursor_mz: None,
            mz,
            intensities: inten,
        };
        pos_only_scans.push(pos_scan.clone());
        switching_scans.push(pos_scan);

        // Interleave Negative scans at dt = +0.05 min, plus a massive 1e6 Negative interference
        // peak at the exact positive m/z around rt = 6.0 min!
        let neg_is_interference = (rt - 6.0).abs() < 0.35;
        switching_scans.push(SyntheticScanSpec {
            ms_level: 1,
            rt_min: rt + 0.05,
            polarity: Polarity::Negative,
            precursor_mz: None,
            mz: if neg_is_interference {
                vec![dg_env.exact_mz]
            } else {
                vec![150.0]
            },
            intensities: if neg_is_interference {
                vec![1_000_000.0]
            } else {
                vec![50.0]
            },
        });
    }

    let cfg = AdductScreenConfig {
        charge_states: vec![EsiChargeState::Protonated(1)],
        polarity: Polarity::Unknown,
        ..AdductScreenConfig::default()
    };
    let pos_run = build_synthetic_mzml("pos_only_eic", &pos_only_scans);
    let sw_run = build_synthetic_mzml("pol_switching_eic", &switching_scans);

    let pos_rep =
        screen_mzml_for_adducts(&pos_run, std::slice::from_ref(&dg_acrolein), &cfg).unwrap();
    let sw_rep = screen_mzml_for_adducts(&sw_run, &[dg_acrolein], &cfg).unwrap();

    let pos_hit = &pos_rep.hits[0];
    let sw_hit = &sw_rep.hits[0];
    assert!(pos_hit.eic_area > 50_000.0);
    assert!(
        (sw_hit.eic_area - pos_hit.eic_area).abs() < 1e-6,
        "polarity-switching EIC area ({}) must match positive-only area ({})",
        sw_hit.eic_area,
        pos_hit.eic_area
    );
    assert!((sw_hit.apex_rt_min - 3.40).abs() < 0.05);
    assert!((sw_hit.apex_intensity - pos_hit.apex_intensity).abs() < 1e-6);
}

#[test]
fn red04_p1_2_sodiated_ms2_rules_stoichiometry_gt1_and_negative_rna_gsh_rules() {
    // 1. Sodiated [M+Na]+ MS2 diagnostic confirmation for dG_N2 + Acrolein.
    let dg_acrolein =
        build_covalent_adduct(&AdductBuildRequest::new(NucleophileSite::DgN2, "Acrolein")).unwrap();
    let na_env = dg_acrolein.envelope_for(EsiChargeState::Sodiated).unwrap();
    let mod_base_na_mz = na_env.exact_mz - DEOXYRIBOSE_NEUTRAL_LOSS_DA;
    let gua_na_mz = exact_monoisotopic_mass(&parse_formula("C5H5N5O").unwrap()) + SODIUM_ION_MASS_DA;

    let na_run = build_synthetic_mzml(
        "sodiated_dg_acrolein",
        &[
            SyntheticScanSpec {
                ms_level: 1,
                rt_min: 3.0,
                polarity: Polarity::Positive,
                precursor_mz: None,
                mz: na_env.isotope_envelope.iter().map(|p| p.mz).collect(),
                intensities: na_env
                    .isotope_envelope
                    .iter()
                    .map(|p| p.relative_intensity * 1000.0)
                    .collect(),
            },
            SyntheticScanSpec {
                ms_level: 2,
                rt_min: 3.02,
                polarity: Polarity::Positive,
                precursor_mz: Some(na_env.exact_mz),
                mz: vec![gua_na_mz, mod_base_na_mz],
                intensities: vec![25_000.0, 95_000.0],
            },
        ],
    );
    let na_cfg = AdductScreenConfig {
        charge_states: vec![EsiChargeState::Sodiated],
        polarity: Polarity::Positive,
        ..AdductScreenConfig::default()
    };
    let na_rep = screen_mzml_for_adducts(&na_run, &[dg_acrolein], &na_cfg).unwrap();
    assert_eq!(na_rep.tier1_confirmed_count, 1);
    let na_hit = &na_rep.hits[0];
    assert_eq!(na_hit.charge_state, EsiChargeState::Sodiated);
    // All 3 Sodiated rules match: -116.0473 CNL, [Base+Acrolein+Na]+, and [Base+Na]+!
    assert_eq!(na_hit.matched_ms2_diagnostics.len(), 3);
    assert!(
        na_hit.composite_score > 0.95,
        "full Sodiated MS2 match should achieve composite_score > 0.95, got {}",
        na_hit.composite_score
    );

    // 2. Stoichiometry > 1 electrophile reporter ion uses single-equivalent delta, NOT 2*delta.
    let bis_cys_acrolein = build_covalent_adduct(
        &AdductBuildRequest::new(NucleophileSite::CysSh, "Acrolein").with_stoichiometry(2),
    )
    .unwrap();
    let expected_single_acrolein_mh =
        exact_monoisotopic_mass(&parse_formula("C3H4O").unwrap()) + PROTON_MASS_DA;
    let elec_rule = bis_cys_acrolein
        .diagnostic_rules
        .iter()
        .find(|r| r.label.contains("Electrophile diagnostic ion"))
        .expect("electrophile diagnostic ion rule must be present");
    assert!(
        (elec_rule.target_da_or_mz - expected_single_acrolein_mh).abs() < 1e-5,
        "expected single-equivalent [Acrolein+H]+ = {expected_single_acrolein_mh:.6}, got {:.6}",
        elec_rule.target_da_or_mz
    );

    // 3. RNA nucleoside negative-mode [Base+E-H]- and GSH negative-mode [M-H-129]- rules.
    let rg_eo = build_covalent_adduct(&AdductBuildRequest::new(
        NucleophileSite::RgN7,
        "ethylene-oxide",
    ))
    .unwrap();
    assert!(
        rg_eo.diagnostic_rules.iter().any(|r| {
            r.kind == DiagnosticRuleKind::ProductIon
                && r.is_signature
                && r.applies_to(EsiChargeState::Deprotonated)
                && r.label.contains("[M-H - Rib]-")
        }),
        "RnaNucleoside must include negative-mode [Base+E-H]- signature rule"
    );

    let gsh_so = build_covalent_adduct(&AdductBuildRequest::new(
        NucleophileSite::Glutathione,
        "styrene-oxide",
    ))
    .unwrap();
    let gsh_neg_env = gsh_so.envelope_for(EsiChargeState::Deprotonated).unwrap();
    let gsh_y2_neg_mz = gsh_neg_env.exact_mz - GSH_PYROGLUTAMATE_NEUTRAL_LOSS_DA;
    assert!(
        gsh_so.diagnostic_rules.iter().any(|r| {
            r.kind == DiagnosticRuleKind::ProductIon
                && r.is_signature
                && r.applies_to(EsiChargeState::Deprotonated)
                && (r.target_da_or_mz - gsh_y2_neg_mz).abs() < 1e-5
        }),
        "Glutathione must include negative-mode [M-H - 129.0426]- signature rule"
    );

    // End-to-end negative-mode .mzML screening confirms GSH [M-H - 129]- as Tier1Confirmed.
    let gsh_neg_run = build_synthetic_mzml(
        "gsh_neg_mode_ms2",
        &[
            SyntheticScanSpec {
                ms_level: 1,
                rt_min: 4.0,
                polarity: Polarity::Negative,
                precursor_mz: None,
                mz: gsh_neg_env.isotope_envelope.iter().map(|p| p.mz).collect(),
                intensities: gsh_neg_env
                    .isotope_envelope
                    .iter()
                    .map(|p| p.relative_intensity * 1000.0)
                    .collect(),
            },
            SyntheticScanSpec {
                ms_level: 2,
                rt_min: 4.02,
                polarity: Polarity::Negative,
                precursor_mz: Some(gsh_neg_env.exact_mz),
                mz: vec![gsh_y2_neg_mz],
                intensities: vec![55_000.0],
            },
        ],
    );
    let neg_cfg = AdductScreenConfig {
        charge_states: vec![EsiChargeState::Deprotonated],
        polarity: Polarity::Negative,
        ..AdductScreenConfig::default()
    };
    let gsh_neg_rep = screen_mzml_for_adducts(&gsh_neg_run, &[gsh_so], &neg_cfg).unwrap();
    assert_eq!(gsh_neg_rep.tier1_confirmed_count, 1);
    assert!(gsh_neg_rep.hits[0].matched_ms2_diagnostics.len() >= 2);
}

#[test]
fn red04_p1_3_p1_4_lookup_serde_mechanism_ids_and_total_tie_breaking() {
    // P1-3: TS catalog IDs including "bhet_pet" all resolve cleanly in Rust.
    assert_eq!(lookup_electrophile("bhet_pet").unwrap().id, "bhet");
    for ts_nuc_id in [
        "cys_sh", "gsh", "lys_nh2", "his_n", "arg", "n_term", "tyr_oh", "ser_oh", "dg_n2",
        "dg_n7", "dg_o6", "da_n6", "dc_n4", "dt_o4", "rg_n7", "ra_n6", "rc_n4",
    ] {
        assert!(
            lookup_nucleophile(ts_nuc_id).is_some(),
            "missing TS nucleophile lookup for '{ts_nuc_id}'"
        );
    }
    for ts_elec_id in [
        "acrolein",
        "4_hne",
        "mda",
        "glyoxal",
        "methylglyoxal",
        "formaldehyde",
        "acetaldehyde",
        "styrene_oxide",
        "badge",
        "bpa_o_quinone",
        "bhet_pet",
        "terephthalic_acid",
        "mehp",
        "dbp",
        "caprolactam",
        "acrylamide",
        "vinyl_chloride_epoxide",
        "bpde",
        "nem",
        "iam",
        "4_vinylpyridine",
        "cisplatin",
        "chlorambucil",
    ] {
        assert!(
            lookup_electrophile(ts_elec_id).is_some(),
            "missing TS electrophile lookup for '{ts_elec_id}'"
        );
    }

    // P1-3: snake_case serde wire serialization + backwards-compatible PascalCase aliases.
    assert_eq!(
        serde_json::to_string(&AdductConfidenceTier::Tier1Confirmed).unwrap(),
        "\"tier1_confirmed\""
    );
    assert_eq!(
        serde_json::from_str::<AdductConfidenceTier>("\"Tier1Confirmed\"").unwrap(),
        AdductConfidenceTier::Tier1Confirmed
    );
    assert_eq!(
        serde_json::to_string(&DiagnosticRuleKind::NeutralLoss).unwrap(),
        "\"neutral_loss\""
    );
    assert_eq!(
        serde_json::to_string(&AdductPanelKind::MicroplasticPolymerAdditives).unwrap(),
        "\"microplastics_polymer\""
    );
    assert_eq!(
        serde_json::from_str::<AdductPanelKind>("\"MicroplasticPolymerAdditives\"").unwrap(),
        AdductPanelKind::MicroplasticPolymerAdditives
    );
    let aliased_cfg: AdductScreenConfig = serde_json::from_str(
        r#"{"ms1_tol_ppm":7.5,"ms2_tol_ppm":12.5,"precursor_isolation_da":1.0,"rt_window_min":0.5,"min_ms1_intensity":100.0,"min_ms2_intensity":0.0,"min_isotope_cosine":0.85,"charge_states":[{"Protonated":1}],"polarity":"Positive"}"#,
    )
    .unwrap();
    assert!((aliased_cfg.ms1_ppm_tol - 7.5).abs() < 1e-9);
    assert!((aliased_cfg.ms2_ppm_tol - 12.5).abs() < 1e-9);

    // P1-4: Mechanism-differentiated IDs and names for Lys + 4-HNE (Michael vs Schiff base).
    let lys_hne_michael =
        build_covalent_adduct(&AdductBuildRequest::new(NucleophileSite::LysNh2, "4-hne")).unwrap();
    let lys_hne_schiff = build_covalent_adduct(
        &AdductBuildRequest::new(NucleophileSite::LysNh2, "4-hne")
            .with_mechanism(AdductMechanism::SchiffBaseImine),
    )
    .unwrap();
    assert_eq!(lys_hne_michael.adduct_formula_hill, "C15H30N2O4");
    assert_eq!(lys_hne_schiff.adduct_formula_hill, "C15H28N2O3");
    assert_ne!(lys_hne_michael.id, lys_hne_schiff.id);
    assert_ne!(lys_hne_michael.name, lys_hne_schiff.name);
    assert!(lys_hne_schiff.id.ends_with("__schiff_base"));

    // P1-4: Candidate slice order invariance for tied candidates with identical name/score/ppm.
    let mut tied_a = lys_hne_michael.clone();
    let mut tied_b = lys_hne_michael.clone();
    tied_a.id = "tied_candidate_a".to_string();
    tied_b.id = "tied_candidate_b".to_string();
    let tied_env = tied_a.envelope_for(EsiChargeState::Protonated(1)).unwrap();
    let tied_run = build_synthetic_mzml(
        "candidate_order_invariance",
        &[SyntheticScanSpec {
            ms_level: 1,
            rt_min: 2.5,
            polarity: Polarity::Positive,
            precursor_mz: None,
            mz: tied_env.isotope_envelope.iter().map(|p| p.mz).collect(),
            intensities: tied_env
                .isotope_envelope
                .iter()
                .map(|p| p.relative_intensity * 1000.0)
                .collect(),
        }],
    );
    let tied_cfg = AdductScreenConfig {
        charge_states: vec![EsiChargeState::Protonated(1)],
        polarity: Polarity::Positive,
        ..AdductScreenConfig::default()
    };
    let rep_ab =
        screen_mzml_for_adducts(&tied_run, &[tied_a.clone(), tied_b.clone()], &tied_cfg).unwrap();
    let rep_ba = screen_mzml_for_adducts(&tied_run, &[tied_b, tied_a], &tied_cfg).unwrap();
    assert_eq!(rep_ab.hits.len(), 2);
    assert_eq!(rep_ab.hits, rep_ba.hits);
    assert_eq!(rep_ab.hits[0].adduct_id, "tied_candidate_a");
    assert_eq!(rep_ab.hits[1].adduct_id, "tied_candidate_b");

    // P1-4: Symmetric MS2 tie-breaking deterministically picks lower scan_index.
    let dg_acrolein =
        build_covalent_adduct(&AdductBuildRequest::new(NucleophileSite::DgN2, "Acrolein")).unwrap();
    let env = dg_acrolein.envelope_for(EsiChargeState::Protonated(1)).unwrap();
    let frag_mz = env.exact_mz - DEOXYRIBOSE_NEUTRAL_LOSS_DA;
    let sym_run = build_synthetic_mzml(
        "symmetric_ms2_tie",
        &[
            SyntheticScanSpec {
                ms_level: 2,
                rt_min: 3.10,
                polarity: Polarity::Positive,
                precursor_mz: Some(env.exact_mz),
                mz: vec![frag_mz],
                intensities: vec![50_000.0],
            },
            SyntheticScanSpec {
                ms_level: 1,
                rt_min: 3.00,
                polarity: Polarity::Positive,
                precursor_mz: None,
                mz: env.isotope_envelope.iter().map(|p| p.mz).collect(),
                intensities: env
                    .isotope_envelope
                    .iter()
                    .map(|p| p.relative_intensity * 1000.0)
                    .collect(),
            },
            SyntheticScanSpec {
                ms_level: 2,
                rt_min: 2.90,
                polarity: Polarity::Positive,
                precursor_mz: Some(env.exact_mz),
                mz: vec![frag_mz],
                intensities: vec![50_000.0],
            },
        ],
    );
    let sym_cfg = AdductScreenConfig {
        charge_states: vec![EsiChargeState::Protonated(1)],
        polarity: Polarity::Positive,
        ..AdductScreenConfig::default()
    };
    let sym_rep = screen_mzml_for_adducts(&sym_run, &[dg_acrolein], &sym_cfg).unwrap();
    let hit = &sym_rep.hits[0];
    assert_eq!(hit.ms2_scans_evaluated, 2);
    // Both MS2 scans are 0.10 min from apex 3.00 with identical intensity & error -> scan_index 0 wins.
    assert_eq!(hit.matched_ms2_diagnostics[0].scan_index, 0);
}

#[test]
fn red04_p1_5_all_44_builtin_presets_have_syntactically_valid_smiles() {
    let nucs = builtin_nucleophiles();
    let elecs = builtin_electrophiles();
    assert_eq!(nucs.len() + elecs.len(), 44);

    let validate_smiles = |id: &str, smi: &str| {
        assert!(!smi.is_empty(), "preset {id} has empty SMILES");
        assert!(
            !smi.chars().any(char::is_whitespace),
            "preset {id} SMILES contains whitespace: {smi}"
        );
        let mut paren_depth: i32 = 0;
        let mut in_bracket = false;
        let mut ring_counts = [0usize; 10];
        let bytes = smi.as_bytes();
        let mut i = 0;
        while i < bytes.len() {
            let b = bytes[i];
            if in_bracket {
                if b == b']' {
                    in_bracket = false;
                }
                i += 1;
                continue;
            }
            match b {
                b'(' => paren_depth += 1,
                b')' => {
                    paren_depth -= 1;
                    assert!(paren_depth >= 0, "preset {id} unmatched ')' in {smi}");
                }
                b'[' => in_bracket = true,
                b']' => panic!("preset {id} unmatched ']' in {smi}"),
                b'0'..=b'9' => ring_counts[(b - b'0') as usize] += 1,
                _ => {}
            }
            i += 1;
        }
        assert_eq!(paren_depth, 0, "preset {id} unclosed '(' in {smi}");
        assert!(!in_bracket, "preset {id} unclosed '[' in {smi}");
        for (digit, &cnt) in ring_counts.iter().enumerate() {
            assert_eq!(
                cnt % 2,
                0,
                "preset {id} has unclosed ring digit {digit} (count {cnt}) in {smi}"
            );
        }
    };

    for n in &nucs {
        let smi = n
            .smiles
            .as_deref()
            .unwrap_or_else(|| panic!("nucleophile {} missing SMILES", n.id));
        validate_smiles(&n.id, smi);
    }
    for e in &elecs {
        let smi = e
            .smiles
            .as_deref()
            .unwrap_or_else(|| panic!("electrophile {} missing SMILES", e.id));
        validate_smiles(&e.id, smi);
    }

    // Specific P1-5 checks: BPDE valid ring closures & BPA-o-quinone Kekule ortho-quinone.
    let bpde = lookup_electrophile("bpde").unwrap();
    assert_eq!(
        bpde.smiles.as_deref(),
        Some("O[C@@H]1[C@H](O)[C@H]2O[C@H]2c2c1cc1ccc3cccc4ccc2c1c34")
    );
    let bpa_q = lookup_electrophile("bpa-o-quinone").unwrap();
    assert_eq!(
        bpa_q.smiles.as_deref(),
        Some("CC(C)(c1ccc(O)cc1)C1=CC(=O)C(=O)C=C1")
    );
}

#[test]
fn red04_p2_1_p2_2_p2_3_p2_4_constants_ppm_sign_tier1_signature_ms3_and_panels() {
    // P2-1: exact Na+ = 23Na - e-, Pt includes 192Pt with IUPAC mean mass, Se CIAAW 2013 mean.
    let expected_na_ion = Element::Na.monoisotopic_mass() - ELECTRON_MASS_DA;
    assert!((SODIUM_ION_MASS_DA - expected_na_ion).abs() < 1e-9);

    let pt_env =
        simulate_isotope_envelope(&parse_formula("Pt").unwrap(), EsiChargeState::Neutral, 8)
            .unwrap();
    let pt_mean: f64 = pt_env.iter().map(|p| p.mz * p.probability).sum();
    assert!(
        (pt_mean - Element::Pt.average_atomic_weight()).abs() < 0.002,
        "Pt isotopic mean {pt_mean:.5} should match IUPAC 195.084"
    );
    let se_env =
        simulate_isotope_envelope(&parse_formula("Se").unwrap(), EsiChargeState::Neutral, 8)
            .unwrap();
    let se_mean: f64 = se_env.iter().map(|p| p.mz * p.probability).sum();
    assert!(
        (se_mean - Element::Se.average_atomic_weight()).abs() < 0.001,
        "Se isotopic mean {se_mean:.5} should match IUPAC 78.971"
    );

    // P2-2: NeutralLoss and ProductIon report identical error_ppm sign on a +2.5 ppm fragment shift.
    let dg_acrolein =
        build_covalent_adduct(&AdductBuildRequest::new(NucleophileSite::DgN2, "Acrolein")).unwrap();
    let env = dg_acrolein.envelope_for(EsiChargeState::Protonated(1)).unwrap();
    let exact_aglycone = env.exact_mz - DEOXYRIBOSE_NEUTRAL_LOSS_DA;
    let shifted_frag = exact_aglycone * (1.0 + 2.5e-6);
    let sign_run = build_synthetic_mzml(
        "ms2_ppm_sign",
        &[
            SyntheticScanSpec {
                ms_level: 1,
                rt_min: 3.0,
                polarity: Polarity::Positive,
                precursor_mz: None,
                mz: env.isotope_envelope.iter().map(|p| p.mz).collect(),
                intensities: env
                    .isotope_envelope
                    .iter()
                    .map(|p| p.relative_intensity * 1000.0)
                    .collect(),
            },
            SyntheticScanSpec {
                ms_level: 2,
                rt_min: 3.02,
                polarity: Polarity::Positive,
                precursor_mz: Some(env.exact_mz),
                mz: vec![shifted_frag],
                intensities: vec![80_000.0],
            },
        ],
    );
    let pos_cfg = AdductScreenConfig {
        charge_states: vec![EsiChargeState::Protonated(1)],
        polarity: Polarity::Positive,
        ..AdductScreenConfig::default()
    };
    let sign_rep =
        screen_mzml_for_adducts(&sign_run, std::slice::from_ref(&dg_acrolein), &pos_cfg).unwrap();
    let nl_match = sign_rep.hits[0]
        .matched_ms2_diagnostics
        .iter()
        .find(|m| m.kind == DiagnosticRuleKind::NeutralLoss)
        .unwrap();
    let pi_match = sign_rep.hits[0]
        .matched_ms2_diagnostics
        .iter()
        .find(|m| m.kind == DiagnosticRuleKind::ProductIon)
        .unwrap();
    assert!(
        (nl_match.error_ppm - 2.5).abs() < 0.05 && (pi_match.error_ppm - 2.5).abs() < 0.05,
        "NeutralLoss ({:.3} ppm) and ProductIon ({:.3} ppm) must share identical +2.5 ppm sign",
        nl_match.error_ppm,
        pi_match.error_ppm
    );

    // P2-3a: Non-signature background [Gua+H]+ alone must NOT promote a hit to Tier1Confirmed.
    let bg_only_run = build_synthetic_mzml(
        "non_sig_ms2_only",
        &[
            SyntheticScanSpec {
                ms_level: 1,
                rt_min: 3.0,
                polarity: Polarity::Positive,
                precursor_mz: None,
                mz: env.isotope_envelope.iter().map(|p| p.mz).collect(),
                intensities: env
                    .isotope_envelope
                    .iter()
                    .map(|p| p.relative_intensity * 1000.0)
                    .collect(),
            },
            SyntheticScanSpec {
                ms_level: 2,
                rt_min: 3.02,
                polarity: Polarity::Positive,
                precursor_mz: Some(env.exact_mz),
                mz: vec![GUA_PROTONATED_MZ],
                intensities: vec![50_000.0],
            },
        ],
    );
    let bg_rep =
        screen_mzml_for_adducts(&bg_only_run, std::slice::from_ref(&dg_acrolein), &pos_cfg)
            .unwrap();
    assert_eq!(bg_rep.tier1_confirmed_count, 0);
    assert_eq!(bg_rep.tier2_putative_count, 1);
    assert_eq!(bg_rep.hits[0].confidence_tier, AdductConfidenceTier::Tier2Putative);
    assert_eq!(bg_rep.hits[0].matched_ms2_diagnostics.len(), 1);
    assert!(!bg_rep.hits[0].matched_ms2_diagnostics[0].is_signature);

    // P2-3b: MS3 scan (ms_level == 3) must NOT be counted or matched as MS2!
    let ms3_run = build_synthetic_mzml(
        "ms3_ignored",
        &[
            SyntheticScanSpec {
                ms_level: 1,
                rt_min: 3.0,
                polarity: Polarity::Positive,
                precursor_mz: None,
                mz: env.isotope_envelope.iter().map(|p| p.mz).collect(),
                intensities: env
                    .isotope_envelope
                    .iter()
                    .map(|p| p.relative_intensity * 1000.0)
                    .collect(),
            },
            SyntheticScanSpec {
                ms_level: 3,
                rt_min: 3.02,
                polarity: Polarity::Positive,
                precursor_mz: Some(env.exact_mz),
                mz: vec![exact_aglycone],
                intensities: vec![90_000.0],
            },
        ],
    );
    let ms3_rep = screen_mzml_for_adducts(&ms3_run, &[dg_acrolein], &pos_cfg).unwrap();
    assert_eq!(ms3_rep.ms2_scan_count, 0);
    assert_eq!(ms3_rep.hits[0].ms2_scans_evaluated, 0);
    assert_eq!(ms3_rep.hits[0].confidence_tier, AdductConfidenceTier::Tier2Putative);

    // P2-4: Curated DNA and Oxidative panels have biologically accurate CEdG & M1dG, no dG_O6+methylglyoxal.
    let dna_panel = build_adduct_panel(AdductPanelKind::DnaAdductome).unwrap();
    assert!(!dna_panel.iter().any(|s| s.id.starts_with("dG_O6+methylglyoxal")));
    let dna_cedg = dna_panel
        .iter()
        .find(|s| s.id.starts_with("dG_N2+methylglyoxal"))
        .expect("DnaAdductome must include CEdG (dG_N2 + methylglyoxal)");
    assert_eq!(dna_cedg.adduct_formula_hill, "C13H17N5O6");
    let dna_m1dg = dna_panel
        .iter()
        .find(|s| s.id.starts_with("dG_N2+mda"))
        .expect("DnaAdductome must include M1dG (dG_N2 + mda - 2 H2O)");
    assert_eq!(dna_m1dg.adduct_formula_hill, "C13H13N5O4");
    assert!((dna_m1dg.delta_mass_da - 36.0).abs() < 1e-6);

    let ox_panel = build_adduct_panel(AdductPanelKind::OxidativeLipidStress).unwrap();
    let ox_m1dg = ox_panel
        .iter()
        .find(|s| s.id.starts_with("dG_N2+mda"))
        .expect("OxidativeLipidStress must include canonical M1dG");
    assert_eq!(ox_m1dg.adduct_formula_hill, "C13H13N5O4");
    let ox_cedg = ox_panel
        .iter()
        .find(|s| s.id.starts_with("dG_N2+methylglyoxal"))
        .expect("OxidativeLipidStress must include canonical CEdG");
    assert_eq!(ox_cedg.adduct_formula_hill, "C13H17N5O6");

    // Ensure every panel has strictly unique adduct IDs.
    for kind in [
        AdductPanelKind::DnaAdductome,
        AdductPanelKind::MicroplasticPolymerAdditives,
        AdductPanelKind::OxidativeLipidStress,
        AdductPanelKind::ProteinCysteineProbes,
    ] {
        let p = build_adduct_panel(kind).unwrap();
        let mut ids = std::collections::BTreeSet::new();
        for s in &p {
            assert!(ids.insert(s.id.clone()), "duplicate id {} in panel {kind:?}", s.id);
        }
    }
}

#[test]
fn red04_p2_5_p2_6_parser_edge_cases_atom_headroom_charge_clamp_dedup_and_rt_boundaries() {
    // 1. Non-ASCII UTF-8 error decodes actual Unicode subscript char '₆', NOT mojibake 'â'.
    let utf8_err = parse_formula("C\u{2086}H\u{2086}").unwrap_err();
    let msg = utf8_err.to_string();
    assert!(
        msg.contains('\u{2086}') && !msg.contains('\u{00E2}'),
        "expected Unicode char '₆' in error message, got: {msg}"
    );

    // 2. Leading zeros rejected in atom counts.
    for leading_zero in ["C01", "C00", "H02O", "(CH2)02", "[13C01]H4"] {
        assert!(
            matches!(
                parse_formula(leading_zero).unwrap_err(),
                AdductomeError::InvalidFormula(_)
            ),
            "expected leading-zero formula '{leading_zero}' to be rejected"
        );
    }

    // 3. Deserialized JSON {"counts":{"C":0}} is empty and rejected by simulate_isotope_envelope.
    let zero_json: ElementalFormula = serde_json::from_str(r#"{"counts":{"C":0}}"#).unwrap();
    assert!(zero_json.is_empty());
    assert_eq!(zero_json.total_atoms(), 0);
    assert!(matches!(
        simulate_isotope_envelope(&zero_json, EsiChargeState::Protonated(1), 4).unwrap_err(),
        AdductomeError::InvalidFormula(_)
    ));

    // 4. Valid formula at MAX_TOTAL_ATOMS succeeds under Protonated(6) and Sodiated headroom.
    let at_cap_h = ElementalFormula::from_counts([(Element::H, MAX_TOTAL_ATOMS)]).unwrap();
    assert_eq!(at_cap_h.total_atoms(), MAX_TOTAL_ATOMS);
    assert!(
        simulate_isotope_envelope(&at_cap_h, EsiChargeState::Protonated(MAX_ESI_CHARGE), 4).is_ok()
    );
    assert!(simulate_isotope_envelope(&at_cap_h, EsiChargeState::Sodiated, 4).is_ok());

    // 5. Unvalidated EsiChargeState::Protonated(128..=255)::charge() is clamped, never wraps negative.
    for z in [7_u8, 128, 200, 255] {
        let c = EsiChargeState::Protonated(z).charge();
        assert_eq!(c, MAX_ESI_CHARGE as i8);
        assert!(c > 0);
        assert!(EsiChargeState::Protonated(z).validate().is_err());
    }

    // 6. Duplicate charge_states in AdductScreenConfig rejected cleanly.
    let dup_cfg = AdductScreenConfig {
        charge_states: vec![EsiChargeState::Protonated(1), EsiChargeState::Protonated(1)],
        ..AdductScreenConfig::default()
    };
    assert!(matches!(
        dup_cfg.validate().unwrap_err(),
        AdductomeError::InvalidParameter(_)
    ));

    // 7. Exact +/-rt_window_min boundary inclusion (2.50, 3.50) and outside exclusion (2.499, 3.501).
    let dg_acrolein =
        build_covalent_adduct(&AdductBuildRequest::new(NucleophileSite::DgN2, "Acrolein")).unwrap();
    let env = dg_acrolein.envelope_for(EsiChargeState::Protonated(1)).unwrap();
    let frag_mz = env.exact_mz - DEOXYRIBOSE_NEUTRAL_LOSS_DA;

    let rt_boundary_run = build_synthetic_mzml(
        "rt_window_boundary",
        &[
            SyntheticScanSpec {
                ms_level: 1,
                rt_min: 3.0,
                polarity: Polarity::Positive,
                precursor_mz: None,
                mz: env.isotope_envelope.iter().map(|p| p.mz).collect(),
                intensities: env
                    .isotope_envelope
                    .iter()
                    .map(|p| p.relative_intensity * 1000.0)
                    .collect(),
            },
            // Outside left boundary: |2.499 - 3.0| = 0.501 > 0.5
            SyntheticScanSpec {
                ms_level: 2,
                rt_min: 2.499,
                polarity: Polarity::Positive,
                precursor_mz: Some(env.exact_mz),
                mz: vec![frag_mz],
                intensities: vec![100_000.0],
            },
            // Exact left boundary: |2.5 - 3.0| == 0.5 <= 0.5 (INCLUDED)
            SyntheticScanSpec {
                ms_level: 2,
                rt_min: 2.5,
                polarity: Polarity::Positive,
                precursor_mz: Some(env.exact_mz),
                mz: vec![frag_mz],
                intensities: vec![40_000.0],
            },
            // Exact right boundary: |3.5 - 3.0| == 0.5 <= 0.5 (INCLUDED)
            SyntheticScanSpec {
                ms_level: 2,
                rt_min: 3.5,
                polarity: Polarity::Positive,
                precursor_mz: Some(env.exact_mz),
                mz: vec![frag_mz],
                intensities: vec![60_000.0],
            },
            // Outside right boundary: |3.501 - 3.0| = 0.501 > 0.5
            SyntheticScanSpec {
                ms_level: 2,
                rt_min: 3.501,
                polarity: Polarity::Positive,
                precursor_mz: Some(env.exact_mz),
                mz: vec![frag_mz],
                intensities: vec![100_000.0],
            },
        ],
    );
    let rt_cfg = AdductScreenConfig {
        rt_window_min: 0.5,
        charge_states: vec![EsiChargeState::Protonated(1)],
        polarity: Polarity::Positive,
        ..AdductScreenConfig::default()
    };
    let rt_rep = screen_mzml_for_adducts(&rt_boundary_run, &[dg_acrolein], &rt_cfg).unwrap();
    let rt_hit = &rt_rep.hits[0];
    assert_eq!(rt_hit.ms2_scans_evaluated, 2);
    assert_eq!(rt_hit.confidence_tier, AdductConfidenceTier::Tier1Confirmed);
    // Out-of-window 100k scans must be ignored; strongest in-window scan is at rt=3.5 (60k, scan_index 3).
    assert_eq!(rt_hit.matched_ms2_diagnostics[0].scan_index, 3);
    assert!((rt_hit.matched_ms2_diagnostics[0].fragment_intensity - 60_000.0).abs() < 1e-6);
}

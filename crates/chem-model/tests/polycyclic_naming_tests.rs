//! Integration tests for >60-atom protected synthesis intermediates and fused/bridged/tricyclic/
//! spiro polycyclic IUPAC naming (`chem_model::naming`).

use std::time::Instant;

use chem_model::SceneGraph;
use chem_model::naming::{parse_iupac_to_smiles, scene_from_smiles, structure_to_name};

/// Counts heavy atoms by depicting the SMILES into a `SceneGraph`.
fn heavy_atom_count(smiles: &str) -> usize {
    let dep = scene_from_smiles(smiles, "acs_journal_14_4pt", 14.4)
        .unwrap_or_else(|| panic!("scene_from_smiles failed for {smiles}"));
    dep.scene.atoms.len()
}

/// Asserts `structure_to_name` succeeds and round-trips deterministically through
/// `parse_iupac_to_smiles` -> `structure_to_name`.
#[track_caller]
fn assert_roundtrip(label: &str, smiles: &str) -> String {
    let empty = SceneGraph::default();
    let name = structure_to_name(&empty, Some(smiles), None)
        .unwrap_or_else(|| panic!("{label}: structure_to_name returned None for {smiles}"));
    let parsed_smiles = parse_iupac_to_smiles(&name)
        .unwrap_or_else(|| panic!("{label}: parse_iupac_to_smiles returned None for `{name}`"));
    let second_name = structure_to_name(&empty, Some(&parsed_smiles), None)
        .unwrap_or_else(|| panic!("{label}: second round-trip failed for `{name}` -> {parsed_smiles}"));
    assert_eq!(
        name, second_name,
        "{label}: non-deterministic round-trip (`{name}` vs `{second_name}`)"
    );
    name
}

#[test]
fn protected_intermediates_over_60_atoms_name_and_roundtrip_without_cliff() {
    // 1. 64-atom multi-protected polyol-ester intermediate:
    //    CO2tBu + OTBDPS + OTBS + OTIPS + OBn on a hexane-1,2,3,4,6-pentol-derived scaffold.
    //    Heavy atoms: CO2tBu(6) + backbone(5) + OTBDPS(18) + OTBS(8) + OTIPS(11) + OBn(8) + OPMB(10) = 66!
    let poly_silyl_ester = concat!(
        "CC(C)(C)OC(=O)",
        "C(O[Si](C)(C)C(C)(C)C)",
        "C(O[Si](c1ccccc1)(c2ccccc2)C(C)(C)C)",
        "C(O[Si](C(C)C)(C(C)C)C(C)C)",
        "C(OCc3ccccc3)",
        "COCc4ccc(OC)cc4",
    );
    let n1 = heavy_atom_count(poly_silyl_ester);
    assert!(n1 > 60, "expected > 60 heavy atoms, got {n1}");
    let t0 = Instant::now();
    let name1 = assert_roundtrip("poly_silyl_ester_66", poly_silyl_ester);
    assert!(
        name1.contains("tert-butyldiphenylsilyl")
            && name1.contains("tert-butyldimethylsilyl")
            && name1.contains("triisopropylsilyl")
            && name1.contains("benzyloxy"),
        "expected protecting-group prefixes in `{name1}`"
    );
    let naming_budget_s = if cfg!(debug_assertions) { 20.0 } else { 5.0 };
    assert!(
        t0.elapsed().as_secs_f64() < naming_budget_s,
        "naming 66-atom intermediate took too long: {:?} (budget {naming_budget_s:.1}s)",
        t0.elapsed()
    );

    // 2. 71-atom Fmoc / Boc / TBDPS / OPMB / CO2tBu orthogonal amino-acid synthesis intermediate:
    //    CO2tBu(6) + backbone(5) + NFmoc(18) + NBoc(8) + OTBDPS(18) + OPMB(10) + OBn(8) = 73!
    let fmoc_boc_tbdps = concat!(
        "CC(C)(C)OC(=O)",
        "C(NC(=O)OCC1c2ccccc2-c3ccccc13)",
        "C(O[Si](c4ccccc4)(c5ccccc5)C(C)(C)C)",
        "C(OCc6ccc(OC)cc6)",
        "C(OCc7ccccc7)",
        "CNC(=O)OC(C)(C)C",
    );
    let n2 = heavy_atom_count(fmoc_boc_tbdps);
    assert!(n2 > 70, "expected > 70 heavy atoms, got {n2}");
    let name2 = assert_roundtrip("fmoc_boc_tbdps_73", fmoc_boc_tbdps);
    assert!(
        name2.contains("fluoren")
            && name2.contains("tert-butoxycarbonyl")
            && name2.contains("tert-butyldiphenylsilyl"),
        "expected Fmoc/Boc/TBDPS motifs in `{name2}`"
    );

    // 3. 81-atom Bpin + OTBDPS + OTIPS + NFmoc + NBoc + OTBS cross-coupling precursor on benzene:
    //    benzene(6) + Bpin(9) + CH2-OTBDPS(19) + CH2-OTIPS(12) + CH2-NFmoc(19) + CH2-OTBS(9) + CH2-NBoc(9) = 83!
    let bpin_multi_pg = concat!(
        "CC1(C)OB(OC1(C)C)",
        "c2c(CO[Si](c3ccccc3)(c4ccccc4)C(C)(C)C)",
        "c(CO[Si](C(C)C)(C(C)C)C(C)C)",
        "c(CNC(=O)OCC5c6ccccc6-c7ccccc57)",
        "c(CO[Si](C)(C)C(C)(C)C)",
        "c2CNC(=O)OC(C)(C)C",
    );
    let n3 = heavy_atom_count(bpin_multi_pg);
    assert!(n3 > 80, "expected > 80 heavy atoms, got {n3}");
    let name3 = assert_roundtrip("bpin_multi_pg_83", bpin_multi_pg);
    assert!(
        name3.contains("dioxaborolan")
            && name3.contains("tert-butyldiphenylsilyl")
            && name3.contains("triisopropylsilyl")
            && name3.contains("fluoren"),
        "expected Bpin + silyl + Fmoc motifs in `{name3}`"
    );

    // 4. 105+ atom poly-protected bis-TBDPS / Fmoc / Bpin / CO2tBu / OPMB / OTIPS intermediate
    //    testing well above the old 60-atom cliff with deterministic polynomial runtime!
    let giant_105 = concat!(
        "CC(C)(C)OC(=O)",
        "c1c(CO[Si](c2ccccc2)(c3ccccc3)C(C)(C)C)",
        "c(CO[Si](c4ccccc4)(c5ccccc5)C(C)(C)C)",
        "c(CNC(=O)OCC6c7ccccc7-c8ccccc68)",
        "c(CO[Si](C(C)C)(C(C)C)C(C)C)",
        "c1c9cc(B%10OC(C)(C)C(C)(C)O%10)cc(COc%11ccc(OC)cc%11)c9",
    );
    // Note: keep valid SMILES with aryl-CH2-O-PMB (4-methoxybenzyloxy) & Bpin!
    let n4 = heavy_atom_count(giant_105);
    assert!(n4 >= 95, "expected >= 95 heavy atoms, got {n4}");
    let t1 = Instant::now();
    let name4 = assert_roundtrip("giant_protected_95plus", giant_105);
    assert!(
        name4.contains("tert-butyldiphenylsilyl") && name4.contains("dioxaborolan"),
        "expected TBDPS and Bpin in `{name4}`"
    );
    assert!(
        t1.elapsed().as_secs_f64() < naming_budget_s,
        "naming {n4}-atom intermediate took too long: {:?} (budget {naming_budget_s:.1}s)",
        t1.elapsed()
    );
}

#[test]
fn fused_bridged_tricyclic_and_spiro_polycycles_and_derivatives_name_and_parse() {
    // Substituted & parent structures across every required polycyclic class.
    let cases: &[(&str, &str)] = &[
        // Norbornane (bicyclo[2.2.1]heptane) & derivatives
        ("norbornan-2-ol", "OC1CC2CCC1C2"),
        ("norbornan-2-one", "O=C1CC2CCC1C2"),
        ("2-methylnorbornane", "CC1CC2CCC1C2"),
        // Bicyclo[2.2.2]octane & derivatives
        ("bicyclo[2.2.2]octan-2-one", "O=C1CC2CCC1CC2"),
        ("1-bromobicyclo[2.2.2]octane", "BrC12CCC(CC1)CC2"),
        // Bicyclo[3.2.1]octane & derivatives
        ("bicyclo[3.2.1]octane", "C1CC2CCC(C1)C2"),
        ("bicyclo[3.2.1]octan-3-one", "O=C1CC2CCC(C1)C2"),
        // Adamantane (tricyclo[3.3.1.1^3,7]decane) & tricyclic cages
        ("adamantan-1-ol", "OC12CC3CC(C1)CC(C2)C3"),
        ("1-bromoadamantane", "BrC12CC3CC(C1)CC(C2)C3"),
        ("adamantan-2-one", "O=C1C2CC3CC1CC(C2)C3"),
        ("1-azaadamantane", "C1C2CC3CN(C1)CC(C2)C3"),
        ("tetrahydrodicyclopentadiene", "C1CC2C3CCC(C3)C2C1"),
        // Decalin & derivatives
        ("1-methyldecalin", "CC1CCCC2CCCCC12"),
        ("decalin-2-one", "O=C1CCC2CCCCC2C1"),
        // Hydrindane & derivatives
        ("hydrindane", "C1CCC2CCCC2C1"),
        ("hydrindan-1-one", "O=C1CCC2CCCCC12"),
        // Fluorene & derivatives
        ("2-bromo-9H-fluorene", "Brc1ccc2c(c1)Cc3ccccc23"),
        ("9,9-dimethyl-9H-fluorene", "CC1(C)c2ccccc2-c3ccccc13"),
        // Carbazole & derivatives
        ("9-ethyl-9H-carbazole", "CCn1c2ccccc2c3ccccc13"),
        ("3,6-dibromo-9H-carbazole", "Brc1ccc2[nH]c3ccc(Br)cc3c2c1"),
        // Anthracene & derivatives
        ("9-bromoanthracene", "Brc1c2ccccc2cc3ccccc13"),
        ("9,10-dibromoanthracene", "Brc1c2ccccc2c(Br)c3ccccc13"),
        // Phenanthrene & derivatives
        ("9-bromophenanthrene", "Brc1cc2ccccc2c3ccccc13"),
        ("phenanthrene-9-carbonitrile", "N#Cc1cc2ccccc2c3ccccc13"),
        // Quinuclidine & derivatives
        ("quinuclidin-3-ol", "OC1CN2CCC1CC2"),
        ("quinuclidin-3-one", "O=C1CN2CCC1CC2"),
        // Tropane & derivatives
        ("tropan-3-one", "CN1C2CCC1CC(=O)C2"),
        ("tropan-3-ol", "CN1C2CCC1CC(O)C2"),
        // Spiro & dispiro cages
        ("spiro[4.5]decane", "C1CCC2(C1)CCCCC2"),
        ("spiro[3.3]heptane", "C1CC2(C1)CCC2"),
        ("spiro[4.5]decan-8-one", "O=C1CCC2(CCCC2)CC1"),
        ("2-azaspiro[3.3]heptane", "C1CC2(C1)CNC2"),
        ("1-oxaspiro[4.5]decane", "C1CCC2(CC1)CCCO2"),
        ("dispiro[3.1.3.1]decane", "C1CC2(C1)CC3(CCC3)C2"),
    ];

    for &(label, smiles) in cases {
        let name = assert_roundtrip(label, smiles);
        assert!(!name.is_empty(), "{label} produced empty name");
    }
}

#[test]
fn parser_accepts_tricyclo_von_baeyer_and_semi_systematic_polycycle_names() {
    let empty = SceneGraph::default();
    let eq_pairs: &[(&str, &str)] = &[
        ("tricyclo[3.3.1.1^3,7]decane", "adamantane"),
        ("tricyclo[3.3.1.1^{3,7}]decane", "adamantane"),
        ("tricyclo[3.3.1.1(3,7)]decane", "adamantane"),
        ("tricyclo[3.3.1.1³˒⁷]decane", "adamantane"),
        ("1-bromotricyclo[3.3.1.1^3,7]decane", "1-bromoadamantane"),
        ("norbornane", "bicyclo[2.2.1]heptane"),
        ("norbornan-2-ol", "bicyclo[2.2.1]heptan-2-ol"),
        ("norborn-2-ene", "bicyclo[2.2.1]hept-2-ene"),
        ("decalin", "decahydronaphthalene"),
        ("decalin", "bicyclo[4.4.0]decane"),
        ("hydrindane", "bicyclo[4.3.0]nonane"),
        ("tropan-3-one", "8-methyl-8-azabicyclo[3.2.1]octan-3-one"),
        ("quinuclidin-3-ol", "1-azabicyclo[2.2.2]octan-3-ol"),
    ];

    for &(lhs, rhs) in eq_pairs {
        let s1 = parse_iupac_to_smiles(lhs)
            .unwrap_or_else(|| panic!("parse_iupac_to_smiles failed for `{lhs}`"));
        let s2 = parse_iupac_to_smiles(rhs)
            .unwrap_or_else(|| panic!("parse_iupac_to_smiles failed for `{rhs}`"));
        let n1 = structure_to_name(&empty, Some(&s1), None)
            .unwrap_or_else(|| panic!("structure_to_name failed for `{lhs}` ({s1})"));
        let n2 = structure_to_name(&empty, Some(&s2), None)
            .unwrap_or_else(|| panic!("structure_to_name failed for `{rhs}` ({s2})"));
        assert_eq!(
            n1, n2,
            "`{lhs}` and `{rhs}` parsed to different structures (`{n1}` vs `{n2}`)"
        );
    }
}

#[test]
fn polycyclic_protected_intermediate_over_60_atoms_roundtrips() {
    // 66-atom protected carbazole / adamantane / TBDPS / Fmoc / TBS synthesis intermediate:
    // carbazole(13) + N-CH2-adamantyl(11) + 3-CH2-OTBDPS(19) + 6-CH2-OTBS(9) + 2-CO2tBu(6) + 7-OBn(8) = 66!
    let protected_carbazole = concat!(
        "CC(C)(C)OC(=O)",
        "c1cc2c3cc(CO[Si](C)(C)C(C)(C)C)c(OCc4ccccc4)cc3",
        "n(CC56CC7CC(C5)CC(C6)C7)",
        "c2cc1CO[Si](c8ccccc8)(c9ccccc9)C(C)(C)C",
    );
    let n = heavy_atom_count(protected_carbazole);
    assert!(n > 60, "expected > 60 heavy atoms, got {n}");
    let name = assert_roundtrip("protected_carbazole_adamantane_66", protected_carbazole);
    assert!(
        name.contains("carbazole")
            && name.contains("adamantan")
            && name.contains("tert-butyldiphenylsilyl")
            && name.contains("tert-butyldimethylsilyl"),
        "expected carbazole + adamantane + TBDPS + TBS in `{name}`"
    );
}

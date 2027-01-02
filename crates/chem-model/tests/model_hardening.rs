//! Hardening regression tests for `chem-model`:
//! - light-isotope (`[11C]`, `[18F]`, `[10B]`, `[1H]`) CIP R/S & E/Z stereochemistry
//! - `.chemz` raw_sha256 tamper rejection, strict XML
//!   `validate_preview_svg_safe`, case-insensitive collision & ZIP symlink rejection
//! - V2000/V3000 truncation & overflow bounds, SMILES `%+1` &
//!   `bond_len_pt` validation
//! - stoichiometry CSV/TSV formula injection, lanthanide MWs, 5-cycle DoS
//! - canonical `OsiMoleculeV1` provenance round-trip

use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::Write as _;

use chem_model::import::{import_mol_v2000, import_mol_v3000};
use chem_model::naming::{scene_from_smiles, smiles_cip_labels};
use chem_model::package::{
    PackageError, compute_raw_files_sha256, load_chemz, save_chem_dir, save_chemz, sha256_hex,
    validate_preview_svg_safe,
};
use chem_model::stoich::{
    StoichRole, StoichRowInput, calculate_scene_formula, compute_stoichiometry,
};
use chem_model::{
    AtomId, BondId, BondOrder, Compound, DspRecipe, OSI_MOLECULE_SCHEMA_VERSION, OsiMoleculeV1,
    RawDataPolicy, SceneAtom, SceneBond, SceneGraph, SpectrumMeta, SpectrumRecord, Study,
};
use uuid::Uuid;
use zip::write::SimpleFileOptions;
use zip::{CompressionMethod, ZipWriter};

fn temp_dir(tag: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("bondsmith-cm-hardening-{tag}-{}", Uuid::new_v4()));
    fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn cip_light_isotopes_11c_18f_10b_1h_assign_true_r_s_and_e_z() {
    let rs = |smi: &str| -> char {
        let (atoms, _) = smiles_cip_labels(smi).unwrap_or_else(|| panic!("parse `{smi}`"));
        assert_eq!(atoms.len(), 1, "expected 1 chiral center for `{smi}`, got {atoms:?}");
        atoms[0].1
    };
    let ez = |smi: &str| -> char {
        let (_, bonds) = smiles_cip_labels(smi).unwrap_or_else(|| panic!("parse `{smi}`"));
        assert_eq!(bonds.len(), 1, "expected 1 E/Z bond for `{smi}`, got {bonds:?}");
        bonds[0].1
    };

    // 1. [11C] (11.011 Da) < natural C (12.011 Da) < [13C] (13.003 Da):
    //    `[11CH3][C@](C)(F)O` and `[13CH3][C@](C)(F)O` MUST have opposite (R)/(S).
    let r_11c = rs("[11CH3][C@](C)(F)O");
    let r_13c = rs("[13CH3][C@](C)(F)O");
    assert_ne!(
        r_11c, r_13c,
        "[11C] ({r_11c}) and [13C] ({r_13c}) must have opposite CIP R/S"
    );

    // 2. [18F] (18.001 Da) < natural F (18.998 Da):
    //    `[18F]C[C@](CF)(O)N` must rank natural CF > C[18F], inverting relative to `[18F]` swap.
    let r_18f_a = rs("[18F]C[C@](CF)(O)N");
    let r_18f_b = rs("FC[C@](C[18F])(O)N");
    assert_ne!(
        r_18f_a, r_18f_b,
        "swapping [18F] and natural F must invert CIP R/S ({r_18f_a} vs {r_18f_b})"
    );
    // Natural F is monoisotopic 19F: `[19F]C[C@](CF)(O)N` must NOT resolve as chiral (tie).
    let (f19_atoms, _) = smiles_cip_labels("[19F]C[C@](CF)(O)N").unwrap();
    assert!(
        f19_atoms.is_empty(),
        "monoisotopic [19F] must tie with natural F (no spurious chirality): {f19_atoms:?}"
    );

    // 3. [11C] vs [13C] E/Z double bond: priorities on C(Me)([11CH3]) vs C(Me)([13CH3]) flip!
    let ez_11 = ez("C/C([11CH3])=C(/F)Cl");
    let ez_13 = ez("C/C([13CH3])=C(/F)Cl");
    assert_ne!(
        ez_11, ez_13,
        "[11C] ({ez_11}) and [13C] ({ez_13}) must have opposite CIP E/Z"
    );
    // [18F] vs natural F on double bond (`[18F]/C(F)=C(/Cl)Br` vs `F/C([18F])=C(/Cl)Br`):
    let ez_18f_a = ez("[18F]/C(F)=C(/Cl)Br");
    let ez_18f_b = ez("F/C([18F])=C(/Cl)Br");
    assert_ne!(
        ez_18f_a, ez_18f_b,
        "swapping [18F] and natural F on alkene must invert CIP E/Z ({ez_18f_a} vs {ez_18f_b})"
    );

    // 4. [10B] (10.013 Da) < natural B (10.810 Da) < [11B] (11.009 Da): opposite R/S!
    let r_10b = rs("[10BH2][C@](B)(F)O");
    let r_11b = rs("[11BH2][C@](B)(F)O");
    assert_ne!(
        r_10b, r_11b,
        "[10B] ({r_10b}) and [11B] ({r_11b}) must have opposite CIP R/S"
    );

    // 5. [1H] (1.007825 Da) < natural H (1.008000 Da) < [2H] (2.014102 Da): opposite R/S!
    let r_1h = rs("[1H][C@H](F)Cl");
    let r_2h = rs("[2H][C@H](F)Cl");
    assert_ne!(
        r_1h, r_2h,
        "[1H] ({r_1h}) and [2H] ({r_2h}) must have opposite CIP R/S"
    );
}

#[test]
fn chemz_enforces_raw_sha256_integrity_and_rejects_case_collisions_and_zip_symlinks() {
    let dir = temp_dir("chemz-integrity");

    let mut scene = SceneGraph::default();
    scene.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    let mut cmpd = Compound::new("cmpd_1", "1a", scene);
    let fid_bytes = b"authentic-bruker-fid-payload-123456".to_vec();
    let mut raw_files = BTreeMap::new();
    raw_files.insert("fid".to_owned(), fid_bytes.clone());
    raw_files.insert("acqus".to_owned(), b"##TITLE= test\n##END=\n".to_vec());
    let expected_sha = compute_raw_files_sha256(&raw_files).unwrap();
    assert_eq!(expected_sha, sha256_hex(&fid_bytes));

    cmpd.spectra.insert(
        "spec_1h".to_owned(),
        SpectrumRecord {
            meta: SpectrumMeta {
                id: "spec_1h".to_owned(),
                nucleus: "1H".to_owned(),
                spectrometer_mhz: 500.13,
                solvent: Some("CDCl3".to_owned()),
                pulse_program: Some("zg30".to_owned()),
                vendor: "bruker".to_owned(),
                raw_ref: Some("raw/fid".to_owned()),
                raw_sha256: expected_sha.clone(),
                folder_name: None,
                title: None,
                raw_blob_key: None,
            },
            recipe: DspRecipe::default(),
            multiplets: Vec::new(),
            manual_peaks: Vec::new(),
            raw_files,
        },
    );
    let mut study = Study::new("Integrity Test");
    study.manifest.raw_data_policy = RawDataPolicy::AlwaysEmbed;
    study.insert_compound(cmpd);

    let good_path = dir.join("good.chemz");
    save_chemz(&study, &good_path).expect("save valid chemz");
    let loaded = load_chemz(&good_path).expect("valid chemz must load");
    assert_eq!(
        loaded.compounds["cmpd_1"].spectra["spec_1h"].meta.raw_sha256,
        expected_sha
    );

    // Processed data only, with the digest of an empty FID: such files were written, and open.
    let processed_path = dir.join("processed.chemz");
    let mut processed = study.clone();
    let spec = processed.compounds.get_mut("cmpd_1").unwrap().spectra.get_mut("spec_1h").unwrap();
    let data = spec.raw_files.remove("fid").unwrap();
    spec.raw_files.insert("pdata/1/1r".to_owned(), data);
    spec.meta.raw_sha256 = sha256_hex(b"");
    save_chemz(&processed, &processed_path).expect("save processed only");
    load_chemz(&processed_path).expect("processed only must load");

    // Tamper 1 byte of the embedded `fid` entry inside the ZIP archive while keeping meta.json intact.
    let tampered_path = dir.join("tampered.chemz");
    {
        let src_file = File::open(&good_path).unwrap();
        let mut src_zip = zip::ZipArchive::new(src_file).unwrap();
        let dst_file = File::create(&tampered_path).unwrap();
        let mut dst_zip = ZipWriter::new(dst_file);
        let opts = SimpleFileOptions::default().compression_method(CompressionMethod::Deflated);
        for i in 0..src_zip.len() {
            let mut e = src_zip.by_index(i).unwrap();
            let name = e.name().unwrap().into_owned();
            let mut data = Vec::new();
            std::io::Read::read_to_end(&mut e, &mut data).unwrap();
            if name.ends_with("/raw/fid") {
                data[0] ^= 0xFF;
            }
            dst_zip.start_file(&name, opts).unwrap();
            dst_zip.write_all(&data).unwrap();
        }
        dst_zip.finish().unwrap();
    }
    let err = load_chemz(&tampered_path).expect_err("tampered FID must fail closed");
    assert!(
        matches!(err, PackageError::IntegrityMismatch { .. }),
        "expected IntegrityMismatch, got {err:?}"
    );

    // Case-colliding entry (`Manifest.json` vs `manifest.json`) must be rejected.
    let collide_path = dir.join("collide.chemz");
    {
        let dst_file = File::create(&collide_path).unwrap();
        let mut dst_zip = ZipWriter::new(dst_file);
        let opts = SimpleFileOptions::default();
        dst_zip.start_file("manifest.json", opts).unwrap();
        dst_zip.write_all(b"{}").unwrap();
        dst_zip.start_file("Manifest.json", opts).unwrap();
        dst_zip.write_all(b"{}").unwrap();
        dst_zip.finish().unwrap();
    }
    assert!(
        load_chemz(&collide_path).is_err(),
        "case-colliding ZIP entries must be rejected"
    );

    // ZIP symlink entry (unix_mode 0o120777 via add_symlink) must be rejected.
    let symlink_zip_path = dir.join("symlink_entry.chemz");
    {
        let dst_file = File::create(&symlink_zip_path).unwrap();
        let mut dst_zip = ZipWriter::new(dst_file);
        dst_zip
            .add_symlink("manifest.json", "/etc/passwd", SimpleFileOptions::default())
            .unwrap();
        dst_zip.finish().unwrap();
    }
    let sym_err = load_chemz(&symlink_zip_path).expect_err("ZIP symlink must be rejected");
    assert!(
        matches!(sym_err, PackageError::UnsafeArchiveEntry(_)),
        "expected UnsafeArchiveEntry, got {sym_err:?}"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn preview_svg_validator_blocks_bypasses_and_allows_benign_chemistry_text() {
    let dir = temp_dir("preview-svg");
    // Benign chemistry labels containing `on... =` inside `<text>` MUST PASS!
    let benign = "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 80 40\"><text x=\"5\" y=\"20\">one = 2; onset = 4.2 ppm</text></svg>";
    validate_preview_svg_safe(benign).expect("benign chemistry text must pass");

    // All adversarial bypass variants MUST FAIL!
    let attacks = [
        "<!DOCTYPE svg [<!ENTITY x \"a\">]><svg xmlns=\"http://www.w3.org/2000/svg\"/>",
        "<svg xmlns=\"http://www.w3.org/2000/svg\"><image href = \"https://evil.invalid/p.png\"/></svg>",
        "<svg xmlns=\"http://www.w3.org/2000/svg\"><a href=\"&#x6a;avascript:alert(1)\"><rect/></a></svg>",
        "<svg xmlns=\"http://www.w3.org/2000/svg\"><style>@import url(https://evil.invalid/a.css);</style></svg>",
        "<svg xmlns=\"http://www.w3.org/2000/svg\"><rect style=\"background:url(https://evil.invalid/b.png)\"/></svg>",
        "<svg xmlns=\"http://www.w3.org/2000/svg\"><animate attributeName=\"x\" to=\"10\"/></svg>",
        "<svg xmlns=\"http://www.w3.org/2000/svg\"><rect onload=\"alert(1)\"/></svg>",
    ];
    for attack in attacks {
        assert!(
            validate_preview_svg_safe(attack).is_err(),
            "attack SVG must be rejected: {attack}"
        );
    }

    // Saving a study with an unsafe preview_svg must also fail closed.
    let mut bad_study = Study::new("Unsafe Preview");
    bad_study.preview_svg = Some(attacks[6].to_owned());
    assert!(save_chem_dir(&bad_study, &dir.join("bad.chem")).is_err());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn molfile_bounds_and_smiles_validation_fail_closed() {
    // Truncated V3000 (missing END CTAB & fewer atoms than COUNTS) must fail closed.
    let truncated_v3000 = "\n\n\n  0  0  0     0  0            999 V3000\n\
M  V30 BEGIN CTAB\n\
M  V30 COUNTS 2 1 0 0 0\n\
M  V30 BEGIN ATOM\n\
M  V30 1 C 0.0 0.0 0.0 0\n\
M  V30 END ATOM\n\
M  END\n";
    assert!(
        import_mol_v3000(truncated_v3000).is_err(),
        "truncated V3000 must fail closed"
    );

    // V2000 1e308 overflow must return Err (no NaN/Inf).
    let overflow_v2000 = "\n\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n\
     1e308    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n\
    -1e308    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n\
  1  2  1  0  0  0  0\n\
M  END\n";
    assert!(
        import_mol_v2000(overflow_v2000).is_err(),
        "1e308 coordinate overflow must fail closed"
    );

    // V2000 out-of-spec M  CHG (+20) must be rejected.
    let bad_chg = "\n\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n\
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n\
M  CHG  1   1  20\n\
M  END\n";
    assert!(import_mol_v2000(bad_chg).is_err());

    // Invalid `%+1` ring closure and invalid `bond_len_pt` must be rejected.
    assert!(scene_from_smiles("C%+1CC%+1", "acs_journal_14_4pt", 14.4).is_none());
    assert!(scene_from_smiles("CCO", "acs_journal_14_4pt", 0.0).is_none());
    assert!(scene_from_smiles("CCO", "acs_journal_14_4pt", -14.4).is_none());
    assert!(scene_from_smiles("CCO", "acs_journal_14_4pt", f64::NAN).is_none());
    // Standard Daylight atom-map numbers must be accepted.
    assert!(scene_from_smiles("[CH3:1]O", "acs_journal_14_4pt", 14.4).is_some());
}

#[test]
fn stoich_csv_tsv_formula_injection_lanthanides_and_five_cycle_dos() {
    // 1. CSV/TSV formula injection neutralization.
    let rows = vec![StoichRowInput {
        component_id: "c1".to_owned(),
        name: "=HYPERLINK(\"https://evil.invalid\",\"1a\")".to_owned(),
        role: StoichRole::Reactant,
        formula: "C6H6".to_owned(),
        mw: 78.11,
        equivalents: 1.0,
        is_limiting: true,
        density_g_ml: None,
        molarity_m: None,
        purity_pct: 100.0,
    }];
    let table = compute_stoichiometry(&rows, 1.0, None);
    let csv_row = table.csv.lines().nth(1).unwrap();
    let tsv_row = table.tsv.lines().nth(1).unwrap();
    assert!(
        csv_row.starts_with("\"'=HYPERLINK"),
        "CSV formula must be neutralized: {csv_row}"
    );
    assert!(
        tsv_row.starts_with("'=HYPERLINK"),
        "TSV formula must be neutralized: {tsv_row}"
    );

    // 2. Missing lanthanide elements (`NdCl3` and `PrCl3` must compute full lanthanide MW).
    let build_trihalide = |metal: &str| {
        let mut s = SceneGraph::default();
        s.atoms.push(SceneAtom::new(AtomId(1), metal, 0.0, 0.0));
        s.atoms.push(SceneAtom::new(AtomId(2), "Cl", 14.4, 0.0));
        s.atoms.push(SceneAtom::new(AtomId(3), "Cl", -7.2, 12.47));
        s.atoms.push(SceneAtom::new(AtomId(4), "Cl", -7.2, -12.47));
        s.bonds
            .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));
        s.bonds
            .push(SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single));
        s.bonds
            .push(SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single));
        s
    };
    let ndcl3 = calculate_scene_formula(&build_trihalide("Nd"));
    let prcl3 = calculate_scene_formula(&build_trihalide("Pr"));
    assert!(
        (ndcl3.average_mw - 250.59).abs() < 0.5,
        "NdCl3 MW expected ~250.59, got {}",
        ndcl3.average_mw
    );
    assert!(
        (prcl3.average_mw - 247.26).abs() < 0.5,
        "PrCl3 MW expected ~247.26 (lanthanide Pr, not propyl), got {}",
        prcl3.average_mw
    );

    // 3. 30-atom aromatic clique completes rapidly without O(V*d^4) DoS hang.
    let mut clique = SceneGraph::default();
    for i in 1..=30u64 {
        clique
            .atoms
            .push(SceneAtom::new(AtomId(i), "C", (i as f64) * 5.0, 0.0));
    }
    let mut bid = 1u64;
    for i in 1..=30u64 {
        for j in (i + 1)..=30u64 {
            clique.bonds.push(SceneBond::new(
                BondId(bid),
                AtomId(i),
                AtomId(j),
                BondOrder::Aromatic,
            ));
            bid += 1;
        }
    }
    let started = std::time::Instant::now();
    let _ = calculate_scene_formula(&clique);
    assert!(
        started.elapsed().as_secs_f64() < 2.0,
        "aromatic clique formula took too long: {:?}",
        started.elapsed()
    );

    // 4. Canonical `OsiMoleculeV1` round-trip.
    let sidecar = OsiMoleculeV1::new(sha256_hex(b"<svg/>"), "1.1.0", SceneGraph::default());
    assert_eq!(sidecar.schema_version, OSI_MOLECULE_SCHEMA_VERSION);
    let json = serde_json::to_string(&sidecar).unwrap();
    let decoded: OsiMoleculeV1 = serde_json::from_str(&json).unwrap();
    assert_eq!(decoded, sidecar);
}

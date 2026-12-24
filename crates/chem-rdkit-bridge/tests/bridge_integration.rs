//! End-to-end tests: SMILES -> CoordGen 2D -> CIP (R/S, E/Z) -> Hill formula / CIAAW MW /
//! AME2020+CODATA 2022 exact mass / adducts -> InChI / InChIKey, through the real
//! `libchem_rdkit`.
//!
//! Expected identifiers, formulas and monoisotopic masses are PubChem values
//! (PUG REST, retrieved 2026-12-20; CIDs noted per case), not values computed by the code
//! under test. PubChem's monoisotopic mass is a plain sum of atomic masses (no electron
//! correction), so for ions it is compared with `neutral_monoisotopic_mass`.
//!
//! Library discovery follows the crate's normal search order. If the library cannot be
//! found the tests are skipped with a message, UNLESS `BONDSMITH_REQUIRE_RDKIT=1` is set
//! (CI sets it), in which case they fail.

use std::sync::Arc;

use chem_rdkit_bridge::{
    BondKind, BridgeError, CipLabel, ELECTRON_MASS_U, Layout, Molecule2D, RdkitBridge, StatusCode,
    StereoKind, StereoSpecified, WedgeKind, mass,
};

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

/// CODATA 2022 proton mass in u (1.007 276 466 5789(83)); independent of the AME table.
const PROTON_MASS_U: f64 = 1.007_276_466_578_9;

struct Expect {
    smiles: &'static str,
    inchikey: &'static str,
    formula: &'static str,
    /// PubChem MonoisotopicMass (plain atomic-mass sum).
    pubchem_mono: f64,
    /// Decimal places PubChem printed (tolerance = half an ulp of that, floored at 1e-6).
    pubchem_decimals: i32,
}

fn tol(decimals: i32) -> f64 {
    (0.5 * 10f64.powi(-decimals)).max(1e-6)
}

fn check(rd: &RdkitBridge, e: &Expect) -> Molecule2D {
    let mol = rd
        .from_smiles(e.smiles)
        .unwrap_or_else(|err| panic!("{}: {err}", e.smiles));
    assert_eq!(mol.layout, Layout::Coordgen);
    assert_eq!(mol.inchikey.as_deref(), Some(e.inchikey), "{}", e.smiles);
    assert!(
        mol.inchi
            .as_deref()
            .is_some_and(|i| i.starts_with("InChI=1S/"))
    );
    let comp = mol.composition();
    assert_eq!(comp.hill_formula(), e.formula, "{}", e.smiles);
    let mono = comp.neutral_monoisotopic_mass().unwrap();
    assert!(
        (mono - e.pubchem_mono).abs() <= tol(e.pubchem_decimals),
        "{}: mono {mono} vs PubChem {}",
        e.smiles,
        e.pubchem_mono
    );
    assert_sane_layout(&mol, e.smiles);
    mol
}

/// CoordGen layout sanity: median bond length ~1.0 (CoordGen's unit), no degenerate bonds
/// (bridged polycycles legitimately compress a few bonds, e.g. 0.80 in paclitaxel), and
/// no two atoms drawn on top of each other.
fn assert_sane_layout(mol: &Molecule2D, label: &str) {
    let mut lens: Vec<f64> = mol
        .bonds
        .iter()
        .map(|b| {
            let (a1, a2) = (&mol.atoms[b.begin as usize], &mol.atoms[b.end as usize]);
            (a1.x - a2.x).hypot(a1.y - a2.y)
        })
        .collect();
    if lens.is_empty() {
        return;
    }
    lens.sort_by(f64::total_cmp);
    let median = lens[lens.len() / 2];
    assert!(
        (0.95..=1.05).contains(&median),
        "{label}: median bond length {median}"
    );
    assert!(
        lens[0] > 0.5 && lens[lens.len() - 1] < 1.6,
        "{label}: bond lengths {lens:?}"
    );
    for (i, a) in mol.atoms.iter().enumerate() {
        for b in &mol.atoms[i + 1..] {
            let d = (a.x - b.x).hypot(a.y - b.y);
            assert!(
                d > 0.3,
                "{label}: atoms {} and {} overlap ({d})",
                a.idx,
                b.idx
            );
        }
    }
}

fn specified_atom_stereo(mol: &Molecule2D) -> usize {
    mol.stereo
        .iter()
        .filter(|s| s.kind == StereoKind::Atom && s.specified == StereoSpecified::Specified)
        .count()
}

#[test]
fn library_identity_and_versions() {
    let Some(rd) = rd() else { return };
    assert_eq!(rd.abi_version(), chem_rdkit_bridge::EXPECTED_ABI_VERSION);
    assert_eq!(rd.rdkit_version(), "2026.03.6");
    let info = rd.build_info().unwrap();
    assert_eq!(info["components"]["rdkit_tag"], "Release_2026_03_6");
    assert_eq!(info["components"]["coordgen"], "3.0.2");
    assert_eq!(info["components"]["inchi"], "1.07.3");
    let legacy_key = format!("{}draw_support", "chem");
    assert_eq!(
        info.get("proprietary_cdx_support")
            .or_else(|| info.get(&legacy_key)),
        Some(&serde_json::Value::Bool(false))
    );
    eprintln!("loaded {} ({info})", rd.path().display());
}

#[test]
fn aspirin_end_to_end() {
    let Some(rd) = rd() else { return };
    // PubChem CID 2244
    let mol = check(
        rd,
        &Expect {
            smiles: "CC(=O)Oc1ccccc1C(=O)O",
            inchikey: "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
            formula: "C9H8O4",
            pubchem_mono: 180.042_258_73,
            pubchem_decimals: 8,
        },
    );
    let p = mol.properties().unwrap();
    assert!(p.cip.is_empty());
    assert_eq!(mol.num_fragments, 1);
    // Average MW: PubChem prints 180.16; RDKit's own table must agree to 1e-4 Da.
    assert!((p.average_mw - 180.16).abs() < 0.005);
    assert!(
        (p.average_mw - mol.rdkit_avg_mw).abs() <= 1e-4,
        "{} vs {}",
        p.average_mw,
        mol.rdkit_avg_mw
    );
    assert!((p.monoisotopic_mass - mol.rdkit_exact_mw).abs() <= 1e-6);
    assert_eq!(mol.rdkit_formula, p.hill_formula);
    // Kekule output: 3 aromatic double bonds + 2 C=O.
    let doubles = mol
        .bonds
        .iter()
        .filter(|b| b.kind == BondKind::Double)
        .count();
    assert_eq!(doubles, 5);
    assert_eq!(mol.bonds.iter().filter(|b| b.aromatic).count(), 6);
    // Adducts, checked against the CODATA proton / electron masses independently.
    let a = p.adducts.unwrap();
    let m = p.monoisotopic_mass;
    assert!((a.m_plus_h - (m + PROTON_MASS_U)).abs() < 1e-7);
    assert!((a.m_minus_h - (m - PROTON_MASS_U)).abs() < 1e-7);
    let na = mass::nuclide_mass(11, 23).unwrap();
    assert!((a.m_plus_na - (m + na - ELECTRON_MASS_U)).abs() < 1e-9);
    let cl = mass::nuclide_mass(17, 35).unwrap();
    assert!((a.m_plus_cl - (m + cl + ELECTRON_MASS_U)).abs() < 1e-9);
    assert!(a.m_plus_k > a.m_plus_na && a.m_plus_hcoo > a.m_plus_cl - 1.0);
}

#[test]
fn ibuprofen_enantiomers_r_and_s() {
    let Some(rd) = rd() else { return };
    // PubChem CID 39912 (dexibuprofen, S) and CID 114864 ((R)-ibuprofen)
    for (smiles, key, label) in [
        (
            "C[C@@H](C1=CC=C(C=C1)CC(C)C)C(=O)O",
            "HEFNNWSXXWATRW-JTQLQIEISA-N",
            CipLabel::S,
        ),
        (
            "C[C@H](C1=CC=C(C=C1)CC(C)C)C(=O)O",
            "HEFNNWSXXWATRW-SNVBAGLBSA-N",
            CipLabel::R,
        ),
    ] {
        let mol = check(
            rd,
            &Expect {
                smiles,
                inchikey: key,
                formula: "C13H18O2",
                pubchem_mono: 206.130_679_812,
                pubchem_decimals: 9,
            },
        );
        let p = mol.properties().unwrap();
        assert_eq!(p.cip.len(), 1, "{smiles}");
        assert_eq!(p.cip[0].kind, StereoKind::Atom);
        assert_eq!(p.cip[0].label, label, "{smiles}");
        assert_eq!(specified_atom_stereo(&mol), 1);
        // The stereocentre carries exactly one wedge/hash, with its narrow end on it.
        let centre = p.cip[0].index;
        let wedges: Vec<_> = mol
            .bonds
            .iter()
            .filter(|b| matches!(b.wedge, WedgeKind::Wedge | WedgeKind::Hash))
            .collect();
        assert_eq!(wedges.len(), 1, "{smiles}");
        assert_eq!(wedges[0].begin, centre);
    }
}

#[test]
fn ibuprofen_anion_uses_electron_mass() {
    let Some(rd) = rd() else { return };
    // PubChem CID 6926382, MonoisotopicMass 205.122854781 (plain atomic sum)
    let mol = rd
        .from_smiles("C[C@H](C1=CC=C(C=C1)CC(C)C)C(=O)[O-]")
        .unwrap();
    assert_eq!(mol.inchikey.as_deref(), Some("HEFNNWSXXWATRW-SNVBAGLBSA-M"));
    let c = mol.composition();
    assert_eq!(c.hill_formula(), "C13H17O2-");
    let plain = c.neutral_monoisotopic_mass().unwrap();
    assert!((plain - 205.122_854_781).abs() <= 1e-6);
    let ion = c.monoisotopic_mass().unwrap();
    assert!((ion - (plain + ELECTRON_MASS_U)).abs() < 1e-12);
    let p = mol.properties().unwrap();
    assert!(p.adducts.is_none());
    assert_eq!(p.net_charge, -1);
}

#[test]
fn caffeine_and_atom_order_invariance() {
    let Some(rd) = rd() else { return };
    // PubChem CID 2519
    let a = check(
        rd,
        &Expect {
            smiles: "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
            inchikey: "RYYVLZVUVIJVGH-UHFFFAOYSA-N",
            formula: "C8H10N4O2",
            pubchem_mono: 194.080_375_57,
            pubchem_decimals: 8,
        },
    );
    let b = rd.from_smiles("Cn1c(=O)c2c(ncn2C)n(C)c1=O").unwrap();
    assert_eq!(a.canonical_smiles, b.canonical_smiles);
    assert_eq!(a.inchikey, b.inchikey);
    // Canonical SMILES round-trips to itself.
    let c = rd.from_smiles(&a.canonical_smiles).unwrap();
    assert_eq!(c.canonical_smiles, a.canonical_smiles);
}

#[test]
fn paclitaxel_eleven_stereocentres() {
    let Some(rd) = rd() else { return };
    // PubChem CID 36314
    let smiles = "CC1=C2[C@H](C(=O)[C@@]3([C@H](C[C@@H]4[C@]([C@H]3[C@@H]([C@@](C2(C)C)(C[C@@H]1OC(=O)[C@@H]([C@H](C5=CC=CC=C5)NC(=O)C6=CC=CC=C6)O)O)OC(=O)C7=CC=CC=C7)(CO4)OC(=O)C)O)C)OC(=O)C";
    let mol = check(
        rd,
        &Expect {
            smiles,
            inchikey: "RCINICONZNJXQF-MZXODVADSA-N",
            formula: "C47H51NO14",
            pubchem_mono: 853.330_955_30,
            pubchem_decimals: 8,
        },
    );
    let p = mol.properties().unwrap();
    let atom_labels = p.cip.iter().filter(|c| c.kind == StereoKind::Atom).count();
    assert_eq!(atom_labels, 11);
    assert_eq!(specified_atom_stereo(&mol), 11);
    assert!(
        mol.stereo
            .iter()
            .all(|s| s.specified == StereoSpecified::Specified)
    );
    assert!(
        p.cip
            .iter()
            .all(|c| matches!(c.label, CipLabel::R | CipLabel::S))
    );
    assert!((p.average_mw - 853.9).abs() < 0.05);
}

#[test]
fn butene_e_and_z() {
    let Some(rd) = rd() else { return };
    // PubChem CID 62695 (E) and CID 5287573 (Z)
    for (smiles, key, label) in [
        ("C/C=C/C", "IAQRGUVFOMOMEM-ONEGZZNKSA-N", CipLabel::E),
        ("C/C=C\\C", "IAQRGUVFOMOMEM-ARJAWSKDSA-N", CipLabel::Z),
    ] {
        let mol = check(
            rd,
            &Expect {
                smiles,
                inchikey: key,
                formula: "C4H8",
                pubchem_mono: 56.062_600_255_3,
                pubchem_decimals: 10,
            },
        );
        let p = mol.properties().unwrap();
        assert_eq!(p.cip.len(), 1);
        assert_eq!(p.cip[0].kind, StereoKind::Bond);
        assert_eq!(p.cip[0].label, label, "{smiles}");
        let db = &mol.bonds[p.cip[0].index as usize];
        assert_eq!(db.kind, BondKind::Double);
        assert!(!db.crossed);
        // Geometry agrees with the label: methyls on the same side iff Z.
        let side = |i: u32| {
            let (a, b) = (&mol.atoms[db.begin as usize], &mol.atoms[db.end as usize]);
            let p = &mol.atoms[i as usize];
            ((b.x - a.x) * (p.y - a.y) - (b.y - a.y) * (p.x - a.x)).signum()
        };
        let same_side = side(0) == side(3);
        assert_eq!(same_side, label == CipLabel::Z, "{smiles}");
    }
}

#[test]
fn unspecified_alkene_smiles_do_not_fabricate_inchikey_stereo() {
    let Some(rd) = rd() else { return };
    // Regression test: CoordGen 2D layout must never cause MolToInchi to invent /b E/Z stereo
    // on SMILES whose double-bond stereochemistry was unspecified.
    for (smiles, expected_key) in [
        ("CC=CC", "IAQRGUVFOMOMEM-UHFFFAOYSA-N"),
        ("c1ccc(C=Cc2ccccc2)cc1", "PJANXHGTPQOBST-UHFFFAOYSA-N"),
    ] {
        let mol = rd.from_smiles(smiles).unwrap();
        assert_eq!(
            mol.inchikey.as_deref(),
            Some(expected_key),
            "CoordGen fabricated InChIKey stereo for {smiles}"
        );
        assert!(mol.cip_assignments().is_empty(), "{smiles} should have no CIP labels");
    }
}

#[test]
fn deuterated_compounds() {
    let Some(rd) = rd() else { return };
    // PubChem CID 71568 (methanol-d4) and CID 71583 (chloroform-d)
    check(
        rd,
        &Expect {
            smiles: "[2H]C([2H])([2H])O[2H]",
            inchikey: "OKKJLVBELUTLKV-MZCSYVLQSA-N",
            formula: "CD4O",
            pubchem_mono: 36.051_321_730,
            pubchem_decimals: 9,
        },
    );
    let cdcl3 = check(
        rd,
        &Expect {
            smiles: "[2H]C(Cl)(Cl)Cl",
            inchikey: "HEDRZPFGACZZDS-MICDWDOJSA-N",
            formula: "CDCl3",
            pubchem_mono: 118.920_660,
            pubchem_decimals: 6,
        },
    );
    // Isotope-labelled atoms use their nuclide mass in the average MW too.
    let p = cdcl3.properties().unwrap();
    let d = mass::nuclide_mass(1, 2).unwrap();
    let expected = 12.011 + d + 3.0 * 35.45;
    assert!(
        (p.average_mw - expected).abs() < 1e-9,
        "{} vs {expected}",
        p.average_mw
    );
    // 13C label.
    let m = rd.from_smiles("[13CH4]").unwrap();
    assert_eq!(m.composition().hill_formula(), "[13C]H4");
    let mono = m.composition().monoisotopic_mass().unwrap();
    let expect = mass::nuclide_mass(6, 13).unwrap() + 4.0 * mass::nuclide_mass(1, 1).unwrap();
    assert!((mono - expect).abs() < 1e-12);
}

#[test]
fn salts() {
    let Some(rd) = rd() else { return };
    // PubChem CID 31372 (sodium acetate)
    let naoac = check(
        rd,
        &Expect {
            smiles: "CC(=O)[O-].[Na+]",
            inchikey: "VMHLLURERBWHNL-UHFFFAOYSA-M",
            formula: "C2H3NaO2",
            pubchem_mono: 82.003_073_62,
            pubchem_decimals: 8,
        },
    );
    assert_eq!(naoac.num_fragments, 2);
    assert_eq!(naoac.net_charge, 0);
    // PubChem CID 63009 (sertraline hydrochloride, (1S,4S))
    let sert = check(
        rd,
        &Expect {
            smiles: "CN[C@H]1CC[C@H](C2=CC=CC=C12)C3=CC(=C(C=C3)Cl)Cl.Cl",
            inchikey: "BLFQGGGGFNSJKA-XHXSRVRCSA-N",
            formula: "C17H18Cl3N",
            pubchem_mono: 341.050_483,
            pubchem_decimals: 6,
        },
    );
    assert_eq!(sert.num_fragments, 2);
    let labels: Vec<_> = sert
        .cip_assignments()
        .into_iter()
        .map(|c| c.label)
        .collect();
    assert_eq!(labels, vec![CipLabel::S, CipLabel::S]);
}

#[test]
fn l_alanine_is_s() {
    let Some(rd) = rd() else { return };
    // PubChem CID 5950
    let mol = check(
        rd,
        &Expect {
            smiles: "C[C@@H](C(=O)O)N",
            inchikey: "QNAYBMKLOCPYGJ-REOHCLBHSA-N",
            formula: "C3H7NO2",
            pubchem_mono: 89.047_678_466,
            pubchem_decimals: 9,
        },
    );
    assert_eq!(mol.atom_cip(1), Some(&CipLabel::S));
}

/// Rewrites the coordinates of every V3000 atom line with `f(x, y)`.
fn map_v3000_coords(molblock: &str, f: impl Fn(f64, f64) -> (f64, f64)) -> String {
    let mut in_atoms = false;
    let mut out = String::new();
    for line in molblock.lines() {
        if line.starts_with("M  V30 BEGIN ATOM") {
            in_atoms = true;
        } else if line.starts_with("M  V30 END ATOM") {
            in_atoms = false;
        } else if in_atoms {
            let mut tok: Vec<String> = line.split_whitespace().map(str::to_owned).collect();
            // M V30 idx El x y z aamap ...
            let x: f64 = tok[4].parse().unwrap();
            let y: f64 = tok[5].parse().unwrap();
            let (nx, ny) = f(x, y);
            tok[4] = format!("{nx:.6}");
            tok[5] = format!("{ny:.6}");
            out.push_str(&tok.join(" ").replacen("M V30", "M  V30", 1));
            out.push('\n');
            continue;
        }
        out.push_str(line);
        out.push('\n');
    }
    out
}

#[test]
fn molblock_properties_clean_2d_and_mirror_parity() {
    let Some(rd) = rd() else { return };
    let r = rd.from_smiles("C[C@H](C1=CC=C(C=C1)CC(C)C)C(=O)O").unwrap(); // (R)
    let centre = r.cip_assignments()[0].index as usize;

    // Properties keep the input geometry and stereo.
    let p = rd.properties_from_molblock(&r.molblock_v3000).unwrap();
    assert_eq!(p.layout, Layout::Input);
    assert_eq!(p.inchikey, r.inchikey);
    assert_eq!(p.atom_cip(centre), Some(&CipLabel::R));
    assert_eq!(p.atoms.len(), r.atoms.len());
    for (a, b) in p.atoms.iter().zip(&r.atoms) {
        assert!((a.x - b.x).abs() < 1e-5 && (a.y - b.y).abs() < 1e-5);
    }

    // Clean-up of a scaled + translated drawing: unit bond lengths, same stereo, same order.
    let messy = map_v3000_coords(&r.molblock_v3000, |x, y| (3.7 * x + 11.0, 3.7 * y - 4.0));
    let c = rd.clean_2d_molblock(&messy).unwrap();
    assert_eq!(c.layout, Layout::Coordgen);
    assert_eq!(c.inchikey, r.inchikey);
    assert_eq!(c.atom_cip(centre), Some(&CipLabel::R));
    let symbols = |m: &Molecule2D| m.atoms.iter().map(|a| a.symbol.clone()).collect::<Vec<_>>();
    assert_eq!(symbols(&c), symbols(&r));
    assert_sane_layout(&c, "clean_2d(ibuprofen x3.7)");

    // Mirror image (x -> -x) with the same wedges is the enantiomer: R -> S.
    let mirrored = map_v3000_coords(&r.molblock_v3000, |x, y| (-x, y));
    let s = rd.properties_from_molblock(&mirrored).unwrap();
    assert_eq!(s.atom_cip(centre), Some(&CipLabel::S));
    assert_eq!(s.inchikey.as_deref(), Some("HEFNNWSXXWATRW-JTQLQIEISA-N"));
}

#[test]
fn errors_are_typed_and_never_crash() {
    let Some(rd) = rd() else { return };
    let code = |r: Result<Molecule2D, BridgeError>| match r {
        Err(BridgeError::Native { code, message }) => {
            assert!(!message.is_empty());
            Some(code)
        }
        Err(BridgeError::InvalidInput(_)) => None,
        other => panic!("expected an error, got {other:?}"),
    };
    assert_eq!(code(rd.from_smiles("C1CC(")), Some(StatusCode::Parse));
    assert_eq!(code(rd.from_smiles("")), Some(StatusCode::InvalidArgument));
    assert_eq!(
        code(rd.from_smiles("C[N](C)(C)(C)(C)C")),
        Some(StatusCode::Chemistry)
    );
    assert_eq!(code(rd.from_smiles("c1cccc1")), Some(StatusCode::Chemistry));
    assert_eq!(code(rd.from_smiles("C\0C")), None);
    assert_eq!(
        code(rd.properties_from_molblock("not a molblock")),
        Some(StatusCode::Parse)
    );
    // Still healthy afterwards.
    assert!(rd.from_smiles("CCO").is_ok());
}

#[test]
fn coords_fast_path_matches_json() {
    let Some(rd) = rd() else { return };
    let xy = rd.smiles_coords("c1ccccc1O").unwrap();
    let mol = rd.from_smiles("c1ccccc1O").unwrap();
    assert_eq!(xy.len(), 7);
    for (p, a) in xy.iter().zip(&mol.atoms) {
        assert!((f64::from(p[0]) - a.x).abs() < 1e-4 && (f64::from(p[1]) - a.y).abs() < 1e-4);
    }
}

#[test]
fn concurrent_calls_are_consistent() {
    let Some(rd) = rd() else { return };
    let inputs: Arc<Vec<&str>> = Arc::new(vec![
        "CC(=O)Oc1ccccc1C(=O)O",
        "C[C@@H](C1=CC=C(C=C1)CC(C)C)C(=O)O",
        "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
        "C/C=C\\C",
    ]);
    let expected: Vec<_> = inputs
        .iter()
        .map(|s| rd.from_smiles(s).unwrap().inchikey)
        .collect();
    let handles: Vec<_> = (0..8)
        .map(|t| {
            let inputs = Arc::clone(&inputs);
            std::thread::spawn(move || {
                let rd = chem_rdkit_bridge::bridge().unwrap();
                (0..10)
                    .map(|i| {
                        let k = (t + i) % inputs.len();
                        (k, rd.from_smiles(inputs[k]).unwrap().inchikey)
                    })
                    .collect::<Vec<_>>()
            })
        })
        .collect();
    for h in handles {
        for (k, key) in h.join().unwrap() {
            assert_eq!(key, expected[k]);
        }
    }
}

#[test]
fn zero_heavy_atom_hydrogen_species_produce_finite_coords_and_exact_inchikey() {
    let Some(rd) = rd() else { return };
    // PubChem CID 783 (H2, `[HH]`) and CID 1038 (H+, `[H+]`) — CoordGen can emit NaN on
    // 0-heavy-atom species; `chem_bridge.cpp` must sanitize to finite 2D coordinates.
    for (smiles, want_ik, want_formula) in [
        ("[HH]", "UFHFLCQGNIYNRP-UHFFFAOYSA-N", "H2"),
        ("[H+]", "GPRLSGONYQIRFK-UHFFFAOYSA-N", "H+"),
    ] {
        let mol = rd
            .from_smiles(smiles)
            .unwrap_or_else(|e| panic!("from_smiles({smiles}) failed: {e}"));
        assert_eq!(mol.inchikey.as_deref(), Some(want_ik), "{smiles}");
        let props = mol.properties().unwrap();
        assert_eq!(props.hill_formula, want_formula, "{smiles}");
        assert!(!mol.atoms.is_empty(), "{smiles}");
        for a in &mol.atoms {
            assert!(a.x.is_finite() && a.y.is_finite(), "{smiles}: non-finite coord");
        }
    }
}

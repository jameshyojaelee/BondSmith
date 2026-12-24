//! Adversarial red-team regression tests for `chem-rdkit-bridge` + `libchem_rdkit`.
//!
//! Every native call runs on a watchdog thread so a non-terminating layout fails the test
//! instead of hanging CI. Skipped (with a message) when the library is unavailable, unless
//! `BONDSMITH_REQUIRE_RDKIT=1`.

use std::sync::mpsc;
use std::thread;
use std::time::Duration;

use chem_rdkit_bridge::{BridgeError, Layout, Molecule2D, RdkitBridge, StatusCode};

const WATCHDOG: Duration = Duration::from_secs(20);

fn rd() -> Option<&'static RdkitBridge> {
    match chem_rdkit_bridge::bridge() {
        Ok(b) => Some(b),
        Err(e) => {
            assert!(
                std::env::var("BONDSMITH_REQUIRE_RDKIT").as_deref() != Ok("1"),
                "BONDSMITH_REQUIRE_RDKIT=1 but libchem_rdkit is unavailable: {e}"
            );
            eprintln!("SKIPPED (libchem_rdkit unavailable): {e}");
            None
        }
    }
}

/// Runs `f` on a helper thread and panics if it does not finish within [`WATCHDOG`].
fn bounded<T: Send + 'static>(what: &str, f: impl FnOnce() -> T + Send + 'static) -> T {
    let (tx, rx) = mpsc::channel();
    thread::spawn(move || {
        let _ = tx.send(f());
    });
    rx.recv_timeout(WATCHDOG)
        .unwrap_or_else(|_| panic!("{what}: native call did not return within {WATCHDOG:?} (hang)"))
}

fn smiles(rd: &'static RdkitBridge, s: &str) -> Result<Molecule2D, BridgeError> {
    let owned = s.to_owned();
    bounded(
        &format!("from_smiles({})", &s[..s.len().min(40)]),
        move || rd.from_smiles(&owned),
    )
}

fn assert_sane_geometry(tag: &str, m: &Molecule2D) {
    assert!(
        m.atoms.iter().all(|a| a.x.is_finite() && a.y.is_finite()),
        "{tag}: non-finite coords"
    );
    for b in &m.bonds {
        let (a0, a1) = (&m.atoms[b.begin as usize], &m.atoms[b.end as usize]);
        let d = (a1.x - a0.x).hypot(a1.y - a0.y);
        assert!(d > 0.05, "{tag}: degenerate bond {} length {d}", b.idx);
    }
}

#[test]
fn invalid_smiles_return_typed_errors() {
    let Some(rd) = rd() else { return };
    let cases: &[(&str, StatusCode)] = &[
        ("", StatusCode::InvalidArgument),
        ("C((((", StatusCode::Parse),
        ("C1CC", StatusCode::Parse),
        ("c1ccccc", StatusCode::Parse),
        ("C(C)(C)(C)(C)C", StatusCode::Chemistry),
    ];
    for &(s, want) in cases {
        match smiles(rd, s) {
            Err(BridgeError::Native { code, .. }) => assert_eq!(code, want, "{s:?}"),
            other => panic!("{s:?}: expected native {want:?}, got {other:?}"),
        }
    }
    // Interior NUL is rejected on the Rust side before crossing the FFI boundary.
    assert!(matches!(
        smiles(rd, "CC\0O"),
        Err(BridgeError::InvalidInput(_))
    ));
    assert!(matches!(
        rd.smiles_coords("C\0"),
        Err(BridgeError::InvalidInput(_))
    ));
}

#[test]
fn isolated_atoms_ions_and_radicals_have_finite_coordinates() {
    let Some(rd) = rd() else { return };
    for s in [
        "[Na+]",
        "[Fe+2]",
        "[He]",
        "[H-]",
        "[HH]",
        "[H+]",
        "[CH3]",
        "[2H][2H]",
        "*",
        "[Na+].[Cl-]",
        "O.O.O",
    ] {
        let m = smiles(rd, s).unwrap_or_else(|e| panic!("{s}: {e}"));
        assert!(!m.atoms.is_empty(), "{s}");
        assert!(
            m.atoms.iter().all(|a| a.x.is_finite() && a.y.is_finite()),
            "{s}: non-finite coords"
        );
    }
}

/// RED-TEAM P1: CoordGen's macrocycle builder never returned on plain carbocycles with 37 or
/// more ring atoms (`C1CCC...C1`), while holding the global layout mutex, so a single pasted
/// SMILES (or "Clean 2D" on a drawn macrocycle) froze every later RDKit call in the app.
/// Large macrocycles must now lay out promptly via the RDKit depictor.
#[test]
fn large_macrocycles_lay_out_promptly_with_honest_layout_tag() {
    let Some(rd) = rd() else { return };
    for k in [28usize, 30, 31, 32, 33, 36, 37, 40, 60, 120] {
        let s = format!("C1{}C1", "C".repeat(k - 2));
        let m = smiles(rd, &s).unwrap_or_else(|e| panic!("ring{k}: {e}"));
        assert_eq!(m.atoms.len(), k);
        let want = if k > 30 {
            Layout::RdkitDepictor
        } else {
            Layout::Coordgen
        };
        assert_eq!(m.layout, want, "ring{k}");
        assert_sane_geometry(&format!("ring{k}"), &m);

        let s2 = s.clone();
        let coords = bounded(&format!("smiles_coords(ring{k})"), move || {
            rd.smiles_coords(&s2)
        })
        .unwrap();
        assert_eq!(coords.len(), k);
        assert!(coords.iter().flatten().all(|v| v.is_finite()));

        // Clean 2D of the generated molblock must not hang either.
        let mb = m.molblock_v3000.clone();
        let cleaned = bounded(&format!("clean_2d(ring{k})"), move || {
            rd.clean_2d_molblock(&mb)
        })
        .unwrap_or_else(|e| panic!("clean ring{k}: {e}"));
        assert_eq!(cleaned.layout, want, "clean ring{k}");
    }
    // Substituted / hetero macrocycle that previously also hung (C40 with one substituent).
    let s = format!("C1(C){}C1", "C".repeat(38));
    let m = smiles(rd, &s).unwrap();
    assert_eq!(m.layout, Layout::RdkitDepictor);
    assert_sane_geometry("ring40-sub", &m);
}

#[test]
fn giant_peptide_and_bridged_polycycles() {
    let Some(rd) = rd() else { return };
    let peptide = format!("N{}O", "CC(=O)N".repeat(50)); // 150+ heavy atoms
    for (tag, s) in [
        ("peptide", peptide.as_str()),
        ("adamantane", "C1C2CC3CC1CC(C2)C3"),
        ("cubane", "C12C3C4C1C5C2C3C45"),
        ("norbornene", "C1=CC2CCC1C2"),
    ] {
        let m = smiles(rd, s).unwrap_or_else(|e| panic!("{tag}: {e}"));
        assert_eq!(m.layout, Layout::Coordgen, "{tag}");
        assert_sane_geometry(tag, &m);
    }
}

#[test]
fn corrupted_and_degenerate_molblocks_never_crash() {
    let Some(rd) = rd() else { return };
    let good = smiles(rd, "CC(=O)O").unwrap().molblock_v3000;
    let mut cases: Vec<String> = vec![
        String::new(),
        "\n\n\n".to_owned(),
        "garbage".to_owned(),
        good.replace("M  V30 END ATOM", ""),
        good.replace("M  END", ""),
        good.replace("COUNTS 4 3", "COUNTS 400 300"),
        good.replace("COUNTS 4 3", "COUNTS -1 -1"),
        good.lines().take(8).collect::<Vec<_>>().join("\n"),
    ];
    for cut in (0..good.len()).step_by(37) {
        cases.push(good[..cut].to_owned());
    }
    for (i, mb) in cases.into_iter().enumerate() {
        let a = mb.clone();
        let _ = bounded(&format!("clean_2d case {i}"), move || {
            rd.clean_2d_molblock(&a)
        });
        let _ = bounded(&format!("props case {i}"), move || {
            rd.properties_from_molblock(&mb)
        });
    }
    // Single-atom molblock: clean and props both succeed with finite coordinates.
    let single = smiles(rd, "[Na+]").unwrap().molblock_v3000;
    let c = rd.clean_2d_molblock(&single).expect("single-atom clean");
    assert!(c.atoms[0].x.is_finite() && c.atoms[0].y.is_finite());
    assert!(rd.properties_from_molblock(&single).is_ok());
}

#[test]
fn concurrent_sixteen_thread_stress_including_macrocycles() {
    let Some(rd) = rd() else { return };
    let inputs: Vec<String> = vec![
        "CC(=O)Oc1ccccc1C(=O)O".to_owned(),
        format!("C1{}C1", "C".repeat(48)),
        "C[C@H](N)C(=O)O".to_owned(),
        "[Na+].[Cl-]".to_owned(),
        "C1C2CC3CC1CC(C2)C3".to_owned(),
        "C((((".to_owned(),
        format!("N{}O", "CC(=O)N".repeat(20)),
        "F/C=C/F".to_owned(),
    ];
    let handles: Vec<_> = (0..16)
        .map(|t| {
            let inputs = inputs.clone();
            thread::spawn(move || {
                for round in 0..6 {
                    let s = &inputs[(t + round) % inputs.len()];
                    let r = rd.from_smiles(s);
                    if s == "C((((" {
                        assert!(r.is_err());
                    } else {
                        let m = r.unwrap_or_else(|e| panic!("{s}: {e}"));
                        assert!(m.atoms.iter().all(|a| a.x.is_finite() && a.y.is_finite()));
                    }
                }
            })
        })
        .collect();
    bounded("16-thread stress", move || {
        for h in handles {
            h.join().expect("stress thread panicked");
        }
    });
}

#[test]
fn huge_v3000_coordinates_format_without_integer_overflow() {
    let Some(rd) = rd() else { return };
    let mb = "\
huge-coords
     RDKit          2D

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 2 1 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 1000000000000000.0 -1000000000000000.0 0.0 0
M  V30 2 O 1000000000000001.5 -1000000000000000.0 0.0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 END BOND
M  V30 END CTAB
M  END
";
    let m = rd
        .properties_from_molblock(mb)
        .expect("1e15 V3000 coords must format cleanly without overflow");
    assert_eq!(m.atoms.len(), 2);
    assert!((m.atoms[0].x - 1.0e15).abs() < 1.0, "x={}", m.atoms[0].x);
    assert!((m.atoms[0].y - (-1.0e15)).abs() < 1.0, "y={}", m.atoms[0].y);
}

/// RED-09 P1: Concurrent `embed_conformers_etkdg` and `from_smiles` (CIPLabeler) calls
/// must be race-free across RDKit globals (`ControlCHandler`, `RDLog::LogStateSetter`,
/// `MolAlign::details::symmetrizeTerminalAtoms`) and produce valid deterministic ensembles.
#[test]
fn concurrent_native_etkdg_and_from_smiles_stress() {
    let Some(rd) = rd() else { return };
    if !rd.has_etkdg_conformers() {
        assert!(
            std::env::var("BONDSMITH_REQUIRE_RDKIT").as_deref() != Ok("1"),
            "BONDSMITH_REQUIRE_RDKIT=1 but libchem_rdkit lacks chem_bridge_embed_conformers_json"
        );
        return;
    }

    let embed_inputs = [
        "CCCC",
        "CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O",
        "C[C@H]1CCCC[C@@H]1C",
        "OB(O)c1ccccc1",
    ];
    let smiles_inputs = [
        "CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O",
        "C[C@H](N)C(=O)O",
        "F/C=C/F",
        "CC(=O)Oc1ccccc1C(=O)O",
    ];

    let mut handles = Vec::new();
    for t in 0..8usize {
        handles.push(thread::spawn(move || {
            for round in 0..3usize {
                let s = embed_inputs[(t + round) % embed_inputs.len()];
                let seed = if round == 0 { 0 } else { (t as u32) + 1 };
                let json = rd
                    .embed_conformers_etkdg(s, 6, seed, true)
                    .unwrap_or_else(|e| panic!("thread {t} embed({s}): {e}"))
                    .expect("native symbol available");
                let ens = chem_rdkit_bridge::conformer_etkdg::parse_native_conformer_json(s, &json)
                    .unwrap_or_else(|e| panic!("thread {t} parse({s}): {e}"));
                assert!(!ens.conformers.is_empty(), "thread {t} {s}: empty ensemble");
                for conf in &ens.conformers {
                    assert!(
                        conf.atoms
                            .iter()
                            .all(|a| a.x.is_finite() && a.y.is_finite() && a.z.is_finite()),
                        "thread {t} {s}: non-finite 3D coords"
                    );
                }
            }
        }));
    }
    for t in 0..4usize {
        handles.push(thread::spawn(move || {
            for round in 0..6usize {
                let s = smiles_inputs[(t + round) % smiles_inputs.len()];
                let m = rd
                    .from_smiles(s)
                    .unwrap_or_else(|e| panic!("2D thread {t} ({s}): {e}"));
                assert!(m.atoms.iter().all(|a| a.x.is_finite() && a.y.is_finite()));
            }
        }));
    }

    bounded("concurrent native ETKDG + CIP stress", move || {
        for h in handles {
            h.join().expect("concurrent native thread panicked");
        }
    });
}

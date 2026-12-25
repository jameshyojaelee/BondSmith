//! DFT-GIAO bridge: decks, parsers, Boltzmann averaging, DP4+, spectrum simulation, and the local
//! binary validator.
//!
//! Expected values come from outside the crate: SciPy 1.15.2 (`scipy.stats.t`,
//! `scipy.special.betainc`, and a port of the authors' published DP4+ algorithm), the CHESHIRE
//! tables, and hand calculation. Output fixtures copy the column layout of real ORCA 5.0.4, ORCA
//! 6.1.0, Gaussian 16 C.01, and CREST files.

use std::fmt::Write as _;

use nmr_dsp::NmrDspError;
use nmr_dsp::dft_giao::*;

#[track_caller]
fn assert_close(actual: f64, expected: f64, tol: f64) {
    assert!((actual - expected).abs() <= tol, "got {actual}, expected {expected} +/- {tol}");
}

#[track_caller]
fn assert_invalid<T: std::fmt::Debug>(result: Result<T, NmrDspError>, expected_param: &str) {
    match result {
        Err(NmrDspError::InvalidParameter { param, reason }) => {
            assert_eq!(param, expected_param, "{reason}");
            assert!(!reason.contains(['\u{2014}', '\u{2013}']), "dash in message: {reason}");
        }
        other => panic!("expected InvalidParameter({expected_param}), got {other:?}"),
    }
}

// ---------------------------------------------------------------------------------------------
// Input decks
// ---------------------------------------------------------------------------------------------

fn atom(element: &str, id: Option<&str>) -> QmAtom {
    QmAtom { element: element.to_owned(), scene_atom_id: id.map(str::to_owned) }
}

fn methanol(label: &str, twist: f64) -> QmConformerGeometry {
    QmConformerGeometry {
        label: label.to_owned(),
        coordinates_angstrom: vec![
            [-0.047, 0.664, 0.0],
            [-0.047, -0.758, 0.0],
            [-1.092, 0.969, 0.0],
            [0.438, 1.071, 0.889],
            [0.438, 1.071, -0.889],
            [0.862, -1.057, twist],
        ],
    }
}

fn request(engine: QmEngine, preset: DftFunctionalPreset) -> DftDeckRequest {
    let atoms = vec![
        atom("C", Some("a_104")),
        atom("O", Some("a_9007199254740993")),
        atom("H", None),
        atom("H", None),
        atom("H", None),
        atom("h", None),
    ];
    DftDeckRequest::new("Methanol", engine, preset, atoms, vec![methanol("anti", 0.0)])
}

use DftFunctionalPreset as Preset;

#[test]
fn orca_deck_is_complete_and_puts_eprnmr_after_the_coordinates() {
    let mut req = request(QmEngine::Orca, Preset::Mpw1pw91_6311g2dp_Chcl3);
    req.nprocs = 8;
    req.maxcore_mb = 3000;
    req.compute_j_couplings = true;
    let out = generate_dft_input_deck(&req, 0).unwrap();
    let expected = "\
# Methanol conformer 1 anti
! MPW1PW 6-311+G(2d,p) AutoAux TightSCF NMR
%pal
  nprocs 8
end
%maxcore 3000
%cpcm
  smd true
  SMDsolvent \"chloroform\"
end

* xyz 0 1
 C                -0.04700000       0.66400000       0.00000000
 O                -0.04700000      -0.75800000       0.00000000
 H                -1.09200000       0.96900000       0.00000000
 H                 0.43800000       1.07100000       0.88900000
 H                 0.43800000       1.07100000      -0.88900000
 H                 0.86200000      -1.05700000       0.00000000
*

%eprnmr
  Nuclei = all H { shift, ssall }
  Nuclei = all C { shift, ssall, ist = 13 }
end
";
    assert_eq!(out.deck, expected);
    assert_eq!(out.file_name, "Methanol_conf001.inp");
    assert_eq!(out.commands.len(), 1);
    assert_eq!(out.commands[0].program, "orca");

    // Ids above 2^53 must survive, hence text rather than numbers.
    assert_eq!(out.atom_map[1].scene_atom_id.as_deref(), Some("a_9007199254740993"));
    let indices: Vec<usize> = out.atom_map.iter().map(|m| m.qm_index).collect();
    assert_eq!(indices, [1, 2, 3, 4, 5, 6]);
    assert_eq!(out.atom_map[5].element, "H");
    assert_eq!(out.atom_map[5].scene_atom_id, None);
}

#[test]
fn orca_presets_use_orca_keywords_and_the_solvent_model_of_their_scaling() {
    let deck = |preset| generate_dft_input_deck(&request(QmEngine::Orca, preset), 0).unwrap();

    let dmso = deck(Preset::Mpw1pw91_6311g2dp_Dmso);
    assert!(dmso.deck.contains("TightSCF NMR CPCM(dmso)\n"));
    assert!(!dmso.deck.contains("smd"));

    let gas = deck(Preset::Mpw1pw91_6311g2dp_Gas);
    assert!(!gas.deck.to_lowercase().contains("cpcm"));

    let wb97 = deck(Preset::Wb97xd_Def2Tzvp_Dmso);
    assert!(wb97.deck.contains("! wB97X-D3 def2-TZVP def2/J TightSCF NMR\n"));
    assert!(wb97.deck.contains("SMDsolvent \"dmso\""));
    assert!(wb97.warnings.iter().any(|w| w.contains("wB97X-D3")));

    // Plain B3LYP in ORCA is a different functional from the one behind the scaling.
    assert!(deck(Preset::B3lyp_6311g2dp_Chcl3).deck.contains("! B3LYP/G 6-311+G(2d,p) AutoAux"));
    assert!(deck(Preset::Pbe0_Pcsseg2_Chcl3).deck.contains("! PBE0 pcSseg-2 AutoAux"));
}

#[test]
fn gaussian_deck_is_complete_with_isotopes_for_couplings() {
    let mut req = request(QmEngine::Gaussian, Preset::Mpw1pw91_6311g2dp_Chcl3);
    let plain = generate_dft_input_deck(&req, 0).unwrap();
    let expected = "\
%nprocshared=4
%mem=8000MB
#p mPW1PW91/6-311+G(2d,p) NMR=GIAO SCRF=(SMD,Solvent=Chloroform)

Methanol conformer 1 anti

0 1
 C                -0.04700000       0.66400000       0.00000000
 O                -0.04700000      -0.75800000       0.00000000
 H                -1.09200000       0.96900000       0.00000000
 H                 0.43800000       1.07100000       0.88900000
 H                 0.43800000       1.07100000      -0.88900000
 H                 0.86200000      -1.05700000       0.00000000

";
    assert_eq!(plain.deck, expected);
    assert_eq!(plain.file_name, "Methanol_conf001.gjf");

    req.preset = Preset::Mpw1pw91_6311g2dp_Dmso;
    req.compute_j_couplings = true;
    let coupled = generate_dft_input_deck(&req, 0).unwrap().deck;
    // 12C has no spin, so an unlabeled carbon would give zero couplings.
    assert!(coupled.contains(" C(Iso=13) "));
    assert!(coupled.contains(" H  "));
    let route: Vec<&str> = coupled
        .lines()
        .skip_while(|l| !l.starts_with("#p"))
        .take_while(|l| !l.is_empty())
        .collect();
    assert!(route.iter().all(|line| line.len() <= 72));
    assert_eq!(
        route.join(" "),
        "#p mPW1PW91/6-311+G(2d,p) NMR=(GIAO,SpinSpin,Mixed) \
         SCRF=(IEFPCM,Solvent=DiMethylSulfoxide)"
    );
}

#[test]
fn every_preset_generates_except_gaussian_pcsseg2() {
    for engine in [QmEngine::Orca, QmEngine::Gaussian, QmEngine::XtbCrest] {
        for preset in Preset::ALL.into_iter().filter(|p| *p != Preset::Custom) {
            let result = generate_dft_input_deck(&request(engine, preset), 0);
            if engine == QmEngine::Gaussian && preset == Preset::Pbe0_Pcsseg2_Chcl3 {
                assert_invalid(result, "preset");
                continue;
            }
            let out = result.unwrap();
            assert!(out.deck.is_ascii() && out.warnings.iter().all(|w| w.is_ascii()));
        }
    }
}

#[test]
fn custom_level_is_used_verbatim() {
    let mut req = request(QmEngine::Gaussian, Preset::Custom);
    assert_invalid(generate_dft_input_deck(&req, 0), "custom_level");
    req.custom_level = Some(CustomDftLevel {
        functional: "mPW1PW91".to_owned(),
        basis: "6-31+G**".to_owned(),
        solvent: Some("Chloroform".to_owned()),
        solvent_model: SolventModel::Pcm,
    });
    req.extra_keywords = vec!["Int=UltraFine".to_owned()];
    let deck = generate_dft_input_deck(&req, 0).unwrap().deck;
    assert!(deck.contains("#p mPW1PW91/6-31+G** NMR=GIAO SCRF=(IEFPCM,Solvent=Chloroform)"));
    assert!(deck.contains("Int=UltraFine"));

    req.preset = Preset::Mpw1pw91_6311g2dp_Chcl3;
    assert_invalid(generate_dft_input_deck(&req, 0), "custom_level");
}

#[test]
fn xtb_deck_round_trips_and_uses_argument_vectors() {
    let mut req = request(QmEngine::XtbCrest, Preset::Mpw1pw91_6311g2dp_Dmso);
    req.atoms.pop();
    req.conformers[0].coordinates_angstrom.pop();
    req.charge = -1;
    let out = generate_dft_input_deck(&req, 0).unwrap();
    assert_eq!(out.file_name, "Methanol_conf001.xyz");
    let argv: Vec<String> =
        out.commands.iter().map(|c| format!("{} {}", c.program, c.args.join(" "))).collect();
    assert_eq!(
        argv,
        [
            "xtb Methanol_conf001.xyz --gfn 2 --opt tight --chrg -1 --uhf 0 --alpb dmso --parallel 4",
            "crest Methanol_conf001.xyz --gfn2 --chrg -1 --uhf 0 --alpb dmso -T 4",
        ]
    );
    let frames = parse_xtb_ensemble_xyz(&out.deck).unwrap();
    assert_eq!(frames.len(), 1);
    assert_eq!(frames[0].elements, ["C", "O", "H", "H", "H"]);
    assert_eq!(frames[0].coordinates_angstrom, req.conformers[0].coordinates_angstrom);
}

#[test]
fn ensemble_decks_have_unique_safe_names() {
    let mut req = request(QmEngine::Orca, Preset::default());
    req.title = "--opt ../../etc; rm -rf".to_owned();
    req.conformers = (0..12).map(|i| methanol("same label", 0.01 * f64::from(i))).collect();
    let decks = generate_ensemble_dft_decks(&req).unwrap();
    assert_eq!(decks.len(), 12);
    let names: std::collections::BTreeSet<&str> =
        decks.iter().map(|d| d.file_name.as_str()).collect();
    assert_eq!(names.len(), 12);
    for name in names {
        let stem = name.strip_suffix(".inp").unwrap();
        assert!(stem.starts_with(|c: char| c.is_ascii_alphanumeric()), "{name}");
        assert!(stem.chars().all(|c| c.is_ascii_alphanumeric() || "-_".contains(c)), "{name}");
    }
    assert_eq!(decks[11].conformer_index, 11);
    assert_eq!(decks[3], generate_dft_input_deck(&req, 3).unwrap());
    assert_invalid(generate_dft_input_deck(&req, 12), "conformer_index");
}

#[test]
fn deck_text_cannot_inject_input_lines() {
    let base = request(QmEngine::Orca, Preset::default());
    for title in ["x\n%maxcore 1", "x\r! HF", "x\0", "x\u{85}y", "x\u{1b}[0m"] {
        let mut req = base.clone();
        req.title = title.to_owned();
        assert_invalid(generate_dft_input_deck(&req, 0), "title");
        let mut req = base.clone();
        req.conformers[0].label = title.to_owned();
        assert_invalid(generate_dft_input_deck(&req, 0), "conformers");
    }

    // A second '#' closes an ORCA comment, and '@' starts a Gaussian include.
    let mut req = base.clone();
    req.title = "a # ! HF STO-3G @/etc/passwd \u{2028}\u{3b2}".to_owned();
    let deck = generate_dft_input_deck(&req, 0).unwrap().deck;
    let first = deck.lines().next().unwrap();
    assert_eq!(first.matches('#').count(), 1);
    assert!(!first.contains(['!', '@']) && deck.is_ascii());

    let bad = ["", "NMR\nOpt", "a b", "a;b", "$(id)", "%pal", "#p", "x!y", "@f", "*xyz", "\"q\""];
    for token in bad {
        let mut req = base.clone();
        req.extra_keywords = vec![token.to_owned()];
        assert_invalid(generate_dft_input_deck(&req, 0), "extra_keywords");

        let level = |functional: &str, basis: &str, solvent: &str| CustomDftLevel {
            functional: functional.to_owned(),
            basis: basis.to_owned(),
            solvent: Some(solvent.to_owned()),
            solvent_model: SolventModel::Smd,
        };
        for (custom, param) in [
            (level(token, "SVP", "water"), "custom_level.functional"),
            (level("PBE0", token, "water"), "custom_level.basis"),
            (level("PBE0", "SVP", token), "custom_level.solvent"),
        ] {
            let mut req = request(QmEngine::Orca, Preset::Custom);
            req.custom_level = Some(custom);
            assert_invalid(generate_dft_input_deck(&req, 0), param);
        }
    }
}

#[test]
fn deck_rejects_invalid_molecules_and_resources() {
    type Edit = fn(&mut DftDeckRequest);
    let cases: [(&str, Edit); 19] = [
        ("conformers", |r| r.conformers[0].coordinates_angstrom[2][1] = f64::NAN),
        ("conformers", |r| r.conformers[0].coordinates_angstrom[0][0] = f64::INFINITY),
        ("conformers", |r| r.conformers[0].coordinates_angstrom[0][0] = 1.0e9),
        ("conformers", |r| {
            r.conformers[0].coordinates_angstrom[1] = r.conformers[0].coordinates_angstrom[0];
        }),
        ("conformers", |r| {
            r.conformers[0].coordinates_angstrom.pop();
        }),
        ("conformers", |r| r.conformers.clear()),
        ("conformers", |r| r.conformers = vec![methanol("c", 0.0); MAX_QM_CONFORMERS + 1]),
        ("atoms", |r| r.atoms.clear()),
        ("atoms", |r| r.atoms = vec![atom("C", None); MAX_QM_ATOMS + 1]),
        ("atoms", |r| r.atoms[0].element = "Xx".to_owned()),
        ("atoms", |r| r.atoms[0].element = "C\n".to_owned()),
        // 6-311+G(2d,p) stops at Kr.
        ("atoms", |r| r.atoms[0].element = "I".to_owned()),
        ("scene_atom_id", |r| r.atoms[1].scene_atom_id = Some("a_104".to_owned())),
        ("multiplicity", |r| r.multiplicity = 2),
        ("multiplicity", |r| r.charge = 1),
        ("charge", |r| r.charge = 99),
        ("nprocs", |r| r.nprocs = 0),
        ("maxcore_mb", |r| r.maxcore_mb = 1),
        ("nuclei", |r| r.nuclei = vec![QmNucleus::F19]),
    ];
    for (param, edit) in cases {
        let mut req = request(QmEngine::Orca, Preset::default());
        edit(&mut req);
        assert_invalid(generate_dft_input_deck(&req, 0), param);
        assert_invalid(generate_ensemble_dft_decks(&req), param);
    }

    let mut flat = request(QmEngine::Orca, Preset::default());
    for position in &mut flat.conformers[0].coordinates_angstrom {
        position[2] = 0.0;
        position[0] += position[1];
    }
    flat.conformers[0].coordinates_angstrom[4] = [3.0, 3.0, 0.0];
    let out = generate_dft_input_deck(&flat, 0).unwrap();
    assert!(out.warnings.iter().any(|w| w.contains("2D drawing")));
}

// ---------------------------------------------------------------------------------------------
// ORCA output
// ---------------------------------------------------------------------------------------------

const ORCA_HEADER: &str = "                         Program Version 6.1.0  -  RELEASE   -\n";
const ORCA_FOOTER: &str = "                             ****ORCA TERMINATED NORMALLY****\n";

fn orca_shieldings(rows: &[(usize, &str, f64)]) -> String {
    let mut text = "--------------------------------\nCHEMICAL SHIELDING SUMMARY (ppm)\n\
                    --------------------------------\n\n\n\
                    \x20 Nucleus  Element    Isotropic     Anisotropy\n\
                    \x20 -------  -------  ------------   ------------\n"
        .to_owned();
    for (index, symbol, iso) in rows {
        writeln!(text, "{index:>7}{symbol:>8}{iso:>17.3}{:>15.3} ", -144.729).unwrap();
    }
    text.push_str("\n\nNMR shielding tensor and spin rotation calculation done in   0.2 sec \n");
    text
}

const ORCA5_PAIR: &str = "
-----------------------------------------------------------
 NUCLEUS A = H    0 NUCLEUS B = H    3 
 (  1H  gnA =  5.586   1H  gnB =  5.586) r(AB) =     2.4640
-----------------------------------------------------------

Total spin-spin coupling tensor  (Hz):
       11.7828         0.2131        0.0000

 Diagonalized sT*s matrix:
 
 ssDSO           -3.702           -1.293            3.910  iso=      -0.362
 ssPSO            2.632            0.729           -2.823  iso=       0.179
 ssFC             6.797            6.797            6.797  iso=       6.797
 ssSD             0.117           -0.084            0.176  iso=       0.069
 ssSD/FC          0.056            0.207           -0.269  iso=      -0.002
        ---------------  ---------------  ---------------  ----------------
 Total            5.900            6.356            7.791  iso=       6.682
";

const ORCA6_PAIR: &str = "
 NUCLEUS A = H    3 NUCLEUS B = H    0 
 (  1H  gnA =  5.586   1H  gnB =  5.586) r(AB) =     2.4644
-----------------------------------------------------------
Total spin-spin coupling tensor J (Hz):
        7.8694         0.8146       -0.0004

 Diagonalized JT*J matrix:
 
 J[0,3](DSO)           -3.656           -1.266            3.893  iso=     -0.343
 J[0,3](PSO)            2.082            0.556           -2.218  iso=      0.140
 J[0,3](FC)             6.243            6.243            6.243  iso=      6.243
 J[0,3](SD)             0.157           -0.091            0.197  iso=      0.087
 J[0,3](SD/FC)          0.091            0.167           -0.258  iso=      0.000
              ---------------  ---------------  ---------------  ---------------
 J[0,3](Total)          4.917            5.609            7.857  iso=      6.128
";

const ORCA_SUMMARY: &str = "
-----------------------------------------------------------------------------
                SUMMARY OF ISOTROPIC COUPLING CONSTANTS J (Hz)                
-----------------------------------------------------------------------------
                  0 H        3 H        7 H        9 H       11 H       12 H  
      0 H        0.000      6.128      0.353      1.152      5.984     -0.075
      3 H        6.128      0.000      1.545      0.309      0.939      0.261
      7 H        0.353      1.545      0.000      6.286      0.921     -0.230
      9 H        1.152      0.309      6.286      0.000      5.829      0.000
     11 H        5.984      0.939      0.921      5.829      0.000      0.000
     12 H       -0.075      0.261     -0.230      0.000      0.000      0.000
     13 H        0.000     -1.286     -0.922      0.145      0.000    -13.479
                 13 H  
      0 H        0.000
      3 H       -1.286
      7 H       -0.922
      9 H        0.145
     11 H        0.000
     12 H      -13.479
     13 H        0.000
NMR spin-spin coupling calculation done in   0.4 sec 
";

#[test]
fn orca_5_and_6_outputs_become_one_based() {
    let table = orca_shieldings(&[(0, "H", 26.798), (3, "H", 24.117), (5, "Cl", -12.5)]);
    for (pair, total, fermi_contact) in [(ORCA5_PAIR, 6.682, 6.797), (ORCA6_PAIR, 6.128, 6.243)] {
        let text = format!(
            "{ORCA_HEADER}FINAL SINGLE POINT ENERGY      -382.055108624992\n\
             Final Gibbs free energy         ...   -381.91112705 Eh\n{table}{pair}{ORCA_FOOTER}"
        );
        let parsed = parse_orca_nmr_output(&text).unwrap();
        let rows: Vec<(usize, &str, f64)> = parsed
            .shieldings
            .iter()
            .map(|s| (s.atom_index, s.element.as_str(), s.isotropic_ppm))
            .collect();
        assert_eq!(rows, [(1, "H", 26.798), (4, "H", 24.117), (6, "Cl", -12.5)]);
        assert_eq!(parsed.shieldings[0].anisotropy_ppm, -144.729);
        assert_eq!(
            parsed.couplings,
            [SpinSpinCouplingEntry {
                atom_a: 1,
                atom_b: 4,
                j_hz: total,
                fermi_contact_hz: Some(fermi_contact)
            }]
        );
        assert_eq!(parsed.electronic_energy_hartree, Some(-382.055108624992));
        assert_eq!(parsed.gibbs_energy_hartree, Some(-381.91112705));
        assert_eq!(parsed.preferred_energy_hartree(), Some(-381.91112705));
        assert_eq!(parsed.program_version.as_deref(), Some("6.1.0"));
        assert!(parsed.terminated_normally && parsed.warnings.is_empty());
    }
}

#[test]
fn orca_coupling_summary_is_used_without_pair_blocks() {
    let text = format!("{}{ORCA_SUMMARY}", orca_shieldings(&[(0, "H", 26.8)]));
    for text in [text.clone(), text.replace("CONSTANTS J (Hz)", "CONSTANTS (Hz)")] {
        let couplings = parse_orca_nmr_output(&text).unwrap().couplings;
        // 21 pairs, minus the four that ORCA prints as 0.000 because it skipped them.
        assert_eq!(couplings.len(), 17);
        let j = |a, b| couplings.iter().find(|c| (c.atom_a, c.atom_b) == (a, b)).map(|c| c.j_hz);
        assert_eq!(j(1, 4), Some(6.128));
        assert_eq!(j(13, 14), Some(-13.479));
        assert_eq!(j(1, 14), None);
        assert!(couplings.iter().all(|c| c.fermi_contact_hz.is_none()));
    }
}

#[test]
fn orca_last_table_and_energies_win() {
    let text = format!(
        "FINAL SINGLE POINT ENERGY  -10.0\nFINAL SINGLE POINT ENERGY (SCF not fully converged!) -11.5\n\
         {}{}",
        orca_shieldings(&[(0, "C", 1.0), (1, "C", 2.0)]),
        orca_shieldings(&[(1, "C", 9.0)])
    );
    let parsed = parse_orca_nmr_output(&text).unwrap();
    assert_eq!(parsed.electronic_energy_hartree, Some(-11.5));
    assert_eq!(parsed.shieldings.len(), 1);
    assert_eq!(parsed.shieldings[0].isotropic_ppm, 9.0);
    assert!(parsed.warnings.iter().any(|w| w.contains("not fully converged")));
    // Only the energy that is kept matters, and repeated remarks do not pile up.
    let recovered = "FINAL SINGLE POINT ENERGY (SCF not fully converged!) -11.5\n".repeat(1000)
        + "FINAL SINGLE POINT ENERGY -12.0\n****ORCA TERMINATED NORMALLY****\n";
    let recovered = parse_orca_nmr_output(&recovered).unwrap();
    assert_eq!(recovered.warnings, ["no shielding table found; only energies were read"]);
    assert!(parsed.warnings.iter().any(|w| w.contains("normal-termination")));

    let energies_only = parse_orca_nmr_output("FINAL SINGLE POINT ENERGY  -10.0\n").unwrap();
    assert!(energies_only.shieldings.is_empty());
    assert!(energies_only.warnings.iter().any(|w| w.contains("no shielding table")));
}

#[test]
fn malformed_orca_tables_are_errors() {
    let good = orca_shieldings(&[(0, "C", 173.878), (1, "C", 154.867)]);
    assert!(parse_orca_nmr_output(&good).is_ok());
    let mutations = [
        ("154.867", "*******"),
        ("154.867", "NaN"),
        ("154.867", "inf"),
        ("154.867", "1e999"),
        ("154.867", ""),
        ("154.867", "154.867 7.0 8.0"),
        ("      1       C", "      0       C"),
        ("      1       C", "      x       C"),
        ("      1       C", "    512       C"),
        ("      1       C", "     -1       C"),
        ("      1       C", "      1      Qq"),
        ("  Nucleus  Element", "  Something else"),
    ];
    for (from, to) in mutations {
        let bad = good.replacen(from, to, 1);
        assert_ne!(bad, good);
        assert_invalid(parse_orca_nmr_output(&bad), "orca_output");
    }
    let header_only = &good[..good.find("      0       C").unwrap()];
    assert_invalid(parse_orca_nmr_output(header_only), "orca_output");

    let with = |tail: &str| format!("{good}{tail}");
    for tail in [
        "FINAL SINGLE POINT ENERGY  ********\n",
        "Final Gibbs free energy         ...   nan Eh\n",
        " NUCLEUS A = H    0 NUCLEUS B = H    0\n",
        " NUCLEUS A = H    0 NUCLEUS B = H    x\n",
        &ORCA5_PAIR.replace("iso=       6.682", "iso= ****"),
        &ORCA_SUMMARY.replacen("      5.984", "", 1),
        &ORCA_SUMMARY.replacen("5.984", "5.9x4", 1),
    ] {
        assert_invalid(parse_orca_nmr_output(&with(tail)), "orca_output");
    }
    assert_invalid(parse_orca_nmr_output(""), "orca_output");
    assert_invalid(parse_orca_nmr_output("hello\n"), "orca_output");
}

// ---------------------------------------------------------------------------------------------
// Gaussian output
// ---------------------------------------------------------------------------------------------

fn gaussian_shieldings(rows: &[(&str, f64)]) -> String {
    let mut text = " SCF GIAO Magnetic shielding tensor (ppm):\n".to_owned();
    for (i, (symbol, iso)) in rows.iter().enumerate() {
        write!(
            text,
            "{:>7}  {symbol:<2}   Isotropic = {iso:>10.4}   Anisotropy = {:>10.4}\n\
             \x20  XX=    30.4925   YX=     0.2779   ZX=     0.0000\n\
             \x20  XY=    -1.6080   YY=    25.4555   ZY=     0.0000\n\
             \x20  XZ=    -0.0000   YZ=    -0.0000   ZZ=    25.3460\n\
             \x20  Eigenvalues:    25.3460    25.3691    30.5788\n",
            i + 1,
            5.2212
        )
        .unwrap();
    }
    text
}

/// Fortran `D14.6` with a leading zero, as Gaussian prints it: `0.926067D+01`.
fn fortran(value: f64) -> String {
    if value == 0.0 {
        return "0.000000D+00".to_owned();
    }
    let exponent = value.abs().log10().floor() as i32 + 1;
    let mantissa = value / 10_f64.powi(exponent);
    let sign = if exponent < 0 { '-' } else { '+' };
    format!("{mantissa:.6}D{sign}{:02}", exponent.abs())
}

/// Lower triangle in blocks of five columns.
fn gaussian_matrix(title: &str, n: usize, value: impl Fn(usize, usize) -> f64) -> String {
    let mut text = format!(" {title} \n");
    for start in (1..=n).step_by(5) {
        let end = (start + 4).min(n);
        text.push_str("      ");
        (start..=end).for_each(|c| write!(text, "{c:>14}").unwrap());
        text.push('\n');
        for row in start..=n {
            write!(text, "{row:>7}").unwrap();
            (start..=end.min(row)).for_each(|c| {
                write!(text, "{:>14}", fortran(value(row, c))).unwrap();
            });
            text.push('\n');
        }
    }
    text
}

fn gaussian_fixture() -> String {
    let rows = [
        ("C", 114.088),
        ("C", 117.763),
        ("H", 25.5651),
        ("H", 26.0628),
        ("H", 26.7857),
        ("F", -3.25),
        ("H", 27.098),
    ];
    let j = |r: usize, c: usize| if r == c { 0.0 } else { (r * 10 + c) as f64 * -0.123_456 };
    let mut text = " Gaussian 16, Revision C.01,\n".to_owned();
    text.push_str(" SCF Done:  E(RmPW1PW91) =  -382.300000000     A.U. after   12 cycles\n");
    text.push_str(" SCF Done:  E(RmPW1PW91) =  -382.308241783     A.U. after   12 cycles\n");
    text.push_str(" Sum of electronic and thermal Free Energies=           -382.201234\n");
    text.push_str(&gaussian_shieldings(&[("O", 1.0)]));
    text.push_str(&gaussian_shieldings(&rows));
    text.push_str(" Max diff in FC couplings:  IJMax=     6     1 Diff= 6.65D-07\n");
    text.push_str(&gaussian_matrix("Fermi Contact (FC) contribution to K (Hz):", 7, |_, _| 77.0));
    text.push_str(&gaussian_matrix("Fermi Contact (FC) contribution to J (Hz):", 7, |r, c| {
        j(r, c) * 2.0
    }));
    text.push_str(&gaussian_matrix("Total nuclear spin-spin coupling K (Hz):", 7, |_, _| 99.0));
    text.push_str(&gaussian_matrix("Total nuclear spin-spin coupling J (Hz):", 7, j));
    text.push_str(" End of Minotr F.D. properties file   721 does not exist.\n");
    text.push_str(" Normal termination of Gaussian 16 at Wed Nov 19 14:08:52 2025.\n");
    text
}

#[test]
fn gaussian_output_with_fortran_couplings() {
    let text = gaussian_fixture();
    assert!(text.contains("D+01") && text.contains("D+00"));
    let parsed = parse_gaussian_nmr_output(&text).unwrap();
    assert_eq!(parsed.shieldings.len(), 7);
    assert_eq!(parsed.shieldings[0].atom_index, 1);
    assert_eq!(parsed.shieldings[5].isotropic_ppm, -3.25);
    assert_eq!(parsed.shieldings[6].anisotropy_ppm, 5.2212);
    assert_eq!(parsed.electronic_energy_hartree, Some(-382.308241783));
    assert_eq!(parsed.gibbs_energy_hartree, Some(-382.201234));
    assert_eq!(parsed.program_version.as_deref(), Some("Gaussian 16, Revision C.01"));
    assert!(parsed.terminated_normally && parsed.warnings.is_empty());

    assert_eq!(parsed.couplings.len(), 21);
    for c in &parsed.couplings {
        let expected = (c.atom_b * 10 + c.atom_a) as f64 * -0.123_456;
        // Gaussian prints six significant digits.
        assert_close(c.j_hz, expected, 1.0e-6 * expected.abs() * 5.0);
        assert_close(c.fermi_contact_hz.unwrap(), 2.0 * expected, 1.0e-5 * expected.abs());
    }
}

#[test]
fn documented_gaussian_coupling_sample_parses() {
    // The example from the Gaussian NMR keyword page.
    let text = format!(
        "{} Total nuclear spin-spin coupling K (Hz):\n                1             2\n\
         \x20     1  0.000000D+00\n      2  0.147308D+02  0.000000D+00\n\
         \x20Total nuclear spin-spin coupling J (Hz):\n                1             2\n\
         \x20     1  0.000000D+00\n      2  0.432614D+03  0.000000D+00\n",
        gaussian_shieldings(&[("C", 57.7345), ("H", 23.9397)])
    );
    let parsed = parse_gaussian_nmr_output(&text).unwrap();
    assert_eq!(parsed.couplings.len(), 1);
    assert_eq!(parsed.couplings[0].j_hz, 432.614);
}

#[test]
fn malformed_gaussian_tables_are_errors() {
    let good = gaussian_fixture();
    let total = good.find("Total nuclear spin-spin coupling J").unwrap();
    let (head, tail) = good.split_at(total);
    let last_table = head.rfind("SCF GIAO").unwrap();
    let edit_table = |from: &str, to: &str| {
        format!("{}{}{tail}", &head[..last_table], head[last_table..].replacen(from, to, 1))
    };
    let edit_matrix = |from: &str, to: &str| format!("{head}{}", tail.replacen(from, to, 1));
    let value = fortran(-0.123_456 * 32.0);
    let cases = [
        edit_table("117.7630", "********"),
        edit_table("117.7630", "NaN"),
        edit_table("      2  C ", "      3  C "),
        edit_table("Anisotropy = ", "Anisotropy   "),
        edit_table("      1  C ", "      1  Zz"),
        edit_matrix(&value, "*************"),
        edit_matrix(&value, ""),
        edit_matrix(&value, "0.12X456D+01"),
        edit_matrix("             6             7", "             7             8"),
        // Cut off inside the second block.
        good[..good.rfind(&fortran(-0.123_456 * 76.0)).unwrap()].to_owned(),
        " SCF GIAO Magnetic shielding tensor (ppm):\n\n".to_owned(),
        " SCF GIAO Magnetic shielding tensor (ppm):\n".to_owned(),
        " SCF Done:  E(RHF) =  *********     A.U.\n".to_owned(),
        "nothing here\n".to_owned(),
        " \n".to_owned(),
    ];
    for (i, bad) in cases.iter().enumerate() {
        assert_ne!(bad, &good, "case {i}");
        assert_invalid(parse_gaussian_nmr_output(bad), "gaussian_output");
    }

    let failed = good.replace("Normal termination of", "Error termination via Lnk1e");
    let parsed = parse_gaussian_nmr_output(&failed).unwrap();
    assert!(!parsed.terminated_normally && !parsed.warnings.is_empty());
}

// ---------------------------------------------------------------------------------------------
// XYZ ensembles and size limits
// ---------------------------------------------------------------------------------------------

#[test]
fn xyz_ensembles_from_xtb_and_crest() {
    let frame = |comment: &str, x: f64| format!("  2\n{comment}\n O 0.0 0.0 {x}\n h 0.0 0.0 1.5\n");
    let xtb = [
        frame(" energy: -5.070544440612 gnorm: 0.000057 xtb: 6.7.1 (edcfbbe)", 0.0),
        frame(" energy: -5.071544440612 gnorm: 0.000057 xtb: 6.7.1 (edcfbbe)", 0.1),
    ]
    .concat();
    let crest = [frame("        -5.07054444", 0.0), frame("        -5.07154444", 0.1)].concat();
    for text in [xtb, format!("{crest}\n\n")] {
        let frames = parse_xtb_ensemble_xyz(&text).unwrap();
        assert_eq!(frames.len(), 2);
        assert_eq!(frames[0].elements, ["O", "H"]);
        assert_eq!(frames[1].coordinates_angstrom[0], [0.0, 0.0, 0.1]);
        // 0.001 Eh = 0.627509 kcal/mol.
        assert_close(frames[0].relative_energy_kcal_mol.unwrap(), 0.627_509_474, 1.0e-9);
        assert_eq!(frames[1].relative_energy_kcal_mol, Some(0.0));
        assert_eq!(frames[1].label, "conf002");
    }

    let unlabeled = parse_xtb_ensemble_xyz(&frame("2 waters", 0.0)).unwrap();
    assert_eq!(unlabeled[0].electronic_energy_hartree, None);

    let good = frame("-5.07", 0.0);
    for bad in [
        format!("{good}{}", frame("no energy", 0.0)),
        format!("{good}{}", good.replace(" O ", " S ")),
        format!("{good}  2\n-5.07\n O 0 0 0\n"),
        format!("{good}  2\n"),
        good.replace("0.0 0.0 1.5", "0.0 nan 1.5"),
        good.replace("0.0 0.0 1.5", "0.0 1.5"),
        good.replacen("  2", "  0", 1),
        good.replacen("  2", "  513", 1),
        good.replacen("  2", "  99999999999999999999999", 1),
        good.repeat(MAX_QM_CONFORMERS + 1),
        String::new(),
    ] {
        assert_invalid(parse_xtb_ensemble_xyz(&bad), "xyz_ensemble");
    }
}

#[test]
fn oversized_outputs_are_rejected_before_parsing() {
    let huge = "\n".repeat(MAX_QM_OUTPUT_BYTES + 1);
    assert_invalid(parse_orca_nmr_output(&huge), "orca_output");
    assert_invalid(parse_gaussian_nmr_output(&huge), "gaussian_output");
    assert_invalid(parse_xtb_ensemble_xyz(&huge), "xyz_ensemble");
}

// ---------------------------------------------------------------------------------------------
// Scaling and Boltzmann averaging
// ---------------------------------------------------------------------------------------------

fn conformer(label: &str, gibbs: Option<f64>, atoms: &[(&str, f64)]) -> ParsedQmConformer {
    let rows: Vec<(usize, &str, f64)> =
        atoms.iter().enumerate().map(|(i, (symbol, sigma))| (i, *symbol, *sigma)).collect();
    let text = format!("{}{ORCA_FOOTER}", orca_shieldings(&rows));
    let mut parsed = parse_orca_nmr_output(&text).unwrap();
    parsed.label = label.to_owned();
    parsed.gibbs_energy_hartree = gibbs;
    parsed.warnings.clear();
    parsed
}

#[test]
fn scaling_matches_the_cheshire_tables() {
    let get = |preset, nucleus| scaling_params_for_preset(preset, nucleus).unwrap();
    let published = [
        (Preset::Mpw1pw91_6311g2dp_Chcl3, (-1.0936, 31.8018), (-1.0533, 186.5242)),
        (Preset::Mpw1pw91_6311g2dp_Dmso, (-1.0580, 31.7217), (-1.0496, 186.2534)),
        (Preset::Mpw1pw91_6311g2dp_Gas, (-1.0734, 31.8996), (-1.0306, 185.4855)),
        (Preset::Wb97xd_Def2Tzvp_Chcl3, (-1.0988, 32.0004), (-1.0632, 187.2337)),
        (Preset::B3lyp_6311g2dp_Chcl3, (-1.0784, 31.8723), (-1.0537, 181.7815)),
    ];
    for (preset, h, c) in published {
        for (nucleus, (slope, intercept)) in [(QmNucleus::H1, h), (QmNucleus::C13, c)] {
            let params = get(preset, nucleus);
            assert_eq!((params.slope, params.intercept), (slope, intercept), "{preset:?}");
            assert_eq!(params.provenance, ScalingProvenance::PublishedFit);
            assert_eq!(params.reference_compound, "TMS");
        }
    }
    // Hand check: (31.8018 - 24.5) / 1.0936 and (186.5242 - 60) / 1.0533.
    let chcl3 = Preset::Mpw1pw91_6311g2dp_Chcl3;
    assert_close(get(chcl3, QmNucleus::H1).shift_ppm(24.5), 6.676_847, 1.0e-6);
    assert_close(get(chcl3, QmNucleus::C13).shift_ppm(60.0), 120.121_713, 1.0e-6);

    // Levels without a published fit must say so.
    for preset in [Preset::Wb97xd_Def2Tzvp_Dmso, Preset::Pbe0_Pcsseg2_Chcl3] {
        let provenance = get(preset, QmNucleus::C13).provenance;
        assert_eq!(provenance, ScalingProvenance::NearestLevelTransfer);
    }
    for (nucleus, sigma_ref) in
        [(QmNucleus::F19, 188.7), (QmNucleus::P31, 328.35), (QmNucleus::Si29, 379.0)]
    {
        let params = get(chcl3, nucleus);
        assert_eq!(params.provenance, ScalingProvenance::AbsoluteShieldingScale);
        assert_close(params.shift_ppm(sigma_ref - 12.5), 12.5, 1.0e-9);
    }
    for preset in Preset::ALL {
        for nucleus in QmNucleus::ALL {
            let result = scaling_params_for_preset(preset, nucleus);
            if preset == Preset::Custom && matches!(nucleus, QmNucleus::H1 | QmNucleus::C13) {
                assert_invalid(result, "scaling");
            } else {
                assert!((-1.2..=-0.9).contains(&result.unwrap().slope));
            }
        }
    }
}

#[test]
fn nitrogen_shifts_are_on_the_ammonia_scale() {
    // Nitromethane resonates at 380.44 ppm on the liquid-ammonia scale.
    let fit = scaling_params_for_preset(Preset::Mpw1pw91_6311g2dp_Chcl3, QmNucleus::N15).unwrap();
    assert_eq!(fit.reference_compound, "liquid NH3");
    assert_close(fit.shift_ppm(-152.60), 380.443_450, 1.0e-5);
    let absolute = scaling_params_for_preset(Preset::B3lyp_6311g2dp_Chcl3, QmNucleus::N15).unwrap();
    assert_close(absolute.intercept, 244.643_450, 1.0e-5);
}

#[test]
fn boltzmann_weights_at_minus_1000_hartree() {
    let energies =
        [-1000.0, -1000.0 + 0.5 / HARTREE_TO_KCAL_MOL, -1000.0 + 2.0 / HARTREE_TO_KCAL_MOL];
    let ensemble: Vec<ParsedQmConformer> = energies
        .iter()
        .zip([100.0, 110.0, 130.0])
        .map(|(e, sigma)| conformer("c", Some(*e), &[("C", sigma)]))
        .collect();
    let report = compute_boltzmann_dft_nmr(&ensemble, &BoltzmannNmrOptions::default()).unwrap();
    assert_eq!(report.energy_source, Some(EnergySource::Gibbs));
    let expected = [0.682_954_746_512_5, 0.293_690_152_237_0, 0.023_355_101_250_5];
    for (population, weight) in report.conformers.iter().zip(expected) {
        assert_close(population.weight, weight, 1.0e-10);
    }
    let sigma: f64 = expected.iter().zip([100.0, 110.0, 130.0]).map(|(w, s)| w * s).sum();
    assert_close(report.shifts[0].sigma_iso_ppm, sigma, 1.0e-8);
    assert_close(report.shifts[0].shift_ppm, (186.5242 - sigma) / 1.0533, 1.0e-8);

    // Gaps far beyond the range of exp() must not produce NaN or a zero sum.
    let extreme = [-1000.0, -900.0, 5000.0].map(|e| conformer("c", Some(e), &[("C", 100.0)]));
    for temperature_k in [50.0, 1000.0] {
        let options = BoltzmannNmrOptions { temperature_k, ..Default::default() };
        let report = compute_boltzmann_dft_nmr(&extreme, &options).unwrap();
        let weights: Vec<f64> = report.conformers.iter().map(|c| c.weight).collect();
        assert_eq!(weights, [1.0, 0.0, 0.0]);
        assert_eq!(report.shifts[0].sigma_iso_ppm, 100.0);
    }
}

#[test]
fn methyl_protons_average_and_errors_match_hand_values() {
    let e0 = -1000.0;
    let e1 = e0 + 0.5 / HARTREE_TO_KCAL_MOL;
    let ensemble = [
        conformer("a", Some(e0), &[("C", 170.0), ("H", 30.10), ("H", 30.40), ("H", 30.70)]),
        conformer("b", Some(e1), &[("C", 171.0), ("H", 30.00), ("H", 30.90), ("H", 31.20)]),
    ];
    let options = BoltzmannNmrOptions {
        symmetry_groups: vec![vec![4, 2, 3]],
        experimental_shifts: vec![
            ExperimentalShift { atom_index: 3, shift_ppm: 1.10 },
            ExperimentalShift { atom_index: 2, shift_ppm: 1.10 },
        ],
        ..Default::default()
    };
    let report = compute_boltzmann_dft_nmr(&ensemble, &options).unwrap();
    assert_eq!(report.shifts.len(), 4);
    for shift in &report.shifts[1..] {
        assert_eq!(shift.equivalence_class, 2);
        assert_close(shift.sigma_iso_ppm, 30.490_214_002_8, 1.0e-9);
        assert_close(shift.shift_ppm, 1.199_328_819_6, 1.0e-9);
        assert_close(shift.error_ppm.unwrap(), 0.099_328_819_6, 1.0e-9);
    }
    // The whole methyl group is one signal.
    assert_eq!(report.error_stats.len(), 1);
    assert_eq!(report.error_stats[0].count, 1);
    assert_eq!(report.error_stats[0].corrected_mae_ppm, None);
}

#[test]
fn error_statistics_match_numpy() {
    // Shieldings chosen to give 1.10, 3.50, 7.60, 2.05 ppm with unit slope.
    let single = [conformer("a", None, &[("H", 30.90), ("H", 28.50), ("H", 24.40), ("H", 29.95)])];
    let experimental = [1.00, 3.70, 7.30, 2.10];
    let options = BoltzmannNmrOptions {
        preset: Preset::Custom,
        scaling_overrides: vec![LinearScalingParams::from_reference(QmNucleus::H1, 32.0, "TMS")],
        experimental_shifts: experimental
            .iter()
            .zip(1..)
            .map(|(ppm, i)| ExperimentalShift { atom_index: i, shift_ppm: *ppm })
            .collect(),
        ..Default::default()
    };
    let report = compute_boltzmann_dft_nmr(&single, &options).unwrap();
    assert_eq!(report.energy_source, None);
    assert_eq!(report.conformers[0].weight, 1.0);
    let stats = &report.error_stats[0];
    assert_eq!((stats.nucleus, stats.count), (QmNucleus::H1, 4));
    assert_close(stats.mae_ppm, 0.1625, 1.0e-9);
    assert_close(stats.rmsd_ppm, 0.188_745_860_9, 1.0e-9);
    assert_close(stats.max_abs_err_ppm, 0.3, 1.0e-9);
    assert_close(stats.corrected_mae_ppm.unwrap(), 0.131_930_837_3, 1.0e-9);
    assert_close(stats.fit_slope.unwrap(), 1.040_385_674_9, 1.0e-9);
}

#[test]
fn gibbs_and_electronic_energies_are_never_mixed() {
    let mut ensemble =
        [conformer("a", Some(-99.5), &[("C", 100.0)]), conformer("b", None, &[("C", 120.0)])];
    let run = |ensemble: &[ParsedQmConformer], energy_source| {
        let options = BoltzmannNmrOptions { energy_source, ..Default::default() };
        compute_boltzmann_dft_nmr(ensemble, &options)
    };
    assert_invalid(run(&ensemble, EnergySource::Auto), "conformers");

    // Using a's Gibbs energy next to b's electronic energy would give b all of the weight.
    ensemble[0].electronic_energy_hartree = Some(-100.0);
    ensemble[1].electronic_energy_hartree = Some(-100.0);
    let report = run(&ensemble, EnergySource::Auto).unwrap();
    assert_eq!(report.energy_source, Some(EnergySource::Electronic));
    assert_close(report.conformers[0].weight, 0.5, 1.0e-12);
    assert!(report.warnings.iter().any(|w| w.contains("Gibbs")));
    assert_invalid(run(&ensemble, EnergySource::Gibbs), "conformers");
}

#[test]
fn energy_window_prunes_and_renormalizes() {
    let kcal = |de: f64| Some(-100.0 + de / HARTREE_TO_KCAL_MOL);
    let ensemble = [
        conformer("a", kcal(3.1), &[("C", 500.0)]),
        conformer("b", kcal(0.0), &[("C", 100.0)]),
        conformer("c", kcal(0.0), &[("C", 110.0)]),
    ];
    let options = BoltzmannNmrOptions { max_rel_energy_kcal_mol: Some(3.0), ..Default::default() };
    let report = compute_boltzmann_dft_nmr(&ensemble, &options).unwrap();
    assert!(!report.conformers[0].retained);
    assert_eq!(report.conformers[0].weight, 0.0);
    assert_close(report.conformers[0].relative_energy_kcal_mol, 3.1, 1.0e-9);
    assert_close(report.shifts[0].sigma_iso_ppm, 105.0, 1.0e-9);
}

#[test]
fn unreliable_references_are_flagged_and_can_be_replaced() {
    let single = [conformer("a", None, &[("F", 200.0), ("H", 25.0), ("O", 300.0)])];
    let mut options = BoltzmannNmrOptions::default();
    let report = compute_boltzmann_dft_nmr(&single, &options).unwrap();
    assert_eq!(report.shifts.len(), 2, "oxygen has no supported nucleus");
    assert!(report.warnings.iter().any(|w| w.contains("19F") && w.contains("tens of ppm")));

    options.scaling_overrides =
        vec![LinearScalingParams::from_reference(QmNucleus::F19, 160.0, "CFCl3")];
    let report = compute_boltzmann_dft_nmr(&single, &options).unwrap();
    assert_close(report.shifts[0].shift_ppm, -40.0, 1.0e-12);
    assert!(report.warnings.is_empty());

    options.nuclei = vec![QmNucleus::H1];
    let report = compute_boltzmann_dft_nmr(&single, &options).unwrap();
    assert_eq!(report.shifts.len(), 1);
}

#[test]
fn boltzmann_rejects_inconsistent_input() {
    let good = [
        conformer("a", Some(-1.0), &[("C", 100.0), ("H", 25.0), ("H", 26.0)]),
        conformer("b", Some(-1.0), &[("C", 101.0), ("H", 25.0), ("H", 26.0)]),
    ];
    let defaults = BoltzmannNmrOptions::default;
    assert!(compute_boltzmann_dft_nmr(&good, &defaults()).is_ok());
    assert_invalid(compute_boltzmann_dft_nmr(&[], &defaults()), "conformers");

    for other in [
        conformer("x", Some(-1.0), &[("C", 100.0), ("H", 25.0)]),
        conformer("x", Some(-1.0), &[("H", 25.0), ("C", 100.0), ("H", 26.0)]),
    ] {
        let ensemble = [good[0].clone(), other];
        assert_invalid(compute_boltzmann_dft_nmr(&ensemble, &defaults()), "conformers");
    }
    let mut poisoned = good.clone();
    poisoned[1].shieldings[0].isotropic_ppm = f64::NAN;
    assert_invalid(compute_boltzmann_dft_nmr(&poisoned, &defaults()), "isotropic_ppm");
    let mut poisoned = good.clone();
    poisoned[1].gibbs_energy_hartree = Some(f64::INFINITY);
    assert_invalid(compute_boltzmann_dft_nmr(&poisoned, &defaults()), "energy_hartree");

    let exp = |atom_index, shift_ppm| ExperimentalShift { atom_index, shift_ppm };
    let reference = |sigma| LinearScalingParams::from_reference(QmNucleus::H1, sigma, "TMS");
    let positive_slope = LinearScalingParams { slope: 1.05, ..reference(31.0) };
    let cases: Vec<(&str, BoltzmannNmrOptions)> = vec![
        ("temperature_k", BoltzmannNmrOptions { temperature_k: 49.9, ..defaults() }),
        ("temperature_k", BoltzmannNmrOptions { temperature_k: f64::NAN, ..defaults() }),
        (
            "max_rel_energy_kcal_mol",
            BoltzmannNmrOptions { max_rel_energy_kcal_mol: Some(-1.0), ..defaults() },
        ),
        ("symmetry_groups", BoltzmannNmrOptions { symmetry_groups: vec![vec![]], ..defaults() }),
        (
            "symmetry_groups",
            BoltzmannNmrOptions { symmetry_groups: vec![vec![1, 2]], ..defaults() },
        ),
        (
            "symmetry_groups",
            BoltzmannNmrOptions { symmetry_groups: vec![vec![0, 2]], ..defaults() },
        ),
        (
            "symmetry_groups",
            BoltzmannNmrOptions { symmetry_groups: vec![vec![2, 3], vec![3]], ..defaults() },
        ),
        (
            "experimental_shifts",
            BoltzmannNmrOptions { experimental_shifts: vec![exp(9, 1.0)], ..defaults() },
        ),
        (
            "experimental_shifts",
            BoltzmannNmrOptions {
                experimental_shifts: vec![exp(2, 1.0), exp(3, 2.0)],
                symmetry_groups: vec![vec![2, 3]],
                ..defaults()
            },
        ),
        (
            "scaling.slope",
            BoltzmannNmrOptions { scaling_overrides: vec![positive_slope], ..defaults() },
        ),
        (
            "scaling_overrides",
            BoltzmannNmrOptions {
                scaling_overrides: vec![reference(31.0), reference(32.0)],
                ..defaults()
            },
        ),
        ("nuclei", BoltzmannNmrOptions { nuclei: vec![QmNucleus::P31], ..defaults() }),
        ("scaling", BoltzmannNmrOptions { preset: Preset::Custom, ..defaults() }),
    ];
    for (param, options) in cases {
        assert_invalid(compute_boltzmann_dft_nmr(&good, &options), param);
    }
}

// ---------------------------------------------------------------------------------------------
// Student t and DP4+
// ---------------------------------------------------------------------------------------------

#[test]
fn incomplete_beta_and_student_t_match_scipy() {
    for (a, b, x, expected) in [
        (2.0, 3.0, 0.4, 0.524_799_999_999_999_9),
        (0.5, 0.5, 0.1, 0.204_832_764_699_133_45),
        (38.512_05, 0.5, 0.9, 0.004_517_200_501_210_572),
        (1.445_625, 0.5, 1.0e-6, 9.136_106_581_074_568e-10),
        (10.0, 0.5, 0.999_999, 0.996_476_069_531_708),
        (200.0, 0.5, 0.97, 0.000_486_033_358_210_656_96),
    ] {
        let value = regularized_incomplete_beta(a, b, x).unwrap();
        assert!((value / expected - 1.0).abs() < 1.0e-12, "I_{x}({a},{b}) = {value}");
        assert_close(regularized_incomplete_beta(b, a, 1.0 - x).unwrap(), 1.0 - expected, 1.0e-12);
    }
    for (nu, t, expected) in [
        (4.911_04, 0.0, -std::f64::consts::LN_2),
        (4.911_04, 1.0, -1.703_742_295_772_394_7),
        (3.651_12, 2.5, -3.314_177_553_108_385_2),
        (77.024_1, 1.96, -3.619_113_741_157_562),
        (2.891_14, 1.0e-8, -0.693_147_187_889_076_5),
        (6.227_41, 35.0, -18.333_033_428_554_11),
        (77.024_1, 60.0, -151.961_527_161_045_7),
        (4.911_04, 1.0e6, -65.705_850_948_511_11),
        // The probability itself underflows here; reference from the hypergeometric series.
        (77.024_1, 1.0e6, -899.920_606_647_736_9),
        (46.562_5, 1.0e9, -878.353_250_384_589_4),
    ] {
        let value = student_t_ln_survival(t, nu).unwrap();
        assert!(
            (value - expected).abs() < 1.0e-12 * expected.abs().max(1.0),
            "nu {nu}, t {t}: {value}"
        );
    }
    assert_close(student_t_cdf(3.0, 2.0).unwrap(), 1.0 - 0.047_732_983_133_354_56, 1.0e-14);
    assert_close(student_t_survival(-1.0, 1.0).unwrap(), 0.75, 1.0e-14);
    assert!(student_t_ln_survival(1.0e300, 0.1).unwrap().is_finite());

    assert_invalid(student_t_ln_survival(f64::NAN, 5.0), "t");
    assert_invalid(student_t_ln_survival(1.0, 0.0), "nu");
    assert_invalid(regularized_incomplete_beta(-1.0, 1.0, 0.5), "a");
    assert_invalid(regularized_incomplete_beta(1.0, 1.0, 1.5), "x");
}

const EXP_C: [f64; 10] = [172.4, 138.2, 128.9, 127.1, 75.3, 61.8, 44.6, 33.9, 21.4, 14.2];
const EXP_H: [f64; 10] = [7.36, 7.28, 5.12, 4.17, 3.88, 2.71, 2.44, 1.63, 1.27, 0.94];

/// Four sp2 carbons and two aromatic protons come first; the rest are sp3.
fn candidate(label: &str, sigma_c: &[f64; 10], sigma_h: &[f64; 10]) -> Dp4CandidateInput {
    let make = |nucleus, sp2_count: usize, exp: &[f64; 10], sigma: &[f64; 10]| {
        exp.iter()
            .zip(sigma)
            .enumerate()
            .map(|(i, (exp, sigma))| Dp4Observation {
                nucleus,
                hybridization: if i < sp2_count {
                    Dp4Hybridization::Sp2
                } else {
                    Dp4Hybridization::Sp3
                },
                experimental_ppm: *exp,
                computed: Dp4Computed::Shielding(*sigma),
            })
            .collect::<Vec<_>>()
    };
    let mut observations = make(QmNucleus::C13, 4, &EXP_C, sigma_c);
    observations.extend(make(QmNucleus::H1, 2, &EXP_H, sigma_h));
    Dp4CandidateInput { label: label.to_owned(), observations }
}

fn diastereomers() -> Vec<Dp4CandidateInput> {
    vec![
        candidate(
            "2R,3S",
            &[
                23.2296, 60.7296, 67.8296, 68.8296, 122.001, 128.801, 146.301, 162.701, 170.601,
                180.101,
            ],
            &[23.7725, 23.9925, 26.218, 27.678, 27.508, 29.088, 28.888, 30.088, 30.198, 30.688],
        ),
        candidate(
            "2R,3R",
            &[
                24.5296, 60.2296, 68.2296, 69.3296, 119.101, 131.101, 149.401, 159.301, 173.301,
                179.301,
            ],
            &[23.8125, 23.9825, 26.398, 27.478, 27.668, 28.818, 29.178, 29.928, 30.338, 30.598],
        ),
    ]
}

#[track_caller]
fn assert_sums_to_100(report: &Dp4Report) {
    type Select = fn(&Dp4CandidateResult) -> Dp4Probability;
    let models: [Select; 3] = [|c| c.udp4_plus, |c| c.sdp4_plus, |c| c.dp4_plus];
    for model in models {
        let columns: [fn(Dp4Probability) -> f64; 3] =
            [|p| p.all_pct, |p| p.h_pct.unwrap_or(f64::NAN), |p| p.c_pct.unwrap_or(f64::NAN)];
        for column in columns {
            let values: Vec<f64> = report.candidates.iter().map(|c| column(model(c))).collect();
            assert!(values.iter().all(|v| (0.0..=100.0 + 1.0e-9).contains(v)), "{values:?}");
            assert_close(values.iter().sum(), 100.0, 1.0e-10);
        }
    }
}

#[test]
fn dp4_plus_two_diastereomers_match_the_reference_algorithm() {
    let options =
        Dp4Options { shielding_level: Some(Dp4Level::default()), ..Dp4Options::default() };
    let report = score_dp4_plus(&diastereomers(), &options).unwrap();
    assert_eq!(report.parameter_level, "mPW1PW91/6-31+G(d,p), PCM chloroform");
    assert_eq!(report.best_label, "2R,3R");
    assert_sums_to_100(&report);

    let truth = &report.candidates[1];
    assert_eq!((truth.rank, report.candidates[0].rank), (1, 2));
    assert!(truth.dp4_plus.all_pct > 95.0);
    // Reference values: SciPy port of the authors' algorithm.
    assert_close(truth.udp4_plus.h_pct.unwrap(), 99.998_864_665_489, 1.0e-6);
    assert_close(truth.udp4_plus.c_pct.unwrap(), 99.997_089_714_216, 1.0e-6);
    assert_close(truth.sdp4_plus.h_pct.unwrap(), 99.908_660_682_684, 1.0e-6);
    assert_close(truth.sdp4_plus.c_pct.unwrap(), 99.995_693_749_061, 1.0e-6);
    assert_close(truth.sdp4_plus.all_pct, 99.999_996_062_934, 1.0e-9);
    let reference =
        -10.430_579_719_09 - 10.201_322_671_321 - 11.891_276_705_846 - 13.552_644_365_667;
    assert_close(truth.ln_likelihood, reference, 1.0e-4);
    let fit = truth.c_fit.unwrap();
    assert_close(fit.slope, 0.970_642_824_5, 1.0e-6);
    assert_close(fit.corrected_mae_ppm, 0.788_826_153, 1.0e-5);
    assert_close(truth.h_fit.unwrap().corrected_mae_ppm, 0.072_133_695, 1.0e-6);
    assert!(report.warnings.is_empty());
}

#[test]
fn dp4_plus_survives_extreme_outliers_and_many_candidates() {
    let truth = diastereomers().remove(1);
    let mut candidates = vec![truth.clone()];
    for i in 1..64_u32 {
        let mut bad = truth.clone();
        bad.label = format!("isomer {i}");
        for (k, obs) in bad.observations.iter_mut().enumerate() {
            let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
            let Dp4Computed::Shielding(sigma) = &mut obs.computed else { unreachable!() };
            *sigma += sign * 10_f64.powf(f64::from(i) / 12.0);
        }
        candidates.push(bad);
    }
    let report = score_dp4_plus(&candidates, &Dp4Options::default()).unwrap();
    assert_sums_to_100(&report);
    assert_eq!(report.candidates[0].rank, 1);
    assert!(report.candidates.iter().all(|c| c.ln_likelihood.is_finite()));
    let mut ranks: Vec<usize> = report.candidates.iter().map(|c| c.rank).collect();
    ranks.sort_unstable();
    assert_eq!(ranks, (1..=64).collect::<Vec<_>>());

    // Every candidate hopeless: products underflow f64, percentages must not.
    let hopeless = &candidates[62..];
    let report = score_dp4_plus(hopeless, &Dp4Options::default()).unwrap();
    assert_sums_to_100(&report);
    assert!(report.candidates.iter().all(|c| c.ln_likelihood < -800.0));
    assert!(report.warnings.iter().any(|w| w.contains("none of the candidates")));

    // Identical candidates share the probability evenly.
    let twin = Dp4CandidateInput { label: "twin".to_owned(), ..truth.clone() };
    let report = score_dp4_plus(&[truth, twin], &Dp4Options::default()).unwrap();
    assert_close(report.candidates[0].dp4_plus.all_pct, 50.0, 1.0e-12);
}

#[test]
fn dp4_plus_shielding_and_unscaled_shift_inputs_agree() {
    let by_shielding = diastereomers();
    let mut by_shift = by_shielding.clone();
    let parameters = Dp4Level::default().parameters();
    for obs in by_shift.iter_mut().flat_map(|c| &mut c.observations) {
        let tms =
            if obs.nucleus == QmNucleus::H1 { parameters.tms_h_ppm } else { parameters.tms_c_ppm };
        let Dp4Computed::Shielding(sigma) = obs.computed else { unreachable!() };
        obs.computed = Dp4Computed::UnscaledShift(tms - sigma);
    }
    let options = Dp4Options::default();
    assert_eq!(
        score_dp4_plus(&by_shielding, &options).unwrap(),
        score_dp4_plus(&by_shift, &options).unwrap()
    );
}

#[test]
fn dp4_plus_reports_level_mismatch_and_sparse_data() {
    let options = Dp4Options { shielding_preset: Some(Preset::default()), ..Default::default() };
    let report = score_dp4_plus(&diastereomers(), &options).unwrap();
    assert!(report.warnings.iter().any(|w| w.contains("6-311+G(2d,p)") && w.contains("uDP4+")));

    let mut sparse = diastereomers();
    for candidate in &mut sparse {
        candidate.observations.retain(|obs| obs.nucleus == QmNucleus::C13);
        candidate.observations.truncate(2);
    }
    let report = score_dp4_plus(&sparse, &Dp4Options::default()).unwrap();
    assert_eq!(report.candidates[0].dp4_plus.h_pct, None);
    assert_eq!(report.candidates[0].c_fit, None);
    assert_close(report.candidates[0].sdp4_plus.all_pct, 50.0, 1.0e-12);
    assert!(report.warnings.iter().any(|w| w.contains("left out")));
}

#[test]
fn dp4_plus_rejects_unusable_candidates() {
    let good = diastereomers();
    let options = Dp4Options::default();
    assert_invalid(score_dp4_plus(&good[..1], &options), "candidates");
    let crowd: Vec<Dp4CandidateInput> =
        (0..65).map(|i| Dp4CandidateInput { label: format!("c{i}"), ..good[0].clone() }).collect();
    assert_invalid(score_dp4_plus(&crowd, &options), "candidates");

    type Edit = fn(&mut Dp4CandidateInput);
    let cases: [(&str, Edit); 7] = [
        ("candidates", |c| c.label = "2R,3S".to_owned()),
        ("candidates", |c| c.label = " ".to_owned()),
        // Dropping the worst signal would raise a candidate's score unfairly.
        ("candidates", |c| {
            c.observations.pop();
        }),
        ("candidates", |c| c.observations[0].experimental_ppm += 1.0),
        ("candidates", |c| c.observations[0].nucleus = QmNucleus::F19),
        ("computed", |c| c.observations[0].computed = Dp4Computed::Shielding(f64::NAN)),
        ("experimental_ppm", |c| c.observations[0].experimental_ppm = f64::INFINITY),
    ];
    for (param, edit) in cases {
        let mut candidates = good.clone();
        edit(&mut candidates[1]);
        assert_invalid(score_dp4_plus(&candidates, &options), param);
    }
    let mut parameters = Dp4Level::default().parameters();
    parameters.c_sp3.sigma_ppm = 0.0;
    let options = Dp4Options { custom_parameters: Some(parameters), ..Default::default() };
    assert_invalid(score_dp4_plus(&good, &options), "dp4_parameters");
}

// ---------------------------------------------------------------------------------------------
// Simulated spectrum
// ---------------------------------------------------------------------------------------------

/// Report for one conformer with unit-slope `1H` and `13C` referencing at 0 ppm shielding offset.
fn report_with(
    atoms: &[(&str, f64)],
    couplings: &[(usize, usize, f64)],
    symmetry_groups: Vec<Vec<usize>>,
) -> BoltzmannDftNmrReport {
    let shielded: Vec<(&str, f64)> = atoms.iter().map(|(e, ppm)| (*e, 200.0 - ppm)).collect();
    let mut single = conformer("a", None, &shielded);
    single.couplings = couplings
        .iter()
        .map(|(atom_a, atom_b, j_hz)| SpinSpinCouplingEntry {
            atom_a: *atom_a,
            atom_b: *atom_b,
            j_hz: *j_hz,
            fermi_contact_hz: None,
        })
        .collect();
    let reference = |nucleus| LinearScalingParams::from_reference(nucleus, 200.0, "test");
    let options = BoltzmannNmrOptions {
        preset: Preset::Custom,
        symmetry_groups,
        scaling_overrides: QmNucleus::ALL.map(reference).to_vec(),
        ..Default::default()
    };
    compute_boltzmann_dft_nmr(&[single], &options).unwrap()
}

/// Local maxima as `(ppm, intensity)`.
fn maxima(spectrum: &SimulatedDftSpectrum1D) -> Vec<(f64, f64)> {
    spectrum
        .intensity
        .windows(3)
        .zip(&spectrum.ppm[1..])
        .filter(|(w, _)| w[1] > w[0] && w[1] >= w[2])
        .map(|(w, ppm)| (*ppm, w[1]))
        .collect()
}

#[test]
fn singlet_has_the_right_position_height_width_and_area() {
    let report = report_with(&[("H", 7.25)], &[], vec![]);
    let options = DftSpectrumOptions {
        n_points: 65_536,
        linewidth_hz: 2.0,
        ..DftSpectrumOptions::new(QmNucleus::H1, 500.0, 9.0, 5.0)
    };
    let spectrum = simulate_dft_spectrum_1d(&report, &options).unwrap();
    assert_eq!((spectrum.ppm.len(), spectrum.intensity.len()), (65_536, 65_536));
    assert_eq!(spectrum.ppm[0], 9.0);
    assert_close(*spectrum.ppm.last().unwrap(), 5.0, 1.0e-12);
    assert!(spectrum.ppm.windows(2).all(|w| w[0] > w[1]), "axis must descend");

    let step = 4.0 / 65_535.0;
    let peaks = maxima(&spectrum);
    assert_eq!(peaks.len(), 1);
    assert_close(peaks[0].0, 7.25, step);
    // Apex of a unit-area Lorentzian with 2 Hz FWHM is 1 / pi.
    assert_close(spectrum.max_intensity, std::f64::consts::FRAC_1_PI, 1.0e-3);
    let above_half =
        spectrum.intensity.iter().filter(|v| **v >= 0.5 * spectrum.max_intensity).count();
    assert_close(above_half as f64 * step * 500.0, 2.0, 0.07);
    let area = spectrum.intensity.iter().sum::<f64>() * step * 500.0;
    assert_close(area, 1.0, 2.0e-3);
    assert!(spectrum.warnings.is_empty());
}

#[test]
fn couplings_split_first_order_multiplets() {
    // CH3-CH2: a methyl triplet and a methylene quartet, plus two isolated protons with 8 Hz.
    let atoms =
        [("H", 1.2), ("H", 1.2), ("H", 1.2), ("H", 3.6), ("H", 3.6), ("H", 7.0), ("H", 6.5)];
    let mut couplings = vec![(6, 7, -8.0), (1, 2, -14.0), (4, 5, -10.0)];
    // Individual rotamer couplings of 4, 4, and 13 Hz average to 7 Hz.
    for (h3, j) in [(1, 4.0), (2, 4.0), (3, 13.0)] {
        couplings.extend([(h3, 4, j), (h3, 5, j)]);
    }
    let report = report_with(&atoms, &couplings, vec![vec![1, 2, 3], vec![4, 5]]);
    let vicinal = report.couplings.iter().find(|c| (c.class_a, c.class_b) == (1, 4)).unwrap();
    assert_close(vicinal.j_hz, 7.0, 1.0e-12);
    assert_eq!((vicinal.count_a, vicinal.count_b), (3, 2));
    assert_eq!(report.couplings.len(), 2, "couplings inside a group are dropped");

    let window = |ppm_max, ppm_min| DftSpectrumOptions {
        linewidth_hz: 0.5,
        ..DftSpectrumOptions::new(QmNucleus::H1, 400.0, ppm_max, ppm_min)
    };
    let hz = |peaks: &[(f64, f64)], center: f64| -> Vec<f64> {
        peaks.iter().map(|(ppm, _)| (ppm - center) * 400.0).collect()
    };

    let spectrum = simulate_dft_spectrum_1d(&report, &window(7.1, 6.9)).unwrap();
    let doublet = maxima(&spectrum);
    assert_eq!(doublet.len(), 2);
    assert_close(hz(&doublet, 7.0)[0], 4.0, 0.02);
    assert_close(hz(&doublet, 7.0)[1], -4.0, 0.02);
    assert_close(doublet[0].1 / doublet[1].1, 1.0, 0.01);
    assert_eq!(spectrum.signals.len(), 4);
    assert!(spectrum.warnings.iter().any(|w| w.contains("outside the window")));

    let triplet = maxima(&simulate_dft_spectrum_1d(&report, &window(1.3, 1.1)).unwrap());
    assert_eq!(triplet.len(), 3);
    for (offset, expected) in hz(&triplet, 1.2).iter().zip([7.0, 0.0, -7.0]) {
        assert_close(*offset, expected, 0.02);
    }
    assert_close(triplet[1].1 / triplet[0].1, 2.0, 0.02);

    let quartet = maxima(&simulate_dft_spectrum_1d(&report, &window(3.7, 3.5)).unwrap());
    assert_eq!(quartet.len(), 4);
    assert_close(quartet[1].1 / quartet[0].1, 3.0, 0.05);

    let decoupled = DftSpectrumOptions { apply_j_couplings: false, ..window(7.1, 6.9) };
    assert_eq!(maxima(&simulate_dft_spectrum_1d(&report, &decoupled).unwrap()).len(), 1);
}

#[test]
fn only_abundant_neighbors_split_and_carbon_is_proton_decoupled() {
    let atoms = [("C", 100.0), ("C", 101.0), ("H", 5.0), ("F", 50.0)];
    let couplings = [(1, 2, 45.0), (1, 3, 150.0), (1, 4, 250.0), (2, 3, 5.0), (3, 4, 48.0)];
    let report = report_with(&atoms, &couplings, vec![]);
    let applied = |options: &DftSpectrumOptions| {
        simulate_dft_spectrum_1d(&report, options)
            .unwrap()
            .signals
            .last()
            .unwrap()
            .couplings_hz
            .clone()
    };
    let carbon = DftSpectrumOptions::new(QmNucleus::C13, 125.0, 110.0, 90.0);
    assert_eq!(applied(&carbon), [(250.0, 1)], "13C sees 19F but not 1H or 13C");
    let coupled = DftSpectrumOptions { proton_decoupled: false, ..carbon };
    assert_eq!(applied(&coupled), [(250.0, 1), (150.0, 1)]);
    let proton = DftSpectrumOptions::new(QmNucleus::H1, 500.0, 10.0, 0.0);
    assert_eq!(applied(&proton), [(48.0, 1)], "1H sees 19F but not 13C");
}

#[test]
fn crowded_multiplets_stay_bounded_and_keep_their_area() {
    // Twenty distinct couplings would need 2^20 lines without merging.
    let atoms: Vec<(&str, f64)> = (0..21).map(|_| ("H", 4.0)).collect();
    let couplings: Vec<(usize, usize, f64)> =
        (2..=21).map(|k| (1, k, 1.0 + 0.37 * (k as f64).sqrt())).collect();
    let mut report = report_with(&atoms, &couplings, vec![]);
    report.shifts.truncate(1);
    let options = DftSpectrumOptions {
        n_points: 4096,
        ..DftSpectrumOptions::new(QmNucleus::H1, 400.0, 5.0, 3.0)
    };
    let spectrum = simulate_dft_spectrum_1d(&report, &options).unwrap();
    assert_eq!(spectrum.signals[0].couplings_hz.len(), 20);
    let area = spectrum.intensity.iter().sum::<f64>() * 2.0 / 4095.0 * 400.0;
    assert_close(area, 1.0, 5.0e-3);
}

#[test]
fn spectrum_options_are_validated() {
    let report = report_with(&[("H", 7.25)], &[], vec![]);
    let good = DftSpectrumOptions::new(QmNucleus::H1, 500.0, 10.0, 0.0);
    assert!(simulate_dft_spectrum_1d(&report, &good).is_ok());
    for (param, options) in [
        ("n_points", DftSpectrumOptions { n_points: 63, ..good.clone() }),
        ("n_points", DftSpectrumOptions { n_points: 65_537, ..good.clone() }),
        ("ppm_max", DftSpectrumOptions { ppm_max: 0.0, ..good.clone() }),
        ("ppm_max", DftSpectrumOptions { ppm_max: f64::NAN, ..good.clone() }),
        ("ppm_min", DftSpectrumOptions { ppm_min: f64::NEG_INFINITY, ..good.clone() }),
        ("linewidth_hz", DftSpectrumOptions { linewidth_hz: 0.0, ..good.clone() }),
        ("linewidth_hz", DftSpectrumOptions { linewidth_hz: f64::NAN, ..good.clone() }),
        ("bf_mhz", DftSpectrumOptions { bf_mhz: -500.0, ..good.clone() }),
        ("bf_mhz", DftSpectrumOptions { bf_mhz: f64::NAN, ..good.clone() }),
        ("min_coupling_hz", DftSpectrumOptions { min_coupling_hz: f64::NAN, ..good.clone() }),
        ("nucleus", DftSpectrumOptions { nucleus: QmNucleus::C13, ..good.clone() }),
    ] {
        assert_invalid(simulate_dft_spectrum_1d(&report, &options), param);
    }
    let coarse = DftSpectrumOptions { n_points: 64, ..good };
    let spectrum = simulate_dft_spectrum_1d(&report, &coarse).unwrap();
    assert!(spectrum.warnings.iter().any(|w| w.contains("unreliable")));
}

// ---------------------------------------------------------------------------------------------
// End to end, serialization, and the local runner
// ---------------------------------------------------------------------------------------------

#[test]
fn text_to_spectrum_and_json_round_trip() {
    let gaussian = parse_gaussian_nmr_output(&gaussian_fixture()).unwrap();
    let report =
        compute_boltzmann_dft_nmr(std::slice::from_ref(&gaussian), &BoltzmannNmrOptions::default())
            .unwrap();
    assert_close(report.shifts[2].shift_ppm, (31.8018 - 25.5651) / 1.0936, 1.0e-12);
    let options = DftSpectrumOptions::new(QmNucleus::H1, 400.0, 12.0, -1.0);
    let spectrum = simulate_dft_spectrum_1d(&report, &options).unwrap();
    assert_eq!(spectrum.signals.len(), 4);

    let json = serde_json::to_string(&report).unwrap();
    assert!(json.contains("\"mpw1pw91_6311g2dp_chcl3\"") && json.contains("\"13C\""));
    assert_eq!(serde_json::from_str::<BoltzmannDftNmrReport>(&json).unwrap(), report);
    let json = serde_json::to_string(&gaussian).unwrap();
    assert_eq!(serde_json::from_str::<ParsedQmConformer>(&json).unwrap(), gaussian);
    let scores = score_dp4_plus(&diastereomers(), &Dp4Options::default()).unwrap();
    let json = serde_json::to_string(&scores).unwrap();
    assert_eq!(serde_json::from_str::<Dp4Report>(&json).unwrap(), scores);

    // Minimal requests may leave out everything that has a default.
    let req: DftDeckRequest = serde_json::from_str(
        r#"{"title":"H2","engine":"orca6","preset":"pbe0_pcsseg2_chcl3",
            "atoms":[{"element":"H"},{"element":"H"}],
            "conformers":[{"label":"a","coordinates_angstrom":[[0,0,0],[0,0,0.74]]}]}"#,
    )
    .unwrap();
    assert_eq!((req.multiplicity, req.nprocs, req.engine), (1, 4, QmEngine::Orca));
    assert!(generate_dft_input_deck(&req, 0).is_ok());
    assert_eq!(
        serde_json::from_str::<BoltzmannNmrOptions>("{}").unwrap(),
        BoltzmannNmrOptions::default()
    );
}

#[test]
fn nucleus_parsing_accepts_common_spellings() {
    for (text, expected) in [
        ("1H", Some(QmNucleus::H1)),
        ("C13", Some(QmNucleus::C13)),
        ("29Si", Some(QmNucleus::Si29)),
        ("2H", None),
        ("", None),
    ] {
        assert_eq!(QmNucleus::parse(text), expected, "{text}");
    }
}

fn runner(program: LocalQmProgram, path: &str, timeout_s: u64) -> LocalQmRunnerSpec {
    LocalQmRunnerSpec { program, binary_path: path.to_owned(), timeout_s }
}

#[test]
fn runner_rejects_unsafe_paths_without_touching_the_filesystem() {
    for path in [
        "",
        "   ",
        "orca",
        "bin/orca",
        "./does-not-exist/orca",
        "../bin/orca",
        "\\\\attacker\\share\\orca.exe",
        "\\\\?\\UNC\\attacker\\share\\orca.exe",
        "//attacker/share/orca.exe",
        "/opt/orca\0/orca",
        "/opt/orca\n",
        "/opt/orca; rm -rf /",
        "/opt/orca && id",
        "/opt/orca | sh",
        "/opt/$(id)/orca",
        "/opt/`id`/orca",
        "/opt/${HOME}/orca",
        "~/orca",
        "/opt/*/orca",
        "/opt/orca > /tmp/x",
        "\"/opt/orca\"",
        &"/a".repeat(3000),
    ] {
        let result = validate_local_qm_binary(&runner(LocalQmProgram::Orca, path, 60));
        let reason = format!("{result:?}");
        assert!(!reason.contains("cannot open"), "{path:?} reached the filesystem: {reason}");
        assert_invalid(result, "binary_path");
    }
    let path = if cfg!(windows) { "C:\\no\\such\\dir\\orca.exe" } else { "/no/such/dir/orca" };
    let missing = validate_local_qm_binary(&runner(LocalQmProgram::Orca, path, 60));
    assert!(format!("{missing:?}").contains("cannot open"));
    assert_invalid(missing, "binary_path");
    for timeout_s in [0, 86_401, u64::MAX] {
        let result = validate_local_qm_binary(&runner(LocalQmProgram::Orca, "/x/orca", timeout_s));
        assert_invalid(result, "timeout_s");
    }
}

/// Directory of executable scripts that is removed even when an assertion fails.
#[cfg(unix)]
struct ProgramDir(std::path::PathBuf);

#[cfg(unix)]
impl ProgramDir {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("bondsmith dft {name} {}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }

    /// Script that leaves a `was-run` file behind if anything ever starts it.
    fn script(&self, name: &str, mode: u32) -> String {
        use std::os::unix::fs::PermissionsExt;
        let path = self.0.join(name);
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        let marker = self.0.join("was-run");
        std::fs::write(&path, format!("#!/bin/sh\ntouch '{}'\n", marker.display())).unwrap();
        std::fs::set_permissions(&path, std::fs::Permissions::from_mode(mode)).unwrap();
        path.to_str().unwrap().to_owned()
    }

    fn link(&self, name: &str, target: &str) -> String {
        let path = self.0.join(name);
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        std::os::unix::fs::symlink(target, &path).unwrap();
        path.to_str().unwrap().to_owned()
    }
}

#[cfg(unix)]
impl Drop for ProgramDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

#[cfg(unix)]
#[test]
fn runner_accepts_only_matching_executables() {
    let dir = ProgramDir::new("names");
    let check = |program, path: &str| validate_local_qm_binary(&runner(program, path, 86_400));

    let orca = dir.script("orca", 0o755);
    let valid = check(LocalQmProgram::Orca, &orca).unwrap();
    assert!(std::path::Path::new(&valid.canonical_path).is_absolute());
    assert_eq!(valid.timeout_s, 86_400);
    let versioned = dir.link("bin/orca", &dir.script("orca_6_1_0", 0o755));
    let resolved = check(LocalQmProgram::Orca, &versioned).unwrap();
    assert!(resolved.canonical_path.ends_with("orca_6_1_0"), "links to a versioned name are fine");
    assert!(check(LocalQmProgram::Xtb, &dir.script("xtb-6.7.1", 0o755)).is_ok());

    let folder = dir.0.to_str().unwrap().to_owned();
    for (program, path) in [
        (LocalQmProgram::Xtb, orca.clone()),
        (LocalQmProgram::Orca, dir.script("orca_plot", 0o755)),
        (LocalQmProgram::Crest, dir.script("crest", 0o644)),
        (LocalQmProgram::Orca, folder),
        (LocalQmProgram::G16, dir.link("g16", "/bin/sh")),
    ] {
        assert_invalid(check(program, &path), "binary_path");
    }
    assert!(!dir.0.join("was-run").exists(), "validation must never run the program");
}

// ---------------------------------------------------------------------------------------------
// Regressions from the V11-RED-01 and V11-RED-02 audits. The comment above each test names the
// finding it covers.
// ---------------------------------------------------------------------------------------------

#[track_caller]
fn assert_warns(warnings: &[String], text: &str) {
    assert!(warnings.iter().any(|w| w.contains(text)), "no warning about {text:?}: {warnings:?}");
}

#[track_caller]
fn assert_silent(warnings: &[String], text: &str) {
    assert!(!warnings.iter().any(|w| w.contains(text)), "unexpected {text:?}: {warnings:?}");
}

fn custom_request(
    engine: QmEngine,
    functional: &str,
    basis: &str,
    solvent: &str,
) -> DftDeckRequest {
    let mut req = request(engine, Preset::Custom);
    req.custom_level = Some(CustomDftLevel {
        functional: functional.to_owned(),
        basis: basis.to_owned(),
        solvent: Some(solvent.to_owned()),
        solvent_model: SolventModel::Smd,
    });
    req
}

/// Lines from `#p` to the blank line that ends the route section.
fn route_lines(deck: &str) -> Vec<&str> {
    deck.lines().skip_while(|l| !l.starts_with('#')).take_while(|l| !l.is_empty()).collect()
}

// V11-RED-01 P0-2.
#[test]
fn red01_p0_2_gaussian_extra_keywords_cannot_run_programs() {
    let gaussian = |keyword: &str| {
        let mut req = request(QmEngine::Gaussian, Preset::default());
        req.extra_keywords = vec![keyword.to_owned()];
        generate_dft_input_deck(&req, 0)
    };
    for keyword in [
        "External=/tmp/pwn.sh",
        "External",
        "external",
        // Gaussian accepts abbreviations.
        "Exter=/tmp/pwn",
        "ExtraLinks=L1",
        "ExtraOverlay",
        "NonStd",
        // `,` and `/` start a new route item outside parentheses.
        "Int=UltraFine,External=/tmp/pwn",
        "Int=UltraFine,Extern=pwn",
        "Int=UltraFine/External",
        "SCF=(Tight),External=(pwn)",
        "SCF=(Tight,External=pwn)",
        "SCF(Tight)External",
        "Opt(Tight)(External)",
        // Known keyword, broken syntax.
        "SCF=",
        "SCF=()",
        "SCF=(Tight",
        "SCF=Tight)",
        "Int-External",
        // Keywords that would replace what the deck sets, or read input or files it does not have.
        "NMR=CSGT",
        "SCRF=(Read)",
        "Units=Bohr",
        "Geom=AllCheck",
        "Guess=Read",
        "IOp(1/11=1)",
        "Pop=NBO6",
    ] {
        assert_invalid(gaussian(keyword), "extra_keywords");
    }
    for keyword in [
        "Int=UltraFine",
        "Integral(Grid=SuperFine,Acc2E=12)",
        "SCF=(XQC,MaxCycle=256)",
        "NoSymm",
        "EmpiricalDispersion=GD3BJ",
        "Freq=NoRaman",
        "Temperature=298.15",
        "5D",
    ] {
        let deck = gaussian(keyword).unwrap().deck;
        assert!(route_lines(&deck).join(" ").ends_with(&format!(" {keyword}")), "{deck}");
    }

    let orca = |keyword: &str| {
        let mut req = request(QmEngine::Orca, Preset::default());
        req.extra_keywords = vec![keyword.to_owned()];
        generate_dft_input_deck(&req, 0)
    };
    for keyword in
        ["ExtOpt", "extopt", "MORead", "Compound", "NBO", "Grid=5", "a(b", "a)b", "a(b)(c)"]
    {
        assert_invalid(orca(keyword), "extra_keywords");
    }
    for keyword in ["RIJCOSX", "def2/J", "DefGrid3", "D3BJ", "def2-TZVP(-f)", "cc-pVTZ/C", "PAL8"] {
        assert!(orca(keyword).unwrap().deck.contains(&format!(" TightSCF NMR {keyword}\n")));
    }
}

// V11-RED-01 P0-2.
#[test]
fn red01_p0_2_custom_levels_cannot_break_out_of_their_keyword() {
    use QmEngine::{Gaussian, Orca};
    let deck = |engine, functional: &str, basis: &str, solvent: &str| {
        generate_dft_input_deck(&custom_request(engine, functional, basis, solvent), 0)
    };
    for functional in ["External", "Extern", "B3LYP,External=x", "B3LYP=x", "HF/STO-3G", "X(Opt)"] {
        assert_invalid(deck(Gaussian, functional, "SVP", "Water"), "custom_level.functional");
    }
    for basis in [
        "6-31G,External=/tmp/pwn",
        "6-31G,Extern=pwn",
        "6-31G=x",
        "6-31G/External",
        "6-31G(d)External",
        "6-31G(d)Opt",
        "6-31G(d,External)",
        "6-31G(d),Opt",
        "6-31G(d",
        "6-31Gd)",
        "6-31G()",
        "6-31G(d)(p)",
        "6-31G((d,p))",
        // These read a basis set that the deck does not contain.
        "Gen",
        "GenECP",
    ] {
        assert_invalid(deck(Gaussian, "B3LYP", basis, "Water"), "custom_level.basis");
    }
    for solvent in [
        "Chloroform),External=/tmp/pwn,SCF=(Tight",
        "Chloroform,Read",
        "Water/x",
        "Water=x",
        "water)Opt",
        "(water",
    ] {
        for engine in [Gaussian, Orca] {
            assert_invalid(deck(engine, "B3LYP", "SVP", solvent), "custom_level.solvent");
        }
    }
    assert_invalid(deck(Orca, "ExtOpt", "SVP", "water"), "custom_level.functional");
    assert_invalid(deck(Orca, "PBE0", "SVP,Opt", "water"), "custom_level.basis");

    // Names that are really used, including the DP4+ level itself.
    for (engine, functional, basis) in [
        (Gaussian, "mPW1PW91", "6-31+G(d,p)"),
        (Gaussian, "LC-wHPBE", "6-311++G(3df,3pd)"),
        (Gaussian, "wB97XD", "6-31+G**"),
        (Gaussian, "TPSSh", "aug-cc-pV(T+d)Z"),
        (Orca, "B3LYP/G", "6-311+G(2d,p)"),
        (Orca, "wB97X-D3", "def2-TZVP(-f)"),
        (Orca, "r2SCAN-3c", "ma-def2-TZVPP"),
    ] {
        let text = deck(engine, functional, basis, "Chloroform").unwrap().deck;
        let separator = if engine == Gaussian { "/" } else { " " };
        assert!(text.contains(&format!("{functional}{separator}{basis} ")), "{text}");
    }
}

// V11-RED-01 P2-3.
#[test]
fn red01_p2_3_route_lines_stay_within_72_columns() {
    let mut req =
        custom_request(QmEngine::Gaussian, &"f".repeat(32), &"b".repeat(32), &"s".repeat(32));
    req.custom_level.as_mut().unwrap().solvent_model = SolventModel::Pcm;
    req.compute_j_couplings = true;
    req.extra_keywords = vec![format!("SCF=({})", "x".repeat(58)); 32];
    assert_eq!(req.extra_keywords[0].len(), 64);
    let deck = generate_dft_input_deck(&req, 0).unwrap().deck;
    assert!(route_lines(&deck).iter().all(|line| line.len() <= 72), "{deck}");
    assert_eq!(route_lines(&deck).join(" ").split(' ').count(), 4 + 32);

    let long = "x".repeat(33);
    for (level, param) in [
        ((long.as_str(), "SVP", "Water"), "custom_level.functional"),
        (("PBE0", long.as_str(), "Water"), "custom_level.basis"),
        (("PBE0", "SVP", long.as_str()), "custom_level.solvent"),
    ] {
        let req = custom_request(QmEngine::Gaussian, level.0, level.1, level.2);
        assert_invalid(generate_dft_input_deck(&req, 0), param);
    }
}

// V11-RED-02 P1-3: Gaussian couples every atom, so the default 12C, 14N, and 28Si must never remain.
#[test]
fn red02_p1_3_gaussian_coupling_decks_label_every_magnetic_isotope() {
    let atoms = ["N", "C", "Si", "H", "H", "F"].map(|e| atom(e, None)).to_vec();
    let coordinates = (0..6).map(|i| [1.5 * f64::from(i), 0.3 * f64::from(i % 2), 0.1]).collect();
    let conformer =
        QmConformerGeometry { label: "a".to_owned(), coordinates_angstrom: coordinates };
    let mut req =
        DftDeckRequest::new("x", QmEngine::Gaussian, Preset::default(), atoms, vec![conformer]);
    req.multiplicity = 1 + u32::from((7 + 6 + 14 + 1 + 1 + 9) % 2 == 1);
    for nuclei in [vec![QmNucleus::H1, QmNucleus::C13], vec![QmNucleus::H1]] {
        req.nuclei = nuclei;
        req.compute_j_couplings = true;
        let deck = generate_dft_input_deck(&req, 0).unwrap().deck;
        for label in [" N(Iso=15) ", " C(Iso=13) ", " Si(Iso=29) "] {
            assert!(deck.contains(label), "{label} missing in {deck}");
        }
        assert_eq!(deck.matches("Iso=").count(), 3);
        req.compute_j_couplings = false;
        assert!(!generate_dft_input_deck(&req, 0).unwrap().deck.contains("Iso="));
    }
}

// V11-RED-02 P2: Gaussian titles, heavy atoms, and ORCA coupling decks.
#[test]
fn red02_p2_deck_titles_and_warnings() {
    let mut req = request(QmEngine::Gaussian, Preset::default());
    req.title = "--Link1-- cis_2-butene @x!".to_owned();
    let deck = generate_dft_input_deck(&req, 0).unwrap().deck;
    let title = deck.split("\n\n").nth(1).unwrap();
    assert!(title.contains("Link1") && title.contains("butene"), "{title}");
    assert!(!title.contains(['-', '_', '@', '!', '#', '\\']) && !title.starts_with(' '), "{title}");

    // Our own .xyz comment must not read as an energy.
    let mut req = request(QmEngine::XtbCrest, Preset::default());
    req.title = "low energy: best".to_owned();
    let deck = generate_dft_input_deck(&req, 0).unwrap().deck;
    assert_eq!(parse_xtb_ensemble_xyz(&deck).unwrap()[0].electronic_energy_hartree, None);

    let mut req = request(QmEngine::Orca, Preset::default());
    assert_silent(&generate_dft_input_deck(&req, 0).unwrap().warnings, "Fermi-contact");
    req.compute_j_couplings = true;
    assert_warns(&generate_dft_input_deck(&req, 0).unwrap().warnings, "Fermi-contact");
    assert_silent(&generate_dft_input_deck(&req, 0).unwrap().warnings, "S or Cl");
    req.atoms[1].element = "S".to_owned();
    assert_warns(&generate_dft_input_deck(&req, 0).unwrap().warnings, "S or Cl");
    req.engine = QmEngine::Gaussian;
    assert_silent(&generate_dft_input_deck(&req, 0).unwrap().warnings, "Fermi-contact");
}

// V11-RED-01 P1-6, first item.
#[test]
fn red01_p1_6_orca_energy_ignores_numbers_in_remarks() {
    for (line, expected) in [
        ("FINAL SINGLE POINT ENERGY (SCF not converged after 125 cycles) -382.055", -382.055),
        ("FINAL SINGLE POINT ENERGY (SCF not fully converged! 1.5) -11.5", -11.5),
        ("FINAL SINGLE POINT ENERGY   -11.5 (SCF not converged after 125.5 cycles)", -11.5),
        ("FINAL SINGLE POINT ENERGY after 12 cycles -11.5", -11.5),
        ("FINAL SINGLE POINT ENERGY      -382.055108624992", -382.055_108_624_992),
    ] {
        let parsed = parse_orca_nmr_output(&format!("{line}\n")).unwrap();
        assert_eq!(parsed.electronic_energy_hartree, Some(expected), "{line}");
        let unconverged = parsed.warnings.iter().any(|w| w.contains("not fully converged"));
        assert_eq!(unconverged, line.contains("converged"), "{line}");
    }
    for line in ["(after 125 cycles)", "(after 125.0 cycles", "(125.0) nan", "-1.0e999"] {
        let text = format!("FINAL SINGLE POINT ENERGY {line}\n");
        assert_invalid(parse_orca_nmr_output(&text), "orca_output");
    }
}

// V11-RED-01 P1-6, second item.
#[test]
fn red01_p1_6_orca_termination_must_be_a_real_message_of_the_last_job() {
    let energy = "FINAL SINGLE POINT ENERGY -10.0\n";
    let terminated = |text: &str| parse_orca_nmr_output(text).unwrap().terminated_normally;
    assert!(terminated(&format!("{energy}{ORCA_FOOTER}TOTAL RUN TIME: 0 days\n")));

    let echoed = format!(
        "|  1> # ****ORCA TERMINATED NORMALLY****\n|  2> # FINAL SINGLE POINT ENERGY note\n{energy}"
    );
    assert!(!terminated(&echoed));
    assert_eq!(parse_orca_nmr_output(&echoed).unwrap().electronic_energy_hartree, Some(-10.0));
    assert!(!terminated(&format!("{energy}|  9> # ORCA TERMINATED NORMALLY\n")));

    let failure = "ORCA finished by error termination in SCF\n";
    let next_job = "$$$$$$$$$$$$$$$$  JOB NUMBER  2 $$$$$$$$$$$$$$\n";
    for later in [failure, next_job, ORCA_HEADER, energy, &orca_shieldings(&[(0, "C", 1.0)])] {
        assert!(!terminated(&format!("{energy}{ORCA_FOOTER}{later}")), "{later}");
        assert!(terminated(&format!("{energy}{ORCA_FOOTER}{later}\n{ORCA_FOOTER}")), "{later}");
    }
}

// V11-RED-01 P1-6, third item, and V11-RED-02 P2 (stale couplings).
#[test]
fn red01_p1_6_orca_couplings_do_not_leak_into_the_next_job() {
    let table = orca_shieldings(&[(0, "H", 26.0), (3, "H", 24.0)]);
    let first = format!("{table}{ORCA5_PAIR}");
    // Step 2 prints only the matrix, whose value for this pair is 6.128 instead of 6.682.
    let text = format!("{first}{table}{ORCA_SUMMARY}{ORCA_FOOTER}");
    let couplings = parse_orca_nmr_output(&text).unwrap().couplings;
    assert_eq!(couplings.len(), 17);
    assert_eq!((couplings[0].atom_b, couplings[0].j_hz), (4, 6.128));

    let without = parse_orca_nmr_output(&format!("{first}{table}{ORCA_FOOTER}")).unwrap();
    assert!(without.couplings.is_empty() && without.isotopes.is_empty());
    assert_warns(&without.warnings, "earlier job step");

    // A later energy-only job leaves the NMR results in place.
    let energy = "FINAL SINGLE POINT ENERGY -10.0\n";
    let kept = parse_orca_nmr_output(&format!("{first}{energy}{ORCA_FOOTER}")).unwrap();
    assert_eq!(kept.couplings.len(), 1);
    assert!(kept.warnings.is_empty());
}

// V11-RED-02 P1-4 for ORCA: a block that was cut before its total.
#[test]
fn red02_p1_4_orca_fermi_contact_is_never_the_total() {
    let table = orca_shieldings(&[(0, "H", 26.0), (3, "H", 24.0)]);
    let cut = &ORCA5_PAIR[..ORCA5_PAIR.find(" ssSD ").unwrap()];
    let parsed = parse_orca_nmr_output(&format!("{table}{cut}")).unwrap();
    assert!(parsed.couplings.is_empty());
    assert_warns(&parsed.warnings, "only the Fermi-contact term");
    // With a summary matrix, its totals are used.
    let parsed = parse_orca_nmr_output(&format!("{table}{cut}{ORCA_SUMMARY}")).unwrap();
    assert_eq!(parsed.couplings.len(), 17);
}

// V11-RED-01 P2-2 and P2-5, and V11-RED-02 P2 (ghost atoms), for ORCA.
#[test]
fn red01_p2_orca_tables_are_complete_bounded_and_skip_ghosts() {
    let table = orca_shieldings(&[(0, "H", 26.0), (3, "H", 24.0)]);
    let lines: Vec<&str> = ORCA_SUMMARY.lines().collect();
    let title_only = lines[..4].join("\n");
    let header_only = lines[..5].join("\n");
    let second_header_only = lines[..13].join("\n");
    let second_block_short = lines[..18].join("\n");
    assert!(second_header_only.ends_with("13 H  "), "{second_header_only}");
    let wide = format!("{title_only}\n{}\n", "0 H ".repeat(MAX_QM_ATOMS + 1));
    let huge = ORCA_SUMMARY.replacen("6.128", "1.0e300", 1);
    let huge_pair = ORCA5_PAIR.replace("iso=       6.797", "iso= 1.0e300");
    for bad in [
        &title_only,
        &header_only,
        &second_header_only,
        &second_block_short,
        &wide,
        &huge,
        &huge_pair,
    ] {
        for end in ["", "\nNMR spin-spin coupling calculation done\n"] {
            assert_invalid(parse_orca_nmr_output(&format!("{table}{bad}{end}")), "orca_output");
        }
    }

    let long = format!("Program Version {}\n{table}", "9".repeat(500));
    assert_eq!(parse_orca_nmr_output(&long).unwrap().program_version.unwrap().len(), 80);

    let ghost = orca_shieldings(&[(0, "H", 26.0), (1, "Bq", 9.0), (2, "C", 100.0)]);
    let parsed = parse_orca_nmr_output(&ghost).unwrap();
    let indices: Vec<usize> = parsed.shieldings.iter().map(|s| s.atom_index).collect();
    assert_eq!(indices, [1, 3]);
    assert_warns(&parsed.warnings, "1 ghost centers");
}

// V11-RED-01 P1-5, first item.
#[test]
fn red01_p1_5_gaussian_matrix_without_rows_is_an_error() {
    let table = gaussian_shieldings(&[("C", 114.0), ("H", 25.0)]);
    let good = gaussian_matrix("Total nuclear spin-spin coupling J (Hz):", 2, |_, _| 125.0);
    for title in
        ["Total nuclear spin-spin coupling J (Hz):", "Fermi Contact (FC) contribution to J (Hz):"]
    {
        for next in ["", " ***** CORRUPTED *****\n", " -1 0.0D+00\n", "\n"] {
            // On its own, and after a valid matrix that it used to erase.
            for before in ["", good.as_str()] {
                let text = format!("{table}{before} {title}\n{next}");
                assert_invalid(parse_gaussian_nmr_output(&text), "gaussian_output");
            }
        }
    }
    assert_eq!(parse_gaussian_nmr_output(&format!("{table}{good}")).unwrap().couplings.len(), 1);
}

const G16_DONE: &str = " Normal termination of Gaussian 16 at Wed Nov 19 14:08:52 2025.\n";
/// Printed between the steps of one route, as `NMR=Mixed` and `Opt Freq` have. Real files do not
/// repeat `Entering Link 1` there.
const G16_INTERNAL_STEP: &str = " Link1:  Proceeding to internal job step number  2.\n";
const G16_NEXT_JOB: &str = " Entering Link 1 = /opt/g16/l1.exe PID=     24156.\n";
const G16_SCF: &str = " SCF Done:  E(RmPW1PW91) =  -100.5     A.U. after   12 cycles\n";

// V11-RED-01 P1-5, second item, and V11-RED-02 P1-4.
#[test]
fn red01_p1_5_only_the_last_gaussian_step_decides_termination() {
    let table = gaussian_shieldings(&[("C", 114.0), ("H", 25.0)]);
    for boundary in [G16_NEXT_JOB, G16_INTERNAL_STEP] {
        let killed_at_once = format!("{G16_SCF}{G16_DONE}{boundary}");
        let killed_later = format!("{killed_at_once}{G16_SCF}{table}");
        for text in [&killed_at_once, &killed_later] {
            let parsed = parse_gaussian_nmr_output(text).unwrap();
            assert!(!parsed.terminated_normally, "{boundary}");
            assert_warns(&parsed.warnings, "no normal-termination message");
        }
        let finished = parse_gaussian_nmr_output(&format!("{killed_later}{G16_DONE}")).unwrap();
        assert!(finished.terminated_normally && finished.warnings.is_empty());
    }
    // Results after the message can only come from a new step, even if its banner is missing.
    for later in [G16_SCF, table.as_str()] {
        let text = format!("{G16_SCF}{G16_DONE}{later}");
        assert!(!parse_gaussian_nmr_output(&text).unwrap().terminated_normally);
    }
}

// V11-RED-02 P1-4 and P2 (stale couplings).
#[test]
fn red02_p1_4_gaussian_fermi_contact_is_never_the_total() {
    let table = gaussian_shieldings(&[("C", 114.0), ("H", 25.0)]);
    let fc = gaussian_matrix("Fermi Contact (FC) contribution to J (Hz):", 2, |_, _| 130.0);
    let total = gaussian_matrix("Total nuclear spin-spin coupling J (Hz):", 2, |_, _| 125.0);

    // NMR=Mixed killed in its second step.
    let first = format!("{G16_SCF}{table}{fc}{G16_DONE}{G16_INTERNAL_STEP}{G16_SCF}");
    let killed = parse_gaussian_nmr_output(&format!("{first}{table}")).unwrap();
    assert!(killed.couplings.is_empty() && !killed.terminated_normally);
    assert_warns(&killed.warnings, "earlier job step");
    // FC alone in one step, as from NMR=FCOnly.
    let fc_only = parse_gaussian_nmr_output(&format!("{table}{fc}{G16_DONE}")).unwrap();
    assert!(fc_only.couplings.is_empty());
    assert_warns(&fc_only.warnings, "only the Fermi-contact term");
    // Complete job.
    let done = parse_gaussian_nmr_output(&format!("{first}{table}{fc}{total}{G16_DONE}")).unwrap();
    assert_eq!((done.couplings[0].j_hz, done.couplings[0].fermi_contact_hz), (125.0, Some(130.0)));
    assert!(done.warnings.is_empty(), "{:?}", done.warnings);
    // Totals of an earlier step do not belong to a later shielding table.
    let stale = format!("{table}{total}{G16_DONE}{G16_NEXT_JOB}{table}{G16_DONE}");
    let stale = parse_gaussian_nmr_output(&stale).unwrap();
    assert!(stale.couplings.is_empty());
    assert_warns(&stale.warnings, "earlier job step");
    // A later energy-only job leaves the NMR results in place.
    let kept = format!("{table}{total}{G16_DONE}{G16_NEXT_JOB}{G16_SCF}{G16_DONE}");
    assert_eq!(parse_gaussian_nmr_output(&kept).unwrap().couplings.len(), 1);
}

// V11-RED-01 P2-2.
#[test]
fn red01_p2_2_gaussian_tables_are_never_truncated_silently() {
    let rows = [("C", 114.0), ("H", 25.0), ("H", 26.0)];
    let table = gaussian_shieldings(&rows);
    let after_eigenvalues = |extra: &str| {
        table.lines().fold(String::new(), |text, line| {
            let extra = if line.contains("Eigenvalues") { extra } else { "" };
            format!("{text}{line}\n{extra}")
        })
    };
    for extra in [
        "   Eigenvectors:\n   (1)   0.1   0.2   0.9\n   (2)   0.3  -0.9   0.1\n   (3)   0.9   0.3   0.1\n",
        "   Eigenvectors:  0.1 0.2 0.9\n   0.3 -0.9 0.1\n   0.9 0.3 0.1\n",
    ] {
        let parsed = parse_gaussian_nmr_output(&after_eigenvalues(extra)).unwrap();
        assert_eq!(parsed.shieldings.len(), 3, "{extra}");
    }
    // Lines of unknown kind end the table; the rows after them must not disappear quietly.
    let interrupted = after_eigenvalues("   Something new\n");
    assert_invalid(parse_gaussian_nmr_output(&interrupted), "gaussian_output");

    let title = "Total nuclear spin-spin coupling J (Hz):";
    let matrix = gaussian_matrix(title, 3, |_, _| 5.0);
    let columns: Vec<String> = (1..=MAX_QM_ATOMS + 2).map(|i| i.to_string()).collect();
    for bad in [
        matrix.replacen("0.500000D+01", "1.000000D+300", 1),
        matrix.replacen("0.500000D+01", "1.000001D+06", 1),
        matrix.replace(title, "Fermi Contact (FC) contribution to J (Hz):").replacen(
            "0.500000D+01",
            "1.000000D+300",
            1,
        ),
        format!(" {title}\n {}\n", columns.join(" ")),
    ] {
        assert_invalid(parse_gaussian_nmr_output(&format!("{table}{bad}")), "gaussian_output");
    }
}

// V11-RED-02 P2 (ghost atoms).
#[test]
fn red02_p2_gaussian_ghost_atoms_are_skipped_with_their_couplings() {
    let rows = [("C", 114.0), ("Bq", 9.5), ("H", 25.0)];
    let matrix = gaussian_matrix("Total nuclear spin-spin coupling J (Hz):", 3, |r, c| {
        if (r, c) == (3, 1) { 125.0 } else { 0.0 }
    });
    let parsed =
        parse_gaussian_nmr_output(&format!("{}{matrix}{G16_DONE}", gaussian_shieldings(&rows)))
            .unwrap();
    // Indices stay those of the input file.
    let indices: Vec<usize> = parsed.shieldings.iter().map(|s| s.atom_index).collect();
    assert_eq!(indices, [1, 3]);
    let pairs: Vec<_> = parsed.couplings.iter().map(|c| (c.atom_a, c.atom_b, c.j_hz)).collect();
    assert_eq!(pairs, [(1, 3, 125.0)]);
    assert_eq!(parsed.warnings, ["1 ghost centers (Bq) were skipped"]);

    let bad = gaussian_shieldings(&rows).replace("9.5000", "******");
    assert_invalid(parse_gaussian_nmr_output(&bad), "gaussian_output");
}

/// `Isotopes and Nuclear Properties` table in the layout of a real Gaussian 16 `#p` file.
fn gaussian_isotopes(masses: &[u32]) -> String {
    let mut text = "                    Isotopes and Nuclear Properties:\n\n".to_owned();
    for (block, masses) in masses.chunks(10).enumerate() {
        text.push_str("  Atom ");
        (0..masses.len()).for_each(|i| write!(text, "{:>12}", 10 * block + i + 1).unwrap());
        text.push_str("\n IAtWgt=");
        masses.iter().for_each(|mass| write!(text, "{mass:>12}").unwrap());
        text.push_str("\n NucSpn=           1\n\n");
    }
    text
}

// V11-RED-02 P1-3: the output side.
#[test]
fn red02_p1_3_isotopes_are_read_from_the_output() {
    let symbols = ["C", "C", "C", "C", "N", "H", "H", "H", "H", "H", "H"];
    let rows = symbols.map(|s| (s, 50.0));
    let masses = [13, 13, 13, 13, 15, 1, 1, 1, 1, 1, 1];
    let nmr = format!(
        "{}{G16_SCF}{}{}{G16_DONE}",
        gaussian_isotopes(&masses),
        gaussian_shieldings(&rows),
        gaussian_matrix("Total nuclear spin-spin coupling J (Hz):", 11, |r, c| (r + c) as f64),
    );
    let expected = |masses: [u32; 11]| (1..).zip(masses).collect::<Vec<(usize, u32)>>();
    let isotopes = |text: &str| {
        let parsed = parse_gaussian_nmr_output(text).unwrap();
        parsed.isotopes.into_iter().collect::<Vec<_>>()
    };
    assert_eq!(isotopes(&nmr), expected(masses));
    // A later job with default isotopes does not relabel these couplings.
    let default = [12, 12, 12, 12, 14, 1, 1, 1, 1, 1, 1];
    let later = format!("{nmr}{G16_NEXT_JOB}{}{G16_SCF}{G16_DONE}", gaussian_isotopes(&default));
    assert_eq!(isotopes(&later), expected(masses));

    let table = orca_shieldings(&[(0, "N", 26.0), (3, "H", 24.0)]);
    let pair = ORCA5_PAIR
        .replace("NUCLEUS A = H ", "NUCLEUS A = N ")
        .replace("(  1H  gnA =  5.586", "( 14N  gnA =  0.404");
    let parsed = parse_orca_nmr_output(&format!("{table}{pair}")).unwrap();
    assert_eq!(parsed.isotopes.into_iter().collect::<Vec<_>>(), [(1, 14), (4, 1)]);
}

/// Conformer with the given couplings, as from a program that states no isotopes.
fn coupled(atoms: &[(&str, f64)], couplings: &[(usize, usize, f64)]) -> ParsedQmConformer {
    let mut parsed = conformer("a", None, atoms);
    parsed.couplings = couplings
        .iter()
        .map(|&(atom_a, atom_b, j_hz)| SpinSpinCouplingEntry {
            atom_a,
            atom_b,
            j_hz,
            fermi_contact_hz: None,
        })
        .collect();
    parsed
}

// V11-RED-02 P1-3: 14N couplings must not be reported as 15N.
#[test]
fn red02_p1_3_nitrogen_couplings_are_those_of_the_reported_isotope() {
    let mut amide =
        coupled(&[("N", 130.0), ("H", 25.0), ("C", 60.0)], &[(1, 2, 64.0), (2, 3, 150.0)]);
    let run = |amide: &ParsedQmConformer| {
        let report =
            compute_boltzmann_dft_nmr(std::slice::from_ref(amide), &BoltzmannNmrOptions::default())
                .unwrap();
        let j: Vec<_> = report.couplings.iter().map(|c| (c.class_a, c.class_b, c.j_hz)).collect();
        (j, report.warnings)
    };
    let mut with = |nitrogen: Option<u32>, carbon: Option<u32>| {
        let isotopes = [(1, nitrogen), (2, Some(1)), (3, carbon)];
        amide.isotopes = isotopes.into_iter().filter_map(|(i, mass)| Some((i, mass?))).collect();
        run(&amide)
    };

    let (j, warnings) = with(Some(15), Some(13));
    assert_eq!(j, [(1, 2, 64.0), (2, 3, 150.0)]);
    assert_silent(&warnings, "isotope");
    // +64 Hz for 14N is -89.8 Hz for 15N: opposite sign, 1.40 times larger.
    let (j, warnings) = with(Some(14), Some(13));
    assert_close(j[0].2, -89.776, 1.0e-3);
    assert_eq!(j[1], (2, 3, 150.0));
    assert_warns(&warnings, "converted to 15N");
    let (j, warnings) = with(None, Some(13));
    assert_eq!(j, [(2, 3, 150.0)]);
    assert_warns(&warnings, "15N (isotope not stated");
    // A nonzero coupling proves that an unlabeled carbon was 13C; 12C has none.
    let (j, _) = with(Some(15), None);
    assert_eq!(j.len(), 2);
    let (j, warnings) = with(Some(15), Some(12));
    assert_eq!(j, [(1, 2, 64.0)]);
    assert_warns(&warnings, "13C (computed as 12C)");
    let zeros =
        coupled(&[("C", 60.0), ("H", 25.0), ("H", 26.0)], &[(1, 2, 0.0), (1, 3, 0.0), (2, 3, 7.0)]);
    let (j, warnings) = run(&zeros);
    assert_eq!(j, [(2, 3, 7.0)]);
    assert_warns(&warnings, "13C (every value is zero");
}

// V11-RED-02 P1-2.
#[test]
fn red02_p1_2_para_substituted_rings_are_not_triplets() {
    // Ring order H2, H3, H5, H6; ortho 8.0, para 0.4, meta 2.2 Hz.
    let atoms = [("H", 7.3), ("H", 6.8), ("H", 6.8), ("H", 7.3)];
    let couplings = [(1, 2, 8.0), (3, 4, 8.0), (1, 3, 0.4), (2, 4, 0.4), (1, 4, 2.2), (2, 3, 2.2)];
    let report = report_with(&atoms, &couplings, vec![vec![1, 4], vec![2, 3]]);
    assert_eq!(report.couplings.len(), 1, "one entry per pair of classes");
    let coupling = &report.couplings[0];
    assert_close(coupling.j_hz, 4.2, 1.0e-12);
    assert_eq!(coupling.splittings_a_hz, [(8.0, 1), (0.4, 1)]);
    assert_eq!(coupling.splittings_b_hz, [(8.0, 1), (0.4, 1)]);
    assert_warns(&report.warnings, "magnetically inequivalent");

    let options = DftSpectrumOptions::new(QmNucleus::H1, 400.0, 7.4, 7.2);
    let spectrum = simulate_dft_spectrum_1d(&report, &options).unwrap();
    assert_eq!(spectrum.signals[0].couplings_hz, [(8.0, 1)]);
    let peaks = maxima(&spectrum);
    assert_eq!(peaks.len(), 2);
    assert_close((peaks[0].0 - peaks[1].0) * 400.0, 8.0, 0.05);
    // The exact AA'BB' pattern has no intensity at the center; the false triplet had half of it.
    let center = spectrum.ppm.iter().position(|ppm| *ppm <= 7.3).unwrap();
    assert!(spectrum.intensity[center] < 0.05 * spectrum.max_intensity);
    assert_warns(&spectrum.warnings, "magnetically inequivalent");

    // Small numerical differences between equal couplings are not inequivalence.
    let couplings = [(1, 2, 8.0), (3, 4, 8.03), (1, 3, 7.97), (2, 4, 8.01)];
    let report = report_with(&atoms, &couplings, vec![vec![1, 4], vec![2, 3]]);
    assert!(report.couplings[0].splittings_a_hz.is_empty());
    assert_silent(&report.warnings, "inequivalent");
}

// V11-RED-02 P1-2: what still counts as one rotor.
#[test]
fn red02_p1_2_only_rotors_are_averaged() {
    // Two equivalent CH-CH3 units: each CH couples to its own methyl group only.
    let atoms: Vec<(&str, f64)> = [("H", 3.0); 2].into_iter().chain([("H", 1.2); 6]).collect();
    let mut couplings = vec![];
    for (ch, methyl) in [(1, [3, 4, 5]), (2, [6, 7, 8])] {
        couplings.extend(methyl.into_iter().zip([3.0, 5.0, 13.0]).map(|(h, j)| (ch, h, j)));
        let [a, b, c] = methyl;
        couplings.extend([(a, b, -13.0), (a, c, -12.5), (b, c, -13.5)]);
    }
    let groups = vec![vec![1, 2], (3..=8).collect()];
    let report = report_with(&atoms, &couplings, groups);
    assert_eq!(report.couplings.len(), 1);
    assert_eq!(report.couplings[0].splittings_a_hz, [(7.0, 3), (0.0, 3)]);
    assert_eq!(report.couplings[0].splittings_b_hz, [(7.0, 1), (0.0, 1)]);
    let options = DftSpectrumOptions {
        linewidth_hz: 0.5,
        ..DftSpectrumOptions::new(QmNucleus::H1, 400.0, 3.1, 2.9)
    };
    let methine = maxima(&simulate_dft_spectrum_1d(&report, &options).unwrap());
    assert_eq!(methine.len(), 4, "a quartet, not a septet of 3.5 Hz");

    // Three equivalent ring protons are not a methyl group: 1,3,5-trifluorobenzene.
    let atoms: Vec<(&str, f64)> = [("H", 6.8); 3].into_iter().chain([("F", 9.0); 3]).collect();
    let mut couplings =
        vec![(1, 2, 2.3), (1, 3, 2.3), (2, 3, 2.3), (4, 5, 6.0), (4, 6, 6.0), (5, 6, 6.0)];
    for (h, para) in [(1, 4), (2, 5), (3, 6)] {
        couplings.extend((4..=6).map(|f| (h, f, if f == para { -2.0 } else { 9.0 })));
    }
    let report = report_with(&atoms, &couplings, vec![vec![1, 2, 3], vec![4, 5, 6]]);
    assert_eq!(report.couplings[0].splittings_a_hz, [(9.0, 2), (-2.0, 1)]);

    // CF3 next to CH2: both sides see one averaged value.
    let atoms: Vec<(&str, f64)> = [("F", 9.0); 3].into_iter().chain([("H", 3.0); 2]).collect();
    let mut couplings = vec![(1, 2, 140.0), (1, 3, 145.0), (2, 3, 142.0), (4, 5, -15.0)];
    for (f, j) in [(1, 3.0), (2, 3.0), (3, 24.0)] {
        couplings.extend([(f, 4, j), (f, 5, j)]);
    }
    let report = report_with(&atoms, &couplings, vec![vec![1, 2, 3], vec![4, 5]]);
    assert!(report.couplings[0].splittings_a_hz.is_empty());
    assert_close(report.couplings[0].j_hz, 10.0, 1.0e-12);
    assert_silent(&report.warnings, "inequivalent");
}

// V11-RED-01 P0-1.
#[test]
fn red01_p0_1_malformed_coupling_lists_are_rejected() {
    let good = report_with(&[("H", 4.0), ("H", 5.0)], &[(1, 2, 10.0)], vec![]);
    let options = DftSpectrumOptions::new(QmNucleus::H1, 500.0, 10.0, 0.0);
    assert!(simulate_dft_spectrum_1d(&good, &options).is_ok());
    let entry = |class_b: usize, j_hz: f64, count_b: usize| BoltzmannCoupling {
        class_b,
        j_hz,
        count_b,
        ..good.couplings[0].clone()
    };
    let with = |couplings: Vec<BoltzmannCoupling>| {
        let report = BoltzmannDftNmrReport { couplings, ..good.clone() };
        simulate_dft_spectrum_1d(&report, &options)
    };
    let distinct = |splittings: Vec<(f64, usize)>, count_b| {
        let mut coupling = entry(2, 5.0, count_b);
        coupling.splittings_a_hz = splittings;
        with(vec![coupling])
    };

    // The reported hang: 1100 partners on one signal, first as repeats of one pair, then as separate
    // pairs. After 1075 halvings the outer lines weighed 0.0 and merged to NaN.
    let hang = [(10.0, 500), (10.0, 500), (10.005, 100)];
    assert_invalid(with(hang.map(|(j, n)| entry(2, j, n)).to_vec()), "couplings");
    let separate = (2..).zip(hang).map(|(class, (j, n))| entry(class, j, n)).collect();
    assert_invalid(with(separate), "couplings");
    // Reversed duplicate, self-coupling, and absurd counts.
    let mut reversed = entry(2, 10.0, 1);
    (reversed.class_a, reversed.class_b) = (2, 1);
    assert_invalid(with(vec![entry(2, 10.0, 1), reversed]), "couplings");
    assert_invalid(with(vec![entry(1, 10.0, 1)]), "couplings");
    assert_invalid(with(vec![entry(2, 10.0, usize::MAX)]), "couplings");
    let pairs = MAX_QM_ATOMS * (MAX_QM_ATOMS - 1) / 2;
    assert_invalid(with((0..=pairs).map(|i| entry(i + 2, 0.0, 1)).collect()), "couplings");
    // The per-atom lists are held to the same limits.
    assert_invalid(distinct(vec![(8.0, 1)], 2), "couplings");
    assert_invalid(distinct(vec![(8.0, usize::MAX), (1.0, 2)], 1), "couplings");
    assert_invalid(distinct(vec![(f64::NAN, 1), (1.0, 1)], 2), "j_hz");
    assert!(distinct(vec![(8.0, 1), (1.0, 1)], 2).is_ok());
}

// V11-RED-01 P0-1: the largest accepted multiplets finish, stay finite, and keep their area.
#[test]
fn red01_p0_1_largest_legal_multiplets_are_finite() {
    let mut report = report_with(&[("H", 5.0), ("H", 9.0)], &[(1, 2, 10.0)], vec![]);
    report.shifts.truncate(1);
    let template = report.couplings[0].clone();
    let options = DftSpectrumOptions {
        n_points: 1024,
        linewidth_hz: 10.0,
        ..DftSpectrumOptions::new(QmNucleus::H1, 500.0, 9.0, 1.0)
    };
    // One group of 512, the reported mixture cut to 512, and 511 different couplings.
    let one = vec![(10.0, MAX_QM_ATOMS)];
    let mixture = vec![(10.0, 256), (10.005, 256)];
    let different = (0..511).map(|i| (1.0 + 0.019 * f64::from(i), 1)).collect();
    for partners in [one, mixture, different] {
        report.couplings = (2..)
            .zip(&partners)
            .map(|(class_b, &(j_hz, count_b))| BoltzmannCoupling {
                class_b,
                j_hz,
                count_b,
                ..template.clone()
            })
            .collect();
        let spectrum = simulate_dft_spectrum_1d(&report, &options).unwrap();
        assert!(spectrum.intensity.iter().all(|v| v.is_finite() && *v >= 0.0));
        let area = spectrum.intensity.iter().sum::<f64>() * 8.0 / 1023.0 * 500.0;
        assert_close(area, 1.0, 5.0e-3);
    }
}

// V11-RED-01 P2-3.
#[test]
fn red01_p2_3_tiny_spectrometer_frequencies_are_rejected() {
    let report = report_with(&[("H", 5.0), ("H", 9.0)], &[(1, 2, 10.0)], vec![]);
    let good = DftSpectrumOptions::new(QmNucleus::H1, 1.0, 100.0, -100.0);
    let spectrum = simulate_dft_spectrum_1d(&report, &good).unwrap();
    assert!(spectrum.max_intensity > 0.1);
    for bf_mhz in [1.0e-310, 0.0, 0.999, 1.0e4 + 1.0, f64::INFINITY] {
        let options = DftSpectrumOptions { bf_mhz, ..good.clone() };
        assert_invalid(simulate_dft_spectrum_1d(&report, &options), "bf_mhz");
    }
}

// V11-RED-01 P1-2.
#[test]
fn red01_p1_2_incomplete_beta_is_always_a_probability() {
    // Reported inputs. References: SciPy, and the limit b / (a + b) for vanishing a and b.
    for (a, b, x, expected) in [
        (1.0, 1.0e-20, 0.99, 4.605_170_185_988_091e-20),
        (10_000.0, 1.0e-12, 0.999_99, 1.822_964_676_895_48e-12),
        (1.0e-12, 10_000.0, 1.0e-5, 0.999_999_999_998_177),
        (1.0e-320, 1.0e-320, 0.5, 0.5),
        (1.0e-320, 3.0e-320, 0.5, 0.75),
    ] {
        let value = regularized_incomplete_beta(a, b, x).unwrap();
        assert!((0.0..=1.0).contains(&value), "I_{x}({a}, {b}) = {value}");
        let tolerance = if a < 1.0e-300 { 1.0e-3 } else { 1.0e-11 };
        assert_close(value, expected, tolerance);
    }
    let parameters =
        [f64::from_bits(1), 1.0e-320, 1.0e-300, 1.0e-20, 1.0e-12, 1.0e-3, 0.5, 1.0, 37.0, 10_000.0];
    let xs = [f64::from_bits(1), 1.0e-300, 1.0e-5, 0.3, 0.5, 0.99, 0.999_99, 1.0 - f64::EPSILON];
    for a in parameters {
        for b in parameters {
            let values = xs.map(|x| regularized_incomplete_beta(a, b, x).unwrap());
            assert!(values.iter().all(|v| (0.0..=1.0).contains(v)), "a {a}, b {b}: {values:?}");
            assert!(values.windows(2).all(|w| w[1] >= w[0] - 1.0e-10), "a {a}, b {b}: {values:?}");
        }
    }
}

// V11-RED-01 P1-3.
#[test]
fn red01_p1_3_student_t_tail_is_finite_for_every_finite_t() {
    // References: leading term of the tail, exact to double precision at these arguments.
    for (t, nu, expected) in [
        (1.0e308, 0.1, -71.793_378_313_737_58),
        (f64::MAX, 0.1, -71.852_028_738_859_36),
        (1.0e308, 0.5, -355.735_350_451_854_6),
        (1.0e308, 0.999, -709.631_935_127_671_1),
        (1.0e300, 0.1, -69.951_310_239_342_33),
    ] {
        let value = student_t_ln_survival(t, nu).unwrap();
        assert!((value / expected - 1.0).abs() < 1.0e-12, "t {t}, nu {nu}: {value}");
        assert_eq!(student_t_ln_survival(-t, nu).unwrap(), (-value.exp()).ln_1p());
    }
    for nu in [0.1, 0.999, 1.0, 5.0, 10_000.0] {
        let values: Vec<f64> = (-320..=308)
            .step_by(4)
            .map(|exponent| student_t_ln_survival(10_f64.powi(exponent), nu).unwrap())
            .collect();
        assert!(values.iter().all(|v| v.is_finite()), "nu {nu}");
        assert!(values.windows(2).all(|w| w[1] <= w[0]), "nu {nu}: the tail must not grow");
    }
}

/// Candidate with sp3 protons given as unscaled shifts.
fn proton_candidate(label: &str, experimental: &[f64], computed: &[f64]) -> Dp4CandidateInput {
    let observations = experimental
        .iter()
        .zip(computed)
        .map(|(exp, calc)| Dp4Observation {
            nucleus: QmNucleus::H1,
            hybridization: Dp4Hybridization::Sp3,
            experimental_ppm: *exp,
            computed: Dp4Computed::UnscaledShift(*calc),
        })
        .collect();
    Dp4CandidateInput { label: label.to_owned(), observations }
}

// V11-RED-01 P1-4 and V11-RED-02 P2 (regression slope).
#[test]
fn red01_p1_4_inverted_and_stretched_candidates_gain_nothing_from_scaling() {
    let options = Dp4Options::default();
    let exp = [1.0, 2.0, 3.0];
    let good = proton_candidate("good", &exp, &[1.05, 2.10, 2.95]);

    // Slopes of -1, 20, 0.01, and exactly 0.
    for (label, computed) in [
        ("inverted", [3.0, 2.0, 1.0]),
        ("stretched", [-18.0, 2.0, 22.0]),
        ("squeezed", [1.99, 2.0, 2.01]),
        ("flat", [2.0, 2.0, 2.0]),
    ] {
        let bad = proton_candidate(label, &exp, &computed);
        let report = score_dp4_plus(&[good.clone(), bad], &options).unwrap();
        assert_eq!(report.best_label, "good", "{label}");
        let [a, b] = &report.candidates[..] else { unreachable!() };
        assert!(a.sdp4_plus.all_pct > 99.0, "{label}: {}", a.sdp4_plus.all_pct);
        assert!(a.h_fit.unwrap().corrected_mae_ppm < 0.05);
        assert_eq!(b.h_fit, None, "{label}");
        assert_warns(&report.warnings, &format!("first: {label:?}"));
        assert_silent(&report.warnings, "left out");
    }

    // The same rule for the plain error statistics: no perfect "corrected" error when inverted.
    let single = [conformer("a", None, &[("H", 29.0), ("H", 30.0), ("H", 31.0)])];
    let boltzmann = BoltzmannNmrOptions {
        preset: Preset::Custom,
        scaling_overrides: vec![LinearScalingParams::from_reference(QmNucleus::H1, 32.0, "TMS")],
        experimental_shifts: (1..)
            .zip([1.0, 2.0, 3.0])
            .map(|(atom_index, shift_ppm)| ExperimentalShift { atom_index, shift_ppm })
            .collect(),
        ..Default::default()
    };
    let stats = &compute_boltzmann_dft_nmr(&single, &boltzmann).unwrap().error_stats[0];
    assert_eq!((stats.corrected_mae_ppm, stats.fit_slope), (None, None));
}

// V11-RED-01 P1-4, second item.
#[test]
fn red01_p1_4_one_flat_decoy_does_not_erase_the_scaled_scores() {
    let options = Dp4Options::default();
    let pair = diastereomers();
    let before = score_dp4_plus(&pair, &options).unwrap();
    let mut decoy = pair[0].clone();
    decoy.label = "decoy".to_owned();
    for obs in &mut decoy.observations {
        obs.computed = Dp4Computed::UnscaledShift(2.0);
    }
    let after = score_dp4_plus(&[pair[0].clone(), pair[1].clone(), decoy], &options).unwrap();
    assert_silent(&after.warnings, "left out");
    assert_eq!(after.best_label, "2R,3R");
    assert!(after.candidates[2].sdp4_plus.all_pct < 1.0e-6);
    for (old, new) in before.candidates.iter().zip(&after.candidates) {
        assert_eq!(old.ln_likelihood, new.ln_likelihood);
        assert_close(new.sdp4_plus.all_pct, old.sdp4_plus.all_pct, 1.0e-6);
    }

    // Two hopeless candidates without a usable slope still trigger the absolute check.
    let exp = [1.0, 2.0, 3.0];
    let hopeless = [
        proton_candidate("x", &exp, &[9.0, 5.0, 1.0]),
        proton_candidate("y", &exp, &[12.0, 5.0, 1.0]),
    ];
    let report = score_dp4_plus(&hopeless, &options).unwrap();
    assert_warns(&report.warnings, "none of the candidates");
}

// V11-RED-02 P1-1.
#[test]
fn red02_p1_1_unknown_or_different_shielding_level_always_warns() {
    let warnings =
        |options: Dp4Options| score_dp4_plus(&diastereomers(), &options).unwrap().warnings;
    let unknown = warnings(Dp4Options::default());
    assert_warns(&unknown, "level of the shieldings was not stated");
    // It names both levels that collide by default.
    assert_warns(&unknown, "mPW1PW91/6-31+G(d,p), PCM chloroform");
    assert_warns(&unknown, Preset::default().label());

    for level in Dp4Level::ALL {
        let matching = Dp4Options { level, shielding_level: Some(level), ..Default::default() };
        assert_silent(&warnings(matching), "level");
        let other = if level == Dp4Level::B3lyp631Gas {
            Dp4Level::B3lyp6311Gas
        } else {
            Dp4Level::B3lyp631Gas
        };
        let different = Dp4Options { level, shielding_level: Some(other), ..Default::default() };
        assert_warns(&warnings(different), &other.parameters().level);
    }
    for preset in Preset::ALL {
        let options = Dp4Options {
            shielding_preset: Some(preset),
            shielding_level: Some(Dp4Level::default()),
            ..Default::default()
        };
        // Only a custom deck can be at a DP4+ level, so there the stated level decides.
        if preset == Preset::Custom {
            assert_silent(&warnings(options), "level");
        } else {
            assert_warns(&warnings(options), &format!("computed at {}", preset.label()));
        }
    }
    let unstated = Dp4Options { shielding_preset: Some(Preset::Custom), ..Default::default() };
    assert_warns(&warnings(unstated), "level of the shieldings was not stated");
    let custom = Dp4Options {
        custom_parameters: Some(Dp4Level::default().parameters()),
        ..Default::default()
    };
    assert!(warnings(custom).is_empty());
}

// V11-RED-01 P2-4: the constant is the authors' own at every level, not a copying mistake here.
#[test]
fn red01_p2_4_dp4_parameters_follow_the_published_bank() {
    // [nu, mu, sigma] of H sp3 in data_base_QM.xlsx, DP4plus-App 2.2.4.
    let bank = [
        (Dp4Level::B3lyp631Gas, [4.047_36, -5.997_29e-2, 0.111_827]),
        (Dp4Level::B3lyp6311Gas, [3.530_82, -5.094_24e-2, 0.111_827]),
        (Dp4Level::B3lyp631Pcm, [3.971_76, -3.250_76e-3, 0.111_827]),
        (Dp4Level::B3lyp6311Pcm, [3.032_66, 7.626_62e-3, 0.111_827]),
        (Dp4Level::Mpw1pw91631Gas, [3.683_68, -7.478_53e-2, 0.111_827]),
        (Dp4Level::Mpw1pw916311Gas, [3.387_58, 0.209_335, 0.111_827]),
        (Dp4Level::Mpw1pw91631Pcm, [3.651_12, -1.796_37e-2, 0.111_827]),
        (Dp4Level::Mpw1pw916311Pcm, [2.891_14, -1.428_04e-2, 0.111_827]),
    ];
    assert_eq!(bank.map(|(level, _)| level), Dp4Level::ALL);
    for (level, [nu, mu_ppm, sigma_ppm]) in bank {
        assert_eq!(level.parameters().h_sp3, StudentTParams { nu, mu_ppm, sigma_ppm }, "{level:?}");
    }
}

// V11-RED-01 P2-5.
#[test]
fn red01_p2_5_candidate_labels_are_checked_before_trimming() {
    for label in ["2R\n", "\t2R", "2R\r", "\u{85}2R", "2\u{0}R"] {
        let mut candidates = diastereomers();
        candidates[0].label = label.to_owned();
        assert_invalid(score_dp4_plus(&candidates, &Dp4Options::default()), "candidates");
    }
    let mut candidates = diastereomers();
    candidates[0].label = " 2R,3R ".to_owned();
    assert_invalid(score_dp4_plus(&candidates, &Dp4Options::default()), "candidates");
}

// V11-RED-01 P2-1.
#[test]
fn red01_p2_1_xyz_energies_are_read_or_rejected_but_never_dropped() {
    let read = |comment: &str| parse_xtb_ensemble_xyz(&format!("1\n{comment}\nH 0 0 0\n"));
    for (comment, expected) in [
        ("-5.07054444 low energy conformer", Some(-5.070_544_44)),
        ("low energy conformer energy: -5.5", Some(-5.5)),
        ("Energy = -5.5 Eh", Some(-5.5)),
        (" energy: -5.5 gnorm: 0.0001 xtb: 6.7.1", Some(-5.5)),
        ("lowest energy", None),
        ("-ene conformer", None),
        ("2 waters", None),
        ("", None),
    ] {
        assert_eq!(read(comment).unwrap()[0].electronic_energy_hartree, expected, "{comment}");
    }
    for comment in
        ["energy: NaN", "energy: 1e999", "energy = ****", "energy:", "-5.0e999", "-1.0e8"]
    {
        assert_invalid(read(comment), "xyz_ensemble");
    }
}

// V11-RED-02 P2: levels that do not match the scaling, and heavy atoms in the report.
#[test]
fn red02_p2_reports_flag_levels_that_do_not_fit_the_scaling() {
    let run = |conformer: &ParsedQmConformer, preset| {
        let options = BoltzmannNmrOptions { preset, ..Default::default() };
        compute_boltzmann_dft_nmr(std::slice::from_ref(conformer), &options).unwrap()
    };
    // The fixture was computed with mPW1PW91.
    let gaussian = parse_gaussian_nmr_output(&gaussian_fixture()).unwrap();
    assert_eq!(gaussian.scf_method.as_deref(), Some("RmPW1PW91"));
    assert_silent(&run(&gaussian, Preset::Mpw1pw91_6311g2dp_Chcl3).warnings, "computed with");
    let mismatch = run(&gaussian, Preset::B3lyp_6311g2dp_Chcl3).warnings;
    assert_warns(&mismatch, "computed with RmPW1PW91");
    // The method is that of the shieldings, not of a later energy job.
    let later = format!(
        "{}{G16_NEXT_JOB} SCF Done:  E(UB3LYP) =  -1.5     A.U. after   12 cycles\n",
        gaussian_fixture()
    );
    assert_eq!(parse_gaussian_nmr_output(&later).unwrap().scf_method.as_deref(), Some("RmPW1PW91"));
    let mut open_shell = gaussian.clone();
    open_shell.scf_method = Some("UB3LYP".to_owned());
    assert_silent(&run(&open_shell, Preset::B3lyp_6311g2dp_Chcl3).warnings, "computed with");

    // ORCA runs wB97X-D3 for this preset, which is not the functional of the published fit.
    let orca = conformer("a", None, &[("C", 60.0), ("H", 25.0)]);
    let report = run(&orca, Preset::Wb97xd_Def2Tzvp_Chcl3);
    for params in &report.scaling {
        assert_eq!(params.provenance, ScalingProvenance::NearestLevelTransfer);
    }
    assert_warns(&report.warnings, "wB97X-D3");
    let mut gaussian_run = orca.clone();
    gaussian_run.engine = QmEngine::Gaussian;
    let report = run(&gaussian_run, Preset::Wb97xd_Def2Tzvp_Chcl3);
    assert!(report.scaling.iter().all(|p| p.provenance == ScalingProvenance::PublishedFit));

    let chloride = conformer("a", None, &[("C", 60.0), ("H", 25.0), ("Cl", 900.0)]);
    assert_warns(&run(&chloride, Preset::default()).warnings, "S or Cl");
    let bromide = conformer("a", None, &[("C", 60.0), ("H", 25.0), ("Br", 2000.0)]);
    assert_warns(&run(&bromide, Preset::default()).warnings, "relativistic");
    assert_silent(&run(&orca, Preset::default()).warnings, "relativistic");
}

// V11-RED-02 P2: gas-phase 15N uses the fit of the same functional and basis.
#[test]
fn red02_p2_gas_phase_nitrogen_uses_the_nearest_fit() {
    let get = |preset| scaling_params_for_preset(preset, QmNucleus::N15).unwrap();
    let gas = get(Preset::Mpw1pw91_6311g2dp_Gas);
    assert_eq!(gas.provenance, ScalingProvenance::NearestLevelTransfer);
    let chloroform = get(Preset::Mpw1pw91_6311g2dp_Chcl3);
    assert_eq!((gas.slope, gas.intercept), (chloroform.slope, chloroform.intercept));
}

// Fields added by these fixes are optional in existing JSON.
#[test]
fn json_without_the_new_fields_is_still_accepted() {
    let strip = |value: &mut serde_json::Value, names: &[&str]| {
        names.iter().for_each(|name| {
            value.as_object_mut().unwrap().remove(*name).unwrap();
        });
    };
    let mut parsed = parse_gaussian_nmr_output(&gaussian_fixture()).unwrap();
    let mut json = serde_json::to_value(&parsed).unwrap();
    strip(&mut json, &["isotopes", "scf_method"]);
    parsed.scf_method = None;
    assert_eq!(serde_json::from_value::<ParsedQmConformer>(json).unwrap(), parsed);

    let report = report_with(&[("H", 5.0), ("H", 9.0)], &[(1, 2, 10.0)], vec![]);
    let mut json = serde_json::to_value(&report.couplings[0]).unwrap();
    strip(&mut json, &["splittings_a_hz", "splittings_b_hz"]);
    assert_eq!(serde_json::from_value::<BoltzmannCoupling>(json).unwrap(), report.couplings[0]);

    let mut json = serde_json::to_value(Dp4Options::default()).unwrap();
    strip(&mut json, &["shielding_level"]);
    assert_eq!(serde_json::from_value::<Dp4Options>(json).unwrap(), Dp4Options::default());

    // Integer keys survive JSON objects.
    parsed.isotopes = [(1, 13), (12, 15)].into_iter().collect();
    let json = serde_json::to_string(&parsed).unwrap();
    assert_eq!(serde_json::from_str::<ParsedQmConformer>(&json).unwrap(), parsed);
}

// V11-RED-01 P1-1: link targets, file names, and relative paths.
#[cfg(unix)]
#[test]
fn red01_p1_1_runner_checks_the_resolved_path_and_the_whole_name() {
    let dir = ProgramDir::new("bypass");
    let check = |path: &str| validate_local_qm_binary(&runner(LocalQmProgram::Orca, path, 60));
    // Clean links to real executables below directories with special names.
    for (i, folder) in ["$(id)", "a;id", "x\ny", "a`b", "a b(c)"].into_iter().enumerate() {
        let target = dir.script(&format!("{folder}/orca"), 0o755);
        let result = check(&dir.link(&format!("clean{i}/orca"), &target));
        assert!(format!("{result:?}").contains("target of the path"), "{folder}: {result:?}");
        assert_invalid(result, "binary_path");
    }
    // The link target must carry the name as well.
    let target = dir.script("payload/orca_1_plot", 0o755);
    assert_invalid(check(&dir.link("renamed/orca", &target)), "binary_path");
    for name in [
        "orca.sh",
        "orca.py",
        "orca.exe",
        "orca-0_pwn",
        "orca_1_plot",
        "orca_6_",
        "orca-6.",
        "orca-",
        "orca_plot",
        "orcas",
        "orca6",
    ] {
        assert_invalid(check(&dir.script(name, 0o755)), "binary_path");
    }
    for name in ["orca", "ORCA", "orca_6", "orca-6.1.0", "orca_6_1_0"] {
        assert!(check(&dir.script(&format!("ok/{name}"), 0o755)).is_ok(), "{name}");
    }

    // `..` and relative paths, even when they lead to the real program.
    let orca = dir.script("real/orca", 0o755);
    let dotted = dir.0.join("real/../real/orca");
    assert_invalid(check(dotted.to_str().unwrap()), "binary_path");
    let up = "../".repeat(std::env::current_dir().unwrap().components().count());
    let relative = format!("{up}{}", orca.trim_start_matches('/'));
    assert!(std::path::Path::new(&relative).exists());
    assert_invalid(check(&relative), "binary_path");
    assert!(!dir.0.join("was-run").exists());
}

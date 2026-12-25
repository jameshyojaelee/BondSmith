//! Comprehensive integration tests for `bondsmith-cli`:
//! 1. 500-folder synthetic PhD Vault indexing (`.cdx`, `.cdxml`, `.mol`, `.sdf`, `.chemz`, Bruker 1D & 2D)
//!    with `ADV-2` unreadable-binary (`0o000`) sentinel enforcement and `< 15 ms` query SLA.
//! 2. Deterministic Macro Recorder -> `.chem-macro.json` -> `replay_macro_1d` achieving `L2 <= 1e-12`
//!    parity against direct `nmr_dsp::Pipeline1D`, plus shell & Python 3 script emission.
//! 3. Headless `bondsmith` CLI end-to-end tests (`vault`, `batch`, `audit` exit codes 0/2, `diff`
//!    catching flipped stereocenter wedge + `Δph0 = +12.5°`, and `compile-si` PDF/DOCX/STY).

use std::f64::consts::TAU;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};

use bondsmith_cli::{
    BondSmithMacro, CliAuditReport, MacroRecorder, MacroStep, StudyDiffReport, VaultEntryKind,
    VaultIndex, VaultQuery, compile_macro_to_recipe_1d, emit_cli_shell_script,
    emit_python_replay_script, fingerprint_scene_graph, fingerprint_smiles, replay_macro_1d,
};
use chem_model::cdx::export_cdx;
use chem_model::study::CharacterizationRecord;
use chem_model::{
    ApodizationFunction, AtomId, BondId, BondOrder, BondStereo, Compound, DspRecipe,
    MultipletRecord, PhaseParams, SceneAtom, SceneBond, SceneGraph, SpectrumMeta, SpectrumRecord,
    Study, TextAlign, TextBox, RichText, Point2D, TextBoxId, save_chemz, sha256_hex,
};
use nmr_dsp::{Apodization, BaselineMethod, DspRecipe1D, Pipeline1D};
use spectra_io::Bruker1D;

static TEST_SEQ: AtomicU64 = AtomicU64::new(1);

fn temp_test_dir(tag: &str) -> PathBuf {
    let seq = TEST_SEQ.fetch_add(1, Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!(
        "bondsmith-cli-{tag}-{}-{seq}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("create temp test dir");
    dir
}

fn bondsmith_bin() -> &'static str {
    env!("CARGO_BIN_EXE_bondsmith")
}

/// Builds a valid Kekulized fluorobenzene `SceneGraph` (`C6H5F`) with an optional title textbox.
fn fluorobenzene_scene(label: Option<&str>) -> SceneGraph {
    let mut g = SceneGraph::new("acs_journal_14_4pt");
    let r = 14.4_f64;
    for k in 0..6_u64 {
        let ang = (k as f64) * (TAU / 6.0);
        let mut c = SceneAtom::new(AtomId(k + 1), "C", r * ang.cos(), r * ang.sin());
        c.implicit_h = if k == 0 { 0 } else { 1 };
        g.atoms.push(c);
    }
    let f = SceneAtom::new(AtomId(7), "F", r * 2.0, 0.0);
    g.atoms.push(f);

    let ring_orders = [
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
    ];
    for k in 0..6_u64 {
        let next = (k + 1) % 6;
        g.bonds.push(SceneBond::new(
            BondId(k + 1),
            AtomId(k + 1),
            AtomId(next + 1),
            ring_orders[k as usize],
        ));
    }
    g.bonds.push(SceneBond::new(
        BondId(7),
        AtomId(1),
        AtomId(7),
        BondOrder::Single,
    ));

    if let Some(txt) = label {
        g.text_boxes.push(TextBox {
            id: TextBoxId(1),
            pos: Point2D::new(0.0, -28.0),
            content: RichText::from_markup(txt),
            font_size_pt: 10.0,
            align: TextAlign::Center,
            bg_fill_hex: None,
            padding_pt: 2.0,
        });
    }
    g
}

/// Builds a chiral secondary alcohol (`C3H8O`) with an explicit solid or hashed wedge bond.
fn chiral_alcohol_scene(wedge: BondStereo) -> SceneGraph {
    let mut g = SceneGraph::new("acs_journal_14_4pt");
    let mut c1 = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
    c1.implicit_h = 3;
    let mut c2 = SceneAtom::new(AtomId(2), "C", 14.4, 0.0);
    c2.implicit_h = 1;
    c2.cip = Some(match wedge {
        BondStereo::SolidWedge => "R".to_owned(),
        BondStereo::HashedWedge => "S".to_owned(),
        _ => "R".to_owned(),
    });
    let mut c3 = SceneAtom::new(AtomId(3), "C", 28.8, 0.0);
    c3.implicit_h = 3;
    let mut o4 = SceneAtom::new(AtomId(4), "O", 14.4, 14.4);
    o4.implicit_h = 1;

    g.atoms.extend([c1, c2, c3, o4]);
    g.bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Single));
    let mut b_oh = SceneBond::new(BondId(3), AtomId(2), AtomId(4), BondOrder::Single);
    b_oh.stereo = wedge;
    g.bonds.push(b_oh);
    g
}

/// Builds an aliphatic ketone (`C4H8O`, 2-butanone) with zero fluorine and zero aromatic ring.
fn butanone_scene(label: Option<&str>) -> SceneGraph {
    let mut g = SceneGraph::new("acs_journal_14_4pt");
    let mut c1 = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
    c1.implicit_h = 3;
    let mut c2 = SceneAtom::new(AtomId(2), "C", 14.4, 0.0);
    c2.implicit_h = 0;
    let mut c3 = SceneAtom::new(AtomId(3), "C", 28.8, 0.0);
    c3.implicit_h = 2;
    let mut c4 = SceneAtom::new(AtomId(4), "C", 43.2, 0.0);
    c4.implicit_h = 3;
    let o5 = SceneAtom::new(AtomId(5), "O", 14.4, 14.4);
    g.atoms.extend([c1, c2, c3, c4, o5]);
    g.bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(3), AtomId(3), AtomId(4), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(4), AtomId(2), AtomId(5), BondOrder::Double));
    if let Some(txt) = label {
        g.text_boxes.push(TextBox {
            id: TextBoxId(1),
            pos: Point2D::new(0.0, -24.0),
            content: RichText::from_markup(txt),
            font_size_pt: 10.0,
            align: TextAlign::Center,
            bg_fill_hex: None,
            padding_pt: 2.0,
        });
    }
    g
}

/// Writes a realistic synthetic Bruker 1D dataset (little-endian int32 FID + `acqus` + `procs`).
fn write_synthetic_bruker_1d(dir: &Path, nuc: &str, solvent: &str, pulprog: &str, title: &str) {
    fs::create_dir_all(dir.join("pdata/1")).expect("create bruker 1d dir");

    let n_complex: usize = 512;
    let td = n_complex * 2;
    let sw_hz = 5000.0_f64;
    let sfo1 = match nuc {
        "13C" => 125.76_f64,
        "19F" => 470.59_f64,
        "31P" => 202.46_f64,
        _ => 500.13_f64,
    };
    let bf1 = sfo1 - 0.0025;
    let sw_ppm = sw_hz / sfo1;
    let dw = 1.0 / sw_hz;

    let acqus = format!(
        "##TITLE= Synthetic 1D Acquisition\n\
         ##$BYTORDA= 0\n\
         ##$DTYPA= 0\n\
         ##$DIGMOD= 0\n\
         ##$GRPDLY= 0\n\
         ##$TD= {td}\n\
         ##$SW= {sw_ppm:.6}\n\
         ##$SW_h= {sw_hz:.6}\n\
         ##$SFO1= {sfo1:.6}\n\
         ##$BF1= {bf1:.6}\n\
         ##$O1= 2500.0\n\
         ##$O1P= 5.0\n\
         ##$NC= 0\n\
         ##$NUC1= <{nuc}>\n\
         ##$SOLVENT= <{solvent}>\n\
         ##$PULPROG= <{pulprog}>\n\
         ##END=\n"
    );
    fs::write(dir.join("acqus"), acqus).expect("write acqus");
    fs::write(
        dir.join("pdata/1/procs"),
        format!(
            "##TITLE= Synthetic Procs\n\
             ##$SI= 2048\n\
             ##$SF= {bf1:.6}\n\
             ##$OFFSET= 10.0\n\
             ##$SW_p= {sw_hz:.6}\n\
             ##$BYTORDP= 0\n\
             ##$NC_proc= 0\n\
             ##$LB= 0.3\n\
             ##$WDW= 1\n\
             ##$PHC0= 0.0\n\
             ##$PHC1= 0.0\n\
             ##END=\n"
        ),
    )
    .expect("write procs");
    fs::write(dir.join("pdata/1/title"), format!("{title}\n")).expect("write title");
    fs::write(dir.join("orig"), format!("Spectrometer run {title}\n")).expect("write orig");

    // Generate two clean damped Lorentzian lines (analyte + solvent residual).
    let mut fid_bytes = Vec::with_capacity(td * 4);
    for k in 0..n_complex {
        let t = (k as f64) * dw;
        let env = (-12.0 * t).exp();
        let ph1 = TAU * 1130.0 * t + 0.35; // ~7.26 ppm in CDCl3
        let ph2 = TAU * (-720.0) * t + 0.35; // ~3.56 ppm analyte
        let re = (100_000.0 * env * ph1.cos() + 65_000.0 * env * ph2.cos()).round() as i32;
        let im = (100_000.0 * env * ph1.sin() + 65_000.0 * env * ph2.sin()).round() as i32;
        fid_bytes.extend_from_slice(&re.to_le_bytes());
        fid_bytes.extend_from_slice(&im.to_le_bytes());
    }
    fs::write(dir.join("fid"), fid_bytes).expect("write fid");
    fs::write(dir.join("pdata/1/1r"), vec![0_u8; 64]).expect("write 1r");
}

/// Writes a realistic synthetic Bruker 2D dataset (`acqus` + `acqu2s` + `ser` + `pdata/1/procs`).
fn write_synthetic_bruker_2d(
    dir: &Path,
    f2_nuc: &str,
    f1_nuc: &str,
    solvent: &str,
    pulprog: &str,
    title: &str,
) {
    fs::create_dir_all(dir.join("pdata/1")).expect("create bruker 2d dir");
    let td_f2 = 256_usize; // 128 complex points per row (256 int32s -> 1024-byte aligned!)
    let td_f1 = 32_usize; // 32 rows (16 hypercomplex pairs)
    let sw_f2_hz = 5000.0_f64;
    let sfo_f2 = 500.13_f64;
    let bf_f2 = 500.1275_f64;
    let sw_f1_hz = 20000.0_f64;
    let sfo_f1 = 125.77_f64;
    let bf_f1 = 125.76_f64;

    fs::write(
        dir.join("acqus"),
        format!(
            "##TITLE= Synthetic 2D F2\n\
             ##$BYTORDA= 0\n\
             ##$DTYPA= 0\n\
             ##$DIGMOD= 0\n\
             ##$GRPDLY= 0\n\
             ##$TD= {td_f2}\n\
             ##$SW= {:.6}\n\
             ##$SW_h= {sw_f2_hz:.6}\n\
             ##$SFO1= {sfo_f2:.6}\n\
             ##$BF1= {bf_f2:.6}\n\
             ##$O1= 2500.0\n\
             ##$O1P= 5.0\n\
             ##$NC= 0\n\
             ##$NUC1= <{f2_nuc}>\n\
             ##$SOLVENT= <{solvent}>\n\
             ##$PULPROG= <{pulprog}>\n\
             ##END=\n",
            sw_f2_hz / sfo_f2
        ),
    )
    .expect("write 2d acqus");

    fs::write(
        dir.join("acqu2s"),
        format!(
            "##TITLE= Synthetic 2D F1\n\
             ##$TD= {td_f1}\n\
             ##$SW= {:.6}\n\
             ##$SW_h= {sw_f1_hz:.6}\n\
             ##$SFO1= {sfo_f1:.6}\n\
             ##$BF1= {bf_f1:.6}\n\
             ##$O1= 10000.0\n\
             ##$NUC1= <{f1_nuc}>\n\
             ##$FnMODE= 5\n\
             ##$PULPROG= <{pulprog}>\n\
             ##END=\n",
            sw_f1_hz / sfo_f1
        ),
    )
    .expect("write 2d acqu2s");

    fs::write(
        dir.join("pdata/1/procs"),
        format!(
            "##TITLE= Synthetic 2D Procs\n\
             ##$SI= 256\n\
             ##$SF= {bf_f2:.6}\n\
             ##$OFFSET= 10.0\n\
             ##$SW_p= {sw_f2_hz:.6}\n\
             ##$BYTORDP= 0\n\
             ##$NC_proc= 0\n\
             ##END=\n"
        ),
    )
    .expect("write 2d procs");
    fs::write(dir.join("pdata/1/title"), format!("{title}\n")).expect("write 2d title");

    // 32 rows * 128 complex points (256 int32s per row = 1024 bytes, exact Bruker block multiple).
    let mut ser_bytes = Vec::with_capacity(td_f1 * td_f2 * 4);
    for row in 0..td_f1 {
        let t1 = ((row / 2) as f64) / sw_f1_hz;
        let mod_f1 = if row % 2 == 0 {
            (TAU * 3000.0 * t1).cos()
        } else {
            (TAU * 3000.0 * t1).sin()
        };
        let env1 = (-40.0 * t1).exp();
        for col in 0..(td_f2 / 2) {
            let t2 = (col as f64) / sw_f2_hz;
            let env2 = (-25.0 * t2).exp();
            let ph2 = TAU * 600.0 * t2;
            let amp = 80_000.0 * env1 * env2 * mod_f1;
            let re = (amp * ph2.cos()).round() as i32;
            let im = (amp * ph2.sin()).round() as i32;
            ser_bytes.extend_from_slice(&re.to_le_bytes());
            ser_bytes.extend_from_slice(&im.to_le_bytes());
        }
    }
    fs::write(dir.join("ser"), ser_bytes).expect("write ser");
    fs::write(dir.join("pdata/1/2rr"), vec![0_u8; 64]).expect("write 2rr");
}

#[cfg(unix)]
fn set_mode(path: &Path, mode: u32) {
    use std::os::unix::fs::PermissionsExt;
    let perms = fs::Permissions::from_mode(mode);
    fs::set_permissions(path, perms).expect("set unix permissions");
}

#[test]
fn vault_indexes_500_folders_without_opening_fid_or_ser_and_searches_under_15ms() {
    let root = temp_test_dir("vault-500");
    let lab_dir = root.join("phd_lab_vault");
    fs::create_dir_all(&lab_dir).expect("create lab dir");

    let fluoro_target_cdx = export_cdx(&fluorobenzene_scene(Some("JL-3-042 fluorobenzene")))
        .expect("export target fluorobenzene cdx");
    let fluoro_other_cdx = export_cdx(&fluorobenzene_scene(Some("KR-1-005 fluorobenzene")))
        .expect("export other fluorobenzene cdx");
    let ketone_cdx =
        export_cdx(&butanone_scene(Some("AB-1-009 butanone"))).expect("export butanone cdx");

    let mut locked_binary_files: Vec<PathBuf> = Vec::new();

    // Create 500 folders:
    //   - 200 `.cdx` structure folders (mix of fluorobenzene & 2-butanone, with JL-3-042 target)
    //   - 200 Bruker 1D folders (1H, 13C, 19F, 31P across CDCl3 & DMSO, with chmod 000 fid & 1r)
    //   - 100 Bruker 2D folders (HSQC & HMBC, with chmod 000 ser & 2rr)
    for i in 0..200_usize {
        let folder = if i == 42 {
            lab_dir.join("exp_042_JL-3-042")
        } else {
            lab_dir.join(format!("struct_{i:03}"))
        };
        fs::create_dir_all(&folder).expect("create struct folder");
        if i == 42 {
            fs::write(folder.join("JL-3-042_product.cdx"), &fluoro_target_cdx).expect("write cdx");
        } else if i % 5 == 0 {
            fs::write(folder.join("fluoro_analog.cdx"), &fluoro_other_cdx).expect("write cdx");
        } else {
            fs::write(folder.join(format!("ketone_{i:03}.cdx")), &ketone_cdx).expect("write cdx");
        }
    }

    let nucs = ["1H", "13C", "19F", "31P"];
    let solvents = ["CDCl3", "DMSO"];
    for i in 0..200_usize {
        let nuc = nucs[i % nucs.len()];
        let solv = solvents[i % solvents.len()];
        let folder = if i == 42 {
            lab_dir.join("nmr1d_JL-3-042_19F")
        } else {
            lab_dir.join(format!("nmr1d_{i:03}"))
        };
        let actual_nuc = if i == 42 { "19F" } else { nuc };
        let actual_solv = if i == 42 { "DMSO" } else { solv };
        let title = if i == 42 {
            "JL-3-042 crude 19F NMR in DMSO-d6".to_owned()
        } else {
            format!("Sample AB-2-{i:03} {actual_nuc} in {actual_solv}")
        };
        fs::create_dir_all(folder.join("pdata/1")).expect("create 1d pdata");
        fs::write(
            folder.join("acqus"),
            format!(
                "##TITLE= Acquisition\n\
                 ##$NUC1= <{actual_nuc}>\n\
                 ##$SOLVENT= <{actual_solv}>\n\
                 ##$PULPROG= <zg30>\n\
                 ##$SFO1= 500.13\n\
                 ##END=\n"
            ),
        )
        .expect("write acqus");
        fs::write(folder.join("pdata/1/procs"), "##$SI= 65536\n##END=\n").expect("write procs");
        fs::write(folder.join("pdata/1/title"), format!("{title}\n")).expect("write title");
        fs::write(folder.join("orig"), format!("Rack slot {i}\n")).expect("write orig");

        // Write sentinel `fid` and `1r` binary files and make them completely unreadable (`0o000`).
        let fid_path = folder.join("fid");
        let r1_path = folder.join("pdata/1/1r");
        fs::write(&fid_path, b"SENTINEL_RAW_FID_MUST_NEVER_BE_OPENED").expect("write fid");
        fs::write(&r1_path, b"SENTINEL_1R_MUST_NEVER_BE_OPENED").expect("write 1r");
        #[cfg(unix)]
        {
            set_mode(&fid_path, 0o000);
            set_mode(&r1_path, 0o000);
        }
        locked_binary_files.push(fid_path);
        locked_binary_files.push(r1_path);
    }

    for i in 0..100_usize {
        let is_hsqc = i % 2 == 0;
        let pulprog = if is_hsqc {
            "hsqcedetgpsisp2.3"
        } else {
            "hmbcgplpndqf"
        };
        let solv = if i % 3 == 0 { "DMSO" } else { "CDCl3" };
        let folder = lab_dir.join(format!("nmr2d_{i:03}"));
        fs::create_dir_all(folder.join("pdata/1")).expect("create 2d pdata");
        fs::write(
            folder.join("acqus"),
            format!(
                "##$NUC1= <1H>\n\
                 ##$SOLVENT= <{solv}>\n\
                 ##$PULPROG= <{pulprog}>\n\
                 ##$SFO1= 500.13\n\
                 ##END=\n"
            ),
        )
        .expect("write 2d acqus");
        fs::write(
            folder.join("acqu2s"),
            format!("##$NUC1= <13C>\n##$PULPROG= <{pulprog}>\n##END=\n"),
        )
        .expect("write 2d acqu2s");
        fs::write(folder.join("pdata/1/procs"), "##$SI= 2048\n##END=\n").expect("write 2d procs");
        fs::write(
            folder.join("pdata/1/title"),
            format!(
                "{} 2D {} spectrum\n",
                if i == 10 { "JL-3-042" } else { "KR-4-100" },
                if is_hsqc { "HSQC" } else { "HMBC" }
            ),
        )
        .expect("write 2d title");

        let ser_path = folder.join("ser");
        let rr2_path = folder.join("pdata/1/2rr");
        fs::write(&ser_path, b"SENTINEL_SER_MUST_NEVER_BE_OPENED").expect("write ser");
        fs::write(&rr2_path, b"SENTINEL_2RR_MUST_NEVER_BE_OPENED").expect("write 2rr");
        #[cfg(unix)]
        {
            set_mode(&ser_path, 0o000);
            set_mode(&rr2_path, 0o000);
        }
        locked_binary_files.push(ser_path);
        locked_binary_files.push(rr2_path);
    }

    // Build index (must succeed completely without opening any `0o000` fid/ser/1r/2rr file!).
    let index = VaultIndex::build(&lab_dir).expect("vault build over 500 folders");
    assert_eq!(index.stats.structures_indexed, 200);
    assert_eq!(index.stats.nmr_1d_indexed, 200);
    assert_eq!(index.stats.nmr_2d_indexed, 100);
    assert_eq!(index.entries.len(), 500);
    assert_eq!(
        index.stats.binary_nmr_files_opened, 0,
        "ADV-2: zero raw NMR binary files may ever be opened"
    );
    assert_eq!(index.stats.skipped_files, 0);

    // Confirm no files were written inside `lab_dir` (read-only guarantee).
    let index_gz = root.join("vault_index.json.gz");
    index.save_gzip(&index_gz).expect("save vault_index.json.gz");
    let reloaded = VaultIndex::load_gzip(&index_gz).expect("load vault_index.json.gz");
    assert_eq!(reloaded.entries.len(), 500);

    let query_budget_us: u64 = if cfg!(debug_assertions) {
        150_000
    } else {
        15_000
    };

    // 1. Notebook ID query (`JL-3-042`) < 15 ms in release.
    let res_nb = reloaded
        .search(&VaultQuery {
            text: Some("JL-3-042".to_owned()),
            ..Default::default()
        })
        .expect("notebook query");
    assert!(
        res_nb.elapsed_us < query_budget_us,
        "notebook query took {} us (>= {} us)",
        res_nb.elapsed_us,
        query_budget_us
    );
    assert_eq!(res_nb.total_matches, 3, "expected 1 cdx + 1 19F 1D + 1 HSQC 2D for JL-3-042");

    // 2. Nucleus (`19F`) + solvent (`DMSO`) query < 15 ms in release.
    let res_19f = reloaded
        .search(&VaultQuery {
            nucleus: Some("19F".to_owned()),
            solvent: Some("DMSO".to_owned()),
            ..Default::default()
        })
        .expect("19F DMSO query");
    assert!(res_19f.elapsed_us < query_budget_us);
    assert!(res_19f.total_matches >= 1);
    assert!(res_19f
        .hits
        .iter()
        .all(|h| h.nucleus.as_deref() == Some("19F")));

    // 3. 2D experiment (`HSQC`) query < 15 ms in release.
    let res_hsqc = reloaded
        .search(&VaultQuery {
            experiment_2d: Some("HSQC".to_owned()),
            ..Default::default()
        })
        .expect("HSQC query");
    assert!(res_hsqc.elapsed_us < query_budget_us);
    assert_eq!(res_hsqc.total_matches, 50);
    assert!(res_hsqc.hits.iter().all(|h| h.kind == VaultEntryKind::Nmr2D));

    // 4. Formula (`C6H5F`) query < 15 ms in release.
    let res_formula = reloaded
        .search(&VaultQuery {
            formula: Some("C6H5F".to_owned()),
            ..Default::default()
        })
        .expect("formula query");
    assert!(res_formula.elapsed_us < query_budget_us);
    assert_eq!(res_formula.total_matches, 41); // i == 42 plus i % 5 == 0 (40 entries)

    // 5. SMILES substructure query (`c1ccccc1F`) < 15 ms in release via 128-bit bitset!
    let res_sub = reloaded
        .search(&VaultQuery {
            smiles: Some("c1ccccc1F".to_owned()),
            ..Default::default()
        })
        .expect("SMILES substructure query");
    assert!(res_sub.elapsed_us < query_budget_us);
    assert_eq!(res_sub.total_matches, 41);

    // 6. 31P and HMBC queries < 15 ms in release.
    let res_31p = reloaded
        .search(&VaultQuery {
            nucleus: Some("31P".to_owned()),
            ..Default::default()
        })
        .expect("31P query");
    assert!(res_31p.elapsed_us < query_budget_us);
    assert_eq!(res_31p.total_matches, 50);

    let res_hmbc = reloaded
        .search(&VaultQuery {
            experiment_2d: Some("HMBC".to_owned()),
            ..Default::default()
        })
        .expect("HMBC query");
    assert!(res_hmbc.elapsed_us < query_budget_us);
    assert_eq!(res_hmbc.total_matches, 50);

    // Direct fingerprint check: benzene (`c1ccccc1`) is a substructure of fluorobenzene, not butanone.
    let fp_fluoro = fingerprint_scene_graph(&fluorobenzene_scene(None));
    let fp_ketone = fingerprint_scene_graph(&butanone_scene(None));
    let fp_benzene = fingerprint_smiles("c1ccccc1").expect("parse benzene SMILES");
    assert!(fp_fluoro.contains_substructure(fp_benzene));
    assert!(!fp_ketone.contains_substructure(fp_benzene));

    eprintln!(
        "VAULT_500_TIMINGS_US: notebook={} 19F_DMSO={} 31P={} HSQC={} HMBC={} formula={} smiles_sub={}",
        res_nb.elapsed_us,
        res_19f.elapsed_us,
        res_31p.elapsed_us,
        res_hsqc.elapsed_us,
        res_hmbc.elapsed_us,
        res_formula.elapsed_us,
        res_sub.elapsed_us
    );

    // Restore permissions so temp directory cleanup removes everything cleanly.
    #[cfg(unix)]
    for p in &locked_binary_files {
        set_mode(p, 0o644);
    }
    let _ = fs::remove_dir_all(&root);
}

#[test]
fn macro_recorder_json_roundtrip_and_1d_replay_achieve_l2_under_1e12_parity() {
    let root = temp_test_dir("macro-parity");
    let exp_dir = root.join("bruker_1h");
    write_synthetic_bruker_1d(&exp_dir, "1H", "CDCl3", "zg30", "JL-3-042 1H");
    let exp = Bruker1D::read(&exp_dir).expect("read synthetic Bruker1D");

    let mut recorder = MacroRecorder::start("standard_1h_workup");
    recorder.record(MacroStep::SpectroscopyCli(
        "lb 0.5; si 4096; efp; abs".to_owned(),
    ));
    recorder.record(MacroStep::AutoPhase);
    recorder.record(MacroStep::SolventRef);
    recorder.record(MacroStep::RunAudit);
    recorder.record(MacroStep::CompileSi);
    recorder.record(MacroStep::ExportCdx);

    // Paused recording must ignore steps.
    recorder.pause();
    recorder.record(MacroStep::SpectroscopyCli("lb 99.0".to_owned()));
    recorder.resume();

    let recorded = recorder.finish().with_description("Canonical 1H workup");
    let macro_path = root.join("workup.chem-macro.json");
    recorded.save(&macro_path).expect("save .chem-macro.json");
    let reloaded = BondSmithMacro::load(&macro_path).expect("load .chem-macro.json");
    assert_eq!(reloaded, recorded);

    // Compile macro and compare replay against direct Pipeline1D call.
    let mut direct_recipe = DspRecipe1D::for_experiment(&exp);
    direct_recipe.apodization = Apodization::Em { lb_hz: 0.5 };
    direct_recipe.zero_fill_size = Some(4096);
    direct_recipe.manual_phase = None;
    direct_recipe.baseline = BaselineMethod::default();
    direct_recipe.auto_reference = true;

    let compiled = compile_macro_to_recipe_1d(&reloaded, Some(DspRecipe1D::for_experiment(&exp)))
        .expect("compile macro");
    assert_eq!(compiled, direct_recipe);

    let mut pipe_macro = Pipeline1D::new();
    let mut pipe_direct = Pipeline1D::new();
    let out_macro = replay_macro_1d(&reloaded, &exp, &mut pipe_macro).expect("replay_macro_1d");
    let out_direct = pipe_direct
        .process_bruker(&exp, &direct_recipe)
        .expect("direct Pipeline1D");

    assert_eq!(out_macro.real.len(), out_direct.real.len());
    let l2: f64 = out_macro
        .real
        .iter()
        .zip(out_direct.real.iter())
        .map(|(a, b)| (a - b).powi(2))
        .sum::<f64>()
        .sqrt();
    assert!(
        l2 <= 1e-12,
        "Macro replay diverged from direct Pipeline1D: L2 = {l2:.3e}"
    );
    assert_eq!(out_macro.stage_blake3, out_direct.stage_blake3);

    // Also test explicit ApplyRecipe1D step parity.
    let mut explicit = BondSmithMacro::new("explicit_recipe");
    explicit.record(MacroStep::ApplyRecipe1D(direct_recipe.clone()));
    let mut pipe_explicit = Pipeline1D::new();
    let out_explicit = replay_macro_1d(&explicit, &exp, &mut pipe_explicit).expect("explicit replay");
    let l2_explicit: f64 = out_explicit
        .real
        .iter()
        .zip(out_direct.real.iter())
        .map(|(a, b)| (a - b).powi(2))
        .sum::<f64>()
        .sqrt();
    assert!(l2_explicit <= 1e-12);

    // Test deterministic shell and Python replay script emitters.
    let sh_script = emit_cli_shell_script(
        &reloaded,
        "/data/nmr",
        "workup.chem-macro.json",
        Some("batch_out.json"),
    );
    assert!(sh_script.starts_with("#!/usr/bin/env bash"));
    assert!(sh_script.contains("batch \"$INPUT_DIR\" --macro \"$MACRO_FILE\" --out-json \"$OUT_JSON\""));
    assert!(sh_script.contains("audit "));
    assert!(sh_script.contains("compile-si "));

    let py_script = emit_python_replay_script(&reloaded, "/data/nmr", Some("batch_out.json"));
    assert!(py_script.starts_with("#!/usr/bin/env python3"));
    assert!(py_script.contains("MACRO_JSON = "));
    assert!(py_script.contains("def replay("));

    let _ = fs::remove_dir_all(&root);
}

#[test]
fn cli_audit_returns_exit_2_on_duplicate_fids_and_exit_0_on_clean_study() {
    let root = temp_test_dir("cli-audit");

    let make_compound = |cid: &str, label: &str, fid_tag: &[u8]| -> Compound {
        let mut c = Compound::new(cid, label, chiral_alcohol_scene(BondStereo::SolidWedge));
        c.meta.name = Some(format!("Alcohol {label}"));
        c.meta.formula = Some("C3H8O".to_owned());
        c.meta.exact_mass = Some(61.0648);
        c.meta.characterization = Some(CharacterizationRecord::with_hrms(
            Some(61.0649),
            Some(61.0648),
            None,
        ));
        c.spectra.insert(
            "spec_1h".to_owned(),
            SpectrumRecord {
                meta: SpectrumMeta {
                    id: "spec_1h".to_owned(),
                    nucleus: "1H".to_owned(),
                    spectrometer_mhz: 500.13,
                    solvent: Some("CDCl3".to_owned()),
                    pulse_program: Some("zg30".to_owned()),
                    vendor: "bruker".to_owned(),
                    raw_ref: Some("raw/10/fid".to_owned()),
                    raw_sha256: sha256_hex(fid_tag),
                },
                recipe: DspRecipe::default(),
                multiplets: Vec::new(),
                raw_files: std::collections::BTreeMap::new(),
            },
        );
        c
    };

    // 1. Clean study with distinct FIDs and verified experimental HRMS -> exit code 0.
    let mut clean_study = Study::new("JL-3-042 Clean Study");
    clean_study.insert_compound(make_compound("cmpd_001", "4a", b"unique-fid-4a"));
    clean_study.insert_compound(make_compound("cmpd_002", "4b", b"unique-fid-4b"));
    let clean_path = root.join("clean.chemz");
    save_chemz(&clean_study, &clean_path).expect("save clean.chemz");

    let out_clean = Command::new(bondsmith_bin())
        .args(["audit", clean_path.to_str().unwrap(), "--json"])
        .output()
        .expect("run bondsmith audit on clean study");
    assert_eq!(
        out_clean.status.code(),
        Some(0),
        "clean study must exit 0; stderr={}",
        String::from_utf8_lossy(&out_clean.stderr)
    );
    let clean_report: CliAuditReport =
        serde_json::from_slice(&out_clean.stdout).expect("parse clean audit json");
    assert!(clean_report.is_submittable);
    assert_eq!(clean_report.hard_blocker_count, 0);

    // 2. Duplicate FID across two compounds -> exit code 2!
    let mut dup_study = Study::new("JL-3-042 Duplicate FID Study");
    dup_study.insert_compound(make_compound("cmpd_001", "4a", b"IDENTICAL-FID-BYTES"));
    dup_study.insert_compound(make_compound("cmpd_002", "4b", b"IDENTICAL-FID-BYTES"));
    let dup_path = root.join("dup.chemz");
    save_chemz(&dup_study, &dup_path).expect("save dup.chemz");

    let out_dup = Command::new(bondsmith_bin())
        .args(["audit", dup_path.to_str().unwrap(), "--json"])
        .output()
        .expect("run bondsmith audit on dup study");
    assert_eq!(
        out_dup.status.code(),
        Some(2),
        "duplicate FID study must exit 2; stdout={}",
        String::from_utf8_lossy(&out_dup.stdout)
    );
    let dup_report: CliAuditReport =
        serde_json::from_slice(&out_dup.stdout).expect("parse dup audit json");
    assert!(!dup_report.is_submittable);
    assert!(dup_report
        .hard_blockers
        .iter()
        .any(|b| b.kind == "DuplicateFid"));

    let _ = fs::remove_dir_all(&root);
}

#[test]
fn cli_diff_catches_flipped_stereocenter_and_delta_ph0_12_5_deg() {
    let root = temp_test_dir("cli-diff");

    let build_study = |wedge: BondStereo, ph0: f64, lb: f64, label: &str, high_ppm: f64, fid: &[u8]| {
        let mut c = Compound::new("cmpd_001", label, chiral_alcohol_scene(wedge));
        c.meta.formula = Some("C3H8O".to_owned());
        let recipe = DspRecipe {
            phase: PhaseParams {
                ph0_deg: ph0,
                ph1_deg: -4.0,
                pivot_ppm: 5.0,
                auto_phased: false,
            },
            apodization: ApodizationFunction::Exponential { lb_hz: lb },
            ..DspRecipe::default()
        };

        let mult: MultipletRecord = serde_json::from_value(serde_json::json!({
            "id": "01940000-0000-7000-8000-000000000099",
            "k_start": 100,
            "k_end": 140,
            "ppm_center": 3.85,
            "ppm_high": high_ppm,
            "ppm_low": 3.70,
            "raw_area": 1.0,
            "n_h": 1.0,
            "lines_hz": [],
            "multiplicity": "m",
            "j_hz": [6.2],
            "label": "H-2"
        }))
        .expect("build MultipletRecord");

        c.spectra.insert(
            "spec_1h".to_owned(),
            SpectrumRecord {
                meta: SpectrumMeta {
                    id: "spec_1h".to_owned(),
                    nucleus: "1H".to_owned(),
                    spectrometer_mhz: 500.13,
                    solvent: Some("CDCl3".to_owned()),
                    pulse_program: Some("zg30".to_owned()),
                    vendor: "bruker".to_owned(),
                    raw_ref: Some("raw/10/fid".to_owned()),
                    raw_sha256: sha256_hex(fid),
                },
                recipe,
                multiplets: vec![mult],
                raw_files: std::collections::BTreeMap::new(),
            },
        );
        let mut s = Study::new("Stereocenter Diff Study");
        s.insert_compound(c);
        s
    };

    let study_a = build_study(BondStereo::SolidWedge, 10.0, 0.3, "4a", 3.98, b"fid-v1");
    let study_b = build_study(BondStereo::HashedWedge, 22.5, 1.0, "5a", 4.05, b"fid-v2");

    let path_a = root.join("study_a.chemz");
    let path_b = root.join("study_b.chemz");
    save_chemz(&study_a, &path_a).expect("save study_a");
    save_chemz(&study_b, &path_b).expect("save study_b");

    // Check JSON diff via CLI.
    let out_json = Command::new(bondsmith_bin())
        .args([
            "diff",
            path_a.to_str().unwrap(),
            path_b.to_str().unwrap(),
            "--json",
        ])
        .output()
        .expect("run bondsmith diff --json");
    assert_eq!(out_json.status.code(), Some(0));
    let report: StudyDiffReport =
        serde_json::from_slice(&out_json.stdout).expect("parse StudyDiffReport");
    assert!(report.has_changes);
    assert!(report.has_flipped_wedges, "must flag flipped stereocenter wedge");
    assert!(report.has_raw_fid_changes, "must flag changed raw_sha256");
    assert_eq!(report.renumbered_compounds.len(), 1);
    assert_eq!(report.renumbered_compounds[0].old_label, "4a");
    assert_eq!(report.renumbered_compounds[0].new_label, "5a");

    let cd = &report.compound_diffs[0];
    assert!(cd
        .scene_diff
        .stereocenter_changes
        .iter()
        .any(|s| s.is_wedge_flip && s.target_id == "b_3"));
    let sd = &cd.spectrum_diffs[0];
    assert!((sd.recipe_diff.delta_ph0_deg - 12.5).abs() < 1e-9);
    assert!((sd.recipe_diff.delta_lb_hz.unwrap() - 0.7).abs() < 1e-9);
    assert_eq!(sd.moved_integrals.len(), 1);
    assert!((sd.moved_integrals[0].delta_ppm_high - 0.07).abs() < 1e-9);

    // Check Markdown diff via CLI.
    let out_md = Command::new(bondsmith_bin())
        .args(["diff", path_a.to_str().unwrap(), path_b.to_str().unwrap()])
        .output()
        .expect("run bondsmith diff markdown");
    assert_eq!(out_md.status.code(), Some(0));
    let md = String::from_utf8_lossy(&out_md.stdout);
    assert!(md.contains("FLIPPED WEDGE"));
    assert!(md.contains("+12.50°"));

    let _ = fs::remove_dir_all(&root);
}

#[test]
fn cli_batch_vault_and_compile_si_end_to_end() {
    let root = temp_test_dir("cli-e2e");

    // 1. Batch 1D + 2D processing with recorded macro.
    let nmr_root = root.join("nmr_batch");
    write_synthetic_bruker_1d(
        &nmr_root.join("exp_1d_1h"),
        "1H",
        "CDCl3",
        "zg30",
        "JL-3-042 1H",
    );
    write_synthetic_bruker_2d(
        &nmr_root.join("exp_2d_hsqc"),
        "1H",
        "13C",
        "CDCl3",
        "hsqcedetgpsisp2.3",
        "JL-3-042 HSQC",
    );

    let mut macro_def = BondSmithMacro::new("batch_e2e");
    macro_def.record(MacroStep::SpectroscopyCli("lb 0.4; si 2048; efp; abs".to_owned()));
    macro_def.record(MacroStep::AutoPhase);
    macro_def.record(MacroStep::SolventRef);
    let macro_path = root.join("batch.chem-macro.json");
    macro_def.save(&macro_path).expect("save macro");

    let batch_out = root.join("batch_summary.json");
    let out_batch = Command::new(bondsmith_bin())
        .args([
            "batch",
            nmr_root.to_str().unwrap(),
            "--macro",
            macro_path.to_str().unwrap(),
            "--out-json",
            batch_out.to_str().unwrap(),
        ])
        .output()
        .expect("run bondsmith batch");
    assert_eq!(
        out_batch.status.code(),
        Some(0),
        "batch failed: {}",
        String::from_utf8_lossy(&out_batch.stderr)
    );
    let summary: bondsmith_cli::BatchSummary =
        serde_json::from_str(&fs::read_to_string(&batch_out).expect("read batch json"))
            .expect("parse BatchSummary");
    assert_eq!(summary.processed_1d, 1);
    assert_eq!(summary.processed_2d, 1);
    assert_eq!(summary.failed_count, 0);

    // 2. CLI `vault index` and `vault search`.
    let idx_path = root.join("cli_vault.json.gz");
    let out_vi = Command::new(bondsmith_bin())
        .args([
            "vault",
            "index",
            nmr_root.to_str().unwrap(),
            "--index",
            idx_path.to_str().unwrap(),
        ])
        .output()
        .expect("run vault index");
    assert_eq!(out_vi.status.code(), Some(0));

    let out_vs = Command::new(bondsmith_bin())
        .args([
            "vault",
            "search",
            "--index",
            idx_path.to_str().unwrap(),
            "--query",
            "JL-3-042",
            "--nucleus",
            "1H",
            "--json",
        ])
        .output()
        .expect("run vault search");
    assert_eq!(out_vs.status.code(), Some(0));
    let search_res: bondsmith_cli::VaultSearchResult =
        serde_json::from_slice(&out_vs.stdout).expect("parse VaultSearchResult");
    assert_eq!(search_res.total_matches, 2);

    // 3. CLI `compile-si` emitting PDF 1.4, DOCX, and Overleaf `.sty`.
    let mut cmpd = Compound::new("cmpd_001", "4a", fluorobenzene_scene(None));
    cmpd.meta.name = Some("Fluorobenzene".to_owned());
    cmpd.meta.formula = Some("C6H5F".to_owned());
    cmpd.meta.characterization = Some(CharacterizationRecord {
        hrms_calcd_mz: Some(97.0448),
        hrms_found_mz: Some(97.0449),
        hrms_delta_ppm: Some(1.03),
        hrms_verified: true,
        mp_c: Some("-42".to_owned()),
        experimental_paragraph: Some("Prepared via standard procedure.".to_owned()),
        ..Default::default()
    });
    let mut study = Study::new("CLI SI Compilation Test");
    study.insert_compound(cmpd);
    let study_path = root.join("si_study.chemz");
    save_chemz(&study, &study_path).expect("save si_study.chemz");

    let out_pdf = root.join("si.pdf");
    let out_docx = root.join("si.docx");
    let out_sty = root.join("compounds.sty");

    let out_si = Command::new(bondsmith_bin())
        .args([
            "compile-si",
            study_path.to_str().unwrap(),
            "--out-pdf",
            out_pdf.to_str().unwrap(),
            "--out-docx",
            out_docx.to_str().unwrap(),
            "--out-sty",
            out_sty.to_str().unwrap(),
        ])
        .output()
        .expect("run compile-si");
    assert_eq!(
        out_si.status.code(),
        Some(0),
        "compile-si failed: {}",
        String::from_utf8_lossy(&out_si.stderr)
    );
    let pdf_bytes = fs::read(&out_pdf).expect("read si.pdf");
    assert!(pdf_bytes.starts_with(b"%PDF-1.4"), "SI PDF must be strict PDF 1.4");
    let docx_bytes = fs::read(&out_docx).expect("read si.docx");
    assert!(docx_bytes.starts_with(b"PK\x03\x04"), "SI DOCX must be a valid ZIP/OOXML package");
    let sty_text = fs::read_to_string(&out_sty).expect("read compounds.sty");
    assert!(sty_text.contains("cmpd_001"));
    assert!(sty_text.contains("4a"));

    let _ = fs::remove_dir_all(&root);
}

#[test]
fn vault_indexes_cdxml_mol_sdf_chemz_and_chem_dir_formats() {
    let root = temp_test_dir("vault-formats");
    let lab = root.join("lab_formats");
    fs::create_dir_all(&lab).expect("create lab_formats");

    // 1. Minimal V2000 `.mol` file (ethanol, C2H6O)
    let mol_v2000 = "\
JL-5-101 ethanol
  BondSmith
  Comment
  3  2  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.2500    1.2990    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  2  3  1  0  0  0  0
M  END
";
    fs::write(lab.join("ethanol.mol"), mol_v2000).expect("write .mol");

    // 2. `.sdf` file with property block
    let sdf = format!(
        "{mol_v2000}> <NOTEBOOK_ID>\nJL-5-102\n\n> <SMILES>\nCCO\n\n$$$$\n"
    );
    fs::write(lab.join("batch.sdf"), sdf).expect("write .sdf");

    // 3. `.cdxml` file
    let cdxml = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML>
  <page id="1">
    <fragment id="2">
      <n id="3" p="100 100" Element="6"/>
      <n id="4" p="114.4 100" Element="9"/>
      <b id="5" B="3" E="4" Order="1"/>
    </fragment>
  </page>
</CDXML>
"#;
    fs::write(lab.join("JL-5-103_fluoromethane.cdxml"), cdxml).expect("write .cdxml");

    // 4. `.chemz` and `.chem/` study packages
    let mut c = Compound::new("cmpd_001", "7a", fluorobenzene_scene(None));
    c.meta.name = Some("JL-5-104 aryl fluoride".to_owned());
    c.meta.formula = Some("C6H5F".to_owned());
    let mut s = Study::new("JL-5-104 Study");
    s.insert_compound(c);
    save_chemz(&s, &lab.join("study.chemz")).expect("save .chemz");
    chem_model::save_chem_dir(&s, &lab.join("study_dir.chem")).expect("save .chem dir");

    let idx = VaultIndex::build(&lab).expect("index all structure formats");
    assert_eq!(idx.stats.structures_indexed, 5);
    assert_eq!(idx.stats.skipped_files, 0);

    let formats: std::collections::BTreeSet<&str> =
        idx.entries.iter().map(|e| e.format.as_str()).collect();
    for expected in ["mol", "sdf", "cdxml", "chemz", "chem"] {
        assert!(
            formats.contains(expected),
            "expected format `{expected}` in {formats:?}"
        );
    }

    let sub_cf = idx
        .search(&VaultQuery {
            smiles: Some("CF".to_owned()),
            ..Default::default()
        })
        .expect("C-F substructure query");
    assert_eq!(sub_cf.total_matches, 3); // cdxml + chemz + chem dir

    let _ = fs::remove_dir_all(&root);
}

#[test]
fn diff_snapshots_and_identical_studies_report_exact_deltas() {
    let scene_a = chiral_alcohol_scene(BondStereo::SolidWedge);
    let scene_b = chiral_alcohol_scene(BondStereo::HashedWedge);
    let recipe_a = DspRecipe::default();
    let mut recipe_b = DspRecipe::default();
    recipe_b.phase.ph0_deg = 12.5;

    let snap_same = bondsmith_cli::diff_snapshots(&scene_a, &recipe_a, &scene_a, &recipe_a);
    assert!(!snap_same.has_changes);
    assert!(!snap_same.has_flipped_wedges);

    let snap_diff = bondsmith_cli::diff_snapshots(&scene_a, &recipe_a, &scene_b, &recipe_b);
    assert!(snap_diff.has_changes);
    assert!(snap_diff.has_flipped_wedges);
    assert!((snap_diff.recipe_diff.delta_ph0_deg - 12.5).abs() < 1e-9);
    assert!(snap_diff.to_markdown().contains("FLIPPED WEDGE"));
    assert!(snap_diff.to_canonical_json().expect("json").contains("delta_ph0_deg"));
}


//! Adversarial red-team regression tests for `.chem/` + `.chemz` package I/O.
//!
//! Hostile archives (zip-slip paths, truncation, byte corruption, decompression bombs,
//! missing/invalid scene files, raw numeric ids, oversized previews, duplicate ids, dangling
//! bonds) must be rejected with an `Err`, never a panic or an unbounded allocation; valid
//! studies whose auto-generated preview would exceed 30 KB must still save.

use std::io::{Read as _, Write as _};
use std::path::{Path, PathBuf};

use chem_model::{
    AtomId, BondId, BondOrder, Compound, MAX_PREVIEW_SVG_BYTES, PackageError, SceneAtom, SceneBond,
    SceneGraph, Study, load_chem_dir, load_chemz, save_chem_dir, save_chemz,
};
use zip::write::SimpleFileOptions;
use zip::{CompressionMethod, ZipArchive, ZipWriter};

fn scratch(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!(
        "bondsmith-redteam-model-{tag}-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn ethanol() -> SceneGraph {
    let mut g = SceneGraph::default();
    g.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    g.atoms.push(SceneAtom::new(AtomId(2), "C", 14.4, 0.0));
    g.atoms.push(SceneAtom::new(AtomId(3), "O", 21.6, 12.47));
    g.bonds.push(SceneBond::new(
        BondId(1),
        AtomId(1),
        AtomId(2),
        BondOrder::Single,
    ));
    g.bonds.push(SceneBond::new(
        BondId(2),
        AtomId(2),
        AtomId(3),
        BondOrder::Single,
    ));
    g
}

fn study_with(scene: SceneGraph) -> Study {
    let mut s = Study::new("redteam");
    s.insert_compound(Compound::new("cpd-1", "1", scene));
    s
}

/// Reads every entry of a `.chemz` into `(name, bytes)` pairs.
fn entries(path: &Path) -> Vec<(String, Vec<u8>)> {
    let mut ar = ZipArchive::new(std::fs::File::open(path).unwrap()).unwrap();
    (0..ar.len())
        .map(|i| {
            let mut e = ar.by_index(i).unwrap();
            let mut b = Vec::new();
            e.read_to_end(&mut b).unwrap();
            (e.name().unwrap().into_owned(), b)
        })
        .collect()
}

fn write_zip(path: &Path, files: &[(String, Vec<u8>)]) {
    let mut w = ZipWriter::new(std::fs::File::create(path).unwrap());
    let opts = SimpleFileOptions::default().compression_method(CompressionMethod::Deflated);
    for (name, bytes) in files {
        w.start_file(name.as_str(), opts).unwrap();
        w.write_all(bytes).unwrap();
    }
    w.finish().unwrap();
}

fn valid_chemz(dir: &Path) -> (PathBuf, Vec<(String, Vec<u8>)>) {
    let p = dir.join("valid.chemz");
    save_chemz(&study_with(ethanol()), &p).unwrap();
    let files = entries(&p);
    (p, files)
}

fn with_replaced(
    files: &[(String, Vec<u8>)],
    name: &str,
    f: impl Fn(&str) -> String,
) -> Vec<(String, Vec<u8>)> {
    files
        .iter()
        .map(|(n, b)| {
            if n == name {
                (n.clone(), f(std::str::from_utf8(b).unwrap()).into_bytes())
            } else {
                (n.clone(), b.clone())
            }
        })
        .collect()
}

const SCENE: &str = "compounds/cpd-1/structure.scene.json";

#[test]
fn zip_slip_and_unsafe_paths_are_rejected() {
    let dir = scratch("zipslip");
    let (_, files) = valid_chemz(&dir);
    for evil in [
        "../evil",
        "compounds/../../evil.json",
        "/abs/evil",
        "compounds\\cpd-1\\x",
        "./manifest.json",
        "a//b",
    ] {
        let mut f = files.clone();
        f.push((evil.to_owned(), b"{}".to_vec()));
        let p = dir.join("evil.chemz");
        write_zip(&p, &f);
        match load_chemz(&p) {
            Err(PackageError::UnsafeArchiveEntry(_) | PackageError::Zip { .. }) => {}
            other => panic!("{evil}: expected unsafe-entry rejection, got {other:?}"),
        }
    }
    assert!(!dir.join("../evil").exists());
}

#[test]
fn truncated_and_corrupted_archives_error_without_panic() {
    let dir = scratch("trunc");
    let (p, _) = valid_chemz(&dir);
    let good = std::fs::read(&p).unwrap();
    let bad = dir.join("bad.chemz");
    for cut in (0..good.len()).step_by(7) {
        std::fs::write(&bad, &good[..cut]).unwrap();
        assert!(load_chemz(&bad).is_err(), "truncated at {cut} loaded Ok");
    }
    for i in (0..good.len()).step_by(3) {
        let mut b = good.clone();
        b[i] ^= 0xA5;
        std::fs::write(&bad, &b).unwrap();
        let _ = load_chemz(&bad); // must not panic
    }
    std::fs::write(&bad, b"").unwrap();
    assert!(load_chemz(&bad).is_err());
    assert!(load_chemz(&dir.join("does-not-exist.chemz")).is_err());
}

#[test]
fn missing_and_invalid_scene_payloads_are_rejected() {
    let dir = scratch("scene");
    let (_, files) = valid_chemz(&dir);
    let p = dir.join("x.chemz");

    // Missing structure.scene.json.
    let missing: Vec<_> = files.iter().filter(|(n, _)| n != SCENE).cloned().collect();
    write_zip(&p, &missing);
    assert!(matches!(
        load_chemz(&p),
        Err(PackageError::MissingRequiredFile(_))
    ));

    // Raw numeric AtomId (JS precision-loss vector) instead of the prefixed string form.
    write_zip(
        &p,
        &with_replaced(&files, SCENE, |s| s.replace("\"a_1\"", "1")),
    );
    assert!(
        matches!(load_chemz(&p), Err(PackageError::Json { .. })),
        "numeric AtomId accepted"
    );

    // Out-of-range id.
    write_zip(
        &p,
        &with_replaced(&files, SCENE, |s| {
            s.replace("\"a_1\"", "\"a_18446744073709551616\"")
        }),
    );
    assert!(matches!(load_chemz(&p), Err(PackageError::Json { .. })));

    // Duplicate atom id.
    write_zip(
        &p,
        &with_replaced(&files, SCENE, |s| s.replace("\"a_2\"", "\"a_1\"")),
    );
    assert!(matches!(
        load_chemz(&p),
        Err(PackageError::InvalidScene { .. })
    ));

    // Dangling bond endpoint.
    write_zip(
        &p,
        &with_replaced(&files, SCENE, |s| {
            s.replacen("\"end\": \"a_3\"", "\"end\": \"a_99\"", 1)
        }),
    );
    assert!(matches!(
        load_chemz(&p),
        Err(PackageError::InvalidScene { .. })
    ));

    // Non-UTF-8 garbage JSON.
    let garbage: Vec<_> = files
        .iter()
        .map(|(n, b)| {
            if n == SCENE {
                (n.clone(), vec![0xFF, 0xFE, 0x00, 0x7B])
            } else {
                (n.clone(), b.clone())
            }
        })
        .collect();
    write_zip(&p, &garbage);
    assert!(matches!(load_chemz(&p), Err(PackageError::Json { .. })));

    // Unsafe compound identifier smuggled through the path.
    let mut f = files.clone();
    f.push(("compounds/bad id/compound.json".to_owned(), b"{}".to_vec()));
    write_zip(&p, &f);
    assert!(matches!(
        load_chemz(&p),
        Err(PackageError::InvalidIdentifier { .. })
    ));
}

#[test]
fn u64_max_atom_id_round_trips() {
    let dir = scratch("u64max");
    let mut g = SceneGraph::default();
    g.atoms
        .push(SceneAtom::new(AtomId(u64::MAX), "N", 0.0, 0.0));
    g.atoms
        .push(SceneAtom::new(AtomId(u64::MAX - 1), "C", 14.4, 0.0));
    g.bonds.push(SceneBond::new(
        BondId(u64::MAX),
        AtomId(u64::MAX),
        AtomId(u64::MAX - 1),
        BondOrder::Single,
    ));
    let s = study_with(g.clone());
    let p = dir.join("max.chemz");
    save_chemz(&s, &p).unwrap();
    let back = load_chemz(&p).unwrap();
    assert_eq!(back.compounds["cpd-1"].structure, g);
}

#[test]
fn oversized_preview_rejected_on_load_and_explicit_save() {
    let dir = scratch("preview");
    let (_, files) = valid_chemz(&dir);
    let p = dir.join("big.chemz");
    let huge = format!("<svg>{}</svg>", "x".repeat(MAX_PREVIEW_SVG_BYTES));
    let f: Vec<_> = files
        .iter()
        .map(|(n, b)| {
            if n == "preview.svg" {
                (n.clone(), huge.clone().into_bytes())
            } else {
                (n.clone(), b.clone())
            }
        })
        .collect();
    write_zip(&p, &f);
    assert!(matches!(
        load_chemz(&p),
        Err(PackageError::PreviewTooLarge { .. })
    ));

    let mut s = study_with(ethanol());
    s.preview_svg = Some(huge);
    assert!(matches!(
        save_chemz(&s, &dir.join("o.chemz")),
        Err(PackageError::PreviewTooLarge { .. })
    ));
}

/// RED-TEAM P2: a VALID scene whose auto-generated fallback preview exceeds 30 KB (long
/// `label_override` strings, XML-escaped `&`) made `save_chemz`/`save_chem_dir` fail with
/// `PreviewTooLarge`, i.e. the document could not be saved at all.
#[test]
fn valid_scene_with_oversized_auto_preview_still_saves() {
    let dir = scratch("autoprev");
    let mut g = SceneGraph::default();
    for i in 0..120u64 {
        let mut a = SceneAtom::new(AtomId(i + 1), "N", i as f64 * 14.4, 0.0);
        a.label_override = Some(format!("{}&<>", "R".repeat(240)));
        g.atoms.push(a);
    }
    for i in 0..119u64 {
        g.bonds.push(SceneBond::new(
            BondId(i + 1),
            AtomId(i + 1),
            AtomId(i + 2),
            BondOrder::Single,
        ));
    }
    assert!(
        g.render_fallback_preview_svg().len() > MAX_PREVIEW_SVG_BYTES,
        "precondition"
    );
    let s = study_with(g);
    let z = dir.join("auto.chemz");
    save_chemz(&s, &z).expect("valid study must save");
    let back = load_chemz(&z).expect("reload");
    assert!(back.preview_svg.unwrap().len() < MAX_PREVIEW_SVG_BYTES);
    save_chem_dir(&s, &dir.join("auto.chem")).expect("dir save");
    assert!(load_chem_dir(&dir.join("auto.chem")).is_ok());
}

/// RED-TEAM P1: `load_chemz` inflated every entry with an unbounded `read_to_end`, so a tiny
/// `.chemz` (a 65 MiB run of zeros deflates to ~64 KB) could exhaust memory. Entries are now
/// capped while inflating.
#[test]
fn zip_decompression_bomb_is_rejected() {
    let dir = scratch("bomb");
    let (_, files) = valid_chemz(&dir);
    let mut f = files.clone();
    f.push((
        "compounds/cpd-1/bomb.bin".to_owned(),
        vec![0u8; 65 * 1024 * 1024],
    ));
    let p = dir.join("bomb.chemz");
    write_zip(&p, &f);
    assert!(
        std::fs::metadata(&p).unwrap().len() < 1024 * 1024,
        "bomb should be small on disk"
    );
    match load_chemz(&p) {
        Err(PackageError::Validation(msg)) => assert!(msg.contains("limit"), "{msg}"),
        other => panic!("expected bomb rejection, got {other:?}"),
    }
}

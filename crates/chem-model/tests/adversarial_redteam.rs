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

/// A valid scene whose auto-generated fallback preview exceeds 30 KB (e.g. long
/// `label_override` strings with XML-escaped `&`) must still save cleanly by falling back
/// to a compact preview rather than failing with `PreviewTooLarge`.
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

/// `load_chemz` must cap decompressed entry size while inflating so a tiny `.chemz`
/// decompression bomb (e.g. 65 MiB of zeros) is rejected instead of exhausting memory.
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

#[test]
fn style_overrides_validation_rejects_non_positive_nan_and_out_of_range() {
    use chem_model::{SceneError, StyleOverrides};

    let base = ethanol();
    assert!(base.validate().is_ok());

    type StyleMutator = fn(&mut StyleOverrides);
    let bad_cases: &[(&str, StyleMutator)] = &[
        ("fixed_bond_length_pt", |o| o.fixed_bond_length_pt = Some(0.0)),
        ("fixed_bond_length_pt", |o| o.fixed_bond_length_pt = Some(-1.0)),
        ("fixed_bond_length_pt", |o| o.fixed_bond_length_pt = Some(f64::NAN)),
        ("plain_line_width_pt", |o| o.plain_line_width_pt = Some(-5.0)),
        ("plain_line_width_pt", |o| o.plain_line_width_pt = Some(0.0)),
        ("plain_line_width_pt", |o| o.plain_line_width_pt = Some(f64::INFINITY)),
        ("bold_wedge_width_pt", |o| o.bold_wedge_width_pt = Some(-2.0)),
        ("hash_spacing_pt", |o| o.hash_spacing_pt = Some(0.0)),
        ("margin_width_pt", |o| o.margin_width_pt = Some(-0.1)),
        ("margin_width_pt", |o| o.margin_width_pt = Some(f64::NAN)),
        ("double_bond_spacing_pct", |o| o.double_bond_spacing_pct = Some(4.9)),
        ("double_bond_spacing_pct", |o| o.double_bond_spacing_pct = Some(50.1)),
        ("double_bond_spacing_pct", |o| o.double_bond_spacing_pct = Some(f64::NAN)),
        ("atom_font_size_pt", |o| o.atom_font_size_pt = Some(0.0)),
        ("atom_font_size_pt", |o| o.atom_font_size_pt = Some(f64::NAN)),
    ];
    for &(want_field, mutate) in bad_cases {
        let mut g = base.clone();
        mutate(&mut g.style_overrides);
        assert_eq!(
            g.validate(),
            Err(SceneError::InvalidStyleOverride { field: want_field }),
            "expected InvalidStyleOverride for {want_field}"
        );
    }

    // Valid edge values pass (including margin_width_pt = 0.0 and double_bond_spacing_pct bounds).
    let mut ok = base;
    ok.style_overrides.margin_width_pt = Some(0.0);
    ok.style_overrides.double_bond_spacing_pct = Some(5.0);
    ok.style_overrides.plain_line_width_pt = Some(0.6);
    ok.style_overrides.atom_font_size_pt = Some(10.0);
    assert!(ok.validate().is_ok());
    ok.style_overrides.double_bond_spacing_pct = Some(50.0);
    assert!(ok.validate().is_ok());
}

#[test]
fn coordinates_beyond_max_coord_pt_are_rejected_by_validate() {
    use chem_model::{
        ArrowId, ArrowKind, MAX_COORD_PT, Point2D, SceneError, SchemeArrow, SchemeShape,
        SchemeShapeKind, ShapeId,
    };

    let mut g = SceneGraph::default();
    g.atoms.push(SceneAtom::new(AtomId(1), "C", MAX_COORD_PT, -MAX_COORD_PT));
    assert!(g.validate().is_ok());

    for bad_x in [MAX_COORD_PT + 1.0, -MAX_COORD_PT - 1.0, 1.0e40, f64::INFINITY] {
        let mut bad = SceneGraph::default();
        bad.atoms.push(SceneAtom::new(AtomId(1), "C", bad_x, 0.0));
        assert_eq!(bad.validate(), Err(SceneError::NonFiniteCoordinate(AtomId(1))));
    }

    let mut bad_arrow = SceneGraph::default();
    bad_arrow.arrows.push(SchemeArrow {
        id: ArrowId(1),
        kind: ArrowKind::Straight,
        start: Point2D::new(0.0, 0.0),
        end: Point2D::new(1.0e40, 0.0),
        control: None,
        color: None,
        width_pt: None,
        fill_hex: None,
        above_label: None,
        below_label: None,
        above_offset_pt: 0.0,
        below_offset_pt: 0.0,
    });
    assert_eq!(
        bad_arrow.validate(),
        Err(SceneError::InvalidArrowGeometry(ArrowId(1)))
    );

    let mut bad_shape = SceneGraph::default();
    bad_shape.shapes.push(SchemeShape {
        id: ShapeId(1),
        kind: SchemeShapeKind::HeaderBar {
            min: Point2D::new(0.0, 0.0),
            max: Point2D::new(1.0e40, 10.0),
            fill_hex: "#ffffff".to_owned(),
            text: chem_model::RichText::plain("x"),
        },
    });
    assert_eq!(
        bad_shape.validate(),
        Err(SceneError::InvalidShapeGeometry(ShapeId(1)))
    );
}

#[test]
fn rich_text_from_markup_bounds_recursion_runs_linear_and_handles_bold_italic() {
    use std::time::Instant;

    use chem_model::{RichRun, RichText, TextScript};

    // Deep nesting must not overflow the stack.
    let deep = format!("{}{}", "_{".repeat(20_000), "}".repeat(20_000));
    let rt_deep = RichText::from_markup(&deep);
    assert!(!rt_deep.is_empty());

    // Unmatched braces must run in O(N) time.
    let t0 = Instant::now();
    let unmatched_sub = "_{".repeat(5_000);
    let rt_sub = RichText::from_markup(&unmatched_sub);
    assert_eq!(rt_sub.plain_text(), unmatched_sub);

    let unmatched_col = "{#fff|".repeat(5_000);
    let rt_col = RichText::from_markup(&unmatched_col);
    assert_eq!(rt_col.plain_text(), unmatched_col);
    assert!(
        t0.elapsed().as_millis() < 200,
        "unmatched markup took {:?} (expected linear time)",
        t0.elapsed()
    );

    // ***bold+italic*** round-trip.
    let bi = RichText::from_markup("***bolditalic***");
    assert_eq!(
        bi.runs,
        vec![RichRun {
            text: "bolditalic".to_owned(),
            bold: true,
            italic: true,
            color: None,
            script: TextScript::Normal,
        }]
    );

    // *a ***b*** c* preserves outer italic and inner bold+italic.
    let nested = RichText::from_markup("*a ***b*** c*");
    assert_eq!(
        nested.runs,
        vec![
            RichRun {
                text: "a ".to_owned(),
                bold: false,
                italic: true,
                color: None,
                script: TextScript::Normal,
            },
            RichRun {
                text: "b".to_owned(),
                bold: true,
                italic: true,
                color: None,
                script: TextScript::Normal,
            },
            RichRun {
                text: " c".to_owned(),
                bold: false,
                italic: true,
                color: None,
                script: TextScript::Normal,
            },
        ]
    );

    // En-dash (U+2013) in unbraced superscript shorthand (`F^–`).
    let f_anion = RichText::from_markup("F^\u{2013}");
    assert_eq!(
        f_anion.runs,
        vec![
            RichRun::plain("F"),
            RichRun {
                text: "\u{2013}".to_owned(),
                bold: false,
                italic: false,
                color: None,
                script: TextScript::Super,
            },
        ]
    );
}

#[test]
fn rich_text_from_markup_asterisk_runs_scale_linearly() {
    use std::time::Instant;

    use chem_model::RichText;

    let payload = "****x".repeat(40_000); // 200 KB of 4-asterisk runs
    let t0 = Instant::now();
    let rt = RichText::from_markup(&payload);
    let elapsed = t0.elapsed();
    assert_eq!(rt.plain_text(), payload);
    assert!(
        elapsed.as_millis() < 500,
        "200 KB of '****x' took {:?} (expected linear time < 500 ms; quadratic O(N^2) exceeds 10s)",
        elapsed
    );

    // Verify exact parity for 4-asterisk prefix followed by a 3-asterisk closer (`****x***`).
    let mixed = RichText::from_markup("****x***");
    assert_eq!(mixed.plain_text(), "*x");
    assert_eq!(mixed.runs.len(), 2);
    assert_eq!(mixed.runs[0].text, "*");
    assert!(!mixed.runs[0].bold && !mixed.runs[0].italic);
    assert_eq!(mixed.runs[1].text, "x");
    assert!(mixed.runs[1].bold && mixed.runs[1].italic);
}

#[test]
fn scene_validate_enforces_bounding_span_and_label_length_caps() {
    use chem_model::{
        AtomBadge, ChemStamp, ChemStampKind, MAX_LABEL_BYTES, MAX_SCENE_SPAN_PT, Point2D,
        RichText, SceneError, StampId, TextAlign, TextBox, TextBoxId,
    };

    // Poster-sized scene within MAX_SCENE_SPAN_PT passes.
    let mut poster = SceneGraph::default();
    poster.atoms.push(SceneAtom::new(AtomId(1), "C", -12_000.0, 0.0));
    poster.atoms.push(SceneAtom::new(AtomId(2), "O", 12_000.0, 0.0));
    assert!(poster.validate().is_ok());

    // Overall bounding span > MAX_SCENE_SPAN_PT is rejected even when each coord <= MAX_COORD_PT.
    let mut too_wide = SceneGraph::default();
    too_wide.atoms.push(SceneAtom::new(AtomId(1), "C", -15_000.0, 0.0));
    too_wide.atoms.push(SceneAtom::new(AtomId(2), "O", 15_000.0, 0.0));
    assert_eq!(
        too_wide.validate(),
        Err(SceneError::SceneSpanExceeded {
            max_pt: MAX_SCENE_SPAN_PT as u32
        })
    );

    // Individual text/label/badge/stamp strings > MAX_LABEL_BYTES are rejected.
    let oversized = "x".repeat(MAX_LABEL_BYTES + 1);
    let at_limit = "x".repeat(MAX_LABEL_BYTES);

    let mut bad_atom = SceneGraph::default();
    let mut a = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
    a.label_override = Some(oversized.clone());
    bad_atom.atoms.push(a);
    assert!(matches!(
        bad_atom.validate(),
        Err(SceneError::LabelTooLong {
            field: "atom.label_override",
            ..
        })
    ));

    let mut bad_badge = SceneGraph::default();
    let mut ab = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
    ab.badge = Some(AtomBadge {
        radius_pt: 5.0,
        fill_hex: "#0f766e".to_owned(),
        stroke_hex: None,
        label: Some(oversized.clone()),
        label_color_hex: None,
    });
    bad_badge.atoms.push(ab);
    assert!(matches!(
        bad_badge.validate(),
        Err(SceneError::LabelTooLong {
            field: "atom.badge.label",
            ..
        })
    ));

    let mut bad_stamp = SceneGraph::default();
    bad_stamp.stamps.push(ChemStamp {
        id: StampId(1),
        kind: ChemStampKind::LightbulbHv,
        pos: Point2D::new(0.0, 0.0),
        scale: 1.0,
        color: None,
        fill_hex: None,
        label: Some(oversized.clone()),
    });
    assert!(matches!(
        bad_stamp.validate(),
        Err(SceneError::LabelTooLong {
            field: "stamp.label",
            ..
        })
    ));

    let mut bad_tb = SceneGraph::default();
    bad_tb.text_boxes.push(TextBox {
        id: TextBoxId(1),
        pos: Point2D::new(0.0, 0.0),
        content: RichText::plain(oversized),
        font_size_pt: 10.0,
        align: TextAlign::Left,
        bg_fill_hex: None,
        padding_pt: 0.0,
    });
    assert!(matches!(
        bad_tb.validate(),
        Err(SceneError::LabelTooLong {
            field: "text_box.content",
            ..
        })
    ));

    // Exact MAX_LABEL_BYTES boundary is accepted.
    let mut ok_tb = SceneGraph::default();
    ok_tb.text_boxes.push(TextBox {
        id: TextBoxId(1),
        pos: Point2D::new(0.0, 0.0),
        content: RichText::plain(at_limit),
        font_size_pt: 10.0,
        align: TextAlign::Left,
        bg_fill_hex: None,
        padding_pt: 0.0,
    });
    assert!(ok_tb.validate().is_ok());
}

#[test]
fn p0_2_arc_bracket_angle_bounds_and_p1_4_duplicate_bond_pairs() {
    use chem_model::{Point2D, SceneError, SchemeShape, SchemeShapeKind, ShapeId};

    let make_arc = |start_deg: f64, end_deg: f64| -> SceneGraph {
        let mut g = SceneGraph::default();
        g.shapes.push(SchemeShape {
            id: ShapeId(1),
            kind: SchemeShapeKind::ArcBracket {
                center: Point2D::new(0.0, 0.0),
                radius_pt: 12.0,
                start_deg,
                end_deg,
                stroke_hex: "#000000".to_owned(),
                stroke_width_pt: 0.8,
            },
        });
        g
    };

    assert!(make_arc(-180.0, 180.0).validate().is_ok());
    assert!(make_arc(3600.0, 3240.0).validate().is_ok());
    assert_eq!(
        make_arc(0.0, 361.0).validate(),
        Err(SceneError::InvalidShapeGeometry(ShapeId(1)))
    );
    assert_eq!(
        make_arc(3601.0, 3610.0).validate(),
        Err(SceneError::InvalidShapeGeometry(ShapeId(1)))
    );
    assert_eq!(
        make_arc(-3601.0, -3500.0).validate(),
        Err(SceneError::InvalidShapeGeometry(ShapeId(1)))
    );
    assert_eq!(
        make_arc(0.0, 1e12).validate(),
        Err(SceneError::InvalidShapeGeometry(ShapeId(1)))
    );

    // P1-4: duplicate unordered atom-pair bond rejected by SceneGraph::validate.
    let mut dup = ethanol();
    dup.bonds.push(SceneBond::new(
        BondId(99),
        AtomId(2),
        AtomId(1),
        BondOrder::Double,
    ));
    assert_eq!(
        dup.validate(),
        Err(SceneError::DuplicateBondPair {
            bond: BondId(99),
            a: AtomId(1),
            b: AtomId(2),
        })
    );
}

#[test]
fn p1_3_p2_3_dsp_recipe_fields_float_validation_and_package_hardening() {
    use chem_model::{
        ApodizationFunction, AssignmentLink, AssignmentProvenance, ChemTargetId, DspRecipe,
        MultipletRecord, RawDataPolicy, SolventReference, SpectralTargetId, SpectrumMeta,
        SpectrumRecord,
    };

    // 1. DspRecipe defaults + legacy JSON compatibility + round-trip.
    let def = DspRecipe::default();
    assert!(def.auto_reference);
    assert_eq!(def.pivot_frac, None);
    let legacy: DspRecipe = serde_json::from_str("{}").expect("legacy DspRecipe JSON");
    assert!(legacy.auto_reference);
    assert_eq!(legacy.pivot_frac, None);

    let dir = scratch("p1_3_pkg");
    let mut study = study_with(ethanol());
    study.manifest.raw_data_policy = RawDataPolicy::AlwaysEmbed;
    let mut spec = SpectrumRecord {
        meta: SpectrumMeta {
            id: "spec_1h".to_owned(),
            nucleus: "1H".to_owned(),
            spectrometer_mhz: 500.0,
            solvent: Some("CDCl3".to_owned()),
            pulse_program: None,
            vendor: "bruker".to_owned(),
            raw_ref: None,
            raw_sha256: String::new(),
            folder_name: None,
            title: None,
            raw_blob_key: None,
        },
        recipe: DspRecipe {
            auto_reference: false,
            pivot_frac: Some(0.37),
            ..DspRecipe::default()
        },
        multiplets: vec![MultipletRecord {
            fit: None,
            id: uuid::Uuid::now_v7(),
            k_start: 10,
            k_end: 20,
            ppm_center: 7.26,
            ppm_high: 7.30,
            ppm_low: 7.22,
            raw_area: 100.0,
            n_h: Some(1.0),
            lines_hz: vec![3630.0],
            multiplicity: "s".to_owned(),
            j_hz: vec![],
            label: None,
        }],
        manual_peaks: Vec::new(),
        raw_files: std::collections::BTreeMap::new(),
    };
    study
        .compounds
        .get_mut("cpd-1")
        .unwrap()
        .spectra
        .insert("spec_1h".to_owned(), spec.clone());
    study
        .compounds
        .get_mut("cpd-1")
        .unwrap()
        .assignments
        .push(AssignmentLink {
            id: uuid::Uuid::now_v7(),
            compound_id: "cpd-1".to_owned(),
            targets: vec![ChemTargetId::HeavyAtom { atom_id: AtomId(1) }],
            spectrum_id: "spec_1h".to_owned(),
            spectral_target: SpectralTargetId::Peak {
                peak_id: "p1".to_owned(),
            },
            provenance: AssignmentProvenance::Manual,
            confidence: 0.95,
            interchangeable_group: None,
        });

    let ok_path = dir.join("ok.chemz");
    save_chemz(&study, &ok_path).expect("valid study saves");
    let reloaded = load_chemz(&ok_path).expect("valid study reloads");
    let r = &reloaded.compounds["cpd-1"].spectra["spec_1h"].recipe;
    assert!(!r.auto_reference);
    assert_eq!(r.pivot_frac, Some(0.37));

    // 2. Non-finite floats in DspRecipe, MultipletRecord, SpectrumMeta, CompoundMetadata, AssignmentLink.
    let assert_validation_err = |mutated: Study, tag: &str| {
        let res = save_chemz(&mutated, &dir.join(format!("bad-{tag}.chemz")));
        assert!(
            matches!(res, Err(PackageError::Validation(_))),
            "{tag}: expected PackageError::Validation, got {res:?}"
        );
    };

    let mut s = study.clone();
    s.compounds.get_mut("cpd-1").unwrap().meta.molecular_weight = Some(f64::NAN);
    assert_validation_err(s, "mw-nan");

    let mut s = study.clone();
    s.compounds.get_mut("cpd-1").unwrap().meta.exact_mass = Some(f64::INFINITY);
    assert_validation_err(s, "mass-inf");

    let mut s = study.clone();
    s.compounds.get_mut("cpd-1").unwrap().assignments[0].confidence = f32::NAN;
    assert_validation_err(s, "assign-conf-nan");

    let mut s = study.clone();
    s.compounds
        .get_mut("cpd-1")
        .unwrap()
        .spectra
        .get_mut("spec_1h")
        .unwrap()
        .meta
        .spectrometer_mhz = f64::INFINITY;
    assert_validation_err(s, "mhz-inf");

    let mut s = study.clone();
    s.compounds
        .get_mut("cpd-1")
        .unwrap()
        .spectra
        .get_mut("spec_1h")
        .unwrap()
        .recipe
        .pivot_frac = Some(f64::NAN);
    assert_validation_err(s, "pivot-frac-nan");

    let mut s = study.clone();
    s.compounds
        .get_mut("cpd-1")
        .unwrap()
        .spectra
        .get_mut("spec_1h")
        .unwrap()
        .recipe
        .apodization = ApodizationFunction::Gaussian {
        lb_hz: 0.3,
        gb: f64::NEG_INFINITY,
    };
    assert_validation_err(s, "apod-inf");

    let mut s = study.clone();
    s.compounds
        .get_mut("cpd-1")
        .unwrap()
        .spectra
        .get_mut("spec_1h")
        .unwrap()
        .recipe
        .solvent_ref = Some(SolventReference {
        solvent: "CDCl3".to_owned(),
        target_ppm: 7.26,
        detected_ppm: Some(f64::NAN),
        delta_ppm: 0.0,
        locked: false,
    });
    assert_validation_err(s, "solv-ref-nan");

    let mut s = study.clone();
    s.compounds
        .get_mut("cpd-1")
        .unwrap()
        .spectra
        .get_mut("spec_1h")
        .unwrap()
        .multiplets[0]
        .j_hz = vec![7.2, f64::NAN];
    assert_validation_err(s, "multiplet-j-nan");

    // 3. Hardened archive path checks (`\0`, control chars, `:`).
    for bad_rel in ["a\0b", "bad\x01name", "C:drive", "stream:alt"] {
        let mut s = study.clone();
        s.compounds
            .get_mut("cpd-1")
            .unwrap()
            .spectra
            .get_mut("spec_1h")
            .unwrap()
            .raw_files
            .insert(bad_rel.to_owned(), b"123".to_vec());
        assert!(
            matches!(
                save_chemz(&s, &dir.join("badpath.chemz")),
                Err(PackageError::UnsafeArchiveEntry(_))
            ),
            "unsafe raw path {bad_rel:?} must be rejected"
        );
    }

    // 4. File/directory prefix collision (`"a"` and `"a/b"`, even with `"a-mid"` between them).
    spec.raw_files.insert("a".to_owned(), b"file".to_vec());
    spec.raw_files.insert("a-mid".to_owned(), b"mid".to_vec());
    spec.raw_files.insert("a/b".to_owned(), b"nested".to_vec());
    let mut s_coll = study.clone();
    s_coll
        .compounds
        .get_mut("cpd-1")
        .unwrap()
        .spectra
        .insert("spec_1h".to_owned(), spec);
    assert_validation_err(s_coll, "prefix-collision");

    // 5. reconstruct_study enforces meta.id == cid, spec_meta.id == sid, and preview_svg contains `<svg`.
    let files = entries(&ok_path);
    let p_mismatch = dir.join("mismatch.chemz");
    write_zip(
        &p_mismatch,
        &with_replaced(&files, "compounds/cpd-1/compound.json", |s| {
            s.replace("\"id\": \"cpd-1\"", "\"id\": \"other\"")
        }),
    );
    assert!(matches!(
        load_chemz(&p_mismatch),
        Err(PackageError::Validation(_))
    ));

    write_zip(
        &p_mismatch,
        &with_replaced(&files, "compounds/cpd-1/spectra/spec_1h/meta.json", |s| {
            s.replace("\"id\": \"spec_1h\"", "\"id\": \"other_spec\"")
        }),
    );
    assert!(matches!(
        load_chemz(&p_mismatch),
        Err(PackageError::Validation(_))
    ));

    write_zip(
        &p_mismatch,
        &with_replaced(&files, "preview.svg", |_| "<html>not svg</html>".to_owned()),
    );
    assert!(matches!(
        load_chemz(&p_mismatch),
        Err(PackageError::InvalidPreviewSvg)
    ));

    // 6. load_chem_dir rejects unsafe control/colon paths and enforces directory file limits.
    let dir_pkg = dir.join("ok.chem");
    save_chem_dir(&study, &dir_pkg).expect("save dir");
    assert!(load_chem_dir(&dir_pkg).is_ok());
    std::fs::write(dir_pkg.join("preview.svg"), "plain text").unwrap();
    assert!(matches!(
        load_chem_dir(&dir_pkg),
        Err(PackageError::InvalidPreviewSvg)
    ));
}

#[test]
fn load_chemz_rejects_duplicate_entries_and_excessive_archive_len() {
    let dir = scratch("dup_and_len");
    let (ok_path, mut files) = valid_chemz(&dir);

    // 1. Craft a ZIP with two identical entry names by rewriting raw equal-length bytes
    //    (ZipWriter refuses to emit duplicates directly).
    files.push(("exports/dup_a.txt".to_owned(), b"one".to_vec()));
    files.push(("exports/dup_b.txt".to_owned(), b"two".to_vec()));
    let dup_zip = dir.join("dup.chemz");
    write_zip(&dup_zip, &files);
    let mut raw = std::fs::read(&dup_zip).unwrap();
    let needle = b"exports/dup_b.txt";
    let replacement = b"exports/dup_a.txt";
    let mut replaced = 0usize;
    let mut i = 0;
    while i + needle.len() <= raw.len() {
        if &raw[i..i + needle.len()] == needle {
            raw[i..i + needle.len()].copy_from_slice(replacement);
            replaced += 1;
            i += needle.len();
        } else {
            i += 1;
        }
    }
    assert_eq!(replaced, 2, "expected local + central directory header matches");
    // Note: CRC32 in ZIP covers file contents, not filenames, so rewriting equal-length names
    // produces a structurally valid malicious ZIP carrying duplicate entry names.
    std::fs::write(&dup_zip, &raw).unwrap();
    assert!(
        matches!(
            load_chemz(&dup_zip),
            Err(PackageError::Validation(_)) | Err(PackageError::Zip { .. })
        ),
        "expected duplicate entry rejection"
    );

    // 2. Archive with > MAX_PACKAGE_ENTRIES (10_000) entries rejected before iterating.
    let (_base, base_files) = valid_chemz(&dir);
    let mut many_entries = base_files;
    for i in 0..10_001 {
        many_entries.push((format!("exports/f_{i}.txt"), Vec::new()));
    }
    let many_zip = dir.join("many.chemz");
    write_zip(&many_zip, &many_entries);
    assert!(
        matches!(load_chemz(&many_zip), Err(PackageError::Validation(msg)) if msg.contains("entry limit")),
        "expected entry limit error before iteration"
    );

    let _ = ok_path;
}

#[cfg(unix)]
#[test]
fn save_chemz_and_save_chem_dir_refuse_symlinks() {
    use std::os::unix::fs::symlink;

    let dir = scratch("symlink_guard");
    let study = study_with(ethanol());
    let real_target_dir = dir.join("real_target");
    std::fs::create_dir_all(&real_target_dir).unwrap();

    // Parent symlink attack
    let link_parent = dir.join("link_parent");
    symlink(&real_target_dir, &link_parent).unwrap();
    assert!(matches!(
        save_chemz(&study, &link_parent.join("out.chemz")),
        Err(PackageError::UnsafeArchiveEntry(_))
    ));
    assert!(matches!(
        save_chem_dir(&study, &link_parent.join("out.chem")),
        Err(PackageError::UnsafeArchiveEntry(_))
    ));

    // Leaf symlink attack (dangling and existing)
    let real_file = real_target_dir.join("secret.txt");
    std::fs::write(&real_file, "keep me").unwrap();
    let leaf_zip_link = dir.join("leaf.chemz");
    symlink(&real_file, &leaf_zip_link).unwrap();
    assert!(matches!(
        save_chemz(&study, &leaf_zip_link),
        Err(PackageError::UnsafeArchiveEntry(_))
    ));
    assert_eq!(std::fs::read_to_string(&real_file).unwrap(), "keep me");

    let leaf_dir_link = dir.join("leaf.chem");
    symlink(&real_target_dir, &leaf_dir_link).unwrap();
    assert!(matches!(
        save_chem_dir(&study, &leaf_dir_link),
        Err(PackageError::UnsafeArchiveEntry(_))
    ));

    // RED-17 P1-2: `nonexistent/../escape_link/out.chemz` traversal bypass must be rejected
    // BEFORE creating `nonexistent` or following `escape_link`.
    let outside_dir = dir.join("outside_escape");
    std::fs::create_dir_all(&outside_dir).unwrap();
    let escape_link = dir.join("escape_link");
    symlink(&outside_dir, &escape_link).unwrap();
    let traversal_zip = dir
        .join("nonexistent")
        .join("..")
        .join("escape_link")
        .join("out.chemz");
    let traversal_dir = dir
        .join("nonexistent")
        .join("..")
        .join("escape_link")
        .join("out.chem");
    assert!(matches!(
        save_chemz(&study, &traversal_zip),
        Err(PackageError::UnsafeArchiveEntry(_))
    ));
    assert!(matches!(
        save_chem_dir(&study, &traversal_dir),
        Err(PackageError::UnsafeArchiveEntry(_))
    ));
    assert!(
        !dir.join("nonexistent").exists(),
        "must not create intermediate nonexistent directory"
    );
    assert!(
        !outside_dir.join("out.chemz").exists() && !outside_dir.join("out.chem").exists(),
        "must not write through symlink escape"
    );

    // Leaf root-owned system symlink (e.g. `/tmp` on macOS) must also be rejected as the leaf
    // target, while saving inside `/tmp/<subdir>` remains allowed.
    let tmp_path = std::path::Path::new("/tmp");
    if std::fs::symlink_metadata(tmp_path)
        .is_ok_and(|m| m.file_type().is_symlink())
    {
        assert!(matches!(
            save_chemz(&study, tmp_path),
            Err(PackageError::UnsafeArchiveEntry(_))
        ));
        assert!(matches!(
            save_chem_dir(&study, tmp_path),
            Err(PackageError::UnsafeArchiveEntry(_))
        ));
    }
}

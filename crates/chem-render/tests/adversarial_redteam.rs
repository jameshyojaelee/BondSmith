//! Adversarial red-team regression tests for `chem-layout` + `chem-render`.
//!
//! Degenerate scenes (empty, single atom, coincident atoms, collinear/strained double bonds,
//! bridged polycycles, huge macrocycles, XML-hostile labels) must compile and render without
//! panics, without non-finite coordinates leaking into `BSDS`/SVG/PDF, and with a
//! `preview.svg` strictly below 30 KB. Malformed `BSDS` buffers must decode to `Err`.

use std::path::PathBuf;

use chem_layout::{
    DisplayScene, FontRegistry, LayoutOptions, compile_scene, decode_bsds_binary,
    encode_bsds_binary, scene_from_molecule_2d,
};
use chem_model::{
    AtomId, BondId, BondOrder, BondStereo, JournalStyle, MAX_PREVIEW_SVG_BYTES, SceneAtom,
    SceneBond, SceneGraph, SuperatomGroup, SuperatomId, SuperatomSubgraph, load_styles_dir,
};
use chem_render::{extract_scene_from_svg, render_bundle, render_preview_svg};

fn style() -> JournalStyle {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    load_styles_dir(&root.join("styles")).expect("load styles")["acs_journal_14_4pt"].clone()
}

fn rd() -> Option<&'static chem_rdkit_bridge::RdkitBridge> {
    match chem_rdkit_bridge::bridge() {
        Ok(b) => Some(b),
        Err(e) => {
            assert!(
                std::env::var("BONDSMITH_REQUIRE_RDKIT").as_deref() != Ok("1"),
                "BONDSMITH_REQUIRE_RDKIT=1 but libchem_rdkit is unavailable: {e}"
            );
            eprintln!("SKIPPED RDKit molecules: {e}");
            None
        }
    }
}

fn assert_display_finite(tag: &str, d: &DisplayScene) {
    let b = d.bounds;
    assert!(
        [b.min_x, b.min_y, b.max_x, b.max_y]
            .iter()
            .all(|v| v.is_finite()),
        "{tag}: non-finite bounds {b:?}"
    );
    for l in &d.lines {
        assert!(
            [l.x1, l.y1, l.x2, l.y2, l.width_pt]
                .iter()
                .all(|v| v.is_finite()),
            "{tag}: non-finite line {l:?}"
        );
    }
    for p in &d.polygons {
        assert!(
            p.points.iter().flatten().all(|v| v.is_finite()),
            "{tag}: non-finite polygon"
        );
    }
    for g in &d.glyph_runs {
        assert!(
            [g.x, g.y, g.font_size_pt, g.ink_width_pt]
                .iter()
                .all(|v| v.is_finite()),
            "{tag}: glyph {g:?}"
        );
    }
    for h in &d.hit_entries {
        assert!(
            [
                h.min_x, h.min_y, h.max_x, h.max_y, h.anchor_x, h.anchor_y, h.aux_x, h.aux_y
            ]
            .iter()
            .all(|v| v.is_finite()),
            "{tag}: non-finite hit {h:?}"
        );
    }
}

/// Compiles, renders every output format and the preview, and round-trips BSDS.
fn exercise(tag: &str, scene: &SceneGraph) {
    let st = style();
    let mut fonts = FontRegistry::new();
    let d = compile_scene(scene, &st, &mut fonts, LayoutOptions::default())
        .unwrap_or_else(|e| panic!("{tag}: compile failed: {e}"));
    assert_display_finite(tag, &d);

    let bsds = encode_bsds_binary(&d);
    let dec =
        decode_bsds_binary(&bsds).unwrap_or_else(|e| panic!("{tag}: BSDS round-trip failed: {e}"));
    assert_eq!(dec.lines.len(), d.lines.len(), "{tag}");
    assert_eq!(dec.glyph_runs.len(), d.glyph_runs.len(), "{tag}");

    let bundle = render_bundle(scene, &st, &mut fonts)
        .unwrap_or_else(|e| panic!("{tag}: render failed: {e}"));
    let svg = String::from_utf8(bundle.svg).expect("svg utf8");
    assert!(
        !svg.contains("NaN") && !svg.contains("inf"),
        "{tag}: non-finite number in SVG"
    );
    assert!(bundle.pdf_1_4.starts_with(b"%PDF-1.4"), "{tag}");
    let round = extract_scene_from_svg(&svg)
        .expect("svg metadata")
        .expect("scene embedded");
    assert_eq!(
        &round, scene,
        "{tag}: SVG metadata round-trip changed the scene"
    );

    let preview = render_preview_svg(scene, &st, &mut fonts).expect("preview");
    assert!(
        preview.len() < MAX_PREVIEW_SVG_BYTES,
        "{tag}: preview {} B",
        preview.len()
    );
    assert!(preview.contains("<svg"), "{tag}");
}

fn atom(id: u64, el: &str, x: f64, y: f64) -> SceneAtom {
    SceneAtom::new(AtomId(id), el, x, y)
}

fn bond(id: u64, a: u64, b: u64, order: BondOrder) -> SceneBond {
    SceneBond::new(BondId(id), AtomId(a), AtomId(b), order)
}

#[test]
fn empty_single_and_two_atom_scenes() {
    exercise("empty", &SceneGraph::default());

    let mut one = SceneGraph::default();
    one.atoms.push(atom(1, "C", 0.0, 0.0));
    exercise("single C", &one);

    let mut one_n = SceneGraph::default();
    one_n.atoms.push(atom(1, "N", 5.0, -3.0));
    exercise("single N", &one_n);

    let mut two = SceneGraph::default();
    two.atoms.push(atom(1, "C", 0.0, 0.0));
    two.atoms.push(atom(2, "O", 14.4, 0.0));
    two.bonds.push(bond(1, 1, 2, BondOrder::Double));
    exercise("C=O", &two);
}

/// Zero-length bonds (coincident atoms) for every bond order/stereo must not divide by zero.
#[test]
fn coincident_atom_bonds_produce_no_nan() {
    let orders = [
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Triple,
        BondOrder::Quadruple,
        BondOrder::Aromatic,
    ];
    let stereos = [
        BondStereo::None,
        BondStereo::SolidWedge,
        BondStereo::HashedWedge,
        BondStereo::Bold,
        BondStereo::Dashed,
        BondStereo::Wavy,
        BondStereo::FrontUndercut,
    ];
    for (i, order) in orders.iter().enumerate() {
        for (j, stereo) in stereos.iter().enumerate() {
            let mut g = SceneGraph::default();
            g.atoms.push(atom(1, "C", 3.0, 3.0));
            g.atoms.push(atom(2, "C", 3.0, 3.0));
            g.atoms.push(atom(3, "O", 3.0 + 1e-9, 3.0));
            g.atoms.push(atom(4, "N", 17.4, 3.0));
            let mut b = bond(1, 1, 2, *order);
            b.stereo = *stereo;
            g.bonds.push(b);
            let mut b2 = bond(2, 2, 3, *order);
            b2.stereo = *stereo;
            g.bonds.push(b2);
            g.bonds.push(bond(3, 3, 4, *order));
            exercise(&format!("coincident order#{i} stereo#{j}"), &g);
        }
    }
}

#[test]
fn collinear_cumulated_double_bonds_and_extreme_coordinates() {
    // Allene C=C=C, all collinear.
    let mut g = SceneGraph::default();
    for i in 0..3 {
        g.atoms.push(atom(i + 1, "C", i as f64 * 14.4, 0.0));
    }
    g.bonds.push(bond(1, 1, 2, BondOrder::Double));
    g.bonds.push(bond(2, 2, 3, BondOrder::Double));
    exercise("allene", &g);

    // Large but finite coordinates far from the origin.
    let mut far = SceneGraph::default();
    far.atoms.push(atom(1, "C", 1.0e7, -1.0e7));
    far.atoms.push(atom(2, "Cl", 1.0e7 + 14.4, -1.0e7));
    far.bonds.push(bond(1, 1, 2, BondOrder::Single));
    exercise("far-from-origin", &far);
}

#[test]
fn xml_hostile_labels_and_superatoms_are_escaped() {
    let mut g = SceneGraph::default();
    let mut a = atom(1, "C", 0.0, 0.0);
    a.label_override = Some("<&\"'>".to_owned());
    g.atoms.push(a);
    let mut b = atom(2, "N", 14.4, 0.0);
    b.cip = Some("R<script>".to_owned());
    b.atom_number = Some("1&2".to_owned());
    g.atoms.push(b);
    g.bonds.push(bond(1, 1, 2, BondOrder::Single));
    g.superatoms.push(SuperatomGroup {
        id: SuperatomId(1),
        attachment_atom: AtomId(2),
        display_formula: "C<F>3&\"x\"".to_owned(),
        collapsed: true,
        auto_rtl: true,
        internal_subgraph: SuperatomSubgraph {
            atoms: vec![atom(100, "C", 0.0, 0.0)],
            bonds: vec![],
            internal_attachment_atom: AtomId(100),
        },
    });
    exercise("xml-hostile", &g);

    let st = style();
    let mut fonts = FontRegistry::new();
    let bundle = render_bundle(&g, &st, &mut fonts).unwrap();
    let svg = String::from_utf8(bundle.svg).unwrap();
    assert!(!svg.contains("<script>"), "raw <script> leaked into SVG");
    assert!(!svg.contains("<&"), "unescaped label leaked into SVG");
}

#[test]
fn rdkit_strained_bridged_and_giant_molecules() {
    let Some(rd) = rd() else { return };
    let st = style();
    let cases: &[(&str, &str)] = &[
        ("cyclopropene", "C1=CC1"),
        ("cyclobutene", "C1=CCC1"),
        ("cyclobutadiene", "C1=CC=C1"),
        ("norbornane", "C1CC2CCC1C2"),
        ("norbornadiene", "C1=CC2C=CC1C2"),
        ("adamantane", "C1C2CC3CC1CC(C2)C3"),
        ("cubane", "C12C3C4C1C5C2C3C45"),
        ("salt", "[Na+].[Cl-]"),
        ("multi-fragment", "CC(=O)[O-].[NH4+].O.O"),
        ("single Fe", "[Fe+2]"),
        ("radical", "[CH3]"),
        (
            "paclitaxel",
            "CC1=C2[C@@]([C@]([C@H]([C@@H]3[C@]4([C@H](OC4)C[C@@H]([C@]3(C(=O)[C@@H]2OC(=O)C)C)O)OC(=O)C)OC(=O)c5ccccc5)(C[C@@H]1OC(=O)[C@H](O)[C@@H](NC(=O)c6ccccc6)c7ccccc7)O)(C)C",
        ),
    ];
    let mut owned: Vec<(String, String)> = cases
        .iter()
        .map(|(a, b)| ((*a).to_owned(), (*b).to_owned()))
        .collect();
    owned.push(("C50 chain".to_owned(), "C".repeat(50)));
    owned.push((
        "C60 macrocycle".to_owned(),
        format!("C1{}C1", "C".repeat(58)),
    ));
    owned.push((
        "C120 macrocycle".to_owned(),
        format!("C1{}C1", "C".repeat(118)),
    ));
    owned.push((
        "polyglycine-40".to_owned(),
        format!("N{}O", "CC(=O)N".repeat(40)),
    ));
    for (name, smi) in &owned {
        // Watchdog: a non-terminating native layout must fail the test, not hang CI.
        let (tx, rx) = std::sync::mpsc::channel();
        let smi_owned = smi.clone();
        std::thread::spawn(move || {
            let _ = tx.send(rd.from_smiles(&smi_owned));
        });
        let mol = rx
            .recv_timeout(std::time::Duration::from_secs(20))
            .unwrap_or_else(|_| panic!("{name}: from_smiles hung > 20 s"))
            .unwrap_or_else(|e| panic!("{name}: {e}"));
        let scene = scene_from_molecule_2d(&mol, &st);
        exercise(name, &scene);
    }
}

#[test]
fn malformed_bsds_buffers_return_err_never_panic() {
    // Valid baseline.
    let st = style();
    let mut fonts = FontRegistry::new();
    let mut g = SceneGraph::default();
    g.atoms.push(atom(1, "N", 0.0, 0.0));
    g.atoms.push(atom(2, "O", 14.4, 0.0));
    let mut b = bond(1, 1, 2, BondOrder::Single);
    b.stereo = BondStereo::SolidWedge;
    g.bonds.push(b);
    let d = compile_scene(&g, &st, &mut fonts, LayoutOptions::default()).unwrap();
    let good = encode_bsds_binary(&d);
    assert!(decode_bsds_binary(&good).is_ok());

    // Every truncation is an error.
    for cut in 0..good.len() {
        assert!(
            decode_bsds_binary(&good[..cut]).is_err(),
            "truncated at {cut} decoded Ok"
        );
    }
    // Single-byte corruption never panics.
    for i in 0..good.len() {
        for v in [0x00u8, 0xFF, 0x7F, 0x80] {
            let mut bad = good.clone();
            bad[i] = v;
            let _ = decode_bsds_binary(&bad);
        }
    }

    // RED-TEAM P0: a 48-byte header claiming u32::MAX records must not trigger a giant
    // pre-allocation (process abort); it must fail with `Truncated`.
    for count_field in [8usize, 12, 16, 20] {
        let mut hdr = good[..48].to_vec();
        hdr[8..28].fill(0);
        hdr[count_field..count_field + 4].copy_from_slice(&u32::MAX.to_le_bytes());
        assert!(
            decode_bsds_binary(&hdr).is_err(),
            "count field @{count_field}"
        );
    }
    // Polygon with a hostile vertex count.
    let mut poly = good[..48].to_vec();
    poly[8..28].fill(0);
    poly[12..16].copy_from_slice(&1u32.to_le_bytes());
    poly.extend_from_slice(&u32::MAX.to_le_bytes());
    poly.extend_from_slice(&0u32.to_le_bytes());
    assert!(decode_bsds_binary(&poly).is_err());
    // Hostile string table length.
    let mut st_len = good[..48].to_vec();
    st_len[8..28].fill(0);
    st_len[24..28].copy_from_slice(&u32::MAX.to_le_bytes());
    assert!(decode_bsds_binary(&st_len).is_err());
}

/// RED-TEAM P1: embedded scene metadata in pasted/opened PDF, PNG and SVG files was inflated
/// with an unbounded `read_to_end`; a few KB of zstd could expand to gigabytes. Decoding must
/// fail cleanly once the decompressed JSON exceeds the cap.
#[test]
fn zstd_metadata_bomb_is_rejected() {
    use base64::Engine as _;
    const TAG: &str =
        "<bondsmith:scene xmlns:bondsmith=\"https://bioforhumanity.org/bondsmith/scene/1\">";
    // ~80 MiB of spaces compresses to a few KB.
    let raw = vec![b' '; 80 * 1024 * 1024];
    let compressed = ruzstd::encoding::compress_to_vec(
        raw.as_slice(),
        ruzstd::encoding::CompressionLevel::Fastest,
    );
    assert!(
        compressed.len() < 4 * 1024 * 1024,
        "bomb should be small: {}",
        compressed.len()
    );
    let b64 = base64::engine::general_purpose::STANDARD.encode(&compressed);
    let svg = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\"><metadata><bondsmith:scene xmlns:bondsmith=\"https://bioforhumanity.org/bondsmith/scene/1\">{b64}</bondsmith:scene></metadata></svg>"
    );
    match extract_scene_from_svg(&svg) {
        Err(chem_render::RenderError::MetadataDecode(msg)) => {
            assert!(msg.contains("limit"), "{msg}")
        }
        other => panic!("expected decompression-limit error, got {other:?}"),
    }
    // Garbage / truncated metadata payloads never panic.
    for payload in ["", "!!!!", "KLUv/QBY", "KLUv/QBYAAA=", "e30="] {
        let s = format!("<svg><metadata>{TAG}{payload}</bondsmith:scene></metadata></svg>");
        let _ = extract_scene_from_svg(&s);
    }
    assert!(extract_scene_from_svg(&format!("<svg><metadata>{TAG}abc")).is_err());
}

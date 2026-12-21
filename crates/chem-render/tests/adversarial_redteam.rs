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

    // Large but finite coordinates right up to the MAX_COORD_PT boundary.
    let mut far = SceneGraph::default();
    far.atoms
        .push(atom(1, "C", chem_model::MAX_COORD_PT - 14.4, -chem_model::MAX_COORD_PT));
    far.atoms
        .push(atom(2, "Cl", chem_model::MAX_COORD_PT, -chem_model::MAX_COORD_PT));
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

    // A 48-byte header claiming u32::MAX records must not trigger a giant pre-allocation
    // (process abort); it must fail cleanly with `Truncated`.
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

/// Embedded scene metadata in pasted/opened PDF, PNG and SVG files must enforce a
/// decompression size limit so a tiny zstd bomb cannot expand to gigabytes.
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

#[test]
fn editable_svg_strips_xml_illegal_control_chars_and_emits_semantic_layers() {
    use chem_model::{
        Point2D, RichText, SchemeShape, SchemeShapeKind, ShapeId, TextAlign, TextBox, TextBoxId,
    };
    use chem_render::{SvgOptions, render_svg};

    let mut g = SceneGraph::default();
    g.atoms.push(atom(1, "C", 0.0, 0.0));
    g.atoms.push(atom(2, "O", 14.4, 0.0));
    let mut wb = bond(1, 1, 2, BondOrder::Single);
    wb.stereo = BondStereo::SolidWedge;
    g.bonds.push(wb);
    let mut a3 = atom(3, "C", 28.8, 0.0);
    a3.label_override = Some("bad\u{0001}ctrl\u{0008}\u{000B}\u{000C}\u{001F}ok".to_owned());
    g.atoms.push(a3);
    g.bonds.push(bond(2, 2, 3, BondOrder::Single));
    g.shapes.push(SchemeShape {
        id: ShapeId(1),
        kind: SchemeShapeKind::CalloutBox {
            min: Point2D::new(-10.0, -10.0),
            max: Point2D::new(40.0, 20.0),
            stroke_hex: "#2563eb".to_owned(),
            fill_hex: Some("#eff6ff".to_owned()),
            stroke_width_pt: 0.75,
            corner_radius_pt: 3.0,
            top_badge: None,
        },
    });
    g.text_boxes.push(TextBox {
        id: TextBoxId(1),
        pos: Point2D::new(10.0, 12.0),
        content: RichText::plain("lbl\u{0002}clean\u{0007}"),
        font_size_pt: 8.0,
        align: TextAlign::Left,
        bg_fill_hex: None,
        padding_pt: 0.0,
    });

    let st = style();
    let mut fonts = FontRegistry::new();
    let d = compile_scene(&g, &st, &mut fonts, LayoutOptions::default()).unwrap();

    // Editable <text> SVG must strip XML 1.0 illegal control characters and include semantic IDs.
    let svg = render_svg(
        &d,
        &g,
        &SvgOptions {
            outline_glyphs: false,
            embed_scene_metadata: true,
            background_white: false,
        },
    )
    .expect("render editable svg");

    assert!(
        !svg.chars()
            .any(|c| matches!(c as u32, 0x00..=0x08 | 0x0B | 0x0C | 0x0E..=0x1F)),
        "XML 1.0 illegal control character leaked into SVG"
    );
    assert!(svg.contains("badctrlok"));
    assert!(svg.contains("lblclean"));
    for id in [
        "id=\"shape_1\"",
        "id=\"mol_1\"",
        "id=\"text_1\"",
        "stroke-linejoin=\"round\"",
    ] {
        assert!(svg.contains(id), "missing {id} in SVG:\n{svg}");
    }
    // Metadata round-trip remains lossless (serde_json escapes control chars as \u0001).
    let recovered = extract_scene_from_svg(&svg).unwrap().unwrap();
    assert_eq!(recovered, g);
}

#[test]
fn render_svg_and_pdf_defensively_guard_non_finite_bounds_and_invalid_line_widths() {
    use chem_layout::{DisplayLine, LineCap, RectF};
    use chem_render::{SvgOptions, render_pdf_1_4, render_svg};

    let empty_scene = SceneGraph::default();
    let bad_bounds = DisplayScene {
        flags: 0,
        bounds: RectF::new(0.0, 0.0, f32::INFINITY, 20.0),
        backdrop_polygons: Vec::new(),
        backdrop_lines: Vec::new(),
        lines: Vec::new(),
        polygons: Vec::new(),
        glyph_runs: Vec::new(),
        glyph_outlines: Vec::new(),
        hit_entries: Vec::new(),
        label_boxes: Vec::new(),
        semantic_groups: Vec::new(),
        vector_paths: Vec::new(),
    };
    assert!(render_svg(&bad_bounds, &empty_scene, &SvgOptions::default()).is_err());
    assert!(render_pdf_1_4(&bad_bounds, &empty_scene).is_err());

    let bad_lines = DisplayScene {
        flags: 0,
        bounds: RectF::new(0.0, 0.0, 40.0, 40.0),
        backdrop_polygons: Vec::new(),
        backdrop_lines: Vec::new(),
        lines: vec![
            DisplayLine {
                x1: 0.0,
                y1: 0.0,
                x2: 10.0,
                y2: 10.0,
                width_pt: -5.0,
                color_rgba: 0x0000_00FF,
                cap: LineCap::Round,
                dashed: false,
            },
            DisplayLine {
                x1: 0.0,
                y1: 0.0,
                x2: 10.0,
                y2: 10.0,
                width_pt: 0.0,
                color_rgba: 0x0000_00FF,
                cap: LineCap::Round,
                dashed: false,
            },
            DisplayLine {
                x1: 0.0,
                y1: 0.0,
                x2: 10.0,
                y2: 10.0,
                width_pt: f32::NAN,
                color_rgba: 0x0000_00FF,
                cap: LineCap::Round,
                dashed: false,
            },
        ],
        polygons: Vec::new(),
        glyph_runs: Vec::new(),
        glyph_outlines: Vec::new(),
        hit_entries: Vec::new(),
        label_boxes: Vec::new(),
        semantic_groups: Vec::new(),
        vector_paths: Vec::new(),
    };
    let svg = render_svg(&bad_lines, &empty_scene, &SvgOptions::default())
        .expect("invalid lines skipped in SVG");
    assert!(!svg.contains("<line "), "invalid lines should be skipped");
    let pdf = render_pdf_1_4(&bad_lines, &empty_scene).expect("invalid lines skipped in PDF");
    assert!(pdf.starts_with(b"%PDF-1.4"));
}

#[test]
fn png_rasterizer_enforces_pixel_budget_scales_phys_and_rejects_invalid_bounds() {
    use chem_layout::RectF;
    use chem_render::{
        DPI_600_PIXELS_PER_METER, MAX_PNG_DIMENSION, MAX_PNG_PIXELS, read_png_phys_dpi,
        render_png_600dpi,
    };

    let empty_scene = SceneGraph::default();

    // Non-finite and zero-size bounds must fail cleanly with RenderError.
    for bounds in [
        RectF::new(0.0, 0.0, 0.0, 20.0),
        RectF::new(0.0, 0.0, 20.0, 0.0),
        RectF::new(10.0, 10.0, 10.0, 10.0),
        RectF::new(0.0, 0.0, f32::NAN, 20.0),
        RectF::new(0.0, 0.0, f32::INFINITY, 20.0),
    ] {
        let ds = DisplayScene {
            flags: 0,
            bounds,
            backdrop_polygons: Vec::new(),
            backdrop_lines: Vec::new(),
            lines: Vec::new(),
            polygons: Vec::new(),
            glyph_runs: Vec::new(),
            glyph_outlines: Vec::new(),
            hit_entries: Vec::new(),
            label_boxes: Vec::new(),
            semantic_groups: Vec::new(),
            vector_paths: Vec::new(),
        };
        assert!(
            render_png_600dpi(&ds, &empty_scene).is_err(),
            "invalid bounds {bounds:?} must return Err"
        );
    }

    // Helper to read PNG IHDR (width, height).
    let png_dims = |png: &[u8]| -> (u32, u32) {
        let w = u32::from_be_bytes(png[16..20].try_into().unwrap());
        let h = u32::from_be_bytes(png[20..24].try_into().unwrap());
        (w, h)
    };

    // Normal figure (200x100 pt) stays at exact 600 DPI (pHYs = 23622).
    let normal_ds = DisplayScene {
        flags: 0,
        bounds: RectF::new(0.0, 0.0, 200.0, 100.0),
        backdrop_polygons: Vec::new(),
        backdrop_lines: Vec::new(),
        lines: Vec::new(),
        polygons: Vec::new(),
        glyph_runs: Vec::new(),
        glyph_outlines: Vec::new(),
        hit_entries: Vec::new(),
        label_boxes: Vec::new(),
        semantic_groups: Vec::new(),
        vector_paths: Vec::new(),
    };
    let normal_png = render_png_600dpi(&normal_ds, &empty_scene).expect("normal PNG");
    let (nw, nh) = png_dims(&normal_png);
    assert!(u64::from(nw) * u64::from(nh) <= MAX_PNG_PIXELS);
    assert_eq!(
        read_png_phys_dpi(&normal_png).unwrap(),
        Some((DPI_600_PIXELS_PER_METER, DPI_600_PIXELS_PER_METER, 1))
    );

    // Oversized 20,000 x 20,000 pt canvas must cap pixels <= 64 MP and write matching scaled pHYs.
    let huge_ds = DisplayScene {
        flags: 0,
        bounds: RectF::new(0.0, 0.0, 20_000.0, 20_000.0),
        backdrop_polygons: Vec::new(),
        backdrop_lines: Vec::new(),
        lines: Vec::new(),
        polygons: Vec::new(),
        glyph_runs: Vec::new(),
        glyph_outlines: Vec::new(),
        hit_entries: Vec::new(),
        label_boxes: Vec::new(),
        semantic_groups: Vec::new(),
        vector_paths: Vec::new(),
    };
    let huge_png = render_png_600dpi(&huge_ds, &empty_scene).expect("bounded huge PNG");
    let (hw, hh) = png_dims(&huge_png);
    assert!(hw <= MAX_PNG_DIMENSION && hh <= MAX_PNG_DIMENSION, "got {hw}x{hh}");
    assert!(
        u64::from(hw) * u64::from(hh) <= MAX_PNG_PIXELS,
        "{hw}x{hh} exceeds MAX_PNG_PIXELS"
    );
    let (px, py, unit) = read_png_phys_dpi(&huge_png).unwrap().expect("pHYs present");
    assert_eq!(unit, 1);
    assert_eq!(px, py);
    assert!(
        px < DPI_600_PIXELS_PER_METER && px > 0,
        "expected scaled-down effective DPI in pHYs, got {px}"
    );
    // Physical width implied by IHDR / pHYs must match 20,000 pt (~7.0556 m) within 1%.
    let phys_m = f64::from(hw) / f64::from(px);
    let want_m = (20_000.0 / 72.0) * 0.0254;
    assert!(
        (phys_m - want_m).abs() / want_m < 0.01,
        "physical width mismatch: got {phys_m:.4} m, want {want_m:.4} m"
    );
}

#[test]
fn svg_strips_xml_noncharacters_fffe_and_ffff_for_usvg_validity() {
    use chem_model::{Point2D, RichText, TextAlign, TextBox, TextBoxId};
    use chem_render::{SvgOptions, render_svg};

    let mut g = SceneGraph::default();
    let mut a = atom(1, "C", 0.0, 0.0);
    a.label_override = Some("A\u{FFFE}B\u{FFFF}C".to_owned());
    g.atoms.push(a);
    g.text_boxes.push(TextBox {
        id: TextBoxId(1),
        pos: Point2D::new(20.0, 0.0),
        content: RichText::plain("X\u{FFFE}Y\u{FFFF}Z"),
        font_size_pt: 9.0,
        align: TextAlign::Left,
        bg_fill_hex: None,
        padding_pt: 0.0,
    });

    let st = style();
    let mut fonts = FontRegistry::new();
    let d = compile_scene(&g, &st, &mut fonts, LayoutOptions::default()).unwrap();

    for outline_glyphs in [true, false] {
        let svg = render_svg(
            &d,
            &g,
            &SvgOptions {
                outline_glyphs,
                embed_scene_metadata: true,
                background_white: false,
            },
        )
        .expect("render svg");
        assert!(
            !svg.contains('\u{FFFE}') && !svg.contains('\u{FFFF}'),
            "XML non-character leaked into SVG (outline={outline_glyphs})"
        );
        // Verify strict XML 1.0 parsing succeeds via resvg::usvg.
        resvg::usvg::Tree::from_str(
            &svg,
            &resvg::usvg::Options::default(),
            &resvg::usvg::Resolvers::default(),
        )
        .unwrap_or_else(|e| panic!("usvg rejected SVG (outline={outline_glyphs}): {e}"));
    }
}

#[test]
fn p1_2_ring_fill_paints_before_atom_badge_and_radical_lobe_in_svg() {
    use chem_model::{AtomBadge, RadicalLobe, RingFill, RingFillId};
    use chem_render::{SvgOptions, render_svg};

    let mut g = SceneGraph::default();
    let mut a1 = atom(1, "C", 0.0, 0.0);
    a1.badge = Some(AtomBadge {
        radius_pt: 4.5,
        fill_hex: "#0f766e".to_owned(),
        stroke_hex: None,
        label: Some("R".to_owned()),
        label_color_hex: Some("#ffffff".to_owned()),
    });
    let mut a2 = atom(2, "C", 14.4, 0.0);
    a2.radical_electrons = 1;
    a2.radical_lobe = Some(RadicalLobe {
        angle_deg: 60.0,
        color_hex: "#c81e32".to_owned(),
        show_electron: true,
    });
    let a3 = atom(3, "C", 7.2, 12.47);
    g.atoms.extend([a1, a2, a3]);
    g.bonds.extend([
        bond(1, 1, 2, BondOrder::Single),
        bond(2, 2, 3, BondOrder::Single),
        bond(3, 3, 1, BondOrder::Single),
    ]);
    g.ring_fills.push(RingFill {
        id: RingFillId(1),
        atom_ids: vec![AtomId(1), AtomId(2), AtomId(3)],
        fill_hex: "#7c3aed".to_owned(),
        opacity: 0.25,
    });

    let st = style();
    let mut fonts = FontRegistry::new();
    let d = compile_scene(&g, &st, &mut fonts, LayoutOptions::default()).unwrap();
    let svg = render_svg(&d, &g, &SvgOptions::default()).expect("render svg");

    let mol_start = svg.find("<g id=\"mol_1\">").expect("mol_1 group");
    let mol_slice = &svg[mol_start..];
    let ring_fill_pos = mol_slice
        .find("fill=\"#7c3aed\"")
        .expect("RingFill polygon");
    let badge_pos = mol_slice.find("fill=\"#0f766e\"").expect("AtomBadge path");
    let lobe_pos = mol_slice
        .find("stroke=\"#c81e32\"")
        .expect("RadicalLobe path");
    assert!(
        ring_fill_pos < badge_pos && ring_fill_pos < lobe_pos,
        "RingFill must paint BEFORE AtomBadge and RadicalLobe inside mol_1"
    );
}

#[test]
fn p1_5_outline_free_display_scene_rejected_by_pdf_png_and_outlined_svg() {
    use chem_layout::compile_scene_interactive;
    use chem_render::{
        ExportOptions, RenderError, render_pdf_1_4, render_pdf_with_options, render_png_600dpi,
        render_png_with_options, render_svg_with_options,
    };

    let mut g = SceneGraph::default();
    g.atoms.push(atom(1, "C", 0.0, 0.0));
    g.atoms.push(atom(2, "O", 14.4, 0.0));
    g.bonds.push(bond(1, 1, 2, BondOrder::Double));

    let st = style();
    let mut fonts = FontRegistry::new();
    let interactive = compile_scene_interactive(&g, &st, &mut fonts, LayoutOptions::default())
        .expect("interactive compile");
    assert!(!interactive.glyph_runs.is_empty());
    assert!(interactive.glyph_outlines.is_empty());

    assert!(matches!(
        render_pdf_1_4(&interactive, &g),
        Err(RenderError::Pdf(_))
    ));
    assert!(matches!(
        render_pdf_with_options(&interactive, &g, ExportOptions::default()),
        Err(RenderError::Pdf(_))
    ));
    assert!(matches!(
        render_png_600dpi(&interactive, &g),
        Err(RenderError::Png(_))
    ));
    assert!(matches!(
        render_png_with_options(&interactive, &g, ExportOptions::default()),
        Err(RenderError::Png(_))
    ));
    assert!(matches!(
        render_svg_with_options(
            &interactive,
            &g,
            ExportOptions {
                outline_text: true,
                ..ExportOptions::default()
            }
        ),
        Err(RenderError::Svg(_))
    ));
    // Editable `<text>` SVG still succeeds on an interactive DisplayScene.
    let editable = render_svg_with_options(
        &interactive,
        &g,
        ExportOptions {
            outline_text: false,
            ..ExportOptions::default()
        },
    )
    .expect("editable text SVG should succeed without outlines");
    assert!(editable.contains("<text "));
}

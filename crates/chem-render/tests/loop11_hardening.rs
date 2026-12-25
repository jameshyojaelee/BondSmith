//! Loop 11 hardening regression tests for `chem-render`:
//! - P0-BS11-5: PDF 1.4 export renders `DisplayScene::vector_paths` (curved arrows, badges, callouts)
//! - P1-BS11-11: linear-time XML unescape & `SceneGraph::validate()` on SVG/PDF/PNG decode
//! - P2-BS2-1: `osi.panel.svg/1` firewall compliance (sanitized `<g id="...">` charset, static elements)

use chem_layout::{
    DisplayScene, DisplayVectorPath, FontRegistry, LayoutOptions, LineCap, PathVerb, RectF,
    SemanticGroup, SemanticGroupKind, VectorPathLayer, compile_scene,
};
use chem_model::{
    ArrowId, ArrowKind, AtomBadge, AtomId, BondId, BondOrder, Point2D, RichText, SceneAtom,
    SceneBond, SceneGraph, SchemeArrow, SchemeShape, SchemeShapeKind, ShapeId,
};
use chem_render::metadata::{decode_scene_zstd_b64, encode_scene_zstd_b64};
use chem_render::{
    SvgOptions, extract_scene_from_svg, render_pdf_1_4, render_svg,
};

#[test]
fn pdf_1_4_renders_display_vector_paths_curved_arrows_badges_and_callouts() {
    let mut scene = SceneGraph::default();
    let mut c1 = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
    c1.badge = Some(AtomBadge {
        radius_pt: 5.0,
        fill_hex: "#0f766e".to_owned(),
        stroke_hex: Some("#0f1116".to_owned()),
        label: Some("1".to_owned()),
        label_color_hex: Some("#ffffff".to_owned()),
    });
    let c2 = SceneAtom::new(AtomId(2), "O", 14.4, 0.0);
    scene.atoms.extend([c1, c2]);
    scene
        .bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Double));
    scene.arrows.push(SchemeArrow {
        id: ArrowId(1),
        kind: ArrowKind::CurvedMechanism,
        start: Point2D::new(20.0, 4.0),
        end: Point2D::new(50.0, 4.0),
        control: Some(Point2D::new(35.0, 20.0)),
        color: Some("#c81e32".to_owned()),
        width_pt: Some(0.9),
        fill_hex: None,
        above_label: None,
        below_label: None,
        above_offset_pt: 4.0,
        below_offset_pt: 4.0,
    });
    scene.shapes.push(SchemeShape {
        id: ShapeId(1),
        kind: SchemeShapeKind::CalloutBox {
            min: Point2D::new(-10.0, -10.0),
            max: Point2D::new(60.0, 30.0),
            stroke_hex: "#0072b2".to_owned(),
            fill_hex: Some("#f7f6f2".to_owned()),
            stroke_width_pt: 0.8,
            corner_radius_pt: 4.0,
            top_badge: Some(RichText::plain("Step A")),
        },
    });

    let mut fonts = FontRegistry::embedded_only();
    let styles_dir = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../styles");
    let styles = chem_model::load_styles_dir(&styles_dir).expect("load canonical styles");
    let style = &styles["acs_journal_14_4pt"];
    let compiled = compile_scene(&scene, style, &mut fonts, LayoutOptions::default())
        .expect("compile mechanism scene");
    assert!(
        !compiled.vector_paths.is_empty(),
        "compiled mechanism scene must produce DisplayScene::vector_paths"
    );

    // Compare a synthetic DisplayScene with ONLY vector_paths against an empty DisplayScene
    // to prove `render_pdf_1_4` actually emits drawing commands for `vector_paths`.
    let empty_display = DisplayScene {
        flags: 0,
        bounds: RectF {
            min_x: 0.0,
            min_y: 0.0,
            max_x: 100.0,
            max_y: 80.0,
        },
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
    let mut with_vpaths = empty_display.clone();
    with_vpaths.vector_paths.push(DisplayVectorPath {
        layer: VectorPathLayer::Backdrop,
        group_id: "shape_1".to_owned(),
        verbs: vec![
            PathVerb::MoveTo([10.0, 10.0]),
            PathVerb::LineTo([50.0, 10.0]),
            PathVerb::LineTo([50.0, 40.0]),
            PathVerb::LineTo([10.0, 40.0]),
            PathVerb::Close,
        ],
        fill_rgba: Some(0xF7F6_F2FF),
        stroke_rgba: Some(0x0072_B2FF),
        stroke_width_pt: 0.9,
        stroke_cap: LineCap::Round,
        dashed: false,
    });
    with_vpaths.vector_paths.push(DisplayVectorPath {
        layer: VectorPathLayer::Front,
        group_id: "arrow_1".to_owned(),
        verbs: vec![
            PathVerb::MoveTo([15.0, 20.0]),
            PathVerb::QuadTo([35.0, 5.0], [65.0, 25.0]),
            PathVerb::CurveTo([70.0, 30.0], [75.0, 45.0], [85.0, 50.0]),
        ],
        fill_rgba: None,
        stroke_rgba: Some(0xC81E_32FF),
        stroke_width_pt: 1.1,
        stroke_cap: LineCap::Round,
        dashed: true,
    });

    let pdf_empty = render_pdf_1_4(&empty_display, &scene).expect("empty PDF");
    let pdf_vpaths = render_pdf_1_4(&with_vpaths, &scene).expect("vector_paths PDF");
    let pdf_compiled = render_pdf_1_4(&compiled, &scene).expect("compiled mechanism PDF");
    assert!(pdf_vpaths.starts_with(b"%PDF-1.4"));
    assert!(pdf_compiled.starts_with(b"%PDF-1.4"));
    assert!(
        pdf_vpaths.len() > pdf_empty.len(),
        "PDF with vector_paths ({} bytes) must emit more stream data than empty PDF ({} bytes)",
        pdf_vpaths.len(),
        pdf_empty.len()
    );
}

#[test]
fn svg_unescape_is_linear_and_decode_enforces_scene_validate() {
    // 1. O(N) XML unescape guard: 100k '&' chars with zero ';' must complete rapidly.
    let amp_flood = "&".repeat(100_000);
    let evil_svg = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\"><metadata><bondsmith:scene>{{{amp_flood}</bondsmith:scene></metadata></svg>"
    );
    let started = std::time::Instant::now();
    assert!(extract_scene_from_svg(&evil_svg).is_err());
    assert!(
        started.elapsed().as_secs_f64() < 1.0,
        "unescape_xml_text took {:?} on 100k '&' flood (must be linear)",
        started.elapsed()
    );

    // 2. Invalid SceneGraph (dangling bond atom ID) must be rejected by both `decode_scene_zstd_b64`
    //    and `extract_scene_from_svg`.
    let mut bad_scene = SceneGraph::default();
    bad_scene.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    bad_scene
        .bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(999), BondOrder::Single));
    assert!(bad_scene.validate().is_err());

    let encoded_bad = encode_scene_zstd_b64(&bad_scene).expect("encode");
    assert!(
        decode_scene_zstd_b64(&encoded_bad).is_err(),
        "decode_scene_zstd_b64 must enforce SceneGraph::validate()"
    );

    let json_bad = serde_json::to_string(&bad_scene).unwrap();
    let svg_with_bad_json = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\"><metadata><bondsmith:scene>{json_bad}</bondsmith:scene></metadata></svg>"
    );
    assert!(
        extract_scene_from_svg(&svg_with_bad_json).is_err(),
        "extract_scene_from_svg must enforce SceneGraph::validate()"
    );
}

#[test]
fn svg_export_sanitizes_group_ids_for_osi_panel_svg_firewall_compliance() {
    let mut scene = SceneGraph::default();
    scene.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    let mut display = DisplayScene {
        flags: 0,
        bounds: RectF {
            min_x: 0.0,
            min_y: 0.0,
            max_x: 60.0,
            max_y: 40.0,
        },
        backdrop_polygons: Vec::new(),
        backdrop_lines: Vec::new(),
        lines: vec![chem_layout::DisplayLine {
            x1: 5.0,
            y1: 5.0,
            x2: 20.0,
            y2: 5.0,
            width_pt: 0.6,
            color_rgba: 0x0000_00FF,
            cap: LineCap::Round,
            dashed: false,
        }],
        polygons: Vec::new(),
        glyph_runs: Vec::new(),
        glyph_outlines: Vec::new(),
        hit_entries: Vec::new(),
        label_boxes: Vec::new(),
        semantic_groups: vec![SemanticGroup {
            id: "reaction arrow 1 — α/β".to_owned(),
            kind: SemanticGroupKind::Arrow,
            backdrop_polygon_indices: Vec::new(),
            backdrop_line_indices: Vec::new(),
            line_indices: vec![0],
            polygon_indices: Vec::new(),
            glyph_outline_indices: Vec::new(),
            glyph_run_indices: Vec::new(),
            vector_path_indices: Vec::new(),
        }],
        vector_paths: Vec::new(),
    };
    let svg = render_svg(
        &display,
        &scene,
        &SvgOptions {
            outline_glyphs: false,
            embed_scene_metadata: false,
            background_white: false,
        },
    )
    .expect("render svg");

    // Verify all emitted `<g id="...">` values strictly satisfy `osi-core`'s `[A-Za-z0-9_.-]+` rule.
    assert!(
        !svg.contains("reaction arrow 1 — α/β"),
        "unsanitized group id leaked into SVG: {svg}"
    );
    assert!(
        svg.contains("id=\"reaction_arrow_1______\""),
        "expected osi-core-compliant sanitized group id in SVG: {svg}"
    );
    // Also verify the emitted SVG passes chem_model's strict XML allowlist validator cleanly.
    chem_model::package::validate_preview_svg_safe(&svg)
        .expect("exported BondSmith SVG must pass strict static XML allowlist");

    // Empty group ID falls back to non-empty `"group"`.
    display.semantic_groups[0].id = String::new();
    let svg_empty_id = render_svg(
        &display,
        &scene,
        &SvgOptions {
            outline_glyphs: false,
            embed_scene_metadata: false,
            background_white: false,
        },
    )
    .expect("render svg");
    assert!(svg_empty_id.contains("id=\"group\""));
}

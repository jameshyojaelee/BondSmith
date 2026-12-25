//! Integration tests & latency benchmarks for Phase 2 zero-ML pure-Rust PDF/SVG vector capture.

use std::io::Write as _;
use std::path::PathBuf;
use std::time::Instant;

use chem_layout::{FontRegistry, LayoutOptions, compile_scene};
use chem_model::{
    ArrowId, ArrowKind, AtomId, BondId, BondOrder, BondStereo, JournalStyle, Point2D, RichText,
    SceneAtom, SceneBond, SceneGraph, SchemeArrow, load_styles_dir,
};
use chem_render::{
    CaptureError, CaptureFlagKind, PDF_SCENE_MARKER, SPECTRUM_PROVENANCE_WATERMARK,
    STEREO_CERTAINTY_THRESHOLD, SpectrumExportSpec, SvgOptions, digitize_spectrum_from_pdf,
    digitize_spectrum_from_svg, extract_pdf_primitives, reconstruct_structure_from_pdf,
    reconstruct_structure_from_svg, render_pdf_1_4, render_spectrum_pdf, render_spectrum_svg,
    render_svg,
};
use flate2::Compression;
use flate2::write::ZlibEncoder;

fn acs_style() -> JournalStyle {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let styles = load_styles_dir(&root.join("styles")).expect("load styles");
    styles["acs_journal_14_4pt"].clone()
}

/// Strips embedded `BioForHumanityChemScene:` metadata from a BondSmith PDF so the pure geometric
/// vector parser is forced to run (never the embedded SceneIR fast-path).
fn strip_pdf_scene_metadata(pdf: &[u8]) -> Vec<u8> {
    let mut out = pdf.to_vec();
    let needle = PDF_SCENE_MARKER.as_bytes();
    while let Some(pos) = out.windows(needle.len()).position(|w| w == needle) {
        let end = (pos + needle.len()).min(out.len());
        for b in &mut out[pos..end] {
            *b = b'X';
        }
    }
    out
}

/// Builds a minimal valid PDF 1.4 document with one `/FlateDecode`-compressed content stream.
fn build_flate_pdf_1_4(width: f64, height: f64, content_stream: &str) -> Vec<u8> {
    let mut enc = ZlibEncoder::new(Vec::new(), Compression::default());
    enc.write_all(content_stream.as_bytes()).expect("zlib write");
    let compressed = enc.finish().expect("zlib finish");

    let mut pdf = Vec::new();
    pdf.extend_from_slice(b"%PDF-1.4\n");
    pdf.extend_from_slice(b"1 0 obj << /Type /Catalog /Pages 2 0 R >> endobj\n");
    pdf.extend_from_slice(b"2 0 obj << /Type /Pages /Kids [3 0 R] /Count 1 >> endobj\n");
    let page = format!(
        "3 0 obj << /Type /Page /Parent 2 0 R /MediaBox [0 0 {width:.2} {height:.2}] /Contents 4 0 R >> endobj\n"
    );
    pdf.extend_from_slice(page.as_bytes());
    let hdr = format!(
        "4 0 obj << /Length {} /Filter /FlateDecode >>\nstream\n",
        compressed.len()
    );
    pdf.extend_from_slice(hdr.as_bytes());
    pdf.extend_from_slice(&compressed);
    pdf.extend_from_slice(b"\nendstream\nendobj\n%%EOF\n");
    pdf
}

/// Builds 4-cyanopyridine + 2-hydroxy substituent at exact ACS 14.4 pt bond length:
/// 6-membered pyridine ring (1 N, 5 C, 3 double bonds), -C#N nitrile triple bond, -OH group.
fn build_heterocycle_nitrile_scene() -> SceneGraph {
    let r = 14.4_f64;
    let mut g = SceneGraph::new("acs_journal_14_4pt");
    // Regular hexagon centered at (0, 0) with vertex 1 = N at top (90 deg).
    let elems = ["N", "C", "C", "C", "C", "C"];
    for (i, &el) in elems.iter().enumerate() {
        let ang = (90.0 - 60.0 * i as f64).to_radians();
        g.atoms
            .push(SceneAtom::new(AtomId((i + 1) as u64), el, r * ang.cos(), r * ang.sin()));
    }
    // C4 is at bottom (idx 3, ang = -90 deg): attach C7 and N8 (triple bond C#N).
    g.atoms.push(SceneAtom::new(AtomId(7), "C", 0.0, -2.0 * r));
    g.atoms.push(SceneAtom::new(AtomId(8), "N", 0.0, -3.0 * r));
    // C2 is at idx 1 (ang = 30 deg): attach O9 (OH).
    let ang2 = 30.0_f64.to_radians();
    let mut oh = SceneAtom::new(AtomId(9), "O", 2.0 * r * ang2.cos(), 2.0 * r * ang2.sin());
    oh.implicit_h = 1;
    g.atoms.push(oh);

    // Alternating Kekule ring bonds (3 double, 3 single).
    let ring_orders = [
        (1, 2, BondOrder::Double),
        (2, 3, BondOrder::Single),
        (3, 4, BondOrder::Double),
        (4, 5, BondOrder::Single),
        (5, 6, BondOrder::Double),
        (6, 1, BondOrder::Single),
    ];
    let mut bid = 1u64;
    for (a, b, ord) in ring_orders {
        g.bonds.push(SceneBond::new(BondId(bid), AtomId(a), AtomId(b), ord));
        bid += 1;
    }
    g.bonds.push(SceneBond::new(BondId(bid), AtomId(4), AtomId(7), BondOrder::Single));
    bid += 1;
    g.bonds.push(SceneBond::new(BondId(bid), AtomId(7), AtomId(8), BondOrder::Triple));
    bid += 1;
    g.bonds.push(SceneBond::new(BondId(bid), AtomId(2), AtomId(9), BondOrder::Single));
    g.validate().expect("valid heterocycle scene");
    g
}

/// Builds a chiral cyclohexane with one `SolidWedge` (to OH) and one `HashedWedge` (to Cl).
fn build_stereo_cyclohexane_scene() -> SceneGraph {
    let r = 14.4_f64;
    let mut g = SceneGraph::new("acs_journal_14_4pt");
    for i in 0..6 {
        let ang = (90.0 - 60.0 * i as f64).to_radians();
        g.atoms
            .push(SceneAtom::new(AtomId((i + 1) as u64), "C", r * ang.cos(), r * ang.sin()));
    }
    // Substituent at C1 (top) -> SolidWedge to O (OH).
    let mut o_atom = SceneAtom::new(AtomId(7), "O", 0.0, 2.0 * r);
    o_atom.implicit_h = 1;
    g.atoms.push(o_atom);
    // Substituent at C4 (bottom) -> HashedWedge to Cl.
    g.atoms.push(SceneAtom::new(AtomId(8), "Cl", 0.0, -2.0 * r));

    for i in 0..6u64 {
        let a = i + 1;
        let b = (i + 1) % 6 + 1;
        g.bonds.push(SceneBond::new(BondId(a), AtomId(a), AtomId(b), BondOrder::Single));
    }
    let mut b_solid = SceneBond::new(BondId(7), AtomId(1), AtomId(7), BondOrder::Single);
    b_solid.stereo = BondStereo::SolidWedge;
    g.bonds.push(b_solid);

    let mut b_hash = SceneBond::new(BondId(8), AtomId(4), AtomId(8), BondOrder::Single);
    b_hash.stereo = BondStereo::HashedWedge;
    g.bonds.push(b_hash);

    g.validate().expect("valid stereo cyclohexane");
    g
}

/// Builds a reaction scheme: ethylene + straight reaction arrow (with reagents) -> ethane.
fn build_reaction_scheme_scene() -> SceneGraph {
    let l = 14.4_f64;
    let mut g = SceneGraph::new("acs_journal_14_4pt");
    // Reactant on left: benzene-like 4-atom alkene (propene) around x = 0..25.
    g.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    g.atoms.push(SceneAtom::new(AtomId(2), "C", l, 0.0));
    g.atoms.push(SceneAtom::new(AtomId(3), "C", l + 0.5 * l, 0.866 * l));
    g.bonds.push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Double));
    g.bonds.push(SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Single));

    // Straight horizontal reaction arrow from x = 35 to x = 75.
    g.arrows.push(SchemeArrow {
        id: ArrowId(1),
        kind: ArrowKind::Straight,
        start: Point2D::new(36.0, 4.0),
        end: Point2D::new(78.0, 4.0),
        control: None,
        color: None,
        width_pt: None,
        fill_hex: None,
        above_label: Some(RichText::plain("H2, Pd/C")),
        below_label: Some(RichText::plain("MeOH, rt")),
        above_offset_pt: 0.0,
        below_offset_pt: 0.0,
    });

    // Product on right: propane around x = 92..116.
    g.atoms.push(SceneAtom::new(AtomId(4), "C", 92.0, 0.0));
    g.atoms.push(SceneAtom::new(AtomId(5), "C", 92.0 + l, 0.0));
    g.atoms.push(SceneAtom::new(AtomId(6), "C", 92.0 + 1.5 * l, 0.866 * l));
    g.bonds.push(SceneBond::new(BondId(3), AtomId(4), AtomId(5), BondOrder::Single));
    g.bonds.push(SceneBond::new(BondId(4), AtomId(5), AtomId(6), BondOrder::Single));

    g.validate().expect("valid reaction scheme");
    g
}

fn synthetic_nmr_spec() -> (SpectrumExportSpec, Vec<f64>) {
    let peaks_ppm = vec![7.26, 5.30, 3.74, 2.15, 1.25];
    let peaks_amp = [1.0, 0.65, 0.85, 0.72, 0.92];
    let n = 2048usize;
    let ppm_min = 0.0_f64;
    let ppm_max = 10.0_f64;
    let mut ppm_axis = Vec::with_capacity(n);
    let mut intensity = Vec::with_capacity(n);
    for i in 0..n {
        let p = ppm_max - (ppm_max - ppm_min) * (i as f64) / ((n - 1) as f64);
        let mut y = 0.0_f64;
        for (&center, &amp) in peaks_ppm.iter().zip(&peaks_amp) {
            let gamma = 0.015_f64;
            y += amp * (gamma * gamma) / ((p - center).powi(2) + gamma * gamma);
        }
        ppm_axis.push(p);
        intensity.push(y);
    }
    let spec = SpectrumExportSpec {
        title: "Compound 4a — 1H NMR".to_owned(),
        nucleus: "1H".to_owned(),
        spectrometer_mhz: 400.0,
        solvent: Some("CDCl3".to_owned()),
        ppm_axis,
        intensity,
        ppm_min,
        ppm_max,
        width_pt: 520.0,
        height_pt: 240.0,
        ..SpectrumExportSpec::default()
    };
    (spec, peaks_ppm)
}

#[test]
fn embedded_scene_ir_fast_path_and_stripping_enforcement() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();
    let scene = build_heterocycle_nitrile_scene();
    let display = compile_scene(&scene, &style, &mut fonts, LayoutOptions::default()).expect("compile");

    let svg_with_ir = render_svg(&display, &scene, &SvgOptions::default()).expect("svg");
    let cap_svg = reconstruct_structure_from_svg(&svg_with_ir).expect("fast-path svg");
    assert!(cap_svg.confidence.used_embedded_scene_ir);
    assert_eq!(cap_svg.confidence.overall, 1.0);
    assert!(cap_svg.amber_flags.is_empty());

    let pdf_with_ir = render_pdf_1_4(&display, &scene).expect("pdf");
    let cap_pdf = reconstruct_structure_from_pdf(&pdf_with_ir).expect("fast-path pdf");
    assert!(cap_pdf.confidence.used_embedded_scene_ir);
    assert_eq!(cap_pdf.confidence.overall, 1.0);

    // Stripped PDF must NOT use embedded SceneIR fast-path.
    let stripped_pdf = strip_pdf_scene_metadata(&pdf_with_ir);
    let cap_geom = reconstruct_structure_from_pdf(&stripped_pdf).expect("geometric pdf");
    assert!(!cap_geom.confidence.used_embedded_scene_ir);
    assert!(cap_geom.primitives_extracted > 0);
}

#[test]
fn round_trip_heterocycle_double_triple_bonds_and_heteroatoms_svg_and_pdf() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();
    let scene = build_heterocycle_nitrile_scene();
    let display = compile_scene(&scene, &style, &mut fonts, LayoutOptions::default()).expect("compile");

    // 1. BondSmith editable-text SVG (NO metadata) -> pure geometric capture.
    let svg = render_svg(
        &display,
        &scene,
        &SvgOptions {
            outline_glyphs: false,
            embed_scene_metadata: false,
            background_white: true,
        },
    )
    .expect("svg");
    let cap_svg = reconstruct_structure_from_svg(&svg).expect("reconstruct svg");
    assert!(!cap_svg.confidence.used_embedded_scene_ir);
    cap_svg.scene.validate().expect("valid reconstructed scene");

    let n_dbl = cap_svg.scene.bonds.iter().filter(|b| b.order == BondOrder::Double).count();
    let n_trp = cap_svg.scene.bonds.iter().filter(|b| b.order == BondOrder::Triple).count();
    let n_sng = cap_svg.scene.bonds.iter().filter(|b| b.order == BondOrder::Single).count();
    let n_nitrogens = cap_svg.scene.atoms.iter().filter(|a| a.element == "N").count();
    let n_oxygens = cap_svg.scene.atoms.iter().filter(|a| a.element == "O").count();

    assert_eq!(cap_svg.scene.atoms.len(), 9, "expected 9 atoms in 2-OH-4-CN-pyridine, got {:?}", cap_svg.scene.atoms);
    assert_eq!(cap_svg.scene.bonds.len(), 9, "expected 9 bonds, got {:?}", cap_svg.scene.bonds);
    assert_eq!(n_dbl, 3, "expected 3 ring double bonds");
    assert_eq!(n_trp, 1, "expected 1 nitrile triple bond");
    assert_eq!(n_sng, 5, "expected 5 single bonds");
    assert_eq!(n_nitrogens, 2, "expected 2 nitrogen atoms (ring N + nitrile N)");
    assert_eq!(n_oxygens, 1, "expected 1 hydroxyl oxygen atom");
    assert!(
        (cap_svg.detected_bond_length_pt - 14.4).abs() < 1.0,
        "ACS bond length detection drift: {}",
        cap_svg.detected_bond_length_pt
    );

    // 2. BondSmith PDF 1.4 (metadata stripped -> outlined glyphs!) -> geometric topology + amber flag.
    let pdf = strip_pdf_scene_metadata(&render_pdf_1_4(&display, &scene).expect("pdf"));
    let cap_pdf = reconstruct_structure_from_pdf(&pdf).expect("reconstruct pdf");
    assert!(!cap_pdf.confidence.used_embedded_scene_ir);
    cap_pdf.scene.validate().expect("valid pdf scene");
    assert_eq!(cap_pdf.scene.atoms.len(), 9, "PDF topology must keep 9 atoms");
    assert_eq!(cap_pdf.scene.bonds.len(), 9, "PDF topology must keep 9 bonds");
    assert_eq!(
        cap_pdf.scene.bonds.iter().filter(|b| b.order == BondOrder::Double).count(),
        3
    );
    assert_eq!(
        cap_pdf.scene.bonds.iter().filter(|b| b.order == BondOrder::Triple).count(),
        1
    );
    assert!(
        cap_pdf
            .amber_flags
            .iter()
            .any(|f| f.kind == CaptureFlagKind::OutlinedGlyphUnresolved),
        "outlined PDF glyphs must emit OutlinedGlyphUnresolved amber flag"
    );

    // 3. Born-digital /FlateDecode PDF with BT/ET/Tm/Td/Tj/TJ superatom labels (OMe, Boc, OTBS, CO2Me).
    let content = "\
        q 1 0 0 1 0 0 cm 0.6 w\n\
        20 50 m 34.4 50 l S\n\
        34.4 50 m 48.8 50 l S\n\
        48.8 50 m 63.2 50 l S\n\
        34.4 50 m 34.4 64.4 l S\n\
        BT /F1 8 Tf 1 0 0 1 6 48 Tm (Boc) Tj ET\n\
        BT /F1 8 Tf 1 0 0 1 65 48 Tm [(CO) -20 (2Me)] TJ ET\n\
        BT /F1 8 Tf 1 0 0 1 28 70 Tm (OTBS) Tj ET\n\
        Q\n";
    let text_pdf = build_flate_pdf_1_4(120.0, 100.0, content);
    let cap_text_pdf = reconstruct_structure_from_pdf(&text_pdf).expect("superatom pdf");
    let labels: Vec<&str> = cap_text_pdf
        .scene
        .atoms
        .iter()
        .filter_map(|a| a.label_override.as_deref())
        .collect();
    assert!(labels.contains(&"Boc"), "missing Boc superatom in {labels:?}");
    assert!(labels.contains(&"CO2Me"), "missing CO2Me superatom in {labels:?}");
    assert!(labels.contains(&"OTBS"), "missing OTBS superatom in {labels:?}");
}

#[test]
fn round_trip_stereochemistry_solid_and_hashed_wedges_svg_and_pdf() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();
    let scene = build_stereo_cyclohexane_scene();
    let display = compile_scene(&scene, &style, &mut fonts, LayoutOptions::default()).expect("compile");

    let svg = render_svg(
        &display,
        &scene,
        &SvgOptions {
            outline_glyphs: false,
            embed_scene_metadata: false,
            background_white: true,
        },
    )
    .expect("svg");
    let pdf = strip_pdf_scene_metadata(&render_pdf_1_4(&display, &scene).expect("pdf"));

    for (label, cap) in [
        ("SVG", reconstruct_structure_from_svg(&svg).expect("stereo svg")),
        ("PDF", reconstruct_structure_from_pdf(&pdf).expect("stereo pdf")),
    ] {
        assert!(!cap.confidence.used_embedded_scene_ir);
        cap.scene.validate().expect("valid stereo scene");
        assert_eq!(cap.scene.atoms.len(), 8, "{label}: expected 8 atoms");
        assert_eq!(cap.scene.bonds.len(), 8, "{label}: expected 8 bonds");

        let solids: Vec<_> = cap
            .scene
            .bonds
            .iter()
            .filter(|b| b.stereo == BondStereo::SolidWedge)
            .collect();
        let hashes: Vec<_> = cap
            .scene
            .bonds
            .iter()
            .filter(|b| b.stereo == BondStereo::HashedWedge)
            .collect();
        assert_eq!(solids.len(), 1, "{label}: expected 1 SolidWedge, got {solids:?}");
        assert_eq!(hashes.len(), 1, "{label}: expected 1 HashedWedge, got {hashes:?}");
        assert!(
            cap.confidence.stereo_min_certainty >= STEREO_CERTAINTY_THRESHOLD,
            "{label}: clean wedges must clear >= 0.90 certainty gate, got {}",
            cap.confidence.stereo_min_certainty
        );

        // Verify narrow apex (`begin`) is anchored at the degree-3 ring stereocenter, NOT the terminal atom!
        let deg = |aid: AtomId| -> usize {
            cap.scene
                .bonds
                .iter()
                .filter(|b| b.begin == aid || b.end == aid)
                .count()
        };
        assert_eq!(deg(solids[0].begin), 3, "{label}: SolidWedge narrow apex must be ring center");
        assert_eq!(deg(solids[0].end), 1, "{label}: SolidWedge wide end must be terminal substituent");
        assert_eq!(deg(hashes[0].begin), 3, "{label}: HashedWedge narrow apex must be ring center");
        assert_eq!(deg(hashes[0].end), 1, "{label}: HashedWedge wide end must be terminal substituent");
    }
}

#[test]
fn round_trip_reaction_scheme_with_straight_and_curved_arrows() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();
    let scene = build_reaction_scheme_scene();
    let display = compile_scene(&scene, &style, &mut fonts, LayoutOptions::default()).expect("compile");

    let svg = render_svg(
        &display,
        &scene,
        &SvgOptions {
            outline_glyphs: false,
            embed_scene_metadata: false,
            background_white: true,
        },
    )
    .expect("scheme svg");
    let cap_svg = reconstruct_structure_from_svg(&svg).expect("reconstruct scheme svg");
    assert!(!cap_svg.confidence.used_embedded_scene_ir);
    assert_eq!(cap_svg.scene.arrows.len(), 1, "expected 1 reaction arrow");
    let arr = &cap_svg.scene.arrows[0];
    assert_eq!(arr.kind, ArrowKind::Straight);
    assert!(arr.end.x > arr.start.x, "reaction arrow should point left-to-right");
    assert!(arr.above_label.is_some(), "expected above condition label on SVG scheme");
    assert!(arr.below_label.is_some(), "expected below condition label on SVG scheme");
    assert_eq!(cap_svg.scene.bonds.len(), 4, "expected 2 reactant + 2 product bonds");
    assert_eq!(
        cap_svg.scene.bonds.iter().filter(|b| b.order == BondOrder::Double).count(),
        1
    );

    let pdf = strip_pdf_scene_metadata(&render_pdf_1_4(&display, &scene).expect("scheme pdf"));
    let cap_pdf = reconstruct_structure_from_pdf(&pdf).expect("reconstruct scheme pdf");
    assert_eq!(cap_pdf.scene.arrows.len(), 1, "PDF expected 1 reaction arrow");
    assert_eq!(cap_pdf.scene.arrows[0].kind, ArrowKind::Straight);
    assert_eq!(cap_pdf.scene.bonds.len(), 4);

    // Curved mechanism arrow with cubic Bezier shaft + barbed arrowhead (SVG transform test too).
    let curved_svg = r##"<svg xmlns="http://www.w3.org/2000/svg" width="100pt" height="80pt" viewBox="0 0 100 80">
      <g transform="translate(5, 5)">
        <line x1="10" y1="50" x2="24.4" y2="50" stroke="#000" stroke-width="0.6"/>
        <line x1="24.4" y1="50" x2="38.8" y2="50" stroke="#000" stroke-width="0.6"/>
        <path d="M18 45 C24 25 46 25 54 42" fill="none" stroke="#000" stroke-width="0.7"/>
        <polygon points="56,46 50.8,42.5 53.5,42.2 54.8,39.8" fill="#000" stroke="none"/>
      </g>
    </svg>"##;
    let cap_curved = reconstruct_structure_from_svg(curved_svg).expect("curved arrow svg");
    assert_eq!(cap_curved.scene.arrows.len(), 1, "expected 1 curved mechanism arrow");
    assert_eq!(cap_curved.scene.arrows[0].kind, ArrowKind::CurvedMechanism);
    assert!(cap_curved.scene.arrows[0].control.is_some());
}

#[test]
fn ambiguous_degraded_wedges_trigger_amber_verify_stereo_and_never_invent_stereocenter() {
    // 1. Degraded solid wedge: nearly rectangular bar (taper 1.7 pt -> 2.0 pt = 15% < 42% gate).
    let degraded_solid_svg = r##"<svg xmlns="http://www.w3.org/2000/svg" width="100pt" height="80pt" viewBox="0 0 100 80">
      <line x1="20" y1="40" x2="34.4" y2="40" stroke="#000" stroke-width="0.6"/>
      <line x1="34.4" y1="40" x2="41.6" y2="52.47" stroke="#000" stroke-width="0.6"/>
      <polygon points="33.55,40 35.25,40 35.4,25.6 33.4,25.6" fill="#000" stroke="none"/>
      <text x="34.4" y="22" font-size="9" text-anchor="middle">OH</text>
    </svg>"##;
    let cap = reconstruct_structure_from_svg(degraded_solid_svg).expect("degraded solid");
    assert!(cap.confidence.requires_amber_review);
    assert!(
        cap.confidence.stereo_min_certainty < STEREO_CERTAINTY_THRESHOLD,
        "degraded wedge must have certainty < 0.90, got {}",
        cap.confidence.stereo_min_certainty
    );
    assert!(
        cap.scene.bonds.iter().all(|b| b.stereo == BondStereo::None),
        "ADV-1/ADV-4 violation: ambiguous wedge must NEVER silently assign stereo!"
    );
    assert!(
        cap.amber_flags.iter().any(|f| f.kind == CaptureFlagKind::AmberVerifyStereo),
        "must emit AmberVerifyStereo flag: {:?}",
        cap.amber_flags
    );
    assert!(
        cap.amber_flags.iter().any(|f| f.kind == CaptureFlagKind::AmbiguousWedgeApex),
        "must emit AmbiguousWedgeApex flag: {:?}",
        cap.amber_flags
    );

    // 2. Degraded hashed wedge: 5 equal-width bars (zero taper -> unknown apex direction).
    let degraded_hash_svg = r##"<svg xmlns="http://www.w3.org/2000/svg" width="100pt" height="80pt" viewBox="0 0 100 80">
      <line x1="20" y1="40" x2="34.4" y2="40" stroke="#000" stroke-width="0.6"/>
      <line x1="34.4" y1="40" x2="41.6" y2="52.47" stroke="#000" stroke-width="0.6"/>
      <line x1="33.4" y1="37" x2="35.4" y2="37" stroke="#000" stroke-width="0.6"/>
      <line x1="33.4" y1="34" x2="35.4" y2="34" stroke="#000" stroke-width="0.6"/>
      <line x1="33.4" y1="31" x2="35.4" y2="31" stroke="#000" stroke-width="0.6"/>
      <line x1="33.4" y1="28" x2="35.4" y2="28" stroke="#000" stroke-width="0.6"/>
      <line x1="33.4" y1="25" x2="35.4" y2="25" stroke="#000" stroke-width="0.6"/>
    </svg>"##;
    let cap_h = reconstruct_structure_from_svg(degraded_hash_svg).expect("degraded hash");
    assert!(cap_h.scene.bonds.iter().all(|b| b.stereo == BondStereo::None));
    assert!(
        cap_h
            .amber_flags
            .iter()
            .any(|f| f.kind == CaptureFlagKind::AmberVerifyStereo)
    );

    // 3. Interior bond crossing + canvas-edge clipped label trigger DenseCrossing & ClippedLabel.
    let cross_clip_svg = r##"<svg xmlns="http://www.w3.org/2000/svg" width="80pt" height="80pt" viewBox="0 0 80 80">
      <line x1="20" y1="20" x2="34.4" y2="34.4" stroke="#000" stroke-width="0.6"/>
      <line x1="20" y1="34.4" x2="34.4" y2="20" stroke="#000" stroke-width="0.6"/>
      <text x="0.2" y="10" font-size="8" text-anchor="middle">Cl</text>
    </svg>"##;
    let cap_cc = reconstruct_structure_from_svg(cross_clip_svg).expect("crossing & clip");
    assert!(cap_cc.amber_flags.iter().any(|f| f.kind == CaptureFlagKind::DenseCrossing));
    assert!(cap_cc.amber_flags.iter().any(|f| f.kind == CaptureFlagKind::ClippedLabel));
}

#[test]
fn digitize_1d_nmr_spectrum_svg_and_pdf_accuracy_latency_and_non_quantitative_guardrail() {
    let (spec, expected_peaks) = synthetic_nmr_spec();

    // 1. BondSmith rendered 1D NMR SVG digitization.
    let svg = render_spectrum_svg(&spec).expect("render spectrum svg");
    let t0 = Instant::now();
    let dig_svg = digitize_spectrum_from_svg(&svg).expect("digitize svg spectrum");
    let svg_ms = t0.elapsed().as_secs_f64() * 1000.0;

    assert!(dig_svg.has_valid_non_quantitative_guardrail());
    assert!(!dig_svg.allow_quantitative_analysis);
    assert_eq!(dig_svg.provenance_watermark, SPECTRUM_PROVENANCE_WATERMARK);
    assert!(
        dig_svg.calibration_rms_ppm <= 0.01,
        "SVG axis calibration RMS {:.5} ppm > 0.01 ppm",
        dig_svg.calibration_rms_ppm
    );
    assert!((dig_svg.ppm_min - 0.0).abs() <= 0.01, "ppm_min={}", dig_svg.ppm_min);
    assert!((dig_svg.ppm_max - 10.0).abs() <= 0.01, "ppm_max={}", dig_svg.ppm_max);

    for &pk in &expected_peaks {
        let local_max = dig_svg
            .ppm
            .iter()
            .zip(&dig_svg.intensity)
            .filter(|&(&p, _)| (p - pk).abs() <= 0.15)
            .max_by(|a, b| a.1.total_cmp(b.1))
            .expect("peak window present");
        let err = (local_max.0 - pk).abs();
        assert!(
            err <= 0.01,
            "SVG peak at {pk:.2} ppm digitized at {:.4} ppm (err={err:.4} > 0.01 ppm)",
            local_max.0
        );
    }

    // 2. Born-digital /FlateDecode PDF 1.4 1D NMR spectrum (with BT/ET/Tm/Tj ticks + trace).
    let (w, h) = (520.0_f64, 240.0_f64);
    let (left, right, axis_y_pdf) = (20.0_f64, 500.0_f64, 30.0_f64);
    let axis_w = right - left;
    let x_of = |ppm: f64| left + ((10.0 - ppm) / 10.0) * axis_w;
    let mut stream = String::new();
    // Horizontal ppm axis line + major ticks (in PDF bottom-up coords: axis at y=30, ticks go to y=25).
    stream.push_str("q 0.8 w\n");
    stream.push_str(&format!("{left:.2} {axis_y_pdf:.2} m {right:.2} {axis_y_pdf:.2} l S\n"));
    for tick in 0..=10 {
        let ppm = tick as f64;
        let tx = x_of(ppm);
        stream.push_str(&format!("{tx:.2} {axis_y_pdf:.2} m {tx:.2} 25.00 l S\n"));
        stream.push_str(&format!(
            "BT /F1 7.5 Tf 1 0 0 1 {:.2} 16.00 Tm ({tick}) Tj ET\n",
            tx - 3.0
        ));
    }
    // Spectral trace polyline (peaks point UPWARD in PDF bottom-up coords: y = 55 + 150 * norm_y).
    let max_i = spec.intensity.iter().copied().fold(0.0_f64, f64::max);
    for (idx, (&p, &val)) in spec.ppm_axis.iter().zip(&spec.intensity).enumerate() {
        let px = x_of(p);
        let py = 55.0 + 150.0 * (val / max_i);
        if idx == 0 {
            stream.push_str(&format!("{px:.2} {py:.2} m\n"));
        } else {
            stream.push_str(&format!("{px:.2} {py:.2} l\n"));
        }
    }
    stream.push_str("S Q\n");
    let nmr_pdf = build_flate_pdf_1_4(w, h, &stream);

    let t1 = Instant::now();
    let dig_pdf = digitize_spectrum_from_pdf(&nmr_pdf).expect("digitize pdf spectrum");
    let pdf_ms = t1.elapsed().as_secs_f64() * 1000.0;

    assert!(dig_pdf.has_valid_non_quantitative_guardrail());
    assert!(!dig_pdf.allow_quantitative_analysis);
    assert_eq!(dig_pdf.provenance_watermark, SPECTRUM_PROVENANCE_WATERMARK);
    assert!(
        dig_pdf.calibration_rms_ppm <= 0.01,
        "PDF axis calibration RMS {:.5} ppm > 0.01 ppm",
        dig_pdf.calibration_rms_ppm
    );
    for &pk in &expected_peaks {
        let local_max = dig_pdf
            .ppm
            .iter()
            .zip(&dig_pdf.intensity)
            .filter(|&(&p, _)| (p - pk).abs() <= 0.15)
            .max_by(|a, b| a.1.total_cmp(b.1))
            .expect("pdf peak window present");
        let err = (local_max.0 - pk).abs();
        assert!(
            err <= 0.01,
            "PDF peak at {pk:.2} ppm digitized at {:.4} ppm (err={err:.4} > 0.01 ppm)",
            local_max.0
        );
    }

    // 3. Also verify BondSmith `render_spectrum_pdf` streams decompress & extract the full trace!
    let bs_pdf = render_spectrum_pdf(&spec).expect("render_spectrum_pdf");
    let bs_prims = extract_pdf_primitives(&bs_pdf).expect("extract BondSmith spectrum pdf prims");
    assert!(
        bs_prims.polylines.iter().any(|pl| pl.points.len() >= 100),
        "BondSmith render_spectrum_pdf must extract high-vertex-count spectral trace"
    );

    println!(
        "[BENCH] 1D NMR digitization: SVG={svg_ms:.3} ms (rms={:.5} ppm), PDF={pdf_ms:.3} ms (rms={:.5} ppm)",
        dig_svg.calibration_rms_ppm, dig_pdf.calibration_rms_ppm
    );
    if !cfg!(debug_assertions) {
        assert!(svg_ms < 50.0, "SVG digitization exceeded 50 ms budget: {svg_ms:.2} ms");
        assert!(pdf_ms < 50.0, "PDF digitization exceeded 50 ms budget: {pdf_ms:.2} ms");
    }
}

#[test]
fn pdf_decompression_bomb_is_rejected_and_structure_latency_under_50ms() {
    // 1. Decompression bomb test: 33 MiB of zeros compresses to ~33 KB in zlib.
    let bomb_raw = vec![b' '; 33 * 1024 * 1024];
    let mut enc = ZlibEncoder::new(Vec::new(), Compression::fast());
    enc.write_all(&bomb_raw).expect("compress bomb");
    let z = enc.finish().expect("finish bomb");
    let mut bomb_pdf = b"%PDF-1.4\n1 0 obj << /Filter /FlateDecode >>\nstream\n".to_vec();
    bomb_pdf.extend_from_slice(&z);
    bomb_pdf.extend_from_slice(b"\nendstream\nendobj\n%%EOF\n");
    let err = extract_pdf_primitives(&bomb_pdf).expect_err("must reject decompression bomb");
    assert!(
        matches!(err, CaptureError::DecompressionBomb(_)),
        "expected DecompressionBomb, got {err:?}"
    );

    // 2. End-to-end structure capture latency benchmark (release < 50 ms).
    let style = acs_style();
    let mut fonts = FontRegistry::new();
    let scene = build_heterocycle_nitrile_scene();
    let display = compile_scene(&scene, &style, &mut fonts, LayoutOptions::default()).expect("compile");
    let svg = render_svg(
        &display,
        &scene,
        &SvgOptions {
            outline_glyphs: false,
            embed_scene_metadata: false,
            background_white: false,
        },
    )
    .expect("svg");
    let pdf = strip_pdf_scene_metadata(&render_pdf_1_4(&display, &scene).expect("pdf"));

    let t0 = Instant::now();
    let _ = reconstruct_structure_from_svg(&svg).expect("svg bench");
    let svg_ms = t0.elapsed().as_secs_f64() * 1000.0;

    let t1 = Instant::now();
    let _ = reconstruct_structure_from_pdf(&pdf).expect("pdf bench");
    let pdf_ms = t1.elapsed().as_secs_f64() * 1000.0;

    println!("[BENCH] Structure capture: SVG={svg_ms:.3} ms, PDF={pdf_ms:.3} ms");
    if !cfg!(debug_assertions) {
        assert!(svg_ms < 50.0, "SVG structure capture exceeded 50 ms: {svg_ms:.2} ms");
        assert!(pdf_ms < 50.0, "PDF structure capture exceeded 50 ms: {pdf_ms:.2} ms");
    }
}

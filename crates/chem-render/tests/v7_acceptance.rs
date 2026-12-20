//! V7 acceptance checks for `chem-layout` + `chem-render`, written to be
//! independent of the code under test:
//!
//! * Ink overlap is re-derived from the raw glyph outlines (control-point hulls, a superset of
//!   the painted ink) and every stroke's half width, using geometry implemented in this file,
//!   not the library's clipper or its `count_bond_label_overlaps`.
//! * PDF structure is checked by walking the classic `xref` table byte offsets.
//! * PNG pixel size is checked from `IHDR` against `ceil(width_pt * 600 / 72)`.
//! * Scene metadata must equal the ORIGINAL `SceneGraph` (struct and canonical JSON), not a
//!   re-parsed copy.
//!
//! RDKit-backed molecules are skipped when `libchem_rdkit` is unavailable unless
//! `BONDSMITH_REQUIRE_RDKIT=1` is set.

use std::path::PathBuf;
use std::time::Instant;

use chem_layout::{
    DisplayScene, FontRegistry, LayoutOptions, LineCap, PathVerb, compile_scene,
    decode_bsds_binary, encode_bsds_binary, invert_formula_rtl, median_bond_length_pt,
    scene_from_molecule_2d,
};
use chem_model::{
    AtomId, BondId, BondOrder, BondStereo, JournalStyle, MAX_PREVIEW_SVG_BYTES, SceneAtom,
    SceneBond, SceneGraph, SuperatomGroup, SuperatomId, SuperatomSubgraph, load_styles_dir,
    to_canonical_json_string,
};
use chem_rdkit_bridge::RdkitBridge;
use chem_render::{
    DPI_600_PIXELS_PER_METER, SvgOptions, extract_scene_from_pdf, extract_scene_from_png,
    extract_scene_from_svg, read_png_phys_dpi, render_bundle, render_preview_svg, render_svg,
};

fn acs_style() -> JournalStyle {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    load_styles_dir(&root.join("styles")).expect("load styles")["acs_journal_14_4pt"].clone()
}

fn rdkit() -> Option<RdkitBridge> {
    match RdkitBridge::discover() {
        Ok(b) => Some(b),
        Err(e) => {
            assert!(
                std::env::var("BONDSMITH_REQUIRE_RDKIT").as_deref() != Ok("1"),
                "BONDSMITH_REQUIRE_RDKIT=1 but libchem_rdkit is unavailable: {e}"
            );
            eprintln!("SKIPPED RDKit molecules (libchem_rdkit unavailable): {e}");
            None
        }
    }
}

// ---------------------------------------------------------------------------------------------
// Independent geometry (deliberately not chem_layout::geom).
// ---------------------------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
struct Bx {
    x0: f64,
    y0: f64,
    x1: f64,
    y1: f64,
}

fn dist_point_seg(px: f64, py: f64, ax: f64, ay: f64, bx: f64, by: f64) -> f64 {
    let (dx, dy) = (bx - ax, by - ay);
    let l2 = dx * dx + dy * dy;
    let t = if l2 == 0.0 {
        0.0
    } else {
        (((px - ax) * dx + (py - ay) * dy) / l2).clamp(0.0, 1.0)
    };
    (px - (ax + t * dx)).hypot(py - (ay + t * dy))
}

fn segs_cross(a: [f64; 4], b: [f64; 4]) -> bool {
    let o = |px: f64, py: f64, qx: f64, qy: f64, rx: f64, ry: f64| {
        ((qx - px) * (ry - py) - (qy - py) * (rx - px)).signum()
    };
    let d1 = o(b[0], b[1], b[2], b[3], a[0], a[1]);
    let d2 = o(b[0], b[1], b[2], b[3], a[2], a[3]);
    let d3 = o(a[0], a[1], a[2], a[3], b[0], b[1]);
    let d4 = o(a[0], a[1], a[2], a[3], b[2], b[3]);
    d1 * d2 < 0.0 && d3 * d4 < 0.0
}

fn box_edges(b: Bx) -> [[f64; 4]; 4] {
    [
        [b.x0, b.y0, b.x1, b.y0],
        [b.x1, b.y0, b.x1, b.y1],
        [b.x1, b.y1, b.x0, b.y1],
        [b.x0, b.y1, b.x0, b.y0],
    ]
}

fn inside(b: Bx, x: f64, y: f64) -> bool {
    x >= b.x0 && x <= b.x1 && y >= b.y0 && y <= b.y1
}

/// Distance between a segment and a box (0 if they touch or intersect).
fn dist_seg_box(s: [f64; 4], b: Bx) -> f64 {
    if inside(b, s[0], s[1]) || inside(b, s[2], s[3]) {
        return 0.0;
    }
    let mut best = f64::INFINITY;
    for e in box_edges(b) {
        if segs_cross(s, e) {
            return 0.0;
        }
        best = best
            .min(dist_point_seg(s[0], s[1], e[0], e[1], e[2], e[3]))
            .min(dist_point_seg(s[2], s[3], e[0], e[1], e[2], e[3]))
            .min(dist_point_seg(e[0], e[1], s[0], s[1], s[2], s[3]));
    }
    best
}

fn poly_hits_box(pts: &[[f32; 2]], b: Bx) -> bool {
    let p: Vec<(f64, f64)> = pts
        .iter()
        .map(|q| (f64::from(q[0]), f64::from(q[1])))
        .collect();
    if p.iter().any(|&(x, y)| inside(b, x, y)) {
        return true;
    }
    let n = p.len();
    for i in 0..n {
        let s = [p[i].0, p[i].1, p[(i + 1) % n].0, p[(i + 1) % n].1];
        if dist_seg_box(s, b) == 0.0 {
            return true;
        }
    }
    // Box fully inside polygon (crossing-number test on the box center).
    let (cx, cy) = ((b.x0 + b.x1) * 0.5, (b.y0 + b.y1) * 0.5);
    let mut c = false;
    for i in 0..n {
        let (a, bb) = (p[i], p[(i + n - 1) % n]);
        if (a.1 > cy) != (bb.1 > cy) && cx < (bb.0 - a.0) * (cy - a.1) / (bb.1 - a.1) + a.0 {
            c = !c;
        }
    }
    c
}

/// Per-glyph ink hulls: bounding box of every outline point (on-curve and control points), a
/// conservative superset of the painted glyph ink.
fn glyph_ink_boxes(d: &DisplayScene) -> Vec<Bx> {
    d.glyph_outlines
        .iter()
        .filter_map(|g| {
            let mut b = Bx {
                x0: f64::INFINITY,
                y0: f64::INFINITY,
                x1: f64::NEG_INFINITY,
                y1: f64::NEG_INFINITY,
            };
            let mut add = |p: [f32; 2]| {
                b.x0 = b.x0.min(f64::from(p[0]));
                b.y0 = b.y0.min(f64::from(p[1]));
                b.x1 = b.x1.max(f64::from(p[0]));
                b.y1 = b.y1.max(f64::from(p[1]));
            };
            for v in &g.verbs {
                match *v {
                    PathVerb::MoveTo(p) | PathVerb::LineTo(p) => add(p),
                    PathVerb::QuadTo(c, p) => {
                        add(c);
                        add(p);
                    }
                    PathVerb::CurveTo(c1, c2, p) => {
                        add(c1);
                        add(c2);
                        add(p);
                    }
                    PathVerb::Close => {}
                }
            }
            (b.x0 <= b.x1).then_some(b)
        })
        .collect()
}

/// Counts painted bond ink (strokes widened by half width, filled wedges) touching any glyph
/// ink, over ALL labels (incident or not). Also returns the minimum stroke-edge clearance.
fn independent_overlaps(d: &DisplayScene) -> (usize, f64) {
    let glyphs = glyph_ink_boxes(d);
    let mut n = 0;
    let mut min_clear = f64::INFINITY;
    for g in &glyphs {
        for l in &d.lines {
            let s = [
                f64::from(l.x1),
                f64::from(l.y1),
                f64::from(l.x2),
                f64::from(l.y2),
            ];
            let clear = dist_seg_box(s, *g) - f64::from(l.width_pt) * 0.5;
            min_clear = min_clear.min(clear);
            if clear < 0.0 {
                n += 1;
            }
        }
        for p in &d.polygons {
            if poly_hits_box(&p.points, *g) {
                n += 1;
            }
        }
    }
    (n, min_clear)
}

// ---------------------------------------------------------------------------------------------
// Independent PDF / PNG structure checks.
// ---------------------------------------------------------------------------------------------

/// Validates a classic (PDF 1.4) cross-reference table: `startxref` points at `xref`, and every
/// in-use entry's byte offset points at `<num> <gen> obj`. Returns the number of objects.
fn validate_pdf_xref(pdf: &[u8]) -> usize {
    let text = String::from_utf8_lossy(pdf);
    assert!(text.trim_end().ends_with("%%EOF"), "PDF must end with %%EOF");
    let sx = text.rfind("startxref").expect("startxref");
    let off: usize = text[sx + 9..]
        .split_whitespace()
        .next()
        .expect("startxref offset")
        .parse()
        .expect("numeric startxref");
    assert!(
        pdf[off..].starts_with(b"xref"),
        "startxref must point at a classic xref table (no xref streams in PDF 1.4)"
    );
    let tail = String::from_utf8_lossy(&pdf[off..]);
    let mut lines = tail.lines().skip(1);
    let header = lines.next().expect("xref subsection header");
    let mut hp = header.split_whitespace();
    let first: usize = hp.next().unwrap().parse().unwrap();
    let count: usize = hp.next().unwrap().parse().unwrap();
    let mut in_use = 0;
    for (i, entry) in lines.take(count).enumerate() {
        let f: Vec<&str> = entry.split_whitespace().collect();
        assert_eq!(f.len(), 3, "malformed xref entry `{entry}`");
        if f[2] == "n" {
            let o: usize = f[0].parse().unwrap();
            let gen_no: usize = f[1].parse().unwrap();
            let expect = format!("{} {gen_no} obj", first + i);
            assert!(
                pdf[o..].starts_with(expect.as_bytes()),
                "xref entry {} points at offset {o}, which is not `{expect}`",
                first + i
            );
            in_use += 1;
        }
    }
    assert!(text.contains("trailer"), "PDF must have a trailer dictionary");
    in_use
}

fn png_ihdr_size(png: &[u8]) -> (u32, u32) {
    assert_eq!(&png[0..8], b"\x89PNG\r\n\x1a\n");
    assert_eq!(&png[12..16], b"IHDR");
    (
        u32::from_be_bytes(png[16..20].try_into().unwrap()),
        u32::from_be_bytes(png[20..24].try_into().unwrap()),
    )
}

/// Walks every chunk verifying CRC32 and returns chunk types in order.
fn png_chunks(png: &[u8]) -> Vec<String> {
    let mut out = Vec::new();
    let mut i = 8;
    while i + 12 <= png.len() {
        let len = u32::from_be_bytes(png[i..i + 4].try_into().unwrap()) as usize;
        let ty = &png[i + 4..i + 8];
        let crc = u32::from_be_bytes(png[i + 8 + len..i + 12 + len].try_into().unwrap());
        assert_eq!(
            crc32fast::hash(&png[i + 4..i + 8 + len]),
            crc,
            "bad CRC on {}",
            String::from_utf8_lossy(ty)
        );
        out.push(String::from_utf8_lossy(ty).into_owned());
        i += 12 + len;
    }
    out
}

// ---------------------------------------------------------------------------------------------
// Fixtures.
// ---------------------------------------------------------------------------------------------

fn benzene() -> SceneGraph {
    let mut g = SceneGraph::new("acs_journal_14_4pt");
    let l = 14.4_f64;
    for i in 0..6u64 {
        let a = std::f64::consts::FRAC_PI_3 * i as f64 + std::f64::consts::FRAC_PI_6;
        g.atoms
            .push(SceneAtom::new(AtomId(i + 1), "C", l * a.cos(), l * a.sin()));
    }
    for i in 0..6u64 {
        let order = if i % 2 == 0 {
            BondOrder::Double
        } else {
            BondOrder::Single
        };
        g.bonds.push(SceneBond::new(
            BondId(i + 1),
            AtomId(i + 1),
            AtomId((i + 1) % 6 + 1),
            order,
        ));
    }
    g
}

/// Cyclohexane chair-free 2D drawing with a solid wedge to `OH` (left, RTL) and a hashed
/// wedge to a methyl, plus `–COOH` attached from the right (must render `HO2C`).
fn cyclohexane_with_wedges_and_superatoms() -> SceneGraph {
    let mut g = SceneGraph::new("acs_journal_14_4pt");
    let l = 14.4_f64;
    for i in 0..6u64 {
        let a = std::f64::consts::FRAC_PI_3 * i as f64;
        g.atoms
            .push(SceneAtom::new(AtomId(i + 1), "C", l * a.cos(), l * a.sin()));
        g.bonds.push(SceneBond::new(
            BondId(i + 1),
            AtomId(i + 1),
            AtomId((i + 1) % 6 + 1),
            BondOrder::Single,
        ));
    }
    // Atom 4 is at (-14.4, 0): solid wedge to an O on the far left (bond arrives from right).
    let mut o = SceneAtom::new(AtomId(7), "O", -28.8, 0.0);
    o.implicit_h = 1;
    g.atoms.push(o);
    let mut w = SceneBond::new(BondId(7), AtomId(4), AtomId(7), BondOrder::Single);
    w.stereo = BondStereo::SolidWedge;
    g.bonds.push(w);
    // Atom 2 at (7.2, 12.47): hashed wedge up to a methyl carbon.
    g.atoms.push(SceneAtom::new(AtomId(8), "C", 7.2, 26.87));
    let mut h = SceneBond::new(BondId(8), AtomId(2), AtomId(8), BondOrder::Single);
    h.stereo = BondStereo::HashedWedge;
    g.bonds.push(h);
    // Atom 1 at (14.4, 0): -COOH collapsed superatom to the right (LTR).
    g.atoms.push(SceneAtom::new(AtomId(9), "*", 28.8, 0.0));
    g.bonds
        .push(SceneBond::new(BondId(9), AtomId(1), AtomId(9), BondOrder::Single));
    // Second -COOH on atom 5 attached to the LEFT of the ring (RTL -> HO2C).
    g.atoms.push(SceneAtom::new(AtomId(10), "*", -21.6, -24.94));
    g.bonds
        .push(SceneBond::new(BondId(10), AtomId(5), AtomId(10), BondOrder::Single));
    for (sid, attach) in [(1u64, 9u64), (2, 10)] {
        g.superatoms.push(SuperatomGroup {
            id: SuperatomId(sid),
            attachment_atom: AtomId(attach),
            display_formula: "COOH".to_owned(),
            collapsed: true,
            auto_rtl: true,
            internal_subgraph: SuperatomSubgraph {
                atoms: vec![SceneAtom::new(AtomId(100 + sid), "C", 0.0, 0.0)],
                bonds: vec![],
                internal_attachment_atom: AtomId(100 + sid),
            },
        });
    }
    g
}

const RDKIT_CASES: &[(&str, &str)] = &[
    ("Benzene", "c1ccccc1"),
    ("Aspirin", "CC(=O)Oc1ccccc1C(=O)O"),
    ("Ibuprofen", "CC(C)Cc1ccc(C(C)C(=O)O)cc1"),
    ("Caffeine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
    ("Cyclohexane wedges", "C[C@H]1CC[C@@H](O)CC1"),
    (
        "Paclitaxel",
        "CC1=C2[C@@]([C@]([C@H]([C@@H]3[C@]4([C@H](OC4)C[C@@H]([C@]3(C(=O)[C@@H]2OC(=O)C)C)O)OC(=O)C)OC(=O)c5ccccc5)(C[C@@H]1OC(=O)[C@H](O)[C@@H](NC(=O)c6ccccc6)c7ccccc7)O)(C)C",
    ),
];

// ---------------------------------------------------------------------------------------------
// Full pipeline check shared by every molecule.
// ---------------------------------------------------------------------------------------------

fn check_full_pipeline(name: &str, scene: &SceneGraph, style: &JournalStyle, fonts: &mut FontRegistry) {
    let t0 = Instant::now();
    let display = compile_scene(scene, style, fonts, LayoutOptions::default())
        .unwrap_or_else(|e| panic!("{name}: compile_scene: {e}"));
    let t_layout = t0.elapsed();

    // Median bond length from atom centers.
    let median = median_bond_length_pt(scene).expect("median");
    assert!((median - 14.4).abs() < 0.01, "{name}: median bond {median} pt");

    // Zero ink overlap, independent check.
    let (overlaps, min_clear) = independent_overlaps(&display);
    assert_eq!(overlaps, 0, "{name}: {overlaps} bond/label ink overlaps (independent check)");
    assert_eq!(display.count_bond_label_overlaps(), 0, "{name}: library lint disagrees");

    // BSDS exact round-trip of every wire field.
    let bsds = encode_bsds_binary(&display);
    assert_eq!(&bsds[0..4], &0x4253_4453_u32.to_le_bytes());
    let dec = decode_bsds_binary(&bsds).expect("decode BSDS");
    assert_eq!(dec.flags, display.flags, "{name}: BSDS flags");
    assert_eq!(dec.bounds, display.bounds, "{name}: BSDS bounds");
    assert_eq!(dec.lines, display.lines, "{name}: BSDS lines");
    assert_eq!(dec.polygons, display.polygons, "{name}: BSDS polygons");
    assert_eq!(dec.glyph_runs, display.glyph_runs, "{name}: BSDS glyph runs");
    assert_eq!(dec.hit_entries, display.hit_entries, "{name}: BSDS hit entries");
    assert_eq!(encode_bsds_binary_from_decoded(&display, &dec), bsds, "{name}: re-encode");

    let t1 = Instant::now();
    let bundle = render_bundle(scene, style, fonts).expect("render_bundle");
    let t_render = t1.elapsed();
    let canonical = to_canonical_json_string(scene).unwrap();

    // PDF 1.4.
    assert!(bundle.pdf_1_4.starts_with(b"%PDF-1.4"), "{name}: PDF header");
    let objs = validate_pdf_xref(&bundle.pdf_1_4);
    let pdf_scene = extract_scene_from_pdf(&bundle.pdf_1_4).unwrap().expect("PDF scene");
    assert_eq!(&pdf_scene, scene, "{name}: PDF scene != original");
    assert_eq!(to_canonical_json_string(&pdf_scene).unwrap(), canonical);

    // SVG.
    let svg = std::str::from_utf8(&bundle.svg).unwrap();
    let w_pt = display.bounds.width().max(10.0);
    let h_pt = display.bounds.height().max(10.0);
    assert!(
        svg.contains(&format!("width=\"{w_pt:.2}pt\" height=\"{h_pt:.2}pt\"")),
        "{name}: SVG pt dimensions"
    );
    assert!(svg.contains(&format!("viewBox=\"0 0 {w_pt:.2} {h_pt:.2}\"")));
    assert!(svg.contains("<metadata><bondsmith:scene xmlns:bondsmith=\"https://bioforhumanity.org/bondsmith/scene/1\">{"));
    let svg_scene = extract_scene_from_svg(svg).unwrap().expect("SVG scene");
    assert_eq!(&svg_scene, scene, "{name}: SVG scene != original");
    assert_eq!(to_canonical_json_string(&svg_scene).unwrap(), canonical);
    let editable = render_svg(
        &display,
        scene,
        &SvgOptions {
            outline_glyphs: false,
            embed_scene_metadata: true,
            background_white: false,
        },
    )
    .unwrap();
    if !display.glyph_runs.is_empty() {
        assert!(editable.contains("<text "), "{name}: editable text mode");
    }

    let preview = render_preview_svg(scene, style, fonts).unwrap();
    assert!(preview.len() < MAX_PREVIEW_SVG_BYTES, "{name}: preview {} B", preview.len());

    // PNG 600 DPI.
    let png = &bundle.png_600dpi;
    let chunks = png_chunks(png);
    let first_idat = chunks.iter().position(|c| c == "IDAT").expect("IDAT");
    let phys_idx: Vec<usize> = chunks
        .iter()
        .enumerate()
        .filter(|(_, c)| *c == "pHYs")
        .map(|(i, _)| i)
        .collect();
    assert_eq!(phys_idx.len(), 1, "{name}: exactly one pHYs");
    assert!(phys_idx[0] < first_idat, "{name}: pHYs must precede IDAT");
    assert!(chunks.iter().any(|c| c == "iTXt"), "{name}: iTXt present");
    assert_eq!(
        read_png_phys_dpi(png).unwrap(),
        Some((DPI_600_PIXELS_PER_METER, DPI_600_PIXELS_PER_METER, 1))
    );
    assert_eq!(DPI_600_PIXELS_PER_METER, 23_622);
    let dpi = (f64::from(DPI_600_PIXELS_PER_METER) * 0.0254).round();
    assert_eq!(dpi, 600.0);
    let (pw, ph) = png_ihdr_size(png);
    let exp_w = (f64::from(w_pt) * 600.0 / 72.0).ceil() as u32;
    let exp_h = (f64::from(h_pt) * 600.0 / 72.0).ceil() as u32;
    assert!(
        pw.abs_diff(exp_w) <= 1 && ph.abs_diff(exp_h) <= 1,
        "{name}: PNG {pw}x{ph} px but {w_pt}x{h_pt} pt at 600 DPI needs {exp_w}x{exp_h}"
    );
    let png_scene = extract_scene_from_png(png).unwrap().expect("PNG scene");
    assert_eq!(&png_scene, scene, "{name}: PNG scene != original");
    assert_eq!(to_canonical_json_string(&png_scene).unwrap(), canonical);

    eprintln!(
        "V7 {name:<20} atoms={:>3} bonds={:>3} lines={:>4} polys={:>3} glyphs={:>3} min_clear={:.3}pt | layout {:>6.2} ms, full bundle {:>7.2} ms | PDF {:>6} B ({objs} objs) SVG {:>6} B preview {:>6} B PNG {:>7} B {pw}x{ph}px BSDS {:>6} B",
        scene.atoms.len(),
        scene.bonds.len(),
        display.lines.len(),
        display.polygons.len(),
        display.glyph_outlines.len(),
        min_clear,
        t_layout.as_secs_f64() * 1e3,
        t_render.as_secs_f64() * 1e3,
        bundle.pdf_1_4.len(),
        bundle.svg.len(),
        preview.len(),
        png.len(),
        bsds.len(),
    );
}

/// Re-encodes the decoded wire projection by splicing it into a copy of the original scene,
/// proving decode -> encode is byte-identical.
fn encode_bsds_binary_from_decoded(
    original: &DisplayScene,
    dec: &chem_layout::DecodedBsds,
) -> Vec<u8> {
    let mut copy = original.clone();
    copy.flags = dec.flags;
    copy.bounds = dec.bounds;
    copy.lines = dec.lines.clone();
    copy.polygons = dec.polygons.clone();
    copy.glyph_runs = dec.glyph_runs.clone();
    copy.hit_entries = dec.hit_entries.clone();
    encode_bsds_binary(&copy)
}

// ---------------------------------------------------------------------------------------------
// Tests.
// ---------------------------------------------------------------------------------------------

#[test]
fn rtl_condensed_labels_follow_spec() {
    for (ltr, rtl) in [
        ("OH", "HO"),
        ("NH2", "H2N"),
        ("NHBoc", "BocHN"),
        ("CO2Me", "MeO2C"),
        ("CH2OH", "HOH2C"),
        ("COOH", "HO2C"),
        ("NO2", "O2N"),
    ] {
        assert_eq!(invert_formula_rtl(ltr), rtl, "-{ltr} attached from the right");
    }
}

#[test]
fn hand_built_fixtures_pass_full_pipeline() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();
    check_full_pipeline("Benzene (hand)", &benzene(), &style, &mut fonts);
    let cyc = cyclohexane_with_wedges_and_superatoms();
    check_full_pipeline("Cyclohexane wedges", &cyc, &style, &mut fonts);

    let d = compile_scene(&cyc, &style, &mut fonts, LayoutOptions::default()).unwrap();
    // Exactly one solid wedge polygon with 4 vertices, widening toward the end atom.
    assert_eq!(d.polygons.len(), 1);
    let p = &d.polygons[0].points;
    assert_eq!(p.len(), 4, "tapered 4-vertex solid wedge");
    let w = |a: [f32; 2], b: [f32; 2]| (a[0] - b[0]).hypot(a[1] - b[1]);
    let (wa, wb) = (w(p[0], p[3]).min(w(p[1], p[2])), w(p[0], p[3]).max(w(p[1], p[2])));
    assert!(wa < wb, "wedge must taper ({wa} vs {wb})");
    assert!(wb <= 2.0 + 1e-3, "wide end <= bold width 2.00 pt, got {wb}");
    // Hashed wedge: >= 3 butt-capped bars.
    let butt = d.lines.iter().filter(|l| l.cap == LineCap::Butt).count();
    assert!(butt >= 3, "hashed wedge bars (butt caps), got {butt}");
    // RTL/LTR labels: -COOH on the right reads COOH, on the left reads HO2C.
    let texts: Vec<&str> = d.glyph_runs.iter().map(|r| r.text.as_str()).collect();
    let joined = texts.join("");
    assert!(joined.contains("HO") && joined.contains("2C"), "RTL HO2C in {texts:?}");
    assert!(joined.contains("COOH"), "LTR COOH in {texts:?}");
    assert!(joined.contains("HO"), "RTL HO in {texts:?}");
}

#[test]
fn display_space_is_y_down() {
    let style = acs_style();
    let mut fonts = FontRegistry::new();
    let mut g = SceneGraph::new("acs_journal_14_4pt");
    g.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    g.atoms.push(SceneAtom::new(AtomId(2), "C", 0.0, 14.4)); // higher in model space (y-up)
    g.bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));
    let d = compile_scene(&g, &style, &mut fonts, LayoutOptions::default()).unwrap();
    let y = |id: &str| {
        d.hit_entries
            .iter()
            .find(|h| h.id == id)
            .map(|h| h.anchor_y)
            .unwrap()
    };
    assert!(y("a_2") < y("a_1"), "model +y must map to display -y");
    // Plain unlabeled bond keeps its exact 14.4 pt length.
    let l = &d.lines[0];
    let len = (l.x2 - l.x1).hypot(l.y2 - l.y1);
    assert!((len - 14.4).abs() < 1e-4, "rendered bond length {len}");
}

#[test]
fn rdkit_molecules_pass_full_pipeline() {
    let Some(rd) = rdkit() else { return };
    let style = acs_style();
    let mut fonts = FontRegistry::new();
    for (name, smiles) in RDKIT_CASES {
        let mol = rd.from_smiles(smiles).unwrap_or_else(|e| panic!("{name}: {e}"));
        let scene = scene_from_molecule_2d(&mol, &style);
        check_full_pipeline(name, &scene, &style, &mut fonts);
        if *name == "Paclitaxel" || *name == "Cyclohexane wedges" {
            let d = compile_scene(&scene, &style, &mut fonts, LayoutOptions::default()).unwrap();
            let wedges = d.polygons.len() + d.lines.iter().filter(|l| l.cap == LineCap::Butt).count();
            assert!(wedges > 0, "{name}: expected stereo wedges");
        }
    }
}

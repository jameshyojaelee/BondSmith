//! Acceptance tests for the 2D NMR contour exporter (`spectrum2d`) and the multi-page Supporting
//! Information compiler (`si_pdf`).
//!
//! Scenes are built by hand so nothing here depends on (or is skipped without) RDKit. PDF checks
//! read the raw file structure and inflate the content streams instead of trusting library state.
//! The compiled documents are written to `CARGO_TARGET_TMPDIR` for visual inspection.

use std::io::Read as _;
use std::path::PathBuf;

use chem_layout::FontRegistry;
use chem_model::{
    AtomId, BondId, BondOrder, JournalStyle, SceneAtom, SceneBond, SceneGraph, load_styles_dir,
};
use chem_render::si_pdf::{
    SiCompoundEntry, SiJournalPreset, SupportingInfoDocument, compile_supporting_info_pdf,
};
use chem_render::spectrum2d::{
    ContourLevelPlot, CrossPeakLabel, Spectrum2DExperiment, Spectrum2DExportSpec,
    render_spectrum_2d_pdf, render_spectrum_2d_svg,
};
use chem_render::{
    SpectrumExportSpec, SpectrumInsetSpec, SpectrumIntegralMark, SpectrumPeakMark,
};
use resvg::usvg::roxmltree;

const POSITIVE: u32 = 0x1D4E_D8FF;
const NEGATIVE: u32 = 0xB91C_1CFF;

// ---------------------------------------------------------------------------------------------
// Fixtures.
// ---------------------------------------------------------------------------------------------

fn style(id: &str) -> JournalStyle {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    load_styles_dir(&root.join("config/styles")).expect("load styles")[id].clone()
}

/// 4-Substituted acetophenone; `sub` is the para substituent label.
fn acetophenone(sub: &str) -> SceneGraph {
    let mut scene = SceneGraph::default();
    let r = 14.4;
    let mut atom = |id: u64, element: &str, x: f64, y: f64| {
        scene.atoms.push(SceneAtom::new(AtomId(id), element, x, y));
    };
    for k in 0..6u32 {
        let a = (90.0 + 60.0 * f64::from(k)).to_radians();
        atom(u64::from(k) + 1, "C", r * a.cos(), r * a.sin());
    }
    let (dx, dy) = (r * 30f64.to_radians().cos(), r * 0.5);
    atom(7, sub, 0.0, 2.0 * r);
    atom(8, "C", 0.0, -2.0 * r);
    atom(9, "O", dx, -2.0 * r - dy);
    atom(10, "C", -dx, -2.0 * r - dy);
    if sub == "O" {
        atom(11, "C", dx, 2.0 * r + dy);
    }
    let mut bonds = vec![
        (1, 2, BondOrder::Double),
        (2, 3, BondOrder::Single),
        (3, 4, BondOrder::Double),
        (4, 5, BondOrder::Single),
        (5, 6, BondOrder::Double),
        (6, 1, BondOrder::Single),
        (1, 7, BondOrder::Single),
        (4, 8, BondOrder::Single),
        (8, 9, BondOrder::Double),
        (8, 10, BondOrder::Single),
    ];
    if sub == "O" {
        bonds.push((7, 11, BondOrder::Single));
    }
    for (id, (a, b, order)) in (1..).zip(bonds) {
        scene
            .bonds
            .push(SceneBond::new(BondId(id), AtomId(a), AtomId(b), order));
    }
    scene
}

fn lorentz(x: f64, x0: f64, gamma: f64, amp: f64) -> f64 {
    amp * gamma * gamma / ((x - x0).powi(2) + gamma * gamma)
}

fn trace(range: (f64, f64), lines: &[(f64, f64)], gamma: f64) -> Vec<(f64, f64)> {
    let n = 8192;
    (0..n)
        .map(|i| {
            let ppm = range.1 - (range.1 - range.0) * f64::from(i) / f64::from(n - 1);
            let y = lines.iter().map(|&(x0, a)| lorentz(ppm, x0, gamma, a)).sum();
            (ppm, y)
        })
        .collect()
}

fn spectrum_1d(
    title: &str,
    nucleus: &str,
    mhz: f64,
    range: (f64, f64),
    lines: &[(f64, f64)],
) -> SpectrumExportSpec {
    let (ppm_axis, intensity) = trace(range, lines, (range.1 - range.0) * 4e-4)
        .into_iter()
        .unzip();
    SpectrumExportSpec {
        title: title.to_owned(),
        nucleus: nucleus.to_owned(),
        spectrometer_mhz: mhz,
        solvent: Some("CDCl3".to_owned()),
        ppm_axis,
        intensity,
        ppm_min: range.0,
        ppm_max: range.1,
        peaks: lines
            .iter()
            .map(|&(ppm, intensity)| SpectrumPeakMark {
                ppm,
                intensity,
                label: None,
            })
            .collect(),
        width_pt: 480.0,
        height_pt: 220.0,
        ..SpectrumExportSpec::default()
    }
}

/// Elliptical contours as loose, shuffled segments, like marching squares would emit them.
fn contour_levels(peaks: &[(f64, f64, bool)], rf2: f64, rf1: f64) -> Vec<ContourLevelPlot> {
    let mut levels = Vec::new();
    for is_positive in [true, false] {
        for k in 1..=5 {
            let scale = f64::from(k) / 5.0;
            let mut segments = Vec::new();
            for &(f2, f1, _) in peaks.iter().filter(|p| p.2 == is_positive) {
                let n = 40;
                let at = |i: i32| -> [f32; 2] {
                    let a = f64::from(i % n) / f64::from(n) * std::f64::consts::TAU;
                    [
                        (f2 + rf2 * scale * a.cos()) as f32,
                        (f1 + rf1 * scale * a.sin()) as f32,
                    ]
                };
                for i in 0..n {
                    let j = (i * 17) % n; // visit out of order
                    let (p, q) = (at(j), at(j + 1));
                    segments.push([p[0], p[1], q[0], q[1]]);
                }
            }
            if !segments.is_empty() {
                levels.push(ContourLevelPlot {
                    is_positive,
                    rgba: None,
                    segments,
                });
            }
        }
    }
    levels
}

fn hsqc_spec() -> Spectrum2DExportSpec {
    // (1H, 13C, positive phase)
    let peaks = [
        (7.93, 130.6, true),
        (6.93, 113.7, true),
        (3.87, 55.5, true),
        (2.55, 26.3, true),
        (1.60, 40.0, false),
    ];
    let f2: Vec<_> = peaks.iter().map(|p| (p.0, 1.0)).collect();
    let f1: Vec<_> = peaks.iter().map(|p| (p.1, 1.0)).collect();
    Spectrum2DExportSpec {
        title: "1a HSQC".to_owned(),
        experiment_type: Spectrum2DExperiment::Hsqc,
        f2_nucleus: "1H".to_owned(),
        f1_nucleus: "13C".to_owned(),
        f2_freq_mhz: 500.13,
        f1_freq_mhz: 125.76,
        solvent: Some("CDCl3".to_owned()),
        f2_min_ppm: 0.0,
        f2_max_ppm: 10.0,
        f1_min_ppm: 0.0,
        f1_max_ppm: 160.0,
        width_pt: 420.0,
        height_pt: 420.0,
        positive_color_rgba: POSITIVE,
        negative_color_rgba: NEGATIVE,
        levels: contour_levels(&peaks, 0.18, 2.6),
        f2_projection: Some(trace((0.0, 10.0), &f2, 0.01)),
        f1_projection: Some(trace((0.0, 160.0), &f1, 0.2)),
        cross_peaks: peaks
            .iter()
            .enumerate()
            .map(|(i, p)| CrossPeakLabel {
                f2_ppm: p.0,
                f1_ppm: p.1,
                label: format!("H{}/C{}", i + 1, i + 1),
            })
            .collect(),
    }
}

fn cosy_spec() -> Spectrum2DExportSpec {
    let shifts = [7.86, 7.26, 2.58, 2.41];
    let mut peaks: Vec<(f64, f64, bool)> = shifts.iter().map(|&s| (s, s, true)).collect();
    peaks.extend([(7.86, 7.26, true), (7.26, 7.86, true)]);
    let lines: Vec<_> = shifts.iter().map(|&s| (s, 1.0)).collect();
    let projection = trace((0.0, 10.0), &lines, 0.01);
    Spectrum2DExportSpec {
        title: "1c COSY".to_owned(),
        experiment_type: Spectrum2DExperiment::Cosy,
        f1_nucleus: "1H".to_owned(),
        f1_freq_mhz: 500.13,
        f1_max_ppm: 10.0,
        levels: contour_levels(&peaks, 0.14, 0.14),
        f2_projection: Some(projection.clone()),
        f1_projection: Some(projection),
        cross_peaks: Vec::new(),
        ..hsqc_spec()
    }
}

fn compounds() -> Vec<SiCompoundEntry> {
    let integral = |hi: f64, lo: f64, n_h: f64| SpectrumIntegralMark {
        ppm_high: hi,
        ppm_low: lo,
        n_h,
        label: None,
    };
    let mut h_1a = spectrum_1d(
        "1a",
        "1H",
        500.13,
        (0.0, 10.0),
        &[
            (7.94, 0.42),
            (7.92, 0.42),
            (6.94, 0.42),
            (6.92, 0.42),
            (3.87, 1.0),
            (2.55, 0.98),
        ],
    );
    h_1a.integrals = vec![
        integral(8.05, 7.80, 2.0),
        integral(7.05, 6.80, 2.0),
        integral(3.97, 3.77, 3.0),
        integral(2.65, 2.45, 3.0),
    ];
    h_1a.zoom_inset = Some(SpectrumInsetSpec {
        ppm_min: 6.8,
        ppm_max: 8.05,
        title: Some("Aromatic expansion".to_owned()),
        box_norm: Some([0.36, 0.04, 0.22, 0.44]),
    });
    let carbons = [
        (196.8, 0.35),
        (163.5, 0.35),
        (130.6, 1.0),
        (130.4, 0.4),
        (113.7, 1.0),
        (55.5, 0.7),
        (26.3, 0.7),
    ];
    let c_1a = spectrum_1d("1a", "13C", 125.76, (0.0, 220.0), &carbons);
    let dept = spectrum_1d(
        "1a DEPT-135",
        "13C",
        125.76,
        (0.0, 220.0),
        &[(130.6, 1.0), (113.7, 1.0), (55.5, 0.7), (26.3, 0.7)],
    );
    let h = |title: &str, lines: &[(f64, f64)]| {
        spectrum_1d(title, "1H", 500.13, (0.0, 10.0), lines)
    };

    let entry = |code: &str, name: &str, scene: SceneGraph| SiCompoundEntry {
        code: code.to_owned(),
        name: name.to_owned(),
        scene,
        style: style("acs_journal_14_4pt"),
        formula: String::new(),
        hrms_calcd: None,
        hrms_found: None,
        mp_c: None,
        rf: Some("0.35 (4:1 hexanes/EtOAc)".to_owned()),
        ir_cm1: None,
        experimental_paragraph: String::new(),
        spectra_1d: Vec::new(),
        spectra_2d: Vec::new(),
    };
    vec![
        SiCompoundEntry {
            formula: "C9H11O2+".to_owned(),
            hrms_calcd: Some(151.0754),
            hrms_found: Some(151.0750),
            mp_c: Some("36–38".to_owned()),
            ir_cm1: Some("3005, 2965, 1675, 1600, 1510, 1255, 1170, 1025, 835".to_owned()),
            experimental_paragraph: "To a flame-dried flask was added anisole (1.08 g, 10.0 mmol) \
                in CH₂Cl₂ (20 mL), and the solution was cooled to 0 °C. White solid (1.29 g, \
                86%). ^{1}H NMR (500 MHz, CDCl_{3}) δ 7.93 (d, *J* = 8.9 Hz, 2H), 6.93 (d, *J* = \
                8.9 Hz, 2H), 3.87 (s, 3H), 2.55 (s, 3H). ^{13}C NMR (126 MHz, CDCl_{3}) δ 196.8, \
                163.5, 130.6, 130.4, 113.7, 55.5, 26.3."
                .to_owned(),
            spectra_1d: vec![h_1a, c_1a, dept],
            spectra_2d: vec![hsqc_spec()],
            ..entry("1a", "1-(4-Methoxyphenyl)ethan-1-one", acetophenone("O"))
        },
        SiCompoundEntry {
            formula: "C8H8ClO+".to_owned(),
            hrms_calcd: Some(155.0258),
            hrms_found: Some(155.0261),
            experimental_paragraph: "Colorless oil (1.31 g, 85%).".to_owned(),
            spectra_1d: vec![h("1b", &[(7.89, 0.5), (7.43, 0.5), (2.59, 1.0)])],
            ..entry("1b", "1-(4-Chlorophenyl)ethan-1-one", acetophenone("Cl"))
        },
        SiCompoundEntry {
            formula: "C9H11O+".to_owned(),
            hrms_calcd: Some(135.0804),
            experimental_paragraph: "Colorless oil (1.21 g, 90%).".to_owned(),
            spectra_1d: vec![h("1c", &[(7.86, 0.5), (7.26, 0.5), (2.58, 1.0), (2.41, 1.0)])],
            spectra_2d: vec![cosy_spec()],
            ..entry("1c", "1-(4-Methylphenyl)ethan-1-one", acetophenone("C"))
        },
    ]
}

fn document(compounds: Vec<SiCompoundEntry>) -> SupportingInfoDocument {
    SupportingInfoDocument {
        manuscript_title: "Acylation of Electron-Rich Arenes under Mild Conditions".to_owned(),
        authors: vec!["Ada Example".to_owned(), "Ben Sample".to_owned()],
        journal: SiJournalPreset::JacsAcs,
        include_toc: true,
        include_hrms_summary_table: true,
        compounds,
    }
}

// ---------------------------------------------------------------------------------------------
// Independent PDF inspection.
// ---------------------------------------------------------------------------------------------

fn find(hay: &[u8], needle: &[u8]) -> Option<usize> {
    hay.windows(needle.len()).position(|w| w == needle)
}

/// File text with optional PDF whitespace before `/`, `[` and `(` removed.
fn compact(pdf: &[u8]) -> String {
    String::from_utf8_lossy(pdf)
        .replace(" /", "/")
        .replace(" [", "[")
        .replace(" (", "(")
}

/// Page count from the page-tree root, cross-checked against the number of page objects.
fn page_count(pdf: &[u8]) -> usize {
    assert!(pdf.starts_with(b"%PDF-1.4"), "missing PDF 1.4 header");
    let tail = &pdf[pdf.len().saturating_sub(32)..];
    assert!(find(tail, b"%%EOF").is_some(), "missing %%EOF trailer");
    let text = compact(pdf);
    let tree: Vec<&str> = text
        .split("endobj")
        .filter(|obj| obj.contains("/Type/Pages"))
        .collect();
    assert_eq!(tree.len(), 1, "expected a flat page tree");
    let count: usize = tree[0]
        .split("/Count ")
        .nth(1)
        .and_then(|s| s.split(|c: char| !c.is_ascii_digit()).next())
        .and_then(|s| s.parse().ok())
        .expect("/Count in the page tree");
    let pages = text
        .match_indices("/Type/Page")
        .filter(|(i, m)| !text[i + m.len()..].starts_with(['s', 'L']))
        .count();
    assert_eq!(count, pages, "/Count disagrees with the page objects");
    count
}

/// All Flate content streams, inflated and concatenated.
fn content(pdf: &[u8]) -> String {
    let mut out = String::new();
    let mut rest = pdf;
    while let Some(at) = find(rest, b"stream\n") {
        let body = &rest[at + 7..];
        let end = find(body, b"endstream").expect("endstream");
        let mut text = Vec::new();
        if flate2::read::ZlibDecoder::new(&body[..end])
            .read_to_end(&mut text)
            .is_ok()
        {
            out.push_str(&String::from_utf8_lossy(&text));
            out.push('\n');
        }
        rest = &body[end + 9..];
    }
    out
}

fn save(name: &str, bytes: &[u8]) {
    let path = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(name);
    std::fs::write(&path, bytes).unwrap_or_else(|e| panic!("write {}: {e}", path.display()));
}

// ---------------------------------------------------------------------------------------------
// Independent SVG inspection.
// ---------------------------------------------------------------------------------------------

type Pt = (f64, f64);

fn group<'a>(doc: &'a roxmltree::Document<'a>, id: &str) -> roxmltree::Node<'a, 'a> {
    doc.descendants()
        .find(|n| n.attribute("id") == Some(id))
        .unwrap_or_else(|| panic!("missing group `{id}`"))
}

/// Subpaths of every `<path>` in a group (`M`/`L`/`Z` only).
fn subpaths(node: roxmltree::Node<'_, '_>) -> Vec<Vec<Pt>> {
    node.descendants()
        .filter_map(|n| n.attribute("d"))
        .flat_map(|d| d.split('M').filter(|s| !s.is_empty()))
        .map(|sub| {
            sub.trim_end_matches('Z')
                .split('L')
                .map(|p| {
                    let (x, y) = p.split_once(' ').expect("x y");
                    (x.parse().expect("x"), y.parse().expect("y"))
                })
                .collect()
        })
        .collect()
}

fn bounds(points: impl IntoIterator<Item = Pt>) -> [f64; 4] {
    points.into_iter().fold(
        [f64::MAX, f64::MAX, f64::MIN, f64::MIN],
        |[x0, y0, x1, y1], (x, y)| [x0.min(x), y0.min(y), x1.max(x), y1.max(y)],
    )
}

/// Plot border as `[x0, y0, x1, y1]`.
fn plot_box(doc: &roxmltree::Document<'_>) -> [f64; 4] {
    let rect = group(doc, "nmr2d-axes")
        .children()
        .find(|n| n.has_tag_name("rect"))
        .expect("plot border");
    let v = |name: &str| -> f64 { rect.attribute(name).expect(name).parse().expect(name) };
    [v("x"), v("y"), v("x") + v("width"), v("y") + v("height")]
}

// ---------------------------------------------------------------------------------------------
// 2D contour figure.
// ---------------------------------------------------------------------------------------------

#[test]
fn contour_svg_has_signed_contours_docked_projections_and_escaped_text() {
    let evil = r#"</text><script>alert("x")</script> & 'q'"#;
    let mut spec = hsqc_spec();
    spec.title = evil.to_owned();
    spec.solvent = Some("<b>CDCl3".to_owned());
    spec.cross_peaks[0].label = "<H&1>".to_owned();
    let svg = render_spectrum_2d_svg(&spec).expect("2D SVG");
    save("hsqc.svg", svg.as_bytes());

    assert!(svg.starts_with("<svg "));
    assert!(!svg.contains("<script") && !svg.contains("<b>"));
    let doc = roxmltree::Document::parse(&svg).expect("well-formed XML");
    let texts: Vec<String> = doc
        .descendants()
        .filter(|n| n.has_tag_name("text"))
        .map(|n| {
            n.descendants()
                .filter(|t| t.is_text())
                .filter_map(|t| t.text())
                .collect()
        })
        .collect();
    for expected in [
        evil,
        "<H&1>",
        "1H–13C HSQC (500/126 MHz, <b>CDCl3)",
        "1H Chemical Shift (ppm)",
        "13C Chemical Shift (ppm)",
    ] {
        assert!(texts.iter().any(|t| t == expected), "missing text `{expected}` in {texts:?}");
    }

    // Loose segments are joined: 5 levels x peaks closed loops, each with its sign's color.
    for (id, color, loops) in [
        ("nmr2d-contours-positive", "#1d4ed8", 5 * 4),
        ("nmr2d-contours-negative", "#b91c1c", 5),
    ] {
        let node = group(&doc, id);
        let paths: Vec<_> = node.children().filter(|n| n.has_tag_name("path")).collect();
        assert_eq!(paths.len(), 5, "{id}: one path per level");
        for p in &paths {
            assert_eq!(p.attribute("stroke"), Some(color));
            let d = p.attribute("d").expect("d");
            assert_eq!(d.matches('M').count(), d.matches('Z').count(), "{id}: open loop");
        }
        assert_eq!(subpaths(node).len(), loops, "{id}");
    }

    // Projections are docked outside the plot and span exactly its edges.
    let [x0, y0, x1, y1] = plot_box(&doc);
    let top = bounds(subpaths(group(&doc, "nmr2d-projection-f2")).concat());
    let left = bounds(subpaths(group(&doc, "nmr2d-projection-f1")).concat());
    assert!(top[3] < y0 && (top[0] - x0).abs() < 0.5 && (top[2] - x1).abs() < 0.5);
    assert!(left[2] < x0 && (left[1] - y0).abs() < 0.5 && (left[3] - y1).abs() < 0.5);

    // The figure is also accepted by a full SVG parser.
    resvg::usvg::Tree::from_str(
        &svg,
        &resvg::usvg::Options::default(),
        &resvg::usvg::Resolvers::default(),
    )
    .expect("usvg parses the figure");
}

#[test]
fn axes_descend_and_projections_line_up_with_their_contours() {
    let mut spec = hsqc_spec();
    let peak = (8.0, 120.0);
    spec.levels = contour_levels(&[(peak.0, peak.1, true)], 0.18, 2.6);
    spec.f2_projection = Some(trace((0.0, 10.0), &[(peak.0, 1.0)], 0.01));
    spec.f1_projection = Some(trace((0.0, 160.0), &[(peak.1, 1.0)], 0.2));
    spec.cross_peaks.truncate(1);
    spec.cross_peaks[0].f2_ppm = peak.0;
    spec.cross_peaks[0].f1_ppm = peak.1;
    let svg = render_spectrum_2d_svg(&spec).expect("2D SVG");
    let doc = roxmltree::Document::parse(&svg).expect("XML");

    // 8 of 10 ppm sits 20% from the left edge; 120 of 160 ppm sits 75% down.
    let [x0, y0, x1, y1] = plot_box(&doc);
    let want = (x0 + 0.2 * (x1 - x0), y0 + 0.75 * (y1 - y0));
    let near = |a: f64, b: f64| (a - b).abs() < 0.3;
    let c = bounds(subpaths(group(&doc, "nmr2d-contours-positive")).concat());
    assert!(near((c[0] + c[2]) / 2.0, want.0) && near((c[1] + c[3]) / 2.0, want.1));
    let m = bounds(subpaths(group(&doc, "nmr2d-peaks")).concat());
    assert!(near((m[0] + m[2]) / 2.0, want.0) && near((m[1] + m[3]) / 2.0, want.1));

    // The peak label sits next to its contours, not on top of them.
    let label = group(&doc, "nmr2d-peaks")
        .children()
        .find(|n| n.has_tag_name("text"))
        .expect("peak label");
    let at = |name: &str| -> f64 { label.attribute(name).expect(name).parse().expect(name) };
    assert!(at("x") > c[2] || at("y") < c[1], "label overlaps the contour box {c:?}");

    let f2 = subpaths(group(&doc, "nmr2d-projection-f2")).concat();
    let apex = f2.iter().min_by(|a, b| a.1.total_cmp(&b.1)).expect("apex");
    assert!(near(apex.0, want.0), "F2 projection apex {apex:?} vs {want:?}");
    let f1 = subpaths(group(&doc, "nmr2d-projection-f1")).concat();
    let apex = f1.iter().min_by(|a, b| a.0.total_cmp(&b.0)).expect("apex");
    assert!(near(apex.1, want.1), "F1 projection apex {apex:?} vs {want:?}");
}

#[test]
fn contours_are_clipped_and_bad_numbers_never_reach_the_output() {
    let mut spec = hsqc_spec();
    spec.levels = vec![ContourLevelPlot {
        is_positive: true,
        rgba: None,
        segments: vec![
            [f32::NAN, 1.0, 2.0, 3.0],
            [1.0, f32::INFINITY, 2.0, 3.0],
            [f32::MAX, f32::MAX, f32::MIN, f32::MIN],
            [50.0, 20.0, 60.0, 30.0],    // entirely outside
            [-900.0, 80.0, 900.0, 80.0], // crosses the whole plot
            [5.0, 80.0, 5.0, -5000.0],   // leaves through the top
        ],
    }];
    spec.f2_projection = Some(vec![(5.0, f64::NAN), (4.0, 1e308), (3.0, -1e308), (2.0, 0.0)]);
    spec.f1_projection = Some(vec![(50.0, 0.0), (60.0, 0.0)]);
    spec.cross_peaks.push(CrossPeakLabel {
        f2_ppm: f64::NAN,
        f1_ppm: 1.0,
        label: "nan-peak".to_owned(),
    });
    spec.cross_peaks.push(CrossPeakLabel {
        f2_ppm: 99.0,
        f1_ppm: 1.0,
        label: "outside".to_owned(),
    });
    let svg = render_spectrum_2d_svg(&spec).expect("2D SVG");
    assert!(!svg.contains("NaN") && !svg.contains("inf"));
    assert!(!svg.contains("nan-peak") && !svg.contains("outside"));
    let doc = roxmltree::Document::parse(&svg).expect("XML");
    let [x0, y0, x1, y1] = plot_box(&doc);
    let drawn = subpaths(group(&doc, "nmr2d-contours-positive"));
    let b = bounds(drawn.concat());
    assert!(b[0] >= x0 - 0.01 && b[1] >= y0 - 0.01 && b[2] <= x1 + 0.01 && b[3] <= y1 + 0.01);
    assert!((b[0] - x0).abs() < 0.02 && (b[2] - x1).abs() < 0.02 && (b[1] - y0).abs() < 0.02);
    assert!(render_spectrum_2d_pdf(&spec).is_ok());
}

#[test]
fn contour_pdf_is_single_page_pdf_1_4_with_outlined_text() {
    let spec = hsqc_spec();
    let pdf = render_spectrum_2d_pdf(&spec).expect("2D PDF");
    save("hsqc.pdf", &pdf);
    save("cosy.pdf", &render_spectrum_2d_pdf(&cosy_spec()).expect("COSY PDF"));
    assert_eq!(page_count(&pdf), 1);
    assert!(find(&pdf, b"/Font").is_none(), "text must be outlined");
    assert_eq!(pdf, render_spectrum_2d_pdf(&spec).expect("again"), "deterministic");

    // Removing one sign's contours must remove that sign's stroke color from the page.
    let drawn = content(&pdf);
    assert!(drawn.contains(" l\n") && drawn.contains("S\n"));
    let blue = "0.11372549 0.30588236 0.84705883";
    let red = "0.7254902 0.10980392 0.10980392";
    assert!(drawn.contains(blue) && drawn.contains(red), "both contour colors stroked");
    let mut positive_only = spec;
    positive_only.levels.retain(|l| l.is_positive);
    let drawn = content(&render_spectrum_2d_pdf(&positive_only).expect("PDF"));
    assert!(drawn.contains(blue) && !drawn.contains(red));
}

#[test]
fn every_experiment_type_and_size_renders_and_invalid_specs_are_rejected() {
    for experiment_type in [
        Spectrum2DExperiment::Cosy,
        Spectrum2DExperiment::Hsqc,
        Spectrum2DExperiment::Hmbc,
        Spectrum2DExperiment::Noesy,
        Spectrum2DExperiment::Roesy,
        Spectrum2DExperiment::Tocsy,
        Spectrum2DExperiment::Dosy,
    ] {
        for (width_pt, height_pt) in [(160.0, 140.0), (420.0, 420.0), (3000.0, 500.0)] {
            let mut spec = hsqc_spec();
            spec.experiment_type = experiment_type;
            (spec.width_pt, spec.height_pt) = (width_pt, height_pt);
            let svg = render_spectrum_2d_svg(&spec).expect("SVG");
            assert!(svg.contains(experiment_type.as_str()));
            assert!(render_spectrum_2d_pdf(&spec).is_ok());
        }
    }
    // Diffusion axes are not chemical shifts and need no F1 carrier frequency.
    let mut dosy = hsqc_spec();
    dosy.experiment_type = Spectrum2DExperiment::Dosy;
    dosy.f1_nucleus = "log D (m²/s)".to_owned();
    (dosy.f1_min_ppm, dosy.f1_max_ppm, dosy.f1_freq_mhz) = (-10.5, -8.5, 0.0);
    let svg = render_spectrum_2d_svg(&dosy).expect("DOSY SVG");
    assert!(svg.contains("log D (m") && svg.matches("Chemical Shift").count() == 1);

    let broken: [fn(&mut Spectrum2DExportSpec); 8] = [
        |s| s.width_pt = 10.0,
        |s| s.height_pt = f64::NAN,
        |s| (s.f2_min_ppm, s.f2_max_ppm) = (10.0, 0.0),
        |s| s.f1_max_ppm = f64::INFINITY,
        |s| (s.f1_min_ppm, s.f1_max_ppm) = (-1e308, 1e308),
        |s| s.f1_min_ppm = s.f1_max_ppm,
        |s| s.f2_freq_mhz = 0.0,
        |s| s.f1_freq_mhz = f64::NAN,
    ];
    for (i, edit) in broken.iter().enumerate() {
        let mut spec = hsqc_spec();
        edit(&mut spec);
        assert!(render_spectrum_2d_svg(&spec).is_err(), "case {i}");
        assert!(render_spectrum_2d_pdf(&spec).is_err(), "case {i}");
    }
}

// ---------------------------------------------------------------------------------------------
// Supporting Information document.
// ---------------------------------------------------------------------------------------------

#[test]
fn three_compound_si_is_multi_page_deterministic_pdf_1_4() {
    let doc = document(compounds());
    let mut fonts = FontRegistry::new();
    let pdf = compile_supporting_info_pdf(&doc, &mut fonts).expect("SI PDF");
    save("si_three_compounds.pdf", &pdf);

    // S1 contents, S2 HRMS table, S3 experimental, then 3 + 1 (1a), 1 (1b) and 1 + 1 (1c) plates.
    assert_eq!(page_count(&pdf), 3 + 7);
    assert!(find(&pdf, b"/Font").is_none(), "text must be outlined");
    // One internal link per contents row: 3 sections, 3 compounds, 7 plates.
    let text = compact(&pdf);
    assert_eq!(text.matches("/Subtype/Link").count(), 13);
    assert!(text.contains("/PageLabels"));

    let again = compile_supporting_info_pdf(&doc, &mut fonts).expect("same registry");
    let fresh = compile_supporting_info_pdf(&doc, &mut FontRegistry::new()).expect("fresh");
    assert_eq!(pdf, again, "same registry");
    assert_eq!(pdf, fresh, "fresh registry");

    // Optional sections really are optional.
    let mut short = doc.clone();
    short.include_hrms_summary_table = false;
    let pdf = compile_supporting_info_pdf(&short, &mut fonts).expect("no HRMS table");
    assert_eq!(page_count(&pdf), 9);
    short.include_toc = false;
    let pdf = compile_supporting_info_pdf(&short, &mut fonts).expect("no TOC");
    assert_eq!(page_count(&pdf), 9);
    assert!(!compact(&pdf).contains("/Subtype/Link"));
}

#[test]
fn every_journal_preset_uses_its_paper_size() {
    let mut fonts = FontRegistry::new();
    for (journal, portrait, landscape) in [
        (SiJournalPreset::JacsAcs, "612 792", "792 612"),
        (SiJournalPreset::OrgLett, "612 792", "792 612"),
        (SiJournalPreset::AngewWiley, "595.28 841.89", "841.89 595.28"),
        (SiJournalPreset::Rsc, "595.28 841.89", "841.89 595.28"),
        (SiJournalPreset::NatureChem, "595.28 841.89", "841.89 595.28"),
    ] {
        let mut doc = document(compounds());
        doc.journal = journal;
        let pdf = compile_supporting_info_pdf(&doc, &mut fonts).expect("SI PDF");
        save(&format!("si_{journal:?}.pdf"), &pdf);
        assert!(page_count(&pdf) >= 6);
        let text = compact(&pdf);
        // 5 landscape 1D plates; 2 portrait 2D plates plus the text pages.
        assert_eq!(text.matches(&format!("/MediaBox[0 0 {landscape}]")).count(), 5);
        assert_eq!(
            text.matches(&format!("/MediaBox[0 0 {portrait}]")).count(),
            page_count(&pdf) - 5,
            "{journal:?}"
        );
    }
}

#[test]
fn empty_and_minimal_studies_compile_without_panicking() {
    let mut fonts = FontRegistry::new();
    let blank = SiCompoundEntry {
        code: String::new(),
        name: String::new(),
        scene: SceneGraph::default(),
        style: style("rsc_journal_12_2pt"),
        formula: String::new(),
        hrms_calcd: None,
        hrms_found: None,
        mp_c: None,
        rf: None,
        ir_cm1: None,
        experimental_paragraph: String::new(),
        spectra_1d: Vec::new(),
        spectra_2d: Vec::new(),
    };
    for include_toc in [true, false] {
        for include_hrms_summary_table in [true, false] {
            let mut doc = SupportingInfoDocument {
                manuscript_title: String::new(),
                authors: Vec::new(),
                journal: SiJournalPreset::default(),
                include_toc,
                include_hrms_summary_table,
                compounds: Vec::new(),
            };
            let pdf = compile_supporting_info_pdf(&doc, &mut fonts).expect("empty study");
            assert_eq!(page_count(&pdf), 1, "an empty study is just S1");
            doc.compounds = vec![blank.clone(), blank.clone()];
            let pdf = compile_supporting_info_pdf(&doc, &mut fonts).expect("blank compounds");
            assert_eq!(page_count(&pdf), 2 + usize::from(include_hrms_summary_table));
        }
    }
    // A plate still works for a compound that has a spectrum but no structure, code or name.
    let mut entry = blank;
    entry.spectra_2d = vec![hsqc_spec()];
    let pdf = compile_supporting_info_pdf(&document(vec![entry]), &mut fonts).expect("plate only");
    assert_eq!(page_count(&pdf), 4);
}

#[test]
fn long_experimental_text_and_many_compounds_paginate() {
    let mut fonts = FontRegistry::new();
    let mut doc = document(compounds());
    doc.compounds.truncate(1);
    let base = compile_supporting_info_pdf(&doc, &mut fonts).expect("base");
    doc.compounds[0].experimental_paragraph =
        "The residue was purified by flash chromatography on silica gel. ".repeat(260);
    let long = compile_supporting_info_pdf(&doc, &mut fonts).expect("long text");
    assert!(page_count(&long) >= page_count(&base) + 3);

    let mut template = compounds().remove(1);
    template.spectra_1d.clear();
    doc.compounds = (1..=70)
        .map(|i| {
            let mut c = template.clone();
            c.code = format!("{i}b");
            c
        })
        .collect();
    let many = compile_supporting_info_pdf(&doc, &mut fonts).expect("many compounds");
    save("si_seventy_compounds.pdf", &many);
    // 2 contents + 2 HRMS pages, and at most five vignettes fit on one experimental page.
    assert!(page_count(&many) >= 4 + 70 / 5);
}

#[test]
fn failures_name_the_compound_and_spectrum() {
    let mut fonts = FontRegistry::new();
    let mut doc = document(compounds());
    doc.compounds[1].spectra_1d[0].intensity.pop();
    let err = compile_supporting_info_pdf(&doc, &mut fonts)
        .expect_err("mismatched trace")
        .to_string();
    assert!(err.contains("Compound 1b") && err.contains("1H NMR"), "{err}");

    let mut doc = document(compounds());
    let dangling = SceneBond::new(BondId(99), AtomId(1), AtomId(4242), BondOrder::Single);
    doc.compounds[2].scene.bonds.push(dangling);
    let err = compile_supporting_info_pdf(&doc, &mut fonts)
        .expect_err("dangling bond")
        .to_string();
    assert!(err.contains("Compound 1c"), "{err}");
}

//! Stacked / overlay spectrum figures (SVG and PDF 1.4) and the LaTeX exports.
//!
//! The spectrum tests read the SVG back into drawing primitives. The `chemfig` tests re-draw the
//! exported source with a small interpreter ([`Drawing`]) that follows bond angles, lengths, and
//! ring hooks the way `chemfig` does, and compare the result with the scene atom by atom and bond
//! by bond. No LaTeX installation is needed.

use std::collections::{BTreeMap, BTreeSet};
use std::io::Read as _;

use chem_model::{
    ArrowId, ArrowKind, AtomId, BondId, BondOrder, BondStereo, Point2D, RichText, SceneAtom,
    SceneBond, SceneGraph, SchemeArrow, TextAlign, TextBox, TextBoxId,
};
use chem_render::chemfig::{
    ChemfigOptions, escape_latex, export_chemfig, export_tikz_standalone,
};
use chem_render::spectrum::{
    SpectrumExportSpec, SpectrumImpurityMark, SpectrumInsetSpec, SpectrumIntegralMark,
    SpectrumOverlayExportTrace, SpectrumPeakMark, SpectrumStackExportMode, render_spectrum_pdf,
    render_spectrum_svg,
};
use resvg::usvg::{self, roxmltree};

// =================================================================================================
// Spectrum fixtures
// =================================================================================================

const WIDTH: f64 = 480.0;
const HEIGHT: f64 = 260.0;
/// Plot window of the exporter: 18 pt side margins, 24 pt above, 30 pt below.
const PLOT_LEFT: f64 = 18.0;
const PLOT_RIGHT: f64 = WIDTH - 18.0;
const PLOT_TOP: f64 = 24.0;
const PLOT_BOTTOM: f64 = HEIGHT - 30.0;

fn trace(peaks: &[(f64, f64)]) -> (Vec<f64>, Vec<f64>) {
    let n = 2001;
    let axis: Vec<f64> = (0..n).map(|i| 10.0 - 10.0 * f64::from(i) / f64::from(n - 1)).collect();
    let y = axis
        .iter()
        .map(|&p| peaks.iter().map(|&(c, h)| h * 4e-4 / ((p - c).powi(2) + 4e-4)).sum())
        .collect();
    (axis, y)
}

fn base_spec() -> SpectrumExportSpec {
    let (ppm_axis, intensity) = trace(&[(7.26, 1.0), (3.72, 0.6), (1.45, 0.4)]);
    SpectrumExportSpec {
        title: "Compound 4a".into(),
        solvent: Some("CDCl3".into()),
        ppm_axis,
        intensity,
        peaks: vec![
            SpectrumPeakMark { ppm: 7.26, intensity: 1.0, label: None },
            SpectrumPeakMark { ppm: 3.72, intensity: 0.6, label: None },
        ],
        integrals: vec![SpectrumIntegralMark { ppm_high: 7.4, ppm_low: 7.1, n_h: 4.0, label: None }],
        width_pt: WIDTH,
        height_pt: HEIGHT,
        ..SpectrumExportSpec::default()
    }
}

fn overlay(label: &str, color_rgba: u32) -> SpectrumOverlayExportTrace {
    let (ppm_axis, intensities) = trace(&[(6.5, 1.0), (2.5, 0.5)]);
    SpectrumOverlayExportTrace {
        label: label.into(),
        color_rgba,
        ppm_axis,
        intensities,
        ..SpectrumOverlayExportTrace::default()
    }
}

fn inset(ppm_min: f64, ppm_max: f64, title: &str, box_norm: Option<[f64; 4]>) -> SpectrumInsetSpec {
    SpectrumInsetSpec { ppm_min, ppm_max, title: Some(title.into()), box_norm }
}

fn impurity(ppm: f64, label: &str) -> SpectrumImpurityMark {
    SpectrumImpurityMark { ppm, label: label.into() }
}

/// Three overlays, two insets, and three impurity marks.
fn full_spec(mode: SpectrumStackExportMode) -> SpectrumExportSpec {
    SpectrumExportSpec {
        stack_mode: mode,
        overlay_traces: vec![
            overlay("t = 0 min", 0xE69F_00FF),
            overlay("t = 5 min & <light>", 0x0072_B2FF),
            overlay("t = 10 min", 0x009E_73FF),
        ],
        zoom_inset: Some(inset(7.1, 7.4, "ArH", Some([0.04, 0.05, 0.22, 0.4]))),
        extra_insets: vec![inset(3.6, 3.85, "OCH2", Some([0.36, 0.05, 0.22, 0.4]))],
        impurity_marks: vec![
            impurity(1.56, "H2O"),
            impurity(2.17, "acetone <x> & \"y\""),
            impurity(5.30, "CH2Cl2"),
        ],
        ..base_spec()
    }
}

// =================================================================================================
// Reading figures back
// =================================================================================================

#[derive(Clone, Debug, PartialEq)]
enum Op {
    Rect { x: f64, y: f64, w: f64, h: f64, stroked: bool },
    Path { points: Vec<(f64, f64)>, stroke: String, dashed: bool, opacity: Option<f64> },
    Text { x: f64, y: f64, anchor: String, fill: String, text: String },
}

/// Points, stroke color, and whether the line is dashed.
type Polyline<'a> = (&'a [(f64, f64)], &'a str, bool);

/// SVG groups in paint order.
#[derive(Debug)]
struct Page(Vec<(String, Vec<Op>)>);

impl Page {
    fn parse(svg: &str) -> Self {
        usvg::Tree::from_str(svg, &usvg::Options::default(), &usvg::Resolvers::default())
            .expect("renderable SVG");
        let doc = roxmltree::Document::parse(svg).expect("well-formed XML");
        let groups = doc.root_element().children().filter(|n| n.has_tag_name("g"));
        Self(
            groups
                .map(|g| {
                    let ops = g.children().filter(|n| n.is_element()).map(op).collect();
                    (g.attribute("id").expect("group id").to_owned(), ops)
                })
                .collect(),
        )
    }

    fn render(spec: &SpectrumExportSpec) -> Self {
        Self::parse(&render_spectrum_svg(spec).expect("SVG export"))
    }

    fn ids(&self) -> Vec<&str> {
        self.0.iter().map(|(id, _)| id.as_str()).collect()
    }

    fn group(&self, id: &str) -> &[Op] {
        &self.0.iter().find(|(g, _)| g == id).unwrap_or_else(|| panic!("no group {id}")).1
    }

    fn paths(&self, id: &str) -> Vec<Polyline<'_>> {
        self.group(id)
            .iter()
            .filter_map(|op| match op {
                Op::Path { points, stroke, dashed, .. } => {
                    Some((points.as_slice(), stroke.as_str(), *dashed))
                }
                _ => None,
            })
            .collect()
    }

    fn texts(&self, id: &str) -> Vec<&str> {
        self.group(id)
            .iter()
            .filter_map(|op| if let Op::Text { text, .. } = op { Some(text.as_str()) } else { None })
            .collect()
    }

    /// The only framed box of a group as `[x0, y0, x1, y1]`.
    fn frame(&self, id: &str) -> [f64; 4] {
        let boxes: Vec<[f64; 4]> = self
            .group(id)
            .iter()
            .filter_map(|op| match *op {
                Op::Rect { x, y, w, h, stroked: true } => Some([x, y, x + w, y + h]),
                _ => None,
            })
            .collect();
        assert_eq!(boxes.len(), 1, "one framed box in {id}");
        boxes[0]
    }
}

fn op(node: roxmltree::Node<'_, '_>) -> Op {
    let text = |name: &str| node.attribute(name).unwrap_or_default().to_owned();
    let number = |name: &str| node.attribute(name).and_then(|v| v.parse::<f64>().ok());
    let at = |name: &str| number(name).unwrap_or_else(|| panic!("number in {name}"));
    match node.tag_name().name() {
        "rect" => Op::Rect {
            x: at("x"),
            y: at("y"),
            w: at("width"),
            h: at("height"),
            stroked: text("stroke") != "none",
        },
        "path" => Op::Path {
            points: text("d")
                .split(['M', 'L'])
                .filter(|p| !p.is_empty())
                .map(|p| {
                    let (x, y) = p.split_once(' ').expect("x y");
                    (x.parse().expect("x"), y.parse().expect("y"))
                })
                .collect(),
            stroke: text("stroke"),
            dashed: node.has_attribute("stroke-dasharray"),
            opacity: number("stroke-opacity"),
        },
        "text" => Op::Text {
            x: at("x"),
            y: at("y"),
            anchor: text("text-anchor"),
            fill: text("fill"),
            text: node.text().unwrap_or_default().to_owned(),
        },
        other => panic!("unexpected element <{other}>"),
    }
}

fn overlaps(a: [f64; 4], b: [f64; 4]) -> bool {
    a[0] < b[2] && b[0] < a[2] && a[1] < b[3] && b[1] < a[3]
}

/// `(baseline y, apex y, apex x)` of a trace. Its flat ends lie on the baseline.
fn shape_of(points: &[(f64, f64)]) -> (f64, f64, f64) {
    let base = points.iter().map(|p| p.1).fold(f64::MIN, f64::max);
    let apex = points.iter().copied().min_by(|a, b| a.1.total_cmp(&b.1)).expect("points");
    (base, apex.1, apex.0)
}

/// Every operator token of all decompressed page content streams.
fn pdf_operators(pdf: &[u8]) -> Vec<String> {
    let find = |from: usize, needle: &[u8]| {
        pdf[from..].windows(needle.len()).position(|w| w == needle).map(|i| from + i)
    };
    let mut out = Vec::new();
    let mut cursor = 0;
    while let Some(start) = find(cursor, b"stream") {
        let mut body = start + b"stream".len();
        while matches!(pdf.get(body), Some(b'\r' | b'\n')) {
            body += 1;
        }
        let end = find(body, b"endstream").expect("closed stream");
        let mut text = Vec::new();
        if flate2::read::ZlibDecoder::new(&pdf[body..end]).read_to_end(&mut text).is_ok() {
            out.extend(String::from_utf8_lossy(&text).split_whitespace().map(str::to_owned));
        }
        cursor = end + b"endstream".len();
    }
    out
}

fn assert_pdf_matches_svg(spec: &SpectrumExportSpec) {
    let pdf = render_spectrum_pdf(spec).expect("PDF export");
    assert!(pdf.starts_with(b"%PDF-1.4"), "PDF 1.4 header");
    assert!(pdf.trim_ascii_end().ends_with(b"%%EOF"), "complete file");
    // Both files stroke exactly the same number of lines and frames.
    let strokes_in_svg = Page::render(spec)
        .0
        .iter()
        .flat_map(|(_, ops)| ops)
        .filter(|op| matches!(op, Op::Path { .. } | Op::Rect { stroked: true, .. }))
        .count();
    let strokes_in_pdf = pdf_operators(&pdf).iter().filter(|t| *t == "S").count();
    assert_eq!(strokes_in_pdf, strokes_in_svg);
}

// =================================================================================================
// Spectrum tests
// =================================================================================================

#[test]
fn full_figure_exports_to_svg_and_pdf_1_4() {
    let common = [
        "nmr-frames", "nmr-header", "nmr-axes", "nmr-impurities", "nmr-overlays", "nmr-trace",
        "nmr-integrals", "nmr-peaks",
    ];
    for (mode, extra) in [
        (SpectrumStackExportMode::Overlay, "nmr-legend"),
        (SpectrumStackExportMode::Stacked, "nmr-lane-labels"),
    ] {
        let spec = full_spec(mode);
        let page = Page::render(&spec);
        let mut expected = common.to_vec();
        expected.extend([extra, "nmr-inset-callouts", "nmr-inset", "nmr-inset-2"]);
        assert_eq!(page.ids(), expected, "{mode:?} paint order");
        assert_pdf_matches_svg(&spec);
    }
    assert_pdf_matches_svg(&base_spec());
}

#[test]
fn single_mode_is_the_default_and_ignores_overlays() {
    let plain = base_spec();
    assert_eq!(plain.stack_mode, SpectrumStackExportMode::Single);
    let mut with_overlays = base_spec();
    with_overlays.overlay_traces = vec![overlay("ignored", 0xE69F_00FF)];
    // Broken overlay data is irrelevant as long as it is not drawn.
    with_overlays.overlay_traces[0].ppm_axis.clear();
    assert_eq!(
        render_spectrum_svg(&plain).unwrap(),
        render_spectrum_svg(&with_overlays).unwrap()
    );
    assert_eq!(
        render_spectrum_pdf(&plain).unwrap(),
        render_spectrum_pdf(&with_overlays).unwrap()
    );
    assert_eq!(
        Page::render(&plain).ids(),
        ["nmr-frames", "nmr-header", "nmr-axes", "nmr-trace", "nmr-integrals", "nmr-peaks"]
    );
}

#[test]
fn overlay_mode_draws_every_trace_and_an_upper_right_legend() {
    let page = Page::render(&full_spec(SpectrumStackExportMode::Overlay));
    let traces = page.paths("nmr-overlays");
    let colors: Vec<&str> = traces.iter().map(|t| t.1).collect();
    assert_eq!(colors, ["#e69f00", "#0072b2", "#009e73"]);

    // All traces share one baseline.
    let base = shape_of(page.paths("nmr-trace")[0].0).0;
    for (points, ..) in &traces {
        assert!((shape_of(points).0 - base).abs() < 0.1);
    }

    // The legend lists the primary trace first, then the overlays, with matching swatches.
    assert_eq!(
        page.texts("nmr-legend"),
        ["Compound 4a", "t = 0 min", "t = 5 min & <light>", "t = 10 min"]
    );
    let swatches: Vec<&str> = page.paths("nmr-legend").iter().map(|p| p.1).collect();
    assert_eq!(swatches[1..], colors);

    let legend = page.frame("nmr-legend");
    assert!(legend[0] > 0.5 * WIDTH && legend[2] <= PLOT_RIGHT, "right half: {legend:?}");
    assert!(legend[1] >= PLOT_TOP && legend[3] < 0.5 * HEIGHT, "upper half: {legend:?}");
    for (points, ..) in traces.iter().chain(&page.paths("nmr-trace")) {
        assert!(
            points.iter().all(|&(x, y)| !overlaps(legend, [x, y, x, y])),
            "the legend hides signal"
        );
    }
}

#[test]
fn overlay_offset_and_scale_move_and_resize_a_trace() {
    let mut spec = full_spec(SpectrumStackExportMode::Overlay);
    spec.overlay_traces.truncate(1);
    let reference = shape_of(Page::render(&spec).paths("nmr-overlays")[0].0);

    spec.overlay_traces[0].ppm_offset = 0.5;
    spec.overlay_traces[0].y_scale = 0.5;
    let moved = shape_of(Page::render(&spec).paths("nmr-overlays")[0].0);

    // Higher ppm is further left: 0.5 ppm of a 10 ppm window.
    let shift = 0.05 * (PLOT_RIGHT - PLOT_LEFT);
    assert!((reference.2 - moved.2 - shift).abs() < 0.3, "{reference:?} -> {moved:?}");
    let height = |s: (f64, f64, f64)| s.0 - s.1;
    assert!((height(moved) / height(reference) - 0.5).abs() < 0.01);
}

#[test]
fn stacked_mode_uses_even_lanes_and_one_axis() {
    let page = Page::render(&full_spec(SpectrumStackExportMode::Stacked));
    // The primary spectrum is the bottom lane and overlays stack upwards.
    let mut lanes = vec![shape_of(page.paths("nmr-trace")[0].0)];
    lanes.extend(page.paths("nmr-overlays").iter().map(|t| shape_of(t.0)));
    assert_eq!(lanes.len(), 4);
    let pitch = lanes[0].0 - lanes[1].0;
    assert!(pitch > 20.0);
    for pair in lanes.windows(2) {
        assert!((pair[0].0 - pair[1].0 - pitch).abs() < 0.1, "uneven lanes: {lanes:?}");
        assert!(pair[0].1 > pair[1].0, "a trace reaches into the lane above: {lanes:?}");
    }

    let labels: Vec<(f64, f64, &str)> = page
        .group("nmr-lane-labels")
        .iter()
        .filter_map(|op| match op {
            Op::Text { x, y, anchor, text, .. } => {
                assert_eq!(anchor, "end", "right-aligned");
                Some((*x, *y, text.as_str()))
            }
            _ => None,
        })
        .collect();
    assert_eq!(
        labels.iter().map(|l| l.2).collect::<Vec<_>>(),
        ["Compound 4a", "t = 0 min", "t = 5 min & <light>", "t = 10 min"]
    );
    for (label, lane) in labels.iter().zip(&lanes) {
        assert!((label.0 - labels[0].0).abs() < 1e-9 && label.0 > PLOT_RIGHT - 5.0);
        assert!(label.1 < lane.0 && label.1 > lane.0 - pitch, "label inside its lane");
    }

    // One shared ppm axis across the full width.
    let full_width = |p: &[(f64, f64)]| (p[0].0 - p[p.len() - 1].0).abs() > 400.0;
    assert_eq!(page.paths("nmr-axes").iter().filter(|p| full_width(p.0)).count(), 1);
    assert_eq!(page.texts("nmr-axes").iter().filter(|t| t.contains("ppm")).count(), 1);
}

#[test]
fn extra_insets_get_their_own_box_and_callout_bracket() {
    let page = Page::render(&full_spec(SpectrumStackExportMode::Overlay));
    let (first, second) = (page.frame("nmr-inset"), page.frame("nmr-inset-2"));
    assert!(!overlaps(first, second));
    assert!(page.texts("nmr-inset").contains(&"ArH"));
    assert!(page.texts("nmr-inset-2").contains(&"OCH2"));

    // A solid bracket under the source region and two dashed connectors to the box corners.
    let callouts = page.paths("nmr-inset-callouts");
    let (dashed, solid): (Vec<_>, Vec<_>) = callouts.into_iter().partition(|c| c.2);
    assert_eq!((dashed.len(), solid.len()), (2, 1));
    let x_of = |ppm: f64| PLOT_LEFT + (10.0 - ppm) / 10.0 * (PLOT_RIGHT - PLOT_LEFT);
    let bracket = solid[0].0;
    assert!((bracket[0].0 - x_of(3.85)).abs() < 0.02);
    assert!((bracket[bracket.len() - 1].0 - x_of(3.6)).abs() < 0.02);
    for (line, corner) in dashed.iter().zip([second[0], second[2]]) {
        let end = line.0[1];
        assert!((end.0 - corner).abs() < 0.02 && (end.1 - second[3]).abs() < 0.02);
    }
}

#[test]
fn insets_without_a_position_do_not_overlap() {
    let mut spec = base_spec();
    spec.extra_insets = vec![inset(7.1, 7.4, "A", None), inset(3.6, 3.85, "B", None)];
    let page = Page::render(&spec);
    let boxes: Vec<[f64; 4]> = page
        .ids()
        .into_iter()
        .filter(|id| id.starts_with("nmr-inset") && *id != "nmr-inset-callouts")
        .map(|id| page.frame(id))
        .collect();
    assert_eq!(boxes.len(), 2);
    assert!(!overlaps(boxes[0], boxes[1]), "{boxes:?}");
    for b in &boxes {
        assert!(b[0] >= PLOT_LEFT && b[2] <= PLOT_RIGHT && b[1] >= PLOT_TOP && b[3] <= PLOT_BOTTOM);
    }
    assert_pdf_matches_svg(&spec);
}

/// Insets are opaque, so an automatic position must not cover peaks or lane labels.
#[test]
fn insets_without_a_position_hide_no_signal() {
    for mode in [SpectrumStackExportMode::Overlay, SpectrumStackExportMode::Stacked] {
        let mut spec = full_spec(mode);
        spec.zoom_inset.as_mut().unwrap().box_norm = None;
        spec.extra_insets[0].box_norm = None;
        let page = Page::render(&spec);
        let boxes = [page.frame("nmr-inset"), page.frame("nmr-inset-2")];
        assert!(!overlaps(boxes[0], boxes[1]));

        let traces = page.paths("nmr-overlays").into_iter().chain(page.paths("nmr-trace"));
        for (points, color, _) in traces {
            let baseline = shape_of(points).0;
            for &(x, y) in points.iter().filter(|p| baseline - p.1 > 2.0) {
                let hidden = boxes.iter().any(|b| overlaps(*b, [x, y, x, y]));
                assert!(!hidden, "{mode:?}: {color} signal at ({x}, {y}) under {boxes:?}");
            }
        }
        if mode == SpectrumStackExportMode::Stacked {
            for (swatch, ..) in page.paths("nmr-lane-labels") {
                let label = [swatch[0].0, swatch[0].1 - 3.0, PLOT_RIGHT, swatch[0].1 + 3.0];
                assert!(!boxes.iter().any(|b| overlaps(*b, label)), "hidden lane label");
            }
        }
    }
}

#[test]
fn impurity_marks_are_dashed_ghosts_with_escaped_tags() {
    let mut spec = full_spec(SpectrumStackExportMode::Single);
    spec.impurity_marks.push(impurity(42.0, "outside the window"));
    spec.impurity_marks.push(impurity(8.4, "  "));
    let svg = render_spectrum_svg(&spec).unwrap();
    assert!(svg.contains("acetone &lt;x&gt; &amp; "), "raw markup in the SVG source");
    let page = Page::parse(&svg);

    // Sorted from left (high ppm) to right; an empty name falls back to the shift.
    assert_eq!(
        page.texts("nmr-impurities"),
        ["8.40", "CH2Cl2", "acetone <x> & \"y\"", "H2O"]
    );
    let ticks = page.paths("nmr-impurities");
    assert_eq!(ticks.len(), 4);
    let analyte = page.paths("nmr-peaks");
    for tick in &ticks {
        assert!(tick.2, "ghost ticks are dashed");
        assert!(analyte.iter().all(|a| !a.2 && a.1 != tick.1), "same look as analyte peaks");
    }
    let fills = |id: &str| -> BTreeSet<String> {
        page.group(id)
            .iter()
            .filter_map(|op| if let Op::Text { fill, .. } = op { Some(fill.clone()) } else { None })
            .collect()
    };
    assert!(fills("nmr-impurities").is_disjoint(&fills("nmr-peaks")));
}

#[test]
fn translucent_traces_keep_their_alpha_and_invisible_ones_are_dropped() {
    let mut spec = full_spec(SpectrumStackExportMode::Overlay);
    spec.overlay_traces[0].color_rgba = 0xE69F_0080;
    spec.overlay_traces[1].color_rgba = 0x0072_B200;
    let page = Page::render(&spec);
    let opacities: Vec<Option<f64>> = page
        .group("nmr-overlays")
        .iter()
        .map(|op| if let Op::Path { opacity, .. } = op { *opacity } else { None })
        .collect();
    assert_eq!(opacities, [Some(0.502), None]);
    assert_eq!(page.texts("nmr-legend"), ["Compound 4a", "t = 0 min", "t = 10 min"]);
}

#[test]
fn invalid_overlays_and_insets_are_rejected() {
    type Edit = fn(&mut SpectrumExportSpec);
    let edits: [(&str, Edit); 6] = [
        ("length mismatch", |s| s.overlay_traces[1].intensities.truncate(7)),
        ("empty trace", |s| {
            s.overlay_traces[0].ppm_axis.clear();
            s.overlay_traces[0].intensities.clear();
        }),
        ("offset", |s| s.overlay_traces[0].ppm_offset = f64::NAN),
        ("scale", |s| s.overlay_traces[0].y_scale = f64::INFINITY),
        ("reversed inset", |s| s.extra_insets[0].ppm_min = 9.0),
        ("inset bounds", |s| s.extra_insets[0].ppm_max = f64::NAN),
    ];
    for (name, edit) in edits {
        let mut spec = full_spec(SpectrumStackExportMode::Stacked);
        edit(&mut spec);
        assert!(render_spectrum_svg(&spec).is_err(), "SVG accepted: {name}");
        assert!(render_spectrum_pdf(&spec).is_err(), "PDF accepted: {name}");
    }
}

// =================================================================================================
// Scene fixtures
// =================================================================================================

const UNIT: f64 = 14.4;

/// Adds an atom at `(x, y)` in bond lengths, y-up.
fn atom(scene: &mut SceneGraph, element: &str, hydrogens: u8, x: f64, y: f64) -> AtomId {
    let id = AtomId(scene.atoms.len() as u64 + 1);
    let mut atom = SceneAtom::new(id, element, x * UNIT, y * UNIT);
    atom.implicit_h = hydrogens;
    scene.atoms.push(atom);
    id
}

fn bond(scene: &mut SceneGraph, begin: AtomId, end: AtomId, order: BondOrder) -> &mut SceneBond {
    let id = BondId(scene.bonds.len() as u64 + 1);
    scene.bonds.push(SceneBond::new(id, begin, end, order));
    scene.bonds.last_mut().expect("just added")
}

const COS30: f64 = 0.866_025_403_784_438_6;

/// Fused hexagons of aromatic carbon at the given axial grid positions.
fn fused_hexagons(cells: &[(i32, i32)]) -> SceneGraph {
    let mut scene = SceneGraph::default();
    let mut ids: BTreeMap<(i64, i64), AtomId> = BTreeMap::new();
    let mut seen = BTreeSet::new();
    for &(q, r) in cells {
        let (cx, cy) = (2.0 * COS30 * (f64::from(q) + 0.5 * f64::from(r)), 1.5 * f64::from(r));
        let ring: Vec<AtomId> = (0..6)
            .map(|k| {
                let t = std::f64::consts::FRAC_PI_3 * f64::from(k) + std::f64::consts::FRAC_PI_6;
                let (x, y) = (cx + t.cos(), cy + t.sin());
                let key = ((x * 100.0).round() as i64, (y * 100.0).round() as i64);
                *ids.entry(key).or_insert_with(|| atom(&mut scene, "C", 0, x, y))
            })
            .collect();
        for k in 0..6 {
            let (a, b) = (ring[k], ring[(k + 1) % 6]);
            if seen.insert((a.min(b), a.max(b))) {
                bond(&mut scene, a, b, BondOrder::Aromatic);
            }
        }
    }
    for i in 0..scene.atoms.len() {
        let id = scene.atoms[i].id;
        let degree = scene.bonds.iter().filter(|b| b.begin == id || b.end == id).count();
        scene.atoms[i].implicit_h = 3 - degree as u8;
    }
    scene
}

/// Regular ring of `n` atoms with unit bonds, first atom at angle 0.
fn ring(elements: &[(&str, u8)], order: BondOrder) -> SceneGraph {
    let mut scene = SceneGraph::default();
    let n = elements.len();
    let radius = 0.5 / (std::f64::consts::PI / n as f64).sin();
    let ids: Vec<AtomId> = elements
        .iter()
        .enumerate()
        .map(|(i, &(element, h))| {
            let t = std::f64::consts::TAU * i as f64 / n as f64;
            atom(&mut scene, element, h, radius * t.cos(), radius * t.sin())
        })
        .collect();
    for i in 0..n {
        bond(&mut scene, ids[i], ids[(i + 1) % n], order);
    }
    scene
}

/// 2-aminobutanoate-like center: C(O)(N)(C)C with a wedge to O and a hash to N.
fn stereocenter(wedge_from_center: bool) -> SceneGraph {
    let mut s = SceneGraph::default();
    let methyl = atom(&mut s, "C", 3, -COS30, -0.5);
    let center = atom(&mut s, "C", 1, 0.0, 0.0);
    let oxygen = atom(&mut s, "O", 1, -0.5, COS30);
    let nitrogen = atom(&mut s, "N", 2, 0.5, COS30);
    let ethyl = atom(&mut s, "C", 2, COS30, -0.5);
    let end = atom(&mut s, "C", 3, 2.0 * COS30, 0.0);
    bond(&mut s, methyl, center, BondOrder::Single);
    for (to, stereo) in [(oxygen, BondStereo::SolidWedge), (nitrogen, BondStereo::HashedWedge)] {
        let (a, b) = if wedge_from_center { (center, to) } else { (to, center) };
        bond(&mut s, a, b, BondOrder::Single).stereo = stereo;
    }
    bond(&mut s, center, ethyl, BondOrder::Single);
    bond(&mut s, ethyl, end, BondOrder::Single);
    s
}

fn append(into: &mut SceneGraph, part: &SceneGraph, dx: f64, dy: f64) {
    let (atoms, bonds) = (into.atoms.len() as u64, into.bonds.len() as u64);
    into.atoms.extend(part.atoms.iter().cloned().map(|mut a| {
        a.id = AtomId(a.id.0 + atoms);
        a.position = Point2D::new(a.position.x + dx, a.position.y + dy);
        a
    }));
    into.bonds.extend(part.bonds.iter().cloned().map(|mut b| {
        b.id = BondId(b.id.0 + bonds);
        (b.begin, b.end) = (AtomId(b.begin.0 + atoms), AtomId(b.end.0 + atoms));
        b
    }));
}

fn ethanol() -> SceneGraph {
    let mut s = SceneGraph::default();
    let a = atom(&mut s, "C", 3, 0.0, 0.0);
    let b = atom(&mut s, "C", 2, COS30, 0.5);
    let o = atom(&mut s, "O", 1, 2.0 * COS30, 0.0);
    bond(&mut s, a, b, BondOrder::Single);
    bond(&mut s, b, o, BondOrder::Single);
    s
}

fn arrow(kind: ArrowKind, start: (f64, f64), end: (f64, f64)) -> SchemeArrow {
    SchemeArrow {
        id: ArrowId(1),
        kind,
        start: Point2D::new(start.0, start.1),
        end: Point2D::new(end.0, end.1),
        control: None,
        color: None,
        width_pt: None,
        fill_hex: None,
        above_label: None,
        below_label: None,
        above_offset_pt: 0.0,
        below_offset_pt: 0.0,
    }
}

fn add_arrow(scene: &mut SceneGraph, mut new: SchemeArrow, above: &str, below: &str) {
    let label = |text: &str| (!text.is_empty()).then(|| RichText::plain(text));
    new.id = ArrowId(scene.arrows.len() as u64 + 1);
    new.above_label = label(above);
    new.below_label = label(below);
    scene.arrows.push(new);
}

fn chemfig(scene: &SceneGraph) -> String {
    export_chemfig(scene, &ChemfigOptions::default())
}

// =================================================================================================
// Interpreter for the exported chemfig source
// =================================================================================================

#[derive(Clone, Debug)]
struct Stroke {
    from: usize,
    to: usize,
    /// `-`, `=`, `~`, `<`, `>`, `<:`, or `>:`.
    symbol: String,
    /// Second line of a double bond: 1 left of travel, -1 right, 0 centered.
    side: i8,
    options: String,
}

/// Vertices and bonds of one `\chemfig{...}`, in bond lengths.
#[derive(Debug, Default)]
struct Drawing {
    at: Vec<(f64, f64)>,
    labels: Vec<String>,
    strokes: Vec<Stroke>,
    /// Atoms that carry each hook name, in reading order.
    hooks: BTreeMap<String, Vec<usize>>,
}

struct Reader<'a> {
    src: &'a [u8],
    pos: usize,
    /// `chemfig` hooks inherit the double-bond side of the bond read last.
    last_side: i8,
    out: Drawing,
}

impl Reader<'_> {
    fn peek(&self) -> Option<u8> {
        self.src.get(self.pos).copied()
    }

    /// Consumes a balanced `open ... close` group and returns its inside.
    fn group(&mut self, open: u8, close: u8) -> String {
        assert_eq!(self.peek(), Some(open));
        let start = self.pos + 1;
        let (mut braces, mut depth) = (0i32, 0i32);
        while let Some(c) = self.peek() {
            self.pos += 1;
            match c {
                b'\\' => self.pos += 1,
                c if c == open && braces == 0 => depth += 1,
                c if c == close && (braces == 0 || open == b'{') => {
                    depth -= 1;
                    if depth == 0 {
                        return String::from_utf8(self.src[start..self.pos - 1].to_vec()).unwrap();
                    }
                }
                b'{' => braces += 1,
                b'}' => braces -= 1,
                _ => {}
            }
        }
        panic!("unbalanced group in {}", String::from_utf8_lossy(self.src));
    }

    fn atom(&mut self, at: (f64, f64)) -> usize {
        let node = self.out.at.len();
        self.out.at.push(at);
        self.out.labels.push(String::new());
        let mut label = String::new();
        while let Some(c) = self.peek() {
            match c {
                b'-' | b'=' | b'~' | b'<' | b'>' | b'(' | b')' => break,
                b'?' => {
                    self.pos += 1;
                    let args = split_args(&self.group(b'[', b']'));
                    self.hook(node, &args);
                }
                b'{' => {
                    let inner = self.group(b'{', b'}');
                    label.push_str(&inner);
                }
                b'\\' => {
                    label.push('\\');
                    self.pos += 1;
                    label.push(char::from(self.peek().expect("command")));
                    self.pos += 1;
                }
                c => {
                    label.push(char::from(c));
                    self.pos += 1;
                }
            }
        }
        self.out.labels[node] = label;
        node
    }

    fn hook(&mut self, node: usize, args: &[String]) {
        let ends = self.out.hooks.entry(args[0].clone()).or_default();
        ends.push(node);
        if let [first, second] = ends[..] {
            let symbol = args.get(1).map_or("-", |s| s.trim_matches(['{', '}']));
            self.out.strokes.push(Stroke {
                from: first,
                to: second,
                symbol: symbol.to_owned(),
                side: self.last_side,
                options: args.get(2..).unwrap_or_default().join(","),
            });
        }
    }

    /// Reads one bond and the atom it leads to.
    fn step(&mut self, from: usize) -> usize {
        let mut symbol = String::from(char::from(self.peek().expect("bond")));
        self.pos += 1;
        self.last_side = 0;
        match (symbol.as_str(), self.peek()) {
            ("=", Some(mark @ (b'^' | b'_'))) => {
                self.last_side = if mark == b'^' { 1 } else { -1 };
                self.pos += 1;
            }
            ("<" | ">", Some(b':')) => {
                symbol.push(':');
                self.pos += 1;
            }
            _ => {}
        }
        let side = self.last_side;
        let args = split_args(&self.group(b'[', b']'));
        let angle: f64 = args[0].strip_prefix(':').expect("absolute angle").parse().expect("angle");
        let length: f64 = match args.get(1).map(String::as_str) {
            None | Some("") => 1.0,
            Some(l) => l.parse().expect("length"),
        };
        let (x, y) = self.out.at[from];
        let (sin, cos) = angle.to_radians().sin_cos();
        let stroke = self.out.strokes.len();
        self.out.strokes.push(Stroke {
            from,
            to: usize::MAX,
            symbol,
            side,
            options: args.get(4..).unwrap_or_default().join(","),
        });
        let to = self.atom((x + length * cos, y + length * sin));
        self.out.strokes[stroke].to = to;
        to
    }

    fn chain(&mut self, mut node: usize) {
        loop {
            match self.peek() {
                Some(b'(') => {
                    self.pos += 1;
                    let branch = self.step(node);
                    self.chain(branch);
                    assert_eq!(self.peek(), Some(b')'), "open branch");
                    self.pos += 1;
                }
                None | Some(b')') => return,
                Some(_) => node = self.step(node),
            }
        }
    }
}

/// Splits bracket arguments at commas outside braces.
fn split_args(args: &str) -> Vec<String> {
    let mut out = vec![String::new()];
    let mut depth = 0;
    for c in args.chars() {
        match c {
            '{' => depth += 1,
            '}' => depth -= 1,
            _ => {}
        }
        if c == ',' && depth == 0 {
            out.push(String::new());
        } else {
            out.last_mut().expect("non-empty").push(c);
        }
    }
    out
}

/// The source with comment lines removed.
fn code_of(tex: &str) -> String {
    tex.lines().filter(|l| !l.trim_start().starts_with('%')).collect::<Vec<_>>().join("\n")
}

/// Bodies of all `\chemfig{...}` in the source.
fn chemfig_bodies(tex: &str) -> Vec<String> {
    let code = code_of(tex);
    code.match_indices("\\chemfig{")
        .map(|(i, _)| {
            let mut reader = Reader {
                src: code.as_bytes(),
                pos: i + "\\chemfig".len(),
                last_side: 0,
                out: Drawing::default(),
            };
            reader.group(b'{', b'}')
        })
        .collect()
}

fn draw(body: &str) -> Drawing {
    let mut reader =
        Reader { src: body.as_bytes(), pos: 0, last_side: 0, out: Drawing::default() };
    let root = reader.atom((0.0, 0.0));
    reader.chain(root);
    assert_eq!(reader.pos, body.len(), "trailing source in {body}");
    for (name, ends) in &reader.out.hooks {
        assert_eq!(ends.len(), 2, "hook {name} must open and close once in {body}");
    }
    reader.out
}

fn distance(a: (f64, f64), b: (f64, f64)) -> f64 {
    (a.0 - b.0).hypot(a.1 - b.1)
}

/// Checks a one-fragment export against its scene: every atom has a vertex at its position, and
/// every bond is drawn exactly once with the right symbol and, for wedges, the right narrow end.
/// Returns the visible stroke of each scene bond.
fn assert_draws(scene: &SceneGraph, tex: &str) -> Vec<Stroke> {
    let bodies = chemfig_bodies(tex);
    assert_eq!(bodies.len(), 1, "one fragment expected:\n{tex}");
    let mut drawing = draw(&bodies[0]);
    let sep = tex.split("atom sep=").nth(1).and_then(|s| s.split("bp").next()).expect("atom sep");
    let sep: f64 = sep.parse().expect("number");

    // Only the origin is unknown, so try to put the first vertex on every atom.
    let position: BTreeMap<AtomId, (f64, f64)> = scene
        .atoms
        .iter()
        .map(|a| (a.id, (a.position.x / sep, a.position.y / sep)))
        .collect();
    const TOLERANCE: f64 = 0.04;
    let origin = position
        .values()
        .copied()
        .find(|o| {
            position.values().all(|p| {
                drawing.at.iter().any(|v| distance((v.0 + o.0, v.1 + o.1), *p) < TOLERANCE)
            })
        })
        .unwrap_or_else(|| panic!("atoms are misplaced:\n{tex}"));
    for v in &mut drawing.at {
        *v = (v.0 + origin.0, v.1 + origin.1);
    }

    let mut strokes: Vec<Stroke> =
        drawing.strokes.iter().filter(|s| !s.options.contains("draw=none")).cloned().collect();
    let mut matched = Vec::new();
    for b in &scene.bonds {
        let (p, q) = (position[&b.begin], position[&b.end]);
        let length = distance(p, q);
        // Wedges may start or end next to a label, so ends only have to lie on the bond.
        let on_bond = |v: (f64, f64)| (distance(p, v) + distance(v, q) - length).abs() < TOLERANCE;
        let found = strokes.iter().position(|s| {
            let (a, c) = (drawing.at[s.from], drawing.at[s.to]);
            on_bond(a) && on_bond(c) && distance(a, c) > 0.3 * length
        });
        let stroke = strokes.remove(found.unwrap_or_else(|| panic!("{b:?} is missing:\n{tex}")));
        let forward = distance(drawing.at[stroke.from], p) < distance(drawing.at[stroke.to], p);
        let expected = match (b.order, b.stereo, forward) {
            (_, BondStereo::SolidWedge, true) => "<",
            (_, BondStereo::SolidWedge, false) => ">",
            (_, BondStereo::HashedWedge, true) => "<:",
            (_, BondStereo::HashedWedge, false) => ">:",
            (BondOrder::Double, ..) => "=",
            (BondOrder::Triple, ..) => "~",
            // Alternating structures are checked by the callers.
            (BondOrder::Aromatic, ..) => stroke.symbol.as_str(),
            _ => "-",
        };
        assert_eq!(stroke.symbol, expected, "{b:?} in\n{tex}");
        matched.push(stroke);
    }
    assert!(strokes.is_empty(), "extra bonds {strokes:?} in\n{tex}");
    matched
}

/// Braces are balanced and no bare `#`, `$`, `%`, or `&` is left outside comments.
fn assert_escaped(tex: &str) {
    let code = code_of(tex);
    let bytes = code.as_bytes();
    let (mut depth, mut i) = (0i32, 0);
    while i < bytes.len() {
        match bytes[i] {
            b'\\' => i += 1,
            b'{' => depth += 1,
            b'}' => depth -= 1,
            c @ (b'#' | b'$' | b'%' | b'&') => {
                panic!("bare {:?} at {}", char::from(c), &code[i.saturating_sub(20)..=i])
            }
            _ => {}
        }
        assert!(depth >= 0, "unbalanced braces in\n{code}");
        i += 1;
    }
    assert_eq!(depth, 0, "unbalanced braces in\n{code}");
}

// =================================================================================================
// chemfig tests
// =================================================================================================

#[test]
fn acyclic_molecules_keep_their_geometry_and_bond_orders() {
    let tex = chemfig(&ethanol());
    assert!(tex.contains("\\chemfig{-[:30]-[:-30,,,1]O|H}"), "{tex}");
    assert_draws(&ethanol(), &tex);

    // Branched, with unequal bond lengths and every order: O=C(-CH3)-CH2-C#N.
    let mut s = SceneGraph::default();
    let carbonyl = atom(&mut s, "C", 0, 0.0, 0.0);
    let oxygen = atom(&mut s, "O", 0, 0.0, 1.0);
    let methyl = atom(&mut s, "C", 3, -COS30, -0.5);
    let methylene = atom(&mut s, "C", 2, 1.5 * COS30, -0.75);
    let nitrile = atom(&mut s, "C", 0, 2.5 * COS30, -0.25);
    let nitrogen = atom(&mut s, "N", 0, 3.5 * COS30, 0.25);
    bond(&mut s, carbonyl, oxygen, BondOrder::Double);
    bond(&mut s, carbonyl, methyl, BondOrder::Single);
    bond(&mut s, carbonyl, methylene, BondOrder::Single);
    bond(&mut s, nitrile, methylene, BondOrder::Single);
    bond(&mut s, nitrogen, nitrile, BondOrder::Triple);
    let tex = chemfig(&s);
    assert_draws(&s, &tex);
    assert!(!tex.contains('?'), "no hooks without rings");
}

#[test]
fn aromatic_rings_close_with_matching_hooks_and_alternate() {
    // Benzene, naphthalene, phenanthrene, pyrene, and coronene.
    for (cells, rings, doubles) in [
        (&[(0, 0)][..], 1, 3),
        (&[(0, 0), (1, 0)], 2, 5),
        (&[(0, 0), (1, 0), (1, 1)], 3, 7),
        (&[(0, 0), (1, 0), (0, 1), (1, -1)], 4, 8),
        (&[(0, 0), (1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)], 7, 12),
    ] {
        let scene = fused_hexagons(cells);
        let tex = chemfig(&scene);
        let strokes = assert_draws(&scene, &tex);
        for r in 1..=rings {
            assert_eq!(tex.matches(&format!("?[r{r}")).count(), 2, "hook r{r} in\n{tex}");
        }
        assert_eq!(tex.matches('?').count(), 2 * rings);
        // Kekule structure: one double bond per carbon.
        let mut count: BTreeMap<AtomId, usize> = BTreeMap::new();
        for (b, _) in scene.bonds.iter().zip(&strokes).filter(|(_, s)| s.symbol == "=") {
            *count.entry(b.begin).or_default() += 1;
            *count.entry(b.end).or_default() += 1;
        }
        assert_eq!(count.len(), scene.atoms.len());
        assert!(count.values().all(|&n| n == 1), "{count:?}");
        assert_eq!(strokes.iter().filter(|s| s.symbol == "=").count(), doubles);
    }
}

/// Second lines of ring double bonds belong inside the ring, also when a hook draws the bond.
#[test]
fn ring_double_bonds_point_inwards() {
    for elements in [[("C", 0); 6], [("C", 0), ("C", 0), ("N", 0), ("O", 0), ("N", 1), ("C", 0)]] {
        for order in [BondOrder::Double, BondOrder::Aromatic] {
            let scene = ring(&elements, order);
            let tex = chemfig(&scene);
            assert_draws(&scene, &tex);
            let drawing = draw(&chemfig_bodies(&tex)[0]);
            let n = scene.atoms.len() as f64;
            let first = scene.atoms[0].position;
            // Center of the ring relative to the first vertex of the drawing.
            let real: Vec<(f64, f64)> = scene
                .atoms
                .iter()
                .map(|a| ((a.position.x - first.x) / UNIT, (a.position.y - first.y) / UNIT))
                .collect();
            let start = real
                .iter()
                .copied()
                .find(|o| {
                    real.iter().all(|p| {
                        drawing.at.iter().any(|v| distance((v.0 + o.0, v.1 + o.1), *p) < 0.04)
                    })
                })
                .expect("placed");
            let cx = real.iter().map(|p| p.0).sum::<f64>() / n - start.0;
            let cy = real.iter().map(|p| p.1).sum::<f64>() / n - start.1;
            let visible = drawing.strokes.iter().filter(|s| !s.options.contains("draw=none"));
            for s in visible.filter(|s| s.symbol == "=") {
                let (a, b) = (drawing.at[s.from], drawing.at[s.to]);
                let cross = (b.0 - a.0) * (cy - a.1) - (b.1 - a.1) * (cx - a.0);
                assert_eq!(f64::from(s.side), cross.signum(), "{s:?} points outwards in\n{tex}");
            }
        }
    }
}

/// Line spacing follows the style sheet and not the drawn bond length, as on screen.
#[test]
fn double_bond_spacing_is_independent_of_the_drawing_scale() {
    let spacing = |scale: f64| {
        let mut s = ring(&[("C", 1); 6], BondOrder::Aromatic);
        for a in &mut s.atoms {
            a.position = Point2D::new(a.position.x * scale, a.position.y * scale);
        }
        let tex = chemfig(&s);
        assert_draws(&s, &tex);
        let value = tex.split("double bond sep=").nth(1).and_then(|t| t.split("bp").next());
        value.expect("setting").to_owned()
    };
    assert_eq!(spacing(1.0), spacing(2.5));
}

#[test]
fn heteroaromatic_and_impossible_kekule_structures() {
    // Pyrrole: the NH keeps two single bonds.
    let pyrrole = ring(&[("N", 1), ("C", 1), ("C", 1), ("C", 1), ("C", 1)], BondOrder::Aromatic);
    let tex = chemfig(&pyrrole);
    let strokes = assert_draws(&pyrrole, &tex);
    let symbols: Vec<&str> = strokes.iter().map(|s| s.symbol.as_str()).collect();
    assert_eq!(symbols, ["-", "=", "-", "=", "-"]);
    assert!(!tex.contains("no alternating structure"));

    // Five neutral aromatic CH have no alternating structure, which is reported.
    let radical = ring(&[("C", 1); 5], BondOrder::Aromatic);
    let tex = chemfig(&radical);
    let strokes = assert_draws(&radical, &tex);
    assert!(strokes.iter().all(|s| s.options.contains("dash pattern")));
    assert!(tex.contains("% 5 aromatic bonds have no alternating structure"), "{tex}");
}

#[test]
fn stereocenters_use_wedges_with_the_correct_narrow_end() {
    let from_center = stereocenter(true);
    let tex = chemfig(&from_center);
    assert_draws(&from_center, &tex);
    assert!(tex.contains("<[") && tex.contains("<:["), "{tex}");
    assert!(!tex.contains(">[") && !tex.contains(">:["), "{tex}");

    // Narrow ends on the substituents read `>` / `>:` when walked from the center.
    let to_center = stereocenter(false);
    let tex = chemfig(&to_center);
    assert_draws(&to_center, &tex);
    assert!(tex.contains(">[") && tex.contains(">:["), "{tex}");
    assert!(!tex.contains("<[") && !tex.contains("<:["), "{tex}");

    // Wedges that close a ring keep their direction as well.
    for stereo in [BondStereo::SolidWedge, BondStereo::HashedWedge] {
        let mut scene = ring(&[("C", 2); 6], BondOrder::Single);
        for b in &mut scene.bonds {
            b.stereo = stereo;
        }
        assert_draws(&scene, &chemfig(&scene));
    }

    let mut wavy = stereocenter(true);
    wavy.bonds[1].stereo = BondStereo::Wavy;
    wavy.bonds[2].stereo = BondStereo::None;
    let tex = export_chemfig(&wavy, &ChemfigOptions { standalone: true, ..Default::default() });
    assert_draws(&wavy, &tex);
    assert!(tex.contains("decorate,decoration={snake"), "{tex}");
    assert!(tex.contains("\\usetikzlibrary{decorations.pathmorphing}"), "{tex}");
}

#[test]
fn charges_isotopes_and_hydrogens_are_attached_to_the_right_atom() {
    let label = |edit: fn(&mut SceneAtom)| {
        let mut s = ethanol();
        edit(&mut s.atoms[2]);
        let tex = chemfig(&s);
        assert_draws(&s, &tex);
        chemfig_bodies(&tex).remove(0)
    };
    let alkoxide = label(|a| {
        a.implicit_h = 0;
        a.formal_charge = -1;
    });
    assert_eq!(alkoxide, "-[:30]-[:-30,,,1]O|{{}^{-}}");
    let ammonium = label(|a| {
        a.element = "N".into();
        a.implicit_h = 3;
        a.formal_charge = 1;
    });
    assert_eq!(ammonium, "-[:30]-[:-30,,,1]N|{H_3{}^{+}}");
    let carbon_13 = label(|a| {
        a.element = "C".into();
        a.implicit_h = 3;
        a.isotope = Some(13);
    });
    // The bond ends at the second part, the element, and not at the mass number.
    assert!(carbon_13.starts_with("-[:30]-[:-30,,,2"), "{carbon_13}");
    assert!(carbon_13.ends_with("{{}^{13}}|C|H_3"), "{carbon_13}");
    let dication = label(|a| {
        a.element = "S".into();
        a.implicit_h = 0;
        a.formal_charge = 2;
    });
    assert!(dication.ends_with("S|{{}^{2+}}"), "{dication}");
}

#[test]
fn parenthesized_substituent_labels_attach_to_anchor_atom() {
    let custom_right = |text: &str| {
        let mut s = ethanol();
        s.atoms[2].element = "C".into();
        s.atoms[2].implicit_h = 0;
        s.atoms[2].label_override = Some(text.into());
        let tex = chemfig(&s);
        assert_escaped(&tex);
        assert_draws(&s, &tex);
        chemfig_bodies(&tex).remove(0)
    };

    // `(CH3)3C` must attach to `C` (part 2), never to `"("` (part 1).
    let tbu = custom_right("(CH3)3C");
    assert!(tbu.starts_with("-[:30]-[:-30,,,2"), "{tbu}");
    assert!(tbu.ends_with("]{(CH_3)_3}|C"), "{tbu}");

    let tms = custom_right("(CH3)3Si");
    assert!(tms.starts_with("-[:30]-[:-30,,,2"), "{tms}");
    assert!(tms.ends_with("]{(CH_3)_3}|Si"), "{tms}");

    let phosphonate = custom_right("(MeO)2P(O)");
    assert!(phosphonate.starts_with("-[:30]-[:-30,,,2"), "{phosphonate}");
    assert!(phosphonate.ends_with("]{(MeO)_2}|P|{(O)}"), "{phosphonate}");

    let diisopropylamino = custom_right("((CH3)2CH)2N");
    assert!(diisopropylamino.starts_with("-[:30]-[:-30,,,2"), "{diisopropylamino}");
    assert!(diisopropylamino.ends_with("]{((CH_3)_2CH)_2}|N"), "{diisopropylamino}");

    let fully_paren = custom_right("(CH3)");
    assert!(fully_paren.starts_with("-[:30]-[:-30,,,2"), "{fully_paren}");
    assert!(fully_paren.ends_with("]{(}|C|{H_3)}"), "{fully_paren}");
}

#[test]
fn separate_fragments_become_separate_formulas() {
    let mut s = ethanol();
    let mut sodium = SceneGraph::default();
    atom(&mut sodium, "Na", 0, 0.0, 0.0);
    sodium.atoms[0].formal_charge = 1;
    append(&mut s, &sodium, 60.0, 0.0);
    let tex = chemfig(&s);
    assert_eq!(chemfig_bodies(&tex).len(), 2);
    assert!(tex.contains("Na|{{}^{+}}"), "{tex}");
    assert!(!tex.contains("\\schemestart"));
}

#[test]
fn reaction_schemes_keep_order_plus_signs_and_escaped_conditions() {
    let mut s = ethanol();
    append(&mut s, &fused_hexagons(&[(0, 0)]), 80.0, 0.0);
    append(&mut s, &ethanol(), 220.0, 0.0);
    add_arrow(
        &mut s,
        arrow(ArrowKind::Straight, (110.0, 0.0), (200.0, 0.0)),
        "#1 cat_A {5%} & $",
        "[95% yield]",
    );
    s.text_boxes.push(TextBox {
        id: TextBoxId(1),
        pos: Point2D::new(230.0, -30.0),
        content: RichText::plain("3a & 50%"),
        font_size_pt: 8.0,
        align: TextAlign::Center,
        bg_fill_hex: None,
        padding_pt: 0.0,
    });
    let tex = chemfig(&s);
    assert_escaped(&tex);
    let find = |what: &str| tex.find(what).unwrap_or_else(|| panic!("no {what} in\n{tex}"));
    let order = [
        find("\\schemestart"),
        find("\\chemfig{"),
        find("\\+"),
        find("\\arrow{->"),
        find("\\chemname{\\chemfig{"),
        find("\\schemestop"),
    ];
    assert!(order.is_sorted(), "{order:?} in\n{tex}");
    // Above first, then below. Brackets are wrapped so that they do not end the argument.
    assert!(
        tex.contains("\\arrow{->[\\#1 cat\\_A \\{5\\%\\} \\& \\$][{[95\\% yield]}]}"),
        "{tex}"
    );
    assert!(tex.contains("}{3a \\& 50\\%}"), "{tex}");
    assert_eq!(chemfig_bodies(&tex).len(), 3);
}

#[test]
fn every_arrow_kind_has_a_scheme_counterpart() {
    for (kind, expected) in [
        (ArrowKind::Straight, "\\arrow{->}"),
        (ArrowKind::Equilibrium, "\\arrow{<=>}"),
        (ArrowKind::Resonance, "\\arrow{<->}"),
        (ArrowKind::Retrosynthetic, "-{Implies},double"),
        (ArrowKind::BlockWide, "line width=2bp"),
    ] {
        let mut s = ethanol();
        append(&mut s, &ethanol(), 120.0, 0.0);
        add_arrow(&mut s, arrow(kind, (40.0, 0.0), (105.0, 0.0)), "", "");
        let tex = chemfig(&s);
        assert!(tex.contains(expected), "{kind:?} in\n{tex}");
        assert_escaped(&tex);
    }
}

/// A square A -> B -> C -> D -> A plus a retrosynthetic arrow from B. chemfig adds the style of the
/// last ordinary arrow to arrows that close a cycle, unless those are written last.
#[test]
fn cyclic_schemes_close_with_a_plain_arrow_between_named_compounds() {
    let mut s = SceneGraph::default();
    for (x, y) in [(0.0, 0.0), (120.0, 0.0), (120.0, -120.0), (0.0, -120.0), (240.0, 0.0)] {
        append(&mut s, &ethanol(), x, y);
    }
    let kinds = [
        (ArrowKind::Straight, (40.0, 0.0), (100.0, 0.0)),
        (ArrowKind::Straight, (130.0, -25.0), (130.0, -95.0)),
        (ArrowKind::Straight, (100.0, -120.0), (40.0, -120.0)),
        (ArrowKind::Straight, (10.0, -95.0), (10.0, -25.0)),
        (ArrowKind::Retrosynthetic, (160.0, 0.0), (220.0, 0.0)),
    ];
    for (kind, start, end) in kinds {
        add_arrow(&mut s, arrow(kind, start, end), "", "");
    }
    let tex = chemfig(&s);
    let arrows: Vec<&str> =
        tex.lines().map(str::trim).filter(|l| l.starts_with("\\arrow(")).collect();
    assert_eq!(arrows.len(), 5, "{tex}");
    assert_eq!(chemfig_bodies(&tex).len(), 5, "each compound is drawn once");
    let closing: Vec<usize> = (0..5).filter(|&i| arrows[i].contains("--@")).collect();
    assert_eq!(closing, [4], "the closing arrow is written last:\n{tex}");
    assert!(!arrows[4].contains("double"));

    // Every referenced compound has been named before.
    let mut named = BTreeSet::new();
    for line in arrows {
        let names = line.trim_start_matches("\\arrow(").split(')').next().expect("names");
        let (from, to) = names.split_once("--").expect("from--to");
        for name in [from, to] {
            match name.strip_prefix('@') {
                Some(known) => assert!(named.contains(known), "{known} is unknown in\n{tex}"),
                None => assert!(named.insert(name), "{name} is named twice in\n{tex}"),
            }
        }
    }
}

#[test]
fn latex_specials_are_escaped_everywhere() {
    assert_eq!(escape_latex("# $ % & _ { }"), "\\# \\$ \\% \\& \\_ \\{ \\}");
    assert_eq!(
        escape_latex("a\\b~c^d"),
        "a\\textbackslash{}b\\textasciitilde{}c\\textasciicircum{}d"
    );
    assert_eq!(escape_latex("<x>\n\u{7}y"), "\\ensuremath{<}x\\ensuremath{>} y");

    let mut s = ethanol();
    s.atoms[2].label_override = Some("R#$%&{}".into());
    let tex = chemfig(&s);
    assert_escaped(&tex);
    for escaped in ["\\#", "\\$", "\\%", "\\&", "\\{", "\\}"] {
        assert!(chemfig_bodies(&tex)[0].contains(escaped), "{escaped} in\n{tex}");
    }
    assert_draws(&s, &tex);
    assert_escaped(&export_tikz_standalone(&s));

    // Text in comments cannot break out of them.
    let mut s = ethanol();
    s.text_boxes.push(TextBox {
        id: TextBoxId(1),
        pos: Point2D::new(900.0, 900.0),
        content: RichText::plain("far away\n\\input{x}"),
        font_size_pt: 8.0,
        align: TextAlign::Left,
        bg_fill_hex: None,
        padding_pt: 0.0,
    });
    assert!(!code_of(&chemfig(&s)).contains("\\input"));
}

#[test]
fn chemfig_options_and_omissions() {
    let mut s = ethanol();
    s.atoms[2].color = Some("#D32F2F".into());
    add_arrow(&mut s, arrow(ArrowKind::CurvedMechanism, (0.0, 0.0), (20.0, 10.0)), "", "");

    let fragment = chemfig(&s);
    assert!(!fragment.contains("\\documentclass"));
    assert!(fragment.contains("\\setchemfig{atom sep=14.4bp"), "{fragment}");
    assert!(fragment.contains("[HTML]{D32F2F}"), "{fragment}");
    assert!(fragment.contains("% not representable in chemfig, omitted: 1 curved arrow"));

    let document = export_chemfig(
        &s,
        &ChemfigOptions { standalone: true, include_settings: false, include_colors: false },
    );
    assert!(document.starts_with("\\documentclass"), "{document}");
    assert!(document.contains("\\usepackage{chemfig}"));
    assert!(document.trim_end().ends_with("\\end{document}"));
    assert!(!document.contains("\\setchemfig") && !document.contains("D32F2F"));

    let mut broken = ethanol();
    broken.bonds[0].end = AtomId(99);
    assert!(chemfig(&broken).lines().all(|l| l.is_empty() || l.starts_with('%')));
    assert!(chemfig(&broken).contains("% export failed"));
    assert!(export_tikz_standalone(&broken).contains("% export failed"));
    assert_eq!(chemfig_bodies(&chemfig(&SceneGraph::default())).len(), 0);
}

#[test]
fn every_bundled_style_sets_its_own_line_weights() {
    let styles = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../styles");
    let mut settings = BTreeSet::new();
    for entry in std::fs::read_dir(styles).expect("styles directory") {
        let path = entry.expect("entry").path();
        let id = path.file_stem().and_then(|s| s.to_str()).expect("style id");
        let mut s = ethanol();
        s.style_id = id.to_owned();
        let tex = chemfig(&s);
        assert!(!tex.contains("export failed"), "{id}: {tex}");
        settings.insert(tex.lines().find(|l| l.starts_with("\\setchemfig")).map(str::to_owned));
        assert!(export_tikz_standalone(&s).contains("\\path[draw="), "{id}");
    }
    assert!(settings.len() > 1, "styles are ignored");
}

#[test]
fn tikz_export_is_a_complete_document_with_every_line() {
    let mut s = stereocenter(true);
    s.atoms[2].formal_charge = -1;
    s.atoms[2].implicit_h = 0;
    add_arrow(&mut s, arrow(ArrowKind::CurvedMechanism, (0.0, 0.0), (20.0, 10.0)), "", "");
    let tex = export_tikz_standalone(&s);
    assert!(tex.starts_with("\\documentclass[tikz"), "{tex}");
    assert!(tex.contains("\\begin{tikzpicture}") && tex.contains("\\end{tikzpicture}"));
    assert!(tex.trim_end().ends_with("\\end{document}"));
    assert_escaped(&tex);
    // The native drawing has no omissions: the curved arrow is a Bezier path.
    assert!(tex.contains(".. controls"), "{tex}");
    assert!(!tex.contains("omitted"));

    // Benzene is six outer and three inner lines.
    let benzene = export_tikz_standalone(&{
        let mut b = fused_hexagons(&[(0, 0)]);
        for (i, bond) in b.bonds.iter_mut().enumerate() {
            bond.order = if i % 2 == 0 { BondOrder::Double } else { BondOrder::Single };
        }
        b
    });
    assert_eq!(benzene.matches("\\path[draw=").count(), 9, "{benzene}");
}

/// TeX drops a space at the start of a node, and the run after a subscript starts with one.
#[test]
fn tikz_text_runs_keep_their_outer_spaces() {
    let mut s = ethanol();
    let mut labelled = arrow(ArrowKind::Straight, (60.0, 0.0), (160.0, 0.0));
    labelled.above_label = Some(RichText::from_markup("Pd(PPh_3)_4 (5 mol%)"));
    s.arrows.push(labelled);
    let tex = export_tikz_standalone(&s);
    assert!(tex.contains("{~(5 mol\\%)}"), "{tex}");
    assert!(!tex.contains("{ "), "{tex}");
}

/// Long chains and large rings neither overflow the stack nor nest deeply.
#[test]
fn large_molecules_stay_shallow() {
    let mut s = SceneGraph::default();
    let mut previous = None;
    for i in 0..3000_u32 {
        let x = f64::from(i % 1000) * COS30;
        let y = f64::from(i / 1000) * 3.0 + f64::from(i % 2) * 0.5;
        let id = atom(&mut s, "C", 2, x, y);
        if let Some(p) = previous {
            bond(&mut s, p, id, BondOrder::Single);
        }
        previous = Some(id);
    }
    let body = chemfig_bodies(&chemfig(&s)).remove(0);
    let (mut depth, mut deepest) = (0_i32, 0_i32);
    for c in body.chars() {
        depth += i32::from(c == '(') - i32::from(c == ')');
        deepest = deepest.max(depth);
    }
    assert!(deepest <= 12, "nesting depth {deepest}");
    assert_eq!(draw(&body).at.len(), 3000);
}

#[test]
fn red12_p1_2_slanted_and_vertical_arrow_labels_with_brackets_keep_rotation_unbraced() {
    // 1. Slanted (45 deg) arrow carrying bracketed complex `[Pd(PPh3)4]` above and colored
    //    condition (`\textcolor[HTML]{...}`) below.
    let mut slanted = ethanol();
    append(&mut slanted, &ethanol(), 120.0, 120.0);
    let mut arr = arrow(ArrowKind::Straight, (40.0, 30.0), (100.0, 90.0));
    arr.above_label = Some(RichText::plain("[Pd(PPh3)4]"));
    arr.below_label = Some(RichText {
        runs: vec![chem_model::RichRun {
            text: "cat.".to_owned(),
            bold: false,
            italic: false,
            script: chem_model::TextScript::Normal,
            color: Some("#0000ff".to_owned()),
        }],
    });
    slanted.arrows.push(arr);
    let tex_slanted = chemfig(&slanted);
    assert_escaped(&tex_slanted);
    assert!(
        !tex_slanted.contains("[{*{0."),
        "rotation `{{0...}}` must NOT be wrapped in outer braces:\n{tex_slanted}"
    );
    assert!(
        tex_slanted.contains("[*{0.south east}{[Pd(PPh3)4]}]"),
        "expected unbraced rotation before braced bracketed label:\n{tex_slanted}"
    );
    assert!(
        tex_slanted.contains("[*{0.north west}{\\textcolor[HTML]{0000FF}{cat.}}]"),
        "expected unbraced rotation before braced \\textcolor[HTML] label:\n{tex_slanted}"
    );

    // 2. Vertical arrow carrying a bracketed condition label.
    let mut vertical = ethanol();
    append(&mut vertical, &ethanol(), 0.0, -120.0);
    add_arrow(
        &mut vertical,
        arrow(ArrowKind::Straight, (10.0, -30.0), (10.0, -90.0)),
        "[Ni(cod)2]",
        "",
    );
    let tex_vert = chemfig(&vertical);
    assert_escaped(&tex_vert);
    assert!(
        !tex_vert.contains("[{*{0."),
        "vertical arrow rotation must NOT be wrapped in outer braces:\n{tex_vert}"
    );
    assert!(
        tex_vert.contains("[*{0.180}{[Ni(cod)2]}]") || tex_vert.contains("[*{0.0}{[Ni(cod)2]}]"),
        "expected unbraced vertical rotation before braced label:\n{tex_vert}"
    );
}

#[test]
fn red12_p1_3_ring_closure_hook_joins_multiple_tikz_options_into_single_group() {
    let assert_hooks_have_at_most_three_args = |tex: &str| {
        let mut found_closing = 0usize;
        let bytes = tex.as_bytes();
        let mut i = 0usize;
        while i + 2 < bytes.len() {
            if bytes[i] == b'?' && bytes[i + 1] == b'[' {
                let start = i + 2;
                let mut depth = 0i32;
                let mut j = start;
                let mut top_commas = 0usize;
                while j < bytes.len() {
                    match bytes[j] {
                        b'{' => depth += 1,
                        b'}' => depth -= 1,
                        b',' if depth == 0 => top_commas += 1,
                        b']' if depth == 0 => break,
                        _ => {}
                    }
                    j += 1;
                }
                let hook = &tex[start..j];
                if hook.contains(',') {
                    found_closing += 1;
                    assert!(
                        top_commas <= 2,
                        "chemfig closing hook must have at most 3 args (name, bond, tikz), got `{hook}` in:\n{tex}"
                    );
                }
                i = j + 1;
            } else {
                i += 1;
            }
        }
        assert!(found_closing >= 1, "expected at least one styled closing hook in:\n{tex}");
    };

    // 1. Ring where every bond is bold + colored (>= 2 TikZ options on the closing hook).
    let mut bold_colored = fused_hexagons(&[(0, 0)]);
    for b in &mut bold_colored.bonds {
        b.order = BondOrder::Single;
        b.bold = true;
        b.color = Some("#ff0000".to_owned());
    }
    let tex_bc = chemfig(&bold_colored);
    assert_escaped(&tex_bc);
    assert_hooks_have_at_most_three_args(&tex_bc);
    assert!(
        tex_bc.contains("?[r1,{-},{line width=2bp,color={rgb,255:red,255;green,0;blue,0}}]"),
        "expected joined bold+color TikZ options in single group:\n{tex_bc}"
    );

    // 2. Ring where every bond is wavy (`decorate` + `decoration={snake,...}` = 2 TikZ options).
    let mut wavy_ring = fused_hexagons(&[(0, 0)]);
    for b in &mut wavy_ring.bonds {
        b.order = BondOrder::Single;
        b.stereo = BondStereo::Wavy;
    }
    let tex_wavy = chemfig(&wavy_ring);
    assert_escaped(&tex_wavy);
    assert_hooks_have_at_most_three_args(&tex_wavy);
    assert!(
        tex_wavy.contains("decorate,decoration={snake,"),
        "expected joined wavy TikZ options in single group:\n{tex_wavy}"
    );
}

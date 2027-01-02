//! Publication-grade 2D NMR contour plot vector export (standalone `SVG` + strict `PDF 1.4` via
//! `krilla` with outlined bundled-font glyphs).
//!
//! Conventions:
//! - Contour segments are `[f2_a, f1_a, f2_b, f1_b]` in axis units (ppm).
//! - F2 runs along the bottom, high δ left -> low δ right. F1 runs along the right edge, low δ
//!   top -> high δ bottom, so a homonuclear diagonal rises from bottom-left to top-right.
//! - The optional F2 projection is docked above the plot and the optional F1 projection to its
//!   left, both sharing the plot's axis scale exactly.
//! - For `DOSY`, F1 is a diffusion axis: `f1_min_ppm` / `f1_max_ppm` carry the diffusion values,
//!   `f1_nucleus` is used verbatim as the axis title, and `f1_freq_mhz` is ignored.

use std::fmt::Write as _;

use chem_layout::{GlyphOutline, PathVerb, RichTextStyle, ShapedRichText, TextShaper};
use chem_model::{RichRun, RichText, TextAlign, TextScript};
use krilla::color::rgb;
use krilla::configure::{ConfigurationBuilder, PdfVersion};
use krilla::geom::{PathBuilder, Size};
use krilla::metadata::Metadata;
use krilla::num::NormalizedF32;
use krilla::page::PageSettings;
use krilla::paint::{Fill, FillRule, LineCap, LineJoin, Stroke, StrokeDash};
use krilla::surface::Surface;
use krilla::{Document, SerializeSettings};

use crate::RenderError;

pub(crate) const COLOR_AXIS: u32 = 0x1F29_37FF;
pub(crate) const COLOR_MUTED: u32 = 0x4B55_63FF;
const COLOR_TRACE: u32 = 0x0F17_2AFF;
const COLOR_WHITE: u32 = 0xFFFF_FFFF;

/// SVG id of the opaque canvas group (skipped when the plot is composed onto a larger page).
pub(crate) const BACKGROUND_GROUP_ID: &str = "nmr2d-frames";

const TICK_SIZE_PT: f64 = 7.5;
const PEAK_LABEL_SIZE_PT: f64 = 6.0;
/// Coordinates are snapped to 1/100 pt before contour segments are joined into polylines.
const SNAP_PER_PT: f64 = 100.0;

/// 2D NMR experiment family.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Spectrum2DExperiment {
    Cosy,
    Hsqc,
    Hmbc,
    Noesy,
    Roesy,
    Tocsy,
    Dosy,
}

impl Spectrum2DExperiment {
    /// Conventional upper-case acronym (`"HSQC"`).
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Cosy => "COSY",
            Self::Hsqc => "HSQC",
            Self::Hmbc => "HMBC",
            Self::Noesy => "NOESY",
            Self::Roesy => "ROESY",
            Self::Tocsy => "TOCSY",
            Self::Dosy => "DOSY",
        }
    }
}

/// One contour level as loose line segments `[f2_a, f1_a, f2_b, f1_b]` in axis units (ppm).
#[derive(Clone, Debug, PartialEq)]
pub struct ContourLevelPlot {
    pub is_positive: bool,
    /// Colour of this level alone, in place of the one for its sign.
    pub rgba: Option<u32>,
    pub segments: Vec<[f32; 4]>,
}

/// Annotated 2D cross peak. An empty `label` draws the marker only.
#[derive(Clone, Debug, PartialEq)]
pub struct CrossPeakLabel {
    pub f2_ppm: f64,
    pub f1_ppm: f64,
    pub label: String,
}

/// Complete specification for exporting a publication-grade 2D NMR contour figure.
#[derive(Clone, Debug, PartialEq)]
pub struct Spectrum2DExportSpec {
    pub title: String,
    pub experiment_type: Spectrum2DExperiment,
    /// Direct-dimension nucleus (`"1H"`).
    pub f2_nucleus: String,
    /// Indirect-dimension nucleus (`"13C"`), or the diffusion axis title for `DOSY`.
    pub f1_nucleus: String,
    pub f2_freq_mhz: f64,
    pub f1_freq_mhz: f64,
    pub solvent: Option<String>,
    pub f2_min_ppm: f64,
    pub f2_max_ppm: f64,
    pub f1_min_ppm: f64,
    pub f1_max_ppm: f64,
    pub width_pt: f64,
    pub height_pt: f64,
    /// `0xRRGGBBAA` stroke color of positive contours.
    pub positive_color_rgba: u32,
    /// `0xRRGGBBAA` stroke color of negative contours.
    pub negative_color_rgba: u32,
    pub levels: Vec<ContourLevelPlot>,
    /// `(ppm, intensity)` trace docked above the plot.
    pub f2_projection: Option<Vec<(f64, f64)>>,
    /// `(ppm, intensity)` trace docked left of the plot.
    pub f1_projection: Option<Vec<(f64, f64)>>,
    pub cross_peaks: Vec<CrossPeakLabel>,
}

impl Spectrum2DExportSpec {
    /// Docks an external high-resolution 1D NMR spectrum onto the direct (F2, top) margin,
    /// preserving true multiplet splittings instead of a coarse 2D matrix `|v|` skyline projection.
    pub fn dock_external_f2_1d(&mut self, spec_1d: &crate::spectrum::SpectrumExportSpec) {
        let trace = extract_external_1d_trace(spec_1d);
        if trace.len() >= 2 {
            self.f2_projection = Some(trace);
        }
    }

    /// Docks an external high-resolution 1D NMR spectrum onto the indirect (F1, left) margin
    /// (e.g., 126 MHz `13C{1H}`, `19F`, `31P`, or homonuclear `1H`).
    pub fn dock_external_f1_1d(&mut self, spec_1d: &crate::spectrum::SpectrumExportSpec) {
        let trace = extract_external_1d_trace(spec_1d);
        if trace.len() >= 2 {
            self.f1_projection = Some(trace);
        }
    }

    /// Builder returning `self` with external high-resolution 1D spectra docked on F2 and/or F1.
    #[must_use]
    pub fn with_external_1d_projections(
        mut self,
        f2_1d: Option<&crate::spectrum::SpectrumExportSpec>,
        f1_1d: Option<&crate::spectrum::SpectrumExportSpec>,
    ) -> Self {
        if let Some(s2) = f2_1d {
            self.dock_external_f2_1d(s2);
        }
        if let Some(s1) = f1_1d {
            self.dock_external_f1_1d(s1);
        }
        self
    }
}

/// Extracts finite `(ppm, intensity)` samples from a high-resolution 1D [`crate::spectrum::SpectrumExportSpec`]
/// sorted descending in chemical shift for docking onto a 2D spectrum's F2 or F1 margin.
#[must_use]
pub fn extract_external_1d_trace(
    spec_1d: &crate::spectrum::SpectrumExportSpec,
) -> Vec<(f64, f64)> {
    let mut pts: Vec<(f64, f64)> = spec_1d
        .ppm_axis
        .iter()
        .zip(&spec_1d.intensity)
        .filter_map(|(&p, &y)| (p.is_finite() && y.is_finite()).then_some((p, y)))
        .collect();
    pts.sort_by(|a, b| b.0.total_cmp(&a.0));
    pts
}

/// Paired `(f2_projection, f1_projection)` 1D margin traces as `(ppm, intensity)` vectors.
pub type ProjectionTracePair = (Vec<(f64, f64)>, Vec<(f64, f64)>);

/// Computes fallback `(f2_skyline, f1_skyline)` `max(|v|)` projections from a row-major (`n_f1 * n_f2`)
/// 2D spectral matrix when no external high-resolution 1D spectrum is available.
pub fn skyline_projections_from_matrix(
    f2_ppm: &[f64],
    f1_ppm: &[f64],
    matrix_f1_major: &[f64],
) -> Result<ProjectionTracePair, RenderError> {
    let n2 = f2_ppm.len();
    let n1 = f1_ppm.len();
    if n2 < 2 || n1 < 2 || matrix_f1_major.len() != n1.saturating_mul(n2) {
        return Err(RenderError::Svg(format!(
            "invalid 2D matrix shape {}x{} for {} values",
            n1,
            n2,
            matrix_f1_major.len()
        )));
    }
    let mut f2_sky = vec![0.0_f64; n2];
    let mut f1_sky = vec![0.0_f64; n1];
    for (r, &p1) in f1_ppm.iter().enumerate() {
        if !p1.is_finite() {
            continue;
        }
        let row = &matrix_f1_major[r * n2..(r + 1) * n2];
        let mut row_max = 0.0_f64;
        for (c, (&p2, &v)) in f2_ppm.iter().zip(row).enumerate() {
            if p2.is_finite() && v.is_finite() {
                let av = v.abs();
                row_max = row_max.max(av);
                f2_sky[c] = f2_sky[c].max(av);
            }
        }
        f1_sky[r] = row_max;
    }
    let f2_trace: Vec<(f64, f64)> = f2_ppm
        .iter()
        .copied()
        .zip(f2_sky)
        .filter(|(p, _)| p.is_finite())
        .collect();
    let f1_trace: Vec<(f64, f64)> = f1_ppm
        .iter()
        .copied()
        .zip(f1_sky)
        .filter(|(p, _)| p.is_finite())
        .collect();
    Ok((f2_trace, f1_trace))
}

// -------------------------------------------------------------------------------------------------
// Device-independent vector draw list shared by the SVG and PDF backends and by `si_pdf`.
// -------------------------------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub(crate) struct RectOp {
    pub x: f64,
    pub y: f64,
    pub w: f64,
    pub h: f64,
    pub fill_rgba: Option<u32>,
    pub stroke_rgba: Option<u32>,
    pub stroke_width_pt: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Subpath {
    pub points: Vec<(f64, f64)>,
    pub closed: bool,
}

#[derive(Clone, Debug)]
pub(crate) struct PathOp {
    pub subpaths: Vec<Subpath>,
    pub stroke_rgba: u32,
    pub stroke_width_pt: f64,
    pub dash: Option<[f32; 2]>,
}

impl PathOp {
    pub(crate) fn polyline(points: Vec<(f64, f64)>, stroke_rgba: u32, stroke_width_pt: f64) -> Self {
        Self {
            subpaths: vec![Subpath {
                points,
                closed: false,
            }],
            stroke_rgba,
            stroke_width_pt,
            dash: None,
        }
    }
}

#[derive(Clone, Debug)]
pub(crate) struct LabelOp {
    pub x: f64,
    pub y: f64,
    pub text: RichText,
    pub size_pt: f64,
    pub bold: bool,
    pub align: TextAlign,
    pub color_rgba: u32,
    /// Rotates the label 90 degrees counter-clockwise about its anchor (reads bottom to top).
    pub vertical: bool,
}

#[derive(Clone, Debug)]
pub(crate) enum DrawOp {
    Rect(RectOp),
    Path(PathOp),
    Label(LabelOp),
}

#[derive(Clone, Debug)]
pub(crate) struct DrawGroup {
    pub id: &'static str,
    pub ops: Vec<DrawOp>,
}

/// Shapes rich text into glyph geometry; the flag requests vector outlines (vs. metrics only).
pub(crate) type ShapeFn<'a> = dyn FnMut(&RichText, &RichTextStyle, bool) -> ShapedRichText + 'a;

// -------------------------------------------------------------------------------------------------
// Scientific text helpers.
// -------------------------------------------------------------------------------------------------

fn push_char(runs: &mut Vec<RichRun>, ch: char, like: &RichRun, script: TextScript) {
    if let Some(last) = runs.last_mut()
        && last.script == script
        && last.bold == like.bold
        && last.italic == like.italic
        && last.color == like.color
    {
        last.text.push(ch);
        return;
    }
    runs.push(RichRun {
        text: ch.to_string(),
        script,
        ..like.clone()
    });
}

/// Maps Unicode super-/subscript characters to styled runs (so they never depend on a font
/// carrying the precomposed glyph) and drops control characters other than `\n`.
pub(crate) fn normalize_scripts(text: &RichText) -> RichText {
    let mut runs = Vec::new();
    for run in &text.runs {
        for ch in run.text.chars() {
            let (ch, script) = match ch {
                '¹' => ('1', TextScript::Super),
                '²' => ('2', TextScript::Super),
                '³' => ('3', TextScript::Super),
                '⁰' | '⁴'..='⁹' => (
                    char::from(b'0' + (ch as u32 - '⁰' as u32) as u8),
                    TextScript::Super,
                ),
                '⁺' => ('+', TextScript::Super),
                '⁻' => ('−', TextScript::Super),
                '₀'..='₉' => (
                    char::from(b'0' + (ch as u32 - '₀' as u32) as u8),
                    TextScript::Sub,
                ),
                '₊' => ('+', TextScript::Sub),
                '₋' => ('−', TextScript::Sub),
                '\t' => (' ', run.script),
                c if c.is_control() && c != '\n' => continue,
                c => (c, run.script),
            };
            push_char(&mut runs, ch, run, script);
        }
    }
    RichText { runs }
}

/// `"13C"` -> superscript mass number + element.
pub(crate) fn nucleus_text(nucleus: &str) -> RichText {
    let plain = RichRun::plain("");
    let mut runs = Vec::new();
    for ch in nucleus.trim().chars() {
        let script = if ch.is_ascii_digit() {
            TextScript::Super
        } else {
            TextScript::Normal
        };
        push_char(&mut runs, ch, &plain, script);
    }
    normalize_scripts(&RichText { runs })
}

/// Subscripts stoichiometric digits (`CDCl3`, `DMSO-d6`) while leaving ratios and locants
/// (`9:1`, `1,4-dioxane`) on the baseline.
pub(crate) fn chem_text(text: &str) -> RichText {
    let plain = RichRun::plain("");
    let mut runs = Vec::new();
    let mut prev = ' ';
    let mut in_sub = false;
    for ch in text.trim().chars() {
        in_sub = ch.is_ascii_digit()
            && (in_sub || prev.is_ascii_alphabetic() || matches!(prev, ')' | ']'));
        let script = if in_sub {
            TextScript::Sub
        } else {
            TextScript::Normal
        };
        push_char(&mut runs, ch, &plain, script);
        prev = ch;
    }
    normalize_scripts(&RichText { runs })
}

/// Concatenates rich text fragments.
pub(crate) fn concat(parts: impl IntoIterator<Item = RichText>) -> RichText {
    RichText {
        runs: parts.into_iter().flat_map(|p| p.runs).collect(),
    }
}

/// Acquisition clause `" (500 MHz, CDCl3)"`.
pub(crate) fn acquisition_text(mhz: &str, solvent: Option<&str>) -> RichText {
    match solvent.map(str::trim).filter(|s| !s.is_empty()) {
        Some(solv) => concat([
            RichText::plain(format!(" ({mhz} MHz, ")),
            chem_text(solv),
            RichText::plain(")"),
        ]),
        None => RichText::plain(format!(" ({mhz} MHz)")),
    }
}

/// `"1H–13C HSQC (500/126 MHz, CDCl3)"` with proper scripts.
pub(crate) fn describe_spectrum_2d(spec: &Spectrum2DExportSpec) -> RichText {
    let exp = spec.experiment_type;
    let f2 = nucleus_text(&spec.f2_nucleus);
    let homonuclear = spec.f2_nucleus.trim() == spec.f1_nucleus.trim();
    let (nuclei, mhz) = if exp == Spectrum2DExperiment::Dosy {
        (f2, format!("{:.0}", spec.f2_freq_mhz))
    } else {
        let mhz = if homonuclear {
            format!("{:.0}", spec.f2_freq_mhz)
        } else {
            format!("{:.0}/{:.0}", spec.f2_freq_mhz, spec.f1_freq_mhz)
        };
        let pair = concat([f2, RichText::plain("–"), nucleus_text(&spec.f1_nucleus)]);
        (pair, mhz)
    };
    concat([
        nuclei,
        RichText::plain(format!(" {}", exp.as_str())),
        acquisition_text(&mhz, spec.solvent.as_deref()),
    ])
}

/// Conservative sans-serif advance estimate used where no shaper is available (SVG layout).
fn approx_text_width(text: &str, size_pt: f64) -> f64 {
    let em: f64 = text
        .chars()
        .map(|c| match c {
            'i' | 'j' | 'l' | 'I' | '.' | ',' | ':' | ';' | '\'' | '|' | '!' => 0.28,
            ' ' | 'f' | 't' | 'r' | '(' | ')' | '[' | ']' | '/' | '-' => 0.34,
            'm' | 'w' | 'M' | 'W' | '@' | '%' => 0.90,
            c if c.is_ascii_uppercase() => 0.72,
            c if c.is_ascii() => 0.56,
            _ => 0.75,
        })
        .sum();
    em * size_pt
}

// -------------------------------------------------------------------------------------------------
// Plot construction.
// -------------------------------------------------------------------------------------------------

fn validate_range(axis: &str, min: f64, max: f64) -> Result<(), RenderError> {
    let ok = min.is_finite()
        && max.is_finite()
        && min.abs() <= 1e6
        && max.abs() <= 1e6
        && max - min >= 1e-6;
    if ok {
        Ok(())
    } else {
        Err(RenderError::Svg(format!(
            "invalid 2D spectrum {axis} range [{min}, {max}]"
        )))
    }
}

fn validate_spec(spec: &Spectrum2DExportSpec) -> Result<(), RenderError> {
    if !(160.0..=20_000.0).contains(&spec.width_pt) || !(140.0..=20_000.0).contains(&spec.height_pt)
    {
        return Err(RenderError::Svg(format!(
            "invalid 2D spectrum dimensions {}x{} pt (must be in [160, 20000] x [140, 20000])",
            spec.width_pt, spec.height_pt
        )));
    }
    validate_range("F2", spec.f2_min_ppm, spec.f2_max_ppm)?;
    validate_range("F1", spec.f1_min_ppm, spec.f1_max_ppm)?;
    let bad_freq = |f: f64| !f.is_finite() || f <= 0.0;
    if bad_freq(spec.f2_freq_mhz)
        || (spec.experiment_type != Spectrum2DExperiment::Dosy && bad_freq(spec.f1_freq_mhz))
    {
        return Err(RenderError::Svg(format!(
            "invalid 2D spectrometer frequencies F2={} MHz, F1={} MHz",
            spec.f2_freq_mhz, spec.f1_freq_mhz
        )));
    }
    Ok(())
}

/// Plot rectangle plus the ppm -> pt mapping shared by contours, projections, ticks and peaks.
#[derive(Clone, Copy, Debug)]
struct Frame {
    left: f64,
    top: f64,
    w: f64,
    h: f64,
    f2: (f64, f64),
    f1: (f64, f64),
}

impl Frame {
    fn x_of(&self, ppm: f64) -> f64 {
        self.left + (self.f2.1 - ppm) / (self.f2.1 - self.f2.0) * self.w
    }

    fn y_of(&self, ppm: f64) -> f64 {
        self.top + (ppm - self.f1.0) / (self.f1.1 - self.f1.0) * self.h
    }

    /// Liang-Barsky clip of a page-space segment to the plot rectangle. Coordinates so far off
    /// the page that `f64` could no longer place the crossing accurately are rejected.
    fn clip(&self, a: (f64, f64), b: (f64, f64)) -> Option<[(f64, f64); 2]> {
        if [a.0, a.1, b.0, b.1].iter().any(|v| v.abs() > 1e9) {
            return None;
        }
        let (dx, dy) = (b.0 - a.0, b.1 - a.1);
        let (mut t0, mut t1) = (0.0_f64, 1.0_f64);
        for (p, q) in [
            (-dx, a.0 - self.left),
            (dx, self.left + self.w - a.0),
            (-dy, a.1 - self.top),
            (dy, self.top + self.h - a.1),
        ] {
            if p == 0.0 {
                if q < 0.0 {
                    return None;
                }
            } else if p < 0.0 {
                t0 = t0.max(q / p);
            } else {
                t1 = t1.min(q / p);
            }
        }
        (t0 <= t1).then_some([
            (a.0 + t0 * dx, a.1 + t0 * dy),
            (a.0 + t1 * dx, a.1 + t1 * dy),
        ])
    }
}

type Node = (i32, i32);

/// Joins loose segments into maximal polylines / closed loops in linearithmic time. The output
/// order depends only on the input geometry.
fn chain_segments(segments: &[(Node, Node)]) -> Vec<Subpath> {
    let mut nodes: Vec<Node> = segments.iter().flat_map(|&(a, b)| [a, b]).collect();
    nodes.sort_unstable();
    nodes.dedup();
    let index = |p: &Node| nodes.partition_point(|n| n < p);
    let ends: Vec<[usize; 2]> = segments
        .iter()
        .map(|(a, b)| [index(a), index(b)])
        .collect();

    // Compressed adjacency: `adj[start[n]..start[n + 1]]` are the segments touching node `n`.
    let mut start = vec![0usize; nodes.len() + 1];
    for &n in ends.iter().flatten() {
        start[n + 1] += 1;
    }
    for i in 1..start.len() {
        start[i] += start[i - 1];
    }
    let mut fill = start.clone();
    let mut adj = vec![0usize; ends.len() * 2];
    for (seg, pair) in ends.iter().enumerate() {
        for &n in pair {
            adj[fill[n]] = seg;
            fill[n] += 1;
        }
    }

    let mut cursor = start.clone();
    let mut used = vec![false; ends.len()];
    let mut out = Vec::new();
    let mut walk = |from: usize| -> bool {
        let mut trail = vec![from];
        let mut at = from;
        loop {
            while cursor[at] < start[at + 1] && used[adj[cursor[at]]] {
                cursor[at] += 1;
            }
            if cursor[at] == start[at + 1] {
                break;
            }
            let seg = adj[cursor[at]];
            used[seg] = true;
            at = if ends[seg][0] == at {
                ends[seg][1]
            } else {
                ends[seg][0]
            };
            trail.push(at);
        }
        if trail.len() < 2 {
            return false;
        }
        let closed = trail.len() > 3 && at == from;
        if closed {
            trail.pop();
        }
        let points = trail
            .iter()
            .map(|&n| {
                (
                    f64::from(nodes[n].0) / SNAP_PER_PT,
                    f64::from(nodes[n].1) / SNAP_PER_PT,
                )
            })
            .collect();
        out.push(Subpath { points, closed });
        true
    };

    // Open contours first (from odd-degree ends), then whatever remains forms closed loops.
    for n in 0..nodes.len() {
        if (start[n + 1] - start[n]) % 2 == 1 {
            walk(n);
        }
    }
    for n in 0..nodes.len() {
        while walk(n) {}
    }
    out
}

fn contour_path(frame: &Frame, level: &ContourLevelPlot, stroke_rgba: u32) -> Option<PathOp> {
    let snap = |p: (f64, f64)| -> Node {
        (
            (p.0 * SNAP_PER_PT).round() as i32,
            (p.1 * SNAP_PER_PT).round() as i32,
        )
    };
    let segments: Vec<(Node, Node)> = level
        .segments
        .iter()
        .filter(|s| s.iter().all(|v| v.is_finite()))
        .filter_map(|s| {
            let [f2a, f1a, f2b, f1b] = s.map(f64::from);
            let [a, b] = frame.clip(
                (frame.x_of(f2a), frame.y_of(f1a)),
                (frame.x_of(f2b), frame.y_of(f1b)),
            )?;
            let (a, b) = (snap(a), snap(b));
            (a != b).then_some((a, b))
        })
        .collect();
    let subpaths = chain_segments(&segments);
    (!subpaths.is_empty()).then_some(PathOp {
        subpaths,
        stroke_rgba,
        stroke_width_pt: 0.45,
        dash: None,
    })
}

/// Windowed, min-max decimated projection as `(ppm, height)` with `height` in `[0, 1]`,
/// interpolating exact crop-boundary crossings when an external 1D trace extends beyond `range`.
fn projection_profile(
    trace: &[(f64, f64)],
    range: (f64, f64),
    length_pt: f64,
) -> Vec<(f64, f64)> {
    let mut all_finite: Vec<(f64, f64)> = trace
        .iter()
        .copied()
        .filter(|&(p, y)| p.is_finite() && y.is_finite())
        .collect();
    all_finite.sort_by(|a, b| b.0.total_cmp(&a.0));

    let interp_at = |(p0, y0): (f64, f64), (p1, y1): (f64, f64), boundary: f64| -> Option<(f64, f64)> {
        let dp = p1 - p0;
        if dp.abs() <= 1e-15 {
            return None;
        }
        let t = ((boundary - p0) / dp).clamp(0.0, 1.0);
        let y = (1.0 - t) * y0 + t * y1;
        y.is_finite().then_some((boundary, y))
    };

    let mut pts: Vec<(f64, f64)> = Vec::new();
    for pair in all_finite.windows(2) {
        if pair[0].0 > range.1 && pair[1].0 < range.1 {
            if let Some(hi_pt) = interp_at(pair[0], pair[1], range.1) {
                pts.push(hi_pt);
            }
            break;
        }
    }
    pts.extend(
        all_finite
            .iter()
            .copied()
            .filter(|&(p, _)| p >= range.0 && p <= range.1),
    );
    for pair in all_finite.windows(2) {
        if pair[0].0 > range.0 && pair[1].0 < range.0 {
            if let Some(lo_pt) = interp_at(pair[0], pair[1], range.0) {
                pts.push(lo_pt);
            }
            break;
        }
    }

    let buckets = (length_pt * 2.0).round().clamp(80.0, 2000.0) as usize;
    if pts.len() > buckets * 2 {
        let n = pts.len();
        let mut kept = Vec::with_capacity(buckets * 2);
        for b in 0..buckets {
            let bucket = &pts[b * n / buckets..(b + 1) * n / buckets];
            let by_y = |a: &(usize, &(f64, f64)), b: &(usize, &(f64, f64))| a.1.1.total_cmp(&b.1.1);
            let lo = bucket.iter().enumerate().min_by(by_y).map(|(i, _)| i);
            let hi = bucket.iter().enumerate().max_by(by_y).map(|(i, _)| i);
            if let (Some(lo), Some(hi)) = (lo, hi) {
                kept.push(bucket[lo.min(hi)]);
                if lo != hi {
                    kept.push(bucket[lo.max(hi)]);
                }
            }
        }
        pts = kept;
    }

    // Normalize by the absolute maximum first so 1e308 inputs cannot overflow the span.
    let abs_max = pts.iter().fold(0.0_f64, |m, p| m.max(p.1.abs()));
    let norm = if abs_max > 0.0 { abs_max } else { 1.0 };
    let lo = pts.iter().fold(0.0_f64, |m, p| m.min(p.1 / norm));
    let hi = pts.iter().fold(0.0_f64, |m, p| m.max(p.1 / norm));
    let span = (hi - lo).max(1e-12);
    for p in &mut pts {
        p.1 = (p.1 / norm - lo) / span;
    }
    pts
}

/// Clean 1/2/5 x 10^k major step targeting ~`target` ticks over `span`.
fn nice_step(span: f64, target: f64) -> f64 {
    let raw = span / target.max(2.0);
    let mag = 10.0_f64.powf(raw.log10().floor());
    let norm = raw / mag;
    let nice = if norm <= 1.5 {
        1.0
    } else if norm <= 3.0 {
        2.0
    } else if norm <= 7.0 {
        5.0
    } else {
        10.0
    };
    nice * mag
}

/// Axis ticks as `(value, Some(label) for major ticks)`.
fn axis_ticks(range: (f64, f64), length_pt: f64) -> Vec<(f64, Option<String>)> {
    let span = range.1 - range.0;
    let major = nice_step(span, (length_pt / 42.0).clamp(2.0, 12.0));
    let minor = major / 5.0;
    let decimals = (-(major.log10() + 1e-9).floor()).clamp(0.0, 8.0) as usize;
    let first = (range.0 / minor - 1e-6).ceil();
    let count = ((range.1 / minor + 1e-6).floor() - first).clamp(0.0, 400.0) as u32;
    (0..=count)
        .map(|i| {
            let k = first + f64::from(i);
            let value = k * minor;
            let label = (k.rem_euclid(5.0) == 0.0).then(|| {
                let snapped = if value.abs() < minor * 1e-3 { 0.0 } else { value };
                format!("{snapped:.decimals$}")
            });
            (value.clamp(range.0, range.1), label)
        })
        .collect()
}

fn label(x: f64, y: f64, text: RichText, size_pt: f64, align: TextAlign, color_rgba: u32) -> LabelOp {
    LabelOp {
        x,
        y,
        text,
        size_pt,
        bold: false,
        align,
        color_rgba,
        vertical: false,
    }
}

fn axis_title(nucleus: &str) -> RichText {
    let nuc = nucleus_text(nucleus);
    if nuc.is_empty() {
        RichText::plain("Chemical Shift (ppm)")
    } else {
        concat([nuc, RichText::plain(" Chemical Shift (ppm)")])
    }
}

/// Coarse map of contour ink so labels can avoid sitting on top of the contours.
struct InkGrid {
    origin: (f64, f64),
    cell: f64,
    cols: usize,
    rows: usize,
    inked: Vec<bool>,
}

impl InkGrid {
    fn new<'a>(frame: &Frame, paths: impl IntoIterator<Item = &'a DrawOp>) -> Self {
        let cell = (frame.w.max(frame.h) / 1000.0).max(1.5);
        let cols = (frame.w / cell).ceil() as usize + 1;
        let rows = (frame.h / cell).ceil() as usize + 1;
        let mut grid = Self {
            origin: (frame.left, frame.top),
            cell,
            cols,
            rows,
            inked: vec![false; cols * rows],
        };
        for op in paths {
            let DrawOp::Path(path) = op else { continue };
            for sub in &path.subpaths {
                let closing = sub.closed.then(|| sub.points.last().zip(sub.points.first()));
                let edges = sub.points.windows(2).map(|w| (w[0], w[1]));
                for (a, b) in edges.chain(closing.flatten().map(|(a, b)| (*a, *b))) {
                    let steps = ((b.0 - a.0).hypot(b.1 - a.1) / cell).ceil().max(1.0) as u32;
                    for i in 0..=steps {
                        let t = f64::from(i) / f64::from(steps);
                        let (c, r) = grid.cell_of(a.0 + t * (b.0 - a.0), a.1 + t * (b.1 - a.1));
                        grid.inked[r * cols + c] = true;
                    }
                }
            }
        }
        grid
    }

    fn cell_of(&self, x: f64, y: f64) -> (usize, usize) {
        let at = |v: f64, n: usize| ((v / self.cell).floor().max(0.0) as usize).min(n - 1);
        (
            at(x - self.origin.0, self.cols),
            at(y - self.origin.1, self.rows),
        )
    }

    /// Approximate inked area under the box `[x0, y0, x1, y1]`.
    fn area_under(&self, b: &[f64; 4]) -> f64 {
        let (c0, r0) = self.cell_of(b[0], b[1]);
        let (c1, r1) = self.cell_of(b[2], b[3]);
        let cells = (r0..=r1)
            .flat_map(|r| &self.inked[r * self.cols + c0..=r * self.cols + c1])
            .filter(|&&inked| inked)
            .count();
        cells as f64 * self.cell * self.cell
    }
}

/// Places cross-peak labels around their markers: the closest position that stays inside the
/// plot and clears contours, markers and every label already placed, else the least crowded one.
fn cross_peak_ops(frame: &Frame, peaks: &[CrossPeakLabel], ink: &InkGrid) -> Vec<DrawOp> {
    const ARM: f64 = 2.0;
    let visible: Vec<(f64, f64, &str)> = peaks
        .iter()
        .filter(|p| {
            p.f2_ppm >= frame.f2.0
                && p.f2_ppm <= frame.f2.1
                && p.f1_ppm >= frame.f1.0
                && p.f1_ppm <= frame.f1.1
        })
        .map(|p| (frame.x_of(p.f2_ppm), frame.y_of(p.f1_ppm), p.label.trim()))
        .collect();

    // Boxes are `[x0, y0, x1, y1]`; overlap area doubles as the fallback ranking.
    let overlap = |a: &[f64; 4], b: &[f64; 4]| -> f64 {
        (a[2].min(b[2]) - a[0].max(b[0])).max(0.0) * (a[3].min(b[3]) - a[1].max(b[1])).max(0.0)
    };
    let plot = [
        frame.left,
        frame.top,
        frame.left + frame.w,
        frame.top + frame.h,
    ];
    let mut occupied: Vec<[f64; 4]> = visible
        .iter()
        .map(|&(x, y, _)| [x - ARM, y - ARM, x + ARM, y + ARM])
        .collect();

    let mut ops = Vec::new();
    for &(x, y, _) in &visible {
        let mut mark = PathOp::polyline(vec![(x - ARM, y), (x + ARM, y)], COLOR_TRACE, 0.5);
        mark.subpaths.push(Subpath {
            points: vec![(x, y - ARM), (x, y + ARM)],
            closed: false,
        });
        ops.push(DrawOp::Path(mark));
    }
    for &(x, y, text) in visible.iter().filter(|p| !p.2.is_empty()) {
        let w = approx_text_width(text, PEAK_LABEL_SIZE_PT);
        let h = PEAK_LABEL_SIZE_PT * 0.75;
        let mut best: Option<(f64, [f64; 4])> = None;
        'search: for gap in [3.2, 5.5, 8.0, 11.0, 15.0] {
            // Diagonal offsets are shortened so labels keep a similar distance to the marker.
            let d = gap * 0.8;
            for (dx, dy) in [
                (d, -d - h),
                (-d - w, -d - h),
                (d, d),
                (-d - w, d),
                (gap, -h / 2.0),
                (-gap - w, -h / 2.0),
                (-w / 2.0, -gap - h),
                (-w / 2.0, gap),
            ] {
                let b = [x + dx, y + dy, x + dx + w, y + dy + h];
                let cost = 4.0 * (w * h - overlap(&b, &plot)).max(0.0)
                    + 2.0 * occupied.iter().map(|o| overlap(&b, o)).sum::<f64>()
                    + ink.area_under(&b);
                if best.is_none_or(|(c, _)| cost < c - 1e-9) {
                    best = Some((cost, b));
                }
                if cost < 1e-9 {
                    break 'search;
                }
            }
        }
        if let Some((_, b)) = best {
            occupied.push(b);
            ops.push(DrawOp::Label(label(
                b[0],
                b[3],
                normalize_scripts(&RichText::plain(text)),
                PEAK_LABEL_SIZE_PT,
                TextAlign::Left,
                COLOR_TRACE,
            )));
        }
    }
    ops
}

/// Lays out the complete figure as ordered, named groups (first group paints first).
pub(crate) fn build_groups(spec: &Spectrum2DExportSpec) -> Result<Vec<DrawGroup>, RenderError> {
    validate_spec(spec)?;
    let (w, h) = (spec.width_pt, spec.height_pt);
    let has_points = |p: &Option<Vec<(f64, f64)>>| p.as_ref().is_some_and(|v| v.len() >= 2);

    // Header: title left, acquisition summary right, stacked when they would collide.
    let meta = describe_spectrum_2d(spec);
    let title = spec.title.trim();
    let title_w = approx_text_width(title, 9.0) * 1.08;
    let meta_w = approx_text_width(&meta.plain_text(), 7.5);
    let stacked = !title.is_empty() && title_w + meta_w + 12.0 > w - 36.0;
    let header_h = if stacked { 34.0 } else { 22.0 };
    let mut header = Vec::new();
    if !title.is_empty() {
        let mut t = label(
            18.0,
            13.0,
            normalize_scripts(&RichText::plain(title)),
            (9.0 * (w - 36.0) / title_w).clamp(4.0, 9.0),
            TextAlign::Left,
            COLOR_AXIS,
        );
        t.bold = true;
        header.push(DrawOp::Label(t));
    }
    header.push(DrawOp::Label(label(
        w - 18.0,
        if stacked { 25.0 } else { 13.0 },
        meta,
        (7.5 * (w - 36.0) / meta_w.max(1.0)).clamp(4.0, 7.5),
        TextAlign::Right,
        COLOR_MUTED,
    )));

    // Plot frame: docked projection tracks above and left, tick gutters below and right.
    let track_gap = 3.0;
    let track_top = if has_points(&spec.f2_projection) {
        (h * 0.12).clamp(18.0, 64.0)
    } else {
        0.0
    };
    let track_left = if has_points(&spec.f1_projection) {
        (w * 0.12).clamp(18.0, 64.0)
    } else {
        0.0
    };
    let top = header_h + track_top + track_gap;
    let left = 14.0 + track_left + track_gap;
    let plot_h = h - top - 30.0;
    let f1_range = (spec.f1_min_ppm, spec.f1_max_ppm);
    let f1_ticks = axis_ticks(f1_range, plot_h);
    let f1_label_w = f1_ticks
        .iter()
        .filter_map(|t| t.1.as_deref())
        .map(|t| approx_text_width(t, TICK_SIZE_PT))
        .fold(0.0, f64::max);
    let plot_w = w - left - (f1_label_w + 25.0);
    let frame = Frame {
        left,
        top,
        w: plot_w,
        h: plot_h,
        f2: (spec.f2_min_ppm, spec.f2_max_ppm),
        f1: f1_range,
    };
    if plot_w < 40.0 || plot_h < 40.0 {
        return Err(RenderError::Svg(format!(
            "2D spectrum canvas {w}x{h} pt leaves no room for the plot area"
        )));
    }
    let (right, bottom) = (left + plot_w, top + plot_h);

    let contours = |positive: bool, color: u32| -> Vec<DrawOp> {
        spec.levels
            .iter()
            .filter(|l| l.is_positive == positive)
            .filter_map(|l| contour_path(&frame, l, l.rgba.unwrap_or(color)))
            .map(DrawOp::Path)
            .collect()
    };

    let negative = contours(false, spec.negative_color_rgba);
    let positive = contours(true, spec.positive_color_rgba);
    let ink = InkGrid::new(&frame, negative.iter().chain(&positive));
    let peaks = cross_peak_ops(&frame, &spec.cross_peaks, &ink);

    let mut proj_f2 = Vec::new();
    if let Some(trace) = spec.f2_projection.as_deref().filter(|t| t.len() >= 2) {
        let points: Vec<_> = projection_profile(trace, frame.f2, plot_w)
            .into_iter()
            .map(|(p, v)| (frame.x_of(p), header_h + (1.0 - v) * track_top))
            .collect();
        if points.len() >= 2 {
            proj_f2.push(DrawOp::Path(PathOp::polyline(points, COLOR_TRACE, 0.6)));
        }
    }
    let mut proj_f1 = Vec::new();
    if let Some(trace) = spec.f1_projection.as_deref().filter(|t| t.len() >= 2) {
        let points: Vec<_> = projection_profile(trace, frame.f1, plot_h)
            .into_iter()
            .map(|(p, v)| (14.0 + (1.0 - v) * track_left, frame.y_of(p)))
            .collect();
        if points.len() >= 2 {
            proj_f1.push(DrawOp::Path(PathOp::polyline(points, COLOR_TRACE, 0.6)));
        }
    }

    // Axes: plot border, ticks and titles.
    let mut axes = vec![DrawOp::Rect(RectOp {
        x: left,
        y: top,
        w: plot_w,
        h: plot_h,
        fill_rgba: None,
        stroke_rgba: Some(COLOR_AXIS),
        stroke_width_pt: 0.8,
    })];
    let tick_style = |major: bool| if major { (4.2, 0.7) } else { (2.2, 0.45) };
    for (value, text) in axis_ticks(frame.f2, plot_w) {
        let (len, width) = tick_style(text.is_some());
        let x = frame.x_of(value);
        axes.push(DrawOp::Path(PathOp::polyline(
            vec![(x, bottom), (x, bottom + len)],
            COLOR_AXIS,
            width,
        )));
        if let Some(text) = text {
            axes.push(DrawOp::Label(label(
                x,
                bottom + 12.7,
                RichText::plain(text),
                TICK_SIZE_PT,
                TextAlign::Center,
                COLOR_AXIS,
            )));
        }
    }
    for (value, text) in f1_ticks {
        let (len, width) = tick_style(text.is_some());
        let y = frame.y_of(value);
        axes.push(DrawOp::Path(PathOp::polyline(
            vec![(right, y), (right + len, y)],
            COLOR_AXIS,
            width,
        )));
        if let Some(text) = text {
            axes.push(DrawOp::Label(label(
                right + 6.5,
                y + TICK_SIZE_PT * 0.36,
                RichText::plain(text),
                TICK_SIZE_PT,
                TextAlign::Left,
                COLOR_AXIS,
            )));
        }
    }
    // Titles shrink rather than overrun a very small plot edge.
    let fit = |t: &RichText, edge: f64| -> f64 {
        (8.0 * edge / approx_text_width(&t.plain_text(), 8.0).max(1.0)).clamp(4.0, 8.0)
    };
    let f2_title = axis_title(&spec.f2_nucleus);
    let f2_size = fit(&f2_title, plot_w);
    axes.push(DrawOp::Label(label(
        left + 0.5 * plot_w,
        h - 5.5,
        f2_title,
        f2_size,
        TextAlign::Center,
        COLOR_AXIS,
    )));
    let f1_title = match (spec.experiment_type, spec.f1_nucleus.trim()) {
        (Spectrum2DExperiment::Dosy, "") => RichText::plain("Diffusion (F1)"),
        (Spectrum2DExperiment::Dosy, custom) => normalize_scripts(&RichText::plain(custom)),
        (_, nucleus) => axis_title(nucleus),
    };
    let f1_size = fit(&f1_title, plot_h);
    let mut f1_label = label(
        w - 5.5,
        top + 0.5 * plot_h,
        f1_title,
        f1_size,
        TextAlign::Center,
        COLOR_AXIS,
    );
    f1_label.vertical = true;
    axes.push(DrawOp::Label(f1_label));

    let background = DrawOp::Rect(RectOp {
        x: 0.0,
        y: 0.0,
        w,
        h,
        fill_rgba: Some(COLOR_WHITE),
        stroke_rgba: None,
        stroke_width_pt: 0.0,
    });
    let mut groups = vec![
        DrawGroup {
            id: BACKGROUND_GROUP_ID,
            ops: vec![background],
        },
        DrawGroup {
            id: "nmr2d-header",
            ops: header,
        },
        DrawGroup {
            id: "nmr2d-contours-negative",
            ops: negative,
        },
        DrawGroup {
            id: "nmr2d-contours-positive",
            ops: positive,
        },
        DrawGroup {
            id: "nmr2d-projection-f2",
            ops: proj_f2,
        },
        DrawGroup {
            id: "nmr2d-projection-f1",
            ops: proj_f1,
        },
        DrawGroup {
            id: "nmr2d-axes",
            ops: axes,
        },
        DrawGroup {
            id: "nmr2d-peaks",
            ops: peaks,
        },
    ];
    groups.retain(|g| !g.ops.is_empty());
    Ok(groups)
}

// -------------------------------------------------------------------------------------------------
// SVG backend.
// -------------------------------------------------------------------------------------------------

fn escape_xml(input: &str) -> String {
    let mut out = String::with_capacity(input.len());
    for ch in input.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            '\u{FFFE}' | '\u{FFFF}' => {}
            c if c.is_control() && !matches!(c, '\t' | '\n' | '\r') => {}
            other => out.push(other),
        }
    }
    out
}

fn rgb_hex(rgba: u32) -> String {
    format!("#{:06x}", rgba >> 8)
}

/// ` {name}-opacity="…"`, or nothing for fully opaque colors.
fn svg_opacity(name: &str, rgba: u32) -> String {
    match rgba & 0xFF {
        0xFF => String::new(),
        a => format!(" {name}-opacity=\"{:.3}\"", f64::from(a) / 255.0),
    }
}

fn write_svg_op(svg: &mut String, op: &DrawOp) {
    match op {
        DrawOp::Rect(r) => {
            let paint = |name: &str, c: Option<u32>| match c {
                Some(c) => format!("{name}=\"{}\"{}", rgb_hex(c), svg_opacity(name, c)),
                None => format!("{name}=\"none\""),
            };
            let _ = writeln!(
                svg,
                "    <rect x=\"{:.2}\" y=\"{:.2}\" width=\"{:.2}\" height=\"{:.2}\" {} {} stroke-width=\"{:.2}\"/>",
                r.x,
                r.y,
                r.w,
                r.h,
                paint("fill", r.fill_rgba),
                paint("stroke", r.stroke_rgba),
                r.stroke_width_pt
            );
        }
        DrawOp::Path(p) => {
            let mut d = String::new();
            for sub in &p.subpaths {
                for (i, &(x, y)) in sub.points.iter().enumerate() {
                    let cmd = if i == 0 { 'M' } else { 'L' };
                    let _ = write!(d, "{cmd}{x:.2} {y:.2}");
                }
                if sub.closed {
                    d.push('Z');
                }
            }
            let dash = p.dash.map_or_else(String::new, |[on, off]| {
                format!(" stroke-dasharray=\"{on},{off}\"")
            });
            let _ = writeln!(
                svg,
                "    <path d=\"{d}\" fill=\"none\" stroke=\"{}\"{} stroke-width=\"{:.2}\" stroke-linecap=\"round\" stroke-linejoin=\"round\"{dash}/>",
                rgb_hex(p.stroke_rgba),
                svg_opacity("stroke", p.stroke_rgba),
                p.stroke_width_pt
            );
        }
        DrawOp::Label(l) => {
            let anchor = match l.align {
                TextAlign::Left => "start",
                TextAlign::Center => "middle",
                TextAlign::Right => "end",
            };
            let weight = if l.bold { "bold" } else { "normal" };
            let rotate = if l.vertical {
                format!(" transform=\"rotate(-90 {:.2} {:.2})\"", l.x, l.y)
            } else {
                String::new()
            };
            let _ = write!(
                svg,
                "    <text x=\"{:.2}\" y=\"{:.2}\"{rotate} font-family=\"Arimo, 'Liberation Sans', sans-serif, 'STIX Two Math'\" font-size=\"{:.2}\" font-weight=\"{weight}\" text-anchor=\"{anchor}\" fill=\"{}\">",
                l.x,
                l.y,
                l.size_pt,
                rgb_hex(l.color_rgba)
            );
            // Same script metrics as `chem_layout::shape_rich_text`.
            let mut shift = 0.0;
            for run in &l.text.runs {
                let (scale, target) = match run.script {
                    TextScript::Normal => (1.0, 0.0),
                    TextScript::Sub => (0.72, 0.24 * l.size_pt),
                    TextScript::Super => (0.72, -0.36 * l.size_pt),
                };
                let text = escape_xml(&run.text);
                if scale == 1.0 && target == shift {
                    svg.push_str(&text);
                } else {
                    let _ = write!(
                        svg,
                        "<tspan dy=\"{:.2}\" font-size=\"{:.2}\">{text}</tspan>",
                        target - shift,
                        l.size_pt * scale
                    );
                }
                shift = target;
            }
            svg.push_str("</text>\n");
        }
    }
}

/// Renders a publication-grade 2D NMR contour figure as a standalone SVG string.
pub fn render_spectrum_2d_svg(spec: &Spectrum2DExportSpec) -> Result<String, RenderError> {
    let groups = build_groups(spec)?;
    let (w, h) = (spec.width_pt, spec.height_pt);
    let mut svg = String::with_capacity(16 * 1024);
    let _ = writeln!(
        svg,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w:.2}pt\" height=\"{h:.2}pt\" viewBox=\"0 0 {w:.2} {h:.2}\">"
    );
    for group in &groups {
        let _ = writeln!(svg, "  <g id=\"{}\">", group.id);
        for op in &group.ops {
            write_svg_op(&mut svg, op);
        }
        svg.push_str("  </g>\n");
    }
    svg.push_str("</svg>\n");
    Ok(svg)
}

// -------------------------------------------------------------------------------------------------
// PDF backend (shared with `si_pdf`).
// -------------------------------------------------------------------------------------------------

pub(crate) fn krilla_color(rgba: u32) -> (rgb::Color, NormalizedF32) {
    let [r, g, b, a] = rgba.to_be_bytes();
    (
        rgb::Color::new(r, g, b),
        NormalizedF32::new(f32::from(a) / 255.0).unwrap_or(NormalizedF32::ONE),
    )
}

pub(crate) fn fill_builder(surface: &mut Surface<'_>, pb: PathBuilder, rgba: u32) {
    let Some(path) = pb.finish() else { return };
    let (color, opacity) = krilla_color(rgba);
    surface.set_stroke(None);
    surface.set_fill(Some(Fill {
        paint: color.into(),
        opacity,
        rule: FillRule::NonZero,
    }));
    surface.draw_path(&path);
}

pub(crate) fn stroke_builder(
    surface: &mut Surface<'_>,
    pb: PathBuilder,
    rgba: u32,
    width_pt: f32,
    line_cap: LineCap,
    dash: Option<[f32; 2]>,
) {
    let Some(path) = pb.finish() else { return };
    let (color, opacity) = krilla_color(rgba);
    surface.set_fill(None);
    surface.set_stroke(Some(Stroke {
        paint: color.into(),
        width: width_pt,
        miter_limit: 4.0,
        line_cap,
        line_join: LineJoin::Round,
        opacity,
        dash: dash.map(|d| StrokeDash {
            array: d.to_vec(),
            offset: 0.0,
        }),
    }));
    surface.draw_path(&path);
}

fn add_outline(pb: &mut PathBuilder, verbs: &[PathVerb], map: impl Fn([f32; 2]) -> [f32; 2]) {
    for &verb in verbs {
        match verb {
            PathVerb::MoveTo(p) => {
                let p = map(p);
                pb.move_to(p[0], p[1]);
            }
            PathVerb::LineTo(p) => {
                let p = map(p);
                pb.line_to(p[0], p[1]);
            }
            PathVerb::QuadTo(c, p) => {
                let (c, p) = (map(c), map(p));
                pb.quad_to(c[0], c[1], p[0], p[1]);
            }
            PathVerb::CurveTo(c1, c2, p) => {
                let (c1, c2, p) = (map(c1), map(c2), map(p));
                pb.cubic_to(c1[0], c1[1], c2[0], c2[1], p[0], p[1]);
            }
            PathVerb::Close => pb.close(),
        }
    }
}

fn outline_is_finite(outline: &GlyphOutline) -> bool {
    outline.verbs.iter().all(|verb| match verb {
        PathVerb::MoveTo(p) | PathVerb::LineTo(p) => p.iter().all(|v| v.is_finite()),
        PathVerb::QuadTo(c, p) => c.iter().chain(p).all(|v| v.is_finite()),
        PathVerb::CurveTo(a, b, p) => a.iter().chain(b).chain(p).all(|v| v.is_finite()),
        PathVerb::Close => true,
    })
}

/// Fills glyph outlines, merging runs of equal color into one path. Coordinates are rounded to
/// 1/1000 pt, far below visible resolution, to keep long documents compact.
pub(crate) fn fill_outlines(
    surface: &mut Surface<'_>,
    outlines: &[GlyphOutline],
    map: impl Fn([f32; 2]) -> [f32; 2] + Copy,
) {
    let snapped = |p: [f32; 2]| map(p).map(|v| (v * 1000.0).round() / 1000.0);
    for run in outlines.chunk_by(|a, b| a.color_rgba == b.color_rgba) {
        let mut pb = PathBuilder::new();
        for outline in run.iter().filter(|o| outline_is_finite(o)) {
            add_outline(&mut pb, &outline.verbs, snapped);
        }
        fill_builder(surface, pb, run[0].color_rgba);
    }
}

pub(crate) fn draw_op_pdf(surface: &mut Surface<'_>, shape: &mut ShapeFn<'_>, op: &DrawOp) {
    match op {
        DrawOp::Rect(r) => {
            let outline = || {
                let (x0, y0) = (r.x as f32, r.y as f32);
                let (x1, y1) = ((r.x + r.w) as f32, (r.y + r.h) as f32);
                let mut pb = PathBuilder::new();
                pb.move_to(x0, y0);
                pb.line_to(x1, y0);
                pb.line_to(x1, y1);
                pb.line_to(x0, y1);
                pb.close();
                pb
            };
            if let Some(fill) = r.fill_rgba {
                fill_builder(surface, outline(), fill);
            }
            if let Some(stroke) = r.stroke_rgba.filter(|_| r.stroke_width_pt > 0.0) {
                let width = r.stroke_width_pt as f32;
                stroke_builder(surface, outline(), stroke, width, LineCap::Butt, None);
            }
        }
        DrawOp::Path(p) => {
            let mut pb = PathBuilder::new();
            for sub in p.subpaths.iter().filter(|s| s.points.len() >= 2) {
                pb.move_to(sub.points[0].0 as f32, sub.points[0].1 as f32);
                for &(x, y) in &sub.points[1..] {
                    pb.line_to(x as f32, y as f32);
                }
                if sub.closed {
                    pb.close();
                }
            }
            let width = p.stroke_width_pt as f32;
            stroke_builder(surface, pb, p.stroke_rgba, width, LineCap::Round, p.dash);
        }
        DrawOp::Label(l) => {
            if l.text.runs.iter().all(|r| r.text.trim().is_empty()) {
                return;
            }
            let mut style = RichTextStyle::arimo(l.size_pt);
            style.align = l.align;
            style.force_bold = l.bold;
            style.color_rgba = l.color_rgba;
            let shaped = shape(&l.text, &style, true);
            let (x, y) = (l.x as f32, l.y as f32);
            if l.vertical {
                fill_outlines(surface, &shaped.outlines, |p| [x + p[1], y - p[0]]);
            } else {
                fill_outlines(surface, &shaped.outlines, |p| [x + p[0], y + p[1]]);
            }
        }
    }
}

/// Empty strict PDF 1.4 document shared by the single- and multi-page exporters.
pub(crate) fn new_pdf_1_4(metadata: Metadata) -> Result<Document, RenderError> {
    let configuration = ConfigurationBuilder::new()
        .with_version(PdfVersion::Pdf14)
        .finish()
        .map_err(|e| RenderError::Pdf(format!("krilla configuration error: {e:?}")))?;
    let mut document = Document::new_with(SerializeSettings {
        configuration,
        xmp_metadata: true,
        compress_content_streams: true,
        ..SerializeSettings::default()
    });
    document.set_metadata(metadata);
    Ok(document)
}

pub(crate) fn finish_pdf_1_4(document: Document) -> Result<Vec<u8>, RenderError> {
    let bytes = document
        .finish()
        .map_err(|e| RenderError::Pdf(format!("krilla finish failed: {e:?}")))?;
    if !bytes.starts_with(b"%PDF-1.4") {
        return Err(RenderError::Pdf(
            "krilla output did not start with `%PDF-1.4`".to_owned(),
        ));
    }
    Ok(bytes)
}

/// Renders a publication-grade 2D NMR contour figure as a strict single-page **PDF 1.4**
/// (`%PDF-1.4`) vector document with outlined bundled-font glyphs.
pub fn render_spectrum_2d_pdf(spec: &Spectrum2DExportSpec) -> Result<Vec<u8>, RenderError> {
    let groups = build_groups(spec)?;
    let mut document = new_pdf_1_4(
        Metadata::new()
            .creator("BondSmith".to_owned())
            .producer("BondSmith chem-render 2D NMR (krilla PDF 1.4)".to_owned())
            .title(spec.title.clone()),
    )?;
    let size = Size::from_wh(spec.width_pt as f32, spec.height_pt as f32).ok_or_else(|| {
        RenderError::Pdf(format!(
            "invalid 2D spectrum page size {}x{}",
            spec.width_pt, spec.height_pt
        ))
    })?;
    let mut shaper = TextShaper::new();
    let mut shape =
        |text: &RichText, style: &RichTextStyle, _outlines: bool| shaper.shape(text, style);
    let mut page = document.start_page_with(PageSettings::new(size));
    let mut surface = page.surface();
    for op in groups.iter().flat_map(|g| &g.ops) {
        draw_op_pdf(&mut surface, &mut shape, op);
    }
    surface.finish();
    page.finish();
    finish_pdf_1_4(document)
}

fn select_2d_stamp_rect(
    groups: &[DrawGroup],
    spec: &Spectrum2DExportSpec,
    bn: Option<[f64; 4]>,
) -> Result<(f64, f64, f64, f64), RenderError> {
    if let Some(b) = bn
        && !b.iter().all(|v| v.is_finite())
    {
        return Err(RenderError::Svg(format!(
            "non-finite 2D structure stamp box_norm {b:?}"
        )));
    }
    // Locate the 2D plot border `<rect>` inside `nmr2d-axes`.
    let plot_rect = groups
        .iter()
        .find(|g| g.id == "nmr2d-axes")
        .and_then(|g| {
            g.ops.iter().find_map(|op| match op {
                DrawOp::Rect(r) => Some((r.x, r.y, r.w, r.h)),
                _ => None,
            })
        })
        .unwrap_or((20.0, 28.0, (spec.width_pt - 60.0).max(40.0), (spec.height_pt - 60.0).max(40.0)));
    let (px, py, pw, ph) = plot_rect;
    let [nx, ny, nw, nh] = bn.unwrap_or([0.03, 0.03, 0.30, 0.30]);
    let x = px + nx.clamp(0.0, 0.78) * pw;
    let y = py + ny.clamp(0.0, 0.78) * ph;
    let w = (nw.clamp(0.15, 0.60) * pw).min(px + pw - x);
    let h = (nh.clamp(0.15, 0.60) * ph).min(py + ph - y);
    Ok((x, y, w, h))
}

/// Renders a WYSIWYG 2D NMR contour plate SVG with docked 1D margin projections and an optional
/// stamped assigned chemical structure (`<g id="nmr2d-structure-stamp">`).
pub fn render_spectrum_2d_plate_svg(
    spec: &Spectrum2DExportSpec,
    stamp: Option<&crate::spectrum::SpectrumPlateStamp>,
    fonts: &mut chem_layout::FontRegistry,
) -> Result<String, RenderError> {
    let groups = build_groups(spec)?;
    let compiled_stamp = match stamp {
        Some(st) => {
            let rect = select_2d_stamp_rect(&groups, spec, st.box_norm)?;
            crate::spectrum::compile_plate_stamp(st, rect, fonts)?
        }
        None => None,
    };
    let mut svg = render_spectrum_2d_svg(spec)?;
    if let Some(ref cs) = compiled_stamp
        && let Some(close_pos) = svg.rfind("</svg>")
    {
        let mut stamp_xml = String::new();
        crate::spectrum::write_svg_plate_stamp(&mut stamp_xml, "nmr2d-structure-stamp", cs);
        svg.insert_str(close_pos, &stamp_xml);
    }
    Ok(svg)
}

/// Renders a WYSIWYG 2D NMR contour plate as strict **PDF 1.4** (`%PDF-1.4`) with docked 1D margin
/// projections and an optional stamped assigned chemical structure.
pub fn render_spectrum_2d_plate_pdf(
    spec: &Spectrum2DExportSpec,
    stamp: Option<&crate::spectrum::SpectrumPlateStamp>,
    fonts: &mut chem_layout::FontRegistry,
) -> Result<Vec<u8>, RenderError> {
    let groups = build_groups(spec)?;
    let compiled_stamp = match stamp {
        Some(st) => {
            let rect = select_2d_stamp_rect(&groups, spec, st.box_norm)?;
            crate::spectrum::compile_plate_stamp(st, rect, fonts)?
        }
        None => None,
    };
    let mut document = new_pdf_1_4(
        Metadata::new()
            .creator("BondSmith".to_owned())
            .producer("BondSmith chem-render 2D NMR Plate (krilla PDF 1.4)".to_owned())
            .title(spec.title.clone()),
    )?;
    let size = Size::from_wh(spec.width_pt as f32, spec.height_pt as f32).ok_or_else(|| {
        RenderError::Pdf(format!(
            "invalid 2D spectrum page size {}x{}",
            spec.width_pt, spec.height_pt
        ))
    })?;
    let mut shaper = TextShaper::new();
    let mut shape =
        |text: &RichText, style: &RichTextStyle, _outlines: bool| shaper.shape(text, style);
    let mut page = document.start_page_with(PageSettings::new(size));
    let mut surface = page.surface();
    for op in groups.iter().flat_map(|g| &g.ops) {
        draw_op_pdf(&mut surface, &mut shape, op);
    }
    if let Some(ref cs) = compiled_stamp {
        crate::spectrum::draw_pdf_plate_stamp(&mut surface, cs, &mut shaper);
    }
    surface.finish();
    page.finish();
    finish_pdf_1_4(document)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn plain(points: &[Node]) -> Vec<(f64, f64)> {
        points
            .iter()
            .map(|p| (f64::from(p.0) / SNAP_PER_PT, f64::from(p.1) / SNAP_PER_PT))
            .collect()
    }

    #[test]
    fn shuffled_segments_chain_into_one_loop_and_one_open_polyline() {
        let (a, b, c, d) = ((0, 0), (100, 0), (100, 100), (0, 100));
        let (p, q, r) = ((500, 0), (600, 0), (700, 50));
        let chains = chain_segments(&[(c, d), (q, r), (a, b), (d, a), (q, p), (c, b)]);
        assert_eq!(chains.len(), 2);
        assert!(!chains[0].closed);
        assert_eq!(chains[0].points, plain(&[p, q, r]));
        assert!(chains[1].closed);
        assert_eq!(chains[1].points.len(), 4);
    }

    #[test]
    fn every_segment_is_drawn_exactly_once_even_at_saddle_points() {
        // Two loops sharing a degree-4 node plus a degree-3 branch.
        let segs = [
            ((0, 0), (10, 0)),
            ((10, 0), (10, 10)),
            ((10, 10), (0, 0)),
            ((0, 0), (-10, 0)),
            ((-10, 0), (-10, -10)),
            ((-10, -10), (0, 0)),
            ((0, 0), (0, 50)),
        ];
        let drawn: usize = chain_segments(&segs)
            .iter()
            .map(|s| s.points.len() - usize::from(!s.closed))
            .sum();
        assert_eq!(drawn, segs.len());
    }

    #[test]
    fn clipping_keeps_only_the_part_inside_the_plot() {
        let frame = Frame {
            left: 0.0,
            top: 0.0,
            w: 100.0,
            h: 100.0,
            f2: (0.0, 10.0),
            f1: (0.0, 10.0),
        };
        let [a, b] = frame.clip((-50.0, 50.0), (150.0, 50.0)).expect("crosses");
        assert_eq!((a, b), ((0.0, 50.0), (100.0, 50.0)));
        assert!(frame.clip((-10.0, -10.0), (-5.0, 200.0)).is_none());
        assert!(frame.clip((101.0, 0.0), (101.0, 100.0)).is_none());
    }

    #[test]
    fn scientific_text_scripts() {
        let shown = |t: RichText| -> String {
            t.runs
                .iter()
                .map(|r| match r.script {
                    TextScript::Normal => r.text.clone(),
                    TextScript::Sub => format!("_{}", r.text),
                    TextScript::Super => format!("^{}", r.text),
                })
                .collect()
        };
        assert_eq!(shown(nucleus_text("13C")), "^13C");
        assert_eq!(shown(nucleus_text("¹³C")), "^13C");
        assert_eq!(shown(chem_text("CDCl3")), "CDCl_3");
        assert_eq!(shown(chem_text("DMSO-d6")), "DMSO-d_6");
        assert_eq!(shown(chem_text("CDCl3/CD3OD 9:1")), "CDCl_3/CD_3OD 9:1");
        assert_eq!(shown(chem_text("1,4-dioxane-d8")), "1,4-dioxane-d_8");
        assert_eq!(
            shown(normalize_scripts(&RichText::plain("cm⁻¹ H₂O a\u{0}b"))),
            "cm^−1 H_2O ab"
        );
    }

    #[test]
    fn ticks_cover_the_range_with_clean_labels() {
        let labels = |r: (f64, f64), len: f64| -> Vec<String> {
            axis_ticks(r, len).into_iter().filter_map(|t| t.1).collect()
        };
        assert_eq!(labels((0.0, 10.0), 420.0).first().map(String::as_str), Some("0"));
        assert_eq!(labels((0.0, 10.0), 420.0).last().map(String::as_str), Some("10"));
        assert_eq!(labels((-0.5, 0.5), 200.0), ["-0.4", "-0.2", "0.0", "0.2", "0.4"]);
        assert_eq!(labels((7.20, 7.30), 84.0), ["7.20", "7.25", "7.30"]);
    }

    #[test]
    fn bh2_p1_4_2d_plate_stamp_rejects_non_finite_box_norm() {
        let spec = Spectrum2DExportSpec {
            title: "HSQC".to_owned(),
            experiment_type: Spectrum2DExperiment::Hsqc,
            f2_nucleus: "1H".to_owned(),
            f1_nucleus: "13C".to_owned(),
            f2_freq_mhz: 500.13,
            f1_freq_mhz: 125.76,
            solvent: Some("CDCl3".to_owned()),
            f2_min_ppm: 0.0,
            f2_max_ppm: 10.0,
            f1_min_ppm: 0.0,
            f1_max_ppm: 150.0,
            width_pt: 360.0,
            height_pt: 300.0,
            positive_color_rgba: 0x1D4E_D8FF,
            negative_color_rgba: 0xDC26_26FF,
            levels: Vec::new(),
            f2_projection: None,
            f1_projection: None,
            cross_peaks: Vec::new(),
        };
        let root = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
        let style = chem_model::load_styles_dir(&root.join("config/styles"))
            .expect("load styles")["acs_journal_14_4pt"]
            .clone();
        let mut scene = chem_model::SceneGraph::default();
        scene
            .atoms
            .push(chem_model::SceneAtom::new(chem_model::AtomId(1), "C", 0.0, 0.0));
        let mut fonts = chem_layout::FontRegistry::new();
        for bad_box in [
            [f64::NAN, 0.03, 0.3, 0.3],
            [0.03, f64::INFINITY, 0.3, 0.3],
        ] {
            let stamp = crate::spectrum::SpectrumPlateStamp {
                scene: scene.clone(),
                style: style.clone(),
                compound_code: None,
                box_norm: Some(bad_box),
                show_cip_labels: false,
                show_atom_numbers: false,
            };
            assert!(render_spectrum_2d_plate_svg(&spec, Some(&stamp), &mut fonts).is_err());
            assert!(render_spectrum_2d_plate_pdf(&spec, Some(&stamp), &mut fonts).is_err());
        }
    }
}

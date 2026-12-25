//! Publication-grade 1D NMR spectrum vector export (`SVG` + strict `PDF 1.4` via `krilla` and
//! `chem-layout`'s bundled-font `parley` + `swash` shaper).
//!
//! Features:
//! - IUPAC reversed chemical shift axis (high δ left → low δ right)
//! - Clean major & minor ticks with automatic 1/2/5 nice step selection
//! - Lossless min-max bucket decimation for high-point-count FIDs (preserving narrow peak tops)
//! - Peak shift callout markers with greedy horizontal collision avoidance
//! - Cumulative integral step curves with normalized `nH` labels
//! - Optional zoomed region inset box (e.g., aromatic expansion) with its own reversed mini-axis
//! - Any number of additional zoom insets, each tied to its source region by a callout bracket
//! - Superimposed (`Overlay`) or lane-separated (`Stacked`) multi-spectrum figures
//! - Dashed ghost ticks for solvent / impurity shifts, visually distinct from analyte peaks

use std::cell::RefCell;
use std::fmt::Write as _;

use chem_layout::{
    DisplayLine, DisplayPolygon, DisplayScene, DisplayVectorPath, FontRegistry, LayoutOptions,
    LineCap, PathVerb, RichTextStyle, TextShaper, Vec2, VectorPathLayer, compile_scene,
};
use chem_model::{JournalStyle, RichText, SceneGraph, TextAlign};
use krilla::color::rgb;
use krilla::configure::{ConfigurationBuilder, PdfVersion};
use krilla::geom::{PathBuilder, Size, Transform};
use krilla::metadata::Metadata;
use krilla::num::NormalizedF32;
use krilla::page::PageSettings;
use krilla::paint::{Fill, FillRule, LineCap as KrillaLineCap, LineJoin, Stroke, StrokeDash};
use krilla::surface::Surface;
use krilla::{Document, SerializeSettings};

use crate::RenderError;

thread_local! {
    static SPECTRUM_SHAPER: RefCell<TextShaper> = RefCell::new(TextShaper::new());
}

fn with_spectrum_shaper<R>(f: impl FnOnce(&mut TextShaper) -> R) -> R {
    SPECTRUM_SHAPER.with(|cell| f(&mut cell.borrow_mut()))
}

const COLOR_AXIS: u32 = 0x1F29_37FF;
const COLOR_TRACE: u32 = 0x0F17_2AFF;
const COLOR_PEAK: u32 = 0xB91C_1CFF;
const COLOR_INTEGRAL: u32 = 0x0F76_6EFF;
const COLOR_MUTED: u32 = 0x4B55_63FF;
const COLOR_INSET_BG: u32 = 0xFFFF_FFFF;
const COLOR_INSET_BORDER: u32 = 0x3741_51FF;
const COLOR_CONNECTOR: u32 = 0x9CA3_AFFF;
const COLOR_IMPURITY_TICK: u32 = 0x9CA3_AFFF;
const COLOR_IMPURITY_TAG: u32 = 0x6B72_80FF;
const COLOR_OVERLAY_DEFAULT: u32 = 0x0072_B2FF;

/// Annotated 1D NMR peak shift callout.
#[derive(Clone, Debug, PartialEq)]
pub struct SpectrumPeakMark {
    pub ppm: f64,
    pub intensity: f64,
    pub label: Option<String>,
}

/// Annotated 1D NMR integral region and normalized proton count.
#[derive(Clone, Debug, PartialEq)]
pub struct SpectrumIntegralMark {
    pub ppm_high: f64,
    pub ppm_low: f64,
    pub n_h: f64,
    pub label: Option<String>,
}

/// Optional zoomed region inset (e.g., aromatic multiplet expansion).
#[derive(Clone, Debug, PartialEq)]
pub struct SpectrumInsetSpec {
    pub ppm_min: f64,
    pub ppm_max: f64,
    pub title: Option<String>,
    /// Optional placement inside the main plot area in normalized `[0, 1]` coordinates
    /// `[x, y, width, height]`. When `None`, the [`SpectrumExportSpec::zoom_inset`] of a
    /// single-trace figure uses `[0.04, 0.04, 0.42, 0.44]`, and every other inset is placed near its
    /// source region where it hides no signal. An explicit box is used as is.
    pub box_norm: Option<[f64; 4]>,
}

/// How [`SpectrumExportSpec::overlay_traces`] are combined with the primary spectrum.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum SpectrumStackExportMode {
    /// Primary spectrum only; `overlay_traces` are ignored.
    #[default]
    Single,
    /// All traces share one baseline, with a color legend in the upper-right corner.
    Overlay,
    /// One evenly spaced horizontal lane per trace on a shared ppm axis. The primary spectrum is
    /// the bottom lane and `overlay_traces` follow upwards in order.
    Stacked,
}

/// One additional spectrum drawn in the `Overlay` and `Stacked` modes.
///
/// Every trace is normalized to its own tallest signal inside the plotted window, so spectra with
/// unrelated receiver gains stay comparable; `y_scale` is applied after that normalization.
#[derive(Clone, Debug, PartialEq)]
pub struct SpectrumOverlayExportTrace {
    /// Legend / lane label. Blank labels fall back to `Trace N`.
    pub label: String,
    /// Stroke color as `0xRRGGBBAA`. A fully transparent color (`AA == 0`) hides the trace.
    pub color_rgba: u32,
    pub ppm_axis: Vec<f64>,
    pub intensities: Vec<f64>,
    /// Added to every `ppm_axis` value before plotting (positive moves the trace downfield, left).
    pub ppm_offset: f64,
    /// Vertical magnification relative to the normalized height; negative values mirror the trace.
    pub y_scale: f64,
}

impl Default for SpectrumOverlayExportTrace {
    fn default() -> Self {
        Self {
            label: String::new(),
            color_rgba: COLOR_OVERLAY_DEFAULT,
            ppm_axis: Vec::new(),
            intensities: Vec::new(),
            ppm_offset: 0.0,
            y_scale: 1.0,
        }
    }
}

/// Known solvent, water, or impurity shift marked with a dashed ghost tick and a gray tag.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SpectrumImpurityMark {
    pub ppm: f64,
    /// Tag text; blank labels fall back to the shift value.
    pub label: String,
}

/// Assigned chemical structure vignette stamped onto a standalone 1D or 2D spectrum plate.
#[derive(Clone, Debug)]
pub struct SpectrumPlateStamp {
    /// Chemical structure graph (with optional `atom_number`, `cip`, and assignment `badge`s).
    pub scene: SceneGraph,
    /// Journal style sheet governing bond length, line weights, and typography.
    pub style: JournalStyle,
    /// Optional bold manuscript compound code centered beneath the structure (e.g., `"4b"`).
    pub compound_code: Option<String>,
    /// Optional normalized `[x, y, width, height]` placement inside the plot frame (`[0, 1]`).
    /// When `None`, placed automatically in the clearest open upper region avoiding peaks & insets.
    pub box_norm: Option<[f64; 4]>,
    /// Render assigned atom numbers (`SceneAtom::atom_number`) on the stamped structure.
    pub show_atom_numbers: bool,
    /// Render italic CIP stereodescriptors (`(R)`, `(S)`, `(E)`, `(Z)`) on the stamped structure.
    pub show_cip_labels: bool,
}

impl SpectrumPlateStamp {
    /// Creates an assigned chemical structure stamp with atom numbers and CIP labels enabled.
    #[must_use]
    pub fn assigned(
        scene: SceneGraph,
        style: JournalStyle,
        compound_code: Option<String>,
    ) -> Self {
        Self {
            scene,
            style,
            compound_code,
            box_norm: None,
            show_atom_numbers: true,
            show_cip_labels: true,
        }
    }
}

/// Complete specification for exporting a publication-grade 1D NMR spectrum figure.
#[derive(Clone, Debug, PartialEq)]
pub struct SpectrumExportSpec {
    pub title: String,
    pub nucleus: String,
    pub spectrometer_mhz: f64,
    pub solvent: Option<String>,
    pub ppm_axis: Vec<f64>,
    pub intensity: Vec<f64>,
    pub ppm_min: f64,
    pub ppm_max: f64,
    pub peaks: Vec<SpectrumPeakMark>,
    pub integrals: Vec<SpectrumIntegralMark>,
    pub zoom_inset: Option<SpectrumInsetSpec>,
    pub width_pt: f64,
    pub height_pt: f64,
    pub transparent_bg: bool,
    /// Combination mode for `overlay_traces`.
    pub stack_mode: SpectrumStackExportMode,
    /// Additional spectra for the `Overlay` and `Stacked` modes.
    pub overlay_traces: Vec<SpectrumOverlayExportTrace>,
    /// Further zoom insets drawn alongside `zoom_inset`.
    pub extra_insets: Vec<SpectrumInsetSpec>,
    /// Solvent / impurity shifts drawn as ghost ticks.
    pub impurity_marks: Vec<SpectrumImpurityMark>,
}

/// An empty 520 x 240 pt, 0-10 ppm, single-trace proton figure on a white background.
///
/// Intended for functional-update syntax (`..SpectrumExportSpec::default()`): `ppm_axis` and
/// `intensity` start empty and must be filled before rendering.
impl Default for SpectrumExportSpec {
    fn default() -> Self {
        Self {
            title: String::new(),
            nucleus: "1H".to_owned(),
            spectrometer_mhz: 400.0,
            solvent: None,
            ppm_axis: Vec::new(),
            intensity: Vec::new(),
            ppm_min: 0.0,
            ppm_max: 10.0,
            peaks: Vec::new(),
            integrals: Vec::new(),
            zoom_inset: None,
            width_pt: 520.0,
            height_pt: 240.0,
            transparent_bg: false,
            stack_mode: SpectrumStackExportMode::Single,
            overlay_traces: Vec::new(),
            extra_insets: Vec::new(),
            impurity_marks: Vec::new(),
        }
    }
}

// -------------------------------------------------------------------------------------------------
// Internal device-independent vector draw list shared by SVG & PDF 1.4 backends.
// -------------------------------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct RectOp {
    x: f64,
    y: f64,
    w: f64,
    h: f64,
    fill_rgba: Option<u32>,
    stroke_rgba: Option<u32>,
    stroke_width_pt: f64,
}

#[derive(Clone, Debug)]
struct PolylineOp {
    points: Vec<(f64, f64)>,
    stroke_rgba: u32,
    stroke_width_pt: f64,
    dashed: bool,
}

#[derive(Clone, Debug)]
struct LabelOp {
    x: f64,
    y: f64,
    text: String,
    size_pt: f64,
    bold: bool,
    align: TextAlign,
    color_rgba: u32,
}

#[derive(Clone, Debug, Default)]
struct PlotOps {
    axes_lines: Vec<PolylineOp>,
    axes_labels: Vec<LabelOp>,
    trace_lines: Vec<PolylineOp>,
    integral_lines: Vec<PolylineOp>,
    integral_labels: Vec<LabelOp>,
    peak_lines: Vec<PolylineOp>,
    peak_labels: Vec<LabelOp>,
}

#[derive(Clone, Debug)]
enum DrawOp {
    Rect(RectOp),
    Line(PolylineOp),
    Label(LabelOp),
}

/// One `<g id="...">` in SVG; a consecutive run of drawing operations in PDF.
#[derive(Clone, Debug)]
struct DrawGroup {
    id: String,
    ops: Vec<DrawOp>,
}

impl DrawGroup {
    fn new(id: impl Into<String>) -> Self {
        Self {
            id: id.into(),
            ops: Vec::new(),
        }
    }

    fn with(mut self, lines: Vec<PolylineOp>, labels: Vec<LabelOp>) -> Self {
        self.ops.extend(lines.into_iter().map(DrawOp::Line));
        self.ops.extend(labels.into_iter().map(DrawOp::Label));
        self
    }

    fn with_rect(mut self, rect: RectOp) -> Self {
        self.ops.push(DrawOp::Rect(rect));
        self
    }
}

/// Complete figure as groups in back-to-front paint order. Both backends walk this one list, so
/// the SVG and PDF paint order cannot diverge.
struct SpectrumDrawList {
    width: f64,
    height: f64,
    groups: Vec<DrawGroup>,
}

fn validate_spec(spec: &SpectrumExportSpec) -> Result<(), RenderError> {
    if !spec.width_pt.is_finite()
        || !spec.height_pt.is_finite()
        || spec.width_pt < 120.0
        || spec.height_pt < 80.0
        || spec.width_pt > 20_000.0
        || spec.height_pt > 20_000.0
    {
        return Err(RenderError::Svg(format!(
            "invalid spectrum dimensions {}x{} pt (must be in [120, 20000] x [80, 20000])",
            spec.width_pt, spec.height_pt
        )));
    }
    if !spec.spectrometer_mhz.is_finite() || spec.spectrometer_mhz <= 0.0 {
        return Err(RenderError::Svg(format!(
            "invalid spectrometer_mhz {}",
            spec.spectrometer_mhz
        )));
    }
    if !spec.ppm_min.is_finite()
        || !spec.ppm_max.is_finite()
        || !(spec.ppm_max - spec.ppm_min).is_finite()
        || spec.ppm_max <= spec.ppm_min
    {
        return Err(RenderError::Svg(format!(
            "invalid ppm range [{}, {}]",
            spec.ppm_min, spec.ppm_max
        )));
    }
    if spec.ppm_axis.len() != spec.intensity.len() || spec.ppm_axis.len() < 2 {
        return Err(RenderError::Svg(format!(
            "ppm_axis ({}) and intensity ({}) must have identical length >= 2",
            spec.ppm_axis.len(),
            spec.intensity.len()
        )));
    }
    for inset in spec.zoom_inset.iter().chain(&spec.extra_insets) {
        validate_inset(inset)?;
    }
    if spec.stack_mode != SpectrumStackExportMode::Single {
        for (idx, trace) in spec.overlay_traces.iter().enumerate() {
            validate_overlay(idx, trace)?;
        }
    }
    Ok(())
}

fn validate_inset(inset: &SpectrumInsetSpec) -> Result<(), RenderError> {
    if !inset.ppm_min.is_finite()
        || !inset.ppm_max.is_finite()
        || !(inset.ppm_max - inset.ppm_min).is_finite()
        || inset.ppm_max <= inset.ppm_min
    {
        return Err(RenderError::Svg(format!(
            "invalid zoom inset ppm range [{}, {}]",
            inset.ppm_min, inset.ppm_max
        )));
    }
    if let Some(bn) = inset.box_norm
        && !bn.iter().all(|v| v.is_finite())
    {
        return Err(RenderError::Svg(format!(
            "non-finite zoom inset box_norm {bn:?}"
        )));
    }
    Ok(())
}

fn validate_overlay(idx: usize, trace: &SpectrumOverlayExportTrace) -> Result<(), RenderError> {
    if trace.ppm_axis.len() != trace.intensities.len() || trace.ppm_axis.len() < 2 {
        return Err(RenderError::Svg(format!(
            "overlay trace {idx}: ppm_axis ({}) and intensities ({}) must have identical length >= 2",
            trace.ppm_axis.len(),
            trace.intensities.len()
        )));
    }
    if !trace.ppm_offset.is_finite() || !trace.y_scale.is_finite() {
        return Err(RenderError::Svg(format!(
            "overlay trace {idx}: non-finite ppm_offset {} or y_scale {}",
            trace.ppm_offset, trace.y_scale
        )));
    }
    Ok(())
}

/// Computes a clean 1/2/5 × 10^k major tick step for `span` targeting ~`target_ticks`.
fn nice_step(span: f64, target_ticks: f64) -> f64 {
    let raw = (span / target_ticks.max(2.0)).max(1e-9);
    let exp = raw.log10().floor();
    let mag = 10.0_f64.powf(exp);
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

fn format_ppm_tick(val: f64, step: f64) -> String {
    let snapped = if val.abs() < step * 1e-6 { 0.0 } else { val };
    let decimals = if !step.is_finite() || step >= 1.0 - 1e-9 {
        0
    } else if step >= 0.1 - 1e-9 {
        1
    } else if step >= 0.01 - 1e-9 {
        2
    } else if step >= 0.001 - 1e-9 {
        3
    } else {
        4
    };
    format!("{snapped:.decimals$}")
}

/// Collects finite `(ppm, intensity)` points inside `[ppm_min, ppm_max]`, sorted descending
/// in ppm (left -> right on the reversed NMR chemical shift axis), with exact linear boundary
/// interpolation whenever a cropped sub-window clips across finite samples outside `[ppm_min, ppm_max]`.
fn collect_window_points(
    ppm_axis: &[f64],
    intensity: &[f64],
    ppm_min: f64,
    ppm_max: f64,
) -> Vec<(f64, f64)> {
    let mut all_finite: Vec<(f64, f64)> = ppm_axis
        .iter()
        .zip(intensity)
        .filter_map(|(&p, &y)| (p.is_finite() && y.is_finite()).then_some((p, y)))
        .collect();
    // Sort descending in ppm so x increases monotonically left -> right.
    all_finite.sort_by(|a, b| b.0.total_cmp(&a.0));

    let interp_at = |(p0, y0): (f64, f64), (p1, y1): (f64, f64), boundary: f64| -> Option<(f64, f64)> {
        let dp = p1 - p0;
        if dp.abs() <= 1e-15 {
            return None;
        }
        let t = ((boundary - p0) / dp).clamp(0.0, 1.0);
        // Convex combination `(1 - t)*y0 + t*y1` avoids overflow even near `1e308`.
        let y = (1.0 - t) * y0 + t * y1;
        y.is_finite().then_some((boundary, y))
    };

    let mut pts: Vec<(f64, f64)> = Vec::new();
    // Left crop boundary (`ppm_max` in descending order): find pair `(outside > ppm_max, <= ppm_max)`.
    for pair in all_finite.windows(2) {
        if pair[0].0 > ppm_max && pair[1].0 < ppm_max {
            if let Some(left_pt) = interp_at(pair[0], pair[1], ppm_max) {
                pts.push(left_pt);
            }
            break;
        }
    }

    pts.extend(
        all_finite
            .iter()
            .copied()
            .filter(|&(p, _)| p >= ppm_min && p <= ppm_max),
    );

    // Right crop boundary (`ppm_min` in descending order): find pair `(>= ppm_min, outside < ppm_min)`.
    for pair in all_finite.windows(2) {
        if pair[0].0 > ppm_min && pair[1].0 < ppm_min {
            if let Some(right_pt) = interp_at(pair[0], pair[1], ppm_min) {
                pts.push(right_pt);
            }
            break;
        }
    }

    pts
}

/// Lossless min-max bucket decimation preserving narrow peak maxima and negative dips.
fn decimate_trace(pts: &[(f64, f64)], max_buckets: usize) -> Vec<(f64, f64)> {
    if pts.len() <= max_buckets.saturating_mul(2) || max_buckets < 4 {
        return pts.to_vec();
    }
    let mut out = Vec::with_capacity(max_buckets * 2);
    let n = pts.len();
    for b in 0..max_buckets {
        let lo = b * n / max_buckets;
        let hi = ((b + 1) * n / max_buckets).min(n);
        if lo >= hi {
            continue;
        }
        let mut min_i = lo;
        let mut max_i = lo;
        for (i, &(_, y)) in pts.iter().enumerate().take(hi).skip(lo) {
            if y < pts[min_i].1 {
                min_i = i;
            }
            if y > pts[max_i].1 {
                max_i = i;
            }
        }
        if min_i == max_i {
            out.push(pts[min_i]);
        } else if min_i < max_i {
            out.push(pts[min_i]);
            out.push(pts[max_i]);
        } else {
            out.push(pts[max_i]);
            out.push(pts[min_i]);
        }
    }
    out
}

/// Drawing rectangle (pt) together with the reversed ppm window it displays.
#[derive(Clone, Copy, Debug)]
struct PlotFrame {
    left: f64,
    top: f64,
    w: f64,
    h: f64,
    ppm_min: f64,
    ppm_max: f64,
    /// Baseline position as a fraction of `h` from the top.
    baseline_frac: f64,
    /// Fraction of `h` kept free above the tallest signal for peak labels.
    headroom_frac: f64,
    is_inset: bool,
}

impl PlotFrame {
    fn x_of(&self, ppm: f64) -> f64 {
        self.left + ((self.ppm_max - ppm) / (self.ppm_max - self.ppm_min)) * self.w
    }

    fn y_base(&self) -> f64 {
        self.top + self.h * self.baseline_frac
    }
}

/// Maps intensities to page y coordinates inside one [`PlotFrame`].
#[derive(Clone, Copy, Debug)]
struct IntensityScale {
    y_norm: f64,
    pt_per_norm: f64,
    y_scale: f64,
    y_base: f64,
    y_lo: f64,
    y_hi: f64,
}

impl IntensityScale {
    fn new(frame: &PlotFrame, window_pts: &[(f64, f64)], y_scale: f64) -> Self {
        // Determine intensity scale robustly without overflow even near f64::MAX (e.g. 1e308).
        let mut y_max = 0.0_f64;
        let mut y_min = 0.0_f64;
        for &(_, y) in window_pts {
            y_max = y_max.max(y);
            y_min = y_min.min(y);
        }
        let y_abs_max = y_max.abs().max(y_min.abs());
        let y_norm = if y_abs_max.is_finite() && y_abs_max > 1e-12 {
            y_abs_max
        } else {
            1.0
        };
        let y_pos_norm = (y_max / y_norm).max(0.0);
        let y_neg_norm = (-y_min / y_norm).max(0.0);
        let denom_norm = y_pos_norm.max(y_neg_norm * 4.0).max(1e-12);

        let trace_h = frame.h * (frame.baseline_frac - frame.headroom_frac).max(0.2);
        let y_lo = (frame.top + 2.0).min(frame.top + frame.h);
        Self {
            y_norm,
            pt_per_norm: trace_h / denom_norm,
            y_scale,
            y_base: frame.y_base(),
            y_lo,
            y_hi: (frame.top + frame.h - 2.0).max(y_lo),
        }
    }

    fn y_of(&self, val: f64) -> f64 {
        let scaled = (val / self.y_norm) * self.pt_per_norm * self.y_scale;
        (self.y_base - scaled).clamp(self.y_lo, self.y_hi)
    }
}

/// Spectrum trace polyline (decimated cleanly to ~2 pts/pt).
fn push_trace(
    lines: &mut Vec<PolylineOp>,
    frame: &PlotFrame,
    scale: &IntensityScale,
    window_pts: &[(f64, f64)],
    color_rgba: u32,
) {
    let max_buckets = (frame.w * 2.5).round().clamp(120.0, 2000.0) as usize;
    let trace_pts = decimate_trace(window_pts, max_buckets);
    if trace_pts.len() >= 2 {
        lines.push(PolylineOp {
            points: trace_pts
                .iter()
                .map(|&(p, y)| (frame.x_of(p), scale.y_of(y)))
                .collect(),
            stroke_rgba: color_rgba,
            stroke_width_pt: if frame.is_inset { 0.55 } else { 0.65 },
            dashed: false,
        });
    }
}

/// Integral step curves with normalized H labels, then peak shift callouts.
fn push_annotations(
    out: &mut PlotOps,
    frame: &PlotFrame,
    scale: &IntensityScale,
    window_pts: &[(f64, f64)],
    peaks: &[SpectrumPeakMark],
    integrals: &[SpectrumIntegralMark],
) {
    let PlotFrame {
        left,
        top,
        w,
        h,
        ppm_min,
        ppm_max,
        is_inset,
        ..
    } = *frame;
    let span = ppm_max - ppm_min;
    let y_base = scale.y_base;

    // 1. Integral step curves + normalized H labels.
    let int_step_h = (h * if is_inset { 0.14 } else { 0.16 }).clamp(4.0, 36.0).min(h * 0.5);
    let int_base_y = (y_base - h * 0.03).clamp(top + int_step_h, top + h);
    for integ in integrals {
        if !integ.ppm_high.is_finite()
            || !integ.ppm_low.is_finite()
            || !integ.n_h.is_finite()
        {
            continue;
        }
        let hi = integ.ppm_high.max(integ.ppm_low);
        let lo = integ.ppm_high.min(integ.ppm_low);
        if lo > ppm_max || hi < ppm_min {
            continue;
        }
        let sub: Vec<(f64, f64)> = window_pts
            .iter()
            .copied()
            .filter(|&(p, _)| p <= hi && p >= lo)
            .collect();
        let x_left = frame.x_of(hi.min(ppm_max));
        let x_right = frame.x_of(lo.max(ppm_min));
        let mut curve = Vec::new();
        if sub.len() >= 2 {
            // Normalize intensities by max finite positive value (fallback `y_norm`) and `dp` by
            // `span` before trapezoidal accumulation so 1e308 inputs never overflow to Inf/NaN.
            let sub_max = sub
                .iter()
                .fold(0.0_f64, |m, &(_, y)| m.max(y.max(0.0)));
            let int_norm = if sub_max.is_finite() && sub_max > 0.0 {
                sub_max
            } else {
                scale.y_norm
            };
            let mut cum = Vec::with_capacity(sub.len());
            let mut acc = 0.0_f64;
            cum.push(0.0);
            for pair in sub.windows(2) {
                let dp_norm = (pair[0].0 - pair[1].0).abs() / span;
                let y0 = pair[0].1.max(0.0) / int_norm;
                let y1 = pair[1].1.max(0.0) / int_norm;
                let area = 0.5 * (y0 + y1) * dp_norm;
                if area.is_finite() {
                    acc += area;
                }
                cum.push(acc);
            }
            let step = (sub.len() / 64).max(1);
            for (idx, &(p, _)) in sub.iter().enumerate() {
                if idx % step == 0 || idx + 1 == sub.len() {
                    let frac = if acc > 1e-15 && acc.is_finite() {
                        (cum[idx] / acc).clamp(0.0, 1.0)
                    } else {
                        0.0
                    };
                    curve.push((frame.x_of(p), int_base_y - frac * int_step_h));
                }
            }
        } else {
            curve.push((x_left, int_base_y));
            curve.push((x_right, int_base_y - int_step_h));
        }
        if curve.len() >= 2 {
            out.integral_lines.push(PolylineOp {
                points: curve,
                stroke_rgba: COLOR_INTEGRAL,
                stroke_width_pt: 0.65,
                dashed: false,
            });
        }
        let mid_x = 0.5 * (x_left + x_right);
        let text = integ
            .label
            .clone()
            .unwrap_or_else(|| format!("{:.2}", integ.n_h));
        out.integral_labels.push(LabelOp {
            x: mid_x,
            y: (top + h - 3.0).min(y_base + if is_inset { 8.5 } else { 11.0 }),
            text,
            size_pt: if is_inset { 5.8 } else { 6.8 },
            bold: false,
            align: TextAlign::Center,
            color_rgba: COLOR_INTEGRAL,
        });
    }

    // 2. Peak shift callouts with greedy horizontal spacing.
    let mut visible_peaks: Vec<(f64, f64, String)> = peaks
        .iter()
        .filter(|pk| {
            pk.ppm.is_finite()
                && pk.intensity.is_finite()
                && pk.ppm >= ppm_min
                && pk.ppm <= ppm_max
        })
        .map(|pk| {
            let text = pk
                .label
                .clone()
                .unwrap_or_else(|| format!("{:.2}", pk.ppm));
            (frame.x_of(pk.ppm), scale.y_of(pk.intensity), text)
        })
        .collect();
    visible_peaks.sort_by(|a, b| a.0.total_cmp(&b.0));

    let label_size = if is_inset { 5.5 } else { 6.5 };
    let min_dx = label_size * 3.1;
    let mut placed_x: Vec<f64> = visible_peaks.iter().map(|p| p.0).collect();
    for i in 1..placed_x.len() {
        if placed_x[i] < placed_x[i - 1] + min_dx {
            placed_x[i] = placed_x[i - 1] + min_dx;
        }
    }
    let right_limit = (left + w - 4.0).max(left + 4.0);
    if let Some(&last) = placed_x.last()
        && last > right_limit
    {
        let shift = last - right_limit;
        for x in &mut placed_x {
            *x = (*x - shift).max(left + 4.0);
        }
    }

    for ((orig_x, py, text), lx) in visible_peaks.into_iter().zip(placed_x) {
        let tick_top = (py - 8.0).max(top + label_size + 3.0).min(top + h);
        let tick_bot = (py - 1.5).max(tick_top + 1.0).min(top + h);
        out.peak_lines.push(PolylineOp {
            points: vec![(orig_x, tick_bot), (lx, tick_top)],
            stroke_rgba: COLOR_PEAK,
            stroke_width_pt: 0.45,
            dashed: false,
        });
        out.peak_labels.push(LabelOp {
            x: lx,
            y: (tick_top - 2.0).max(top + label_size),
            text,
            size_pt: label_size,
            bold: false,
            align: TextAlign::Center,
            color_rgba: COLOR_PEAK,
        });
    }
}

/// Reversed ppm bottom axis with major & minor ticks.
fn push_ppm_axis(out: &mut PlotOps, frame: &PlotFrame, bottom_pad_pt: f64) {
    let PlotFrame {
        left,
        w,
        ppm_min,
        ppm_max,
        is_inset,
        ..
    } = *frame;
    let span = ppm_max - ppm_min;
    let axis_y = frame.top + frame.h;
    out.axes_lines.push(PolylineOp {
        points: vec![(left, axis_y), (left + w, axis_y)],
        stroke_rgba: COLOR_AXIS,
        stroke_width_pt: if is_inset { 0.65 } else { 0.8 },
        dashed: false,
    });

    let major_step = nice_step(span, if is_inset { 5.0 } else { 10.0 });
    let minor_step = major_step / 5.0;
    let major_len = (if is_inset { 3.0_f64 } else { 4.2_f64 }).min(bottom_pad_pt * 0.35);
    let minor_len = (if is_inset { 1.6_f64 } else { 2.2_f64 }).min(major_len * 0.55);

    let k_min_f = (ppm_min / minor_step).ceil();
    let k_max_f = (ppm_max / minor_step).floor();
    if k_min_f.is_finite() && k_max_f.is_finite() && k_max_f >= k_min_f {
        let count = ((k_max_f - k_min_f) as u64).min(200);
        for offset in 0..=count {
            let k_f = k_min_f + offset as f64;
            let ppm = k_f * minor_step;
            if ppm < ppm_min - span * 1e-9 || ppm > ppm_max + span * 1e-9 {
                continue;
            }
            let tx = frame.x_of(ppm);
            let is_major = (k_f.round() as i64).rem_euclid(5) == 0;
            let tlen = if is_major { major_len } else { minor_len };
            out.axes_lines.push(PolylineOp {
                points: vec![(tx, axis_y), (tx, axis_y + tlen)],
                stroke_rgba: COLOR_AXIS,
                stroke_width_pt: if is_major { 0.7 } else { 0.45 },
                dashed: false,
            });
            if is_major {
                let tick_size = if is_inset { 5.8 } else { 7.5 };
                let label_offset = if is_inset { 6.5 } else { 8.5 };
                if tlen + label_offset <= bottom_pad_pt - 0.5 {
                    out.axes_labels.push(LabelOp {
                        x: tx,
                        y: axis_y + tlen + label_offset,
                        text: format_ppm_tick(ppm, major_step),
                        size_pt: tick_size,
                        bold: false,
                        align: TextAlign::Center,
                        color_rgba: COLOR_AXIS,
                    });
                }
            }
        }
    }
}

/// An overlay trace reduced to its labelled, ppm-shifted points inside the plotted window.
struct WindowedOverlay {
    label: String,
    color_rgba: u32,
    y_scale: f64,
    pts: Vec<(f64, f64)>,
}

/// Overlay traces that are drawn under the current mode, clipped to `[ppm_min, ppm_max]`.
fn visible_overlays(spec: &SpectrumExportSpec, ppm_min: f64, ppm_max: f64) -> Vec<WindowedOverlay> {
    if spec.stack_mode == SpectrumStackExportMode::Single {
        return Vec::new();
    }
    spec.overlay_traces
        .iter()
        .enumerate()
        .filter(|(_, t)| t.color_rgba & 0xFF != 0)
        .map(|(idx, t)| {
            let shifted: Vec<f64> = t.ppm_axis.iter().map(|p| p + t.ppm_offset).collect();
            WindowedOverlay {
                label: non_blank_line(&t.label).unwrap_or_else(|| format!("Trace {}", idx + 1)),
                color_rgba: t.color_rgba,
                y_scale: t.y_scale,
                pts: collect_window_points(&shifted, &t.intensities, ppm_min, ppm_max),
            }
        })
        .collect()
}

/// Collapses whitespace runs (including line breaks) to single spaces; `None` when blank.
fn non_blank_line(text: &str) -> Option<String> {
    let line = text.split_whitespace().collect::<Vec<_>>().join(" ");
    (!line.is_empty()).then_some(line)
}

fn text_width(shaper: &mut TextShaper, text: &str, size_pt: f64) -> f64 {
    let ext = shaper
        .shape(&RichText::plain(text), &RichTextStyle::arimo(size_pt))
        .extent();
    if ext.is_empty() {
        0.0
    } else {
        ext.max_x - ext.min_x
    }
}

/// Shortens `text` with an ellipsis until it fits `max_w`; returns it with its shaped width.
fn fit_text(shaper: &mut TextShaper, text: &str, size_pt: f64, max_w: f64) -> (String, f64) {
    const MAX_CHARS: usize = 120;
    let mut chars: Vec<char> = text.chars().take(MAX_CHARS + 1).collect();
    let mut out = text.to_owned();
    if chars.len() > MAX_CHARS {
        chars.pop();
        out = format!("{}\u{2026}", chars.iter().collect::<String>());
    }
    let mut width = text_width(shaper, &out, size_pt);
    while width > max_w && chars.len() > 1 {
        chars.pop();
        out = format!("{}\u{2026}", chars.iter().collect::<String>().trim_end());
        width = text_width(shaper, &out, size_pt);
    }
    (out, width)
}

/// Nudges sorted, centered labels of the given widths apart while staying inside `[lo, hi]`.
/// Labels that cannot fit side by side are compressed evenly rather than dropped.
fn spread_centered(xs: &mut [f64], widths: &[f64], gap: f64, lo: f64, hi: f64) {
    let n = xs.len();
    if n == 0 {
        return;
    }
    let total: f64 = widths.iter().sum::<f64>() + gap * (n - 1) as f64;
    let squeeze = ((hi - lo) / total.max(1e-9)).min(1.0);
    let pitch = |i: usize| (0.5 * (widths[i - 1] + widths[i]) + gap) * squeeze;
    xs[0] = xs[0].max(lo + 0.5 * widths[0] * squeeze);
    for i in 1..n {
        xs[i] = xs[i].max(xs[i - 1] + pitch(i));
    }
    xs[n - 1] = xs[n - 1].min(hi - 0.5 * widths[n - 1] * squeeze);
    for i in (1..n).rev() {
        xs[i - 1] = xs[i - 1].min(xs[i] - pitch(i));
    }
}

/// Impurity marks inside the frame's window as `(x, label)`, sorted left to right.
fn visible_impurities(marks: &[SpectrumImpurityMark], frame: &PlotFrame) -> Vec<(f64, String)> {
    let mut visible: Vec<(f64, String)> = marks
        .iter()
        .filter(|m| m.ppm.is_finite() && m.ppm >= frame.ppm_min && m.ppm <= frame.ppm_max)
        .map(|m| {
            let label = non_blank_line(&m.label).unwrap_or_else(|| format!("{:.2}", m.ppm));
            (frame.x_of(m.ppm), label)
        })
        .collect();
    visible.sort_by(|a, b| a.0.total_cmp(&b.0));
    visible
}

fn ghost_tick(points: Vec<(f64, f64)>) -> PolylineOp {
    PolylineOp {
        points,
        stroke_rgba: COLOR_IMPURITY_TICK,
        stroke_width_pt: 0.4,
        dashed: true,
    }
}

/// Dashed ghost ticks from `y_top` down to tags that sit directly above the ppm axis.
fn tagged_impurities(
    shaper: &mut TextShaper,
    marks: &[SpectrumImpurityMark],
    frame: &PlotFrame,
    y_top: f64,
) -> (Vec<PolylineOp>, Vec<LabelOp>) {
    const TAG_SIZE: f64 = 5.5;
    let mut visible = visible_impurities(marks, frame);
    let mut widths = Vec::with_capacity(visible.len());
    for (_, label) in &mut visible {
        let (fitted, width) = fit_text(shaper, label, TAG_SIZE, frame.w * 0.3);
        *label = fitted;
        widths.push(width);
    }
    let mut tag_x: Vec<f64> = visible.iter().map(|v| v.0).collect();
    spread_centered(&mut tag_x, &widths, 3.0, frame.left, frame.left + frame.w);

    let tag_y = frame.top + frame.h - 2.5;
    let tag_top = tag_y - TAG_SIZE;
    let elbow = (tag_top - 4.0).max(y_top);
    let mut ticks = Vec::with_capacity(visible.len());
    let mut tags = Vec::with_capacity(visible.len());
    for ((x, text), lx) in visible.into_iter().zip(tag_x) {
        ticks.push(ghost_tick(vec![(x, y_top), (x, elbow), (lx, tag_top)]));
        tags.push(LabelOp {
            x: lx,
            y: tag_y,
            text,
            size_pt: TAG_SIZE,
            bold: false,
            align: TextAlign::Center,
            color_rgba: COLOR_IMPURITY_TAG,
        });
    }
    (ticks, tags)
}

/// Upper-right color legend for the `Overlay` mode.
struct Legend {
    frame: RectOp,
    swatches: Vec<PolylineOp>,
    labels: Vec<LabelOp>,
}

fn build_legend(shaper: &mut TextShaper, entries: &[(String, u32)], plot: &PlotFrame) -> Legend {
    const SIZE: f64 = 6.5;
    const ROW_H: f64 = 9.0;
    const PAD: f64 = 4.0;
    const SWATCH_W: f64 = 11.0;
    const SWATCH_GAP: f64 = 4.0;

    let max_rows = (((plot.h * 0.45 - 2.0 * PAD) / ROW_H).floor().max(2.0)) as usize;
    let mut rows: Vec<(String, Option<u32>)> = entries
        .iter()
        .map(|(label, color)| (label.clone(), Some(*color)))
        .collect();
    if rows.len() > max_rows {
        let hidden = rows.len() - (max_rows - 1);
        rows.truncate(max_rows - 1);
        rows.push((format!("+{hidden} more"), None));
    }

    let max_text_w = (plot.w * 0.44 - 2.0 * PAD - SWATCH_W - SWATCH_GAP).max(8.0);
    let mut text_w = 0.0_f64;
    for (label, _) in &mut rows {
        let (fitted, width) = fit_text(shaper, label, SIZE, max_text_w);
        *label = fitted;
        text_w = text_w.max(width);
    }

    let w = 2.0 * PAD + SWATCH_W + SWATCH_GAP + text_w;
    let h = 2.0 * PAD + ROW_H * rows.len() as f64;
    let x = plot.left + plot.w - w - 2.0;
    let y = plot.top + 2.0;
    let mut swatches = Vec::new();
    let mut labels = Vec::new();
    for (i, (text, color)) in rows.into_iter().enumerate() {
        let mid_y = y + PAD + ROW_H * (i as f64 + 0.5);
        if let Some(stroke_rgba) = color {
            swatches.push(PolylineOp {
                points: vec![(x + PAD, mid_y), (x + PAD + SWATCH_W, mid_y)],
                stroke_rgba,
                stroke_width_pt: 1.2,
                dashed: false,
            });
        }
        labels.push(LabelOp {
            x: x + PAD + SWATCH_W + SWATCH_GAP,
            y: mid_y + SIZE * 0.36,
            text,
            size_pt: SIZE,
            bold: false,
            align: TextAlign::Left,
            color_rgba: COLOR_AXIS,
        });
    }
    Legend {
        frame: RectOp {
            x,
            y,
            w,
            h,
            fill_rgba: Some(COLOR_INSET_BG),
            stroke_rgba: Some(COLOR_CONNECTOR),
            stroke_width_pt: 0.4,
        },
        swatches,
        labels,
    }
}

/// `true` when any trace segment or peak callout reaches into `r`.
fn artwork_enters_rect(plot: &PlotOps, overlay_lines: &[PolylineOp], r: &RectOp) -> bool {
    let (x0, y0, x1, y1) = (r.x - 1.5, r.y - 1.5, r.x + r.w + 1.5, r.y + r.h + 1.5);
    let hits = |ax: f64, ay: f64, bx: f64, by: f64| {
        ax.min(bx) <= x1 && ax.max(bx) >= x0 && ay.min(by) <= y1 && ay.max(by) >= y0
    };
    let line_hits = plot
        .trace_lines
        .iter()
        .chain(&plot.peak_lines)
        .chain(overlay_lines)
        .any(|l| {
            l.points
                .windows(2)
                .any(|s| hits(s[0].0, s[0].1, s[1].0, s[1].1))
        });
    line_hits
        || plot.peak_labels.iter().any(|l| {
            let half_w = 0.28 * l.size_pt * l.text.chars().count() as f64;
            hits(l.x - half_w, l.y - l.size_pt, l.x + half_w, l.y)
        })
}

/// Everything drawn for the main plot, before it is split into paint-ordered groups.
struct MainPlot {
    ops: PlotOps,
    overlay_lines: Vec<PolylineOp>,
    lane_ops: DrawGroup,
    legend: Option<Legend>,
    impurities: (Vec<PolylineOp>, Vec<LabelOp>),
    /// Baseline of the primary spectrum, where inset callouts start.
    primary_base_y: f64,
}

fn primary_label(spec: &SpectrumExportSpec) -> String {
    non_blank_line(&spec.title)
        .or_else(|| non_blank_line(&format!("{} NMR", spec.nucleus)))
        .unwrap_or_default()
}

fn build_main_plot(spec: &SpectrumExportSpec, full: &PlotFrame, bottom_pad: f64) -> MainPlot {
    let main_pts =
        collect_window_points(&spec.ppm_axis, &spec.intensity, spec.ppm_min, spec.ppm_max);
    let overlays = visible_overlays(spec, spec.ppm_min, spec.ppm_max);
    let has_impurities = spec
        .impurity_marks
        .iter()
        .any(|m| m.ppm.is_finite() && m.ppm >= spec.ppm_min && m.ppm <= spec.ppm_max);

    let mut plot = if spec.stack_mode == SpectrumStackExportMode::Stacked && !overlays.is_empty() {
        with_spectrum_shaper(|shaper| {
            build_stacked_lanes(shaper, spec, full, &main_pts, &overlays, has_impurities)
        })
    } else {
        let draw = |frame: &PlotFrame| {
            let mut ops = PlotOps::default();
            let mut overlay_lines = Vec::new();
            for o in &overlays {
                let scale = IntensityScale::new(frame, &o.pts, o.y_scale);
                push_trace(&mut overlay_lines, frame, &scale, &o.pts, o.color_rgba);
            }
            let scale = IntensityScale::new(frame, &main_pts, 1.0);
            push_trace(&mut ops.trace_lines, frame, &scale, &main_pts, COLOR_TRACE);
            push_annotations(&mut ops, frame, &scale, &main_pts, &spec.peaks, &spec.integrals);
            (ops, overlay_lines)
        };
        let mut frame = *full;
        let (mut ops, mut overlay_lines) = draw(&frame);
        let mut legend = None;
        if !overlays.is_empty() {
            let mut entries = vec![(primary_label(spec), COLOR_TRACE)];
            entries.extend(overlays.iter().map(|o| (o.label.clone(), o.color_rgba)));
            let lg = with_spectrum_shaper(|shaper| build_legend(shaper, &entries, full));
            // Lower the traces below the legend only when it would otherwise hide signal, and
            // never by more than half the plot height.
            let lowered = lg.frame.h + 3.0;
            if artwork_enters_rect(&ops, &overlay_lines, &lg.frame) && lowered <= full.h * 0.5 {
                frame.top += lowered;
                frame.h -= lowered;
                (ops, overlay_lines) = draw(&frame);
            }
            legend = Some(lg);
        }
        MainPlot {
            ops,
            overlay_lines,
            lane_ops: DrawGroup::new("nmr-lane-labels"),
            legend,
            impurities: (Vec::new(), Vec::new()),
            primary_base_y: frame.y_base(),
        }
    };

    push_ppm_axis(&mut plot.ops, full, bottom_pad);
    if has_impurities {
        let y_top = if spec.stack_mode == SpectrumStackExportMode::Stacked && !overlays.is_empty() {
            full.top
        } else {
            plot.primary_base_y - full.h * 0.2
        };
        plot.impurities = with_spectrum_shaper(|shaper| {
            tagged_impurities(shaper, &spec.impurity_marks, full, y_top)
        });
    }
    plot
}

/// Evenly spaced lanes: the primary spectrum at the bottom, overlay traces stacked upwards. Each
/// lane keeps a strip at its top for the right-aligned label, so labels never cover signal.
fn build_stacked_lanes(
    shaper: &mut TextShaper,
    spec: &SpectrumExportSpec,
    full: &PlotFrame,
    main_pts: &[(f64, f64)],
    overlays: &[WindowedOverlay],
    has_impurities: bool,
) -> MainPlot {
    let tag_strip = if has_impurities { (full.h * 0.2).min(9.5) } else { 0.0 };
    let lane_count = overlays.len() + 1;
    let lane_h = (full.h - tag_strip) / lane_count as f64;
    let label_strip = (lane_h * 0.3).min(9.0);
    let label_size = (label_strip * 0.76).max(0.5);

    // Deepest and highest excursion of a trace from its baseline.
    let extent = |pts: &[(f64, f64)], y_scale: f64| {
        let (lo, hi) = pts
            .iter()
            .fold((0.0_f64, 0.0_f64), |(lo, hi), &(_, y)| (lo.min(y), hi.max(y)));
        if y_scale < 0.0 { (hi, -lo) } else { (-lo, hi) }
    };
    // All lanes leave the same room below the baseline, which spaces the baselines evenly. Only
    // mostly negative traces get a centered baseline of their own.
    let dips = |(down, up): (f64, f64)| down > up * 0.03 && down <= up;
    let needs_room_below = !spec.integrals.is_empty()
        || dips(extent(main_pts, 1.0))
        || overlays.iter().any(|o| dips(extent(&o.pts, o.y_scale)));

    let lane_top = |lane: usize| full.top + (lane_count - 1 - lane) as f64 * lane_h;
    let lane_frame = |lane: usize, pts: &[(f64, f64)], y_scale: f64, annotated: bool| {
        let h = lane_h - label_strip;
        let (down, up) = extent(pts, y_scale);
        let has_peaks = annotated && !spec.peaks.is_empty();
        PlotFrame {
            top: lane_top(lane) + label_strip,
            h,
            baseline_frac: if down > up {
                0.45
            } else if needs_room_below {
                0.78
            } else {
                0.94
            },
            headroom_frac: if has_peaks {
                (18.0 / h).clamp(0.16, 0.45)
            } else {
                0.04
            },
            ..*full
        }
    };

    let mut lane_ops = DrawGroup::new("nmr-lane-labels");
    let mut label_lane = |shaper: &mut TextShaper, lane: usize, text: &str, color: u32| {
        let right = full.left + full.w - 2.0;
        let y = lane_top(lane) + label_strip * 0.84;
        let (text, width) = fit_text(shaper, text, label_size, full.w * 0.6);
        let swatch_y = y - label_size * 0.36;
        lane_ops.ops.push(DrawOp::Line(PolylineOp {
            points: vec![
                (right - width - 13.0, swatch_y),
                (right - width - 4.0, swatch_y),
            ],
            stroke_rgba: color,
            stroke_width_pt: 1.2,
            dashed: false,
        }));
        lane_ops.ops.push(DrawOp::Label(LabelOp {
            x: right,
            y,
            text,
            size_pt: label_size,
            bold: false,
            align: TextAlign::Right,
            color_rgba: COLOR_AXIS,
        }));
    };

    let mut ops = PlotOps::default();
    let primary = lane_frame(0, main_pts, 1.0, true);
    let scale = IntensityScale::new(&primary, main_pts, 1.0);
    push_trace(&mut ops.trace_lines, &primary, &scale, main_pts, COLOR_TRACE);
    push_annotations(&mut ops, &primary, &scale, main_pts, &spec.peaks, &spec.integrals);
    label_lane(shaper, 0, &primary_label(spec), COLOR_TRACE);

    let mut overlay_lines = Vec::new();
    for (i, o) in overlays.iter().enumerate() {
        let frame = lane_frame(i + 1, &o.pts, o.y_scale, false);
        let scale = IntensityScale::new(&frame, &o.pts, o.y_scale);
        push_trace(&mut overlay_lines, &frame, &scale, &o.pts, o.color_rgba);
        label_lane(shaper, i + 1, &o.label, o.color_rgba);
    }

    MainPlot {
        ops,
        overlay_lines,
        lane_ops,
        legend: None,
        impurities: (Vec::new(), Vec::new()),
        primary_base_y: primary.y_base(),
    }
}

/// Page rectangle of an inset whose normalized box is `[x, y, width, height]`.
fn inset_rect(full: &PlotFrame, [nx, ny, nw, nh]: [f64; 4]) -> RectOp {
    let ix = full.left + nx.clamp(0.0, 0.8) * full.w;
    let iy = full.top + ny.clamp(0.0, 0.8) * full.h;
    RectOp {
        x: ix,
        y: iy,
        w: (nw.clamp(0.15, 0.92) * full.w).min(full.left + full.w - ix),
        h: (nh.clamp(0.15, 0.85) * full.h).min(full.top + full.h - iy),
        fill_rgba: Some(COLOR_INSET_BG),
        stroke_rgba: Some(COLOR_INSET_BORDER),
        stroke_width_pt: 0.6,
    }
}

/// Page x-range of the source region of `inset`; `None` if it lies outside the main window.
fn inset_source_span(full: &PlotFrame, inset: &SpectrumInsetSpec) -> Option<(f64, f64)> {
    (inset.ppm_max >= full.ppm_min && inset.ppm_min <= full.ppm_max).then(|| {
        (
            full.x_of(inset.ppm_max.clamp(full.ppm_min, full.ppm_max)),
            full.x_of(inset.ppm_min.clamp(full.ppm_min, full.ppm_max)),
        )
    })
}

fn dashed_connector(from: (f64, f64), to: (f64, f64)) -> PolylineOp {
    PolylineOp {
        points: vec![from, to],
        stroke_rgba: COLOR_CONNECTOR,
        stroke_width_pt: 0.5,
        dashed: true,
    }
}

/// Callout of an extra inset: a bracket under the source region joined to the box corners.
fn callout_bracket(full: &PlotFrame, inset: &SpectrumInsetSpec, rect: &RectOp, base_y: f64) -> Vec<PolylineOp> {
    let Some((zx_l, zx_r)) = inset_source_span(full, inset) else {
        return Vec::new();
    };
    let (y0, y1) = (base_y + 1.0, base_y + 3.5);
    // Join the box edge that faces the bracket.
    let box_y = if rect.y > y1 { rect.y } else { rect.y + rect.h };
    vec![
        dashed_connector((zx_l, y0), (rect.x, box_y)),
        dashed_connector((zx_r, y0), (rect.x + rect.w, box_y)),
        PolylineOp {
            points: vec![(zx_l, y0), (zx_l, y1), (zx_r, y1), (zx_r, y0)],
            stroke_rgba: COLOR_INSET_BORDER,
            stroke_width_pt: 0.6,
            dashed: false,
        },
    ]
}

/// Opaque inset box with title, reversed mini-axis, traces, and annotations.
fn inset_group(
    mut group: DrawGroup,
    spec: &SpectrumExportSpec,
    inset_spec: &SpectrumInsetSpec,
    rect: RectOp,
) -> DrawGroup {
    let RectOp {
        x: ix,
        y: iy,
        w: iw,
        h: ih,
        ..
    } = rect;
    let inner_pad_x = (iw * 0.08).clamp(2.0, 6.0);
    let inner_pad_top = (ih * 0.16).clamp(3.0, 12.0);
    let inner_pad_bot = (ih * 0.22).clamp(4.0, 14.0);

    let title = inset_spec
        .title
        .as_ref()
        .filter(|t| !t.trim().is_empty() && inner_pad_top >= 8.0)
        .map(|t| LabelOp {
            x: ix + 4.0,
            y: iy + 9.0,
            text: t.clone(),
            size_pt: 6.5,
            bold: true,
            align: TextAlign::Left,
            color_rgba: COLOR_AXIS,
        });

    let frame = PlotFrame {
        left: ix + inner_pad_x,
        top: iy + inner_pad_top,
        w: (iw - 2.0 * inner_pad_x).max(1.0),
        h: (ih - inner_pad_top - inner_pad_bot).max(1.0),
        ppm_min: inset_spec.ppm_min,
        ppm_max: inset_spec.ppm_max,
        baseline_frac: 0.84,
        headroom_frac: 0.22,
        is_inset: true,
    };
    let pts = collect_window_points(
        &spec.ppm_axis,
        &spec.intensity,
        inset_spec.ppm_min,
        inset_spec.ppm_max,
    );
    let mut plot = PlotOps::default();
    if spec.stack_mode == SpectrumStackExportMode::Overlay {
        for o in visible_overlays(spec, inset_spec.ppm_min, inset_spec.ppm_max) {
            let scale = IntensityScale::new(&frame, &o.pts, o.y_scale);
            push_trace(&mut plot.trace_lines, &frame, &scale, &o.pts, o.color_rgba);
        }
    }
    let scale = IntensityScale::new(&frame, &pts, 1.0);
    push_trace(&mut plot.trace_lines, &frame, &scale, &pts, COLOR_TRACE);
    push_annotations(&mut plot, &frame, &scale, &pts, &spec.peaks, &spec.integrals);
    push_ppm_axis(&mut plot, &frame, inner_pad_bot);

    group = group
        .with_rect(rect)
        .with(Vec::new(), title.into_iter().collect())
        .with(plot.axes_lines, plot.axes_labels);
    // Ticks only: the tag row of an inset is occupied by its integral labels, and the same marks
    // are tagged on the main axis.
    let tick_top = frame.y_base() - frame.h * 0.2;
    let ghost_ticks = visible_impurities(&spec.impurity_marks, &frame)
        .into_iter()
        .map(|(x, _)| ghost_tick(vec![(x, tick_top), (x, frame.top + frame.h)]))
        .collect();
    group = group.with(ghost_ticks, Vec::new());
    group
        .with(plot.trace_lines, Vec::new())
        .with(plot.integral_lines, plot.integral_labels)
        .with(plot.peak_lines, plot.peak_labels)
}

/// Boxes `[x0, y0, x1, y1]` of everything in the main plot that an inset should not hide: signal
/// (but not flat baseline, which stacked lanes have everywhere), peak labels, and lane labels.
fn artwork_boxes(main: &MainPlot) -> Vec<[f64; 4]> {
    const FLAT_PT: f64 = 1.5;
    let mut boxes = Vec::new();
    for line in main.ops.trace_lines.iter().chain(&main.overlay_lines) {
        let mut ys: Vec<f64> = line.points.iter().map(|p| p.1).collect();
        ys.sort_by(f64::total_cmp);
        let Some(&baseline) = ys.get(ys.len() / 2) else {
            continue;
        };
        boxes.extend(line.points.windows(2).filter_map(|s| {
            let ((ax, ay), (bx, by)) = (s[0], s[1]);
            let is_signal = (ay - baseline).abs().max((by - baseline).abs()) > FLAT_PT;
            is_signal.then(|| [ax.min(bx), ay.min(by), ax.max(bx), ay.max(by)])
        }));
    }
    let lane_labels = main.lane_ops.ops.iter().filter_map(|op| match op {
        DrawOp::Label(l) => Some(l),
        _ => None,
    });
    for l in main.ops.peak_labels.iter().chain(lane_labels) {
        let w = 0.56 * l.size_pt * l.text.chars().count() as f64;
        let x0 = match l.align {
            TextAlign::Left => l.x,
            TextAlign::Center => l.x - 0.5 * w,
            // Lane labels are preceded by their color swatch.
            TextAlign::Right => l.x - w - 13.0,
        };
        boxes.push([x0, l.y - l.size_pt, l.x.max(x0 + w), l.y]);
    }
    boxes
}

/// Normalized box for an inset without an explicit placement. It never overlaps the already `taken`
/// rectangles, hides as little `artwork` as possible, and otherwise trades a large box against one
/// close to page x `near_x`.
fn free_inset_box(
    full: &PlotFrame,
    taken: &[RectOp],
    artwork: &[[f64; 4]],
    near_x: f64,
) -> [f64; 4] {
    const GAP: f64 = 3.0;
    const FALLBACK: [f64; 4] = [0.54, 0.50, 0.42, 0.30];
    const WIDTHS: [f64; 4] = [0.42, 0.32, 0.24, 0.18];
    // Top edge and height.
    const ROWS: [(f64, f64); 5] =
        [(0.04, 0.44), (0.04, 0.30), (0.20, 0.30), (0.35, 0.30), (0.50, 0.30)];
    let is_free = |r: &RectOp| {
        taken.iter().all(|t| {
            r.x >= t.x + t.w + GAP
                || t.x >= r.x + r.w + GAP
                || r.y >= t.y + t.h + GAP
                || t.y >= r.y + r.h + GAP
        })
    };
    let hidden = |r: &RectOp| {
        let (x0, y0, x1, y1) = (r.x - 1.5, r.y - 1.5, r.x + r.w + 1.5, r.y + r.h + 1.5);
        artwork.iter().filter(|a| a[0] < x1 && a[2] > x0 && a[1] < y1 && a[3] > y0).count()
    };
    let mut best: Option<(usize, f64, [f64; 4])> = None;
    for (ny, nh) in ROWS {
        for nw in WIDTHS {
            let steps = ((0.92 - nw) / 0.02_f64).round() as usize;
            for i in 0..=steps {
                let candidate = [0.04 + 0.02 * i as f64, ny, nw, nh];
                let rect = inset_rect(full, candidate);
                if !is_free(&rect) {
                    continue;
                }
                let distance = (rect.x + 0.5 * rect.w - near_x).abs() / full.w;
                let cost =
                    distance + 0.6 * (0.42 - nw) + 0.5 * (0.44 - nh) + 0.1 * (ny - 0.04);
                let hides = hidden(&rect);
                if best.is_none_or(|(n, c, _)| hides < n || (hides == n && cost < c)) {
                    best = Some((hides, cost, candidate));
                }
            }
        }
    }
    best.map_or(FALLBACK, |(_, _, candidate)| candidate)
}

fn build_draw_list(spec: &SpectrumExportSpec) -> Result<SpectrumDrawList, RenderError> {
    validate_spec(spec)?;

    let w = spec.width_pt;
    let h = spec.height_pt;
    let margin_left = 18.0;
    let margin_right = 18.0;
    let margin_top = 24.0;
    let margin_bottom = 30.0;
    let full = PlotFrame {
        left: margin_left,
        top: margin_top,
        w: w - margin_left - margin_right,
        h: h - margin_top - margin_bottom,
        ppm_min: spec.ppm_min,
        ppm_max: spec.ppm_max,
        baseline_frac: 0.83,
        headroom_frac: 0.16,
        is_inset: false,
    };

    // 1. Canvas background rect first.
    let mut frames = DrawGroup::new("nmr-frames");
    if !spec.transparent_bg {
        frames = frames.with_rect(RectOp {
            x: 0.0,
            y: 0.0,
            w,
            h,
            fill_rgba: Some(0xFFFF_FFFF),
            stroke_rgba: None,
            stroke_width_pt: 0.0,
        });
    }

    // 2. Header title + acquisition subtitle.
    let mut header_labels = Vec::new();
    if !spec.title.trim().is_empty() {
        header_labels.push(LabelOp {
            x: margin_left,
            y: 13.0,
            text: spec.title.clone(),
            size_pt: 9.0,
            bold: true,
            align: TextAlign::Left,
            color_rgba: COLOR_AXIS,
        });
    }
    let meta_sub = match spec.solvent.as_deref().filter(|s| !s.trim().is_empty()) {
        Some(solv) => format!(
            "{} NMR ({:.0} MHz, {solv})",
            spec.nucleus, spec.spectrometer_mhz
        ),
        None => format!("{} NMR ({:.0} MHz)", spec.nucleus, spec.spectrometer_mhz),
    };
    header_labels.push(LabelOp {
        x: w - margin_right,
        y: 13.0,
        text: meta_sub,
        size_pt: 7.5,
        bold: false,
        align: TextAlign::Right,
        color_rgba: COLOR_MUTED,
    });

    // 3. Main plot: axes -> ghost ticks -> overlays -> trace -> integrals -> peaks -> labels.
    let mut main = build_main_plot(spec, &full, margin_bottom);
    let artwork = artwork_boxes(&main);
    main.ops.axes_labels.push(LabelOp {
        x: margin_left + 0.5 * full.w,
        y: h - 5.5,
        text: "Chemical Shift (ppm)".to_owned(),
        size_pt: 8.0,
        bold: false,
        align: TextAlign::Center,
        color_rgba: COLOR_AXIS,
    });
    let mut groups = vec![
        frames,
        DrawGroup::new("nmr-header").with(Vec::new(), header_labels),
        DrawGroup::new("nmr-axes").with(main.ops.axes_lines, main.ops.axes_labels),
        DrawGroup::new("nmr-impurities").with(main.impurities.0, main.impurities.1),
        DrawGroup::new("nmr-overlays").with(main.overlay_lines, Vec::new()),
        DrawGroup::new("nmr-trace").with(main.ops.trace_lines, Vec::new()),
        DrawGroup::new("nmr-integrals").with(main.ops.integral_lines, main.ops.integral_labels),
        DrawGroup::new("nmr-peaks").with(main.ops.peak_lines, main.ops.peak_labels),
        main.lane_ops,
    ];
    let mut taken = Vec::new();
    if let Some(legend) = main.legend {
        taken.push(legend.frame.clone());
        groups.push(
            DrawGroup::new("nmr-legend")
                .with_rect(legend.frame)
                .with(legend.swatches, legend.labels),
        );
    }

    // 4. Zoom insets last. Callouts of the extra insets go below every inset box, so that no
    //    connector crosses the content of another inset.
    let place = |inset: &SpectrumInsetSpec, taken: &[RectOp]| {
        let near_x = inset_source_span(&full, inset)
            .map_or(full.left + 0.5 * full.w, |(l, r)| 0.5 * (l + r));
        inset_rect(&full, free_inset_box(&full, taken, &artwork, near_x))
    };
    taken.extend(
        spec.extra_insets
            .iter()
            .filter_map(|i| Some(inset_rect(&full, i.box_norm?))),
    );
    let primary_rect = spec.zoom_inset.as_ref().map(|i| match i.box_norm {
        Some(bn) => inset_rect(&full, bn),
        None if spec.stack_mode == SpectrumStackExportMode::Single => {
            inset_rect(&full, [0.04, 0.04, 0.42, 0.44])
        }
        None => place(i, &taken),
    });
    taken.extend(primary_rect.clone());
    let mut callouts = DrawGroup::new("nmr-inset-callouts");
    let mut extra_groups = Vec::new();
    for (idx, inset) in spec.extra_insets.iter().enumerate() {
        let rect = match inset.box_norm {
            Some(bn) => inset_rect(&full, bn),
            None => {
                let rect = place(inset, &taken);
                taken.push(rect.clone());
                rect
            }
        };
        callouts = callouts.with(
            callout_bracket(&full, inset, &rect, main.primary_base_y),
            Vec::new(),
        );
        let group = DrawGroup::new(format!("nmr-inset-{}", idx + 2));
        extra_groups.push(inset_group(group, spec, inset, rect));
    }
    groups.push(callouts);
    if let (Some(inset), Some(rect)) = (&spec.zoom_inset, primary_rect) {
        // Connectors are omitted if the inset window is disjoint from `[ppm_min, ppm_max]`.
        let mut connectors = Vec::new();
        if let Some((zx_l, zx_r)) = inset_source_span(&full, inset) {
            let box_y = rect.y + rect.h;
            connectors.push(dashed_connector((zx_l, main.primary_base_y), (rect.x, box_y)));
            connectors.push(dashed_connector(
                (zx_r, main.primary_base_y),
                (rect.x + rect.w, box_y),
            ));
        }
        let group = DrawGroup::new("nmr-inset").with(connectors, Vec::new());
        groups.push(inset_group(group, spec, inset, rect));
    }
    groups.extend(extra_groups);

    Ok(SpectrumDrawList {
        width: w,
        height: h,
        groups,
    })
}

fn write_svg_rect(svg: &mut String, r: &RectOp) {
    let fill = r.fill_rgba.map_or_else(|| "none".to_owned(), rgba_hex);
    let stroke = r.stroke_rgba.map_or_else(|| "none".to_owned(), rgba_hex);
    let _ = writeln!(
        svg,
        "    <rect x=\"{:.2}\" y=\"{:.2}\" width=\"{:.2}\" height=\"{:.2}\" fill=\"{fill}\" stroke=\"{stroke}\" stroke-width=\"{:.2}\"{}{}/>",
        r.x,
        r.y,
        r.w,
        r.h,
        r.stroke_width_pt,
        opacity_attr("fill-opacity", r.fill_rgba),
        opacity_attr("stroke-opacity", r.stroke_rgba)
    );
}

fn write_svg_polyline(svg: &mut String, p: &PolylineOp) {
    if p.points.len() < 2 {
        return;
    }
    let mut d = String::with_capacity(p.points.len() * 14);
    for (i, &(x, y)) in p.points.iter().enumerate() {
        let cmd = if i == 0 { 'M' } else { 'L' };
        let _ = write!(d, "{cmd}{x:.2} {y:.2}");
    }
    let color = rgba_hex(p.stroke_rgba);
    let dash = if p.dashed {
        " stroke-dasharray=\"2.5,2.0\""
    } else {
        ""
    };
    let _ = writeln!(
        svg,
        "    <path d=\"{d}\" fill=\"none\" stroke=\"{color}\" stroke-width=\"{:.2}\" stroke-linecap=\"round\" stroke-linejoin=\"round\"{dash}{}/>",
        p.stroke_width_pt,
        opacity_attr("stroke-opacity", Some(p.stroke_rgba))
    );
}

fn write_svg_label(svg: &mut String, lbl: &LabelOp) {
    let anchor = match lbl.align {
        TextAlign::Left => "start",
        TextAlign::Center => "middle",
        TextAlign::Right => "end",
    };
    let weight = if lbl.bold { "bold" } else { "normal" };
    let color = rgba_hex(lbl.color_rgba);
    let text = escape_xml(&lbl.text);
    let _ = writeln!(
        svg,
        "    <text x=\"{:.2}\" y=\"{:.2}\" font-family=\"Arimo, 'Liberation Sans', sans-serif, 'STIX Two Math'\" font-size=\"{:.2}\" font-weight=\"{weight}\" text-anchor=\"{anchor}\" fill=\"{color}\"{}>{text}</text>",
        lbl.x,
        lbl.y,
        lbl.size_pt,
        opacity_attr("fill-opacity", Some(lbl.color_rgba))
    );
}

/// ` name="0.50"` for translucent colors; empty for opaque or absent ones.
fn opacity_attr(name: &str, rgba: Option<u32>) -> String {
    match rgba.map(|c| c & 0xFF) {
        None | Some(0xFF) => String::new(),
        Some(alpha) => format!(" {name}=\"{:.3}\"", f64::from(alpha) / 255.0),
    }
}

/// Renders a publication-grade 1D NMR spectrum figure as a standalone SVG string.
pub fn render_spectrum_svg(spec: &SpectrumExportSpec) -> Result<String, RenderError> {
    let dl = build_draw_list(spec)?;
    let mut svg = String::with_capacity(8192);
    let _ = writeln!(
        svg,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{:.2}pt\" height=\"{:.2}pt\" viewBox=\"0 0 {:.2} {:.2}\">",
        dl.width, dl.height, dl.width, dl.height
    );
    for group in dl.groups.iter().filter(|g| !g.ops.is_empty()) {
        let _ = writeln!(svg, "  <g id=\"{}\">", group.id);
        for op in &group.ops {
            match op {
                DrawOp::Rect(r) => write_svg_rect(&mut svg, r),
                DrawOp::Line(p) => write_svg_polyline(&mut svg, p),
                DrawOp::Label(l) => write_svg_label(&mut svg, l),
            }
        }
        svg.push_str("  </g>\n");
    }
    svg.push_str("</svg>\n");
    Ok(svg)
}

fn draw_pdf_rect(surface: &mut Surface<'_>, r: &RectOp) {
    let mut pb = PathBuilder::new();
    pb.move_to(r.x as f32, r.y as f32);
    pb.line_to((r.x + r.w) as f32, r.y as f32);
    pb.line_to((r.x + r.w) as f32, (r.y + r.h) as f32);
    pb.line_to(r.x as f32, (r.y + r.h) as f32);
    pb.close();
    let Some(path) = pb.finish() else {
        return;
    };
    if let Some(fill_rgba) = r.fill_rgba {
        let (color, opacity) = rgba_to_krilla(fill_rgba);
        surface.set_stroke(None);
        surface.set_fill(Some(Fill {
            paint: color.into(),
            opacity,
            rule: FillRule::NonZero,
        }));
        surface.draw_path(&path);
    }
    if let Some(stroke_rgba) = r.stroke_rgba
        && r.stroke_width_pt > 0.0
    {
        let (color, opacity) = rgba_to_krilla(stroke_rgba);
        surface.set_fill(None);
        surface.set_stroke(Some(Stroke {
            paint: color.into(),
            width: r.stroke_width_pt as f32,
            miter_limit: 4.0,
            line_cap: KrillaLineCap::Butt,
            line_join: LineJoin::Miter,
            opacity,
            dash: None,
        }));
        surface.draw_path(&path);
    }
}

fn draw_pdf_polyline(surface: &mut Surface<'_>, p: &PolylineOp) {
    if p.points.len() < 2 {
        return;
    }
    let mut pb = PathBuilder::new();
    pb.move_to(p.points[0].0 as f32, p.points[0].1 as f32);
    for &(x, y) in &p.points[1..] {
        pb.line_to(x as f32, y as f32);
    }
    let Some(path) = pb.finish() else {
        return;
    };
    let (color, opacity) = rgba_to_krilla(p.stroke_rgba);
    let dash = p.dashed.then(|| StrokeDash {
        array: vec![2.5, 2.0],
        offset: 0.0,
    });
    surface.set_fill(None);
    surface.set_stroke(Some(Stroke {
        paint: color.into(),
        width: p.stroke_width_pt as f32,
        miter_limit: 4.0,
        line_cap: KrillaLineCap::Round,
        line_join: LineJoin::Round,
        opacity,
        dash,
    }));
    surface.draw_path(&path);
}

fn draw_pdf_label(surface: &mut Surface<'_>, shaper: &mut TextShaper, lbl: &LabelOp) {
    if lbl.text.trim().is_empty() {
        return;
    }
    let mut style = RichTextStyle::arimo(lbl.size_pt);
    style.align = lbl.align;
    style.force_bold = lbl.bold;
    style.color_rgba = lbl.color_rgba;
    let mut shaped = shaper.shape(&RichText::plain(&lbl.text), &style);
    shaped.translate(Vec2::new(lbl.x, lbl.y));
    draw_outlines(surface, &shaped.outlines);
}

/// Renders a publication-grade 1D NMR spectrum figure as a strict **PDF 1.4** (`%PDF-1.4`)
/// vector document via `krilla` and `chem-layout`'s bundled-font `parley` + `swash` shaper.
pub fn render_spectrum_pdf(spec: &SpectrumExportSpec) -> Result<Vec<u8>, RenderError> {
    let dl = build_draw_list(spec)?;

    let config = ConfigurationBuilder::new()
        .with_version(PdfVersion::Pdf14)
        .finish()
        .map_err(|e| RenderError::Pdf(format!("krilla configuration error: {e:?}")))?;
    let settings = SerializeSettings {
        configuration: config,
        xmp_metadata: true,
        compress_content_streams: true,
        ..SerializeSettings::default()
    };

    let mut document = Document::new_with(settings);
    let metadata = Metadata::new()
        .creator("BondSmith".to_owned())
        .producer("BondSmith chem-render 1D NMR (krilla PDF 1.4)".to_owned())
        .title(spec.title.clone());
    document.set_metadata(metadata);

    let page_size = Size::from_wh(dl.width as f32, dl.height as f32).ok_or_else(|| {
        RenderError::Pdf(format!(
            "invalid spectrum page size {}x{}",
            dl.width, dl.height
        ))
    })?;
    let mut page = document.start_page_with(PageSettings::new(page_size));
    let mut surface = page.surface();

    with_spectrum_shaper(|shaper| {
        for op in dl.groups.iter().flat_map(|g| &g.ops) {
            match op {
                DrawOp::Rect(r) => draw_pdf_rect(&mut surface, r),
                DrawOp::Line(p) => draw_pdf_polyline(&mut surface, p),
                DrawOp::Label(l) => draw_pdf_label(&mut surface, shaper, l),
            }
        }
    });

    surface.finish();
    page.finish();

    let pdf_bytes = document
        .finish()
        .map_err(|e| RenderError::Pdf(format!("krilla finish failed: {e:?}")))?;
    if !pdf_bytes.starts_with(b"%PDF-1.4") {
        return Err(RenderError::Pdf(
            "spectrum PDF output did not start with `%PDF-1.4`".to_owned(),
        ));
    }
    Ok(pdf_bytes)
}

// -------------------------------------------------------------------------------------------------
// Stamped Assigned Chemical Structure Plates (shared with `spectrum2d`)
// -------------------------------------------------------------------------------------------------

pub(crate) struct CompiledPlateStamp {
    pub display: DisplayScene,
    pub rect_x: f64,
    pub rect_y: f64,
    pub scale: f64,
    pub code_label: Option<(f64, f64, String)>,
}

pub(crate) fn compile_plate_stamp(
    stamp: &SpectrumPlateStamp,
    box_rect: (f64, f64, f64, f64),
    fonts: &mut FontRegistry,
) -> Result<Option<CompiledPlateStamp>, RenderError> {
    if stamp.scene.atoms.is_empty() && stamp.scene.shapes.is_empty() && stamp.scene.text_boxes.is_empty()
    {
        return Ok(None);
    }
    let has_colors = stamp.scene.atoms.iter().any(|a| a.color.is_some() || a.badge.is_some())
        || stamp.scene.bonds.iter().any(|b| b.color.is_some())
        || !stamp.scene.ring_fills.is_empty();
    let opts = LayoutOptions {
        monochrome: !has_colors,
        padding_pt: 2.0,
        show_cip_labels: stamp.show_cip_labels,
        show_atom_numbers: stamp.show_atom_numbers,
    };
    let display = compile_scene(&stamp.scene, &stamp.style, fonts, opts)?;
    let (bx, by, bw, bh) = box_rect;
    let code = stamp
        .compound_code
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(str::to_owned);
    let code_h = if code.is_some() { 11.0 } else { 0.0 };
    let avail_w = (bw - 6.0).max(16.0);
    let avail_h = (bh - code_h - 6.0).max(16.0);
    let sw = f64::from(display.bounds.width()).max(1.0);
    let sh = f64::from(display.bounds.height()).max(1.0);
    let scale = (avail_w / sw).min(avail_h / sh).min(1.0);
    let drawn_w = sw * scale;
    let drawn_h = sh * scale;
    let rect_x = bx + 0.5 * (bw - drawn_w);
    let rect_y = by + 0.5 * (bh - code_h - drawn_h).max(2.0);
    let code_label = code.map(|c| (bx + 0.5 * bw, rect_y + drawn_h + 8.5, c));
    Ok(Some(CompiledPlateStamp {
        display,
        rect_x,
        rect_y,
        scale,
        code_label,
    }))
}

pub(crate) fn write_svg_plate_stamp(svg: &mut String, group_id: &str, cs: &CompiledPlateStamp) {
    let s = cs.scale;
    let ox = cs.rect_x - f64::from(cs.display.bounds.min_x) * s;
    let oy = cs.rect_y - f64::from(cs.display.bounds.min_y) * s;
    let _ = writeln!(svg, "  <g id=\"{group_id}\">");
    let map = |p: [f32; 2]| -> (f64, f64) { (ox + f64::from(p[0]) * s, oy + f64::from(p[1]) * s) };

    let write_poly = |svg: &mut String, poly: &DisplayPolygon| {
        if poly.points.len() < 3 {
            return;
        }
        let mut d = String::new();
        for (i, &pt) in poly.points.iter().enumerate() {
            let (x, y) = map(pt);
            let cmd = if i == 0 { 'M' } else { 'L' };
            let _ = write!(d, "{cmd}{x:.2} {y:.2}");
        }
        d.push('Z');
        let fill = rgba_hex(poly.color_rgba);
        let _ = writeln!(
            svg,
            "    <path d=\"{d}\" fill=\"{fill}\" stroke=\"none\"{}/>",
            opacity_attr("fill-opacity", Some(poly.color_rgba))
        );
    };
    let write_line = |svg: &mut String, l: &DisplayLine| {
        let (x1, y1) = map([l.x1, l.y1]);
        let (x2, y2) = map([l.x2, l.y2]);
        let color = rgba_hex(l.color_rgba);
        let dash = if l.dashed {
            " stroke-dasharray=\"2.4,1.8\""
        } else {
            ""
        };
        let cap = match l.cap {
            LineCap::Round => "round",
            LineCap::Butt => "butt",
            LineCap::Square => "square",
        };
        let _ = writeln!(
            svg,
            "    <path d=\"M{x1:.2} {y1:.2}L{x2:.2} {y2:.2}\" fill=\"none\" stroke=\"{color}\" stroke-width=\"{:.2}\" stroke-linecap=\"{cap}\"{dash}{}/>",
            f64::from(l.width_pt) * s,
            opacity_attr("stroke-opacity", Some(l.color_rgba))
        );
    };
    let write_vpath = |svg: &mut String, vp: &DisplayVectorPath| {
        let mut d = String::new();
        for &verb in &vp.verbs {
            match verb {
                PathVerb::MoveTo(p) => {
                    let (x, y) = map(p);
                    let _ = write!(d, "M{x:.2} {y:.2}");
                }
                PathVerb::LineTo(p) => {
                    let (x, y) = map(p);
                    let _ = write!(d, "L{x:.2} {y:.2}");
                }
                PathVerb::QuadTo(c, p) => {
                    let (cx, cy) = map(c);
                    let (x, y) = map(p);
                    let _ = write!(d, "Q{cx:.2} {cy:.2} {x:.2} {y:.2}");
                }
                PathVerb::CurveTo(c1, c2, p) => {
                    let (c1x, c1y) = map(c1);
                    let (c2x, c2y) = map(c2);
                    let (x, y) = map(p);
                    let _ = write!(d, "C{c1x:.2} {c1y:.2} {c2x:.2} {c2y:.2} {x:.2} {y:.2}");
                }
                PathVerb::Close => d.push('Z'),
            }
        }
        if d.is_empty() {
            return;
        }
        let fill = vp.fill_rgba.map_or_else(|| "none".to_owned(), rgba_hex);
        let stroke = vp.stroke_rgba.map_or_else(|| "none".to_owned(), rgba_hex);
        let dash = if vp.dashed {
            " stroke-dasharray=\"2.4,1.8\""
        } else {
            ""
        };
        let _ = writeln!(
            svg,
            "    <path d=\"{d}\" fill=\"{fill}\" stroke=\"{stroke}\" stroke-width=\"{:.2}\"{dash}{}{}/>",
            f64::from(vp.stroke_width_pt) * s,
            opacity_attr("fill-opacity", vp.fill_rgba),
            opacity_attr("stroke-opacity", vp.stroke_rgba),
        );
    };

    for poly in &cs.display.backdrop_polygons {
        write_poly(svg, poly);
    }
    for l in &cs.display.backdrop_lines {
        write_line(svg, l);
    }
    for vp in cs
        .display
        .vector_paths
        .iter()
        .filter(|v| v.layer == VectorPathLayer::Backdrop)
    {
        write_vpath(svg, vp);
    }
    for l in &cs.display.lines {
        write_line(svg, l);
    }
    for vp in cs
        .display
        .vector_paths
        .iter()
        .filter(|v| v.layer == VectorPathLayer::Front)
    {
        write_vpath(svg, vp);
    }
    for poly in &cs.display.polygons {
        write_poly(svg, poly);
    }
    for glyph in &cs.display.glyph_outlines {
        let mut d = String::new();
        for &verb in &glyph.verbs {
            match verb {
                PathVerb::MoveTo(p) => {
                    let (x, y) = map(p);
                    let _ = write!(d, "M{x:.2} {y:.2}");
                }
                PathVerb::LineTo(p) => {
                    let (x, y) = map(p);
                    let _ = write!(d, "L{x:.2} {y:.2}");
                }
                PathVerb::QuadTo(c, p) => {
                    let (cx, cy) = map(c);
                    let (x, y) = map(p);
                    let _ = write!(d, "Q{cx:.2} {cy:.2} {x:.2} {y:.2}");
                }
                PathVerb::CurveTo(c1, c2, p) => {
                    let (c1x, c1y) = map(c1);
                    let (c2x, c2y) = map(c2);
                    let (x, y) = map(p);
                    let _ = write!(d, "C{c1x:.2} {c1y:.2} {c2x:.2} {c2y:.2} {x:.2} {y:.2}");
                }
                PathVerb::Close => d.push('Z'),
            }
        }
        if !d.is_empty() {
            let fill = rgba_hex(glyph.color_rgba);
            let _ = writeln!(
                svg,
                "    <path d=\"{d}\" fill=\"{fill}\" stroke=\"none\"{}/>",
                opacity_attr("fill-opacity", Some(glyph.color_rgba))
            );
        }
    }
    if let Some((cx, cy, ref code)) = cs.code_label {
        write_svg_label(
            svg,
            &LabelOp {
                x: cx,
                y: cy,
                text: code.clone(),
                size_pt: 7.5,
                bold: true,
                align: TextAlign::Center,
                color_rgba: COLOR_AXIS,
            },
        );
    }
    svg.push_str("  </g>\n");
}

pub(crate) fn draw_pdf_plate_stamp(
    surface: &mut Surface<'_>,
    cs: &CompiledPlateStamp,
    shaper: &mut TextShaper,
) {
    let s = cs.scale as f32;
    surface.push_transform(&Transform::from_row(
        s,
        0.0,
        0.0,
        s,
        cs.rect_x as f32 - cs.display.bounds.min_x * s,
        cs.rect_y as f32 - cs.display.bounds.min_y * s,
    ));
    let draw_poly = |surface: &mut Surface<'_>, poly: &DisplayPolygon| {
        if poly.points.len() < 3 {
            return;
        }
        let mut pb = PathBuilder::new();
        pb.move_to(poly.points[0][0], poly.points[0][1]);
        for p in &poly.points[1..] {
            pb.line_to(p[0], p[1]);
        }
        pb.close();
        crate::spectrum2d::fill_builder(surface, pb, poly.color_rgba);
    };
    let draw_line = |surface: &mut Surface<'_>, l: &DisplayLine| {
        if !(l.width_pt > 0.0 && [l.x1, l.y1, l.x2, l.y2].iter().all(|v| v.is_finite())) {
            return;
        }
        let mut pb = PathBuilder::new();
        pb.move_to(l.x1, l.y1);
        pb.line_to(l.x2, l.y2);
        let cap = match l.cap {
            LineCap::Round => KrillaLineCap::Round,
            LineCap::Butt => KrillaLineCap::Butt,
            LineCap::Square => KrillaLineCap::Square,
        };
        crate::spectrum2d::stroke_builder(
            surface,
            pb,
            l.color_rgba,
            l.width_pt,
            cap,
            l.dashed.then_some([2.4, 1.8]),
        );
    };
    let draw_vpath = |surface: &mut Surface<'_>, vp: &DisplayVectorPath| {
        let build = || {
            let mut pb = PathBuilder::new();
            for &verb in &vp.verbs {
                match verb {
                    PathVerb::MoveTo(p) => pb.move_to(p[0], p[1]),
                    PathVerb::LineTo(p) => pb.line_to(p[0], p[1]),
                    PathVerb::QuadTo(c, p) => pb.quad_to(c[0], c[1], p[0], p[1]),
                    PathVerb::CurveTo(c1, c2, p) => pb.cubic_to(c1[0], c1[1], c2[0], c2[1], p[0], p[1]),
                    PathVerb::Close => pb.close(),
                }
            }
            pb
        };
        if let Some(fill) = vp.fill_rgba {
            crate::spectrum2d::fill_builder(surface, build(), fill);
        }
        if let Some(stroke) = vp.stroke_rgba.filter(|_| vp.stroke_width_pt > 0.0) {
            let cap = match vp.stroke_cap {
                LineCap::Round => KrillaLineCap::Round,
                LineCap::Butt => KrillaLineCap::Butt,
                LineCap::Square => KrillaLineCap::Square,
            };
            crate::spectrum2d::stroke_builder(
                surface,
                build(),
                stroke,
                vp.stroke_width_pt,
                cap,
                vp.dashed.then_some([2.4, 1.8]),
            );
        }
    };

    for poly in &cs.display.backdrop_polygons {
        draw_poly(surface, poly);
    }
    for l in &cs.display.backdrop_lines {
        draw_line(surface, l);
    }
    for vp in cs
        .display
        .vector_paths
        .iter()
        .filter(|v| v.layer == VectorPathLayer::Backdrop)
    {
        draw_vpath(surface, vp);
    }
    for l in &cs.display.lines {
        draw_line(surface, l);
    }
    for vp in cs
        .display
        .vector_paths
        .iter()
        .filter(|v| v.layer == VectorPathLayer::Front)
    {
        draw_vpath(surface, vp);
    }
    for poly in &cs.display.polygons {
        draw_poly(surface, poly);
    }
    draw_outlines(surface, &cs.display.glyph_outlines);
    surface.pop();

    if let Some((cx, cy, ref code)) = cs.code_label {
        draw_pdf_label(
            surface,
            shaper,
            &LabelOp {
                x: cx,
                y: cy,
                text: code.clone(),
                size_pt: 7.5,
                bold: true,
                align: TextAlign::Center,
                color_rgba: COLOR_AXIS,
            },
        );
    }
}

fn select_1d_stamp_rect(dl: &SpectrumDrawList, spec: &SpectrumExportSpec, bn: Option<[f64; 4]>) -> (f64, f64, f64, f64) {
    let full = PlotFrame {
        left: 18.0,
        top: 24.0,
        w: (spec.width_pt - 36.0).max(40.0),
        h: (spec.height_pt - 54.0).max(40.0),
        ppm_min: spec.ppm_min,
        ppm_max: spec.ppm_max,
        baseline_frac: 0.83,
        headroom_frac: 0.16,
        is_inset: false,
    };
    if let Some(b) = bn {
        let r = inset_rect(&full, b);
        return (r.x, r.y, r.w, r.h);
    }
    // Collect existing inset and legend rectangles so the stamped structure never overlaps them.
    let taken: Vec<RectOp> = dl
        .groups
        .iter()
        .filter(|g| g.id != "nmr-frames")
        .flat_map(|g| {
            g.ops.iter().filter_map(|op| match op {
                DrawOp::Rect(r) => Some(r.clone()),
                _ => None,
            })
        })
        .collect();
    let cand = free_inset_box(&full, &taken, &[], full.left + 0.82 * full.w);
    let r = inset_rect(&full, [cand[0], cand[1], cand[2].min(0.32), cand[3].min(0.38)]);
    (r.x, r.y, r.w, r.h)
}

/// Renders a WYSIWYG 1D NMR spectrum plate SVG with an optional stamped assigned chemical structure.
pub fn render_spectrum_plate_svg(
    spec: &SpectrumExportSpec,
    stamp: Option<&SpectrumPlateStamp>,
    fonts: &mut FontRegistry,
) -> Result<String, RenderError> {
    let dl = build_draw_list(spec)?;
    let compiled_stamp = match stamp {
        Some(st) => {
            let rect = select_1d_stamp_rect(&dl, spec, st.box_norm);
            compile_plate_stamp(st, rect, fonts)?
        }
        None => None,
    };
    let mut svg = render_spectrum_svg(spec)?;
    if let Some(ref cs) = compiled_stamp
        && let Some(close_pos) = svg.rfind("</svg>")
    {
        let mut stamp_xml = String::new();
        write_svg_plate_stamp(&mut stamp_xml, "nmr-structure-stamp", cs);
        svg.insert_str(close_pos, &stamp_xml);
    }
    Ok(svg)
}

/// Renders a WYSIWYG 1D NMR spectrum plate as strict **PDF 1.4** (`%PDF-1.4`) with an optional
/// stamped assigned chemical structure.
pub fn render_spectrum_plate_pdf(
    spec: &SpectrumExportSpec,
    stamp: Option<&SpectrumPlateStamp>,
    fonts: &mut FontRegistry,
) -> Result<Vec<u8>, RenderError> {
    let dl = build_draw_list(spec)?;
    let compiled_stamp = match stamp {
        Some(st) => {
            let rect = select_1d_stamp_rect(&dl, spec, st.box_norm);
            compile_plate_stamp(st, rect, fonts)?
        }
        None => None,
    };

    let mut document = crate::spectrum2d::new_pdf_1_4(
        Metadata::new()
            .creator("BondSmith".to_owned())
            .producer("BondSmith chem-render 1D NMR Plate (krilla PDF 1.4)".to_owned())
            .title(spec.title.clone()),
    )?;
    let page_size = Size::from_wh(dl.width as f32, dl.height as f32).ok_or_else(|| {
        RenderError::Pdf(format!(
            "invalid spectrum page size {}x{}",
            dl.width, dl.height
        ))
    })?;
    let mut page = document.start_page_with(PageSettings::new(page_size));
    let mut surface = page.surface();

    with_spectrum_shaper(|shaper| {
        for op in dl.groups.iter().flat_map(|g| &g.ops) {
            match op {
                DrawOp::Rect(r) => draw_pdf_rect(&mut surface, r),
                DrawOp::Line(p) => draw_pdf_polyline(&mut surface, p),
                DrawOp::Label(l) => draw_pdf_label(&mut surface, shaper, l),
            }
        }
        if let Some(ref cs) = compiled_stamp {
            draw_pdf_plate_stamp(&mut surface, cs, shaper);
        }
    });

    surface.finish();
    page.finish();
    crate::spectrum2d::finish_pdf_1_4(document)
}

fn draw_outlines(surface: &mut Surface<'_>, outlines: &[chem_layout::GlyphOutline]) {
    for glyph in outlines {
        let mut pb = PathBuilder::new();
        for &verb in &glyph.verbs {
            match verb {
                PathVerb::MoveTo(p) => {
                    if p[0].is_finite() && p[1].is_finite() {
                        pb.move_to(p[0], p[1]);
                    }
                }
                PathVerb::LineTo(p) => {
                    if p[0].is_finite() && p[1].is_finite() {
                        pb.line_to(p[0], p[1]);
                    }
                }
                PathVerb::QuadTo(c, p) => {
                    if [c[0], c[1], p[0], p[1]].iter().all(|v| v.is_finite()) {
                        pb.quad_to(c[0], c[1], p[0], p[1]);
                    }
                }
                PathVerb::CurveTo(c1, c2, p) => {
                    if [c1[0], c1[1], c2[0], c2[1], p[0], p[1]]
                        .iter()
                        .all(|v| v.is_finite())
                    {
                        pb.cubic_to(c1[0], c1[1], c2[0], c2[1], p[0], p[1]);
                    }
                }
                PathVerb::Close => pb.close(),
            }
        }
        let Some(path) = pb.finish() else {
            continue;
        };
        let (color, opacity) = rgba_to_krilla(glyph.color_rgba);
        surface.set_stroke(None);
        surface.set_fill(Some(Fill {
            paint: color.into(),
            opacity,
            rule: FillRule::NonZero,
        }));
        surface.draw_path(&path);
    }
}

fn rgba_hex(rgba: u32) -> String {
    format!(
        "#{:02x}{:02x}{:02x}",
        (rgba >> 24) & 0xFF,
        (rgba >> 16) & 0xFF,
        (rgba >> 8) & 0xFF
    )
}

fn rgba_to_krilla(rgba: u32) -> (rgb::Color, NormalizedF32) {
    let r = ((rgba >> 24) & 0xFF) as u8;
    let g = ((rgba >> 16) & 0xFF) as u8;
    let b = ((rgba >> 8) & 0xFF) as u8;
    let a = (rgba & 0xFF) as f32 / 255.0;
    (
        rgb::Color::new(r, g, b),
        NormalizedF32::new(a.clamp(0.0, 1.0)).unwrap_or(NormalizedF32::ONE),
    )
}

fn escape_xml(input: &str) -> String {
    let mut out = String::with_capacity(input.len());
    for ch in input.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            c if matches!(
                c as u32,
                0x00..=0x08 | 0x0B | 0x0C | 0x0E..=0x1F | 0xFFFE | 0xFFFF
            ) => {}
            other => out.push(other),
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn synthetic_1h_spec(with_inset: bool) -> SpectrumExportSpec {
        let n = 4096usize;
        let ppm_max = 10.0;
        let ppm_min = 0.0;
        let mut ppm_axis = Vec::with_capacity(n);
        let mut intensity = Vec::with_capacity(n);
        let lorentz = |x: f64, x0: f64, gamma: f64, amp: f64| -> f64 {
            amp * (gamma * gamma) / ((x - x0).powi(2) + gamma * gamma)
        };
        for i in 0..n {
            let ppm = ppm_max - (ppm_max - ppm_min) * (i as f64) / ((n - 1) as f64);
            let y = lorentz(ppm, 7.26, 0.015, 0.95)
                + lorentz(ppm, 7.28, 0.012, 0.80)
                + lorentz(ppm, 3.72, 0.018, 0.65)
                + lorentz(ppm, 1.45, 0.020, 1.0);
            ppm_axis.push(ppm);
            intensity.push(y);
        }
        SpectrumExportSpec {
            title: "Compound 4a".to_owned(),
            nucleus: "1H".to_owned(),
            spectrometer_mhz: 500.13,
            solvent: Some("CDCl3".to_owned()),
            ppm_axis,
            intensity,
            ppm_min,
            ppm_max,
            peaks: vec![
                SpectrumPeakMark {
                    ppm: 7.26,
                    intensity: 0.95,
                    label: None,
                },
                SpectrumPeakMark {
                    ppm: 3.72,
                    intensity: 0.65,
                    label: Some("3.72 (s)".to_owned()),
                },
                SpectrumPeakMark {
                    ppm: 1.45,
                    intensity: 1.0,
                    label: None,
                },
            ],
            integrals: vec![
                SpectrumIntegralMark {
                    ppm_high: 7.45,
                    ppm_low: 7.10,
                    n_h: 4.00,
                    label: None,
                },
                SpectrumIntegralMark {
                    ppm_high: 1.65,
                    ppm_low: 1.25,
                    n_h: 9.00,
                    label: Some("9.00 H".to_owned()),
                },
            ],
            zoom_inset: with_inset.then(|| SpectrumInsetSpec {
                ppm_min: 7.05,
                ppm_max: 7.50,
                title: Some("Aromatic expansion".to_owned()),
                box_norm: None,
            }),
            width_pt: 480.0,
            height_pt: 220.0,
            transparent_bg: false,
            ..SpectrumExportSpec::default()
        }
    }

    #[test]
    fn spectrum_svg_and_pdf14_render_without_and_with_zoom_inset() {
        for with_inset in [false, true] {
            let spec = synthetic_1h_spec(with_inset);
            let svg = render_spectrum_svg(&spec).expect("render spectrum SVG");
            assert!(svg.starts_with("<svg "));
            assert!(svg.contains("width=\"480.00pt\" height=\"220.00pt\""));
            assert!(svg.contains("id=\"nmr-trace\""));
            assert!(svg.contains("id=\"nmr-axes\""));
            assert!(svg.contains("id=\"nmr-integrals\""));
            assert!(svg.contains("id=\"nmr-peaks\""));
            assert!(svg.contains("Chemical Shift (ppm)"));
            assert!(svg.contains("1H NMR (500 MHz, CDCl3)"));
            if with_inset {
                assert!(svg.contains("id=\"nmr-inset\""));
                assert!(svg.contains("Aromatic expansion"));
            } else {
                assert!(!svg.contains("id=\"nmr-inset\""));
            }

            let pdf = render_spectrum_pdf(&spec).expect("render spectrum PDF 1.4");
            assert!(
                pdf.starts_with(b"%PDF-1.4"),
                "spectrum PDF must start with %PDF-1.4"
            );
            assert!(pdf.len() > 1500, "spectrum PDF must contain vector artwork");
        }
    }

    #[test]
    fn spectrum_export_rejects_invalid_specs_cleanly() {
        let mut bad = synthetic_1h_spec(false);
        bad.ppm_min = 10.0;
        bad.ppm_max = 0.0;
        assert!(render_spectrum_svg(&bad).is_err());
        assert!(render_spectrum_pdf(&bad).is_err());

        let mut mismatch = synthetic_1h_spec(false);
        mismatch.intensity.pop();
        assert!(render_spectrum_svg(&mismatch).is_err());

        // Infinite ppm span (-1e308..1e308).
        let mut inf_span = synthetic_1h_spec(false);
        inf_span.ppm_min = -1e308;
        inf_span.ppm_max = 1e308;
        assert!(render_spectrum_svg(&inf_span).is_err());

        // Non-positive or non-finite spectrometer_mhz.
        for bad_mhz in [0.0, -500.0, f64::NAN, f64::INFINITY] {
            let mut s = synthetic_1h_spec(false);
            s.spectrometer_mhz = bad_mhz;
            assert!(render_spectrum_svg(&s).is_err());
        }

        // Non-finite inset box_norm or infinite inset ppm span.
        let mut bad_bn = synthetic_1h_spec(true);
        bad_bn.zoom_inset.as_mut().unwrap().box_norm = Some([f64::NAN, 0.1, 0.4, 0.4]);
        assert!(render_spectrum_svg(&bad_bn).is_err());

        let mut inf_inset = synthetic_1h_spec(true);
        inf_inset.zoom_inset.as_mut().unwrap().ppm_min = -1e308;
        inf_inset.zoom_inset.as_mut().unwrap().ppm_max = 1e308;
        assert!(render_spectrum_svg(&inf_inset).is_err());

        // Dimensions below minimum (120x80) rejected.
        let mut too_small = synthetic_1h_spec(false);
        too_small.width_pt = 60.0;
        too_small.height_pt = 40.0;
        assert!(render_spectrum_svg(&too_small).is_err());
    }

    #[test]
    fn p0_3_p1_1_p2_4_xml_sanitization_extreme_integrals_and_inset_paint_order() {
        // 1. XML 1.0 illegal control characters stripped; usvg parses cleanly.
        let mut ctrl = synthetic_1h_spec(true);
        ctrl.title = "Title\x00\x07\x0B\x1F\u{FFFE}\u{FFFF}OK".to_owned();
        ctrl.solvent = Some("CD\x01Cl3".to_owned());
        ctrl.peaks[0].label = Some("7.26\x02".to_owned());
        ctrl.zoom_inset.as_mut().unwrap().title = Some("Zoom\x08Box".to_owned());
        let svg_ctrl = render_spectrum_svg(&ctrl).expect("sanitized SVG");
        assert!(!svg_ctrl.contains('\x00'));
        assert!(!svg_ctrl.contains('\x07'));
        assert!(!svg_ctrl.contains('\u{FFFE}'));
        assert!(!svg_ctrl.contains('\u{FFFF}'));
        assert!(svg_ctrl.contains("TitleOK"));
        resvg::usvg::Tree::from_str(
            &svg_ctrl,
            &resvg::usvg::Options::default(),
            &resvg::usvg::Resolvers::default(),
        )
        .expect("usvg must parse sanitized spectrum SVG");

        // 2. Extreme 1e308 intensities + non-finite peak/integral fields produce finite SVG & PDF.
        let mut extreme = synthetic_1h_spec(true);
        for y in &mut extreme.intensity {
            *y *= 1e308;
        }
        extreme.peaks.push(SpectrumPeakMark {
            ppm: 5.0,
            intensity: f64::NAN,
            label: Some("nan-peak".to_owned()),
        });
        extreme.integrals.push(SpectrumIntegralMark {
            ppm_high: f64::INFINITY,
            ppm_low: 2.0,
            n_h: 3.0,
            label: None,
        });
        extreme.integrals.push(SpectrumIntegralMark {
            ppm_high: 4.0,
            ppm_low: 3.5,
            n_h: f64::NAN,
            label: None,
        });
        let svg_ext = render_spectrum_svg(&extreme).expect("extreme SVG");
        assert!(!svg_ext.contains("NaN") && !svg_ext.contains("inf"));
        assert!(!svg_ext.contains("nan-peak"));
        let pdf_ext = render_spectrum_pdf(&extreme).expect("extreme PDF");
        assert!(pdf_ext.starts_with(b"%PDF-1.4"));

        // 3. Zoom inset paint order: canvas bg -> main plot -> ENTIRE zoom inset LAST (connectors
        //    -> opaque white rect -> inset title/axes/trace/integrals/peaks inside `<g id="nmr-inset">`).
        let spec_inset = synthetic_1h_spec(true);
        let svg = render_spectrum_svg(&spec_inset).expect("inset SVG");
        let pos_bg = svg.find("id=\"nmr-frames\"").expect("bg");
        let pos_axes = svg.find("id=\"nmr-axes\"").expect("axes");
        let pos_trace = svg.find("id=\"nmr-trace\"").expect("trace");
        let pos_integ = svg.find("id=\"nmr-integrals\"").expect("integrals");
        let pos_peaks = svg.find("id=\"nmr-peaks\"").expect("peaks");
        let pos_inset = svg.find("id=\"nmr-inset\"").expect("inset");
        assert!(pos_bg < pos_axes);
        assert!(pos_axes < pos_trace);
        assert!(pos_trace < pos_integ);
        assert!(pos_integ < pos_peaks);
        assert!(pos_peaks < pos_inset, "nmr-inset must be painted LAST");

        let inset_slice = &svg[pos_inset..];
        let conn_pos = inset_slice
            .find("stroke-dasharray=\"2.5,2.0\"")
            .expect("inset connectors inside nmr-inset");
        let rect_pos = inset_slice
            .find("<rect ")
            .expect("opaque white inset rect inside nmr-inset");
        let title_pos = inset_slice
            .find("Aromatic expansion")
            .expect("inset title inside nmr-inset");
        assert!(
            conn_pos < rect_pos && rect_pos < title_pos,
            "inside nmr-inset: connectors -> opaque white rect -> inset content"
        );
        // Main plot `<g id="nmr-frames">` should contain ONLY the canvas background rect (1 rect).
        let frames_end = svg[pos_bg..].find("</g>").unwrap();
        assert_eq!(
            svg[pos_bg..pos_bg + frames_end].matches("<rect ").count(),
            1,
            "inset white rect must NOT be painted early inside nmr-frames"
        );

        // 4. Disjoint inset omits dashed connectors.
        let mut disjoint = synthetic_1h_spec(true);
        disjoint.zoom_inset.as_mut().unwrap().ppm_min = 12.0;
        disjoint.zoom_inset.as_mut().unwrap().ppm_max = 14.0;
        let svg_disj = render_spectrum_svg(&disjoint).expect("disjoint inset SVG");
        let disj_inset = &svg_disj[svg_disj.find("id=\"nmr-inset\"").unwrap()..];
        assert!(
            !disj_inset.contains("stroke-dasharray"),
            "disjoint inset must omit connectors"
        );

        // 5. Minimum valid dimensions (120x80) render cleanly without overflowing viewBox.
        let mut min_dim = synthetic_1h_spec(true);
        min_dim.width_pt = 120.0;
        min_dim.height_pt = 80.0;
        let svg_min = render_spectrum_svg(&min_dim).expect("min dim SVG");
        assert!(svg_min.contains("viewBox=\"0 0 120.00 80.00\""));
        let pdf_min = render_spectrum_pdf(&min_dim).expect("min dim PDF");
        assert!(pdf_min.starts_with(b"%PDF-1.4"));
    }

    #[test]
    fn p1_2_p2_5_spectrum_clean_font_stack_and_narrow_zoom_tick_precision() {
        assert_eq!(format_ppm_tick(7.0, 1.0), "7");
        assert_eq!(format_ppm_tick(7.5, 0.5), "7.5");
        assert_eq!(format_ppm_tick(7.25, 0.05), "7.25");
        assert_eq!(format_ppm_tick(7.265, 0.005), "7.265");
        assert_eq!(format_ppm_tick(7.2615, 0.0005), "7.2615");

        let mut narrow = synthetic_1h_spec(false);
        narrow.ppm_min = 7.250;
        narrow.ppm_max = 7.270;
        let svg = render_spectrum_svg(&narrow).expect("narrow zoom SVG");
        assert!(svg.contains("font-family=\"Arimo, 'Liberation Sans', sans-serif, 'STIX Two Math'\""));
        assert!(
            svg.contains(">7.252<") && svg.contains(">7.264<"),
            "narrow zoom (0.002 ppm step) must format ticks to 3 decimal places"
        );

        let mut ultra_narrow = synthetic_1h_spec(false);
        ultra_narrow.ppm_min = 7.2600;
        ultra_narrow.ppm_max = 7.2620;
        let svg4 = render_spectrum_svg(&ultra_narrow).expect("ultra-narrow zoom SVG");
        assert!(
            svg4.contains(">7.2602<") && svg4.contains(">7.2614<"),
            "ultra-narrow zoom (0.0002 ppm step) must format ticks to 4 decimal places"
        );
    }
}

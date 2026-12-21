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

use std::fmt::Write as _;

use chem_layout::{PathVerb, RichTextStyle, TextShaper, Vec2};
use chem_model::{RichText, TextAlign};
use krilla::color::rgb;
use krilla::configure::{ConfigurationBuilder, PdfVersion};
use krilla::geom::{PathBuilder, Size};
use krilla::metadata::Metadata;
use krilla::num::NormalizedF32;
use krilla::page::PageSettings;
use krilla::paint::{Fill, FillRule, LineCap as KrillaLineCap, LineJoin, Stroke, StrokeDash};
use krilla::surface::Surface;
use krilla::{Document, SerializeSettings};

use crate::RenderError;

const COLOR_AXIS: u32 = 0x1F29_37FF;
const COLOR_TRACE: u32 = 0x0F17_2AFF;
const COLOR_PEAK: u32 = 0xB91C_1CFF;
const COLOR_INTEGRAL: u32 = 0x0F76_6EFF;
const COLOR_MUTED: u32 = 0x4B55_63FF;
const COLOR_INSET_BG: u32 = 0xFFFF_FFFF;
const COLOR_INSET_BORDER: u32 = 0x3741_51FF;
const COLOR_CONNECTOR: u32 = 0x9CA3_AFFF;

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
    /// `[x, y, width, height]`. Defaults to `[0.04, 0.04, 0.42, 0.44]` when `None`.
    pub box_norm: Option<[f64; 4]>,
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
struct InsetDrawOps {
    connectors: Vec<PolylineOp>,
    frame: RectOp,
    title: Option<LabelOp>,
    plot: PlotOps,
}

struct SpectrumDrawList {
    width: f64,
    height: f64,
    background: Option<RectOp>,
    header_labels: Vec<LabelOp>,
    main_plot: PlotOps,
    inset: Option<InsetDrawOps>,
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
    if let Some(ref inset) = spec.zoom_inset {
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
/// in ppm (left -> right on the reversed NMR chemical shift axis).
fn collect_window_points(
    ppm_axis: &[f64],
    intensity: &[f64],
    ppm_min: f64,
    ppm_max: f64,
) -> Vec<(f64, f64)> {
    let mut pts: Vec<(f64, f64)> = ppm_axis
        .iter()
        .zip(intensity)
        .filter_map(|(&p, &y)| {
            if p.is_finite() && y.is_finite() && p >= ppm_min && p <= ppm_max {
                Some((p, y))
            } else {
                None
            }
        })
        .collect();
    // Sort descending in ppm so x increases monotonically left -> right.
    pts.sort_by(|a, b| b.0.total_cmp(&a.0));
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

#[allow(clippy::too_many_arguments)]
fn draw_trace_and_annotations(
    out: &mut PlotOps,
    window_pts: &[(f64, f64)],
    ppm_min: f64,
    ppm_max: f64,
    left: f64,
    top: f64,
    w: f64,
    h: f64,
    peaks: &[SpectrumPeakMark],
    integrals: &[SpectrumIntegralMark],
    is_inset: bool,
    bottom_pad_pt: f64,
) {
    let span = ppm_max - ppm_min;
    let x_of = |ppm: f64| -> f64 { left + ((ppm_max - ppm) / span) * w };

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

    let baseline_frac = if is_inset { 0.84 } else { 0.83 };
    let peak_headroom = if is_inset { 0.22 } else { 0.16 };
    let y_base = top + h * baseline_frac;
    let trace_h = h * (baseline_frac - peak_headroom).max(0.2);
    let y_lo = (top + 2.0).min(top + h);
    let y_hi = (top + h - 2.0).max(y_lo);
    let y_of = |val: f64| -> f64 {
        let scaled = (val / y_norm) * (trace_h / denom_norm);
        (y_base - scaled).clamp(y_lo, y_hi)
    };

    // 1. Spectrum trace polyline (decimated cleanly to ~2 pts/pt).
    let max_buckets = (w * 2.5).round().clamp(120.0, 2000.0) as usize;
    let trace_pts = decimate_trace(window_pts, max_buckets);
    if trace_pts.len() >= 2 {
        let mapped: Vec<(f64, f64)> = trace_pts
            .iter()
            .map(|&(p, y)| (x_of(p), y_of(y)))
            .collect();
        out.trace_lines.push(PolylineOp {
            points: mapped,
            stroke_rgba: COLOR_TRACE,
            stroke_width_pt: if is_inset { 0.55 } else { 0.65 },
            dashed: false,
        });
    }

    // 2. Integral step curves + normalized H labels.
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
        let x_left = x_of(hi.min(ppm_max));
        let x_right = x_of(lo.max(ppm_min));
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
                y_norm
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
                    curve.push((x_of(p), int_base_y - frac * int_step_h));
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

    // 3. Peak shift callouts with greedy horizontal spacing.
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
            (x_of(pk.ppm), y_of(pk.intensity), text)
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

    // 4. Reversed ppm bottom axis with major & minor ticks.
    let axis_y = top + h;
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
            let tx = x_of(ppm);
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

fn build_draw_list(spec: &SpectrumExportSpec) -> Result<SpectrumDrawList, RenderError> {
    validate_spec(spec)?;

    let w = spec.width_pt;
    let h = spec.height_pt;
    let margin_left = 18.0;
    let margin_right = 18.0;
    let margin_top = 24.0;
    let margin_bottom = 30.0;
    let plot_w = w - margin_left - margin_right;
    let plot_h = h - margin_top - margin_bottom;

    let background = (!spec.transparent_bg).then_some(RectOp {
        x: 0.0,
        y: 0.0,
        w,
        h,
        fill_rgba: Some(0xFFFF_FFFF),
        stroke_rgba: None,
        stroke_width_pt: 0.0,
    });

    // Header title + acquisition subtitle.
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

    // Main spectrum plot.
    let mut main_plot = PlotOps::default();
    let main_pts =
        collect_window_points(&spec.ppm_axis, &spec.intensity, spec.ppm_min, spec.ppm_max);
    draw_trace_and_annotations(
        &mut main_plot,
        &main_pts,
        spec.ppm_min,
        spec.ppm_max,
        margin_left,
        margin_top,
        plot_w,
        plot_h,
        &spec.peaks,
        &spec.integrals,
        false,
        margin_bottom,
    );

    // Bottom axis title.
    main_plot.axes_labels.push(LabelOp {
        x: margin_left + 0.5 * plot_w,
        y: h - 5.5,
        text: "Chemical Shift (ppm)".to_owned(),
        size_pt: 8.0,
        bold: false,
        align: TextAlign::Center,
        color_rgba: COLOR_AXIS,
    });

    // Optional zoomed region inset box (painted strictly last over main plot).
    let inset = spec.zoom_inset.as_ref().map(|inset_spec| {
        let [nx, ny, nw, nh] = inset_spec.box_norm.unwrap_or([0.04, 0.04, 0.42, 0.44]);
        let ix = margin_left + nx.clamp(0.0, 0.8) * plot_w;
        let iy = margin_top + ny.clamp(0.0, 0.8) * plot_h;
        let iw = (nw.clamp(0.15, 0.92) * plot_w).min(margin_left + plot_w - ix);
        let ih = (nh.clamp(0.15, 0.85) * plot_h).min(margin_top + plot_h - iy);

        // Omit connectors if the inset window is disjoint from `[ppm_min, ppm_max]`.
        let mut connectors = Vec::new();
        let overlaps_main =
            inset_spec.ppm_max >= spec.ppm_min && inset_spec.ppm_min <= spec.ppm_max;
        if overlaps_main {
            let main_x_of = |ppm: f64| {
                margin_left + ((spec.ppm_max - ppm) / (spec.ppm_max - spec.ppm_min)) * plot_w
            };
            let zx_l = main_x_of(inset_spec.ppm_max.clamp(spec.ppm_min, spec.ppm_max));
            let zx_r = main_x_of(inset_spec.ppm_min.clamp(spec.ppm_min, spec.ppm_max));
            let main_base_y = margin_top + plot_h * 0.83;
            connectors.push(PolylineOp {
                points: vec![(zx_l, main_base_y), (ix, iy + ih)],
                stroke_rgba: COLOR_CONNECTOR,
                stroke_width_pt: 0.5,
                dashed: true,
            });
            connectors.push(PolylineOp {
                points: vec![(zx_r, main_base_y), (ix + iw, iy + ih)],
                stroke_rgba: COLOR_CONNECTOR,
                stroke_width_pt: 0.5,
                dashed: true,
            });
        }

        let frame = RectOp {
            x: ix,
            y: iy,
            w: iw,
            h: ih,
            fill_rgba: Some(COLOR_INSET_BG),
            stroke_rgba: Some(COLOR_INSET_BORDER),
            stroke_width_pt: 0.6,
        };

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

        let inset_pts = collect_window_points(
            &spec.ppm_axis,
            &spec.intensity,
            inset_spec.ppm_min,
            inset_spec.ppm_max,
        );
        let mut inset_plot = PlotOps::default();
        draw_trace_and_annotations(
            &mut inset_plot,
            &inset_pts,
            inset_spec.ppm_min,
            inset_spec.ppm_max,
            ix + inner_pad_x,
            iy + inner_pad_top,
            (iw - 2.0 * inner_pad_x).max(1.0),
            (ih - inner_pad_top - inner_pad_bot).max(1.0),
            &spec.peaks,
            &spec.integrals,
            true,
            inner_pad_bot,
        );

        InsetDrawOps {
            connectors,
            frame,
            title,
            plot: inset_plot,
        }
    });

    Ok(SpectrumDrawList {
        width: w,
        height: h,
        background,
        header_labels,
        main_plot,
        inset,
    })
}

fn write_svg_rect(svg: &mut String, r: &RectOp) {
    let fill = r.fill_rgba.map_or_else(|| "none".to_owned(), rgba_hex);
    let stroke = r.stroke_rgba.map_or_else(|| "none".to_owned(), rgba_hex);
    let _ = writeln!(
        svg,
        "    <rect x=\"{:.2}\" y=\"{:.2}\" width=\"{:.2}\" height=\"{:.2}\" fill=\"{fill}\" stroke=\"{stroke}\" stroke-width=\"{:.2}\"/>",
        r.x, r.y, r.w, r.h, r.stroke_width_pt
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
        "    <path d=\"{d}\" fill=\"none\" stroke=\"{color}\" stroke-width=\"{:.2}\" stroke-linecap=\"round\" stroke-linejoin=\"round\"{dash}/>",
        p.stroke_width_pt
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
        "    <text x=\"{:.2}\" y=\"{:.2}\" font-family=\"Arimo, 'Liberation Sans', sans-serif, 'STIX Two Math'\" font-size=\"{:.2}\" font-weight=\"{weight}\" text-anchor=\"{anchor}\" fill=\"{color}\">{text}</text>",
        lbl.x, lbl.y, lbl.size_pt
    );
}

fn write_svg_group(svg: &mut String, id: &str, lines: &[PolylineOp], labels: &[LabelOp]) {
    if lines.is_empty() && labels.is_empty() {
        return;
    }
    let _ = writeln!(svg, "  <g id=\"{id}\">");
    for p in lines {
        write_svg_polyline(svg, p);
    }
    for lbl in labels {
        write_svg_label(svg, lbl);
    }
    svg.push_str("  </g>\n");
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

    // 1. Canvas background rect first.
    if let Some(ref bg) = dl.background {
        svg.push_str("  <g id=\"nmr-frames\">\n");
        write_svg_rect(&mut svg, bg);
        svg.push_str("  </g>\n");
    }

    // 2. Header labels.
    write_svg_group(&mut svg, "nmr-header", &[], &dl.header_labels);

    // 3. Main plot: axes -> trace -> integrals -> peaks.
    write_svg_group(
        &mut svg,
        "nmr-axes",
        &dl.main_plot.axes_lines,
        &dl.main_plot.axes_labels,
    );
    write_svg_group(&mut svg, "nmr-trace", &dl.main_plot.trace_lines, &[]);
    write_svg_group(
        &mut svg,
        "nmr-integrals",
        &dl.main_plot.integral_lines,
        &dl.main_plot.integral_labels,
    );
    write_svg_group(
        &mut svg,
        "nmr-peaks",
        &dl.main_plot.peak_lines,
        &dl.main_plot.peak_labels,
    );

    // 4. ENTIRE zoom inset LAST: connectors -> opaque white rect -> title -> axes -> trace ->
    //    integrals -> peaks, all wrapped inside `<g id="nmr-inset">`.
    if let Some(ref inset) = dl.inset {
        svg.push_str("  <g id=\"nmr-inset\">\n");
        for conn in &inset.connectors {
            write_svg_polyline(&mut svg, conn);
        }
        write_svg_rect(&mut svg, &inset.frame);
        if let Some(ref title) = inset.title {
            write_svg_label(&mut svg, title);
        }
        for p in &inset.plot.axes_lines {
            write_svg_polyline(&mut svg, p);
        }
        for lbl in &inset.plot.axes_labels {
            write_svg_label(&mut svg, lbl);
        }
        for p in &inset.plot.trace_lines {
            write_svg_polyline(&mut svg, p);
        }
        for p in &inset.plot.integral_lines {
            write_svg_polyline(&mut svg, p);
        }
        for lbl in &inset.plot.integral_labels {
            write_svg_label(&mut svg, lbl);
        }
        for p in &inset.plot.peak_lines {
            write_svg_polyline(&mut svg, p);
        }
        for lbl in &inset.plot.peak_labels {
            write_svg_label(&mut svg, lbl);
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

fn draw_pdf_plot(surface: &mut Surface<'_>, shaper: &mut TextShaper, plot: &PlotOps) {
    for p in &plot.axes_lines {
        draw_pdf_polyline(surface, p);
    }
    for lbl in &plot.axes_labels {
        draw_pdf_label(surface, shaper, lbl);
    }
    for p in &plot.trace_lines {
        draw_pdf_polyline(surface, p);
    }
    for p in &plot.integral_lines {
        draw_pdf_polyline(surface, p);
    }
    for lbl in &plot.integral_labels {
        draw_pdf_label(surface, shaper, lbl);
    }
    for p in &plot.peak_lines {
        draw_pdf_polyline(surface, p);
    }
    for lbl in &plot.peak_labels {
        draw_pdf_label(surface, shaper, lbl);
    }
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
    let mut shaper = TextShaper::new();

    // Exact matching draw order with SVG:
    // 1. Canvas background rect first.
    if let Some(ref bg) = dl.background {
        draw_pdf_rect(&mut surface, bg);
    }

    // 2. Header labels.
    for lbl in &dl.header_labels {
        draw_pdf_label(&mut surface, &mut shaper, lbl);
    }

    // 3. Main plot: axes -> trace -> integrals -> peaks.
    draw_pdf_plot(&mut surface, &mut shaper, &dl.main_plot);

    // 4. ENTIRE zoom inset LAST: connectors -> opaque white rect -> title -> inset plot.
    if let Some(ref inset) = dl.inset {
        for conn in &inset.connectors {
            draw_pdf_polyline(&mut surface, conn);
        }
        draw_pdf_rect(&mut surface, &inset.frame);
        if let Some(ref title) = inset.title {
            draw_pdf_label(&mut surface, &mut shaper, title);
        }
        draw_pdf_plot(&mut surface, &mut shaper, &inset.plot);
    }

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

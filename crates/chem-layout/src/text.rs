//! Chemical typography, formula/superatom parsing, automatic RTL inversion, and exact
//! tight-ink glyph shaping & outlining via `parley` + `fontique` + `swash` ONLY.

use std::borrow::Cow;

use parley::{
    FontFamily, FontFamilyName, FontStyle, FontWeight as ParleyWeight, Layout, LayoutContext,
    PositionedLayoutItem, StyleProperty,
};
use serde::{Deserialize, Serialize};
use swash::scale::ScaleContext;
use swash::zeno::{Command, PathData as _};
use swash::FontRef;

use chem_model::{RichRun, RichText, TextAlign, TextScript};

use crate::display::{DisplayGlyphRun, FontFamilyId};
use crate::fonts::{FontFace, FontRegistry};
use crate::geom::{Rect, Vec2};

/// Vector path command in display space (`pt`, y-down).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub enum PathVerb {
    MoveTo([f32; 2]),
    LineTo([f32; 2]),
    QuadTo([f32; 2], [f32; 2]),
    CurveTo([f32; 2], [f32; 2], [f32; 2]),
    Close,
}

/// Outlined vector glyph path in display space (`pt`, y-down).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct GlyphOutline {
    pub verbs: Vec<PathVerb>,
    pub color_rgba: u32,
}

/// Script baseline placement for chemical formula typography.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ScriptKind {
    Normal,
    Subscript,
    Superscript,
}

/// One styled text span inside a chemical atom or superatom label.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TextSpan {
    pub text: String,
    pub script: ScriptKind,
    pub bold: bool,
    pub italic: bool,
}

/// Result of shaping a chemical label with `parley` + `swash`.
#[derive(Clone, Debug)]
pub struct ShapedLabel {
    pub glyph_runs: Vec<DisplayGlyphRun>,
    pub outlines: Vec<GlyphOutline>,
    /// Exact tight-ink bounding box computed from `swash` glyph outlines (`pt`, y-down).
    pub tight_ink_box: Rect,
}

impl ShapedLabel {
    /// Translates all glyph runs, outlines, and tight-ink bounds by `d`.
    pub fn translate(&mut self, d: Vec2) {
        let (dx, dy) = (d.x as f32, d.y as f32);
        for run in &mut self.glyph_runs {
            run.x += dx;
            run.y += dy;
        }
        for outline in &mut self.outlines {
            translate_outline(outline, dx, dy);
        }
        if !self.tight_ink_box.is_empty() {
            self.tight_ink_box = self.tight_ink_box.translate(d);
        }
    }
}

/// Converts a canonical `FontFace` into the compact wire `FontFamilyId`.
#[must_use]
pub const fn font_face_to_wire_id(face: FontFace) -> FontFamilyId {
    match face {
        FontFace::Arimo | FontFace::LiberationSans => FontFamilyId::Arimo,
        FontFace::StixTwoText => FontFamilyId::StixTwoText,
        FontFace::StixTwoMath => FontFamilyId::StixTwoMath,
        FontFace::Inter => FontFamilyId::Inter,
        FontFace::JetBrainsMono => FontFamilyId::JetBrainsMono,
    }
}

/// Automatically inverts a chemical formula or superatom label for right-to-left attachment
/// (`–OH` -> `HO–`, `–NHBoc` -> `BocHN–`, `–CO2Me` -> `MeO2C–`, `–NH2` -> `H2N–`, `–NO2` -> `O2N–`).
#[must_use]
pub fn invert_formula_rtl(formula: &str) -> String {
    let trimmed = formula.trim();
    match trimmed {
        "OH" => return "HO".to_owned(),
        "SH" => return "HS".to_owned(),
        "NH" => return "HN".to_owned(),
        "NH2" | "NH₂" => return "H2N".to_owned(),
        "NH3" | "NH₃" => return "H3N".to_owned(),
        "NHBoc" => return "BocHN".to_owned(),
        "NHAc" => return "AcHN".to_owned(),
        "NHCbz" => return "CbzHN".to_owned(),
        "NHFmoc" => return "FmocHN".to_owned(),
        "NHMe" => return "MeHN".to_owned(),
        "NHEt" => return "EtHN".to_owned(),
        "NHPh" => return "PhHN".to_owned(),
        "NMe2" | "NMe₂" => return "Me2N".to_owned(),
        "NEt2" | "NEt₂" => return "Et2N".to_owned(),
        "NO2" | "NO₂" => return "O2N".to_owned(),
        "CO2Me" | "CO₂Me" => return "MeO2C".to_owned(),
        "CO2Et" | "CO₂Et" => return "EtO2C".to_owned(),
        "CO2H" | "CO₂H" => return "HO2C".to_owned(),
        // Carboxylic acid inverts to the condensed acid form (`–COOH` -> `HO₂C–`).
        "COOH" => return "HO2C".to_owned(),
        "CONH2" | "CONH₂" => return "H2NOC".to_owned(),
        "CHO" => return "OHC".to_owned(),
        // Mirror token order so the bonding carbon ends the label (`–CH₂OH` -> `HOH₂C–`).
        "CH2OH" | "CH₂OH" => return "HOH2C".to_owned(),
        "CH3" | "CH₃" => return "H3C".to_owned(),
        "CH2" | "CH₂" => return "H2C".to_owned(),
        "CF3" | "CF₃" => return "F3C".to_owned(),
        "CCl3" | "CCl₃" => return "Cl3C".to_owned(),
        "CN" => return "NC".to_owned(),
        "OMe" => return "MeO".to_owned(),
        "OEt" => return "EtO".to_owned(),
        "OBn" => return "BnO".to_owned(),
        "OAc" => return "AcO".to_owned(),
        "OTBS" => return "TBSO".to_owned(),
        "OTs" => return "TsO".to_owned(),
        "OTf" => return "TfO".to_owned(),
        "OMs" => return "MsO".to_owned(),
        "SO2Me" | "SO₂Me" => return "MeO2S".to_owned(),
        "SO3H" | "SO₃H" => return "HO3S".to_owned(),
        "PO3H2" | "PO₃H₂" => return "H2O3P".to_owned(),
        _ => {}
    }

    // Skip generic token reversal for parenthesized groups (`N(Me)2`, `C(CH3)3` must NEVER
    // reverse into garbled `2)Me(N`).
    if trimmed.contains(['(', ')']) {
        return trimmed.to_owned();
    }

    // Generic fallback: tokenize into known abbreviations or Element+count chunks and reverse.
    let tokens = tokenize_chemical_groups(trimmed);
    if tokens.len() <= 1 {
        trimmed.to_owned()
    } else {
        tokens.into_iter().rev().collect()
    }
}

const KNOWN_ABBREVS: &[&str] = &[
    "TBDMS", "TBDPS", "Alloc", "Fmoc", "TIPS", "TES", "TBS", "TMS", "Boc", "Cbz", "PMB", "MOM",
    "THP", "Piv", "iPr", "tBu", "nBu", "sBu", "Me", "Et", "Pr", "Bu", "Ph", "Bn", "Bz", "Ac", "Ts",
    "Tf", "Ms", "Ns", "Tr",
];

fn tokenize_chemical_groups(formula: &str) -> Vec<String> {
    let bytes = formula.as_bytes();
    let mut tokens = Vec::new();
    let mut i = 0;
    while i < bytes.len() {
        let rest = &formula[i..];
        if let Some(abbr) = KNOWN_ABBREVS.iter().find(|&&a| rest.starts_with(a)) {
            let mut end = i + abbr.len();
            while end < bytes.len() && bytes[end].is_ascii_digit() {
                end += 1;
            }
            tokens.push(formula[i..end].to_owned());
            i = end;
            continue;
        }
        if bytes[i].is_ascii_uppercase() {
            let mut end = i + 1;
            if end < bytes.len() && bytes[end].is_ascii_lowercase() {
                end += 1;
            }
            while end < bytes.len() && bytes[end].is_ascii_digit() {
                end += 1;
            }
            tokens.push(formula[i..end].to_owned());
            i = end;
            continue;
        }
        let ch = rest.chars().next().expect("non-empty rest");
        tokens.push(ch.to_string());
        i += ch.len_utf8();
    }
    tokens
}

/// Formats an element + implicit hydrogens + isotope + formal charge into styled spans.
#[must_use]
pub fn build_atom_label_spans(
    element: &str,
    implicit_h: u8,
    formal_charge: i8,
    isotope: Option<u16>,
    label_override: Option<&str>,
    rtl: bool,
    bold: bool,
) -> Vec<TextSpan> {
    let base_text = if let Some(override_str) = label_override {
        if rtl {
            invert_formula_rtl(override_str)
        } else {
            override_str.to_owned()
        }
    } else if implicit_h == 0 {
        element.to_owned()
    } else if rtl {
        if implicit_h == 1 {
            format!("H{element}")
        } else {
            format!("H{implicit_h}{element}")
        }
    } else if implicit_h == 1 {
        format!("{element}H")
    } else {
        format!("{element}H{implicit_h}")
    };

    let mut spans = Vec::new();
    if let Some(mass) = isotope
        && mass > 0
    {
        spans.push(TextSpan {
            text: mass.to_string(),
            script: ScriptKind::Superscript,
            bold,
            italic: false,
        });
    }

    spans.extend(parse_formula_to_spans(&base_text, bold));

    if formal_charge != 0 {
        let charge_str = match formal_charge {
            1 => "+".to_owned(),
            -1 => "\u{2212}".to_owned(),
            c if c > 1 => format!("{c}+"),
            c => format!("{}\u{2212}", c.unsigned_abs()),
        };
        spans.push(TextSpan {
            text: charge_str,
            script: ScriptKind::Superscript,
            bold,
            italic: false,
        });
    }

    spans
}

/// Splits a chemical formula string into normal and subscript spans (converting ASCII digits and
/// Unicode subscript digits `₀..₉` into styled subscript spans).
#[must_use]
pub fn parse_formula_to_spans(formula: &str, bold: bool) -> Vec<TextSpan> {
    let mut spans: Vec<TextSpan> = Vec::new();
    let mut buf = String::new();
    let mut current_script = ScriptKind::Normal;

    let flush = |spans: &mut Vec<TextSpan>, buf: &mut String, script: ScriptKind| {
        if !buf.is_empty() {
            spans.push(TextSpan {
                text: std::mem::take(buf),
                script,
                bold,
                italic: false,
            });
        }
    };

    for ch in formula.chars() {
        let (mapped, script) = match ch {
            '0'..='9' => (ch, ScriptKind::Subscript),
            '₀'..='₉' => (
                char::from_u32(('0' as u32) + (ch as u32 - '₀' as u32)).unwrap_or(ch),
                ScriptKind::Subscript,
            ),
            _ => (ch, ScriptKind::Normal),
        };
        if script != current_script {
            flush(&mut spans, &mut buf, current_script);
            current_script = script;
        }
        buf.push(mapped);
    }
    flush(&mut spans, &mut buf, current_script);
    spans
}

/// Multi-family fallback stack ensuring chemistry symbols (`⇌`, `⇒`, `Δ`, `ν`, etc.)
/// resolve via bundled `STIX Two Math` / `STIX Two Text` instead of `.notdef` tofu.
fn font_family_stack(primary_family: &'static str) -> [FontFamilyName<'static>; 4] {
    [
        FontFamilyName::named(primary_family),
        FontFamilyName::named(FontFace::StixTwoMath.family_name()),
        FontFamilyName::named(FontFace::StixTwoText.family_name()),
        FontFamilyName::named(FontFace::Arimo.family_name()),
    ]
}

/// Shapes a multi-span chemical label using `parley` + `fontique` + `swash`, computing exact
/// tight-ink glyph bounds and vector outlines anchored on `anchor_atom_pos` (`pt`, y-down).
///
/// When `anchor_last_normal` is `false` (LTR, e.g. `–OH`, `–CO2Me`), the first normal-script
/// span's initial character is centered on `anchor_atom_pos`. When `anchor_last_normal` is `true`
/// (RTL, e.g. `HO–`, `MeO2C–`), the last normal-script span's final character is centered on
/// `anchor_atom_pos`.
#[allow(clippy::too_many_arguments)]
pub fn shape_label(
    fonts: &mut FontRegistry,
    layout_cx: &mut LayoutContext<()>,
    scale_cx: &mut ScaleContext,
    spans: &[TextSpan],
    anchor_atom_pos: Vec2,
    anchor_last_normal: bool,
    face: FontFace,
    size_pt: f64,
    color_rgba: u32,
) -> ShapedLabel {
    shape_label_with_options(
        fonts,
        layout_cx,
        scale_cx,
        spans,
        anchor_atom_pos,
        anchor_last_normal,
        face,
        size_pt,
        color_rgba,
        true,
    )
}

/// Variant of [`shape_label`] that optionally skips `swash` vector glyph outline tessellation
/// (`include_outlines = false`) for fast interactive desktop compilation.
#[allow(clippy::too_many_arguments)]
pub fn shape_label_with_options(
    fonts: &mut FontRegistry,
    layout_cx: &mut LayoutContext<()>,
    scale_cx: &mut ScaleContext,
    spans: &[TextSpan],
    anchor_atom_pos: Vec2,
    anchor_last_normal: bool,
    face: FontFace,
    size_pt: f64,
    color_rgba: u32,
    include_outlines: bool,
) -> ShapedLabel {
    let resolved_face = fonts.resolve_face(face);
    let wire_family = font_face_to_wire_id(resolved_face);
    let family_name = resolved_face.family_name();
    let family_stack = font_family_stack(family_name);

    let mut pen_x = 0.0_f64;
    let mut line_idx = 0usize;
    let line_step = size_pt * 1.25;
    let mut raw_runs: Vec<DisplayGlyphRun> = Vec::new();
    let mut raw_outlines: Vec<GlyphOutline> = Vec::new();
    let mut total_ink = Rect::empty();
    let mut first_normal_glyph_ink: Option<Rect> = None;
    let mut last_normal_glyph_ink: Option<Rect> = None;

    for span in spans {
        if span.text.is_empty() {
            continue;
        }
        let (span_size, baseline_dy) = match span.script {
            ScriptKind::Normal => (size_pt, 0.0),
            ScriptKind::Subscript => (size_pt * 0.72, size_pt * 0.24),
            ScriptKind::Superscript => (size_pt * 0.72, -size_pt * 0.36),
        };
        let cleaned: Cow<'_, str> = if span.text.contains('\r') {
            Cow::Owned(span.text.replace('\r', ""))
        } else {
            Cow::Borrowed(span.text.as_str())
        };

        for (piece_idx, line_text) in cleaned.split('\n').enumerate() {
            if piece_idx > 0 {
                line_idx += 1;
                pen_x = 0.0;
            }
            if line_text.is_empty() {
                continue;
            }
            let span_start_x = pen_x;
            let line_baseline_y = (line_idx as f64) * line_step + baseline_dy;
            let mut builder = layout_cx.ranged_builder(&mut fonts.font_cx, line_text, 1.0, false);
            builder.push_default(StyleProperty::FontFamily(FontFamily::List(Cow::Borrowed(
                &family_stack,
            ))));
            builder.push_default(StyleProperty::FontSize(span_size as f32));
            builder.push_default(StyleProperty::FontWeight(if span.bold {
                ParleyWeight::BOLD
            } else {
                ParleyWeight::NORMAL
            }));
            builder.push_default(StyleProperty::FontStyle(if span.italic {
                FontStyle::Italic
            } else {
                FontStyle::Normal
            }));

            let mut layout: Layout<()> = builder.build(line_text);
            layout.break_all_lines(None);

            let mut span_ink = Rect::empty();
            let mut span_advance = 0.0_f64;

            for line in layout.lines() {
                for item in line.items() {
                    let PositionedLayoutItem::GlyphRun(glyph_run) = item else {
                        continue;
                    };
                    let run = glyph_run.run();
                    let font_data = run.font().data.as_ref();
                    let font_index = run.font().index as usize;
                    let font_size = run.font_size();
                    let metrics = run.font_metrics();
                    let approx_cap_h = metrics
                        .cap_height
                        .map_or(f64::from(font_size) * CAP_HEIGHT_EM, |ch| {
                            f64::from(ch).max(f64::from(font_size) * CAP_HEIGHT_EM)
                        });
                    let approx_desc = f64::from(metrics.descent)
                        .abs()
                        .min(f64::from(font_size) * 0.25);

                    let mut scaler = if include_outlines {
                        FontRef::from_index(font_data, font_index)
                            .map(|fref| scale_cx.builder(fref).size(font_size).hint(false).build())
                    } else {
                        None
                    };

                    let mut gx = span_start_x + f64::from(glyph_run.offset());
                    if include_outlines {
                        for glyph in glyph_run.glyphs() {
                            let origin_x = gx + f64::from(glyph.x);
                            let origin_y = line_baseline_y + f64::from(glyph.y);
                            if let Some(ref mut sc) = scaler
                                && let Some(outline) = sc.scale_outline(glyph.id as u16)
                            {
                                let mut glyph_rect = Rect::empty();
                                let mut verbs = Vec::new();
                                for cmd in outline.path().commands() {
                                    match cmd {
                                        Command::MoveTo(p) => {
                                            let x = origin_x + f64::from(p.x);
                                            let y = origin_y - f64::from(p.y);
                                            glyph_rect = glyph_rect.include(Vec2::new(x, y));
                                            verbs.push(PathVerb::MoveTo([x as f32, y as f32]));
                                        }
                                        Command::LineTo(p) => {
                                            let x = origin_x + f64::from(p.x);
                                            let y = origin_y - f64::from(p.y);
                                            glyph_rect = glyph_rect.include(Vec2::new(x, y));
                                            verbs.push(PathVerb::LineTo([x as f32, y as f32]));
                                        }
                                        Command::QuadTo(c, p) => {
                                            let cx = origin_x + f64::from(c.x);
                                            let cy = origin_y - f64::from(c.y);
                                            let px = origin_x + f64::from(p.x);
                                            let py = origin_y - f64::from(p.y);
                                            glyph_rect = glyph_rect
                                                .include(Vec2::new(cx, cy))
                                                .include(Vec2::new(px, py));
                                            verbs.push(PathVerb::QuadTo(
                                                [cx as f32, cy as f32],
                                                [px as f32, py as f32],
                                            ));
                                        }
                                        Command::CurveTo(c1, c2, p) => {
                                            let c1x = origin_x + f64::from(c1.x);
                                            let c1y = origin_y - f64::from(c1.y);
                                            let c2x = origin_x + f64::from(c2.x);
                                            let c2y = origin_y - f64::from(c2.y);
                                            let px = origin_x + f64::from(p.x);
                                            let py = origin_y - f64::from(p.y);
                                            glyph_rect = glyph_rect
                                                .include(Vec2::new(c1x, c1y))
                                                .include(Vec2::new(c2x, c2y))
                                                .include(Vec2::new(px, py));
                                            verbs.push(PathVerb::CurveTo(
                                                [c1x as f32, c1y as f32],
                                                [c2x as f32, c2y as f32],
                                                [px as f32, py as f32],
                                            ));
                                        }
                                        Command::Close => {
                                            verbs.push(PathVerb::Close);
                                        }
                                    }
                                }

                                if !verbs.is_empty() {
                                    raw_outlines.push(GlyphOutline { verbs, color_rgba });
                                }
                                if !glyph_rect.is_empty() {
                                    span_ink = span_ink.union(glyph_rect);
                                    total_ink = total_ink.union(glyph_rect);
                                    if span.script == ScriptKind::Normal {
                                        if first_normal_glyph_ink.is_none() {
                                            first_normal_glyph_ink = Some(glyph_rect);
                                        }
                                        last_normal_glyph_ink = Some(glyph_rect);
                                    }
                                }
                            }
                            gx += f64::from(glyph.advance);
                        }
                    } else {
                        for cluster in run.visual_clusters() {
                            let is_ws = cluster.is_space_or_nbsp()
                                || line_text
                                    .get(cluster.text_range())
                                    .is_some_and(|s| s.chars().all(char::is_whitespace));
                            for glyph in cluster.glyphs() {
                                let origin_x = gx + f64::from(glyph.x);
                                let origin_y = line_baseline_y + f64::from(glyph.y);
                                let adv = f64::from(glyph.advance);
                                if !is_ws && adv > 0.0 {
                                    let glyph_rect = Rect::new(
                                        origin_x,
                                        origin_y - approx_cap_h,
                                        origin_x + adv,
                                        origin_y + approx_desc * 0.2,
                                    );
                                    span_ink = span_ink.union(glyph_rect);
                                    total_ink = total_ink.union(glyph_rect);
                                    if span.script == ScriptKind::Normal {
                                        if first_normal_glyph_ink.is_none() {
                                            first_normal_glyph_ink = Some(glyph_rect);
                                        }
                                        last_normal_glyph_ink = Some(glyph_rect);
                                    }
                                }
                                gx += adv;
                            }
                        }
                    }
                    span_advance = span_advance.max(gx - span_start_x);
                }
            }

            let ink_width = if span_ink.is_empty() {
                span_advance
            } else {
                (span_ink.max_x - span_ink.min_x).max(0.0)
            };

            raw_runs.push(DisplayGlyphRun {
                x: span_start_x as f32,
                y: line_baseline_y as f32,
                font_size_pt: span_size as f32,
                color_rgba,
                font_family: wire_family,
                bold: span.bold,
                italic: span.italic,
                text: line_text.to_owned(),
                ink_width_pt: ink_width as f32,
            });

            pen_x += span_advance;
        }
    }

    if total_ink.is_empty() {
        total_ink = Rect::new(0.0, -size_pt * 0.72, pen_x.max(size_pt * 0.6), 0.0);
    }

    let anchor_box = if anchor_last_normal {
        last_normal_glyph_ink.unwrap_or(total_ink)
    } else {
        first_normal_glyph_ink.unwrap_or(total_ink)
    };
    let anchor_center = anchor_box.center();
    let shift = anchor_atom_pos.sub(anchor_center);
    let dx = shift.x as f32;
    let dy = shift.y as f32;

    for run in &mut raw_runs {
        run.x += dx;
        run.y += dy;
    }
    for outline in &mut raw_outlines {
        for verb in &mut outline.verbs {
            match verb {
                PathVerb::MoveTo(p) | PathVerb::LineTo(p) => {
                    p[0] += dx;
                    p[1] += dy;
                }
                PathVerb::QuadTo(c, p) => {
                    c[0] += dx;
                    c[1] += dy;
                    p[0] += dx;
                    p[1] += dy;
                }
                PathVerb::CurveTo(c1, c2, p) => {
                    c1[0] += dx;
                    c1[1] += dy;
                    c2[0] += dx;
                    c2[1] += dy;
                    p[0] += dx;
                    p[1] += dy;
                }
                PathVerb::Close => {}
            }
        }
    }

    ShapedLabel {
        glyph_runs: raw_runs,
        outlines: raw_outlines,
        tight_ink_box: total_ink.translate(shift),
    }
}

/// Paragraph style for [`shape_rich_text`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RichTextStyle {
    pub face: FontFace,
    pub size_pt: f64,
    /// Default ink for runs without an explicit `color`.
    pub color_rgba: u32,
    pub align: TextAlign,
    /// Baseline-to-baseline distance as a multiple of `size_pt`.
    pub line_height: f64,
    /// Forces every run bold (badge labels, panel letters).
    pub force_bold: bool,
}

impl RichTextStyle {
    /// Arimo, black, left aligned, `1.25` line height.
    #[must_use]
    pub const fn arimo(size_pt: f64) -> Self {
        Self {
            face: FontFace::Arimo,
            size_pt,
            color_rgba: 0x0000_00FF,
            align: TextAlign::Left,
            line_height: 1.25,
            force_bold: false,
        }
    }
}

/// Cap height of the bundled sans faces as a fraction of the font size (Arimo ~ 0.716 em).
pub const CAP_HEIGHT_EM: f64 = 0.716;

/// Shaped multi-run scientific paragraph in a local frame: `x = 0` is the alignment anchor
/// (left edge, center, or right edge) and `y = 0` is the first line's baseline (`pt`, y-down).
#[derive(Clone, Debug)]
pub struct ShapedRichText {
    pub glyph_runs: Vec<DisplayGlyphRun>,
    pub outlines: Vec<GlyphOutline>,
    /// Exact tight-ink bounds of every glyph outline (empty for whitespace-only text).
    pub ink: Rect,
    /// Typographic box spanning advance widths horizontally and from the first line's cap
    /// height to the last line's baseline vertically (stable optical centering box).
    pub cap_box: Rect,
}

impl ShapedRichText {
    /// Translates all runs, outlines, and boxes by `d`.
    pub fn translate(&mut self, d: Vec2) {
        let (dx, dy) = (d.x as f32, d.y as f32);
        for run in &mut self.glyph_runs {
            run.x += dx;
            run.y += dy;
        }
        for outline in &mut self.outlines {
            translate_outline(outline, dx, dy);
        }
        if !self.ink.is_empty() {
            self.ink = self.ink.translate(d);
        }
        if !self.cap_box.is_empty() {
            self.cap_box = self.cap_box.translate(d);
        }
    }

    /// Optical box used for placement: the cap box, falling back to ink.
    #[must_use]
    pub fn placement_box(&self) -> Rect {
        if self.cap_box.is_empty() {
            self.ink
        } else {
            self.cap_box
        }
    }

    /// Union of ink and cap boxes (for hit targets and page bounds).
    #[must_use]
    pub fn extent(&self) -> Rect {
        self.ink.union(self.cap_box)
    }
}

fn translate_outline(outline: &mut GlyphOutline, dx: f32, dy: f32) {
    for verb in &mut outline.verbs {
        match verb {
            PathVerb::MoveTo(p) | PathVerb::LineTo(p) => {
                p[0] += dx;
                p[1] += dy;
            }
            PathVerb::QuadTo(c, p) => {
                c[0] += dx;
                c[1] += dy;
                p[0] += dx;
                p[1] += dy;
            }
            PathVerb::CurveTo(c1, c2, p) => {
                c1[0] += dx;
                c1[1] += dy;
                c2[0] += dx;
                c2[1] += dy;
                p[0] += dx;
                p[1] += dy;
            }
            PathVerb::Close => {}
        }
    }
}

/// One shaped single-style span.
struct ShapedSpan {
    run: DisplayGlyphRun,
    outlines: Vec<GlyphOutline>,
    ink: Rect,
    advance: f64,
}

#[allow(clippy::too_many_arguments)]
fn shape_single_span(
    fonts: &mut FontRegistry,
    layout_cx: &mut LayoutContext<()>,
    scale_cx: &mut ScaleContext,
    text: &str,
    face: FontFace,
    size_pt: f64,
    bold: bool,
    italic: bool,
    pen_x: f64,
    baseline_y: f64,
    color_rgba: u32,
    include_outlines: bool,
) -> ShapedSpan {
    let resolved_face = fonts.resolve_face(face);
    let family_name = resolved_face.family_name();
    let family_stack = font_family_stack(family_name);
    let mut builder = layout_cx.ranged_builder(&mut fonts.font_cx, text, 1.0, false);
    builder.push_default(StyleProperty::FontFamily(FontFamily::List(Cow::Borrowed(
        &family_stack,
    ))));
    builder.push_default(StyleProperty::FontSize(size_pt as f32));
    builder.push_default(StyleProperty::FontWeight(if bold {
        ParleyWeight::BOLD
    } else {
        ParleyWeight::NORMAL
    }));
    builder.push_default(StyleProperty::FontStyle(if italic {
        FontStyle::Italic
    } else {
        FontStyle::Normal
    }));
    let mut layout: Layout<()> = builder.build(text);
    layout.break_all_lines(None);

    let mut outlines = Vec::new();
    let mut ink = Rect::empty();
    let mut advance = 0.0_f64;
    for line in layout.lines() {
        for item in line.items() {
            let PositionedLayoutItem::GlyphRun(glyph_run) = item else {
                continue;
            };
            let run = glyph_run.run();
            let font_data = run.font().data.as_ref();
            let font_index = run.font().index as usize;
            let font_size = run.font_size();
            let metrics = run.font_metrics();
            let approx_cap_h = metrics
                .cap_height
                .map_or(f64::from(font_size) * CAP_HEIGHT_EM, |ch| {
                    f64::from(ch).max(f64::from(font_size) * CAP_HEIGHT_EM)
                });
            let approx_desc = f64::from(metrics.descent)
                .abs()
                .min(f64::from(font_size) * 0.25);
            let mut scaler = if include_outlines {
                FontRef::from_index(font_data, font_index)
                    .map(|fref| scale_cx.builder(fref).size(font_size).hint(false).build())
            } else {
                None
            };
            let mut gx = pen_x + f64::from(glyph_run.offset());
            if include_outlines {
                for glyph in glyph_run.glyphs() {
                    let ox = gx + f64::from(glyph.x);
                    let oy = baseline_y + f64::from(glyph.y);
                    if let Some(ref mut sc) = scaler
                        && let Some(outline) = sc.scale_outline(glyph.id as u16)
                    {
                        let mut verbs = Vec::new();
                        let mut glyph_rect = Rect::empty();
                        let map = |x: f32, y: f32, r: &mut Rect| -> [f32; 2] {
                            let px = ox + f64::from(x);
                            let py = oy - f64::from(y);
                            *r = r.include(Vec2::new(px, py));
                            [px as f32, py as f32]
                        };
                        for cmd in outline.path().commands() {
                            match cmd {
                                Command::MoveTo(p) => {
                                    verbs.push(PathVerb::MoveTo(map(p.x, p.y, &mut glyph_rect)));
                                }
                                Command::LineTo(p) => {
                                    verbs.push(PathVerb::LineTo(map(p.x, p.y, &mut glyph_rect)));
                                }
                                Command::QuadTo(c, p) => {
                                    let c = map(c.x, c.y, &mut glyph_rect);
                                    let p = map(p.x, p.y, &mut glyph_rect);
                                    verbs.push(PathVerb::QuadTo(c, p));
                                }
                                Command::CurveTo(c1, c2, p) => {
                                    let c1 = map(c1.x, c1.y, &mut glyph_rect);
                                    let c2 = map(c2.x, c2.y, &mut glyph_rect);
                                    let p = map(p.x, p.y, &mut glyph_rect);
                                    verbs.push(PathVerb::CurveTo(c1, c2, p));
                                }
                                Command::Close => verbs.push(PathVerb::Close),
                            }
                        }
                        if !verbs.is_empty() {
                            outlines.push(GlyphOutline { verbs, color_rgba });
                        }
                        if !glyph_rect.is_empty() {
                            ink = ink.union(glyph_rect);
                        }
                    }
                    gx += f64::from(glyph.advance);
                }
            } else {
                for cluster in run.visual_clusters() {
                    let is_ws = cluster.is_space_or_nbsp()
                        || text
                            .get(cluster.text_range())
                            .is_some_and(|s| s.chars().all(char::is_whitespace));
                    for glyph in cluster.glyphs() {
                        let ox = gx + f64::from(glyph.x);
                        let oy = baseline_y + f64::from(glyph.y);
                        let adv = f64::from(glyph.advance);
                        if !is_ws && adv > 0.0 {
                            ink = ink.union(Rect::new(
                                ox,
                                oy - approx_cap_h,
                                ox + adv,
                                oy + approx_desc * 0.2,
                            ));
                        }
                        gx += adv;
                    }
                }
            }
            advance = advance.max(gx - pen_x);
        }
    }
    let ink_width = if ink.is_empty() {
        advance
    } else {
        (ink.max_x - ink.min_x).max(0.0)
    };
    ShapedSpan {
        run: DisplayGlyphRun {
            x: pen_x as f32,
            y: baseline_y as f32,
            font_size_pt: size_pt as f32,
            color_rgba,
            font_family: font_face_to_wire_id(resolved_face),
            bold,
            italic,
            text: text.to_owned(),
            ink_width_pt: ink_width as f32,
        },
        outlines,
        ink,
        advance,
    }
}

/// Shapes multi-run [`RichText`] (per-run bold / italic / color / sub / super, `\n` line breaks,
/// left / center / right alignment) with `parley` + `fontique` + `swash` into outlined glyphs.
///
/// Sub- and superscripts use `0.72x` size with the same baseline shifts as atom labels.
pub fn shape_rich_text(
    fonts: &mut FontRegistry,
    layout_cx: &mut LayoutContext<()>,
    scale_cx: &mut ScaleContext,
    text: &RichText,
    style: &RichTextStyle,
) -> ShapedRichText {
    shape_rich_text_with_options(fonts, layout_cx, scale_cx, text, style, true)
}

/// Variant of [`shape_rich_text`] that optionally skips `swash` outline tessellation
/// (`include_outlines = false`) for fast interactive compilation.
pub fn shape_rich_text_with_options(
    fonts: &mut FontRegistry,
    layout_cx: &mut LayoutContext<()>,
    scale_cx: &mut ScaleContext,
    text: &RichText,
    style: &RichTextStyle,
    include_outlines: bool,
) -> ShapedRichText {
    let size = style.size_pt.max(0.5);
    let line_step = size * style.line_height.max(0.5);

    // Strip '\r' (CRLF / stray CR) and split runs into lines on '\n' while preserving per-run style.
    let cleaned_runs: Vec<(&RichRun, Cow<'_, str>)> = text
        .runs
        .iter()
        .map(|run| {
            if run.text.contains('\r') {
                (run, Cow::Owned(run.text.replace('\r', "")))
            } else {
                (run, Cow::Borrowed(run.text.as_str()))
            }
        })
        .collect();
    let mut lines: Vec<Vec<(&RichRun, &str)>> = vec![Vec::new()];
    for (run, cleaned) in &cleaned_runs {
        let mut first = true;
        for piece in cleaned.as_ref().split('\n') {
            if !first {
                lines.push(Vec::new());
            }
            first = false;
            if !piece.is_empty() {
                lines.last_mut().expect("non-empty").push((*run, piece));
            }
        }
    }

    let mut out = ShapedRichText {
        glyph_runs: Vec::new(),
        outlines: Vec::new(),
        ink: Rect::empty(),
        cap_box: Rect::empty(),
    };
    let n_lines = lines.len();
    for (li, line) in lines.iter().enumerate() {
        let baseline = li as f64 * line_step;
        let mut pen_x = 0.0_f64;
        let mut line_runs = Vec::new();
        let mut line_outlines = Vec::new();
        let mut line_ink = Rect::empty();
        for &(run, piece) in line {
            let (run_size, dy) = match run.script {
                TextScript::Normal => (size, 0.0),
                TextScript::Sub => (size * 0.72, size * 0.24),
                TextScript::Super => (size * 0.72, -size * 0.36),
            };
            let color = run
                .color
                .as_deref()
                .and_then(crate::color::parse_hex_rgba)
                .unwrap_or(style.color_rgba);
            let shaped = shape_single_span(
                fonts,
                layout_cx,
                scale_cx,
                piece,
                style.face,
                run_size,
                run.bold || style.force_bold,
                run.italic,
                pen_x,
                baseline + dy,
                color,
                include_outlines,
            );
            pen_x += shaped.advance;
            line_ink = line_ink.union(shaped.ink);
            line_runs.push(shaped.run);
            line_outlines.extend(shaped.outlines);
        }
        let shift = match style.align {
            TextAlign::Left => 0.0,
            TextAlign::Center => -pen_x * 0.5,
            TextAlign::Right => -pen_x,
        };
        let (sx, sy) = (shift as f32, 0.0_f32);
        for run in &mut line_runs {
            run.x += sx;
        }
        for o in &mut line_outlines {
            translate_outline(o, sx, sy);
        }
        if !line_ink.is_empty() {
            out.ink = out.ink.union(line_ink.translate(Vec2::new(shift, 0.0)));
        }
        if pen_x > 0.0 || n_lines == 1 {
            out.cap_box = out.cap_box.union(Rect::new(
                shift,
                baseline - size * CAP_HEIGHT_EM,
                shift + pen_x,
                baseline,
            ));
        }
        out.glyph_runs.extend(line_runs);
        out.outlines.extend(line_outlines);
    }
    out
}

/// Reusable bundled-font text shaper (`parley` + `fontique` + `swash`, `system_fonts: false`)
/// for downstream vector renderers such as 1D NMR spectrum PDF export.
pub struct TextShaper {
    fonts: FontRegistry,
    layout_cx: LayoutContext<()>,
    scale_cx: ScaleContext,
}

impl std::fmt::Debug for TextShaper {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("TextShaper").finish_non_exhaustive()
    }
}

impl Default for TextShaper {
    fn default() -> Self {
        Self::new()
    }
}

impl TextShaper {
    /// Creates a new shaper backed exclusively by BondSmith's bundled permissive fonts.
    #[must_use]
    pub fn new() -> Self {
        Self {
            fonts: FontRegistry::new(),
            layout_cx: LayoutContext::new(),
            scale_cx: ScaleContext::new(),
        }
    }

    /// Shapes `text` under `style` into exact vector glyph outlines and bounds.
    pub fn shape(&mut self, text: &RichText, style: &RichTextStyle) -> ShapedRichText {
        shape_rich_text(&mut self.fonts, &mut self.layout_cx, &mut self.scale_cx, text, style)
    }
}

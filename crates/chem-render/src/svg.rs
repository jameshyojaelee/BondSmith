//! Standalone SVG 1.1/2.0 vector emitter (explicit `pt` dimensions + outlined `<path>` or
//! editable `<text>` glyphs + embedded `<metadata>` `SceneIR`) and `< 30 KB` `.chem/preview.svg`.

use std::fmt::Write as _;

use chem_layout::{
    DisplayLine, DisplayPolygon, DisplayScene, FontFamilyId, FontRegistry, LayoutOptions, LineCap,
    PathVerb, compile_scene,
};
use chem_model::{JournalStyle, MAX_PREVIEW_SVG_BYTES, SceneGraph, to_canonical_json_string};

use crate::RenderError;
use crate::metadata::decode_scene_zstd_b64;

const SVG_SCENE_OPEN_TAG: &str =
    "<bondsmith:scene xmlns:bondsmith=\"https://bioforhumanity.org/bondsmith/scene/1\">";
const SVG_SCENE_CLOSE_TAG: &str = "</bondsmith:scene>";

/// Options controlling standalone SVG output.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SvgOptions {
    /// Emit vector `<path>` glyph outlines from `swash` (default `true` for 100% font fidelity).
    /// When `false`, emits editable `<text>` elements positioned by Rust `parley` layout.
    pub outline_glyphs: bool,
    /// Embed canonical `SceneGraph` JSON inside `<metadata>` for round-trip paste-back.
    pub embed_scene_metadata: bool,
    /// Paint an opaque `#FFFFFF` background rectangle behind the artwork.
    pub background_white: bool,
}

impl Default for SvgOptions {
    fn default() -> Self {
        Self {
            outline_glyphs: true,
            embed_scene_metadata: true,
            background_white: false,
        }
    }
}

/// Renders `display` to a standalone SVG string with explicit `pt` dimensions and `viewBox`.
pub fn render_svg(
    display: &DisplayScene,
    scene: &SceneGraph,
    options: &SvgOptions,
) -> Result<String, RenderError> {
    let b = display.bounds;
    if ![b.min_x, b.min_y, b.max_x, b.max_y]
        .iter()
        .all(|v| v.is_finite())
        || !b.width().is_finite()
        || !b.height().is_finite()
    {
        return Err(RenderError::Svg(format!(
            "non-finite DisplayScene bounds: {b:?}"
        )));
    }
    let width = b.width().max(10.0);
    let height = b.height().max(10.0);
    let ox = b.min_x;
    let oy = b.min_y;

    let mut svg = String::with_capacity(4096);
    let _ = writeln!(
        svg,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width:.2}pt\" height=\"{height:.2}pt\" viewBox=\"0 0 {width:.2} {height:.2}\">"
    );

    if options.embed_scene_metadata {
        // Canonical sorted-key `SceneGraph` JSON, XML-escaped so any XML parser reads it as text.
        let encoded = escape_xml_text(to_canonical_json_string(scene)?.trim_end());
        let _ = writeln!(
            svg,
            "  <metadata>{SVG_SCENE_OPEN_TAG}{encoded}{SVG_SCENE_CLOSE_TAG}</metadata>"
        );
    }

    if options.background_white {
        svg.push_str("  <rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n");
    }

    // Paint order: backdrop fills -> backdrop strokes -> bond lines -> wedge/arrowhead
    // polygons -> glyphs (identical to the PDF and Canvas2D lowering).
    write_polygons_group(&mut svg, "backdrop-fills", &display.backdrop_polygons, ox, oy);
    write_lines_group(&mut svg, "backdrop-strokes", &display.backdrop_lines, ox, oy);
    write_lines_group(&mut svg, "bonds", &display.lines, ox, oy);
    write_polygons_group(&mut svg, "fills", &display.polygons, ox, oy);

    // 3. Glyphs: outlined `<path>` or editable `<text>`
    if options.outline_glyphs && !display.glyph_outlines.is_empty() {
        svg.push_str("  <g id=\"glyphs\" stroke=\"none\">\n");
        for glyph in &display.glyph_outlines {
            let mut d = String::new();
            for &verb in &glyph.verbs {
                match verb {
                    PathVerb::MoveTo(p) => {
                        let _ = write!(d, "M{:.2} {:.2}", p[0] - ox, p[1] - oy);
                    }
                    PathVerb::LineTo(p) => {
                        let _ = write!(d, "L{:.2} {:.2}", p[0] - ox, p[1] - oy);
                    }
                    PathVerb::QuadTo(c, p) => {
                        let _ = write!(
                            d,
                            "Q{:.2} {:.2} {:.2} {:.2}",
                            c[0] - ox,
                            c[1] - oy,
                            p[0] - ox,
                            p[1] - oy
                        );
                    }
                    PathVerb::CurveTo(c1, c2, p) => {
                        let _ = write!(
                            d,
                            "C{:.2} {:.2} {:.2} {:.2} {:.2} {:.2}",
                            c1[0] - ox,
                            c1[1] - oy,
                            c2[0] - ox,
                            c2[1] - oy,
                            p[0] - ox,
                            p[1] - oy
                        );
                    }
                    PathVerb::Close => d.push('Z'),
                }
            }
            if !d.is_empty() {
                let color = rgba_to_hex(glyph.color_rgba);
                let opacity = alpha_attr("fill-opacity", glyph.color_rgba);
                let _ = writeln!(svg, "    <path d=\"{d}\" fill=\"{color}\"{opacity}/>");
            }
        }
        svg.push_str("  </g>\n");
    } else if !display.glyph_runs.is_empty() {
        svg.push_str("  <g id=\"glyphs\" stroke=\"none\">\n");
        for run in &display.glyph_runs {
            if !run.x.is_finite()
                || !run.y.is_finite()
                || !run.font_size_pt.is_finite()
                || run.font_size_pt <= 0.0
            {
                continue;
            }
            let family = match run.font_family {
                FontFamilyId::Arimo => "Arimo, Liberation Sans, STIX Two Math, sans-serif",
                FontFamilyId::StixTwoText => "STIX Two Text, STIX Two Math, serif",
                FontFamilyId::StixTwoMath => "STIX Two Math, serif",
                FontFamilyId::Inter => "Inter, STIX Two Math, sans-serif",
                FontFamilyId::JetBrainsMono => "JetBrains Mono, STIX Two Math, monospace",
            };
            let weight = if run.bold { "bold" } else { "normal" };
            let style = if run.italic { "italic" } else { "normal" };
            let color = rgba_to_hex(run.color_rgba);
            let opacity = alpha_attr("fill-opacity", run.color_rgba);
            let escaped = escape_xml(&run.text);
            let _ = writeln!(
                svg,
                "    <text x=\"{:.2}\" y=\"{:.2}\" font-family=\"{family}\" font-size=\"{:.2}\" font-weight=\"{weight}\" font-style=\"{style}\" fill=\"{color}\"{opacity}>{escaped}</text>",
                run.x - ox,
                run.y - oy,
                run.font_size_pt,
            );
        }
        svg.push_str("  </g>\n");
    }

    svg.push_str("</svg>\n");
    Ok(svg)
}

/// Extracts an embedded BondSmith [`SceneGraph`] from an SVG `<metadata>` block.
pub fn extract_scene_from_svg(svg: &str) -> Result<Option<SceneGraph>, RenderError> {
    let Some(open) = svg.find(SVG_SCENE_OPEN_TAG) else {
        return Ok(None);
    };
    let start = open + SVG_SCENE_OPEN_TAG.len();
    let Some(rel_end) = svg[start..].find(SVG_SCENE_CLOSE_TAG) else {
        return Err(RenderError::MetadataDecode(
            "unterminated <bondsmith:scene> tag in SVG metadata".to_owned(),
        ));
    };
    let payload = svg[start..start + rel_end].trim();
    if payload.starts_with('{') {
        let json = unescape_xml_text(payload);
        return Ok(Some(serde_json::from_str(&json)?));
    }
    // Legacy compact form (`zstd` + Base64), accepted for files written by earlier builds.
    Ok(Some(decode_scene_zstd_b64(payload)?))
}

/// Renders a crisp cached `.chem/preview.svg` guaranteed strictly `< 30 KB`
/// (`MAX_PREVIEW_SVG_BYTES`).
pub fn render_preview_svg(
    scene: &SceneGraph,
    style: &JournalStyle,
    fonts: &mut FontRegistry,
) -> Result<String, RenderError> {
    let display = compile_scene(scene, style, fonts, LayoutOptions::default())?;

    // First try full outlined vector preview (zero external font dependencies for QuickLook).
    let outlined = render_svg(
        &display,
        scene,
        &SvgOptions {
            outline_glyphs: true,
            embed_scene_metadata: false,
            background_white: true,
        },
    )?;
    if outlined.len() < MAX_PREVIEW_SVG_BYTES {
        return Ok(outlined);
    }

    // Second tier (very large molecules like Paclitaxel): compact `<text>` SVG without path bloat.
    let compact = render_svg(
        &display,
        scene,
        &SvgOptions {
            outline_glyphs: false,
            embed_scene_metadata: false,
            background_white: true,
        },
    )?;
    if compact.len() < MAX_PREVIEW_SVG_BYTES {
        return Ok(compact);
    }

    // Final guarantee for giant polymers/biomolecules.
    let fallback = scene.render_fallback_preview_svg();
    if fallback.len() < MAX_PREVIEW_SVG_BYTES {
        Ok(fallback)
    } else {
        Ok("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"80pt\" height=\"40pt\" viewBox=\"0 0 80 40\"><rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/></svg>\n".to_owned())
    }
}

fn write_lines_group(svg: &mut String, id: &str, lines: &[DisplayLine], ox: f32, oy: f32) {
    let valid_any = lines.iter().any(|line| {
        line.width_pt.is_finite()
            && line.width_pt > 0.0
            && line.x1.is_finite()
            && line.y1.is_finite()
            && line.x2.is_finite()
            && line.y2.is_finite()
    });
    if !valid_any {
        return;
    }
    let _ = writeln!(svg, "  <g id=\"{id}\" fill=\"none\" stroke-linejoin=\"round\">");
    for line in lines {
        if !line.width_pt.is_finite()
            || line.width_pt <= 0.0
            || !line.x1.is_finite()
            || !line.y1.is_finite()
            || !line.x2.is_finite()
            || !line.y2.is_finite()
        {
            continue;
        }
        let cap = match line.cap {
            LineCap::Round => "round",
            LineCap::Butt => "butt",
            LineCap::Square => "square",
        };
        let color = rgba_to_hex(line.color_rgba);
        let opacity = alpha_attr("stroke-opacity", line.color_rgba);
        let dash_attr = if line.dashed {
            " stroke-dasharray=\"2.4,1.8\""
        } else {
            ""
        };
        let _ = writeln!(
            svg,
            "    <line x1=\"{:.2}\" y1=\"{:.2}\" x2=\"{:.2}\" y2=\"{:.2}\" stroke=\"{color}\" stroke-width=\"{:.2}\" stroke-linecap=\"{cap}\"{opacity}{dash_attr}/>",
            line.x1 - ox,
            line.y1 - oy,
            line.x2 - ox,
            line.y2 - oy,
            line.width_pt,
        );
    }
    svg.push_str("  </g>\n");
}

fn write_polygons_group(
    svg: &mut String,
    id: &str,
    polygons: &[DisplayPolygon],
    ox: f32,
    oy: f32,
) {
    if polygons.is_empty() {
        return;
    }
    let _ = writeln!(svg, "  <g id=\"{id}\" stroke=\"none\">");
    for poly in polygons {
        if poly.points.len() < 3
            || !poly.points.iter().all(|p| p[0].is_finite() && p[1].is_finite())
        {
            continue;
        }
        let color = rgba_to_hex(poly.color_rgba);
        let opacity = alpha_attr("fill-opacity", poly.color_rgba);
        let mut pts = String::with_capacity(poly.points.len() * 12);
        for (i, p) in poly.points.iter().enumerate() {
            if i > 0 {
                pts.push(' ');
            }
            let _ = write!(pts, "{:.2},{:.2}", p[0] - ox, p[1] - oy);
        }
        let _ = writeln!(
            svg,
            "    <polygon points=\"{pts}\" fill=\"{color}\"{opacity}/>"
        );
    }
    svg.push_str("  </g>\n");
}

/// Emits ` <attr>="a"` when the RGBA alpha channel is not fully opaque (empty otherwise).
fn alpha_attr(attr: &str, rgba: u32) -> String {
    let a = rgba & 0xFF;
    if a == 0xFF {
        String::new()
    } else {
        format!(" {attr}=\"{:.3}\"", f64::from(a) / 255.0)
    }
}

fn rgba_to_hex(rgba: u32) -> String {
    let r = (rgba >> 24) & 0xFF;
    let g = (rgba >> 16) & 0xFF;
    let b = (rgba >> 8) & 0xFF;
    format!("#{r:02x}{g:02x}{b:02x}")
}

/// Returns `true` for characters forbidden by the XML 1.0 `Char` production
/// (C0 controls other than TAB/LF/CR, plus Unicode non-characters `U+FFFE` and `U+FFFF`).
#[inline]
fn is_xml10_illegal(ch: char) -> bool {
    matches!(
        ch as u32,
        0x00..=0x08 | 0x0B | 0x0C | 0x0E..=0x1F | 0xFFFE | 0xFFFF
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
            c if is_xml10_illegal(c) => {}
            other => out.push(other),
        }
    }
    out
}

fn escape_xml_text(input: &str) -> String {
    let mut out = String::with_capacity(input.len() + input.len() / 8);
    for ch in input.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            c if is_xml10_illegal(c) => {}
            other => out.push(other),
        }
    }
    out
}

fn unescape_xml_text(input: &str) -> String {
    input
        .replace("&lt;", "<")
        .replace("&gt;", ">")
        .replace("&quot;", "\"")
        .replace("&apos;", "'")
        .replace("&amp;", "&")
}

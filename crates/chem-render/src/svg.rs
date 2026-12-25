//! Standalone SVG 1.1/2.0 vector emitter (explicit `pt` dimensions + outlined `<path>` or
//! editable `<text>` glyphs + embedded `<metadata>` `SceneIR`) and `< 30 KB` `.chem/preview.svg`.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use chem_layout::{
    DisplayGlyphRun, DisplayLine, DisplayPolygon, DisplayScene, DisplayVectorPath, FontFamilyId,
    FontRegistry, GlyphOutline, LayoutOptions, LineCap, PathVerb, SemanticGroup, VectorPathLayer,
    compile_scene,
};
use chem_model::{JournalStyle, MAX_PREVIEW_SVG_BYTES, SceneGraph, to_canonical_json_string};

use crate::{ExportOptions, RenderError};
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

/// Renders `display` to a standalone SVG string using unified [`ExportOptions`].
pub fn render_svg_with_options(
    display: &DisplayScene,
    scene: &SceneGraph,
    options: ExportOptions,
) -> Result<String, RenderError> {
    render_svg(
        display,
        scene,
        &SvgOptions {
            outline_glyphs: options.outline_text,
            embed_scene_metadata: true,
            background_white: !options.transparent_bg,
        },
    )
}

/// Renders `display` to a standalone SVG string with explicit `pt` dimensions and `viewBox`.
pub fn render_svg(
    display: &DisplayScene,
    scene: &SceneGraph,
    options: &SvgOptions,
) -> Result<String, RenderError> {
    if options.outline_glyphs
        && display.glyph_runs.iter().any(|r| !r.text.trim().is_empty())
        && display.glyph_outlines.is_empty()
    {
        return Err(RenderError::Svg(
            "DisplayScene has glyph runs but no vector glyph outlines; recompile with include_glyph_outlines=true for outlined SVG export".to_owned(),
        ));
    }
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

    if !display.semantic_groups.is_empty() {
        for group in &display.semantic_groups {
            write_semantic_group(&mut svg, display, group, ox, oy, options.outline_glyphs);
        }
    } else {
        // Legacy / hand-built DisplayScene fallback: flat paint-order layers.
        write_polygons_group(&mut svg, "backdrop-fills", &display.backdrop_polygons, ox, oy);
        write_lines_group(&mut svg, "backdrop-strokes", &display.backdrop_lines, ox, oy);
        write_lines_group(&mut svg, "bonds", &display.lines, ox, oy);
        write_polygons_group(&mut svg, "fills", &display.polygons, ox, oy);

        if options.outline_glyphs {
            if !display.glyph_outlines.is_empty() {
                svg.push_str("  <g id=\"glyphs\" stroke=\"none\">\n");
                let all_idx: Vec<usize> = (0..display.glyph_outlines.len()).collect();
                write_grouped_glyph_outlines(&mut svg, &display.glyph_outlines, &all_idx, ox, oy);
                svg.push_str("  </g>\n");
            }
        } else if !display.glyph_runs.is_empty() {
            svg.push_str("  <g id=\"glyphs\" stroke=\"none\">\n");
            for run in &display.glyph_runs {
                write_glyph_run_elem(&mut svg, run, ox, oy);
            }
            svg.push_str("  </g>\n");
        }
    }

    svg.push_str("</svg>\n");
    Ok(svg)
}

/// Extracts an embedded BondSmith [`SceneGraph`] from an SVG `<metadata>` block.
///
/// Accepts double-quoted, single-quoted, or namespace-hoisted `<bondsmith:scene ...>` opening tags
/// so SVG files re-serialized by external vector editors round-trip cleanly.
pub fn extract_scene_from_svg(svg: &str) -> Result<Option<SceneGraph>, RenderError> {
    const TAG_PREFIX: &str = "<bondsmith:scene";
    let mut search_from = 0usize;
    let payload_start = loop {
        let Some(rel) = svg[search_from..].find(TAG_PREFIX) else {
            return Ok(None);
        };
        let tag_start = search_from + rel;
        let after_name = tag_start + TAG_PREFIX.len();
        let next_byte = svg.as_bytes().get(after_name).copied();
        if !matches!(next_byte, Some(b'>' | b'/' | b' ' | b'\t' | b'\r' | b'\n')) {
            search_from = after_name;
            continue;
        }
        // Scan to the end of the opening tag, respecting single/double quoted attribute values.
        let bytes = svg.as_bytes();
        let mut i = after_name;
        let mut quote: Option<u8> = None;
        let mut tag_end = None;
        while i < bytes.len() {
            let b = bytes[i];
            if let Some(q) = quote {
                if b == q {
                    quote = None;
                }
            } else if b == b'"' || b == b'\'' {
                quote = Some(b);
            } else if b == b'>' {
                tag_end = Some(i);
                break;
            }
            i += 1;
        }
        let Some(gt) = tag_end else {
            return Err(RenderError::MetadataDecode(
                "unterminated <bondsmith:scene> opening tag in SVG metadata".to_owned(),
            ));
        };
        // Self-closing `<bondsmith:scene .../>` carries no payload.
        if svg[after_name..gt].trim_end().ends_with('/') {
            return Ok(None);
        }
        break gt + 1;
    };

    let Some(rel_end) = svg[payload_start..].find(SVG_SCENE_CLOSE_TAG) else {
        return Err(RenderError::MetadataDecode(
            "unterminated <bondsmith:scene> tag in SVG metadata".to_owned(),
        ));
    };
    let payload = svg[payload_start..payload_start + rel_end].trim();
    const MAX_SVG_SCENE_METADATA_BYTES: usize = 32 * 1024 * 1024;
    if payload.len() > MAX_SVG_SCENE_METADATA_BYTES {
        return Err(RenderError::MetadataDecode(format!(
            "embedded SVG scene metadata exceeds {MAX_SVG_SCENE_METADATA_BYTES}-byte limit"
        )));
    }
    if payload.starts_with('{') || payload.starts_with("&#") {
        let json = unescape_xml_text(payload);
        if json.trim_start().starts_with('{') {
            let scene: SceneGraph = serde_json::from_str(&json)?;
            scene.validate().map_err(|e| {
                RenderError::MetadataDecode(format!("invalid embedded SVG scene: {e}"))
            })?;
            return Ok(Some(scene));
        }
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

fn write_semantic_group(
    svg: &mut String,
    display: &DisplayScene,
    group: &SemanticGroup,
    ox: f32,
    oy: f32,
    outline_glyphs: bool,
) {
    if group.is_empty() {
        return;
    }
    let gid = sanitize_svg_id(&group.id);
    let _ = writeln!(svg, "  <g id=\"{gid}\">");

    // 1. Backdrop fills & strokes: emit polygon/line backdrops (`RingFill`) BEFORE
    //    `VectorPathLayer::Backdrop` vector paths (`AtomBadge`, `RadicalLobe`, callouts,
    //    header bars, arcs, stamp fills) so ring fills never paint on top of atom badges
    //    or radical lobes.
    for &idx in &group.backdrop_polygon_indices {
        if let Some(poly) = display.backdrop_polygons.get(idx) {
            write_polygon_elem(svg, poly, ox, oy);
        }
    }
    for &idx in &group.backdrop_line_indices {
        if let Some(line) = display.backdrop_lines.get(idx) {
            write_line_elem(svg, line, ox, oy);
        }
    }
    for &idx in &group.vector_path_indices {
        if let Some(vp) = display.vector_paths.get(idx)
            && vp.layer == VectorPathLayer::Backdrop
        {
            write_vector_path_elem(svg, vp, ox, oy);
        }
    }

    // 2. Foreground lines, continuous front paths, and filled wedges/arrowheads.
    for &idx in &group.line_indices {
        if let Some(line) = display.lines.get(idx) {
            write_line_elem(svg, line, ox, oy);
        }
    }
    for &idx in &group.vector_path_indices {
        if let Some(vp) = display.vector_paths.get(idx)
            && vp.layer == VectorPathLayer::Front
        {
            write_vector_path_elem(svg, vp, ox, oy);
        }
    }
    for &idx in &group.polygon_indices {
        if let Some(poly) = display.polygons.get(idx) {
            write_polygon_elem(svg, poly, ox, oy);
        }
    }

    // 3. Text glyphs (compound outlined `<path>` per color, or editable `<text>`).
    if outline_glyphs {
        if !group.glyph_outline_indices.is_empty() {
            write_grouped_glyph_outlines(
                svg,
                &display.glyph_outlines,
                &group.glyph_outline_indices,
                ox,
                oy,
            );
        }
    } else {
        for &idx in &group.glyph_run_indices {
            if let Some(run) = display.glyph_runs.get(idx) {
                write_glyph_run_elem(svg, run, ox, oy);
            }
        }
    }

    svg.push_str("  </g>\n");
}

fn append_verbs_d(d: &mut String, verbs: &[PathVerb], ox: f32, oy: f32) {
    for &verb in verbs {
        match verb {
            PathVerb::MoveTo(p) => {
                if !p[0].is_finite() || !p[1].is_finite() {
                    continue;
                }
                let _ = write!(d, "M{:.2} {:.2}", p[0] - ox, p[1] - oy);
            }
            PathVerb::LineTo(p) => {
                if !p[0].is_finite() || !p[1].is_finite() {
                    continue;
                }
                let _ = write!(d, "L{:.2} {:.2}", p[0] - ox, p[1] - oy);
            }
            PathVerb::QuadTo(c, p) => {
                if ![c[0], c[1], p[0], p[1]].iter().all(|v| v.is_finite()) {
                    continue;
                }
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
                if ![c1[0], c1[1], c2[0], c2[1], p[0], p[1]]
                    .iter()
                    .all(|v| v.is_finite())
                {
                    continue;
                }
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
}

fn write_vector_path_elem(svg: &mut String, vp: &DisplayVectorPath, ox: f32, oy: f32) {
    if vp.verbs.is_empty() {
        return;
    }
    let mut d = String::with_capacity(vp.verbs.len() * 18);
    append_verbs_d(&mut d, &vp.verbs, ox, oy);
    if d.is_empty() {
        return;
    }
    let fill_attr = match vp.fill_rgba {
        Some(rgba) => {
            let color = rgba_to_hex(rgba);
            let opacity = alpha_attr("fill-opacity", rgba);
            format!(" fill=\"{color}\"{opacity}")
        }
        None => " fill=\"none\"".to_owned(),
    };
    let stroke_attr = match vp.stroke_rgba {
        Some(rgba) if vp.stroke_width_pt.is_finite() && vp.stroke_width_pt > 0.0 => {
            let color = rgba_to_hex(rgba);
            let opacity = alpha_attr("stroke-opacity", rgba);
            let cap = match vp.stroke_cap {
                LineCap::Round => "round",
                LineCap::Butt => "butt",
                LineCap::Square => "square",
            };
            let dash = if vp.dashed {
                " stroke-dasharray=\"2.4,1.8\""
            } else {
                ""
            };
            format!(
                " stroke=\"{color}\" stroke-width=\"{:.2}\" stroke-linecap=\"{cap}\" stroke-linejoin=\"round\"{opacity}{dash}",
                vp.stroke_width_pt
            )
        }
        _ => " stroke=\"none\"".to_owned(),
    };
    let _ = writeln!(svg, "    <path d=\"{d}\"{fill_attr}{stroke_attr}/>");
}

fn write_grouped_glyph_outlines(
    svg: &mut String,
    outlines: &[GlyphOutline],
    indices: &[usize],
    ox: f32,
    oy: f32,
) {
    // Combine outlined glyphs sharing the same RGBA color inside a semantic group into a
    // single compound `<path>` (preserving order of first appearance for each color).
    let mut order: Vec<u32> = Vec::new();
    let mut by_color: BTreeMap<u32, String> = BTreeMap::new();
    for &idx in indices {
        let Some(glyph) = outlines.get(idx) else {
            continue;
        };
        if glyph.verbs.is_empty() {
            continue;
        }
        let buf = by_color.entry(glyph.color_rgba).or_insert_with(|| {
            order.push(glyph.color_rgba);
            String::new()
        });
        append_verbs_d(buf, &glyph.verbs, ox, oy);
    }
    for rgba in order {
        if let Some(d) = by_color.get(&rgba)
            && !d.is_empty()
        {
            let color = rgba_to_hex(rgba);
            let opacity = alpha_attr("fill-opacity", rgba);
            let _ = writeln!(
                svg,
                "    <path d=\"{d}\" fill=\"{color}\" stroke=\"none\"{opacity}/>"
            );
        }
    }
}

fn write_glyph_run_elem(svg: &mut String, run: &DisplayGlyphRun, ox: f32, oy: f32) {
    if !run.x.is_finite()
        || !run.y.is_finite()
        || !run.font_size_pt.is_finite()
        || run.font_size_pt <= 0.0
    {
        return;
    }
    let family = match run.font_family {
        FontFamilyId::Arimo => "Arimo, 'Liberation Sans', sans-serif, 'STIX Two Math'",
        FontFamilyId::StixTwoText => "'STIX Two Text', serif, 'STIX Two Math'",
        FontFamilyId::StixTwoMath => "'STIX Two Math', serif",
        FontFamilyId::Inter => "Inter, system-ui, sans-serif, 'STIX Two Math'",
        FontFamilyId::JetBrainsMono => "'JetBrains Mono', ui-monospace, monospace, 'STIX Two Math'",
    };
    let weight = if run.bold { "bold" } else { "normal" };
    let style = if run.italic { "italic" } else { "normal" };
    let color = rgba_to_hex(run.color_rgba);
    let opacity = alpha_attr("fill-opacity", run.color_rgba);
    let escaped = escape_xml(&run.text);
    let _ = writeln!(
        svg,
        "    <text x=\"{:.2}\" y=\"{:.2}\" font-family=\"{family}\" font-size=\"{:.2}\" font-weight=\"{weight}\" font-style=\"{style}\" fill=\"{color}\" stroke=\"none\"{opacity} xml:space=\"preserve\">{escaped}</text>",
        run.x - ox,
        run.y - oy,
        run.font_size_pt,
    );
}

fn write_line_elem(svg: &mut String, line: &DisplayLine, ox: f32, oy: f32) {
    if !line.width_pt.is_finite()
        || line.width_pt <= 0.0
        || !line.x1.is_finite()
        || !line.y1.is_finite()
        || !line.x2.is_finite()
        || !line.y2.is_finite()
    {
        return;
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

fn write_polygon_elem(svg: &mut String, poly: &DisplayPolygon, ox: f32, oy: f32) {
    if poly.points.len() < 3
        || !poly.points.iter().all(|p| p[0].is_finite() && p[1].is_finite())
    {
        return;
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
        "    <polygon points=\"{pts}\" fill=\"{color}\" stroke=\"none\"{opacity}/>"
    );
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
        write_line_elem(svg, line, ox, oy);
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
        write_polygon_elem(svg, poly, ox, oy);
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

/// Normalizes a semantic `<g id="...">` attribute to `[A-Za-z0-9_.-]` so every group ID
/// survives `osi-core::svg_firewall::sanitize_svg` intact.
fn sanitize_svg_id(raw: &str) -> String {
    let mut out = String::with_capacity(raw.len().max(1));
    for ch in raw.chars() {
        if ch.is_ascii_alphanumeric() || matches!(ch, '_' | '-' | '.') {
            out.push(ch);
        } else {
            out.push('_');
        }
    }
    if out.is_empty() {
        out.push_str("group");
    }
    out
}

fn unescape_xml_text(input: &str) -> String {
    if !input.contains('&') {
        return input.to_owned();
    }
    // Bound entity lookahead to 12 bytes (all valid XML named/numeric entities are <= 10 bytes)
    // so worst-case complexity on adversarial `&&&&...&` input is strictly O(N).
    const MAX_XML_ENTITY_LEN: usize = 12;
    let mut out = String::with_capacity(input.len());
    let bytes = input.as_bytes();
    let mut i = 0usize;
    while i < bytes.len() {
        if bytes[i] == b'&' {
            let scan_end = (i + 1 + MAX_XML_ENTITY_LEN).min(bytes.len());
            if let Some(rel_semi) = bytes[i + 1..scan_end].iter().position(|&b| b == b';') {
                let ent = &input[i + 1..i + 1 + rel_semi];
                let decoded = match ent {
                    "lt" => Some('<'),
                    "gt" => Some('>'),
                    "quot" => Some('"'),
                    "apos" => Some('\''),
                    "amp" => Some('&'),
                    _ if ent.starts_with("#x") || ent.starts_with("#X") => {
                        u32::from_str_radix(&ent[2..], 16).ok().and_then(char::from_u32)
                    }
                    _ if ent.starts_with('#') => {
                        ent[1..].parse::<u32>().ok().and_then(char::from_u32)
                    }
                    _ => None,
                };
                if let Some(ch) = decoded {
                    out.push(ch);
                    i += rel_semi + 2;
                    continue;
                }
            }
        }
        let ch = input[i..].chars().next().expect("valid utf-8");
        out.push(ch);
        i += ch.len_utf8();
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use chem_layout::{DisplayGlyphRun, FontFamilyId, RectF, SemanticGroup, SemanticGroupKind};
    use chem_model::{AtomId, SceneAtom};

    fn empty_display(bounds: RectF) -> DisplayScene {
        DisplayScene {
            flags: 0,
            bounds,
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
        }
    }

    #[test]
    fn editable_svg_emits_xml_space_preserve_clean_font_stacks_and_no_text_when_outlined() {
        let mut scene = SceneGraph::default();
        scene.atoms.push(SceneAtom::new(AtomId(1), "O", 0.0, 0.0));

        let bounds = RectF {
            min_x: 0.0,
            min_y: 0.0,
            max_x: 100.0,
            max_y: 40.0,
        };
        let mut display = empty_display(bounds);
        for (i, fam) in [
            FontFamilyId::Arimo,
            FontFamilyId::Inter,
            FontFamilyId::JetBrainsMono,
        ]
        .into_iter()
        .enumerate()
        {
            display.glyph_runs.push(DisplayGlyphRun {
                text: "  OH  ".to_owned(),
                x: 10.0 + i as f32 * 20.0,
                y: 20.0,
                font_size_pt: 10.0,
                font_family: fam,
                bold: false,
                italic: false,
                color_rgba: 0x0000_00FF,
                ink_width_pt: 12.0,
            });
        }
        let mut group = SemanticGroup::new("text_1", SemanticGroupKind::TextBox);
        group.glyph_run_indices = vec![0, 1, 2];
        display.semantic_groups.push(group);

        let editable = render_svg(
            &display,
            &scene,
            &SvgOptions {
                outline_glyphs: false,
                embed_scene_metadata: true,
                background_white: false,
            },
        )
        .expect("editable SVG");

        assert_eq!(editable.matches("<text ").count(), 3);
        assert_eq!(editable.matches("xml:space=\"preserve\"").count(), 3);
        assert!(editable.contains("font-family=\"Arimo, 'Liberation Sans', sans-serif, 'STIX Two Math'\""));
        assert!(editable.contains("font-family=\"Inter, system-ui, sans-serif, 'STIX Two Math'\""));
        assert!(editable.contains("font-family=\"'JetBrains Mono', ui-monospace, monospace, 'STIX Two Math'\""));

        // Whitespace-only semantic group in outline_glyphs=true mode must NEVER emit <text>.
        let mut ws_display = empty_display(bounds);
        ws_display.glyph_runs.push(DisplayGlyphRun {
            text: "   ".to_owned(),
            x: 10.0,
            y: 20.0,
            font_size_pt: 10.0,
            font_family: FontFamilyId::Arimo,
            bold: false,
            italic: false,
            color_rgba: 0x0000_00FF,
            ink_width_pt: 4.0,
        });
        let mut ws_group = SemanticGroup::new("text_ws", SemanticGroupKind::TextBox);
        ws_group.glyph_run_indices = vec![0];
        ws_display.semantic_groups.push(ws_group);
        let outlined_ws = render_svg(
            &ws_display,
            &scene,
            &SvgOptions {
                outline_glyphs: true,
                embed_scene_metadata: false,
                background_white: false,
            },
        )
        .expect("outlined whitespace SVG");
        assert!(
            !outlined_ws.contains("<text"),
            "outline_glyphs=true must never fall through to <text>: {outlined_ws}"
        );
    }

    #[test]
    fn extract_scene_from_svg_handles_single_quotes_and_numeric_xml_entities() {
        let mut scene = SceneGraph::default();
        let mut a = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
        a.label_override = Some("A & B < C".to_owned());
        scene.atoms.push(a);

        let canonical = to_canonical_json_string(&scene).expect("json");
        // Replace `"` with numeric XML entities (`&#34;` / `&#x22;`) and `&` with `&amp;`.
        let encoded = canonical
            .trim_end()
            .replace('&', "&amp;")
            .replace('<', "&#60;")
            .replace('>', "&#x3E;")
            .replace('"', "&#34;");
        let svg_single_quoted = format!(
            "<svg xmlns='http://www.w3.org/2000/svg'><metadata><bondsmith:scene xmlns:bondsmith='https://bioforhumanity.org/bondsmith/scene/1'>{encoded}</bondsmith:scene></metadata></svg>"
        );
        let recovered = extract_scene_from_svg(&svg_single_quoted)
            .expect("parse single-quoted SVG metadata")
            .expect("scene present");
        assert_eq!(recovered, scene);

        // Ensure `&amp;lt;` is NOT double-unescaped to `<`.
        assert_eq!(unescape_xml_text("&amp;lt;&#65;&#x42;&#X43;"), "&lt;ABC");
    }
}

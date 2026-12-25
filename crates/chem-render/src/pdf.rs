//! Strict PDF 1.4 (`%PDF-1.4`) vector output via `krilla` ONLY.
//!
//! All text glyphs are emitted as vector paths from `chem-layout`'s `swash` outlines for 100%
//! font-independent fidelity in Keynote, Pages, Word, PowerPoint, Illustrator, and Affinity.

use chem_layout::{
    DisplayLine, DisplayPolygon, DisplayScene, DisplayVectorPath, LineCap, PathVerb,
    VectorPathLayer,
};
use chem_model::SceneGraph;
use krilla::color::rgb;
use krilla::configure::{ConfigurationBuilder, PdfVersion};
use krilla::geom::{PathBuilder, Size};
use krilla::metadata::Metadata;
use krilla::num::NormalizedF32;
use krilla::page::PageSettings;
use krilla::paint::{Fill, FillRule, LineCap as KrillaLineCap, LineJoin, Stroke, StrokeDash};
use krilla::surface::Surface;
use krilla::{Document, SerializeSettings};

use crate::{ExportOptions, RenderError};
use crate::metadata::{PDF_SCENE_MARKER, decode_scene_zstd_b64, encode_scene_zstd_b64};

/// Renders `display` to a strict **PDF 1.4** (`%PDF-1.4`) byte vector via `krilla` using
/// unified [`ExportOptions`].
pub fn render_pdf_with_options(
    display: &DisplayScene,
    scene: &SceneGraph,
    options: ExportOptions,
) -> Result<Vec<u8>, RenderError> {
    render_pdf_inner(display, scene, !options.transparent_bg)
}

/// Renders `display` to a strict **PDF 1.4** (`%PDF-1.4`) byte vector via `krilla`,
/// embedding zstd-compressed `SceneGraph` metadata for lossless paste-back recovery.
pub fn render_pdf_1_4(display: &DisplayScene, scene: &SceneGraph) -> Result<Vec<u8>, RenderError> {
    render_pdf_inner(display, scene, false)
}

fn render_pdf_inner(
    display: &DisplayScene,
    scene: &SceneGraph,
    background_white: bool,
) -> Result<Vec<u8>, RenderError> {
    if display.glyph_runs.iter().any(|r| !r.text.trim().is_empty())
        && display.glyph_outlines.is_empty()
    {
        return Err(RenderError::Pdf(
            "DisplayScene has glyph runs but no vector glyph outlines; recompile with include_glyph_outlines=true before PDF export".to_owned(),
        ));
    }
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

    let encoded_scene = encode_scene_zstd_b64(scene)?;
    let metadata = Metadata::new()
        .creator("BondSmith".to_owned())
        .producer("BondSmith chem-render (krilla PDF 1.4)".to_owned())
        .description(format!("{PDF_SCENE_MARKER}{encoded_scene}"));
    document.set_metadata(metadata);

    let b = display.bounds;
    if ![b.min_x, b.min_y, b.max_x, b.max_y]
        .iter()
        .all(|v| v.is_finite())
        || !b.width().is_finite()
        || !b.height().is_finite()
    {
        return Err(RenderError::Pdf(format!(
            "non-finite DisplayScene bounds: {b:?}"
        )));
    }
    let width = b.width().max(10.0);
    let height = b.height().max(10.0);
    let ox = b.min_x;
    let oy = b.min_y;

    let page_size = Size::from_wh(width, height)
        .ok_or_else(|| RenderError::Pdf(format!("invalid page dimensions {width}x{height}")))?;
    let page_settings = PageSettings::new(page_size);
    let mut page = document.start_page_with(page_settings);
    let mut surface = page.surface();

    if background_white {
        let mut pb = PathBuilder::new();
        pb.move_to(0.0, 0.0);
        pb.line_to(width, 0.0);
        pb.line_to(width, height);
        pb.line_to(0.0, height);
        pb.close();
        if let Some(bg_path) = pb.finish() {
            surface.set_stroke(None);
            surface.set_fill(Some(Fill {
                paint: rgb::Color::new(255, 255, 255).into(),
                opacity: NormalizedF32::ONE,
                rule: FillRule::NonZero,
            }));
            surface.draw_path(&bg_path);
        }
    }

    // Paint order: backdrop fills -> backdrop strokes -> backdrop vector paths (badges, radical
    // lobes, callouts, header bars, arcs, stamp fills) -> foreground lines -> foreground vector
    // paths (curved mechanism/fishhook arrows) -> wedge/arrowhead polygons -> glyphs (identical
    // to SVG / PNG / Canvas2D).
    fill_polygons(&mut surface, &display.backdrop_polygons, ox, oy);
    stroke_lines(&mut surface, &display.backdrop_lines, ox, oy);
    draw_vector_paths(&mut surface, &display.vector_paths, VectorPathLayer::Backdrop, ox, oy);
    stroke_lines(&mut surface, &display.lines, ox, oy);
    draw_vector_paths(&mut surface, &display.vector_paths, VectorPathLayer::Front, ox, oy);
    fill_polygons(&mut surface, &display.polygons, ox, oy);

    // 3. Fill all outlined vector glyphs (from `swash`).
    for glyph in &display.glyph_outlines {
        let mut pb = PathBuilder::new();
        for &verb in &glyph.verbs {
            match verb {
                PathVerb::MoveTo(p) => {
                    let (x, y) = (p[0] - ox, p[1] - oy);
                    if x.is_finite() && y.is_finite() {
                        pb.move_to(x, y);
                    }
                }
                PathVerb::LineTo(p) => {
                    let (x, y) = (p[0] - ox, p[1] - oy);
                    if x.is_finite() && y.is_finite() {
                        pb.line_to(x, y);
                    }
                }
                PathVerb::QuadTo(c, p) => {
                    let (cx, cy, px, py) = (c[0] - ox, c[1] - oy, p[0] - ox, p[1] - oy);
                    if [cx, cy, px, py].iter().all(|v| v.is_finite()) {
                        pb.quad_to(cx, cy, px, py);
                    }
                }
                PathVerb::CurveTo(c1, c2, p) => {
                    let (c1x, c1y, c2x, c2y, px, py) = (
                        c1[0] - ox,
                        c1[1] - oy,
                        c2[0] - ox,
                        c2[1] - oy,
                        p[0] - ox,
                        p[1] - oy,
                    );
                    if [c1x, c1y, c2x, c2y, px, py].iter().all(|v| v.is_finite()) {
                        pb.cubic_to(c1x, c1y, c2x, c2y, px, py);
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

    surface.finish();
    page.finish();

    let pdf_bytes = document
        .finish()
        .map_err(|e| RenderError::Pdf(format!("krilla finish failed: {e:?}")))?;

    if !pdf_bytes.starts_with(b"%PDF-1.4") {
        return Err(RenderError::Pdf(
            "krilla output did not start with `%PDF-1.4`".to_owned(),
        ));
    }

    Ok(pdf_bytes)
}

/// Recovers an embedded BondSmith [`SceneGraph`] from PDF metadata written by [`render_pdf_1_4`].
///
/// Tolerates ASCII whitespace/line wrapping inserted inside PDF XMP Base64 streams.
pub fn extract_scene_from_pdf(pdf_bytes: &[u8]) -> Result<Option<SceneGraph>, RenderError> {
    let needle = PDF_SCENE_MARKER.as_bytes();
    let Some(start) = pdf_bytes
        .windows(needle.len())
        .position(|w| w == needle)
    else {
        return Ok(None);
    };
    let payload_start = start + needle.len();
    const MAX_PDF_SCENE_B64_BYTES: usize = 16 * 1024 * 1024;
    let mut b64 = String::new();
    let mut idx = payload_start;
    while idx < pdf_bytes.len() {
        let b = pdf_bytes[idx];
        if b.is_ascii_alphanumeric() || matches!(b, b'+' | b'/' | b'=') {
            if b64.len() >= MAX_PDF_SCENE_B64_BYTES {
                return Err(RenderError::MetadataDecode(format!(
                    "embedded PDF scene Base64 payload exceeds {MAX_PDF_SCENE_B64_BYTES}-byte limit"
                )));
            }
            b64.push(b as char);
            idx += 1;
        } else if b.is_ascii_whitespace() {
            idx += 1;
        } else {
            break;
        }
    }
    if b64.is_empty() {
        return Ok(None);
    }
    Ok(Some(decode_scene_zstd_b64(&b64)?))
}

fn stroke_lines(surface: &mut Surface<'_>, lines: &[DisplayLine], ox: f32, oy: f32) {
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
        let mut pb = PathBuilder::new();
        pb.move_to(line.x1 - ox, line.y1 - oy);
        pb.line_to(line.x2 - ox, line.y2 - oy);
        let Some(path) = pb.finish() else {
            continue;
        };
        let (color, opacity) = rgba_to_krilla(line.color_rgba);
        let cap = match line.cap {
            LineCap::Round => KrillaLineCap::Round,
            LineCap::Butt => KrillaLineCap::Butt,
            LineCap::Square => KrillaLineCap::Square,
        };
        let dash = line.dashed.then(|| StrokeDash {
            array: vec![2.4, 1.8],
            offset: 0.0,
        });
        surface.set_fill(None);
        surface.set_stroke(Some(Stroke {
            paint: color.into(),
            width: line.width_pt,
            miter_limit: 4.0,
            line_cap: cap,
            line_join: LineJoin::Round,
            opacity,
            dash,
        }));
        surface.draw_path(&path);
    }
}

fn draw_vector_paths(
    surface: &mut Surface<'_>,
    paths: &[DisplayVectorPath],
    layer: VectorPathLayer,
    ox: f32,
    oy: f32,
) {
    for vp in paths {
        if vp.layer != layer || vp.verbs.is_empty() {
            continue;
        }
        let mut pb = PathBuilder::new();
        for &verb in &vp.verbs {
            match verb {
                PathVerb::MoveTo(p) => {
                    let (x, y) = (p[0] - ox, p[1] - oy);
                    if x.is_finite() && y.is_finite() {
                        pb.move_to(x, y);
                    }
                }
                PathVerb::LineTo(p) => {
                    let (x, y) = (p[0] - ox, p[1] - oy);
                    if x.is_finite() && y.is_finite() {
                        pb.line_to(x, y);
                    }
                }
                PathVerb::QuadTo(c, p) => {
                    let (cx, cy, px, py) = (c[0] - ox, c[1] - oy, p[0] - ox, p[1] - oy);
                    if [cx, cy, px, py].iter().all(|v| v.is_finite()) {
                        pb.quad_to(cx, cy, px, py);
                    }
                }
                PathVerb::CurveTo(c1, c2, p) => {
                    let (c1x, c1y, c2x, c2y, px, py) = (
                        c1[0] - ox,
                        c1[1] - oy,
                        c2[0] - ox,
                        c2[1] - oy,
                        p[0] - ox,
                        p[1] - oy,
                    );
                    if [c1x, c1y, c2x, c2y, px, py].iter().all(|v| v.is_finite()) {
                        pb.cubic_to(c1x, c1y, c2x, c2y, px, py);
                    }
                }
                PathVerb::Close => pb.close(),
            }
        }
        let Some(path) = pb.finish() else {
            continue;
        };
        if let Some(rgba) = vp.fill_rgba {
            let (color, opacity) = rgba_to_krilla(rgba);
            surface.set_stroke(None);
            surface.set_fill(Some(Fill {
                paint: color.into(),
                opacity,
                rule: FillRule::NonZero,
            }));
            surface.draw_path(&path);
        }
        if let Some(rgba) = vp.stroke_rgba
            && vp.stroke_width_pt.is_finite()
            && vp.stroke_width_pt > 0.0
        {
            let (color, opacity) = rgba_to_krilla(rgba);
            let cap = match vp.stroke_cap {
                LineCap::Round => KrillaLineCap::Round,
                LineCap::Butt => KrillaLineCap::Butt,
                LineCap::Square => KrillaLineCap::Square,
            };
            let dash = vp.dashed.then(|| StrokeDash {
                array: vec![2.4, 1.8],
                offset: 0.0,
            });
            surface.set_fill(None);
            surface.set_stroke(Some(Stroke {
                paint: color.into(),
                width: vp.stroke_width_pt,
                miter_limit: 4.0,
                line_cap: cap,
                line_join: LineJoin::Round,
                opacity,
                dash,
            }));
            surface.draw_path(&path);
        }
    }
}

fn fill_polygons(surface: &mut Surface<'_>, polygons: &[DisplayPolygon], ox: f32, oy: f32) {
    for poly in polygons {
        if poly.points.len() < 3
            || !poly
                .points
                .iter()
                .all(|p| (p[0] - ox).is_finite() && (p[1] - oy).is_finite())
        {
            continue;
        }
        let mut pb = PathBuilder::new();
        pb.move_to(poly.points[0][0] - ox, poly.points[0][1] - oy);
        for pt in &poly.points[1..] {
            pb.line_to(pt[0] - ox, pt[1] - oy);
        }
        pb.close();
        let Some(path) = pb.finish() else {
            continue;
        };
        let (color, opacity) = rgba_to_krilla(poly.color_rgba);
        surface.set_stroke(None);
        surface.set_fill(Some(Fill {
            paint: color.into(),
            opacity,
            rule: FillRule::NonZero,
        }));
        surface.draw_path(&path);
    }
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

#[cfg(test)]
mod tests {
    use super::*;
    use chem_layout::{GlyphOutline, RectF};
    use chem_model::{AtomId, SceneAtom};

    #[test]
    fn pdf_guards_non_finite_polygons_and_glyph_verbs_and_extracts_wrapped_xmp_base64() {
        let mut scene = SceneGraph::default();
        scene.atoms.push(SceneAtom::new(AtomId(1), "O", 0.0, 0.0));

        let mut display = DisplayScene {
            flags: 0,
            bounds: RectF {
                min_x: 0.0,
                min_y: 0.0,
                max_x: 60.0,
                max_y: 40.0,
            },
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
        };
        display.polygons.push(DisplayPolygon {
            points: vec![[0.0, 0.0], [f32::NAN, 10.0], [10.0, 10.0]],
            color_rgba: 0x0000_00FF,
        });
        display.glyph_outlines.push(GlyphOutline {
            verbs: vec![
                PathVerb::MoveTo([5.0, 5.0]),
                PathVerb::LineTo([f32::INFINITY, 10.0]),
                PathVerb::QuadTo([f32::NAN, 0.0], [15.0, 15.0]),
                PathVerb::CurveTo([1.0, 2.0], [3.0, f32::NEG_INFINITY], [20.0, 20.0]),
                PathVerb::LineTo([20.0, 5.0]),
                PathVerb::Close,
            ],
            color_rgba: 0x0000_00FF,
        });

        let pdf = render_pdf_1_4(&display, &scene).expect("PDF render with non-finite guards");
        assert!(pdf.starts_with(b"%PDF-1.4"));

        // Wrapped XMP Base64 with ASCII spaces and newlines recovers the exact SceneGraph.
        let b64 = encode_scene_zstd_b64(&scene).expect("encode");
        let wrapped: String = b64
            .as_bytes()
            .chunks(16)
            .map(|c| std::str::from_utf8(c).unwrap())
            .collect::<Vec<_>>()
            .join("\n    ");
        let fake_xmp = format!(
            "%PDF-1.4\n<rdf:li>{PDF_SCENE_MARKER}{wrapped}\n</rdf:li>\n%%EOF"
        );
        let recovered = extract_scene_from_pdf(fake_xmp.as_bytes())
            .expect("extract wrapped XMP base64")
            .expect("scene present");
        let canonical: SceneGraph =
            serde_json::from_str(&chem_model::to_canonical_json_string(&scene).unwrap()).unwrap();
        assert_eq!(recovered, canonical);
    }
}

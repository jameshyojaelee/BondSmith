//! Strict PDF 1.4 (`%PDF-1.4`) vector output via `krilla` ONLY.
//!
//! All text glyphs are emitted as vector paths from `chem-layout`'s `swash` outlines for 100%
//! font-independent fidelity in Keynote, Pages, Word, PowerPoint, Illustrator, and Affinity.

use chem_layout::{DisplayLine, DisplayPolygon, DisplayScene, LineCap, PathVerb};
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

use crate::RenderError;
use crate::metadata::{PDF_SCENE_MARKER, decode_scene_zstd_b64, encode_scene_zstd_b64};

/// Renders `display` to a strict **PDF 1.4** (`%PDF-1.4`) byte vector via `krilla`,
/// embedding zstd-compressed `SceneGraph` metadata for lossless paste-back recovery.
pub fn render_pdf_1_4(display: &DisplayScene, scene: &SceneGraph) -> Result<Vec<u8>, RenderError> {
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

    // Paint order: backdrop fills -> backdrop strokes -> bond lines -> wedge/arrowhead
    // polygons -> glyphs (identical to SVG / PNG / Canvas2D).
    fill_polygons(&mut surface, &display.backdrop_polygons, ox, oy);
    stroke_lines(&mut surface, &display.backdrop_lines, ox, oy);
    stroke_lines(&mut surface, &display.lines, ox, oy);
    fill_polygons(&mut surface, &display.polygons, ox, oy);

    // 3. Fill all outlined vector glyphs (from `swash`).
    for glyph in &display.glyph_outlines {
        let mut pb = PathBuilder::new();
        for &verb in &glyph.verbs {
            match verb {
                PathVerb::MoveTo(p) => pb.move_to(p[0] - ox, p[1] - oy),
                PathVerb::LineTo(p) => pb.line_to(p[0] - ox, p[1] - oy),
                PathVerb::QuadTo(c, p) => {
                    pb.quad_to(c[0] - ox, c[1] - oy, p[0] - ox, p[1] - oy);
                }
                PathVerb::CurveTo(c1, c2, p) => {
                    pb.cubic_to(
                        c1[0] - ox,
                        c1[1] - oy,
                        c2[0] - ox,
                        c2[1] - oy,
                        p[0] - ox,
                        p[1] - oy,
                    );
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
pub fn extract_scene_from_pdf(pdf_bytes: &[u8]) -> Result<Option<SceneGraph>, RenderError> {
    let needle = PDF_SCENE_MARKER.as_bytes();
    let Some(start) = pdf_bytes
        .windows(needle.len())
        .position(|w| w == needle)
    else {
        return Ok(None);
    };
    let payload_start = start + needle.len();
    let mut end = payload_start;
    while end < pdf_bytes.len() {
        let b = pdf_bytes[end];
        if b.is_ascii_alphanumeric() || matches!(b, b'+' | b'/' | b'=') {
            end += 1;
        } else {
            break;
        }
    }
    if end == payload_start {
        return Ok(None);
    }
    let b64 = std::str::from_utf8(&pdf_bytes[payload_start..end])
        .map_err(|e| RenderError::MetadataDecode(format!("invalid UTF-8 in PDF metadata: {e}")))?;
    Ok(Some(decode_scene_zstd_b64(b64)?))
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

fn fill_polygons(surface: &mut Surface<'_>, polygons: &[DisplayPolygon], ox: f32, oy: f32) {
    for poly in polygons {
        if poly.points.len() < 3 {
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

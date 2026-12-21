//! 600-DPI transparent PNG rasterizer via `resvg` + `tiny-skia`, injecting exact
//! `pHYs` (`23,622 px/m`, unit=meter) and zstd-compressed `iTXt` (`BioForHumanityChemScene`)
//! chunks.

use chem_layout::DisplayScene;
use chem_model::SceneGraph;
use resvg::tiny_skia::{Pixmap, Transform};
use resvg::usvg;

use crate::RenderError;
use crate::metadata::{PNG_SCENE_ITXT_KEYWORD, decode_scene_zstd_b64, encode_scene_zstd_b64};
use crate::svg::{SvgOptions, render_svg};

/// Exact PNG `pHYs` pixels-per-meter value for 600 DPI (`round(600 / 0.0254) = 23622`).
pub const DPI_600_PIXELS_PER_METER: u32 = 23_622;
/// Scale factor converting PostScript points (`1/72 in`) to 600-DPI pixels.
pub const SCALE_600_DPI_PER_PT: f32 = 600.0 / 72.0;
/// Hard pixel budget for PNG rasterization (`64 MP` ≈ 256 MB RGBA max, e.g. `8000x8000`).
pub const MAX_PNG_PIXELS: u64 = 64_000_000;
/// Hard single-axis pixel dimension cap for PNG rasterization.
pub const MAX_PNG_DIMENSION: u32 = 16_384;

const PNG_SIGNATURE: &[u8; 8] = b"\x89PNG\r\n\x1a\n";

/// Computes bounded `(px_w, px_h, effective_scale_px_per_pt, phys_pixels_per_meter)` for a
/// scene of size `(w_pt, h_pt)` in PostScript points.
///
/// For all normal figures whose 600-DPI raster fits within [`MAX_PNG_PIXELS`] and
/// [`MAX_PNG_DIMENSION`], returns exact 600 DPI (`pHYs = 23_622`). Oversized canvases are
/// scaled down proportionally so `px_w * px_h <= MAX_PNG_PIXELS` and both axes stay
/// `<= MAX_PNG_DIMENSION`, with a matching effective DPI written into `pHYs`.
fn compute_png_raster_plan(w_pt: f64, h_pt: f64) -> Result<(u32, u32, f32, u32), RenderError> {
    if !w_pt.is_finite() || !h_pt.is_finite() || w_pt <= 0.0 || h_pt <= 0.0 {
        return Err(RenderError::Png(format!(
            "non-finite or zero-size PNG bounds: {w_pt}x{h_pt} pt"
        )));
    }

    let scale_600 = f64::from(SCALE_600_DPI_PER_PT);
    let req_w = (w_pt * scale_600).ceil().max(1.0);
    let req_h = (h_pt * scale_600).ceil().max(1.0);

    if req_w <= f64::from(MAX_PNG_DIMENSION) && req_h <= f64::from(MAX_PNG_DIMENSION) {
        let pw = req_w as u64;
        let ph = req_h as u64;
        if pw.saturating_mul(ph) <= MAX_PNG_PIXELS {
            return Ok((
                pw as u32,
                ph as u32,
                SCALE_600_DPI_PER_PT,
                DPI_600_PIXELS_PER_METER,
            ));
        }
    }

    let area_pt2 = w_pt * h_pt;
    if !area_pt2.is_finite() || area_pt2 <= 0.0 {
        return Err(RenderError::Png(format!(
            "PNG bounds area overflow: {w_pt}x{h_pt} pt"
        )));
    }

    let max_scale_dim =
        (f64::from(MAX_PNG_DIMENSION) / w_pt).min(f64::from(MAX_PNG_DIMENSION) / h_pt);
    let max_scale_area = (MAX_PNG_PIXELS as f64 / area_pt2).sqrt();
    let base_scale = scale_600.min(max_scale_dim).min(max_scale_area);
    if !base_scale.is_finite() || base_scale <= 0.0 {
        return Err(RenderError::Png(format!(
            "unable to compute positive PNG raster scale for {w_pt}x{h_pt} pt"
        )));
    }

    let mut px_w = ((w_pt * base_scale).floor().max(1.0) as u64).min(u64::from(MAX_PNG_DIMENSION));
    let mut px_h = ((h_pt * base_scale).floor().max(1.0) as u64).min(u64::from(MAX_PNG_DIMENSION));
    while px_w.saturating_mul(px_h) > MAX_PNG_PIXELS {
        if px_w >= px_h && px_w > 1 {
            px_w -= 1;
        } else if px_h > 1 {
            px_h -= 1;
        } else {
            break;
        }
    }

    let eff_scale = (px_w as f64 / w_pt).min(px_h as f64 / h_pt).min(scale_600);
    let eff_scale_f32 = eff_scale as f32;
    if !eff_scale.is_finite() || !eff_scale_f32.is_finite() || eff_scale_f32 <= 0.0 {
        return Err(RenderError::Png(format!(
            "effective PNG raster scale underflowed for {w_pt}x{h_pt} pt"
        )));
    }

    let eff_dpi = eff_scale * 72.0;
    let phys_ppm = (eff_dpi / 0.0254).round().clamp(1.0, f64::from(u32::MAX)) as u32;
    Ok((px_w as u32, px_h as u32, eff_scale_f32, phys_ppm))
}

/// Renders `display` to a 600-DPI PNG via `resvg` + `tiny-skia`, injecting matching `pHYs`
/// (`23622, 23622, 1` at 600 DPI, or the proportionally scaled effective DPI if the canvas
/// exceeds [`MAX_PNG_PIXELS`] or [`MAX_PNG_DIMENSION`]) and `iTXt` (`BioForHumanityChemScene`,
/// zstd+base64 `SceneGraph`) chunks.
pub fn render_png_600dpi(
    display: &DisplayScene,
    scene: &SceneGraph,
) -> Result<Vec<u8>, RenderError> {
    let b = display.bounds;
    if ![b.min_x, b.min_y, b.max_x, b.max_y]
        .iter()
        .all(|v| v.is_finite())
        || !b.width().is_finite()
        || !b.height().is_finite()
        || b.width() <= 0.0
        || b.height() <= 0.0
    {
        return Err(RenderError::Png(format!(
            "non-finite or zero-size DisplayScene bounds: {b:?}"
        )));
    }

    let svg_str = render_svg(
        display,
        scene,
        &SvgOptions {
            outline_glyphs: true,
            embed_scene_metadata: false,
            background_white: false,
        },
    )?;

    // usvg converts absolute units with `Options::dpi` (default 96). Our SVG sizes are in `pt`,
    // so 72 DPI makes 1 pt == 1 tree px and the 600/72 transform yields true 600-DPI pixels
    // (at 96 DPI the output would be ~800 DPI while `pHYs` claims 600).
    let usvg_options = usvg::Options {
        dpi: 72.0,
        ..usvg::Options::default()
    };
    let tree = usvg::Tree::from_str(&svg_str, &usvg_options, &usvg::Resolvers::default())
        .map_err(|e| RenderError::Png(format!("usvg parse error: {e}")))?;

    let size = tree.size();
    let (px_w, px_h, eff_scale, phys_ppm) =
        compute_png_raster_plan(f64::from(size.width()), f64::from(size.height()))?;

    let mut pixmap = Pixmap::new(px_w, px_h).ok_or_else(|| {
        RenderError::Png(format!("failed to allocate {px_w}x{px_h} tiny-skia pixmap"))
    })?;
    let transform = Transform::from_scale(eff_scale, eff_scale);
    resvg::render(&tree, transform, &mut pixmap.as_mut());

    let raw_png = pixmap
        .encode_png()
        .map_err(|e| RenderError::Png(format!("tiny-skia PNG encode failed: {e}")))?;

    let encoded_scene = encode_scene_zstd_b64(scene)?;
    inject_phys_and_itxt(&raw_png, phys_ppm, &encoded_scene)
}

/// Reads the PNG `pHYs` chunk `(x_pixels_per_unit, y_pixels_per_unit, unit_specifier)`.
/// For 600-DPI physical sizing, expects `Some((23622, 23622, 1))`.
pub fn read_png_phys_dpi(png: &[u8]) -> Result<Option<(u32, u32, u8)>, RenderError> {
    for (chunk_type, data) in iter_png_chunks(png)? {
        if chunk_type == b"pHYs" {
            if data.len() != 9 {
                return Err(RenderError::Png(format!(
                    "malformed pHYs chunk length {}",
                    data.len()
                )));
            }
            let x = u32::from_be_bytes(data[0..4].try_into().expect("4 bytes"));
            let y = u32::from_be_bytes(data[4..8].try_into().expect("4 bytes"));
            let unit = data[8];
            return Ok(Some((x, y, unit)));
        }
    }
    Ok(None)
}

/// Extracts and decodes the embedded BondSmith [`SceneGraph`] from a PNG `iTXt` chunk with
/// keyword `BioForHumanityChemScene`.
pub fn extract_scene_from_png(png: &[u8]) -> Result<Option<SceneGraph>, RenderError> {
    let keyword_bytes = PNG_SCENE_ITXT_KEYWORD.as_bytes();
    for (chunk_type, data) in iter_png_chunks(png)? {
        if chunk_type != b"iTXt" {
            continue;
        }
        let Some(nul1) = data.iter().position(|&b| b == 0) else {
            continue;
        };
        if &data[..nul1] != keyword_bytes {
            continue;
        }
        // iTXt layout after keyword + NUL:
        // [comp_flag:1][comp_method:1][lang_tag...][0][translated_kw...][0][utf8_text...]
        if nul1 + 3 > data.len() {
            return Err(RenderError::MetadataDecode("truncated iTXt chunk".to_owned()));
        }
        let rest = &data[nul1 + 3..];
        let Some(nul2) = rest.iter().position(|&b| b == 0) else {
            return Err(RenderError::MetadataDecode("malformed iTXt language tag".to_owned()));
        };
        let after_lang = &rest[nul2 + 1..];
        let Some(nul3) = after_lang.iter().position(|&b| b == 0) else {
            return Err(RenderError::MetadataDecode(
                "malformed iTXt translated keyword".to_owned(),
            ));
        };
        let text_bytes = &after_lang[nul3 + 1..];
        let text = std::str::from_utf8(text_bytes)
            .map_err(|e| RenderError::MetadataDecode(format!("invalid UTF-8 in iTXt: {e}")))?;
        return Ok(Some(decode_scene_zstd_b64(text)?));
    }
    Ok(None)
}

fn build_png_chunk(chunk_type: &[u8; 4], data: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(12 + data.len());
    out.extend_from_slice(&(data.len() as u32).to_be_bytes());
    out.extend_from_slice(chunk_type);
    out.extend_from_slice(data);

    let mut hasher = crc32fast::Hasher::new();
    hasher.update(chunk_type);
    hasher.update(data);
    out.extend_from_slice(&hasher.finalize().to_be_bytes());
    out
}

fn inject_phys_and_itxt(
    raw_png: &[u8],
    ppm: u32,
    encoded_scene_b64: &str,
) -> Result<Vec<u8>, RenderError> {
    if raw_png.len() < 33 || &raw_png[..8] != PNG_SIGNATURE {
        return Err(RenderError::Png("invalid PNG signature".to_owned()));
    }
    let ihdr_len = u32::from_be_bytes(raw_png[8..12].try_into().expect("4 bytes")) as usize;
    if &raw_png[12..16] != b"IHDR" {
        return Err(RenderError::Png("first PNG chunk is not IHDR".to_owned()));
    }
    let after_ihdr = 8 + 12 + ihdr_len;
    if after_ihdr > raw_png.len() {
        return Err(RenderError::Png("truncated IHDR chunk".to_owned()));
    }

    // Build `pHYs` chunk: X ppm, Y ppm, unit = 1 (meter).
    let mut phys_data = Vec::with_capacity(9);
    phys_data.extend_from_slice(&ppm.to_be_bytes());
    phys_data.extend_from_slice(&ppm.to_be_bytes());
    phys_data.push(1u8);
    let phys_chunk = build_png_chunk(b"pHYs", &phys_data);

    // Build `iTXt` chunk: keyword + NUL + 0 + 0 + NUL + NUL + payload.
    let mut itxt_data = Vec::with_capacity(PNG_SCENE_ITXT_KEYWORD.len() + 5 + encoded_scene_b64.len());
    itxt_data.extend_from_slice(PNG_SCENE_ITXT_KEYWORD.as_bytes());
    itxt_data.push(0); // NUL terminator for keyword
    itxt_data.push(0); // compression flag = 0 (payload itself is zstd+base64 UTF-8)
    itxt_data.push(0); // compression method = 0
    itxt_data.push(0); // empty language tag NUL
    itxt_data.push(0); // empty translated keyword NUL
    itxt_data.extend_from_slice(encoded_scene_b64.as_bytes());
    let itxt_chunk = build_png_chunk(b"iTXt", &itxt_data);

    let mut out = Vec::with_capacity(raw_png.len() + phys_chunk.len() + itxt_chunk.len());
    out.extend_from_slice(&raw_png[..after_ihdr]);
    out.extend_from_slice(&phys_chunk);
    out.extend_from_slice(&itxt_chunk);

    // Copy remaining chunks (stripping any pre-existing `pHYs` so there is never a duplicate).
    let mut pos = after_ihdr;
    while pos + 12 <= raw_png.len() {
        let len = u32::from_be_bytes(raw_png[pos..pos + 4].try_into().expect("4 bytes")) as usize;
        let chunk_end = pos + 12 + len;
        if chunk_end > raw_png.len() {
            return Err(RenderError::Png("truncated PNG chunk while copying".to_owned()));
        }
        if &raw_png[pos + 4..pos + 8] != b"pHYs" {
            out.extend_from_slice(&raw_png[pos..chunk_end]);
        }
        pos = chunk_end;
    }

    Ok(out)
}

type PngChunk<'a> = (&'a [u8], &'a [u8]);

fn iter_png_chunks(png: &[u8]) -> Result<Vec<PngChunk<'_>>, RenderError> {
    if png.len() < 8 || &png[..8] != PNG_SIGNATURE {
        return Err(RenderError::Png("invalid PNG signature".to_owned()));
    }
    let mut chunks = Vec::new();
    let mut pos = 8usize;
    while pos + 12 <= png.len() {
        let len = u32::from_be_bytes(png[pos..pos + 4].try_into().expect("4 bytes")) as usize;
        let ctype = &png[pos + 4..pos + 8];
        let data_start = pos + 8;
        let data_end = data_start + len;
        let crc_end = data_end + 4;
        if crc_end > png.len() {
            return Err(RenderError::Png("truncated PNG chunk".to_owned()));
        }
        let data = &png[data_start..data_end];
        let expected_crc = u32::from_be_bytes(png[data_end..crc_end].try_into().expect("4 bytes"));
        let mut hasher = crc32fast::Hasher::new();
        hasher.update(ctype);
        hasher.update(data);
        if hasher.finalize() != expected_crc {
            return Err(RenderError::Png("PNG chunk CRC mismatch".to_owned()));
        }
        chunks.push((ctype, data));
        pos = crc_end;
        if ctype == b"IEND" {
            break;
        }
    }
    Ok(chunks)
}

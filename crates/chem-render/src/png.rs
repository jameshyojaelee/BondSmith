//! 600-DPI transparent PNG rasterizer via `resvg` + `tiny-skia`, injecting exact
//! `pHYs` (`23,622 px/m`, unit=meter) and zstd-compressed `iTXt` (`BioForHumanityChemScene`)
//! chunks.

use std::io::Read as _;

use chem_layout::DisplayScene;
use chem_model::SceneGraph;
use flate2::read::ZlibDecoder;
use resvg::tiny_skia::{Pixmap, Transform};
use resvg::usvg;

use crate::{ExportOptions, RenderError};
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
/// Upper bound on zlib-inflated PNG `iTXt` payload bytes (decompression-bomb guard).
const MAX_ZLIB_ITXT_BYTES: u64 = 64 * 1024 * 1024;

/// Computes bounded `(px_w, px_h, effective_scale_px_per_pt, phys_pixels_per_meter)` for a
/// scene of size `(w_pt, h_pt)` in PostScript points.
///
/// For all normal figures whose 600-DPI raster fits within [`MAX_PNG_PIXELS`] and
/// [`MAX_PNG_DIMENSION`], returns exact 600 DPI (`pHYs = 23_622`). Oversized canvases are
/// scaled down proportionally so `px_w * px_h <= MAX_PNG_PIXELS` and both axes stay
/// `<= MAX_PNG_DIMENSION`, with a matching effective DPI written into `pHYs`.
fn compute_png_raster_plan(
    w_pt: f64,
    h_pt: f64,
    target_dpi: u32,
) -> Result<(u32, u32, f32, u32), RenderError> {
    if !w_pt.is_finite() || !h_pt.is_finite() || w_pt <= 0.0 || h_pt <= 0.0 {
        return Err(RenderError::Png(format!(
            "non-finite or zero-size PNG bounds: {w_pt}x{h_pt} pt"
        )));
    }

    let dpi = if target_dpi == 0 { 600 } else { target_dpi };
    let scale_target = f64::from(dpi) / 72.0;
    let ppm_target = if dpi == 600 {
        DPI_600_PIXELS_PER_METER
    } else {
        (f64::from(dpi) / 0.0254).round().clamp(1.0, f64::from(u32::MAX)) as u32
    };
    let req_w = (w_pt * scale_target).ceil().max(1.0);
    let req_h = (h_pt * scale_target).ceil().max(1.0);

    if req_w <= f64::from(MAX_PNG_DIMENSION) && req_h <= f64::from(MAX_PNG_DIMENSION) {
        let pw = req_w as u64;
        let ph = req_h as u64;
        if pw.saturating_mul(ph) <= MAX_PNG_PIXELS {
            return Ok((pw as u32, ph as u32, scale_target as f32, ppm_target));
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
    let base_scale = scale_target.min(max_scale_dim).min(max_scale_area);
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

    let eff_scale = (px_w as f64 / w_pt)
        .min(px_h as f64 / h_pt)
        .min(scale_target);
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

/// Renders `display` to a PNG using unified [`ExportOptions`] (configurable DPI and optional
/// opaque white vs transparent background), injecting matching `pHYs` and `iTXt` chunks.
pub fn render_png_with_options(
    display: &DisplayScene,
    scene: &SceneGraph,
    options: ExportOptions,
) -> Result<Vec<u8>, RenderError> {
    render_png_inner(display, scene, options.dpi, !options.transparent_bg)
}

/// Renders `display` to a 600-DPI PNG via `resvg` + `tiny-skia`, injecting matching `pHYs`
/// (`23622, 23622, 1` at 600 DPI, or the proportionally scaled effective DPI if the canvas
/// exceeds [`MAX_PNG_PIXELS`] or [`MAX_PNG_DIMENSION`]) and `iTXt` (`BioForHumanityChemScene`,
/// zstd+base64 `SceneGraph`) chunks.
pub fn render_png_600dpi(
    display: &DisplayScene,
    scene: &SceneGraph,
) -> Result<Vec<u8>, RenderError> {
    render_png_inner(display, scene, 600, false)
}

fn render_png_inner(
    display: &DisplayScene,
    scene: &SceneGraph,
    dpi: u32,
    background_white: bool,
) -> Result<Vec<u8>, RenderError> {
    if display.glyph_runs.iter().any(|r| !r.text.trim().is_empty())
        && display.glyph_outlines.is_empty()
    {
        return Err(RenderError::Png(
            "DisplayScene has glyph runs but no vector glyph outlines; recompile with include_glyph_outlines=true before PNG export".to_owned(),
        ));
    }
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
            background_white,
        },
    )?;

    // usvg converts absolute units with `Options::dpi` (default 96). Our SVG sizes are in `pt`,
    // so 72 DPI makes 1 pt == 1 tree px and the dpi/72 transform yields exact target-DPI pixels.
    let usvg_options = usvg::Options {
        dpi: 72.0,
        ..usvg::Options::default()
    };
    let tree = usvg::Tree::from_str(&svg_str, &usvg_options, &usvg::Resolvers::default())
        .map_err(|e| RenderError::Png(format!("usvg parse error: {e}")))?;

    let size = tree.size();
    let (px_w, px_h, eff_scale, phys_ppm) =
        compute_png_raster_plan(f64::from(size.width()), f64::from(size.height()), dpi)?;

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
    for (chunk_type, data) in iter_png_chunks(png, None)? {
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
///
/// Supports both uncompressed (`comp_flag == 0`) and zlib-compressed (`comp_flag == 1`) `iTXt`
/// chunks and skips CRC verification on non-`iTXt` chunks so third-party photos with quirky
/// auxiliary chunks never break metadata scanning.
pub fn extract_scene_from_png(png: &[u8]) -> Result<Option<SceneGraph>, RenderError> {
    let keyword_bytes = PNG_SCENE_ITXT_KEYWORD.as_bytes();
    for (chunk_type, data) in iter_png_chunks(png, Some(b"iTXt"))? {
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
        let comp_flag = data[nul1 + 1];
        let comp_method = data[nul1 + 2];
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
        let raw_text_bytes = &after_lang[nul3 + 1..];
        let decompressed: Vec<u8>;
        let text_bytes: &[u8] = match comp_flag {
            0 => raw_text_bytes,
            1 => {
                if comp_method != 0 {
                    return Err(RenderError::MetadataDecode(format!(
                        "unsupported PNG iTXt compression method {comp_method}"
                    )));
                }
                let mut decoder = ZlibDecoder::new(raw_text_bytes);
                let mut buf = Vec::new();
                (&mut decoder)
                    .take(MAX_ZLIB_ITXT_BYTES + 1)
                    .read_to_end(&mut buf)
                    .map_err(|e| {
                        RenderError::MetadataDecode(format!("PNG iTXt zlib inflate failed: {e}"))
                    })?;
                if buf.len() as u64 > MAX_ZLIB_ITXT_BYTES {
                    return Err(RenderError::MetadataDecode(format!(
                        "PNG iTXt zlib payload exceeds {MAX_ZLIB_ITXT_BYTES}-byte limit"
                    )));
                }
                decompressed = buf;
                &decompressed
            }
            other => {
                return Err(RenderError::MetadataDecode(format!(
                    "unsupported PNG iTXt compression flag {other}"
                )));
            }
        };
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

fn iter_png_chunks<'a>(
    png: &'a [u8],
    verify_crc_only_for: Option<&[u8; 4]>,
) -> Result<Vec<PngChunk<'a>>, RenderError> {
    if png.len() < 8 || &png[..8] != PNG_SIGNATURE {
        return Err(RenderError::Png("invalid PNG signature".to_owned()));
    }
    let mut chunks = Vec::new();
    let mut pos = 8usize;
    while pos + 12 <= png.len() {
        let len = u32::from_be_bytes(png[pos..pos + 4].try_into().expect("4 bytes")) as usize;
        let ctype = &png[pos + 4..pos + 8];
        let data_start = pos + 8;
        let data_end = data_start
            .checked_add(len)
            .ok_or_else(|| RenderError::Png("PNG chunk length overflow".to_owned()))?;
        let crc_end = data_end
            .checked_add(4)
            .ok_or_else(|| RenderError::Png("PNG chunk length overflow".to_owned()))?;
        if crc_end > png.len() {
            return Err(RenderError::Png("truncated PNG chunk".to_owned()));
        }
        let data = &png[data_start..data_end];
        let should_verify_crc = verify_crc_only_for.is_none_or(|target| ctype == target);
        if should_verify_crc {
            let expected_crc =
                u32::from_be_bytes(png[data_end..crc_end].try_into().expect("4 bytes"));
            let mut hasher = crc32fast::Hasher::new();
            hasher.update(ctype);
            hasher.update(data);
            if hasher.finalize() != expected_crc {
                return Err(RenderError::Png("PNG chunk CRC mismatch".to_owned()));
            }
        }
        chunks.push((ctype, data));
        pos = crc_end;
        if ctype == b"IEND" {
            break;
        }
    }
    Ok(chunks)
}

#[cfg(test)]
mod tests {
    use super::*;
    use chem_model::{AtomId, SceneAtom};
    use flate2::Compression;
    use flate2::write::ZlibEncoder;
    use std::io::Write as _;

    #[test]
    fn extract_scene_from_png_supports_zlib_compressed_itxt_and_skips_non_itxt_crc() {
        let mut scene = SceneGraph::default();
        scene.atoms.push(SceneAtom::new(AtomId(1), "N", 0.0, 0.0));
        let encoded_b64 = encode_scene_zstd_b64(&scene).expect("encode scene");

        // Build zlib-compressed iTXt payload (comp_flag = 1, comp_method = 0).
        let mut zlib_enc = ZlibEncoder::new(Vec::new(), Compression::default());
        zlib_enc
            .write_all(encoded_b64.as_bytes())
            .expect("zlib write");
        let zlib_payload = zlib_enc.finish().expect("zlib finish");

        let mut itxt_data = Vec::new();
        itxt_data.extend_from_slice(PNG_SCENE_ITXT_KEYWORD.as_bytes());
        itxt_data.push(0); // keyword NUL
        itxt_data.push(1); // comp_flag = 1 (zlib compressed)
        itxt_data.push(0); // comp_method = 0 (deflate/zlib)
        itxt_data.push(0); // language tag NUL
        itxt_data.push(0); // translated keyword NUL
        itxt_data.extend_from_slice(&zlib_payload);

        // Assemble minimal PNG with a corrupted CRC on a non-iTXt `tEXt` chunk + valid zlib iTXt.
        let mut png = Vec::new();
        png.extend_from_slice(PNG_SIGNATURE);
        let ihdr_data = [0u8; 13];
        png.extend_from_slice(&build_png_chunk(b"IHDR", &ihdr_data));

        let mut bad_text_chunk = build_png_chunk(b"tEXt", b"Comment\0photo");
        // Deliberately corrupt the CRC of the non-iTXt chunk.
        let last = bad_text_chunk.len() - 1;
        bad_text_chunk[last] ^= 0xFF;
        png.extend_from_slice(&bad_text_chunk);

        png.extend_from_slice(&build_png_chunk(b"iTXt", &itxt_data));
        png.extend_from_slice(&build_png_chunk(b"IEND", &[]));

        let recovered = extract_scene_from_png(&png)
            .expect("extract zlib iTXt despite non-iTXt bad CRC")
            .expect("scene present");
        let canonical: SceneGraph =
            serde_json::from_str(&chem_model::to_canonical_json_string(&scene).unwrap()).unwrap();
        assert_eq!(recovered, canonical);

        // Photo with corrupted non-iTXt CRC and NO iTXt chunk returns Ok(None), not Err.
        let mut photo_no_meta = Vec::new();
        photo_no_meta.extend_from_slice(PNG_SIGNATURE);
        photo_no_meta.extend_from_slice(&build_png_chunk(b"IHDR", &ihdr_data));
        photo_no_meta.extend_from_slice(&bad_text_chunk);
        photo_no_meta.extend_from_slice(&build_png_chunk(b"IEND", &[]));
        assert_eq!(extract_scene_from_png(&photo_no_meta).expect("scan photo"), None);
    }
}

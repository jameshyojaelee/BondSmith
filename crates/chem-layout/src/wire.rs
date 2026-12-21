//! Tier-2 Binary `BSDS` Wire Encoder & Decoder matching
//! `apps/desktop/src-tauri/src/ipc_wire.rs` byte-for-byte.
//!
//! `BSDS v2` layout (all little-endian):
//! - 48-byte header identical to v1 (`magic`, `version = 2`, counts, string-table size, flags, bounds)
//! - v1 body: lines (28 B each), polygons (`u32 count` + `u32 rgba` + `count * 8 B`),
//!   glyph runs (32 B each), hit entries (44 B each), UTF-8 string table
//! - v2 trailer: `num_backdrop_polys: u32` + backdrop polygons (same layout as polygons),
//!   then `num_backdrop_lines: u32` + backdrop lines (same 28-byte layout as lines)
//!
//! The decoder accepts both v1 (no trailer, backdrop vectors empty) and v2.

use thiserror::Error;

use crate::display::{
    DisplayGlyphRun, DisplayLine, DisplayPolygon, DisplayScene, FontFamilyId, HitEntry, HitKind,
    LineCap,
};
use crate::geom::RectF;

/// FourCC magic `'B','S','D','S'` (`0x4253_4453`).
pub const BSDS_MAGIC: u32 = 0x4253_4453;
/// Current wire format version written by [`encode_bsds_binary`] (`2`).
pub const BSDS_VERSION: u32 = 2;
/// Legacy wire format version still accepted by [`decode_bsds_binary`] (`1`).
pub const BSDS_VERSION_V1: u32 = 1;
/// Size of one encoded line record in bytes (`x1, y1, x2, y2, width, rgba, cap|flags`).
pub const BSDS_LINE_BYTES: usize = 28;
/// Fixed little-endian header size in bytes (`12 * 4 = 48`).
pub const BSDS_HEADER_BYTES: usize = 48;

/// Errors returned while decoding a `BSDS` binary buffer.
#[derive(Debug, Error, PartialEq, Eq)]
pub enum WireError {
    #[error("buffer too short: expected at least {expected} bytes, got {actual}")]
    Truncated { expected: usize, actual: usize },
    #[error("invalid magic: expected 0x{expected:08X}, got 0x{actual:08X}")]
    InvalidMagic { expected: u32, actual: u32 },
    #[error("unsupported wire version: {0}")]
    UnsupportedVersion(u32),
    #[error("invalid string table slice offset={offset} len={len} table_len={table_len}")]
    InvalidStringSlice {
        offset: usize,
        len: usize,
        table_len: usize,
    },
    #[error("invalid utf-8 in string table")]
    InvalidUtf8,
    #[error("invalid enum discriminant: {0}")]
    InvalidDiscriminant(u32),
}

/// Decoded `BSDS` wire payload (screen display primitives + read-only `HitIndexBuffer`).
#[derive(Clone, Debug, PartialEq)]
pub struct DecodedBsds {
    pub flags: u32,
    pub bounds: RectF,
    pub lines: Vec<DisplayLine>,
    pub polygons: Vec<DisplayPolygon>,
    pub glyph_runs: Vec<DisplayGlyphRun>,
    pub hit_entries: Vec<HitEntry>,
    /// `BSDS v2` backdrop fills (empty when decoding a v1 buffer).
    pub backdrop_polygons: Vec<DisplayPolygon>,
    /// `BSDS v2` backdrop strokes (empty when decoding a v1 buffer).
    pub backdrop_lines: Vec<DisplayLine>,
}

/// Encodes a [`DisplayScene`] into the canonical little-endian `BSDS` binary buffer consumed by
/// `apps/desktop/src/ipc/wire.ts` and `apps/desktop/src-tauri/src/ipc_wire.rs`.
#[must_use]
pub fn encode_bsds_binary(scene: &DisplayScene) -> Vec<u8> {
    let mut string_table: Vec<u8> = Vec::new();
    let mut intern = |s: &str| -> (u32, u32) {
        let offset = string_table.len() as u32;
        let bytes = s.as_bytes();
        string_table.extend_from_slice(bytes);
        (offset, bytes.len() as u32)
    };

    let glyph_spans: Vec<(u32, u32)> = scene.glyph_runs.iter().map(|g| intern(&g.text)).collect();
    let hit_spans: Vec<(u32, u32)> = scene.hit_entries.iter().map(|h| intern(&h.id)).collect();

    let poly_bytes = |polys: &[DisplayPolygon]| -> usize {
        polys.iter().fold(0usize, |acc, p| {
            acc.saturating_add(8usize.saturating_add(p.points.len().saturating_mul(8)))
        })
    };
    let total = BSDS_HEADER_BYTES
        .saturating_add(scene.lines.len().saturating_mul(BSDS_LINE_BYTES))
        .saturating_add(poly_bytes(&scene.polygons))
        .saturating_add(scene.glyph_runs.len().saturating_mul(32))
        .saturating_add(scene.hit_entries.len().saturating_mul(44))
        .saturating_add(string_table.len())
        .saturating_add(4)
        .saturating_add(poly_bytes(&scene.backdrop_polygons))
        .saturating_add(4)
        .saturating_add(scene.backdrop_lines.len().saturating_mul(BSDS_LINE_BYTES));

    let mut buf = Vec::with_capacity(total);

    // 48-byte LE header
    buf.extend_from_slice(&BSDS_MAGIC.to_le_bytes());
    buf.extend_from_slice(&BSDS_VERSION.to_le_bytes());
    buf.extend_from_slice(&(scene.lines.len() as u32).to_le_bytes());
    buf.extend_from_slice(&(scene.polygons.len() as u32).to_le_bytes());
    buf.extend_from_slice(&(scene.glyph_runs.len() as u32).to_le_bytes());
    buf.extend_from_slice(&(scene.hit_entries.len() as u32).to_le_bytes());
    buf.extend_from_slice(&(string_table.len() as u32).to_le_bytes());
    buf.extend_from_slice(&scene.flags.to_le_bytes());
    buf.extend_from_slice(&scene.bounds.min_x.to_le_bytes());
    buf.extend_from_slice(&scene.bounds.min_y.to_le_bytes());
    buf.extend_from_slice(&scene.bounds.max_x.to_le_bytes());
    buf.extend_from_slice(&scene.bounds.max_y.to_le_bytes());

    // Section 1: Lines (28 bytes each)
    write_lines(&mut buf, &scene.lines);

    // Section 2: Filled Polygons
    write_polygons(&mut buf, &scene.polygons);

    // Section 3: Positioned Glyph Runs (32 bytes each)
    for (glyph, &(text_offset, text_len)) in scene.glyph_runs.iter().zip(&glyph_spans) {
        let style_flags = u32::from(glyph.font_family as u8)
            | if glyph.bold { 1 << 4 } else { 0 }
            | if glyph.italic { 1 << 5 } else { 0 };
        buf.extend_from_slice(&glyph.x.to_le_bytes());
        buf.extend_from_slice(&glyph.y.to_le_bytes());
        buf.extend_from_slice(&glyph.font_size_pt.to_le_bytes());
        buf.extend_from_slice(&glyph.color_rgba.to_le_bytes());
        buf.extend_from_slice(&style_flags.to_le_bytes());
        buf.extend_from_slice(&text_offset.to_le_bytes());
        buf.extend_from_slice(&text_len.to_le_bytes());
        buf.extend_from_slice(&glyph.ink_width_pt.to_le_bytes());
    }

    // Section 4: Flat HitIndexBuffer AABBs (44 bytes each)
    for (hit, &(id_offset, id_len)) in scene.hit_entries.iter().zip(&hit_spans) {
        buf.extend_from_slice(&(hit.kind as u32).to_le_bytes());
        buf.extend_from_slice(&id_offset.to_le_bytes());
        buf.extend_from_slice(&id_len.to_le_bytes());
        buf.extend_from_slice(&hit.min_x.to_le_bytes());
        buf.extend_from_slice(&hit.min_y.to_le_bytes());
        buf.extend_from_slice(&hit.max_x.to_le_bytes());
        buf.extend_from_slice(&hit.max_y.to_le_bytes());
        buf.extend_from_slice(&hit.anchor_x.to_le_bytes());
        buf.extend_from_slice(&hit.anchor_y.to_le_bytes());
        buf.extend_from_slice(&hit.aux_x.to_le_bytes());
        buf.extend_from_slice(&hit.aux_y.to_le_bytes());
    }

    // Section 5: UTF-8 String Table
    buf.extend_from_slice(&string_table);

    // Section 6 (v2): Backdrop Polygons (same layout as Section 2)
    buf.extend_from_slice(&(scene.backdrop_polygons.len() as u32).to_le_bytes());
    write_polygons(&mut buf, &scene.backdrop_polygons);

    // Section 7 (v2): Backdrop Lines (same 28-byte layout as Section 1)
    buf.extend_from_slice(&(scene.backdrop_lines.len() as u32).to_le_bytes());
    write_lines(&mut buf, &scene.backdrop_lines);
    buf
}

fn write_lines(buf: &mut Vec<u8>, lines: &[DisplayLine]) {
    for line in lines {
        let cap_and_flags = u32::from(line.cap as u8) | if line.dashed { 1 << 8 } else { 0 };
        buf.extend_from_slice(&line.x1.to_le_bytes());
        buf.extend_from_slice(&line.y1.to_le_bytes());
        buf.extend_from_slice(&line.x2.to_le_bytes());
        buf.extend_from_slice(&line.y2.to_le_bytes());
        buf.extend_from_slice(&line.width_pt.to_le_bytes());
        buf.extend_from_slice(&line.color_rgba.to_le_bytes());
        buf.extend_from_slice(&cap_and_flags.to_le_bytes());
    }
}

fn write_polygons(buf: &mut Vec<u8>, polys: &[DisplayPolygon]) {
    for poly in polys {
        buf.extend_from_slice(&(poly.points.len() as u32).to_le_bytes());
        buf.extend_from_slice(&poly.color_rgba.to_le_bytes());
        for pt in &poly.points {
            buf.extend_from_slice(&pt[0].to_le_bytes());
            buf.extend_from_slice(&pt[1].to_le_bytes());
        }
    }
}

fn checked_off(base: usize, delta: usize, actual: usize) -> Result<usize, WireError> {
    base.checked_add(delta).ok_or(WireError::Truncated {
        expected: usize::MAX,
        actual,
    })
}

fn read_lines(bytes: &[u8], off: &mut usize, count: usize) -> Result<Vec<DisplayLine>, WireError> {
    let mut lines = Vec::with_capacity(bounded_capacity(count, BSDS_LINE_BYTES, bytes.len(), *off));
    for _ in 0..count {
        let o = *off;
        let next_off = checked_off(o, BSDS_LINE_BYTES, bytes.len())?;
        if bytes.len() < next_off {
            return Err(WireError::Truncated {
                expected: next_off,
                actual: bytes.len(),
            });
        }
        let x1 = read_f32(bytes, o)?;
        let y1 = read_f32(bytes, o + 4)?;
        let x2 = read_f32(bytes, o + 8)?;
        let y2 = read_f32(bytes, o + 12)?;
        let width_pt = read_f32(bytes, o + 16)?;
        let color_rgba = read_u32(bytes, o + 20)?;
        let cap_and_flags = read_u32(bytes, o + 24)?;
        let cap = match cap_and_flags & 0xFF {
            0 => LineCap::Round,
            1 => LineCap::Butt,
            2 => LineCap::Square,
            d => return Err(WireError::InvalidDiscriminant(d)),
        };
        let dashed = (cap_and_flags & (1 << 8)) != 0;
        lines.push(DisplayLine {
            x1,
            y1,
            x2,
            y2,
            width_pt,
            color_rgba,
            cap,
            dashed,
        });
        *off = next_off;
    }
    Ok(lines)
}

fn read_polygons(
    bytes: &[u8],
    off: &mut usize,
    count: usize,
) -> Result<Vec<DisplayPolygon>, WireError> {
    let mut polygons = Vec::with_capacity(bounded_capacity(count, 8, bytes.len(), *off));
    for _ in 0..count {
        let hdr_end = checked_off(*off, 8, bytes.len())?;
        if bytes.len() < hdr_end {
            return Err(WireError::Truncated {
                expected: hdr_end,
                actual: bytes.len(),
            });
        }
        let vcount = read_u32(bytes, *off)? as usize;
        let color_rgba = read_u32(bytes, *off + 4)?;
        *off = hdr_end;
        let verts_bytes = vcount.checked_mul(8).ok_or(WireError::Truncated {
            expected: usize::MAX,
            actual: bytes.len(),
        })?;
        let verts_end = checked_off(*off, verts_bytes, bytes.len())?;
        if bytes.len() < verts_end {
            return Err(WireError::Truncated {
                expected: verts_end,
                actual: bytes.len(),
            });
        }
        let mut points = Vec::with_capacity(bounded_capacity(vcount, 8, bytes.len(), *off));
        for _ in 0..vcount {
            let x = read_f32(bytes, *off)?;
            let y = read_f32(bytes, *off + 4)?;
            points.push([x, y]);
            *off += 8;
        }
        polygons.push(DisplayPolygon { color_rgba, points });
    }
    Ok(polygons)
}

/// Decodes a `BSDS` binary buffer back into primitives and `HitIndexBuffer` entries.
pub fn decode_bsds_binary(bytes: &[u8]) -> Result<DecodedBsds, WireError> {
    if bytes.len() < BSDS_HEADER_BYTES {
        return Err(WireError::Truncated {
            expected: BSDS_HEADER_BYTES,
            actual: bytes.len(),
        });
    }
    let magic = read_u32(bytes, 0)?;
    if magic != BSDS_MAGIC {
        return Err(WireError::InvalidMagic {
            expected: BSDS_MAGIC,
            actual: magic,
        });
    }
    let ver = read_u32(bytes, 4)?;
    if ver != BSDS_VERSION && ver != BSDS_VERSION_V1 {
        return Err(WireError::UnsupportedVersion(ver));
    }

    let num_lines = read_u32(bytes, 8)? as usize;
    let num_polygons = read_u32(bytes, 12)? as usize;
    let num_glyph_runs = read_u32(bytes, 16)? as usize;
    let num_hit_entries = read_u32(bytes, 20)? as usize;
    let string_table_bytes = read_u32(bytes, 24)? as usize;
    let flags = read_u32(bytes, 28)?;
    let bounds = RectF::new(
        read_f32(bytes, 32)?,
        read_f32(bytes, 36)?,
        read_f32(bytes, 40)?,
        read_f32(bytes, 44)?,
    );

    let mut off = BSDS_HEADER_BYTES;

    let lines = read_lines(bytes, &mut off, num_lines)?;
    let polygons = read_polygons(bytes, &mut off, num_polygons)?;

    let mut raw_glyphs = Vec::with_capacity(bounded_capacity(num_glyph_runs, 32, bytes.len(), off));
    for _ in 0..num_glyph_runs {
        let next_off = checked_off(off, 32, bytes.len())?;
        if bytes.len() < next_off {
            return Err(WireError::Truncated {
                expected: next_off,
                actual: bytes.len(),
            });
        }
        let x = read_f32(bytes, off)?;
        let y = read_f32(bytes, off + 4)?;
        let font_size_pt = read_f32(bytes, off + 8)?;
        let color_rgba = read_u32(bytes, off + 12)?;
        let style_flags = read_u32(bytes, off + 16)?;
        let text_offset = read_u32(bytes, off + 20)? as usize;
        let text_len = read_u32(bytes, off + 24)? as usize;
        let ink_width_pt = read_f32(bytes, off + 28)?;
        let font_family = match style_flags & 0x0F {
            0 => FontFamilyId::Arimo,
            1 => FontFamilyId::StixTwoText,
            2 => FontFamilyId::StixTwoMath,
            3 => FontFamilyId::Inter,
            4 => FontFamilyId::JetBrainsMono,
            d => return Err(WireError::InvalidDiscriminant(d)),
        };
        let bold = (style_flags & (1 << 4)) != 0;
        let italic = (style_flags & (1 << 5)) != 0;
        raw_glyphs.push((
            x,
            y,
            font_size_pt,
            color_rgba,
            font_family,
            bold,
            italic,
            text_offset,
            text_len,
            ink_width_pt,
        ));
        off = next_off;
    }

    let mut raw_hits = Vec::with_capacity(bounded_capacity(num_hit_entries, 44, bytes.len(), off));
    for _ in 0..num_hit_entries {
        let next_off = checked_off(off, 44, bytes.len())?;
        if bytes.len() < next_off {
            return Err(WireError::Truncated {
                expected: next_off,
                actual: bytes.len(),
            });
        }
        let tag = read_u32(bytes, off)?;
        let kind = HitKind::from_wire(tag).ok_or(WireError::InvalidDiscriminant(tag))?;
        let id_offset = read_u32(bytes, off + 4)? as usize;
        let id_len = read_u32(bytes, off + 8)? as usize;
        let min_x = read_f32(bytes, off + 12)?;
        let min_y = read_f32(bytes, off + 16)?;
        let max_x = read_f32(bytes, off + 20)?;
        let max_y = read_f32(bytes, off + 24)?;
        let anchor_x = read_f32(bytes, off + 28)?;
        let anchor_y = read_f32(bytes, off + 32)?;
        let aux_x = read_f32(bytes, off + 36)?;
        let aux_y = read_f32(bytes, off + 40)?;
        raw_hits.push((
            kind, id_offset, id_len, min_x, min_y, max_x, max_y, anchor_x, anchor_y, aux_x, aux_y,
        ));
        off = next_off;
    }

    let table_end = checked_off(off, string_table_bytes, bytes.len())?;
    if bytes.len() < table_end {
        return Err(WireError::Truncated {
            expected: table_end,
            actual: bytes.len(),
        });
    }
    let table = &bytes[off..table_end];
    let read_str = |offset: usize, len: usize| -> Result<String, WireError> {
        let end = offset.checked_add(len).ok_or(WireError::InvalidStringSlice {
            offset,
            len,
            table_len: table.len(),
        })?;
        if end > table.len() {
            return Err(WireError::InvalidStringSlice {
                offset,
                len,
                table_len: table.len(),
            });
        }
        std::str::from_utf8(&table[offset..end])
            .map(str::to_owned)
            .map_err(|_| WireError::InvalidUtf8)
    };

    let mut glyph_runs = Vec::with_capacity(raw_glyphs.len());
    for (x, y, font_size_pt, color_rgba, font_family, bold, italic, toff, tlen, ink_width_pt) in
        raw_glyphs
    {
        glyph_runs.push(DisplayGlyphRun {
            x,
            y,
            font_size_pt,
            color_rgba,
            font_family,
            bold,
            italic,
            text: read_str(toff, tlen)?,
            ink_width_pt,
        });
    }

    let mut hit_entries = Vec::with_capacity(raw_hits.len());
    for (kind, ioff, ilen, min_x, min_y, max_x, max_y, anchor_x, anchor_y, aux_x, aux_y) in
        raw_hits
    {
        hit_entries.push(HitEntry {
            kind,
            id: read_str(ioff, ilen)?,
            min_x,
            min_y,
            max_x,
            max_y,
            anchor_x,
            anchor_y,
            aux_x,
            aux_y,
        });
    }

    let (backdrop_polygons, backdrop_lines) = if ver == BSDS_VERSION_V1 {
        (Vec::new(), Vec::new())
    } else {
        let mut off = table_end;
        let num_backdrop_polys = read_u32(bytes, off)? as usize;
        off = checked_off(off, 4, bytes.len())?;
        let backdrop_polygons = read_polygons(bytes, &mut off, num_backdrop_polys)?;
        let num_backdrop_lines = read_u32(bytes, off)? as usize;
        off = checked_off(off, 4, bytes.len())?;
        let backdrop_lines = read_lines(bytes, &mut off, num_backdrop_lines)?;
        (backdrop_polygons, backdrop_lines)
    };

    Ok(DecodedBsds {
        flags,
        bounds,
        lines,
        polygons,
        glyph_runs,
        hit_entries,
        backdrop_polygons,
        backdrop_lines,
    })
}

/// Caps a `Vec` pre-allocation derived from an untrusted header count by the number of
/// `entry_bytes`-sized records that can still fit in the remaining buffer. Without this, a
/// 48-byte hostile header claiming `u32::MAX` lines requests a ~120 GiB allocation and aborts
/// the process instead of returning [`WireError::Truncated`].
fn bounded_capacity(count: usize, entry_bytes: usize, total_len: usize, offset: usize) -> usize {
    count.min(total_len.saturating_sub(offset) / entry_bytes.max(1))
}

fn read_u32(bytes: &[u8], offset: usize) -> Result<u32, WireError> {
    let end = checked_off(offset, 4, bytes.len())?;
    if bytes.len() < end {
        return Err(WireError::Truncated {
            expected: end,
            actual: bytes.len(),
        });
    }
    Ok(u32::from_le_bytes(
        bytes[offset..end].try_into().expect("4-byte slice"),
    ))
}

fn read_f32(bytes: &[u8], offset: usize) -> Result<f32, WireError> {
    let end = checked_off(offset, 4, bytes.len())?;
    if bytes.len() < end {
        return Err(WireError::Truncated {
            expected: end,
            actual: bytes.len(),
        });
    }
    Ok(f32::from_le_bytes(
        bytes[offset..end].try_into().expect("4-byte slice"),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::RectF;

    fn sample_scene() -> DisplayScene {
        let line = |x: f32, dashed: bool| DisplayLine {
            x1: x,
            y1: 1.0,
            x2: x + 10.0,
            y2: 2.0,
            width_pt: 0.6,
            color_rgba: 0x1122_33FF,
            cap: LineCap::Round,
            dashed,
        };
        let poly = |c: u32| DisplayPolygon {
            color_rgba: c,
            points: vec![[0.0, 0.0], [4.0, 0.0], [2.0, 3.0]],
        };
        DisplayScene {
            flags: 3,
            bounds: RectF::new(-5.0, -6.0, 50.0, 40.0),
            backdrop_polygons: vec![poly(0x7C3A_ED40), poly(0xE3E6_EAFF)],
            backdrop_lines: vec![line(3.0, false), line(7.0, true), line(9.0, false)],
            lines: vec![line(0.0, false), line(1.0, true)],
            polygons: vec![poly(0x0000_00FF)],
            glyph_runs: vec![DisplayGlyphRun {
                x: 1.0,
                y: 2.0,
                font_size_pt: 7.0,
                color_rgba: 0x0000_00FF,
                font_family: FontFamilyId::Arimo,
                bold: true,
                italic: true,
                text: "hν".to_owned(),
                ink_width_pt: 5.0,
            }],
            glyph_outlines: Vec::new(),
            hit_entries: [
                (HitKind::Atom, "a_1"),
                (HitKind::Bond, "b_1"),
                (HitKind::Superatom, "s_1"),
                (HitKind::Label, "a_1"),
                (HitKind::Arrow, "arr_1"),
                (HitKind::TextBox, "txt_1"),
                (HitKind::Shape, "shp_1"),
                (HitKind::Stamp, "stm_1"),
            ]
            .into_iter()
            .map(|(kind, id)| HitEntry {
                kind,
                id: id.to_owned(),
                min_x: 0.0,
                min_y: 0.0,
                max_x: 1.0,
                max_y: 1.0,
                anchor_x: 0.5,
                anchor_y: 0.5,
                aux_x: 0.0,
                aux_y: 0.0,
            })
            .collect(),
            label_boxes: Vec::new(),
            semantic_groups: Vec::new(),
            vector_paths: Vec::new(),
        }
    }

    fn trailer_len(s: &DisplayScene) -> usize {
        4 + s
            .backdrop_polygons
            .iter()
            .map(|p| 8 + p.points.len() * 8)
            .sum::<usize>()
            + 4
            + s.backdrop_lines.len() * BSDS_LINE_BYTES
    }

    #[test]
    fn bsds_v2_round_trips_backdrops_and_all_hit_kinds() {
        let scene = sample_scene();
        let bytes = encode_bsds_binary(&scene);
        assert_eq!(read_u32(&bytes, 0).unwrap(), BSDS_MAGIC);
        assert_eq!(read_u32(&bytes, 4).unwrap(), 2);
        let d = decode_bsds_binary(&bytes).expect("decode v2");
        assert_eq!(d.lines, scene.lines);
        assert_eq!(d.polygons, scene.polygons);
        assert_eq!(d.glyph_runs, scene.glyph_runs);
        assert_eq!(d.hit_entries, scene.hit_entries);
        assert_eq!(d.backdrop_polygons, scene.backdrop_polygons);
        assert_eq!(d.backdrop_lines, scene.backdrop_lines);
        for (i, tag) in [0_u32, 1, 2, 3, 4, 5, 6, 7].into_iter().enumerate() {
            assert_eq!(d.hit_entries[i].kind as u32, tag);
        }

        // Exact byte layout of the v2 trailer: count + same polygon layout, count + 28 B lines.
        let tlen = trailer_len(&scene);
        let trailer = &bytes[bytes.len() - tlen..];
        assert_eq!(read_u32(trailer, 0).unwrap(), 2);
        assert_eq!(read_u32(trailer, 4).unwrap(), 3); // vertex count of first backdrop poly
        assert_eq!(read_u32(trailer, 8).unwrap(), 0x7C3A_ED40);
        let lines_off = 4 + 2 * (8 + 3 * 8);
        assert_eq!(read_u32(trailer, lines_off).unwrap(), 3);
        assert_eq!(read_f32(trailer, lines_off + 4).unwrap(), 3.0);
        assert_eq!(read_u32(trailer, lines_off + 4 + 28 + 24).unwrap(), 1 << 8); // dashed flag
        assert_eq!(tlen, lines_off + 4 + 3 * 28);
    }

    #[test]
    fn bsds_v1_buffers_still_decode_with_empty_backdrops() {
        let scene = sample_scene();
        let mut bytes = encode_bsds_binary(&scene);
        let tlen = trailer_len(&scene);
        bytes.truncate(bytes.len() - tlen);
        bytes[4..8].copy_from_slice(&BSDS_VERSION_V1.to_le_bytes());
        let d = decode_bsds_binary(&bytes).expect("decode v1");
        assert_eq!(d.lines, scene.lines);
        assert_eq!(d.hit_entries, scene.hit_entries);
        assert!(d.backdrop_polygons.is_empty());
        assert!(d.backdrop_lines.is_empty());

        // Unknown versions are rejected.
        bytes[4..8].copy_from_slice(&3_u32.to_le_bytes());
        assert_eq!(decode_bsds_binary(&bytes), Err(WireError::UnsupportedVersion(3)));
    }

    #[test]
    fn bsds_v2_truncated_or_hostile_trailers_error_without_huge_allocations() {
        let scene = sample_scene();
        let bytes = encode_bsds_binary(&scene);
        // Every truncation point inside the trailer must fail cleanly.
        let tlen = trailer_len(&scene);
        for cut in 1..=tlen {
            let r = decode_bsds_binary(&bytes[..bytes.len() - cut]);
            assert!(matches!(r, Err(WireError::Truncated { .. })), "cut {cut}: {r:?}");
        }
        // Hostile backdrop counts (u32::MAX) must return Truncated instead of aborting on OOM.
        let poly_count_off = bytes.len() - tlen;
        let mut hostile = bytes.clone();
        hostile[poly_count_off..poly_count_off + 4].copy_from_slice(&u32::MAX.to_le_bytes());
        assert!(matches!(decode_bsds_binary(&hostile), Err(WireError::Truncated { .. })));
        let line_count_off = bytes.len() - 4 - scene.backdrop_lines.len() * BSDS_LINE_BYTES;
        let mut hostile = bytes.clone();
        hostile[line_count_off..line_count_off + 4].copy_from_slice(&u32::MAX.to_le_bytes());
        assert!(matches!(decode_bsds_binary(&hostile), Err(WireError::Truncated { .. })));
        // Invalid hit kind tag.
        let mut bad = sample_scene();
        bad.hit_entries.truncate(1);
        let mut b = encode_bsds_binary(&bad);
        let hit_off = BSDS_HEADER_BYTES
            + bad.lines.len() * BSDS_LINE_BYTES
            + bad.polygons.iter().map(|p| 8 + p.points.len() * 8).sum::<usize>()
            + bad.glyph_runs.len() * 32;
        b[hit_off..hit_off + 4].copy_from_slice(&8_u32.to_le_bytes());
        assert_eq!(decode_bsds_binary(&b), Err(WireError::InvalidDiscriminant(8)));
    }
}

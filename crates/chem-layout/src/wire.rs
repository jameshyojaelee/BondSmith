//! Tier-2 Binary `BSDS` Wire Encoder & Decoder matching
//! `apps/desktop/src-tauri/src/ipc_wire.rs` byte-for-byte.

use thiserror::Error;

use crate::display::{
    DisplayGlyphRun, DisplayLine, DisplayPolygon, DisplayScene, FontFamilyId, HitEntry, HitKind,
    LineCap,
};
use crate::geom::RectF;

/// FourCC magic `'B','S','D','S'` (`0x4253_4453`).
pub const BSDS_MAGIC: u32 = 0x4253_4453;
/// Wire format version `1`.
pub const BSDS_VERSION: u32 = 1;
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

    let poly_bytes: usize = scene.polygons.iter().map(|p| 8 + p.points.len() * 8).sum();
    let total = BSDS_HEADER_BYTES
        + scene.lines.len() * 28
        + poly_bytes
        + scene.glyph_runs.len() * 32
        + scene.hit_entries.len() * 44
        + string_table.len();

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
    for line in &scene.lines {
        let cap_and_flags = u32::from(line.cap as u8) | if line.dashed { 1 << 8 } else { 0 };
        buf.extend_from_slice(&line.x1.to_le_bytes());
        buf.extend_from_slice(&line.y1.to_le_bytes());
        buf.extend_from_slice(&line.x2.to_le_bytes());
        buf.extend_from_slice(&line.y2.to_le_bytes());
        buf.extend_from_slice(&line.width_pt.to_le_bytes());
        buf.extend_from_slice(&line.color_rgba.to_le_bytes());
        buf.extend_from_slice(&cap_and_flags.to_le_bytes());
    }

    // Section 2: Filled Polygons
    for poly in &scene.polygons {
        buf.extend_from_slice(&(poly.points.len() as u32).to_le_bytes());
        buf.extend_from_slice(&poly.color_rgba.to_le_bytes());
        for pt in &poly.points {
            buf.extend_from_slice(&pt[0].to_le_bytes());
            buf.extend_from_slice(&pt[1].to_le_bytes());
        }
    }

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
    buf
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
    if ver != BSDS_VERSION {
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

    let mut lines = Vec::with_capacity(bounded_capacity(num_lines, 28, bytes.len(), off));
    for _ in 0..num_lines {
        let x1 = read_f32(bytes, off)?;
        let y1 = read_f32(bytes, off + 4)?;
        let x2 = read_f32(bytes, off + 8)?;
        let y2 = read_f32(bytes, off + 12)?;
        let width_pt = read_f32(bytes, off + 16)?;
        let color_rgba = read_u32(bytes, off + 20)?;
        let cap_and_flags = read_u32(bytes, off + 24)?;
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
        off += 28;
    }

    let mut polygons = Vec::with_capacity(bounded_capacity(num_polygons, 8, bytes.len(), off));
    for _ in 0..num_polygons {
        let vcount = read_u32(bytes, off)? as usize;
        let color_rgba = read_u32(bytes, off + 4)?;
        off += 8;
        let mut points = Vec::with_capacity(bounded_capacity(vcount, 8, bytes.len(), off));
        for _ in 0..vcount {
            let x = read_f32(bytes, off)?;
            let y = read_f32(bytes, off + 4)?;
            points.push([x, y]);
            off += 8;
        }
        polygons.push(DisplayPolygon { color_rgba, points });
    }

    let mut raw_glyphs = Vec::with_capacity(bounded_capacity(num_glyph_runs, 32, bytes.len(), off));
    for _ in 0..num_glyph_runs {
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
        off += 32;
    }

    let mut raw_hits = Vec::with_capacity(bounded_capacity(num_hit_entries, 44, bytes.len(), off));
    for _ in 0..num_hit_entries {
        let kind = match read_u32(bytes, off)? {
            0 => HitKind::Atom,
            1 => HitKind::Bond,
            2 => HitKind::Superatom,
            3 => HitKind::Label,
            4 => HitKind::Anchor,
            d => return Err(WireError::InvalidDiscriminant(d)),
        };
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
        off += 44;
    }

    let table_end = off + string_table_bytes;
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

    Ok(DecodedBsds {
        flags,
        bounds,
        lines,
        polygons,
        glyph_runs,
        hit_entries,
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
    let end = offset + 4;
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
    let end = offset + 4;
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

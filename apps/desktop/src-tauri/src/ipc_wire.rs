//! Tier-2 Binary IPC Wire Encoders & Decoders.
//!
//! All payloads travel over Tauri v2 `tauri::ipc::Response` (`InvokeResponseBody::Raw`)
//! as tightly packed little-endian binary buffers received directly by TypeScript as
//! `ArrayBuffer` (zero JSON serialization, zero Base64 bloat, zero GC churn).
//!
//! Formats defined here:
//! 1. **`NMR1` (1D NMR Viewport Min-Max Envelope):**
//!    - 32-byte little-endian header:
//!      `[magic=0x4E4D5231, ver=1, num_bins, flags, ppm_left:f32, ppm_right:f32, y_min:f32, y_max:f32]`
//!    - Payload: `2 * num_bins` little-endian `f32` values (`[min_0, max_0, min_1, max_1, ...]`).
//!    - Typical 2000–2800 px viewport frame: 16–22.4 KB.
//!
//! 2. **`BSDS` (BondSmith DisplayScene + HitIndexBuffer):**
//!    - 48-byte little-endian header:
//!      `[magic=0x42534453, ver=1, num_lines, num_polygons, num_glyph_runs, num_hit_entries, string_table_bytes, flags, bounds_min_x:f32, bounds_min_y:f32, bounds_max_x:f32, bounds_max_y:f32]`
//!    - Section 1: `num_lines` line primitives (28 B each)
//!    - Section 2: `num_polygons` filled polygons (`vertex_count:u32, color_rgba:u32, [x:f32, y:f32] * vertex_count`)
//!    - Section 3: `num_glyph_runs` Rust-positioned glyph runs (32 B each; text slice in string table)
//!    - Section 4: `num_hit_entries` flat `HitIndexBuffer` AABBs (44 B each; ID slice in string table, e.g. `"a_104"`, `"b_1"`, `"s_1"`)
//!    - Section 5: UTF-8 string table (`string_table_bytes` bytes)

use tauri::ipc::{InvokeResponseBody, Response};
use thiserror::Error;

pub const NMR1_MAGIC: u32 = 0x4E4D_5231; // 'N','M','R','1'
pub const NMR1_VERSION: u32 = 1;
pub const NMR1_HEADER_BYTES: usize = 32;

pub const BSDS_MAGIC: u32 = 0x4253_4453; // 'B','S','D','S'
pub const BSDS_VERSION: u32 = 1;
pub const BSDS_HEADER_BYTES: usize = 48;

pub const NMR1_FLAG_BASELINE_APPLIED: u32 = 1 << 0;
pub const NMR1_FLAG_AUTO_PHASED: u32 = 1 << 1;
pub const NMR1_FLAG_SOLVENT_REFERENCED: u32 = 1 << 2;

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

// ============================================================================
// NMR1 — 1D Spectrum Min-Max Envelope
// ============================================================================

#[derive(Debug, Clone, PartialEq)]
pub struct Nmr1Envelope {
    pub flags: u32,
    /// Left edge chemical shift in ppm (high ppm, e.g. 12.0).
    pub ppm_left: f32,
    /// Right edge chemical shift in ppm (low ppm, e.g. -0.5).
    pub ppm_right: f32,
    pub y_min: f32,
    pub y_max: f32,
    /// Interleaved `[min_0, max_0, min_1, max_1, ...]` (`len == 2 * num_bins`).
    pub min_max_bins: Vec<f32>,
}

impl Nmr1Envelope {
    pub fn num_bins(&self) -> u32 {
        (self.min_max_bins.len() / 2) as u32
    }

    pub fn encode(&self) -> Vec<u8> {
        let num_bins = self.num_bins() as usize;
        let mut buf = Vec::with_capacity(NMR1_HEADER_BYTES + num_bins * 8);
        buf.extend_from_slice(&NMR1_MAGIC.to_le_bytes());
        buf.extend_from_slice(&NMR1_VERSION.to_le_bytes());
        buf.extend_from_slice(&(num_bins as u32).to_le_bytes());
        buf.extend_from_slice(&self.flags.to_le_bytes());
        buf.extend_from_slice(&self.ppm_left.to_le_bytes());
        buf.extend_from_slice(&self.ppm_right.to_le_bytes());
        buf.extend_from_slice(&self.y_min.to_le_bytes());
        buf.extend_from_slice(&self.y_max.to_le_bytes());
        for &val in self.min_max_bins.iter().take(num_bins * 2) {
            buf.extend_from_slice(&val.to_le_bytes());
        }
        buf
    }

    pub fn into_tauri_response(&self) -> Response {
        Response::new(InvokeResponseBody::Raw(self.encode()))
    }

    pub fn decode(bytes: &[u8]) -> Result<Self, WireError> {
        if bytes.len() < NMR1_HEADER_BYTES {
            return Err(WireError::Truncated {
                expected: NMR1_HEADER_BYTES,
                actual: bytes.len(),
            });
        }
        let magic = read_u32(bytes, 0)?;
        if magic != NMR1_MAGIC {
            return Err(WireError::InvalidMagic {
                expected: NMR1_MAGIC,
                actual: magic,
            });
        }
        let ver = read_u32(bytes, 4)?;
        if ver != NMR1_VERSION {
            return Err(WireError::UnsupportedVersion(ver));
        }
        let num_bins = read_u32(bytes, 8)? as usize;
        let flags = read_u32(bytes, 12)?;
        let ppm_left = read_f32(bytes, 16)?;
        let ppm_right = read_f32(bytes, 20)?;
        let y_min = read_f32(bytes, 24)?;
        let y_max = read_f32(bytes, 28)?;

        let expected = NMR1_HEADER_BYTES + num_bins * 8;
        if bytes.len() < expected {
            return Err(WireError::Truncated {
                expected,
                actual: bytes.len(),
            });
        }

        let mut min_max_bins = Vec::with_capacity(num_bins * 2);
        let mut off = NMR1_HEADER_BYTES;
        for _ in 0..(num_bins * 2) {
            min_max_bins.push(read_f32(bytes, off)?);
            off += 4;
        }

        Ok(Self {
            flags,
            ppm_left,
            ppm_right,
            y_min,
            y_max,
            min_max_bins,
        })
    }
}

// ============================================================================
// BSDS — DisplayScene + HitIndexBuffer
// ============================================================================

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum LineCap {
    Round = 0,
    Butt = 1,
    Square = 2,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum FontFamilyId {
    Arimo = 0,
    StixTwoText = 1,
    StixTwoMath = 2,
    Inter = 3,
    JetBrainsMono = 4,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u32)]
pub enum HitKind {
    Atom = 0,
    Bond = 1,
    Superatom = 2,
    Label = 3,
    Anchor = 4,
}

#[derive(Debug, Clone, PartialEq)]
pub struct DisplayLine {
    pub x1: f32,
    pub y1: f32,
    pub x2: f32,
    pub y2: f32,
    pub width_pt: f32,
    pub color_rgba: u32,
    pub cap: LineCap,
    pub dashed: bool,
}

#[derive(Debug, Clone, PartialEq)]
pub struct DisplayPolygon {
    pub color_rgba: u32,
    pub points: Vec<[f32; 2]>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct DisplayGlyphRun {
    /// Baseline origin in PostScript points (computed exclusively by Rust layout).
    pub x: f32,
    pub y: f32,
    pub font_size_pt: f32,
    pub color_rgba: u32,
    pub font_family: FontFamilyId,
    pub bold: bool,
    pub italic: bool,
    pub text: String,
    /// Tight ink width computed by Rust layout (TS never measures text independently).
    pub ink_width_pt: f32,
}

#[derive(Debug, Clone, PartialEq)]
pub struct HitEntry {
    pub kind: HitKind,
    /// Prefixed stable string ID (`"a_104"`, `"b_1"`, `"s_1"`).
    pub id: String,
    pub min_x: f32,
    pub min_y: f32,
    pub max_x: f32,
    pub max_y: f32,
    pub anchor_x: f32,
    pub anchor_y: f32,
    pub aux_x: f32,
    pub aux_y: f32,
}

#[derive(Debug, Clone, PartialEq)]
pub struct DisplayScenePacket {
    pub flags: u32,
    pub bounds_min_x: f32,
    pub bounds_min_y: f32,
    pub bounds_max_x: f32,
    pub bounds_max_y: f32,
    pub lines: Vec<DisplayLine>,
    pub polygons: Vec<DisplayPolygon>,
    pub glyph_runs: Vec<DisplayGlyphRun>,
    pub hit_entries: Vec<HitEntry>,
}

impl DisplayScenePacket {
    pub fn encode(&self) -> Vec<u8> {
        let mut string_table: Vec<u8> = Vec::new();
        let mut intern = |s: &str| -> (u32, u32) {
            let offset = string_table.len() as u32;
            let bytes = s.as_bytes();
            string_table.extend_from_slice(bytes);
            (offset, bytes.len() as u32)
        };

        let glyph_spans: Vec<(u32, u32)> = self
            .glyph_runs
            .iter()
            .map(|g| intern(&g.text))
            .collect();
        let hit_spans: Vec<(u32, u32)> = self
            .hit_entries
            .iter()
            .map(|h| intern(&h.id))
            .collect();

        let poly_bytes: usize = self
            .polygons
            .iter()
            .map(|p| 8 + p.points.len() * 8)
            .sum();
        let total = BSDS_HEADER_BYTES
            + self.lines.len() * 28
            + poly_bytes
            + self.glyph_runs.len() * 32
            + self.hit_entries.len() * 44
            + string_table.len();

        let mut buf = Vec::with_capacity(total);

        // 48-byte LE header
        buf.extend_from_slice(&BSDS_MAGIC.to_le_bytes());
        buf.extend_from_slice(&BSDS_VERSION.to_le_bytes());
        buf.extend_from_slice(&(self.lines.len() as u32).to_le_bytes());
        buf.extend_from_slice(&(self.polygons.len() as u32).to_le_bytes());
        buf.extend_from_slice(&(self.glyph_runs.len() as u32).to_le_bytes());
        buf.extend_from_slice(&(self.hit_entries.len() as u32).to_le_bytes());
        buf.extend_from_slice(&(string_table.len() as u32).to_le_bytes());
        buf.extend_from_slice(&self.flags.to_le_bytes());
        buf.extend_from_slice(&self.bounds_min_x.to_le_bytes());
        buf.extend_from_slice(&self.bounds_min_y.to_le_bytes());
        buf.extend_from_slice(&self.bounds_max_x.to_le_bytes());
        buf.extend_from_slice(&self.bounds_max_y.to_le_bytes());

        // Section 1: Lines (28 bytes each)
        for line in &self.lines {
            let cap_and_flags = (line.cap as u32) | if line.dashed { 1 << 8 } else { 0 };
            buf.extend_from_slice(&line.x1.to_le_bytes());
            buf.extend_from_slice(&line.y1.to_le_bytes());
            buf.extend_from_slice(&line.x2.to_le_bytes());
            buf.extend_from_slice(&line.y2.to_le_bytes());
            buf.extend_from_slice(&line.width_pt.to_le_bytes());
            buf.extend_from_slice(&line.color_rgba.to_le_bytes());
            buf.extend_from_slice(&cap_and_flags.to_le_bytes());
        }

        // Section 2: Filled Polygons
        for poly in &self.polygons {
            buf.extend_from_slice(&(poly.points.len() as u32).to_le_bytes());
            buf.extend_from_slice(&poly.color_rgba.to_le_bytes());
            for pt in &poly.points {
                buf.extend_from_slice(&pt[0].to_le_bytes());
                buf.extend_from_slice(&pt[1].to_le_bytes());
            }
        }

        // Section 3: Positioned Glyph Runs (32 bytes each)
        for (glyph, &(text_offset, text_len)) in self.glyph_runs.iter().zip(&glyph_spans) {
            let style_flags = (glyph.font_family as u32)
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
        for (hit, &(id_offset, id_len)) in self.hit_entries.iter().zip(&hit_spans) {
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

    pub fn into_tauri_response(&self) -> Response {
        Response::new(InvokeResponseBody::Raw(self.encode()))
    }

    pub fn decode(bytes: &[u8]) -> Result<Self, WireError> {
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
        let bounds_min_x = read_f32(bytes, 32)?;
        let bounds_min_y = read_f32(bytes, 36)?;
        let bounds_max_x = read_f32(bytes, 40)?;
        let bounds_max_y = read_f32(bytes, 44)?;

        let mut off = BSDS_HEADER_BYTES;

        // Section 1: Lines
        let mut lines = Vec::with_capacity(num_lines);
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

        // Section 2: Polygons
        let mut polygons = Vec::with_capacity(num_polygons);
        for _ in 0..num_polygons {
            let vcount = read_u32(bytes, off)? as usize;
            let color_rgba = read_u32(bytes, off + 4)?;
            off += 8;
            let mut points = Vec::with_capacity(vcount);
            for _ in 0..vcount {
                let x = read_f32(bytes, off)?;
                let y = read_f32(bytes, off + 4)?;
                points.push([x, y]);
                off += 8;
            }
            polygons.push(DisplayPolygon { color_rgba, points });
        }

        // Section 3: Glyph runs (deferred string lookup)
        let mut raw_glyphs = Vec::with_capacity(num_glyph_runs);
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

        // Section 4: Hit entries (deferred string lookup)
        let mut raw_hits = Vec::with_capacity(num_hit_entries);
        for _ in 0..num_hit_entries {
            let kind_raw = read_u32(bytes, off)?;
            let kind = match kind_raw {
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
                kind, id_offset, id_len, min_x, min_y, max_x, max_y, anchor_x, anchor_y, aux_x,
                aux_y,
            ));
            off += 44;
        }

        // Section 5: String Table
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

        Ok(Self {
            flags,
            bounds_min_x,
            bounds_min_y,
            bounds_max_x,
            bounds_max_y,
            lines,
            polygons,
            glyph_runs,
            hit_entries,
        })
    }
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nmr1_roundtrip_matches_exact_byte_layout() {
        let env = Nmr1Envelope {
            flags: NMR1_FLAG_BASELINE_APPLIED | NMR1_FLAG_SOLVENT_REFERENCED,
            ppm_left: 12.0,
            ppm_right: -0.5,
            y_min: -0.05,
            y_max: 1.0,
            min_max_bins: vec![-0.01, 0.02, 0.15, 0.98, 0.0, 0.01],
        };

        let bytes = env.encode();
        assert_eq!(bytes.len(), 32 + 3 * 8);
        assert_eq!(u32::from_le_bytes(bytes[0..4].try_into().unwrap()), NMR1_MAGIC);
        assert_eq!(u32::from_le_bytes(bytes[4..8].try_into().unwrap()), 1);
        assert_eq!(u32::from_le_bytes(bytes[8..12].try_into().unwrap()), 3);

        let decoded = Nmr1Envelope::decode(&bytes).expect("decode nmr1");
        assert_eq!(decoded, env);
    }

    #[test]
    fn bsds_roundtrip_preserves_primitives_and_string_ids() {
        let scene = DisplayScenePacket {
            flags: 0,
            bounds_min_x: -30.0,
            bounds_min_y: -25.0,
            bounds_max_x: 45.0,
            bounds_max_y: 30.0,
            lines: vec![DisplayLine {
                x1: 0.0,
                y1: 0.0,
                x2: 14.4,
                y2: 0.0,
                width_pt: 0.6,
                color_rgba: 0x0000_00FF,
                cap: LineCap::Round,
                dashed: false,
            }],
            polygons: vec![DisplayPolygon {
                color_rgba: 0x0000_00FF,
                points: vec![[0.0, 0.0], [14.4, -1.0], [14.4, 1.0]],
            }],
            glyph_runs: vec![DisplayGlyphRun {
                x: 16.0,
                y: 3.5,
                font_size_pt: 10.0,
                color_rgba: 0xC628_28FF,
                font_family: FontFamilyId::Arimo,
                bold: false,
                italic: false,
                text: "OH".into(),
                ink_width_pt: 14.2,
            }],
            hit_entries: vec![
                HitEntry {
                    kind: HitKind::Atom,
                    id: "a_104".into(),
                    min_x: -4.0,
                    min_y: -4.0,
                    max_x: 4.0,
                    max_y: 4.0,
                    anchor_x: 0.0,
                    anchor_y: 0.0,
                    aux_x: 0.0,
                    aux_y: 0.0,
                },
                HitEntry {
                    kind: HitKind::Bond,
                    id: "b_1".into(),
                    min_x: 0.0,
                    min_y: -2.0,
                    max_x: 14.4,
                    max_y: 2.0,
                    anchor_x: 7.2,
                    anchor_y: 0.0,
                    aux_x: 14.4,
                    aux_y: 0.0,
                },
                HitEntry {
                    kind: HitKind::Superatom,
                    id: "s_1".into(),
                    min_x: 14.0,
                    min_y: -5.0,
                    max_x: 30.0,
                    max_y: 5.0,
                    anchor_x: 16.0,
                    anchor_y: 0.0,
                    aux_x: 0.0,
                    aux_y: 0.0,
                },
            ],
        };

        let bytes = scene.encode();
        assert_eq!(u32::from_le_bytes(bytes[0..4].try_into().unwrap()), BSDS_MAGIC);
        let decoded = DisplayScenePacket::decode(&bytes).expect("decode bsds");
        assert_eq!(decoded, scene);
    }
}

//! Pure-Rust `[MS-EMF]` `EMR_COMMENT` (`GDICOMMENT`) helper for embedding and recovering
//! BondSmith `SceneIR` payloads and exact physical bounding-box dimensions inside Windows
//! `EmfPlusDual` Enhanced Metafiles.
//!
//! Compiled and unit-tested on all operating systems so EMF metadata round-tripping
//! is verified continuously on macOS, Linux, and Windows.

/// `[MS-EMF]` `EMR_COMMENT` record type identifier (`0x00000046`).
pub const EMR_COMMENT_RECORD_TYPE: u32 = 0x0000_0046;
/// `[MS-EMF]` `EMR_HEADER` record type identifier (`0x00000001`).
pub const EMR_HEADER_RECORD_TYPE: u32 = 0x0000_0001;
/// `[MS-EMF]` `EMR_EOF` record type identifier (`0x0000000E`).
pub const EMR_EOF_RECORD_TYPE: u32 = 0x0000_000E;

/// 4-byte private application magic inside `EMR_COMMENT` identifying a BondSmith `SceneIR` block.
pub const EMF_GDICOMMENT_MAGIC: [u8; 4] = *b"BFHS";
/// Format version for the v1 `BFHS` `GDICOMMENT` payload envelope (`SceneIR` JSON only).
pub const EMF_GDICOMMENT_VERSION: u32 = 1;
/// Format version for the v2 `BFHS` `GDICOMMENT` payload envelope (`SceneIR` JSON + exact
/// physical bounding-box dimensions in points for lossless PowerPoint / Word scale round-trip).
pub const EMF_GDICOMMENT_VERSION_WITH_BOUNDS: u32 = 2;
/// Largest `scene_json` length whose DWORD-padded v1 `EMR_COMMENT` record (`12 + 12 + len + <=3`)
/// fits inside a 32-bit `[MS-EMF]` record size without wrapping.
pub(crate) const MAX_EMR_COMMENT_SCENE_BYTES: usize = (u32::MAX as usize) - 27;
/// Largest `scene_json` length whose DWORD-padded v2 `EMR_COMMENT` record (`12 + 44 + len + <=3`)
/// fits inside a 32-bit `[MS-EMF]` record size without wrapping.
pub(crate) const MAX_EMR_COMMENT_V2_SCENE_BYTES: usize = (u32::MAX as usize) - 59;

/// Exact conversion factor from `[MS-EMF]` `rclFrame` HIMETRIC units (`0.01 mm`) to PostScript
/// points (`1 in = 25.4 mm = 2540 HIMETRIC = 72 pt`).
const PT_PER_HIMETRIC: f64 = 72.0 / 2_540.0;

/// Exact physical bounding-box dimensions in PostScript points (`1 pt = 1/72 in`) embedded inside
/// a v2 `BFHS` `EMR_COMMENT` record so `Ctrl+C` from PowerPoint -> `Ctrl+V` in BondSmith -> edit
/// -> paste back preserves exact physical scale and origin.
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct EmfPhysicalBounds {
    pub width_pt: f64,
    pub height_pt: f64,
    pub origin_x_pt: f64,
    pub origin_y_pt: f64,
}

impl EmfPhysicalBounds {
    /// Creates physical bounds with origin `(0.0, 0.0)` and the given dimensions in points.
    #[must_use]
    pub const fn from_size(width_pt: f64, height_pt: f64) -> Self {
        Self {
            width_pt,
            height_pt,
            origin_x_pt: 0.0,
            origin_y_pt: 0.0,
        }
    }

    /// Creates physical bounds with explicit dimensions and origin in points.
    #[must_use]
    pub const fn new(width_pt: f64, height_pt: f64, origin_x_pt: f64, origin_y_pt: f64) -> Self {
        Self {
            width_pt,
            height_pt,
            origin_x_pt,
            origin_y_pt,
        }
    }

    /// Returns `true` when every coordinate is finite and both `width_pt` and `height_pt` are
    /// strictly positive.
    #[must_use]
    pub fn is_valid(&self) -> bool {
        self.width_pt.is_finite()
            && self.width_pt > 0.0
            && self.height_pt.is_finite()
            && self.height_pt > 0.0
            && self.origin_x_pt.is_finite()
            && self.origin_y_pt.is_finite()
    }
}

/// Lossless BondSmith `SceneIR` payload extracted from a Windows EMF `BFHS` `EMR_COMMENT` record
/// together with its exact physical bounding-box dimensions in points.
#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct EmfSceneWithBounds {
    /// UTF-8 JSON bytes of the embedded BondSmith `SceneIR`.
    pub scene_json: Vec<u8>,
    /// Exact physical bounding-box dimensions in points, recovered directly from a v2 `BFHS`
    /// `EMR_COMMENT` record or inferred from `EMR_HEADER.rclFrame` for legacy v1 records.
    pub bounds: Option<EmfPhysicalBounds>,
}

impl EmfSceneWithBounds {
    /// Physical width in points, if available.
    #[must_use]
    pub fn width_pt(&self) -> Option<f64> {
        self.bounds.map(|b| b.width_pt)
    }

    /// Physical height in points, if available.
    #[must_use]
    pub fn height_pt(&self) -> Option<f64> {
        self.bounds.map(|b| b.height_pt)
    }

    /// Physical X origin in points, if available.
    #[must_use]
    pub fn origin_x_pt(&self) -> Option<f64> {
        self.bounds.map(|b| b.origin_x_pt)
    }

    /// Physical Y origin in points, if available.
    #[must_use]
    pub fn origin_y_pt(&self) -> Option<f64> {
        self.bounds.map(|b| b.origin_y_pt)
    }
}

/// Encodes a `scene_json` payload into a v1 raw `GDICOMMENT` data block (`BFHS` + version `1` +
/// len + bytes) suitable for passing to Win32 `GdiComment(hdc, len, ptr)`.
#[must_use]
pub fn encode_gdicomment_payload(scene_json: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(12 + scene_json.len());
    out.extend_from_slice(&EMF_GDICOMMENT_MAGIC);
    out.extend_from_slice(&EMF_GDICOMMENT_VERSION.to_le_bytes());
    out.extend_from_slice(&(scene_json.len() as u32).to_le_bytes());
    out.extend_from_slice(scene_json);
    out
}

/// Encodes a `scene_json` payload and exact physical bounding-box dimensions into a v2 raw
/// `GDICOMMENT` data block (`BFHS` + version `2` + 4x `f64` LE + len + bytes).
///
/// Returns `None` if `bounds` has non-finite or non-positive dimensions or `scene_json` exceeds
/// the 32-bit EMF record limit.
#[must_use]
pub fn encode_gdicomment_payload_with_bounds(
    scene_json: &[u8],
    bounds: EmfPhysicalBounds,
) -> Option<Vec<u8>> {
    if !bounds.is_valid() || scene_json.len() > MAX_EMR_COMMENT_V2_SCENE_BYTES {
        return None;
    }
    let scene_len = u32::try_from(scene_json.len()).ok()?;
    let mut out = Vec::with_capacity(44usize.checked_add(scene_json.len())?);
    out.extend_from_slice(&EMF_GDICOMMENT_MAGIC);
    out.extend_from_slice(&EMF_GDICOMMENT_VERSION_WITH_BOUNDS.to_le_bytes());
    out.extend_from_slice(&bounds.width_pt.to_le_bytes());
    out.extend_from_slice(&bounds.height_pt.to_le_bytes());
    out.extend_from_slice(&bounds.origin_x_pt.to_le_bytes());
    out.extend_from_slice(&bounds.origin_y_pt.to_le_bytes());
    out.extend_from_slice(&scene_len.to_le_bytes());
    out.extend_from_slice(scene_json);
    Some(out)
}

/// Decodes a raw `GDICOMMENT` data block (both v1 and v2 `BFHS` envelopes), returning the
/// embedded `SceneIR` JSON bytes and any v2 physical bounding-box dimensions.
#[must_use]
pub fn decode_gdicomment_payload_with_bounds(data: &[u8]) -> Option<EmfSceneWithBounds> {
    if data.len() < 12 || data[0..4] != EMF_GDICOMMENT_MAGIC {
        return None;
    }
    let version = u32::from_le_bytes(data[4..8].try_into().ok()?);
    match version {
        EMF_GDICOMMENT_VERSION => {
            let payload_len = u32::from_le_bytes(data[8..12].try_into().ok()?) as usize;
            let end = 12usize.checked_add(payload_len)?;
            if data.len() < end {
                return None;
            }
            Some(EmfSceneWithBounds {
                scene_json: data[12..end].to_vec(),
                bounds: None,
            })
        }
        EMF_GDICOMMENT_VERSION_WITH_BOUNDS => {
            if data.len() < 44 {
                return None;
            }
            let bounds = EmfPhysicalBounds {
                width_pt: f64::from_le_bytes(data[8..16].try_into().ok()?),
                height_pt: f64::from_le_bytes(data[16..24].try_into().ok()?),
                origin_x_pt: f64::from_le_bytes(data[24..32].try_into().ok()?),
                origin_y_pt: f64::from_le_bytes(data[32..40].try_into().ok()?),
            };
            if !bounds.is_valid() {
                return None;
            }
            let payload_len = u32::from_le_bytes(data[40..44].try_into().ok()?) as usize;
            let end = 44usize.checked_add(payload_len)?;
            if data.len() < end {
                return None;
            }
            Some(EmfSceneWithBounds {
                scene_json: data[44..end].to_vec(),
                bounds: Some(bounds),
            })
        }
        _ => None,
    }
}

/// Decodes a raw `GDICOMMENT` data block produced by [`encode_gdicomment_payload`] or
/// [`encode_gdicomment_payload_with_bounds`].
#[must_use]
pub fn decode_gdicomment_payload(data: &[u8]) -> Option<Vec<u8>> {
    decode_gdicomment_payload_with_bounds(data).map(|decoded| decoded.scene_json)
}

fn wrap_emr_comment_data(data: &[u8]) -> Option<Vec<u8>> {
    let data_size = data.len();
    let padded_data_size = data_size.checked_add(3)? & !3;
    let record_size = 12usize.checked_add(padded_data_size)?;
    let record_size_u32 = u32::try_from(record_size).ok()?;
    let data_size_u32 = u32::try_from(data_size).ok()?;

    let mut rec = Vec::with_capacity(record_size);
    rec.extend_from_slice(&EMR_COMMENT_RECORD_TYPE.to_le_bytes());
    rec.extend_from_slice(&record_size_u32.to_le_bytes());
    rec.extend_from_slice(&data_size_u32.to_le_bytes());
    rec.extend_from_slice(data);
    rec.resize(record_size, 0);
    Some(rec)
}

/// Encodes a complete, DWORD-aligned `[MS-EMF]` `EMR_COMMENT` record wrapping `scene_json` (v1).
#[must_use]
pub fn encode_emr_comment_record(scene_json: &[u8]) -> Vec<u8> {
    let data = encode_gdicomment_payload(scene_json);
    let data_size = data.len();
    let padded_data_size = (data_size + 3) & !3;
    let record_size = 12 + padded_data_size;

    let mut rec = Vec::with_capacity(record_size);
    rec.extend_from_slice(&EMR_COMMENT_RECORD_TYPE.to_le_bytes());
    rec.extend_from_slice(&(record_size as u32).to_le_bytes());
    rec.extend_from_slice(&(data_size as u32).to_le_bytes());
    rec.extend_from_slice(&data);
    rec.resize(record_size, 0);
    rec
}

/// Encodes a complete, DWORD-aligned `[MS-EMF]` `EMR_COMMENT` record wrapping `scene_json` and
/// exact physical bounding-box dimensions (v2 `BFHS`).
#[must_use]
pub fn encode_emr_comment_record_with_bounds(
    scene_json: &[u8],
    bounds: EmfPhysicalBounds,
) -> Option<Vec<u8>> {
    let data = encode_gdicomment_payload_with_bounds(scene_json, bounds)?;
    wrap_emr_comment_data(&data)
}

/// Reads physical bounding-box dimensions in points from an EMF's `EMR_HEADER.rclFrame`
/// (`0.01 mm` HIMETRIC units at byte offset `24..40`), if the header is valid and non-empty.
#[must_use]
pub fn extract_emf_header_bounds_pt(emf: &[u8]) -> Option<EmfPhysicalBounds> {
    if emf.len() < 88 {
        return None;
    }
    let hdr_type = u32::from_le_bytes(emf[0..4].try_into().ok()?);
    let hdr_size = u32::from_le_bytes(emf[4..8].try_into().ok()?) as usize;
    if hdr_type != EMR_HEADER_RECORD_TYPE
        || hdr_size < 88
        || !hdr_size.is_multiple_of(4)
        || hdr_size > emf.len()
    {
        return None;
    }
    let left = i32::from_le_bytes(emf[24..28].try_into().ok()?);
    let top = i32::from_le_bytes(emf[28..32].try_into().ok()?);
    let right = i32::from_le_bytes(emf[32..36].try_into().ok()?);
    let bottom = i32::from_le_bytes(emf[36..40].try_into().ok()?);
    let width_hm = i64::from(right) - i64::from(left);
    let height_hm = i64::from(bottom) - i64::from(top);
    if width_hm <= 0 || height_hm <= 0 {
        return None;
    }
    let bounds = EmfPhysicalBounds {
        width_pt: (width_hm as f64) * PT_PER_HIMETRIC,
        height_pt: (height_hm as f64) * PT_PER_HIMETRIC,
        origin_x_pt: f64::from(left) * PT_PER_HIMETRIC,
        origin_y_pt: f64::from(top) * PT_PER_HIMETRIC,
    };
    bounds.is_valid().then_some(bounds)
}

/// Walks an `[MS-EMF]` byte stream and extracts both the embedded BondSmith `SceneIR` JSON and
/// its exact physical bounding-box dimensions (`width_pt`, `height_pt`, `origin_x_pt`,
/// `origin_y_pt`) from the first matching `EMR_COMMENT` (`BFHS`) record.
///
/// For v2 `BFHS` records, exact IEEE-754 `f64` bounds from the comment payload are returned.
/// For legacy v1 `BFHS` records, bounds are inferred from `EMR_HEADER.rclFrame` when valid.
#[must_use]
pub fn extract_emf_scene_with_bounds(emf: &[u8]) -> Option<EmfSceneWithBounds> {
    let mut offset = 0usize;
    while let Some(hdr_end) = offset.checked_add(8) {
        if hdr_end > emf.len() {
            break;
        }
        let rec_type = u32::from_le_bytes(emf[offset..offset + 4].try_into().ok()?);
        let rec_size = u32::from_le_bytes(emf[offset + 4..hdr_end].try_into().ok()?) as usize;
        let rec_end = offset.checked_add(rec_size)?;
        if rec_size < 8 || !rec_size.is_multiple_of(4) || rec_end > emf.len() {
            return None;
        }

        if rec_type == EMR_COMMENT_RECORD_TYPE && rec_size >= 12 {
            let data_size =
                u32::from_le_bytes(emf[offset + 8..offset + 12].try_into().ok()?) as usize;
            if let Some(payload_end) = 12usize.checked_add(data_size)
                && payload_end <= rec_size
            {
                let data = &emf[offset + 12..offset + payload_end];
                if let Some(mut extracted) = decode_gdicomment_payload_with_bounds(data) {
                    if extracted.bounds.is_none() {
                        extracted.bounds = extract_emf_header_bounds_pt(emf);
                    }
                    return Some(extracted);
                }
            }
        }

        if rec_type == EMR_EOF_RECORD_TYPE {
            break;
        }
        offset = rec_end;
    }
    None
}

/// Walks an `[MS-EMF]` byte stream and extracts the embedded BondSmith `SceneIR` JSON from the
/// first matching `EMR_COMMENT` (`BFHS`) record, if present.
#[must_use]
pub fn extract_scene_from_emf_bytes(emf: &[u8]) -> Option<Vec<u8>> {
    extract_emf_scene_with_bounds(emf).map(|extracted| extracted.scene_json)
}

fn inject_comment_record_into_emf(emf: &[u8], comment: &[u8]) -> Option<Vec<u8>> {
    if emf.len() < 88 {
        return None;
    }
    let hdr_type = u32::from_le_bytes(emf[0..4].try_into().ok()?);
    let hdr_size = u32::from_le_bytes(emf[4..8].try_into().ok()?) as usize;
    if hdr_type != EMR_HEADER_RECORD_TYPE || hdr_size < 88 || hdr_size > emf.len() {
        return None;
    }

    // Locate EMR_EOF record boundary.
    let mut offset = 0usize;
    let mut eof_offset = None;
    while let Some(hdr_end) = offset.checked_add(8) {
        if hdr_end > emf.len() {
            break;
        }
        let rec_type = u32::from_le_bytes(emf[offset..offset + 4].try_into().ok()?);
        let rec_size = u32::from_le_bytes(emf[offset + 4..hdr_end].try_into().ok()?) as usize;
        let rec_end = offset.checked_add(rec_size)?;
        if rec_size < 8 || !rec_size.is_multiple_of(4) || rec_end > emf.len() {
            return None;
        }
        if rec_type == EMR_EOF_RECORD_TYPE {
            eof_offset = Some(offset);
            break;
        }
        offset = rec_end;
    }
    let eof_pos = eof_offset?;

    let comment_len_u32 = u32::try_from(comment.len()).ok()?;
    let mut out = Vec::with_capacity(emf.len().checked_add(comment.len())?);
    out.extend_from_slice(&emf[..eof_pos]);
    out.extend_from_slice(comment);
    out.extend_from_slice(&emf[eof_pos..]);

    // Update EMR_HEADER nBytes (offset 48) and nRecords (offset 52).
    let old_n_bytes = u32::from_le_bytes(out[48..52].try_into().ok()?);
    let old_n_records = u32::from_le_bytes(out[52..56].try_into().ok()?);
    let new_n_bytes = old_n_bytes.checked_add(comment_len_u32)?;
    let new_n_records = old_n_records.checked_add(1)?;
    out[48..52].copy_from_slice(&new_n_bytes.to_le_bytes());
    out[52..56].copy_from_slice(&new_n_records.to_le_bytes());
    Some(out)
}

/// Injects a v1 `EMR_COMMENT` record carrying `scene_json` into an existing EMF byte stream
/// immediately before its terminal `EMR_EOF` record, updating header `nBytes` and `nRecords`.
///
/// Returns `None` if `emf` does not start with a valid `EMR_HEADER` (>= 88 bytes) or lacks `EMR_EOF`.
#[must_use]
pub fn inject_scene_comment_into_emf(emf: &[u8], scene_json: &[u8]) -> Option<Vec<u8>> {
    if scene_json.len() > MAX_EMR_COMMENT_SCENE_BYTES {
        return None;
    }
    let comment = encode_emr_comment_record(scene_json);
    inject_comment_record_into_emf(emf, &comment)
}

/// Injects a v2 `EMR_COMMENT` record carrying `scene_json` and exact physical bounding-box
/// dimensions into an existing EMF byte stream immediately before its terminal `EMR_EOF` record,
/// updating header `nBytes` and `nRecords`.
///
/// Returns `None` if `bounds` is invalid, `scene_json` exceeds the 32-bit record limit, or `emf`
/// is malformed.
#[must_use]
pub fn inject_scene_comment_with_bounds_into_emf(
    emf: &[u8],
    scene_json: &[u8],
    bounds: EmfPhysicalBounds,
) -> Option<Vec<u8>> {
    let comment = encode_emr_comment_record_with_bounds(scene_json, bounds)?;
    inject_comment_record_into_emf(emf, &comment)
}

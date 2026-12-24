//! Pure-Rust `[MS-EMF]` `EMR_COMMENT` (`GDICOMMENT`) helper for embedding and recovering
//! BondSmith `SceneIR` payloads inside Windows `EmfPlusDual` Enhanced Metafiles.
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
/// Format version byte for the `BFHS` `GDICOMMENT` payload envelope.
pub const EMF_GDICOMMENT_VERSION: u32 = 1;
/// Largest `scene_json` length whose DWORD-padded `EMR_COMMENT` record (`12 + 12 + len + <=3`)
/// fits inside a 32-bit `[MS-EMF]` record size without wrapping.
pub(crate) const MAX_EMR_COMMENT_SCENE_BYTES: usize = (u32::MAX as usize) - 27;

/// Encodes a `scene_json` payload into a raw `GDICOMMENT` data block (`BFHS` + version + len + bytes)
/// suitable for passing to Win32 `GdiComment(hdc, len, ptr)`.
#[must_use]
pub fn encode_gdicomment_payload(scene_json: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(12 + scene_json.len());
    out.extend_from_slice(&EMF_GDICOMMENT_MAGIC);
    out.extend_from_slice(&EMF_GDICOMMENT_VERSION.to_le_bytes());
    out.extend_from_slice(&(scene_json.len() as u32).to_le_bytes());
    out.extend_from_slice(scene_json);
    out
}

/// Decodes a raw `GDICOMMENT` data block produced by [`encode_gdicomment_payload`].
#[must_use]
pub fn decode_gdicomment_payload(data: &[u8]) -> Option<Vec<u8>> {
    if data.len() < 12 || data[0..4] != EMF_GDICOMMENT_MAGIC {
        return None;
    }
    let version = u32::from_le_bytes(data[4..8].try_into().ok()?);
    if version != EMF_GDICOMMENT_VERSION {
        return None;
    }
    let payload_len = u32::from_le_bytes(data[8..12].try_into().ok()?) as usize;
    let end = 12usize.checked_add(payload_len)?;
    if data.len() < end {
        return None;
    }
    Some(data[12..end].to_vec())
}

/// Encodes a complete, DWORD-aligned `[MS-EMF]` `EMR_COMMENT` record wrapping `scene_json`.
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

/// Walks an `[MS-EMF]` byte stream and extracts the embedded BondSmith `SceneIR` JSON from the
/// first matching `EMR_COMMENT` (`BFHS`) record, if present.
#[must_use]
pub fn extract_scene_from_emf_bytes(emf: &[u8]) -> Option<Vec<u8>> {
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
                if let Some(scene) = decode_gdicomment_payload(data) {
                    return Some(scene);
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

/// Injects an `EMR_COMMENT` record carrying `scene_json` into an existing EMF byte stream
/// immediately before its terminal `EMR_EOF` record, updating header `nBytes` and `nRecords`.
///
/// Returns `None` if `emf` does not start with a valid `EMR_HEADER` (>= 88 bytes) or lacks `EMR_EOF`.
#[must_use]
pub fn inject_scene_comment_into_emf(emf: &[u8], scene_json: &[u8]) -> Option<Vec<u8>> {
    if emf.len() < 88 || scene_json.len() > MAX_EMR_COMMENT_SCENE_BYTES {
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

    let comment = encode_emr_comment_record(scene_json);
    let comment_len_u32 = u32::try_from(comment.len()).ok()?;
    let mut out = Vec::with_capacity(emf.len().checked_add(comment.len())?);
    out.extend_from_slice(&emf[..eof_pos]);
    out.extend_from_slice(&comment);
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

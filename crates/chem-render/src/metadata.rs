//! Zstandard + Base64 `SceneIR` metadata codec shared by PDF 1.4, SVG `<metadata>`, and PNG `iTXt`.

use std::io::Read as _;

use base64::Engine as _;
use base64::engine::general_purpose::STANDARD;
use chem_model::{SceneGraph, to_canonical_json_string};
use ruzstd::decoding::StreamingDecoder;
use ruzstd::encoding::{CompressionLevel, compress_to_vec};

use crate::RenderError;

/// Canonical PNG `iTXt` keyword.
pub const PNG_SCENE_ITXT_KEYWORD: &str = "BioForHumanityChemScene";
/// Canonical prefix for embedded PDF XMP/Info metadata recovery.
pub const PDF_SCENE_MARKER: &str = "BioForHumanityChemScene:";
/// Upper bound on a decompressed embedded `SceneGraph` JSON (real scenes are KB-sized).
const MAX_SCENE_JSON_BYTES: u64 = 64 * 1024 * 1024;
/// Upper bound on an encoded Base64 payload before decoding into RAM.
const MAX_SCENE_B64_BYTES: usize = 16 * 1024 * 1024;

/// Serializes `scene` to canonical sorted JSON, compresses with Zstandard, and Base64-encodes it.
pub fn encode_scene_zstd_b64(scene: &SceneGraph) -> Result<String, RenderError> {
    let json = to_canonical_json_string(scene)?;
    let compressed = compress_to_vec(json.as_bytes(), CompressionLevel::Fastest);
    Ok(STANDARD.encode(compressed))
}

/// Decodes and validates a Base64 + Zstandard `SceneGraph` payload produced by
/// [`encode_scene_zstd_b64`].
pub fn decode_scene_zstd_b64(encoded: &str) -> Result<SceneGraph, RenderError> {
    let trimmed = encoded.trim();
    if trimmed.len() > MAX_SCENE_B64_BYTES {
        return Err(RenderError::MetadataDecode(format!(
            "embedded scene Base64 payload exceeds the {MAX_SCENE_B64_BYTES}-byte limit"
        )));
    }
    let compressed = STANDARD
        .decode(trimmed)
        .map_err(|e| RenderError::MetadataDecode(format!("base64 decode failed: {e}")))?;
    let mut decoder = StreamingDecoder::new(compressed.as_slice())
        .map_err(|e| RenderError::MetadataDecode(format!("zstd header error: {e}")))?;
    // Decompression-bomb guard: the payload comes from untrusted pasted/opened PDF, PNG or SVG
    // files, and a few hundred bytes of zstd can expand to gigabytes. Cap the inflated JSON.
    let mut json_bytes = Vec::new();
    (&mut decoder)
        .take(MAX_SCENE_JSON_BYTES + 1)
        .read_to_end(&mut json_bytes)
        .map_err(|e| RenderError::MetadataDecode(format!("zstd decompress error: {e}")))?;
    if json_bytes.len() as u64 > MAX_SCENE_JSON_BYTES {
        return Err(RenderError::MetadataDecode(format!(
            "embedded scene exceeds the {MAX_SCENE_JSON_BYTES}-byte decompressed limit"
        )));
    }
    let scene: SceneGraph = serde_json::from_slice(&json_bytes)?;
    scene
        .validate()
        .map_err(|e| RenderError::MetadataDecode(format!("invalid embedded scene: {e}")))?;
    Ok(scene)
}

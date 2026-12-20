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

/// Serializes `scene` to canonical sorted JSON, compresses with Zstandard, and Base64-encodes it.
pub fn encode_scene_zstd_b64(scene: &SceneGraph) -> Result<String, RenderError> {
    let json = to_canonical_json_string(scene)?;
    let compressed = compress_to_vec(json.as_bytes(), CompressionLevel::Fastest);
    Ok(STANDARD.encode(compressed))
}

/// Decodes a Base64 + Zstandard `SceneGraph` payload produced by [`encode_scene_zstd_b64`].
pub fn decode_scene_zstd_b64(encoded: &str) -> Result<SceneGraph, RenderError> {
    let compressed = STANDARD
        .decode(encoded.trim())
        .map_err(|e| RenderError::MetadataDecode(format!("base64 decode failed: {e}")))?;
    let mut decoder = StreamingDecoder::new(compressed.as_slice())
        .map_err(|e| RenderError::MetadataDecode(format!("zstd header error: {e}")))?;
    let mut json_bytes = Vec::new();
    decoder
        .read_to_end(&mut json_bytes)
        .map_err(|e| RenderError::MetadataDecode(format!("zstd decompress error: {e}")))?;
    let scene: SceneGraph = serde_json::from_slice(&json_bytes)?;
    Ok(scene)
}

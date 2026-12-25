//! iOS multi-UTI clipboard payload serializer for `plugin:osi-platform|write_clipboard_multi_uti`.
//!
//! Compiled on all targets so unit tests execute on desktop hosts as well as iOS.

use crate::types::{ClipboardError, ClipboardPayload, ClipboardWritePayload};

/// Multi-representation clipboard payload formatted for the iOS `UIPasteboard` bridge
/// (`plugin:osi-platform|write_clipboard_multi_uti`).
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct IosClipboardPayload {
    pub pdf_base64: String,
    pub svg_string: String,
    pub png_base64: String,
    pub scene_json: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cdx_base64: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cdxml_string: Option<String>,
}

/// Validates `payload` and serializes its multi-UTI representations for iOS `UIPasteboard`:
/// - `pdf_1_4` -> standard RFC 4648 base64 (`pdf_base64`)
/// - `svg` -> UTF-8 string (`svg_string`)
/// - `png_600dpi` -> standard RFC 4648 base64 (`png_base64`)
/// - `scene_json` -> UTF-8 JSON string (`scene_json`)
pub fn serialize_ios_clipboard(
    payload: &ClipboardPayload,
) -> Result<IosClipboardPayload, ClipboardError> {
    payload.validate()?;

    let svg_string = String::from_utf8(payload.svg.clone())
        .map_err(|_| ClipboardError::InvalidPayload("svg must be valid UTF-8".to_owned()))?;
    let scene_json = String::from_utf8(payload.scene_json.clone())
        .map_err(|_| ClipboardError::InvalidPayload("scene_json must be valid UTF-8".to_owned()))?;

    Ok(IosClipboardPayload {
        pdf_base64: encode_base64(&payload.pdf_1_4),
        svg_string,
        png_base64: encode_base64(&payload.png_600dpi),
        scene_json,
        cdx_base64: None,
        cdxml_string: None,
    })
}

/// Validates a full [`ClipboardWritePayload`] (including optional binary `CDX` and `CDXML`) and
/// serializes its multi-UTI representations for iOS `UIPasteboard`.
pub fn serialize_ios_clipboard_write(
    payload: &ClipboardWritePayload,
) -> Result<IosClipboardPayload, ClipboardError> {
    payload.validate()?;

    let svg_string = String::from_utf8(payload.svg.clone())
        .map_err(|_| ClipboardError::InvalidPayload("svg must be valid UTF-8".to_owned()))?;
    let scene_json = String::from_utf8(payload.scene_json.clone())
        .map_err(|_| ClipboardError::InvalidPayload("scene_json must be valid UTF-8".to_owned()))?;

    Ok(IosClipboardPayload {
        pdf_base64: encode_base64(&payload.pdf_1_4),
        svg_string,
        png_base64: encode_base64(&payload.png_600dpi),
        scene_json,
        cdx_base64: payload.cdx_bytes.as_deref().map(encode_base64),
        cdxml_string: payload.cdxml.clone(),
    })
}

/// Pure-Rust RFC 4648 standard base64 encoder (with `=` padding).
fn encode_base64(input: &[u8]) -> String {
    const TABLE: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";

    let mut out = String::with_capacity(input.len().div_ceil(3) * 4);
    let (chunks, remainder) = input.as_chunks::<3>();

    for chunk in chunks {
        let n = ((chunk[0] as u32) << 16) | ((chunk[1] as u32) << 8) | (chunk[2] as u32);
        out.push(TABLE[((n >> 18) & 0x3f) as usize] as char);
        out.push(TABLE[((n >> 12) & 0x3f) as usize] as char);
        out.push(TABLE[((n >> 6) & 0x3f) as usize] as char);
        out.push(TABLE[(n & 0x3f) as usize] as char);
    }

    match remainder {
        [a] => {
            let n = (*a as u32) << 16;
            out.push(TABLE[((n >> 18) & 0x3f) as usize] as char);
            out.push(TABLE[((n >> 12) & 0x3f) as usize] as char);
            out.push('=');
            out.push('=');
        }
        [a, b] => {
            let n = ((*a as u32) << 16) | ((*b as u32) << 8);
            out.push(TABLE[((n >> 18) & 0x3f) as usize] as char);
            out.push(TABLE[((n >> 12) & 0x3f) as usize] as char);
            out.push(TABLE[((n >> 6) & 0x3f) as usize] as char);
            out.push('=');
        }
        _ => {}
    }

    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn decode_base64(input: &str) -> Result<Vec<u8>, String> {
        let bytes = input.as_bytes();
        if !bytes.len().is_multiple_of(4) {
            return Err("base64 length must be a multiple of 4".to_owned());
        }
        let val = |b: u8| -> Result<u8, String> {
            match b {
                b'A'..=b'Z' => Ok(b - b'A'),
                b'a'..=b'z' => Ok(b - b'a' + 26),
                b'0'..=b'9' => Ok(b - b'0' + 52),
                b'+' => Ok(62),
                b'/' => Ok(63),
                _ => Err(format!("invalid base64 byte: {b:#x}")),
            }
        };

        let mut out = Vec::with_capacity((bytes.len() / 4) * 3);
        for chunk in bytes.as_chunks::<4>().0 {
            let c0 = val(chunk[0])? as u32;
            let c1 = val(chunk[1])? as u32;
            match (chunk[2], chunk[3]) {
                (b'=', b'=') => {
                    let n = (c0 << 18) | (c1 << 12);
                    out.push(((n >> 16) & 0xff) as u8);
                }
                (c2_b, b'=') => {
                    let c2 = val(c2_b)? as u32;
                    let n = (c0 << 18) | (c1 << 12) | (c2 << 6);
                    out.push(((n >> 16) & 0xff) as u8);
                    out.push(((n >> 8) & 0xff) as u8);
                }
                (c2_b, c3_b) => {
                    let c2 = val(c2_b)? as u32;
                    let c3 = val(c3_b)? as u32;
                    let n = (c0 << 18) | (c1 << 12) | (c2 << 6) | c3;
                    out.push(((n >> 16) & 0xff) as u8);
                    out.push(((n >> 8) & 0xff) as u8);
                    out.push((n & 0xff) as u8);
                }
            }
        }
        Ok(out)
    }

    #[test]
    fn rfc4648_base64_vectors_and_binary_bytes() {
        let vectors: &[(&[u8], &str)] = &[
            (b"", ""),
            (b"f", "Zg=="),
            (b"fo", "Zm8="),
            (b"foo", "Zm9v"),
            (b"foob", "Zm9vYg=="),
            (b"fooba", "Zm9vYmE="),
            (b"foobar", "Zm9vYmFy"),
        ];
        for (raw, expected) in vectors {
            let encoded = encode_base64(raw);
            assert_eq!(encoded, *expected);
            assert_eq!(decode_base64(&encoded).unwrap(), *raw);
        }

        let all_bytes: Vec<u8> = (0u8..=255).collect();
        let encoded = encode_base64(&all_bytes);
        assert_eq!(decode_base64(&encoded).unwrap(), all_bytes);
    }

    #[test]
    fn serialize_ios_clipboard_round_trip_and_validation() {
        let payload = ClipboardPayload {
            scene_json: br#"{"schema_version":1,"atoms":[{"id":"a_1","element":"C"}]}"#.to_vec(),
            pdf_1_4: b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n%%EOF\n".to_vec(),
            svg: b"<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"24pt\" height=\"24pt\"></svg>"
                .to_vec(),
            png_600dpi: b"\x89PNG\r\n\x1a\n\x00\x00\x00\x0dIHDR\xff\x00\xab".to_vec(),
            emf_plus_dual: None,
        };

        let ios_payload = serialize_ios_clipboard(&payload).expect("valid payload serializes");
        assert_eq!(
            decode_base64(&ios_payload.pdf_base64).expect("valid pdf base64"),
            payload.pdf_1_4
        );
        assert_eq!(
            decode_base64(&ios_payload.png_base64).expect("valid png base64"),
            payload.png_600dpi
        );
        assert_eq!(ios_payload.svg_string.as_bytes(), payload.svg.as_slice());
        assert_eq!(
            ios_payload.scene_json.as_bytes(),
            payload.scene_json.as_slice()
        );

        let mut invalid = payload.clone();
        invalid.pdf_1_4 = b"%PDF-1.7\n%%EOF\n".to_vec();
        assert!(
            serialize_ios_clipboard(&invalid).is_err(),
            "serialize_ios_clipboard must validate payload via ClipboardPayload::validate()"
        );

        let mut cdx = Vec::new();
        cdx.extend_from_slice(crate::types::CDX_MAGIC);
        cdx.extend_from_slice(&[4, 3, 2, 1]);
        cdx.extend_from_slice(&[0; 10]);
        cdx.extend_from_slice(&[0x00, 0x80, 0, 0, 0, 0]);
        cdx.extend_from_slice(&[0x00, 0x00]);
        let cdxml = "<CDXML><page/></CDXML>".to_owned();
        let rich = payload.with_cdx(cdx.clone()).with_cdxml(cdxml.clone());
        let ios_rich =
            serialize_ios_clipboard_write(&rich).expect("valid write payload with CDX/CDXML");
        assert_eq!(
            decode_base64(ios_rich.cdx_base64.as_deref().expect("cdx_base64")).unwrap(),
            cdx
        );
        assert_eq!(ios_rich.cdxml_string.as_deref(), Some(cdxml.as_str()));
    }
}

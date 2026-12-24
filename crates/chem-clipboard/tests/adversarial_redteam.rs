//! Adversarial red-team regression tests for `chem-clipboard` payload validation and the
//! pure-Rust `[MS-EMF]` `EMR_COMMENT` (`GDICOMMENT`) codec: malformed, truncated, oversized and
//! hostile buffers must be rejected (`Err` / `None`), never panic.

use chem_clipboard::{
    ClipboardPayload, decode_gdicomment_payload, encode_emr_comment_record,
    encode_gdicomment_payload, extract_scene_from_emf_bytes, inject_scene_comment_into_emf,
};

const PNG_SIG: &[u8] = &[0x89, b'P', b'N', b'G', 0x0D, 0x0A, 0x1A, 0x0A];

fn good() -> ClipboardPayload {
    ClipboardPayload {
        scene_json: br#"{"schema_version":1}"#.to_vec(),
        pdf_1_4: b"%PDF-1.4\n%\xE2\xE3\xCF\xD3\n".to_vec(),
        svg: br#"<svg xmlns="http://www.w3.org/2000/svg"/>"#.to_vec(),
        png_600dpi: PNG_SIG.to_vec(),
        emf_plus_dual: None,
    }
}

#[test]
fn validate_rejects_every_malformed_representation() {
    assert!(good().validate().is_ok());
    let mut cases: Vec<(&str, ClipboardPayload)> = Vec::new();
    let mut p = good();
    p.scene_json.clear();
    cases.push(("empty scene", p));
    let mut p = good();
    p.scene_json = vec![0xC3, 0x28, 0xFF];
    cases.push(("non-utf8 scene", p));
    let mut p = good();
    p.pdf_1_4 = b"%PDF-1.7\n".to_vec();
    cases.push(("pdf 1.7", p));
    let mut p = good();
    p.pdf_1_4.clear();
    cases.push(("empty pdf", p));
    let mut p = good();
    p.pdf_1_4 = b"%PDF-1.".to_vec();
    cases.push(("truncated pdf header", p));
    let mut p = good();
    p.svg = vec![0xFF, 0xFE];
    cases.push(("non-utf8 svg", p));
    let mut p = good();
    p.svg = b"<html/>".to_vec();
    cases.push(("no svg root", p));
    let mut p = good();
    p.png_600dpi = PNG_SIG[..7].to_vec();
    cases.push(("truncated png sig", p));
    let mut p = good();
    p.png_600dpi.clear();
    cases.push(("empty png", p));
    for (tag, p) in cases {
        assert!(p.validate().is_err(), "{tag} accepted");
    }
    // Huge but well-formed payloads are fine (no size-dependent panic).
    let mut p = good();
    p.scene_json = format!("\"{}\"", "x".repeat(8 * 1024 * 1024)).into_bytes();
    assert!(p.validate().is_ok());
}

fn minimal_emf() -> Vec<u8> {
    // 88-byte EMR_HEADER + 20-byte EMR_EOF.
    let mut emf = vec![0u8; 88];
    emf[0..4].copy_from_slice(&1u32.to_le_bytes());
    emf[4..8].copy_from_slice(&88u32.to_le_bytes());
    emf[40..44].copy_from_slice(&0x464D_4520u32.to_le_bytes()); // " EMF"
    emf[48..52].copy_from_slice(&108u32.to_le_bytes());
    emf[52..56].copy_from_slice(&2u32.to_le_bytes());
    let mut eof = vec![0u8; 20];
    eof[0..4].copy_from_slice(&0x0Eu32.to_le_bytes());
    eof[4..8].copy_from_slice(&20u32.to_le_bytes());
    emf.extend_from_slice(&eof);
    emf
}

#[test]
fn gdicomment_codec_rejects_truncated_and_hostile_lengths() {
    let scene = br#"{"atoms":[]}"#;
    let enc = encode_gdicomment_payload(scene);
    assert_eq!(decode_gdicomment_payload(&enc).as_deref(), Some(&scene[..]));
    for cut in 0..enc.len() {
        assert!(
            decode_gdicomment_payload(&enc[..cut]).is_none(),
            "cut {cut}"
        );
    }
    let mut lie = enc.clone();
    lie[8..12].copy_from_slice(&u32::MAX.to_le_bytes());
    assert!(decode_gdicomment_payload(&lie).is_none());
    let mut bad_ver = enc.clone();
    bad_ver[4] = 9;
    assert!(decode_gdicomment_payload(&bad_ver).is_none());
    assert!(decode_gdicomment_payload(&[]).is_none());
}

#[test]
fn emf_walk_and_inject_never_panic_on_malformed_streams() {
    let scene = br#"{"schema_version":1}"#;
    let emf = minimal_emf();
    let with = inject_scene_comment_into_emf(&emf, scene).expect("inject");
    assert_eq!(
        extract_scene_from_emf_bytes(&with).as_deref(),
        Some(&scene[..])
    );

    for cut in 0..with.len() {
        let _ = extract_scene_from_emf_bytes(&with[..cut]);
        let _ = inject_scene_comment_into_emf(&with[..cut], scene);
    }
    for i in 0..with.len() {
        for v in [0x00u8, 0xFF, 0x07] {
            let mut b = with.clone();
            b[i] = v;
            let _ = extract_scene_from_emf_bytes(&b);
            let _ = inject_scene_comment_into_emf(&b, scene);
        }
    }
    // Record size lying past the end, zero-size records, misaligned sizes.
    let mut lie = emf.clone();
    lie[4..8].copy_from_slice(&u32::MAX.to_le_bytes());
    assert!(inject_scene_comment_into_emf(&lie, scene).is_none());
    let mut zero = emf.clone();
    zero[92..96].copy_from_slice(&0u32.to_le_bytes());
    assert!(inject_scene_comment_into_emf(&zero, scene).is_none());
    assert!(extract_scene_from_emf_bytes(&[]).is_none());
    // An EMR_COMMENT record whose data_size exceeds the record is ignored.
    let mut rec = encode_emr_comment_record(scene);
    rec[8..12].copy_from_slice(&u32::MAX.to_le_bytes());
    assert!(extract_scene_from_emf_bytes(&rec).is_none());
    // nBytes overflow on inject is reported, not wrapped.
    let mut full = emf.clone();
    full[48..52].copy_from_slice(&u32::MAX.to_le_bytes());
    assert!(inject_scene_comment_into_emf(&full, scene).is_none());

    // 32-bit `usize` wrap vectors: `rec_size = 0xFFFF_FFFC` (4-byte aligned, wraps `offset + rec_size`
    // on 32-bit targets) and `data_size = 0xFFFF_FFF8` (wraps `12 + data_size` on 32-bit targets).
    let mut wrap_rec = minimal_emf();
    wrap_rec[88..92].copy_from_slice(&0x0000_0046u32.to_le_bytes()); // EMR_COMMENT at offset 88
    wrap_rec[92..96].copy_from_slice(&0xFFFF_FFFCu32.to_le_bytes());
    assert!(extract_scene_from_emf_bytes(&wrap_rec).is_none());
    assert!(inject_scene_comment_into_emf(&wrap_rec, scene).is_none());

    let mut wrap_data = encode_emr_comment_record(scene);
    wrap_data[8..12].copy_from_slice(&0xFFFF_FFF8u32.to_le_bytes());
    assert!(extract_scene_from_emf_bytes(&wrap_data).is_none());
}

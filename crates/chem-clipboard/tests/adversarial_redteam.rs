//! Adversarial red-team regression tests for `chem-clipboard` payload validation and the
//! pure-Rust `[MS-EMF]` `EMR_COMMENT` (`GDICOMMENT`) codec: malformed, truncated, oversized and
//! hostile buffers must be rejected (`Err` / `None`), never panic.

use chem_clipboard::{
    CDX_MAGIC, ClipboardPayload, ClipboardPlatform, EmfPhysicalBounds, decode_gdicomment_payload,
    decode_gdicomment_payload_with_bounds, encode_emr_comment_record,
    encode_emr_comment_record_with_bounds, encode_gdicomment_payload,
    encode_gdicomment_payload_with_bounds, extract_emf_scene_with_bounds,
    extract_scene_from_emf_bytes, inject_scene_comment_into_emf,
    inject_scene_comment_with_bounds_into_emf, resolve_smart_paste_offers, validate_cdx_bytes,
    validate_cdxml_str,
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

#[test]
fn v2_bfhs_bounds_codec_rejects_malformed_truncated_and_non_finite_bounds() {
    let scene = br#"{"schema_version":1,"atoms":[{"id":"a_1","element":"C"}]}"#;
    let bounds = EmfPhysicalBounds::new(144.25, 72.5, -8.75, 3.125);

    let enc = encode_gdicomment_payload_with_bounds(scene, bounds).expect("encode v2");
    let dec = decode_gdicomment_payload_with_bounds(&enc).expect("decode v2");
    assert_eq!(dec.scene_json, scene);
    assert_eq!(dec.bounds, Some(bounds));

    for cut in 0..enc.len() {
        assert!(
            decode_gdicomment_payload_with_bounds(&enc[..cut]).is_none(),
            "v2 cut {cut}"
        );
    }

    // Hostile length at offset 40..44.
    let mut lie = enc.clone();
    lie[40..44].copy_from_slice(&u32::MAX.to_le_bytes());
    assert!(decode_gdicomment_payload_with_bounds(&lie).is_none());

    // Non-finite or non-positive physical bounds must be rejected on both encode and decode.
    for bad in [
        EmfPhysicalBounds::new(0.0, 10.0, 0.0, 0.0),
        EmfPhysicalBounds::new(-1.0, 10.0, 0.0, 0.0),
        EmfPhysicalBounds::new(10.0, 0.0, 0.0, 0.0),
        EmfPhysicalBounds::new(f64::NAN, 10.0, 0.0, 0.0),
        EmfPhysicalBounds::new(f64::INFINITY, 10.0, 0.0, 0.0),
        EmfPhysicalBounds::new(10.0, 10.0, f64::NEG_INFINITY, 0.0),
        EmfPhysicalBounds::new(10.0, 10.0, 0.0, f64::NAN),
    ] {
        assert!(encode_gdicomment_payload_with_bounds(scene, bad).is_none());
        assert!(encode_emr_comment_record_with_bounds(scene, bad).is_none());
    }

    // Corrupt width_pt in an already-encoded v2 payload to NaN and -1.0 -> rejected on decode.
    for bad_w in [f64::NAN, f64::INFINITY, -5.0, 0.0] {
        let mut corrupt = enc.clone();
        corrupt[8..16].copy_from_slice(&bad_w.to_le_bytes());
        assert!(decode_gdicomment_payload_with_bounds(&corrupt).is_none());
    }

    let emf = minimal_emf();
    let with_v2 =
        inject_scene_comment_with_bounds_into_emf(&emf, scene, bounds).expect("inject v2");
    let extracted = extract_emf_scene_with_bounds(&with_v2).expect("extract v2");
    assert_eq!(extracted.scene_json, scene);
    assert_eq!(extracted.bounds, Some(bounds));

    for cut in 0..with_v2.len() {
        let _ = extract_emf_scene_with_bounds(&with_v2[..cut]);
    }
}

#[test]
fn cdx_and_cdxml_validators_reject_hostile_inputs_without_panicking() {
    // Valid minimal CDX (28-byte preamble + 0x0000 terminator).
    let mut valid_cdx = Vec::new();
    valid_cdx.extend_from_slice(CDX_MAGIC);
    valid_cdx.extend_from_slice(&[4, 3, 2, 1]);
    valid_cdx.extend_from_slice(&[0; 10]);
    valid_cdx.extend_from_slice(&[0x00, 0x80, 0, 0, 0, 0]);
    valid_cdx.extend_from_slice(&[0x00, 0x00]);
    assert!(validate_cdx_bytes(&valid_cdx).is_ok());

    for cut in 0..valid_cdx.len() {
        assert!(
            validate_cdx_bytes(&valid_cdx[..cut]).is_err(),
            "truncated CDX ({cut} bytes) must be rejected"
        );
    }

    // Hostile extended property length (`0xFFFF` + `u32::MAX`) must not wrap or panic.
    let mut ext_overflow = valid_cdx[..28].to_vec();
    ext_overflow.extend_from_slice(&0x0700u16.to_le_bytes()); // PROP_TEXT
    ext_overflow.extend_from_slice(&0xFFFFu16.to_le_bytes()); // extended length marker
    ext_overflow.extend_from_slice(&u32::MAX.to_le_bytes());
    assert!(validate_cdx_bytes(&ext_overflow).is_err());

    // Deep nesting bomb (> 64 open objects).
    let mut deep = valid_cdx[..28].to_vec();
    for i in 0u32..70 {
        deep.extend_from_slice(&0x8001u16.to_le_bytes());
        deep.extend_from_slice(&i.to_le_bytes());
    }
    assert!(validate_cdx_bytes(&deep).is_err());

    // Malformed CDXML inputs.
    for bad_xml in [
        "",
        "   ",
        "<svg/>",
        "<CDXML",
        "<CDXML><page/>",
        "<CDXML_FAKE></CDXML_FAKE>",
    ] {
        assert!(validate_cdxml_str(bad_xml).is_err(), "{bad_xml:?}");
    }

    // ClipboardWritePayload validation propagates CDX/CDXML errors cleanly.
    assert!(good().with_cdx(ext_overflow.clone()).validate().is_err());
    assert!(good().with_cdxml("<CDXML".to_owned()).validate().is_err());
    assert!(
        good()
            .with_cdx(valid_cdx)
            .with_cdxml("<CDXML><page/></CDXML>".to_owned())
            .validate()
            .is_ok()
    );

    // Smart Paste rejects hostile CDX without panicking.
    let res = resolve_smart_paste_offers(
        ClipboardPlatform::Windows,
        &[(chem_clipboard::WIN_FORMAT_CDX, &ext_overflow)],
    );
    assert!(res.is_empty());
}

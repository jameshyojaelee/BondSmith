//! Integration tests verifying native binary `CDX` (`VjCD0100`) & `CDXML` OS clipboard support,
//! canonical macOS/Windows/Linux format tables, Smart Paste priority resolution, malformed CDX
//! rejection without panicking, and 2-second PowerPoint EMF `BFHS` `EMR_COMMENT` lossless
//! `SceneIR` + exact physical bounding-box round-trips.

use chem_clipboard::emf::{
    EmfFill, EmfPrimitive, EmfStroke, EmfVectorDoc, WindowsVectorFormat,
    encode_emf_from_primitives, encode_emf_from_primitives_with_bounds,
    encode_emf_vector_document, encode_emf_vector_document_with_origin, ensure_scene_comment,
    windows_vector_format_order,
};
use chem_clipboard::{
    CDX_MAGIC, ClipboardPayload, ClipboardPlatform, ClipboardReadResult, ClipboardWritePayload,
    CopyProfile, EMF_GDICOMMENT_MAGIC, EMF_GDICOMMENT_VERSION_WITH_BOUNDS, EmfPhysicalBounds,
    LINUX_CDX_MIMES, LINUX_CDXML_MIMES, MACOS_CDX_UTIS, MACOS_CDXML_UTIS, MIME_CDX, MIME_CDXML,
    MIME_MOL, MIME_PDF, MIME_PLAIN_TEXT, MIME_PNG, MIME_SCENE, MIME_SVG, SmartPasteContent,
    SmartPastePriority, UTI_CDX, UTI_CDX_LEGACY, UTI_CDXML, UTI_CDXML_TEXT, UTI_MOL, UTI_PDF,
    UTI_PLAIN_TEXT, UTI_PNG, UTI_SCENE, UTI_SVG, UTI_TIFF_FORBIDDEN, WIN_CDX_FORMATS,
    WIN_CDXML_FORMATS, WIN_FORMAT_CDX, WIN_FORMAT_CDXML, WIN_FORMAT_CDXML_ALT,
    WIN_FORMAT_EMF_LABEL, WIN_FORMAT_MOL, WIN_FORMAT_PNG, WIN_FORMAT_SCENE, WIN_FORMAT_SVG,
    decode_gdicomment_payload, decode_gdicomment_payload_with_bounds,
    encode_gdicomment_payload_with_bounds, extract_emf_scene_with_bounds,
    extract_scene_from_emf_bytes, inject_scene_comment_into_emf,
    inject_scene_comment_with_bounds_into_emf, resolve_smart_paste_offers,
    resolve_smart_paste_with, serialize_ios_clipboard_write, validate_cdx_bytes,
    validate_cdxml_str,
};

const PNG_SIG: &[u8] = b"\x89PNG\r\n\x1a\n";
const SAMPLE_SCENE: &[u8] =
    br#"{"schema_version":1,"style_id":"acs_journal_14_4pt","atoms":[{"id":"a_1","element":"C"}]}"#;
const SAMPLE_CDXML: &str = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML CreationProgram="BondSmith"><page id="1"><fragment id="2"><n id="3" p="10 10"/></fragment></page></CDXML>"#;
const SAMPLE_MOL: &str = "\n  BondSmith\n\n  1  0  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n";
const PLAIN_SVG: &[u8] = b"<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"40pt\" height=\"20pt\"><rect width=\"40\" height=\"20\"/></svg>";
const ANNOTATED_SVG: &[u8] = b"<svg xmlns=\"http://www.w3.org/2000/svg\"><metadata><bondsmith:scene>{\"schema_version\":1}</bondsmith:scene></metadata></svg>";
const PLAIN_PDF: &[u8] = b"%PDF-1.4\n% plain graphic\n%%EOF\n";
const ANNOTATED_PDF: &[u8] = b"%PDF-1.4\nBioForHumanityChemScene:AAAA\n%%EOF\n";

/// Builds a structurally valid binary CDX (`VjCD0100`) stream containing a document, a creation
/// program property, a nested page/fragment/node hierarchy, and proper `0x0000` terminators.
fn sample_valid_cdx() -> Vec<u8> {
    let mut cdx = Vec::new();
    // 28-byte standard CDX preamble.
    cdx.extend_from_slice(CDX_MAGIC); // "VjCD0100"
    cdx.extend_from_slice(&[0x04, 0x03, 0x02, 0x01]);
    cdx.extend_from_slice(&[0u8; 10]);
    cdx.extend_from_slice(&0x8000u16.to_le_bytes()); // OBJ_DOCUMENT
    cdx.extend_from_slice(&0u32.to_le_bytes());

    // PROP_CREATION_PROGRAM (0x0003)
    let creator = b"\0\0ChemDraw";
    cdx.extend_from_slice(&0x0003u16.to_le_bytes());
    cdx.extend_from_slice(&(creator.len() as u16).to_le_bytes());
    cdx.extend_from_slice(creator);

    // OBJ_PAGE (0x8001) -> OBJ_FRAGMENT (0x8003) -> OBJ_NODE (0x8004)
    cdx.extend_from_slice(&0x8001u16.to_le_bytes());
    cdx.extend_from_slice(&1u32.to_le_bytes());
    cdx.extend_from_slice(&0x8003u16.to_le_bytes());
    cdx.extend_from_slice(&2u32.to_le_bytes());
    cdx.extend_from_slice(&0x8004u16.to_le_bytes());
    cdx.extend_from_slice(&3u32.to_le_bytes());
    // PROP_ELEMENT (0x0402) = carbon (6)
    cdx.extend_from_slice(&0x0402u16.to_le_bytes());
    cdx.extend_from_slice(&2u16.to_le_bytes());
    cdx.extend_from_slice(&6u16.to_le_bytes());
    // Close NODE, FRAGMENT, PAGE, DOCUMENT.
    cdx.extend_from_slice(&0x0000u16.to_le_bytes());
    cdx.extend_from_slice(&0x0000u16.to_le_bytes());
    cdx.extend_from_slice(&0x0000u16.to_le_bytes());
    cdx.extend_from_slice(&0x0000u16.to_le_bytes());
    cdx
}

fn make_png_with_chunk(ctype: &[u8; 4], data: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    out.extend_from_slice(PNG_SIG);
    out.extend_from_slice(&(data.len() as u32).to_be_bytes());
    out.extend_from_slice(ctype);
    out.extend_from_slice(data);
    out.extend_from_slice(&[0u8; 4]);
    out.extend_from_slice(&0u32.to_be_bytes());
    out.extend_from_slice(b"IEND");
    out.extend_from_slice(&[0u8; 4]);
    out
}

fn plain_png() -> Vec<u8> {
    make_png_with_chunk(b"IHDR", &[0u8; 13])
}

fn annotated_png() -> Vec<u8> {
    let mut itxt = b"BioForHumanityChemScene\0\0\0\0\0{\"schema_version\":1}".to_vec();
    if itxt.is_empty() {
        itxt.push(0);
    }
    make_png_with_chunk(b"iTXt", &itxt)
}

fn sample_legacy_payload() -> ClipboardPayload {
    ClipboardPayload {
        scene_json: SAMPLE_SCENE.to_vec(),
        pdf_1_4: PLAIN_PDF.to_vec(),
        svg: PLAIN_SVG.to_vec(),
        png_600dpi: plain_png(),
        emf_plus_dual: None,
    }
}

// =================================================================================================
// (a) CDX (`VjCD0100`) + CDXML priority selection in smart-paste ahead of raster fallback
// =================================================================================================

#[test]
fn smart_paste_priority_ladder_recovers_live_chemistry_across_all_tiers() {
    let cdx = sample_valid_cdx();
    let raster_png = plain_png();
    let bondsmith_png = annotated_png();
    let bounds = EmfPhysicalBounds::new(144.0, 72.0, -4.5, 2.25);
    let emf = encode_emf_from_primitives_with_bounds(
        bounds,
        None,
        &[EmfPrimitive::Stroke(EmfStroke::new(
            vec![[1.0, 1.0], [20.0, 10.0]],
            0.6,
            [0, 0, 0, 255],
        ))],
        Some(SAMPLE_SCENE),
    )
    .expect("encode EMF with bounds");

    // Full Windows priority chain:
    // BondSmith Scene > CDX > CDXML > MOL/SDF > EMF/SVG/PNG SceneIR > SMILES/InChI/Name > Fallback Graphic
    let win_tiers: Vec<(&str, Vec<u8>)> = vec![
        (WIN_FORMAT_PNG, raster_png.clone()),
        ("CF_UNICODETEXT", b"CC(=O)Oc1ccccc1C(=O)O".to_vec()),
        (WIN_FORMAT_PNG, bondsmith_png.clone()),
        (WIN_FORMAT_SVG, ANNOTATED_SVG.to_vec()),
        (WIN_FORMAT_EMF_LABEL, emf.clone()),
        (WIN_FORMAT_MOL, SAMPLE_MOL.as_bytes().to_vec()),
        (WIN_FORMAT_CDXML, SAMPLE_CDXML.as_bytes().to_vec()),
        (WIN_FORMAT_CDX, cdx.clone()),
        (WIN_FORMAT_SCENE, SAMPLE_SCENE.to_vec()),
    ];

    // 1. Only fallback raster PNG -> FallbackGraphic.
    let t1 = resolve_smart_paste_offers(
        ClipboardPlatform::Windows,
        &[(WIN_FORMAT_PNG, &raster_png)],
    );
    assert_eq!(t1.priority, SmartPastePriority::FallbackGraphic);
    assert_eq!(t1.png.as_deref(), Some(raster_png.as_slice()));

    // 2. SMILES text beats unannotated raster PNG.
    let t2 = resolve_smart_paste_offers(
        ClipboardPlatform::Windows,
        &[
            (WIN_FORMAT_PNG, &raster_png),
            ("CF_UNICODETEXT", b"CC(=O)Oc1ccccc1C(=O)O"),
        ],
    );
    assert_eq!(t2.priority, SmartPastePriority::PlainText);
    assert_eq!(t2.plain_text.as_deref(), Some("CC(=O)Oc1ccccc1C(=O)O"));

    // 3. Embedded EMF SceneIR beats SMILES text and annotated SVG/PNG and carries physical bounds.
    let t3 = resolve_smart_paste_offers(
        ClipboardPlatform::Windows,
        &[
            ("CF_UNICODETEXT", b"CC(=O)Oc1ccccc1C(=O)O"),
            (WIN_FORMAT_PNG, &bondsmith_png),
            (WIN_FORMAT_SVG, ANNOTATED_SVG),
            (WIN_FORMAT_EMF_LABEL, &emf),
        ],
    );
    assert_eq!(t3.priority, SmartPastePriority::EmbeddedSceneIr);
    assert_eq!(t3.scene_json.as_deref(), Some(SAMPLE_SCENE));
    assert_eq!(t3.emf_bounds_pt, Some(bounds));

    // 4. MOL/SDF beats embedded EMF SceneIR and raster fallback.
    let t4 = resolve_smart_paste_offers(
        ClipboardPlatform::Windows,
        &[
            (WIN_FORMAT_PNG, &raster_png),
            (WIN_FORMAT_EMF_LABEL, &emf),
            (WIN_FORMAT_MOL, SAMPLE_MOL.as_bytes()),
        ],
    );
    assert_eq!(t4.priority, SmartPastePriority::MolSdf);
    assert_eq!(t4.mol_sdf.as_deref(), Some(SAMPLE_MOL));

    // 5. CDXML beats MOL/SDF, embedded SceneIR, SMILES, and raster fallback.
    let t5 = resolve_smart_paste_offers(
        ClipboardPlatform::Windows,
        &[
            (WIN_FORMAT_PNG, &raster_png),
            (WIN_FORMAT_EMF_LABEL, &emf),
            (WIN_FORMAT_MOL, SAMPLE_MOL.as_bytes()),
            (WIN_FORMAT_CDXML_ALT, SAMPLE_CDXML.as_bytes()),
        ],
    );
    assert_eq!(t5.priority, SmartPastePriority::Cdxml);
    assert_eq!(t5.cdxml.as_deref(), Some(SAMPLE_CDXML));
    assert_eq!(t5.source_format.as_deref(), Some(WIN_FORMAT_CDXML_ALT));

    // 6. Binary CDX (`VjCD0100`) beats CDXML, MOL/SDF, EMF SceneIR, SMILES, and raster fallback.
    let offers_no_scene: Vec<(&str, &[u8])> = win_tiers[..win_tiers.len() - 1]
        .iter()
        .map(|(k, v)| (*k, v.as_slice()))
        .collect();
    let t6 = resolve_smart_paste_offers(ClipboardPlatform::Windows, &offers_no_scene);
    assert_eq!(t6.priority, SmartPastePriority::Cdx);
    assert_eq!(t6.cdx_bytes.as_deref(), Some(cdx.as_slice()));
    assert_eq!(t6.source_format.as_deref(), Some(WIN_FORMAT_CDX));

    // 7. Native BondSmith Scene beats everything (including CDX and CDXML) and short-circuits.
    let mut fetched = Vec::new();
    let t7 = resolve_smart_paste_with(ClipboardPlatform::Windows, |fmt| {
        fetched.push(fmt.to_owned());
        win_tiers
            .iter()
            .find(|(k, _)| *k == fmt)
            .map(|(_, v)| v.clone())
    });
    assert_eq!(t7.priority, SmartPastePriority::BondSmithScene);
    assert_eq!(t7.scene_json.as_deref(), Some(SAMPLE_SCENE));
    assert_eq!(
        fetched,
        vec![WIN_FORMAT_SCENE],
        "BondSmith Scene tier must short-circuit without triggering delayed lower-priority formats"
    );

    // Same CDX > CDXML > raster PNG guarantee on macOS and Linux.
    for (platform, cdx_fmt, cdxml_fmt, png_fmt) in [
        (ClipboardPlatform::MacOs, UTI_CDX, UTI_CDXML, UTI_PNG),
        (
            ClipboardPlatform::MacOs,
            UTI_CDX_LEGACY,
            UTI_CDXML_TEXT,
            UTI_PNG,
        ),
        (ClipboardPlatform::Linux, MIME_CDX, MIME_CDXML, MIME_PNG),
    ] {
        let with_cdx = resolve_smart_paste_offers(
            platform,
            &[
                (png_fmt, &raster_png),
                (cdxml_fmt, SAMPLE_CDXML.as_bytes()),
                (cdx_fmt, &cdx),
            ],
        );
        assert_eq!(with_cdx.priority, SmartPastePriority::Cdx);
        assert_eq!(with_cdx.cdx_bytes.as_deref(), Some(cdx.as_slice()));
        assert_eq!(with_cdx.source_format.as_deref(), Some(cdx_fmt));

        let cdxml_only = resolve_smart_paste_offers(
            platform,
            &[(png_fmt, &raster_png), (cdxml_fmt, SAMPLE_CDXML.as_bytes())],
        );
        assert_eq!(cdxml_only.priority, SmartPastePriority::Cdxml);
        assert_eq!(cdxml_only.cdxml.as_deref(), Some(SAMPLE_CDXML));
        assert_eq!(
            cdxml_only.into_legacy_read_result(),
            ClipboardReadResult::PlainText(SAMPLE_CDXML.to_owned())
        );
    }

    // Annotated PDF SceneIR beats plain-text SMILES on macOS & Linux.
    let mac_pdf = resolve_smart_paste_offers(
        ClipboardPlatform::MacOs,
        &[
            (UTI_PLAIN_TEXT, b"c1ccccc1"),
            (UTI_SVG, PLAIN_SVG),
            (UTI_PDF, ANNOTATED_PDF),
        ],
    );
    assert_eq!(mac_pdf.priority, SmartPastePriority::EmbeddedSceneIr);
    assert_eq!(mac_pdf.pdf.as_deref(), Some(ANNOTATED_PDF));
}

#[test]
fn backwards_compatible_payload_builders_and_serde_defaults_work() {
    let cdx = sample_valid_cdx();
    let legacy = sample_legacy_payload();
    assert!(legacy.validate().is_ok());

    // Builder helpers upgrade legacy ClipboardPayload without breaking existing struct literals.
    let rich: ClipboardWritePayload = legacy
        .clone()
        .with_cdx(cdx.clone())
        .with_cdxml(SAMPLE_CDXML.to_owned());
    assert!(rich.validate().is_ok());
    assert_eq!(rich.cdx_bytes.as_deref(), Some(cdx.as_slice()));
    assert_eq!(rich.cdxml.as_deref(), Some(SAMPLE_CDXML));

    // `From<ClipboardPayload>` defaults `cdx_bytes` and `cdxml` to `None`.
    let from_legacy: ClipboardWritePayload = legacy.into();
    assert!(from_legacy.cdx_bytes.is_none());
    assert!(from_legacy.cdxml.is_none());

    // iOS payload serialization carries optional CDX base64 + CDXML string cleanly.
    let ios = serialize_ios_clipboard_write(&rich).expect("serialize iOS write payload");
    assert!(ios.cdx_base64.is_some());
    assert_eq!(ios.cdxml_string.as_deref(), Some(SAMPLE_CDXML));

    // `SmartPasteContent` default-constructed fields work cleanly with partial JSON/serde.
    let empty_content = SmartPasteContent::empty();
    assert!(empty_content.is_empty());
    assert_eq!(empty_content.cdx_bytes, None);
    assert_eq!(empty_content.cdxml, None);
}

// =================================================================================================
// (b) macOS / Windows / Linux format table registration & order
// =================================================================================================

#[test]
fn macos_windows_and_linux_format_tables_match_canonical_cdx_cdxml_specs() {
    const EXPECTED_WIRE_CDX: &str = concat!("Chem", "Draw Interchange Format");
    const EXPECTED_WIRE_CDXML: &str = concat!("Chem", "Draw XML Format");

    // 1. macOS UTIs.
    assert_eq!(UTI_CDX_LEGACY, EXPECTED_WIRE_CDX);
    assert_eq!(MACOS_CDX_UTIS, ["com.cambridgesoft.cdx", EXPECTED_WIRE_CDX]);
    assert_eq!(
        MACOS_CDXML_UTIS,
        ["com.cambridgesoft.cdxml", "com.cambridgesoft.cdxml.text"]
    );
    assert_eq!(
        CopyProfile::UniversalMac.macos_uti_order_with_chem(),
        [
            UTI_SCENE,
            "com.cambridgesoft.cdx",
            EXPECTED_WIRE_CDX,
            "com.cambridgesoft.cdxml",
            "com.cambridgesoft.cdxml.text",
            UTI_PDF,
            UTI_SVG,
            UTI_PNG,
        ]
    );
    assert_eq!(
        CopyProfile::MsOfficeSvgFirst.macos_uti_order_with_chem(),
        [
            UTI_SCENE,
            "com.cambridgesoft.cdx",
            EXPECTED_WIRE_CDX,
            "com.cambridgesoft.cdxml",
            "com.cambridgesoft.cdxml.text",
            UTI_SVG,
            UTI_PDF,
            UTI_PNG,
        ]
    );
    for list in [
        CopyProfile::UniversalMac.macos_uti_order_with_chem(),
        CopyProfile::MsOfficeSvgFirst.macos_uti_order_with_chem(),
    ] {
        assert!(!list.contains(&UTI_TIFF_FORBIDDEN));
        assert!(!list.contains(&UTI_PLAIN_TEXT));
    }

    // 2. Windows passive registered clipboard formats (strictly zero COM/OLE2 IOleObject!).
    assert_eq!(WIN_FORMAT_CDX, EXPECTED_WIRE_CDX);
    assert_eq!(WIN_FORMAT_CDXML, EXPECTED_WIRE_CDXML);
    assert_eq!(WIN_CDX_FORMATS, [EXPECTED_WIRE_CDX]);
    assert_eq!(WIN_CDXML_FORMATS, [EXPECTED_WIRE_CDXML, "CDXML"]);
    let win_custom = CopyProfile::UniversalMac.windows_custom_format_order_with_chem();
    assert_eq!(
        win_custom,
        [
            WIN_FORMAT_SCENE,
            EXPECTED_WIRE_CDX,
            EXPECTED_WIRE_CDXML,
            "CDXML",
            WIN_FORMAT_SVG,
            WIN_FORMAT_PNG,
        ]
    );
    for fmt in win_custom
        .iter()
        .chain(ClipboardPlatform::Windows.smart_paste_format_order().iter())
    {
        let lower = fmt.to_ascii_lowercase();
        assert!(
            !lower.contains("ole")
                && !lower.contains("embed source")
                && !lower.contains("embedded object")
                && !lower.contains("object descriptor"),
            "Windows clipboard must stay strictly passive with zero COM/OLE2 format `{fmt}`"
        );
    }
    assert_eq!(
        windows_vector_format_order(CopyProfile::UniversalMac),
        [
            WindowsVectorFormat::Scene,
            WindowsVectorFormat::Cdx,
            WindowsVectorFormat::Cdxml,
            WindowsVectorFormat::CdxmlAlt,
            WindowsVectorFormat::EnhMetafile,
            WindowsVectorFormat::Svg,
            WindowsVectorFormat::Png,
            WindowsVectorFormat::Dib,
        ]
    );
    assert_eq!(
        windows_vector_format_order(CopyProfile::MsOfficeSvgFirst),
        [
            WindowsVectorFormat::Scene,
            WindowsVectorFormat::Cdx,
            WindowsVectorFormat::Cdxml,
            WindowsVectorFormat::CdxmlAlt,
            WindowsVectorFormat::Svg,
            WindowsVectorFormat::EnhMetafile,
            WindowsVectorFormat::Png,
            WindowsVectorFormat::Dib,
        ]
    );

    // 3. Linux MIME types.
    assert_eq!(LINUX_CDX_MIMES, ["chemical/x-cdx"]);
    assert_eq!(LINUX_CDXML_MIMES, ["chemical/x-cdxml"]);
    assert_eq!(
        CopyProfile::UniversalMac.linux_mime_order_with_chem(),
        [
            MIME_SCENE,
            "chemical/x-cdx",
            "chemical/x-cdxml",
            MIME_PDF,
            MIME_SVG,
            MIME_PNG,
        ]
    );
    assert_eq!(
        CopyProfile::MsOfficeSvgFirst.linux_mime_order_with_chem(),
        [
            MIME_SCENE,
            "chemical/x-cdx",
            "chemical/x-cdxml",
            MIME_SVG,
            MIME_PDF,
            MIME_PNG,
        ]
    );
    assert!(
        !CopyProfile::UniversalMac
            .linux_mime_order_with_chem()
            .contains(&MIME_PLAIN_TEXT)
    );

    // 4. Payload-filtered declaration lists omit CDX/CDXML when absent and include them when set.
    let cdx = sample_valid_cdx();
    let base: ClipboardWritePayload = sample_legacy_payload().into();
    assert_eq!(
        base.macos_uti_order(CopyProfile::UniversalMac),
        vec![UTI_SCENE, UTI_PDF, UTI_SVG, UTI_PNG]
    );
    assert_eq!(
        base.linux_mime_order(CopyProfile::UniversalMac),
        vec![MIME_SCENE, MIME_PDF, MIME_SVG, MIME_PNG]
    );
    assert_eq!(
        base.windows_custom_format_order(CopyProfile::UniversalMac),
        vec![WIN_FORMAT_SCENE, WIN_FORMAT_SVG, WIN_FORMAT_PNG]
    );

    let rich = base
        .with_cdx(cdx.clone())
        .with_cdxml(SAMPLE_CDXML.to_owned());
    assert_eq!(
        rich.macos_uti_order(CopyProfile::UniversalMac),
        CopyProfile::UniversalMac
            .macos_uti_order_with_chem()
            .to_vec()
    );
    assert_eq!(
        rich.linux_mime_order(CopyProfile::MsOfficeSvgFirst),
        CopyProfile::MsOfficeSvgFirst
            .linux_mime_order_with_chem()
            .to_vec()
    );
    assert_eq!(
        rich.windows_custom_format_order(CopyProfile::UniversalMac),
        CopyProfile::UniversalMac
            .windows_custom_format_order_with_chem()
            .to_vec()
    );
    assert_eq!(rich.bytes_for_macos_uti(UTI_CDX), Some(cdx.as_slice()));
    assert_eq!(
        rich.bytes_for_macos_uti(UTI_CDX_LEGACY),
        Some(cdx.as_slice())
    );
    assert_eq!(
        rich.bytes_for_macos_uti(UTI_CDXML),
        Some(SAMPLE_CDXML.as_bytes())
    );
    assert_eq!(
        rich.bytes_for_macos_uti(UTI_CDXML_TEXT),
        Some(SAMPLE_CDXML.as_bytes())
    );
    assert_eq!(rich.bytes_for_linux_mime(MIME_CDX), Some(cdx.as_slice()));
    assert_eq!(
        rich.bytes_for_linux_mime(MIME_CDXML),
        Some(SAMPLE_CDXML.as_bytes())
    );
    assert_eq!(
        rich.bytes_for_windows_format(WIN_FORMAT_CDX),
        Some(cdx.as_slice())
    );
    assert_eq!(
        rich.bytes_for_windows_format(WIN_FORMAT_CDXML),
        Some(SAMPLE_CDXML.as_bytes())
    );
    assert_eq!(
        rich.bytes_for_windows_format(WIN_FORMAT_CDXML_ALT),
        Some(SAMPLE_CDXML.as_bytes())
    );

    // 5. Smart-paste format table order places BondSmith Scene -> CDX -> CDXML -> MOL ahead of
    //    graphics and plain text on all three desktop platforms.
    for (platform, scene, cdx_f, cdxml_f, mol_f, svg_f) in [
        (
            ClipboardPlatform::MacOs,
            UTI_SCENE,
            UTI_CDX,
            UTI_CDXML,
            UTI_MOL,
            UTI_SVG,
        ),
        (
            ClipboardPlatform::Windows,
            WIN_FORMAT_SCENE,
            WIN_FORMAT_CDX,
            WIN_FORMAT_CDXML,
            WIN_FORMAT_MOL,
            WIN_FORMAT_SVG,
        ),
        (
            ClipboardPlatform::Linux,
            MIME_SCENE,
            MIME_CDX,
            MIME_CDXML,
            MIME_MOL,
            MIME_SVG,
        ),
    ] {
        let order = platform.smart_paste_format_order();
        let pos = |f| {
            order
                .iter()
                .position(|x| *x == f)
                .unwrap_or_else(|| panic!("missing `{f}` in {platform:?} smart-paste table"))
        };
        assert!(pos(scene) < pos(cdx_f));
        assert!(pos(cdx_f) < pos(cdxml_f));
        assert!(pos(cdxml_f) < pos(mol_f));
        assert!(pos(mol_f) < pos(svg_f));
    }

    #[cfg(target_os = "linux")]
    {
        let manifest = chem_clipboard::linux::LinuxClipboardManifest::new(
            rich.clone(),
            CopyProfile::UniversalMac,
        )
        .expect("linux manifest with CDX/CDXML");
        let offered_mimes: Vec<&str> = manifest.offers().map(|(m, _)| m).collect();
        assert_eq!(
            offered_mimes,
            vec![MIME_SCENE, MIME_CDX, MIME_CDXML, MIME_PDF, MIME_SVG, MIME_PNG]
        );
    }
}

// =================================================================================================
// (c) Malformed / truncated CDX payload rejection without panic
// =================================================================================================

#[test]
fn malformed_and_truncated_cdx_payloads_are_rejected_without_panic_and_fall_through() {
    let valid_cdx = sample_valid_cdx();
    assert!(validate_cdx_bytes(&valid_cdx).is_ok());

    // Trailing Win32 GlobalSize zero padding after the root 0x0000 terminator stays valid.
    let mut padded_cdx = valid_cdx.clone();
    padded_cdx.extend_from_slice(&[0u8; 16]);
    assert!(validate_cdx_bytes(&padded_cdx).is_ok());

    // Every strict prefix of a valid CDX stream must fail validation without panicking.
    for cut in 0..valid_cdx.len() {
        assert!(
            validate_cdx_bytes(&valid_cdx[..cut]).is_err(),
            "prefix of length {cut} must be rejected"
        );
    }

    // Wrong magic, truncated property, truncated extended length, overflowing extended length,
    // unclosed nested object.
    let mut wrong_magic = valid_cdx.clone();
    wrong_magic[..8].copy_from_slice(b"VjCD0200");

    let mut truncated_prop = valid_cdx[..28].to_vec();
    truncated_prop.extend_from_slice(&0x0402u16.to_le_bytes());
    truncated_prop.extend_from_slice(&100u16.to_le_bytes());
    truncated_prop.extend_from_slice(&[1, 2, 3]);

    let mut overflow_ext_prop = valid_cdx[..28].to_vec();
    overflow_ext_prop.extend_from_slice(&0x0700u16.to_le_bytes());
    overflow_ext_prop.extend_from_slice(&0xFFFFu16.to_le_bytes());
    overflow_ext_prop.extend_from_slice(&u32::MAX.to_le_bytes());

    let mut unclosed_object = valid_cdx[..28].to_vec();
    unclosed_object.extend_from_slice(&0x8001u16.to_le_bytes());
    unclosed_object.extend_from_slice(&1u32.to_le_bytes());
    unclosed_object.extend_from_slice(&0x0000u16.to_le_bytes()); // closes page, but not document

    for (label, bad) in [
        ("empty", Vec::new()),
        ("partial magic", b"VjCD".to_vec()),
        ("magic only", CDX_MAGIC.to_vec()),
        ("wrong magic", wrong_magic),
        ("truncated prop", truncated_prop),
        ("overflow extended prop", overflow_ext_prop),
        ("unclosed object", unclosed_object),
    ] {
        assert!(
            validate_cdx_bytes(&bad).is_err(),
            "malformed CDX case `{label}` must be rejected"
        );

        // Smart Paste rejects the malformed CDX and cleanly recovers valid CDXML instead of
        // panicking or dropping down to a raster image.
        let recovered = resolve_smart_paste_offers(
            ClipboardPlatform::MacOs,
            &[
                (UTI_CDX, &bad),
                (UTI_CDXML, SAMPLE_CDXML.as_bytes()),
                (UTI_PNG, &plain_png()),
            ],
        );
        assert_eq!(
            recovered.priority,
            SmartPastePriority::Cdxml,
            "case `{label}` should fall through to CDXML"
        );
        assert_eq!(recovered.cdxml.as_deref(), Some(SAMPLE_CDXML));
    }

    // Bit-flip fuzz across the entire CDX stream must never panic.
    for idx in 0..valid_cdx.len() {
        for flip in [0x01u8, 0x80, 0xFF] {
            let mut mutated = valid_cdx.clone();
            mutated[idx] ^= flip;
            let _ = validate_cdx_bytes(&mutated);
            let _ = resolve_smart_paste_offers(
                ClipboardPlatform::Linux,
                &[(MIME_CDX, &mutated), (MIME_PNG, &plain_png())],
            );
        }
    }

    // Sanity check CDXML validator rejects broken XML and accepts UTF-8 BOM + trailing NULs.
    assert!(validate_cdxml_str(&format!("\u{FEFF}{SAMPLE_CDXML}\0\0")).is_ok());
    assert!(validate_cdxml_str("<CDXML><page/>").is_err());
}

// =================================================================================================
// (d) EMF `BFHS` `EMR_COMMENT` lossless `SceneIR` + physical bounding-box round-trip
// =================================================================================================

#[test]
fn emf_bfhs_emr_comment_preserves_exact_scene_ir_and_physical_bounds_for_powerpoint_roundtrip() {
    let exact_bounds = EmfPhysicalBounds::new(187.375, 94.625, -12.5, 4.125);
    let primitives = vec![
        EmfPrimitive::Stroke(EmfStroke::new(
            vec![[10.0, 20.0], [80.0, 20.0], [115.0, 60.0]],
            0.6,
            [0, 0, 0, 255],
        )),
        EmfPrimitive::Fill(EmfFill::polygon(
            vec![[80.0, 20.0], [95.0, 32.0], [92.0, 36.0]],
            [0, 0, 0, 255],
        )),
    ];

    // Step 1: BondSmith copies EMF to PowerPoint (embeds v2 BFHS EMR_COMMENT with exact bounds).
    let emf_v1 = encode_emf_from_primitives_with_bounds(
        exact_bounds,
        None,
        &primitives,
        Some(SAMPLE_SCENE),
    )
    .expect("encode EMF with exact bounds");

    // Step 2: Ctrl+C from PowerPoint -> Ctrl+V in BondSmith via `extract_emf_scene_with_bounds`.
    let extracted =
        extract_emf_scene_with_bounds(&emf_v1).expect("extract SceneIR + physical bounds");
    assert_eq!(extracted.scene_json, SAMPLE_SCENE);
    assert_eq!(extracted.bounds, Some(exact_bounds));
    assert_eq!(extracted.width_pt(), Some(187.375));
    assert_eq!(extracted.height_pt(), Some(94.625));
    assert_eq!(extracted.origin_x_pt(), Some(-12.5));
    assert_eq!(extracted.origin_y_pt(), Some(4.125));
    // Legacy extractor remains 100% compatible with v2 BFHS records.
    assert_eq!(
        extract_scene_from_emf_bytes(&emf_v1).as_deref(),
        Some(SAMPLE_SCENE)
    );

    // Step 3: Edit structure in BondSmith and paste back into PowerPoint preserving exact scale.
    let edited_scene =
        br#"{"schema_version":1,"style_id":"acs_journal_14_4pt","atoms":[{"id":"a_1","element":"N"}]}"#;
    let recovered_bounds = extracted.bounds.expect("bounds must be preserved");
    let emf_v2 = encode_emf_from_primitives_with_bounds(
        recovered_bounds,
        None,
        &primitives,
        Some(edited_scene),
    )
    .expect("re-encode edited EMF preserving exact physical bounds");

    let round_tripped = extract_emf_scene_with_bounds(&emf_v2).expect("second round-trip");
    assert_eq!(round_tripped.scene_json, edited_scene);
    assert_eq!(round_tripped.bounds, Some(exact_bounds));

    // Also verify `encode_emf_vector_document`, `encode_emf_vector_document_with_origin`, and
    // `encode_emf_from_primitives` all emit v2 BFHS bounds automatically.
    let doc = EmfVectorDoc {
        width_pt: 144.0,
        height_pt: 72.0,
        background_rgba: None,
        polylines: vec![EmfStroke::new(
            vec![[0.0, 0.0], [14.4, 0.0]],
            0.6,
            [0, 0, 0, 255],
        )],
        polygons: Vec::new(),
    };
    let doc_emf = encode_emf_vector_document(&doc, Some(SAMPLE_SCENE)).expect("doc emf");
    let doc_extracted = extract_emf_scene_with_bounds(&doc_emf).expect("doc bounds");
    assert_eq!(doc_extracted.bounds, Some(EmfPhysicalBounds::from_size(144.0, 72.0)));

    let orig_emf = encode_emf_vector_document_with_origin(&doc, 6.25, -3.5, Some(SAMPLE_SCENE))
        .expect("doc emf with origin");
    let orig_extracted = extract_emf_scene_with_bounds(&orig_emf).expect("origin bounds");
    assert_eq!(
        orig_extracted.bounds,
        Some(EmfPhysicalBounds::new(144.0, 72.0, 6.25, -3.5))
    );

    let prim_emf = encode_emf_from_primitives(96.5, 48.25, None, &primitives, Some(SAMPLE_SCENE))
        .expect("prim emf");
    let prim_extracted = extract_emf_scene_with_bounds(&prim_emf).expect("prim bounds");
    assert_eq!(
        prim_extracted.bounds,
        Some(EmfPhysicalBounds::from_size(96.5, 48.25))
    );

    // Verify legacy v1 BFHS comment inside a real EMF recovers SceneIR and infers physical
    // bounds from `EMR_HEADER.rclFrame` (`144 x 72 pt` = `5080 x 2540` 0.01 mm exact).
    let bare_emf = encode_emf_vector_document(&doc, None).expect("bare emf");
    let v1_emf = inject_scene_comment_into_emf(&bare_emf, SAMPLE_SCENE).expect("inject v1");
    let v1_extracted = extract_emf_scene_with_bounds(&v1_emf).expect("extract v1 + rclFrame");
    assert_eq!(v1_extracted.scene_json, SAMPLE_SCENE);
    let v1_bounds = v1_extracted.bounds.expect("rclFrame fallback bounds");
    assert!((v1_bounds.width_pt - 144.0).abs() < 1e-6);
    assert!((v1_bounds.height_pt - 72.0).abs() < 1e-6);
    assert_eq!(v1_bounds.origin_x_pt, 0.0);
    assert_eq!(v1_bounds.origin_y_pt, 0.0);

    // Verify `ensure_scene_comment` injects v2 bounds into a bare EMF.
    let ensured = ensure_scene_comment(&bare_emf, SAMPLE_SCENE);
    let ensured_extracted = extract_emf_scene_with_bounds(&ensured).expect("ensured bounds");
    assert_eq!(ensured_extracted.scene_json, SAMPLE_SCENE);
    assert!(ensured_extracted.bounds.is_some());

    // Direct v2 GDICOMMENT payload wire-header check (`BFHS` + version 2 + bounds + len + scene).
    let raw_v2 =
        encode_gdicomment_payload_with_bounds(SAMPLE_SCENE, exact_bounds).expect("raw v2");
    assert_eq!(&raw_v2[0..4], &EMF_GDICOMMENT_MAGIC);
    assert_eq!(
        u32::from_le_bytes(raw_v2[4..8].try_into().unwrap()),
        EMF_GDICOMMENT_VERSION_WITH_BOUNDS
    );
    assert_eq!(
        decode_gdicomment_payload(&raw_v2).as_deref(),
        Some(SAMPLE_SCENE)
    );
    let decoded_v2 = decode_gdicomment_payload_with_bounds(&raw_v2).expect("decode v2");
    assert_eq!(decoded_v2.bounds, Some(exact_bounds));

    // Verify `inject_scene_comment_with_bounds_into_emf` works on a bare EMF.
    let injected_v2 =
        inject_scene_comment_with_bounds_into_emf(&bare_emf, SAMPLE_SCENE, exact_bounds)
            .expect("inject v2");
    let injected_extracted = extract_emf_scene_with_bounds(&injected_v2).expect("extract v2");
    assert_eq!(injected_extracted.scene_json, SAMPLE_SCENE);
    assert_eq!(injected_extracted.bounds, Some(exact_bounds));
}

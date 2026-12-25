//! `chem-clipboard`: Native multi-representation OS clipboard engines for BondSmith.
//!
//! - macOS: `NSPasteboard` + lazy `NSPasteboardItemDataProvider` (`UniversalMac` & `MsOfficeSvgFirst`),
//!   including native binary `CDX` (`UTI_CDX`, `UTI_CDX_LEGACY`) and
//!   `CDXML` (`UTI_CDXML`, `UTI_CDXML_TEXT`).
//! - Windows: Win32 delayed rendering (`WM_RENDERFORMAT` / `WM_RENDERALLFORMATS`) + passive
//!   binary `CDX` (`WIN_FORMAT_CDX`) and `CDXML` (`WIN_FORMAT_CDXML`, `WIN_FORMAT_CDXML_ALT`)
//!   (`RegisterClipboardFormatW`, zero COM/OLE2 `IOleObject`) + `CF_ENHMETAFILE` (`EmfPlusDual` +
//!   v2 `BFHS` `GDICOMMENT` with exact physical bounding-box dimensions).
//! - Linux: Wayland/X11 MIME offers including `chemical/x-cdx` and `chemical/x-cdxml` with graceful
//!   headless fallback.
//! - iOS: Multi-UTI payload serializer (`IosClipboardPayload`) for `UIPasteboard` bridge.
//!
//! Strictly omits `public.tiff` and plain-text SMILES (`public.utf8-plain-text` / `CF_UNICODETEXT`)
//! on vector copy (`⌘C` / `⇧⌥⌘C`); plain-text SMILES is exposed exclusively via [`copy_smiles_text`] (`⌥⌘C`).

pub mod emf;
pub mod emf_comment;
pub mod ios;
pub mod types;

#[cfg(target_os = "macos")]
pub mod macos;

#[cfg(target_os = "windows")]
pub mod windows;

#[cfg(target_os = "linux")]
pub mod linux;

pub use emf_comment::{
    EMF_GDICOMMENT_MAGIC, EMF_GDICOMMENT_VERSION, EMF_GDICOMMENT_VERSION_WITH_BOUNDS,
    EMR_COMMENT_RECORD_TYPE, EmfPhysicalBounds, EmfSceneWithBounds, decode_gdicomment_payload,
    decode_gdicomment_payload_with_bounds, encode_emr_comment_record,
    encode_emr_comment_record_with_bounds, encode_gdicomment_payload,
    encode_gdicomment_payload_with_bounds, extract_emf_header_bounds_pt,
    extract_emf_scene_with_bounds, extract_scene_from_emf_bytes, inject_scene_comment_into_emf,
    inject_scene_comment_with_bounds_into_emf,
};
pub use ios::{IosClipboardPayload, serialize_ios_clipboard, serialize_ios_clipboard_write};
pub use types::{
    CDX_MAGIC, CDX_PREAMBLE_LEN, ClipboardError, ClipboardPayload, ClipboardPlatform,
    ClipboardReadResult, ClipboardWritePayload, CopyProfile, LINUX_CDX_MIMES, LINUX_CDXML_MIMES,
    LINUX_MOL_MIMES, MACOS_CDX_UTIS, MACOS_CDXML_UTIS, MACOS_MOL_UTIS, MAX_CDX_BYTES, MIME_CDX,
    MIME_CDXML, MIME_MOL, MIME_PDF, MIME_PLAIN_TEXT, MIME_PNG, MIME_SCENE, MIME_SDF, MIME_SVG,
    SmartPasteContent, SmartPastePriority, UTI_CDX, UTI_CDX_LEGACY, UTI_CDXML, UTI_CDXML_TEXT,
    UTI_MOL, UTI_PDF, UTI_PLAIN_TEXT, UTI_PNG, UTI_SCENE, UTI_SDF, UTI_SVG, UTI_TIFF_FORBIDDEN,
    WIN_CDX_FORMATS, WIN_CDXML_FORMATS, WIN_FORMAT_CDX, WIN_FORMAT_CDXML, WIN_FORMAT_CDXML_ALT,
    WIN_FORMAT_EMF_LABEL, WIN_FORMAT_MOL, WIN_FORMAT_PNG, WIN_FORMAT_SCENE, WIN_FORMAT_SVG,
    WIN_MOL_FORMATS, is_mol_or_sdf_text, resolve_smart_paste_offers, resolve_smart_paste_with,
    validate_cdx_bytes, validate_cdxml_str,
};

#[cfg(target_os = "macos")]
pub use macos::{LazyProviderStats, MacPasteboard};

/// Copies a multi-representation vector payload to the OS system clipboard (`⌘C` / `⇧⌥⌘C`).
///
/// Accepts either [`ClipboardPayload`] (backwards-compatible) or [`ClipboardWritePayload`]
/// carrying optional binary `CDX` and `CDXML` interchange representations.
pub fn copy_vector(
    payload: impl Into<ClipboardWritePayload>,
    profile: CopyProfile,
) -> Result<(), ClipboardError> {
    #[cfg(target_os = "macos")]
    {
        macos::copy_vector(payload, profile)
    }
    #[cfg(target_os = "windows")]
    {
        windows::copy_vector(payload, profile)
    }
    #[cfg(target_os = "linux")]
    {
        linux::copy_vector(payload, profile)
    }
    #[cfg(not(any(target_os = "macos", target_os = "windows", target_os = "linux")))]
    {
        let _ = (payload.into(), profile);
        Err(ClipboardError::PlatformUnavailable(
            "unsupported operating system".to_owned(),
        ))
    }
}

/// Copies a plain-text SMILES string (`⌥⌘C`) exclusively as UTF-8/UTF-16 plain text.
pub fn copy_smiles_text(smiles: &str) -> Result<(), ClipboardError> {
    #[cfg(target_os = "macos")]
    {
        macos::copy_smiles_text(smiles)
    }
    #[cfg(target_os = "windows")]
    {
        windows::copy_smiles_text(smiles)
    }
    #[cfg(target_os = "linux")]
    {
        linux::copy_smiles_text(smiles)
    }
    #[cfg(not(any(target_os = "macos", target_os = "windows", target_os = "linux")))]
    {
        let _ = smiles;
        Err(ClipboardError::PlatformUnavailable(
            "unsupported operating system".to_owned(),
        ))
    }
}

/// Reads the highest-fidelity representation from the OS system clipboard (`⌘V` Smart Paste).
pub fn read_smart_paste() -> Result<ClipboardReadResult, ClipboardError> {
    #[cfg(target_os = "macos")]
    {
        macos::read_smart_paste()
    }
    #[cfg(target_os = "windows")]
    {
        windows::read_smart_paste()
    }
    #[cfg(target_os = "linux")]
    {
        linux::read_smart_paste()
    }
    #[cfg(not(any(target_os = "macos", target_os = "windows", target_os = "linux")))]
    {
        Err(ClipboardError::PlatformUnavailable(
            "unsupported operating system".to_owned(),
        ))
    }
}

/// Reads the highest-fidelity chemical or graphic representation from the OS system clipboard
/// (`⌘V` / `Ctrl+V`), including native binary `CDX`, `CDXML`, `MOL/SDF`, and Windows EMF `BFHS`
/// physical bounding-box dimensions.
pub fn read_smart_paste_content() -> Result<SmartPasteContent, ClipboardError> {
    #[cfg(target_os = "macos")]
    {
        macos::read_smart_paste_content()
    }
    #[cfg(target_os = "windows")]
    {
        windows::read_smart_paste_content()
    }
    #[cfg(target_os = "linux")]
    {
        linux::read_smart_paste_content()
    }
    #[cfg(not(any(target_os = "macos", target_os = "windows", target_os = "linux")))]
    {
        Err(ClipboardError::PlatformUnavailable(
            "unsupported operating system".to_owned(),
        ))
    }
}

/// Materializes any pending OS delayed-rendered clipboard promises before process exit.
///
/// On Windows this synchronously dispatches `WM_RENDERALLFORMATS` to the hidden clipboard owner
/// window; on other platforms it is a no-op.
pub fn flush_clipboard() {
    #[cfg(target_os = "windows")]
    {
        windows::flush_delayed_formats();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample_payload() -> ClipboardPayload {
        ClipboardPayload {
            scene_json: br#"{"atoms":[{"element":"O","id":"a_1"}],"schema_version":1}"#.to_vec(),
            pdf_1_4: b"%PDF-1.4\n% BondSmith test\n%%EOF\n".to_vec(),
            svg: b"<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"20pt\" height=\"20pt\"></svg>"
                .to_vec(),
            png_600dpi: b"\x89PNG\r\n\x1a\n\x00\x00\x00\x0dIHDR".to_vec(),
            emf_plus_dual: None,
        }
    }

    #[test]
    fn copy_profiles_enforce_exact_uti_and_mime_ordering_with_cdx_cdxml_and_zero_tiff_or_text() {
        let mac_universal = CopyProfile::UniversalMac.macos_uti_order();
        assert_eq!(mac_universal, [UTI_SCENE, UTI_PDF, UTI_SVG, UTI_PNG]);

        let mac_office = CopyProfile::MsOfficeSvgFirst.macos_uti_order();
        assert_eq!(mac_office, [UTI_SCENE, UTI_SVG, UTI_PDF, UTI_PNG]);

        for list in [mac_universal, mac_office] {
            assert!(!list.contains(&UTI_TIFF_FORBIDDEN));
            assert!(!list.contains(&UTI_PLAIN_TEXT));
        }

        let mac_univ_chem = CopyProfile::UniversalMac.macos_uti_order_with_chem();
        assert_eq!(
            mac_univ_chem,
            [
                UTI_SCENE,
                UTI_CDX,
                UTI_CDX_LEGACY,
                UTI_CDXML,
                UTI_CDXML_TEXT,
                UTI_PDF,
                UTI_SVG,
                UTI_PNG,
            ]
        );
        let mac_office_chem = CopyProfile::MsOfficeSvgFirst.macos_uti_order_with_chem();
        assert_eq!(
            mac_office_chem,
            [
                UTI_SCENE,
                UTI_CDX,
                UTI_CDX_LEGACY,
                UTI_CDXML,
                UTI_CDXML_TEXT,
                UTI_SVG,
                UTI_PDF,
                UTI_PNG,
            ]
        );
        for list in [mac_univ_chem, mac_office_chem] {
            assert!(!list.contains(&UTI_TIFF_FORBIDDEN));
            assert!(!list.contains(&UTI_PLAIN_TEXT));
        }

        assert_eq!(
            CopyProfile::UniversalMac.linux_mime_order(),
            [MIME_SCENE, MIME_PDF, MIME_SVG, MIME_PNG]
        );
        assert_eq!(
            CopyProfile::MsOfficeSvgFirst.linux_mime_order(),
            [MIME_SCENE, MIME_SVG, MIME_PDF, MIME_PNG]
        );
        assert_eq!(
            CopyProfile::UniversalMac.linux_mime_order_with_chem(),
            [MIME_SCENE, MIME_CDX, MIME_CDXML, MIME_PDF, MIME_SVG, MIME_PNG]
        );
        assert_eq!(
            CopyProfile::MsOfficeSvgFirst.linux_mime_order_with_chem(),
            [MIME_SCENE, MIME_CDX, MIME_CDXML, MIME_SVG, MIME_PDF, MIME_PNG]
        );
        assert!(
            !CopyProfile::UniversalMac
                .linux_mime_order_with_chem()
                .contains(&MIME_PLAIN_TEXT)
        );
        assert_eq!(
            CopyProfile::UniversalMac.windows_custom_format_order_with_chem(),
            [
                WIN_FORMAT_SCENE,
                WIN_FORMAT_CDX,
                WIN_FORMAT_CDXML,
                WIN_FORMAT_CDXML_ALT,
                WIN_FORMAT_SVG,
                WIN_FORMAT_PNG,
            ]
        );
    }

    #[test]
    fn payload_validator_enforces_strict_pdf_1_4_and_format_headers() {
        assert!(sample_payload().validate().is_ok());

        let mut bad_pdf = sample_payload();
        bad_pdf.pdf_1_4 = b"%PDF-1.7\n%%EOF\n".to_vec();
        assert!(
            bad_pdf.validate().is_err(),
            "PDF 1.7 must be rejected; strict PDF 1.4 is required"
        );

        let mut bad_png = sample_payload();
        bad_png.png_600dpi = b"NOT_A_PNG".to_vec();
        assert!(bad_png.validate().is_err());

        let mut bad_svg = sample_payload();
        bad_svg.svg = b"<html></html>".to_vec();
        assert!(bad_svg.validate().is_err());
    }

    #[test]
    fn emf_gdicomment_round_trip_and_injection_work_cross_platform() {
        let scene = br#"{"schema_version":1,"style_id":"acs_journal_14_4pt"}"#;
        let raw_comment = encode_gdicomment_payload(scene);
        assert_eq!(decode_gdicomment_payload(&raw_comment).as_deref(), Some(scene.as_slice()));

        // Build a minimal valid EMF stream (88-byte EMR_HEADER + 20-byte EMR_EOF).
        let mut minimal_emf = vec![0u8; 88 + 20];
        minimal_emf[0..4].copy_from_slice(&emf_comment::EMR_HEADER_RECORD_TYPE.to_le_bytes());
        minimal_emf[4..8].copy_from_slice(&88u32.to_le_bytes());
        minimal_emf[48..52].copy_from_slice(&(108u32).to_le_bytes()); // nBytes
        minimal_emf[52..56].copy_from_slice(&(2u32).to_le_bytes()); // nRecords
        minimal_emf[88..92].copy_from_slice(&emf_comment::EMR_EOF_RECORD_TYPE.to_le_bytes());
        minimal_emf[92..96].copy_from_slice(&20u32.to_le_bytes());

        let with_scene =
            inject_scene_comment_into_emf(&minimal_emf, scene).expect("inject EMR_COMMENT");
        let n_records = u32::from_le_bytes(with_scene[52..56].try_into().unwrap());
        assert_eq!(n_records, 3);
        let n_bytes = u32::from_le_bytes(with_scene[48..52].try_into().unwrap()) as usize;
        assert_eq!(n_bytes, with_scene.len());

        let extracted =
            extract_scene_from_emf_bytes(&with_scene).expect("extract SceneIR from EMF");
        assert_eq!(extracted, scene);
    }

    #[cfg(target_os = "macos")]
    #[test]
    fn macos_unique_nspasteboard_universal_and_ms_office_profiles_lazy_delivery_and_smart_paste() {
        let _test_guard = macos::pasteboard_test_lock();
        let pb = MacPasteboard::new_unique();
        let payload = sample_payload();

        // 1. UniversalMac profile: scene -> PDF 1.4 -> SVG -> PNG; zero TIFF / plain-text / CDX.
        let stats = pb
            .write_vector(payload.clone(), CopyProfile::UniversalMac)
            .expect("write UniversalMac to isolated NSPasteboard");
        assert_eq!(
            stats.delivery_count(),
            0,
            "lazy NSPasteboardItemDataProvider must perform 0 data deliveries before read"
        );

        let types = pb.declared_types();
        assert_eq!(
            types,
            vec![UTI_SCENE, UTI_PDF, UTI_SVG, UTI_PNG],
            "UniversalMac UTI order must match canonical UniversalMac specification"
        );
        assert!(!types.iter().any(|t| t == UTI_TIFF_FORBIDDEN));
        assert!(!types.iter().any(|t| t == UTI_PLAIN_TEXT));

        // Reading PDF triggers exactly 1 lazy delivery and returns exact PDF 1.4 bytes.
        let pdf_read = pb.read_type(UTI_PDF).expect("read com.adobe.pdf");
        assert_eq!(pdf_read, payload.pdf_1_4);
        assert_eq!(stats.delivery_count(), 1);

        // Smart Paste prefers native scene JSON over graphic representations.
        let smart = pb.read_smart_paste().expect("smart paste read");
        assert_eq!(smart, ClipboardReadResult::SceneJson(payload.scene_json.clone()));

        // 2. MsOfficeSvgFirst profile: promotes public.svg-image ahead of com.adobe.pdf.
        let office_stats = pb
            .write_vector(payload.clone(), CopyProfile::MsOfficeSvgFirst)
            .expect("write MsOfficeSvgFirst to isolated NSPasteboard");
        assert_eq!(office_stats.delivery_count(), 0);

        let office_types = pb.declared_types();
        assert_eq!(
            office_types,
            vec![UTI_SCENE, UTI_SVG, UTI_PDF, UTI_PNG],
            "MsOfficeSvgFirst must place public.svg-image ahead of com.adobe.pdf"
        );
        assert!(!office_types.iter().any(|t| t == UTI_TIFF_FORBIDDEN));
        assert!(!office_types.iter().any(|t| t == UTI_PLAIN_TEXT));

        let svg_read = pb.read_type(UTI_SVG).expect("read public.svg-image");
        assert_eq!(svg_read, payload.svg);
        assert_eq!(office_stats.delivery_count(), 1);

        let png_read = pb.read_type(UTI_PNG).expect("read public.png");
        assert_eq!(png_read, payload.png_600dpi);
        assert_eq!(office_stats.delivery_count(), 2);

        // 3. Plain-text SMILES copy (`⌥⌘C`): ONLY public.utf8-plain-text, zero vector UTIs.
        let aspirin = "CC(=O)Oc1ccccc1C(=O)O";
        pb.write_smiles_text(aspirin)
            .expect("write SMILES plain text");
        let smiles_types = pb.declared_types();
        assert_eq!(smiles_types, vec![UTI_PLAIN_TEXT]);
        assert_eq!(
            pb.read_smart_paste().expect("read SMILES back"),
            ClipboardReadResult::PlainText(aspirin.to_owned())
        );
    }
}

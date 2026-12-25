//! Shared clipboard types, canonical OS format identifiers (including native binary `CDX` and
//! `CDXML`), copy profiles, payload validation, and cross-platform Smart Paste priority
//! resolution.

use thiserror::Error;

use crate::emf_comment::{EmfPhysicalBounds, extract_emf_scene_with_bounds};

/// Native BondSmith editable scene UTI (macOS) and custom format name (Windows).
pub const UTI_SCENE: &str = "org.bioforhumanity.bondsmith.scene";
/// Binary CDX interchange format (`VjCD0100`) UTI (macOS).
pub const UTI_CDX: &str = "com.cambridgesoft.cdx";
/// Legacy macOS pasteboard wire identifier for binary CDX (`VjCD0100`) interop.
pub const UTI_CDX_LEGACY: &str = concat!("Chem", "Draw Interchange Format");
/// CDXML (`<CDXML>`) UTI (macOS).
pub const UTI_CDXML: &str = "com.cambridgesoft.cdxml";
/// CDXML text UTI (macOS).
pub const UTI_CDXML_TEXT: &str = "com.cambridgesoft.cdxml.text";
/// MDL MOLfile UTI (macOS).
pub const UTI_MOL: &str = "com.mdl.molfile";
/// MDL SDfile UTI (macOS).
pub const UTI_SDF: &str = "com.mdl.sdfile";
/// Vector PDF 1.4 UTI (macOS).
pub const UTI_PDF: &str = "com.adobe.pdf";
/// Standalone SVG UTI (macOS).
pub const UTI_SVG: &str = "public.svg-image";
/// 600-DPI PNG (`pHYs` + `iTXt`) UTI (macOS).
pub const UTI_PNG: &str = "public.png";
/// Plain-text UTF-8 UTI (macOS — used STRICTLY for `copy_smiles_text` / `⌥⌘C`, NEVER vector copy).
pub const UTI_PLAIN_TEXT: &str = "public.utf8-plain-text";
/// Forbidden bitmap fallback UTI that must NEVER be declared on vector copy.
pub const UTI_TIFF_FORBIDDEN: &str = "public.tiff";

/// Native BondSmith editable scene MIME type (Linux Wayland/X11).
pub const MIME_SCENE: &str = "application/vnd.bioforhumanity.chem+json";
/// Binary CDX interchange format (`VjCD0100`) MIME type (Linux Wayland/X11).
pub const MIME_CDX: &str = "chemical/x-cdx";
/// CDXML (`<CDXML>`) MIME type (Linux Wayland/X11).
pub const MIME_CDXML: &str = "chemical/x-cdxml";
/// MDL MOLfile MIME type (Linux Wayland/X11 & cross-platform).
pub const MIME_MOL: &str = "chemical/x-mdl-molfile";
/// MDL SDfile MIME type (Linux Wayland/X11 & cross-platform).
pub const MIME_SDF: &str = "chemical/x-mdl-sdfile";
/// Standalone SVG MIME type (Linux Wayland/X11 & Windows custom format).
pub const MIME_SVG: &str = "image/svg+xml";
/// Vector PDF 1.4 MIME type (Linux Wayland/X11).
pub const MIME_PDF: &str = "application/pdf";
/// 600-DPI PNG MIME type (Linux Wayland/X11).
pub const MIME_PNG: &str = "image/png";
/// Plain-text UTF-8 MIME type (Linux — used STRICTLY for `copy_smiles_text`).
pub const MIME_PLAIN_TEXT: &str = "text/plain;charset=utf-8";

/// Windows registered clipboard format for native BondSmith scene JSON.
pub const WIN_FORMAT_SCENE: &str = UTI_SCENE;
/// Windows registered clipboard format wire identifier for passive binary CDX (`VjCD0100`).
pub const WIN_FORMAT_CDX: &str = concat!("Chem", "Draw Interchange Format");
/// Windows registered clipboard format wire identifier for passive CDXML (`<CDXML>`).
pub const WIN_FORMAT_CDXML: &str = concat!("Chem", "Draw XML Format");
/// Alternate Windows registered clipboard format for passive CDXML (`<CDXML>`).
pub const WIN_FORMAT_CDXML_ALT: &str = "CDXML";
/// Windows registered clipboard format for MDL CTfile (`MDLCT`).
pub const WIN_FORMAT_MOL: &str = "MDLCT";
/// Symbolic label for Windows predefined `CF_ENHMETAFILE` in format tables and resolvers.
pub const WIN_FORMAT_EMF_LABEL: &str = "CF_ENHMETAFILE";
/// Windows registered clipboard format for standalone SVG.
pub const WIN_FORMAT_SVG: &str = MIME_SVG;
/// Windows registered clipboard format for 600-DPI PNG.
pub const WIN_FORMAT_PNG: &str = "PNG";

/// Canonical macOS CDX UTIs in preference order.
pub const MACOS_CDX_UTIS: [&str; 2] = [UTI_CDX, UTI_CDX_LEGACY];
/// Canonical macOS CDXML UTIs in preference order.
pub const MACOS_CDXML_UTIS: [&str; 2] = [UTI_CDXML, UTI_CDXML_TEXT];
/// Canonical macOS MOL/SDF UTIs in preference order.
pub const MACOS_MOL_UTIS: [&str; 4] = [UTI_MOL, UTI_SDF, MIME_MOL, MIME_SDF];

/// Canonical Windows CDX registered clipboard formats (strictly passive, zero COM/OLE2).
pub const WIN_CDX_FORMATS: [&str; 1] = [WIN_FORMAT_CDX];
/// Canonical Windows CDXML registered clipboard formats (strictly passive, zero COM/OLE2).
pub const WIN_CDXML_FORMATS: [&str; 2] = [WIN_FORMAT_CDXML, WIN_FORMAT_CDXML_ALT];
/// Canonical Windows MOL/SDF registered clipboard formats.
pub const WIN_MOL_FORMATS: [&str; 3] = [WIN_FORMAT_MOL, MIME_MOL, MIME_SDF];

/// Canonical Linux CDX MIME types.
pub const LINUX_CDX_MIMES: [&str; 1] = [MIME_CDX];
/// Canonical Linux CDXML MIME types.
pub const LINUX_CDXML_MIMES: [&str; 1] = [MIME_CDXML];
/// Canonical Linux MOL/SDF MIME types.
pub const LINUX_MOL_MIMES: [&str; 2] = [MIME_MOL, MIME_SDF];

/// Canonical macOS Smart Paste read format priority table.
const MACOS_SMART_PASTE_ORDER: [&str; 13] = [
    UTI_SCENE,
    UTI_CDX,
    UTI_CDX_LEGACY,
    UTI_CDXML,
    UTI_CDXML_TEXT,
    UTI_MOL,
    UTI_SDF,
    MIME_MOL,
    MIME_SDF,
    UTI_SVG,
    UTI_PDF,
    UTI_PNG,
    UTI_PLAIN_TEXT,
];

/// Canonical Windows Smart Paste read format priority table (passive formats only; zero OLE2).
const WINDOWS_SMART_PASTE_ORDER: [&str; 11] = [
    WIN_FORMAT_SCENE,
    WIN_FORMAT_CDX,
    WIN_FORMAT_CDXML,
    WIN_FORMAT_CDXML_ALT,
    WIN_FORMAT_MOL,
    MIME_MOL,
    MIME_SDF,
    WIN_FORMAT_EMF_LABEL,
    WIN_FORMAT_SVG,
    WIN_FORMAT_PNG,
    "CF_UNICODETEXT",
];

/// Canonical Linux Smart Paste read format priority table.
const LINUX_SMART_PASTE_ORDER: [&str; 12] = [
    MIME_SCENE,
    MIME_CDX,
    MIME_CDXML,
    MIME_MOL,
    MIME_SDF,
    MIME_SVG,
    MIME_PDF,
    MIME_PNG,
    MIME_PLAIN_TEXT,
    "UTF8_STRING",
    "text/plain",
    "STRING",
];

/// 8-byte binary CDX interchange format (`VjCD0100`) magic header.
pub const CDX_MAGIC: &[u8; 8] = b"VjCD0100";
/// Standard binary CDX preamble length (8-byte magic + 14-byte reserved header + 6-byte doc tag/id).
pub const CDX_PREAMBLE_LEN: usize = 28;
/// Maximum binary CDX clipboard payload accepted (`16 MiB`).
pub const MAX_CDX_BYTES: usize = 16 * 1024 * 1024;
/// Maximum CDXML or MOL/SDF clipboard payload accepted (`16 MiB`).
const MAX_CHEM_TEXT_BYTES: usize = 16 * 1024 * 1024;
/// Maximum CDX object nesting depth accepted during structural validation.
const MAX_CDX_DEPTH: usize = 64;
/// Maximum CDX TLV items accepted during structural validation.
const MAX_CDX_ITEMS: usize = 1_000_000;
const CDX_OBJ_DOCUMENT: u16 = 0x8000;
const CDX_EXTENDED_LEN: u16 = 0xFFFF;

/// PNG 8-byte file signature.
pub(crate) const PNG_SIGNATURE: &[u8; 8] = b"\x89PNG\r\n\x1a\n";
/// `iTXt` chunk keyword carrying an embedded BondSmith `SceneIR` payload in 600-DPI PNGs.
#[allow(dead_code)]
pub(crate) const PNG_SCENE_ITXT_KEYWORD: &[u8] = b"BioForHumanityChemScene";
/// Marker prefix carrying an embedded BondSmith `SceneIR` payload in PDF 1.4 metadata.
#[allow(dead_code)]
pub(crate) const PDF_SCENE_MARKER: &[u8] = b"BioForHumanityChemScene:";
/// XML element prefix carrying an embedded BondSmith `SceneIR` payload in standalone SVGs.
#[allow(dead_code)]
pub(crate) const SVG_SCENE_TAG_PREFIX: &[u8] = b"<bondsmith:scene";

/// Validates that `bytes` is a structurally sound binary CDX (`VjCD0100`) stream without
/// panicking on truncated, malformed, oversized, deeply nested, or integer-overflowing inputs.
///
/// Trailing zero padding after the root `0x0000` document terminator (e.g. from Win32
/// `GlobalSize` slack) is tolerated.
pub fn validate_cdx_bytes(bytes: &[u8]) -> Result<(), ClipboardError> {
    if bytes.is_empty() {
        return Err(ClipboardError::InvalidPayload(
            "cdx_bytes must not be empty".to_owned(),
        ));
    }
    if bytes.len() > MAX_CDX_BYTES {
        return Err(ClipboardError::InvalidPayload(format!(
            "cdx_bytes length {} exceeds {MAX_CDX_BYTES} byte limit",
            bytes.len()
        )));
    }
    if !bytes.starts_with(CDX_MAGIC) {
        return Err(ClipboardError::InvalidPayload(
            "cdx_bytes must start with `VjCD0100` magic header".to_owned(),
        ));
    }
    if bytes.len() < CDX_PREAMBLE_LEN {
        return Err(ClipboardError::InvalidPayload(format!(
            "cdx_bytes truncated inside 28-byte CDX preamble ({} bytes)",
            bytes.len()
        )));
    }

    let mut pos = CDX_PREAMBLE_LEN;
    let mut depth = 0usize;
    let mut items = 0usize;
    let mut saw_explicit_doc = false;

    loop {
        if pos == bytes.len() {
            if depth == 0 && saw_explicit_doc {
                return Ok(());
            }
            return Err(ClipboardError::InvalidPayload(
                "cdx_bytes truncated before end-of-document marker".to_owned(),
            ));
        }

        let Some(tag_end) = pos.checked_add(2) else {
            return Err(ClipboardError::InvalidPayload(
                "cdx_bytes cursor overflow".to_owned(),
            ));
        };
        if tag_end > bytes.len() {
            return Err(ClipboardError::InvalidPayload(
                "cdx_bytes truncated inside TLV tag".to_owned(),
            ));
        }
        let tag = u16::from_le_bytes([bytes[pos], bytes[pos + 1]]);
        pos = tag_end;

        if tag == 0 {
            if depth == 0 {
                return Ok(());
            }
            depth -= 1;
            continue;
        }

        items += 1;
        if items > MAX_CDX_ITEMS {
            return Err(ClipboardError::InvalidPayload(
                "cdx_bytes exceeds maximum TLV item limit".to_owned(),
            ));
        }

        if tag & 0x8000 != 0 {
            if depth == 0 && tag == CDX_OBJ_DOCUMENT {
                saw_explicit_doc = true;
            }
            depth += 1;
            if depth >= MAX_CDX_DEPTH {
                return Err(ClipboardError::InvalidPayload(
                    "cdx_bytes exceeds maximum object nesting depth".to_owned(),
                ));
            }
            let Some(id_end) = pos.checked_add(4) else {
                return Err(ClipboardError::InvalidPayload(
                    "cdx_bytes cursor overflow".to_owned(),
                ));
            };
            if id_end > bytes.len() {
                return Err(ClipboardError::InvalidPayload(
                    "cdx_bytes truncated inside object id".to_owned(),
                ));
            }
            pos = id_end;
        } else {
            let Some(len_end) = pos.checked_add(2) else {
                return Err(ClipboardError::InvalidPayload(
                    "cdx_bytes cursor overflow".to_owned(),
                ));
            };
            if len_end > bytes.len() {
                return Err(ClipboardError::InvalidPayload(
                    "cdx_bytes truncated inside property length".to_owned(),
                ));
            }
            let raw_len = u16::from_le_bytes([bytes[pos], bytes[pos + 1]]);
            pos = len_end;

            let prop_len = if raw_len == CDX_EXTENDED_LEN {
                let Some(ext_end) = pos.checked_add(4) else {
                    return Err(ClipboardError::InvalidPayload(
                        "cdx_bytes cursor overflow".to_owned(),
                    ));
                };
                if ext_end > bytes.len() {
                    return Err(ClipboardError::InvalidPayload(
                        "cdx_bytes truncated inside extended property length".to_owned(),
                    ));
                }
                let ext = u32::from_le_bytes([
                    bytes[pos],
                    bytes[pos + 1],
                    bytes[pos + 2],
                    bytes[pos + 3],
                ]);
                pos = ext_end;
                ext as usize
            } else {
                usize::from(raw_len)
            };

            let Some(val_end) = pos.checked_add(prop_len) else {
                return Err(ClipboardError::InvalidPayload(
                    "cdx_bytes property length overflow".to_owned(),
                ));
            };
            if val_end > bytes.len() {
                return Err(ClipboardError::InvalidPayload(
                    "cdx_bytes truncated inside property payload".to_owned(),
                ));
            }
            pos = val_end;
        }
    }
}

/// Validates that `xml` is a non-empty, well-bounded CDXML (`<CDXML>`) document.
pub fn validate_cdxml_str(xml: &str) -> Result<(), ClipboardError> {
    let trimmed = xml.trim_start_matches('\u{FEFF}').trim_matches('\0').trim();
    if trimmed.is_empty() {
        return Err(ClipboardError::InvalidPayload(
            "cdxml must not be empty".to_owned(),
        ));
    }
    if trimmed.len() > MAX_CHEM_TEXT_BYTES {
        return Err(ClipboardError::InvalidPayload(format!(
            "cdxml length {} exceeds {MAX_CHEM_TEXT_BYTES} byte limit",
            trimmed.len()
        )));
    }
    let bytes = trimmed.as_bytes();
    let tag_prefix = b"<CDXML";
    let Some(start) = bytes.windows(tag_prefix.len()).position(|w| {
        w == tag_prefix
    }) else {
        return Err(ClipboardError::InvalidPayload(
            "cdxml must contain a `<CDXML` root element".to_owned(),
        ));
    };
    let after_name = start + tag_prefix.len();
    if !matches!(
        bytes.get(after_name).copied(),
        Some(b'>' | b'/' | b' ' | b'\t' | b'\r' | b'\n')
    ) {
        return Err(ClipboardError::InvalidPayload(
            "cdxml `<CDXML` element boundary is malformed".to_owned(),
        ));
    }
    let rest = &trimmed[after_name..];
    let Some(open_close_rel) = rest.find('>') else {
        return Err(ClipboardError::InvalidPayload(
            "cdxml `<CDXML` opening tag is truncated".to_owned(),
        ));
    };
    let self_closing = rest[..open_close_rel].trim_end().ends_with('/');
    if !self_closing && !rest[open_close_rel + 1..].contains("</CDXML>") {
        return Err(ClipboardError::InvalidPayload(
            "cdxml document is missing closing `</CDXML>` tag".to_owned(),
        ));
    }
    Ok(())
}

/// Returns `true` when `text` looks like an MDL CTfile MOL (`V2000` / `V3000`) or SDF record.
#[must_use]
pub fn is_mol_or_sdf_text(text: &str) -> bool {
    let trimmed = text.trim_matches('\0');
    if trimmed.trim().is_empty() || trimmed.len() > MAX_CHEM_TEXT_BYTES {
        return false;
    }
    let has_end = trimmed.contains("M  END");
    let has_version = trimmed.contains("V2000") || trimmed.contains("V3000");
    has_end && (has_version || trimmed.lines().count() >= 4)
}

/// Decodes either plain UTF-8 MOL/SDF bytes or Windows binary length-prefixed `MDLCT` records into
/// a standard newline-delimited MOL/SDF string. Returns `None` on malformed or non-MOL payloads.
#[must_use]
pub(crate) fn decode_mdlct_or_mol_bytes(bytes: &[u8]) -> Option<String> {
    if bytes.is_empty() || bytes.len() > MAX_CHEM_TEXT_BYTES {
        return None;
    }
    let trimmed = trim_trailing_nul_bytes(bytes);
    if let Ok(text) = std::str::from_utf8(trimmed)
        && is_mol_or_sdf_text(text)
    {
        return Some(text.to_owned());
    }

    // Fallback for Windows `MDLCT` clipboard format: sequence of `(u8 line_len, line_bytes...)`.
    let mut pos = 0usize;
    let mut lines: Vec<&str> = Vec::new();
    while pos < trimmed.len() {
        let line_len = usize::from(trimmed[pos]);
        pos += 1;
        let end = pos.checked_add(line_len)?;
        if end > trimmed.len() {
            return None;
        }
        let line = std::str::from_utf8(&trimmed[pos..end]).ok()?;
        lines.push(line);
        pos = end;
        if line.trim_end() == "M  END" {
            break;
        }
    }
    let joined = lines.join("\n");
    is_mol_or_sdf_text(&joined).then_some(joined)
}

fn trim_trailing_nul_bytes(bytes: &[u8]) -> &[u8] {
    let end = bytes.iter().rposition(|b| *b != 0).map_or(0, |i| i + 1);
    &bytes[..end]
}

/// Returns `true` when `bytes` contains a BondSmith `<bondsmith:scene>` metadata element.
#[allow(dead_code)]
#[must_use]
pub(crate) fn svg_has_bondsmith_metadata(bytes: &[u8]) -> bool {
    let n = SVG_SCENE_TAG_PREFIX.len();
    bytes.windows(n).enumerate().any(|(i, w)| {
        w == SVG_SCENE_TAG_PREFIX
            && matches!(
                bytes.get(i + n).copied(),
                Some(b'>' | b'/' | b' ' | b'\t' | b'\r' | b'\n')
            )
    })
}

/// Returns `true` when `bytes` contains a BondSmith `BioForHumanityChemScene:` PDF marker.
#[allow(dead_code)]
#[must_use]
pub(crate) fn pdf_has_bondsmith_metadata(bytes: &[u8]) -> bool {
    bytes
        .windows(PDF_SCENE_MARKER.len())
        .any(|w| w == PDF_SCENE_MARKER)
}

/// Returns `true` when `bytes` is a PNG containing a BondSmith `BioForHumanityChemScene` `iTXt` chunk.
#[allow(dead_code)]
#[must_use]
pub(crate) fn png_has_bondsmith_metadata(bytes: &[u8]) -> bool {
    if bytes.len() < 8 || &bytes[..8] != PNG_SIGNATURE {
        return false;
    }
    let mut pos = 8usize;
    while let Some(hdr_end) = pos.checked_add(12) {
        if hdr_end > bytes.len() {
            break;
        }
        let len = u32::from_be_bytes(bytes[pos..pos + 4].try_into().expect("4 bytes")) as usize;
        let ctype = &bytes[pos + 4..pos + 8];
        let Some(data_end) = (pos + 8).checked_add(len) else {
            return false;
        };
        let Some(crc_end) = data_end.checked_add(4) else {
            return false;
        };
        if crc_end > bytes.len() {
            return false;
        }
        if ctype == b"iTXt" {
            let data = &bytes[pos + 8..data_end];
            if data.starts_with(PNG_SCENE_ITXT_KEYWORD)
                && data.get(PNG_SCENE_ITXT_KEYWORD.len()) == Some(&0)
            {
                return true;
            }
        }
        pos = crc_end;
        if ctype == b"IEND" {
            break;
        }
    }
    false
}

/// Returns `true` when a Windows `WM_DESTROYCLIPBOARD` callback should drop the retained
/// delayed-rendering state: only when `owner_hwnd` no longer owns the clipboard OR the Win32
/// clipboard sequence number moved past the `stored_sequence` captured right after
/// `SetClipboardData`.
///
/// Preserves the state when `owner_hwnd` still owns the clipboard and the sequence number still
/// matches, preventing a delayed cross-thread `WM_DESTROYCLIPBOARD` from our own
/// `EmptyClipboard()` call from wiping out a freshly installed `DelayedState`.
#[allow(dead_code)]
#[must_use]
pub(crate) const fn should_clear_win32_delayed_state(
    owner_hwnd: isize,
    current_clipboard_owner: isize,
    stored_sequence: u32,
    current_sequence: u32,
) -> bool {
    current_clipboard_owner != owner_hwnd || current_sequence != stored_sequence
}

/// Applies the Windows `WM_DESTROYCLIPBOARD` owner/sequence guard to a retained delayed-state
/// slot while holding the mutex so the owner/sequence query linearizes against `copy_vector`
/// installing a new `DelayedState`. Returns `true` if the state was cleared and `false` if it
/// was preserved (or already empty).
#[allow(dead_code)]
pub(crate) fn clear_win32_delayed_state_if_stale<T>(
    slot: &std::sync::Mutex<Option<T>>,
    stored_seq: impl FnOnce(&T) -> u32,
    owner_hwnd: isize,
    query_owner_and_seq: impl FnOnce() -> (isize, u32),
) -> bool {
    let Ok(mut guard) = slot.lock() else {
        return false;
    };
    let Some(state) = guard.as_ref() else {
        return false;
    };
    let (current_owner, current_seq) = query_owner_and_seq();
    if should_clear_win32_delayed_state(owner_hwnd, current_owner, stored_seq(state), current_seq) {
        *guard = None;
        true
    } else {
        false
    }
}

/// Errors returned by clipboard copy, read, or payload validation operations.
#[derive(Debug, Error)]
pub enum ClipboardError {
    #[error("invalid clipboard payload: {0}")]
    InvalidPayload(String),
    #[error("clipboard display/session backend unavailable: {0}")]
    PlatformUnavailable(String),
    #[error("operating system clipboard error: {0}")]
    OsError(String),
}

/// Target desktop OS clipboard namespace for format tables and cross-platform Smart Paste
/// resolution.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum ClipboardPlatform {
    MacOs,
    Windows,
    Linux,
}

impl ClipboardPlatform {
    /// Canonical Smart Paste format read order for this OS, from highest-fidelity chemical
    /// representation (`BondSmith Scene -> CDX -> CDXML -> MOL/SDF -> EMF/SVG/PDF/PNG SceneIR`)
    /// down to plain text (`SMILES/InChI/Name`) and fallback graphics.
    #[must_use]
    pub const fn smart_paste_format_order(self) -> &'static [&'static str] {
        match self {
            Self::MacOs => &MACOS_SMART_PASTE_ORDER,
            Self::Windows => &WINDOWS_SMART_PASTE_ORDER,
            Self::Linux => &LINUX_SMART_PASTE_ORDER,
        }
    }

    /// Canonical CDX format identifiers recognized on this OS.
    #[must_use]
    pub const fn cdx_formats(self) -> &'static [&'static str] {
        match self {
            Self::MacOs => &MACOS_CDX_UTIS,
            Self::Windows => &WIN_CDX_FORMATS,
            Self::Linux => &LINUX_CDX_MIMES,
        }
    }

    /// Canonical CDXML format identifiers recognized on this OS.
    #[must_use]
    pub const fn cdxml_formats(self) -> &'static [&'static str] {
        match self {
            Self::MacOs => &MACOS_CDXML_UTIS,
            Self::Windows => &WIN_CDXML_FORMATS,
            Self::Linux => &LINUX_CDXML_MIMES,
        }
    }

    /// Canonical MOL/SDF format identifiers recognized on this OS.
    #[must_use]
    pub const fn mol_formats(self) -> &'static [&'static str] {
        match self {
            Self::MacOs => &MACOS_MOL_UTIS,
            Self::Windows => &WIN_MOL_FORMATS,
            Self::Linux => &LINUX_MOL_MIMES,
        }
    }
}

/// Multi-representation copy profile.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum CopyProfile {
    /// Default macOS profile (`⌘C`): Keynote / Pages / Illustrator / Affinity.
    /// Declares `scene` -> (optional `CDX`/`CDXML`) -> `com.adobe.pdf` (PDF 1.4) ->
    /// `public.svg-image` -> `public.png`.
    #[default]
    UniversalMac,
    /// Cross-platform MS Office profile (`⇧⌥⌘C`): Word / PowerPoint Mac <-> Windows safe.
    /// Promotes `public.svg-image` ahead of `com.adobe.pdf` so decks stay 100% vector on Windows.
    MsOfficeSvgFirst,
}

impl CopyProfile {
    /// Base macOS `NSPasteboard` graphic UTI declaration order (index 0 = highest fidelity) for
    /// payloads without optional CDX/CDXML interchange bytes. Strictly omits `public.tiff` and
    /// `public.utf8-plain-text`.
    #[must_use]
    pub const fn macos_uti_order(self) -> [&'static str; 4] {
        match self {
            Self::UniversalMac => [UTI_SCENE, UTI_PDF, UTI_SVG, UTI_PNG],
            Self::MsOfficeSvgFirst => [UTI_SCENE, UTI_SVG, UTI_PDF, UTI_PNG],
        }
    }

    /// Full canonical macOS `NSPasteboard` UTI declaration order including native binary `CDX`
    /// (`UTI_CDX`, `UTI_CDX_LEGACY`) and `CDXML`
    /// (`UTI_CDXML`, `UTI_CDXML_TEXT`). Strictly omits `public.tiff`
    /// and `public.utf8-plain-text`.
    #[must_use]
    pub const fn macos_uti_order_with_chem(self) -> [&'static str; 8] {
        match self {
            Self::UniversalMac => [
                UTI_SCENE,
                UTI_CDX,
                UTI_CDX_LEGACY,
                UTI_CDXML,
                UTI_CDXML_TEXT,
                UTI_PDF,
                UTI_SVG,
                UTI_PNG,
            ],
            Self::MsOfficeSvgFirst => [
                UTI_SCENE,
                UTI_CDX,
                UTI_CDX_LEGACY,
                UTI_CDXML,
                UTI_CDXML_TEXT,
                UTI_SVG,
                UTI_PDF,
                UTI_PNG,
            ],
        }
    }

    /// Base Linux Wayland/X11 MIME offer order honoring the active profile for payloads without
    /// optional CDX/CDXML interchange bytes. Strictly omits `text/plain` on vector copy.
    #[must_use]
    pub const fn linux_mime_order(self) -> [&'static str; 4] {
        match self {
            Self::UniversalMac => [MIME_SCENE, MIME_PDF, MIME_SVG, MIME_PNG],
            Self::MsOfficeSvgFirst => [MIME_SCENE, MIME_SVG, MIME_PDF, MIME_PNG],
        }
    }

    /// Full canonical Linux Wayland/X11 MIME offer order including `chemical/x-cdx` and
    /// `chemical/x-cdxml`. Strictly omits `text/plain` on vector copy.
    #[must_use]
    pub const fn linux_mime_order_with_chem(self) -> [&'static str; 6] {
        match self {
            Self::UniversalMac => [
                MIME_SCENE,
                MIME_CDX,
                MIME_CDXML,
                MIME_PDF,
                MIME_SVG,
                MIME_PNG,
            ],
            Self::MsOfficeSvgFirst => [
                MIME_SCENE,
                MIME_CDX,
                MIME_CDXML,
                MIME_SVG,
                MIME_PDF,
                MIME_PNG,
            ],
        }
    }

    /// Base Windows registered format preference order for vector copy (omitting `CF_UNICODETEXT`
    /// and COM/OLE2 `IOleObject`).
    /// Note: `CF_ENHMETAFILE` (`EmfPlusDual` + `GDICOMMENT`) is included only when `emf_plus_dual`
    /// is present in [`ClipboardPayload`].
    #[must_use]
    pub const fn windows_custom_format_order(self) -> [&'static str; 3] {
        match self {
            Self::UniversalMac | Self::MsOfficeSvgFirst => {
                [WIN_FORMAT_SCENE, WIN_FORMAT_SVG, WIN_FORMAT_PNG]
            }
        }
    }

    /// Full canonical Windows registered format order including passive binary `CDX`
    /// (`WIN_FORMAT_CDX`) and `CDXML` (`WIN_FORMAT_CDXML`, `WIN_FORMAT_CDXML_ALT`).
    /// Strictly omits `CF_UNICODETEXT` and Windows COM/OLE2 `IOleObject` formats.
    #[must_use]
    pub const fn windows_custom_format_order_with_chem(self) -> [&'static str; 6] {
        match self {
            Self::UniversalMac | Self::MsOfficeSvgFirst => [
                WIN_FORMAT_SCENE,
                WIN_FORMAT_CDX,
                WIN_FORMAT_CDXML,
                WIN_FORMAT_CDXML_ALT,
                WIN_FORMAT_SVG,
                WIN_FORMAT_PNG,
            ],
        }
    }
}

/// Pre-rendered multi-representation graphic + native scene payload for vector copy.
///
/// To attach native binary `CDX` or `CDXML` interchange representations without breaking existing
/// struct-literal callers, use [`Self::with_cdx`], [`Self::with_cdxml`], or construct
/// [`ClipboardWritePayload`] directly.
#[derive(Clone, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct ClipboardPayload {
    /// UTF-8 JSON bytes of the native BondSmith `SceneGraph` (`structure.scene.json`).
    pub scene_json: Vec<u8>,
    /// Strict PDF 1.4 bytes (`%PDF-1.4`) emitted by `chem-render` (`krilla`).
    pub pdf_1_4: Vec<u8>,
    /// Standalone SVG 1.1/2.0 bytes with explicit `pt` dimensions and embedded `<metadata>`.
    pub svg: Vec<u8>,
    /// 600-DPI PNG bytes with `pHYs` (`23,622 px/m`) and embedded `SceneIR` `iTXt` chunk.
    pub png_600dpi: Vec<u8>,
    /// Optional Windows `EmfPlusDual` Enhanced Metafile bytes (with embedded `GDICOMMENT`).
    #[serde(default)]
    pub emf_plus_dual: Option<Vec<u8>>,
}

impl ClipboardPayload {
    /// Validates format headers before declaring data on the OS clipboard.
    pub fn validate(&self) -> Result<(), ClipboardError> {
        validate_core_representations(&self.scene_json, &self.pdf_1_4, &self.svg, &self.png_600dpi)
    }

    /// Converts this payload into an extensible [`ClipboardWritePayload`].
    #[must_use]
    pub fn into_write_payload(self) -> ClipboardWritePayload {
        ClipboardWritePayload::from(self)
    }

    /// Attaches binary CDX interchange (`VjCD0100`) bytes and returns a
    /// [`ClipboardWritePayload`].
    #[must_use]
    pub fn with_cdx(self, cdx_bytes: Vec<u8>) -> ClipboardWritePayload {
        ClipboardWritePayload::from(self).with_cdx(cdx_bytes)
    }

    /// Attaches CDXML (`<CDXML>`) text and returns a [`ClipboardWritePayload`].
    #[must_use]
    pub fn with_cdxml(self, cdxml: String) -> ClipboardWritePayload {
        ClipboardWritePayload::from(self).with_cdxml(cdxml)
    }

    /// Returns the bytes corresponding to a macOS UTI, if part of this payload.
    #[must_use]
    pub fn bytes_for_macos_uti(&self, uti: &str) -> Option<&[u8]> {
        match uti {
            UTI_SCENE => Some(&self.scene_json),
            UTI_PDF => Some(&self.pdf_1_4),
            UTI_SVG => Some(&self.svg),
            UTI_PNG => Some(&self.png_600dpi),
            _ => None,
        }
    }

    /// Returns the bytes corresponding to a Linux MIME type, if part of this payload.
    #[must_use]
    pub fn bytes_for_linux_mime(&self, mime: &str) -> Option<&[u8]> {
        match mime {
            MIME_SCENE => Some(&self.scene_json),
            MIME_PDF => Some(&self.pdf_1_4),
            MIME_SVG => Some(&self.svg),
            MIME_PNG => Some(&self.png_600dpi),
            _ => None,
        }
    }
}

/// Full multi-representation vector + chemical-interchange clipboard write payload supporting
/// native binary `CDX` (`VjCD0100`) and `CDXML` alongside BondSmith `SceneIR`, PDF 1.4,
/// SVG, 600-DPI PNG, and Windows EMF.
#[derive(Clone, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct ClipboardWritePayload {
    /// UTF-8 JSON bytes of the native BondSmith `SceneGraph` (`structure.scene.json`).
    pub scene_json: Vec<u8>,
    /// Strict PDF 1.4 bytes (`%PDF-1.4`) emitted by `chem-render` (`krilla`).
    pub pdf_1_4: Vec<u8>,
    /// Standalone SVG 1.1/2.0 bytes with explicit `pt` dimensions and embedded `<metadata>`.
    pub svg: Vec<u8>,
    /// 600-DPI PNG bytes with `pHYs` (`23,622 px/m`) and embedded `SceneIR` `iTXt` chunk.
    pub png_600dpi: Vec<u8>,
    /// Optional Windows `EmfPlusDual` Enhanced Metafile bytes (with embedded `GDICOMMENT`).
    #[serde(default)]
    pub emf_plus_dual: Option<Vec<u8>>,
    /// Optional binary CDX interchange (`VjCD0100`) bytes.
    #[serde(default)]
    pub cdx_bytes: Option<Vec<u8>>,
    /// Optional CDXML (`<CDXML>`) text.
    #[serde(default)]
    pub cdxml: Option<String>,
}

impl From<ClipboardPayload> for ClipboardWritePayload {
    fn from(p: ClipboardPayload) -> Self {
        Self {
            scene_json: p.scene_json,
            pdf_1_4: p.pdf_1_4,
            svg: p.svg,
            png_600dpi: p.png_600dpi,
            emf_plus_dual: p.emf_plus_dual,
            cdx_bytes: None,
            cdxml: None,
        }
    }
}

impl ClipboardWritePayload {
    /// Attaches binary CDX interchange (`VjCD0100`) bytes.
    #[must_use]
    pub fn with_cdx(mut self, cdx_bytes: Vec<u8>) -> Self {
        self.cdx_bytes = Some(cdx_bytes);
        self
    }

    /// Attaches CDXML (`<CDXML>`) text.
    #[must_use]
    pub fn with_cdxml(mut self, cdxml: String) -> Self {
        self.cdxml = Some(cdxml);
        self
    }

    /// Attaches Windows Enhanced Metafile (`EMF`) bytes.
    #[must_use]
    pub fn with_emf(mut self, emf_plus_dual: Vec<u8>) -> Self {
        self.emf_plus_dual = Some(emf_plus_dual);
        self
    }

    /// Validates all required graphic/scene headers plus any optional `cdx_bytes` / `cdxml`.
    pub fn validate(&self) -> Result<(), ClipboardError> {
        validate_core_representations(&self.scene_json, &self.pdf_1_4, &self.svg, &self.png_600dpi)?;
        if let Some(cdx) = self.cdx_bytes.as_deref() {
            validate_cdx_bytes(cdx)?;
        }
        if let Some(xml) = self.cdxml.as_deref() {
            validate_cdxml_str(xml)?;
        }
        Ok(())
    }

    /// Returns the exact macOS UTI list to declare for this payload under `profile`.
    #[must_use]
    pub fn macos_uti_order(&self, profile: CopyProfile) -> Vec<&'static str> {
        profile
            .macos_uti_order_with_chem()
            .into_iter()
            .filter(|uti| self.bytes_for_macos_uti(uti).is_some())
            .collect()
    }

    /// Returns the exact Linux MIME list to offer for this payload under `profile`.
    #[must_use]
    pub fn linux_mime_order(&self, profile: CopyProfile) -> Vec<&'static str> {
        profile
            .linux_mime_order_with_chem()
            .into_iter()
            .filter(|mime| self.bytes_for_linux_mime(mime).is_some())
            .collect()
    }

    /// Returns the exact Windows custom registered format list for this payload under `profile`.
    #[must_use]
    pub fn windows_custom_format_order(&self, profile: CopyProfile) -> Vec<&'static str> {
        profile
            .windows_custom_format_order_with_chem()
            .into_iter()
            .filter(|fmt| self.bytes_for_windows_format(fmt).is_some())
            .collect()
    }

    /// Returns the bytes corresponding to a macOS UTI, if present in this payload.
    #[must_use]
    pub fn bytes_for_macos_uti(&self, uti: &str) -> Option<&[u8]> {
        match uti {
            UTI_SCENE => Some(&self.scene_json),
            UTI_CDX | UTI_CDX_LEGACY => self.cdx_bytes.as_deref(),
            UTI_CDXML | UTI_CDXML_TEXT => self.cdxml.as_deref().map(str::as_bytes),
            UTI_PDF => Some(&self.pdf_1_4),
            UTI_SVG => Some(&self.svg),
            UTI_PNG => Some(&self.png_600dpi),
            _ => None,
        }
    }

    /// Returns the bytes corresponding to a Linux MIME type, if present in this payload.
    #[must_use]
    pub fn bytes_for_linux_mime(&self, mime: &str) -> Option<&[u8]> {
        match mime {
            MIME_SCENE => Some(&self.scene_json),
            MIME_CDX => self.cdx_bytes.as_deref(),
            MIME_CDXML => self.cdxml.as_deref().map(str::as_bytes),
            MIME_PDF => Some(&self.pdf_1_4),
            MIME_SVG => Some(&self.svg),
            MIME_PNG => Some(&self.png_600dpi),
            _ => None,
        }
    }

    /// Returns the bytes corresponding to a Windows registered format name, if present.
    #[must_use]
    pub fn bytes_for_windows_format(&self, format_name: &str) -> Option<&[u8]> {
        match format_name {
            WIN_FORMAT_SCENE => Some(&self.scene_json),
            WIN_FORMAT_CDX => self.cdx_bytes.as_deref(),
            WIN_FORMAT_CDXML | WIN_FORMAT_CDXML_ALT => self.cdxml.as_deref().map(str::as_bytes),
            WIN_FORMAT_SVG => Some(&self.svg),
            WIN_FORMAT_PNG => Some(&self.png_600dpi),
            _ => None,
        }
    }
}

fn validate_core_representations(
    scene_json: &[u8],
    pdf_1_4: &[u8],
    svg: &[u8],
    png_600dpi: &[u8],
) -> Result<(), ClipboardError> {
    if scene_json.is_empty() {
        return Err(ClipboardError::InvalidPayload(
            "scene_json must not be empty".to_owned(),
        ));
    }
    if std::str::from_utf8(scene_json).is_err() {
        return Err(ClipboardError::InvalidPayload(
            "scene_json must be valid UTF-8".to_owned(),
        ));
    }
    if !pdf_1_4.starts_with(b"%PDF-1.4") {
        return Err(ClipboardError::InvalidPayload(
            "pdf_1_4 must start with `%PDF-1.4` header (strict PDF 1.4 required for cross-platform compatibility)"
                .to_owned(),
        ));
    }
    let svg_str = std::str::from_utf8(svg)
        .map_err(|_| ClipboardError::InvalidPayload("svg must be valid UTF-8".to_owned()))?;
    if !svg_str.contains("<svg") {
        return Err(ClipboardError::InvalidPayload(
            "svg must contain an `<svg` root element".to_owned(),
        ));
    }
    if !png_600dpi.starts_with(PNG_SIGNATURE) {
        return Err(ClipboardError::InvalidPayload(
            "png_600dpi must start with a valid PNG signature".to_owned(),
        ));
    }
    Ok(())
}

/// Priority-ordered result returned by legacy Smart Paste (`⌘V` / `Ctrl+V`).
///
/// For native binary `CDX`, `CDXML`, `MOL/SDF`, and EMF physical bounding-box metadata, use
/// [`crate::read_smart_paste_content`] returning [`SmartPasteContent`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ClipboardReadResult {
    SceneJson(Vec<u8>),
    Svg(Vec<u8>),
    Pdf(Vec<u8>),
    Png(Vec<u8>),
    PlainText(String),
    Empty,
}

/// Priority tier selected by Smart Paste, strictly ordered from highest to lowest chemical
/// fidelity:
///
/// `BondSmithScene -> Cdx -> Cdxml -> MolSdf -> EmbeddedSceneIr -> PlainText -> FallbackGraphic -> Empty`
#[derive(
    Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash, serde::Serialize,
    serde::Deserialize,
)]
pub enum SmartPastePriority {
    /// Native BondSmith `SceneIR` JSON.
    BondSmithScene = 0,
    /// Binary CDX interchange format (`VjCD0100`).
    Cdx = 1,
    /// CDXML (`<CDXML>`).
    Cdxml = 2,
    /// MDL CTfile MOL / SDF (`V2000` / `V3000` / `M  END`).
    MolSdf = 3,
    /// Embedded BondSmith `SceneIR` recovered from EMF (`BFHS`), SVG, PDF, or PNG metadata.
    EmbeddedSceneIr = 4,
    /// Plain-text SMILES, InChI, InChIKey, chemical name, or text snippet.
    PlainText = 5,
    /// Unannotated fallback graphic (SVG, PDF, or PNG).
    FallbackGraphic = 6,
    /// Empty clipboard or no recognized format.
    #[default]
    Empty = 7,
}

/// Priority-resolved Smart Paste payload supporting native BondSmith `SceneIR`, binary `CDX`,
/// `CDXML`, `MOL/SDF`, embedded EMF/SVG/PDF/PNG `SceneIR` (with exact EMF physical bounds),
/// plain-text identifiers, and fallback graphics.
#[derive(Clone, Debug, Default, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct SmartPasteContent {
    /// Winning priority tier selected from the clipboard.
    #[serde(default)]
    pub priority: SmartPastePriority,
    /// Native BondSmith `SceneIR` JSON bytes (from native scene format or EMF `BFHS` comment).
    #[serde(default)]
    pub scene_json: Option<Vec<u8>>,
    /// Exact physical bounding-box dimensions in points recovered from a Windows EMF `BFHS`
    /// `EMR_COMMENT` record (for exact-scale PowerPoint / Word round-trips).
    #[serde(default)]
    pub emf_bounds_pt: Option<EmfPhysicalBounds>,
    /// Validated binary CDX interchange (`VjCD0100`) bytes.
    #[serde(default)]
    pub cdx_bytes: Option<Vec<u8>>,
    /// Validated CDXML (`<CDXML>`) text.
    #[serde(default)]
    pub cdxml: Option<String>,
    /// Validated MDL CTfile MOL / SDF text.
    #[serde(default)]
    pub mol_sdf: Option<String>,
    /// Standalone SVG bytes (BondSmith-annotated if `priority == EmbeddedSceneIr`, else fallback).
    #[serde(default)]
    pub svg: Option<Vec<u8>>,
    /// PDF 1.4 bytes (BondSmith-annotated if `priority == EmbeddedSceneIr`, else fallback).
    #[serde(default)]
    pub pdf: Option<Vec<u8>>,
    /// PNG bytes (BondSmith-annotated if `priority == EmbeddedSceneIr`, else fallback).
    #[serde(default)]
    pub png: Option<Vec<u8>>,
    /// Plain-text SMILES / InChI / Name (or text representation).
    #[serde(default)]
    pub plain_text: Option<String>,
    /// OS clipboard format identifier (UTI, Win32 format name, or MIME type) that supplied the
    /// winning payload.
    #[serde(default)]
    pub source_format: Option<String>,
}

impl SmartPasteContent {
    /// Constructs an empty [`SmartPasteContent`].
    #[must_use]
    pub fn empty() -> Self {
        Self::default()
    }

    /// Returns `true` when no chemical or graphic content was found on the clipboard.
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        matches!(self.priority, SmartPastePriority::Empty)
    }

    /// Converts this rich Smart Paste content into the backwards-compatible
    /// [`ClipboardReadResult`] enum consumed by legacy callers.
    ///
    /// Note: legacy [`ClipboardReadResult`] has no binary `Cdx` variant, so when `priority == Cdx`
    /// it falls back to any companion `cdxml`, `mol_sdf`, `plain_text`, or graphic if attached;
    /// callers wanting binary `CDX` directly should consume [`SmartPasteContent`] via
    /// [`crate::read_smart_paste_content`].
    #[must_use]
    pub fn into_legacy_read_result(self) -> ClipboardReadResult {
        match self.priority {
            SmartPastePriority::BondSmithScene => self
                .scene_json
                .map_or(ClipboardReadResult::Empty, ClipboardReadResult::SceneJson),
            SmartPastePriority::Cdx => {
                if let Some(xml) = self.cdxml {
                    ClipboardReadResult::PlainText(xml)
                } else if let Some(mol) = self.mol_sdf {
                    ClipboardReadResult::PlainText(mol)
                } else if let Some(text) = self.plain_text {
                    ClipboardReadResult::PlainText(text)
                } else if let Some(svg) = self.svg {
                    ClipboardReadResult::Svg(svg)
                } else if let Some(pdf) = self.pdf {
                    ClipboardReadResult::Pdf(pdf)
                } else if let Some(png) = self.png {
                    ClipboardReadResult::Png(png)
                } else {
                    ClipboardReadResult::Empty
                }
            }
            SmartPastePriority::Cdxml => self
                .cdxml
                .or(self.plain_text)
                .map_or(ClipboardReadResult::Empty, ClipboardReadResult::PlainText),
            SmartPastePriority::MolSdf => self
                .mol_sdf
                .or(self.plain_text)
                .map_or(ClipboardReadResult::Empty, ClipboardReadResult::PlainText),
            SmartPastePriority::EmbeddedSceneIr => {
                if let Some(scene) = self.scene_json {
                    ClipboardReadResult::SceneJson(scene)
                } else if let Some(svg) = self.svg {
                    ClipboardReadResult::Svg(svg)
                } else if let Some(pdf) = self.pdf {
                    ClipboardReadResult::Pdf(pdf)
                } else if let Some(png) = self.png {
                    ClipboardReadResult::Png(png)
                } else {
                    ClipboardReadResult::Empty
                }
            }
            SmartPastePriority::PlainText => self
                .plain_text
                .map_or(ClipboardReadResult::Empty, ClipboardReadResult::PlainText),
            SmartPastePriority::FallbackGraphic => {
                if let Some(svg) = self.svg {
                    ClipboardReadResult::Svg(svg)
                } else if let Some(pdf) = self.pdf {
                    ClipboardReadResult::Pdf(pdf)
                } else if let Some(png) = self.png {
                    ClipboardReadResult::Png(png)
                } else {
                    ClipboardReadResult::Empty
                }
            }
            SmartPastePriority::Empty => ClipboardReadResult::Empty,
        }
    }
}

/// Resolves Smart Paste priority from a lazy format fetcher using the canonical hierarchy:
///
/// **`BondSmith Scene -> CDX -> CDXML -> MOL/SDF -> EMF/SVG/PDF/PNG SceneIR -> SMILES/InChI/Name -> Fallback Graphic`**
///
/// Short-circuits as soon as a valid high-priority representation is found so lazy OS providers
/// (macOS `NSPasteboardItemDataProvider`, Windows `WM_RENDERFORMAT`) are never triggered
/// unnecessarily. Malformed or truncated `CDX` / `CDXML` / `MOL` payloads are rejected cleanly
/// without panicking and fall through to the next valid representation.
pub fn resolve_smart_paste_with<F>(platform: ClipboardPlatform, mut fetch: F) -> SmartPasteContent
where
    F: FnMut(&str) -> Option<Vec<u8>>,
{
    let scene_fmt = match platform {
        ClipboardPlatform::MacOs => UTI_SCENE,
        ClipboardPlatform::Windows => WIN_FORMAT_SCENE,
        ClipboardPlatform::Linux => MIME_SCENE,
    };

    // Tier 1: Native BondSmith SceneIR JSON.
    if let Some(raw) = fetch(scene_fmt) {
        let trimmed = trim_trailing_nul_bytes(&raw).to_vec();
        if !trimmed.is_empty() {
            return SmartPasteContent {
                priority: SmartPastePriority::BondSmithScene,
                scene_json: Some(trimmed),
                source_format: Some(scene_fmt.to_owned()),
                ..SmartPasteContent::default()
            };
        }
    }

    // Tier 2: Binary CDX interchange format (`VjCD0100`).
    for &fmt in platform.cdx_formats() {
        if let Some(bytes) = fetch(fmt)
            && validate_cdx_bytes(&bytes).is_ok()
        {
            return SmartPasteContent {
                priority: SmartPastePriority::Cdx,
                cdx_bytes: Some(bytes),
                source_format: Some(fmt.to_owned()),
                ..SmartPasteContent::default()
            };
        }
    }

    // Tier 3: Native CDXML (`<CDXML>`).
    for &fmt in platform.cdxml_formats() {
        if let Some(bytes) = fetch(fmt) {
            let trimmed = trim_trailing_nul_bytes(&bytes);
            if let Ok(text) = std::str::from_utf8(trimmed)
                && validate_cdxml_str(text).is_ok()
            {
                return SmartPasteContent {
                    priority: SmartPastePriority::Cdxml,
                    cdxml: Some(text.trim_start_matches('\u{FEFF}').to_owned()),
                    source_format: Some(fmt.to_owned()),
                    ..SmartPasteContent::default()
                };
            }
        }
    }

    // Tier 4: Native MDL MOL / SDF.
    for &fmt in platform.mol_formats() {
        if let Some(bytes) = fetch(fmt)
            && let Some(mol_text) = decode_mdlct_or_mol_bytes(&bytes)
        {
            return SmartPasteContent {
                priority: SmartPastePriority::MolSdf,
                mol_sdf: Some(mol_text),
                source_format: Some(fmt.to_owned()),
                ..SmartPasteContent::default()
            };
        }
    }

    // Tier 5: Embedded BondSmith SceneIR inside EMF / SVG / PDF / PNG; record highest-priority
    // unannotated graphic as Tier 7 fallback only.
    if matches!(platform, ClipboardPlatform::Windows)
        && let Some(emf_bytes) = fetch(WIN_FORMAT_EMF_LABEL)
        && let Some(extracted) = extract_emf_scene_with_bounds(&emf_bytes)
        && !extracted.scene_json.is_empty()
    {
        return SmartPasteContent {
            priority: SmartPastePriority::EmbeddedSceneIr,
            scene_json: Some(extracted.scene_json),
            emf_bounds_pt: extracted.bounds,
            source_format: Some(WIN_FORMAT_EMF_LABEL.to_owned()),
            ..SmartPasteContent::default()
        };
    }

    let mut fallback_graphic: Option<SmartPasteContent> = None;

    let svg_fmt = match platform {
        ClipboardPlatform::MacOs => UTI_SVG,
        ClipboardPlatform::Windows => WIN_FORMAT_SVG,
        ClipboardPlatform::Linux => MIME_SVG,
    };
    if let Some(raw) = fetch(svg_fmt) {
        let bytes = trim_trailing_nul_bytes(&raw).to_vec();
        if svg_has_bondsmith_metadata(&bytes) {
            return SmartPasteContent {
                priority: SmartPastePriority::EmbeddedSceneIr,
                svg: Some(bytes),
                source_format: Some(svg_fmt.to_owned()),
                ..SmartPasteContent::default()
            };
        }
        if !bytes.is_empty() {
            fallback_graphic.get_or_insert(SmartPasteContent {
                priority: SmartPastePriority::FallbackGraphic,
                svg: Some(bytes),
                source_format: Some(svg_fmt.to_owned()),
                ..SmartPasteContent::default()
            });
        }
    }

    let pdf_fmt = match platform {
        ClipboardPlatform::MacOs => Some(UTI_PDF),
        ClipboardPlatform::Linux => Some(MIME_PDF),
        ClipboardPlatform::Windows => None,
    };
    if let Some(fmt) = pdf_fmt
        && let Some(bytes) = fetch(fmt)
    {
        if pdf_has_bondsmith_metadata(&bytes) {
            return SmartPasteContent {
                priority: SmartPastePriority::EmbeddedSceneIr,
                pdf: Some(bytes),
                source_format: Some(fmt.to_owned()),
                ..SmartPasteContent::default()
            };
        }
        if !bytes.is_empty() {
            fallback_graphic.get_or_insert(SmartPasteContent {
                priority: SmartPastePriority::FallbackGraphic,
                pdf: Some(bytes),
                source_format: Some(fmt.to_owned()),
                ..SmartPasteContent::default()
            });
        }
    }

    let png_fmt = match platform {
        ClipboardPlatform::MacOs => UTI_PNG,
        ClipboardPlatform::Windows => WIN_FORMAT_PNG,
        ClipboardPlatform::Linux => MIME_PNG,
    };
    if let Some(bytes) = fetch(png_fmt) {
        if png_has_bondsmith_metadata(&bytes) {
            return SmartPasteContent {
                priority: SmartPastePriority::EmbeddedSceneIr,
                png: Some(bytes),
                source_format: Some(png_fmt.to_owned()),
                ..SmartPasteContent::default()
            };
        }
        if !bytes.is_empty() {
            fallback_graphic.get_or_insert(SmartPasteContent {
                priority: SmartPastePriority::FallbackGraphic,
                png: Some(bytes),
                source_format: Some(png_fmt.to_owned()),
                ..SmartPasteContent::default()
            });
        }
    }

    // Tier 6: Plain text (SMILES / InChI / Name, or inline CDXML / MOL copied as text).
    let text_formats: &[&str] = match platform {
        ClipboardPlatform::MacOs => &[UTI_PLAIN_TEXT],
        ClipboardPlatform::Windows => &["CF_UNICODETEXT"],
        ClipboardPlatform::Linux => &[MIME_PLAIN_TEXT, "UTF8_STRING", "text/plain", "STRING"],
    };
    for &fmt in text_formats {
        if let Some(bytes) = fetch(fmt) {
            let trimmed = trim_trailing_nul_bytes(&bytes);
            let text = String::from_utf8_lossy(trimmed).into_owned();
            if !text.trim().is_empty() {
                if validate_cdxml_str(&text).is_ok() {
                    return SmartPasteContent {
                        priority: SmartPastePriority::Cdxml,
                        cdxml: Some(text.clone()),
                        plain_text: Some(text),
                        source_format: Some(fmt.to_owned()),
                        ..SmartPasteContent::default()
                    };
                }
                if is_mol_or_sdf_text(&text) {
                    return SmartPasteContent {
                        priority: SmartPastePriority::MolSdf,
                        mol_sdf: Some(text.clone()),
                        plain_text: Some(text),
                        source_format: Some(fmt.to_owned()),
                        ..SmartPasteContent::default()
                    };
                }
                return SmartPasteContent {
                    priority: SmartPastePriority::PlainText,
                    plain_text: Some(text),
                    source_format: Some(fmt.to_owned()),
                    ..SmartPasteContent::default()
                };
            }
        }
    }

    // Tier 7 / 8: Fallback graphic or Empty.
    fallback_graphic.unwrap_or_else(SmartPasteContent::empty)
}

/// Resolves Smart Paste priority from an in-memory slice of `(format_id, raw_bytes)` clipboard
/// offers for `platform`.
#[must_use]
pub fn resolve_smart_paste_offers(
    platform: ClipboardPlatform,
    offers: &[(&str, &[u8])],
) -> SmartPasteContent {
    resolve_smart_paste_with(platform, |fmt| {
        offers
            .iter()
            .find(|(offered, _)| *offered == fmt)
            .map(|(_, bytes)| bytes.to_vec())
    })
}

/// Helper used by legacy `read_smart_paste()` wrappers when a clipboard holds binary `CDX`
/// (which has no variant on legacy [`ClipboardReadResult`]) so callers still receive live
/// editable `CDXML` / `MOL` / embedded graphics when also advertised on the clipboard.
#[allow(dead_code)]
pub(crate) fn legacy_read_result_with_cdx_fallback<F>(
    platform: ClipboardPlatform,
    content: SmartPasteContent,
    mut fetch: F,
) -> ClipboardReadResult
where
    F: FnMut(&str) -> Option<Vec<u8>>,
{
    if content.priority != SmartPastePriority::Cdx {
        return content.into_legacy_read_result();
    }
    let fallback = resolve_smart_paste_with(platform, |fmt| {
        if platform.cdx_formats().contains(&fmt) {
            None
        } else {
            fetch(fmt)
        }
    });
    fallback.into_legacy_read_result()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn png_with_chunk(ctype: &[u8; 4], data: &[u8]) -> Vec<u8> {
        let mut out = Vec::new();
        out.extend_from_slice(PNG_SIGNATURE);
        out.extend_from_slice(&(data.len() as u32).to_be_bytes());
        out.extend_from_slice(ctype);
        out.extend_from_slice(data);
        out.extend_from_slice(&[0u8; 4]);
        out.extend_from_slice(&0u32.to_be_bytes());
        out.extend_from_slice(b"IEND");
        out.extend_from_slice(&[0u8; 4]);
        out
    }

    #[test]
    fn bondsmith_metadata_sniffers_distinguish_annotated_from_plain_graphics() {
        assert!(!svg_has_bondsmith_metadata(b"<svg><rect/></svg>"));
        assert!(!svg_has_bondsmith_metadata(b"<svg><bondsmith:scene_extra/></svg>"));
        assert!(svg_has_bondsmith_metadata(
            b"<svg><metadata><bondsmith:scene xmlns:bondsmith='x'>{}</bondsmith:scene></metadata></svg>"
        ));
        assert!(svg_has_bondsmith_metadata(b"<svg><bondsmith:scene>{}</bondsmith:scene></svg>"));

        assert!(!pdf_has_bondsmith_metadata(b"%PDF-1.4\n%%EOF\n"));
        assert!(pdf_has_bondsmith_metadata(
            b"%PDF-1.4\nBioForHumanityChemScene:AAAA\n%%EOF\n"
        ));

        let plain_png = png_with_chunk(b"IHDR", &[0u8; 13]);
        assert!(!png_has_bondsmith_metadata(&plain_png));

        let mut itxt = Vec::new();
        itxt.extend_from_slice(PNG_SCENE_ITXT_KEYWORD);
        itxt.extend_from_slice(b"\0\0\0\0\0payload");
        let annotated_png = png_with_chunk(b"iTXt", &itxt);
        assert!(png_has_bondsmith_metadata(&annotated_png));

        // Hostile oversized PNG chunk length must return false without wrapping or panicking.
        let mut hostile_png = PNG_SIGNATURE.to_vec();
        hostile_png.extend_from_slice(&u32::MAX.to_be_bytes());
        hostile_png.extend_from_slice(b"iTXt");
        hostile_png.extend_from_slice(&[0u8; 8]);
        assert!(!png_has_bondsmith_metadata(&hostile_png));
    }

    #[test]
    fn win32_destroy_clipboard_guard_preserves_state_when_owner_and_sequence_match() {
        use std::sync::Mutex;

        #[derive(Debug, PartialEq, Eq)]
        struct FakeDelayedState {
            tag: &'static str,
            sequence_number: u32,
        }

        let owner_hwnd: isize = 0x1234_5678;
        let other_hwnd: isize = 0x8765_4321;

        assert!(!should_clear_win32_delayed_state(owner_hwnd, owner_hwnd, 42, 42));
        assert!(should_clear_win32_delayed_state(owner_hwnd, other_hwnd, 42, 42));
        assert!(should_clear_win32_delayed_state(owner_hwnd, 0, 42, 42));
        assert!(should_clear_win32_delayed_state(owner_hwnd, owner_hwnd, 42, 43));

        // 1. Stale async WM_DESTROYCLIPBOARD arrives after copy_vector installed seq=42 on owner_hwnd:
        //    owner still equals hwnd AND sequence still equals 42 -> MUST preserve delayed_state!
        let slot = Mutex::new(Some(FakeDelayedState {
            tag: "fresh-copy",
            sequence_number: 42,
        }));
        let cleared = clear_win32_delayed_state_if_stale(
            &slot,
            |s| s.sequence_number,
            owner_hwnd,
            || (owner_hwnd, 42),
        );
        assert!(!cleared, "matching owner + sequence must preserve delayed_state");
        assert_eq!(
            *slot.lock().unwrap(),
            Some(FakeDelayedState {
                tag: "fresh-copy",
                sequence_number: 42,
            })
        );

        // 2. Sequence advanced under same owner (e.g. EmptyClipboard or copy_smiles_text):
        //    MUST clear stale delayed_state.
        let cleared_seq = clear_win32_delayed_state_if_stale(
            &slot,
            |s| s.sequence_number,
            owner_hwnd,
            || (owner_hwnd, 43),
        );
        assert!(cleared_seq, "changed sequence number must clear stale delayed_state");
        assert!(slot.lock().unwrap().is_none());

        // 3. Another application took clipboard ownership (owner != hwnd): MUST clear delayed_state.
        *slot.lock().unwrap() = Some(FakeDelayedState {
            tag: "second-copy",
            sequence_number: 99,
        });
        let cleared_owner = clear_win32_delayed_state_if_stale(
            &slot,
            |s| s.sequence_number,
            owner_hwnd,
            || (other_hwnd, 99),
        );
        assert!(cleared_owner, "different clipboard owner must clear delayed_state");
        assert!(slot.lock().unwrap().is_none());

        // 4. Already-empty slot returns false without invoking query.
        let mut queried = false;
        let cleared_empty = clear_win32_delayed_state_if_stale(
            &slot,
            |s| s.sequence_number,
            owner_hwnd,
            || {
                queried = true;
                (other_hwnd, 100)
            },
        );
        assert!(!cleared_empty);
        assert!(!queried);
    }
}

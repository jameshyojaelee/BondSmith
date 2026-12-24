//! Shared clipboard types, format identifiers, copy profiles, and payload validation
//!.
//!
//! Note: v0.1 deliberately omits CDX/CDXML clipboard UTIs (deferred to v1.0 alongside `cdx-rs`).

use thiserror::Error;

/// Native BondSmith editable scene UTI (macOS) and custom format name (Windows).
pub const UTI_SCENE: &str = "org.bioforhumanity.bondsmith.scene";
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
/// Windows registered clipboard format for standalone SVG.
pub const WIN_FORMAT_SVG: &str = MIME_SVG;
/// Windows registered clipboard format for 600-DPI PNG.
pub const WIN_FORMAT_PNG: &str = "PNG";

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

/// Multi-representation copy profile.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum CopyProfile {
    /// Default macOS profile (`⌘C`): Keynote / Pages / Illustrator / Affinity.
    /// Declares `scene` -> `com.adobe.pdf` (PDF 1.4) -> `public.svg-image` -> `public.png`.
    #[default]
    UniversalMac,
    /// Cross-platform MS Office profile (`⇧⌥⌘C`): Word / PowerPoint Mac <-> Windows safe.
    /// Promotes `public.svg-image` ahead of `com.adobe.pdf` so decks stay 100% vector on Windows.
    MsOfficeSvgFirst,
}

impl CopyProfile {
    /// Exact macOS `NSPasteboard` UTI declaration order (index 0 = highest fidelity).
    /// Strictly omits `public.tiff`, `public.utf8-plain-text`, and v1.0 CDX/CDXML UTIs.
    #[must_use]
    pub const fn macos_uti_order(self) -> [&'static str; 4] {
        match self {
            Self::UniversalMac => [UTI_SCENE, UTI_PDF, UTI_SVG, UTI_PNG],
            Self::MsOfficeSvgFirst => [UTI_SCENE, UTI_SVG, UTI_PDF, UTI_PNG],
        }
    }

    /// Exact Linux Wayland/X11 MIME offer order honoring the active profile.
    /// Strictly omits `text/plain` on vector copy.
    #[must_use]
    pub const fn linux_mime_order(self) -> [&'static str; 4] {
        match self {
            Self::UniversalMac => [MIME_SCENE, MIME_PDF, MIME_SVG, MIME_PNG],
            Self::MsOfficeSvgFirst => [MIME_SCENE, MIME_SVG, MIME_PDF, MIME_PNG],
        }
    }

    /// Exact Windows logical format preference order for vector copy (omitting `CF_UNICODETEXT`).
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
}

/// Pre-rendered multi-representation graphic + native scene payload for vector copy.
#[derive(Clone, Debug, PartialEq, Eq)]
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
    pub emf_plus_dual: Option<Vec<u8>>,
}

impl ClipboardPayload {
    /// Validates format headers before declaring data on the OS clipboard.
    pub fn validate(&self) -> Result<(), ClipboardError> {
        if self.scene_json.is_empty() {
            return Err(ClipboardError::InvalidPayload(
                "scene_json must not be empty".to_owned(),
            ));
        }
        if std::str::from_utf8(&self.scene_json).is_err() {
            return Err(ClipboardError::InvalidPayload(
                "scene_json must be valid UTF-8".to_owned(),
            ));
        }
        if !self.pdf_1_4.starts_with(b"%PDF-1.4") {
            return Err(ClipboardError::InvalidPayload(
                "pdf_1_4 must start with `%PDF-1.4` header (strict PDF 1.4 required for cross-platform compatibility)"
                    .to_owned(),
            ));
        }
        let svg_str = std::str::from_utf8(&self.svg).map_err(|_| {
            ClipboardError::InvalidPayload("svg must be valid UTF-8".to_owned())
        })?;
        if !svg_str.contains("<svg") {
            return Err(ClipboardError::InvalidPayload(
                "svg must contain an `<svg` root element".to_owned(),
            ));
        }
        if !self.png_600dpi.starts_with(PNG_SIGNATURE) {
            return Err(ClipboardError::InvalidPayload(
                "png_600dpi must start with a valid PNG signature".to_owned(),
            ));
        }
        Ok(())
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

/// Priority-ordered result returned by Smart Paste (`⌘V` / `Ctrl+V`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ClipboardReadResult {
    SceneJson(Vec<u8>),
    Svg(Vec<u8>),
    Pdf(Vec<u8>),
    Png(Vec<u8>),
    PlainText(String),
    Empty,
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

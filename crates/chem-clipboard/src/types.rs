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
const PNG_SIGNATURE: &[u8; 8] = b"\x89PNG\r\n\x1a\n";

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

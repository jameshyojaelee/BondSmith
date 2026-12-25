//! Linux Wayland/X11 clipboard backend.
//!
//! A vector copy is described by a [`LinuxClipboardManifest`] carrying BondSmith scene JSON,
//! optional binary `CDX` (`chemical/x-cdx`) and `CDXML` (`chemical/x-cdxml`), SVG, PDF, and PNG.
//! The `wl-copy` / `xclip` helpers can own the selection for only one MIME type at a time,
//! and a second invocation replaces the first, so other applications are offered exactly one:
//! `image/png` for [`CopyProfile::UniversalMac`] or `image/svg+xml` for
//! [`CopyProfile::MsOfficeSvgFirst`]. The complete manifest stays cached in this process, and
//! Smart Paste returns its scene for as long as the system clipboard still holds our copy.
//!
//! Vector copy never requests a `text/plain` offer, but `wl-copy` treats `image/svg+xml` as text and
//! adds plain-text aliases for the SVG source on its own. Sessions without a display server or
//! helper report [`ClipboardError::PlatformUnavailable`].

use std::env;
use std::io::Write as _;
use std::process::{Command, Stdio};
use std::sync::{Mutex, MutexGuard, PoisonError};

use crate::types::{
    ClipboardError, ClipboardPlatform, ClipboardReadResult, ClipboardWritePayload, CopyProfile,
    MIME_PLAIN_TEXT, MIME_PNG, MIME_SCENE, MIME_SVG, SmartPasteContent, SmartPastePriority,
    legacy_read_result_with_cdx_fallback, resolve_smart_paste_with,
};

/// Every representation of one vector copy, in [`CopyProfile`] order.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LinuxClipboardManifest {
    payload: ClipboardWritePayload,
    profile: CopyProfile,
}

impl LinuxClipboardManifest {
    /// Validates `payload` and binds it to `profile`.
    pub fn new(
        payload: impl Into<ClipboardWritePayload>,
        profile: CopyProfile,
    ) -> Result<Self, ClipboardError> {
        let payload = payload.into();
        payload.validate()?;
        Ok(Self { payload, profile })
    }

    /// All MIME types with their bytes, highest fidelity first.
    pub fn offers(&self) -> impl Iterator<Item = (&'static str, &[u8])> {
        self.profile
            .linux_mime_order_with_chem()
            .into_iter()
            .filter_map(|mime| Some((mime, self.payload.bytes_for_linux_mime(mime)?)))
    }

    /// The one representation handed to a single-MIME helper: the format other applications are
    /// most likely to accept under the active profile.
    #[must_use]
    pub fn external_offer(&self) -> (&'static str, &[u8]) {
        match self.profile {
            CopyProfile::UniversalMac => (MIME_PNG, &self.payload.png_600dpi),
            CopyProfile::MsOfficeSvgFirst => (MIME_SVG, &self.payload.svg),
        }
    }
}

/// System clipboard access through whichever helper serves the session.
trait ClipboardHelper {
    fn write(&self, mime: &str, bytes: &[u8]) -> Result<(), ClipboardError>;
    /// Targets currently on the clipboard (empty when it holds nothing), or an error when the
    /// clipboard cannot be queried at all.
    fn targets(&self) -> Result<Vec<String>, ClipboardError>;
    fn read(&self, mime: &str) -> Option<Vec<u8>>;
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum DisplayServer {
    Wayland,
    X11,
}

impl DisplayServer {
    fn detect() -> Result<Self, ClipboardError> {
        let is_set = |name| env::var_os(name).is_some_and(|v| !v.is_empty());
        if is_set("WAYLAND_DISPLAY") {
            Ok(Self::Wayland)
        } else if is_set("DISPLAY") {
            Ok(Self::X11)
        } else {
            Err(ClipboardError::PlatformUnavailable(
                "neither WAYLAND_DISPLAY nor DISPLAY is set (headless session)".to_owned(),
            ))
        }
    }

    fn unavailable(self, error: &std::io::Error) -> ClipboardError {
        ClipboardError::PlatformUnavailable(format!(
            "clipboard helper unavailable for {self:?}: {error}"
        ))
    }

    fn command(self, wayland: (&str, &[&str]), x11_args: &[&str]) -> Command {
        let mut command = match self {
            Self::Wayland => {
                let mut c = Command::new(wayland.0);
                c.args(wayland.1);
                c
            }
            Self::X11 => {
                let mut c = Command::new("xclip");
                c.args(["-selection", "clipboard"]).args(x11_args);
                c
            }
        };
        // The writing helper forks into the background to serve the selection and inherits these
        // descriptors, so it must not be left holding a pipe nobody reads.
        command.stderr(Stdio::null());
        command
    }
}

impl ClipboardHelper for DisplayServer {
    fn write(&self, mime: &str, bytes: &[u8]) -> Result<(), ClipboardError> {
        let mut child = self
            .command(("wl-copy", &["--type", mime]), &["-t", mime, "-i"])
            .stdin(Stdio::piped())
            .stdout(Stdio::null())
            .spawn()
            .map_err(|e| self.unavailable(&e))?;

        // Reap the helper before reporting a write error; its exit status explains a broken pipe.
        let written = match child.stdin.take() {
            Some(mut stdin) => stdin.write_all(bytes),
            None => Ok(()),
        };
        let status = child
            .wait()
            .map_err(|e| ClipboardError::OsError(format!("clipboard helper wait failed: {e}")))?;
        if !status.success() {
            return Err(ClipboardError::OsError(format!(
                "clipboard helper exited with {status} for `{mime}`"
            )));
        }
        written.map_err(|e| ClipboardError::OsError(format!("failed writing clipboard stdin: {e}")))
    }

    fn targets(&self) -> Result<Vec<String>, ClipboardError> {
        let output = self
            .command(("wl-paste", &["--list-types"]), &["-t", "TARGETS", "-o"])
            .output()
            .map_err(|e| self.unavailable(&e))?;
        // Both helpers exit with an error when nothing is on the clipboard.
        if !output.status.success() {
            return Ok(Vec::new());
        }
        Ok(String::from_utf8_lossy(&output.stdout)
            .lines()
            .map(|line| line.trim().to_owned())
            .filter(|line| !line.is_empty())
            .collect())
    }

    fn read(&self, mime: &str) -> Option<Vec<u8>> {
        let output = self
            .command(
                ("wl-paste", &["--no-newline", "--type", mime]),
                &["-t", mime, "-o"],
            )
            .output()
            .ok()?;
        (output.status.success() && !output.stdout.is_empty()).then_some(output.stdout)
    }
}

/// The latest vector copy made by this process.
#[derive(Debug)]
struct CachedCopy {
    manifest: LinuxClipboardManifest,
    /// Whether the external offer reached the system clipboard.
    published: bool,
}

fn copy_cache() -> MutexGuard<'static, Option<CachedCopy>> {
    static CACHE: Mutex<Option<CachedCopy>> = Mutex::new(None);
    CACHE.lock().unwrap_or_else(PoisonError::into_inner)
}

fn copy_vector_via(
    helper: Result<impl ClipboardHelper, ClipboardError>,
    cache: &mut Option<CachedCopy>,
    manifest: LinuxClipboardManifest,
) -> Result<(), ClipboardError> {
    let (mime, bytes) = manifest.external_offer();
    let result = helper.and_then(|h| h.write(mime, bytes));
    *cache = Some(CachedCopy {
        manifest,
        published: result.is_ok(),
    });
    result
}

fn copy_text_via(
    helper: Result<impl ClipboardHelper, ClipboardError>,
    cache: &mut Option<CachedCopy>,
    text: &str,
) -> Result<(), ClipboardError> {
    helper?.write(MIME_PLAIN_TEXT, text.as_bytes())?;
    *cache = None;
    Ok(())
}

fn cached_scene_content(cache: &Option<CachedCopy>) -> Option<SmartPasteContent> {
    let copy = cache.as_ref()?;
    Some(SmartPasteContent {
        priority: SmartPastePriority::BondSmithScene,
        scene_json: Some(copy.manifest.payload.scene_json.clone()),
        source_format: Some(MIME_SCENE.to_owned()),
        ..SmartPasteContent::default()
    })
}

fn read_smart_paste_content_via(
    helper: Result<impl ClipboardHelper, ClipboardError>,
    cache: &mut Option<CachedCopy>,
) -> Result<SmartPasteContent, ClipboardError> {
    // An unreachable or empty clipboard cannot hold anything newer than our own copy.
    let (helper, targets) = match helper.and_then(|h| h.targets().map(|t| (h, t))) {
        Ok(found) => found,
        Err(e) => return cached_scene_content(cache).ok_or(e),
    };
    if targets.is_empty() {
        // Only fall back to the local cache when the copy never reached the system clipboard
        // (headless / unavailable helper). If a published copy was cleared or its replacing app
        // exited, retire the cache so stale structures cannot resurrect as phantom pastes.
        if cache.as_ref().is_some_and(|c| !c.published) {
            return Ok(cached_scene_content(cache).unwrap_or_else(SmartPasteContent::empty));
        }
        *cache = None;
        return Ok(SmartPasteContent::empty());
    }

    // Only request listed targets: `xclip` answers a request for any target with whatever bytes
    // it holds, so an unlisted scene request would return, say, PNG data labelled as scene JSON.
    let read = |mime: &str| {
        let listed = targets.iter().any(|t| t == mime);
        listed.then(|| helper.read(mime)).flatten()
    };

    // The cached scene is current only while the clipboard still holds the bytes we published;
    // otherwise another application has copied something since.
    if let Some(copy) = cache.as_ref() {
        let (mime, bytes) = copy.manifest.external_offer();
        if copy.published && read(mime).as_deref() == Some(bytes) {
            return Ok(cached_scene_content(cache).unwrap_or_else(SmartPasteContent::empty));
        }
    }
    *cache = None;

    Ok(resolve_smart_paste_with(ClipboardPlatform::Linux, read))
}

fn read_smart_paste_via(
    helper: Result<impl ClipboardHelper, ClipboardError>,
    cache: &mut Option<CachedCopy>,
) -> Result<ClipboardReadResult, ClipboardError> {
    // Keep helper ownership so legacy CDX fallback can inspect companion MIME targets if needed.
    let (helper, targets) = match helper.and_then(|h| h.targets().map(|t| (h, t))) {
        Ok(found) => found,
        Err(e) => {
            return cached_scene_content(cache)
                .map(SmartPasteContent::into_legacy_read_result)
                .ok_or(e);
        }
    };
    if targets.is_empty() {
        if cache.as_ref().is_some_and(|c| !c.published) {
            return Ok(cached_scene_content(cache)
                .map_or(ClipboardReadResult::Empty, SmartPasteContent::into_legacy_read_result));
        }
        *cache = None;
        return Ok(ClipboardReadResult::Empty);
    }

    let read = |mime: &str| {
        let listed = targets.iter().any(|t| t == mime);
        listed.then(|| helper.read(mime)).flatten()
    };

    if let Some(copy) = cache.as_ref() {
        let (mime, bytes) = copy.manifest.external_offer();
        if copy.published && read(mime).as_deref() == Some(bytes) {
            return Ok(ClipboardReadResult::SceneJson(
                copy.manifest.payload.scene_json.clone(),
            ));
        }
    }
    *cache = None;

    let content = resolve_smart_paste_with(ClipboardPlatform::Linux, read);
    Ok(legacy_read_result_with_cdx_fallback(
        ClipboardPlatform::Linux,
        content,
        read,
    ))
}

/// Copies a multi-representation vector payload on Linux Wayland/X11 honoring `profile`.
///
/// Other applications receive the profile's [`LinuxClipboardManifest::external_offer`]; every
/// representation is cached for Smart Paste inside this process, even when an error is returned
/// because the system clipboard is unreachable. See the module docs for `wl-copy` text aliases.
pub fn copy_vector(
    payload: impl Into<ClipboardWritePayload>,
    profile: CopyProfile,
) -> Result<(), ClipboardError> {
    let manifest = LinuxClipboardManifest::new(payload, profile)?;
    copy_vector_via(DisplayServer::detect(), &mut copy_cache(), manifest)
}

/// Copies plain-text SMILES exclusively as `text/plain;charset=utf-8`.
pub fn copy_smiles_text(smiles: &str) -> Result<(), ClipboardError> {
    if smiles.is_empty() {
        return Err(ClipboardError::InvalidPayload(
            "smiles string must not be empty".to_owned(),
        ));
    }
    copy_text_via(DisplayServer::detect(), &mut copy_cache(), smiles)
}

/// Reads the highest-fidelity representation available from the Linux clipboard.
///
/// A vector copy made by this process is returned as its original scene JSON until another
/// application replaces it.
pub fn read_smart_paste() -> Result<ClipboardReadResult, ClipboardError> {
    read_smart_paste_via(DisplayServer::detect(), &mut copy_cache())
}

/// Reads the highest-fidelity chemical or graphic representation from the Linux clipboard,
/// including `chemical/x-cdx`, `chemical/x-cdxml`, and `chemical/x-mdl-molfile`.
pub fn read_smart_paste_content() -> Result<SmartPasteContent, ClipboardError> {
    read_smart_paste_content_via(DisplayServer::detect(), &mut copy_cache())
}

#[cfg(test)]
mod tests {
    use std::cell::RefCell;

    use super::*;
    use crate::types::{CDX_MAGIC, ClipboardPayload, MIME_CDX, MIME_CDXML, MIME_MOL, MIME_PDF};

    const PLAIN_TEXT_TARGETS: [&str; 4] = [MIME_PLAIN_TEXT, "UTF8_STRING", "text/plain", "STRING"];

    /// In-memory selection owned by a single-target helper.
    #[derive(Default)]
    struct FakeHelper {
        selection: RefCell<Vec<(String, Vec<u8>)>>,
        /// Behave like `xclip`: answer unlisted targets with whatever is held.
        answers_any_target: bool,
        fails: bool,
    }

    impl FakeHelper {
        fn holding(entries: &[(&str, &[u8])]) -> Self {
            let fake = Self::default();
            fake.replace(entries);
            fake
        }

        /// Simulates another application taking the selection.
        fn replace(&self, entries: &[(&str, &[u8])]) {
            *self.selection.borrow_mut() = entries
                .iter()
                .map(|(mime, bytes)| ((*mime).to_owned(), bytes.to_vec()))
                .collect();
        }

        fn mimes(&self) -> Vec<String> {
            self.selection
                .borrow()
                .iter()
                .map(|e| e.0.clone())
                .collect()
        }

        fn unavailable() -> ClipboardError {
            ClipboardError::PlatformUnavailable("no helper".to_owned())
        }
    }

    impl ClipboardHelper for &FakeHelper {
        fn write(&self, mime: &str, bytes: &[u8]) -> Result<(), ClipboardError> {
            if self.fails {
                return Err(FakeHelper::unavailable());
            }
            self.replace(&[(mime, bytes)]);
            Ok(())
        }

        fn targets(&self) -> Result<Vec<String>, ClipboardError> {
            if self.fails {
                return Err(FakeHelper::unavailable());
            }
            Ok(self.mimes())
        }

        fn read(&self, mime: &str) -> Option<Vec<u8>> {
            let selection = self.selection.borrow();
            let exact = selection.iter().find(|e| e.0 == mime);
            exact
                .or_else(|| selection.first().filter(|_| self.answers_any_target))
                .map(|e| e.1.clone())
        }
    }

    const SCENE: &[u8] = br#"{"schema_version":1,"atoms":[]}"#;
    const PNG: &[u8] = b"\x89PNG\r\n\x1a\nours";
    const SVG: &[u8] = b"<svg xmlns=\"http://www.w3.org/2000/svg\"/>";
    const PROFILES: [CopyProfile; 2] = [CopyProfile::UniversalMac, CopyProfile::MsOfficeSvgFirst];

    fn manifest(profile: CopyProfile) -> LinuxClipboardManifest {
        let payload = ClipboardPayload {
            scene_json: SCENE.to_vec(),
            pdf_1_4: b"%PDF-1.4\n%%EOF\n".to_vec(),
            svg: SVG.to_vec(),
            png_600dpi: PNG.to_vec(),
            emf_plus_dual: None,
        };
        LinuxClipboardManifest::new(payload, profile).unwrap()
    }

    fn our_scene() -> ClipboardReadResult {
        ClipboardReadResult::SceneJson(SCENE.to_vec())
    }

    #[test]
    fn manifest_carries_all_four_representations_and_never_plain_text() {
        for profile in PROFILES {
            let manifest = manifest(profile);
            let offers: Vec<_> = manifest.offers().collect();
            let mimes: Vec<_> = offers.iter().map(|o| o.0).collect();
            assert_eq!(mimes, profile.linux_mime_order());
            assert_eq!(offers[0], (MIME_SCENE, SCENE));
            assert!(offers.contains(&(MIME_PNG, PNG)) && offers.contains(&(MIME_SVG, SVG)));
            assert!(!mimes.iter().any(|m| PLAIN_TEXT_TARGETS.contains(m)));
        }
        let mut invalid = manifest(CopyProfile::UniversalMac).payload;
        invalid.png_600dpi.clear();
        assert!(LinuxClipboardManifest::new(invalid, CopyProfile::UniversalMac).is_err());
    }

    #[test]
    fn external_offer_follows_the_profile() {
        for (profile, expected) in PROFILES.into_iter().zip([(MIME_PNG, PNG), (MIME_SVG, SVG)]) {
            assert_eq!(manifest(profile).external_offer(), expected);
            let (fake, mut cache) = (FakeHelper::default(), None);
            copy_vector_via(Ok(&fake), &mut cache, manifest(profile)).unwrap();
            assert_eq!(fake.mimes(), [expected.0]);
        }
    }

    #[test]
    fn smart_paste_recovers_the_scene_although_only_one_mime_was_published() {
        for profile in PROFILES {
            for answers_any_target in [false, true] {
                let fake = FakeHelper {
                    answers_any_target,
                    ..FakeHelper::default()
                };
                let mut cache = None;
                copy_vector_via(Ok(&fake), &mut cache, manifest(profile)).unwrap();
                for _ in 0..2 {
                    let pasted = read_smart_paste_via(Ok(&fake), &mut cache).unwrap();
                    assert_eq!(pasted, our_scene());
                }
            }
        }
    }

    #[test]
    fn another_process_reads_published_bytes_under_their_true_type() {
        let fake = FakeHelper {
            answers_any_target: true,
            ..FakeHelper::default()
        };
        copy_vector_via(Ok(&fake), &mut None, manifest(CopyProfile::UniversalMac)).unwrap();
        // No cache: this is a second instance pasting from the first one's `xclip`.
        let pasted = read_smart_paste_via(Ok(&fake), &mut None).unwrap();
        assert_eq!(pasted, ClipboardReadResult::Png(PNG.to_vec()));
    }

    #[test]
    fn newer_content_from_another_application_beats_the_cache() {
        let fake = FakeHelper::default();
        let mut cache = None;
        copy_vector_via(Ok(&fake), &mut cache, manifest(CopyProfile::UniversalMac)).unwrap();

        fake.replace(&[(MIME_PNG, b"\x89PNG\r\n\x1a\ntheirs")]);
        let pasted = read_smart_paste_via(Ok(&fake), &mut cache).unwrap();
        assert_eq!(
            pasted,
            ClipboardReadResult::Png(b"\x89PNG\r\n\x1a\ntheirs".to_vec())
        );
        fake.replace(&[("UTF8_STRING", b"CCO")]);
        let pasted = read_smart_paste_via(Ok(&fake), &mut cache).unwrap();
        assert_eq!(pasted, ClipboardReadResult::PlainText("CCO".to_owned()));
    }

    #[test]
    fn unreachable_or_emptied_clipboard_falls_back_to_the_cache() {
        let broken = FakeHelper {
            fails: true,
            ..FakeHelper::default()
        };
        let mut cache = None;
        assert!(read_smart_paste_via(Ok(&broken), &mut cache).is_err());
        let copied = copy_vector_via(Ok(&broken), &mut cache, manifest(CopyProfile::UniversalMac));
        assert!(copied.is_err(), "a failed system copy is still reported");
        let pasted = read_smart_paste_via(Ok(&broken), &mut cache).unwrap();
        assert_eq!(pasted, our_scene());

        let headless = || Err::<&FakeHelper, _>(FakeHelper::unavailable());
        assert_eq!(
            read_smart_paste_via(headless(), &mut cache).unwrap(),
            our_scene()
        );
        assert!(read_smart_paste_via(headless(), &mut None).is_err());

        let empty = FakeHelper::default();
        assert_eq!(
            read_smart_paste_via(Ok(&empty), &mut cache).unwrap(),
            our_scene()
        );
        assert_eq!(
            read_smart_paste_via(Ok(&empty), &mut None).unwrap(),
            ClipboardReadResult::Empty
        );
    }

    #[test]
    fn copying_text_retires_the_cached_vector() {
        let fake = FakeHelper::default();
        let mut cache = None;
        copy_vector_via(Ok(&fake), &mut cache, manifest(CopyProfile::UniversalMac)).unwrap();
        copy_text_via(Ok(&fake), &mut cache, "c1ccccc1").unwrap();
        assert!(cache.is_none());
        let pasted = read_smart_paste_via(Ok(&fake), &mut cache).unwrap();
        assert_eq!(
            pasted,
            ClipboardReadResult::PlainText("c1ccccc1".to_owned())
        );
    }

    #[test]
    fn published_cache_does_not_resurrect_after_overwrite_or_clear() {
        // 1. Overwritten by another app, which then exits (emptying TARGETS) -> Empty, not stale scene.
        let fake = FakeHelper::default();
        let mut cache = None;
        copy_vector_via(Ok(&fake), &mut cache, manifest(CopyProfile::UniversalMac)).unwrap();
        fake.replace(&[("UTF8_STRING", b"CCO")]);
        assert_eq!(
            read_smart_paste_via(Ok(&fake), &mut cache).unwrap(),
            ClipboardReadResult::PlainText("CCO".to_owned())
        );
        assert!(cache.is_none(), "overwrite must invalidate published cache");
        fake.replace(&[]);
        assert_eq!(
            read_smart_paste_via(Ok(&fake), &mut cache).unwrap(),
            ClipboardReadResult::Empty
        );

        // 2. Published copy cleared directly without an intermediate read -> Empty, not stale scene.
        copy_vector_via(Ok(&fake), &mut cache, manifest(CopyProfile::UniversalMac)).unwrap();
        fake.replace(&[]);
        assert_eq!(
            read_smart_paste_via(Ok(&fake), &mut cache).unwrap(),
            ClipboardReadResult::Empty
        );
        assert!(cache.is_none(), "emptied clipboard must retire published cache");
    }

    fn annotated_png() -> Vec<u8> {
        let mut itxt = Vec::new();
        itxt.extend_from_slice(crate::types::PNG_SCENE_ITXT_KEYWORD);
        itxt.extend_from_slice(b"\0\0\0\0\0payload");
        let mut out = Vec::new();
        out.extend_from_slice(crate::types::PNG_SIGNATURE);
        out.extend_from_slice(&(itxt.len() as u32).to_be_bytes());
        out.extend_from_slice(b"iTXt");
        out.extend_from_slice(&itxt);
        out.extend_from_slice(&[0u8; 4]);
        out.extend_from_slice(&0u32.to_be_bytes());
        out.extend_from_slice(b"IEND");
        out.extend_from_slice(&[0u8; 4]);
        out
    }

    #[test]
    fn external_representations_are_read_in_fidelity_order() {
        let bondsmith_png = annotated_png();
        let bondsmith_pdf: &[u8] = b"%PDF-1.4\nBioForHumanityChemScene:AAAA\n%%EOF\n";
        let bondsmith_svg: &[u8] =
            b"<svg xmlns=\"http://www.w3.org/2000/svg\"><metadata><bondsmith:scene>{}</bondsmith:scene></metadata></svg>";
        let all: [(&str, &[u8]); 5] = [
            ("text/plain", b"CCO"),
            (MIME_PNG, &bondsmith_png),
            (MIME_PDF, bondsmith_pdf),
            (MIME_SVG, bondsmith_svg),
            (MIME_SCENE, SCENE),
        ];
        let expected = [
            ClipboardReadResult::PlainText("CCO".to_owned()),
            ClipboardReadResult::Png(bondsmith_png.clone()),
            ClipboardReadResult::Pdf(bondsmith_pdf.to_vec()),
            ClipboardReadResult::Svg(bondsmith_svg.to_vec()),
            our_scene(),
        ];
        for (count, expected) in (1..=5).zip(expected) {
            let fake = FakeHelper::holding(&all[..count]);
            assert_eq!(
                read_smart_paste_via(Ok(&fake), &mut None).unwrap(),
                expected
            );
        }

        // Unannotated third-party graphics fall through to plain text (SMILES/MOL/CDXML),
        // and still return as fallback graphics when plain text is absent.
        let third_party = FakeHelper::holding(&[
            (MIME_SVG, SVG),
            (MIME_PDF, b"%PDF-1.4\n%%EOF\n"),
            (MIME_PNG, PNG),
            ("text/plain", b"CC(=O)Oc1ccccc1C(=O)O"),
        ]);
        assert_eq!(
            read_smart_paste_via(Ok(&third_party), &mut None).unwrap(),
            ClipboardReadResult::PlainText("CC(=O)Oc1ccccc1C(=O)O".to_owned())
        );

        let graphic_only = FakeHelper::holding(&[(MIME_PNG, PNG)]);
        assert_eq!(
            read_smart_paste_via(Ok(&graphic_only), &mut None).unwrap(),
            ClipboardReadResult::Png(PNG.to_vec())
        );
    }

    #[test]
    fn linux_cdx_and_cdxml_mimes_take_priority_over_graphics_and_text() {
        let mut cdx = Vec::new();
        cdx.extend_from_slice(CDX_MAGIC);
        cdx.extend_from_slice(&[4, 3, 2, 1]);
        cdx.extend_from_slice(&[0; 10]);
        cdx.extend_from_slice(&[0x00, 0x80, 0, 0, 0, 0]);
        cdx.extend_from_slice(&[0x00, 0x00]);
        let cdxml = b"<CDXML><page/></CDXML>";
        let mol = b"\n  BondSmith\n\n  1  0  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n";

        let fake = FakeHelper::holding(&[
            ("text/plain", b"CCO"),
            (MIME_PNG, PNG),
            (MIME_MOL, mol),
            (MIME_CDXML, cdxml),
            (MIME_CDX, &cdx),
        ]);
        let rich = read_smart_paste_content_via(Ok(&fake), &mut None).unwrap();
        assert_eq!(rich.priority, SmartPastePriority::Cdx);
        assert_eq!(rich.cdx_bytes.as_deref(), Some(cdx.as_slice()));
        assert_eq!(rich.source_format.as_deref(), Some(MIME_CDX));

        // Legacy API falls back cleanly to CDXML when CDX + CDXML coexist.
        assert_eq!(
            read_smart_paste_via(Ok(&fake), &mut None).unwrap(),
            ClipboardReadResult::PlainText("<CDXML><page/></CDXML>".to_owned())
        );

        // Malformed CDX is rejected cleanly and falls through to CDXML.
        let bad_cdx = FakeHelper::holding(&[
            (MIME_PNG, PNG),
            (MIME_CDXML, cdxml),
            (MIME_CDX, b"VjCD0100_SHORT"),
        ]);
        let rich_fallback = read_smart_paste_content_via(Ok(&bad_cdx), &mut None).unwrap();
        assert_eq!(rich_fallback.priority, SmartPastePriority::Cdxml);
        assert_eq!(rich_fallback.cdxml.as_deref(), Some("<CDXML><page/></CDXML>"));
    }
}

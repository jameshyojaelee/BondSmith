//! Linux Wayland/X11 clipboard backend.
//!
//! A vector copy is described by a four-MIME [`LinuxClipboardManifest`] (scene JSON, SVG, PDF,
//! PNG). The `wl-copy` / `xclip` helpers can own the selection for only one MIME type at a time,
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
    ClipboardError, ClipboardPayload, ClipboardReadResult, CopyProfile, MIME_PDF, MIME_PLAIN_TEXT,
    MIME_PNG, MIME_SCENE, MIME_SVG, pdf_has_bondsmith_metadata, png_has_bondsmith_metadata,
    svg_has_bondsmith_metadata,
};

/// Plain-text targets accepted when reading, in preference order.
const PLAIN_TEXT_TARGETS: [&str; 4] = [MIME_PLAIN_TEXT, "UTF8_STRING", "text/plain", "STRING"];

/// Every representation of one vector copy, in [`CopyProfile`] order.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LinuxClipboardManifest {
    payload: ClipboardPayload,
    profile: CopyProfile,
}

impl LinuxClipboardManifest {
    /// Validates `payload` and binds it to `profile`.
    pub fn new(payload: ClipboardPayload, profile: CopyProfile) -> Result<Self, ClipboardError> {
        payload.validate()?;
        Ok(Self { payload, profile })
    }

    /// All MIME types with their bytes, highest fidelity first.
    pub fn offers(&self) -> impl Iterator<Item = (&'static str, &[u8])> {
        self.profile
            .linux_mime_order()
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

fn read_smart_paste_via(
    helper: Result<impl ClipboardHelper, ClipboardError>,
    cache: &mut Option<CachedCopy>,
) -> Result<ClipboardReadResult, ClipboardError> {
    let cached_scene = |cache: &Option<CachedCopy>| {
        let copy = cache.as_ref()?;
        let scene = copy.manifest.payload.scene_json.clone();
        Some(ClipboardReadResult::SceneJson(scene))
    };

    // An unreachable or empty clipboard cannot hold anything newer than our own copy.
    let (helper, targets) = match helper.and_then(|h| h.targets().map(|t| (h, t))) {
        Ok(found) => found,
        Err(e) => return cached_scene(cache).ok_or(e),
    };
    if targets.is_empty() {
        // Only fall back to the local cache when the copy never reached the system clipboard
        // (headless / unavailable helper). If a published copy was cleared or its replacing app
        // exited, retire the cache so stale structures cannot resurrect as phantom pastes.
        if cache.as_ref().is_some_and(|c| !c.published) {
            return Ok(cached_scene(cache).unwrap_or(ClipboardReadResult::Empty));
        }
        *cache = None;
        return Ok(ClipboardReadResult::Empty);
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
            return Ok(ClipboardReadResult::SceneJson(
                copy.manifest.payload.scene_json.clone(),
            ));
        }
    }
    *cache = None;

    if let Some(bytes) = read(MIME_SCENE) {
        return Ok(ClipboardReadResult::SceneJson(bytes));
    }

    // Prefer BondSmith-annotated graphics ahead of plain text; keep unannotated third-party
    // graphics only as a fallback when no usable plain text (SMILES / MOL / CDXML) is offered.
    let mut fallback_graphic: Option<ClipboardReadResult> = None;
    if let Some(bytes) = read(MIME_SVG) {
        if svg_has_bondsmith_metadata(&bytes) {
            return Ok(ClipboardReadResult::Svg(bytes));
        }
        fallback_graphic.get_or_insert(ClipboardReadResult::Svg(bytes));
    }
    if let Some(bytes) = read(MIME_PDF) {
        if pdf_has_bondsmith_metadata(&bytes) {
            return Ok(ClipboardReadResult::Pdf(bytes));
        }
        fallback_graphic.get_or_insert(ClipboardReadResult::Pdf(bytes));
    }
    if let Some(bytes) = read(MIME_PNG) {
        if png_has_bondsmith_metadata(&bytes) {
            return Ok(ClipboardReadResult::Png(bytes));
        }
        fallback_graphic.get_or_insert(ClipboardReadResult::Png(bytes));
    }
    if let Some(bytes) = PLAIN_TEXT_TARGETS.into_iter().find_map(read) {
        let text = String::from_utf8_lossy(&bytes).into_owned();
        if !text.trim().is_empty() {
            return Ok(ClipboardReadResult::PlainText(text));
        }
    }
    Ok(fallback_graphic.unwrap_or(ClipboardReadResult::Empty))
}

/// Copies a multi-representation vector payload on Linux Wayland/X11 honoring `profile`.
///
/// Other applications receive the profile's [`LinuxClipboardManifest::external_offer`]; every
/// representation is cached for Smart Paste inside this process, even when an error is returned
/// because the system clipboard is unreachable. See the module docs for `wl-copy` text aliases.
pub fn copy_vector(payload: ClipboardPayload, profile: CopyProfile) -> Result<(), ClipboardError> {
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

#[cfg(test)]
mod tests {
    use std::cell::RefCell;

    use super::*;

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
}

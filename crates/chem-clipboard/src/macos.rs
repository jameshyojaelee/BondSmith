//! macOS native `NSPasteboard` clipboard engine using `objc2-app-kit` with lazy
//! `NSPasteboardItemDataProvider` delivery.

#![allow(unsafe_code)]

use std::cell::RefCell;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, OnceLock};

use objc2::rc::Retained;
use objc2::runtime::ProtocolObject;
use objc2::{AnyThread, DefinedClass, define_class, msg_send};
use objc2_app_kit::{NSPasteboard, NSPasteboardItem, NSPasteboardItemDataProvider};
use objc2_foundation::{NSArray, NSData, NSObject, NSObjectProtocol, NSString};

use crate::types::{
    ClipboardError, ClipboardPayload, ClipboardReadResult, CopyProfile, UTI_PDF, UTI_PLAIN_TEXT,
    UTI_PNG, UTI_SCENE, UTI_SVG,
};

/// Tracks how many times AppKit invoked `pasteboard:item:provideDataForType:` lazily.
#[derive(Clone, Debug)]
pub struct LazyProviderStats {
    deliveries: Arc<AtomicUsize>,
}

impl LazyProviderStats {
    /// Total number of lazy data-delivery callbacks triggered by pasteboard readers.
    #[must_use]
    pub fn delivery_count(&self) -> usize {
        self.deliveries.load(Ordering::SeqCst)
    }
}

struct ProviderIvars {
    payload: Arc<ClipboardPayload>,
    deliveries: Arc<AtomicUsize>,
}

define_class!(
    #[unsafe(super(NSObject))]
    #[name = "BondSmithPasteboardItemDataProvider"]
    #[ivars = ProviderIvars]
    struct BondSmithPasteboardProvider;

    unsafe impl NSObjectProtocol for BondSmithPasteboardProvider {}

    unsafe impl NSPasteboardItemDataProvider for BondSmithPasteboardProvider {
        #[unsafe(method(pasteboard:item:provideDataForType:))]
        fn provide_data_for_type(
            &self,
            _pasteboard: Option<&NSPasteboard>,
            item: &NSPasteboardItem,
            r#type: &NSString,
        ) {
            let uti = r#type.to_string();
            let ivars = self.ivars();
            if let Some(bytes) = ivars.payload.bytes_for_macos_uti(&uti) {
                ivars.deliveries.fetch_add(1, Ordering::SeqCst);
                let data = NSData::with_bytes(bytes);
                let _ = item.setData_forType(&data, r#type);
            }
        }
    }
);

impl BondSmithPasteboardProvider {
    fn new(payload: Arc<ClipboardPayload>, deliveries: Arc<AtomicUsize>) -> Retained<Self> {
        let this = Self::alloc().set_ivars(ProviderIvars {
            payload,
            deliveries,
        });
        // SAFETY: Standard `NSObject` designated initializer on freshly allocated subclass.
        unsafe { msg_send![super(this), init] }
    }
}

/// Retains the most recent general-pasteboard lazy provider until replaced so AppKit's
/// `NSPasteboardItemDataProvider` target stays valid across process lifetime.
struct ProviderHold {
    _provider: Retained<BondSmithPasteboardProvider>,
}

// SAFETY: `ProviderHold` only keeps the immutable Objective-C provider object alive;
// `BondSmithPasteboardProvider` stores only `Arc<ClipboardPayload>` + `Arc<AtomicUsize>`.
unsafe impl Send for ProviderHold {}

fn general_provider_slot() -> &'static Mutex<Option<ProviderHold>> {
    static SLOT: OnceLock<Mutex<Option<ProviderHold>>> = OnceLock::new();
    SLOT.get_or_init(|| Mutex::new(None))
}

/// Serializes AppKit `NSPasteboard` IPC calls across threads on macOS so parallel callers
/// never race inside Objective-C pasteboard server (`pboard`) operations.
fn appkit_pasteboard_lock() -> std::sync::MutexGuard<'static, ()> {
    static LOCK: OnceLock<Mutex<()>> = OnceLock::new();
    LOCK.get_or_init(|| Mutex::new(()))
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
}

/// Process-wide test lock serializing end-to-end macOS `NSPasteboard` test sequences.
/// Kept distinct from [`appkit_pasteboard_lock`] so acquiring it before calling
/// [`MacPasteboard`] methods or `copy_vector` / `read_smart_paste` can never deadlock.
#[cfg(test)]
pub(crate) fn pasteboard_test_lock() -> std::sync::MutexGuard<'static, ()> {
    static TEST_LOCK: OnceLock<Mutex<()>> = OnceLock::new();
    TEST_LOCK
        .get_or_init(|| Mutex::new(()))
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
}

fn write_vector_to_pasteboard(
    pb: &NSPasteboard,
    payload: ClipboardPayload,
    profile: CopyProfile,
) -> Result<(Retained<BondSmithPasteboardProvider>, LazyProviderStats), ClipboardError> {
    payload.validate()?;

    let deliveries = Arc::new(AtomicUsize::new(0));
    let provider = BondSmithPasteboardProvider::new(Arc::new(payload), Arc::clone(&deliveries));
    let proto: &ProtocolObject<dyn NSPasteboardItemDataProvider> =
        ProtocolObject::from_ref(&*provider);

    let uti_strings: Vec<Retained<NSString>> = profile
        .macos_uti_order()
        .iter()
        .map(|s| NSString::from_str(s))
        .collect();
    let uti_array = NSArray::from_retained_slice(&uti_strings);

    let item = NSPasteboardItem::new();
    let ok = item.setDataProvider_forTypes(proto, &uti_array);
    if !ok {
        return Err(ClipboardError::OsError(
            "NSPasteboardItem::setDataProvider:forTypes: returned NO".to_owned(),
        ));
    }

    pb.clearContents();
    let item_obj: Retained<ProtocolObject<dyn objc2_app_kit::NSPasteboardWriting>> =
        ProtocolObject::from_retained(item);
    let items = NSArray::from_retained_slice(&[item_obj]);
    if !pb.writeObjects(&items) {
        return Err(ClipboardError::OsError(
            "NSPasteboard::writeObjects: returned NO".to_owned(),
        ));
    }

    Ok((provider, LazyProviderStats { deliveries }))
}

fn write_smiles_to_pasteboard(pb: &NSPasteboard, smiles: &str) -> Result<(), ClipboardError> {
    if smiles.is_empty() {
        return Err(ClipboardError::InvalidPayload(
            "smiles string must not be empty".to_owned(),
        ));
    }

    let item = NSPasteboardItem::new();
    let plain_uti = NSString::from_str(UTI_PLAIN_TEXT);
    let text = NSString::from_str(smiles);
    if !item.setString_forType(&text, &plain_uti) {
        return Err(ClipboardError::OsError(
            "NSPasteboardItem::setString:forType: returned NO".to_owned(),
        ));
    }

    pb.clearContents();
    let item_obj: Retained<ProtocolObject<dyn objc2_app_kit::NSPasteboardWriting>> =
        ProtocolObject::from_retained(item);
    let items = NSArray::from_retained_slice(&[item_obj]);
    if !pb.writeObjects(&items) {
        return Err(ClipboardError::OsError(
            "NSPasteboard::writeObjects: returned NO".to_owned(),
        ));
    }
    Ok(())
}

fn nsarray_strings_to_vec(arr: &NSArray<NSString>) -> Vec<String> {
    let count = arr.count();
    let mut out = Vec::with_capacity(count);
    for idx in 0..count {
        out.push(arr.objectAtIndex(idx).to_string());
    }
    out
}

fn declared_types_on(pb: &NSPasteboard) -> Vec<String> {
    if let Some(items) = pb.pasteboardItems()
        && let Some(first) = items.firstObject()
    {
        return nsarray_strings_to_vec(&first.types());
    }
    pb.types()
        .map(|arr| nsarray_strings_to_vec(&arr))
        .unwrap_or_default()
}

fn read_type_on(pb: &NSPasteboard, uti: &str) -> Option<Vec<u8>> {
    let uti_ns = NSString::from_str(uti);
    let data = pb.dataForType(&uti_ns)?;
    Some(data.to_vec())
}

const PNG_SIGNATURE: &[u8; 8] = b"\x89PNG\r\n\x1a\n";
const PNG_SCENE_ITXT_KEYWORD: &[u8] = b"BioForHumanityChemScene";
const PDF_SCENE_MARKER: &[u8] = b"BioForHumanityChemScene:";
const SVG_SCENE_TAG_PREFIX: &[u8] = b"<bondsmith:scene";

fn svg_has_bondsmith_metadata(bytes: &[u8]) -> bool {
    let n = SVG_SCENE_TAG_PREFIX.len();
    bytes.windows(n).enumerate().any(|(i, w)| {
        w == SVG_SCENE_TAG_PREFIX
            && matches!(
                bytes.get(i + n).copied(),
                Some(b'>' | b'/' | b' ' | b'\t' | b'\r' | b'\n')
            )
    })
}

fn pdf_has_bondsmith_metadata(bytes: &[u8]) -> bool {
    bytes
        .windows(PDF_SCENE_MARKER.len())
        .any(|w| w == PDF_SCENE_MARKER)
}

fn png_has_bondsmith_metadata(bytes: &[u8]) -> bool {
    if bytes.len() < 8 || &bytes[..8] != PNG_SIGNATURE {
        return false;
    }
    let mut pos = 8usize;
    while pos + 12 <= bytes.len() {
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

fn read_smart_paste_on(pb: &NSPasteboard) -> Result<ClipboardReadResult, ClipboardError> {
    if let Some(bytes) = read_type_on(pb, UTI_SCENE)
        && !bytes.is_empty()
    {
        return Ok(ClipboardReadResult::SceneJson(bytes));
    }

    // Track the highest-priority unannotated graphic only as a fallback when no BondSmith
    // metadata and no usable plain text (SMILES / MOL / CDXML) exist on the pasteboard.
    let mut fallback_graphic: Option<ClipboardReadResult> = None;

    if let Some(bytes) = read_type_on(pb, UTI_SVG) {
        if svg_has_bondsmith_metadata(&bytes) {
            return Ok(ClipboardReadResult::Svg(bytes));
        }
        fallback_graphic.get_or_insert(ClipboardReadResult::Svg(bytes));
    }
    if let Some(bytes) = read_type_on(pb, UTI_PDF) {
        if pdf_has_bondsmith_metadata(&bytes) {
            return Ok(ClipboardReadResult::Pdf(bytes));
        }
        fallback_graphic.get_or_insert(ClipboardReadResult::Pdf(bytes));
    }
    if let Some(bytes) = read_type_on(pb, UTI_PNG) {
        if png_has_bondsmith_metadata(&bytes) {
            return Ok(ClipboardReadResult::Png(bytes));
        }
        fallback_graphic.get_or_insert(ClipboardReadResult::Png(bytes));
    }

    let plain_uti = NSString::from_str(UTI_PLAIN_TEXT);
    if let Some(text) = pb.stringForType(&plain_uti) {
        let s = text.to_string();
        if !s.trim().is_empty() {
            return Ok(ClipboardReadResult::PlainText(s));
        }
    }

    if let Some(graphic) = fallback_graphic {
        return Ok(graphic);
    }
    Ok(ClipboardReadResult::Empty)
}

/// Copies a multi-representation vector payload to the macOS general pasteboard (`⌘C` / `⇧⌥⌘C`).
pub fn copy_vector(payload: ClipboardPayload, profile: CopyProfile) -> Result<(), ClipboardError> {
    let _op_guard = appkit_pasteboard_lock();
    let pb = NSPasteboard::generalPasteboard();
    let (provider, _stats) = write_vector_to_pasteboard(&pb, payload, profile)?;
    if let Ok(mut guard) = general_provider_slot().lock() {
        *guard = Some(ProviderHold {
            _provider: provider,
        });
    }
    Ok(())
}

/// Copies plain-text SMILES (`⌥⌘C`) exclusively as `public.utf8-plain-text` to the general pasteboard.
pub fn copy_smiles_text(smiles: &str) -> Result<(), ClipboardError> {
    let _op_guard = appkit_pasteboard_lock();
    let pb = NSPasteboard::generalPasteboard();
    write_smiles_to_pasteboard(&pb, smiles)?;
    if let Ok(mut guard) = general_provider_slot().lock() {
        *guard = None;
    }
    Ok(())
}

/// Reads the highest-fidelity representation available on the macOS general pasteboard (`⌘V`).
pub fn read_smart_paste() -> Result<ClipboardReadResult, ClipboardError> {
    let _op_guard = appkit_pasteboard_lock();
    let pb = NSPasteboard::generalPasteboard();
    read_smart_paste_on(&pb)
}

/// Isolated unique-name `NSPasteboard` handle for verifying real AppKit pasteboard UTI ordering,
/// lazy `NSPasteboardItemDataProvider` delivery, and read-back without touching the system clipboard.
pub struct MacPasteboard {
    pb: Retained<NSPasteboard>,
    provider: RefCell<Option<Retained<BondSmithPasteboardProvider>>>,
}

impl std::fmt::Debug for MacPasteboard {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("MacPasteboard")
            .field("name", &self.pb.name().to_string())
            .finish()
    }
}

impl MacPasteboard {
    /// Allocates a fresh isolated pasteboard via `NSPasteboard::pasteboardWithUniqueName()`.
    #[must_use]
    pub fn new_unique() -> Self {
        let _op_guard = appkit_pasteboard_lock();
        Self {
            pb: NSPasteboard::pasteboardWithUniqueName(),
            provider: RefCell::new(None),
        }
    }

    /// Writes a multi-representation vector payload using a lazy `NSPasteboardItemDataProvider`.
    pub fn write_vector(
        &self,
        payload: ClipboardPayload,
        profile: CopyProfile,
    ) -> Result<LazyProviderStats, ClipboardError> {
        let _op_guard = appkit_pasteboard_lock();
        let (provider, stats) = write_vector_to_pasteboard(&self.pb, payload, profile)?;
        *self.provider.borrow_mut() = Some(provider);
        Ok(stats)
    }

    /// Writes plain-text SMILES exclusively as `public.utf8-plain-text`.
    pub fn write_smiles_text(&self, smiles: &str) -> Result<(), ClipboardError> {
        let _op_guard = appkit_pasteboard_lock();
        write_smiles_to_pasteboard(&self.pb, smiles)?;
        *self.provider.borrow_mut() = None;
        Ok(())
    }

    /// Returns the exact ordered UTI list declared on this pasteboard by AppKit.
    #[must_use]
    pub fn declared_types(&self) -> Vec<String> {
        let _op_guard = appkit_pasteboard_lock();
        declared_types_on(&self.pb)
    }

    /// Requests raw bytes for a specific UTI (triggering lazy delivery if deferred).
    #[must_use]
    pub fn read_type(&self, uti: &str) -> Option<Vec<u8>> {
        let _op_guard = appkit_pasteboard_lock();
        read_type_on(&self.pb, uti)
    }

    /// Performs Smart Paste priority read-back on this isolated pasteboard.
    pub fn read_smart_paste(&self) -> Result<ClipboardReadResult, ClipboardError> {
        let _op_guard = appkit_pasteboard_lock();
        read_smart_paste_on(&self.pb)
    }
}

impl Drop for MacPasteboard {
    fn drop(&mut self) {
        let _op_guard = appkit_pasteboard_lock();
        self.pb.clearContents();
        // SAFETY: `releaseGlobally` is the standard AppKit teardown for `pasteboardWithUniqueName`.
        unsafe {
            let _: () = msg_send![&*self.pb, releaseGlobally];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn write_multi_types(pb: &MacPasteboard, entries: &[(&str, &[u8])], plain_text: Option<&str>) {
        let item = NSPasteboardItem::new();
        for &(uti, bytes) in entries {
            let ns_uti = NSString::from_str(uti);
            let ns_data = NSData::with_bytes(bytes);
            assert!(item.setData_forType(&ns_data, &ns_uti));
        }
        if let Some(text) = plain_text {
            let ns_uti = NSString::from_str(UTI_PLAIN_TEXT);
            let ns_str = NSString::from_str(text);
            assert!(item.setString_forType(&ns_str, &ns_uti));
        }
        pb.pb.clearContents();
        let item_obj: Retained<ProtocolObject<dyn objc2_app_kit::NSPasteboardWriting>> =
            ProtocolObject::from_retained(item);
        let items = NSArray::from_retained_slice(&[item_obj]);
        assert!(pb.pb.writeObjects(&items));
    }

    fn make_png_with_chunk(ctype: &[u8; 4], data: &[u8]) -> Vec<u8> {
        let mut out = Vec::new();
        out.extend_from_slice(PNG_SIGNATURE);
        out.extend_from_slice(&(data.len() as u32).to_be_bytes());
        out.extend_from_slice(ctype);
        out.extend_from_slice(data);
        out.extend_from_slice(&[0u8; 4]); // placeholder CRC
        out.extend_from_slice(&0u32.to_be_bytes());
        out.extend_from_slice(b"IEND");
        out.extend_from_slice(&[0u8; 4]);
        out
    }

    #[test]
    fn smart_paste_falls_through_unannotated_graphics_to_plain_text_and_prefers_annotated_graphics() {
        let _test_guard = pasteboard_test_lock();
        let pb = MacPasteboard::new_unique();
        let plain_png = make_png_with_chunk(b"IHDR", &[0u8; 13]);
        let plain_svg = b"<svg xmlns=\"http://www.w3.org/2000/svg\"><rect width=\"10\" height=\"10\"/></svg>";
        let plain_pdf = b"%PDF-1.4\n% plain third-party pdf\n%%EOF\n";

        // 1. Plain PNG + SMILES text -> falls through to PlainText.
        write_multi_types(&pb, &[(UTI_PNG, &plain_png)], Some("CC(=O)Oc1ccccc1C(=O)O"));
        assert_eq!(
            pb.read_smart_paste().expect("fallthrough png->text"),
            ClipboardReadResult::PlainText("CC(=O)Oc1ccccc1C(=O)O".to_owned())
        );

        // 2. Plain SVG + Plain PDF + Plain PNG + CDXML text -> falls through to PlainText.
        let cdxml = "<CDXML><page/></CDXML>";
        write_multi_types(
            &pb,
            &[(UTI_SVG, plain_svg), (UTI_PDF, plain_pdf), (UTI_PNG, &plain_png)],
            Some(cdxml),
        );
        assert_eq!(
            pb.read_smart_paste().expect("fallthrough svg/pdf/png->text"),
            ClipboardReadResult::PlainText(cdxml.to_owned())
        );

        // 3. Plain SVG + BondSmith-annotated PNG + PlainText -> skips plain SVG, returns annotated PNG.
        let mut itxt = Vec::new();
        itxt.extend_from_slice(PNG_SCENE_ITXT_KEYWORD);
        itxt.extend_from_slice(b"\0\0\0\0\0payload");
        let annotated_png = make_png_with_chunk(b"iTXt", &itxt);
        write_multi_types(
            &pb,
            &[(UTI_SVG, plain_svg), (UTI_PNG, &annotated_png)],
            Some("c1ccccc1"),
        );
        assert_eq!(
            pb.read_smart_paste().expect("prefer annotated png over plain svg/text"),
            ClipboardReadResult::Png(annotated_png)
        );

        // 4. BondSmith-annotated SVG (single-quoted) + PlainText -> returns Svg.
        let annotated_svg =
            b"<svg><metadata><bondsmith:scene xmlns:bondsmith='https://bioforhumanity.org/bondsmith/scene/1'>{}</bondsmith:scene></metadata></svg>";
        write_multi_types(&pb, &[(UTI_SVG, annotated_svg)], Some("c1ccccc1"));
        assert_eq!(
            pb.read_smart_paste().expect("prefer annotated svg"),
            ClipboardReadResult::Svg(annotated_svg.to_vec())
        );

        // 5. BondSmith-annotated PDF + PlainText -> returns Pdf.
        let annotated_pdf = b"%PDF-1.4\nBioForHumanityChemScene:AAAA\n%%EOF\n";
        write_multi_types(&pb, &[(UTI_PDF, annotated_pdf)], Some("c1ccccc1"));
        assert_eq!(
            pb.read_smart_paste().expect("prefer annotated pdf"),
            ClipboardReadResult::Pdf(annotated_pdf.to_vec())
        );

        // 6. Unannotated PNG with NO plain text -> returns fallback Png cleanly.
        write_multi_types(&pb, &[(UTI_PNG, &plain_png)], None);
        assert_eq!(
            pb.read_smart_paste().expect("fallback png when no text"),
            ClipboardReadResult::Png(plain_png)
        );
    }

    #[test]
    fn macos_parallel_unique_pasteboards_never_flake() {
        let _test_guard = pasteboard_test_lock();
        let handles: Vec<_> = (0..4)
            .map(|i| {
                std::thread::spawn(move || {
                    let pb = MacPasteboard::new_unique();
                    let smiles = format!("C{}O", "C".repeat(i));
                    pb.write_smiles_text(&smiles).expect("write smiles");
                    assert_eq!(
                        pb.read_smart_paste().expect("read smiles"),
                        ClipboardReadResult::PlainText(smiles)
                    );
                })
            })
            .collect();
        for h in handles {
            h.join().expect("parallel MacPasteboard thread must not panic");
        }
    }
}

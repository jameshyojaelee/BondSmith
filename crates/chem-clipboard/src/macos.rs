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
    ClipboardError, ClipboardPlatform, ClipboardReadResult, ClipboardWritePayload, CopyProfile,
    SmartPasteContent, UTI_PLAIN_TEXT, legacy_read_result_with_cdx_fallback,
    resolve_smart_paste_with,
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
    payload: Arc<ClipboardWritePayload>,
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
    fn new(payload: Arc<ClipboardWritePayload>, deliveries: Arc<AtomicUsize>) -> Retained<Self> {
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
// `BondSmithPasteboardProvider` stores only `Arc<ClipboardWritePayload>` + `Arc<AtomicUsize>`.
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

/// Returns `true` when `uti` conforms to Apple's Uniform Type Identifier (UTI) syntax accepted by
/// `NSPasteboardItem` on macOS 15+ (ASCII `[A-Za-z0-9.-]`, containing at least one `.`, no spaces).
/// Legacy pre-UTI pasteboard flavor names (such as `UTI_CDX_LEGACY`) must be attached via
/// `NSPasteboard::addTypes:owner:` + `setData:forType:` rather than `NSPasteboardItem`.
fn is_valid_macos_uti(uti: &str) -> bool {
    !uti.is_empty()
        && uti.contains('.')
        && uti
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b == b'.' || b == b'-')
}

fn attach_legacy_pboard_data(pb: &NSPasteboard, legacy_type: &str, bytes: &[u8]) -> bool {
    let ns_type = NSString::from_str(legacy_type);
    let types = NSArray::from_retained_slice(std::slice::from_ref(&ns_type));
    // SAFETY: Passing `None` as `owner` registers no callback target, and `setData:forType:`
    // immediately supplies eager bytes owned by the pasteboard server.
    let _ = unsafe { pb.addTypes_owner(&types, None) };
    let ns_data = NSData::with_bytes(bytes);
    pb.setData_forType(Some(&ns_data), &ns_type)
}

fn write_vector_to_pasteboard(
    pb: &NSPasteboard,
    payload: ClipboardWritePayload,
    profile: CopyProfile,
) -> Result<(Retained<BondSmithPasteboardProvider>, LazyProviderStats), ClipboardError> {
    payload.validate()?;

    let ordered_types = payload.macos_uti_order(profile);
    let mut uti_strings: Vec<Retained<NSString>> = Vec::with_capacity(ordered_types.len());
    let mut legacy_types: Vec<&'static str> = Vec::new();
    for ty in ordered_types {
        if is_valid_macos_uti(ty) {
            uti_strings.push(NSString::from_str(ty));
        } else {
            legacy_types.push(ty);
        }
    }

    let payload_arc = Arc::new(payload);
    let deliveries = Arc::new(AtomicUsize::new(0));
    let provider = BondSmithPasteboardProvider::new(Arc::clone(&payload_arc), Arc::clone(&deliveries));
    let proto: &ProtocolObject<dyn NSPasteboardItemDataProvider> =
        ProtocolObject::from_ref(&*provider);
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

    // Attach legacy non-UTI macOS pasteboard flavors (e.g. `UTI_CDX_LEGACY`) directly on
    // `NSPasteboard` after `writeObjects:` so macOS 15+ AppKit never rejects the modern
    // `NSPasteboardItem` while legacy chemistry apps still receive full binary bytes.
    for legacy in legacy_types {
        if let Some(bytes) = payload_arc.bytes_for_macos_uti(legacy) {
            let _ = attach_legacy_pboard_data(pb, legacy, bytes);
        }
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

fn fetch_uti_on(pb: &NSPasteboard, uti: &str) -> Option<Vec<u8>> {
    if uti == UTI_PLAIN_TEXT {
        let plain_uti = NSString::from_str(uti);
        if let Some(text) = pb.stringForType(&plain_uti) {
            return Some(text.to_string().into_bytes());
        }
    }
    read_type_on(pb, uti)
}

fn read_smart_paste_content_on(pb: &NSPasteboard) -> Result<SmartPasteContent, ClipboardError> {
    Ok(resolve_smart_paste_with(ClipboardPlatform::MacOs, |uti| {
        fetch_uti_on(pb, uti)
    }))
}

fn read_smart_paste_on(pb: &NSPasteboard) -> Result<ClipboardReadResult, ClipboardError> {
    let content = read_smart_paste_content_on(pb)?;
    Ok(legacy_read_result_with_cdx_fallback(
        ClipboardPlatform::MacOs,
        content,
        |uti| fetch_uti_on(pb, uti),
    ))
}

/// Copies a multi-representation vector payload to the macOS general pasteboard (`⌘C` / `⇧⌥⌘C`).
pub fn copy_vector(
    payload: impl Into<ClipboardWritePayload>,
    profile: CopyProfile,
) -> Result<(), ClipboardError> {
    let _op_guard = appkit_pasteboard_lock();
    let pb = NSPasteboard::generalPasteboard();
    let (provider, _stats) = write_vector_to_pasteboard(&pb, payload.into(), profile)?;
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

/// Reads the highest-fidelity chemical or graphic representation from the macOS general
/// pasteboard (`⌘V`), including native binary `CDX` (`UTI_CDX`, `UTI_CDX_LEGACY`) and `CDXML`
/// (`UTI_CDXML`, `UTI_CDXML_TEXT`).
pub fn read_smart_paste_content() -> Result<SmartPasteContent, ClipboardError> {
    let _op_guard = appkit_pasteboard_lock();
    let pb = NSPasteboard::generalPasteboard();
    read_smart_paste_content_on(&pb)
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
        payload: impl Into<ClipboardWritePayload>,
        profile: CopyProfile,
    ) -> Result<LazyProviderStats, ClipboardError> {
        let _op_guard = appkit_pasteboard_lock();
        let (provider, stats) = write_vector_to_pasteboard(&self.pb, payload.into(), profile)?;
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

    /// Performs rich Smart Paste priority read-back (including native binary `CDX` and `CDXML`)
    /// on this isolated pasteboard.
    pub fn read_smart_paste_content(&self) -> Result<SmartPasteContent, ClipboardError> {
        let _op_guard = appkit_pasteboard_lock();
        read_smart_paste_content_on(&self.pb)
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
    use crate::types::{
        CDX_MAGIC, PNG_SCENE_ITXT_KEYWORD, PNG_SIGNATURE, SmartPastePriority, UTI_CDX,
        UTI_CDX_LEGACY, UTI_CDXML, UTI_CDXML_TEXT, UTI_PDF, UTI_PNG, UTI_SVG,
    };

    fn write_multi_types(pb: &MacPasteboard, entries: &[(&str, &[u8])], plain_text: Option<&str>) {
        let _op_guard = appkit_pasteboard_lock();
        let item = NSPasteboardItem::new();
        let mut has_item_data = false;
        let mut legacy_entries: Vec<(&str, &[u8])> = Vec::new();
        for &(uti, bytes) in entries {
            if is_valid_macos_uti(uti) {
                let ns_uti = NSString::from_str(uti);
                let ns_data = NSData::with_bytes(bytes);
                assert!(
                    item.setData_forType(&ns_data, &ns_uti),
                    "NSPasteboardItem::setData:forType: failed for UTI `{uti}`"
                );
                has_item_data = true;
            } else {
                legacy_entries.push((uti, bytes));
            }
        }
        if let Some(text) = plain_text {
            let ns_uti = NSString::from_str(UTI_PLAIN_TEXT);
            let ns_str = NSString::from_str(text);
            assert!(item.setString_forType(&ns_str, &ns_uti));
            has_item_data = true;
        }
        pb.pb.clearContents();
        if has_item_data {
            let item_obj: Retained<ProtocolObject<dyn objc2_app_kit::NSPasteboardWriting>> =
                ProtocolObject::from_retained(item);
            let items = NSArray::from_retained_slice(&[item_obj]);
            assert!(pb.pb.writeObjects(&items));
        }
        for (legacy_type, bytes) in legacy_entries {
            assert!(
                attach_legacy_pboard_data(&pb.pb, legacy_type, bytes),
                "NSPasteboard legacy setData:forType: failed for `{legacy_type}`"
            );
        }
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
            ClipboardReadResult::Png(plain_png.clone())
        );

        // 7. Binary CDX + CDXML + unannotated PNG -> SmartPasteContent picks CDX first,
        //    while legacy read_smart_paste falls back cleanly to live CDXML ahead of raster PNG.
        let mut cdx = Vec::new();
        cdx.extend_from_slice(CDX_MAGIC);
        cdx.extend_from_slice(&[4, 3, 2, 1]);
        cdx.extend_from_slice(&[0; 10]);
        cdx.extend_from_slice(&[0x00, 0x80, 0, 0, 0, 0]);
        cdx.extend_from_slice(&[0x00, 0x00]);
        write_multi_types(
            &pb,
            &[
                (UTI_PNG, &plain_png),
                (UTI_CDXML_TEXT, cdxml.as_bytes()),
                (UTI_CDX, &cdx),
            ],
            None,
        );
        let rich = pb.read_smart_paste_content().expect("read CDX content");
        assert_eq!(rich.priority, SmartPastePriority::Cdx);
        assert_eq!(rich.cdx_bytes.as_deref(), Some(cdx.as_slice()));
        assert_eq!(rich.source_format.as_deref(), Some(UTI_CDX));
        assert_eq!(
            pb.read_smart_paste().expect("legacy cdxml fallback"),
            ClipboardReadResult::PlainText(cdxml.to_owned())
        );

        // 8. Legacy `UTI_CDX_LEGACY` + `UTI_CDXML` UTIs.
        write_multi_types(
            &pb,
            &[(UTI_CDX_LEGACY, b"VjCD0100_BAD"), (UTI_CDXML, cdxml.as_bytes())],
            None,
        );
        let rich_fallback = pb
            .read_smart_paste_content()
            .expect("malformed CDX falls through to CDXML");
        assert_eq!(rich_fallback.priority, SmartPastePriority::Cdxml);
        assert_eq!(rich_fallback.cdxml.as_deref(), Some(cdxml));
    }

    #[test]
    fn macos_unique_nspasteboard_with_cdx_and_cdxml_delivers_valid_and_legacy_types() {
        let _test_guard = pasteboard_test_lock();
        let pb = MacPasteboard::new_unique();
        let mut cdx = Vec::new();
        cdx.extend_from_slice(CDX_MAGIC);
        cdx.extend_from_slice(&[4, 3, 2, 1]);
        cdx.extend_from_slice(&[0; 10]);
        cdx.extend_from_slice(&[0x00, 0x80, 0, 0, 0, 0]);
        cdx.extend_from_slice(&[0x00, 0x00]);
        let cdxml = "<CDXML><page/></CDXML>".to_owned();

        let payload = crate::ClipboardPayload {
            scene_json: br#"{"schema_version":1}"#.to_vec(),
            pdf_1_4: b"%PDF-1.4\n%%EOF\n".to_vec(),
            svg: b"<svg xmlns=\"http://www.w3.org/2000/svg\"></svg>".to_vec(),
            png_600dpi: make_png_with_chunk(b"IHDR", &[0u8; 13]),
            emf_plus_dual: None,
        }
        .with_cdx(cdx.clone())
        .with_cdxml(cdxml.clone());

        let stats = pb
            .write_vector(payload, CopyProfile::UniversalMac)
            .expect("write_vector with CDX+CDXML must succeed on macOS 15+");
        assert_eq!(stats.delivery_count(), 0, "lazy provider must stay deferred");
        assert_eq!(pb.read_type(UTI_CDX_LEGACY).as_deref(), Some(cdx.as_slice()));
        assert_eq!(pb.read_type(UTI_CDX).as_deref(), Some(cdx.as_slice()));
        assert_eq!(pb.read_type(UTI_CDXML).as_deref(), Some(cdxml.as_bytes()));
        assert_eq!(
            pb.read_type(UTI_CDXML_TEXT).as_deref(),
            Some(cdxml.as_bytes())
        );
        assert_eq!(stats.delivery_count(), 3);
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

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

fn read_smart_paste_on(pb: &NSPasteboard) -> Result<ClipboardReadResult, ClipboardError> {
    if let Some(bytes) = read_type_on(pb, UTI_SCENE) {
        return Ok(ClipboardReadResult::SceneJson(bytes));
    }
    if let Some(bytes) = read_type_on(pb, UTI_SVG) {
        return Ok(ClipboardReadResult::Svg(bytes));
    }
    if let Some(bytes) = read_type_on(pb, UTI_PDF) {
        return Ok(ClipboardReadResult::Pdf(bytes));
    }
    if let Some(bytes) = read_type_on(pb, UTI_PNG) {
        return Ok(ClipboardReadResult::Png(bytes));
    }
    let plain_uti = NSString::from_str(UTI_PLAIN_TEXT);
    if let Some(text) = pb.stringForType(&plain_uti) {
        return Ok(ClipboardReadResult::PlainText(text.to_string()));
    }
    Ok(ClipboardReadResult::Empty)
}

/// Copies a multi-representation vector payload to the macOS general pasteboard (`⌘C` / `⇧⌥⌘C`).
pub fn copy_vector(payload: ClipboardPayload, profile: CopyProfile) -> Result<(), ClipboardError> {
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
    let pb = NSPasteboard::generalPasteboard();
    write_smiles_to_pasteboard(&pb, smiles)?;
    if let Ok(mut guard) = general_provider_slot().lock() {
        *guard = None;
    }
    Ok(())
}

/// Reads the highest-fidelity representation available on the macOS general pasteboard (`⌘V`).
pub fn read_smart_paste() -> Result<ClipboardReadResult, ClipboardError> {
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
        let (provider, stats) = write_vector_to_pasteboard(&self.pb, payload, profile)?;
        *self.provider.borrow_mut() = Some(provider);
        Ok(stats)
    }

    /// Writes plain-text SMILES exclusively as `public.utf8-plain-text`.
    pub fn write_smiles_text(&self, smiles: &str) -> Result<(), ClipboardError> {
        write_smiles_to_pasteboard(&self.pb, smiles)?;
        *self.provider.borrow_mut() = None;
        Ok(())
    }

    /// Returns the exact ordered UTI list declared on this pasteboard by AppKit.
    #[must_use]
    pub fn declared_types(&self) -> Vec<String> {
        declared_types_on(&self.pb)
    }

    /// Requests raw bytes for a specific UTI (triggering lazy delivery if deferred).
    #[must_use]
    pub fn read_type(&self, uti: &str) -> Option<Vec<u8>> {
        read_type_on(&self.pb, uti)
    }

    /// Performs Smart Paste priority read-back on this isolated pasteboard.
    pub fn read_smart_paste(&self) -> Result<ClipboardReadResult, ClipboardError> {
        read_smart_paste_on(&self.pb)
    }
}

impl Drop for MacPasteboard {
    fn drop(&mut self) {
        self.pb.clearContents();
        // SAFETY: `releaseGlobally` is the standard AppKit teardown for `pasteboardWithUniqueName`.
        unsafe {
            let _: () = msg_send![&*self.pb, releaseGlobally];
        }
    }
}

//! Windows native Win32 clipboard engine with delayed rendering (`WM_RENDERFORMAT` /
//! `WM_RENDERALLFORMATS` on a hidden `HWND_MESSAGE` owner window): native scene JSON, passive
//! binary `CDX` (`WIN_FORMAT_CDX`), passive `CDXML` (`WIN_FORMAT_CDXML`, `WIN_FORMAT_CDXML_ALT`),
//! `CF_ENHMETAFILE`, SVG, PNG, and `CF_DIB`, offered in [`CopyProfile`] order.
//!
//! Strictly uses passive Win32 clipboard formats via `RegisterClipboardFormatW`; never creates or
//! registers Windows COM/OLE2 `IOleObject` formats.

#![allow(unsafe_code)]

use std::ptr;
use std::sync::{Arc, Mutex, OnceLock};
use std::thread;

use windows_sys::Win32::Foundation::{GlobalFree, HANDLE, HGLOBAL, HWND, LPARAM, LRESULT, WPARAM};
use windows_sys::Win32::Graphics::Gdi::{
    DeleteEnhMetaFile, GetEnhMetaFileBits, HENHMETAFILE, SetEnhMetaFileBits,
};
use windows_sys::Win32::System::DataExchange::{
    CloseClipboard, EmptyClipboard, GetClipboardData, GetClipboardOwner,
    GetClipboardSequenceNumber, OpenClipboard, RegisterClipboardFormatW, SetClipboardData,
};
use windows_sys::Win32::System::LibraryLoader::GetModuleHandleW;
use windows_sys::Win32::System::Memory::{
    GMEM_MOVEABLE, GMEM_ZEROINIT, GlobalAlloc, GlobalLock, GlobalSize, GlobalUnlock,
};
use windows_sys::Win32::UI::WindowsAndMessaging::{
    CreateWindowExW, DefWindowProcW, DispatchMessageW, GetMessageW, HWND_MESSAGE, MSG,
    PostQuitMessage, RegisterClassW, SendMessageW, TranslateMessage, WM_DESTROY,
    WM_DESTROYCLIPBOARD, WM_RENDERALLFORMATS, WM_RENDERFORMAT, WNDCLASSW,
};

use crate::emf::{
    WindowsVectorFormat, encode_dib_from_png, ensure_scene_comment, png_supports_dib,
    windows_vector_format_order,
};
use crate::types::{
    ClipboardError, ClipboardPlatform, ClipboardReadResult, ClipboardWritePayload, CopyProfile,
    MIME_MOL, MIME_SDF, SmartPasteContent, WIN_FORMAT_CDX, WIN_FORMAT_CDXML,
    WIN_FORMAT_CDXML_ALT, WIN_FORMAT_EMF_LABEL, WIN_FORMAT_MOL, WIN_FORMAT_PNG,
    WIN_FORMAT_SCENE, WIN_FORMAT_SVG, clear_win32_delayed_state_if_stale,
    legacy_read_result_with_cdx_fallback, resolve_smart_paste_with,
};

const CF_DIB: u32 = 8;
const CF_UNICODETEXT: u32 = 13;
const CF_ENHMETAFILE: u32 = 14;

/// Session-wide identifiers of the registered (non-predefined) passive clipboard formats.
#[derive(Clone, Copy, Debug)]
struct RegisteredFormats {
    scene: u32,
    cdx: u32,
    cdxml: u32,
    cdxml_alt: u32,
    mol: u32,
    mol_mime: u32,
    sdf_mime: u32,
    svg: u32,
    png: u32,
}

impl RegisteredFormats {
    fn register() -> Result<Self, ClipboardError> {
        Ok(Self {
            scene: register_format(WIN_FORMAT_SCENE)?,
            cdx: register_format(WIN_FORMAT_CDX)?,
            cdxml: register_format(WIN_FORMAT_CDXML)?,
            cdxml_alt: register_format(WIN_FORMAT_CDXML_ALT)?,
            mol: register_format(WIN_FORMAT_MOL)?,
            mol_mime: register_format(MIME_MOL)?,
            sdf_mime: register_format(MIME_SDF)?,
            svg: register_format(WIN_FORMAT_SVG)?,
            png: register_format(WIN_FORMAT_PNG)?,
        })
    }

    fn id(self, format: WindowsVectorFormat) -> u32 {
        match format {
            WindowsVectorFormat::Scene => self.scene,
            WindowsVectorFormat::Cdx => self.cdx,
            WindowsVectorFormat::Cdxml => self.cdxml,
            WindowsVectorFormat::CdxmlAlt => self.cdxml_alt,
            WindowsVectorFormat::EnhMetafile => CF_ENHMETAFILE,
            WindowsVectorFormat::Svg => self.svg,
            WindowsVectorFormat::Png => self.png,
            WindowsVectorFormat::Dib => CF_DIB,
        }
    }
}

/// The vector copy currently promised to the clipboard.
struct DelayedState {
    payload: Arc<ClipboardWritePayload>,
    formats: RegisteredFormats,
    offered: Vec<WindowsVectorFormat>,
    /// Snapshot of `GetClipboardSequenceNumber()` captured right after `SetClipboardData` so
    /// asynchronous cross-thread `WM_DESTROYCLIPBOARD` callbacks from our own `EmptyClipboard()`
    /// cannot wipe out a freshly installed promise.
    sequence_number: u32,
}

fn delayed_state() -> &'static Mutex<Option<DelayedState>> {
    static STATE: Mutex<Option<DelayedState>> = Mutex::new(None);
    &STATE
}

/// Outer lock serializing all top-level Win32 clipboard operations across threads so two threads
/// sharing our singleton owner `HWND` can never interleave `OpenClipboard` / `EmptyClipboard` /
/// `CloseClipboard`. Must NEVER be acquired inside `clipboard_wnd_proc` (which handles synchronous
/// `WM_RENDERFORMAT` / `WM_DESTROYCLIPBOARD` callbacks while an outer caller holds this lock).
fn clipboard_op_lock() -> std::sync::MutexGuard<'static, ()> {
    static LOCK: OnceLock<Mutex<()>> = OnceLock::new();
    LOCK.get_or_init(|| Mutex::new(()))
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
}

fn owner_hwnd_cell() -> &'static OnceLock<Result<isize, String>> {
    static OWNER: OnceLock<Result<isize, String>> = OnceLock::new();
    &OWNER
}

fn set_delayed_state(state: Option<DelayedState>) -> Result<(), ClipboardError> {
    *delayed_state()
        .lock()
        .map_err(|_| ClipboardError::OsError("clipboard state lock poisoned".to_owned()))? = state;
    Ok(())
}

/// Formats this payload can actually deliver, in profile order.
fn offered_formats(payload: &ClipboardWritePayload, profile: CopyProfile) -> Vec<WindowsVectorFormat> {
    windows_vector_format_order(profile)
        .into_iter()
        .filter(|format| match format {
            WindowsVectorFormat::Cdx => payload.cdx_bytes.is_some(),
            WindowsVectorFormat::Cdxml | WindowsVectorFormat::CdxmlAlt => payload.cdxml.is_some(),
            WindowsVectorFormat::EnhMetafile => payload.emf_plus_dual.is_some(),
            WindowsVectorFormat::Dib => png_supports_dib(&payload.png_600dpi),
            WindowsVectorFormat::Scene | WindowsVectorFormat::Svg | WindowsVectorFormat::Png => {
                true
            }
        })
        .collect()
}

fn wide_null(s: &str) -> Vec<u16> {
    s.encode_utf16().chain(std::iter::once(0)).collect()
}

fn register_format(name: &str) -> Result<u32, ClipboardError> {
    let w = wide_null(name);
    // SAFETY: `w` is a valid NUL-terminated UTF-16 string.
    let id = unsafe { RegisterClipboardFormatW(w.as_ptr()) };
    if id == 0 {
        return Err(ClipboardError::OsError(format!(
            "RegisterClipboardFormatW failed for `{name}`"
        )));
    }
    Ok(id)
}

/// Keeps the clipboard open for the current thread until dropped.
struct OpenedClipboard;

impl OpenedClipboard {
    fn open(owner: HWND) -> Result<Self, ClipboardError> {
        // SAFETY: `owner` is null or this process's live clipboard window.
        if unsafe { OpenClipboard(owner) } == 0 {
            return Err(ClipboardError::OsError("OpenClipboard failed".to_owned()));
        }
        Ok(Self)
    }

    /// Clears the clipboard and takes ownership for the window passed to [`Self::open`].
    fn empty(&self) -> Result<(), ClipboardError> {
        // SAFETY: The clipboard is open on this thread while `self` exists.
        if unsafe { EmptyClipboard() } == 0 {
            return Err(ClipboardError::OsError("EmptyClipboard failed".to_owned()));
        }
        Ok(())
    }
}

impl Drop for OpenedClipboard {
    fn drop(&mut self) {
        // SAFETY: Balances the successful `OpenClipboard` in `open`.
        unsafe {
            CloseClipboard();
        }
    }
}

/// Copies `bytes` into global memory and hands it to the clipboard, which owns it on success.
/// The caller must have the clipboard open or be handling `WM_RENDERFORMAT`.
fn set_global_data(format: u32, bytes: &[u8]) -> Result<(), ClipboardError> {
    let error = |what: &str| Err(ClipboardError::OsError(what.to_owned()));
    // SAFETY: The block is zero-initialized (`GMEM_ZEROINIT`) so any Win32 heap slack past
    // `bytes.len()` up to `GlobalSize` is zero rather than uninitialized memory; it is written
    // only while locked and freed exactly when ownership was not transferred to the clipboard.
    unsafe {
        let hmem: HGLOBAL = GlobalAlloc(GMEM_MOVEABLE | GMEM_ZEROINIT, bytes.len());
        if hmem.is_null() {
            return error("GlobalAlloc returned NULL");
        }
        let dst = GlobalLock(hmem).cast::<u8>();
        if dst.is_null() {
            GlobalFree(hmem);
            return error("GlobalLock returned NULL");
        }
        ptr::copy_nonoverlapping(bytes.as_ptr(), dst, bytes.len());
        GlobalUnlock(hmem);
        if SetClipboardData(format, hmem as HANDLE).is_null() {
            GlobalFree(hmem);
            return error("SetClipboardData failed");
        }
    }
    Ok(())
}

/// Hands an EMF byte stream to the clipboard as `CF_ENHMETAFILE`. Same caller contract as
/// [`set_global_data`].
fn set_metafile_data(emf: &[u8]) -> Result<(), ClipboardError> {
    let size = u32::try_from(emf.len())
        .map_err(|_| ClipboardError::InvalidPayload("EMF exceeds 4 GiB".to_owned()))?;
    // SAFETY: `SetEnhMetaFileBits` copies `size` bytes into a new metafile, which is deleted
    // exactly when ownership was not transferred to the clipboard.
    unsafe {
        let hemf = SetEnhMetaFileBits(size, emf.as_ptr());
        if hemf.is_null() {
            return Err(ClipboardError::OsError(
                "SetEnhMetaFileBits rejected the EMF".to_owned(),
            ));
        }
        if SetClipboardData(CF_ENHMETAFILE, hemf as HANDLE).is_null() {
            DeleteEnhMetaFile(hemf);
            return Err(ClipboardError::OsError(
                "SetClipboardData failed for CF_ENHMETAFILE".to_owned(),
            ));
        }
    }
    Ok(())
}

fn render_format(state: &DelayedState, format: WindowsVectorFormat) -> Result<(), ClipboardError> {
    let id = state.formats.id(format);
    let payload = &state.payload;
    match format {
        WindowsVectorFormat::Scene => set_global_data(id, &payload.scene_json),
        WindowsVectorFormat::Cdx => match &payload.cdx_bytes {
            Some(cdx) => set_global_data(id, cdx),
            None => Ok(()),
        },
        WindowsVectorFormat::Cdxml | WindowsVectorFormat::CdxmlAlt => match &payload.cdxml {
            Some(xml) => set_global_data(id, xml.as_bytes()),
            None => Ok(()),
        },
        WindowsVectorFormat::Svg => set_global_data(id, &payload.svg),
        WindowsVectorFormat::Png => set_global_data(id, &payload.png_600dpi),
        WindowsVectorFormat::Dib => set_global_data(id, &encode_dib_from_png(&payload.png_600dpi)?),
        WindowsVectorFormat::EnhMetafile => match &payload.emf_plus_dual {
            Some(emf) => set_metafile_data(&ensure_scene_comment(emf, &payload.scene_json)),
            None => Ok(()),
        },
    }
}

/// Renders the promised formats selected by `wanted`. Window messages have no error channel: a
/// format that fails to render simply stays empty for the requesting application.
fn render_promised(wanted: impl Fn(u32) -> bool) {
    if let Ok(mut guard) = delayed_state().lock()
        && let Some(state) = guard.as_mut()
    {
        let mut rendered_any = false;
        for &format in &state.offered {
            if wanted(state.formats.id(format)) && render_format(state, format).is_ok() {
                rendered_any = true;
            }
        }
        if rendered_any {
            // Keep the stored sequence number synchronized after materializing delayed formats.
            // SAFETY: Plain Win32 query without arguments.
            state.sequence_number = unsafe { GetClipboardSequenceNumber() };
        }
    }
}

unsafe extern "system" fn clipboard_wnd_proc(
    hwnd: HWND,
    msg: u32,
    wparam: WPARAM,
    lparam: LPARAM,
) -> LRESULT {
    match msg {
        // The requesting application already holds the clipboard open.
        WM_RENDERFORMAT => {
            render_promised(|id| id as WPARAM == wparam);
            0
        }
        // The owner window is going away (or shutting down cleanly): materialize everything
        // promised while we still own the clipboard, then release the cached payload.
        WM_RENDERALLFORMATS => {
            if let Ok(_open) = OpenedClipboard::open(hwnd) {
                // SAFETY: Plain query without arguments.
                if unsafe { GetClipboardOwner() } == hwnd {
                    render_promised(|_| true);
                }
                let _ = set_delayed_state(None);
            }
            0
        }
        // Another application (or a new `EmptyClipboard()` call) took clipboard ownership:
        // drop the retained delayed payload ONLY when `hwnd` no longer owns the clipboard or the
        // clipboard sequence number moved past the snapshot captured right after `SetClipboardData`.
        // This guards against a delayed cross-thread `WM_DESTROYCLIPBOARD` from our own
        // `EmptyClipboard()` arriving after `copy_vector` has already installed the new state.
        WM_DESTROYCLIPBOARD => {
            clear_win32_delayed_state_if_stale(
                delayed_state(),
                |s| s.sequence_number,
                hwnd as isize,
                || {
                    // SAFETY: Plain Win32 clipboard queries without arguments; never send messages.
                    unsafe { (GetClipboardOwner() as isize, GetClipboardSequenceNumber()) }
                },
            );
            0
        }
        WM_DESTROY => {
            // SAFETY: Ends this dedicated clipboard pump thread's message loop cleanly.
            unsafe {
                PostQuitMessage(0);
            }
            0
        }
        // SAFETY: Forwards the unmodified message arguments.
        _ => unsafe { DefWindowProcW(hwnd, msg, wparam, lparam) },
    }
}

fn ensure_owner_hwnd() -> Result<isize, ClipboardError> {
    let res = owner_hwnd_cell().get_or_init(|| {
        let (tx, rx) = std::sync::mpsc::channel::<Result<isize, String>>();
        thread::spawn(move || {
            let class_name = wide_null("BondSmithClipboardOwnerWindow");
            // SAFETY: Creates a dedicated hidden `HWND_MESSAGE` window on a background pump thread.
            unsafe {
                let hinstance = GetModuleHandleW(ptr::null());
                let wc = WNDCLASSW {
                    style: 0,
                    lpfnWndProc: Some(clipboard_wnd_proc),
                    cbClsExtra: 0,
                    cbWndExtra: 0,
                    hInstance: hinstance,
                    hIcon: ptr::null_mut(),
                    hCursor: ptr::null_mut(),
                    hbrBackground: ptr::null_mut(),
                    lpszMenuName: ptr::null(),
                    lpszClassName: class_name.as_ptr(),
                };
                RegisterClassW(&wc);
                let hwnd = CreateWindowExW(
                    0,
                    class_name.as_ptr(),
                    class_name.as_ptr(),
                    0,
                    0,
                    0,
                    0,
                    0,
                    HWND_MESSAGE,
                    ptr::null_mut(),
                    hinstance,
                    ptr::null(),
                );
                if hwnd.is_null() {
                    let _ = tx.send(Err("CreateWindowExW(HWND_MESSAGE) failed".to_owned()));
                    return;
                }
                let _ = tx.send(Ok(hwnd as isize));

                let mut msg: MSG = std::mem::zeroed();
                while GetMessageW(&mut msg, hwnd, 0, 0) > 0 {
                    TranslateMessage(&msg);
                    DispatchMessageW(&msg);
                }
            }
        });
        rx.recv()
            .unwrap_or_else(|e| Err(format!("clipboard owner thread failed: {e}")))
    });

    res.clone().map_err(ClipboardError::OsError)
}

/// Materializes any promised delayed-rendered formats onto the Windows clipboard synchronously
/// via `WM_RENDERALLFORMATS` so copied structures survive process exit. Safe to call when no
/// clipboard copy was made (no-op).
pub fn flush_delayed_formats() {
    let _op_guard = clipboard_op_lock();
    let Some(Ok(hwnd_raw)) = owner_hwnd_cell().get() else {
        return;
    };
    let has_pending = delayed_state()
        .lock()
        .ok()
        .is_some_and(|guard| guard.is_some());
    if !has_pending {
        return;
    }
    // SAFETY: `hwnd_raw` is this process's live `HWND_MESSAGE` owner window; `clipboard_wnd_proc`
    // handles `WM_RENDERALLFORMATS` without acquiring `clipboard_op_lock`.
    unsafe {
        SendMessageW(*hwnd_raw as HWND, WM_RENDERALLFORMATS, 0, 0);
    }
}

/// Copies a multi-representation vector payload using Win32 delayed rendering (`WM_RENDERFORMAT`),
/// offering passive formats in `profile` order. Strictly omits `CF_UNICODETEXT` and Windows
/// COM/OLE2 `IOleObject` formats on vector copy.
///
/// Binary `CDX` (`WIN_FORMAT_CDX`), `CDXML` (`WIN_FORMAT_CDXML` / `WIN_FORMAT_CDXML_ALT`),
/// `CF_ENHMETAFILE`, and `CF_DIB` are offered when the corresponding bytes are present/convertible.
pub fn copy_vector(
    payload: impl Into<ClipboardWritePayload>,
    profile: CopyProfile,
) -> Result<(), ClipboardError> {
    let payload = payload.into();
    payload.validate()?;

    let _op_guard = clipboard_op_lock();
    let formats = RegisteredFormats::register()?;
    let offered = offered_formats(&payload, profile);
    let ids: Vec<u32> = offered.iter().map(|f| formats.id(*f)).collect();
    let hwnd = ensure_owner_hwnd()? as HWND;

    let clipboard = OpenedClipboard::open(hwnd)?;
    clipboard.empty()?;
    set_delayed_state(None)?;
    for id in ids {
        // SAFETY: A NULL handle promises the format for delayed rendering by `hwnd`.
        unsafe {
            SetClipboardData(id, ptr::null_mut());
        }
    }
    // Capture `GetClipboardSequenceNumber()` and publish `DelayedState` under the same mutex
    // acquisition while still holding the clipboard open so any asynchronous cross-thread
    // `WM_DESTROYCLIPBOARD` from `EmptyClipboard()` linearizes cleanly against this snapshot.
    {
        let mut guard = delayed_state()
            .lock()
            .map_err(|_| ClipboardError::OsError("clipboard state lock poisoned".to_owned()))?;
        // SAFETY: Plain Win32 query without arguments; clipboard is open on this thread.
        let sequence_number = unsafe { GetClipboardSequenceNumber() };
        *guard = Some(DelayedState {
            payload: Arc::new(payload),
            formats,
            offered,
            sequence_number,
        });
    }
    Ok(())
}

/// Copies plain-text SMILES (`Ctrl+Alt+C`) exclusively as `CF_UNICODETEXT`.
pub fn copy_smiles_text(smiles: &str) -> Result<(), ClipboardError> {
    if smiles.is_empty() {
        return Err(ClipboardError::InvalidPayload(
            "smiles string must not be empty".to_owned(),
        ));
    }
    let _op_guard = clipboard_op_lock();
    let utf16_le: Vec<u8> = wide_null(smiles)
        .into_iter()
        .flat_map(u16::to_le_bytes)
        .collect();
    let hwnd = ensure_owner_hwnd()? as HWND;

    let clipboard = OpenedClipboard::open(hwnd)?;
    clipboard.empty()?;
    set_delayed_state(None)?;
    set_global_data(CF_UNICODETEXT, &utf16_le)
}

/// Copies raw bytes from a clipboard-owned `CF_ENHMETAFILE` handle without deleting it.
fn read_metafile_format(_open: &OpenedClipboard) -> Option<Vec<u8>> {
    // SAFETY: The clipboard is open, so the returned `HENHMETAFILE` stays valid until
    // `CloseClipboard` and remains owned by the clipboard (must NOT call `DeleteEnhMetaFile`).
    unsafe {
        let handle = GetClipboardData(CF_ENHMETAFILE);
        if handle.is_null() {
            return None;
        }
        let hemf = handle as HENHMETAFILE;
        let size = GetEnhMetaFileBits(hemf, 0, ptr::null_mut());
        if size == 0 {
            return None;
        }
        let mut bytes = vec![0u8; size as usize];
        let copied = GetEnhMetaFileBits(hemf, size, bytes.as_mut_ptr());
        if copied == 0 {
            return None;
        }
        bytes.truncate(copied as usize);
        Some(bytes)
    }
}

/// Copies a global-memory format out of the clipboard, which `_open` proves is open.
fn read_global_format(_open: &OpenedClipboard, format: u32) -> Option<Vec<u8>> {
    // SAFETY: The clipboard is open, so the handle stays valid; the block is read only while
    // locked and within `GlobalSize` bytes.
    unsafe {
        let handle = GetClipboardData(format);
        if handle.is_null() {
            return None;
        }
        let hglobal = handle as HGLOBAL;
        let size = GlobalSize(hglobal);
        if size == 0 {
            return None;
        }
        let src = GlobalLock(hglobal).cast::<u8>();
        if src.is_null() {
            return None;
        }
        let bytes = std::slice::from_raw_parts(src, size).to_vec();
        GlobalUnlock(hglobal);
        Some(bytes)
    }
}

/// `GlobalSize` may exceed the size originally requested, and some writers NUL-terminate text.
fn trim_trailing_nuls(mut text: Vec<u8>) -> Vec<u8> {
    let len = text.iter().rposition(|b| *b != 0).map_or(0, |i| i + 1);
    text.truncate(len);
    text
}

fn decode_utf16le_to_utf8_bytes(raw_utf16: Vec<u8>) -> Vec<u8> {
    let units: Vec<u16> = raw_utf16
        .as_chunks::<2>()
        .0
        .iter()
        .map(|c| u16::from_le_bytes(*c))
        .take_while(|&u| u != 0)
        .collect();
    String::from_utf16_lossy(&units).into_bytes()
}

fn fetch_windows_format(
    open: &OpenedClipboard,
    formats: RegisteredFormats,
    format_name: &str,
) -> Option<Vec<u8>> {
    match format_name {
        WIN_FORMAT_SCENE => read_global_format(open, formats.scene).map(trim_trailing_nuls),
        WIN_FORMAT_CDX => read_global_format(open, formats.cdx),
        WIN_FORMAT_CDXML => read_global_format(open, formats.cdxml).map(trim_trailing_nuls),
        WIN_FORMAT_CDXML_ALT => read_global_format(open, formats.cdxml_alt).map(trim_trailing_nuls),
        WIN_FORMAT_MOL => read_global_format(open, formats.mol),
        MIME_MOL => read_global_format(open, formats.mol_mime).map(trim_trailing_nuls),
        MIME_SDF => read_global_format(open, formats.sdf_mime).map(trim_trailing_nuls),
        WIN_FORMAT_EMF_LABEL => read_metafile_format(open),
        WIN_FORMAT_SVG => read_global_format(open, formats.svg).map(trim_trailing_nuls),
        WIN_FORMAT_PNG => read_global_format(open, formats.png),
        "CF_UNICODETEXT" => read_global_format(open, CF_UNICODETEXT).map(decode_utf16le_to_utf8_bytes),
        _ => None,
    }
}

/// Reads the highest-fidelity chemical or graphic representation from the Windows clipboard
/// (`Ctrl+V`), including passive binary `CDX`, `CDXML`, `MOL/SDF`, and EMF `BFHS` `SceneIR` with
/// exact physical bounding-box dimensions.
pub fn read_smart_paste_content() -> Result<SmartPasteContent, ClipboardError> {
    let _op_guard = clipboard_op_lock();
    let formats = RegisteredFormats::register()?;
    let open = OpenedClipboard::open(ptr::null_mut())?;
    Ok(resolve_smart_paste_with(ClipboardPlatform::Windows, |name| {
        fetch_windows_format(&open, formats, name)
    }))
}

/// Reads the highest-fidelity representation available on the Windows clipboard (`Ctrl+V`).
pub fn read_smart_paste() -> Result<ClipboardReadResult, ClipboardError> {
    let _op_guard = clipboard_op_lock();
    let formats = RegisteredFormats::register()?;
    let open = OpenedClipboard::open(ptr::null_mut())?;
    let content = resolve_smart_paste_with(ClipboardPlatform::Windows, |name| {
        fetch_windows_format(&open, formats, name)
    });
    Ok(legacy_read_result_with_cdx_fallback(
        ClipboardPlatform::Windows,
        content,
        |name| fetch_windows_format(&open, formats, name),
    ))
}

#[cfg(test)]
mod tests {
    use windows_sys::Win32::Foundation::RECT;
    use windows_sys::Win32::Graphics::Gdi::{CreateCompatibleDC, DeleteDC, PlayEnhMetaFile};

    use super::*;
    use crate::emf::{EmfFill, EmfStroke, EmfVectorDoc, encode_emf_vector_document};

    fn payload(png: &[u8], emf_plus_dual: Option<Vec<u8>>) -> ClipboardWritePayload {
        ClipboardWritePayload {
            scene_json: br#"{"schema_version":1}"#.to_vec(),
            pdf_1_4: b"%PDF-1.4\n%%EOF\n".to_vec(),
            svg: b"<svg xmlns=\"http://www.w3.org/2000/svg\"/>".to_vec(),
            png_600dpi: png.to_vec(),
            emf_plus_dual,
            cdx_bytes: None,
            cdxml: None,
        }
    }

    #[test]
    fn only_deliverable_formats_are_offered_in_profile_order() {
        use WindowsVectorFormat::{Cdx, Cdxml, CdxmlAlt, Dib, EnhMetafile, Png, Scene, Svg};
        let rgba_1x1 =
            b"\x89PNG\r\n\x1a\n\x00\x00\x00\x0dIHDR\x00\x00\x00\x01\x00\x00\x00\x01\x08\x06\x00\x00\x00";
        let full = payload(rgba_1x1, Some(vec![0]));
        assert_eq!(
            offered_formats(&full, CopyProfile::UniversalMac),
            [Scene, EnhMetafile, Svg, Png, Dib]
        );
        assert_eq!(
            offered_formats(&full, CopyProfile::MsOfficeSvgFirst),
            [Scene, Svg, EnhMetafile, Png, Dib]
        );
        let with_chem = full
            .with_cdx(vec![0])
            .with_cdxml("<CDXML><page/></CDXML>".to_owned());
        assert_eq!(
            offered_formats(&with_chem, CopyProfile::UniversalMac),
            [Scene, Cdx, Cdxml, CdxmlAlt, EnhMetafile, Svg, Png, Dib]
        );
        assert_eq!(
            offered_formats(&with_chem, CopyProfile::MsOfficeSvgFirst),
            [Scene, Cdx, Cdxml, CdxmlAlt, Svg, EnhMetafile, Png, Dib]
        );
        let bare = payload(b"\x89PNG\r\n\x1a\n", None);
        assert_eq!(
            offered_formats(&bare, CopyProfile::UniversalMac),
            [Scene, Svg, Png]
        );
    }

    #[test]
    fn text_formats_drop_global_memory_padding() {
        assert_eq!(trim_trailing_nuls(b"{}\0\0\0".to_vec()), b"{}");
        assert_eq!(trim_trailing_nuls(b"\0\0".to_vec()), b"");
    }

    #[test]
    fn destroy_clipboard_owner_sequence_guard_preserves_current_delayed_state() {
        let owner: isize = 0x1001;
        let foreign: isize = 0x2002;
        let test_formats = RegisteredFormats {
            scene: 50001,
            cdx: 50002,
            cdxml: 50003,
            cdxml_alt: 50004,
            mol: 50005,
            mol_mime: 50006,
            sdf_mime: 50007,
            svg: 50008,
            png: 50009,
        };
        let slot = Mutex::new(Some(DelayedState {
            payload: Arc::new(payload(b"\x89PNG\r\n\x1a\n", None)),
            formats: test_formats,
            offered: vec![WindowsVectorFormat::Scene],
            sequence_number: 77,
        }));

        // Same owner + matching sequence preserves delayed_state (blocks stale async race).
        assert!(!clear_win32_delayed_state_if_stale(
            &slot,
            |s| s.sequence_number,
            owner,
            || (owner, 77),
        ));
        assert!(slot.lock().unwrap().is_some());

        // Sequence changed under same owner clears stale state.
        assert!(clear_win32_delayed_state_if_stale(
            &slot,
            |s| s.sequence_number,
            owner,
            || (owner, 78),
        ));
        assert!(slot.lock().unwrap().is_none());

        // Foreign clipboard owner clears state even if sequence matches.
        *slot.lock().unwrap() = Some(DelayedState {
            payload: Arc::new(payload(b"\x89PNG\r\n\x1a\n", None)),
            formats: test_formats,
            offered: vec![WindowsVectorFormat::Scene],
            sequence_number: 79,
        });
        assert!(clear_win32_delayed_state_if_stale(
            &slot,
            |s| s.sequence_number,
            owner,
            || (foreign, 79),
        ));
        assert!(slot.lock().unwrap().is_none());
    }

    #[test]
    fn win32_gdi_accepts_stores_and_replays_an_encoded_metafile() {
        let black = [0, 0, 0, 255];
        let doc = EmfVectorDoc {
            width_pt: 72.0,
            height_pt: 72.0,
            polylines: vec![EmfStroke::new(vec![[5.0, 5.0], [60.0, 40.0]], 0.6, black)],
            polygons: vec![EmfFill::polygon(
                vec![[10.0, 10.0], [30.0, 10.0], [20.0, 30.0]],
                black,
            )],
            ..EmfVectorDoc::default()
        };
        let emf = encode_emf_vector_document(&doc, Some(b"{}")).unwrap();
        // SAFETY: All handles are created, checked, and released here; buffers match their sizes.
        unsafe {
            let hemf = SetEnhMetaFileBits(emf.len() as u32, emf.as_ptr());
            assert!(!hemf.is_null(), "SetEnhMetaFileBits rejected the stream");
            let mut stored = vec![0u8; emf.len()];
            let copied = GetEnhMetaFileBits(hemf, stored.len() as u32, stored.as_mut_ptr());
            assert_eq!(copied as usize, emf.len());
            assert_eq!(stored, emf);

            let dc = CreateCompatibleDC(ptr::null_mut());
            assert!(!dc.is_null());
            let target = RECT {
                left: 0,
                top: 0,
                right: 100,
                bottom: 100,
            };
            assert_ne!(PlayEnhMetaFile(dc, hemf, &target), 0, "playback failed");
            DeleteDC(dc);
            DeleteEnhMetaFile(hemf);
        }
    }
}

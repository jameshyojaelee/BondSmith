//! Windows native Win32 clipboard engine with delayed rendering (`WM_RENDERFORMAT` /
//! `WM_RENDERALLFORMATS` on a hidden `HWND_MESSAGE` owner window), `CF_ENHMETAFILE`
//! (`EmfPlusDual` + `GDICOMMENT`), SVG, PNG, and native scene JSON.

#![allow(unsafe_code)]

use std::ffi::OsStr;
use std::os::windows::ffi::OsStrExt as _;
use std::ptr;
use std::sync::{Arc, Mutex, OnceLock};
use std::thread;

use windows_sys::Win32::Foundation::{HANDLE, HGLOBAL, HWND, LPARAM, LRESULT, WPARAM};
use windows_sys::Win32::Graphics::Gdi::SetEnhMetaFileBits;
use windows_sys::Win32::System::DataExchange::{
    CloseClipboard, EmptyClipboard, GetClipboardData, OpenClipboard, RegisterClipboardFormatW,
    SetClipboardData,
};
use windows_sys::Win32::System::LibraryLoader::GetModuleHandleW;
use windows_sys::Win32::System::Memory::{GMEM_MOVEABLE, GlobalAlloc, GlobalLock, GlobalSize, GlobalUnlock};
use windows_sys::Win32::UI::WindowsAndMessaging::{
    CreateWindowExW, DefWindowProcW, DispatchMessageW, GetMessageW, HWND_MESSAGE, MSG,
    RegisterClassW, TranslateMessage, WM_RENDERALLFORMATS, WM_RENDERFORMAT, WNDCLASSW,
};

use crate::emf_comment::inject_scene_comment_into_emf;
use crate::types::{
    ClipboardError, ClipboardPayload, ClipboardReadResult, CopyProfile, WIN_FORMAT_PNG,
    WIN_FORMAT_SCENE, WIN_FORMAT_SVG,
};

const CF_UNICODETEXT: u32 = 13;
const CF_ENHMETAFILE: u32 = 14;

struct WinFormats {
    scene: u32,
    svg: u32,
    png: u32,
}

struct DelayedState {
    payload: Option<Arc<ClipboardPayload>>,
    formats: WinFormats,
}

fn delayed_state() -> &'static Mutex<Option<DelayedState>> {
    static STATE: OnceLock<Mutex<Option<DelayedState>>> = OnceLock::new();
    STATE.get_or_init(|| Mutex::new(None))
}

fn wide_null(s: &str) -> Vec<u16> {
    OsStr::new(s).encode_wide().chain(std::iter::once(0)).collect()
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

fn alloc_global_bytes(bytes: &[u8]) -> Result<HANDLE, ClipboardError> {
    // SAFETY: Standard Win32 `GlobalAlloc`/`GlobalLock`/`GlobalUnlock` for clipboard transfer.
    unsafe {
        let hmem: HGLOBAL = GlobalAlloc(GMEM_MOVEABLE, bytes.len());
        if hmem.is_null() {
            return Err(ClipboardError::OsError("GlobalAlloc returned NULL".to_owned()));
        }
        let dst = GlobalLock(hmem) as *mut u8;
        if dst.is_null() {
            return Err(ClipboardError::OsError("GlobalLock returned NULL".to_owned()));
        }
        ptr::copy_nonoverlapping(bytes.as_ptr(), dst, bytes.len());
        GlobalUnlock(hmem);
        Ok(hmem as HANDLE)
    }
}

fn render_format_into_clipboard(format: u32, payload: &ClipboardPayload, formats: &WinFormats) {
    if format == formats.scene {
        if let Ok(h) = alloc_global_bytes(&payload.scene_json) {
            // SAFETY: Called inside clipboard ownership / WM_RENDERFORMAT handler.
            unsafe {
                SetClipboardData(formats.scene, h);
            }
        }
    } else if format == formats.svg {
        if let Ok(h) = alloc_global_bytes(&payload.svg) {
            // SAFETY: Called inside clipboard ownership / WM_RENDERFORMAT handler.
            unsafe {
                SetClipboardData(formats.svg, h);
            }
        }
    } else if format == formats.png {
        if let Ok(h) = alloc_global_bytes(&payload.png_600dpi) {
            // SAFETY: Called inside clipboard ownership / WM_RENDERFORMAT handler.
            unsafe {
                SetClipboardData(formats.png, h);
            }
        }
    } else if format == CF_ENHMETAFILE
        && let Some(emf) = &payload.emf_plus_dual
    {
        let with_comment = inject_scene_comment_into_emf(emf, &payload.scene_json);
        let bytes = with_comment.as_deref().unwrap_or(emf.as_slice());
        // SAFETY: `SetEnhMetaFileBits` copies raw EMF bytes into a Win32 `HENHMETAFILE`.
        unsafe {
            let hemf = SetEnhMetaFileBits(bytes.len() as u32, bytes.as_ptr());
            if !hemf.is_null() {
                SetClipboardData(CF_ENHMETAFILE, hemf as HANDLE);
            }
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
        WM_RENDERFORMAT => {
            if let Ok(guard) = delayed_state().lock()
                && let Some(state) = guard.as_ref()
                && let Some(payload) = state.payload.as_ref()
            {
                render_format_into_clipboard(wparam as u32, payload, &state.formats);
            }
            0
        }
        WM_RENDERALLFORMATS => {
            // SAFETY: Render all delayed formats before owner window closes.
            unsafe {
                if OpenClipboard(hwnd) != 0 {
                    if let Ok(guard) = delayed_state().lock()
                        && let Some(state) = guard.as_ref()
                        && let Some(payload) = state.payload.as_ref()
                    {
                        render_format_into_clipboard(state.formats.scene, payload, &state.formats);
                        render_format_into_clipboard(CF_ENHMETAFILE, payload, &state.formats);
                        render_format_into_clipboard(state.formats.svg, payload, &state.formats);
                        render_format_into_clipboard(state.formats.png, payload, &state.formats);
                    }
                    CloseClipboard();
                }
            }
            0
        }
        _ => unsafe { DefWindowProcW(hwnd, msg, wparam, lparam) },
    }
}

fn ensure_owner_hwnd() -> Result<isize, ClipboardError> {
    static OWNER: OnceLock<Result<isize, String>> = OnceLock::new();
    let res = OWNER.get_or_init(|| {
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

/// Copies a multi-representation vector payload using Win32 delayed rendering (`WM_RENDERFORMAT`).
/// Strictly omits `CF_UNICODETEXT` on vector copy.
pub fn copy_vector(payload: ClipboardPayload, _profile: CopyProfile) -> Result<(), ClipboardError> {
    payload.validate()?;

    let formats = WinFormats {
        scene: register_format(WIN_FORMAT_SCENE)?,
        svg: register_format(WIN_FORMAT_SVG)?,
        png: register_format(WIN_FORMAT_PNG)?,
    };
    let has_emf = payload.emf_plus_dual.is_some();
    let hwnd = ensure_owner_hwnd()? as HWND;

    {
        let mut guard = delayed_state()
            .lock()
            .map_err(|_| ClipboardError::OsError("clipboard state lock poisoned".to_owned()))?;
        *guard = Some(DelayedState {
            payload: Some(Arc::new(payload)),
            formats: WinFormats {
                scene: formats.scene,
                svg: formats.svg,
                png: formats.png,
            },
        });
    }

    // SAFETY: Registers delayed rendering (`NULL` handle) for each graphic/scene format.
    unsafe {
        if OpenClipboard(hwnd) == 0 {
            return Err(ClipboardError::OsError("OpenClipboard failed".to_owned()));
        }
        EmptyClipboard();
        SetClipboardData(formats.scene, ptr::null_mut());
        if has_emf {
            SetClipboardData(CF_ENHMETAFILE, ptr::null_mut());
        }
        SetClipboardData(formats.svg, ptr::null_mut());
        SetClipboardData(formats.png, ptr::null_mut());
        CloseClipboard();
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
    let utf16 = wide_null(smiles);
    let byte_slice: &[u8] = unsafe {
        std::slice::from_raw_parts(utf16.as_ptr() as *const u8, utf16.len() * 2)
    };
    let hmem = alloc_global_bytes(byte_slice)?;
    let hwnd = ensure_owner_hwnd()? as HWND;

    // SAFETY: Opens clipboard, clears it, sets `CF_UNICODETEXT`, and closes clipboard.
    unsafe {
        if OpenClipboard(hwnd) == 0 {
            return Err(ClipboardError::OsError("OpenClipboard failed".to_owned()));
        }
        EmptyClipboard();
        SetClipboardData(CF_UNICODETEXT, hmem);
        CloseClipboard();
    }
    Ok(())
}

fn read_global_format(format: u32) -> Option<Vec<u8>> {
    // SAFETY: Caller holds an open clipboard via `OpenClipboard`.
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
        let ptr = GlobalLock(hglobal) as *const u8;
        if ptr.is_null() {
            return None;
        }
        let bytes = std::slice::from_raw_parts(ptr, size).to_vec();
        GlobalUnlock(hglobal);
        Some(bytes)
    }
}

/// Reads the highest-fidelity representation available on the Windows clipboard (`Ctrl+V`).
pub fn read_smart_paste() -> Result<ClipboardReadResult, ClipboardError> {
    let scene_fmt = register_format(WIN_FORMAT_SCENE)?;
    let svg_fmt = register_format(WIN_FORMAT_SVG)?;
    let png_fmt = register_format(WIN_FORMAT_PNG)?;

    // SAFETY: Reads clipboard formats in priority order and closes clipboard before returning.
    unsafe {
        if OpenClipboard(ptr::null_mut()) == 0 {
            return Err(ClipboardError::OsError("OpenClipboard failed".to_owned()));
        }
        let result = if let Some(bytes) = read_global_format(scene_fmt) {
            ClipboardReadResult::SceneJson(bytes)
        } else if let Some(bytes) = read_global_format(svg_fmt) {
            ClipboardReadResult::Svg(bytes)
        } else if let Some(bytes) = read_global_format(png_fmt) {
            ClipboardReadResult::Png(bytes)
        } else if let Some(raw_utf16) = read_global_format(CF_UNICODETEXT) {
            let units: Vec<u16> = raw_utf16
                .chunks_exact(2)
                .map(|c| u16::from_le_bytes([c[0], c[1]]))
                .take_while(|&u| u != 0)
                .collect();
            ClipboardReadResult::PlainText(String::from_utf16_lossy(&units))
        } else {
            ClipboardReadResult::Empty
        };
        CloseClipboard();
        Ok(result)
    }
}

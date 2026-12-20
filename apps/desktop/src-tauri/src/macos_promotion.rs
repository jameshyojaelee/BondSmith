//! Guarded macOS < 26 `WKWebView` 120Hz ProMotion unlock bridge.
//!
//! Only compiled and invoked when `target_os = "macos"` AND `not(feature = "mas")`.
//! Delegates to `objc/promotion_120hz.m`, which checks macOS `< 26`, verifies
//! `[WKPreferences respondsToSelector:@selector(_features)]` and
//! `[prefs respondsToSelector:@selector(_setEnabled:forFeature:)]`, and wraps
//! feature toggling inside `@try/@catch`.

use serde::Serialize;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum PromotionStatus {
    /// Unlocked via guarded `WKPreferences _features` + `_setEnabled:forFeature:` on macOS < 26.
    UnlockedViaFeatures,
    /// Running on macOS 26+ where `WKWebView` lifts the 60Hz cap natively (graceful no-op).
    NativeMacOs26Plus,
    /// Selector or feature flag unavailable on this WebKit build (graceful no-op).
    UnsupportedSelector,
    /// Disabled at compile time via `--features mas`.
    MasBuildDisabled,
    /// Non-macOS operating system (no-op).
    NonMacOs,
    /// Null handle or caught Objective-C exception (graceful fallback).
    Error,
}

#[cfg(all(target_os = "macos", not(feature = "mas")))]
unsafe extern "C" {
    fn bondsmith_enable_promotion_120hz(wk_webview_ptr: *mut std::ffi::c_void) -> i32;
    fn bondsmith_is_low_power_mode() -> bool;
}

/// Attempts to lift the macOS < 26 `WKWebView` 60Hz rendering cap on `webview`.
/// Never panics or throws; degrades cleanly on macOS >= 26, MAS builds, or non-macOS targets.
#[cfg(all(target_os = "macos", not(feature = "mas")))]
pub fn enable_macos_promotion_120hz(webview: &tauri::Webview) -> PromotionStatus {
    use std::sync::{Arc, Mutex};

    let result = Arc::new(Mutex::new(PromotionStatus::Error));
    let result_clone = Arc::clone(&result);

    let call = webview.with_webview(move |platform_webview| {
        let code = unsafe { bondsmith_enable_promotion_120hz(platform_webview.inner().cast()) };
        let status = decode_objc_status(code);
        if let Ok(mut guard) = result_clone.lock() {
            *guard = status;
        }
    });

    if call.is_err() {
        return PromotionStatus::Error;
    }

    result
        .lock()
        .map(|g| *g)
        .unwrap_or(PromotionStatus::Error)
}

#[cfg(all(target_os = "macos", feature = "mas"))]
pub fn enable_macos_promotion_120hz(_webview: &tauri::Webview) -> PromotionStatus {
    PromotionStatus::MasBuildDisabled
}

#[cfg(not(target_os = "macos"))]
pub fn enable_macos_promotion_120hz(_webview: &tauri::Webview) -> PromotionStatus {
    PromotionStatus::NonMacOs
}

/// Queries macOS Low Power Mode so the demand-driven scheduler can adapt smoothly.
#[cfg(all(target_os = "macos", not(feature = "mas")))]
pub fn is_low_power_mode() -> bool {
    unsafe { bondsmith_is_low_power_mode() }
}

#[cfg(not(all(target_os = "macos", not(feature = "mas"))))]
pub fn is_low_power_mode() -> bool {
    false
}

pub fn decode_objc_status(code: i32) -> PromotionStatus {
    match code {
        2 => PromotionStatus::NativeMacOs26Plus,
        1 => PromotionStatus::UnlockedViaFeatures,
        0 => PromotionStatus::UnsupportedSelector,
        _ => PromotionStatus::Error,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decodes_all_objc_status_codes() {
        assert_eq!(decode_objc_status(2), PromotionStatus::NativeMacOs26Plus);
        assert_eq!(decode_objc_status(1), PromotionStatus::UnlockedViaFeatures);
        assert_eq!(decode_objc_status(0), PromotionStatus::UnsupportedSelector);
        assert_eq!(decode_objc_status(-1), PromotionStatus::Error);
        assert_eq!(decode_objc_status(99), PromotionStatus::Error);
    }
}

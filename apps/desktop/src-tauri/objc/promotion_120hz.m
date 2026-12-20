#import <Foundation/Foundation.h>
#import <WebKit/WebKit.h>
#import <objc/message.h>
#import <stdbool.h>
#import <stdint.h>

/*
 * Guarded macOS < 26 WKWebView 120Hz ProMotion unlock shim.
 *
 * - On macOS 26+ (Tahoe and newer), WKWebView natively lifts the 60Hz cap,
 *   so this function returns immediately as a graceful no-op (status = 2).
 * - On macOS 13..15 (non-MAS builds only), verifies both
 *   [WKPreferences respondsToSelector:@selector(_features)] and
 *   [prefs respondsToSelector:@selector(_setEnabled:forFeature:)] inside an
 *   @try/@catch block and disables the "PreferPageRenderingUpdatesNear60FPSEnabled"
 *   feature flag cleanly without throwing exceptions.
 *
 * Return codes:
 *   2  -> macOS >= 26 native 120Hz (no-op)
 *   1  -> unlocked via WKPreferences _features / _setEnabled:forFeature:
 *   0  -> selector or feature not present (graceful no-op)
 *  -1  -> null pointer or Objective-C exception caught (graceful no-op)
 */
int32_t bondsmith_enable_promotion_120hz(void *wk_webview_ptr) {
    if (wk_webview_ptr == NULL) {
        return -1;
    }

    @autoreleasepool {
        NSOperatingSystemVersion os_ver = [[NSProcessInfo processInfo] operatingSystemVersion];
        if (os_ver.majorVersion >= 26) {
            return 2;
        }

        @try {
            WKWebView *wk = (__bridge WKWebView *)wk_webview_ptr;
            if (wk == nil) {
                return -1;
            }

            WKWebViewConfiguration *config = wk.configuration;
            if (config == nil) {
                return 0;
            }

            WKPreferences *prefs = config.preferences;
            if (prefs == nil) {
                return 0;
            }

            SEL features_sel = NSSelectorFromString(@"_features");
            SEL set_enabled_sel = NSSelectorFromString(@"_setEnabled:forFeature:");
            SEL key_sel = NSSelectorFromString(@"key");

            Class prefs_cls = [WKPreferences class];
            if (![prefs_cls respondsToSelector:features_sel] ||
                ![prefs respondsToSelector:set_enabled_sel]) {
                return 0;
            }

            typedef id (*GetFeaturesFn)(id, SEL);
            GetFeaturesFn get_features = (GetFeaturesFn)objc_msgSend;
            id raw_features = get_features(prefs_cls, features_sel);
            if (![raw_features isKindOfClass:[NSArray class]]) {
                return 0;
            }

            NSArray *features = (NSArray *)raw_features;
            typedef id (*GetKeyFn)(id, SEL);
            typedef void (*SetEnabledFn)(id, SEL, BOOL, id);
            GetKeyFn get_key = (GetKeyFn)objc_msgSend;
            SetEnabledFn set_enabled = (SetEnabledFn)objc_msgSend;

            for (id feature in features) {
                if (![feature respondsToSelector:key_sel]) {
                    continue;
                }
                id key_obj = get_key(feature, key_sel);
                if ([key_obj isKindOfClass:[NSString class]] &&
                    [(NSString *)key_obj isEqualToString:@"PreferPageRenderingUpdatesNear60FPSEnabled"]) {
                    set_enabled(prefs, set_enabled_sel, NO, feature);
                    return 1;
                }
            }

            return 0;
        } @catch (NSException *exception) {
            (void)exception;
            return -1;
        }
    }
}

bool bondsmith_is_low_power_mode(void) {
    @autoreleasepool {
        NSProcessInfo *info = [NSProcessInfo processInfo];
        if ([info respondsToSelector:@selector(isLowPowerModeEnabled)]) {
            return info.isLowPowerModeEnabled ? true : false;
        }
        return false;
    }
}

//! Hex color parsing (`#RGB`, `#RRGGBB`, `#RRGGBBAA`) into packed `0xRRGGBBAA` display colors.

/// Parses `#RGB`, `#RRGGBB`, or `#RRGGBBAA` (leading `#` optional) into packed `0xRRGGBBAA`.
/// Returns `None` for malformed input so callers can fall back to a default ink.
#[must_use]
pub fn parse_hex_rgba(input: &str) -> Option<u32> {
    let hex = input.trim();
    let hex = hex.strip_prefix('#').unwrap_or(hex);
    if !hex.bytes().all(|b| b.is_ascii_hexdigit()) {
        return None;
    }
    match hex.len() {
        3 => {
            let v = u32::from_str_radix(hex, 16).ok()?;
            let r = (v >> 8) & 0xF;
            let g = (v >> 4) & 0xF;
            let b = v & 0xF;
            Some(((r * 17) << 24) | ((g * 17) << 16) | ((b * 17) << 8) | 0xFF)
        }
        6 => u32::from_str_radix(hex, 16).ok().map(|v| (v << 8) | 0xFF),
        8 => u32::from_str_radix(hex, 16).ok(),
        _ => None,
    }
}

/// Parses an optional hex color, falling back to `default_rgba`.
#[must_use]
pub fn hex_or(input: Option<&str>, default_rgba: u32) -> u32 {
    input.and_then(parse_hex_rgba).unwrap_or(default_rgba)
}

/// Multiplies the alpha channel of `rgba` by `opacity` (clamped to `[0, 1]`).
#[must_use]
pub fn with_opacity(rgba: u32, opacity: f64) -> u32 {
    let a = f64::from(rgba & 0xFF) * opacity.clamp(0.0, 1.0);
    (rgba & 0xFFFF_FF00) | (a.round() as u32).min(0xFF)
}

/// Relative luminance in `[0, 1]` (sRGB, unlinearized approximation) used to pick
/// readable text ink on tinted backgrounds.
#[must_use]
pub fn luminance(rgba: u32) -> f64 {
    let r = f64::from((rgba >> 24) & 0xFF) / 255.0;
    let g = f64::from((rgba >> 16) & 0xFF) / 255.0;
    let b = f64::from((rgba >> 8) & 0xFF) / 255.0;
    0.2126 * r + 0.7152 * g + 0.0722 * b
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_all_supported_hex_forms() {
        assert_eq!(parse_hex_rgba("#c81e32"), Some(0xC81E_32FF));
        assert_eq!(parse_hex_rgba("#C81E3280"), Some(0xC81E_3280));
        assert_eq!(parse_hex_rgba("#fff"), Some(0xFFFF_FFFF));
        assert_eq!(parse_hex_rgba("#0f0"), Some(0x00FF_00FF));
        assert_eq!(parse_hex_rgba("7c3aed"), Some(0x7C3A_EDFF));
        assert_eq!(parse_hex_rgba("#zzz"), None);
        assert_eq!(parse_hex_rgba("#12345"), None);
        assert_eq!(parse_hex_rgba(""), None);
        assert_eq!(with_opacity(0x1122_33FF, 0.25), 0x1122_3340);
        assert_eq!(hex_or(Some("nope"), 7), 7);
        assert_eq!(hex_or(Some("bad"), 7), 0xBBAA_DDFF);
    }
}

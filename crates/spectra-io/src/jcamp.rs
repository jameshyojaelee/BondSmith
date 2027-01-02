//! Clean-room parser for Bruker JCAMP-DX style parameter files (`acqus`, `procs`, ...)
//! and full IUPAC JCAMP-DX 1D NMR spectra (`##XYDATA`, `##NTUPLES`, `##XYPOINTS`, `##PEAK TABLE`).
//!
//! Parameter grammar handled (TopSpin 1.x through 4.x, XWIN-NMR 2.x):
//! * `##KEY= value` core labels and `##$KEY= value` vendor labels,
//! * `##$KEY= (0..N)` arrays whose values continue on the following lines,
//! * `<...>` strings (may contain spaces, may be empty `<>`),
//! * `$$ ...` comment lines and the terminating `##END=`.
//!
//! 1D spectrum grammar handled (JCAMP-DX 4.24 / 5.0 / 5.01 / 6.0):
//! * `##XYDATA=(X++(Y..Y))` with full ASDF decompression (`AFFN`, `PAC`, `SQZ`, `DIF` with
//!   checkpoint validation, and `DUP`),
//! * `##NTUPLES=NMR SPECTRUM` / `##PAGE=N=1` (`REAL` + optional `IMAG` pages),
//! * `##XYPOINTS=(XY..XY)` and `##PEAK TABLE=(XY..XY)`,
//! * Automatic `HZ` → `PPM` axis conversion via `OBSERVE FREQUENCY`.
//!
//! 2D data (`##NUM DIM= 2`, `nD NMR ...`) is not read, and is refused instead of being taken for 1D.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use serde::Serialize;

use crate::bruker::{read_file_bounded, sha256_hex};
use crate::error::SpectraIoError;

/// Maximum raw JCAMP-DX file/text size accepted (`64 MiB`).
pub const MAX_JCAMP_BYTES: usize = 64 * 1024 * 1024;

/// Maximum number of spectral points accepted in a single 1D JCAMP-DX spectrum (`2,097,152`).
pub const MAX_SPECTRUM_POINTS: usize = 2_097_152;

/// Maximum number of LDR parameter entries parsed into a [`ParamSet`].
const MAX_PARAM_COUNT: usize = 16_384;

/// Maximum number of tokens retained inside a single [`ParamValue::Array`].
const MAX_PARAM_ARRAY_ITEMS: usize = 262_144;

/// One parameter value, kept as text so no precision is lost before typed access.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub enum ParamValue {
    /// A scalar value (number or `<string>` with the angle brackets removed).
    Scalar(String),
    /// An array value declared as `(lo..hi)` followed by whitespace-separated items.
    Array(Vec<String>),
}

/// An ordered set of Bruker parameters keyed by name without the `$` prefix.
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct ParamSet {
    /// Raw parameters.
    pub params: BTreeMap<String, ParamValue>,
}

fn strip_brackets(s: &str) -> String {
    let t = s.trim();
    if t.len() >= 2 && t.starts_with('<') && t.ends_with('>') {
        t[1..t.len() - 1].to_string()
    } else {
        t.to_string()
    }
}

/// Split array payload text into items, keeping `<a b>` strings intact.
fn tokenize(text: &str, out: &mut Vec<String>) {
    let mut chars = text.chars().peekable();
    while let Some(&c) = chars.peek() {
        if out.len() >= MAX_PARAM_ARRAY_ITEMS {
            break;
        }
        if c.is_whitespace() {
            chars.next();
        } else if c == '<' {
            let mut s = String::new();
            chars.next();
            for ch in chars.by_ref() {
                if ch == '>' {
                    break;
                }
                if ch != '\0' {
                    s.push(ch);
                }
            }
            out.push(s);
        } else {
            let mut s = String::new();
            while let Some(&ch) = chars.peek() {
                if ch.is_whitespace() {
                    break;
                }
                if ch != '\0' {
                    s.push(ch);
                }
                chars.next();
            }
            out.push(s);
        }
    }
}

fn is_array_decl(v: &str) -> bool {
    let t = v.trim();
    t.starts_with('(') && t.contains("..") && t.ends_with(')')
}

impl ParamSet {
    /// Parse a parameter file from text. Never fails: unknown lines are ignored.
    #[must_use]
    pub fn parse(text: &str) -> Self {
        let mut params = BTreeMap::new();
        let mut current: Option<(String, ParamValue)> = None;
        for raw_line in text.lines() {
            let line = raw_line.trim_end_matches('\r');
            if let Some(rest) = line.strip_prefix("##") {
                if let Some((k, v)) = current.take()
                    && (params.len() < MAX_PARAM_COUNT || params.contains_key(&k))
                {
                    params.insert(k, v);
                }
                let Some(eq) = rest.find('=') else { continue };
                let key = rest[..eq]
                    .trim()
                    .trim_start_matches('$')
                    .chars()
                    .filter(|&c| c != '\0')
                    .take(256)
                    .collect::<String>();
                if key.is_empty() || key == "END" {
                    continue;
                }
                let value = rest[eq + 1..].trim();
                if is_array_decl(value) {
                    current = Some((key, ParamValue::Array(Vec::new())));
                } else {
                    let cleaned = strip_brackets(value)
                        .chars()
                        .filter(|&c| c != '\0')
                        .collect::<String>();
                    current = Some((key, ParamValue::Scalar(cleaned)));
                }
            } else if line.starts_with("$$") {
                if let Some((k, v)) = current.take()
                    && (params.len() < MAX_PARAM_COUNT || params.contains_key(&k))
                {
                    params.insert(k, v);
                }
            } else if let Some((_, ParamValue::Array(items))) = current.as_mut() {
                tokenize(line, items);
            }
        }
        if let Some((k, v)) = current.take()
            && (params.len() < MAX_PARAM_COUNT || params.contains_key(&k))
        {
            params.insert(k, v);
        }
        Self { params }
    }

    /// Raw value lookup.
    #[must_use]
    pub fn get(&self, key: &str) -> Option<&ParamValue> {
        self.params.get(key)
    }

    /// String value (angle brackets stripped). Arrays return `None`.
    #[must_use]
    pub fn get_str(&self, key: &str) -> Option<&str> {
        match self.params.get(key)? {
            ParamValue::Scalar(s) => Some(s.as_str()),
            ParamValue::Array(_) => None,
        }
    }

    /// Floating-point value.
    #[must_use]
    pub fn get_f64(&self, key: &str) -> Option<f64> {
        self.get_str(key)?.trim().parse::<f64>().ok()
    }

    /// Integer value; accepts integral floats such as `76` or `76.0`.
    #[must_use]
    pub fn get_i64(&self, key: &str) -> Option<i64> {
        let s = self.get_str(key)?.trim();
        if let Ok(v) = s.parse::<i64>() {
            return Some(v);
        }
        let f = s.parse::<f64>().ok()?;
        if f.is_finite() && f.fract() == 0.0 {
            // Values are small Bruker integers; the range check keeps the cast exact.
            if f.abs() < 9.0e15 {
                #[allow(clippy::cast_possible_truncation)]
                return Some(f as i64);
            }
        }
        None
    }

    /// Numeric array value.
    #[must_use]
    pub fn get_f64_array(&self, key: &str) -> Option<Vec<f64>> {
        match self.params.get(key)? {
            ParamValue::Array(items) => items.iter().map(|s| s.parse::<f64>().ok()).collect(),
            ParamValue::Scalar(_) => None,
        }
    }

    /// Boolean value (`yes`/`no`, `true`/`false`, `1`/`0`).
    #[must_use]
    pub fn get_bool(&self, key: &str) -> Option<bool> {
        match self.get_str(key)?.trim().to_ascii_lowercase().as_str() {
            "yes" | "true" | "1" => Some(true),
            "no" | "false" | "0" => Some(false),
            _ => None,
        }
    }
}

// ============================================================================
// Full JCAMP-DX 1D NMR Spectrum Reader
// ============================================================================

/// A decoded 1D NMR spectrum (or FID) read from a JCAMP-DX file.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct JcampSpectrum1D {
    /// Spectrum title (`##TITLE=`).
    pub title: String,
    /// Normalized observe nucleus (e.g. `"1H"`, `"13C"`).
    pub nucleus: String,
    /// Solvent name (`##.SOLVENT NAME=` / `##SOLVENTNAME=`), if present and non-empty.
    pub solvent: Option<String>,
    /// Spectrometer observe frequency in MHz (`##.OBSERVE FREQUENCY=`).
    pub observe_freq_mhz: f64,
    /// Chemical shift axis in ppm (or time axis if `is_fid` is true with non-frequency units).
    pub ppm_axis: Vec<f64>,
    /// Real spectral intensities (scaled by `YFACTOR`).
    pub real: Vec<f64>,
    /// Optional imaginary spectral intensities (e.g. from `##NTUPLES=` `IMAG` page).
    pub imag: Option<Vec<f64>>,
    /// `true` when `##DATATYPE=` indicates an NMR FID rather than a frequency-domain spectrum.
    pub is_fid: bool,
    /// Lower-case hex SHA-256 of the raw JCAMP-DX bytes.
    pub sha256: String,
}

impl JcampSpectrum1D {
    /// Read and parse a JCAMP-DX 1D NMR spectrum file from disk.
    ///
    /// # Errors
    /// Returns [`SpectraIoError`] on I/O errors, files larger than [`MAX_JCAMP_BYTES`],
    /// malformed ASDF/DIF checkpoints, unsupported/missing required metadata, or point counts
    /// exceeding [`MAX_SPECTRUM_POINTS`].
    pub fn read(path: impl AsRef<Path>) -> Result<Self, SpectraIoError> {
        let path = path.as_ref();
        let bytes = read_file_bounded(path, MAX_JCAMP_BYTES)?;
        let sha256 = sha256_hex(&bytes);
        let text = match String::from_utf8(bytes) {
            Ok(s) => s,
            Err(e) => e.into_bytes().into_iter().map(char::from).collect(),
        };
        parse_jcamp_1d_with_hash(&text, sha256)
    }

    /// Parse a JCAMP-DX 1D NMR spectrum from an in-memory string.
    ///
    /// # Errors
    /// Returns [`SpectraIoError`] if the JCAMP-DX text is malformed, exceeds size/point limits,
    /// fails DIF checkpoint validation, or contains no spectral data.
    pub fn parse(text: &str) -> Result<Self, SpectraIoError> {
        parse_jcamp_1d(text)
    }
}

/// Parse a JCAMP-DX 1D NMR spectrum from text.
///
/// Supports `##XYDATA=(X++(Y..Y))`, `##NTUPLES=NMR SPECTRUM` (`REAL` + optional `IMAG` pages),
/// `##XYPOINTS=(XY..XY)`, and `##PEAK TABLE=(XY..XY)`, with full ASDF decompression
/// (`AFFN`, `PAC`, `SQZ`, `DIF` with checkpoint validation, and `DUP`).
///
/// # Errors
/// Returns [`SpectraIoError`] if input size exceeds [`MAX_JCAMP_BYTES`], point count exceeds
/// [`MAX_SPECTRUM_POINTS`], ASDF/DIF decoding fails, `XUNITS=HZ` lacks a positive
/// `OBSERVE FREQUENCY`, or no spectrum data is present. Returns
/// [`SpectraIoError::MultiDimensionalJcamp`] if the only data is 2D.
pub fn parse_jcamp_1d(text: &str) -> Result<JcampSpectrum1D, SpectraIoError> {
    if text.len() > MAX_JCAMP_BYTES {
        return Err(SpectraIoError::Io {
            path: PathBuf::from("<jcamp>"),
            source: std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                format!(
                    "JCAMP-DX input exceeds maximum allowed size of {MAX_JCAMP_BYTES} bytes ({} bytes)",
                    text.len()
                ),
            ),
        });
    }
    let sha256 = sha256_hex(text.as_bytes());
    parse_jcamp_1d_with_hash(text, sha256)
}

fn jcamp_err(reason: impl Into<String>) -> SpectraIoError {
    SpectraIoError::MissingParameter { file: "jcamp", key: reason.into() }
}

/// Strip JCAMP-DX `$$` inline comments.
fn strip_jcamp_comment(line: &str) -> &str {
    match line.find("$$") {
        Some(idx) => &line[..idx],
        None => line,
    }
}

/// Normalize a JCAMP-DX LDR key: uppercase, strip spaces, dashes, underscores, slashes.
/// Preserves a leading `$` for private vendor parameters, while stripping a leading `.`
/// for standard NMR extension labels (e.g. `.OBSERVE FREQUENCY` -> `OBSERVEFREQUENCY`).
fn normalize_ldr_key(raw: &str) -> String {
    let trimmed = raw.trim();
    let (prefix, body) = if let Some(rest) = trimmed.strip_prefix('$') {
        ("$", rest)
    } else if let Some(rest) = trimmed.strip_prefix('.') {
        ("", rest)
    } else {
        ("", trimmed)
    };
    let mut out = String::with_capacity(trimmed.len());
    out.push_str(prefix);
    for ch in body.chars() {
        if ch.is_ascii_alphanumeric() {
            out.push(ch.to_ascii_uppercase());
        }
    }
    out
}

/// Normalize JCAMP-DX nucleus strings such as `^1H`, `<1H>`, `H1`, `^13C`, `C13` -> `"1H"`, `"13C"`.
fn normalize_jcamp_nucleus(raw: &str) -> String {
    let cleaned = strip_brackets(raw).trim().trim_start_matches('^').trim().to_string();
    if cleaned.is_empty() {
        return String::new();
    }
    // Convert trailing-mass notation like "H1", "C13", "F19", "P31", "N15" to "1H", "13C", etc.
    let bytes = cleaned.as_bytes();
    if bytes[0].is_ascii_alphabetic()
        && let Some(digit_pos) = bytes.iter().position(u8::is_ascii_digit)
        && bytes[digit_pos..].iter().all(u8::is_ascii_digit)
    {
        let elem = &cleaned[..digit_pos];
        let mass = &cleaned[digit_pos..];
        return format!("{mass}{elem}");
    }
    cleaned
}

fn parse_finite_f64(s: &str, key: &str) -> Result<f64, SpectraIoError> {
    let v = s
        .trim()
        .parse::<f64>()
        .map_err(|_| jcamp_err(format!("invalid numeric value for {key}: {s:?}")))?;
    if !v.is_finite() {
        return Err(jcamp_err(format!("non-finite numeric value for {key}: {s:?}")));
    }
    Ok(v)
}

fn is_hz_units(units: &str) -> bool {
    let u = units.trim().to_ascii_uppercase();
    u == "HZ" || u == "HERTZ" || u == "1/S"
}

fn split_csv_list(val: &str) -> Vec<String> {
    val.split(',').map(|s| s.trim().to_string()).collect()
}

fn split_csv_f64(val: &str) -> Vec<Option<f64>> {
    val.split(',')
        .map(|s| {
            let t = s.trim();
            if t.is_empty() {
                None
            } else {
                t.parse::<f64>().ok().filter(|v| v.is_finite())
            }
        })
        .collect()
}

/// Token decoded from an ASDF line.
#[derive(Debug, Clone, Copy, PartialEq)]
enum AsdfToken {
    Absolute(f64),
    Diff(f64),
    Dup(usize),
}

/// Parse an ASCII numeric prefix starting at `bytes[*pos]`.
/// Handles AFFN/PAC signed floats and scientific notation (`1.5E-03`, `1e+5`) while avoiding
/// consuming SQZ pseudo-digits (`E`/`e` = `+5`/`-5`) when `allow_unsigned_exp` is `false`.
fn parse_ascii_number(
    bytes: &[u8],
    pos: &mut usize,
    allow_unsigned_exp: bool,
) -> Result<f64, SpectraIoError> {
    let start = *pos;
    if *pos < bytes.len() && (bytes[*pos] == b'+' || bytes[*pos] == b'-') {
        *pos += 1;
    }
    let mut saw_digit = false;
    let mut saw_dot = false;
    while *pos < bytes.len() {
        let b = bytes[*pos];
        if b.is_ascii_digit() {
            saw_digit = true;
            *pos += 1;
        } else if b == b'.' && !saw_dot {
            saw_dot = true;
            *pos += 1;
        } else {
            break;
        }
    }
    if !saw_digit {
        return Err(jcamp_err(format!("malformed numeric token at byte offset {start}")));
    }
    // Check for scientific notation exponent:
    // 1. Explicitly signed `[Ee][+-][0-9]+` (e.g. `1.5E-03`, `1e+5`) is always an exponent.
    // 2. Unsigned `[Ee][0-9]+` is only allowed when `allow_unsigned_exp` is true; in ASDF
    //    `XYDATA`, `'E'`/`'e'` are SQZ pseudo-digits (`+5`/`-5`), so packed tokens like
    //    `100e50` or `10.0E50+20` must not be misparsed as scientific notation.
    if *pos < bytes.len() && (bytes[*pos] == b'e' || bytes[*pos] == b'E') {
        let next = bytes.get(*pos + 1).copied();
        let next2 = bytes.get(*pos + 2).copied();
        let has_signed_exp =
            matches!(next, Some(b'+' | b'-')) && next2.is_some_and(|c| c.is_ascii_digit());
        if has_signed_exp {
            *pos += 2; // consume 'e'/'E' and '+'/'-'
            while *pos < bytes.len() && bytes[*pos].is_ascii_digit() {
                *pos += 1;
            }
        } else if allow_unsigned_exp && next.is_some_and(|c| c.is_ascii_digit()) {
            let mut exp_end = *pos + 1;
            while exp_end < bytes.len() && bytes[exp_end].is_ascii_digit() {
                exp_end += 1;
            }
            let after_exp = bytes.get(exp_end).copied();
            let followed_by_delim = match after_exp {
                None => start > 0,
                Some(b) => b.is_ascii_whitespace() || matches!(b, b',' | b';' | b'+' | b'-'),
            };
            if followed_by_delim {
                *pos = exp_end;
            }
        }
    }
    let slice = std::str::from_utf8(&bytes[start..*pos])
        .map_err(|_| jcamp_err("non-UTF8 numeric token in JCAMP-DX data"))?;
    let val = slice
        .parse::<f64>()
        .map_err(|_| jcamp_err(format!("invalid float literal {slice:?}")))?;
    if !val.is_finite() {
        return Err(jcamp_err(format!("non-finite float literal {slice:?}")));
    }
    Ok(val)
}

/// Parse a pseudo-digit token (`SQZ` or `DIF`) given its sign (`+1.0` or `-1.0`) and leading digit.
fn parse_pseudo_signed(
    bytes: &[u8],
    pos: &mut usize,
    sign: f64,
    first_digit: u8,
) -> Result<f64, SpectraIoError> {
    *pos += 1; // consume pseudo-digit character
    let mut buf = String::with_capacity(24);
    if sign < 0.0 {
        buf.push('-');
    }
    buf.push(char::from(b'0' + first_digit));
    let mut saw_dot = false;
    while *pos < bytes.len() {
        let b = bytes[*pos];
        if b.is_ascii_digit() {
            if buf.len() >= 48 {
                return Err(jcamp_err("ASDF numeric token exceeds maximum digit length"));
            }
            buf.push(char::from(b));
            *pos += 1;
        } else if b == b'.' && !saw_dot {
            saw_dot = true;
            buf.push('.');
            *pos += 1;
        } else {
            break;
        }
    }
    let val = buf
        .parse::<f64>()
        .map_err(|_| jcamp_err(format!("invalid ASDF number {buf:?}")))?;
    if !val.is_finite() {
        return Err(jcamp_err(format!("non-finite ASDF number {buf:?}")));
    }
    Ok(val)
}

/// Parse a `DUP` repeat count (`S`..`Z` = 1..8, `s` = 9, followed by optional ASCII digits).
fn parse_dup_count(bytes: &[u8], pos: &mut usize, first_digit: usize) -> Result<usize, SpectraIoError> {
    *pos += 1; // consume DUP character
    let mut count = first_digit;
    while *pos < bytes.len() && bytes[*pos].is_ascii_digit() {
        let d = usize::from(bytes[*pos] - b'0');
        count = count
            .checked_mul(10)
            .and_then(|c| c.checked_add(d))
            .ok_or_else(|| jcamp_err("DUP repeat count overflow"))?;
        if count > MAX_SPECTRUM_POINTS + 1 {
            return Err(jcamp_err(format!(
                "DUP repeat count {count} exceeds maximum spectrum points ({MAX_SPECTRUM_POINTS})"
            )));
        }
        *pos += 1;
    }
    if count == 0 {
        return Err(jcamp_err("invalid DUP repeat count 0"));
    }
    Ok(count)
}

/// Tokenize one `XYDATA` / `DATA TABLE` line into ASDF tokens (first token is `X`, rest are `Y`).
fn tokenize_asdf_line(line: &str) -> Result<Vec<AsdfToken>, SpectraIoError> {
    let clean = strip_jcamp_comment(line).trim();
    if clean.is_empty() {
        return Ok(Vec::new());
    }
    let bytes = clean.as_bytes();
    let mut pos = 0usize;
    let mut tokens = Vec::new();
    while pos < bytes.len() {
        let b = bytes[pos];
        if b.is_ascii_whitespace() || b == b',' || b == b';' {
            pos += 1;
            continue;
        }
        let tok = match b {
            b'0'..=b'9' | b'+' | b'-' | b'.' => {
                AsdfToken::Absolute(parse_ascii_number(bytes, &mut pos, false)?)
            }
            // SQZ positive: '@' = +0, 'A'..='I' = +1..=+9
            b'@' => AsdfToken::Absolute(parse_pseudo_signed(bytes, &mut pos, 1.0, 0)?),
            b'A'..=b'I' => {
                AsdfToken::Absolute(parse_pseudo_signed(bytes, &mut pos, 1.0, b - b'A' + 1)?)
            }
            // SQZ negative: 'a'..='i' = -1..=-9
            b'a'..=b'i' => {
                AsdfToken::Absolute(parse_pseudo_signed(bytes, &mut pos, -1.0, b - b'a' + 1)?)
            }
            // DIF zero/positive: '%' = 0, 'J'..='R' = +1..=+9
            b'%' => AsdfToken::Diff(parse_pseudo_signed(bytes, &mut pos, 1.0, 0)?),
            b'J'..=b'R' => {
                AsdfToken::Diff(parse_pseudo_signed(bytes, &mut pos, 1.0, b - b'J' + 1)?)
            }
            // DIF negative: 'j'..='r' = -1..=-9
            b'j'..=b'r' => {
                AsdfToken::Diff(parse_pseudo_signed(bytes, &mut pos, -1.0, b - b'j' + 1)?)
            }
            // DUP: 'S'..='Z' = 1..8, 's' = 9
            b'S'..=b'Z' => {
                AsdfToken::Dup(parse_dup_count(bytes, &mut pos, usize::from(b - b'S' + 1))?)
            }
            b's' => AsdfToken::Dup(parse_dup_count(bytes, &mut pos, 9)?),
            other => {
                return Err(jcamp_err(format!(
                    "unexpected character '{}' (0x{other:02x}) in ASDF data line",
                    char::from(other)
                )));
            }
        };
        tokens.push(tok);
    }
    Ok(tokens)
}

/// Stateful decoder for an `(X++(Y..Y))` block (maintains DIF checkpoint state across lines).
#[derive(Debug, Default)]
struct XyDataDecoder {
    ys_unscaled: Vec<f64>,
    first_line_x: Option<f64>,
    second_line_x: Option<f64>,
    first_line_y_count: usize,
    first_line_had_dif: bool,
    last_line_x: Option<f64>,
    expect_dif_checkpoint: bool,
    prev_last_y: f64,
}

impl XyDataDecoder {
    fn inferred_delta_x(&self, x_factor: f64) -> Option<f64> {
        let x1 = self.first_line_x?;
        let x2 = self.second_line_x?;
        let span = if self.first_line_had_dif {
            self.first_line_y_count.saturating_sub(1)
        } else {
            self.first_line_y_count
        };
        if span == 0 {
            return None;
        }
        let dx = ((x2 - x1) * x_factor) / (span as f64);
        dx.is_finite().then_some(dx)
    }

    fn feed_line(&mut self, line: &str, line_no: usize) -> Result<(), SpectraIoError> {
        let tokens = tokenize_asdf_line(line)?;
        if tokens.is_empty() {
            return Ok(());
        }
        let x_val = match tokens[0] {
            AsdfToken::Absolute(v) => v,
            _ => {
                return Err(jcamp_err(format!(
                    "line {line_no}: expected absolute X coordinate at start of XYDATA line"
                )));
            }
        };
        let is_first_line = self.first_line_x.is_none();
        let start_y_len = self.ys_unscaled.len();
        if is_first_line {
            self.first_line_x = Some(x_val);
        } else if self.second_line_x.is_none() {
            self.second_line_x = Some(x_val);
        }
        self.last_line_x = Some(x_val);

        if tokens.len() < 2 {
            return Err(jcamp_err(format!(
                "line {line_no}: XYDATA line has X coordinate without Y values"
            )));
        }

        let mut current_y: Option<f64> = None;
        let mut last_diff: Option<f64> = None;

        for (idx, &tok) in tokens[1..].iter().enumerate() {
            match tok {
                AsdfToken::Absolute(v) => {
                    if idx == 0 && self.expect_dif_checkpoint {
                        let tol = 1e-6 * self.prev_last_y.abs().max(1.0);
                        if (v - self.prev_last_y).abs() > tol {
                            return Err(jcamp_err(format!(
                                "line {line_no}: DIF checkpoint mismatch (expected {}, got {v})",
                                self.prev_last_y
                            )));
                        }
                        // Checkpoint validated: reset running value without duplicating the point.
                        current_y = Some(v);
                        last_diff = None;
                        self.expect_dif_checkpoint = false;
                    } else {
                        if self.ys_unscaled.len() >= MAX_SPECTRUM_POINTS {
                            return Err(jcamp_err(format!(
                                "spectrum exceeds maximum allowed points ({MAX_SPECTRUM_POINTS})"
                            )));
                        }
                        self.ys_unscaled.push(v);
                        current_y = Some(v);
                        last_diff = None;
                    }
                }
                AsdfToken::Diff(d) => {
                    let prev = current_y.ok_or_else(|| {
                        jcamp_err(format!(
                            "line {line_no}: DIF token appeared before any initial Y value"
                        ))
                    })?;
                    let next = prev + d;
                    if !next.is_finite() {
                        return Err(jcamp_err(format!(
                            "line {line_no}: non-finite value produced by DIF accumulation"
                        )));
                    }
                    if self.ys_unscaled.len() >= MAX_SPECTRUM_POINTS {
                        return Err(jcamp_err(format!(
                            "spectrum exceeds maximum allowed points ({MAX_SPECTRUM_POINTS})"
                        )));
                    }
                    self.ys_unscaled.push(next);
                    current_y = Some(next);
                    last_diff = Some(d);
                }
                AsdfToken::Dup(count) => {
                    let extra = count - 1;
                    if self.ys_unscaled.len().saturating_add(extra) > MAX_SPECTRUM_POINTS {
                        return Err(jcamp_err(format!(
                            "DUP expansion exceeds maximum allowed points ({MAX_SPECTRUM_POINTS})"
                        )));
                    }
                    if let Some(d) = last_diff {
                        let mut cur = current_y.ok_or_else(|| {
                            jcamp_err(format!("line {line_no}: DUP after DIF without current Y"))
                        })?;
                        for _ in 0..extra {
                            cur += d;
                            if !cur.is_finite() {
                                return Err(jcamp_err(format!(
                                    "line {line_no}: non-finite value produced by DIFDUP"
                                )));
                            }
                            self.ys_unscaled.push(cur);
                        }
                        current_y = Some(cur);
                    } else if let Some(val) = current_y {
                        for _ in 0..extra {
                            self.ys_unscaled.push(val);
                        }
                    } else {
                        return Err(jcamp_err(format!(
                            "line {line_no}: DUP token appeared before any Y value"
                        )));
                    }
                }
            }
        }

        if is_first_line {
            self.first_line_y_count = self.ys_unscaled.len().saturating_sub(start_y_len);
            self.first_line_had_dif = last_diff.is_some();
        }
        // A line repeats the last value of the one before only if that ended in a difference.
        if last_diff.is_some() {
            self.expect_dif_checkpoint = true;
            if let Some(last) = current_y {
                self.prev_last_y = last;
            }
        } else {
            self.expect_dif_checkpoint = false;
        }
        Ok(())
    }
}

/// Parse one line of `##XYPOINTS=(XY..XY)` or `##PEAK TABLE=(XY..XY)`.
fn parse_xy_pairs_line(
    line: &str,
    line_no: usize,
    xs: &mut Vec<f64>,
    ys: &mut Vec<f64>,
) -> Result<(), SpectraIoError> {
    let clean = strip_jcamp_comment(line).trim();
    if clean.is_empty() {
        return Ok(());
    }

    // Split multiple pairs on `;` first if present (common in PEAK TABLE / XYPOINTS).
    if clean.contains(';') {
        for segment in clean.split(';') {
            let seg = segment.trim().trim_matches(|c| c == '(' || c == ')').trim();
            if seg.is_empty() {
                continue;
            }
            parse_single_or_multi_xy(seg, line_no, xs, ys)?;
        }
        return Ok(());
    }

    // Handle parenthesized pairs like `(7.26, 100.0) (3.50, 50.0)`.
    if clean.starts_with('(') && clean.ends_with(')') && clean.matches('(').count() == clean.matches(')').count() {
        let mut rest = clean;
        while let Some(open) = rest.find('(') {
            let after_open = &rest[open + 1..];
            let Some(close) = after_open.find(')') else {
                return Err(jcamp_err(format!("line {line_no}: unclosed '(' in XY pair")));
            };
            let inner = after_open[..close].trim();
            if !inner.is_empty() {
                parse_pair_segment(inner, line_no, xs, ys)?;
            }
            rest = &after_open[close + 1..];
        }
        return Ok(());
    }

    parse_single_or_multi_xy(clean, line_no, xs, ys)
}

fn parse_pair_segment(
    seg: &str,
    line_no: usize,
    xs: &mut Vec<f64>,
    ys: &mut Vec<f64>,
) -> Result<(), SpectraIoError> {
    let parts: Vec<&str> = if seg.contains(',') {
        seg.split(',').map(str::trim).filter(|s| !s.is_empty()).collect()
    } else {
        seg.split_whitespace().collect()
    };
    if parts.len() < 2 {
        return Err(jcamp_err(format!("line {line_no}: expected (X, Y) pair, got {seg:?}")));
    }
    let x = parse_finite_f64(parts[0], "X")?;
    let y = parse_finite_f64(parts[1], "Y")?;
    if xs.len() >= MAX_SPECTRUM_POINTS {
        return Err(jcamp_err(format!(
            "spectrum exceeds maximum allowed points ({MAX_SPECTRUM_POINTS})"
        )));
    }
    xs.push(x);
    ys.push(y);
    Ok(())
}

fn parse_single_or_multi_xy(
    seg: &str,
    line_no: usize,
    xs: &mut Vec<f64>,
    ys: &mut Vec<f64>,
) -> Result<(), SpectraIoError> {
    // Tokenize on commas and whitespace.
    let mut nums = Vec::new();
    for raw_tok in seg.split(|c: char| c.is_whitespace() || c == ',') {
        let t = raw_tok.trim();
        if t.is_empty() {
            continue;
        }
        // Allow trailing non-numeric peak multiplicity/assignment text in PEAK TABLE rows
        // ONLY after at least one complete (X, Y) pair on this segment.
        match t.parse::<f64>() {
            Ok(v) if v.is_finite() => nums.push(v),
            Ok(_) => {
                return Err(jcamp_err(format!(
                    "line {line_no}: non-finite number {t:?} in XY pair"
                )));
            }
            Err(_) => {
                if nums.len() == 2 {
                    break;
                }
                return Err(jcamp_err(format!(
                    "line {line_no}: invalid numeric value {t:?} in XY pair"
                )));
            }
        }
    }
    if nums.is_empty() {
        return Ok(());
    }
    if nums.len() % 2 != 0 {
        return Err(jcamp_err(format!(
            "line {line_no}: odd number of numeric entries ({}) in XYPOINTS/PEAK TABLE",
            nums.len()
        )));
    }
    for &[x, y] in nums.as_chunks::<2>().0 {
        if xs.len() >= MAX_SPECTRUM_POINTS {
            return Err(jcamp_err(format!(
                "spectrum exceeds maximum allowed points ({MAX_SPECTRUM_POINTS})"
            )));
        }
        xs.push(x);
        ys.push(y);
    }
    Ok(())
}

#[derive(Debug, Default)]
struct NtuplesMeta {
    active: bool,
    var_names: Vec<String>,
    symbols: Vec<String>,
    units: Vec<String>,
    first: Vec<Option<f64>>,
    last: Vec<Option<f64>>,
    factor: Vec<Option<f64>>,
    // Per-page overrides
    page_num: Option<usize>,
    page_first: Vec<Option<f64>>,
    page_last: Vec<Option<f64>>,
    page_factor: Vec<Option<f64>>,
}

impl NtuplesMeta {
    fn find_symbol(&self, sym: &str) -> Option<usize> {
        self.symbols.iter().position(|s| s.eq_ignore_ascii_case(sym))
    }

    fn first_for(&self, idx: usize) -> Option<f64> {
        self.page_first
            .get(idx)
            .copied()
            .flatten()
            .or_else(|| self.first.get(idx).copied().flatten())
    }

    fn last_for(&self, idx: usize) -> Option<f64> {
        self.page_last
            .get(idx)
            .copied()
            .flatten()
            .or_else(|| self.last.get(idx).copied().flatten())
    }

    fn factor_for(&self, idx: usize) -> Option<f64> {
        self.page_factor
            .get(idx)
            .copied()
            .flatten()
            .or_else(|| self.factor.get(idx).copied().flatten())
    }

    fn units_for(&self, idx: usize) -> Option<&str> {
        self.units.get(idx).map(String::as_str).filter(|s| !s.is_empty())
    }

    fn var_name_for(&self, idx: usize) -> Option<&str> {
        self.var_names.get(idx).map(String::as_str)
    }
}

#[derive(Debug)]
enum ActiveSection {
    None,
    XyData {
        decoder: XyDataDecoder,
        target: TableTarget,
        x_units: String,
        first_x: Option<f64>,
        last_x: Option<f64>,
        x_factor: f64,
        y_factor: f64,
    },
    XyPoints {
        xs: Vec<f64>,
        ys: Vec<f64>,
        x_units: String,
        x_factor: f64,
        y_factor: f64,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum TableTarget {
    Real,
    Imag,
}

/// Extract `(x_sym, y_sym)` from a descriptor like `(X++(R..R))`, `(X++(Y..Y))`, `(T++(I..I)), PROFILE`.
fn parse_xydata_descriptor(val: &str) -> Option<(String, String)> {
    let head = val.split(',').next()?.trim();
    let inner = head.strip_prefix('(')?.strip_suffix(')')?.trim();
    let (lhs, rhs) = inner.split_once("++")?;
    let x_sym = lhs.trim().to_string();
    let y_inner = rhs.trim().strip_prefix('(')?.strip_suffix(')')?.trim();
    let y_sym = y_inner.split("..").next()?.trim().to_string();
    if x_sym.is_empty() || y_sym.is_empty() {
        return None;
    }
    Some((x_sym, y_sym))
}

fn parse_page_number(val: &str) -> Option<usize> {
    let clean = strip_jcamp_comment(val).trim();
    if let Some((_, rhs)) = clean.split_once('=') {
        rhs.trim().parse::<usize>().ok()
    } else {
        clean.parse::<usize>().ok()
    }
}

#[allow(clippy::too_many_arguments)]
fn build_uniform_axis(
    n: usize,
    first_x: Option<f64>,
    last_x: Option<f64>,
    delta_x: Option<f64>,
    inferred_delta_x: Option<f64>,
    first_line_x: Option<f64>,
    last_line_x: Option<f64>,
    x_factor: f64,
) -> Result<Vec<f64>, SpectraIoError> {
    if n == 0 {
        return Err(jcamp_err("empty XYDATA spectrum"));
    }
    let fx = first_x.or_else(|| first_line_x.map(|v| v * x_factor));
    let effective_dx = delta_x.or(inferred_delta_x);
    let lx = last_x.or_else(|| {
        if let (Some(f), Some(dx)) = (fx, effective_dx) {
            Some(f + dx * (n.saturating_sub(1) as f64))
        } else {
            last_line_x.map(|v| v * x_factor)
        }
    });
    let start = fx.ok_or_else(|| jcamp_err("FIRSTX"))?;
    if !start.is_finite() {
        return Err(jcamp_err("non-finite FIRSTX"));
    }
    if n == 1 {
        return Ok(vec![start]);
    }
    let end = lx.ok_or_else(|| jcamp_err("LASTX"))?;
    if !end.is_finite() {
        return Err(jcamp_err("non-finite LASTX"));
    }
    let step = (end - start) / ((n - 1) as f64);
    if !step.is_finite() || step == 0.0 {
        return Err(jcamp_err(
            "degenerate zero-span X axis (FIRSTX equals LASTX for multi-point spectrum)",
        ));
    }
    let mut axis = Vec::with_capacity(n);
    for i in 0..n {
        let v = start + (i as f64) * step;
        if !v.is_finite() {
            return Err(jcamp_err("non-finite X axis coordinate"));
        }
        axis.push(v);
    }
    Ok(axis)
}

/// Parse `##.SHIFT REFERENCE= <mode>, <ref_name>, <ref_point>, <ref_ppm>` into
/// `(ref_point_1based, ref_ppm)`.
fn parse_shift_reference(val: &str) -> Option<(f64, f64)> {
    let parts: Vec<&str> = val.split(',').map(str::trim).collect();
    if parts.len() < 4 {
        return None;
    }
    let ref_point = parts[2].parse::<f64>().ok().filter(|v| v.is_finite())?;
    let ref_ppm = parts[3].parse::<f64>().ok().filter(|v| v.is_finite())?;
    Some((ref_point, ref_ppm))
}

fn convert_axis_units(
    axis: &mut [f64],
    x_units: &str,
    observe_freq_mhz: f64,
    shift_reference: Option<(f64, f64)>,
    dollar_offset_ppm: Option<f64>,
) -> Result<(), SpectraIoError> {
    if is_hz_units(x_units) {
        if !(observe_freq_mhz.is_finite() && observe_freq_mhz > 0.0) {
            return Err(jcamp_err(
                "OBSERVE FREQUENCY must be positive and finite to convert XUNITS=HZ to PPM",
            ));
        }
        for x in axis.iter_mut() {
            *x /= observe_freq_mhz;
        }
        if !axis.is_empty() {
            if let Some((ref_point, ref_ppm)) = shift_reference {
                let n = axis.len();
                let ref_idx = if ref_point >= 1.0 { ref_point - 1.0 } else { 0.0 };
                let raw_ppm_at_ref = if n == 1 {
                    axis[0]
                } else if ref_idx >= 0.0 && ref_idx <= (n - 1) as f64 {
                    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                    let lo = ref_idx.floor() as usize;
                    let hi = (lo + 1).min(n - 1);
                    let frac = ref_idx - lo as f64;
                    axis[lo] + frac * (axis[hi] - axis[lo])
                } else {
                    let step = (axis[n - 1] - axis[0]) / (n - 1) as f64;
                    axis[0] + ref_idx * step
                };
                let delta = ref_ppm - raw_ppm_at_ref;
                if delta.is_finite() {
                    for x in axis.iter_mut() {
                        *x += delta;
                    }
                }
            } else if let Some(offset_ppm) = dollar_offset_ppm {
                let high_edge = axis[0].max(axis[axis.len() - 1]);
                let delta = offset_ppm - high_edge;
                if delta.is_finite() {
                    for x in axis.iter_mut() {
                        *x += delta;
                    }
                }
            }
        }
    }
    Ok(())
}

#[derive(Debug, Default)]
struct LinkDefaults {
    title: String,
    nucleus: String,
    solvent: Option<String>,
    observe_freq_mhz: Option<f64>,
    fallback_freq_mhz: Option<f64>,
}

struct BlockState {
    title: String,
    datatype: String,
    num_dim: Option<usize>,
    nucleus: String,
    solvent: Option<String>,
    observe_freq_mhz: Option<f64>,
    fallback_freq_mhz: Option<f64>,
    x_units: String,
    first_x: Option<f64>,
    last_x: Option<f64>,
    delta_x: Option<f64>,
    x_factor: f64,
    y_factor: f64,
    npoints_decl: Option<usize>,
    shift_reference: Option<(f64, f64)>,
    dollar_offset_ppm: Option<f64>,
    ntuples: NtuplesMeta,
    section: ActiveSection,
    out_axis: Option<Vec<f64>>,
    out_x_units: String,
    out_real: Option<Vec<f64>>,
    out_imag: Option<Vec<f64>>,
}

impl BlockState {
    fn new(defaults: &LinkDefaults) -> Self {
        Self {
            title: defaults.title.clone(),
            datatype: String::new(),
            num_dim: None,
            nucleus: defaults.nucleus.clone(),
            solvent: defaults.solvent.clone(),
            observe_freq_mhz: defaults.observe_freq_mhz,
            fallback_freq_mhz: defaults.fallback_freq_mhz,
            x_units: String::new(),
            first_x: None,
            last_x: None,
            delta_x: None,
            x_factor: 1.0,
            y_factor: 1.0,
            npoints_decl: None,
            shift_reference: None,
            dollar_offset_ppm: None,
            ntuples: NtuplesMeta::default(),
            section: ActiveSection::None,
            out_axis: None,
            out_x_units: String::new(),
            out_real: None,
            out_imag: None,
        }
    }

    /// Whether this block says that its data has more than one dimension.
    fn is_multi_dimensional(&self) -> bool {
        self.num_dim.map_or_else(
            || self.datatype.to_ascii_uppercase().starts_with("ND NMR"),
            |n| n > 1,
        )
    }

    fn flush_section(&mut self) -> Result<(), SpectraIoError> {
        let taken = std::mem::replace(&mut self.section, ActiveSection::None);
        match taken {
            ActiveSection::None => Ok(()),
            ActiveSection::XyData {
                decoder,
                target,
                x_units: sec_units,
                first_x: sec_fx,
                last_x: sec_lx,
                x_factor: sec_xf,
                y_factor: sec_yf,
            } => {
                if decoder.ys_unscaled.is_empty() {
                    return Err(jcamp_err("XYDATA section contained no Y points"));
                }
                if !sec_yf.is_finite() {
                    return Err(jcamp_err("non-finite YFACTOR"));
                }
                let mut scaled = Vec::with_capacity(decoder.ys_unscaled.len());
                for &v in &decoder.ys_unscaled {
                    let sv = v * sec_yf;
                    if !sv.is_finite() {
                        return Err(jcamp_err("non-finite scaled Y intensity"));
                    }
                    scaled.push(sv);
                }
                match target {
                    TableTarget::Real => {
                        let axis = build_uniform_axis(
                            scaled.len(),
                            sec_fx,
                            sec_lx,
                            self.delta_x,
                            decoder.inferred_delta_x(sec_xf),
                            decoder.first_line_x,
                            decoder.last_line_x,
                            sec_xf,
                        )?;
                        self.out_axis = Some(axis);
                        self.out_x_units = sec_units;
                        self.out_real = Some(scaled);
                    }
                    TableTarget::Imag => {
                        self.out_imag = Some(scaled);
                    }
                }
                Ok(())
            }
            ActiveSection::XyPoints {
                xs,
                ys,
                x_units: sec_units,
                x_factor: sec_xf,
                y_factor: sec_yf,
            } => {
                if xs.is_empty() || ys.is_empty() {
                    return Err(jcamp_err("XYPOINTS/PEAK TABLE section contained no points"));
                }
                let mut axis = Vec::with_capacity(xs.len());
                let mut real = Vec::with_capacity(ys.len());
                for (&x, &y) in xs.iter().zip(ys.iter()) {
                    let sx = x * sec_xf;
                    let sy = y * sec_yf;
                    if !sx.is_finite() || !sy.is_finite() {
                        return Err(jcamp_err("non-finite scaled XYPOINTS value"));
                    }
                    axis.push(sx);
                    real.push(sy);
                }
                self.out_axis = Some(axis);
                self.out_x_units = sec_units;
                self.out_real = Some(real);
                Ok(())
            }
        }
    }

    fn finalize(mut self, sha256: &str) -> Result<(JcampSpectrum1D, bool), SpectraIoError> {
        let real = self
            .out_real
            .take()
            .ok_or_else(|| jcamp_err("no XYDATA, NTUPLES, XYPOINTS, or PEAK TABLE data found"))?;
        let mut ppm_axis = self
            .out_axis
            .take()
            .ok_or_else(|| jcamp_err("missing X axis data"))?;
        if ppm_axis.len() != real.len() || real.is_empty() {
            return Err(jcamp_err("mismatched or empty X/Y arrays"));
        }
        if let Some(ref im) = self.out_imag
            && im.len() != real.len()
        {
            return Err(jcamp_err(format!(
                "IMAG page length ({}) does not match REAL page length ({})",
                im.len(),
                real.len()
            )));
        }
        if let Some(n_decl) = self.npoints_decl
            && n_decl == 0
        {
            return Err(jcamp_err("NPOINTS is 0"));
        }

        let freq_mhz = self.observe_freq_mhz.or(self.fallback_freq_mhz).unwrap_or(0.0);
        convert_axis_units(
            &mut ppm_axis,
            &self.out_x_units,
            freq_mhz,
            self.shift_reference,
            self.dollar_offset_ppm,
        )?;

        let dt_upper = self.datatype.to_ascii_uppercase();
        let units_upper = self.out_x_units.trim().to_ascii_uppercase();
        let is_fid = dt_upper.contains("FID")
            || matches!(units_upper.as_str(), "SECONDS" | "SECOND" | "SEC" | "S");
        let is_peak_table = dt_upper.contains("PEAK TABLE");

        let spec = JcampSpectrum1D {
            title: self.title,
            nucleus: self.nucleus,
            solvent: self.solvent,
            observe_freq_mhz: freq_mhz,
            ppm_axis,
            real,
            imag: self.out_imag,
            is_fid,
            sha256: sha256.to_string(),
        };
        Ok((spec, is_peak_table))
    }
}

#[allow(clippy::too_many_lines)]
fn parse_jcamp_1d_with_hash(text: &str, sha256: String) -> Result<JcampSpectrum1D, SpectraIoError> {
    let mut is_link = false;
    let mut link_defaults = LinkDefaults::default();
    let mut blk = BlockState::new(&link_defaults);
    let mut saved_peak_table: Option<JcampSpectrum1D> = None;
    let mut saved_fid: Option<JcampSpectrum1D> = None;
    let mut saw_multi_dimensional = false;

    for (line_idx, raw_line) in text.lines().enumerate() {
        let line_no = line_idx + 1;
        let line = raw_line.trim_end_matches('\r');

        if let Some(rest) = line.strip_prefix("##") {
            // Any new LDR terminates an active data section.
            blk.flush_section()?;

            let Some(eq) = rest.find('=') else {
                continue;
            };
            let key = normalize_ldr_key(&rest[..eq]);
            let val_raw = strip_jcamp_comment(&rest[eq + 1..]).trim();

            // Each page of 2D data would look like a 1D spectrum of its own.
            if matches!(
                key.as_str(),
                "NPOINTS" | "DATATABLE" | "XYDATA" | "XYPOINTS" | "PEAKTABLE"
            ) && blk.is_multi_dimensional()
            {
                saw_multi_dimensional = true;
                continue;
            }

            match key.as_str() {
                "TITLE" => {
                    if blk.title.is_empty() || !val_raw.is_empty() {
                        blk.title = strip_brackets(val_raw);
                    }
                }
                "DATATYPE" => {
                    let dt = strip_brackets(val_raw);
                    if dt.eq_ignore_ascii_case("LINK") {
                        is_link = true;
                        link_defaults = LinkDefaults {
                            title: blk.title.clone(),
                            nucleus: blk.nucleus.clone(),
                            solvent: blk.solvent.clone(),
                            observe_freq_mhz: blk.observe_freq_mhz,
                            fallback_freq_mhz: blk.fallback_freq_mhz,
                        };
                    }
                    if !dt.eq_ignore_ascii_case("LINK") || blk.datatype.is_empty() {
                        blk.datatype = dt;
                    }
                }
                "NUMDIM" => {
                    blk.num_dim = val_raw.parse().ok();
                }
                "BLOCKS" => {
                    if let Ok(n) = val_raw.trim().parse::<usize>()
                        && n > 1
                    {
                        is_link = true;
                    }
                }
                "OBSERVEFREQUENCY" => {
                    let f = parse_finite_f64(val_raw, "OBSERVE FREQUENCY")?;
                    if f <= 0.0 {
                        return Err(jcamp_err(format!(
                            "OBSERVE FREQUENCY must be > 0 (got {f})"
                        )));
                    }
                    blk.observe_freq_mhz = Some(f);
                }
                "$SFO1" | "$SF" | "$BF1" => {
                    if let Ok(f) = parse_finite_f64(val_raw, &key)
                        && f > 0.0
                        && blk.fallback_freq_mhz.is_none()
                    {
                        blk.fallback_freq_mhz = Some(f);
                    }
                }
                "SHIFTREFERENCE" => {
                    if let Some(sr) = parse_shift_reference(val_raw) {
                        blk.shift_reference = Some(sr);
                    }
                }
                "$OFFSET" => {
                    if let Ok(off) = parse_finite_f64(val_raw, "$OFFSET") {
                        blk.dollar_offset_ppm = Some(off);
                    }
                }
                "OBSERVENUCLEUS" => {
                    let n = normalize_jcamp_nucleus(val_raw);
                    if !n.is_empty() {
                        blk.nucleus = n;
                    }
                }
                "$NUC1" => {
                    if blk.nucleus.is_empty() {
                        blk.nucleus = normalize_jcamp_nucleus(val_raw);
                    }
                }
                "SOLVENTNAME" | "$SOLVENT" => {
                    let s = strip_brackets(val_raw).trim().to_string();
                    if !s.is_empty() {
                        blk.solvent = Some(s);
                    }
                }
                "XUNITS" => {
                    blk.x_units = strip_brackets(val_raw);
                }
                "FIRSTX" => {
                    blk.first_x = Some(parse_finite_f64(val_raw, "FIRSTX")?);
                }
                "LASTX" => {
                    blk.last_x = Some(parse_finite_f64(val_raw, "LASTX")?);
                }
                "DELTAX" => {
                    blk.delta_x = Some(parse_finite_f64(val_raw, "DELTAX")?);
                }
                "XFACTOR" => {
                    let xf = parse_finite_f64(val_raw, "XFACTOR")?;
                    if xf == 0.0 {
                        return Err(jcamp_err("XFACTOR must be non-zero"));
                    }
                    blk.x_factor = xf;
                }
                "YFACTOR" => {
                    let yf = parse_finite_f64(val_raw, "YFACTOR")?;
                    if yf == 0.0 {
                        return Err(jcamp_err("YFACTOR must be non-zero"));
                    }
                    blk.y_factor = yf;
                }
                "NPOINTS" => {
                    let n = val_raw
                        .trim()
                        .parse::<usize>()
                        .map_err(|_| jcamp_err(format!("invalid NPOINTS: {val_raw:?}")))?;
                    if n == 0 {
                        return Err(jcamp_err("NPOINTS must be >= 1"));
                    }
                    if n > MAX_SPECTRUM_POINTS {
                        return Err(jcamp_err(format!(
                            "NPOINTS {n} exceeds maximum allowed points ({MAX_SPECTRUM_POINTS})"
                        )));
                    }
                    blk.npoints_decl = Some(n);
                }
                "NTUPLES" => {
                    blk.ntuples = NtuplesMeta { active: true, ..NtuplesMeta::default() };
                    if (blk.datatype.is_empty() || blk.datatype.eq_ignore_ascii_case("LINK"))
                        && !val_raw.is_empty()
                    {
                        blk.datatype = val_raw.to_string();
                    }
                }
                "ENDNTUPLES" => {
                    blk.ntuples.active = false;
                }
                "VARNAME" if blk.ntuples.active => {
                    blk.ntuples.var_names = split_csv_list(val_raw);
                }
                "SYMBOL" if blk.ntuples.active => {
                    blk.ntuples.symbols = split_csv_list(val_raw);
                }
                "UNITS" if blk.ntuples.active => {
                    blk.ntuples.units = split_csv_list(val_raw);
                }
                "FIRST" if blk.ntuples.active => {
                    if blk.ntuples.page_num.is_some() {
                        blk.ntuples.page_first = split_csv_f64(val_raw);
                    } else {
                        blk.ntuples.first = split_csv_f64(val_raw);
                    }
                }
                "LAST" if blk.ntuples.active => {
                    if blk.ntuples.page_num.is_some() {
                        blk.ntuples.page_last = split_csv_f64(val_raw);
                    } else {
                        blk.ntuples.last = split_csv_f64(val_raw);
                    }
                }
                "FACTOR" if blk.ntuples.active => {
                    if blk.ntuples.page_num.is_some() {
                        blk.ntuples.page_factor = split_csv_f64(val_raw);
                    } else {
                        blk.ntuples.factor = split_csv_f64(val_raw);
                    }
                }
                "PAGE" if blk.ntuples.active => {
                    blk.ntuples.page_num = parse_page_number(val_raw).or(Some(1));
                    blk.ntuples.page_first.clear();
                    blk.ntuples.page_last.clear();
                    blk.ntuples.page_factor.clear();
                }
                "DATATABLE" if blk.ntuples.active => {
                    if let Some((x_sym, y_sym)) = parse_xydata_descriptor(val_raw) {
                        let x_idx = blk.ntuples.find_symbol(&x_sym).unwrap_or(0);
                        let y_idx = blk.ntuples.find_symbol(&y_sym).unwrap_or(1);
                        let y_var_name = blk.ntuples.var_name_for(y_idx).unwrap_or("");
                        let y_is_imag_name = y_var_name.to_ascii_uppercase().contains("IMAG");
                        let has_r_symbol = blk
                            .ntuples
                            .symbols
                            .iter()
                            .any(|s| s.eq_ignore_ascii_case("R"));
                        let target = if y_is_imag_name
                            || (y_sym.eq_ignore_ascii_case("I")
                                && (blk.out_real.is_some() || has_r_symbol))
                            || (blk.ntuples.page_num == Some(2) && blk.out_real.is_some())
                        {
                            TableTarget::Imag
                        } else {
                            TableTarget::Real
                        };
                        let sec_units = blk
                            .ntuples
                            .units_for(x_idx)
                            .map(str::to_string)
                            .unwrap_or_else(|| blk.x_units.clone());
                        let sec_fx = blk.ntuples.first_for(x_idx).or(blk.first_x);
                        let sec_lx = blk.ntuples.last_for(x_idx).or(blk.last_x);
                        let sec_xf = blk.ntuples.factor_for(x_idx).unwrap_or(blk.x_factor);
                        let sec_yf = blk.ntuples.factor_for(y_idx).unwrap_or(blk.y_factor);
                        blk.section = ActiveSection::XyData {
                            decoder: XyDataDecoder::default(),
                            target,
                            x_units: sec_units,
                            first_x: sec_fx,
                            last_x: sec_lx,
                            x_factor: sec_xf,
                            y_factor: sec_yf,
                        };
                    } else if val_raw.to_ascii_uppercase().contains("XY..XY") {
                        let sec_units = blk
                            .ntuples
                            .units_for(0)
                            .map(str::to_string)
                            .unwrap_or_else(|| blk.x_units.clone());
                        let sec_xf = blk.ntuples.factor_for(0).unwrap_or(blk.x_factor);
                        let sec_yf = blk.ntuples.factor_for(1).unwrap_or(blk.y_factor);
                        blk.section = ActiveSection::XyPoints {
                            xs: Vec::new(),
                            ys: Vec::new(),
                            x_units: sec_units,
                            x_factor: sec_xf,
                            y_factor: sec_yf,
                        };
                    } else {
                        return Err(jcamp_err(format!(
                            "line {line_no}: unsupported DATA TABLE format {val_raw:?}"
                        )));
                    }
                }
                "XYDATA" => {
                    if parse_xydata_descriptor(val_raw).is_none() {
                        return Err(jcamp_err(format!(
                            "line {line_no}: unsupported XYDATA format {val_raw:?}"
                        )));
                    }
                    blk.section = ActiveSection::XyData {
                        decoder: XyDataDecoder::default(),
                        target: TableTarget::Real,
                        x_units: blk.x_units.clone(),
                        first_x: blk.first_x,
                        last_x: blk.last_x,
                        x_factor: blk.x_factor,
                        y_factor: blk.y_factor,
                    };
                }
                "XYPOINTS" | "PEAKTABLE" => {
                    blk.section = ActiveSection::XyPoints {
                        xs: Vec::new(),
                        ys: Vec::new(),
                        x_units: blk.x_units.clone(),
                        x_factor: blk.x_factor,
                        y_factor: blk.y_factor,
                    };
                }
                "END" => {
                    if blk.out_real.is_some() {
                        let finished =
                            std::mem::replace(&mut blk, BlockState::new(&link_defaults));
                        let (cand, is_peak_table) = finished.finalize(&sha256)?;
                        if (!cand.is_fid && !is_peak_table) || !is_link {
                            return Ok(cand);
                        }
                        if is_peak_table {
                            if saved_peak_table.is_none() {
                                saved_peak_table = Some(cand);
                            }
                        } else if saved_fid.is_none() {
                            saved_fid = Some(cand);
                        }
                    } else if is_link {
                        blk = BlockState::new(&link_defaults);
                    }
                }
                _ => {}
            }
        } else if line.trim_start().starts_with("$$") {
            continue;
        } else {
            match &mut blk.section {
                ActiveSection::None => {}
                ActiveSection::XyData { decoder, .. } => {
                    decoder.feed_line(line, line_no)?;
                }
                ActiveSection::XyPoints { xs, ys, .. } => {
                    parse_xy_pairs_line(line, line_no, xs, ys)?;
                }
            }
        }
    }

    blk.flush_section()?;
    if blk.out_real.is_some() {
        let (cand, is_peak_table) = blk.finalize(&sha256)?;
        if !cand.is_fid && !is_peak_table {
            return Ok(cand);
        }
        if is_peak_table {
            if saved_peak_table.is_none() {
                saved_peak_table = Some(cand);
            }
        } else if saved_fid.is_none() {
            saved_fid = Some(cand);
        }
    }

    if let Some(pt) = saved_peak_table {
        return Ok(pt);
    }
    if let Some(fid) = saved_fid {
        return Ok(fid);
    }
    if saw_multi_dimensional {
        return Err(SpectraIoError::MultiDimensionalJcamp);
    }
    Err(jcamp_err("no XYDATA, NTUPLES, XYPOINTS, or PEAK TABLE data found"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_scalars_arrays_strings_and_comments() {
        let text = "##TITLE= Parameter file, TopSpin 4.1.3\n##$TD= 65536\n##$NUC1= <1H>\n\
                    ##$EMPTY= <>\n$$ comment\n##$AMP= (0..3)\n100 100\n50 25\n##$GRPDLY= 76\n\
                    ##$SOLVENT= <H2O+DMSO>\n##$NUCLEI= (0..1)\n<off> <1H 2>\n##END=\n";
        let p = ParamSet::parse(text);
        assert_eq!(p.get_i64("TD"), Some(65536));
        assert_eq!(p.get_str("NUC1"), Some("1H"));
        assert_eq!(p.get_str("EMPTY"), Some(""));
        assert_eq!(p.get_f64_array("AMP"), Some(vec![100.0, 100.0, 50.0, 25.0]));
        assert_eq!(p.get_i64("GRPDLY"), Some(76));
        assert_eq!(p.get_f64("GRPDLY"), Some(76.0));
        assert_eq!(p.get_str("SOLVENT"), Some("H2O+DMSO"));
        assert_eq!(
            p.get("NUCLEI"),
            Some(&ParamValue::Array(vec!["off".into(), "1H 2".into()]))
        );
        assert!(p.get("END").is_none());
    }
}

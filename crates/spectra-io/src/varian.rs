//! Pure-Rust Varian / Agilent VNMR 1D NMR (`.fid` + `procpar`) reader.
//!
//! Clean-room implementation reading the binary Varian `fid` file (big-endian 32-byte
//! `datafilehead`, 28-byte `datablockhead`, interleaved big-endian `i16`/`i32`/`f32` complex
//! samples) alongside `procpar` acquisition parameters, with optional conversion into a
//! [`Bruker1D`] container so `nmr-dsp`'s `Pipeline1D` can process Varian `.fid` directories
//! directly.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use num_complex::Complex64;
use serde::Serialize;

use crate::bruker::{
    AcquisitionParams, Bruker1D, ByteOrder, RawDigests, SampleType, find_file_case_insensitive,
    read_file_bounded, sha256_hex,
};
use crate::error::SpectraIoError;

/// Maximum binary Varian `fid` file size accepted (`256 MiB`).
pub const MAX_VARIAN_FID_BYTES: usize = 256 * 1024 * 1024;

/// Maximum `procpar` file size accepted (`16 MiB`).
pub const MAX_PROCPAR_BYTES: usize = 16 * 1024 * 1024;

/// Maximum real sample count (`np`) per trace (`4,194,304` = `2,097,152` complex points).
pub const MAX_VARIAN_POINTS: usize = 4_194_304;

/// Varian `datafilehead` size in bytes.
pub const VARIAN_FILE_HEADER_BYTES: usize = 32;

/// Varian `datablockhead` size in bytes.
pub const VARIAN_BLOCK_HEADER_BYTES: usize = 28;

/// Status bit: `0` = no data, `1` = data present.
pub const S_DATA: u16 = 0x0001;
/// Status bit: `0` = FID, `1` = spectrum.
pub const S_SPEC: u16 = 0x0002;
/// Status bit: `0` = 16-bit integer, `1` = 32-bit integer.
pub const S_32: u16 = 0x0004;
/// Status bit: `0` = integer, `1` = 32-bit IEEE 754 float.
pub const S_FLOAT: u16 = 0x0008;
/// Status bit: `0` = real, `1` = complex.
pub const S_COMPLEX: u16 = 0x0010;
/// Status bit: `1` = hypercomplex.
pub const S_HYPERCOMPLEX: u16 = 0x0020;

/// Varian 32-byte binary file header (`datafilehead`, big-endian).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub struct VarianFileHeader {
    /// Number of blocks in file.
    pub nblocks: i32,
    /// Number of traces per block.
    pub ntraces: i32,
    /// Number of real elements per trace (`np / 2` complex points).
    pub np: i32,
    /// Number of bytes per element (`2` or `4`).
    pub ebytes: i32,
    /// Number of bytes per trace (`np * ebytes`).
    pub tbytes: i32,
    /// Number of bytes per block (`ntraces * tbytes + nbheaders * 28`).
    pub bbytes: i32,
    /// Software version / file ID.
    pub vers_id: i16,
    /// Status bitmask (`S_DATA`, `S_SPEC`, `S_32`, `S_FLOAT`, `S_COMPLEX`, ...).
    pub status: u16,
    /// Number of 28-byte block headers per block.
    pub nbheaders: i32,
}

impl VarianFileHeader {
    /// Decode a 32-byte big-endian Varian file header.
    ///
    /// # Errors
    /// Returns [`SpectraIoError::Truncated`] if fewer than 32 bytes are supplied.
    pub fn from_bytes(bytes: &[u8]) -> Result<Self, SpectraIoError> {
        if bytes.len() < VARIAN_FILE_HEADER_BYTES {
            return Err(SpectraIoError::Truncated {
                what: "varian fid file header".to_string(),
                bytes: bytes.len(),
                width: VARIAN_FILE_HEADER_BYTES,
            });
        }
        Ok(Self {
            nblocks: i32::from_be_bytes([bytes[0], bytes[1], bytes[2], bytes[3]]),
            ntraces: i32::from_be_bytes([bytes[4], bytes[5], bytes[6], bytes[7]]),
            np: i32::from_be_bytes([bytes[8], bytes[9], bytes[10], bytes[11]]),
            ebytes: i32::from_be_bytes([bytes[12], bytes[13], bytes[14], bytes[15]]),
            tbytes: i32::from_be_bytes([bytes[16], bytes[17], bytes[18], bytes[19]]),
            bbytes: i32::from_be_bytes([bytes[20], bytes[21], bytes[22], bytes[23]]),
            vers_id: i16::from_be_bytes([bytes[24], bytes[25]]),
            status: u16::from_be_bytes([bytes[26], bytes[27]]),
            nbheaders: i32::from_be_bytes([bytes[28], bytes[29], bytes[30], bytes[31]]),
        })
    }
}

/// Varian 28-byte binary block header (`datablockhead`, big-endian).
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct VarianBlockHeader {
    /// Block scaling factor.
    pub scale: i16,
    /// Block status bitmask.
    pub status: u16,
    /// Block index (1-based).
    pub index: i16,
    /// Mode of data in block.
    pub mode: i16,
    /// Completed transients (`ct`) count.
    pub ctcount: i32,
    /// Left phase parameter (`lpval`).
    pub lpval: f32,
    /// Right phase parameter (`rpval`).
    pub rpval: f32,
    /// Level drift correction (`lvl`).
    pub lvl: f32,
    /// Tilt drift correction (`tlt`).
    pub tlt: f32,
}

impl VarianBlockHeader {
    /// Decode a 28-byte big-endian Varian block header.
    ///
    /// # Errors
    /// Returns [`SpectraIoError::Truncated`] if fewer than 28 bytes are supplied.
    pub fn from_bytes(bytes: &[u8]) -> Result<Self, SpectraIoError> {
        if bytes.len() < VARIAN_BLOCK_HEADER_BYTES {
            return Err(SpectraIoError::Truncated {
                what: "varian fid block header".to_string(),
                bytes: bytes.len(),
                width: VARIAN_BLOCK_HEADER_BYTES,
            });
        }
        Ok(Self {
            scale: i16::from_be_bytes([bytes[0], bytes[1]]),
            status: u16::from_be_bytes([bytes[2], bytes[3]]),
            index: i16::from_be_bytes([bytes[4], bytes[5]]),
            mode: i16::from_be_bytes([bytes[6], bytes[7]]),
            ctcount: i32::from_be_bytes([bytes[8], bytes[9], bytes[10], bytes[11]]),
            lpval: f32::from_be_bytes([bytes[12], bytes[13], bytes[14], bytes[15]]),
            rpval: f32::from_be_bytes([bytes[16], bytes[17], bytes[18], bytes[19]]),
            lvl: f32::from_be_bytes([bytes[20], bytes[21], bytes[22], bytes[23]]),
            tlt: f32::from_be_bytes([bytes[24], bytes[25], bytes[26], bytes[27]]),
        })
    }
}

/// Typed parameters extracted from a Varian `procpar` file.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct VarianParams {
    /// Spectrometer observe frequency `sfrq` (MHz).
    pub sfrq: f64,
    /// Spectral width `sw` (Hz).
    pub sw: f64,
    /// Raw observe nucleus string `tn` (e.g. `"H1"`, `"C13"`).
    pub tn: String,
    /// Normalized observe nucleus string (e.g. `"1H"`, `"13C"`).
    pub nucleus: String,
    /// Solvent name (`solvent`), if present and non-empty.
    pub solvent: Option<String>,
    /// Total real + imaginary points `np`, if present.
    pub np: Option<usize>,
    /// Transmitter offset `tof` (Hz).
    pub tof: f64,
    /// 0-ppm reference frequency `reffrq` (MHz), if present and positive.
    pub reffrq: Option<f64>,
    /// Reference line position `rfl` (Hz from right edge).
    pub rfl: f64,
    /// Reference peak frequency `rfp` (Hz relative to 0 ppm).
    pub rfp: f64,
    /// Acquisition time `at` (s), if present.
    pub at: Option<f64>,
    /// Exponential line broadening `lb` (Hz), if present.
    pub lb: Option<f64>,
    /// Zero-order phase `rp` (degrees).
    pub rp: f64,
    /// First-order phase `lp` (degrees).
    pub lp: f64,
    /// Pulse sequence name `seqfil`.
    pub seqfil: String,
    /// Sample temperature `temp` (°C), if present.
    pub temp_celsius: Option<f64>,
    /// All parsed raw `procpar` parameters keyed by parameter name.
    pub raw: BTreeMap<String, Vec<String>>,
}

/// Normalize a Varian nucleus name (e.g. `"H1"` → `"1H"`, `"C13"` → `"13C"`, `"Si29"` → `"29Si"`).
#[must_use]
pub fn normalize_varian_nucleus(tn: &str) -> String {
    let t = tn.trim().trim_matches('"').trim();
    if t.is_empty() {
        return String::new();
    }
    let bytes = t.as_bytes();
    if bytes[0].is_ascii_alphabetic()
        && let Some(digit_pos) = bytes.iter().position(u8::is_ascii_digit)
        && bytes[digit_pos..].iter().all(u8::is_ascii_digit)
    {
        let elem = &t[..digit_pos];
        let mass = &t[digit_pos..];
        return format!("{mass}{elem}");
    }
    t.to_string()
}

/// Parse quoted and unquoted tokens from a `procpar` value line.
fn parse_procpar_tokens(s: &str, out: &mut Vec<String>) {
    let mut chars = s.chars().peekable();
    while let Some(&c) = chars.peek() {
        if c.is_whitespace() {
            chars.next();
        } else if c == '"' {
            chars.next();
            let mut val = String::new();
            while let Some(ch) = chars.next() {
                if ch == '\\' {
                    if let Some(esc) = chars.next() {
                        val.push(esc);
                    }
                } else if ch == '"' {
                    break;
                } else {
                    val.push(ch);
                }
            }
            out.push(val);
        } else {
            let mut val = String::new();
            while let Some(&ch) = chars.peek() {
                if ch.is_whitespace() {
                    break;
                }
                val.push(ch);
                chars.next();
            }
            out.push(val);
        }
    }
}

/// Parse a Varian `procpar` file into typed [`VarianParams`].
///
/// # Errors
/// Returns [`SpectraIoError::MissingParameter`] when `sfrq` or `sw` is missing or invalid.
pub fn parse_procpar(text: &str) -> Result<VarianParams, SpectraIoError> {
    if text.len() > MAX_PROCPAR_BYTES {
        return Err(SpectraIoError::MissingParameter {
            file: "procpar",
            key: format!("procpar exceeds maximum size of {MAX_PROCPAR_BYTES} bytes"),
        });
    }

    let lines: Vec<&str> = text.lines().map(|l| l.trim_end_matches('\r')).collect();
    let mut raw: BTreeMap<String, Vec<String>> = BTreeMap::new();
    let mut i = 0usize;

    while i < lines.len() {
        let line = lines[i].trim();
        i += 1;
        if line.is_empty() {
            continue;
        }
        let mut header_parts = line.split_whitespace();
        let Some(name) = header_parts.next() else {
            continue;
        };
        // Parameter header lines start with an ASCII letter or underscore.
        let first_byte = name.as_bytes()[0];
        if !(first_byte.is_ascii_alphabetic() || first_byte == b'_') {
            continue;
        }
        // Require at least one numeric metadata field (subtype) on the header line.
        let Some(subtype_tok) = header_parts.next() else {
            continue;
        };
        if subtype_tok.parse::<f64>().is_err() {
            continue;
        }
        let basictype = header_parts.next().and_then(|s| s.parse::<i32>().ok()).unwrap_or(0);

        // Next non-empty line is `<count> <val1> ...`
        while i < lines.len() && lines[i].trim().is_empty() {
            i += 1;
        }
        if i >= lines.len() {
            break;
        }
        let val_line = lines[i].trim();
        i += 1;

        let (count_str, rest) = match val_line.find(char::is_whitespace) {
            Some(pos) => (&val_line[..pos], val_line[pos..].trim_start()),
            None => (val_line, ""),
        };
        let Ok(count) = count_str.parse::<usize>() else {
            continue;
        };
        let capped_count = count.min(65_536);
        let mut values = Vec::with_capacity(capped_count.min(16));
        parse_procpar_tokens(rest, &mut values);

        // Multi-line values (common for string arrays where values 2..N sit on following lines).
        while values.len() < capped_count && i < lines.len() {
            let cont = lines[i].trim();
            if cont.is_empty() {
                i += 1;
                continue;
            }
            // Stop if we unexpectedly hit a new parameter header.
            if !cont.starts_with('"')
                && cont.as_bytes()[0].is_ascii_alphabetic()
                && cont.split_whitespace().nth(1).is_some_and(|t| t.parse::<f64>().is_ok())
            {
                break;
            }
            parse_procpar_tokens(cont, &mut values);
            i += 1;
        }
        values.truncate(capped_count);
        raw.insert(name.to_string(), values);

        // Skip optional enumerable line (`0` or `<num_enum> <enum1> ...`).
        while i < lines.len() && lines[i].trim().is_empty() {
            i += 1;
        }
        if i < lines.len() {
            let maybe_enum = lines[i].trim();
            if maybe_enum.as_bytes().first().is_some_and(u8::is_ascii_digit) {
                let (enum_cnt_str, enum_rest) = match maybe_enum.find(char::is_whitespace) {
                    Some(pos) => (&maybe_enum[..pos], maybe_enum[pos..].trim_start()),
                    None => (maybe_enum, ""),
                };
                i += 1;
                if basictype == 2
                    && let Ok(enum_cnt) = enum_cnt_str.parse::<usize>()
                {
                    let mut seen = Vec::new();
                    parse_procpar_tokens(enum_rest, &mut seen);
                    let capped_enum = enum_cnt.min(4096);
                    while seen.len() < capped_enum && i < lines.len() {
                        let el = lines[i].trim();
                        if el.starts_with('"') {
                            parse_procpar_tokens(el, &mut seen);
                            i += 1;
                        } else {
                            break;
                        }
                    }
                }
            }
        }
    }

    let get_str = |k: &str| -> Option<&str> { raw.get(k)?.first().map(String::as_str) };
    let get_f64 = |k: &str| -> Option<f64> {
        let v = get_str(k)?.trim().parse::<f64>().ok()?;
        v.is_finite().then_some(v)
    };
    let get_usize = |k: &str| -> Option<usize> {
        let v = get_f64(k)?;
        if v >= 0.0 && v.fract() == 0.0 && v <= (MAX_VARIAN_POINTS as f64) {
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            return Some(v as usize);
        }
        None
    };

    let sfrq = get_f64("sfrq")
        .filter(|&v| v > 0.0)
        .ok_or_else(|| SpectraIoError::missing("procpar", "sfrq"))?;
    let sw = get_f64("sw")
        .filter(|&v| v > 0.0)
        .ok_or_else(|| SpectraIoError::missing("procpar", "sw"))?;
    let tn = get_str("tn").unwrap_or("").trim().to_string();
    let nucleus = normalize_varian_nucleus(&tn);
    let solvent = get_str("solvent")
        .map(|s| s.trim().to_string())
        .filter(|s| !s.is_empty());
    let reffrq = get_f64("reffrq").filter(|&v| v > 0.0);

    Ok(VarianParams {
        sfrq,
        sw,
        tn,
        nucleus,
        solvent,
        np: get_usize("np"),
        tof: get_f64("tof").unwrap_or(0.0),
        reffrq,
        rfl: get_f64("rfl").unwrap_or(0.0),
        rfp: get_f64("rfp").unwrap_or(0.0),
        at: get_f64("at"),
        lb: get_f64("lb"),
        rp: get_f64("rp").unwrap_or(0.0),
        lp: get_f64("lp").unwrap_or(0.0),
        seqfil: get_str("seqfil").unwrap_or("").trim().to_string(),
        temp_celsius: get_f64("temp"),
        raw,
    })
}

/// Compute the leftmost chemical shift (`offset_ppm`) and 0-ppm reference frequency (`sf_mhz`)
/// from Varian `procpar` parameters.
fn compute_varian_referencing(params: &VarianParams) -> (f64, f64) {
    let sf_mhz = params.reffrq.unwrap_or(params.sfrq);
    let has_rfl_rfp = params.rfl != 0.0 || params.rfp != 0.0;
    let offset_ppm = if has_rfl_rfp {
        // Standard VNMR convention: `rfl` is reference peak distance in Hz from right edge,
        // `rfp` is reference peak chemical shift in Hz; left edge = `sw - rfl + rfp`.
        (params.sw - params.rfl + params.rfp) / sf_mhz
    } else if let Some(reffrq) = params.reffrq {
        let carrier_hz = (params.sfrq - reffrq) * 1e6;
        (carrier_hz + 0.5 * params.sw) / reffrq
    } else {
        (0.5 * params.sw) / sf_mhz
    };
    (offset_ppm, sf_mhz)
}

/// Sample representation inside a Varian binary `fid`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum VarianSampleKind {
    I16,
    I32,
    F32,
}

impl VarianSampleKind {
    fn from_header(hdr: &VarianFileHeader) -> Result<Self, SpectraIoError> {
        if hdr.status & S_FLOAT != 0 {
            if hdr.ebytes != 4 {
                return Err(SpectraIoError::UnsupportedDataType(i64::from(hdr.ebytes)));
            }
            Ok(Self::F32)
        } else if hdr.status & S_32 != 0 {
            if hdr.ebytes != 4 {
                return Err(SpectraIoError::UnsupportedDataType(i64::from(hdr.ebytes)));
            }
            Ok(Self::I32)
        } else if hdr.ebytes == 2 {
            Ok(Self::I16)
        } else {
            Err(SpectraIoError::UnsupportedDataType(i64::from(hdr.ebytes)))
        }
    }

    fn width(self) -> usize {
        match self {
            Self::I16 => 2,
            Self::I32 | Self::F32 => 4,
        }
    }

    fn decode_one(self, bytes: &[u8]) -> Result<f64, SpectraIoError> {
        match self {
            Self::I16 => Ok(f64::from(i16::from_be_bytes([bytes[0], bytes[1]]))),
            Self::I32 => Ok(f64::from(i32::from_be_bytes([
                bytes[0], bytes[1], bytes[2], bytes[3],
            ]))),
            Self::F32 => {
                let v = f64::from(f32::from_be_bytes([
                    bytes[0], bytes[1], bytes[2], bytes[3],
                ]));
                if !v.is_finite() {
                    return Err(SpectraIoError::MissingParameter {
                        file: "varian fid",
                        key: "non-finite f32 sample".to_string(),
                    });
                }
                Ok(v)
            }
        }
    }
}

/// A Varian / Agilent 1D NMR experiment read from a `.fid` directory (`fid` + `procpar`).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Varian1D {
    /// Source `.fid` experiment directory.
    pub dir: PathBuf,
    /// Decoded 32-byte Varian file header.
    pub header: VarianFileHeader,
    /// Decoded 28-byte block header of block 0.
    pub block_header: VarianBlockHeader,
    /// Parsed `procpar` acquisition parameters.
    pub params: VarianParams,
    /// Decoded complex 1D FID (`np / 2` complex samples, interleaved `(real, imag)`).
    pub fid: Vec<Complex64>,
    /// Spectrometer observe frequency `sfrq` (MHz).
    pub sfrq: f64,
    /// Spectral width `sw` (Hz).
    pub sw_hz: f64,
    /// Normalized observe nucleus (e.g. `"1H"`, `"13C"`).
    pub nucleus: String,
    /// Solvent name, if present in `procpar`.
    pub solvent: Option<String>,
    /// Leftmost chemical shift `offset_ppm` (ppm).
    pub offset_ppm: f64,
    /// `true` when the `S_SPEC` status bit is set (frequency-domain spectrum rather than FID).
    pub is_spectrum: bool,
    /// Lower-case hex SHA-256 of the raw binary `fid` file.
    pub sha256: String,
    /// Lower-case hex SHA-256 of the raw `procpar` file.
    pub procpar_sha256: String,
}

impl Varian1D {
    /// Read a Varian / Agilent `.fid` experiment directory containing `procpar` and `fid`.
    ///
    /// # Errors
    /// Returns [`SpectraIoError`] on I/O errors, missing/invalid `procpar` parameters,
    /// unsupported data types, odd `np`, or truncated/corrupted `fid` binary files.
    pub fn read(dir: impl AsRef<Path>) -> Result<Self, SpectraIoError> {
        let dir = dir.as_ref().to_path_buf();
        let procpar_path = find_file_case_insensitive(&dir, "procpar")
            .unwrap_or_else(|| dir.join("procpar"));
        let procpar_bytes = read_file_bounded(&procpar_path, MAX_PROCPAR_BYTES)?;
        let procpar_sha256 = sha256_hex(&procpar_bytes);
        let procpar_text: String = procpar_bytes.iter().map(|&b| char::from(b)).collect();
        let params = parse_procpar(&procpar_text)?;

        let fid_path =
            find_file_case_insensitive(&dir, "fid").unwrap_or_else(|| dir.join("fid"));
        let fid_bytes = read_file_bounded(&fid_path, MAX_VARIAN_FID_BYTES)?;
        let sha256 = sha256_hex(&fid_bytes);

        let header = VarianFileHeader::from_bytes(&fid_bytes)?;
        if header.status & S_DATA == 0 {
            return Err(SpectraIoError::MissingParameter {
                file: "varian fid",
                key: "S_DATA flag not set in file header".to_string(),
            });
        }
        if header.nblocks <= 0 || header.ntraces <= 0 || header.np <= 0 {
            return Err(SpectraIoError::MissingParameter {
                file: "varian fid",
                key: format!(
                    "non-positive header dimensions (nblocks={}, ntraces={}, np={})",
                    header.nblocks, header.ntraces, header.np
                ),
            });
        }
        let np = usize::try_from(header.np).map_err(|_| SpectraIoError::missing("varian fid", "np"))?;
        if np > MAX_VARIAN_POINTS {
            return Err(SpectraIoError::MissingParameter {
                file: "varian fid",
                key: format!("np ({np}) exceeds maximum allowed points ({MAX_VARIAN_POINTS})"),
            });
        }
        let is_spectrum = (header.status & S_SPEC) != 0;
        let is_real_spectrum = is_spectrum && (header.status & S_COMPLEX) == 0;
        if !is_real_spectrum && np % 2 != 0 {
            return Err(SpectraIoError::OddSampleCount(np));
        }

        let sample_kind = VarianSampleKind::from_header(&header)?;
        let width = sample_kind.width();
        let nbheaders = ((header.nbheaders & 0x0F).max(1)) as usize;
        let block_hdr_total = nbheaders
            .checked_mul(VARIAN_BLOCK_HEADER_BYTES)
            .ok_or_else(|| SpectraIoError::missing("varian fid", "nbheaders overflow"))?;
        let trace_bytes = np
            .checked_mul(width)
            .ok_or_else(|| SpectraIoError::missing("varian fid", "trace_bytes overflow"))?;
        if header.tbytes > 0 && header.tbytes as usize != trace_bytes {
            return Err(SpectraIoError::Truncated {
                what: "varian fid trace header mismatch".to_string(),
                bytes: header.tbytes as usize,
                width: trace_bytes,
            });
        }

        let data_start = VARIAN_FILE_HEADER_BYTES
            .checked_add(block_hdr_total)
            .ok_or_else(|| SpectraIoError::missing("varian fid", "header size overflow"))?;
        let data_end = data_start
            .checked_add(trace_bytes)
            .ok_or_else(|| SpectraIoError::missing("varian fid", "trace size overflow"))?;
        if fid_bytes.len() < data_end {
            return Err(SpectraIoError::Truncated {
                what: "varian fid".to_string(),
                bytes: fid_bytes.len(),
                width: data_end,
            });
        }
        if header.bbytes > 0 {
            let expected_block_end = VARIAN_FILE_HEADER_BYTES.saturating_add(header.bbytes as usize);
            if fid_bytes.len() < expected_block_end {
                return Err(SpectraIoError::Truncated {
                    what: "varian fid block".to_string(),
                    bytes: fid_bytes.len(),
                    width: expected_block_end,
                });
            }
        }

        let block_header = VarianBlockHeader::from_bytes(
            &fid_bytes[VARIAN_FILE_HEADER_BYTES..VARIAN_FILE_HEADER_BYTES + VARIAN_BLOCK_HEADER_BYTES],
        )?;

        let scale = match sample_kind {
            VarianSampleKind::I16 | VarianSampleKind::I32 => {
                // Largest |scale| accepted (matching varian2d.rs; VNMR evaluates `1 << |scale|` in i32).
                const MAX_BLOCK_SCALE: u16 = 30;
                if block_header.scale.unsigned_abs() > MAX_BLOCK_SCALE {
                    return Err(SpectraIoError::MissingParameter {
                        file: "varian fid",
                        key: format!(
                            "block 1 has out-of-range scale exponent {}",
                            block_header.scale
                        ),
                    });
                }
                2.0_f64.powi(i32::from(block_header.scale))
            }
            VarianSampleKind::F32 => 1.0,
        };

        let trace_slice = &fid_bytes[data_start..data_end];
        let fid = if is_real_spectrum {
            let mut samples = Vec::with_capacity(np);
            for elem in trace_slice.chunks_exact(width) {
                let re = sample_kind.decode_one(elem)? * scale;
                samples.push(Complex64::new(re, 0.0));
            }
            samples
        } else {
            let pair_w = width * 2;
            let mut samples = Vec::with_capacity(np / 2);
            for pair in trace_slice.chunks_exact(pair_w) {
                let re = sample_kind.decode_one(&pair[..width])? * scale;
                let im = sample_kind.decode_one(&pair[width..pair_w])? * scale;
                samples.push(Complex64::new(re, im));
            }
            samples
        };

        let (offset_ppm, sf_mhz) = compute_varian_referencing(&params);
        let sw_ppm = params.sw / sf_mhz;
        let carrier_ppm = offset_ppm - 0.5 * sw_ppm;
        if !(offset_ppm.is_finite() && sw_ppm.is_finite() && sw_ppm > 0.0 && carrier_ppm.is_finite())
        {
            return Err(SpectraIoError::missing(
                "procpar",
                "non-finite chemical shift referencing",
            ));
        }

        Ok(Self {
            dir,
            header,
            block_header,
            sfrq: params.sfrq,
            sw_hz: params.sw,
            nucleus: params.nucleus.clone(),
            solvent: params.solvent.clone(),
            offset_ppm,
            is_spectrum,
            params,
            fid,
            sha256,
            procpar_sha256,
        })
    }

    /// Build a Bruker-compatible [`AcquisitionParams`] descriptor for this Varian experiment.
    ///
    /// Sets `digmod = 0` (no Bruker digital-filter group delay) and aligns `bf1`, `sfo1`, `o1`,
    /// and `o1p` so that `acq.raw_ppm_limits().0 == self.offset_ppm`.
    #[must_use]
    pub fn to_acquisition_params(&self) -> AcquisitionParams {
        let bf1 = self.params.reffrq.unwrap_or(self.sfrq);
        let sw_ppm = self.sw_hz / bf1;
        let carrier_ppm = self.offset_ppm - 0.5 * sw_ppm;
        let o1 = carrier_ppm * bf1;
        let sfo1 = bf1 + o1 * 1e-6;
        AcquisitionParams {
            td: self.fid.len() * 2,
            dtypa: SampleType::F64,
            bytorda: ByteOrder::Little,
            nc: 0,
            sw_ppm,
            sw_hz: self.sw_hz,
            sfo1,
            bf1,
            o1,
            o1p: carrier_ppm,
            dspfvs: 0,
            decim: 0,
            grpdly: Some(0.0),
            digmod: 0,
            aq_mod: 3,
            nuc1: self.nucleus.clone(),
            solvent: self.solvent.clone().unwrap_or_default(),
            pulprog: self.params.seqfil.clone(),
            te_kelvin: self.params.temp_celsius.map(|c| c + 273.15),
        }
    }

    /// Convert this [`Varian1D`] into a [`Bruker1D`] container so `nmr-dsp`'s `Pipeline1D` can
    /// process Varian `.fid` directories directly.
    ///
    /// For time-domain FIDs (`!self.is_spectrum`), conjugates the complex imaginary components to
    /// convert from Varian's high-ppm-at-negative-frequency sign convention into Bruker's
    /// orientation (matching [`crate::varian2d::Varian2D::bruker_sign_data`]).
    ///
    /// # Errors
    /// Returns [`SpectraIoError`] if temporary bridge serialization fails.
    pub fn to_bruker_compat(&self) -> Result<Bruker1D, SpectraIoError> {
        use std::collections::hash_map::RandomState;
        use std::hash::{BuildHasher, Hasher};
        use std::time::{SystemTime, UNIX_EPOCH};

        static COUNTER: AtomicU64 = AtomicU64::new(0);
        let acq = self.to_acquisition_params();

        let id = COUNTER.fetch_add(1, Ordering::Relaxed);
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map(|d| d.as_nanos())
            .unwrap_or(0);
        let mut hasher = RandomState::new().build_hasher();
        hasher.write_u64(id);
        hasher.write_u32(std::process::id());
        hasher.write_u128(nanos);
        let rand_token = hasher.finish();
        let tmp_dir = std::env::temp_dir().join(format!(
            "bondsmith_varian_compat_{}_{}_{}_{:016x}",
            std::process::id(),
            nanos,
            id,
            rand_token
        ));
        fs::create_dir(&tmp_dir).map_err(|source| SpectraIoError::Io {
            path: tmp_dir.clone(),
            source,
        })?;
        struct TempDirGuard(PathBuf);
        impl Drop for TempDirGuard {
            fn drop(&mut self) {
                let _ = fs::remove_dir_all(&self.0);
            }
        }
        let _guard = TempDirGuard(tmp_dir.clone());

        let acqus_text = format!(
            "##TITLE= Varian compat acqus\n\
             ##$TD= {}\n\
             ##$DTYPA= 2\n\
             ##$BYTORDA= 0\n\
             ##$NC= 0\n\
             ##$SW= {:.12}\n\
             ##$SW_h= {:.12}\n\
             ##$SFO1= {:.12}\n\
             ##$BF1= {:.12}\n\
             ##$O1= {:.12}\n\
             ##$O1P= {:.12}\n\
             ##$DIGMOD= 0\n\
             ##$AQ_mod= 3\n\
             ##$NUC1= <{}>\n\
             ##$SOLVENT= <{}>\n\
             ##$PULPROG= <{}>\n\
             ##END=\n",
            acq.td,
            acq.sw_ppm,
            acq.sw_hz,
            acq.sfo1,
            acq.bf1,
            acq.o1,
            acq.o1p,
            acq.nuc1,
            acq.solvent,
            acq.pulprog,
        );
        let acqus_path = tmp_dir.join("acqus");
        fs::write(&acqus_path, acqus_text.as_bytes()).map_err(|source| SpectraIoError::Io {
            path: acqus_path,
            source,
        })?;
        // Write a tiny 16-byte placeholder FID so `Bruker1D::read` initializes cleanly, then
        // swap in the full in-memory FID without copying the FID to disk.
        let fid_path = tmp_dir.join("fid");
        fs::write(&fid_path, [0u8; 16]).map_err(|source| SpectraIoError::Io {
            path: fid_path,
            source,
        })?;

        let mut bruker = Bruker1D::read(&tmp_dir)?;
        bruker.dir = self.dir.clone();
        bruker.acqus = acq;
        bruker.fid = self.fid.clone();
        if !self.is_spectrum {
            // Varian raw FIDs store high ppm at negative frequency (opposite to Bruker);
            // conjugate imaginary components to match Bruker's fftshift(ifft(fid)) orientation.
            crate::varian2d::apply_varian_quadrature_sign(&mut bruker.fid, true);
        }
        let combined = format!("{}{}", self.sha256, self.procpar_sha256);
        bruker.digests = RawDigests {
            fid_sha256: self.sha256.clone(),
            acqus_sha256: self.procpar_sha256.clone(),
            fid_acqus_sha256: sha256_hex(combined.as_bytes()),
        };
        Ok(bruker)
    }
}

//! Pure-Rust JEOL Delta `.jdf` 1D NMR reader.
//!
//! A `.jdf` file is a 1360-byte header, a table of 64-byte parameter records, and the samples:
//!
//! * The header is **always big-endian**. The endianness byte (`0` big, `1` little) only governs
//!   the parameter table and the samples.
//! * Real versus complex is the **axis type** (`data_axis_type`: `1` real, `3`/`4` complex), not
//!   `data_format`, which is the storage layout (`1` = 1D; `2`, `3`, `12`.. = tiled 2D and up).
//! * Complex samples are two consecutive blocks (all real, then all imaginary), not interleaved.
//! * `data_offset_start..=data_offset_stop` is the valid slice of the stored points, and
//!   `data_axis_start`/`data_axis_stop` are the axis values **at those two points**.
//!
//! Samples are returned as `re - i*im`, as `nmrglue.jeol` does. The instrument stores high ppm at
//! negative frequency; the conjugate matches the Bruker orientation that `nmr-dsp` transforms.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use num_complex::Complex64;
use serde::Serialize;

use crate::bruker::{ByteOrder, SampleType, decode_samples, read_file_bounded, sha256_hex};
use crate::error::SpectraIoError;
use crate::varian::normalize_varian_nucleus;

/// Maximum `.jdf` file size accepted (`64 MiB`).
pub const MAX_JEOL_JDF_BYTES: usize = 64 * 1024 * 1024;

/// Maximum stored points along the 1D axis (`4,194,304`).
pub const MAX_JEOL_POINTS: usize = 4 * 1024 * 1024;

/// `.jdf` magic bytes.
pub const JEOL_MAGIC: &[u8; 8] = b"JEOL.NMR";

/// `.jdf` header size in bytes.
pub const JEOL_HEADER_BYTES: usize = 1360;

/// Size of one parameter record in bytes.
const PARAM_RECORD_BYTES: usize = 64;

/// Size of the parameter table preamble in bytes.
const PARAM_PREAMBLE_BYTES: usize = 16;

fn jeol_err(reason: impl Into<String>) -> SpectraIoError {
    SpectraIoError::MissingParameter { file: "jeol jdf", key: reason.into() }
}

/// Copy `N` bytes at `offset`, or report truncation.
fn array_at<const N: usize>(
    bytes: &[u8],
    offset: usize,
    what: &str,
) -> Result<[u8; N], SpectraIoError> {
    offset
        .checked_add(N)
        .and_then(|end| bytes.get(offset..end))
        .and_then(|s| s.try_into().ok())
        .ok_or_else(|| SpectraIoError::Truncated {
            what: format!("jeol jdf {what}"),
            bytes: bytes.len(),
            width: offset.saturating_add(N),
        })
}

fn u32_at(b: &[u8], offset: usize, order: ByteOrder, what: &str) -> Result<u32, SpectraIoError> {
    let raw = array_at(b, offset, what)?;
    Ok(match order {
        ByteOrder::Big => u32::from_be_bytes(raw),
        ByteOrder::Little => u32::from_le_bytes(raw),
    })
}

fn f64_at(b: &[u8], offset: usize, order: ByteOrder, what: &str) -> Result<f64, SpectraIoError> {
    let raw = array_at(b, offset, what)?;
    Ok(match order {
        ByteOrder::Big => f64::from_be_bytes(raw),
        ByteOrder::Little => f64::from_le_bytes(raw),
    })
}

/// Decode a fixed-width, NUL- or space-padded Latin-1 field.
fn text_field(bytes: &[u8]) -> String {
    let s: String = bytes.iter().filter(|&&b| b != 0).map(|&b| char::from(b)).collect();
    s.trim().to_string()
}

/// Base unit of a header axis or parameter.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub enum JeolBaseUnit {
    /// Dimensionless.
    None,
    /// Hertz (code `13`).
    Hertz,
    /// Parts per million (code `26`).
    Ppm,
    /// Seconds (code `28`).
    Second,
    /// Any other unit, by its raw code.
    Other(u8),
}

/// A unit descriptor: SI prefix, power, and base unit.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub struct JeolUnit {
    /// Power of ten of the SI prefix (`3` for kilo, `-6` for micro, `0` for none).
    pub prefix_exponent: i32,
    /// Power the prefixed unit is raised to.
    pub power: i32,
    /// Base unit.
    pub base: JeolBaseUnit,
}

impl JeolUnit {
    /// Decode the two-byte descriptor: signed prefix nibble, signed power nibble, unit code.
    fn from_bytes(b: [u8; 2]) -> Self {
        let signed = i8::from_ne_bytes([b[0]]);
        // Prefix codes step by 10^-3: 1 = milli, 2 = micro, -1 = kilo, -2 = mega.
        let prefix_exponent = -3 * i32::from(signed >> 4);
        let power = i32::from((signed << 4) >> 4);
        let base = match b[1] {
            0 => JeolBaseUnit::None,
            13 => JeolBaseUnit::Hertz,
            26 => JeolBaseUnit::Ppm,
            28 => JeolBaseUnit::Second,
            other => JeolBaseUnit::Other(other),
        };
        Self { prefix_exponent, power, base }
    }

    /// Multiplier that converts a value in this unit to its unprefixed base unit.
    #[must_use]
    pub fn factor(&self) -> f64 {
        10f64.powi(self.prefix_exponent * self.power)
    }
}

/// Value of one parameter record.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub enum JeolValue {
    /// Text (up to 16 characters).
    Text(String),
    /// 32-bit integer.
    Integer(i32),
    /// 64-bit float.
    Float(f64),
    /// Complex number.
    Complex(f64, f64),
    /// Infinity marker.
    Infinity(i32),
}

/// One entry of the parameter table.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct JeolParam {
    /// Value as stored.
    pub value: JeolValue,
    /// Extra power of ten applied to the value.
    pub scaler: i16,
    /// Primary unit.
    pub unit: JeolUnit,
}

impl JeolParam {
    /// Numeric value in unprefixed base units, or `None` for text and non-finite values.
    #[must_use]
    pub fn base_value(&self) -> Option<f64> {
        let raw = match self.value {
            JeolValue::Integer(i) => f64::from(i),
            JeolValue::Float(f) => f,
            _ => return None,
        };
        let v = raw * 10f64.powi(i32::from(self.scaler)) * self.unit.factor();
        v.is_finite().then_some(v)
    }

    /// Text value, or `None` for numeric or empty parameters.
    #[must_use]
    pub fn text(&self) -> Option<&str> {
        match &self.value {
            JeolValue::Text(s) if !s.is_empty() => Some(s),
            _ => None,
        }
    }
}

/// Header fields that locate and describe the 1D data.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct JeolJdfHeader {
    /// Byte order of the parameter table and the samples.
    pub byte_order: ByteOrder,
    /// Format major version.
    pub major_version: u8,
    /// Format minor version.
    pub minor_version: u16,
    /// Number of dimensions (always `1` here).
    pub data_dimension_number: u8,
    /// Bitmask of populated axes; the most significant bit is `x`.
    pub data_dimension_exist: u8,
    /// Sample type (`F64` or `F32`).
    pub data_type: SampleType,
    /// Storage layout code (always `1` here).
    pub data_format: u8,
    /// Axis type code (`1` real, `3` complex, `4` real-complex).
    pub data_axis_type: u8,
    /// Unit of `data_axis_start` and `data_axis_stop`.
    pub data_axis_units: JeolUnit,
    /// Title.
    pub title: String,
    /// Stored points, including any outside the valid slice.
    pub data_points: usize,
    /// First valid point.
    pub data_offset_start: usize,
    /// Last valid point (inclusive).
    pub data_offset_stop: usize,
    /// Axis value at `data_offset_start`.
    pub data_axis_start: f64,
    /// Axis value at `data_offset_stop`.
    pub data_axis_stop: f64,
    /// Byte offset of the parameter table.
    pub param_start: usize,
    /// Byte length of the parameter table.
    pub param_length: usize,
    /// Byte offset of the samples.
    pub data_start: usize,
    /// Byte length of the samples.
    pub data_length: u64,
}

impl JeolJdfHeader {
    /// Decode and validate a 1D `.jdf` header.
    ///
    /// # Errors
    /// Returns [`SpectraIoError`] on a bad magic or endianness byte, on anything other than an
    /// evenly spaced real or complex 1D layout, or on out-of-range sizes and offsets.
    pub fn from_bytes(bytes: &[u8]) -> Result<Self, SpectraIoError> {
        if array_at::<8>(bytes, 0, "magic")? != *JEOL_MAGIC {
            return Err(jeol_err("magic is not \"JEOL.NMR\""));
        }
        if bytes.len() < JEOL_HEADER_BYTES {
            return Err(SpectraIoError::Truncated {
                what: "jeol jdf header".to_string(),
                bytes: bytes.len(),
                width: JEOL_HEADER_BYTES,
            });
        }
        let be_u32 = |offset: usize| u32_at(bytes, offset, ByteOrder::Big, "header");
        let be_size = |offset: usize| be_u32(offset).map(|v| v as usize);
        let be_f64 = |offset: usize| f64_at(bytes, offset, ByteOrder::Big, "header");

        let byte_order = match bytes[8] {
            0 => ByteOrder::Big,
            1 => ByteOrder::Little,
            other => return Err(jeol_err(format!("endianness byte {other} is not 0 or 1"))),
        };
        let data_dimension_number = bytes[12];
        let data_dimension_exist = bytes[13];
        if data_dimension_number != 1 || data_dimension_exist.count_ones() != 1 {
            return Err(jeol_err(format!(
                "only 1D data is supported (data_dimension_number={data_dimension_number}, \
                 data_dimension_exist={data_dimension_exist:#010b})"
            )));
        }
        let data_type = match bytes[14] >> 6 {
            0 => SampleType::F64,
            1 => SampleType::F32,
            other => return Err(jeol_err(format!("reserved data_type {other}"))),
        };
        let data_format = bytes[14] & 0x3F;
        if data_format != 1 {
            return Err(jeol_err(format!("data_format {data_format} is not the 1D layout (1)")));
        }
        // Index all 8-slot header arrays by the single active dimension bit (0 = x .. 7 = e).
        let dim = data_dimension_exist.leading_zeros() as usize;
        let data_axis_type = bytes[24 + dim];
        if !matches!(data_axis_type, 1 | 3 | 4) {
            return Err(jeol_err(format!(
                "data_axis_type {data_axis_type} is not real (1) or complex (3, 4)"
            )));
        }
        let ranged = (bytes[172 + dim / 2] >> (4 * (1 - dim % 2))) & 0x0F;
        if ranged != 0 {
            return Err(jeol_err(format!("data axis is not evenly spaced (code {ranged})")));
        }

        let data_points = be_size(176 + 4 * dim)?;
        if data_points == 0 || data_points > MAX_JEOL_POINTS {
            return Err(jeol_err(format!(
                "data_points ({data_points}) is outside 1..={MAX_JEOL_POINTS}"
            )));
        }
        let data_offset_start = be_size(208 + 4 * dim)?;
        let data_offset_stop = be_size(240 + 4 * dim)?;
        if data_offset_start > data_offset_stop || data_offset_stop >= data_points {
            return Err(jeol_err(format!(
                "data offsets {data_offset_start}..={data_offset_stop} do not fit in \
                 {data_points} points"
            )));
        }
        let data_axis_start = be_f64(272 + 8 * dim)?;
        let data_axis_stop = be_f64(336 + 8 * dim)?;
        if !(data_axis_start.is_finite() && data_axis_stop.is_finite()) {
            return Err(jeol_err("non-finite data_axis_start or data_axis_stop"));
        }

        Ok(Self {
            byte_order,
            major_version: bytes[9],
            minor_version: u16::from_be_bytes([bytes[10], bytes[11]]),
            data_dimension_number,
            data_dimension_exist,
            data_type,
            data_format,
            data_axis_type,
            data_axis_units: JeolUnit::from_bytes([bytes[32 + 2 * dim], bytes[33 + 2 * dim]]),
            title: text_field(&bytes[48..172]),
            data_points,
            data_offset_start,
            data_offset_stop,
            data_axis_start,
            data_axis_stop,
            param_start: be_size(1212)?,
            param_length: be_size(1216)?,
            data_start: be_size(1284)?,
            data_length: (u64::from(be_u32(1288)?) << 32) | u64::from(be_u32(1292)?),
        })
    }

    /// `true` when the samples are stored as separate real and imaginary blocks.
    #[must_use]
    pub fn is_complex(&self) -> bool {
        self.data_axis_type != 1
    }

    /// Letter that prefixes this axis's parameters (`x` for `x_freq`).
    fn axis_letter(&self) -> char {
        char::from(b"xyzabcde"[(self.data_dimension_exist.leading_zeros() as usize).min(7)])
    }
}

/// Processed frequency-domain trace, aligned with [`JeolJdf1D::ppm_axis`].
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct JeolSpectrum {
    /// Real part.
    pub real: Vec<f64>,
    /// Imaginary part (sign as for [`JeolJdf1D::fid`]), when the file is complex.
    pub imag: Option<Vec<f64>>,
}

/// A JEOL Delta 1D dataset: either a FID or a processed spectrum.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct JeolJdf1D {
    /// Decoded header.
    pub header: JeolJdfHeader,
    /// Parameter table, keyed by lower-case name.
    pub params: BTreeMap<String, JeolParam>,
    /// Valid slice of the FID as `re - i*im` (high ppm at positive frequency, like Bruker);
    /// `None` for processed files. The digital-filter build-up is still present: see
    /// [`Self::digital_filter_points`].
    pub fid: Option<Vec<Complex64>>,
    /// Processed trace, or `None` for FIDs.
    pub spectrum: Option<JeolSpectrum>,
    /// Descending ppm axis. For a FID, the axis its Fourier transform has without zero filling.
    pub ppm_axis: Vec<f64>,
    /// Observe frequency (MHz).
    pub sfo1_mhz: f64,
    /// Acquisition spectral width (Hz). A processed trace may be cropped to less than this.
    pub sw_hz: f64,
    /// Carrier position (ppm), when stored.
    pub carrier_ppm: Option<f64>,
    /// Observe nucleus (e.g. `"1H"`, `"13C"`); empty when not stored.
    pub nucleus: String,
    /// Irradiated nucleus, when stored.
    pub irradiation_nucleus: Option<String>,
    /// Solvent as stored (e.g. `"CHLOROFORM-D"`).
    pub solvent: Option<String>,
    /// Group delay of the digital filter in complex points, from `orders` and `factors`.
    /// `None` when the file does not describe a filter. **Not** applied to `fid`.
    pub digital_filter_points: Option<f64>,
    /// Lower-case hex SHA-256 of the file.
    pub sha256: String,
}

impl JeolJdf1D {
    /// Read a `.jdf` file.
    ///
    /// # Errors
    /// Returns [`SpectraIoError`] on I/O errors, files over [`MAX_JEOL_JDF_BYTES`], and
    /// everything [`Self::parse_bytes`] rejects.
    pub fn read(path: impl AsRef<Path>) -> Result<Self, SpectraIoError> {
        Self::parse_bytes(&read_file_bounded(path.as_ref(), MAX_JEOL_JDF_BYTES)?)
    }

    /// Parse the contents of a `.jdf` file.
    ///
    /// # Errors
    /// Returns [`SpectraIoError`] when the input is oversized, truncated, not a 1D dataset,
    /// contains non-finite samples, or lacks the frequencies needed to place it on a ppm axis.
    pub fn parse_bytes(bytes: &[u8]) -> Result<Self, SpectraIoError> {
        if bytes.len() > MAX_JEOL_JDF_BYTES {
            return Err(SpectraIoError::TooLarge {
                path: PathBuf::from("<jeol jdf>"),
                actual_bytes: bytes.len() as u64,
                max_bytes: MAX_JEOL_JDF_BYTES,
            });
        }
        let header = JeolJdfHeader::from_bytes(bytes)?;
        let params = parse_parameters(bytes, &header)?;
        let (real, imag) = read_samples(bytes, &header)?;
        let n = real.len();

        let axis = header.axis_letter();
        let number =
            |name: &str| params.get(&format!("{axis}_{name}")).and_then(JeolParam::base_value);
        let text = |name: &str| params.get(name).and_then(JeolParam::text);

        let sfo1_mhz = number("freq")
            .map(|hz| hz * 1e-6)
            .filter(|&v| v.is_finite() && v > 0.0)
            .ok_or_else(|| jeol_err(format!("{axis}_freq")))?;
        let sweep = number("sweep").filter(|&v| v.is_finite() && v > 0.0);
        let carrier_ppm = params.get(&format!("{axis}_offset")).and_then(|p| {
            let v = p.base_value()?;
            let ppm = if p.unit.base == JeolBaseUnit::Hertz { v / sfo1_mhz } else { v };
            ppm.is_finite().then_some(ppm)
        });

        let unit = header.data_axis_units;
        let start = header.data_axis_start * unit.factor();
        let stop = header.data_axis_stop * unit.factor();
        // The axis limits belong to the first and last valid points, `n - 1` steps apart.
        let step = if n > 1 { (stop - start) / (n - 1) as f64 } else { 0.0 };
        if !(start.is_finite() && stop.is_finite() && step.is_finite()) {
            return Err(jeol_err("non-finite data axis range"));
        }

        let (fid, spectrum, ppm_axis, sw_hz) = match unit.base {
            JeolBaseUnit::Second => {
                let sw_hz = sweep
                    .or_else(|| (step > 0.0).then(|| step.recip()))
                    .filter(|&v| v.is_finite() && v > 0.0)
                    .ok_or_else(|| jeol_err(format!("{axis}_sweep")))?;
                let carrier =
                    carrier_ppm.ok_or_else(|| jeol_err(format!("{axis}_offset")))?;
                let sw_ppm = sw_hz / sfo1_mhz;
                if !(sw_ppm.is_finite() && sw_ppm > 0.0) {
                    return Err(jeol_err(format!("{axis}_sweep")));
                }
                let ppm_axis: Vec<f64> = (0..n)
                    .map(|k| carrier + sw_ppm * (0.5 - k as f64 / n as f64))
                    .collect();
                let fid = match imag {
                    Some(im) => {
                        real.iter().zip(&im).map(|(&re, &im)| Complex64::new(re, -im)).collect()
                    }
                    None => real.iter().map(|&re| Complex64::new(re, 0.0)).collect(),
                };
                (Some(fid), None, ppm_axis, sw_hz)
            }
            JeolBaseUnit::Ppm | JeolBaseUnit::Hertz => {
                let to_ppm = if unit.base == JeolBaseUnit::Hertz { sfo1_mhz.recip() } else { 1.0 };
                if !to_ppm.is_finite() {
                    return Err(jeol_err(format!("{axis}_freq")));
                }
                if n > 1 && step == 0.0 {
                    return Err(jeol_err("data_axis_start equals data_axis_stop"));
                }
                let mut ppm_axis: Vec<f64> =
                    (0..n).map(|k| (start + step * k as f64) * to_ppm).collect();
                let mut real = real;
                let mut imag: Option<Vec<f64>> =
                    imag.map(|im| im.into_iter().map(|v| -v).collect());
                if step > 0.0 {
                    ppm_axis.reverse();
                    real.reverse();
                    if let Some(im) = imag.as_mut() {
                        im.reverse();
                    }
                }
                let sw_hz = sweep
                    .or_else(|| Some(step.abs() * to_ppm * sfo1_mhz * n as f64))
                    .filter(|&v| v.is_finite() && v > 0.0)
                    .ok_or_else(|| jeol_err(format!("{axis}_sweep")))?;
                (None, Some(JeolSpectrum { real, imag }), ppm_axis, sw_hz)
            }
            other => return Err(jeol_err(format!("unsupported data axis unit {other:?}"))),
        };
        if ppm_axis.iter().any(|v| !v.is_finite()) {
            return Err(jeol_err("ppm axis is not finite"));
        }

        let nucleus = text(&format!("{axis}_domain")).map(normalize_jeol_nucleus);
        let irradiation = text("irr_domain").or_else(|| text("irrad_domain"));
        Ok(Self {
            fid,
            spectrum,
            ppm_axis,
            sfo1_mhz,
            sw_hz,
            carrier_ppm,
            nucleus: nucleus.unwrap_or_default(),
            irradiation_nucleus: irradiation.map(normalize_jeol_nucleus),
            solvent: text("solvent").map(str::to_string),
            digital_filter_points: digital_filter_points(&params),
            sha256: sha256_hex(bytes),
            header,
            params,
        })
    }

    /// `true` when the file holds a FID rather than a processed spectrum.
    #[must_use]
    pub fn is_fid(&self) -> bool {
        self.fid.is_some()
    }
}

/// Decode the valid slice of the real block and, for complex data, the imaginary block.
fn read_samples(
    bytes: &[u8],
    header: &JeolJdfHeader,
) -> Result<(Vec<f64>, Option<Vec<f64>>), SpectraIoError> {
    let width = header.data_type.width();
    // At most 2 * 4 Mi * 8 bytes, so these products cannot overflow.
    let block_bytes = header.data_points * width;
    let need = block_bytes * if header.is_complex() { 2 } else { 1 };
    if header.data_length < need as u64 {
        return Err(SpectraIoError::Truncated {
            what: "jeol jdf data_length".to_string(),
            bytes: usize::try_from(header.data_length).unwrap_or(usize::MAX),
            width: need,
        });
    }
    if header.data_start < JEOL_HEADER_BYTES {
        return Err(jeol_err(format!("data_start ({}) is inside the header", header.data_start)));
    }
    let data = header
        .data_start
        .checked_add(need)
        .and_then(|end| bytes.get(header.data_start..end))
        .ok_or_else(|| SpectraIoError::Truncated {
            what: "jeol jdf samples".to_string(),
            bytes: bytes.len(),
            width: header.data_start.saturating_add(need),
        })?;

    let valid = header.data_offset_start * width..(header.data_offset_stop + 1) * width;
    let decode = |block: &[u8]| -> Result<Vec<f64>, SpectraIoError> {
        let v = decode_samples(
            &block[valid.clone()],
            header.data_type,
            header.byte_order,
            "jeol jdf samples",
        )?;
        if v.iter().any(|s| !s.is_finite()) {
            return Err(jeol_err("non-finite sample"));
        }
        Ok(v)
    };
    let real = decode(&data[..block_bytes])?;
    let imag = header.is_complex().then(|| decode(&data[block_bytes..])).transpose()?;
    Ok((real, imag))
}

fn parse_parameters(
    bytes: &[u8],
    header: &JeolJdfHeader,
) -> Result<BTreeMap<String, JeolParam>, SpectraIoError> {
    let order = header.byte_order;
    let start = header.param_start;
    if start < JEOL_HEADER_BYTES {
        return Err(jeol_err(format!("param_start ({start}) is inside the header")));
    }
    // Reading the whole preamble first also proves that `start` is a sane offset.
    array_at::<PARAM_PREAMBLE_BYTES>(bytes, start, "parameter table")?;
    let word = |i: usize| u32_at(bytes, start + 4 * i, order, "parameter table");
    let (record_size, low, high) = (word(0)?, word(1)?, word(2)?);
    if record_size as usize != PARAM_RECORD_BYTES {
        return Err(jeol_err(format!("parameter record size {record_size} is not 64")));
    }
    // `high_index` is inclusive; use checked arithmetic so 32-bit wasm32 cannot wrap `u32::MAX + 1`.
    let count = high
        .checked_sub(low)
        .and_then(|c| usize::try_from(c).ok()?.checked_add(1))
        .ok_or_else(|| jeol_err(format!("parameter index range {low}..={high}")))?;

    let first = start + PARAM_PREAMBLE_BYTES;
    let table = count
        .checked_mul(PARAM_RECORD_BYTES)
        .and_then(|len| first.checked_add(len))
        .and_then(|end| bytes.get(first..end))
        .ok_or_else(|| SpectraIoError::Truncated {
            what: "jeol jdf parameter table".to_string(),
            bytes: bytes.len(),
            width: first.saturating_add(count.saturating_mul(PARAM_RECORD_BYTES)),
        })?;

    let mut params = BTreeMap::new();
    for rec in table.as_chunks::<PARAM_RECORD_BYTES>().0 {
        // Record: class[4], scaler i16, units[5][2], value[16], value type i32, name[28].
        let int = |offset: usize| -> Result<i32, SpectraIoError> {
            u32_at(rec, offset, order, "parameter").map(|v| i32::from_ne_bytes(v.to_ne_bytes()))
        };
        let float = |offset: usize| f64_at(rec, offset, order, "parameter");
        let value = match int(32)? {
            0 => JeolValue::Text(text_field(&rec[16..32])),
            1 => JeolValue::Integer(int(16)?),
            2 => JeolValue::Float(float(16)?),
            3 => JeolValue::Complex(float(16)?, float(24)?),
            4 => JeolValue::Infinity(int(16)?),
            _ => continue,
        };
        let mut name = text_field(&rec[36..64]).to_lowercase();
        name.retain(|c| c != ' ');
        if name.is_empty() {
            continue;
        }
        let scaler = [rec[4], rec[5]];
        let scaler = match order {
            ByteOrder::Big => i16::from_be_bytes(scaler),
            ByteOrder::Little => i16::from_le_bytes(scaler),
        };
        let unit = JeolUnit::from_bytes([rec[6], rec[7]]);
        params.insert(name, JeolParam { value, scaler, unit });
    }
    Ok(params)
}

/// Group delay in complex points of the cascaded symmetric FIR decimation filter.
///
/// `orders` is `"<stages> <taps>.."` and `factors` lists each stage's decimation. Stage `i` delays
/// by `(taps[i] - 1) / 2` of its input samples, which are `factors[i..].product()` times finer
/// than the output.
fn digital_filter_points(params: &BTreeMap<String, JeolParam>) -> Option<f64> {
    let numbers = |name: &str| -> Option<Vec<u32>> {
        params.get(name)?.text()?.split_whitespace().map(|t| t.parse().ok()).collect()
    };
    if params
        .get("digital_filter")
        .and_then(JeolParam::text)
        .is_some_and(|flag| flag.eq_ignore_ascii_case("false"))
    {
        return None;
    }
    let (orders, factors) = (numbers("orders")?, numbers("factors")?);
    let (&stages, taps) = orders.split_first()?;
    if stages == 0
        || taps.len() != stages as usize
        || factors.len() != taps.len()
        || taps.contains(&0)
        || factors.contains(&0)
    {
        return None;
    }
    let mut oversampling = 1.0;
    let mut twice_delay = 0.0;
    for (&tap, &factor) in taps.iter().zip(&factors).rev() {
        oversampling *= f64::from(factor);
        twice_delay += f64::from(tap - 1) / oversampling;
    }
    let delay = 0.5 * twice_delay;
    delay.is_finite().then_some(delay)
}

/// Normalize a JEOL domain name (`"Proton"` to `"1H"`, `"Carbon13"` to `"13C"`).
///
/// Names that are already in mass-symbol form, and names that are not recognized, are kept.
#[must_use]
pub fn normalize_jeol_nucleus(domain: &str) -> String {
    const ELEMENTS: [(&str, &str); 36] = [
        ("hydrogen", "H"),
        ("lithium", "Li"),
        ("beryllium", "Be"),
        ("boron", "B"),
        ("carbon", "C"),
        ("nitrogen", "N"),
        ("oxygen", "O"),
        ("fluorine", "F"),
        ("sodium", "Na"),
        ("magnesium", "Mg"),
        ("aluminum", "Al"),
        ("aluminium", "Al"),
        ("silicon", "Si"),
        ("phosphorus", "P"),
        ("sulfur", "S"),
        ("chlorine", "Cl"),
        ("potassium", "K"),
        ("vanadium", "V"),
        ("manganese", "Mn"),
        ("iron", "Fe"),
        ("cobalt", "Co"),
        ("copper", "Cu"),
        ("zinc", "Zn"),
        ("selenium", "Se"),
        ("bromine", "Br"),
        ("yttrium", "Y"),
        ("rhodium", "Rh"),
        ("silver", "Ag"),
        ("cadmium", "Cd"),
        ("tin", "Sn"),
        ("tellurium", "Te"),
        ("xenon", "Xe"),
        ("tungsten", "W"),
        ("platinum", "Pt"),
        ("mercury", "Hg"),
        ("lead", "Pb"),
    ];
    let name = domain.trim();
    let lower = name.to_ascii_lowercase();
    match lower.as_str() {
        "proton" => return "1H".to_string(),
        "deuterium" => return "2H".to_string(),
        "tritium" => return "3H".to_string(),
        _ => {}
    }
    let element = lower.trim_end_matches(|c: char| c.is_ascii_digit());
    let mass = &lower[element.len()..];
    if !mass.is_empty()
        && let Some((_, symbol)) = ELEMENTS.iter().find(|(long, _)| *long == element)
    {
        return format!("{mass}{symbol}");
    }
    normalize_varian_nucleus(name)
}

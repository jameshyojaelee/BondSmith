//! NMRPipe 2D reader (`.ft2`, `.ft1`, `.fid`).
//!
//! A file is a 512-word (2048-byte) header of 32-bit IEEE floats followed by 32-bit float data.
//! The header has no conventional magic number; the byte order is recognised from two constants
//! that every writer stores: word 1 (`FDFLTFORMAT`) is the *number* `0xEEEEEEEE`
//! (`4008636160.0`, not that bit pattern) and word 2 (`FDFLTORDER`) is `2.345`.
//!
//! The matrix is always returned as `F1` rows by `F2` columns. In a transposed file
//! (`FDTRANSPOSED = 1`) `FDSIZE` counts `F1` points and `FDSPECNUM` counts `F2` vectors, so
//! those are transposed back.

use std::path::{Path, PathBuf};

use serde::Serialize;

use crate::bruker::{ByteOrder, read_file_bounded};
use crate::bruker2d::{MAX_2D_DIM as BRUKER_MAX_2D_DIM, Processed2DMatrix};
use crate::error::SpectraIoError;

/// Maximum NMRPipe file size accepted (`256 MiB`).
pub const MAX_NMRPIPE_BYTES: usize = 256 * 1024 * 1024;

/// Alias for [`MAX_NMRPIPE_BYTES`] (`256 MiB`).
pub const MAX_2D_BYTES: usize = MAX_NMRPIPE_BYTES;

/// Maximum points allowed along either 2D axis (`16_384`).
pub const MAX_2D_DIM: usize = BRUKER_MAX_2D_DIM;

/// Size of the fixed NMRPipe header (512 four-byte words).
pub const NMRPIPE_HEADER_BYTES: usize = 2048;

/// `FDFLTFORMAT` for IEEE floats: the integer `0xEEEE_EEEE` rounded to `f32`.
const FLT_FORMAT_IEEE: f32 = 4_008_636_160.0;
/// `FDFLTORDER`: reads back as this value only in the correct byte order.
const FLT_ORDER: f32 = 2.345;

const HEADER: &str = "nmrpipe header";

/// Word offsets into the header.
mod word {
    pub const MAGIC: usize = 0;
    pub const FLT_FORMAT: usize = 1;
    pub const FLT_ORDER: usize = 2;
    pub const DIM_COUNT: usize = 9;
    pub const F2_LABEL: usize = 16;
    pub const F1_LABEL: usize = 18;
    pub const DIM_ORDER_1: usize = 24;
    pub const DIM_ORDER_2: usize = 25;
    pub const DIM_ORDER_3: usize = 26;
    pub const DIM_ORDER_4: usize = 27;
    pub const F1_QUAD_FLAG: usize = 55;
    pub const F2_QUAD_FLAG: usize = 56;
    pub const SIZE: usize = 99;
    pub const F2_SW: usize = 100;
    pub const F2_ORIG: usize = 101;
    pub const QUAD_FLAG: usize = 106;
    pub const F2_OBS: usize = 119;
    pub const F1_OBS: usize = 218;
    pub const SPEC_NUM: usize = 219;
    pub const F2_FT_FLAG: usize = 220;
    pub const TRANSPOSED: usize = 221;
    pub const F1_FT_FLAG: usize = 222;
    pub const F1_SW: usize = 229;
    pub const F1_ORIG: usize = 249;
    pub const FILE_COUNT: usize = 442;
}

/// One dimension as described by the header.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct NmrPipeAxis {
    /// `FDFnLABEL`, verbatim (often a nucleus such as `1H`, but free text such as `HN` occurs).
    pub label: String,
    /// `FDFnSW`: spectral width (Hz).
    pub sw_hz: f64,
    /// `FDFnOBS`: observe frequency (MHz).
    pub obs_mhz: f64,
    /// `FDFnORIG`: frequency of the **last** (lowest-ppm) point (Hz).
    pub orig_hz: f64,
    /// `FDFnQUADFLAG != 1`: the dimension holds complex points.
    pub is_complex: bool,
    /// `FDFnFTFLAG != 0`: Fourier transformed. Time-domain dimensions have only a nominal axis.
    pub is_frequency: bool,
}

impl NmrPipeAxis {
    /// ppm of `n` evenly spaced points, highest first:
    /// `(ORIG + SW * (n - 1 - k) / n) / OBS`.
    #[must_use]
    pub fn ppm_axis(&self, n: usize) -> Vec<f64> {
        if n == 0 {
            return Vec::new();
        }
        let step = self.sw_hz / n as f64;
        (0..n)
            .rev()
            .map(|from_last| (self.orig_hz + step * from_last as f64) / self.obs_mhz)
            .collect()
    }
}

/// The header fields that determine shape, layout and axes.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct NmrPipeHeader {
    /// Byte order of the whole file.
    pub byte_order: ByteOrder,
    /// `FDSIZE` as stored: points per vector (complex points count once).
    pub fd_size: usize,
    /// `FDSPECNUM` as stored: number of vectors.
    pub fd_spec_num: usize,
    /// `FDQUADFLAG` as stored: `0` when any dimension is complex, `1` when all are real.
    pub fd_quad_flag: f64,
    /// `true` when the file stores `F1` vectors instead of `F2` vectors.
    pub transposed: bool,
    /// Direct dimension.
    pub f2: NmrPipeAxis,
    /// Indirect dimension.
    pub f1: NmrPipeAxis,
}

/// A 2D NMRPipe data set.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct NmrPipe2D {
    /// Parsed header.
    pub header: NmrPipeHeader,
    /// `F2`-real part as `F1` rows by `F2` columns, whatever the file orientation.
    ///
    /// When `header.f1.is_complex`, rows alternate `F1`-real, `F1`-imaginary. The ppm axes match
    /// the matrix dimensions; for a dimension that is not Fourier transformed they only describe
    /// the nominal spectral window (see [`Self::is_frequency_domain`]).
    pub matrix: Processed2DMatrix,
    /// `F2`-imaginary part with the same layout, when `F2` is complex.
    pub imag: Option<Vec<f64>>,
}

impl NmrPipe2D {
    /// Read a 2D NMRPipe file.
    ///
    /// # Errors
    /// I/O errors, [`SpectraIoError::TooLarge`] above [`MAX_NMRPIPE_BYTES`], and everything
    /// [`Self::from_bytes`] rejects.
    pub fn read(path: impl AsRef<Path>) -> Result<Self, SpectraIoError> {
        Self::from_bytes(&read_file_bounded(path.as_ref(), MAX_NMRPIPE_BYTES)?)
    }

    /// Parse a complete 2D NMRPipe file held in memory.
    ///
    /// # Errors
    /// [`SpectraIoError::TooLarge`] above [`MAX_NMRPIPE_BYTES`], [`SpectraIoError::Truncated`]
    /// for a short header, short data body, or partial sample, and
    /// [`SpectraIoError::MissingParameter`] when the header is not NMRPipe, is not 2D, has
    /// unusable or non-finite parameters/samples, or declares a shape that exceeds
    /// [`MAX_2D_DIM`] or does not match the data length.
    pub fn from_bytes(bytes: &[u8]) -> Result<Self, SpectraIoError> {
        if bytes.len() > MAX_NMRPIPE_BYTES {
            return Err(SpectraIoError::TooLarge {
                path: PathBuf::from("<nmrpipe>"),
                actual_bytes: bytes.len() as u64,
                max_bytes: MAX_NMRPIPE_BYTES,
            });
        }
        let Some((head, body)) = bytes.split_at_checked(NMRPIPE_HEADER_BYTES) else {
            return Err(SpectraIoError::Truncated {
                what: HEADER.to_string(),
                bytes: bytes.len(),
                width: NMRPIPE_HEADER_BYTES,
            });
        };
        if !body.len().is_multiple_of(4) {
            return Err(SpectraIoError::Truncated {
                what: "nmrpipe data".to_string(),
                bytes: body.len(),
                width: 4,
            });
        }
        let header = NmrPipeHeader::parse(head)?;
        let vectors = header.vectors_on_disk(body.len() / 4)?;
        let (rows_f1, cols_f2) = header.output_shape(vectors);
        if !(1..=MAX_2D_DIM).contains(&rows_f1) {
            return Err(SpectraIoError::missing(
                HEADER,
                if header.transposed { "FDSIZE" } else { "FDSPECNUM" },
            ));
        }
        if !(1..=MAX_2D_DIM).contains(&cols_f2) {
            return Err(SpectraIoError::missing(
                HEADER,
                if header.transposed { "FDSPECNUM" } else { "FDSIZE" },
            ));
        }
        let arranged = header.arrange(body, vectors)?;
        let f2_ppm_axis = header.f2.ppm_axis(arranged.cols_f2);
        if !f2_ppm_axis.iter().all(|v| v.is_finite()) {
            return Err(SpectraIoError::missing(HEADER, "FDF2SW"));
        }
        let f1_ppm_axis = if header.f1.is_complex {
            header
                .f1
                .ppm_axis(arranged.rows_f1 / 2)
                .into_iter()
                .flat_map(|p| [p, p])
                .collect()
        } else {
            header.f1.ppm_axis(arranged.rows_f1)
        };
        if !f1_ppm_axis.iter().all(|v| v.is_finite()) {
            return Err(SpectraIoError::missing(HEADER, "FDF1SW"));
        }
        Ok(Self {
            matrix: Processed2DMatrix {
                rows_f1: arranged.rows_f1,
                cols_f2: arranged.cols_f2,
                f2_ppm_axis,
                f1_ppm_axis,
                data: arranged.real,
                f2_nucleus: header.f2.label.clone(),
                f1_nucleus: header.f1.label.clone(),
                // The format does not record the pulse program.
                is_phase_edited: false,
            },
            imag: arranged.imag,
            header,
        })
    }

    /// Serialize this 2D NMRPipe dataset back to a 2048-byte header + 32-bit float body in
    /// `self.header.byte_order`.
    ///
    /// # Errors
    /// Returns [`SpectraIoError::MissingParameter`] when dimensions, buffer lengths, or axis
    /// parameters are inconsistent or non-finite, or [`SpectraIoError::TooLarge`] if the output
    /// would exceed [`MAX_NMRPIPE_BYTES`].
    pub fn to_bytes(&self) -> Result<Vec<u8>, SpectraIoError> {
        let rows = self.matrix.rows_f1;
        let cols = self.matrix.cols_f2;
        if !(1..=MAX_2D_DIM).contains(&rows) || !(1..=MAX_2D_DIM).contains(&cols) {
            return Err(SpectraIoError::missing(HEADER, "FDSIZE"));
        }
        if self.matrix.data.len() != rows * cols {
            return Err(SpectraIoError::missing("nmrpipe data", "length mismatch"));
        }
        let imag_slice = if self.header.f2.is_complex {
            let Some(im) = self.imag.as_deref() else {
                return Err(SpectraIoError::missing("nmrpipe data", "missing imaginary plane"));
            };
            if im.len() != rows * cols {
                return Err(SpectraIoError::missing("nmrpipe data", "imaginary length mismatch"));
            }
            Some(im)
        } else {
            None
        };
        let f1_parts = if self.header.f1.is_complex { 2 } else { 1 };
        let f2_parts = if self.header.f2.is_complex { 2 } else { 1 };
        if self.header.f1.is_complex && !rows.is_multiple_of(2) {
            return Err(SpectraIoError::missing(HEADER, "FDSIZE (odd complex F1 row count)"));
        }

        let (fd_size, fd_spec_num) = if self.header.transposed {
            let spec_num = if self.header.f1.is_complex {
                cols * f2_parts
            } else {
                cols
            };
            (rows / f1_parts, spec_num)
        } else {
            let spec_num = if !self.header.f2.is_complex && self.header.f1.is_complex {
                rows / 2
            } else {
                rows
            };
            (cols, spec_num)
        };
        if !(1..=MAX_2D_DIM).contains(&fd_size) || !(1..=MAX_2D_DIM).contains(&fd_spec_num) {
            return Err(SpectraIoError::missing(HEADER, "FDSIZE"));
        }
        let total_floats = rows
            .checked_mul(cols)
            .and_then(|n| n.checked_mul(f2_parts))
            .ok_or_else(|| SpectraIoError::missing(HEADER, "FDSIZE"))?;
        let total_bytes = NMRPIPE_HEADER_BYTES
            .checked_add(total_floats.saturating_mul(4))
            .ok_or_else(|| SpectraIoError::missing(HEADER, "FDSIZE"))?;
        if total_bytes > MAX_NMRPIPE_BYTES {
            return Err(SpectraIoError::TooLarge {
                path: PathBuf::from("<nmrpipe>"),
                actual_bytes: total_bytes as u64,
                max_bytes: MAX_NMRPIPE_BYTES,
            });
        }

        let order = self.header.byte_order;
        let mut head = [0u8; NMRPIPE_HEADER_BYTES];
        let set_f32 = |buf: &mut [u8], idx: usize, val: f32| {
            let bytes = match order {
                ByteOrder::Little => val.to_le_bytes(),
                ByteOrder::Big => val.to_be_bytes(),
            };
            buf[idx * 4..idx * 4 + 4].copy_from_slice(&bytes);
        };
        let set_label = |buf: &mut [u8], idx: usize, label: &str| {
            let b = label.as_bytes();
            let n = b.len().min(8);
            buf[idx * 4..idx * 4 + n].copy_from_slice(&b[..n]);
        };

        let check_pos = |v: f64, key: &str| -> Result<f32, SpectraIoError> {
            if !(v.is_finite() && v > 0.0) {
                return Err(SpectraIoError::missing(HEADER, key));
            }
            #[allow(clippy::cast_possible_truncation)]
            let f = v as f32;
            if !(f.is_finite() && f > 0.0) {
                return Err(SpectraIoError::missing(HEADER, key));
            }
            Ok(f)
        };
        let check_fin = |v: f64, key: &str| -> Result<f32, SpectraIoError> {
            if !v.is_finite() {
                return Err(SpectraIoError::missing(HEADER, key));
            }
            #[allow(clippy::cast_possible_truncation)]
            let f = v as f32;
            if !f.is_finite() {
                return Err(SpectraIoError::missing(HEADER, key));
            }
            Ok(f)
        };

        set_f32(&mut head, word::MAGIC, 0.0);
        set_f32(&mut head, word::FLT_FORMAT, FLT_FORMAT_IEEE);
        set_f32(&mut head, word::FLT_ORDER, FLT_ORDER);
        set_f32(&mut head, word::DIM_COUNT, 2.0);
        set_label(&mut head, word::F2_LABEL, &self.header.f2.label);
        set_label(&mut head, word::F1_LABEL, &self.header.f1.label);
        set_f32(
            &mut head,
            word::DIM_ORDER_1,
            if self.header.transposed { 1.0 } else { 2.0 },
        );
        set_f32(
            &mut head,
            word::DIM_ORDER_2,
            if self.header.transposed { 2.0 } else { 1.0 },
        );
        set_f32(&mut head, word::DIM_ORDER_3, 3.0);
        set_f32(&mut head, word::DIM_ORDER_4, 4.0);
        set_f32(
            &mut head,
            word::F1_QUAD_FLAG,
            if self.header.f1.is_complex { 0.0 } else { 1.0 },
        );
        set_f32(
            &mut head,
            word::F2_QUAD_FLAG,
            if self.header.f2.is_complex { 0.0 } else { 1.0 },
        );
        set_f32(&mut head, word::SIZE, fd_size as f32);
        set_f32(&mut head, word::F2_SW, check_pos(self.header.f2.sw_hz, "FDF2SW")?);
        set_f32(&mut head, word::F2_ORIG, check_fin(self.header.f2.orig_hz, "FDF2ORIG")?);
        let quad_flag = if self.header.f1.is_complex || self.header.f2.is_complex {
            0.0
        } else {
            1.0
        };
        set_f32(&mut head, word::QUAD_FLAG, quad_flag);
        set_f32(&mut head, word::F2_OBS, check_pos(self.header.f2.obs_mhz, "FDF2OBS")?);
        set_f32(&mut head, word::F1_OBS, check_pos(self.header.f1.obs_mhz, "FDF1OBS")?);
        set_f32(&mut head, word::SPEC_NUM, fd_spec_num as f32);
        set_f32(
            &mut head,
            word::F2_FT_FLAG,
            if self.header.f2.is_frequency { 1.0 } else { 0.0 },
        );
        set_f32(
            &mut head,
            word::TRANSPOSED,
            if self.header.transposed { 1.0 } else { 0.0 },
        );
        set_f32(
            &mut head,
            word::F1_FT_FLAG,
            if self.header.f1.is_frequency { 1.0 } else { 0.0 },
        );
        set_f32(&mut head, word::F1_SW, check_pos(self.header.f1.sw_hz, "FDF1SW")?);
        set_f32(&mut head, word::F1_ORIG, check_fin(self.header.f1.orig_hz, "FDF1ORIG")?);
        set_f32(&mut head, word::FILE_COUNT, 1.0);

        let mut out = Vec::with_capacity(total_bytes);
        out.extend_from_slice(&head);
        let push_sample = |dst: &mut Vec<u8>, v: f64| -> Result<(), SpectraIoError> {
            if !v.is_finite() {
                return Err(SpectraIoError::missing("nmrpipe data", "non-finite sample"));
            }
            #[allow(clippy::cast_possible_truncation)]
            let f = v as f32;
            if !f.is_finite() {
                return Err(SpectraIoError::missing("nmrpipe data", "non-finite sample"));
            }
            let bytes = match order {
                ByteOrder::Little => f.to_le_bytes(),
                ByteOrder::Big => f.to_be_bytes(),
            };
            dst.extend_from_slice(&bytes);
            Ok(())
        };

        if !self.header.transposed {
            for r in 0..rows {
                let row_start = r * cols;
                for &v in &self.matrix.data[row_start..row_start + cols] {
                    push_sample(&mut out, v)?;
                }
                if let Some(im) = imag_slice {
                    for &v in &im[row_start..row_start + cols] {
                        push_sample(&mut out, v)?;
                    }
                }
            }
        } else {
            for c in 0..cols {
                for f2_part in 0..f2_parts {
                    let plane = if f2_part == 0 {
                        self.matrix.data.as_slice()
                    } else {
                        imag_slice.expect("imag_slice present when f2_parts == 2")
                    };
                    for f1_part in 0..f1_parts {
                        for k in 0..fd_size {
                            let r = k * f1_parts + f1_part;
                            push_sample(&mut out, plane[r * cols + c])?;
                        }
                    }
                }
            }
        }
        Ok(out)
    }

    /// `true` when both dimensions are Fourier transformed and `matrix` is a real spectrum.
    #[must_use]
    pub fn is_frequency_domain(&self) -> bool {
        self.header.f1.is_frequency && self.header.f2.is_frequency && !self.header.f1.is_complex
    }
}

fn float_at(bytes: &[u8], index: usize, order: ByteOrder) -> f32 {
    let at = index * 4;
    match bytes.get(at..at + 4) {
        Some(&[a, b, c, d]) => match order {
            ByteOrder::Little => f32::from_le_bytes([a, b, c, d]),
            ByteOrder::Big => f32::from_be_bytes([a, b, c, d]),
        },
        _ => f32::NAN,
    }
}

/// A header float that must be a positive whole number within `1..=`[`MAX_2D_DIM`].
fn as_count(v: f32) -> Option<usize> {
    if v.is_finite() && v.fract() == 0.0 && (1.0..=MAX_2D_DIM as f32).contains(&v) {
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        return Some(v as usize);
    }
    None
}

fn word_is_all_zero(head: &[u8], index: usize) -> bool {
    head.get(index * 4..index * 4 + 4) == Some(&[0, 0, 0, 0])
}

fn detect_byte_order(head: &[u8]) -> Option<ByteOrder> {
    const ORDERS: [ByteOrder; 2] = [ByteOrder::Little, ByteOrder::Big];
    let word = |index, order| float_at(head, index, order);
    let format_ok = |o| word_is_all_zero(head, word::FLT_FORMAT) || word(word::FLT_FORMAT, o) == FLT_FORMAT_IEEE;
    let order_ok = |o| {
        word_is_all_zero(head, word::FLT_ORDER)
            || (word(word::FLT_ORDER, o) - FLT_ORDER).abs() < 1e-6
    };

    ORDERS
        .into_iter()
        .find(|&o| (word(word::FLT_ORDER, o) - FLT_ORDER).abs() < 1e-6 && format_ok(o))
        .or_else(|| {
            ORDERS
                .into_iter()
                .find(|&o| word(word::FLT_FORMAT, o) == FLT_FORMAT_IEEE && order_ok(o))
        })
        .or_else(|| {
            // Writers that leave both constants unset (all-zero): small whole numbers are only
            // whole in the right byte order.
            if !word_is_all_zero(head, word::FLT_FORMAT) || !word_is_all_zero(head, word::FLT_ORDER)
            {
                return None;
            }
            ORDERS.into_iter().find(|&o| {
                word(word::DIM_COUNT, o) == 2.0
                    && as_count(word(word::SIZE, o)).is_some()
                    && as_count(word(word::SPEC_NUM, o)).is_some()
            })
        })
}

/// Eight-byte text field. Text is stored as bytes, so it is not affected by the byte order;
/// files whose every word was swapped wholesale are recognised by a leading NUL.
fn label_at(head: &[u8], index: usize) -> String {
    let mut raw = [0u8; 8];
    if let Some(field) = head.get(index * 4..index * 4 + 8) {
        raw.copy_from_slice(field);
    }
    if raw[0] == 0 {
        raw[..4].reverse();
        raw[4..].reverse();
    }
    raw.iter()
        .take_while(|&&b| b != 0)
        .map(|&b| char::from(b))
        .filter(|c| !c.is_control())
        .collect::<String>()
        .trim()
        .to_string()
}

impl NmrPipeHeader {
    fn parse(head: &[u8]) -> Result<Self, SpectraIoError> {
        let invalid = |key: &str| SpectraIoError::missing(HEADER, key);
        // FDMAGIC must be exact 0.0 (all-zero bits in either byte order; rejects -0.0 and NaN).
        if !word_is_all_zero(head, word::MAGIC) {
            return Err(invalid("FDMAGIC"));
        }
        let byte_order = detect_byte_order(head).ok_or_else(|| invalid("FDFLTORDER"))?;
        let get = |index| float_at(head, index, byte_order);
        let count = |index, key| as_count(get(index)).ok_or_else(|| invalid(key));
        let finite = |index, key| {
            let v = f64::from(get(index));
            if v.is_finite() { Ok(v) } else { Err(invalid(key)) }
        };
        let positive = |index, key| {
            finite(index, key).and_then(|v| if v > 0.0 { Ok(v) } else { Err(invalid(key)) })
        };

        if get(word::DIM_COUNT) != 2.0 {
            return Err(invalid("FDDIMCOUNT (only 2D files are supported)"));
        }
        let transposed_word = finite(word::TRANSPOSED, "FDTRANSPOSED")?;
        if transposed_word != 0.0 && transposed_word != 1.0 {
            return Err(invalid("FDTRANSPOSED"));
        }
        let transposed_flag = transposed_word == 1.0;
        let dim_order_1 = finite(word::DIM_ORDER_1, "FDDIMORDER1")?;
        let transposed = match dim_order_1 {
            // 0.0 means unset; otherwise FDDIMORDER1 names the dimension stored along each vector.
            0.0 => transposed_flag,
            v if v == 1.0 || v == 2.0 => {
                if (v == 1.0) != transposed_flag {
                    return Err(invalid("FDDIMORDER1 (contradicts FDTRANSPOSED)"));
                }
                transposed_flag
            }
            _ => return Err(invalid("FDDIMORDER1")),
        };
        let f2_quad = finite(word::F2_QUAD_FLAG, "FDF2QUADFLAG")?;
        let f2_ft = finite(word::F2_FT_FLAG, "FDF2FTFLAG")?;
        let f1_quad = finite(word::F1_QUAD_FLAG, "FDF1QUADFLAG")?;
        let f1_ft = finite(word::F1_FT_FLAG, "FDF1FTFLAG")?;
        Ok(Self {
            byte_order,
            fd_size: count(word::SIZE, "FDSIZE")?,
            fd_spec_num: count(word::SPEC_NUM, "FDSPECNUM")?,
            fd_quad_flag: finite(word::QUAD_FLAG, "FDQUADFLAG")?,
            transposed,
            f2: NmrPipeAxis {
                label: label_at(head, word::F2_LABEL),
                sw_hz: positive(word::F2_SW, "FDF2SW")?,
                obs_mhz: positive(word::F2_OBS, "FDF2OBS")?,
                orig_hz: finite(word::F2_ORIG, "FDF2ORIG")?,
                is_complex: f2_quad != 1.0,
                is_frequency: f2_ft != 0.0,
            },
            f1: NmrPipeAxis {
                label: label_at(head, word::F1_LABEL),
                sw_hz: positive(word::F1_SW, "FDF1SW")?,
                obs_mhz: positive(word::F1_OBS, "FDF1OBS")?,
                orig_hz: finite(word::F1_ORIG, "FDF1ORIG")?,
                is_complex: f1_quad != 1.0,
                is_frequency: f1_ft != 0.0,
            },
        })
    }

    /// The dimension stored along each vector, and the one that indexes vectors.
    fn fast_and_slow(&self) -> (&NmrPipeAxis, &NmrPipeAxis) {
        if self.transposed {
            (&self.f1, &self.f2)
        } else {
            (&self.f2, &self.f1)
        }
    }

    /// Floats per stored vector: a complex vector is its real half, then its imaginary half.
    fn vector_len(&self) -> usize {
        let parts = if self.fast_and_slow().0.is_complex { 2 } else { 1 };
        self.fd_size * parts
    }

    /// Number of real vectors in the file, validated against the actual data length.
    fn vectors_on_disk(&self, floats: usize) -> Result<usize, SpectraIoError> {
        let (_, slow) = self.fast_and_slow();
        // When the slow dimension is complex, FDSPECNUM may count either total vectors or complex
        // points (half the vectors). Data length resolves it.
        let halved = slow.is_complex;
        let min_floats = self.fd_spec_num as u64 * self.vector_len() as u64;
        if (floats as u64) < min_floats {
            return Err(SpectraIoError::Truncated {
                what: format!(
                    "nmrpipe data (expected at least {} bytes for {} x {})",
                    min_floats.saturating_mul(4),
                    self.fd_spec_num,
                    self.fd_size
                ),
                bytes: floats.saturating_mul(4),
                width: self.vector_len().saturating_mul(4).max(4),
            });
        }
        let vectors = [1, 2]
            .into_iter()
            .take(if halved { 2 } else { 1 })
            .map(|parts| self.fd_spec_num * parts)
            .find(|&n| n as u64 * self.vector_len() as u64 == floats as u64);
        let Some(vectors) = vectors else {
            return Err(SpectraIoError::missing(
                HEADER,
                &format!(
                    "FDSIZE x FDSPECNUM ({} x {} does not match {floats} stored samples)",
                    self.fd_size, self.fd_spec_num
                ),
            ));
        };
        if slow.is_complex && !vectors.is_multiple_of(2) {
            return Err(SpectraIoError::missing(HEADER, "FDSPECNUM (unpaired complex vector)"));
        }
        Ok(vectors)
    }

    /// Output `(rows_f1, cols_f2)` shape produced by [`Self::arrange`] for `vectors`.
    fn output_shape(&self, vectors: usize) -> (usize, usize) {
        if !self.transposed {
            (vectors, self.fd_size)
        } else {
            let f1_parts = if self.f1.is_complex { 2 } else { 1 };
            let f2_parts = if self.f2.is_complex { 2 } else { 1 };
            (self.fd_size * f1_parts, vectors / f2_parts)
        }
    }

    /// Lay the stored vectors out as `F1` rows by `F2` columns.
    fn arrange(&self, body: &[u8], vectors: usize) -> Result<Arranged2D, SpectraIoError> {
        let len = self.vector_len();
        let at = |vector: usize, i: usize| -> Result<f64, SpectraIoError> {
            let v = f64::from(float_at(body, vector * len + i, self.byte_order));
            if !v.is_finite() {
                return Err(SpectraIoError::missing("nmrpipe data", "non-finite sample"));
            }
            Ok(v)
        };
        if !self.transposed {
            let (rows, cols) = (vectors, self.fd_size);
            let collect_part = |offset: usize| -> Result<Vec<f64>, SpectraIoError> {
                let mut out = Vec::with_capacity(rows * cols);
                for r in 0..rows {
                    for c in 0..cols {
                        out.push(at(r, offset + c)?);
                    }
                }
                Ok(out)
            };
            let real = collect_part(0)?;
            let imag = if self.f2.is_complex {
                Some(collect_part(cols)?)
            } else {
                None
            };
            return Ok(Arranged2D { rows_f1: rows, cols_f2: cols, real, imag });
        }
        // Each vector is one F2 point (or one half of a complex F2 point) along F1.
        let f1_parts = if self.f1.is_complex { 2 } else { 1 };
        let f2_parts = if self.f2.is_complex { 2 } else { 1 };
        let (rows, cols) = (self.fd_size * f1_parts, vectors / f2_parts);
        let collect_part = |f2_part: usize| -> Result<Vec<f64>, SpectraIoError> {
            let mut out = Vec::with_capacity(rows * cols);
            for r in 0..rows {
                let along_f1 = (r % f1_parts) * self.fd_size + r / f1_parts;
                for c in 0..cols {
                    out.push(at(c * f2_parts + f2_part, along_f1)?);
                }
            }
            Ok(out)
        };
        let real = collect_part(0)?;
        let imag = if self.f2.is_complex {
            Some(collect_part(1)?)
        } else {
            None
        };
        Ok(Arranged2D { rows_f1: rows, cols_f2: cols, real, imag })
    }
}

struct Arranged2D {
    rows_f1: usize,
    cols_f2: usize,
    real: Vec<f64>,
    imag: Option<Vec<f64>>,
}

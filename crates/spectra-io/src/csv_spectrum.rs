//! Pure-Rust 1D NMR CSV/TSV/whitespace spectrum reader.
//!
//! Auto-detects comma, tab, semicolon, or whitespace delimiters, optional column header rows,
//! `#` comments, and optional imaginary 3rd column, normalizing the ppm axis consistently to
//! descending order (high ppm → low ppm, standard NMR convention) while preserving exact
//! `(ppm, real, imag)` pairings.

use std::fs;
use std::path::{Path, PathBuf};

use serde::Serialize;

use crate::bruker::sha256_hex;
use crate::error::SpectraIoError;

/// Maximum raw CSV/TSV file/text size accepted (`64 MiB`).
pub const MAX_CSV_BYTES: usize = 64 * 1024 * 1024;

/// Maximum number of spectral points accepted in a CSV/TSV spectrum (`2,097,152`).
pub const MAX_CSV_POINTS: usize = 2_097_152;

/// A 1D NMR spectrum read from a CSV, TSV, or whitespace-delimited text file.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct CsvSpectrum1D {
    /// Spectrum title (defaults to filename stem when read from disk, or empty for in-memory parse).
    pub title: String,
    /// Chemical shift axis in ppm, normalized to descending order (`ppm[0] >= ppm[last]`).
    pub ppm_axis: Vec<f64>,
    /// Real spectral intensity values aligned with `ppm_axis`.
    pub real: Vec<f64>,
    /// Optional imaginary spectral intensity values (when a 3rd column is present).
    pub imag: Option<Vec<f64>>,
    /// `true` if the input axis was ascending and was reversed to standard descending NMR order.
    pub was_reversed: bool,
    /// Lower-case hex SHA-256 of the raw file/text bytes.
    pub sha256: String,
}

impl CsvSpectrum1D {
    /// Read and parse a CSV/TSV/whitespace 1D spectrum file from disk.
    ///
    /// # Errors
    /// Returns [`SpectraIoError`] on I/O errors, files larger than [`MAX_CSV_BYTES`], malformed or
    /// non-finite rows, inconsistent column counts, or empty files.
    pub fn read(path: impl AsRef<Path>) -> Result<Self, SpectraIoError> {
        let path = path.as_ref();
        let meta = fs::metadata(path)
            .map_err(|source| SpectraIoError::Io { path: path.to_path_buf(), source })?;
        if meta.len() > MAX_CSV_BYTES as u64 {
            return Err(SpectraIoError::Io {
                path: path.to_path_buf(),
                source: std::io::Error::new(
                    std::io::ErrorKind::InvalidData,
                    format!(
                        "CSV spectrum exceeds maximum allowed size of {MAX_CSV_BYTES} bytes ({} bytes)",
                        meta.len()
                    ),
                ),
            });
        }
        let bytes = fs::read(path)
            .map_err(|source| SpectraIoError::Io { path: path.to_path_buf(), source })?;
        if bytes.len() > MAX_CSV_BYTES {
            return Err(SpectraIoError::Io {
                path: path.to_path_buf(),
                source: std::io::Error::new(
                    std::io::ErrorKind::InvalidData,
                    format!(
                        "CSV spectrum exceeds maximum allowed size of {MAX_CSV_BYTES} bytes ({} bytes)",
                        bytes.len()
                    ),
                ),
            });
        }
        let sha256 = sha256_hex(&bytes);
        let text = match String::from_utf8(bytes) {
            Ok(s) => s,
            Err(e) => e.into_bytes().into_iter().map(char::from).collect(),
        };
        let title = path
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("")
            .to_string();
        parse_csv_with_meta(&text, title, sha256)
    }

    /// Parse a CSV/TSV/whitespace 1D spectrum from an in-memory string.
    ///
    /// # Errors
    /// Returns [`SpectraIoError`] if input exceeds [`MAX_CSV_BYTES`] or [`MAX_CSV_POINTS`],
    /// contains non-finite/corrupt rows, or has no data rows.
    pub fn parse(text: &str) -> Result<Self, SpectraIoError> {
        parse_csv_spectrum(text)
    }
}

/// Parse a CSV, TSV, or whitespace-delimited 1D spectrum from text.
///
/// # Errors
/// Returns [`SpectraIoError`] if the input exceeds [`MAX_CSV_BYTES`] or [`MAX_CSV_POINTS`],
/// contains non-finite or unparsable numeric values, has inconsistent columns, or is empty.
pub fn parse_csv_spectrum(text: &str) -> Result<CsvSpectrum1D, SpectraIoError> {
    if text.len() > MAX_CSV_BYTES {
        return Err(SpectraIoError::Io {
            path: PathBuf::from("<csv>"),
            source: std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                format!(
                    "CSV input exceeds maximum allowed size of {MAX_CSV_BYTES} bytes ({} bytes)",
                    text.len()
                ),
            ),
        });
    }
    let sha256 = sha256_hex(text.as_bytes());
    parse_csv_with_meta(text, String::new(), sha256)
}

fn csv_err(reason: impl Into<String>) -> SpectraIoError {
    SpectraIoError::MissingParameter { file: "csv_spectrum", key: reason.into() }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Delimiter {
    Tab,
    Comma,
    Semicolon,
    Whitespace,
}

fn detect_delimiter(line: &str) -> Delimiter {
    if line.contains('\t') {
        Delimiter::Tab
    } else if line.contains(',') {
        Delimiter::Comma
    } else if line.contains(';') {
        Delimiter::Semicolon
    } else {
        Delimiter::Whitespace
    }
}

fn split_fields(line: &str, delim: Delimiter) -> Vec<&str> {
    let mut fields: Vec<&str> = match delim {
        Delimiter::Tab => line.split('\t').map(str::trim).collect(),
        Delimiter::Comma => line.split(',').map(str::trim).collect(),
        Delimiter::Semicolon => line.split(';').map(str::trim).collect(),
        Delimiter::Whitespace => line.split_whitespace().collect(),
    };
    if !matches!(delim, Delimiter::Whitespace) && fields.last().is_some_and(|s| s.is_empty()) {
        fields.pop();
    }
    fields
}

fn strip_quotes(s: &str) -> &str {
    let t = s.trim();
    if t.len() >= 2 && ((t.starts_with('"') && t.ends_with('"')) || (t.starts_with('\'') && t.ends_with('\''))) {
        &t[1..t.len() - 1]
    } else {
        t
    }
}

fn is_non_finite_literal(s: &str) -> bool {
    let lower = strip_quotes(s).trim().to_ascii_lowercase();
    matches!(
        lower.as_str(),
        "nan" | "+nan" | "-nan" | "inf" | "+inf" | "-inf" | "infinity" | "+infinity" | "-infinity"
    )
}

/// Returns `true` when a row is a text column header (e.g. `ppm,intensity`, `x,y,imag`) rather
/// than a numeric or corrupted numeric data row.
fn is_header_row(fields: &[&str]) -> bool {
    if fields.len() < 2 || fields.len() > 3 {
        return false;
    }
    fields.iter().all(|&raw| {
        let cell = strip_quotes(raw).trim();
        !cell.is_empty()
            && !is_non_finite_literal(cell)
            && cell.parse::<f64>().is_err()
            && cell.chars().any(|c| c.is_ascii_alphabetic())
    })
}

/// Returns `true` when a non-delimited leading line (e.g. `Ethanol 1H NMR Spectrum`) is a
/// text title header before any data or delimited column header.
fn is_title_line(fields: &[&str]) -> bool {
    !fields.is_empty()
        && fields.iter().all(|&raw| {
            let cell = strip_quotes(raw).trim();
            !cell.is_empty() && !is_non_finite_literal(cell) && cell.parse::<f64>().is_err()
        })
        && fields
            .iter()
            .any(|&raw| strip_quotes(raw).chars().any(|c| c.is_ascii_alphabetic()))
}

fn parse_finite_cell(raw: &str, line_no: usize, col: &str) -> Result<f64, SpectraIoError> {
    let trimmed = strip_quotes(raw).trim();
    let v = trimmed
        .parse::<f64>()
        .map_err(|_| csv_err(format!("line {line_no}: invalid {col} value {trimmed:?}")))?;
    if !v.is_finite() {
        return Err(csv_err(format!("line {line_no}: non-finite {col} value {trimmed:?}")));
    }
    Ok(v)
}

fn parse_csv_with_meta(
    text: &str,
    title: String,
    sha256: String,
) -> Result<CsvSpectrum1D, SpectraIoError> {
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);

    let mut delim: Option<Delimiter> = None;
    let mut saw_delimited_header = false;
    let mut expected_cols: Option<usize> = None;

    let mut ppm_axis: Vec<f64> = Vec::new();
    let mut real: Vec<f64> = Vec::new();
    let mut imag: Option<Vec<f64>> = None;

    for (line_idx, raw_line) in text.lines().enumerate() {
        let line_no = line_idx + 1;
        let trimmed = raw_line.trim_end_matches('\r').trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }

        let candidate_delim = delim.unwrap_or_else(|| detect_delimiter(trimmed));
        let fields = split_fields(trimmed, candidate_delim);

        if expected_cols.is_none() {
            if candidate_delim == Delimiter::Whitespace && is_title_line(&fields) {
                // Skip non-delimited title/header lines without locking `delim` so a subsequent
                // comma/tab/semicolon header or data line selects the real delimiter.
                continue;
            }
            if !saw_delimited_header && is_header_row(&fields) {
                saw_delimited_header = true;
                delim = Some(candidate_delim);
                continue;
            }
        }
        delim.get_or_insert(candidate_delim);

        if fields.len() < 2 || fields.len() > 3 {
            return Err(csv_err(format!(
                "line {line_no}: expected 2 or 3 columns, found {}",
                fields.len()
            )));
        }

        match expected_cols {
            None => {
                expected_cols = Some(fields.len());
                if fields.len() == 3 {
                    imag = Some(Vec::new());
                }
            }
            Some(cols) if cols != fields.len() => {
                return Err(csv_err(format!(
                    "line {line_no}: inconsistent column count (expected {cols}, found {})",
                    fields.len()
                )));
            }
            Some(_) => {}
        }

        if ppm_axis.len() >= MAX_CSV_POINTS {
            return Err(csv_err(format!(
                "CSV spectrum exceeds maximum allowed points ({MAX_CSV_POINTS})"
            )));
        }

        let x = parse_finite_cell(fields[0], line_no, "ppm")?;
        let y_re = parse_finite_cell(fields[1], line_no, "real")?;
        ppm_axis.push(x);
        real.push(y_re);

        if let Some(im_vec) = imag.as_mut() {
            let y_im = parse_finite_cell(fields[2], line_no, "imag")?;
            im_vec.push(y_im);
        }
    }

    if ppm_axis.is_empty() {
        return Err(csv_err("CSV spectrum contains no data rows"));
    }

    let is_descending = ppm_axis.windows(2).all(|w| w[0] >= w[1]);
    let was_reversed = if is_descending {
        false
    } else if ppm_axis.windows(2).all(|w| w[0] <= w[1]) {
        ppm_axis.reverse();
        real.reverse();
        if let Some(im_vec) = imag.as_mut() {
            im_vec.reverse();
        }
        true
    } else {
        let mut order: Vec<usize> = (0..ppm_axis.len()).collect();
        order.sort_by(|&a, &b| ppm_axis[b].total_cmp(&ppm_axis[a]));
        ppm_axis = order.iter().map(|&i| ppm_axis[i]).collect();
        real = order.iter().map(|&i| real[i]).collect();
        if let Some(im_vec) = imag.as_mut() {
            *im_vec = order.iter().map(|&i| im_vec[i]).collect();
        }
        true
    };

    Ok(CsvSpectrum1D {
        title,
        ppm_axis,
        real,
        imag,
        was_reversed,
        sha256,
    })
}

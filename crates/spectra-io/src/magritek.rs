//! Pure-Rust Magritek Spinsolve 1D reader.
//!
//! A Spinsolve experiment is a folder with `acqu.par` (`key = value` text), the FID in `data.1d`
//! (or `fid.1d`), and usually `spectrum.1d` / `spectrum_processed.1d`. Folders without `.1d` files
//! fall back to the JCAMP-DX export (`nmr_fid.dx`).
//!
//! A `.1d` file is a little-endian header (`PROS`, `DATA`, `V1.1` as `u32` character codes, a data
//! type, and four dimensions) followed by `f32` values: an optional x axis, then the samples.
//!
//! Two properties of the format decide how it is read here:
//!
//! * The x axis of a **FID** has no fixed unit: s, ms, us, and ns all occur, depending on the
//!   software version. It is ignored in favour of `bandwidth` / `dwellTime`.
//! * High ppm sits at **negative** frequency in the stored FID. [`Magritek1D`] returns the
//!   conjugate, which is the Bruker orientation that `nmr-dsp` transforms.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use num_complex::Complex64;
use serde::Serialize;

use crate::bruker::{
    ByteOrder, SampleType, decode_samples, find_file_case_insensitive, path_is_dir, path_is_file,
    read_file_bounded, sha256_hex,
};
use crate::error::SpectraIoError;
use crate::jcamp::JcampSpectrum1D;

/// Maximum size accepted for any one Spinsolve file (`64 MiB`).
pub const MAX_MAGRITEK_BYTES: usize = 64 * 1024 * 1024;

/// Maximum `acqu.par` size accepted (`16 MiB`).
pub const MAX_MAGRITEK_PAR_BYTES: usize = 16 * 1024 * 1024;

/// Maximum points in one trace (`4,194,304`).
pub const MAX_MAGRITEK_POINTS: usize = 4 * 1024 * 1024;

fn magritek_err(reason: impl Into<String>) -> SpectraIoError {
    SpectraIoError::MissingParameter { file: "spinsolve", key: reason.into() }
}

fn too_large(what: &str, actual: usize, max_bytes: usize) -> SpectraIoError {
    SpectraIoError::TooLarge {
        path: PathBuf::from(format!("<{what}>")),
        actual_bytes: actual as u64,
        max_bytes,
    }
}

/// Acquisition parameters from `acqu.par`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct MagritekParams {
    /// `b1Freq`: observe frequency (MHz).
    pub b1_freq_mhz: f64,
    /// `bandwidth`: spectral width (kHz).
    pub bandwidth_khz: Option<f64>,
    /// `dwellTime`: complex sampling interval (us).
    pub dwell_time_us: Option<f64>,
    /// `nrPnts`: acquired complex points.
    pub nr_pnts: Option<usize>,
    /// `rxGain`: receiver gain (dB).
    pub rx_gain: Option<f64>,
    /// `lowestFrequency`: frequency of the right edge of the spectrum (Hz from 0 ppm). Derived
    /// from `centerFreqPPM` when absent.
    pub lowest_frequency_hz: Option<f64>,
    /// `Solvent`.
    pub solvent: Option<String>,
    /// `nucleus`, else `rxChannel` (e.g. `"1H"`); empty when neither is present.
    pub nucleus: String,
    /// `xAxis`, as text, when present.
    pub x_axis: Option<String>,
    /// All `key = value` pairs, unquoted.
    pub raw: BTreeMap<String, String>,
}

impl MagritekParams {
    /// Parse `acqu.par` text.
    ///
    /// # Errors
    /// Returns [`SpectraIoError`] when the text is oversized or `b1Freq` is missing or invalid.
    pub fn parse(text: &str) -> Result<Self, SpectraIoError> {
        if text.len() > MAX_MAGRITEK_PAR_BYTES {
            return Err(too_large("acqu.par", text.len(), MAX_MAGRITEK_PAR_BYTES));
        }
        let mut raw = BTreeMap::new();
        for line in text.lines() {
            let Some((key, value)) = line.split_once('=') else { continue };
            let value = value.trim();
            let value = value
                .strip_prefix('"')
                .and_then(|v| v.strip_suffix('"'))
                .unwrap_or(value);
            let key = key.trim_start_matches('\u{feff}').trim();
            if !key.is_empty() {
                raw.insert(key.to_string(), value.trim().to_string());
            }
        }

        let text_of = |key: &str| lookup(&raw, key).filter(|v| !v.is_empty()).map(str::to_string);
        let number = |key: &str| lookup(&raw, key).and_then(parse_number);
        let positive = |key: &str| number(key).filter(|&v| v > 0.0);

        let b1_freq_mhz =
            positive("b1Freq").ok_or_else(|| SpectraIoError::missing("acqu.par", "b1Freq"))?;
        let mut params = Self {
            b1_freq_mhz,
            bandwidth_khz: positive("bandwidth"),
            dwell_time_us: positive("dwellTime"),
            nr_pnts: lookup(&raw, "nrPnts").and_then(|v| v.parse().ok()),
            rx_gain: number("rxGain"),
            lowest_frequency_hz: number("lowestFrequency"),
            solvent: text_of("Solvent"),
            nucleus: text_of("nucleus").or_else(|| text_of("rxChannel")).unwrap_or_default(),
            x_axis: text_of("xAxis"),
            raw: BTreeMap::new(),
        };
        if params.lowest_frequency_hz.is_none()
            && let (Some(center), Some(sw)) = (number("centerFreqPPM"), params.sw_hz())
        {
            let lowest = center * b1_freq_mhz - 0.5 * sw;
            if lowest.is_finite() {
                params.lowest_frequency_hz = Some(lowest);
            }
        }
        params.raw = raw;
        Ok(params)
    }

    /// Raw value of `key`: an exact match if there is one, otherwise ignoring ASCII case.
    #[must_use]
    pub fn get(&self, key: &str) -> Option<&str> {
        lookup(&self.raw, key)
    }

    /// Spectral width in Hz from `bandwidth`, else from `dwellTime`.
    #[must_use]
    pub fn sw_hz(&self) -> Option<f64> {
        self.bandwidth_khz
            .map(|khz| khz * 1e3)
            .or_else(|| self.dwell_time_us.map(|us| 1e6 / us))
            .filter(|v| v.is_finite() && *v > 0.0)
    }
}

fn lookup<'a>(raw: &'a BTreeMap<String, String>, key: &str) -> Option<&'a str> {
    raw.get(key)
        .or_else(|| raw.iter().find(|(k, _)| k.eq_ignore_ascii_case(key)).map(|(_, v)| v))
        .map(String::as_str)
}

/// Parse a number, allowing the `d` type suffix some versions write (`14.2445d`).
fn parse_number(s: &str) -> Option<f64> {
    s.strip_suffix(['d', 'D']).unwrap_or(s).parse::<f64>().ok().filter(|v| v.is_finite())
}

/// Contents of a `.1d` file, exactly as stored.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct MagritekDataFile {
    /// Stored x axis, when present: ascending ppm for spectra, time in an unspecified unit for
    /// FIDs.
    pub x_axis: Option<Vec<f64>>,
    /// Samples in stored order and sign. Real files have zero imaginary parts.
    pub samples: Vec<Complex64>,
    /// `true` when the file stores imaginary parts.
    pub is_complex: bool,
}

impl MagritekDataFile {
    /// Parse a `.1d` file.
    ///
    /// # Errors
    /// Returns [`SpectraIoError`] on a bad signature, an unsupported data type, a
    /// multi-dimensional file, a size that does not match the header, or non-finite values.
    pub fn parse_bytes(bytes: &[u8]) -> Result<Self, SpectraIoError> {
        if bytes.len() > MAX_MAGRITEK_BYTES {
            return Err(too_large("spinsolve 1d", bytes.len(), MAX_MAGRITEK_BYTES));
        }
        let truncated = |need: usize| SpectraIoError::Truncated {
            what: "spinsolve 1d".to_string(),
            bytes: bytes.len(),
            width: need,
        };
        let signature = bytes.get(..12).ok_or_else(|| truncated(12))?;
        // Character codes are little-endian `u32`s, so each group of four reads backwards.
        let header_words = match signature {
            b"SORPATAD1.1V" => 8,
            b"SORPATAD0.1V" => 7, // V1.0 has no fourth dimension
            _ => return Err(magritek_err("signature is not PROS/DATA V1.0 or V1.1")),
        };
        let header_bytes = header_words * 4;
        let words: Vec<u32> = bytes
            .get(12..header_bytes)
            .ok_or_else(|| truncated(header_bytes))?
            .as_chunks::<4>()
            .0
            .iter()
            .map(|&c| u32::from_le_bytes(c))
            .collect();
        let (has_axis, is_complex) = match words[0] {
            500 => (false, false),
            501 => (false, true),
            503 => (true, false),
            504 => (true, true),
            other => return Err(magritek_err(format!("unsupported data type {other}"))),
        };
        let n = words[1] as usize;
        if n == 0 || n > MAX_MAGRITEK_POINTS {
            return Err(magritek_err(format!(
                "point count {n} is outside 1..={MAX_MAGRITEK_POINTS}"
            )));
        }
        if words[2..].iter().any(|&d| d != 1) {
            return Err(magritek_err(format!("not a 1D file (dimensions {:?})", &words[1..])));
        }

        // At most 3 * 4 Mi * 4 bytes, so this cannot overflow.
        let columns = usize::from(has_axis) + if is_complex { 2 } else { 1 };
        let need = header_bytes + n * columns * 4;
        if bytes.len() < need {
            return Err(truncated(need));
        }
        if bytes.len() > need {
            return Err(magritek_err(format!(
                "{} bytes follow the {n} points declared in the header",
                bytes.len() - need
            )));
        }
        let mut values = decode_samples(
            &bytes[header_bytes..],
            SampleType::F32,
            ByteOrder::Little,
            "spinsolve 1d",
        )?;
        if values.iter().any(|v| !v.is_finite()) {
            return Err(magritek_err("non-finite value in .1d file"));
        }
        let y = values.split_off(if has_axis { n } else { 0 });
        let samples = if is_complex {
            y.as_chunks().0.iter().map(|&[re, im]| Complex64::new(re, im)).collect()
        } else {
            y.into_iter().map(|re| Complex64::new(re, 0.0)).collect()
        };
        Ok(Self { x_axis: has_axis.then_some(values), samples, is_complex })
    }
}

/// Processed Spinsolve spectrum in descending ppm order.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct MagritekSpectrum {
    /// Descending ppm axis.
    pub ppm_axis: Vec<f64>,
    /// Real part.
    pub real: Vec<f64>,
    /// Imaginary part, when stored. Negated for `.1d` files, to match [`Magritek1D::fid`]; as
    /// exported for JCAMP-DX.
    pub imag: Option<Vec<f64>>,
}

/// A Spinsolve 1D experiment. At least one of `fid` and `spectrum` is present.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Magritek1D {
    /// Path that was read.
    pub path: PathBuf,
    /// Acquisition parameters.
    pub params: MagritekParams,
    /// FID, conjugated from its stored form so that high ppm is at positive frequency.
    pub fid: Option<Vec<Complex64>>,
    /// Processed spectrum.
    pub spectrum: Option<MagritekSpectrum>,
    /// Observe frequency (MHz).
    pub sfo1_mhz: f64,
    /// Spectral width (Hz).
    pub sw_hz: f64,
    /// Observe nucleus (e.g. `"1H"`); empty when not stored.
    pub nucleus: String,
    /// Solvent, when stored.
    pub solvent: Option<String>,
    /// File that `fid` came from.
    pub fid_path: Option<PathBuf>,
    /// File that `spectrum` came from.
    pub spectrum_path: Option<PathBuf>,
    /// Lower-case hex SHA-256 of the FID file, or of the spectrum file when there is no FID.
    pub sha256: String,
}

impl Magritek1D {
    /// Read a Spinsolve experiment folder, or one `acqu.par`, `.1d`, `.dx`, or `.jdx` file in it.
    ///
    /// In a folder, `data.1d` is preferred over `fid.1d`, `spectrum_processed.1d` over
    /// `spectrum.1d`, and JCAMP-DX is used only when there is no `.1d` file. Naming a `.1d` file
    /// reads just that one, as a spectrum if its name starts with `spectrum`.
    ///
    /// # Errors
    /// Returns [`SpectraIoError`] on I/O errors, oversized or malformed files, missing `b1Freq` or
    /// spectral width, or a folder without data.
    pub fn read(path: impl AsRef<Path>) -> Result<Self, SpectraIoError> {
        let path = path.as_ref();
        if path_is_dir(path) {
            return Self::read_dir(path, path);
        }
        let parent = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."));
        let name = path.file_name().and_then(|n| n.to_str()).unwrap_or("").to_ascii_lowercase();
        if name == "acqu.par" {
            Self::read_dir(path, parent)
        } else if name.ends_with(".dx") || name.ends_with(".jdx") {
            Self::read_jcamp(path, path, read_params(parent)?)
        } else if name.ends_with(".1d") {
            let params = require_params(parent)?;
            if name.starts_with("spectrum") {
                Self::assemble(path, params, None, Some(path.to_path_buf()))
            } else {
                Self::assemble(path, params, Some(path.to_path_buf()), None)
            }
        } else {
            // Report a missing path as such rather than as an unknown extension.
            fs::metadata(path)
                .map_err(|source| SpectraIoError::Io { path: path.to_path_buf(), source })?;
            Err(magritek_err("expected a folder, acqu.par, .1d, .dx, or .jdx file"))
        }
    }

    fn read_dir(path: &Path, dir: &Path) -> Result<Self, SpectraIoError> {
        let first_of = |names: [&str; 2]| {
            names.into_iter().find_map(|name| find_file_case_insensitive(dir, name))
        };
        let fid = first_of(["data.1d", "fid.1d"]);
        let spectrum = first_of(["spectrum_processed.1d", "spectrum.1d"]);
        if fid.is_some() || spectrum.is_some() {
            return Self::assemble(path, require_params(dir)?, fid, spectrum);
        }
        let dx = find_jcamp(dir).ok_or_else(|| {
            magritek_err(format!("no .1d or JCAMP-DX data in `{}`", dir.display()))
        })?;
        Self::read_jcamp(path, &dx, read_params(dir)?)
    }

    fn assemble(
        path: &Path,
        params: MagritekParams,
        fid_path: Option<PathBuf>,
        spectrum_path: Option<PathBuf>,
    ) -> Result<Self, SpectraIoError> {
        let load = |p: &PathBuf| -> Result<(MagritekDataFile, String), SpectraIoError> {
            let bytes = read_file_bounded(p, MAX_MAGRITEK_BYTES)?;
            Ok((MagritekDataFile::parse_bytes(&bytes)?, sha256_hex(&bytes)))
        };
        let fid_file = fid_path.as_ref().map(load).transpose()?;
        let spectrum_file = spectrum_path.as_ref().map(load).transpose()?;
        let sha256 = fid_file
            .as_ref()
            .or(spectrum_file.as_ref())
            .map(|(_, sha)| sha.clone())
            .unwrap_or_default();

        let spectrum =
            spectrum_file.map(|(file, _)| spectrum_from_file(file, &params)).transpose()?;
        let sw_hz = params
            .sw_hz()
            .or_else(|| {
                // `n` points span `n - 1` steps.
                let axis = &spectrum.as_ref()?.ppm_axis;
                let span = (axis.first()? - axis.last()?) * params.b1_freq_mhz;
                (axis.len() > 1).then(|| span * axis.len() as f64 / (axis.len() - 1) as f64)
            })
            .filter(|&v| v.is_finite() && v > 0.0)
            .ok_or_else(|| SpectraIoError::missing("acqu.par", "bandwidth or dwellTime"))?;

        Ok(Self {
            path: path.to_path_buf(),
            fid: fid_file.map(|(file, _)| conjugated(file.samples)),
            spectrum,
            sfo1_mhz: params.b1_freq_mhz,
            sw_hz,
            nucleus: params.nucleus.clone(),
            solvent: params.solvent.clone(),
            fid_path,
            spectrum_path,
            sha256,
            params,
        })
    }

    fn read_jcamp(
        path: &Path,
        dx: &Path,
        params: Option<MagritekParams>,
    ) -> Result<Self, SpectraIoError> {
        let jcamp = JcampSpectrum1D::read(dx)?;
        let n = jcamp.real.len();
        if n == 0 || n > MAX_MAGRITEK_POINTS || jcamp.ppm_axis.len() != n {
            return Err(magritek_err(format!("unusable JCAMP-DX trace of {n} points")));
        }
        // Sampling rate of a FID page (time in s), or point density of a spectrum page (ppm).
        let span = (jcamp.ppm_axis[n - 1] - jcamp.ppm_axis[0]).abs();
        let rate = (n > 1 && span.is_finite() && span > 0.0)
            .then(|| (n - 1) as f64 / span)
            .filter(|&v| v.is_finite() && v > 0.0);

        let b1_freq_mhz = params.as_ref().map_or(jcamp.observe_freq_mhz, |p| p.b1_freq_mhz);
        if !(b1_freq_mhz.is_finite() && b1_freq_mhz > 0.0) {
            return Err(magritek_err("JCAMP-DX file has no observe frequency"));
        }
        let sw_hz = params
            .as_ref()
            .and_then(MagritekParams::sw_hz)
            .or_else(|| {
                rate.map(|r| if jcamp.is_fid { r } else { n as f64 / r * b1_freq_mhz })
            })
            .filter(|&v| v.is_finite() && v > 0.0)
            .ok_or_else(|| magritek_err("JCAMP-DX file has no usable axis"))?;
        let params = params.unwrap_or_else(|| MagritekParams {
            b1_freq_mhz,
            bandwidth_khz: Some(sw_hz * 1e-3).filter(|&v| v.is_finite() && v > 0.0),
            dwell_time_us: Some(1e6 / sw_hz).filter(|&v| v.is_finite() && v > 0.0),
            nr_pnts: jcamp.is_fid.then_some(n),
            rx_gain: None,
            lowest_frequency_hz: None,
            solvent: None,
            nucleus: String::new(),
            x_axis: None,
            raw: BTreeMap::new(),
        });
        let nucleus = if params.nucleus.is_empty() { jcamp.nucleus } else { params.nucleus.clone() };
        let solvent = params.solvent.clone().or(jcamp.solvent);

        let source = Some(dx.to_path_buf());
        let (fid, spectrum, fid_path, spectrum_path) = if jcamp.is_fid {
            let im = jcamp.imag.unwrap_or_else(|| vec![0.0; n]);
            let fid = jcamp.real.iter().zip(im).map(|(&re, im)| Complex64::new(re, im)).collect();
            (Some(conjugated(fid)), None, source, None)
        } else {
            let spectrum = descending(jcamp.ppm_axis, jcamp.real, jcamp.imag)?;
            (None, Some(spectrum), None, source)
        };
        Ok(Self {
            path: path.to_path_buf(),
            fid,
            spectrum,
            sfo1_mhz: b1_freq_mhz,
            sw_hz,
            nucleus,
            solvent,
            fid_path,
            spectrum_path,
            sha256: jcamp.sha256,
            params,
        })
    }

    /// Descending ppm axis that the FID's Fourier transform has without zero filling.
    ///
    /// `None` when there is no FID, or when neither `lowestFrequency` nor `centerFreqPPM` was
    /// stored to reference it.
    #[must_use]
    pub fn fid_ppm_axis(&self) -> Option<Vec<f64>> {
        let n = self.fid.as_ref()?.len();
        let left = self.params.lowest_frequency_hz? + self.sw_hz;
        if !left.is_finite() {
            return None;
        }
        let axis: Vec<f64> = (0..n)
            .map(|k| (left - self.sw_hz * k as f64 / n as f64) / self.sfo1_mhz)
            .collect();
        axis.iter().all(|v| v.is_finite()).then_some(axis)
    }
}

fn conjugated(mut samples: Vec<Complex64>) -> Vec<Complex64> {
    for z in &mut samples {
        *z = z.conj();
    }
    samples
}

fn spectrum_from_file(
    file: MagritekDataFile,
    params: &MagritekParams,
) -> Result<MagritekSpectrum, SpectraIoError> {
    let n = file.samples.len();
    let ppm_axis = if let Some(x) = file.x_axis {
        x
    } else {
        let lowest = params
            .lowest_frequency_hz
            .ok_or_else(|| SpectraIoError::missing("acqu.par", "lowestFrequency"))?;
        let sw = params
            .sw_hz()
            .ok_or_else(|| SpectraIoError::missing("acqu.par", "bandwidth or dwellTime"))?;
        (0..n).map(|k| (lowest + sw * k as f64 / n as f64) / params.b1_freq_mhz).collect()
    };
    let real = file.samples.iter().map(|z| z.re).collect();
    let imag = file.is_complex.then(|| file.samples.iter().map(|z| -z.im).collect());
    descending(ppm_axis, real, imag)
}

/// Put a trace in descending ppm order, rejecting non-finite or non-monotonic axes.
fn descending(
    mut ppm_axis: Vec<f64>,
    mut real: Vec<f64>,
    mut imag: Option<Vec<f64>>,
) -> Result<MagritekSpectrum, SpectraIoError> {
    if !ppm_axis.iter().all(|v| v.is_finite()) {
        return Err(magritek_err("ppm axis is not finite"));
    }
    if ppm_axis.first() < ppm_axis.last() {
        ppm_axis.reverse();
        real.reverse();
        if let Some(im) = imag.as_mut() {
            im.reverse();
        }
    }
    // Not strictly: neighbouring `f32` ppm values can coincide in heavily zero-filled spectra.
    if ppm_axis.windows(2).any(|w| w[0] < w[1])
        || (ppm_axis.len() > 1 && ppm_axis.first() == ppm_axis.last())
    {
        return Err(magritek_err("ppm axis is not monotonic"));
    }
    Ok(MagritekSpectrum { ppm_axis, real, imag })
}

fn read_params(dir: &Path) -> Result<Option<MagritekParams>, SpectraIoError> {
    let Some(path) = find_file_case_insensitive(dir, "acqu.par") else { return Ok(None) };
    let bytes = read_file_bounded(&path, MAX_MAGRITEK_PAR_BYTES)?;
    let text = match String::from_utf8(bytes) {
        Ok(s) => s,
        Err(e) => e.into_bytes().into_iter().map(char::from).collect(),
    };
    MagritekParams::parse(&text).map(Some)
}

fn require_params(dir: &Path) -> Result<MagritekParams, SpectraIoError> {
    read_params(dir)?.ok_or_else(|| {
        magritek_err(format!("no acqu.par in `{}`", dir.display()))
    })
}

/// `nmr_fid.dx` if present, otherwise the first `.dx` / `.jdx` file by name.
fn find_jcamp(dir: &Path) -> Option<PathBuf> {
    if let Some(p) = find_file_case_insensitive(dir, "nmr_fid.dx") {
        return Some(p);
    }
    let mut found: Vec<PathBuf> = fs::read_dir(dir)
        .ok()?
        .filter_map(Result::ok)
        .map(|e| e.path())
        .filter(|p| {
            p.extension()
                .and_then(|e| e.to_str())
                .is_some_and(|e| e.eq_ignore_ascii_case("dx") || e.eq_ignore_ascii_case("jdx"))
        })
        .filter(|p| path_is_file(p))
        .collect();
    found.sort();
    found.into_iter().next()
}

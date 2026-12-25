//! Bruker 1D experiment reader (`fid`, `acqus`, `pdata/<n>/{procs,1r,1i}`).
//!
//! Pure Rust, `std::fs` only (no vendor DLLs, no `unsafe` memory maps).
//! Raw FID samples are returned **unscaled** (exactly as stored) so they can be compared
//! bit-for-bit with `nmrglue.bruker.read`; the mandatory `2^NC` scaling is available via
//! [`Bruker1D::fid_nc_scaled`]. Processed `1r`/`1i` are returned **scaled** by `2^NC_proc`
//! (matching `nmrglue.bruker.read_pdata(scale_data=True)`), with the unscaled values kept too.

use std::fs;
use std::path::{Path, PathBuf};

use num_complex::Complex64;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use crate::dsp_table::dspfvs_group_delay;
use crate::error::SpectraIoError;
use crate::jcamp::ParamSet;

/// Maximum raw Bruker binary file size (`fid`, `1r`, `1i`) accepted (`64 MiB`).
pub const MAX_BRUKER_FID_BYTES: usize = 64 * 1024 * 1024;

/// Maximum Bruker parameter file size (`acqus`, `procs`) accepted (`16 MiB`).
pub const MAX_BRUKER_PARAM_BYTES: usize = 16 * 1024 * 1024;

/// Maximum Bruker processed spectrum point count (`SI`) accepted (`4,194,304`).
pub const MAX_BRUKER_SPECTRUM_POINTS: usize = 4 * 1024 * 1024;

/// Sample storage type (`DTYPA` for `fid`, `DTYPP` for `1r`/`1i`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub enum SampleType {
    /// `0`: signed 32-bit integer.
    I32,
    /// `1`: IEEE 754 32-bit float.
    F32,
    /// `2`: IEEE 754 64-bit float (TopSpin 4 default).
    F64,
}

impl SampleType {
    /// Map a Bruker `DTYPA`/`DTYPP` code.
    ///
    /// # Errors
    /// Returns [`SpectraIoError::UnsupportedDataType`] for unknown codes.
    pub fn from_code(code: i64) -> Result<Self, SpectraIoError> {
        match code {
            0 => Ok(Self::I32),
            1 => Ok(Self::F32),
            2 => Ok(Self::F64),
            other => Err(SpectraIoError::UnsupportedDataType(other)),
        }
    }

    /// Bytes per stored real sample.
    #[must_use]
    pub fn width(self) -> usize {
        match self {
            Self::I32 | Self::F32 => 4,
            Self::F64 => 8,
        }
    }
}

/// Byte order (`BYTORDA` for `fid`, `BYTORDP` for `1r`/`1i`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub enum ByteOrder {
    /// `0`: little-endian.
    Little,
    /// `1`: big-endian.
    Big,
}

impl ByteOrder {
    /// Map a Bruker `BYTORDA`/`BYTORDP` code (`0` little, anything else big).
    #[must_use]
    pub fn from_code(code: i64) -> Self {
        if code == 0 { Self::Little } else { Self::Big }
    }
}

fn decode_one_sample(c: &[u8], ty: SampleType, order: ByteOrder) -> f64 {
    match (ty, order) {
        (SampleType::I32, ByteOrder::Little) => {
            f64::from(i32::from_le_bytes([c[0], c[1], c[2], c[3]]))
        }
        (SampleType::I32, ByteOrder::Big) => {
            f64::from(i32::from_be_bytes([c[0], c[1], c[2], c[3]]))
        }
        (SampleType::F32, ByteOrder::Little) => {
            f64::from(f32::from_le_bytes([c[0], c[1], c[2], c[3]]))
        }
        (SampleType::F32, ByteOrder::Big) => {
            f64::from(f32::from_be_bytes([c[0], c[1], c[2], c[3]]))
        }
        (SampleType::F64, ByteOrder::Little) => {
            f64::from_le_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]])
        }
        (SampleType::F64, ByteOrder::Big) => {
            f64::from_be_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]])
        }
    }
}

/// Decode a raw binary buffer of real samples.
///
/// # Errors
/// Returns [`SpectraIoError::Truncated`] if the length is not a whole number of samples.
pub fn decode_samples(
    bytes: &[u8],
    ty: SampleType,
    order: ByteOrder,
    what: &str,
) -> Result<Vec<f64>, SpectraIoError> {
    let w = ty.width();
    if !bytes.len().is_multiple_of(w) {
        return Err(SpectraIoError::Truncated {
            what: what.to_string(),
            bytes: bytes.len(),
            width: w,
        });
    }
    let mut out = Vec::with_capacity(bytes.len() / w);
    for c in bytes.chunks_exact(w) {
        let v = decode_one_sample(c, ty, order);
        if !v.is_finite() {
            return Err(SpectraIoError::missing("pdata", "non-finite sample"));
        }
        out.push(v);
    }
    Ok(out)
}

/// Sanitize an untrusted metadata string before embedding in JCAMP-DX `<...>` scalar fields
/// or storing in typed acquisition headers (strips control bytes and `<`/`>` angle brackets,
/// capping length to `max_len` characters).
pub(crate) fn sanitize_jcamp_string(raw: &str, max_len: usize) -> String {
    raw.chars()
        .filter(|&c| !c.is_control() && c != '<' && c != '>')
        .take(max_len)
        .collect::<String>()
        .trim()
        .to_string()
}

/// Typed acquisition parameters from `acqus`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct AcquisitionParams {
    /// `TD`: number of stored real time-domain points (complex = `TD/2`).
    pub td: usize,
    /// `DTYPA` decoded.
    pub dtypa: SampleType,
    /// `BYTORDA` decoded.
    pub bytorda: ByteOrder,
    /// `NC` (signed power-of-two scale exponent for `DTYPA=0`).
    pub nc: i32,
    /// `SW` (ppm).
    pub sw_ppm: f64,
    /// `SW_h` (Hz).
    pub sw_hz: f64,
    /// `SFO1` (MHz): transmitter frequency.
    pub sfo1: f64,
    /// `BF1` (MHz): basic frequency.
    pub bf1: f64,
    /// `O1` (Hz): transmitter offset from `BF1`.
    pub o1: f64,
    /// `O1P` (ppm) = `O1 / BF1` (computed; TopSpin does not store it in `acqus`).
    pub o1p: f64,
    /// `DSPFVS` firmware version.
    pub dspfvs: i64,
    /// `DECIM` decimation factor.
    pub decim: i64,
    /// `GRPDLY` (complex points) when present.
    pub grpdly: Option<f64>,
    /// `DIGMOD` (`0` analog, `1` digital, `2` digital homodecoupling, `3` baseopt).
    pub digmod: i64,
    /// `AQ_mod` (`3` = DQD).
    pub aq_mod: i64,
    /// `NUC1` (e.g. `1H`, `13C`).
    pub nuc1: String,
    /// `SOLVENT` (raw text, e.g. `CDCl3`, `D2O`, `Aceton`).
    pub solvent: String,
    /// `PULPROG` (e.g. `zg30`, `zgesgp`, `dept135`).
    pub pulprog: String,
    /// `TE` sample temperature (K).
    pub te_kelvin: Option<f64>,
}

impl AcquisitionParams {
    /// Build typed parameters from a parsed `acqus`.
    ///
    /// # Errors
    /// Returns [`SpectraIoError::MissingParameter`] when a required key is absent, non-finite,
    /// non-positive (for `BF1`, `SFO1`, `SW`, `SW_h`), or exceeds resource caps (`TD`).
    pub fn from_params(p: &ParamSet) -> Result<Self, SpectraIoError> {
        const MAX_TD: usize = MAX_BRUKER_FID_BYTES / 4;
        let req_pos_f = |k: &str| {
            p.get_f64(k)
                .filter(|&v| v.is_finite() && v > 0.0)
                .ok_or_else(|| SpectraIoError::missing("acqus", k))
        };
        let req_i = |k: &str| p.get_i64(k).ok_or_else(|| SpectraIoError::missing("acqus", k));
        let td = usize::try_from(req_i("TD")?)
            .ok()
            .filter(|&v| v <= MAX_TD)
            .ok_or_else(|| SpectraIoError::missing("acqus", "TD"))?;
        let sfo1 = req_pos_f("SFO1")?;
        let bf1 = req_pos_f("BF1")?;
        let sw_ppm = req_pos_f("SW")?;
        let sw_hz = req_pos_f("SW_h")?;
        if !(((sfo1 - bf1) * 1e6) / bf1).is_finite() || !(sw_hz / bf1).is_finite() {
            return Err(SpectraIoError::missing("acqus", "BF1"));
        }
        let o1 = match p.get_f64("O1") {
            Some(v) if v.is_finite() => v,
            Some(_) => return Err(SpectraIoError::missing("acqus", "O1")),
            None => {
                let derived = (sfo1 - bf1) * 1e6;
                if !derived.is_finite() {
                    return Err(SpectraIoError::missing("acqus", "O1"));
                }
                derived
            }
        };
        let o1p = match p.get_f64("O1P") {
            Some(v) if v.is_finite() => v,
            Some(_) => return Err(SpectraIoError::missing("acqus", "O1P")),
            None => {
                let derived = o1 / bf1;
                if !derived.is_finite() {
                    return Err(SpectraIoError::missing("acqus", "O1P"));
                }
                derived
            }
        };
        let nc = clamp_nc(p.get_i64("NC").unwrap_or(0));
        Ok(Self {
            td,
            dtypa: SampleType::from_code(p.get_i64("DTYPA").unwrap_or(0))?,
            bytorda: ByteOrder::from_code(p.get_i64("BYTORDA").unwrap_or(0)),
            nc,
            sw_ppm,
            sw_hz,
            sfo1,
            bf1,
            o1,
            o1p,
            dspfvs: p.get_i64("DSPFVS").unwrap_or(0),
            decim: p.get_i64("DECIM").unwrap_or(0),
            grpdly: p
                .get_f64("GRPDLY")
                .filter(|&v| v.is_finite() && (0.0..=(MAX_BRUKER_SPECTRUM_POINTS as f64)).contains(&v)),
            digmod: p.get_i64("DIGMOD").unwrap_or(0),
            aq_mod: p.get_i64("AQ_mod").unwrap_or(0),
            nuc1: sanitize_jcamp_string(p.get_str("NUC1").unwrap_or(""), 128),
            solvent: sanitize_jcamp_string(p.get_str("SOLVENT").unwrap_or(""), 128),
            pulprog: sanitize_jcamp_string(p.get_str("PULPROG").unwrap_or(""), 128),
            te_kelvin: p
                .get_f64("TE")
                .filter(|&v| v.is_finite() && v > 0.0 && v <= 10_000.0),
        })
    }

    /// Number of complex points actually acquired (`TD / 2`).
    #[must_use]
    pub fn td_complex(&self) -> usize {
        self.td / 2
    }

    /// Carrier position in ppm relative to `BF1`: `(SFO1 - BF1) * 1e6 / BF1`.
    #[must_use]
    pub fn carrier_ppm(&self) -> f64 {
        ((self.sfo1 - self.bf1) * 1e6) / self.bf1
    }

    /// Spectral width in ppm on the `BF1` scale: `SW_h / BF1`.
    #[must_use]
    pub fn sw_ppm_bf1(&self) -> f64 {
        self.sw_hz / self.bf1
    }

    /// Raw acquisition ppm limits `(left, right)` = carrier +/- SW/2 (unreferenced).
    #[must_use]
    pub fn raw_ppm_limits(&self) -> (f64, f64) {
        let c = self.carrier_ppm();
        let sw = self.sw_ppm_bf1();
        (c + 0.5 * sw, c - 0.5 * sw)
    }
}

/// Where the digital-filter group delay came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub enum GroupDelaySource {
    /// `DIGMOD == 0`: analog filter, no group delay.
    AnalogDigmod0,
    /// `GRPDLY > 0` read from `acqus`.
    AcqusGrpdly,
    /// `DSPFVS 10-13 x DECIM` firmware lookup table.
    DspfvsTable {
        /// Firmware version.
        dspfvs: i64,
        /// Decimation factor.
        decim: i64,
    },
    /// `DSPFVS >= 14` with no usable `GRPDLY`: nmrglue applies no correction.
    DspfvsNoCorrection,
    /// No usable information (unknown `DSPFVS`/`DECIM` pair): no correction.
    Unresolved,
}

/// Resolve the nominal digital-filter group delay (complex points) from parameters alone.
///
/// Order (identical to the oracle generator and `nmrglue.bruker.remove_digital_filter`):
/// `DIGMOD == 0` -> `0`; `GRPDLY > 0` -> `GRPDLY`; else `DSPFVS 10-13 x DECIM` table.
/// The `baseopt` (`DIGMOD == 3`) double-shift guard needs the FID itself and lives in
/// `nmr-dsp` (`DigitalFilterDecision`).
#[must_use]
pub fn resolve_group_delay(acq: &AcquisitionParams) -> (f64, GroupDelaySource) {
    if acq.digmod == 0 {
        return (0.0, GroupDelaySource::AnalogDigmod0);
    }
    if let Some(g) = acq.grpdly
        && g.is_finite() && g > 0.0 {
            return (g, GroupDelaySource::AcqusGrpdly);
        }
    if let Some(g) = dspfvs_group_delay(acq.dspfvs, acq.decim) {
        return (g, GroupDelaySource::DspfvsTable { dspfvs: acq.dspfvs, decim: acq.decim });
    }
    if acq.dspfvs >= 14 {
        return (0.0, GroupDelaySource::DspfvsNoCorrection);
    }
    (0.0, GroupDelaySource::Unresolved)
}

/// Typed processing parameters from `pdata/<n>/procs`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ProcessingParams {
    /// `SI`: number of real points in `1r`.
    pub si: usize,
    /// `DTYPP` decoded.
    pub dtypp: SampleType,
    /// `BYTORDP` decoded.
    pub bytordp: ByteOrder,
    /// `NC_proc` (signed power-of-two scale exponent).
    pub nc_proc: i32,
    /// `SW_p` (Hz; despite the name this is a frequency width).
    pub sw_p_hz: f64,
    /// `SF` (MHz): spectrometer reference frequency (0 ppm).
    pub sf: f64,
    /// `OFFSET` (ppm): chemical shift of the **leftmost** (index 0) point.
    pub offset_ppm: f64,
    /// `PHC0` (deg).
    pub phc0: f64,
    /// `PHC1` (deg).
    pub phc1: f64,
    /// `LB` (Hz).
    pub lb: f64,
    /// `GB` (Gaussian fraction for `GM`).
    pub gb: f64,
    /// `SSB` (sine-bell shift).
    pub ssb: f64,
    /// `WDW` (`0` none, `1` EM, `2` GM, `3` SINE, `4` QSINE, `5` TRAP, `6` USER, `7` SINC, `8` QSINC, `9` TRAF, `10` TRAFS).
    pub wdw: i64,
    /// `BC_mod` baseline mode.
    pub bc_mod: i64,
    /// `PKNL` (group-delay correction done by TopSpin's FT).
    pub pknl: bool,
    /// `FCOR` first-point multiplier.
    pub fcor: f64,
}

impl ProcessingParams {
    /// Build typed parameters from a parsed `procs`.
    ///
    /// # Errors
    /// Returns [`SpectraIoError::MissingParameter`] when a required key is absent, non-finite,
    /// non-positive (for `SF`, `SW_p`), or exceeds [`MAX_BRUKER_SPECTRUM_POINTS`] (`SI`).
    pub fn from_params(p: &ParamSet) -> Result<Self, SpectraIoError> {
        let req_pos_f = |k: &str| {
            p.get_f64(k)
                .filter(|&v| v.is_finite() && v > 0.0)
                .ok_or_else(|| SpectraIoError::missing("procs", k))
        };
        let req_finite_f = |k: &str| {
            p.get_f64(k)
                .filter(|&v| v.is_finite())
                .ok_or_else(|| SpectraIoError::missing("procs", k))
        };
        let opt_finite_f = |k: &str, default: f64| -> Result<f64, SpectraIoError> {
            match p.get_f64(k) {
                Some(v) if v.is_finite() => Ok(v),
                Some(_) => Err(SpectraIoError::missing("procs", k)),
                None => Ok(default),
            }
        };
        let si = p
            .get_i64("SI")
            .and_then(|v| usize::try_from(v).ok())
            .filter(|&v| (1..=MAX_BRUKER_SPECTRUM_POINTS).contains(&v))
            .ok_or_else(|| SpectraIoError::missing("procs", "SI"))?;
        Ok(Self {
            si,
            dtypp: SampleType::from_code(p.get_i64("DTYPP").unwrap_or(0))?,
            bytordp: ByteOrder::from_code(p.get_i64("BYTORDP").unwrap_or(0)),
            nc_proc: clamp_nc(p.get_i64("NC_proc").unwrap_or(0)),
            sw_p_hz: req_pos_f("SW_p")?,
            sf: req_pos_f("SF")?,
            offset_ppm: req_finite_f("OFFSET")?,
            phc0: opt_finite_f("PHC0", 0.0)?,
            phc1: opt_finite_f("PHC1", 0.0)?,
            lb: opt_finite_f("LB", 0.0)?,
            gb: opt_finite_f("GB", 0.0)?,
            ssb: opt_finite_f("SSB", 0.0)?,
            wdw: p.get_i64("WDW").unwrap_or(0),
            bc_mod: p.get_i64("BC_mod").unwrap_or(0),
            pknl: p.get_bool("PKNL").unwrap_or(false),
            fcor: opt_finite_f("FCOR", 0.5)?,
        })
    }

    /// ppm step between adjacent points (negative: ppm decreases with index).
    #[must_use]
    pub fn ppm_step(&self) -> f64 {
        -(self.sw_p_hz / self.sf) / self.si as f64
    }

    /// TopSpin axis: `ppm[k] = OFFSET - (k / SI) * (SW_p / SF)`. Index 0 is the highest ppm.
    #[must_use]
    pub fn ppm_at(&self, k: f64) -> f64 {
        self.offset_ppm - (k / self.si as f64) * (self.sw_p_hz / self.sf)
    }

    /// Full TopSpin ppm axis of length `SI`.
    #[must_use]
    pub fn ppm_axis(&self) -> Vec<f64> {
        let si = self.si as f64;
        let w = self.sw_p_hz / self.sf;
        (0..self.si).map(|k| self.offset_ppm - (k as f64 / si) * w).collect()
    }

    /// Fractional point index of a ppm value (inverse of [`Self::ppm_at`]).
    #[must_use]
    pub fn index_of_ppm(&self, ppm: f64) -> f64 {
        (self.offset_ppm - ppm) / (self.sw_p_hz / self.sf) * self.si as f64
    }
}

/// Extended Bruker acquisition and reference metadata parsed from `acqus` (and `procs` when
/// available), with full `#[serde(default)]` backwards compatibility.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct BrukerAcqParams {
    /// `BF1` (MHz): basic transmitter frequency (`0.0` when default-constructed).
    #[serde(default)]
    pub bf1_mhz: f64,
    /// Relaxation delay `D1` in seconds (`$D` element 1, falling back to scalar `$D1`).
    #[serde(default)]
    pub d1_s: Option<f64>,
    /// Acquisition duration `AQ` in seconds (`$AQ` if present and positive, else `TD / (2 * SW_h)`).
    #[serde(default)]
    pub aq_s: Option<f64>,
    /// Sample temperature `$TE` in Kelvin.
    #[serde(default)]
    pub te_k: Option<f64>,
    /// Multi-frequency WET / presaturation offsets in Hz relative to `O1` (`$FQ1LIST`).
    #[serde(default)]
    pub fq1list_hz: Vec<f64>,
    /// Selective pulse frequency offsets `$SPOFFS` in Hz.
    #[serde(default)]
    pub spoffs_hz: Vec<f64>,
    /// `$CNST` element 21 (ppm) for 1D selective NOESY/TOCSY target chemical shift.
    #[serde(default)]
    pub cnst21_ppm: Option<f64>,
    /// Spectrometer 0-ppm reference frequency `$SF` (MHz) from `procs` if available.
    #[serde(default)]
    pub sf_mhz: Option<f64>,
    /// Spectrum reference offset `$SR` (Hz) from `procs` if available (explicit `$SR` or `(SF - BF1) * 1e6`).
    #[serde(default)]
    pub sr_hz: Option<f64>,
}

/// Backwards-compatible type alias for [`BrukerAcqParams`].
pub type AcqusParams = BrukerAcqParams;

/// Maximum number of frequency offsets retained from `$FQ1LIST` or `$SPOFFS`.
const MAX_OFFSET_LIST_ITEMS: usize = 512;

/// Maximum size in bytes for a companion Bruker frequency list file inside `exp_dir`.
const MAX_FQLIST_FILE_BYTES: usize = 64 * 1024;

fn parse_array_elem_f64(p: &ParamSet, key: &str, idx: usize) -> Option<f64> {
    match p.get(key)? {
        crate::jcamp::ParamValue::Array(items) => items
            .get(idx)
            .and_then(|s| s.trim().parse::<f64>().ok())
            .filter(|v| v.is_finite()),
        crate::jcamp::ParamValue::Scalar(_) => None,
    }
}

fn parse_numeric_tokens_strict(text: &str, max_items: usize) -> Option<Vec<f64>> {
    let trimmed = text.trim().trim_matches(['<', '>']).trim();
    if trimmed.is_empty() {
        return None;
    }
    let mut out = Vec::new();
    for tok in trimmed.split(|c: char| c.is_ascii_whitespace() || c == ',' || c == ';') {
        if tok.is_empty() {
            continue;
        }
        let v = tok.parse::<f64>().ok().filter(|x| x.is_finite())?;
        if out.len() < max_items {
            out.push(v);
        }
    }
    (!out.is_empty()).then_some(out)
}

fn parse_param_f64_vec(p: &ParamSet, key: &str, max_items: usize) -> Vec<f64> {
    match p.get(key) {
        Some(crate::jcamp::ParamValue::Array(items)) => items
            .iter()
            .take(max_items)
            .filter_map(|s| s.trim().parse::<f64>().ok().filter(|v| v.is_finite()))
            .collect(),
        Some(crate::jcamp::ParamValue::Scalar(s)) => {
            parse_numeric_tokens_strict(s, max_items).unwrap_or_default()
        }
        None => Vec::new(),
    }
}

fn is_safe_single_filename(name: &str) -> bool {
    !name.is_empty()
        && name.len() <= 128
        && name != "."
        && name != ".."
        && !name.contains('/')
        && !name.contains('\\')
        && !name.contains('\0')
        && !name.chars().any(char::is_control)
}

fn parse_companion_fqlist_text(text: &str, bf1_mhz: f64, o1_hz: f64, o1p_ppm: f64) -> Vec<f64> {
    #[derive(Clone, Copy)]
    enum FqUnit {
        OffsetFromO1Hz,
        OffsetFromBf1Hz,
        Ppm,
    }

    let mut unit = FqUnit::OffsetFromO1Hz;
    let mut saw_header_or_value = false;
    let mut out = Vec::new();

    for raw_line in text.lines() {
        let line = match raw_line.find("$$") {
            Some(i) => &raw_line[..i],
            None => raw_line,
        };
        let line = match line.find('#') {
            Some(i) => &line[..i],
            None => line,
        }
        .trim();
        if line.is_empty() {
            continue;
        }
        if !saw_header_or_value {
            let mut parts = line.split_ascii_whitespace();
            if let Some(first) = parts.next() {
                let tag = first.to_ascii_uppercase();
                match tag.as_str() {
                    "P" | "PPM" => {
                        unit = FqUnit::Ppm;
                        saw_header_or_value = true;
                        continue;
                    }
                    "B" | "BF1" => {
                        unit = FqUnit::OffsetFromBf1Hz;
                        saw_header_or_value = true;
                        continue;
                    }
                    "O" | "O1" | "SFO1" => {
                        unit = FqUnit::OffsetFromO1Hz;
                        saw_header_or_value = true;
                        continue;
                    }
                    _ => {}
                }
            }
        }
        saw_header_or_value = true;
        for tok in line.split(|c: char| c.is_ascii_whitespace() || c == ',' || c == ';') {
            if tok.is_empty() {
                continue;
            }
            if let Ok(val) = tok.parse::<f64>()
                && val.is_finite()
            {
                let hz_from_o1 = match unit {
                    FqUnit::OffsetFromO1Hz => val,
                    FqUnit::OffsetFromBf1Hz => val - o1_hz,
                    FqUnit::Ppm => {
                        if bf1_mhz.is_finite() && bf1_mhz > 0.0 {
                            (val - o1p_ppm) * bf1_mhz
                        } else {
                            continue;
                        }
                    }
                };
                if hz_from_o1.is_finite() && out.len() < MAX_OFFSET_LIST_ITEMS {
                    out.push(hz_from_o1);
                }
            }
        }
    }
    out
}

fn parse_fq1list_hz(
    acqus_raw: &ParamSet,
    bf1_mhz: f64,
    o1_hz: f64,
    o1p_ppm: f64,
    exp_dir: Option<&Path>,
) -> Vec<f64> {
    match acqus_raw.get("FQ1LIST") {
        Some(crate::jcamp::ParamValue::Array(items)) => items
            .iter()
            .take(MAX_OFFSET_LIST_ITEMS)
            .filter_map(|s| s.trim().parse::<f64>().ok().filter(|v| v.is_finite()))
            .collect(),
        Some(crate::jcamp::ParamValue::Scalar(s)) => {
            let cleaned = s.trim().trim_matches(['<', '>']).trim();
            if cleaned.is_empty()
                || cleaned.eq_ignore_ascii_case("none")
                || cleaned.eq_ignore_ascii_case("off")
            {
                return Vec::new();
            }
            if let Some(nums) = parse_numeric_tokens_strict(cleaned, MAX_OFFSET_LIST_ITEMS) {
                return nums;
            }
            if let Some(dir) = exp_dir
                && is_safe_single_filename(cleaned)
                && let Some(path) = find_entry_for_open_case_insensitive(dir, cleaned)
                && let Ok(bytes) = read_file_bounded(&path, MAX_FQLIST_FILE_BYTES)
            {
                let text: String = bytes.iter().map(|&b| char::from(b)).collect();
                return parse_companion_fqlist_text(&text, bf1_mhz, o1_hz, o1p_ppm);
            }
            Vec::new()
        }
        None => Vec::new(),
    }
}

impl BrukerAcqParams {
    /// Extract extended Bruker metadata from parsed `acqus` and optional `procs` parameter sets.
    #[must_use]
    pub fn from_acqus_and_procs(
        acqus: Option<&AcquisitionParams>,
        acqus_raw: &ParamSet,
        procs: Option<&ProcessingParams>,
        procs_raw: Option<&ParamSet>,
        exp_dir: Option<&Path>,
    ) -> Self {
        let bf1_mhz = acqus
            .map(|a| a.bf1)
            .or_else(|| acqus_raw.get_f64("BF1").filter(|&v| v.is_finite() && v > 0.0))
            .unwrap_or(0.0);
        let sw_hz = acqus
            .map(|a| a.sw_hz)
            .or_else(|| acqus_raw.get_f64("SW_h").filter(|&v| v.is_finite() && v > 0.0));
        let td = acqus.map(|a| a.td).or_else(|| {
            acqus_raw
                .get_i64("TD")
                .and_then(|v| usize::try_from(v).ok())
        });
        let o1_hz = acqus
            .map(|a| a.o1)
            .or_else(|| acqus_raw.get_f64("O1").filter(|v| v.is_finite()))
            .unwrap_or(0.0);
        let o1p_ppm = acqus
            .map(|a| a.o1p)
            .or_else(|| {
                if bf1_mhz > 0.0 {
                    Some(o1_hz / bf1_mhz)
                } else {
                    None
                }
            })
            .filter(|v| v.is_finite())
            .unwrap_or(0.0);

        let d1_s = parse_array_elem_f64(acqus_raw, "D", 1)
            .or_else(|| acqus_raw.get_f64("D1"))
            .filter(|&v| v.is_finite() && v >= 0.0);

        let aq_s = acqus_raw
            .get_f64("AQ")
            .filter(|&v| v.is_finite() && v > 0.0)
            .or_else(|| match (td, sw_hz) {
                (Some(td_pts), Some(sw)) if td_pts > 0 && sw.is_finite() && sw > 0.0 => {
                    let derived = (td_pts as f64) / (2.0 * sw);
                    (derived.is_finite() && derived > 0.0).then_some(derived)
                }
                _ => None,
            });

        let te_k = acqus
            .and_then(|a| a.te_kelvin)
            .or_else(|| {
                acqus_raw
                    .get_f64("TE")
                    .filter(|&v| v.is_finite() && v > 0.0 && v <= 10_000.0)
            });

        let fq1list_hz = parse_fq1list_hz(acqus_raw, bf1_mhz, o1_hz, o1p_ppm, exp_dir);
        let spoffs_hz = parse_param_f64_vec(acqus_raw, "SPOFFS", MAX_OFFSET_LIST_ITEMS);
        let cnst21_ppm = parse_array_elem_f64(acqus_raw, "CNST", 21)
            .or_else(|| acqus_raw.get_f64("CNST21").filter(|v| v.is_finite()));

        let sf_mhz = procs
            .map(|p| p.sf)
            .or_else(|| procs_raw.and_then(|pr| pr.get_f64("SF")))
            .filter(|&v| v.is_finite() && v > 0.0);

        let sr_hz = procs_raw
            .and_then(|pr| pr.get_f64("SR"))
            .filter(|v| v.is_finite())
            .or_else(|| match sf_mhz {
                Some(sf) if bf1_mhz.is_finite() && bf1_mhz > 0.0 => {
                    let derived = (sf - bf1_mhz) * 1.0e6;
                    derived.is_finite().then_some(derived)
                }
                _ => None,
            });

        Self {
            bf1_mhz,
            d1_s,
            aq_s,
            te_k,
            fq1list_hz,
            spoffs_hz,
            cnst21_ppm,
            sf_mhz,
            sr_hz,
        }
    }

    /// Parse extended metadata directly from a raw `acqus` [`ParamSet`] (with optional `procs`).
    #[must_use]
    pub fn from_raw_params(acqus_raw: &ParamSet, procs_raw: Option<&ParamSet>) -> Self {
        Self::from_acqus_and_procs(None, acqus_raw, None, procs_raw, None)
    }
}

/// `nmrglue.fileiobase.unit_conversion` ppm mapping as built by `bruker.guess_udic` when both
/// `acqus` and `procs` are present (`sw = SW_h`, `obs = SF`, `car = (SFO1 - SF) * 1e6`).
/// Kept operation-for-operation identical to nmrglue for `< 1e-12 ppm` oracle parity.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct NmrglueUnitConversion {
    /// Size (points).
    pub size: usize,
    /// Sweep width (Hz).
    pub sw: f64,
    /// Observe frequency (MHz).
    pub obs: f64,
    /// Carrier (Hz).
    pub car: f64,
}

impl NmrglueUnitConversion {
    /// Build from acquisition + processing parameters.
    #[must_use]
    pub fn new(acq: &AcquisitionParams, procs: &ProcessingParams) -> Self {
        Self { size: procs.si, sw: acq.sw_hz, obs: procs.sf, car: (acq.sfo1 - procs.sf) * 1e6 }
    }

    /// ppm of point `pts`.
    #[must_use]
    pub fn ppm(&self, pts: f64) -> f64 {
        let size = self.size as f64;
        let delta = -self.sw / (size * self.obs);
        let first = self.car / self.obs - delta * size / 2.0;
        pts * delta + first
    }
}

/// SHA-256 digests of the raw inputs, for reproducible `.chem/` manifests.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct RawDigests {
    /// Lower-case hex SHA-256 of the `fid` file bytes.
    pub fid_sha256: String,
    /// Lower-case hex SHA-256 of the `acqus` file bytes.
    pub acqus_sha256: String,
    /// Lower-case hex SHA-256 of `fid` bytes immediately followed by `acqus` bytes.
    pub fid_acqus_sha256: String,
}

fn hex(bytes: &[u8]) -> String {
    use std::fmt::Write;
    let mut s = String::with_capacity(bytes.len() * 2);
    for b in bytes {
        let _ = write!(s, "{b:02x}");
    }
    s
}

/// Lower-case hex SHA-256 of a byte slice.
#[must_use]
pub fn sha256_hex(bytes: &[u8]) -> String {
    hex(&Sha256::digest(bytes))
}

impl RawDigests {
    /// Hash `fid` and `acqus` bytes in a single SHA-256 pass over `fid` (cloning the mid-stream
    /// hasher state before appending `acqus` so `fid` is never hashed twice).
    #[must_use]
    pub fn compute(fid: &[u8], acqus: &[u8]) -> Self {
        let mut h_fid = Sha256::new();
        h_fid.update(fid);
        Self::from_fid_hasher(h_fid, acqus)
    }

    fn from_fid_hasher(h_fid: Sha256, acqus: &[u8]) -> Self {
        let mut h_both = h_fid.clone();
        h_both.update(acqus);
        Self {
            fid_sha256: hex(&h_fid.finalize()),
            acqus_sha256: sha256_hex(acqus),
            fid_acqus_sha256: hex(&h_both.finalize()),
        }
    }
}

/// Options controlling how [`Bruker1D::read_with_options`] reads a Bruker 1D experiment folder.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BrukerReadOptions {
    /// Preferred processing number (`pdata/<procno>`, default `1`).
    pub procno: u32,
    /// When `false` and a raw `fid` is present, skip eagerly reading/decoding `pdata/<n>/{1r,1i}`
    /// binary arrays (still parsing lightweight `procs` metadata so `procs()` and
    /// `pdata_1r_available()` stay accurate; call [`Bruker1D::load_pdata_if_needed`] to decode
    /// `processed` on demand). Ignored when `fid` is absent so processed-`1r`-only folders always
    /// load `pdata` eagerly.
    pub load_pdata: bool,
}

impl Default for BrukerReadOptions {
    fn default() -> Self {
        Self { procno: 1, load_pdata: true }
    }
}

/// TopSpin processed 1D spectrum (`1r`, optional `1i`).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ProcessedSpectrum {
    /// Typed `procs`.
    pub procs: ProcessingParams,
    /// Raw `procs` parameters.
    pub procs_raw: ParamSet,
    /// `1r` scaled by `2^NC_proc`.
    pub real: Vec<f64>,
    /// `1i` scaled by `2^NC_proc`, when present.
    pub imag: Option<Vec<f64>>,
    /// `1r` exactly as stored (unscaled).
    pub real_unscaled: Vec<f64>,
}

/// A Bruker 1D experiment.
#[derive(Debug, Clone, Serialize)]
pub struct Bruker1D {
    /// Experiment directory.
    pub dir: PathBuf,
    /// Typed `acqus`.
    pub acqus: AcquisitionParams,
    /// Extended `acqus` + `procs` metadata (`D1`, `AQ`, `TE`, `FQ1LIST`, `SPOFFS`, `CNST21`, `SF`, `SR`).
    #[serde(default)]
    pub acq_params: BrukerAcqParams,
    /// Raw `acqus` parameters.
    pub acqus_raw: ParamSet,
    /// Complex FID exactly as stored: every complete complex pair in the file, including
    /// any zero padding past `TD` (TopSpin pads each FID to a 1024-byte block), unscaled.
    pub fid: Vec<Complex64>,
    /// Processed data from `pdata/<n>`, if loaded.
    pub processed: Option<ProcessedSpectrum>,
    /// SHA-256 digests of `fid` and `acqus`.
    pub digests: RawDigests,
    /// Pending `pdata/<n>` directory when loaded with `load_pdata: false`.
    #[serde(skip)]
    lazy_pdata_dir: Option<PathBuf>,
    /// Lightweight `procs` parameters parsed without decoding `1r`/`1i` when `load_pdata: false`.
    #[serde(skip)]
    procs_meta: Option<ProcessingParams>,
    /// Lower-case hex SHA-256 of the `procs` file bytes when `procs` was read.
    #[serde(skip)]
    procs_sha256: Option<String>,
}

impl PartialEq for Bruker1D {
    fn eq(&self, other: &Self) -> bool {
        self.dir == other.dir
            && self.acqus == other.acqus
            && self.acq_params == other.acq_params
            && self.acqus_raw == other.acqus_raw
            && self.fid == other.fid
            && self.processed == other.processed
            && self.digests == other.digests
    }
}

/// Open a regular file without following symlinks or blocking on FIFOs (`O_NOFOLLOW | O_NONBLOCK`
/// on Unix), verifying `metadata().is_file()` on the opened descriptor to eliminate TOCTOU.
pub(crate) fn open_regular_file_nofollow(
    path: &Path,
) -> Result<(fs::File, fs::Metadata), SpectraIoError> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt as _;
        let sym = fs::symlink_metadata(path)
            .map_err(|source| SpectraIoError::Io { path: path.to_path_buf(), source })?;
        if sym.file_type().is_symlink() {
            return Err(SpectraIoError::Io {
                path: path.to_path_buf(),
                source: std::io::Error::new(
                    std::io::ErrorKind::InvalidInput,
                    "refusing to follow symbolic link",
                ),
            });
        }
        if !sym.is_file() {
            return Err(SpectraIoError::Io {
                path: path.to_path_buf(),
                source: std::io::Error::new(
                    std::io::ErrorKind::InvalidInput,
                    "refusing to open non-regular file (FIFO/device/directory)",
                ),
            });
        }
        let file = fs::OpenOptions::new()
            .read(true)
            .custom_flags(libc::O_NOFOLLOW | libc::O_NONBLOCK)
            .open(path)
            .map_err(|source| SpectraIoError::Io { path: path.to_path_buf(), source })?;
        let meta = file
            .metadata()
            .map_err(|source| SpectraIoError::Io { path: path.to_path_buf(), source })?;
        if !meta.is_file() {
            return Err(SpectraIoError::Io {
                path: path.to_path_buf(),
                source: std::io::Error::new(
                    std::io::ErrorKind::InvalidInput,
                    "opened descriptor is not a regular file",
                ),
            });
        }
        Ok((file, meta))
    }
    #[cfg(not(unix))]
    {
        let file = fs::File::open(path)
            .map_err(|source| SpectraIoError::Io { path: path.to_path_buf(), source })?;
        let meta = file
            .metadata()
            .map_err(|source| SpectraIoError::Io { path: path.to_path_buf(), source })?;
        if !meta.is_file() {
            return Err(SpectraIoError::Io {
                path: path.to_path_buf(),
                source: std::io::Error::new(
                    std::io::ErrorKind::InvalidInput,
                    "opened descriptor is not a regular file",
                ),
            });
        }
        Ok((file, meta))
    }
}

pub(crate) fn reject_dir_symlink(dir: &Path) -> Result<(), SpectraIoError> {
    #[cfg(not(target_arch = "wasm32"))]
    {
        if let Ok(sym) = fs::symlink_metadata(dir)
            && sym.file_type().is_symlink()
        {
            return Err(SpectraIoError::Io {
                path: dir.to_path_buf(),
                source: std::io::Error::new(
                    std::io::ErrorKind::InvalidInput,
                    "refusing to read symlinked experiment directory",
                ),
            });
        }
    }
    #[cfg(target_arch = "wasm32")]
    {
        let _ = dir;
    }
    Ok(())
}

/// Like [`find_file_case_insensitive`], but on native OS targets also returns matching symlinks or
/// FIFOs so [`open_regular_file_nofollow`] fails closed instead of silently skipping them.
pub(crate) fn find_entry_for_open_case_insensitive(dir: &Path, name: &str) -> Option<PathBuf> {
    #[cfg(not(target_arch = "wasm32"))]
    {
        let direct = dir.join(name);
        if let Ok(sym) = fs::symlink_metadata(&direct)
            && !sym.is_dir()
        {
            return Some(direct);
        }
        let entries = fs::read_dir(dir).ok()?;
        let mut matches: Vec<PathBuf> = entries
            .filter_map(Result::ok)
            .filter(|e| {
                e.file_name()
                    .to_str()
                    .is_some_and(|n| n.eq_ignore_ascii_case(name))
            })
            .map(|e| e.path())
            .filter(|p| fs::symlink_metadata(p).is_ok_and(|m| !m.is_dir()))
            .collect();
        matches.sort();
        matches.into_iter().next()
    }
    #[cfg(target_arch = "wasm32")]
    {
        find_file_case_insensitive(dir, name)
    }
}

pub(crate) fn read_file_bounded(path: &Path, max_bytes: usize) -> Result<Vec<u8>, SpectraIoError> {
    use std::io::Read;

    let (file, meta) = open_regular_file_nofollow(path)?;
    let meta_len = meta.len();
    if meta_len > max_bytes as u64 {
        return Err(SpectraIoError::TooLarge {
            path: path.to_path_buf(),
            actual_bytes: meta_len,
            max_bytes,
        });
    }
    let initial_cap = usize::try_from(meta_len).unwrap_or(0).min(max_bytes);
    let mut bytes = Vec::with_capacity(initial_cap);
    let limit = (max_bytes as u64).saturating_add(1);
    file.take(limit)
        .read_to_end(&mut bytes)
        .map_err(|source| SpectraIoError::Io { path: path.to_path_buf(), source })?;
    if bytes.len() > max_bytes {
        return Err(SpectraIoError::TooLarge {
            path: path.to_path_buf(),
            actual_bytes: bytes.len() as u64,
            max_bytes,
        });
    }
    Ok(bytes)
}

fn read_text(path: &Path) -> Result<(String, Vec<u8>), SpectraIoError> {
    let bytes = read_file_bounded(path, MAX_BRUKER_PARAM_BYTES)?;
    // Parameter files are ASCII/Latin-1; decode losslessly byte-per-char.
    let text: String = bytes.iter().map(|&b| char::from(b)).collect();
    Ok((text, bytes))
}

/// Maximum absolute `NC` / `NC_proc` power-of-two exponent supported without overflowing
/// downstream `f32` viewport envelopes or `arPLS` linear algebra (`2^31 * 2^64 ≈ 4e28 < f32::MAX`,
/// and `(4e28)^2 ≈ 1.6e57 << f64::MAX`).
const MAX_NC_EXPONENT: i32 = 64;

fn clamp_nc(raw: i64) -> i32 {
    #[allow(clippy::cast_possible_truncation)]
    let c = raw.clamp(-i64::from(MAX_NC_EXPONENT), i64::from(MAX_NC_EXPONENT)) as i32;
    c
}

/// Safe `2^e` scaling factor: clamps extreme exponents to `[-MAX_NC_EXPONENT, MAX_NC_EXPONENT]`
/// so the returned scale is always strictly finite and strictly positive (`> 0.0`).
fn pow2(e: i32) -> f64 {
    let clamped = e.clamp(-MAX_NC_EXPONENT, MAX_NC_EXPONENT);
    let scale = 2.0_f64.powi(clamped);
    debug_assert!(scale.is_finite() && scale > 0.0);
    scale
}

/// `Path::exists`, routed through `fs::metadata` (as std does) so that it also sees the in-memory
/// files of the browser build. See `bondsmith-memfs`.
#[must_use]
pub fn path_exists(path: &Path) -> bool {
    fs::metadata(path).is_ok()
}

/// `Path::is_file`; see [`path_exists`].
#[must_use]
pub fn path_is_file(path: &Path) -> bool {
    fs::metadata(path).is_ok_and(|m| m.is_file())
}

/// `Path::is_dir`; see [`path_exists`].
#[must_use]
pub fn path_is_dir(path: &Path) -> bool {
    fs::metadata(path).is_ok_and(|m| m.is_dir())
}

/// Resolve a file inside `dir` by name, trying exact match first and falling back to an
/// ASCII case-insensitive directory scan (handles `FID`, `ACQUS`, `PROCS`, `1R`, `1I` on
/// case-sensitive filesystems).
#[must_use]
pub fn find_file_case_insensitive(dir: &Path, name: &str) -> Option<PathBuf> {
    let direct = dir.join(name);
    if path_is_file(&direct) {
        return Some(direct);
    }
    let entries = fs::read_dir(dir).ok()?;
    let mut matches: Vec<PathBuf> = entries
        .filter_map(Result::ok)
        .filter(|e| {
            e.file_name()
                .to_str()
                .is_some_and(|n| n.eq_ignore_ascii_case(name))
        })
        .map(|e| e.path())
        .filter(|p| path_is_file(p))
        .collect();
    matches.sort();
    matches.into_iter().next()
}

/// Resolve a subdirectory inside `dir` by name, trying an exact match first and falling back
/// to an ASCII case-insensitive directory scan (handles `PDATA` / `PData` on case-sensitive
/// filesystems).
#[must_use]
pub fn find_dir_case_insensitive(dir: &Path, target: &str) -> Option<PathBuf> {
    let direct = dir.join(target);
    if path_is_dir(&direct) {
        return Some(direct);
    }
    let entries = fs::read_dir(dir).ok()?;
    let mut matches: Vec<PathBuf> = entries
        .filter_map(Result::ok)
        .filter(|e| {
            e.file_name()
                .to_str()
                .is_some_and(|n| n.eq_ignore_ascii_case(target))
        })
        .map(|e| e.path())
        .filter(|p| path_is_dir(p))
        .collect();
    matches.sort();
    matches.into_iter().next()
}

fn has_procs_and_1r(pdir: &Path) -> bool {
    find_file_case_insensitive(pdir, "procs").is_some()
        && find_file_case_insensitive(pdir, "1r").is_some()
}

/// Locate a valid `pdata/<n>` directory containing both `procs` and `1r` (case-insensitively),
/// preferring `procno` when `Some` and falling back to the lowest numeric `pdata/<n>`.
#[must_use]
pub fn resolve_pdata_dir(exp_dir: &Path, procno: Option<u32>) -> Option<(u32, PathBuf)> {
    let pdata_root = find_dir_case_insensitive(exp_dir, "pdata")?;
    if let Some(preferred_procno) = procno {
        let preferred = pdata_root.join(preferred_procno.to_string());
        if path_is_dir(&preferred) && has_procs_and_1r(&preferred) {
            return Some((preferred_procno, preferred));
        }
    }
    let entries = fs::read_dir(&pdata_root).ok()?;
    let mut numeric_dirs: Vec<(u32, PathBuf)> = entries
        .filter_map(Result::ok)
        .filter_map(|e| {
            let num = e.file_name().to_str()?.parse::<u32>().ok()?;
            let p = e.path();
            if path_is_dir(&p) && has_procs_and_1r(&p) {
                Some((num, p))
            } else {
                None
            }
        })
        .collect();
    numeric_dirs.sort_by(|(num_a, path_a), (num_b, path_b)| {
        num_a.cmp(num_b).then_with(|| path_a.cmp(path_b))
    });
    numeric_dirs.into_iter().next()
}

/// Scale decoded samples by `scale`, validating that finite inputs do not overflow past
/// `f32::MAX` (which would overflow `NMR1` viewport bins to `±inf` or `arPLS` variance to `NaN`).
fn scale_samples_checked(
    unscaled: &[f64],
    scale: f64,
    file: &'static str,
    key: &str,
) -> Result<Vec<f64>, SpectraIoError> {
    if !(scale.is_finite() && scale > 0.0) {
        return Err(SpectraIoError::missing(file, key));
    }
    let max_mag = f64::from(f32::MAX);
    let mut out = Vec::with_capacity(unscaled.len());
    for &v in unscaled {
        if !v.is_finite() {
            return Err(SpectraIoError::missing(file, key));
        }
        let s = v * scale;
        if !s.is_finite() || s.abs() > max_mag {
            return Err(SpectraIoError::missing(file, key));
        }
        out.push(s);
    }
    Ok(out)
}

/// Stream `fid`, decode complex pairs, and update SHA-256 in a single pass over the file
/// bytes (no duplicate full-file buffer allocation and no double SHA-256 pass).
fn read_decode_hash_fid(
    path: &Path,
    ty: SampleType,
    order: ByteOrder,
) -> Result<(Vec<Complex64>, Sha256), SpectraIoError> {
    use std::io::Read;

    let (file, meta) = open_regular_file_nofollow(path)?;
    let meta_len = meta.len();
    if meta_len > MAX_BRUKER_FID_BYTES as u64 {
        return Err(SpectraIoError::TooLarge {
            path: path.to_path_buf(),
            actual_bytes: meta_len,
            max_bytes: MAX_BRUKER_FID_BYTES,
        });
    }
    let w = ty.width();
    let pair_w = w * 2;
    let capacity = usize::try_from(meta_len)
        .ok()
        .map_or(0, |len| len.min(MAX_BRUKER_FID_BYTES) / pair_w);

    let mut limited = file.take((MAX_BRUKER_FID_BYTES as u64).saturating_add(1));
    let mut fid = Vec::with_capacity(capacity);
    let mut hasher = Sha256::new();
    let mut buf = [0u8; 65_536];
    let mut carry = [0u8; 16]; // pair_w is at most 16 bytes (2 * f64)
    let mut carry_len = 0usize;
    let mut total_bytes = 0usize;

    loop {
        let n = limited
            .read(&mut buf)
            .map_err(|source| SpectraIoError::Io { path: path.to_path_buf(), source })?;
        if n == 0 {
            break;
        }
        total_bytes = total_bytes.saturating_add(n);
        if total_bytes > MAX_BRUKER_FID_BYTES {
            return Err(SpectraIoError::TooLarge {
                path: path.to_path_buf(),
                actual_bytes: total_bytes as u64,
                max_bytes: MAX_BRUKER_FID_BYTES,
            });
        }
        let chunk = &buf[..n];
        hasher.update(chunk);

        let mut offset = 0usize;
        if carry_len > 0 {
            let need = pair_w - carry_len;
            if n < need {
                carry[carry_len..carry_len + n].copy_from_slice(chunk);
                carry_len += n;
                continue;
            }
            carry[carry_len..pair_w].copy_from_slice(&chunk[..need]);
            let re = decode_one_sample(&carry[..w], ty, order);
            let im = decode_one_sample(&carry[w..pair_w], ty, order);
            if !re.is_finite() || !im.is_finite() {
                return Err(SpectraIoError::missing("fid", "non-finite sample"));
            }
            fid.push(Complex64::new(re, im));
            carry_len = 0;
            offset = need;
        }

        let rem = &chunk[offset..];
        let pairs_iter = rem.chunks_exact(pair_w);
        let tail = pairs_iter.remainder();
        for c in pairs_iter {
            let re = decode_one_sample(&c[..w], ty, order);
            let im = decode_one_sample(&c[w..pair_w], ty, order);
            if !re.is_finite() || !im.is_finite() {
                return Err(SpectraIoError::missing("fid", "non-finite sample"));
            }
            fid.push(Complex64::new(re, im));
        }
        if !tail.is_empty() {
            carry[..tail.len()].copy_from_slice(tail);
            carry_len = tail.len();
        }
    }

    if carry_len != 0 {
        if !total_bytes.is_multiple_of(w) {
            return Err(SpectraIoError::Truncated {
                what: "fid".to_string(),
                bytes: total_bytes,
                width: w,
            });
        }
        return Err(SpectraIoError::OddSampleCount(total_bytes / w));
    }

    Ok((fid, hasher))
}

impl Bruker1D {
    /// Construct an in-memory [`Bruker1D`] directly without temporary disk I/O (used by
    /// `Varian1D::to_bruker_compat` and synthetic tests).
    #[must_use]
    pub fn from_in_memory(
        dir: PathBuf,
        acqus: AcquisitionParams,
        acqus_raw: ParamSet,
        fid: Vec<Complex64>,
        digests: RawDigests,
    ) -> Self {
        let acq_params =
            BrukerAcqParams::from_acqus_and_procs(Some(&acqus), &acqus_raw, None, None, None);
        Self {
            dir,
            acqus,
            acq_params,
            acqus_raw,
            fid,
            processed: None,
            digests,
            lazy_pdata_dir: None,
            procs_meta: None,
            procs_sha256: None,
        }
    }

    /// Read a Bruker 1D experiment folder using processing number `1` (eagerly decoding `pdata`
    /// when present for full backwards compatibility).
    ///
    /// # Errors
    /// I/O errors, missing required parameters, unsupported `DTYPA`, truncated `fid`.
    pub fn read(dir: impl AsRef<Path>) -> Result<Self, SpectraIoError> {
        Self::read_with_procno(dir, 1)
    }

    /// Read a Bruker 1D experiment folder quickly, skipping eager decode of `pdata/<n>/{1r,1i}`
    /// binary arrays whenever a raw `fid` is present.
    ///
    /// Lightweight `procs` metadata is still parsed so [`Self::procs`] and
    /// [`Self::pdata_1r_available`] remain accurate; call [`Self::load_pdata_if_needed`] to
    /// materialize `processed` on demand. Processed-`1r`-only folders (without `fid`) still load
    /// `pdata` eagerly.
    ///
    /// # Errors
    /// I/O errors, missing required parameters, unsupported `DTYPA`, truncated `fid`.
    pub fn read_fast(dir: impl AsRef<Path>) -> Result<Self, SpectraIoError> {
        Self::read_with_options(dir, BrukerReadOptions { procno: 1, load_pdata: false })
    }

    /// Read a Bruker 1D experiment folder with an explicit processing number.
    ///
    /// Resolves `acqus`, `fid`, `pdata/<n>/{procs,1r,1i}` case-insensitively and falls back
    /// to the lowest numeric `pdata/<n>` when `pdata/<procno>` is absent. If raw `fid` is
    /// missing but a valid processed `pdata/<n>/{procs,1r}` spectrum exists alongside `acqus`,
    /// succeeds with an empty `fid` (`has_fid() == false`, `pdata_1r_available() == true`).
    ///
    /// # Errors
    /// I/O errors (including when neither `fid` nor `pdata/<n>/{procs,1r}` exists),
    /// missing required parameters, unsupported data types, truncated files.
    pub fn read_with_procno(dir: impl AsRef<Path>, procno: u32) -> Result<Self, SpectraIoError> {
        Self::read_with_options(dir, BrukerReadOptions { procno, load_pdata: true })
    }

    /// Read a Bruker 1D experiment folder with explicit [`BrukerReadOptions`].
    ///
    /// # Errors
    /// I/O errors (including when neither `fid` nor `pdata/<n>/{procs,1r}` exists),
    /// missing required parameters, unsupported data types, truncated files.
    pub fn read_with_options(
        dir: impl AsRef<Path>,
        opts: BrukerReadOptions,
    ) -> Result<Self, SpectraIoError> {
        let dir = dir.as_ref().to_path_buf();
        reject_dir_symlink(&dir)?;
        let acqus_path = find_entry_for_open_case_insensitive(&dir, "acqus")
            .unwrap_or_else(|| dir.join("acqus"));
        let (acqus_text, acqus_bytes) = read_text(&acqus_path)?;
        let acqus_raw = ParamSet::parse(&acqus_text);
        let acqus = AcquisitionParams::from_params(&acqus_raw)?;

        let pdata_dir = resolve_pdata_dir(&dir, Some(opts.procno)).map(|(_, p)| p);

        let (fid, fid_hasher, processed, lazy_pdata_dir, procs_meta, procs_raw_lazy, procs_sha256) =
            if let Some(fid_path) = find_entry_for_open_case_insensitive(&dir, "fid") {
                let (fid, fid_hasher) =
                    read_decode_hash_fid(&fid_path, acqus.dtypa, acqus.bytorda)?;
                if opts.load_pdata || fid.is_empty() || acqus.td_complex() == 0 {
                    // When a valid raw FID exists, treat corrupt/unsupported pdata (e.g. a broken
                    // secondary procno with unsupported DTYPP) as non-fatal so the FID stays readable.
                    let (processed, procs_sha) = match pdata_dir
                        .and_then(|pdir| Self::read_pdata_with_hash(&pdir).ok())
                    {
                        Some((p, hash)) => (Some(p), Some(hash)),
                        None => (None, None),
                    };
                    (fid, fid_hasher, processed, None, None, None, procs_sha)
                } else {
                    let (lazy_dir, meta, raw_meta, procs_sha) = match pdata_dir {
                        Some(pdir) => match Self::read_procs_meta(&pdir) {
                            Ok((procs, procs_raw, has_nonempty_1r, hash)) => (
                                has_nonempty_1r.then_some(pdir),
                                Some(procs),
                                Some(procs_raw),
                                Some(hash),
                            ),
                            Err(_) => (None, None, None, None),
                        },
                        None => (None, None, None, None),
                    };
                    (fid, fid_hasher, None, lazy_dir, meta, raw_meta, procs_sha)
                }
            } else {
                let (processed, procs_sha) = match pdata_dir.map(|pdir| Self::read_pdata_with_hash(&pdir)) {
                    Some(Ok((p, hash))) => (Some(p), Some(hash)),
                    Some(Err(e)) => return Err(e),
                    None => (None, None),
                };
                if processed.as_ref().is_some_and(|p| !p.real.is_empty()) {
                    // Processed-1r-only Bruker folder: no raw `fid`, but valid `pdata/<n>/{procs,1r}`.
                    (Vec::new(), Sha256::new(), processed, None, None, None, procs_sha)
                } else {
                    return Err(SpectraIoError::Io {
                        path: dir.join("fid"),
                        source: std::io::Error::new(
                            std::io::ErrorKind::NotFound,
                            "neither raw fid nor processed pdata/<n>/{procs,1r} found",
                        ),
                    });
                }
            };

        let procs_ref = processed.as_ref().map(|p| &p.procs).or(procs_meta.as_ref());
        let procs_raw_ref = processed
            .as_ref()
            .map(|p| &p.procs_raw)
            .or(procs_raw_lazy.as_ref());
        let acq_params = BrukerAcqParams::from_acqus_and_procs(
            Some(&acqus),
            &acqus_raw,
            procs_ref,
            procs_raw_ref,
            Some(&dir),
        );

        let digests = RawDigests::from_fid_hasher(fid_hasher, &acqus_bytes);
        Ok(Self {
            dir,
            acqus,
            acq_params,
            acqus_raw,
            fid,
            processed,
            digests,
            lazy_pdata_dir,
            procs_meta,
            procs_sha256,
        })
    }

    fn read_procs_meta(
        pdir: &Path,
    ) -> Result<(ProcessingParams, ParamSet, bool, String), SpectraIoError> {
        let procs_path = find_file_case_insensitive(pdir, "procs")
            .unwrap_or_else(|| pdir.join("procs"));
        let (text, procs_bytes) = read_text(&procs_path)?;
        let procs_sha = sha256_hex(&procs_bytes);
        let procs_raw = ParamSet::parse(&text);
        let procs = ProcessingParams::from_params(&procs_raw)?;
        let sample_width = procs.dtypp.width() as u64;
        let has_nonempty_1r = find_file_case_insensitive(pdir, "1r")
            .and_then(|p| fs::metadata(p).ok())
            .is_some_and(|m| m.len() > 0 && m.len().is_multiple_of(sample_width));
        Ok((procs, procs_raw, has_nonempty_1r, procs_sha))
    }

    fn read_pdata_with_hash(pdir: &Path) -> Result<(ProcessedSpectrum, String), SpectraIoError> {
        reject_dir_symlink(pdir)?;
        let procs_path = find_entry_for_open_case_insensitive(pdir, "procs")
            .unwrap_or_else(|| pdir.join("procs"));
        let (text, procs_bytes) = read_text(&procs_path)?;
        let procs_sha = sha256_hex(&procs_bytes);
        let procs_raw = ParamSet::parse(&text);
        let procs = ProcessingParams::from_params(&procs_raw)?;
        let scale = pow2(procs.nc_proc);
        let r_path = find_entry_for_open_case_insensitive(pdir, "1r")
            .unwrap_or_else(|| pdir.join("1r"));
        let r_bytes = read_file_bounded(&r_path, MAX_BRUKER_FID_BYTES)?;
        let mut real_unscaled = decode_samples(&r_bytes, procs.dtypp, procs.bytordp, "1r")?;
        if procs.si > 0 && real_unscaled.len() > procs.si {
            real_unscaled.truncate(procs.si);
        }
        let real = scale_samples_checked(&real_unscaled, scale, "procs", "NC_proc")?;
        let imag = if let Some(i_path) = find_entry_for_open_case_insensitive(pdir, "1i") {
            let i_bytes = read_file_bounded(&i_path, MAX_BRUKER_FID_BYTES)?;
            let mut raw = decode_samples(&i_bytes, procs.dtypp, procs.bytordp, "1i")?;
            if procs.si > 0 && raw.len() > procs.si {
                raw.truncate(procs.si);
            }
            Some(scale_samples_checked(&raw, scale, "procs", "NC_proc")?)
        } else {
            None
        };
        Ok((ProcessedSpectrum { procs, procs_raw, real, imag, real_unscaled }, procs_sha))
    }

    /// Decode and cache `pdata/<n>/{procs,1r,1i}` on demand when the experiment was opened
    /// with lazy `pdata` loading (`load_pdata: false`).
    ///
    /// If `processed` is already loaded, returns it immediately without disk I/O.
    ///
    /// # Errors
    /// Returns any I/O, parameter, or sample-decoding error from reading `pdata`.
    pub fn load_pdata_if_needed(&mut self) -> Result<Option<&ProcessedSpectrum>, SpectraIoError> {
        if self.processed.is_some() {
            return Ok(self.processed.as_ref());
        }
        if let Some(pdir) = self.lazy_pdata_dir.as_deref() {
            let (parsed, procs_sha) = Self::read_pdata_with_hash(pdir)?;
            self.acq_params = BrukerAcqParams::from_acqus_and_procs(
                Some(&self.acqus),
                &self.acqus_raw,
                Some(&parsed.procs),
                Some(&parsed.procs_raw),
                Some(&self.dir),
            );
            self.processed = Some(parsed);
            self.procs_sha256 = Some(procs_sha);
            self.lazy_pdata_dir = None;
            self.procs_meta = None;
        }
        Ok(self.processed.as_ref())
    }

    /// Lower-case hex SHA-256 of the `procs` file bytes when `procs` was read.
    #[must_use]
    pub fn procs_sha256(&self) -> Option<&str> {
        self.procs_sha256.as_deref()
    }

    /// Deterministic tree-manifest SHA-256 over the experiment's raw file hashes
    /// (`"acqus:<sha>\nfid:<sha>"`, plus `"\nprocs:<sha>"` when `procs` is present).
    #[must_use]
    pub fn tree_manifest_sha256(&self) -> String {
        let mut h = Sha256::new();
        h.update(b"acqus:");
        h.update(self.digests.acqus_sha256.as_bytes());
        h.update(b"\nfid:");
        h.update(self.digests.fid_sha256.as_bytes());
        if let Some(procs_sha) = &self.procs_sha256 {
            h.update(b"\nprocs:");
            h.update(procs_sha.as_bytes());
        }
        hex(&h.finalize())
    }

    /// `true` when raw time-domain FID samples are present.
    #[must_use]
    pub fn has_fid(&self) -> bool {
        !self.fid.is_empty()
    }

    /// `true` when a non-empty processed `1r` spectrum (`pdata/<n>/{procs,1r}`) is available
    /// (whether already decoded or available for lazy decode via [`Self::load_pdata_if_needed`]).
    #[must_use]
    pub fn pdata_1r_available(&self) -> bool {
        self.processed.as_ref().is_some_and(|p| !p.real.is_empty())
            || self.lazy_pdata_dir.is_some()
    }

    /// The acquired portion of the FID (`min(len, TD/2)` complex points; drops block padding).
    #[must_use]
    pub fn fid_td(&self) -> &[Complex64] {
        &self.fid[..self.fid.len().min(self.acqus.td_complex())]
    }

    /// `true` when the stored file holds more complex points than `TD/2` (1024-byte padding).
    #[must_use]
    pub fn is_block_padded(&self) -> bool {
        self.fid.len() > self.acqus.td_complex()
    }

    /// Multiplier applied by [`Self::fid_nc_scaled`]: `2^NC` for `DTYPA = 0`, else `1`.
    #[must_use]
    pub fn fid_scale(&self) -> f64 {
        if self.acqus.dtypa == SampleType::I32 { pow2(self.acqus.nc) } else { 1.0 }
    }

    /// Full stored FID multiplied by [`Self::fid_scale`] (mandatory `2^NC` scaling).
    #[must_use]
    pub fn fid_nc_scaled(&self) -> Vec<Complex64> {
        let s = self.fid_scale();
        self.fid.iter().map(|z| z * s).collect()
    }

    /// Typed processing parameters, if `pdata` was found (available even before lazy `1r` decode).
    #[must_use]
    pub fn procs(&self) -> Option<&ProcessingParams> {
        self.processed.as_ref().map(|p| &p.procs).or(self.procs_meta.as_ref())
    }

    /// nmrglue-compatible unit conversion (needs `procs`).
    #[must_use]
    pub fn nmrglue_uc(&self) -> Option<NmrglueUnitConversion> {
        self.procs().map(|p| NmrglueUnitConversion::new(&self.acqus, p))
    }

    /// Nominal group delay from parameters (see [`resolve_group_delay`]).
    #[must_use]
    pub fn group_delay(&self) -> (f64, GroupDelaySource) {
        resolve_group_delay(&self.acqus)
    }
}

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
use serde::Serialize;
use sha2::{Digest, Sha256};

use crate::dsp_table::dspfvs_group_delay;
use crate::error::SpectraIoError;
use crate::jcamp::ParamSet;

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
    if bytes.len() % w != 0 {
        return Err(SpectraIoError::Truncated {
            what: what.to_string(),
            bytes: bytes.len(),
            width: w,
        });
    }
    let out = bytes
        .chunks_exact(w)
        .map(|c| match (ty, order) {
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
        })
        .collect();
    Ok(out)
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
    /// Returns [`SpectraIoError::MissingParameter`] when a required key is absent.
    pub fn from_params(p: &ParamSet) -> Result<Self, SpectraIoError> {
        let req_f = |k: &str| p.get_f64(k).ok_or_else(|| SpectraIoError::missing("acqus", k));
        let req_i = |k: &str| p.get_i64(k).ok_or_else(|| SpectraIoError::missing("acqus", k));
        let td = usize::try_from(req_i("TD")?).map_err(|_| SpectraIoError::missing("acqus", "TD>=0"))?;
        let sfo1 = req_f("SFO1")?;
        let bf1 = req_f("BF1")?;
        let o1 = p.get_f64("O1").unwrap_or((sfo1 - bf1) * 1e6);
        let nc = i32::try_from(p.get_i64("NC").unwrap_or(0)).unwrap_or(0);
        Ok(Self {
            td,
            dtypa: SampleType::from_code(p.get_i64("DTYPA").unwrap_or(0))?,
            bytorda: ByteOrder::from_code(p.get_i64("BYTORDA").unwrap_or(0)),
            nc,
            sw_ppm: req_f("SW")?,
            sw_hz: req_f("SW_h")?,
            sfo1,
            bf1,
            o1,
            o1p: p.get_f64("O1P").unwrap_or(o1 / bf1),
            dspfvs: p.get_i64("DSPFVS").unwrap_or(0),
            decim: p.get_i64("DECIM").unwrap_or(0),
            grpdly: p.get_f64("GRPDLY"),
            digmod: p.get_i64("DIGMOD").unwrap_or(0),
            aq_mod: p.get_i64("AQ_mod").unwrap_or(0),
            nuc1: p.get_str("NUC1").unwrap_or("").to_string(),
            solvent: p.get_str("SOLVENT").unwrap_or("").to_string(),
            pulprog: p.get_str("PULPROG").unwrap_or("").to_string(),
            te_kelvin: p.get_f64("TE"),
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
    if let Some(g) = acq.grpdly {
        if g > 0.0 {
            return (g, GroupDelaySource::AcqusGrpdly);
        }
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
    /// Returns [`SpectraIoError::MissingParameter`] when a required key is absent.
    pub fn from_params(p: &ParamSet) -> Result<Self, SpectraIoError> {
        let req_f = |k: &str| p.get_f64(k).ok_or_else(|| SpectraIoError::missing("procs", k));
        let si = p
            .get_i64("SI")
            .and_then(|v| usize::try_from(v).ok())
            .ok_or_else(|| SpectraIoError::missing("procs", "SI"))?;
        Ok(Self {
            si,
            dtypp: SampleType::from_code(p.get_i64("DTYPP").unwrap_or(0))?,
            bytordp: ByteOrder::from_code(p.get_i64("BYTORDP").unwrap_or(0)),
            nc_proc: i32::try_from(p.get_i64("NC_proc").unwrap_or(0)).unwrap_or(0),
            sw_p_hz: req_f("SW_p")?,
            sf: req_f("SF")?,
            offset_ppm: req_f("OFFSET")?,
            phc0: p.get_f64("PHC0").unwrap_or(0.0),
            phc1: p.get_f64("PHC1").unwrap_or(0.0),
            lb: p.get_f64("LB").unwrap_or(0.0),
            gb: p.get_f64("GB").unwrap_or(0.0),
            ssb: p.get_f64("SSB").unwrap_or(0.0),
            wdw: p.get_i64("WDW").unwrap_or(0),
            bc_mod: p.get_i64("BC_mod").unwrap_or(0),
            pknl: p.get_bool("PKNL").unwrap_or(false),
            fcor: p.get_f64("FCOR").unwrap_or(0.5),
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
    /// Hash `fid` and `acqus` bytes.
    #[must_use]
    pub fn compute(fid: &[u8], acqus: &[u8]) -> Self {
        let mut h = Sha256::new();
        h.update(fid);
        h.update(acqus);
        Self {
            fid_sha256: sha256_hex(fid),
            acqus_sha256: sha256_hex(acqus),
            fid_acqus_sha256: hex(&h.finalize()),
        }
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
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Bruker1D {
    /// Experiment directory.
    pub dir: PathBuf,
    /// Typed `acqus`.
    pub acqus: AcquisitionParams,
    /// Raw `acqus` parameters.
    pub acqus_raw: ParamSet,
    /// Complex FID exactly as stored: every complete complex pair in the file, including
    /// any zero padding past `TD` (TopSpin pads each FID to a 1024-byte block), unscaled.
    pub fid: Vec<Complex64>,
    /// Processed data from `pdata/<n>`, if present.
    pub processed: Option<ProcessedSpectrum>,
    /// SHA-256 digests of `fid` and `acqus`.
    pub digests: RawDigests,
}

fn read_file(path: &Path) -> Result<Vec<u8>, SpectraIoError> {
    fs::read(path).map_err(|source| SpectraIoError::Io { path: path.to_path_buf(), source })
}

fn read_text(path: &Path) -> Result<(String, Vec<u8>), SpectraIoError> {
    let bytes = read_file(path)?;
    // Parameter files are ASCII/Latin-1; decode losslessly byte-per-char.
    let text: String = bytes.iter().map(|&b| char::from(b)).collect();
    Ok((text, bytes))
}

fn pow2(e: i32) -> f64 {
    2.0_f64.powi(e)
}

impl Bruker1D {
    /// Read a Bruker 1D experiment folder using processing number `1`.
    ///
    /// # Errors
    /// I/O errors, missing required parameters, unsupported `DTYPA`, truncated `fid`.
    pub fn read(dir: impl AsRef<Path>) -> Result<Self, SpectraIoError> {
        Self::read_with_procno(dir, 1)
    }

    /// Read a Bruker 1D experiment folder with an explicit processing number.
    ///
    /// # Errors
    /// I/O errors, missing required parameters, unsupported data types, truncated files.
    pub fn read_with_procno(dir: impl AsRef<Path>, procno: u32) -> Result<Self, SpectraIoError> {
        let dir = dir.as_ref().to_path_buf();
        let (acqus_text, acqus_bytes) = read_text(&dir.join("acqus"))?;
        let acqus_raw = ParamSet::parse(&acqus_text);
        let acqus = AcquisitionParams::from_params(&acqus_raw)?;
        let fid_bytes = read_file(&dir.join("fid"))?;
        let samples = decode_samples(&fid_bytes, acqus.dtypa, acqus.bytorda, "fid")?;
        if samples.len() % 2 != 0 {
            return Err(SpectraIoError::OddSampleCount(samples.len()));
        }
        let fid: Vec<Complex64> =
            samples.chunks_exact(2).map(|c| Complex64::new(c[0], c[1])).collect();
        let digests = RawDigests::compute(&fid_bytes, &acqus_bytes);

        let pdir = dir.join("pdata").join(procno.to_string());
        let processed = if pdir.join("procs").is_file() && pdir.join("1r").is_file() {
            Some(Self::read_pdata(&pdir)?)
        } else {
            None
        };
        Ok(Self { dir, acqus, acqus_raw, fid, processed, digests })
    }

    fn read_pdata(pdir: &Path) -> Result<ProcessedSpectrum, SpectraIoError> {
        let (text, _) = read_text(&pdir.join("procs"))?;
        let procs_raw = ParamSet::parse(&text);
        let procs = ProcessingParams::from_params(&procs_raw)?;
        let scale = pow2(procs.nc_proc);
        let real_unscaled =
            decode_samples(&read_file(&pdir.join("1r"))?, procs.dtypp, procs.bytordp, "1r")?;
        let real = real_unscaled.iter().map(|v| v * scale).collect();
        let imag = if pdir.join("1i").is_file() {
            let raw = decode_samples(&read_file(&pdir.join("1i"))?, procs.dtypp, procs.bytordp, "1i")?;
            Some(raw.into_iter().map(|v| v * scale).collect())
        } else {
            None
        };
        Ok(ProcessedSpectrum { procs, procs_raw, real, imag, real_unscaled })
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

    /// Typed processing parameters, if `pdata` was found.
    #[must_use]
    pub fn procs(&self) -> Option<&ProcessingParams> {
        self.processed.as_ref().map(|p| &p.procs)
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

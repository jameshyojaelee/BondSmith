//! Pure-Rust Varian / Agilent 2D NMR (`fid` + `procpar`) reader.
//!
//! Each `t1` increment is stored as one trace per value of the `phase` array, with `phase`
//! varying fastest, so trace `r` holds increment `r / n_phase` and phase `r % n_phase`.
//!
//! Orientation, checked against real HSQC (echo-antiecho) and TOCSY (hypercomplex) data:
//!
//! * `F2`: the stored traces have high ppm at **negative** frequency, opposite to Bruker. They are
//!   returned as stored; [`apply_varian_quadrature_sign`] conjugates them.
//! * `F1`: the interferogram defined by `f1coef` already has high ppm at positive frequency.
//!
//! [`Varian2D::to_states`] accounts for both, and for the echo-antiecho recombination, entirely in
//! memory.

use std::path::{Path, PathBuf};

use num_complex::Complex64;
use serde::Serialize;

use crate::bruker::{
    AcquisitionParams, ByteOrder, SampleType, find_file_case_insensitive, read_file_bounded,
    sha256_hex,
};
use crate::error::SpectraIoError;
use crate::varian::{
    MAX_PROCPAR_BYTES, S_32, S_DATA, S_FLOAT, S_SPEC, VARIAN_BLOCK_HEADER_BYTES,
    VARIAN_FILE_HEADER_BYTES, VarianBlockHeader, VarianFileHeader, VarianParams,
    normalize_varian_nucleus, parse_procpar,
};

/// Maximum 2D `fid` file size accepted (`256 MiB`).
pub const MAX_VARIAN_2D_BYTES: usize = 256 * 1024 * 1024;

/// Maximum complex points per trace, and maximum traces (`16,384`).
pub const MAX_DIM_POINTS: usize = 16_384;

/// Largest `|scale|` accepted. The vendor software evaluates `1 << |scale|` in a 32-bit integer.
const MAX_BLOCK_SCALE: u16 = 30;

fn varian_err(file: &'static str, reason: impl Into<String>) -> SpectraIoError {
    SpectraIoError::MissingParameter { file, key: reason.into() }
}

/// How the indirect dimension was made phase-sensitive.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub enum VarianQuadrature {
    /// One trace per increment (absolute value).
    SinglePhase,
    /// One trace per increment, `phase = 3`.
    Tppi,
    /// Cosine and sine traces per increment (`phase = 1,2`).
    ///
    /// Also covers States-TPPI: `procpar` has no flag that tells the two apart, and the vendor's
    /// States-TPPI sequences process with the same coefficients.
    States,
    /// Echo and antiecho traces per increment: `f1coef` mixes the traces.
    EchoAntiecho,
    /// A phase array without a known recombination.
    Other,
}

/// Referencing of one dimension.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Varian2DAxis {
    /// Nucleus (e.g. `"1H"`, `"13C"`); empty when not stored.
    pub nucleus: String,
    /// Transmitter or decoupler frequency (MHz).
    pub freq_mhz: f64,
    /// Frequency of 0 ppm (MHz).
    pub ref_mhz: f64,
    /// Spectral width (Hz).
    pub sw_hz: f64,
    /// Chemical shift of the left edge, the first point of [`Self::ppm_axis`].
    pub left_ppm: f64,
}

impl Varian2DAxis {
    fn new(nucleus: &str, freq_mhz: f64, sw_hz: f64, rfl: f64, rfp: f64, reffrq: Option<f64>) -> Self {
        let ref_mhz = reffrq.unwrap_or(freq_mhz);
        // `rfl` is the reference line's distance from the right edge and `rfp` its shift, in Hz.
        let left_hz = if rfl != 0.0 || rfp != 0.0 {
            sw_hz - rfl + rfp
        } else {
            (freq_mhz - ref_mhz) * 1e6 + 0.5 * sw_hz
        };
        Self {
            nucleus: normalize_varian_nucleus(nucleus),
            freq_mhz,
            ref_mhz,
            sw_hz,
            left_ppm: left_hz / ref_mhz,
        }
    }

    /// Spectral width (ppm).
    #[must_use]
    pub fn sw_ppm(&self) -> f64 {
        self.sw_hz / self.ref_mhz
    }

    /// Chemical shift of the carrier (ppm).
    #[must_use]
    pub fn carrier_ppm(&self) -> f64 {
        self.left_ppm - 0.5 * self.sw_ppm()
    }

    /// Descending ppm axis for an `n`-point transform.
    #[must_use]
    pub fn ppm_axis(&self, n: usize) -> Vec<f64> {
        let sw_ppm = self.sw_ppm();
        (0..n).map(|k| self.left_ppm - sw_ppm * k as f64 / n as f64).collect()
    }
}

/// A Varian / Agilent 2D time-domain dataset.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Varian2D {
    /// Source directory; empty when parsed from memory.
    pub dir: PathBuf,
    /// `fid` file header.
    pub header: VarianFileHeader,
    /// First header of every block. `ctcount` (completed transients) is **not** divided out of
    /// `data`.
    pub block_headers: Vec<VarianBlockHeader>,
    /// Parsed `procpar`.
    pub params: VarianParams,
    /// Stored traces (`ni * n_phase`).
    pub rows_f1: usize,
    /// Complex points per trace (`np / 2`).
    pub cols_f2: usize,
    /// Row-major traces, scaled by each block's `2^scale`, in stored order and sign.
    pub data: Vec<Complex64>,
    /// `ni`: number of `t1` increments.
    pub ni: usize,
    /// `phase` array (`[1]` when absent).
    pub phase: Vec<i64>,
    /// `f1coef` recombination coefficients, when present; empty if they are not numeric.
    pub f1coef: Option<Vec<f64>>,
    /// Indirect quadrature scheme.
    pub quadrature: VarianQuadrature,
    /// Direct dimension.
    pub f2: Varian2DAxis,
    /// Indirect dimension.
    pub f1: Varian2DAxis,
    /// Leading traces whose block is flagged as holding data; fewer than `rows_f1` for a run that
    /// was stopped early.
    pub acquired_rows: usize,
    /// Lower-case hex SHA-256 of `fid`.
    pub sha256: String,
    /// Lower-case hex SHA-256 of `procpar`.
    pub procpar_sha256: String,
}

/// Hypercomplex time-domain data in Bruker orientation: row pairs `(cosine, sine)` per increment.
///
/// To process: transform each row over `t2`, phase it, form `Re(cosine) + i*Re(sine)`, and
/// transform that over `t1`. Both transforms use the Bruker order (inverse DFT, then `fftshift`),
/// which puts the left edge of [`Varian2DAxis::ppm_axis`] at index 0.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct VarianStates2D {
    /// Number of rows (twice the number of increments).
    pub rows_f1: usize,
    /// Complex points per row.
    pub cols_f2: usize,
    /// Row-major data.
    pub data: Vec<Complex64>,
    /// Direct dimension.
    pub f2: Varian2DAxis,
    /// Indirect dimension.
    pub f1: Varian2DAxis,
}

impl Varian2D {
    /// Read a 2D `.fid` directory containing `procpar` and `fid`.
    ///
    /// # Errors
    /// Returns [`SpectraIoError`] on I/O errors, files over [`MAX_VARIAN_2D_BYTES`] or
    /// [`MAX_PROCPAR_BYTES`], and everything [`Self::parse_bytes`] rejects.
    pub fn read(dir: impl AsRef<Path>) -> Result<Self, SpectraIoError> {
        let dir = dir.as_ref();
        let locate =
            |name: &str| find_file_case_insensitive(dir, name).unwrap_or_else(|| dir.join(name));
        let procpar = read_file_bounded(&locate("procpar"), MAX_PROCPAR_BYTES)?;
        let fid = read_file_bounded(&locate("fid"), MAX_VARIAN_2D_BYTES)?;
        let mut out = Self::parse_bytes(&procpar, &fid)?;
        out.dir = dir.to_path_buf();
        Ok(out)
    }

    /// Parse the contents of `procpar` and `fid`.
    ///
    /// # Errors
    /// Returns [`SpectraIoError`] when the data is oversized, truncated, frequency-domain, 1D, 3D,
    /// non-uniformly sampled, or arrayed over anything but `phase`, when `fid` and `procpar`
    /// disagree about its shape, or when a required parameter is missing.
    pub fn parse_bytes(procpar: &[u8], fid: &[u8]) -> Result<Self, SpectraIoError> {
        if procpar.len() > MAX_PROCPAR_BYTES {
            return Err(SpectraIoError::TooLarge {
                path: PathBuf::from("<procpar>"),
                actual_bytes: procpar.len() as u64,
                max_bytes: MAX_PROCPAR_BYTES,
            });
        }
        if fid.len() > MAX_VARIAN_2D_BYTES {
            return Err(SpectraIoError::TooLarge {
                path: PathBuf::from("<varian fid>"),
                actual_bytes: fid.len() as u64,
                max_bytes: MAX_VARIAN_2D_BYTES,
            });
        }
        let text: String = procpar.iter().map(|&b| char::from(b)).collect();
        let params = parse_procpar(&text)?;
        let (ni, phase) = indirect_layout(&params)?;
        // Unreadable coefficients become an empty list, not `None`: `None` means States.
        let f1coef = first(&params, "f1coef")
            .map(|s| s.split_whitespace().map(finite).collect::<Option<_>>().unwrap_or_default());
        let f2 = Varian2DAxis::new(
            &params.tn,
            params.sfrq,
            params.sw,
            params.rfl,
            params.rfp,
            params.reffrq,
        );
        let f1 = indirect_axis(&params)?;
        validate_axis(&f2, "F2")?;
        validate_axis(&f1, "F1")?;

        let layout = FidLayout::from_header(VarianFileHeader::from_bytes(fid)?)?;
        let expected_rows = ni.saturating_mul(phase.len());
        if layout.rows != expected_rows {
            return Err(varian_err(
                "varian fid",
                format!(
                    "{} traces do not match ni ({ni}) x {} phase values",
                    layout.rows,
                    phase.len()
                ),
            ));
        }
        if params.np.is_some_and(|np| np != layout.cols * 2) {
            return Err(varian_err(
                "varian fid",
                format!("np ({}) differs from procpar np ({:?})", layout.cols * 2, params.np),
            ));
        }
        let (block_headers, data) = layout.decode(fid)?;
        let acquired_rows =
            block_headers.iter().take_while(|b| b.status & S_DATA != 0).count() * layout.traces;

        Ok(Self {
            dir: PathBuf::new(),
            header: layout.header,
            block_headers,
            rows_f1: layout.rows,
            cols_f2: layout.cols,
            data,
            ni,
            quadrature: classify_quadrature(&phase, f1coef.as_deref()),
            phase,
            f1coef,
            f2,
            f1,
            acquired_rows,
            sha256: sha256_hex(fid),
            procpar_sha256: sha256_hex(procpar),
            params,
        })
    }

    /// Stored trace `row`, or `None` when out of range.
    #[must_use]
    pub fn row(&self, row: usize) -> Option<&[Complex64]> {
        self.data.chunks_exact(self.cols_f2).nth(row)
    }

    /// `true` when the run was stopped before every trace was acquired.
    #[must_use]
    pub fn is_partial(&self) -> bool {
        self.acquired_rows < self.rows_f1
    }

    /// Copy of [`Self::data`] conjugated into Bruker orientation, without recombining traces.
    ///
    /// **Warning:** Only valid for real-`t1` acquisition modes such as [`VarianQuadrature::Tppi`].
    /// On complex-`t1` single-phase/QF data (`gCOSY`/`gHMBC`, [`VarianQuadrature::SinglePhase`]),
    /// conjugating every sample also negates the `t1` modulation (`exp(+i * w1 * t1)`), reversing
    /// the `F1` chemical shift axis about its carrier; pass unconjugated [`Self::data`] and
    /// reverse only `F2` instead.
    #[must_use]
    pub fn bruker_sign_data(&self) -> Vec<Complex64> {
        let mut out = self.data.clone();
        apply_varian_quadrature_sign(&mut out, true);
        out
    }

    /// Recombine the phase array into Bruker-oriented hypercomplex `(cosine, sine)` row pairs.
    ///
    /// Applies `f1coef`, which covers States and echo-antiecho alike, or the States coefficients
    /// when it is absent.
    ///
    /// # Errors
    /// Returns [`SpectraIoError`] when the quadrature is neither [`VarianQuadrature::States`] nor
    /// [`VarianQuadrature::EchoAntiecho`].
    pub fn to_states(&self) -> Result<VarianStates2D, SpectraIoError> {
        if !matches!(self.quadrature, VarianQuadrature::States | VarianQuadrature::EchoAntiecho) {
            return Err(varian_err(
                "procpar",
                format!(
                    "phase array {:?} with f1coef {:?} is not hypercomplex",
                    self.phase, self.f1coef
                ),
            ));
        }
        let n_phase = self.phase.len();
        let default;
        let coef = match &self.f1coef {
            Some(c) => c.as_slice(),
            None => {
                default = default_states_coefficients(&self.phase);
                default.as_slice()
            }
        };
        // Coefficients come in (real, imaginary) pairs per trace, first for the real part of the
        // interferogram and then for its imaginary part. Because
        // `a*Re(z) + b*Im(z) = Re((a + i*b) * conj(z))`, one complex weight per conjugated trace
        // does the same before the transform over t2, independent of the phase correction.
        let weights: Vec<Complex64> =
            coef.as_chunks().0.iter().map(|&[re, im]| Complex64::new(re, im)).collect();

        let cols = self.cols_f2;
        let mut data = Vec::with_capacity(self.ni * 2 * cols);
        for group in self.data.chunks_exact(n_phase * cols) {
            for part in weights.chunks_exact(n_phase) {
                data.extend((0..cols).map(|k| {
                    part.iter()
                        .enumerate()
                        .map(|(p, w)| w * group[p * cols + k].conj())
                        .sum::<Complex64>()
                }));
            }
        }
        if data.iter().any(|z| !(z.re.is_finite() && z.im.is_finite())) {
            return Err(varian_err(
                "procpar",
                "f1coef recombination produced non-finite samples",
            ));
        }
        Ok(VarianStates2D {
            rows_f1: self.ni * 2,
            cols_f2: cols,
            data,
            f2: self.f2.clone(),
            f1: self.f1.clone(),
        })
    }

    /// Direct dimension as Bruker acquisition parameters (`DIGMOD = 0`, no group delay), for use
    /// with rows from [`Self::to_states`] or [`Self::bruker_sign_data`].
    #[must_use]
    pub fn to_acquisition_params(&self) -> AcquisitionParams {
        let bf1 = self.f2.ref_mhz;
        let o1p = self.f2.carrier_ppm();
        let o1 = o1p * bf1;
        AcquisitionParams {
            td: self.cols_f2 * 2,
            dtypa: SampleType::F64,
            bytorda: ByteOrder::Little,
            nc: 0,
            sw_ppm: self.f2.sw_ppm(),
            sw_hz: self.f2.sw_hz,
            sfo1: bf1 + o1 * 1e-6,
            bf1,
            o1,
            o1p,
            dspfvs: 0,
            decim: 0,
            grpdly: Some(0.0),
            digmod: 0,
            aq_mod: 3,
            nuc1: self.f2.nucleus.clone(),
            solvent: self.params.solvent.clone().unwrap_or_default(),
            pulprog: self.params.seqfil.clone(),
            te_kelvin: self.params.temp_celsius.map(|c| c + 273.15),
        }
    }
}

/// Convert between Varian and Bruker frequency sign in place.
///
/// Varian FIDs have high ppm at negative frequency; with `conjugate_imag` set, the imaginary parts
/// are negated so it is at positive frequency, as Bruker-order transforms expect. With it unset,
/// the data is left alone.
pub fn apply_varian_quadrature_sign(fid: &mut [Complex64], conjugate_imag: bool) {
    if conjugate_imag {
        for z in fid {
            z.im = -z.im;
        }
    }
}

fn validate_axis(axis: &Varian2DAxis, label: &str) -> Result<(), SpectraIoError> {
    let sw_ppm = axis.sw_ppm();
    let carrier_ppm = axis.carrier_ppm();
    if !(axis.left_ppm.is_finite()
        && sw_ppm.is_finite()
        && sw_ppm > 0.0
        && carrier_ppm.is_finite())
    {
        return Err(varian_err("procpar", format!("non-finite {label} referencing")));
    }
    Ok(())
}

fn finite(s: &str) -> Option<f64> {
    s.trim().parse::<f64>().ok().filter(|v| v.is_finite())
}

/// First value of a `procpar` parameter, trimmed; `None` when absent or empty.
fn first<'a>(params: &'a VarianParams, key: &str) -> Option<&'a str> {
    params.raw.get(key)?.first().map(|s| s.trim()).filter(|s| !s.is_empty())
}

fn first_f64(params: &VarianParams, key: &str) -> Option<f64> {
    first(params, key).and_then(finite)
}

/// `ni` and the `phase` array, after ruling out layouts that are not a uniform 2D matrix.
fn indirect_layout(params: &VarianParams) -> Result<(usize, Vec<i64>), SpectraIoError> {
    let increments = |key: &str| first(params, key).and_then(|s| s.parse::<usize>().ok());
    let ni = increments("ni").ok_or_else(|| SpectraIoError::missing("procpar", "ni"))?;
    if !(2..=MAX_DIM_POINTS).contains(&ni) {
        return Err(varian_err("procpar", format!("ni ({ni}) is outside 2..={MAX_DIM_POINTS}")));
    }
    for key in ["ni2", "ni3"] {
        if increments(key).is_some_and(|n| n > 1) {
            return Err(varian_err("procpar", format!("{key} > 1: more than two dimensions")));
        }
    }
    let sparse = first(params, "SPARSE").is_some_and(|s| matches!(s, "y" | "w"))
        || first(params, "sampling") == Some("sparse");
    if sparse {
        return Err(varian_err("procpar", "non-uniform sampling is not supported"));
    }
    if let Some(array) = first(params, "array")
        && let Some(other) = array
            .split([',', '(', ')'])
            .map(str::trim)
            .find(|name| !name.is_empty() && *name != "phase")
    {
        return Err(varian_err("procpar", format!("array over `{other}` is not a plain 2D matrix")));
    }
    let phase = match params.raw.get("phase") {
        None => vec![1],
        Some(values) => values
            .iter()
            .map(|v| v.trim().parse::<i64>().ok())
            .collect::<Option<Vec<i64>>>()
            .filter(|p| !p.is_empty())
            .ok_or_else(|| SpectraIoError::missing("procpar", "phase"))?,
    };
    Ok((ni, phase))
}

/// Resolve the indirect axis: which channel evolves during `t1`, and its referencing.
fn indirect_axis(params: &VarianParams) -> Result<Varian2DAxis, SpectraIoError> {
    let sw1 = first_f64(params, "sw1")
        .filter(|&v| v > 0.0)
        .ok_or_else(|| SpectraIoError::missing("procpar", "sw1"))?;

    // `dn` is set even for homonuclear experiments, so look for an explicit statement first.
    let from_refsource = match first(params, "refsource1") {
        Some("sfrq") => Some(0),
        Some("dfrq") => Some(1),
        Some("dfrq2") => Some(2),
        Some("dfrq3") => Some(3),
        _ => None,
    };
    let from_axis = || match first(params, "axis")?.as_bytes().get(1)? {
        b'p' => Some(0),
        b'd' | b'1' => Some(1),
        b'2' => Some(2),
        b'3' => Some(3),
        _ => None,
    };
    let channel = from_refsource.or_else(from_axis).unwrap_or_else(|| {
        let homonuclear = first(params, "dn").is_none_or(|dn| dn == params.tn)
            || (sw1 - params.sw).abs() <= 1e-6 * params.sw;
        usize::from(!homonuclear)
    });

    let (nucleus, freq) = if channel == 0 {
        (params.tn.as_str(), params.sfrq)
    } else {
        let (dn, dfrq) = [("dn", "dfrq"), ("dn2", "dfrq2"), ("dn3", "dfrq3")][channel - 1];
        let freq = first_f64(params, dfrq)
            .filter(|&v| v > 0.0)
            .ok_or_else(|| SpectraIoError::missing("procpar", dfrq))?;
        (first(params, dn).unwrap_or(""), freq)
    };
    // `reffrq1` can be left over from another experiment; believe it only near this channel.
    let reffrq1 =
        first_f64(params, "reffrq1").filter(|&v| v > 0.0 && (v / freq - 1.0).abs() < 0.01);
    Ok(Varian2DAxis::new(
        nucleus,
        freq,
        sw1,
        first_f64(params, "rfl1").unwrap_or(0.0),
        first_f64(params, "rfp1").unwrap_or(0.0),
        reffrq1,
    ))
}

/// `true` when `f1coef` has the real and imaginary halves needed for `n_phase` traces.
fn coefficients_fit(coef: &[f64], n_phase: usize) -> bool {
    n_phase.checked_mul(4) == Some(coef.len())
}

fn classify_quadrature(phase: &[i64], f1coef: Option<&[f64]>) -> VarianQuadrature {
    match phase {
        [3] => VarianQuadrature::Tppi,
        [_] => VarianQuadrature::SinglePhase,
        _ => match f1coef {
            Some(coef) if coefficients_fit(coef, phase.len()) => {
                // Hypercomplex data takes each part of the interferogram from a single trace.
                let mixes = coef.chunks_exact(phase.len() * 2).any(|part| {
                    part.as_chunks().0.iter().filter(|&&c| c != [0.0, 0.0]).count() > 1
                });
                if mixes { VarianQuadrature::EchoAntiecho } else { VarianQuadrature::States }
            }
            Some(_) => VarianQuadrature::Other,
            None if matches!(phase, [1, 2] | [2, 1]) => VarianQuadrature::States,
            None => VarianQuadrature::Other,
        },
    }
}

/// The vendor's hypercomplex coefficients, `1 0 0 0 0 0 -1 0`, ordered to match `phase`.
fn default_states_coefficients(phase: &[i64]) -> [f64; 8] {
    if phase == [2, 1] {
        [0.0, 0.0, 1.0, 0.0, -1.0, 0.0, 0.0, 0.0]
    } else {
        [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0]
    }
}

/// Validated shape of a `fid` file.
struct FidLayout {
    header: VarianFileHeader,
    blocks: usize,
    traces: usize,
    rows: usize,
    cols: usize,
    sample: Sample,
    block_header_bytes: usize,
    trace_bytes: usize,
    block_bytes: usize,
}

#[derive(Clone, Copy)]
enum Sample {
    I16,
    I32,
    F32,
}

impl Sample {
    fn width(self) -> usize {
        match self {
            Self::I16 => 2,
            Self::I32 | Self::F32 => 4,
        }
    }

    fn decode(self, b: &[u8]) -> f64 {
        match self {
            Self::I16 => f64::from(i16::from_be_bytes([b[0], b[1]])),
            Self::I32 => f64::from(i32::from_be_bytes([b[0], b[1], b[2], b[3]])),
            Self::F32 => f64::from(f32::from_be_bytes([b[0], b[1], b[2], b[3]])),
        }
    }
}

impl FidLayout {
    fn from_header(header: VarianFileHeader) -> Result<Self, SpectraIoError> {
        let bad = |reason: String| varian_err("varian fid", reason);
        if header.status & S_DATA == 0 {
            return Err(bad("S_DATA flag not set in file header".to_string()));
        }
        if header.status & S_SPEC != 0 {
            return Err(bad("holds a spectrum (S_SPEC), not a FID".to_string()));
        }
        let size = |v: i32, name: &str| {
            usize::try_from(v)
                .ok()
                .filter(|&v| v > 0)
                .ok_or_else(|| bad(format!("{name} ({v}) is not positive")))
        };
        let blocks = size(header.nblocks, "nblocks")?;
        let traces = size(header.ntraces, "ntraces")?;
        let np = size(header.np, "np")?;
        if np % 2 != 0 {
            return Err(SpectraIoError::OddSampleCount(np));
        }
        let cols = np / 2;
        let rows = blocks
            .checked_mul(traces)
            .filter(|&r| r <= MAX_DIM_POINTS)
            .ok_or_else(|| bad(format!("{blocks} x {traces} traces exceed {MAX_DIM_POINTS}")))?;
        if cols > MAX_DIM_POINTS {
            return Err(bad(format!("{cols} complex points exceed {MAX_DIM_POINTS}")));
        }

        let sample = if header.status & S_FLOAT != 0 {
            Sample::F32
        } else if header.status & S_32 != 0 {
            Sample::I32
        } else {
            Sample::I16
        };
        // Dimensions are capped above, so none of these products can overflow.
        let trace_bytes = np * sample.width();
        let block_headers = usize::try_from(header.nbheaders & 0x0F).unwrap_or(0).max(1);
        let block_header_bytes = block_headers * VARIAN_BLOCK_HEADER_BYTES;
        let block_bytes = block_header_bytes + traces * trace_bytes;
        for (name, stored, expected) in [
            ("ebytes", header.ebytes, sample.width()),
            ("tbytes", header.tbytes, trace_bytes),
            ("bbytes", header.bbytes, block_bytes),
        ] {
            if usize::try_from(stored).ok() != Some(expected) {
                return Err(bad(format!("{name} is {stored}, expected {expected}")));
            }
        }
        Ok(Self {
            header,
            blocks,
            traces,
            rows,
            cols,
            sample,
            block_header_bytes,
            trace_bytes,
            block_bytes,
        })
    }

    /// Decode every block, applying its `2^scale`.
    fn decode(
        &self,
        fid: &[u8],
    ) -> Result<(Vec<VarianBlockHeader>, Vec<Complex64>), SpectraIoError> {
        let need = self
            .blocks
            .checked_mul(self.block_bytes)
            .and_then(|n| n.checked_add(VARIAN_FILE_HEADER_BYTES))
            .unwrap_or(usize::MAX);
        let body = fid.get(VARIAN_FILE_HEADER_BYTES..need).ok_or_else(|| {
            SpectraIoError::Truncated {
                what: "varian 2D fid".to_string(),
                bytes: fid.len(),
                width: need,
            }
        })?;

        let width = self.sample.width();
        let mut headers = Vec::with_capacity(self.blocks);
        let mut data = Vec::with_capacity(self.rows * self.cols);
        for block in body.chunks_exact(self.block_bytes) {
            let head = VarianBlockHeader::from_bytes(block)?;
            let scale = match self.sample {
                Sample::I16 | Sample::I32 => {
                    if head.scale.unsigned_abs() > MAX_BLOCK_SCALE {
                        return Err(varian_err(
                            "varian fid",
                            format!("block {} has scale exponent {}", headers.len() + 1, head.scale),
                        ));
                    }
                    2f64.powi(i32::from(head.scale))
                }
                Sample::F32 => 1.0,
            };
            headers.push(head);
            let traces = &block[self.block_header_bytes..];
            debug_assert_eq!(traces.len(), self.traces * self.trace_bytes);
            data.extend(traces.chunks_exact(2 * width).map(|pair| {
                Complex64::new(
                    self.sample.decode(&pair[..width]) * scale,
                    self.sample.decode(&pair[width..]) * scale,
                )
            }));
        }
        if data.iter().any(|z| !(z.re.is_finite() && z.im.is_finite())) {
            return Err(varian_err("varian fid", "non-finite f32 sample"));
        }
        Ok((headers, data))
    }
}

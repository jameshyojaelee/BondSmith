//! Bruker 2D experiment reader (`ser`, `acqus`, `acqu2s`, `pdata/<n>/{procs,proc2s,2rr,2ri,2ir,2ii}`).
//!
//! `F2` is the direct (acquired) dimension and always the column axis; `F1` is the indirect
//! dimension and always the row axis. Three on-disk quirks decide whether a matrix is read
//! correctly or silently scrambled:
//!
//! * every `ser` row starts on a 1024-byte boundary, whatever `TD` says ([`Ser2D`]);
//! * `2rr`/`2ri`/`2ir`/`2ii` are stored as `XDIM_F1 x XDIM_F2` tiles, not as rows ([`Processed2DMatrix`]);
//! * intensities are only comparable after multiplying by `2^NC_proc`.
//!
//! As in [`crate::bruker`], raw time-domain samples are returned **unscaled** (see
//! [`Bruker2D::ser_scale`]) and processed intensities are returned **scaled**.

use std::fs;
use std::io::{BufReader, Read, Take};
use std::path::{Path, PathBuf};

use num_complex::Complex64;
use serde::Serialize;

use crate::bruker::{
    AcquisitionParams, ByteOrder, MAX_BRUKER_PARAM_BYTES, ProcessingParams, SampleType,
    find_dir_case_insensitive, find_entry_for_open_case_insensitive, find_file_case_insensitive,
    path_is_dir, read_file_bounded, reject_dir_symlink,
};
use crate::error::SpectraIoError;
use crate::jcamp::{ParamSet, ParamValue};

/// Maximum Bruker 2D binary file size (`ser`, `2rr`, `2ri`, `2ir`, `2ii`) accepted (`256 MiB`).
pub const MAX_BRUKER_2D_BYTES: usize = 256 * 1024 * 1024;

/// Alias for [`MAX_BRUKER_2D_BYTES`] (`256 MiB`).
pub const MAX_2D_BYTES: usize = MAX_BRUKER_2D_BYTES;

/// Maximum number of stored points along either dimension (`TD`, `SI`) of a 2D matrix.
pub const MAX_DIM_POINTS: usize = 16_384;

/// Alias for [`MAX_DIM_POINTS`] (`16_384`).
pub const MAX_2D_DIM: usize = MAX_DIM_POINTS;

/// `ser` rows start on multiples of this many bytes.
const SER_ROW_ALIGN_BYTES: usize = 1024;

/// Largest `|NC_proc|` accepted; the same bound the 1D reader clamps to.
const MAX_NC_EXPONENT: i64 = 64;

/// Indirect-dimension quadrature scheme (`FnMODE` in `acqu2s`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize)]
pub enum FnMode2D {
    /// `0` (or an unknown code): not declared.
    Undefined,
    /// `1`: single detection, usually displayed in magnitude mode.
    QF,
    /// `2`: sequential quadrature detection.
    QSEQ,
    /// `3`: time-proportional phase incrementation.
    TPPI,
    /// `4`: States (cosine/sine row pairs).
    States,
    /// `5`: States-TPPI (row pairs, every other pair negated).
    StatesTppi,
    /// `6`: gradient-selected echo/antiecho row pairs.
    EchoAntiecho,
}

impl FnMode2D {
    /// Map an `FnMODE` code. Unknown codes become [`Self::Undefined`].
    #[must_use]
    pub fn from_code(code: i64) -> Self {
        match code {
            1 => Self::QF,
            2 => Self::QSEQ,
            3 => Self::TPPI,
            4 => Self::States,
            5 => Self::StatesTppi,
            6 => Self::EchoAntiecho,
            _ => Self::Undefined,
        }
    }

    /// Map a legacy `MC2` code from `proc2s`, whose numbering is one below `FnMODE`.
    #[must_use]
    pub fn from_mc2_code(code: i64) -> Self {
        code.checked_add(1).map_or(Self::Undefined, Self::from_code)
    }

    /// `true` when two consecutive `ser` rows form one complex `t1` increment.
    #[must_use]
    pub fn uses_row_pairs(self) -> bool {
        matches!(self, Self::States | Self::StatesTppi | Self::EchoAntiecho)
    }
}

/// High-level 2D NMR experiment family inferred from pulse program and nuclei.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize)]
pub enum Experiment2DType {
    /// Homonuclear scalar-coupled correlation (`COSY`, `DQF-COSY`, `COSY-45`, `COSY-LR`).
    COSY,
    /// Heteronuclear single-quantum coherence (`HSQC`) or `HMQC` without multiplicity editing.
    HSQC,
    /// Multiplicity-edited `HSQC`/`HMQC` (`CH`/`CH3` positive, `CH2` negative).
    MultiplicityEditedHSQC,
    /// Heteronuclear multiple-bond correlation (`HMBC`, `CIGAR`).
    HMBC,
    /// Through-space nuclear Overhauser effect spectroscopy (`NOESY`).
    NOESY,
    /// Rotating-frame Overhauser effect spectroscopy (`ROESY`).
    ROESY,
    /// Total correlation spectroscopy (`TOCSY`, `HOHAHA`, `DIPSI`, `MLEV`).
    TOCSY,
    /// Diffusion-ordered spectroscopy (`DOSY`, `LED`, `STE`, `BPP`).
    DOSY,
    /// Other pseudo-2D array (relaxation `T1`/`T2`, kinetics, arrayed 1D).
    Pseudo2D,
    /// Unclassified 2D experiment.
    Unknown2D,
}

impl Experiment2DType {
    /// Classify a 2D experiment from its pulse program name alone.
    #[must_use]
    pub fn from_pulprog(pulprog: &str) -> Self {
        classify_experiment_2d(pulprog, "", "")
    }

    /// `true` when negative cross-peaks represent inverted multiplicity (`CH2`).
    #[must_use]
    pub fn is_multiplicity_edited(self) -> bool {
        matches!(self, Self::MultiplicityEditedHSQC)
    }

    /// `true` for homonuclear `H-H` correlation experiments (`COSY`, `NOESY`, `ROESY`, `TOCSY`).
    #[must_use]
    pub fn is_homonuclear(self) -> bool {
        matches!(self, Self::COSY | Self::NOESY | Self::ROESY | Self::TOCSY)
    }

    /// `true` for heteronuclear correlation experiments (`HSQC`, edited `HSQC`, `HMBC`).
    #[must_use]
    pub fn is_heteronuclear(self) -> bool {
        matches!(self, Self::HSQC | Self::MultiplicityEditedHSQC | Self::HMBC)
    }
}

/// Classify a Bruker 2D experiment from its `PULPROG` (or `EXP`) name and `F2`/`F1` nuclei.
#[must_use]
pub fn classify_experiment_2d(pulprog: &str, _f2_nuc: &str, f1_nuc: &str) -> Experiment2DType {
    let name = pulprog.trim().to_ascii_lowercase();
    if name.is_empty() {
        return Experiment2DType::Unknown2D;
    }

    // 1. Diffusion-ordered spectroscopy (DOSY / LED / STE / BPP).
    if ["dosy", "ledbp", "ledgp", "stebp", "stegp", "dstebp", "dstegp", "pgste", "pgse", "oneshot"]
        .iter()
        .any(|pat| name.contains(pat))
    {
        return Experiment2DType::DOSY;
    }

    // 2. HSQC / HMQC (check multiplicity-edited variants first).
    if name.contains("hsqc") || name.contains("hmqc") {
        if is_multiplicity_edited(&name) {
            return Experiment2DType::MultiplicityEditedHSQC;
        }
        return Experiment2DType::HSQC;
    }

    // 3. HMBC / CIGAR.
    if name.contains("hmbc") || name.contains("cigar") {
        return Experiment2DType::HMBC;
    }

    // 4. COSY.
    if name.contains("cosy") {
        return Experiment2DType::COSY;
    }

    // 5. ROESY / NOESY.
    if name.contains("roesy") {
        return Experiment2DType::ROESY;
    }
    if name.contains("noesy") {
        return Experiment2DType::NOESY;
    }

    // 6. TOCSY / HOHAHA / DIPSI / MLEV.
    if ["tocsy", "hohaha", "dipsi", "mlev"]
        .iter()
        .any(|pat| name.contains(pat))
    {
        return Experiment2DType::TOCSY;
    }

    // 7. Pseudo-2D relaxation / kinetics / arrayed 1D.
    if [
        "t1ir",
        "t2cpmg",
        "cpmg",
        "invrec",
        "satrec",
        "t1rho",
        "pseudo2d",
        "zg2d",
        "kinetics",
        "relax",
    ]
    .iter()
    .any(|pat| name.contains(pat))
    {
        return Experiment2DType::Pseudo2D;
    }
    if name.starts_with("zg") && f1_nuc.trim().eq_ignore_ascii_case("off") {
        return Experiment2DType::Pseudo2D;
    }

    Experiment2DType::Unknown2D
}

/// The pulse program stored with the data, when it is there and readable.
fn read_pulse_program(dir: &Path) -> Option<String> {
    let path = find_entry_for_open_case_insensitive(dir, "pulseprogram")?;
    let bytes = read_file_bounded(&path, MAX_BRUKER_PARAM_BYTES).ok()?;
    Some(bytes.iter().map(|&b| char::from(b)).collect())
}

/// The comment at the top of a pulse program, in lower case. It ends at the first line that
/// includes another file.
fn pulse_program_heading(text: &str) -> String {
    text.lines()
        .map(str::trim)
        .skip_while(|l| !l.starts_with(';'))
        .take_while(|l| !l.starts_with('#'))
        .filter_map(|l| l.strip_prefix(';'))
        .collect::<Vec<_>>()
        .join("\n")
        .to_ascii_lowercase()
}

/// Find the F1 acquisition scheme in the text of a pulse program.
///
/// Its `mc` command is expanded with a comment such as `dimension 2 aq-mode (F2) undefined (F1) QF`.
/// Programs without that command name the scheme in their heading: `phase sensitive using
/// States-TPPI`.
#[must_use]
pub fn fn_mode_from_pulse_program(text: &str) -> FnMode2D {
    let named = |s: &str| {
        let s: String = s
            .to_ascii_lowercase()
            .chars()
            .filter(char::is_ascii_alphanumeric)
            .collect();
        // The longer names come first, as they contain the shorter ones.
        [
            ("echoantiecho", FnMode2D::EchoAntiecho),
            ("statestppi", FnMode2D::StatesTppi),
            ("tppi", FnMode2D::TPPI),
            ("states", FnMode2D::States),
            ("qseq", FnMode2D::QSEQ),
            ("qf", FnMode2D::QF),
        ]
        .into_iter()
        .find(|(name, _)| s.starts_with(name))
        .map(|(_, mode)| mode)
    };
    let expanded = text
        .lines()
        .filter(|l| l.contains("aq-mode"))
        .find_map(|l| named(l.split_once("(F1)")?.1));
    expanded
        .or_else(|| {
            let heading = pulse_program_heading(text);
            heading
                .lines()
                .filter_map(|l| l.split_once("phase sensitive using")?.1.into())
                .find_map(named)
        })
        .unwrap_or(FnMode2D::Undefined)
}

/// Classify an experiment from what its pulse program says about itself, for programs whose name
/// says nothing (`inv4gplplrndqf` is an HMBC).
#[must_use]
pub fn classify_from_pulse_program(text: &str) -> Experiment2DType {
    let heading = pulse_program_heading(text);
    [
        ("hmbc", Experiment2DType::HMBC),
        ("hsqc", Experiment2DType::HSQC),
        ("hmqc", Experiment2DType::HSQC),
        ("correlation via double inept", Experiment2DType::HSQC),
        ("roesy", Experiment2DType::ROESY),
        ("noesy", Experiment2DType::NOESY),
        ("tocsy", Experiment2DType::TOCSY),
        ("hartman", Experiment2DType::TOCSY),
        ("cosy", Experiment2DType::COSY),
    ]
    .into_iter()
    .find(|(words, _)| heading.contains(words))
    .map_or(Experiment2DType::Unknown2D, |(_, kind)| kind)
}

/// Put a sampling schedule in ascending order, and the rows measured for each entry with it.
/// Entries an aborted acquisition never reached are dropped.
fn sort_by_t1(schedule: Vec<usize>, mut ser: Ser2D, rows_per_inc: usize) -> (Vec<usize>, Ser2D) {
    let measured = schedule.len().min(ser.rows_f1 / rows_per_inc);
    let mut order: Vec<usize> = (0..measured).collect();
    order.sort_unstable_by_key(|&i| schedule[i]);
    let block = rows_per_inc * ser.cols_f2;
    if block == 0 || measured == 0 {
        return (schedule, ser);
    }
    if order.iter().enumerate().any(|(to, &from)| to != from) {
        let data: Vec<Complex64> = order
            .iter()
            .flat_map(|&i| ser.data[i * block..(i + 1) * block].iter().copied())
            .collect();
        ser.data[..data.len()].copy_from_slice(&data);
    }
    ser.rows_f1 = measured * rows_per_inc;
    ser.data.truncate(measured * block);
    (order.into_iter().map(|i| schedule[i]).collect(), ser)
}

/// Typed `F1` acquisition parameters from `acqu2s`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct IndirectAcquisitionParams {
    /// `TD`: declared number of `ser` rows (both members of each quadrature pair counted).
    pub td: usize,
    /// `SW` (ppm); derived from `SW_h` when absent.
    pub sw_ppm: f64,
    /// `SW_h` (Hz); derived as `SW * SFO1` when absent or zero.
    pub sw_hz: f64,
    /// `SFO1` (MHz): transmitter frequency of the indirect nucleus.
    pub sfo1: f64,
    /// `BF1` (MHz): basic frequency of the indirect nucleus.
    pub bf1: f64,
    /// `O1` (Hz): indirect transmitter offset from `BF1`, derived from `(SFO1 - BF1) * 1e6`
    /// whenever both `SFO1` and `BF1` are positive and finite (matching 1D `acqus` carrier
    /// derivation; falls back to raw `O1` only when one of `SFO1`/`BF1` is absent).
    pub o1: f64,
    /// `NUC1` (e.g. `13C`).
    pub nuc1: String,
    /// `FnMODE` exactly as stored; see [`Bruker2D::fn_mode`] for the resolved scheme.
    pub fn_mode: FnMode2D,
    /// `BYTORDA`, informational: `ser` is decoded with the `acqus` value.
    pub bytorda: Option<ByteOrder>,
    /// `DTYPA`, informational: `ser` is decoded with the `acqus` value.
    pub dtypa: Option<SampleType>,
    /// `PULPROG`.
    pub pulprog: String,
    /// `FnTYPE` indirect sampling mode (`0` = traditional uniform, `2` = Non-Uniform Sampling).
    #[serde(default)]
    pub fn_type: Option<i32>,
    /// Validated 0-indexed `t1` sampling schedule from `nuslist`, when present.
    #[serde(default)]
    pub nus_schedule: Option<Vec<usize>>,
    /// `NusAMOUNT` sampling density in percent `(0.0, 100.0]`, when declared.
    #[serde(default)]
    pub nus_amount_pct: Option<f64>,
    /// Initial `t1` dwell increment `IN[0]` in seconds, when declared.
    #[serde(default)]
    pub in0_s: Option<f64>,
    /// `true` when initial `t1(0)` delay `D[0]` corresponds to half-dwell sampling (`(-90°, +180°)` F1 phase).
    #[serde(default)]
    pub initial_delay_half_dwell: bool,
}

impl IndirectAcquisitionParams {
    /// Build typed parameters from a parsed `acqu2s`.
    ///
    /// # Errors
    /// Returns [`SpectraIoError::MissingParameter`] when `TD` is outside
    /// `1..=`[`MAX_DIM_POINTS`], or when a frequency or width is negative, non-finite, or can
    /// be neither read nor derived.
    pub fn from_params(p: &ParamSet) -> Result<Self, SpectraIoError> {
        Self::from_params_inner(p, true)
    }

    fn from_params_inner(
        p: &ParamSet,
        require_positive_nus_amount: bool,
    ) -> Result<Self, SpectraIoError> {
        const FILE: &str = "acqu2s";
        let td = p
            .get_i64("TD")
            .and_then(|v| usize::try_from(v).ok())
            .filter(|v| (1..=MAX_DIM_POINTS).contains(v))
            .ok_or_else(|| SpectraIoError::missing(FILE, "TD"))?;
        let o1 = match p.get("O1") {
            None => None,
            Some(_) => Some(
                p.get_f64("O1")
                    .filter(|v| v.is_finite())
                    .ok_or_else(|| SpectraIoError::missing(FILE, "O1"))?,
            ),
        };
        let offset_mhz = o1.unwrap_or(0.0) * 1e-6;
        let (sfo1_raw, bf1_raw) = (positive(p, FILE, "SFO1")?, positive(p, FILE, "BF1")?);
        let both_freq = sfo1_raw.is_some() && bf1_raw.is_some();
        let (sfo1, bf1) = match (sfo1_raw, bf1_raw) {
            (Some(sfo1), Some(bf1)) => (sfo1, bf1),
            (Some(sfo1), None) => (sfo1, sfo1 - offset_mhz),
            (None, Some(bf1)) => (bf1 + offset_mhz, bf1),
            (None, None) => return Err(SpectraIoError::missing(FILE, "SFO1")),
        };
        if !(sfo1.is_finite() && sfo1 > 0.0 && bf1.is_finite() && bf1 > 0.0) {
            return Err(SpectraIoError::missing(FILE, "O1"));
        }
        let (sw_ppm, sw_hz) = match (positive(p, FILE, "SW")?, positive(p, FILE, "SW_h")?) {
            // TopSpin keeps `SW` up to date in `acqu2s` but often leaves the `SW_h` of the parameter
            // set the experiment was made from, so where the two disagree `SW` is right.
            (Some(ppm), Some(hz)) if (ppm * sfo1 / hz - 1.0).abs() < 2e-3 => (ppm, hz),
            (Some(ppm), _) => (ppm, ppm * sfo1),
            (None, Some(hz)) => (hz / sfo1, hz),
            (None, None) => return Err(SpectraIoError::missing(FILE, "SW")),
        };
        if !(sw_ppm.is_finite() && sw_ppm > 0.0 && sw_hz.is_finite() && sw_hz > 0.0) {
            return Err(SpectraIoError::missing(FILE, "SW"));
        }
        // In Bruker `acqu2s`, raw `O1` is frequently `0` while `SFO1` and `BF1` hold the true
        // indirect transmitter and basic frequencies; always derive `(SFO1 - BF1) * 1e6` whenever
        // both are positive and finite (matching 1D `AcquisitionParams::carrier_ppm`).
        let resolved_o1 = if both_freq {
            (sfo1 - bf1) * 1e6
        } else {
            o1.unwrap_or((sfo1 - bf1) * 1e6)
        };
        if !resolved_o1.is_finite()
            || !(((sfo1 - bf1) * 1e6) / bf1).is_finite()
            || !(resolved_o1 / bf1).is_finite()
            || !(sw_hz / bf1).is_finite()
        {
            return Err(SpectraIoError::missing(FILE, "BF1"));
        }
        let fn_type = parse_fn_type(p, FILE)?;
        let is_nus_fn = fn_type == Some(2);
        let nus_amount_pct =
            parse_nus_amount(p, FILE, require_positive_nus_amount && is_nus_fn)?;
        let in0_s = parse_first_nonneg_seconds(p, FILE, "IN", "IN0")?;
        let d0_s = parse_first_nonneg_seconds(p, FILE, "D", "D0")?;
        let initial_delay_half_dwell = detect_half_dwell_initial_delay(in0_s, d0_s, sw_hz);

        Ok(Self {
            td,
            sw_ppm,
            sw_hz,
            sfo1,
            bf1,
            o1: resolved_o1,
            nuc1: p.get_str("NUC1").unwrap_or("").to_string(),
            fn_mode: FnMode2D::from_code(p.get_i64("FnMODE").unwrap_or(0)),
            bytorda: p.get_i64("BYTORDA").map(ByteOrder::from_code),
            dtypa: p
                .get_i64("DTYPA")
                .and_then(|c| SampleType::from_code(c).ok()),
            pulprog: p.get_str("PULPROG").unwrap_or("").to_string(),
            fn_type,
            nus_schedule: None,
            nus_amount_pct,
            in0_s,
            initial_delay_half_dwell,
        })
    }

    /// Indirect carrier position in ppm relative to `BF1`: `(SFO1 - BF1) * 1e6 / BF1`
    /// (matching [`AcquisitionParams::carrier_ppm`]).
    #[must_use]
    pub fn carrier_ppm(&self) -> f64 {
        ((self.sfo1 - self.bf1) * 1e6) / self.bf1
    }

    /// `true` when Non-Uniform Sampling is active (`FnTYPE == 2` or a `nuslist` schedule is loaded).
    #[must_use]
    pub fn is_nus(&self) -> bool {
        self.fn_type == Some(2) || self.nus_schedule.is_some()
    }
}

/// Raw 2D time-domain matrix from `ser`, with the 1024-byte row padding removed.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Ser2D {
    /// Number of rows (`t1` increments) in `data`.
    pub rows_f1: usize,
    /// Complex points per row (`TD / 2`).
    pub cols_f2: usize,
    /// Rows declared by `TD` in `acqu2s`; larger than `rows_f1` for an aborted acquisition.
    pub declared_rows_f1: usize,
    /// Row-major `rows_f1 * cols_f2` samples, exactly as stored (no `2^NC` scaling).
    pub data: Vec<Complex64>,
}

impl Ser2D {
    /// One FID, or `None` when `row >= rows_f1`.
    #[must_use]
    pub fn row(&self, row: usize) -> Option<&[Complex64]> {
        if row >= self.rows_f1 || self.cols_f2 == 0 {
            return None;
        }
        let start = row.checked_mul(self.cols_f2)?;
        let end = start.checked_add(self.cols_f2)?;
        self.data.get(start..end)
    }

    /// `true` when fewer rows were loaded than `acqu2s` declares.
    #[must_use]
    pub fn is_partial(&self) -> bool {
        self.rows_f1 < self.declared_rows_f1
    }
}

/// A real 2D matrix in plain row-major order with its chemical-shift axes.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Processed2DMatrix {
    /// Number of rows (`F1`, indirect dimension).
    pub rows_f1: usize,
    /// Number of columns (`F2`, direct dimension).
    pub cols_f2: usize,
    /// ppm of each column; decreases with index. Length `cols_f2`.
    pub f2_ppm_axis: Vec<f64>,
    /// ppm of each row; decreases with index. Length `rows_f1`.
    pub f1_ppm_axis: Vec<f64>,
    /// Row-major `rows_f1 * cols_f2` intensities.
    pub data: Vec<f64>,
    /// Direct-dimension nucleus (e.g. `1H`), empty when the file does not name one.
    pub f2_nucleus: String,
    /// Indirect-dimension nucleus (e.g. `13C`), empty when the file does not name one.
    pub f1_nucleus: String,
    /// `true` when the pulse program is a multiplicity-edited HSQC/HMQC, so that negative
    /// cross-peaks (`CH2`) are real signals. Inferred from the `PULPROG` name only.
    pub is_phase_edited: bool,
}

impl Processed2DMatrix {
    /// One `F2` trace, or `None` when `row >= rows_f1`.
    #[must_use]
    pub fn row(&self, row: usize) -> Option<&[f64]> {
        if row >= self.rows_f1 || self.cols_f2 == 0 {
            return None;
        }
        let start = row.checked_mul(self.cols_f2)?;
        let end = start.checked_add(self.cols_f2)?;
        self.data.get(start..end)
    }

    /// Intensity at (`row_f1`, `col_f2`), or `None` when out of range.
    #[must_use]
    pub fn get(&self, row_f1: usize, col_f2: usize) -> Option<f64> {
        self.row(row_f1)?.get(col_f2).copied()
    }
}

/// A Bruker 2D experiment. At least one of `ser` and `processed` is present.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Bruker2D {
    /// Experiment directory.
    pub dir: PathBuf,
    /// Typed `acqus` (`F2`).
    pub acqus: AcquisitionParams,
    /// Raw `acqus` parameters.
    pub acqus_raw: ParamSet,
    /// Typed `acqu2s` (`F1`).
    pub acqu2s: IndirectAcquisitionParams,
    /// Raw `acqu2s` parameters.
    pub acqu2s_raw: ParamSet,
    /// Resolved quadrature scheme: `FnMODE`, or `MC2` from `proc2s` when `FnMODE` is undefined.
    pub fn_mode: FnMode2D,
    /// Classified 2D experiment family (`HSQC`, `MultiplicityEditedHSQC`, `HMBC`, `COSY`, ...).
    pub experiment_type: Experiment2DType,
    /// Raw time-domain matrix, when `ser` is present and non-empty.
    pub ser: Option<Ser2D>,
    /// Processed `2rr` matrix (F1-real, F2-real) scaled by `2^NC_proc`, when present.
    pub processed: Option<Processed2DMatrix>,
    /// Optional `2ri` plane (F1-real, F2-imaginary) in row-major order, scaled by `2^NC_proc`.
    pub processed_2ri: Option<Vec<f64>>,
    /// Optional `2ir` plane (F1-imaginary, F2-real) in row-major order, scaled by `2^NC_proc`.
    pub processed_2ir: Option<Vec<f64>>,
    /// Optional `2ii` plane (F1-imaginary, F2-imaginary) in row-major order, scaled by `2^NC_proc`.
    pub processed_2ii: Option<Vec<f64>>,
    /// Typed `procs` (`F2`), when readable.
    pub procs: Option<ProcessingParams>,
    /// Typed `proc2s` (`F1`), when readable.
    pub proc2s: Option<ProcessingParams>,
    /// Processing number actually read, which may differ from the one requested.
    pub procno: Option<u32>,
    /// Non-fatal problems worth showing to the user (partial acquisition, unreadable `pdata`).
    pub warnings: Vec<String>,
    /// Resolved `FnTYPE` sampling mode (`2` = Non-Uniform Sampling).
    #[serde(default)]
    pub fn_type: Option<i32>,
    /// Validated 0-indexed `t1` sampling schedule from `nuslist`, when present.
    #[serde(default)]
    pub nus_schedule: Option<Vec<usize>>,
    /// `NusAMOUNT` sampling density in percent `(0.0, 100.0]`, when declared.
    #[serde(default)]
    pub nus_amount_pct: Option<f64>,
    /// Initial `t1` dwell increment `IN[0]` in seconds, when declared.
    #[serde(default)]
    pub in0_s: Option<f64>,
    /// `true` when initial `t1(0)` delay `D[0]` corresponds to half-dwell sampling (`(-90°, +180°)` F1 phase).
    #[serde(default)]
    pub initial_delay_half_dwell: bool,
}

impl Bruker2D {
    /// Read a Bruker 2D experiment folder, preferring processing number `1`.
    ///
    /// # Errors
    /// See [`Self::read_with_procno`].
    pub fn read(dir: impl AsRef<Path>) -> Result<Self, SpectraIoError> {
        Self::read_with_procno(dir, 1)
    }

    /// Read a Bruker 2D experiment folder, preferring `pdata/<procno>` and falling back to the
    /// lowest-numbered `pdata/<n>` that holds a `2rr`.
    ///
    /// When `ser` is readable, a broken `pdata` is reported in [`Self::warnings`] instead of
    /// failing the whole read.
    ///
    /// # Errors
    /// I/O errors, missing or out-of-range parameters, unsupported sample types, files above
    /// [`MAX_BRUKER_2D_BYTES`], or a folder with neither usable `ser` nor `2rr`.
    pub fn read_with_procno(dir: impl AsRef<Path>, procno: u32) -> Result<Self, SpectraIoError> {
        let dir = dir.as_ref().to_path_buf();
        reject_dir_symlink(&dir)?;
        let acqus_raw = read_params(&dir, "acqus")?;
        validate_optional_finite(&acqus_raw, "acqus", "GRPDLY")?;
        validate_optional_finite(&acqus_raw, "acqus", "TE")?;
        let acqus = AcquisitionParams::from_params(&acqus_raw)?;
        if !(1..=MAX_DIM_POINTS).contains(&acqus.td) {
            return Err(SpectraIoError::missing("acqus", "TD"));
        }
        if !acqus.carrier_ppm().is_finite() || !acqus.sw_ppm_bf1().is_finite() {
            return Err(SpectraIoError::missing("acqus", "BF1"));
        }
        let acqu2s_raw = read_params(&dir, "acqu2s")?;
        let mut acqu2s = IndirectAcquisitionParams::from_params_inner(&acqu2s_raw, false)?;

        // Merge `$FnTYPE`, `$NusAMOUNT`, `$IN[0]`, and `$D[0]` across `acqu2s` and `acqus`
        // (TopSpin frequently stores `FnTYPE`, `IN`, and `D` in `acqus`).
        let acqus_fn_type = parse_fn_type(&acqus_raw, "acqus")?;
        let merged_fn_type = if acqu2s.fn_type == Some(2) || acqus_fn_type == Some(2) {
            Some(2)
        } else {
            acqu2s
                .fn_type
                .filter(|&v| v != 0)
                .or(acqus_fn_type)
                .or(acqu2s.fn_type)
        };
        let is_nus_fn = merged_fn_type == Some(2);
        let acqu2s_nus_amt = parse_nus_amount(&acqu2s_raw, "acqu2s", false)?;
        let acqus_nus_amt = parse_nus_amount(&acqus_raw, "acqus", false)?;
        let merged_nus_amount_pct = acqu2s_nus_amt.or(acqus_nus_amt);
        if is_nus_fn && merged_nus_amount_pct.is_none() {
            let has_nus_key =
                |p: &ParamSet| p.get("NusAMOUNT").is_some() || p.get("NUSAMOUNT").is_some();
            if has_nus_key(&acqu2s_raw) {
                return Err(SpectraIoError::missing("acqu2s", "NusAMOUNT"));
            }
            if has_nus_key(&acqus_raw) {
                return Err(SpectraIoError::missing("acqus", "NusAMOUNT"));
            }
        }

        let acqus_in0 = parse_first_nonneg_seconds(&acqus_raw, "acqus", "IN", "IN0")?;
        let merged_in0_s = acqu2s.in0_s.or(acqus_in0);
        let acqu2s_d0 = parse_first_nonneg_seconds(&acqu2s_raw, "acqu2s", "D", "D0")?;
        let acqus_d0 = parse_first_nonneg_seconds(&acqus_raw, "acqus", "D", "D0")?;
        let merged_d0_s = acqu2s_d0.or(acqus_d0);
        let merged_half_dwell =
            detect_half_dwell_initial_delay(merged_in0_s, merged_d0_s, acqu2s.sw_hz);

        acqu2s.fn_type = merged_fn_type;
        acqu2s.nus_amount_pct = merged_nus_amount_pct;
        acqu2s.in0_s = merged_in0_s;
        acqu2s.initial_delay_half_dwell = merged_half_dwell;

        let mut warnings = Vec::new();
        let (pdata, pdata_error) = match Pdata2D::load(&dir, procno, &mut warnings) {
            Ok(Some(mut p)) => {
                let matrix_err = p.matrix_error.take();
                (Some(p), matrix_err)
            }
            Ok(None) => (None, None),
            Err(e) => (None, Some(e)),
        };

        let fn_mode = match (acqu2s.fn_mode, &pdata) {
            (FnMode2D::Undefined, Some(p)) => {
                FnMode2D::from_mc2_code(p.proc2s_raw.get_i64("MC2").unwrap_or(-1))
            }
            (stored, _) => stored,
        };
        // Data from XWIN-NMR may record the scheme nowhere but in the pulse program itself.
        let pulse_program = read_pulse_program(&dir);
        let fn_mode = if fn_mode == FnMode2D::Undefined {
            let found = pulse_program
                .as_deref()
                .map_or(FnMode2D::Undefined, fn_mode_from_pulse_program);
            warnings.push(if found == FnMode2D::Undefined {
                "The files do not say how F1 was acquired; it is shown in magnitude mode".to_string()
            } else {
                format!("F1 acquisition mode {found:?} taken from the text of the pulse program")
            });
            found
        } else {
            fn_mode
        };

        let nuslist_path = find_entry_for_open_case_insensitive(&dir, "nuslist");
        let nus_schedule = if is_nus_fn || nuslist_path.is_some() {
            if let Some(ref path) = nuslist_path {
                let bytes = read_file_bounded(path, MAX_BRUKER_PARAM_BYTES)?;
                let text: String = bytes.iter().map(|&b| char::from(b)).collect();
                let rows_per_inc = if fn_mode.uses_row_pairs() { 2 } else { 1 };
                let td_increments = acqu2s.td / rows_per_inc;
                if td_increments == 0 {
                    return Err(SpectraIoError::missing(
                        "acqu2s",
                        "TD (insufficient rows for quadrature pair)",
                    ));
                }
                let sched = parse_nuslist(&text, None)?;
                if sched.len() > td_increments {
                    return Err(SpectraIoError::missing(
                        "nuslist",
                        &format!(
                            "schedule length ({}) exceeds acqu2s TD increments ({td_increments})",
                            sched.len()
                        ),
                    ));
                }
                let largest = sched.iter().copied().max().unwrap_or(0);
                if sched.len() < td_increments && largest >= td_increments {
                    return Err(SpectraIoError::missing(
                        "nuslist",
                        &format!(
                            "t1 index ({largest}) exceeds acqu2s TD grid ({td_increments})"
                        ),
                    ));
                }
                Some(sched)
            } else {
                warnings.push(
                    "NUS acquisition (FnTYPE = 2) has no nuslist file; raw ser cannot be reconstructed without the sampling schedule"
                        .to_string(),
                );
                None
            }
        } else {
            None
        };

        let expected_ser_rows = match nus_schedule.as_ref() {
            Some(sched) => {
                let rows_per_inc = if fn_mode.uses_row_pairs() { 2 } else { 1 };
                sched
                    .len()
                    .saturating_mul(rows_per_inc)
                    .min(acqu2s.td)
            }
            None => acqu2s.td,
        };

        let ser = match find_entry_for_open_case_insensitive(&dir, "ser") {
            Some(path) => read_ser(&path, &acqus, expected_ser_rows, fn_mode, &mut warnings)?,
            None => None,
        };

        // TopSpin measures the increments in random order. Everything after this expects them in
        // the order of t1, so put the list and the rows that belong to it in that order.
        let (nus_schedule, ser) = match (nus_schedule, ser) {
            (Some(sched), Some(ser)) => {
                let rows_per_inc = if fn_mode.uses_row_pairs() { 2 } else { 1 };
                let (sched, ser) = sort_by_t1(sched, ser, rows_per_inc);
                (Some(sched), Some(ser))
            }
            (Some(mut sched), None) => {
                sched.sort_unstable();
                (Some(sched), None)
            }
            other => other,
        };
        acqu2s.nus_schedule.clone_from(&nus_schedule);

        if let Some(e) = pdata_error {
            if ser.is_none() {
                return Err(e);
            }
            warnings.push(format!("Processed 2D data could not be read: {e}"));
        }

        let (procs, proc2s, procno, matrix) = match pdata {
            Some(p) => (Some(p.procs), Some(p.proc2s), Some(p.procno), p.matrix),
            None => (None, None, None, None),
        };
        if ser.is_none() && matrix.is_none() {
            return Err(SpectraIoError::Io {
                path: dir.join("ser"),
                source: std::io::Error::new(
                    std::io::ErrorKind::NotFound,
                    "neither raw ser data nor processed pdata/<n>/2rr found",
                ),
            });
        }
        let pulprog = if acqus.pulprog.is_empty() {
            &acqu2s.pulprog
        } else {
            &acqus.pulprog
        };
        let mut experiment_type = classify_experiment_2d(pulprog, &acqus.nuc1, &acqu2s.nuc1);
        if experiment_type == Experiment2DType::Unknown2D
            && let Some(exp_name) = acqus_raw
                .get_str("EXP")
                .or_else(|| acqu2s_raw.get_str("EXP"))
        {
            experiment_type = classify_experiment_2d(exp_name, &acqus.nuc1, &acqu2s.nuc1);
        }
        if experiment_type == Experiment2DType::Unknown2D
            && let Some(text) = pulse_program.as_deref()
        {
            experiment_type = classify_from_pulse_program(text);
        }

        let (processed, processed_2ri, processed_2ir, processed_2ii) = match matrix {
            Some(m) => (
                Some(Processed2DMatrix {
                    f2_nucleus: nucleus([m.axnuc_f2.as_str(), &acqus.nuc1]),
                    f1_nucleus: nucleus([m.axnuc_f1.as_str(), &acqu2s.nuc1]),
                    is_phase_edited: experiment_type.is_multiplicity_edited(),
                    rows_f1: m.rows_f1,
                    cols_f2: m.cols_f2,
                    f2_ppm_axis: m.f2_ppm_axis,
                    f1_ppm_axis: m.f1_ppm_axis,
                    data: m.data,
                }),
                m.ri,
                m.ir,
                m.ii,
            ),
            None => (None, None, None, None),
        };

        Ok(Self {
            dir,
            acqus,
            acqus_raw,
            acqu2s,
            acqu2s_raw,
            fn_mode,
            experiment_type,
            ser,
            processed,
            processed_2ri,
            processed_2ir,
            processed_2ii,
            procs,
            proc2s,
            procno,
            warnings,
            fn_type: merged_fn_type,
            nus_schedule,
            nus_amount_pct: merged_nus_amount_pct,
            in0_s: merged_in0_s,
            initial_delay_half_dwell: merged_half_dwell,
        })
    }

    /// `true` when Non-Uniform Sampling is active (`FnTYPE == 2` or a `nuslist` schedule is loaded).
    #[must_use]
    pub fn is_nus(&self) -> bool {
        self.fn_type == Some(2) || self.nus_schedule.is_some()
    }

    /// Multiplier that puts `ser` samples on an absolute scale: `2^NC` for integer data
    /// (`DTYPA = 0`), else `1`.
    #[must_use]
    pub fn ser_scale(&self) -> f64 {
        if self.acqus.dtypa == SampleType::I32 {
            2.0_f64.powi(self.acqus.nc)
        } else {
            1.0
        }
    }

    /// `true` when all four processed quadrature planes (`2rr`, `2ri`, `2ir`, `2ii`) were loaded.
    #[must_use]
    pub fn has_full_quadrature(&self) -> bool {
        self.processed.is_some()
            && self.processed_2ri.is_some()
            && self.processed_2ir.is_some()
            && self.processed_2ii.is_some()
    }
}

/// `true` when `dir` looks like a Bruker 2D experiment: `acqus` and `acqu2s` next to a `ser`
/// file or a processed `pdata/<n>/2rr`.
#[must_use]
pub fn is_2d_experiment_dir(dir: &Path) -> bool {
    reject_dir_symlink(dir).is_ok()
        && find_file_case_insensitive(dir, "acqus").is_some()
        && find_file_case_insensitive(dir, "acqu2s").is_some()
        && (find_file_case_insensitive(dir, "ser").is_some()
            || resolve_procno_dir(dir, 1, &["2rr"]).is_some())
}

/// `2rr` (and optional `2ri`, `2ir`, `2ii`) contents before acquisition metadata is attached.
struct Matrix2rr {
    rows_f1: usize,
    cols_f2: usize,
    f2_ppm_axis: Vec<f64>,
    f1_ppm_axis: Vec<f64>,
    data: Vec<f64>,
    ri: Option<Vec<f64>>,
    ir: Option<Vec<f64>>,
    ii: Option<Vec<f64>>,
    axnuc_f2: String,
    axnuc_f1: String,
}

struct Pdata2D {
    procno: u32,
    procs: ProcessingParams,
    proc2s: ProcessingParams,
    proc2s_raw: ParamSet,
    matrix: Option<Matrix2rr>,
    matrix_error: Option<SpectraIoError>,
}

impl Pdata2D {
    /// `Ok(None)` when there is no processed folder at all. A folder with only `procs` and
    /// `proc2s` still yields their parameters (needed for `MC2` and referencing).
    fn load(
        exp_dir: &Path,
        procno: u32,
        warnings: &mut Vec<String>,
    ) -> Result<Option<Self>, SpectraIoError> {
        let Some((procno, pdir)) = resolve_procno_dir(exp_dir, procno, &["2rr", "procs", "proc2s"])
            .or_else(|| resolve_procno_dir(exp_dir, procno, &["2rr"]))
            .or_else(|| resolve_procno_dir(exp_dir, procno, &["procs", "proc2s"]))
        else {
            return Ok(None);
        };
        if let Some(pdata_root) = pdir.parent() {
            reject_dir_symlink(pdata_root)?;
        }
        reject_dir_symlink(&pdir)?;
        let procs_raw = read_params(&pdir, "procs")?;
        let proc2s_raw = read_params(&pdir, "proc2s")?;
        let procs = ProcessingParams::from_params(&procs_raw)?;
        let proc2s = ProcessingParams::from_params(&proc2s_raw).map_err(|e| match e {
            SpectraIoError::MissingParameter { key, .. } => {
                SpectraIoError::missing("proc2s", &key)
            }
            other => other,
        })?;
        for (file, si) in [("procs", procs.si), ("proc2s", proc2s.si)] {
            if !(1..=MAX_DIM_POINTS).contains(&si) {
                return Err(SpectraIoError::missing(file, "SI"));
            }
        }
        let f2_ppm_axis = procs.ppm_axis();
        if !f2_ppm_axis.iter().all(|v| v.is_finite()) {
            return Err(SpectraIoError::missing("procs", "SW_p"));
        }
        let f1_ppm_axis = proc2s.ppm_axis();
        if !f1_ppm_axis.iter().all(|v| v.is_finite()) {
            return Err(SpectraIoError::missing("proc2s", "SW_p"));
        }

        let (matrix, matrix_error) = match find_entry_for_open_case_insensitive(&pdir, "2rr") {
            Some(path) => {
                let mut tile_warnings = Vec::new();
                let load_planes = || -> Result<Matrix2rr, SpectraIoError> {
                    let layout = SubmatrixLayout::from_params(
                        (&procs, &procs_raw),
                        (&proc2s, &proc2s_raw),
                        &mut tile_warnings,
                    )?;
                    let data = read_2d_plane(&path, "2rr", &layout)?;
                    let ri = match find_entry_for_open_case_insensitive(&pdir, "2ri") {
                        Some(p) => Some(read_2d_plane(&p, "2ri", &layout)?),
                        None => None,
                    };
                    let ir = match find_entry_for_open_case_insensitive(&pdir, "2ir") {
                        Some(p) => Some(read_2d_plane(&p, "2ir", &layout)?),
                        None => None,
                    };
                    let ii = match find_entry_for_open_case_insensitive(&pdir, "2ii") {
                        Some(p) => Some(read_2d_plane(&p, "2ii", &layout)?),
                        None => None,
                    };
                    Ok(Matrix2rr {
                        rows_f1: proc2s.si,
                        cols_f2: procs.si,
                        f2_ppm_axis,
                        f1_ppm_axis,
                        data,
                        ri,
                        ir,
                        ii,
                        axnuc_f2: procs_raw.get_str("AXNUC").unwrap_or("").to_string(),
                        axnuc_f1: proc2s_raw.get_str("AXNUC").unwrap_or("").to_string(),
                    })
                };
                match load_planes() {
                    Ok(m) => {
                        warnings.extend(tile_warnings);
                        (Some(m), None)
                    }
                    Err(e) => (None, Some(e)),
                }
            }
            None => (None, None),
        };
        Ok(Some(Self { procno, procs, proc2s, proc2s_raw, matrix, matrix_error }))
    }
}

/// Locate `pdata/<n>` containing all of `required`, preferring `preferred`, else lowest `n`.
fn resolve_procno_dir(
    exp_dir: &Path,
    preferred: u32,
    required: &[&str],
) -> Option<(u32, PathBuf)> {
    reject_dir_symlink(exp_dir).ok()?;
    let root = find_dir_case_insensitive(exp_dir, "pdata")?;
    reject_dir_symlink(&root).ok()?;
    fs::read_dir(root)
        .ok()?
        .filter_map(Result::ok)
        .filter_map(|e| Some((e.file_name().to_str()?.parse::<u32>().ok()?, e.path())))
        .filter(|(_, p)| {
            reject_dir_symlink(p).is_ok()
                && path_is_dir(p)
                && required
                    .iter()
                    .all(|name| find_entry_for_open_case_insensitive(p, name).is_some())
        })
        .min_by(|(a, pa), (b, pb)| {
            (*a != preferred, a, pa).cmp(&(*b != preferred, b, pb))
        })
}

fn read_params(dir: &Path, name: &str) -> Result<ParamSet, SpectraIoError> {
    let path =
        find_entry_for_open_case_insensitive(dir, name).unwrap_or_else(|| dir.join(name));
    let bytes = read_file_bounded(&path, MAX_BRUKER_PARAM_BYTES)?;
    // Parameter files are ASCII/Latin-1; decode losslessly byte-per-char.
    let text: String = bytes.iter().map(|&b| char::from(b)).collect();
    Ok(ParamSet::parse(&text))
}

/// Reject an explicitly present optional float parameter if it parses as `NaN` or `±inf`.
fn validate_optional_finite(
    p: &ParamSet,
    file: &'static str,
    key: &str,
) -> Result<(), SpectraIoError> {
    if p.get_f64(key).is_some_and(|v| !v.is_finite()) {
        return Err(SpectraIoError::missing(file, key));
    }
    Ok(())
}

/// Parse `nuslist` text containing whitespace/newline-separated 0-indexed integer `t1` increments.
///
/// Validates that the schedule is non-empty, contains only valid non-negative integers within
/// `[0, MAX_DIM_POINTS)` (and `< max_increment_exclusive` when specified), and is strictly
/// monotonically increasing (unique, sorted indices).
///
/// # Errors
/// Returns [`SpectraIoError::MissingParameter`] (`file = "nuslist"`) on empty, non-integer,
/// out-of-range, or duplicate indices. The order is that of the
/// file, which is the order of measurement and usually random.
pub fn parse_nuslist(
    text: &str,
    max_increment_exclusive: Option<usize>,
) -> Result<Vec<usize>, SpectraIoError> {
    let cap = max_increment_exclusive
        .map_or(MAX_DIM_POINTS, |m| m.min(MAX_DIM_POINTS));
    let mut schedule = Vec::new();
    let mut seen = std::collections::BTreeSet::new();
    for raw_line in text.lines() {
        let line = match raw_line.find('#') {
            Some(idx) => &raw_line[..idx],
            None => raw_line,
        };
        let line = match line.find("$$") {
            Some(idx) => &line[..idx],
            None => line,
        };
        for tok in line.split_whitespace() {
            if !tok.bytes().all(|b| b.is_ascii_digit()) {
                return Err(SpectraIoError::missing(
                    "nuslist",
                    &format!("invalid t1 index {tok:?}"),
                ));
            }
            let idx = tok.parse::<usize>().map_err(|_| {
                SpectraIoError::missing("nuslist", &format!("t1 index overflow {tok:?}"))
            })?;
            if idx >= cap {
                return Err(SpectraIoError::missing(
                    "nuslist",
                    &format!("t1 index {idx} out of bounds (max {cap})"),
                ));
            }
            if !seen.insert(idx) {
                return Err(SpectraIoError::missing(
                    "nuslist",
                    &format!("duplicate t1 index {idx}"),
                ));
            }
            if schedule.len() >= MAX_DIM_POINTS {
                return Err(SpectraIoError::missing(
                    "nuslist",
                    "schedule exceeds MAX_DIM_POINTS",
                ));
            }
            schedule.push(idx);
        }
    }
    if schedule.is_empty() {
        return Err(SpectraIoError::missing("nuslist", "empty schedule"));
    }
    Ok(schedule)
}

fn parse_fn_type(p: &ParamSet, file: &'static str) -> Result<Option<i32>, SpectraIoError> {
    if p.get("FnTYPE").is_none() {
        return Ok(None);
    }
    let code = p
        .get_i64("FnTYPE")
        .and_then(|v| i32::try_from(v).ok())
        .filter(|&v| v >= 0)
        .ok_or_else(|| SpectraIoError::missing(file, "FnTYPE"))?;
    Ok(Some(code))
}

fn parse_nus_amount(
    p: &ParamSet,
    file: &'static str,
    require_positive_if_set: bool,
) -> Result<Option<f64>, SpectraIoError> {
    let key = if p.get("NusAMOUNT").is_some() {
        "NusAMOUNT"
    } else if p.get("NUSAMOUNT").is_some() {
        "NUSAMOUNT"
    } else {
        return Ok(None);
    };
    let val = p
        .get_f64(key)
        .filter(|v| v.is_finite())
        .ok_or_else(|| SpectraIoError::missing(file, key))?;
    if val > 100.0 {
        return Err(SpectraIoError::missing(file, key));
    }
    if val <= 0.0 {
        if require_positive_if_set {
            return Err(SpectraIoError::missing(file, key));
        }
        return Ok(None);
    }
    Ok(Some(val))
}

fn parse_first_nonneg_seconds(
    p: &ParamSet,
    file: &'static str,
    array_key: &str,
    scalar_fallback_key: &str,
) -> Result<Option<f64>, SpectraIoError> {
    if let Some(val) = p.get(array_key) {
        return match val {
            ParamValue::Array(items) => {
                if items.is_empty() {
                    return Err(SpectraIoError::missing(file, array_key));
                }
                let mut first = None;
                for (i, item) in items.iter().enumerate() {
                    let parsed = item
                        .trim()
                        .parse::<f64>()
                        .ok()
                        .filter(|v| v.is_finite())
                        .ok_or_else(|| SpectraIoError::missing(file, array_key))?;
                    if i == 0 {
                        if parsed < 0.0 {
                            return Err(SpectraIoError::missing(file, array_key));
                        }
                        first = Some(parsed);
                    }
                }
                Ok(first)
            }
            ParamValue::Scalar(s) => {
                let parsed = s
                    .trim()
                    .parse::<f64>()
                    .ok()
                    .filter(|&v| v.is_finite() && v >= 0.0)
                    .ok_or_else(|| SpectraIoError::missing(file, array_key))?;
                Ok(Some(parsed))
            }
        };
    }
    if p.get(scalar_fallback_key).is_some() {
        let parsed = p
            .get_f64(scalar_fallback_key)
            .filter(|&v| v.is_finite() && v >= 0.0)
            .ok_or_else(|| SpectraIoError::missing(file, scalar_fallback_key))?;
        return Ok(Some(parsed));
    }
    Ok(None)
}

/// Detect whether the initial indirect evolution delay `D[0]` corresponds to half-dwell
/// `t1(0) = 0.5 / SW1` sampling (`PHC0 = -90°, PHC1 = +180°`).
///
/// Handles both single-delay (`IN[0] ≈ 1 / SW1`, `D[0] ≈ 0.5 * IN[0]`) and split-delay
/// (`IN[0] ≈ 0.5 / SW1`, `D[0] ≈ 0.5 * IN[0]`) Bruker pulse sequences while rejecting
/// standard hardware switching delays (`D[0] = 3 µs`) and full-dwell delays (`D[0] = 1 / SW1`).
fn detect_half_dwell_initial_delay(
    in0_s: Option<f64>,
    d0_s: Option<f64>,
    sw1_hz: f64,
) -> bool {
    if !(sw1_hz.is_finite() && sw1_hz > 0.0) {
        return false;
    }
    let Some(d0) = d0_s else {
        return false;
    };
    if !(d0.is_finite() && d0 > 0.0) {
        return false;
    }
    let half_of_dw = (d0 * sw1_hz - 0.5).abs() <= 0.18;
    let half_of_in0 = in0_s.is_some_and(|in0| {
        in0.is_finite() && in0 > 0.0 && {
            let ratio_to_dw = in0 * sw1_hz;
            (0.35..=1.25).contains(&ratio_to_dw) && (d0 / in0 - 0.5).abs() <= 0.18
        }
    });
    half_of_dw || half_of_in0
}

/// Absent or `0` is `None` (legacy files write `0` for "not set"); negative, non-finite or
/// unparsable values are errors.
fn positive(p: &ParamSet, file: &'static str, key: &str) -> Result<Option<f64>, SpectraIoError> {
    if p.get(key).is_none() {
        return Ok(None);
    }
    match p.get_f64(key) {
        Some(v) if v.is_finite() && v >= 0.0 => Ok((v > 0.0).then_some(v)),
        _ => Err(SpectraIoError::missing(file, key)),
    }
}

/// First candidate that names a nucleus (`off` marks an unused channel).
fn nucleus(candidates: [&str; 2]) -> String {
    candidates
        .into_iter()
        .map(str::trim)
        .find(|n| !n.is_empty() && !n.eq_ignore_ascii_case("off"))
        .unwrap_or("")
        .to_string()
}

/// Standard pulse programs mark multiplicity editing with `ed` after the experiment name
/// (`hsqcedetgpsisp2.3`, `hsqcdiedetgpsisp.1`), or with prefixes like `edhsqc`/`mehsqc`.
/// Plain `hsqcetgpsi` has `et`, not `ed`.
fn is_multiplicity_edited(pulprog: &str) -> bool {
    let name = pulprog.to_ascii_lowercase();
    ["hsqc", "hmqc"].iter().any(|core| {
        name.split_once(core).is_some_and(|(prefix, rest)| {
            let prefix = prefix.trim_end_matches(['_', '-', '.', ' ']);
            let rest = rest.trim_start_matches(['_', '-', '.', ' ']);
            prefix == "ed"
                || prefix.ends_with("_ed")
                || prefix.ends_with("-ed")
                || prefix.ends_with("edited")
                || prefix.ends_with("me")
                || rest.starts_with("ed")
                || rest.contains("edet")
                || rest.contains("edited")
                || rest.contains("edit")
                || rest.contains("dept")
                || rest == "me"
                || rest.starts_with("me_")
                || rest.starts_with("me-")
        })
    })
}

/// Buffered file reader that refuses files above [`MAX_BRUKER_2D_BYTES`] and never reads past
/// that limit even if the file grows after it was opened.
struct BoundedFile {
    path: PathBuf,
    len: u64,
    reader: BufReader<Take<fs::File>>,
}

impl BoundedFile {
    fn open(path: &Path) -> Result<Self, SpectraIoError> {
        let (file, meta) = crate::bruker::open_regular_file_nofollow(path)?;
        let len = meta.len();
        if len > MAX_BRUKER_2D_BYTES as u64 {
            return Err(SpectraIoError::TooLarge {
                path: path.to_path_buf(),
                actual_bytes: len,
                max_bytes: MAX_BRUKER_2D_BYTES,
            });
        }
        let limited = file.take(MAX_BRUKER_2D_BYTES as u64 + 1);
        Ok(Self {
            path: path.to_path_buf(),
            len,
            reader: BufReader::with_capacity(64 * 1024, limited),
        })
    }

    fn read_exact(&mut self, buf: &mut [u8]) -> Result<(), SpectraIoError> {
        self.reader
            .read_exact(buf)
            .map_err(|source| SpectraIoError::Io { path: self.path.clone(), source })
    }
}

/// Decode whole samples from `bytes`; a trailing partial sample is ignored, so callers pass
/// buffers sized in whole samples.
fn samples(bytes: &[u8], ty: SampleType, order: ByteOrder) -> impl Iterator<Item = f64> + '_ {
    bytes.chunks_exact(ty.width()).map(move |c| {
        let mut raw = [0u8; 8];
        let raw = &mut raw[..c.len()];
        raw.copy_from_slice(c);
        if order == ByteOrder::Big {
            raw.reverse();
        }
        match (ty, &*raw) {
            (SampleType::I32, &[a, b, c, d]) => f64::from(i32::from_le_bytes([a, b, c, d])),
            (SampleType::F32, &[a, b, c, d]) => f64::from(f32::from_le_bytes([a, b, c, d])),
            (SampleType::F64, &[a, b, c, d, e, f, g, h]) => {
                f64::from_le_bytes([a, b, c, d, e, f, g, h])
            }
            _ => f64::NAN,
        }
    })
}

/// Read `ser`, dropping row padding. `Ok(None)` for an empty file.
fn read_ser(
    path: &Path,
    acqus: &AcquisitionParams,
    declared_rows: usize,
    fn_mode: FnMode2D,
    warnings: &mut Vec<String>,
) -> Result<Option<Ser2D>, SpectraIoError> {
    let width = acqus.dtypa.width();
    if !acqus.td.is_multiple_of(2) {
        return Err(SpectraIoError::OddSampleCount(acqus.td));
    }
    let row_bytes = acqus.td * width;
    let stride = row_bytes.next_multiple_of(SER_ROW_ALIGN_BYTES);

    let mut file = BoundedFile::open(path)?;
    // Lossless: `open` rejects anything above MAX_BRUKER_2D_BYTES.
    let len = usize::try_from(file.len).unwrap_or(MAX_BRUKER_2D_BYTES);
    if len == 0 {
        warnings.push("The raw ser file is empty".to_string());
        return Ok(None);
    }
    if !len.is_multiple_of(width) {
        return Err(SpectraIoError::Truncated { what: "ser".to_string(), bytes: len, width });
    }
    if declared_rows > 1
        && stride != row_bytes
        && !len.is_multiple_of(stride)
        && row_bytes.checked_mul(declared_rows) == Some(len)
    {
        // Reading this with the aligned stride would shear every row after the first.
        return Err(SpectraIoError::missing(
            "acqus",
            &format!(
                "TD (ser holds {declared_rows} rows of {row_bytes} bytes without the \
                 {SER_ROW_ALIGN_BYTES}-byte row alignment)"
            ),
        ));
    }
    let rem = len % stride;
    if rem != 0 && rem < row_bytes {
        return Err(SpectraIoError::Truncated {
            what: "ser (incomplete row)".to_string(),
            bytes: len,
            width: row_bytes,
        });
    }

    // The final row counts as soon as its samples are complete, with or without its padding.
    let rows_on_disk = (len + (stride - row_bytes)) / stride;
    let mut rows = rows_on_disk.min(declared_rows);
    if fn_mode.uses_row_pairs() {
        rows &= !1;
    }
    if rows == 0 {
        return Err(SpectraIoError::Truncated {
            what: "ser (no complete t1 increment)".to_string(),
            bytes: len,
            width: stride,
        });
    }
    if rows < declared_rows {
        warnings.push(format!(
            "Partial 2D acquisition: {rows} / {declared_rows} rows loaded"
        ));
    } else if rows_on_disk > declared_rows {
        warnings.push(format!(
            "The ser file holds {rows_on_disk} rows but acqu2s declares {declared_rows}; \
             the extra rows were ignored"
        ));
    }

    let cols = acqus.td / 2;
    let mut data = Vec::with_capacity(rows * cols);
    let mut buf = vec![0u8; stride];
    for row in 0..rows {
        let wanted = if row + 1 == rows { row_bytes } else { stride };
        file.read_exact(&mut buf[..wanted])?;
        let mut reals = samples(&buf[..row_bytes], acqus.dtypa, acqus.bytorda);
        while let (Some(re), Some(im)) = (reals.next(), reals.next()) {
            if !(re.is_finite() && im.is_finite()) {
                return Err(SpectraIoError::missing("ser", "non-finite sample"));
            }
            data.push(Complex64::new(re, im));
        }
    }
    Ok(Some(Ser2D { rows_f1: rows, cols_f2: cols, declared_rows_f1: declared_rows, data }))
}

/// Tile edge along one dimension. `0`, missing, or larger than `SI` means "not tiled".
fn tile_edge(
    p: &ParamSet,
    file: &'static str,
    si: usize,
    warnings: &mut Vec<String>,
) -> Result<usize, SpectraIoError> {
    let declared = match p.get("XDIM") {
        None => 0,
        Some(_) => p
            .get_i64("XDIM")
            .filter(|v| *v >= 0)
            .ok_or_else(|| SpectraIoError::missing(file, "XDIM"))?,
    };
    if declared == 0 {
        return Ok(si);
    }
    match usize::try_from(declared) {
        Ok(x) if (1..=si).contains(&x) => {
            if si.is_multiple_of(x) {
                Ok(x)
            } else {
                Err(SpectraIoError::missing(
                    file,
                    &format!("XDIM ({x} does not divide SI = {si})"),
                ))
            }
        }
        _ => {
            warnings.push(format!(
                "XDIM = {declared} in {file} is unusable for SI = {si}; assumed no tiling"
            ));
            Ok(si)
        }
    }
}

/// Validated tiling and scaling parameters shared by `2rr`, `2ri`, `2ir`, and `2ii`.
struct SubmatrixLayout {
    rows: usize,
    cols: usize,
    tile_rows: usize,
    tile_cols: usize,
    scale: f64,
    ty: SampleType,
    order: ByteOrder,
}

impl SubmatrixLayout {
    fn from_params(
        (procs, procs_raw): (&ProcessingParams, &ParamSet),
        (proc2s, proc2s_raw): (&ProcessingParams, &ParamSet),
        warnings: &mut Vec<String>,
    ) -> Result<Self, SpectraIoError> {
        let (cols, rows) = (procs.si, proc2s.si);
        for (file, si) in [("procs", cols), ("proc2s", rows)] {
            if !(1..=MAX_DIM_POINTS).contains(&si) {
                return Err(SpectraIoError::missing(file, "SI"));
            }
        }
        let nc_proc = match procs_raw.get("NC_proc") {
            None => 0,
            Some(_) => procs_raw
                .get_i64("NC_proc")
                .filter(|v| v.abs_diff(0) <= MAX_NC_EXPONENT.unsigned_abs())
                .and_then(|v| i32::try_from(v).ok())
                .ok_or_else(|| SpectraIoError::missing("procs", "NC_proc"))?,
        };
        let scale = 2.0_f64.powi(nc_proc);
        let tile_cols = tile_edge(procs_raw, "procs", cols, warnings)?;
        let tile_rows = tile_edge(proc2s_raw, "proc2s", rows, warnings)?;
        Ok(Self {
            rows,
            cols,
            tile_rows,
            tile_cols,
            scale,
            ty: procs.dtypp,
            order: procs.bytordp,
        })
    }
}

/// Read one processed 2D plane (`2rr`, `2ri`, `2ir`, or `2ii`) into row-major order, scaled by
/// `2^NC_proc`.
///
/// The file is a row-major sequence of submatrix tiles, each `XDIM_F1` rows of `XDIM_F2` samples.
fn read_2d_plane(
    path: &Path,
    name: &'static str,
    layout: &SubmatrixLayout,
) -> Result<Vec<f64>, SpectraIoError> {
    let width = layout.ty.width();
    let mut file = BoundedFile::open(path)?;
    // Checked before allocating, and exactly: any other length means SI does not describe this
    // file and detiling would scramble it.
    let expected = layout.rows as u64 * layout.cols as u64 * width as u64;
    if file.len < expected {
        return Err(SpectraIoError::Truncated {
            what: format!(
                "{name} (expected {expected} bytes for {} x {})",
                layout.rows, layout.cols
            ),
            bytes: usize::try_from(file.len).unwrap_or(MAX_BRUKER_2D_BYTES),
            width,
        });
    }
    if file.len > expected {
        return Err(SpectraIoError::missing(
            "procs",
            &format!(
                "SI ({} x {} points need {expected} bytes, {name} holds {})",
                layout.rows, layout.cols, file.len
            ),
        ));
    }

    let max_magnitude = f64::from(f32::MAX);
    let mut data = vec![0.0; layout.rows * layout.cols];
    let mut buf = vec![0u8; layout.tile_cols * width];
    for tile_top in (0..layout.rows).step_by(layout.tile_rows) {
        for tile_left in (0..layout.cols).step_by(layout.tile_cols) {
            for row in tile_top..tile_top + layout.tile_rows {
                file.read_exact(&mut buf)?;
                let start = row * layout.cols + tile_left;
                let dst = &mut data[start..start + layout.tile_cols];
                for (out, v) in dst.iter_mut().zip(samples(&buf, layout.ty, layout.order)) {
                    if !v.is_finite() {
                        return Err(SpectraIoError::missing(name, "non-finite sample"));
                    }
                    let scaled = v * layout.scale;
                    // Same bound as the 1D reader: viewport envelopes are f32.
                    if !scaled.is_finite() || scaled.abs() > max_magnitude {
                        return Err(SpectraIoError::missing("procs", "NC_proc"));
                    }
                    *out = scaled;
                }
            }
        }
    }
    Ok(data)
}

//! Serde adapter DTOs, validation helpers, and pure-Rust mappers for BondSmith v0.5->v1.0 IPC.
//!
//! All serialized response schemas match `apps/desktop/src/ipc/client.ts` 1:1 (canonical
//! `snake_case`, except where `client.ts` / UI modal types explicitly specify `camelCase` such as
//! `Projection1DTrack.ppmPoints` and `BatchNmrSampleGroup`). Request structs accept canonical
//! `snake_case` plus `#[serde(alias = "...")]` camelCase aliases for resilience.

use std::collections::BTreeMap;
use std::path::{Component, Path, PathBuf};

#[cfg(feature = "ai")]
use bondsmith_ai::case_referee::{
    CandidateScore, CaseRefereeReport, EvidenceCitation, EvidenceKind, EvidenceSupport,
    HmbcScoreBreakdown, HrmsScoreBreakdown, HsqcScoreBreakdown, NoesyScoreBreakdown,
    Shift1DScoreBreakdown,
};

use chem_model::helm::{BiopolymerBuildResult, BiopolymerKind};
use chem_model::mechanism::{
    ArrowElectronKind, ElectronSink, ElectronSource, MechanismArrow, MechanismStepResult,
};
use chem_model::nmredata::{CtfileVersion, NmreDataAssignment, NmreDataLevel, NmreDataRecord};
use chem_model::si_docx::{
    CompoundExperimentalEntry, ExperimentalDocxJournal, ExperimentalDocxSpec, HrmsSpec, IrSpec,
    Nmr1DSpec, NmrPeakSpec, OpticalRotationSpec, RfSpec,
};
use chem_model::tlc::{
    DEFAULT_TLC_HEIGHT_PT, DEFAULT_TLC_WIDTH_PT, TlcLane, TlcPlate, TlcSpot, TlcSpotShape,
    TlcStainPreset,
};
use chem_model::{AtomId, BondId, SceneGraph};
use chem_rdkit_bridge::conformer_etkdg::{
    Atom3DCoord, Bond3DEdge, Conformer3DEntry, ConformerEnsemble, InterprotonNoeDistance,
    NoeIntensityClass as RdkitNoeIntensityClass,
};
use chem_render::si_pdf::SiJournalPreset;
use chem_render::spectrum2d::Spectrum2DExperiment;
use nmr_dsp::assign2d::{
    CarbonSignalObs1D, CorrelationContradiction, CorrelationEvidence, CrossPeakObs2D,
    Experiment2DKind, JointAssignmentReport, JointAtomAssignment, NoeDistance3D,
    NoeIntensityClass as AssignNoeIntensityClass, ProtonSignalObs1D,
};
use nmr_dsp::contour2d::{ContourStats2D, CrossPeak2D};
use nmr_dsp::deconv::{DeconvPeak, DeconvResult, DeconvSubtractionResult, LineShapeModel};
use nmr_dsp::impurities::{ImpurityMatch, MatchedImpurityPeak};
use nmr_dsp::pipeline2d::{Apodization2D, DspRecipe2D};
use nmr_dsp::pseudo2d::{
    DosyFitResult, DosyNucleus, DosyParams, KineticsFitResult, T1FitResult, T2FitResult,
};
use nmr_dsp::qnmr::{QnmrAnalyteInput, QnmrMode};
use serde::{Deserialize, Serialize};
use spectra_io::bruker2d::Experiment2DType;
use spectra_io::mzml::{
    ChromatogramPeak, ChromatogramTrace, HrmsMatchReport, IsotopePeakMatch, MsSpectrum, Polarity,
};

use crate::backend::{SpectraLoadedDto, StudyStateDto};

/// Maximum path string length accepted by IPC file commands.
pub const MAX_IPC_PATH_BYTES: usize = 4_096;

/// Maximum input array points accepted for 1D deconvolution / spectral IPC payloads.
pub const MAX_1D_IPC_POINTS: usize = 2_097_152;

/// Maximum input peak count accepted for 1D impurity detection or CASE requests.
pub const MAX_IPC_PEAKS: usize = 100_000;

/// Maximum NMReData SDF text payload size accepted over IPC (`32 MiB`).
pub const MAX_NMREDATA_SDF_BYTES: usize = 32 * 1024 * 1024;

/// Maximum number of conformers generated in a single ETKDG ensemble request.
pub const MAX_ETKDG_CONFS: usize = 64;

/// Maximum number of experiments scanned in a single batch NMR folder command.
pub const MAX_BATCH_NMR_FOLDERS: usize = 64;

// =============================================================================
// 0. Pure-Rust RFC 4648 Base64 & Safe Path / ID Validation Helpers
// =============================================================================

const B64_TABLE: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";

/// Encodes `input` into standard RFC 4648 Base64 with `=` padding (zero `unsafe`, zero extra deps).
#[must_use]
pub fn encode_base64(input: &[u8]) -> String {
    if input.is_empty() {
        return String::new();
    }
    let out_len = input.len().div_ceil(3).saturating_mul(4);
    let mut out = String::with_capacity(out_len);
    let (chunks, rem) = input.as_chunks::<3>();
    for c in chunks {
        let n = (u32::from(c[0]) << 16) | (u32::from(c[1]) << 8) | u32::from(c[2]);
        out.push(B64_TABLE[((n >> 18) & 0x3F) as usize] as char);
        out.push(B64_TABLE[((n >> 12) & 0x3F) as usize] as char);
        out.push(B64_TABLE[((n >> 6) & 0x3F) as usize] as char);
        out.push(B64_TABLE[(n & 0x3F) as usize] as char);
    }
    match rem {
        [a] => {
            let n = u32::from(*a) << 16;
            out.push(B64_TABLE[((n >> 18) & 0x3F) as usize] as char);
            out.push(B64_TABLE[((n >> 12) & 0x3F) as usize] as char);
            out.push('=');
            out.push('=');
        }
        [a, b] => {
            let n = (u32::from(*a) << 16) | (u32::from(*b) << 8);
            out.push(B64_TABLE[((n >> 18) & 0x3F) as usize] as char);
            out.push(B64_TABLE[((n >> 12) & 0x3F) as usize] as char);
            out.push(B64_TABLE[((n >> 6) & 0x3F) as usize] as char);
            out.push('=');
        }
        _ => {}
    }
    out
}

/// Decodes standard RFC 4648 Base64 (used by tests and internal round-trip verification).
pub fn decode_base64(input: &str) -> Result<Vec<u8>, String> {
    let bytes: Vec<u8> = input
        .bytes()
        .filter(|b| !b.is_ascii_whitespace())
        .collect();
    if bytes.is_empty() {
        return Ok(Vec::new());
    }
    if !bytes.len().is_multiple_of(4) {
        return Err("invalid base64 length".to_owned());
    }
    let val = |b: u8| -> Option<u8> {
        match b {
            b'A'..=b'Z' => Some(b - b'A'),
            b'a'..=b'z' => Some(b - b'a' + 26),
            b'0'..=b'9' => Some(b - b'0' + 52),
            b'+' => Some(62),
            b'/' => Some(63),
            _ => None,
        }
    };
    let mut out = Vec::with_capacity((bytes.len() / 4) * 3);
    for (idx, chunk) in bytes.as_chunks::<4>().0.iter().enumerate() {
        let is_last = (idx + 1) * 4 == bytes.len();
        let a = val(chunk[0]).ok_or_else(|| "invalid base64 character".to_owned())?;
        let b = val(chunk[1]).ok_or_else(|| "invalid base64 character".to_owned())?;
        if chunk[2] == b'=' {
            if !is_last || chunk[3] != b'=' {
                return Err("invalid base64 padding".to_owned());
            }
            let n = (u32::from(a) << 18) | (u32::from(b) << 12);
            out.push(((n >> 16) & 0xFF) as u8);
        } else if chunk[3] == b'=' {
            if !is_last {
                return Err("invalid base64 padding".to_owned());
            }
            let c = val(chunk[2]).ok_or_else(|| "invalid base64 character".to_owned())?;
            let n = (u32::from(a) << 18) | (u32::from(b) << 12) | (u32::from(c) << 6);
            out.push(((n >> 16) & 0xFF) as u8);
            out.push(((n >> 8) & 0xFF) as u8);
        } else {
            let c = val(chunk[2]).ok_or_else(|| "invalid base64 character".to_owned())?;
            let d = val(chunk[3]).ok_or_else(|| "invalid base64 character".to_owned())?;
            let n =
                (u32::from(a) << 18) | (u32::from(b) << 12) | (u32::from(c) << 6) | u32::from(d);
            out.push(((n >> 16) & 0xFF) as u8);
            out.push(((n >> 8) & 0xFF) as u8);
            out.push((n & 0xFF) as u8);
        }
    }
    Ok(out)
}

/// Validates a user-supplied filesystem path, rejecting empty inputs, NUL/control bytes,
/// NTFS alternate data streams (`:` outside a Windows drive prefix), oversized paths, and
/// `..` parent-directory traversal components.
pub fn validate_path_syntax(raw: &str) -> Result<PathBuf, String> {
    let trimmed = raw.trim();
    if trimmed.is_empty() {
        return Err("path must not be empty".to_owned());
    }
    if trimmed.len() > MAX_IPC_PATH_BYTES {
        return Err(format!(
            "path exceeds maximum length of {MAX_IPC_PATH_BYTES} bytes"
        ));
    }
    if trimmed.bytes().any(|b| b == 0) || trimmed.chars().any(char::is_control) {
        return Err("path must not contain NUL or control characters".to_owned());
    }
    let after_drive = if trimmed.len() >= 2
        && trimmed.as_bytes()[0].is_ascii_alphabetic()
        && trimmed.as_bytes()[1] == b':'
    {
        &trimmed[2..]
    } else {
        trimmed
    };
    if after_drive.contains(':') {
        return Err("path must not contain `:` alternate data stream markers".to_owned());
    }
    let path = PathBuf::from(trimmed);
    for comp in path.components() {
        if matches!(comp, Component::ParentDir) {
            return Err("path traversal (`..`) is not allowed".to_owned());
        }
    }
    Ok(path)
}

/// Validates a readable filesystem path (file or directory), rejecting symlinks and checking existence.
pub fn validate_existing_input_path(raw: &str) -> Result<PathBuf, String> {
    let path = validate_path_syntax(raw)?;
    let meta = std::fs::symlink_metadata(&path)
        .map_err(|_| format!("path does not exist: `{}`", path.display()))?;
    if meta.file_type().is_symlink() {
        return Err(format!(
            "refusing to open symbolic link `{}`",
            path.display()
        ));
    }
    Ok(path)
}

/// Validates an output file path for export commands, rejecting `..` traversal, resolving
/// relative paths into the BondSmith documents directory, and enforcing allowed extensions.
pub fn validate_output_file_path(
    raw: &str,
    allowed_exts: &[&str],
    default_ext: &str,
) -> Result<PathBuf, String> {
    let trimmed = raw.trim();
    let parsed = validate_path_syntax(trimmed)?;
    if trimmed.ends_with(['/', '\\'])
        || trimmed == "."
        || trimmed.ends_with("/.")
        || trimmed.ends_with("\\.")
        || parsed.file_name().is_none()
        || matches!(
            parsed.components().next_back(),
            Some(Component::CurDir | Component::RootDir | Component::Prefix(_))
        )
    {
        return Err(format!("output path `{trimmed}` has no file name"));
    }
    let mut resolved = if parsed.is_absolute() {
        parsed
    } else {
        crate::host_fs::resolve_doc_path(trimmed)
    };
    if resolved.file_name().is_none() {
        return Err(format!(
            "output path `{}` has no file name",
            resolved.display()
        ));
    }
    match resolved.extension().and_then(|e| e.to_str()) {
        Some(ext) => {
            let low = ext.to_ascii_lowercase();
            if !allowed_exts.iter().any(|a| a.eq_ignore_ascii_case(&low)) {
                return Err(format!(
                    "unsupported output extension `.{ext}` (expected one of: {})",
                    allowed_exts.join(", ")
                ));
            }
        }
        None => {
            resolved.set_extension(default_ext);
        }
    }
    Ok(resolved)
}

/// Parses an atom identifier string in either `"a_<u64>"` or bare `"<u64>"` form.
pub fn parse_flexible_atom_id(raw: &str) -> Result<AtomId, String> {
    let s = raw.trim();
    let digits = s.strip_prefix("a_").unwrap_or(s);
    digits
        .parse::<u64>()
        .map(AtomId)
        .map_err(|_| format!("invalid atom id `{raw}` (expected `a_<n>` or `<n>`)"))
}

/// Parses a bond identifier string in either `"b_<u64>"` or bare `"<u64>"` form.
pub fn parse_flexible_bond_id(raw: &str) -> Result<BondId, String> {
    let s = raw.trim();
    let digits = s.strip_prefix("b_").unwrap_or(s);
    digits
        .parse::<u64>()
        .map(BondId)
        .map_err(|_| format!("invalid bond id `{raw}` (expected `b_<n>` or `<n>`)"))
}

/// Parses an optional `#RGB` / `#RRGGBB` / `#RRGGBBAA` hex color string into `0xRRGGBBAA`.
#[must_use]
pub fn parse_rgba_or_default(hex: Option<&str>, fallback_rgba: u32) -> u32 {
    hex.and_then(chem_layout::parse_hex_rgba)
        .unwrap_or(fallback_rgba)
}

/// Decimates a `(ppm_axis, values)` 1D projection to at most `max_points` samples using
/// peak-preserving bucket extrema for fast IPC delivery to the 2D canvas.
#[must_use]
pub fn decimate_projection(
    ppm_axis: &[f64],
    values: &[f64],
    max_points: usize,
) -> (Vec<f64>, Vec<f64>) {
    let n = ppm_axis.len().min(values.len());
    if n == 0 || max_points == 0 {
        return (Vec::new(), Vec::new());
    }
    if n <= max_points {
        return (ppm_axis[..n].to_vec(), values[..n].to_vec());
    }
    let bins = (max_points / 2).max(1);
    let mut out_ppm = Vec::with_capacity(bins * 2);
    let mut out_val = Vec::with_capacity(bins * 2);
    for b in 0..bins {
        let start = (b * n) / bins;
        let end = (((b + 1) * n) / bins).max(start + 1).min(n);
        let mut min_idx = start;
        let mut max_idx = start;
        for k in start..end {
            if values[k] < values[min_idx] {
                min_idx = k;
            }
            if values[k] > values[max_idx] {
                max_idx = k;
            }
        }
        let (first, second) = if min_idx <= max_idx {
            (min_idx, max_idx)
        } else {
            (max_idx, min_idx)
        };
        out_ppm.push(ppm_axis[first]);
        out_val.push(values[first]);
        if second != first {
            out_ppm.push(ppm_axis[second]);
            out_val.push(values[second]);
        }
    }
    (out_ppm, out_val)
}

/// Checks whether a candidate path stays lexically inside `root` (after validating no `..`).
#[must_use]
pub fn relative_display_under(root: &Path, path: &Path) -> String {
    path.strip_prefix(root)
        .unwrap_or(path)
        .to_string_lossy()
        .replace('\\', "/")
}

// =============================================================================
// 1. 2D NMR Suite DTOs
// =============================================================================

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, Default)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Apodization2DDto {
    #[default]
    None,
    Em {
        #[serde(alias = "lbHz")]
        lb_hz: f64,
    },
    Sine {
        #[serde(alias = "shiftDeg")]
        shift_deg: f64,
    },
    Qsine {
        #[serde(alias = "shiftDeg")]
        shift_deg: f64,
    },
}

impl From<Apodization2DDto> for Apodization2D {
    fn from(dto: Apodization2DDto) -> Self {
        match dto {
            Apodization2DDto::None => Self::None,
            Apodization2DDto::Em { lb_hz } => Self::Em { lb_hz },
            Apodization2DDto::Sine { shift_deg } => Self::Sine { shift_deg },
            Apodization2DDto::Qsine { shift_deg } => Self::Qsine { shift_deg },
        }
    }
}

impl From<Apodization2D> for Apodization2DDto {
    fn from(a: Apodization2D) -> Self {
        match a {
            Apodization2D::None => Self::None,
            Apodization2D::Em { lb_hz } => Self::Em { lb_hz },
            Apodization2D::Sine { shift_deg } => Self::Sine { shift_deg },
            Apodization2D::Qsine { shift_deg } => Self::Qsine { shift_deg },
        }
    }
}

fn default_qsine_90() -> Apodization2DDto {
    Apodization2DDto::Qsine { shift_deg: 90.0 }
}

const fn default_fcor_f1_opt() -> Option<f64> {
    Some(0.5)
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DspRecipe2DDto {
    #[serde(default = "default_qsine_90", alias = "f2Apod")]
    pub f2_apod: Apodization2DDto,
    #[serde(default = "default_qsine_90", alias = "f1Apod")]
    pub f1_apod: Apodization2DDto,
    #[serde(default, alias = "f2ZfSize")]
    pub f2_zf_size: Option<usize>,
    #[serde(default, alias = "f1ZfSize")]
    pub f1_zf_size: Option<usize>,
    #[serde(default, alias = "f1LinearPredictionPoints")]
    pub f1_linear_prediction_points: usize,
    #[serde(default, alias = "f2Ph0Deg")]
    pub f2_ph0_deg: f64,
    #[serde(default, alias = "f2Ph1Deg")]
    pub f2_ph1_deg: f64,
    #[serde(default, alias = "f2PivotFrac")]
    pub f2_pivot_frac: f64,
    #[serde(default, alias = "f1Ph0Deg")]
    pub f1_ph0_deg: f64,
    #[serde(default, alias = "f1Ph1Deg")]
    pub f1_ph1_deg: f64,
    #[serde(default, alias = "f1PivotFrac")]
    pub f1_pivot_frac: f64,
    #[serde(default, alias = "magnitudeMode")]
    pub magnitude_mode: bool,
    #[serde(default, alias = "t1NoiseSubtract")]
    pub t1_noise_subtract: bool,
    #[serde(default, alias = "symmetrizeHomonuclear")]
    pub symmetrize_homonuclear: bool,
    #[serde(default, alias = "baselineF2")]
    pub baseline_f2: bool,
    #[serde(default, alias = "baselineF1")]
    pub baseline_f1: bool,
    #[serde(default, alias = "groupDelayF2")]
    pub group_delay_f2: f64,
    #[serde(default = "default_fcor_f1_opt", alias = "fcorF1")]
    pub fcor_f1: Option<f64>,
    #[serde(default, alias = "f1LpEnabled")]
    pub f1_lp_enabled: bool,
    #[serde(default = "default_f1_lp_order_dto", alias = "f1LpOrder")]
    pub f1_lp_order: usize,
    #[serde(default, alias = "f1LpPoints")]
    pub f1_lp_points: usize,
}

const fn default_f1_lp_order_dto() -> usize {
    nmr_dsp::DEFAULT_LP_ORDER
}

impl Default for DspRecipe2DDto {
    fn default() -> Self {
        Self::from(&DspRecipe2D::default())
    }
}

impl From<&DspRecipe2D> for DspRecipe2DDto {
    fn from(r: &DspRecipe2D) -> Self {
        Self {
            f2_apod: r.f2_apod.into(),
            f1_apod: r.f1_apod.into(),
            f2_zf_size: r.f2_zf_size,
            f1_zf_size: r.f1_zf_size,
            f1_linear_prediction_points: r.f1_linear_prediction_points,
            f2_ph0_deg: r.f2_ph0_deg,
            f2_ph1_deg: r.f2_ph1_deg,
            f2_pivot_frac: r.f2_pivot_frac,
            f1_ph0_deg: r.f1_ph0_deg,
            f1_ph1_deg: r.f1_ph1_deg,
            f1_pivot_frac: r.f1_pivot_frac,
            magnitude_mode: r.magnitude_mode,
            t1_noise_subtract: r.t1_noise_subtract,
            symmetrize_homonuclear: r.symmetrize_homonuclear,
            baseline_f2: r.baseline_f2,
            baseline_f1: r.baseline_f1,
            group_delay_f2: r.group_delay_f2,
            fcor_f1: Some(r.fcor_f1),
            f1_lp_enabled: r.f1_lp_enabled,
            f1_lp_order: r.f1_lp_order,
            f1_lp_points: r.f1_lp_points,
        }
    }
}

impl From<&DspRecipe2DDto> for DspRecipe2D {
    fn from(dto: &DspRecipe2DDto) -> Self {
        Self {
            f2_apod: dto.f2_apod.into(),
            f1_apod: dto.f1_apod.into(),
            f2_zf_size: dto.f2_zf_size,
            f1_zf_size: dto.f1_zf_size,
            f1_linear_prediction_points: dto.f1_linear_prediction_points,
            f2_ph0_deg: dto.f2_ph0_deg,
            f2_ph1_deg: dto.f2_ph1_deg,
            f2_pivot_frac: dto.f2_pivot_frac,
            f1_ph0_deg: dto.f1_ph0_deg,
            f1_ph1_deg: dto.f1_ph1_deg,
            f1_pivot_frac: dto.f1_pivot_frac,
            magnitude_mode: dto.magnitude_mode,
            t1_noise_subtract: dto.t1_noise_subtract,
            symmetrize_homonuclear: dto.symmetrize_homonuclear,
            baseline_f2: dto.baseline_f2,
            baseline_f1: dto.baseline_f1,
            group_delay_f2: dto.group_delay_f2,
            fcor_f1: dto.fcor_f1.unwrap_or(0.5),
            f1_lp_enabled: dto.f1_lp_enabled,
            f1_lp_order: dto.f1_lp_order,
            f1_lp_points: dto.f1_lp_points,
            ..Self::default()
        }
    }
}

/// Partial 2D processing parameter patch matching `Process2DSpectrumRequest` in `client.ts`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Process2DSpectrumRequestDto {
    #[serde(default, alias = "spectrumId")]
    pub spectrum_id: Option<String>,
    #[serde(default, alias = "f2Apod")]
    pub f2_apod: Option<Apodization2DDto>,
    #[serde(default, alias = "f1Apod")]
    pub f1_apod: Option<Apodization2DDto>,
    #[serde(default, alias = "f2ZfSize")]
    pub f2_zf_size: Option<usize>,
    #[serde(default, alias = "f1ZfSize")]
    pub f1_zf_size: Option<usize>,
    #[serde(default, alias = "f1LinearPredictionPoints")]
    pub f1_linear_prediction_points: Option<usize>,
    #[serde(default, alias = "f2Ph0Deg")]
    pub f2_ph0_deg: Option<f64>,
    #[serde(default, alias = "f2Ph1Deg")]
    pub f2_ph1_deg: Option<f64>,
    #[serde(default, alias = "f2PivotFrac")]
    pub f2_pivot_frac: Option<f64>,
    #[serde(default, alias = "f1Ph0Deg")]
    pub f1_ph0_deg: Option<f64>,
    #[serde(default, alias = "f1Ph1Deg")]
    pub f1_ph1_deg: Option<f64>,
    #[serde(default, alias = "f1PivotFrac")]
    pub f1_pivot_frac: Option<f64>,
    #[serde(default, alias = "magnitudeMode")]
    pub magnitude_mode: Option<bool>,
    #[serde(default, alias = "t1NoiseSubtract")]
    pub t1_noise_subtract: Option<bool>,
    #[serde(default, alias = "symmetrizeHomonuclear")]
    pub symmetrize_homonuclear: Option<bool>,
    #[serde(default, alias = "baselineF2")]
    pub baseline_f2: Option<bool>,
    #[serde(default, alias = "baselineF1")]
    pub baseline_f1: Option<bool>,
    #[serde(default, alias = "groupDelayF2")]
    pub group_delay_f2: Option<f64>,
    #[serde(default, alias = "fcorF1")]
    pub fcor_f1: Option<f64>,
    #[serde(default, alias = "f1LpEnabled")]
    pub f1_lp_enabled: Option<bool>,
    #[serde(default, alias = "f1LpOrder")]
    pub f1_lp_order: Option<usize>,
    #[serde(default, alias = "f1LpPoints")]
    pub f1_lp_points: Option<usize>,
}

impl Process2DSpectrumRequestDto {
    /// Applies any explicitly supplied fields on top of an existing [`DspRecipe2D`].
    #[must_use]
    pub fn apply_to(&self, base: &DspRecipe2D) -> DspRecipe2D {
        DspRecipe2D {
            f2_apod: self.f2_apod.map(Into::into).unwrap_or(base.f2_apod),
            f1_apod: self.f1_apod.map(Into::into).unwrap_or(base.f1_apod),
            f2_zf_size: self.f2_zf_size.or(base.f2_zf_size),
            f1_zf_size: self.f1_zf_size.or(base.f1_zf_size),
            f1_linear_prediction_points: self
                .f1_linear_prediction_points
                .unwrap_or(base.f1_linear_prediction_points),
            f2_ph0_deg: self.f2_ph0_deg.unwrap_or(base.f2_ph0_deg),
            f2_ph1_deg: self.f2_ph1_deg.unwrap_or(base.f2_ph1_deg),
            f2_pivot_frac: self.f2_pivot_frac.unwrap_or(base.f2_pivot_frac),
            f1_ph0_deg: self.f1_ph0_deg.unwrap_or(base.f1_ph0_deg),
            f1_ph1_deg: self.f1_ph1_deg.unwrap_or(base.f1_ph1_deg),
            f1_pivot_frac: self.f1_pivot_frac.unwrap_or(base.f1_pivot_frac),
            magnitude_mode: self.magnitude_mode.unwrap_or(base.magnitude_mode),
            t1_noise_subtract: self.t1_noise_subtract.unwrap_or(base.t1_noise_subtract),
            symmetrize_homonuclear: self
                .symmetrize_homonuclear
                .unwrap_or(base.symmetrize_homonuclear),
            baseline_f2: self.baseline_f2.unwrap_or(base.baseline_f2),
            baseline_f1: self.baseline_f1.unwrap_or(base.baseline_f1),
            group_delay_f2: self.group_delay_f2.unwrap_or(base.group_delay_f2),
            fcor_f1: self.fcor_f1.unwrap_or(base.fcor_f1),
            f1_lp_enabled: self.f1_lp_enabled.unwrap_or(base.f1_lp_enabled),
            f1_lp_order: self.f1_lp_order.unwrap_or(base.f1_lp_order),
            f1_lp_points: self.f1_lp_points.unwrap_or(base.f1_lp_points),
            f1_phase_explicit: base.f1_phase_explicit
                || self.f1_ph0_deg.is_some()
                || self.f1_ph1_deg.is_some(),
            ..base.clone()
        }
    }
}

/// Docked F2 / F1 1D projection track matching `Projection1DTrack` in `Spectra2DCanvas.tsx`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Projection1DTrackDto {
    #[serde(rename = "ppmPoints")]
    pub ppm_points: Vec<f64>,
    pub intensities: Vec<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub label: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CrossPeak2DDto {
    pub id: String,
    pub f2_ppm: f64,
    pub f1_ppm: f64,
    pub intensity: f64,
    pub volume: f64,
    pub snr: f64,
    pub row_f1: usize,
    pub col_f2: usize,
    pub is_negative: bool,
    pub is_positive: bool,
    pub label: Option<String>,
    pub assigned: bool,
}

#[must_use]
pub fn adapt_cross_peak_2d(idx: usize, pk: &CrossPeak2D) -> CrossPeak2DDto {
    CrossPeak2DDto {
        id: format!("cp_{}", idx + 1),
        f2_ppm: pk.f2_ppm,
        f1_ppm: pk.f1_ppm,
        intensity: pk.intensity,
        volume: pk.volume,
        snr: pk.snr,
        row_f1: pk.row_f1,
        col_f2: pk.col_f2,
        is_negative: pk.intensity < 0.0,
        is_positive: pk.intensity >= 0.0,
        label: None,
        assigned: false,
    }
}

/// Loaded 2D spectrum summary matching `Spectrum2DLoadedDto` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Spectrum2DSummaryDto {
    pub id: String,
    pub loaded_path: String,
    pub name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub folder_name: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub title: Option<String>,
    pub experiment: String,
    pub vendor: String,
    pub f2_nucleus: String,
    pub f1_nucleus: String,
    pub f2_mhz: f64,
    pub f1_mhz: f64,
    pub pulprog: String,
    pub solvent: String,
    pub rows_f1: usize,
    pub cols_f2: usize,
    pub f2_min_ppm: f64,
    pub f2_max_ppm: f64,
    pub f1_min_ppm: f64,
    pub f1_max_ppm: f64,
    pub noise_sigma: f64,
    pub is_phase_edited: bool,
    pub base_level: f64,
    pub has_raw_fid: bool,
    pub mip_levels: usize,
    pub f2_projection: Option<Projection1DTrackDto>,
    pub f1_projection: Option<Projection1DTrackDto>,
    pub cross_peaks: Vec<CrossPeak2DDto>,
    pub recipe: DspRecipe2DDto,
    #[serde(default)]
    pub f1_lp_enabled: bool,
    #[serde(default)]
    pub f1_lp_order: usize,
    #[serde(default)]
    pub f1_lp_points: usize,
    pub warnings: Vec<String>,
    pub elapsed_ms: f64,
}

/// Discovered 1D or 2D NMR experiment returned by unified auto-detection scanning
/// (`EngineCore::scan_nmr_path`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DiscoveredNmrExperimentDto {
    pub id: String,
    pub path: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub archive_entry: Option<String>,
    pub folder_name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub expno: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub label: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub title: Option<String>,
    /// `"1d"` or `"2d"`.
    pub dimension: String,
    pub nucleus: String,
    pub experiment: String,
    pub sf_mhz: f64,
    pub spectrometer_mhz: f64,
    pub solvent: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pulprog: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub vendor: Option<String>,
}

/// Result of opening one or more auto-detected 1D/2D NMR experiments (`EngineCore::open_detected_nmr`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OpenDetectedNmrResultDto {
    pub ok: bool,
    pub opened_1d: Vec<SpectraLoadedDto>,
    pub opened_2d: Vec<Spectrum2DSummaryDto>,
    pub last_1d: Option<SpectraLoadedDto>,
    pub last_2d: Option<Spectrum2DSummaryDto>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub active_1d: Option<SpectraLoadedDto>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub active_2d: Option<Spectrum2DSummaryDto>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub active_dimension: Option<String>,
    pub errors: Vec<String>,
    pub message: String,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Render2DFrameRequestDto {
    #[serde(default, alias = "spectrumId")]
    pub spectrum_id: Option<String>,
    #[serde(default)]
    pub experiment: Option<String>,
    #[serde(default, alias = "baseLevel")]
    pub base_level: Option<f64>,
    #[serde(default, alias = "levelFactor")]
    pub level_factor: Option<f64>,
    #[serde(default, alias = "numLevels")]
    pub num_levels: Option<usize>,
    #[serde(default, alias = "includeNegative")]
    pub include_negative: Option<bool>,
    #[serde(default, alias = "f2MinPpm")]
    pub f2_min_ppm: Option<f64>,
    #[serde(default, alias = "f2MaxPpm")]
    pub f2_max_ppm: Option<f64>,
    #[serde(default, alias = "f1MinPpm")]
    pub f1_min_ppm: Option<f64>,
    #[serde(default, alias = "f1MaxPpm")]
    pub f1_max_ppm: Option<f64>,
    #[serde(default, alias = "maxSegments")]
    pub max_segments: Option<usize>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct ContourStats2DDto {
    pub mip_level: usize,
    pub decimation_f1: usize,
    pub decimation_f2: usize,
    pub visible_nodes_f1: usize,
    pub visible_nodes_f2: usize,
    pub tiles_in_view: usize,
    pub tiles_skipped: usize,
    pub levels_dropped: usize,
    pub truncated: bool,
}

impl From<ContourStats2D> for ContourStats2DDto {
    fn from(s: ContourStats2D) -> Self {
        Self {
            mip_level: s.mip_level,
            decimation_f1: s.decimation_f1,
            decimation_f2: s.decimation_f2,
            visible_nodes_f1: s.visible_nodes_f1,
            visible_nodes_f2: s.visible_nodes_f2,
            tiles_in_view: s.tiles_in_view,
            tiles_skipped: s.tiles_skipped,
            levels_dropped: s.levels_dropped,
            truncated: s.truncated,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Nmr2FrameResponseDto {
    pub dataset_id: String,
    pub nmr2_base64: String,
    pub byte_length: usize,
    pub level_count: usize,
    pub total_segments: usize,
    pub has_negative: bool,
    pub f2_min_ppm: f32,
    pub f2_max_ppm: f32,
    pub f1_min_ppm: f32,
    pub f1_max_ppm: f32,
    pub base_level: f64,
    pub mip_level: usize,
    pub stats: ContourStats2DDto,
    pub elapsed_ms: f64,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Pick2DPeaksRequestDto {
    #[serde(default, alias = "spectrumId")]
    pub spectrum_id: Option<String>,
    #[serde(
        default,
        alias = "noise_sigma_override",
        alias = "noiseSigma",
        alias = "noiseSigmaOverride"
    )]
    pub noise_sigma: Option<f64>,
    #[serde(default, alias = "minSnr")]
    pub min_snr: Option<f64>,
    #[serde(default, alias = "includeNegative")]
    pub include_negative: Option<bool>,
    #[serde(default, alias = "excludeDiagonalPpm")]
    pub exclude_diagonal_ppm: Option<f64>,
    #[serde(default, alias = "maxPeaks")]
    pub max_peaks: Option<usize>,
}

/// Response for `nmr_pick_2d_peaks` matching `Pick2DPeaksResult` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Pick2DPeaksResultDto {
    pub experiment: String,
    pub peaks: Vec<CrossPeak2DDto>,
    pub positive_count: usize,
    pub negative_count: usize,
    pub elapsed_ms: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ProtonSignalObs1DDto {
    pub id: String,
    pub ppm: f64,
    #[serde(default, alias = "integralH")]
    pub integral_h: Option<f64>,
    #[serde(default)]
    pub multiplicity: Option<String>,
}

impl From<&ProtonSignalObs1DDto> for ProtonSignalObs1D {
    fn from(d: &ProtonSignalObs1DDto) -> Self {
        Self {
            id: d.id.clone(),
            ppm: d.ppm,
            integral_h: d.integral_h,
            multiplicity: d.multiplicity.clone(),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CarbonSignalObs1DDto {
    pub id: String,
    pub ppm: f64,
    #[serde(default, alias = "hCountHint")]
    pub h_count_hint: Option<u8>,
    #[serde(default, alias = "isCh2")]
    pub is_ch2: Option<bool>,
}

impl From<&CarbonSignalObs1DDto> for CarbonSignalObs1D {
    fn from(d: &CarbonSignalObs1DDto) -> Self {
        Self {
            id: d.id.clone(),
            ppm: d.ppm,
            h_count_hint: d.h_count_hint,
            is_ch2: d.is_ch2,
        }
    }
}

/// Accepts either the canonical `client.ts` tagged object (`{ type: "hsqc", is_ch2: true }`)
/// or a plain string label (`"hsqc"` / `"cosy"` / `"hmbc"` / `"noesy"` / `"roesy"`).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum CrossPeakKindInputDto {
    Structured(Experiment2DKind),
    Label(String),
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CrossPeakObs2DDto {
    pub id: String,
    pub kind: CrossPeakKindInputDto,
    #[serde(alias = "f2Ppm")]
    pub f2_ppm: f64,
    #[serde(alias = "f1Ppm")]
    pub f1_ppm: f64,
    #[serde(default = "default_one_f64")]
    pub intensity: f64,
    #[serde(default, alias = "isNegative")]
    pub is_negative: bool,
    #[serde(default, alias = "isCh2")]
    pub is_ch2: Option<bool>,
    #[serde(default, alias = "noeIntensityClass")]
    pub noe_intensity_class: Option<String>,
}

const fn default_one_f64() -> f64 {
    1.0
}

pub fn parse_experiment_2d_kind(
    raw: &str,
    is_ch2: Option<bool>,
    noe_class: Option<&str>,
) -> Result<Experiment2DKind, String> {
    let parse_noe = |c: Option<&str>| match c
        .unwrap_or("medium")
        .trim()
        .to_ascii_lowercase()
        .as_str()
    {
        "strong" => AssignNoeIntensityClass::Strong,
        "weak" => AssignNoeIntensityClass::Weak,
        _ => AssignNoeIntensityClass::Medium,
    };
    match raw.trim().to_ascii_lowercase().as_str() {
        "hsqc" | "hmqc" | "multiplicityeditedhsqc" | "multiplicity_edited_hsqc" => {
            Ok(Experiment2DKind::Hsqc { is_ch2 })
        }
        "cosy" | "dqf-cosy" | "dqf_cosy" => Ok(Experiment2DKind::Cosy),
        "hmbc" => Ok(Experiment2DKind::Hmbc),
        "noesy" => Ok(Experiment2DKind::Noesy {
            intensity_class: parse_noe(noe_class),
        }),
        "roesy" => Ok(Experiment2DKind::Roesy {
            intensity_class: parse_noe(noe_class),
        }),
        other => Err(format!(
            "unsupported 2D assignment experiment kind `{other}` (expected hsqc, cosy, hmbc, noesy, roesy)"
        )),
    }
}

impl TryFrom<&CrossPeakObs2DDto> for CrossPeakObs2D {
    type Error = String;

    fn try_from(d: &CrossPeakObs2DDto) -> Result<Self, Self::Error> {
        let kind = match &d.kind {
            CrossPeakKindInputDto::Structured(k) => *k,
            CrossPeakKindInputDto::Label(s) => {
                parse_experiment_2d_kind(s, d.is_ch2, d.noe_intensity_class.as_deref())?
            }
        };
        Ok(Self {
            id: d.id.clone(),
            kind,
            f2_ppm: d.f2_ppm,
            f1_ppm: d.f1_ppm,
            intensity: d.intensity,
            is_negative: d.is_negative,
        })
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NoeDistance3DDto {
    #[serde(alias = "atomA")]
    pub atom_a: u64,
    #[serde(alias = "atomB")]
    pub atom_b: u64,
    #[serde(alias = "effectiveDistAngstrom")]
    pub effective_dist_angstrom: f64,
}

impl From<&NoeDistance3DDto> for NoeDistance3D {
    fn from(d: &NoeDistance3DDto) -> Self {
        Self {
            atom_a: d.atom_a,
            atom_b: d.atom_b,
            effective_dist_angstrom: d.effective_dist_angstrom,
        }
    }
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct AutoAssign2DRequestDto {
    #[serde(default, alias = "compoundId")]
    pub compound_id: Option<String>,
    #[serde(default, alias = "proton1d")]
    pub proton_1d: Option<Vec<ProtonSignalObs1DDto>>,
    #[serde(default, alias = "carbon1d")]
    pub carbon_1d: Option<Vec<CarbonSignalObs1DDto>>,
    #[serde(default, alias = "crossPeaks2d")]
    pub cross_peaks_2d: Option<Vec<CrossPeakObs2DDto>>,
    #[serde(default, alias = "noeDistances3d")]
    pub noe_distances_3d: Option<Vec<NoeDistance3DDto>>,
    #[serde(default, alias = "hsqcMultiplicityEdited")]
    pub hsqc_multiplicity_edited: Option<bool>,
    #[serde(default, alias = "experimentKindOverride")]
    pub experiment_kind_override: Option<String>,
}

/// Joint 1D+2D assignment report matching `JointAssignmentReportDto` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct JointAssignmentReportDto {
    pub atom_assignments: Vec<JointAtomAssignment>,
    pub satisfied_correlations: Vec<CorrelationEvidence>,
    pub contradictions: Vec<CorrelationContradiction>,
    pub overall_score: f64,
    pub consistency_verdict: String,
    pub elapsed_ms: f64,
}

#[must_use]
pub fn adapt_joint_assignment_report(
    report: JointAssignmentReport,
    elapsed_ms: f64,
) -> JointAssignmentReportDto {
    JointAssignmentReportDto {
        atom_assignments: report.atom_assignments,
        satisfied_correlations: report.satisfied_correlations,
        contradictions: report.contradictions,
        overall_score: report.overall_score,
        consistency_verdict: report.consistency_verdict,
        elapsed_ms,
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Export2DFigureRequestDto {
    /// `"svg"` or `"pdf"`.
    pub format: String,
    /// Optional output path; when omitted or empty, renders in-memory and returns `svg`/`bytes_base64`.
    #[serde(default, alias = "output_path", alias = "outputPath")]
    pub path: Option<String>,
    #[serde(default)]
    pub title: Option<String>,
    #[serde(default)]
    pub experiment: Option<String>,
    #[serde(default, alias = "transparentBg")]
    pub transparent_bg: Option<bool>,
    #[serde(default, alias = "widthPt")]
    pub width_pt: Option<f64>,
    #[serde(default, alias = "heightPt")]
    pub height_pt: Option<f64>,
    #[serde(
        default,
        alias = "positive_color_hex",
        alias = "positiveColor",
        alias = "positiveColorHex"
    )]
    pub positive_color: Option<String>,
    #[serde(
        default,
        alias = "negative_color_hex",
        alias = "negativeColor",
        alias = "negativeColorHex"
    )]
    pub negative_color: Option<String>,
    /// Weak levels pale and strong ones deep.
    #[serde(default)]
    pub gradient: Option<bool>,
    #[serde(default, alias = "baseLevel")]
    pub base_level: Option<f64>,
    #[serde(default, alias = "levelFactor")]
    pub level_factor: Option<f64>,
    #[serde(default, alias = "numLevels")]
    pub num_levels: Option<usize>,
    #[serde(default, alias = "includeNegative")]
    pub include_negative: Option<bool>,
    #[serde(default, alias = "f2MinPpm")]
    pub f2_min_ppm: Option<f64>,
    #[serde(default, alias = "f2MaxPpm")]
    pub f2_max_ppm: Option<f64>,
    #[serde(default, alias = "f1MinPpm")]
    pub f1_min_ppm: Option<f64>,
    #[serde(default, alias = "f1MaxPpm")]
    pub f1_max_ppm: Option<f64>,
    #[serde(default, alias = "includeProjections")]
    pub include_projections: Option<bool>,
    #[serde(
        default,
        alias = "include_cross_peaks",
        alias = "includeCrossPeaks",
        alias = "includeCrossPeakLabels"
    )]
    pub include_cross_peak_labels: Option<bool>,
}

/// Response for `nmr_export_2d_figure` matching `Export2DFigureResult` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Export2DFigureResultDto {
    pub ok: bool,
    pub message: String,
    pub path: Option<String>,
    pub format: String,
    pub svg: Option<String>,
    pub bytes_base64: Option<String>,
    pub bytes_written: usize,
    pub elapsed_ms: f64,
}

/// Normalizes a `spectra_io` [`Experiment2DType`] to the `Nmr2DExperiment` UI union
/// (`"COSY" | "HSQC" | "HMBC" | "NOESY" | "ROESY" | "TOCSY" | "DOSY"`).
#[must_use]
pub fn experiment_2d_type_label(ty: Experiment2DType) -> &'static str {
    match ty {
        Experiment2DType::COSY => "COSY",
        Experiment2DType::HSQC | Experiment2DType::MultiplicityEditedHSQC => "HSQC",
        Experiment2DType::HMBC => "HMBC",
        Experiment2DType::NOESY => "NOESY",
        Experiment2DType::ROESY => "ROESY",
        Experiment2DType::TOCSY => "TOCSY",
        Experiment2DType::DOSY | Experiment2DType::Pseudo2D => "DOSY",
        Experiment2DType::Unknown2D => "HSQC",
    }
}

#[must_use]
pub fn parse_render_experiment_2d(raw: &str) -> Spectrum2DExperiment {
    match raw.trim().to_ascii_uppercase().as_str() {
        "COSY" => Spectrum2DExperiment::Cosy,
        "HMBC" => Spectrum2DExperiment::Hmbc,
        "NOESY" => Spectrum2DExperiment::Noesy,
        "ROESY" => Spectrum2DExperiment::Roesy,
        "TOCSY" => Spectrum2DExperiment::Tocsy,
        "DOSY" => Spectrum2DExperiment::Dosy,
        _ => Spectrum2DExperiment::Hsqc,
    }
}

// =============================================================================
// 2. 1D Advanced NMR & Batch DTOs
// =============================================================================

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DeconvRegionRequestDto {
    #[serde(default, alias = "ppmAxis")]
    pub ppm_axis: Option<Vec<f64>>,
    #[serde(default)]
    pub spectrum: Option<Vec<f64>>,
    #[serde(alias = "ppmHigh", alias = "region_high_ppm", alias = "regionHighPpm")]
    pub ppm_high: f64,
    #[serde(alias = "ppmLow", alias = "region_low_ppm", alias = "regionLowPpm")]
    pub ppm_low: f64,
    /// `"lorentzian"`, `"gaussian"`, or `"pseudo_voigt"` (default).
    #[serde(default)]
    pub model: Option<String>,
    #[serde(default, alias = "maxPeaks")]
    pub max_peaks: Option<usize>,
    #[serde(default, alias = "minSnr")]
    pub min_snr: Option<f64>,
    #[serde(default, alias = "maxIterations")]
    pub max_iterations: Option<usize>,
    #[serde(default, alias = "sfo1Mhz")]
    pub sfo1_mhz: Option<f64>,
    #[serde(default, alias = "subtractWindows")]
    pub subtract_windows: Option<Vec<[f64; 2]>>,
}

pub fn parse_line_shape_model(raw: Option<&str>) -> Result<LineShapeModel, String> {
    match raw
        .unwrap_or("pseudo_voigt")
        .trim()
        .to_ascii_lowercase()
        .as_str()
    {
        "" | "pseudo_voigt" | "pseudovoigt" | "voigt" => Ok(LineShapeModel::PseudoVoigt),
        "lorentzian" => Ok(LineShapeModel::Lorentzian),
        "gaussian" => Ok(LineShapeModel::Gaussian),
        other => Err(format!(
            "unsupported deconvolution line shape `{other}` (expected lorentzian, gaussian, pseudo_voigt)"
        )),
    }
}

/// Response for `nmr_deconvolve_region` matching `DeconvResultDto` in `client.ts` and plugin/WASM.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DeconvResultDto {
    pub components: Vec<DeconvPeak>,
    pub ppm_axis: Vec<f64>,
    pub fitted_curve: Vec<f64>,
    pub residual: Vec<f64>,
    pub residual_rms: f64,
    pub r_squared: f64,
    pub iterations: usize,
    pub converged: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub subtraction: Option<DeconvSubtractionResult>,
    pub elapsed_ms: f64,
}

#[must_use]
pub fn adapt_deconv_result(
    res: DeconvResult,
    ppm_axis: Vec<f64>,
    subtraction: Option<DeconvSubtractionResult>,
    elapsed_ms: f64,
) -> DeconvResultDto {
    DeconvResultDto {
        components: res.components,
        ppm_axis,
        fitted_curve: res.fitted_curve,
        residual: res.residual,
        residual_rms: res.residual_rms,
        r_squared: res.r_squared,
        iterations: res.iterations,
        converged: res.converged,
        subtraction,
        elapsed_ms,
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Peak1DInputDto {
    pub ppm: f64,
    pub intensity: f64,
    #[serde(default)]
    pub snr: Option<f64>,
    #[serde(default)]
    pub index: Option<usize>,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct DetectImpuritiesRequestDto {
    /// Optional explicit peak list; when omitted, picks peaks from the active 1D spectrum.
    #[serde(default)]
    pub peaks: Option<Vec<Peak1DInputDto>>,
    /// Solvent name (e.g. `"CDCl3"`, `"DMSO-d6"`); defaults to active 1D solvent or `"CDCl3"`.
    #[serde(default)]
    pub solvent: Option<String>,
    /// Nucleus (`"1H"` or `"13C"`); defaults to active 1D nucleus or `"1H"`.
    #[serde(default)]
    pub nucleus: Option<String>,
    /// Matching tolerance in ppm (defaults to `0.05` for `1H` and `0.50` for `13C`).
    #[serde(default, alias = "tolerancePpm")]
    pub tolerance_ppm: Option<f64>,
    /// Optional minimum confirmation confidence filter in `[0.0, 1.0]`.
    #[serde(default, alias = "minConfidence")]
    pub min_confidence: Option<f64>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ImpurityMatchDto {
    pub compound: String,
    pub short_name: String,
    pub solvent: String,
    pub nucleus: String,
    pub matched_peaks: Vec<MatchedImpurityPeak>,
    pub matched_signal_count: usize,
    pub expected_signal_count: usize,
    pub coverage: f64,
    pub mean_abs_delta_ppm: f64,
    pub confidence: f64,
    pub multi_signal_confirmed: bool,
}

/// Response for `nmr_detect_impurities` matching `DetectNmrImpuritiesResult` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DetectImpuritiesResultDto {
    pub solvent: String,
    pub nucleus: String,
    pub matches: Vec<ImpurityMatchDto>,
    pub exclusion_windows: Vec<[f64; 2]>,
    pub elapsed_ms: f64,
}

#[must_use]
pub fn solvent_canonical_label(s: nmr_dsp::Solvent) -> &'static str {
    match s {
        nmr_dsp::Solvent::CdCl3 => "CDCl3",
        nmr_dsp::Solvent::DmsoD6 => "DMSO-d6",
        nmr_dsp::Solvent::Cd3Od => "CD3OD",
        nmr_dsp::Solvent::D2O => "D2O",
        nmr_dsp::Solvent::AcetoneD6 => "Acetone-d6",
        nmr_dsp::Solvent::C6D6 => "C6D6",
        nmr_dsp::Solvent::Cd2Cl2 => "CD2Cl2",
        nmr_dsp::Solvent::Cd3Cn => "CD3CN",
        nmr_dsp::Solvent::ThfD8 => "THF-d8",
        nmr_dsp::Solvent::DmfD7 => "DMF-d7",
        nmr_dsp::Solvent::TolueneD8 => "Toluene-d8",
        nmr_dsp::Solvent::PyridineD5 => "Pyridine-d5",
    }
}

#[must_use]
pub fn adapt_impurity_match(m: &ImpurityMatch) -> ImpurityMatchDto {
    ImpurityMatchDto {
        compound: m.compound.clone(),
        short_name: m.short_name.clone(),
        solvent: solvent_canonical_label(m.solvent).to_owned(),
        nucleus: m.nucleus.clone(),
        matched_peaks: m.matched_peaks.clone(),
        matched_signal_count: m.matched_signal_count,
        expected_signal_count: m.expected_signal_count,
        coverage: m.coverage,
        mean_abs_delta_ppm: m.mean_abs_delta_ppm,
        confidence: m.confidence,
        multi_signal_confirmed: m.multi_signal_confirmed,
    }
}

/// Request for `nmr_compute_qnmr` matching `ComputeQnmrRequest` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct QnmrRequestDto {
    pub mode: QnmrMode,
    pub analyte: QnmrAnalyteInput,
    #[serde(default, alias = "d1S")]
    pub d1_s: Option<f64>,
    #[serde(default, alias = "aqS")]
    pub aq_s: Option<f64>,
    #[serde(default, alias = "estimatedT1S")]
    pub estimated_t1_s: Option<f64>,
    #[serde(default, alias = "flipAngleDeg")]
    pub flip_angle_deg: Option<f64>,
}

/// Request for `nmr_fit_pseudo2d` matching `FitPseudo2DRequest` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Pseudo2DRequestDto {
    T1 {
        #[serde(alias = "delaysS")]
        delays_s: Vec<f64>,
        intensities: Vec<f64>,
    },
    T2 {
        #[serde(alias = "echoTimesS")]
        echo_times_s: Vec<f64>,
        intensities: Vec<f64>,
    },
    Dosy {
        #[serde(alias = "gradStrengthsTPerM")]
        grad_strengths_t_per_m: Vec<f64>,
        intensities: Vec<f64>,
        params: DosyParams,
    },
    Kinetics {
        #[serde(alias = "timesS")]
        times_s: Vec<f64>,
        #[serde(alias = "reactantAreas")]
        reactant_areas: Vec<f64>,
        #[serde(alias = "productAreas")]
        product_areas: Vec<f64>,
    },
}

pub fn parse_dosy_nucleus(raw: &str) -> Result<DosyNucleus, String> {
    match raw.trim().to_ascii_uppercase().as_str() {
        "1H" | "H1" | "H" | "PROTON" => Ok(DosyNucleus::H1),
        "19F" | "F19" | "F" | "FLUORINE" => Ok(DosyNucleus::F19),
        other => Err(format!(
            "unsupported DOSY nucleus `{other}` (expected \"1H\" or \"19F\")"
        )),
    }
}

/// Response for `nmr_fit_pseudo2d` matching `FitPseudo2DResult` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Pseudo2DResultDto {
    T1(T1FitResult),
    T2(T2FitResult),
    Dosy(DosyFitResult),
    Kinetics(KineticsFitResult),
}

impl From<T1FitResult> for Pseudo2DResultDto {
    fn from(r: T1FitResult) -> Self {
        Self::T1(r)
    }
}

impl From<T2FitResult> for Pseudo2DResultDto {
    fn from(r: T2FitResult) -> Self {
        Self::T2(r)
    }
}

impl From<DosyFitResult> for Pseudo2DResultDto {
    fn from(r: DosyFitResult) -> Self {
        Self::Dosy(r)
    }
}

impl From<KineticsFitResult> for Pseudo2DResultDto {
    fn from(r: KineticsFitResult) -> Self {
        Self::Kinetics(r)
    }
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct BatchNmrRequestDto {
    #[serde(alias = "rootFolder")]
    pub root_folder: String,
    #[serde(default, alias = "autoPhaseAndBaseline")]
    pub auto_phase_and_baseline: Option<bool>,
    #[serde(default, alias = "autoReferenceSolvent")]
    pub auto_reference_solvent: Option<bool>,
    #[serde(
        default,
        alias = "detect_impurities",
        alias = "detectImpurities",
        alias = "screenFulmerImpurities"
    )]
    pub screen_fulmer_impurities: Option<bool>,
    #[serde(default, alias = "autoLink2dCorrelations")]
    pub auto_link_2d_correlations: Option<bool>,
    #[serde(default, alias = "dryRun")]
    pub dry_run: bool,
    #[serde(default, alias = "sampleIds")]
    pub sample_ids: Option<Vec<String>>,
    #[serde(default, alias = "experimentIds")]
    pub experiment_ids: Option<Vec<String>>,
    #[serde(default, alias = "compoundAssignments")]
    pub compound_assignments: Option<BTreeMap<String, String>>,
    #[serde(default, alias = "maxFolders")]
    pub max_folders: Option<usize>,
    #[serde(default, alias = "impurityTolerancePpm")]
    pub impurity_tolerance_ppm: Option<f64>,
    #[serde(default, alias = "maxPeaksPerSpectrum")]
    pub max_peaks_per_spectrum: Option<usize>,
    #[serde(default, alias = "defaultSolvent")]
    pub default_solvent: Option<String>,
}

/// Matches `BatchNmrExperiment` in `BatchNmrModal.tsx`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct BatchNmrExperimentDto {
    pub id: String,
    pub kind: String,
    pub expno: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pulse_program: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub path: Option<String>,
    pub enabled: bool,
}

/// Matches `FulmerImpurityHit` in `BatchNmrModal.tsx`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct FulmerImpurityHitDto {
    pub name: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub percent_label: Option<String>,
    pub shifts_ppm: Vec<f64>,
    pub severity: String,
}

/// Matches `BatchNmrSampleGroup` in `BatchNmrModal.tsx`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct BatchNmrSampleGroupDto {
    pub id: String,
    pub sample_code: String,
    pub folder_path: String,
    pub solvent: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub frequency_mhz: Option<f64>,
    pub experiments: Vec<BatchNmrExperimentDto>,
    pub matched_compound_id: Option<String>,
    pub match_confidence: Option<f64>,
    pub match_source: String,
    pub impurities: Vec<FulmerImpurityHitDto>,
    pub status: String,
    pub selected: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct BatchPeakDto {
    pub ppm: f64,
    pub intensity: f64,
    pub snr: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BatchNmrItemDto {
    pub id: String,
    pub name: String,
    pub relative_path: String,
    pub vendor: String,
    pub nucleus: String,
    pub spectrometer_mhz: f64,
    pub solvent: Option<String>,
    pub pulse_program: Option<String>,
    pub num_points: usize,
    pub ppm_min: f64,
    pub ppm_max: f64,
    pub top_peaks: Vec<BatchPeakDto>,
    pub impurities: Vec<ImpurityMatchDto>,
    pub status: String,
    pub error: Option<String>,
}

/// Response for `nmr_batch_process_folder` matching `BatchProcessNmrFolderResult` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BatchNmrSummaryDto {
    pub ok: bool,
    pub root_folder: String,
    pub samples: Vec<BatchNmrSampleGroupDto>,
    pub imported_samples: usize,
    pub imported_experiments: usize,
    pub matched_compounds: usize,
    pub impurities_flagged: usize,
    pub scanned_count: usize,
    pub processed_count: usize,
    pub failed_count: usize,
    pub truncated_at_limit: bool,
    pub items: Vec<BatchNmrItemDto>,
    pub elapsed_ms: f64,
    pub message: String,
}

// =============================================================================
// 3. LC-MS / HRMS `.mzML` DTOs
// =============================================================================

/// UV-DAD / PDA chromatogram trace matching `UvDadTraceDto` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct UvDadTraceDto {
    pub id: String,
    pub wavelength_nm: Option<f64>,
    pub rt_min: Vec<f64>,
    pub absorbance_mau: Vec<f64>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub peaks: Vec<ChromatogramPeak>,
}

/// Chiral HPLC/SFC `%ee` summary matching `ChiralEeSummaryDto` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ChiralEeSummaryDto {
    pub major_rt_min: f64,
    pub minor_rt_min: f64,
    pub major_area_pct: f64,
    pub minor_area_pct: f64,
    pub ee_pct: f64,
    pub er_label: String,
}

/// Response for `ms_load_mzml` matching `MzmlRunSummaryDto` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MzmlSummaryDto {
    pub id: String,
    pub loaded_path: String,
    pub name: String,
    pub sha256: String,
    pub spectrum_count: usize,
    pub ms1_count: usize,
    pub ms2_count: usize,
    pub polarity: Polarity,
    pub rt_min_start: f64,
    pub rt_min_end: f64,
    pub mz_min: f64,
    pub mz_max: f64,
    pub tic: ChromatogramTrace,
    pub bpc: ChromatogramTrace,
    pub apex_spectrum: MsSpectrum,
    #[serde(default)]
    pub ms_numpress_decoded: bool,
    #[serde(default)]
    pub streaming_indexed: bool,
    #[serde(default)]
    pub pda_available: bool,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub uv_dad_traces: Vec<UvDadTraceDto>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub chiral_ee: Option<ChiralEeSummaryDto>,
    pub elapsed_ms: f64,
}

/// Request for `ms_extract_eic` matching `ExtractEicRequest` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ExtractEicRequestDto {
    #[serde(alias = "targetMz")]
    pub target_mz: f64,
    #[serde(default, alias = "tolerancePpm")]
    pub tolerance_ppm: Option<f64>,
    #[serde(default, alias = "toleranceDa")]
    pub tolerance_da: Option<f64>,
    #[serde(default, alias = "msLevel")]
    pub ms_level: Option<u8>,
    #[serde(default)]
    pub polarity: Option<Polarity>,
}

/// Response for `ms_extract_eic` matching `ExtractEicResultDto` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ExtractEicResultDto {
    pub trace: ChromatogramTrace,
    pub main_peak: Option<ChromatogramPeak>,
    pub target_mz: f64,
    pub tolerance_ppm: Option<f64>,
    pub tolerance_da: Option<f64>,
    pub elapsed_ms: f64,
}

/// Accepts either `[mz, relative_intensity]` tuple (canonical `client.ts`) or `{ mz, relative_intensity }`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum TheoreticalPeakInputDto {
    Tuple(f64, f64),
    Object {
        mz: f64,
        #[serde(alias = "relativeIntensity")]
        relative_intensity: f64,
    },
}

impl TheoreticalPeakInputDto {
    #[must_use]
    pub const fn as_pair(self) -> (f64, f64) {
        match self {
            Self::Tuple(mz, rel) | Self::Object { mz, relative_intensity: rel } => (mz, rel),
        }
    }
}

/// Request for `ms_match_hrms_envelope` matching `MatchHrmsEnvelopeRequest` in `client.ts`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct MatchHrmsRequestDto {
    #[serde(default)]
    pub formula: Option<String>,
    #[serde(default)]
    pub adduct: Option<String>,
    #[serde(default, alias = "theoreticalPeaks")]
    pub theoretical_peaks: Option<Vec<TheoreticalPeakInputDto>>,
    #[serde(default, alias = "tolerancePpm")]
    pub tolerance_ppm: Option<f64>,
    #[serde(default, alias = "rtMin")]
    pub rt_min: Option<f64>,
    #[serde(default, alias = "rtWindow")]
    pub rt_window: Option<[f64; 2]>,
    #[serde(
        default,
        alias = "spectrum_index",
        alias = "spectrumIndex",
        alias = "scanIndex"
    )]
    pub scan_index: Option<usize>,
}

/// Response for `ms_match_hrms_envelope` matching `HrmsMatchReportDto` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HrmsMatchReportDto {
    pub tolerance_ppm: f64,
    pub monoisotopic_error_ppm: Option<f64>,
    pub mean_abs_error_ppm: Option<f64>,
    pub max_abs_error_ppm: Option<f64>,
    pub isotope_cosine: f64,
    pub matched_peaks: usize,
    pub total_peaks: usize,
    pub peak_matches: Vec<IsotopePeakMatch>,
    pub passed: bool,
    pub summary: String,
    pub formula: Option<String>,
    pub adduct: Option<String>,
    pub spectrum_id: String,
    pub retention_time_min: f64,
    pub elapsed_ms: f64,
}

#[must_use]
pub fn adapt_hrms_match_report(
    spectrum_id: String,
    retention_time_min: f64,
    formula: Option<String>,
    adduct: Option<String>,
    report: HrmsMatchReport,
    elapsed_ms: f64,
) -> HrmsMatchReportDto {
    HrmsMatchReportDto {
        tolerance_ppm: report.tolerance_ppm,
        monoisotopic_error_ppm: report.monoisotopic_error_ppm,
        mean_abs_error_ppm: report.mean_abs_error_ppm,
        max_abs_error_ppm: report.max_abs_error_ppm,
        isotope_cosine: report.isotope_cosine,
        matched_peaks: report.matched_peaks,
        total_peaks: report.total_peaks,
        peak_matches: report.peak_matches,
        passed: report.passed,
        summary: report.summary,
        formula,
        adduct,
        spectrum_id,
        retention_time_min,
        elapsed_ms,
    }
}

// =============================================================================
// 4. 3D Conformers, Biopolymers, Mechanisms, TLC & Publishing DTOs
// =============================================================================

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct EtkdgEnsembleRequestDto {
    #[serde(default)]
    pub smiles: Option<String>,
    #[serde(default, alias = "maxConfs")]
    pub max_confs: Option<usize>,
    #[serde(default)]
    pub seed: Option<u32>,
    #[serde(default, alias = "temperatureK")]
    pub temperature_k: Option<f64>,
    #[serde(default, alias = "computeNoeDistances")]
    pub compute_noe_distances: Option<bool>,
    #[serde(default, alias = "noeCutoffAngstrom")]
    pub noe_cutoff_angstrom: Option<f64>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Atom3DCoordDto {
    pub index: usize,
    #[serde(alias = "atomicNum")]
    pub atomic_num: u8,
    pub symbol: String,
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl From<&Atom3DCoord> for Atom3DCoordDto {
    fn from(a: &Atom3DCoord) -> Self {
        Self {
            index: a.index,
            atomic_num: a.atomic_num,
            symbol: a.symbol.clone(),
            x: a.x,
            y: a.y,
            z: a.z,
        }
    }
}

impl From<&Atom3DCoordDto> for Atom3DCoord {
    fn from(a: &Atom3DCoordDto) -> Self {
        Self {
            index: a.index,
            atomic_num: a.atomic_num,
            symbol: a.symbol.clone(),
            x: a.x,
            y: a.y,
            z: a.z,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct Bond3DEdgeDto {
    #[serde(alias = "beginIdx")]
    pub begin_idx: usize,
    #[serde(alias = "endIdx")]
    pub end_idx: usize,
    pub order: u8,
}

impl From<&Bond3DEdge> for Bond3DEdgeDto {
    fn from(b: &Bond3DEdge) -> Self {
        Self {
            begin_idx: b.begin_idx,
            end_idx: b.end_idx,
            order: b.order,
        }
    }
}

impl From<&Bond3DEdgeDto> for Bond3DEdge {
    fn from(b: &Bond3DEdgeDto) -> Self {
        Self {
            begin_idx: b.begin_idx,
            end_idx: b.end_idx,
            order: b.order,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Conformer3DEntryDto {
    #[serde(alias = "energyKcal")]
    pub energy_kcal: f64,
    #[serde(alias = "relEnergyKcal")]
    pub rel_energy_kcal: f64,
    #[serde(alias = "boltzmannWeight")]
    pub boltzmann_weight: f64,
    #[serde(alias = "forceField")]
    pub force_field: String,
    pub atoms: Vec<Atom3DCoordDto>,
    pub bonds: Vec<Bond3DEdgeDto>,
}

impl From<&Conformer3DEntry> for Conformer3DEntryDto {
    fn from(c: &Conformer3DEntry) -> Self {
        Self {
            energy_kcal: c.energy_kcal,
            rel_energy_kcal: c.rel_energy_kcal,
            boltzmann_weight: c.boltzmann_weight,
            force_field: c.force_field.clone(),
            atoms: c.atoms.iter().map(Into::into).collect(),
            bonds: c.bonds.iter().map(Into::into).collect(),
        }
    }
}

impl From<&Conformer3DEntryDto> for Conformer3DEntry {
    fn from(c: &Conformer3DEntryDto) -> Self {
        Self {
            energy_kcal: c.energy_kcal,
            rel_energy_kcal: c.rel_energy_kcal,
            boltzmann_weight: c.boltzmann_weight,
            force_field: c.force_field.clone(),
            atoms: c.atoms.iter().map(Into::into).collect(),
            bonds: c.bonds.iter().map(Into::into).collect(),
        }
    }
}

#[must_use]
pub fn rdkit_noe_class_str(cls: RdkitNoeIntensityClass) -> &'static str {
    match cls {
        RdkitNoeIntensityClass::Strong => "strong",
        RdkitNoeIntensityClass::Medium => "medium",
        RdkitNoeIntensityClass::Weak => "weak",
        RdkitNoeIntensityClass::VeryWeak => "very_weak",
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct InterprotonNoeDistanceDto {
    pub atom_i: usize,
    pub atom_j: usize,
    pub heavy_parent_i: Option<usize>,
    pub heavy_parent_j: Option<usize>,
    pub r_eff_angstrom: f64,
    pub min_distance_angstrom: f64,
    pub max_distance_angstrom: f64,
    pub relative_intensity: f64,
    pub intensity_class: String,
    pub bond_separation: Option<usize>,
}

impl From<InterprotonNoeDistance> for InterprotonNoeDistanceDto {
    fn from(d: InterprotonNoeDistance) -> Self {
        Self {
            atom_i: d.atom_i,
            atom_j: d.atom_j,
            heavy_parent_i: d.heavy_parent_i,
            heavy_parent_j: d.heavy_parent_j,
            r_eff_angstrom: d.r_eff_angstrom,
            min_distance_angstrom: d.min_distance_angstrom,
            max_distance_angstrom: d.max_distance_angstrom,
            relative_intensity: d.relative_intensity,
            intensity_class: rdkit_noe_class_str(d.intensity_class).to_owned(),
            bond_separation: d.bond_separation,
        }
    }
}

/// Response for `chem_generate_etkdg_ensemble` matching `ConformerEnsembleDto` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ConformerEnsembleDto {
    pub smiles: String,
    pub method: String,
    pub temperature_k: f64,
    pub conformers: Vec<Conformer3DEntryDto>,
    pub noe_distances: Vec<InterprotonNoeDistanceDto>,
    pub elapsed_ms: f64,
}

#[must_use]
pub fn adapt_conformer_ensemble(
    ensemble: &ConformerEnsemble,
    noe_distances: Vec<InterprotonNoeDistance>,
    elapsed_ms: f64,
) -> ConformerEnsembleDto {
    ConformerEnsembleDto {
        smiles: ensemble.smiles.clone(),
        method: ensemble.method.clone(),
        temperature_k: ensemble.temperature_k,
        conformers: ensemble.conformers.iter().map(Into::into).collect(),
        noe_distances: noe_distances.into_iter().map(Into::into).collect(),
        elapsed_ms,
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ConformerEnsembleInputDto {
    #[serde(default)]
    pub smiles: String,
    #[serde(default)]
    pub method: String,
    #[serde(default = "default_temp_k", alias = "temperatureK")]
    pub temperature_k: f64,
    pub conformers: Vec<Conformer3DEntryDto>,
}

const fn default_temp_k() -> f64 {
    298.15
}

impl From<&ConformerEnsembleInputDto> for ConformerEnsemble {
    fn from(e: &ConformerEnsembleInputDto) -> Self {
        Self {
            smiles: e.smiles.clone(),
            method: e.method.clone(),
            temperature_k: e.temperature_k,
            conformers: e.conformers.iter().map(Into::into).collect(),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Point3DInputDto {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

/// Request for `chem_measure_3d_geometry` matching `Measure3DGeometryRequest` in `client.ts`.
///
/// When `kind` is omitted, it is inferred automatically from `atom_indices.len()`
/// (`2 -> "distance"`, `3 -> "angle"`, `4 -> "dihedral"`).
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Measure3DGeometryRequestDto {
    #[serde(default)]
    pub kind: Option<String>,
    #[serde(default, alias = "atomIndices")]
    pub atom_indices: Vec<usize>,
    #[serde(default, alias = "conformerIndex")]
    pub conformer_index: Option<usize>,
    #[serde(default)]
    pub atoms: Option<Vec<Point3DInputDto>>,
    #[serde(default)]
    pub conformer: Option<Conformer3DEntryDto>,
    #[serde(default)]
    pub ensemble: Option<ConformerEnsembleInputDto>,
    #[serde(default, alias = "noeCutoffAngstrom")]
    pub noe_cutoff_angstrom: Option<f64>,
}

/// Response for `chem_measure_3d_geometry` matching `Measure3DGeometryResultDto` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Geometry3DMeasurementDto {
    pub kind: String,
    pub atom_indices: Vec<usize>,
    pub value: f64,
    pub unit: String,
    pub distance_angstrom: Option<f64>,
    pub angle_deg: Option<f64>,
    pub dihedral_deg: Option<f64>,
    pub conformation_class: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub intensity_class: Option<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub noe_contacts: Vec<InterprotonNoeDistanceDto>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BuildHelmRequestDto {
    pub sequence: String,
    /// `"peptide"`, `"dna"`, `"rna"`, or `"modified_oligo"`.
    pub kind: String,
    #[serde(default)]
    pub cyclic: Option<bool>,
    #[serde(default, alias = "insertIntoCanvas")]
    pub insert_into_canvas: Option<bool>,
}

pub fn parse_biopolymer_kind(raw: &str) -> Result<BiopolymerKind, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "peptide" => Ok(BiopolymerKind::Peptide),
        "dna" => Ok(BiopolymerKind::Dna),
        "rna" => Ok(BiopolymerKind::Rna),
        "modified_oligo" | "modifiedoligo" | "oligo" => Ok(BiopolymerKind::ModifiedOligo),
        other => Err(format!(
            "unsupported biopolymer kind `{other}` (expected peptide, dna, rna, modified_oligo)"
        )),
    }
}

/// Response for `chem_build_helm_biopolymer` matching `BiopolymerBuildResultDto` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BiopolymerBuildDto {
    #[serde(flatten)]
    pub result: BiopolymerBuildResult,
    pub elapsed_ms: f64,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ElectronSourceExternalDto {
    AtomLonePair(String),
    BondPair(String),
    AtomRadical(String),
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "camelCase")]
pub enum ElectronSourceTaggedDto {
    AtomLonePair {
        #[serde(alias = "atom_id", rename = "atomId")]
        atom_id: String,
    },
    BondPair {
        #[serde(alias = "bond_id", rename = "bondId")]
        bond_id: String,
    },
    AtomRadical {
        #[serde(alias = "atom_id", rename = "atomId")]
        atom_id: String,
    },
}

/// Accepts both canonical `client.ts` externally-tagged `snake_case` (`{ atom_lone_pair: "a_1" }`)
/// and internally-tagged `{ type: "atomLonePair", atomId: "a_1" }`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum ElectronSourceDto {
    External(ElectronSourceExternalDto),
    Tagged(ElectronSourceTaggedDto),
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ElectronSinkExternalDto {
    Atom(String),
    BondForm { from: String, to: String },
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "camelCase")]
pub enum ElectronSinkTaggedDto {
    Atom {
        #[serde(alias = "atom_id", rename = "atomId")]
        atom_id: String,
    },
    BondForm {
        #[serde(alias = "from_atom_id", rename = "fromAtomId")]
        from_atom_id: String,
        #[serde(alias = "to_atom_id", rename = "toAtomId")]
        to_atom_id: String,
    },
}

/// Accepts both canonical `client.ts` externally-tagged `snake_case` (`{ atom: "a_3" }`,
/// `{ bond_form: { from: "a_1", to: "a_2" } }`) and internally-tagged `camelCase`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum ElectronSinkDto {
    External(ElectronSinkExternalDto),
    Tagged(ElectronSinkTaggedDto),
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct MechanismArrowDto {
    /// `"two_electron"` or `"one_electron"`.
    pub kind: String,
    pub source: ElectronSourceDto,
    pub sink: ElectronSinkDto,
}

impl TryFrom<&MechanismArrowDto> for MechanismArrow {
    type Error = String;

    fn try_from(dto: &MechanismArrowDto) -> Result<Self, Self::Error> {
        let kind = match dto.kind.trim().to_ascii_lowercase().as_str() {
            "two_electron" | "twoelectron" | "2e" => ArrowElectronKind::TwoElectron,
            "one_electron" | "oneelectron" | "1e" | "fishhook" => ArrowElectronKind::OneElectron,
            other => {
                return Err(format!(
                    "unsupported mechanism arrow kind `{other}` (expected two_electron or one_electron)"
                ));
            }
        };
        let source = match &dto.source {
            ElectronSourceDto::External(ElectronSourceExternalDto::AtomLonePair(atom_id))
            | ElectronSourceDto::Tagged(ElectronSourceTaggedDto::AtomLonePair { atom_id }) => {
                ElectronSource::AtomLonePair(parse_flexible_atom_id(atom_id)?)
            }
            ElectronSourceDto::External(ElectronSourceExternalDto::BondPair(bond_id))
            | ElectronSourceDto::Tagged(ElectronSourceTaggedDto::BondPair { bond_id }) => {
                ElectronSource::BondPair(parse_flexible_bond_id(bond_id)?)
            }
            ElectronSourceDto::External(ElectronSourceExternalDto::AtomRadical(atom_id))
            | ElectronSourceDto::Tagged(ElectronSourceTaggedDto::AtomRadical { atom_id }) => {
                ElectronSource::AtomRadical(parse_flexible_atom_id(atom_id)?)
            }
        };
        let sink = match &dto.sink {
            ElectronSinkDto::External(ElectronSinkExternalDto::Atom(atom_id))
            | ElectronSinkDto::Tagged(ElectronSinkTaggedDto::Atom { atom_id }) => {
                ElectronSink::Atom(parse_flexible_atom_id(atom_id)?)
            }
            ElectronSinkDto::External(ElectronSinkExternalDto::BondForm { from, to }) => {
                ElectronSink::BondForm {
                    from: parse_flexible_atom_id(from)?,
                    to: parse_flexible_atom_id(to)?,
                }
            }
            ElectronSinkDto::Tagged(ElectronSinkTaggedDto::BondForm {
                from_atom_id,
                to_atom_id,
            }) => ElectronSink::BondForm {
                from: parse_flexible_atom_id(from_atom_id)?,
                to: parse_flexible_atom_id(to_atom_id)?,
            },
        };
        Ok(Self { kind, source, sink })
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MechanismCheckRequestDto {
    pub arrows: Vec<MechanismArrowDto>,
    #[serde(default, alias = "sceneOverride")]
    pub scene_override: Option<SceneGraph>,
    #[serde(
        default,
        alias = "apply_to_canvas",
        alias = "applyToScene",
        alias = "applyToCanvas"
    )]
    pub apply_to_scene: Option<bool>,
}

/// Response for `chem_check_mechanism_step` matching `MechanismStepResultDto` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MechanismStepResultDto {
    pub ok: bool,
    pub valid: bool,
    pub next_scene: Option<serde_json::Value>,
    pub diagnostics: Vec<String>,
    pub charge_conserved: bool,
    pub initial_net_charge: i32,
    pub final_net_charge: i32,
    pub formed_bonds: Vec<String>,
    pub cleaved_bonds: Vec<String>,
    pub updated_bonds: Vec<String>,
    pub applied_to_canvas: bool,
    pub error: Option<String>,
}

pub fn adapt_mechanism_step_result(
    res: MechanismStepResult,
    applied_to_canvas: bool,
) -> Result<MechanismStepResultDto, String> {
    let next_scene = serde_json::to_value(&res.next_scene)
        .map_err(|e| format!("serialize mechanism next_scene: {e}"))?;
    Ok(MechanismStepResultDto {
        ok: true,
        valid: res.charge_conserved,
        next_scene: Some(next_scene),
        diagnostics: res.diagnostics,
        charge_conserved: res.charge_conserved,
        initial_net_charge: res.initial_net_charge,
        final_net_charge: res.final_net_charge,
        formed_bonds: res.formed_bonds.into_iter().map(|b| b.to_string()).collect(),
        cleaved_bonds: res.cleaved_bonds.into_iter().map(|b| b.to_string()).collect(),
        updated_bonds: res.updated_bonds.into_iter().map(|b| b.to_string()).collect(),
        applied_to_canvas,
        error: None,
    })
}

/// Flexible TLC spot input accepting both `client.ts` (`radius_pt`/`diameter`, `color_hex`/`color`,
/// `shape` including `"oval"`/`"fronting"`, optional `laneIndex`) and core `TlcSpot`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TlcSpotInputDto {
    pub rf: f64,
    #[serde(default, alias = "radiusPt")]
    pub radius_pt: Option<f64>,
    #[serde(default)]
    pub diameter: Option<f64>,
    #[serde(default)]
    pub shape: Option<String>,
    #[serde(default, alias = "colorHex", alias = "color")]
    pub color_hex: Option<String>,
    #[serde(default)]
    pub label: Option<String>,
    #[serde(default, alias = "laneIndex")]
    pub lane_index: Option<usize>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TlcLaneInputDto {
    #[serde(default)]
    pub id: Option<String>,
    pub label: String,
    #[serde(default)]
    pub spots: Vec<TlcSpotInputDto>,
}

/// Flexible TLC plate input matching `TlcPlateDto` in `client.ts`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct TlcPlateInputDto {
    #[serde(default)]
    pub title: Option<String>,
    #[serde(default)]
    pub eluent: Option<String>,
    #[serde(default)]
    pub stain: Option<String>,
    #[serde(default, alias = "widthPt")]
    pub width_pt: Option<f64>,
    #[serde(default, alias = "heightPt")]
    pub height_pt: Option<f64>,
    #[serde(default, alias = "showRfValues")]
    pub show_rf_values: Option<bool>,
    #[serde(default)]
    pub lanes: Vec<TlcLaneInputDto>,
    #[serde(default)]
    pub spots: Option<Vec<TlcSpotInputDto>>,
    #[serde(default, alias = "outputPath")]
    pub output_path: Option<String>,
}

impl TlcPlateInputDto {
    /// Converts to a core [`TlcPlate`] without silently clamping invalid `rf` or `radius_pt`
    /// so [`TlcPlate::validate`] enforces strict bounds.
    pub fn to_core_plate(&self) -> Result<TlcPlate, String> {
        let stain = match self
            .stain
            .as_deref()
            .unwrap_or("uv254")
            .trim()
            .to_ascii_lowercase()
            .as_str()
        {
            "" | "uv254" => TlcStainPreset::Uv254,
            "kmno4" => TlcStainPreset::Kmno4,
            "ninhydrin" => TlcStainPreset::Ninhydrin,
            "pma" | "cam" => TlcStainPreset::Pma,
            "anisaldehyde" => TlcStainPreset::Anisaldehyde,
            "iodine" | "i2" => TlcStainPreset::Iodine,
            other => {
                return Err(format!(
                    "unsupported TLC stain preset `{other}` (expected uv254, kmno4, ninhydrin, pma, anisaldehyde, iodine, i2, cam)"
                ));
            }
        };
        let default_spot_hex = stain.default_spot_color_hex();

        let convert_spot = |s: &TlcSpotInputDto| -> Result<TlcSpot, String> {
            let radius_pt = s
                .radius_pt
                .or_else(|| s.diameter.map(|d| d * 0.5))
                .unwrap_or(4.5);
            let shape = match s
                .shape
                .as_deref()
                .unwrap_or("round")
                .trim()
                .to_ascii_lowercase()
                .as_str()
            {
                "" | "round" | "oval" => TlcSpotShape::Round,
                "streak" | "fronting" => TlcSpotShape::Streak,
                "tailing" => TlcSpotShape::Tailing,
                other => {
                    return Err(format!(
                        "unsupported TLC spot shape `{other}` (expected round, oval, streak, tailing, fronting)"
                    ));
                }
            };
            let color_hex = s
                .color_hex
                .as_deref()
                .map(str::trim)
                .filter(|c| !c.is_empty())
                .unwrap_or(default_spot_hex)
                .to_owned();
            Ok(TlcSpot {
                rf: s.rf,
                radius_pt,
                shape,
                color_hex,
                label: s.label.clone(),
            })
        };

        let mut lanes: Vec<TlcLane> = Vec::with_capacity(self.lanes.len());
        for lane in &self.lanes {
            let mut lane_spots = Vec::with_capacity(lane.spots.len());
            for sp in &lane.spots {
                lane_spots.push(convert_spot(sp)?);
            }
            lanes.push(TlcLane::new(lane.label.clone(), lane_spots));
        }

        if let Some(ref flat_spots) = self.spots {
            for sp in flat_spots {
                let idx = sp.lane_index.unwrap_or(0);
                if let Some(lane) = lanes.get_mut(idx) {
                    lane.spots.push(convert_spot(sp)?);
                } else {
                    return Err(format!(
                        "TLC spot references out-of-range lane index {idx} (plate has {} lanes)",
                        lanes.len()
                    ));
                }
            }
        }

        Ok(TlcPlate {
            title: self.title.clone(),
            eluent: self.eluent.clone(),
            stain,
            width_pt: self.width_pt.unwrap_or(DEFAULT_TLC_WIDTH_PT),
            height_pt: self.height_pt.unwrap_or(DEFAULT_TLC_HEIGHT_PT),
            show_rf_values: self.show_rf_values.unwrap_or(true),
            lanes,
        })
    }
}

/// Response for `chem_render_tlc_svg` matching `RenderTlcSvgResultDto` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RenderTlcSvgResultDto {
    pub svg: String,
    pub width_pt: f64,
    pub height_pt: f64,
    pub lane_count: usize,
    pub spot_count: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub output_path: Option<String>,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct ChemfigExportRequestDto {
    /// `"chemfig"` (default) or `"tikz"` / `"tikz_standalone"`.
    #[serde(default, alias = "mode")]
    pub format: Option<String>,
    #[serde(default)]
    pub standalone: Option<bool>,
    #[serde(default, alias = "includeSettings")]
    pub include_settings: Option<bool>,
    #[serde(default, alias = "includeColors")]
    pub include_colors: Option<bool>,
    #[serde(default, alias = "copyToClipboard")]
    pub copy_to_clipboard: Option<bool>,
    #[serde(default, alias = "sceneOverride")]
    pub scene_override: Option<SceneGraph>,
}

/// Response for `chem_export_chemfig` matching `ExportChemfigResultDto` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ExportChemfigResultDto {
    pub ok: bool,
    pub latex: String,
    pub format: String,
    pub standalone: bool,
    pub warnings: Vec<String>,
    pub elapsed_ms: f64,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct NmreDataExportRequestDto {
    #[serde(default, alias = "compoundId")]
    pub compound_id: Option<String>,
    #[serde(default, alias = "compoundIds")]
    pub compound_ids: Option<Vec<String>>,
    #[serde(default)]
    pub title: Option<String>,
    #[serde(default)]
    pub solvent: Option<String>,
    #[serde(default, alias = "temperatureK")]
    pub temperature_k: Option<f64>,
    /// `"Auto"`, `"V2000"`, or `"V3000"` (case-insensitive).
    #[serde(default, alias = "ctfileVersion")]
    pub ctfile_version: Option<String>,
    /// `0` or `1`.
    #[serde(default)]
    pub level: Option<u8>,
    #[serde(default, alias = "includeActive1d")]
    pub include_active_1d: Option<bool>,
    #[serde(default, alias = "include_active_2d", alias = "include2d", alias = "includeActive2d")]
    pub include_2d: Option<bool>,
    #[serde(default)]
    pub path: Option<String>,
    #[serde(default, alias = "recordOverride")]
    pub record_override: Option<NmreDataRecord>,
}

/// Response for `chem_export_nmredata` matching `ExportNmreDataResultDto` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ExportNmreDataResultDto {
    pub ok: bool,
    pub sdf_text: String,
    pub version: String,
    pub provenance_id: String,
    pub assignment_count: usize,
    pub path: Option<String>,
    pub elapsed_ms: f64,
}

pub fn parse_ctfile_version(raw: Option<&str>) -> Result<CtfileVersion, String> {
    match raw.unwrap_or("auto").trim().to_ascii_lowercase().as_str() {
        "" | "auto" => Ok(CtfileVersion::Auto),
        "v2000" => Ok(CtfileVersion::V2000),
        "v3000" => Ok(CtfileVersion::V3000),
        other => Err(format!(
            "unsupported CTfile version `{other}` (expected auto, v2000, v3000)"
        )),
    }
}

pub fn parse_nmredata_level(raw: Option<u8>) -> Result<NmreDataLevel, String> {
    match raw.unwrap_or(0) {
        0 => Ok(NmreDataLevel::Level0),
        1 => Ok(NmreDataLevel::Level1),
        other => Err(format!(
            "unsupported NMReData level `{other}` (expected 0 or 1)"
        )),
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NmreDataAssignmentDto {
    pub label: String,
    pub shift_ppm: f64,
    pub atom_indices_1based: Vec<usize>,
    pub comment: Option<String>,
}

impl From<NmreDataAssignment> for NmreDataAssignmentDto {
    fn from(a: NmreDataAssignment) -> Self {
        Self {
            label: a.label,
            shift_ppm: a.shift_ppm,
            atom_indices_1based: a.atom_indices_1based,
            comment: a.comment,
        }
    }
}

/// Response for `chem_import_nmredata` matching `ImportNmreDataResultDto` in `client.ts`.
#[derive(Debug, Clone, Serialize)]
pub struct NmreDataImportSummaryDto {
    pub ok: bool,
    pub title: String,
    pub version: String,
    pub level: u8,
    pub solvent: Option<String>,
    pub temperature_k: Option<f64>,
    pub smiles: Option<String>,
    pub formula: Option<String>,
    pub provenance_id: Option<String>,
    pub provenance_verified: bool,
    pub atom_count: usize,
    pub bond_count: usize,
    pub assignment_count: usize,
    pub assignments: Vec<NmreDataAssignmentDto>,
    pub spectra_1d_count: usize,
    pub spectra_2d_count: usize,
    pub spectra_1d_nuclei: Vec<String>,
    pub spectra_2d_experiments: Vec<String>,
    pub j_coupling_count: usize,
    pub scene_json: serde_json::Value,
    pub study: Option<StudyStateDto>,
    pub message: String,
}

pub fn adapt_nmredata_import(
    rec: NmreDataRecord,
    provenance_verified: bool,
) -> Result<NmreDataImportSummaryDto, String> {
    let atom_count = rec.structure.atoms.len();
    let bond_count = rec.structure.bonds.len();
    let assignment_count = rec.assignments.len();
    let spectra_1d_nuclei: Vec<String> = rec
        .spectra_1d
        .keys()
        .map(|n| n.symbol().to_owned())
        .collect();
    let spectra_2d_experiments: Vec<String> = rec
        .spectra_2d
        .keys()
        .map(|e| e.tag_name().to_owned())
        .collect();
    let spectra_1d_count = spectra_1d_nuclei.len();
    let spectra_2d_count = spectra_2d_experiments.len();
    let j_coupling_count = rec.j_couplings.len();
    let scene_json = serde_json::to_value(&rec.structure)
        .map_err(|e| format!("serialize imported NMReData scene: {e}"))?;
    let message = format!(
        "Imported NMReData v{} \"{}\" ({assignment_count} assignments, {spectra_1d_count} 1D, {spectra_2d_count} 2D)",
        rec.version, rec.title
    );
    Ok(NmreDataImportSummaryDto {
        ok: true,
        title: rec.title,
        version: rec.version,
        level: rec.level.as_u8(),
        solvent: rec.solvent,
        temperature_k: rec.temperature_k,
        smiles: rec.smiles,
        formula: rec.formula,
        provenance_id: rec.provenance_id,
        provenance_verified,
        atom_count,
        bond_count,
        assignment_count,
        assignments: rec.assignments.into_iter().map(Into::into).collect(),
        spectra_1d_count,
        spectra_2d_count,
        spectra_1d_nuclei,
        spectra_2d_experiments,
        j_coupling_count,
        scene_json,
        study: None,
        message,
    })
}

/// Accepts either a single comma-separated authors string or a list of author strings.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum AuthorsInputDto {
    Single(String),
    Multiple(Vec<String>),
}

impl Default for AuthorsInputDto {
    fn default() -> Self {
        Self::Multiple(Vec::new())
    }
}

impl AuthorsInputDto {
    #[must_use]
    pub fn into_vec(&self) -> Vec<String> {
        match self {
            Self::Single(s) => s
                .split([',', ';', '\n'])
                .map(str::trim)
                .filter(|v| !v.is_empty())
                .map(str::to_owned)
                .collect(),
            Self::Multiple(list) => list
                .iter()
                .map(|s| s.trim().to_owned())
                .filter(|s| !s.is_empty())
                .collect(),
        }
    }

    #[must_use]
    pub fn to_subtitle(&self) -> Option<String> {
        let joined = match self {
            Self::Single(s) => s.trim().to_owned(),
            Self::Multiple(list) => list
                .iter()
                .map(|s| s.trim())
                .filter(|s| !s.is_empty())
                .collect::<Vec<_>>()
                .join(", "),
        };
        (!joined.is_empty()).then_some(joined)
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SiPdfCompoundInputDto {
    pub code: String,
    pub name: String,
    #[serde(default)]
    pub smiles: Option<String>,
    #[serde(default, alias = "sceneJson")]
    pub scene_json: Option<SceneGraph>,
    #[serde(default, alias = "useActiveCanvas")]
    pub use_active_canvas: Option<bool>,
    #[serde(default)]
    pub formula: Option<String>,
    #[serde(default, alias = "hrmsCalcd")]
    pub hrms_calcd: Option<f64>,
    #[serde(default, alias = "hrmsFound")]
    pub hrms_found: Option<f64>,
    #[serde(default, alias = "mpC")]
    pub mp_c: Option<String>,
    #[serde(default)]
    pub rf: Option<String>,
    #[serde(default, alias = "irCm1")]
    pub ir_cm1: Option<String>,
    #[serde(default, alias = "experimentalParagraph")]
    pub experimental_paragraph: Option<String>,
    #[serde(default, alias = "includeActive1dSpectrum")]
    pub include_active_1d_spectrum: Option<bool>,
    #[serde(default, alias = "includeActive2dSpectrum")]
    pub include_active_2d_spectrum: Option<bool>,
}

/// Request for `chem_compile_si_pdf` matching `CompileSiPdfRequest` in `client.ts`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct CompileSiPdfRequestDto {
    #[serde(alias = "manuscriptTitle")]
    pub manuscript_title: String,
    #[serde(default)]
    pub authors: AuthorsInputDto,
    /// `"jacs_acs"`, `"org_lett"`, `"angew_wiley"`, `"rsc"`, or `"nature_chem"`.
    #[serde(default, alias = "journalStyle")]
    pub journal_style: Option<String>,
    #[serde(default, alias = "compoundIds")]
    pub compound_ids: Option<Vec<String>>,
    /// Optional explicit structured compound entries; when omitted, built from open study slots.
    #[serde(default)]
    pub compounds: Option<Vec<SiPdfCompoundInputDto>>,
    #[serde(default, alias = "includeToc")]
    pub include_toc: Option<bool>,
    #[serde(
        default,
        alias = "include_hrms_summary_table",
        alias = "includeHrmsTable",
        alias = "includeHrmsSummaryTable"
    )]
    pub include_hrms_table: Option<bool>,
    #[serde(default, alias = "includeZoomInsets")]
    pub include_zoom_insets: Option<bool>,
    #[serde(default, alias = "includeExperimentalDocx")]
    pub include_experimental_docx: Option<bool>,
    #[serde(default, alias = "includeNmredataSdf")]
    pub include_nmredata_sdf: Option<bool>,
    #[serde(default, alias = "doiUrl")]
    pub doi_url: Option<String>,
    #[serde(default, alias = "outputPath")]
    pub output_path: Option<String>,
}

/// Response for `chem_compile_si_pdf` matching `CompileSiPdfResultDto` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CompileSiPdfResultDto {
    pub ok: bool,
    pub kind: String,
    pub output_path: String,
    pub summary: String,
    pub page_count: usize,
    pub compound_count: usize,
    pub bytes_base64: Option<String>,
    pub bundled_artifacts: Vec<String>,
    pub warnings: Vec<String>,
    pub elapsed_ms: f64,
}

pub fn parse_si_pdf_journal(raw: Option<&str>) -> Result<SiJournalPreset, String> {
    match raw.unwrap_or("jacs_acs").trim().to_ascii_lowercase().as_str() {
        "" | "jacs_acs" | "jacs" | "acs" => Ok(SiJournalPreset::JacsAcs),
        "org_lett" | "orglett" => Ok(SiJournalPreset::OrgLett),
        "angew_wiley" | "angew" | "wiley" => Ok(SiJournalPreset::AngewWiley),
        "rsc" => Ok(SiJournalPreset::Rsc),
        "nature_chem" | "nature" => Ok(SiJournalPreset::NatureChem),
        other => Err(format!(
            "unsupported SI PDF journal style `{other}` (expected jacs_acs, org_lett, angew_wiley, rsc, nature_chem)"
        )),
    }
}

pub fn parse_si_docx_journal(raw: Option<&str>) -> Result<ExperimentalDocxJournal, String> {
    match raw.unwrap_or("jacs_acs").trim().to_ascii_lowercase().as_str() {
        "" | "jacs_acs" | "jacs" | "acs" => Ok(ExperimentalDocxJournal::JacsAcs),
        "org_lett" | "orglett" => Ok(ExperimentalDocxJournal::OrgLett),
        "angew_wiley" | "angew" | "wiley" => Ok(ExperimentalDocxJournal::AngewWiley),
        "rsc" => Ok(ExperimentalDocxJournal::Rsc),
        "nature_chem" | "nature" => Ok(ExperimentalDocxJournal::NatureChem),
        other => Err(format!(
            "unsupported SI DOCX journal style `{other}` (expected jacs_acs, org_lett, angew_wiley, rsc, nature_chem)"
        )),
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DocxRfInputDto {
    pub value: f64,
    #[serde(default)]
    pub eluent: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DocxIrInputDto {
    #[serde(default)]
    pub medium: Option<String>,
    #[serde(default, alias = "wavenumbersCm1")]
    pub wavenumbers_cm1: Vec<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DocxOpticalRotationInputDto {
    #[serde(alias = "temperatureC")]
    pub temperature_c: f64,
    pub value: f64,
    pub concentration: f64,
    pub solvent: String,
    #[serde(default)]
    pub line: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DocxNmrPeakInputDto {
    #[serde(alias = "shiftPpm")]
    pub shift_ppm: f64,
    #[serde(default, alias = "shiftRangePpm")]
    pub shift_range_ppm: Option<[f64; 2]>,
    #[serde(default)]
    pub multiplicity: Option<String>,
    #[serde(default, alias = "jHz")]
    pub j_hz: Vec<f64>,
    #[serde(default)]
    pub integral: Option<f64>,
    #[serde(default)]
    pub assignment: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DocxNmr1DInputDto {
    #[serde(alias = "frequencyMhz")]
    pub frequency_mhz: f64,
    pub solvent: String,
    #[serde(default, alias = "protonDecoupled")]
    pub proton_decoupled: bool,
    #[serde(default)]
    pub peaks: Vec<DocxNmrPeakInputDto>,
    #[serde(default, alias = "rawText")]
    pub raw_text: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DocxHrmsInputDto {
    pub method: String,
    pub formula: String,
    pub adduct: String,
    #[serde(alias = "calculatedMz")]
    pub calculated_mz: f64,
    #[serde(alias = "foundMz")]
    pub found_mz: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DocxCompoundInputDto {
    pub label: String,
    pub name: String,
    #[serde(default)]
    pub formula: Option<String>,
    #[serde(default, alias = "appearanceAndYield")]
    pub appearance_and_yield: Option<String>,
    #[serde(default)]
    pub procedure: Option<String>,
    #[serde(default, alias = "meltingPoint")]
    pub melting_point: Option<String>,
    #[serde(default)]
    pub rf: Option<DocxRfInputDto>,
    #[serde(default)]
    pub ir: Option<DocxIrInputDto>,
    #[serde(default, alias = "opticalRotation")]
    pub optical_rotation: Option<DocxOpticalRotationInputDto>,
    #[serde(default, alias = "nmr1h")]
    pub nmr_1h: Option<DocxNmr1DInputDto>,
    #[serde(default, alias = "nmr13c")]
    pub nmr_13c: Option<DocxNmr1DInputDto>,
    #[serde(default, alias = "nmr19f")]
    pub nmr_19f: Option<DocxNmr1DInputDto>,
    #[serde(default, alias = "nmr31p")]
    pub nmr_31p: Option<DocxNmr1DInputDto>,
    #[serde(default, alias = "nmr2dSummary")]
    pub nmr_2d_summary: Option<String>,
    #[serde(default)]
    pub hrms: Option<DocxHrmsInputDto>,
}

impl From<&DocxNmr1DInputDto> for Nmr1DSpec {
    fn from(n: &DocxNmr1DInputDto) -> Self {
        Self {
            frequency_mhz: n.frequency_mhz,
            solvent: n.solvent.clone(),
            proton_decoupled: n.proton_decoupled,
            peaks: n
                .peaks
                .iter()
                .map(|p| NmrPeakSpec {
                    shift_ppm: p.shift_ppm,
                    shift_range_ppm: p.shift_range_ppm.map(|[hi, lo]| (hi, lo)),
                    multiplicity: p.multiplicity.clone(),
                    j_hz: p.j_hz.clone(),
                    integral: p.integral,
                    assignment: p.assignment.clone(),
                })
                .collect(),
            raw_text: n.raw_text.clone(),
        }
    }
}

impl From<&DocxCompoundInputDto> for CompoundExperimentalEntry {
    fn from(c: &DocxCompoundInputDto) -> Self {
        Self {
            label: c.label.clone(),
            name: c.name.clone(),
            formula: c.formula.clone(),
            appearance_and_yield: c.appearance_and_yield.clone(),
            procedure: c.procedure.clone(),
            melting_point: c.melting_point.clone(),
            rf: c.rf.as_ref().map(|r| RfSpec {
                value: r.value,
                eluent: r.eluent.clone(),
            }),
            ir: c.ir.as_ref().map(|i| IrSpec {
                medium: i.medium.clone(),
                wavenumbers_cm1: i.wavenumbers_cm1.clone(),
            }),
            optical_rotation: c.optical_rotation.as_ref().map(|o| OpticalRotationSpec {
                temperature_c: o.temperature_c,
                value: o.value,
                concentration: o.concentration,
                solvent: o.solvent.clone(),
                line: o.line.clone().unwrap_or_else(|| "D".to_owned()),
            }),
            nmr_1h: c.nmr_1h.as_ref().map(Into::into),
            nmr_13c: c.nmr_13c.as_ref().map(Into::into),
            nmr_19f: c.nmr_19f.as_ref().map(Into::into),
            nmr_31p: c.nmr_31p.as_ref().map(Into::into),
            nmr_2d_summary: c.nmr_2d_summary.clone(),
            hrms: c.hrms.as_ref().map(|h| HrmsSpec {
                method: h.method.clone(),
                formula: h.formula.clone(),
                adduct: h.adduct.clone(),
                calculated_mz: h.calculated_mz,
                found_mz: h.found_mz,
            }),
        }
    }
}

/// Request for `chem_export_si_docx` matching `ExportSiDocxRequest` in `client.ts`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct ExportSiDocxRequestDto {
    #[serde(default, alias = "title", alias = "manuscriptTitle")]
    pub manuscript_title: Option<String>,
    #[serde(default)]
    pub authors: Option<AuthorsInputDto>,
    #[serde(default)]
    pub subtitle: Option<String>,
    #[serde(default, alias = "generalMethods")]
    pub general_methods: Option<String>,
    /// `"jacs_acs"`, `"org_lett"`, `"angew_wiley"`, `"rsc"`, or `"nature_chem"`.
    #[serde(default, alias = "journalStyle")]
    pub journal_style: Option<String>,
    #[serde(default, alias = "compoundIds")]
    pub compound_ids: Option<Vec<String>>,
    #[serde(
        default,
        alias = "include_hrms_summary_table",
        alias = "includeHrmsTable",
        alias = "includeHrmsSummaryTable"
    )]
    pub include_hrms_table: Option<bool>,
    #[serde(default, alias = "outputPath")]
    pub output_path: Option<String>,
    /// Optional explicit structured compound entries; when omitted, built from open study slots.
    #[serde(default)]
    pub compounds: Option<Vec<DocxCompoundInputDto>>,
}

/// Response for `chem_export_si_docx` matching `ExportSiDocxResultDto` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ExportSiDocxResultDto {
    pub ok: bool,
    pub kind: String,
    pub output_path: String,
    pub summary: String,
    pub compound_count: usize,
    pub bytes_base64: Option<String>,
    pub warnings: Vec<String>,
    pub elapsed_ms: f64,
}

impl ExportSiDocxRequestDto {
    pub fn build_core_spec(
        &self,
        title: String,
        subtitle: Option<String>,
        compounds: Vec<CompoundExperimentalEntry>,
    ) -> Result<ExperimentalDocxSpec, String> {
        let journal = parse_si_docx_journal(self.journal_style.as_deref())?;
        Ok(ExperimentalDocxSpec {
            title,
            subtitle,
            general_methods: self
                .general_methods
                .as_deref()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(str::to_owned),
            journal,
            compounds,
            include_hrms_summary_table: self.include_hrms_table.unwrap_or(true),
        })
    }
}

// =============================================================================
// 5. AI CASE Referee Wire Adapter DTOs (Exact `client.ts` Enum Parity)
// =============================================================================

/// Wire-safe modality tag matching `CaseEvidenceKindDto` in `apps/desktop/src/ipc/client.ts`
/// (`"hrms" | "proton_1d" | "carbon_1d" | "hsqc" | "hmbc" | "noesy"`).
#[cfg(feature = "ai")]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CaseEvidenceKindWireDto {
    Hrms,
    #[serde(rename = "proton_1d")]
    Proton1D,
    #[serde(rename = "carbon_1d")]
    Carbon1D,
    Hsqc,
    Hmbc,
    Noesy,
}

#[cfg(feature = "ai")]
impl From<EvidenceKind> for CaseEvidenceKindWireDto {
    fn from(kind: EvidenceKind) -> Self {
        match kind {
            EvidenceKind::Hrms => Self::Hrms,
            EvidenceKind::Proton1D => Self::Proton1D,
            EvidenceKind::Carbon1D => Self::Carbon1D,
            EvidenceKind::Hsqc => Self::Hsqc,
            EvidenceKind::Hmbc => Self::Hmbc,
            EvidenceKind::Noesy => Self::Noesy,
        }
    }
}

/// Wire citation matching `CaseEvidenceCitationDto` in `client.ts`.
#[cfg(feature = "ai")]
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CaseEvidenceCitationWireDto {
    pub kind: CaseEvidenceKindWireDto,
    pub support: EvidenceSupport,
    pub tag: String,
    pub detail: String,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub atom_ids: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub observed_ppm: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub observed_secondary_ppm: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub predicted_ppm: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bond_distance: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub distance_angstrom: Option<f64>,
}

#[cfg(feature = "ai")]
impl From<EvidenceCitation> for CaseEvidenceCitationWireDto {
    fn from(c: EvidenceCitation) -> Self {
        Self {
            kind: c.kind.into(),
            support: c.support,
            tag: c.tag,
            detail: c.detail,
            atom_ids: c.atom_ids,
            observed_ppm: c.observed_ppm,
            observed_secondary_ppm: c.observed_secondary_ppm,
            predicted_ppm: c.predicted_ppm,
            bond_distance: c.bond_distance,
            distance_angstrom: c.distance_angstrom,
        }
    }
}

/// Wire candidate score matching `CaseCandidateScoreDto` in `client.ts`.
#[cfg(feature = "ai")]
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CaseCandidateScoreWireDto {
    pub rank: usize,
    pub id: String,
    pub label: String,
    pub smiles: String,
    pub formula: String,
    pub overall_score: f64,
    pub posterior_probability: f64,
    pub hrms: HrmsScoreBreakdown,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub proton_1d: Option<Shift1DScoreBreakdown>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub carbon_13c: Option<Shift1DScoreBreakdown>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hsqc: Option<HsqcScoreBreakdown>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hmbc: Option<HmbcScoreBreakdown>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub noesy: Option<NoesyScoreBreakdown>,
    pub supporting_count: usize,
    pub contradiction_count: usize,
    pub citations: Vec<CaseEvidenceCitationWireDto>,
}

#[cfg(feature = "ai")]
impl From<CandidateScore> for CaseCandidateScoreWireDto {
    fn from(c: CandidateScore) -> Self {
        Self {
            rank: c.rank,
            id: c.id,
            label: c.label,
            smiles: c.smiles,
            formula: c.formula,
            overall_score: c.overall_score,
            posterior_probability: c.posterior_probability,
            hrms: c.hrms,
            proton_1d: c.proton_1d,
            carbon_13c: c.carbon_13c,
            hsqc: c.hsqc,
            hmbc: c.hmbc,
            noesy: c.noesy,
            supporting_count: c.supporting_count,
            contradiction_count: c.contradiction_count,
            citations: c.citations.into_iter().map(Into::into).collect(),
        }
    }
}

/// Wire CASE referee report matching `CaseRefereeReportDto` in `client.ts`.
#[cfg(feature = "ai")]
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CaseRefereeReportWireDto {
    pub winner_id: String,
    pub winner_label: String,
    pub confidence_margin: f64,
    pub active_modalities: Vec<String>,
    pub ranked_candidates: Vec<CaseCandidateScoreWireDto>,
    pub citations: Vec<CaseEvidenceCitationWireDto>,
    pub markdown_summary: String,
}

#[cfg(feature = "ai")]
impl From<CaseRefereeReport> for CaseRefereeReportWireDto {
    fn from(r: CaseRefereeReport) -> Self {
        Self {
            winner_id: r.winner_id,
            winner_label: r.winner_label,
            confidence_margin: r.confidence_margin,
            active_modalities: r.active_modalities,
            ranked_candidates: r.ranked_candidates.into_iter().map(Into::into).collect(),
            citations: r.citations.into_iter().map(Into::into).collect(),
            markdown_summary: r.markdown_summary,
        }
    }
}

// =============================================================================
// Unit Tests
// =============================================================================

#[cfg(test)]
mod tests {
    use super::*;
    use nmr_dsp::qnmr::QnmrSignal;

    #[test]
    fn base64_rfc4648_vectors_and_roundtrip() {
        let vectors: &[(&[u8], &str)] = &[
            (b"", ""),
            (b"f", "Zg=="),
            (b"fo", "Zm8="),
            (b"foo", "Zm9v"),
            (b"foob", "Zm9vYg=="),
            (b"fooba", "Zm9vYmE="),
            (b"foobar", "Zm9vYmFy"),
            (b"NMR2\x01\x00\x00\x00", "Tk1SMgEAAAA="),
        ];
        for &(raw, expected) in vectors {
            let enc = encode_base64(raw);
            assert_eq!(enc, expected, "encode mismatch for {raw:?}");
            let dec = decode_base64(&enc).expect("decode valid base64");
            assert_eq!(dec, raw, "decode mismatch for {expected}");
        }
        assert!(decode_base64("abc").is_err());
        assert!(decode_base64("@@@@").is_err());
    }

    #[test]
    fn path_validation_rejects_traversal_and_nul_bytes() {
        assert!(validate_path_syntax("").is_err());
        assert!(validate_path_syntax("   ").is_err());
        assert!(validate_path_syntax("foo\0bar").is_err());
        assert!(validate_path_syntax("../etc/passwd").is_err());
        assert!(validate_path_syntax("/tmp/safe/../escape.pdf").is_err());
        assert!(validate_path_syntax(&"a".repeat(MAX_IPC_PATH_BYTES + 1)).is_err());

        let ok = validate_path_syntax("/tmp/bondsmith/test.svg").expect("clean path");
        assert_eq!(ok, PathBuf::from("/tmp/bondsmith/test.svg"));

        let bad_ext = std::env::temp_dir().join("out.exe");
        assert!(
            validate_output_file_path(&bad_ext.to_string_lossy(), &["svg", "pdf"], "svg").is_err()
        );
        let fig_base = std::env::temp_dir().join("figure_2d");
        let defaulted =
            validate_output_file_path(&fig_base.to_string_lossy(), &["svg", "pdf"], "svg")
                .expect("default ext");
        assert_eq!(defaulted, fig_base.with_extension("svg"));
    }

    #[test]
    fn client_ts_snake_case_serde_roundtrip_core_v05_dtos() {
        let recipe = DspRecipe2DDto {
            f2_apod: Apodization2DDto::Em { lb_hz: 1.5 },
            f1_apod: Apodization2DDto::Qsine { shift_deg: 90.0 },
            f2_zf_size: Some(1024),
            f1_zf_size: Some(512),
            f1_linear_prediction_points: 64,
            f2_ph0_deg: 12.5,
            f2_ph1_deg: -4.0,
            f2_pivot_frac: 0.25,
            f1_ph0_deg: 0.0,
            f1_ph1_deg: 0.0,
            f1_pivot_frac: 0.0,
            magnitude_mode: false,
            t1_noise_subtract: true,
            symmetrize_homonuclear: false,
            baseline_f2: true,
            baseline_f1: false,
            group_delay_f2: 67.98,
            fcor_f1: Some(0.5),
            f1_lp_enabled: false,
            f1_lp_order: nmr_dsp::DEFAULT_LP_ORDER,
            f1_lp_points: 0,
        };
        let json = serde_json::to_string(&recipe).expect("serialize DspRecipe2DDto");
        assert!(json.contains("\"f2_apod\""));
        assert!(json.contains("\"lb_hz\""));
        assert!(json.contains("\"f1_linear_prediction_points\""));
        assert!(json.contains("\"t1_noise_subtract\""));
        assert!(json.contains("\"fcor_f1\":0.5"));
        let decoded: DspRecipe2DDto =
            serde_json::from_str(&json).expect("deserialize DspRecipe2DDto");
        assert_eq!(decoded, recipe);
        let core: DspRecipe2D = (&decoded).into();
        assert_eq!(core.fcor_f1, 0.5);
        assert_eq!(DspRecipe2DDto::from(&core), recipe);

        // Missing `fcor_f1` defaults to 0.5 (client.ts DspRecipe2DDto parity).
        let without_fcor: DspRecipe2DDto = serde_json::from_str(
            r#"{"f2_apod":{"kind":"none"},"f1_apod":{"kind":"qsine","shift_deg":90.0}}"#,
        )
        .expect("deserialize without fcor_f1");
        let core_default: DspRecipe2D = (&without_fcor).into();
        assert_eq!(core_default.fcor_f1, 0.5);

        let qnmr_req = QnmrRequestDto {
            mode: QnmrMode::InternalStandard {
                std_name: "1,3,5-Trimethoxybenzene".to_owned(),
                std_mass_mg: 10.0,
                std_mw: 168.192,
                std_purity_pct: 99.8,
                std_protons: 3.0,
                std_integral: 1.0,
            },
            analyte: QnmrAnalyteInput {
                analyte_name: "Aspirin".to_owned(),
                analyte_mass_mg: 12.0,
                analyte_mw: 180.159,
                signals: vec![QnmrSignal {
                    label: "CH3".to_owned(),
                    ppm: 2.35,
                    num_protons: 3.0,
                    integral: 1.1,
                }],
            },
            d1_s: Some(30.0),
            aq_s: Some(4.0),
            estimated_t1_s: Some(5.0),
            flip_angle_deg: Some(90.0),
        };
        let q_json = serde_json::to_string(&qnmr_req).expect("serialize QnmrRequestDto");
        assert!(q_json.contains("\"internal_standard\""));
        assert!(q_json.contains("\"std_purity_pct\""));
        assert!(q_json.contains("\"analyte_mass_mg\""));
        let q_dec: QnmrRequestDto =
            serde_json::from_str(&q_json).expect("deserialize QnmrRequestDto");
        assert_eq!(q_dec, qnmr_req);

        let p2d = Pseudo2DRequestDto::Dosy {
            grad_strengths_t_per_m: vec![0.02, 0.1, 0.2, 0.4],
            intensities: vec![100.0, 82.0, 50.0, 12.0],
            params: DosyParams {
                nucleus: DosyNucleus::H1,
                delta_s: 0.002,
                big_delta_s: 0.05,
                eta_pa_s: Some(0.00054),
                temp_k: Some(298.15),
            },
        };
        let p_json = serde_json::to_string(&p2d).expect("serialize Pseudo2DRequestDto");
        assert!(p_json.contains("\"kind\":\"dosy\""));
        assert!(p_json.contains("\"grad_strengths_t_per_m\""));
        assert!(p_json.contains("\"big_delta_s\""));
        let p_dec: Pseudo2DRequestDto =
            serde_json::from_str(&p_json).expect("deserialize Pseudo2DRequestDto");
        assert_eq!(p_dec, p2d);

        // Canonical client.ts mechanism arrow JSON shape.
        let arrow: MechanismArrowDto = serde_json::from_str(
            r#"{"kind":"two_electron","source":{"atom_lone_pair":"a_3"},"sink":{"bond_form":{"from":"a_3","to":"a_1"}}}"#,
        )
        .expect("deserialize client.ts MechanismArrowDto");
        let core_arrow = MechanismArrow::try_from(&arrow).expect("convert MechanismArrow");
        assert_eq!(core_arrow.kind, ArrowElectronKind::TwoElectron);
        assert_eq!(core_arrow.source, ElectronSource::AtomLonePair(AtomId(3)));
        assert_eq!(
            core_arrow.sink,
            ElectronSink::BondForm {
                from: AtomId(3),
                to: AtomId(1),
            }
        );

        // Canonical client.ts 2D cross-peak with tagged Experiment2DKind.
        let cp: CrossPeakObs2DDto = serde_json::from_str(
            r#"{"id":"cp_1","kind":{"type":"hsqc","is_ch2":true},"f2_ppm":2.45,"f1_ppm":45.0,"intensity":0.92,"is_negative":true}"#,
        )
        .expect("deserialize client.ts CrossPeakObs2DDto");
        let core_cp = CrossPeakObs2D::try_from(&cp).expect("convert CrossPeakObs2D");
        assert_eq!(core_cp.kind, Experiment2DKind::Hsqc { is_ch2: Some(true) });
    }

    #[test]
    fn flexible_id_parsers_and_projection_decimation() {
        assert_eq!(parse_flexible_atom_id("a_42").unwrap(), AtomId(42));
        assert_eq!(parse_flexible_atom_id("42").unwrap(), AtomId(42));
        assert!(parse_flexible_atom_id("b_42").is_err());

        assert_eq!(parse_flexible_bond_id("b_7").unwrap(), BondId(7));
        assert_eq!(parse_flexible_bond_id("7").unwrap(), BondId(7));
        assert!(parse_flexible_bond_id("a_7").is_err());

        let ppm: Vec<f64> = (0..4096).map(|i| 10.0 - i as f64 * 0.002).collect();
        let vals: Vec<f64> = (0..4096)
            .map(|i| if i == 1234 { 99.0 } else { 0.1 })
            .collect();
        let (dx, dy) = decimate_projection(&ppm, &vals, 512);
        assert!(dx.len() <= 512);
        assert_eq!(dx.len(), dy.len());
        assert!(dy.iter().any(|&v| (v - 99.0).abs() < 1e-12));
    }

    #[test]
    fn w4_red16_p1_1_validate_output_file_path_rejects_curdir_and_trailing_slashes() {
        for bad in [
            ".",
            "./",
            ".\\",
            "sub/.",
            "sub/./",
            "sub/",
            "sub\\",
            "/tmp/dir/.",
            "/tmp/dir/",
            "/tmp/dir//.",
        ] {
            let res = validate_output_file_path(bad, &["pdf"], "pdf");
            assert!(
                res.is_err(),
                "validate_output_file_path must reject directory/curdir path `{bad}`, got {res:?}"
            );
        }
        let ok_rel = validate_output_file_path("report", &["pdf"], "pdf").expect("valid stem");
        assert_eq!(ok_rel.file_name().and_then(|n| n.to_str()), Some("report.pdf"));
        let ok_cur = validate_output_file_path("./out.pdf", &["pdf"], "pdf").expect("valid ./out.pdf");
        assert_eq!(ok_cur.file_name().and_then(|n| n.to_str()), Some("out.pdf"));
    }

    #[cfg(feature = "ai")]
    #[test]
    fn w4_red16_p1_6_case_evidence_kind_wire_json_uses_proton_1d_and_carbon_1d() {
        assert_eq!(
            serde_json::to_string(&CaseEvidenceKindWireDto::from(EvidenceKind::Proton1D)).unwrap(),
            "\"proton_1d\""
        );
        assert_eq!(
            serde_json::to_string(&CaseEvidenceKindWireDto::from(EvidenceKind::Carbon1D)).unwrap(),
            "\"carbon_1d\""
        );
        assert_eq!(
            serde_json::to_string(&CaseEvidenceKindWireDto::from(EvidenceKind::Hrms)).unwrap(),
            "\"hrms\""
        );
        assert_eq!(
            serde_json::to_string(&CaseEvidenceKindWireDto::from(EvidenceKind::Hsqc)).unwrap(),
            "\"hsqc\""
        );
        assert_eq!(
            serde_json::to_string(&CaseEvidenceKindWireDto::from(EvidenceKind::Hmbc)).unwrap(),
            "\"hmbc\""
        );
        assert_eq!(
            serde_json::to_string(&CaseEvidenceKindWireDto::from(EvidenceKind::Noesy)).unwrap(),
            "\"noesy\""
        );
    }
}

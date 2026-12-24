//! Pure-Rust, zero-C-dependency HUPO-PSI `.mzML` LC-MS / HRMS reader and analytics engine.
//!
//! Parses standard `.mzML` (and `<indexedmzML>`-wrapped) liquid chromatography–mass spectrometry
//! and high-resolution mass spectrometry runs without vendor DLLs or C XML libraries, enforcing
//! strict security and memory bounds:
//!
//! - Rejects `<!DOCTYPE`, `<!ENTITY`, internal DTD subsets, and non-predefined XML entities
//!   (immune to XXE and billion-laughs expansion attacks).
//! - Streams files with a hard [`MAX_MZML_BYTES`] (`128 MiB`) limit.
//! - Bounds every decoded `<binaryDataArray>` to [`MAX_ARRAY_BYTES`] (`16 MiB`) via
//!   `flate2::read::ZlibDecoder::take(MAX_ARRAY_BYTES + 1)` and caps cumulative decoded array
//!   bytes at [`MAX_TOTAL_DECODED_BYTES`].
//! - Caps spectrum count at [`MAX_SPECTRA`] (`20,000`), chromatogram count at
//!   [`MAX_CHROMATOGRAMS`], and XML nesting depth at [`MAX_XML_DEPTH`].

use std::collections::{BTreeMap, HashMap};
use std::io::Read;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use base64::Engine as _;
use base64::engine::general_purpose::STANDARD as BASE64_STANDARD;
use flate2::read::ZlibDecoder;
use serde::{Deserialize, Serialize};

use crate::bruker::{read_file_bounded, sha256_hex};
use crate::error::SpectraIoError;

/// Maximum raw `.mzML` file or buffer size accepted (`128 MiB`).
pub const MAX_MZML_BYTES: usize = 128 * 1024 * 1024;

/// Maximum decompressed byte length accepted for any single `<binaryDataArray>` (`16 MiB`).
pub const MAX_ARRAY_BYTES: usize = 16 * 1024 * 1024;

/// Maximum cumulative decoded binary array bytes across an entire `.mzML` run (`512 MiB`).
pub const MAX_TOTAL_DECODED_BYTES: usize = 512 * 1024 * 1024;

/// Maximum number of `<spectrum>` elements accepted in a single `.mzML` run (`20,000`).
pub const MAX_SPECTRA: usize = 20_000;

/// Maximum number of `<chromatogram>` elements accepted in a single `.mzML` run (`1,024`).
pub const MAX_CHROMATOGRAMS: usize = 1_024;

/// Maximum XML element nesting depth accepted (`128`).
pub const MAX_XML_DEPTH: usize = 128;

/// Default minimum isotope envelope cosine similarity required for an HRMS match to pass.
pub const DEFAULT_MIN_ISOTOPE_COSINE: f64 = 0.90;

/// Maximum attributes allowed on a single XML start tag.
const MAX_ATTRS_PER_TAG: usize = 256;

/// Maximum `<referenceableParamGroup>` definitions accepted.
const MAX_PARAM_GROUPS: usize = 256;

/// Maximum `<cvParam>` entries accepted in a single `<referenceableParamGroup>`.
const MAX_PARAMS_PER_GROUP: usize = 256;

/// Maximum cumulative byte size of all stored `<referenceableParamGroup>` metadata (`256 KiB`).
pub const MAX_PARAM_GROUP_BYTES: usize = 256 * 1024;

/// Maximum cumulative `<cvParam>` expansions allowed via `<referenceableParamGroupRef>`
/// across an entire `.mzML` run (`1,000,000`), preventing adversarial fanout amplification.
pub const MAX_TOTAL_EXPANDED_PARAMS: usize = 1_000_000;

/// Maximum cumulative expanded byte footprint allowed via `<referenceableParamGroupRef>`
/// across an entire `.mzML` run (`16 MiB`), preventing single-param fanout CPU DoS.
pub const MAX_TOTAL_EXPANDED_BYTES: usize = 16 * 1024 * 1024;

/// Maximum trimmed byte length accepted for any numeric CV parameter string.
const MAX_NUMERIC_CV_LEN: usize = 128;

// HUPO-PSI Mass Spectrometry Controlled Vocabulary (MS) and Unit Ontology (UO) accessions.
const CV_SCAN_START_TIME: &str = "MS:1000016";
const CV_CENTROID_SPECTRUM: &str = "MS:1000127";
const CV_PROFILE_SPECTRUM: &str = "MS:1000128";
const CV_NEGATIVE_SCAN: &str = "MS:1000129";
const CV_POSITIVE_SCAN: &str = "MS:1000130";
const CV_TIC_CHROMATOGRAM: &str = "MS:1000235";
const CV_TOTAL_ION_CURRENT: &str = "MS:1000285";
const CV_BASE_PEAK_MZ: &str = "MS:1000504";
const CV_BASE_PEAK_INTENSITY: &str = "MS:1000505";
const CV_MS_LEVEL: &str = "MS:1000511";
const CV_MZ_ARRAY: &str = "MS:1000514";
const CV_INTENSITY_ARRAY: &str = "MS:1000515";
const CV_FLOAT_32: &str = "MS:1000521";
const CV_FLOAT_64: &str = "MS:1000523";
const CV_ZLIB_COMPRESSION: &str = "MS:1000574";
const CV_NO_COMPRESSION: &str = "MS:1000576";
const CV_TIME_ARRAY: &str = "MS:1000595";
const CV_SIC_CHROMATOGRAM: &str = "MS:1000627";
const CV_BPC_CHROMATOGRAM: &str = "MS:1000628";
const CV_SELECTED_ION_MZ: &str = "MS:1000744";

const UO_SECOND: &str = "UO:0000010";
const UO_MILLISECOND: &str = "UO:0000028";
const UO_MINUTE: &str = "UO:0000031";
const UO_HOUR: &str = "UO:0000032";

/// Ionization scan polarity (`MS:1000130` positive / `MS:1000129` negative).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum Polarity {
    /// Polarity was not declared in the spectrum metadata.
    #[default]
    Unknown,
    /// Positive-ion scan (`MS:1000130`).
    Positive,
    /// Negative-ion scan (`MS:1000129`).
    Negative,
}

/// Mass spectrum data representation (`MS:1000127` centroid / `MS:1000128` profile).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum SpectrumRepresentation {
    /// Representation was not declared in the spectrum metadata.
    #[default]
    Unknown,
    /// Centroided peak list (`MS:1000127`).
    Centroid,
    /// Continuous profile spectrum (`MS:1000128`).
    Profile,
}

/// Semantic kind of a 1D LC-MS chromatogram trace.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum ChromatogramKind {
    /// Total Ion Current chromatogram (`MS:1000235`).
    Tic,
    /// Base Peak Chromatogram (`MS:1000628`).
    Bpc,
    /// Extracted Ion Chromatogram (computed via [`MzmlRun::extract_eic`]).
    Eic,
    /// Selected Ion Current chromatogram (`MS:1000627`).
    Sic,
    /// Any other chromatogram trace.
    #[default]
    Other,
}

/// Mass-to-charge tolerance specification for Extracted Ion Chromatogram (EIC) extraction.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum EicTolerance {
    /// Relative tolerance in parts per million (`± target_mz * ppm * 1e-6`).
    Ppm(f64),
    /// Absolute tolerance in Daltons (`± da`).
    Da(f64),
}

impl EicTolerance {
    /// Half-width in Daltons around `target_mz`.
    #[must_use]
    pub fn half_width_da(self, target_mz: f64) -> f64 {
        let half = match self {
            Self::Ppm(ppm) => target_mz.abs() * ppm.abs() * 1e-6,
            Self::Da(da) => da.abs(),
        };
        if half.is_finite() { half } else { 0.0 }
    }
}

/// Integrated chromatographic elution peak summary around a trace apex.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ChromatogramPeak {
    /// Peak start retention time in minutes.
    pub rt_start_min: f64,
    /// Peak end retention time in minutes.
    pub rt_end_min: f64,
    /// Apex retention time in minutes.
    pub apex_rt_min: f64,
    /// Peak apex intensity.
    pub apex_intensity: f64,
    /// Trapezoidal peak area (`intensity · min`) between `rt_start_min` and `rt_end_min`.
    pub area: f64,
    /// Full width at half maximum in minutes, when both half-maximum crossings lie within the trace.
    pub fwhm_min: Option<f64>,
}

/// A 1D retention-time chromatogram trace (TIC, BPC, EIC, or parsed `<chromatogram>`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ChromatogramTrace {
    /// Chromatogram identifier (e.g. `"TIC"`, `"BPC"`, or `<chromatogram id="...">`).
    pub id: String,
    /// Semantic chromatogram kind.
    pub kind: ChromatogramKind,
    /// Retention time axis in **minutes**.
    pub rt_min: Vec<f64>,
    /// Signal intensities aligned 1:1 with `rt_min`.
    pub intensities: Vec<f64>,
    /// Target `m/z` for an EIC trace (`None` for TIC/BPC).
    pub target_mz: Option<f64>,
    /// Retention time (minutes) of the maximum positive intensity point (`None` if empty or all zero).
    pub apex_rt_min: Option<f64>,
    /// Maximum positive intensity value (`None` if empty or all zero).
    pub apex_intensity: Option<f64>,
    /// Trapezoidal integral (`∫ intensity d(rt_min)`) over the full trace in `intensity · min`.
    pub total_area: f64,
}

impl ChromatogramTrace {
    /// Construct a [`ChromatogramTrace`] from retention time (minutes) and intensity vectors,
    /// sorting by ascending retention time if needed and computing apex & trapezoidal area.
    #[must_use]
    pub fn from_points(
        id: impl Into<String>,
        kind: ChromatogramKind,
        mut rt_min: Vec<f64>,
        mut intensities: Vec<f64>,
        target_mz: Option<f64>,
    ) -> Self {
        let len = rt_min.len().min(intensities.len());
        rt_min.truncate(len);
        intensities.truncate(len);

        if !rt_min.windows(2).all(|w| w[0] <= w[1]) {
            let mut order: Vec<usize> = (0..len).collect();
            order.sort_by(|&a, &b| rt_min[a].total_cmp(&rt_min[b]));
            rt_min = order.iter().map(|&i| rt_min[i]).collect();
            intensities = order.iter().map(|&i| intensities[i]).collect();
        }

        let mut apex_rt_min = None;
        let mut apex_intensity = None;
        let mut best_y = 0.0_f64;
        for (&rt, &y) in rt_min.iter().zip(&intensities) {
            if rt.is_finite() && y.is_finite() && y > best_y {
                best_y = y;
                apex_rt_min = Some(rt);
                apex_intensity = Some(y);
            }
        }

        let total_area = trapezoidal_area(&rt_min, &intensities);

        Self {
            id: id.into(),
            kind,
            rt_min,
            intensities,
            target_mz,
            apex_rt_min,
            apex_intensity,
            total_area,
        }
    }

    /// Number of retention-time points in this trace.
    #[must_use]
    pub fn len(&self) -> usize {
        self.rt_min.len()
    }

    /// `true` if this trace has no retention-time points.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.rt_min.is_empty()
    }

    /// Trapezoidal peak integration (`intensity · min`) over `[rt_start_min, rt_end_min]`
    /// with exact linear interpolation at window boundaries.
    #[must_use]
    pub fn integrate_window(&self, rt_start_min: f64, rt_end_min: f64) -> f64 {
        let n = self.rt_min.len().min(self.intensities.len());
        if !rt_start_min.is_finite() || !rt_end_min.is_finite() || n < 2 {
            return 0.0;
        }
        let (lo, hi) = if rt_start_min <= rt_end_min {
            (rt_start_min, rt_end_min)
        } else {
            (rt_end_min, rt_start_min)
        };
        if hi <= lo {
            return 0.0;
        }

        let mut area = 0.0;
        for i in 0..n - 1 {
            let t0 = self.rt_min[i];
            let t1 = self.rt_min[i + 1];
            let y0 = self.intensities[i];
            let y1 = self.intensities[i + 1];
            if !(t0.is_finite() && t1.is_finite() && y0.is_finite() && y1.is_finite()) || t1 <= t0 {
                continue;
            }
            let a = t0.max(lo);
            let b = t1.min(hi);
            if b <= a {
                continue;
            }
            let dt = t1 - t0;
            let ya = y0 + (y1 - y0) * ((a - t0) / dt);
            let yb = y0 + (y1 - y0) * ((b - t0) / dt);
            area += 0.5 * (ya + yb) * (b - a);
        }
        area
    }

    /// Return `(apex_rt_min, apex_intensity)` for the strongest positive point within
    /// `[rt_start_min, rt_end_min]`.
    #[must_use]
    pub fn apex_in_window(&self, rt_start_min: f64, rt_end_min: f64) -> Option<(f64, f64)> {
        if !rt_start_min.is_finite() || !rt_end_min.is_finite() {
            return None;
        }
        let (lo, hi) = if rt_start_min <= rt_end_min {
            (rt_start_min, rt_end_min)
        } else {
            (rt_end_min, rt_start_min)
        };
        let mut best: Option<(f64, f64)> = None;
        for (&rt, &y) in self.rt_min.iter().zip(&self.intensities) {
            if rt >= lo && rt <= hi && y.is_finite() && y > best.map_or(0.0, |b| b.1) {
                best = Some((rt, y));
            }
        }
        best
    }

    /// Estimate Full Width at Half Maximum (FWHM) in minutes around the primary apex.
    #[must_use]
    pub fn fwhm_min(&self) -> Option<f64> {
        let n = self.rt_min.len().min(self.intensities.len());
        let (apex_idx, apex_y) = self.apex_index()?;
        let half = 0.5 * apex_y;

        let mut left_rt = None;
        let mut i = apex_idx;
        while i > 0 {
            let y_prev = self.intensities[i - 1];
            let y_curr = self.intensities[i];
            if y_prev <= half && y_curr >= half {
                let dy = y_curr - y_prev;
                let frac = if dy > 0.0 { (half - y_prev) / dy } else { 0.0 };
                left_rt = Some(self.rt_min[i - 1] + frac * (self.rt_min[i] - self.rt_min[i - 1]));
                break;
            }
            i -= 1;
        }

        let mut right_rt = None;
        let mut j = apex_idx;
        while j + 1 < n {
            let y_curr = self.intensities[j];
            let y_next = self.intensities[j + 1];
            if y_curr >= half && y_next <= half {
                let dy = y_curr - y_next;
                let frac = if dy > 0.0 { (y_curr - half) / dy } else { 0.0 };
                right_rt = Some(self.rt_min[j] + frac * (self.rt_min[j + 1] - self.rt_min[j]));
                break;
            }
            j += 1;
        }

        match (left_rt, right_rt) {
            (Some(l), Some(r))
                if l.is_finite() && r.is_finite() && r >= l && (r - l).is_finite() =>
            {
                Some(r - l)
            }
            _ => None,
        }
    }

    /// Detect and integrate the primary chromatographic peak surrounding the trace apex.
    #[must_use]
    pub fn main_peak(&self) -> Option<ChromatogramPeak> {
        let n = self.rt_min.len().min(self.intensities.len());
        let (apex_idx, apex_y) = self.apex_index()?;
        let threshold = 0.01 * apex_y;

        let mut left = apex_idx;
        while left > 0 {
            if self.intensities[left] <= threshold {
                break;
            }
            if self.intensities[left - 1] > self.intensities[left] {
                break;
            }
            left -= 1;
        }

        let mut right = apex_idx;
        while right + 1 < n {
            if self.intensities[right] <= threshold {
                break;
            }
            if self.intensities[right + 1] > self.intensities[right] {
                break;
            }
            right += 1;
        }

        let rt_start_min = self.rt_min[left];
        let rt_end_min = self.rt_min[right];
        let area = self.integrate_window(rt_start_min, rt_end_min);
        Some(ChromatogramPeak {
            rt_start_min,
            rt_end_min,
            apex_rt_min: self.rt_min[apex_idx],
            apex_intensity: apex_y,
            area,
            fwhm_min: self.fwhm_min(),
        })
    }

    fn apex_index(&self) -> Option<(usize, f64)> {
        let n = self.rt_min.len().min(self.intensities.len());
        let mut best_idx = None;
        let mut best_y = 0.0_f64;
        for i in 0..n {
            let rt = self.rt_min[i];
            let y = self.intensities[i];
            if rt.is_finite() && y.is_finite() && y > best_y {
                best_y = y;
                best_idx = Some(i);
            }
        }
        best_idx.map(|idx| (idx, best_y))
    }
}

fn trapezoidal_area(rt_min: &[f64], intensities: &[f64]) -> f64 {
    if rt_min.len() < 2 || intensities.len() < 2 {
        return 0.0;
    }
    let n = rt_min.len().min(intensities.len());
    let mut area = 0.0;
    for i in 0..n - 1 {
        let dt = rt_min[i + 1] - rt_min[i];
        let y0 = intensities[i];
        let y1 = intensities[i + 1];
        if dt.is_finite() && dt > 0.0 && y0.is_finite() && y1.is_finite() {
            area += 0.5 * (y0 + y1) * dt;
        }
    }
    area
}

/// A single mass spectrum (`<spectrum>`) decoded from an `.mzML` run.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MsSpectrum {
    /// Native spectrum identifier (`id` attribute, e.g. `"scan=1"`).
    pub id: String,
    /// Zero-based spectrum index (`index` attribute, or sequential order when omitted).
    pub index: usize,
    /// MS level (`MS:1000511`; defaults to `1` when omitted).
    pub ms_level: u8,
    /// Scan retention time in **minutes** (from `MS:1000016`, normalized from s/min/ms/h).
    pub retention_time_min: f64,
    /// Scan polarity (`MS:1000130` positive / `MS:1000129` negative).
    pub polarity: Polarity,
    /// Spectrum representation (`MS:1000127` centroid / `MS:1000128` profile).
    pub representation: SpectrumRepresentation,
    /// Total ion current (`MS:1000285`, or computed from decoded intensities when absent).
    pub tic: f64,
    /// Base peak `m/z` (`MS:1000504`, or computed from decoded peaks when absent).
    pub base_peak_mz: Option<f64>,
    /// Base peak intensity (`MS:1000505`, or computed from decoded peaks when absent).
    pub base_peak_intensity: Option<f64>,
    /// Selected precursor ion `m/z` (`MS:1000744`) for MS2+ scans, if present.
    pub precursor_mz: Option<f64>,
    /// Mass-to-charge ratio (`m/z`) array (`MS:1000514`), aligned 1:1 with `intensities`.
    pub mz: Vec<f64>,
    /// Intensity array (`MS:1000515`), aligned 1:1 with `mz`.
    pub intensities: Vec<f64>,
}

impl MsSpectrum {
    /// Return `(base_peak_mz, base_peak_intensity)` when available.
    #[must_use]
    pub fn base_peak(&self) -> Option<(f64, f64)> {
        self.base_peak_mz.zip(self.base_peak_intensity)
    }

    /// Match a theoretical HRMS isotope envelope against this spectrum within `±tol_ppm`.
    #[must_use]
    pub fn match_isotope_envelope(
        &self,
        theoretical_peaks: &[(f64, f64)],
        tol_ppm: f64,
    ) -> HrmsMatchReport {
        match_hrms_isotope_envelope(self, theoretical_peaks, tol_ppm)
    }
}

/// Per-isotopologue matching detail inside an [`HrmsMatchReport`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct IsotopePeakMatch {
    /// Expected theoretical `m/z`.
    pub theoretical_mz: f64,
    /// Expected theoretical relative abundance.
    pub theoretical_intensity: f64,
    /// Observed `m/z` matched within tolerance, if found.
    pub observed_mz: Option<f64>,
    /// Observed signal intensity (`0.0` when unmatched).
    pub observed_intensity: f64,
    /// Signed mass error in ppm: `(observed_mz - theoretical_mz) / theoretical_mz * 1e6`.
    pub mass_error_ppm: Option<f64>,
    /// Signed mass error in milliDaltons (`(observed_mz - theoretical_mz) * 1000.0`).
    pub mass_error_mda: Option<f64>,
}

/// High-resolution MS (HRMS) isotope envelope match result.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HrmsMatchReport {
    /// Matching mass tolerance in ppm.
    pub tolerance_ppm: f64,
    /// Signed mass error in ppm of the monoisotopic (first) theoretical peak, if matched.
    pub monoisotopic_error_ppm: Option<f64>,
    /// Intensity-weighted mean absolute mass error in ppm across matched peaks.
    pub mean_abs_error_ppm: Option<f64>,
    /// Maximum absolute mass error in ppm across matched peaks.
    pub max_abs_error_ppm: Option<f64>,
    /// Cosine similarity in `[0.0, 1.0]` between theoretical and observed isotope ratios.
    pub isotope_cosine: f64,
    /// Number of theoretical isotope peaks matched within `±tolerance_ppm`.
    pub matched_peaks: usize,
    /// Total number of theoretical isotope peaks evaluated.
    pub total_peaks: usize,
    /// Per-peak match records aligned 1:1 with `theoretical_peaks`.
    pub peak_matches: Vec<IsotopePeakMatch>,
    /// Overall HRMS confirmation verdict (`true` = pass, `false` = fail).
    pub passed: bool,
    /// Human-readable verdict summary.
    pub summary: String,
}

/// Match a theoretical HRMS isotope envelope (`(m/z, relative_intensity)` pairs such as
/// `M`, `M+1`, `M+2`) against an observed [`MsSpectrum`] within `±tol_ppm`.
///
/// Computes per-peak signed mass errors in **ppm**, intensity-weighted mean and max absolute
/// mass errors, the scale-invariant **cosine similarity** of the theoretical vs. observed
/// isotope intensity vectors, and an overall pass/fail verdict.
#[must_use]
pub fn match_hrms_isotope_envelope(
    spectrum: &MsSpectrum,
    theoretical_peaks: &[(f64, f64)],
    tol_ppm: f64,
) -> HrmsMatchReport {
    if theoretical_peaks.is_empty() || !tol_ppm.is_finite() || tol_ppm <= 0.0 {
        return HrmsMatchReport {
            tolerance_ppm: tol_ppm,
            monoisotopic_error_ppm: None,
            mean_abs_error_ppm: None,
            max_abs_error_ppm: None,
            isotope_cosine: 0.0,
            matched_peaks: 0,
            total_peaks: theoretical_peaks.len(),
            peak_matches: Vec::new(),
            passed: false,
            summary: "invalid or empty theoretical isotope envelope / tolerance".to_string(),
        };
    }

    let mut peak_matches = Vec::with_capacity(theoretical_peaks.len());
    let mut weighted_err_sum = 0.0_f64;
    let mut err_weight_sum = 0.0_f64;
    let mut unweighted_err_sum = 0.0_f64;
    let mut max_abs_err: Option<f64> = None;
    let mut matched_peaks = 0usize;

    let mut max_theo_intensity = 0.0_f64;
    let mut strongest_theo_idx = 0usize;
    for (idx, &(_, ti)) in theoretical_peaks.iter().enumerate() {
        if ti.is_finite() && ti > max_theo_intensity {
            max_theo_intensity = ti;
            strongest_theo_idx = idx;
        }
    }

    for &(theo_mz, raw_theo_inten) in theoretical_peaks {
        let theo_inten = if raw_theo_inten.is_finite() && raw_theo_inten > 0.0 {
            raw_theo_inten
        } else {
            0.0
        };

        let mut best_match: Option<(f64, f64, f64, f64, f64)> = None; // (obs_mz, obs_inten, abs_diff_da, err_ppm, err_mda)
        if theo_mz.is_finite() && theo_mz > 0.0 {
            let half_da = theo_mz * (tol_ppm * 1e-6);
            if half_da.is_finite() && half_da >= 0.0 {
                for (&obs_mz, &obs_inten) in spectrum.mz.iter().zip(&spectrum.intensities) {
                    if !obs_mz.is_finite() || !obs_inten.is_finite() || obs_inten <= 0.0 {
                        continue;
                    }
                    let diff = (obs_mz - theo_mz).abs();
                    if diff <= half_da {
                        let err_ppm = (obs_mz - theo_mz) / theo_mz * 1e6;
                        let err_mda = (obs_mz - theo_mz) * 1e3;
                        if !(err_ppm.is_finite() && err_mda.is_finite()) {
                            continue;
                        }
                        let replace = match best_match {
                            None => true,
                            Some((_, best_inten, best_diff, _, _)) => {
                                obs_inten > best_inten
                                    || (obs_inten == best_inten && diff < best_diff)
                            }
                        };
                        if replace {
                            best_match = Some((obs_mz, obs_inten, diff, err_ppm, err_mda));
                        }
                    }
                }
            }
        }

        if let Some((obs_mz, obs_inten, _, err_ppm, err_mda)) = best_match {
            let abs_ppm = err_ppm.abs();
            let t_weight = if max_theo_intensity > 0.0 {
                theo_inten / max_theo_intensity
            } else {
                0.0
            };
            matched_peaks += 1;
            weighted_err_sum += abs_ppm * t_weight;
            err_weight_sum += t_weight;
            unweighted_err_sum += abs_ppm;
            max_abs_err = Some(max_abs_err.map_or(abs_ppm, |m| m.max(abs_ppm)));

            peak_matches.push(IsotopePeakMatch {
                theoretical_mz: theo_mz,
                theoretical_intensity: theo_inten,
                observed_mz: Some(obs_mz),
                observed_intensity: obs_inten,
                mass_error_ppm: Some(err_ppm),
                mass_error_mda: Some(err_mda),
            });
        } else {
            peak_matches.push(IsotopePeakMatch {
                theoretical_mz: theo_mz,
                theoretical_intensity: theo_inten,
                observed_mz: None,
                observed_intensity: 0.0,
                mass_error_ppm: None,
                mass_error_mda: None,
            });
        }
    }

    let max_obs_intensity = peak_matches
        .iter()
        .map(|m| m.observed_intensity)
        .filter(|v| v.is_finite() && *v > 0.0)
        .fold(0.0_f64, f64::max);

    let isotope_cosine = if max_theo_intensity > 0.0 && max_obs_intensity > 0.0 {
        let mut dot = 0.0_f64;
        let mut norm_t_sq = 0.0_f64;
        let mut norm_o_sq = 0.0_f64;
        for m in &peak_matches {
            let t = m.theoretical_intensity / max_theo_intensity;
            let o = m.observed_intensity / max_obs_intensity;
            dot += t * o;
            norm_t_sq += t * t;
            norm_o_sq += o * o;
        }
        if norm_t_sq > 0.0 && norm_o_sq > 0.0 {
            let cos = dot / (norm_t_sq.sqrt() * norm_o_sq.sqrt());
            if cos.is_finite() {
                cos.clamp(0.0, 1.0)
            } else {
                0.0
            }
        } else {
            0.0
        }
    } else {
        0.0
    };

    let monoisotopic_error_ppm = peak_matches.first().and_then(|m| m.mass_error_ppm);
    let mean_abs_error_ppm = if matched_peaks == 0 {
        None
    } else if err_weight_sum > 0.0 {
        let mean = weighted_err_sum / err_weight_sum;
        mean.is_finite().then_some(mean)
    } else {
        let mean = unweighted_err_sum / matched_peaks as f64;
        mean.is_finite().then_some(mean)
    };

    let strongest_matched = peak_matches
        .get(strongest_theo_idx)
        .is_some_and(|m| m.observed_mz.is_some());
    let mono_required_and_matched = peak_matches.first().is_some_and(|m| {
        m.observed_mz.is_some()
            || (max_theo_intensity > 0.0 && m.theoretical_intensity < 0.01 * max_theo_intensity)
    });

    let passed = if theoretical_peaks.len() == 1 {
        matched_peaks == 1
    } else {
        strongest_matched
            && mono_required_and_matched
            && matched_peaks >= 2
            && isotope_cosine >= DEFAULT_MIN_ISOTOPE_COSINE
    };

    let summary = if passed {
        format!(
            "PASS: matched {matched_peaks}/{} isotope peaks within ±{tol_ppm:.2} ppm (mean |Δm| = {:.3} ppm, cosine = {:.4})",
            theoretical_peaks.len(),
            mean_abs_error_ppm.unwrap_or(0.0),
            isotope_cosine
        )
    } else if matched_peaks == 0 {
        format!(
            "FAIL: 0/{} theoretical peaks matched within ±{tol_ppm:.2} ppm",
            theoretical_peaks.len()
        )
    } else {
        format!(
            "FAIL: matched {matched_peaks}/{} peaks within ±{tol_ppm:.2} ppm, isotope cosine = {:.4} (threshold {:.2})",
            theoretical_peaks.len(),
            isotope_cosine,
            DEFAULT_MIN_ISOTOPE_COSINE
        )
    };

    HrmsMatchReport {
        tolerance_ppm: tol_ppm,
        monoisotopic_error_ppm,
        mean_abs_error_ppm,
        max_abs_error_ppm: max_abs_err,
        isotope_cosine,
        matched_peaks,
        total_peaks: theoretical_peaks.len(),
        peak_matches,
        passed,
        summary,
    }
}

/// Parsed HUPO-PSI `.mzML` LC-MS / HRMS run.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MzmlRun {
    /// Run identifier from `<run id="...">`.
    pub run_id: String,
    /// Optional ISO-8601 acquisition timestamp from `<run startTimeStamp="...">`.
    pub start_time_stamp: Option<String>,
    /// All parsed mass spectra (`<spectrum>`), in file order.
    pub spectra: Vec<MsSpectrum>,
    /// All `<chromatogram>` traces parsed directly from `<chromatogramList>`.
    pub chromatograms: Vec<ChromatogramTrace>,
    /// Total Ion Current (TIC) chromatogram — parsed from `<chromatogramList>` when present,
    /// otherwise cleanly synthesized from MS1 scans.
    pub tic: ChromatogramTrace,
    /// Base Peak Chromatogram (BPC) — parsed from `<chromatogramList>` when present,
    /// otherwise cleanly synthesized from MS1 scans.
    pub bpc: ChromatogramTrace,
    /// `true` if `tic` was synthesized from MS1 scans rather than read from `<chromatogramList>`.
    pub tic_synthesized: bool,
    /// `true` if `bpc` was synthesized from MS1 scans rather than read from `<chromatogramList>`.
    pub bpc_synthesized: bool,
    /// Lower-case hex SHA-256 of the raw `.mzML` input bytes.
    pub sha256: String,
}

impl MzmlRun {
    /// Stream-read and parse an `.mzML` file from disk with a strict [`MAX_MZML_BYTES`] bound.
    ///
    /// # Errors
    /// Returns [`SpectraIoError`] on I/O failures, files exceeding [`MAX_MZML_BYTES`],
    /// XXE / `<!DOCTYPE` / `<!ENTITY` payloads, malformed XML/base64/zlib, or decoded arrays
    /// exceeding [`MAX_ARRAY_BYTES`] / [`MAX_SPECTRA`].
    pub fn read(path: impl AsRef<Path>) -> Result<Self, SpectraIoError> {
        let bytes = read_file_bounded(path.as_ref(), MAX_MZML_BYTES)?;
        Self::parse_bytes(&bytes)
    }

    /// Parse an `.mzML` document from an in-memory byte slice.
    ///
    /// # Errors
    /// Returns [`SpectraIoError`] if input exceeds [`MAX_MZML_BYTES`], contains forbidden XML
    /// DTD/entity constructs, fails XML or base64/zlib decoding, or exceeds [`MAX_ARRAY_BYTES`]
    /// or [`MAX_SPECTRA`].
    pub fn parse_bytes(bytes: &[u8]) -> Result<Self, SpectraIoError> {
        if bytes.len() > MAX_MZML_BYTES {
            return Err(SpectraIoError::TooLarge {
                path: PathBuf::from("<mzml>"),
                actual_bytes: bytes.len() as u64,
                max_bytes: MAX_MZML_BYTES,
            });
        }
        let sha256 = sha256_hex(bytes);
        let stripped = bytes.strip_prefix(&[0xEF, 0xBB, 0xBF]).unwrap_or(bytes);
        let text = std::str::from_utf8(stripped)
            .map_err(|e| mzml_err(format!("mzML input is not valid UTF-8: {e}")))?;

        let mut parser = MzmlParser::new();
        parser.parse_document(text)?;
        Ok(parser.finish(sha256))
    }

    /// Iterator over all MS1 spectra (`ms_level == 1`).
    pub fn ms1_spectra(&self) -> impl Iterator<Item = &MsSpectrum> {
        self.spectra.iter().filter(|s| s.ms_level == 1)
    }

    /// Iterator over all MS2+ tandem spectra (`ms_level >= 2`).
    pub fn ms2_spectra(&self) -> impl Iterator<Item = &MsSpectrum> {
        self.spectra.iter().filter(|s| s.ms_level >= 2)
    }

    /// Extract an Extracted Ion Chromatogram (EIC) across all MS1 scans for a target `m/z`
    /// (e.g. `[M+H]+`, `[M+Na]+`, `[M-H]-`) within the specified ppm or Dalton tolerance,
    /// including apex retention time and trapezoidal retention-time peak integration.
    #[must_use]
    pub fn extract_eic(
        &self,
        target_mz: f64,
        tol_ppm_or_da: EicTolerance,
    ) -> ChromatogramTrace {
        let id = match tol_ppm_or_da {
            EicTolerance::Ppm(ppm) => format!("EIC {target_mz:.4} ± {ppm:.2} ppm"),
            EicTolerance::Da(da) => format!("EIC {target_mz:.4} ± {da:.4} Da"),
        };

        let tol_scalar = match tol_ppm_or_da {
            EicTolerance::Ppm(v) | EicTolerance::Da(v) => v,
        };
        if !target_mz.is_finite()
            || target_mz <= 0.0
            || !tol_scalar.is_finite()
            || tol_scalar < 0.0
        {
            return ChromatogramTrace::from_points(
                id,
                ChromatogramKind::Eic,
                Vec::new(),
                Vec::new(),
                None,
            );
        }

        let half_da = match tol_ppm_or_da {
            EicTolerance::Ppm(ppm) => target_mz * (ppm * 1e-6),
            EicTolerance::Da(da) => da,
        };
        if !half_da.is_finite() {
            return ChromatogramTrace::from_points(
                id,
                ChromatogramKind::Eic,
                Vec::new(),
                Vec::new(),
                None,
            );
        }
        let mut rt_min = Vec::new();
        let mut intensities = Vec::new();

        for spec in self.ms1_spectra() {
            if !spec.retention_time_min.is_finite() {
                continue;
            }
            let mut sum = 0.0_f64;
            for (&mz, &inten) in spec.mz.iter().zip(&spec.intensities) {
                if mz.is_finite()
                    && inten.is_finite()
                    && inten > 0.0
                    && (mz - target_mz).abs() <= half_da
                {
                    sum += inten;
                }
            }
            rt_min.push(spec.retention_time_min);
            intensities.push(sum);
        }

        ChromatogramTrace::from_points(
            id,
            ChromatogramKind::Eic,
            rt_min,
            intensities,
            Some(target_mz),
        )
    }

    /// Return the MS1 spectrum closest in retention time to `rt_min` (minutes).
    #[must_use]
    pub fn ms1_at_rt(&self, rt_min: f64) -> Option<&MsSpectrum> {
        if !rt_min.is_finite() {
            return None;
        }
        let mut best: Option<(&MsSpectrum, f64)> = None;
        for spec in self.ms1_spectra() {
            if !spec.retention_time_min.is_finite() {
                continue;
            }
            let dist = (spec.retention_time_min - rt_min).abs();
            if best.is_none_or(|(_, best_dist)| dist < best_dist) {
                best = Some((spec, dist));
            }
        }
        best.map(|(spec, _)| spec)
    }

    /// Average all MS1 spectra whose retention time falls in `[rt_start_min, rt_end_min]`
    /// into `bin_da`-wide `m/z` bins, returning ascending `(centroid_mz, mean_intensity)` pairs.
    ///
    /// Within each occupied bin, the representative `m/z` is the intensity-weighted centroid
    /// (preserving sub-ppm HRMS mass accuracy) and the intensity is divided by the number of
    /// MS1 scans inside the retention-time window.
    #[must_use]
    pub fn average_ms1_window(
        &self,
        rt_start_min: f64,
        rt_end_min: f64,
        bin_da: f64,
    ) -> Vec<(f64, f64)> {
        if !rt_start_min.is_finite()
            || !rt_end_min.is_finite()
            || !bin_da.is_finite()
            || bin_da <= 0.0
        {
            return Vec::new();
        }
        let (lo, hi) = if rt_start_min <= rt_end_min {
            (rt_start_min, rt_end_min)
        } else {
            (rt_end_min, rt_start_min)
        };

        let mut bins: BTreeMap<i64, (f64, f64)> = BTreeMap::new();
        let mut scan_count = 0usize;

        for spec in self.ms1_spectra() {
            if !spec.retention_time_min.is_finite()
                || spec.retention_time_min < lo
                || spec.retention_time_min > hi
            {
                continue;
            }
            scan_count += 1;
            for (&mz, &inten) in spec.mz.iter().zip(&spec.intensities) {
                if !mz.is_finite() || !inten.is_finite() || inten <= 0.0 {
                    continue;
                }
                let scaled = (mz / bin_da).round();
                if !scaled.is_finite() || scaled.abs() > 1e15 {
                    continue;
                }
                #[allow(clippy::cast_possible_truncation)]
                let bin_idx = scaled as i64;
                let entry = bins.entry(bin_idx).or_insert((0.0, 0.0));
                entry.0 += mz * inten;
                entry.1 += inten;
            }
        }

        if scan_count == 0 {
            return Vec::new();
        }
        let denom = scan_count as f64;
        bins.into_values()
            .filter(|&(_, inten_sum)| inten_sum > 0.0)
            .map(|(weighted_mz, inten_sum)| (weighted_mz / inten_sum, inten_sum / denom))
            .collect()
    }
}

fn mzml_err(reason: impl Into<String>) -> SpectraIoError {
    SpectraIoError::MissingParameter {
        file: "mzml",
        key: reason.into(),
    }
}

// ============================================================================
// Pure-Rust Streaming XML Parser & Binary Decoder
// ============================================================================

#[derive(Debug, Clone)]
struct CvParam {
    accession: String,
    value: Option<String>,
    unit_accession: Option<String>,
    unit_name: Option<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ArrayKind {
    Mz,
    Intensity,
    Time,
    Other,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum FloatWidth {
    F32,
    F64,
}

impl FloatWidth {
    fn byte_width(self) -> usize {
        match self {
            Self::F32 => 4,
            Self::F64 => 8,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Compression {
    None,
    Zlib,
    Unsupported,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
enum TimeUnit {
    #[default]
    Minute,
    Second,
    Millisecond,
    Hour,
}

impl TimeUnit {
    fn from_cv(unit_accession: Option<&str>, unit_name: Option<&str>) -> Self {
        if let Some(acc) = unit_accession {
            match acc {
                UO_MINUTE => return Self::Minute,
                UO_SECOND => return Self::Second,
                UO_MILLISECOND => return Self::Millisecond,
                UO_HOUR => return Self::Hour,
                _ => {}
            }
        }
        if let Some(name) = unit_name {
            let trimmed = name.trim();
            if trimmed.eq_ignore_ascii_case("minute")
                || trimmed.eq_ignore_ascii_case("minutes")
                || trimmed.eq_ignore_ascii_case("min")
            {
                return Self::Minute;
            }
            if trimmed.eq_ignore_ascii_case("second")
                || trimmed.eq_ignore_ascii_case("seconds")
                || trimmed.eq_ignore_ascii_case("sec")
                || trimmed.eq_ignore_ascii_case("s")
            {
                return Self::Second;
            }
            if trimmed.eq_ignore_ascii_case("millisecond")
                || trimmed.eq_ignore_ascii_case("milliseconds")
                || trimmed.eq_ignore_ascii_case("ms")
            {
                return Self::Millisecond;
            }
            if trimmed.eq_ignore_ascii_case("hour")
                || trimmed.eq_ignore_ascii_case("hours")
                || trimmed.eq_ignore_ascii_case("h")
                || trimmed.eq_ignore_ascii_case("hr")
            {
                return Self::Hour;
            }
        }
        Self::Minute
    }

    fn to_minutes(self, value: f64) -> Result<f64, SpectraIoError> {
        let converted = match self {
            Self::Minute => value,
            Self::Second => value / 60.0,
            Self::Millisecond => value / 60_000.0,
            Self::Hour => value * 60.0,
        };
        if !converted.is_finite() {
            return Err(mzml_err(
                "retention time overflowed to non-finite value during unit conversion",
            ));
        }
        Ok(converted)
    }
}

#[derive(Debug, Default)]
struct BinaryArrayBuilder {
    kind: Option<ArrayKind>,
    width: Option<FloatWidth>,
    compression: Option<Compression>,
    time_unit: TimeUnit,
    binary_b64: String,
    has_binary_elem: bool,
}

impl BinaryArrayBuilder {
    fn apply_cv(&mut self, cv: &CvParam) {
        match cv.accession.as_str() {
            CV_MZ_ARRAY => self.kind = Some(ArrayKind::Mz),
            CV_INTENSITY_ARRAY => self.kind = Some(ArrayKind::Intensity),
            CV_TIME_ARRAY => {
                self.kind = Some(ArrayKind::Time);
                self.time_unit =
                    TimeUnit::from_cv(cv.unit_accession.as_deref(), cv.unit_name.as_deref());
            }
            CV_FLOAT_32 => self.width = Some(FloatWidth::F32),
            CV_FLOAT_64 => self.width = Some(FloatWidth::F64),
            CV_ZLIB_COMPRESSION if self.compression != Some(Compression::Unsupported) => {
                self.compression = Some(Compression::Zlib);
            }
            CV_NO_COMPRESSION if self.compression != Some(Compression::Unsupported) => {
                self.compression = Some(Compression::None);
            }
            // MS-Numpress compression CV accessions (not supported; fail explicitly rather than mis-decode).
            "MS:1002312" | "MS:1002313" | "MS:1002314" | "MS:1002746" | "MS:1002747"
            | "MS:1002748" => {
                self.compression = Some(Compression::Unsupported);
            }
            // Known auxiliary non-m/z, non-intensity, non-time data array accessions.
            "MS:1000516" | "MS:1000517" | "MS:1000596" | "MS:1000597" | "MS:1000617"
            | "MS:1000786" | "MS:1000820" | "MS:1000821" | "MS:1000822" | "MS:1002476"
            | "MS:1002893"
                if self.kind.is_none() =>
            {
                self.kind = Some(ArrayKind::Other);
            }
            _ => {}
        }
    }

    fn decode(&self, total_decoded_bytes: &mut usize) -> Result<Option<(ArrayKind, Vec<f64>)>, SpectraIoError> {
        if self.kind == Some(ArrayKind::Other) {
            return Ok(None);
        }
        let kind = match self.kind {
            Some(k) => k,
            None => {
                if self.binary_b64.is_empty() {
                    return Ok(None);
                }
                return Err(mzml_err(
                    "binaryDataArray contains data without a recognized array type CV term",
                ));
            }
        };

        let compression = self.compression.unwrap_or(Compression::None);
        if compression == Compression::Unsupported {
            return Err(mzml_err("unsupported binaryDataArray compression scheme"));
        }
        let width = self.width.ok_or_else(|| {
            mzml_err("binaryDataArray missing float precision CV term (MS:1000521 or MS:1000523)")
        })?;

        if self.binary_b64.is_empty() {
            return Ok(Some((kind, Vec::new())));
        }

        if compression == Compression::None {
            // Bound uncompressed base64 before allocating the decode buffer.
            let est_bytes = (self.binary_b64.len() / 4).saturating_mul(3);
            if est_bytes > MAX_ARRAY_BYTES.saturating_add(3) {
                return Err(SpectraIoError::TooLarge {
                    path: PathBuf::from("<mzml:binaryDataArray>"),
                    actual_bytes: est_bytes as u64,
                    max_bytes: MAX_ARRAY_BYTES,
                });
            }
        }

        let decoded_b64 = BASE64_STANDARD
            .decode(self.binary_b64.as_bytes())
            .map_err(|e| mzml_err(format!("malformed base64 in <binary>: {e}")))?;

        let raw_bytes = match compression {
            Compression::None => {
                if decoded_b64.len() > MAX_ARRAY_BYTES {
                    return Err(SpectraIoError::TooLarge {
                        path: PathBuf::from("<mzml:binaryDataArray>"),
                        actual_bytes: decoded_b64.len() as u64,
                        max_bytes: MAX_ARRAY_BYTES,
                    });
                }
                decoded_b64
            }
            Compression::Zlib => {
                let mut decoder = ZlibDecoder::new(decoded_b64.as_slice());
                let mut out = Vec::new();
                let limit = (MAX_ARRAY_BYTES as u64).saturating_add(1);
                decoder
                    .by_ref()
                    .take(limit)
                    .read_to_end(&mut out)
                    .map_err(|e| mzml_err(format!("invalid zlib stream in <binary>: {e}")))?;
                if out.len() > MAX_ARRAY_BYTES {
                    return Err(SpectraIoError::TooLarge {
                        path: PathBuf::from("<mzml:binaryDataArray>"),
                        actual_bytes: out.len() as u64,
                        max_bytes: MAX_ARRAY_BYTES,
                    });
                }
                out
            }
            Compression::Unsupported => unreachable!(),
        };

        let w = width.byte_width();
        if !raw_bytes.len().is_multiple_of(w) {
            return Err(SpectraIoError::Truncated {
                what: "mzml binaryDataArray".to_string(),
                bytes: raw_bytes.len(),
                width: w,
            });
        }

        // Charge post-widening Vec<f64> footprint against the cumulative memory budget.
        let decoded_mem_bytes = (raw_bytes.len() / w).saturating_mul(std::mem::size_of::<f64>());
        *total_decoded_bytes = total_decoded_bytes.saturating_add(decoded_mem_bytes);
        if *total_decoded_bytes > MAX_TOTAL_DECODED_BYTES {
            return Err(SpectraIoError::TooLarge {
                path: PathBuf::from("<mzml:totalDecodedArrays>"),
                actual_bytes: *total_decoded_bytes as u64,
                max_bytes: MAX_TOTAL_DECODED_BYTES,
            });
        }

        let mut values = Vec::with_capacity(raw_bytes.len() / w);
        match width {
            FloatWidth::F32 => {
                for &c in raw_bytes.as_chunks::<4>().0 {
                    let v = f64::from(f32::from_le_bytes(c));
                    if !v.is_finite() {
                        return Err(mzml_err("non-finite f32 value in binaryDataArray"));
                    }
                    values.push(v);
                }
            }
            FloatWidth::F64 => {
                for &c in raw_bytes.as_chunks::<8>().0 {
                    let v = f64::from_le_bytes(c);
                    if !v.is_finite() {
                        return Err(mzml_err("non-finite f64 value in binaryDataArray"));
                    }
                    values.push(v);
                }
            }
        }

        if kind == ArrayKind::Time {
            for v in &mut values {
                *v = self.time_unit.to_minutes(*v)?;
            }
        }

        Ok(Some((kind, values)))
    }
}

#[derive(Debug, Default)]
struct SpectrumBuilder {
    id: String,
    index: usize,
    ms_level: Option<u8>,
    retention_time_min: Option<f64>,
    polarity: Polarity,
    representation: SpectrumRepresentation,
    tic: Option<f64>,
    base_peak_mz: Option<f64>,
    base_peak_intensity: Option<f64>,
    precursor_mz: Option<f64>,
    mz: Vec<f64>,
    intensities: Vec<f64>,
}

impl SpectrumBuilder {
    fn apply_spectrum_cv(&mut self, cv: &CvParam) -> Result<(), SpectraIoError> {
        match cv.accession.as_str() {
            CV_MS_LEVEL => {
                if let Some(raw) = &cv.value {
                    self.ms_level = Some(parse_u8(raw, CV_MS_LEVEL)?);
                }
            }
            CV_POSITIVE_SCAN => self.polarity = Polarity::Positive,
            CV_NEGATIVE_SCAN => self.polarity = Polarity::Negative,
            CV_CENTROID_SPECTRUM => self.representation = SpectrumRepresentation::Centroid,
            CV_PROFILE_SPECTRUM => self.representation = SpectrumRepresentation::Profile,
            CV_TOTAL_ION_CURRENT => {
                if let Some(raw) = &cv.value {
                    self.tic = Some(parse_finite_f64(raw, CV_TOTAL_ION_CURRENT)?);
                }
            }
            CV_BASE_PEAK_MZ => {
                if let Some(raw) = &cv.value {
                    self.base_peak_mz = Some(parse_finite_f64(raw, CV_BASE_PEAK_MZ)?);
                }
            }
            CV_BASE_PEAK_INTENSITY => {
                if let Some(raw) = &cv.value {
                    self.base_peak_intensity = Some(parse_finite_f64(raw, CV_BASE_PEAK_INTENSITY)?);
                }
            }
            CV_SCAN_START_TIME => {
                if self.retention_time_min.is_none()
                    && let Some(raw) = &cv.value
                {
                    let val = parse_finite_f64(raw, CV_SCAN_START_TIME)?;
                    self.retention_time_min = Some(time_to_minutes(
                        val,
                        cv.unit_accession.as_deref(),
                        cv.unit_name.as_deref(),
                    )?);
                }
            }
            _ => {}
        }
        Ok(())
    }

    fn apply_scan_cv(&mut self, cv: &CvParam) -> Result<(), SpectraIoError> {
        match cv.accession.as_str() {
            CV_SCAN_START_TIME => {
                if self.retention_time_min.is_none()
                    && let Some(raw) = &cv.value
                {
                    let val = parse_finite_f64(raw, CV_SCAN_START_TIME)?;
                    self.retention_time_min = Some(time_to_minutes(
                        val,
                        cv.unit_accession.as_deref(),
                        cv.unit_name.as_deref(),
                    )?);
                }
            }
            CV_POSITIVE_SCAN if self.polarity == Polarity::Unknown => {
                self.polarity = Polarity::Positive;
            }
            CV_NEGATIVE_SCAN if self.polarity == Polarity::Unknown => {
                self.polarity = Polarity::Negative;
            }
            _ => {}
        }
        Ok(())
    }

    fn apply_selected_ion_cv(&mut self, cv: &CvParam) -> Result<(), SpectraIoError> {
        if cv.accession == CV_SELECTED_ION_MZ
            && self.precursor_mz.is_none()
            && let Some(raw) = &cv.value
        {
            self.precursor_mz = Some(parse_finite_f64(raw, CV_SELECTED_ION_MZ)?);
        }
        Ok(())
    }

    fn build(self) -> Result<MsSpectrum, SpectraIoError> {
        if self.mz.len() != self.intensities.len() {
            return Err(mzml_err(format!(
                "spectrum {:?} has mismatched m/z ({}) and intensity ({}) array lengths",
                self.id,
                self.mz.len(),
                self.intensities.len()
            )));
        }

        let tic = self.tic.unwrap_or_else(|| {
            self.intensities
                .iter()
                .copied()
                .filter(|v| v.is_finite() && *v > 0.0)
                .sum()
        });

        let (computed_bp_mz, computed_bp_inten) = if self.base_peak_mz.is_none()
            || self.base_peak_intensity.is_none()
        {
            let mut best: Option<(f64, f64)> = None;
            for (&mz, &inten) in self.mz.iter().zip(&self.intensities) {
                if mz.is_finite() && inten.is_finite() && best.is_none_or(|(_, bi)| inten > bi) {
                    best = Some((mz, inten));
                }
            }
            match best {
                Some((m, i)) => (Some(m), Some(i)),
                None => (None, None),
            }
        } else {
            (None, None)
        };

        Ok(MsSpectrum {
            id: self.id,
            index: self.index,
            ms_level: self.ms_level.unwrap_or(1),
            retention_time_min: self.retention_time_min.unwrap_or(0.0),
            polarity: self.polarity,
            representation: self.representation,
            tic,
            base_peak_mz: self.base_peak_mz.or(computed_bp_mz),
            base_peak_intensity: self.base_peak_intensity.or(computed_bp_inten),
            precursor_mz: self.precursor_mz,
            mz: self.mz,
            intensities: self.intensities,
        })
    }
}

#[derive(Debug, Default)]
struct ChromatogramBuilder {
    id: String,
    kind: ChromatogramKind,
    target_mz: Option<f64>,
    rt_min: Vec<f64>,
    intensities: Vec<f64>,
}

impl ChromatogramBuilder {
    fn apply_cv(&mut self, cv: &CvParam) -> Result<(), SpectraIoError> {
        match cv.accession.as_str() {
            CV_TIC_CHROMATOGRAM => self.kind = ChromatogramKind::Tic,
            CV_BPC_CHROMATOGRAM => self.kind = ChromatogramKind::Bpc,
            CV_SIC_CHROMATOGRAM => self.kind = ChromatogramKind::Sic,
            CV_SELECTED_ION_MZ => {
                if let Some(raw) = &cv.value {
                    self.target_mz = Some(parse_finite_f64(raw, CV_SELECTED_ION_MZ)?);
                }
            }
            _ => {}
        }
        Ok(())
    }

    fn build(mut self) -> Result<ChromatogramTrace, SpectraIoError> {
        if self.rt_min.len() != self.intensities.len() {
            return Err(mzml_err(format!(
                "chromatogram {:?} has mismatched time ({}) and intensity ({}) array lengths",
                self.id,
                self.rt_min.len(),
                self.intensities.len()
            )));
        }
        if self.kind == ChromatogramKind::Other {
            let lower = self.id.trim().to_ascii_lowercase();
            if lower == "tic" {
                self.kind = ChromatogramKind::Tic;
            } else if lower == "bpc" {
                self.kind = ChromatogramKind::Bpc;
            }
        }
        Ok(ChromatogramTrace::from_points(
            self.id,
            self.kind,
            self.rt_min,
            self.intensities,
            self.target_mz,
        ))
    }
}

#[derive(Debug)]
struct MzmlParser {
    seen_mzml_root: bool,
    run_id: String,
    start_time_stamp: Option<String>,
    param_groups: HashMap<String, (Arc<[CvParam]>, usize)>,
    active_param_group: Option<(String, Vec<CvParam>)>,
    total_param_group_bytes: usize,
    total_expanded_params: usize,
    total_expanded_bytes: usize,
    spectra: Vec<MsSpectrum>,
    chromatograms: Vec<ChromatogramTrace>,
    active_spectrum: Option<SpectrumBuilder>,
    active_chromatogram: Option<ChromatogramBuilder>,
    active_binary_array: Option<BinaryArrayBuilder>,
    in_scan: bool,
    in_selected_ion: bool,
    in_binary_text: bool,
    total_decoded_bytes: usize,
    tag_stack: Vec<String>,
}

impl MzmlParser {
    fn new() -> Self {
        Self {
            seen_mzml_root: false,
            run_id: String::new(),
            start_time_stamp: None,
            param_groups: HashMap::new(),
            active_param_group: None,
            total_param_group_bytes: 0,
            total_expanded_params: 0,
            total_expanded_bytes: 0,
            spectra: Vec::new(),
            chromatograms: Vec::new(),
            active_spectrum: None,
            active_chromatogram: None,
            active_binary_array: None,
            in_scan: false,
            in_selected_ion: false,
            in_binary_text: false,
            total_decoded_bytes: 0,
            tag_stack: Vec::new(),
        }
    }

    fn parse_document(&mut self, text: &str) -> Result<(), SpectraIoError> {
        let bytes = text.as_bytes();
        let len = bytes.len();
        let mut pos = 0usize;
        let mut seen_any_root = false;

        while pos < len {
            if bytes[pos] == b'<' {
                if text[pos..].starts_with("<!--") {
                    let Some(end_rel) = text[pos + 4..].find("-->") else {
                        return Err(mzml_err("unterminated XML comment"));
                    };
                    pos = pos + 4 + end_rel + 3;
                } else if text[pos..].starts_with("<![CDATA[") {
                    let Some(end_rel) = text[pos + 9..].find("]]>") else {
                        return Err(mzml_err("unterminated XML CDATA section"));
                    };
                    let cdata = &text[pos + 9..pos + 9 + end_rel];
                    self.on_cdata(cdata)?;
                    pos = pos + 9 + end_rel + 3;
                } else if text[pos..].starts_with("<!") {
                    return Err(mzml_err(
                        "forbidden XML DTD / <!DOCTYPE / <!ENTITY declaration (XXE protection)",
                    ));
                } else if text[pos..].starts_with("<?") {
                    let Some(end_rel) = text[pos + 2..].find("?>") else {
                        return Err(mzml_err("unterminated XML processing instruction"));
                    };
                    pos = pos + 2 + end_rel + 2;
                } else if text[pos..].starts_with("</") {
                    pos += 2;
                    let name = parse_xml_name(text, &mut pos)?;
                    skip_ws(bytes, &mut pos);
                    if pos >= len || bytes[pos] != b'>' {
                        return Err(mzml_err(format!("malformed closing tag </{name}>")));
                    }
                    pos += 1;
                    let Some(expected) = self.tag_stack.pop() else {
                        return Err(mzml_err(format!("unexpected closing tag </{name}>")));
                    };
                    if expected != name {
                        return Err(mzml_err(format!(
                            "mismatched closing tag </{name}> (expected </{expected}>)"
                        )));
                    }
                    self.on_end_element(local_name(name))?;
                } else {
                    if self.tag_stack.is_empty() && seen_any_root {
                        return Err(mzml_err("multiple top-level XML root elements"));
                    }
                    seen_any_root = true;

                    pos += 1;
                    let raw_name = parse_xml_name(text, &mut pos)?;
                    let mut attrs: Vec<(String, String)> = Vec::new();
                    let self_closing = parse_attributes(text, &mut pos, &mut attrs)?;

                    if self.tag_stack.len() >= MAX_XML_DEPTH {
                        return Err(mzml_err(format!(
                            "XML nesting depth exceeds maximum allowed ({MAX_XML_DEPTH})"
                        )));
                    }
                    if !self_closing {
                        self.tag_stack.push(raw_name.to_string());
                    }

                    let lname = local_name(raw_name);
                    self.on_start_element(lname, &attrs)?;
                    if self_closing {
                        self.on_end_element(lname)?;
                    }
                }
            } else {
                let next_lt = bytes[pos..]
                    .iter()
                    .position(|&b| b == b'<')
                    .map_or(len, |rel| pos + rel);
                let chunk = &text[pos..next_lt];
                pos = next_lt;
                self.on_text(chunk)?;
            }
        }

        if let Some(unclosed) = self.tag_stack.last() {
            return Err(mzml_err(format!("unclosed XML element <{unclosed}>")));
        }
        if !self.seen_mzml_root {
            return Err(mzml_err("missing <mzML> root element"));
        }
        Ok(())
    }

    fn on_start_element(
        &mut self,
        name: &str,
        attrs: &[(String, String)],
    ) -> Result<(), SpectraIoError> {
        match name {
            "mzML" => {
                self.seen_mzml_root = true;
            }
            "run" => {
                if let Some(id) = find_attr(attrs, "id") {
                    self.run_id = id.to_string();
                }
                if let Some(ts) = find_attr(attrs, "startTimeStamp") {
                    self.start_time_stamp = Some(ts.to_string());
                }
            }
            "referenceableParamGroup" => {
                if self.active_param_group.is_some() {
                    return Err(mzml_err(
                        "nested <referenceableParamGroup> is not allowed",
                    ));
                }
                if self.param_groups.len() >= MAX_PARAM_GROUPS {
                    return Err(mzml_err(format!(
                        "referenceableParamGroup count exceeds maximum ({MAX_PARAM_GROUPS})"
                    )));
                }
                if let Some(id) = find_attr(attrs, "id") {
                    self.total_param_group_bytes =
                        self.total_param_group_bytes.saturating_add(id.len());
                    if self.total_param_group_bytes > MAX_PARAM_GROUP_BYTES {
                        return Err(mzml_err(format!(
                            "referenceableParamGroup total bytes exceed maximum ({MAX_PARAM_GROUP_BYTES})"
                        )));
                    }
                    self.active_param_group = Some((id.to_string(), Vec::new()));
                }
            }
            "spectrum" => {
                if self.active_spectrum.is_some() || self.active_chromatogram.is_some() {
                    return Err(mzml_err("nested <spectrum> element is not allowed"));
                }
                if self.spectra.len() >= MAX_SPECTRA {
                    return Err(mzml_err(format!(
                        "spectrum count exceeds maximum allowed ({MAX_SPECTRA})"
                    )));
                }
                let id = find_attr(attrs, "id").unwrap_or("").to_string();
                let index = find_attr(attrs, "index")
                    .map(str::trim)
                    .filter(|v| v.len() <= MAX_NUMERIC_CV_LEN)
                    .and_then(|v| v.parse::<usize>().ok())
                    .unwrap_or(self.spectra.len());
                self.active_spectrum = Some(SpectrumBuilder {
                    id,
                    index,
                    ..SpectrumBuilder::default()
                });
            }
            "chromatogram" => {
                if self.active_chromatogram.is_some() || self.active_spectrum.is_some() {
                    return Err(mzml_err("nested <chromatogram> element is not allowed"));
                }
                if self.chromatograms.len() >= MAX_CHROMATOGRAMS {
                    return Err(mzml_err(format!(
                        "chromatogram count exceeds maximum allowed ({MAX_CHROMATOGRAMS})"
                    )));
                }
                let id = find_attr(attrs, "id").unwrap_or("").to_string();
                self.active_chromatogram = Some(ChromatogramBuilder {
                    id,
                    ..ChromatogramBuilder::default()
                });
            }
            "scan" => {
                if self.active_spectrum.is_some() {
                    self.in_scan = true;
                }
            }
            "selectedIon" => {
                if self.active_spectrum.is_some() {
                    self.in_selected_ion = true;
                }
            }
            "binaryDataArray" => {
                if self.active_binary_array.is_some() {
                    return Err(mzml_err("nested <binaryDataArray> element is not allowed"));
                }
                if self.active_spectrum.is_some() || self.active_chromatogram.is_some() {
                    self.active_binary_array = Some(BinaryArrayBuilder::default());
                }
            }
            "binary" => {
                if let Some(ba) = self.active_binary_array.as_mut() {
                    ba.has_binary_elem = true;
                    self.in_binary_text = true;
                }
            }
            "cvParam" => {
                if let Some(accession) = find_attr(attrs, "accession") {
                    let cv = CvParam {
                        accession: accession.to_string(),
                        value: find_attr(attrs, "value").map(str::to_string),
                        unit_accession: find_attr(attrs, "unitAccession").map(str::to_string),
                        unit_name: find_attr(attrs, "unitName").map(str::to_string),
                    };
                    self.dispatch_cv_param(cv)?;
                }
            }
            "referenceableParamGroupRef" => {
                if self.active_param_group.is_some() {
                    return Err(mzml_err(
                        "nested referenceableParamGroupRef inside referenceableParamGroup is not allowed",
                    ));
                }
                if let Some(group_ref) = find_attr(attrs, "ref")
                    && let Some((params, group_bytes)) = self
                        .param_groups
                        .get(group_ref)
                        .map(|(p, bytes)| (Arc::clone(p), *bytes))
                {
                    self.total_expanded_params =
                        self.total_expanded_params.saturating_add(params.len());
                    if self.total_expanded_params > MAX_TOTAL_EXPANDED_PARAMS {
                        return Err(mzml_err(format!(
                            "expanded referenceableParamGroup parameter count exceeds maximum ({MAX_TOTAL_EXPANDED_PARAMS})"
                        )));
                    }
                    self.total_expanded_bytes =
                        self.total_expanded_bytes.saturating_add(group_bytes);
                    if self.total_expanded_bytes > MAX_TOTAL_EXPANDED_BYTES {
                        return Err(SpectraIoError::TooLarge {
                            path: PathBuf::from("<mzml:referenceableParamGroup>"),
                            actual_bytes: self.total_expanded_bytes as u64,
                            max_bytes: MAX_TOTAL_EXPANDED_BYTES,
                        });
                    }
                    for cv in params.iter() {
                        self.apply_cv_param_to_active_target(cv)?;
                    }
                }
            }
            _ => {}
        }
        Ok(())
    }

    fn dispatch_cv_param(&mut self, mut cv: CvParam) -> Result<(), SpectraIoError> {
        if self.active_param_group.is_some() {
            let cv_bytes = cv
                .accession
                .len()
                .saturating_add(cv.value.as_ref().map_or(0, String::len))
                .saturating_add(cv.unit_accession.as_ref().map_or(0, String::len))
                .saturating_add(cv.unit_name.as_ref().map_or(0, String::len));
            self.total_param_group_bytes = self.total_param_group_bytes.saturating_add(cv_bytes);
            if self.total_param_group_bytes > MAX_PARAM_GROUP_BYTES {
                return Err(mzml_err(format!(
                    "referenceableParamGroup total bytes exceed maximum ({MAX_PARAM_GROUP_BYTES})"
                )));
            }
            if let Some(v) = cv.value.as_mut() {
                let trimmed = v.trim();
                if trimmed.len() != v.len() {
                    *v = trimmed.to_string();
                }
            }
            if let Some(u) = cv.unit_name.as_mut() {
                let trimmed = u.trim();
                if trimmed.len() != u.len() {
                    *u = trimmed.to_string();
                }
            }
            if let Some((_, group_params)) = self.active_param_group.as_mut() {
                if group_params.len() >= MAX_PARAMS_PER_GROUP {
                    return Err(mzml_err(format!(
                        "referenceableParamGroup exceeds maximum CV params ({MAX_PARAMS_PER_GROUP})"
                    )));
                }
                group_params.push(cv);
            }
            return Ok(());
        }
        self.apply_cv_param_to_active_target(&cv)
    }

    fn apply_cv_param_to_active_target(&mut self, cv: &CvParam) -> Result<(), SpectraIoError> {
        if let Some(ba) = self.active_binary_array.as_mut() {
            ba.apply_cv(cv);
            return Ok(());
        }
        if let Some(spec) = self.active_spectrum.as_mut() {
            if self.in_selected_ion {
                spec.apply_selected_ion_cv(cv)?;
            } else if self.in_scan {
                spec.apply_scan_cv(cv)?;
            } else {
                spec.apply_spectrum_cv(cv)?;
            }
            return Ok(());
        }
        if let Some(chrom) = self.active_chromatogram.as_mut() {
            chrom.apply_cv(cv)?;
        }
        Ok(())
    }

    fn on_text(&mut self, chunk: &str) -> Result<(), SpectraIoError> {
        if self.tag_stack.is_empty() {
            if !chunk.bytes().all(|b| b.is_ascii_whitespace()) {
                return Err(mzml_err("unexpected non-whitespace text outside XML root"));
            }
            return Ok(());
        }

        if self.in_binary_text {
            let decoded_text;
            let src = if chunk.contains('&') {
                decoded_text = unescape_xml(chunk)?;
                decoded_text.as_str()
            } else {
                chunk
            };
            if let Some(ba) = self.active_binary_array.as_mut() {
                ba.binary_b64
                    .extend(src.chars().filter(|c| !c.is_ascii_whitespace()));
            }
        } else if chunk.contains('&') {
            // Validate all entity references in element text (rejects unknown/XXE entities).
            let _ = unescape_xml(chunk)?;
        }
        Ok(())
    }

    fn on_cdata(&mut self, cdata: &str) -> Result<(), SpectraIoError> {
        if self.tag_stack.is_empty() {
            return Err(mzml_err("CDATA section outside XML root"));
        }
        if self.in_binary_text
            && let Some(ba) = self.active_binary_array.as_mut()
        {
            ba.binary_b64
                .extend(cdata.chars().filter(|c| !c.is_ascii_whitespace()));
        }
        Ok(())
    }

    fn on_end_element(&mut self, name: &str) -> Result<(), SpectraIoError> {
        match name {
            "referenceableParamGroup" => {
                if let Some((id, params)) = self.active_param_group.take() {
                    let group_bytes = params.iter().fold(0usize, |acc, cv| {
                        acc.saturating_add(cv.accession.len())
                            .saturating_add(cv.value.as_ref().map_or(0, String::len))
                            .saturating_add(cv.unit_accession.as_ref().map_or(0, String::len))
                            .saturating_add(cv.unit_name.as_ref().map_or(0, String::len))
                    });
                    self.param_groups
                        .insert(id, (Arc::from(params), group_bytes));
                }
            }
            "binary" => {
                self.in_binary_text = false;
            }
            "binaryDataArray" => {
                self.in_binary_text = false;
                if let Some(ba) = self.active_binary_array.take()
                    && ba.has_binary_elem
                    && let Some((kind, values)) = ba.decode(&mut self.total_decoded_bytes)?
                {
                    if let Some(spec) = self.active_spectrum.as_mut() {
                        match kind {
                            ArrayKind::Mz => spec.mz = values,
                            ArrayKind::Intensity => spec.intensities = values,
                            ArrayKind::Time | ArrayKind::Other => {}
                        }
                    } else if let Some(chrom) = self.active_chromatogram.as_mut() {
                        match kind {
                            ArrayKind::Time => chrom.rt_min = values,
                            ArrayKind::Intensity => chrom.intensities = values,
                            ArrayKind::Mz | ArrayKind::Other => {}
                        }
                    }
                }
            }
            "scan" => {
                self.in_scan = false;
            }
            "selectedIon" => {
                self.in_selected_ion = false;
            }
            "spectrum" => {
                self.in_scan = false;
                self.in_selected_ion = false;
                self.active_binary_array = None;
                self.in_binary_text = false;
                if let Some(builder) = self.active_spectrum.take() {
                    self.spectra.push(builder.build()?);
                }
            }
            "chromatogram" => {
                self.active_binary_array = None;
                self.in_binary_text = false;
                if let Some(builder) = self.active_chromatogram.take() {
                    self.chromatograms.push(builder.build()?);
                }
            }
            _ => {}
        }
        Ok(())
    }

    fn finish(self, sha256: String) -> MzmlRun {
        let parsed_tic = self
            .chromatograms
            .iter()
            .find(|c| c.kind == ChromatogramKind::Tic && !c.is_empty())
            .cloned();
        let parsed_bpc = self
            .chromatograms
            .iter()
            .find(|c| c.kind == ChromatogramKind::Bpc && !c.is_empty())
            .cloned();

        let (tic, tic_synthesized) = match parsed_tic {
            Some(trace) => (trace, false),
            None => (synthesize_tic(&self.spectra), true),
        };
        let (bpc, bpc_synthesized) = match parsed_bpc {
            Some(trace) => (trace, false),
            None => (synthesize_bpc(&self.spectra), true),
        };

        MzmlRun {
            run_id: self.run_id,
            start_time_stamp: self.start_time_stamp,
            spectra: self.spectra,
            chromatograms: self.chromatograms,
            tic,
            bpc,
            tic_synthesized,
            bpc_synthesized,
            sha256,
        }
    }
}

fn synthesize_tic(spectra: &[MsSpectrum]) -> ChromatogramTrace {
    let mut rt_min = Vec::new();
    let mut intensities = Vec::new();
    for spec in spectra.iter().filter(|s| s.ms_level == 1) {
        if spec.retention_time_min.is_finite() && spec.tic.is_finite() {
            rt_min.push(spec.retention_time_min);
            intensities.push(spec.tic);
        }
    }
    ChromatogramTrace::from_points("TIC", ChromatogramKind::Tic, rt_min, intensities, None)
}

fn synthesize_bpc(spectra: &[MsSpectrum]) -> ChromatogramTrace {
    let mut rt_min = Vec::new();
    let mut intensities = Vec::new();
    for spec in spectra.iter().filter(|s| s.ms_level == 1) {
        let bp = spec.base_peak_intensity.unwrap_or(0.0);
        if spec.retention_time_min.is_finite() && bp.is_finite() {
            rt_min.push(spec.retention_time_min);
            intensities.push(bp);
        }
    }
    ChromatogramTrace::from_points("BPC", ChromatogramKind::Bpc, rt_min, intensities, None)
}

fn local_name(raw: &str) -> &str {
    raw.rsplit_once(':').map_or(raw, |(_, local)| local)
}

fn find_attr<'a>(attrs: &'a [(String, String)], key: &str) -> Option<&'a str> {
    attrs
        .iter()
        .find(|(k, _)| k == key)
        .map(|(_, v)| v.as_str())
}

fn skip_ws(bytes: &[u8], pos: &mut usize) {
    while *pos < bytes.len() && bytes[*pos].is_ascii_whitespace() {
        *pos += 1;
    }
}

fn is_xml_name_start(b: u8) -> bool {
    b.is_ascii_alphabetic() || b == b'_' || b == b':' || b >= 0x80
}

fn is_xml_name_char(b: u8) -> bool {
    is_xml_name_start(b) || b.is_ascii_digit() || b == b'-' || b == b'.'
}

fn parse_xml_name<'a>(text: &'a str, pos: &mut usize) -> Result<&'a str, SpectraIoError> {
    let bytes = text.as_bytes();
    let start = *pos;
    if start >= bytes.len() || !is_xml_name_start(bytes[start]) {
        return Err(mzml_err("invalid or missing XML element/attribute name"));
    }
    *pos += 1;
    while *pos < bytes.len() && is_xml_name_char(bytes[*pos]) {
        *pos += 1;
    }
    Ok(&text[start..*pos])
}

fn parse_attributes(
    text: &str,
    pos: &mut usize,
    attrs: &mut Vec<(String, String)>,
) -> Result<bool, SpectraIoError> {
    let bytes = text.as_bytes();
    let len = bytes.len();
    let mut attr_count = 0usize;

    loop {
        let ws_start = *pos;
        skip_ws(bytes, pos);
        let saw_ws = *pos > ws_start;

        if *pos >= len {
            return Err(mzml_err("unterminated XML start tag"));
        }
        if bytes[*pos] == b'>' {
            *pos += 1;
            return Ok(false);
        }
        if text[*pos..].starts_with("/>") {
            *pos += 2;
            return Ok(true);
        }

        if !saw_ws && attr_count > 0 {
            return Err(mzml_err("missing whitespace between XML attributes"));
        }
        if attr_count >= MAX_ATTRS_PER_TAG {
            return Err(mzml_err(format!(
                "XML element exceeds maximum attribute count ({MAX_ATTRS_PER_TAG})"
            )));
        }

        let attr_raw_name = parse_xml_name(text, pos)?;
        skip_ws(bytes, pos);
        if *pos >= len || bytes[*pos] != b'=' {
            return Err(mzml_err(format!(
                "expected '=' after XML attribute {attr_raw_name:?}"
            )));
        }
        *pos += 1;
        skip_ws(bytes, pos);
        if *pos >= len || (bytes[*pos] != b'"' && bytes[*pos] != b'\'') {
            return Err(mzml_err(format!(
                "expected quoted value for XML attribute {attr_raw_name:?}"
            )));
        }
        let quote = bytes[*pos];
        *pos += 1;
        let val_start = *pos;
        while *pos < len && bytes[*pos] != quote {
            if bytes[*pos] == b'<' {
                return Err(mzml_err("unescaped '<' inside XML attribute value"));
            }
            *pos += 1;
        }
        if *pos >= len {
            return Err(mzml_err(format!(
                "unterminated value for XML attribute {attr_raw_name:?}"
            )));
        }
        let raw_val = &text[val_start..*pos];
        *pos += 1; // consume closing quote
        attr_count += 1;

        let unescaped = if raw_val.contains('&') {
            unescape_xml(raw_val)?
        } else {
            raw_val.to_string()
        };
        // Ignore XML namespace declarations so e.g. `xmlns:id="..."` never shadows `id="..."`.
        if attr_raw_name != "xmlns" && !attr_raw_name.starts_with("xmlns:") {
            attrs.push((local_name(attr_raw_name).to_string(), unescaped));
        }
    }
}

/// Strictly decode XML predefined entities (`&amp;`, `&lt;`, `&gt;`, `&quot;`, `&apos;`)
/// and bounded numeric character references (`&#...;`, `&#x...;`), rejecting any unknown
/// or custom entity references (XXE / billion-laughs protection).
fn unescape_xml(input: &str) -> Result<String, SpectraIoError> {
    let mut out = String::with_capacity(input.len());
    let mut rest = input;
    while let Some(amp_idx) = rest.find('&') {
        out.push_str(&rest[..amp_idx]);
        let after_amp = &rest[amp_idx + 1..];
        let Some(semi_idx) = after_amp.find(';') else {
            return Err(mzml_err("unterminated XML entity reference"));
        };
        let entity = &after_amp[..semi_idx];
        match entity {
            "amp" => out.push('&'),
            "lt" => out.push('<'),
            "gt" => out.push('>'),
            "quot" => out.push('"'),
            "apos" => out.push('\''),
            _ if entity.starts_with('#') => {
                let code = if let Some(hex) =
                    entity.strip_prefix("#x").or_else(|| entity.strip_prefix("#X"))
                {
                    if hex.is_empty() || hex.len() > 6 {
                        return Err(mzml_err(format!("invalid hex XML character reference &{entity};")));
                    }
                    u32::from_str_radix(hex, 16)
                        .map_err(|_| mzml_err(format!("invalid hex XML character reference &{entity};")))?
                } else {
                    let dec = &entity[1..];
                    if dec.is_empty() || dec.len() > 7 {
                        return Err(mzml_err(format!("invalid XML character reference &{entity};")));
                    }
                    dec.parse::<u32>()
                        .map_err(|_| mzml_err(format!("invalid XML character reference &{entity};")))?
                };
                let ch = char::from_u32(code).filter(|&c| {
                    c == '\t' || c == '\n' || c == '\r' || (c as u32) >= 0x20
                }).ok_or_else(|| {
                    mzml_err(format!("invalid Unicode code point in XML reference &{entity};"))
                })?;
                out.push(ch);
            }
            _ => {
                return Err(mzml_err(format!(
                    "forbidden or unknown XML entity reference &{entity};"
                )));
            }
        }
        rest = &after_amp[semi_idx + 1..];
    }
    out.push_str(rest);
    Ok(out)
}

fn parse_u8(raw: &str, key: &str) -> Result<u8, SpectraIoError> {
    let trimmed = raw.trim();
    if trimmed.len() > MAX_NUMERIC_CV_LEN {
        return Err(mzml_err(format!(
            "numeric value for {key} exceeds maximum length ({MAX_NUMERIC_CV_LEN} bytes)"
        )));
    }
    trimmed
        .parse::<u8>()
        .map_err(|_| mzml_err(format!("invalid ms level value {trimmed:?}")))
}

fn parse_finite_f64(raw: &str, key: &str) -> Result<f64, SpectraIoError> {
    let trimmed = raw.trim();
    if trimmed.len() > MAX_NUMERIC_CV_LEN {
        return Err(mzml_err(format!(
            "numeric value for {key} exceeds maximum length ({MAX_NUMERIC_CV_LEN} bytes)"
        )));
    }
    let v = trimmed
        .parse::<f64>()
        .map_err(|_| mzml_err(format!("invalid numeric value {trimmed:?} for {key}")))?;
    if !v.is_finite() {
        return Err(mzml_err(format!("non-finite value {trimmed:?} for {key}")));
    }
    Ok(v)
}

fn time_to_minutes(
    value: f64,
    unit_accession: Option<&str>,
    unit_name: Option<&str>,
) -> Result<f64, SpectraIoError> {
    TimeUnit::from_cv(unit_accession, unit_name).to_minutes(value)
}

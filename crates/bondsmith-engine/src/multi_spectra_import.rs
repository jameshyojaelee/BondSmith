//! Unified multi-vendor 1D/2D NMR & LC-MS auto-detector and loader for BondSmith.
//!
//! Supports:
//! - **Bruker 1D** experiment folders (`acqus` + `fid` or `pdata/<n>/{1r,procs}`), parent sample
//!   folders, and `.zip` archives;
//! - **JCAMP-DX** 1D NMR spectra (`.jdx`, `.dx`, `.jcamp`) with full ASDF decompression and
//!   automatic Hz → ppm conversion;
//! - **Varian / Agilent VNMR** 1D datasets (`.fid` directory or `.zip` containing `procpar` + `fid`);
//! - **JEOL Delta** 1D `.jdf` datasets (FID or processed spectra, direct or `.zip`);
//! - **Magritek Spinsolve** 1D folders (`acqu.par` + `data.1d` / `fid.1d` / `spectrum.1d`, direct or `.zip`);
//! - **CSV / TSV** 1D spectra (`.csv`, `.tsv`) with delimiter/header auto-detection;
//! - **Bruker 2D** folders (`acqus` + `acqu2s` + `ser` or `pdata/<n>/2rr`, direct or `.zip`);
//! - **Varian / Agilent 2D** folders (`procpar` with `ni >= 2` + `fid`, direct or `.zip`);
//! - **NMRPipe 2D** files (`.ft2` or NMRPipe-magic `.dat`, direct or `.zip`);
//! - **LC-MS / HRMS `.mzML`** runs (direct or `.zip`).
//!
//! All 1D frequency-domain outputs are normalized to standard monotonically descending NMR chemical
//! shift ordering (high ppm → low ppm), strictly bounded in size, and free of panics on malformed
//! inputs.

use std::collections::BTreeMap;
use std::fs;
use std::io::Read as _;
use std::path::{Component, Path, PathBuf};

use nmr_dsp::{DspRecipe1D, Pipeline1D};
use serde::{Deserialize, Serialize};
use spectra_io::bruker::{AcquisitionParams, ByteOrder, RawDigests, SampleType, sha256_hex};
use spectra_io::bruker2d::{Bruker2D, Experiment2DType, is_2d_experiment_dir};
use spectra_io::csv_spectrum::CsvSpectrum1D;
use spectra_io::jcamp::JcampSpectrum1D;
use spectra_io::jeol_jdf::{JEOL_MAGIC, JeolJdf1D, JeolParam};
use spectra_io::magritek::Magritek1D;
use spectra_io::mzml::MzmlRun;
use spectra_io::nmrpipe2d::{NMRPIPE_HEADER_BYTES, NmrPipe2D};
use spectra_io::varian::{MAX_PROCPAR_BYTES, Varian1D, parse_procpar};
use spectra_io::varian2d::Varian2D;
use spectra_io::{Bruker1D, Complex64, path_exists, path_is_dir, path_is_file};
use uuid::Uuid;

use crate::bruker_import;

/// Maximum number of spectral points accepted in a single imported 1D spectrum (`2,097,152`).
pub const MAX_IMPORT_POINTS: usize = 2_097_152;

/// Maximum directory recursion depth when scanning folders for vendor datasets.
const MAX_SCAN_DEPTH: usize = 4;

/// Maximum directory entries inspected during format detection to bound latency on huge folders.
const MAX_SCAN_DIRS: usize = 256;

/// Maximum ZIP entries inspected during lightweight format detection (matches `bruker_import`).
const MAX_ZIP_INSPECT_ENTRIES: usize = 4_096;

/// Maximum `procpar` bytes inspected inside a `.zip` to distinguish Varian 1D vs 2D.
const MAX_ZIP_PROCPAR_INSPECT_BYTES: usize = 2 * 1024 * 1024;

/// `FDFLTFORMAT` constant in an NMRPipe 2048-byte float header (`0xEEEE_EEEE` as `f32`).
const NMRPIPE_FLT_FORMAT_IEEE: f32 = 4_008_636_160.0;
/// `FDFLTORDER` constant in an NMRPipe 2048-byte float header.
const NMRPIPE_FLT_ORDER: f32 = 2.345;

/// Auto-detected 1D/2D NMR or LC-MS vendor/exchange format.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DetectedVendorFormat {
    Bruker,
    JcampDx,
    VarianAgilent,
    CsvTsv,
    JeolJdf,
    MagritekSpinsolve,
    Bruker2D,
    Varian2D,
    NmrPipe2D,
    MzmlLcMs,
}

impl DetectedVendorFormat {
    /// Human-readable display label for UI badges and toast notifications.
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::Bruker => "Bruker 1D",
            Self::JcampDx => "JCAMP-DX",
            Self::VarianAgilent => "Varian / Agilent",
            Self::CsvTsv => "CSV / TSV",
            Self::JeolJdf => "JEOL Delta (.jdf)",
            Self::MagritekSpinsolve => "Magritek Spinsolve",
            Self::Bruker2D => "Bruker 2D",
            Self::Varian2D => "Varian / Agilent 2D",
            Self::NmrPipe2D => "NMRPipe 2D",
            Self::MzmlLcMs => "LC-MS / HRMS (.mzML)",
        }
    }

    /// Returns `true` when this format represents a 1D NMR spectrum.
    #[must_use]
    pub const fn is_1d(self) -> bool {
        matches!(
            self,
            Self::Bruker
                | Self::JcampDx
                | Self::VarianAgilent
                | Self::CsvTsv
                | Self::JeolJdf
                | Self::MagritekSpinsolve
        )
    }

    /// Returns `true` when this format represents a 2D NMR dataset.
    #[must_use]
    pub const fn is_2d(self) -> bool {
        matches!(self, Self::Bruker2D | Self::Varian2D | Self::NmrPipe2D)
    }

    /// Returns `true` when this format represents an LC-MS / HRMS run.
    #[must_use]
    pub const fn is_lcms(self) -> bool {
        matches!(self, Self::MzmlLcMs)
    }
}

/// Unified loaded 2D NMR dataset from Bruker 2D, Varian / Agilent 2D, or NMRPipe 2D.
#[derive(Debug, Clone)]
pub enum ImportedSpectrum2D {
    Bruker {
        vendor: DetectedVendorFormat,
        title: String,
        source_label: String,
        dataset: Box<Bruker2D>,
    },
    Varian {
        vendor: DetectedVendorFormat,
        title: String,
        source_label: String,
        dataset: Box<Varian2D>,
    },
    NmrPipe {
        vendor: DetectedVendorFormat,
        title: String,
        source_label: String,
        dataset: Box<NmrPipe2D>,
    },
}

impl ImportedSpectrum2D {
    #[must_use]
    pub const fn vendor(&self) -> DetectedVendorFormat {
        match self {
            Self::Bruker { vendor, .. }
            | Self::Varian { vendor, .. }
            | Self::NmrPipe { vendor, .. } => *vendor,
        }
    }

    #[must_use]
    pub fn title(&self) -> &str {
        match self {
            Self::Bruker { title, .. }
            | Self::Varian { title, .. }
            | Self::NmrPipe { title, .. } => title,
        }
    }

    #[must_use]
    pub fn source_label(&self) -> &str {
        match self {
            Self::Bruker { source_label, .. }
            | Self::Varian { source_label, .. }
            | Self::NmrPipe { source_label, .. } => source_label,
        }
    }

    #[must_use]
    pub fn f2_nucleus(&self) -> String {
        match self {
            Self::Bruker { dataset, .. } => {
                if let Some(ref proc) = dataset.processed
                    && !proc.f2_nucleus.trim().is_empty()
                {
                    return proc.f2_nucleus.clone();
                }
                let n = dataset.acqus.nuc1.trim().trim_matches(['<', '>']);
                if n.is_empty() {
                    "1H".to_owned()
                } else {
                    n.to_owned()
                }
            }
            Self::Varian { dataset, .. } => {
                if dataset.f2.nucleus.trim().is_empty() {
                    "1H".to_owned()
                } else {
                    dataset.f2.nucleus.clone()
                }
            }
            Self::NmrPipe { dataset, .. } => {
                if dataset.header.f2.label.trim().is_empty() {
                    "1H".to_owned()
                } else {
                    dataset.header.f2.label.clone()
                }
            }
        }
    }

    #[must_use]
    pub fn f1_nucleus(&self) -> String {
        match self {
            Self::Bruker { dataset, .. } => {
                if let Some(ref proc) = dataset.processed
                    && !proc.f1_nucleus.trim().is_empty()
                {
                    return proc.f1_nucleus.clone();
                }
                let n = dataset.acqu2s.nuc1.trim().trim_matches(['<', '>']);
                if n.is_empty() {
                    "13C".to_owned()
                } else {
                    n.to_owned()
                }
            }
            Self::Varian { dataset, .. } => {
                if dataset.f1.nucleus.trim().is_empty() {
                    "13C".to_owned()
                } else {
                    dataset.f1.nucleus.clone()
                }
            }
            Self::NmrPipe { dataset, .. } => {
                if dataset.header.f1.label.trim().is_empty() {
                    "13C".to_owned()
                } else {
                    dataset.header.f1.label.clone()
                }
            }
        }
    }

    #[must_use]
    pub fn f2_mhz(&self) -> f64 {
        match self {
            Self::Bruker { dataset, .. } => dataset.acqus.sfo1,
            Self::Varian { dataset, .. } => dataset.f2.freq_mhz,
            Self::NmrPipe { dataset, .. } => dataset.header.f2.obs_mhz,
        }
    }

    #[must_use]
    pub fn f1_mhz(&self) -> f64 {
        match self {
            Self::Bruker { dataset, .. } => dataset.acqu2s.sfo1,
            Self::Varian { dataset, .. } => dataset.f1.freq_mhz,
            Self::NmrPipe { dataset, .. } => dataset.header.f1.obs_mhz,
        }
    }

    #[must_use]
    pub fn solvent(&self) -> Option<String> {
        match self {
            Self::Bruker { dataset, .. } => {
                let s = dataset.acqus.solvent.trim().trim_matches(['<', '>']);
                (!s.is_empty()).then(|| s.to_owned())
            }
            Self::Varian { dataset, .. } => dataset.params.solvent.clone(),
            Self::NmrPipe { .. } => None,
        }
    }

    #[must_use]
    pub fn pulprog(&self) -> Option<String> {
        match self {
            Self::Bruker { dataset, .. } => {
                let p = dataset.acqus.pulprog.trim();
                (!p.is_empty()).then(|| p.to_owned())
            }
            Self::Varian { dataset, .. } => {
                let p = dataset.params.seqfil.trim();
                (!p.is_empty()).then(|| p.to_owned())
            }
            Self::NmrPipe { .. } => None,
        }
    }

    #[must_use]
    pub fn experiment_label(&self) -> String {
        match self {
            Self::Bruker { dataset, .. } => match dataset.experiment_type {
                Experiment2DType::COSY => "COSY",
                Experiment2DType::TOCSY => "TOCSY",
                Experiment2DType::NOESY => "NOESY",
                Experiment2DType::ROESY => "ROESY",
                Experiment2DType::HSQC => "HSQC",
                Experiment2DType::MultiplicityEditedHSQC => "HSQC-ED",
                Experiment2DType::HMBC => "HMBC",
                Experiment2DType::DOSY => "DOSY",
                Experiment2DType::Pseudo2D => "Pseudo-2D",
                Experiment2DType::Unknown2D => "2D",
            }
            .to_owned(),
            Self::Varian { dataset, .. } => {
                let seq = dataset.params.seqfil.to_ascii_lowercase();
                if seq.contains("hsqc") {
                    "HSQC".to_owned()
                } else if seq.contains("hmbc") {
                    "HMBC".to_owned()
                } else if seq.contains("cosy") {
                    "COSY".to_owned()
                } else if seq.contains("tocsy") {
                    "TOCSY".to_owned()
                } else if seq.contains("noesy") {
                    "NOESY".to_owned()
                } else if seq.contains("roesy") {
                    "ROESY".to_owned()
                } else {
                    "2D".to_owned()
                }
            }
            Self::NmrPipe { dataset, .. } => {
                let f1 = dataset.header.f1.label.to_ascii_uppercase();
                let f2 = dataset.header.f2.label.to_ascii_uppercase();
                if f1.contains("13C") || f1.contains('C') {
                    "HSQC".to_owned()
                } else if f1.contains("15N") || f1.contains('N') {
                    "1H-15N HSQC".to_owned()
                } else if f1 == f2 && !f1.is_empty() {
                    "COSY".to_owned()
                } else {
                    "2D".to_owned()
                }
            }
        }
    }
}

/// Loaded HUPO-PSI `.mzML` LC-MS / HRMS run returned by [`load_multi_vendor_mzml`].
#[derive(Debug, Clone)]
pub struct ImportedLcMsRun {
    pub vendor: DetectedVendorFormat,
    pub title: String,
    pub source_label: String,
    pub run: MzmlRun,
}

/// Polymorphic container returned by [`load_multi_vendor_any`] for any supported 1D/2D NMR or LC-MS source.
#[derive(Debug, Clone)]
pub enum ImportedMultiVendorData {
    Spectrum1D(Box<ImportedSpectrum1D>),
    Spectrum2D(Box<ImportedSpectrum2D>),
    LcMs(Box<ImportedLcMsRun>),
}

/// Normalized vendor-agnostic 1D NMR spectrum container returned by [`load_multi_vendor_1d`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ImportedSpectrum1D {
    pub vendor: DetectedVendorFormat,
    pub title: String,
    pub nucleus: String,
    pub spectrometer_mhz: f64,
    pub solvent: Option<String>,
    pub ppm_axis: Vec<f64>,
    pub intensities: Vec<f64>,
    pub is_frequency_domain: bool,
    pub raw_fid_re: Option<Vec<f64>>,
    pub raw_fid_im: Option<Vec<f64>>,
    pub sweep_width_hz: Option<f64>,
    pub o1p_ppm: Option<f64>,
    #[serde(default)]
    pub pulprog: Option<String>,
    #[serde(default)]
    pub te_kelvin: Option<f64>,
    pub source_label: String,
}

/// RAII temporary directory cleanup guard for extracted `.zip` archives.
struct TempDirGuard(PathBuf);

impl Drop for TempDirGuard {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// Finds a direct child matching `target` (exact fast-path, then ASCII case-insensitive fallback).
fn find_child_ci(dir: &Path, target: &str) -> Option<PathBuf> {
    let exact = dir.join(target);
    if path_exists(&exact) {
        return Some(exact);
    }
    let rd = fs::read_dir(dir).ok()?;
    for entry in rd.filter_map(Result::ok) {
        if entry
            .file_name()
            .to_str()
            .is_some_and(|n| n.eq_ignore_ascii_case(target))
        {
            return Some(entry.path());
        }
    }
    None
}

fn has_file_ci(dir: &Path, target: &str) -> bool {
    find_child_ci(dir, target).is_some_and(|p| path_is_file(&p))
}

/// Checks whether a `procpar` text describes a 2D Varian/Agilent experiment (`ni >= 2` and `sw1 > 0`).
fn procpar_text_is_2d(text: &str) -> bool {
    let Ok(params) = parse_procpar(text) else {
        return false;
    };
    let ni = params
        .raw
        .get("ni")
        .and_then(|v| v.first())
        .and_then(|s| s.trim().parse::<usize>().ok())
        .unwrap_or(0);
    if ni < 2 {
        return false;
    }
    let sw1 = params
        .raw
        .get("sw1")
        .and_then(|v| v.first())
        .and_then(|s| s.trim().parse::<f64>().ok())
        .unwrap_or(0.0);
    sw1.is_finite() && sw1 > 0.0
}

fn procpar_file_is_2d(procpar_path: &Path) -> bool {
    let Ok(file) = fs::File::open(procpar_path) else {
        return false;
    };
    let mut buf = Vec::new();
    if file
        .take(MAX_PROCPAR_BYTES as u64 + 1)
        .read_to_end(&mut buf)
        .is_err()
        || buf.len() > MAX_PROCPAR_BYTES
    {
        return false;
    }
    let text: String = buf.iter().map(|&b| char::from(b)).collect();
    procpar_text_is_2d(&text)
}

/// Returns `true` when `dir` is a Varian/Agilent 2D experiment folder (`procpar` with `ni >= 2` + `fid`).
fn is_varian_2d_experiment_dir(dir: &Path) -> bool {
    if !path_is_dir(dir) || !has_file_ci(dir, "fid") {
        return false;
    }
    let Some(procpar) = find_child_ci(dir, "procpar").filter(|p| path_is_file(p)) else {
        return false;
    };
    procpar_file_is_2d(&procpar)
}

/// Returns `true` when `dir` is a Varian/Agilent 1D experiment folder (`procpar` + `fid`, not 2D).
fn is_varian_experiment_dir(dir: &Path) -> bool {
    path_is_dir(dir)
        && has_file_ci(dir, "procpar")
        && has_file_ci(dir, "fid")
        && !is_varian_2d_experiment_dir(dir)
}

/// Returns `true` when `dir` is a Magritek Spinsolve 1D folder (`acqu.par` + `.1d` or JCAMP data).
fn is_magritek_experiment_dir(dir: &Path) -> bool {
    if !path_is_dir(dir) || !has_file_ci(dir, "acqu.par") {
        return false;
    }
    if has_file_ci(dir, "data.1d")
        || has_file_ci(dir, "fid.1d")
        || has_file_ci(dir, "spectrum.1d")
        || has_file_ci(dir, "spectrum_processed.1d")
    {
        return true;
    }
    let Ok(rd) = fs::read_dir(dir) else {
        return false;
    };
    rd.filter_map(Result::ok).any(|e| {
        let p = e.path();
        path_is_file(&p)
            && p.extension()
                .and_then(|ext| ext.to_str())
                .is_some_and(|ext| {
                    ext.eq_ignore_ascii_case("1d")
                        || ext.eq_ignore_ascii_case("dx")
                        || ext.eq_ignore_ascii_case("jdx")
                })
    })
}

/// Returns `true` when `path` starts with the 8-byte JEOL Delta `.jdf` magic (`JEOL.NMR`).
fn has_jeol_magic(path: &Path) -> bool {
    let Ok(mut file) = fs::File::open(path) else {
        return false;
    };
    let mut magic = [0u8; 8];
    file.read_exact(&mut magic).is_ok() && &magic == JEOL_MAGIC
}

/// Returns `true` when `path` has a valid 2048-byte 2D NMRPipe header (`FDFLTFORMAT`/`FDFLTORDER`).
fn has_nmrpipe_2d_magic(path: &Path) -> bool {
    let Ok(mut file) = fs::File::open(path) else {
        return false;
    };
    let mut head = [0u8; NMRPIPE_HEADER_BYTES];
    if file.read_exact(&mut head).is_err() {
        return false;
    }
    let check_order = |be: bool| -> bool {
        let word = |idx: usize| -> f32 {
            let off = idx * 4;
            let raw = [head[off], head[off + 1], head[off + 2], head[off + 3]];
            if be {
                f32::from_be_bytes(raw)
            } else {
                f32::from_le_bytes(raw)
            }
        };
        let flt_fmt = word(1);
        let flt_ord = word(2);
        let dim_count = word(9);
        flt_fmt.is_finite()
            && flt_ord.is_finite()
            && dim_count.is_finite()
            && (flt_fmt - NMRPIPE_FLT_FORMAT_IEEE).abs() <= 256.0
            && (flt_ord - NMRPIPE_FLT_ORDER).abs() < 1e-3
            && (dim_count - 2.0).abs() < 1e-3
    };
    check_order(false) || check_order(true)
}

/// Climbs up to `max_levels` ancestor directories searching for a Bruker 2D experiment folder.
fn climb_to_bruker_2d_dir(start: &Path, max_levels: usize) -> Option<PathBuf> {
    let mut cur = Some(start);
    for _ in 0..=max_levels {
        let p = cur?;
        if path_is_dir(p) && is_2d_experiment_dir(p) {
            return Some(p.to_path_buf());
        }
        cur = p.parent();
    }
    None
}

/// Climbs up to `max_levels` ancestor directories searching for a Bruker 1D experiment folder.
fn climb_to_bruker_dir(start: &Path, max_levels: usize) -> Option<PathBuf> {
    let mut cur = Some(start);
    for _ in 0..=max_levels {
        let p = cur?;
        if path_is_dir(p) && bruker_import::is_experiment_dir(p) {
            return Some(p.to_path_buf());
        }
        cur = p.parent();
    }
    None
}

/// Recursively locates the first directory matching `pred` under `root` within shallow bounds.
fn find_matching_dir(
    root: &Path,
    depth: usize,
    visited: &mut usize,
    pred: &impl Fn(&Path) -> bool,
) -> Option<PathBuf> {
    if depth > MAX_SCAN_DEPTH || *visited >= MAX_SCAN_DIRS {
        return None;
    }
    *visited += 1;
    if pred(root) {
        return Some(root.to_path_buf());
    }
    let Ok(rd) = fs::read_dir(root) else {
        return None;
    };
    let mut children: Vec<PathBuf> = rd
        .filter_map(Result::ok)
        .map(|e| e.path())
        .filter(|p| {
            path_is_dir(p)
                && p.file_name()
                    .and_then(|n| n.to_str())
                    .is_some_and(|n| !n.starts_with('.') && n != "__MACOSX" && n != "pdata")
        })
        .collect();
    children.sort();
    for child in children {
        if let Some(found) = find_matching_dir(&child, depth + 1, visited, pred) {
            return Some(found);
        }
    }
    None
}

/// Recursively locates the first file matching `pred` under `root` within shallow bounds.
fn find_matching_file(
    root: &Path,
    depth: usize,
    visited: &mut usize,
    pred: &impl Fn(&Path) -> bool,
) -> Option<PathBuf> {
    if depth > MAX_SCAN_DEPTH || *visited >= MAX_SCAN_DIRS {
        return None;
    }
    *visited += 1;
    let Ok(rd) = fs::read_dir(root) else {
        return None;
    };
    let mut entries: Vec<PathBuf> = rd
        .filter_map(Result::ok)
        .map(|e| e.path())
        .filter(|p| {
            p.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| !n.starts_with('.') && n != "__MACOSX")
        })
        .collect();
    entries.sort();
    for p in &entries {
        if path_is_file(p) && pred(p) {
            return Some(p.clone());
        }
    }
    for p in entries {
        if path_is_dir(&p)
            && let Some(found) = find_matching_file(&p, depth + 1, visited, pred)
        {
            return Some(found);
        }
    }
    None
}

/// Recursively locates the first Varian 1D experiment directory (`procpar` + `fid`) under `root`.
fn find_varian_dir(root: &Path, depth: usize, visited: &mut usize) -> Option<PathBuf> {
    find_matching_dir(root, depth, visited, &is_varian_experiment_dir)
}

/// Recursively checks whether `root` contains a Bruker 1D experiment directory within shallow depth.
fn contains_bruker_dir(root: &Path, depth: usize, visited: &mut usize) -> bool {
    find_matching_dir(root, depth, visited, &bruker_import::is_experiment_dir).is_some()
}

/// Lightweight metadata-only ZIP inspection (zero extraction to disk).
fn detect_zip_vendor(zip_path: &Path) -> Option<DetectedVendorFormat> {
    let file = fs::File::open(zip_path).ok()?;
    let mut archive = zip::ZipArchive::new(file).ok()?;
    if archive.len() > MAX_ZIP_INSPECT_ENTRIES {
        return None;
    }

    #[derive(Default)]
    struct DirFlags {
        procpar_index: Option<usize>,
        has_fid: bool,
        has_acqus: bool,
        has_acqu2s: bool,
        has_ser: bool,
        has_1r: bool,
        has_2rr: bool,
        has_procs: bool,
        has_acqu_par: bool,
        has_magritek_data: bool,
    }

    let mut dirs: BTreeMap<PathBuf, DirFlags> = BTreeMap::new();
    let mut has_jdf = false;
    let mut has_mzml = false;
    let mut has_ft2 = false;

    for i in 0..archive.len() {
        let Ok(entry) = archive.by_index_raw(i) else {
            continue;
        };
        if entry.is_dir() {
            continue;
        }
        let Some(rel) = entry.enclosed_name() else {
            continue;
        };
        if rel.components().any(|c| {
            matches!(c, Component::Normal(name) if name == "__MACOSX" || name.to_string_lossy().starts_with("._"))
        }) {
            continue;
        }
        let Some(fname) = rel.file_name().and_then(|n| n.to_str()) else {
            continue;
        };
        let ext_lower = rel
            .extension()
            .and_then(|e| e.to_str())
            .map(str::to_ascii_lowercase);
        match ext_lower.as_deref() {
            Some("jdf") => has_jdf = true,
            Some("mzml") => has_mzml = true,
            Some("ft2") => has_ft2 = true,
            _ => {}
        }

        let parent = rel.parent().map(Path::to_path_buf).unwrap_or_default();
        let flags = dirs.entry(parent).or_default();

        if fname.eq_ignore_ascii_case("procpar") {
            flags.procpar_index = Some(i);
        } else if fname.eq_ignore_ascii_case("fid") {
            flags.has_fid = true;
        } else if fname.eq_ignore_ascii_case("acqus") {
            flags.has_acqus = true;
        } else if fname.eq_ignore_ascii_case("acqu2s") {
            flags.has_acqu2s = true;
        } else if fname.eq_ignore_ascii_case("ser") {
            flags.has_ser = true;
        } else if fname.eq_ignore_ascii_case("1r") {
            flags.has_1r = true;
        } else if fname.eq_ignore_ascii_case("2rr") {
            flags.has_2rr = true;
        } else if fname.eq_ignore_ascii_case("procs") {
            flags.has_procs = true;
        } else if fname.eq_ignore_ascii_case("acqu.par") {
            flags.has_acqu_par = true;
        } else if ext_lower.as_deref() == Some("1d") {
            flags.has_magritek_data = true;
        }
    }

    // Check Bruker 2D (acqus + acqu2s + (ser or descendant pdata/<n>/2rr)).
    for (dir, flags) in &dirs {
        if !(flags.has_acqus && flags.has_acqu2s) {
            continue;
        }
        if flags.has_ser {
            return Some(DetectedVendorFormat::Bruker2D);
        }
        let has_pdata_2rr = dirs.iter().any(|(sub, sf)| {
            sf.has_2rr && sub.strip_prefix(dir).ok().is_some_and(|tail| {
                let mut comps = tail.components();
                matches!(
                    comps.next(),
                    Some(Component::Normal(p)) if p.to_string_lossy().eq_ignore_ascii_case("pdata")
                )
            })
        });
        if has_pdata_2rr {
            return Some(DetectedVendorFormat::Bruker2D);
        }
    }

    // Check Varian (procpar + fid in the same directory; inspect procpar for 2D `ni >= 2`).
    for flags in dirs.values() {
        if let Some(procpar_idx) = flags.procpar_index
            && flags.has_fid
        {
            if let Ok(entry) = archive.by_index(procpar_idx) {
                let mut buf = Vec::new();
                if entry
                    .take(MAX_ZIP_PROCPAR_INSPECT_BYTES as u64 + 1)
                    .read_to_end(&mut buf)
                    .is_ok()
                    && buf.len() <= MAX_ZIP_PROCPAR_INSPECT_BYTES
                {
                    let text: String = buf.iter().map(|&b| char::from(b)).collect();
                    if procpar_text_is_2d(&text) {
                        return Some(DetectedVendorFormat::Varian2D);
                    }
                }
            }
            return Some(DetectedVendorFormat::VarianAgilent);
        }
    }

    // Check Magritek Spinsolve (`acqu.par` + `.1d` file).
    if dirs.values().any(|f| f.has_acqu_par && f.has_magritek_data) {
        return Some(DetectedVendorFormat::MagritekSpinsolve);
    }

    // Check Bruker 1D (acqus + fid in the same directory, or acqus + descendant pdata/<n>/{1r,procs}).
    for (dir, flags) in &dirs {
        if !flags.has_acqus {
            continue;
        }
        if flags.has_fid {
            return Some(DetectedVendorFormat::Bruker);
        }
        let has_pdata_1r = dirs.iter().any(|(sub, sf)| {
            sf.has_1r && sf.has_procs && sub.strip_prefix(dir).ok().is_some_and(|tail| {
                let mut comps = tail.components();
                matches!(
                    comps.next(),
                    Some(Component::Normal(p)) if p.to_string_lossy().eq_ignore_ascii_case("pdata")
                )
            })
        });
        if has_pdata_1r {
            return Some(DetectedVendorFormat::Bruker);
        }
    }

    if has_jdf {
        return Some(DetectedVendorFormat::JeolJdf);
    }
    if has_ft2 {
        return Some(DetectedVendorFormat::NmrPipe2D);
    }
    if has_mzml {
        return Some(DetectedVendorFormat::MzmlLcMs);
    }

    None
}

/// Auto-detects the 1D/2D NMR or LC-MS vendor/exchange format for a file, experiment folder,
/// sample folder, or `.zip` archive without mutating disk state.
#[must_use]
pub fn detect_vendor_format(path: &Path) -> Option<DetectedVendorFormat> {
    let ext = path
        .extension()
        .and_then(|e| e.to_str())
        .map(str::to_ascii_lowercase);
    let fname = path
        .file_name()
        .and_then(|n| n.to_str())
        .map(str::to_ascii_lowercase);

    // Directory checks first (handles 2D folders, `.fid` directories, Magritek, Bruker, `pdata`).
    if path_is_dir(path) {
        if is_2d_experiment_dir(path) {
            return Some(DetectedVendorFormat::Bruker2D);
        }
        if is_varian_2d_experiment_dir(path) {
            return Some(DetectedVendorFormat::Varian2D);
        }
        if is_varian_experiment_dir(path) {
            return Some(DetectedVendorFormat::VarianAgilent);
        }
        if is_magritek_experiment_dir(path) {
            return Some(DetectedVendorFormat::MagritekSpinsolve);
        }
        if bruker_import::is_experiment_dir(path) {
            return Some(DetectedVendorFormat::Bruker);
        }
        if climb_to_bruker_2d_dir(path, 3).is_some() {
            return Some(DetectedVendorFormat::Bruker2D);
        }
        if climb_to_bruker_dir(path, 3).is_some() {
            return Some(DetectedVendorFormat::Bruker);
        }
        let mut visited = 0usize;
        if find_matching_dir(path, 0, &mut visited, &is_2d_experiment_dir).is_some() {
            return Some(DetectedVendorFormat::Bruker2D);
        }
        visited = 0;
        if find_matching_dir(path, 0, &mut visited, &is_varian_2d_experiment_dir).is_some() {
            return Some(DetectedVendorFormat::Varian2D);
        }
        visited = 0;
        if find_varian_dir(path, 0, &mut visited).is_some() {
            return Some(DetectedVendorFormat::VarianAgilent);
        }
        visited = 0;
        if find_matching_dir(path, 0, &mut visited, &is_magritek_experiment_dir).is_some() {
            return Some(DetectedVendorFormat::MagritekSpinsolve);
        }
        visited = 0;
        if contains_bruker_dir(path, 0, &mut visited) {
            return Some(DetectedVendorFormat::Bruker);
        }
        if ext.as_deref() == Some("fid") && has_file_ci(path, "procpar") {
            return Some(DetectedVendorFormat::VarianAgilent);
        }
        return None;
    }

    // Extension-based single-file formats.
    match ext.as_deref() {
        Some("jdf") => return Some(DetectedVendorFormat::JeolJdf),
        Some("mzml") => return Some(DetectedVendorFormat::MzmlLcMs),
        Some("ft2") => return Some(DetectedVendorFormat::NmrPipe2D),
        Some("dat") => {
            if path_is_file(path) && has_nmrpipe_2d_magic(path) {
                return Some(DetectedVendorFormat::NmrPipe2D);
            }
        }
        Some("jdx" | "dx" | "jcamp") => return Some(DetectedVendorFormat::JcampDx),
        Some("csv" | "tsv") => return Some(DetectedVendorFormat::CsvTsv),
        Some("1d") => {
            if path_is_file(path) && path.parent().is_some_and(is_magritek_experiment_dir) {
                return Some(DetectedVendorFormat::MagritekSpinsolve);
            }
        }
        Some("zip") => {
            if path_is_file(path) {
                return detect_zip_vendor(path);
            }
            return None;
        }
        Some("fid") => {
            // Non-existent path ending in `.fid` is conventionally a Varian/Agilent directory.
            if !path_exists(path) {
                return Some(DetectedVendorFormat::VarianAgilent);
            }
        }
        _ => {}
    }

    // File located inside a Magritek, Varian, or Bruker 1D/2D experiment folder.
    if path_is_file(path) {
        if let Some(parent) = path.parent() {
            if (fname.as_deref() == Some("acqu.par") || ext.as_deref() == Some("1d"))
                && is_magritek_experiment_dir(parent)
            {
                return Some(DetectedVendorFormat::MagritekSpinsolve);
            }
            if is_varian_2d_experiment_dir(parent) {
                return Some(DetectedVendorFormat::Varian2D);
            }
            if is_varian_experiment_dir(parent) {
                return Some(DetectedVendorFormat::VarianAgilent);
            }
            if climb_to_bruker_2d_dir(parent, 3).is_some() {
                return Some(DetectedVendorFormat::Bruker2D);
            }
            if climb_to_bruker_dir(parent, 3).is_some() {
                return Some(DetectedVendorFormat::Bruker);
            }
        }
        if has_jeol_magic(path) {
            return Some(DetectedVendorFormat::JeolJdf);
        }
        if has_nmrpipe_2d_magic(path) {
            return Some(DetectedVendorFormat::NmrPipe2D);
        }
    }

    None
}

/// Validates finiteness and bounds, and normalizes `(ppm_axis, intensities)` to monotonically
/// descending chemical shift order (`ppm[0] >= ppm[1] >= ... >= ppm[n-1]`).
fn normalize_descending_ppm(
    mut ppm_axis: Vec<f64>,
    mut intensities: Vec<f64>,
) -> Result<(Vec<f64>, Vec<f64>), String> {
    if ppm_axis.is_empty() || intensities.is_empty() {
        return Err("spectrum contains no data points".into());
    }
    if ppm_axis.len() != intensities.len() {
        return Err(format!(
            "mismatched ppm axis ({}) and intensity ({}) lengths",
            ppm_axis.len(),
            intensities.len()
        ));
    }
    if ppm_axis.len() > MAX_IMPORT_POINTS {
        return Err(format!(
            "spectrum has {} points, exceeding the {MAX_IMPORT_POINTS}-point safety limit",
            ppm_axis.len()
        ));
    }
    if !ppm_axis.iter().all(|v| v.is_finite()) {
        return Err("spectrum ppm axis contains non-finite (NaN/Inf) values".into());
    }
    if !intensities.iter().all(|v| v.is_finite()) {
        return Err("spectrum intensities contain non-finite (NaN/Inf) values".into());
    }

    let is_descending = ppm_axis.windows(2).all(|w| w[0] >= w[1]);
    if is_descending {
        return Ok((ppm_axis, intensities));
    }

    let is_ascending = ppm_axis.windows(2).all(|w| w[0] <= w[1]);
    if is_ascending {
        ppm_axis.reverse();
        intensities.reverse();
        return Ok((ppm_axis, intensities));
    }

    // Unsorted (e.g. out-of-order PEAK TABLE or shuffled CSV): sort stably by ppm descending.
    let mut pairs: Vec<(f64, f64)> = ppm_axis.into_iter().zip(intensities).collect();
    pairs.sort_by(|a, b| b.0.total_cmp(&a.0));
    let (sorted_ppm, sorted_int): (Vec<f64>, Vec<f64>) = pairs.into_iter().unzip();
    Ok((sorted_ppm, sorted_int))
}

/// Builds a uniform monotonically descending DFT-bin ppm axis of length `n`:
/// `ppm[i] = offset_ppm - i * (sw_ppm / n)` (matching `nmr-dsp`'s `Processed1D::ppm_at`).
fn build_descending_ppm_axis(n: usize, offset_ppm: f64, sw_ppm: f64) -> Result<Vec<f64>, String> {
    if n == 0 {
        return Err("cannot build ppm axis for empty spectrum".into());
    }
    if n > MAX_IMPORT_POINTS {
        return Err(format!(
            "spectrum length {n} exceeds the {MAX_IMPORT_POINTS}-point safety limit"
        ));
    }
    if !offset_ppm.is_finite() || !sw_ppm.is_finite() || sw_ppm <= 0.0 {
        return Err(format!(
            "invalid spectral referencing (offset_ppm={offset_ppm}, sw_ppm={sw_ppm})"
        ));
    }
    let step = sw_ppm / (n as f64);
    let mut axis = Vec::with_capacity(n);
    for i in 0..n {
        axis.push(offset_ppm - (i as f64) * step);
    }
    Ok(axis)
}

fn file_stem_or_name(path: &Path) -> String {
    path.file_stem()
        .or_else(|| path.file_name())
        .and_then(|s| s.to_str())
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .unwrap_or("Untitled Spectrum")
        .to_owned()
}

fn filename_display(path: &Path) -> String {
    path.file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("spectrum")
        .to_owned()
}

/// Infers a sensible default nucleus when an exchange format (e.g. CSV/TSV) omits nucleus metadata.
fn infer_nucleus_from_ppm(ppm_axis: &[f64]) -> String {
    if let (Some(&first), Some(&last)) = (ppm_axis.first(), ppm_axis.last()) {
        let span = (first - last).abs();
        let max_abs = first.abs().max(last.abs());
        if span > 40.0 || max_abs > 25.0 {
            return "13C".to_owned();
        }
    }
    "1H".to_owned()
}

fn load_jcamp_1d(path: &Path) -> Result<ImportedSpectrum1D, String> {
    let jcamp = JcampSpectrum1D::read(path)
        .map_err(|e| format!("JCAMP-DX read failed ({}): {e}", path.display()))?;

    let title = if jcamp.title.trim().is_empty() {
        file_stem_or_name(path)
    } else {
        jcamp.title.trim().to_owned()
    };
    let spectrometer_mhz = if jcamp.observe_freq_mhz.is_finite() && jcamp.observe_freq_mhz > 0.0 {
        jcamp.observe_freq_mhz
    } else {
        0.0
    };
    let source_label = format!("JCAMP-DX · {}", filename_display(path));

    if jcamp.is_fid {
        if jcamp.real.is_empty() {
            return Err(format!(
                "JCAMP-DX FID `{}` contains no points",
                path.display()
            ));
        }
        if jcamp.real.len() > MAX_IMPORT_POINTS {
            return Err(format!(
                "JCAMP-DX FID exceeds the {MAX_IMPORT_POINTS}-point safety limit"
            ));
        }
        if !jcamp.real.iter().all(|v| v.is_finite())
            || jcamp
                .imag
                .as_ref()
                .is_some_and(|im| !im.iter().all(|v| v.is_finite()))
        {
            return Err("JCAMP-DX FID contains non-finite values".into());
        }
        let sweep_width_hz = if jcamp.ppm_axis.len() >= 2 {
            let dt = (jcamp.ppm_axis[1] - jcamp.ppm_axis[0]).abs();
            (dt.is_finite() && dt > 0.0)
                .then(|| 1.0 / dt)
                .filter(|v| v.is_finite() && *v > 0.0)
        } else {
            None
        };
        let nucleus = if jcamp.nucleus.trim().is_empty() {
            "1H".to_owned()
        } else {
            jcamp.nucleus.trim().to_owned()
        };
        return Ok(ImportedSpectrum1D {
            vendor: DetectedVendorFormat::JcampDx,
            title,
            nucleus,
            spectrometer_mhz,
            solvent: jcamp.solvent,
            ppm_axis: Vec::new(),
            intensities: Vec::new(),
            is_frequency_domain: false,
            raw_fid_re: Some(jcamp.real),
            raw_fid_im: jcamp.imag,
            sweep_width_hz,
            o1p_ppm: None,
            pulprog: None,
            te_kelvin: None,
            source_label,
        });
    }

    let (ppm_axis, intensities) = normalize_descending_ppm(jcamp.ppm_axis, jcamp.real)?;
    let nucleus = if jcamp.nucleus.trim().is_empty() {
        infer_nucleus_from_ppm(&ppm_axis)
    } else {
        jcamp.nucleus.trim().to_owned()
    };
    let (o1p_ppm, sweep_width_hz) = if ppm_axis.len() >= 2 {
        let hi = ppm_axis[0];
        let lo = ppm_axis[ppm_axis.len() - 1];
        let center = 0.5 * hi + 0.5 * lo;
        let o1p = center.is_finite().then_some(center);
        let sw_hz = (spectrometer_mhz.is_finite() && spectrometer_mhz > 0.0)
            .then(|| (hi - lo).abs() * spectrometer_mhz)
            .filter(|v| v.is_finite() && *v > 0.0);
        (o1p, sw_hz)
    } else {
        (ppm_axis.first().copied().filter(|v| v.is_finite()), None)
    };

    Ok(ImportedSpectrum1D {
        vendor: DetectedVendorFormat::JcampDx,
        title,
        nucleus,
        spectrometer_mhz,
        solvent: jcamp.solvent,
        ppm_axis,
        intensities,
        is_frequency_domain: true,
        raw_fid_re: None,
        raw_fid_im: None,
        sweep_width_hz,
        o1p_ppm,
        pulprog: None,
        te_kelvin: None,
        source_label,
    })
}

fn load_csv_tsv_1d(path: &Path) -> Result<ImportedSpectrum1D, String> {
    let csv = CsvSpectrum1D::read(path)
        .map_err(|e| format!("CSV/TSV read failed ({}): {e}", path.display()))?;
    let (ppm_axis, intensities) = normalize_descending_ppm(csv.ppm_axis, csv.real)?;
    let title = if csv.title.trim().is_empty() {
        file_stem_or_name(path)
    } else {
        csv.title.trim().to_owned()
    };
    let nucleus = infer_nucleus_from_ppm(&ppm_axis);
    let o1p_ppm = if ppm_axis.len() >= 2 {
        let c = 0.5 * ppm_axis[0] + 0.5 * ppm_axis[ppm_axis.len() - 1];
        c.is_finite().then_some(c)
    } else {
        ppm_axis.first().copied().filter(|v| v.is_finite())
    };

    Ok(ImportedSpectrum1D {
        vendor: DetectedVendorFormat::CsvTsv,
        title,
        nucleus,
        spectrometer_mhz: 0.0,
        solvent: None,
        ppm_axis,
        intensities,
        is_frequency_domain: true,
        raw_fid_re: None,
        raw_fid_im: None,
        sweep_width_hz: None,
        o1p_ppm,
        pulprog: None,
        te_kelvin: None,
        source_label: format!("CSV/TSV · {}", filename_display(path)),
    })
}

fn load_varian_1d(path: &Path) -> Result<ImportedSpectrum1D, String> {
    let is_zip = path_is_file(path)
        && path
            .extension()
            .and_then(|e| e.to_str())
            .is_some_and(|e| e.eq_ignore_ascii_case("zip"));

    let _temp_guard: Option<TempDirGuard>;
    let search_root: PathBuf;

    if is_zip {
        let extracted = bruker_import::extract_zip(path)?;
        search_root = extracted.clone();
        _temp_guard = Some(TempDirGuard(extracted));
    } else if path_is_file(path) {
        let parent = path
            .parent()
            .ok_or_else(|| format!("cannot determine parent folder of `{}`", path.display()))?;
        search_root = parent.to_path_buf();
        _temp_guard = None;
    } else {
        search_root = path.to_path_buf();
        _temp_guard = None;
    }

    let mut visited = 0usize;
    let varian_dir = find_varian_dir(&search_root, 0, &mut visited).ok_or_else(|| {
        format!(
            "No Varian / Agilent 1D experiment (`procpar` + `fid`) found in `{}`",
            path.display()
        )
    })?;

    let varian = Varian1D::read(&varian_dir).map_err(|e| {
        format!(
            "Varian / Agilent read failed ({}): {e}",
            varian_dir.display()
        )
    })?;
    if varian.fid.is_empty() {
        return Err(format!(
            "Varian / Agilent dataset `{}` contains zero data points",
            varian_dir.display()
        ));
    }
    if varian.fid.len() > MAX_IMPORT_POINTS {
        return Err(format!(
            "Varian / Agilent dataset has {} points, exceeding the {MAX_IMPORT_POINTS}-point limit",
            varian.fid.len()
        ));
    }

    let title = varian
        .params
        .raw
        .get("samplename")
        .or_else(|| varian.params.raw.get("comment"))
        .and_then(|v| v.first())
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(str::to_owned)
        .unwrap_or_else(|| file_stem_or_name(&varian_dir));

    let nucleus = if varian.nucleus.trim().is_empty() {
        "1H".to_owned()
    } else {
        varian.nucleus.trim().to_owned()
    };
    let bf1 = varian
        .params
        .reffrq
        .filter(|v| v.is_finite() && *v > 0.0)
        .unwrap_or(varian.sfrq);
    let sw_hz_opt = (varian.sw_hz.is_finite() && varian.sw_hz > 0.0).then_some(varian.sw_hz);
    let sw_ppm_raw = if bf1.is_finite() && bf1 > 0.0 && sw_hz_opt.is_some() {
        let raw = varian.sw_hz / bf1;
        if raw.is_finite() && raw > 0.0 {
            raw
        } else {
            0.0
        }
    } else {
        0.0
    };
    let o1p_ppm = (sw_ppm_raw.is_finite() && sw_ppm_raw > 0.0 && varian.offset_ppm.is_finite())
        .then_some(varian.offset_ppm - 0.5 * sw_ppm_raw)
        .filter(|v| v.is_finite());

    let source_label = format!("Varian / Agilent · {}", filename_display(path));
    let pulprog =
        (!varian.params.seqfil.trim().is_empty()).then(|| varian.params.seqfil.trim().to_owned());
    let te_kelvin = varian
        .params
        .temp_celsius
        .filter(|t| t.is_finite())
        .map(|c| c + 273.15);

    // If the binary `fid` already carries a frequency-domain spectrum (`S_SPEC` bit), expose it directly.
    if varian.is_spectrum {
        let fid_re: Vec<f64> = varian.fid.iter().map(|c| c.re).collect();
        let ppm_axis = build_descending_ppm_axis(fid_re.len(), varian.offset_ppm, sw_ppm_raw)?;
        let (ppm_axis, intensities) = normalize_descending_ppm(ppm_axis, fid_re)?;
        return Ok(ImportedSpectrum1D {
            vendor: DetectedVendorFormat::VarianAgilent,
            title,
            nucleus,
            spectrometer_mhz: bf1,
            solvent: varian.solvent,
            ppm_axis,
            intensities,
            is_frequency_domain: true,
            raw_fid_re: None,
            raw_fid_im: None,
            sweep_width_hz: sw_hz_opt,
            o1p_ppm,
            pulprog,
            te_kelvin,
            source_label,
        });
    }

    // Standard raw Varian FID: delegate frequency orientation EXCLUSIVELY to
    // `Varian1D::to_bruker_compat` (NEVER conjugate here so we cannot double-conjugate!).
    // Retaining `compat.fid` ensures downstream `nmr-dsp` reprocessing uses the exact same
    // Bruker-oriented complex FID sign as the initial processed trace.
    let mut ppm_axis = Vec::new();
    let mut intensities = Vec::new();
    let mut is_frequency_domain = false;
    let mut final_o1p = o1p_ppm;

    let (fid_re, fid_im): (Vec<f64>, Vec<f64>) = if let Ok(compat) = varian.to_bruker_compat() {
        let re = compat.fid.iter().map(|c| c.re).collect();
        let im = compat.fid.iter().map(|c| c.im).collect();
        let recipe = DspRecipe1D::for_experiment(&compat);
        let mut pipeline = Pipeline1D::new();
        if let Ok(processed) = pipeline.process_bruker(&compat, &recipe)
            && !processed.real.is_empty()
            && processed.real.len() <= MAX_IMPORT_POINTS
            && let Ok(axis) = build_descending_ppm_axis(
                processed.real.len(),
                processed.offset_ppm,
                processed.sw_ppm,
            )
            && let Ok((norm_ppm, norm_int)) =
                normalize_descending_ppm(axis, processed.real.to_vec())
        {
            ppm_axis = norm_ppm;
            intensities = norm_int;
            is_frequency_domain = true;
            final_o1p = o1p_ppm.or_else(|| {
                let c = processed.offset_ppm - 0.5 * processed.sw_ppm;
                c.is_finite().then_some(c)
            });
        }
        (re, im)
    } else {
        // Fallback when `to_bruker_compat` fails: still conjugate raw Varian FID imaginary
        // components once into Bruker orientation when `!varian.is_spectrum`.
        let mut fallback_fid = varian.fid.clone();
        if !varian.is_spectrum {
            spectra_io::varian2d::apply_varian_quadrature_sign(&mut fallback_fid, true);
        }
        (
            fallback_fid.iter().map(|c| c.re).collect(),
            fallback_fid.iter().map(|c| c.im).collect(),
        )
    };

    Ok(ImportedSpectrum1D {
        vendor: DetectedVendorFormat::VarianAgilent,
        title,
        nucleus,
        spectrometer_mhz: bf1,
        solvent: varian.solvent,
        ppm_axis,
        intensities,
        is_frequency_domain,
        raw_fid_re: Some(fid_re),
        raw_fid_im: Some(fid_im),
        sweep_width_hz: sw_hz_opt,
        o1p_ppm: final_o1p,
        pulprog,
        te_kelvin,
        source_label,
    })
}

/// Builds an in-memory [`Bruker1D`] container for an already Bruker-oriented complex FID
/// (e.g., JEOL `.jdf` or Magritek Spinsolve) so `Pipeline1D` can process it directly.
#[allow(clippy::too_many_arguments)]
fn build_bruker_compat_from_fid(
    source_path: &Path,
    title: &str,
    nucleus: &str,
    solvent: Option<&str>,
    sf_mhz: f64,
    sw_hz: f64,
    o1p_ppm: f64,
    grpdly: Option<f64>,
    fid: Vec<Complex64>,
) -> Result<Bruker1D, String> {
    if fid.is_empty()
        || !(sf_mhz.is_finite() && sf_mhz > 0.0)
        || !(sw_hz.is_finite() && sw_hz > 0.0)
    {
        return Err("invalid FID parameters for DSP processing".into());
    }
    let sw_ppm = sw_hz / sf_mhz;
    let o1p = if o1p_ppm.is_finite() { o1p_ppm } else { 0.0 };
    let o1 = o1p * sf_mhz;
    let sfo1 = sf_mhz + o1 * 1e-6;
    let td = fid.len().saturating_mul(2);
    let eff_grpdly = grpdly.filter(|g| g.is_finite() && *g > 0.0);
    // Use DIGMOD=3 with impulse guard when a vendor digital-filter group delay is present.
    let digmod = if eff_grpdly.is_some() { 3 } else { 0 };
    let solvent_str = solvent.unwrap_or("").trim();

    let tmp_dir = std::env::temp_dir().join(format!(
        "bondsmith_vendor_compat_{}_{}",
        std::process::id(),
        Uuid::now_v7()
    ));
    fs::create_dir_all(&tmp_dir).map_err(|e| format!("create compat temp dir: {e}"))?;
    let _guard = TempDirGuard(tmp_dir.clone());

    let acqus_text = format!(
        "##TITLE= {}\n\
         ##$TD= {}\n\
         ##$DTYPA= 2\n\
         ##$BYTORDA= 0\n\
         ##$NC= 0\n\
         ##$SW= {:.12}\n\
         ##$SW_h= {:.12}\n\
         ##$SFO1= {:.12}\n\
         ##$BF1= {:.12}\n\
         ##$O1= {:.12}\n\
         ##$O1P= {:.12}\n\
         ##$DIGMOD= {}\n\
         ##$GRPDLY= {:.6}\n\
         ##$AQ_mod= 3\n\
         ##$NUC1= <{}>\n\
         ##$SOLVENT= <{}>\n\
         ##$PULPROG= <zg30>\n\
         ##END=\n",
        title.replace(['\r', '\n'], " "),
        td,
        sw_ppm,
        sw_hz,
        sfo1,
        sf_mhz,
        o1,
        o1p,
        digmod,
        eff_grpdly.unwrap_or(0.0),
        nucleus,
        solvent_str,
    );
    fs::write(tmp_dir.join("acqus"), acqus_text.as_bytes())
        .map_err(|e| format!("write compat acqus: {e}"))?;
    fs::write(tmp_dir.join("fid"), [0u8; 16]).map_err(|e| format!("write compat fid: {e}"))?;

    let mut bruker =
        Bruker1D::read(&tmp_dir).map_err(|e| format!("Bruker1D compat init failed: {e}"))?;
    bruker.dir = source_path.to_path_buf();
    bruker.acqus = AcquisitionParams {
        td,
        dtypa: SampleType::F64,
        bytorda: ByteOrder::Little,
        nc: 0,
        sw_ppm,
        sw_hz,
        sfo1,
        bf1: sf_mhz,
        o1,
        o1p,
        dspfvs: 0,
        decim: 0,
        grpdly: Some(eff_grpdly.unwrap_or(0.0)),
        digmod,
        aq_mod: 3,
        nuc1: nucleus.to_owned(),
        solvent: solvent_str.to_owned(),
        pulprog: "zg30".to_owned(),
        te_kelvin: Some(298.15),
    };
    let mut digest_bytes = Vec::with_capacity(fid.len().min(4096) * 16);
    for z in fid.iter().take(4096) {
        digest_bytes.extend_from_slice(&z.re.to_le_bytes());
        digest_bytes.extend_from_slice(&z.im.to_le_bytes());
    }
    let h = sha256_hex(&digest_bytes);
    bruker.fid = fid;
    bruker.processed = None;
    bruker.digests = RawDigests {
        fid_sha256: h.clone(),
        acqus_sha256: sha256_hex(acqus_text.as_bytes()),
        fid_acqus_sha256: h,
    };
    Ok(bruker)
}

fn load_jeol_jdf_1d(path: &Path) -> Result<ImportedSpectrum1D, String> {
    let is_zip = path_is_file(path)
        && path
            .extension()
            .and_then(|e| e.to_str())
            .is_some_and(|e| e.eq_ignore_ascii_case("zip"));

    let _temp_guard: Option<TempDirGuard>;
    let jdf_path: PathBuf;

    if is_zip {
        let extracted = bruker_import::extract_zip(path)?;
        _temp_guard = Some(TempDirGuard(extracted.clone()));
        let mut visited = 0usize;
        jdf_path = find_matching_file(&extracted, 0, &mut visited, &|p| {
            p.extension()
                .and_then(|e| e.to_str())
                .is_some_and(|e| e.eq_ignore_ascii_case("jdf"))
        })
        .ok_or_else(|| format!("No JEOL `.jdf` file found inside `{}`", path.display()))?;
    } else {
        jdf_path = path.to_path_buf();
        _temp_guard = None;
    }

    let jdf = JeolJdf1D::read(&jdf_path)
        .map_err(|e| format!("JEOL .jdf read failed ({}): {e}", jdf_path.display()))?;

    let title = jdf
        .params
        .get("title")
        .and_then(JeolParam::text)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .or_else(|| {
            let t = jdf.header.title.trim();
            (!t.is_empty()).then_some(t)
        })
        .map(str::to_owned)
        .unwrap_or_else(|| file_stem_or_name(&jdf_path));
    let nucleus = if jdf.nucleus.trim().is_empty() {
        infer_nucleus_from_ppm(&jdf.ppm_axis)
    } else {
        jdf.nucleus.trim().to_owned()
    };
    let pulprog = jdf
        .params
        .get("experiment")
        .and_then(JeolParam::text)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(str::to_owned);
    let te_kelvin = jdf
        .params
        .get("temp_get")
        .or_else(|| jdf.params.get("temp_set"))
        .and_then(JeolParam::base_value)
        .filter(|v| v.is_finite() && *v > 0.0)
        .map(|v| if v < 150.0 { v + 273.15 } else { v });
    let source_label = format!("JEOL Delta · {}", filename_display(path));

    let sw_hz_opt = (jdf.sw_hz.is_finite() && jdf.sw_hz > 0.0).then_some(jdf.sw_hz);
    if let Some(spec) = jdf.spectrum {
        let (ppm_axis, intensities) = normalize_descending_ppm(jdf.ppm_axis, spec.real)?;
        let o1p_ppm = jdf.carrier_ppm.filter(|v| v.is_finite()).or_else(|| {
            (ppm_axis.len() >= 2)
                .then(|| 0.5 * ppm_axis[0] + 0.5 * ppm_axis[ppm_axis.len() - 1])
                .filter(|v| v.is_finite())
        });
        return Ok(ImportedSpectrum1D {
            vendor: DetectedVendorFormat::JeolJdf,
            title,
            nucleus,
            spectrometer_mhz: jdf.sfo1_mhz,
            solvent: jdf.solvent,
            ppm_axis,
            intensities,
            is_frequency_domain: true,
            raw_fid_re: None,
            raw_fid_im: None,
            sweep_width_hz: sw_hz_opt,
            o1p_ppm,
            pulprog,
            te_kelvin,
            source_label,
        });
    }

    let fid = jdf.fid.ok_or_else(|| {
        format!(
            "JEOL .jdf `{}` contains neither FID nor spectrum",
            path.display()
        )
    })?;
    if fid.is_empty() {
        return Err(format!(
            "JEOL .jdf FID `{}` contains zero points",
            path.display()
        ));
    }
    if fid.len() > MAX_IMPORT_POINTS {
        return Err(format!(
            "JEOL .jdf FID has {} points, exceeding the {MAX_IMPORT_POINTS}-point safety limit",
            fid.len()
        ));
    }
    if !fid.iter().all(|z| z.re.is_finite() && z.im.is_finite()) {
        return Err("JEOL .jdf FID contains non-finite values".into());
    }

    // `JeolJdf1D::fid` is already Bruker-oriented (`re - i*im`); do NOT conjugate again.
    let fid_re: Vec<f64> = fid.iter().map(|z| z.re).collect();
    let fid_im: Vec<f64> = fid.iter().map(|z| z.im).collect();
    let o1p_opt = jdf.carrier_ppm.filter(|v| v.is_finite()).or_else(|| {
        (jdf.ppm_axis.len() >= 2)
            .then(|| 0.5 * jdf.ppm_axis[0] + 0.5 * jdf.ppm_axis[jdf.ppm_axis.len() - 1])
            .filter(|v| v.is_finite())
    });

    let mut ppm_axis = Vec::new();
    let mut intensities = Vec::new();
    let mut is_frequency_domain = false;
    if let Ok(compat) = build_bruker_compat_from_fid(
        &jdf_path,
        &title,
        &nucleus,
        jdf.solvent.as_deref(),
        jdf.sfo1_mhz,
        jdf.sw_hz,
        o1p_opt.unwrap_or(0.0),
        jdf.digital_filter_points,
        fid,
    ) {
        let recipe = DspRecipe1D::for_experiment(&compat);
        let mut pipeline = Pipeline1D::new();
        if let Ok(processed) = pipeline.process_bruker(&compat, &recipe)
            && !processed.real.is_empty()
            && processed.real.len() <= MAX_IMPORT_POINTS
            && let Ok(axis) = build_descending_ppm_axis(
                processed.real.len(),
                processed.offset_ppm,
                processed.sw_ppm,
            )
            && let Ok((norm_ppm, norm_int)) =
                normalize_descending_ppm(axis, processed.real.to_vec())
        {
            ppm_axis = norm_ppm;
            intensities = norm_int;
            is_frequency_domain = true;
        }
    }

    Ok(ImportedSpectrum1D {
        vendor: DetectedVendorFormat::JeolJdf,
        title,
        nucleus,
        spectrometer_mhz: jdf.sfo1_mhz,
        solvent: jdf.solvent,
        ppm_axis,
        intensities,
        is_frequency_domain,
        raw_fid_re: Some(fid_re),
        raw_fid_im: Some(fid_im),
        sweep_width_hz: sw_hz_opt,
        o1p_ppm: o1p_opt,
        pulprog,
        te_kelvin,
        source_label,
    })
}

fn load_magritek_1d(path: &Path) -> Result<ImportedSpectrum1D, String> {
    let is_zip = path_is_file(path)
        && path
            .extension()
            .and_then(|e| e.to_str())
            .is_some_and(|e| e.eq_ignore_ascii_case("zip"));

    let _temp_guard: Option<TempDirGuard>;
    let target: PathBuf;

    if is_zip {
        let extracted = bruker_import::extract_zip(path)?;
        _temp_guard = Some(TempDirGuard(extracted.clone()));
        let mut visited = 0usize;
        target = find_matching_dir(&extracted, 0, &mut visited, &is_magritek_experiment_dir)
            .ok_or_else(|| {
                format!(
                    "No Magritek Spinsolve folder (`acqu.par` + `.1d`) found inside `{}`",
                    path.display()
                )
            })?;
    } else if path_is_dir(path) {
        let mut visited = 0usize;
        target = find_matching_dir(path, 0, &mut visited, &is_magritek_experiment_dir)
            .unwrap_or_else(|| path.to_path_buf());
        _temp_guard = None;
    } else {
        target = path.to_path_buf();
        _temp_guard = None;
    }

    let mag = Magritek1D::read(&target)
        .map_err(|e| format!("Magritek Spinsolve read failed ({}): {e}", target.display()))?;

    let title = mag
        .params
        .get("Sample")
        .or_else(|| mag.params.get("Title"))
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(str::to_owned)
        .unwrap_or_else(|| {
            if path_is_file(&target) {
                target
                    .parent()
                    .map(file_stem_or_name)
                    .unwrap_or_else(|| file_stem_or_name(&target))
            } else {
                file_stem_or_name(&target)
            }
        });
    let pulprog = mag
        .params
        .get("Protocol")
        .or_else(|| mag.params.get("Experiment"))
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(str::to_owned);
    let source_label = format!("Magritek Spinsolve · {}", filename_display(path));

    let fid_ppm_axis = mag.fid_ppm_axis();
    let (mut ppm_axis, mut intensities, mut is_frequency_domain) = if let Some(spec) = mag.spectrum
    {
        let (p, y) = normalize_descending_ppm(spec.ppm_axis, spec.real)?;
        (p, y, true)
    } else {
        (Vec::new(), Vec::new(), false)
    };

    let sw_hz_opt = (mag.sw_hz.is_finite() && mag.sw_hz > 0.0).then_some(mag.sw_hz);
    let o1p_ppm = mag
        .params
        .lowest_frequency_hz
        .filter(|lo| {
            lo.is_finite()
                && mag.sfo1_mhz.is_finite()
                && mag.sfo1_mhz > 0.0
                && sw_hz_opt.is_some()
        })
        .map(|lo| (lo + 0.5 * mag.sw_hz) / mag.sfo1_mhz)
        .filter(|v| v.is_finite())
        .or_else(|| {
            (ppm_axis.len() >= 2)
                .then(|| 0.5 * ppm_axis[0] + 0.5 * ppm_axis[ppm_axis.len() - 1])
                .filter(|v| v.is_finite())
        });

    let nucleus = if !mag.nucleus.trim().is_empty() {
        mag.nucleus.trim().to_owned()
    } else if !ppm_axis.is_empty() {
        infer_nucleus_from_ppm(&ppm_axis)
    } else if let Some(ref ax) = fid_ppm_axis {
        infer_nucleus_from_ppm(ax)
    } else {
        "1H".to_owned()
    };

    let mut raw_fid_re = None;
    let mut raw_fid_im = None;
    if let Some(fid) = mag.fid {
        if fid.len() > MAX_IMPORT_POINTS {
            return Err(format!(
                "Magritek Spinsolve FID has {} points, exceeding the {MAX_IMPORT_POINTS}-point limit",
                fid.len()
            ));
        }
        if !fid.iter().all(|z| z.re.is_finite() && z.im.is_finite()) {
            return Err("Magritek Spinsolve FID contains non-finite values".into());
        }
        // `Magritek1D::fid` is already Bruker-oriented; do NOT conjugate again.
        raw_fid_re = Some(fid.iter().map(|z| z.re).collect());
        raw_fid_im = Some(fid.iter().map(|z| z.im).collect());

        if !is_frequency_domain
            && !fid.is_empty()
            && let Ok(compat) = build_bruker_compat_from_fid(
                &target,
                &title,
                &nucleus,
                mag.solvent.as_deref(),
                mag.sfo1_mhz,
                mag.sw_hz,
                o1p_ppm.unwrap_or(5.0),
                None,
                fid,
            )
        {
            let recipe = DspRecipe1D::for_experiment(&compat);
            let mut pipeline = Pipeline1D::new();
            if let Ok(processed) = pipeline.process_bruker(&compat, &recipe)
                && !processed.real.is_empty()
                && processed.real.len() <= MAX_IMPORT_POINTS
                && let Ok(axis) = build_descending_ppm_axis(
                    processed.real.len(),
                    processed.offset_ppm,
                    processed.sw_ppm,
                )
                && let Ok((norm_ppm, norm_int)) =
                    normalize_descending_ppm(axis, processed.real.to_vec())
            {
                ppm_axis = norm_ppm;
                intensities = norm_int;
                is_frequency_domain = true;
            }
        }
    }

    if !is_frequency_domain && raw_fid_re.is_none() {
        return Err(format!(
            "Magritek Spinsolve dataset `{}` contained no usable FID or spectrum",
            target.display()
        ));
    }

    Ok(ImportedSpectrum1D {
        vendor: DetectedVendorFormat::MagritekSpinsolve,
        title,
        nucleus,
        spectrometer_mhz: mag.sfo1_mhz,
        solvent: mag.solvent,
        ppm_axis,
        intensities,
        is_frequency_domain,
        raw_fid_re,
        raw_fid_im,
        sweep_width_hz: sw_hz_opt,
        o1p_ppm,
        pulprog,
        te_kelvin: None,
        source_label,
    })
}

fn load_bruker_2d(path: &Path) -> Result<ImportedSpectrum2D, String> {
    let is_zip = path_is_file(path)
        && path
            .extension()
            .and_then(|e| e.to_str())
            .is_some_and(|e| e.eq_ignore_ascii_case("zip"));

    let _temp_guard: Option<TempDirGuard>;
    let exp_dir: PathBuf;

    if is_zip {
        let extracted = bruker_import::extract_zip(path)?;
        _temp_guard = Some(TempDirGuard(extracted.clone()));
        let mut visited = 0usize;
        exp_dir = find_matching_dir(&extracted, 0, &mut visited, &is_2d_experiment_dir)
            .ok_or_else(|| format!("No Bruker 2D experiment found inside `{}`", path.display()))?;
    } else if path_is_file(path) {
        let parent = path
            .parent()
            .ok_or_else(|| format!("cannot determine parent folder of `{}`", path.display()))?;
        exp_dir = climb_to_bruker_2d_dir(parent, 3).ok_or_else(|| {
            format!(
                "No Bruker 2D experiment (`acqus` + `acqu2s` + `ser`/`2rr`) found near `{}`",
                path.display()
            )
        })?;
        _temp_guard = None;
    } else {
        let mut visited = 0usize;
        exp_dir = climb_to_bruker_2d_dir(path, 3)
            .or_else(|| find_matching_dir(path, 0, &mut visited, &is_2d_experiment_dir))
            .ok_or_else(|| {
                format!(
                    "No Bruker 2D experiment (`acqus` + `acqu2s` + `ser`/`2rr`) found in `{}`",
                    path.display()
                )
            })?;
        _temp_guard = None;
    }

    let dataset = Bruker2D::read(&exp_dir)
        .map_err(|e| format!("Bruker 2D read failed ({}): {e}", exp_dir.display()))?;
    let title = file_stem_or_name(&exp_dir);
    let source_label = format!("Bruker 2D · {}", filename_display(&exp_dir));
    Ok(ImportedSpectrum2D::Bruker {
        vendor: DetectedVendorFormat::Bruker2D,
        title,
        source_label,
        dataset: Box::new(dataset),
    })
}

fn load_varian_2d(path: &Path) -> Result<ImportedSpectrum2D, String> {
    let is_zip = path_is_file(path)
        && path
            .extension()
            .and_then(|e| e.to_str())
            .is_some_and(|e| e.eq_ignore_ascii_case("zip"));

    let _temp_guard: Option<TempDirGuard>;
    let search_root: PathBuf;

    if is_zip {
        let extracted = bruker_import::extract_zip(path)?;
        search_root = extracted.clone();
        _temp_guard = Some(TempDirGuard(extracted));
    } else if path_is_file(path) {
        let parent = path
            .parent()
            .ok_or_else(|| format!("cannot determine parent folder of `{}`", path.display()))?;
        search_root = parent.to_path_buf();
        _temp_guard = None;
    } else {
        search_root = path.to_path_buf();
        _temp_guard = None;
    }

    let mut visited = 0usize;
    let varian_dir =
        find_matching_dir(&search_root, 0, &mut visited, &is_varian_2d_experiment_dir).ok_or_else(
            || {
                format!(
                    "No Varian / Agilent 2D experiment (`procpar` with `ni >= 2` + `fid`) found in `{}`",
                    path.display()
                )
            },
        )?;

    let dataset = Varian2D::read(&varian_dir).map_err(|e| {
        format!(
            "Varian / Agilent 2D read failed ({}): {e}",
            varian_dir.display()
        )
    })?;
    let title = dataset
        .params
        .raw
        .get("samplename")
        .or_else(|| dataset.params.raw.get("comment"))
        .and_then(|v| v.first())
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(str::to_owned)
        .unwrap_or_else(|| file_stem_or_name(&varian_dir));
    let source_label = format!("Varian / Agilent 2D · {}", filename_display(path));
    Ok(ImportedSpectrum2D::Varian {
        vendor: DetectedVendorFormat::Varian2D,
        title,
        source_label,
        dataset: Box::new(dataset),
    })
}

fn load_nmrpipe_2d(path: &Path) -> Result<ImportedSpectrum2D, String> {
    let is_zip = path_is_file(path)
        && path
            .extension()
            .and_then(|e| e.to_str())
            .is_some_and(|e| e.eq_ignore_ascii_case("zip"));

    let _temp_guard: Option<TempDirGuard>;
    let pipe_path: PathBuf;

    if is_zip {
        let extracted = bruker_import::extract_zip(path)?;
        _temp_guard = Some(TempDirGuard(extracted.clone()));
        let mut visited = 0usize;
        pipe_path = find_matching_file(&extracted, 0, &mut visited, &|p| {
            p.extension()
                .and_then(|e| e.to_str())
                .is_some_and(|e| e.eq_ignore_ascii_case("ft2"))
                || has_nmrpipe_2d_magic(p)
        })
        .ok_or_else(|| format!("No NMRPipe 2D file found inside `{}`", path.display()))?;
    } else {
        pipe_path = path.to_path_buf();
        _temp_guard = None;
    }

    let dataset = NmrPipe2D::read(&pipe_path)
        .map_err(|e| format!("NMRPipe 2D read failed ({}): {e}", pipe_path.display()))?;
    let title = file_stem_or_name(&pipe_path);
    let source_label = format!("NMRPipe 2D · {}", filename_display(path));
    Ok(ImportedSpectrum2D::NmrPipe {
        vendor: DetectedVendorFormat::NmrPipe2D,
        title,
        source_label,
        dataset: Box::new(dataset),
    })
}

/// Auto-detects and loads a 2D NMR dataset (`Bruker 2D`, `Varian / Agilent 2D`, or `NMRPipe 2D`).
pub fn load_multi_vendor_2d(path: &Path) -> Result<ImportedSpectrum2D, String> {
    if !path_exists(path) {
        return Err(format!("`{}` does not exist", path.display()));
    }
    let Some(format) = detect_vendor_format(path) else {
        return Err(format!(
            "Unsupported or unrecognized 2D NMR source `{}`. Supported 2D formats: \
             Bruker 2D folder/.zip (`acqus` + `acqu2s` + `ser`/`2rr`), \
             Varian/Agilent 2D folder/.zip (`procpar` with `ni >= 2` + `fid`), \
             and NMRPipe 2D (`.ft2`/`.dat`).",
            path.display()
        ));
    };

    match format {
        DetectedVendorFormat::Bruker2D => load_bruker_2d(path),
        DetectedVendorFormat::Varian2D => load_varian_2d(path),
        DetectedVendorFormat::NmrPipe2D => load_nmrpipe_2d(path),
        other => Err(format!(
            "`{}` was detected as {}, which is not a 2D NMR format",
            path.display(),
            other.label()
        )),
    }
}

/// Auto-detects and loads an LC-MS / HRMS `.mzML` run (direct file or `.zip` archive).
pub fn load_multi_vendor_mzml(path: &Path) -> Result<ImportedLcMsRun, String> {
    if !path_exists(path) {
        return Err(format!("`{}` does not exist", path.display()));
    }
    let is_zip = path_is_file(path)
        && path
            .extension()
            .and_then(|e| e.to_str())
            .is_some_and(|e| e.eq_ignore_ascii_case("zip"));

    let _temp_guard: Option<TempDirGuard>;
    let mzml_path: PathBuf;

    if is_zip {
        let extracted = bruker_import::extract_zip(path)?;
        _temp_guard = Some(TempDirGuard(extracted.clone()));
        let mut visited = 0usize;
        mzml_path = find_matching_file(&extracted, 0, &mut visited, &|p| {
            p.extension()
                .and_then(|e| e.to_str())
                .is_some_and(|e| e.eq_ignore_ascii_case("mzml"))
        })
        .ok_or_else(|| format!("No `.mzML` file found inside `{}`", path.display()))?;
    } else {
        mzml_path = path.to_path_buf();
        _temp_guard = None;
    }

    let run = MzmlRun::read(&mzml_path)
        .map_err(|e| format!("LC-MS .mzML read failed ({}): {e}", mzml_path.display()))?;
    let title = if run.run_id.trim().is_empty() {
        file_stem_or_name(&mzml_path)
    } else {
        run.run_id.trim().to_owned()
    };
    let source_label = format!("LC-MS .mzML · {}", filename_display(path));
    Ok(ImportedLcMsRun {
        vendor: DetectedVendorFormat::MzmlLcMs,
        title,
        source_label,
        run,
    })
}

/// Auto-detects ANY supported 1D NMR, 2D NMR, or LC-MS `.mzML` source and dispatches to the
/// appropriate pure-Rust loader.
pub fn load_multi_vendor_any(path: &Path) -> Result<ImportedMultiVendorData, String> {
    if !path_exists(path) {
        return Err(format!("`{}` does not exist", path.display()));
    }
    let Some(format) = detect_vendor_format(path) else {
        return Err(format!(
            "Unsupported or unrecognized spectral source `{}`. Supported formats: \
             Bruker 1D/2D, Varian/Agilent 1D/2D, JEOL `.jdf`, Magritek Spinsolve, \
             NMRPipe 2D (`.ft2`/`.dat`), JCAMP-DX, CSV/TSV, and LC-MS `.mzML`.",
            path.display()
        ));
    };

    if format.is_1d() {
        Ok(ImportedMultiVendorData::Spectrum1D(Box::new(
            load_multi_vendor_1d(path)?,
        )))
    } else if format.is_2d() {
        Ok(ImportedMultiVendorData::Spectrum2D(Box::new(
            load_multi_vendor_2d(path)?,
        )))
    } else {
        Ok(ImportedMultiVendorData::LcMs(Box::new(
            load_multi_vendor_mzml(path)?,
        )))
    }
}

fn load_bruker_1d(path: &Path) -> Result<ImportedSpectrum1D, String> {
    let resolved = bruker_import::resolve_bruker_1d_experiments(path)?;
    let _temp_guard = resolved.temp_dir.map(TempDirGuard);
    let exp_dir = resolved
        .experiments
        .first()
        .ok_or_else(|| format!("No Bruker 1D experiment found in `{}`", path.display()))?;

    let exp = Bruker1D::read_fast(exp_dir)
        .map_err(|e| format!("Bruker 1D read failed ({}): {e}", exp_dir.display()))?;

    let recipe = DspRecipe1D::for_experiment(&exp);
    let mut pipeline = Pipeline1D::new();
    let processed = pipeline.process_bruker(&exp, &recipe).map_err(|e| {
        format!(
            "Bruker 1D DSP processing failed ({}): {e}",
            exp_dir.display()
        )
    })?;

    let ppm_axis =
        build_descending_ppm_axis(processed.real.len(), processed.offset_ppm, processed.sw_ppm)?;
    let (ppm_axis, intensities) = normalize_descending_ppm(ppm_axis, processed.real.to_vec())?;

    let nucleus = {
        let n = exp.acqus.nuc1.trim().trim_matches(['<', '>']);
        if n.is_empty() {
            "1H".to_owned()
        } else {
            n.to_owned()
        }
    };
    let solvent = {
        let s = exp.acqus.solvent.trim().trim_matches(['<', '>']);
        (!s.is_empty()).then(|| s.to_owned())
    };
    let (raw_fid_re, raw_fid_im) = if !exp.fid.is_empty() && exp.fid.len() <= MAX_IMPORT_POINTS {
        (
            Some(exp.fid.iter().map(|c| c.re).collect()),
            Some(exp.fid.iter().map(|c| c.im).collect()),
        )
    } else {
        (None, None)
    };
    let title = file_stem_or_name(exp_dir);
    let o1p_ppm = Some(processed.offset_ppm - 0.5 * processed.sw_ppm);
    let sw_hz = (exp.acqus.sw_hz.is_finite() && exp.acqus.sw_hz > 0.0).then_some(exp.acqus.sw_hz);

    let pulprog =
        (!exp.acqus.pulprog.trim().is_empty()).then(|| exp.acqus.pulprog.trim().to_owned());
    let te_kelvin = exp.acqus.te_kelvin.filter(|t| t.is_finite() && *t > 0.0);

    Ok(ImportedSpectrum1D {
        vendor: DetectedVendorFormat::Bruker,
        title,
        nucleus,
        spectrometer_mhz: processed.sf_mhz,
        solvent,
        ppm_axis,
        intensities,
        is_frequency_domain: true,
        raw_fid_re,
        raw_fid_im,
        sweep_width_hz: sw_hz,
        o1p_ppm,
        pulprog,
        te_kelvin,
        source_label: format!("Bruker 1D · {}", filename_display(exp_dir)),
    })
}

/// Auto-detects the vendor format of `path` and loads a normalized 1D NMR spectrum.
///
/// Handles:
/// - JCAMP-DX (`.jdx`, `.dx`, `.jcamp`)
/// - Varian / Agilent 1D (`.fid` folder, folder containing `procpar` + `fid`, or `.zip` archive)
/// - JEOL Delta 1D (`.jdf` file or `.zip` archive)
/// - Magritek Spinsolve 1D (`acqu.par` + `data.1d` / `spectrum.1d` folder or `.zip` archive)
/// - CSV / TSV (`.csv`, `.tsv`)
/// - Bruker 1D (experiment folder, sample folder, or `.zip` archive)
///
/// Guarantees monotonically descending ppm ordering on frequency-domain spectra, bounded point
/// counts, clean error diagnostics, and zero panics on malformed inputs.
pub fn load_multi_vendor_1d(path: &Path) -> Result<ImportedSpectrum1D, String> {
    if !path_exists(path) {
        return Err(format!("`{}` does not exist", path.display()));
    }
    let Some(format) = detect_vendor_format(path) else {
        return Err(format!(
            "Unsupported or unrecognized 1D NMR source `{}`. Supported 1D formats: \
             Bruker 1D folder/.zip (`acqus` + `fid` or `pdata/1/1r`), JCAMP-DX (`.jdx`/`.dx`/`.jcamp`), \
             Varian/Agilent (`.fid` folder/.zip with `procpar` + `fid`), JEOL `.jdf`, \
             Magritek Spinsolve (`acqu.par` + `.1d`), and CSV/TSV (`.csv`/`.tsv`).",
            path.display()
        ));
    };

    match format {
        DetectedVendorFormat::JcampDx => load_jcamp_1d(path),
        DetectedVendorFormat::VarianAgilent => load_varian_1d(path),
        DetectedVendorFormat::CsvTsv => load_csv_tsv_1d(path),
        DetectedVendorFormat::Bruker => load_bruker_1d(path),
        DetectedVendorFormat::JeolJdf => load_jeol_jdf_1d(path),
        DetectedVendorFormat::MagritekSpinsolve => load_magritek_1d(path),
        DetectedVendorFormat::Bruker2D
        | DetectedVendorFormat::Varian2D
        | DetectedVendorFormat::NmrPipe2D => Err(format!(
            "`{}` is a {} dataset (use load_multi_vendor_2d or load_multi_vendor_any)",
            path.display(),
            format.label()
        )),
        DetectedVendorFormat::MzmlLcMs => Err(format!(
            "`{}` is an {} dataset (use load_multi_vendor_mzml or load_multi_vendor_any)",
            path.display(),
            format.label()
        )),
    }
}

#[cfg(test)]
mod tests {
    use std::collections::HashSet;
    use std::io::Write;
    use std::sync::atomic::{AtomicU64, Ordering};

    use spectra_io::varian::{S_COMPLEX, S_DATA, S_FLOAT};

    use super::*;

    fn scratch_dir(tag: &str) -> PathBuf {
        static SEQ: AtomicU64 = AtomicU64::new(0);
        let id = SEQ.fetch_add(1, Ordering::Relaxed);
        let dir = std::env::temp_dir().join(format!(
            "bondsmith-multi-spec-{tag}-{}-{id}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).expect("create temp test dir");
        dir
    }

    fn write_synthetic_varian_dir(dir: &Path, n_complex: usize) {
        fs::create_dir_all(dir).expect("create varian dir");
        let np = n_complex * 2;
        let procpar = format!(
            "sfrq 1 1 1e9 0 0 2 1 0 1 64\n1 500.13\n0\n\
             sw 1 1 1e6 0 0 2 1 0 1 64\n1 5001.3\n0\n\
             tn 2 2 0 0 0 2 1 0 1 64\n1 \"H1\"\n0\n\
             solvent 2 2 0 0 0 2 1 0 1 64\n1 \"CDCl3\"\n0\n\
             samplename 2 2 0 0 0 2 1 0 1 64\n1 \"Varian Ethanol Test\"\n0\n\
             np 1 1 1e6 0 0 2 1 0 1 64\n1 {np}\n0\n\
             rfl 1 1 1e6 0 0 2 1 0 1 64\n1 0.0\n0\n\
             rfp 1 1 1e6 0 0 2 1 0 1 64\n1 0.0\n0\n"
        );
        fs::write(dir.join("procpar"), procpar).expect("write procpar");

        // Build 32-byte file header + 28-byte block header + f32 complex damped sinusoid.
        let ebytes: i32 = 4;
        let tbytes: i32 = (np as i32) * ebytes;
        let bbytes: i32 = tbytes + 28;
        let status: u16 = S_DATA | S_FLOAT | S_COMPLEX;

        let mut fid = Vec::with_capacity(32 + bbytes as usize);
        fid.extend_from_slice(&1_i32.to_be_bytes()); // nblocks
        fid.extend_from_slice(&1_i32.to_be_bytes()); // ntraces
        fid.extend_from_slice(&(np as i32).to_be_bytes()); // np
        fid.extend_from_slice(&ebytes.to_be_bytes()); // ebytes
        fid.extend_from_slice(&tbytes.to_be_bytes()); // tbytes
        fid.extend_from_slice(&bbytes.to_be_bytes()); // bbytes
        fid.extend_from_slice(&0_i16.to_be_bytes()); // vers_id
        fid.extend_from_slice(&status.to_be_bytes()); // status
        fid.extend_from_slice(&1_i32.to_be_bytes()); // nbheaders

        // 28-byte block header
        fid.extend_from_slice(&0_i16.to_be_bytes()); // scale
        fid.extend_from_slice(&status.to_be_bytes()); // status
        fid.extend_from_slice(&1_i16.to_be_bytes()); // index
        fid.extend_from_slice(&0_i16.to_be_bytes()); // mode
        fid.extend_from_slice(&1_i32.to_be_bytes()); // ctcount
        fid.extend_from_slice(&0.0_f32.to_be_bytes()); // lpval
        fid.extend_from_slice(&0.0_f32.to_be_bytes()); // rpval
        fid.extend_from_slice(&0.0_f32.to_be_bytes()); // lvl
        fid.extend_from_slice(&0.0_f32.to_be_bytes()); // tlt

        let dt = 1.0 / 5001.3_f64;
        let omega = 2.0 * std::f64::consts::PI * 500.0; // +500 Hz offset
        for k in 0..n_complex {
            let t = (k as f64) * dt;
            let env = (-15.0 * t).exp();
            let re = (env * (omega * t).cos()) as f32;
            let im = (env * (omega * t).sin()) as f32;
            fid.extend_from_slice(&re.to_be_bytes());
            fid.extend_from_slice(&im.to_be_bytes());
        }
        fs::write(dir.join("fid"), &fid).expect("write varian fid");
    }

    #[test]
    fn detect_vendor_format_handles_all_supported_formats() {
        let root = scratch_dir("detect");

        // JCAMP-DX extensions
        for ext in ["jdx", "dx", "jcamp"] {
            let p = root.join(format!("sample.{ext}"));
            fs::write(&p, "##TITLE= Test\n##END=\n").unwrap();
            assert_eq!(
                detect_vendor_format(&p),
                Some(DetectedVendorFormat::JcampDx)
            );
        }

        // CSV / TSV extensions
        for ext in ["csv", "tsv"] {
            let p = root.join(format!("trace.{ext}"));
            fs::write(&p, "ppm,intensity\n10.0,1.0\n").unwrap();
            assert_eq!(detect_vendor_format(&p), Some(DetectedVendorFormat::CsvTsv));
        }

        // Varian .fid folder
        let vdir = root.join("ethanol.fid");
        write_synthetic_varian_dir(&vdir, 64);
        assert_eq!(
            detect_vendor_format(&vdir),
            Some(DetectedVendorFormat::VarianAgilent)
        );
        assert_eq!(
            detect_vendor_format(&vdir.join("procpar")),
            Some(DetectedVendorFormat::VarianAgilent)
        );

        // Bruker experiment folder
        let bdir = root.join("exp10");
        fs::create_dir_all(&bdir).unwrap();
        fs::write(bdir.join("acqus"), "##$NUC1= <1H>\n").unwrap();
        fs::write(bdir.join("fid"), [0u8; 16]).unwrap();
        assert_eq!(
            detect_vendor_format(&bdir),
            Some(DetectedVendorFormat::Bruker)
        );

        // Unknown file
        let unknown = root.join("readme.txt");
        fs::write(&unknown, "hello").unwrap();
        assert_eq!(detect_vendor_format(&unknown), None);

        let _ = fs::remove_dir_all(&root);
    }

    #[test]
    fn load_jcamp_dx_enforces_descending_ppm_order() {
        let root = scratch_dir("jcamp");
        let p = root.join("ascending.jdx");
        // Intentionally ascending X axis (0.0 -> 10.0 ppm) to test descending normalization.
        let jcamp = "\
##TITLE= Synthetic Ascending 1H
##JCAMP-DX= 5.00
##DATA TYPE= NMR SPECTRUM
##.OBSERVE FREQUENCY= 500.13
##.OBSERVE NUCLEUS= ^1H
##.SOLVENT NAME= CDCl3
##XUNITS= PPM
##YUNITS= ARBITRARY UNITS
##FIRSTX= 0.0
##LASTX= 10.0
##NPOINTS= 5
##XFACTOR= 1.0
##YFACTOR= 1.0
##XYDATA= (X++(Y..Y))
0.0 10 20 50 100 5
##END=
";
        fs::write(&p, jcamp).unwrap();

        let loaded = load_multi_vendor_1d(&p).expect("load JCAMP-DX");
        assert_eq!(loaded.vendor, DetectedVendorFormat::JcampDx);
        assert_eq!(loaded.title, "Synthetic Ascending 1H");
        assert_eq!(loaded.nucleus, "1H");
        assert!((loaded.spectrometer_mhz - 500.13).abs() < 1e-6);
        assert_eq!(loaded.solvent.as_deref(), Some("CDCl3"));
        assert!(loaded.is_frequency_domain);
        assert_eq!(loaded.ppm_axis.len(), 5);
        assert!(loaded.ppm_axis.windows(2).all(|w| w[0] >= w[1]));
        assert!((loaded.ppm_axis[0] - 10.0).abs() < 1e-9);
        assert!((loaded.ppm_axis[4] - 0.0).abs() < 1e-9);
        // Reversed intensity alignment: ppm 10.0 had intensity 5, ppm 0.0 had intensity 10.
        assert!((loaded.intensities[0] - 5.0).abs() < 1e-9);
        assert!((loaded.intensities[4] - 10.0).abs() < 1e-9);

        let _ = fs::remove_dir_all(&root);
    }

    #[test]
    fn load_csv_and_tsv_normalize_unsorted_and_reject_malformed() {
        let root = scratch_dir("csv");
        let csv_path = root.join("peaks.csv");
        // Deliberately unsorted ppm values to test strict descending normalization.
        fs::write(
            &csv_path,
            "# exported 1H trace\nppm,intensity\n3.68,200.0\n9.74,100.0\n7.26,500.0\n",
        )
        .unwrap();

        let loaded = load_multi_vendor_1d(&csv_path).expect("load CSV");
        assert_eq!(loaded.vendor, DetectedVendorFormat::CsvTsv);
        assert_eq!(loaded.nucleus, "1H");
        assert!(loaded.is_frequency_domain);
        assert_eq!(loaded.ppm_axis, vec![9.74, 7.26, 3.68]);
        assert_eq!(loaded.intensities, vec![100.0, 500.0, 200.0]);

        let bad_csv = root.join("bad.tsv");
        fs::write(&bad_csv, "ppm\tintensity\n7.26\tNaN\n").unwrap();
        assert!(load_multi_vendor_1d(&bad_csv).is_err());

        let _ = fs::remove_dir_all(&root);
    }

    #[test]
    fn load_varian_folder_and_zip_both_succeed() {
        let root = scratch_dir("varian");
        let vdir = root.join("sample.fid");
        write_synthetic_varian_dir(&vdir, 256);

        let from_dir = load_multi_vendor_1d(&vdir).expect("load Varian directory");
        assert_eq!(from_dir.vendor, DetectedVendorFormat::VarianAgilent);
        assert_eq!(from_dir.title, "Varian Ethanol Test");
        assert_eq!(from_dir.nucleus, "1H");
        assert!((from_dir.spectrometer_mhz - 500.13).abs() < 1e-6);
        assert_eq!(from_dir.solvent.as_deref(), Some("CDCl3"));
        assert_eq!(from_dir.raw_fid_re.as_ref().map(Vec::len), Some(256));
        assert_eq!(from_dir.raw_fid_im.as_ref().map(Vec::len), Some(256));
        assert!(from_dir.is_frequency_domain);
        assert!(!from_dir.ppm_axis.is_empty());
        assert!(from_dir.ppm_axis.windows(2).all(|w| w[0] >= w[1]));

        // Package the Varian `.fid` directory into a `.zip` archive and verify auto-detect + load.
        let zip_path = root.join("varian_archive.zip");
        {
            let file = fs::File::create(&zip_path).expect("create zip");
            let mut writer = zip::ZipWriter::new(file);
            let opts = zip::write::SimpleFileOptions::default();
            writer.start_file("sample.fid/procpar", opts).unwrap();
            writer
                .write_all(&fs::read(vdir.join("procpar")).unwrap())
                .unwrap();
            writer.start_file("sample.fid/fid", opts).unwrap();
            writer
                .write_all(&fs::read(vdir.join("fid")).unwrap())
                .unwrap();
            writer.finish().unwrap();
        }

        assert_eq!(
            detect_vendor_format(&zip_path),
            Some(DetectedVendorFormat::VarianAgilent)
        );
        let from_zip = load_multi_vendor_1d(&zip_path).expect("load Varian zip");
        assert_eq!(from_zip.vendor, DetectedVendorFormat::VarianAgilent);
        assert_eq!(from_zip.title, from_dir.title);
        assert_eq!(from_zip.ppm_axis.len(), from_dir.ppm_axis.len());
        assert!(from_zip.ppm_axis.windows(2).all(|w| w[0] >= w[1]));

        let _ = fs::remove_dir_all(&root);
    }

    #[test]
    fn malformed_and_missing_inputs_never_panic() {
        let root = scratch_dir("malformed");

        let missing = root.join("does_not_exist.jdx");
        assert!(load_multi_vendor_1d(&missing).is_err());

        let corrupt_zip = root.join("corrupt.zip");
        fs::write(&corrupt_zip, b"not a zip at all").unwrap();
        assert_eq!(detect_vendor_format(&corrupt_zip), None);
        assert!(load_multi_vendor_1d(&corrupt_zip).is_err());

        let corrupt_jdx = root.join("corrupt.jdx");
        fs::write(
            &corrupt_jdx,
            "##TITLE= Broken\n##XYDATA=(X++(Y..Y))\n???\n##END=\n",
        )
        .unwrap();
        assert!(load_multi_vendor_1d(&corrupt_jdx).is_err());

        let _ = fs::remove_dir_all(&root);
    }

    fn build_synthetic_jeol_jdf(is_fid: bool) -> Vec<u8> {
        let n = 64usize;
        let mut b = vec![0u8; 1360];
        b[..8].copy_from_slice(b"JEOL.NMR");
        b[8] = 1; // little-endian params & samples
        b[9] = 1;
        b[10..12].copy_from_slice(&2u16.to_be_bytes());
        b[12] = 1; // 1D
        b[13] = 0x80; // X axis
        b[14] = 1; // f64, 1D layout
        b[24] = if is_fid { 3 } else { 1 }; // complex FID vs real spectrum
        let axis_unit: [u8; 2] = if is_fid { [0x01, 28] } else { [0x01, 26] }; // sec vs ppm
        b[32..34].copy_from_slice(&axis_unit);
        b[48..57].copy_from_slice(b"JEOL Test");
        for d in 0..8 {
            let pts = if d == 0 { n as u32 } else { 1 };
            b[176 + 4 * d..180 + 4 * d].copy_from_slice(&pts.to_be_bytes());
        }
        b[208..212].copy_from_slice(&0u32.to_be_bytes());
        b[240..244].copy_from_slice(&((n - 1) as u32).to_be_bytes());
        let (a0, a1) = if is_fid {
            (0.0_f64, ((n - 1) as f64) / 8000.0)
        } else {
            (0.0_f64, 12.0_f64) // deliberately ascending to verify descending normalization
        };
        b[272..280].copy_from_slice(&a0.to_be_bytes());
        b[336..344].copy_from_slice(&a1.to_be_bytes());

        let mut params: Vec<[u8; 64]> = Vec::new();
        let push_float = |params: &mut Vec<[u8; 64]>, name: &str, unit: [u8; 2], v: f64| {
            let mut rec = [0u8; 64];
            rec[6..8].copy_from_slice(&unit);
            rec[16..24].copy_from_slice(&v.to_le_bytes());
            rec[32..36].copy_from_slice(&2i32.to_le_bytes());
            rec[36..64].fill(b' ');
            rec[36..36 + name.len()].copy_from_slice(name.as_bytes());
            params.push(rec);
        };
        let push_text = |params: &mut Vec<[u8; 64]>, name: &str, val: &str| {
            let mut rec = [0u8; 64];
            rec[16..32].fill(b' ');
            rec[16..16 + val.len()].copy_from_slice(val.as_bytes());
            rec[32..36].copy_from_slice(&0i32.to_le_bytes());
            rec[36..64].fill(b' ');
            rec[36..36 + name.len()].copy_from_slice(name.as_bytes());
            params.push(rec);
        };
        push_float(&mut params, "X_FREQ", [0x01, 13], 400e6);
        push_float(&mut params, "x_sweep", [0x01, 13], 8000.0);
        push_float(&mut params, "x_offset", [0x01, 26], 5.0);
        push_text(&mut params, "X_DOMAIN", "Proton");
        push_text(&mut params, "solvent", "CDCl3");

        let table = 16 + 64 * params.len();
        let data_start = (1360 + table).next_multiple_of(4096);
        let blocks = if is_fid { 2 } else { 1 };
        b[1212..1216].copy_from_slice(&1360u32.to_be_bytes());
        b[1216..1220].copy_from_slice(&(table as u32).to_be_bytes());
        b[1284..1288].copy_from_slice(&(data_start as u32).to_be_bytes());
        b[1288..1296].copy_from_slice(&((n * 8 * blocks) as u64).to_be_bytes());

        b.extend(64u32.to_le_bytes());
        b.extend(0u32.to_le_bytes());
        b.extend(((params.len() - 1) as u32).to_le_bytes());
        b.extend(((64 * params.len()) as u32).to_le_bytes());
        for p in &params {
            b.extend(p);
        }
        b.resize(data_start, 0);

        if is_fid {
            let dt = 1.0 / 8000.0;
            let omega = -2.0 * std::f64::consts::PI * 900.0;
            let mut re = Vec::with_capacity(n);
            let mut im = Vec::with_capacity(n);
            for k in 0..n {
                let t = (k as f64) * dt;
                let env = (-20.0 * t).exp();
                re.push(env * (omega * t).cos());
                im.push(env * (omega * t).sin());
            }
            for v in re.into_iter().chain(im) {
                b.extend(v.to_le_bytes());
            }
        } else {
            for k in 0..n {
                let v = if k == 20 { 100.0_f64 } else { 1.0_f64 };
                b.extend(v.to_le_bytes());
            }
        }
        b
    }

    fn write_synthetic_magritek_dir(dir: &Path) {
        fs::create_dir_all(dir).expect("create magritek dir");
        let acqu = "\
Solvent = \"CDCl3\"\n\
b1Freq = 60.0d\n\
bandwidth = 5\n\
dwellTime = 200\n\
nrPnts = 32\n\
rxChannel = \"1H\"\n\
lowestFrequency = -2.140000000000000e+003\n\
Sample = \"Spinsolve Benchtop 1H\"\n";
        fs::write(dir.join("acqu.par"), acqu).unwrap();

        let make_1d = |dtype: u32, n: u32, vals: &[f32]| -> Vec<u8> {
            let mut out = b"SORPATAD1.1V".to_vec();
            out.extend(dtype.to_le_bytes());
            for d in [n, 1, 1, 1] {
                out.extend(d.to_le_bytes());
            }
            for &v in vals {
                out.extend(v.to_le_bytes());
            }
            out
        };

        let mut fid_vals: Vec<f32> = (0..32u32).map(|k| (k as f32) * 0.2).collect();
        for k in 0..32usize {
            let t = (k as f64) / 5000.0;
            let env = (-12.0 * t).exp();
            let ang = -2.0 * std::f64::consts::PI * 300.0 * t;
            fid_vals.push((env * ang.cos()) as f32);
            fid_vals.push((env * ang.sin()) as f32);
        }
        fs::write(dir.join("data.1d"), make_1d(504, 32, &fid_vals)).unwrap();

        let mut spec_vals: Vec<f32> = (0..8u32).map(|k| -1.0 + (k as f32) * 1.5).collect();
        for k in 0..8usize {
            spec_vals.push(if k == 5 { 42.0 } else { 1.0 });
            spec_vals.push(0.0);
        }
        fs::write(dir.join("spectrum.1d"), make_1d(504, 8, &spec_vals)).unwrap();
    }

    fn write_synthetic_bruker_2d_dir(dir: &Path) {
        let pdata = dir.join("pdata").join("1");
        fs::create_dir_all(&pdata).unwrap();
        let acqus = "\
##TITLE= Synthetic Bruker 2D HSQC\n\
##$TD= 8\n\
##$DTYPA= 0\n\
##$BYTORDA= 0\n\
##$NC= 0\n\
##$SW= 12.0\n\
##$SW_h= 6001.56\n\
##$SFO1= 500.132\n\
##$BF1= 500.13\n\
##$O1= 2350.0\n\
##$NUC1= <1H>\n\
##$PULPROG= <hsqcedetgpsisp2.3>\n\
##$SOLVENT= <CDCl3>\n\
##END=\n";
        let acqu2s = "\
##TITLE= Synthetic Bruker 2D F1\n\
##$TD= 4\n\
##$SW= 160.0\n\
##$SW_h= 20121.6\n\
##$SFO1= 125.76\n\
##$BF1= 125.758\n\
##$O1= 9432.0\n\
##$NUC1= <13C>\n\
##$FnMODE= 6\n\
##END=\n";
        let procs = "\
##TITLE= Procs\n\
##$SI= 4\n\
##$XDIM= 4\n\
##$DTYPP= 0\n\
##$BYTORDP= 0\n\
##$NC_proc= 0\n\
##$SW_p= 6001.56\n\
##$SF= 500.13\n\
##$OFFSET= 11.0\n\
##$AXNUC= <1H>\n\
##END=\n";
        let proc2s = "\
##TITLE= Proc2s\n\
##$SI= 4\n\
##$XDIM= 4\n\
##$DTYPP= 0\n\
##$BYTORDP= 0\n\
##$NC_proc= 0\n\
##$SW_p= 20121.6\n\
##$SF= 125.758\n\
##$OFFSET= 160.0\n\
##$AXNUC= <13C>\n\
##END=\n";
        fs::write(dir.join("acqus"), acqus).unwrap();
        fs::write(dir.join("acqu2s"), acqu2s).unwrap();
        fs::write(pdata.join("procs"), procs).unwrap();
        fs::write(pdata.join("proc2s"), proc2s).unwrap();
        let mut rr = Vec::with_capacity(16 * 4);
        for k in 0..16i32 {
            rr.extend_from_slice(&(k * 10).to_le_bytes());
        }
        fs::write(pdata.join("2rr"), rr).unwrap();
    }

    fn write_synthetic_varian_2d_dir(dir: &Path) {
        fs::create_dir_all(dir).unwrap();
        let cols = 8usize;
        let ni = 4usize;
        let np = cols * 2;
        let rows = ni * 2; // States phase = 1, 2
        let procpar = format!(
            "sfrq 1 1 1e9 0 0 2 1 0 1 64\n1 500.13\n0\n\
             sw 1 1 1e6 0 0 2 1 0 1 64\n1 5001.3\n0\n\
             dfrq 1 1 1e9 0 0 2 1 0 1 64\n1 125.758\n0\n\
             sw1 1 1 1e6 0 0 2 1 0 1 64\n1 20000.0\n0\n\
             tn 2 2 0 0 0 2 1 0 1 64\n1 \"H1\"\n0\n\
             dn 2 2 0 0 0 2 1 0 1 64\n1 \"C13\"\n0\n\
             seqfil 2 2 0 0 0 2 1 0 1 64\n1 \"gHSQCAD\"\n0\n\
             solvent 2 2 0 0 0 2 1 0 1 64\n1 \"CDCl3\"\n0\n\
             samplename 2 2 0 0 0 2 1 0 1 64\n1 \"Varian HSQC 2D\"\n0\n\
             np 1 1 1e6 0 0 2 1 0 1 64\n1 {np}\n0\n\
             ni 1 1 1e6 0 0 2 1 0 1 64\n1 {ni}\n0\n\
             phase 1 1 10 0 0 2 1 0 1 64\n2 1 2\n0\n"
        );
        fs::write(dir.join("procpar"), procpar).unwrap();

        let ebytes: i32 = 4;
        let tbytes: i32 = (np as i32) * ebytes;
        let bbytes: i32 = tbytes + 28;
        let status: u16 = S_DATA | S_FLOAT | S_COMPLEX;

        let mut fid = Vec::with_capacity(32 + rows * (bbytes as usize));
        fid.extend_from_slice(&(rows as i32).to_be_bytes()); // nblocks
        fid.extend_from_slice(&1_i32.to_be_bytes()); // ntraces
        fid.extend_from_slice(&(np as i32).to_be_bytes()); // np
        fid.extend_from_slice(&ebytes.to_be_bytes());
        fid.extend_from_slice(&tbytes.to_be_bytes());
        fid.extend_from_slice(&bbytes.to_be_bytes());
        fid.extend_from_slice(&0_i16.to_be_bytes());
        fid.extend_from_slice(&status.to_be_bytes());
        fid.extend_from_slice(&1_i32.to_be_bytes());

        for r in 0..rows {
            fid.extend_from_slice(&0_i16.to_be_bytes()); // scale
            fid.extend_from_slice(&status.to_be_bytes()); // status
            fid.extend_from_slice(&((r + 1) as i16).to_be_bytes()); // index
            fid.extend_from_slice(&0_i16.to_be_bytes()); // mode
            fid.extend_from_slice(&1_i32.to_be_bytes()); // ctcount
            fid.extend_from_slice(&0.0_f32.to_be_bytes());
            fid.extend_from_slice(&0.0_f32.to_be_bytes());
            fid.extend_from_slice(&0.0_f32.to_be_bytes());
            fid.extend_from_slice(&0.0_f32.to_be_bytes());
            for k in 0..cols {
                let re = ((r + 1) as f32) * 0.5 + (k as f32) * 0.1;
                let im = -(k as f32) * 0.05;
                fid.extend_from_slice(&re.to_be_bytes());
                fid.extend_from_slice(&im.to_be_bytes());
            }
        }
        fs::write(dir.join("fid"), fid).unwrap();
    }

    fn build_synthetic_nmrpipe_2d_bytes() -> Vec<u8> {
        use spectra_io::bruker2d::Processed2DMatrix;
        use spectra_io::nmrpipe2d::{NmrPipeAxis, NmrPipeHeader};

        let f2 = NmrPipeAxis {
            label: "1H".to_owned(),
            sw_hz: 5000.0,
            obs_mhz: 500.0,
            orig_hz: 0.0,
            is_complex: false,
            is_frequency: true,
        };
        let f1 = NmrPipeAxis {
            label: "13C".to_owned(),
            sw_hz: 20_000.0,
            obs_mhz: 125.0,
            orig_hz: 0.0,
            is_complex: false,
            is_frequency: true,
        };
        let rows = 4usize;
        let cols = 8usize;
        let ds = NmrPipe2D {
            header: NmrPipeHeader {
                byte_order: ByteOrder::Little,
                fd_size: cols,
                fd_spec_num: rows,
                fd_quad_flag: 1.0,
                transposed: false,
                f2: f2.clone(),
                f1: f1.clone(),
            },
            matrix: Processed2DMatrix {
                f2_nucleus: "1H".to_owned(),
                f1_nucleus: "13C".to_owned(),
                is_phase_edited: false,
                rows_f1: rows,
                cols_f2: cols,
                f2_ppm_axis: f2.ppm_axis(cols),
                f1_ppm_axis: f1.ppm_axis(rows),
                data: (0..(rows * cols)).map(|i| i as f64).collect(),
            },
            imag: None,
        };
        ds.to_bytes().expect("serialize synthetic NMRPipe 2D")
    }

    fn build_minimal_mzml() -> String {
        // Two f64 little-endian points: m/z = [207.138, 208.141], intensity = [1000.0, 140.0].
        fn b64_f64(vals: &[f64]) -> String {
            const TBL: &[u8; 64] =
                b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
            let mut raw = Vec::with_capacity(vals.len() * 8);
            for &v in vals {
                raw.extend_from_slice(&v.to_le_bytes());
            }
            let mut out = String::new();
            let (chunks, rem) = raw.as_chunks::<3>();
            for c in chunks {
                let n = (u32::from(c[0]) << 16) | (u32::from(c[1]) << 8) | u32::from(c[2]);
                out.push(TBL[((n >> 18) & 63) as usize] as char);
                out.push(TBL[((n >> 12) & 63) as usize] as char);
                out.push(TBL[((n >> 6) & 63) as usize] as char);
                out.push(TBL[(n & 63) as usize] as char);
            }
            match rem {
                [a] => {
                    let n = u32::from(*a) << 16;
                    out.push(TBL[((n >> 18) & 63) as usize] as char);
                    out.push(TBL[((n >> 12) & 63) as usize] as char);
                    out.push_str("==");
                }
                [a, b] => {
                    let n = (u32::from(*a) << 16) | (u32::from(*b) << 8);
                    out.push(TBL[((n >> 18) & 63) as usize] as char);
                    out.push(TBL[((n >> 12) & 63) as usize] as char);
                    out.push(TBL[((n >> 6) & 63) as usize] as char);
                    out.push('=');
                }
                _ => {}
            }
            out
        }
        let mz_b64 = b64_f64(&[207.138, 208.141]);
        let int_b64 = b64_f64(&[1000.0, 140.0]);
        format!(
            r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="ibuprofen_hrms_run">
    <spectrumList count="1">
      <spectrum index="0" id="scan=1" defaultArrayLength="2">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
        <cvParam cvRef="MS" accession="MS:1000130" name="positive scan"/>
        <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum"/>
        <scanList count="1">
          <scan>
            <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="4.25" unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"/>
          </scan>
        </scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
            <cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/>
            <binary>{mz_b64}</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
            <cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/>
            <binary>{int_b64}</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList>
  </run>
</mzML>"#
        )
    }

    #[test]
    fn detect_and_load_jeol_jdf_processed_and_fid_direct_and_zip() {
        let root = scratch_dir("jeol");

        // Processed .jdf spectrum
        let proc_path = root.join("sample_proc.jdf");
        fs::write(&proc_path, build_synthetic_jeol_jdf(false)).unwrap();
        assert_eq!(
            detect_vendor_format(&proc_path),
            Some(DetectedVendorFormat::JeolJdf)
        );
        let loaded_proc = load_multi_vendor_1d(&proc_path).expect("load processed JEOL .jdf");
        assert_eq!(loaded_proc.vendor, DetectedVendorFormat::JeolJdf);
        assert_eq!(loaded_proc.nucleus, "1H");
        assert_eq!(loaded_proc.solvent.as_deref(), Some("CDCl3"));
        assert!((loaded_proc.spectrometer_mhz - 400.0).abs() < 1e-6);
        assert!(loaded_proc.is_frequency_domain);
        assert_eq!(loaded_proc.ppm_axis.len(), 64);
        assert!(loaded_proc.ppm_axis.windows(2).all(|w| w[0] >= w[1]));

        // Raw FID .jdf (direct + zipped)
        let fid_path = root.join("sample_fid.jdf");
        let fid_bytes = build_synthetic_jeol_jdf(true);
        fs::write(&fid_path, &fid_bytes).unwrap();
        let loaded_fid = load_multi_vendor_1d(&fid_path).expect("load FID JEOL .jdf");
        assert_eq!(loaded_fid.vendor, DetectedVendorFormat::JeolJdf);
        assert_eq!(loaded_fid.raw_fid_re.as_ref().map(Vec::len), Some(64));
        assert_eq!(loaded_fid.raw_fid_im.as_ref().map(Vec::len), Some(64));
        assert!(loaded_fid.is_frequency_domain);
        assert!(loaded_fid.ppm_axis.windows(2).all(|w| w[0] >= w[1]));

        let zip_path = root.join("jeol_bundle.zip");
        {
            let file = fs::File::create(&zip_path).unwrap();
            let mut w = zip::ZipWriter::new(file);
            let opts = zip::write::SimpleFileOptions::default();
            w.start_file("nested/sample_fid.jdf", opts).unwrap();
            w.write_all(&fid_bytes).unwrap();
            w.finish().unwrap();
        }
        assert_eq!(
            detect_vendor_format(&zip_path),
            Some(DetectedVendorFormat::JeolJdf)
        );
        let from_zip = load_multi_vendor_1d(&zip_path).expect("load zipped JEOL .jdf");
        assert_eq!(from_zip.vendor, DetectedVendorFormat::JeolJdf);
        assert_eq!(from_zip.raw_fid_re.as_ref().map(Vec::len), Some(64));

        let _ = fs::remove_dir_all(&root);
    }

    #[test]
    fn detect_and_load_magritek_spinsolve_folder_files_and_zip() {
        let root = scratch_dir("magritek");
        let mdir = root.join("spinsolve_run");
        write_synthetic_magritek_dir(&mdir);

        for target in [
            mdir.clone(),
            mdir.join("acqu.par"),
            mdir.join("data.1d"),
            mdir.join("spectrum.1d"),
        ] {
            assert_eq!(
                detect_vendor_format(&target),
                Some(DetectedVendorFormat::MagritekSpinsolve),
                "expected MagritekSpinsolve for {}",
                target.display()
            );
        }

        let loaded = load_multi_vendor_1d(&mdir).expect("load Magritek folder");
        assert_eq!(loaded.vendor, DetectedVendorFormat::MagritekSpinsolve);
        assert_eq!(loaded.title, "Spinsolve Benchtop 1H");
        assert_eq!(loaded.nucleus, "1H");
        assert!((loaded.spectrometer_mhz - 60.0).abs() < 1e-6);
        assert!(loaded.is_frequency_domain);
        assert!(loaded.ppm_axis.windows(2).all(|w| w[0] >= w[1]));
        assert_eq!(loaded.raw_fid_re.as_ref().map(Vec::len), Some(32));

        // FID-only Magritek (`data.1d` without `spectrum.1d`) still processes cleanly.
        let fid_only = load_multi_vendor_1d(&mdir.join("data.1d")).expect("load data.1d");
        assert_eq!(fid_only.vendor, DetectedVendorFormat::MagritekSpinsolve);
        assert!(fid_only.is_frequency_domain);
        assert!(fid_only.ppm_axis.windows(2).all(|w| w[0] >= w[1]));

        // Zipped Spinsolve folder.
        let zip_path = root.join("spinsolve.zip");
        {
            let file = fs::File::create(&zip_path).unwrap();
            let mut w = zip::ZipWriter::new(file);
            let opts = zip::write::SimpleFileOptions::default();
            for name in ["acqu.par", "data.1d", "spectrum.1d"] {
                w.start_file(format!("run/{name}"), opts).unwrap();
                w.write_all(&fs::read(mdir.join(name)).unwrap()).unwrap();
            }
            w.finish().unwrap();
        }
        assert_eq!(
            detect_vendor_format(&zip_path),
            Some(DetectedVendorFormat::MagritekSpinsolve)
        );
        let any_loaded = load_multi_vendor_any(&zip_path).expect("load zipped Magritek via any");
        assert!(matches!(any_loaded, ImportedMultiVendorData::Spectrum1D(_)));

        let _ = fs::remove_dir_all(&root);
    }

    #[test]
    fn detect_and_load_bruker_2d_varian_2d_nmrpipe_2d_and_mzml_lcms() {
        let root = scratch_dir("2d_and_mzml");

        // 1. Bruker 2D
        let b2d = root.join("hsqc_20");
        write_synthetic_bruker_2d_dir(&b2d);
        assert_eq!(
            detect_vendor_format(&b2d),
            Some(DetectedVendorFormat::Bruker2D)
        );
        assert!(load_multi_vendor_1d(&b2d).is_err());
        let loaded_b2d = load_multi_vendor_2d(&b2d).expect("load Bruker 2D");
        assert_eq!(loaded_b2d.vendor(), DetectedVendorFormat::Bruker2D);
        assert_eq!(loaded_b2d.f2_nucleus(), "1H");
        assert_eq!(loaded_b2d.f1_nucleus(), "13C");
        assert_eq!(loaded_b2d.experiment_label(), "HSQC-ED");
        assert!(matches!(
            load_multi_vendor_any(&b2d).expect("load_multi_vendor_any Bruker 2D"),
            ImportedMultiVendorData::Spectrum2D(_)
        ));

        // 2. Varian 2D (direct + zipped)
        let v2d = root.join("varian_hsqc.fid");
        write_synthetic_varian_2d_dir(&v2d);
        assert_eq!(
            detect_vendor_format(&v2d),
            Some(DetectedVendorFormat::Varian2D)
        );
        let loaded_v2d = load_multi_vendor_2d(&v2d).expect("load Varian 2D");
        assert_eq!(loaded_v2d.vendor(), DetectedVendorFormat::Varian2D);
        assert_eq!(loaded_v2d.f2_nucleus(), "1H");
        assert_eq!(loaded_v2d.f1_nucleus(), "13C");
        assert_eq!(loaded_v2d.experiment_label(), "HSQC");

        let v2d_zip = root.join("varian_2d.zip");
        {
            let file = fs::File::create(&v2d_zip).unwrap();
            let mut w = zip::ZipWriter::new(file);
            let opts = zip::write::SimpleFileOptions::default();
            for name in ["procpar", "fid"] {
                w.start_file(format!("hsqc.fid/{name}"), opts).unwrap();
                w.write_all(&fs::read(v2d.join(name)).unwrap()).unwrap();
            }
            w.finish().unwrap();
        }
        assert_eq!(
            detect_vendor_format(&v2d_zip),
            Some(DetectedVendorFormat::Varian2D)
        );
        assert_eq!(
            load_multi_vendor_2d(&v2d_zip)
                .expect("load zipped Varian 2D")
                .vendor(),
            DetectedVendorFormat::Varian2D
        );

        // 3. NMRPipe 2D (`.ft2`, valid `.dat`, and non-NMRPipe `.dat` rejected)
        let pipe_bytes = build_synthetic_nmrpipe_2d_bytes();
        let ft2_path = root.join("test.ft2");
        let dat_path = root.join("test.dat");
        let bogus_dat = root.join("bogus.dat");
        fs::write(&ft2_path, &pipe_bytes).unwrap();
        fs::write(&dat_path, &pipe_bytes).unwrap();
        fs::write(&bogus_dat, b"not an nmrpipe file").unwrap();

        assert_eq!(
            detect_vendor_format(&ft2_path),
            Some(DetectedVendorFormat::NmrPipe2D)
        );
        assert_eq!(
            detect_vendor_format(&dat_path),
            Some(DetectedVendorFormat::NmrPipe2D)
        );
        assert_eq!(detect_vendor_format(&bogus_dat), None);

        let loaded_pipe = load_multi_vendor_2d(&dat_path).expect("load NMRPipe .dat");
        assert_eq!(loaded_pipe.vendor(), DetectedVendorFormat::NmrPipe2D);
        assert_eq!(loaded_pipe.f2_nucleus(), "1H");
        assert_eq!(loaded_pipe.f1_nucleus(), "13C");

        // 4. LC-MS `.mzML` (direct + zipped)
        let mzml_path = root.join("run.mzML");
        let mzml_text = build_minimal_mzml();
        fs::write(&mzml_path, &mzml_text).unwrap();
        assert_eq!(
            detect_vendor_format(&mzml_path),
            Some(DetectedVendorFormat::MzmlLcMs)
        );
        let loaded_ms = load_multi_vendor_mzml(&mzml_path).expect("load .mzML");
        assert_eq!(loaded_ms.vendor, DetectedVendorFormat::MzmlLcMs);
        assert_eq!(loaded_ms.title, "ibuprofen_hrms_run");
        assert_eq!(loaded_ms.run.spectra.len(), 1);
        assert!(matches!(
            load_multi_vendor_any(&mzml_path).expect("load_multi_vendor_any mzML"),
            ImportedMultiVendorData::LcMs(_)
        ));

        let mzml_zip = root.join("lcms.zip");
        {
            let file = fs::File::create(&mzml_zip).unwrap();
            let mut w = zip::ZipWriter::new(file);
            let opts = zip::write::SimpleFileOptions::default();
            w.start_file("sample/run.mzML", opts).unwrap();
            w.write_all(mzml_text.as_bytes()).unwrap();
            w.finish().unwrap();
        }
        assert_eq!(
            detect_vendor_format(&mzml_zip),
            Some(DetectedVendorFormat::MzmlLcMs)
        );
        assert_eq!(
            load_multi_vendor_mzml(&mzml_zip)
                .expect("load zipped mzML")
                .run
                .spectra
                .len(),
            1
        );

        let _ = fs::remove_dir_all(&root);
    }

    #[test]
    fn varian_1d_never_double_conjugates_fid_sign() {
        let root = scratch_dir("varian_sign");
        let vdir = root.join("ethanol.fid");
        write_synthetic_varian_dir(&vdir, 128);

        let direct = Varian1D::read(&vdir).expect("Varian1D::read");
        let compat = direct.to_bruker_compat().expect("to_bruker_compat");
        let imported = load_multi_vendor_1d(&vdir).expect("load_multi_vendor_1d");
        let imp_re = imported.raw_fid_re.expect("raw_fid_re");
        let imp_im = imported.raw_fid_im.expect("raw_fid_im");
        assert_eq!(imp_re.len(), compat.fid.len());
        for (i, z) in compat.fid.iter().enumerate() {
            assert!(
                (imp_re[i] - z.re).abs() < 1e-12 && (imp_im[i] - z.im).abs() < 1e-12,
                "multi_spectra_import must inherit compat.fid orientation verbatim without double conjugation at index {i}"
            );
        }

        let _ = fs::remove_dir_all(&root);
    }

    #[test]
    fn w3_p1_8_build_descending_ppm_axis_uses_dft_bin_spacing() {
        let axis = build_descending_ppm_axis(16, 10.0, 16.0).expect("16-point DFT axis");
        assert_eq!(axis.len(), 16);
        // Exact DFT spacing: step = sw_ppm / n = 1.0 ppm (NOT 16.0 / 15.0).
        for (k, &ppm) in axis.iter().enumerate() {
            let expected = 10.0 - k as f64 * (16.0 / 16.0);
            assert!(
                (ppm - expected).abs() < 1e-12,
                "bin {k}: got {ppm}, expected {expected}"
            );
        }
        assert_eq!(
            build_descending_ppm_axis(1, 7.26, 12.0).expect("1-point axis"),
            vec![7.26]
        );
    }

    #[test]
    fn w4_red02_p1_1_magritek_fid_o1p_has_no_half_bin_shift() {
        let root = scratch_dir("w4_magritek_o1p");
        let mdir = root.join("fid_only_run");
        fs::create_dir_all(&mdir).unwrap();

        let b1_freq_mhz = 43.0_f64;
        let bandwidth_khz = 5.0_f64; // 5000 Hz
        let lowest_freq_hz = -2000.0_f64;
        let n = 32usize;
        let expected_carrier_ppm = (lowest_freq_hz + 0.5 * (bandwidth_khz * 1000.0)) / b1_freq_mhz;

        let acqu = format!(
            "b1Freq = {b1_freq_mhz}\n\
             bandwidth = {bandwidth_khz}\n\
             lowestFrequency = {lowest_freq_hz}\n\
             nrPnts = {n}\n\
             dwellTime = 200.0\n\
             rxChannel = \"1H\"\n\
             Solvent = \"CDCl3\"\n\
             Sample = \"CarrierCheck\"\n"
        );
        fs::write(mdir.join("acqu.par"), acqu).unwrap();

        // Write a minimal 32-point Magritek binary FID (`data.1d`: SORPATAD1.1V header + t + re/im).
        let mut bin = b"SORPATAD1.1V".to_vec();
        bin.extend_from_slice(&504_u32.to_le_bytes());
        for d in [n as u32, 1, 1, 1] {
            bin.extend_from_slice(&d.to_le_bytes());
        }
        for i in 0..n {
            bin.extend_from_slice(&(i as f32 * 0.2).to_le_bytes());
        }
        for i in 0..n {
            let re = if i == 0 { 1.0_f32 } else { 0.0_f32 };
            bin.extend_from_slice(&re.to_le_bytes());
            bin.extend_from_slice(&0.0_f32.to_le_bytes());
        }
        fs::write(mdir.join("data.1d"), &bin).unwrap();

        let imported = load_magritek_1d(&mdir).expect("load Magritek FID-only");
        let o1p = imported.o1p_ppm.expect("o1p_ppm populated");
        assert!(
            (o1p - expected_carrier_ppm).abs() < 1e-9,
            "Magritek FID o1p_ppm shifted: got {o1p}, expected {expected_carrier_ppm}"
        );

        let _ = fs::remove_dir_all(&root);
    }

    #[test]
    fn w4_red02_p1_2_zip_search_miss_cleans_up_temp_dir_all_5_loaders() {
        let root = scratch_dir("w4_zip_leak");

        // Parallel sibling tests create and delete their own `bondsmith-bruker-*` dirs in the shared
        // temp dir, so only look at dirs that hold this test's unique archive root.
        let marker = format!("w4-leak-{}", Uuid::now_v7());
        let extracted_temp_dirs = || -> HashSet<PathBuf> {
            fs::read_dir(std::env::temp_dir())
                .expect("read temp dir")
                .filter_map(Result::ok)
                .map(|e| e.path())
                .filter(|p| {
                    p.file_name()
                        .and_then(|n| n.to_str())
                        .is_some_and(|n| n.starts_with("bondsmith-bruker-"))
                        && path_is_dir(&p.join(&marker))
                })
                .collect()
        };
        let assert_no_new_dirs = |before: &HashSet<PathBuf>, loader: &str| {
            let after = extracted_temp_dirs();
            assert!(
                after.difference(before).next().is_none(),
                "{loader} leaked temp dir: {:?}",
                after.difference(before).collect::<Vec<_>>()
            );
        };

        let make_deep_zip = |zip_name: &str, inner_path: &str| -> PathBuf {
            let zp = root.join(zip_name);
            let f = fs::File::create(&zp).unwrap();
            let mut w = zip::ZipWriter::new(f);
            let opts = zip::write::SimpleFileOptions::default();
            w.start_file(inner_path, opts).unwrap();
            w.write_all(b"dummy payload").unwrap();
            w.finish().unwrap();
            zp
        };

        // Deep paths beyond MAX_SCAN_DEPTH=4 force a search miss after extract_zip!
        let deep_jeol = make_deep_zip("miss_jeol.zip", &format!("{marker}/b/c/d/e/f/sample.jdf"));
        let deep_mag = make_deep_zip("miss_mag.zip", &format!("{marker}/b/c/d/e/f/acqu.par"));
        let deep_b2d = make_deep_zip("miss_b2d.zip", &format!("{marker}/b/c/d/e/f/acqu2s"));
        let deep_pipe = make_deep_zip("miss_pipe.zip", &format!("{marker}/b/c/d/e/f/spec.ft2"));
        let deep_mzml = make_deep_zip("miss_mzml.zip", &format!("{marker}/b/c/d/e/f/run.mzML"));

        // Control: an extracted dir that is still on disk must be visible to the check below.
        let control = bruker_import::extract_zip(&deep_jeol).expect("extract control zip");
        assert!(
            extracted_temp_dirs().contains(&control),
            "leak check cannot see extracted dirs"
        );
        fs::remove_dir_all(&control).expect("remove control dir");

        let before = extracted_temp_dirs();
        assert!(load_jeol_jdf_1d(&deep_jeol).is_err());
        assert_no_new_dirs(&before, "load_jeol_jdf_1d");
        let before = extracted_temp_dirs();
        assert!(load_magritek_1d(&deep_mag).is_err());
        assert_no_new_dirs(&before, "load_magritek_1d");
        let before = extracted_temp_dirs();
        assert!(load_bruker_2d(&deep_b2d).is_err());
        assert_no_new_dirs(&before, "load_bruker_2d");
        let before = extracted_temp_dirs();
        assert!(load_nmrpipe_2d(&deep_pipe).is_err());
        assert_no_new_dirs(&before, "load_nmrpipe_2d");
        let before = extracted_temp_dirs();
        assert!(load_multi_vendor_mzml(&deep_mzml).is_err());
        assert_no_new_dirs(&before, "load_multi_vendor_mzml");

        let _ = fs::remove_dir_all(&root);
    }

    #[test]
    fn w4_red02_p1_4_nonfinite_sw_hz_and_o1p_guarded() {
        let root = scratch_dir("w4_nonfinite");

        // 1. JCAMP-DX FID with subnormal dt = 1e-320 -> 1.0 / dt overflows to +inf -> must be None.
        let fid_jdx = root.join("overflow_fid.jdx");
        fs::write(
            &fid_jdx,
            "##TITLE= SubnormalDt\n\
             ##JCAMP-DX= 5.00\n\
             ##DATA TYPE= NMR FID\n\
             ##.OBSERVE NUCLEUS= ^1H\n\
             ##.OBSERVE FREQUENCY= 500.0\n\
             ##XUNITS= SECONDS\n\
             ##YUNITS= ARBITRARY UNITS\n\
             ##FIRSTX= 0.0\n\
             ##LASTX= 1e-320\n\
             ##NPOINTS= 2\n\
             ##XYPOINTS= (XY..XY)\n\
             0.0, 1.0\n\
             1e-320, 0.5\n\
             ##END=\n",
        )
        .unwrap();
        let loaded_fid = load_jcamp_1d(&fid_jdx).expect("load subnormal dt FID");
        assert!(
            loaded_fid
                .sweep_width_hz
                .is_none_or(|v| v.is_finite() && v > 0.0),
            "sweep_width_hz must never be +inf or <= 0: {:?}",
            loaded_fid.sweep_width_hz
        );

        // 2. JCAMP-DX spectrum with huge finite ppm range overflowing (hi - lo) * sf to +inf -> must be None.
        let spec_jdx = root.join("overflow_spec.jdx");
        fs::write(
            &spec_jdx,
            "##TITLE= HugeSpan\n\
             ##JCAMP-DX= 5.00\n\
             ##DATA TYPE= NMR SPECTRUM\n\
             ##.OBSERVE NUCLEUS= ^1H\n\
             ##.OBSERVE FREQUENCY= 500.0\n\
             ##XUNITS= PPM\n\
             ##YUNITS= ARBITRARY UNITS\n\
             ##FIRSTX= 1e307\n\
             ##LASTX= -1e307\n\
             ##NPOINTS= 2\n\
             ##XYPOINTS= (XY..XY)\n\
             1e307, 1.0\n\
             -1e307, 1.0\n\
             ##END=\n",
        )
        .unwrap();
        let loaded_spec = load_jcamp_1d(&spec_jdx).expect("load huge span spectrum");
        assert!(
            loaded_spec
                .sweep_width_hz
                .is_none_or(|v| v.is_finite() && v > 0.0),
            "overflowed sweep_width_hz must become None, got {:?}",
            loaded_spec.sweep_width_hz
        );
        assert!(
            loaded_spec.o1p_ppm.is_none_or(f64::is_finite),
            "o1p_ppm must be finite, got {:?}",
            loaded_spec.o1p_ppm
        );

        let _ = fs::remove_dir_all(&root);
    }
}

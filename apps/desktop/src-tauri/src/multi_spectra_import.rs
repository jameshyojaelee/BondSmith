//! Unified multi-vendor 1D NMR auto-detector and loader for BondSmith.
//!
//! Supports:
//! - **Bruker 1D** experiment folders (`acqus` + `fid` or `pdata/<n>/{1r,procs}`), parent sample
//!   folders, and `.zip` archives;
//! - **JCAMP-DX** 1D NMR spectra (`.jdx`, `.dx`, `.jcamp`) with full ASDF decompression and
//!   automatic Hz → ppm conversion;
//! - **Varian / Agilent VNMR** 1D datasets (`.fid` directory or `.zip` containing `procpar` + `fid`);
//! - **CSV / TSV** 1D spectra (`.csv`, `.tsv`) with delimiter/header auto-detection.
//!
//! All frequency-domain outputs are normalized to standard monotonically descending NMR chemical
//! shift ordering (high ppm → low ppm), strictly bounded in size, and free of panics on malformed
//! inputs.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Component, Path, PathBuf};

use nmr_dsp::{DspRecipe1D, Pipeline1D};
use serde::{Deserialize, Serialize};
use spectra_io::Bruker1D;
use spectra_io::csv_spectrum::CsvSpectrum1D;
use spectra_io::jcamp::JcampSpectrum1D;
use spectra_io::varian::Varian1D;
use spectra_io::{path_exists, path_is_dir, path_is_file};

use crate::bruker_import;

/// Maximum number of spectral points accepted in a single imported 1D spectrum (`2,097,152`).
pub const MAX_IMPORT_POINTS: usize = 2_097_152;

/// Maximum directory recursion depth when scanning folders for Varian or Bruker datasets.
const MAX_SCAN_DEPTH: usize = 4;

/// Maximum directory entries inspected during format detection to bound latency on huge folders.
const MAX_SCAN_DIRS: usize = 256;

/// Maximum ZIP entries inspected during lightweight format detection (matches `bruker_import`).
const MAX_ZIP_INSPECT_ENTRIES: usize = 4_096;

/// Auto-detected 1D NMR vendor/exchange format.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DetectedVendorFormat {
    Bruker,
    JcampDx,
    VarianAgilent,
    CsvTsv,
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
        }
    }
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

/// Returns `true` when `dir` is a Varian/Agilent 1D experiment folder (`procpar` + `fid`).
fn is_varian_experiment_dir(dir: &Path) -> bool {
    path_is_dir(dir) && has_file_ci(dir, "procpar") && has_file_ci(dir, "fid")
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

/// Recursively locates the first Varian 1D experiment directory (`procpar` + `fid`) under `root`.
fn find_varian_dir(root: &Path, depth: usize, visited: &mut usize) -> Option<PathBuf> {
    if depth > MAX_SCAN_DEPTH || *visited >= MAX_SCAN_DIRS {
        return None;
    }
    *visited += 1;
    if is_varian_experiment_dir(root) {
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
        if let Some(found) = find_varian_dir(&child, depth + 1, visited) {
            return Some(found);
        }
    }
    None
}

/// Recursively checks whether `root` contains a Bruker 1D experiment directory within shallow depth.
fn contains_bruker_dir(root: &Path, depth: usize, visited: &mut usize) -> bool {
    if depth > MAX_SCAN_DEPTH || *visited >= MAX_SCAN_DIRS {
        return false;
    }
    *visited += 1;
    if bruker_import::is_experiment_dir(root) {
        return true;
    }
    let Ok(rd) = fs::read_dir(root) else {
        return false;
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
        if contains_bruker_dir(&child, depth + 1, visited) {
            return true;
        }
    }
    false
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
        has_procpar: bool,
        has_fid: bool,
        has_acqus: bool,
        has_1r: bool,
        has_procs: bool,
    }

    let mut dirs: BTreeMap<PathBuf, DirFlags> = BTreeMap::new();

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
        let parent = rel.parent().map(Path::to_path_buf).unwrap_or_default();
        let flags = dirs.entry(parent).or_default();

        if fname.eq_ignore_ascii_case("procpar") {
            flags.has_procpar = true;
        } else if fname.eq_ignore_ascii_case("fid") {
            flags.has_fid = true;
        } else if fname.eq_ignore_ascii_case("acqus") {
            flags.has_acqus = true;
        } else if fname.eq_ignore_ascii_case("1r") {
            flags.has_1r = true;
        } else if fname.eq_ignore_ascii_case("procs") {
            flags.has_procs = true;
        }
    }

    // Check Varian (procpar + fid in the same directory).
    if dirs.values().any(|f| f.has_procpar && f.has_fid) {
        return Some(DetectedVendorFormat::VarianAgilent);
    }

    // Check Bruker (acqus + fid in the same directory, or acqus + descendant pdata/<n>/{1r,procs}).
    for (dir, flags) in &dirs {
        if !flags.has_acqus {
            continue;
        }
        if flags.has_fid {
            return Some(DetectedVendorFormat::Bruker);
        }
        let has_pdata_1r = dirs.iter().any(|(sub, sf)| {
            sf.has_1r
                && sf.has_procs
                && sub.strip_prefix(dir).ok().is_some_and(|tail| {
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

    None
}

/// Auto-detects the 1D NMR vendor/exchange format for a file, experiment folder, sample folder,
/// or `.zip` archive without mutating disk state.
#[must_use]
pub fn detect_vendor_format(path: &Path) -> Option<DetectedVendorFormat> {
    let ext = path
        .extension()
        .and_then(|e| e.to_str())
        .map(str::to_ascii_lowercase);

    // Directory checks first (handles `.fid` directories, Bruker experiment/sample folders, `pdata`).
    if path_is_dir(path) {
        if is_varian_experiment_dir(path) {
            return Some(DetectedVendorFormat::VarianAgilent);
        }
        if bruker_import::is_experiment_dir(path) {
            return Some(DetectedVendorFormat::Bruker);
        }
        if climb_to_bruker_dir(path, 3).is_some() {
            return Some(DetectedVendorFormat::Bruker);
        }
        let mut visited_v = 0usize;
        if find_varian_dir(path, 0, &mut visited_v).is_some() {
            return Some(DetectedVendorFormat::VarianAgilent);
        }
        let mut visited_b = 0usize;
        if contains_bruker_dir(path, 0, &mut visited_b) {
            return Some(DetectedVendorFormat::Bruker);
        }
        if ext.as_deref() == Some("fid") && has_file_ci(path, "procpar") {
            return Some(DetectedVendorFormat::VarianAgilent);
        }
        return None;
    }

    // Extension-based single-file formats.
    match ext.as_deref() {
        Some("jdx" | "dx" | "jcamp") => return Some(DetectedVendorFormat::JcampDx),
        Some("csv" | "tsv") => return Some(DetectedVendorFormat::CsvTsv),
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

    // File located inside a Varian or Bruker experiment folder (`procpar`, `fid`, `acqus`, `1r`, ...).
    if path_is_file(path)
        && let Some(parent) = path.parent()
    {
        if is_varian_experiment_dir(parent) {
            return Some(DetectedVendorFormat::VarianAgilent);
        }
        if climb_to_bruker_dir(parent, 3).is_some() {
            return Some(DetectedVendorFormat::Bruker);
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

/// Builds a uniform monotonically descending ppm axis of length `n` spanning `[offset_ppm, offset_ppm - sw_ppm]`.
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
    if n == 1 {
        return Ok(vec![offset_ppm]);
    }
    let step = sw_ppm / ((n - 1) as f64);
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
            return Err(format!("JCAMP-DX FID `{}` contains no points", path.display()));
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
            (dt.is_finite() && dt > 0.0).then_some(1.0 / dt)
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
        let center = 0.5 * (hi + lo);
        let sw_hz = (spectrometer_mhz > 0.0).then_some((hi - lo).abs() * spectrometer_mhz);
        (Some(center), sw_hz)
    } else {
        (ppm_axis.first().copied(), None)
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
        Some(0.5 * (ppm_axis[0] + ppm_axis[ppm_axis.len() - 1]))
    } else {
        ppm_axis.first().copied()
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

    let varian = Varian1D::read(&varian_dir)
        .map_err(|e| format!("Varian / Agilent read failed ({}): {e}", varian_dir.display()))?;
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
    let bf1 = varian.params.reffrq.unwrap_or(varian.sfrq);
    let sw_ppm_raw = if bf1 > 0.0 { varian.sw_hz / bf1 } else { 0.0 };
    let o1p_ppm = (sw_ppm_raw > 0.0 && varian.offset_ppm.is_finite())
        .then_some(varian.offset_ppm - 0.5 * sw_ppm_raw);

    let fid_re: Vec<f64> = varian.fid.iter().map(|c| c.re).collect();
    let fid_im: Vec<f64> = varian.fid.iter().map(|c| c.im).collect();
    let source_label = format!("Varian / Agilent · {}", filename_display(path));
    let pulprog = (!varian.params.seqfil.trim().is_empty())
        .then(|| varian.params.seqfil.trim().to_owned());
    let te_kelvin = varian
        .params
        .temp_celsius
        .filter(|t| t.is_finite())
        .map(|c| c + 273.15);

    // If the binary `fid` already carries a frequency-domain spectrum (`S_SPEC` bit), expose it directly.
    if varian.is_spectrum {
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
            sweep_width_hz: Some(varian.sw_hz),
            o1p_ppm,
            pulprog,
            te_kelvin,
            source_label,
        });
    }

    // Standard raw Varian FID: process through BondSmith's `nmr-dsp` pipeline via Bruker compat
    // so callers immediately receive a phased, descending-ppm frequency-domain spectrum while
    // retaining the raw time-domain FID arrays for interactive reprocessing.
    let mut ppm_axis = Vec::new();
    let mut intensities = Vec::new();
    let mut is_frequency_domain = false;
    let mut final_o1p = o1p_ppm;

    if let Ok(compat) = varian.to_bruker_compat() {
        let recipe = DspRecipe1D::for_experiment(&compat);
        let mut pipeline = Pipeline1D::new();
        if let Ok(processed) = pipeline.process_bruker(&compat, &recipe)
            && !processed.real.is_empty()
            && processed.real.len() <= MAX_IMPORT_POINTS
            && let Ok(axis) =
                build_descending_ppm_axis(processed.real.len(), processed.offset_ppm, processed.sw_ppm)
            && let Ok((norm_ppm, norm_int)) =
                normalize_descending_ppm(axis, processed.real.to_vec())
        {
            ppm_axis = norm_ppm;
            intensities = norm_int;
            is_frequency_domain = true;
            final_o1p = o1p_ppm.or(Some(processed.offset_ppm - 0.5 * processed.sw_ppm));
        }
    }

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
        sweep_width_hz: Some(varian.sw_hz),
        o1p_ppm: final_o1p,
        pulprog,
        te_kelvin,
        source_label,
    })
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
    let processed = pipeline
        .process_bruker(&exp, &recipe)
        .map_err(|e| format!("Bruker 1D DSP processing failed ({}): {e}", exp_dir.display()))?;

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

    let pulprog = (!exp.acqus.pulprog.trim().is_empty())
        .then(|| exp.acqus.pulprog.trim().to_owned());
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
/// - Varian / Agilent (`.fid` folder, folder containing `procpar` + `fid`, or `.zip` archive)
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
            "Unsupported or unrecognized 1D NMR source `{}`. Supported formats: \
             Bruker 1D folder/.zip (`acqus` + `fid` or `pdata/1/1r`), JCAMP-DX (`.jdx`/`.dx`/`.jcamp`), \
             Varian/Agilent (`.fid` folder/.zip with `procpar` + `fid`), and CSV/TSV (`.csv`/`.tsv`).",
            path.display()
        ));
    };

    match format {
        DetectedVendorFormat::JcampDx => load_jcamp_1d(path),
        DetectedVendorFormat::VarianAgilent => load_varian_1d(path),
        DetectedVendorFormat::CsvTsv => load_csv_tsv_1d(path),
        DetectedVendorFormat::Bruker => load_bruker_1d(path),
    }
}

#[cfg(test)]
mod tests {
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
            assert_eq!(detect_vendor_format(&p), Some(DetectedVendorFormat::JcampDx));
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
            writer.write_all(&fs::read(vdir.join("procpar")).unwrap()).unwrap();
            writer.start_file("sample.fid/fid", opts).unwrap();
            writer.write_all(&fs::read(vdir.join("fid")).unwrap()).unwrap();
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
        fs::write(&corrupt_jdx, "##TITLE= Broken\n##XYDATA=(X++(Y..Y))\n???\n##END=\n").unwrap();
        assert!(load_multi_vendor_1d(&corrupt_jdx).is_err());

        let _ = fs::remove_dir_all(&root);
    }
}

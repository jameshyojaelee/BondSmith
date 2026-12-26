//! v1.3 Engine Operations:
//! - Certified Analytical Chromatography (`ms_analyze_chiral_certified_impl`): racemate-verified
//!   chiral `%ee` / `er` across `USP <621> Harmonized`, `USP Legacy Tangent`, and `Foley-Dorsey EMG`,
//!   with automatic rider-peak exponential tangent skim detection (pure-Rust: Desktop, Plugin, WASM).
//! - 3D Photodiode Array Spectral Homogeneity (`ms_analyze_pda_homogeneity_impl`): Beer-Lambert
//!   (`> 1.2 AU`) guarded UV-Vis chromophore similarity via streaming `IndexedMzmlReader` on native
//!   and `PdaMatrix::parse_mzml_bytes` on WASM (pure-Rust: Desktop, Plugin, WASM).
//! - Offline-First Open Chemistry Lookup & Verified SI-to-ORD Deposit (`#[cfg(not(target_arch = "wasm32"))]`),
//!   backed by physically isolated SQLite shards in `bondsmith-lookup` and honoring
//!   `BONDSMITH_ZERO_EGRESS=1` and `BONDSMITH_LOOKUP_PACK_DIR`.

use base64::Engine as _;
use base64::engine::general_purpose::STANDARD as BASE64;
use serde::{Deserialize, Serialize};
#[cfg(not(target_arch = "wasm32"))]
use serde_json::Value;
use spectra_io::chromatography::{
    CertifiedChiralConfig, CertifiedChiralEeReport, MethodConvention, PeakMetrics, PeakSplitMode,
    compute_chiral_ee,
};
use spectra_io::mzml::{ChromatogramKind, ChromatogramTrace, MAX_MZML_BYTES, MzmlRun};
use spectra_io::pda::PdaMatrix;
pub use spectra_io::pda::PdaHomogeneityReport;

use crate::v05_dto::validate_existing_input_path;
use crate::v05_engine::V05SessionState;

#[cfg(not(target_arch = "wasm32"))]
use std::path::{Path, PathBuf};
#[cfg(not(target_arch = "wasm32"))]
use std::sync::{Mutex, OnceLock};

#[cfg(not(target_arch = "wasm32"))]
pub use bondsmith_lookup::{
    BlurredReactionPreview, CompoundLookupResponse, NmrRefLookupResponse, OrdDepositBundle,
    ReactionLookupResponse,
};
#[cfg(not(target_arch = "wasm32"))]
use bondsmith_lookup::{
    CompoundLookupQuery, IsolatedShardManager, LookupPrivacyMode, NmrRefLookupQuery,
    OrdCharacterizationInput, OrdComponentInput, OrdComponentRole, OrdConditionInput,
    OrdDepositLicense, OrdDepositRequest as CoreOrdDepositRequest, ReactionLookupQuery, ScaleClass,
    ShardPaths, blur_reaction_center, export_verified_ord_deposit, lookup_compound_novelty,
    lookup_reaction_precedents, lookup_reference_nmr, open_in_memory_seed_pack,
    resolve_privacy_mode, validate_inchikey,
};
#[cfg(not(target_arch = "wasm32"))]
use uuid::Uuid;

/// Environment variable pointing to an optional on-disk directory containing all 6 isolated
/// `bondsmith-lookup` SQLite shards.
#[cfg(not(target_arch = "wasm32"))]
pub const LOOKUP_PACK_DIR_ENV: &str = "BONDSMITH_LOOKUP_PACK_DIR";

// =============================================================================
// 1. Pure-Rust Certified Chiral %ee & 3D PDA Homogeneity (Desktop + Plugin + WASM)
// =============================================================================

/// Request payload for `ms_analyze_chiral_certified`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct ChiralCertifiedRequest {
    #[serde(default, alias = "sampleMzmlPath")]
    pub sample_mzml_path: Option<String>,
    #[serde(default, alias = "sampleTraceJson")]
    pub sample_trace_json: Option<String>,
    #[serde(default, alias = "sampleMzmlBytesB64", alias = "sample_mzml_bytes_base64")]
    pub sample_mzml_bytes_b64: Option<String>,
    #[serde(default, alias = "racemateMzmlPath")]
    pub racemate_mzml_path: Option<String>,
    #[serde(default, alias = "racemateTraceJson")]
    pub racemate_trace_json: Option<String>,
    #[serde(
        default,
        alias = "racemateMzmlBytesB64",
        alias = "racemate_mzml_bytes_base64"
    )]
    pub racemate_mzml_bytes_b64: Option<String>,
    /// `"usp621_harmonized"` (default) | `"usp_legacy_tangent"` | `"foley_dorsey_emg"`.
    #[serde(default)]
    pub convention: Option<String>,
    /// `"auto"` (default) | `"perpendicular_drop"` | `"exponential_tangent_skim"`.
    #[serde(default, alias = "splitMode")]
    pub split_mode: Option<String>,
    #[serde(default, alias = "rtToleranceMin")]
    pub rt_tolerance_min: Option<f64>,
    #[serde(default, alias = "maxRacemateEePct")]
    pub max_racemate_ee_pct: Option<f64>,
    #[serde(default, alias = "minResolutionRs")]
    pub min_resolution_rs: Option<f64>,
}

/// Wire DTO for `ms_analyze_chiral_certified`, preserving every field of
/// [`CertifiedChiralEeReport`] while also exposing `er_major` / `er_minor` aliases matching the
/// shared frontend IPC contract.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CertifiedChiralEeReportDto {
    pub convention: MethodConvention,
    pub convention_badge: String,
    pub split_mode: PeakSplitMode,
    pub split_mode_requested: String,
    pub has_paired_racemate: bool,
    pub ee_pct: f64,
    /// Perpendicular-drop `%ee` reference value for direct rider-skim comparison.
    pub perp_drop_ee_pct: f64,
    /// Major enantiomer percentage in `[50.0, 100.0]` (same numeric value as `er_major_pct`).
    pub er_major: f64,
    /// Minor enantiomer percentage in `[0.0, 50.0]` (same numeric value as `er_minor_pct`).
    pub er_minor: f64,
    pub er_major_pct: f64,
    pub er_minor_pct: f64,
    pub er_formatted: String,
    pub major_enantiomer: usize,
    pub enantiomer_1_area: f64,
    pub enantiomer_2_area: f64,
    pub enantiomer_1_rt_min: Option<f64>,
    pub enantiomer_2_rt_min: Option<f64>,
    pub racemate_ee_pct: Option<f64>,
    pub resolution_rs: Option<f64>,
    pub enantiomer_1_metrics: Option<PeakMetrics>,
    pub enantiomer_2_metrics: Option<PeakMetrics>,
    pub rider_skim_recommended: bool,
    pub certified: bool,
    pub warnings: Vec<String>,
    pub summary: String,
}

impl CertifiedChiralEeReportDto {
    fn from_core(
        report: CertifiedChiralEeReport,
        split_mode_requested: String,
        perp_drop_ee_pct: f64,
    ) -> Self {
        Self {
            convention: report.convention,
            convention_badge: report.convention_badge,
            split_mode: report.split_mode,
            split_mode_requested,
            has_paired_racemate: report.has_paired_racemate,
            ee_pct: report.ee_pct,
            perp_drop_ee_pct,
            er_major: report.er_major_pct,
            er_minor: report.er_minor_pct,
            er_major_pct: report.er_major_pct,
            er_minor_pct: report.er_minor_pct,
            er_formatted: report.er_formatted,
            major_enantiomer: report.major_enantiomer,
            enantiomer_1_area: report.enantiomer_1_area,
            enantiomer_2_area: report.enantiomer_2_area,
            enantiomer_1_rt_min: report.enantiomer_1_rt_min,
            enantiomer_2_rt_min: report.enantiomer_2_rt_min,
            racemate_ee_pct: report.racemate_ee_pct,
            resolution_rs: report.resolution_rs,
            enantiomer_1_metrics: report.enantiomer_1_metrics,
            enantiomer_2_metrics: report.enantiomer_2_metrics,
            rider_skim_recommended: report.rider_skim_recommended,
            certified: report.certified,
            warnings: report.warnings,
            summary: report.summary,
        }
    }
}

/// Request payload for `ms_analyze_pda_homogeneity`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct PdaHomogeneityRequest {
    #[serde(default, alias = "mzmlPath")]
    pub mzml_path: Option<String>,
    #[serde(
        default,
        alias = "mzmlBytesB64",
        alias = "mzmlBytesBase64",
        alias = "mzml_bytes_base64"
    )]
    pub mzml_bytes_b64: Option<String>,
    #[serde(alias = "startMin")]
    pub start_min: f64,
    #[serde(alias = "endMin")]
    pub end_min: f64,
    #[serde(default, alias = "noiseFloorAu")]
    pub noise_floor_au: Option<f64>,
}

fn parse_method_convention(raw: Option<&str>) -> Result<MethodConvention, String> {
    let Some(s) = raw.map(str::trim).filter(|s| !s.is_empty()) else {
        return Ok(MethodConvention::Usp621Harmonized);
    };
    match s.to_ascii_lowercase().replace('-', "_").as_str() {
        "usp621_harmonized" | "usp_621_harmonized" | "usp621" | "harmonized" | "fwhm" => {
            Ok(MethodConvention::Usp621Harmonized)
        }
        "usp_legacy_tangent" | "usp_legacy" | "legacy_tangent" | "tangent" => {
            Ok(MethodConvention::UspLegacyTangent)
        }
        "foley_dorsey_emg" | "foley_dorsey" | "emg" => Ok(MethodConvention::FoleyDorseyEmg),
        other => Err(format!(
            "unsupported chromatography convention `{other}` (expected `usp621_harmonized`, `usp_legacy_tangent`, or `foley_dorsey_emg`)"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum RequestedSplitMode {
    Auto,
    PerpendicularDrop,
    ExponentialTangentSkim,
}

impl RequestedSplitMode {
    fn as_str(self) -> &'static str {
        match self {
            Self::Auto => "auto",
            Self::PerpendicularDrop => "perpendicular_drop",
            Self::ExponentialTangentSkim => "exponential_tangent_skim",
        }
    }
}

fn parse_split_mode(raw: Option<&str>) -> Result<RequestedSplitMode, String> {
    let Some(s) = raw.map(str::trim).filter(|s| !s.is_empty()) else {
        return Ok(RequestedSplitMode::Auto);
    };
    match s.to_ascii_lowercase().replace('-', "_").as_str() {
        "auto" => Ok(RequestedSplitMode::Auto),
        "perpendicular_drop" | "perpendicular" | "drop" => {
            Ok(RequestedSplitMode::PerpendicularDrop)
        }
        "exponential_tangent_skim" | "tangent_skim" | "exponential_skim" | "skim" => {
            Ok(RequestedSplitMode::ExponentialTangentSkim)
        }
        other => Err(format!(
            "unsupported peak split_mode `{other}` (expected `auto`, `perpendicular_drop`, or `exponential_tangent_skim`)"
        )),
    }
}

#[derive(Debug, Deserialize)]
struct FlexibleTraceJson {
    #[serde(default)]
    id: Option<String>,
    #[serde(default, alias = "rtMin", alias = "times", alias = "x", alias = "t")]
    rt_min: Vec<f64>,
    #[serde(
        default,
        alias = "absorbance_mau",
        alias = "absorbanceMau",
        alias = "absorbance",
        alias = "signal",
        alias = "y"
    )]
    intensities: Vec<f64>,
    #[serde(default, alias = "wavelengthNm")]
    wavelength_nm: Option<f64>,
}

fn parse_trace_json(raw: &str, default_id: &str) -> Result<ChromatogramTrace, String> {
    let trimmed = raw.trim();
    if trimmed.is_empty() {
        return Err(format!("{default_id} trace JSON must not be empty"));
    }
    if let Ok(trace) = serde_json::from_str::<ChromatogramTrace>(trimmed)
        && !trace.rt_min.is_empty()
        && trace.rt_min.len() == trace.intensities.len()
    {
        return Ok(trace);
    }
    if let Ok(pairs) = serde_json::from_str::<Vec<[f64; 2]>>(trimmed)
        && !pairs.is_empty()
    {
        let rt_min: Vec<f64> = pairs.iter().map(|p| p[0]).collect();
        let intensities: Vec<f64> = pairs.iter().map(|p| p[1]).collect();
        return Ok(ChromatogramTrace::from_points(
            default_id.to_owned(),
            ChromatogramKind::UvAbsorbance,
            rt_min,
            intensities,
            None,
        ));
    }
    let flex: FlexibleTraceJson = serde_json::from_str(trimmed)
        .map_err(|e| format!("failed to parse {default_id} trace JSON: {e}"))?;
    if flex.rt_min.is_empty() || flex.rt_min.len() != flex.intensities.len() {
        return Err(format!(
            "{default_id} trace JSON requires non-empty equal-length `rt_min` and `intensities` arrays"
        ));
    }
    Ok(ChromatogramTrace::from_points(
        flex.id.unwrap_or_else(|| default_id.to_owned()),
        ChromatogramKind::UvAbsorbance,
        flex.rt_min,
        flex.intensities,
        None,
    )
    .with_wavelength_nm(flex.wavelength_nm))
}

fn select_chiral_trace_from_chromatograms(
    chromatograms: &[ChromatogramTrace],
    tic: Option<&ChromatogramTrace>,
    label: &str,
) -> Result<ChromatogramTrace, String> {
    if let Some(uv) = chromatograms.iter().find(|c| {
        (c.kind == ChromatogramKind::UvAbsorbance || c.wavelength_nm.is_some())
            && !c.rt_min.is_empty()
    }) {
        return Ok(uv.clone());
    }
    if let Some(t) = tic
        && !t.rt_min.is_empty()
    {
        return Ok(t.clone());
    }
    if let Some(first) = chromatograms.iter().find(|c| !c.rt_min.is_empty()) {
        return Ok(first.clone());
    }
    Err(format!(
        "{label} .mzML contains no UV-DAD or TIC chromatogram trace"
    ))
}

fn load_chiral_trace_from_mzml_path(raw_path: &str, label: &str) -> Result<ChromatogramTrace, String> {
    let path = validate_existing_input_path(raw_path)?;
    #[cfg(not(target_arch = "wasm32"))]
    {
        let mut reader = spectra_io::indexed_mzml::IndexedMzmlReader::open(&path)
            .map_err(|e| format!("failed opening {label} mzML `{}`: {e}", path.display()))?;
        let chrom_ids: Vec<String> = reader
            .list_chromatogram_ids()
            .into_iter()
            .map(str::to_owned)
            .collect();
        let mut chroms = Vec::with_capacity(chrom_ids.len());
        for cid in &chrom_ids {
            if let Ok(tr) = reader.read_chromatogram_by_id(cid) {
                chroms.push(tr);
            }
        }
        if let Ok(tr) = select_chiral_trace_from_chromatograms(&chroms, None, label) {
            return Ok(tr);
        }
        // Fallback: if no chromatogramList was present, build TIC from MzmlRun if small enough.
        let run = MzmlRun::read(&path)
            .map_err(|e| format!("failed reading {label} mzML `{}`: {e}", path.display()))?;
        select_chiral_trace_from_chromatograms(&run.chromatograms, Some(&run.tic), label)
    }
    #[cfg(target_arch = "wasm32")]
    {
        let run = MzmlRun::read(&path)
            .map_err(|e| format!("failed reading {label} mzML `{}`: {e}", path.display()))?;
        select_chiral_trace_from_chromatograms(&run.chromatograms, Some(&run.tic), label)
    }
}

fn decode_mzml_b64(b64: &str, label: &str) -> Result<Vec<u8>, String> {
    let trimmed = b64.trim();
    if trimmed.is_empty() {
        return Err(format!("{label} mzML base64 payload must not be empty"));
    }
    // Base64 expands 3 bytes into 4 chars; guard before decoding.
    let approx_bytes = (trimmed.len() / 4) * 3;
    if approx_bytes > MAX_MZML_BYTES {
        return Err(format!(
            "{label} mzML base64 payload exceeds maximum {} bytes",
            MAX_MZML_BYTES
        ));
    }
    let bytes = BASE64
        .decode(trimmed)
        .map_err(|e| format!("invalid base64 for {label} mzML: {e}"))?;
    if bytes.len() > MAX_MZML_BYTES {
        return Err(format!(
            "{label} mzML payload ({} bytes) exceeds maximum {} bytes",
            bytes.len(),
            MAX_MZML_BYTES
        ));
    }
    Ok(bytes)
}

fn load_chiral_trace_from_mzml_b64(b64: &str, label: &str) -> Result<ChromatogramTrace, String> {
    let bytes = decode_mzml_b64(b64, label)?;
    let run = MzmlRun::parse_bytes(&bytes)
        .map_err(|e| format!("failed parsing {label} mzML bytes: {e}"))?;
    select_chiral_trace_from_chromatograms(&run.chromatograms, Some(&run.tic), label)
}

/// Pure-Rust implementation of `ms_analyze_chiral_certified` (shared by Desktop, Plugin, and WASM).
pub fn ms_analyze_chiral_certified_impl(
    req: &ChiralCertifiedRequest,
    v05: Option<&V05SessionState>,
) -> Result<CertifiedChiralEeReportDto, String> {
    let convention = parse_method_convention(req.convention.as_deref())?;
    let requested_split = parse_split_mode(req.split_mode.as_deref())?;

    let sample_trace = if let Some(json_str) = req
        .sample_trace_json
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        parse_trace_json(json_str, "sample")?
    } else if let Some(b64) = req
        .sample_mzml_bytes_b64
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        load_chiral_trace_from_mzml_b64(b64, "sample")?
    } else if let Some(path) = req
        .sample_mzml_path
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        load_chiral_trace_from_mzml_path(path, "sample")?
    } else if let Some(session) = v05 {
        let guard = session
            .inner
            .lock()
            .map_err(|_| "v05 session lock poisoned".to_owned())?;
        let loaded = guard
            .active_mzml
            .as_ref()
            .ok_or_else(|| {
                "sample_trace_json, sample_mzml_path, or an active loaded .mzML run is required"
                    .to_owned()
            })?;
        select_chiral_trace_from_chromatograms(
            &loaded.run.chromatograms,
            Some(&loaded.run.tic),
            "active sample",
        )?
    } else {
        return Err(
            "sample_trace_json or sample_mzml_path is required for chiral analysis".to_owned(),
        );
    };

    let racemate_trace = if let Some(json_str) = req
        .racemate_trace_json
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        Some(parse_trace_json(json_str, "racemate")?)
    } else if let Some(b64) = req
        .racemate_mzml_bytes_b64
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        Some(load_chiral_trace_from_mzml_b64(b64, "racemate")?)
    } else if let Some(path) = req
        .racemate_mzml_path
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        Some(load_chiral_trace_from_mzml_path(path, "racemate")?)
    } else {
        None
    };

    let initial_split = match requested_split {
        RequestedSplitMode::Auto | RequestedSplitMode::PerpendicularDrop => {
            PeakSplitMode::PerpendicularDrop
        }
        RequestedSplitMode::ExponentialTangentSkim => PeakSplitMode::ExponentialTangentSkim,
    };

    let mut cfg = CertifiedChiralConfig {
        convention,
        split_mode: initial_split,
        ..CertifiedChiralConfig::default()
    };
    if let Some(rt_tol) = req.rt_tolerance_min {
        cfg.rt_tolerance_min = rt_tol;
    }
    if let Some(max_rac) = req.max_racemate_ee_pct {
        cfg.max_racemate_ee_pct = max_rac;
    }
    if let Some(min_rs) = req.min_resolution_rs {
        cfg.min_resolution_rs = min_rs;
    }

    let mut report = compute_chiral_ee(&sample_trace, racemate_trace.as_ref(), &cfg)
        .map_err(|e| format!("chiral %ee analysis failed: {e}"))?;

    let mut perp_drop_ee_pct = report.ee_pct;
    if requested_split == RequestedSplitMode::ExponentialTangentSkim {
        let mut perp_cfg = cfg;
        perp_cfg.split_mode = PeakSplitMode::PerpendicularDrop;
        if let Ok(perp_report) = compute_chiral_ee(&sample_trace, racemate_trace.as_ref(), &perp_cfg)
        {
            perp_drop_ee_pct = perp_report.ee_pct;
        }
    } else if requested_split == RequestedSplitMode::Auto && report.rider_skim_recommended {
        cfg.split_mode = PeakSplitMode::ExponentialTangentSkim;
        if let Ok(skimmed) = compute_chiral_ee(&sample_trace, racemate_trace.as_ref(), &cfg) {
            report = skimmed;
        }
    }

    Ok(CertifiedChiralEeReportDto::from_core(
        report,
        requested_split.as_str().to_owned(),
        perp_drop_ee_pct,
    ))
}

/// Pure-Rust implementation of `ms_analyze_pda_homogeneity` (shared by Desktop, Plugin, and WASM).
pub fn ms_analyze_pda_homogeneity_impl(
    req: &PdaHomogeneityRequest,
    v05: Option<&V05SessionState>,
) -> Result<PdaHomogeneityReport, String> {
    if !(req.start_min.is_finite() && req.end_min.is_finite()) {
        return Err("start_min and end_min must be finite numbers".to_owned());
    }
    let noise_floor = req.noise_floor_au.unwrap_or(0.01);
    if !noise_floor.is_finite() || noise_floor < 0.0 {
        return Err("noise_floor_au must be finite and >= 0".to_owned());
    }

    let matrix = if let Some(b64) = req
        .mzml_bytes_b64
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        let bytes = decode_mzml_b64(b64, "PDA")?;
        PdaMatrix::parse_mzml_bytes(&bytes)
            .map_err(|e| format!("PDA matrix parse failed: {e}"))?
    } else if let Some(raw_path) = req
        .mzml_path
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        load_pda_matrix_from_path(raw_path)?
    } else if let Some(session) = v05 {
        let active_path = {
            let guard = session
                .inner
                .lock()
                .map_err(|_| "v05 session lock poisoned".to_owned())?;
            guard
                .active_mzml
                .as_ref()
                .map(|m| m.source_path.to_string_lossy().into_owned())
        };
        let Some(p) = active_path else {
            return Err(
                "mzml_path, mzml_bytes_b64, or an active loaded .mzML run is required for PDA homogeneity"
                    .to_owned(),
            );
        };
        load_pda_matrix_from_path(&p)?
    } else {
        return Err(
            "mzml_path or mzml_bytes_b64 is required for PDA homogeneity analysis".to_owned(),
        );
    };

    matrix
        .compute_spectral_homogeneity(req.start_min, req.end_min, noise_floor)
        .map_err(|e| format!("PDA spectral homogeneity analysis failed: {e}"))
}

fn load_pda_matrix_from_path(raw_path: &str) -> Result<PdaMatrix, String> {
    let path = validate_existing_input_path(raw_path)?;
    #[cfg(not(target_arch = "wasm32"))]
    {
        let mut reader = spectra_io::indexed_mzml::IndexedMzmlReader::open(&path)
            .map_err(|e| format!("failed opening mzML `{}` for PDA extraction: {e}", path.display()))?;
        reader
            .extract_pda_matrix()
            .map_err(|e| format!("PDA matrix extraction failed (`{}`): {e}", path.display()))
    }
    #[cfg(target_arch = "wasm32")]
    {
        let bytes = std::fs::read(&path)
            .map_err(|e| format!("failed reading mzML `{}`: {e}", path.display()))?;
        PdaMatrix::parse_mzml_bytes(&bytes)
            .map_err(|e| format!("PDA matrix parse failed (`{}`): {e}", path.display()))
    }
}

// =============================================================================
// 2. Native-Only Open Chemistry Lookup & Verified SI-to-ORD Deposit
// =============================================================================

#[cfg(not(target_arch = "wasm32"))]
mod native_lookup {
    use super::*;

    /// Response DTO for `lookup_get_status`.
    #[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
    #[serde(rename_all = "snake_case")]
    pub struct LookupStatusDto {
        pub privacy_mode: String,
        pub zero_egress_enforced: bool,
        pub pack_source: String,
        pub loaded_shards: Vec<String>,
        pub reaction_count: usize,
        pub compound_count: usize,
        pub nmr_ref_count: usize,
        pub byoc_loaded_count: usize,
    }

    /// Request DTO for `lookup_blur_reaction_preview`.
    #[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
    pub struct BlurReactionPreviewRequest {
        #[serde(alias = "reactantSmiles")]
        pub reactant_smiles: String,
        #[serde(alias = "productSmiles")]
        pub product_smiles: String,
        #[serde(default, alias = "radiusBonds")]
        pub radius_bonds: Option<usize>,
    }

    /// Request DTO for `lookup_reaction_precedents`.
    #[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
    pub struct ReactionLookupRequest {
        #[serde(default, alias = "reactionSmiles")]
        pub reaction_smiles: Option<String>,
        #[serde(default, alias = "blurredCenterSmiles")]
        pub blurred_center_smiles: Option<String>,
        #[serde(default, alias = "reactantSmiles")]
        pub reactant_smiles: Option<String>,
        #[serde(default, alias = "productSmiles")]
        pub product_smiles: Option<String>,
        #[serde(default, alias = "reactantFgTags")]
        pub reactant_fg_tags: Vec<String>,
        #[serde(default, alias = "productFgTags")]
        pub product_fg_tags: Vec<String>,
        #[serde(
            default,
            alias = "transformationQuery",
            alias = "transformation_class",
            alias = "transformationClass"
        )]
        pub transformation_query: Option<String>,
        #[serde(default, alias = "excludeProphetic")]
        pub exclude_prophetic: Option<bool>,
        #[serde(default, alias = "scaleFilter")]
        pub scale_filter: Option<String>,
        #[serde(default, alias = "greenSolventOnly")]
        pub green_solvent_only: Option<bool>,
        #[serde(default, alias = "maxTempC")]
        pub max_temp_c: Option<f64>,
        #[serde(default, alias = "metalFilter")]
        pub metal_filter: Option<String>,
        #[serde(default, alias = "includeShareAlikeShards")]
        pub include_share_alike_shards: Option<bool>,
        #[serde(default, alias = "privacyMode")]
        pub privacy_mode: Option<String>,
        #[serde(default, alias = "useBlurredCenter")]
        pub use_blurred_center: Option<bool>,
        #[serde(default, alias = "maxResults", alias = "limit_clusters")]
        pub max_results: Option<usize>,
    }

    /// Request DTO for `lookup_compound_novelty`.
    #[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
    pub struct CompoundLookupRequest {
        #[serde(default)]
        pub smiles: Option<String>,
        #[serde(default, alias = "inchiKey")]
        pub inchikey: Option<String>,
        #[serde(default, alias = "name")]
        pub query: Option<String>,
        #[serde(
            default,
            alias = "connectivityLayerOnly",
            alias = "include_connectivity_layer_matches"
        )]
        pub connectivity_layer_only: Option<bool>,
        #[serde(default, alias = "includeByoc")]
        pub include_byoc: Option<bool>,
        #[serde(default, alias = "includeChemblShareAlike")]
        pub include_chembl_share_alike: Option<bool>,
        #[serde(default, alias = "privacyMode")]
        pub privacy_mode: Option<String>,
    }

    /// Request DTO for `lookup_reference_nmr`.
    #[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
    pub struct NmrRefLookupRequest {
        #[serde(default)]
        pub smiles: Option<String>,
        #[serde(default, alias = "inchiKey")]
        pub inchikey: Option<String>,
        #[serde(default, alias = "compound_name", alias = "compoundName")]
        pub query: Option<String>,
        #[serde(default)]
        pub nucleus: Option<String>,
        #[serde(default)]
        pub solvent: Option<String>,
        #[serde(default, alias = "targetPeaksPpm")]
        pub target_peaks_ppm: Option<Vec<f64>>,
        #[serde(default, alias = "ppmTolerance")]
        pub ppm_tolerance: Option<f64>,
        #[serde(default)]
        pub limit: Option<usize>,
    }

    fn default_ord_license() -> String {
        "cc_by_sa_4".to_owned()
    }

    /// Request DTO for `lookup_export_verified_ord`.
    #[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
    pub struct OrdDepositRequestDto {
        #[serde(default, alias = "reactionId")]
        pub reaction_id: Option<String>,
        pub title: String,
        #[serde(default, alias = "reactionSmiles")]
        pub reaction_smiles: String,
        #[serde(default, alias = "conditionsJson")]
        pub conditions_json: Option<String>,
        #[serde(default, alias = "yieldPct")]
        pub yield_pct: Option<f64>,
        #[serde(default, alias = "embargoUntilDoi")]
        pub embargo_until_doi: bool,
        #[serde(default = "default_ord_license", alias = "depositorLicense")]
        pub depositor_license: String,
        #[serde(default, alias = "doiOrPreprint")]
        pub doi_or_preprint: Option<String>,
        #[serde(default, alias = "nmredataSha256")]
        pub nmredata_sha256: Option<String>,
        #[serde(default, alias = "hrmsVerified")]
        pub hrms_verified: Option<bool>,
        #[serde(default, alias = "allowDepositorEmail")]
        pub allow_depositor_email: Option<bool>,
        #[serde(default, alias = "depositorEmail")]
        pub depositor_email: Option<String>,
        #[serde(default)]
        pub notes: Option<String>,
    }

    struct CachedLookupRuntime {
        pack_source: String,
        privacy_mode: LookupPrivacyMode,
        shards: IsolatedShardManager,
    }

    static LOOKUP_CACHE: OnceLock<Mutex<Option<CachedLookupRuntime>>> = OnceLock::new();

    fn privacy_mode_label(mode: LookupPrivacyMode) -> String {
        match mode {
            LookupPrivacyMode::StrictOffline => "strict_offline".to_owned(),
            LookupPrivacyMode::KAnonymityAndBlurred => "k_anonymity_and_blurred".to_owned(),
        }
    }

    fn parse_requested_privacy_mode(raw: Option<&str>) -> LookupPrivacyMode {
        let opt_in_hybrid = raw.is_some_and(|s| {
            matches!(
                s.trim().to_ascii_lowercase().replace('-', "_").as_str(),
                "k_anonymity_and_blurred" | "hybrid" | "blurred" | "k_anonymity"
            )
        });
        // Always enforces `BONDSMITH_ZERO_EGRESS=1` -> `StrictOffline`.
        resolve_privacy_mode(!opt_in_hybrid, opt_in_hybrid)
    }

    fn has_all_six_shards(dir: &Path) -> bool {
        let p = ShardPaths::from_dir(dir);
        p.uspto_cc0.is_file()
            && p.ord_cc_by_sa_4.is_file()
            && p.chembl_cc_by_sa_3.is_file()
            && p.surechembl_cc_by_4.is_file()
            && p.open_nmr_cc0_ccby.is_file()
            && p.openalex_cc0_meta.is_file()
    }

    fn resolve_pack_dir_override() -> Option<PathBuf> {
        if let Ok(raw) = std::env::var(LOOKUP_PACK_DIR_ENV) {
            let trimmed = raw.trim();
            if !trimmed.is_empty() {
                let p = PathBuf::from(trimmed);
                if p.is_dir() && has_all_six_shards(&p) {
                    return Some(p);
                }
            }
        }
        let home = std::env::var("HOME")
            .ok()
            .or_else(|| std::env::var("USERPROFILE").ok());
        if let Some(h) = home {
            let candidate = PathBuf::from(h)
                .join("OSI-Vault")
                .join("BondSmith")
                .join("lookup-pack");
            if candidate.is_dir() && has_all_six_shards(&candidate) {
                return Some(candidate);
            }
        }
        None
    }

    fn with_lookup_shards<T>(
        requested_privacy: Option<&str>,
        f: impl FnOnce(&IsolatedShardManager, &str) -> Result<T, String>,
    ) -> Result<T, String> {
        let effective_mode = parse_requested_privacy_mode(requested_privacy);
        let dir_override = resolve_pack_dir_override();
        let desired_source = dir_override
            .as_ref()
            .map(|p| p.to_string_lossy().into_owned())
            .unwrap_or_else(|| "bundled_seed_pack".to_owned());

        let lock = LOOKUP_CACHE.get_or_init(|| Mutex::new(None));
        let mut guard = lock
            .lock()
            .map_err(|_| "lookup shard cache lock poisoned".to_owned())?;

        let needs_reload = match guard.as_ref() {
            Some(cached) => {
                cached.pack_source != desired_source || cached.privacy_mode != effective_mode
            }
            None => true,
        };

        if needs_reload {
            let shards = match dir_override {
                Some(ref dir) => IsolatedShardManager::open_dir(dir, effective_mode).map_err(|e| {
                    format!(
                        "failed to open isolated lookup shards from `{}`: {e}",
                        dir.display()
                    )
                })?,
                None => open_in_memory_seed_pack(effective_mode)
                    .map_err(|e| format!("failed to initialize bundled lookup seed pack: {e}"))?,
            };
            *guard = Some(CachedLookupRuntime {
                pack_source: desired_source,
                privacy_mode: effective_mode,
                shards,
            });
        }

        let runtime = guard
            .as_ref()
            .ok_or_else(|| "lookup shard runtime uninitialized".to_owned())?;
        f(&runtime.shards, &runtime.pack_source)
    }

    /// Returns status, shard inventory, row counts, and active zero-egress privacy mode for the
    /// offline-first `bondsmith-lookup` engine (`lookup_get_status`).
    pub fn lookup_get_status_impl() -> Result<LookupStatusDto, String> {
        let zero_egress_enforced = crate::capabilities::is_zero_egress_enforced();
        with_lookup_shards(None, |shards, pack_source| {
            let (reaction_count, compound_count, nmr_ref_count, byoc_loaded_count) = shards
                .row_counts()
                .map_err(|e| format!("failed counting lookup shard rows: {e}"))?;
            let loaded_shards: Vec<String> = shards
                .audit_meta()
                .iter()
                .map(|m| m.shard_name.clone())
                .collect();
            Ok(LookupStatusDto {
                privacy_mode: privacy_mode_label(shards.privacy_mode()),
                zero_egress_enforced,
                pack_source: pack_source.to_owned(),
                loaded_shards,
                reaction_count,
                compound_count,
                nmr_ref_count,
                byoc_loaded_count,
            })
        })
    }

    /// Pure-Rust peripheral-stripped reaction-center preview (`lookup_blur_reaction_preview`).
    pub fn lookup_blur_reaction_preview_impl(
        req: &BlurReactionPreviewRequest,
    ) -> Result<BlurredReactionPreview, String> {
        let radius = req.radius_bonds.unwrap_or(2);
        if radius > 12 {
            return Err(format!("radius_bonds {radius} exceeds safety maximum (12)"));
        }
        blur_reaction_center(&req.reactant_smiles, &req.product_smiles, radius)
            .map_err(|e| format!("reaction center blur failed: {e}"))
    }

    /// Queries physically isolated USPTO (`CC0`) + ORD (`CC BY-SA 4.0`) reaction shards with DOCDB
    /// deduplication, Flask vs. Nanomole HTE separation, prophetic claim quarantine, and
    /// stoichiometry transfer payloads (`lookup_reaction_precedents`).
    pub fn lookup_reaction_precedents_impl(
        req: &ReactionLookupRequest,
    ) -> Result<ReactionLookupResponse, String> {
        if let Some(t) = req.max_temp_c
            && !t.is_finite()
        {
            return Err("max_temp_c must be a finite number".to_owned());
        }

        let scale_filter = match req
            .scale_filter
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty() && !s.eq_ignore_ascii_case("all"))
        {
            Some(tag) => {
                let parsed = ScaleClass::parse_tag(tag);
                if parsed == ScaleClass::Unknown {
                    return Err(format!(
                        "unsupported scale_filter `{tag}` (expected `flask_prep`, `nanomole_hte`, `process_scale`, or `all`)"
                    ));
                }
                Some(parsed)
            }
            None => None,
        };

        let combined_rxn = req
            .reaction_smiles
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_owned)
            .or_else(|| {
                let r = req.reactant_smiles.as_deref().map(str::trim).unwrap_or("");
                let p = req.product_smiles.as_deref().map(str::trim).unwrap_or("");
                if !r.is_empty() && !p.is_empty() {
                    Some(format!("{r}>>{p}"))
                } else {
                    None
                }
            });

        let explicit_blurred = req
            .blurred_center_smiles
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_owned);

        let (reaction_smiles, blurred_center_smiles) = if let Some(blurred) = explicit_blurred {
            (None, Some(blurred))
        } else if req.use_blurred_center == Some(true)
            && let Some(ref rxn) = combined_rxn
            && let Some((lhs, rhs)) = split_reaction_ends(rxn)
        {
            let preview = blur_reaction_center(lhs, rhs, 2)
                .map_err(|e| format!("failed blurring reaction center: {e}"))?;
            (None, Some(preview.blurred_reaction_smiles))
        } else {
            (combined_rxn, None)
        };

        let query = ReactionLookupQuery {
            transformation_class: req
                .transformation_query
                .as_deref()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(str::to_owned),
            reaction_smiles,
            blurred_center_smiles,
            reactant_fg_tags: req.reactant_fg_tags.clone(),
            product_fg_tags: req.product_fg_tags.clone(),
            exclude_prophetic: req.exclude_prophetic.unwrap_or(false),
            scale_filter,
            green_solvent_only: req.green_solvent_only.unwrap_or(false),
            max_temp_c: req.max_temp_c,
            metal_filter: req
                .metal_filter
                .as_deref()
                .map(str::trim)
                .filter(|s| !s.is_empty() && !s.eq_ignore_ascii_case("all"))
                .map(str::to_owned),
            include_share_alike_shards: req.include_share_alike_shards.unwrap_or(true),
            limit_clusters: req.max_results,
        };

        with_lookup_shards(req.privacy_mode.as_deref(), |shards, _| {
            lookup_reaction_precedents(shards, &query)
                .map_err(|e| format!("reaction precedent lookup failed: {e}"))
        })
    }

    /// Queries SureChEMBL (`CC BY 4.0`), USPTO (`CC0`), isolated ChEMBL (`CC BY-SA 3.0`), and
    /// optional local BYOC catalogs for compound novelty and patent families
    /// (`lookup_compound_novelty`).
    pub fn lookup_compound_novelty_impl(
        req: &CompoundLookupRequest,
    ) -> Result<CompoundLookupResponse, String> {
        let mut inchikey = req
            .inchikey
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_owned);
        let smiles = req
            .smiles
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_owned);
        let mut name = req
            .query
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_owned);

        if inchikey.is_none()
            && let Some(ref q) = name
            && validate_inchikey(q).is_ok()
        {
            inchikey = Some(q.clone());
            name = None;
        }

        let include_connectivity = req.connectivity_layer_only.unwrap_or(true);
        let include_byoc = req.include_byoc.unwrap_or(true);
        let include_chembl_share_alike = req.include_chembl_share_alike.unwrap_or(true);
        let primary_query = CompoundLookupQuery {
            inchikey: inchikey.clone(),
            smiles: smiles.clone(),
            name: name.clone(),
            include_connectivity_layer_matches: include_connectivity,
            include_byoc,
            include_chembl_share_alike,
        };

        with_lookup_shards(req.privacy_mode.as_deref(), |shards, _| {
            let mut resp = lookup_compound_novelty(shards, &primary_query)
                .map_err(|e| format!("compound novelty lookup failed: {e}"))?;
            // If only `query` was supplied and no name match was found, try matching `query` as SMILES.
            if resp.query_inchikey.is_none()
                && inchikey.is_none()
                && smiles.is_none()
                && let Some(ref q_as_smiles) = name
            {
                let smiles_fallback = CompoundLookupQuery {
                    inchikey: None,
                    smiles: Some(q_as_smiles.clone()),
                    name: None,
                    include_connectivity_layer_matches: include_connectivity,
                    include_byoc,
                    include_chembl_share_alike,
                };
                if let Ok(fallback_resp) = lookup_compound_novelty(shards, &smiles_fallback)
                    && fallback_resp.query_inchikey.is_some()
                {
                    resp = fallback_resp;
                }
            }
            Ok(resp)
        })
    }

    /// Queries `open_nmr_cc0_ccby.sqlite` (BMRB PD / CC BY 4.0) for reference `1H`/`13C` NMR
    /// stick overlay specs ready for `[Overlay on Active FID]` (`lookup_reference_nmr`).
    pub fn lookup_reference_nmr_impl(
        req: &NmrRefLookupRequest,
    ) -> Result<NmrRefLookupResponse, String> {
        let mut inchikey = req
            .inchikey
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_owned);
        let smiles = req
            .smiles
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_owned);
        let mut compound_name = req
            .query
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_owned);

        if inchikey.is_none()
            && let Some(ref q) = compound_name
            && validate_inchikey(q).is_ok()
        {
            inchikey = Some(q.clone());
            compound_name = None;
        }

        let nucleus = req
            .nucleus
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty() && !s.eq_ignore_ascii_case("all"))
            .map(str::to_owned);
        let solvent = req
            .solvent
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty() && !s.eq_ignore_ascii_case("all"))
            .map(str::to_owned);

        with_lookup_shards(None, |shards, _| {
            if inchikey.is_none()
                && let Some(ref smi) = smiles
            {
                let cmp_query = CompoundLookupQuery {
                    smiles: Some(smi.clone()),
                    ..CompoundLookupQuery::default()
                };
                if let Ok(cmp) = lookup_compound_novelty(shards, &cmp_query) {
                    inchikey = cmp.query_inchikey;
                }
            }

            let query = NmrRefLookupQuery {
                inchikey,
                compound_name,
                nucleus,
                solvent,
                target_peaks_ppm: req.target_peaks_ppm.clone().unwrap_or_default(),
                ppm_tolerance: req.ppm_tolerance,
                limit: req.limit,
            };

            lookup_reference_nmr(shards, &query)
                .map_err(|e| format!("reference NMR lookup failed: {e}"))
        })
    }

    fn split_reaction_ends(rxn: &str) -> Option<(&str, &str)> {
        if let Some((lhs, rhs)) = rxn.split_once(">>") {
            Some((lhs.trim(), rhs.trim()))
        } else {
            let parts: Vec<&str> = rxn.split('>').collect();
            if parts.len() == 3 {
                Some((parts[0].trim(), parts[2].trim()))
            } else {
                None
            }
        }
    }

    fn parse_ord_license(raw: &str) -> Result<OrdDepositLicense, String> {
        match raw.trim().to_ascii_lowercase().replace('-', "_").as_str() {
            "cc_by_sa_4" | "cc_by_sa_4.0" | "cc_by_sa_4_0" | "ccbysa4" | "cc_by_sa" => {
                Ok(OrdDepositLicense::CcBySa4)
            }
            "cc0" | "cc0_1.0" | "cc0_1_0" | "cc_0" | "public_domain" => Ok(OrdDepositLicense::Cc0),
            other => Err(format!(
                "unsupported depositor_license `{other}` (ORD deposits require `cc_by_sa_4` / `CC-BY-SA-4.0` or `cc0` / `CC0-1.0`)"
            )),
        }
    }

    /// Converts a BondSmith reaction + characterization payload into a verified **ORD Reaction
    /// v0.3 JSON** + `NMReData` manifest bundle with PII/path scrubbing and `embargo_until_doi`
    /// enforcement (`lookup_export_verified_ord`).
    pub fn lookup_export_verified_ord_impl(
        req: &OrdDepositRequestDto,
    ) -> Result<OrdDepositBundle, String> {
        let depositor_license = parse_ord_license(&req.depositor_license)?;

        let rxn = req.reaction_smiles.trim();
        let (reactants_str, agents_str, products_str) = if let Some((l, r)) = rxn.split_once(">>") {
            (l.trim(), "", r.trim())
        } else {
            let parts: Vec<&str> = rxn.split('>').collect();
            if parts.len() == 3 {
                (parts[0].trim(), parts[1].trim(), parts[2].trim())
            } else {
                return Err(
                    "reaction_smiles must be in `reactants>>products` or `reactants>reagents>products` format"
                        .to_owned(),
                );
            }
        };

        let mut components: Vec<OrdComponentInput> = Vec::new();
        for (i, smi) in reactants_str
            .split('.')
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .enumerate()
        {
            components.push(OrdComponentInput {
                name: format!("Reactant {}", i + 1),
                smiles: smi.to_owned(),
                inchikey: None,
                role: OrdComponentRole::Reactant,
                equiv: if i == 0 { Some(1.0) } else { None },
                amount_mmol: None,
                volume_ml: None,
            });
        }
        for (i, smi) in agents_str
            .split('.')
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .enumerate()
        {
            components.push(OrdComponentInput {
                name: format!("Reagent {}", i + 1),
                smiles: smi.to_owned(),
                inchikey: None,
                role: OrdComponentRole::Reagent,
                equiv: None,
                amount_mmol: None,
                volume_ml: None,
            });
        }
        for (i, smi) in products_str
            .split('.')
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .enumerate()
        {
            components.push(OrdComponentInput {
                name: format!("Product {}", i + 1),
                smiles: smi.to_owned(),
                inchikey: None,
                role: OrdComponentRole::Product,
                equiv: None,
                amount_mmol: None,
                volume_ml: None,
            });
        }

        let mut conditions = OrdConditionInput::default();
        if let Some(raw_cond) = req
            .conditions_json
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
        {
            let val: Value = serde_json::from_str(raw_cond)
                .map_err(|e| format!("invalid conditions_json: {e}"))?;
            if let Some(obj) = val.as_object() {
                conditions.temperature_c = obj
                    .get("temperature_c")
                    .or_else(|| obj.get("temp_c"))
                    .and_then(Value::as_f64);
                conditions.time_hours = obj.get("time_hours").and_then(Value::as_f64);
                conditions.atmosphere = obj
                    .get("atmosphere")
                    .and_then(Value::as_str)
                    .map(str::to_owned);
                conditions.stirring_rpm = obj
                    .get("stirring_rpm")
                    .and_then(Value::as_u64)
                    .and_then(|v| u32::try_from(v).ok());
                conditions.pressure_atm = obj.get("pressure_atm").and_then(Value::as_f64);

                if let Some(solv) = obj
                    .get("solvent")
                    .and_then(Value::as_str)
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                {
                    components.push(OrdComponentInput {
                        name: solv.to_owned(),
                        smiles: solv.to_owned(),
                        inchikey: None,
                        role: OrdComponentRole::Solvent,
                        equiv: None,
                        amount_mmol: None,
                        volume_ml: None,
                    });
                }
            }
        }

        let reaction_id = req
            .reaction_id
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_owned)
            .unwrap_or_else(|| format!("ord_{}", Uuid::now_v7().simple()));

        let core_req = CoreOrdDepositRequest {
            reaction_id,
            title: req.title.clone(),
            components,
            yield_pct: req.yield_pct,
            conditions,
            characterization: OrdCharacterizationInput {
                nmredata_sha256: req.nmredata_sha256.clone(),
                nmr_nuclei: Vec::new(),
                nmr_solvent: None,
                hrms_verified: req.hrms_verified.unwrap_or(false),
                hrms_formula: None,
                hrms_calc_mz: None,
                hrms_found_mz: None,
            },
            doi_or_preprint: req.doi_or_preprint.clone(),
            depositor_license,
            embargo_until_doi: req.embargo_until_doi,
            allow_depositor_email: req.allow_depositor_email.unwrap_or(false),
            depositor_email: req.depositor_email.clone(),
            notes: req.notes.clone(),
        };

        export_verified_ord_deposit(&core_req)
            .map_err(|e| format!("verified ORD export failed: {e}"))
    }
}

#[cfg(not(target_arch = "wasm32"))]
pub use native_lookup::{
    BlurReactionPreviewRequest, CompoundLookupRequest, LookupStatusDto, NmrRefLookupRequest,
    OrdDepositRequestDto, ReactionLookupRequest, lookup_blur_reaction_preview_impl,
    lookup_compound_novelty_impl, lookup_export_verified_ord_impl, lookup_get_status_impl,
    lookup_reaction_precedents_impl, lookup_reference_nmr_impl,
};

#[cfg(test)]
mod tests {
    use super::*;

    fn synthetic_gaussian_trace(
        id: &str,
        peaks: &[(f64, f64, f64)], // (mu, amp, sigma)
    ) -> ChromatogramTrace {
        let mut rt_min = Vec::with_capacity(401);
        let mut intensities = Vec::with_capacity(401);
        for i in 0..=400 {
            let t = i as f64 * 0.05; // 0..20 min
            let mut y = 0.0_f64;
            for &(mu, amp, sigma) in peaks {
                let z = (t - mu) / sigma;
                y += amp * (-0.5 * z * z).exp();
            }
            rt_min.push(t);
            intensities.push(y);
        }
        ChromatogramTrace::from_points(
            id.to_owned(),
            ChromatogramKind::UvAbsorbance,
            rt_min,
            intensities,
            None,
        )
        .with_wavelength_nm(Some(254.0))
    }

    fn encode_f64_b64(vals: &[f64]) -> String {
        let mut raw = Vec::with_capacity(vals.len() * 8);
        for &v in vals {
            raw.extend_from_slice(&v.to_le_bytes());
        }
        BASE64.encode(&raw)
    }

    fn synthetic_pda_mzml(peak_absorbance_au: f64) -> String {
        let wavelengths = [220.0, 240.0, 254.0, 270.0, 290.0];
        let shape = [0.40, 0.80, 1.00, 0.70, 0.25];
        let wl_b64 = encode_f64_b64(&wavelengths);
        let mut specs = String::new();
        for idx in 0..9usize {
            let rt = 4.0 + idx as f64 * 0.25; // 4.0 .. 6.0 min
            let env = (-(rt - 5.0).powi(2) / (2.0 * 0.45_f64.powi(2))).exp();
            let abs: Vec<f64> = shape.iter().map(|&s| s * peak_absorbance_au * env).collect();
            let abs_b64 = encode_f64_b64(&abs);
            specs.push_str(&format!(
                r#"<spectrum index="{idx}" id="pda={idx}" defaultArrayLength="5">
                  <cvParam accession="MS:1000806" name="absorption spectrum"/>
                  <scanList count="1"><scan>
                    <cvParam accession="MS:1000016" name="scan start time" value="{rt}" unitAccession="UO:0000031" unitName="minute"/>
                  </scan></scanList>
                  <binaryDataArrayList count="2">
                    <binaryDataArray>
                      <cvParam accession="MS:1000523" name="64-bit float"/>
                      <cvParam accession="MS:1000576" name="no compression"/>
                      <cvParam accession="MS:1000617" name="wavelength array"/>
                      <binary>{wl_b64}</binary>
                    </binaryDataArray>
                    <binaryDataArray>
                      <cvParam accession="MS:1000523" name="64-bit float"/>
                      <cvParam accession="MS:1000576" name="no compression"/>
                      <cvParam accession="MS:1000618" name="highest observed wavelength"/>
                      <binary>{abs_b64}</binary>
                    </binaryDataArray>
                  </binaryDataArrayList>
                </spectrum>"#
            ));
        }
        format!(r#"<mzML><run id="pda_test"><spectrumList count="9">{specs}</spectrumList></run></mzML>"#)
    }

    #[test]
    fn v13_cmd7_ms_analyze_chiral_certified_all_conventions_and_racemate_gate() {
        let rac = synthetic_gaussian_trace("rac", &[(6.0, 100.0, 0.20), (9.0, 100.0, 0.20)]);
        let samp = synthetic_gaussian_trace("samp", &[(6.0, 190.0, 0.20), (9.0, 10.0, 0.20)]);

        for (conv, badge_frag) in [
            ("usp621_harmonized", "USP <621> Harmonized"),
            ("usp_legacy_tangent", "USP Legacy"),
            ("foley_dorsey_emg", "Foley-Dorsey EMG"),
        ] {
            let req = ChiralCertifiedRequest {
                sample_trace_json: Some(serde_json::to_string(&samp).unwrap()),
                racemate_trace_json: Some(serde_json::to_string(&rac).unwrap()),
                convention: Some(conv.to_owned()),
                split_mode: Some("auto".to_owned()),
                ..ChiralCertifiedRequest::default()
            };
            let report = ms_analyze_chiral_certified_impl(&req, None).expect("certified chiral");
            assert!(report.certified, "expected certified=true for {conv}");
            assert!(report.convention_badge.contains(badge_frag));
            assert!((report.ee_pct - 90.0).abs() < 0.5, "ee_pct={}", report.ee_pct);
            assert!((report.er_major - 95.0).abs() < 0.5);
            assert!((report.er_minor - 5.0).abs() < 0.5);
            assert!(report.resolution_rs.unwrap() > 1.5);
            assert!(report.racemate_ee_pct.unwrap() < 0.5);
        }

        // Unpaired sample (no racemate) MUST set certified=false with warning.
        let unpaired = ms_analyze_chiral_certified_impl(
            &ChiralCertifiedRequest {
                sample_trace_json: Some(serde_json::to_string(&samp).unwrap()),
                ..ChiralCertifiedRequest::default()
            },
            None,
        )
        .expect("unpaired chiral");
        assert!(!unpaired.certified);
        assert!(!unpaired.warnings.is_empty());
    }

    #[test]
    fn v13_cmd8_ms_analyze_pda_homogeneity_linear_and_saturation_guard() {
        let linear_xml = synthetic_pda_mzml(0.65);
        let req = PdaHomogeneityRequest {
            mzml_bytes_b64: Some(BASE64.encode(linear_xml.as_bytes())),
            start_min: 4.2,
            end_min: 5.8,
            noise_floor_au: Some(0.01),
            ..PdaHomogeneityRequest::default()
        };
        let report = ms_analyze_pda_homogeneity_impl(&req, None).expect("PDA linear");
        assert_eq!(
            report.label,
            "PDA Spectral Homogeneity (Chromophore Similarity)"
        );
        assert!(!report.saturation_warning);
        assert!(report.is_homogeneous);
        assert!(report.max_absorbance_au <= 1.2);
        assert!(report.caveat.contains("enantiomers"));

        // Saturated peak (> 1.2 AU) must trigger Beer-Lambert guard.
        let sat_xml = synthetic_pda_mzml(1.65);
        let sat_report = ms_analyze_pda_homogeneity_impl(
            &PdaHomogeneityRequest {
                mzml_bytes_b64: Some(BASE64.encode(sat_xml.as_bytes())),
                start_min: 4.2,
                end_min: 5.8,
                noise_floor_au: Some(0.01),
                ..PdaHomogeneityRequest::default()
            },
            None,
        )
        .expect("PDA saturated");
        assert!(sat_report.saturation_warning);
        assert!(sat_report.max_absorbance_au > 1.2);
        assert!(!sat_report.is_homogeneous);
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn v13_cmds1_to_6_open_lookup_and_ord_export_end_to_end() {
        // 1. lookup_get_status
        let status = lookup_get_status_impl().expect("lookup_get_status");
        assert_eq!(status.privacy_mode, "strict_offline");
        assert_eq!(status.loaded_shards.len(), 6);
        assert!(status.reaction_count > 0);
        assert!(status.compound_count > 0);
        assert!(status.nmr_ref_count > 0);

        // 2. lookup_blur_reaction_preview
        let blurred = lookup_blur_reaction_preview_impl(&BlurReactionPreviewRequest {
            reactant_smiles: "CCCCCCCCc1ccc(Br)cc1.OB(O)c1ccccc1".to_owned(),
            product_smiles: "CCCCCCCCc1ccc(-c2ccccc2)cc1".to_owned(),
            radius_bonds: Some(2),
        })
        .expect("blur reaction preview");
        assert!(blurred.blurred_reaction_smiles.contains("[*]"));
        assert!(blurred.atoms_stripped > 0);
        assert!(!blurred.outbound_payload_json.contains("CCCCCCCC"));

        // 3. lookup_reaction_precedents
        let rxn_res = lookup_reaction_precedents_impl(&ReactionLookupRequest {
            transformation_query: Some("suzuki".to_owned()),
            exclude_prophetic: Some(false),
            ..ReactionLookupRequest::default()
        })
        .expect("lookup reaction precedents");
        assert!(!rxn_res.clusters.is_empty());
        assert!(
            rxn_res
                .clusters
                .iter()
                .all(|c| !c.stoichiometry_payload.cluster_id.is_empty())
        );

        // 4. lookup_compound_novelty
        let cmp_res = lookup_compound_novelty_impl(&CompoundLookupRequest {
            query: Some("Aspirin".to_owned()),
            connectivity_layer_only: Some(true),
            ..CompoundLookupRequest::default()
        })
        .expect("lookup compound novelty");
        assert!(cmp_res.query_inchikey.is_some());

        // 5. lookup_reference_nmr
        let nmr_res = lookup_reference_nmr_impl(&NmrRefLookupRequest {
            nucleus: Some("1H".to_owned()),
            ..NmrRefLookupRequest::default()
        })
        .expect("lookup reference nmr");
        assert!(!nmr_res.overlays.is_empty());
        assert!(nmr_res.overlays.iter().all(|o| o.nucleus == "1H"));

        // 6. lookup_export_verified_ord (embargo blocks public submission until DOI present)
        let ord_embargoed = lookup_export_verified_ord_impl(&OrdDepositRequestDto {
            title: "Suzuki coupling of 4-bromoanisole".to_owned(),
            reaction_smiles: "COc1ccc(Br)cc1.OB(O)c1ccccc1>>COc1ccc(-c2ccccc2)cc1".to_owned(),
            conditions_json: Some(r#"{"temp_c":80.0,"time_hours":12.0,"solvent":"EtOH/H2O"}"#.to_owned()),
            yield_pct: Some(92.5),
            embargo_until_doi: true,
            depositor_license: "cc_by_sa_4".to_owned(),
            doi_or_preprint: None,
            nmredata_sha256: Some("a".repeat(64)),
            hrms_verified: Some(true),
            ..OrdDepositRequestDto::default()
        })
        .expect("ord export embargoed");
        assert!(!ord_embargoed.ready_for_public_submission);
        assert_eq!(ord_embargoed.ord_json_sha256.len(), 64);

        let ord_ready = lookup_export_verified_ord_impl(&OrdDepositRequestDto {
            title: "Suzuki coupling of 4-bromoanisole".to_owned(),
            reaction_smiles: "COc1ccc(Br)cc1.OB(O)c1ccccc1>>COc1ccc(-c2ccccc2)cc1".to_owned(),
            yield_pct: Some(92.5),
            embargo_until_doi: true,
            depositor_license: "cc0".to_owned(),
            doi_or_preprint: Some("10.1021/jacs.5b00001".to_owned()),
            ..OrdDepositRequestDto::default()
        })
        .expect("ord export ready");
        assert!(ord_ready.ready_for_public_submission);
    }
}

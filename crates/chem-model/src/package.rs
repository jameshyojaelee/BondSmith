//! Isomorphic `.chem/` directory package and `.chemz` ZIP atomic I/O.
//!
//! Guarantees:
//! - `compounds/<id>/structure.scene.json` is the **sole source of truth** (never writes `.cdxml`).
//! - All JSON files use deterministic, recursively key-sorted 2-space pretty formatting + trailing `\n`.
//! - Every save writes a sandbox-safe `preview.svg` strictly `< 30 KB` (`MAX_PREVIEW_SVG_BYTES`).
//! - Directory and ZIP writes are atomic (write to sibling temp -> `sync_all()` -> rename).
//! - `.chem/` <-> `.chemz` conversion is lossless and deterministic (sorted entries, fixed ZIP mtime).

use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File, OpenOptions};
use std::io::{Read as _, Write as _};
use std::path::{Component, Path, PathBuf};

use serde::Serialize;
use serde::de::DeserializeOwned;
use sha2::{Digest as _, Sha256};
use thiserror::Error;
use uuid::Uuid;
use zip::write::SimpleFileOptions;
use zip::{CompressionMethod, DateTime, ZipArchive, ZipWriter};

use crate::ids::AssignmentLink;
use crate::scene::{SceneError, SceneGraph};
use crate::study::{
    ApodizationFunction, Compound, CompoundMetadata, DspRecipe, MultipletRecord,
    PersistedManualPeak, RawDataPolicy, SpectrumMeta, SpectrumRecord, Study, StudyManifest,
    StyleDocument,
};

/// Hard size ceiling for cached `.chem/preview.svg` (`< 30 KB`).
pub const MAX_PREVIEW_SVG_BYTES: usize = 30 * 1024;

/// Maximum size of a single raw 2D binary blob stored under `spectra_2d_raw/<key>` (`128 MiB`).
pub const MAX_RAW_2D_BLOB_BYTES: usize = 128 * 1024 * 1024;

/// Directory prefix inside `.chem/` and `.chemz` archives for persisted raw 2D blobs.
const RAW_2D_BLOBS_PREFIX: &str = "spectra_2d_raw/";

/// Maximum inflated size of a single `.chemz` / `.chem/` entry (scene/meta JSON are KB-sized;
/// 64 MiB is orders of magnitude of headroom while stopping decompression/disk bombs).
const MAX_CHEMZ_ENTRY_BYTES: u64 = 64 * 1024 * 1024;
/// Maximum total inflated size of all `.chemz` / `.chem/` entries.
const MAX_CHEMZ_TOTAL_BYTES: u64 = 512 * 1024 * 1024;
/// Maximum number of file entries in a single `.chemz` or `.chem/` package.
const MAX_PACKAGE_ENTRIES: usize = 10_000;

/// Errors returned by `.chem/` and `.chemz` persistence routines.
#[derive(Debug, Error)]
pub enum PackageError {
    #[error("I/O error at `{path}`: {source}")]
    Io {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },
    #[error("JSON error in `{entry}`: {source}")]
    Json {
        entry: String,
        #[source]
        source: serde_json::Error,
    },
    #[error("ZIP error in `{path}`: {source}")]
    Zip {
        path: PathBuf,
        #[source]
        source: zip::result::ZipError,
    },
    #[error("scene validation failed for compound `{compound_id}`: {source}")]
    InvalidScene {
        compound_id: String,
        #[source]
        source: SceneError,
    },
    #[error("invalid package identifier `{id}` ({kind}): must match `[A-Za-z0-9_-]+`")]
    InvalidIdentifier { kind: &'static str, id: String },
    #[error("invalid SHA-256 hex digest `{digest}` for spectrum `{spectrum_id}`")]
    InvalidSha256 { spectrum_id: String, digest: String },
    #[error("preview.svg exceeds 30 KB limit ({actual_bytes} > {MAX_PREVIEW_SVG_BYTES} bytes)")]
    PreviewTooLarge { actual_bytes: usize },
    #[error("preview.svg must contain a valid `<svg` root element")]
    InvalidPreviewSvg,
    #[error("unsafe ZIP entry path rejected: `{0}`")]
    UnsafeArchiveEntry(String),
    #[error("missing required package file `{0}`")]
    MissingRequiredFile(String),
    #[error("integrity mismatch for spectrum `{spectrum_id}` raw files: expected SHA-256 `{expected}`, computed `{actual}`")]
    IntegrityMismatch {
        spectrum_id: String,
        expected: String,
        actual: String,
    },
    #[error("package validation error: {0}")]
    Validation(String),
}

/// Computes lowercase hex SHA-256 of arbitrary bytes (used for on-disk `raw_sha256` digests).
#[must_use]
pub fn sha256_hex(bytes: &[u8]) -> String {
    let digest = Sha256::digest(bytes);
    let mut out = String::with_capacity(64);
    for byte in digest {
        use std::fmt::Write as _;
        let _ = write!(out, "{byte:02x}");
    }
    out
}

/// Computes a canonical lowercase hex SHA-256 digest over a `.chem`/`.chemz` spectrum's
/// embedded `raw_files` map: prefers the raw `fid` / `ser` / `1r` file (matching `spectra-io`'s
/// `RawDigests::fid_sha256`), falling back to a single file's digest or a deterministic sorted
/// tree digest across all embedded raw entries.
#[must_use]
pub fn compute_raw_files_sha256(raw_files: &BTreeMap<String, Vec<u8>>) -> Option<String> {
    if raw_files.is_empty() {
        return None;
    }
    if let Some((_, bytes)) = find_primary_raw_entry(raw_files) {
        return Some(sha256_hex(bytes));
    }
    if raw_files.len() == 1
        && let Some(bytes) = raw_files.values().next()
    {
        return Some(sha256_hex(bytes));
    }
    Some(canonical_raw_tree_sha256(raw_files))
}

fn find_primary_raw_entry(raw_files: &BTreeMap<String, Vec<u8>>) -> Option<(&str, &[u8])> {
    for target in ["fid", "ser", "1r"] {
        if let Some((k, v)) = raw_files.iter().find(|(k, _)| {
            k.rsplit('/')
                .next()
                .is_some_and(|leaf| leaf.eq_ignore_ascii_case(target))
        }) {
            return Some((k.as_str(), v.as_slice()));
        }
    }
    None
}

fn canonical_raw_tree_sha256(raw_files: &BTreeMap<String, Vec<u8>>) -> String {
    let mut hasher = Sha256::new();
    for (rel, bytes) in raw_files {
        hasher.update(rel.as_bytes());
        hasher.update([0u8]);
        hasher.update((bytes.len() as u64).to_le_bytes());
        hasher.update(bytes);
    }
    let digest = hasher.finalize();
    let mut out = String::with_capacity(64);
    for byte in digest {
        use std::fmt::Write as _;
        let _ = write!(out, "{byte:02x}");
    }
    out
}

fn verify_embedded_raw_sha256(
    sid: &str,
    expected: &str,
    raw_files: &BTreeMap<String, Vec<u8>>,
) -> Result<(), PackageError> {
    if raw_files.is_empty() || expected.is_empty() {
        return Ok(());
    }
    // The digest of no FID, which was written for spectra that have processed data only. It says
    // nothing about the files that are here.
    let has_fid = find_primary_raw_entry(raw_files)
        .is_some_and(|(k, _)| k.rsplit('/').next().is_some_and(|leaf| leaf.eq_ignore_ascii_case("fid")));
    if !has_fid && expected == sha256_hex(b"") {
        return Ok(());
    }
    let primary = compute_raw_files_sha256(raw_files).unwrap_or_default();
    if primary == expected {
        return Ok(());
    }
    // Also accept `spectra-io`'s combined `fid_acqus_sha256` (`sha256(fid || acqus)`) and
    // full canonical tree hash.
    if let Some((_, fid_bytes)) = find_primary_raw_entry(raw_files)
        && let Some((_, acqus_bytes)) = raw_files.iter().find(|(k, _)| {
            k.rsplit('/')
                .next()
                .is_some_and(|leaf| leaf.eq_ignore_ascii_case("acqus"))
        })
    {
        let mut h = Sha256::new();
        h.update(fid_bytes);
        h.update(acqus_bytes);
        let digest = h.finalize();
        let mut combined = String::with_capacity(64);
        for byte in digest {
            use std::fmt::Write as _;
            let _ = write!(combined, "{byte:02x}");
        }
        if combined == expected {
            return Ok(());
        }
    }
    let tree = canonical_raw_tree_sha256(raw_files);
    if tree == expected {
        return Ok(());
    }
    Err(PackageError::IntegrityMismatch {
        spectrum_id: sid.to_owned(),
        expected: expected.to_owned(),
        actual: primary,
    })
}

/// Returns `true` iff `s` is a valid 64-character lowercase hexadecimal SHA-256 string.
#[must_use]
pub fn is_valid_sha256_hex(s: &str) -> bool {
    s.len() == 64 && s.bytes().all(|b| matches!(b, b'0'..=b'9' | b'a'..=b'f'))
}

/// Serializes any `Serialize` value into deterministic, recursively key-sorted,
/// 2-space indented pretty JSON with a trailing newline (`\n`).
pub fn to_canonical_json_string<T: Serialize>(value: &T) -> Result<String, serde_json::Error> {
    let raw = serde_json::to_value(value)?;
    let sorted = sort_json_value(raw);
    let mut out = serde_json::to_string_pretty(&sorted)?;
    out.push('\n');
    Ok(out)
}

fn sort_json_value(val: serde_json::Value) -> serde_json::Value {
    match val {
        serde_json::Value::Object(map) => {
            let mut entries: Vec<(String, serde_json::Value)> = map
                .into_iter()
                .map(|(k, v)| (k, sort_json_value(v)))
                .collect();
            entries.sort_by(|a, b| a.0.cmp(&b.0));
            let mut sorted = serde_json::Map::with_capacity(entries.len());
            for (k, v) in entries {
                sorted.insert(k, v);
            }
            serde_json::Value::Object(sorted)
        }
        serde_json::Value::Array(items) => {
            serde_json::Value::Array(items.into_iter().map(sort_json_value).collect())
        }
        primitive => primitive,
    }
}

fn validate_safe_id(kind: &'static str, id: &str) -> Result<(), PackageError> {
    if id.is_empty()
        || id.len() > 128
        || !id
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b == b'_' || b == b'-')
    {
        return Err(PackageError::InvalidIdentifier {
            kind,
            id: id.to_owned(),
        });
    }
    Ok(())
}

/// Validates a `spectra_2d_raw/<key>` blob key: non-empty, ASCII alphanumeric + `_` + `-` + `.`,
/// no `..`, not `.`, no `/`, no `\`.
fn validate_raw_2d_blob_key(key: &str) -> Result<(), PackageError> {
    if key.is_empty()
        || key.len() > 128
        || key == "."
        || key.contains("..")
        || key.contains('/')
        || key.contains('\\')
        || !key
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'_' | b'-' | b'.'))
    {
        return Err(PackageError::UnsafeArchiveEntry(format!(
            "invalid raw_2d_blob key `{key}`"
        )));
    }
    Ok(())
}

fn validate_manual_peaks_floats(
    cid: &str,
    sid: &str,
    manual_peaks: &[PersistedManualPeak],
) -> Result<(), PackageError> {
    let pfx = format!("compounds/{cid}/spectra/{sid}/manual_peaks.json");
    for (idx, p) in manual_peaks.iter().enumerate() {
        check_finite_f64(p.ppm, &format!("{pfx}[{idx}].ppm"))?;
        check_finite_f64(p.intensity, &format!("{pfx}[{idx}].intensity"))?;
    }
    Ok(())
}

fn check_finite_f64(val: f64, field: &str) -> Result<(), PackageError> {
    if !val.is_finite() {
        return Err(PackageError::Validation(format!(
            "non-finite float in `{field}`"
        )));
    }
    Ok(())
}

fn check_opt_finite_f64(val: Option<f64>, field: &str) -> Result<(), PackageError> {
    if let Some(v) = val {
        check_finite_f64(v, field)?;
    }
    Ok(())
}

fn validate_compound_metadata_floats(cid: &str, meta: &CompoundMetadata) -> Result<(), PackageError> {
    check_opt_finite_f64(meta.molecular_weight, &format!("compounds/{cid}/compound.json:molecular_weight"))?;
    check_opt_finite_f64(meta.exact_mass, &format!("compounds/{cid}/compound.json:exact_mass"))?;
    Ok(())
}

fn validate_assignments_floats(cid: &str, assignments: &[AssignmentLink]) -> Result<(), PackageError> {
    for (idx, link) in assignments.iter().enumerate() {
        if !link.confidence.is_finite() {
            return Err(PackageError::Validation(format!(
                "non-finite float in `compounds/{cid}/assignments.json[{idx}].confidence`"
            )));
        }
    }
    Ok(())
}

fn validate_spectrum_meta_floats(cid: &str, sid: &str, meta: &SpectrumMeta) -> Result<(), PackageError> {
    check_finite_f64(
        meta.spectrometer_mhz,
        &format!("compounds/{cid}/spectra/{sid}/meta.json:spectrometer_mhz"),
    )
}

fn validate_dsp_recipe_floats(cid: &str, sid: &str, recipe: &DspRecipe) -> Result<(), PackageError> {
    let pfx = format!("compounds/{cid}/spectra/{sid}/recipe.json");
    match recipe.apodization {
        ApodizationFunction::None => {}
        ApodizationFunction::Exponential { lb_hz } => {
            check_finite_f64(lb_hz, &format!("{pfx}:apodization.lb_hz"))?;
        }
        ApodizationFunction::Gaussian { lb_hz, gb } => {
            check_finite_f64(lb_hz, &format!("{pfx}:apodization.lb_hz"))?;
            check_finite_f64(gb, &format!("{pfx}:apodization.gb"))?;
        }
        ApodizationFunction::SineBell { ssb }
        | ApodizationFunction::SquaredSineBell { ssb } => {
            check_finite_f64(ssb, &format!("{pfx}:apodization.ssb"))?;
        }
        ApodizationFunction::Traf { lb_hz } => {
            check_finite_f64(lb_hz, &format!("{pfx}:apodization.lb_hz"))?;
        }
    }
    check_finite_f64(recipe.phase.ph0_deg, &format!("{pfx}:phase.ph0_deg"))?;
    check_finite_f64(recipe.phase.ph1_deg, &format!("{pfx}:phase.ph1_deg"))?;
    check_finite_f64(recipe.phase.pivot_ppm, &format!("{pfx}:phase.pivot_ppm"))?;
    check_finite_f64(recipe.baseline.lambda, &format!("{pfx}:baseline.lambda"))?;
    check_finite_f64(recipe.baseline.ratio, &format!("{pfx}:baseline.ratio"))?;
    check_opt_finite_f64(recipe.pivot_frac, &format!("{pfx}:pivot_frac"))?;
    if let Some(ref sr) = recipe.solvent_ref {
        check_finite_f64(sr.target_ppm, &format!("{pfx}:solvent_ref.target_ppm"))?;
        check_opt_finite_f64(sr.detected_ppm, &format!("{pfx}:solvent_ref.detected_ppm"))?;
        check_finite_f64(sr.delta_ppm, &format!("{pfx}:solvent_ref.delta_ppm"))?;
    }
    check_opt_finite_f64(recipe.manual_delta_ppm, &format!("{pfx}:manual_delta_ppm"))?;
    check_opt_finite_f64(
        recipe.vendor_shift_delta_ppm,
        &format!("{pfx}:vendor_shift_delta_ppm"),
    )?;
    for (idx, &knot) in recipe.manual_baseline_knots_ppm.iter().enumerate() {
        check_finite_f64(knot, &format!("{pfx}:manual_baseline_knots_ppm[{idx}]"))?;
    }
    Ok(())
}

fn validate_multiplets_floats(
    cid: &str,
    sid: &str,
    multiplets: &[MultipletRecord],
) -> Result<(), PackageError> {
    let pfx = format!("compounds/{cid}/spectra/{sid}/multiplets.json");
    for (idx, m) in multiplets.iter().enumerate() {
        check_finite_f64(m.ppm_center, &format!("{pfx}[{idx}].ppm_center"))?;
        check_finite_f64(m.ppm_high, &format!("{pfx}[{idx}].ppm_high"))?;
        check_finite_f64(m.ppm_low, &format!("{pfx}[{idx}].ppm_low"))?;
        check_finite_f64(m.raw_area, &format!("{pfx}[{idx}].raw_area"))?;
        check_opt_finite_f64(m.n_h, &format!("{pfx}[{idx}].n_h"))?;
        for (j, &v) in m.lines_hz.iter().enumerate() {
            check_finite_f64(v, &format!("{pfx}[{idx}].lines_hz[{j}]"))?;
        }
        for (j, &v) in m.j_hz.iter().enumerate() {
            check_finite_f64(v, &format!("{pfx}[{idx}].j_hz[{j}]"))?;
        }
    }
    Ok(())
}

fn build_package_files(study: &Study) -> Result<BTreeMap<String, Vec<u8>>, PackageError> {
    if study.manifest.schema_version != 1 {
        return Err(PackageError::Validation(format!(
            "unsupported manifest schema_version {}",
            study.manifest.schema_version
        )));
    }

    // Build normalized manifest reflecting all compounds deterministically.
    let mut manifest = study.manifest.clone();
    for (id, compound) in &study.compounds {
        validate_safe_id("compound", id)?;
        if compound.meta.id != *id {
            return Err(PackageError::Validation(format!(
                "compound key `{id}` does not match compound.meta.id `{}`",
                compound.meta.id
            )));
        }
        if !manifest.compound_order.contains(id) {
            manifest.compound_order.push(id.clone());
        }
        manifest
            .compound_labels
            .insert(id.clone(), compound.meta.display_label.clone());
    }
    manifest
        .compound_order
        .retain(|id| study.compounds.contains_key(id));
    manifest
        .compound_labels
        .retain(|id, _| study.compounds.contains_key(id));

    let preview_svg = resolve_preview_svg(study)?;

    let mut files: BTreeMap<String, Vec<u8>> = BTreeMap::new();
    insert_json(&mut files, "manifest.json", &manifest)?;
    insert_json(&mut files, "style.json", &study.style)?;
    files.insert("preview.svg".to_owned(), preview_svg.into_bytes());

    for (cid, compound) in &study.compounds {
        compound
            .structure
            .validate()
            .map_err(|source| PackageError::InvalidScene {
                compound_id: cid.clone(),
                source,
            })?;
        validate_compound_metadata_floats(cid, &compound.meta)?;
        validate_assignments_floats(cid, &compound.assignments)?;

        insert_json(&mut files, &format!("compounds/{cid}/compound.json"), &compound.meta)?;
        insert_json(
            &mut files,
            &format!("compounds/{cid}/structure.scene.json"),
            &compound.structure,
        )?;
        insert_json(
            &mut files,
            &format!("compounds/{cid}/assignments.json"),
            &compound.assignments,
        )?;

        for (sid, spec) in &compound.spectra {
            validate_safe_id("spectrum", sid)?;
            if spec.meta.id != *sid {
                return Err(PackageError::Validation(format!(
                    "spectrum key `{sid}` does not match spectrum.meta.id `{}`",
                    spec.meta.id
                )));
            }
            if !spec.meta.raw_sha256.is_empty() && !is_valid_sha256_hex(&spec.meta.raw_sha256) {
                return Err(PackageError::InvalidSha256 {
                    spectrum_id: sid.clone(),
                    digest: spec.meta.raw_sha256.clone(),
                });
            }
            validate_spectrum_meta_floats(cid, sid, &spec.meta)?;
            validate_dsp_recipe_floats(cid, sid, &spec.recipe)?;
            validate_multiplets_floats(cid, sid, &spec.multiplets)?;
            validate_manual_peaks_floats(cid, sid, &spec.manual_peaks)?;

            insert_json(
                &mut files,
                &format!("compounds/{cid}/spectra/{sid}/meta.json"),
                &spec.meta,
            )?;
            insert_json(
                &mut files,
                &format!("compounds/{cid}/spectra/{sid}/recipe.json"),
                &spec.recipe,
            )?;
            insert_json(
                &mut files,
                &format!("compounds/{cid}/spectra/{sid}/multiplets.json"),
                &spec.multiplets,
            )?;
            if !spec.manual_peaks.is_empty() {
                insert_json(
                    &mut files,
                    &format!("compounds/{cid}/spectra/{sid}/manual_peaks.json"),
                    &spec.manual_peaks,
                )?;
            }

            let embed_raw = match study.manifest.raw_data_policy {
                RawDataPolicy::LinkedOnly => false,
                RawDataPolicy::AlwaysEmbed => true,
                RawDataPolicy::EmbedUnderThresholdMb(mb) => {
                    let total_raw: u64 = spec
                        .raw_files
                        .values()
                        .fold(0u64, |acc, b| acc.saturating_add(b.len() as u64));
                    total_raw <= u64::from(mb).saturating_mul(1024 * 1024)
                }
            };
            if embed_raw {
                for (rel_name, raw_bytes) in &spec.raw_files {
                    if !is_safe_archive_path(rel_name) {
                        return Err(PackageError::UnsafeArchiveEntry(rel_name.clone()));
                    }
                    files.insert(
                        format!("compounds/{cid}/spectra/{sid}/raw/{rel_name}"),
                        raw_bytes.clone(),
                    );
                }
            }
        }
    }

    for (key, blob_bytes) in &study.raw_2d_blobs {
        validate_raw_2d_blob_key(key)?;
        if blob_bytes.len() > MAX_RAW_2D_BLOB_BYTES {
            return Err(PackageError::Validation(format!(
                "raw 2D blob `{key}` exceeds the {MAX_RAW_2D_BLOB_BYTES}-byte limit ({} bytes)",
                blob_bytes.len()
            )));
        }
        files.insert(format!("{RAW_2D_BLOBS_PREFIX}{key}"), blob_bytes.clone());
    }

    // Reject file/directory prefix collisions (e.g. `"a"` and `"a/b"`), which would fail on
    // filesystem extraction or `.chem/` atomic saves.
    for path in files.keys() {
        let mut cursor = path.as_str();
        while let Some((dir, _)) = cursor.rsplit_once('/') {
            if files.contains_key(dir) {
                return Err(PackageError::Validation(format!(
                    "package path collision between file `{dir}` and `{path}`"
                )));
            }
            cursor = dir;
        }
    }

    Ok(files)
}

fn insert_json<T: Serialize>(
    files: &mut BTreeMap<String, Vec<u8>>,
    entry: &str,
    value: &T,
) -> Result<(), PackageError> {
    let serialized = to_canonical_json_string(value).map_err(|source| PackageError::Json {
        entry: entry.to_owned(),
        source,
    })?;
    files.insert(entry.to_owned(), serialized.into_bytes());
    Ok(())
}

fn resolve_preview_svg(study: &Study) -> Result<String, PackageError> {
    const BLANK_PREVIEW_SVG: &str = "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 80 40\" width=\"80pt\" height=\"40pt\"><rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/></svg>\n";
    let svg = match &study.preview_svg {
        Some(custom) => custom.clone(),
        None => {
            let generated = if let Some(first_id) = study.manifest.compound_order.first()
                && let Some(compound) = study.compounds.get(first_id)
            {
                compound.structure.render_fallback_preview_svg()
            } else if let Some((_, compound)) = study.compounds.iter().next() {
                compound.structure.render_fallback_preview_svg()
            } else {
                BLANK_PREVIEW_SVG.to_owned()
            };
            // The auto-generated fallback is a convenience thumbnail: long `label_override`
            // strings or far-flung coordinates can push it past 30 KB, which must not make an
            // otherwise valid study unsaveable. Only a caller-supplied preview is rejected.
            if generated.len() > MAX_PREVIEW_SVG_BYTES {
                BLANK_PREVIEW_SVG.to_owned()
            } else {
                generated
            }
        }
    };

    if !svg.contains("<svg") {
        return Err(PackageError::InvalidPreviewSvg);
    }
    if svg.len() > MAX_PREVIEW_SVG_BYTES {
        return Err(PackageError::PreviewTooLarge {
            actual_bytes: svg.len(),
        });
    }
    validate_preview_svg_safe(&svg)?;
    Ok(svg)
}

fn parse_json_entry<T: DeserializeOwned>(
    files: &BTreeMap<String, Vec<u8>>,
    entry: &str,
) -> Result<T, PackageError> {
    let bytes = files
        .get(entry)
        .ok_or_else(|| PackageError::MissingRequiredFile(entry.to_owned()))?;
    serde_json::from_slice(bytes).map_err(|source| PackageError::Json {
        entry: entry.to_owned(),
        source,
    })
}

fn reconstruct_study(files: &BTreeMap<String, Vec<u8>>) -> Result<Study, PackageError> {
    let manifest: StudyManifest = parse_json_entry(files, "manifest.json")?;
    if manifest.schema_version != 1 {
        return Err(PackageError::Validation(format!(
            "unsupported manifest schema_version {}",
            manifest.schema_version
        )));
    }
    let style: StyleDocument = parse_json_entry(files, "style.json")?;
    let preview_svg = match files.get("preview.svg") {
        Some(bytes) => {
            if bytes.len() > MAX_PREVIEW_SVG_BYTES {
                return Err(PackageError::PreviewTooLarge {
                    actual_bytes: bytes.len(),
                });
            }
            let text = String::from_utf8(bytes.clone())
                .map_err(|_| PackageError::InvalidPreviewSvg)?;
            validate_preview_svg_safe(&text)?;
            Some(text)
        }
        None => None,
    };

    // Discover compound IDs from both manifest order and `compounds/<id>/compound.json` entries.
    let mut compound_ids = std::collections::BTreeSet::new();
    for id in &manifest.compound_order {
        validate_safe_id("compound", id)?;
        compound_ids.insert(id.clone());
    }
    for path in files.keys() {
        let parts: Vec<&str> = path.split('/').collect();
        if parts.len() >= 3 && parts[0] == "compounds" {
            validate_safe_id("compound", parts[1])?;
            compound_ids.insert(parts[1].to_owned());
        }
    }

    let mut compounds = BTreeMap::new();
    for cid in compound_ids {
        let meta: CompoundMetadata =
            parse_json_entry(files, &format!("compounds/{cid}/compound.json"))?;
        if meta.id != cid {
            return Err(PackageError::Validation(format!(
                "compound directory `{cid}` does not match compound.json id `{}`",
                meta.id
            )));
        }
        let structure: SceneGraph =
            parse_json_entry(files, &format!("compounds/{cid}/structure.scene.json"))?;
        structure
            .validate()
            .map_err(|source| PackageError::InvalidScene {
                compound_id: cid.clone(),
                source,
            })?;
        validate_compound_metadata_floats(&cid, &meta)?;
        let assignments: Vec<AssignmentLink> =
            if files.contains_key(&format!("compounds/{cid}/assignments.json")) {
                parse_json_entry(files, &format!("compounds/{cid}/assignments.json"))?
            } else {
                Vec::new()
            };
        validate_assignments_floats(&cid, &assignments)?;

        let prefix = format!("compounds/{cid}/spectra/");
        let mut spectrum_ids = std::collections::BTreeSet::new();
        for path in files.keys() {
            if let Some(rest) = path.strip_prefix(&prefix)
                && let Some((sid, _)) = rest.split_once('/')
            {
                validate_safe_id("spectrum", sid)?;
                spectrum_ids.insert(sid.to_owned());
            }
        }

        let mut spectra = BTreeMap::new();
        for sid in spectrum_ids {
            let spec_meta: SpectrumMeta =
                parse_json_entry(files, &format!("compounds/{cid}/spectra/{sid}/meta.json"))?;
            if spec_meta.id != sid {
                return Err(PackageError::Validation(format!(
                    "spectrum directory `{sid}` does not match meta.json id `{}`",
                    spec_meta.id
                )));
            }
            if !spec_meta.raw_sha256.is_empty() && !is_valid_sha256_hex(&spec_meta.raw_sha256) {
                return Err(PackageError::InvalidSha256 {
                    spectrum_id: sid.clone(),
                    digest: spec_meta.raw_sha256,
                });
            }
            validate_spectrum_meta_floats(&cid, &sid, &spec_meta)?;
            if spec_meta.spectrometer_mhz < 0.0 {
                return Err(PackageError::Validation(format!(
                    "negative spectrometer_mhz ({}) for spectrum `{sid}`",
                    spec_meta.spectrometer_mhz
                )));
            }
            let recipe: DspRecipe =
                if files.contains_key(&format!("compounds/{cid}/spectra/{sid}/recipe.json")) {
                    parse_json_entry(files, &format!("compounds/{cid}/spectra/{sid}/recipe.json"))?
                } else {
                    DspRecipe::default()
                };
            validate_dsp_recipe_floats(&cid, &sid, &recipe)?;
            if recipe.baseline.lambda <= 0.0 {
                return Err(PackageError::Validation(format!(
                    "non-positive baseline.lambda ({}) for spectrum `{sid}`",
                    recipe.baseline.lambda
                )));
            }
            let multiplets: Vec<MultipletRecord> =
                if files.contains_key(&format!("compounds/{cid}/spectra/{sid}/multiplets.json")) {
                    parse_json_entry(
                        files,
                        &format!("compounds/{cid}/spectra/{sid}/multiplets.json"),
                    )?
                } else {
                    Vec::new()
                };
            validate_multiplets_floats(&cid, &sid, &multiplets)?;
            for (idx, m) in multiplets.iter().enumerate() {
                if m.ppm_high < m.ppm_low {
                    return Err(PackageError::Validation(format!(
                        "multiplet[{idx}] in spectrum `{sid}` has ppm_high ({}) < ppm_low ({})",
                        m.ppm_high, m.ppm_low
                    )));
                }
            }
            let manual_peaks: Vec<PersistedManualPeak> = if files
                .contains_key(&format!("compounds/{cid}/spectra/{sid}/manual_peaks.json"))
            {
                parse_json_entry(
                    files,
                    &format!("compounds/{cid}/spectra/{sid}/manual_peaks.json"),
                )?
            } else {
                Vec::new()
            };
            validate_manual_peaks_floats(&cid, &sid, &manual_peaks)?;
            let raw_prefix = format!("compounds/{cid}/spectra/{sid}/raw/");
            let mut raw_files = BTreeMap::new();
            for (path, bytes) in files {
                if let Some(rel) = path.strip_prefix(&raw_prefix) {
                    if !is_safe_archive_path(rel) {
                        return Err(PackageError::UnsafeArchiveEntry(path.clone()));
                    }
                    raw_files.insert(rel.to_owned(), bytes.clone());
                }
            }
            verify_embedded_raw_sha256(&sid, &spec_meta.raw_sha256, &raw_files)?;
            spectra.insert(
                sid,
                SpectrumRecord {
                    meta: spec_meta,
                    recipe,
                    multiplets,
                    manual_peaks,
                    raw_files,
                },
            );
        }

        compounds.insert(
            cid,
            Compound {
                meta,
                structure,
                assignments,
                spectra,
            },
        );
    }

    let mut raw_2d_blobs = BTreeMap::new();
    for (path, bytes) in files {
        if let Some(key) = path.strip_prefix(RAW_2D_BLOBS_PREFIX) {
            validate_raw_2d_blob_key(key)?;
            if bytes.len() > MAX_RAW_2D_BLOB_BYTES {
                return Err(PackageError::Validation(format!(
                    "raw 2D blob `{key}` exceeds the {MAX_RAW_2D_BLOB_BYTES}-byte limit"
                )));
            }
            raw_2d_blobs.insert(key.to_owned(), bytes.clone());
        }
    }

    Ok(Study {
        manifest,
        style,
        preview_svg,
        compounds,
        raw_2d_blobs,
    })
}

/// Atomically saves a [`Study`] as an isomorphic `.chem/` directory package.
///
/// Writes all deterministic JSON files and `preview.svg` into a sibling temporary directory,
/// `sync_all()`s every file, and atomically swaps into `dest_dir` with rollback on failure.
pub fn save_chem_dir(study: &Study, dest_dir: &Path) -> Result<(), PackageError> {
    reject_symlinks(dest_dir)?;
    let files = build_package_files(study)?;

    let parent = dest_dir
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    fs::create_dir_all(parent).map_err(|source| PackageError::Io {
        path: parent.to_path_buf(),
        source,
    })?;

    let base_name = dest_dir
        .file_name()
        .and_then(|n| n.to_str())
        .unwrap_or("study.chem");
    let token = Uuid::new_v4();
    let tmp_dir = parent.join(format!(".{base_name}.tmp-{token}"));
    let backup_dir = parent.join(format!(".{base_name}.bak-{token}"));

    let write_res: Result<(), PackageError> = (|| {
        #[allow(unused_mut)]
        let mut dir_builder = fs::DirBuilder::new();
        #[cfg(unix)]
        {
            use std::os::unix::fs::DirBuilderExt as _;
            dir_builder.mode(0o700);
        }
        dir_builder.create(&tmp_dir).map_err(|source| PackageError::Io {
            path: tmp_dir.clone(),
            source,
        })?;
        for (rel_path, contents) in &files {
            let full_path = tmp_dir.join(rel_path);
            if let Some(p) = full_path.parent() {
                #[allow(unused_mut)]
                let mut sub_builder = fs::DirBuilder::new();
                sub_builder.recursive(true);
                #[cfg(unix)]
                {
                    use std::os::unix::fs::DirBuilderExt as _;
                    sub_builder.mode(0o700);
                }
                sub_builder.create(p).map_err(|source| PackageError::Io {
                    path: p.to_path_buf(),
                    source,
                })?;
            }
            let mut opts = OpenOptions::new();
            opts.write(true).create_new(true);
            #[cfg(unix)]
            {
                use std::os::unix::fs::OpenOptionsExt as _;
                opts.mode(0o600);
            }
            let mut file = opts.open(&full_path).map_err(|source| PackageError::Io {
                path: full_path.clone(),
                source,
            })?;
            file.write_all(contents).map_err(|source| PackageError::Io {
                path: full_path.clone(),
                source,
            })?;
            file.sync_all().map_err(|source| PackageError::Io {
                path: full_path.clone(),
                source,
            })?;
        }
        Ok(())
    })();

    if let Err(err) = write_res {
        let _ = fs::remove_dir_all(&tmp_dir);
        return Err(err);
    }

    let existed = fs::symlink_metadata(dest_dir).is_ok();
    if existed {
        fs::rename(dest_dir, &backup_dir).map_err(|source| {
            let _ = fs::remove_dir_all(&tmp_dir);
            PackageError::Io {
                path: dest_dir.to_path_buf(),
                source,
            }
        })?;
    }

    if let Err(source) = fs::rename(&tmp_dir, dest_dir) {
        if existed {
            let _ = fs::rename(&backup_dir, dest_dir);
        }
        let _ = fs::remove_dir_all(&tmp_dir);
        return Err(PackageError::Io {
            path: dest_dir.to_path_buf(),
            source,
        });
    }

    if existed {
        let _ = fs::remove_dir_all(&backup_dir);
    }

    Ok(())
}

/// Loads a [`Study`] from a `.chem/` directory package.
pub fn load_chem_dir(src_dir: &Path) -> Result<Study, PackageError> {
    reject_symlinks(src_dir)?;
    let meta = fs::symlink_metadata(src_dir).map_err(|source| PackageError::Io {
        path: src_dir.to_path_buf(),
        source,
    })?;
    if !meta.is_dir() {
        return Err(PackageError::Validation(format!(
            "`{}` is not a directory",
            src_dir.display()
        )));
    }
    let mut files = BTreeMap::new();
    let mut total_bytes = 0u64;
    collect_dir_files(src_dir, src_dir, 0, &mut files, &mut total_bytes)?;
    reconstruct_study(&files)
}

fn open_package_file_nofollow(path: &Path) -> Result<File, PackageError> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt as _;
        let file = OpenOptions::new()
            .read(true)
            .custom_flags(libc::O_NOFOLLOW | libc::O_NONBLOCK)
            .open(path)
            .map_err(|source| PackageError::Io {
                path: path.to_path_buf(),
                source,
            })?;
        let md = file.metadata().map_err(|source| PackageError::Io {
            path: path.to_path_buf(),
            source,
        })?;
        if !md.is_file() {
            return Err(PackageError::Validation(format!(
                "package entry `{}` is not a regular file",
                path.display()
            )));
        }
        Ok(file)
    }
    #[cfg(not(unix))]
    {
        File::open(path).map_err(|source| PackageError::Io {
            path: path.to_path_buf(),
            source,
        })
    }
}

/// Strict XML-allowlist validator for untrusted `preview.svg` entries (aligned with
/// `osi-core::svg_firewall::sanitize_svg`). Rejects DTDs/ENTITYs, processing instructions,
/// active/script/SMIL/foreignObject elements, `on*` event handler attributes (on elements only,
/// never false-positiving on benign `<text>one = 2</text>`), `<style>` / `url(` / `@import`,
/// and any `href`/`xlink:href` other than an internal `#fragment`.
pub fn validate_preview_svg_safe(svg: &str) -> Result<(), PackageError> {
    if svg.is_empty() || svg.len() > MAX_PREVIEW_SVG_BYTES || svg.contains('\0') {
        return Err(PackageError::InvalidPreviewSvg);
    }
    let lower = svg.to_ascii_lowercase();
    if lower.contains("<!doctype") || lower.contains("<!entity") {
        return Err(PackageError::InvalidPreviewSvg);
    }
    let doc = roxmltree::Document::parse_with_options(
        svg,
        roxmltree::ParsingOptions {
            allow_dtd: false,
            nodes_limit: 50_000,
            ..Default::default()
        },
    )
    .map_err(|_| PackageError::InvalidPreviewSvg)?;

    let root = doc.root_element();
    if !root.tag_name().name().eq_ignore_ascii_case("svg") {
        return Err(PackageError::InvalidPreviewSvg);
    }

    const ALLOWED_ELEMENTS: &[&str] = &[
        "svg",
        "g",
        "defs",
        "clippath",
        "rect",
        "circle",
        "ellipse",
        "line",
        "polyline",
        "polygon",
        "path",
        "text",
        "tspan",
        "title",
        "desc",
        "lineargradient",
        "radialgradient",
        "stop",
    ];

    for node in doc.descendants() {
        match node.node_type() {
            roxmltree::NodeType::PI => {
                // Allow only standard `<?xml ...?>` declaration (which roxmltree does not emit as PI);
                // reject all XML processing instructions (`<?xml-stylesheet ...?>`, etc.).
                return Err(PackageError::InvalidPreviewSvg);
            }
            roxmltree::NodeType::Element => {
                let tag = node.tag_name().name().to_ascii_lowercase();
                if !ALLOWED_ELEMENTS.contains(&tag.as_str()) {
                    return Err(PackageError::InvalidPreviewSvg);
                }
                for attr in node.attributes() {
                    let name = attr.name().to_ascii_lowercase();
                    let val = attr.value().trim();
                    let val_lower = val.to_ascii_lowercase();

                    // Reject all DOM event handlers (`onload`, `onclick`, `onbegin`, etc.).
                    if name.starts_with("on") && name.len() >= 3 {
                        return Err(PackageError::InvalidPreviewSvg);
                    }
                    // Reject script/HTML data schemes anywhere in attribute values.
                    if val_lower.contains("javascript:")
                        || val_lower.contains("vbscript:")
                        || val_lower.contains("data:text/html")
                        || val_lower.contains("data:image/svg+xml")
                    {
                        return Err(PackageError::InvalidPreviewSvg);
                    }
                    // Reject inline CSS external fetches / imports.
                    if name == "style"
                        && (val_lower.contains("url(")
                            || val_lower.contains("@import")
                            || val_lower.contains("expression("))
                    {
                        return Err(PackageError::InvalidPreviewSvg);
                    }
                    // Reject external/protocol-relative/file URIs in `href` / `xlink:href`.
                    if name == "href" || name.ends_with(":href") {
                        let valid_fragment = val.starts_with('#')
                            && val.len() > 1
                            && val[1..]
                                .bytes()
                                .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'_' | b'-' | b'.'));
                        if !valid_fragment {
                            return Err(PackageError::InvalidPreviewSvg);
                        }
                    }
                    // Allow `url(#local-id)` only for paint/clip-path references.
                    if val_lower.contains("url(") {
                        let is_local_paint = matches!(name.as_str(), "fill" | "stroke" | "clip-path")
                            && val.starts_with("url(#")
                            && val.ends_with(')')
                            && val[5..val.len() - 1]
                                .bytes()
                                .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'_' | b'-' | b'.'));
                        if !is_local_paint {
                            return Err(PackageError::InvalidPreviewSvg);
                        }
                    }
                }
            }
            _ => {}
        }
    }
    Ok(())
}

const MAX_DIR_DEPTH: usize = 32;

fn collect_dir_files(
    root: &Path,
    dir: &Path,
    depth: usize,
    out: &mut BTreeMap<String, Vec<u8>>,
    total_bytes: &mut u64,
) -> Result<(), PackageError> {
    if depth > MAX_DIR_DEPTH {
        return Err(PackageError::Validation(format!(
            "package directory recursion exceeds maximum depth of {MAX_DIR_DEPTH}"
        )));
    }
    let entries = fs::read_dir(dir).map_err(|source| PackageError::Io {
        path: dir.to_path_buf(),
        source,
    })?;
    for entry in entries {
        let entry = entry.map_err(|source| PackageError::Io {
            path: dir.to_path_buf(),
            source,
        })?;
        let path = entry.path();
        let file_type = entry.file_type().map_err(|source| PackageError::Io {
            path: path.clone(),
            source,
        })?;
        if file_type.is_symlink() {
            return Err(PackageError::UnsafeArchiveEntry(format!(
                "refusing symlink entry inside package directory: `{}`",
                path.display()
            )));
        }
        if file_type.is_dir() {
            // Skip gitignored `exports/` if present inside a user package.
            if path.strip_prefix(root).ok().and_then(|p| p.to_str()) == Some("exports") {
                continue;
            }
            collect_dir_files(root, &path, depth + 1, out, total_bytes)?;
        } else if file_type.is_file() {
            if out.len() >= MAX_PACKAGE_ENTRIES {
                return Err(PackageError::Validation(format!(
                    "package directory exceeds the {MAX_PACKAGE_ENTRIES}-entry limit"
                )));
            }
            let rel = path
                .strip_prefix(root)
                .map_err(|_| PackageError::UnsafeArchiveEntry(path.display().to_string()))?;
            let rel_str = rel
                .components()
                .map(|c| c.as_os_str().to_string_lossy().into_owned())
                .collect::<Vec<_>>()
                .join("/");
            if !is_safe_archive_path(&rel_str) {
                return Err(PackageError::UnsafeArchiveEntry(rel_str));
            }
            let entry_cap = if rel_str.starts_with(RAW_2D_BLOBS_PREFIX) {
                MAX_RAW_2D_BLOB_BYTES as u64
            } else {
                MAX_CHEMZ_ENTRY_BYTES
            };
            let mut file = open_package_file_nofollow(&path)?;
            let mut bytes = Vec::new();
            (&mut file)
                .take(entry_cap + 1)
                .read_to_end(&mut bytes)
                .map_err(|source| PackageError::Io {
                    path: path.clone(),
                    source,
                })?;
            if bytes.len() as u64 > entry_cap {
                return Err(PackageError::Validation(format!(
                    "package file `{rel_str}` exceeds the {entry_cap}-byte limit"
                )));
            }
            *total_bytes = total_bytes.saturating_add(bytes.len() as u64);
            if *total_bytes > MAX_CHEMZ_TOTAL_BYTES {
                return Err(PackageError::Validation(format!(
                    "package directory exceeds the {MAX_CHEMZ_TOTAL_BYTES}-byte total limit"
                )));
            }
            out.insert(rel_str, bytes);
        }
    }
    Ok(())
}

/// Atomically saves a [`Study`] as a deterministic `.chemz` ZIP archive.
///
/// Entries are sorted lexicographically with fixed ZIP timestamp (`1980-01-01 00:00:00`) and
/// `0o644` permissions so identical studies produce bit-for-bit identical `.chemz` archives.
pub fn save_chemz(study: &Study, dest_zip: &Path) -> Result<(), PackageError> {
    reject_symlinks(dest_zip)?;
    let files = build_package_files(study)?;

    let parent = dest_zip
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    fs::create_dir_all(parent).map_err(|source| PackageError::Io {
        path: parent.to_path_buf(),
        source,
    })?;

    let base_name = dest_zip
        .file_name()
        .and_then(|n| n.to_str())
        .unwrap_or("study.chemz");
    let tmp_path = parent.join(format!(".{base_name}.tmp-{}", Uuid::new_v4()));

    let write_res: Result<(), PackageError> = (|| {
        let mut opts = OpenOptions::new();
        opts.write(true).create_new(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt as _;
            opts.mode(0o600);
        }
        let file = opts.open(&tmp_path).map_err(|source| PackageError::Io {
            path: tmp_path.clone(),
            source,
        })?;
        let mut writer = ZipWriter::new(file);
        let options = SimpleFileOptions::default()
            .compression_method(CompressionMethod::Deflated)
            .last_modified_time(DateTime::default())
            .unix_permissions(0o644);

        for (rel_path, contents) in &files {
            writer
                .start_file(rel_path, options)
                .map_err(|source| PackageError::Zip {
                    path: tmp_path.clone(),
                    source,
                })?;
            writer
                .write_all(contents)
                .map_err(|source| PackageError::Io {
                    path: tmp_path.clone(),
                    source,
                })?;
        }

        let file = writer.finish().map_err(|source| PackageError::Zip {
            path: tmp_path.clone(),
            source,
        })?;
        file.sync_all().map_err(|source| PackageError::Io {
            path: tmp_path.clone(),
            source,
        })?;
        Ok(())
    })();

    if let Err(err) = write_res {
        let _ = fs::remove_file(&tmp_path);
        return Err(err);
    }

    fs::rename(&tmp_path, dest_zip).map_err(|source| {
        let _ = fs::remove_file(&tmp_path);
        PackageError::Io {
            path: dest_zip.to_path_buf(),
            source,
        }
    })?;

    Ok(())
}

/// Loads a [`Study`] directly from a `.chemz` ZIP archive without writing temp files to disk.
pub fn load_chemz(src_zip: &Path) -> Result<Study, PackageError> {
    reject_symlinks(src_zip)?;
    let file = open_package_file_nofollow(src_zip)?;
    let mut archive = ZipArchive::new(file).map_err(|source| PackageError::Zip {
        path: src_zip.to_path_buf(),
        source,
    })?;

    // Enforce local-header vs central-directory consistency (defense-in-depth).
    archive
        .validate_header_consistency()
        .map_err(|source| PackageError::Zip {
            path: src_zip.to_path_buf(),
            source,
        })?;

    // Enforce archive entry cap before iterating to prevent central-directory DoS.
    if archive.len() > MAX_PACKAGE_ENTRIES {
        return Err(PackageError::Validation(format!(
            "archive exceeds the {MAX_PACKAGE_ENTRIES}-entry limit"
        )));
    }

    let mut files = BTreeMap::new();
    let mut seen_names_ci = BTreeSet::new();
    let mut total_bytes: u64 = 0;
    for idx in 0..archive.len() {
        let mut entry = archive.by_index(idx).map_err(|source| PackageError::Zip {
            path: src_zip.to_path_buf(),
            source,
        })?;
        // Reject symlinks and special device/FIFO entries encoded in Unix external attributes.
        if entry.is_symlink() {
            return Err(PackageError::UnsafeArchiveEntry(
                "refusing symlink ZIP entry".to_owned(),
            ));
        }
        if let Some(mode) = entry.unix_mode() {
            let file_type_bits = mode & 0o170000;
            if file_type_bits == 0o120000
                || (file_type_bits != 0
                    && file_type_bits != 0o100000
                    && file_type_bits != 0o040000)
            {
                return Err(PackageError::UnsafeArchiveEntry(format!(
                    "refusing symlink or special ZIP entry (mode {:06o})",
                    mode
                )));
            }
        }
        if entry.is_dir() {
            continue;
        }
        let name = entry
            .name()
            .map_err(|source| PackageError::Zip {
                path: src_zip.to_path_buf(),
                source,
            })?
            .into_owned();
        if !is_safe_archive_path(&name) {
            return Err(PackageError::UnsafeArchiveEntry(name));
        }
        if !seen_names_ci.insert(name.to_ascii_lowercase()) {
            return Err(PackageError::Validation(format!(
                "duplicate or case-colliding archive entry `{name}`"
            )));
        }
        if name.starts_with("exports/") {
            continue;
        }
        // Decompression-bomb guard: never trust the declared size, cap the bytes actually
        // inflated per entry and across the whole archive.
        let entry_cap = if name.starts_with(RAW_2D_BLOBS_PREFIX) {
            MAX_RAW_2D_BLOB_BYTES as u64
        } else {
            MAX_CHEMZ_ENTRY_BYTES
        };
        let mut buf = Vec::new();
        (&mut entry)
            .take(entry_cap + 1)
            .read_to_end(&mut buf)
            .map_err(|source| PackageError::Io {
                path: src_zip.to_path_buf(),
                source,
            })?;
        if buf.len() as u64 > entry_cap {
            return Err(PackageError::Validation(format!(
                "archive entry `{name}` inflates beyond the {entry_cap}-byte limit"
            )));
        }
        total_bytes += buf.len() as u64;
        if total_bytes > MAX_CHEMZ_TOTAL_BYTES {
            return Err(PackageError::Validation(format!(
                "archive inflates beyond the {MAX_CHEMZ_TOTAL_BYTES}-byte total limit"
            )));
        }
        files.insert(name, buf);
    }

    reconstruct_study(&files)
}

/// Rejects saving through parent-directory traversals (`..`) or any leaf/ancestor symlink,
/// allowing only non-leaf root-owned top-level OS system symlinks such as `/tmp -> /private/tmp`
/// and `/var -> /private/var` on macOS.
fn reject_symlinks(target: &Path) -> Result<(), PackageError> {
    if target
        .components()
        .any(|c| matches!(c, Component::ParentDir))
    {
        return Err(PackageError::UnsafeArchiveEntry(format!(
            "refusing to write through parent-directory traversal `{}`",
            target.display()
        )));
    }

    let is_rooted = target.is_absolute()
        || (!cfg!(windows) && target.to_str().is_some_and(|s| s.starts_with('/')));
    let absolute = if is_rooted {
        target.to_path_buf()
    } else if cfg!(target_arch = "wasm32") {
        PathBuf::from("/").join(target)
    } else {
        std::env::current_dir()
            .map_err(|source| PackageError::Io {
                path: target.to_path_buf(),
                source,
            })?
            .join(target)
    };

    let comps: Vec<_> = absolute.components().collect();
    if comps.iter().any(|c| matches!(c, Component::ParentDir)) {
        return Err(PackageError::UnsafeArchiveEntry(format!(
            "refusing to write through parent-directory traversal `{}`",
            target.display()
        )));
    }

    let mut cur = PathBuf::new();
    for (idx, comp) in comps.iter().enumerate() {
        cur.push(comp);
        if matches!(comp, Component::Prefix(_) | Component::RootDir) {
            continue;
        }
        match fs::symlink_metadata(&cur) {
            Ok(meta) if meta.file_type().is_symlink() => {
                let is_ancestor = idx + 1 < comps.len();
                if !(is_ancestor && is_allowed_system_symlink(&cur, &meta)) {
                    return Err(PackageError::UnsafeArchiveEntry(format!(
                        "refusing to write through symlink `{}`",
                        cur.display()
                    )));
                }
            }
            Ok(_) => {}
            Err(err) if err.kind() == std::io::ErrorKind::NotFound => break,
            Err(source) => {
                return Err(PackageError::Io { path: cur, source });
            }
        }
    }
    Ok(())
}

#[cfg(unix)]
fn is_allowed_system_symlink(path: &Path, meta: &fs::Metadata) -> bool {
    use std::os::unix::fs::MetadataExt as _;
    meta.uid() == 0 && path.parent() == Some(Path::new("/"))
}

#[cfg(not(unix))]
fn is_allowed_system_symlink(_path: &Path, _meta: &fs::Metadata) -> bool {
    false
}

fn is_safe_archive_path(name: &str) -> bool {
    if name.is_empty()
        || name.starts_with('/')
        || name.contains('\\')
        || name.contains(':')
        || name.chars().any(|c| c == '\0' || c.is_control())
    {
        return false;
    }
    name.split('/')
        .all(|seg| !seg.is_empty() && seg != "." && seg != "..")
}

/// Losslessly converts a `.chem/` directory package into a `.chemz` ZIP archive.
pub fn convert_chem_dir_to_chemz(src_dir: &Path, dest_zip: &Path) -> Result<(), PackageError> {
    let study = load_chem_dir(src_dir)?;
    save_chemz(&study, dest_zip)
}

/// Losslessly converts a `.chemz` ZIP archive into a `.chem/` directory package.
pub fn convert_chemz_to_chem_dir(src_zip: &Path, dest_dir: &Path) -> Result<(), PackageError> {
    let study = load_chemz(src_zip)?;
    save_chem_dir(&study, dest_dir)
}

#[cfg(test)]
mod reject_symlinks_tests {
    use super::*;

    #[test]
    fn reject_symlinks_blocks_parent_dir_even_when_intermediate_missing() {
        let p = Path::new("/tmp/nonexistent_dir_12345/../escape_link/out.chemz");
        assert!(matches!(
            reject_symlinks(p),
            Err(PackageError::UnsafeArchiveEntry(_))
        ));
        assert!(matches!(
            reject_symlinks(Path::new("../out.chemz")),
            Err(PackageError::UnsafeArchiveEntry(_))
        ));
    }

    #[test]
    fn reject_symlinks_accepts_nonexistent_leaf_under_existing_temp_dir() {
        let p = std::env::temp_dir().join("bondsmith_nonexistent_probe_test.chemz");
        reject_symlinks(&p).expect("normal path under temp_dir must pass reject_symlinks");
    }

    #[test]
    fn validate_dsp_recipe_floats_rejects_non_finite_manual_baseline_knots() {
        let mut recipe = DspRecipe {
            manual_baseline_knots_ppm: vec![10.0, f64::NAN, 0.0],
            ..DspRecipe::default()
        };
        assert!(validate_dsp_recipe_floats("c1", "s1", &recipe).is_err());

        recipe.manual_baseline_knots_ppm = vec![10.0, f64::INFINITY];
        assert!(validate_dsp_recipe_floats("c1", "s1", &recipe).is_err());

        recipe.manual_baseline_knots_ppm = vec![10.0, 5.0, 0.0];
        recipe.vendor_shift_delta_ppm = Some(f64::NAN);
        assert!(validate_dsp_recipe_floats("c1", "s1", &recipe).is_err());

        recipe.vendor_shift_delta_ppm = Some(0.25);
        assert!(validate_dsp_recipe_floats("c1", "s1", &recipe).is_ok());
    }
}

//! Metadata-only local "PhD Vault" recursive indexer and `< 15 ms` query engine.
//!
//! # Read-Only & `ADV-2` Binary Guardrails
//! - Never moves, modifies, or creates files inside the indexed user lab folder.
//! - Indexes chemical structure files (`.cdx`, `.cdxml`, `.mol`, `.sdf`, `.chemz`, `.chem/`) in
//!   pure Rust with zero external chemistry runtime, extracting titles, formulas, heavy/heteroatom
//!   counts, and compact 128-bit monotone topological substructure bitset fingerprints.
//! - Indexes Bruker 1D & 2D NMR trees by opening **ONLY tiny text headers** (`acqus`, `acqu2s`,
//!   `procs`, `title`, `orig`). Raw binary files (`fid`, `ser`, `1r`, `1i`, `2rr`, `2ri`, `2ir`,
//!   `2ii`) are **strictly never opened, read, stat'd, or hashed**.

use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::fs::{self, File};
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use chem_model::cdx::{MAX_CDX_BYTES, import_cdx};
use chem_model::import::import_sdf_with_properties;
use chem_model::stoich::calculate_scene_formula;
use chem_model::{
    BondOrder, SceneGraph, import_cdxml, import_mol, load_chem_dir, load_chemz,
};
use flate2::Compression;
use flate2::read::GzDecoder;
use flate2::write::GzEncoder;
use serde::{Deserialize, Serialize};
use spectra_io::ParamSet;
use spectra_io::bruker2d::classify_experiment_2d;
use thiserror::Error;

/// Current on-disk schema version of `vault_index.json.gz`.
pub const VAULT_INDEX_SCHEMA_VERSION: u32 = 1;

/// Maximum byte size read for any single Bruker text header (`acqus`, `acqu2s`, `procs`, `title`, `orig`).
pub const MAX_VAULT_TEXT_HEADER_BYTES: u64 = 512 * 1024;

/// Maximum byte size read for `.cdxml`, `.mol`, or `.sdf` files during indexing.
pub const MAX_VAULT_CHEM_TEXT_BYTES: u64 = 32 * 1024 * 1024;

/// Maximum inflated JSON size accepted when loading `vault_index.json.gz` (`128 MiB`).
pub const MAX_VAULT_INDEX_JSON_BYTES: u64 = 128 * 1024 * 1024;

/// Maximum directory recursion depth during read-only vault crawling.
pub const MAX_VAULT_CRAWL_DEPTH: usize = 64;

/// Exact allowlist of Bruker text header filenames that the vault indexer may ever open.
const ALLOWED_BRUKER_TEXT_HEADERS: &[&str] = &["acqus", "acqu2s", "procs", "title", "orig"];

/// Errors returned by vault indexing, persistence, or querying.
#[derive(Debug, Error)]
pub enum VaultError {
    #[error("I/O error at `{path}`: {source}")]
    Io {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },
    #[error("JSON serialization error: {0}")]
    Json(#[from] serde_json::Error),
    #[error("invalid vault root directory `{0}`")]
    InvalidRoot(PathBuf),
    #[error("unsupported vault index schema version {0} (expected {VAULT_INDEX_SCHEMA_VERSION})")]
    UnsupportedSchemaVersion(u32),
    #[error("invalid SMILES substructure query `{query}`: {reason}")]
    InvalidSmiles { query: String, reason: String },
}

/// Compact 128-bit monotone topological atom-pair / bond-pair substructure fingerprint.
///
/// Every set bit represents an existential subgraph feature (element presence, element count
/// floor, canonical bond pair, simple length-2/3 heavy-atom path, or small ring cycle), so
/// `candidate.contains_substructure(&query)` has zero false negatives for connected substructures.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct Fingerprint128(pub [u64; 2]);

impl Fingerprint128 {
    /// Sets bit `bit % 128`.
    #[inline]
    pub fn set_bit(&mut self, bit: usize) {
        let idx = bit & 127;
        self.0[idx >> 6] |= 1_u64 << (idx & 63);
    }

    /// Returns `true` iff every bit set in `query` is also set in `self`.
    #[inline]
    #[must_use]
    pub const fn contains_substructure(self, query: Self) -> bool {
        (self.0[0] & query.0[0]) == query.0[0] && (self.0[1] & query.0[1]) == query.0[1]
    }

    /// Number of set bits (popcount).
    #[inline]
    #[must_use]
    pub const fn popcount(self) -> u32 {
        self.0[0].count_ones() + self.0[1].count_ones()
    }

    /// Tanimoto similarity in `[0.0, 1.0]`.
    #[must_use]
    pub fn tanimoto(self, other: Self) -> f64 {
        let inter = (self.0[0] & other.0[0]).count_ones() + (self.0[1] & other.0[1]).count_ones();
        let union = (self.0[0] | other.0[0]).count_ones() + (self.0[1] | other.0[1]).count_ones();
        if union == 0 {
            1.0
        } else {
            f64::from(inter) / f64::from(union)
        }
    }

    /// Lowercase 32-hex-character representation (`hi16 || lo16`).
    #[must_use]
    pub fn to_hex(self) -> String {
        format!("{:016x}{:016x}", self.0[1], self.0[0])
    }
}

/// Kind of indexed PhD lab artifact.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum VaultEntryKind {
    Structure,
    Nmr1D,
    Nmr2D,
}

/// One indexed record in a [`VaultIndex`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct VaultEntry {
    pub id: String,
    pub kind: VaultEntryKind,
    /// Path relative to the indexed vault root (POSIX `/` separators).
    pub rel_path: String,
    /// Source file format (`"cdx"`, `"cdxml"`, `"mol"`, `"sdf"`, `"chemz"`, `"chem"`, `"bruker_1d"`, `"bruker_2d"`).
    pub format: String,
    /// Extracted compound or experiment title.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub title: Option<String>,
    /// Extracted lab notebook / batch identifiers (e.g. `["JL-3-042"]`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub notebook_ids: Vec<String>,
    /// Normalized Hill-system molecular formula (e.g. `"C8H7F3O"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub formula: Option<String>,
    /// Heavy-atom count (non-H/D/T atoms).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub heavy_atom_count: Option<u32>,
    /// Heteroatom count (non-C/H/D/T atoms).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub heteroatom_count: Option<u32>,
    /// Elemental composition for fast exact element-floor screening alongside `fingerprint`.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub element_counts: BTreeMap<String, u32>,
    /// Compact 128-bit topological atom-pair / bond-pair substructure fingerprint.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fingerprint: Option<Fingerprint128>,
    /// Primary observed NMR nucleus (`"1H"`, `"13C"`, `"19F"`, `"31P"`, ...).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nucleus: Option<String>,
    /// Indirect (`F1`) nucleus for 2D NMR experiments.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub f1_nucleus: Option<String>,
    /// Additional associated nuclei (e.g. spectra bundled inside a `.chemz` study).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub associated_nuclei: Vec<String>,
    /// Deuterated solvent (`"CDCl3"`, `"DMSO"`, `"CD3OD"`, ...).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solvent: Option<String>,
    /// Additional associated solvents (for `.chemz` studies).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub associated_solvents: Vec<String>,
    /// Pulse program (`"zg30"`, `"hsqcedetgpsisp2.3"`, ...).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pulse_program: Option<String>,
    /// 2D experiment family (`"HSQC"`, `"MultiplicityEditedHSQC"`, `"HMBC"`, `"COSY"`, ...).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub experiment_2d: Option<String>,
    /// Spectrometer frequency in MHz (`SFO1` / `BF1`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub spectrometer_mhz: Option<f64>,
    /// Optional SMILES string if present in source metadata.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub smiles: Option<String>,
    /// Additional searchable metadata snippet (SDF properties, `orig`, notes, labels).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub notes: Option<String>,
}

/// Telemetry collected during a metadata-only vault crawl.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct VaultIndexStats {
    pub directories_visited: usize,
    pub structures_indexed: usize,
    pub nmr_1d_indexed: usize,
    pub nmr_2d_indexed: usize,
    pub text_headers_read: usize,
    /// Strictly `0`: raw `fid`, `ser`, `1r`, and `2rr` files are never opened or hashed.
    pub binary_nmr_files_opened: usize,
    pub skipped_files: usize,
    pub index_duration_ms: u64,
}

/// Persisted metadata-only local PhD Vault index (`vault_index.json.gz`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct VaultIndex {
    pub schema_version: u32,
    pub root_dir: String,
    pub stats: VaultIndexStats,
    pub entries: Vec<VaultEntry>,
}

/// Multi-facet query over a [`VaultIndex`]. All supplied filters combine via logical AND.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct VaultQuery {
    /// Free-text / notebook ID search across title, notebook IDs, path, notes, formula, pulse program.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub text: Option<String>,
    /// Explicit notebook ID filter (e.g. `"JL-3-042"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub notebook_id: Option<String>,
    /// Molecular formula filter (e.g. `"C8H7F3O"`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub formula: Option<String>,
    /// NMR nucleus filter (`"1H"`, `"13C"`, `"19F"`, `"31P"`, ...).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nucleus: Option<String>,
    /// Solvent filter (`"CDCl3"`, `"DMSO"`, `"DMSO-d6"`, `"CD3OD"`, ...).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solvent: Option<String>,
    /// 2D experiment family filter (`"HSQC"`, `"HMBC"`, `"COSY"`, `"NOESY"`, ...).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub experiment_2d: Option<String>,
    /// SMILES substructure query screened via 128-bit topological bitset + element floor.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub smiles: Option<String>,
    /// Optional precomputed 128-bit substructure fingerprint filter.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub substructure_fp: Option<Fingerprint128>,
    /// Optional entry kind filter (`Structure`, `Nmr1D`, `Nmr2D`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub kind: Option<VaultEntryKind>,
    /// Optional maximum number of matches returned.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub limit: Option<usize>,
}

/// Result of running [`VaultIndex::search`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct VaultSearchResult {
    pub query: VaultQuery,
    pub total_entries_scanned: usize,
    pub total_matches: usize,
    pub elapsed_us: u64,
    pub hits: Vec<VaultEntry>,
}

impl VaultIndex {
    /// Recursively indexes `root_dir` in strict read-only, metadata-only mode.
    ///
    /// Never modifies, moves, or creates files inside `root_dir`, and strictly never opens raw
    /// Bruker binary files (`fid`, `ser`, `1r`, `1i`, `2rr`, `2ri`, `2ir`, `2ii`).
    pub fn build(root_dir: impl AsRef<Path>) -> Result<Self, VaultError> {
        let start = Instant::now();
        let root = root_dir.as_ref();
        if !root.is_dir() {
            return Err(VaultError::InvalidRoot(root.to_path_buf()));
        }
        let canonical_root = fs::canonicalize(root).unwrap_or_else(|_| root.to_path_buf());
        let mut state = CrawlState {
            root: canonical_root.clone(),
            visited_dirs: HashSet::new(),
            entries: Vec::new(),
            stats: VaultIndexStats::default(),
            next_id: 1,
        };
        state.crawl_dir(&canonical_root, 0)?;
        state.entries.sort_by(|a, b| {
            a.rel_path
                .cmp(&b.rel_path)
                .then_with(|| a.id.cmp(&b.id))
        });
        state.stats.index_duration_ms = start.elapsed().as_millis() as u64;
        Ok(Self {
            schema_version: VAULT_INDEX_SCHEMA_VERSION,
            root_dir: canonical_root.display().to_string(),
            stats: state.stats,
            entries: state.entries,
        })
    }

    /// Saves this index atomically as gzip-compressed JSON (`vault_index.json.gz`).
    pub fn save_gzip(&self, path: impl AsRef<Path>) -> Result<(), VaultError> {
        let dest = path.as_ref();
        if let Some(parent) = dest.parent()
            && !parent.as_os_str().is_empty()
        {
            fs::create_dir_all(parent).map_err(|source| VaultError::Io {
                path: parent.to_path_buf(),
                source,
            })?;
        }
        let tmp_name = format!(
            ".{}.tmp-{}",
            dest.file_name()
                .and_then(|n| n.to_str())
                .unwrap_or("vault_index"),
            std::process::id()
        );
        let tmp_path = dest.with_file_name(tmp_name);
        {
            let file = File::create(&tmp_path).map_err(|source| VaultError::Io {
                path: tmp_path.clone(),
                source,
            })?;
            let writer = BufWriter::new(file);
            let mut gz = GzEncoder::new(writer, Compression::fast());
            serde_json::to_writer(&mut gz, self)?;
            let mut inner = gz.finish().map_err(|source| VaultError::Io {
                path: tmp_path.clone(),
                source,
            })?;
            inner.flush().map_err(|source| VaultError::Io {
                path: tmp_path.clone(),
                source,
            })?;
        }
        fs::rename(&tmp_path, dest).map_err(|source| {
            let _ = fs::remove_file(&tmp_path);
            VaultError::Io {
                path: dest.to_path_buf(),
                source,
            }
        })?;
        Ok(())
    }

    /// Loads a gzip-compressed JSON vault index (`vault_index.json.gz`) from disk.
    pub fn load_gzip(path: impl AsRef<Path>) -> Result<Self, VaultError> {
        let path = path.as_ref();
        let file = File::open(path).map_err(|source| VaultError::Io {
            path: path.to_path_buf(),
            source,
        })?;
        let gz = GzDecoder::new(BufReader::new(file));
        let limited = gz.take(MAX_VAULT_INDEX_JSON_BYTES);
        let index: Self = serde_json::from_reader(limited)?;
        if index.schema_version != VAULT_INDEX_SCHEMA_VERSION {
            return Err(VaultError::UnsupportedSchemaVersion(index.schema_version));
        }
        Ok(index)
    }

    /// Executes a multi-facet query over this index in memory.
    pub fn search(&self, query: &VaultQuery) -> Result<VaultSearchResult, VaultError> {
        let start = Instant::now();

        let text_tokens: Vec<String> = query
            .text
            .as_deref()
            .map(|t| {
                t.split_whitespace()
                    .filter(|tok| !tok.is_empty())
                    .map(|tok| tok.to_ascii_lowercase())
                    .collect()
            })
            .unwrap_or_default();
        let notebook_lower = query
            .notebook_id
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_ascii_lowercase);
        let norm_formula = query
            .formula
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(normalize_formula_query);
        let norm_nucleus = query
            .nucleus
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(normalize_nucleus);
        let norm_solvent = query
            .solvent
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(normalize_solvent);
        let norm_exp2d = query
            .experiment_2d
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_ascii_uppercase);

        let (smiles_fp, smiles_elements) = match query
            .smiles
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
        {
            Some(smi) => {
                let (fp, counts) = fingerprint_smiles_with_elements(smi)?;
                (Some(fp), Some(counts))
            }
            None => (None, None),
        };

        let mut combined_fp = query.substructure_fp;
        if let Some(sfp) = smiles_fp {
            combined_fp = Some(match combined_fp {
                Some(existing) => Fingerprint128([existing.0[0] | sfp.0[0], existing.0[1] | sfp.0[1]]),
                None => sfp,
            });
        }

        let mut hits = Vec::new();
        let mut total_matches = 0usize;
        let limit = query.limit.unwrap_or(usize::MAX);

        for entry in &self.entries {
            if let Some(req_kind) = query.kind
                && entry.kind != req_kind
            {
                continue;
            }
            if let Some(ref nb) = notebook_lower
                && !entry_matches_notebook(entry, nb)
            {
                continue;
            }
            if let Some(ref req_formula) = norm_formula
                && !entry_matches_formula(entry, req_formula)
            {
                continue;
            }
            if let Some(ref req_nuc) = norm_nucleus
                && !entry_matches_nucleus(entry, req_nuc)
            {
                continue;
            }
            if let Some(ref req_solv) = norm_solvent
                && !entry_matches_solvent(entry, req_solv)
            {
                continue;
            }
            if let Some(ref req_2d) = norm_exp2d
                && !entry_matches_exp2d(entry, req_2d)
            {
                continue;
            }
            if let Some(req_fp) = combined_fp {
                let Some(entry_fp) = entry.fingerprint else {
                    continue;
                };
                if !entry_fp.contains_substructure(req_fp) {
                    continue;
                }
            }
            if let Some(ref req_counts) = smiles_elements
                && !element_counts_cover(&entry.element_counts, req_counts)
            {
                continue;
            }
            if !text_tokens.is_empty()
                && !text_tokens
                    .iter()
                    .all(|tok| entry_matches_text_token(entry, tok))
            {
                continue;
            }

            total_matches += 1;
            if hits.len() < limit {
                hits.push(entry.clone());
            }
        }

        Ok(VaultSearchResult {
            query: query.clone(),
            total_entries_scanned: self.entries.len(),
            total_matches,
            elapsed_us: start.elapsed().as_micros() as u64,
            hits,
        })
    }
}

// =================================================================================================
// Read-Only Recursive Crawler (`ADV-2` Metadata-Only Bruker Guardrail)
// =================================================================================================

struct CrawlState {
    root: PathBuf,
    visited_dirs: HashSet<PathBuf>,
    entries: Vec<VaultEntry>,
    stats: VaultIndexStats,
    next_id: u64,
}

impl CrawlState {
    fn alloc_id(&mut self, prefix: &str) -> String {
        let id = format!("{prefix}_{:06}", self.next_id);
        self.next_id += 1;
        id
    }

    fn rel_path_str(&self, path: &Path) -> String {
        let rel = path.strip_prefix(&self.root).unwrap_or(path);
        rel.components()
            .map(|c| c.as_os_str().to_string_lossy())
            .collect::<Vec<_>>()
            .join("/")
    }

    fn crawl_dir(&mut self, dir: &Path, depth: usize) -> Result<(), VaultError> {
        if depth > MAX_VAULT_CRAWL_DEPTH {
            return Ok(());
        }
        let canonical = fs::canonicalize(dir).unwrap_or_else(|_| dir.to_path_buf());
        if !self.visited_dirs.insert(canonical) {
            return Ok(());
        }
        self.stats.directories_visited += 1;

        // Check if this directory is a BondSmith `.chem/` study package.
        if dir
            .extension()
            .and_then(|e| e.to_str())
            .is_some_and(|e| e.eq_ignore_ascii_case("chem"))
            && dir.join("manifest.json").is_file()
        {
            self.index_chem_dir(dir);
            return Ok(());
        }

        let read_dir = match fs::read_dir(dir) {
            Ok(rd) => rd,
            Err(_) => {
                self.stats.skipped_files += 1;
                return Ok(());
            }
        };

        let mut child_dirs: Vec<(String, PathBuf)> = Vec::new();
        let mut child_files: Vec<(String, PathBuf)> = Vec::new();
        let mut acqus_path: Option<PathBuf> = None;
        let mut acqu2s_path: Option<PathBuf> = None;
        let mut orig_path: Option<PathBuf> = None;
        let mut root_title_path: Option<PathBuf> = None;
        let mut pdata_dir: Option<PathBuf> = None;

        for item in read_dir {
            let Ok(entry) = item else {
                self.stats.skipped_files += 1;
                continue;
            };
            let Ok(ft) = entry.file_type() else {
                self.stats.skipped_files += 1;
                continue;
            };
            // Never follow symlinks to avoid loops or escaping the lab folder.
            if ft.is_symlink() {
                self.stats.skipped_files += 1;
                continue;
            }
            let name = entry.file_name().to_string_lossy().into_owned();
            if name.starts_with('.') {
                continue;
            }
            let path = entry.path();
            if ft.is_dir() {
                if name.eq_ignore_ascii_case("pdata") {
                    pdata_dir = Some(path.clone());
                }
                child_dirs.push((name, path));
            } else if ft.is_file() {
                let lower = name.to_ascii_lowercase();
                match lower.as_str() {
                    "acqus" => acqus_path = Some(path),
                    "acqu2s" => acqu2s_path = Some(path),
                    "orig" => orig_path = Some(path),
                    "title" => root_title_path = Some(path),
                    // ADV-2: explicitly ignore raw NMR binaries without ever opening or stat'ing!
                    "fid" | "ser" | "1r" | "1i" | "2rr" | "2ri" | "2ir" | "2ii" => {}
                    _ => child_files.push((name, path)),
                }
            }
        }

        child_dirs.sort_by(|a, b| a.0.cmp(&b.0));
        child_files.sort_by(|a, b| a.0.cmp(&b.0));

        // If `acqus` is present, this directory is a Bruker 1D or 2D experiment folder.
        let is_bruker_dir = acqus_path.is_some();
        if let Some(acqus) = acqus_path {
            self.index_bruker_metadata_only(
                dir,
                &acqus,
                acqu2s_path.as_deref(),
                orig_path.as_deref(),
                root_title_path.as_deref(),
                pdata_dir.as_deref(),
            );
        }

        // Index chemical structure files in this directory.
        for (name, path) in child_files {
            if let Some(ext) = Path::new(&name).extension().and_then(|e| e.to_str()) {
                match ext.to_ascii_lowercase().as_str() {
                    "cdx" => self.index_cdx(&path),
                    "cdxml" => self.index_cdxml(&path),
                    "mol" => self.index_mol(&path),
                    "sdf" => self.index_sdf(&path),
                    "chemz" => self.index_chemz(&path),
                    _ => {}
                }
            }
        }

        // Recurse into subdirectories, skipping Bruker `pdata/` trees (whose allowed headers were
        // already inspected above, ensuring binary `1r`/`2rr` files are never approached).
        for (name, subdir) in child_dirs {
            if is_bruker_dir && name.eq_ignore_ascii_case("pdata") {
                continue;
            }
            self.crawl_dir(&subdir, depth + 1)?;
        }

        Ok(())
    }

    fn read_allowed_bruker_text(&mut self, path: &Path) -> Option<String> {
        let fname = path.file_name()?.to_string_lossy().to_ascii_lowercase();
        if !ALLOWED_BRUKER_TEXT_HEADERS.contains(&fname.as_str()) {
            return None;
        }
        let file = File::open(path).ok()?;
        let mut buf = Vec::new();
        file.take(MAX_VAULT_TEXT_HEADER_BYTES)
            .read_to_end(&mut buf)
            .ok()?;
        self.stats.text_headers_read += 1;
        Some(String::from_utf8_lossy(&buf).into_owned())
    }

    fn index_bruker_metadata_only(
        &mut self,
        exp_dir: &Path,
        acqus_path: &Path,
        acqu2s_path: Option<&Path>,
        orig_path: Option<&Path>,
        root_title_path: Option<&Path>,
        pdata_dir: Option<&Path>,
    ) {
        let Some(acqus_text) = self.read_allowed_bruker_text(acqus_path) else {
            self.stats.skipped_files += 1;
            return;
        };
        let acqus = ParamSet::parse(&acqus_text);

        let acqu2s = acqu2s_path
            .and_then(|p| self.read_allowed_bruker_text(p))
            .map(|t| ParamSet::parse(&t));
        let orig_text = orig_path.and_then(|p| self.read_allowed_bruker_text(p));
        let mut title_text = root_title_path.and_then(|p| self.read_allowed_bruker_text(p));
        let mut procs_params: Option<ParamSet> = None;

        // Inspect ONLY `procs` and `title` inside the preferred `pdata/<procno>/` folder.
        if let Some(pdata) = pdata_dir
            && let Some(proc_dir) = pick_first_numeric_subdir(pdata)
            && let Ok(rd) = fs::read_dir(&proc_dir)
        {
            for item in rd.flatten() {
                let Ok(ft) = item.file_type() else { continue };
                if !ft.is_file() || ft.is_symlink() {
                    continue;
                }
                let lower = item.file_name().to_string_lossy().to_ascii_lowercase();
                if lower == "procs" && procs_params.is_none() {
                    if let Some(txt) = self.read_allowed_bruker_text(&item.path()) {
                        procs_params = Some(ParamSet::parse(&txt));
                    }
                } else if lower == "title"
                    && let Some(txt) = self.read_allowed_bruker_text(&item.path())
                    && !txt.trim().is_empty()
                {
                    title_text = Some(txt);
                }
            }
        }

        let clean_param = |p: &ParamSet, key: &str| -> Option<String> {
            p.get_str(key)
                .map(|s| s.trim().trim_matches(['<', '>']).trim().to_owned())
                .filter(|s| !s.is_empty())
        };

        let nucleus = clean_param(&acqus, "NUC1").map(|s| normalize_nucleus(&s));
        let solvent = clean_param(&acqus, "SOLVENT");
        let pulprog = clean_param(&acqus, "PULPROG");
        let spectrometer_mhz = acqus
            .get_f64("SFO1")
            .or_else(|| acqus.get_f64("BF1"))
            .or_else(|| procs_params.as_ref().and_then(|p| p.get_f64("SF")))
            .filter(|v| v.is_finite() && *v > 0.0);

        let is_2d = acqu2s.is_some();
        let f1_nucleus = acqu2s
            .as_ref()
            .and_then(|p| clean_param(p, "NUC1"))
            .map(|s| normalize_nucleus(&s));
        let experiment_2d = if is_2d {
            let pp = pulprog.as_deref().unwrap_or("");
            let f2n = nucleus.as_deref().unwrap_or("");
            let f1n = f1_nucleus.as_deref().unwrap_or("");
            Some(format!("{:?}", classify_experiment_2d(pp, f2n, f1n)))
        } else {
            None
        };

        let rel_path = self.rel_path_str(exp_dir);
        let fallback_title = clean_param(&acqus, "TITLE")
            .filter(|t| !t.to_ascii_lowercase().starts_with("parameter file,"))
            .or_else(|| {
                exp_dir
                    .file_name()
                    .map(|n| n.to_string_lossy().into_owned())
            });
        let title = title_text
            .as_deref()
            .map(|t| t.lines().map(str::trim).filter(|l| !l.is_empty()).collect::<Vec<_>>().join(" | "))
            .filter(|s| !s.is_empty())
            .or(fallback_title);

        let mut notes_parts: Vec<String> = Vec::new();
        if let Some(ref orig) = orig_text {
            let trimmed = orig.trim();
            if !trimmed.is_empty() {
                notes_parts.push(trimmed.chars().take(256).collect());
            }
        }
        if let Some(ref pr) = procs_params
            && let Some(si) = pr.get_i64("SI")
        {
            notes_parts.push(format!("SI={si}"));
        }

        let mut notebook_sources = vec![rel_path.as_str()];
        if let Some(ref t) = title {
            notebook_sources.push(t.as_str());
        }
        if let Some(ref o) = orig_text {
            notebook_sources.push(o.as_str());
        }
        let notebook_ids = extract_notebook_ids(&notebook_sources);

        let (kind, format) = if is_2d {
            self.stats.nmr_2d_indexed += 1;
            (VaultEntryKind::Nmr2D, "bruker_2d".to_owned())
        } else {
            self.stats.nmr_1d_indexed += 1;
            (VaultEntryKind::Nmr1D, "bruker_1d".to_owned())
        };

        let id = self.alloc_id(if is_2d { "nmr2d" } else { "nmr1d" });
        self.entries.push(VaultEntry {
            id,
            kind,
            rel_path,
            format,
            title,
            notebook_ids,
            formula: None,
            heavy_atom_count: None,
            heteroatom_count: None,
            element_counts: BTreeMap::new(),
            fingerprint: None,
            nucleus,
            f1_nucleus,
            associated_nuclei: Vec::new(),
            solvent,
            associated_solvents: Vec::new(),
            pulse_program: pulprog,
            experiment_2d,
            spectrometer_mhz,
            smiles: None,
            notes: (!notes_parts.is_empty()).then(|| notes_parts.join(" ; ")),
        });
    }

    fn index_cdx(&mut self, path: &Path) {
        let Some(bytes) = read_bytes_bounded(path, MAX_CDX_BYTES as u64) else {
            self.stats.skipped_files += 1;
            return;
        };
        let Ok(scene) = import_cdx(&bytes) else {
            self.stats.skipped_files += 1;
            return;
        };
        self.push_scene_entry(path, "cdx", &scene, None, None, None, None);
    }

    fn index_cdxml(&mut self, path: &Path) {
        let Some(text) = read_utf8_bounded(path, MAX_VAULT_CHEM_TEXT_BYTES) else {
            self.stats.skipped_files += 1;
            return;
        };
        let Ok(scene) = import_cdxml(&text) else {
            self.stats.skipped_files += 1;
            return;
        };
        self.push_scene_entry(path, "cdxml", &scene, None, None, None, None);
    }

    fn index_mol(&mut self, path: &Path) {
        let Some(text) = read_utf8_bounded(path, MAX_VAULT_CHEM_TEXT_BYTES) else {
            self.stats.skipped_files += 1;
            return;
        };
        let header_title = text
            .lines()
            .next()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_owned);
        let Ok(scene) = import_mol(&text) else {
            self.stats.skipped_files += 1;
            return;
        };
        self.push_scene_entry(path, "mol", &scene, header_title, None, None, None);
    }

    fn index_sdf(&mut self, path: &Path) {
        let Some(text) = read_utf8_bounded(path, MAX_VAULT_CHEM_TEXT_BYTES) else {
            self.stats.skipped_files += 1;
            return;
        };
        let Ok(records) = import_sdf_with_properties(&text) else {
            self.stats.skipped_files += 1;
            return;
        };
        for (idx, rec) in records.into_iter().enumerate() {
            let title = if rec.name.trim().is_empty() {
                Some(format!(
                    "{}#{}",
                    path.file_stem().and_then(|s| s.to_str()).unwrap_or("sdf"),
                    idx + 1
                ))
            } else {
                Some(rec.name.trim().to_owned())
            };
            let smiles = rec
                .properties
                .get("SMILES")
                .or_else(|| rec.properties.get("smiles"))
                .cloned();
            let prop_notes: Vec<String> = rec
                .properties
                .iter()
                .map(|(k, v)| format!("{k}={v}"))
                .collect();
            let notes = (!prop_notes.is_empty()).then(|| prop_notes.join(" ; "));
            self.push_scene_entry(path, "sdf", &rec.scene, title, smiles, notes, None);
        }
    }

    fn index_chemz(&mut self, path: &Path) {
        let Ok(study) = load_chemz(path) else {
            self.stats.skipped_files += 1;
            return;
        };
        self.index_study(path, "chemz", &study);
    }

    fn index_chem_dir(&mut self, path: &Path) {
        let Ok(study) = load_chem_dir(path) else {
            self.stats.skipped_files += 1;
            return;
        };
        self.index_study(path, "chem", &study);
    }

    fn index_study(&mut self, path: &Path, format: &str, study: &chem_model::Study) {
        let rel_path = self.rel_path_str(path);
        for compound in study.compounds.values() {
            let mut associated_nuclei = BTreeSet::new();
            let mut associated_solvents = BTreeSet::new();
            for spec in compound.spectra.values() {
                if !spec.meta.nucleus.trim().is_empty() {
                    associated_nuclei.insert(normalize_nucleus(&spec.meta.nucleus));
                }
                if let Some(ref solv) = spec.meta.solvent
                    && !solv.trim().is_empty()
                {
                    associated_solvents.insert(solv.trim().to_owned());
                }
            }
            let title = match (&compound.meta.name, &compound.meta.display_label) {
                (Some(n), lbl) if !n.trim().is_empty() => Some(format!("{lbl} - {}", n.trim())),
                (_, lbl) if !lbl.trim().is_empty() => {
                    Some(format!("{} ({lbl})", study.manifest.title))
                }
                _ => Some(study.manifest.title.clone()),
            };
            let mut note_parts = vec![study.manifest.title.clone()];
            if let Some(ref n) = compound.meta.notes
                && !n.trim().is_empty()
            {
                note_parts.push(n.trim().to_owned());
            }
            for (k, v) in &compound.meta.properties {
                note_parts.push(format!("{k}={v}"));
            }
            let summary = calculate_scene_formula(&compound.structure);
            let formula = compound
                .meta
                .formula
                .as_deref()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(str::to_owned)
                .or_else(|| (!summary.formula.is_empty()).then_some(summary.formula.clone()));
            let (heavy, hetero, elem_counts) = counts_from_scene(&compound.structure, &summary.element_counts);
            let fp = fingerprint_scene_graph(&compound.structure);
            let mut nb_sources = vec![rel_path.as_str(), study.manifest.title.as_str()];
            if let Some(ref t) = title {
                nb_sources.push(t.as_str());
            }
            let joined_notes = note_parts.join(" ; ");
            nb_sources.push(joined_notes.as_str());
            let notebook_ids = extract_notebook_ids(&nb_sources);

            let id = self.alloc_id("chem");
            self.stats.structures_indexed += 1;
            self.entries.push(VaultEntry {
                id,
                kind: VaultEntryKind::Structure,
                rel_path: format!("{rel_path}#{}", compound.meta.id),
                format: format.to_owned(),
                title,
                notebook_ids,
                formula,
                heavy_atom_count: Some(heavy),
                heteroatom_count: Some(hetero),
                element_counts: elem_counts,
                fingerprint: Some(fp),
                nucleus: associated_nuclei.iter().next().cloned(),
                f1_nucleus: None,
                associated_nuclei: associated_nuclei.into_iter().collect(),
                solvent: associated_solvents.iter().next().cloned(),
                associated_solvents: associated_solvents.into_iter().collect(),
                pulse_program: None,
                experiment_2d: None,
                spectrometer_mhz: None,
                smiles: compound.meta.smiles.clone(),
                notes: (!joined_notes.is_empty()).then_some(joined_notes),
            });
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn push_scene_entry(
        &mut self,
        path: &Path,
        format: &str,
        scene: &SceneGraph,
        explicit_title: Option<String>,
        smiles: Option<String>,
        extra_notes: Option<String>,
        formula_override: Option<String>,
    ) {
        let rel_path = self.rel_path_str(path);
        let summary = calculate_scene_formula(scene);
        let (heavy, hetero, elem_counts) = counts_from_scene(scene, &summary.element_counts);
        let fp = fingerprint_scene_graph(scene);

        let text_box_strings: Vec<String> = scene
            .text_boxes
            .iter()
            .map(|tb| tb.content.plain_text().trim().to_owned())
            .filter(|s| !s.is_empty())
            .collect();

        let title = explicit_title
            .or_else(|| text_box_strings.first().cloned())
            .or_else(|| {
                path.file_stem()
                    .map(|s| s.to_string_lossy().into_owned())
            });

        let mut notes_parts = Vec::new();
        if !text_box_strings.is_empty() {
            notes_parts.push(text_box_strings.join(" | "));
        }
        if let Some(extra) = extra_notes
            && !extra.trim().is_empty()
        {
            notes_parts.push(extra);
        }
        let notes = (!notes_parts.is_empty()).then(|| notes_parts.join(" ; "));

        let mut nb_sources = vec![rel_path.as_str()];
        if let Some(ref t) = title {
            nb_sources.push(t.as_str());
        }
        if let Some(ref n) = notes {
            nb_sources.push(n.as_str());
        }
        let notebook_ids = extract_notebook_ids(&nb_sources);

        let formula = formula_override
            .or_else(|| (!summary.formula.is_empty()).then_some(summary.formula));

        let id = self.alloc_id("mol");
        self.stats.structures_indexed += 1;
        self.entries.push(VaultEntry {
            id,
            kind: VaultEntryKind::Structure,
            rel_path,
            format: format.to_owned(),
            title,
            notebook_ids,
            formula,
            heavy_atom_count: Some(heavy),
            heteroatom_count: Some(hetero),
            element_counts: elem_counts,
            fingerprint: Some(fp),
            nucleus: None,
            f1_nucleus: None,
            associated_nuclei: Vec::new(),
            solvent: None,
            associated_solvents: Vec::new(),
            pulse_program: None,
            experiment_2d: None,
            spectrometer_mhz: None,
            smiles,
            notes,
        });
    }
}

fn pick_first_numeric_subdir(pdata_dir: &Path) -> Option<PathBuf> {
    let rd = fs::read_dir(pdata_dir).ok()?;
    let mut numeric: Vec<(u32, PathBuf)> = Vec::new();
    for item in rd.flatten() {
        let Ok(ft) = item.file_type() else { continue };
        if !ft.is_dir() || ft.is_symlink() {
            continue;
        }
        if let Ok(n) = item.file_name().to_string_lossy().parse::<u32>() {
            numeric.push((n, item.path()));
        }
    }
    numeric.sort_by_key(|(n, _)| *n);
    numeric.into_iter().next().map(|(_, p)| p)
}

fn read_bytes_bounded(path: &Path, max_bytes: u64) -> Option<Vec<u8>> {
    let file = File::open(path).ok()?;
    let mut buf = Vec::new();
    file.take(max_bytes + 1).read_to_end(&mut buf).ok()?;
    if (buf.len() as u64) > max_bytes {
        return None;
    }
    Some(buf)
}

fn read_utf8_bounded(path: &Path, max_bytes: u64) -> Option<String> {
    let bytes = read_bytes_bounded(path, max_bytes)?;
    Some(String::from_utf8_lossy(&bytes).into_owned())
}

fn counts_from_scene(
    scene: &SceneGraph,
    stoich_counts: &BTreeMap<String, u32>,
) -> (u32, u32, BTreeMap<String, u32>) {
    let counts = if !stoich_counts.is_empty() {
        stoich_counts.clone()
    } else {
        let mut fallback: BTreeMap<String, u32> = BTreeMap::new();
        for atom in &scene.atoms {
            let el = canonical_element(&atom.element);
            if !el.is_empty() && el != "*" {
                *fallback.entry(el).or_insert(0) += 1;
            }
        }
        fallback
    };

    let mut heavy = 0_u32;
    let mut hetero = 0_u32;
    for (el, &cnt) in &counts {
        if matches!(el.as_str(), "H" | "D" | "T") {
            continue;
        }
        heavy = heavy.saturating_add(cnt);
        if el != "C" {
            hetero = hetero.saturating_add(cnt);
        }
    }
    (heavy, hetero, counts)
}

// =================================================================================================
// Pure-Rust 128-Bit Monotone Topological Substructure Fingerprint & SMILES Parser
// =================================================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
enum BondClass {
    Single,
    Double,
    Triple,
    Aromatic,
}

impl BondClass {
    const fn tag(self) -> u8 {
        match self {
            Self::Single => 1,
            Self::Double => 2,
            Self::Triple => 3,
            Self::Aromatic => 4,
        }
    }
}

#[derive(Clone, Debug)]
struct MolGraph {
    elements: Vec<String>,
    aromatic_atom: Vec<bool>,
    edges: Vec<(usize, usize, BondClass)>,
}

/// Computes the deterministic 128-bit topological atom-pair / bond-pair substructure fingerprint
/// of a [`SceneGraph`] in pure Rust (expanding collapsed non-destructive superatoms when present).
#[must_use]
pub fn fingerprint_scene_graph(scene: &SceneGraph) -> Fingerprint128 {
    let graph = mol_graph_from_scene(scene);
    compute_fingerprint_128(&graph)
}

/// Parses a SMILES string in pure Rust and computes its 128-bit substructure fingerprint.
pub fn fingerprint_smiles(smiles: &str) -> Result<Fingerprint128, VaultError> {
    let (fp, _) = fingerprint_smiles_with_elements(smiles)?;
    Ok(fp)
}

fn fingerprint_smiles_with_elements(
    smiles: &str,
) -> Result<(Fingerprint128, BTreeMap<String, u32>), VaultError> {
    let graph = parse_smiles_graph(smiles)?;
    let mut counts: BTreeMap<String, u32> = BTreeMap::new();
    for el in &graph.elements {
        if !matches!(el.as_str(), "H" | "D" | "T") {
            *counts.entry(el.clone()).or_insert(0) += 1;
        }
    }
    let fp = compute_fingerprint_128(&graph);
    Ok((fp, counts))
}

fn canonical_element(raw: &str) -> String {
    let t = raw.trim();
    if t.is_empty() {
        return String::new();
    }
    let mut chars = t.chars();
    let first = chars.next().unwrap();
    let mut out = String::new();
    out.push(first.to_ascii_uppercase());
    for ch in chars {
        if ch.is_ascii_alphabetic() {
            out.push(ch.to_ascii_lowercase());
        } else {
            break;
        }
    }
    out
}

fn mol_graph_from_scene(scene: &SceneGraph) -> MolGraph {
    let mut id_to_idx: BTreeMap<u64, usize> = BTreeMap::new();
    let mut elements: Vec<String> = Vec::new();
    let mut aromatic_atom: Vec<bool> = Vec::new();
    let mut edges: Vec<(usize, usize, BondClass)> = Vec::new();

    // Map collapsed superatoms with internal subgraphs so their attachment nodes expand cleanly.
    let mut sup_by_attach: BTreeMap<u64, &chem_model::SuperatomGroup> = BTreeMap::new();
    for sup in &scene.superatoms {
        if !sup.internal_subgraph.atoms.is_empty() {
            sup_by_attach.insert(sup.attachment_atom.0, sup);
        }
    }

    for atom in &scene.atoms {
        if sup_by_attach.contains_key(&atom.id.0) {
            continue;
        }
        let el = canonical_element(&atom.element);
        if matches!(el.as_str(), "" | "H" | "D" | "T" | "*") {
            continue;
        }
        let idx = elements.len();
        id_to_idx.insert(atom.id.0, idx);
        elements.push(el);
        aromatic_atom.push(false);
    }

    // Expand non-destructive superatom internal subgraphs into the molecular graph.
    for (attach_raw, sup) in &sup_by_attach {
        let mut sub_map: BTreeMap<u64, usize> = BTreeMap::new();
        for atom in &sup.internal_subgraph.atoms {
            let el = canonical_element(&atom.element);
            if matches!(el.as_str(), "" | "H" | "D" | "T" | "*") {
                continue;
            }
            let idx = elements.len();
            sub_map.insert(atom.id.0, idx);
            elements.push(el);
            aromatic_atom.push(false);
        }
        if let Some(&attach_idx) = sub_map.get(&sup.internal_subgraph.internal_attachment_atom.0) {
            id_to_idx.insert(*attach_raw, attach_idx);
        }
        for bond in &sup.internal_subgraph.bonds {
            if let (Some(&u), Some(&v)) = (sub_map.get(&bond.begin.0), sub_map.get(&bond.end.0))
                && u != v
            {
                edges.push((u, v, bond_class_from_order(bond.order)));
            }
        }
    }

    for bond in &scene.bonds {
        if let (Some(&u), Some(&v)) = (id_to_idx.get(&bond.begin.0), id_to_idx.get(&bond.end.0))
            && u != v
        {
            edges.push((u, v, bond_class_from_order(bond.order)));
        }
    }

    let mut graph = MolGraph {
        elements,
        aromatic_atom,
        edges,
    };
    normalize_aromatic_rings(&mut graph);
    graph
}

const fn bond_class_from_order(order: BondOrder) -> BondClass {
    match order {
        BondOrder::Single => BondClass::Single,
        BondOrder::Double => BondClass::Double,
        BondOrder::Triple | BondOrder::Quadruple => BondClass::Triple,
        BondOrder::Aromatic => BondClass::Aromatic,
    }
}

/// Pure-Rust SMILES parser supporting organic subset, aromatic atoms, bracket atoms, branches,
/// ring closures (`1..9`, `%10..%99`), stereo slashes, and disconnected fragments.
fn parse_smiles_graph(smiles: &str) -> Result<MolGraph, VaultError> {
    let bytes = smiles.trim().as_bytes();
    if bytes.is_empty() {
        return Err(VaultError::InvalidSmiles {
            query: smiles.to_owned(),
            reason: "empty SMILES string".to_owned(),
        });
    }

    let mut elements: Vec<String> = Vec::new();
    let mut aromatic_atom: Vec<bool> = Vec::new();
    let mut edges: Vec<(usize, usize, BondClass)> = Vec::new();
    let mut stack: Vec<Option<usize>> = Vec::new();
    let mut ring_open: BTreeMap<u16, (usize, Option<BondClass>)> = BTreeMap::new();
    let mut cur_atom: Option<usize> = None;
    let mut pending_bond: Option<BondClass> = None;

    let mut i = 0usize;
    while i < bytes.len() {
        let b = bytes[i];
        match b {
            b'-' | b'/' | b'\\' => {
                pending_bond = Some(BondClass::Single);
                i += 1;
            }
            b'=' => {
                pending_bond = Some(BondClass::Double);
                i += 1;
            }
            b'#' => {
                pending_bond = Some(BondClass::Triple);
                i += 1;
            }
            b':' => {
                pending_bond = Some(BondClass::Aromatic);
                i += 1;
            }
            b'.' => {
                cur_atom = None;
                pending_bond = None;
                i += 1;
            }
            b'(' => {
                stack.push(cur_atom);
                i += 1;
            }
            b')' => {
                cur_atom = stack.pop().ok_or_else(|| VaultError::InvalidSmiles {
                    query: smiles.to_owned(),
                    reason: "unmatched `)` in SMILES".to_owned(),
                })?;
                pending_bond = None;
                i += 1;
            }
            b'0'..=b'9' | b'%' => {
                let ring_num: u16 = if b == b'%' {
                    if i + 2 >= bytes.len()
                        || !bytes[i + 1].is_ascii_digit()
                        || !bytes[i + 2].is_ascii_digit()
                    {
                        return Err(VaultError::InvalidSmiles {
                            query: smiles.to_owned(),
                            reason: "invalid `%nn` ring closure".to_owned(),
                        });
                    }
                    let val = u16::from(bytes[i + 1] - b'0') * 10 + u16::from(bytes[i + 2] - b'0');
                    i += 3;
                    val
                } else {
                    i += 1;
                    u16::from(b - b'0')
                };
                let atom_idx = cur_atom.ok_or_else(|| VaultError::InvalidSmiles {
                    query: smiles.to_owned(),
                    reason: "ring closure digit without preceding atom".to_owned(),
                })?;
                if let Some((other_idx, open_bond)) = ring_open.remove(&ring_num) {
                    let bclass = pending_bond.or(open_bond).unwrap_or_else(|| {
                        if aromatic_atom[atom_idx] && aromatic_atom[other_idx] {
                            BondClass::Aromatic
                        } else {
                            BondClass::Single
                        }
                    });
                    if atom_idx != other_idx {
                        edges.push((other_idx, atom_idx, bclass));
                    }
                } else {
                    ring_open.insert(ring_num, (atom_idx, pending_bond));
                }
                pending_bond = None;
            }
            b'[' => {
                let close = bytes[i + 1..]
                    .iter()
                    .position(|&c| c == b']')
                    .map(|rel| i + 1 + rel)
                    .ok_or_else(|| VaultError::InvalidSmiles {
                        query: smiles.to_owned(),
                        reason: "unclosed `[` bracket atom".to_owned(),
                    })?;
                let inner = std::str::from_utf8(&bytes[i + 1..close]).map_err(|_| {
                    VaultError::InvalidSmiles {
                        query: smiles.to_owned(),
                        reason: "non-UTF-8 bracket atom".to_owned(),
                    }
                })?;
                let (el, is_arom) = parse_bracket_element(inner).ok_or_else(|| {
                    VaultError::InvalidSmiles {
                        query: smiles.to_owned(),
                        reason: format!("unrecognized bracket atom `[{inner}]`"),
                    }
                })?;
                let idx = push_smiles_atom(
                    &el,
                    is_arom,
                    &mut elements,
                    &mut aromatic_atom,
                    &mut edges,
                    &mut cur_atom,
                    &mut pending_bond,
                );
                let _ = idx;
                i = close + 1;
            }
            b'A'..=b'Z' | b'a'..=b'z' => {
                let (el, is_arom, adv) = parse_organic_atom(&bytes[i..]).ok_or_else(|| {
                    VaultError::InvalidSmiles {
                        query: smiles.to_owned(),
                        reason: format!("unexpected atom token at byte {i}"),
                    }
                })?;
                push_smiles_atom(
                    &el,
                    is_arom,
                    &mut elements,
                    &mut aromatic_atom,
                    &mut edges,
                    &mut cur_atom,
                    &mut pending_bond,
                );
                i += adv;
            }
            _ => {
                return Err(VaultError::InvalidSmiles {
                    query: smiles.to_owned(),
                    reason: format!("unexpected character `{}` at byte {i}", b as char),
                });
            }
        }
    }

    if !stack.is_empty() {
        return Err(VaultError::InvalidSmiles {
            query: smiles.to_owned(),
            reason: "unclosed `(` branch in SMILES".to_owned(),
        });
    }
    if !ring_open.is_empty() {
        return Err(VaultError::InvalidSmiles {
            query: smiles.to_owned(),
            reason: "unclosed ring digit in SMILES".to_owned(),
        });
    }
    if elements.is_empty() {
        return Err(VaultError::InvalidSmiles {
            query: smiles.to_owned(),
            reason: "SMILES contains no atoms".to_owned(),
        });
    }

    let mut graph = MolGraph {
        elements,
        aromatic_atom,
        edges,
    };
    normalize_aromatic_rings(&mut graph);
    Ok(graph)
}

fn push_smiles_atom(
    el: &str,
    is_arom: bool,
    elements: &mut Vec<String>,
    aromatic_atom: &mut Vec<bool>,
    edges: &mut Vec<(usize, usize, BondClass)>,
    cur_atom: &mut Option<usize>,
    pending_bond: &mut Option<BondClass>,
) -> usize {
    let idx = elements.len();
    elements.push(el.to_owned());
    aromatic_atom.push(is_arom);
    if let Some(prev) = *cur_atom {
        let bclass = pending_bond.unwrap_or_else(|| {
            if is_arom && aromatic_atom[prev] {
                BondClass::Aromatic
            } else {
                BondClass::Single
            }
        });
        edges.push((prev, idx, bclass));
    }
    *cur_atom = Some(idx);
    *pending_bond = None;
    idx
}

fn parse_organic_atom(slice: &[u8]) -> Option<(String, bool, usize)> {
    let b0 = *slice.first()?;
    if b0 == b'C' && slice.get(1) == Some(&b'l') {
        return Some(("Cl".to_owned(), false, 2));
    }
    if b0 == b'B' && slice.get(1) == Some(&b'r') {
        return Some(("Br".to_owned(), false, 2));
    }
    match b0 {
        b'B' | b'C' | b'N' | b'O' | b'P' | b'S' | b'F' | b'I' => {
            Some(((b0 as char).to_string(), false, 1))
        }
        b'b' | b'c' | b'n' | b'o' | b'p' | b's' => {
            Some((((b0 as char).to_ascii_uppercase()).to_string(), true, 1))
        }
        _ => None,
    }
}

fn parse_bracket_element(inner: &str) -> Option<(String, bool)> {
    let s = inner.trim_start_matches(|c: char| c.is_ascii_digit());
    let mut chars = s.chars();
    let first = chars.next()?;
    if !first.is_ascii_alphabetic() {
        return None;
    }
    let is_arom = first.is_ascii_lowercase();
    let mut el = String::new();
    el.push(first.to_ascii_uppercase());
    if let Some(second) = chars.next()
        && second.is_ascii_lowercase()
        && !is_arom
    {
        el.push(second);
    }
    Some((el, is_arom))
}

/// Normalizes Kekulized 5- and 6-membered conjugated aromatic rings to `BondClass::Aromatic` so
/// `.cdx`/`.mol` Kekulé structures and aromatic SMILES queries produce identical substructure bits.
fn normalize_aromatic_rings(graph: &mut MolGraph) {
    let n = graph.elements.len();
    if n < 5 || graph.edges.is_empty() {
        return;
    }

    let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
    for (ei, &(u, v, _)) in graph.edges.iter().enumerate() {
        adj[u].push((v, ei));
        adj[v].push((u, ei));
    }

    let rings56 = find_cycles_up_to_6(n, &adj);
    if rings56.is_empty() {
        return;
    }

    // Collect all edges that lie in at least one 5- or 6-membered ring.
    let mut ring_edge_set: HashSet<usize> = HashSet::new();
    for ring in &rings56 {
        for &ei in ring {
            ring_edge_set.insert(ei);
        }
    }

    // Atoms possessing at least one endocyclic double or aromatic bond.
    let mut endo_sp2 = vec![false; n];
    for (ei, &(u, v, bc)) in graph.edges.iter().enumerate() {
        if ring_edge_set.contains(&ei) && matches!(bc, BondClass::Double | BondClass::Aromatic) {
            endo_sp2[u] = true;
            endo_sp2[v] = true;
        }
    }

    for ring in &rings56 {
        let mut ring_atoms: Vec<usize> = Vec::with_capacity(ring.len());
        let mut seen = HashSet::new();
        let mut double_or_arom = 0usize;
        for &ei in ring {
            let (u, v, bc) = graph.edges[ei];
            if matches!(bc, BondClass::Double | BondClass::Aromatic) {
                double_or_arom += 1;
            }
            if seen.insert(u) {
                ring_atoms.push(u);
            }
            if seen.insert(v) {
                ring_atoms.push(v);
            }
        }
        let is_arom_6 = ring.len() == 6
            && ring_atoms
                .iter()
                .all(|&a| matches!(graph.elements[a].as_str(), "C" | "N") && endo_sp2[a]);
        let is_arom_5 = ring.len() == 5
            && double_or_arom >= 2
            && ring_atoms
                .iter()
                .all(|&a| matches!(graph.elements[a].as_str(), "C" | "N" | "O" | "S"))
            && ring_atoms
                .iter()
                .any(|&a| matches!(graph.elements[a].as_str(), "N" | "O" | "S"));

        if is_arom_6 || is_arom_5 {
            for &ei in ring {
                graph.edges[ei].2 = BondClass::Aromatic;
                let (u, v, _) = graph.edges[ei];
                graph.aromatic_atom[u] = true;
                graph.aromatic_atom[v] = true;
            }
        }
    }
}

/// Finds simple cycles of length 3..=6 (returning edge index lists) for small-ring perception.
fn find_cycles_up_to_6(n: usize, adj: &[Vec<(usize, usize)>]) -> Vec<Vec<usize>> {
    let mut cycles: Vec<Vec<usize>> = Vec::new();
    let mut seen_edge_sets: HashSet<Vec<usize>> = HashSet::new();

    for start in 0..n {
        let mut path_nodes = vec![start];
        let mut path_edges: Vec<usize> = Vec::new();
        dfs_cycles(
            start,
            start,
            adj,
            &mut path_nodes,
            &mut path_edges,
            &mut seen_edge_sets,
            &mut cycles,
        );
    }
    cycles
}

fn dfs_cycles(
    start: usize,
    cur: usize,
    adj: &[Vec<(usize, usize)>],
    path_nodes: &mut Vec<usize>,
    path_edges: &mut Vec<usize>,
    seen: &mut HashSet<Vec<usize>>,
    out: &mut Vec<Vec<usize>>,
) {
    let len = path_nodes.len();
    for &(next, ei) in &adj[cur] {
        if next == start && len >= 3 {
            let mut canonical_edges = path_edges.clone();
            canonical_edges.push(ei);
            canonical_edges.sort_unstable();
            if seen.insert(canonical_edges.clone()) {
                out.push(canonical_edges);
            }
        } else if next > start && len < 6 && !path_nodes.contains(&next) {
            path_nodes.push(next);
            path_edges.push(ei);
            dfs_cycles(start, next, adj, path_nodes, path_edges, seen, out);
            path_edges.pop();
            path_nodes.pop();
        }
    }
}

fn compute_fingerprint_128(graph: &MolGraph) -> Fingerprint128 {
    let mut fp = Fingerprint128::default();
    let n = graph.elements.len();
    if n == 0 {
        return fp;
    }

    // 1. Element presence + monotone element count floors (>=1, >=2, >=4, >=6).
    let mut elem_counts: BTreeMap<&str, u32> = BTreeMap::new();
    for el in &graph.elements {
        if matches!(el.as_str(), "H" | "D" | "T") {
            continue;
        }
        *elem_counts.entry(el.as_str()).or_insert(0) += 1;
    }
    for (&el, &cnt) in &elem_counts {
        fp.set_bit(fnv_bit(b"el1:", &[el.as_bytes()]));
        for thresh in [2_u32, 3, 4, 6] {
            if cnt >= thresh {
                fp.set_bit(fnv_bit(b"elc:", &[el.as_bytes(), &thresh.to_le_bytes()]));
            }
        }
    }

    // Build adjacency list for heavy atoms.
    let mut adj: Vec<Vec<(usize, BondClass)>> = vec![Vec::new(); n];
    let mut edge_adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
    for (ei, &(u, v, bc)) in graph.edges.iter().enumerate() {
        if u >= n || v >= n || u == v {
            continue;
        }
        adj[u].push((v, bc));
        adj[v].push((u, bc));
        edge_adj[u].push((v, ei));
        edge_adj[v].push((u, ei));

        // 2. Canonical bond-pair features (both bond-order agnostic and bond-class typed).
        let (a, b) = canonical_pair(&graph.elements[u], &graph.elements[v]);
        fp.set_bit(fnv_bit(b"bp0:", &[a.as_bytes(), b"-", b.as_bytes()]));
        fp.set_bit(fnv_bit(
            b"bp1:",
            &[a.as_bytes(), &[bc.tag()], b.as_bytes()],
        ));
    }

    // 3. Monotone simple topological paths of length 2 (A-B-C) and length 3 (A-B-C-D).
    for mid in 0..n {
        let nb = &adj[mid];
        for i in 0..nb.len() {
            let (u, bc1) = nb[i];
            for &(v, bc2) in &nb[i + 1..] {
                if u == v {
                    continue;
                }
                let el_u = graph.elements[u].as_bytes();
                let el_m = graph.elements[mid].as_bytes();
                let el_v = graph.elements[v].as_bytes();
                let (e0, t0, t1, e2) = if (el_u, bc1.tag()) <= (el_v, bc2.tag()) {
                    (el_u, bc1.tag(), bc2.tag(), el_v)
                } else {
                    (el_v, bc2.tag(), bc1.tag(), el_u)
                };
                fp.set_bit(fnv_bit(b"p2:", &[e0, &[t0], el_m, &[t1], e2]));
            }
        }
    }

    for &(u, v, bc_mid) in &graph.edges {
        if u >= n || v >= n || u == v {
            continue;
        }
        for &(a, bc_a) in &adj[u] {
            if a == v {
                continue;
            }
            for &(b, bc_b) in &adj[v] {
                if b == u || b == a {
                    continue;
                }
                let fwd = (
                    graph.elements[a].as_bytes(),
                    bc_a.tag(),
                    graph.elements[u].as_bytes(),
                    bc_mid.tag(),
                    graph.elements[v].as_bytes(),
                    bc_b.tag(),
                    graph.elements[b].as_bytes(),
                );
                let rev = (
                    graph.elements[b].as_bytes(),
                    bc_b.tag(),
                    graph.elements[v].as_bytes(),
                    bc_mid.tag(),
                    graph.elements[u].as_bytes(),
                    bc_a.tag(),
                    graph.elements[a].as_bytes(),
                );
                let c = if fwd <= rev { fwd } else { rev };
                fp.set_bit(fnv_bit(
                    b"p3:",
                    &[c.0, &[c.1], c.2, &[c.3], c.4, &[c.5], c.6],
                ));
            }
        }
    }

    // 4. Small-ring existence features (sizes 3..=6 + aromatic ring flag).
    let cycles = find_cycles_up_to_6(n, &edge_adj);
    for ring in cycles {
        let len_b = [ring.len() as u8];
        fp.set_bit(fnv_bit(b"ring:", &[&len_b]));
        if ring
            .iter()
            .all(|&ei| graph.edges[ei].2 == BondClass::Aromatic)
        {
            fp.set_bit(fnv_bit(b"aring:", &[&len_b]));
        }
    }

    fp
}

fn canonical_pair<'a>(a: &'a str, b: &'a str) -> (&'a str, &'a str) {
    if a <= b { (a, b) } else { (b, a) }
}

fn fnv_bit(domain: &[u8], parts: &[&[u8]]) -> usize {
    let mut hash: u64 = 0xcbf2_9ce4_8422_2325;
    for byte in domain {
        hash ^= u64::from(*byte);
        hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
    }
    for part in parts {
        for byte in *part {
            hash ^= u64::from(*byte);
            hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
        }
        hash ^= 0xff;
        hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
    }
    // Mix upper and lower halves for uniform 7-bit bucket distribution.
    let mixed = hash ^ (hash >> 33) ^ (hash >> 17);
    (mixed as usize) & 127
}

// =================================================================================================
// Query Normalization & Allocation-Free Matching Helpers
// =================================================================================================

fn normalize_nucleus(raw: &str) -> String {
    let up = raw
        .trim()
        .trim_matches(['<', '>'])
        .replace(['¹', '²', '³', '⁴', '⁵', '⁶', '⁷', '⁸', '⁹', '⁰'], "")
        .to_ascii_uppercase();
    match up.as_str() {
        "1H" | "H1" | "H" => "1H".to_owned(),
        "13C" | "C13" | "C" => "13C".to_owned(),
        "19F" | "F19" | "F" => "19F".to_owned(),
        "31P" | "P31" | "P" => "31P".to_owned(),
        "15N" | "N15" => "15N".to_owned(),
        "11B" | "B11" => "11B".to_owned(),
        "29SI" | "SI29" => "29Si".to_owned(),
        _ => raw.trim().trim_matches(['<', '>']).to_owned(),
    }
}

fn normalize_solvent(raw: &str) -> String {
    let low = raw.trim().trim_matches(['<', '>']).to_ascii_lowercase();
    if low.contains("cdcl3") || low.contains("chloroform") {
        "cdcl3".to_owned()
    } else if low.contains("dmso") {
        "dmso".to_owned()
    } else if low.contains("cd3od") || low.contains("meod") || low.contains("methanol") {
        "cd3od".to_owned()
    } else if low.contains("d2o") || low == "h2o+d2o" {
        "d2o".to_owned()
    } else if low.contains("cd2cl2") || low.contains("dcm") {
        "cd2cl2".to_owned()
    } else if low.contains("cd3cn") || low.contains("mecn") || low.contains("acetonitrile") {
        "cd3cn".to_owned()
    } else if low.contains("c6d6") || low.contains("benzene") {
        "c6d6".to_owned()
    } else if low.contains("aceton") {
        "acetone".to_owned()
    } else if low.contains("thf") {
        "thf".to_owned()
    } else if low.contains("tolu") {
        "toluene".to_owned()
    } else {
        low
    }
}

fn normalize_formula_query(raw: &str) -> String {
    raw.chars()
        .filter(|c| !c.is_whitespace())
        .collect::<String>()
        .to_ascii_uppercase()
}

fn extract_notebook_ids(sources: &[&str]) -> Vec<String> {
    let mut found: BTreeSet<String> = BTreeSet::new();
    for src in sources {
        for raw_tok in src.split(|c: char| !(c.is_ascii_alphanumeric() || c == '-' || c == '_')) {
            let tok = raw_tok.trim_matches(['-', '_']);
            if looks_like_notebook_id(tok) {
                found.insert(tok.to_owned());
            }
        }
    }
    found.into_iter().collect()
}

fn looks_like_notebook_id(tok: &str) -> bool {
    if !(4..=28).contains(&tok.len()) || !tok.contains('-') {
        return false;
    }
    let parts: Vec<&str> = tok.split('-').collect();
    if parts.len() < 2 || parts.len() > 4 {
        return false;
    }
    let first_ok = !parts[0].is_empty()
        && parts[0].len() <= 6
        && parts[0].bytes().all(|b| b.is_ascii_alphabetic());
    let has_digits = parts[1..]
        .iter()
        .any(|p| !p.is_empty() && p.bytes().all(|b| b.is_ascii_digit()));
    let all_nonempty = parts.iter().all(|p| !p.is_empty());
    first_ok && has_digits && all_nonempty
}

#[inline]
fn contains_ascii_ci(haystack: &str, needle_lower: &str) -> bool {
    let h = haystack.as_bytes();
    let n = needle_lower.as_bytes();
    if n.is_empty() {
        return true;
    }
    if n.len() > h.len() {
        return false;
    }
    h.windows(n.len())
        .any(|w| w.iter().zip(n).all(|(&a, &b)| a.to_ascii_lowercase() == b))
}

fn entry_matches_notebook(entry: &VaultEntry, nb_lower: &str) -> bool {
    entry
        .notebook_ids
        .iter()
        .any(|id| contains_ascii_ci(id, nb_lower))
        || entry
            .title
            .as_deref()
            .is_some_and(|t| contains_ascii_ci(t, nb_lower))
        || contains_ascii_ci(&entry.rel_path, nb_lower)
}

fn entry_matches_formula(entry: &VaultEntry, req_upper: &str) -> bool {
    entry
        .formula
        .as_deref()
        .is_some_and(|f| normalize_formula_query(f) == req_upper)
}

fn entry_matches_nucleus(entry: &VaultEntry, req_norm: &str) -> bool {
    entry
        .nucleus
        .as_deref()
        .is_some_and(|n| normalize_nucleus(n).eq_ignore_ascii_case(req_norm))
        || entry
            .f1_nucleus
            .as_deref()
            .is_some_and(|n| normalize_nucleus(n).eq_ignore_ascii_case(req_norm))
        || entry
            .associated_nuclei
            .iter()
            .any(|n| normalize_nucleus(n).eq_ignore_ascii_case(req_norm))
}

fn entry_matches_solvent(entry: &VaultEntry, req_norm: &str) -> bool {
    entry
        .solvent
        .as_deref()
        .is_some_and(|s| normalize_solvent(s) == req_norm)
        || entry
            .associated_solvents
            .iter()
            .any(|s| normalize_solvent(s) == req_norm)
}

fn entry_matches_exp2d(entry: &VaultEntry, req_upper: &str) -> bool {
    entry
        .experiment_2d
        .as_deref()
        .is_some_and(|e| e.to_ascii_uppercase().contains(req_upper))
}

fn element_counts_cover(
    candidate: &BTreeMap<String, u32>,
    required: &BTreeMap<String, u32>,
) -> bool {
    required
        .iter()
        .all(|(el, &req_cnt)| candidate.get(el).copied().unwrap_or(0) >= req_cnt)
}

fn entry_matches_text_token(entry: &VaultEntry, tok_lower: &str) -> bool {
    contains_ascii_ci(&entry.rel_path, tok_lower)
        || entry
            .title
            .as_deref()
            .is_some_and(|s| contains_ascii_ci(s, tok_lower))
        || entry
            .notebook_ids
            .iter()
            .any(|s| contains_ascii_ci(s, tok_lower))
        || entry
            .formula
            .as_deref()
            .is_some_and(|s| contains_ascii_ci(s, tok_lower))
        || entry
            .nucleus
            .as_deref()
            .is_some_and(|s| contains_ascii_ci(s, tok_lower))
        || entry
            .f1_nucleus
            .as_deref()
            .is_some_and(|s| contains_ascii_ci(s, tok_lower))
        || entry
            .solvent
            .as_deref()
            .is_some_and(|s| contains_ascii_ci(s, tok_lower))
        || entry
            .pulse_program
            .as_deref()
            .is_some_and(|s| contains_ascii_ci(s, tok_lower))
        || entry
            .experiment_2d
            .as_deref()
            .is_some_and(|s| contains_ascii_ci(s, tok_lower))
        || entry
            .notes
            .as_deref()
            .is_some_and(|s| contains_ascii_ci(s, tok_lower))
}

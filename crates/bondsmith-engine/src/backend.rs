//! Real Rust desktop backend orchestrating `chem-model`, `chem-rdkit-bridge`,
//! `chem-layout`, `chem-render`, `chem-clipboard`, `spectra-io`, and `nmr-dsp`.
//!
//! Startup discipline:
//! - Never loads `libchem_rdkit` synchronously during startup (`chem_rdkit_bridge::init_in_background()`
//!   runs off the UI thread after window setup).
//! - Default launch molecule (acetylsalicylic acid in ACS Journal 14.4 pt) is constructed
//!   in pure Rust (`SceneGraph`) and compiled directly via `chem_layout::compile_scene`.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Instant;

use chem_clipboard::emf::{
    EmfFill, EmfLineCap, EmfPrimitive, EmfStroke, encode_emf_from_primitives,
};
use chem_clipboard::{ClipboardPayload, ClipboardReadResult, CopyProfile};
use chem_layout::{
    DisplayLine, DisplayPolygon, DisplayScene, FontRegistry, LayoutOptions, LineCap, PathVerb,
    compile_scene, compile_scene_interactive, encode_bsds_binary, median_bond_length_pt,
    parse_hex_rgba, scene_from_molecule_2d,
};
use chem_model::{
    ApodizationFunction, AssignmentLink, AssignmentProvenance, AtomId,
    BaselineMethod as ModelBaselineMethod, BaselineParams, BondId, BondOrder, BondStereo,
    ChemTargetId, Compound, DigitalFilterMode as ModelDigitalFilterMode, DoubleBondOffset,
    DspRecipe, HSlot, JournalStyle, LintReport, MultipletRecord, PhaseParams as ModelPhaseParams,
    Point2D, SceneAtom, SceneBond, SceneGraph, SolventReference, SpectralTargetId, SpectrumMeta,
    SpectrumRecord, StructureWarning, Study, WarningCategory, WarningSeverity, cdx::import_cdx,
    import_cdxml, import_mol, import_sdf, is_valid_sha256_hex, lint_scene, load_chem_dir,
    load_chemz, load_styles_dir, save_chem_dir, save_chemz, to_canonical_json_string,
};
use chem_render::spectrum::{
    SpectrumImpurityMark, SpectrumOverlayExportTrace, SpectrumStackExportMode,
};
use chem_render::{
    ExportOptions, SpectrumExportSpec, SpectrumInsetSpec, SpectrumIntegralMark, SpectrumPeakMark,
    SvgOptions, extract_scene_from_pdf, extract_scene_from_png, extract_scene_from_svg,
    render_bundle, render_pdf_1_4, render_pdf_with_options, render_png_600dpi,
    render_png_with_options, render_preview_svg, render_spectrum_pdf, render_spectrum_svg,
    render_svg, render_svg_with_options,
};
use nmr_dsp::impurities::{
    DEFAULT_EXCLUSION_MIN_CONFIDENCE, ImpurityMatch, detect_trace_impurities,
};
use nmr_dsp::{
    Apodization, AutoPhaseMethod, BaselineMethod, BaselineResult, DigitalFilterMode, DspRecipe1D,
    ExperimentalFormatInput, ExperimentalStyle, IntegralRegion1D, MinMaxPyramid, Multiplet1D,
    MultipletConfig, NMR1_FLAG_BASELINE_APPLIED, PhaseParams, Pipeline1D, Processed1D,
    analyze_multiplets, calibrate_integrals, format_experimental_1d, integrate_region,
    is_phase_edited_pulprog, parse_solvent, pick_peaks_1d, solvent_entry, wrap_deg_180,
};
use serde::{Deserialize, Serialize};
use sha2::{Digest as _, Sha256};
use spectra_io::Bruker1D;
use uuid::Uuid;

use crate::draw_ops::{self, DrawOp, RingKind};
use crate::scheme_ops::{self, SchemeSelection};
use crate::scheme_templates;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CompoundPropertiesDto {
    pub compound_id: String,
    pub label: String,
    pub smiles: String,
    pub formula: String,
    pub ciaaw_mw: f64,
    pub codata_exact_mass: f64,
    pub esi_m_plus_h: f64,
    pub esi_m_plus_na: f64,
    pub esi_m_minus_h: f64,
    pub inchi_key: String,
    pub cip_labels: Vec<String>,
    pub active_style_id: String,
    pub rdkit_ready: bool,
    #[serde(default)]
    pub warnings: Vec<StructureWarning>,
}

#[derive(Debug, Clone, Serialize)]
pub struct DevBmrbFixture {
    pub id: String,
    pub label: String,
    pub path: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SpectraLoadedDto {
    pub loaded_path: String,
    pub name: String,
    pub nucleus: String,
    pub spectrometer_mhz: f64,
    pub pulprog: String,
    pub solvent: String,
    pub raw_sha256: String,
    pub digmod: i64,
    pub effective_grpdly: f64,
    pub baseopt_already_shifted: bool,
    pub auto_phase_method: String,
    pub ph0_deg: f64,
    pub ph1_deg: f64,
    pub pivot_ppm: f64,
    pub arpls_enabled: bool,
    pub arpls_log10_lambda: f64,
    pub solvent_ref_ppm: Option<f64>,
    pub solvent_ref_matched: bool,
    pub offset_ppm: f64,
    pub sw_ppm: f64,
    pub ppm_left: f64,
    pub ppm_right: f64,
    pub num_points: usize,
    pub manual_shift_delta_ppm: f64,
    pub lb_hz: f64,
    pub zf_factor: u32,
    pub window_fn: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub window_gb: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub window_ssb: Option<f64>,
    pub manual_baseline_knots_ppm: Vec<f64>,
    #[serde(default)]
    pub manual_peaks: Vec<ManualPeakDto>,
    pub elapsed_ms: f64,
}

/// Result of a smart Bruker import: the opened experiment + every experiment discovered.
#[derive(Debug, Clone, Serialize)]
pub struct BrukerImportDto {
    /// Flattened: the JSON is a superset of `SpectraLoadedDto` (older callers keep working).
    #[serde(flatten)]
    pub loaded: SpectraLoadedDto,
    pub experiments: Vec<crate::bruker_import::BrukerExperimentDto>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct SpectraFrameRequest {
    pub num_bins: u32,
    pub ppm_left: f32,
    pub ppm_right: f32,
    pub ph0_deg: f32,
    pub ph1_deg: f32,
    pub pivot_ppm: f32,
    pub arpls_enabled: bool,
    pub arpls_log10_lambda: f32,
    #[serde(default)]
    pub solvent_ref_ppm: Option<f32>,
    #[serde(default)]
    pub dragging_phase: bool,
}

#[derive(Debug, Clone, Default, Deserialize)]
pub struct UpdateRecipeRequest {
    pub ph0_deg: Option<f64>,
    pub ph1_deg: Option<f64>,
    pub pivot_ppm: Option<f64>,
    pub arpls_enabled: Option<bool>,
    pub arpls_log10_lambda: Option<f64>,
    pub auto_reference: Option<bool>,
    pub manual_shift_delta_ppm: Option<f64>,
    #[serde(default)]
    pub lb_hz: Option<f64>,
    #[serde(default)]
    pub zf_factor: Option<u32>,
    /// Window / apodization function name (`NONE`, `EM`, `GM`, `SINE`, `QSINE`, `TRAF`,
    /// or full snake_case equivalents such as `exponential`, `gaussian`, `sine_bell`, `squared_sine_bell`).
    #[serde(default, alias = "apodization")]
    pub window_fn: Option<String>,
    /// Gaussian broadening fraction `gb in (0, 1]` when `window_fn == GM`.
    #[serde(default)]
    pub gb: Option<f64>,
    /// Sine-bell shift `ssb >= 1.0` when `window_fn == SINE` or `QSINE`.
    #[serde(default)]
    pub ssb: Option<f64>,
    /// Optional explicit FFT target point count (overrides `zf_factor`).
    #[serde(default)]
    pub zero_fill_size: Option<usize>,
    /// Optional DC offset toggle.
    #[serde(default)]
    pub dc_offset: Option<bool>,
    /// Optional digital filter mode (`auto`, `conv_dta`, `efp`, `none`).
    #[serde(default)]
    pub digital_filter: Option<String>,
    /// Optional baseline method (`none`, `arpls`, `asls`, `symmetric_arpls`, `spline` / `manual_knots`).
    #[serde(default)]
    pub baseline_method: Option<String>,
    /// Optional manual baseline spline knot positions in ppm (`>= 2` knots subtracts a monotone
    /// cubic spline baseline; an empty `Some(vec![])` clears manual knots).
    #[serde(default)]
    pub manual_baseline_knots_ppm: Option<Vec<f64>>,
    /// Whether to record an undo snapshot before applying (defaults to `true`).
    #[serde(default)]
    pub push_undo: Option<bool>,
}

/// Receipt returned by [`EngineCore::set_layout_annotation_options`].
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LayoutAnnotationOptionsReceipt {
    pub ok: bool,
    pub message: String,
    pub elapsed_ms: f64,
    pub show_cip_labels: bool,
    pub show_atom_numbers: bool,
}

/// Manual or pinned 1D NMR peak pick.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ManualPeakDto {
    pub id: String,
    pub ppm: f64,
    pub intensity: f64,
    pub label: Option<String>,
    pub manual: bool,
}

/// Full manual multiplet edit payload (used by [`EngineCore::edit_multiplet_full`]).
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct EditMultipletSpec {
    pub id: String,
    #[serde(default)]
    pub label: Option<String>,
    #[serde(default)]
    pub multiplicity: Option<String>,
    #[serde(default)]
    pub j_hz: Option<Vec<f64>>,
    #[serde(default)]
    pub shift_ppm: Option<f64>,
    #[serde(default)]
    pub ppm_high: Option<f64>,
    #[serde(default)]
    pub ppm_low: Option<f64>,
    #[serde(default)]
    pub normalized_h: Option<f64>,
}

/// Overlay / stacked comparison trace input for advanced 1D spectrum export.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct SpectrumOverlayInputDto {
    #[serde(default)]
    pub label: String,
    #[serde(default)]
    pub color_hex: Option<String>,
    pub ppm_axis: Vec<f64>,
    pub intensities: Vec<f64>,
    #[serde(default)]
    pub ppm_offset: f64,
    #[serde(default = "default_one_f64")]
    pub y_scale: f64,
}

const fn default_one_f64() -> f64 {
    1.0
}

/// Zoomed inset region specification for multi-inset 1D spectrum figure export.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SpectrumInsetInputDto {
    pub ppm_high: f64,
    pub ppm_low: f64,
    #[serde(default)]
    pub title: Option<String>,
    #[serde(default)]
    pub box_norm: Option<[f64; 4]>,
}

/// Explicit solvent/impurity shift ghost tick for 1D spectrum figure export.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SpectrumImpurityMarkInputDto {
    pub ppm: f64,
    pub label: String,
}

/// Options for stacked / overlay / multi-inset 1D spectrum export with optional Fulmer impurity marks.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct SpectrumExportAdvancedOptions {
    #[serde(default)]
    pub transparent_bg: bool,
    /// `"single"` (default), `"overlay"`, or `"stacked"`.
    #[serde(default)]
    pub stack_mode: String,
    #[serde(default)]
    pub overlay_traces: Vec<SpectrumOverlayInputDto>,
    #[serde(default)]
    pub insets: Vec<SpectrumInsetInputDto>,
    #[serde(default)]
    pub include_fulmer_impurities: bool,
    #[serde(default)]
    pub impurity_tolerance_ppm: Option<f64>,
    #[serde(default)]
    pub extra_impurity_marks: Vec<SpectrumImpurityMarkInputDto>,
    #[serde(default)]
    pub width_pt: Option<f64>,
    #[serde(default)]
    pub height_pt: Option<f64>,
    #[serde(default)]
    pub ppm_min: Option<f64>,
    #[serde(default)]
    pub ppm_max: Option<f64>,
    #[serde(default)]
    pub title: Option<String>,
}

/// Spectral modality stored in a compound's multi-spectrum list.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum CompoundSpectrumKind {
    #[default]
    Nmr1D,
    Nmr2D,
    LcMs,
}

/// One spectrum or LC-MS run attached to a [`CompoundSlot`] (supports `1H`, `13C`, `DEPT-135`,
/// `19F`, `31P`, 2D `HSQC`/`HMBC`/`COSY`/`NOESY`, and `LC-MS` simultaneously on one compound).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CompoundSpectrumRecord {
    pub id: String,
    pub name: String,
    #[serde(default)]
    pub kind: CompoundSpectrumKind,
    pub nucleus: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub experiment: Option<String>,
    pub spectrometer_mhz: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solvent: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pulprog: Option<String>,
    pub vendor: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source_path: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub persisted: Option<SpectrumRecord>,
    #[serde(default)]
    pub multiplets: Vec<MultipletRecord>,
    #[serde(default)]
    pub manual_peaks: Vec<ManualPeakDto>,
    #[serde(skip)]
    pub live_1d: Option<LoadedBrukerSession>,
}

/// UI summary for one spectrum attached to a compound (`list_compound_spectra`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CompoundSpectrumSummaryDto {
    pub id: String,
    pub compound_id: String,
    pub name: String,
    /// `"1d"`, `"2d"`, or `"lcms"`.
    pub dimension: String,
    pub nucleus: String,
    pub experiment: Option<String>,
    pub spectrometer_mhz: f64,
    pub solvent: Option<String>,
    pub pulprog: Option<String>,
    pub vendor: String,
    pub source_path: Option<String>,
    pub active: bool,
}

/// Result returned by [`EngineCore::select_compound_spectrum`].
#[derive(Debug, Clone, Serialize)]
pub struct SelectCompoundSpectrumResultDto {
    pub ok: bool,
    pub spectrum_id: String,
    pub compound_id: String,
    pub dimension: String,
    pub experiment: Option<String>,
    pub source_path: Option<String>,
    pub spectra_1d: Option<SpectraLoadedDto>,
    pub message: String,
}

/// Crash-recovery autosave status returned by [`EngineCore::check_autosave_recovery`] and
/// [`EngineCore::write_autosave_snapshot`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct AutosaveRecoveryInfoDto {
    pub has_recovery: bool,
    pub recovery_path: Option<String>,
    pub document_name: Option<String>,
    pub saved_at_iso: Option<String>,
    pub compound_count: usize,
    pub byte_size: u64,
}

/// Snapshot of a compound's attached spectrum list for structural NMR undo/redo.
#[derive(Debug, Clone)]
pub struct NmrSpectrumListSnapshot {
    pub bruker: Option<LoadedBrukerSession>,
    pub persisted_spectrum: Option<SpectrumRecord>,
    pub extra_spectra: Vec<CompoundSpectrumRecord>,
    pub active_extra_spectrum_id: Option<String>,
}

/// Snapshot of active compound's 1D NMR processing state for lightweight undo/redo.
#[derive(Debug, Clone)]
pub struct NmrUndoSnapshot {
    pub description: String,
    pub recipe_state: Option<(DspRecipe1D, u32, f64, Vec<f64>)>,
    pub multiplets: Vec<MultipletRecord>,
    pub manual_peaks: Vec<ManualPeakDto>,
    pub assignments: Vec<AssignmentLink>,
    /// Populated only for structural spectrum list mutations (attach / remove spectrum).
    pub spectrum_list_state: Option<NmrSpectrumListSnapshot>,
}

/// Unified per-compound undo/redo entry (Draw scene edits and 1D NMR edits).
#[derive(Debug, Clone)]
pub enum UndoEntry {
    Scene {
        seq: u64,
        scene: Box<SceneGraph>,
    },
    Nmr {
        seq: u64,
        snapshot: Box<NmrUndoSnapshot>,
    },
}

impl UndoEntry {
    #[must_use]
    pub const fn seq(&self) -> u64 {
        match self {
            Self::Scene { seq, .. } | Self::Nmr { seq, .. } => *seq,
        }
    }
}

/// Study-level undo/redo snapshot covering compound delete, rename, reorder, add, and duplicate.
#[derive(Debug, Clone)]
pub struct StudyUndoEntry {
    pub seq: u64,
    pub last_select_seq: u64,
    pub description: String,
    pub slots: Vec<CompoundSlot>,
    pub active_slot: usize,
    pub active_style_id: String,
}

/// Persisted / analyzed 1D NMR multiplet exposed to the Spectra & Assign workbenches.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MultipletDto {
    pub id: String,
    pub k_start: usize,
    pub k_end: usize,
    pub ppm_center: f64,
    pub ppm_high: f64,
    pub ppm_low: f64,
    pub raw_area: f64,
    #[serde(rename = "normalized_h", alias = "n_h")]
    pub n_h: Option<f64>,
    pub lines_hz: Vec<f64>,
    pub multiplicity: String,
    pub j_hz: Vec<f64>,
    pub label: Option<String>,
}

/// Bidirectional structure <-> NMR multiplet assignment link exposed to `⌘3 Assign`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AssignmentLinkDto {
    pub id: String,
    pub compound_id: String,
    pub atom_id: String,
    pub h_slot: Option<String>,
    pub spectrum_id: String,
    pub multiplet_id: String,
    pub provenance: String,
    pub confidence: f32,
}

#[derive(Debug, Clone, Serialize)]
pub struct AutoPhaseDto {
    pub ph0_deg: f64,
    pub ph1_deg: f64,
    pub pivot_ppm: f64,
    pub method: String,
    pub elapsed_ms: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct ActionReceipt {
    pub ok: bool,
    pub message: String,
    pub elapsed_ms: f64,
}

/// Receipt for every structure edit: always carries the live, re-derived compound properties.
#[derive(Debug, Clone, Serialize)]
pub struct EditReceipt {
    pub ok: bool,
    pub message: String,
    pub elapsed_ms: f64,
    pub atoms: usize,
    pub bonds: usize,
    pub properties: CompoundPropertiesDto,
    /// Ids of every object this edit created (used to select ⌥-drag / ⌘D / paste duplicates).
    #[serde(skip_serializing_if = "SchemeSelection::is_empty")]
    pub created: SchemeSelection,
}

/// One ghost bond segment in display space (`pt`, Y-down). `stereo`: 0 none, 1 solid, 2 hashed.
#[derive(Debug, Clone, Copy, Serialize, PartialEq)]
pub struct PreviewBond {
    pub x1: f64,
    pub y1: f64,
    pub x2: f64,
    pub y2: f64,
    pub order: u8,
    pub stereo: u8,
}

/// Exact dry-run result of a [`DrawOp`] (Rust single source of truth for Layer-1 ghosts).
#[derive(Debug, Clone, Serialize, Default)]
pub struct EditPreviewDto {
    pub added: Vec<PreviewBond>,
    pub removed: Vec<PreviewBond>,
    pub new_atoms: Vec<[f64; 2]>,
    pub removed_atoms: Vec<[f64; 2]>,
    pub message: String,
}

fn capitalize(s: &str) -> String {
    let mut c = s.chars();
    c.next()
        .map(|f| f.to_uppercase().collect::<String>() + c.as_str())
        .unwrap_or_default()
}

fn preview_bond(g: &SceneGraph, b: &SceneBond) -> Option<PreviewBond> {
    let p = g.atom(b.begin)?.position;
    let q = g.atom(b.end)?.position;
    Some(PreviewBond {
        x1: p.x,
        y1: -p.y,
        x2: q.x,
        y2: -q.y,
        order: match b.order {
            BondOrder::Single => 1,
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            BondOrder::Quadruple => 4,
            BondOrder::Aromatic => 5,
        },
        stereo: match b.stereo {
            BondStereo::SolidWedge => 1,
            BondStereo::HashedWedge => 2,
            _ => 0,
        },
    })
}

/// Bonds/atoms added, changed (order, stereo, geometry), or removed between two scenes.
fn diff_scenes(old: &SceneGraph, new: &SceneGraph, message: String) -> EditPreviewDto {
    let mut out = EditPreviewDto {
        message,
        ..EditPreviewDto::default()
    };
    for b in &new.bonds {
        let changed = match old.bond(b.id) {
            None => true,
            Some(ob) => {
                ob.order != b.order
                    || ob.stereo != b.stereo
                    || ob.begin != b.begin
                    || ob.end != b.end
                    || old.atom(b.begin).map(|a| a.position)
                        != new.atom(b.begin).map(|a| a.position)
                    || old.atom(b.end).map(|a| a.position) != new.atom(b.end).map(|a| a.position)
            }
        };
        if changed && let Some(pb) = preview_bond(new, b) {
            out.added.push(pb);
        }
    }
    for b in &old.bonds {
        if new.bond(b.id).is_none()
            && let Some(pb) = preview_bond(old, b)
        {
            out.removed.push(pb);
        }
    }
    for a in &new.atoms {
        if old.atom(a.id).is_none() {
            out.new_atoms.push([a.position.x, -a.position.y]);
        }
    }
    for a in &old.atoms {
        if new.atom(a.id).is_none() {
            out.removed_atoms.push([a.position.x, -a.position.y]);
        }
    }
    out
}

/// RAII owner of a per-session extracted Bruker temp directory (`.zip` or `.chemz` raw files).
/// Shared via `Arc` across cloned sessions (`duplicate_compound`) so the directory is removed
/// only when the last session referencing it is dropped or replaced.
#[derive(Debug)]
pub struct TempDirGuard(PathBuf);

impl TempDirGuard {
    #[must_use]
    pub fn new(path: PathBuf) -> Self {
        Self(path)
    }

    #[must_use]
    pub fn path(&self) -> &Path {
        &self.0
    }
}

impl Drop for TempDirGuard {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

#[derive(Clone)]
pub struct LoadedBrukerSession {
    pub path: PathBuf,
    /// `true` when restored from embedded `.chemz` `raw_files` into a temporary directory so
    /// neither untrusted archive `raw_ref` strings nor temp paths are exposed as `source_path`.
    pub from_archive: bool,
    pub name: String,
    pub spectrum_id: String,
    pub exp: Bruker1D,
    pub recipe: DspRecipe1D,
    pub processed: Processed1D,
    pub last_arpls_log10_lambda: f64,
    pub zf_factor: u32,
    pub manual_baseline_knots_ppm: Vec<f64>,
    pub raw_files: BTreeMap<String, Vec<u8>>,
    pub temp_dir: Option<Arc<TempDirGuard>>,
}

impl LoadedBrukerSession {
    /// Returns the live filesystem source path, or `None` when restored from an untrusted archive.
    #[must_use]
    pub fn public_source_path(&self) -> Option<String> {
        (!self.from_archive).then(|| self.path.to_string_lossy().into_owned())
    }
}

/// Prepared Bruker import parsed outside the engine mutex (ZIP extraction + `Bruker1D::read_fast`).
#[derive(Debug)]
pub struct PreparedBrukerImport {
    pub first_path: PathBuf,
    pub exp: Bruker1D,
    pub experiments: Vec<crate::bruker_import::BrukerExperimentDto>,
    pub temp_dir: Option<PathBuf>,
}

fn bruker_experiment_dir_contains_symlink(exp_dir: &Path) -> bool {
    let Ok(rd) = std::fs::read_dir(exp_dir) else {
        return true;
    };
    for entry in rd {
        let Ok(entry) = entry else {
            return true;
        };
        let name = entry.file_name();
        let name_str = name.to_string_lossy();
        let is_bruker_entry = name_str.eq_ignore_ascii_case("acqus")
            || name_str.eq_ignore_ascii_case("acqu")
            || name_str.eq_ignore_ascii_case("fid")
            || name_str.eq_ignore_ascii_case("title")
            || name_str.eq_ignore_ascii_case("pdata");
        if !is_bruker_entry {
            continue;
        }
        let entry_path = entry.path();
        let Ok(meta) = std::fs::symlink_metadata(&entry_path) else {
            return true;
        };
        if meta.file_type().is_symlink() {
            return true;
        }
        if name_str.eq_ignore_ascii_case("pdata") && meta.file_type().is_dir() {
            let Ok(pdata_rd) = std::fs::read_dir(&entry_path) else {
                return true;
            };
            for proc_entry in pdata_rd {
                let Ok(proc_entry) = proc_entry else {
                    return true;
                };
                let proc_path = proc_entry.path();
                let Ok(proc_meta) = std::fs::symlink_metadata(&proc_path) else {
                    return true;
                };
                if proc_meta.file_type().is_symlink() {
                    return true;
                }
                if proc_meta.file_type().is_dir() {
                    let Ok(sub_rd) = std::fs::read_dir(&proc_path) else {
                        return true;
                    };
                    for f_entry in sub_rd {
                        let Ok(f_entry) = f_entry else {
                            return true;
                        };
                        let Ok(f_meta) = std::fs::symlink_metadata(f_entry.path()) else {
                            return true;
                        };
                        if f_meta.file_type().is_symlink() {
                            return true;
                        }
                    }
                }
            }
        }
    }
    false
}

/// Runs ZIP extraction and `Bruker1D::read_fast` without holding `EngineCore`'s lock.
pub fn prepare_bruker_import(raw: &str) -> Result<PreparedBrukerImport, String> {
    prepare_bruker_import_confined(raw, None)
}

/// Like [`prepare_bruker_import`], but confines discovery and parent climbing to
/// `confinement_root` and rejects Bruker experiment data symlinks before `Bruker1D::read_fast`
/// touches any file on disk.
pub fn prepare_bruker_import_confined(
    raw: &str,
    confinement_root: Option<&Path>,
) -> Result<PreparedBrukerImport, String> {
    let path = resolve_bruker_path(raw);
    let resolved =
        crate::bruker_import::resolve_bruker_1d_experiments_confined(&path, confinement_root)?;
    let experiments =
        crate::bruker_import::describe_experiments(&resolved.effective_root, &resolved.experiments);
    let Some(first) = resolved.experiments.first().cloned() else {
        if let Some(td) = resolved.temp_dir {
            let _ = std::fs::remove_dir_all(td);
        }
        return Err("no experiment found".into());
    };
    if confinement_root.is_some() && bruker_experiment_dir_contains_symlink(&first) {
        if let Some(td) = resolved.temp_dir {
            let _ = std::fs::remove_dir_all(td);
        }
        return Err(
            "PATH_TRAVERSAL: path escapes the OSI Vault or uses a symlink".to_owned(),
        );
    }
    let exp = match Bruker1D::read_fast(&first) {
        Ok(e) => e,
        Err(e) => {
            if let Some(td) = resolved.temp_dir {
                let _ = std::fs::remove_dir_all(td);
            }
            if confinement_root.is_some() {
                return Err(format!("Bruker 1D read failed: {e}"));
            }
            return Err(format!("Bruker 1D read failed ({}): {e}", first.display()));
        }
    };
    Ok(PreparedBrukerImport {
        first_path: first,
        exp,
        experiments,
        temp_dir: resolved.temp_dir,
    })
}

impl std::fmt::Debug for LoadedBrukerSession {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("LoadedBrukerSession")
            .field("name", &self.name)
            .field("points", &self.processed.real.len())
            .finish()
    }
}

/// Topology-keyed cache of RDKit molecular properties so pure geometry drags, rotations,
/// scheme styling, or alignment never re-invoke RDKit (`0 ms`).
#[derive(Debug, Clone)]
pub struct CachedRdkitProperties {
    pub topology_hash: [u8; 32],
    pub rdkit_ready: bool,
    pub smiles: String,
    pub formula: String,
    pub ciaaw_mw: f64,
    pub codata_exact_mass: f64,
    pub esi_m_plus_h: f64,
    pub esi_m_plus_na: f64,
    pub esi_m_minus_h: f64,
    pub inchi_key: String,
    pub cip_labels: Vec<String>,
    pub rdkit_sanitization_error: Option<String>,
}

fn strip_rdkit_error_prefix(raw: &str) -> &str {
    let mut s = raw.trim();
    loop {
        let next = s
            .strip_prefix("RDKit rejected structure:")
            .or_else(|| s.strip_prefix("libchem_rdkit Chemistry:"))
            .or_else(|| s.strip_prefix("libchem_rdkit Parse:"))
            .or_else(|| s.strip_prefix("molblock:"))
            .or_else(|| s.strip_prefix("sanitization:"))
            .or_else(|| s.strip_prefix("parse:"));
        match next {
            Some(rest) => s = rest.trim(),
            None => break,
        }
    }
    s
}

/// Extracts 0-indexed RDKit atom indices from sanitization error strings such as
/// `"Explicit valence for atom # 3 C, 5, is greater than permitted"` or
/// `"Can't kekulize mol.  Unkekulized atoms: 1 2 3"`.
fn parse_rdkit_atom_indices(msg: &str) -> Vec<usize> {
    let lower = msg.to_ascii_lowercase();
    let bytes = msg.as_bytes();
    let mut indices = Vec::new();
    let mut push_unique = |idx: usize| {
        if !indices.contains(&idx) {
            indices.push(idx);
        }
    };

    // Pattern 1: "atom # <N>" or "atom #<N>"
    let mut pos = 0;
    while let Some(rel) = lower[pos..].find("atom #") {
        let mut cur = pos + rel + "atom #".len();
        while cur < bytes.len() && bytes[cur].is_ascii_whitespace() {
            cur += 1;
        }
        let start = cur;
        while cur < bytes.len() && bytes[cur].is_ascii_digit() {
            cur += 1;
        }
        if cur > start
            && let Ok(idx) = msg[start..cur].parse::<usize>()
        {
            push_unique(idx);
        }
        pos = cur.max(pos + rel + 6);
    }

    // Pattern 2: "Unkekulized atoms: 1 2 3 ..."
    let mut pos = 0;
    while let Some(rel) = lower[pos..].find("unkekulized atoms:") {
        let mut cur = pos + rel + "unkekulized atoms:".len();
        loop {
            while cur < bytes.len() && matches!(bytes[cur], b' ' | b'\t' | b',') {
                cur += 1;
            }
            let start = cur;
            while cur < bytes.len() && bytes[cur].is_ascii_digit() {
                cur += 1;
            }
            if cur > start {
                if let Ok(idx) = msg[start..cur].parse::<usize>() {
                    push_unique(idx);
                }
            } else {
                break;
            }
        }
        pos = cur.max(pos + rel + 18);
    }

    // Pattern 3: "non-ring atom <N>" / "aromatic atom <N>"
    for pat in ["non-ring atom ", "aromatic atom "] {
        let mut pos = 0;
        while let Some(rel) = lower[pos..].find(pat) {
            let mut cur = pos + rel + pat.len();
            while cur < bytes.len() && bytes[cur].is_ascii_whitespace() {
                cur += 1;
            }
            let start = cur;
            while cur < bytes.len() && bytes[cur].is_ascii_digit() {
                cur += 1;
            }
            if cur > start
                && let Ok(idx) = msg[start..cur].parse::<usize>()
            {
                push_unique(idx);
            }
            pos = cur.max(pos + rel + pat.len());
        }
    }

    indices
}

/// Maps an RDKit molblock sanitization error message back onto real [`SceneAtom`] IDs and
/// scene-space coordinates `(x_pt, y_pt)`.
///
/// `draw_ops::write_molblock_v3000` writes V3000 atom `i + 1` for `flat.atoms[i]`, which RDKit
/// indexes as 0-indexed `atom # i` (`parse_molblock` keeps `removeHs = false` so atom indexing
/// stays 1:1 with the input molblock).
#[must_use]
pub fn parse_rdkit_sanitization_warnings(
    scene: &SceneGraph,
    raw_err: &str,
) -> Vec<StructureWarning> {
    let clean_msg = strip_rdkit_error_prefix(raw_err);
    if clean_msg.is_empty() {
        return Vec::new();
    }

    let flat_map = draw_ops::flat_to_scene_atom_map(scene);
    let rdkit_indices = parse_rdkit_atom_indices(clean_msg);

    let mut matched_atoms: Vec<&SceneAtom> = Vec::new();
    for idx in rdkit_indices {
        if let Some(&aid) = flat_map.get(idx)
            && let Some(atom) = scene.atom(aid)
            && !matched_atoms.iter().any(|a| a.id == atom.id)
        {
            matched_atoms.push(atom);
        }
    }

    let (x_pt, y_pt) = if !matched_atoms.is_empty() {
        let n = matched_atoms.len() as f64;
        let sx: f64 = matched_atoms.iter().map(|a| a.position.x).sum();
        let sy: f64 = matched_atoms.iter().map(|a| a.position.y).sum();
        (sx / n, sy / n)
    } else if let Some((min, max)) = scene.bounding_box() {
        ((min.x + max.x) * 0.5, (min.y + max.y) * 0.5)
    } else {
        (0.0, 0.0)
    };

    let atom_ids: Vec<String> = matched_atoms.iter().map(|a| a.id.to_string()).collect();
    let id = if atom_ids.is_empty() {
        "rdkit:sanitization".to_owned()
    } else {
        format!("rdkit:sanitization:{}", atom_ids.join(","))
    };

    let lower = clean_msg.to_ascii_lowercase();
    let title = if lower.contains("valence") && matched_atoms.len() == 1 {
        format!("Valence error on {}", matched_atoms[0].element)
    } else if lower.contains("kekuliz") {
        "Kekulization error".to_owned()
    } else if lower.contains("aromatic") {
        "Aromaticity error".to_owned()
    } else {
        "RDKit sanitization error".to_owned()
    };

    vec![StructureWarning {
        id,
        code: "RDKIT_SANITIZATION".to_owned(),
        severity: WarningSeverity::Error,
        category: WarningCategory::Sanitization,
        title,
        message: clean_msg.to_owned(),
        atom_ids,
        bond_ids: Vec::new(),
        x_pt,
        y_pt,
        can_auto_fix: false,
        fix_hint: None,
    }]
}

/// Runs fast pure-Rust `chem_model::lint_scene` live and merges any RDKit sanitization diagnostics
/// without emitting redundant duplicate valence errors on the same atom.
#[must_use]
pub fn build_lint_report(scene: &SceneGraph, rdkit_sanitization_error: Option<&str>) -> LintReport {
    let mut warnings = lint_scene(scene).warnings;

    if let Some(raw_err) = rdkit_sanitization_error {
        for rw in parse_rdkit_sanitization_warnings(scene, raw_err) {
            if rw.atom_ids.len() == 1 {
                let target_atom = &rw.atom_ids[0];
                if let Some(existing) = warnings.iter_mut().find(|w| {
                    w.category == WarningCategory::Valence
                        && w.severity == WarningSeverity::Error
                        && w.atom_ids.iter().any(|id| id == target_atom)
                }) {
                    if !existing.message.contains(&rw.message) {
                        existing.message = format!("{} (RDKit: {})", existing.message, rw.message);
                    }
                    continue;
                }
            }
            warnings.push(rw);
        }
    }

    LintReport::from_warnings(warnings)
}

fn bond_order_tag(order: BondOrder) -> u8 {
    match order {
        BondOrder::Single => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Quadruple => 4,
        BondOrder::Aromatic => 5,
    }
}

fn bond_stereo_tag(stereo: BondStereo) -> u8 {
    match stereo {
        BondStereo::None => 0,
        BondStereo::SolidWedge => 1,
        BondStereo::HashedWedge => 2,
        BondStereo::Bold => 3,
        BondStereo::Dashed => 4,
        BondStereo::Wavy => 5,
        BondStereo::FrontUndercut => 6,
    }
}

/// Quantized sign of `sin(angle(u -> v))` — invariant under translation, rotation, and uniform
/// scaling; flips sign on mirror reflection or crossing across collinearity.
fn cross_sign(ux: f64, uy: f64, vx: f64, vy: f64) -> i8 {
    let lu = ux.hypot(uy);
    let lv = vx.hypot(vy);
    let denom = lu * lv;
    if !denom.is_finite() || denom <= 1e-12 {
        return 0;
    }
    let sin_t = (ux * vy - uy * vx) / denom;
    if !sin_t.is_finite() || sin_t.abs() < 1e-4 {
        0
    } else if sin_t > 0.0 {
        1
    } else {
        -1
    }
}

/// Computes a deterministic SHA-256 hash over chemical topology AND rigid-transform-invariant 2D
/// stereochemical parity:
/// - atom elements, charges, radicals, isotopes, explicit_h, label overrides, superatoms (incl.
///   internal bond stereo), and bond endpoints/orders/stereo;
/// - canonical cyclic neighbor-ID order & pairwise cross signs around every atom with degree >= 3
///   incident to a stereo bond (catches mirror flips & substituent drags across chiral centers);
/// - double-bond substituent cross signs `sign(cross(v - u, nbr - u))` (catches `(E) <-> (Z)`
///   drag inversions).
///
/// Strictly invariant under translation, rotation, uniform scaling, and scheme styling (`0` RDKit
/// calls on pure rigid transforms or recoloring).
#[must_use]
pub fn scene_topology_hash(scene: &SceneGraph) -> [u8; 32] {
    let mut h = Sha256::new();
    h.update(b"bondsmith-topo-v2");
    h.update((scene.atoms.len() as u64).to_le_bytes());
    let mut pos_by_id: BTreeMap<AtomId, Point2D> = BTreeMap::new();
    for a in &scene.atoms {
        pos_by_id.insert(a.id, a.position);
        h.update(a.id.0.to_le_bytes());
        h.update((a.element.len() as u32).to_le_bytes());
        h.update(a.element.as_bytes());
        h.update([a.formal_charge as u8, a.radical_electrons, a.explicit_h]);
        h.update(a.isotope.unwrap_or(0).to_le_bytes());
        match &a.label_override {
            Some(lbl) => {
                h.update([1u8]);
                h.update((lbl.len() as u32).to_le_bytes());
                h.update(lbl.as_bytes());
            }
            None => h.update([0u8]),
        }
    }
    h.update((scene.bonds.len() as u64).to_le_bytes());
    let mut adj: BTreeMap<AtomId, Vec<(AtomId, BondStereo)>> = BTreeMap::new();
    for b in &scene.bonds {
        h.update(b.id.0.to_le_bytes());
        h.update(b.begin.0.to_le_bytes());
        h.update(b.end.0.to_le_bytes());
        h.update([bond_order_tag(b.order), bond_stereo_tag(b.stereo)]);
        adj.entry(b.begin).or_default().push((b.end, b.stereo));
        adj.entry(b.end).or_default().push((b.begin, b.stereo));
    }

    // (a) Rigid-transform-invariant 2D parity around every degree >= 3 atom incident to a stereo bond.
    h.update(b"stereo-centers");
    for a in &scene.atoms {
        let Some(nbrs) = adj.get(&a.id) else {
            continue;
        };
        if nbrs.len() < 3 || !nbrs.iter().any(|(_, st)| *st != BondStereo::None) {
            continue;
        }
        let mut with_angle: Vec<(AtomId, f64, f64, f64)> = nbrs
            .iter()
            .filter_map(|&(nid, _)| {
                let np = pos_by_id.get(&nid)?;
                let dx = np.x - a.position.x;
                let dy = np.y - a.position.y;
                Some((nid, dy.atan2(dx), dx, dy))
            })
            .collect();
        if with_angle.len() < 3 {
            continue;
        }
        with_angle.sort_by(|x, y| x.1.total_cmp(&y.1).then_with(|| x.0.0.cmp(&y.0.0)));
        // Rotate cyclic neighbor-ID sequence so the smallest neighbor ID comes first.
        if let Some((min_pos, _)) = with_angle
            .iter()
            .enumerate()
            .min_by_key(|(_, (nid, _, _, _))| nid.0)
        {
            with_angle.rotate_left(min_pos);
        }
        h.update(a.id.0.to_le_bytes());
        h.update((with_angle.len() as u32).to_le_bytes());
        for &(nid, _, _, _) in &with_angle {
            h.update(nid.0.to_le_bytes());
        }
        // Also hash pairwise cross signs in deterministic neighbor-ID order (catches 180° flips
        // on 3-neighbor stereocenters while staying 100% rigid-transform invariant).
        let mut by_id = with_angle;
        by_id.sort_by_key(|(nid, _, _, _)| nid.0);
        for i in 0..by_id.len() {
            for j in (i + 1)..by_id.len() {
                let s = cross_sign(by_id[i].2, by_id[i].3, by_id[j].2, by_id[j].3);
                h.update([s as u8]);
            }
        }
    }

    // (b) Rigid-transform-invariant (E)/(Z) parity for every double bond (u, v).
    h.update(b"double-bond-ez");
    for b in &scene.bonds {
        if b.order != BondOrder::Double {
            continue;
        }
        let (Some(pu), Some(pv)) = (pos_by_id.get(&b.begin), pos_by_id.get(&b.end)) else {
            continue;
        };
        let dux = pv.x - pu.x;
        let duy = pv.y - pu.y;
        h.update(b.id.0.to_le_bytes());
        for (side, center_id, other_id, p_center) in
            [(0u8, b.begin, b.end, *pu), (1u8, b.end, b.begin, *pv)]
        {
            let mut subs: Vec<AtomId> = adj
                .get(&center_id)
                .map(|list| {
                    list.iter()
                        .map(|(nid, _)| *nid)
                        .filter(|&nid| nid != other_id)
                        .collect()
                })
                .unwrap_or_default();
            subs.sort_by_key(|id| id.0);
            h.update([side]);
            h.update((subs.len() as u32).to_le_bytes());
            for nid in subs {
                if let Some(pn) = pos_by_id.get(&nid) {
                    let s = cross_sign(dux, duy, pn.x - p_center.x, pn.y - p_center.y);
                    h.update(nid.0.to_le_bytes());
                    h.update([s as u8]);
                }
            }
        }
    }

    // (c) Superatoms (including internal bond stereochemistry).
    h.update((scene.superatoms.len() as u64).to_le_bytes());
    for s in &scene.superatoms {
        h.update(s.id.0.to_le_bytes());
        h.update(s.attachment_atom.0.to_le_bytes());
        h.update([u8::from(s.collapsed)]);
        h.update((s.display_formula.len() as u32).to_le_bytes());
        h.update(s.display_formula.as_bytes());
        h.update(s.internal_subgraph.internal_attachment_atom.0.to_le_bytes());
        h.update((s.internal_subgraph.atoms.len() as u64).to_le_bytes());
        for ia in &s.internal_subgraph.atoms {
            h.update(ia.id.0.to_le_bytes());
            h.update((ia.element.len() as u32).to_le_bytes());
            h.update(ia.element.as_bytes());
            h.update([ia.formal_charge as u8, ia.radical_electrons, ia.explicit_h]);
            h.update(ia.isotope.unwrap_or(0).to_le_bytes());
        }
        h.update((s.internal_subgraph.bonds.len() as u64).to_le_bytes());
        for ib in &s.internal_subgraph.bonds {
            h.update(ib.id.0.to_le_bytes());
            h.update(ib.begin.0.to_le_bytes());
            h.update(ib.end.0.to_le_bytes());
            h.update([bond_order_tag(ib.order), bond_stereo_tag(ib.stereo)]);
        }
    }
    h.finalize().into()
}

/// Validates a standard 27-character IUPAC InChIKey (`XXXXXXXXXXXXXX-YYYYYYYYYY-Z`).
#[must_use]
pub fn is_valid_inchikey(raw: &str) -> bool {
    let b = raw.trim().as_bytes();
    b.len() == 27
        && b[14] == b'-'
        && b[25] == b'-'
        && b.iter()
            .enumerate()
            .all(|(i, &c)| i == 14 || i == 25 || c.is_ascii_uppercase())
}

pub struct EngineCore {
    styles: BTreeMap<String, JournalStyle>,
    fonts: Option<FontRegistry>,
    pub active_style_id: String,
    /// Optional on-canvas CIP stereodescriptor labels (`(R)`/`(S)`/`(E)`/`(Z)`), default `false`.
    pub show_cip_labels: bool,
    /// Optional on-canvas compact atom numbers (`1`, `2`, ...), default `false`.
    pub show_atom_numbers: bool,
    pub scene: SceneGraph,
    pub undo_stack: Vec<UndoEntry>,
    pub redo_stack: Vec<UndoEntry>,
    pub study_undo_stack: Vec<StudyUndoEntry>,
    pub study_redo_stack: Vec<StudyUndoEntry>,
    history_seq: u64,
    last_select_seq: u64,
    pub properties: CompoundPropertiesDto,
    pub cached_rdkit_props: Option<CachedRdkitProperties>,
    /// Counter of actual RDKit molblock property evaluations (used for perf/regression tests).
    pub rdkit_eval_count: u64,
    pub active_copy_profile: String,
    pub pipeline: Pipeline1D,
    /// Active compound's live Bruker 1D session (parked into `CompoundSlot` on compound switch).
    pub bruker: Option<LoadedBrukerSession>,
    /// Active compound's 1D NMR multiplets (persisted in `.chemz` & parked per compound).
    pub multiplets: Vec<MultipletRecord>,
    /// Active compound's manual 1D NMR peak picks (parked per compound & per spectrum).
    pub manual_peaks: Vec<ManualPeakDto>,
    /// Active compound's structure <-> NMR assignments (persisted in `.chemz` & parked per compound).
    pub assignments: Vec<AssignmentLink>,
    /// Fallback persisted spectrum record if a loaded `.chemz` had no embedded/reachable raw FID.
    pub persisted_spectrum: Option<SpectrumRecord>,
    /// Additional spectra on the active compound (`1H`, `13C`, `DEPT-135`, `19F`, `31P`, 2D, `LC-MS`).
    pub extra_spectra: Vec<CompoundSpectrumRecord>,
    /// When a non-1D spectrum (2D NMR or LC-MS) in `extra_spectra` is selected, holds its ID.
    pub active_extra_spectrum_id: Option<String>,
    /// Every compound of the open study. The ACTIVE slot's live state lives on `EngineCore`.
    pub slots: Vec<CompoundSlot>,
    pub active_slot: usize,
    /// Where `Save` (`⌘S`) writes without asking; `None` until the first Save As / Open.
    pub document_path: Option<PathBuf>,
    /// Unsaved-changes flag: set on any mutating edit/recipe/assignment, cleared on save/open/new.
    pub dirty: bool,
    /// Enables automatic throttled crash-recovery snapshots when mutations mark the study dirty.
    /// Disabled by default in `EngineCore::new()` so unit tests perform zero unintended disk I/O;
    /// enabled in `lib.rs::run()` for live desktop sessions.
    pub autosave_enabled: bool,
    /// When `true` (default for standalone `EngineCore` callers/tests), `mark_dirty()` may trigger
    /// a synchronous throttled autosave when `autosave_enabled` is `true`. Set to `false` in
    /// `lib.rs::run()` so live desktop autosave ZIP DEFLATE + `fsync` runs strictly off-lock via
    /// `commands::write_autosave_snapshot`.
    pub sync_autosave_on_dirty: bool,
    /// `true` on startup when an unrecovered `autosave.chemz` exists on disk. While `true`,
    /// automatic/manual autosave writes, clean saves, and clean exit MUST NOT overwrite or
    /// delete the crashed recovery file; cleared ONLY on explicit restore or discard.
    pub recovery_pending: bool,
    /// Minimum interval in seconds between automatic throttled crash-recovery writes.
    pub autosave_throttle_secs: u64,
    /// Optional override recovery directory for automatic throttled snapshots (used by tests).
    pub autosave_dir_override: Option<PathBuf>,
    /// Timestamp of the last automatic throttled crash-recovery snapshot attempt.
    last_autosave_at: Option<Instant>,
    /// Monotonic generation bumped on `mark_dirty`, `commit_staged_autosave`, save, open, clean,
    /// restore, and discard so a stale off-lock autosave snapshot can never overwrite newer edits
    /// or resurrect `autosave.chemz` after a clean save or open.
    autosave_epoch: u64,
    /// In-app canvas clipboard fragment (fresh ids are assigned on every paste; survives compound switches).
    pub canvas_clipboard: Option<SceneGraph>,
    /// SHA-256 of the `SceneGraph` JSON bytes written by our own last `clipboard_copy` vector copy,
    /// used so `draw_smart_paste` prefers freshly copied external OS clipboard payloads instead of
    /// letting a stale in-app `canvas_clipboard` shadow them.
    pub last_os_copy_scene_hash: Option<[u8; 32]>,
    /// Unified v0.5–v1.2 session state (2D NMR, `.mzML`, 3D conformers) sharing the same
    /// `Arc<Mutex<V05SessionInner>>` across `EngineCore` and desktop `V05SessionState`.
    pub v05: crate::v05_engine::V05SessionState,
    /// Lock-free-from-engine-mutex read-only viewport snapshot slots (`BSDS`, `NMR1`, `NMR2`).
    pub snapshots: Arc<crate::snapshots::ViewportSnapshots>,
}

/// One compound of a multi-compound study (owns its own structure, NMR, multiplets, assignments, and RDKit cache).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CompoundSlot {
    pub id: String,
    pub label: String,
    pub scene: SceneGraph,
    #[serde(skip)]
    pub undo: Vec<UndoEntry>,
    #[serde(skip)]
    pub redo: Vec<UndoEntry>,
    #[serde(skip)]
    pub bruker: Option<LoadedBrukerSession>,
    #[serde(default)]
    pub multiplets: Vec<MultipletRecord>,
    #[serde(default)]
    pub manual_peaks: Vec<ManualPeakDto>,
    #[serde(default)]
    pub assignments: Vec<AssignmentLink>,
    #[serde(skip)]
    pub cached_rdkit_props: Option<CachedRdkitProperties>,
    #[serde(default)]
    pub persisted_spectrum: Option<SpectrumRecord>,
    #[serde(default)]
    pub extra_spectra: Vec<CompoundSpectrumRecord>,
    #[serde(default)]
    pub active_extra_spectrum_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub characterization: Option<chem_model::study::CharacterizationRecord>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub salt_forms: Vec<chem_model::study::SaltForm>,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub spectrum_views: BTreeMap<String, chem_model::study::SpectrumViewState>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CompoundSummaryDto {
    pub id: String,
    pub label: String,
    pub formula: String,
    pub atoms: usize,
    pub active: bool,
    #[serde(default)]
    pub smiles: Option<String>,
}

/// Full study snapshot for the Study drawer / title bar after any study-level change.
#[derive(Debug, Clone, Serialize)]
pub struct StudyStateDto {
    pub document_name: String,
    pub document_path: Option<String>,
    pub active_id: String,
    pub compounds: Vec<CompoundSummaryDto>,
    pub properties: CompoundPropertiesDto,
    pub spectra: Option<SpectraLoadedDto>,
    pub dirty: bool,
    pub message: String,
}

impl std::fmt::Debug for EngineCore {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("EngineCore")
            .field("active_style_id", &self.active_style_id)
            .field("atoms", &self.scene.atoms.len())
            .field("bonds", &self.scene.bonds.len())
            .field("has_bruker", &self.bruker.is_some())
            .finish()
    }
}

/// Discovers repository root when running from workspace crates or built binary.
pub fn discover_repo_root() -> Option<PathBuf> {
    if cfg!(target_arch = "wasm32") {
        return None; // no disk; also keeps the build folder's name out of the published .wasm
    }
    let manifest_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    for ancestor in manifest_dir.ancestors() {
        if ancestor.join("styles").is_dir() {
            return Some(ancestor.to_path_buf());
        }
    }
    let cwd = std::env::current_dir().ok()?;
    for ancestor in cwd.ancestors() {
        if ancestor.join("styles").is_dir() && ancestor.join("assets/fonts").is_dir() {
            return Some(ancestor.to_path_buf());
        }
    }
    None
}

fn discover_bundled_subdir(rel_subpath: &str) -> Option<PathBuf> {
    if let Ok(exe) = std::env::current_exe() {
        let exe = exe.canonicalize().unwrap_or(exe);
        if let Some(exe_dir) = exe.parent() {
            for prefix in [
                "../Resources",
                ".",
                "../lib/BondSmith",
                "../share/bondsmith",
                "../lib/bondsmith",
            ] {
                let candidate = exe_dir.join(prefix).join(rel_subpath);
                if candidate.is_dir() {
                    return Some(candidate);
                }
            }
        }
    }
    if let Some(appdir) = std::env::var_os("APPDIR") {
        let candidate = PathBuf::from(appdir)
            .join("usr")
            .join("lib")
            .join("BondSmith")
            .join(rel_subpath);
        if candidate.is_dir() {
            return Some(candidate);
        }
    }
    None
}

pub fn load_canonical_styles() -> BTreeMap<String, JournalStyle> {
    if let Some(bundled) = discover_bundled_subdir("styles")
        && let Ok(styles) = load_styles_dir(&bundled)
        && !styles.is_empty()
    {
        return styles;
    }
    if let Some(root) = discover_repo_root()
        && let Ok(styles) = load_styles_dir(&root.join("styles"))
        && !styles.is_empty()
    {
        return styles;
    }
    // Embedded fallback matching styles/*.toml if launched from an arbitrary bundle directory
    let embedded: [(&str, &str); 5] = [
        (
            "acs_journal_14_4pt.toml",
            include_str!("../../../styles/acs_journal_14_4pt.toml"),
        ),
        (
            "rsc_journal_12_2pt.toml",
            include_str!("../../../styles/rsc_journal_12_2pt.toml"),
        ),
        (
            "wiley_angewandte.toml",
            include_str!("../../../styles/wiley_angewandte.toml"),
        ),
        (
            "nature_research.toml",
            include_str!("../../../styles/nature_research.toml"),
        ),
        (
            "slide_16_9_hd.toml",
            include_str!("../../../styles/slide_16_9_hd.toml"),
        ),
    ];
    let mut map = BTreeMap::new();
    for (name, toml_src) in embedded {
        if let Ok(style) = JournalStyle::from_toml_str(name, toml_src) {
            map.insert(style.id.clone(), style);
        }
    }
    map
}

/// Pure-Rust default acetylsalicylic acid `SceneGraph` (zero RDKit latency at startup).
///
/// Scene coordinates are molfile Y-up. The carboxylic acid (C3) and the acetate ester oxygen (C2)
/// sit on ADJACENT ring carbons (ortho, 2-acetoxybenzoic acid); verified against RDKit's InChIKey
/// `BSYNRYMUTXBXSQ-UHFFFAOYSA-N` in `default_scene_is_true_ortho_aspirin`.
pub fn build_default_aspirin_scene(style: &JournalStyle) -> SceneGraph {
    let r = style.geometry.fixed_bond_length_pt;
    let dx = r * (30.0_f64.to_radians().cos());
    let dy = r * 0.5;

    let mut g = SceneGraph::new(&style.id);

    let atoms = [
        (1, "C", 0.0, -r, 1),
        (2, "C", dx, -dy, 0),
        (3, "C", dx, dy, 0),
        (4, "C", 0.0, r, 1),
        (5, "C", -dx, dy, 1),
        (6, "C", -dx, -dy, 1),
        // -COOH on C3
        (7, "C", 2.0 * dx, r, 0),
        (8, "O", 2.0 * dx, 2.0 * r, 0),
        (9, "O", 3.0 * dx, dy, 1),
        // -O-C(=O)-CH3 on C2 (ortho)
        (10, "O", 2.0 * dx, -r, 0),
        (11, "C", 2.0 * dx, -2.0 * r, 0),
        (12, "O", dx, -2.0 * r - dy, 0),
        (13, "C", 3.0 * dx, -2.0 * r - dy, 3),
    ];
    for (id, el, x, y, ih) in atoms {
        let mut a = SceneAtom::new(AtomId(id), el, x, y);
        a.implicit_h = ih;
        g.atoms.push(a);
    }

    let bonds = [
        (1, 1, 2, BondOrder::Double),
        (2, 2, 3, BondOrder::Single),
        (3, 3, 4, BondOrder::Double),
        (4, 4, 5, BondOrder::Single),
        (5, 5, 6, BondOrder::Double),
        (6, 6, 1, BondOrder::Single),
        (7, 3, 7, BondOrder::Single),
        (8, 7, 8, BondOrder::Double),
        (9, 7, 9, BondOrder::Single),
        (10, 2, 10, BondOrder::Single),
        (11, 10, 11, BondOrder::Single),
        (12, 11, 12, BondOrder::Double),
        (13, 11, 13, BondOrder::Single),
    ];
    for (bid, b, e, order) in bonds {
        g.bonds
            .push(SceneBond::new(BondId(bid), AtomId(b), AtomId(e), order));
    }

    g
}

impl EngineCore {
    pub fn new() -> Self {
        let styles = load_canonical_styles();
        let active_style_id = "acs_journal_14_4pt".to_owned();
        let style = styles
            .get(&active_style_id)
            .cloned()
            .expect("canonical acs_journal_14_4pt style must exist");
        let scene = build_default_aspirin_scene(&style);

        let initial_warnings = lint_scene(&scene).warnings;
        let properties = CompoundPropertiesDto {
            compound_id: "cmpd_001".into(),
            label: "Acetylsalicylic Acid (1a)".into(),
            smiles: "CC(=O)Oc1ccccc1C(=O)O".into(),
            formula: "C9H8O4".into(),
            ciaaw_mw: 180.159,
            codata_exact_mass: 180.0422587,
            esi_m_plus_h: 181.0495351,
            esi_m_plus_na: 203.0314798,
            esi_m_minus_h: 179.0349823,
            inchi_key: "BSYNRYMUTXBXSQ-UHFFFAOYSA-N".into(),
            cip_labels: Vec::new(),
            active_style_id: active_style_id.clone(),
            rdkit_ready: chem_rdkit_bridge::is_loaded(),
            warnings: initial_warnings,
        };

        let snapshots = Arc::new(crate::snapshots::ViewportSnapshots::new());
        let v05 = crate::v05_engine::V05SessionState::with_snapshots(Arc::clone(&snapshots));

        Self {
            styles,
            fonts: None,
            active_style_id,
            show_cip_labels: false,
            show_atom_numbers: false,
            scene,
            undo_stack: Vec::new(),
            redo_stack: Vec::new(),
            study_undo_stack: Vec::new(),
            study_redo_stack: Vec::new(),
            history_seq: 0,
            last_select_seq: 0,
            properties,
            cached_rdkit_props: None,
            rdkit_eval_count: 0,
            active_copy_profile: "universal_mac_pdf14".into(),
            pipeline: Pipeline1D::new(),
            bruker: None,
            multiplets: Vec::new(),
            manual_peaks: Vec::new(),
            assignments: Vec::new(),
            persisted_spectrum: None,
            extra_spectra: Vec::new(),
            active_extra_spectrum_id: None,
            slots: vec![CompoundSlot {
                id: "cmpd_001".into(),
                label: "Acetylsalicylic Acid (1a)".into(),
                scene: SceneGraph::new("acs_journal_14_4pt"),
                undo: Vec::new(),
                redo: Vec::new(),
                bruker: None,
                multiplets: Vec::new(),
                manual_peaks: Vec::new(),
                assignments: Vec::new(),
                cached_rdkit_props: None,
                persisted_spectrum: None,
                extra_spectra: Vec::new(),
                active_extra_spectrum_id: None,
                characterization: None,
                salt_forms: Vec::new(),
                spectrum_views: BTreeMap::new(),
            }],
            active_slot: 0,
            document_path: None,
            dirty: false,
            autosave_enabled: false,
            sync_autosave_on_dirty: true,
            recovery_pending: false,
            autosave_throttle_secs: 15,
            autosave_dir_override: None,
            last_autosave_at: None,
            autosave_epoch: 0,
            canvas_clipboard: None,
            last_os_copy_scene_hash: None,
            v05,
            snapshots,
        }
    }

    /// Enables or disables automatic throttled crash-recovery snapshots on study mutations.
    pub fn set_autosave_enabled(&mut self, enabled: bool) {
        self.autosave_enabled = enabled;
    }

    /// Controls whether `mark_dirty()` triggers synchronous throttled autosave snapshots under
    /// `EngineCore` lock. Live desktop sessions set this to `false` so all ZIP DEFLATE + `fsync`
    /// runs off-lock via `commands::write_autosave_snapshot`.
    pub fn set_sync_autosave_on_dirty(&mut self, enabled: bool) {
        self.sync_autosave_on_dirty = enabled;
    }

    /// Marks whether an unacknowledged crash-recovery snapshot is pending user Restore/Discard.
    pub fn set_recovery_pending(&mut self, pending: bool) {
        self.recovery_pending = pending;
    }

    /// Returns `true` when an unacknowledged crash-recovery snapshot is still pending.
    #[must_use]
    pub const fn is_recovery_pending(&self) -> bool {
        self.recovery_pending
    }

    /// Marks the study dirty, advances `autosave_epoch` so any in-flight older off-lock staged
    /// snapshot is rejected on commit, and (when `sync_autosave_on_dirty` is `true`) optionally
    /// writes a synchronous throttled crash-recovery snapshot.
    pub(crate) fn mark_dirty(&mut self) {
        self.invalidate_bsds_snapshot();
        self.sync_nmr1_snapshot();
        self.dirty = true;
        self.autosave_epoch = self.autosave_epoch.wrapping_add(1);
        if self.sync_autosave_on_dirty {
            self.maybe_write_throttled_autosave();
        }
    }

    /// Writes a crash-recovery snapshot if `autosave_enabled` is `true`, the study is dirty,
    /// no prior crash recovery is pending user action, and at least `autosave_throttle_secs`
    /// have elapsed since the previous automatic snapshot attempt.
    /// Returns `true` when a snapshot was written.
    pub fn maybe_write_throttled_autosave(&mut self) -> bool {
        if !self.autosave_enabled || !self.dirty || self.recovery_pending {
            return false;
        }
        let throttle = std::time::Duration::from_secs(self.autosave_throttle_secs);
        if let Some(last) = self.last_autosave_at
            && last.elapsed() < throttle
        {
            return false;
        }
        let res = match self.autosave_dir_override.clone() {
            Some(dir) => self.write_autosave_snapshot_in(&dir),
            None => self.write_autosave_snapshot(),
        };
        // Always update timestamp on both Ok and Err so disk-full / unwritable recovery dirs
        // back off for `autosave_throttle_secs` instead of retrying on every edit.
        self.last_autosave_at = Some(Instant::now());
        matches!(res, Ok(info) if info.has_recovery)
    }

    /// Records the `SceneGraph` JSON bytes just written to the OS clipboard by `clipboard_copy`
    /// and clears any stale `canvas_clipboard` (a subsequent `scheme_copy_selection` for the
    /// same `⌘C` immediately repopulates `canvas_clipboard` for the selected subset).
    pub fn record_os_vector_copy(&mut self, scene_json: &[u8]) {
        self.canvas_clipboard = None;
        self.last_os_copy_scene_hash = Some(sha256_bytes(scene_json));
    }

    /// Clears in-app clipboard tracking after writing plain text (SMILES / InChIKey / experimental)
    /// to the OS clipboard so a subsequent `⌘V` reads the fresh OS clipboard text.
    pub fn record_os_text_copy(&mut self) {
        self.canvas_clipboard = None;
        self.last_os_copy_scene_hash = None;
    }

    /// Drops all active and parked Bruker sessions so their RAII temp directories are cleaned up
    /// immediately on app exit.
    pub fn cleanup_bruker_temp_dirs(&mut self) {
        self.bruker = None;
        self.sync_nmr1_snapshot();
        for rec in &mut self.extra_spectra {
            rec.live_1d = None;
        }
        for slot in &mut self.slots {
            slot.bruker = None;
            for rec in &mut slot.extra_spectra {
                rec.live_1d = None;
            }
        }
        self.study_undo_stack.clear();
        self.study_redo_stack.clear();
        self.last_select_seq = 0;
    }

    /// Returns the active [`LayoutOptions`] passed into `chem_layout::compile_scene*`.
    /// Defaults (`show_cip_labels = false`, `show_atom_numbers = false`) match
    /// `LayoutOptions::default()` bit-for-bit.
    #[must_use]
    pub fn layout_options(&self) -> LayoutOptions {
        LayoutOptions {
            show_cip_labels: self.show_cip_labels,
            show_atom_numbers: self.show_atom_numbers,
            ..LayoutOptions::default()
        }
    }

    /// Returns the current `(show_cip_labels, show_atom_numbers)` toggle values.
    #[must_use]
    pub const fn get_layout_annotation_options(&self) -> (bool, bool) {
        (self.show_cip_labels, self.show_atom_numbers)
    }

    /// Updates on-canvas stereochemical CIP label and atom-numbering display toggles.
    pub fn set_layout_annotation_options(
        &mut self,
        show_cip: bool,
        show_atom_numbers: bool,
    ) -> LayoutAnnotationOptionsReceipt {
        let started = Instant::now();
        self.show_cip_labels = show_cip;
        self.show_atom_numbers = show_atom_numbers;
        self.invalidate_bsds_snapshot();
        if show_cip && chem_rdkit_bridge::is_loaded() {
            let needs_rdkit_refresh = match &self.cached_rdkit_props {
                Some(c) => !c.rdkit_ready || c.topology_hash != scene_topology_hash(&self.scene),
                None => {
                    self.properties.cip_labels.is_empty()
                        && self.scene.atoms.iter().all(|a| a.cip.is_none())
                        && self.scene.bonds.iter().all(|b| b.cip.is_none())
                }
            };
            if needs_rdkit_refresh {
                self.refresh_properties(false);
            }
        }
        LayoutAnnotationOptionsReceipt {
            ok: true,
            message: format!(
                "Updated layout annotations (CIP: {}, Atom numbers: {})",
                if show_cip { "on" } else { "off" },
                if show_atom_numbers { "on" } else { "off" }
            ),
            elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
            show_cip_labels: show_cip,
            show_atom_numbers,
        }
    }

    /// Builds a compile-ready copy of `self.scene`. When both annotation toggles are `false`
    /// (default), returns an untouched clone so default renders stay bit-identical. When enabled,
    /// hydrates missing `atom_number` (`1..=N`) or RDKit CIP stereodescriptors on the compile
    /// clone without mutating `self.scene` or dirtying the study.
    fn scene_for_compile(&self) -> SceneGraph {
        let mut scene = self.scene.clone();
        if !self.show_cip_labels && !self.show_atom_numbers {
            return scene;
        }
        if self.show_atom_numbers && scene.atoms.iter().all(|a| a.atom_number.is_none()) {
            let mut next_num = 1usize;
            for atom in &mut scene.atoms {
                if atom.element.trim() == "*" {
                    continue;
                }
                atom.atom_number = Some(next_num.to_string());
                next_num += 1;
            }
        }
        if self.show_cip_labels {
            let rdkit_authoritative = self.cached_rdkit_props.as_ref().is_some_and(|c| {
                c.rdkit_ready && c.topology_hash == scene_topology_hash(&self.scene)
            });
            let should_hydrate = if rdkit_authoritative {
                for atom in &mut scene.atoms {
                    atom.cip = None;
                }
                for bond in &mut scene.bonds {
                    bond.cip = None;
                }
                true
            } else {
                scene.atoms.iter().all(|a| a.cip.is_none())
                    && scene.bonds.iter().all(|b| b.cip.is_none())
            };
            if should_hydrate && !self.properties.cip_labels.is_empty() {
                let flat_map = draw_ops::flat_to_scene_atom_map(&scene);
                for entry in &self.properties.cip_labels {
                    let Some((lhs, lbl)) = entry.split_once('=') else {
                        continue;
                    };
                    let Some((kind, idx_str)) = lhs.split_once('#') else {
                        continue;
                    };
                    let Ok(idx) = idx_str.trim().parse::<usize>() else {
                        continue;
                    };
                    let clean_lbl = lbl.trim();
                    if clean_lbl.is_empty() {
                        continue;
                    }
                    if kind.eq_ignore_ascii_case("Atom") {
                        if let Some(&aid) = flat_map.get(idx)
                            && let Some(atom) = scene.atoms.iter_mut().find(|a| a.id == aid)
                            && atom.element.trim() != "*"
                        {
                            atom.cip = Some(clean_lbl.to_owned());
                        }
                    } else if kind.eq_ignore_ascii_case("Bond")
                        && let Some(bond) = scene.bonds.get_mut(idx)
                    {
                        bond.cip = Some(clean_lbl.to_owned());
                    }
                }
            }
        }
        scene
    }

    fn sync_active_style_from_scene(&mut self) {
        if self.styles.contains_key(&self.scene.style_id) {
            self.active_style_id = self.scene.style_id.clone();
        }
        self.properties.active_style_id = self.active_style_id.clone();
    }

    fn fonts_mut(&mut self) -> &mut FontRegistry {
        self.fonts.get_or_insert_with(FontRegistry::new)
    }

    pub fn active_style(&self) -> JournalStyle {
        self.styles
            .get(&self.active_style_id)
            .or_else(|| self.styles.values().next())
            .cloned()
            .expect("at least one canonical style must be loaded")
    }

    /// Compiles current `SceneGraph` via outline-free `chem_layout::compile_scene_interactive`
    /// (~4x faster interactive preview, skipping `swash` glyph outline tessellation) and encodes
    /// exact `BSDS` bytes. Full `compile_scene` remains used for PDF/SVG/PNG exports.
    pub fn encode_active_scene_bsds(
        &mut self,
        style_override: Option<&str>,
    ) -> Result<Vec<u8>, String> {
        let style = style_override
            .and_then(|sid| self.styles.get(sid).cloned())
            .unwrap_or_else(|| self.active_style());
        let scene = self.scene_for_compile();
        let opts = self.layout_options();
        let display = compile_scene_interactive(&scene, &style, self.fonts_mut(), opts)
            .map_err(|e| format!("layout compile failed: {e}"))?;
        let bytes = encode_bsds_binary(&display);
        self.snapshots.publish_bsds(
            style.id.clone(),
            self.show_cip_labels,
            self.show_atom_numbers,
            bytes.clone(),
        );
        Ok(bytes)
    }

    /// Returns the explicit runtime capabilities matrix (honoring `BONDSMITH_ZERO_EGRESS=1`).
    #[must_use]
    pub fn get_runtime_capabilities(&self) -> crate::capabilities::RuntimeCapabilities {
        crate::capabilities::RuntimeCapabilities::detect(chem_rdkit_bridge::is_loaded())
    }

    /// Updates persisted physical/analytical characterization metadata (`CharacterizationRecord`)
    /// on the specified compound (or active compound when `compound_id` is `None`).
    pub fn set_compound_characterization(
        &mut self,
        compound_id: Option<&str>,
        record: chem_model::study::CharacterizationRecord,
    ) -> Result<StudyStateDto, String> {
        let idx = match compound_id.map(str::trim).filter(|s| !s.is_empty()) {
            Some(cid) => self
                .slots
                .iter()
                .position(|s| s.id == cid)
                .ok_or_else(|| format!("compound `{cid}` not found"))?,
            None => self.active_slot,
        };
        self.slots[idx].characterization = Some(record);
        self.mark_dirty();
        Ok(self.study_state("Updated compound characterization record"))
    }

    /// Updates persisted per-spectrum WYSIWYG view state (`SpectrumViewState`) for the active
    /// compound's active (or named) spectrum.
    pub fn set_spectrum_view_state(
        &mut self,
        spectrum_id: Option<&str>,
        view: chem_model::study::SpectrumViewState,
    ) -> Result<ActionReceipt, String> {
        let started = Instant::now();
        let sid = spectrum_id
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_owned)
            .or_else(|| self.bruker.as_ref().map(|b| b.spectrum_id.clone()))
            .unwrap_or_else(|| "default_1d".to_owned());
        self.slots[self.active_slot]
            .spectrum_views
            .insert(sid.clone(), view);
        self.mark_dirty();
        Ok(ActionReceipt {
            ok: true,
            message: format!("Saved spectrum view state for `{sid}`"),
            elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
        })
    }

    /// Returns a cloned handle to the lock-free-from-engine-mutex viewport snapshot slots.
    #[must_use]
    pub fn viewport_snapshots(&self) -> Arc<crate::snapshots::ViewportSnapshots> {
        Arc::clone(&self.snapshots)
    }

    /// Returns a cloned handle to the unified [`crate::v05_engine::V05SessionState`] sharing
    /// the exact same inner session and viewport snapshot slots.
    #[must_use]
    pub fn v05_session(&self) -> crate::v05_engine::V05SessionState {
        self.v05.clone()
    }

    /// Synchronizes the read-only `NMR1` viewport snapshot with `self.bruker`.
    pub fn sync_nmr1_snapshot(&self) {
        if let Some(ref b) = self.bruker {
            self.snapshots.publish_nmr1(Arc::new(b.processed.clone()));
        } else {
            self.snapshots.clear_nmr1();
        }
    }

    /// Invalidates the cached `BSDS` snapshot so the next render compiles fresh geometry.
    pub fn invalidate_bsds_snapshot(&self) {
        self.snapshots.invalidate_bsds();
    }

    /// Switches active journal style sheet and rescales coordinates to exact target bond length.
    /// Pushes one undo snapshot so `⌘Z` cleanly restores coordinates AND style id together.
    pub fn set_style(&mut self, style_id: &str) -> Result<ActionReceipt, String> {
        let started = Instant::now();
        let new_style = self
            .styles
            .get(style_id)
            .cloned()
            .ok_or_else(|| format!("unknown style id `{style_id}`"))?;

        if style_id == self.active_style_id && self.scene.style_id == new_style.id {
            self.properties.active_style_id = new_style.id.clone();
            return Ok(ActionReceipt {
                ok: true,
                message: format!(
                    "Already using {} (L = {:.1} pt)",
                    new_style.name, new_style.geometry.fixed_bond_length_pt
                ),
                elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
            });
        }

        self.push_undo();
        if let Some(cur_med) = median_bond_length_pt(&self.scene)
            && cur_med > 1e-4
        {
            let scale = new_style.geometry.fixed_bond_length_pt / cur_med;
            scheme_ops::scale_scene(&mut self.scene, scale);
        }
        self.scene.style_id = new_style.id.clone();
        self.active_style_id = new_style.id.clone();
        self.properties.active_style_id = new_style.id.clone();
        self.mark_dirty();

        Ok(ActionReceipt {
            ok: true,
            message: format!(
                "Applied {} (L = {:.1} pt)",
                new_style.name, new_style.geometry.fixed_bond_length_pt
            ),
            elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
        })
    }

    /// Parses any SMILES via lazy-loaded `libchem_rdkit` -> CoordGen 2D -> `SceneGraph` + exact
    /// properties, gracefully falling back to pure-Rust `chem_model::naming` when RDKit is unavailable.
    pub fn load_smiles(&mut self, smiles: &str) -> Result<CompoundPropertiesDto, String> {
        let clean = smiles.trim();
        if clean.is_empty() {
            return Err("SMILES input is empty".into());
        }
        let Ok(bridge) = chem_rdkit_bridge::bridge() else {
            let (next_scene, _note) =
                crate::v04_dto::scene_without_rdkit(clean, &self.active_style_id, self.bond_len())?;
            self.push_undo();
            self.scene = next_scene;
            self.prune_stale_assignments();
            self.refresh_properties(false);
            self.mark_dirty();
            return Ok(self.properties.clone());
        };
        let mol = bridge
            .from_smiles(clean)
            .map_err(|e| format!("RDKit SMILES parse failed: {e}"))?;
        let props = mol
            .properties()
            .map_err(|e| format!("property calculation failed: {e}"))?;

        let style = self.active_style();
        let next_scene = scene_from_molecule_2d(&mol, &style);
        self.push_undo();
        self.scene = next_scene;
        self.prune_stale_assignments();

        let cip_labels: Vec<String> = props
            .cip
            .iter()
            .map(|c| {
                let lbl: String = c.label.clone().into();
                format!("{:?}#{}={lbl}", c.kind, c.index)
            })
            .collect();

        let (m_plus_h, m_plus_na, m_minus_h) = if let Some(ref add) = props.adducts {
            (add.m_plus_h, add.m_plus_na, add.m_minus_h)
        } else {
            (
                props.monoisotopic_mass + 1.007276466621,
                props.monoisotopic_mass + 22.989218,
                props.monoisotopic_mass - 1.007276466621,
            )
        };

        let warnings = lint_scene(&self.scene).warnings;
        let dto = CompoundPropertiesDto {
            compound_id: self.properties.compound_id.clone(),
            label: self.properties.label.clone(),
            smiles: props.canonical_smiles,
            formula: props.hill_formula,
            ciaaw_mw: props.average_mw,
            codata_exact_mass: props.monoisotopic_mass,
            esi_m_plus_h: m_plus_h,
            esi_m_plus_na: m_plus_na,
            esi_m_minus_h: m_minus_h,
            inchi_key: props.inchikey.unwrap_or_else(|| "N/A".into()),
            cip_labels,
            active_style_id: self.active_style_id.clone(),
            rdkit_ready: true,
            warnings,
        };
        self.cached_rdkit_props = Some(CachedRdkitProperties {
            topology_hash: scene_topology_hash(&self.scene),
            rdkit_ready: true,
            smiles: dto.smiles.clone(),
            formula: dto.formula.clone(),
            ciaaw_mw: dto.ciaaw_mw,
            codata_exact_mass: dto.codata_exact_mass,
            esi_m_plus_h: dto.esi_m_plus_h,
            esi_m_plus_na: dto.esi_m_plus_na,
            esi_m_minus_h: dto.esi_m_minus_h,
            inchi_key: dto.inchi_key.clone(),
            cip_labels: dto.cip_labels.clone(),
            rdkit_sanitization_error: None,
        });
        self.properties = dto.clone();
        self.mark_dirty();
        Ok(dto)
    }

    fn next_history_seq(&mut self) -> u64 {
        self.history_seq = self.history_seq.saturating_add(1);
        self.history_seq
    }

    fn clear_all_redo_stacks(&mut self) {
        self.redo_stack.clear();
        self.study_redo_stack.clear();
        for slot in &mut self.slots {
            slot.redo.clear();
        }
    }

    fn push_undo(&mut self) {
        let seq = self.next_history_seq();
        self.undo_stack.push(UndoEntry::Scene {
            seq,
            scene: Box::new(self.scene.clone()),
        });
        if self.undo_stack.len() > 64 {
            self.undo_stack.remove(0);
        }
        self.clear_all_redo_stacks();
    }

    fn capture_nmr_snapshot(
        &self,
        description: impl Into<String>,
        include_list: bool,
    ) -> NmrUndoSnapshot {
        let recipe_state = self.bruker.as_ref().map(|s| {
            (
                s.recipe.clone(),
                s.zf_factor,
                s.last_arpls_log10_lambda,
                s.manual_baseline_knots_ppm.clone(),
            )
        });
        let spectrum_list_state = include_list.then(|| NmrSpectrumListSnapshot {
            bruker: self.bruker.clone(),
            persisted_spectrum: self.persisted_spectrum.clone(),
            extra_spectra: self.extra_spectra.clone(),
            active_extra_spectrum_id: self.active_extra_spectrum_id.clone(),
        });
        NmrUndoSnapshot {
            description: description.into(),
            recipe_state,
            multiplets: self.multiplets.clone(),
            manual_peaks: self.manual_peaks.clone(),
            assignments: self.assignments.clone(),
            spectrum_list_state,
        }
    }

    fn push_nmr_undo(&mut self, description: impl Into<String>) {
        let seq = self.next_history_seq();
        let snapshot = self.capture_nmr_snapshot(description, false);
        self.undo_stack.push(UndoEntry::Nmr {
            seq,
            snapshot: Box::new(snapshot),
        });
        if self.undo_stack.len() > 64 {
            self.undo_stack.remove(0);
        }
        self.clear_all_redo_stacks();
    }

    fn push_nmr_list_undo(&mut self, description: impl Into<String>) {
        let seq = self.next_history_seq();
        let snapshot = self.capture_nmr_snapshot(description, true);
        self.undo_stack.push(UndoEntry::Nmr {
            seq,
            snapshot: Box::new(snapshot),
        });
        if self.undo_stack.len() > 64 {
            self.undo_stack.remove(0);
        }
        self.clear_all_redo_stacks();
    }

    fn capture_study_snapshot(&self, description: impl Into<String>) -> StudyUndoEntry {
        let mut slots = self.slots.clone();
        if let Some(active) = slots.get_mut(self.active_slot) {
            active.scene = self.scene.clone();
            active.undo = self.undo_stack.clone();
            active.redo = self.redo_stack.clone();
            active.label = self.properties.label.clone();
            active.bruker = self.bruker.clone();
            active.multiplets = self.multiplets.clone();
            active.manual_peaks = self.manual_peaks.clone();
            active.assignments = self.assignments.clone();
            active.cached_rdkit_props = self.cached_rdkit_props.clone();
            active.persisted_spectrum = self.persisted_spectrum.clone();
            active.extra_spectra = self.extra_spectra.clone();
            active.active_extra_spectrum_id = self.active_extra_spectrum_id.clone();
        }
        StudyUndoEntry {
            seq: self.history_seq,
            last_select_seq: self.last_select_seq,
            description: description.into(),
            slots,
            active_slot: self.active_slot,
            active_style_id: self.active_style_id.clone(),
        }
    }

    fn push_study_undo(&mut self, description: impl Into<String>) {
        let seq = self.next_history_seq();
        // Clear any forward redo timeline on active, study, and parked slots BEFORE snapshotting
        // so undoing this study step cannot resurrect obsolete compound redo entries.
        self.clear_all_redo_stacks();
        let mut entry = self.capture_study_snapshot(description);
        entry.seq = seq;
        self.study_undo_stack.push(entry);
        if self.study_undo_stack.len() > 64 {
            self.study_undo_stack.remove(0);
        }
    }

    fn restore_nmr_snapshot(&mut self, snap: NmrUndoSnapshot) -> Result<String, String> {
        let desc = snap.description;
        if let Some(list_state) = snap.spectrum_list_state {
            self.bruker = list_state.bruker;
            self.persisted_spectrum = list_state.persisted_spectrum;
            self.extra_spectra = list_state.extra_spectra;
            self.active_extra_spectrum_id = list_state.active_extra_spectrum_id;
        }
        if let Some((recipe, zf_factor, last_lam, knots)) = snap.recipe_state
            && let Some(session) = self.bruker.as_mut()
        {
            let mut processed =
                reprocess_session_with_knots(&mut self.pipeline, &session.exp, &recipe, &knots)?;
            if !matches!(recipe.baseline, BaselineMethod::None)
                && knots.len() < 2
                && processed.baseline.lambda > 0.0
            {
                session.last_arpls_log10_lambda = processed.baseline.lambda.log10().clamp(3.0, 9.0);
            } else {
                session.last_arpls_log10_lambda = last_lam;
            }
            if processed.pyramid.num_levels() == 0 && !processed.real.is_empty() {
                processed.pyramid = Arc::new(MinMaxPyramid::build(&processed.real));
            }
            session.recipe = recipe;
            session.zf_factor = zf_factor;
            session.manual_baseline_knots_ppm = knots;
            session.processed = processed;
        }
        self.multiplets = snap.multiplets;
        self.manual_peaks = snap.manual_peaks;
        self.assignments = snap.assignments;
        self.sync_nmr1_snapshot();
        Ok(desc)
    }

    fn restore_study_snapshot(&mut self, entry: StudyUndoEntry) -> String {
        let desc = entry.description;
        let idx = entry.active_slot.min(entry.slots.len().saturating_sub(1));
        self.slots = entry.slots;
        self.active_style_id = entry.active_style_id;
        self.last_select_seq = entry.last_select_seq;
        self.scene = SceneGraph::new(&self.active_style_id);
        self.undo_stack.clear();
        self.redo_stack.clear();
        self.bruker = None;
        self.multiplets.clear();
        self.manual_peaks.clear();
        self.assignments.clear();
        self.cached_rdkit_props = None;
        self.persisted_spectrum = None;
        self.extra_spectra.clear();
        self.active_extra_spectrum_id = None;
        self.activate(idx);
        desc
    }

    fn apply_history_step(
        &mut self,
        is_undo: bool,
        respect_select_boundary: bool,
    ) -> Result<EditReceipt, String> {
        let started = Instant::now();
        let comes_before = |a: u64, b: u64| if is_undo { a > b } else { a < b };

        let compound_top_seq = if is_undo {
            self.undo_stack.last().map(UndoEntry::seq)
        } else {
            self.redo_stack.last().map(UndoEntry::seq)
        };
        let study_top_seq = if is_undo {
            self.study_undo_stack.last().map(|e| e.seq)
        } else {
            self.study_redo_stack.last().map(|e| e.seq)
        };
        let parked_best: Option<(usize, u64)> = self
            .slots
            .iter()
            .enumerate()
            .filter(|(i, _)| *i != self.active_slot)
            .filter_map(|(i, slot)| {
                let top = if is_undo {
                    slot.undo.last().map(UndoEntry::seq)
                } else {
                    slot.redo.last().map(UndoEntry::seq)
                };
                top.map(|seq| (i, seq))
            })
            .reduce(|best, cand| if comes_before(cand.1, best.1) { cand } else { best });

        let parked_beats_study = match (parked_best, study_top_seq) {
            (Some((_, p_seq)), Some(s_seq)) => comes_before(p_seq, s_seq),
            _ => false,
        };

        let pick_study = match study_top_seq {
            Some(s_seq) => {
                (!respect_select_boundary || s_seq > self.last_select_seq)
                    && !parked_beats_study
                    && compound_top_seq.is_none_or(|c_seq| comes_before(s_seq, c_seq))
            }
            None => false,
        };

        if pick_study {
            let entry = if is_undo {
                self.study_undo_stack.pop()
            } else {
                self.study_redo_stack.pop()
            };
            let Some(entry) = entry else {
                let msg = if is_undo {
                    "Nothing to undo"
                } else {
                    "Nothing to redo"
                };
                return Ok(self.receipt(false, msg.into(), started));
            };
            let mut reverse = self.capture_study_snapshot(entry.description.clone());
            reverse.seq = entry.seq;
            let desc = self.restore_study_snapshot(entry);
            if is_undo {
                self.study_redo_stack.push(reverse);
            } else {
                self.study_undo_stack.push(reverse);
            }
            self.mark_dirty();
            let verb = if is_undo { "Undo" } else { "Redo" };
            return Ok(self.receipt(true, format!("{verb}: {desc}"), started));
        }

        // For global undo/redo (`!respect_select_boundary`), if a parked compound holds a
        // strictly newer undo or strictly earlier redo than the active compound (and the study
        // stack), switch active slot without advancing `last_select_seq` and apply that step first
        // so a study snapshot can never silently wipe newer edits on another compound.
        if !respect_select_boundary
            && let Some((parked_idx, parked_seq)) = parked_best
            && compound_top_seq.is_none_or(|c_seq| comes_before(parked_seq, c_seq))
        {
            self.park_active();
            self.activate(parked_idx);
        }

        let popped = if is_undo {
            self.undo_stack.pop()
        } else {
            self.redo_stack.pop()
        };
        let Some(entry) = popped else {
            let msg = if is_undo {
                "Nothing to undo"
            } else {
                "Nothing to redo"
            };
            return Ok(self.receipt(false, msg.into(), started));
        };

        match entry {
            UndoEntry::Scene { seq, scene } => {
                let current = std::mem::replace(&mut self.scene, *scene);
                let reverse = UndoEntry::Scene {
                    seq,
                    scene: Box::new(current),
                };
                if is_undo {
                    self.redo_stack.push(reverse);
                } else {
                    self.undo_stack.push(reverse);
                }
                self.sync_active_style_from_scene();
                self.refresh_properties(false);
                self.mark_dirty();
                let msg = if is_undo { "Undo" } else { "Redo" };
                Ok(self.receipt(true, msg.into(), started))
            }
            UndoEntry::Nmr { seq, snapshot } => {
                let include_list = snapshot.spectrum_list_state.is_some();
                let reverse = UndoEntry::Nmr {
                    seq,
                    snapshot: Box::new(
                        self.capture_nmr_snapshot(snapshot.description.clone(), include_list),
                    ),
                };
                let desc = self.restore_nmr_snapshot(*snapshot)?;
                if is_undo {
                    self.redo_stack.push(reverse);
                } else {
                    self.undo_stack.push(reverse);
                }
                self.mark_dirty();
                let verb = if is_undo { "Undo" } else { "Redo" };
                Ok(self.receipt(true, format!("{verb}: {desc}"), started))
            }
        }
    }

    /// Unified undo covering Draw edits, 1D NMR edits, and study-level compound
    /// delete/rename/reorder actions.
    pub fn undo(&mut self) -> Result<EditReceipt, String> {
        self.apply_history_step(true, false)
    }

    /// Unified redo covering Draw edits, 1D NMR edits, and study-level compound
    /// delete/rename/reorder actions.
    pub fn redo(&mut self) -> Result<EditReceipt, String> {
        self.apply_history_step(false, false)
    }

    /// Study-level undo returning full [`StudyStateDto`] so UI drawers, Draw canvas, and Spectra
    /// panels refresh together.
    pub fn undo_study(&mut self) -> Result<StudyStateDto, String> {
        let receipt = self.undo()?;
        Ok(self.study_state(receipt.message))
    }

    /// Study-level redo returning full [`StudyStateDto`].
    pub fn redo_study(&mut self) -> Result<StudyStateDto, String> {
        let receipt = self.redo()?;
        Ok(self.study_state(receipt.message))
    }

    fn bond_len(&self) -> f64 {
        self.active_style().geometry.fixed_bond_length_pt
    }

    fn receipt(&self, ok: bool, message: String, started: Instant) -> EditReceipt {
        EditReceipt {
            ok,
            message,
            elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
            atoms: self.scene.atoms.len(),
            bonds: self.scene.bonds.len(),
            properties: self.properties.clone(),
            created: SchemeSelection::default(),
        }
    }

    /// Validates `next`, pushes exactly ONE undo snapshot (skipping no-ops), swaps it in, and re-syncs properties.
    fn commit_scene(
        &mut self,
        mut next: SceneGraph,
        message: String,
        started: Instant,
    ) -> Result<EditReceipt, String> {
        draw_ops::prune_dangling(&mut next);
        draw_ops::recompute_implicit_h(&mut next);
        next.validate()
            .map_err(|e| format!("edit rejected (scene validation): {e}"))?;
        if next == self.scene {
            return Ok(self.receipt(true, message, started));
        }
        self.push_undo();
        self.scene = next;
        self.prune_stale_assignments();
        self.sync_active_style_from_scene();
        self.refresh_properties(false);
        self.mark_dirty();
        Ok(self.receipt(true, message, started))
    }

    /// Id of the active compound slot (stable across renames).
    #[must_use]
    pub fn active_compound_id(&self) -> &str {
        &self.slots[self.active_slot].id
    }

    /// Commits a whole scene produced outside the Draw tools (AI tool engine, Live MCP Bridge)
    /// onto the ACTIVE compound as exactly ONE undo step. Validates AND test-compiles `next`
    /// BEFORE pushing undo / mutating `self.scene` so failed compiles never poison `redo_stack`.
    pub fn commit_external_scene(
        &mut self,
        mut next: SceneGraph,
        message: impl Into<String>,
    ) -> Result<EditReceipt, String> {
        let started = Instant::now();
        draw_ops::prune_dangling(&mut next);
        draw_ops::recompute_implicit_h(&mut next);
        next.validate()
            .map_err(|e| format!("edit rejected (scene validation): {e}"))?;
        let style = self
            .styles
            .get(&next.style_id)
            .cloned()
            .unwrap_or_else(|| self.active_style());
        let opts = self.layout_options();
        compile_scene(&next, &style, self.fonts_mut(), opts)
            .map_err(|e| format!("display compile failed: {e}"))?;
        if next == self.scene {
            return Ok(self.receipt(true, message.into(), started));
        }
        self.push_undo();
        self.scene = next;
        self.prune_stale_assignments();
        self.sync_active_style_from_scene();
        self.refresh_properties(false);
        self.mark_dirty();
        Ok(self.receipt(true, message.into(), started))
    }

    /// Compact JSON summary of the loaded Bruker 1D experiment (if any) for AI tool context.
    #[must_use]
    pub fn bruker_summary(&self) -> Option<serde_json::Value> {
        let session = self.bruker.as_ref()?;
        let dto = build_spectra_dto(session, &self.manual_peaks, 0.0);
        Some(serde_json::json!({
            "bruker_path": session.public_source_path().unwrap_or_default(),
            "name": dto.name,
            "nucleus": dto.nucleus,
            "spectrometer_mhz": dto.spectrometer_mhz,
            "pulprog": dto.pulprog,
            "solvent": dto.solvent,
            "num_points": dto.num_points,
            "ppm_left": dto.ppm_left,
            "ppm_right": dto.ppm_right,
            "solvent_ref_ppm": dto.solvent_ref_ppm,
        }))
    }

    /// Applies one structured interactive edit to a scene copy (no history / property side effects).
    fn apply_op_to(&self, g: &mut SceneGraph, op: &DrawOp) -> Result<String, String> {
        let len = self.bond_len();
        match op {
            DrawOp::StampRing { ring, x, y } => {
                let ids = draw_ops::stamp_ring(g, *ring, draw_ops::display_to_scene(*x, *y), len);
                Ok(format!("Stamped {} ({} atoms)", ring.label(), ids.len()))
            }
            DrawOp::RingOnAtom { ring, atom_id } => {
                let a = draw_ops::resolve_atom(g, atom_id)?;
                let (_, how) = draw_ops::ring_on_atom(g, *ring, a, len)?;
                Ok(format!("{} {how} on {a}", capitalize(ring.label())))
            }
            DrawOp::FuseRing { ring, bond_id } => {
                let b = draw_ops::resolve_bond(g, bond_id)?;
                draw_ops::fuse_ring(g, *ring, b)?;
                Ok(format!("Fused {} onto {b}", ring.label()))
            }
            DrawOp::BondFromAtom {
                atom_id,
                preset,
                angle_deg,
                to_atom_id,
            } => {
                let a = draw_ops::resolve_atom(g, atom_id)?;
                let to = match to_atom_id {
                    Some(t) => Some(draw_ops::resolve_atom(g, t)?),
                    None => None,
                };
                draw_ops::bond_from_atom(
                    g,
                    a,
                    *preset,
                    angle_deg.map(draw_ops::display_angle_to_scene),
                    to,
                    len,
                )
            }
            DrawOp::BondAtPoint {
                x,
                y,
                preset,
                angle_deg,
            } => {
                let start = draw_ops::display_to_scene(*x, *y);
                let a = match draw_ops::nearest_atom(g, start, len * draw_ops::MERGE_FRACTION, &[])
                {
                    Some(existing) => existing,
                    None => {
                        let id = AtomId(g.atoms.iter().map(|a| a.id.0).max().unwrap_or(0) + 1);
                        g.atoms.push(SceneAtom::new(id, "C", start.x, start.y));
                        id
                    }
                };
                let angle = angle_deg.map_or(30.0, draw_ops::display_angle_to_scene);
                draw_ops::bond_from_atom(g, a, *preset, Some(angle), None, len)
            }
            DrawOp::BondClick { bond_id, preset } => {
                let b = draw_ops::resolve_bond(g, bond_id)?;
                draw_ops::bond_click(g, b, *preset)
            }
            DrawOp::Chain {
                from_atom_id,
                x,
                y,
                angle_deg,
                bonds,
            } => {
                let from = match from_atom_id {
                    Some(t) => Some(draw_ops::resolve_atom(g, t)?),
                    None => None,
                };
                let ids = draw_ops::chain(g, from, (*x, *y), *angle_deg, *bonds, len)?;
                Ok(format!(
                    "Drew C{} zig-zag chain",
                    ids.len() - usize::from(from.is_some())
                ))
            }
            DrawOp::EraseAtom { atom_id } => {
                let a = draw_ops::resolve_atom(g, atom_id)?;
                draw_ops::erase_atom(g, a);
                Ok(format!("Erased atom {a}"))
            }
            DrawOp::EraseBond { bond_id } => {
                let b = draw_ops::resolve_bond(g, bond_id)?;
                draw_ops::erase_bond(g, b);
                Ok(format!("Erased bond {b}"))
            }
            DrawOp::DeleteSelection {
                atom_ids,
                bond_ids,
                arrow_ids,
                text_ids,
                shape_ids,
                stamp_ids,
            } => {
                let sel = SchemeSelection {
                    atom_ids: atom_ids.clone(),
                    bond_ids: bond_ids.clone(),
                    arrow_ids: arrow_ids.clone(),
                    text_ids: text_ids.clone(),
                    shape_ids: shape_ids.clone(),
                    stamp_ids: stamp_ids.clone(),
                };
                let r = scheme_ops::resolve(g, &sel)?;
                if r.is_empty() {
                    return Err("nothing selected".into());
                }
                draw_ops::delete_selection(g, &r.atoms, &r.bonds);
                scheme_ops::delete_scheme_objects(g, &r);
                let objects = r.arrows.len() + r.texts.len() + r.shapes.len() + r.stamps.len();
                Ok(if objects == 0 {
                    format!("Deleted {} atoms, {} bonds", r.atoms.len(), r.bonds.len())
                } else {
                    format!(
                        "Deleted {} atoms, {} bonds, {objects} scheme objects",
                        r.atoms.len(),
                        r.bonds.len()
                    )
                })
            }
            DrawOp::MoveAtoms { atom_ids, dx, dy } => {
                let atoms = atom_ids
                    .iter()
                    .map(|s| draw_ops::resolve_atom(g, s))
                    .collect::<Result<std::collections::BTreeSet<_>, _>>()?;
                if atoms.is_empty() {
                    return Err("nothing to move".into());
                }
                draw_ops::move_atoms(g, &atoms, *dx, *dy);
                Ok(format!("Moved {} atoms", atoms.len()))
            }
            DrawOp::SetLabel {
                atom_id,
                x,
                y,
                text,
            } => {
                let a = match atom_id {
                    Some(t) => Some(draw_ops::resolve_atom(g, t)?),
                    None => None,
                };
                draw_ops::set_label(g, a, (*x, *y), text, len)
            }
            DrawOp::Flip { horizontal } => {
                draw_ops::flip(g, *horizontal);
                Ok(if *horizontal {
                    "Flipped horizontally".into()
                } else {
                    "Flipped vertically".into()
                })
            }
            DrawOp::ClearCanvas => {
                *g = SceneGraph::new(&self.active_style_id);
                Ok("New blank canvas".into())
            }
            DrawOp::AddArrow {
                kind,
                x1,
                y1,
                x2,
                y2,
                above,
                below,
            } => {
                let id = scheme_ops::add_arrow(
                    g,
                    *kind,
                    (*x1, *y1),
                    (*x2, *y2),
                    above.as_deref(),
                    below.as_deref(),
                )?;
                Ok(format!("Added {kind:?} arrow {id}"))
            }
            DrawOp::AddTextBox {
                x,
                y,
                markup,
                font_size_pt,
            } => {
                let id = scheme_ops::add_text_box(g, *x, *y, markup, *font_size_pt)?;
                Ok(format!("Added text box {id}"))
            }
            DrawOp::AddShape {
                shape,
                x1,
                y1,
                x2,
                y2,
                title,
            } => {
                let id =
                    scheme_ops::add_shape(g, *shape, (*x1, *y1), (*x2, *y2), title.as_deref())?;
                Ok(format!("Added {} {id}", shape.label()))
            }
            DrawOp::AddStamp {
                kind,
                x,
                y,
                on_arrow_id,
            } => {
                let id = scheme_ops::add_stamp(g, *kind, *x, *y, on_arrow_id.as_deref())?;
                Ok(format!("Stamped {kind:?} {id}"))
            }
            DrawOp::MoveSelection { selection, dx, dy } => {
                let r = scheme_ops::resolve(g, selection)?;
                if r.is_empty() {
                    return Err("nothing to move".into());
                }
                if !(dx.is_finite() && dy.is_finite()) {
                    return Err("move delta must be finite".into());
                }
                scheme_ops::translate_resolved(g, &r, *dx, -*dy);
                Ok(format!("Moved {} objects", selection.object_count()))
            }
            DrawOp::DuplicateSelection { selection, dx, dy } => {
                let r = scheme_ops::resolve(g, selection)?;
                let frag = scheme_ops::extract_fragment(g, &r);
                if scheme_ops::fragment_is_empty(&frag) {
                    return Err("nothing to duplicate".into());
                }
                let created = scheme_ops::merge_fragment(g, &frag, *dx, -*dy);
                Ok(format!("Duplicated {} objects", created.object_count()))
            }
            DrawOp::PasteFragment { dx, dy } => {
                let frag = self
                    .canvas_clipboard
                    .as_ref()
                    .ok_or("canvas clipboard is empty · ⌘C a selection first")?;
                let created = scheme_ops::merge_fragment(g, frag, *dx, -*dy);
                Ok(format!("Pasted {} objects", created.object_count()))
            }
            DrawOp::AlignSelection { selection, mode } => {
                let r = scheme_ops::resolve(g, selection)?;
                let n = scheme_ops::align(g, &r, *mode)?;
                Ok(match mode {
                    scheme_ops::AlignMode::Left => format!("Aligned {n} items to left edge"),
                    scheme_ops::AlignMode::Right => format!("Aligned {n} items to right edge"),
                    scheme_ops::AlignMode::Top => format!("Aligned {n} items to top edge"),
                    scheme_ops::AlignMode::Bottom => format!("Aligned {n} items to bottom edge"),
                    scheme_ops::AlignMode::CenterY => {
                        format!("Aligned {n} items on a horizontal row")
                    }
                    scheme_ops::AlignMode::CenterX => {
                        format!("Aligned {n} items on a vertical column")
                    }
                    scheme_ops::AlignMode::DistributeH => {
                        format!("Distributed {n} items horizontally")
                    }
                    scheme_ops::AlignMode::DistributeV => {
                        format!("Distributed {n} items vertically")
                    }
                })
            }
            DrawOp::SetStyle { selection, patch } => {
                let r = scheme_ops::resolve(g, selection)?;
                scheme_ops::apply_style(g, &r, patch)
            }
            DrawOp::ShadeRing {
                atom_id,
                bond_id,
                fill_hex,
            } => {
                let atom = match atom_id {
                    Some(a) => Some(draw_ops::resolve_atom(g, a)?),
                    None => None,
                };
                let bond = match bond_id {
                    Some(b) => Some(draw_ops::resolve_bond(g, b)?),
                    None => None,
                };
                scheme_ops::shade_ring(g, atom, bond, fill_hex)
            }
            DrawOp::RotateSelection {
                selection,
                angle_deg,
                pivot_x,
                pivot_y,
            } => {
                let r = scheme_ops::resolve(g, selection)?;
                let n = scheme_ops::rotate_resolved(g, &r, *angle_deg, (*pivot_x, *pivot_y))?;
                Ok(format!(
                    "Rotated {n} object{} by {angle_deg:.1}°",
                    if n == 1 { "" } else { "s" }
                ))
            }
            DrawOp::FlipSelection { selection, axis } => {
                let horizontal = match axis.trim().to_ascii_lowercase().as_str() {
                    "horizontal" | "h" | "x" => true,
                    "vertical" | "v" | "y" => false,
                    other => {
                        return Err(format!(
                            "invalid flip axis `{other}` (expected \"horizontal\" or \"vertical\")"
                        ));
                    }
                };
                if selection.is_empty() {
                    draw_ops::flip(g, horizontal);
                    Ok(if horizontal {
                        "Flipped scene horizontally".into()
                    } else {
                        "Flipped scene vertically".into()
                    })
                } else {
                    let r = scheme_ops::resolve(g, selection)?;
                    let n = scheme_ops::flip_resolved(g, &r, horizontal)?;
                    Ok(format!(
                        "Flipped {n} selected object{} {}",
                        if n == 1 { "" } else { "s" },
                        if horizontal {
                            "horizontally"
                        } else {
                            "vertically"
                        }
                    ))
                }
            }
            DrawOp::SetArrowGeometry {
                id,
                start_x,
                start_y,
                end_x,
                end_y,
                control_x,
                control_y,
            } => {
                let ctrl = match (control_x, control_y) {
                    (Some(cx), Some(cy)) => {
                        if !(cx.is_finite() && cy.is_finite()) {
                            return Err("arrow control point must be finite".into());
                        }
                        Some((*cx, *cy))
                    }
                    (None, None) => None,
                    _ => {
                        return Err(
                            "arrow control point requires both control_x and control_y".into()
                        );
                    }
                };
                scheme_ops::set_arrow_geometry(g, id, (*start_x, *start_y), (*end_x, *end_y), ctrl)
            }
            DrawOp::FlipArrowBow { id } => scheme_ops::flip_arrow_bow(g, id),
            DrawOp::SetShapeGeometry {
                id,
                x,
                y,
                width,
                height,
                arc_start_deg,
                arc_end_deg,
            } => scheme_ops::set_shape_geometry(
                g,
                id,
                *x,
                *y,
                *width,
                *height,
                *arc_start_deg,
                *arc_end_deg,
            ),
            DrawOp::SetStampScale { id, scale } => scheme_ops::set_stamp_scale(g, id, *scale),
            DrawOp::CleanUpSelection { selection } => self.cleanup_2d_selection_into(g, selection),
            DrawOp::SproutChair { atom_id } => {
                let a = draw_ops::resolve_atom(g, atom_id)?;
                draw_ops::sprout_chair_on_atom(g, a, len)
            }
            DrawOp::InsertTemplate { template_id, x, y } => {
                let center = match (x, y) {
                    (Some(cx), Some(cy)) if cx.is_finite() && cy.is_finite() => {
                        Some(draw_ops::display_to_scene(*cx, *cy))
                    }
                    _ => None,
                };
                let (_created, msg) =
                    draw_ops::insert_bridged_template(g, template_id, center, len)?;
                Ok(msg)
            }
            DrawOp::FlipChair { atom_id } => {
                let target = match atom_id.as_deref() {
                    Some(raw) if !raw.trim().is_empty() => Some(draw_ops::resolve_atom(g, raw)?),
                    _ => None,
                };
                let report = draw_ops::flip_chair_conformation(g, target, len)?;
                Ok(report.summary)
            }
            DrawOp::ExpandSuperatom { atom_id } => {
                let target = match atom_id.as_deref() {
                    Some(raw) if !raw.trim().is_empty() => Some(draw_ops::resolve_atom(g, raw)?),
                    _ => None,
                };
                draw_ops::expand_superatom(g, target, len)
            }
            DrawOp::ContractSuperatom { atom_id } => {
                let target = match atom_id.as_deref() {
                    Some(raw) if !raw.trim().is_empty() => Some(draw_ops::resolve_atom(g, raw)?),
                    _ => None,
                };
                draw_ops::contract_superatom(g, target)
            }
            DrawOp::ToggleSuperatomExpand { atom_id } => {
                let target = match atom_id.as_deref() {
                    Some(raw) if !raw.trim().is_empty() => Some(draw_ops::resolve_atom(g, raw)?),
                    _ => None,
                };
                draw_ops::toggle_superatom_expand(g, target, len)
            }
            DrawOp::AutoAbbreviate => {
                let (count, labels) = draw_ops::auto_abbreviate_scene(g, len)?;
                if count == 0 {
                    Ok("No terminal protecting groups matched for auto-abbreviation".to_owned())
                } else {
                    Ok(format!(
                        "Auto-abbreviated {count} group(s): {}",
                        labels.join(", ")
                    ))
                }
            }
            DrawOp::DiffReactionStep {
                reactant_atom_ids,
                product_atom_ids,
            } => {
                let report = draw_ops::diff_reaction_step(
                    g,
                    reactant_atom_ids.as_deref(),
                    product_atom_ids.as_deref(),
                )?;
                Ok(report.summary)
            }
            DrawOp::GroupSelection { selection, name } => {
                let grp = scheme_ops::group_selection(g, selection, name.clone())?;
                Ok(format!(
                    "Grouped {} object(s) as {}",
                    grp.selection.object_count(),
                    grp.name.as_deref().unwrap_or(&grp.id)
                ))
            }
            DrawOp::UngroupSelection {
                group_id,
                selection,
            } => {
                let n = scheme_ops::ungroup_selection(g, group_id.as_deref(), selection.as_ref())?;
                Ok(format!("Ungrouped {n} group(s)"))
            }
        }
    }

    /// Applies one structured edit atomically (1 undo step) and returns live properties.
    pub fn apply_edit(&mut self, op: &DrawOp) -> Result<EditReceipt, String> {
        let started = Instant::now();
        let mut next = self.scene.clone();
        let message = self.apply_op_to(&mut next, op)?;
        let created = scheme_ops::created_between(&self.scene, &next);
        let mut receipt = self.commit_scene(next, message, started)?;
        receipt.created = created;
        Ok(receipt)
    }

    /// Stores the selection as the in-app canvas clipboard fragment (pasted with fresh ids by `⌘V`).
    pub fn copy_selection_to_canvas_clipboard(
        &mut self,
        sel: &SchemeSelection,
    ) -> Result<ActionReceipt, String> {
        let started = Instant::now();
        let r = scheme_ops::resolve(&self.scene, sel)?;
        let frag = scheme_ops::extract_fragment(&self.scene, &r);
        if scheme_ops::fragment_is_empty(&frag) {
            return Err("nothing selected to copy".into());
        }
        let n = frag.atoms.len()
            + frag.arrows.len()
            + frag.text_boxes.len()
            + frag.shapes.len()
            + frag.stamps.len();
        self.canvas_clipboard = Some(frag);
        Ok(ActionReceipt {
            ok: true,
            message: format!("Copied {n} objects to the canvas clipboard"),
            elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
        })
    }

    /// Canonical `SceneGraph` JSON of the active compound (Inspector reads scheme object styles;
    /// DrawCanvas reads hydrated `cip` and `atom_number` annotations when those toggles are active).
    #[must_use]
    pub fn scene_json(&self) -> serde_json::Value {
        if self.show_cip_labels || self.show_atom_numbers {
            serde_json::to_value(self.scene_for_compile()).unwrap_or(serde_json::Value::Null)
        } else {
            serde_json::to_value(&self.scene).unwrap_or(serde_json::Value::Null)
        }
    }

    /// One-click publication scheme template: adds it as a new compound (one undo step there).
    pub fn insert_scheme_template(&mut self, template_id: &str) -> Result<StudyStateDto, String> {
        let info = scheme_templates::template_info(template_id)
            .ok_or_else(|| format!("unknown scheme template `{template_id}`"))?;
        let scene =
            scheme_templates::build_template(template_id, &self.active_style_id, self.bond_len())?;
        self.new_compound();
        let id = self.slots[self.active_slot].id.clone();
        self.rename_compound(&id, &format!("Scheme · {}", info.label))?;
        self.commit_scene(
            scene,
            format!("Inserted {} scheme", info.label),
            Instant::now(),
        )?;
        Ok(self.study_state(format!("Inserted publication scheme · {}", info.label)))
    }

    /// Dry-runs `op` on a scene copy and returns the exact bonds it would add / remove (display pt).
    /// Empty-canvas stamp/bond previews evaluate on a clean `SceneGraph` so existing atoms at `(0, 0)`
    /// (such as startup Aspirin) never swallow or distort the floating hover ghost.
    pub fn preview_edit(&self, op: &DrawOp) -> Result<EditPreviewDto, String> {
        if matches!(op, DrawOp::StampRing { .. } | DrawOp::BondAtPoint { .. }) {
            let empty = SceneGraph::new(&self.active_style_id);
            let mut next = empty.clone();
            let message = self.apply_op_to(&mut next, op)?;
            draw_ops::prune_dangling(&mut next);
            next.validate()
                .map_err(|e| format!("preview rejected (scene validation): {e}"))?;
            return Ok(diff_scenes(&empty, &next, message));
        }
        let mut next = self.scene.clone();
        let message = self.apply_op_to(&mut next, op)?;
        draw_ops::prune_dangling(&mut next);
        next.validate()
            .map_err(|e| format!("preview rejected (scene validation): {e}"))?;
        Ok(diff_scenes(&self.scene, &next, message))
    }

    /// Re-derives formula / CIAAW MW / CODATA exact mass / ESI adducts (pure Rust, instant) and,
    /// when RDKit is loaded (or `force_rdkit`), canonical SMILES + InChIKey + CIP from a V3000 molblock.
    ///
    /// Gated by [`scene_topology_hash`] so pure geometry drags, rotations, scheme moves, color
    /// changes, or alignment skip RDKit completely (`0 ms`).
    pub fn refresh_properties(&mut self, force_rdkit: bool) {
        self.invalidate_bsds_snapshot();
        let rdkit_loaded = chem_rdkit_bridge::is_loaded();
        let topo_hash = scene_topology_hash(&self.scene);
        if let Some(ref cached) = self.cached_rdkit_props
            && cached.topology_hash == topo_hash
            && (cached.rdkit_ready || (!force_rdkit && !rdkit_loaded))
        {
            // Always run fast pure-Rust `lint_scene` live (geometry-dependent rules such as
            // overlapping atoms) and merge any cached RDKit sanitization diagnostic mapped to
            // current atom coordinates.
            let report = build_lint_report(&self.scene, cached.rdkit_sanitization_error.as_deref());
            self.properties = CompoundPropertiesDto {
                compound_id: self.properties.compound_id.clone(),
                label: self.properties.label.clone(),
                smiles: cached.smiles.clone(),
                formula: cached.formula.clone(),
                ciaaw_mw: cached.ciaaw_mw,
                codata_exact_mass: cached.codata_exact_mass,
                esi_m_plus_h: cached.esi_m_plus_h,
                esi_m_plus_na: cached.esi_m_plus_na,
                esi_m_minus_h: cached.esi_m_minus_h,
                inchi_key: cached.inchi_key.clone(),
                cip_labels: cached.cip_labels.clone(),
                active_style_id: self.active_style_id.clone(),
                rdkit_ready: cached.rdkit_ready,
                warnings: report.warnings,
            };
            return;
        }

        let flat = draw_ops::flatten_superatoms(&self.scene);
        if flat.atoms.is_empty() {
            let report = build_lint_report(&self.scene, None);
            self.cached_rdkit_props = Some(CachedRdkitProperties {
                topology_hash: topo_hash,
                rdkit_ready: rdkit_loaded,
                smiles: String::new(),
                formula: "—".into(),
                ciaaw_mw: 0.0,
                codata_exact_mass: 0.0,
                esi_m_plus_h: 0.0,
                esi_m_plus_na: 0.0,
                esi_m_minus_h: 0.0,
                inchi_key: "—".into(),
                cip_labels: Vec::new(),
                rdkit_sanitization_error: None,
            });
            self.properties = CompoundPropertiesDto {
                compound_id: self.properties.compound_id.clone(),
                label: self.properties.label.clone(),
                smiles: String::new(),
                formula: "—".into(),
                ciaaw_mw: 0.0,
                codata_exact_mass: 0.0,
                esi_m_plus_h: 0.0,
                esi_m_plus_na: 0.0,
                esi_m_minus_h: 0.0,
                inchi_key: "—".into(),
                cip_labels: Vec::new(),
                active_style_id: self.active_style_id.clone(),
                rdkit_ready: rdkit_loaded,
                warnings: report.warnings,
            };
            return;
        }

        let (comp, dummies) = draw_ops::composition_of(&flat);
        let mut formula = comp.hill_formula();
        let mut avg = comp.average_mass().unwrap_or(0.0);
        let mut mono = comp.monoisotopic_mass().unwrap_or(0.0);
        let mut net_charge = comp.net_charge();
        let mut smiles = String::new();
        let mut inchi_key = "pending (RDKit warming up)".to_owned();
        let mut cip_labels = Vec::new();
        let mut rdkit_ready = false;
        let mut rdkit_sanitization_error: Option<String> = None;

        if force_rdkit || rdkit_loaded {
            match chem_rdkit_bridge::bridge() {
                Ok(rd) => {
                    rdkit_ready = true;
                    self.rdkit_eval_count = self.rdkit_eval_count.saturating_add(1);
                    match rd.properties_from_molblock(&draw_ops::write_molblock_v3000(&flat)) {
                        Ok(mol) => {
                            smiles = mol.canonical_smiles.clone();
                            inchi_key = mol
                                .inchikey
                                .clone()
                                .unwrap_or_else(|| "N/A (InChI not defined)".into());
                            cip_labels = mol
                                .cip_assignments()
                                .into_iter()
                                .map(|c| {
                                    let lbl: String = c.label.into();
                                    format!("{:?}#{}={lbl}", c.kind, c.index)
                                })
                                .collect();
                            if dummies == 0
                                && let Ok(p) = mol.properties()
                            {
                                formula = p.hill_formula;
                                avg = p.average_mw;
                                mono = p.monoisotopic_mass;
                                net_charge = p.net_charge;
                            }
                        }
                        Err(e) => {
                            let raw_err = match &e {
                                chem_rdkit_bridge::BridgeError::Native { message, .. } => {
                                    message.clone()
                                }
                                other => other.to_string(),
                            };
                            rdkit_sanitization_error = Some(raw_err);
                            inchi_key = format!("RDKit rejected structure: {e}");
                        }
                    }
                }
                Err(e) => inchi_key = format!("RDKit unavailable: {e}"),
            }
        }

        // Valid SMILES with stereochemistry, even when RDKit is unavailable.
        if smiles.is_empty() {
            smiles = chem_model::naming::scene_to_smiles(&self.scene).unwrap_or_default();
        }

        if dummies > 0 {
            formula = if formula.is_empty() {
                if dummies == 1 {
                    "R".to_owned()
                } else {
                    format!("{dummies} R")
                }
            } else {
                format!("{formula} + {dummies} R")
            };
        } else if formula.is_empty() {
            formula = "—".to_owned();
        }
        let (m_plus_h, m_plus_na, m_minus_h) = if mono <= 0.0 {
            (0.0, 0.0, 0.0)
        } else if net_charge == 0 {
            let add = chem_rdkit_bridge::AdductMasses::for_neutral_mass(mono);
            (add.m_plus_h, add.m_plus_na, add.m_minus_h.max(0.0))
        } else {
            (
                mono + 1.007_276_466_621,
                mono + 22.989_218,
                (mono - 1.007_276_466_621).max(0.0),
            )
        };

        let report = build_lint_report(&self.scene, rdkit_sanitization_error.as_deref());

        self.cached_rdkit_props = Some(CachedRdkitProperties {
            topology_hash: topo_hash,
            rdkit_ready,
            smiles: smiles.clone(),
            formula: formula.clone(),
            ciaaw_mw: avg,
            codata_exact_mass: mono,
            esi_m_plus_h: m_plus_h,
            esi_m_plus_na: m_plus_na,
            esi_m_minus_h: m_minus_h,
            inchi_key: inchi_key.clone(),
            cip_labels: cip_labels.clone(),
            rdkit_sanitization_error,
        });

        self.properties = CompoundPropertiesDto {
            compound_id: self.properties.compound_id.clone(),
            label: self.properties.label.clone(),
            smiles,
            formula,
            ciaaw_mw: avg,
            codata_exact_mass: mono,
            esi_m_plus_h: m_plus_h,
            esi_m_plus_na: m_plus_na,
            esi_m_minus_h: m_minus_h,
            inchi_key,
            cip_labels,
            active_style_id: self.active_style_id.clone(),
            rdkit_ready,
            warnings: report.warnings,
        };
    }

    /// Returns the live merged structure validation report without mutating state (fast pure-Rust
    /// `lint_scene` + any cached RDKit sanitization diagnostic matching the current topology).
    #[must_use]
    pub fn current_lint_report(&self) -> LintReport {
        let rdkit_err = self
            .cached_rdkit_props
            .as_ref()
            .filter(|c| c.topology_hash == scene_topology_hash(&self.scene))
            .and_then(|c| c.rdkit_sanitization_error.as_deref());
        build_lint_report(&self.scene, rdkit_err)
    }

    /// Runs live chemical structure validation on the active scene, ensuring RDKit sanitization
    /// has been evaluated for the current topology (cached in `0 ms` if unchanged), and returns
    /// the merged [`LintReport`] (pure-Rust `lint_scene` + RDKit sanitization diagnostics).
    pub fn validate_active_structure(&mut self) -> LintReport {
        self.refresh_properties(true);
        LintReport::from_warnings(self.properties.warnings.clone())
    }

    /// Applies a safe, deterministic 1-click quick-fix for a structure warning as exactly ONE
    /// atomic undo step (sets `dirty = true`, validates scene, recomputes implicit H and live
    /// properties/warnings).
    pub fn apply_lint_fix(
        &mut self,
        warning_id: &str,
        code: &str,
        atom_ids: &[String],
        bond_ids: &[String],
    ) -> Result<EditReceipt, String> {
        let started = Instant::now();
        let _ = warning_id;
        let mut next = self.scene.clone();

        let message = match code {
            "REVERSED_WEDGE_DIRECTION" => {
                let raw_bid = bond_ids.first().ok_or_else(|| {
                    "Missing target bond ID for REVERSED_WEDGE_DIRECTION fix".to_owned()
                })?;
                let bid = draw_ops::resolve_bond(&next, raw_bid)?;
                let bond = next
                    .bonds
                    .iter_mut()
                    .find(|b| b.id == bid)
                    .ok_or_else(|| format!("Bond {bid} not found"))?;
                if !matches!(
                    bond.stereo,
                    BondStereo::SolidWedge | BondStereo::HashedWedge
                ) {
                    return Err(format!(
                        "Bond {bid} is not a stereochemical wedge (stereo={:?})",
                        bond.stereo
                    ));
                }
                std::mem::swap(&mut bond.begin, &mut bond.end);
                format!("Flipped stereochemical wedge direction on {bid}")
            }
            "WEDGE_ON_SP2" | "WEDGE_ON_NON_STEREOGENIC" | "WEDGE_ON_DOUBLE_BOND" => {
                let raw_bid = bond_ids
                    .first()
                    .ok_or_else(|| format!("Missing target bond ID for {code} fix"))?;
                let bid = draw_ops::resolve_bond(&next, raw_bid)?;
                let bond = next
                    .bonds
                    .iter_mut()
                    .find(|b| b.id == bid)
                    .ok_or_else(|| format!("Bond {bid} not found"))?;
                bond.stereo = BondStereo::None;
                format!("Removed stereochemical wedge from {bid}")
            }
            "HYPERVALENT_NITROGEN" => {
                let raw_aid = atom_ids.first().ok_or_else(|| {
                    "Missing target atom ID for HYPERVALENT_NITROGEN fix".to_owned()
                })?;
                let aid = draw_ops::resolve_atom(&next, raw_aid)?;
                let valence = draw_ops::effective_valence(&next, aid)
                    .ok_or_else(|| format!("Atom {aid} not found"))?;
                let atom = next
                    .atoms
                    .iter_mut()
                    .find(|a| a.id == aid)
                    .ok_or_else(|| format!("Atom {aid} not found"))?;
                if atom.element.trim() != "N" || atom.formal_charge != 0 {
                    return Err(format!(
                        "Atom {aid} is not a neutral nitrogen (element={}, formal_charge={})",
                        atom.element, atom.formal_charge
                    ));
                }
                if valence != 4 {
                    return Err(format!(
                        "Neutral nitrogen {aid} does not have valence 4 (found {valence})"
                    ));
                }
                atom.formal_charge = 1;
                format!("Set formal charge +1 on nitrogen {aid}")
            }
            "OVERLAPPING_ATOMS" => {
                if atom_ids.len() < 2 {
                    return Err(
                        "OVERLAPPING_ATOMS fix requires [keep_id, drop_id] atom IDs".to_owned()
                    );
                }
                let keep_id = draw_ops::resolve_atom(&next, &atom_ids[0])?;
                let drop_id = draw_ops::resolve_atom(&next, &atom_ids[1])?;
                let (kept_id, dropped_id) = draw_ops::merge_atoms(&mut next, keep_id, drop_id)?;
                next.validate()
                    .map_err(|e| format!("edit rejected (scene validation): {e}"))?;
                migrate_assignments_atom(&mut self.assignments, dropped_id, kept_id);
                format!("Merged overlapping atom {dropped_id} into {kept_id}")
            }
            _ => {
                return Err(
                    "No automatic fix available for this warning — ask your AI assistant or edit manually."
                        .to_owned(),
                );
            }
        };

        self.commit_scene(next, message, started)
    }

    /// Runs RDKit CoordGen 2D clean-up ONLY on the selected molecule component(s), translating
    /// each back to its original centroid while leaving unselected molecules/arrows/frames untouched.
    fn cleanup_2d_selection_into(
        &self,
        g: &mut SceneGraph,
        selection: &SchemeSelection,
    ) -> Result<String, String> {
        if selection.is_empty() {
            return self.cleanup_2d_into(g);
        }
        let r = scheme_ops::resolve(g, selection)?;
        let selected_atoms = r.atoms_with_bond_ends(g);
        if selected_atoms.is_empty() {
            return Err("select at least one molecule to clean up".into());
        }
        let all: std::collections::BTreeSet<AtomId> = g.atoms.iter().map(|a| a.id).collect();
        let all_comps = scheme_ops::atom_components(g, &all);
        let target_comps: Vec<_> = all_comps
            .into_iter()
            .filter(|comp| comp.iter().any(|id| selected_atoms.contains(id)))
            .collect();
        if target_comps.is_empty() {
            return Err("select at least one molecule to clean up".into());
        }
        let mut cleaned = 0usize;
        let mut atom_count = 0usize;
        for comp in &target_comps {
            let mut sub = SceneGraph::new(g.style_id.clone());
            sub.atoms = g
                .atoms
                .iter()
                .filter(|a| comp.contains(&a.id))
                .cloned()
                .collect();
            sub.bonds = g
                .bonds
                .iter()
                .filter(|b| comp.contains(&b.begin) && comp.contains(&b.end))
                .cloned()
                .collect();
            if sub.bonds.is_empty() {
                continue;
            }
            self.cleanup_2d_fragment(&mut sub)?;
            for sa in &sub.atoms {
                if let Some(a) = g.atoms.iter_mut().find(|a| a.id == sa.id) {
                    a.position = sa.position;
                }
            }
            for sb in &sub.bonds {
                if let Some(b) = g.bonds.iter_mut().find(|b| b.id == sb.id) {
                    b.begin = sb.begin;
                    b.end = sb.end;
                    b.stereo = sb.stereo;
                }
            }
            cleaned += 1;
            atom_count += sub.atoms.len();
        }
        if cleaned == 0 {
            return Err("selected atoms have no bonds to clean up".into());
        }
        Ok(format!(
            "CoordGen 2D cleanup: {cleaned} selected molecule{} cleaned in place ({atom_count} atoms)",
            if cleaned == 1 { "" } else { "s" }
        ))
    }

    /// Live CoordGen 2D cleanup of the CURRENT drawing (not a stale SMILES): scene -> V3000 molblock
    /// -> `clean_2d_molblock` (atom order preserved) -> rescale to `fixed_bond_length_pt`, keeping
    /// the previous centroid, every atom id, label, and superatom.
    ///
    /// Multi-molecule schemes are cleaned fragment by fragment, so every reactant / product keeps its
    /// place on the artboard (arrows, captions and boxes stay where they were drawn).
    fn cleanup_2d_into(&self, g: &mut SceneGraph) -> Result<String, String> {
        if g.atoms.is_empty() {
            return Err("Canvas is empty: nothing to clean up".into());
        }
        let all: std::collections::BTreeSet<AtomId> = g.atoms.iter().map(|a| a.id).collect();
        let comps = scheme_ops::atom_components(g, &all);
        if comps.len() <= 1 {
            return self.cleanup_2d_fragment(g);
        }
        let mut cleaned = 0usize;
        for comp in &comps {
            let mut sub = SceneGraph::new(g.style_id.clone());
            sub.atoms = g
                .atoms
                .iter()
                .filter(|a| comp.contains(&a.id))
                .cloned()
                .collect();
            sub.bonds = g
                .bonds
                .iter()
                .filter(|b| comp.contains(&b.begin) && comp.contains(&b.end))
                .cloned()
                .collect();
            if sub.bonds.is_empty() {
                continue; // lone atoms / labels keep their position
            }
            self.cleanup_2d_fragment(&mut sub)?;
            for sa in &sub.atoms {
                if let Some(a) = g.atoms.iter_mut().find(|a| a.id == sa.id) {
                    a.position = sa.position;
                }
            }
            for sb in &sub.bonds {
                if let Some(b) = g.bonds.iter_mut().find(|b| b.id == sb.id) {
                    b.begin = sb.begin;
                    b.end = sb.end;
                    b.stereo = sb.stereo;
                }
            }
            cleaned += 1;
        }
        Ok(format!(
            "CoordGen 2D cleanup: {cleaned} molecules cleaned in place ({} atoms)",
            g.atoms.len()
        ))
    }

    /// CoordGen cleanup of one connected fragment (keeps its centroid).
    fn cleanup_2d_fragment(&self, g: &mut SceneGraph) -> Result<String, String> {
        if g.atoms.is_empty() {
            return Err("Canvas is empty: nothing to clean up".into());
        }
        let rd = chem_rdkit_bridge::bridge()
            .map_err(|e| format!("RDKit unavailable for CoordGen 2D cleanup: {e}"))?;
        let mol = rd
            .clean_2d_molblock(&draw_ops::write_molblock_v3000(g))
            .map_err(|e| format!("CoordGen 2D cleanup failed: {e}"))?;
        if mol.atoms.len() != g.atoms.len() {
            return Err(format!(
                "CoordGen returned {} atoms for {} drawn atoms",
                mol.atoms.len(),
                g.atoms.len()
            ));
        }
        let mut lengths: Vec<f64> = mol
            .bonds
            .iter()
            .filter_map(|b| {
                let (p, q) = (
                    mol.atoms.get(b.begin as usize)?,
                    mol.atoms.get(b.end as usize)?,
                );
                let d = (q.x - p.x).hypot(q.y - p.y);
                (d > 1e-6).then_some(d)
            })
            .collect();
        lengths.sort_by(f64::total_cmp);
        let len = self.bond_len();
        let s = if lengths.is_empty() {
            len
        } else {
            len / lengths[lengths.len() / 2]
        };
        let n = g.atoms.len() as f64;
        let old_cx = g.atoms.iter().map(|a| a.position.x).sum::<f64>() / n;
        let old_cy = g.atoms.iter().map(|a| a.position.y).sum::<f64>() / n;
        let new_cx = mol.atoms.iter().map(|a| a.x * s).sum::<f64>() / n;
        let new_cy = mol.atoms.iter().map(|a| a.y * s).sum::<f64>() / n;
        let ids: Vec<AtomId> = g.atoms.iter().map(|a| a.id).collect();
        for (atom, m) in g.atoms.iter_mut().zip(&mol.atoms) {
            atom.position = Point2D::new(m.x * s - new_cx + old_cx, m.y * s - new_cy + old_cy);
        }
        // Adopt RDKit's re-perceived wedges (narrow end at the stereocentre) for the new geometry.
        if g.bonds
            .iter()
            .any(|b| matches!(b.stereo, BondStereo::SolidWedge | BondStereo::HashedWedge))
        {
            for mb in &mol.bonds {
                let (Some(&u), Some(&v)) = (ids.get(mb.begin as usize), ids.get(mb.end as usize))
                else {
                    continue;
                };
                if let Some(sb) = g
                    .bonds
                    .iter_mut()
                    .find(|b| (b.begin == u && b.end == v) || (b.begin == v && b.end == u))
                {
                    let stereo = match mb.wedge {
                        chem_rdkit_bridge::WedgeKind::Wedge => BondStereo::SolidWedge,
                        chem_rdkit_bridge::WedgeKind::Hash => BondStereo::HashedWedge,
                        chem_rdkit_bridge::WedgeKind::Wavy => BondStereo::Wavy,
                        chem_rdkit_bridge::WedgeKind::None => {
                            if matches!(sb.stereo, BondStereo::SolidWedge | BondStereo::HashedWedge)
                            {
                                BondStereo::None
                            } else {
                                sb.stereo
                            }
                        }
                    };
                    if matches!(stereo, BondStereo::SolidWedge | BondStereo::HashedWedge) {
                        sb.begin = u;
                        sb.end = v;
                    }
                    sb.stereo = stereo;
                }
            }
        }
        Ok(format!(
            "CoordGen 2D cleanup: {} atoms rescaled to {len:.1} pt bonds",
            g.atoms.len()
        ))
    }

    /// Applies hover-hotkey / palette Draw actions (`organic_hover` keymap) atomically.
    /// Unknown actions are an explicit error (never a silent "recorded" no-op).
    pub fn apply_draw_action(
        &mut self,
        action: &str,
        target_id: Option<&str>,
    ) -> Result<EditReceipt, String> {
        let started = Instant::now();

        if action == "history.undo" || action == "history.redo" {
            return self.apply_history_step(action == "history.undo", true);
        }

        if action == "atom.toggle_number" || action == "view.toggle_atom_numbers" {
            let next_flag = !self.show_atom_numbers;
            let _ = self.set_layout_annotation_options(self.show_cip_labels, next_flag);
            return Ok(EditReceipt {
                ok: true,
                message: format!(
                    "Atom numbers {}",
                    if next_flag { "shown" } else { "hidden" }
                ),
                elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
                atoms: self.scene.atoms.len(),
                bonds: self.scene.bonds.len(),
                properties: self.properties.clone(),
                created: scheme_ops::SchemeSelection::default(),
            });
        }

        if action == "atom.properties_popover" {
            let msg = if let Some(raw) = target_id {
                let a_id = draw_ops::resolve_atom(&self.scene, raw)?;
                let atom = self
                    .scene
                    .atom(a_id)
                    .ok_or_else(|| format!("atom {a_id} not found"))?;
                let sup_note = self
                    .scene
                    .superatoms
                    .iter()
                    .find(|s| s.attachment_atom == a_id)
                    .map(|s| {
                        format!(
                            ", superatom={} ({})",
                            s.display_formula,
                            if s.collapsed { "collapsed" } else { "expanded" }
                        )
                    })
                    .unwrap_or_default();
                let iso_note = atom
                    .isotope
                    .map(|m| format!(", isotope={m}"))
                    .unwrap_or_default();
                format!(
                    "Atom {a_id}: element={}, charge={:+}, implicit_h={}, radical={}{iso_note}{sup_note}",
                    atom.element, atom.formal_charge, atom.implicit_h, atom.radical_electrons
                )
            } else {
                format!(
                    "Atom properties popover ready ({} atoms in active scene)",
                    self.scene.atoms.len()
                )
            };
            return Ok(EditReceipt {
                ok: true,
                message: msg,
                elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
                atoms: self.scene.atoms.len(),
                bonds: self.scene.bonds.len(),
                properties: self.properties.clone(),
                created: scheme_ops::SchemeSelection::default(),
            });
        }

        let len = self.bond_len();
        let mut next = self.scene.clone();
        let target = || target_id.ok_or_else(|| "hover an atom or bond first".to_owned());

        let message: String = match action {
            "structure.cleanup_2d" => self.cleanup_2d_into(&mut next)?,
            "structure.flip_horizontal" => {
                self.apply_op_to(&mut next, &DrawOp::Flip { horizontal: true })?
            }
            "structure.flip_vertical" => {
                self.apply_op_to(&mut next, &DrawOp::Flip { horizontal: false })?
            }
            "structure.clear" => self.apply_op_to(&mut next, &DrawOp::ClearCanvas)?,
            "atom.sprout_chair" => self.apply_op_to(
                &mut next,
                &DrawOp::SproutChair {
                    atom_id: target()?.to_owned(),
                },
            )?,
            "structure.insert_chair" => self.apply_op_to(
                &mut next,
                &DrawOp::InsertTemplate {
                    template_id: "chair".to_owned(),
                    x: None,
                    y: None,
                },
            )?,
            "structure.flip_chair_2d" => self.apply_op_to(
                &mut next,
                &DrawOp::FlipChair {
                    atom_id: target_id.map(str::to_owned),
                },
            )?,
            "superatom.expand" => self.apply_op_to(
                &mut next,
                &DrawOp::ExpandSuperatom {
                    atom_id: target_id.map(str::to_owned),
                },
            )?,
            "superatom.contract" => self.apply_op_to(
                &mut next,
                &DrawOp::ContractSuperatom {
                    atom_id: target_id.map(str::to_owned),
                },
            )?,
            "superatom.toggle_expand" => self.apply_op_to(
                &mut next,
                &DrawOp::ToggleSuperatomExpand {
                    atom_id: target_id.map(str::to_owned),
                },
            )?,
            "superatom.auto_abbreviate" => self.apply_op_to(&mut next, &DrawOp::AutoAbbreviate)?,
            "scheme.diff_reaction_step" => self.apply_op_to(
                &mut next,
                &DrawOp::DiffReactionStep {
                    reactant_atom_ids: None,
                    product_atom_ids: None,
                },
            )?,
            "atom.delete" => self.apply_op_to(
                &mut next,
                &DrawOp::EraseAtom {
                    atom_id: target()?.to_owned(),
                },
            )?,
            "bond.delete" => self.apply_op_to(
                &mut next,
                &DrawOp::EraseBond {
                    bond_id: target()?.to_owned(),
                },
            )?,
            "atom.charge_increment" | "atom.charge_decrement" => {
                let a = draw_ops::resolve_atom(&next, target()?)?;
                let delta = if action == "atom.charge_increment" {
                    1
                } else {
                    -1
                };
                let atom = next
                    .atoms
                    .iter_mut()
                    .find(|x| x.id == a)
                    .ok_or("atom vanished")?;
                if atom.element == "*" {
                    return Err("formal charge does not apply to abbreviations".into());
                }
                atom.formal_charge = (atom.formal_charge + delta).clamp(-4, 4);
                format!("{a} formal charge {:+}", atom.formal_charge)
            }
            _ => {
                if let Some(el) = action
                    .strip_prefix("atom.set_element.")
                    .or_else(|| action.strip_prefix("atom.set_superatom."))
                {
                    let a = draw_ops::resolve_atom(&next, target()?)?;
                    draw_ops::set_label(&mut next, Some(a), (0.0, 0.0), el, len)?
                } else if let Some(g) = action.strip_prefix("atom.set_generic.") {
                    let a = draw_ops::resolve_atom(&next, target()?)?;
                    draw_ops::set_generic(&mut next, a, g)?;
                    format!("{a} -> generic {g}")
                } else if let Some(n) = action.strip_prefix("atom.sprout_ring.") {
                    let size: usize = n.parse().map_err(|_| format!("bad ring size `{n}`"))?;
                    let ring = RingKind::saturated_of_size(size)
                        .ok_or_else(|| format!("unsupported ring size {size}"))?;
                    self.apply_op_to(
                        &mut next,
                        &DrawOp::RingOnAtom {
                            ring,
                            atom_id: target()?.to_owned(),
                        },
                    )?
                } else if let Some(kind) = action.strip_prefix("bond.fuse_ring.") {
                    let ring = match kind {
                        "benzene" => RingKind::Benzene,
                        "cyclopentadiene" => RingKind::Cyclopentadiene,
                        n => n
                            .parse::<usize>()
                            .ok()
                            .and_then(RingKind::saturated_of_size)
                            .ok_or_else(|| format!("unsupported fused ring `{n}`"))?,
                    };
                    self.apply_op_to(
                        &mut next,
                        &DrawOp::FuseRing {
                            ring,
                            bond_id: target()?.to_owned(),
                        },
                    )?
                } else if let Some(order_str) = action.strip_prefix("bond.set_order.") {
                    let b = draw_ops::resolve_bond(&next, target()?)?;
                    let order = match order_str {
                        "single" => BondOrder::Single,
                        "double" => BondOrder::Double,
                        "triple" => BondOrder::Triple,
                        "quadruple" => BondOrder::Quadruple,
                        other => return Err(format!("unsupported bond order `{other}`")),
                    };
                    let bond = next
                        .bonds
                        .iter_mut()
                        .find(|x| x.id == b)
                        .ok_or("bond vanished")?;
                    bond.order = order;
                    bond.stereo = BondStereo::None;
                    format!("{b} order -> {order_str}")
                } else if let Some(stereo_str) = action.strip_prefix("bond.set_style.") {
                    let b = draw_ops::resolve_bond(&next, target()?)?;
                    let target_stereo = match stereo_str {
                        "solid_wedge" => BondStereo::SolidWedge,
                        "hashed_wedge" => BondStereo::HashedWedge,
                        "bold" => BondStereo::Bold,
                        "dashed" => BondStereo::Dashed,
                        "wavy" => BondStereo::Wavy,
                        "front_undercut" => BondStereo::FrontUndercut,
                        other => return Err(format!("unsupported bond style `{other}`")),
                    };
                    let bond = next
                        .bonds
                        .iter_mut()
                        .find(|x| x.id == b)
                        .ok_or("bond vanished")?;
                    if bond.stereo == target_stereo
                        && matches!(
                            target_stereo,
                            BondStereo::SolidWedge | BondStereo::HashedWedge
                        )
                    {
                        std::mem::swap(&mut bond.begin, &mut bond.end);
                        format!("Flipped {stereo_str} on {b}")
                    } else {
                        bond.order = BondOrder::Single;
                        bond.stereo = target_stereo;
                        format!("Applied {stereo_str} on {b}")
                    }
                } else if let Some(off) = action.strip_prefix("bond.double_offset.") {
                    let b = draw_ops::resolve_bond(&next, target()?)?;
                    let offset = match off {
                        "left" => DoubleBondOffset::Left,
                        "centered" | "center" => DoubleBondOffset::Center,
                        "right" => DoubleBondOffset::Right,
                        other => return Err(format!("unsupported double-bond offset `{other}`")),
                    };
                    draw_ops::set_double_offset(&mut next, b, offset)?;
                    format!("{b} double-bond offset -> {off}")
                } else if let Some(tpl_id) = action.strip_prefix("structure.insert_template.") {
                    self.apply_op_to(
                        &mut next,
                        &DrawOp::InsertTemplate {
                            template_id: tpl_id.to_owned(),
                            x: None,
                            y: None,
                        },
                    )?
                } else {
                    return Err(format!("Unsupported draw action `{action}`"));
                }
            }
        };

        self.commit_scene(next, message, started)
    }

    /// Compiles full multi-representation bundle (`SceneIR` JSON, strict PDF 1.4, SVG, 600-DPI PNG,
    /// and pure-Rust Enhanced Metafile `EMF` with embedded `GDICOMMENT` scene JSON for Windows
    /// Office / Word / PowerPoint vector copy & lossless round-trip) ready for
    /// `chem_clipboard::copy_vector`.
    pub fn build_clipboard_payload(&mut self) -> Result<ClipboardPayload, String> {
        let style = self.active_style();
        let canonical_scene = self.scene.clone();
        let (display_scene, scene_json, pdf_1_4, svg, png_600dpi) =
            if self.show_cip_labels || self.show_atom_numbers {
                let compile_input = self.scene_for_compile();
                let opts = self.layout_options();
                let display_scene = compile_scene(&compile_input, &style, self.fonts_mut(), opts)
                    .map_err(|e| format!("layout compile failed: {e}"))?;
                let scene_json = to_canonical_json_string(&canonical_scene)
                    .map_err(|e| format!("scene JSON encode failed: {e}"))?
                    .into_bytes();
                let pdf_1_4 = render_pdf_1_4(&display_scene, &canonical_scene)
                    .map_err(|e| format!("chem-render PDF failed: {e}"))?;
                let svg = render_svg(&display_scene, &canonical_scene, &SvgOptions::default())
                    .map_err(|e| format!("chem-render SVG failed: {e}"))?
                    .into_bytes();
                let png_600dpi = render_png_600dpi(&display_scene, &canonical_scene)
                    .map_err(|e| format!("chem-render PNG failed: {e}"))?;
                (display_scene, scene_json, pdf_1_4, svg, png_600dpi)
            } else {
                let bundle = render_bundle(&canonical_scene, &style, self.fonts_mut())
                    .map_err(|e| format!("chem-render bundle failed: {e}"))?;
                (
                    bundle.display_scene,
                    bundle.scene_json,
                    bundle.pdf_1_4,
                    bundle.svg,
                    bundle.png_600dpi,
                )
            };

        let emf_bytes = encode_display_scene_emf(&display_scene, &scene_json)?;
        let payload = ClipboardPayload {
            scene_json,
            pdf_1_4,
            svg,
            png_600dpi,
            emf_plus_dual: Some(emf_bytes),
        };
        payload
            .validate()
            .map_err(|e| format!("clipboard payload validation failed: {e}"))?;
        Ok(payload)
    }

    /// Compiles the full multi-representation vector clipboard payload PLUS native binary `CDX`
    /// and `CDXML` interchange buffers so pasting into legacy chemical editors works seamlessly.
    pub fn build_clipboard_write_payload(
        &mut self,
    ) -> Result<chem_clipboard::ClipboardWritePayload, String> {
        let base = self.build_clipboard_payload()?;
        let mut write = chem_clipboard::ClipboardWritePayload::from(base);
        if let Ok(cdx_bytes) = chem_model::cdx::export_cdx(&self.scene)
            && !cdx_bytes.is_empty()
        {
            write = write.with_cdx(cdx_bytes);
        }
        if let Ok(cdxml_str) = chem_model::export::export_cdxml(&self.scene)
            && !cdxml_str.is_empty()
        {
            write = write.with_cdxml(cdxml_str);
        }
        Ok(write)
    }

    pub fn parse_copy_profile(profile: &str) -> Option<CopyProfile> {
        match profile {
            "universal_mac_pdf14" => Some(CopyProfile::UniversalMac),
            "ms_office_svg_first" => Some(CopyProfile::MsOfficeSvgFirst),
            _ => None,
        }
    }

    // =========================================================================
    // Multi-compound study (New / Select / Rename / Duplicate / Delete)
    // =========================================================================

    fn park_active(&mut self) {
        let slot = &mut self.slots[self.active_slot];
        slot.scene = std::mem::take(&mut self.scene);
        slot.undo = std::mem::take(&mut self.undo_stack);
        slot.redo = std::mem::take(&mut self.redo_stack);
        slot.label = self.properties.label.clone();
        slot.bruker = self.bruker.take();
        slot.multiplets = std::mem::take(&mut self.multiplets);
        slot.manual_peaks = std::mem::take(&mut self.manual_peaks);
        slot.assignments = std::mem::take(&mut self.assignments);
        slot.cached_rdkit_props = self.cached_rdkit_props.take();
        slot.persisted_spectrum = self.persisted_spectrum.take();
        slot.extra_spectra = std::mem::take(&mut self.extra_spectra);
        slot.active_extra_spectrum_id = self.active_extra_spectrum_id.take();
    }

    fn activate(&mut self, idx: usize) {
        self.active_slot = idx;
        let slot = &mut self.slots[idx];
        self.scene = std::mem::take(&mut slot.scene);
        self.undo_stack = std::mem::take(&mut slot.undo);
        self.redo_stack = std::mem::take(&mut slot.redo);
        self.bruker = slot.bruker.take();
        self.multiplets = std::mem::take(&mut slot.multiplets);
        self.manual_peaks = std::mem::take(&mut slot.manual_peaks);
        self.assignments = std::mem::take(&mut slot.assignments);
        self.cached_rdkit_props = slot.cached_rdkit_props.take();
        self.persisted_spectrum = slot.persisted_spectrum.take();
        self.extra_spectra = std::mem::take(&mut slot.extra_spectra);
        self.active_extra_spectrum_id = slot.active_extra_spectrum_id.take();
        self.properties.compound_id = slot.id.clone();
        self.properties.label = slot.label.clone();
        self.sync_active_style_from_scene();
        self.refresh_properties(false);
        self.sync_nmr1_snapshot();
    }

    fn slot_index(&self, id: &str) -> Result<usize, String> {
        self.slots
            .iter()
            .position(|s| s.id == id)
            .ok_or_else(|| format!("compound `{id}` not found"))
    }

    fn fresh_compound_id(&self) -> String {
        let mut n = self.slots.len() + 1;
        loop {
            let id = format!("cmpd_{n:03}");
            if !self.slots.iter().any(|s| s.id == id) {
                return id;
            }
            n += 1;
        }
    }

    pub fn document_name(&self) -> String {
        self.document_path
            .as_ref()
            .and_then(|p| p.file_name())
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_else(|| "Untitled Study.chemz".into())
    }

    pub fn study_state(&self, message: impl Into<String>) -> StudyStateDto {
        let compounds = self
            .slots
            .iter()
            .enumerate()
            .map(|(i, s)| {
                if i == self.active_slot {
                    let smiles = crate::v04_dto::clean_live_smiles(&self.properties.smiles)
                        .map(str::to_owned)
                        .or_else(|| {
                            let flat = draw_ops::flatten_superatoms(&self.scene);
                            if !flat.atoms.is_empty() && flat.atoms.len() <= 300 {
                                chem_model::naming::scene_to_smiles(&flat)
                            } else {
                                None
                            }
                        });
                    CompoundSummaryDto {
                        id: s.id.clone(),
                        label: self.properties.label.clone(),
                        formula: self.properties.formula.clone(),
                        atoms: self.scene.atoms.len(),
                        active: true,
                        smiles,
                    }
                } else {
                    let flat = draw_ops::flatten_superatoms(&s.scene);
                    let formula = if flat.atoms.is_empty() {
                        "—".to_owned()
                    } else {
                        draw_ops::composition_of(&flat).0.hill_formula()
                    };
                    let smiles = s
                        .cached_rdkit_props
                        .as_ref()
                        .and_then(|c| crate::v04_dto::clean_live_smiles(&c.smiles))
                        .map(str::to_owned)
                        .or_else(|| {
                            if !flat.atoms.is_empty() && flat.atoms.len() <= 300 {
                                chem_model::naming::scene_to_smiles(&flat)
                            } else {
                                None
                            }
                        });
                    CompoundSummaryDto {
                        id: s.id.clone(),
                        label: s.label.clone(),
                        formula,
                        atoms: s.scene.atoms.len(),
                        active: false,
                        smiles,
                    }
                }
            })
            .collect();
        StudyStateDto {
            document_name: self.document_name(),
            document_path: self
                .document_path
                .as_ref()
                .map(|p| p.to_string_lossy().into_owned()),
            active_id: self.slots[self.active_slot].id.clone(),
            compounds,
            properties: self.properties.clone(),
            spectra: self
                .bruker
                .as_ref()
                .map(|s| build_spectra_dto(s, &self.manual_peaks, 0.0)),
            dirty: self.dirty,
            message: message.into(),
        }
    }

    pub fn is_dirty(&self) -> bool {
        self.dirty
    }

    pub fn mark_clean(&mut self) {
        self.dirty = false;
        self.last_autosave_at = None;
        self.autosave_epoch = self.autosave_epoch.wrapping_add(1);
    }

    /// `+ New Compound` (`⌘N`): appends a blank compound to the study and switches to it.
    pub fn new_compound(&mut self) -> StudyStateDto {
        let label = format!("Compound {}", self.slots.len() + 1);
        self.push_study_undo(format!("Add {label}"));
        self.park_active();
        let id = self.fresh_compound_id();
        self.slots.push(CompoundSlot {
            id,
            label: label.clone(),
            scene: SceneGraph::new(&self.active_style_id),
            undo: Vec::new(),
            redo: Vec::new(),
            bruker: None,
            multiplets: Vec::new(),
            manual_peaks: Vec::new(),
            assignments: Vec::new(),
            cached_rdkit_props: None,
            persisted_spectrum: None,
            extra_spectra: Vec::new(),
            active_extra_spectrum_id: None,
            characterization: None,
            salt_forms: Vec::new(),
            spectrum_views: BTreeMap::new(),
        });
        self.activate(self.slots.len() - 1);
        self.mark_dirty();
        self.study_state(format!("Added {label}"))
    }

    pub fn select_compound(&mut self, id: &str) -> Result<StudyStateDto, String> {
        let idx = self.slot_index(id)?;
        if idx != self.active_slot {
            self.park_active();
            self.activate(idx);
            self.last_select_seq = self.next_history_seq();
        }
        Ok(self.study_state(format!("Switched to {}", self.properties.label)))
    }

    pub fn rename_compound(&mut self, id: &str, label: &str) -> Result<StudyStateDto, String> {
        let label = label.trim();
        if label.is_empty() {
            return Err("compound label cannot be empty".into());
        }
        let idx = self.slot_index(id)?;
        let current_label = if idx == self.active_slot {
            self.properties.label.as_str()
        } else {
            self.slots[idx].label.as_str()
        };
        if current_label == label {
            return Ok(self.study_state(format!("Renamed to {label}")));
        }
        self.push_study_undo(format!("Rename {current_label} -> {label}"));
        self.slots[idx].label = label.to_owned();
        if idx == self.active_slot {
            self.properties.label = label.to_owned();
        }
        self.mark_dirty();
        Ok(self.study_state(format!("Renamed to {label}")))
    }

    pub fn duplicate_compound(&mut self, id: &str) -> Result<StudyStateDto, String> {
        let idx = self.slot_index(id)?;
        self.push_study_undo(format!("Duplicate {}", self.slots[idx].label));
        self.park_active();
        let src = self.slots[idx].clone();
        let new_id = self.fresh_compound_id();
        let label = format!("{} (copy)", src.label);
        let assignments = src
            .assignments
            .into_iter()
            .map(|mut link| {
                link.id = Uuid::now_v7();
                link.compound_id = new_id.clone();
                link
            })
            .collect();
        self.slots.insert(
            idx + 1,
            CompoundSlot {
                id: new_id,
                label: label.clone(),
                scene: src.scene,
                undo: Vec::new(),
                redo: Vec::new(),
                bruker: src.bruker,
                multiplets: src.multiplets,
                manual_peaks: src.manual_peaks,
                assignments,
                cached_rdkit_props: src.cached_rdkit_props,
                persisted_spectrum: src.persisted_spectrum,
                extra_spectra: src.extra_spectra,
                active_extra_spectrum_id: src.active_extra_spectrum_id,
                characterization: src.characterization,
                salt_forms: src.salt_forms,
                spectrum_views: src.spectrum_views,
            },
        );
        self.activate(idx + 1);
        self.mark_dirty();
        Ok(self.study_state(format!("Duplicated as {label}")))
    }

    pub fn delete_compound(&mut self, id: &str) -> Result<StudyStateDto, String> {
        if self.slots.len() <= 1 {
            return Err(
                "A study keeps at least one compound (use New Blank Canvas to clear it)".into(),
            );
        }
        let idx = self.slot_index(id)?;
        let removed_label = if idx == self.active_slot {
            self.properties.label.clone()
        } else {
            self.slots[idx].label.clone()
        };
        self.push_study_undo(format!("Delete {removed_label}"));
        let prev_active = self.active_slot;
        self.park_active();
        let removed = self.slots.remove(idx);
        let next = if idx < prev_active {
            prev_active - 1
        } else if idx > prev_active {
            prev_active
        } else {
            idx.min(self.slots.len() - 1)
        };
        self.activate(next);
        self.mark_dirty();
        Ok(self.study_state(format!("Deleted {}", removed.label)))
    }

    /// Reorders study compounds to match `ordered_ids` (must be an exact permutation of existing
    /// compound IDs). Preserves the active compound selection and pushes one study-level undo step.
    pub fn reorder_compounds(&mut self, ordered_ids: &[String]) -> Result<StudyStateDto, String> {
        if ordered_ids.len() != self.slots.len() {
            return Err(format!(
                "reorder requires all {} compound IDs (got {})",
                self.slots.len(),
                ordered_ids.len()
            ));
        }
        let mut seen = std::collections::BTreeSet::new();
        for id in ordered_ids {
            if !seen.insert(id.as_str()) {
                return Err(format!("duplicate compound ID `{id}` in reorder list"));
            }
            let _ = self.slot_index(id)?;
        }
        let unchanged = self
            .slots
            .iter()
            .zip(ordered_ids.iter())
            .all(|(s, id)| s.id == *id);
        if unchanged {
            return Ok(self.study_state("Compound order unchanged"));
        }

        self.push_study_undo("Reorder compounds");
        let active_id = self.slots[self.active_slot].id.clone();
        self.park_active();

        let mut by_id: BTreeMap<String, CompoundSlot> = self
            .slots
            .drain(..)
            .map(|s| (s.id.clone(), s))
            .collect();
        let mut reordered = Vec::with_capacity(ordered_ids.len());
        for id in ordered_ids {
            if let Some(slot) = by_id.remove(id) {
                reordered.push(slot);
            }
        }
        self.slots = reordered;
        let new_active = self
            .slots
            .iter()
            .position(|s| s.id == active_id)
            .unwrap_or(0);
        self.activate(new_active);
        self.mark_dirty();
        Ok(self.study_state("Reordered compounds"))
    }

    // =========================================================================
    // Multi-Spectrum per Compound (`1H`, `13C`, `DEPT-135`, `19F`, `31P`, 2D, `LC-MS`)
    // =========================================================================

    fn fresh_spectrum_id(&self, nucleus: &str) -> String {
        let clean: String = nucleus
            .trim()
            .trim_matches(['<', '>'])
            .chars()
            .filter(|c| c.is_ascii_alphanumeric() || *c == '_' || *c == '-')
            .collect();
        let suffix = if clean.is_empty() { "1D" } else { &clean };
        let mut n = 1usize;
        loop {
            let candidate = format!("spec_{n:02}_{suffix}");
            let used = self
                .bruker
                .as_ref()
                .is_some_and(|s| s.spectrum_id == candidate)
                || self
                    .persisted_spectrum
                    .as_ref()
                    .is_some_and(|s| s.meta.id == candidate)
                || self.extra_spectra.iter().any(|s| s.id == candidate);
            if !used {
                return candidate;
            }
            n += 1;
        }
    }

    /// Parks the active compound's current 1D spectrum (`self.bruker` or `self.persisted_spectrum`,
    /// together with its multiplets & manual peaks) into `self.extra_spectra` when another spectrum
    /// is about to become active.
    fn park_active_1d_into_extra(&mut self) {
        if let Some(prev) = self.bruker.take() {
            let mults = std::mem::take(&mut self.multiplets);
            let manual_peaks = std::mem::take(&mut self.manual_peaks);
            let rec = compound_spectrum_record_from_session(prev, mults, manual_peaks);
            if let Some(pos) = self.extra_spectra.iter().position(|e| e.id == rec.id) {
                self.extra_spectra[pos] = rec;
            } else {
                self.extra_spectra.push(rec);
            }
        } else if let Some(mut prev_persisted) = self.persisted_spectrum.take() {
            let mults = std::mem::take(&mut self.multiplets);
            let manual_peaks = std::mem::take(&mut self.manual_peaks);
            prev_persisted.multiplets = mults.clone();
            let rec = compound_spectrum_record_from_persisted(prev_persisted, mults, manual_peaks);
            if let Some(pos) = self.extra_spectra.iter().position(|e| e.id == rec.id) {
                self.extra_spectra[pos] = rec;
            } else {
                self.extra_spectra.push(rec);
            }
        }
    }

    /// Lists all spectra attached to `compound_id` (or the active compound when `None`), covering
    /// `1H`, `13C`, `DEPT-135`, `19F`, `31P`, 2D (`HSQC`/`HMBC`/`COSY`/`NOESY`), and `LC-MS`.
    pub fn list_compound_spectra(
        &self,
        compound_id: Option<&str>,
    ) -> Result<Vec<CompoundSpectrumSummaryDto>, String> {
        let idx = match compound_id.map(str::trim).filter(|s| !s.is_empty()) {
            Some(cid) => self.slot_index(cid)?,
            None => self.active_slot,
        };
        let cid = self.slots[idx].id.clone();
        let (bruker_opt, persisted_opt, extras, active_extra_id) = if idx == self.active_slot {
            (
                self.bruker.as_ref(),
                self.persisted_spectrum.as_ref(),
                self.extra_spectra.as_slice(),
                self.active_extra_spectrum_id.as_deref(),
            )
        } else {
            let slot = &self.slots[idx];
            (
                slot.bruker.as_ref(),
                slot.persisted_spectrum.as_ref(),
                slot.extra_spectra.as_slice(),
                slot.active_extra_spectrum_id.as_deref(),
            )
        };

        let mut out = Vec::new();
        let primary_active = active_extra_id.is_none();
        if let Some(sess) = bruker_opt {
            out.push(CompoundSpectrumSummaryDto {
                id: sess.spectrum_id.clone(),
                compound_id: cid.clone(),
                name: sess.name.clone(),
                dimension: "1d".to_owned(),
                nucleus: sess.exp.acqus.nuc1.clone(),
                experiment: None,
                spectrometer_mhz: sess.processed.sf_mhz,
                solvent: (!sess.exp.acqus.solvent.trim().is_empty())
                    .then(|| sess.exp.acqus.solvent.clone()),
                pulprog: (!sess.exp.acqus.pulprog.trim().is_empty())
                    .then(|| sess.exp.acqus.pulprog.clone()),
                vendor: "bruker".to_owned(),
                source_path: sess.public_source_path(),
                active: primary_active,
            });
        } else if let Some(pers) = persisted_opt {
            out.push(CompoundSpectrumSummaryDto {
                id: pers.meta.id.clone(),
                compound_id: cid.clone(),
                name: pers.meta.id.clone(),
                dimension: "1d".to_owned(),
                nucleus: pers.meta.nucleus.clone(),
                experiment: None,
                spectrometer_mhz: pers.meta.spectrometer_mhz,
                solvent: pers.meta.solvent.clone(),
                pulprog: pers.meta.pulse_program.clone(),
                vendor: pers.meta.vendor.clone(),
                // Security (AR-V05-1 P1-1): persisted `.chemz` `raw_ref` is untrusted metadata,
                // never a live filesystem path.
                source_path: None,
                active: primary_active,
            });
        }

        for rec in extras {
            let is_active = active_extra_id == Some(rec.id.as_str());
            out.push(spectrum_summary_from_record(&cid, rec, is_active));
        }

        Ok(out)
    }

    /// Attaches an additional spectrum (`1H`, `13C`, `DEPT-135`, `19F`, `31P`, 2D NMR, or `LC-MS`)
    /// onto the active compound (updating in-place if the `id` already exists) with undo support.
    pub fn attach_compound_spectrum(
        &mut self,
        mut record: CompoundSpectrumRecord,
    ) -> Result<Vec<CompoundSpectrumSummaryDto>, String> {
        if record.id.trim().is_empty() {
            record.id = self.fresh_spectrum_id(&record.nucleus);
        }
        self.push_nmr_list_undo(format!("Attach spectrum {}", record.name));
        if let Some(pos) = self.extra_spectra.iter().position(|e| e.id == record.id) {
            self.extra_spectra[pos] = record;
        } else {
            self.extra_spectra.push(record);
        }
        self.mark_dirty();
        self.list_compound_spectra(None)
    }

    /// Attaches an additional spectrum onto either `compound_id` (if specified and present) or
    /// the active compound slot, reusing [`Self::attach_compound_spectrum`] for the active slot.
    pub fn attach_compound_spectrum_for(
        &mut self,
        compound_id: Option<&str>,
        mut record: CompoundSpectrumRecord,
    ) -> Result<Vec<CompoundSpectrumSummaryDto>, String> {
        let target_idx = match compound_id.map(str::trim).filter(|s| !s.is_empty()) {
            Some(cid) => self.slot_index(cid)?,
            None => self.active_slot,
        };
        if target_idx == self.active_slot {
            return self.attach_compound_spectrum(record);
        }
        if record.id.trim().is_empty() {
            record.id = self.fresh_spectrum_id(&record.nucleus);
        }
        let target_cid = self.slots[target_idx].id.clone();
        let slot = &mut self.slots[target_idx];
        if let Some(pos) = slot.extra_spectra.iter().position(|e| e.id == record.id) {
            slot.extra_spectra[pos] = record;
        } else {
            slot.extra_spectra.push(record);
        }
        self.mark_dirty();
        self.list_compound_spectra(Some(&target_cid))
    }

    /// Removes a spectrum (active or extra) from the active compound cleanly with undo support.
    pub fn remove_compound_spectrum(
        &mut self,
        spectrum_id: &str,
    ) -> Result<Vec<CompoundSpectrumSummaryDto>, String> {
        let target = spectrum_id.trim();
        let is_active_bruker = self
            .bruker
            .as_ref()
            .is_some_and(|s| s.spectrum_id == target);
        let is_active_persisted = self
            .persisted_spectrum
            .as_ref()
            .is_some_and(|s| s.meta.id == target);
        let extra_pos = self.extra_spectra.iter().position(|e| e.id == target);

        if !is_active_bruker && !is_active_persisted && extra_pos.is_none() {
            return Err(format!("spectrum `{spectrum_id}` not found on active compound"));
        }

        self.push_nmr_list_undo(format!("Remove spectrum {target}"));
        if is_active_bruker {
            self.bruker = None;
            self.multiplets.clear();
            self.manual_peaks.clear();
        } else if is_active_persisted {
            self.persisted_spectrum = None;
            self.multiplets.clear();
            self.manual_peaks.clear();
        } else if let Some(pos) = extra_pos {
            self.extra_spectra.remove(pos);
            if self.active_extra_spectrum_id.as_deref() == Some(target) {
                self.active_extra_spectrum_id = None;
            }
        }
        self.assignments.retain(|l| l.spectrum_id != target);
        self.mark_dirty();
        self.list_compound_spectra(None)
    }

    /// Switches the active compound's selected spectrum by `spectrum_id` (cleanly parking the
    /// prior 1D spectrum + multiplets + manual peaks and restoring the selected 1D, 2D, or LC-MS
    /// entry without losing state).
    pub fn select_compound_spectrum(
        &mut self,
        spectrum_id: &str,
    ) -> Result<SelectCompoundSpectrumResultDto, String> {
        let target = spectrum_id.trim();
        let cid = self.active_compound_id().to_owned();

        // Already the active primary 1D spectrum?
        if let Some(sess) = self.bruker.as_ref()
            && sess.spectrum_id == target
        {
            self.active_extra_spectrum_id = None;
            let dto = build_spectra_dto(sess, &self.manual_peaks, 0.0);
            return Ok(SelectCompoundSpectrumResultDto {
                ok: true,
                spectrum_id: sess.spectrum_id.clone(),
                compound_id: cid,
                dimension: "1d".to_owned(),
                experiment: None,
                source_path: sess.public_source_path(),
                spectra_1d: Some(dto),
                message: format!("Selected 1D spectrum {}", sess.name),
            });
        }
        if let Some(pers) = self.persisted_spectrum.as_ref()
            && pers.meta.id == target
        {
            self.active_extra_spectrum_id = None;
            return Ok(SelectCompoundSpectrumResultDto {
                ok: true,
                spectrum_id: pers.meta.id.clone(),
                compound_id: cid,
                dimension: "1d".to_owned(),
                experiment: None,
                // Security (AR-V05-1 P1-1): persisted `.chemz` `raw_ref` is untrusted metadata.
                source_path: None,
                spectra_1d: None,
                message: format!("Selected persisted 1D spectrum {}", pers.meta.id),
            });
        }

        let Some(pos) = self.extra_spectra.iter().position(|e| e.id == target) else {
            return Err(format!("spectrum `{spectrum_id}` not found on active compound"));
        };

        let kind = self.extra_spectra[pos].kind;
        if kind != CompoundSpectrumKind::Nmr1D {
            let rec = &self.extra_spectra[pos];
            let dim = match kind {
                CompoundSpectrumKind::Nmr2D => "2d",
                CompoundSpectrumKind::LcMs => "lcms",
                CompoundSpectrumKind::Nmr1D => unreachable!(),
            };
            let id_owned = rec.id.clone();
            let name_owned = rec.name.clone();
            let exp_owned = rec.experiment.clone();
            let path_owned = rec.source_path.clone();
            self.active_extra_spectrum_id = Some(id_owned.clone());
            return Ok(SelectCompoundSpectrumResultDto {
                ok: true,
                spectrum_id: id_owned,
                compound_id: cid,
                dimension: dim.to_owned(),
                experiment: exp_owned,
                source_path: path_owned,
                spectra_1d: None,
                message: format!("Selected {dim} dataset {name_owned}"),
            });
        }

        // Validate BEFORE removing `chosen` or parking the active 1D spectrum so selecting a
        // metadata-only 1D entry never deletes `chosen` or wipes the currently active 1D spectrum.
        if self.extra_spectra[pos].live_1d.is_none() && self.extra_spectra[pos].persisted.is_none() {
            return Err(format!(
                "1D spectrum `{}` has neither live session nor persisted data",
                self.extra_spectra[pos].name
            ));
        }

        // Switching to a parked 1D spectrum: park the current active 1D spectrum first!
        let mut chosen = self.extra_spectra.remove(pos);
        self.park_active_1d_into_extra();
        self.active_extra_spectrum_id = None;

        let chosen_id = chosen.id.clone();
        let chosen_name = chosen.name.clone();
        let mut restored_mults = chosen.multiplets;
        let restored_peaks = chosen.manual_peaks;

        if let Some(sess) = chosen.live_1d.take() {
            let public_path = sess.public_source_path();
            let dto = build_spectra_dto(&sess, &restored_peaks, 0.0);
            self.bruker = Some(sess);
            self.sync_nmr1_snapshot();
            self.persisted_spectrum = None;
            self.multiplets = restored_mults;
            self.manual_peaks = restored_peaks;
            return Ok(SelectCompoundSpectrumResultDto {
                ok: true,
                spectrum_id: chosen_id,
                compound_id: cid,
                dimension: "1d".to_owned(),
                experiment: None,
                source_path: public_path,
                spectra_1d: Some(dto),
                message: format!("Switched to 1D spectrum {chosen_name}"),
            });
        }

        if let Some(mut spec_rec) = chosen.persisted.take() {
            spec_rec.meta.raw_ref = None;
            if restored_mults.is_empty() && !spec_rec.multiplets.is_empty() {
                restored_mults = spec_rec.multiplets.clone();
            }
            match restore_bruker_session_from_record(&mut self.pipeline, &spec_rec) {
                Ok(sess) => {
                    rederive_multiplet_bins_if_needed(
                        &mut restored_mults,
                        &sess.processed,
                        spec_rec.recipe.zero_fill_size,
                    );
                    let public_path = sess.public_source_path();
                    let dto = build_spectra_dto(&sess, &restored_peaks, 0.0);
                    self.bruker = Some(sess);
                    self.sync_nmr1_snapshot();
                    self.persisted_spectrum = None;
                    self.multiplets = restored_mults;
                    self.manual_peaks = restored_peaks;
                    return Ok(SelectCompoundSpectrumResultDto {
                        ok: true,
                        spectrum_id: chosen_id,
                        compound_id: cid,
                        dimension: "1d".to_owned(),
                        experiment: None,
                        source_path: public_path,
                        spectra_1d: Some(dto),
                        message: format!("Switched to 1D spectrum {chosen_name}"),
                    });
                }
                Err(_) => {
                    self.bruker = None;
                    self.sync_nmr1_snapshot();
                    self.persisted_spectrum = Some(spec_rec);
                    self.multiplets = restored_mults;
                    self.manual_peaks = restored_peaks;
                    return Ok(SelectCompoundSpectrumResultDto {
                        ok: true,
                        spectrum_id: chosen_id,
                        compound_id: cid,
                        dimension: "1d".to_owned(),
                        experiment: None,
                        source_path: None,
                        spectra_1d: None,
                        message: format!("Selected persisted 1D spectrum {chosen_name}"),
                    });
                }
            }
        }

        Err(format!(
            "1D spectrum `{chosen_name}` has neither live session nor persisted data"
        ))
    }

    fn build_study_for_save(&mut self, title: String) -> Study {
        let style = self.active_style();
        self.refresh_properties(chem_rdkit_bridge::is_loaded());
        let preview_svg = if scheme_ops::fragment_is_empty(&self.scene) {
            None
        } else {
            let scene = self.scene.clone();
            render_preview_svg(&scene, &style, self.fonts_mut()).ok()
        };

        let mut study = Study::new(title);
        study.style.active_style_id = style.id.clone();
        study.preview_svg = preview_svg;
        for (i, slot) in self.slots.iter().enumerate() {
            let (scene, label, bruker_opt, multiplets, assignments, persisted_opt, extra_spectra) =
                if i == self.active_slot {
                    (
                        self.scene.clone(),
                        self.properties.label.clone(),
                        self.bruker.as_ref(),
                        &self.multiplets,
                        &self.assignments,
                        self.persisted_spectrum.as_ref(),
                        &self.extra_spectra,
                    )
                } else {
                    (
                        slot.scene.clone(),
                        slot.label.clone(),
                        slot.bruker.as_ref(),
                        &slot.multiplets,
                        &slot.assignments,
                        slot.persisted_spectrum.as_ref(),
                        &slot.extra_spectra,
                    )
                };
            let mut compound = Compound::new(&slot.id, &label, scene);
            if i == self.active_slot && !self.properties.smiles.is_empty() {
                compound.meta.smiles = Some(self.properties.smiles.clone());
                compound.meta.inchi_key = Some(self.properties.inchi_key.clone());
                compound.meta.molecular_weight = Some(self.properties.ciaaw_mw);
                compound.meta.exact_mass = Some(self.properties.codata_exact_mass);
            } else if let Some(ref cached) = slot.cached_rdkit_props
                && !cached.smiles.is_empty()
            {
                compound.meta.smiles = Some(cached.smiles.clone());
                compound.meta.inchi_key = Some(cached.inchi_key.clone());
                compound.meta.molecular_weight = Some(cached.ciaaw_mw);
                compound.meta.exact_mass = Some(cached.codata_exact_mass);
            }
            let flat = draw_ops::flatten_superatoms(&compound.structure);
            if !flat.atoms.is_empty() {
                compound.meta.formula = Some(draw_ops::composition_of(&flat).0.hill_formula());
            }

            // Collect all valid multiplets across active + extra spectra so assignments to any
            // compound spectrum survive save without premature pruning.
            let mut all_multiplets = multiplets.clone();
            for extra in extra_spectra {
                all_multiplets.extend(extra.multiplets.iter().cloned());
                if let Some(ref pers) = extra.persisted {
                    all_multiplets.extend(pers.multiplets.iter().cloned());
                }
            }
            let mut pruned_assignments = assignments.clone();
            prune_assignments_against(&compound.structure, &all_multiplets, &mut pruned_assignments);
            compound.assignments = pruned_assignments;
            compound.meta.characterization = slot.characterization.clone();
            compound.meta.salt_forms = slot.salt_forms.clone();
            compound.meta.spectrum_views = slot.spectrum_views.clone();

            for extra_rec in extra_spectra {
                let rec = spectrum_record_from_compound_extra(extra_rec);
                compound.spectra.insert(rec.meta.id.clone(), rec);
            }
            if let Some(session) = bruker_opt {
                let record = spectrum_record_from_session(session, multiplets);
                compound.spectra.insert(record.meta.id.clone(), record);
            } else if let Some(persisted) = persisted_opt {
                let mut rec = persisted.clone();
                rec.multiplets = multiplets.clone();
                compound.spectra.insert(rec.meta.id.clone(), rec);
            }

            study.insert_compound(compound);
        }
        study
    }

    /// Atomic save of EVERY compound (including per-compound spectra, DSP recipes, multiplets,
    /// raw Bruker files, and assignments) to a `.chem/` package or `.chemz` ZIP.
    pub fn save_document(&mut self, path: &Path) -> Result<ActionReceipt, String> {
        let started = Instant::now();
        let title = path
            .file_stem()
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_else(|| "BondSmith Study".into());
        let study = self.build_study_for_save(title);

        let is_zip = path
            .extension()
            .and_then(|e| e.to_str())
            .map(|e| e.eq_ignore_ascii_case("chemz") || e.eq_ignore_ascii_case("bchem"))
            .unwrap_or(false);
        if let Some(parent) = path.parent() {
            let _ = std::fs::create_dir_all(parent);
        }
        if is_zip {
            save_chemz(&study, path).map_err(|e| format!("save_chemz failed: {e}"))?;
        } else {
            save_chem_dir(&study, path).map_err(|e| format!("save_chem_dir failed: {e}"))?;
        }
        self.document_path = Some(path.to_path_buf());
        self.dirty = false;
        self.last_autosave_at = None;
        self.autosave_epoch = self.autosave_epoch.wrapping_add(1);
        if self.autosave_enabled && !self.recovery_pending {
            let _ = match self.autosave_dir_override.as_deref() {
                Some(dir) => Self::discard_autosave_recovery_in(dir),
                None => default_autosave_recovery_dir()
                    .and_then(|dir| Self::discard_autosave_recovery_in(&dir)),
            };
        }

        Ok(ActionReceipt {
            ok: true,
            message: format!(
                "Saved {} ({} compound{}) to {}",
                self.document_name(),
                self.slots.len(),
                if self.slots.len() == 1 { "" } else { "s" },
                path.display()
            ),
            elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
        })
    }

    // =========================================================================
    // Atomic Crash-Recovery Autosave (`0600` Private Per-User Recovery Dir)
    // =========================================================================

    /// Prepares an owned crash-recovery payload under `EngineCore` so async Tauri callers can
    /// perform ZIP DEFLATE compression + `fsync` off-lock, then commit atomically under lock
    /// via [`Self::commit_staged_autosave`] only if `autosave_epoch` has not advanced.
    /// Returns `Ok(None)` when the study is clean or an unacknowledged crash recovery is pending.
    pub fn prepare_autosave_payload(
        &mut self,
        recovery_dir: Option<&Path>,
    ) -> Result<Option<PreparedAutosavePayload>, String> {
        if self.recovery_pending || !self.dirty {
            return Ok(None);
        }
        let target_dir = match recovery_dir {
            Some(d) => d.to_path_buf(),
            None => match self.autosave_dir_override.clone() {
                Some(d) => d,
                None => default_autosave_recovery_dir()?,
            },
        };
        let doc_name = self.document_name();
        let doc_path = self
            .document_path
            .as_ref()
            .map(|p| p.to_string_lossy().into_owned());
        let compound_count = self.slots.len();
        let study = self.build_study_for_save(doc_name.clone());
        Ok(Some(PreparedAutosavePayload {
            recovery_dir: target_dir,
            study,
            doc_name,
            doc_path,
            compound_count,
            epoch: self.autosave_epoch,
        }))
    }

    /// Commits a previously staged crash-recovery snapshot (created off-lock by
    /// [`stage_autosave_payload`]) into `recovery_dir`, aborting cleanly without touching
    /// `autosave.chemz` if the study was saved/cleaned/opened/discarded or recovery is pending.
    pub fn commit_staged_autosave(
        &mut self,
        staged: StagedAutosaveFiles,
    ) -> Result<AutosaveRecoveryInfoDto, String> {
        if self.recovery_pending || !self.dirty || self.autosave_epoch != staged.epoch {
            return Ok(empty_autosave_recovery_info());
        }
        let info = commit_staged_autosave_files(staged)?;
        self.autosave_epoch = self.autosave_epoch.wrapping_add(1);
        self.last_autosave_at = Some(Instant::now());
        Ok(info)
    }

    /// Atomically writes a crash-recovery snapshot (`autosave.chemz` + `autosave.meta.json`)
    /// into the private per-user recovery directory with `0600` permissions on Unix.
    /// Refuses (no-op) when `recovery_pending` is true or `!self.dirty`.
    /// Does NOT clear `self.dirty` or alter `self.document_path`.
    pub fn write_autosave_snapshot(&mut self) -> Result<AutosaveRecoveryInfoDto, String> {
        let dir = match self.autosave_dir_override.clone() {
            Some(d) => d,
            None => default_autosave_recovery_dir()?,
        };
        self.write_autosave_snapshot_in(&dir)
    }

    /// Writes a crash-recovery snapshot into an explicit `recovery_dir` (atomic rename + `0600`
    /// file permissions on Unix, `0700` directory permissions on Unix).
    /// Returns a no-op (`has_recovery: false`) when `recovery_pending` is true or `!self.dirty`.
    pub fn write_autosave_snapshot_in(
        &mut self,
        recovery_dir: &Path,
    ) -> Result<AutosaveRecoveryInfoDto, String> {
        let Some(payload) = self.prepare_autosave_payload(Some(recovery_dir))? else {
            return Ok(empty_autosave_recovery_info());
        };
        let staged = stage_autosave_payload(payload)?;
        self.commit_staged_autosave(staged)
    }

    /// Checks whether a valid crash-recovery snapshot exists in the private per-user recovery dir.
    pub fn check_autosave_recovery(&self) -> Result<AutosaveRecoveryInfoDto, String> {
        let dir = match self.autosave_dir_override.as_deref() {
            Some(d) => d.to_path_buf(),
            None => default_autosave_recovery_dir()?,
        };
        Self::check_autosave_recovery_in(&dir)
    }

    /// Checks for a crash-recovery snapshot inside an explicit `recovery_dir`.
    pub fn check_autosave_recovery_in(
        recovery_dir: &Path,
    ) -> Result<AutosaveRecoveryInfoDto, String> {
        reject_symlink_and_ancestors(recovery_dir)?;
        let snap_path = recovery_dir.join(AUTOSAVE_SNAPSHOT_FILE);
        let meta_path = recovery_dir.join(AUTOSAVE_META_FILE);
        let snap_meta = match std::fs::symlink_metadata(&snap_path) {
            Ok(m) => m,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
                return Ok(empty_autosave_recovery_info());
            }
            Err(e) => {
                return Err(format!(
                    "inspect recovery snapshot {}: {e}",
                    snap_path.display()
                ));
            }
        };
        if snap_meta.file_type().is_symlink() {
            return Err(format!(
                "refusing to use symlink path `{}` for recovery data",
                snap_path.display()
            ));
        }
        if !snap_meta.file_type().is_file() {
            return Ok(empty_autosave_recovery_info());
        }
        let byte_size = snap_meta.len();
        if byte_size == 0 {
            return Ok(empty_autosave_recovery_info());
        }

        let meta_opt = match std::fs::symlink_metadata(&meta_path) {
            Ok(m) if !m.file_type().is_symlink() && m.file_type().is_file() => {
                read_file_bounded(&meta_path, 1024 * 1024)
                    .ok()
                    .and_then(|bytes| serde_json::from_slice::<AutosaveMetaSidecar>(&bytes).ok())
            }
            _ => None,
        };

        Ok(AutosaveRecoveryInfoDto {
            has_recovery: true,
            recovery_path: Some(snap_path.to_string_lossy().into_owned()),
            document_name: meta_opt
                .as_ref()
                .map(|m| m.document_name.clone())
                .or_else(|| Some("Recovered Study.chemz".to_owned())),
            saved_at_iso: meta_opt.as_ref().map(|m| m.saved_at_iso.clone()),
            compound_count: meta_opt.as_ref().map_or(1, |m| m.compound_count),
            byte_size,
        })
    }

    /// Restores the crash-recovery snapshot from the private per-user recovery directory.
    /// Restores the original `document_path` (if any), clears `recovery_pending`, and marks
    /// `self.dirty = true` so `⌘S` saves back to the user's real document instead of recovery.
    pub fn restore_autosave_recovery(&mut self) -> Result<StudyStateDto, String> {
        let dir = match self.autosave_dir_override.clone() {
            Some(d) => d,
            None => default_autosave_recovery_dir()?,
        };
        self.restore_autosave_recovery_in(&dir)
    }

    /// Restores a crash-recovery snapshot from an explicit `recovery_dir`.
    pub fn restore_autosave_recovery_in(
        &mut self,
        recovery_dir: &Path,
    ) -> Result<StudyStateDto, String> {
        reject_symlink_and_ancestors(recovery_dir)?;
        let snap_path = recovery_dir.join(AUTOSAVE_SNAPSHOT_FILE);
        let meta_path = recovery_dir.join(AUTOSAVE_META_FILE);
        let snap_meta = match std::fs::symlink_metadata(&snap_path) {
            Ok(m) => m,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
                return Err("No autosave recovery snapshot found".to_owned());
            }
            Err(e) => {
                return Err(format!(
                    "inspect recovery snapshot {}: {e}",
                    snap_path.display()
                ));
            }
        };
        if snap_meta.file_type().is_symlink() {
            return Err(format!(
                "refusing to use symlink path `{}` for recovery data",
                snap_path.display()
            ));
        }
        if !snap_meta.file_type().is_file() {
            return Err("No autosave recovery snapshot found".to_owned());
        }
        let meta_opt = match std::fs::symlink_metadata(&meta_path) {
            Ok(m) if !m.file_type().is_symlink() && m.file_type().is_file() => {
                read_file_bounded(&meta_path, 1024 * 1024)
                    .ok()
                    .and_then(|bytes| serde_json::from_slice::<AutosaveMetaSidecar>(&bytes).ok())
            }
            _ => None,
        };

        self.open_document(&snap_path)?;
        self.document_path = meta_opt
            .as_ref()
            .and_then(|m| m.document_path.as_deref())
            .filter(|s| !s.trim().is_empty())
            .map(PathBuf::from);
        self.dirty = true;
        self.recovery_pending = false;
        self.autosave_epoch = self.autosave_epoch.wrapping_add(1);
        let doc_name = meta_opt
            .map(|m| m.document_name)
            .unwrap_or_else(|| self.document_name());
        Ok(self.study_state(format!("Restored autosave recovery ({doc_name})")))
    }

    /// Discards any crash-recovery snapshot in the private per-user recovery directory and clears
    /// `recovery_pending`.
    pub fn discard_autosave_recovery(&mut self) -> Result<ActionReceipt, String> {
        let dir = match self.autosave_dir_override.clone() {
            Some(d) => d,
            None => default_autosave_recovery_dir()?,
        };
        let receipt = Self::discard_autosave_recovery_in(&dir)?;
        self.recovery_pending = false;
        self.autosave_epoch = self.autosave_epoch.wrapping_add(1);
        Ok(receipt)
    }

    /// Discards any crash-recovery snapshot inside an explicit `recovery_dir`.
    pub fn discard_autosave_recovery_in(recovery_dir: &Path) -> Result<ActionReceipt, String> {
        let started = Instant::now();
        reject_symlink_and_ancestors(recovery_dir)?;
        match std::fs::symlink_metadata(recovery_dir) {
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
                return Ok(ActionReceipt {
                    ok: true,
                    message: "No autosave recovery snapshot to discard".to_owned(),
                    elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
                });
            }
            Ok(m) if m.file_type().is_symlink() => {
                return Err(format!(
                    "refusing to use symlink path `{}` for recovery data",
                    recovery_dir.display()
                ));
            }
            Ok(m) if !m.file_type().is_dir() => {
                return Err(format!(
                    "recovery path `{}` is not a directory",
                    recovery_dir.display()
                ));
            }
            Ok(_) => {}
            Err(e) => {
                return Err(format!(
                    "inspect recovery dir {}: {e}",
                    recovery_dir.display()
                ));
            }
        }
        let canon_dir = std::fs::canonicalize(recovery_dir)
            .map_err(|e| format!("canonicalize recovery dir {}: {e}", recovery_dir.display()))?;
        let mut removed_any = false;
        for fname in [AUTOSAVE_SNAPSHOT_FILE, AUTOSAVE_META_FILE] {
            let p = canon_dir.join(fname);
            match std::fs::symlink_metadata(&p) {
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => continue,
                Ok(m) if m.file_type().is_symlink() => {
                    return Err(format!(
                        "refusing to unlink symlink path `{}` in recovery dir",
                        p.display()
                    ));
                }
                Ok(_) => {}
                Err(e) => {
                    return Err(format!(
                        "failed to inspect recovery file {}: {e}",
                        p.display()
                    ));
                }
            }
            match std::fs::remove_file(&p) {
                Ok(()) => removed_any = true,
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
                Err(e) => {
                    return Err(format!(
                        "failed to remove recovery file {}: {e}",
                        p.display()
                    ));
                }
            }
        }
        let message = if removed_any {
            "Discarded autosave recovery snapshot".to_owned()
        } else {
            "No autosave recovery snapshot to discard".to_owned()
        };
        Ok(ActionReceipt {
            ok: true,
            message,
            elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
        })
    }

    /// Loads every compound of a `.chem/` package, `.chemz` archive (including per-compound
    /// spectra, DSP recipes, multiplets, embedded raw FIDs, and assignments), or native binary
    /// `.cdx` file (`VjCD0100`).
    pub fn open_document(&mut self, path: &Path) -> Result<CompoundPropertiesDto, String> {
        let ext_lower = path
            .extension()
            .and_then(|e| e.to_str())
            .map(str::to_ascii_lowercase)
            .unwrap_or_default();

        let is_cdx = ext_lower == "cdx" || (path.is_file() && has_cdx_magic(path));

        if is_cdx {
            let bytes = read_file_bounded(path, MAX_CDX_IMPORT_BYTES)?;
            let mut scene = import_cdx(&bytes).map_err(|e| format!("CDX import failed: {e}"))?;
            self.normalize_fragment_to_active_style(&mut scene);
            draw_ops::prune_dangling(&mut scene);
            draw_ops::recompute_implicit_h(&mut scene);
            let label = path
                .file_stem()
                .and_then(|s| s.to_str())
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .unwrap_or("Imported CDX")
                .to_owned();
            self.slots = vec![CompoundSlot {
                id: "cmpd_001".to_owned(),
                label,
                scene,
                undo: Vec::new(),
                redo: Vec::new(),
                bruker: None,
                multiplets: Vec::new(),
                manual_peaks: Vec::new(),
                assignments: Vec::new(),
                cached_rdkit_props: None,
                persisted_spectrum: None,
                extra_spectra: Vec::new(),
                active_extra_spectrum_id: None,
                characterization: None,
                salt_forms: Vec::new(),
                spectrum_views: BTreeMap::new(),
            }];
            self.scene = SceneGraph::new(&self.active_style_id);
            self.undo_stack.clear();
            self.redo_stack.clear();
            self.study_undo_stack.clear();
            self.study_redo_stack.clear();
            self.last_select_seq = 0;
            self.bruker = None;
            self.multiplets.clear();
            self.manual_peaks.clear();
            self.assignments.clear();
            self.cached_rdkit_props = None;
            self.persisted_spectrum = None;
            self.extra_spectra.clear();
            self.active_extra_spectrum_id = None;
            self.activate(0);
            self.refresh_properties(chem_rdkit_bridge::is_loaded());
            self.properties.active_style_id = self.active_style_id.clone();
            // Do not bind `document_path` to a `.cdx` file so Cmd+S saves as `.chemz` instead of
            // overwriting the original binary CDX file with a ZIP archive.
            self.document_path = None;
            self.dirty = false;
            self.autosave_epoch = self.autosave_epoch.wrapping_add(1);
            return Ok(self.properties.clone());
        }

        let is_zip = matches!(ext_lower.as_str(), "chemz" | "bchem")
            || (path.is_file() && has_zip_magic(path));

        let mut study = if is_zip {
            load_chemz(path).map_err(|e| format!("load_chemz failed: {e}"))?
        } else {
            load_chem_dir(path).map_err(|e| format!("load_chem_dir failed: {e}"))?
        };
        if study.compounds.is_empty() {
            return Err("study contains no compounds".into());
        }

        let mut order: Vec<String> = study
            .manifest
            .compound_order
            .iter()
            .filter(|id| study.compounds.contains_key(*id))
            .cloned()
            .collect();
        for id in study.compounds.keys() {
            if !order.contains(id) {
                order.push(id.clone());
            }
        }
        let mut slots = Vec::with_capacity(order.len());
        for id in order {
            if let Some(c) = study.compounds.remove(&id) {
                let label = study
                    .manifest
                    .compound_labels
                    .get(&id)
                    .cloned()
                    .unwrap_or(c.meta.display_label.clone());
                let mut slot_bruker = None;
                let mut slot_multiplets = Vec::new();
                let mut slot_persisted = None;
                let mut slot_extra_spectra: Vec<CompoundSpectrumRecord> = Vec::new();

                // Prefer selecting the primary 1D spectrum referenced by assignments or carrying
                // multiplets, falling back to the first 1D spectrum.
                let mut all_specs: Vec<(String, SpectrumRecord)> = c.spectra.into_iter().collect();
                let assigned_spec_id = c.assignments.first().map(|a| a.spectrum_id.as_str());
                let primary_idx = assigned_spec_id
                    .and_then(|sid| {
                        all_specs.iter().position(|(k, s)| {
                            k == sid && infer_spectrum_kind_from_meta(&s.meta) == CompoundSpectrumKind::Nmr1D
                        })
                    })
                    .or_else(|| {
                        all_specs.iter().position(|(_, s)| {
                            !s.multiplets.is_empty()
                                && infer_spectrum_kind_from_meta(&s.meta) == CompoundSpectrumKind::Nmr1D
                        })
                    })
                    .or_else(|| {
                        all_specs.iter().position(|(_, s)| {
                            infer_spectrum_kind_from_meta(&s.meta) == CompoundSpectrumKind::Nmr1D
                        })
                    });

                if let Some(p_idx) = primary_idx {
                    let (_sid, mut spec) = all_specs.remove(p_idx);
                    slot_multiplets = spec.multiplets.clone();
                    match restore_bruker_session_from_record(&mut self.pipeline, &spec) {
                        Ok(session) => {
                            rederive_multiplet_bins_if_needed(
                                &mut slot_multiplets,
                                &session.processed,
                                spec.recipe.zero_fill_size,
                            );
                            slot_bruker = Some(session);
                        }
                        Err(_) => {
                            // Clear untrusted archive `raw_ref` before persisting metadata.
                            spec.meta.raw_ref = None;
                            slot_persisted = Some(spec);
                        }
                    }
                }
                for (_extra_sid, extra_spec) in all_specs {
                    let mults = extra_spec.multiplets.clone();
                    slot_extra_spectra.push(compound_spectrum_record_from_persisted(
                        extra_spec,
                        mults,
                        Vec::new(),
                    ));
                }

                let mut all_mults = slot_multiplets.clone();
                for ex in &slot_extra_spectra {
                    all_mults.extend(ex.multiplets.iter().cloned());
                }
                let mut slot_assignments = c.assignments;
                prune_assignments_against(&c.structure, &all_mults, &mut slot_assignments);

                slots.push(CompoundSlot {
                    id: c.meta.id,
                    label,
                    scene: c.structure,
                    undo: Vec::new(),
                    redo: Vec::new(),
                    bruker: slot_bruker,
                    multiplets: slot_multiplets,
                    manual_peaks: Vec::new(),
                    assignments: slot_assignments,
                    cached_rdkit_props: None,
                    persisted_spectrum: slot_persisted,
                    extra_spectra: slot_extra_spectra,
                    active_extra_spectrum_id: None,
                    characterization: c.meta.characterization,
                    salt_forms: c.meta.salt_forms,
                    spectrum_views: c.meta.spectrum_views,
                });
            }
        }

        if let Some(first) = slots.first()
            && self.styles.contains_key(&first.scene.style_id)
        {
            self.active_style_id = first.scene.style_id.clone();
        }
        self.slots = slots;
        self.scene = SceneGraph::new(&self.active_style_id);
        self.undo_stack.clear();
        self.redo_stack.clear();
        self.study_undo_stack.clear();
        self.study_redo_stack.clear();
        self.last_select_seq = 0;
        self.bruker = None;
        self.multiplets.clear();
        self.manual_peaks.clear();
        self.assignments.clear();
        self.cached_rdkit_props = None;
        self.persisted_spectrum = None;
        self.extra_spectra.clear();
        self.active_extra_spectrum_id = None;
        self.activate(0);
        self.refresh_properties(chem_rdkit_bridge::is_loaded());
        self.properties.active_style_id = self.active_style_id.clone();
        self.document_path = Some(path.to_path_buf());
        self.dirty = false;
        self.last_autosave_at = None;
        self.autosave_epoch = self.autosave_epoch.wrapping_add(1);
        Ok(self.properties.clone())
    }

    /// Computes a clean `(dx, dy)` scene-space placement offset so `frag` either lands centered
    /// at display `(x_pt, y_pt)` or offset beside existing scene content.
    fn compute_insert_offset(
        &self,
        frag: &SceneGraph,
        x_pt: Option<f64>,
        y_pt: Option<f64>,
    ) -> (f64, f64) {
        let Some((fmin, fmax)) = frag.bounding_box() else {
            return (0.0, 0.0);
        };
        let fcx = 0.5 * (fmin.x + fmax.x);
        let fcy = 0.5 * (fmin.y + fmax.y);
        if let (Some(x), Some(y)) = (x_pt, y_pt)
            && x.is_finite()
            && y.is_finite()
        {
            let target = draw_ops::display_to_scene(x, y);
            return (target.x - fcx, target.y - fcy);
        }
        if let Some((emin, emax)) = self.scene.bounding_box() {
            let gap = self.bond_len() * 2.5;
            let ecy = 0.5 * (emin.y + emax.y);
            let target_min_x = emax.x + gap;
            (target_min_x - fmin.x, ecy - fcy)
        } else {
            (-fcx, -fcy)
        }
    }

    /// Rescales `frag` to the active style's fixed bond length if its bonds have a different scale.
    pub(crate) fn normalize_fragment_to_active_style(&self, frag: &mut SceneGraph) {
        let target_len = self.bond_len();
        if let Some(med) = median_bond_length_pt(frag)
            && med > 1e-4
            && (med - target_len).abs() > 0.05
        {
            scheme_ops::scale_scene(frag, target_len / med);
        }
        frag.style_id = self.active_style_id.clone();
    }

    /// Inserts a SMILES molecule into the active scene (at `(x_pt, y_pt)` or offset beside
    /// existing content) with fresh unique IDs, WITHOUT wiping existing molecules or arrows.
    pub fn insert_smiles(
        &mut self,
        smiles: &str,
        x_pt: Option<f64>,
        y_pt: Option<f64>,
    ) -> Result<EditReceipt, String> {
        let started = Instant::now();
        let clean = smiles.trim();
        if clean.is_empty() {
            return Err("SMILES input is empty".into());
        }
        let frag = match chem_rdkit_bridge::bridge() {
            Ok(bridge) => {
                let mol = bridge
                    .from_smiles(clean)
                    .map_err(|e| format!("RDKit SMILES parse failed: {e}"))?;
                scene_from_molecule_2d(&mol, &self.active_style())
            }
            Err(_) => {
                crate::v04_dto::scene_without_rdkit(clean, &self.active_style_id, self.bond_len())?
                    .0
            }
        };
        let (dx, dy) = self.compute_insert_offset(&frag, x_pt, y_pt);
        let mut next = self.scene.clone();
        let created = scheme_ops::merge_fragment(&mut next, &frag, dx, dy);
        let mut receipt = self.commit_scene(
            next,
            format!("Inserted SMILES ({} atoms)", frag.atoms.len()),
            started,
        )?;
        receipt.created = created;
        Ok(receipt)
    }

    /// Pastes the in-app canvas clipboard if present; returns `None` when empty so callers can
    /// fall through to OS clipboard smart paste.
    pub fn smart_paste_in_app_clipboard(
        &mut self,
        x_pt: Option<f64>,
        y_pt: Option<f64>,
    ) -> Option<Result<EditReceipt, String>> {
        let frag = self.canvas_clipboard.clone()?;
        let started = Instant::now();
        let (dx, dy) = match (x_pt, y_pt) {
            (Some(x), Some(y)) if x.is_finite() && y.is_finite() => {
                self.compute_insert_offset(&frag, Some(x), Some(y))
            }
            _ => (18.0, -18.0),
        };
        let mut next = self.scene.clone();
        let created = scheme_ops::merge_fragment(&mut next, &frag, dx, dy);
        let res = self
            .commit_scene(
                next,
                format!(
                    "Pasted {} objects from canvas clipboard",
                    created.object_count()
                ),
                started,
            )
            .map(|mut r| {
                r.created = created;
                r
            });
        Some(res)
    }

    /// Resolves Smart Paste by checking the OS clipboard FIRST so externally copied molecules
    /// (SMILES / MOL / CDXML / embedded BondSmith structure data) are never shadowed by a stale
    /// in-app `canvas_clipboard`. Falls back to `canvas_clipboard` ONLY when the OS clipboard
    /// matches our own last `clipboard_copy` or carries no valid chemical payload.
    pub fn smart_paste_with_os_result(
        &mut self,
        os_clip: Result<ClipboardReadResult, String>,
        x_pt: Option<f64>,
        y_pt: Option<f64>,
    ) -> Result<EditReceipt, String> {
        match os_clip {
            Ok(ClipboardReadResult::SceneJson(bytes)) => {
                if self.last_os_copy_scene_hash == Some(sha256_bytes(&bytes))
                    && self.canvas_clipboard.is_some()
                {
                    return self
                        .smart_paste_in_app_clipboard(x_pt, y_pt)
                        .expect("canvas_clipboard checked Some");
                }
                self.smart_paste_from_result(ClipboardReadResult::SceneJson(bytes), x_pt, y_pt)
            }
            Ok(ClipboardReadResult::Empty) => {
                if let Some(res) = self.smart_paste_in_app_clipboard(x_pt, y_pt) {
                    return res;
                }
                Err("Clipboard does not contain a structure, MOL block, or SMILES".into())
            }
            Ok(clip) => match self.smart_paste_from_result(clip, x_pt, y_pt) {
                Ok(receipt) => Ok(receipt),
                Err(os_err) => {
                    if let Some(res) = self.smart_paste_in_app_clipboard(x_pt, y_pt) {
                        res
                    } else {
                        Err(os_err)
                    }
                }
            },
            Err(read_err) => {
                if let Some(res) = self.smart_paste_in_app_clipboard(x_pt, y_pt) {
                    res
                } else {
                    Err(read_err)
                }
            }
        }
    }

    /// Parses an OS clipboard payload (`SceneJson`, embedded `SVG`/`PDF`/`PNG` BondSmith structure
    /// data, `MOL`, `CDXML`, or `SMILES`) and merges it cleanly into the active scene.
    pub fn smart_paste_from_result(
        &mut self,
        clip: ClipboardReadResult,
        x_pt: Option<f64>,
        y_pt: Option<f64>,
    ) -> Result<EditReceipt, String> {
        let started = Instant::now();
        let (mut frag, source_label): (SceneGraph, &str) = match clip {
            ClipboardReadResult::SceneJson(bytes) => {
                let s: SceneGraph = serde_json::from_slice(&bytes).map_err(|e| {
                    format!("invalid embedded BondSmith structure data on clipboard: {e}")
                })?;
                (s, "BondSmith structure")
            }
            ClipboardReadResult::Svg(bytes) => {
                let text = String::from_utf8_lossy(&bytes);
                let s = extract_scene_from_svg(&text)
                    .map_err(|e| {
                        format!("SVG embedded BondSmith structure data decode failed: {e}")
                    })?
                    .ok_or_else(|| {
                        "clipboard SVG has no embedded BondSmith structure data".to_owned()
                    })?;
                (s, "SVG")
            }
            ClipboardReadResult::Pdf(bytes) => {
                let s = extract_scene_from_pdf(&bytes)
                    .map_err(|e| {
                        format!("PDF embedded BondSmith structure data decode failed: {e}")
                    })?
                    .ok_or_else(|| {
                        "clipboard PDF has no embedded BondSmith structure data".to_owned()
                    })?;
                (s, "PDF")
            }
            ClipboardReadResult::Png(bytes) => {
                let s = extract_scene_from_png(&bytes)
                    .map_err(|e| {
                        format!("PNG embedded BondSmith structure data decode failed: {e}")
                    })?
                    .ok_or_else(|| {
                        "clipboard PNG has no embedded BondSmith structure data".to_owned()
                    })?;
                (s, "PNG")
            }
            ClipboardReadResult::PlainText(text) => {
                let trimmed = text.trim();
                if trimmed.is_empty() {
                    return Err("Clipboard is empty".into());
                }
                if trimmed.starts_with('{')
                    && let Ok(s) = serde_json::from_str::<SceneGraph>(trimmed)
                {
                    (s, "BondSmith JSON")
                } else if trimmed.contains("<CDXML") {
                    let s = import_cdxml(trimmed)
                        .map_err(|e| format!("clipboard CDXML parse failed: {e}"))?;
                    (s, "CDXML")
                } else if trimmed.contains("M  END")
                    || trimmed.contains("V2000")
                    || trimmed.contains("V3000")
                {
                    // Pass untrimmed `text` so a blank MOL title line (line 1) is preserved.
                    let s = import_mol(&text)
                        .map_err(|e| format!("clipboard MOL parse failed: {e}"))?;
                    (s, "MOL block")
                } else {
                    let bridge = chem_rdkit_bridge::bridge()
                        .map_err(|e| format!("RDKit unavailable for SMILES paste: {e}"))?;
                    let mol = bridge.from_smiles(trimmed).map_err(|e| {
                        format!(
                            "Clipboard text is not valid SMILES, MOL, or embedded BondSmith structure data: {e}"
                        )
                    })?;
                    (scene_from_molecule_2d(&mol, &self.active_style()), "SMILES")
                }
            }
            ClipboardReadResult::Empty => {
                return Err("Clipboard does not contain a structure, MOL block, or SMILES".into());
            }
        };

        if scheme_ops::fragment_is_empty(&frag) {
            return Err(format!("Clipboard {source_label} is empty"));
        }
        self.normalize_fragment_to_active_style(&mut frag);
        let (dx, dy) = self.compute_insert_offset(&frag, x_pt, y_pt);
        let mut next = self.scene.clone();
        let created = scheme_ops::merge_fragment(&mut next, &frag, dx, dy);
        let mut receipt = self.commit_scene(
            next,
            format!(
                "Smart-pasted {source_label} ({} objects)",
                created.object_count()
            ),
            started,
        )?;
        receipt.created = created;
        Ok(receipt)
    }

    /// Imports `.png`/`.pdf`/`.svg` (embedded BondSmith SceneIR), `.mol`, `.sdf` (multi-record
    /// SDF appends extra compounds!), `.cdxml`, or `.json` (`SceneGraph`).
    pub fn import_file(&mut self, path: &Path, replace: bool) -> Result<EditReceipt, String> {
        let started = Instant::now();
        let ext = path
            .extension()
            .and_then(|e| e.to_str())
            .map(str::to_ascii_lowercase)
            .unwrap_or_default();

        if ext == "sdf" {
            let text = read_text_bounded(path, MAX_DOCUMENT_IMPORT_BYTES)?;
            let records = import_sdf(&text).map_err(|e| format!("SDF import failed: {e}"))?;
            let total = records.len();
            let mut iter = records.into_iter();
            let (first_name, mut first_scene) = iter
                .next()
                .ok_or_else(|| "SDF file contained no records".to_owned())?;
            self.normalize_fragment_to_active_style(&mut first_scene);

            let (mut receipt, created) = if replace {
                let r = self.commit_scene(
                    first_scene,
                    format!(
                        "Imported SDF `{first_name}` ({total} record{})",
                        if total == 1 { "" } else { "s" }
                    ),
                    started,
                )?;
                (r, SchemeSelection::default())
            } else {
                let (dx, dy) = self.compute_insert_offset(&first_scene, None, None);
                let mut next = self.scene.clone();
                let created = scheme_ops::merge_fragment(&mut next, &first_scene, dx, dy);
                let r = self.commit_scene(
                    next,
                    format!(
                        "Imported SDF `{first_name}` ({total} record{})",
                        if total == 1 { "" } else { "s" }
                    ),
                    started,
                )?;
                (r, created)
            };
            receipt.created = created;

            // Append remaining SDF records as additional compounds in the study.
            for (rec_name, mut rec_scene) in iter {
                self.normalize_fragment_to_active_style(&mut rec_scene);
                draw_ops::prune_dangling(&mut rec_scene);
                draw_ops::recompute_implicit_h(&mut rec_scene);
                let cid = self.fresh_compound_id();
                self.slots.push(CompoundSlot {
                    id: cid,
                    label: rec_name,
                    scene: rec_scene,
                    undo: Vec::new(),
                    redo: Vec::new(),
                    bruker: None,
                    multiplets: Vec::new(),
                    manual_peaks: Vec::new(),
                    assignments: Vec::new(),
                    cached_rdkit_props: None,
                    persisted_spectrum: None,
                    extra_spectra: Vec::new(),
                    active_extra_spectrum_id: None,
                    characterization: None,
                    salt_forms: Vec::new(),
                    spectrum_views: BTreeMap::new(),
                });
                self.mark_dirty();
            }
            return Ok(receipt);
        }

        let (mut imported, kind_label, preserve_embedded_style): (SceneGraph, &str, bool) =
            match ext.as_str() {
                "png" => {
                    let bytes = read_file_bounded(path, MAX_DOCUMENT_IMPORT_BYTES)?;
                    let s = extract_scene_from_png(&bytes)
                        .map_err(|e| {
                            format!("PNG embedded BondSmith structure data decode failed: {e}")
                        })?
                        .ok_or_else(|| {
                            "PNG does not contain embedded BondSmith structure data".to_owned()
                        })?;
                    (s, "PNG", true)
                }
                "pdf" => {
                    let bytes = read_file_bounded(path, MAX_DOCUMENT_IMPORT_BYTES)?;
                    let s = extract_scene_from_pdf(&bytes)
                        .map_err(|e| {
                            format!("PDF embedded BondSmith structure data decode failed: {e}")
                        })?
                        .ok_or_else(|| {
                            "PDF does not contain embedded BondSmith structure data".to_owned()
                        })?;
                    (s, "PDF", true)
                }
                "svg" => {
                    let text = read_text_bounded(path, MAX_DOCUMENT_IMPORT_BYTES)?;
                    let s = extract_scene_from_svg(&text)
                        .map_err(|e| {
                            format!("SVG embedded BondSmith structure data decode failed: {e}")
                        })?
                        .ok_or_else(|| {
                            "SVG does not contain embedded BondSmith structure data".to_owned()
                        })?;
                    (s, "SVG", true)
                }
                "mol" => {
                    let text = read_text_bounded(path, MAX_DOCUMENT_IMPORT_BYTES)?;
                    let s = import_mol(&text).map_err(|e| format!("MOL import failed: {e}"))?;
                    (s, "MOL", false)
                }
                "cdx" => {
                    let bytes = read_file_bounded(path, MAX_CDX_IMPORT_BYTES)?;
                    let s = import_cdx(&bytes).map_err(|e| format!("CDX import failed: {e}"))?;
                    (s, "CDX", false)
                }
                "cdxml" => {
                    let text = read_text_bounded(path, MAX_DOCUMENT_IMPORT_BYTES)?;
                    let s = import_cdxml(&text).map_err(|e| format!("CDXML import failed: {e}"))?;
                    (s, "CDXML", false)
                }
                "json" => {
                    let text = read_text_bounded(path, MAX_DOCUMENT_IMPORT_BYTES)?;
                    let s: SceneGraph = serde_json::from_str(&text)
                        .map_err(|e| format!("SceneGraph JSON import failed: {e}"))?;
                    (s, "SceneGraph JSON", true)
                }
                other => {
                    return Err(format!(
                        "Unsupported import extension `.{other}` (supported: .cdx, .cdxml, .mol, .sdf, .svg, .pdf, .png, .json)"
                    ));
                }
            };

        if scheme_ops::fragment_is_empty(&imported) {
            return Err(format!("Imported {kind_label} file is empty"));
        }
        let canvas_is_empty = scheme_ops::fragment_is_empty(&self.scene);
        if preserve_embedded_style && (replace || canvas_is_empty) {
            // Preserve the imported scene's `style_id` and `style_overrides` cleanly instead of
            // rescaling or overwriting them with the default style.
            let created = if replace {
                SchemeSelection::default()
            } else {
                scheme_ops::created_between(&self.scene, &imported)
            };
            let msg = if replace {
                format!("Imported {kind_label} from {}", path.display())
            } else {
                format!("Imported {kind_label} ({} objects)", created.object_count())
            };
            let mut receipt = self.commit_scene(imported, msg, started)?;
            receipt.created = created;
            return Ok(receipt);
        }

        self.normalize_fragment_to_active_style(&mut imported);
        if replace {
            self.commit_scene(
                imported,
                format!("Imported {kind_label} from {}", path.display()),
                started,
            )
        } else {
            let (dx, dy) = self.compute_insert_offset(&imported, None, None);
            let mut next = self.scene.clone();
            let created = scheme_ops::merge_fragment(&mut next, &imported, dx, dy);
            let mut receipt = self.commit_scene(
                next,
                format!("Imported {kind_label} ({} objects)", created.object_count()),
                started,
            )?;
            receipt.created = created;
            Ok(receipt)
        }
    }

    /// Exports the active structure with explicit transparency, text-outline, and DPI options.
    pub fn export_structure_with_options(
        &mut self,
        format: &str,
        path: &Path,
        transparent_bg: bool,
        outline_text: bool,
        dpi: u32,
    ) -> Result<ActionReceipt, String> {
        let started = Instant::now();
        let fmt = match format.trim().to_ascii_lowercase().as_str() {
            "pdf" | "pdf14" => "pdf",
            "svg" => "svg",
            "png" | "png600" => "png",
            _ => return Err(format!("unsupported export format `{format}`")),
        };
        if scheme_ops::fragment_is_empty(&self.scene) {
            return Err("Canvas is empty: nothing to export".into());
        }
        let style = self.active_style();
        let scene = self.scene.clone();
        let compile_scene_in = self.scene_for_compile();
        let layout_opts = self.layout_options();
        // Always use full `compile_scene` (with `swash` outlines) for vector/raster export!
        let display_scene = compile_scene(&compile_scene_in, &style, self.fonts_mut(), layout_opts)
            .map_err(|e| format!("layout compile failed: {e}"))?;
        let opts = ExportOptions {
            transparent_bg,
            outline_text,
            dpi: dpi.clamp(72, 2400),
        };
        let (bytes, label) = match fmt {
            "pdf" => (
                render_pdf_with_options(&display_scene, &scene, opts)
                    .map_err(|e| format!("chem-render PDF failed: {e}"))?,
                "PDF 1.4".to_owned(),
            ),
            "svg" => (
                render_svg_with_options(&display_scene, &scene, opts)
                    .map_err(|e| format!("chem-render SVG failed: {e}"))?
                    .into_bytes(),
                if outline_text {
                    "SVG (outlined)".to_owned()
                } else {
                    "SVG (editable text)".to_owned()
                },
            ),
            "png" => (
                render_png_with_options(&display_scene, &scene, opts)
                    .map_err(|e| format!("chem-render PNG failed: {e}"))?,
                format!("{}-DPI PNG", opts.dpi),
            ),
            _ => unreachable!(),
        };
        atomic_write_file(path, &bytes)?;
        Ok(ActionReceipt {
            ok: true,
            message: format!(
                "Exported {label} ({:.1} KB) to {}",
                bytes.len() as f64 / 1024.0,
                path.display()
            ),
            elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
        })
    }

    /// Exports a semantic grouped editable-text transparent SVG plus an OSI v2
    /// `osi.molecule/1` chemistry sidecar (`<stem>.osi-molecule.json`) to a private per-user
    /// `0700` handoff directory (never a predictable world-accessible `/tmp/bondsmith-figsmith`
    /// path), hashing the rendered SVG bytes directly in memory before writing both files
    /// atomically with `0600` permissions, and opens the SVG in FigSmith on macOS.
    pub fn export_open_in_figsmith(&mut self) -> Result<ActionReceipt, String> {
        use std::sync::atomic::{AtomicU64, Ordering};
        static FIGSMITH_SEQ: AtomicU64 = AtomicU64::new(0);

        let started = Instant::now();
        if scheme_ops::fragment_is_empty(&self.scene) {
            return Err("Canvas is empty: nothing to export to FigSmith".into());
        }
        // Refresh properties before serializing `osi.molecule/1` so SMILES/InChIKey/formula/MW
        // are always up to date instead of stale `"pending"`.
        self.refresh_properties(true);

        let dir = private_figsmith_handoff_dir()?;
        let slug: String = self
            .properties
            .label
            .chars()
            .map(|c| {
                if c.is_ascii_alphanumeric() || c == '-' || c == '_' {
                    c
                } else {
                    '_'
                }
            })
            .take(64)
            .collect();
        let slug = slug.trim_matches('_');
        let slug = if slug.is_empty() {
            "bondsmith_structure"
        } else {
            slug
        };
        let seq = FIGSMITH_SEQ.fetch_add(1, Ordering::Relaxed);
        let stamp = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_millis())
            .unwrap_or(0);
        let stem = format!("{slug}-{}-{stamp}-{seq}", std::process::id());
        let svg_path = dir.join(format!("{stem}.svg"));
        let sidecar_path = dir.join(format!("{stem}.osi-molecule.json"));

        // Render SVG directly into memory so `raw_svg_sha256` hashes the exact rendered bytes
        // with zero write-then-read TOCTOU window.
        let style = self.active_style();
        let scene = self.scene.clone();
        let compile_scene_in = self.scene_for_compile();
        let layout_opts = self.layout_options();
        let display_scene = compile_scene(&compile_scene_in, &style, self.fonts_mut(), layout_opts)
            .map_err(|e| format!("layout compile failed: {e}"))?;
        let svg_bytes = render_svg_with_options(
            &display_scene,
            &scene,
            ExportOptions {
                transparent_bg: true,
                outline_text: false,
                dpi: 600,
            },
        )
        .map_err(|e| format!("chem-render SVG failed: {e}"))?
        .into_bytes();

        let mut hasher = Sha256::new();
        hasher.update(&svg_bytes);
        let raw_svg_sha256 = format!("{:x}", hasher.finalize());

        let mut sidecar = chem_model::OsiMoleculeV1::new(
            raw_svg_sha256,
            env!("CARGO_PKG_VERSION"),
            scene.clone(),
        );
        sidecar.bond_length_pt = Some(style.geometry.fixed_bond_length_pt);
        sidecar.style_id = Some(style.id.clone());
        sidecar.compound_id = Some(self.active_compound_id().to_owned());
        sidecar.label = Some(self.properties.label.clone());
        sidecar.smiles = crate::v04_dto::clean_live_smiles(&self.properties.smiles)
            .map(ToOwned::to_owned)
            .or_else(|| chem_model::naming::scene_to_smiles(&scene));
        sidecar.inchi_key = (!self.properties.inchi_key.trim().is_empty()
            && self.properties.inchi_key != "—")
            .then(|| self.properties.inchi_key.clone());
        sidecar.formula = (!self.properties.formula.trim().is_empty()
            && self.properties.formula != "—")
            .then(|| self.properties.formula.clone());
        if self.properties.ciaaw_mw.is_finite() && self.properties.ciaaw_mw > 0.0 {
            sidecar.molecular_weight = Some(self.properties.ciaaw_mw);
        }
        if self.properties.codata_exact_mass.is_finite() && self.properties.codata_exact_mass > 0.0 {
            sidecar.exact_mass = Some(self.properties.codata_exact_mass);
        }
        let comps = chem_model::stoich::extract_reaction_components(&scene);
        if comps.len() >= 2 {
            let table = chem_model::stoich::compute_stoichiometry(&comps, 1.0, None);
            sidecar.stoichiometry_summary = Some(chem_model::OsiStoichiometrySummary {
                scale_mmol: table.scale_mmol,
                limiting_reagent: table
                    .rows
                    .iter()
                    .find(|r| r.is_limiting)
                    .map(|r| r.name.clone()),
                yield_pct: table.rows.iter().find_map(|r| r.yield_pct),
                component_count: table.rows.len(),
            });
        }
        if let Some(ref session) = self.bruker
            && chem_model::is_valid_sha256_hex(&session.exp.digests.fid_sha256)
        {
            sidecar
                .raw_input_sha256s
                .push(session.exp.digests.fid_sha256.clone());
        }
        let sidecar_bytes = serde_json::to_vec_pretty(&sidecar)
            .map_err(|e| format!("serialize FigSmith OSI molecule sidecar: {e}"))?;

        atomic_write_file(&svg_path, &svg_bytes)?;
        atomic_write_file(&sidecar_path, &sidecar_bytes)?;

        #[cfg(all(target_os = "macos", not(test)))]
        {
            match std::process::Command::new("open")
                .args(["-a", "FigSmith"])
                .arg(&svg_path)
                .output()
            {
                Ok(out) if out.status.success() => Ok(ActionReceipt {
                    ok: true,
                    message: format!(
                        "Opened semantic editable SVG in FigSmith ({})",
                        svg_path.display()
                    ),
                    elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
                }),
                _ => Ok(ActionReceipt {
                    ok: false,
                    message: format!(
                        "FigSmith is not installed on this Mac. Saved editable SVG to {} — open it in FigSmith or your vector editor.",
                        svg_path.display()
                    ),
                    elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
                }),
            }
        }
        #[cfg(all(target_os = "macos", test))]
        {
            Ok(ActionReceipt {
                ok: true,
                message: format!(
                    "Saved semantic editable SVG for FigSmith ({})",
                    svg_path.display()
                ),
                elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
            })
        }
        #[cfg(not(target_os = "macos"))]
        {
            Ok(ActionReceipt {
                ok: false,
                message: format!(
                    "FigSmith auto-launch is unavailable on this OS. Saved semantic editable SVG to {} — open it in FigSmith manually.",
                    svg_path.display()
                ),
                elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
            })
        }
    }

    /// Writes the active structure as a standalone `pdf` (1.4), `svg`, or 600-DPI `png` file.
    pub fn export_structure(&mut self, format: &str, path: &Path) -> Result<ActionReceipt, String> {
        let started = Instant::now();
        if !matches!(format, "pdf" | "svg" | "png") {
            return Err(format!("unsupported export format `{format}`"));
        }
        if scheme_ops::fragment_is_empty(&self.scene) {
            return Err("Canvas is empty: nothing to export".into());
        }
        let style = self.active_style();
        let scene = self.scene.clone();
        let compile_scene_in = self.scene_for_compile();
        let layout_opts = self.layout_options();
        let display_scene = compile_scene(&compile_scene_in, &style, self.fonts_mut(), layout_opts)
            .map_err(|e| format!("layout compile failed: {e}"))?;
        let (bytes, label) = match format {
            "pdf" => (
                render_pdf_1_4(&display_scene, &scene)
                    .map_err(|e| format!("chem-render failed: {e}"))?,
                "PDF 1.4",
            ),
            "svg" => (
                render_svg(&display_scene, &scene, &SvgOptions::default())
                    .map_err(|e| format!("chem-render failed: {e}"))?
                    .into_bytes(),
                "SVG",
            ),
            "png" => (
                render_png_600dpi(&display_scene, &scene)
                    .map_err(|e| format!("chem-render failed: {e}"))?,
                "600-DPI PNG",
            ),
            other => return Err(format!("unsupported export format `{other}`")),
        };
        atomic_write_file(path, &bytes)?;
        Ok(ActionReceipt {
            ok: true,
            message: format!(
                "Exported {label} ({:.1} KB) to {}",
                bytes.len() as f64 / 1024.0,
                path.display()
            ),
            elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
        })
    }

    // =========================================================================
    // Real Bruker 1D NMR Backend (`spectra-io` + `nmr-dsp`)
    // =========================================================================

    #[cfg(target_arch = "wasm32")]
    pub fn discover_bmrb_samples_dir() -> Option<PathBuf> {
        Some(PathBuf::from("/samples/bmrb"))
    }

    #[cfg(not(target_arch = "wasm32"))]
    pub fn discover_bmrb_samples_dir() -> Option<PathBuf> {
        if let Some(bundled) = discover_bundled_subdir("samples/bmrb") {
            return Some(bundled);
        }
        let bmrb_dir = discover_repo_root()?.join("tests/oracle/fixtures/bmrb");
        bmrb_dir.is_dir().then_some(bmrb_dir)
    }

    pub fn list_dev_bmrb_fixtures() -> Vec<DevBmrbFixture> {
        let Some(bmrb_dir) = Self::discover_bmrb_samples_dir() else {
            return Vec::new();
        };
        let preferred = [
            ("bmse000427_1H", "bmse000427 · ¹H (CC0 BMRB)"),
            ("bmse000001_13C", "bmse000001 · ¹³C (CC0 BMRB)"),
            ("bmse012583_1H_baseopt", "bmse012583 · ¹H baseopt DIGMOD=3"),
            ("bmse000427_DEPT135", "bmse000427 · DEPT-135 (WingSymmetry)"),
            ("bmse000001_1H", "bmse000001 · ¹H (CC0 BMRB)"),
            ("bmse001201_1D_1H", "bmse001201 · ¹H (CC0 BMRB)"),
        ];
        let mut out = Vec::new();
        for (dir_name, label) in preferred {
            let full = bmrb_dir.join(dir_name);
            if spectra_io::path_is_file(&full.join("acqus"))
                && spectra_io::path_is_file(&full.join("fid"))
            {
                out.push(DevBmrbFixture {
                    id: dir_name.to_owned(),
                    label: label.to_owned(),
                    path: full.to_string_lossy().into_owned(),
                });
            }
        }
        out
    }

    fn install_bruker_exp(
        &mut self,
        resolved: PathBuf,
        exp: Bruker1D,
        temp_dir: Option<PathBuf>,
        started: Instant,
        mark_dirty: bool,
    ) -> Result<SpectraLoadedDto, String> {
        let recipe = DspRecipe1D::for_experiment(&exp);
        let processed = self.pipeline.process_bruker(&exp, &recipe).map_err(|e| {
            if let Some(td) = &temp_dir {
                let _ = std::fs::remove_dir_all(td);
            }
            format!("nmr-dsp processing failed: {e}")
        })?;

        let name = resolved
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or("Bruker 1D")
            .to_owned();
        let last_arpls_log10_lambda = if processed.baseline.lambda > 0.0 {
            processed.baseline.lambda.log10().clamp(3.0, 9.0)
        } else {
            6.0
        };
        let raw_files = collect_bruker_raw_files(&resolved);
        let zf_factor = infer_zf_factor(&exp, &recipe, processed.real.len());

        let inherited_temp_dir = match temp_dir {
            Some(p) => Some(Arc::new(TempDirGuard::new(p))),
            None => self
                .bruker
                .as_ref()
                .and_then(|s| s.temp_dir.as_ref())
                .filter(|g| path_inside_guard(&resolved, g))
                .cloned()
                .or_else(|| {
                    self.extra_spectra
                        .iter()
                        .filter_map(|rec| rec.live_1d.as_ref()?.temp_dir.as_ref())
                        .find(|g| path_inside_guard(&resolved, g))
                        .cloned()
                })
                .or_else(|| {
                    self.slots
                        .iter()
                        .filter_map(|slot| slot.bruker.as_ref()?.temp_dir.as_ref())
                        .find(|g| path_inside_guard(&resolved, g))
                        .cloned()
                }),
        };

        // Preserve any previously loaded distinct 1D spectrum on this compound inside
        // `extra_spectra` so one compound can hold 1H, 13C, DEPT-135, 19F, 31P simultaneously.
        let same_as_active = self
            .bruker
            .as_ref()
            .is_some_and(|prev| prev.path == resolved);
        if !same_as_active && self.bruker.is_some() {
            self.park_active_1d_into_extra();
        }
        // Remove any prior parked copy for this exact path so switching back doesn't duplicate.
        let existing_id = self
            .extra_spectra
            .iter()
            .position(|rec| {
                rec.kind == CompoundSpectrumKind::Nmr1D
                    && rec.source_path.as_deref() == Some(resolved.to_string_lossy().as_ref())
            })
            .map(|pos| self.extra_spectra.remove(pos).id);
        let spectrum_id = existing_id.unwrap_or_else(|| {
            if same_as_active {
                self.bruker
                    .as_ref()
                    .map(|s| s.spectrum_id.clone())
                    .unwrap_or_else(|| self.fresh_spectrum_id(&exp.acqus.nuc1))
            } else {
                self.fresh_spectrum_id(&exp.acqus.nuc1)
            }
        });

        let active_sid = spectrum_id.clone();
        let session = LoadedBrukerSession {
            path: resolved,
            from_archive: false,
            name,
            spectrum_id,
            exp,
            recipe,
            processed,
            last_arpls_log10_lambda,
            zf_factor,
            manual_baseline_knots_ppm: Vec::new(),
            raw_files,
            temp_dir: inherited_temp_dir,
        };
        let dto = build_spectra_dto(&session, &[], started.elapsed().as_secs_f64() * 1000.0);
        self.bruker = Some(session);
        self.sync_nmr1_snapshot();
        self.persisted_spectrum = None;
        self.active_extra_spectrum_id = None;
        self.multiplets.clear();
        self.manual_peaks.clear();
        // Only drop assignments targeting the replaced/reloaded spectrum; preserve parked spectra.
        self.assignments.retain(|link| link.spectrum_id != active_sid);
        if mark_dirty {
            self.mark_dirty();
        }
        Ok(dto)
    }

    pub fn open_bruker_1d(&mut self, folder_path: &str) -> Result<SpectraLoadedDto, String> {
        self.open_bruker_1d_with_dirty(folder_path, true)
    }

    /// Opens a Bruker 1D experiment folder with explicit control over whether `self.dirty` is set.
    /// Auto-loading bundled demo fixtures passes `mark_dirty = false` so the unsaved-changes guard
    /// does not fire on an unedited study.
    pub fn open_bruker_1d_with_dirty(
        &mut self,
        folder_path: &str,
        mark_dirty: bool,
    ) -> Result<SpectraLoadedDto, String> {
        let started = Instant::now();
        let resolved = resolve_bruker_path(folder_path);
        let exp = Bruker1D::read_fast(&resolved)
            .map_err(|e| format!("Bruker 1D read failed ({}): {e}", resolved.display()))?;
        self.install_bruker_exp(resolved, exp, None, started, mark_dirty)
    }

    /// Completes a Bruker import prepared outside the engine mutex, scoping any extracted temp
    /// directory strictly to the active compound's [`LoadedBrukerSession`] (never wiping other
    /// compounds' sessions).
    pub fn finish_bruker_import(
        &mut self,
        prepared: PreparedBrukerImport,
    ) -> Result<BrukerImportDto, String> {
        let started = Instant::now();
        let loaded = self.install_bruker_exp(
            prepared.first_path,
            prepared.exp,
            prepared.temp_dir,
            started,
            true,
        )?;
        Ok(BrukerImportDto {
            loaded,
            experiments: prepared.experiments,
        })
    }

    /// Smart import of anything dropped / picked (expno, fid, pdata/1/1r, parent folder, .zip).
    pub fn import_bruker_path(&mut self, raw: &str) -> Result<BrukerImportDto, String> {
        let prepared = prepare_bruker_import(raw)?;
        self.finish_bruker_import(prepared)
    }

    pub fn reprocess_bruker_recipe(
        &mut self,
        req: UpdateRecipeRequest,
    ) -> Result<SpectraLoadedDto, String> {
        let started = Instant::now();
        for (name, val) in [
            ("ph0_deg", req.ph0_deg),
            ("ph1_deg", req.ph1_deg),
            ("pivot_ppm", req.pivot_ppm),
            ("arpls_log10_lambda", req.arpls_log10_lambda),
            ("manual_shift_delta_ppm", req.manual_shift_delta_ppm),
            ("lb_hz", req.lb_hz),
            ("gb", req.gb),
            ("ssb", req.ssb),
        ] {
            if let Some(v) = val
                && !v.is_finite()
            {
                return Err(format!(
                    "recipe parameter `{name}` must be finite (got {v})"
                ));
            }
        }
        if let Some(ref knots) = req.manual_baseline_knots_ppm {
            if knots.len() > 256 {
                return Err("manual_baseline_knots_ppm exceeds 256-knot limit".into());
            }
            if !knots.iter().all(|k| k.is_finite()) {
                return Err("manual_baseline_knots_ppm must contain finite ppm values".into());
            }
        }
        let parsed_window_fn = match req.window_fn.as_deref().map(str::trim).filter(|s| !s.is_empty())
        {
            Some(raw) => Some(parse_window_fn_name(raw)?),
            None => None,
        };
        let parsed_digmod = match req
            .digital_filter
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
        {
            Some(raw) => Some(parse_digital_filter_name(raw)?),
            None => None,
        };
        let parsed_baseline_kind = match req
            .baseline_method
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
        {
            Some(raw) => Some(parse_baseline_method_name(raw)?),
            None => None,
        };

        if self.bruker.is_none() {
            return Err("no Bruker 1D spectrum loaded".to_owned());
        }

        // Compute next recipe/knots on clones first so any processing error leaves state untouched.
        let (
            old_offset,
            old_len,
            old_phase,
            old_apod,
            old_baseline_none,
            old_baseline_lambda,
            old_knots,
            mut next_recipe,
            mut next_zf_factor,
            mut next_last_lam,
            mut next_knots,
        ) = {
            let session = self.bruker.as_ref().expect("checked Some");
            (
                session.processed.offset_ppm,
                session.processed.real.len(),
                session.processed.phase,
                session.recipe.apodization,
                matches!(session.recipe.baseline, BaselineMethod::None),
                session.processed.baseline.lambda,
                session.manual_baseline_knots_ppm.clone(),
                session.recipe.clone(),
                session.zf_factor,
                session.last_arpls_log10_lambda,
                session.manual_baseline_knots_ppm.clone(),
            )
        };

        let cur_offset = self.bruker.as_ref().expect("checked Some").processed.offset_ppm;
        let cur_sw = self
            .bruker
            .as_ref()
            .expect("checked Some")
            .processed
            .sw_ppm
            .max(1e-6);

        if req.ph0_deg.is_some() || req.ph1_deg.is_some() || req.pivot_ppm.is_some() {
            let cur = next_recipe.manual_phase.unwrap_or(old_phase);
            let pivot_frac = if let Some(piv_ppm) = req.pivot_ppm {
                ((cur_offset - piv_ppm) / cur_sw).clamp(0.0, 1.0)
            } else {
                cur.pivot_frac
            };
            next_recipe.manual_phase = Some(PhaseParams {
                ph0_deg: req.ph0_deg.unwrap_or(cur.ph0_deg),
                ph1_deg: req.ph1_deg.unwrap_or(cur.ph1_deg),
                pivot_frac,
            });
        }

        if let Some(log_lam) = req.arpls_log10_lambda {
            next_last_lam = log_lam.clamp(3.0, 9.0);
        }
        if let Some(method_kind) = parsed_baseline_kind {
            let lam = req
                .arpls_log10_lambda
                .map(|l| 10.0_f64.powf(l.clamp(3.0, 9.0)));
            match method_kind {
                "none" => {
                    next_recipe.baseline = BaselineMethod::None;
                    next_knots.clear();
                }
                "arpls" => {
                    next_recipe.baseline = BaselineMethod::ArPls {
                        lambda: lam,
                        ratio: 1e-3,
                        max_iter: 12,
                    };
                    if req.manual_baseline_knots_ppm.is_none() {
                        next_knots.clear();
                    }
                }
                "asls" => {
                    next_recipe.baseline = BaselineMethod::AsLs {
                        lambda: lam.unwrap_or_else(|| 10.0_f64.powf(next_last_lam)),
                        p: 0.005,
                        max_iter: 12,
                    };
                    if req.manual_baseline_knots_ppm.is_none() {
                        next_knots.clear();
                    }
                }
                "symmetric_arpls" => {
                    next_recipe.baseline = BaselineMethod::SymmetricArPls {
                        lambda: lam,
                        ratio: 1e-3,
                        max_iter: 12,
                    };
                    if req.manual_baseline_knots_ppm.is_none() {
                        next_knots.clear();
                    }
                }
                "spline" => {
                    next_recipe.baseline = BaselineMethod::None;
                }
                _ => {}
            }
        } else if let Some(enabled) = req.arpls_enabled {
            if enabled {
                let lambda = req
                    .arpls_log10_lambda
                    .map(|l| 10.0_f64.powf(l.clamp(3.0, 9.0)));
                next_recipe.baseline = BaselineMethod::ArPls {
                    lambda,
                    ratio: 1e-3,
                    max_iter: 12,
                };
            } else {
                next_recipe.baseline = BaselineMethod::None;
            }
            if req.manual_baseline_knots_ppm.is_none() {
                next_knots.clear();
            }
        } else if let Some(log_lam) = req.arpls_log10_lambda {
            let lam_val = 10.0_f64.powf(log_lam.clamp(3.0, 9.0));
            match next_recipe.baseline {
                BaselineMethod::ArPls { .. } => {
                    next_recipe.baseline = BaselineMethod::ArPls {
                        lambda: Some(lam_val),
                        ratio: 1e-3,
                        max_iter: 12,
                    };
                }
                BaselineMethod::SymmetricArPls { .. } => {
                    next_recipe.baseline = BaselineMethod::SymmetricArPls {
                        lambda: Some(lam_val),
                        ratio: 1e-3,
                        max_iter: 12,
                    };
                }
                BaselineMethod::AsLs { p, max_iter, .. } => {
                    next_recipe.baseline = BaselineMethod::AsLs {
                        lambda: lam_val,
                        p,
                        max_iter,
                    };
                }
                BaselineMethod::None => {}
            }
        }

        let explicit_knots = req.manual_baseline_knots_ppm.is_some();
        if let Some(mut knots) = req.manual_baseline_knots_ppm {
            knots.sort_by(|a, b| b.total_cmp(a));
            knots.dedup_by(|a, b| (*a - *b).abs() < 1e-6);
            next_knots = knots;
        }

        if let Some(auto_ref) = req.auto_reference {
            next_recipe.auto_reference = auto_ref;
        }
        if let Some(delta) = req.manual_shift_delta_ppm {
            next_recipe.manual_shift_delta_ppm = delta;
        }
        if let Some(dc) = req.dc_offset {
            next_recipe.dc_offset = dc;
        }
        if let Some(df) = parsed_digmod {
            next_recipe.digital_filter = df;
        }

        // Apodization / window function (`NONE`, `EM`, `GM`, `SINE`, `QSINE`, `TRAF`).
        if let Some(win_kind) = parsed_window_fn {
            let cur_lb = match next_recipe.apodization {
                Apodization::Em { lb_hz }
                | Apodization::Gm { lb_hz, .. }
                | Apodization::Traf { lb_hz } => lb_hz,
                _ => 0.3,
            };
            let cur_gb = match next_recipe.apodization {
                Apodization::Gm { gb, .. } => gb,
                _ => 0.1,
            };
            let cur_ssb = match next_recipe.apodization {
                Apodization::Sine { ssb } | Apodization::Qsine { ssb } => ssb,
                _ => 2.0,
            };
            next_recipe.apodization = match win_kind {
                "NONE" => Apodization::None,
                "EM" => {
                    let lb = req.lb_hz.unwrap_or_else(|| cur_lb.abs().max(0.3)).clamp(0.0, 50.0);
                    if lb > 0.0 {
                        Apodization::Em { lb_hz: lb }
                    } else {
                        Apodization::None
                    }
                }
                "GM" => {
                    let raw_lb = req.lb_hz.unwrap_or_else(|| {
                        if cur_lb.abs() > 1e-6 {
                            -cur_lb.abs()
                        } else {
                            -1.0
                        }
                    });
                    let lb = -raw_lb.abs().clamp(0.05, 50.0);
                    let gb = req.gb.unwrap_or(cur_gb).clamp(0.01, 1.0);
                    Apodization::Gm { lb_hz: lb, gb }
                }
                "SINE" => {
                    let ssb = req.ssb.unwrap_or(cur_ssb).clamp(1.0, 16.0);
                    Apodization::Sine { ssb }
                }
                "QSINE" => {
                    let ssb = req.ssb.unwrap_or(cur_ssb).clamp(1.0, 16.0);
                    Apodization::Qsine { ssb }
                }
                "TRAF" => {
                    let lb = req
                        .lb_hz
                        .map(f64::abs)
                        .unwrap_or_else(|| cur_lb.abs().max(1.0))
                        .clamp(0.05, 50.0);
                    Apodization::Traf { lb_hz: lb }
                }
                _ => next_recipe.apodization,
            };
        } else {
            if let Some(lb) = req.lb_hz {
                match next_recipe.apodization {
                    Apodization::Gm { gb, .. } => {
                        let lb_eff = -lb.abs().clamp(0.05, 50.0);
                        next_recipe.apodization = Apodization::Gm {
                            lb_hz: lb_eff,
                            gb: req.gb.unwrap_or(gb).clamp(0.01, 1.0),
                        };
                    }
                    Apodization::Traf { .. } => {
                        next_recipe.apodization = Apodization::Traf {
                            lb_hz: lb.abs().clamp(0.05, 50.0),
                        };
                    }
                    _ => {
                        let lb_clamped = lb.clamp(0.0, 50.0);
                        next_recipe.apodization = if lb_clamped > 0.0 {
                            Apodization::Em { lb_hz: lb_clamped }
                        } else {
                            Apodization::None
                        };
                    }
                }
            }
            if let Some(gb) = req.gb
                && let Apodization::Gm { lb_hz, .. } = next_recipe.apodization
            {
                next_recipe.apodization = Apodization::Gm {
                    lb_hz,
                    gb: gb.clamp(0.01, 1.0),
                };
            }
            if let Some(ssb) = req.ssb {
                match next_recipe.apodization {
                    Apodization::Sine { .. } => {
                        next_recipe.apodization = Apodization::Sine {
                            ssb: ssb.clamp(1.0, 16.0),
                        };
                    }
                    Apodization::Qsine { .. } => {
                        next_recipe.apodization = Apodization::Qsine {
                            ssb: ssb.clamp(1.0, 16.0),
                        };
                    }
                    _ => {}
                }
            }
        }

        if let Some(explicit_si) = req.zero_fill_size {
            let clamped_si = explicit_si.clamp(64, 1 << 20).next_power_of_two().min(1 << 20);
            next_recipe.zero_fill_size = Some(clamped_si);
            let exp_ref = &self.bruker.as_ref().expect("checked Some").exp;
            next_zf_factor = infer_zf_factor(exp_ref, &next_recipe, clamped_si);
        } else if let Some(zf) = req.zf_factor {
            let clamped = zf.clamp(1, 8);
            next_zf_factor = clamped;
            let exp_ref = &self.bruker.as_ref().expect("checked Some").exp;
            let td_complex = if exp_ref.acqus.td >= 2 {
                exp_ref.acqus.td / 2
            } else {
                exp_ref.fid.len()
            }
            .max(64);
            let target = (td_complex.saturating_mul(clamped as usize))
                .next_power_of_two()
                .min(1 << 20);
            next_recipe.zero_fill_size = Some(target);
        }

        let processed = {
            let exp_ref = &self.bruker.as_ref().expect("checked Some").exp;
            reprocess_session_with_knots_shifted(
                &mut self.pipeline,
                exp_ref,
                &next_recipe,
                &mut next_knots,
                old_offset,
                !explicit_knots,
            )?
        };

        if req.push_undo.unwrap_or(true) {
            self.push_nmr_undo("Update 1D NMR recipe");
        }

        let session = self.bruker.as_mut().expect("checked Some");
        session.recipe = next_recipe;
        session.zf_factor = next_zf_factor;
        session.manual_baseline_knots_ppm = next_knots;
        if !matches!(session.recipe.baseline, BaselineMethod::None)
            && session.manual_baseline_knots_ppm.len() < 2
            && processed.baseline.lambda > 0.0
        {
            session.last_arpls_log10_lambda = processed.baseline.lambda.log10().clamp(3.0, 9.0);
        } else {
            session.last_arpls_log10_lambda = next_last_lam;
        }
        let phase_changed = (processed.phase.ph0_deg - old_phase.ph0_deg).abs() > 1e-6
            || (processed.phase.ph1_deg - old_phase.ph1_deg).abs() > 1e-6
            || (processed.phase.pivot_frac - old_phase.pivot_frac).abs() > 1e-6;
        let baseline_changed = matches!(session.recipe.baseline, BaselineMethod::None)
            != old_baseline_none
            || (processed.baseline.lambda - old_baseline_lambda).abs() > 1e-6
            || session.manual_baseline_knots_ppm != old_knots;
        let needs_reintegrate = processed.real.len() != old_len
            || phase_changed
            || session.recipe.apodization != old_apod
            || baseline_changed;
        let new_offset = processed.offset_ppm;
        session.processed = processed;
        if let Some(ref s) = self.bruker {
            sync_multiplets_after_reprocess(
                &mut self.multiplets,
                &s.processed,
                old_offset,
                needs_reintegrate,
            );
            let delta_ppm = new_offset - old_offset;
            if delta_ppm.is_finite() && delta_ppm.abs() > 1e-12 {
                for pk in &mut self.manual_peaks {
                    pk.ppm += delta_ppm;
                }
            }
        }
        let dto = build_spectra_dto(
            self.bruker.as_ref().expect("bruker session present"),
            &self.manual_peaks,
            started.elapsed().as_secs_f64() * 1000.0,
        );
        self.mark_dirty();

        Ok(dto)
    }

    /// Interactively updates the PH1 phase pivot in ppm. When `preserve_pivot_phase` is `true`,
    /// adjusts `ph0_deg` by `+ph1_deg * (new_pivot_frac - old_pivot_frac)` so the visible phase
    /// at every point remains continuous while future PH1 drags rotate cleanly around the new pivot.
    pub fn set_phase_pivot_ppm(
        &mut self,
        pivot_ppm: f64,
        preserve_pivot_phase: bool,
    ) -> Result<SpectraLoadedDto, String> {
        if !pivot_ppm.is_finite() {
            return Err(format!("pivot_ppm must be finite (got {pivot_ppm})"));
        }
        let (ph0_next, ph1_cur) = {
            let session = self
                .bruker
                .as_ref()
                .ok_or_else(|| "no Bruker 1D spectrum loaded".to_owned())?;
            let p = &session.processed;
            let cur = session.recipe.manual_phase.unwrap_or(p.phase);
            let sw = p.sw_ppm.max(1e-6);
            let new_pivot_frac = ((p.offset_ppm - pivot_ppm) / sw).clamp(0.0, 1.0);
            let ph0 = if preserve_pivot_phase {
                wrap_deg_180(cur.ph0_deg + cur.ph1_deg * (new_pivot_frac - cur.pivot_frac))
            } else {
                cur.ph0_deg
            };
            (ph0, cur.ph1_deg)
        };

        self.reprocess_bruker_recipe(UpdateRecipeRequest {
            ph0_deg: Some(ph0_next),
            ph1_deg: Some(ph1_cur),
            pivot_ppm: Some(pivot_ppm),
            ..UpdateRecipeRequest::default()
        })
    }

    pub fn run_auto_phase(&mut self) -> Result<AutoPhaseDto, String> {
        let started = Instant::now();
        if self.bruker.is_some() {
            let (old_offset, old_len, old_phase, next_recipe, mut knots) = {
                let s = self.bruker.as_ref().expect("checked Some");
                let mut r = s.recipe.clone();
                r.manual_phase = None;
                (
                    s.processed.offset_ppm,
                    s.processed.real.len(),
                    s.processed.phase,
                    r,
                    s.manual_baseline_knots_ppm.clone(),
                )
            };
            let processed = {
                let exp_ref = &self.bruker.as_ref().expect("checked Some").exp;
                reprocess_session_with_knots_shifted(
                    &mut self.pipeline,
                    exp_ref,
                    &next_recipe,
                    &mut knots,
                    old_offset,
                    true,
                )
                .map_err(|e| format!("auto-phase failed: {e}"))?
            };
            self.push_nmr_undo("Auto-phase 1D NMR");
            let method = match processed.auto_phase.map(|a| a.method) {
                Some(AutoPhaseMethod::WingSymmetry) => "wing_symmetry",
                _ => "high_pass_acme",
            };
            let pivot_ppm = processed.offset_ppm - processed.phase.pivot_frac * processed.sw_ppm;
            let phase_changed = (processed.phase.ph0_deg - old_phase.ph0_deg).abs() > 1e-6
                || (processed.phase.ph1_deg - old_phase.ph1_deg).abs() > 1e-6
                || (processed.phase.pivot_frac - old_phase.pivot_frac).abs() > 1e-6;
            let needs_reintegrate = processed.real.len() != old_len || phase_changed;
            let dto = AutoPhaseDto {
                ph0_deg: processed.phase.ph0_deg,
                ph1_deg: processed.phase.ph1_deg,
                pivot_ppm,
                method: method.into(),
                elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
            };
            if let Some(session) = self.bruker.as_mut() {
                session.recipe.manual_phase = None;
                session.manual_baseline_knots_ppm = knots;
                session.processed = processed;
            }
            if let Some(ref s) = self.bruker {
                sync_multiplets_after_reprocess(
                    &mut self.multiplets,
                    &s.processed,
                    old_offset,
                    needs_reintegrate,
                );
            }
            self.mark_dirty();
            return Ok(dto);
        }

        Ok(AutoPhaseDto {
            ph0_deg: 0.0,
            ph1_deg: 0.0,
            pivot_ppm: 7.26,
            method: "high_pass_acme".into(),
            elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
        })
    }

    /// Produces a Tier-2 `NMR1` raw binary frame from the loaded Bruker 1D spectrum via `nmr-dsp`.
    /// During interactive phase or PH1 pivot dragging, invokes `Processed1D::drag_phase_to_nmr1`
    /// (`< 1.0 ms`!).
    pub fn render_spectra_frame_nmr1(&self, req: &SpectraFrameRequest) -> Option<Vec<u8>> {
        let session = self.bruker.as_ref()?;
        let p = &session.processed;
        let n = p.real.len();
        if n == 0 {
            return None;
        }
        let num_bins = req.num_bins.clamp(128, 4096) as usize;
        let sw = p.sw_ppm.max(1e-6);

        let k_start_f = ((p.offset_ppm - f64::from(req.ppm_left)) / sw) * (n as f64);
        let k_end_f = ((p.offset_ppm - f64::from(req.ppm_right)) / sw) * (n as f64);
        let k_start = (k_start_f.floor().max(0.0) as usize).min(n.saturating_sub(1));
        let k_end = (k_end_f.ceil().max((k_start + 1) as f64) as usize).min(n);

        let pivot_frac = ((p.offset_ppm - f64::from(req.pivot_ppm)) / sw).clamp(0.0, 1.0);
        let pivot_differs = (pivot_frac - p.phase.pivot_frac).abs() > 1e-5
            && (f64::from(req.ph1_deg).abs() > 1e-4 || p.phase.ph1_deg.abs() > 1e-4);
        let phase_differs = (f64::from(req.ph0_deg) - p.phase.ph0_deg).abs() > 1e-3
            || (f64::from(req.ph1_deg) - p.phase.ph1_deg).abs() > 1e-3
            || pivot_differs;

        if req.dragging_phase || phase_differs {
            let params = PhaseParams {
                ph0_deg: f64::from(req.ph0_deg),
                ph1_deg: f64::from(req.ph1_deg),
                pivot_frac,
            };
            Some(p.drag_phase_to_nmr1(k_start, k_end, num_bins, params))
        } else {
            Some(p.viewport_to_nmr1(k_start, k_end, num_bins))
        }
    }

    // =========================================================================
    // 1D NMR Workbench (Multiplets, Integration, Experimental Draft, Figure Export)
    // =========================================================================

    pub fn analyze_multiplets(
        &mut self,
        expected_total_h: Option<f64>,
    ) -> Result<Vec<MultipletDto>, String> {
        self.analyze_multiplets_internal(expected_total_h, true)
    }

    fn analyze_multiplets_internal(
        &mut self,
        expected_total_h: Option<f64>,
        mark_dirty: bool,
    ) -> Result<Vec<MultipletDto>, String> {
        let session = self
            .bruker
            .as_ref()
            .ok_or_else(|| "no Bruker 1D spectrum loaded".to_owned())?;
        let p = &session.processed;
        let is_1h = is_proton_nucleus(&session.exp.acqus.nuc1);
        let mut cfg =
            MultipletConfig::for_experiment(&session.exp.acqus.nuc1, &session.exp.acqus.pulprog);
        let explicit_total_h = expected_total_h.filter(|v| v.is_finite() && *v > 0.0);
        cfg.expected_total_h = if let Some(h) = explicit_total_h {
            Some(h)
        } else if is_1h {
            let inferred = infer_scene_proton_count(&self.scene);
            (inferred > 0).then_some(inferred as f64)
        } else {
            None
        };
        let found = analyze_multiplets(
            &p.real,
            p.offset_ppm,
            p.sw_hz,
            p.sf_mhz,
            &session.exp.acqus.solvent,
            &cfg,
        );
        let mut records: Vec<MultipletRecord> = found
            .into_iter()
            .map(|m| MultipletRecord {
                id: Uuid::now_v7(),
                k_start: m.k_start,
                k_end: m.k_end,
                ppm_center: m.ppm_center,
                ppm_high: m.ppm_high,
                ppm_low: m.ppm_low,
                raw_area: m.raw_area,
                n_h: m.normalized_h,
                lines_hz: m.lines_hz,
                multiplicity: m.multiplicity,
                j_hz: m.j_hz,
                label: Some(m.id),
            })
            .collect();

        if is_1h && records.iter().any(|m| m.n_h.is_none()) {
            let min_pos_area = records
                .iter()
                .map(|m| m.raw_area)
                .filter(|a| a.is_finite() && *a > 1e-30)
                .fold(f64::INFINITY, f64::min);
            if min_pos_area.is_finite() && min_pos_area > 1e-30 {
                let scale = 1.0 / min_pos_area;
                for m in &mut records {
                    let val = (m.raw_area * scale).max(0.0);
                    m.n_h = Some(if val.is_finite() { val } else { 0.0 });
                }
            } else {
                for m in &mut records {
                    m.n_h = Some(0.0);
                }
            }
        }

        let active_sid = self.active_1d_spectrum_id().map(str::to_owned);
        if mark_dirty {
            self.push_nmr_undo("Auto-analyze 1D multiplets");
        }
        self.multiplets = records;
        if let Some(sid) = active_sid {
            self.assignments.retain(|link| link.spectrum_id != sid);
        } else {
            self.assignments.clear();
        }
        if mark_dirty {
            self.mark_dirty();
        }
        Ok(self.get_multiplets())
    }

    #[must_use]
    pub fn get_multiplets(&self) -> Vec<MultipletDto> {
        self.multiplets.iter().map(multiplet_to_dto).collect()
    }

    /// Lists manual 1D NMR peaks on the active spectrum sorted downfield -> upfield (descending ppm).
    #[must_use]
    pub fn list_manual_peaks(&self) -> Vec<ManualPeakDto> {
        let mut peaks = self.manual_peaks.clone();
        peaks.sort_by(|a, b| b.ppm.total_cmp(&a.ppm));
        peaks
    }

    /// Adds a manual 1D peak pick at `ppm` (interpolating exact intensity from the active processed
    /// 1D spectrum) and pushes one undo snapshot onto the NMR undo stack.
    pub fn add_manual_peak(&mut self, ppm: f64) -> Result<Vec<ManualPeakDto>, String> {
        if !ppm.is_finite() {
            return Err("manual peak ppm must be finite".into());
        }
        let session = self
            .bruker
            .as_ref()
            .ok_or_else(|| "no Bruker 1D spectrum loaded".to_owned())?;
        let p = &session.processed;
        let n = p.real.len();
        if n < 2 {
            return Err("spectrum is empty".into());
        }
        let hi = p.offset_ppm.max(p.offset_ppm - p.sw_ppm);
        let lo = p.offset_ppm.min(p.offset_ppm - p.sw_ppm);
        if ppm < lo - 1e-3 || ppm > hi + 1e-3 {
            return Err(format!(
                "peak position {ppm:.3} ppm is outside spectrum range [{lo:.2}, {hi:.2}] ppm"
            ));
        }
        let sw = p.sw_ppm.max(1e-6);
        let idx_f = (((p.offset_ppm - ppm) / sw) * n as f64).clamp(0.0, (n - 1) as f64);
        let k0 = idx_f.floor() as usize;
        let k1 = (k0 + 1).min(n - 1);
        let frac = (idx_f - k0 as f64).clamp(0.0, 1.0);
        let intensity = p.real[k0] * (1.0 - frac) + p.real[k1] * frac;
        let intensity = if intensity.is_finite() { intensity } else { 0.0 };

        self.push_nmr_undo(format!("Add manual peak at {ppm:.2} ppm"));
        self.manual_peaks.push(ManualPeakDto {
            id: format!("pk_{}", Uuid::now_v7()),
            ppm,
            intensity,
            label: Some(format!("{ppm:.2}")),
            manual: true,
        });
        self.manual_peaks.sort_by(|a, b| b.ppm.total_cmp(&a.ppm));
        self.mark_dirty();
        Ok(self.list_manual_peaks())
    }

    /// Deletes a manual 1D peak pick by `peak_id` and pushes one undo snapshot.
    pub fn delete_manual_peak(&mut self, peak_id: &str) -> Result<Vec<ManualPeakDto>, String> {
        let target = peak_id.trim();
        let pos = self
            .manual_peaks
            .iter()
            .position(|pk| pk.id == target)
            .ok_or_else(|| format!("manual peak `{peak_id}` not found"))?;
        self.push_nmr_undo(format!("Delete manual peak {target}"));
        self.manual_peaks.remove(pos);
        self.mark_dirty();
        Ok(self.list_manual_peaks())
    }

    /// Edits a 1D multiplet's label, multiplicity, coupling constants `j_hz`, and/or chemical
    /// shift `shift_ppm` cleanly with undo support.
    pub fn edit_multiplet(
        &mut self,
        id: &str,
        label: Option<String>,
        multiplicity: Option<String>,
        j_hz: Option<Vec<f64>>,
        shift_ppm: Option<f64>,
    ) -> Result<Vec<MultipletDto>, String> {
        self.edit_multiplet_full(&EditMultipletSpec {
            id: id.to_owned(),
            label,
            multiplicity,
            j_hz,
            shift_ppm,
            ppm_high: None,
            ppm_low: None,
            normalized_h: None,
        })
    }

    /// Full manual multiplet edit supporting label, multiplicity, `j_hz`, `shift_ppm`, integration
    /// bounds (`ppm_high`/`ppm_low`), and explicit `normalized_h` with undo support.
    pub fn edit_multiplet_full(
        &mut self,
        spec: &EditMultipletSpec,
    ) -> Result<Vec<MultipletDto>, String> {
        let target = spec.id.trim();
        let pos = self
            .multiplets
            .iter()
            .position(|m| m.id.to_string() == target || m.label.as_deref() == Some(target))
            .ok_or_else(|| format!("multiplet `{}` not found", spec.id))?;

        if let Some(s) = spec.shift_ppm
            && !s.is_finite()
        {
            return Err("shift_ppm must be finite".into());
        }
        if let Some(hi) = spec.ppm_high
            && !hi.is_finite()
        {
            return Err("ppm_high must be finite".into());
        }
        if let Some(lo) = spec.ppm_low
            && !lo.is_finite()
        {
            return Err("ppm_low must be finite".into());
        }
        if let Some(nh) = spec.normalized_h
            && (!nh.is_finite() || nh < 0.0)
        {
            return Err("normalized_h must be finite and non-negative".into());
        }
        if let Some(ref js) = spec.j_hz {
            if js.len() > 16 {
                return Err("too many coupling constants (max 16)".into());
            }
            if !js.iter().all(|j| j.is_finite() && *j >= 0.0 && *j <= 1000.0) {
                return Err("coupling constants j_hz must be finite and in [0, 1000] Hz".into());
            }
        }
        if let Some(ref mult) = spec.multiplicity
            && mult.trim().is_empty()
        {
            return Err("multiplicity cannot be empty".into());
        }

        // Validate updated integration bounds before mutating.
        let new_bounds = match (spec.ppm_high, spec.ppm_low) {
            (Some(h), Some(l)) => {
                let hi = h.max(l);
                let lo = h.min(l);
                if (hi - lo) < 1e-5 {
                    return Err("multiplet ppm range must have positive width".into());
                }
                Some((hi, lo))
            }
            (Some(h), None) => {
                let lo = self.multiplets[pos].ppm_low;
                if h <= lo + 1e-5 {
                    return Err("ppm_high must be greater than ppm_low".into());
                }
                Some((h, lo))
            }
            (None, Some(l)) => {
                let hi = self.multiplets[pos].ppm_high;
                if hi <= l + 1e-5 {
                    return Err("ppm_low must be less than ppm_high".into());
                }
                Some((hi, l))
            }
            (None, None) => None,
        };

        // Capture existing integral calibration scale BEFORE mutating `raw_area` so bounds or
        // out-of-bounds shift updates keep `n_h` consistent with `raw_area`.
        let old_raw_area = self.multiplets[pos].raw_area;
        let old_n_h = self.multiplets[pos].n_h;
        let calibration_scale = old_n_h
            .filter(|v| v.is_finite() && *v > 0.0)
            .and_then(|nh| {
                (old_raw_area.is_finite() && old_raw_area > 1e-30).then(|| nh / old_raw_area)
            })
            .or_else(|| {
                self.multiplets.iter().find_map(|other| {
                    let nh = other.n_h.filter(|v| v.is_finite() && *v > 0.0)?;
                    (other.raw_area.is_finite() && other.raw_area > 1e-30)
                        .then(|| nh / other.raw_area)
                })
            });

        self.push_nmr_undo(format!("Edit multiplet {}", spec.id));

        if let Some((hi, lo)) = new_bounds {
            if let Some(session) = self.bruker.as_ref() {
                let p = &session.processed;
                let n = p.real.len();
                if n >= 2 {
                    let sw = p.sw_ppm.max(1e-6);
                    let k_start = (((p.offset_ppm - hi) / sw) * n as f64)
                        .floor()
                        .clamp(0.0, (n - 1) as f64) as usize;
                    let k_end = (((p.offset_ppm - lo) / sw) * n as f64)
                        .ceil()
                        .clamp(k_start as f64, (n - 1) as f64)
                        as usize;
                    let region = integrate_region(
                        &p.real,
                        p.offset_ppm,
                        p.sw_hz,
                        p.sf_mhz,
                        k_start,
                        k_end,
                        true,
                    );
                    let m = &mut self.multiplets[pos];
                    m.k_start = region.k_start;
                    m.k_end = region.k_end;
                    m.ppm_high = hi;
                    m.ppm_low = lo;
                    m.raw_area = region.raw_area;
                    if spec.normalized_h.is_none()
                        && let Some(scale) = calibration_scale
                        && (old_n_h.is_some() || !is_carbon_nucleus(&session.exp.acqus.nuc1))
                    {
                        let rescaled = (region.raw_area * scale).max(0.0);
                        if rescaled.is_finite() {
                            m.n_h = Some(rescaled);
                        }
                    }
                }
            } else {
                let m = &mut self.multiplets[pos];
                m.ppm_high = hi;
                m.ppm_low = lo;
            }
            if spec.shift_ppm.is_none() {
                self.multiplets[pos].ppm_center = 0.5 * (hi + lo);
            }
        }

        if let Some(ref lbl) = spec.label {
            let trimmed = lbl.trim();
            self.multiplets[pos].label = (!trimmed.is_empty()).then(|| trimmed.to_owned());
        }
        if let Some(ref mult) = spec.multiplicity {
            self.multiplets[pos].multiplicity = mult.trim().to_owned();
        }
        if let Some(ref js) = spec.j_hz {
            let mut sorted = js.clone();
            sorted.sort_by(|a, b| b.total_cmp(a));
            self.multiplets[pos].j_hz = sorted;
        }
        if let Some(shift) = spec.shift_ppm {
            let delta = shift - self.multiplets[pos].ppm_center;
            let shifted_bounds = new_bounds.is_none()
                && (shift > self.multiplets[pos].ppm_high
                    || shift < self.multiplets[pos].ppm_low);
            self.multiplets[pos].ppm_center = shift;
            if shifted_bounds {
                let hi = self.multiplets[pos].ppm_high + delta;
                let lo = self.multiplets[pos].ppm_low + delta;
                self.multiplets[pos].ppm_high = hi;
                self.multiplets[pos].ppm_low = lo;
                if let Some(session) = self.bruker.as_ref() {
                    let p = &session.processed;
                    let delta_hz = delta * p.sf_mhz;
                    if delta_hz.is_finite() {
                        for hz in &mut self.multiplets[pos].lines_hz {
                            *hz += delta_hz;
                        }
                    }
                    let n = p.real.len();
                    if n >= 2 {
                        let sw = p.sw_ppm.max(1e-6);
                        let k_start = (((p.offset_ppm - hi) / sw) * n as f64)
                            .floor()
                            .clamp(0.0, (n - 1) as f64)
                            as usize;
                        let k_end = (((p.offset_ppm - lo) / sw) * n as f64)
                            .ceil()
                            .clamp(k_start as f64, (n - 1) as f64)
                            as usize;
                        let region = integrate_region(
                            &p.real,
                            p.offset_ppm,
                            p.sw_hz,
                            p.sf_mhz,
                            k_start,
                            k_end,
                            true,
                        );
                        let m = &mut self.multiplets[pos];
                        m.k_start = region.k_start;
                        m.k_end = region.k_end;
                        m.raw_area = region.raw_area;
                        if spec.normalized_h.is_none()
                            && let Some(scale) = calibration_scale
                            && (old_n_h.is_some()
                                || !is_carbon_nucleus(&session.exp.acqus.nuc1))
                        {
                            let rescaled = (region.raw_area * scale).max(0.0);
                            if rescaled.is_finite() {
                                m.n_h = Some(rescaled);
                            }
                        }
                    }
                }
            }
        }
        if let Some(nh) = spec.normalized_h {
            self.multiplets[pos].n_h = Some(nh);
        }

        self.multiplets
            .sort_by(|a, b| b.ppm_center.total_cmp(&a.ppm_center));
        self.mark_dirty();
        Ok(self.get_multiplets())
    }

    /// Merges two or more 1D multiplets into a single combined multiplet region, migrating
    /// existing atom assignments onto the merged multiplet and pushing one undo snapshot.
    pub fn merge_multiplets(&mut self, ids: &[String]) -> Result<Vec<MultipletDto>, String> {
        if ids.len() < 2 {
            return Err("merge_multiplets requires at least 2 multiplet IDs".into());
        }
        let mut indices: Vec<usize> = Vec::with_capacity(ids.len());
        for raw in ids {
            let target = raw.trim();
            let pos = self
                .multiplets
                .iter()
                .position(|m| m.id.to_string() == target || m.label.as_deref() == Some(target))
                .ok_or_else(|| format!("multiplet `{raw}` not found"))?;
            if !indices.contains(&pos) {
                indices.push(pos);
            }
        }
        if indices.len() < 2 {
            return Err("merge_multiplets requires at least 2 distinct multiplets".into());
        }
        indices.sort_unstable();

        self.push_nmr_undo(format!("Merge {} multiplets", indices.len()));

        // Determine existing integral calibration scale before mutating.
        let existing_scale = self.multiplets.iter().find_map(|m| {
            let nh = m.n_h.filter(|v| v.is_finite() && *v > 0.0)?;
            (m.raw_area.is_finite() && m.raw_area > 1e-30).then(|| nh / m.raw_area)
        });

        let selected: Vec<MultipletRecord> =
            indices.iter().map(|&i| self.multiplets[i].clone()).collect();
        // Keep the downfield-most multiplet's UUID and label so assignments remain stable.
        let keeper = selected
            .iter()
            .max_by(|a, b| a.ppm_center.total_cmp(&b.ppm_center))
            .expect("at least 2 selected")
            .clone();
        let keeper_id_str = keeper.id.to_string();

        let ppm_high = selected
            .iter()
            .map(|m| m.ppm_high)
            .fold(f64::NEG_INFINITY, f64::max);
        let ppm_low = selected
            .iter()
            .map(|m| m.ppm_low)
            .fold(f64::INFINITY, f64::min);
        let mut k_start = selected.iter().map(|m| m.k_start).min().unwrap_or(0);
        let mut k_end = selected.iter().map(|m| m.k_end).max().unwrap_or(k_start);

        let mut lines_hz: Vec<f64> = selected
            .iter()
            .flat_map(|m| m.lines_hz.iter().copied())
            .filter(|v| v.is_finite())
            .collect();
        lines_hz.sort_by(|a, b| b.total_cmp(a));
        lines_hz.dedup_by(|a, b| (*a - *b).abs() < 0.05);

        let sum_nh_opt: Option<f64> = if selected.iter().all(|m| m.n_h.is_some()) {
            Some(selected.iter().filter_map(|m| m.n_h).sum())
        } else {
            None
        };

        let (raw_area, n_h) = if let Some(session) = self.bruker.as_ref() {
            let p = &session.processed;
            let n = p.real.len();
            if n >= 2 {
                let sw = p.sw_ppm.max(1e-6);
                let ks = (((p.offset_ppm - ppm_high) / sw) * n as f64)
                    .floor()
                    .clamp(0.0, (n - 1) as f64) as usize;
                let ke = (((p.offset_ppm - ppm_low) / sw) * n as f64)
                    .ceil()
                    .clamp(ks as f64, (n - 1) as f64) as usize;
                let region = integrate_region(
                    &p.real,
                    p.offset_ppm,
                    p.sw_hz,
                    p.sf_mhz,
                    ks,
                    ke,
                    true,
                );
                k_start = region.k_start;
                k_end = region.k_end;
                let nh = if is_carbon_nucleus(&session.exp.acqus.nuc1) {
                    None
                } else {
                    sum_nh_opt.or_else(|| {
                        existing_scale
                            .map(|s| (region.raw_area * s).max(0.0))
                            .filter(|v| v.is_finite())
                    })
                };
                (region.raw_area, nh)
            } else {
                (selected.iter().map(|m| m.raw_area).sum(), sum_nh_opt)
            }
        } else {
            (selected.iter().map(|m| m.raw_area).sum(), sum_nh_opt)
        };

        let total_pos_area: f64 = selected
            .iter()
            .map(|m| m.raw_area.abs())
            .filter(|a| a.is_finite())
            .sum();
        let ppm_center = if total_pos_area > 1e-30 {
            selected
                .iter()
                .map(|m| m.ppm_center * m.raw_area.abs())
                .sum::<f64>()
                / total_pos_area
        } else {
            0.5 * (ppm_high + ppm_low)
        };

        // Migrate assignments targeting any absorbed multiplet ID/label on the active spectrum
        // onto `keeper_id_str` without touching parked spectra's assignments.
        let active_sid = self.active_1d_spectrum_id().map(str::to_owned);
        let absorbed_keys: std::collections::BTreeSet<String> = selected
            .iter()
            .flat_map(|m| {
                let mut v = vec![m.id.to_string()];
                if let Some(ref l) = m.label {
                    v.push(l.clone());
                }
                v
            })
            .collect();
        for link in &mut self.assignments {
            if active_sid.as_deref().is_some_and(|sid| link.spectrum_id != sid) {
                continue;
            }
            if let SpectralTargetId::Multiplet { multiplet_id } = &mut link.spectral_target
                && absorbed_keys.contains(multiplet_id.as_str())
            {
                *multiplet_id = keeper_id_str.clone();
            }
        }
        // Deduplicate migrated assignments.
        let mut deduped_links = Vec::with_capacity(self.assignments.len());
        for link in self.assignments.drain(..) {
            let dup = deduped_links.iter().any(|existing: &AssignmentLink| {
                existing.spectrum_id == link.spectrum_id
                    && existing.targets == link.targets
                    && existing.spectral_target == link.spectral_target
            });
            if !dup {
                deduped_links.push(link);
            }
        }
        self.assignments = deduped_links;

        for &idx in indices.iter().rev() {
            self.multiplets.remove(idx);
        }
        self.multiplets.push(MultipletRecord {
            id: keeper.id,
            k_start,
            k_end,
            ppm_center,
            ppm_high,
            ppm_low,
            raw_area,
            n_h,
            lines_hz,
            multiplicity: "m".to_owned(),
            j_hz: Vec::new(),
            label: keeper.label,
        });
        self.multiplets
            .sort_by(|a, b| b.ppm_center.total_cmp(&a.ppm_center));
        self.mark_dirty();
        Ok(self.get_multiplets())
    }

    /// Splits a 1D multiplet at `split_ppm` (strictly inside `(ppm_low, ppm_high)`) into downfield
    /// and upfield sub-multiplets, re-integrating both halves and pushing one undo snapshot.
    pub fn split_multiplet(
        &mut self,
        id: &str,
        split_ppm: f64,
    ) -> Result<Vec<MultipletDto>, String> {
        if !split_ppm.is_finite() {
            return Err("split_ppm must be finite".into());
        }
        let target = id.trim();
        let pos = self
            .multiplets
            .iter()
            .position(|m| m.id.to_string() == target || m.label.as_deref() == Some(target))
            .ok_or_else(|| format!("multiplet `{id}` not found"))?;

        let orig = self.multiplets[pos].clone();
        let hi = orig.ppm_high.max(orig.ppm_low);
        let lo = orig.ppm_high.min(orig.ppm_low);
        if split_ppm <= lo + 1e-5 || split_ppm >= hi - 1e-5 {
            return Err(format!(
                "split_ppm ({split_ppm:.4}) must lie strictly inside multiplet range ({lo:.4}, {hi:.4})"
            ));
        }

        self.push_nmr_undo(format!("Split multiplet {id} at {split_ppm:.2} ppm"));

        let base_label = orig
            .label
            .clone()
            .unwrap_or_else(|| next_unused_multiplet_label(&self.multiplets));
        let left_label = format!("{base_label}a");
        let right_label = format!("{base_label}b");

        let (left_rec, right_rec) = if let Some(session) = self.bruker.as_ref() {
            let p = &session.processed;
            let n = p.real.len();
            let sw = p.sw_ppm.max(1e-6);
            let k_start = orig.k_start.min(n.saturating_sub(1));
            let k_end = orig.k_end.min(n.saturating_sub(1)).max(k_start);
            let k_split = (((p.offset_ppm - split_ppm) / sw) * n as f64)
                .round()
                .clamp(k_start as f64, k_end as f64) as usize;

            let left_reg = integrate_region(
                &p.real,
                p.offset_ppm,
                p.sw_hz,
                p.sf_mhz,
                k_start,
                k_split,
                true,
            );
            let right_reg = integrate_region(
                &p.real,
                p.offset_ppm,
                p.sw_hz,
                p.sf_mhz,
                k_split,
                k_end,
                true,
            );
            let split_hz = split_ppm * p.sf_mhz;
            let left_lines: Vec<f64> = orig
                .lines_hz
                .iter()
                .copied()
                .filter(|&hz| hz >= split_hz)
                .collect();
            let right_lines: Vec<f64> = orig
                .lines_hz
                .iter()
                .copied()
                .filter(|&hz| hz < split_hz)
                .collect();

            let (left_nh, right_nh) = if let Some(total_nh) = orig.n_h {
                let sum_area = left_reg.raw_area + right_reg.raw_area;
                if left_reg.raw_area >= 0.0 && right_reg.raw_area >= 0.0 && sum_area > 1e-30 {
                    let frac = (left_reg.raw_area / sum_area).clamp(0.0, 1.0);
                    (Some(total_nh * frac), Some(total_nh * (1.0 - frac)))
                } else {
                    let frac = ((hi - split_ppm) / (hi - lo)).clamp(0.0, 1.0);
                    (Some(total_nh * frac), Some(total_nh * (1.0 - frac)))
                }
            } else {
                (None, None)
            };

            let left_center = if !left_lines.is_empty() && p.sf_mhz > 0.0 {
                (left_lines.iter().sum::<f64>() / left_lines.len() as f64) / p.sf_mhz
            } else {
                0.5 * (hi + split_ppm)
            };
            let right_center = if !right_lines.is_empty() && p.sf_mhz > 0.0 {
                (right_lines.iter().sum::<f64>() / right_lines.len() as f64) / p.sf_mhz
            } else {
                0.5 * (split_ppm + lo)
            };

            let l_mult = if left_lines.len() <= 1 { "s" } else { "m" }.to_owned();
            let r_mult = if right_lines.len() <= 1 { "s" } else { "m" }.to_owned();

            (
                MultipletRecord {
                    id: orig.id,
                    k_start: left_reg.k_start,
                    k_end: left_reg.k_end,
                    ppm_center: left_center,
                    ppm_high: hi,
                    ppm_low: split_ppm,
                    raw_area: left_reg.raw_area,
                    n_h: left_nh,
                    lines_hz: left_lines,
                    multiplicity: l_mult,
                    j_hz: Vec::new(),
                    label: Some(left_label),
                },
                MultipletRecord {
                    id: Uuid::now_v7(),
                    k_start: right_reg.k_start,
                    k_end: right_reg.k_end,
                    ppm_center: right_center,
                    ppm_high: split_ppm,
                    ppm_low: lo,
                    raw_area: right_reg.raw_area,
                    n_h: right_nh,
                    lines_hz: right_lines,
                    multiplicity: r_mult,
                    j_hz: Vec::new(),
                    label: Some(right_label),
                },
            )
        } else {
            let frac = ((hi - split_ppm) / (hi - lo)).clamp(0.0, 1.0);
            let k_span = orig.k_end.saturating_sub(orig.k_start);
            let k_split = orig.k_start + ((k_span as f64) * frac).round() as usize;
            (
                MultipletRecord {
                    id: orig.id,
                    k_start: orig.k_start,
                    k_end: k_split,
                    ppm_center: 0.5 * (hi + split_ppm),
                    ppm_high: hi,
                    ppm_low: split_ppm,
                    raw_area: orig.raw_area * frac,
                    n_h: orig.n_h.map(|v| v * frac),
                    lines_hz: Vec::new(),
                    multiplicity: orig.multiplicity.clone(),
                    j_hz: Vec::new(),
                    label: Some(left_label),
                },
                MultipletRecord {
                    id: Uuid::now_v7(),
                    k_start: k_split,
                    k_end: orig.k_end,
                    ppm_center: 0.5 * (split_ppm + lo),
                    ppm_high: split_ppm,
                    ppm_low: lo,
                    raw_area: orig.raw_area * (1.0 - frac),
                    n_h: orig.n_h.map(|v| v * (1.0 - frac)),
                    lines_hz: Vec::new(),
                    multiplicity: orig.multiplicity,
                    j_hz: Vec::new(),
                    label: Some(right_label),
                },
            )
        };

        self.multiplets.remove(pos);
        self.multiplets.push(left_rec);
        self.multiplets.push(right_rec);
        self.multiplets
            .sort_by(|a, b| b.ppm_center.total_cmp(&a.ppm_center));
        self.mark_dirty();
        Ok(self.get_multiplets())
    }

    pub fn add_integral_region(
        &mut self,
        ppm_high: f64,
        ppm_low: f64,
    ) -> Result<Vec<MultipletDto>, String> {
        let session = self
            .bruker
            .as_ref()
            .ok_or_else(|| "no Bruker 1D spectrum loaded".to_owned())?;
        if !(ppm_high.is_finite() && ppm_low.is_finite()) {
            return Err("integral ppm bounds must be finite".into());
        }
        let hi = ppm_high.max(ppm_low);
        let lo = ppm_high.min(ppm_low);
        if (hi - lo) < 1e-5 {
            return Err("integral region width must be > 0 ppm".into());
        }
        let p = &session.processed;
        let n = p.real.len();
        if n < 2 {
            return Err("spectrum is empty".into());
        }
        let sw = p.sw_ppm.max(1e-6);
        let k_start = (((p.offset_ppm - hi) / sw) * n as f64)
            .floor()
            .clamp(0.0, (n - 1) as f64) as usize;
        let k_end = (((p.offset_ppm - lo) / sw) * n as f64)
            .ceil()
            .clamp(k_start as f64, (n - 1) as f64) as usize;
        let region = integrate_region(
            &p.real,
            p.offset_ppm,
            p.sw_hz,
            p.sf_mhz,
            k_start,
            k_end,
            true,
        );

        // Pick lines inside this region for display / experimental drafting.
        let mut cfg =
            MultipletConfig::for_experiment(&session.exp.acqus.nuc1, &session.exp.acqus.pulprog);
        cfg.exclude_solvent_and_ref = false;
        let peaks_in_region: Vec<_> = pick_peaks_1d(
            &p.real,
            p.offset_ppm,
            p.sw_hz,
            p.sf_mhz,
            &session.exp.acqus.solvent,
            &cfg,
        )
        .into_iter()
        .filter(|pk| pk.ppm <= hi && pk.ppm >= lo)
        .collect();
        let lines_hz: Vec<f64> = peaks_in_region.iter().map(|pk| pk.hz_unrounded).collect();
        let ppm_center = if peaks_in_region.is_empty() {
            0.5 * (region.ppm_high + region.ppm_low)
        } else {
            peaks_in_region.iter().map(|pk| pk.ppm).sum::<f64>() / peaks_in_region.len() as f64
        };
        let multiplicity = match lines_hz.len() {
            0 | 1 => "s".to_owned(),
            _ => "m".to_owned(),
        };

        // Inherit existing integral calibration scale if any multiplet is already calibrated,
        // unless this is a 13C spectrum or the region has non-positive area.
        let is_c13 = is_carbon_nucleus(&session.exp.acqus.nuc1);
        let n_h = if is_c13 || !region.raw_area.is_finite() || region.raw_area <= 0.0 {
            None
        } else {
            let existing_scale = self.multiplets.iter().find_map(|m| {
                let nh = m.n_h.filter(|v| v.is_finite() && *v > 0.0)?;
                (m.raw_area.is_finite() && m.raw_area > 1e-30).then(|| nh / m.raw_area)
            });
            existing_scale
                .map(|s| region.raw_area * s)
                .filter(|v| v.is_finite() && *v > 0.0)
        };

        let next_label = next_unused_multiplet_label(&self.multiplets);
        self.push_nmr_undo(format!("Add integral region {hi:.2}..{lo:.2} ppm"));
        self.multiplets.push(MultipletRecord {
            id: Uuid::now_v7(),
            k_start: region.k_start,
            k_end: region.k_end,
            ppm_center,
            ppm_high: region.ppm_high,
            ppm_low: region.ppm_low,
            raw_area: region.raw_area,
            n_h,
            lines_hz,
            multiplicity,
            j_hz: Vec::new(),
            label: Some(next_label),
        });
        self.multiplets
            .sort_by(|a, b| b.ppm_center.total_cmp(&a.ppm_center));
        self.mark_dirty();
        Ok(self.get_multiplets())
    }

    pub fn delete_multiplet(&mut self, id: &str) -> Result<Vec<MultipletDto>, String> {
        let target = id.trim();
        let pos = self
            .multiplets
            .iter()
            .position(|m| m.id.to_string() == target || m.label.as_deref() == Some(target))
            .ok_or_else(|| format!("multiplet `{id}` not found"))?;
        let active_sid = self.active_1d_spectrum_id().map(str::to_owned);
        self.push_nmr_undo(format!("Delete multiplet {target}"));
        let removed = self.multiplets.remove(pos);
        let removed_uuid = removed.id.to_string();
        self.assignments.retain(|link| {
            if active_sid.as_deref().is_some_and(|sid| link.spectrum_id != sid) {
                return true;
            }
            match &link.spectral_target {
                SpectralTargetId::Multiplet { multiplet_id } => {
                    multiplet_id != &removed_uuid
                        && Some(multiplet_id.as_str()) != removed.label.as_deref()
                }
                _ => true,
            }
        });
        self.mark_dirty();
        Ok(self.get_multiplets())
    }

    pub fn calibrate_integral(
        &mut self,
        id: &str,
        reference_h: f64,
    ) -> Result<Vec<MultipletDto>, String> {
        if let Some(session) = self.bruker.as_ref()
            && is_carbon_nucleus(&session.exp.acqus.nuc1)
        {
            return Err("cannot calibrate proton integrals on a 13C spectrum".into());
        }
        if self.bruker.is_none()
            && let Some(spec) = self.persisted_spectrum.as_ref()
            && is_carbon_nucleus(&spec.meta.nucleus)
        {
            return Err("cannot calibrate proton integrals on a 13C spectrum".into());
        }
        if !(reference_h.is_finite() && reference_h > 0.0) {
            return Err("reference_h must be finite and positive".into());
        }
        let target = id.trim();
        let ref_idx = self
            .multiplets
            .iter()
            .position(|m| m.id.to_string() == target || m.label.as_deref() == Some(target))
            .ok_or_else(|| format!("multiplet `{id}` not found"))?;
        let ref_area = self.multiplets[ref_idx].raw_area;
        if !ref_area.is_finite() || ref_area <= 1e-30 {
            return Err(
                "cannot calibrate integral: target multiplet has zero or non-positive area".into(),
            );
        }
        let scale = reference_h / ref_area;
        if !(scale.is_finite() && scale > 0.0) {
            return Err(
                "cannot calibrate integral: calibration scale is non-finite or non-positive".into(),
            );
        }
        self.push_nmr_undo(format!("Calibrate integral {target} = {reference_h:.2}H"));
        let mut regions: Vec<IntegralRegion1D> = self
            .multiplets
            .iter()
            .map(|m| IntegralRegion1D {
                k_start: m.k_start,
                k_end: m.k_end,
                ppm_high: m.ppm_high,
                ppm_low: m.ppm_low,
                raw_area: m.raw_area,
                normalized_h: m.n_h,
            })
            .collect();
        calibrate_integrals(&mut regions, ref_idx, reference_h);
        for (m, r) in self.multiplets.iter_mut().zip(regions) {
            m.n_h = r.normalized_h;
        }
        self.mark_dirty();
        Ok(self.get_multiplets())
    }

    pub fn draft_experimental(&self, style: &str) -> Result<String, String> {
        let exp_style = match style.trim().to_ascii_lowercase().as_str() {
            "acs" => ExperimentalStyle::Acs,
            "nature" => ExperimentalStyle::Nature,
            "rsc" => ExperimentalStyle::Rsc,
            other => {
                return Err(format!(
                    "unsupported experimental style `{other}` (expected \"acs\", \"nature\", or \"rsc\")"
                ));
            }
        };
        let (nucleus, spectrometer_mhz, solvent, multiplets) =
            if let Some(session) = self.bruker.as_ref() {
                let p = &session.processed;
                let multiplets: Vec<Multiplet1D> = if self.multiplets.is_empty() {
                    let is_1h = is_proton_nucleus(&session.exp.acqus.nuc1);
                    let mut cfg = MultipletConfig::for_experiment(
                        &session.exp.acqus.nuc1,
                        &session.exp.acqus.pulprog,
                    );
                    if is_1h {
                        let inferred = infer_scene_proton_count(&self.scene);
                        if inferred > 0 {
                            cfg.expected_total_h = Some(inferred as f64);
                        }
                    }
                    let mut found = analyze_multiplets(
                        &p.real,
                        p.offset_ppm,
                        p.sw_hz,
                        p.sf_mhz,
                        &session.exp.acqus.solvent,
                        &cfg,
                    );
                    if is_1h && found.iter().any(|m| m.normalized_h.is_none()) {
                        let min_pos_area = found
                            .iter()
                            .map(|m| m.raw_area)
                            .filter(|a| a.is_finite() && *a > 1e-30)
                            .fold(f64::INFINITY, f64::min);
                        if min_pos_area.is_finite() && min_pos_area > 1e-30 {
                            let scale = 1.0 / min_pos_area;
                            for m in &mut found {
                                let val = (m.raw_area * scale).max(0.0);
                                m.normalized_h = Some(if val.is_finite() { val } else { 0.0 });
                            }
                        }
                    }
                    found
                } else {
                    records_to_multiplets_1d(&self.multiplets)
                };
                (
                    session.exp.acqus.nuc1.clone(),
                    p.sf_mhz,
                    session.exp.acqus.solvent.clone(),
                    multiplets,
                )
            } else if let Some(spec) = self.persisted_spectrum.as_ref() {
                let source = if self.multiplets.is_empty() {
                    &spec.multiplets
                } else {
                    &self.multiplets
                };
                (
                    spec.meta.nucleus.clone(),
                    spec.meta.spectrometer_mhz,
                    spec.meta.solvent.clone().unwrap_or_default(),
                    records_to_multiplets_1d(source),
                )
            } else {
                return Err("no Bruker 1D spectrum loaded".to_owned());
            };
        let input = ExperimentalFormatInput {
            nucleus,
            spectrometer_mhz,
            solvent,
            multiplets,
            style: exp_style,
        };
        Ok(format_experimental_1d(&input))
    }

    pub fn export_spectrum_figure(
        &self,
        format: &str,
        path: &Path,
        transparent_bg: bool,
        inset_ppm_high: Option<f64>,
        inset_ppm_low: Option<f64>,
    ) -> Result<ActionReceipt, String> {
        let started = Instant::now();
        let session = self
            .bruker
            .as_ref()
            .ok_or_else(|| "no Bruker 1D spectrum loaded".to_owned())?;
        let fmt = format.trim().to_ascii_lowercase();
        if !matches!(fmt.as_str(), "svg" | "pdf") {
            return Err(format!(
                "unsupported spectrum figure format `{format}` (expected \"svg\" or \"pdf\")"
            ));
        }
        let p = &session.processed;
        let n = p.real.len();
        if n < 2 {
            return Err("spectrum is empty".into());
        }
        let ppm_axis: Vec<f64> = (0..n).map(|k| p.ppm_at(k as f64)).collect();
        let a = p.offset_ppm;
        let b = p.offset_ppm - p.sw_ppm;
        let full_min = a.min(b);
        let full_max = a.max(b);

        // Honor persisted WYSIWYG `SpectrumViewState` on the active slot (crop, multi-insets,
        // overlays, and structure stamp).
        let persisted_view = self
            .slots
            .get(self.active_slot)
            .and_then(|s| s.spectrum_views.get(&session.spectrum_id));

        let (ppm_min, ppm_max) = if let Some(view) = persisted_view
            && view.ppm_high.is_finite()
            && view.ppm_low.is_finite()
            && (view.ppm_high - view.ppm_low).abs() > 1e-4
        {
            let lo = view.ppm_low.min(view.ppm_high).max(full_min);
            let hi = view.ppm_low.max(view.ppm_high).min(full_max);
            if (hi - lo).abs() > 1e-4 {
                (lo, hi)
            } else {
                (full_min, full_max)
            }
        } else {
            (full_min, full_max)
        };

        let peaks: Vec<SpectrumPeakMark> = self
            .multiplets
            .iter()
            .filter(|m| m.ppm_center >= ppm_min && m.ppm_center <= ppm_max)
            .map(|m| {
                let lo = m.k_start.min(n - 1);
                let hi = m.k_end.min(n - 1).max(lo);
                let mult_lc = m.multiplicity.to_ascii_lowercase();
                let is_inverted =
                    m.raw_area < 0.0 || mult_lc.contains("inv") || mult_lc.contains("neg");
                let peak_y = if is_inverted {
                    p.real[lo..=hi]
                        .iter()
                        .copied()
                        .fold(f64::INFINITY, f64::min)
                } else {
                    p.real[lo..=hi]
                        .iter()
                        .copied()
                        .fold(f64::NEG_INFINITY, f64::max)
                };
                let intensity = if peak_y.is_finite() { peak_y } else { 0.0 };
                SpectrumPeakMark {
                    ppm: m.ppm_center,
                    intensity,
                    label: Some(format!("{:.2}", m.ppm_center)),
                }
            })
            .collect();

        let integrals: Vec<SpectrumIntegralMark> = self
            .multiplets
            .iter()
            .filter(|m| m.ppm_high >= ppm_min && m.ppm_low <= ppm_max)
            .filter_map(|m| {
                let nh = m.n_h?;
                Some(SpectrumIntegralMark {
                    ppm_high: m.ppm_high,
                    ppm_low: m.ppm_low,
                    n_h: nh,
                    label: Some(format!("{nh:.2}H")),
                })
            })
            .collect();

        let mut all_insets: Vec<SpectrumInsetSpec> = Vec::new();
        if let (Some(h), Some(l)) = (inset_ppm_high, inset_ppm_low)
            && h.is_finite()
            && l.is_finite()
            && (h - l).abs() > 1e-4
        {
            let hi = h.max(l);
            let lo = h.min(l);
            all_insets.push(SpectrumInsetSpec {
                ppm_min: lo,
                ppm_max: hi,
                title: Some(format!("{hi:.2}\u{2013}{lo:.2} ppm")),
                box_norm: None,
            });
        }
        if let Some(view) = persisted_view {
            for w in &view.inset_windows {
                if w.ppm_high.is_finite()
                    && w.ppm_low.is_finite()
                    && (w.ppm_high - w.ppm_low).abs() > 1e-4
                {
                    let hi = w.ppm_high.max(w.ppm_low);
                    let lo = w.ppm_high.min(w.ppm_low);
                    all_insets.push(SpectrumInsetSpec {
                        ppm_min: lo,
                        ppm_max: hi,
                        title: Some(format!("{hi:.2}\u{2013}{lo:.2} ppm")),
                        box_norm: None,
                    });
                }
            }
        }
        let zoom_inset = if !all_insets.is_empty() {
            Some(all_insets.remove(0))
        } else {
            None
        };
        let extra_insets = all_insets;

        let mut overlay_traces: Vec<chem_render::spectrum::SpectrumOverlayExportTrace> = Vec::new();
        if let Some(view) = persisted_view
            && !view.overlay_ids.is_empty()
        {
            const OVERLAY_COLORS_RGBA: &[u32] =
                &[0x2563_EBFF, 0xDC26_26FF, 0x0596_69FF, 0x7C3A_EDFF];
            for (idx, oid) in view.overlay_ids.iter().enumerate() {
                if let Some(extra) = self.extra_spectra.iter().find(|s| s.id == *oid)
                    && let Some(ref live) = extra.live_1d
                {
                    let en = live.processed.real.len();
                    if en >= 2 {
                        let e_ppm: Vec<f64> =
                            (0..en).map(|k| live.processed.ppm_at(k as f64)).collect();
                        overlay_traces.push(chem_render::spectrum::SpectrumOverlayExportTrace {
                            label: extra.name.clone(),
                            color_rgba: OVERLAY_COLORS_RGBA[idx % OVERLAY_COLORS_RGBA.len()],
                            ppm_axis: e_ppm,
                            intensities: live.processed.real.to_vec(),
                            ppm_offset: 0.0,
                            y_scale: view.vertical_scale.clamp(0.1, 10.0),
                        });
                    }
                }
            }
        }
        let stack_mode = if overlay_traces.is_empty() {
            chem_render::spectrum::SpectrumStackExportMode::Single
        } else {
            chem_render::spectrum::SpectrumStackExportMode::Overlay
        };

        let spec = SpectrumExportSpec {
            title: format!("{} \u{2014} {}", self.properties.label, session.name),
            nucleus: session.exp.acqus.nuc1.clone(),
            spectrometer_mhz: p.sf_mhz,
            solvent: (!session.exp.acqus.solvent.trim().is_empty())
                .then(|| session.exp.acqus.solvent.clone()),
            ppm_axis,
            intensity: p.real.to_vec(),
            ppm_min,
            ppm_max,
            peaks,
            integrals,
            zoom_inset,
            extra_insets,
            overlay_traces,
            stack_mode,
            width_pt: 520.0,
            height_pt: 240.0,
            transparent_bg,
            ..SpectrumExportSpec::default()
        };

        let show_structure_stamp = persisted_view.is_some_and(|v| v.show_structure_overlay)
            && !self.scene.atoms.is_empty();

        let (bytes, label) = match fmt.as_str() {
            "svg" => {
                let mut svg = render_spectrum_svg(&spec)
                    .map_err(|e| format!("render_spectrum_svg failed: {e}"))?;
                if show_structure_stamp {
                    let style = self.active_style();
                    let mut fonts = FontRegistry::new();
                    if let Ok(struct_svg) = render_preview_svg(&self.scene, &style, &mut fonts) {
                        let inner = struct_svg
                            .find('>')
                            .and_then(|start| {
                                struct_svg
                                    .rfind("</svg>")
                                    .filter(|&end| end > start + 1)
                                    .map(|end| &struct_svg[start + 1..end])
                            })
                            .unwrap_or("");
                        if !inner.is_empty() {
                            let stamp_group = format!(
                                r#"<g id="bondsmith-structure-stamp" transform="translate(360,24) scale(0.32)">{inner}</g>"#
                            );
                            if let Some(pos) = svg.rfind("</svg>") {
                                svg.insert_str(pos, &stamp_group);
                            }
                        }
                    }
                }
                (svg.into_bytes(), "Spectrum SVG")
            }
            "pdf" => (
                render_spectrum_pdf(&spec)
                    .map_err(|e| format!("render_spectrum_pdf failed: {e}"))?,
                "Spectrum PDF 1.4",
            ),
            _ => unreachable!(),
        };
        atomic_write_file(path, &bytes)?;
        Ok(ActionReceipt {
            ok: true,
            message: format!(
                "Exported {label} ({:.1} KB) to {}",
                bytes.len() as f64 / 1024.0,
                path.display()
            ),
            elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
        })
    }

    /// Detects Fulmer (2010) laboratory trace solvent/reagent impurities on the active 1D NMR spectrum.
    pub fn detect_active_fulmer_impurities(
        &self,
        tolerance_ppm: Option<f64>,
    ) -> Result<Vec<ImpurityMatch>, String> {
        let session = self
            .bruker
            .as_ref()
            .ok_or_else(|| "no Bruker 1D spectrum loaded".to_owned())?;
        let p = &session.processed;
        if p.real.len() < 2 {
            return Err("spectrum is empty".into());
        }
        let nuc = session.exp.acqus.nuc1.trim().trim_matches(['<', '>']);
        let is_c13 = is_carbon_nucleus(nuc);
        let tol = tolerance_ppm
            .filter(|t| t.is_finite() && *t > 0.0)
            .unwrap_or(if is_c13 { 0.50 } else { 0.05 });
        let mut cfg =
            MultipletConfig::for_experiment(&session.exp.acqus.nuc1, &session.exp.acqus.pulprog);
        cfg.exclude_solvent_and_ref = false;
        let peaks = pick_peaks_1d(
            &p.real,
            p.offset_ppm,
            p.sw_hz,
            p.sf_mhz,
            &session.exp.acqus.solvent,
            &cfg,
        );
        Ok(detect_trace_impurities(
            &peaks,
            &session.exp.acqus.solvent,
            nuc,
            tol,
        ))
    }

    /// Builds a publication-ready [`SpectrumExportSpec`] supporting stacked / overlay / single
    /// multi-trace plots, multiple zoom insets, and optional Fulmer (2010) trace impurity ghost ticks.
    pub fn build_advanced_spectrum_export_spec(
        &self,
        opts: &SpectrumExportAdvancedOptions,
    ) -> Result<SpectrumExportSpec, String> {
        let session = self
            .bruker
            .as_ref()
            .ok_or_else(|| "no Bruker 1D spectrum loaded".to_owned())?;
        let p = &session.processed;
        let n = p.real.len();
        if n < 2 {
            return Err("spectrum is empty".into());
        }

        let ppm_axis: Vec<f64> = (0..n).map(|k| p.ppm_at(k as f64)).collect();
        let a = p.offset_ppm;
        let b = p.offset_ppm - p.sw_ppm;
        let default_min = a.min(b);
        let default_max = a.max(b);
        let (ppm_min, ppm_max) = match (opts.ppm_min, opts.ppm_max) {
            (Some(lo), Some(hi)) if lo.is_finite() && hi.is_finite() && (hi - lo).abs() > 1e-4 => {
                (lo.min(hi), lo.max(hi))
            }
            _ => (default_min, default_max),
        };

        let mut peaks: Vec<SpectrumPeakMark> = self
            .multiplets
            .iter()
            .map(|m| {
                let lo = m.k_start.min(n - 1);
                let hi = m.k_end.min(n - 1).max(lo);
                let mult_lc = m.multiplicity.to_ascii_lowercase();
                let is_inverted =
                    m.raw_area < 0.0 || mult_lc.contains("inv") || mult_lc.contains("neg");
                let peak_y = if is_inverted {
                    p.real[lo..=hi]
                        .iter()
                        .copied()
                        .fold(f64::INFINITY, f64::min)
                } else {
                    p.real[lo..=hi]
                        .iter()
                        .copied()
                        .fold(f64::NEG_INFINITY, f64::max)
                };
                let intensity = if peak_y.is_finite() { peak_y } else { 0.0 };
                SpectrumPeakMark {
                    ppm: m.ppm_center,
                    intensity,
                    label: Some(format!("{:.2}", m.ppm_center)),
                }
            })
            .collect();
        for mp in &self.manual_peaks {
            peaks.push(SpectrumPeakMark {
                ppm: mp.ppm,
                intensity: mp.intensity,
                label: mp.label.clone().or_else(|| Some(format!("{:.2}", mp.ppm))),
            });
        }

        let integrals: Vec<SpectrumIntegralMark> = self
            .multiplets
            .iter()
            .filter_map(|m| {
                let nh = m.n_h?;
                Some(SpectrumIntegralMark {
                    ppm_high: m.ppm_high,
                    ppm_low: m.ppm_low,
                    n_h: nh,
                    label: Some(format!("{nh:.2}H")),
                })
            })
            .collect();

        let stack_mode = match opts.stack_mode.trim().to_ascii_lowercase().as_str() {
            "" | "single" => SpectrumStackExportMode::Single,
            "overlay" | "superimposed" => SpectrumStackExportMode::Overlay,
            "stacked" | "stack" => SpectrumStackExportMode::Stacked,
            other => {
                return Err(format!(
                    "unsupported spectrum stack_mode `{other}` (expected \"single\", \"overlay\", or \"stacked\")"
                ));
            }
        };

        const OKABE_ITO_RGBA: [u32; 6] = [
            0x0072_B2FF,
            0xD55E_00FF,
            0x009E_73FF,
            0xCC79_A7FF,
            0xE69F_00FF,
            0x56B4_E9FF,
        ];
        let mut overlay_traces = Vec::with_capacity(opts.overlay_traces.len());
        for (idx, tr) in opts.overlay_traces.iter().enumerate() {
            if tr.ppm_axis.len() < 2 || tr.ppm_axis.len() != tr.intensities.len() {
                return Err(format!(
                    "overlay trace #{idx} must have equal ppm_axis/intensities lengths >= 2"
                ));
            }
            if !tr.ppm_offset.is_finite() || !tr.y_scale.is_finite() {
                return Err(format!(
                    "overlay trace #{idx} ppm_offset and y_scale must be finite"
                ));
            }
            let color_rgba = tr
                .color_hex
                .as_deref()
                .and_then(parse_hex_rgba)
                .unwrap_or(OKABE_ITO_RGBA[idx % OKABE_ITO_RGBA.len()]);
            overlay_traces.push(SpectrumOverlayExportTrace {
                label: tr.label.clone(),
                color_rgba,
                ppm_axis: tr.ppm_axis.clone(),
                intensities: tr.intensities.clone(),
                ppm_offset: tr.ppm_offset,
                y_scale: if tr.y_scale.abs() < 1e-9 {
                    1.0
                } else {
                    tr.y_scale
                },
            });
        }

        let mut valid_insets: Vec<SpectrumInsetSpec> = Vec::new();
        for ins in &opts.insets {
            if ins.ppm_high.is_finite()
                && ins.ppm_low.is_finite()
                && (ins.ppm_high - ins.ppm_low).abs() > 1e-4
            {
                let hi = ins.ppm_high.max(ins.ppm_low);
                let lo = ins.ppm_high.min(ins.ppm_low);
                let box_norm = ins.box_norm.filter(|b| b.iter().all(|v| v.is_finite()));
                valid_insets.push(SpectrumInsetSpec {
                    ppm_min: lo,
                    ppm_max: hi,
                    title: ins
                        .title
                        .clone()
                        .or_else(|| Some(format!("{hi:.2}\u{2013}{lo:.2} ppm"))),
                    box_norm,
                });
            }
        }
        let zoom_inset = (!valid_insets.is_empty()).then(|| valid_insets.remove(0));
        let extra_insets = valid_insets;

        let mut impurity_marks: Vec<SpectrumImpurityMark> = Vec::new();
        if opts.include_fulmer_impurities
            && let Ok(matches) = self.detect_active_fulmer_impurities(opts.impurity_tolerance_ppm)
        {
            for m in matches {
                if !m.confidence.is_finite() || m.confidence < DEFAULT_EXCLUSION_MIN_CONFIDENCE {
                    continue;
                }
                for mp in m.matched_peaks {
                    if mp.observed_ppm.is_finite() {
                        impurity_marks.push(SpectrumImpurityMark {
                            ppm: mp.observed_ppm,
                            label: format!("{} {}", m.short_name, mp.reference.signal_label),
                        });
                    }
                }
            }
        }
        for mark in &opts.extra_impurity_marks {
            if mark.ppm.is_finite() {
                impurity_marks.push(SpectrumImpurityMark {
                    ppm: mark.ppm,
                    label: mark.label.clone(),
                });
            }
        }

        let width_pt = opts
            .width_pt
            .filter(|v| v.is_finite() && *v >= 120.0)
            .unwrap_or(520.0);
        let default_height = if stack_mode == SpectrumStackExportMode::Stacked
            && !overlay_traces.is_empty()
        {
            (240.0 + (overlay_traces.len() as f64) * 72.0).min(1400.0)
        } else {
            240.0
        };
        let height_pt = opts
            .height_pt
            .filter(|v| v.is_finite() && *v >= 80.0)
            .unwrap_or(default_height);
        let title = opts
            .title
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_owned)
            .unwrap_or_else(|| format!("{} \u{2014} {}", self.properties.label, session.name));

        Ok(SpectrumExportSpec {
            title,
            nucleus: session.exp.acqus.nuc1.clone(),
            spectrometer_mhz: p.sf_mhz,
            solvent: (!session.exp.acqus.solvent.trim().is_empty())
                .then(|| session.exp.acqus.solvent.clone()),
            ppm_axis,
            intensity: p.real.to_vec(),
            ppm_min,
            ppm_max,
            peaks,
            integrals,
            zoom_inset,
            width_pt,
            height_pt,
            transparent_bg: opts.transparent_bg,
            stack_mode,
            overlay_traces,
            extra_insets,
            impurity_marks,
        })
    }

    /// Exports a stacked, overlay, or multi-inset 1D spectrum figure (`svg` or strict `pdf` 1.4)
    /// with optional Fulmer (2010) trace impurity ghost ticks.
    pub fn export_spectrum_figure_advanced(
        &self,
        format: &str,
        path: &Path,
        opts: &SpectrumExportAdvancedOptions,
    ) -> Result<ActionReceipt, String> {
        let started = Instant::now();
        let fmt = format.trim().to_ascii_lowercase();
        if !matches!(fmt.as_str(), "svg" | "pdf") {
            return Err(format!(
                "unsupported spectrum figure format `{format}` (expected \"svg\" or \"pdf\")"
            ));
        }
        let spec = self.build_advanced_spectrum_export_spec(opts)?;
        let (bytes, label) = match fmt.as_str() {
            "svg" => (
                render_spectrum_svg(&spec)
                    .map_err(|e| format!("render_spectrum_svg failed: {e}"))?
                    .into_bytes(),
                "Spectrum SVG",
            ),
            "pdf" => (
                render_spectrum_pdf(&spec)
                    .map_err(|e| format!("render_spectrum_pdf failed: {e}"))?,
                "Spectrum PDF 1.4",
            ),
            _ => unreachable!(),
        };
        atomic_write_file(path, &bytes)?;
        Ok(ActionReceipt {
            ok: true,
            message: format!(
                "Exported {label} ({:.1} KB) to {}",
                bytes.len() as f64 / 1024.0,
                path.display()
            ),
            elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
        })
    }

    // =========================================================================
    // `⌘3 Assign` Bidirectional Structure <-> NMR Multiplet Links
    // =========================================================================

    fn active_1d_spectrum_id(&self) -> Option<&str> {
        self.bruker
            .as_ref()
            .map(|b| b.spectrum_id.as_str())
            .or_else(|| self.persisted_spectrum.as_ref().map(|s| s.meta.id.as_str()))
    }

    fn prune_stale_assignments(&mut self) {
        let mut all_multiplets = self.multiplets.clone();
        for extra in &self.extra_spectra {
            all_multiplets.extend(extra.multiplets.iter().cloned());
            if let Some(ref pers) = extra.persisted {
                all_multiplets.extend(pers.multiplets.iter().cloned());
            }
        }
        prune_assignments_against(&self.scene, &all_multiplets, &mut self.assignments);
    }

    #[must_use]
    pub fn list_assignment_links(&self) -> Vec<AssignmentLinkDto> {
        self.assignments
            .iter()
            .filter(|link| assignment_link_is_valid(&self.scene, &self.multiplets, link))
            .map(assignment_to_dto)
            .collect()
    }

    pub fn create_assignment_link(
        &mut self,
        atom_id: &str,
        multiplet_id: &str,
        h_slot: Option<&str>,
    ) -> Result<Vec<AssignmentLinkDto>, String> {
        let aid = draw_ops::resolve_atom(&self.scene, atom_id)?;
        let raw_mid = multiplet_id.trim();
        if raw_mid.is_empty() {
            return Err("multiplet_id cannot be empty".into());
        }
        let canonical_mid = self
            .multiplets
            .iter()
            .find(|m| m.id.to_string() == raw_mid || m.label.as_deref() == Some(raw_mid))
            .map(|m| m.id.to_string())
            .ok_or_else(|| format!("multiplet `{raw_mid}` not found"))?;
        let target = match h_slot.map(str::trim).filter(|s| !s.is_empty()) {
            None | Some("heavy") => ChemTargetId::HeavyAtom { atom_id: aid },
            Some(slot_str) => {
                let slot = parse_h_slot(slot_str)?;
                ChemTargetId::AttachedHydrogens { parent: aid, slot }
            }
        };
        let spectrum_id = self
            .bruker
            .as_ref()
            .map(|b| b.spectrum_id.clone())
            .or_else(|| self.persisted_spectrum.as_ref().map(|s| s.meta.id.clone()))
            .unwrap_or_else(|| "spec_01_1H".to_owned());

        let spectral_target = SpectralTargetId::Multiplet {
            multiplet_id: canonical_mid,
        };
        let duplicate = self
            .assignments
            .iter()
            .any(|l| l.targets.first() == Some(&target) && l.spectral_target == spectral_target);
        if !duplicate {
            self.push_nmr_undo(format!("Assign {aid}"));
            self.assignments.push(AssignmentLink {
                id: Uuid::now_v7(),
                compound_id: self.active_compound_id().to_owned(),
                targets: vec![target],
                spectrum_id,
                spectral_target,
                provenance: AssignmentProvenance::Manual,
                confidence: 1.0,
                interchangeable_group: None,
            });
            self.mark_dirty();
        }
        Ok(self.list_assignment_links())
    }

    pub fn delete_assignment_link(&mut self, id: &str) -> Result<Vec<AssignmentLinkDto>, String> {
        let target = id.trim();
        if !self.assignments.iter().any(|l| l.id.to_string() == target) {
            return Err(format!("assignment link `{id}` not found"));
        }
        self.push_nmr_undo(format!("Remove assignment {target}"));
        self.assignments.retain(|l| l.id.to_string() != target);
        self.mark_dirty();
        Ok(self.list_assignment_links())
    }

    /// Live processed 1D NMR snapshot for `ToolContext` and `GET /api/nmr` Live Bridge grounding.
    /// Leaves `ppm_axis` empty and supplies `(offset_ppm, sw_ppm)` to halve payload size.
    #[cfg(feature = "ai")]
    #[must_use]
    pub fn live_nmr_snapshot(&self) -> Option<bondsmith_ai::LiveNmrSnapshot> {
        let session = self.bruker.as_ref()?;
        let p = &session.processed;
        if p.real.is_empty() {
            return None;
        }
        let acq = &session.exp.acqus;
        Some(bondsmith_ai::LiveNmrSnapshot {
            ppm_axis: Vec::new(),
            intensity: p.real.to_vec(),
            offset_ppm: Some(p.offset_ppm),
            sw_ppm: Some(p.sw_ppm),
            nucleus: acq.nuc1.clone(),
            spectrometer_mhz: p.sf_mhz,
            solvent: acq.solvent.clone(),
            ph0_deg: p.phase.ph0_deg,
            ph1_deg: p.phase.ph1_deg,
            manual_shift_delta_ppm: session.recipe.manual_shift_delta_ppm,
            baseline_applied: !matches!(session.recipe.baseline, BaselineMethod::None),
            experiment_title: Some(session.name.clone()),
            is_dept_or_phase_edited: is_phase_edited_pulprog(&acq.pulprog),
            temperature_k: acq.te_kelvin.filter(|t| t.is_finite() && *t > 0.0),
        })
    }

    // =========================================================================
    // BondSmith v0.4.0 Backend Methods (Naming, Templates, Med-Chem, Isotope,
    // Stoichiometry, 3D Conformers, Chemical Interchange, NMR Predict/Assign,
    // Multi-Vendor Spectra & 1-Click Curated Lab Examples)
    // =========================================================================

    #[must_use]
    pub fn search_names(
        &self,
        query: &str,
        limit: Option<usize>,
    ) -> Vec<crate::v04_dto::QuickInsertHitDto> {
        let lim = limit.unwrap_or(20).clamp(1, 100);
        let trimmed = query.trim();
        if trimmed.is_empty() {
            let mut out =
                Vec::with_capacity(lim.min(crate::v04_dto::DEFAULT_QUICK_SEARCH_QUERIES.len()));
            for &starter in &crate::v04_dto::DEFAULT_QUICK_SEARCH_QUERIES {
                if out.len() >= lim {
                    break;
                }
                if let Some(hit) = chem_model::naming::search_chemicals(starter, 1)
                    .into_iter()
                    .next()
                {
                    out.push(crate::v04_dto::adapt_name_hit(hit));
                }
            }
            return out;
        }
        let mut hits: Vec<crate::v04_dto::QuickInsertHitDto> =
            chem_model::naming::search_chemicals(trimmed, lim)
                .into_iter()
                .map(crate::v04_dto::adapt_name_hit)
                .collect();
        if hits.is_empty()
            && let Some(smiles) = chem_model::naming::parse_iupac_to_smiles(trimmed)
        {
            hits.push(crate::v04_dto::QuickInsertHitDto {
                id: format!("iupac-{}", crate::v04_dto::slugify(trimmed)),
                name: trimmed.to_owned(),
                smiles,
                cas: None,
                category: "IUPAC".to_owned(),
                formula: None,
                mw: None,
                aliases: Vec::new(),
            });
        }
        hits
    }

    #[must_use]
    pub fn resolve_name(&self, query: &str) -> Option<crate::v04_dto::NameResolutionDto> {
        chem_model::naming::resolve_name_or_cas(query).map(crate::v04_dto::adapt_name_resolution)
    }

    #[must_use]
    pub fn structure_to_name(&self) -> Option<String> {
        if self.scene.atoms.is_empty() {
            return None;
        }
        let smiles_opt = crate::v04_dto::clean_live_smiles(&self.properties.smiles);
        let ik_opt = {
            let ik = self.properties.inchi_key.trim();
            is_valid_inchikey(ik).then_some(ik)
        };
        chem_model::naming::structure_to_name(&self.scene, smiles_opt, ik_opt)
    }

    #[must_use]
    pub fn list_templates(&self, category: Option<&str>) -> Vec<crate::v04_dto::ChemTemplateDto> {
        let filter = category
            .map(str::trim)
            .filter(|s| !s.is_empty() && !s.eq_ignore_ascii_case("all"));
        let mapped_filter = filter.map(crate::v04_dto::map_template_category);
        chem_model::templates::all_templates()
            .iter()
            .map(crate::v04_dto::adapt_template)
            .filter(|t| match (filter, mapped_filter) {
                (Some(raw), Some(mapped)) => {
                    t.category.eq_ignore_ascii_case(raw) || t.category.eq_ignore_ascii_case(mapped)
                }
                _ => true,
            })
            .collect()
    }

    /// Resolves `template_id` / `smiles` / `name`, lays out 2D coordinates (RDKit CoordGen when
    /// loaded, deterministic pure-Rust layout fallback offline), inserts or replaces the active
    /// scene as a single undo step, and marks the study dirty.
    pub fn insert_quick(
        &mut self,
        payload: &crate::v04_dto::QuickInsertPayloadDto,
    ) -> Result<crate::v04_dto::SceneRefreshDto, String> {
        let started = Instant::now();
        let replace = payload.mode.trim().eq_ignore_ascii_case("replace");

        let mut resolved_smiles: Option<String> = payload
            .smiles
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_owned);
        let mut resolved_label: Option<String> = payload
            .name
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_owned);

        let mut prebuilt_template_scene: Option<SceneGraph> = None;
        if let Some(tid) = payload
            .template_id
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
        {
            let alt = tid.replace('-', "_");
            prebuilt_template_scene = chem_model::templates::build_template_scene(tid)
                .or_else(|| chem_model::templates::build_template_scene(&alt));
            if let Some(tpl) = chem_model::templates::get_template(tid)
                .or_else(|| chem_model::templates::get_template(&alt))
            {
                if resolved_smiles.is_none() {
                    resolved_smiles = Some(tpl.smiles.to_owned());
                }
                if resolved_label.is_none() {
                    resolved_label = Some(tpl.name.to_owned());
                }
            }
        }

        if resolved_smiles.is_none()
            && let Some(ref name_q) = resolved_label
        {
            if let Some(res) = chem_model::naming::resolve_name_or_cas(name_q) {
                resolved_smiles = Some(res.smiles);
                resolved_label = Some(res.canonical_name);
            } else {
                // Allow direct SMILES passed in the `name` field.
                resolved_smiles = Some(name_q.clone());
            }
        }

        let smiles = resolved_smiles
            .filter(|s| !s.trim().is_empty())
            .ok_or_else(|| {
                "Quick Insert requires a valid template, chemical name, CAS, or SMILES".to_owned()
            })?;
        let display_label = resolved_label.clone().unwrap_or_else(|| smiles.clone());

        let style = self.active_style();
        let (mut frag, note) = if let Some(mut tpl_scene) = prebuilt_template_scene {
            let scale = self.bond_len() / 14.4;
            if (scale - 1.0).abs() > 1e-4 {
                scheme_ops::scale_scene(&mut tpl_scene, scale);
            }
            (tpl_scene, String::new())
        } else if let Ok(bridge) = chem_rdkit_bridge::bridge()
            && let Ok(mol) = bridge.from_smiles(&smiles)
        {
            (scene_from_molecule_2d(&mol, &style), String::new())
        } else {
            crate::v04_dto::scene_without_rdkit(&smiles, &self.active_style_id, self.bond_len())?
        };
        if scheme_ops::fragment_is_empty(&frag) {
            return Err(format!("Could not lay out structure for `{display_label}`"));
        }
        self.normalize_fragment_to_active_style(&mut frag);

        let receipt = if replace {
            let msg = format!("Replaced with {display_label}{note}");
            let r = self.commit_scene(frag, msg, started)?;
            if !display_label.is_empty() {
                self.slots[self.active_slot].label = display_label.clone();
                self.properties.label = display_label.clone();
            }
            r
        } else {
            let (dx, dy) = self.compute_insert_offset(&frag, None, None);
            let mut next = self.scene.clone();
            let created = scheme_ops::merge_fragment(&mut next, &frag, dx, dy);
            let mut r = self.commit_scene(
                next,
                format!(
                    "Inserted {display_label} ({} atoms){note}",
                    created.atom_ids.len()
                ),
                started,
            )?;
            r.created = created;
            r
        };

        let out_smiles = crate::v04_dto::clean_live_smiles(&self.properties.smiles)
            .map(str::to_owned)
            .unwrap_or(smiles);

        Ok(crate::v04_dto::SceneRefreshDto {
            ok: receipt.ok,
            message: receipt.message,
            atoms: receipt.atoms,
            bonds: receipt.bonds,
            properties: self.properties.clone(),
            label: Some(display_label),
            smiles: Some(out_smiles),
            elapsed_ms: Some(receipt.elapsed_ms),
        })
    }

    #[must_use]
    pub fn compute_descriptors(&self) -> Option<crate::v04_dto::PhyschemDescriptorsDto> {
        if self.scene.atoms.is_empty() {
            return None;
        }
        let (graph, idx_to_id) = crate::v04_dto::scene_to_descriptor_graph(&self.scene);
        let desc = chem_rdkit_bridge::descriptors::compute_descriptors_from_graph(&graph);
        let iupac_name = self.structure_to_name();
        Some(crate::v04_dto::adapt_descriptors(
            desc, &idx_to_id, iupac_name,
        ))
    }

    #[must_use]
    pub fn simulate_isotope(
        &self,
        adduct: &str,
        resolution: Option<f64>,
    ) -> Option<crate::v04_dto::IsotopePatternDto> {
        if self.scene.atoms.is_empty() {
            return None;
        }
        let (comp, _) = draw_ops::composition_of(&self.scene);
        let (iso_adduct, ui_adduct) = crate::v04_dto::parse_esi_adduct(adduct);
        let eff_res = resolution
            .filter(|r| r.is_finite() && *r > 0.0)
            .unwrap_or(10_000.0);
        let pat = chem_rdkit_bridge::isotope::simulate_isotope_pattern(&comp, iso_adduct, eff_res);
        Some(crate::v04_dto::adapt_isotope_pattern(
            pat, ui_adduct, eff_res,
        ))
    }

    #[must_use]
    pub fn compute_stoichiometry(
        &self,
        overrides: Option<&[crate::v04_dto::StoichRowInputDto]>,
        scale_mmol: Option<f64>,
        isolated_mg: Option<f64>,
    ) -> Option<crate::v04_dto::StoichTableDto> {
        let scale = scale_mmol
            .filter(|v| v.is_finite() && *v >= 0.0)
            .unwrap_or(1.0);
        let iso = isolated_mg.filter(|v| v.is_finite() && *v >= 0.0);
        let has_arrow = !self.scene.arrows.is_empty();

        if let Some(ov) = overrides.filter(|slice| !slice.is_empty()) {
            let core_rows = crate::v04_dto::prepare_stoich_inputs_from_overrides(ov);
            let table = chem_model::stoich::compute_stoichiometry(&core_rows, scale, iso);
            return Some(crate::v04_dto::adapt_stoich_table(
                table,
                Some(ov),
                iso,
                has_arrow,
            ));
        }

        let extracted = chem_model::stoich::extract_reaction_components(&self.scene);
        if extracted.is_empty() {
            return None;
        }
        let table = chem_model::stoich::compute_stoichiometry(&extracted, scale, iso);
        Some(crate::v04_dto::adapt_stoich_table(
            table, None, iso, has_arrow,
        ))
    }

    #[must_use]
    pub fn generate_conformer_3d(
        &self,
        include_hydrogens: bool,
    ) -> Option<crate::v04_dto::Conformer3DDto> {
        if self.scene.atoms.is_empty() {
            return None;
        }
        let conf = chem_model::conformer::generate_conformer_3d(&self.scene, include_hydrogens);
        Some(crate::v04_dto::adapt_conformer_3d(
            &conf,
            &self.scene,
            &self.properties.label,
        ))
    }

    /// Serializes the active structure (or entire study for `"sdf"`) into bytes for chemical
    /// interchange formats: `"cdx"`, `"cdxml"`, `"mol_v2000"`, `"mol_v3000"`, `"sdf"`, `"xyz"`.
    pub fn export_chemical_format_bytes(
        &self,
        format: &str,
    ) -> Result<(Vec<u8>, &'static str, &'static str), String> {
        if self.scene.atoms.is_empty() {
            return Err("Canvas is empty: nothing to export".into());
        }
        match format.trim().to_ascii_lowercase().as_str() {
            "cdx" => {
                let bytes = chem_model::cdx::export_cdx(&self.scene)
                    .map_err(|e| format!("CDX export failed: {e}"))?;
                Ok((bytes, "cdx", "Binary CDX (.cdx)"))
            }
            "cdxml" => {
                let xml = chem_model::export::export_cdxml(&self.scene)
                    .map_err(|e| format!("CDXML export failed: {e}"))?;
                Ok((xml.into_bytes(), "cdxml", "CDXML (.cdxml)"))
            }
            "mol_v2000" | "mol" => {
                let mol = chem_model::export::export_mol_v2000(&self.scene)
                    .map_err(|e| format!("MOL V2000 export failed: {e}"))?;
                Ok((mol.into_bytes(), "mol", "CTfile MOL V2000 (.mol)"))
            }
            "mol_v3000" => {
                let mol = chem_model::export::export_mol_v3000(&self.scene)
                    .map_err(|e| format!("MOL V3000 export failed: {e}"))?;
                Ok((mol.into_bytes(), "mol", "CTfile MOL V3000 (.mol)"))
            }
            "sdf" => {
                type OwnedSdfRecord = (SceneGraph, String, Vec<(String, String)>);
                let mut owned: Vec<OwnedSdfRecord> = Vec::new();
                for (idx, slot) in self.slots.iter().enumerate() {
                    let (sc, label, smiles, ik) = if idx == self.active_slot {
                        (
                            &self.scene,
                            self.properties.label.as_str(),
                            Some(self.properties.smiles.as_str()),
                            Some(self.properties.inchi_key.as_str()),
                        )
                    } else {
                        (
                            &slot.scene,
                            slot.label.as_str(),
                            slot.cached_rdkit_props.as_ref().map(|p| p.smiles.as_str()),
                            slot.cached_rdkit_props
                                .as_ref()
                                .map(|p| p.inchi_key.as_str()),
                        )
                    };
                    if sc.atoms.is_empty() {
                        continue;
                    }
                    let props = crate::v04_dto::scene_sdf_properties(sc, smiles, ik);
                    owned.push((sc.clone(), label.to_owned(), props));
                }
                let records: Vec<chem_model::export::SdfRecord<'_>> = owned
                    .iter()
                    .map(|(sc, name, props)| (sc, name.as_str(), props.as_slice()))
                    .collect();
                let sdf = chem_model::export::export_sdf(&records)
                    .map_err(|e| format!("SDF export failed: {e}"))?;
                Ok((sdf.into_bytes(), "sdf", "Multi-record SDF (.sdf)"))
            }
            "xyz" => {
                let conf = chem_model::conformer::generate_conformer_3d(&self.scene, true);
                let xyz = chem_model::conformer::export_xyz(&conf, &self.properties.label);
                Ok((xyz.into_bytes(), "xyz", "3D XYZ Coordinates (.xyz)"))
            }
            other => Err(format!(
                "unsupported chemical export format `{other}` (expected cdx, cdxml, mol_v2000, mol_v3000, sdf, xyz)"
            )),
        }
    }

    pub fn export_chemical_format_to_path(
        &self,
        format: &str,
        path: &Path,
    ) -> Result<String, String> {
        let (bytes, _, _) = self.export_chemical_format_bytes(format)?;
        crate::v04_dto::symlink_safe_atomic_write(path, &bytes)?;
        Ok(path.to_string_lossy().into_owned())
    }

    pub fn export_conformer_xyz_to_path(
        &self,
        include_hydrogens: bool,
        path: &Path,
    ) -> Result<String, String> {
        if self.scene.atoms.is_empty() {
            return Err("Canvas is empty: nothing to export".into());
        }
        let conf = chem_model::conformer::generate_conformer_3d(&self.scene, include_hydrogens);
        let xyz = chem_model::conformer::export_xyz(&conf, &self.properties.label);
        crate::v04_dto::symlink_safe_atomic_write(path, xyz.as_bytes())?;
        Ok(path.to_string_lossy().into_owned())
    }

    pub fn generate_chemical_copy_text(&mut self, format: &str) -> Result<String, String> {
        if self.scene.atoms.is_empty() {
            return Err("Canvas is empty: nothing to copy".into());
        }
        match format.trim().to_ascii_lowercase().as_str() {
            "smiles" => {
                self.refresh_properties(true);
                crate::v04_dto::clean_live_smiles(&self.properties.smiles)
                    .map(str::to_owned)
                    .ok_or_else(|| {
                        format!(
                            "Could not derive canonical SMILES: {}",
                            self.properties.smiles
                        )
                    })
            }
            "mol_v2000" | "mol" => chem_model::export::export_mol_v2000(&self.scene)
                .map_err(|e| format!("MOL V2000 export failed: {e}")),
            "cdxml" => chem_model::export::export_cdxml(&self.scene)
                .map_err(|e| format!("CDXML export failed: {e}")),
            other => Err(format!(
                "unsupported chemical clipboard format `{other}` (expected smiles, mol_v2000, cdxml)"
            )),
        }
    }

    #[must_use]
    pub fn predict_nmr_shifts(&self) -> Option<crate::v04_dto::NmrPredictionReportDto> {
        if self.scene.atoms.is_empty() {
            return None;
        }
        let started = Instant::now();
        let mol = crate::v04_dto::scene_to_predict_molecule(&self.scene);
        let report = nmr_dsp::predict::predict_nmr_1d(&mol);
        Some(crate::v04_dto::adapt_nmr_prediction(
            &report,
            started.elapsed().as_secs_f64() * 1000.0,
        ))
    }

    pub fn auto_assign_nmr(&mut self) -> Vec<crate::v04_dto::AutoAssignSuggestionDto> {
        if self.scene.atoms.is_empty() || self.bruker.is_none() {
            return Vec::new();
        }
        if self.multiplets.is_empty() {
            let _ = self.analyze_multiplets_internal(None, false);
        }
        if self.multiplets.is_empty() {
            return Vec::new();
        }
        let Some(session) = self.bruker.as_ref() else {
            return Vec::new();
        };
        let nucleus = session.exp.acqus.nuc1.clone();
        let is_dept135 = is_phase_edited_pulprog(&session.exp.acqus.pulprog);

        let mol = crate::v04_dto::scene_to_predict_molecule(&self.scene);
        let report = nmr_dsp::predict::predict_nmr_1d(&mol);
        let mults_1d = records_to_multiplets_1d(&self.multiplets);
        let matches =
            nmr_dsp::predict::auto_assign_multiplets(&report, &mults_1d, &nucleus, is_dept135);

        let dto_pred = crate::v04_dto::adapt_nmr_prediction(&report, 0.0);
        let mut labels_by_atom: BTreeMap<String, String> = BTreeMap::new();
        for s in dto_pred
            .proton_shifts
            .iter()
            .chain(dto_pred.carbon_shifts.iter())
        {
            labels_by_atom
                .entry(s.atom_id.clone())
                .or_insert_with(|| s.atom_label.clone());
        }

        let mut out = Vec::with_capacity(matches.len());
        for sug in matches {
            let Some(m_rec) = self.multiplets.get(sug.multiplet_index) else {
                continue;
            };
            let Some(&first_atom) = sug.atom_ids.first() else {
                continue;
            };
            let atom_id = format!("a_{first_atom}");
            let atom_ids: Vec<String> = sug.atom_ids.iter().map(|id| format!("a_{id}")).collect();
            let atom_label = labels_by_atom
                .get(&atom_id)
                .cloned()
                .unwrap_or_else(|| atom_id.clone());
            out.push(crate::v04_dto::AutoAssignSuggestionDto {
                atom_id,
                atom_ids,
                atom_label,
                multiplet_id: m_rec.id.to_string(),
                predicted_ppm: (sug.predicted_ppm * 100.0).round() / 100.0,
                experimental_ppm: (sug.multiplet_center_ppm * 100.0).round() / 100.0,
                delta_ppm: (sug.delta_ppm * 1000.0).round() / 1000.0,
                score: (sug.confidence * 100.0).round() / 100.0,
            });
        }
        out
    }

    /// Installs any normalized multi-vendor [`ImportedSpectrum1D`] (Bruker, JCAMP-DX,
    /// Varian/Agilent, CSV/TSV, or offline synthetic reference) into the active spectrum session,
    /// supporting processed-only spectra cleanly.
    pub fn install_imported_spectrum_1d(
        &mut self,
        spec: &crate::multi_spectra_import::ImportedSpectrum1D,
        source_path: &Path,
        experiments: Option<Vec<crate::bruker_import::BrukerExperimentDto>>,
        mark_dirty: bool,
    ) -> Result<crate::v04_dto::SpectraLoadResultDto, String> {
        let started = Instant::now();
        let (exp, is_processed_only) =
            crate::v04_dto::imported_spectrum_to_bruker_compat(spec, source_path)?;
        let mut recipe = DspRecipe1D::for_experiment(&exp);
        if is_processed_only {
            recipe.baseline = BaselineMethod::None;
            recipe.auto_reference = false;
        }
        let processed = self
            .pipeline
            .process_bruker(&exp, &recipe)
            .map_err(|e| format!("nmr-dsp processing failed: {e}"))?;

        let last_arpls_log10_lambda = if processed.baseline.lambda > 0.0 {
            processed.baseline.lambda.log10().clamp(3.0, 9.0)
        } else {
            6.0
        };
        let same_as_active = self
            .bruker
            .as_ref()
            .is_some_and(|prev| !prev.from_archive && prev.path == source_path);
        if !same_as_active && self.bruker.is_some() {
            self.park_active_1d_into_extra();
        }
        let existing_id = self
            .extra_spectra
            .iter()
            .position(|rec| {
                rec.kind == CompoundSpectrumKind::Nmr1D
                    && rec.source_path.as_deref() == Some(source_path.to_string_lossy().as_ref())
            })
            .map(|pos| self.extra_spectra.remove(pos).id);
        let spectrum_id = existing_id.unwrap_or_else(|| {
            if same_as_active {
                self.bruker
                    .as_ref()
                    .map(|s| s.spectrum_id.clone())
                    .unwrap_or_else(|| self.fresh_spectrum_id(&exp.acqus.nuc1))
            } else {
                self.fresh_spectrum_id(&exp.acqus.nuc1)
            }
        });
        let zf_factor = if is_processed_only {
            1
        } else {
            infer_zf_factor(&exp, &recipe, processed.real.len())
        };
        let name = if spec.title.trim().is_empty() {
            source_path
                .file_name()
                .and_then(|n| n.to_str())
                .unwrap_or("Imported 1D")
                .to_owned()
        } else {
            spec.title.trim().to_owned()
        };

        let active_sid = spectrum_id.clone();
        let session = LoadedBrukerSession {
            path: source_path.to_path_buf(),
            from_archive: false,
            name: name.clone(),
            spectrum_id,
            exp,
            recipe,
            processed,
            last_arpls_log10_lambda,
            zf_factor,
            manual_baseline_knots_ppm: Vec::new(),
            raw_files: BTreeMap::new(),
            temp_dir: None,
        };
        let loaded = build_spectra_dto(&session, &[], started.elapsed().as_secs_f64() * 1000.0);
        self.bruker = Some(session);
        self.sync_nmr1_snapshot();
        self.persisted_spectrum = None;
        self.active_extra_spectrum_id = None;
        self.multiplets.clear();
        self.manual_peaks.clear();
        // Only drop assignments targeting the replaced/reloaded spectrum; preserve parked spectra.
        self.assignments.retain(|link| link.spectrum_id != active_sid);
        if mark_dirty {
            self.mark_dirty();
        }

        Ok(crate::v04_dto::SpectraLoadResultDto {
            loaded,
            vendor: spec.vendor,
            vendor_label: Some(spec.vendor.label().to_owned()),
            experiments,
            cancelled: Some(false),
            message: Some(format!("Loaded {name} ({})", spec.vendor.label())),
        })
    }

    /// Loads one of the four curated BondSmith v0.4.0 lab examples cleanly into the study,
    /// resetting `dirty = false`.
    pub fn open_lab_example(
        &mut self,
        example_id: &str,
    ) -> Result<crate::v04_dto::LabExampleLoadResultDto, String> {
        let ex = crate::examples::load_lab_example(example_id)?;
        let style_id = if self.styles.contains_key(&ex.scene.style_id) {
            ex.scene.style_id.clone()
        } else {
            self.active_style_id.clone()
        };
        self.active_style_id = style_id;

        self.slots = vec![CompoundSlot {
            id: "cmpd_001".to_owned(),
            label: ex.title.clone(),
            scene: ex.scene,
            undo: Vec::new(),
            redo: Vec::new(),
            bruker: None,
            multiplets: Vec::new(),
            manual_peaks: Vec::new(),
            assignments: Vec::new(),
            cached_rdkit_props: None,
            persisted_spectrum: None,
            extra_spectra: Vec::new(),
            active_extra_spectrum_id: None,
            characterization: None,
            salt_forms: Vec::new(),
            spectrum_views: BTreeMap::new(),
        }];
        self.scene = SceneGraph::new(&self.active_style_id);
        self.undo_stack.clear();
        self.redo_stack.clear();
        self.study_undo_stack.clear();
        self.study_redo_stack.clear();
        self.last_select_seq = 0;
        self.bruker = None;
        self.multiplets.clear();
        self.manual_peaks.clear();
        self.assignments.clear();
        self.cached_rdkit_props = None;
        self.persisted_spectrum = None;
        self.extra_spectra.clear();
        self.active_extra_spectrum_id = None;
        self.activate(0);
        self.document_path = None;
        self.refresh_properties(chem_rdkit_bridge::is_loaded());
        self.properties.active_style_id = self.active_style_id.clone();

        let mut loaded_spectra: Option<SpectraLoadedDto> = None;
        if let Some(ref bpath) = ex.bruker_path {
            match self.open_bruker_1d_with_dirty(&bpath.to_string_lossy(), false) {
                Ok(dto) => {
                    loaded_spectra = Some(dto);
                }
                Err(_) => {
                    if let Some(ref spec) = ex.spectrum {
                        let fallback_path = PathBuf::from(format!("{}.jdx", ex.id));
                        let res =
                            self.install_imported_spectrum_1d(spec, &fallback_path, None, false)?;
                        loaded_spectra = Some(res.loaded);
                    }
                }
            }
        } else if let Some(ref spec) = ex.spectrum {
            let fallback_path = PathBuf::from(format!("{}.jdx", ex.id));
            let res = self.install_imported_spectrum_1d(spec, &fallback_path, None, false)?;
            loaded_spectra = Some(res.loaded);
        }

        if loaded_spectra.is_some() {
            let _ = self.analyze_multiplets_internal(None, false);
        }

        self.dirty = false;
        self.last_autosave_at = None;
        self.autosave_epoch = self.autosave_epoch.wrapping_add(1);
        let study = self.study_state(ex.toast_message.clone());

        Ok(crate::v04_dto::LabExampleLoadResultDto {
            id: ex.id.clone(),
            title: ex.title,
            mode: ex.mode,
            study,
            spectra: loaded_spectra,
            open_stoichiometry: Some(ex.id == "suzuki_scheme"),
            toast_message: ex.toast_message,
        })
    }
}

impl Default for EngineCore {
    fn default() -> Self {
        Self::new()
    }
}

fn resolve_bruker_path(raw: &str) -> PathBuf {
    let trimmed = raw.trim();
    let candidate = PathBuf::from(trimmed);
    if candidate.exists() {
        return candidate;
    }
    if let Some(samples) = EngineCore::discover_bmrb_samples_dir() {
        let joined = samples.join(trimmed);
        if joined.exists() {
            return joined;
        }
    }
    if let Some(root) = discover_repo_root() {
        let joined = root.join(trimmed);
        if joined.exists() {
            return joined;
        }
    }
    candidate
}

fn build_spectra_dto(
    session: &LoadedBrukerSession,
    manual_peaks: &[ManualPeakDto],
    elapsed_ms: f64,
) -> SpectraLoadedDto {
    let p = &session.processed;
    let acq = &session.exp.acqus;
    let auto_phase_method = match p.auto_phase.map(|a| a.method) {
        Some(AutoPhaseMethod::WingSymmetry) => "wing_symmetry",
        Some(AutoPhaseMethod::HighPassAcme) => "high_pass_acme",
        None => "manual",
    };
    let arpls_enabled = !matches!(session.recipe.baseline, BaselineMethod::None)
        && session.manual_baseline_knots_ppm.len() < 2;
    let arpls_log10_lambda = if arpls_enabled && p.baseline.lambda > 0.0 {
        p.baseline.lambda.log10()
    } else {
        session.last_arpls_log10_lambda
    };
    let pivot_ppm = p.offset_ppm - p.phase.pivot_frac * p.sw_ppm;

    let solvent_ref_ppm = if let Some(ref sr) = p.solvent_ref {
        Some(sr.target_ppm)
    } else if let Some(sv) = parse_solvent(&acq.solvent) {
        let entry = solvent_entry(sv);
        let nuc = acq.nuc1.to_ascii_uppercase();
        if nuc.contains("13C") {
            entry.c13_ppm
        } else if nuc.contains("1H") {
            Some(entry.h1_ppm)
        } else {
            None
        }
    } else {
        None
    };

    let (lb_hz, window_fn, window_gb, window_ssb) = match session.recipe.apodization {
        Apodization::None => (0.0, "NONE".to_owned(), None, None),
        Apodization::Em { lb_hz } => (lb_hz, "EM".to_owned(), None, None),
        Apodization::Gm { lb_hz, gb } => (lb_hz, "GM".to_owned(), Some(gb), None),
        Apodization::Sine { ssb } => (0.0, "SINE".to_owned(), None, Some(ssb)),
        Apodization::Qsine { ssb } => (0.0, "QSINE".to_owned(), None, Some(ssb)),
        Apodization::Traf { lb_hz } => (lb_hz, "TRAF".to_owned(), None, None),
    };

    let mut sorted_manual_peaks = manual_peaks.to_vec();
    sorted_manual_peaks.sort_by(|a, b| b.ppm.total_cmp(&a.ppm));

    SpectraLoadedDto {
        loaded_path: session.public_source_path().unwrap_or_default(),
        name: session.name.clone(),
        nucleus: acq.nuc1.clone(),
        spectrometer_mhz: p.sf_mhz,
        pulprog: acq.pulprog.clone(),
        solvent: acq.solvent.clone(),
        raw_sha256: session.exp.digests.fid_sha256.clone(),
        digmod: acq.digmod,
        effective_grpdly: p.digital_filter.effective_grpdly,
        baseopt_already_shifted: p.digital_filter.baseopt_already_shifted,
        auto_phase_method: auto_phase_method.into(),
        ph0_deg: p.phase.ph0_deg,
        ph1_deg: p.phase.ph1_deg,
        pivot_ppm,
        arpls_enabled,
        arpls_log10_lambda,
        solvent_ref_ppm,
        solvent_ref_matched: p.solvent_ref.is_some(),
        offset_ppm: p.offset_ppm,
        sw_ppm: p.sw_ppm,
        ppm_left: p.offset_ppm,
        ppm_right: p.offset_ppm - p.sw_ppm,
        num_points: p.real.len(),
        manual_shift_delta_ppm: session.recipe.manual_shift_delta_ppm,
        lb_hz,
        zf_factor: session.zf_factor,
        window_fn,
        window_gb,
        window_ssb,
        manual_baseline_knots_ppm: session.manual_baseline_knots_ppm.clone(),
        manual_peaks: sorted_manual_peaks,
        elapsed_ms,
    }
}

// =============================================================================
// Pure-Rust EMF Encoder (DisplayScene -> EmfPrimitive + GDICOMMENT scene JSON)
// =============================================================================

fn unpack_rgba(c: u32) -> [u8; 4] {
    [
        ((c >> 24) & 0xFF) as u8,
        ((c >> 16) & 0xFF) as u8,
        ((c >> 8) & 0xFF) as u8,
        (c & 0xFF) as u8,
    ]
}

fn emf_cap(cap: LineCap) -> EmfLineCap {
    match cap {
        LineCap::Round => EmfLineCap::Round,
        LineCap::Butt => EmfLineCap::Butt,
        LineCap::Square => EmfLineCap::Square,
    }
}

fn push_emf_polygons(out: &mut Vec<EmfPrimitive>, polys: &[DisplayPolygon], ox: f64, oy: f64) {
    for poly in polys {
        if poly.points.len() < 3 {
            continue;
        }
        let mut pts = Vec::with_capacity(poly.points.len());
        let mut ok = true;
        for p in &poly.points {
            let x = f64::from(p[0]) - ox;
            let y = f64::from(p[1]) - oy;
            if !(x.is_finite() && y.is_finite()) {
                ok = false;
                break;
            }
            pts.push([x, y]);
        }
        if ok {
            out.push(EmfPrimitive::Fill(EmfFill::polygon(
                pts,
                unpack_rgba(poly.color_rgba),
            )));
        }
    }
}

fn push_emf_lines(out: &mut Vec<EmfPrimitive>, lines: &[DisplayLine], ox: f64, oy: f64) {
    const DASH_LEN_PT: f64 = 2.4;
    const GAP_LEN_PT: f64 = 1.8;
    const MAX_DASH_SEGMENTS: usize = 2048;

    for line in lines {
        let w = f64::from(line.width_pt);
        let x1 = f64::from(line.x1) - ox;
        let y1 = f64::from(line.y1) - oy;
        let x2 = f64::from(line.x2) - ox;
        let y2 = f64::from(line.y2) - oy;
        if !(w.is_finite() && w > 0.0 && x1.is_finite() && y1.is_finite() && x2.is_finite() && y2.is_finite())
        {
            continue;
        }
        let color_rgba = unpack_rgba(line.color_rgba);
        let cap = emf_cap(line.cap);
        if !line.dashed {
            out.push(EmfPrimitive::Stroke(EmfStroke {
                points: vec![[x1, y1], [x2, y2]],
                width_pt: w,
                color_rgba,
                cap,
            }));
            continue;
        }
        let dx = x2 - x1;
        let dy = y2 - y1;
        let len = dx.hypot(dy);
        if len <= 1e-6 {
            continue;
        }
        let ux = dx / len;
        let uy = dy / len;
        let mut t = 0.0;
        let mut count = 0usize;
        while t < len - 1e-6 && count < MAX_DASH_SEGMENTS {
            let t_end = (t + DASH_LEN_PT).min(len);
            if t_end > t + 1e-6 {
                out.push(EmfPrimitive::Stroke(EmfStroke {
                    points: vec![[x1 + ux * t, y1 + uy * t], [x1 + ux * t_end, y1 + uy * t_end]],
                    width_pt: w,
                    color_rgba,
                    cap,
                }));
            }
            t += DASH_LEN_PT + GAP_LEN_PT;
            count += 1;
        }
    }
}

fn flatten_quad_bezier(p0: [f64; 2], c: [f64; 2], p1: [f64; 2], dst: &mut Vec<[f64; 2]>) {
    let mid_x = 0.5 * (p0[0] + p1[0]);
    let mid_y = 0.5 * (p0[1] + p1[1]);
    let dev = (c[0] - mid_x).hypot(c[1] - mid_y);
    let steps = (dev / 0.05).sqrt().ceil().clamp(2.0, 16.0) as usize;
    for i in 1..=steps {
        let t = (i as f64) / (steps as f64);
        let u = 1.0 - t;
        let x = u * u * p0[0] + 2.0 * u * t * c[0] + t * t * p1[0];
        let y = u * u * p0[1] + 2.0 * u * t * c[1] + t * t * p1[1];
        dst.push([x, y]);
    }
}

fn flatten_cubic_bezier(
    p0: [f64; 2],
    c1: [f64; 2],
    c2: [f64; 2],
    p1: [f64; 2],
    dst: &mut Vec<[f64; 2]>,
) {
    let l1x = p0[0] + (p1[0] - p0[0]) / 3.0;
    let l1y = p0[1] + (p1[1] - p0[1]) / 3.0;
    let l2x = p0[0] + 2.0 * (p1[0] - p0[0]) / 3.0;
    let l2y = p0[1] + 2.0 * (p1[1] - p0[1]) / 3.0;
    let dev = (c1[0] - l1x)
        .hypot(c1[1] - l1y)
        .max((c2[0] - l2x).hypot(c2[1] - l2y));
    let steps = (dev / 0.05).sqrt().ceil().clamp(2.0, 20.0) as usize;
    for i in 1..=steps {
        let t = (i as f64) / (steps as f64);
        let u = 1.0 - t;
        let u2 = u * u;
        let t2 = t * t;
        let x = u2 * u * p0[0] + 3.0 * u2 * t * c1[0] + 3.0 * u * t2 * c2[0] + t2 * t * p1[0];
        let y = u2 * u * p0[1] + 3.0 * u2 * t * c1[1] + 3.0 * u * t2 * c2[1] + t2 * t * p1[1];
        dst.push([x, y]);
    }
}

/// Flattens a compiled [`DisplayScene`] (backdrop fills/strokes, bond lines, wedge/arrowhead
/// polygons, and multi-contour vector glyph outlines) into a pure-Rust `[MS-EMF]` byte stream
/// with an embedded `GDICOMMENT` scene JSON payload for crisp Windows Office vector pastes and
/// lossless paste-back round-trip.
pub fn encode_display_scene_emf(
    display: &DisplayScene,
    scene_json: &[u8],
) -> Result<Vec<u8>, String> {
    let b = display.bounds;
    if ![b.min_x, b.min_y, b.max_x, b.max_y]
        .iter()
        .all(|v| v.is_finite())
        || !b.width().is_finite()
        || !b.height().is_finite()
    {
        return Err(format!("non-finite DisplayScene bounds for EMF: {b:?}"));
    }
    let width = f64::from(b.width()).max(10.0);
    let height = f64::from(b.height()).max(10.0);
    let ox = f64::from(b.min_x);
    let oy = f64::from(b.min_y);

    let est_cap = display.backdrop_polygons.len()
        + display.backdrop_lines.len()
        + display.lines.len()
        + display.polygons.len()
        + display.glyph_outlines.len();
    let mut primitives = Vec::with_capacity(est_cap);

    // Paint order matches PDF / SVG / PNG / Canvas2D identically:
    // backdrop_polygons -> backdrop_lines -> lines -> polygons -> glyph_outlines.
    push_emf_polygons(&mut primitives, &display.backdrop_polygons, ox, oy);
    push_emf_lines(&mut primitives, &display.backdrop_lines, ox, oy);
    push_emf_lines(&mut primitives, &display.lines, ox, oy);
    push_emf_polygons(&mut primitives, &display.polygons, ox, oy);

    for glyph in &display.glyph_outlines {
        let mut contours: Vec<Vec<[f64; 2]>> = Vec::new();
        let mut current: Vec<[f64; 2]> = Vec::new();
        let mut cur_pt = [0.0_f64; 2];
        let mut start_pt = [0.0_f64; 2];

        for &verb in &glyph.verbs {
            match verb {
                PathVerb::MoveTo(p) => {
                    if current.len() >= 3 {
                        contours.push(std::mem::take(&mut current));
                    } else {
                        current.clear();
                    }
                    let pt = [f64::from(p[0]) - ox, f64::from(p[1]) - oy];
                    if pt[0].is_finite() && pt[1].is_finite() {
                        current.push(pt);
                        cur_pt = pt;
                        start_pt = pt;
                    }
                }
                PathVerb::LineTo(p) => {
                    let pt = [f64::from(p[0]) - ox, f64::from(p[1]) - oy];
                    if pt[0].is_finite() && pt[1].is_finite() {
                        current.push(pt);
                        cur_pt = pt;
                    }
                }
                PathVerb::QuadTo(c, p) => {
                    let cp = [f64::from(c[0]) - ox, f64::from(c[1]) - oy];
                    let pt = [f64::from(p[0]) - ox, f64::from(p[1]) - oy];
                    if cp[0].is_finite()
                        && cp[1].is_finite()
                        && pt[0].is_finite()
                        && pt[1].is_finite()
                    {
                        flatten_quad_bezier(cur_pt, cp, pt, &mut current);
                        cur_pt = pt;
                    }
                }
                PathVerb::CurveTo(c1, c2, p) => {
                    let cp1 = [f64::from(c1[0]) - ox, f64::from(c1[1]) - oy];
                    let cp2 = [f64::from(c2[0]) - ox, f64::from(c2[1]) - oy];
                    let pt = [f64::from(p[0]) - ox, f64::from(p[1]) - oy];
                    if [cp1[0], cp1[1], cp2[0], cp2[1], pt[0], pt[1]]
                        .iter()
                        .all(|v| v.is_finite())
                    {
                        flatten_cubic_bezier(cur_pt, cp1, cp2, pt, &mut current);
                        cur_pt = pt;
                    }
                }
                PathVerb::Close => {
                    if current.len() >= 3 {
                        contours.push(std::mem::take(&mut current));
                    } else {
                        current.clear();
                    }
                    cur_pt = start_pt;
                }
            }
        }
        if current.len() >= 3 {
            contours.push(current);
        }
        if !contours.is_empty() {
            primitives.push(EmfPrimitive::Fill(EmfFill {
                contours,
                color_rgba: unpack_rgba(glyph.color_rgba),
            }));
        }
    }

    encode_emf_from_primitives(width, height, None, &primitives, Some(scene_json))
        .map_err(|e| format!("EMF encoding failed: {e}"))
}

// =============================================================================
// 1D NMR Recipe Parsers & Monotone Cubic-Spline Manual Baseline Knots
// =============================================================================

fn parse_window_fn_name(raw: &str) -> Result<&'static str, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "none" | "off" => Ok("NONE"),
        "em" | "exponential" => Ok("EM"),
        "gm" | "gaussian" | "lorentz_gauss" => Ok("GM"),
        "sine" | "sine_bell" => Ok("SINE"),
        "qsine" | "squared_sine_bell" => Ok("QSINE"),
        "traf" | "traficante" => Ok("TRAF"),
        other => Err(format!(
            "unsupported window_fn `{other}` (expected NONE, EM, GM, SINE, QSINE, or TRAF)"
        )),
    }
}

fn parse_digital_filter_name(raw: &str) -> Result<DigitalFilterMode, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "auto" | "conv_dta" | "convdta" => Ok(DigitalFilterMode::ModeAConvdtaTruncate),
        "conv_dta_exact" => Ok(DigitalFilterMode::ModeAConvdtaExact),
        "efp" | "post_fft" => Ok(DigitalFilterMode::ModeBTopSpinPostFft),
        "none" | "off" => Ok(DigitalFilterMode::None),
        other => Err(format!(
            "unsupported digital_filter `{other}` (expected auto, conv_dta, efp, or none)"
        )),
    }
}

fn parse_baseline_method_name(raw: &str) -> Result<&'static str, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "none" | "off" => Ok("none"),
        "arpls" => Ok("arpls"),
        "asls" => Ok("asls"),
        "symmetric_arpls" | "sym_arpls" => Ok("symmetric_arpls"),
        "spline" | "manual_knots" | "manual" => Ok("spline"),
        other => Err(format!(
            "unsupported baseline_method `{other}` (expected none, arpls, asls, symmetric_arpls, or spline)"
        )),
    }
}

/// Evaluates a Fritsch-Carlson monotone cubic Hermite (PCHIP) spline defined by strictly
/// increasing knot abscissas `xs` and values `ys` (linear for 2 knots, clamped flat outside).
fn eval_pchip_baseline(xs: &[f64], ys: &[f64], n: usize) -> Vec<f64> {
    let m = xs.len();
    let mut out = vec![0.0; n];
    if m == 0 || n == 0 {
        return out;
    }
    if m == 1 {
        out.fill(ys[0]);
        return out;
    }

    let mut h = Vec::with_capacity(m - 1);
    let mut delta = Vec::with_capacity(m - 1);
    for i in 0..(m - 1) {
        let hi = (xs[i + 1] - xs[i]).max(1e-9);
        h.push(hi);
        delta.push((ys[i + 1] - ys[i]) / hi);
    }

    let mut d = vec![0.0; m];
    if m == 2 {
        d[0] = delta[0];
        d[1] = delta[0];
    } else {
        for i in 1..(m - 1) {
            if delta[i - 1] * delta[i] > 0.0 {
                let w1 = 2.0 * h[i] + h[i - 1];
                let w2 = h[i] + 2.0 * h[i - 1];
                d[i] = (w1 + w2) / (w1 / delta[i - 1] + w2 / delta[i]);
            } else {
                d[i] = 0.0;
            }
        }
        // Endpoint derivatives (non-centered three-point formula clamped for monotonicity).
        let mut d0 = ((2.0 * h[0] + h[1]) * delta[0] - h[0] * delta[1]) / (h[0] + h[1]);
        if d0 * delta[0] <= 0.0 {
            d0 = 0.0;
        } else if delta[0] * delta[1] < 0.0 && d0.abs() > 3.0 * delta[0].abs() {
            d0 = 3.0 * delta[0];
        }
        d[0] = d0;

        let mut dn = ((2.0 * h[m - 2] + h[m - 3]) * delta[m - 2] - h[m - 2] * delta[m - 3])
            / (h[m - 2] + h[m - 3]);
        if dn * delta[m - 2] <= 0.0 {
            dn = 0.0;
        } else if delta[m - 2] * delta[m - 3] < 0.0 && dn.abs() > 3.0 * delta[m - 2].abs() {
            dn = 3.0 * delta[m - 2];
        }
        d[m - 1] = dn;
    }

    let mut seg = 0usize;
    for (k, slot) in out.iter_mut().enumerate() {
        let x = k as f64;
        if x <= xs[0] {
            *slot = ys[0];
            continue;
        }
        if x >= xs[m - 1] {
            *slot = ys[m - 1];
            continue;
        }
        while seg + 1 < m - 1 && x > xs[seg + 1] {
            seg += 1;
        }
        let hi = h[seg];
        let t = ((x - xs[seg]) / hi).clamp(0.0, 1.0);
        let t2 = t * t;
        let t3 = t2 * t;
        let h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
        let h10 = t3 - 2.0 * t2 + t;
        let h01 = -2.0 * t3 + 3.0 * t2;
        let h11 = t3 - t2;
        *slot = h00 * ys[seg] + h10 * hi * d[seg] + h01 * ys[seg + 1] + h11 * hi * d[seg + 1];
    }
    out
}

/// Subtracts a smooth monotone cubic spline anchored to `knots_ppm` from `processed.real`.
fn apply_manual_baseline_knots(
    processed: &mut Processed1D,
    knots_ppm: &[f64],
) -> Result<(), String> {
    if knots_ppm.len() < 2 {
        return Ok(());
    }
    let n = processed.real.len();
    if n < 2 {
        return Ok(());
    }
    let sw = processed.sw_ppm.max(1e-6);
    let mut knot_pairs: Vec<(f64, f64)> = Vec::with_capacity(knots_ppm.len());
    for &ppm in knots_ppm {
        if !ppm.is_finite() {
            return Err("manual baseline knot must be finite".into());
        }
        let x = (((processed.offset_ppm - ppm) / sw) * n as f64).clamp(0.0, (n - 1) as f64);
        let center_k = x.round() as usize;
        let lo = center_k.saturating_sub(2);
        let hi = (center_k + 2).min(n - 1);
        let mut window: Vec<f64> = processed.real[lo..=hi]
            .iter()
            .copied()
            .filter(|v| v.is_finite())
            .collect();
        window.sort_by(f64::total_cmp);
        let y = if window.is_empty() {
            0.0
        } else {
            window[window.len() / 2]
        };
        knot_pairs.push((x, y));
    }
    knot_pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut xs: Vec<f64> = Vec::with_capacity(knot_pairs.len());
    let mut ys: Vec<f64> = Vec::with_capacity(knot_pairs.len());
    for (x, y) in knot_pairs {
        if let Some(&prev_x) = xs.last()
            && (x - prev_x).abs() < 1e-6
        {
            continue;
        }
        xs.push(x);
        ys.push(y);
    }
    if xs.len() < 2 {
        return Ok(());
    }
    let baseline = eval_pchip_baseline(&xs, &ys, n);
    let mut corrected: Vec<f64> = Vec::with_capacity(n);
    for (y, b) in processed.real.iter().zip(&baseline) {
        corrected.push(y - b);
    }
    let pyramid = Arc::new(MinMaxPyramid::build(&corrected));
    processed.real = Arc::from(corrected);
    processed.pyramid = pyramid;
    processed.baseline = BaselineResult {
        baseline,
        iterations: 1,
        lambda: 0.0,
    };
    processed.nmr1_flags |= NMR1_FLAG_BASELINE_APPLIED;
    Ok(())
}

/// Runs `Pipeline1D::process_bruker`, applying manual baseline spline knots cleanly instead of
/// automatic Whittaker baseline subtraction when `knots_ppm.len() >= 2`.
fn reprocess_session_with_knots(
    pipeline: &mut Pipeline1D,
    exp: &Bruker1D,
    recipe: &DspRecipe1D,
    knots_ppm: &[f64],
) -> Result<Processed1D, String> {
    if knots_ppm.len() >= 2 {
        let mut raw_recipe = recipe.clone();
        raw_recipe.baseline = BaselineMethod::None;
        let mut processed = pipeline
            .process_bruker(exp, &raw_recipe)
            .map_err(|e| format!("nmr-dsp reprocess failed: {e}"))?;
        apply_manual_baseline_knots(&mut processed, knots_ppm)?;
        Ok(processed)
    } else {
        pipeline
            .process_bruker(exp, recipe)
            .map_err(|e| format!("nmr-dsp reprocess failed: {e}"))
    }
}

/// Variant of [`reprocess_session_with_knots`] that shifts existing `knots_ppm` by
/// `processed.offset_ppm - old_offset` BEFORE evaluating the spline when `shift_with_offset` is
/// `true` (so chemical-shift re-referencing keeps baseline anchors locked to the same spectral bins).
fn reprocess_session_with_knots_shifted(
    pipeline: &mut Pipeline1D,
    exp: &Bruker1D,
    recipe: &DspRecipe1D,
    knots_ppm: &mut [f64],
    old_offset: f64,
    shift_with_offset: bool,
) -> Result<Processed1D, String> {
    if knots_ppm.len() >= 2 {
        let mut raw_recipe = recipe.clone();
        raw_recipe.baseline = BaselineMethod::None;
        let mut processed = pipeline
            .process_bruker(exp, &raw_recipe)
            .map_err(|e| format!("nmr-dsp reprocess failed: {e}"))?;
        if shift_with_offset {
            let delta_ppm = processed.offset_ppm - old_offset;
            if delta_ppm.is_finite() && delta_ppm.abs() > 1e-12 {
                for k in knots_ppm.iter_mut() {
                    *k += delta_ppm;
                }
            }
        }
        apply_manual_baseline_knots(&mut processed, knots_ppm)?;
        Ok(processed)
    } else {
        let processed = pipeline
            .process_bruker(exp, recipe)
            .map_err(|e| format!("nmr-dsp reprocess failed: {e}"))?;
        if shift_with_offset && !knots_ppm.is_empty() {
            let delta_ppm = processed.offset_ppm - old_offset;
            if delta_ppm.is_finite() && delta_ppm.abs() > 1e-12 {
                for k in knots_ppm.iter_mut() {
                    *k += delta_ppm;
                }
            }
        }
        Ok(processed)
    }
}

// =============================================================================
// Multi-Spectrum per Compound Conversion Helpers
// =============================================================================

fn infer_spectrum_kind_from_meta(meta: &SpectrumMeta) -> CompoundSpectrumKind {
    let v = meta.vendor.to_ascii_lowercase();
    let n = meta.nucleus.to_ascii_lowercase();
    let p = meta
        .pulse_program
        .as_deref()
        .unwrap_or("")
        .to_ascii_lowercase();
    if v.contains("mzml") || v.contains("lcms") || n.contains("ms") || n.contains("lc-ms") {
        return CompoundSpectrumKind::LcMs;
    }
    if v.contains("2d")
        || v.contains("nmrpipe")
        || n.contains('-')
        || p.contains("hsqc")
        || p.contains("hmbc")
        || p.contains("cosy")
        || p.contains("noesy")
        || p.contains("roesy")
        || p.contains("tocsy")
    {
        return CompoundSpectrumKind::Nmr2D;
    }
    CompoundSpectrumKind::Nmr1D
}

fn safe_display_name_from_raw_ref(raw_ref: Option<&str>, fallback: &str) -> String {
    raw_ref
        .and_then(|r| {
            r.split(['/', '\\'])
                .rev()
                .map(str::trim)
                .find(|seg| !seg.is_empty() && *seg != "." && *seg != "..")
        })
        .unwrap_or(fallback)
        .to_owned()
}

fn compound_spectrum_record_from_session(
    session: LoadedBrukerSession,
    multiplets: Vec<MultipletRecord>,
    manual_peaks: Vec<ManualPeakDto>,
) -> CompoundSpectrumRecord {
    let persisted = spectrum_record_from_session(&session, &multiplets);
    let acq = &session.exp.acqus;
    let public_source_path = session.public_source_path();
    CompoundSpectrumRecord {
        id: session.spectrum_id.clone(),
        name: session.name.clone(),
        kind: CompoundSpectrumKind::Nmr1D,
        nucleus: acq.nuc1.clone(),
        experiment: None,
        spectrometer_mhz: session.processed.sf_mhz,
        solvent: (!acq.solvent.trim().is_empty()).then(|| acq.solvent.clone()),
        pulprog: (!acq.pulprog.trim().is_empty()).then(|| acq.pulprog.clone()),
        vendor: "bruker".to_owned(),
        source_path: public_source_path,
        persisted: Some(persisted),
        multiplets,
        manual_peaks,
        live_1d: Some(session),
    }
}

fn compound_spectrum_record_from_persisted(
    mut spec: SpectrumRecord,
    multiplets: Vec<MultipletRecord>,
    manual_peaks: Vec<ManualPeakDto>,
) -> CompoundSpectrumRecord {
    let kind = infer_spectrum_kind_from_meta(&spec.meta);
    let name = safe_display_name_from_raw_ref(spec.meta.raw_ref.as_deref(), &spec.meta.id);
    // Clear untrusted archive `raw_ref` immediately after deriving the display basename so it
    // can never be re-persisted on save/autosave or treated as a live filesystem path.
    spec.meta.raw_ref = None;
    let experiment = (kind == CompoundSpectrumKind::Nmr2D).then(|| {
        let p = spec
            .meta
            .pulse_program
            .as_deref()
            .unwrap_or("")
            .to_ascii_lowercase();
        if p.contains("hsqc") {
            "HSQC".to_owned()
        } else if p.contains("hmbc") {
            "HMBC".to_owned()
        } else if p.contains("cosy") {
            "COSY".to_owned()
        } else if p.contains("noesy") {
            "NOESY".to_owned()
        } else if p.contains("roesy") {
            "ROESY".to_owned()
        } else if p.contains("tocsy") {
            "TOCSY".to_owned()
        } else {
            "2D".to_owned()
        }
    });
    CompoundSpectrumRecord {
        id: spec.meta.id.clone(),
        name,
        kind,
        nucleus: spec.meta.nucleus.clone(),
        experiment,
        spectrometer_mhz: spec.meta.spectrometer_mhz,
        solvent: spec.meta.solvent.clone(),
        pulprog: spec.meta.pulse_program.clone(),
        vendor: spec.meta.vendor.clone(),
        // Security (AR-V05-1 P1-1): NEVER trust `raw_ref` from a persisted `.chemz` archive as a
        // live filesystem `source_path` so selecting a 2D spectrum can never load an attacker-chosen
        // local or UNC path.
        source_path: None,
        persisted: Some(spec),
        multiplets,
        manual_peaks,
        live_1d: None,
    }
}

fn spectrum_record_from_compound_extra(rec: &CompoundSpectrumRecord) -> SpectrumRecord {
    if let Some(ref sess) = rec.live_1d {
        return spectrum_record_from_session(sess, &rec.multiplets);
    }
    if let Some(ref pers) = rec.persisted {
        let mut cloned = pers.clone();
        if !rec.multiplets.is_empty() {
            cloned.multiplets = rec.multiplets.clone();
        }
        return cloned;
    }
    SpectrumRecord {
        meta: SpectrumMeta {
            id: rec.id.clone(),
            nucleus: rec.nucleus.clone(),
            spectrometer_mhz: rec.spectrometer_mhz,
            solvent: rec.solvent.clone(),
            pulse_program: rec.pulprog.clone().or_else(|| rec.experiment.clone()),
            vendor: rec.vendor.clone(),
            raw_ref: rec.source_path.clone(),
            raw_sha256: String::new(),
        },
        recipe: DspRecipe::default(),
        multiplets: rec.multiplets.clone(),
        raw_files: BTreeMap::new(),
    }
}

fn spectrum_summary_from_record(
    compound_id: &str,
    rec: &CompoundSpectrumRecord,
    active: bool,
) -> CompoundSpectrumSummaryDto {
    let dimension = match rec.kind {
        CompoundSpectrumKind::Nmr1D => "1d",
        CompoundSpectrumKind::Nmr2D => "2d",
        CompoundSpectrumKind::LcMs => "lcms",
    };
    CompoundSpectrumSummaryDto {
        id: rec.id.clone(),
        compound_id: compound_id.to_owned(),
        name: rec.name.clone(),
        dimension: dimension.to_owned(),
        nucleus: rec.nucleus.clone(),
        experiment: rec.experiment.clone(),
        spectrometer_mhz: rec.spectrometer_mhz,
        solvent: rec.solvent.clone(),
        pulprog: rec.pulprog.clone(),
        vendor: rec.vendor.clone(),
        source_path: rec.source_path.clone(),
        active,
    }
}

// =============================================================================
// Crash-Recovery Autosave Helpers (`0600` Private Per-User Files)
// =============================================================================

const AUTOSAVE_SNAPSHOT_FILE: &str = "autosave.chemz";
const AUTOSAVE_META_FILE: &str = "autosave.meta.json";

#[must_use]
pub fn empty_autosave_recovery_info() -> AutosaveRecoveryInfoDto {
    AutosaveRecoveryInfoDto {
        has_recovery: false,
        recovery_path: None,
        document_name: None,
        saved_at_iso: None,
        compound_count: 0,
        byte_size: 0,
    }
}

/// Owned snapshot payload prepared under `EngineCore` so ZIP DEFLATE compression and `fsync`
/// can execute completely off `DesktopState.engine`'s mutex.
#[derive(Debug)]
pub struct PreparedAutosavePayload {
    recovery_dir: PathBuf,
    study: Study,
    doc_name: String,
    doc_path: Option<String>,
    compound_count: usize,
    epoch: u64,
}

/// Staged `0600` recovery files sitting inside a private `0700` staging directory, ready for
/// microsecond atomic rename under `EngineCore` (or automatic RAII cleanup if dropped/aborted).
#[derive(Debug)]
pub struct StagedAutosaveFiles {
    recovery_dir: PathBuf,
    canon_dir: PathBuf,
    staging_dir: PathBuf,
    staged_snap: PathBuf,
    staged_meta: PathBuf,
    doc_name: String,
    saved_at_iso: String,
    compound_count: usize,
    byte_size: u64,
    epoch: u64,
    committed: bool,
}

impl Drop for StagedAutosaveFiles {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.staging_dir);
    }
}

/// Compresses the `.chemz` recovery archive and metadata sidecar inside a freshly created `0700`
/// staging directory (with `0600` file permissions BEFORE any rename into `recovery_dir`),
/// requiring ZERO locks on `EngineCore`.
pub fn stage_autosave_payload(
    payload: PreparedAutosavePayload,
) -> Result<StagedAutosaveFiles, String> {
    use std::io::Write as _;

    let canon_dir = ensure_private_dir(&payload.recovery_dir)?;
    let snap_path = payload.recovery_dir.join(AUTOSAVE_SNAPSHOT_FILE);
    let meta_path = payload.recovery_dir.join(AUTOSAVE_META_FILE);
    reject_symlink_and_ancestors(&snap_path)?;
    reject_symlink_and_ancestors(&meta_path)?;
    reject_symlink_and_ancestors(&canon_dir.join(AUTOSAVE_SNAPSHOT_FILE))?;
    reject_symlink_and_ancestors(&canon_dir.join(AUTOSAVE_META_FILE))?;

    let staging_dir = create_private_staging_dir(&canon_dir)?;
    let mut cleanup_guard = TempDirGuard::new(staging_dir.clone());

    let staged_snap = staging_dir.join(AUTOSAVE_SNAPSHOT_FILE);
    save_chemz(&payload.study, &staged_snap)
        .map_err(|e| format!("autosave snapshot write failed: {e}"))?;
    set_private_file_permissions(&staged_snap)?;
    let byte_size = std::fs::metadata(&staged_snap).map(|m| m.len()).unwrap_or(0);

    let now_secs = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0);
    let saved_at_iso = format_unix_iso8601(now_secs);
    let meta = AutosaveMetaSidecar {
        document_name: payload.doc_name.clone(),
        document_path: payload.doc_path,
        saved_at_unix_secs: now_secs,
        saved_at_iso: saved_at_iso.clone(),
        compound_count: payload.compound_count,
        byte_size,
        pid: std::process::id(),
        app_version: env!("CARGO_PKG_VERSION").to_owned(),
    };
    let meta_bytes = serde_json::to_vec_pretty(&meta)
        .map_err(|e| format!("serialize autosave metadata: {e}"))?;
    let staged_meta = staging_dir.join(AUTOSAVE_META_FILE);
    let mut opts = std::fs::OpenOptions::new();
    opts.write(true).create_new(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt as _;
        opts.mode(0o600);
    }
    let mut meta_file = opts
        .open(&staged_meta)
        .map_err(|e| format!("create private meta file {}: {e}", staged_meta.display()))?;
    meta_file
        .write_all(&meta_bytes)
        .and_then(|()| meta_file.sync_all())
        .map_err(|e| format!("write private meta file {}: {e}", staged_meta.display()))?;
    drop(meta_file);
    set_private_file_permissions(&staged_meta)?;

    // Hand staging_dir lifetime over to StagedAutosaveFiles.
    let owned_stage = std::mem::take(&mut cleanup_guard.0);
    std::mem::forget(cleanup_guard);

    Ok(StagedAutosaveFiles {
        recovery_dir: payload.recovery_dir,
        canon_dir,
        staging_dir: owned_stage,
        staged_snap,
        staged_meta,
        doc_name: payload.doc_name,
        saved_at_iso,
        compound_count: payload.compound_count,
        byte_size,
        epoch: payload.epoch,
        committed: false,
    })
}

fn commit_staged_autosave_files(
    mut staged: StagedAutosaveFiles,
) -> Result<AutosaveRecoveryInfoDto, String> {
    let raw_snap = staged.recovery_dir.join(AUTOSAVE_SNAPSHOT_FILE);
    let raw_meta = staged.recovery_dir.join(AUTOSAVE_META_FILE);
    let canon_snap = staged.canon_dir.join(AUTOSAVE_SNAPSHOT_FILE);
    let canon_meta = staged.canon_dir.join(AUTOSAVE_META_FILE);

    // Pre-rename symlink re-check on both raw and canonicalized target paths.
    reject_symlink_and_ancestors(&raw_snap)?;
    reject_symlink_and_ancestors(&raw_meta)?;
    reject_symlink_and_ancestors(&canon_snap)?;
    reject_symlink_and_ancestors(&canon_meta)?;

    std::fs::rename(&staged.staged_snap, &canon_snap).map_err(|e| {
        format!(
            "autosave atomic rename to {} failed: {e}",
            canon_snap.display()
        )
    })?;
    std::fs::rename(&staged.staged_meta, &canon_meta).map_err(|e| {
        format!(
            "autosave metadata rename to {} failed: {e}",
            canon_meta.display()
        )
    })?;
    staged.committed = true;

    Ok(AutosaveRecoveryInfoDto {
        has_recovery: true,
        recovery_path: Some(raw_snap.to_string_lossy().into_owned()),
        document_name: Some(staged.doc_name.clone()),
        saved_at_iso: Some(staged.saved_at_iso.clone()),
        compound_count: staged.compound_count,
        byte_size: staged.byte_size,
    })
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct AutosaveMetaSidecar {
    document_name: String,
    document_path: Option<String>,
    saved_at_unix_secs: u64,
    saved_at_iso: String,
    compound_count: usize,
    byte_size: u64,
    pid: u32,
    app_version: String,
}

/// Resolves the private per-user BondSmith crash-recovery directory.
pub fn default_autosave_recovery_dir() -> Result<PathBuf, String> {
    #[cfg(target_os = "macos")]
    {
        if let Some(home) = std::env::var_os("HOME").filter(|s| !s.is_empty()) {
            return Ok(PathBuf::from(home)
                .join("Library")
                .join("Application Support")
                .join("BondSmith")
                .join("recovery"));
        }
    }
    #[cfg(all(unix, not(target_os = "macos")))]
    {
        if let Some(xdg) = std::env::var_os("XDG_STATE_HOME").filter(|s| !s.is_empty()) {
            return Ok(PathBuf::from(xdg).join("bondsmith").join("recovery"));
        }
        if let Some(xdg) = std::env::var_os("XDG_DATA_HOME").filter(|s| !s.is_empty()) {
            return Ok(PathBuf::from(xdg).join("bondsmith").join("recovery"));
        }
        if let Some(home) = std::env::var_os("HOME").filter(|s| !s.is_empty()) {
            return Ok(PathBuf::from(home)
                .join(".local")
                .join("share")
                .join("bondsmith")
                .join("recovery"));
        }
    }
    #[cfg(target_os = "windows")]
    {
        if let Some(base) = std::env::var_os("LOCALAPPDATA")
            .or_else(|| std::env::var_os("APPDATA"))
            .filter(|s| !s.is_empty())
        {
            return Ok(PathBuf::from(base).join("BondSmith").join("recovery"));
        }
    }
    let user_tag = std::env::var("USER")
        .or_else(|_| std::env::var("USERNAME"))
        .unwrap_or_else(|_| format!("pid-{}", std::process::id()));
    let clean_tag: String = user_tag
        .chars()
        .filter(|c| c.is_ascii_alphanumeric() || *c == '-' || *c == '_')
        .collect();
    let effective_tag = if clean_tag.is_empty() {
        format!("pid-{}", std::process::id())
    } else {
        clean_tag
    };
    Ok(std::env::temp_dir().join(format!("bondsmith-recovery-{effective_tag}")))
}

/// Rejects any symbolic link at `path` OR any existing ancestor directory (allowing only
/// verified macOS system symlinks `/tmp -> /private/tmp` and `/var -> /private/var`).
fn reject_symlink_and_ancestors(path: &Path) -> Result<(), String> {
    for anc in path.ancestors() {
        if anc.as_os_str().is_empty() || anc == Path::new("/") {
            break;
        }
        if let Ok(meta) = std::fs::symlink_metadata(anc)
            && meta.file_type().is_symlink()
            && !crate::v04_dto::is_macos_system_dir_symlink(anc)
        {
            return Err(format!(
                "refusing to use symlink path `{}` for recovery data",
                anc.display()
            ));
        }
    }
    Ok(())
}

fn ensure_private_dir(dir: &Path) -> Result<PathBuf, String> {
    reject_symlink_and_ancestors(dir)?;
    std::fs::create_dir_all(dir)
        .map_err(|e| format!("create recovery dir {}: {e}", dir.display()))?;
    reject_symlink_and_ancestors(dir)?;
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt as _;
        std::fs::set_permissions(dir, std::fs::Permissions::from_mode(0o700))
            .map_err(|e| format!("chmod 0700 {}: {e}", dir.display()))?;
    }
    std::fs::canonicalize(dir)
        .map_err(|e| format!("canonicalize recovery dir {}: {e}", dir.display()))
}

fn create_private_staging_dir(canon_parent: &Path) -> Result<PathBuf, String> {
    let stage = canon_parent.join(format!(
        ".bondsmith-stage-{}-{}",
        std::process::id(),
        Uuid::now_v7()
    ));
    #[cfg_attr(not(unix), allow(unused_mut))]
    let mut builder = std::fs::DirBuilder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt as _;
        builder.mode(0o700);
    }
    builder
        .create(&stage)
        .map_err(|e| format!("create private staging dir {}: {e}", stage.display()))?;
    Ok(stage)
}

fn set_private_file_permissions(path: &Path) -> Result<(), String> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt as _;
        std::fs::set_permissions(path, std::fs::Permissions::from_mode(0o600))
            .map_err(|e| format!("chmod 0600 {}: {e}", path.display()))?;
    }
    #[cfg(not(unix))]
    {
        let _ = path;
    }
    Ok(())
}

#[allow(dead_code)]
fn atomic_write_private_file(path: &Path, bytes: &[u8]) -> Result<(), String> {
    use std::io::Write as _;

    reject_symlink_and_ancestors(path)?;
    let file_name = path
        .file_name()
        .ok_or_else(|| format!("invalid path `{}` (no file name)", path.display()))?;
    let parent = path
        .parent()
        .ok_or_else(|| format!("invalid path `{}` (no parent dir)", path.display()))?;
    let canon_parent = ensure_private_dir(parent)?;
    let target = canon_parent.join(file_name);
    reject_symlink_and_ancestors(&target)?;
    let tmp = canon_parent.join(format!(
        ".bondsmith-private-{}-{}.tmp",
        std::process::id(),
        Uuid::now_v7()
    ));

    let mut opts = std::fs::OpenOptions::new();
    opts.write(true).create_new(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt as _;
        opts.mode(0o600);
    }

    let mut file = opts
        .open(&tmp)
        .map_err(|e| format!("create private temp file {}: {e}", tmp.display()))?;
    if let Err(e) = file.write_all(bytes).and_then(|()| file.sync_all()) {
        drop(file);
        let _ = std::fs::remove_file(&tmp);
        return Err(format!("write private temp file {}: {e}", tmp.display()));
    }
    drop(file);
    if let Err(e) = set_private_file_permissions(&tmp) {
        let _ = std::fs::remove_file(&tmp);
        return Err(e);
    }
    if std::fs::symlink_metadata(&target)
        .ok()
        .is_some_and(|m| m.file_type().is_symlink())
        || std::fs::symlink_metadata(path)
            .ok()
            .is_some_and(|m| m.file_type().is_symlink())
    {
        let _ = std::fs::remove_file(&tmp);
        return Err(format!(
            "refusing to replace symbolic link `{}`",
            path.display()
        ));
    }
    if let Err(e) = std::fs::rename(&tmp, &target) {
        let _ = std::fs::remove_file(&tmp);
        return Err(format!("atomic rename to {}: {e}", path.display()));
    }
    Ok(())
}

/// Formats UTC Unix timestamp seconds into an ISO-8601 string (`YYYY-MM-DDTHH:MM:SSZ`).
fn format_unix_iso8601(secs: u64) -> String {
    let days = (secs / 86_400) as i64;
    let rem = secs % 86_400;
    let hour = rem / 3_600;
    let minute = (rem % 3_600) / 60;
    let second = rem % 60;

    // Howard Hinnant civil-from-days algorithm (UTC Gregorian calendar).
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = (z - era * 146_097) as u64;
    let yoe = (doe - doe / 1_460 + doe / 36_524 - doe / 146_096) / 365;
    let mut year = (yoe as i64) + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let day = doy - (153 * mp + 2) / 5 + 1;
    let month = if mp < 10 { mp + 3 } else { mp - 9 };
    if month <= 2 {
        year += 1;
    }
    format!("{year:04}-{month:02}-{day:02}T{hour:02}:{minute:02}:{second:02}Z")
}

// =============================================================================
// Persistence & DTO Conversion Helpers (`.chemz` spectra / multiplets / assignments)
// =============================================================================

fn infer_zf_factor(exp: &Bruker1D, recipe: &DspRecipe1D, processed_len: usize) -> u32 {
    let td_complex = if exp.acqus.td >= 2 {
        exp.acqus.td / 2
    } else {
        exp.fid.len()
    }
    .max(1);
    let fft_len = recipe
        .zero_fill_size
        .unwrap_or(processed_len)
        .max(td_complex);
    let ratio = (fft_len as f64 / td_complex as f64).round() as u32;
    ratio.clamp(1, 8)
}

fn records_to_multiplets_1d(records: &[MultipletRecord]) -> Vec<Multiplet1D> {
    records
        .iter()
        .enumerate()
        .map(|(i, m)| Multiplet1D {
            id: m.label.clone().unwrap_or_else(|| format!("M{}", i + 1)),
            k_start: m.k_start,
            k_end: m.k_end,
            ppm_center: m.ppm_center,
            ppm_high: m.ppm_high,
            ppm_low: m.ppm_low,
            raw_area: m.raw_area,
            normalized_h: m.n_h,
            lines_hz: m.lines_hz.clone(),
            multiplicity: m.multiplicity.clone(),
            j_hz: m.j_hz.clone(),
        })
        .collect()
}

fn assignment_link_is_valid(
    scene: &SceneGraph,
    multiplets: &[MultipletRecord],
    link: &AssignmentLink,
) -> bool {
    if link.targets.is_empty() {
        return false;
    }
    let atoms_ok = link.targets.iter().all(|t| match t {
        ChemTargetId::HeavyAtom { atom_id } => scene.atom(*atom_id).is_some(),
        ChemTargetId::AttachedHydrogens { parent, .. } => scene.atom(*parent).is_some(),
        ChemTargetId::SuperatomSubAtom { sup_id, .. } => {
            scene.superatoms.iter().any(|s| s.id == *sup_id)
        }
    });
    if !atoms_ok {
        return false;
    }
    match &link.spectral_target {
        SpectralTargetId::Multiplet { multiplet_id } => multiplets.iter().any(|m| {
            m.id.to_string() == *multiplet_id || m.label.as_deref() == Some(multiplet_id.as_str())
        }),
        SpectralTargetId::Peak { .. } | SpectralTargetId::CrossPeak { .. } => true,
    }
}

fn prune_assignments_against(
    scene: &SceneGraph,
    multiplets: &[MultipletRecord],
    assignments: &mut Vec<AssignmentLink>,
) {
    assignments.retain(|link| assignment_link_is_valid(scene, multiplets, link));
}

/// Keeps stored multiplets synchronized whenever DSP re-referencing, phasing, apodization,
/// baseline correction, or zero-fill changes the processed spectrum.
fn sync_multiplets_after_reprocess(
    multiplets: &mut [MultipletRecord],
    processed: &Processed1D,
    old_offset: f64,
    needs_reintegrate: bool,
) {
    if multiplets.is_empty() {
        return;
    }
    let delta_ppm = processed.offset_ppm - old_offset;
    if delta_ppm.is_finite() && delta_ppm.abs() > 1e-12 {
        let delta_hz = delta_ppm * processed.sf_mhz;
        for m in multiplets.iter_mut() {
            m.ppm_center += delta_ppm;
            m.ppm_high += delta_ppm;
            m.ppm_low += delta_ppm;
            for hz in &mut m.lines_hz {
                *hz += delta_hz;
            }
        }
    }
    if !needs_reintegrate {
        return;
    }
    let n = processed.real.len();
    if n < 2 {
        return;
    }
    let sw = processed.sw_ppm.max(1e-6);
    let old_total_nh: f64 = multiplets
        .iter()
        .filter_map(|m| m.n_h.filter(|v| v.is_finite() && *v > 0.0))
        .sum();
    let old_total_area: f64 = multiplets
        .iter()
        .filter(|m| m.n_h.is_some() && m.raw_area.is_finite() && m.raw_area > 0.0)
        .map(|m| m.raw_area)
        .sum();
    let had_calibration = old_total_nh > 0.0;

    for m in multiplets.iter_mut() {
        let hi = m.ppm_high.max(m.ppm_low);
        let lo = m.ppm_high.min(m.ppm_low);
        let k_start = (((processed.offset_ppm - hi) / sw) * n as f64)
            .floor()
            .clamp(0.0, (n - 1) as f64) as usize;
        let k_end = (((processed.offset_ppm - lo) / sw) * n as f64)
            .ceil()
            .clamp(k_start as f64, (n - 1) as f64) as usize;
        let region = integrate_region(
            &processed.real,
            processed.offset_ppm,
            processed.sw_hz,
            processed.sf_mhz,
            k_start,
            k_end,
            true,
        );
        m.k_start = region.k_start;
        m.k_end = region.k_end;
        m.raw_area = region.raw_area;
    }

    if had_calibration {
        let new_total_area: f64 = multiplets
            .iter()
            .filter(|m| m.n_h.is_some() && m.raw_area.is_finite() && m.raw_area > 0.0)
            .map(|m| m.raw_area)
            .sum();
        let scale = if new_total_area > 1e-30 {
            Some(old_total_nh / new_total_area)
        } else if old_total_area > 1e-30 {
            Some(old_total_nh / old_total_area)
        } else {
            None
        };
        if let Some(s) = scale {
            for m in multiplets.iter_mut() {
                if m.n_h.is_some() {
                    m.n_h = Some((m.raw_area * s).max(0.0));
                }
            }
        }
    }
}

/// Collects compact raw Bruker files (`acqus`, `fid`, and directory-resolved `pdata/<n>/{procs,1r,1i}`)
/// up to a 32 MiB safety cap so `.chemz` archives can embed them cleanly under `RawDataPolicy`.
fn collect_bruker_raw_files(exp_dir: &Path) -> BTreeMap<String, Vec<u8>> {
    const MAX_COLLECT_BYTES: usize = 32 * 1024 * 1024;
    let mut out = BTreeMap::new();
    let mut total = 0usize;
    let is_symlink = |p: &Path| -> bool {
        std::fs::symlink_metadata(p)
            .map(|m| m.file_type().is_symlink())
            .unwrap_or(true)
    };
    let mut try_read = |rel_key: &str, path: PathBuf| -> Option<usize> {
        if is_symlink(&path) {
            return None;
        }
        if let Ok(meta) = std::fs::symlink_metadata(&path)
            && meta.is_file()
            && (meta.len() as usize) + total <= MAX_COLLECT_BYTES
            && let Ok(bytes) = std::fs::read(&path)
        {
            let len = bytes.len();
            total += len;
            out.insert(rel_key.to_owned(), bytes);
            return Some(len);
        }
        None
    };
    if let Some(p) = spectra_io::find_file_case_insensitive(exp_dir, "acqus") {
        let _ = try_read("acqus", p);
    }
    let has_nonempty_fid = if let Some(p) = spectra_io::find_file_case_insensitive(exp_dir, "fid") {
        try_read("fid", p).is_some_and(|len| len > 0)
    } else {
        false
    };
    let pdata_root_ok = std::fs::read_dir(exp_dir)
        .ok()
        .and_then(|rd| {
            rd.filter_map(Result::ok)
                .map(|e| e.path())
                .find(|p| {
                    p.file_name()
                        .and_then(|n| n.to_str())
                        .is_some_and(|n| n.eq_ignore_ascii_case("pdata"))
                })
        })
        .is_some_and(|p| !is_symlink(&p) && spectra_io::path_is_dir(&p));
    if pdata_root_ok && let Some((procno, pdir)) = spectra_io::resolve_pdata_dir(exp_dir, None) {
        if !is_symlink(&pdir) {
            if let Some(procs) = spectra_io::find_file_case_insensitive(&pdir, "procs") {
                let _ = try_read(&format!("pdata/{procno}/procs"), procs);
            }
            // Always include `1r` alongside `procs` when within the cap so `resolve_pdata_dir`
            // finds `procs` on `.chemz` reopen (preserving `SF`/`OFFSET` calibration with 0 drift).
            if let Some(r1) = spectra_io::find_file_case_insensitive(&pdir, "1r") {
                let _ = try_read(&format!("pdata/{procno}/1r"), r1);
            }
            if !has_nonempty_fid
                && let Some(i1) = spectra_io::find_file_case_insensitive(&pdir, "1i")
            {
                let _ = try_read(&format!("pdata/{procno}/1i"), i1);
            }
        }
    } else if pdata_root_ok
        && let Ok(rd) = std::fs::read_dir(exp_dir)
        && let Some(pdata) = rd.filter_map(Result::ok).map(|e| e.path()).find(|p| {
            !is_symlink(p)
                && spectra_io::path_is_dir(p)
                && p.file_name()
                    .and_then(|n| n.to_str())
                    .is_some_and(|n| n.eq_ignore_ascii_case("pdata"))
        })
        && let Ok(prd) = std::fs::read_dir(&pdata)
    {
        // FID-only dataset that still carries `pdata/<n>/procs` (without `1r`) for SF/OFFSET.
        let mut pdirs: Vec<(u32, PathBuf)> = prd
            .filter_map(Result::ok)
            .filter_map(|e| {
                let num = e.file_name().to_str()?.parse::<u32>().ok()?;
                let p = e.path();
                (!is_symlink(&p) && spectra_io::path_is_dir(&p)).then_some((num, p))
            })
            .collect();
        pdirs.sort_by_key(|(n, _)| *n);
        for (procno, pdir) in pdirs {
            if let Some(procs) = spectra_io::find_file_case_insensitive(&pdir, "procs") {
                let _ = try_read(&format!("pdata/{procno}/procs"), procs);
                break;
            }
        }
    }
    out
}

fn dsp_recipe_to_model(recipe: &DspRecipe1D, processed: &Processed1D, zf_factor: u32) -> DspRecipe {
    let digital_filter = match recipe.digital_filter {
        DigitalFilterMode::ModeAConvdtaTruncate | DigitalFilterMode::ModeAConvdtaExact => {
            ModelDigitalFilterMode::ConvDta
        }
        DigitalFilterMode::ModeBTopSpinPostFft => ModelDigitalFilterMode::Efp,
        DigitalFilterMode::None => ModelDigitalFilterMode::None,
    };
    let apodization = match recipe.apodization {
        Apodization::None => ApodizationFunction::None,
        Apodization::Em { lb_hz } => ApodizationFunction::Exponential { lb_hz },
        Apodization::Gm { lb_hz, gb } => ApodizationFunction::Gaussian { lb_hz, gb },
        Apodization::Sine { ssb } => ApodizationFunction::SineBell { ssb },
        Apodization::Qsine { ssb } => ApodizationFunction::SquaredSineBell { ssb },
        Apodization::Traf { lb_hz } => ApodizationFunction::Traf { lb_hz },
    };
    let pivot_ppm = processed.offset_ppm - processed.phase.pivot_frac * processed.sw_ppm;
    let phase = ModelPhaseParams {
        ph0_deg: processed.phase.ph0_deg,
        ph1_deg: processed.phase.ph1_deg,
        pivot_ppm,
        auto_phased: recipe.manual_phase.is_none(),
    };
    let baseline = match recipe.baseline {
        BaselineMethod::None => BaselineParams {
            method: ModelBaselineMethod::Arpls,
            lambda: processed.baseline.lambda.max(1.0e5),
            ratio: 1e-3,
            max_iter: 0,
        },
        BaselineMethod::ArPls {
            lambda,
            ratio,
            max_iter,
        }
        | BaselineMethod::SymmetricArPls {
            lambda,
            ratio,
            max_iter,
        } => BaselineParams {
            method: ModelBaselineMethod::Arpls,
            lambda: lambda.unwrap_or_else(|| processed.baseline.lambda.max(1.0e5)),
            ratio,
            max_iter: (max_iter.max(1)) as u32,
        },
        BaselineMethod::AsLs {
            lambda,
            p,
            max_iter,
        } => BaselineParams {
            method: ModelBaselineMethod::Asls,
            lambda,
            ratio: p,
            max_iter: (max_iter.max(1)) as u32,
        },
    };
    let solvent_ref = processed.solvent_ref.as_ref().map(|sr| SolventReference {
        solvent: format!("{:?}", sr.solvent),
        target_ppm: sr.target_ppm,
        detected_ppm: Some(sr.observed_ppm),
        delta_ppm: sr.delta_ppm,
        locked: recipe.auto_reference,
    });
    DspRecipe {
        schema_version: 1,
        digital_filter,
        dc_offset: recipe.dc_offset,
        apodization,
        zero_fill_factor: zf_factor.clamp(1, 8),
        zero_fill_size: recipe
            .zero_fill_size
            .or_else(|| (!processed.real.is_empty()).then_some(processed.real.len())),
        phase,
        baseline,
        auto_reference: recipe.auto_reference,
        pivot_frac: Some(processed.phase.pivot_frac),
        solvent_ref,
        manual_delta_ppm: Some(recipe.manual_shift_delta_ppm),
        flip_f1_sign: false,
    }
}

fn dsp_recipe_from_model(model: &DspRecipe, exp: &Bruker1D) -> (DspRecipe1D, u32) {
    let mut r = DspRecipe1D::for_experiment(exp);
    r.digital_filter = match model.digital_filter {
        ModelDigitalFilterMode::Auto | ModelDigitalFilterMode::ConvDta => {
            DigitalFilterMode::ModeAConvdtaTruncate
        }
        ModelDigitalFilterMode::Efp => DigitalFilterMode::ModeBTopSpinPostFft,
        ModelDigitalFilterMode::None => DigitalFilterMode::None,
    };
    r.dc_offset = model.dc_offset;
    r.apodization = match model.apodization {
        ApodizationFunction::None => Apodization::None,
        ApodizationFunction::Exponential { lb_hz } => Apodization::Em { lb_hz },
        ApodizationFunction::Gaussian { lb_hz, gb } => Apodization::Gm { lb_hz, gb },
        ApodizationFunction::SineBell { ssb } => Apodization::Sine { ssb },
        ApodizationFunction::SquaredSineBell { ssb } => Apodization::Qsine { ssb },
        ApodizationFunction::Traf { lb_hz } => Apodization::Traf { lb_hz },
    };
    let zf_factor = model.zero_fill_factor.clamp(1, 8);
    let procs_si = exp.procs().map(|p| p.si).filter(|&s| s > 0);
    r.zero_fill_size = match model.zero_fill_size.filter(|&s| s > 0 && s <= (1 << 20)) {
        Some(sz) => {
            if procs_si == Some(sz) {
                None
            } else {
                Some(sz)
            }
        }
        None => {
            let td_complex = if exp.acqus.td >= 2 {
                exp.acqus.td / 2
            } else {
                exp.fid.len()
            }
            .max(64);
            let target = td_complex
                .saturating_mul(zf_factor as usize)
                .next_power_of_two()
                .min(1 << 20);
            if procs_si == Some(target) {
                None
            } else {
                Some(target)
            }
        }
    };
    if !model.phase.auto_phased {
        let pivot_frac = model
            .pivot_frac
            .filter(|v| v.is_finite())
            .map(|v| v.clamp(0.0, 1.0))
            .unwrap_or_else(|| {
                let sf = exp.acqus.sfo1.max(1.0);
                let sw_ppm = (exp.acqus.sw_hz / sf).max(1e-6);
                let approx_offset = exp.acqus.o1 / sf + 0.5 * sw_ppm;
                ((approx_offset - model.phase.pivot_ppm) / sw_ppm).clamp(0.0, 1.0)
            });
        r.manual_phase = Some(PhaseParams {
            ph0_deg: model.phase.ph0_deg,
            ph1_deg: model.phase.ph1_deg,
            pivot_frac,
        });
    } else {
        r.manual_phase = None;
    }
    if model.baseline.max_iter == 0 {
        r.baseline = BaselineMethod::None;
    } else {
        let max_iter = (model.baseline.max_iter as usize).clamp(1, 200);
        match model.baseline.method {
            ModelBaselineMethod::Asls => {
                let lambda = if model.baseline.lambda.is_finite() && model.baseline.lambda > 0.0 {
                    model.baseline.lambda
                } else {
                    1.0e5
                };
                r.baseline = BaselineMethod::AsLs {
                    lambda,
                    p: model.baseline.ratio.clamp(1e-6, 0.5),
                    max_iter,
                };
            }
            _ => {
                r.baseline = BaselineMethod::ArPls {
                    lambda: (model.baseline.lambda.is_finite() && model.baseline.lambda > 0.0)
                        .then_some(model.baseline.lambda),
                    ratio: model.baseline.ratio.clamp(1e-8, 0.5),
                    max_iter,
                };
            }
        }
    }
    r.auto_reference =
        model.auto_reference && model.solvent_ref.as_ref().is_none_or(|sr| sr.locked);
    r.manual_shift_delta_ppm = model.manual_delta_ppm.unwrap_or(0.0);
    (r, zf_factor)
}

fn spectrum_record_from_session(
    session: &LoadedBrukerSession,
    multiplets: &[MultipletRecord],
) -> SpectrumRecord {
    let acq = &session.exp.acqus;
    let raw_sha256 = if is_valid_sha256_hex(&session.exp.digests.fid_sha256) {
        session.exp.digests.fid_sha256.clone()
    } else {
        String::new()
    };
    SpectrumRecord {
        meta: SpectrumMeta {
            id: session.spectrum_id.clone(),
            nucleus: acq.nuc1.clone(),
            spectrometer_mhz: session.processed.sf_mhz,
            solvent: (!acq.solvent.trim().is_empty()).then(|| acq.solvent.clone()),
            pulse_program: (!acq.pulprog.trim().is_empty()).then(|| acq.pulprog.clone()),
            vendor: "bruker".to_owned(),
            raw_ref: session.public_source_path(),
            raw_sha256,
        },
        recipe: dsp_recipe_to_model(&session.recipe, &session.processed, session.zf_factor),
        multiplets: multiplets.to_vec(),
        raw_files: session.raw_files.clone(),
    }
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

fn restore_bruker_session_from_record(
    pipeline: &mut Pipeline1D,
    spec: &SpectrumRecord,
) -> Result<LoadedBrukerSession, String> {
    struct RestoredRawBruker {
        exp: Bruker1D,
        exp_dir: PathBuf,
        temp_dir: Option<PathBuf>,
        raw_files: BTreeMap<String, Vec<u8>>,
    }

    let try_embedded = || -> Result<RestoredRawBruker, String> {
        if spec.raw_files.is_empty() {
            return Err("no embedded raw_files".into());
        }
        // Validate every relative archive path BEFORE touching disk so hostile `.chemz`
        // entries can never escape the temporary extraction directory.
        for rel in spec.raw_files.keys() {
            if !is_safe_archive_path(rel) {
                return Err(format!("refusing unsafe embedded raw_files path `{rel}`"));
            }
        }
        let dir = std::env::temp_dir().join(format!(
            "bondsmith-chemz-nmr-{}-{}",
            std::process::id(),
            Uuid::now_v7()
        ));
        std::fs::create_dir_all(&dir).map_err(|e| format!("create temp dir: {e}"))?;
        for (rel, bytes) in &spec.raw_files {
            let full = dir.join(rel);
            if let Some(parent) = full.parent()
                && let Err(e) = std::fs::create_dir_all(parent)
            {
                let _ = std::fs::remove_dir_all(&dir);
                return Err(format!("create temp subdir: {e}"));
            }
            if let Err(e) = std::fs::write(&full, bytes) {
                let _ = std::fs::remove_dir_all(&dir);
                return Err(format!("write raw file {rel}: {e}"));
            }
        }
        match Bruker1D::read_fast(&dir) {
            Ok(exp) => Ok(RestoredRawBruker {
                exp,
                exp_dir: dir.clone(),
                temp_dir: Some(dir),
                raw_files: spec.raw_files.clone(),
            }),
            Err(e) => {
                let _ = std::fs::remove_dir_all(&dir);
                Err(format!("embedded raw_files read failed: {e}"))
            }
        }
    };

    // Security (AR-4b P1-2): NEVER auto-read `spec.meta.raw_ref` from untrusted `.chemz`
    // archives on open (which could silently hit arbitrary local or UNC paths from `meta.json`).
    let RestoredRawBruker {
        exp,
        exp_dir,
        temp_dir,
        raw_files,
    } = try_embedded().map_err(|embedded_err| {
        format!(
            "embedded raw spectrum files unavailable ({embedded_err}); external raw_ref paths are not auto-read for security"
        )
    })?;

    let (recipe, zf_factor) = dsp_recipe_from_model(&spec.recipe, &exp);
    let processed = pipeline.process_bruker(&exp, &recipe).map_err(|e| {
        if let Some(ref td) = temp_dir {
            let _ = std::fs::remove_dir_all(td);
        }
        format!("process_bruker failed: {e}")
    })?;
    let last_arpls_log10_lambda = if processed.baseline.lambda > 0.0 {
        processed.baseline.lambda.log10().clamp(3.0, 9.0)
    } else {
        6.0
    };
    let name = safe_display_name_from_raw_ref(spec.meta.raw_ref.as_deref(), &spec.meta.id);

    Ok(LoadedBrukerSession {
        // Security (RED-15 P1-1): NEVER store untrusted archive `meta.raw_ref` in `path`.
        path: exp_dir,
        from_archive: true,
        name,
        spectrum_id: spec.meta.id.clone(),
        exp,
        recipe,
        processed,
        last_arpls_log10_lambda,
        zf_factor,
        manual_baseline_knots_ppm: Vec::new(),
        raw_files,
        temp_dir: temp_dir.map(|p| Arc::new(TempDirGuard::new(p))),
    })
}

fn multiplet_to_dto(m: &MultipletRecord) -> MultipletDto {
    MultipletDto {
        id: m.id.to_string(),
        k_start: m.k_start,
        k_end: m.k_end,
        ppm_center: m.ppm_center,
        ppm_high: m.ppm_high,
        ppm_low: m.ppm_low,
        raw_area: m.raw_area,
        n_h: m.n_h,
        lines_hz: m.lines_hz.clone(),
        multiplicity: m.multiplicity.clone(),
        j_hz: m.j_hz.clone(),
        label: m.label.clone(),
    }
}

fn parse_h_slot(raw: &str) -> Result<HSlot, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "all" => Ok(HSlot::All),
        "pro_r" | "pror" | "pro-r" => Ok(HSlot::ProR),
        "pro_s" | "pros" | "pro-s" => Ok(HSlot::ProS),
        other => {
            if let Some(num) = other
                .strip_prefix("group_")
                .or_else(|| other.strip_prefix("group"))
            {
                let idx: u8 = num.parse().map_err(|_| format!("invalid h_slot `{raw}`"))?;
                Ok(HSlot::Group(idx))
            } else if let Ok(idx) = other.parse::<u8>() {
                Ok(HSlot::Group(idx))
            } else {
                Err(format!(
                    "unsupported h_slot `{raw}` (expected All, ProR, ProS, or group_<n>)"
                ))
            }
        }
    }
}

fn format_h_slot(slot: HSlot) -> String {
    match slot {
        HSlot::All => "All".to_owned(),
        HSlot::ProR => "ProR".to_owned(),
        HSlot::ProS => "ProS".to_owned(),
        HSlot::Group(n) => format!("group_{n}"),
    }
}

fn sha256_bytes(bytes: &[u8]) -> [u8; 32] {
    let mut h = Sha256::new();
    h.update(bytes);
    h.finalize().into()
}

const MAX_CDX_IMPORT_BYTES: usize = 16 * 1024 * 1024;
const MAX_DOCUMENT_IMPORT_BYTES: usize = 32 * 1024 * 1024;

/// Returns a private per-user `0700` staging directory for BondSmith -> FigSmith handoff
/// artifacts (never a predictable world-accessible `/tmp/bondsmith-figsmith` path), verifying
/// non-symlink status and effective-UID ownership on Unix.
fn private_figsmith_handoff_dir() -> Result<PathBuf, String> {
    let base = if cfg!(target_os = "macos") {
        std::env::var_os("HOME").map(|h| {
            PathBuf::from(h)
                .join("Library")
                .join("Caches")
                .join("BondSmith")
                .join("figsmith-handoff")
        })
    } else if cfg!(windows) {
        std::env::var_os("LOCALAPPDATA")
            .map(|d| PathBuf::from(d).join("BondSmith").join("figsmith-handoff"))
            .or_else(|| {
                std::env::var_os("USERPROFILE").map(|h| {
                    PathBuf::from(h)
                        .join("AppData")
                        .join("Local")
                        .join("BondSmith")
                        .join("figsmith-handoff")
                })
            })
    } else {
        std::env::var_os("XDG_CACHE_HOME")
            .filter(|v| !v.is_empty())
            .map(|d| PathBuf::from(d).join("BondSmith").join("figsmith-handoff"))
            .or_else(|| {
                std::env::var_os("HOME").map(|h| {
                    PathBuf::from(h)
                        .join(".cache")
                        .join("BondSmith")
                        .join("figsmith-handoff")
                })
            })
    };

    let dir = match base {
        Some(p) => p,
        None => std::env::temp_dir().join(format!("bondsmith-figsmith-{}", Uuid::new_v4())),
    };

    match std::fs::symlink_metadata(&dir) {
        Ok(meta) => {
            if meta.file_type().is_symlink() || !meta.is_dir() {
                return Err(format!(
                    "refusing unsafe FigSmith handoff directory `{}`",
                    dir.display()
                ));
            }
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            #[allow(unused_mut)]
            let mut builder = std::fs::DirBuilder::new();
            builder.recursive(true);
            #[cfg(unix)]
            {
                use std::os::unix::fs::DirBuilderExt as _;
                builder.mode(0o700);
            }
            builder
                .create(&dir)
                .map_err(|e| format!("cannot create FigSmith handoff dir {}: {e}", dir.display()))?;
        }
        Err(e) => {
            return Err(format!(
                "cannot inspect FigSmith handoff dir {}: {e}",
                dir.display()
            ));
        }
    }

    #[cfg(unix)]
    {
        use std::os::unix::fs::{MetadataExt as _, PermissionsExt as _};
        let meta = std::fs::symlink_metadata(&dir)
            .map_err(|e| format!("cannot stat FigSmith handoff dir {}: {e}", dir.display()))?;
        if meta.file_type().is_symlink() || !meta.is_dir() {
            return Err(format!(
                "refusing symlinked FigSmith handoff directory `{}`",
                dir.display()
            ));
        }
        // SAFETY: `geteuid` is an always-safe POSIX syscall with no preconditions.
        #[allow(unsafe_code)]
        let euid = unsafe { libc::geteuid() };
        if meta.uid() != euid {
            return Err(format!(
                "refusing FigSmith handoff directory `{}` not owned by current user",
                dir.display()
            ));
        }
        std::fs::set_permissions(&dir, std::fs::Permissions::from_mode(0o700))
            .map_err(|e| format!("cannot secure FigSmith handoff dir {}: {e}", dir.display()))?;
    }

    Ok(dir)
}

fn open_regular_file_nofollow(path: &Path) -> Result<std::fs::File, String> {
    let mut opts = std::fs::OpenOptions::new();
    opts.read(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt as _;
        opts.custom_flags(libc::O_NOFOLLOW | libc::O_NONBLOCK);
    }
    let file = opts
        .open(path)
        .map_err(|e| format!("read {}: {e}", path.display()))?;
    let meta = file
        .metadata()
        .map_err(|e| format!("stat {}: {e}", path.display()))?;
    if !meta.is_file() {
        return Err(format!("`{}` is not a regular file", path.display()));
    }
    Ok(file)
}

fn has_cdx_magic(path: &Path) -> bool {
    use std::io::Read as _;
    let Ok(mut file) = open_regular_file_nofollow(path) else {
        return false;
    };
    let mut magic = [0u8; 8];
    file.read_exact(&mut magic).is_ok() && &magic == b"VjCD0100"
}

fn has_zip_magic(path: &Path) -> bool {
    use std::io::Read as _;
    let Ok(mut file) = open_regular_file_nofollow(path) else {
        return false;
    };
    let mut magic = [0u8; 4];
    file.read_exact(&mut magic).is_ok()
        && matches!(&magic, b"PK\x03\x04" | b"PK\x05\x06" | b"PK\x07\x08")
}

fn read_file_bounded(path: &Path, max_bytes: usize) -> Result<Vec<u8>, String> {
    use std::io::Read as _;
    let file = open_regular_file_nofollow(path)?;
    let mut buf = Vec::new();
    file.take(max_bytes as u64 + 1)
        .read_to_end(&mut buf)
        .map_err(|e| format!("read {}: {e}", path.display()))?;
    if buf.len() > max_bytes {
        return Err(format!(
            "file `{}` exceeds maximum supported size ({} MiB)",
            path.display(),
            max_bytes / (1024 * 1024)
        ));
    }
    Ok(buf)
}

fn read_text_bounded(path: &Path, max_bytes: usize) -> Result<String, String> {
    let bytes = read_file_bounded(path, max_bytes)?;
    String::from_utf8(bytes).map_err(|e| format!("read {}: invalid UTF-8 ({e})", path.display()))
}

fn atomic_write_file(path: &Path, bytes: &[u8]) -> Result<(), String> {
    crate::v04_dto::symlink_safe_atomic_write(path, bytes)
}

fn path_inside_guard(resolved: &Path, guard: &TempDirGuard) -> bool {
    if resolved.starts_with(guard.path()) {
        return true;
    }
    if let (Ok(r), Ok(gp)) = (resolved.canonicalize(), guard.path().canonicalize()) {
        return r.starts_with(gp);
    }
    false
}

fn is_carbon_nucleus(nuc: &str) -> bool {
    let u = nuc.trim().trim_matches(['<', '>']).to_ascii_uppercase();
    u == "C" || u.contains("13C") || u.contains("C13")
}

fn is_proton_nucleus(nuc: &str) -> bool {
    let u = nuc.trim().trim_matches(['<', '>']).to_ascii_uppercase();
    u == "H" || u.contains("1H") || u.contains("H1")
}

/// Counts non-dummy `1H` protons in `scene` (flattening collapsed superatoms first).
fn infer_scene_proton_count(scene: &SceneGraph) -> u32 {
    let flat = draw_ops::flatten_superatoms(scene);
    let mut total: u32 = 0;
    for a in &flat.atoms {
        let elem = a.element.trim();
        if elem == "*" || elem == "Ar" || draw_ops::element_z(elem).is_none() {
            continue;
        }
        if elem == "H" {
            if a.isotope.is_none_or(|m| m == 1) {
                total = total.saturating_add(1);
            }
        } else {
            total = total
                .saturating_add(u32::from(a.implicit_h))
                .saturating_add(u32::from(a.explicit_h));
        }
    }
    total
}

fn next_unused_multiplet_label(multiplets: &[MultipletRecord]) -> String {
    let used: std::collections::BTreeSet<&str> = multiplets
        .iter()
        .filter_map(|m| m.label.as_deref())
        .collect();
    let mut k = 1usize;
    loop {
        let candidate = format!("M{k}");
        if !used.contains(candidate.as_str()) {
            return candidate;
        }
        k += 1;
    }
}

/// Re-derives `k_start`/`k_end` from `(ppm_high, ppm_low)` on document open if
/// `processed.real.len()` changed or any bin indices fell out of sync.
fn rederive_multiplet_bins_if_needed(
    multiplets: &mut [MultipletRecord],
    processed: &Processed1D,
    saved_si: Option<usize>,
) {
    let n = processed.real.len();
    if n < 2 || multiplets.is_empty() {
        return;
    }
    let sw = processed.sw_ppm.max(1e-6);
    let ppm_step = sw / n as f64;
    let si_changed = saved_si.is_some_and(|s| s != n);
    for m in multiplets.iter_mut() {
        if !(m.ppm_high.is_finite() && m.ppm_low.is_finite()) {
            continue;
        }
        let hi = m.ppm_high.max(m.ppm_low);
        let lo = m.ppm_high.min(m.ppm_low);
        let out_of_sync = si_changed
            || m.k_end >= n
            || m.k_start > m.k_end
            || (processed.ppm_at(m.k_start as f64) - hi).abs() > ppm_step * 2.5
            || (processed.ppm_at(m.k_end as f64) - lo).abs() > ppm_step * 2.5;
        if out_of_sync {
            let k_start = (((processed.offset_ppm - hi) / sw) * n as f64)
                .floor()
                .clamp(0.0, (n - 1) as f64) as usize;
            let k_end = (((processed.offset_ppm - lo) / sw) * n as f64)
                .ceil()
                .clamp(k_start as f64, (n - 1) as f64) as usize;
            m.k_start = k_start;
            m.k_end = k_end;
        }
    }
}

/// Migrates NMR assignment targets referencing `drop_id` onto `keep_id` after merging overlapping
/// atoms, deduplicating targets and links.
fn migrate_assignments_atom(
    assignments: &mut Vec<AssignmentLink>,
    drop_id: AtomId,
    keep_id: AtomId,
) {
    for link in assignments.iter_mut() {
        let mut deduped = Vec::with_capacity(link.targets.len());
        for t in &link.targets {
            let migrated = match *t {
                ChemTargetId::HeavyAtom { atom_id } if atom_id == drop_id => {
                    ChemTargetId::HeavyAtom { atom_id: keep_id }
                }
                ChemTargetId::AttachedHydrogens { parent, slot } if parent == drop_id => {
                    ChemTargetId::AttachedHydrogens {
                        parent: keep_id,
                        slot,
                    }
                }
                other => other,
            };
            if !deduped.contains(&migrated) {
                deduped.push(migrated);
            }
        }
        link.targets = deduped;
    }
    let mut kept = Vec::with_capacity(assignments.len());
    for link in assignments.drain(..) {
        let dup = kept.iter().any(|existing: &AssignmentLink| {
            existing.targets == link.targets && existing.spectral_target == link.spectral_target
        });
        if !dup {
            kept.push(link);
        }
    }
    *assignments = kept;
}

fn assignment_to_dto(link: &AssignmentLink) -> AssignmentLinkDto {
    let (atom_id, h_slot) = match link.targets.first() {
        Some(ChemTargetId::HeavyAtom { atom_id }) => (atom_id.to_string(), None),
        Some(ChemTargetId::AttachedHydrogens { parent, slot }) => {
            (parent.to_string(), Some(format_h_slot(*slot)))
        }
        Some(ChemTargetId::SuperatomSubAtom { sup_id, internal }) => {
            (format!("{sup_id}:{internal}"), None)
        }
        None => (String::new(), None),
    };
    let multiplet_id = match &link.spectral_target {
        SpectralTargetId::Multiplet { multiplet_id } => multiplet_id.clone(),
        SpectralTargetId::Peak { peak_id } => peak_id.clone(),
        SpectralTargetId::CrossPeak { cross_peak_id } => cross_peak_id.clone(),
    };
    let provenance = match link.provenance {
        AssignmentProvenance::Manual => "manual",
        AssignmentProvenance::AutoHose => "auto_hose",
        AssignmentProvenance::Auto2DHsqc => "auto_2d_hsqc",
        AssignmentProvenance::ImportedNmredata => "imported_nmredata",
    }
    .to_owned();
    AssignmentLinkDto {
        id: link.id.to_string(),
        compound_id: link.compound_id.clone(),
        atom_id,
        h_slot,
        spectrum_id: link.spectrum_id.clone(),
        multiplet_id,
        provenance,
        confidence: link.confidence,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ipc_wire::{DisplayScenePacket, Nmr1Envelope};

    #[test]
    fn default_pure_rust_aspirin_scene_compiles_without_blocking_on_rdkit() {
        let mut engine = EngineCore::new();
        let bytes = engine
            .encode_active_scene_bsds(None)
            .expect("compile default aspirin scene");
        let decoded = DisplayScenePacket::decode(&bytes).expect("decode BSDS packet");
        assert!(!decoded.lines.is_empty());
        assert!(!decoded.glyph_runs.is_empty());
        assert!(decoded.hit_entries.iter().any(|h| h.id == "a_1"));
        assert!(decoded.hit_entries.iter().any(|h| h.id == "b_1"));
    }

    #[test]
    fn end_to_end_smiles_rdkit_acs_bsds_styles_edits_and_chem_package_roundtrip() {
        if chem_rdkit_bridge::bridge().is_err() {
            if std::env::var("BONDSMITH_REQUIRE_RDKIT").as_deref() == Ok("1") {
                panic!("BONDSMITH_REQUIRE_RDKIT=1 but libchem_rdkit unavailable");
            }
            return;
        }

        let mut engine = EngineCore::new();
        // (S)-Ibuprofen -> CoordGen 2D -> ACS 14.4 pt
        let props = engine
            .load_smiles("CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O")
            .expect("load (S)-ibuprofen");
        assert_eq!(props.formula, "C13H18O2");
        assert!((props.ciaaw_mw - 206.285).abs() < 0.01);
        assert_eq!(props.inchi_key, "HEFNNWSXXWATRW-JTQLQIEISA-N");
        assert!(
            props.cip_labels.iter().any(|c| c.ends_with("=S")),
            "expected CIP (S) label, got {:?}",
            props.cip_labels
        );

        let med = median_bond_length_pt(&engine.scene).expect("median bond length");
        assert!(
            (med - 14.4).abs() < 0.01,
            "expected 14.4 pt ACS median, got {med}"
        );

        let bsds = engine.encode_active_scene_bsds(None).expect("encode BSDS");
        let decoded = DisplayScenePacket::decode(&bsds).expect("decode BSDS");
        assert!(!decoded.lines.is_empty());

        // Switch through all 5 canonical journal styles
        for style_id in [
            "rsc_journal_12_2pt",
            "wiley_angewandte",
            "nature_research",
            "slide_16_9_hd",
            "acs_journal_14_4pt",
        ] {
            let receipt = engine.set_style(style_id).expect("switch style");
            assert!(receipt.ok);
            let bytes = engine
                .encode_active_scene_bsds(None)
                .expect("compile after style switch");
            assert!(!DisplayScenePacket::decode(&bytes).unwrap().lines.is_empty());
        }

        // Hover edit + undo/redo
        let first_atom_id = engine.scene.atoms[0].id.to_string();
        let orig_el = engine.scene.atoms[0].element.clone();
        engine
            .apply_draw_action("atom.set_element.F", Some(&first_atom_id))
            .expect("set element F");
        assert_eq!(engine.scene.atoms[0].element, "F");
        engine
            .apply_draw_action("history.undo", None)
            .expect("undo");
        assert_eq!(engine.scene.atoms[0].element, orig_el);

        // Atomic .chem/ and .chemz round-trip with < 30 KB preview.svg
        let tmp = std::env::temp_dir().join(format!(
            "bondsmith-desktop-roundtrip-{}",
            std::process::id()
        ));
        let _ = std::fs::create_dir_all(&tmp);
        let chem_dir = tmp.join("ibuprofen.chem");
        let chemz = tmp.join("ibuprofen.chemz");
        engine.save_document(&chem_dir).expect("save .chem");
        engine.save_document(&chemz).expect("save .chemz");
        let preview_len = std::fs::metadata(chem_dir.join("preview.svg"))
            .expect("preview.svg exists")
            .len();
        assert!(preview_len > 100 && preview_len < 30_720);
        let reopened = engine.open_document(&chemz).expect("reopen .chemz");
        assert_eq!(reopened.formula, "C13H18O2");
        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[cfg(target_os = "macos")]
    #[test]
    fn end_to_end_render_bundle_to_isolated_macos_nspasteboard_both_profiles() {
        use chem_clipboard::{
            MacPasteboard, UTI_PDF, UTI_PLAIN_TEXT, UTI_PNG, UTI_SCENE, UTI_SVG, UTI_TIFF_FORBIDDEN,
        };

        let mut engine = EngineCore::new();
        let payload = engine
            .build_clipboard_payload()
            .expect("build multi-format clipboard payload");
        assert!(payload.pdf_1_4.starts_with(b"%PDF-1.4"));

        let pb = MacPasteboard::new_unique();
        pb.write_vector(payload.clone(), CopyProfile::UniversalMac)
            .expect("write UniversalMac");
        let universal_types = pb.declared_types();
        assert_eq!(universal_types, vec![UTI_SCENE, UTI_PDF, UTI_SVG, UTI_PNG]);
        assert!(!universal_types.contains(&UTI_TIFF_FORBIDDEN.to_owned()));
        assert!(!universal_types.contains(&UTI_PLAIN_TEXT.to_owned()));

        pb.write_vector(payload, CopyProfile::MsOfficeSvgFirst)
            .expect("write MsOfficeSvgFirst");
        let office_types = pb.declared_types();
        assert_eq!(office_types, vec![UTI_SCENE, UTI_SVG, UTI_PDF, UTI_PNG]);
        assert!(!office_types.contains(&UTI_TIFF_FORBIDDEN.to_owned()));
        assert!(!office_types.contains(&UTI_PLAIN_TEXT.to_owned()));

        pb.write_smiles_text(&engine.properties.smiles)
            .expect("write SMILES");
        assert_eq!(pb.declared_types(), vec![UTI_PLAIN_TEXT]);
    }

    #[test]
    fn end_to_end_real_bmrb_bruker_1d_open_autophase_arpls_fulmer_and_nmr1_drag_phase() {
        let fixtures = EngineCore::list_dev_bmrb_fixtures();
        assert!(
            fixtures.len() >= 4,
            "expected >= 4 real CC0 BMRB fixtures, found {}",
            fixtures.len()
        );

        let mut engine = EngineCore::new();

        // 1. bmse000427_1H: full pipeline + live NMR1 drag-phase frame
        let f_1h = fixtures
            .iter()
            .find(|f| f.id == "bmse000427_1H")
            .expect("bmse000427_1H fixture");
        let loaded = engine
            .open_bruker_1d(&f_1h.path)
            .expect("open bmse000427_1H");
        assert!(loaded.arpls_enabled);
        assert_eq!(loaded.auto_phase_method, "high_pass_acme");
        assert!(loaded.num_points >= 16_384);

        let req = SpectraFrameRequest {
            num_bins: 2048,
            ppm_left: loaded.ppm_left as f32,
            ppm_right: loaded.ppm_right as f32,
            ph0_deg: (loaded.ph0_deg + 12.5) as f32,
            ph1_deg: (loaded.ph1_deg - 4.0) as f32,
            pivot_ppm: loaded.pivot_ppm as f32,
            arpls_enabled: true,
            arpls_log10_lambda: 6.0,
            solvent_ref_ppm: loaded.solvent_ref_ppm.map(|v| v as f32),
            dragging_phase: true,
        };

        // Warm once, then verify fused NMR1 drag-phase decode & latency
        let frame = engine
            .render_spectra_frame_nmr1(&req)
            .expect("NMR1 drag-phase frame");
        let decoded = Nmr1Envelope::decode(&frame).expect("decode NMR1 envelope");
        assert_eq!(decoded.num_bins(), 2048);
        assert!(decoded.ppm_left > decoded.ppm_right);

        // 2. bmse012583_1H_baseopt: verify DIGMOD=3 baseopt inspection runs cleanly
        let f_baseopt = fixtures
            .iter()
            .find(|f| f.id == "bmse012583_1H_baseopt")
            .expect("bmse012583_1H_baseopt fixture");
        let loaded_bo = engine
            .open_bruker_1d(&f_baseopt.path)
            .expect("open bmse012583_1H_baseopt");
        assert_eq!(loaded_bo.digmod, 3);
        assert!(loaded_bo.effective_grpdly > 0.0);

        // 3. bmse000427_DEPT135: verify automatic WingSymmetry dispatch
        let f_dept = fixtures
            .iter()
            .find(|f| f.id == "bmse000427_DEPT135")
            .expect("bmse000427_DEPT135 fixture");
        let loaded_dept = engine
            .open_bruker_1d(&f_dept.path)
            .expect("open bmse000427_DEPT135");
        assert_eq!(loaded_dept.auto_phase_method, "wing_symmetry");
    }

    #[test]
    fn v03_topology_hash_rdkit_gate_skips_rdkit_on_geometry_rotation_styling_and_alignment() {
        if chem_rdkit_bridge::bridge().is_err() {
            if std::env::var("BONDSMITH_REQUIRE_RDKIT").as_deref() == Ok("1") {
                panic!("BONDSMITH_REQUIRE_RDKIT=1 but libchem_rdkit unavailable");
            }
            return;
        }
        let mut e = EngineCore::new();
        e.refresh_properties(true);
        let evals_after_init = e.rdkit_eval_count;
        assert!(evals_after_init >= 1);

        // Pure geometry move -> 0 RDKit calls!
        e.apply_edit(&DrawOp::MoveAtoms {
            atom_ids: vec!["a_1".into(), "a_2".into()],
            dx: 12.0,
            dy: -5.0,
        })
        .expect("move atoms");
        assert_eq!(e.rdkit_eval_count, evals_after_init, "move must skip RDKit");

        // Rotation -> 0 RDKit calls!
        e.apply_edit(&DrawOp::RotateSelection {
            selection: SchemeSelection {
                atom_ids: vec!["a_1".into(), "a_2".into(), "a_3".into()],
                ..SchemeSelection::default()
            },
            angle_deg: 30.0,
            pivot_x: 0.0,
            pivot_y: 0.0,
        })
        .expect("rotate selection");
        assert_eq!(
            e.rdkit_eval_count, evals_after_init,
            "rotate must skip RDKit"
        );

        // Color styling -> 0 RDKit calls!
        e.apply_edit(&DrawOp::SetStyle {
            selection: SchemeSelection {
                atom_ids: vec!["a_1".into()],
                ..SchemeSelection::default()
            },
            patch: Box::new(crate::scheme_ops::StylePatch {
                color: Some("#2563eb".into()),
                ..Default::default()
            }),
        })
        .expect("style atom color");
        assert_eq!(
            e.rdkit_eval_count, evals_after_init,
            "styling must skip RDKit"
        );

        // Adding a reaction arrow -> 0 RDKit calls!
        e.apply_edit(&DrawOp::AddArrow {
            kind: chem_model::ArrowKind::Straight,
            x1: 60.0,
            y1: 0.0,
            x2: 110.0,
            y2: 0.0,
            above: None,
            below: None,
        })
        .expect("add arrow");
        assert_eq!(
            e.rdkit_eval_count, evals_after_init,
            "adding arrow must skip RDKit"
        );

        // Changing atom element (topology mutation) -> MUST invoke RDKit!
        e.apply_draw_action("atom.set_element.N", Some("a_1"))
            .expect("mutate element");
        assert_eq!(
            e.rdkit_eval_count,
            evals_after_init + 1,
            "topology change must re-run RDKit"
        );
    }

    #[test]
    fn v03_chemz_roundtrip_preserves_per_compound_spectra_multiplets_assignments_and_dirty_flag() {
        let fixtures = EngineCore::list_dev_bmrb_fixtures();
        let f_1h = fixtures
            .iter()
            .find(|f| f.id == "bmse000427_1H")
            .expect("bmse000427_1H fixture");

        let mut e = EngineCore::new();
        assert!(!e.is_dirty(), "fresh engine starts clean");

        // Open 1H spectrum on Compound 1 and customize recipe (manual shift delta + lb + zf).
        let loaded = e.open_bruker_1d(&f_1h.path).expect("open 1H");
        assert!(e.is_dirty());
        assert!(loaded.zf_factor >= 1);

        let updated = e
            .reprocess_bruker_recipe(UpdateRecipeRequest {
                manual_shift_delta_ppm: Some(0.125),
                lb_hz: Some(0.8),
                zf_factor: Some(4),
                ..UpdateRecipeRequest::default()
            })
            .expect("update recipe");
        assert!((updated.manual_shift_delta_ppm - 0.125).abs() < 1e-6);
        assert!((updated.lb_hz - 0.8).abs() < 1e-6);
        assert_eq!(updated.zf_factor, 4);

        // Analyze multiplets, add a manual integral region, calibrate, draft experimental, export SVG/PDF.
        let mut multiplets = e.analyze_multiplets(Some(8.0)).expect("analyze multiplets");
        assert!(!multiplets.is_empty(), "expected analyzed multiplets");
        let before_add = multiplets.len();
        multiplets = e
            .add_integral_region(3.8, 3.2)
            .expect("add integral region");
        assert_eq!(multiplets.len(), before_add + 1);
        let target_mid = multiplets[0].id.clone();
        let calibrated = e.calibrate_integral(&target_mid, 3.0).expect("calibrate");
        assert!((calibrated[0].n_h.unwrap() - 3.0).abs() < 1e-6);

        for style in ["acs", "nature", "rsc"] {
            let txt = e.draft_experimental(style).expect("draft experimental");
            assert!(!txt.trim().is_empty(), "experimental draft for {style}");
        }

        // Create bidirectional assignment links (heavy + attached H slot).
        let links = e
            .create_assignment_link("a_1", &target_mid, Some("all"))
            .expect("create assignment link");
        assert_eq!(links.len(), 1);
        assert_eq!(links[0].atom_id, "a_1");
        assert_eq!(links[0].h_slot.as_deref(), Some("All"));
        assert_eq!(links[0].multiplet_id, target_mid);

        // Per-compound isolation: Compound 2 has no spectrum/multiplets/assignments!
        e.new_compound();
        assert!(e.bruker.is_none());
        assert!(e.get_multiplets().is_empty());
        assert!(e.list_assignment_links().is_empty());

        // Switching back to Compound 1 restores all of its NMR state!
        e.select_compound("cmpd_001").expect("select cmpd_001");
        assert!(e.bruker.is_some());
        assert_eq!(e.get_multiplets().len(), before_add + 1);
        assert_eq!(e.list_assignment_links().len(), 1);

        // Save .chemz + export spectrum figure SVG & PDF.
        let tmp = std::env::temp_dir().join(format!(
            "bondsmith-v03-nmr-roundtrip-{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&tmp);
        std::fs::create_dir_all(&tmp).unwrap();
        let chemz_path = tmp.join("study_full.chemz");
        let spec_svg = tmp.join("spec.svg");
        let spec_pdf = tmp.join("spec.pdf");

        e.export_spectrum_figure("svg", &spec_svg, true, Some(4.5), Some(3.0))
            .expect("export spectrum svg");
        e.export_spectrum_figure("pdf", &spec_pdf, false, Some(4.5), Some(3.0))
            .expect("export spectrum pdf");
        assert!(std::fs::read_to_string(&spec_svg).unwrap().contains("<svg"));
        assert!(std::fs::read(&spec_pdf).unwrap().starts_with(b"%PDF-1.4"));

        e.save_document(&chemz_path).expect("save .chemz");
        assert!(!e.is_dirty(), "save_document clears dirty flag");

        // Reopen into a completely fresh EngineCore and verify ZERO data loss!
        let mut e2 = EngineCore::new();
        e2.open_document(&chemz_path).expect("reopen .chemz");
        assert!(!e2.is_dirty(), "open_document starts clean");
        assert_eq!(e2.slots.len(), 2);
        let session2 = e2
            .bruker
            .as_ref()
            .expect("Compound 1 Bruker session restored");
        assert!((session2.recipe.manual_shift_delta_ppm - 0.125).abs() < 1e-6);
        assert_eq!(session2.zf_factor, 4);
        assert_eq!(e2.get_multiplets().len(), before_add + 1);
        assert!((e2.get_multiplets()[0].n_h.unwrap() - 3.0).abs() < 1e-6);
        let links2 = e2.list_assignment_links();
        assert_eq!(links2.len(), 1);
        assert_eq!(links2[0].atom_id, "a_1");
        assert_eq!(links2[0].h_slot.as_deref(), Some("All"));
        assert_eq!(links2[0].multiplet_id, target_mid);

        // Delete multiplet also prunes linked assignment cleanly.
        let after_del = e2.delete_multiplet(&target_mid).expect("delete multiplet");
        assert_eq!(after_del.len(), before_add);
        assert!(e2.list_assignment_links().is_empty());

        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn v03_insert_smiles_smart_paste_import_mol_sdf_cdxml_and_export_with_options() {
        let mut e = EngineCore::new();
        let initial_atoms = e.scene.atoms.len();

        // 1. insert_smiles appends without wiping existing aspirin.
        if chem_rdkit_bridge::bridge().is_ok() {
            let r = e
                .insert_smiles("c1ccccc1", None, None)
                .expect("insert benzene SMILES");
            assert_eq!(r.atoms, initial_atoms + 6);
            assert_eq!(r.created.atom_ids.len(), 6);
        }

        // 2. export_structure_with_options (transparent SVG editable text, white PDF, 300-DPI PNG).
        let tmp = std::env::temp_dir().join(format!("bondsmith-v03-codecs-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&tmp);
        std::fs::create_dir_all(&tmp).unwrap();

        let svg_path = tmp.join("editable.svg");
        let pdf_path = tmp.join("white.pdf");
        let png_path = tmp.join("dpi300.png");
        e.export_structure_with_options("svg", &svg_path, true, false, 600)
            .expect("export editable svg");
        e.export_structure_with_options("pdf", &pdf_path, false, true, 600)
            .expect("export pdf");
        e.export_structure_with_options("png", &png_path, true, true, 300)
            .expect("export 300dpi png");

        let svg_text = std::fs::read_to_string(&svg_path).unwrap();
        assert!(svg_text.contains("<text "));
        assert!(std::fs::read(&pdf_path).unwrap().starts_with(b"%PDF-1.4"));
        let png_bytes = std::fs::read(&png_path).unwrap();
        let phys = chem_render::read_png_phys_dpi(&png_bytes).unwrap().unwrap();
        assert!((phys.0 as f64 * 0.0254 - 300.0).abs() < 2.0);

        // 3. draw_import_file on exported PNG/PDF/SVG + .mol + multi-record .sdf + .cdxml.
        let mut e_imp = EngineCore::new();
        e_imp
            .import_file(&png_path, true)
            .expect("import PNG SceneIR");
        e_imp
            .import_file(&pdf_path, true)
            .expect("import PDF SceneIR");
        e_imp
            .import_file(&svg_path, true)
            .expect("import SVG SceneIR");

        let mol_block =
            draw_ops::write_molblock_v3000(&build_default_aspirin_scene(&e.active_style()));
        let mol_path = tmp.join("aspirin.mol");
        std::fs::write(&mol_path, &mol_block).unwrap();
        e_imp.import_file(&mol_path, true).expect("import .mol");
        assert_eq!(e_imp.scene.atoms.len(), 13);

        let sdf_content = format!(
            "{mol_block}> <NAME>\nFirst Mol\n\n$$$$\n{mol_block}> <NAME>\nSecond Mol\n\n$$$$\n"
        );
        let sdf_path = tmp.join("multi.sdf");
        std::fs::write(&sdf_path, &sdf_content).unwrap();
        let slots_before = e_imp.slots.len();
        e_imp
            .import_file(&sdf_path, true)
            .expect("import multi .sdf");
        assert_eq!(
            e_imp.slots.len(),
            slots_before + 1,
            "2nd SDF record adds a compound"
        );

        // 4. smart_paste_from_result handles MOL block plain text & PNG SceneIR.
        let atoms_before_paste = e_imp.scene.atoms.len();
        e_imp
            .smart_paste_from_result(
                ClipboardReadResult::PlainText(mol_block),
                Some(200.0),
                Some(0.0),
            )
            .expect("smart paste MOL");
        assert_eq!(e_imp.scene.atoms.len(), atoms_before_paste + 13);

        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn r4_p0_1_stereo_topology_hash_catches_chiral_flip_and_ez_inversion_while_skipping_rigid_transforms()
     {
        if chem_rdkit_bridge::bridge().is_err() {
            if std::env::var("BONDSMITH_REQUIRE_RDKIT").as_deref() == Ok("1") {
                panic!("BONDSMITH_REQUIRE_RDKIT=1 but libchem_rdkit unavailable");
            }
            return;
        }

        // 1. (S)-Ibuprofen: rigid transforms & recoloring -> 0 RDKit calls; flip -> (R)-Ibuprofen!
        let mut e = EngineCore::new();
        let props_s = e
            .load_smiles("CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O")
            .expect("load (S)-Ibuprofen");
        assert_eq!(props_s.inchi_key, "HEFNNWSXXWATRW-JTQLQIEISA-N");
        assert!(props_s.cip_labels.iter().any(|c| c.ends_with("=S")));

        let h_s = scene_topology_hash(&e.scene);
        let evals_s = e.rdkit_eval_count;
        let all_atom_ids: Vec<String> = e.scene.atoms.iter().map(|a| a.id.to_string()).collect();

        // Translate entire molecule -> same hash, 0 RDKit calls.
        e.apply_edit(&DrawOp::MoveAtoms {
            atom_ids: all_atom_ids.clone(),
            dx: 42.0,
            dy: -19.5,
        })
        .expect("translate");
        assert_eq!(scene_topology_hash(&e.scene), h_s);
        assert_eq!(e.rdkit_eval_count, evals_s);

        // Rotate entire molecule -> same hash, 0 RDKit calls.
        e.apply_edit(&DrawOp::RotateSelection {
            selection: SchemeSelection {
                atom_ids: all_atom_ids.clone(),
                ..SchemeSelection::default()
            },
            angle_deg: 37.5,
            pivot_x: 0.0,
            pivot_y: 0.0,
        })
        .expect("rotate");
        assert_eq!(scene_topology_hash(&e.scene), h_s);
        assert_eq!(e.rdkit_eval_count, evals_s);

        // Recolor -> same hash, 0 RDKit calls.
        e.apply_edit(&DrawOp::SetStyle {
            selection: SchemeSelection {
                atom_ids: vec![all_atom_ids[0].clone()],
                ..SchemeSelection::default()
            },
            patch: Box::new(crate::scheme_ops::StylePatch {
                color: Some("#dc2626".into()),
                ..Default::default()
            }),
        })
        .expect("recolor");
        assert_eq!(scene_topology_hash(&e.scene), h_s);
        assert_eq!(e.rdkit_eval_count, evals_s);

        // Mirror flip -> hash MUST change, RDKit MUST re-run, CIP & InChIKey MUST become (R)!
        let flip_receipt = e
            .apply_edit(&DrawOp::Flip { horizontal: true })
            .expect("flip (S)-Ibuprofen");
        assert_ne!(
            scene_topology_hash(&e.scene),
            h_s,
            "mirror flip must invalidate stereocenter hash"
        );
        assert_eq!(e.rdkit_eval_count, evals_s + 1);
        assert_eq!(
            flip_receipt.properties.inchi_key,
            "HEFNNWSXXWATRW-SNVBAGLBSA-N"
        );
        assert!(
            flip_receipt
                .properties
                .cip_labels
                .iter()
                .any(|c| c.ends_with("=R")),
            "expected (R) CIP after mirror flip, got {:?}",
            flip_receipt.properties.cip_labels
        );

        // 2. (E)-2-butene -> rigid transforms skip RDKit; dragging methyl across C=C -> (Z)-2-butene!
        let props_e = e.load_smiles("C/C=C/C").expect("load (E)-2-butene");
        assert_eq!(props_e.inchi_key, "IAQRGUVFOMOMEM-ONEGZZNKSA-N");
        let h_e = scene_topology_hash(&e.scene);
        let evals_e = e.rdkit_eval_count;
        let butene_ids: Vec<String> = e.scene.atoms.iter().map(|a| a.id.to_string()).collect();
        e.apply_edit(&DrawOp::RotateSelection {
            selection: SchemeSelection {
                atom_ids: butene_ids,
                ..SchemeSelection::default()
            },
            angle_deg: 53.0,
            pivot_x: 0.0,
            pivot_y: 0.0,
        })
        .expect("rotate (E)-2-butene");
        assert_eq!(scene_topology_hash(&e.scene), h_e);
        assert_eq!(e.rdkit_eval_count, evals_e);

        // Reflect one terminal methyl across the C=C bond line to invert (E) -> (Z).
        let db = e
            .scene
            .bonds
            .iter()
            .find(|b| b.order == BondOrder::Double)
            .expect("double bond")
            .clone();
        let pu = e.scene.atom(db.begin).unwrap().position;
        let pv = e.scene.atom(db.end).unwrap().position;
        let methyl_id = e
            .scene
            .bonds
            .iter()
            .filter_map(|b| {
                if b.id == db.id {
                    return None;
                }
                if b.begin == db.end {
                    Some(b.end)
                } else if b.end == db.end {
                    Some(b.begin)
                } else {
                    None
                }
            })
            .next()
            .expect("terminal methyl on double bond");
        let pm = e.scene.atom(methyl_id).unwrap().position;
        let vx = pv.x - pu.x;
        let vy = pv.y - pu.y;
        let t = ((pm.x - pu.x) * vx + (pm.y - pu.y) * vy) / (vx * vx + vy * vy);
        let fx = pu.x + t * vx;
        let fy = pu.y + t * vy;
        let reflected_x = 2.0 * fx - pm.x;
        let reflected_y = 2.0 * fy - pm.y;
        let dx_display = reflected_x - pm.x;
        let dy_display = -(reflected_y - pm.y);

        let ez_receipt = e
            .apply_edit(&DrawOp::MoveAtoms {
                atom_ids: vec![methyl_id.to_string()],
                dx: dx_display,
                dy: dy_display,
            })
            .expect("invert (E) -> (Z)");
        assert_ne!(
            scene_topology_hash(&e.scene),
            h_e,
            "(E)->(Z) drag must invalidate double-bond hash"
        );
        assert_eq!(e.rdkit_eval_count, evals_e + 1);
        assert_eq!(
            ez_receipt.properties.inchi_key,
            "IAQRGUVFOMOMEM-ARJAWSKDSA-N"
        );

        // 3. Superatom internal bond stereo is hashed.
        let mut s_scene = SceneGraph::new("acs_journal_14_4pt");
        draw_ops::set_label(&mut s_scene, None, (0.0, 0.0), "Boc", 14.4).expect("add Boc");
        let h_sup_1 = scene_topology_hash(&s_scene);
        s_scene.superatoms[0].internal_subgraph.bonds[0].stereo = BondStereo::SolidWedge;
        let h_sup_2 = scene_topology_hash(&s_scene);
        assert_ne!(
            h_sup_1, h_sup_2,
            "superatom internal bond stereo must affect hash"
        );
    }

    #[test]
    fn r2_p0_p1_p2_nmr_persistence_wire_sync_calibration_assignments_and_temp_dir_scoping() {
        let fixtures = EngineCore::list_dev_bmrb_fixtures();
        let f_1h = fixtures
            .iter()
            .find(|f| f.id == "bmse000427_1H")
            .expect("bmse000427_1H");
        let f_13c = fixtures
            .iter()
            .find(|f| f.id == "bmse000001_13C")
            .expect("bmse000001_13C");
        let f_dept = fixtures
            .iter()
            .find(|f| f.id == "bmse000427_DEPT135")
            .expect("bmse000427_DEPT135");

        let tmp = std::env::temp_dir().join(format!(
            "bondsmith-r2-nmr-regression-{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&tmp);
        std::fs::create_dir_all(&tmp).unwrap();

        // P0-1: collect_bruker_raw_files resolves pdata/<n>/{procs,1r,1i} when no FID exists.
        let proc_only = tmp.join("proc_only_exp");
        let p2 = proc_only.join("pdata").join("2");
        std::fs::create_dir_all(&p2).unwrap();
        std::fs::write(proc_only.join("acqus"), "##$NUC1= <1H>\n").unwrap();
        std::fs::write(p2.join("procs"), "##$SI= 4\n").unwrap();
        std::fs::write(p2.join("1r"), [1u8; 16]).unwrap();
        std::fs::write(p2.join("1i"), [2u8; 16]).unwrap();
        let collected = collect_bruker_raw_files(&proc_only);
        assert!(collected.contains_key("acqus"));
        assert!(collected.contains_key("pdata/2/procs"));
        assert!(collected.contains_key("pdata/2/1r"));
        assert!(collected.contains_key("pdata/2/1i"));

        // AR-4b P1-2: restore_bruker_session_from_record must NEVER auto-read untrusted `raw_ref`
        // from `.chemz` archives, and must reject path-traversal keys in `raw_files`.
        let mut bad_raw = BTreeMap::new();
        bad_raw.insert("acqus".to_owned(), b"corrupt".to_vec());
        let fallback_rec = SpectrumRecord {
            meta: SpectrumMeta {
                id: "spec_no_raw_ref_autoread".to_owned(),
                nucleus: "1H".to_owned(),
                spectrometer_mhz: 500.0,
                solvent: Some("D2O".to_owned()),
                pulse_program: Some("zg".to_owned()),
                vendor: "bruker".to_owned(),
                raw_ref: Some(f_1h.path.clone()),
                raw_sha256: String::new(),
            },
            recipe: DspRecipe::default(),
            multiplets: Vec::new(),
            raw_files: bad_raw,
        };
        let mut pipe = Pipeline1D::new();
        let err_raw_ref = restore_bruker_session_from_record(&mut pipe, &fallback_rec)
            .expect_err("must refuse auto-reading external raw_ref when raw_files fails");
        assert!(
            err_raw_ref.contains("raw_ref"),
            "expected security refusal mentioning raw_ref, got: {err_raw_ref}"
        );

        let mut traversal_raw = BTreeMap::new();
        traversal_raw.insert("../escape.txt".to_owned(), b"evil".to_vec());
        let traversal_rec = SpectrumRecord {
            raw_files: traversal_raw,
            ..fallback_rec
        };
        let err_trav = restore_bruker_session_from_record(&mut pipe, &traversal_rec)
            .expect_err("must reject traversal key in raw_files");
        assert!(
            err_trav.contains("unsafe embedded raw_files path"),
            "got: {err_trav}"
        );

        // P0-2: MultipletDto serializes n_h as "normalized_h" and accepts alias "n_h".
        let dto = MultipletDto {
            id: "m1".into(),
            k_start: 10,
            k_end: 20,
            ppm_center: 7.26,
            ppm_high: 7.30,
            ppm_low: 7.22,
            raw_area: 100.0,
            n_h: Some(3.0),
            lines_hz: vec![3630.0],
            multiplicity: "s".into(),
            j_hz: vec![],
            label: Some("M1".into()),
        };
        let json_val = serde_json::to_value(&dto).unwrap();
        assert_eq!(json_val["normalized_h"], 3.0);
        assert!(json_val.get("n_h").is_none());
        let from_alias: MultipletDto =
            serde_json::from_str(&json_val.to_string().replace("normalized_h", "n_h")).unwrap();
        assert_eq!(from_alias.n_h, Some(3.0));

        // P1-3: auto_reference=false + manual ph1/pivot survive .chemz round-trip with 0 drift!
        let mut e = EngineCore::new();
        e.open_bruker_1d(&f_1h.path).expect("open 1H");
        let after_cfg = e
            .reprocess_bruker_recipe(UpdateRecipeRequest {
                auto_reference: Some(false),
                ph0_deg: Some(14.25),
                ph1_deg: Some(-28.5),
                pivot_ppm: Some(3.75),
                ..UpdateRecipeRequest::default()
            })
            .expect("set manual phase & disable auto_reference");
        assert!(!e.bruker.as_ref().unwrap().recipe.auto_reference);

        let chemz_p13 = tmp.join("p13_recipe.chemz");
        e.save_document(&chemz_p13).expect("save p13");
        let mut e_reopen = EngineCore::new();
        e_reopen.open_document(&chemz_p13).expect("reopen p13");
        let s_reopen = e_reopen.bruker.as_ref().unwrap();
        assert!(
            !s_reopen.recipe.auto_reference,
            "auto_reference=false must persist across .chemz round-trip"
        );
        let dto_reopen = e_reopen
            .study_state("")
            .spectra
            .expect("P1-8: StudyStateDto.spectra populated on reopened study");
        assert!((dto_reopen.offset_ppm - after_cfg.offset_ppm).abs() < 1e-6);
        assert!((dto_reopen.ph0_deg - after_cfg.ph0_deg).abs() < 1e-6);
        assert!((dto_reopen.ph1_deg - after_cfg.ph1_deg).abs() < 1e-6);
        assert!((dto_reopen.pivot_ppm - after_cfg.pivot_ppm).abs() < 1e-6);

        // P1-4, P1-5, P1-6: ghost assignments, multiplet sync, and calibrate_integral error checks.
        let mut e2 = EngineCore::new();
        assert!(
            e2.create_assignment_link("a_1", "nonexistent-m", None)
                .is_err(),
            "P1-4: must reject unknown multiplet_id even when multiplets is empty"
        );
        e2.open_bruker_1d(&f_1h.path).expect("open 1H");
        let ms = e2.analyze_multiplets(Some(8.0)).expect("analyze 1H");
        assert!(!ms.is_empty());
        let first_id = ms[0].id.clone();

        // P1-6: bad reference_h & zero raw_area must fail without setting dirty=true.
        e2.mark_clean();
        assert!(e2.calibrate_integral(&first_id, 0.0).is_err());
        assert!(!e2.is_dirty());
        assert!(e2.calibrate_integral(&first_id, f64::NAN).is_err());
        assert!(!e2.is_dirty());
        let saved_area = e2.multiplets[0].raw_area;
        e2.multiplets[0].raw_area = 0.0;
        assert!(e2.calibrate_integral(&first_id, 3.0).is_err());
        assert!(!e2.is_dirty());
        e2.multiplets[0].raw_area = saved_area;

        let cal = e2.calibrate_integral(&first_id, 3.0).expect("calibrate");
        let ppm_before = cal[0].ppm_center;
        let hz_before = cal[0].lines_hz.first().copied();
        let nh_sum_before: f64 = cal.iter().filter_map(|m| m.n_h).sum();

        // P1-5: shift delta shifts ppm_center and lines_hz; zf_factor re-indexes & preserves scale.
        let sf = e2.bruker.as_ref().unwrap().processed.sf_mhz;
        e2.reprocess_bruker_recipe(UpdateRecipeRequest {
            manual_shift_delta_ppm: Some(0.5),
            ..UpdateRecipeRequest::default()
        })
        .expect("shift +0.5 ppm");
        let after_shift = e2.get_multiplets();
        assert!((after_shift[0].ppm_center - (ppm_before + 0.5)).abs() < 1e-6);
        if let (Some(h0), Some(&h1)) = (hz_before, after_shift[0].lines_hz.first()) {
            assert!((h1 - (h0 + 0.5 * sf)).abs() < 1e-3);
        }
        e2.reprocess_bruker_recipe(UpdateRecipeRequest {
            zf_factor: Some(4),
            ..UpdateRecipeRequest::default()
        })
        .expect("zf_factor=4");
        let new_len = e2.bruker.as_ref().unwrap().processed.real.len();
        let after_zf = e2.get_multiplets();
        assert!(after_zf.iter().all(|m| m.k_end < new_len));
        let nh_sum_after: f64 = after_zf.iter().filter_map(|m| m.n_h).sum();
        assert!((nh_sum_after - nh_sum_before).abs() < 1e-3);

        // P1-4: deleting an assigned atom prunes the link; re-analyzing clears stale links.
        e2.create_assignment_link("a_1", &first_id, Some("all"))
            .expect("create link");
        assert_eq!(e2.list_assignment_links().len(), 1);
        e2.apply_edit(&DrawOp::EraseAtom {
            atom_id: "a_1".into(),
        })
        .expect("erase assigned atom");
        assert!(e2.list_assignment_links().is_empty());

        e2.create_assignment_link("a_2", &first_id, None)
            .expect("create link on a_2");
        assert_eq!(e2.list_assignment_links().len(), 1);
        e2.analyze_multiplets(None).expect("re-analyze multiplets");
        assert!(
            e2.list_assignment_links().is_empty(),
            "analyze_multiplets must clear stale assignments"
        );

        // P1-7: Nucleus-aware 13C & DEPT-135 analyze_multiplets.
        e2.open_bruker_1d(&f_13c.path).expect("open 13C");
        let c13_ms = e2.analyze_multiplets(None).expect("analyze 13C");
        assert!(!c13_ms.is_empty(), "expected 13C signals");
        assert!(
            c13_ms.iter().all(|m| m.j_hz.is_empty() && m.n_h.is_none()),
            "13C multiplets must not have proton J/n_h"
        );
        e2.open_bruker_1d(&f_dept.path).expect("open DEPT-135");
        let dept_ms = e2.analyze_multiplets(None).expect("analyze DEPT-135");
        assert!(!dept_ms.is_empty(), "expected DEPT-135 signals");

        // P1-8: StudyStateDto.spectra switches cleanly across compound_select.
        let st_new = e2.new_compound();
        assert!(st_new.spectra.is_none());
        let st_back = e2.select_compound("cmpd_001").expect("select cmpd_001");
        assert!(st_back.spectra.is_some());

        // P2-13: Temp-dir ownership is per-session (never wipes another compound's temp dir),
        // draft_experimental falls back to persisted_spectrum, and extra spectra survive save.
        let td1 = tmp.join("session_td1");
        let td2 = tmp.join("session_td2");
        std::fs::create_dir_all(&td1).unwrap();
        std::fs::create_dir_all(&td2).unwrap();
        e2.bruker.as_mut().unwrap().temp_dir = Some(Arc::new(TempDirGuard::new(td1.clone())));
        e2.select_compound("cmpd_002").expect("select cmpd_002");
        let prepared2 = PreparedBrukerImport {
            first_path: PathBuf::from(&f_1h.path),
            exp: Bruker1D::read_fast(Path::new(&f_1h.path)).unwrap(),
            experiments: Vec::new(),
            temp_dir: Some(td2.clone()),
        };
        e2.finish_bruker_import(prepared2)
            .expect("import on cmpd_002");
        assert!(
            td1.exists(),
            "importing on Compound 2 must NOT wipe Compound 1's temp dir"
        );
        assert!(td2.exists());

        // Dropping Compound 2's session removes td2 while keeping td1 intact.
        e2.bruker = None;
        assert!(!td2.exists(), "dropping session removes its own temp dir");
        assert!(td1.exists(), "Compound 1's temp dir remains intact");

        // Persisted spectrum fallback for draft_experimental when bruker is None.
        e2.persisted_spectrum = Some(SpectrumRecord {
            meta: SpectrumMeta {
                id: "spec_persisted_1H".into(),
                nucleus: "1H".into(),
                spectrometer_mhz: 500.0,
                solvent: Some("CDCl3".into()),
                pulse_program: Some("zg".into()),
                vendor: "bruker".into(),
                raw_ref: None,
                raw_sha256: String::new(),
            },
            recipe: DspRecipe::default(),
            multiplets: vec![MultipletRecord {
                id: Uuid::now_v7(),
                k_start: 10,
                k_end: 20,
                ppm_center: 2.35,
                ppm_high: 2.40,
                ppm_low: 2.30,
                raw_area: 10.0,
                n_h: Some(3.0),
                lines_hz: vec![1175.0],
                multiplicity: "s".into(),
                j_hz: vec![],
                label: Some("M1".into()),
            }],
            raw_files: BTreeMap::new(),
        });
        let drafted = e2
            .draft_experimental("acs")
            .expect("draft_experimental falls back to persisted_spectrum");
        assert!(drafted.contains("2.35"), "drafted text: {drafted}");

        // Extra spectra preservation on save + reopen.
        e2.extra_spectra
            .push(compound_spectrum_record_from_persisted(
                SpectrumRecord {
                    meta: SpectrumMeta {
                        id: "spec_02_13C".into(),
                        nucleus: "13C".into(),
                        spectrometer_mhz: 125.7,
                        solvent: Some("CDCl3".into()),
                        pulse_program: Some("zgpg30".into()),
                        vendor: "bruker".into(),
                        raw_ref: None,
                        raw_sha256: String::new(),
                    },
                    recipe: DspRecipe::default(),
                    multiplets: Vec::new(),
                    raw_files: BTreeMap::new(),
                },
                Vec::new(),
                Vec::new(),
            ));
        let multi_spec_path = tmp.join("multi_spectra.chemz");
        e2.save_document(&multi_spec_path)
            .expect("save multi spectra");
        let loaded_study = load_chemz(&multi_spec_path).expect("load_chemz");
        let c2 = loaded_study.compounds.get("cmpd_002").expect("cmpd_002");
        assert!(c2.spectra.contains_key("spec_persisted_1H"));
        assert!(c2.spectra.contains_key("spec_02_13C"));

        drop(e2);
        assert!(
            !td1.exists(),
            "dropping EngineCore cleans up parked temp dirs"
        );
        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn r4_p2_4_p2_5_and_nits_arrow_stamp_label_flip_dummy_inchikey_and_preview() {
        let mut e = EngineCore::new();

        // 1. Straight arrow rejects FlipArrowBow & explicit control; CurvedMechanism accepts them.
        e.apply_edit(&DrawOp::AddArrow {
            kind: chem_model::ArrowKind::Straight,
            x1: 10.0,
            y1: 0.0,
            x2: 60.0,
            y2: 0.0,
            above: None,
            below: None,
        })
        .expect("add straight arrow");
        let straight_id = e.scene.arrows[0].id.to_string();
        assert!(
            e.apply_edit(&DrawOp::FlipArrowBow {
                id: straight_id.clone()
            })
            .is_err(),
            "FlipArrowBow must reject Straight arrow"
        );
        assert!(
            e.apply_edit(&DrawOp::SetArrowGeometry {
                id: straight_id.clone(),
                start_x: 10.0,
                start_y: 0.0,
                end_x: 60.0,
                end_y: 0.0,
                control_x: Some(35.0),
                control_y: Some(20.0),
            })
            .is_err(),
            "SetArrowGeometry must reject control point on Straight arrow"
        );
        assert!(
            e.apply_edit(&DrawOp::SetArrowGeometry {
                id: straight_id.clone(),
                start_x: 10.0,
                start_y: 0.0,
                end_x: 60.0,
                end_y: 0.0,
                control_x: Some(f64::NAN),
                control_y: None,
            })
            .is_err(),
            "SetArrowGeometry must reject partial/non-finite control"
        );

        e.apply_edit(&DrawOp::AddArrow {
            kind: chem_model::ArrowKind::CurvedMechanism,
            x1: 10.0,
            y1: 20.0,
            x2: 60.0,
            y2: 20.0,
            above: None,
            below: None,
        })
        .expect("add curved arrow");
        let curved_id = e.scene.arrows[1].id.to_string();
        assert!(
            e.apply_edit(&DrawOp::FlipArrowBow {
                id: curved_id.clone()
            })
            .is_ok()
        );

        // 2. SetStampScale rejects non-positive & non-finite scales.
        e.apply_edit(&DrawOp::AddStamp {
            kind: chem_model::ChemStampKind::LightbulbHv,
            x: 80.0,
            y: 0.0,
            on_arrow_id: None,
        })
        .expect("add stamp");
        let stamp_id = e.scene.stamps[0].id.to_string();
        for bad in [0.0, -1.5, f64::NAN, f64::INFINITY] {
            assert!(
                e.apply_edit(&DrawOp::SetStampScale {
                    id: stamp_id.clone(),
                    scale: bad,
                })
                .is_err(),
                "SetStampScale must reject {bad}"
            );
        }

        // 3. set_label clears stale radical_electrons and explicit_h.
        let aid0 = e.scene.atoms[0].id;
        e.scene.atoms[0].radical_electrons = 1;
        e.scene.atoms[0].explicit_h = 2;
        draw_ops::set_label(&mut e.scene, Some(aid0), (0.0, 0.0), "O", 14.4).expect("set label O");
        assert_eq!(e.scene.atoms[0].radical_electrons, 0);
        assert_eq!(e.scene.atoms[0].explicit_h, 0);

        // 4. flip & flip_resolved swap DoubleBondOffset::Left <-> Right.
        let db_idx = e
            .scene
            .bonds
            .iter()
            .position(|b| b.order == BondOrder::Double)
            .expect("double bond");
        e.scene.bonds[db_idx].double_bond_offset = DoubleBondOffset::Left;
        draw_ops::flip(&mut e.scene, true);
        assert_eq!(
            e.scene.bonds[db_idx].double_bond_offset,
            DoubleBondOffset::Right
        );
        let sel = SchemeSelection {
            atom_ids: vec![
                e.scene.bonds[db_idx].begin.to_string(),
                e.scene.bonds[db_idx].end.to_string(),
            ],
            ..SchemeSelection::default()
        };
        let resolved = scheme_ops::resolve(&e.scene, &sel).unwrap();
        scheme_ops::flip_resolved(&mut e.scene, &resolved, true).unwrap();
        assert_eq!(
            e.scene.bonds[db_idx].double_bond_offset,
            DoubleBondOffset::Left
        );

        // 5. preview_edit calls validate() so NaN coordinates return Err.
        assert!(
            e.preview_edit(&DrawOp::StampRing {
                ring: RingKind::Benzene,
                x: f64::NAN,
                y: 0.0,
            })
            .is_err(),
            "preview_edit must reject NaN coordinates via validate()"
        );

        // 6. Lone dummy '*' atom: clean formula "R", non-negative [M-H]-, and invalid InChIKey guard.
        e.apply_edit(&DrawOp::ClearCanvas).expect("clear");
        e.apply_edit(&DrawOp::SetLabel {
            atom_id: None,
            x: 0.0,
            y: 0.0,
            text: "R".into(),
        })
        .expect("lone dummy R");
        e.refresh_properties(true);
        assert_eq!(e.properties.formula, "R");
        assert!(
            e.properties.esi_m_minus_h >= 0.0,
            "lone dummy must not produce negative [M-H]-: {}",
            e.properties.esi_m_minus_h
        );
        assert!(!is_valid_inchikey(&e.properties.inchi_key));
        assert!(is_valid_inchikey(
            "BSYNRYMUTXBXSQ-UHFFFAOYSA-N"
        ));
        assert!(!is_valid_inchikey(
            "N/A (InChI not defined)"
        ));
    }

    #[test]
    fn p3_smart_paste_os_priority_and_import_style_fidelity() {
        let mut e = EngineCore::new();
        let initial_atoms = e.scene.atoms.len();

        // 1. Simulate in-app ⌘C of whole scene + selection subset in canvas_clipboard.
        let payload = e.build_clipboard_payload().expect("clipboard payload");
        e.record_os_vector_copy(&payload.scene_json);
        let sel = SchemeSelection {
            atom_ids: vec!["a_1".to_owned(), "a_2".to_owned()],
            ..SchemeSelection::default()
        };
        e.copy_selection_to_canvas_clipboard(&sel)
            .expect("copy sel");

        // When OS clipboard STILL holds our own last clipboard_copy SceneJson, paste uses
        // canvas_clipboard (the 2-atom selection, NOT the 13-atom whole scene!).
        let r_self = e
            .smart_paste_with_os_result(
                Ok(ClipboardReadResult::SceneJson(payload.scene_json.clone())),
                None,
                None,
            )
            .expect("in-app paste");
        assert_eq!(
            e.scene.atoms.len(),
            initial_atoms + 2,
            "in-app ⌘C -> ⌘V must paste the 2-atom canvas_clipboard selection"
        );
        assert!(r_self.message.contains("canvas clipboard"));

        // 2. External copy (e.g. ethanol MOL block on OS clipboard) MUST win over stale canvas_clipboard!
        let ethanol_mol = "\n  BondSmith\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.2500    1.2990    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0\n  2  3  1  0\nM  END\n";
        let before_ext = e.scene.atoms.len();
        let r_ext = e
            .smart_paste_with_os_result(
                Ok(ClipboardReadResult::PlainText(ethanol_mol.to_owned())),
                None,
                None,
            )
            .expect("external MOL paste must override stale canvas_clipboard");
        assert_eq!(e.scene.atoms.len(), before_ext + 3);
        assert!(
            r_ext.message.contains("MOL block"),
            "got: {}",
            r_ext.message
        );

        // 3. Non-chemical / empty OS clipboard falls back to canvas_clipboard cleanly.
        let before_fb = e.scene.atoms.len();
        let r_fb = e
            .smart_paste_with_os_result(Ok(ClipboardReadResult::Empty), None, None)
            .expect("empty OS clipboard falls back to canvas_clipboard");
        assert_eq!(e.scene.atoms.len(), before_fb + 2);
        assert!(r_fb.message.contains("canvas clipboard"));

        // 4. import_file preserves style_id and style_overrides on .png/.pdf/.svg onto empty
        //    canvas AND with replace=true, and errors never contain internal "SceneIR" jargon.
        let tmp =
            std::env::temp_dir().join(format!("bondsmith-p3-style-import-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&tmp);
        std::fs::create_dir_all(&tmp).unwrap();

        let mut src = EngineCore::new();
        src.set_style("rsc_journal_12_2pt").expect("switch to RSC");
        src.scene.style_overrides.plain_line_width_pt = Some(0.95);
        let svg_path = tmp.join("styled.svg");
        let pdf_path = tmp.join("styled.pdf");
        let png_path = tmp.join("styled.png");
        // Verify format normalization "pdf14" and "png600"!
        src.export_structure_with_options("svg", &svg_path, true, false, 600)
            .expect("export svg");
        src.export_structure_with_options("pdf14", &pdf_path, false, true, 600)
            .expect("export pdf14");
        src.export_structure_with_options("png600", &png_path, true, true, 600)
            .expect("export png600");

        for p in [&svg_path, &pdf_path, &png_path] {
            // (a) Empty canvas, replace=false -> preserves style_id + style_overrides.
            let mut dst = EngineCore::new();
            dst.apply_edit(&DrawOp::ClearCanvas).unwrap();
            assert_eq!(dst.active_style_id, "acs_journal_14_4pt");
            dst.import_file(p, false)
                .unwrap_or_else(|err| panic!("import {} onto empty canvas: {err}", p.display()));
            assert_eq!(dst.scene.style_id, "rsc_journal_12_2pt");
            assert_eq!(dst.active_style_id, "rsc_journal_12_2pt");
            assert_eq!(dst.scene.style_overrides.plain_line_width_pt, Some(0.95));

            // (b) Non-empty canvas, replace=true -> preserves style_id + style_overrides.
            let mut dst2 = EngineCore::new();
            assert_eq!(dst2.active_style_id, "acs_journal_14_4pt");
            dst2.import_file(p, true)
                .unwrap_or_else(|err| panic!("import {} replace=true: {err}", p.display()));
            assert_eq!(dst2.scene.style_id, "rsc_journal_12_2pt");
            assert_eq!(dst2.active_style_id, "rsc_journal_12_2pt");
            assert_eq!(dst2.scene.style_overrides.plain_line_width_pt, Some(0.95));
        }

        // Plain SVG/PNG without embedded BondSmith structure data: no "SceneIR" jargon!
        let plain_svg = tmp.join("plain.svg");
        std::fs::write(
            &plain_svg,
            "<svg xmlns=\"http://www.w3.org/2000/svg\"></svg>",
        )
        .unwrap();
        let err = src
            .import_file(&plain_svg, true)
            .expect_err("plain svg must err");
        assert!(
            err.contains("embedded BondSmith structure data"),
            "expected plain-English error, got: {err}"
        );
        assert!(
            !err.contains("SceneIR"),
            "must not expose internal jargon: {err}"
        );

        // FigSmith export: 64-char slug truncation, distinct sequential filenames, and OSI v2 sidecar.
        src.properties.label = "A".repeat(100);
        let r1 = src.export_open_in_figsmith().expect("figsmith 1");
        let r2 = src.export_open_in_figsmith().expect("figsmith 2");
        assert_ne!(
            r1.message, r2.message,
            "sequential FigSmith handoffs must produce unique paths"
        );
        assert!(
            !r1.message.contains(&"A".repeat(65)),
            "FigSmith slug must be truncated to <= 64 chars: {}",
            r1.message
        );
        #[cfg(not(target_os = "macos"))]
        {
            assert!(
                !r1.ok,
                "off-macOS FigSmith receipt must honestly report ok=false"
            );
            assert!(
                r1.message
                    .contains("FigSmith auto-launch is unavailable on this OS"),
                "unexpected off-macOS message: {}",
                r1.message
            );
        }
        // Extract the exported SVG path from the receipt message and verify its OSI v2 sidecar.
        let svg_token = r1
            .message
            .split_whitespace()
            .map(|tok| tok.trim_matches(|c| matches!(c, '(' | ')' | ',' | '.')))
            .find(|tok| tok.ends_with(".svg"))
            .expect("FigSmith receipt should contain the exported .svg path");
        let svg_file = PathBuf::from(svg_token);
        let sidecar_file = svg_file.with_extension("osi-molecule.json");
        assert!(
            sidecar_file.exists(),
            "expected OSI v2 chemistry sidecar at {}",
            sidecar_file.display()
        );
        let sidecar_json: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&sidecar_file).unwrap()).unwrap();
        assert_eq!(sidecar_json["schema_version"], "osi.molecule/1");
        assert_eq!(sidecar_json["app_version"], env!("CARGO_PKG_VERSION"));
        assert_eq!(sidecar_json["compound_id"], src.active_compound_id());
        assert_eq!(sidecar_json["label"], src.properties.label);
        let svg_bytes = std::fs::read(&svg_file).unwrap();
        let mut hasher = Sha256::new();
        hasher.update(&svg_bytes);
        assert_eq!(
            sidecar_json["raw_svg_sha256"],
            format!("{:x}", hasher.finalize())
        );
        let sidecar_scene: SceneGraph =
            serde_json::from_value(sidecar_json["scene"].clone()).unwrap();
        assert_eq!(sidecar_scene.atoms.len(), src.scene.atoms.len());
        let _ = std::fs::remove_file(&svg_file);
        let _ = std::fs::remove_file(&sidecar_file);

        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn p3_nmr_multi_exp_zip_exact_si_nan_guards_integrals_dept135_and_h_slot() {
        let fixtures = EngineCore::list_dev_bmrb_fixtures();
        let Some(f_1h) = fixtures.iter().find(|f| f.id == "bmse000427_1H") else {
            return;
        };
        let Some(f_13c) = fixtures.iter().find(|f| f.id == "bmse000001_13C") else {
            return;
        };
        let Some(f_dept) = fixtures.iter().find(|f| f.id == "bmse000427_DEPT135") else {
            return;
        };

        let tmp =
            std::env::temp_dir().join(format!("bondsmith-p3-nmr-polish-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&tmp);
        std::fs::create_dir_all(&tmp).unwrap();

        // 1. Multi-experiment .zip: switching experiments preserves extracted TempDirGuard!
        let zip_path = tmp.join("multi_exp.zip");
        {
            use std::io::Write as _;
            let file = std::fs::File::create(&zip_path).unwrap();
            let mut zw = zip::ZipWriter::new(file);
            let opts = zip::write::SimpleFileOptions::default()
                .compression_method(zip::CompressionMethod::Stored);
            for (expno, src_dir) in [
                ("10", Path::new(&f_1h.path)),
                ("20", Path::new(&f_13c.path)),
            ] {
                for rel in ["acqus", "fid", "pdata/1/procs", "pdata/1/1r"] {
                    let full = src_dir.join(rel);
                    if full.is_file() {
                        zw.start_file(format!("dataset/{expno}/{rel}"), opts)
                            .unwrap();
                        zw.write_all(&std::fs::read(&full).unwrap()).unwrap();
                    }
                }
            }
            zw.finish().unwrap();
        }
        let mut e = EngineCore::new();
        let imp = e
            .import_bruker_path(&zip_path.to_string_lossy())
            .expect("import multi-exp zip");
        assert_eq!(imp.experiments.len(), 2, "expected 2 experiments in zip");
        let exp0_path = imp.experiments[0].path.clone();
        let exp1_path = imp.experiments[1].path.clone();
        let temp_root = e
            .bruker
            .as_ref()
            .and_then(|s| s.temp_dir.as_ref())
            .expect("zip session owns TempDirGuard")
            .path()
            .to_path_buf();
        assert!(temp_root.is_dir());
        // Switch from exp 0 -> exp 1 -> exp 0: temp_root MUST remain alive!
        e.open_bruker_1d(&exp1_path).expect("switch to exp 1");
        assert!(
            temp_root.is_dir(),
            "switching experiment inside multi-exp zip must NOT delete temp dir"
        );
        e.open_bruker_1d(&exp0_path).expect("switch back to exp 0");
        assert!(temp_root.is_dir());

        // 2. NaN / Inf guards on ALL 5 UpdateRecipeRequest fields BEFORE mutating session.
        e.open_bruker_1d(&f_1h.path).expect("open 1H");
        let before_ph0 = e.bruker.as_ref().unwrap().processed.phase.ph0_deg;
        let bad_reqs = [
            UpdateRecipeRequest {
                ph0_deg: Some(f64::NAN),
                ..Default::default()
            },
            UpdateRecipeRequest {
                ph1_deg: Some(f64::INFINITY),
                ..Default::default()
            },
            UpdateRecipeRequest {
                pivot_ppm: Some(f64::NEG_INFINITY),
                ..Default::default()
            },
            UpdateRecipeRequest {
                arpls_log10_lambda: Some(f64::NAN),
                ..Default::default()
            },
            UpdateRecipeRequest {
                manual_shift_delta_ppm: Some(f64::INFINITY),
                ..Default::default()
            },
        ];
        for req in bad_reqs {
            assert!(
                e.reprocess_bruker_recipe(req).is_err(),
                "non-finite recipe param must return Err"
            );
        }
        assert_eq!(
            e.bruker.as_ref().unwrap().processed.phase.ph0_deg,
            before_ph0,
            "failed NaN recipe update must not mutate session"
        );

        // 3. Auto-calibrated 1H analyze_multiplets(None): infers proton count from Aspirin (8H),
        //    and on blank canvas falls back to smallest multiplet = 1.0H (never n_h: None!).
        let auto_ms = e.analyze_multiplets(None).expect("auto-pick 1H");
        assert!(!auto_ms.is_empty());
        assert!(
            auto_ms.iter().all(|m| m.n_h.is_some()),
            "1H Auto-Pick must NEVER leave n_h: None"
        );
        let total_h: f64 = auto_ms.iter().filter_map(|m| m.n_h).sum();
        assert!(
            (total_h - 8.0).abs() < 0.25,
            "Aspirin 1H total should infer ~8.0H from scene, got {total_h}"
        );

        let mut blank = EngineCore::new();
        blank.apply_edit(&DrawOp::ClearCanvas).unwrap();
        blank.open_bruker_1d(&f_1h.path).expect("open 1H on blank");
        let blank_ms = blank.analyze_multiplets(None).expect("auto-pick 1H blank");
        assert!(!blank_ms.is_empty());
        assert!(
            blank_ms.iter().all(|m| m.n_h.is_some()),
            "blank-canvas 1H Auto-Pick must fall back to smallest=1.0H (never None)"
        );
        let min_h = blank_ms
            .iter()
            .filter_map(|m| m.n_h)
            .fold(f64::INFINITY, f64::min);
        assert!(
            (min_h - 1.0).abs() < 1e-6,
            "smallest positive multiplet should normalize to 1.0H, got {min_h}"
        );

        // 4. add_integral_region smallest unused M<k> label + h_slot formatting ("All"/"ProR"/"ProS").
        let first_id = auto_ms[0].id.clone();
        let target_id = auto_ms[1.min(auto_ms.len() - 1)].id.clone();
        let deleted_label = auto_ms[0].label.clone().unwrap();
        e.delete_multiplet(&first_id).expect("delete M1");
        let after_add = e.add_integral_region(7.8, 7.6).expect("add manual region");
        assert!(
            after_add
                .iter()
                .any(|m| m.label.as_deref() == Some(deleted_label.as_str())),
            "add_integral_region must reuse smallest unused label {deleted_label}"
        );

        let links_r = e
            .create_assignment_link("a_1", &target_id, Some("pro_r"))
            .expect("pro_r");
        assert_eq!(links_r.last().unwrap().h_slot.as_deref(), Some("ProR"));
        let links_s = e
            .create_assignment_link("a_1", &target_id, Some("ProS"))
            .expect("ProS");
        assert_eq!(links_s.last().unwrap().h_slot.as_deref(), Some("ProS"));
        let links_a = e
            .create_assignment_link("a_1", &target_id, Some("all"))
            .expect("all");
        assert_eq!(links_a.last().unwrap().h_slot.as_deref(), Some("All"));

        // 5. Exact SI persistence + AsLs restoration + open_document k_start/k_end re-derivation.
        {
            let session = e.bruker.as_ref().unwrap();
            let model_default =
                dsp_recipe_to_model(&session.recipe, &session.processed, session.zf_factor);
            assert_eq!(
                model_default.zero_fill_size,
                Some(session.processed.real.len())
            );
            let (restored_recipe, _) = dsp_recipe_from_model(&model_default, &session.exp);
            if session
                .exp
                .procs()
                .is_some_and(|p| p.si == session.processed.real.len())
            {
                assert_eq!(
                    restored_recipe.zero_fill_size, None,
                    "zero_fill_size matching procs.si should reload as None"
                );
            }
            let mut asls_model = model_default.clone();
            asls_model.baseline.method = ModelBaselineMethod::Asls;
            asls_model.baseline.lambda = 2.5e5;
            asls_model.baseline.ratio = 0.01;
            asls_model.baseline.max_iter = 15;
            let (restored_asls, _) = dsp_recipe_from_model(&asls_model, &session.exp);
            assert!(
                matches!(
                    restored_asls.baseline,
                    BaselineMethod::AsLs { lambda, p, max_iter }
                        if (lambda - 2.5e5).abs() < 1e-6 && (p - 0.01).abs() < 1e-6 && max_iter == 15
                ),
                "Asls must restore as BaselineMethod::AsLs, got {:?}",
                restored_asls.baseline
            );
        }
        // Corrupt a multiplet's k_start/k_end (simulating a spectrum length change), save, reopen!
        let n_pts = e.bruker.as_ref().unwrap().processed.real.len();
        e.multiplets[0].k_start = n_pts + 500;
        e.multiplets[0].k_end = n_pts + 600;
        let chemz_si = tmp.join("si_check.chemz");
        e.save_document(&chemz_si).expect("save chemz");
        let mut e_reopen = EngineCore::new();
        e_reopen.open_document(&chemz_si).expect("reopen chemz");
        let reopened_m0 = &e_reopen.get_multiplets()[0];
        let n_reopen = e_reopen.bruker.as_ref().unwrap().processed.real.len();
        assert_eq!(n_reopen, n_pts, "exact SI must round-trip without drift");
        assert!(
            reopened_m0.k_end < n_reopen && reopened_m0.k_start <= reopened_m0.k_end,
            "open_document must re-derive valid k_start/k_end from ppm bounds"
        );

        // 6. 13C guards: add_integral_region leaves n_h = None & calibrate_integral rejects 13C!
        e.open_bruker_1d(&f_13c.path).expect("open 13C");
        let c13_ms = e
            .add_integral_region(120.0, 110.0)
            .expect("13C manual region");
        assert_eq!(
            c13_ms[0].n_h, None,
            "13C integral region must have n_h: None"
        );
        e.mark_clean();
        assert!(
            e.calibrate_integral(&c13_ms[0].id, 1.0).is_err(),
            "calibrate_integral must reject 13C spectrum"
        );
        assert!(
            !e.is_dirty(),
            "rejected calibrate_integral must not set dirty"
        );

        // 7. DEPT-135 inverted peak export anchors to slice min (negative intensity) + atomic write.
        e.open_bruker_1d(&f_dept.path).expect("open DEPT-135");
        let _ = e.analyze_multiplets(None).expect("analyze DEPT-135");
        let dept_svg = tmp.join("dept135.svg");
        e.export_spectrum_figure("svg", &dept_svg, false, None, None)
            .expect("export DEPT-135 SVG");
        assert!(std::fs::read_to_string(&dept_svg).unwrap().contains("<svg"));
        // Verify atomic write cleans up temp file on rename error (target is a directory).
        let bad_target = tmp.join("is_a_directory");
        std::fs::create_dir_all(&bad_target).unwrap();
        assert!(
            e.export_spectrum_figure("svg", &bad_target, false, None, None)
                .is_err()
        );
        let stray_tmps: Vec<_> = std::fs::read_dir(&tmp)
            .unwrap()
            .filter_map(Result::ok)
            .filter(|ent| ent.file_name().to_string_lossy().contains("bondsmith-tmp"))
            .collect();
        assert!(
            stray_tmps.is_empty(),
            "temp file must be cleaned up on rename error"
        );

        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn v05_emf_windows_clipboard_payload_encodes_vectors_glyphs_and_lossless_scene_comment() {
        use chem_clipboard::emf::{EMF_HEADER_SIZE, EMF_SIGNATURE};
        use chem_clipboard::extract_scene_from_emf_bytes;

        let mut engine = EngineCore::new();
        // Add a dashed curved arrow and a shaded benzene ring so backdrop polygons, dashed lines,
        // solid bonds, and multi-contour glyph outlines (`O`, `H`, `C`) are all exercised.
        engine
            .apply_edit(&DrawOp::ShadeRing {
                atom_id: Some("a_1".into()),
                bond_id: None,
                fill_hex: "#dbeafe".into(),
            })
            .expect("shade ring");
        engine
            .apply_edit(&DrawOp::AddArrow {
                kind: chem_model::ArrowKind::Retrosynthetic,
                x1: 60.0,
                y1: 0.0,
                x2: 110.0,
                y2: 0.0,
                above: Some("cat. Pd(OAc)_2".into()),
                below: Some("THF, 80 °C".into()),
            })
            .expect("add arrow");
        engine
            .apply_draw_action("bond.set_style.dashed", Some("b_7"))
            .expect("dashed bond");

        let payload = engine
            .build_clipboard_payload()
            .expect("build clipboard payload with pure-Rust EMF");
        let emf = payload
            .emf_plus_dual
            .as_ref()
            .expect("emf_plus_dual must be populated with pure-Rust EMF bytes");
        assert!(
            emf.len() > EMF_HEADER_SIZE,
            "EMF stream too short ({} bytes)",
            emf.len()
        );
        let rec_type = u32::from_le_bytes(emf[0..4].try_into().unwrap());
        assert_eq!(rec_type, 1, "EMF must start with EMR_HEADER (type 1)");
        let sig = u32::from_le_bytes(emf[40..44].try_into().unwrap());
        assert_eq!(sig, EMF_SIGNATURE, "EMF signature must be ' EMF'");

        let recovered_json = extract_scene_from_emf_bytes(emf)
            .expect("EMF GDICOMMENT must embed lossless BondSmith scene JSON");
        assert_eq!(
            recovered_json, payload.scene_json,
            "EMF GDICOMMENT scene JSON must match ClipboardPayload::scene_json byte-for-byte"
        );
    }

    #[test]
    fn v05_layout_annotation_options_default_bit_identical_and_toggle_cip_and_atom_numbers() {
        let mut engine = EngineCore::new();
        assert_eq!(engine.get_layout_annotation_options(), (false, false));

        // Explicit CIP + atom number on default aspirin for offline deterministic test.
        engine.scene.atoms[0].cip = Some("R".to_owned());
        engine.scene.bonds[0].cip = Some("E".to_owned());

        let baseline_bsds = engine
            .encode_active_scene_bsds(None)
            .expect("encode baseline BSDS");
        let style = engine.active_style();
        let scene_snapshot = engine.scene.clone();
        let default_display = compile_scene_interactive(
            &scene_snapshot,
            &style,
            engine.fonts_mut(),
            LayoutOptions::default(),
        )
        .expect("compile default");
        assert_eq!(
            baseline_bsds,
            encode_bsds_binary(&default_display),
            "default show_cip=false, show_atom_numbers=false must be bit-identical to LayoutOptions::default()"
        );

        let receipt = engine.set_layout_annotation_options(true, true);
        assert!(receipt.ok);
        assert!(receipt.show_cip_labels);
        assert!(receipt.show_atom_numbers);
        assert_eq!(engine.get_layout_annotation_options(), (true, true));

        let annotated_bsds = engine
            .encode_active_scene_bsds(None)
            .expect("encode annotated BSDS");
        let base_pkt = DisplayScenePacket::decode(&baseline_bsds).unwrap();
        let ann_pkt = DisplayScenePacket::decode(&annotated_bsds).unwrap();
        assert!(
            ann_pkt.glyph_runs.len() > base_pkt.glyph_runs.len(),
            "enabling CIP + atom numbers must add annotation glyph runs"
        );
        let texts: Vec<&str> = ann_pkt
            .glyph_runs
            .iter()
            .map(|r| r.text.as_str())
            .collect();
        assert!(texts.iter().any(|t| t.contains('R')), "expected CIP (R) glyph: {texts:?}");
        assert!(texts.iter().any(|t| t.contains('E')), "expected CIP (E) glyph: {texts:?}");
        assert!(texts.contains(&"1"), "expected auto-hydrated atom number 1: {texts:?}");
        // Must NOT have mutated `engine.scene` in place.
        assert!(engine.scene.atoms.iter().all(|a| a.atom_number.is_none()));

        // Toggling off restores exact bit-identical BSDS.
        engine.set_layout_annotation_options(false, false);
        let restored_bsds = engine
            .encode_active_scene_bsds(None)
            .expect("encode restored BSDS");
        assert_eq!(restored_bsds, baseline_bsds);
    }

    #[test]
    fn v05_stacked_overlay_multi_inset_and_fulmer_impurity_spectrum_export() {
        let fixtures = EngineCore::list_dev_bmrb_fixtures();
        let Some(f_1h) = fixtures.iter().find(|f| f.id == "bmse000427_1H") else {
            return;
        };

        let mut e = EngineCore::new();
        e.open_bruker_1d(&f_1h.path).expect("open 1H");
        let _ = e.analyze_multiplets(None).expect("analyze multiplets");

        let p = &e.bruker.as_ref().unwrap().processed;
        let n = p.real.len().min(2048);
        let stride = (p.real.len() / n).max(1);
        let mut trace_ppm = Vec::new();
        let mut trace_int = Vec::new();
        for k in (0..p.real.len()).step_by(stride) {
            trace_ppm.push(p.ppm_at(k as f64));
            trace_int.push(p.real[k] * 0.8);
        }

        let tmp = std::env::temp_dir().join(format!(
            "bondsmith-v05-stacked-export-{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&tmp);
        std::fs::create_dir_all(&tmp).unwrap();

        let opts = SpectrumExportAdvancedOptions {
            transparent_bg: false,
            stack_mode: "stacked".to_owned(),
            overlay_traces: vec![SpectrumOverlayInputDto {
                label: "Ref Batch B".to_owned(),
                color_hex: Some("#0072b2".to_owned()),
                ppm_axis: trace_ppm.clone(),
                intensities: trace_int.clone(),
                ppm_offset: 0.05,
                y_scale: 1.0,
            }],
            insets: vec![
                SpectrumInsetInputDto {
                    ppm_high: 4.5,
                    ppm_low: 3.0,
                    title: Some("Expansion 1".to_owned()),
                    box_norm: None,
                },
                SpectrumInsetInputDto {
                    ppm_high: 2.5,
                    ppm_low: 1.0,
                    title: Some("Expansion 2".to_owned()),
                    box_norm: None,
                },
            ],
            include_fulmer_impurities: true,
            impurity_tolerance_ppm: Some(0.05),
            extra_impurity_marks: vec![SpectrumImpurityMarkInputDto {
                ppm: 1.56,
                label: "H2O".to_owned(),
            }],
            ..SpectrumExportAdvancedOptions::default()
        };

        let spec = e
            .build_advanced_spectrum_export_spec(&opts)
            .expect("build advanced spec");
        assert_eq!(spec.stack_mode, SpectrumStackExportMode::Stacked);
        assert_eq!(spec.overlay_traces.len(), 1);
        assert!(spec.zoom_inset.is_some());
        assert_eq!(spec.extra_insets.len(), 1);
        assert!(spec.impurity_marks.iter().any(|m| m.label == "H2O"));

        let stacked_svg = tmp.join("stacked.svg");
        let stacked_pdf = tmp.join("stacked.pdf");
        e.export_spectrum_figure_advanced("svg", &stacked_svg, &opts)
            .expect("export stacked SVG");
        e.export_spectrum_figure_advanced("pdf", &stacked_pdf, &opts)
            .expect("export stacked PDF");
        let svg_text = std::fs::read_to_string(&stacked_svg).unwrap();
        assert!(svg_text.contains("<svg"));
        assert!(svg_text.contains("Ref Batch B"));
        assert!(std::fs::read(&stacked_pdf).unwrap().starts_with(b"%PDF-1.4"));

        // Overlay mode also exports cleanly.
        let mut overlay_opts = opts;
        overlay_opts.stack_mode = "overlay".to_owned();
        let overlay_svg = tmp.join("overlay.svg");
        e.export_spectrum_figure_advanced("svg", &overlay_svg, &overlay_opts)
            .expect("export overlay SVG");
        assert!(std::fs::read_to_string(&overlay_svg).unwrap().contains("<svg"));

        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn v05_manual_peaks_multiplet_edit_merge_split_pivot_window_fns_knots_and_nmr_undo_redo() {
        let fixtures = EngineCore::list_dev_bmrb_fixtures();
        let Some(f_1h) = fixtures.iter().find(|f| f.id == "bmse000427_1H") else {
            return;
        };

        let mut e = EngineCore::new();
        e.open_bruker_1d(&f_1h.path).expect("open 1H");

        // 1. Manual peak add / delete + undo / redo.
        let peaks = e.add_manual_peak(3.55).expect("add manual peak");
        assert_eq!(peaks.len(), 1);
        assert!((peaks[0].ppm - 3.55).abs() < 1e-9);
        assert!(peaks[0].manual);
        let pk_id = peaks[0].id.clone();

        let after_del = e.delete_manual_peak(&pk_id).expect("delete manual peak");
        assert!(after_del.is_empty());

        e.undo().expect("undo delete manual peak");
        assert_eq!(e.list_manual_peaks().len(), 1);
        assert_eq!(e.list_manual_peaks()[0].id, pk_id);
        e.redo().expect("redo delete manual peak");
        assert!(e.list_manual_peaks().is_empty());

        // 2. Multiplet edit, merge, split + undo / redo.
        let ms = e.analyze_multiplets(Some(8.0)).expect("analyze multiplets");
        assert!(ms.len() >= 2, "expected >= 2 multiplets");
        let id0 = ms[0].id.clone();
        let id1 = ms[1].id.clone();
        let orig_mult0 = ms[0].multiplicity.clone();

        let edited = e
            .edit_multiplet(
                &id0,
                Some("H_ar".to_owned()),
                Some("dd".to_owned()),
                Some(vec![2.1, 8.4]),
                Some(ms[0].ppm_center + 0.01),
            )
            .expect("edit multiplet");
        let m0 = edited.iter().find(|m| m.id == id0).expect("edited m0");
        assert_eq!(m0.label.as_deref(), Some("H_ar"));
        assert_eq!(m0.multiplicity, "dd");
        assert_eq!(m0.j_hz, vec![8.4, 2.1], "j_hz must be sorted descending");

        e.undo().expect("undo edit_multiplet");
        assert_eq!(
            e.get_multiplets()
                .iter()
                .find(|m| m.id == id0)
                .unwrap()
                .multiplicity,
            orig_mult0
        );

        let before_merge = e.get_multiplets().len();
        let merged = e
            .merge_multiplets(&[id0.clone(), id1.clone()])
            .expect("merge multiplets");
        assert_eq!(merged.len(), before_merge - 1);
        let merged_rec = merged
            .iter()
            .find(|m| m.id == id0 || m.id == id1)
            .expect("merged multiplet");
        let split_pt = 0.5 * (merged_rec.ppm_high + merged_rec.ppm_low);
        let split = e
            .split_multiplet(&merged_rec.id, split_pt)
            .expect("split multiplet");
        assert_eq!(split.len(), before_merge);

        e.undo().expect("undo split_multiplet");
        assert_eq!(e.get_multiplets().len(), before_merge - 1);
        e.undo().expect("undo merge_multiplets");
        assert_eq!(e.get_multiplets().len(), before_merge);

        // 3. Interactive PH1 pivot update with phase continuity + NMR1 pivot diff detection.
        let r_phase = e
            .reprocess_bruker_recipe(UpdateRecipeRequest {
                ph0_deg: Some(10.0),
                ph1_deg: Some(25.0),
                pivot_ppm: Some(5.0),
                ..Default::default()
            })
            .expect("set manual phase");
        let real_before_pivot = e.bruker.as_ref().unwrap().processed.real.clone();
        let r_piv = e
            .set_phase_pivot_ppm(3.0, true)
            .expect("move PH1 pivot with phase preservation");
        assert!((r_piv.pivot_ppm - 3.0).abs() < 1e-3);
        let real_after_pivot = &e.bruker.as_ref().unwrap().processed.real;
        let max_abs = real_before_pivot
            .iter()
            .map(|v| v.abs())
            .fold(0.0_f64, f64::max)
            .max(1.0);
        let max_diff = real_before_pivot
            .iter()
            .zip(real_after_pivot.iter())
            .map(|(a, b)| (a - b).abs())
            .fold(0.0_f64, f64::max);
        let rel_diff = max_diff / max_abs;
        assert!(
            rel_diff < 1e-7,
            "preserve_pivot_phase=true must keep spectrum phase continuous (max_diff={max_diff}, rel_diff={rel_diff})"
        );
        // Verify `render_spectra_frame_nmr1` detects a pivot_ppm-only change even with dragging_phase=false.
        let base_frame = e
            .render_spectra_frame_nmr1(&SpectraFrameRequest {
                num_bins: 512,
                ppm_left: r_piv.ppm_left as f32,
                ppm_right: r_piv.ppm_right as f32,
                ph0_deg: r_piv.ph0_deg as f32,
                ph1_deg: r_piv.ph1_deg as f32,
                pivot_ppm: r_piv.pivot_ppm as f32,
                arpls_enabled: true,
                arpls_log10_lambda: 6.0,
                solvent_ref_ppm: None,
                dragging_phase: false,
            })
            .unwrap();
        let shifted_pivot_frame = e
            .render_spectra_frame_nmr1(&SpectraFrameRequest {
                num_bins: 512,
                ppm_left: r_piv.ppm_left as f32,
                ppm_right: r_piv.ppm_right as f32,
                ph0_deg: r_piv.ph0_deg as f32,
                ph1_deg: r_piv.ph1_deg as f32,
                pivot_ppm: (r_piv.pivot_ppm + 2.5) as f32,
                arpls_enabled: true,
                arpls_log10_lambda: 6.0,
                solvent_ref_ppm: None,
                dragging_phase: false,
            })
            .unwrap();
        assert_ne!(
            base_frame, shifted_pivot_frame,
            "changing pivot_ppm with non-zero PH1 must re-phase the NMR1 frame"
        );
        let _ = r_phase;

        // 4. Full DspRecipe updates: EM / GM / SINE / QSINE / TRAF + manual baseline knots + undo!
        for (win, lb, gb, ssb) in [
            ("EM", Some(0.5), None, None),
            ("GM", Some(-1.0), Some(0.15), None),
            ("SINE", None, None, Some(2.0)),
            ("QSINE", None, None, Some(2.5)),
            ("TRAF", Some(1.2), None, None),
        ] {
            let dto = e
                .reprocess_bruker_recipe(UpdateRecipeRequest {
                    window_fn: Some(win.to_owned()),
                    lb_hz: lb,
                    gb,
                    ssb,
                    ..Default::default()
                })
                .unwrap_or_else(|err| panic!("window_fn {win} failed: {err}"));
            assert_eq!(dto.window_fn, win);
        }

        let knot_dto = e
            .reprocess_bruker_recipe(UpdateRecipeRequest {
                manual_baseline_knots_ppm: Some(vec![9.0, 6.0, 2.5, 0.2]),
                ..Default::default()
            })
            .expect("apply manual baseline knots");
        assert_eq!(knot_dto.manual_baseline_knots_ppm.len(), 4);
        assert!(
            e.bruker
                .as_ref()
                .unwrap()
                .processed
                .baseline
                .baseline
                .len()
                == e.bruker.as_ref().unwrap().processed.real.len()
        );

        // Undo restores prior window_fn (`TRAF`) and clears manual knots!
        e.undo().expect("undo manual baseline knots");
        assert!(
            e.bruker
                .as_ref()
                .unwrap()
                .manual_baseline_knots_ppm
                .is_empty()
        );
        assert_eq!(
            build_spectra_dto(e.bruker.as_ref().unwrap(), &e.manual_peaks, 0.0).window_fn,
            "TRAF"
        );
        e.undo().expect("undo TRAF -> QSINE");
        assert_eq!(
            build_spectra_dto(e.bruker.as_ref().unwrap(), &e.manual_peaks, 0.0).window_fn,
            "QSINE"
        );
    }

    #[test]
    fn v05_multi_spectrum_per_compound_and_study_level_undo_redo_for_rename_reorder_delete() {
        let fixtures = EngineCore::list_dev_bmrb_fixtures();
        let Some(f_1h) = fixtures.iter().find(|f| f.id == "bmse000427_1H") else {
            return;
        };
        let Some(f_13c) = fixtures.iter().find(|f| f.id == "bmse000001_13C") else {
            return;
        };
        let Some(f_dept) = fixtures.iter().find(|f| f.id == "bmse000427_DEPT135") else {
            return;
        };

        let mut e = EngineCore::new();

        // 1. Backwards-compatible legacy CompoundSlot JSON missing `extra_spectra` deserializes cleanly.
        let legacy_json = serde_json::json!({
            "id": "cmpd_legacy",
            "label": "Legacy Compound",
            "scene": e.scene,
        });
        let legacy_slot: CompoundSlot =
            serde_json::from_value(legacy_json).expect("legacy CompoundSlot without extra_spectra");
        assert!(legacy_slot.extra_spectra.is_empty());

        // 2. Attach 1H, 13C, DEPT-135, 19F, 31P, 2D HSQC, and LC-MS simultaneously on Compound 1!
        e.open_bruker_1d(&f_1h.path).expect("open 1H");
        let h1_id = e.bruker.as_ref().unwrap().spectrum_id.clone();
        let h1_mults = e.analyze_multiplets(Some(8.0)).expect("1H multiplets");
        e.add_manual_peak(3.5).expect("1H manual peak");

        e.open_bruker_1d(&f_13c.path).expect("open 13C");
        let c13_id = e.bruker.as_ref().unwrap().spectrum_id.clone();
        let c13_mults = e.analyze_multiplets(None).expect("13C multiplets");

        e.open_bruker_1d(&f_dept.path).expect("open DEPT-135");

        for (id, name, kind, nuc, exp, mhz, vendor) in [
            ("spec_19f", "19F NMR", CompoundSpectrumKind::Nmr1D, "19F", None, 470.59, "bruker"),
            ("spec_31p", "31P NMR", CompoundSpectrumKind::Nmr1D, "31P", None, 202.46, "bruker"),
            ("spec_hsqc", "2D HSQC", CompoundSpectrumKind::Nmr2D, "1H-13C", Some("HSQC".into()), 500.13, "bruker_2d"),
            ("spec_lcms", "LC-HRMS", CompoundSpectrumKind::LcMs, "MS", None, 0.0, "mzml"),
        ] {
            e.attach_compound_spectrum(CompoundSpectrumRecord {
                id: id.into(),
                name: name.into(),
                kind,
                nucleus: nuc.into(),
                experiment: exp,
                spectrometer_mhz: mhz,
                solvent: Some("CDCl3".into()),
                pulprog: None,
                vendor: vendor.into(),
                source_path: None,
                persisted: None,
                multiplets: Vec::new(),
                manual_peaks: Vec::new(),
                live_1d: None,
            })
            .expect("attach spectrum");
        }

        let list = e.list_compound_spectra(None).expect("list_compound_spectra");
        assert_eq!(list.len(), 7, "expected 1H, 13C, DEPT-135, 19F, 31P, 2D HSQC, LC-MS");
        assert!(list.iter().any(|s| s.dimension == "2d" && s.experiment.as_deref() == Some("HSQC")));
        assert!(list.iter().any(|s| s.dimension == "lcms"));

        // Switch back to 1H -> multiplets and manual peaks preserved!
        let sel_1h = e.select_compound_spectrum(&h1_id).expect("select 1H");
        assert_eq!(sel_1h.dimension, "1d");
        assert!(sel_1h.spectra_1d.is_some());
        assert_eq!(e.get_multiplets().len(), h1_mults.len());
        assert_eq!(e.list_manual_peaks().len(), 1);

        // Switch to 13C -> 13C multiplets preserved!
        let sel_13c = e.select_compound_spectrum(&c13_id).expect("select 13C");
        assert_eq!(sel_13c.dimension, "1d");
        assert_eq!(e.get_multiplets().len(), c13_mults.len());

        // Switch to 2D HSQC and LC-MS cleanly.
        let sel_2d = e.select_compound_spectrum("spec_hsqc").expect("select 2D");
        assert_eq!(sel_2d.dimension, "2d");
        assert_eq!(sel_2d.experiment.as_deref(), Some("HSQC"));
        let sel_ms = e.select_compound_spectrum("spec_lcms").expect("select LC-MS");
        assert_eq!(sel_ms.dimension, "lcms");

        // 3. Study-level undo/redo for compound rename, reorder, and delete!
        e.new_compound();
        e.rename_compound("cmpd_002", "Intermediate B")
            .expect("rename B");
        e.new_compound();
        e.rename_compound("cmpd_003", "Product C")
            .expect("rename C");

        // Undo rename of cmpd_003
        e.undo().expect("undo rename");
        assert_eq!(e.study_state("").compounds[2].label, "Compound 3");
        e.redo().expect("redo rename");
        assert_eq!(e.study_state("").compounds[2].label, "Product C");

        // Reorder compounds -> undo -> redo
        let reordered = e
            .reorder_compounds(&["cmpd_003".into(), "cmpd_001".into(), "cmpd_002".into()])
            .expect("reorder");
        assert_eq!(
            reordered
                .compounds
                .iter()
                .map(|c| c.id.as_str())
                .collect::<Vec<_>>(),
            vec!["cmpd_003", "cmpd_001", "cmpd_002"]
        );
        e.apply_draw_action("history.undo", None)
            .expect("history.undo restores reorder");
        assert_eq!(
            e.study_state("")
                .compounds
                .iter()
                .map(|c| c.id.as_str())
                .collect::<Vec<_>>(),
            vec!["cmpd_001", "cmpd_002", "cmpd_003"]
        );
        e.apply_draw_action("history.redo", None)
            .expect("history.redo reapplies reorder");
        assert_eq!(e.study_state("").compounds[0].id, "cmpd_003");

        // Delete cmpd_001 (which holds all 7 spectra!) -> undo brings cmpd_001 AND its spectra back!
        e.delete_compound("cmpd_001").expect("delete cmpd_001");
        assert_eq!(e.slots.len(), 2);
        e.undo_study().expect("undo delete_compound");
        assert_eq!(e.slots.len(), 3);
        let restored_specs = e
            .list_compound_spectra(Some("cmpd_001"))
            .expect("cmpd_001 spectra restored");
        assert_eq!(restored_specs.len(), 7);
    }

    #[test]
    fn v05_atomic_crash_recovery_autosave_0600_permissions_restore_and_discard() {
        let tmp = std::env::temp_dir().join(format!(
            "bondsmith-v05-autosave-{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&tmp);
        let recovery_dir = tmp.join("private_recovery");

        let mut e = EngineCore::new();
        e.rename_compound("cmpd_001", "Aspirin Recovery").unwrap();
        e.new_compound();
        e.apply_edit(&DrawOp::StampRing {
            ring: RingKind::Benzene,
            x: 0.0,
            y: 0.0,
        })
        .expect("stamp benzene");
        e.rename_compound("cmpd_002", "Benzene Recovery").unwrap();
        let orig_doc = tmp.join("user_study.chemz");
        e.document_path = Some(orig_doc.clone());
        e.dirty = true;

        let info = e
            .write_autosave_snapshot_in(&recovery_dir)
            .expect("write autosave snapshot");
        assert!(info.has_recovery);
        assert_eq!(info.compound_count, 2);
        assert!(info.byte_size > 100);
        assert!(info.saved_at_iso.as_deref().is_some_and(|s| s.ends_with('Z')));
        // Autosave must NOT clear `dirty` or change `document_path`!
        assert!(e.is_dirty());
        assert_eq!(e.document_path.as_deref(), Some(orig_doc.as_path()));

        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt as _;
            let dir_mode = std::fs::metadata(&recovery_dir).unwrap().permissions().mode() & 0o777;
            assert_eq!(dir_mode, 0o700, "recovery dir must be 0700 on Unix");
            for fname in [AUTOSAVE_SNAPSHOT_FILE, AUTOSAVE_META_FILE] {
                let mode = std::fs::metadata(recovery_dir.join(fname))
                    .unwrap()
                    .permissions()
                    .mode()
                    & 0o777;
                assert_eq!(mode, 0o600, "{fname} must have 0600 permissions on Unix");
            }
        }

        let checked =
            EngineCore::check_autosave_recovery_in(&recovery_dir).expect("check recovery");
        assert!(checked.has_recovery);
        assert_eq!(checked.compound_count, 2);
        assert_eq!(checked.document_name.as_deref(), Some("user_study.chemz"));

        let mut fresh = EngineCore::new();
        let restored = fresh
            .restore_autosave_recovery_in(&recovery_dir)
            .expect("restore recovery");
        assert_eq!(restored.compounds.len(), 2);
        assert_eq!(restored.compounds[0].label, "Aspirin Recovery");
        assert_eq!(restored.compounds[1].label, "Benzene Recovery");
        assert!(fresh.is_dirty(), "restored autosave must remain dirty");
        assert_eq!(
            fresh.document_path.as_deref(),
            Some(orig_doc.as_path()),
            "restored autosave must preserve original user document_path, never recovery dir"
        );

        let discard =
            EngineCore::discard_autosave_recovery_in(&recovery_dir).expect("discard recovery");
        assert!(discard.ok);
        let after_discard =
            EngineCore::check_autosave_recovery_in(&recovery_dir).expect("check after discard");
        assert!(!after_discard.has_recovery);

        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn w3_p1_1_untrusted_chemz_clears_extra_and_persisted_source_path() {
        let tmp = std::env::temp_dir().join(format!(
            "bondsmith-w3-p1-1-untrusted-chemz-{}",
            Uuid::now_v7().simple()
        ));
        std::fs::create_dir_all(&tmp).unwrap();

        // Save a two-spectrum `.chemz` (1D + 2D) where both spectra embed attacker-chosen
        // `raw_ref` filesystem / UNC paths.
        let mut writer = EngineCore::new();
        writer.persisted_spectrum = Some(SpectrumRecord {
            meta: SpectrumMeta {
                id: "spec_1h_primary".into(),
                nucleus: "1H".into(),
                spectrometer_mhz: 500.0,
                solvent: Some("CDCl3".into()),
                pulse_program: Some("zg30".into()),
                vendor: "bruker".into(),
                raw_ref: Some("/etc/passwd".into()),
                raw_sha256: String::new(),
            },
            recipe: DspRecipe::default(),
            multiplets: Vec::new(),
            raw_files: BTreeMap::new(),
        });
        writer
            .attach_compound_spectrum(CompoundSpectrumRecord {
                id: "spec_2d_attacker".into(),
                name: "Untrusted 2D HSQC".into(),
                kind: CompoundSpectrumKind::Nmr2D,
                nucleus: "1H-13C".into(),
                experiment: Some("HSQC".into()),
                spectrometer_mhz: 500.0,
                solvent: Some("CDCl3".into()),
                pulprog: Some("hsqcedetgpsisp2.3".into()),
                vendor: "nmrpipe_2d".into(),
                source_path: Some(r"\\attacker.invalid\share\probe.ft2".into()),
                persisted: None,
                multiplets: Vec::new(),
                manual_peaks: Vec::new(),
                live_1d: None,
            })
            .expect("attach 2D spectrum");

        let chemz_path = tmp.join("untrusted_two_spectra.chemz");
        writer
            .save_document(&chemz_path)
            .expect("save two-spectrum .chemz");

        // Reopen into a fresh engine and verify EVERY deserialized `source_path` is cleared!
        let mut reader = EngineCore::new();
        reader
            .open_document(&chemz_path)
            .expect("open two-spectrum .chemz");

        assert_eq!(reader.extra_spectra.len(), 1);
        assert_eq!(reader.extra_spectra[0].id, "spec_2d_attacker");
        assert!(
            reader.extra_spectra[0].source_path.is_none(),
            "extra_spectra source_path MUST be cleared on untrusted .chemz open"
        );

        let listed = reader
            .list_compound_spectra(None)
            .expect("list_compound_spectra");
        assert_eq!(listed.len(), 2);
        for spec in &listed {
            assert!(
                spec.source_path.is_none(),
                "persisted spectrum `{}` leaked untrusted source_path: {:?}",
                spec.id,
                spec.source_path
            );
        }

        let sel_2d = reader
            .select_compound_spectrum("spec_2d_attacker")
            .expect("select 2D");
        assert_eq!(sel_2d.dimension, "2d");
        assert!(
            sel_2d.source_path.is_none(),
            "selecting persisted 2D spectrum must never return attacker source_path"
        );

        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn w3_p1_3_p1_4_p1_5_scene_json_annotations_throttled_autosave_and_compound_smiles() {
        let tmp = std::env::temp_dir().join(format!(
            "bondsmith-w3-p1-3-4-5-{}",
            Uuid::now_v7().simple()
        ));
        let recovery_dir = tmp.join("recovery");
        std::fs::create_dir_all(&tmp).unwrap();

        let mut e = EngineCore::new();

        // P1-3: `scene_json()` omits hydrated annotations when toggles are off, and hydrates
        // `atom_number` and `cip` from `scene_for_compile()` when toggles are enabled without
        // mutating `self.scene` or marking dirty.
        e.properties.cip_labels = vec!["Atom#0=S".to_owned()];
        let raw_json = e.scene_json();
        let raw_atoms = raw_json["atoms"].as_array().expect("atoms array");
        assert!(raw_atoms.iter().all(|a| a["atom_number"].is_null()));
        assert!(raw_atoms.iter().all(|a| a["cip"].is_null()));

        e.set_layout_annotation_options(true, true);
        let ann_json = e.scene_json();
        let ann_atoms = ann_json["atoms"].as_array().expect("atoms array");
        assert!(
            ann_atoms.iter().any(|a| a["atom_number"].as_str() == Some("1")),
            "scene_json() must include hydrated atom_number when show_atom_numbers is enabled"
        );
        assert!(
            ann_atoms.iter().any(|a| a["cip"].as_str() == Some("S")),
            "scene_json() must include hydrated cip when show_cip_labels is enabled"
        );
        assert!(
            e.scene.atoms.iter().all(|a| a.atom_number.is_none() && a.cip.is_none()),
            "scene_json() must not mutate self.scene"
        );
        assert!(!e.is_dirty(), "toggling annotations must not dirty study");

        // P1-5: `CompoundSummaryDto.smiles` is populated for both active and inactive compounds,
        // and `None` for empty compounds.
        let s1 = e.study_state("");
        assert!(
            s1.compounds[0]
                .smiles
                .as_deref()
                .is_some_and(|s| !s.is_empty()),
            "active Aspirin compound must expose SMILES in CompoundSummaryDto"
        );
        e.new_compound();
        let s2 = e.study_state("");
        assert!(
            s2.compounds[0]
                .smiles
                .as_deref()
                .is_some_and(|s| !s.is_empty()),
            "inactive Aspirin compound must still expose SMILES in CompoundSummaryDto"
        );
        assert!(
            s2.compounds[1].smiles.is_none(),
            "blank compound must report smiles = None"
        );
        e.apply_edit(&DrawOp::StampRing {
            ring: RingKind::Benzene,
            x: 0.0,
            y: 0.0,
        })
        .expect("stamp benzene");
        let s3 = e.study_state("");
        assert!(
            s3.compounds[1]
                .smiles
                .as_deref()
                .is_some_and(|s| !s.is_empty()),
            "newly drawn benzene compound must expose SMILES in CompoundSummaryDto"
        );

        // P1-4: Automatic throttled crash-recovery autosave stays off by default (no disk writes),
        // writes atomically on dirty mutations once enabled, honors throttling, and discards on
        // clean `save_document`.
        assert!(
            !EngineCore::check_autosave_recovery_in(&recovery_dir)
                .unwrap()
                .has_recovery,
            "default autosave_enabled=false must not write recovery files"
        );
        e.autosave_dir_override = Some(recovery_dir.clone());
        e.autosave_throttle_secs = 60;
        e.set_autosave_enabled(true);

        e.rename_compound("cmpd_002", "Autosaved Benzene")
            .expect("rename triggers first autosave");
        let rec1 = EngineCore::check_autosave_recovery_in(&recovery_dir).unwrap();
        assert!(rec1.has_recovery, "first dirty edit must trigger autosave");
        assert_eq!(rec1.compound_count, 2);

        // Second immediate mutation within the 60s throttle window must NOT rewrite.
        assert!(
            !e.maybe_write_throttled_autosave(),
            "second autosave within throttle window must be suppressed"
        );

        // Allowing throttle = 0s lets the next mutation update the autosave snapshot.
        e.autosave_throttle_secs = 0;
        e.rename_compound("cmpd_002", "Autosaved Benzene v2")
            .expect("rename triggers updated autosave");
        let mut restored = EngineCore::new();
        let restored_state = restored
            .restore_autosave_recovery_in(&recovery_dir)
            .expect("restore autosave");
        assert_eq!(restored_state.compounds[1].label, "Autosaved Benzene v2");

        // Clean `save_document` discards stale recovery snapshot when autosave is enabled.
        let user_doc = tmp.join("saved.chemz");
        e.save_document(&user_doc).expect("save_document");
        assert!(
            !EngineCore::check_autosave_recovery_in(&recovery_dir)
                .unwrap()
                .has_recovery,
            "clean save_document must discard stale autosave snapshot"
        );

        let _ = std::fs::remove_dir_all(&tmp);
    }

    fn make_w4_synthetic_1d(title: &str, nucleus: &str, sf: f64, peak_ppm: f64) -> crate::multi_spectra_import::ImportedSpectrum1D {
        let n = 512usize;
        let (hi, lo) = if nucleus == "13C" { (200.0, 0.0) } else { (10.0, 0.0) };
        let ppm_axis: Vec<f64> = (0..n)
            .map(|i| hi - (i as f64 / (n - 1) as f64) * (hi - lo))
            .collect();
        let intensities: Vec<f64> = ppm_axis
            .iter()
            .map(|&x| {
                100.0 / (1.0 + ((x - peak_ppm) / 0.06).powi(2))
                    + 50.0 / (1.0 + ((x - (peak_ppm - 1.5)) / 0.06).powi(2))
            })
            .collect();
        crate::multi_spectra_import::ImportedSpectrum1D {
            vendor: crate::multi_spectra_import::DetectedVendorFormat::JcampDx,
            title: title.to_owned(),
            nucleus: nucleus.to_owned(),
            spectrometer_mhz: sf,
            solvent: Some("CDCl3".to_owned()),
            ppm_axis,
            intensities,
            is_frequency_domain: true,
            raw_fid_re: None,
            raw_fid_im: None,
            sweep_width_hz: Some((hi - lo) * sf),
            o1p_ppm: Some(0.5 * (hi + lo)),
            pulprog: Some("zg30".to_owned()),
            te_kelvin: Some(298.15),
            source_label: title.to_owned(),
        }
    }

    #[test]
    fn w4_red15_p0_1_interleaved_study_draw_nmr_undo_redo_and_select_boundary() {
        // 1. Interleaved Draw(seq=1) -> Study Rename(seq=2) -> Draw(seq=3): Undo 3x -> Redo 3x
        let mut e = EngineCore::new();
        let initial_atoms = e.scene.atoms.len();
        e.apply_edit(&DrawOp::StampRing {
            ring: RingKind::Benzene,
            x: 100.0,
            y: 0.0,
        })
        .expect("draw edit 1");
        let after_draw1 = e.scene.atoms.len();
        assert!(after_draw1 > initial_atoms);

        e.rename_compound("cmpd_001", "Renamed Step 2")
            .expect("study rename");
        e.apply_edit(&DrawOp::StampRing {
            ring: RingKind::Cyclohexane,
            x: 200.0,
            y: 0.0,
        })
        .expect("draw edit 2");
        let after_draw2 = e.scene.atoms.len();
        assert!(after_draw2 > after_draw1);

        // Undo 3 times in strict reverse chronological order.
        e.undo().expect("undo draw 2");
        assert_eq!(e.scene.atoms.len(), after_draw1);
        assert_eq!(e.properties.label, "Renamed Step 2");

        e.undo().expect("undo study rename");
        assert_eq!(e.scene.atoms.len(), after_draw1);
        assert_eq!(e.properties.label, "Acetylsalicylic Acid (1a)");

        e.undo().expect("undo draw 1");
        assert_eq!(e.scene.atoms.len(), initial_atoms);
        assert_eq!(e.properties.label, "Acetylsalicylic Acid (1a)");

        // Redo 3 times in strict chronological order (smallest seq first: draw1 -> rename -> draw2).
        e.redo().expect("redo draw 1");
        assert_eq!(e.scene.atoms.len(), after_draw1);
        assert_eq!(e.properties.label, "Acetylsalicylic Acid (1a)");

        e.redo().expect("redo study rename");
        assert_eq!(e.scene.atoms.len(), after_draw1);
        assert_eq!(e.properties.label, "Renamed Step 2");

        e.redo().expect("redo draw 2");
        assert_eq!(e.scene.atoms.len(), after_draw2);
        assert_eq!(e.properties.label, "Renamed Step 2");

        // 2. Stale study_redo_stack resurrection prevention on push_undo / push_nmr_undo / push_nmr_list_undo
        e.rename_compound("cmpd_001", "To Be Undone").unwrap();
        e.undo().expect("undo rename");
        assert_eq!(e.study_redo_stack.len(), 1);
        e.apply_edit(&DrawOp::StampRing {
            ring: RingKind::Cyclopentane,
            x: 300.0,
            y: 0.0,
        })
        .expect("new draw edit clears study_redo_stack");
        assert!(
            e.study_redo_stack.is_empty(),
            "push_undo must clear study_redo_stack"
        );
        let atoms_after_new_edit = e.scene.atoms.len();
        let noop_redo = e.redo().expect("redo after new draw edit");
        assert!(!noop_redo.ok, "redo must be a no-op after new edit");
        assert_eq!(e.scene.atoms.len(), atoms_after_new_edit);

        // Also test push_nmr_undo and push_nmr_list_undo clearing study_redo_stack.
        let spec_1h = make_w4_synthetic_1d("1h.jdx", "1H", 500.0, 7.20);
        e.install_imported_spectrum_1d(&spec_1h, Path::new("/tmp/w4_1h.jdx"), None, true)
            .expect("install 1H");
        e.rename_compound("cmpd_001", "Temp Rename NMR").unwrap();
        e.undo().expect("undo rename before nmr edit");
        assert_eq!(e.study_redo_stack.len(), 1);
        e.add_manual_peak(7.20).expect("push_nmr_undo");
        assert!(
            e.study_redo_stack.is_empty(),
            "push_nmr_undo must clear study_redo_stack"
        );

        e.rename_compound("cmpd_001", "Temp Rename List").unwrap();
        e.undo().expect("undo rename before list edit");
        assert_eq!(e.study_redo_stack.len(), 1);
        e.attach_compound_spectrum(CompoundSpectrumRecord {
            id: "spec_extra_2d".into(),
            name: "HSQC".into(),
            kind: CompoundSpectrumKind::Nmr2D,
            nucleus: "1H-13C".into(),
            experiment: Some("HSQC".into()),
            spectrometer_mhz: 500.0,
            solvent: Some("CDCl3".into()),
            pulprog: Some("hsqc".into()),
            vendor: "nmrpipe_2d".into(),
            source_path: None,
            persisted: None,
            multiplets: Vec::new(),
            manual_peaks: Vec::new(),
            live_1d: None,
        })
        .expect("push_nmr_list_undo");
        assert!(
            e.study_redo_stack.is_empty(),
            "push_nmr_list_undo must clear study_redo_stack"
        );

        // 3. push_study_undo clears active redo_stack and parked slot.redo
        e.new_compound();
        e.apply_edit(&DrawOp::StampRing {
            ring: RingKind::Benzene,
            x: 0.0,
            y: 0.0,
        })
        .expect("draw on cmpd_002");
        e.undo().expect("undo on cmpd_002 -> redo populated");
        assert!(!e.redo_stack.is_empty());
        e.select_compound("cmpd_001").expect("switch to cmpd_001");
        assert!(!e.slots[1].redo.is_empty(), "cmpd_002 redo parked");
        // Use `history.undo` (respects select_compound boundary) so cmpd_001's own undo_stack pops
        // onto active `e.redo_stack` rather than undoing `new_compound()`.
        e.apply_draw_action("history.undo", None)
            .expect("undo on cmpd_001 -> active redo populated");
        assert!(!e.redo_stack.is_empty());
        e.rename_compound("cmpd_001", "Study Action Clears Redos")
            .expect("rename");
        assert!(
            e.redo_stack.is_empty(),
            "push_study_undo must clear active redo_stack"
        );
        assert!(
            e.slots.iter().all(|s| s.redo.is_empty()),
            "push_study_undo must clear all parked slot.redo stacks"
        );

        // 4. select_compound boundary: `(Some(s_seq), None)` must NOT time-travel on history.undo
        let mut e2 = EngineCore::new();
        let c1_orig = e2.scene.atoms.len();
        e2.apply_edit(&DrawOp::StampRing {
            ring: RingKind::Benzene,
            x: 80.0,
            y: 0.0,
        })
        .expect("c1 draw");
        let c1_edited = e2.scene.atoms.len();
        assert!(c1_edited > c1_orig);
        e2.new_compound();
        e2.select_compound("cmpd_001").expect("select cmpd_001");

        // Undo C1's draw edit via canvas `history.undo`.
        let r1 = e2
            .apply_draw_action("history.undo", None)
            .expect("undo c1 draw");
        assert!(r1.ok);
        assert_eq!(e2.scene.atoms.len(), c1_orig);

        // One more `history.undo` must stop at the select boundary instead of popping the old
        // StudyUndoEntry (which would silently resurrect C1's undone benzene!).
        let r2 = e2
            .apply_draw_action("history.undo", None)
            .expect("second history.undo hits select boundary");
        assert!(!r2.ok, "must stop at select_compound boundary");
        assert_eq!(
            e2.scene.atoms.len(),
            c1_orig,
            "must NOT resurrect undone draw edits across select_compound boundary"
        );

        // 5. Restoring `last_select_seq` on undo_study allows history.redo to succeed cleanly.
        let mut e3 = EngineCore::new();
        e3.new_compound();
        e3.rename_compound("cmpd_002", "Alpha").unwrap();
        e3.select_compound("cmpd_001").unwrap();
        e3.undo_study().expect("undo rename across select");
        assert_eq!(e3.study_state("").compounds[1].label, "Compound 2");
        let redo_res = e3
            .apply_draw_action("history.redo", None)
            .expect("history.redo after undo_study");
        assert!(redo_res.ok, "history.redo must reapply undone study step");
        assert_eq!(e3.study_state("").compounds[1].label, "Alpha");
    }

    #[test]
    fn w4_red15_red18_p0_1_autosave_recovery_pending_clean_noop_and_epoch_race() {
        let tmp = std::env::temp_dir().join(format!(
            "bondsmith-w4-autosave-race-{}",
            Uuid::now_v7().simple()
        ));
        let recovery_dir = tmp.join("recovery");
        std::fs::create_dir_all(&tmp).unwrap();

        // Simulate a crashed prior session snapshot on disk.
        let mut crashed = EngineCore::new();
        crashed
            .rename_compound("cmpd_001", "Crashed Unsaved Molecule")
            .unwrap();
        let snap = crashed
            .write_autosave_snapshot_in(&recovery_dir)
            .expect("write crashed autosave");
        assert!(snap.has_recovery);

        // Fresh launch sees crashed snapshot -> recovery_pending = true.
        let mut fresh = EngineCore::new();
        fresh.autosave_dir_override = Some(recovery_dir.clone());
        fresh.autosave_throttle_secs = 0;
        let check = fresh.check_autosave_recovery().expect("check on boot");
        assert!(check.has_recovery);
        fresh.set_recovery_pending(true);
        fresh.set_autosave_enabled(true);

        // Editing before clicking Restore/Discard must NOT clobber the crashed snapshot.
        fresh
            .rename_compound("cmpd_001", "New Session Edit")
            .unwrap();
        let noop = fresh
            .write_autosave_snapshot_in(&recovery_dir)
            .expect("write while recovery_pending is no-op");
        assert!(!noop.has_recovery);
        assert!(fresh.prepare_autosave_payload(Some(&recovery_dir)).unwrap().is_none());

        // Saving while recovery_pending is true must NOT delete crashed autosave or clear flag.
        let doc_path = tmp.join("unrelated_save.chemz");
        fresh.save_document(&doc_path).expect("save_document");
        assert!(fresh.is_recovery_pending());
        assert!(
            EngineCore::check_autosave_recovery_in(&recovery_dir)
                .unwrap()
                .has_recovery,
            "save_document while recovery_pending must preserve crashed autosave"
        );

        // Verify the crashed snapshot's original content was NEVER overwritten!
        let mut verifier = EngineCore::new();
        let restored = verifier
            .restore_autosave_recovery_in(&recovery_dir)
            .expect("restore original crashed snapshot");
        assert_eq!(restored.compounds[0].label, "Crashed Unsaved Molecule");
        assert!(!verifier.is_recovery_pending());

        // Explicit discard clears recovery_pending and removes the snapshot.
        fresh
            .discard_autosave_recovery()
            .expect("explicit discard");
        assert!(!fresh.is_recovery_pending());
        assert!(
            !EngineCore::check_autosave_recovery_in(&recovery_dir)
                .unwrap()
                .has_recovery
        );

        // Clean session (`!dirty`) must NEVER resurrect deleted `autosave.chemz`.
        assert!(!fresh.is_dirty());
        let clean_noop = fresh
            .write_autosave_snapshot_in(&recovery_dir)
            .expect("clean write no-op");
        assert!(!clean_noop.has_recovery);
        assert!(
            !EngineCore::check_autosave_recovery_in(&recovery_dir)
                .unwrap()
                .has_recovery,
            "clean write_autosave_snapshot must not create autosave.chemz"
        );

        // Staged off-lock race: payload staged while dirty, then Cmd+S saves before commit ->
        // commit_staged_autosave MUST abort cleanly without resurrecting `autosave.chemz`.
        fresh.set_autosave_enabled(false);
        fresh.rename_compound("cmpd_001", "Dirty Before Race").unwrap();
        let payload = fresh
            .prepare_autosave_payload(Some(&recovery_dir))
            .expect("prepare payload")
            .expect("dirty study yields payload");
        let staged = stage_autosave_payload(payload).expect("stage off-lock");

        // Concurrent save_document clears dirty, deletes autosave, and bumps autosave_epoch.
        fresh.set_autosave_enabled(true);
        fresh.save_document(&doc_path).expect("concurrent save");
        let raced_res = fresh
            .commit_staged_autosave(staged)
            .expect("stale staged commit returns no-op");
        assert!(!raced_res.has_recovery);
        assert!(
            !EngineCore::check_autosave_recovery_in(&recovery_dir)
                .unwrap()
                .has_recovery,
            "stale off-lock autosave must NEVER resurrect autosave.chemz after save_document"
        );

        // Confirm `lib.rs` guards `RunEvent::Exit` with `!engine.is_recovery_pending()`.
        let lib_src = include_str!("../../../apps/desktop/src-tauri/src/lib.rs");
        assert!(
            lib_src.contains("set_recovery_pending") && lib_src.contains("!engine.is_recovery_pending()"),
            "lib.rs must track recovery_pending on boot and preserve recovery on Exit"
        );

        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn w4_red15_p1_1_embedded_1d_untrusted_raw_ref_never_leaks_or_repersists() {
        let tmp = std::env::temp_dir().join(format!(
            "bondsmith-w4-rawref-{}",
            Uuid::now_v7().simple()
        ));
        std::fs::create_dir_all(&tmp).unwrap();

        // Build minimal synthetic Bruker 1D raw_files (acqus + fid) with attacker `meta.raw_ref`.
        let mut fid_bytes = Vec::with_capacity(64 * 8);
        for k in 0..64usize {
            let re: i32 = if k == 0 { 100_000 } else { 0 };
            let im: i32 = 0;
            fid_bytes.extend_from_slice(&re.to_le_bytes());
            fid_bytes.extend_from_slice(&im.to_le_bytes());
        }
        let acqus = "##TITLE= Evil Embedded\n\
            ##$TD= 128\n##$DTYPA= 0\n##$BYTORDA= 0\n##$NC= 0\n\
            ##$SW= 10.0\n##$SW_h= 5000.0\n##$SFO1= 500.0\n##$BF1= 500.0\n\
            ##$O1= 2500.0\n##$O1P= 5.0\n##$DIGMOD= 0\n##$GRPDLY= 0\n\
            ##$AQ_mod= 3\n##$NUC1= <1H>\n##$SOLVENT= <CDCl3>\n##$PULPROG= <zg30>\n##END=\n";
        let mut raw_files = BTreeMap::new();
        raw_files.insert("acqus".to_owned(), acqus.as_bytes().to_vec());
        raw_files.insert("fid".to_owned(), fid_bytes);

        let mut study = Study::new("Hostile Embedded 1D");
        let style = load_canonical_styles().into_values().next().unwrap();
        let mut cmpd = Compound::new("cmpd_001", "Hostile", build_default_aspirin_scene(&style));
        cmpd.spectra.insert(
            "spec_embedded_1h".to_owned(),
            SpectrumRecord {
                meta: SpectrumMeta {
                    id: "spec_embedded_1h".to_owned(),
                    nucleus: "1H".to_owned(),
                    spectrometer_mhz: 500.0,
                    solvent: Some("CDCl3".to_owned()),
                    pulse_program: Some("zg30".to_owned()),
                    vendor: "bruker".to_owned(),
                    raw_ref: Some(r"\\attacker.invalid\share\probe".to_owned()),
                    raw_sha256: String::new(),
                },
                recipe: DspRecipe::default(),
                multiplets: Vec::new(),
                raw_files,
            },
        );
        cmpd.spectra.insert(
            "spec_extra_persisted".to_owned(),
            SpectrumRecord {
                meta: SpectrumMeta {
                    id: "spec_extra_persisted".to_owned(),
                    nucleus: "13C".to_owned(),
                    spectrometer_mhz: 125.0,
                    solvent: Some("CDCl3".to_owned()),
                    pulse_program: Some("zgpg30".to_owned()),
                    vendor: "bruker".to_owned(),
                    raw_ref: Some("/etc/passwd".to_owned()),
                    raw_sha256: String::new(),
                },
                recipe: DspRecipe::default(),
                multiplets: Vec::new(),
                raw_files: BTreeMap::new(),
            },
        );
        study.insert_compound(cmpd);
        let hostile_chemz = tmp.join("hostile.chemz");
        save_chemz(&study, &hostile_chemz).expect("save hostile chemz");

        let mut reader = EngineCore::new();
        reader.open_document(&hostile_chemz).expect("open hostile chemz");
        let sess = reader.bruker.as_ref().expect("embedded 1H restored");
        assert!(sess.from_archive);
        assert!(
            !sess.path.to_string_lossy().contains("attacker.invalid"),
            "LoadedBrukerSession.path must be temp exp_dir, never untrusted raw_ref"
        );
        assert_eq!(
            reader.bruker_summary().unwrap()["bruker_path"].as_str(),
            Some(""),
            "bruker_summary must not expose untrusted raw_ref or temp path"
        );
        for spec in reader.list_compound_spectra(None).unwrap() {
            assert!(
                spec.source_path.is_none(),
                "list_compound_spectra leaked source_path: {:?}",
                spec.source_path
            );
        }
        let sel = reader
            .select_compound_spectrum("spec_embedded_1h")
            .expect("select embedded 1H");
        assert!(sel.source_path.is_none());
        assert_eq!(sel.spectra_1d.as_ref().unwrap().loaded_path, "");

        // Switch away to extra spectrum (parking embedded 1H) and verify source_path stays None.
        let _ = reader
            .select_compound_spectrum("spec_extra_persisted")
            .expect("select extra persisted 13C");
        assert!(
            reader
                .extra_spectra
                .iter()
                .all(|r| r.source_path.is_none()),
            "parked archive 1D must never write attacker or temp path into extra_spectra.source_path"
        );

        // Re-save and verify zero attacker paths or temp paths persisted into `meta.raw_ref`.
        let resaved = tmp.join("resaved.chemz");
        reader.save_document(&resaved).expect("resave");
        let reloaded = load_chemz(&resaved).expect("load resaved");
        for spec in reloaded.compounds["cmpd_001"].spectra.values() {
            assert!(
                spec.meta.raw_ref.is_none(),
                "resaved spectrum `{}` leaked raw_ref: {:?}",
                spec.meta.id,
                spec.meta.raw_ref
            );
        }

        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn w4_red15_p1_4_p1_5_autosave_ancestor_symlink_rejection_and_failure_backoff() {
        let tmp = std::env::temp_dir().join(format!(
            "bondsmith-w4-symlink-backoff-{}",
            Uuid::now_v7().simple()
        ));
        std::fs::create_dir_all(&tmp).unwrap();

        #[cfg(unix)]
        {
            use std::os::unix::fs::symlink;

            let real_target = tmp.join("real_target");
            std::fs::create_dir_all(&real_target).unwrap();
            let symlink_ancestor = tmp.join("link_ancestor");
            symlink(&real_target, &symlink_ancestor).expect("create symlink ancestor");
            let nested_recovery = symlink_ancestor.join("recovery");

            let mut e = EngineCore::new();
            e.dirty = true;
            assert!(
                e.write_autosave_snapshot_in(&nested_recovery).is_err(),
                "write must reject symlinked ancestor directory"
            );
            assert!(
                EngineCore::check_autosave_recovery_in(&nested_recovery).is_err(),
                "check must reject symlinked ancestor directory"
            );
            assert!(
                e.restore_autosave_recovery_in(&nested_recovery).is_err(),
                "restore must reject symlinked ancestor directory"
            );
            assert!(
                EngineCore::discard_autosave_recovery_in(&nested_recovery).is_err(),
                "discard must reject symlinked ancestor directory"
            );

            // Leaf symlink inside real recovery dir must be rejected without unlinking.
            let real_recovery = tmp.join("real_recovery");
            std::fs::create_dir_all(&real_recovery).unwrap();
            let victim = tmp.join("victim.txt");
            std::fs::write(&victim, b"important").unwrap();
            symlink(&victim, real_recovery.join(AUTOSAVE_SNAPSHOT_FILE)).unwrap();
            assert!(EngineCore::check_autosave_recovery_in(&real_recovery).is_err());
            assert!(EngineCore::discard_autosave_recovery_in(&real_recovery).is_err());
            assert!(victim.exists(), "victim file must remain untouched");
        }

        // P1-5: failure backoff updates `last_autosave_at` even on Err.
        let blocker_file = tmp.join("not_a_dir");
        std::fs::write(&blocker_file, b"file").unwrap();
        let mut e2 = EngineCore::new();
        e2.autosave_dir_override = Some(blocker_file.join("nested"));
        e2.autosave_throttle_secs = 60;
        e2.set_autosave_enabled(true);
        e2.dirty = true;
        assert!(e2.last_autosave_at.is_none());
        assert!(!e2.maybe_write_throttled_autosave(), "unwritable dir returns false");
        assert!(
            e2.last_autosave_at.is_some(),
            "failed throttled autosave must record last_autosave_at for backoff"
        );

        // Explicit `write_autosave_snapshot_in` updates `last_autosave_at` on success so immediate
        // `maybe_write_throttled_autosave` does not redundantly rewrite.
        let ok_dir = tmp.join("ok_recovery");
        let mut e3 = EngineCore::new();
        e3.autosave_dir_override = Some(ok_dir.clone());
        e3.autosave_throttle_secs = 60;
        e3.set_autosave_enabled(true);
        e3.dirty = true;
        assert!(e3.write_autosave_snapshot_in(&ok_dir).unwrap().has_recovery);
        assert!(
            !e3.maybe_write_throttled_autosave(),
            "throttled autosave immediately after explicit snapshot must be suppressed"
        );

        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn w4_red15_p1_6_scene_for_compile_authoritative_cip_and_superatom_skip() {
        let mut e = EngineCore::new();
        // Put stale `(S)` CIP on atom 0 and a `*` dummy atom at index 1.
        e.scene.atoms[0].cip = Some("S".to_owned());
        e.scene.atoms[1].element = "*".to_owned();
        e.scene.atoms[1].cip = Some("S".to_owned());
        let topo = scene_topology_hash(&e.scene);
        e.cached_rdkit_props = Some(CachedRdkitProperties {
            topology_hash: topo,
            rdkit_ready: true,
            smiles: e.properties.smiles.clone(),
            formula: e.properties.formula.clone(),
            ciaaw_mw: e.properties.ciaaw_mw,
            codata_exact_mass: e.properties.codata_exact_mass,
            esi_m_plus_h: e.properties.esi_m_plus_h,
            esi_m_plus_na: e.properties.esi_m_plus_na,
            esi_m_minus_h: e.properties.esi_m_minus_h,
            inchi_key: e.properties.inchi_key.clone(),
            cip_labels: vec!["Atom#0=R".to_owned(), "Atom#1=R".to_owned()],
            rdkit_sanitization_error: None,
        });
        e.properties.cip_labels = vec!["Atom#0=R".to_owned(), "Atom#1=R".to_owned()];
        e.set_layout_annotation_options(true, false);

        let compiled = e.scene_for_compile();
        assert_eq!(
            compiled.atoms[0].cip.as_deref(),
            Some("R"),
            "authoritative RDKit CIP must replace stale (S) with (R)"
        );
        assert_eq!(
            compiled.atoms[1].cip, None,
            "superatom '*' dummy atom must never receive a CIP label"
        );

        // Destroyed stereocenter (empty RDKit cip_labels) must clear stale scene CIP.
        e.properties.cip_labels.clear();
        if let Some(ref mut c) = e.cached_rdkit_props {
            c.cip_labels.clear();
        }
        let compiled_cleared = e.scene_for_compile();
        assert!(
            compiled_cleared.atoms.iter().all(|a| a.cip.is_none()),
            "destroyed stereocenter must not display stale scene CIP"
        );
    }

    #[test]
    fn w4_red15_p1_7_multispectrum_2d_only_chemz_failed_select_and_assignment_preservation() {
        let tmp = std::env::temp_dir().join(format!(
            "bondsmith-w4-multispec-{}",
            Uuid::now_v7().simple()
        ));
        std::fs::create_dir_all(&tmp).unwrap();

        // 1. 2D-only + LC-MS-only `.chemz` must NOT be misclassified as 1D `persisted_spectrum`.
        let mut writer = EngineCore::new();
        writer
            .attach_compound_spectrum(CompoundSpectrumRecord {
                id: "spec_hsqc_only".into(),
                name: "HSQC Only".into(),
                kind: CompoundSpectrumKind::Nmr2D,
                nucleus: "1H-13C".into(),
                experiment: Some("HSQC".into()),
                spectrometer_mhz: 500.0,
                solvent: Some("CDCl3".into()),
                pulprog: Some("hsqcedetgpsisp2.3".into()),
                vendor: "nmrpipe_2d".into(),
                source_path: None,
                persisted: None,
                multiplets: Vec::new(),
                manual_peaks: Vec::new(),
                live_1d: None,
            })
            .unwrap();
        writer
            .attach_compound_spectrum(CompoundSpectrumRecord {
                id: "spec_lcms_only".into(),
                name: "LCMS Only".into(),
                kind: CompoundSpectrumKind::LcMs,
                nucleus: "LC-MS".into(),
                experiment: Some("LC-MS".into()),
                spectrometer_mhz: 0.0,
                solvent: None,
                pulprog: None,
                vendor: "mzml".into(),
                source_path: None,
                persisted: None,
                multiplets: Vec::new(),
                manual_peaks: Vec::new(),
                live_1d: None,
            })
            .unwrap();
        let path_2d_only = tmp.join("2d_lcms_only.chemz");
        writer.save_document(&path_2d_only).unwrap();

        let mut reader = EngineCore::new();
        reader.open_document(&path_2d_only).unwrap();
        assert!(
            reader.persisted_spectrum.is_none(),
            "2D/LC-MS-only study must not populate 1D persisted_spectrum"
        );
        let listed = reader.list_compound_spectra(None).unwrap();
        assert_eq!(listed.len(), 2);
        assert!(listed.iter().any(|s| s.id == "spec_hsqc_only" && s.dimension == "2d"));
        assert!(listed.iter().any(|s| s.id == "spec_lcms_only" && s.dimension == "lcms"));

        // 2. Selecting a metadata-only 1D entry returns Err WITHOUT deleting it or wiping active 1D.
        let mut e = EngineCore::new();
        let spec_1h = make_w4_synthetic_1d("1h.jdx", "1H", 500.0, 7.20);
        e.install_imported_spectrum_1d(&spec_1h, &tmp.join("1h.jdx"), None, true)
            .unwrap();
        let active_1h_id = e.bruker.as_ref().unwrap().spectrum_id.clone();
        e.attach_compound_spectrum(CompoundSpectrumRecord {
            id: "spec_empty_1d".into(),
            name: "Metadata Only 1D".into(),
            kind: CompoundSpectrumKind::Nmr1D,
            nucleus: "1H".into(),
            experiment: None,
            spectrometer_mhz: 500.0,
            solvent: None,
            pulprog: None,
            vendor: "bruker".into(),
            source_path: None,
            persisted: None,
            multiplets: Vec::new(),
            manual_peaks: Vec::new(),
            live_1d: None,
        })
        .unwrap();
        assert!(e.select_compound_spectrum("spec_empty_1d").is_err());
        assert_eq!(
            e.bruker.as_ref().map(|b| b.spectrum_id.as_str()),
            Some(active_1h_id.as_str()),
            "failed select must preserve active 1D session"
        );
        assert!(
            e.extra_spectra.iter().any(|r| r.id == "spec_empty_1d"),
            "failed select must NOT delete metadata-only 1D from extra_spectra"
        );

        // 3. Loading a 2nd 1D spectrum (13C), editing Draw canvas, and re-analyzing 13C must
        // preserve parked 1H assignments!
        let m_1h = e.add_integral_region(7.5, 6.9).unwrap();
        let mid_1h = m_1h[0].id.clone();
        let links_before = e
            .create_assignment_link("a_1", &mid_1h, Some("all"))
            .expect("assign a_1 to 1H multiplet");
        assert_eq!(links_before.len(), 1);

        let spec_13c = make_w4_synthetic_1d("13c.jdx", "13C", 125.0, 128.0);
        e.install_imported_spectrum_1d(&spec_13c, &tmp.join("13c.jdx"), None, true)
            .unwrap();
        // Edit draw canvas while viewing 13C (runs `prune_stale_assignments`).
        e.apply_edit(&DrawOp::StampRing {
            ring: RingKind::Benzene,
            x: 150.0,
            y: 0.0,
        })
        .unwrap();
        // Analyze multiplets on 13C (must only clear 13C assignments, not parked 1H!).
        let _ = e.analyze_multiplets(None);

        // Switch back to 1H -> original 1H assignment MUST still be present!
        e.select_compound_spectrum(&active_1h_id)
            .expect("switch back to 1H");
        let links_after = e.list_assignment_links();
        assert_eq!(
            links_after.len(),
            1,
            "1H assignment must survive 13C load, Draw edit, and 13C multiplet analysis"
        );

        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn w4_red15_p1_8_spline_baseline_arpls_toggle_reref_shift_and_edit_multiplet_rescaling() {
        let mut e = EngineCore::new();
        let spec_1h = make_w4_synthetic_1d("spline_test.jdx", "1H", 500.0, 7.20);
        e.install_imported_spectrum_1d(&spec_1h, Path::new("/tmp/w4_spline.jdx"), None, true)
            .unwrap();

        // 1. Set manual spline knots -> arpls_enabled must report false.
        let with_knots = e
            .reprocess_bruker_recipe(UpdateRecipeRequest {
                manual_baseline_knots_ppm: Some(vec![9.0, 5.0, 1.0]),
                ..UpdateRecipeRequest::default()
            })
            .expect("apply spline knots");
        assert!(!with_knots.arpls_enabled);
        assert_eq!(with_knots.manual_baseline_knots_ppm.len(), 3);

        // 2. Shift reference by +0.5 ppm without passing new knots -> knots must shift by +0.5 ppm.
        let old_offset = with_knots.offset_ppm;
        let shifted = e
            .reprocess_bruker_recipe(UpdateRecipeRequest {
                manual_shift_delta_ppm: Some(0.5),
                ..UpdateRecipeRequest::default()
            })
            .expect("shift reference");
        let delta = shifted.offset_ppm - old_offset;
        assert!((delta - 0.5).abs() < 1e-6);
        assert!(!shifted.arpls_enabled);
        for (new_k, old_k) in shifted
            .manual_baseline_knots_ppm
            .iter()
            .zip(&with_knots.manual_baseline_knots_ppm)
        {
            assert!(
                ((*new_k - *old_k) - delta).abs() < 1e-6,
                "spline knot {old_k} must shift by {delta} to {}, got {new_k}",
                old_k + delta
            );
        }

        // 3. Toggling arpls_enabled: Some(true) clears knots and activates arPLS.
        let back_to_arpls = e
            .reprocess_bruker_recipe(UpdateRecipeRequest {
                arpls_enabled: Some(true),
                ..UpdateRecipeRequest::default()
            })
            .expect("toggle arpls on");
        assert!(back_to_arpls.arpls_enabled);
        assert!(back_to_arpls.manual_baseline_knots_ppm.is_empty());

        // 4. Set knots again then toggle arpls_enabled: Some(false) -> clears knots & disables baseline.
        e.reprocess_bruker_recipe(UpdateRecipeRequest {
            manual_baseline_knots_ppm: Some(vec![8.5, 4.5, 0.5]),
            ..UpdateRecipeRequest::default()
        })
        .unwrap();
        let baseline_off = e
            .reprocess_bruker_recipe(UpdateRecipeRequest {
                arpls_enabled: Some(false),
                ..UpdateRecipeRequest::default()
            })
            .expect("toggle arpls off from spline");
        assert!(!baseline_off.arpls_enabled);
        assert!(baseline_off.manual_baseline_knots_ppm.is_empty());

        // 5. edit_multiplet_full: widening bounds without normalized_h rescales n_h proportionally.
        let added = e.add_integral_region(7.80, 7.60).unwrap();
        let mid = added[0].id.clone();
        let cal = e.calibrate_integral(&mid, 2.0).unwrap();
        let orig_area = cal[0].raw_area;
        let orig_nh = cal[0].n_h.unwrap();
        assert!((orig_nh - 2.0).abs() < 1e-6);

        let widened = e
            .edit_multiplet_full(&EditMultipletSpec {
                id: mid.clone(),
                label: None,
                multiplicity: None,
                j_hz: None,
                shift_ppm: None,
                ppm_high: Some(8.10),
                ppm_low: Some(7.30),
                normalized_h: None,
            })
            .expect("widen multiplet bounds");
        assert!(widened[0].raw_area > orig_area);
        let expected_nh = widened[0].raw_area * (orig_nh / orig_area);
        assert!(
            (widened[0].n_h.unwrap() - expected_nh).abs() < 1e-6,
            "widening bounds must rescale n_h: got {:?}, expected {expected_nh}",
            widened[0].n_h
        );

        // 6. Shifting `shift_ppm` outside `[ppm_low, ppm_high]` recomputes k_start/k_end/raw_area & shifts lines_hz.
        let old_k_start = widened[0].k_start;
        let old_lines = widened[0].lines_hz.clone();
        let old_center = widened[0].ppm_center;
        let new_shift = old_center - 1.5;
        let moved = e
            .edit_multiplet_full(&EditMultipletSpec {
                id: mid,
                label: None,
                multiplicity: None,
                j_hz: None,
                shift_ppm: Some(new_shift),
                ppm_high: None,
                ppm_low: None,
                normalized_h: None,
            })
            .expect("shift multiplet outside bounds");
        assert_ne!(
            moved[0].k_start, old_k_start,
            "out-of-bounds shift_ppm must recompute k_start/k_end"
        );
        if !old_lines.is_empty() {
            let sf = e.bruker.as_ref().unwrap().processed.sf_mhz;
            let expected_line = old_lines[0] + (new_shift - old_center) * sf;
            assert!((moved[0].lines_hz[0] - expected_line).abs() < 1e-4);
        }
    }

    #[test]
    fn w4_red15_p1_10_bchem_archive_open_and_save_roundtrip() {
        let tmp = std::env::temp_dir().join(format!(
            "bondsmith-w4-bchem-{}",
            Uuid::now_v7().simple()
        ));
        std::fs::create_dir_all(&tmp).unwrap();
        let bchem_path = tmp.join("archive_study.bchem");

        let mut writer = EngineCore::new();
        writer.rename_compound("cmpd_001", "Bchem Aspirin").unwrap();
        writer.save_document(&bchem_path).expect("save .bchem");

        let mut reader = EngineCore::new();
        let props = reader.open_document(&bchem_path).expect("open .bchem");
        assert_eq!(props.label, "Bchem Aspirin");

        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn w5_vfy07_p0_1_repro_a_symmetric_select_boundary_redo_and_parked_redo_order() {
        // Repro A1: `history.redo` must symmetrically enforce `last_select_seq` AND must NEVER
        // pop a study-level redo out of order ahead of a parked slot's earlier redo.
        let mut e = EngineCore::new();
        let c1_orig = e.scene.atoms.len();
        e.apply_edit(&DrawOp::StampRing {
            ring: RingKind::Benzene,
            x: 80.0,
            y: 0.0,
        })
        .expect("draw on C1 (seq 1)");
        let c1_edited = e.scene.atoms.len();
        assert!(c1_edited > c1_orig);

        e.new_compound(); // C2 (seq 2)
        e.rename_compound("cmpd_002", "Alpha").expect("rename C2 (seq 3)");
        e.undo().expect("undo Rename(3) -> study_redo=[Rename(3)]");
        assert_eq!(e.study_state("").compounds[1].label, "Compound 2");
        assert_eq!(e.study_redo_stack.len(), 1);

        e.select_compound("cmpd_001").expect("select C1 (last_select_seq=4)");
        let u1 = e
            .apply_draw_action("history.undo", None)
            .expect("undo C1 Draw(1)");
        assert!(u1.ok);
        assert_eq!(e.scene.atoms.len(), c1_orig);

        e.select_compound("cmpd_002").expect("select C2 (last_select_seq=5)");
        assert!(!e.slots[0].redo.is_empty(), "C1 redo parked at seq 1");
        assert_eq!(e.study_redo_stack.len(), 1, "study redo parked at seq 3");

        // `history.redo` on C2 must NOT cross `last_select_seq` or jump ahead of parked C1.redo(1).
        let blocked = e
            .apply_draw_action("history.redo", None)
            .expect("history.redo blocked at select boundary");
        assert!(
            !blocked.ok,
            "history.redo must NOT cross last_select_seq or pop study redo ahead of parked slot redo"
        );
        assert_eq!(e.study_state("").compounds[1].label, "Compound 2");
        assert_eq!(e.slots[0].scene.atoms.len(), c1_orig);

        // Global `redo()` / `redo_study()` MUST apply parked C1.redo(1) FIRST, then study Rename(3).
        let r_first = e.redo().expect("global redo #1 -> C1 Draw(1)");
        assert!(r_first.ok);
        assert_eq!(e.active_compound_id(), "cmpd_001");
        assert_eq!(e.scene.atoms.len(), c1_edited);
        assert_eq!(
            e.study_state("").compounds[1].label,
            "Compound 2",
            "Rename(3) must not fire before Draw(1)"
        );

        let r_second = e.redo().expect("global redo #2 -> Rename(3)");
        assert!(r_second.ok);
        assert_eq!(e.study_state("").compounds[1].label, "Alpha");
        e.select_compound("cmpd_001").unwrap();
        assert_eq!(
            e.scene.atoms.len(),
            c1_edited,
            "C1 draw edit must remain intact after study redo"
        );

        // Repro A2: Direct select-boundary Redo symmetry even with zero parked redos.
        let mut e2 = EngineCore::new();
        e2.new_compound();
        e2.rename_compound("cmpd_002", "Beta").unwrap();
        e2.undo().expect("undo rename -> study_redo");
        e2.select_compound("cmpd_001").unwrap(); // advances last_select_seq past Rename
        let blocked2 = e2
            .apply_draw_action("history.redo", None)
            .expect("history.redo across select boundary");
        assert!(
            !blocked2.ok,
            "history.redo must not cross last_select_seq even when active redo_stack is empty"
        );
        assert_eq!(e2.study_state("").compounds[1].label, "Compound 2");
    }

    #[test]
    fn w5_vfy07_p0_1_repro_b_parked_undo_ordering_and_parked_redo_clearing() {
        // Repro B1: Newer edit parked on C1 must NEVER be silently wiped by older Study undo on C2.
        let mut e = EngineCore::new();
        let c1_orig = e.scene.atoms.len();
        e.new_compound(); // C2 (seq 1)
        e.rename_compound("cmpd_002", "Beta").unwrap(); // (seq 2)
        e.select_compound("cmpd_001").unwrap(); // lss = 3
        e.apply_edit(&DrawOp::StampRing {
            ring: RingKind::Benzene,
            x: 90.0,
            y: 0.0,
        })
        .expect("draw on C1 (seq 4)");
        let c1_edited = e.scene.atoms.len();
        assert!(c1_edited > c1_orig);

        e.select_compound("cmpd_002").unwrap(); // lss = 5; C1.undo=[Draw(4)] parked, C2.undo=[]

        // Undo #1 (global): MUST switch to C1 without advancing last_select_seq and undo Draw(4) FIRST.
        let lss_before = e.last_select_seq;
        let u1 = e.undo().expect("undo #1 -> parked C1 Draw(4)");
        assert!(u1.ok);
        assert_eq!(e.active_compound_id(), "cmpd_001");
        assert_eq!(e.last_select_seq, lss_before, "undo switch must not advance last_select_seq");
        assert_eq!(e.scene.atoms.len(), c1_orig);
        assert_eq!(
            e.study_state("").compounds[1].label,
            "Beta",
            "older study Rename(2) must not be popped before newer parked C1 Draw(4)"
        );

        // Undo #2 (global): now undoes Rename(2).
        let u2 = e.undo().expect("undo #2 -> study Rename(2)");
        assert!(u2.ok);
        assert_eq!(e.study_state("").compounds[1].label, "Compound 2");

        // Undo #3 (global): now undoes Add C2(1).
        let u3 = e.undo().expect("undo #3 -> study Add C2(1)");
        assert!(u3.ok);
        assert_eq!(e.slots.len(), 1);

        // Redo x3 restores exact chronological timeline with zero data loss!
        assert!(e.redo().unwrap().ok);
        assert_eq!(e.slots.len(), 2);
        assert_eq!(e.study_state("").compounds[1].label, "Compound 2");

        assert!(e.redo().unwrap().ok);
        assert_eq!(e.study_state("").compounds[1].label, "Beta");

        assert!(e.redo().unwrap().ok);
        assert_eq!(e.active_compound_id(), "cmpd_001");
        assert_eq!(e.scene.atoms.len(), c1_edited);

        // Repro B2: `respect_select_boundary` (`history.undo`) must NOT pop Study(s_seq) when a
        // parked slot holds a strictly newer undo `> s_seq`, even if `s_seq > last_select_seq`.
        let mut e_guard = EngineCore::new();
        e_guard.new_compound(); // C2 (seq 1, lss 0)
        e_guard.rename_compound("cmpd_002", "KeepMe").unwrap(); // seq 2
        // Park C2's edit after study step, then switch back to C1 and artificially test boundary:
        e_guard
            .apply_edit(&DrawOp::StampRing {
                ring: RingKind::Benzene,
                x: 0.0,
                y: 0.0,
            })
            .unwrap(); // C2 undo seq 3
        let c2_edited = e_guard.scene.atoms.len();
        e_guard.park_active();
        e_guard.activate(0); // C1 active, last_select_seq still 0 (< study_seq 2 < parked C2 seq 3!)
        let blocked_u = e_guard
            .apply_draw_action("history.undo", None)
            .expect("history.undo must not pop Study(2) ahead of parked C2.undo(3)");
        assert!(!blocked_u.ok);
        assert_eq!(e_guard.slots[1].label, "KeepMe");
        assert_eq!(e_guard.slots[1].scene.atoms.len(), c2_edited);

        // Repro B3: ALL branching pushes (`push_undo`, `push_nmr_undo`, `push_nmr_list_undo`,
        // `push_study_undo`) must clear parked `slots[*].redo` so stale redos never resurrect.
        let mut e3 = EngineCore::new();
        let spec_1h = make_w4_synthetic_1d("branch_clear.jdx", "1H", 500.0, 7.20);
        e3.install_imported_spectrum_1d(&spec_1h, Path::new("/tmp/w5_branch_1h.jdx"), None, true)
            .expect("install 1H on C1");
        e3.new_compound(); // C2

        let setup_parked_c2_redo = |eng: &mut EngineCore| {
            eng.select_compound("cmpd_002").unwrap();
            eng.apply_edit(&DrawOp::StampRing {
                ring: RingKind::Cyclopentane,
                x: 20.0,
                y: 0.0,
            })
            .unwrap();
            eng.undo().unwrap();
            assert!(!eng.redo_stack.is_empty());
            eng.select_compound("cmpd_001").unwrap();
            assert!(
                !eng.slots[1].redo.is_empty(),
                "precondition: parked C2.redo must be populated"
            );
        };

        // 1. push_undo
        setup_parked_c2_redo(&mut e3);
        e3.apply_edit(&DrawOp::StampRing {
            ring: RingKind::Benzene,
            x: 120.0,
            y: 0.0,
        })
        .unwrap();
        assert!(
            e3.slots.iter().all(|s| s.redo.is_empty()),
            "push_undo must clear all parked slot.redo stacks"
        );
        e3.select_compound("cmpd_002").unwrap();
        assert!(!e3.redo().unwrap().ok, "stale C2 redo must never resurrect after push_undo");

        // 2. push_nmr_undo
        setup_parked_c2_redo(&mut e3);
        e3.add_manual_peak(7.20).expect("push_nmr_undo");
        assert!(
            e3.slots.iter().all(|s| s.redo.is_empty()),
            "push_nmr_undo must clear all parked slot.redo stacks"
        );
        e3.select_compound("cmpd_002").unwrap();
        assert!(!e3.redo().unwrap().ok, "stale C2 redo must never resurrect after push_nmr_undo");

        // 3. push_nmr_list_undo
        setup_parked_c2_redo(&mut e3);
        e3.attach_compound_spectrum(CompoundSpectrumRecord {
            id: "spec_w5_2d".into(),
            name: "COSY".into(),
            kind: CompoundSpectrumKind::Nmr2D,
            nucleus: "1H-1H".into(),
            experiment: Some("COSY".into()),
            spectrometer_mhz: 500.0,
            solvent: Some("CDCl3".into()),
            pulprog: Some("cosygpqf".into()),
            vendor: "nmrpipe_2d".into(),
            source_path: None,
            persisted: None,
            multiplets: Vec::new(),
            manual_peaks: Vec::new(),
            live_1d: None,
        })
        .expect("push_nmr_list_undo");
        assert!(
            e3.slots.iter().all(|s| s.redo.is_empty()),
            "push_nmr_list_undo must clear all parked slot.redo stacks"
        );
        e3.select_compound("cmpd_002").unwrap();
        assert!(
            !e3.redo().unwrap().ok,
            "stale C2 redo must never resurrect after push_nmr_list_undo"
        );

        // 4. push_study_undo
        setup_parked_c2_redo(&mut e3);
        e3.rename_compound("cmpd_001", "Branched Rename").unwrap();
        assert!(
            e3.slots.iter().all(|s| s.redo.is_empty()),
            "push_study_undo must clear all parked slot.redo stacks"
        );
        e3.select_compound("cmpd_002").unwrap();
        assert!(
            !e3.redo().unwrap().ok,
            "stale C2 redo must never resurrect after push_study_undo"
        );
    }

    #[test]
    fn w5_vfy07_p1_1_p1_2_autosave_epoch_dirty_race_and_off_lock_mark_dirty() {
        let tmp = std::env::temp_dir().join(format!(
            "bondsmith-w5-autosave-epoch-{}",
            Uuid::now_v7().simple()
        ));
        let recovery_dir = tmp.join("recovery");
        std::fs::create_dir_all(&tmp).unwrap();

        let mut e = EngineCore::new();
        e.autosave_dir_override = Some(recovery_dir.clone());
        e.autosave_throttle_secs = 0;
        e.set_autosave_enabled(true);
        e.set_sync_autosave_on_dirty(false);

        // 1. With `sync_autosave_on_dirty = false`, `mark_dirty()` must NOT synchronously write
        //    `autosave.chemz` under lock even when `autosave_enabled = true` & throttle = 0.
        e.rename_compound("cmpd_001", "Edit N").unwrap();
        assert!(e.is_dirty());
        assert!(
            !EngineCore::check_autosave_recovery_in(&recovery_dir)
                .unwrap()
                .has_recovery,
            "sync_autosave_on_dirty=false must avoid synchronous autosave in mark_dirty()"
        );

        // 2. Exact VFY-07 race: prepare_autosave_payload (Edit N) -> mark_dirty (Edit N+1) ->
        //    commit_staged_autosave (Edit N) MUST reject stale Edit N!
        let payload_n = e
            .prepare_autosave_payload(Some(&recovery_dir))
            .expect("prepare Edit N")
            .expect("dirty study yields payload");
        let staged_n = stage_autosave_payload(payload_n).expect("stage Edit N off-lock");

        e.rename_compound("cmpd_001", "Edit N+1").unwrap(); // bumps autosave_epoch inside mark_dirty()
        let rejected_n = e
            .commit_staged_autosave(staged_n)
            .expect("stale Edit N commit returns clean no-op");
        assert!(
            !rejected_n.has_recovery,
            "stale Edit N staged snapshot must be rejected after mark_dirty(Edit N+1)"
        );
        assert!(
            !EngineCore::check_autosave_recovery_in(&recovery_dir)
                .unwrap()
                .has_recovery,
            "rejected Edit N must not leave autosave.chemz on disk"
        );

        // 3. Out-of-order dirty-to-dirty overwrite race: Edit N+1 staged, then Edit N+2 staged and
        //    committed, then stale Edit N+1 tries to commit -> MUST NOT overwrite Edit N+2!
        let payload_n1 = e
            .prepare_autosave_payload(Some(&recovery_dir))
            .unwrap()
            .unwrap();
        let staged_n1 = stage_autosave_payload(payload_n1).unwrap();

        e.rename_compound("cmpd_001", "Edit N+2").unwrap();
        let payload_n2 = e
            .prepare_autosave_payload(Some(&recovery_dir))
            .unwrap()
            .unwrap();
        let staged_n2 = stage_autosave_payload(payload_n2).unwrap();
        let committed_n2 = e
            .commit_staged_autosave(staged_n2)
            .expect("commit Edit N+2");
        assert!(committed_n2.has_recovery);

        let rejected_n1 = e
            .commit_staged_autosave(staged_n1)
            .expect("stale Edit N+1 commit rejected");
        assert!(
            !rejected_n1.has_recovery,
            "older Edit N+1 must NEVER overwrite newer committed Edit N+2"
        );

        let mut verifier = EngineCore::new();
        let restored = verifier
            .restore_autosave_recovery_in(&recovery_dir)
            .expect("restore committed Edit N+2");
        assert_eq!(restored.compounds[0].label, "Edit N+2");

        // 4. Duplicate concurrent staged commits at the SAME epoch: second commit is rejected
        //    because `commit_staged_autosave` advances `autosave_epoch`.
        let p_dup1 = e
            .prepare_autosave_payload(Some(&recovery_dir))
            .unwrap()
            .unwrap();
        let p_dup2 = e
            .prepare_autosave_payload(Some(&recovery_dir))
            .unwrap()
            .unwrap();
        let s_dup1 = stage_autosave_payload(p_dup1).unwrap();
        let s_dup2 = stage_autosave_payload(p_dup2).unwrap();
        assert!(e.commit_staged_autosave(s_dup1).unwrap().has_recovery);
        assert!(
            !e.commit_staged_autosave(s_dup2).unwrap().has_recovery,
            "second commit at same epoch must be rejected after first commit bumps autosave_epoch"
        );

        // 5. Verify `lib.rs` disables synchronous dirty autosave right beside `set_autosave_enabled(true)`.
        let lib_src = include_str!("../../../apps/desktop/src-tauri/src/lib.rs");
        assert!(
            lib_src.contains("engine.set_sync_autosave_on_dirty(false)"),
            "lib.rs must disable synchronous autosave in mark_dirty() for live desktop sessions"
        );

        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn w5_vfy09_vfy10_p1_2_spectra_loaded_dto_includes_manual_peaks_across_switch_and_undo() {
        let mut e = EngineCore::new();
        let spec_1h = make_w4_synthetic_1d("manual_peaks_wire.jdx", "1H", 500.0, 7.20);
        let init = e
            .install_imported_spectrum_1d(&spec_1h, Path::new("/tmp/w5_mp_1h.jdx"), None, true)
            .expect("install 1H");
        assert!(init.loaded.manual_peaks.is_empty());
        let sid_1h = e.bruker.as_ref().unwrap().spectrum_id.clone();

        // Add two manual peaks and verify `SpectraLoadedDto` wire parity.
        let p1 = e.add_manual_peak(3.55).expect("add peak 1");
        assert_eq!(p1.len(), 1);
        let p2 = e.add_manual_peak(7.25).expect("add peak 2");
        assert_eq!(p2.len(), 2);

        let dto_after_add = e
            .study_state("peaks added")
            .spectra
            .expect("active 1H SpectraLoadedDto");
        assert_eq!(dto_after_add.manual_peaks.len(), 2);
        assert!((dto_after_add.manual_peaks[0].ppm - 7.25).abs() < 1e-6);
        assert!((dto_after_add.manual_peaks[1].ppm - 3.55).abs() < 1e-6);
        let wire_json = serde_json::to_string(&dto_after_add).expect("serialize SpectraLoadedDto");
        assert!(
            wire_json.contains("\"manual_peaks\""),
            "SpectraLoadedDto wire JSON must include manual_peaks: {wire_json}"
        );

        // Reference shift updates `SpectraLoadedDto.manual_peaks` immediately in returned DTO.
        let shifted = e
            .reprocess_bruker_recipe(UpdateRecipeRequest {
                manual_shift_delta_ppm: Some(0.25),
                ..UpdateRecipeRequest::default()
            })
            .expect("shift reference by +0.25 ppm");
        assert_eq!(shifted.manual_peaks.len(), 2);
        assert!((shifted.manual_peaks[0].ppm - 7.50).abs() < 1e-5);
        assert!((shifted.manual_peaks[1].ppm - 3.80).abs() < 1e-5);

        // Undo the reference shift -> manual_peaks return to [7.25, 3.55].
        e.undo().expect("undo reference shift");
        let dto_after_undo_shift = e.study_state("").spectra.expect("1H after undo shift");
        assert_eq!(dto_after_undo_shift.manual_peaks.len(), 2);
        assert!((dto_after_undo_shift.manual_peaks[0].ppm - 7.25).abs() < 1e-5);
        assert!((dto_after_undo_shift.manual_peaks[1].ppm - 3.55).abs() < 1e-5);

        // Switch to a second compound and back -> `select_compound` returns `SpectraLoadedDto`
        // with preserved `manual_peaks`!
        e.new_compound();
        assert!(e.study_state("").spectra.is_none());
        let back_state = e.select_compound("cmpd_001").expect("switch back to cmpd_001");
        let back_dto = back_state
            .spectra
            .expect("cmpd_001 SpectraLoadedDto after switch back");
        assert_eq!(back_dto.manual_peaks.len(), 2);
        assert!((back_dto.manual_peaks[0].ppm - 7.25).abs() < 1e-5);
        assert!((back_dto.manual_peaks[1].ppm - 3.55).abs() < 1e-5);

        // Switch between multiple 1D spectra on the same compound -> `select_compound_spectrum`
        // returns `SpectraLoadedDto` with preserved `manual_peaks`!
        let spec_13c = make_w4_synthetic_1d("manual_peaks_13c.jdx", "13C", 125.0, 128.0);
        e.install_imported_spectrum_1d(&spec_13c, Path::new("/tmp/w5_mp_13c.jdx"), None, true)
            .expect("install 13C");
        let sel_1h = e
            .select_compound_spectrum(&sid_1h)
            .expect("switch back to 1H spectrum");
        let sel_dto = sel_1h.spectra_1d.expect("1H SpectraLoadedDto");
        assert_eq!(sel_dto.manual_peaks.len(), 2);
        assert!((sel_dto.manual_peaks[0].ppm - 7.25).abs() < 1e-5);
        assert!((sel_dto.manual_peaks[1].ppm - 3.55).abs() < 1e-5);

        // Undo adding the 2nd manual peak -> `SpectraLoadedDto.manual_peaks` drops back to 1 peak.
        let mut e2 = EngineCore::new();
        e2.install_imported_spectrum_1d(&spec_1h, Path::new("/tmp/w5_mp2_1h.jdx"), None, true)
            .expect("install 1H");
        e2.add_manual_peak(3.55).unwrap();
        e2.add_manual_peak(7.25).unwrap();
        assert_eq!(e2.study_state("").spectra.unwrap().manual_peaks.len(), 2);
        e2.undo().expect("undo 2nd manual peak");
        let after_undo = e2.study_state("").spectra.expect("1H after undo peak");
        assert_eq!(after_undo.manual_peaks.len(), 1);
        assert!((after_undo.manual_peaks[0].ppm - 3.55).abs() < 1e-6);
    }
}

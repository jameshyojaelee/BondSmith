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

use chem_clipboard::{ClipboardPayload, ClipboardReadResult, CopyProfile};
use chem_layout::{
    FontRegistry, LayoutOptions, compile_scene, compile_scene_interactive, encode_bsds_binary,
    median_bond_length_pt, scene_from_molecule_2d,
};
use chem_model::{
    ApodizationFunction, AssignmentLink, AssignmentProvenance, AtomId,
    BaselineMethod as ModelBaselineMethod, BaselineParams, BondId, BondOrder, BondStereo,
    ChemTargetId, Compound, DigitalFilterMode as ModelDigitalFilterMode, DoubleBondOffset,
    DspRecipe, HSlot, JournalStyle, LintReport, MultipletRecord, PhaseParams as ModelPhaseParams,
    Point2D, SceneAtom, SceneBond, SceneGraph, SolventReference, SpectralTargetId, SpectrumMeta,
    SpectrumRecord, StructureWarning, Study, WarningCategory, WarningSeverity, cdx::import_cdx,
    import_cdxml, import_mol, import_sdf, is_valid_sha256_hex, lint_scene, load_chem_dir,
    load_chemz, load_styles_dir, save_chem_dir, save_chemz,
};
use chem_render::{
    ExportOptions, SpectrumExportSpec, SpectrumInsetSpec, SpectrumIntegralMark, SpectrumPeakMark,
    SvgOptions, extract_scene_from_pdf, extract_scene_from_png, extract_scene_from_svg,
    render_bundle, render_pdf_1_4, render_pdf_with_options, render_png_600dpi,
    render_png_with_options, render_preview_svg, render_spectrum_pdf, render_spectrum_svg,
    render_svg, render_svg_with_options,
};
use nmr_dsp::{
    Apodization, AutoPhaseMethod, BaselineMethod, DigitalFilterMode, DspRecipe1D,
    ExperimentalFormatInput, ExperimentalStyle, IntegralRegion1D, Multiplet1D, MultipletConfig,
    PhaseParams, Pipeline1D, Processed1D, analyze_multiplets, calibrate_integrals,
    format_experimental_1d, integrate_region, is_phase_edited_pulprog, parse_solvent,
    pick_peaks_1d, solvent_entry,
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

#[derive(Debug, Clone, Serialize)]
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
                    || old.atom(b.begin).map(|a| a.position) != new.atom(b.begin).map(|a| a.position)
                    || old.atom(b.end).map(|a| a.position) != new.atom(b.end).map(|a| a.position)
            }
        };
        if changed
            && let Some(pb) = preview_bond(new, b) {
                out.added.push(pb);
            }
    }
    for b in &old.bonds {
        if new.bond(b.id).is_none()
            && let Some(pb) = preview_bond(old, b) {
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
    pub name: String,
    pub spectrum_id: String,
    pub exp: Bruker1D,
    pub recipe: DspRecipe1D,
    pub processed: Processed1D,
    pub last_arpls_log10_lambda: f64,
    pub zf_factor: u32,
    pub raw_files: BTreeMap<String, Vec<u8>>,
    pub temp_dir: Option<Arc<TempDirGuard>>,
}

/// Prepared Bruker import parsed outside the engine mutex (ZIP extraction + `Bruker1D::read_fast`).
pub struct PreparedBrukerImport {
    pub first_path: PathBuf,
    pub exp: Bruker1D,
    pub experiments: Vec<crate::bruker_import::BrukerExperimentDto>,
    pub temp_dir: Option<PathBuf>,
}

/// Runs ZIP extraction and `Bruker1D::read_fast` without holding `EngineCore`'s lock.
pub fn prepare_bruker_import(raw: &str) -> Result<PreparedBrukerImport, String> {
    let path = resolve_bruker_path(raw);
    let resolved = crate::bruker_import::resolve_bruker_1d_experiments(&path)?;
    let experiments =
        crate::bruker_import::describe_experiments(&resolved.effective_root, &resolved.experiments);
    let Some(first) = resolved.experiments.first().cloned() else {
        if let Some(td) = resolved.temp_dir {
            let _ = std::fs::remove_dir_all(td);
        }
        return Err("no experiment found".into());
    };
    let exp = match Bruker1D::read_fast(&first) {
        Ok(e) => e,
        Err(e) => {
            if let Some(td) = resolved.temp_dir {
                let _ = std::fs::remove_dir_all(td);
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
pub fn build_lint_report(
    scene: &SceneGraph,
    rdkit_sanitization_error: Option<&str>,
) -> LintReport {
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
        for (side, center_id, other_id, p_center) in [
            (0u8, b.begin, b.end, *pu),
            (1u8, b.end, b.begin, *pv),
        ] {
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

pub struct EngineCore {
    styles: BTreeMap<String, JournalStyle>,
    fonts: Option<FontRegistry>,
    pub active_style_id: String,
    pub scene: SceneGraph,
    pub undo_stack: Vec<SceneGraph>,
    pub redo_stack: Vec<SceneGraph>,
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
    /// Active compound's structure <-> NMR assignments (persisted in `.chemz` & parked per compound).
    pub assignments: Vec<AssignmentLink>,
    /// Fallback persisted spectrum record if a loaded `.chemz` had no embedded/reachable raw FID.
    pub persisted_spectrum: Option<SpectrumRecord>,
    /// Additional spectra on the active compound preserved untouched across `.chemz` round-trips.
    pub extra_spectra: BTreeMap<String, SpectrumRecord>,
    /// Every compound of the open study. The ACTIVE slot's live state lives on `EngineCore`.
    pub slots: Vec<CompoundSlot>,
    pub active_slot: usize,
    /// Where `Save` (`⌘S`) writes without asking; `None` until the first Save As / Open.
    pub document_path: Option<PathBuf>,
    /// Unsaved-changes flag: set on any mutating edit/recipe/assignment, cleared on save/open/new.
    pub dirty: bool,
    /// In-app canvas clipboard fragment (fresh ids are assigned on every paste; survives compound switches).
    pub canvas_clipboard: Option<SceneGraph>,
    /// SHA-256 of the `SceneGraph` JSON bytes written by our own last `clipboard_copy` vector copy,
    /// used so `draw_smart_paste` prefers freshly copied external OS clipboard payloads instead of
    /// letting a stale in-app `canvas_clipboard` shadow them.
    pub last_os_copy_scene_hash: Option<[u8; 32]>,
}

/// One compound of a multi-compound study (owns its own structure, NMR, multiplets, assignments, and RDKit cache).
#[derive(Debug, Clone)]
pub struct CompoundSlot {
    pub id: String,
    pub label: String,
    pub scene: SceneGraph,
    pub undo: Vec<SceneGraph>,
    pub redo: Vec<SceneGraph>,
    pub bruker: Option<LoadedBrukerSession>,
    pub multiplets: Vec<MultipletRecord>,
    pub assignments: Vec<AssignmentLink>,
    pub cached_rdkit_props: Option<CachedRdkitProperties>,
    pub persisted_spectrum: Option<SpectrumRecord>,
    pub extra_spectra: BTreeMap<String, SpectrumRecord>,
}

#[derive(Debug, Clone, Serialize)]
pub struct CompoundSummaryDto {
    pub id: String,
    pub label: String,
    pub formula: String,
    pub atoms: usize,
    pub active: bool,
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

/// Discovers repository root when running from `apps/desktop/src-tauri` or built binary.
pub fn discover_repo_root() -> Option<PathBuf> {
    if cfg!(target_arch = "wasm32") {
        return None; // no disk; also keeps the build folder's name out of the published .wasm
    }
    let manifest_root = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .parent()?
        .parent()?
        .parent()?
        .to_path_buf();
    if manifest_root.join("styles").is_dir() {
        return Some(manifest_root);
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

fn load_canonical_styles() -> BTreeMap<String, JournalStyle> {
    if let Some(bundled) = discover_bundled_subdir("styles")
        && let Ok(styles) = load_styles_dir(&bundled)
            && !styles.is_empty() {
                return styles;
            }
    if let Some(root) = discover_repo_root()
        && let Ok(styles) = load_styles_dir(&root.join("styles"))
            && !styles.is_empty() {
                return styles;
            }
    // Embedded fallback matching styles/*.toml if launched from an arbitrary bundle directory
    let embedded: [(&str, &str); 5] = [
        (
            "acs_journal_14_4pt.toml",
            include_str!("../../../../styles/acs_journal_14_4pt.toml"),
        ),
        (
            "rsc_journal_12_2pt.toml",
            include_str!("../../../../styles/rsc_journal_12_2pt.toml"),
        ),
        (
            "wiley_angewandte.toml",
            include_str!("../../../../styles/wiley_angewandte.toml"),
        ),
        (
            "nature_research.toml",
            include_str!("../../../../styles/nature_research.toml"),
        ),
        (
            "slide_16_9_hd.toml",
            include_str!("../../../../styles/slide_16_9_hd.toml"),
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

        Self {
            styles,
            fonts: None,
            active_style_id,
            scene,
            undo_stack: Vec::new(),
            redo_stack: Vec::new(),
            properties,
            cached_rdkit_props: None,
            rdkit_eval_count: 0,
            active_copy_profile: "universal_mac_pdf14".into(),
            pipeline: Pipeline1D::new(),
            bruker: None,
            multiplets: Vec::new(),
            assignments: Vec::new(),
            persisted_spectrum: None,
            extra_spectra: BTreeMap::new(),
            slots: vec![CompoundSlot {
                id: "cmpd_001".into(),
                label: "Acetylsalicylic Acid (1a)".into(),
                scene: SceneGraph::new("acs_journal_14_4pt"),
                undo: Vec::new(),
                redo: Vec::new(),
                bruker: None,
                multiplets: Vec::new(),
                assignments: Vec::new(),
                cached_rdkit_props: None,
                persisted_spectrum: None,
                extra_spectra: BTreeMap::new(),
            }],
            active_slot: 0,
            document_path: None,
            dirty: false,
            canvas_clipboard: None,
            last_os_copy_scene_hash: None,
        }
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
        for slot in &mut self.slots {
            slot.bruker = None;
        }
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
    pub fn encode_active_scene_bsds(&mut self, style_override: Option<&str>) -> Result<Vec<u8>, String> {
        let style = style_override
            .and_then(|sid| self.styles.get(sid).cloned())
            .unwrap_or_else(|| self.active_style());
        let scene = self.scene.clone();
        let display = compile_scene_interactive(&scene, &style, self.fonts_mut(), LayoutOptions::default())
            .map_err(|e| format!("layout compile failed: {e}"))?;
        Ok(encode_bsds_binary(&display))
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
            && cur_med > 1e-4 {
                let scale = new_style.geometry.fixed_bond_length_pt / cur_med;
                scheme_ops::scale_scene(&mut self.scene, scale);
            }
        self.scene.style_id = new_style.id.clone();
        self.active_style_id = new_style.id.clone();
        self.properties.active_style_id = new_style.id.clone();
        self.dirty = true;

        Ok(ActionReceipt {
            ok: true,
            message: format!("Applied {} (L = {:.1} pt)", new_style.name, new_style.geometry.fixed_bond_length_pt),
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
            self.dirty = true;
            self.refresh_properties(false);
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
        self.dirty = true;
        Ok(dto)
    }

    fn push_undo(&mut self) {
        self.undo_stack.push(self.scene.clone());
        if self.undo_stack.len() > 64 {
            self.undo_stack.remove(0);
        }
        self.redo_stack.clear();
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
        self.dirty = true;
        self.sync_active_style_from_scene();
        self.refresh_properties(false);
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
        compile_scene(&next, &style, self.fonts_mut(), LayoutOptions::default())
            .map_err(|e| format!("display compile failed: {e}"))?;
        if next == self.scene {
            return Ok(self.receipt(true, message.into(), started));
        }
        self.push_undo();
        self.scene = next;
        self.prune_stale_assignments();
        self.dirty = true;
        self.sync_active_style_from_scene();
        self.refresh_properties(false);
        Ok(self.receipt(true, message.into(), started))
    }

    /// Compact JSON summary of the loaded Bruker 1D experiment (if any) for AI tool context.
    #[must_use]
    pub fn bruker_summary(&self) -> Option<serde_json::Value> {
        let session = self.bruker.as_ref()?;
        let dto = build_spectra_dto(session, 0.0);
        Some(serde_json::json!({
            "bruker_path": session.path.to_string_lossy(),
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
                Ok(format!("Drew C{} zig-zag chain", ids.len() - usize::from(from.is_some())))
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
                let id = scheme_ops::add_arrow(g, *kind, (*x1, *y1), (*x2, *y2), above.as_deref(), below.as_deref())?;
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
                let id = scheme_ops::add_shape(g, *shape, (*x1, *y1), (*x2, *y2), title.as_deref())?;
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
                    scheme_ops::AlignMode::CenterY => format!("Aligned {n} items on a horizontal row"),
                    scheme_ops::AlignMode::CenterX => format!("Aligned {n} items on a vertical column"),
                    scheme_ops::AlignMode::DistributeHorizontally => {
                        format!("Distributed {n} items horizontally")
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
                Ok(format!("Rotated {n} object{} by {angle_deg:.1}°", if n == 1 { "" } else { "s" }))
            }
            DrawOp::FlipSelection { selection, axis } => {
                let horizontal = match axis.trim().to_ascii_lowercase().as_str() {
                    "horizontal" | "h" | "x" => true,
                    "vertical" | "v" | "y" => false,
                    other => return Err(format!("invalid flip axis `{other}` (expected \"horizontal\" or \"vertical\")")),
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
                        if horizontal { "horizontally" } else { "vertically" }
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
            DrawOp::CleanUpSelection { selection } => {
                self.cleanup_2d_selection_into(g, selection)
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
    pub fn copy_selection_to_canvas_clipboard(&mut self, sel: &SchemeSelection) -> Result<ActionReceipt, String> {
        let started = Instant::now();
        let r = scheme_ops::resolve(&self.scene, sel)?;
        let frag = scheme_ops::extract_fragment(&self.scene, &r);
        if scheme_ops::fragment_is_empty(&frag) {
            return Err("nothing selected to copy".into());
        }
        let n = frag.atoms.len() + frag.arrows.len() + frag.text_boxes.len() + frag.shapes.len() + frag.stamps.len();
        self.canvas_clipboard = Some(frag);
        Ok(ActionReceipt {
            ok: true,
            message: format!("Copied {n} objects to the canvas clipboard"),
            elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
        })
    }

    /// Canonical `SceneGraph` JSON of the active compound (Inspector reads scheme object styles).
    #[must_use]
    pub fn scene_json(&self) -> serde_json::Value {
        serde_json::to_value(&self.scene).unwrap_or(serde_json::Value::Null)
    }

    /// One-click publication scheme template: adds it as a new compound (one undo step there).
    pub fn insert_scheme_template(&mut self, template_id: &str) -> Result<StudyStateDto, String> {
        let info = scheme_templates::template_info(template_id)
            .ok_or_else(|| format!("unknown scheme template `{template_id}`"))?;
        let scene = scheme_templates::build_template(template_id, &self.active_style_id, self.bond_len())?;
        self.new_compound();
        let id = self.slots[self.active_slot].id.clone();
        self.rename_compound(&id, &format!("Scheme · {}", info.label))?;
        self.commit_scene(scene, format!("Inserted {} scheme", info.label), Instant::now())?;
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
                                && let Ok(p) = mol.properties() {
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
                if !matches!(bond.stereo, BondStereo::SolidWedge | BondStereo::HashedWedge) {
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
            sub.atoms = g.atoms.iter().filter(|a| comp.contains(&a.id)).cloned().collect();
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
            sub.atoms = g.atoms.iter().filter(|a| comp.contains(&a.id)).cloned().collect();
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
                let (p, q) = (mol.atoms.get(b.begin as usize)?, mol.atoms.get(b.end as usize)?);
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
        if g
            .bonds
            .iter()
            .any(|b| matches!(b.stereo, BondStereo::SolidWedge | BondStereo::HashedWedge))
        {
            for mb in &mol.bonds {
                let (Some(&u), Some(&v)) = (ids.get(mb.begin as usize), ids.get(mb.end as usize)) else {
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
                            if matches!(sb.stereo, BondStereo::SolidWedge | BondStereo::HashedWedge) {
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
            let undo = action == "history.undo";
            let popped = if undo {
                self.undo_stack.pop()
            } else {
                self.redo_stack.pop()
            };
            let Some(snapshot) = popped else {
                let msg = if undo { "Nothing to undo" } else { "Nothing to redo" };
                return Ok(self.receipt(false, msg.into(), started));
            };
            let current = std::mem::replace(&mut self.scene, snapshot);
            if undo {
                self.redo_stack.push(current);
            } else {
                self.undo_stack.push(current);
            }
            self.dirty = true;
            self.sync_active_style_from_scene();
            self.refresh_properties(false);
            let msg = if undo { "Undo" } else { "Redo" };
            return Ok(self.receipt(true, msg.into(), started));
        }

        let len = self.bond_len();
        let mut next = self.scene.clone();
        let target = || target_id.ok_or_else(|| "hover an atom or bond first".to_owned());

        let message: String = match action {
            "structure.cleanup_2d" => self.cleanup_2d_into(&mut next)?,
            "structure.flip_horizontal" => self.apply_op_to(&mut next, &DrawOp::Flip { horizontal: true })?,
            "structure.flip_vertical" => self.apply_op_to(&mut next, &DrawOp::Flip { horizontal: false })?,
            "structure.clear" => self.apply_op_to(&mut next, &DrawOp::ClearCanvas)?,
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
                let delta = if action == "atom.charge_increment" { 1 } else { -1 };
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
                    let bond = next.bonds.iter_mut().find(|x| x.id == b).ok_or("bond vanished")?;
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
                    let bond = next.bonds.iter_mut().find(|x| x.id == b).ok_or("bond vanished")?;
                    if bond.stereo == target_stereo
                        && matches!(target_stereo, BondStereo::SolidWedge | BondStereo::HashedWedge)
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
                } else {
                    return Err(format!("Unsupported draw action `{action}`"));
                }
            }
        };

        self.commit_scene(next, message, started)
    }

    /// Compiles full multi-representation bundle (`SceneIR` JSON, strict PDF 1.4, SVG, 600-DPI PNG)
    /// ready for `chem_clipboard::copy_vector`.
    pub fn build_clipboard_payload(&mut self) -> Result<ClipboardPayload, String> {
        let style = self.active_style();
        let scene = self.scene.clone();
        let bundle = render_bundle(&scene, &style, self.fonts_mut())
            .map_err(|e| format!("chem-render bundle failed: {e}"))?;
        let payload = ClipboardPayload {
            scene_json: bundle.scene_json,
            pdf_1_4: bundle.pdf_1_4,
            svg: bundle.svg,
            png_600dpi: bundle.png_600dpi,
            emf_plus_dual: None,
        };
        payload
            .validate()
            .map_err(|e| format!("clipboard payload validation failed: {e}"))?;
        Ok(payload)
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
        slot.assignments = std::mem::take(&mut self.assignments);
        slot.cached_rdkit_props = self.cached_rdkit_props.take();
        slot.persisted_spectrum = self.persisted_spectrum.take();
        slot.extra_spectra = std::mem::take(&mut self.extra_spectra);
    }

    fn activate(&mut self, idx: usize) {
        self.active_slot = idx;
        let slot = &mut self.slots[idx];
        self.scene = std::mem::take(&mut slot.scene);
        self.undo_stack = std::mem::take(&mut slot.undo);
        self.redo_stack = std::mem::take(&mut slot.redo);
        self.bruker = slot.bruker.take();
        self.multiplets = std::mem::take(&mut slot.multiplets);
        self.assignments = std::mem::take(&mut slot.assignments);
        self.cached_rdkit_props = slot.cached_rdkit_props.take();
        self.persisted_spectrum = slot.persisted_spectrum.take();
        self.extra_spectra = std::mem::take(&mut slot.extra_spectra);
        self.properties.compound_id = slot.id.clone();
        self.properties.label = slot.label.clone();
        self.sync_active_style_from_scene();
        self.refresh_properties(false);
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
                    CompoundSummaryDto {
                        id: s.id.clone(),
                        label: self.properties.label.clone(),
                        formula: self.properties.formula.clone(),
                        atoms: self.scene.atoms.len(),
                        active: true,
                    }
                } else {
                    let flat = draw_ops::flatten_superatoms(&s.scene);
                    let formula = if flat.atoms.is_empty() {
                        "—".to_owned()
                    } else {
                        draw_ops::composition_of(&flat).0.hill_formula()
                    };
                    CompoundSummaryDto {
                        id: s.id.clone(),
                        label: s.label.clone(),
                        formula,
                        atoms: s.scene.atoms.len(),
                        active: false,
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
            spectra: self.bruker.as_ref().map(|s| build_spectra_dto(s, 0.0)),
            dirty: self.dirty,
            message: message.into(),
        }
    }

    pub fn is_dirty(&self) -> bool {
        self.dirty
    }

    pub fn mark_clean(&mut self) {
        self.dirty = false;
    }

    /// `+ New Compound` (`⌘N`): appends a blank compound to the study and switches to it.
    pub fn new_compound(&mut self) -> StudyStateDto {
        self.park_active();
        let id = self.fresh_compound_id();
        let label = format!("Compound {}", self.slots.len() + 1);
        self.slots.push(CompoundSlot {
            id,
            label: label.clone(),
            scene: SceneGraph::new(&self.active_style_id),
            undo: Vec::new(),
            redo: Vec::new(),
            bruker: None,
            multiplets: Vec::new(),
            assignments: Vec::new(),
            cached_rdkit_props: None,
            persisted_spectrum: None,
            extra_spectra: BTreeMap::new(),
        });
        self.activate(self.slots.len() - 1);
        self.dirty = true;
        self.study_state(format!("Added {label}"))
    }

    pub fn select_compound(&mut self, id: &str) -> Result<StudyStateDto, String> {
        let idx = self.slot_index(id)?;
        if idx != self.active_slot {
            self.park_active();
            self.activate(idx);
        }
        Ok(self.study_state(format!("Switched to {}", self.properties.label)))
    }

    pub fn rename_compound(&mut self, id: &str, label: &str) -> Result<StudyStateDto, String> {
        let label = label.trim();
        if label.is_empty() {
            return Err("compound label cannot be empty".into());
        }
        let idx = self.slot_index(id)?;
        self.slots[idx].label = label.to_owned();
        if idx == self.active_slot {
            self.properties.label = label.to_owned();
        }
        self.dirty = true;
        Ok(self.study_state(format!("Renamed to {label}")))
    }

    pub fn duplicate_compound(&mut self, id: &str) -> Result<StudyStateDto, String> {
        let idx = self.slot_index(id)?;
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
                assignments,
                cached_rdkit_props: src.cached_rdkit_props,
                persisted_spectrum: src.persisted_spectrum,
                extra_spectra: src.extra_spectra,
            },
        );
        self.activate(idx + 1);
        self.dirty = true;
        Ok(self.study_state(format!("Duplicated as {label}")))
    }

    pub fn delete_compound(&mut self, id: &str) -> Result<StudyStateDto, String> {
        if self.slots.len() <= 1 {
            return Err("A study keeps at least one compound (use New Blank Canvas to clear it)".into());
        }
        let idx = self.slot_index(id)?;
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
        self.dirty = true;
        Ok(self.study_state(format!("Deleted {}", removed.label)))
    }

    /// Atomic save of EVERY compound (including per-compound spectra, DSP recipes, multiplets,
    /// raw Bruker files, and assignments) to a `.chem/` package or `.chemz` ZIP.
    pub fn save_document(&mut self, path: &Path) -> Result<ActionReceipt, String> {
        let started = Instant::now();
        let style = self.active_style();
        self.refresh_properties(chem_rdkit_bridge::is_loaded());
        let preview_svg = if scheme_ops::fragment_is_empty(&self.scene) {
            None
        } else {
            let scene = self.scene.clone();
            render_preview_svg(&scene, &style, self.fonts_mut()).ok()
        };

        let title = path
            .file_stem()
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_else(|| "BondSmith Study".into());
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
            let mut pruned_assignments = assignments.clone();
            prune_assignments_against(&compound.structure, multiplets, &mut pruned_assignments);
            compound.assignments = pruned_assignments;

            for (extra_id, extra_rec) in extra_spectra {
                compound.spectra.insert(extra_id.clone(), extra_rec.clone());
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

        let is_zip = path
            .extension()
            .and_then(|e| e.to_str())
            .map(|e| e.eq_ignore_ascii_case("chemz"))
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
            let mut scene =
                import_cdx(&bytes).map_err(|e| format!("CDX import failed: {e}"))?;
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
                assignments: Vec::new(),
                cached_rdkit_props: None,
                persisted_spectrum: None,
                extra_spectra: BTreeMap::new(),
            }];
            self.scene = SceneGraph::new(&self.active_style_id);
            self.undo_stack.clear();
            self.redo_stack.clear();
            self.bruker = None;
            self.multiplets.clear();
            self.assignments.clear();
            self.cached_rdkit_props = None;
            self.persisted_spectrum = None;
            self.extra_spectra.clear();
            self.activate(0);
            self.refresh_properties(chem_rdkit_bridge::is_loaded());
            self.properties.active_style_id = self.active_style_id.clone();
            // Do not bind `document_path` to a `.cdx` file so Cmd+S saves as `.chemz` instead of
            // overwriting the original binary CDX file with a ZIP archive.
            self.document_path = None;
            self.dirty = false;
            return Ok(self.properties.clone());
        }

        let is_zip = ext_lower == "chemz";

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
                let mut slot_extra_spectra = BTreeMap::new();

                let mut spectra_iter = c.spectra.into_iter();
                if let Some((_sid, spec)) = spectra_iter.next() {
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
                            slot_persisted = Some(spec);
                        }
                    }
                }
                for (extra_sid, extra_spec) in spectra_iter {
                    slot_extra_spectra.insert(extra_sid, extra_spec);
                }

                let mut slot_assignments = c.assignments;
                prune_assignments_against(&c.structure, &slot_multiplets, &mut slot_assignments);

                slots.push(CompoundSlot {
                    id: c.meta.id,
                    label,
                    scene: c.structure,
                    undo: Vec::new(),
                    redo: Vec::new(),
                    bruker: slot_bruker,
                    multiplets: slot_multiplets,
                    assignments: slot_assignments,
                    cached_rdkit_props: None,
                    persisted_spectrum: slot_persisted,
                    extra_spectra: slot_extra_spectra,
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
        self.bruker = None;
        self.multiplets.clear();
        self.assignments.clear();
        self.cached_rdkit_props = None;
        self.persisted_spectrum = None;
        self.extra_spectra.clear();
        self.activate(0);
        self.refresh_properties(chem_rdkit_bridge::is_loaded());
        self.properties.active_style_id = self.active_style_id.clone();
        self.document_path = Some(path.to_path_buf());
        self.dirty = false;
        Ok(self.properties.clone())
    }

    /// Computes a clean `(dx, dy)` scene-space placement offset so `frag` either lands centered
    /// at display `(x_pt, y_pt)` or offset beside existing scene content.
    fn compute_insert_offset(&self, frag: &SceneGraph, x_pt: Option<f64>, y_pt: Option<f64>) -> (f64, f64) {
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
    fn normalize_fragment_to_active_style(&self, frag: &mut SceneGraph) {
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
                format!("Pasted {} objects from canvas clipboard", created.object_count()),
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
            format!("Smart-pasted {source_label} ({} objects)", created.object_count()),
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
                    format!("Imported SDF `{first_name}` ({total} record{})", if total == 1 { "" } else { "s" }),
                    started,
                )?;
                (r, SchemeSelection::default())
            } else {
                let (dx, dy) = self.compute_insert_offset(&first_scene, None, None);
                let mut next = self.scene.clone();
                let created = scheme_ops::merge_fragment(&mut next, &first_scene, dx, dy);
                let r = self.commit_scene(
                    next,
                    format!("Imported SDF `{first_name}` ({total} record{})", if total == 1 { "" } else { "s" }),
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
                    assignments: Vec::new(),
                    cached_rdkit_props: None,
                    persisted_spectrum: None,
                    extra_spectra: BTreeMap::new(),
                });
                self.dirty = true;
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
                    let s =
                        import_cdxml(&text).map_err(|e| format!("CDXML import failed: {e}"))?;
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
        // Always use full `compile_scene` (with `swash` outlines) for vector/raster export!
        let display_scene = compile_scene(&scene, &style, self.fonts_mut(), LayoutOptions::default())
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
    /// `osi.molecule/1` chemistry sidecar (`<stem>.osi-molecule.json`) to a safe temp directory
    /// and opens the SVG in FigSmith on macOS (or returns `ok: false` with a clear manual-open
    /// message on other operating systems).
    pub fn export_open_in_figsmith(&mut self) -> Result<ActionReceipt, String> {
        use std::sync::atomic::{AtomicU64, Ordering};
        static FIGSMITH_SEQ: AtomicU64 = AtomicU64::new(0);

        let started = Instant::now();
        if scheme_ops::fragment_is_empty(&self.scene) {
            return Err("Canvas is empty: nothing to export to FigSmith".into());
        }
        let dir = std::env::temp_dir().join("bondsmith-figsmith");
        std::fs::create_dir_all(&dir)
            .map_err(|e| format!("cannot create FigSmith handoff dir: {e}"))?;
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
        let slug = if slug.is_empty() { "bondsmith_structure" } else { slug };
        let seq = FIGSMITH_SEQ.fetch_add(1, Ordering::Relaxed);
        let stamp = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_millis())
            .unwrap_or(0);
        let stem = format!("{slug}-{}-{stamp}-{seq}", std::process::id());
        let svg_path = dir.join(format!("{stem}.svg"));
        let sidecar_path = dir.join(format!("{stem}.osi-molecule.json"));
        self.export_structure_with_options("svg", &svg_path, true, false, 600)?;

        // Write OSI v2 chemistry sidecar alongside the SVG via symlink-safe atomic write so
        // chemistry metadata survives FigSmith's SVG firewall.
        let svg_bytes = std::fs::read(&svg_path).map_err(|e| {
            format!(
                "cannot read exported FigSmith SVG {}: {e}",
                svg_path.display()
            )
        })?;
        let mut hasher = Sha256::new();
        hasher.update(&svg_bytes);
        let raw_svg_sha256 = format!("{:x}", hasher.finalize());
        let sidecar = serde_json::json!({
            "schema_version": "osi.molecule/1",
            "raw_svg_sha256": raw_svg_sha256,
            "app_version": env!("CARGO_PKG_VERSION"),
            "compound_id": self.active_compound_id(),
            "label": self.properties.label,
            "smiles": crate::v04_dto::clean_live_smiles(&self.properties.smiles),
            "scene": &self.scene,
        });
        let sidecar_bytes = serde_json::to_vec_pretty(&sidecar)
            .map_err(|e| format!("serialize FigSmith OSI molecule sidecar: {e}"))?;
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
                    message: format!("Opened semantic editable SVG in FigSmith ({})", svg_path.display()),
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
        let display_scene = compile_scene(&scene, &style, self.fonts_mut(), LayoutOptions::default())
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
            message: format!("Exported {label} ({:.1} KB) to {}", bytes.len() as f64 / 1024.0, path.display()),
            elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
        })
    }

    // =========================================================================
    // Real Bruker 1D NMR Backend (`spectra-io` + `nmr-dsp`)
    // =========================================================================

    #[cfg(target_arch = "wasm32")]
    pub fn discover_bmrb_samples_dir() -> Option<PathBuf> {
        Some(PathBuf::from(crate::samples::DIR))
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
        let processed = self
            .pipeline
            .process_bruker(&exp, &recipe)
            .map_err(|e| {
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
        let spectrum_id = make_spectrum_id(&exp.acqus.nuc1);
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
                    self.slots
                        .iter()
                        .filter_map(|slot| slot.bruker.as_ref()?.temp_dir.as_ref())
                        .find(|g| path_inside_guard(&resolved, g))
                        .cloned()
                }),
        };

        let session = LoadedBrukerSession {
            path: resolved,
            name,
            spectrum_id,
            exp,
            recipe,
            processed,
            last_arpls_log10_lambda,
            zf_factor,
            raw_files,
            temp_dir: inherited_temp_dir,
        };
        let dto = build_spectra_dto(&session, started.elapsed().as_secs_f64() * 1000.0);
        self.bruker = Some(session);
        self.persisted_spectrum = None;
        self.multiplets.clear();
        self.assignments.clear();
        if mark_dirty {
            self.dirty = true;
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
    pub fn finish_bruker_import(&mut self, prepared: PreparedBrukerImport) -> Result<BrukerImportDto, String> {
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

    pub fn reprocess_bruker_recipe(&mut self, req: UpdateRecipeRequest) -> Result<SpectraLoadedDto, String> {
        let started = Instant::now();
        for (name, val) in [
            ("ph0_deg", req.ph0_deg),
            ("ph1_deg", req.ph1_deg),
            ("pivot_ppm", req.pivot_ppm),
            ("arpls_log10_lambda", req.arpls_log10_lambda),
            ("manual_shift_delta_ppm", req.manual_shift_delta_ppm),
            ("lb_hz", req.lb_hz),
        ] {
            if let Some(v) = val
                && !v.is_finite()
            {
                return Err(format!("recipe parameter `{name}` must be finite (got {v})"));
            }
        }
        let session = self
            .bruker
            .as_mut()
            .ok_or_else(|| "no Bruker 1D spectrum loaded".to_owned())?;

        let old_offset = session.processed.offset_ppm;
        let old_len = session.processed.real.len();
        let old_phase = session.processed.phase;
        let old_apod = session.recipe.apodization;
        let old_baseline_none = matches!(session.recipe.baseline, BaselineMethod::None);
        let old_baseline_lambda = session.processed.baseline.lambda;

        if req.ph0_deg.is_some() || req.ph1_deg.is_some() || req.pivot_ppm.is_some() {
            let cur = session
                .recipe
                .manual_phase
                .unwrap_or(session.processed.phase);
            let pivot_frac = if let Some(piv_ppm) = req.pivot_ppm {
                ((session.processed.offset_ppm - piv_ppm) / session.processed.sw_ppm.max(1e-6))
                    .clamp(0.0, 1.0)
            } else {
                cur.pivot_frac
            };
            session.recipe.manual_phase = Some(PhaseParams {
                ph0_deg: req.ph0_deg.unwrap_or(cur.ph0_deg),
                ph1_deg: req.ph1_deg.unwrap_or(cur.ph1_deg),
                pivot_frac,
            });
        }

        if let Some(log_lam) = req.arpls_log10_lambda {
            session.last_arpls_log10_lambda = log_lam.clamp(3.0, 9.0);
        }
        if let Some(enabled) = req.arpls_enabled {
            if enabled {
                let lambda = req
                    .arpls_log10_lambda
                    .map(|l| 10.0_f64.powf(l.clamp(3.0, 9.0)));
                session.recipe.baseline = BaselineMethod::ArPls {
                    lambda,
                    ratio: 1e-3,
                    max_iter: 12,
                };
            } else {
                session.recipe.baseline = BaselineMethod::None;
            }
        } else if let Some(log_lam) = req.arpls_log10_lambda
            && matches!(session.recipe.baseline, BaselineMethod::ArPls { .. }) {
                session.recipe.baseline = BaselineMethod::ArPls {
                    lambda: Some(10.0_f64.powf(log_lam.clamp(3.0, 9.0))),
                    ratio: 1e-3,
                    max_iter: 12,
                };
            }

        if let Some(auto_ref) = req.auto_reference {
            session.recipe.auto_reference = auto_ref;
        }
        if let Some(delta) = req.manual_shift_delta_ppm {
            session.recipe.manual_shift_delta_ppm = delta;
        }
        if let Some(lb) = req.lb_hz
            && lb.is_finite()
        {
            let lb = lb.clamp(0.0, 50.0);
            session.recipe.apodization = if lb > 0.0 {
                Apodization::Em { lb_hz: lb }
            } else {
                Apodization::None
            };
        }
        if let Some(zf) = req.zf_factor {
            let clamped = zf.clamp(1, 8);
            session.zf_factor = clamped;
            let td_complex = if session.exp.acqus.td >= 2 {
                session.exp.acqus.td / 2
            } else {
                session.exp.fid.len()
            }
            .max(64);
            let target = (td_complex.saturating_mul(clamped as usize))
                .next_power_of_two()
                .min(1 << 20);
            session.recipe.zero_fill_size = Some(target);
        }

        let processed = self
            .pipeline
            .process_bruker(&session.exp, &session.recipe)
            .map_err(|e| format!("nmr-dsp reprocess failed: {e}"))?;
        if !matches!(session.recipe.baseline, BaselineMethod::None) && processed.baseline.lambda > 0.0 {
            session.last_arpls_log10_lambda = processed.baseline.lambda.log10().clamp(3.0, 9.0);
        }
        let phase_changed = (processed.phase.ph0_deg - old_phase.ph0_deg).abs() > 1e-6
            || (processed.phase.ph1_deg - old_phase.ph1_deg).abs() > 1e-6
            || (processed.phase.pivot_frac - old_phase.pivot_frac).abs() > 1e-6;
        let baseline_changed = matches!(session.recipe.baseline, BaselineMethod::None)
            != old_baseline_none
            || (processed.baseline.lambda - old_baseline_lambda).abs() > 1e-6;
        let needs_reintegrate = processed.real.len() != old_len
            || phase_changed
            || session.recipe.apodization != old_apod
            || baseline_changed;
        session.processed = processed;
        let dto = build_spectra_dto(
            session,
            started.elapsed().as_secs_f64() * 1000.0,
        );
        if let Some(ref s) = self.bruker {
            sync_multiplets_after_reprocess(
                &mut self.multiplets,
                &s.processed,
                old_offset,
                needs_reintegrate,
            );
        }
        self.dirty = true;

        Ok(dto)
    }

    pub fn run_auto_phase(&mut self) -> Result<AutoPhaseDto, String> {
        let started = Instant::now();
        if let Some(session) = self.bruker.as_mut() {
            let old_offset = session.processed.offset_ppm;
            let old_len = session.processed.real.len();
            let old_phase = session.processed.phase;
            session.recipe.manual_phase = None;
            let processed = self
                .pipeline
                .process_bruker(&session.exp, &session.recipe)
                .map_err(|e| format!("auto-phase failed: {e}"))?;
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
            session.processed = processed;
            if let Some(ref s) = self.bruker {
                sync_multiplets_after_reprocess(
                    &mut self.multiplets,
                    &s.processed,
                    old_offset,
                    needs_reintegrate,
                );
            }
            self.dirty = true;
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
    /// During interactive phase dragging, invokes `Processed1D::drag_phase_to_nmr1` (`< 1.0 ms`!).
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

        let phase_differs = (f64::from(req.ph0_deg) - p.phase.ph0_deg).abs() > 1e-3
            || (f64::from(req.ph1_deg) - p.phase.ph1_deg).abs() > 1e-3;

        if req.dragging_phase || phase_differs {
            let pivot_frac = ((p.offset_ppm - f64::from(req.pivot_ppm)) / sw).clamp(0.0, 1.0);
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

        self.multiplets = records;
        self.assignments.clear();
        if mark_dirty {
            self.dirty = true;
        }
        Ok(self.get_multiplets())
    }

    #[must_use]
    pub fn get_multiplets(&self) -> Vec<MultipletDto> {
        self.multiplets.iter().map(multiplet_to_dto).collect()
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
        self.dirty = true;
        Ok(self.get_multiplets())
    }

    pub fn delete_multiplet(&mut self, id: &str) -> Result<Vec<MultipletDto>, String> {
        let target = id.trim();
        let pos = self
            .multiplets
            .iter()
            .position(|m| m.id.to_string() == target || m.label.as_deref() == Some(target))
            .ok_or_else(|| format!("multiplet `{id}` not found"))?;
        let removed = self.multiplets.remove(pos);
        let removed_uuid = removed.id.to_string();
        self.assignments.retain(|link| match &link.spectral_target {
            SpectralTargetId::Multiplet { multiplet_id } => {
                multiplet_id != &removed_uuid && Some(multiplet_id.as_str()) != removed.label.as_deref()
            }
            _ => true,
        });
        self.dirty = true;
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
        self.dirty = true;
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
        let (nucleus, spectrometer_mhz, solvent, multiplets) = if let Some(session) = self.bruker.as_ref() {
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
        let ppm_min = a.min(b);
        let ppm_max = a.max(b);

        let peaks: Vec<SpectrumPeakMark> = self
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

        let zoom_inset = match (inset_ppm_high, inset_ppm_low) {
            (Some(h), Some(l)) if h.is_finite() && l.is_finite() && (h - l).abs() > 1e-4 => {
                let hi = h.max(l);
                let lo = h.min(l);
                Some(SpectrumInsetSpec {
                    ppm_min: lo,
                    ppm_max: hi,
                    title: Some(format!("{hi:.2}\u{2013}{lo:.2} ppm")),
                    box_norm: None,
                })
            }
            _ => None,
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
            width_pt: 520.0,
            height_pt: 240.0,
            transparent_bg,
        };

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

    fn prune_stale_assignments(&mut self) {
        prune_assignments_against(&self.scene, &self.multiplets, &mut self.assignments);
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
            self.dirty = true;
        }
        Ok(self.list_assignment_links())
    }

    pub fn delete_assignment_link(&mut self, id: &str) -> Result<Vec<AssignmentLinkDto>, String> {
        let target = id.trim();
        let before = self.assignments.len();
        self.assignments.retain(|l| l.id.to_string() != target);
        if self.assignments.len() == before {
            return Err(format!("assignment link `{id}` not found"));
        }
        self.dirty = true;
        Ok(self.list_assignment_links())
    }

    /// Live processed 1D NMR snapshot for `ToolContext` and `GET /api/nmr` Live Bridge grounding.
    /// Leaves `ppm_axis` empty and supplies `(offset_ppm, sw_ppm)` to halve payload size.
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
    pub fn search_names(&self, query: &str, limit: Option<usize>) -> Vec<crate::v04_dto::QuickInsertHitDto> {
        let lim = limit.unwrap_or(20).clamp(1, 100);
        let trimmed = query.trim();
        if trimmed.is_empty() {
            let mut out = Vec::with_capacity(lim.min(crate::v04_dto::DEFAULT_QUICK_SEARCH_QUERIES.len()));
            for &starter in &crate::v04_dto::DEFAULT_QUICK_SEARCH_QUERIES {
                if out.len() >= lim {
                    break;
                }
                if let Some(hit) = chem_model::naming::search_chemicals(starter, 1).into_iter().next() {
                    out.push(crate::v04_dto::adapt_name_hit(hit));
                }
            }
            return out;
        }
        let mut hits: Vec<crate::v04_dto::QuickInsertHitDto> = chem_model::naming::search_chemicals(trimmed, lim)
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
            crate::commands::is_valid_inchikey(ik).then_some(ik)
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

        if let Some(tid) = payload.template_id.as_deref().map(str::trim).filter(|s| !s.is_empty()) {
            let alt = tid.replace('-', "_");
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
            .ok_or_else(|| "Quick Insert requires a valid template, chemical name, CAS, or SMILES".to_owned())?;
        let display_label = resolved_label
            .clone()
            .unwrap_or_else(|| smiles.clone());

        let style = self.active_style();
        let (mut frag, note) = if let Ok(bridge) = chem_rdkit_bridge::bridge()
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
                format!("Inserted {display_label} ({} atoms){note}", created.atom_ids.len()),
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
        Some(crate::v04_dto::adapt_descriptors(desc, &idx_to_id, iupac_name))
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
        Some(crate::v04_dto::adapt_isotope_pattern(pat, ui_adduct, eff_res))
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
            return Some(crate::v04_dto::adapt_stoich_table(table, Some(ov), iso, has_arrow));
        }

        let extracted = chem_model::stoich::extract_reaction_components(&self.scene);
        if extracted.is_empty() {
            return None;
        }
        let table = chem_model::stoich::compute_stoichiometry(&extracted, scale, iso);
        Some(crate::v04_dto::adapt_stoich_table(table, None, iso, has_arrow))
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
        Some(crate::v04_dto::adapt_conformer_3d(&conf, &self.scene, &self.properties.label))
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
                            slot.cached_rdkit_props.as_ref().map(|p| p.inchi_key.as_str()),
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
        for s in dto_pred.proton_shifts.iter().chain(dto_pred.carbon_shifts.iter()) {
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
        let spectrum_id = make_spectrum_id(&exp.acqus.nuc1);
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

        let session = LoadedBrukerSession {
            path: source_path.to_path_buf(),
            name: name.clone(),
            spectrum_id,
            exp,
            recipe,
            processed,
            last_arpls_log10_lambda,
            zf_factor,
            raw_files: BTreeMap::new(),
            temp_dir: None,
        };
        let loaded = build_spectra_dto(&session, started.elapsed().as_secs_f64() * 1000.0);
        self.bruker = Some(session);
        self.persisted_spectrum = None;
        self.multiplets.clear();
        self.assignments.clear();
        if mark_dirty {
            self.dirty = true;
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
            assignments: Vec::new(),
            cached_rdkit_props: None,
            persisted_spectrum: None,
            extra_spectra: BTreeMap::new(),
        }];
        self.scene = SceneGraph::new(&self.active_style_id);
        self.undo_stack.clear();
        self.redo_stack.clear();
        self.bruker = None;
        self.multiplets.clear();
        self.assignments.clear();
        self.cached_rdkit_props = None;
        self.persisted_spectrum = None;
        self.extra_spectra.clear();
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
                        let res = self.install_imported_spectrum_1d(spec, &fallback_path, None, false)?;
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

fn build_spectra_dto(session: &LoadedBrukerSession, elapsed_ms: f64) -> SpectraLoadedDto {
    let p = &session.processed;
    let acq = &session.exp.acqus;
    let auto_phase_method = match p.auto_phase.map(|a| a.method) {
        Some(AutoPhaseMethod::WingSymmetry) => "wing_symmetry",
        Some(AutoPhaseMethod::HighPassAcme) => "high_pass_acme",
        None => "manual",
    };
    let arpls_enabled = !matches!(session.recipe.baseline, BaselineMethod::None);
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

    let lb_hz = match session.recipe.apodization {
        Apodization::Em { lb_hz } | Apodization::Gm { lb_hz, .. } => lb_hz,
        _ => 0.0,
    };

    SpectraLoadedDto {
        loaded_path: session.path.to_string_lossy().into_owned(),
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
        elapsed_ms,
    }
}

// =============================================================================
// Persistence & DTO Conversion Helpers (`.chemz` spectra / multiplets / assignments)
// =============================================================================

fn make_spectrum_id(nucleus: &str) -> String {
    let clean: String = nucleus
        .trim()
        .trim_matches(['<', '>'])
        .chars()
        .filter(|c| c.is_ascii_alphanumeric() || *c == '_' || *c == '-')
        .collect();
    if clean.is_empty() {
        "spec_01_1D".to_owned()
    } else {
        format!("spec_01_{clean}")
    }
}

fn infer_zf_factor(exp: &Bruker1D, recipe: &DspRecipe1D, processed_len: usize) -> u32 {
    let td_complex = if exp.acqus.td >= 2 {
        exp.acqus.td / 2
    } else {
        exp.fid.len()
    }
    .max(1);
    let fft_len = recipe.zero_fill_size.unwrap_or(processed_len).max(td_complex);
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
    let mut try_read = |rel_key: &str, path: PathBuf| -> Option<usize> {
        if let Ok(meta) = std::fs::metadata(&path)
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
    if let Some((procno, pdir)) = spectra_io::resolve_pdata_dir(exp_dir, None) {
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
    } else if let Ok(rd) = std::fs::read_dir(exp_dir)
        && let Some(pdata) = rd
            .filter_map(Result::ok)
            .map(|e| e.path())
            .find(|p| {
                spectra_io::path_is_dir(p)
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
                spectra_io::path_is_dir(&p).then_some((num, p))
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

fn dsp_recipe_to_model(
    recipe: &DspRecipe1D,
    processed: &Processed1D,
    zf_factor: u32,
) -> DspRecipe {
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
    r.auto_reference = model.auto_reference
        && model
            .solvent_ref
            .as_ref()
            .is_none_or(|sr| sr.locked);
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
            raw_ref: Some(session.path.to_string_lossy().into_owned()),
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
    let name = spec
        .meta
        .raw_ref
        .as_deref()
        .and_then(|r| Path::new(r).file_name())
        .and_then(|n| n.to_str())
        .unwrap_or(&spec.meta.id)
        .to_owned();

    Ok(LoadedBrukerSession {
        path: spec
            .meta
            .raw_ref
            .as_deref()
            .map(PathBuf::from)
            .unwrap_or(exp_dir),
        name,
        spectrum_id: spec.meta.id.clone(),
        exp,
        recipe,
        processed,
        last_arpls_log10_lambda,
        zf_factor,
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
            if let Some(num) = other.strip_prefix("group_").or_else(|| other.strip_prefix("group")) {
                let idx: u8 = num
                    .parse()
                    .map_err(|_| format!("invalid h_slot `{raw}`"))?;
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

fn has_cdx_magic(path: &Path) -> bool {
    use std::io::Read as _;
    let Ok(mut file) = std::fs::File::open(path) else {
        return false;
    };
    let mut magic = [0u8; 8];
    file.read_exact(&mut magic).is_ok() && &magic == b"VjCD0100"
}

fn read_file_bounded(path: &Path, max_bytes: usize) -> Result<Vec<u8>, String> {
    use std::io::Read as _;
    let file =
        std::fs::File::open(path).map_err(|e| format!("read {}: {e}", path.display()))?;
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
    String::from_utf8(bytes)
        .map_err(|e| format!("read {}: invalid UTF-8 ({e})", path.display()))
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
        assert!((med - 14.4).abs() < 0.01, "expected 14.4 pt ACS median, got {med}");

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
            let bytes = engine.encode_active_scene_bsds(None).expect("compile after style switch");
            assert!(!DisplayScenePacket::decode(&bytes).unwrap().lines.is_empty());
        }

        // Hover edit + undo/redo
        let first_atom_id = engine.scene.atoms[0].id.to_string();
        let orig_el = engine.scene.atoms[0].element.clone();
        engine
            .apply_draw_action("atom.set_element.F", Some(&first_atom_id))
            .expect("set element F");
        assert_eq!(engine.scene.atoms[0].element, "F");
        engine.apply_draw_action("history.undo", None).expect("undo");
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
            MacPasteboard, UTI_PDF, UTI_PLAIN_TEXT, UTI_PNG, UTI_SCENE, UTI_SVG,
            UTI_TIFF_FORBIDDEN,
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
        let loaded = engine.open_bruker_1d(&f_1h.path).expect("open bmse000427_1H");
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
        assert_eq!(e.rdkit_eval_count, evals_after_init, "rotate must skip RDKit");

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
        assert_eq!(e.rdkit_eval_count, evals_after_init, "styling must skip RDKit");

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
        assert_eq!(e.rdkit_eval_count, evals_after_init, "adding arrow must skip RDKit");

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
        multiplets = e.add_integral_region(3.8, 3.2).expect("add integral region");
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
        let session2 = e2.bruker.as_ref().expect("Compound 1 Bruker session restored");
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
        let tmp = std::env::temp_dir().join(format!(
            "bondsmith-v03-codecs-{}",
            std::process::id()
        ));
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
        e_imp.import_file(&png_path, true).expect("import PNG SceneIR");
        e_imp.import_file(&pdf_path, true).expect("import PDF SceneIR");
        e_imp.import_file(&svg_path, true).expect("import SVG SceneIR");

        let mol_block = draw_ops::write_molblock_v3000(&build_default_aspirin_scene(&e.active_style()));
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
        e_imp.import_file(&sdf_path, true).expect("import multi .sdf");
        assert_eq!(e_imp.slots.len(), slots_before + 1, "2nd SDF record adds a compound");

        // 4. smart_paste_from_result handles MOL block plain text & PNG SceneIR.
        let atoms_before_paste = e_imp.scene.atoms.len();
        e_imp
            .smart_paste_from_result(ClipboardReadResult::PlainText(mol_block), Some(200.0), Some(0.0))
            .expect("smart paste MOL");
        assert_eq!(e_imp.scene.atoms.len(), atoms_before_paste + 13);

        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn r4_p0_1_stereo_topology_hash_catches_chiral_flip_and_ez_inversion_while_skipping_rigid_transforms() {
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
        assert_ne!(h_sup_1, h_sup_2, "superatom internal bond stereo must affect hash");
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
            e2.create_assignment_link("a_1", "nonexistent-m", None).is_err(),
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
        e2.finish_bruker_import(prepared2).expect("import on cmpd_002");
        assert!(td1.exists(), "importing on Compound 2 must NOT wipe Compound 1's temp dir");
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
        e2.extra_spectra.insert(
            "spec_02_13C".into(),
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
        );
        let multi_spec_path = tmp.join("multi_spectra.chemz");
        e2.save_document(&multi_spec_path).expect("save multi spectra");
        let loaded_study = load_chemz(&multi_spec_path).expect("load_chemz");
        let c2 = loaded_study.compounds.get("cmpd_002").expect("cmpd_002");
        assert!(c2.spectra.contains_key("spec_persisted_1H"));
        assert!(c2.spectra.contains_key("spec_02_13C"));

        drop(e2);
        assert!(!td1.exists(), "dropping EngineCore cleans up parked temp dirs");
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
        draw_ops::set_label(&mut e.scene, Some(aid0), (0.0, 0.0), "O", 14.4)
            .expect("set label O");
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
        assert_eq!(e.scene.bonds[db_idx].double_bond_offset, DoubleBondOffset::Right);
        let sel = SchemeSelection {
            atom_ids: vec![
                e.scene.bonds[db_idx].begin.to_string(),
                e.scene.bonds[db_idx].end.to_string(),
            ],
            ..SchemeSelection::default()
        };
        let resolved = scheme_ops::resolve(&e.scene, &sel).unwrap();
        scheme_ops::flip_resolved(&mut e.scene, &resolved, true).unwrap();
        assert_eq!(e.scene.bonds[db_idx].double_bond_offset, DoubleBondOffset::Left);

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
        assert!(!crate::commands::is_valid_inchikey(&e.properties.inchi_key));
        assert!(crate::commands::is_valid_inchikey("BSYNRYMUTXBXSQ-UHFFFAOYSA-N"));
        assert!(!crate::commands::is_valid_inchikey("N/A (InChI not defined)"));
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
        e.copy_selection_to_canvas_clipboard(&sel).expect("copy sel");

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
        assert!(r_ext.message.contains("MOL block"), "got: {}", r_ext.message);

        // 3. Non-chemical / empty OS clipboard falls back to canvas_clipboard cleanly.
        let before_fb = e.scene.atoms.len();
        let r_fb = e
            .smart_paste_with_os_result(Ok(ClipboardReadResult::Empty), None, None)
            .expect("empty OS clipboard falls back to canvas_clipboard");
        assert_eq!(e.scene.atoms.len(), before_fb + 2);
        assert!(r_fb.message.contains("canvas clipboard"));

        // 4. import_file preserves style_id and style_overrides on .png/.pdf/.svg onto empty
        //    canvas AND with replace=true, and errors never contain internal "SceneIR" jargon.
        let tmp = std::env::temp_dir().join(format!(
            "bondsmith-p3-style-import-{}",
            std::process::id()
        ));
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
        std::fs::write(&plain_svg, "<svg xmlns=\"http://www.w3.org/2000/svg\"></svg>").unwrap();
        let err = src.import_file(&plain_svg, true).expect_err("plain svg must err");
        assert!(
            err.contains("embedded BondSmith structure data"),
            "expected plain-English error, got: {err}"
        );
        assert!(!err.contains("SceneIR"), "must not expose internal jargon: {err}");

        // FigSmith export: 64-char slug truncation, distinct sequential filenames, and OSI v2 sidecar.
        src.properties.label = "A".repeat(100);
        let r1 = src.export_open_in_figsmith().expect("figsmith 1");
        let r2 = src.export_open_in_figsmith().expect("figsmith 2");
        assert_ne!(r1.message, r2.message, "sequential FigSmith handoffs must produce unique paths");
        assert!(
            !r1.message.contains(&"A".repeat(65)),
            "FigSmith slug must be truncated to <= 64 chars: {}",
            r1.message
        );
        #[cfg(not(target_os = "macos"))]
        {
            assert!(!r1.ok, "off-macOS FigSmith receipt must honestly report ok=false");
            assert!(
                r1.message.contains("FigSmith auto-launch is unavailable on this OS"),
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

        let tmp = std::env::temp_dir().join(format!(
            "bondsmith-p3-nmr-polish-{}",
            std::process::id()
        ));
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
            for (expno, src_dir) in [("10", Path::new(&f_1h.path)), ("20", Path::new(&f_13c.path))] {
                for rel in ["acqus", "fid", "pdata/1/procs", "pdata/1/1r"] {
                    let full = src_dir.join(rel);
                    if full.is_file() {
                        zw.start_file(format!("dataset/{expno}/{rel}"), opts).unwrap();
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
            UpdateRecipeRequest { ph0_deg: Some(f64::NAN), ..Default::default() },
            UpdateRecipeRequest { ph1_deg: Some(f64::INFINITY), ..Default::default() },
            UpdateRecipeRequest { pivot_ppm: Some(f64::NEG_INFINITY), ..Default::default() },
            UpdateRecipeRequest { arpls_log10_lambda: Some(f64::NAN), ..Default::default() },
            UpdateRecipeRequest { manual_shift_delta_ppm: Some(f64::INFINITY), ..Default::default() },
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
            let model_default = dsp_recipe_to_model(&session.recipe, &session.processed, session.zf_factor);
            assert_eq!(model_default.zero_fill_size, Some(session.processed.real.len()));
            let (restored_recipe, _) = dsp_recipe_from_model(&model_default, &session.exp);
            if session.exp.procs().is_some_and(|p| p.si == session.processed.real.len()) {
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
        let c13_ms = e.add_integral_region(120.0, 110.0).expect("13C manual region");
        assert_eq!(c13_ms[0].n_h, None, "13C integral region must have n_h: None");
        e.mark_clean();
        assert!(
            e.calibrate_integral(&c13_ms[0].id, 1.0).is_err(),
            "calibrate_integral must reject 13C spectrum"
        );
        assert!(!e.is_dirty(), "rejected calibrate_integral must not set dirty");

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
        assert!(e.export_spectrum_figure("svg", &bad_target, false, None, None).is_err());
        let stray_tmps: Vec<_> = std::fs::read_dir(&tmp)
            .unwrap()
            .filter_map(Result::ok)
            .filter(|ent| ent.file_name().to_string_lossy().contains("bondsmith-tmp"))
            .collect();
        assert!(stray_tmps.is_empty(), "temp file must be cleaned up on rename error");

        let _ = std::fs::remove_dir_all(&tmp);
    }
}

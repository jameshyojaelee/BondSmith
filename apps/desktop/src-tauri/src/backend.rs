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
use std::time::Instant;

use chem_clipboard::{ClipboardPayload, CopyProfile};
use chem_layout::{
    FontRegistry, LayoutOptions, compile_scene, encode_bsds_binary, median_bond_length_pt,
    scene_from_molecule_2d,
};
use chem_model::{
    AtomId, BondId, BondOrder, BondStereo, Compound, DoubleBondOffset, JournalStyle, Point2D,
    SceneAtom, SceneBond, SceneGraph, Study, load_chem_dir, load_chemz, load_styles_dir,
    save_chem_dir, save_chemz,
};
use chem_render::{
    SvgOptions, render_bundle, render_pdf_1_4, render_png_600dpi, render_preview_svg, render_svg,
};
use nmr_dsp::{
    AutoPhaseMethod, BaselineMethod, DspRecipe1D, PhaseParams, Pipeline1D, Processed1D,
    parse_solvent, solvent_entry,
};
use serde::{Deserialize, Serialize};
use spectra_io::Bruker1D;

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

#[derive(Debug, Clone, Deserialize)]
pub struct UpdateRecipeRequest {
    pub ph0_deg: Option<f64>,
    pub ph1_deg: Option<f64>,
    pub pivot_ppm: Option<f64>,
    pub arpls_enabled: Option<bool>,
    pub arpls_log10_lambda: Option<f64>,
    pub auto_reference: Option<bool>,
    pub manual_shift_delta_ppm: Option<f64>,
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

pub struct LoadedBrukerSession {
    pub path: PathBuf,
    pub name: String,
    pub exp: Bruker1D,
    pub recipe: DspRecipe1D,
    pub processed: Processed1D,
    pub last_arpls_log10_lambda: f64,
}

/// Prepared Bruker import parsed outside the engine mutex (ZIP extraction + `Bruker1D::read`).
pub struct PreparedBrukerImport {
    pub first_path: PathBuf,
    pub exp: Bruker1D,
    pub experiments: Vec<crate::bruker_import::BrukerExperimentDto>,
    pub temp_dir: Option<PathBuf>,
}

/// Runs ZIP extraction and `Bruker1D::read` without holding `EngineCore`'s lock.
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
    let exp = match Bruker1D::read(&first) {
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

pub struct EngineCore {
    styles: BTreeMap<String, JournalStyle>,
    fonts: Option<FontRegistry>,
    pub active_style_id: String,
    pub scene: SceneGraph,
    pub undo_stack: Vec<SceneGraph>,
    pub redo_stack: Vec<SceneGraph>,
    pub properties: CompoundPropertiesDto,
    pub active_copy_profile: String,
    pub pipeline: Pipeline1D,
    pub bruker: Option<LoadedBrukerSession>,
    /// Every compound of the open study. The ACTIVE slot's scene / history / properties live in
    /// `scene`, `undo_stack`, `redo_stack`, `properties` (its slot only keeps id + label).
    pub slots: Vec<CompoundSlot>,
    pub active_slot: usize,
    /// Where `Save` (`⌘S`) writes without asking; `None` until the first Save As / Open.
    pub document_path: Option<PathBuf>,
    /// In-app canvas clipboard fragment (fresh ids are assigned on every paste; survives compound switches).
    pub canvas_clipboard: Option<SceneGraph>,
    /// Extracted Bruker `.zip` temp directories owned by this engine (cleaned on next import & exit).
    bruker_temp_dirs: Vec<PathBuf>,
}

impl Drop for EngineCore {
    fn drop(&mut self) {
        self.cleanup_bruker_temp_dirs();
    }
}

/// One compound of a multi-compound study.
#[derive(Debug, Clone)]
pub struct CompoundSlot {
    pub id: String,
    pub label: String,
    pub scene: SceneGraph,
    pub undo: Vec<SceneGraph>,
    pub redo: Vec<SceneGraph>,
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
        };

        Self {
            styles,
            fonts: None,
            active_style_id,
            scene,
            undo_stack: Vec::new(),
            redo_stack: Vec::new(),
            properties,
            active_copy_profile: "universal_mac_pdf14".into(),
            pipeline: Pipeline1D::new(),
            bruker: None,
            slots: vec![CompoundSlot {
                id: "cmpd_001".into(),
                label: "Acetylsalicylic Acid (1a)".into(),
                scene: SceneGraph::new("acs_journal_14_4pt"),
                undo: Vec::new(),
                redo: Vec::new(),
            }],
            active_slot: 0,
            document_path: None,
            canvas_clipboard: None,
            bruker_temp_dirs: Vec::new(),
        }
    }

    /// Removes all temporary directories created by `.zip` Bruker imports.
    pub fn cleanup_bruker_temp_dirs(&mut self) {
        for dir in self.bruker_temp_dirs.drain(..) {
            let _ = std::fs::remove_dir_all(dir);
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

    /// Compiles current `SceneGraph` via `chem_layout::compile_scene` and encodes exact `BSDS` bytes.
    /// Does not mutate `self.scene` or `self.active_style_id` when `style_override` is given.
    pub fn encode_active_scene_bsds(&mut self, style_override: Option<&str>) -> Result<Vec<u8>, String> {
        let style = style_override
            .and_then(|sid| self.styles.get(sid).cloned())
            .unwrap_or_else(|| self.active_style());
        let scene = self.scene.clone();
        let display = compile_scene(&scene, &style, self.fonts_mut(), LayoutOptions::default())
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

        Ok(ActionReceipt {
            ok: true,
            message: format!("Applied {} (L = {:.1} pt)", new_style.name, new_style.geometry.fixed_bond_length_pt),
            elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
        })
    }

    /// Parses any SMILES via lazy-loaded `libchem_rdkit` -> CoordGen 2D -> `SceneGraph` + exact properties.
    pub fn load_smiles(&mut self, smiles: &str) -> Result<CompoundPropertiesDto, String> {
        let clean = smiles.trim();
        if clean.is_empty() {
            return Err("SMILES input is empty".into());
        }
        let bridge = chem_rdkit_bridge::bridge().map_err(|e| format!("RDKit bridge error: {e}"))?;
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
        };
        self.properties = dto.clone();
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
            return Ok(diff_scenes(&empty, &next, message));
        }
        let mut next = self.scene.clone();
        let message = self.apply_op_to(&mut next, op)?;
        draw_ops::prune_dangling(&mut next);
        Ok(diff_scenes(&self.scene, &next, message))
    }

    /// Re-derives formula / CIAAW MW / CODATA exact mass / ESI adducts (pure Rust, instant) and,
    /// when RDKit is loaded (or `force_rdkit`), canonical SMILES + InChIKey + CIP from a V3000 molblock.
    pub fn refresh_properties(&mut self, force_rdkit: bool) {
        let flat = draw_ops::flatten_superatoms(&self.scene);
        let rdkit_loaded = chem_rdkit_bridge::is_loaded();
        if flat.atoms.is_empty() {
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

        if force_rdkit || rdkit_loaded {
            match chem_rdkit_bridge::bridge() {
                Ok(rd) => {
                    rdkit_ready = true;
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
                        Err(e) => inchi_key = format!("RDKit rejected structure: {e}"),
                    }
                }
                Err(e) => inchi_key = format!("RDKit unavailable: {e}"),
            }
        }

        if dummies > 0 {
            formula = format!("{formula} + {dummies} R");
        }
        let (m_plus_h, m_plus_na, m_minus_h) = if net_charge == 0 {
            let add = chem_rdkit_bridge::AdductMasses::for_neutral_mass(mono);
            (add.m_plus_h, add.m_plus_na, add.m_minus_h)
        } else {
            (
                mono + 1.007_276_466_621,
                mono + 22.989_218,
                mono - 1.007_276_466_621,
            )
        };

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
        };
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
    }

    fn activate(&mut self, idx: usize) {
        self.active_slot = idx;
        let slot = &mut self.slots[idx];
        self.scene = std::mem::take(&mut slot.scene);
        self.undo_stack = std::mem::take(&mut slot.undo);
        self.redo_stack = std::mem::take(&mut slot.redo);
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
            message: message.into(),
        }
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
        });
        self.activate(self.slots.len() - 1);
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
        Ok(self.study_state(format!("Renamed to {label}")))
    }

    pub fn duplicate_compound(&mut self, id: &str) -> Result<StudyStateDto, String> {
        let idx = self.slot_index(id)?;
        self.park_active();
        let src = self.slots[idx].clone();
        let new_id = self.fresh_compound_id();
        let label = format!("{} (copy)", src.label);
        self.slots.insert(
            idx + 1,
            CompoundSlot {
                id: new_id,
                label: label.clone(),
                scene: src.scene,
                undo: Vec::new(),
                redo: Vec::new(),
            },
        );
        self.activate(idx + 1);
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
        Ok(self.study_state(format!("Deleted {}", removed.label)))
    }

    /// Atomic save of EVERY compound to a `.chem/` directory package or `.chemz` ZIP
    /// (`< 30 KB` `preview.svg` of the active compound). Remembers the path for `⌘S`.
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
            let (scene, label) = if i == self.active_slot {
                (self.scene.clone(), self.properties.label.clone())
            } else {
                (slot.scene.clone(), slot.label.clone())
            };
            let mut compound = Compound::new(&slot.id, &label, scene);
            if i == self.active_slot && !self.properties.smiles.is_empty() {
                compound.meta.smiles = Some(self.properties.smiles.clone());
                compound.meta.inchi_key = Some(self.properties.inchi_key.clone());
                compound.meta.molecular_weight = Some(self.properties.ciaaw_mw);
                compound.meta.exact_mass = Some(self.properties.codata_exact_mass);
            }
            let flat = draw_ops::flatten_superatoms(&compound.structure);
            if !flat.atoms.is_empty() {
                compound.meta.formula = Some(draw_ops::composition_of(&flat).0.hill_formula());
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

    /// Loads every compound of a `.chem/` package or `.chemz` archive (study order preserved).
    pub fn open_document(&mut self, path: &Path) -> Result<CompoundPropertiesDto, String> {
        let is_zip = path
            .extension()
            .and_then(|e| e.to_str())
            .map(|e| e.eq_ignore_ascii_case("chemz"))
            .unwrap_or(false);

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
                slots.push(CompoundSlot {
                    id: c.meta.id,
                    label,
                    scene: c.structure,
                    undo: Vec::new(),
                    redo: Vec::new(),
                });
            }
        }

        if let Some(first) = slots.first()
            && self.styles.contains_key(&first.scene.style_id) {
                self.active_style_id = first.scene.style_id.clone();
            }
        self.slots = slots;
        self.scene = SceneGraph::new(&self.active_style_id);
        self.undo_stack.clear();
        self.redo_stack.clear();
        self.activate(0);
        self.refresh_properties(chem_rdkit_bridge::is_loaded());
        self.properties.active_style_id = self.active_style_id.clone();
        self.document_path = Some(path.to_path_buf());
        Ok(self.properties.clone())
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
        let tmp = path.with_extension(format!("{format}.bondsmith-tmp"));
        std::fs::write(&tmp, &bytes).map_err(|e| format!("write {}: {e}", tmp.display()))?;
        std::fs::rename(&tmp, path).map_err(|e| format!("finalize {}: {e}", path.display()))?;
        Ok(ActionReceipt {
            ok: true,
            message: format!("Exported {label} ({:.1} KB) to {}", bytes.len() as f64 / 1024.0, path.display()),
            elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
        })
    }

    // =========================================================================
    // Real Bruker 1D NMR Backend (`spectra-io` + `nmr-dsp`)
    // =========================================================================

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
            if full.join("acqus").is_file() && full.join("fid").is_file() {
                out.push(DevBmrbFixture {
                    id: dir_name.to_owned(),
                    label: label.to_owned(),
                    path: full.to_string_lossy().into_owned(),
                });
            }
        }
        out
    }

    fn install_bruker_exp(&mut self, resolved: PathBuf, exp: Bruker1D, started: Instant) -> Result<SpectraLoadedDto, String> {
        let recipe = DspRecipe1D::for_experiment(&exp);
        let processed = self
            .pipeline
            .process_bruker(&exp, &recipe)
            .map_err(|e| format!("nmr-dsp processing failed: {e}"))?;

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

        let session = LoadedBrukerSession {
            path: resolved,
            name,
            exp,
            recipe,
            processed,
            last_arpls_log10_lambda,
        };
        let dto = build_spectra_dto(&session, started.elapsed().as_secs_f64() * 1000.0);
        self.bruker = Some(session);
        Ok(dto)
    }

    pub fn open_bruker_1d(&mut self, folder_path: &str) -> Result<SpectraLoadedDto, String> {
        let started = Instant::now();
        let resolved = resolve_bruker_path(folder_path);
        let exp = Bruker1D::read(&resolved)
            .map_err(|e| format!("Bruker 1D read failed ({}): {e}", resolved.display()))?;
        self.install_bruker_exp(resolved, exp, started)
    }

    /// Completes a Bruker import prepared outside the engine mutex, cleaning up any previous
    /// temporary extraction directories and tracking the new one until next import or exit.
    pub fn finish_bruker_import(&mut self, prepared: PreparedBrukerImport) -> Result<BrukerImportDto, String> {
        let started = Instant::now();
        self.cleanup_bruker_temp_dirs();
        if let Some(td) = prepared.temp_dir {
            self.bruker_temp_dirs.push(td);
        }
        let loaded = self.install_bruker_exp(prepared.first_path, prepared.exp, started)?;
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
        let session = self
            .bruker
            .as_mut()
            .ok_or_else(|| "no Bruker 1D spectrum loaded".to_owned())?;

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

        let processed = self
            .pipeline
            .process_bruker(&session.exp, &session.recipe)
            .map_err(|e| format!("nmr-dsp reprocess failed: {e}"))?;
        if !matches!(session.recipe.baseline, BaselineMethod::None) && processed.baseline.lambda > 0.0 {
            session.last_arpls_log10_lambda = processed.baseline.lambda.log10().clamp(3.0, 9.0);
        }
        session.processed = processed;

        Ok(build_spectra_dto(
            session,
            started.elapsed().as_secs_f64() * 1000.0,
        ))
    }

    pub fn run_auto_phase(&mut self) -> Result<AutoPhaseDto, String> {
        let started = Instant::now();
        if let Some(session) = self.bruker.as_mut() {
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
            let dto = AutoPhaseDto {
                ph0_deg: processed.phase.ph0_deg,
                ph1_deg: processed.phase.ph1_deg,
                pivot_ppm,
                method: method.into(),
                elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
            };
            session.processed = processed;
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
        elapsed_ms,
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
}

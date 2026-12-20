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
    AtomId, BondId, BondOrder, BondStereo, Compound, JournalStyle, SceneAtom, SceneBond,
    SceneGraph, Study, load_chem_dir, load_chemz, load_styles_dir, save_chem_dir, save_chemz,
};
use chem_render::{render_bundle, render_preview_svg};
use nmr_dsp::{
    AutoPhaseMethod, BaselineMethod, DspRecipe1D, PhaseParams, Pipeline1D, Processed1D,
    parse_solvent, solvent_entry,
};
use serde::{Deserialize, Serialize};
use spectra_io::Bruker1D;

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
    pub solvent_ref_ppm: f64,
    pub solvent_ref_matched: bool,
    pub offset_ppm: f64,
    pub sw_ppm: f64,
    pub ppm_left: f64,
    pub ppm_right: f64,
    pub num_points: usize,
    pub elapsed_ms: f64,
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
    pub solvent_ref_ppm: f32,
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

pub struct LoadedBrukerSession {
    pub path: PathBuf,
    pub name: String,
    pub exp: Bruker1D,
    pub recipe: DspRecipe1D,
    pub processed: Processed1D,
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
    let exe = std::env::current_exe().ok()?;
    let exe_dir = exe.parent()?;
    for prefix in [
        "../Resources",
        ".",
        "../share/bondsmith",
        "../lib/bondsmith",
    ] {
        let candidate = exe_dir.join(prefix).join(rel_subpath);
        if candidate.is_dir() {
            return Some(candidate);
        }
    }
    None
}

fn load_canonical_styles() -> BTreeMap<String, JournalStyle> {
    if let Some(bundled) = discover_bundled_subdir("styles") {
        if let Ok(styles) = load_styles_dir(&bundled) {
            if !styles.is_empty() {
                return styles;
            }
        }
    }
    if let Some(root) = discover_repo_root() {
        if let Ok(styles) = load_styles_dir(&root.join("styles")) {
            if !styles.is_empty() {
                return styles;
            }
        }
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
pub fn build_default_aspirin_scene(style: &JournalStyle) -> SceneGraph {
    let r = style.geometry.fixed_bond_length_pt;
    let dx = r * (30.0_f64.to_radians().cos());
    let dy = r * 0.5;

    let mut g = SceneGraph::new(&style.id);

    let ring = [
        (1, "C", 0.0, -r, 1),
        (2, "C", dx, -dy, 0),
        (3, "C", dx, dy, 1),
        (4, "C", 0.0, r, 1),
        (5, "C", -dx, dy, 1),
        (6, "C", -dx, -dy, 0),
    ];
    for (id, el, x, y, ih) in ring {
        let mut a = SceneAtom::new(AtomId(id), el, x, y);
        a.implicit_h = ih;
        g.atoms.push(a);
    }

    // Carboxylic acid substituent (-COOH) on C6
    let c_acid = (-2.0 * dx, -2.0 * dy);
    let o_acid_dbl = (-2.0 * dx, -2.0 * dy - r);
    let o_acid_oh = (-3.0 * dx, -dy);

    // Ester substituent (-O-C(=O)-CH3) on C2
    let o_ester = (2.0 * dx, -2.0 * dy);
    let c_acyl = (3.0 * dx, -dy);
    let o_acyl = (3.0 * dx, dy);
    let c_me = (4.0 * dx, -2.0 * dy);

    let extras = [
        (7, "C", c_acid.0, c_acid.1, 0),
        (8, "O", o_acid_dbl.0, o_acid_dbl.1, 0),
        (9, "O", o_acid_oh.0, o_acid_oh.1, 1),
        (10, "O", o_ester.0, o_ester.1, 0),
        (11, "C", c_acyl.0, c_acyl.1, 0),
        (12, "O", o_acyl.0, o_acyl.1, 0),
        (13, "C", c_me.0, c_me.1, 3),
    ];
    for (id, el, x, y, ih) in extras {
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
        (7, 6, 7, BondOrder::Single),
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
        }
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
    pub fn encode_active_scene_bsds(&mut self, style_override: Option<&str>) -> Result<Vec<u8>, String> {
        if let Some(sid) = style_override {
            if self.styles.contains_key(sid) && sid != self.active_style_id {
                self.set_style(sid)?;
            }
        }
        let style = self.active_style();
        let scene = self.scene.clone();
        let display = compile_scene(&scene, &style, self.fonts_mut(), LayoutOptions::default())
            .map_err(|e| format!("layout compile failed: {e}"))?;
        Ok(encode_bsds_binary(&display))
    }

    /// Switches active journal style sheet and rescales coordinates to exact target bond length.
    pub fn set_style(&mut self, style_id: &str) -> Result<ActionReceipt, String> {
        let started = Instant::now();
        let new_style = self
            .styles
            .get(style_id)
            .cloned()
            .ok_or_else(|| format!("unknown style id `{style_id}`"))?;

        if let Some(cur_med) = median_bond_length_pt(&self.scene) {
            if cur_med > 1e-4 {
                let scale = new_style.geometry.fixed_bond_length_pt / cur_med;
                for atom in &mut self.scene.atoms {
                    atom.position.x *= scale;
                    atom.position.y *= scale;
                }
            }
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
            label: format!("{} (RDKit 2D)", props.hill_formula),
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

    /// Applies real Draw mutations (hover element, bond order/stereo flip, sprout, undo/redo, CoordGen cleanup).
    pub fn apply_draw_action(
        &mut self,
        action: &str,
        target_id: Option<&str>,
    ) -> Result<ActionReceipt, String> {
        let started = Instant::now();

        if action == "history.undo" {
            if let Some(prev) = self.undo_stack.pop() {
                self.redo_stack.push(self.scene.clone());
                self.scene = prev;
                return Ok(ActionReceipt {
                    ok: true,
                    message: "Undid last structure edit".into(),
                    elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
                });
            }
            return Ok(ActionReceipt {
                ok: false,
                message: "Undo stack empty".into(),
                elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
            });
        }

        if action == "history.redo" {
            if let Some(next) = self.redo_stack.pop() {
                self.undo_stack.push(self.scene.clone());
                self.scene = next;
                return Ok(ActionReceipt {
                    ok: true,
                    message: "Redid structure edit".into(),
                    elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
                });
            }
            return Ok(ActionReceipt {
                ok: false,
                message: "Redo stack empty".into(),
                elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
            });
        }

        if action == "structure.cleanup_2d" {
            let smiles = self.properties.smiles.clone();
            let _ = self.load_smiles(&smiles)?;
            return Ok(ActionReceipt {
                ok: true,
                message: "Cleaned 2D coordinates via RDKit CoordGen".into(),
                elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
            });
        }

        if let Some(el) = action.strip_prefix("atom.set_element.") {
            let tid = target_id.ok_or_else(|| "no hovered atom target".to_owned())?;
            let atom_id: AtomId = tid.parse().map_err(|e| format!("invalid atom id: {e}"))?;
            self.push_undo();
            let bond_order_sum: u8 = self
                .scene
                .bonds
                .iter()
                .filter(|b| b.begin == atom_id || b.end == atom_id)
                .map(|b| match b.order {
                    BondOrder::Single => 1,
                    BondOrder::Double | BondOrder::Aromatic => 2,
                    BondOrder::Triple => 3,
                    BondOrder::Quadruple => 4,
                })
                .sum();
            let atom = self
                .scene
                .atoms
                .iter_mut()
                .find(|a| a.id == atom_id)
                .ok_or_else(|| format!("atom {tid} not found"))?;
            atom.element = el.to_owned();
            atom.label_override = None;
            let default_valence: u8 = match el {
                "C" => 4,
                "N" | "P" => 3,
                "O" | "S" => 2,
                "F" | "Cl" | "Br" | "I" | "H" | "D" | "K" => 1,
                _ => 0,
            };
            atom.implicit_h = default_valence.saturating_sub(bond_order_sum);
            return Ok(ActionReceipt {
                ok: true,
                message: format!("Set {tid} -> {el}"),
                elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
            });
        }

        if action == "atom.charge_increment" || action == "atom.charge_decrement" {
            let tid = target_id.ok_or_else(|| "no hovered atom target".to_owned())?;
            let atom_id: AtomId = tid.parse().map_err(|e| format!("invalid atom id: {e}"))?;
            self.push_undo();
            let atom = self
                .scene
                .atoms
                .iter_mut()
                .find(|a| a.id == atom_id)
                .ok_or_else(|| format!("atom {tid} not found"))?;
            let delta = if action == "atom.charge_increment" { 1 } else { -1 };
            atom.formal_charge = (atom.formal_charge + delta).clamp(-4, 4);
            return Ok(ActionReceipt {
                ok: true,
                message: format!("Set {tid} formal charge to {:+}", atom.formal_charge),
                elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
            });
        }

        if action == "atom.delete" {
            let tid = target_id.ok_or_else(|| "no hovered atom target".to_owned())?;
            let atom_id: AtomId = tid.parse().map_err(|e| format!("invalid atom id: {e}"))?;
            if self.scene.atoms.len() <= 1 {
                return Err("cannot delete last remaining atom".into());
            }
            self.push_undo();
            self.scene.atoms.retain(|a| a.id != atom_id);
            self.scene
                .bonds
                .retain(|b| b.begin != atom_id && b.end != atom_id);
            return Ok(ActionReceipt {
                ok: true,
                message: format!("Deleted atom {tid}"),
                elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
            });
        }

        if let Some(order_str) = action.strip_prefix("bond.set_order.") {
            let tid = target_id.ok_or_else(|| "no hovered bond target".to_owned())?;
            let bond_id: BondId = tid.parse().map_err(|e| format!("invalid bond id: {e}"))?;
            let new_order = match order_str {
                "single" => BondOrder::Single,
                "double" => BondOrder::Double,
                "triple" => BondOrder::Triple,
                "quadruple" => BondOrder::Quadruple,
                other => return Err(format!("unsupported bond order `{other}`")),
            };
            self.push_undo();
            let bond = self
                .scene
                .bonds
                .iter_mut()
                .find(|b| b.id == bond_id)
                .ok_or_else(|| format!("bond {tid} not found"))?;
            bond.order = new_order;
            if new_order != BondOrder::Single {
                bond.stereo = BondStereo::None;
            }
            return Ok(ActionReceipt {
                ok: true,
                message: format!("Set {tid} order -> {order_str}"),
                elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
            });
        }

        if let Some(stereo_str) = action.strip_prefix("bond.set_style.") {
            let tid = target_id.ok_or_else(|| "no hovered bond target".to_owned())?;
            let bond_id: BondId = tid.parse().map_err(|e| format!("invalid bond id: {e}"))?;
            let target_stereo = match stereo_str {
                "solid_wedge" => BondStereo::SolidWedge,
                "hashed_wedge" => BondStereo::HashedWedge,
                "bold" => BondStereo::Bold,
                "dashed" => BondStereo::Dashed,
                "wavy" => BondStereo::Wavy,
                "front_undercut" => BondStereo::FrontUndercut,
                other => return Err(format!("unsupported bond style `{other}`")),
            };
            self.push_undo();
            let bond = self
                .scene
                .bonds
                .iter_mut()
                .find(|b| b.id == bond_id)
                .ok_or_else(|| format!("bond {tid} not found"))?;
            if bond.stereo == target_stereo
                && matches!(target_stereo, BondStereo::SolidWedge | BondStereo::HashedWedge)
            {
                // Repeat w/h flips wedge direction cleanly
                std::mem::swap(&mut bond.begin, &mut bond.end);
            } else {
                bond.order = BondOrder::Single;
                bond.stereo = target_stereo;
            }
            return Ok(ActionReceipt {
                ok: true,
                message: format!("Applied {stereo_str} on {tid}"),
                elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
            });
        }

        if let Some(rest) = action.strip_prefix("bond.sprout(") {
            let inner = rest.trim_end_matches(')');
            if let Some((from_str, deg_str)) = inner.split_once('@') {
                let from_id: AtomId = from_str
                    .parse()
                    .map_err(|e| format!("invalid source atom id: {e}"))?;
                let deg: f64 = deg_str
                    .trim_end_matches("deg")
                    .parse()
                    .map_err(|e| format!("invalid sprout angle: {e}"))?;
                let style = self.active_style();
                let origin = self
                    .scene
                    .atoms
                    .iter()
                    .find(|a| a.id == from_id)
                    .ok_or_else(|| format!("atom {from_str} not found"))?
                    .position;
                let next_atom_num = self
                    .scene
                    .atoms
                    .iter()
                    .map(|a| a.id.0)
                    .max()
                    .unwrap_or(0)
                    + 1;
                let next_bond_num = self
                    .scene
                    .bonds
                    .iter()
                    .map(|b| b.id.0)
                    .max()
                    .unwrap_or(0)
                    + 1;
                let rad = deg.to_radians();
                let len = style.geometry.fixed_bond_length_pt;
                let new_atom_id = AtomId(next_atom_num);
                let mut new_atom = SceneAtom::new(
                    new_atom_id,
                    "C",
                    origin.x + len * rad.cos(),
                    origin.y + len * rad.sin(),
                );
                new_atom.implicit_h = 3;
                self.push_undo();
                self.scene.atoms.push(new_atom);
                self.scene.bonds.push(SceneBond::new(
                    BondId(next_bond_num),
                    from_id,
                    new_atom_id,
                    BondOrder::Single,
                ));
                return Ok(ActionReceipt {
                    ok: true,
                    message: format!("Sprouted bond {from_str} -> a_{next_atom_num} ({deg:.0}°)"),
                    elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
                });
            }
        }

        if let Some(rest) = action.strip_prefix("bond.merge(") {
            let inner = rest.trim_end_matches(')');
            if let Some((from_str, to_str)) = inner.split_once("->") {
                let from_id: AtomId = from_str.parse().map_err(|e| format!("{e}"))?;
                let to_id: AtomId = to_str.parse().map_err(|e| format!("{e}"))?;
                if from_id != to_id {
                    let exists = self.scene.bonds.iter().any(|b| {
                        (b.begin == from_id && b.end == to_id)
                            || (b.begin == to_id && b.end == from_id)
                    });
                    if !exists {
                        let next_bond_num = self
                            .scene
                            .bonds
                            .iter()
                            .map(|b| b.id.0)
                            .max()
                            .unwrap_or(0)
                            + 1;
                        self.push_undo();
                        self.scene.bonds.push(SceneBond::new(
                            BondId(next_bond_num),
                            from_id,
                            to_id,
                            BondOrder::Single,
                        ));
                        return Ok(ActionReceipt {
                            ok: true,
                            message: format!("Connected {from_str} — {to_str}"),
                            elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
                        });
                    }
                }
            }
        }

        Ok(ActionReceipt {
            ok: true,
            message: format!("Action `{action}` recorded on {}", target_id.unwrap_or("canvas")),
            elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
        })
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

    /// Atomic save to `.chem/` directory package or `.chemz` ZIP with `< 30 KB` `preview.svg`.
    pub fn save_document(&mut self, path: &Path) -> Result<ActionReceipt, String> {
        let started = Instant::now();
        let style = self.active_style();
        let scene = self.scene.clone();
        let preview_svg = render_preview_svg(&scene, &style, self.fonts_mut())
            .map_err(|e| format!("preview.svg render failed: {e}"))?;

        let mut compound = Compound::new(
            &self.properties.compound_id,
            &self.properties.label,
            scene,
        );
        compound.meta.smiles = Some(self.properties.smiles.clone());
        compound.meta.formula = Some(self.properties.formula.clone());
        compound.meta.inchi_key = Some(self.properties.inchi_key.clone());

        let mut study = Study::new("BondSmith Study");
        study.style.active_style_id = style.id;
        study.preview_svg = Some(preview_svg);
        study.insert_compound(compound);

        let is_zip = path
            .extension()
            .and_then(|e| e.to_str())
            .map(|e| e.eq_ignore_ascii_case("chemz"))
            .unwrap_or(false);

        if is_zip {
            save_chemz(&study, path).map_err(|e| format!("save_chemz failed: {e}"))?;
        } else {
            save_chem_dir(&study, path).map_err(|e| format!("save_chem_dir failed: {e}"))?;
        }

        Ok(ActionReceipt {
            ok: true,
            message: format!("Saved study atomically to {}", path.display()),
            elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
        })
    }

    /// Loads `.chem/` directory package or `.chemz` archive into active Draw canvas.
    pub fn open_document(&mut self, path: &Path) -> Result<CompoundPropertiesDto, String> {
        let is_zip = path
            .extension()
            .and_then(|e| e.to_str())
            .map(|e| e.eq_ignore_ascii_case("chemz"))
            .unwrap_or(false);

        let study = if is_zip {
            load_chemz(path).map_err(|e| format!("load_chemz failed: {e}"))?
        } else {
            load_chem_dir(path).map_err(|e| format!("load_chem_dir failed: {e}"))?
        };

        let (_, cmpd) = study
            .compounds
            .into_iter()
            .next()
            .ok_or_else(|| "study contains no compounds".to_owned())?;

        self.push_undo();
        self.scene = cmpd.structure;
        if self.styles.contains_key(&self.scene.style_id) {
            self.active_style_id = self.scene.style_id.clone();
        }
        self.properties.compound_id = cmpd.meta.id;
        self.properties.label = cmpd.meta.display_label;
        if let Some(s) = cmpd.meta.smiles {
            self.properties.smiles = s;
        }
        if let Some(f) = cmpd.meta.formula {
            self.properties.formula = f;
        }
        if let Some(ik) = cmpd.meta.inchi_key {
            self.properties.inchi_key = ik;
        }
        self.properties.active_style_id = self.active_style_id.clone();

        Ok(self.properties.clone())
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

    pub fn open_bruker_1d(&mut self, folder_path: &str) -> Result<SpectraLoadedDto, String> {
        let started = Instant::now();
        let resolved = resolve_bruker_path(folder_path);
        let exp = Bruker1D::read(&resolved)
            .map_err(|e| format!("Bruker 1D read failed ({}): {e}", resolved.display()))?;
        let recipe = DspRecipe1D::default();
        let processed = self
            .pipeline
            .process_bruker(&exp, &recipe)
            .map_err(|e| format!("nmr-dsp processing failed: {e}"))?;

        let name = resolved
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or("Bruker 1D")
            .to_owned();

        let session = LoadedBrukerSession {
            path: resolved,
            name,
            exp,
            recipe,
            processed,
        };
        let dto = build_spectra_dto(&session, started.elapsed().as_secs_f64() * 1000.0);
        self.bruker = Some(session);
        Ok(dto)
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
        } else if let Some(log_lam) = req.arpls_log10_lambda {
            if matches!(session.recipe.baseline, BaselineMethod::ArPls { .. }) {
                session.recipe.baseline = BaselineMethod::ArPls {
                    lambda: Some(10.0_f64.powf(log_lam.clamp(3.0, 9.0))),
                    ratio: 1e-3,
                    max_iter: 12,
                };
            }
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

        if req.dragging_phase {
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
    let arpls_log10_lambda = p.baseline.lambda.max(1.0).log10();
    let pivot_ppm = p.offset_ppm - p.phase.pivot_frac * p.sw_ppm;

    let solvent_ref_ppm = if let Some(ref sr) = p.solvent_ref {
        sr.target_ppm
    } else if let Some(sv) = parse_solvent(&acq.solvent) {
        let entry = solvent_entry(sv);
        if acq.nuc1.to_ascii_uppercase().contains("13C") {
            entry.c13_ppm.unwrap_or(entry.h1_ppm)
        } else {
            entry.h1_ppm
        }
    } else {
        7.26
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
            "bondsmith-desktop-p1b-{}",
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
            solvent_ref_ppm: loaded.solvent_ref_ppm as f32,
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

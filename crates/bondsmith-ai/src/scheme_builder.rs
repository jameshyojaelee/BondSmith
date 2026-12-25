//! Declarative reaction-scheme builder, RDKit CoordGen molecule placement, and
//! scene styling/annotation mutators producing validated `v0.2` [`SceneGraph`]s.

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use chem_model::{
    ArrowId, ArrowKind, AtomBadge, AtomId, BondId, BondOrder, BondStereo, ChemStamp, ChemStampKind,
    JournalStyle, Point2D, RadicalLobe, RichText, RingFill, RingFillId, SceneAtom, SceneBond,
    SceneGraph, SchemeArrow, SchemeShape, SchemeShapeKind, ShapeId, StampId, TextAlign, TextBox,
    TextBoxId,
};
use chem_rdkit_bridge::mass::element_symbol;
use chem_rdkit_bridge::{
    Atom2D, Bond2D, BondKind, BondStereo as BridgeBondStereo, ChiralTag, CipLabel, Layout,
    Molecule2D, StereoElement, StereoKind, StereoSpecified, WedgeKind,
};
use serde::{Deserialize, Serialize};

use crate::error::AiError;

fn atomic_number_for_symbol(raw: &str) -> u8 {
    let trimmed = raw.trim();
    if trimmed.is_empty() || trimmed == "*" || trimmed == "R" {
        return 0;
    }
    if trimmed == "D" || trimmed == "T" {
        return 1;
    }
    for z in 1u8..=118u8 {
        if let Some(sym) = element_symbol(z)
            && sym.eq_ignore_ascii_case(trimmed)
        {
            return z;
        }
    }
    0
}

fn scene_median_bond_len(scene: &SceneGraph) -> f64 {
    let by_id: BTreeMap<AtomId, Point2D> =
        scene.atoms.iter().map(|a| (a.id, a.position)).collect();
    let mut lens: Vec<f64> = scene
        .bonds
        .iter()
        .filter_map(|b| {
            let p1 = by_id.get(&b.begin)?;
            let p2 = by_id.get(&b.end)?;
            let d = (p2.x - p1.x).hypot(p2.y - p1.y);
            (d.is_finite() && d > 1e-4).then_some(d)
        })
        .collect();
    if lens.is_empty() {
        return 14.4;
    }
    lens.sort_by(f64::total_cmp);
    lens[lens.len() / 2]
}

fn count_connected_fragments(n_atoms: usize, bonds: &[(usize, usize)]) -> u32 {
    if n_atoms == 0 {
        return 0;
    }
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n_atoms];
    for &(a, b) in bonds {
        if a < n_atoms && b < n_atoms {
            adj[a].push(b);
            adj[b].push(a);
        }
    }
    let mut visited = vec![false; n_atoms];
    let mut comps = 0u32;
    let mut q = VecDeque::new();
    for start in 0..n_atoms {
        if visited[start] {
            continue;
        }
        comps += 1;
        visited[start] = true;
        q.push_back(start);
        while let Some(u) = q.pop_front() {
            for &v in &adj[u] {
                if !visited[v] {
                    visited[v] = true;
                    q.push_back(v);
                }
            }
        }
    }
    comps
}

/// Converts a pure-Rust [`SceneGraph`] into a [`Molecule2D`] compatible with all downstream
/// chemistry, mass/HRMS, NMR, medchem, and scheme-builder tools when native RDKit is absent.
#[must_use]
pub fn scene_to_molecule2d_fallback(scene: &SceneGraph, smiles_hint: Option<&str>) -> Molecule2D {
    let scale = 1.0 / scene_median_bond_len(scene);
    let mut id_to_idx: BTreeMap<AtomId, usize> = BTreeMap::new();
    for (i, a) in scene.atoms.iter().enumerate() {
        id_to_idx.insert(a.id, i);
    }

    let mut aromatic_atoms = vec![false; scene.atoms.len()];
    let mut bond_pairs: Vec<(usize, usize)> = Vec::with_capacity(scene.bonds.len());
    for b in &scene.bonds {
        if let (Some(&ia), Some(&ib)) = (id_to_idx.get(&b.begin), id_to_idx.get(&b.end)) {
            bond_pairs.push((ia, ib));
            if b.order == BondOrder::Aromatic {
                aromatic_atoms[ia] = true;
                aromatic_atoms[ib] = true;
            }
        }
    }

    let canonical_smiles = chem_model::naming::scene_to_smiles(scene)
        .or_else(|| smiles_hint.map(|s| s.trim().to_owned()))
        .unwrap_or_default();

    let (atom_cips, bond_cips) = if !canonical_smiles.is_empty() {
        chem_model::naming::smiles_cip_labels(&canonical_smiles)
            .or_else(|| smiles_hint.and_then(chem_model::naming::smiles_cip_labels))
            .unwrap_or_default()
    } else {
        (Vec::new(), Vec::new())
    };
    let atom_cip_map: BTreeMap<usize, CipLabel> = atom_cips
        .into_iter()
        .map(|(i, c)| (i, CipLabel::from(c.to_string())))
        .collect();
    let bond_cip_map: BTreeMap<usize, CipLabel> = bond_cips
        .into_iter()
        .map(|(i, c)| (i, CipLabel::from(c.to_string())))
        .collect();

    let mut atoms = Vec::with_capacity(scene.atoms.len());
    let mut stereo = Vec::new();
    let mut net_charge = 0i32;

    for (i, a) in scene.atoms.iter().enumerate() {
        let mut z = atomic_number_for_symbol(&a.element);
        let mut iso = a.isotope.unwrap_or(0);
        if a.element.trim() == "D" && iso == 0 {
            iso = 2;
        } else if a.element.trim() == "T" && iso == 0 {
            iso = 3;
        }
        let symbol = if z == 0 {
            a.element.clone()
        } else {
            element_symbol(z).unwrap_or(&a.element).to_owned()
        };
        if symbol == "*" {
            z = 0;
        }
        let cip = a
            .cip
            .as_deref()
            .filter(|s| !s.is_empty())
            .map(|s| CipLabel::from(s.to_owned()))
            .or_else(|| atom_cip_map.get(&i).cloned());
        if let Some(ref lbl) = cip {
            stereo.push(StereoElement {
                kind: StereoKind::Atom,
                index: i as u32,
                specified: StereoSpecified::Specified,
                cip: Some(lbl.clone()),
            });
        }
        let fc = i32::from(a.formal_charge);
        net_charge += fc;
        atoms.push(Atom2D {
            idx: i as u32,
            symbol,
            atomic_num: z,
            isotope: iso,
            formal_charge: fc,
            num_hs: u32::from(a.implicit_h),
            num_radical_electrons: u32::from(a.radical_electrons),
            aromatic: aromatic_atoms[i],
            x: a.position.x * scale,
            y: a.position.y * scale,
            cip,
            chiral_tag: ChiralTag::None,
        });
    }

    let mut bonds = Vec::with_capacity(scene.bonds.len());
    for (i, b) in scene.bonds.iter().enumerate() {
        let (Some(&ia), Some(&ib)) = (id_to_idx.get(&b.begin), id_to_idx.get(&b.end)) else {
            continue;
        };
        let kind = match b.order {
            BondOrder::Single => BondKind::Single,
            BondOrder::Double => BondKind::Double,
            BondOrder::Triple => BondKind::Triple,
            BondOrder::Quadruple => BondKind::Quadruple,
            BondOrder::Aromatic => BondKind::Aromatic,
        };
        let wedge = match b.stereo {
            BondStereo::SolidWedge => WedgeKind::Wedge,
            BondStereo::HashedWedge => WedgeKind::Hash,
            BondStereo::Wavy => WedgeKind::Wavy,
            BondStereo::None
            | BondStereo::Bold
            | BondStereo::Dashed
            | BondStereo::FrontUndercut => WedgeKind::None,
        };
        let cip = b
            .cip
            .as_deref()
            .filter(|s| !s.is_empty())
            .map(|s| CipLabel::from(s.to_owned()))
            .or_else(|| bond_cip_map.get(&i).cloned());
        let bond_stereo = match cip.as_ref() {
            Some(CipLabel::E) => BridgeBondStereo::E,
            Some(CipLabel::Z) => BridgeBondStereo::Z,
            _ => BridgeBondStereo::None,
        };
        if let Some(ref lbl) = cip {
            stereo.push(StereoElement {
                kind: StereoKind::Bond,
                index: i as u32,
                specified: StereoSpecified::Specified,
                cip: Some(lbl.clone()),
            });
        }
        bonds.push(Bond2D {
            idx: i as u32,
            begin: ia as u32,
            end: ib as u32,
            kind,
            aromatic: b.order == BondOrder::Aromatic,
            wedge,
            cip,
            stereo: bond_stereo,
            crossed: b.order == BondOrder::Double && b.stereo == BondStereo::Wavy,
        });
    }

    let num_fragments = count_connected_fragments(atoms.len(), &bond_pairs);
    let mut mol = Molecule2D {
        abi: 1,
        layout: Layout::Input,
        canonical_smiles,
        inchi: None,
        inchikey: None,
        inchi_return_code: -1,
        inchi_message: Some("Pure-Rust engine (optional RDKit bridge not installed)".to_owned()),
        rdkit_formula: String::new(),
        rdkit_avg_mw: 0.0,
        rdkit_exact_mw: 0.0,
        net_charge,
        num_fragments,
        stereo,
        atoms,
        bonds,
        molblock_v3000: String::new(),
    };
    let comp = mol.composition();
    mol.rdkit_formula = comp.hill_formula();
    mol.rdkit_avg_mw = comp.average_mass().unwrap_or(0.0);
    mol.rdkit_exact_mw = comp.monoisotopic_mass().unwrap_or(0.0);
    mol
}

/// Parses a SMILES string into a 2D [`Molecule2D`], using native RDKit + CoordGen when available
/// and seamlessly falling back to BondSmith's pure-Rust depictor (`chem_model::naming::scene_from_smiles`)
/// when the optional native RDKit library is not installed.
///
/// When RDKit *is* loaded, RDKit's sanitization/parse error is returned directly (never bypassed).
pub fn smiles_to_molecule2d_with_bridge(
    smiles: &str,
    bridge: Option<&chem_rdkit_bridge::RdkitBridge>,
) -> Result<Molecule2D, AiError> {
    let trimmed = smiles.trim();
    if trimmed.is_empty() {
        return Err(AiError::Chemistry("SMILES string must not be empty".to_owned()));
    }
    if let Some(rd) = bridge {
        return rd
            .from_smiles(trimmed)
            .map_err(|e| AiError::Chemistry(format!("RDKit SMILES parse failed: {e}")));
    }
    let dep = chem_model::naming::scene_from_smiles(trimmed, "acs_journal_14_4pt", 14.4)
        .ok_or_else(|| {
            AiError::Chemistry(format!(
                "invalid SMILES `{trimmed}`: could not parse or depict in pure-Rust engine"
            ))
        })?;
    if dep.scene.atoms.is_empty() {
        return Err(AiError::Chemistry(format!(
            "SMILES `{trimmed}` produced an empty structure"
        )));
    }
    Ok(scene_to_molecule2d_fallback(&dep.scene, Some(trimmed)))
}

/// Convenience wrapper for [`smiles_to_molecule2d_with_bridge`] that probes the global RDKit
/// bridge once and falls back to the pure-Rust SMILES depictor when RDKit is unavailable.
pub fn smiles_to_molecule2d(smiles: &str) -> Result<Molecule2D, AiError> {
    let bridge = chem_rdkit_bridge::bridge().ok();
    smiles_to_molecule2d_with_bridge(smiles, bridge)
}

/// Parses a V2000/V3000 molblock into a [`Molecule2D`], using native RDKit when available and
/// falling back to `chem_model::import::import_mol` when RDKit is unavailable.
pub fn molblock_to_molecule2d(molblock: &str) -> Result<Molecule2D, AiError> {
    if let Ok(rd) = chem_rdkit_bridge::bridge() {
        return rd
            .properties_from_molblock(molblock)
            .map_err(|e| AiError::Chemistry(format!("RDKit molblock parse failed: {e}")));
    }
    let scene = chem_model::import::import_mol(molblock)
        .map_err(|e| AiError::Chemistry(format!("molblock parse failed: {e}")))?;
    if scene.atoms.is_empty() {
        return Err(AiError::Chemistry("molblock contains no atoms".to_owned()));
    }
    Ok(scene_to_molecule2d_fallback(&scene, None))
}

/// Converts an RDKit [`Molecule2D`] (Y-up, ~1.0 bond length) into `(atoms, bonds)` scaled to
/// `style.geometry.fixed_bond_length_pt` and centered at `(0, 0)`.
pub fn molecule_to_fragment(
    mol: &Molecule2D,
    style: &JournalStyle,
    next_atom_id: &mut u64,
    next_bond_id: &mut u64,
    color: Option<&str>,
) -> (Vec<SceneAtom>, Vec<SceneBond>, (Point2D, Point2D)) {
    let target_len = style.geometry.fixed_bond_length_pt;
    let scale = median_rdkit_bond_len(mol)
        .filter(|&d| d > 1e-4)
        .map(|d| target_len / d)
        .unwrap_or(target_len);

    let (cx, cy) = if mol.atoms.is_empty() {
        (0.0, 0.0)
    } else {
        let mut min_x = f64::INFINITY;
        let mut max_x = f64::NEG_INFINITY;
        let mut min_y = f64::INFINITY;
        let mut max_y = f64::NEG_INFINITY;
        for a in &mol.atoms {
            min_x = min_x.min(a.x);
            max_x = max_x.max(a.x);
            min_y = min_y.min(a.y);
            max_y = max_y.max(a.y);
        }
        (0.5 * (min_x + max_x), 0.5 * (min_y + max_y))
    };

    let mut idx_to_id = BTreeMap::new();
    let mut atoms = Vec::with_capacity(mol.atoms.len());
    let mut min_x = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut min_y = f64::INFINITY;
    let mut max_y = f64::NEG_INFINITY;

    for a in &mol.atoms {
        let aid = AtomId(*next_atom_id);
        *next_atom_id += 1;
        idx_to_id.insert(a.idx, aid);

        let x = (a.x - cx) * scale;
        let y = (a.y - cy) * scale;
        min_x = min_x.min(x);
        max_x = max_x.max(x);
        min_y = min_y.min(y);
        max_y = max_y.max(y);

        let mut sa = SceneAtom::new(aid, a.symbol.clone(), x, y);
        if a.isotope > 0 {
            sa.isotope = Some(a.isotope);
        }
        sa.formal_charge = a.formal_charge.clamp(i8::MIN as i32, i8::MAX as i32) as i8;
        sa.implicit_h = a.num_hs.min(u8::MAX as u32) as u8;
        sa.radical_electrons = a.num_radical_electrons.min(u8::MAX as u32) as u8;
        sa.cip = a.cip.clone().map(String::from);
        sa.color = color.map(ToOwned::to_owned);
        atoms.push(sa);
    }

    let mut bonds = Vec::with_capacity(mol.bonds.len());
    for b in &mol.bonds {
        let Some(&begin) = idx_to_id.get(&b.begin) else {
            continue;
        };
        let Some(&end) = idx_to_id.get(&b.end) else {
            continue;
        };
        if begin == end {
            continue;
        }
        let bid = BondId(*next_bond_id);
        *next_bond_id += 1;
        let order = match b.kind {
            BondKind::Double => BondOrder::Double,
            BondKind::Triple => BondOrder::Triple,
            BondKind::Quadruple => BondOrder::Quadruple,
            BondKind::Aromatic => BondOrder::Aromatic,
            _ => BondOrder::Single,
        };
        let mut sb = SceneBond::new(bid, begin, end, order);
        sb.stereo = match b.wedge {
            WedgeKind::Wedge => BondStereo::SolidWedge,
            WedgeKind::Hash => BondStereo::HashedWedge,
            WedgeKind::Wavy => BondStereo::Wavy,
            WedgeKind::None => BondStereo::None,
        };
        sb.cip = b.cip.clone().map(String::from);
        sb.color = color.map(ToOwned::to_owned);
        bonds.push(sb);
    }

    let bounds = if atoms.is_empty() {
        (Point2D::new(0.0, 0.0), Point2D::new(0.0, 0.0))
    } else {
        let pad = target_len * 0.45;
        (
            Point2D::new(min_x - pad, min_y - pad),
            Point2D::new(max_x + pad, max_y + pad),
        )
    };
    (atoms, bonds, bounds)
}

fn median_rdkit_bond_len(mol: &Molecule2D) -> Option<f64> {
    let by_idx: BTreeMap<u32, (f64, f64)> = mol.atoms.iter().map(|a| (a.idx, (a.x, a.y))).collect();
    let mut lens = Vec::with_capacity(mol.bonds.len());
    for b in &mol.bonds {
        if let (Some(&(x1, y1)), Some(&(x2, y2))) = (by_idx.get(&b.begin), by_idx.get(&b.end)) {
            let d = (x2 - x1).hypot(y2 - y1);
            if d.is_finite() && d > 1e-4 {
                lens.push(d);
            }
        }
    }
    if lens.is_empty() {
        return None;
    }
    lens.sort_by(f64::total_cmp);
    Some(lens[lens.len() / 2])
}

/// Computes next unused numeric IDs across every entity collection in `scene`.
#[derive(Clone, Copy, Debug)]
pub struct NextIds {
    pub atom: u64,
    pub bond: u64,
    pub arrow: u64,
    pub text_box: u64,
    pub shape: u64,
    pub stamp: u64,
    pub ring_fill: u64,
}

impl NextIds {
    #[must_use]
    pub fn from_scene(scene: &SceneGraph) -> Self {
        let atom = scene
            .atoms
            .iter()
            .map(|a| a.id.raw())
            .max()
            .unwrap_or(0)
            + 1;
        let bond = scene
            .bonds
            .iter()
            .map(|b| b.id.raw())
            .chain(scene.ring_crossing_bonds.iter().map(|b| b.id.raw()))
            .max()
            .unwrap_or(0)
            + 1;
        let arrow = scene
            .arrows
            .iter()
            .map(|a| a.id.raw())
            .max()
            .unwrap_or(0)
            + 1;
        let text_box = scene
            .text_boxes
            .iter()
            .map(|t| t.id.raw())
            .max()
            .unwrap_or(0)
            + 1;
        let shape = scene
            .shapes
            .iter()
            .map(|s| s.id.raw())
            .max()
            .unwrap_or(0)
            + 1;
        let stamp = scene
            .stamps
            .iter()
            .map(|s| s.id.raw())
            .max()
            .unwrap_or(0)
            + 1;
        let ring_fill = scene
            .ring_fills
            .iter()
            .map(|r| r.id.raw())
            .max()
            .unwrap_or(0)
            + 1;
        Self {
            atom,
            bond,
            arrow,
            text_box,
            shape,
            stamp,
            ring_fill,
        }
    }
}

/// Inserts a RDKit molecule into `scene` cleanly without overlapping existing geometry.
/// Returns the added [`AtomId`]s and placement center `(x, y)` in `pt`.
pub fn add_molecule_to_scene(
    scene: &mut SceneGraph,
    mol: &Molecule2D,
    position: Option<(f64, f64)>,
    label: Option<&str>,
    color: Option<&str>,
    style: &JournalStyle,
) -> Result<(Vec<AtomId>, Point2D), AiError> {
    let mut ids = NextIds::from_scene(scene);
    let (mut atoms, bonds, (frag_min, frag_max)) =
        molecule_to_fragment(mol, style, &mut ids.atom, &mut ids.bond, color);
    let frag_w = (frag_max.x - frag_min.x).max(style.geometry.fixed_bond_length_pt);

    let center = if let Some((x, y)) = position {
        Point2D::new(x, y)
    } else if let Some((scene_min, scene_max)) = scene.bounding_box() {
        let gap = style.geometry.fixed_bond_length_pt * 2.2;
        Point2D::new(
            scene_max.x + gap + frag_w * 0.5,
            0.5 * (scene_min.y + scene_max.y),
        )
    } else {
        Point2D::new(0.0, 0.0)
    };

    for a in &mut atoms {
        a.position.x += center.x;
        a.position.y += center.y;
    }

    let added_atom_ids: Vec<AtomId> = atoms.iter().map(|a| a.id).collect();
    scene.atoms.extend(atoms);
    scene.bonds.extend(bonds);

    if let Some(lbl) = label.map(str::trim).filter(|s| !s.is_empty()) {
        let below_y = center.y + frag_min.y - style.typography.caption_font_size_pt * 1.1;
        scene.text_boxes.push(TextBox {
            id: TextBoxId(ids.text_box),
            pos: Point2D::new(center.x, below_y),
            content: RichText::from_markup(lbl),
            font_size_pt: style.typography.caption_font_size_pt,
            align: TextAlign::Center,
            bg_fill_hex: None,
            padding_pt: 0.0,
        });
    }

    scene
        .validate()
        .map_err(|e| AiError::Scene(e.to_string()))?;
    Ok((added_atom_ids, center))
}

// ============================================================================
// Declarative Multi-Panel Reaction Scheme Specification
// ============================================================================

/// Declarative JSON input for `build_reaction_scheme`.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ReactionSchemeSpec {
    #[serde(default)]
    pub style_id: Option<String>,
    #[serde(default)]
    pub title: Option<String>,
    #[serde(default)]
    pub title_bar_fill_hex: Option<String>,
    /// Multi-panel layout (each panel can have a header bar, callout box, rows, and caption).
    #[serde(default)]
    pub panels: Vec<SchemePanelSpec>,
    /// Shorthand single-panel rows when `panels` is omitted.
    #[serde(default)]
    pub rows: Vec<SchemeRowSpec>,
    #[serde(default)]
    pub caption: Option<String>,
}

/// One panel in a multi-panel publication scheme.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SchemePanelSpec {
    #[serde(default)]
    pub header: Option<String>,
    #[serde(default)]
    pub header_fill_hex: Option<String>,
    #[serde(default)]
    pub rows: Vec<SchemeRowSpec>,
    #[serde(default)]
    pub callout_box: Option<CalloutBoxSpec>,
    #[serde(default)]
    pub caption: Option<String>,
}

/// Optional callout border around a panel.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CalloutBoxSpec {
    #[serde(default = "default_callout_stroke")]
    pub stroke_hex: String,
    #[serde(default)]
    pub fill_hex: Option<String>,
    #[serde(default = "default_callout_width")]
    pub stroke_width_pt: f64,
    #[serde(default = "default_callout_radius")]
    pub corner_radius_pt: f64,
    #[serde(default)]
    pub top_badge: Option<String>,
}

fn default_callout_stroke() -> String {
    "#c81e32".to_owned()
}
const fn default_callout_width() -> f64 {
    0.85
}
const fn default_callout_radius() -> f64 {
    4.0
}

/// One horizontal row of reaction-scheme items (molecules, arrows, stamps, text).
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SchemeRowSpec {
    #[serde(default)]
    pub items: Vec<SchemeItemSpec>,
    #[serde(default)]
    pub item_gap_pt: Option<f64>,
}

/// Badge specification on an atom index (0-based within the molecule).
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct AtomBadgeSpec {
    pub atom_index: usize,
    #[serde(default = "default_badge_radius")]
    pub radius_pt: f64,
    pub fill_hex: String,
    #[serde(default)]
    pub stroke_hex: Option<String>,
    #[serde(default)]
    pub label: Option<String>,
    #[serde(default)]
    pub label_color_hex: Option<String>,
}

const fn default_badge_radius() -> f64 {
    5.5
}

/// Radical lobe specification on an atom index (0-based within the molecule).
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct RadicalAtomSpec {
    pub atom_index: usize,
    #[serde(default = "default_radical_angle")]
    pub angle_deg: f64,
    #[serde(default = "default_callout_stroke")]
    pub color_hex: String,
    #[serde(default = "default_true")]
    pub show_electron: bool,
}

const fn default_radical_angle() -> f64 {
    90.0
}
const fn default_true() -> bool {
    true
}

/// Translucent ring fill over 0-based atom indices within a molecule.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct RingFillSpec {
    pub atom_indices: Vec<usize>,
    pub fill_hex: String,
    #[serde(default = "default_ring_opacity")]
    pub opacity: f32,
}

const fn default_ring_opacity() -> f32 {
    0.22
}

/// One element placed horizontally along a [`SchemeRowSpec`].
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum SchemeItemSpec {
    Molecule {
        smiles: String,
        #[serde(default)]
        label: Option<String>,
        #[serde(default)]
        color: Option<String>,
        #[serde(default)]
        highlight_atoms: Vec<usize>,
        #[serde(default)]
        highlight_color: Option<String>,
        #[serde(default)]
        bold_bonds: Vec<usize>,
        #[serde(default)]
        badges: Vec<AtomBadgeSpec>,
        #[serde(default)]
        radicals: Vec<RadicalAtomSpec>,
        #[serde(default)]
        ring_fills: Vec<RingFillSpec>,
    },
    Arrow {
        #[serde(default)]
        kind: ArrowKind,
        #[serde(default)]
        length_pt: Option<f64>,
        #[serde(default)]
        above: Option<String>,
        #[serde(default)]
        below: Option<String>,
        #[serde(default)]
        color: Option<String>,
        #[serde(default)]
        width_pt: Option<f64>,
        #[serde(default)]
        fill_hex: Option<String>,
        #[serde(default)]
        control_dy_pt: Option<f64>,
    },
    Stamp {
        kind: ChemStampKind,
        #[serde(default)]
        label: Option<String>,
        #[serde(default)]
        color: Option<String>,
        #[serde(default)]
        fill_hex: Option<String>,
        #[serde(default)]
        scale: Option<f64>,
    },
    Text {
        markup: String,
        #[serde(default)]
        font_size_pt: Option<f64>,
        #[serde(default)]
        bg_fill_hex: Option<String>,
        #[serde(default)]
        padding_pt: Option<f64>,
    },
}

/// Summary returned alongside the compiled [`SceneGraph`].
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct BuiltSchemeSummary {
    pub style_id: String,
    pub panels: usize,
    pub atoms: usize,
    pub bonds: usize,
    pub arrows: usize,
    pub text_boxes: usize,
    pub stamps: usize,
    pub shapes: usize,
    pub ring_fills: usize,
    pub width_pt: f64,
    pub height_pt: f64,
}

enum PreparedItem {
    Molecule {
        atoms: Vec<SceneAtom>,
        bonds: Vec<SceneBond>,
        ring_fills: Vec<RingFill>,
        label: Option<RichText>,
        width: f64,
        height: f64,
        frag_min_y: f64,
    },
    Arrow {
        kind: ArrowKind,
        length: f64,
        above: Option<RichText>,
        below: Option<RichText>,
        color: Option<String>,
        width_pt: Option<f64>,
        fill_hex: Option<String>,
        control_dy_pt: Option<f64>,
        width: f64,
        height: f64,
    },
    Stamp {
        kind: ChemStampKind,
        label: Option<String>,
        color: Option<String>,
        fill_hex: Option<String>,
        scale: f64,
        width: f64,
        height: f64,
    },
    Text {
        content: RichText,
        font_size_pt: f64,
        bg_fill_hex: Option<String>,
        padding_pt: f64,
        width: f64,
        height: f64,
    },
}

impl PreparedItem {
    fn width(&self) -> f64 {
        match self {
            Self::Molecule { width, .. }
            | Self::Arrow { width, .. }
            | Self::Stamp { width, .. }
            | Self::Text { width, .. } => *width,
        }
    }

    fn height(&self) -> f64 {
        match self {
            Self::Molecule { height, .. }
            | Self::Arrow { height, .. }
            | Self::Stamp { height, .. }
            | Self::Text { height, .. } => *height,
        }
    }
}

/// Compiles a declarative [`ReactionSchemeSpec`] into an auto-spaced, zero-overlap `v0.2`
/// [`SceneGraph`] using `chem-rdkit-bridge` CoordGen layouts when available, or BondSmith's
/// pure-Rust SMILES depictor when RDKit is not installed.
pub fn build_reaction_scheme(
    spec: &ReactionSchemeSpec,
    style: &JournalStyle,
) -> Result<(SceneGraph, BuiltSchemeSummary), AiError> {
    let bridge = chem_rdkit_bridge::bridge().ok();

    let panels: Vec<SchemePanelSpec> = if !spec.panels.is_empty() {
        spec.panels.clone()
    } else if !spec.rows.is_empty() {
        vec![SchemePanelSpec {
            header: None,
            header_fill_hex: None,
            rows: spec.rows.clone(),
            callout_box: None,
            caption: spec.caption.clone(),
        }]
    } else {
        return Err(AiError::InvalidArgs {
            tool: "build_reaction_scheme".to_owned(),
            message: "provide at least one entry in `panels` or `rows`".to_owned(),
        });
    };

    let total_items: usize = panels
        .iter()
        .flat_map(|p| p.rows.iter())
        .map(|r| r.items.len())
        .sum();
    if total_items == 0 {
        return Err(AiError::InvalidArgs {
            tool: "build_reaction_scheme".to_owned(),
            message: "reaction scheme rows/panels produced 0 items; provide at least one item in `rows[].items`".to_owned(),
        });
    }

    let mut scene = SceneGraph::new(&style.id);
    let mut ids = NextIds::from_scene(&scene);
    let bond_len = style.geometry.fixed_bond_length_pt;
    let cap_pt = style.typography.caption_font_size_pt;
    let default_item_gap = bond_len * 1.15;
    let row_gap = bond_len * 2.0;
    let panel_gap = bond_len * 2.6;
    let pad = bond_len * 0.9;

    // Cursor Y decreases downward in Y-up scientific coordinate space (top panel at highest Y).
    let mut cursor_y = 0.0_f64;
    let mut global_max_x = 0.0_f64;

    // Defer top-level title bar until we know total width.
    let title_top_y = cursor_y;
    let has_title = spec.title.as_deref().is_some_and(|t| !t.trim().is_empty());
    let title_h = cap_pt * 2.1;
    if has_title {
        cursor_y -= title_h + bond_len * 0.9;
    }

    for panel in &panels {
        let panel_top_y = cursor_y;
        let mut panel_y = cursor_y;
        let mut panel_max_x = 0.0_f64;
        let mut panel_min_y = panel_y;

        let has_header = panel
            .header
            .as_deref()
            .is_some_and(|h| !h.trim().is_empty());
        let header_h = cap_pt * 1.9;
        let header_y_top = panel_y;
        if has_header {
            panel_y -= header_h + bond_len * 0.8;
        }
        if panel.callout_box.is_some() {
            panel_y -= pad;
        }

        for row in &panel.rows {
            if row.items.is_empty() {
                continue;
            }
            let mut prepared = Vec::with_capacity(row.items.len());
            for item in &row.items {
                prepared.push(prepare_item(item, bridge, style, &mut ids)?);
            }
            let row_h = prepared
                .iter()
                .map(PreparedItem::height)
                .fold(bond_len * 2.0, f64::max);
            let row_center_y = panel_y - row_h * 0.5;
            let gap = row.item_gap_pt.unwrap_or(default_item_gap).max(4.0);
            let mut cursor_x = if panel.callout_box.is_some() { pad } else { 0.0 };

            for pitem in prepared {
                let w = pitem.width();
                let cx = cursor_x + w * 0.5;
                match pitem {
                    PreparedItem::Molecule {
                        mut atoms,
                        bonds,
                        ring_fills,
                        label,
                        frag_min_y,
                        ..
                    } => {
                        for a in &mut atoms {
                            a.position.x += cx;
                            a.position.y += row_center_y;
                        }
                        scene.atoms.extend(atoms);
                        scene.bonds.extend(bonds);
                        scene.ring_fills.extend(ring_fills);
                        if let Some(lbl) = label {
                            scene.text_boxes.push(TextBox {
                                id: TextBoxId(ids.text_box),
                                pos: Point2D::new(cx, row_center_y + frag_min_y - cap_pt * 0.9),
                                content: lbl,
                                font_size_pt: cap_pt,
                                align: TextAlign::Center,
                                bg_fill_hex: None,
                                padding_pt: 0.0,
                            });
                            ids.text_box += 1;
                        }
                    }
                    PreparedItem::Arrow {
                        kind,
                        length,
                        above,
                        below,
                        color,
                        width_pt,
                        fill_hex,
                        control_dy_pt,
                        ..
                    } => {
                        let start = Point2D::new(cx - length * 0.5, row_center_y);
                        let end = Point2D::new(cx + length * 0.5, row_center_y);
                        let control = control_dy_pt
                            .or_else(|| {
                                matches!(
                                    kind,
                                    ArrowKind::CurvedMechanism | ArrowKind::CurvedByproduct
                                )
                                .then_some(length * 0.35)
                            })
                            .map(|dy| Point2D::new(cx, row_center_y + dy));
                        scene.arrows.push(SchemeArrow {
                            id: ArrowId(ids.arrow),
                            kind,
                            start,
                            end,
                            control,
                            color,
                            width_pt,
                            fill_hex,
                            above_label: above,
                            below_label: below,
                            above_offset_pt: 4.5,
                            below_offset_pt: 4.5,
                        });
                        ids.arrow += 1;
                    }
                    PreparedItem::Stamp {
                        kind,
                        label,
                        color,
                        fill_hex,
                        scale,
                        ..
                    } => {
                        scene.stamps.push(ChemStamp {
                            id: StampId(ids.stamp),
                            kind,
                            pos: Point2D::new(cx, row_center_y),
                            scale,
                            color,
                            fill_hex,
                            label,
                        });
                        ids.stamp += 1;
                    }
                    PreparedItem::Text {
                        content,
                        font_size_pt,
                        bg_fill_hex,
                        padding_pt,
                        ..
                    } => {
                        scene.text_boxes.push(TextBox {
                            id: TextBoxId(ids.text_box),
                            pos: Point2D::new(cx, row_center_y),
                            content,
                            font_size_pt,
                            align: TextAlign::Center,
                            bg_fill_hex,
                            padding_pt,
                        });
                        ids.text_box += 1;
                    }
                }
                cursor_x += w + gap;
            }
            let row_end_x = (cursor_x - gap).max(0.0);
            panel_max_x = panel_max_x.max(row_end_x);
            panel_y -= row_h + row_gap;
            panel_min_y = panel_min_y.min(panel_y + row_gap * 0.4);
        }

        if let Some(cap) = panel
            .caption
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
        {
            let cap_y = panel_min_y - cap_pt * 0.9;
            scene.text_boxes.push(TextBox {
                id: TextBoxId(ids.text_box),
                pos: Point2D::new(panel_max_x * 0.5, cap_y),
                content: RichText::from_markup(cap),
                font_size_pt: cap_pt,
                align: TextAlign::Center,
                bg_fill_hex: None,
                padding_pt: 0.0,
            });
            ids.text_box += 1;
            panel_min_y = cap_y - cap_pt;
        }

        let box_right = panel_max_x + if panel.callout_box.is_some() { pad } else { 0.0 };
        let box_bottom = panel_min_y - if panel.callout_box.is_some() { pad } else { 0.0 };

        if let Some(header_text) = panel
            .header
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
        {
            scene.shapes.push(SchemeShape {
                id: ShapeId(ids.shape),
                kind: SchemeShapeKind::HeaderBar {
                    min: Point2D::new(0.0, header_y_top - header_h),
                    max: Point2D::new(box_right.max(120.0), header_y_top),
                    fill_hex: panel
                        .header_fill_hex
                        .clone()
                        .unwrap_or_else(|| "#0f1116".to_owned()),
                    text: RichText::from_markup(header_text),
                },
            });
            ids.shape += 1;
        }

        if let Some(ref cbox) = panel.callout_box {
            let box_top = if has_header {
                header_y_top - header_h - 4.0
            } else {
                panel_top_y
            };
            scene.shapes.push(SchemeShape {
                id: ShapeId(ids.shape),
                kind: SchemeShapeKind::CalloutBox {
                    min: Point2D::new(0.0, box_bottom),
                    max: Point2D::new(box_right.max(120.0), box_top),
                    stroke_hex: cbox.stroke_hex.clone(),
                    fill_hex: cbox.fill_hex.clone(),
                    stroke_width_pt: cbox.stroke_width_pt,
                    corner_radius_pt: cbox.corner_radius_pt,
                    top_badge: cbox.top_badge.as_deref().map(RichText::from_markup),
                },
            });
            ids.shape += 1;
        }

        global_max_x = global_max_x.max(box_right);
        cursor_y = box_bottom - panel_gap;
    }

    if let Some(title) = spec
        .title
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        scene.shapes.push(SchemeShape {
            id: ShapeId(ids.shape),
            kind: SchemeShapeKind::HeaderBar {
                min: Point2D::new(0.0, title_top_y - title_h),
                max: Point2D::new(global_max_x.max(160.0), title_top_y),
                fill_hex: spec
                    .title_bar_fill_hex
                    .clone()
                    .unwrap_or_else(|| "#0f1116".to_owned()),
                text: RichText::from_markup(title),
            },
        });
    }

    scene
        .validate()
        .map_err(|e| AiError::Scene(e.to_string()))?;

    let (width_pt, height_pt) = scene
        .bounding_box()
        .map(|(min, max)| (max.x - min.x, max.y - min.y))
        .unwrap_or((0.0, 0.0));

    let summary = BuiltSchemeSummary {
        style_id: scene.style_id.clone(),
        panels: panels.len(),
        atoms: scene.atoms.len(),
        bonds: scene.bonds.len(),
        arrows: scene.arrows.len(),
        text_boxes: scene.text_boxes.len(),
        stamps: scene.stamps.len(),
        shapes: scene.shapes.len(),
        ring_fills: scene.ring_fills.len(),
        width_pt,
        height_pt,
    };

    Ok((scene, summary))
}

fn prepare_item(
    item: &SchemeItemSpec,
    bridge: Option<&chem_rdkit_bridge::RdkitBridge>,
    style: &JournalStyle,
    ids: &mut NextIds,
) -> Result<PreparedItem, AiError> {
    let bond_len = style.geometry.fixed_bond_length_pt;
    let cap_pt = style.typography.caption_font_size_pt;

    match item {
        SchemeItemSpec::Molecule {
            smiles,
            label,
            color,
            highlight_atoms,
            highlight_color,
            bold_bonds,
            badges,
            radicals,
            ring_fills,
        } => {
            let mol = smiles_to_molecule2d_with_bridge(smiles.trim(), bridge)?;
            let (mut atoms, mut bonds, (min, max)) = molecule_to_fragment(
                &mol,
                style,
                &mut ids.atom,
                &mut ids.bond,
                color.as_deref(),
            );
            let num_atoms = atoms.len();
            let num_bonds = bonds.len();
            let hl_color = highlight_color
                .clone()
                .unwrap_or_else(|| "#c81e32".to_owned());
            for &idx in highlight_atoms {
                let a = atoms.get_mut(idx).ok_or_else(|| AiError::InvalidArgs {
                    tool: "build_reaction_scheme".to_owned(),
                    message: format!(
                        "highlight_atoms index {idx} out of bounds for `{smiles}` ({num_atoms} atoms)"
                    ),
                })?;
                a.color = Some(hl_color.clone());
            }
            for &bidx in bold_bonds {
                let b = bonds.get_mut(bidx).ok_or_else(|| AiError::InvalidArgs {
                    tool: "build_reaction_scheme".to_owned(),
                    message: format!(
                        "bold_bonds index {bidx} out of bounds for `{smiles}` ({num_bonds} bonds)"
                    ),
                })?;
                b.bold = true;
                b.color = Some(hl_color.clone());
            }
            for badge in badges {
                let a = atoms
                    .get_mut(badge.atom_index)
                    .ok_or_else(|| AiError::InvalidArgs {
                        tool: "build_reaction_scheme".to_owned(),
                        message: format!(
                            "badge atom_index {} out of bounds for `{smiles}` ({num_atoms} atoms)",
                            badge.atom_index
                        ),
                    })?;
                a.badge = Some(AtomBadge {
                    radius_pt: badge.radius_pt,
                    fill_hex: badge.fill_hex.clone(),
                    stroke_hex: badge.stroke_hex.clone(),
                    label: badge.label.clone(),
                    label_color_hex: badge.label_color_hex.clone(),
                });
            }
            for rad in radicals {
                let a = atoms
                    .get_mut(rad.atom_index)
                    .ok_or_else(|| AiError::InvalidArgs {
                        tool: "build_reaction_scheme".to_owned(),
                        message: format!(
                            "radical atom_index {} out of bounds for `{smiles}` ({num_atoms} atoms)",
                            rad.atom_index
                        ),
                    })?;
                a.radical_electrons = a.radical_electrons.max(1);
                a.radical_lobe = Some(RadicalLobe {
                    angle_deg: rad.angle_deg,
                    color_hex: rad.color_hex.clone(),
                    show_electron: rad.show_electron,
                });
            }
            let mut rf_out = Vec::new();
            for rf in ring_fills {
                let mut seen_ids = BTreeSet::new();
                let mut atom_ids = Vec::with_capacity(rf.atom_indices.len());
                for &idx in &rf.atom_indices {
                    let atom = atoms.get(idx).ok_or_else(|| AiError::InvalidArgs {
                        tool: "build_reaction_scheme".to_owned(),
                        message: format!(
                            "ring_fill atom index {idx} out of bounds for `{smiles}` ({} atoms)",
                            atoms.len()
                        ),
                    })?;
                    if seen_ids.insert(atom.id) {
                        atom_ids.push(atom.id);
                    }
                }
                if atom_ids.len() < 3 {
                    return Err(AiError::InvalidArgs {
                        tool: "build_reaction_scheme".to_owned(),
                        message: format!(
                            "ring_fill requires at least 3 distinct atom indices (got {})",
                            atom_ids.len()
                        ),
                    });
                }
                rf_out.push(RingFill {
                    id: RingFillId(ids.ring_fill),
                    atom_ids,
                    fill_hex: rf.fill_hex.clone(),
                    opacity: rf.opacity.clamp(0.0, 1.0),
                });
                ids.ring_fill += 1;
            }
            let label_rt = label
                .as_deref()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(RichText::from_markup);
            let (label_max_chars, label_lines) = label_rt
                .as_ref()
                .map(multiline_metrics)
                .unwrap_or((0, 0));
            let label_w = if label_max_chars > 0 {
                (label_max_chars as f64) * cap_pt * 0.56 + 6.0
            } else {
                0.0
            };
            let width = (max.x - min.x).max(label_w).max(bond_len * 1.5);
            let extra_h = if label_lines > 0 {
                (label_lines as f64) * cap_pt * 1.45 + cap_pt * 0.5
            } else {
                0.0
            };
            let height = (max.y - min.y).max(bond_len * 1.5) + extra_h;
            Ok(PreparedItem::Molecule {
                atoms,
                bonds,
                ring_fills: rf_out,
                label: label_rt,
                width,
                height,
                frag_min_y: min.y,
            })
        }
        SchemeItemSpec::Arrow {
            kind,
            length_pt,
            above,
            below,
            color,
            width_pt,
            fill_hex,
            control_dy_pt,
        } => {
            let above_rt = above
                .as_deref()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(RichText::from_markup);
            let below_rt = below
                .as_deref()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(RichText::from_markup);
            let (above_max_chars, above_lines) = above_rt
                .as_ref()
                .map(multiline_metrics)
                .unwrap_or((0, 0));
            let (below_max_chars, below_lines) = below_rt
                .as_ref()
                .map(multiline_metrics)
                .unwrap_or((0, 0));
            let max_chars = above_max_chars.max(below_max_chars);
            let min_for_text = (max_chars as f64) * cap_pt * 0.54 + 12.0;
            let length = length_pt
                .unwrap_or(bond_len * 3.8)
                .max(min_for_text)
                .max(bond_len * 2.4);
            let height = bond_len * 2.4
                + (above_lines as f64) * cap_pt * 1.35
                + (below_lines as f64) * cap_pt * 1.35;
            Ok(PreparedItem::Arrow {
                kind: *kind,
                length,
                above: above_rt,
                below: below_rt,
                color: color.clone(),
                width_pt: *width_pt,
                fill_hex: fill_hex.clone(),
                control_dy_pt: *control_dy_pt,
                width: length,
                height,
            })
        }
        SchemeItemSpec::Stamp {
            kind,
            label,
            color,
            fill_hex,
            scale,
        } => {
            let sc = scale.unwrap_or(1.0).max(0.25);
            let base = match kind {
                ChemStampKind::PhotoCatCycle => bond_len * 2.1,
                ChemStampKind::LightbulbHv => bond_len * 1.6,
                _ => bond_len * 1.1,
            };
            Ok(PreparedItem::Stamp {
                kind: *kind,
                label: label.clone(),
                color: color.clone(),
                fill_hex: fill_hex.clone(),
                scale: sc,
                width: base * sc,
                height: base * sc,
            })
        }
        SchemeItemSpec::Text {
            markup,
            font_size_pt,
            bg_fill_hex,
            padding_pt,
        } => {
            let content = RichText::from_markup(markup);
            let fs = font_size_pt.unwrap_or(cap_pt).max(5.0);
            let pad = padding_pt.unwrap_or(2.0).max(0.0);
            let (max_chars, lines) = multiline_metrics(&content);
            let est_w = (max_chars as f64) * fs * 0.56 + pad * 2.0;
            let est_h = (lines.max(1) as f64) * fs * 1.4 + pad * 2.0;
            Ok(PreparedItem::Text {
                content,
                font_size_pt: fs,
                bg_fill_hex: bg_fill_hex.clone(),
                padding_pt: pad,
                width: est_w.max(bond_len),
                height: est_h,
            })
        }
    }
}

fn multiline_metrics(rt: &RichText) -> (usize, usize) {
    let plain = rt.plain_text();
    let mut max_chars = 0usize;
    let mut lines = 0usize;
    for line in plain.lines() {
        lines += 1;
        max_chars = max_chars.max(line.chars().count());
    }
    if lines == 0 && !plain.is_empty() {
        lines = 1;
        max_chars = plain.chars().count();
    }
    (max_chars, lines)
}

// ============================================================================
// Scene Styling & Annotation Mutator (`style_and_annotate_scene`)
// ============================================================================

/// Declarative mutation operations applied to an existing [`SceneGraph`].
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct StyleAnnotateSpec {
    #[serde(default)]
    pub style_id: Option<String>,
    #[serde(default)]
    pub highlight_atom_indices: Vec<usize>,
    #[serde(default)]
    pub highlight_elements: Vec<String>,
    #[serde(default)]
    pub highlight_bond_indices: Vec<usize>,
    #[serde(default)]
    pub highlight_color: Option<String>,
    #[serde(default)]
    pub bold_bond_indices: Vec<usize>,
    #[serde(default)]
    pub dashed_bond_indices: Vec<usize>,
    #[serde(default)]
    pub badges: Vec<AtomBadgeSpec>,
    #[serde(default)]
    pub ring_fills: Vec<RingFillSpec>,
    #[serde(default)]
    pub add_text_boxes: Vec<AddTextBoxSpec>,
    #[serde(default)]
    pub add_arrows: Vec<AddArrowSpec>,
    #[serde(default)]
    pub add_stamps: Vec<AddStampSpec>,
    #[serde(default)]
    pub add_callout_box: Option<CalloutBoxSpec>,
    #[serde(default)]
    pub align_components_horizontal_gap_pt: Option<f64>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct AddTextBoxSpec {
    pub x: f64,
    pub y: f64,
    pub markup: String,
    #[serde(default = "default_tb_size")]
    pub font_size_pt: f64,
    #[serde(default)]
    pub align: TextAlign,
    #[serde(default)]
    pub bg_fill_hex: Option<String>,
    #[serde(default)]
    pub padding_pt: f64,
}

const fn default_tb_size() -> f64 {
    10.0
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct AddArrowSpec {
    #[serde(default)]
    pub kind: ArrowKind,
    pub start: Point2D,
    pub end: Point2D,
    #[serde(default)]
    pub control: Option<Point2D>,
    #[serde(default)]
    pub color: Option<String>,
    #[serde(default)]
    pub above: Option<String>,
    #[serde(default)]
    pub below: Option<String>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct AddStampSpec {
    pub kind: ChemStampKind,
    pub x: f64,
    pub y: f64,
    #[serde(default = "default_stamp_scale")]
    pub scale: f64,
    #[serde(default)]
    pub color: Option<String>,
    #[serde(default)]
    pub fill_hex: Option<String>,
    #[serde(default)]
    pub label: Option<String>,
}

const fn default_stamp_scale() -> f64 {
    1.0
}

/// Applies styling, highlights, badges, ring fills, annotations, and component alignment to `scene`.
pub fn style_and_annotate_scene(
    scene: &mut SceneGraph,
    spec: &StyleAnnotateSpec,
) -> Result<usize, AiError> {
    let mut changes = 0usize;
    let mut ids = NextIds::from_scene(scene);

    if let Some(ref sid) = spec.style_id {
        scene.style_id = sid.clone();
        changes += 1;
    }

    let hl = spec
        .highlight_color
        .clone()
        .unwrap_or_else(|| "#c81e32".to_owned());

    let num_atoms = scene.atoms.len();
    let num_bonds = scene.bonds.len();

    for &idx in &spec.highlight_atom_indices {
        let a = scene
            .atoms
            .get_mut(idx)
            .ok_or_else(|| AiError::InvalidArgs {
                tool: "style_and_annotate_scene".to_owned(),
                message: format!(
                    "highlight_atom_indices index {idx} out of bounds ({num_atoms} atoms)"
                ),
            })?;
        a.color = Some(hl.clone());
        changes += 1;
    }

    if !spec.highlight_elements.is_empty() {
        for a in &mut scene.atoms {
            if spec
                .highlight_elements
                .iter()
                .any(|el| el.eq_ignore_ascii_case(&a.element))
            {
                a.color = Some(hl.clone());
                changes += 1;
            }
        }
    }

    for &idx in &spec.highlight_bond_indices {
        let b = scene
            .bonds
            .get_mut(idx)
            .ok_or_else(|| AiError::InvalidArgs {
                tool: "style_and_annotate_scene".to_owned(),
                message: format!(
                    "highlight_bond_indices index {idx} out of bounds ({num_bonds} bonds)"
                ),
            })?;
        b.color = Some(hl.clone());
        changes += 1;
    }
    for &idx in &spec.bold_bond_indices {
        let b = scene
            .bonds
            .get_mut(idx)
            .ok_or_else(|| AiError::InvalidArgs {
                tool: "style_and_annotate_scene".to_owned(),
                message: format!(
                    "bold_bond_indices index {idx} out of bounds ({num_bonds} bonds)"
                ),
            })?;
        b.bold = true;
        changes += 1;
    }
    for &idx in &spec.dashed_bond_indices {
        let b = scene
            .bonds
            .get_mut(idx)
            .ok_or_else(|| AiError::InvalidArgs {
                tool: "style_and_annotate_scene".to_owned(),
                message: format!(
                    "dashed_bond_indices index {idx} out of bounds ({num_bonds} bonds)"
                ),
            })?;
        b.dashed_highlight = true;
        changes += 1;
    }

    for badge in &spec.badges {
        let a = scene
            .atoms
            .get_mut(badge.atom_index)
            .ok_or_else(|| AiError::InvalidArgs {
                tool: "style_and_annotate_scene".to_owned(),
                message: format!(
                    "badge atom_index {} out of bounds ({num_atoms} atoms)",
                    badge.atom_index
                ),
            })?;
        a.badge = Some(AtomBadge {
            radius_pt: badge.radius_pt,
            fill_hex: badge.fill_hex.clone(),
            stroke_hex: badge.stroke_hex.clone(),
            label: badge.label.clone(),
            label_color_hex: badge.label_color_hex.clone(),
        });
        changes += 1;
    }

    for rf in &spec.ring_fills {
        let mut seen_ids = BTreeSet::new();
        let mut atom_ids = Vec::with_capacity(rf.atom_indices.len());
        for &idx in &rf.atom_indices {
            let atom = scene.atoms.get(idx).ok_or_else(|| AiError::InvalidArgs {
                tool: "style_and_annotate_scene".to_owned(),
                message: format!(
                    "ring_fill atom index {idx} out of bounds ({} atoms)",
                    scene.atoms.len()
                ),
            })?;
            if seen_ids.insert(atom.id) {
                atom_ids.push(atom.id);
            }
        }
        if atom_ids.len() < 3 {
            return Err(AiError::InvalidArgs {
                tool: "style_and_annotate_scene".to_owned(),
                message: format!(
                    "ring_fill requires at least 3 distinct atom indices (got {})",
                    atom_ids.len()
                ),
            });
        }
        scene.ring_fills.push(RingFill {
            id: RingFillId(ids.ring_fill),
            atom_ids,
            fill_hex: rf.fill_hex.clone(),
            opacity: rf.opacity.clamp(0.0, 1.0),
        });
        ids.ring_fill += 1;
        changes += 1;
    }

    for tb in &spec.add_text_boxes {
        scene.text_boxes.push(TextBox {
            id: TextBoxId(ids.text_box),
            pos: Point2D::new(tb.x, tb.y),
            content: RichText::from_markup(&tb.markup),
            font_size_pt: tb.font_size_pt,
            align: tb.align,
            bg_fill_hex: tb.bg_fill_hex.clone(),
            padding_pt: tb.padding_pt,
        });
        ids.text_box += 1;
        changes += 1;
    }

    for arr in &spec.add_arrows {
        scene.arrows.push(SchemeArrow {
            id: ArrowId(ids.arrow),
            kind: arr.kind,
            start: arr.start,
            end: arr.end,
            control: arr.control,
            color: arr.color.clone(),
            width_pt: None,
            fill_hex: None,
            above_label: arr.above.as_deref().map(RichText::from_markup),
            below_label: arr.below.as_deref().map(RichText::from_markup),
            above_offset_pt: 4.5,
            below_offset_pt: 4.5,
        });
        ids.arrow += 1;
        changes += 1;
    }

    for stm in &spec.add_stamps {
        scene.stamps.push(ChemStamp {
            id: StampId(ids.stamp),
            kind: stm.kind,
            pos: Point2D::new(stm.x, stm.y),
            scale: stm.scale,
            color: stm.color.clone(),
            fill_hex: stm.fill_hex.clone(),
            label: stm.label.clone(),
        });
        ids.stamp += 1;
        changes += 1;
    }

    if let Some(gap) = spec.align_components_horizontal_gap_pt {
        changes += align_connected_components_horizontally(scene, gap.max(4.0));
    }

    if let Some(ref cbox) = spec.add_callout_box {
        let Some((min, max)) = scene.bounding_box() else {
            return Err(AiError::InvalidArgs {
                tool: "style_and_annotate_scene".to_owned(),
                message: "cannot add callout box to an empty scene".to_owned(),
            });
        };
        let pad = 12.0;
        scene.shapes.push(SchemeShape {
            id: ShapeId(ids.shape),
            kind: SchemeShapeKind::CalloutBox {
                min: Point2D::new(min.x - pad, min.y - pad),
                max: Point2D::new(max.x + pad, max.y + pad),
                stroke_hex: cbox.stroke_hex.clone(),
                fill_hex: cbox.fill_hex.clone(),
                stroke_width_pt: cbox.stroke_width_pt,
                corner_radius_pt: cbox.corner_radius_pt,
                top_badge: cbox.top_badge.as_deref().map(RichText::from_markup),
            },
        });
        changes += 1;
    }

    scene
        .validate()
        .map_err(|e| AiError::Scene(e.to_string()))?;
    Ok(changes)
}

fn align_connected_components_horizontally(scene: &mut SceneGraph, gap: f64) -> usize {
    if scene.atoms.is_empty() {
        return 0;
    }
    let id_to_idx: BTreeMap<AtomId, usize> = scene
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| (a.id, i))
        .collect();
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); scene.atoms.len()];
    for b in &scene.bonds {
        if let (Some(&i), Some(&j)) = (id_to_idx.get(&b.begin), id_to_idx.get(&b.end)) {
            adj[i].push(j);
            adj[j].push(i);
        }
    }
    let mut visited = BTreeSet::new();
    let mut components: Vec<Vec<usize>> = Vec::new();
    for start in 0..scene.atoms.len() {
        if !visited.insert(start) {
            continue;
        }
        let mut stack = vec![start];
        let mut comp = Vec::new();
        while let Some(u) = stack.pop() {
            comp.push(u);
            for &v in &adj[u] {
                if visited.insert(v) {
                    stack.push(v);
                }
            }
        }
        components.push(comp);
    }
    if components.len() <= 1 {
        return 0;
    }
    let mut cursor_x = 0.0_f64;
    for comp in &components {
        let mut min_x = f64::INFINITY;
        let mut max_x = f64::NEG_INFINITY;
        let mut min_y = f64::INFINITY;
        let mut max_y = f64::NEG_INFINITY;
        for &idx in comp {
            let p = scene.atoms[idx].position;
            min_x = min_x.min(p.x);
            max_x = max_x.max(p.x);
            min_y = min_y.min(p.y);
            max_y = max_y.max(p.y);
        }
        let dx = cursor_x - min_x;
        let dy = -0.5 * (min_y + max_y);
        for &idx in comp {
            scene.atoms[idx].position.x += dx;
            scene.atoms[idx].position.y += dy;
        }
        cursor_x += (max_x - min_x).max(14.4) + gap;
    }
    components.len()
}

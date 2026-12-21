//! Pure-Rust interactive drawing operations on the canonical `SceneGraph`.
//!
//! Coordinate contract (single boundary conversion):
//! - `SceneGraph` stores molfile **Y-up** coordinates in `pt`.
//! - The Canvas2D UI (and every BSDS hit entry) lives in display **Y-down** space
//!   (`chem_layout::compile_scene` maps `(x, y) -> (x, -y)`).
//! - Every [`DrawOp`] carries display coordinates / display angles; they are converted exactly once
//!   via [`display_to_scene`] / [`display_angle_to_scene`].
//!
//! All authoritative geometry (ring placement, fusion side, sprout direction, zig-zag chains,
//! Kekule double-bond assignment, implicit hydrogens) is computed here. TypeScript only renders
//! the dry-run preview returned by `EngineCore::preview_edit`.

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;
use std::sync::OnceLock;

use chem_model::{
    AtomId, BondId, BondOrder, BondStereo, DoubleBondOffset, Point2D, SceneAtom, SceneBond,
    SceneGraph, SuperatomGroup, SuperatomId, SuperatomSubgraph,
};
use chem_model::{ArrowKind, ChemStampKind};
use chem_rdkit_bridge::Composition;
use serde::{Deserialize, Serialize};

use crate::scheme_ops::{self, AlignMode, SchemeSelection, ShapeTool, StylePatch};

/// Fraction of the bond length within which a new vertex snaps onto an existing atom.
pub const MERGE_FRACTION: f64 = 0.3;

/// Converts a display-space (Y-down) point into scene space (Y-up).
#[must_use]
pub fn display_to_scene(x: f64, y: f64) -> Point2D {
    Point2D::new(x, -y)
}

/// Converts a scene-space (Y-up) point into display space (Y-down).
#[must_use]
pub fn scene_to_display(p: Point2D) -> (f64, f64) {
    (p.x, -p.y)
}

/// Converts a display-space angle (degrees, Y-down) into a scene-space angle (degrees, Y-up).
#[must_use]
pub fn display_angle_to_scene(deg: f64) -> f64 {
    -deg
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RingKind {
    Benzene,
    Cyclohexane,
    Cyclopentane,
    Cyclobutane,
    Cyclopropane,
    Cyclopentadiene,
    Cycloheptane,
    Cyclooctane,
}

impl RingKind {
    #[must_use]
    pub const fn size(self) -> usize {
        match self {
            Self::Benzene | Self::Cyclohexane => 6,
            Self::Cyclopentane | Self::Cyclopentadiene => 5,
            Self::Cyclobutane => 4,
            Self::Cyclopropane => 3,
            Self::Cycloheptane => 7,
            Self::Cyclooctane => 8,
        }
    }

    /// Rings drawn with Kekule double bonds.
    #[must_use]
    pub const fn unsaturated(self) -> bool {
        matches!(self, Self::Benzene | Self::Cyclopentadiene)
    }

    #[must_use]
    pub const fn saturated_of_size(n: usize) -> Option<Self> {
        match n {
            3 => Some(Self::Cyclopropane),
            4 => Some(Self::Cyclobutane),
            5 => Some(Self::Cyclopentane),
            6 => Some(Self::Cyclohexane),
            7 => Some(Self::Cycloheptane),
            8 => Some(Self::Cyclooctane),
            _ => None,
        }
    }

    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::Benzene => "benzene",
            Self::Cyclohexane => "cyclohexane",
            Self::Cyclopentane => "cyclopentane",
            Self::Cyclobutane => "cyclobutane",
            Self::Cyclopropane => "cyclopropane",
            Self::Cyclopentadiene => "cyclopentadiene",
            Self::Cycloheptane => "cycloheptane",
            Self::Cyclooctane => "cyclooctane",
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BondPreset {
    #[default]
    Single,
    Double,
    Triple,
    SolidWedge,
    HashedWedge,
}

impl BondPreset {
    const fn order(self) -> BondOrder {
        match self {
            Self::Double => BondOrder::Double,
            Self::Triple => BondOrder::Triple,
            _ => BondOrder::Single,
        }
    }

    const fn stereo(self) -> BondStereo {
        match self {
            Self::SolidWedge => BondStereo::SolidWedge,
            Self::HashedWedge => BondStereo::HashedWedge,
            _ => BondStereo::None,
        }
    }

    const fn is_wedge(self) -> bool {
        matches!(self, Self::SolidWedge | Self::HashedWedge)
    }
}

/// Structured interactive edit sent by the Draw canvas (all coordinates in display `pt`, Y-down).
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(tag = "op", rename_all = "snake_case")]
pub enum DrawOp {
    /// Rings tool click on empty canvas: regular ring centred at `(x, y)`.
    StampRing { ring: RingKind, x: f64, y: f64 },
    /// Rings tool click on an atom (or hover `3/4/5/6`): shared vertex, spiro, or pendant ring.
    RingOnAtom { ring: RingKind, atom_id: String },
    /// Rings tool click on a bond (or hover `a/4/5/6`): ring fused outward onto the bond.
    FuseRing { ring: RingKind, bond_id: String },
    /// Bond tool click/drag from an atom.
    BondFromAtom {
        atom_id: String,
        #[serde(default)]
        preset: BondPreset,
        #[serde(default)]
        angle_deg: Option<f64>,
        #[serde(default)]
        to_atom_id: Option<String>,
    },
    /// Bond tool click/drag on empty canvas.
    BondAtPoint {
        x: f64,
        y: f64,
        #[serde(default)]
        preset: BondPreset,
        #[serde(default)]
        angle_deg: Option<f64>,
    },
    /// Bond tool click on an existing bond: cycles order or applies/flips the active wedge.
    BondClick {
        bond_id: String,
        #[serde(default)]
        preset: BondPreset,
    },
    /// Chain tool drag: `bonds` zig-zag bonds starting at an atom or at `(x, y)`.
    Chain {
        #[serde(default)]
        from_atom_id: Option<String>,
        x: f64,
        y: f64,
        angle_deg: f64,
        bonds: u32,
    },
    EraseAtom { atom_id: String },
    EraseBond { bond_id: String },
    DeleteSelection {
        #[serde(default)]
        atom_ids: Vec<String>,
        #[serde(default)]
        bond_ids: Vec<String>,
        #[serde(default)]
        arrow_ids: Vec<String>,
        #[serde(default)]
        text_ids: Vec<String>,
        #[serde(default)]
        shape_ids: Vec<String>,
        #[serde(default)]
        stamp_ids: Vec<String>,
    },
    /// Translate atoms by a display-space delta.
    MoveAtoms { atom_ids: Vec<String>, dx: f64, dy: f64 },
    /// Inline atom label / superatom editor (`OH`, `NH2`, `NHBoc`, `CO2Me`, ...).
    SetLabel {
        #[serde(default)]
        atom_id: Option<String>,
        #[serde(default)]
        x: f64,
        #[serde(default)]
        y: f64,
        text: String,
    },
    /// Mirror the whole drawing (`horizontal` = left/right).
    Flip { horizontal: bool },
    ClearCanvas,
    // ----------------------------------------------------------------- v0.2 scheme artboard
    /// Reaction-arrow tool drag (`start` -> `end`), optional rich markup labels.
    AddArrow {
        #[serde(default)]
        kind: ArrowKind,
        x1: f64,
        y1: f64,
        x2: f64,
        y2: f64,
        #[serde(default)]
        above: Option<String>,
        #[serde(default)]
        below: Option<String>,
    },
    /// Text tool click on empty canvas: rich caption (`**bold**`, `*italic*`, `_2`, `^+`, `{#hex|..}`).
    AddTextBox {
        x: f64,
        y: f64,
        markup: String,
        #[serde(default)]
        font_size_pt: Option<f64>,
    },
    /// Framing-shape tool drag (callout box / header bar / arc bracket).
    AddShape {
        shape: ShapeTool,
        x1: f64,
        y1: f64,
        x2: f64,
        y2: f64,
        #[serde(default)]
        title: Option<String>,
    },
    /// Chemistry stamp tool click (optionally snapped above a reaction arrow).
    AddStamp {
        kind: ChemStampKind,
        x: f64,
        y: f64,
        #[serde(default)]
        on_arrow_id: Option<String>,
    },
    /// Drag-move of a mixed selection (atoms / bonds / arrows / text / shapes / stamps).
    MoveSelection {
        selection: SchemeSelection,
        dx: f64,
        dy: f64,
    },
    /// ⌥-drag / ⌘D duplicate with fresh ids, offset by a display-space delta.
    DuplicateSelection {
        selection: SchemeSelection,
        dx: f64,
        dy: f64,
    },
    /// Pastes the engine's canvas clipboard fragment with fresh ids.
    PasteFragment {
        #[serde(default)]
        dx: f64,
        #[serde(default)]
        dy: f64,
    },
    /// Align Center Y / Align Center X / Distribute Horizontally across fragments + objects.
    AlignSelection {
        selection: SchemeSelection,
        mode: AlignMode,
    },
    /// Inspector style swatches / toggles / inline label editors.
    SetStyle {
        selection: SchemeSelection,
        patch: Box<StylePatch>,
    },
    /// Translucent fill on the smallest ring through an atom or bond (toggle).
    ShadeRing {
        #[serde(default)]
        atom_id: Option<String>,
        #[serde(default)]
        bond_id: Option<String>,
        fill_hex: String,
    },
    // ----------------------------------------------------------------- v0.3 direct manipulation
    /// Rotates selected atoms, arrows, text boxes, shapes, and stamps around `(pivot_x, pivot_y)`
    /// (display `pt`, clockwise `angle_deg`) in one undo step.
    RotateSelection {
        selection: SchemeSelection,
        angle_deg: f64,
        pivot_x: f64,
        pivot_y: f64,
    },
    /// Flips ONLY the selected objects (`"horizontal" | "vertical"`) around their bounding-box
    /// center; if `selection` is empty, flips the whole scene.
    FlipSelection {
        selection: SchemeSelection,
        axis: String,
    },
    /// Direct-manipulation endpoint / control-point drag on a reaction or mechanism arrow.
    SetArrowGeometry {
        id: String,
        start_x: f64,
        start_y: f64,
        end_x: f64,
        end_y: f64,
        #[serde(default)]
        control_x: Option<f64>,
        #[serde(default)]
        control_y: Option<f64>,
    },
    /// Reflects a curved arrow's control point across its start->end chord.
    FlipArrowBow { id: String },
    /// Direct-manipulation bounding-box resize/move (and optional arc angles) on a scheme shape.
    SetShapeGeometry {
        id: String,
        x: f64,
        y: f64,
        width: f64,
        height: f64,
        #[serde(default)]
        arc_start_deg: Option<f64>,
        #[serde(default)]
        arc_end_deg: Option<f64>,
    },
    /// Direct-manipulation scale on a chemistry stamp (clamped to `0.4..=3.0`).
    SetStampScale { id: String, scale: f64 },
    /// Runs RDKit CoordGen 2D clean-up ONLY on the selected molecule(s), preserving centroids
    /// and leaving unselected molecules, arrows, shapes, and stamps untouched.
    CleanUpSelection { selection: SchemeSelection },
}

// ---------------------------------------------------------------------------
// Small vector helpers
// ---------------------------------------------------------------------------

fn add(a: Point2D, b: Point2D) -> Point2D {
    Point2D::new(a.x + b.x, a.y + b.y)
}

fn sub(a: Point2D, b: Point2D) -> Point2D {
    Point2D::new(a.x - b.x, a.y - b.y)
}

fn scale(a: Point2D, s: f64) -> Point2D {
    Point2D::new(a.x * s, a.y * s)
}

fn dist(a: Point2D, b: Point2D) -> f64 {
    (a.x - b.x).hypot(a.y - b.y)
}

fn polar(rad: f64) -> Point2D {
    Point2D::new(rad.cos(), rad.sin())
}

fn normalize_rad(mut r: f64) -> f64 {
    while r <= -PI {
        r += 2.0 * PI;
    }
    while r > PI {
        r -= 2.0 * PI;
    }
    r
}

// ---------------------------------------------------------------------------
// Graph helpers
// ---------------------------------------------------------------------------

/// Resolves a UI hit id (`a_N`, or `s_N` superatom -> its attachment atom) to an existing atom.
pub fn resolve_atom(g: &SceneGraph, raw: &str) -> Result<AtomId, String> {
    let raw = raw.trim();
    let id = if raw.starts_with("s_") {
        let sid: SuperatomId = raw.parse().map_err(|e| format!("invalid superatom id: {e}"))?;
        g.superatoms
            .iter()
            .find(|s| s.id == sid)
            .map(|s| s.attachment_atom)
            .ok_or_else(|| format!("superatom {raw} not found"))?
    } else {
        raw.parse::<AtomId>()
            .map_err(|e| format!("invalid atom id: {e}"))?
    };
    if g.atom(id).is_none() {
        return Err(format!("atom {id} not found"));
    }
    Ok(id)
}

pub fn resolve_bond(g: &SceneGraph, raw: &str) -> Result<BondId, String> {
    let id: BondId = raw
        .trim()
        .parse()
        .map_err(|e| format!("invalid bond id: {e}"))?;
    if g.bond(id).is_none() && !g.ring_crossing_bonds.iter().any(|b| b.id == id) {
        return Err(format!("bond {id} not found"));
    }
    Ok(id)
}

fn pos(g: &SceneGraph, id: AtomId) -> Point2D {
    g.atom(id).map_or(Point2D::new(0.0, 0.0), |a| a.position)
}

#[must_use]
pub fn neighbors(g: &SceneGraph, id: AtomId) -> Vec<AtomId> {
    g.bonds
        .iter()
        .filter_map(|b| {
            if b.begin == id {
                Some(b.end)
            } else if b.end == id {
                Some(b.begin)
            } else {
                None
            }
        })
        .collect()
}

fn find_bond_index(g: &SceneGraph, a: AtomId, b: AtomId) -> Option<usize> {
    g.bonds
        .iter()
        .position(|x| (x.begin == a && x.end == b) || (x.begin == b && x.end == a))
}

fn next_atom_id(g: &SceneGraph) -> AtomId {
    AtomId(g.atoms.iter().map(|a| a.id.0).max().unwrap_or(0) + 1)
}

fn add_atom(g: &mut SceneGraph, element: &str, p: Point2D) -> AtomId {
    let id = next_atom_id(g);
    g.atoms.push(SceneAtom::new(id, element, p.x, p.y));
    id
}

/// Adds a bond if it does not already exist; returns its index either way.
fn ensure_bond(g: &mut SceneGraph, a: AtomId, b: AtomId, order: BondOrder) -> Option<usize> {
    if a == b {
        return None;
    }
    if let Some(i) = find_bond_index(g, a, b) {
        return Some(i);
    }
    let id = scheme_ops::next_bond_id(g);
    g.bonds.push(SceneBond::new(id, a, b, order));
    Some(g.bonds.len() - 1)
}

pub fn nearest_atom(g: &SceneGraph, p: Point2D, tol: f64, exclude: &[AtomId]) -> Option<AtomId> {
    let mut best: Option<(AtomId, f64)> = None;
    for a in &g.atoms {
        if exclude.contains(&a.id) {
            continue;
        }
        let d = dist(a.position, p);
        if d <= tol && best.is_none_or(|(_, bd)| d < bd) {
            best = Some((a.id, d));
        }
    }
    best.map(|(id, _)| id)
}

/// Existing atom within the merge radius, or a fresh carbon.
fn place_or_merge(g: &mut SceneGraph, p: Point2D, tol: f64, exclude: &[AtomId]) -> AtomId {
    nearest_atom(g, p, tol, exclude).unwrap_or_else(|| add_atom(g, "C", p))
}

fn bond_halves(order: BondOrder) -> u32 {
    match order {
        BondOrder::Single => 2,
        BondOrder::Double => 4,
        BondOrder::Triple => 6,
        BondOrder::Quadruple => 8,
        BondOrder::Aromatic => 3,
    }
}

fn bond_order_sum(g: &SceneGraph, id: AtomId) -> u32 {
    let halves: u32 = g
        .bonds
        .iter()
        .filter(|b| b.begin == id || b.end == id)
        .map(|b| bond_halves(b.order))
        .sum();
    halves.div_ceil(2)
}

fn has_multiple_bond(g: &SceneGraph, id: AtomId) -> bool {
    g.bonds
        .iter()
        .any(|b| (b.begin == id || b.end == id) && b.order != BondOrder::Single)
}

/// Target valence for implicit-hydrogen perception (charge-aware, Kekule input).
fn target_valence(element: &str, charge: i8, bond_sum: u32) -> Option<u32> {
    let base: &[i32] = match element {
        "C" | "Si" | "Ge" | "Sn" => &[4],
        "N" => &[3],
        "P" | "As" => &[3, 5],
        "O" => &[2],
        "S" | "Se" | "Te" => &[2, 4, 6],
        "B" | "Al" => &[3],
        "F" => &[1],
        "Cl" | "Br" | "I" => &[1, 3, 5, 7],
        "H" | "D" | "T" | "Li" | "Na" | "K" => &[1],
        "Mg" | "Ca" | "Zn" => &[2],
        _ => return None,
    };
    let q = i32::from(charge);
    let adj = match element {
        "C" | "Si" | "Ge" => -q.abs(),
        "B" | "Al" => -q,
        "N" | "P" | "As" | "O" | "S" | "Se" | "Te" => q,
        _ => -q.abs(),
    };
    for &v in base {
        let v2 = (v + adj).max(0) as u32;
        if v2 >= bond_sum {
            return Some(v2);
        }
    }
    Some(bond_sum)
}

/// Standard maximum covalent valence for main-group elements (used to prevent `merge_atoms`
/// from creating hypervalent atoms like pentavalent carbons on bridged polycycles).
fn standard_max_valence(element: &str, charge: i8) -> Option<u32> {
    let q = i32::from(charge);
    match element.trim() {
        "C" | "Si" | "Ge" | "Sn" => Some((4 - q.abs()).max(0) as u32),
        "N" => Some(match charge {
            0 => 3,
            1 => 4,
            -1 => 2,
            2 => 3,
            -2 => 1,
            _ => 0,
        }),
        "P" | "As" => Some(match charge {
            0 => 5,
            1 | -1 => 4,
            _ => (5 - q.abs()).max(0) as u32,
        }),
        "O" => Some(match charge {
            0 => 2,
            1 => 3,
            -1 => 1,
            _ => 0,
        }),
        "S" | "Se" | "Te" => Some(match charge {
            0 => 6,
            1 | -1 => 5,
            _ => 0,
        }),
        "B" | "Al" => Some((3 - q).max(0) as u32),
        "F" => Some(match charge {
            0 => 1,
            1 => 2,
            _ => 0,
        }),
        "Cl" | "Br" | "I" => Some(match charge {
            0 => 7,
            1 => 6,
            _ => 0,
        }),
        "H" | "D" | "T" => Some(if charge == 0 { 1 } else { 0 }),
        _ => None,
    }
}

fn is_in_5_membered_aromatic_ring(g: &SceneGraph, start: AtomId) -> bool {
    let mut arom_adj: BTreeMap<AtomId, Vec<AtomId>> = BTreeMap::new();
    for b in &g.bonds {
        if b.order == BondOrder::Aromatic && b.begin != b.end {
            arom_adj.entry(b.begin).or_default().push(b.end);
            arom_adj.entry(b.end).or_default().push(b.begin);
        }
    }
    let Some(n1) = arom_adj.get(&start) else {
        return false;
    };
    if n1.len() < 2 {
        return false;
    }
    for &a in n1 {
        let Some(n2) = arom_adj.get(&a) else { continue };
        for &b in n2 {
            if b == start { continue; }
            let Some(n3) = arom_adj.get(&b) else { continue };
            for &c in n3 {
                if c == start || c == a { continue; }
                let Some(n4) = arom_adj.get(&c) else { continue };
                for &d in n4 {
                    if d == start || d == a || d == b { continue; }
                    if arom_adj.get(&d).is_some_and(|n5| n5.contains(&start)) {
                        return true;
                    }
                }
            }
        }
    }
    false
}

/// Effective valence (bond-order sum + explicit H + radical electrons) matching `chem_model::lint_scene`.
#[must_use]
pub fn effective_valence(g: &SceneGraph, id: AtomId) -> Option<u32> {
    let atom = g.atom(id)?;
    let mut non_arom: u32 = 0;
    let mut arom_count: u32 = 0;
    for b in &g.bonds {
        if (b.begin == id || b.end == id) && b.begin != b.end {
            match b.order {
                BondOrder::Single => non_arom += 1,
                BondOrder::Double => non_arom += 2,
                BondOrder::Triple => non_arom += 3,
                BondOrder::Quadruple => non_arom += 4,
                BondOrder::Aromatic => arom_count += 1,
            }
        }
    }
    let arom_contrib = if arom_count == 0 {
        0
    } else if arom_count >= 2
        && matches!(atom.element.trim(), "N" | "O" | "S" | "P")
        && is_in_5_membered_aromatic_ring(g, id)
    {
        arom_count
    } else {
        (arom_count * 3) / 2
    };
    Some(non_arom + arom_contrib + u32::from(atom.explicit_h) + u32::from(atom.radical_electrons))
}

fn max_valence(element: &str, charge: i8) -> u32 {
    target_valence(element, charge, 0).unwrap_or(4)
}

/// Whether atom `id` can accept one more double bond (Kekule assignment / ring sharing).
fn can_take_double(g: &SceneGraph, id: AtomId, extra_single_bonds: u32) -> bool {
    let Some(atom) = g.atom(id) else {
        return false;
    };
    if has_multiple_bond(g, id) {
        return false;
    }
    let sum = bond_order_sum(g, id) + extra_single_bonds;
    sum < max_valence(&atom.element, atom.formal_charge)
}

/// Re-perceives implicit hydrogens for every atom from its bonds, element, and formal charge.
pub fn recompute_implicit_h(g: &mut SceneGraph) {
    let collapsed: BTreeSet<AtomId> = g
        .superatoms
        .iter()
        .filter(|s| s.collapsed)
        .map(|s| s.attachment_atom)
        .collect();
    let sums: BTreeMap<AtomId, u32> = g
        .atoms
        .iter()
        .map(|a| (a.id, bond_order_sum(g, a.id)))
        .collect();
    for atom in &mut g.atoms {
        if collapsed.contains(&atom.id) || atom.element == "*" || atom.label_override.is_some() {
            atom.implicit_h = 0;
            continue;
        }
        let sum = sums.get(&atom.id).copied().unwrap_or(0);
        if let Some(v) = target_valence(&atom.element, atom.formal_charge, sum) {
            let h = v
                .saturating_sub(sum)
                .saturating_sub(u32::from(atom.explicit_h))
                .saturating_sub(u32::from(atom.radical_electrons));
            atom.implicit_h = h.min(u32::from(u8::MAX)) as u8;
        } else {
            atom.implicit_h = 0;
        }
    }
}

/// Removes superatoms whose attachment atom vanished (keeps `SceneGraph::validate` green).
pub fn prune_dangling(g: &mut SceneGraph) {
    let ids: BTreeSet<AtomId> = g.atoms.iter().map(|a| a.id).collect();
    g.bonds
        .retain(|b| ids.contains(&b.begin) && ids.contains(&b.end) && b.begin != b.end);
    g.superatoms.retain(|s| ids.contains(&s.attachment_atom));
    scheme_ops::prune_scheme_dangling(g);
}

fn is_bare_neutral_carbon(a: &SceneAtom) -> bool {
    a.element.trim() == "C"
        && a.formal_charge == 0
        && a.isotope.is_none()
        && a.explicit_h == 0
        && a.label_override.is_none()
        && a.atom_number.is_none()
        && a.color.is_none()
        && a.radical_electrons == 0
        && a.radical_lobe.is_none()
        && a.badge.is_none()
}

/// Safely merges two overlapping atoms, choosing the richer atom to keep when one is a bare
/// neutral unlabelled carbon and the other is a heteroatom or carries annotations/charge/label.
///
/// Refuses to merge if either atom belongs to a [`SuperatomGroup`] or if combining bonds would
/// exceed the kept atom's standard valence. Migrates `ring_fills` and `ring_crossing_bonds`
/// from the dropped atom onto the kept atom, preserves metadata (`badge`, `radical_lobe`,
/// `formal_charge`, `atom_number`, `color`, `label_override`, `isotope`, `radical_electrons`)
/// when the kept atom lacked it, drops self-loops and duplicate bonds, and returns
/// `(kept_id, dropped_id)` so callers can migrate external references (e.g. NMR assignments).
pub fn merge_atoms(
    g: &mut SceneGraph,
    keep_id: AtomId,
    drop_id: AtomId,
) -> Result<(AtomId, AtomId), String> {
    if keep_id == drop_id {
        return Err("cannot merge an atom with itself".to_owned());
    }
    let Some(a_keep_orig) = g.atom(keep_id).cloned() else {
        return Err(format!("atom {keep_id} not found"));
    };
    let Some(a_drop_orig) = g.atom(drop_id).cloned() else {
        return Err(format!("atom {drop_id} not found"));
    };

    if g.superatoms
        .iter()
        .any(|s| s.attachment_atom == keep_id || s.attachment_atom == drop_id)
    {
        return Err(
            "cannot merge overlapping atoms: one or both atoms belong to a superatom group"
                .to_owned(),
        );
    }

    // Choose the richer atom to keep when one is a bare neutral unlabelled carbon.
    let (keep_id, drop_id, a_keep, a_drop) =
        if is_bare_neutral_carbon(&a_keep_orig) && !is_bare_neutral_carbon(&a_drop_orig) {
            (drop_id, keep_id, a_drop_orig, a_keep_orig)
        } else {
            (keep_id, drop_id, a_keep_orig, a_drop_orig)
        };

    // Preserve annotations / metadata from `a_drop` if `a_keep` lacked them.
    let mut merged_atom = a_keep;
    if merged_atom.badge.is_none() {
        merged_atom.badge = a_drop.badge;
    }
    if merged_atom.radical_lobe.is_none() {
        merged_atom.radical_lobe = a_drop.radical_lobe;
    }
    if merged_atom.formal_charge == 0 && a_drop.formal_charge != 0 {
        merged_atom.formal_charge = a_drop.formal_charge;
    }
    if merged_atom.atom_number.is_none() {
        merged_atom.atom_number = a_drop.atom_number;
    }
    if merged_atom.color.is_none() {
        merged_atom.color = a_drop.color;
    }
    if merged_atom.label_override.is_none() && a_drop.label_override.is_some() {
        merged_atom.label_override = a_drop.label_override;
    }
    if merged_atom.isotope.is_none() {
        merged_atom.isotope = a_drop.isotope;
    }
    if merged_atom.radical_electrons == 0 && a_drop.radical_electrons > 0 {
        merged_atom.radical_electrons = a_drop.radical_electrons;
    }

    let canonical_pair = |u: AtomId, v: AtomId| {
        if u.0 <= v.0 { (u, v) } else { (v, u) }
    };

    // Build candidate merged bond list WITHOUT mutating `g` yet so valence failure is clean.
    // Preserve bonds not touching `drop_id` first so existing bonds on `keep_id` win over
    // duplicates that would result from re-pointing `drop_id`'s bonds onto `keep_id`.
    let mut seen_pairs: BTreeSet<(AtomId, AtomId)> = BTreeSet::new();
    let mut kept_bonds: Vec<SceneBond> = Vec::with_capacity(g.bonds.len());
    let mut repointed: Vec<SceneBond> = Vec::new();

    for b in &g.bonds {
        if b.begin == drop_id || b.end == drop_id {
            let mut nb = b.clone();
            if nb.begin == drop_id {
                nb.begin = keep_id;
            }
            if nb.end == drop_id {
                nb.end = keep_id;
            }
            if nb.begin != nb.end {
                repointed.push(nb);
            }
        } else {
            seen_pairs.insert(canonical_pair(b.begin, b.end));
            kept_bonds.push(b.clone());
        }
    }

    for b in repointed {
        if seen_pairs.insert(canonical_pair(b.begin, b.end)) {
            kept_bonds.push(b);
        }
    }

    // Refuse merging if combining bonds would exceed standard valence of the kept atom.
    if merged_atom.element.trim() != "*" && merged_atom.label_override.is_none() {
        let halves: u32 = kept_bonds
            .iter()
            .filter(|b| b.begin == keep_id || b.end == keep_id)
            .map(|b| bond_halves(b.order))
            .sum();
        let merged_bond_sum = halves.div_ceil(2);
        let merged_total_valence = merged_bond_sum
            + u32::from(merged_atom.explicit_h)
            + u32::from(merged_atom.radical_electrons);
        if let Some(max_val) =
            standard_max_valence(&merged_atom.element, merged_atom.formal_charge)
            && merged_total_valence > max_val
        {
            return Err(format!(
                "cannot merge {drop_id} into {keep_id}: combined valence ({merged_total_valence}) exceeds standard maximum ({max_val}) for {}",
                merged_atom.element
            ));
        }
    }

    // Commit merged atom, bonds, and migrate ring_fills / ring_crossing_bonds.
    g.bonds = kept_bonds;
    if let Some(slot) = g.atoms.iter_mut().find(|a| a.id == keep_id) {
        *slot = merged_atom;
    }
    g.atoms.retain(|a| a.id != drop_id);

    for rf in &mut g.ring_fills {
        let mut seen = BTreeSet::new();
        let mut migrated = Vec::with_capacity(rf.atom_ids.len());
        for &id in &rf.atom_ids {
            let next_id = if id == drop_id { keep_id } else { id };
            if seen.insert(next_id) {
                migrated.push(next_id);
            }
        }
        rf.atom_ids = migrated;
    }

    for rc in &mut g.ring_crossing_bonds {
        if rc.external_atom == drop_id {
            rc.external_atom = keep_id;
        }
        let mut seen = BTreeSet::new();
        let mut migrated = Vec::with_capacity(rc.ring_atom_ids.len());
        for &id in &rc.ring_atom_ids {
            let next_id = if id == drop_id { keep_id } else { id };
            if seen.insert(next_id) {
                migrated.push(next_id);
            }
        }
        rc.ring_atom_ids = migrated;
    }

    prune_dangling(g);
    recompute_implicit_h(g);
    Ok((keep_id, drop_id))
}

fn remove_atoms(g: &mut SceneGraph, ids: &BTreeSet<AtomId>) {
    g.atoms.retain(|a| !ids.contains(&a.id));
    g.bonds
        .retain(|b| !ids.contains(&b.begin) && !ids.contains(&b.end));
    g.superatoms.retain(|s| !ids.contains(&s.attachment_atom));
    scheme_ops::prune_scheme_dangling(g);
}

/// Removes plain, unlabelled carbons that became isolated (avoids stray `CH4` litter after erasing).
fn remove_orphan_carbons(g: &mut SceneGraph, candidates: &BTreeSet<AtomId>) {
    let orphans: BTreeSet<AtomId> = candidates
        .iter()
        .copied()
        .filter(|&id| {
            g.atom(id).is_some_and(|a| {
                a.element == "C"
                    && a.label_override.is_none()
                    && a.formal_charge == 0
                    && a.isotope.is_none()
                    && a.badge.is_none()
                    && a.radical_lobe.is_none()
                    && a.radical_electrons == 0
                    && a.color.is_none()
            }) && neighbors(g, id).is_empty()
                && !g.superatoms.iter().any(|s| s.attachment_atom == id)
                && !g
                    .ring_crossing_bonds
                    .iter()
                    .any(|rc| rc.external_atom == id || rc.ring_atom_ids.contains(&id))
        })
        .collect();
    if !orphans.is_empty() {
        remove_atoms(g, &orphans);
    }
}

/// Minimum distance from candidate points to every atom except `exclude`.
fn clearance(g: &SceneGraph, pts: &[Point2D], exclude: &[AtomId]) -> f64 {
    let mut best = f64::INFINITY;
    for a in &g.atoms {
        if exclude.contains(&a.id) {
            continue;
        }
        for &p in pts {
            best = best.min(dist(a.position, p));
        }
    }
    best
}

/// Ideal open direction (scene radians) for a new substituent on atom `id`.
fn ideal_open_direction(g: &SceneGraph, id: AtomId) -> f64 {
    let p = pos(g, id);
    let nbrs = neighbors(g, id);
    match nbrs.len() {
        0 => 30.0_f64.to_radians(),
        1 => {
            let q = pos(g, nbrs[0]);
            let phi = (q.y - p.y).atan2(q.x - p.x);
            // Two 120-degree options; pick the one giving a trans zig-zag / more room.
            let opts = [phi + 2.0 * PI / 3.0, phi - 2.0 * PI / 3.0];
            let score = |r: f64| clearance(g, &[add(p, scale(polar(r), 14.4))], &[id]);
            if score(opts[0]) + 1e-6 >= score(opts[1]) {
                normalize_rad(opts[0])
            } else {
                normalize_rad(opts[1])
            }
        }
        _ => {
            let mut angles: Vec<f64> = nbrs
                .iter()
                .map(|&n| {
                    let q = pos(g, n);
                    (q.y - p.y).atan2(q.x - p.x)
                })
                .collect();
            angles.sort_by(f64::total_cmp);
            let mut best_gap = -1.0;
            let mut best_mid = 0.0;
            for i in 0..angles.len() {
                let a0 = angles[i];
                let a1 = if i + 1 < angles.len() {
                    angles[i + 1]
                } else {
                    angles[0] + 2.0 * PI
                };
                let gap = a1 - a0;
                if gap > best_gap {
                    best_gap = gap;
                    best_mid = a0 + gap * 0.5;
                }
            }
            normalize_rad(best_mid)
        }
    }
}

/// Scans +/-60 degrees around the ideal direction (15-degree steps) for the least-crowded placement.
fn best_direction<F>(g: &SceneGraph, id: AtomId, exclude: &[AtomId], bond_len: f64, points_for: F) -> f64
where
    F: Fn(f64) -> Vec<Point2D>,
{
    let ideal = ideal_open_direction(g, id);
    // Keep the textbook 120-degree / bisector direction unless it would actually collide.
    if clearance(g, &points_for(ideal), exclude) >= 0.8 * bond_len {
        return normalize_rad(ideal);
    }
    let mut best = (ideal, f64::NEG_INFINITY);
    for step in -4_i32..=4 {
        let dev = f64::from(step) * 15.0;
        let r = ideal + dev.to_radians();
        let c = clearance(g, &points_for(r), exclude).min(1.0e6);
        let score = c - 0.05 * dev.abs();
        if score > best.1 + 1e-9 {
            best = (r, score);
        }
    }
    normalize_rad(best.0)
}

fn regular_polygon(center: Point2D, radius: f64, start_rad: f64, step_rad: f64, n: usize) -> Vec<Point2D> {
    (0..n)
        .map(|k| add(center, scale(polar(start_rad + step_rad * k as f64), radius)))
        .collect()
}

fn circumradius(n: usize, side: f64) -> f64 {
    side / (2.0 * (PI / n as f64).sin())
}

fn apothem(n: usize, side: f64) -> f64 {
    side / (2.0 * (PI / n as f64).tan())
}

/// Materialises a ring from vertex positions, reusing fixed atoms / merging onto nearby atoms,
/// then assigns a valence-safe Kekule pattern when `unsaturated`.
fn build_ring(
    g: &mut SceneGraph,
    verts: &[Point2D],
    fixed: &[Option<AtomId>],
    unsaturated: bool,
    tol: f64,
) -> Vec<AtomId> {
    let mut ids: Vec<AtomId> = Vec::with_capacity(verts.len());
    for (i, &p) in verts.iter().enumerate() {
        let id = match fixed.get(i).copied().flatten() {
            Some(f) => f,
            None => {
                let mut exclude = ids.clone();
                exclude.extend(fixed.iter().flatten().copied());
                place_or_merge(g, p, tol, &exclude)
            }
        };
        ids.push(id);
    }
    let n = ids.len();
    let mut ring_bond_idx = Vec::with_capacity(n);
    for i in 0..n {
        if let Some(ix) = ensure_bond(g, ids[i], ids[(i + 1) % n], BondOrder::Single) {
            ring_bond_idx.push(ix);
        }
    }
    if unsaturated {
        kekulize_ring(g, &ring_bond_idx);
    }
    ids
}

/// Chooses the alternation phase that yields the most valence-safe double bonds.
fn kekulize_ring(g: &mut SceneGraph, ring_bond_idx: &[usize]) {
    let mut best_plan: Vec<usize> = Vec::new();
    let mut best_count = 0usize;
    for phase in 0..2 {
        let mut busy: BTreeSet<AtomId> = BTreeSet::new();
        let mut count = 0usize;
        for &ix in ring_bond_idx {
            let b = &g.bonds[ix];
            if b.order != BondOrder::Single {
                count += 1;
                busy.insert(b.begin);
                busy.insert(b.end);
            }
        }
        let mut plan = Vec::new();
        for (k, &ix) in ring_bond_idx.iter().enumerate() {
            if k % 2 != phase {
                continue;
            }
            let b = &g.bonds[ix];
            if b.order != BondOrder::Single || b.stereo != BondStereo::None {
                continue;
            }
            let (u, v) = (b.begin, b.end);
            if busy.contains(&u) || busy.contains(&v) {
                continue;
            }
            if !can_take_double(g, u, 0) || !can_take_double(g, v, 0) {
                continue;
            }
            busy.insert(u);
            busy.insert(v);
            plan.push(ix);
            count += 1;
        }
        if count > best_count || (phase == 0 && best_plan.is_empty()) {
            best_count = count;
            best_plan = plan;
        }
    }
    for ix in best_plan {
        g.bonds[ix].order = BondOrder::Double;
    }
}

// ---------------------------------------------------------------------------
// Ring operations
// ---------------------------------------------------------------------------

/// Regular ring centred at `center` (scene space). Even rings with n/2 even get a flat bottom edge;
/// all others point a vertex straight up (vertical side bonds for benzene / cyclohexane).
pub fn stamp_ring(g: &mut SceneGraph, kind: RingKind, center: Point2D, bond_len: f64) -> Vec<AtomId> {
    let n = kind.size();
    let r = circumradius(n, bond_len);
    let start = if n.is_multiple_of(4) {
        PI / 2.0 + PI / n as f64
    } else {
        PI / 2.0
    };
    let verts = regular_polygon(center, r, start, 2.0 * PI / n as f64, n);
    let fixed = vec![None; n];
    build_ring(g, &verts, &fixed, kind.unsaturated(), bond_len * MERGE_FRACTION)
}

/// Ring on an existing atom: shared vertex (terminal / lone atom), spiro (saturated ring on an
/// sp3 carbon), or pendant ring through a new single bond (ring atoms, unsaturated rings).
pub fn ring_on_atom(
    g: &mut SceneGraph,
    kind: RingKind,
    atom: AtomId,
    bond_len: f64,
) -> Result<(Vec<AtomId>, &'static str), String> {
    let n = kind.size();
    let p = pos(g, atom);
    let deg = neighbors(g, atom).len();
    let (element, charge) = g
        .atom(atom)
        .map(|a| (a.element.clone(), a.formal_charge))
        .unwrap_or_default();
    let collapsed = g
        .superatoms
        .iter()
        .any(|s| s.collapsed && s.attachment_atom == atom);
    if collapsed || element == "*" {
        return Err("cannot grow a ring from an abbreviation / generic label".into());
    }

    let r = circumradius(n, bond_len);
    let all_single = g
        .bonds
        .iter()
        .filter(|b| b.begin == atom || b.end == atom)
        .all(|b| b.order == BondOrder::Single);

    let share_vertex = match deg {
        0 => true,
        1 => !kind.unsaturated() || can_take_double(g, atom, 2),
        _ => false,
    } && max_valence(&element, charge) >= (bond_order_sum(g, atom) + 2);
    let spiro = !share_vertex
        && !kind.unsaturated()
        && deg == 2
        && all_single
        && element == "C";

    if share_vertex || spiro {
        let dir = best_direction(g, atom, &[atom], bond_len, |rad| {
            let c = add(p, scale(polar(rad), r));
            regular_polygon(c, r, rad + PI, 2.0 * PI / n as f64, n)
                .into_iter()
                .skip(1)
                .chain(std::iter::once(c))
                .collect()
        });
        let center = add(p, scale(polar(dir), r));
        let verts = regular_polygon(center, r, dir + PI, 2.0 * PI / n as f64, n);
        let mut fixed = vec![None; n];
        fixed[0] = Some(atom);
        let ids = build_ring(g, &verts, &fixed, kind.unsaturated(), bond_len * MERGE_FRACTION);
        return Ok((ids, if spiro { "spiro-fused" } else { "sprouted" }));
    }

    // Pendant ring (e.g. biphenyl / cyclohexylbenzene) via a new single bond.
    let dir = best_direction(g, atom, &[atom], bond_len, |rad| {
        let q = add(p, scale(polar(rad), bond_len));
        let c = add(q, scale(polar(rad), r));
        let mut pts = regular_polygon(c, r, rad + PI, 2.0 * PI / n as f64, n);
        pts.push(c);
        pts
    });
    let q = add(p, scale(polar(dir), bond_len));
    let center = add(q, scale(polar(dir), r));
    let verts = regular_polygon(center, r, dir + PI, 2.0 * PI / n as f64, n);
    let fixed = vec![None; n];
    let tol = bond_len * MERGE_FRACTION;
    let ids = build_ring(g, &verts, &fixed, kind.unsaturated(), tol);
    if let Some(&ipso) = ids.first() {
        ensure_bond(g, atom, ipso, BondOrder::Single);
    }
    Ok((ids, "attached"))
}

/// Fuses a ring onto bond `bond`, on the side away from the existing substituents / ring.
pub fn fuse_ring(g: &mut SceneGraph, kind: RingKind, bond: BondId) -> Result<Vec<AtomId>, String> {
    let b = g.bond(bond).ok_or_else(|| format!("bond {bond} not found"))?.clone();
    let (a_id, b_id) = (b.begin, b.end);
    for end_id in [a_id, b_id] {
        let is_generic = g.atom(end_id).is_some_and(|a| a.element == "*");
        let is_collapsed = g
            .superatoms
            .iter()
            .any(|s| s.collapsed && s.attachment_atom == end_id);
        if is_collapsed || is_generic {
            return Err("cannot fuse a ring onto an abbreviation / generic label".into());
        }
    }
    let pa = pos(g, a_id);
    let pb = pos(g, b_id);
    let side_len = dist(pa, pb);
    if side_len < 1e-6 {
        return Err("degenerate bond".into());
    }
    let n = kind.size();
    let mid = scale(add(pa, pb), 0.5);
    let u = scale(sub(pb, pa), 1.0 / side_len);
    let normal = Point2D::new(-u.y, u.x);

    let mut side_sum = 0.0;
    for nb in neighbors(g, a_id).into_iter().chain(neighbors(g, b_id)) {
        if nb == a_id || nb == b_id {
            continue;
        }
        let d = sub(pos(g, nb), mid);
        side_sum += d.x * normal.x + d.y * normal.y;
    }
    if side_sum.abs() < 1e-6 {
        for a in &g.atoms {
            if a.id == a_id || a.id == b_id {
                continue;
            }
            let d = sub(a.position, mid);
            if dist(a.position, mid) < side_len * 3.0 {
                side_sum += d.x * normal.x + d.y * normal.y;
            }
        }
    }
    let sign = if side_sum > 0.0 { -1.0 } else { 1.0 };
    let center = add(mid, scale(normal, sign * apothem(n, side_len)));
    let r = circumradius(n, side_len);
    let ang_a = (pa.y - center.y).atan2(pa.x - center.x);
    let ang_b = (pb.y - center.y).atan2(pb.x - center.x);
    let step = 2.0 * PI / n as f64;
    let step = if normalize_rad(ang_b - ang_a) >= 0.0 { step } else { -step };
    let verts = regular_polygon(center, r, ang_a, step, n);
    let mut fixed = vec![None; n];
    fixed[0] = Some(a_id);
    fixed[1] = Some(b_id);
    Ok(build_ring(g, &verts, &fixed, kind.unsaturated(), side_len * MERGE_FRACTION))
}

// ---------------------------------------------------------------------------
// Bond / chain operations
// ---------------------------------------------------------------------------

fn apply_preset(bond: &mut SceneBond, preset: BondPreset, narrow_end: AtomId) {
    bond.order = preset.order();
    bond.stereo = preset.stereo();
    if preset.is_wedge() && bond.begin != narrow_end {
        std::mem::swap(&mut bond.begin, &mut bond.end);
    }
}

/// Cycles `Single -> Double -> Triple -> Single`, applies an explicit `Double`/`Triple` preset,
/// or applies / flips the active wedge.
pub fn bond_click(g: &mut SceneGraph, bond: BondId, preset: BondPreset) -> Result<String, String> {
    let b = g
        .bonds
        .iter_mut()
        .find(|b| b.id == bond)
        .ok_or_else(|| format!("bond {bond} not found"))?;
    if preset.is_wedge() {
        let target = preset.stereo();
        if b.stereo == target && b.order == BondOrder::Single {
            std::mem::swap(&mut b.begin, &mut b.end);
            return Ok(format!("Flipped wedge direction on {bond}"));
        }
        b.order = BondOrder::Single;
        b.stereo = target;
        return Ok(format!("Applied {preset:?} wedge on {bond}"));
    }
    b.stereo = BondStereo::None;
    if matches!(preset, BondPreset::Double | BondPreset::Triple) && b.order != preset.order() {
        b.order = preset.order();
        return Ok(format!("{bond} order -> {:?}", b.order));
    }
    b.order = match b.order {
        BondOrder::Single => BondOrder::Double,
        BondOrder::Double => BondOrder::Triple,
        _ => BondOrder::Single,
    };
    Ok(format!("{bond} order -> {:?}", b.order))
}

/// New bond from `from`; `angle_scene_deg = None` picks the optimal 120-degree open valence angle.
pub fn bond_from_atom(
    g: &mut SceneGraph,
    from: AtomId,
    preset: BondPreset,
    angle_scene_deg: Option<f64>,
    to: Option<AtomId>,
    bond_len: f64,
) -> Result<String, String> {
    let p = pos(g, from);
    let target = match to {
        Some(t) => t,
        None => {
            let dir = match angle_scene_deg {
                Some(d) => d.to_radians(),
                None => best_direction(g, from, &[from], bond_len, |r| vec![add(p, scale(polar(r), bond_len))]),
            };
            let end = add(p, scale(polar(dir), bond_len));
            place_or_merge(g, end, bond_len * MERGE_FRACTION, &[from])
        }
    };
    if target == from {
        return Err("cannot bond an atom to itself".into());
    }
    if let Some(ix) = find_bond_index(g, from, target) {
        if preset.is_wedge() {
            let b = &mut g.bonds[ix];
            let target_stereo = preset.stereo();
            if b.stereo == target_stereo && b.order == BondOrder::Single && b.begin == from {
                std::mem::swap(&mut b.begin, &mut b.end);
                return Ok(format!("Flipped wedge direction on {}", b.id));
            }
            b.begin = from;
            b.end = target;
            b.order = BondOrder::Single;
            b.stereo = target_stereo;
            return Ok(format!("Applied {preset:?} wedge {from} -> {target}"));
        }
        let id = g.bonds[ix].id;
        return bond_click(g, id, preset);
    }
    let ix = ensure_bond(g, from, target, BondOrder::Single).ok_or("bond creation failed")?;
    apply_preset(&mut g.bonds[ix], preset, from);
    Ok(format!("Drew {preset:?} bond {from} -> {target}"))
}

/// Zig-zag chain: `bonds` bonds of length `bond_len` along display angle `angle_display_deg`.
/// Geometry is evaluated in display space, then converted once into scene space.
pub fn chain(
    g: &mut SceneGraph,
    from: Option<AtomId>,
    start_display: (f64, f64),
    angle_display_deg: f64,
    bonds: u32,
    bond_len: f64,
) -> Result<Vec<AtomId>, String> {
    let bonds = bonds.clamp(1, 64);
    let start_atom = match from {
        Some(a) => a,
        None => {
            let p = display_to_scene(start_display.0, start_display.1);
            place_or_merge(g, p, bond_len * MERGE_FRACTION, &[])
        }
    };
    let s = scene_to_display(pos(g, start_atom));
    let th = angle_display_deg.to_radians();
    let (ux, uy) = (th.cos(), th.sin());
    let (wx, wy) = (-th.sin(), th.cos());
    let run = bond_len * (PI / 6.0).cos();
    let rise = bond_len * 0.5;

    let points_for = |sign: f64| -> Vec<Point2D> {
        (1..=bonds)
            .map(|k| {
                let along = run * f64::from(k);
                let off = if k % 2 == 1 { -sign * rise } else { 0.0 };
                display_to_scene(s.0 + ux * along + wx * off, s.1 + uy * along + wy * off)
            })
            .collect()
    };
    // Default: first bond rises (visually up-right when dragging right); flip if more crowded.
    let up = points_for(1.0);
    let down = points_for(-1.0);
    let pts = if clearance(g, &down[..1], &[start_atom]) > clearance(g, &up[..1], &[start_atom]) + 1.0 {
        down
    } else {
        up
    };

    let mut ids = vec![start_atom];
    let tol = bond_len * MERGE_FRACTION;
    for p in pts {
        let prev = *ids.last().unwrap_or(&start_atom);
        let next = place_or_merge(g, p, tol, &[prev]);
        ensure_bond(g, prev, next, BondOrder::Single);
        ids.push(next);
    }
    Ok(ids)
}

// ---------------------------------------------------------------------------
// Erase / move / flip
// ---------------------------------------------------------------------------

pub fn erase_atom(g: &mut SceneGraph, atom: AtomId) {
    let nbrs: BTreeSet<AtomId> = neighbors(g, atom).into_iter().collect();
    let mut set = BTreeSet::new();
    set.insert(atom);
    remove_atoms(g, &set);
    remove_orphan_carbons(g, &nbrs);
}

pub fn erase_bond(g: &mut SceneGraph, bond: BondId) {
    if let Some(b) = g.bond(bond).cloned() {
        g.bonds.retain(|x| x.id != bond);
        scheme_ops::prune_scheme_dangling(g);
        let ends: BTreeSet<AtomId> = [b.begin, b.end].into_iter().collect();
        remove_orphan_carbons(g, &ends);
        return;
    }
    if let Some(pos) = g.ring_crossing_bonds.iter().position(|rc| rc.id == bond) {
        let rc = g.ring_crossing_bonds.remove(pos);
        let ends: BTreeSet<AtomId> = [rc.external_atom].into_iter().collect();
        remove_orphan_carbons(g, &ends);
    }
}

pub fn delete_selection(g: &mut SceneGraph, atoms: &BTreeSet<AtomId>, bonds: &BTreeSet<BondId>) {
    let mut touched: BTreeSet<AtomId> = BTreeSet::new();
    for b in &g.bonds {
        if bonds.contains(&b.id) || atoms.contains(&b.begin) || atoms.contains(&b.end) {
            touched.insert(b.begin);
            touched.insert(b.end);
        }
    }
    for rc in &g.ring_crossing_bonds {
        if bonds.contains(&rc.id) || atoms.contains(&rc.external_atom) {
            touched.insert(rc.external_atom);
        }
    }
    g.bonds.retain(|b| !bonds.contains(&b.id));
    g.ring_crossing_bonds.retain(|rc| !bonds.contains(&rc.id));
    remove_atoms(g, atoms);
    let touched: BTreeSet<AtomId> = touched.difference(atoms).copied().collect();
    remove_orphan_carbons(g, &touched);
}

pub fn move_atoms(g: &mut SceneGraph, atoms: &BTreeSet<AtomId>, dx_display: f64, dy_display: f64) {
    for a in &mut g.atoms {
        if atoms.contains(&a.id) {
            a.position = Point2D::new(a.position.x + dx_display, a.position.y - dy_display);
        }
    }
}

pub fn flip(g: &mut SceneGraph, horizontal: bool) {
    let Some((min, max)) = g.bounding_box() else {
        return;
    };
    let cx = (min.x + max.x) * 0.5;
    let cy = (min.y + max.y) * 0.5;
    for a in &mut g.atoms {
        if horizontal {
            a.position.x = 2.0 * cx - a.position.x;
        } else {
            a.position.y = 2.0 * cy - a.position.y;
        }
        if let Some(lobe) = a.radical_lobe.as_mut() {
            lobe.angle_deg = if horizontal {
                180.0 - lobe.angle_deg
            } else {
                -lobe.angle_deg
            };
        }
    }
    for b in &mut g.bonds {
        b.double_bond_offset = match b.double_bond_offset {
            DoubleBondOffset::Left => DoubleBondOffset::Right,
            DoubleBondOffset::Right => DoubleBondOffset::Left,
            other => other,
        };
    }
    scheme_ops::mirror_scheme(g, horizontal, cx, cy);
}

// ---------------------------------------------------------------------------
// Labels, elements, superatoms
// ---------------------------------------------------------------------------

fn element_table() -> &'static BTreeMap<String, u8> {
    static TABLE: OnceLock<BTreeMap<String, u8>> = OnceLock::new();
    TABLE.get_or_init(|| {
        (1u8..=118)
            .filter_map(|z| chem_rdkit_bridge::mass::element_symbol(z).map(|s| (s.to_owned(), z)))
            .collect()
    })
}

/// `(atomic number, isotope mass number or 0)` for a drawing element symbol.
#[must_use]
pub fn element_z(symbol: &str) -> Option<(u8, u16)> {
    match symbol {
        "D" => Some((1, 2)),
        "T" => Some((1, 3)),
        s => element_table().get(s).map(|&z| (z, 0)),
    }
}

/// Parses `El`, `ElH`, `ElHn`, optionally followed by a charge (`+`, `-`, `2+`, `+2`).
fn parse_element_label(text: &str) -> Option<(String, i8)> {
    let bytes = text.as_bytes();
    if bytes.is_empty() || !bytes[0].is_ascii_uppercase() {
        return None;
    }
    let mut i = 1;
    if i < bytes.len() && bytes[i].is_ascii_lowercase() {
        i += 1;
    }
    let symbol = &text[..i];
    element_z(symbol)?;
    let mut rest = &text[i..];
    if let Some(after_h) = rest.strip_prefix('H') {
        rest = after_h.trim_start_matches(|c: char| c.is_ascii_digit());
    }
    let charge: i8 = match rest {
        "" => 0,
        "+" => 1,
        "-" | "\u{2212}" => -1,
        r => {
            let sign = if r.contains('+') {
                1
            } else if r.contains('-') {
                -1
            } else {
                return None;
            };
            let digits: String = r.chars().filter(char::is_ascii_digit).collect();
            let mag: i8 = digits.parse().ok()?;
            if r.trim_matches(|c: char| c.is_ascii_digit()).len() != 1 {
                return None;
            }
            sign * mag
        }
    };
    Some((symbol.to_owned(), charge))
}

/// `(display formula, mini-SMILES with the attachment atom first)`.
const ABBREVIATIONS: &[(&str, &[&str], &str)] = &[
    ("Me", &["Me"], "C"),
    ("CH3", &["CH3"], "C"),
    ("Et", &["Et"], "CC"),
    ("nPr", &["Pr", "nPr", "n-Pr"], "CCC"),
    ("iPr", &["iPr", "i-Pr"], "C(C)C"),
    ("nBu", &["Bu", "nBu", "n-Bu"], "CCCC"),
    ("tBu", &["tBu", "t-Bu"], "C(C)(C)C"),
    ("Ph", &["Ph"], "C1=CC=CC=C1"),
    ("Bn", &["Bn"], "CC1=CC=CC=C1"),
    ("Bz", &["Bz"], "C(=O)C1=CC=CC=C1"),
    ("Ac", &["Ac"], "C(=O)C"),
    ("OAc", &["OAc"], "OC(=O)C"),
    ("NHAc", &["NHAc"], "NC(=O)C"),
    ("Boc", &["Boc"], "C(=O)OC(C)(C)C"),
    ("NHBoc", &["NHBoc"], "NC(=O)OC(C)(C)C"),
    ("Cbz", &["Cbz", "Z"], "C(=O)OCC1=CC=CC=C1"),
    ("TMS", &["TMS"], "[Si](C)(C)C"),
    ("TBS", &["TBS", "TBDMS"], "[Si](C)(C)C(C)(C)C"),
    ("TIPS", &["TIPS"], "[Si](C(C)C)(C(C)C)C(C)C"),
    ("OTMS", &["OTMS"], "O[Si](C)(C)C"),
    ("OTBS", &["OTBS"], "O[Si](C)(C)C(C)(C)C"),
    ("CO2Me", &["CO2Me", "COOMe"], "C(=O)OC"),
    ("CO2Et", &["CO2Et", "COOEt"], "C(=O)OCC"),
    ("CO2tBu", &["CO2tBu"], "C(=O)OC(C)(C)C"),
    ("COOH", &["COOH", "CO2H"], "C(=O)O"),
    ("CHO", &["CHO"], "C=O"),
    ("CONH2", &["CONH2"], "C(=O)N"),
    ("CF3", &["CF3"], "C(F)(F)F"),
    ("CCl3", &["CCl3"], "C(Cl)(Cl)Cl"),
    ("OCF3", &["OCF3"], "OC(F)(F)F"),
    ("NO2", &["NO2"], "[N+](=O)[O-]"),
    ("CN", &["CN"], "C#N"),
    ("OMe", &["OMe"], "OC"),
    ("OEt", &["OEt"], "OCC"),
    ("OPh", &["OPh"], "OC1=CC=CC=C1"),
    ("OBn", &["OBn"], "OCC1=CC=CC=C1"),
    ("SMe", &["SMe"], "SC"),
    ("NMe2", &["NMe2"], "N(C)C"),
    ("NHMe", &["NHMe"], "NC"),
    ("CH2OH", &["CH2OH"], "CO"),
    ("SO3H", &["SO3H"], "S(=O)(=O)O"),
    ("Ms", &["Ms"], "S(=O)(=O)C"),
    ("OMs", &["OMs"], "OS(=O)(=O)C"),
    ("Ts", &["Ts"], "S(=O)(=O)C1=CC=C(C)C=C1"),
    ("OTs", &["OTs"], "OS(=O)(=O)C1=CC=C(C)C=C1"),
    ("OTf", &["OTf"], "OS(=O)(=O)C(F)(F)F"),
    ("Bpin", &["Bpin", "BPin"], "B1OC(C)(C)C(C)(C)O1"),
    ("B(OH)2", &["B(OH)2", "B(OH)\u{2082}"], "B(O)O"),
    ("Fmoc", &["Fmoc"], "C(=O)OCC1C2=CC=CC=C2C3=CC=CC=C31"),
    ("NHFmoc", &["NHFmoc"], "NC(=O)OCC1C2=CC=CC=C2C3=CC=CC=C31"),
    ("PMB", &["PMB"], "CC1=CC=C(OC)C=C1"),
    ("OPMB", &["OPMB"], "OCC1=CC=C(OC)C=C1"),
    ("MOM", &["MOM"], "COC"),
    ("SEM", &["SEM"], "COCC[Si](C)(C)C"),
    ("THP", &["THP"], "C1CCCCO1"),
    ("TBDPS", &["TBDPS"], "[Si](C(C)(C)C)(C1=CC=CC=C1)C2=CC=CC=C2"),
    ("TES", &["TES"], "[Si](CC)(CC)CC"),
    ("Piv", &["Piv"], "C(=O)C(C)(C)C"),
    ("Alloc", &["Alloc"], "C(=O)OCC=C"),
    ("Troc", &["Troc"], "C(=O)OCC(Cl)(Cl)Cl"),
    ("Tr", &["Tr", "Trt"], "C(C1=CC=CC=C1)(C2=CC=CC=C2)C3=CC=CC=C3"),
    ("Ns", &["Ns"], "S(=O)(=O)C1=CC=C([N+](=O)[O-])C=C1"),
    ("Tf", &["Tf"], "S(=O)(=O)C(F)(F)F"),
    ("N3", &["N3", "N\u{2083}"], "N=[N+]=[N-]"),
    ("SO2Me", &["SO2Me", "SO\u{2082}Me"], "S(=O)(=O)C"),
    ("NHTs", &["NHTs"], "NS(=O)(=O)C1=CC=C(C)C=C1"),
    ("NHCbz", &["NHCbz"], "NC(=O)OCC1=CC=CC=C1"),
    ("NHEt", &["NHEt"], "NCC"),
    ("NHPh", &["NHPh"], "NC1=CC=CC=C1"),
    ("NEt2", &["NEt2", "NEt\u{2082}"], "N(CC)CC"),
    ("PO3H2", &["PO3H2", "PO\u{2083}H\u{2082}"], "P(=O)(O)O"),
    ("Cy", &["Cy"], "C1CCCCC1"),
    ("iBu", &["iBu", "i-Bu"], "CC(C)C"),
    ("sBu", &["sBu", "s-Bu"], "C(C)CC"),
    ("Mes", &["Mes"], "C1=C(C)C=C(C)C=C1C"),
    ("SnBu3", &["SnBu3", "SnBu\u{2083}", "Sn(nBu)3"], "[Sn](CCCC)(CCCC)CCCC"),
];

/// Abbreviation display formula + mini-SMILES for a typed label (case-sensitive, aliases allowed).
#[must_use]
pub fn lookup_abbreviation(text: &str) -> Option<(&'static str, &'static str)> {
    ABBREVIATIONS
        .iter()
        .find(|(_, aliases, _)| aliases.contains(&text))
        .map(|(display, _, smiles)| (*display, *smiles))
}

/// All supported abbreviation display names (for UI hints).
#[must_use]
pub fn abbreviation_names() -> Vec<&'static str> {
    ABBREVIATIONS.iter().map(|(d, _, _)| *d).collect()
}

/// Minimal SMILES subset parser for the abbreviation table (organic subset, `[El±]` brackets,
/// branches, `=`/`#` bonds, single-digit ring closures). First atom = attachment atom.
/// Mini-SMILES parse result: `(element, formal charge)` atoms + `(from, to, order)` bonds.
type MiniGraph = (Vec<(String, i8)>, Vec<(usize, usize, BondOrder)>);

fn parse_mini_smiles(src: &str) -> Result<MiniGraph, String> {
    let chars: Vec<char> = src.chars().collect();
    let mut atoms: Vec<(String, i8)> = Vec::new();
    let mut bonds = Vec::new();
    let mut stack: Vec<usize> = Vec::new();
    let mut prev: Option<usize> = None;
    let mut pending = BondOrder::Single;
    let mut rings: BTreeMap<char, (usize, BondOrder)> = BTreeMap::new();
    let mut i = 0;
    while i < chars.len() {
        let c = chars[i];
        match c {
            '(' => {
                stack.push(prev.ok_or("branch before atom")?);
                i += 1;
            }
            ')' => {
                prev = Some(stack.pop().ok_or("unbalanced branch")?);
                i += 1;
            }
            '=' => {
                pending = BondOrder::Double;
                i += 1;
            }
            '#' => {
                pending = BondOrder::Triple;
                i += 1;
            }
            '-' => {
                pending = BondOrder::Single;
                i += 1;
            }
            d if d.is_ascii_digit() => {
                let cur = prev.ok_or("ring closure before atom")?;
                if let Some((other, ord)) = rings.remove(&d) {
                    let order = if pending == BondOrder::Single { ord } else { pending };
                    bonds.push((other, cur, order));
                } else {
                    rings.insert(d, (cur, pending));
                }
                pending = BondOrder::Single;
                i += 1;
            }
            '[' => {
                let close = chars[i..].iter().position(|&x| x == ']').ok_or("unclosed [")? + i;
                let inner: String = chars[i + 1..close].iter().collect();
                let (sym, charge) = if let Some(s) = inner.strip_suffix('+') {
                    (s.to_owned(), 1)
                } else if let Some(s) = inner.strip_suffix('-') {
                    (s.to_owned(), -1)
                } else {
                    (inner, 0)
                };
                let idx = atoms.len();
                atoms.push((sym, charge));
                if let Some(p) = prev {
                    bonds.push((p, idx, pending));
                }
                pending = BondOrder::Single;
                prev = Some(idx);
                i = close + 1;
            }
            _ => {
                let two: String = chars[i..chars.len().min(i + 2)].iter().collect();
                let sym = if two == "Cl" || two == "Br" {
                    i += 2;
                    two
                } else {
                    i += 1;
                    c.to_string()
                };
                if element_z(&sym).is_none() {
                    return Err(format!("unknown element `{sym}` in `{src}`"));
                }
                let idx = atoms.len();
                atoms.push((sym, 0));
                if let Some(p) = prev {
                    bonds.push((p, idx, pending));
                }
                pending = BondOrder::Single;
                prev = Some(idx);
            }
        }
    }
    if !rings.is_empty() || !stack.is_empty() {
        return Err(format!("unbalanced mini-SMILES `{src}`"));
    }
    Ok((atoms, bonds))
}

fn build_superatom_subgraph(smiles: &str, bond_len: f64) -> Result<SuperatomSubgraph, String> {
    let (atoms, bonds) = parse_mini_smiles(smiles)?;
    let mut sg = SceneGraph::new("internal");
    for (i, (el, q)) in atoms.iter().enumerate() {
        let mut a = SceneAtom::new(AtomId(i as u64 + 1), el.clone(), bond_len * i as f64 * 0.8, 0.0);
        a.formal_charge = *q;
        sg.atoms.push(a);
    }
    for (k, (u, v, o)) in bonds.iter().enumerate() {
        sg.bonds.push(SceneBond::new(
            BondId(k as u64 + 1),
            AtomId(*u as u64 + 1),
            AtomId(*v as u64 + 1),
            *o,
        ));
    }
    // The attachment atom carries one extra (external) bond: perceive H as if it existed.
    recompute_implicit_h(&mut sg);
    if let Some(a0) = sg.atoms.first_mut() {
        a0.implicit_h = a0.implicit_h.saturating_sub(1);
    }
    Ok(SuperatomSubgraph {
        atoms: sg.atoms,
        bonds: sg.bonds,
        internal_attachment_atom: AtomId(1),
    })
}

/// Sets an element (`N`, `OH`, `NH2`, `Cl`, `O-`, `NH3+`), a non-destructive superatom
/// (`NHBoc`, `CO2Me`, `Bpin`, `Fmoc`, `PMB`, `SnBu3`, ...), or a custom free-text generic
/// label (`R¹`, `R²`, `Ar`, `Het`, `PG`, `Nu`, `E⁺`, `LG`, `X¹`, `FG`).
/// Creates a lone atom when `atom` is `None`.
pub fn set_label(
    g: &mut SceneGraph,
    atom: Option<AtomId>,
    at_display: (f64, f64),
    text: &str,
    bond_len: f64,
) -> Result<String, String> {
    let text = text.trim();
    if text.is_empty() {
        return Err("label text is empty".into());
    }
    if text.len() > chem_model::MAX_LABEL_BYTES {
        return Err(format!(
            "label exceeds maximum length ({} bytes)",
            chem_model::MAX_LABEL_BYTES
        ));
    }
    let abbreviation = lookup_abbreviation(text);
    // `Ar` is universally "Aryl" in organic drawing, not covalently bonded Argon.
    let is_organic_generic = text == "Ar";
    let element = if abbreviation.is_none() && !is_organic_generic {
        parse_element_label(text)
    } else {
        None
    };

    let target = match atom {
        Some(a) => a,
        None => add_atom(g, "C", display_to_scene(at_display.0, at_display.1)),
    };
    g.superatoms.retain(|s| s.attachment_atom != target);

    if let Some((el, charge)) = element {
        let a = g
            .atoms
            .iter_mut()
            .find(|a| a.id == target)
            .ok_or("atom vanished")?;
        a.element = el.clone();
        a.formal_charge = charge;
        a.radical_electrons = 0;
        a.explicit_h = 0;
        a.label_override = None;
        a.isotope = None;
        return Ok(format!("Set {target} -> {text}"));
    }

    if let Some((display, smiles)) = abbreviation {
        let subgraph = build_superatom_subgraph(smiles, bond_len)?;
        let next_sid = g.superatoms.iter().map(|s| s.id.0).max().unwrap_or(0) + 1;
        let a = g
            .atoms
            .iter_mut()
            .find(|a| a.id == target)
            .ok_or("atom vanished")?;
        a.element = "*".into();
        a.formal_charge = 0;
        a.radical_electrons = 0;
        a.explicit_h = 0;
        a.label_override = None;
        a.isotope = None;
        g.superatoms.push(SuperatomGroup {
            id: SuperatomId(next_sid),
            attachment_atom: target,
            display_formula: display.to_owned(),
            collapsed: true,
            auto_rtl: true,
            internal_subgraph: subgraph,
        });
        return Ok(format!("Applied superatom {display} on {target}"));
    }

    // Free-text generic / custom atom label (R¹, R², Ar, Het, PG, Nu, E⁺, LG, X¹, FG, ...).
    let a = g
        .atoms
        .iter_mut()
        .find(|a| a.id == target)
        .ok_or("atom vanished")?;
    a.element = "*".into();
    a.formal_charge = 0;
    a.radical_electrons = 0;
    a.explicit_h = 0;
    a.label_override = Some(text.to_owned());
    a.isotope = None;
    Ok(format!("Set label {text} on {target}"))
}

/// Generic `R` / `X` / `Q` attachment label (dummy atom).
pub fn set_generic(g: &mut SceneGraph, atom: AtomId, label: &str) -> Result<(), String> {
    g.superatoms.retain(|s| s.attachment_atom != atom);
    let a = g
        .atoms
        .iter_mut()
        .find(|a| a.id == atom)
        .ok_or_else(|| format!("atom {atom} not found"))?;
    a.element = "*".into();
    a.label_override = Some(label.to_owned());
    a.formal_charge = 0;
    a.radical_electrons = 0;
    a.explicit_h = 0;
    Ok(())
}

pub fn set_double_offset(g: &mut SceneGraph, bond: BondId, offset: DoubleBondOffset) -> Result<(), String> {
    let b = g
        .bonds
        .iter_mut()
        .find(|b| b.id == bond)
        .ok_or_else(|| format!("bond {bond} not found"))?;
    if b.order != BondOrder::Double {
        return Err("double-bond offset applies to double bonds only".into());
    }
    b.double_bond_offset = offset;
    Ok(())
}

// ---------------------------------------------------------------------------
// Chemistry export: flatten superatoms, V3000 molblock, pure-Rust composition
// ---------------------------------------------------------------------------

/// Maps each 0-indexed atom position in [`flatten_superatoms`] back to its owning [`AtomId`]
/// in `g` (collapsed superatom internal atoms map back to the superatom's `attachment_atom`).
#[must_use]
pub fn flat_to_scene_atom_map(g: &SceneGraph) -> Vec<AtomId> {
    let collapsed: BTreeMap<AtomId, &SuperatomGroup> = g
        .superatoms
        .iter()
        .filter(|s| s.collapsed)
        .map(|s| (s.attachment_atom, s))
        .collect();
    let mut map = Vec::with_capacity(g.atoms.len());
    for a in &g.atoms {
        if let Some(sup) = collapsed.get(&a.id) {
            for _ in &sup.internal_subgraph.atoms {
                map.push(a.id);
            }
        } else {
            map.push(a.id);
        }
    }
    map
}

/// Expands every collapsed superatom into real atoms (for formula / molblock / InChIKey).
#[must_use]
pub fn flatten_superatoms(g: &SceneGraph) -> SceneGraph {
    let collapsed: BTreeMap<AtomId, &SuperatomGroup> = g
        .superatoms
        .iter()
        .filter(|s| s.collapsed)
        .map(|s| (s.attachment_atom, s))
        .collect();
    let mut out = SceneGraph::new(&g.style_id);
    let mut next = g.atoms.iter().map(|a| a.id.0).max().unwrap_or(0) + 1;
    let mut remap: BTreeMap<AtomId, AtomId> = BTreeMap::new();
    let mut internal_bonds: Vec<(AtomId, AtomId, BondOrder)> = Vec::new();

    for a in &g.atoms {
        if let Some(sup) = collapsed.get(&a.id) {
            let mut local: BTreeMap<AtomId, AtomId> = BTreeMap::new();
            for ia in &sup.internal_subgraph.atoms {
                let mut na = ia.clone();
                na.id = AtomId(next);
                next += 1;
                na.position = add(a.position, ia.position);
                local.insert(ia.id, na.id);
                out.atoms.push(na);
            }
            for ib in &sup.internal_subgraph.bonds {
                if let (Some(&u), Some(&v)) = (local.get(&ib.begin), local.get(&ib.end)) {
                    internal_bonds.push((u, v, ib.order));
                }
            }
            if let Some(&att) = local.get(&sup.internal_subgraph.internal_attachment_atom) {
                remap.insert(a.id, att);
            }
        } else {
            out.atoms.push(a.clone());
        }
    }
    let mut bid = 1u64;
    for b in &g.bonds {
        let mut nb = b.clone();
        nb.id = BondId(bid);
        bid += 1;
        nb.begin = remap.get(&b.begin).copied().unwrap_or(b.begin);
        nb.end = remap.get(&b.end).copied().unwrap_or(b.end);
        out.bonds.push(nb);
    }
    for (u, v, o) in internal_bonds {
        out.bonds.push(SceneBond::new(BondId(bid), u, v, o));
        bid += 1;
    }
    out
}

/// Writes an RDKit-readable V3000 molblock (atom order == `g.atoms` order, Y-up coordinates).
#[must_use]
pub fn write_molblock_v3000(g: &SceneGraph) -> String {
    use std::fmt::Write as _;
    let index: BTreeMap<AtomId, usize> = g
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| (a.id, i + 1))
        .collect();
    let mut s = String::new();
    s.push_str("\n  BondSmith\n\n");
    s.push_str("  0  0  0     0  0            999 V3000\n");
    s.push_str("M  V30 BEGIN CTAB\n");
    let _ = writeln!(s, "M  V30 COUNTS {} {} 0 0 0", g.atoms.len(), g.bonds.len());
    s.push_str("M  V30 BEGIN ATOM\n");
    for (i, a) in g.atoms.iter().enumerate() {
        let trimmed = a.element.trim();
        let (sym, iso) = match trimmed {
            "D" => ("H".to_owned(), a.isotope.or(Some(2u16))),
            "T" => ("H".to_owned(), a.isotope.or(Some(3u16))),
            "*" | "Ar" => ("*".to_owned(), None),
            other if element_z(other).is_some() => (other.to_owned(), a.isotope),
            _ => ("*".to_owned(), None),
        };
        let _ = write!(
            s,
            "M  V30 {} {} {:.4} {:.4} 0 0",
            i + 1,
            sym,
            a.position.x / 14.4,
            a.position.y / 14.4
        );
        if a.formal_charge != 0 {
            let _ = write!(s, " CHG={}", a.formal_charge);
        }
        if a.radical_electrons > 0 {
            let rad = if a.radical_electrons == 1 { 2 } else { 3 };
            let _ = write!(s, " RAD={rad}");
        }
        if a.explicit_h > 0 {
            let _ = write!(s, " HCOUNT={}", a.explicit_h);
        }
        if let Some(m) = iso {
            let _ = write!(s, " MASS={m}");
        }
        s.push('\n');
    }
    s.push_str("M  V30 END ATOM\n");
    s.push_str("M  V30 BEGIN BOND\n");
    for (i, b) in g.bonds.iter().enumerate() {
        let ty = match b.order {
            BondOrder::Single | BondOrder::Quadruple => 1,
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            BondOrder::Aromatic => 4,
        };
        let (Some(u), Some(v)) = (index.get(&b.begin), index.get(&b.end)) else {
            continue;
        };
        let _ = write!(s, "M  V30 {} {ty} {u} {v}", i + 1);
        match b.stereo {
            BondStereo::SolidWedge if ty == 1 => s.push_str(" CFG=1"),
            BondStereo::HashedWedge if ty == 1 => s.push_str(" CFG=3"),
            BondStereo::Wavy if ty == 1 || ty == 2 => s.push_str(" CFG=2"),
            _ => {}
        }
        s.push('\n');
    }
    s.push_str("M  V30 END BOND\n");
    s.push_str("M  V30 END CTAB\n");
    s.push_str("M  END\n");
    s
}

/// Pure-Rust composition (heavy atoms + perceived implicit H). Returns `(composition, dummy_count)`.
#[must_use]
pub fn composition_of(g: &SceneGraph) -> (Composition, usize) {
    let mut c = Composition::new();
    let mut dummies = 0usize;
    let mut charge = 0i32;
    for a in &g.atoms {
        charge += i32::from(a.formal_charge);
        match element_z(&a.element) {
            Some((z, iso_default)) => {
                let iso = a.isotope.unwrap_or(iso_default);
                c.add(z, iso, 1);
            }
            None => {
                dummies += 1;
                continue;
            }
        }
        let h = u32::from(a.implicit_h) + u32::from(a.explicit_h);
        if h > 0 {
            c.add(1, 0, h);
        }
    }
    c.set_net_charge(charge);
    (c, dummies)
}

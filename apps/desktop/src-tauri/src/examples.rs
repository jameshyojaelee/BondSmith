//! Curated offline lab workflow examples matching `ExamplesGalleryModal.tsx`.
//!
//! Provides four one-click publication-grade examples that ALWAYS work offline out-of-the-box:
//! - `"suzuki_scheme"`: 4-bromoanisole + phenylboronic acid → 4-methoxybiphenyl Suzuki–Miyaura
//!   reaction scheme with catalyst/solvent conditions (`SchemeArrow` + `+` stamp).
//! - `"paclitaxel_plate"`: Full Paclitaxel (`C47H51NO14`) with all 11 stereocenters and clean
//!   ACS 14.4 pt 2D coordinates (RDKit CoordGen when loaded, exact pre-baked 14.4 pt fallback table
//!   when offline without RDKit).
//! - `"phenylacetaldehyde_nmr"`: Phenylacetaldehyde (`O=CCc1ccccc1`) paired with the authentic
//!   BMRB `bmse000427` Bruker ¹H dataset when present in bundled resources/repo, or a chemically
//!   faithful high-resolution synthetic 500 MHz ¹H NMR spectrum in CDCl₃ as a guaranteed offline
//!   fallback.
//! - `"ibuprofen_stereo"`: `(S)`-Ibuprofen (`CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O`) with an explicit
//!   wedged `(S)` stereocenter ready for Structure Check, Med-Chem scorecard, and AI prompting.

use std::f64::consts::PI;
use std::path::PathBuf;

use chem_layout::scene_from_molecule_2d;
use chem_model::{
    ArrowKind, AtomId, BondId, BondOrder, BondStereo, ChemStamp, ChemStampKind, DEFAULT_STYLE_ID,
    JournalStyle, Point2D, RichText, SceneAtom, SceneBond, SceneGraph, SchemeArrow,
};
use serde::Serialize;

use crate::backend::EngineCore;
use crate::draw_ops;
use crate::multi_spectra_import::{DetectedVendorFormat, ImportedSpectrum1D, load_multi_vendor_1d};
use crate::scheme_ops;

/// Canonical example IDs matching `LabExampleId` in `ExamplesGalleryModal.tsx`.
pub const LAB_EXAMPLE_IDS: [&str; 4] = [
    "suzuki_scheme",
    "paclitaxel_plate",
    "phenylacetaldehyde_nmr",
    "ibuprofen_stereo",
];

const SUZUKI_BROMOANISOLE_SMILES: &str = "COc1ccc(Br)cc1";
const SUZUKI_BORONIC_ACID_SMILES: &str = "OB(O)c1ccccc1";
const SUZUKI_PRODUCT_SMILES: &str = "COc1ccc(-c2ccccc2)cc1";

/// Canonical isomeric SMILES for Paclitaxel (`C47H51NO14`, 11 stereocenters).
const PACLITAXEL_SMILES: &str = "CC1=C2[C@@]([C@]([C@H]([C@@H]3[C@]4([C@H](OC4)C[C@@H]([C@]3(C(=O)[C@@H]2OC(=O)C)C)O)OC(=O)C)OC(=O)c5ccccc5)(C[C@@H]1OC(=O)[C@H](O)[C@@H](NC(=O)c6ccccc6)c7ccccc7)O)(C)C";

/// Canonical SMILES for phenylacetaldehyde (`C8H8O`).
const PHENYLACETALDEHYDE_SMILES: &str = "O=CCc1ccccc1";

/// Canonical isomeric SMILES for `(S)`-Ibuprofen (`C13H18O2`, verified `(S)` via IUPAC 2013 CIP).
const S_IBUPROFEN_SMILES: &str = "CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O";

/// Complete payload for one curated lab workflow example.
#[derive(Debug, Clone, Serialize)]
pub struct LoadedLabExample {
    pub id: String,
    pub title: String,
    pub mode: String,
    pub scene: SceneGraph,
    pub spectrum: Option<ImportedSpectrum1D>,
    pub bruker_path: Option<PathBuf>,
    pub toast_message: String,
}

/// Returns the ordered list of all curated lab example IDs.
#[must_use]
pub fn list_lab_example_ids() -> &'static [&'static str] {
    &LAB_EXAMPLE_IDS
}

/// Returns the canonical ACS Journal 14.4 pt [`JournalStyle`] without touching disk.
#[must_use]
pub fn acs_14_4pt_style() -> JournalStyle {
    const ACS_TOML: &str = include_str!("../../../../styles/acs_journal_14_4pt.toml");
    JournalStyle::from_toml_str("acs_journal_14_4pt.toml", ACS_TOML)
        .expect("embedded acs_journal_14_4pt.toml must always parse and validate")
}

/// Attempts to build a 2D [`SceneGraph`] from SMILES via the lazy `libchem_rdkit` bridge.
fn try_scene_from_smiles_rdkit(smiles: &str, style: &JournalStyle) -> Option<SceneGraph> {
    let bridge = chem_rdkit_bridge::bridge().ok()?;
    let mol = bridge.from_smiles(smiles).ok()?;
    let mut scene = scene_from_molecule_2d(&mol, style);
    if scene.validate().is_ok() {
        Some(scene)
    } else {
        draw_ops::recompute_implicit_h(&mut scene);
        scene.validate().ok().map(|()| scene)
    }
}

/// Recenters all atoms, arrows, stamps, and text boxes around `(0, 0)` in scene space.
fn center_scene_at_origin(scene: &mut SceneGraph) {
    let Some((min, max)) = scene.bounding_box() else {
        return;
    };
    let cx = 0.5 * (min.x + max.x);
    let cy = 0.5 * (min.y + max.y);
    for a in &mut scene.atoms {
        a.position = Point2D::new(a.position.x - cx, a.position.y - cy);
    }
    for arr in &mut scene.arrows {
        arr.start = Point2D::new(arr.start.x - cx, arr.start.y - cy);
        arr.end = Point2D::new(arr.end.x - cx, arr.end.y - cy);
        if let Some(ctrl) = arr.control.as_mut() {
            *ctrl = Point2D::new(ctrl.x - cx, ctrl.y - cy);
        }
    }
    for stm in &mut scene.stamps {
        stm.pos = Point2D::new(stm.pos.x - cx, stm.pos.y - cy);
    }
    for tb in &mut scene.text_boxes {
        tb.pos = Point2D::new(tb.pos.x - cx, tb.pos.y - cy);
    }
}

/// Minimal scene-space (Y-up) drawing helper for deterministic pure-Rust molecular fallbacks.
struct FallbackPen {
    g: SceneGraph,
    l: f64,
}

impl FallbackPen {
    fn new(style: &JournalStyle) -> Self {
        Self {
            g: SceneGraph::new(&style.id),
            l: style.geometry.fixed_bond_length_pt,
        }
    }

    fn atom(&mut self, el: &str, x: f64, y: f64) -> AtomId {
        let id = scheme_ops::next_atom_id(&self.g);
        self.g.atoms.push(SceneAtom::new(id, el, x, y));
        id
    }

    fn bond(&mut self, a: AtomId, b: AtomId, order: BondOrder) -> BondId {
        let id = scheme_ops::next_bond_id(&self.g);
        self.g.bonds.push(SceneBond::new(id, a, b, order));
        id
    }

    fn bond_stereo(&mut self, a: AtomId, b: AtomId, order: BondOrder, stereo: BondStereo) -> BondId {
        let id = scheme_ops::next_bond_id(&self.g);
        let mut bd = SceneBond::new(id, a, b, order);
        bd.stereo = stereo;
        self.g.bonds.push(bd);
        id
    }

    fn pos(&self, a: AtomId) -> Point2D {
        self.g
            .atom(a)
            .map_or(Point2D::new(0.0, 0.0), |x| x.position)
    }

    fn branch(&mut self, from: AtomId, deg: f64, el: &str, order: BondOrder) -> AtomId {
        let p = self.pos(from);
        let r = deg * PI / 180.0;
        let id = self.atom(el, p.x + self.l * r.cos(), p.y + self.l * r.sin());
        self.bond(from, id, order);
        id
    }

    fn branch_stereo(
        &mut self,
        from: AtomId,
        deg: f64,
        el: &str,
        order: BondOrder,
        stereo: BondStereo,
    ) -> AtomId {
        let p = self.pos(from);
        let r = deg * PI / 180.0;
        let id = self.atom(el, p.x + self.l * r.cos(), p.y + self.l * r.sin());
        self.bond_stereo(from, id, order, stereo);
        id
    }

    /// Flat-side hexagon (left vertex at 180°, right vertex at 0°) for crisp horizontal para-chains.
    fn horizontal_benzene(&mut self, cx: f64, cy: f64) -> [AtomId; 6] {
        // Vertices: 0 = 0° (right), 1 = 60°, 2 = 120°, 3 = 180° (left), 4 = 240°, 5 = 300°.
        let mut ids = [AtomId(0); 6];
        for (k, id) in ids.iter_mut().enumerate() {
            let r = (60.0 * k as f64) * PI / 180.0;
            *id = self.atom("C", cx + self.l * r.cos(), cy + self.l * r.sin());
        }
        for k in 0..6 {
            let order = if k % 2 == 0 {
                BondOrder::Double
            } else {
                BondOrder::Single
            };
            self.bond(ids[k], ids[(k + 1) % 6], order);
        }
        ids
    }

    fn finish(mut self) -> Result<SceneGraph, String> {
        draw_ops::recompute_implicit_h(&mut self.g);
        center_scene_at_origin(&mut self.g);
        self.g
            .validate()
            .map_err(|e| format!("example fallback failed scene validation: {e}"))?;
        Ok(self.g)
    }
}

// ============================================================================
// 1. Suzuki–Miyaura Reaction Scheme
// ============================================================================

fn fallback_bromoanisole(style: &JournalStyle) -> Result<SceneGraph, String> {
    let mut pen = FallbackPen::new(style);
    let ring = pen.horizontal_benzene(0.0, 0.0);
    // Para methoxy on left (vertex 3 at 180°), Br on right (vertex 0 at 0°).
    let o = pen.branch(ring[3], 180.0, "O", BondOrder::Single);
    pen.branch(o, 120.0, "C", BondOrder::Single);
    pen.branch(ring[0], 0.0, "Br", BondOrder::Single);
    pen.finish()
}

fn fallback_phenylboronic_acid(style: &JournalStyle) -> Result<SceneGraph, String> {
    let mut pen = FallbackPen::new(style);
    let ring = pen.horizontal_benzene(0.0, 0.0);
    let b = pen.branch(ring[0], 0.0, "B", BondOrder::Single);
    pen.branch(b, 60.0, "O", BondOrder::Single);
    pen.branch(b, -60.0, "O", BondOrder::Single);
    pen.finish()
}

fn fallback_methoxybiphenyl(style: &JournalStyle) -> Result<SceneGraph, String> {
    let mut pen = FallbackPen::new(style);
    let l = pen.l;
    let left_ring = pen.horizontal_benzene(0.0, 0.0);
    let o = pen.branch(left_ring[3], 180.0, "O", BondOrder::Single);
    pen.branch(o, 120.0, "C", BondOrder::Single);
    // Right benzene connected by a 14.4 pt single bond from left_ring[0] (at +l, 0) to right_ring[3] (at +2l, 0).
    let right_ring = pen.horizontal_benzene(3.0 * l, 0.0);
    pen.bond(left_ring[0], right_ring[3], BondOrder::Single);
    pen.finish()
}

/// Builds the Suzuki–Miyaura reaction scheme (`4-bromoanisole` + `phenylboronic acid` →
/// `4-methoxybiphenyl`) using RDKit 2D coordinates when available, with a deterministic pure-Rust
/// ACS fallback so it never fails.
pub fn build_suzuki_scheme(style: &JournalStyle) -> Result<SceneGraph, String> {
    let r1 = match try_scene_from_smiles_rdkit(SUZUKI_BROMOANISOLE_SMILES, style) {
        Some(s) => s,
        None => fallback_bromoanisole(style)?,
    };
    let r2 = match try_scene_from_smiles_rdkit(SUZUKI_BORONIC_ACID_SMILES, style) {
        Some(s) => s,
        None => fallback_phenylboronic_acid(style)?,
    };
    let prod = match try_scene_from_smiles_rdkit(SUZUKI_PRODUCT_SMILES, style) {
        Some(s) => s,
        None => fallback_methoxybiphenyl(style)?,
    };

    assemble_suzuki_scheme(style, &r1, &r2, &prod)
}

/// Pure-Rust deterministic Suzuki–Miyaura scheme builder (bypasses RDKit; used in unit tests).
#[cfg(test)]
fn build_suzuki_scheme_fallback(style: &JournalStyle) -> Result<SceneGraph, String> {
    let r1 = fallback_bromoanisole(style)?;
    let r2 = fallback_phenylboronic_acid(style)?;
    let prod = fallback_methoxybiphenyl(style)?;
    assemble_suzuki_scheme(style, &r1, &r2, &prod)
}

fn assemble_suzuki_scheme(
    style: &JournalStyle,
    r1: &SceneGraph,
    r2: &SceneGraph,
    prod: &SceneGraph,
) -> Result<SceneGraph, String> {
    let l = style.geometry.fixed_bond_length_pt;
    let mut scene = SceneGraph::new(&style.id);

    let span_of = |frag: &SceneGraph| -> (f64, f64, f64) {
        if let Some((min, max)) = frag.bounding_box() {
            (min.x, max.x, 0.5 * (min.y + max.y))
        } else {
            (0.0, 0.0, 0.0)
        }
    };

    let (r1_min_x, r1_max_x, r1_cy) = span_of(r1);
    let (r2_min_x, r2_max_x, r2_cy) = span_of(r2);
    let (p_min_x, p_max_x, p_cy) = span_of(prod);

    let mut cursor_x = 0.0_f64;

    // 1. Place 4-bromoanisole starting at cursor_x.
    let r1_dx = cursor_x - r1_min_x;
    scheme_ops::merge_fragment(&mut scene, r1, r1_dx, -r1_cy);
    cursor_x += (r1_max_x - r1_min_x) + 1.35 * l;

    // 2. Place "+" stamp between reactants.
    let plus_id = scheme_ops::next_stamp_id(&scene);
    scene.stamps.push(ChemStamp {
        id: plus_id,
        kind: ChemStampKind::PlusSign,
        pos: Point2D::new(cursor_x, 0.0),
        scale: 1.0,
        color: None,
        fill_hex: None,
        label: None,
    });
    cursor_x += 1.35 * l;

    // 3. Place phenylboronic acid.
    let r2_dx = cursor_x - r2_min_x;
    scheme_ops::merge_fragment(&mut scene, r2, r2_dx, -r2_cy);
    cursor_x += (r2_max_x - r2_min_x) + 1.6 * l;

    // 4. Place reaction arrow with clean catalyst/solvent condition labels:
    //    "Pd(PPh3)4 (5 mol%), K2CO3" above and "THF/H2O (4:1), 80 °C, 12 h" below.
    let arrow_len = (7.2 * l).max(104.0);
    let arrow_start = Point2D::new(cursor_x, 0.0);
    let arrow_end = Point2D::new(cursor_x + arrow_len, 0.0);
    let arrow_id = scheme_ops::next_arrow_id(&scene);
    scene.arrows.push(SchemeArrow {
        id: arrow_id,
        kind: ArrowKind::Straight,
        start: arrow_start,
        end: arrow_end,
        control: None,
        color: None,
        width_pt: None,
        fill_hex: None,
        above_label: Some(RichText::from_markup("Pd(PPh_3)_4 (5 mol%), K_2CO_3")),
        below_label: Some(RichText::from_markup("THF/H_2O (4:1), 80 °C, 12 h")),
        above_offset_pt: 0.0,
        below_offset_pt: 0.0,
    });
    cursor_x += arrow_len + 1.6 * l;

    // 5. Place 4-methoxybiphenyl product.
    let p_dx = cursor_x - p_min_x;
    let _ = p_max_x;
    scheme_ops::merge_fragment(&mut scene, prod, p_dx, -p_cy);

    center_scene_at_origin(&mut scene);
    scene
        .validate()
        .map_err(|e| format!("suzuki_scheme failed validation: {e}"))?;
    Ok(scene)
}

// ============================================================================
// 2. Paclitaxel ACS 14.4 pt Publication Plate (C47H51NO14, 11 Stereocenters)
// ============================================================================

/// Pre-baked CoordGen 2D coordinates (scaled to 14.4 pt median bond length, centered at origin)
/// for full Paclitaxel (`C47H51NO14`, 62 heavy atoms, 11 stereocenters) so the publication plate
/// renders identically even without `libchem_rdkit` loaded.
const PACLITAXEL_ATOMS_14_4PT: [(&str, f64, f64, u8, Option<&str>); 62] = [
    ("C", -13.9831, -41.8656, 3, None),
    ("C", -2.1371, -33.9770, 0, None),
    ("C", 11.0396, -39.8064, 0, None),
    ("C", 19.5993, -32.1020, 0, None),
    ("C", 22.1338, -20.8234, 0, Some("S")),
    ("C", 34.7546, -18.1967, 1, Some("S")),
    ("C", 45.2210, -29.5156, 1, Some("R")),
    ("C", 58.4092, -24.3976, 0, Some("S")),
    ("C", 69.8059, -33.4787, 1, Some("R")),
    ("O", 78.7285, -22.2375, 0, None),
    ("C", 67.4384, -13.1565, 2, None),
    ("C", 67.9424, -48.1847, 2, None),
    ("C", 54.6247, -54.1321, 1, Some("S")),
    ("C", 43.1704, -45.7884, 0, Some("S")),
    ("C", 29.5214, -55.7133, 0, None),
    ("O", 32.2662, -69.8663, 0, None),
    ("C", 14.7521, -52.0066, 1, Some("R")),
    ("O", 5.8035, -63.4033, 0, None),
    ("C", -8.1393, -62.8330, 0, None),
    ("O", -15.5441, -75.1456, 0, None),
    ("C", -14.8385, -50.4715, 3, None),
    ("C", 43.1704, -60.1862, 3, None),
    ("O", 53.1155, -68.4378, 1, None),
    ("O", 50.0424, -13.4675, 0, None),
    ("C", 55.3216, -0.7603, 0, None),
    ("O", 69.5985, 1.2989, 0, None),
    ("C", 46.5689, 9.9768, 3, None),
    ("O", 40.5408, -5.2303, 0, None),
    ("C", 33.7638, 6.4688, 0, None),
    ("O", 19.3977, 6.6877, 0, None),
    ("C", 41.3645, 18.6316, 0, None),
    ("C", 34.3168, 31.1256, 1, None),
    ("C", 41.6122, 43.5016, 1, None),
    ("C", 56.0100, 43.3576, 1, None),
    ("C", 63.1124, 30.8866, 1, None),
    ("C", 55.7710, 18.5308, 1, None),
    ("C", 10.5499, -12.1974, 2, None),
    ("C", -2.5835, -19.1385, 1, Some("S")),
    ("O", -15.3569, -11.7797, 0, None),
    ("C", -15.6651, 2.8715, 0, None),
    ("O", -3.3467, 10.2936, 0, None),
    ("C", -28.4817, 10.0430, 1, Some("R")),
    ("O", -40.8807, 2.6843, 1, None),
    ("C", -28.6948, 24.6425, 1, Some("S")),
    ("N", -41.2579, 31.8025, 1, None),
    ("C", -41.2810, 46.2953, 0, None),
    ("O", -28.8129, 53.4985, 0, None),
    ("C", -53.7865, 53.5446, 0, None),
    ("C", -66.2489, 46.3385, 1, None),
    ("C", -78.7285, 53.5417, 1, None),
    ("C", -78.7228, 67.9395, 1, None),
    ("C", -66.2604, 75.1456, 1, None),
    ("C", -53.7779, 67.9424, 1, None),
    ("C", -16.3592, 31.9321, 0, None),
    ("C", -16.3765, 46.3328, 1, None),
    ("C", -3.9314, 53.5677, 1, None),
    ("C", 8.5454, 46.3673, 1, None),
    ("C", 8.6001, 31.9666, 1, None),
    ("C", -3.8623, 24.7663, 1, None),
    ("O", 25.2444, -6.7626, 1, None),
    ("C", 25.4057, -45.2930, 3, None),
    ("C", 33.9424, -30.7022, 3, None),
];

/// Pre-baked bond table for Paclitaxel (`(begin_idx, end_idx, order_code, stereo_code)`):
/// `order_code`: `1` = Single, `2` = Double; `stereo_code`: `0` = None, `1` = SolidWedge, `2` = HashedWedge.
const PACLITAXEL_BONDS: [(u64, u64, u8, u8); 68] = [
    (0, 1, 1, 0),
    (1, 2, 2, 0),
    (2, 3, 1, 0),
    (3, 4, 1, 0),
    (4, 5, 1, 0),
    (6, 5, 1, 2),
    (6, 7, 1, 0),
    (7, 8, 1, 0),
    (8, 9, 1, 0),
    (9, 10, 1, 0),
    (8, 11, 1, 2),
    (11, 12, 1, 0),
    (12, 13, 1, 0),
    (13, 14, 1, 0),
    (14, 15, 2, 0),
    (14, 16, 1, 0),
    (16, 17, 1, 2),
    (17, 18, 1, 0),
    (18, 19, 2, 0),
    (18, 20, 1, 0),
    (13, 21, 1, 2),
    (12, 22, 1, 2),
    (7, 23, 1, 1),
    (23, 24, 1, 0),
    (24, 25, 2, 0),
    (24, 26, 1, 0),
    (5, 27, 1, 1),
    (27, 28, 1, 0),
    (28, 29, 2, 0),
    (28, 30, 1, 0),
    (30, 31, 2, 0),
    (31, 32, 1, 0),
    (32, 33, 2, 0),
    (33, 34, 1, 0),
    (34, 35, 2, 0),
    (4, 36, 1, 0),
    (36, 37, 1, 0),
    (37, 38, 1, 1),
    (38, 39, 1, 0),
    (39, 40, 2, 0),
    (39, 41, 1, 0),
    (41, 42, 1, 2),
    (41, 43, 1, 0),
    (43, 44, 1, 1),
    (44, 45, 1, 0),
    (45, 46, 2, 0),
    (45, 47, 1, 0),
    (47, 48, 2, 0),
    (48, 49, 1, 0),
    (49, 50, 2, 0),
    (50, 51, 1, 0),
    (51, 52, 2, 0),
    (43, 53, 1, 0),
    (53, 54, 2, 0),
    (54, 55, 1, 0),
    (55, 56, 2, 0),
    (56, 57, 1, 0),
    (57, 58, 2, 0),
    (4, 59, 1, 2),
    (3, 60, 1, 0),
    (3, 61, 1, 0),
    (37, 1, 1, 0),
    (16, 2, 1, 0),
    (13, 6, 1, 0),
    (10, 7, 1, 0),
    (35, 30, 1, 0),
    (52, 47, 1, 0),
    (58, 53, 1, 0),
];

fn build_paclitaxel_fallback(style: &JournalStyle) -> Result<SceneGraph, String> {
    let scale = style.geometry.fixed_bond_length_pt / 14.4;
    let mut scene = SceneGraph::new(&style.id);

    for (idx, &(el, x, y, imp_h, cip)) in PACLITAXEL_ATOMS_14_4PT.iter().enumerate() {
        let mut atom = SceneAtom::new(AtomId(idx as u64 + 1), el, x * scale, y * scale);
        atom.implicit_h = imp_h;
        atom.cip = cip.map(str::to_owned);
        scene.atoms.push(atom);
    }

    for (idx, &(begin, end, order_code, stereo_code)) in PACLITAXEL_BONDS.iter().enumerate() {
        let order = match order_code {
            2 => BondOrder::Double,
            _ => BondOrder::Single,
        };
        let stereo = match stereo_code {
            1 => BondStereo::SolidWedge,
            2 => BondStereo::HashedWedge,
            _ => BondStereo::None,
        };
        let mut bond = SceneBond::new(
            BondId(idx as u64 + 1),
            AtomId(begin + 1),
            AtomId(end + 1),
            order,
        );
        bond.stereo = stereo;
        scene.bonds.push(bond);
    }

    scene
        .validate()
        .map_err(|e| format!("paclitaxel fallback failed validation: {e}"))?;
    Ok(scene)
}

/// Builds the full Paclitaxel (`C47H51NO14`, 11 stereocenters) ACS 14.4 pt publication plate
/// via RDKit CoordGen when available, falling back to the exact pre-baked 14.4 pt coordinate table.
pub fn build_paclitaxel_plate(style: &JournalStyle) -> Result<SceneGraph, String> {
    if let Some(scene) = try_scene_from_smiles_rdkit(PACLITAXEL_SMILES, style) {
        return Ok(scene);
    }
    build_paclitaxel_fallback(style)
}

// ============================================================================
// 3. Phenylacetaldehyde + Bruker bmse000427 / Synthetic 500 MHz 1H NMR
// ============================================================================

fn build_phenylacetaldehyde_fallback(style: &JournalStyle) -> Result<SceneGraph, String> {
    let mut pen = FallbackPen::new(style);
    let ring = pen.horizontal_benzene(0.0, 0.0);
    // Attach –CH2–CH=O at ring[0] (0°):
    let ch2 = pen.branch(ring[0], 0.0, "C", BondOrder::Single);
    let cho = pen.branch(ch2, 60.0, "C", BondOrder::Single);
    pen.branch(cho, 0.0, "O", BondOrder::Double);
    pen.finish()
}

/// Builds the 2D `SceneGraph` for phenylacetaldehyde (`O=CCc1ccccc1`, `C8H8O`).
pub fn build_phenylacetaldehyde_scene(style: &JournalStyle) -> Result<SceneGraph, String> {
    if let Some(scene) = try_scene_from_smiles_rdkit(PHENYLACETALDEHYDE_SMILES, style) {
        return Ok(scene);
    }
    build_phenylacetaldehyde_fallback(style)
}

/// Discovers the real BMRB `bmse000427_1H` Bruker 1D experiment folder from bundled app resources
/// or the in-repo `tests/oracle/fixtures/bmrb/` directory, if present.
#[must_use]
pub fn discover_bmse000427_1h_dir() -> Option<PathBuf> {
    let candidate = EngineCore::discover_bmrb_samples_dir()?.join("bmse000427_1H");
    if spectra_io::path_is_file(&candidate.join("acqus"))
        && spectra_io::path_is_file(&candidate.join("fid"))
    {
        Some(candidate)
    } else {
        None
    }
}

/// Evaluates a pure Lorentzian line `area_weight * (gamma^2 / ((ppm - center)^2 + gamma^2))`
/// normalized so equal `area_weight` with identical linewidth yields proportional integrals.
#[inline]
fn add_lorentzian(
    ppm_axis: &[f64],
    intensities: &mut [f64],
    center_ppm: f64,
    hwhm_ppm: f64,
    height_scale: f64,
) {
    let g2 = hwhm_ppm * hwhm_ppm;
    for (ppm, y) in ppm_axis.iter().zip(intensities.iter_mut()) {
        let d = *ppm - center_ppm;
        *y += height_scale * g2 / (d * d + g2);
    }
}

/// Generates a chemically faithful, high-resolution synthetic 500.13 MHz ¹H NMR spectrum of
/// phenylacetaldehyde (`O=CCc1ccccc1`) in CDCl₃:
/// - Aldehyde `–CHO` triplet at δ 9.74 ppm (1H, `J = 2.4 Hz`, 1:2:1)
/// - Phenyl aromatic multiplet across δ 7.36–7.21 ppm (5H: meta 2H, para 1H, ortho 2H)
/// - CDCl₃ residual CHCl₃ singlet at δ 7.26 ppm
/// - Benzylic `–CH₂–` doublet at δ 3.68 ppm (2H, `J = 2.4 Hz`, 1:1)
/// - TMS internal standard singlet at δ 0.00 ppm
///
/// Guaranteed monotonically descending ppm axis (`11.0 → -0.5 ppm`, 16,384 points, ~0.35 Hz/pt).
#[must_use]
pub fn build_phenylacetaldehyde_synthetic_1h_nmr() -> ImportedSpectrum1D {
    const N_POINTS: usize = 16_384;
    const SF_MHZ: f64 = 500.13;
    const PPM_LEFT: f64 = 11.0;
    const PPM_RIGHT: f64 = -0.5;

    let step = (PPM_LEFT - PPM_RIGHT) / ((N_POINTS - 1) as f64);
    let mut ppm_axis = Vec::with_capacity(N_POINTS);
    for i in 0..N_POINTS {
        ppm_axis.push(PPM_LEFT - (i as f64) * step);
    }

    let mut intensities = vec![0.0_f64; N_POINTS];
    let hwhm_hz = 0.65_f64; // crisp 500 MHz resolution (~1.3 Hz FWHM)
    let hwhm_ppm = hwhm_hz / SF_MHZ;
    let base_amp = 1000.0_f64;

    // 1. Aldehyde –CHO (1H, t, δ 9.74, J = 2.4 Hz): 1:2:1 intensity ratio summing to 1.0 H.
    let j_cho_ppm = 2.4 / SF_MHZ;
    add_lorentzian(&ppm_axis, &mut intensities, 9.74 + j_cho_ppm, hwhm_ppm, 0.25 * base_amp);
    add_lorentzian(&ppm_axis, &mut intensities, 9.74, hwhm_ppm, 0.50 * base_amp);
    add_lorentzian(&ppm_axis, &mut intensities, 9.74 - j_cho_ppm, hwhm_ppm, 0.25 * base_amp);

    // 2. Aromatic phenyl multiplet (5H, m, δ 7.36–7.21):
    //    - meta-CH (2H, dd/t around δ 7.345, J ≈ 7.6, 7.4 Hz)
    let j_om_ppm = 7.6 / SF_MHZ;
    let j_mp_ppm = 7.4 / SF_MHZ;
    add_lorentzian(
        &ppm_axis,
        &mut intensities,
        7.345 + 0.5 * (j_om_ppm + j_mp_ppm),
        hwhm_ppm,
        0.50 * base_amp,
    );
    add_lorentzian(
        &ppm_axis,
        &mut intensities,
        7.345 + 0.5 * (j_om_ppm - j_mp_ppm),
        hwhm_ppm,
        0.50 * base_amp,
    );
    add_lorentzian(
        &ppm_axis,
        &mut intensities,
        7.345 - 0.5 * (j_om_ppm - j_mp_ppm),
        hwhm_ppm,
        0.50 * base_amp,
    );
    add_lorentzian(
        &ppm_axis,
        &mut intensities,
        7.345 - 0.5 * (j_om_ppm + j_mp_ppm),
        hwhm_ppm,
        0.50 * base_amp,
    );

    //    - para-CH (1H, t around δ 7.285, J ≈ 7.4 Hz)
    add_lorentzian(&ppm_axis, &mut intensities, 7.285 + j_mp_ppm, hwhm_ppm, 0.25 * base_amp);
    add_lorentzian(&ppm_axis, &mut intensities, 7.285, hwhm_ppm, 0.50 * base_amp);
    add_lorentzian(&ppm_axis, &mut intensities, 7.285 - j_mp_ppm, hwhm_ppm, 0.25 * base_amp);

    //    - ortho-CH (2H, d around δ 7.220, J ≈ 7.6 Hz)
    add_lorentzian(
        &ppm_axis,
        &mut intensities,
        7.220 + 0.5 * j_om_ppm,
        hwhm_ppm,
        1.00 * base_amp,
    );
    add_lorentzian(
        &ppm_axis,
        &mut intensities,
        7.220 - 0.5 * j_om_ppm,
        hwhm_ppm,
        1.00 * base_amp,
    );

    // 3. CDCl3 residual CHCl3 singlet at δ 7.260 ppm (sharp solvent peak).
    add_lorentzian(
        &ppm_axis,
        &mut intensities,
        7.260,
        0.45 / SF_MHZ,
        0.35 * base_amp,
    );

    // 4. Benzylic –CH2– (2H, d, δ 3.68, J = 2.4 Hz): 1:1 intensity ratio summing to 2.0 H.
    add_lorentzian(
        &ppm_axis,
        &mut intensities,
        3.68 + 0.5 * j_cho_ppm,
        hwhm_ppm,
        1.00 * base_amp,
    );
    add_lorentzian(
        &ppm_axis,
        &mut intensities,
        3.68 - 0.5 * j_cho_ppm,
        hwhm_ppm,
        1.00 * base_amp,
    );

    // 5. TMS internal standard singlet at δ 0.000 ppm.
    add_lorentzian(&ppm_axis, &mut intensities, 0.000, 0.40 / SF_MHZ, 0.20 * base_amp);

    // Deterministic low-amplitude thermal baseline ripple (~0.15% of doublet height) for realism.
    let mut lcg: u64 = 0x5EED_0427_1337_A55A;
    for y in &mut intensities {
        lcg = lcg
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        let u = ((lcg >> 33) as f64) / (f64::from(u32::MAX) * 0.5) - 1.0;
        *y += u * 1.5;
    }

    ImportedSpectrum1D {
        vendor: DetectedVendorFormat::JcampDx,
        title: "Phenylacetaldehyde (500 MHz ¹H NMR, CDCl₃)".to_owned(),
        nucleus: "1H".to_owned(),
        spectrometer_mhz: SF_MHZ,
        solvent: Some("CDCl3".to_owned()),
        ppm_axis,
        intensities,
        is_frequency_domain: true,
        raw_fid_re: None,
        raw_fid_im: None,
        sweep_width_hz: Some((PPM_LEFT - PPM_RIGHT) * SF_MHZ),
        o1p_ppm: Some(0.5 * (PPM_LEFT + PPM_RIGHT)),
        pulprog: None,
        te_kelvin: None,
        source_label: "Synthetic 500 MHz ¹H NMR (CDCl₃, Offline Reference)".to_owned(),
    }
}

// ============================================================================
// 4. (S)-Ibuprofen Stereocenter & Live Structure Check
// ============================================================================

fn build_ibuprofen_fallback(style: &JournalStyle) -> Result<SceneGraph, String> {
    let mut pen = FallbackPen::new(style);
    // Para-phenylene ring centered at origin (vertex 3 = left 180°, vertex 0 = right 0°).
    let ring = pen.horizontal_benzene(0.0, 0.0);

    // Left para substituent: isobutyl –CH2–CH(CH3)2
    let ch2 = pen.branch(ring[3], 180.0, "C", BondOrder::Single);
    let ch = pen.branch(ch2, 120.0, "C", BondOrder::Single);
    pen.branch(ch, 180.0, "C", BondOrder::Single);
    pen.branch(ch, 60.0, "C", BondOrder::Single);

    // Right para substituent: (S)-2-propanoic acid –CH(CH3)–C(=O)OH
    // At chiral α-carbon (H implicit, pointing away -z):
    //   priority 1 (–COOH) at +60°, priority 2 (aryl) at 180°, priority 3 (–CH3, SolidWedge) at -60°.
    //   1 -> 2 -> 3 is strictly counter-clockwise => (S) configuration.
    let chiral_c = pen.branch(ring[0], 0.0, "C", BondOrder::Single);
    if let Some(a) = pen.g.atoms.iter_mut().find(|a| a.id == chiral_c) {
        a.cip = Some("S".to_owned());
    }
    pen.branch_stereo(chiral_c, -60.0, "C", BondOrder::Single, BondStereo::SolidWedge);
    let cooh_c = pen.branch(chiral_c, 60.0, "C", BondOrder::Single);
    pen.branch(cooh_c, 120.0, "O", BondOrder::Double);
    pen.branch(cooh_c, 0.0, "O", BondOrder::Single);

    pen.finish()
}

/// Builds `(S)`-Ibuprofen (`C13H18O2`) with an explicit wedged `(S)` stereocenter.
pub fn build_ibuprofen_stereo(style: &JournalStyle) -> Result<SceneGraph, String> {
    if let Some(scene) = try_scene_from_smiles_rdkit(S_IBUPROFEN_SMILES, style) {
        return Ok(scene);
    }
    build_ibuprofen_fallback(style)
}

// ============================================================================
// Public Dispatcher
// ============================================================================

/// Loads one of the four curated BondSmith lab examples by exact `LabExampleId`:
/// - `"suzuki_scheme"`
/// - `"paclitaxel_plate"`
/// - `"phenylacetaldehyde_nmr"`
/// - `"ibuprofen_stereo"`
pub fn load_lab_example(id: &str) -> Result<LoadedLabExample, String> {
    let style = acs_14_4pt_style();
    debug_assert_eq!(style.id, DEFAULT_STYLE_ID);

    match id.trim() {
        "suzuki_scheme" => {
            let scene = build_suzuki_scheme(&style)?;
            Ok(LoadedLabExample {
                id: "suzuki_scheme".to_owned(),
                title: "Suzuki–Miyaura Reaction + Stoichiometry".to_owned(),
                mode: "draw".to_owned(),
                scene,
                spectrum: None,
                bruker_path: None,
                toast_message: "Loaded Suzuki–Miyaura scheme (4-bromoanisole + phenylboronic acid → 4-methoxybiphenyl).".to_owned(),
            })
        }
        "paclitaxel_plate" => {
            let scene = build_paclitaxel_plate(&style)?;
            Ok(LoadedLabExample {
                id: "paclitaxel_plate".to_owned(),
                title: "Paclitaxel ACS 14.4 pt Publication Plate".to_owned(),
                mode: "draw".to_owned(),
                scene,
                spectrum: None,
                bruker_path: None,
                toast_message: "Loaded Paclitaxel (C₄₇H₅₁NO₁₄ · 11 stereocenters) in ACS 14.4 pt publication geometry.".to_owned(),
            })
        }
        "phenylacetaldehyde_nmr" => {
            let scene = build_phenylacetaldehyde_scene(&style)?;
            let discovered_dir = discover_bmse000427_1h_dir();
            let (spectrum, bruker_path, toast_message) = match discovered_dir {
                Some(bdir) => match load_multi_vendor_1d(&bdir) {
                    Ok(loaded_spec) => (
                        Some(loaded_spec),
                        Some(bdir),
                        "Loaded Phenylacetaldehyde with authentic BMRB bmse000427 ¹H Bruker NMR dataset.".to_owned(),
                    ),
                    Err(_) => (
                        Some(build_phenylacetaldehyde_synthetic_1h_nmr()),
                        None,
                        "Loaded Phenylacetaldehyde with high-resolution 500 MHz ¹H NMR reference spectrum (CDCl₃) (BMRB Bruker dataset unavailable).".to_owned(),
                    ),
                },
                None => (
                    Some(build_phenylacetaldehyde_synthetic_1h_nmr()),
                    None,
                    "Loaded Phenylacetaldehyde with high-resolution 500 MHz ¹H NMR reference spectrum (CDCl₃).".to_owned(),
                ),
            };
            Ok(LoadedLabExample {
                id: "phenylacetaldehyde_nmr".to_owned(),
                title: "Phenylacetaldehyde ¹H + DEPT-135 Bruker NMR".to_owned(),
                mode: "assign".to_owned(),
                scene,
                spectrum,
                bruker_path,
                toast_message,
            })
        }
        "ibuprofen_stereo" => {
            let scene = build_ibuprofen_stereo(&style)?;
            Ok(LoadedLabExample {
                id: "ibuprofen_stereo".to_owned(),
                title: "(S)-Ibuprofen Stereocenter & Live Structure Check".to_owned(),
                mode: "draw".to_owned(),
                scene,
                spectrum: None,
                bruker_path: None,
                toast_message: "Loaded (S)-Ibuprofen (C₁₃H₁₈O₂) with explicit wedged (S) stereocenter.".to_owned(),
            })
        }
        other => Err(format!(
            "unknown lab example `{other}` (expected one of: {})",
            LAB_EXAMPLE_IDS.join(", ")
        )),
    }
}

#[cfg(test)]
mod tests {
    use chem_layout::{FontRegistry, LayoutOptions, compile_scene, median_bond_length_pt};

    use super::*;

    #[test]
    fn all_four_lab_examples_load_and_validate() {
        for &id in list_lab_example_ids() {
            let ex = load_lab_example(id).unwrap_or_else(|e| panic!("failed to load {id}: {e}"));
            assert_eq!(ex.id, id);
            assert!(!ex.title.is_empty());
            assert!(!ex.toast_message.is_empty());
            ex.scene
                .validate()
                .unwrap_or_else(|e| panic!("{id} scene failed validation: {e}"));
            assert!(!ex.scene.atoms.is_empty(), "{id} should have atoms");
            assert!(!ex.scene.bonds.is_empty(), "{id} should have bonds");
        }
        assert!(load_lab_example("nonexistent_example").is_err());
    }

    #[test]
    fn suzuki_scheme_has_three_fragments_plus_stamp_and_conditions_arrow() {
        let style = acs_14_4pt_style();
        for scene in [
            build_suzuki_scheme(&style).expect("suzuki primary"),
            build_suzuki_scheme_fallback(&style).expect("suzuki fallback"),
        ] {
            scene.validate().expect("suzuki validates");
            assert_eq!(scene.arrows.len(), 1);
            assert_eq!(scene.stamps.len(), 1);
            assert_eq!(scene.stamps[0].kind, ChemStampKind::PlusSign);

            let arrow = &scene.arrows[0];
            let above = arrow
                .above_label
                .as_ref()
                .map(RichText::plain_text)
                .unwrap_or_default();
            let below = arrow
                .below_label
                .as_ref()
                .map(RichText::plain_text)
                .unwrap_or_default();
            assert_eq!(above, "Pd(PPh3)4 (5 mol%), K2CO3");
            assert_eq!(below, "THF/H2O (4:1), 80 °C, 12 h");

            // 4-bromoanisole (9) + phenylboronic acid (9) + 4-methoxybiphenyl (14) = 32 heavy atoms.
            assert_eq!(scene.atoms.len(), 32);
            let all_ids = scene.atoms.iter().map(|a| a.id).collect();
            let comps = scheme_ops::atom_components(&scene, &all_ids);
            assert_eq!(comps.len(), 3, "expected 2 reactants + 1 product");
        }
    }

    #[test]
    fn paclitaxel_plate_has_full_c47h51no14_11_stereocenters_and_zero_overlaps() {
        let style = acs_14_4pt_style();
        let mut fonts = FontRegistry::new();

        for scene in [
            build_paclitaxel_plate(&style).expect("paclitaxel primary"),
            build_paclitaxel_fallback(&style).expect("paclitaxel fallback"),
        ] {
            scene.validate().expect("paclitaxel validates");
            assert_eq!(scene.atoms.len(), 62);
            assert_eq!(scene.bonds.len(), 68);

            let (comp, _) = draw_ops::composition_of(&scene);
            assert_eq!(comp.hill_formula(), "C47H51NO14");

            let stereo_count = scene.atoms.iter().filter(|a| a.cip.is_some()).count();
            assert_eq!(stereo_count, 11, "Paclitaxel must carry all 11 stereocenters");

            let median_len = median_bond_length_pt(&scene).expect("median bond length");
            assert!(
                (median_len - 14.4).abs() < 0.05,
                "median bond length {median_len:.4} pt deviates from ACS 14.4 pt"
            );

            let display = compile_scene(&scene, &style, &mut fonts, LayoutOptions::default())
                .expect("compile paclitaxel");
            assert_eq!(
                display.count_bond_label_overlaps(),
                0,
                "Paclitaxel ACS plate must have 0 ink overlaps"
            );
        }
    }

    #[test]
    fn phenylacetaldehyde_nmr_scene_and_synthetic_500mhz_spectrum_are_faithful() {
        let style = acs_14_4pt_style();
        for scene in [
            build_phenylacetaldehyde_scene(&style).expect("primary"),
            build_phenylacetaldehyde_fallback(&style).expect("fallback"),
        ] {
            scene.validate().expect("phenylacetaldehyde validates");
            let (comp, _) = draw_ops::composition_of(&scene);
            assert_eq!(comp.hill_formula(), "C8H8O");
        }

        let spec = build_phenylacetaldehyde_synthetic_1h_nmr();
        assert!(spec.is_frequency_domain);
        assert_eq!(spec.nucleus, "1H");
        assert!((spec.spectrometer_mhz - 500.13).abs() < 1e-6);
        assert_eq!(spec.solvent.as_deref(), Some("CDCl3"));
        assert_eq!(spec.ppm_axis.len(), spec.intensities.len());
        assert!(spec.ppm_axis.windows(2).all(|w| w[0] > w[1]));

        // Verify local maxima in the aldehyde (9.74), aromatic/CDCl3 (7.38..7.20), and benzylic (3.68) regions.
        let max_in = |hi: f64, lo: f64| -> (f64, f64) {
            spec.ppm_axis
                .iter()
                .zip(spec.intensities.iter())
                .filter(|&(&p, _)| p <= hi && p >= lo)
                .max_by(|a, b| a.1.total_cmp(b.1))
                .map(|(&p, &y)| (p, y))
                .expect("region non-empty")
        };

        let (cho_ppm, cho_y) = max_in(9.80, 9.68);
        assert!((cho_ppm - 9.74).abs() < 0.005, "aldehyde peak at {cho_ppm}");
        assert!(cho_y > 400.0, "aldehyde signal too weak: {cho_y}");

        let (arom_ppm, arom_y) = max_in(7.40, 7.18);
        assert!((7.20..=7.38).contains(&arom_ppm));
        assert!(arom_y > 800.0, "aromatic multiplet too weak: {arom_y}");

        let (ch2_ppm, ch2_y) = max_in(3.72, 3.64);
        assert!((ch2_ppm - 3.68).abs() < 0.01, "benzylic doublet at {ch2_ppm}");
        assert!(ch2_y > 800.0, "benzylic doublet too weak: {ch2_y}");
    }

    #[test]
    fn ibuprofen_stereo_has_c13h18o2_and_explicit_s_solid_wedge() {
        let style = acs_14_4pt_style();
        for scene in [
            build_ibuprofen_stereo(&style).expect("ibuprofen primary"),
            build_ibuprofen_fallback(&style).expect("ibuprofen fallback"),
        ] {
            scene.validate().expect("ibuprofen validates");
            assert_eq!(scene.atoms.len(), 15);
            assert_eq!(scene.bonds.len(), 15);
            let (comp, _) = draw_ops::composition_of(&scene);
            assert_eq!(comp.hill_formula(), "C13H18O2");

            assert!(
                scene.atoms.iter().any(|a| a.cip.as_deref() == Some("S")),
                "(S)-Ibuprofen must carry CIP (S) stereocenter"
            );
            assert!(
                scene.bonds.iter().any(|b| b.stereo == BondStereo::SolidWedge),
                "(S)-Ibuprofen must carry an explicit SolidWedge bond"
            );
        }
    }
}

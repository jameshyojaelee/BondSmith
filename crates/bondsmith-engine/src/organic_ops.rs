//! Advanced organic-chemistry 2D drawing operations:
//! - Cyclohexane chair sprouting (`atom.sprout_chair`) and bridged-cage templates
//!   (`norbornane`, `bicyclo_222`, `bicyclo_321`, `cis_decalin`)
//! - `Shift+F` CIP-verified 2D Chair Ring-Flip (`flip_chair_conformation`): swaps axial <->
//!   equatorial while strictly preserving UP/DOWN substituent stereochemistry (never mirrors)
//! - MCS Reaction-Diff & Fragment-Lineage Color Painting (`diff_reaction_step`)

use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::f64::consts::PI;

use chem_model::{AtomId, BondId, BondOrder, BondStereo, Point2D, SceneGraph};
use serde::{Deserialize, Serialize};

use crate::draw_ops::{self, recompute_implicit_h};
use crate::scheme_ops;

/// Standard ACS bond length used by `chem_model::templates` prebuilt 2D perspective scenes.
const TEMPLATE_BASE_BOND_LEN: f64 = 14.4;

/// Supported conformational and 3D bridged-cage template IDs.
pub const BRIDGED_CAGE_TEMPLATE_IDS: &[&str] = &[
    "chair",
    "chair_flipped",
    "boat",
    "norbornane",
    "bicyclo_222",
    "bicyclo_321",
    "cis_decalin",
];

/// Inserts a prebuilt conformational or bridged-cage template (`chair`, `chair_flipped`,
/// `norbornane`, `bicyclo_222`, `bicyclo_321`, `cis_decalin`) scaled to `bond_len` into `g`.
pub fn insert_bridged_template(
    g: &mut SceneGraph,
    template_id: &str,
    center_scene: Option<Point2D>,
    bond_len: f64,
) -> Result<(scheme_ops::SchemeSelection, String), String> {
    let mut tpl = chem_model::templates::build_template_scene(template_id)
        .ok_or_else(|| format!("unknown bridged/conformational template `{template_id}`"))?;
    let scale = if bond_len.is_finite() && bond_len > 1.0 {
        bond_len / TEMPLATE_BASE_BOND_LEN
    } else {
        1.0
    };
    if (scale - 1.0).abs() > 1e-4 {
        scheme_ops::scale_scene(&mut tpl, scale);
    }

    let (dx, dy) = if let Some(c) = center_scene {
        let (cx, cy) = scene_centroid(&tpl);
        (c.x - cx, c.y - cy)
    } else if g.atoms.is_empty() {
        (0.0, 0.0)
    } else {
        let max_x = g
            .atoms
            .iter()
            .map(|a| a.position.x)
            .fold(f64::NEG_INFINITY, f64::max);
        let avg_y = g.atoms.iter().map(|a| a.position.y).sum::<f64>() / g.atoms.len() as f64;
        let min_tx = tpl
            .atoms
            .iter()
            .map(|a| a.position.x)
            .fold(f64::INFINITY, f64::min);
        let (_, tcy) = scene_centroid(&tpl);
        (max_x + bond_len * 2.2 - min_tx, avg_y - tcy)
    };

    let created = scheme_ops::merge_fragment(g, &tpl, dx, dy);
    recompute_implicit_h(g);
    Ok((
        created,
        format!("Inserted {template_id} template ({} atoms)", tpl.atoms.len()),
    ))
}

/// Sprouts a cyclohexane chair conformation (`atom.sprout_chair`) directly from an existing atom
/// `anchor` by sharing the left-most apex (`C1`) and projecting the chair outward away from
/// existing bonds on `anchor`.
pub fn sprout_chair_on_atom(
    g: &mut SceneGraph,
    anchor: AtomId,
    bond_len: f64,
) -> Result<String, String> {
    let anchor_pt = g
        .atom(anchor)
        .map(|a| a.position)
        .ok_or_else(|| format!("atom {anchor} not found"))?;

    // Compute outward direction away from anchor's existing neighbors.
    let mut sx = 0.0;
    for b in &g.bonds {
        let nb = if b.begin == anchor {
            Some(b.end)
        } else if b.end == anchor {
            Some(b.begin)
        } else {
            None
        };
        if let Some(nid) = nb
            && let Some(np) = g.atom(nid).map(|a| a.position)
        {
            let dx = anchor_pt.x - np.x;
            let dy = anchor_pt.y - np.y;
            let d = dx.hypot(dy);
            if d > 1e-6 {
                sx += dx / d;
            }
        }
    }
    let outward_right = sx >= -1e-6;

    let mut chair = chem_model::templates::chair_scene();
    let scale = if bond_len.is_finite() && bond_len > 1.0 {
        bond_len / TEMPLATE_BASE_BOND_LEN
    } else {
        1.0
    };
    if (scale - 1.0).abs() > 1e-4 {
        scheme_ops::scale_scene(&mut chair, scale);
    }

    // Choose C1 (leftmost tip) when growing right, or C4 (rightmost tip) when growing left, so the
    // chair stays cleanly upright without distorting perspective wedges.
    let shared_tpl_id = if outward_right { AtomId(1) } else { AtomId(4) };
    let shared_pt = chair
        .atom(shared_tpl_id)
        .map(|a| a.position)
        .ok_or("chair template missing anchor")?;

    let dx = anchor_pt.x - shared_pt.x;
    let dy = anchor_pt.y - shared_pt.y;

    let mut id_map: BTreeMap<AtomId, AtomId> = BTreeMap::new();
    id_map.insert(shared_tpl_id, anchor);
    for a in &chair.atoms {
        if a.id == shared_tpl_id {
            continue;
        }
        let fresh = scheme_ops::next_atom_id(g);
        let mut na = a.clone();
        na.id = fresh;
        na.position = Point2D::new(a.position.x + dx, a.position.y + dy);
        g.atoms.push(na);
        id_map.insert(a.id, fresh);
    }
    for b in &chair.bonds {
        if let (Some(&u), Some(&v)) = (id_map.get(&b.begin), id_map.get(&b.end)) {
            let mut nb = b.clone();
            nb.id = scheme_ops::next_bond_id(g);
            nb.begin = u;
            nb.end = v;
            g.bonds.push(nb);
        }
    }
    // Ensure anchor atom is Carbon if it was a blank dummy.
    if let Some(a) = g.atoms.iter_mut().find(|a| a.id == anchor)
        && a.element == "*"
    {
        a.element = "C".to_owned();
        a.label_override = None;
    }
    recompute_implicit_h(g);
    Ok(format!("Sprouted cyclohexane chair from {anchor}"))
}

// =============================================================================
// Shift+F CIP-Verified 2D Chair Ring-Flip (`flip_chair_conformation`)
// =============================================================================

/// Result of a 2D cyclohexane chair ring-flip (`Shift+F`).
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ChairFlipReport {
    /// The 6 ring atom IDs that were ring-flipped.
    pub ring_atom_ids: Vec<String>,
    /// Number of exocyclic substituent subtrees swapped between axial and equatorial.
    pub swapped_substituents: usize,
    /// `true` when RDKit verified identical CIP `(R/S)` stereocenters before and after the flip,
    /// or `false` when running pure-Rust without RDKit (where UP/DOWN wedge parity is preserved).
    pub cip_verified: bool,
    /// CIP `(R/S)` assignments observed before the ring-flip (empty when RDKit unavailable).
    pub cip_before: Vec<(usize, String)>,
    /// CIP `(R/S)` assignments observed after the ring-flip (empty when RDKit unavailable).
    pub cip_after: Vec<(usize, String)>,
    pub summary: String,
}

/// Canonical Chair A vertex positions at 14.4 pt bond length (matches `chem_model::templates::chair_scene`).
const CHAIR_A: [(f64, f64); 6] = [
    (-17.661_323_5, 5.897_896_5),  // C1: left tip UP
    (-9.401_820_5, -5.897_896_5),  // C2: front-left DOWN
    (4.129_751_5, -0.972_806_5),   // C3: front-right UP-apex
    (17.661_323_5, -5.897_896_5),  // C4: right tip DOWN
    (9.401_820_5, 5.897_896_5),    // C5: back-right UP
    (-4.129_751_5, 0.972_806_5),   // C6: back-left DOWN-apex
];

/// Canonical Chair B vertex positions at 14.4 pt bond length (matches `chem_model::templates::chair_flipped_scene`).
const CHAIR_B: [(f64, f64); 6] = [
    (-17.661_323_5, -5.897_896_5), // C1: left tip DOWN
    (-4.129_751_5, -0.972_806_5),  // C2: front-left UP-apex
    (9.401_820_5, -5.897_896_5),   // C3: front-right DOWN
    (17.661_323_5, 5.897_896_5),   // C4: right tip UP
    (4.129_751_5, 0.972_806_5),    // C5: back-right DOWN-apex
    (-9.401_820_5, 5.897_896_5),   // C6: back-left UP
];

/// Whether vertex `k` (0..6) has an UP-pointing axial bond in Chair A (`true` = UP, `false` = DOWN).
/// In Chair B, every vertex's axial direction is strictly inverted (`!CHAIR_A_AXIAL_UP[k]`).
const CHAIR_A_AXIAL_UP: [bool; 6] = [true, false, true, false, true, false];

/// Performs a conformational 2D cyclohexane chair ring-flip (`Shift+F`) on the 6-membered
/// saturated ring containing `target_atom` (or the first 6-membered saturated ring in `g`).
///
/// Physics & stereochemistry contract:
/// - **NEVER mirrors the molecule** (mirroring inverts R <-> S into the enantiomer).
/// - Maps ring vertices between Chair A (`C1` UP / `C4` DOWN) and Chair B (`C1` DOWN / `C4` UP)
///   preserving cyclic atom ordering `C1 -> C2 -> C3 -> C4 -> C5 -> C6`.
/// - Every exocyclic substituent strictly preserves its **UP / DOWN** face while swapping
///   **axial <-> equatorial** (axial-UP <-> equatorial-UP, axial-DOWN <-> equatorial-DOWN).
/// - When RDKit is available, verifies that every stereocenter's CIP `(R/S)` descriptor is
///   identical before and after the flip.
pub fn flip_chair_conformation(
    g: &mut SceneGraph,
    target_atom: Option<AtomId>,
    bond_len: f64,
) -> Result<ChairFlipReport, String> {
    let ring = find_saturated_6_ring(g, target_atom)
        .ok_or_else(|| "no 6-membered saturated ring found to chair-flip".to_owned())?;

    let cip_before = snapshot_cip_labels(g);

    let ring_set: BTreeSet<AtomId> = ring.iter().copied().collect();
    let ring_pts: Vec<Point2D> = ring
        .iter()
        .map(|&id| g.atom(id).map_or(Point2D::new(0.0, 0.0), |a| a.position))
        .collect();

    // Centroid and median ring bond length.
    let cx = ring_pts.iter().map(|p| p.x).sum::<f64>() / 6.0;
    let cy = ring_pts.iter().map(|p| p.y).sum::<f64>() / 6.0;
    let mut edge_lens: Vec<f64> = (0..6)
        .map(|k| {
            let p1 = ring_pts[k];
            let p2 = ring_pts[(k + 1) % 6];
            (p2.x - p1.x).hypot(p2.y - p1.y)
        })
        .collect();
    edge_lens.sort_by(f64::total_cmp);
    let ring_bond_len = if edge_lens[3].is_finite() && edge_lens[3] > 2.0 {
        edge_lens[3]
    } else if bond_len.is_finite() && bond_len > 1.0 {
        bond_len
    } else {
        TEMPLATE_BASE_BOND_LEN
    };
    let scale = ring_bond_len / TEMPLATE_BASE_BOND_LEN;

    // Best cyclic alignment of `ring` against CHAIR_A vs CHAIR_B (testing all 6 rotations x 2
    // directions, picking minimum RMSD). Notice we keep the atom order mapped to canonical indices
    // 0..6 so vertex 0 is always left-tip C1 and vertex 3 is right-tip C4.
    let (best_is_chair_a, ordered_ring) = match_best_chair_orientation(&ring, &ring_pts, cx, cy, scale);
    let target_coords = if best_is_chair_a { &CHAIR_B } else { &CHAIR_A };
    let target_axial_up: [bool; 6] = if best_is_chair_a {
        CHAIR_A_AXIAL_UP.map(|u| !u)
    } else {
        CHAIR_A_AXIAL_UP
    };

    // Snapshot pre-flip substituent info BEFORE moving ring atoms!
    // Each exocyclic bond (ring_atom -> ext_atom) collects the entire exocyclic subtree reachable
    // without re-entering `ring_set` (skipping bridged bonds that loop back into the ring).
    struct SubtreeInfo {
        ring_idx: usize,
        ext_root: AtomId,
        is_up: bool,
        subtree_atoms: BTreeSet<AtomId>,
        old_ring_pos: Point2D,
        old_ext_pos: Point2D,
    }

    let mut subtrees: Vec<SubtreeInfo> = Vec::new();
    let mut adj: BTreeMap<AtomId, Vec<(AtomId, BondId)>> = BTreeMap::new();
    for b in &g.bonds {
        adj.entry(b.begin).or_default().push((b.end, b.id));
        adj.entry(b.end).or_default().push((b.begin, b.id));
    }

    for (k, &ra) in ordered_ring.iter().enumerate() {
        let ra_pos = g.atom(ra).map_or(Point2D::new(0.0, 0.0), |a| a.position);
        let neighbors = adj.get(&ra).cloned().unwrap_or_default();
        for (nb, bid) in neighbors {
            if ring_set.contains(&nb) {
                continue;
            }
            // BFS to collect exocyclic component; abort if it loops back to another ring atom
            // (fused/bridged ring: keep rigid via centroid offset instead of flipping independently).
            let mut visited = BTreeSet::new();
            let mut q = VecDeque::new();
            visited.insert(nb);
            q.push_back(nb);
            let mut loops_to_ring = false;
            while let Some(u) = q.pop_front() {
                if let Some(nbs) = adj.get(&u) {
                    for &(v, _) in nbs {
                        if v == ra {
                            continue;
                        }
                        if ring_set.contains(&v) {
                            loops_to_ring = true;
                            break;
                        }
                        if visited.insert(v) {
                            q.push_back(v);
                        }
                    }
                }
                if loops_to_ring {
                    break;
                }
            }
            if loops_to_ring {
                continue;
            }

            let ext_pos = g.atom(nb).map_or(ra_pos, |a| a.position);
            let bond_stereo = g
                .bonds
                .iter()
                .find(|b| b.id == bid)
                .map_or(BondStereo::None, |b| b.stereo);

            // Classify UP vs DOWN stereochemical face in scene space (Y-up):
            // 1. Explicit wedge/hash stereo wins (`SolidWedge` = UP, `HashedWedge` = DOWN).
            // 2. Otherwise compare exocyclic vector `dy` against the ring vertex's axial/equatorial
            //    half-plane (positive `dy` = UP, negative `dy` = DOWN).
            let is_up = match bond_stereo {
                BondStereo::SolidWedge | BondStereo::Bold => true,
                BondStereo::HashedWedge | BondStereo::Dashed => false,
                _ => {
                    let dy = ext_pos.y - ra_pos.y;
                    if dy.abs() > 1e-3 {
                        dy > 0.0
                    } else {
                        // Perfectly horizontal fallback: infer from chair vertex parity.
                        let cur_axial_up = if best_is_chair_a {
                            CHAIR_A_AXIAL_UP[k]
                        } else {
                            !CHAIR_A_AXIAL_UP[k]
                        };
                        !cur_axial_up
                    }
                }
            };

            subtrees.push(SubtreeInfo {
                ring_idx: k,
                ext_root: nb,
                is_up,
                subtree_atoms: visited,
                old_ring_pos: ra_pos,
                old_ext_pos: ext_pos,
            });
        }
    }

    // Move all 6 ring atoms to the flipped chair coordinates, preserving exact ring centroid.
    let mut new_ring_pos: [Point2D; 6] = [Point2D::new(0.0, 0.0); 6];
    for (k, &ra) in ordered_ring.iter().enumerate() {
        let pt = Point2D::new(cx + target_coords[k].0 * scale, cy + target_coords[k].1 * scale);
        new_ring_pos[k] = pt;
        if let Some(atom) = g.atoms.iter_mut().find(|a| a.id == ra) {
            atom.position = pt;
        }
    }

    // Update front perspective wedge/bold styling on the ring bonds cleanly (C1-C2, C2-C3, C4-C3).
    for b in &mut g.bonds {
        if !(ring_set.contains(&b.begin) && ring_set.contains(&b.end)) {
            continue;
        }
        let i_b = ordered_ring.iter().position(|&id| id == b.begin);
        let i_e = ordered_ring.iter().position(|&id| id == b.end);
        if let (Some(u), Some(v)) = (i_b, i_e) {
            let pair = (u.min(v), u.max(v));
            match pair {
                (0, 1) => {
                    b.begin = ordered_ring[0];
                    b.end = ordered_ring[1];
                    b.stereo = BondStereo::SolidWedge;
                    b.bold = false;
                }
                (1, 2) => {
                    b.begin = ordered_ring[1];
                    b.end = ordered_ring[2];
                    b.stereo = BondStereo::Bold;
                    b.bold = true;
                }
                (2, 3) => {
                    b.begin = ordered_ring[3];
                    b.end = ordered_ring[2];
                    b.stereo = BondStereo::SolidWedge;
                    b.bold = false;
                }
                _ => {
                    b.stereo = BondStereo::None;
                    b.bold = false;
                }
            }
        }
    }

    // Reposition every exocyclic substituent subtree: UP stays UP, DOWN stays DOWN,
    // axial <-> equatorial swaps cleanly without ever mirroring the substituent!
    for sub in &subtrees {
        let k = sub.ring_idx;
        let new_ra = new_ring_pos[k];
        let old_len = (sub.old_ext_pos.x - sub.old_ring_pos.x)
            .hypot(sub.old_ext_pos.y - sub.old_ring_pos.y)
            .max(ring_bond_len * 0.5);

        let target_dir = if sub.is_up == target_axial_up[k] {
            // New position is AXIAL (vertical straight up or straight down).
            if sub.is_up {
                Point2D::new(0.0, 1.0)
            } else {
                Point2D::new(0.0, -1.0)
            }
        } else {
            // New position is EQUATORIAL: point outward from ring centroid with slight UP/DOWN tilt
            // matching the substituent's preserved UP/DOWN stereochemical face.
            let prev_pt = new_ring_pos[(k + 5) % 6];
            let next_pt = new_ring_pos[(k + 1) % 6];
            let v1x = prev_pt.x - new_ra.x;
            let v1y = prev_pt.y - new_ra.y;
            let v2x = next_pt.x - new_ra.x;
            let v2y = next_pt.y - new_ra.y;
            let l1 = v1x.hypot(v1y).max(1e-6);
            let l2 = v2x.hypot(v2y).max(1e-6);
            // Outward bisector of the two ring bonds at vertex k.
            let mut bx = -(v1x / l1 + v2x / l2);
            let by = -(v1y / l1 + v2y / l2);
            if bx.hypot(by) < 1e-3 {
                bx = new_ra.x - cx;
            }
            let horiz_sign: f64 = if bx >= 0.0 { 1.0 } else { -1.0 };
            let eq_y: f64 = if sub.is_up { 0.34 } else { -0.34 };
            let eq_x: f64 = horiz_sign * (1.0_f64 - eq_y * eq_y).sqrt();
            Point2D::new(eq_x, eq_y)
        };

        let target_ext = Point2D::new(
            new_ra.x + target_dir.x * old_len,
            new_ra.y + target_dir.y * old_len,
        );

        // Compute rigid rotation angle (NO reflection!) around `ext_root` so multi-atom substituents
        // rotate cleanly into the new axial/equatorial vector without inverting chiral centers!
        let old_ang =
            (sub.old_ext_pos.y - sub.old_ring_pos.y).atan2(sub.old_ext_pos.x - sub.old_ring_pos.x);
        let new_ang = target_dir.y.atan2(target_dir.x);
        let delta_ang = new_ang - old_ang;
        let (cos_a, sin_a) = (delta_ang.cos(), delta_ang.sin());

        for atom in &mut g.atoms {
            if !sub.subtree_atoms.contains(&atom.id) {
                continue;
            }
            if atom.id == sub.ext_root {
                atom.position = target_ext;
            } else {
                let rx = atom.position.x - sub.old_ext_pos.x;
                let ry = atom.position.y - sub.old_ext_pos.y;
                atom.position = Point2D::new(
                    target_ext.x + rx * cos_a - ry * sin_a,
                    target_ext.y + rx * sin_a + ry * cos_a,
                );
            }
        }
    }

    recompute_implicit_h(g);

    let cip_after = snapshot_cip_labels(g);
    let cip_verified = if !cip_before.is_empty() || !cip_after.is_empty() {
        if cip_before != cip_after {
            return Err(format!(
                "chair ring-flip aborted: CIP stereochemistry changed ({cip_before:?} -> {cip_after:?})"
            ));
        }
        true
    } else {
        false
    };

    let ring_atom_ids: Vec<String> = ordered_ring.iter().map(ToString::to_string).collect();
    let swapped_substituents = subtrees.len();
    let summary = format!(
        "Ring-flipped cyclohexane chair ({} -> {}; {swapped_substituents} substituent{} axial<->equatorial{})",
        if best_is_chair_a { "Chair A" } else { "Chair B" },
        if best_is_chair_a { "Chair B" } else { "Chair A" },
        if swapped_substituents == 1 { "" } else { "s" },
        if cip_verified { ", CIP verified" } else { "" }
    );

    Ok(ChairFlipReport {
        ring_atom_ids,
        swapped_substituents,
        cip_verified,
        cip_before,
        cip_after,
        summary,
    })
}

fn find_saturated_6_ring(g: &SceneGraph, target_atom: Option<AtomId>) -> Option<Vec<AtomId>> {
    let mut single_adj: BTreeMap<AtomId, Vec<AtomId>> = BTreeMap::new();
    for b in &g.bonds {
        if b.order == BondOrder::Single {
            single_adj.entry(b.begin).or_default().push(b.end);
            single_adj.entry(b.end).or_default().push(b.begin);
        }
    }

    let candidates: Vec<AtomId> = match target_atom {
        Some(t) => vec![t],
        None => g.atoms.iter().map(|a| a.id).collect(),
    };

    for start in candidates {
        let mut path = vec![start];
        if dfs_6_cycle(start, start, &single_adj, &mut path) {
            return Some(path);
        }
    }
    None
}

fn dfs_6_cycle(
    start: AtomId,
    cur: AtomId,
    adj: &BTreeMap<AtomId, Vec<AtomId>>,
    path: &mut Vec<AtomId>,
) -> bool {
    let Some(nbs) = adj.get(&cur) else {
        return false;
    };
    if path.len() == 6 {
        return nbs.contains(&start);
    }
    for &nb in nbs {
        if path.contains(&nb) {
            continue;
        }
        path.push(nb);
        if dfs_6_cycle(start, nb, adj, path) {
            return true;
        }
        path.pop();
    }
    false
}

fn match_best_chair_orientation(
    ring: &[AtomId],
    ring_pts: &[Point2D],
    cx: f64,
    cy: f64,
    scale: f64,
) -> (bool, [AtomId; 6]) {
    let mut best_err = f64::INFINITY;
    let mut best_is_a = true;
    let mut best_order = [ring[0], ring[1], ring[2], ring[3], ring[4], ring[5]];

    for &(is_a, tpl) in &[(true, &CHAIR_A), (false, &CHAIR_B)] {
        for rev in [false, true] {
            for shift in 0..6 {
                let mut err = 0.0;
                let mut order = [AtomId(0); 6];
                for k in 0..6 {
                    let src_idx = if rev {
                        (shift + 6 - k) % 6
                    } else {
                        (shift + k) % 6
                    };
                    order[k] = ring[src_idx];
                    let p = ring_pts[src_idx];
                    let tx = cx + tpl[k].0 * scale;
                    let ty = cy + tpl[k].1 * scale;
                    let dx = p.x - tx;
                    let dy = p.y - ty;
                    err += dx * dx + dy * dy;
                }
                if err < best_err {
                    best_err = err;
                    best_is_a = is_a;
                    best_order = order;
                }
            }
        }
    }
    (best_is_a, best_order)
}

fn snapshot_cip_labels(g: &SceneGraph) -> Vec<(usize, String)> {
    #[cfg(all(feature = "rdkit", not(target_arch = "wasm32")))]
    {
        if let Ok(bridge) = chem_rdkit_bridge::bridge() {
            let flat = draw_ops::flatten_superatoms(g);
            let molblock = draw_ops::write_molblock_v3000(&flat);
            if let Ok(mol) = bridge.properties_from_molblock(&molblock) {
                let mut out: Vec<(usize, String)> = mol
                    .cip_assignments()
                    .into_iter()
                    .map(|c| (c.index as usize, format!("{:?}", c.label)))
                    .collect();
                out.sort();
                return out;
            }
        }
    }
    #[cfg(not(all(feature = "rdkit", not(target_arch = "wasm32"))))]
    let _ = g;
    Vec::new()
}

// =============================================================================
// MCS Reaction-Diff & Fragment-Lineage Color Painting (`diff_reaction_step`)
// =============================================================================

/// Colorblind-safe editorial lineage palette for painting reactant -> product fragment ancestry.
const LINEAGE_PALETTE: &[&str] = &[
    "#1d4ed8", // Royal Cobalt Blue
    "#047857", // Forest Emerald
    "#b45309", // Warm Ochre
    "#7e22ce", // Deep Violet
    "#0f766e", // Slate Teal
];

/// Highlight color for newly formed bonds in the product.
const FORMED_BOND_HEX: &str = "#dc2626";

/// One atom-to-atom correspondence discovered by [`diff_reaction_step`].
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ReactionAtomMapping {
    pub reactant_atom_id: String,
    pub product_atom_id: String,
    pub reactant_fragment_index: usize,
    pub lineage_color: String,
}

/// Summary report returned by [`diff_reaction_step`].
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ReactionDiffReport {
    pub reactant_fragment_count: usize,
    pub product_fragment_count: usize,
    pub mapped_atoms: Vec<ReactionAtomMapping>,
    pub preserved_bond_count: usize,
    pub formed_bond_ids: Vec<String>,
    pub broken_bond_ids: Vec<String>,
    pub lineage_colors: Vec<String>,
    pub summary: String,
}

/// Computes a Maximum Common Substructure (MCS) mapping between reactant and product fragments in
/// `g`, paints matching fragment-lineage colors onto both reactant and product atoms/bonds, and
/// highlights newly formed product bonds in bold crimson (`#dc2626`).
pub fn diff_reaction_step(
    g: &mut SceneGraph,
    reactant_atom_ids: Option<&[String]>,
    product_atom_ids: Option<&[String]>,
) -> Result<ReactionDiffReport, String> {
    let all_atoms: BTreeSet<AtomId> = g.atoms.iter().map(|a| a.id).collect();
    if all_atoms.len() < 2 {
        return Err("reaction diff requires at least two fragments (reactant and product)".to_owned());
    }

    let (reactant_frags, product_frags): (Vec<BTreeSet<AtomId>>, Vec<BTreeSet<AtomId>>) =
        if let (Some(r_raw), Some(p_raw)) = (reactant_atom_ids, product_atom_ids)
            && !r_raw.is_empty()
            && !p_raw.is_empty()
        {
            let mut r_set = BTreeSet::new();
            for raw in r_raw {
                r_set.insert(draw_ops::resolve_atom(g, raw)?);
            }
            let mut p_set = BTreeSet::new();
            for raw in p_raw {
                p_set.insert(draw_ops::resolve_atom(g, raw)?);
            }
            (
                scheme_ops::atom_components(g, &r_set),
                scheme_ops::atom_components(g, &p_set),
            )
        } else {
            partition_reactants_and_products(g, &all_atoms)?
        };

    if reactant_frags.is_empty() || product_frags.is_empty() {
        return Err(
            "reaction diff requires at least one reactant fragment and one product fragment"
                .to_owned(),
        );
    }

    let product_union: BTreeSet<AtomId> = product_frags
        .iter()
        .flat_map(|f| f.iter().copied())
        .collect();

    // Build scene adjacency map.
    let mut adj: BTreeMap<AtomId, Vec<(AtomId, BondOrder)>> = BTreeMap::new();
    for b in &g.bonds {
        adj.entry(b.begin).or_default().push((b.end, b.order));
        adj.entry(b.end).or_default().push((b.begin, b.order));
    }
    let elem_of: BTreeMap<AtomId, String> = g
        .atoms
        .iter()
        .map(|a| (a.id, a.element.clone()))
        .collect();

    // Sort reactant fragments largest-first so the primary scaffold claims its MCS first.
    let mut sorted_reactants: Vec<(usize, BTreeSet<AtomId>)> =
        reactant_frags.into_iter().enumerate().collect();
    sorted_reactants.sort_by_key(|a| std::cmp::Reverse(a.1.len()));

    let mut used_product_atoms: BTreeSet<AtomId> = BTreeSet::new();
    let mut r_to_p: BTreeMap<AtomId, AtomId> = BTreeMap::new();
    let mut p_to_lineage: BTreeMap<AtomId, (usize, String)> = BTreeMap::new();
    let mut r_to_lineage: BTreeMap<AtomId, (usize, String)> = BTreeMap::new();
    let mut mapped_atoms: Vec<ReactionAtomMapping> = Vec::new();
    let mut lineage_colors: Vec<String> = Vec::new();

    for (frag_rank, (orig_idx, r_frag)) in sorted_reactants.iter().enumerate() {
        let color = LINEAGE_PALETTE[frag_rank % LINEAGE_PALETTE.len()].to_owned();
        lineage_colors.push(color.clone());

        let available_p: Vec<AtomId> = product_union
            .iter()
            .copied()
            .filter(|id| !used_product_atoms.contains(id))
            .collect();
        let r_vec: Vec<AtomId> = r_frag.iter().copied().collect();

        let best_map = find_mcs_mapping(&r_vec, &available_p, &elem_of, &adj, 25_000);
        for (ra, pa) in best_map {
            used_product_atoms.insert(pa);
            r_to_p.insert(ra, pa);
            r_to_lineage.insert(ra, (*orig_idx, color.clone()));
            p_to_lineage.insert(pa, (*orig_idx, color.clone()));
            mapped_atoms.push(ReactionAtomMapping {
                reactant_atom_id: ra.to_string(),
                product_atom_id: pa.to_string(),
                reactant_fragment_index: *orig_idx,
                lineage_color: color.clone(),
            });
        }
    }

    // Build set of mapped reactant bond pairs `(pa, pb)` to detect preserved vs formed/broken bonds.
    let mut reactant_mapped_bond_pairs: BTreeSet<(AtomId, AtomId)> = BTreeSet::new();
    let mut broken_bond_ids: Vec<String> = Vec::new();
    let reactant_union: BTreeSet<AtomId> = sorted_reactants
        .iter()
        .flat_map(|(_, f)| f.iter().copied())
        .collect();

    let product_bond_pairs: BTreeSet<(AtomId, AtomId)> = g
        .bonds
        .iter()
        .filter(|b| product_union.contains(&b.begin) && product_union.contains(&b.end))
        .map(|b| (b.begin.min(b.end), b.begin.max(b.end)))
        .collect();

    for b in &g.bonds {
        if reactant_union.contains(&b.begin) && reactant_union.contains(&b.end) {
            if let (Some(&pa), Some(&pb)) = (r_to_p.get(&b.begin), r_to_p.get(&b.end)) {
                let pair = (pa.min(pb), pa.max(pb));
                if product_bond_pairs.contains(&pair) {
                    reactant_mapped_bond_pairs.insert(pair);
                } else {
                    broken_bond_ids.push(b.id.to_string());
                }
            } else {
                broken_bond_ids.push(b.id.to_string());
            }
        }
    }

    // Paint atom lineage colors.
    for atom in &mut g.atoms {
        if let Some((_, col)) = r_to_lineage
            .get(&atom.id)
            .or_else(|| p_to_lineage.get(&atom.id))
        {
            atom.color = Some(col.clone());
        }
    }

    // Paint bonds: preserved bonds inherit fragment lineage color; newly formed product bonds get
    // highlighted in bold crimson (`#dc2626`).
    let mut preserved_bond_count = 0usize;
    let mut formed_bond_ids: Vec<String> = Vec::new();
    for b in &mut g.bonds {
        if reactant_union.contains(&b.begin) && reactant_union.contains(&b.end) {
            if let (Some((f1, c1)), Some((f2, _))) =
                (r_to_lineage.get(&b.begin), r_to_lineage.get(&b.end))
                && f1 == f2
            {
                b.color = Some(c1.clone());
            }
        } else if product_union.contains(&b.begin) && product_union.contains(&b.end) {
            let pair = (b.begin.min(b.end), b.begin.max(b.end));
            if reactant_mapped_bond_pairs.contains(&pair) {
                if let Some((_, col)) = p_to_lineage.get(&b.begin) {
                    b.color = Some(col.clone());
                    b.bold = false;
                }
                preserved_bond_count += 1;
            } else {
                b.color = Some(FORMED_BOND_HEX.to_owned());
                b.bold = true;
                formed_bond_ids.push(b.id.to_string());
            }
        }
    }

    let summary = format!(
        "Reaction diff: mapped {} atoms across {} reactant(s) -> {} product(s); {} preserved bond(s), {} newly formed bond(s)",
        mapped_atoms.len(),
        sorted_reactants.len(),
        product_frags.len(),
        preserved_bond_count,
        formed_bond_ids.len()
    );

    Ok(ReactionDiffReport {
        reactant_fragment_count: sorted_reactants.len(),
        product_fragment_count: product_frags.len(),
        mapped_atoms,
        preserved_bond_count,
        formed_bond_ids,
        broken_bond_ids,
        lineage_colors,
        summary,
    })
}

type FragmentPartition = (Vec<BTreeSet<AtomId>>, Vec<BTreeSet<AtomId>>);

fn partition_reactants_and_products(
    g: &SceneGraph,
    all_atoms: &BTreeSet<AtomId>,
) -> Result<FragmentPartition, String> {
    let mut comps = scheme_ops::atom_components(g, all_atoms);
    if comps.len() < 2 {
        return Err(
            "draw at least two separate molecules (reactant and product) to run reaction diff"
                .to_owned(),
        );
    }

    let comp_cx = |c: &BTreeSet<AtomId>| -> f64 {
        let mut s = 0.0;
        let mut n = 0usize;
        for &id in c {
            if let Some(a) = g.atom(id) {
                s += a.position.x;
                n += 1;
            }
        }
        s / n.max(1) as f64
    };

    if let Some(arrow) = g.arrows.first() {
        let mid_x = 0.5 * (arrow.start.x + arrow.end.x);
        let mut reactants = Vec::new();
        let mut products = Vec::new();
        for c in comps {
            if comp_cx(&c) < mid_x {
                reactants.push(c);
            } else {
                products.push(c);
            }
        }
        if !reactants.is_empty() && !products.is_empty() {
            return Ok((reactants, products));
        }
        // Fall back to left-to-right split if all molecules sit on one side of arrow.
        comps = scheme_ops::atom_components(g, all_atoms);
    }

    comps.sort_by(|a, b| comp_cx(a).total_cmp(&comp_cx(b)));
    let product = comps.pop().unwrap();
    Ok((comps, vec![product]))
}

/// Deterministic connected Maximum Common Substructure (MCS) search between reactant fragment `r`
/// and candidate product atoms `p` using element + bond-order matching and a strict node budget.
fn find_mcs_mapping(
    r_atoms: &[AtomId],
    p_atoms: &[AtomId],
    elem_of: &BTreeMap<AtomId, String>,
    adj: &BTreeMap<AtomId, Vec<(AtomId, BondOrder)>>,
    node_budget: usize,
) -> Vec<(AtomId, AtomId)> {
    if r_atoms.is_empty() || p_atoms.is_empty() {
        return Vec::new();
    }
    let r_set: BTreeSet<AtomId> = r_atoms.iter().copied().collect();
    let p_set: BTreeSet<AtomId> = p_atoms.iter().copied().collect();

    // Order reactant atoms by BFS so connected growth prunes early.
    let mut r_order: Vec<AtomId> = Vec::with_capacity(r_atoms.len());
    let mut visited: BTreeSet<AtomId> = BTreeSet::new();
    // Prefer higher-degree heteroatoms first as anchors.
    let mut seeds: Vec<AtomId> = r_atoms.to_vec();
    seeds.sort_by(|a, b| {
        let hetero_a = elem_of.get(a).is_some_and(|e| e != "C");
        let hetero_b = elem_of.get(b).is_some_and(|e| e != "C");
        let deg_a = adj.get(a).map_or(0, Vec::len);
        let deg_b = adj.get(b).map_or(0, Vec::len);
        hetero_b
            .cmp(&hetero_a)
            .then_with(|| deg_b.cmp(&deg_a))
            .then_with(|| a.0.cmp(&b.0))
    });
    for seed in seeds {
        if !visited.insert(seed) {
            continue;
        }
        let mut q = VecDeque::new();
        q.push_back(seed);
        while let Some(u) = q.pop_front() {
            r_order.push(u);
            if let Some(nbs) = adj.get(&u) {
                for &(v, _) in nbs {
                    if r_set.contains(&v) && visited.insert(v) {
                        q.push_back(v);
                    }
                }
            }
        }
    }

    // Helper: bond order between two atoms if bonded.
    let bond_between = |u: AtomId, v: AtomId| -> Option<BondOrder> {
        adj.get(&u)?
            .iter()
            .find(|&&(nb, _)| nb == v)
            .map(|&(_, ord)| ord)
    };

    struct SearchState {
        best: Vec<(AtomId, AtomId)>,
        best_bonds: usize,
        steps: usize,
        budget: usize,
    }

    #[allow(clippy::too_many_arguments)]
    fn backtrack(
        idx: usize,
        r_order: &[AtomId],
        p_atoms: &[AtomId],
        p_set: &BTreeSet<AtomId>,
        elem_of: &BTreeMap<AtomId, String>,
        adj: &BTreeMap<AtomId, Vec<(AtomId, BondOrder)>>,
        bond_between: &impl Fn(AtomId, AtomId) -> Option<BondOrder>,
        cur_map: &mut Vec<(AtomId, AtomId)>,
        cur_bonds: usize,
        used_p: &mut BTreeSet<AtomId>,
        state: &mut SearchState,
    ) {
        state.steps += 1;
        if state.steps > state.budget {
            return;
        }
        if cur_map.len() > state.best.len()
            || (cur_map.len() == state.best.len() && cur_bonds > state.best_bonds)
        {
            state.best = cur_map.clone();
            state.best_bonds = cur_bonds;
        }
        if idx >= r_order.len() {
            return;
        }
        let remaining = r_order.len() - idx;
        if cur_map.len() + remaining < state.best.len() {
            return;
        }

        let ra = r_order[idx];
        let r_el = elem_of.get(&ra).map(String::as_str).unwrap_or("");

        // Find already-mapped neighbors of `ra` to narrow candidates dramatically.
        let mapped_r_nbs: Vec<(AtomId, BondOrder)> = cur_map
            .iter()
            .filter_map(|&(mr, mp)| bond_between(ra, mr).map(|ord| (mp, ord)))
            .collect();

        let candidates: Vec<AtomId> = if let Some(&(anchor_p, _)) = mapped_r_nbs.first() {
            adj.get(&anchor_p)
                .map(|list| {
                    list.iter()
                        .map(|&(nb, _)| nb)
                        .filter(|nb| p_set.contains(nb) && !used_p.contains(nb))
                        .collect()
                })
                .unwrap_or_default()
        } else {
            p_atoms
                .iter()
                .copied()
                .filter(|pa| !used_p.contains(pa))
                .collect()
        };

        for pa in candidates {
            if elem_of.get(&pa).map(String::as_str).unwrap_or("") != r_el {
                continue;
            }
            // All bonds to previously mapped reactant atoms must exist in the product with matching
            // connectivity (allow bond-order changes in conjugated/aromatic Kekule flips, prefer
            // exact bond-order match in tie-break score).
            let mut connected_ok = true;
            let mut added_bonds = 0usize;
            for &(mp, r_ord) in &mapped_r_nbs {
                match bond_between(pa, mp) {
                    Some(p_ord) => {
                        added_bonds += if p_ord == r_ord { 2 } else { 1 };
                    }
                    None => {
                        connected_ok = false;
                        break;
                    }
                }
            }
            if !connected_ok {
                continue;
            }

            cur_map.push((ra, pa));
            used_p.insert(pa);
            backtrack(
                idx + 1,
                r_order,
                p_atoms,
                p_set,
                elem_of,
                adj,
                bond_between,
                cur_map,
                cur_bonds + added_bonds,
                used_p,
                state,
            );
            used_p.remove(&pa);
            cur_map.pop();
        }

        // Branch where `ra` is unmapped (handles leaving groups / cleaved atoms).
        if cur_map.len() + remaining > state.best.len() {
            backtrack(
                idx + 1,
                r_order,
                p_atoms,
                p_set,
                elem_of,
                adj,
                bond_between,
                cur_map,
                cur_bonds,
                used_p,
                state,
            );
        }
    }

    let mut cur_map = Vec::with_capacity(r_order.len());
    let mut used_p = BTreeSet::new();
    let mut state = SearchState {
        best: Vec::new(),
        best_bonds: 0,
        steps: 0,
        budget: node_budget,
    };
    backtrack(
        0,
        &r_order,
        p_atoms,
        &p_set,
        elem_of,
        adj,
        &bond_between,
        &mut cur_map,
        0,
        &mut used_p,
        &mut state,
    );
    state.best
}

fn scene_centroid(g: &SceneGraph) -> (f64, f64) {
    if g.atoms.is_empty() {
        return (0.0, 0.0);
    }
    let sx: f64 = g.atoms.iter().map(|a| a.position.x).sum();
    let sy: f64 = g.atoms.iter().map(|a| a.position.y).sum();
    let n = g.atoms.len() as f64;
    (sx / n, sy / n)
}

#[allow(dead_code)]
const _PI_USED: f64 = PI;

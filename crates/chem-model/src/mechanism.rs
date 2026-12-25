//! Deterministic electron-pushing mechanism checker, intermediate generator, and
//! curved-arrow endpoint snapper.
//!
//! Models standard organic curved-arrow pushing for both two-electron (full-barb) heterolytic
//! steps and one-electron (fishhook) radical steps over a canonical [`SceneGraph`].
//!
//! # Guarantees
//! - Deterministic execution using ordered maps and deterministic fresh [`BondId`] allocation.
//! - Strict electron & formal-charge conservation (`initial_net_charge == final_net_charge`).
//! - Strict octet enforcement for 2nd-period elements (`B`, `C`, `N`, `O`, `F`) and duet
//!   enforcement for `H`/`D`/`T`, plus non-negative lone-pair and valence checks for heavier
//!   main-group elements (`Si`, `P`, `S`, `Se`, `Cl`, `Br`, `I`).
//! - Balanced fishhook pairing for homolytic bond cleavage and radical bond formation.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};

use crate::ids::{AtomId, BondId};
use crate::scene::{BondOrder, BondStereo, DoubleBondOffset, SceneAtom, SceneBond, SceneGraph};
use crate::scheme::ArrowKind;

/// Electron multiplicity carried by a curved mechanism arrow.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ArrowElectronKind {
    /// Full double-barbed arrow transferring an electron pair (`2 e⁻`).
    TwoElectron,
    /// Single-barbed fishhook arrow transferring a single electron (`1 e⁻`).
    OneElectron,
}

/// Origin of electrons for a [`MechanismArrow`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ElectronSource {
    /// Non-bonding lone pair residing on an atom.
    AtomLonePair(AtomId),
    /// Shared electron pair residing in an existing covalent bond.
    BondPair(BondId),
    /// Single unpaired radical electron residing on an atom.
    AtomRadical(AtomId),
}

/// Destination of electrons for a [`MechanismArrow`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ElectronSink {
    /// Electrons land directly on an atom (as a lone pair for `TwoElectron`, or a radical
    /// electron for `OneElectron`; when paired with `TwoElectron` + `AtomLonePair(s)` where
    /// `s != target`, represents nucleophilic bond formation `s–target`).
    Atom(AtomId),
    /// Electrons form a new covalent bond (or increment an existing bond's order) between
    /// `from` and `to`.
    BondForm { from: AtomId, to: AtomId },
}

/// A single electron-pushing curved arrow on a [`SceneGraph`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct MechanismArrow {
    pub kind: ArrowElectronKind,
    pub source: ElectronSource,
    pub sink: ElectronSink,
}

/// Result of applying a validated set of [`MechanismArrow`]s to a [`SceneGraph`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MechanismStepResult {
    /// Resulting next-intermediate chemical graph with updated bonds, formal charges,
    /// and radical electron counts.
    pub next_scene: SceneGraph,
    /// Human-readable audit trail of bond formations, cleavages, charge changes, and notes.
    pub diagnostics: Vec<String>,
    /// `true` iff total net formal charge is conserved between input and output scenes.
    pub charge_conserved: bool,
    /// Net formal charge summed across all atoms before the step.
    pub initial_net_charge: i32,
    /// Net formal charge summed across all atoms after the step.
    pub final_net_charge: i32,
    /// Newly created bond IDs in `next_scene`.
    pub formed_bonds: Vec<BondId>,
    /// Bond IDs from the input scene completely cleaved (order reduced to 0) and removed.
    pub cleaved_bonds: Vec<BondId>,
    /// Existing bond IDs whose bond order changed while remaining present in `next_scene`.
    pub updated_bonds: Vec<BondId>,
}

/// Applies a concerted set of curved electron-pushing arrows to `scene`, validating electron
/// conservation, source capacity, fishhook pairing, and octet/duet rules, and returns the
/// next-intermediate [`SceneGraph`].
pub fn apply_mechanism_step(
    scene: &SceneGraph,
    arrows: &[MechanismArrow],
) -> Result<MechanismStepResult, String> {
    if arrows.is_empty() {
        return Err("mechanism step requires at least one electron-pushing arrow".to_owned());
    }

    // Pre-validate basic bond endpoint integrity before Kekulizing aromatic systems.
    let pre_atom_ids: BTreeSet<AtomId> = scene.atoms.iter().map(|a| a.id).collect();
    for bond in &scene.bonds {
        if bond.begin == bond.end
            || !pre_atom_ids.contains(&bond.begin)
            || !pre_atom_ids.contains(&bond.end)
        {
            return Err(format!(
                "input scene contains invalid bond `{}` referencing missing or identical endpoints",
                bond.id
            ));
        }
    }

    // Freeze pre-step attached hydrogens (accounting for 5-membered aromatic pyrrolic NH) and
    // auto-Kekulize aromatic rings in a working copy so SEAr / SNAr / pericyclic / radical steps
    // operate seamlessly on RDKit aromatic graphs.
    let pre_bo = effective_bond_orders(&scene.atoms, &scene.bonds);
    let pyrrolic_nh = infer_pyrrolic_aromatic_nh(&scene.atoms, &scene.bonds);
    let mut attached_h: BTreeMap<AtomId, u32> = BTreeMap::new();
    for atom in &scene.atoms {
        let bo = pre_bo.get(&atom.id).copied().unwrap_or(0);
        let base_h = initial_attached_h(atom, bo);
        let extra_h = if atom.implicit_h == 0
            && atom.explicit_h == 0
            && pyrrolic_nh.contains(&atom.id)
        {
            1
        } else {
            0
        };
        attached_h.insert(atom.id, base_h + extra_h);
    }

    let (work_scene, kekule_diagnostics) = auto_kekulize_for_mechanism(scene, arrows, &attached_h);
    let scene = &work_scene;

    let atom_map: BTreeMap<AtomId, &SceneAtom> = scene.atoms.iter().map(|a| (a.id, a)).collect();
    let bond_map: BTreeMap<BondId, &SceneBond> = scene.bonds.iter().map(|b| (b.id, b)).collect();
    let mut pair_to_bond: BTreeMap<(AtomId, AtomId), BondId> = BTreeMap::new();

    for bond in &scene.bonds {
        let pair = canonical_pair(bond.begin, bond.end);
        pair_to_bond.insert(pair, bond.id);
    }

    let initial_bo = effective_bond_orders(&scene.atoms, &scene.bonds);

    // Track electron-accounting deltas.
    let mut charge_delta: BTreeMap<AtomId, i32> = BTreeMap::new();
    let mut radical_delta: BTreeMap<AtomId, i32> = BTreeMap::new();
    let mut lp_electrons_used: BTreeMap<AtomId, u32> = BTreeMap::new();
    let mut lp_one_electron_removals: BTreeMap<AtomId, u32> = BTreeMap::new();
    let mut radical_electrons_used: BTreeMap<AtomId, u32> = BTreeMap::new();
    let mut bond_cleaved_orders: BTreeMap<BondId, u32> = BTreeMap::new();
    let mut pair_formed_orders: BTreeMap<(AtomId, AtomId), u32> = BTreeMap::new();

    // Fishhook pairing trackers.
    // bond_id -> (count from bond.begin side, count from bond.end side)
    let mut fishhook_bond_cleave: BTreeMap<BondId, (u32, u32)> = BTreeMap::new();
    // canonical_pair(a, b) -> (count from a side, count from b side)
    let mut fishhook_bond_form: BTreeMap<(AtomId, AtomId), (u32, u32)> = BTreeMap::new();
    // Single-electron transfers directly onto atoms (atom -> count of incoming SET electrons).
    let mut set_incoming: BTreeMap<AtomId, u32> = BTreeMap::new();

    for (idx, arrow) in arrows.iter().enumerate() {
        let arrow_num = idx + 1;
        match arrow.kind {
            ArrowElectronKind::TwoElectron => {
                process_two_electron_arrow(
                    arrow_num,
                    *arrow,
                    &atom_map,
                    &bond_map,
                    &mut charge_delta,
                    &mut lp_electrons_used,
                    &mut bond_cleaved_orders,
                    &mut pair_formed_orders,
                )?;
            }
            ArrowElectronKind::OneElectron => {
                process_one_electron_arrow(
                    arrow_num,
                    *arrow,
                    &atom_map,
                    &bond_map,
                    &mut charge_delta,
                    &mut radical_delta,
                    &mut lp_one_electron_removals,
                    &mut radical_electrons_used,
                    &mut fishhook_bond_cleave,
                    &mut fishhook_bond_form,
                    &mut set_incoming,
                )?;
            }
        }
    }

    // Validate fishhook pairing on cleaved bonds.
    for (bond_id, (from_begin, from_end)) in &fishhook_bond_cleave {
        let bond = bond_map[bond_id];
        if from_begin != from_end {
            return Err(format!(
                "unpaired fishhook cleavage on bond `{bond_id}` ({}–{}): {from_begin} electron(s) assigned to {} and {from_end} to {}; homolytic cleavage requires one fishhook per side (use TwoElectron for heterolytic cleavage)",
                bond.begin, bond.end, bond.begin, bond.end
            ));
        }
        *bond_cleaved_orders.entry(*bond_id).or_insert(0) += *from_begin;
    }

    // Validate fishhook pairing on newly formed / incremented bonds.
    for (&pair, &(from_a, from_b)) in &fishhook_bond_form {
        if from_a != from_b {
            return Err(format!(
                "unpaired fishhook bond formation between `{}` and `{}`: received {from_a} electron(s) from `{}` and {from_b} from `{}`; forming a covalent bond requires a matching pair of one-electron arrows",
                pair.0, pair.1, pair.0, pair.1
            ));
        }
        *pair_formed_orders.entry(pair).or_insert(0) += from_a;
    }

    // Resolve single-electron fishhook removals from lone pairs modulo 2: `k` removals consume
    // `ceil(k / 2)` lone pairs (`ceil(k / 2) * 2` LP electrons) and leave `k % 2` net radical(s).
    for (atom_id, k) in lp_one_electron_removals {
        *lp_electrons_used.entry(atom_id).or_insert(0) += k.div_ceil(2) * 2;
        let net_rad = (k % 2) as i32;
        if net_rad != 0 {
            *radical_delta.entry(atom_id).or_insert(0) += net_rad;
        }
    }

    // Resolve SET incoming electrons onto atoms: pair with existing unpaired radical if present,
    // otherwise create a radical electron.
    for (target_id, count) in set_incoming {
        let base_rad = i32::from(atom_map[&target_id].radical_electrons)
            + radical_delta.get(&target_id).copied().unwrap_or(0);
        let mut cur_rad = base_rad;
        for _ in 0..count {
            if cur_rad > 0 {
                cur_rad -= 1;
            } else {
                cur_rad += 1;
            }
        }
        let extra = cur_rad - base_rad;
        *radical_delta.entry(target_id).or_insert(0) += extra;
    }

    // Validate source bond capacities.
    for (&bond_id, &cleaved) in &bond_cleaved_orders {
        let bond = bond_map[&bond_id];
        let Some(init_ord) = discrete_bond_order(bond.order) else {
            return Err(format!(
                "bond `{bond_id}` is aromatic; kekulize aromatic rings before pushing electrons from them"
            ));
        };
        if cleaved > init_ord {
            return Err(format!(
                "bond `{bond_id}` has bond order {init_ord}, which is insufficient to cleave {cleaved} electron pair(s)"
            ));
        }
    }

    // Validate source atom lone-pair and radical electron availability.
    for (&atom_id, &used_rad) in &radical_electrons_used {
        let atom = atom_map[&atom_id];
        if used_rad > u32::from(atom.radical_electrons) {
            return Err(format!(
                "atom `{atom_id}` ({}) has {} radical electron(s) available, cannot supply {used_rad}",
                atom.element, atom.radical_electrons
            ));
        }
    }

    for (&atom_id, &used_lp_e) in &lp_electrons_used {
        let atom = atom_map[&atom_id];
        if let Some(v0) = main_group_valence_electrons(atom.element.trim()) {
            let bo = initial_bo.get(&atom_id).copied().unwrap_or(0);
            let b_total = bo + attached_h[&atom_id];
            let nonbonding = i32::from(v0) - i32::from(atom.formal_charge) - b_total as i32;
            let avail_lp_e = (nonbonding - i32::from(atom.radical_electrons)).max(0) as u32;
            if used_lp_e > avail_lp_e {
                return Err(format!(
                    "atom `{atom_id}` ({}) has only {avail_lp_e} lone-pair electron(s) available, cannot donate {used_lp_e}",
                    atom.element
                ));
            }
        }
    }

    // Construct candidate next_scene.
    let mut next_scene = scene.clone();
    // Consumed curved mechanism / fishhook arrows belong to the previous intermediate.
    next_scene.arrows.retain(|a| {
        !matches!(
            a.kind,
            ArrowKind::CurvedMechanism | ArrowKind::CurvedFishhook
        )
    });

    let mut diagnostics = kekule_diagnostics;
    let mut formed_bonds = Vec::new();
    let mut cleaved_bonds = Vec::new();
    let mut updated_bonds = Vec::new();

    // Update or remove existing bonds.
    let mut next_bonds = Vec::with_capacity(scene.bonds.len() + pair_formed_orders.len());
    let mut handled_pairs: BTreeMap<(AtomId, AtomId), bool> = BTreeMap::new();

    for bond in &scene.bonds {
        let pair = canonical_pair(bond.begin, bond.end);
        let cleaved = bond_cleaved_orders.get(&bond.id).copied().unwrap_or(0);
        let formed = pair_formed_orders.get(&pair).copied().unwrap_or(0);

        if cleaved == 0 && formed == 0 {
            next_bonds.push(bond.clone());
            continue;
        }

        let Some(init_ord) = discrete_bond_order(bond.order) else {
            return Err(format!(
                "bond `{}` between `{}` and `{}` is aromatic; kekulize before modifying bond order",
                bond.id, bond.begin, bond.end
            ));
        };
        handled_pairs.insert(pair, true);

        let new_ord_i32 = init_ord as i32 + formed as i32 - cleaved as i32;
        if new_ord_i32 < 0 {
            return Err(format!(
                "bond `{}` would drop below bond order 0 ({new_ord_i32})",
                bond.id
            ));
        }
        let new_ord = new_ord_i32 as u32;
        if new_ord == 0 {
            cleaved_bonds.push(bond.id);
            diagnostics.push(format!(
                "Cleaved bond {} ({}–{})",
                bond.id, bond.begin, bond.end
            ));
        } else if let Some(order_enum) = bond_order_from_u32(new_ord) {
            let mut updated = bond.clone();
            if updated.order != order_enum {
                diagnostics.push(format!(
                    "Updated bond {} ({}–{}): {:?} -> {:?}",
                    bond.id, bond.begin, bond.end, updated.order, order_enum
                ));
                updated.order = order_enum;
                if order_enum != BondOrder::Double {
                    updated.double_bond_offset = DoubleBondOffset::Auto;
                    updated.cip = None;
                }
                updated_bonds.push(bond.id);
            }
            next_bonds.push(updated);
        } else {
            return Err(format!(
                "bond `{}` ({}–{}) would reach unsupported bond order {new_ord} (maximum 4)",
                bond.id, bond.begin, bond.end
            ));
        }
    }

    // Create newly formed bonds in deterministic canonical pair order.
    let mut next_bond_num = scene
        .bonds
        .iter()
        .map(|b| b.id.0)
        .chain(scene.ring_crossing_bonds.iter().map(|b| b.id.0))
        .max()
        .unwrap_or(0);

    for (&pair, &formed) in &pair_formed_orders {
        if handled_pairs.contains_key(&pair) || formed == 0 {
            continue;
        }
        let Some(order_enum) = bond_order_from_u32(formed) else {
            return Err(format!(
                "newly formed bond between `{}` and `{}` would reach unsupported bond order {formed}",
                pair.0, pair.1
            ));
        };
        next_bond_num = next_bond_num
            .checked_add(1)
            .ok_or_else(|| "bond ID counter overflow".to_owned())?;
        let new_id = BondId(next_bond_num);
        next_bonds.push(SceneBond::new(new_id, pair.0, pair.1, order_enum));
        formed_bonds.push(new_id);
        diagnostics.push(format!(
            "Formed {:?} bond {} ({}–{})",
            order_enum, new_id, pair.0, pair.1
        ));
    }

    next_scene.bonds = next_bonds;

    // Update atom formal charges and radical electrons.
    for atom in &mut next_scene.atoms {
        if let Some(&dq) = charge_delta.get(&atom.id)
            && dq != 0
        {
            let new_q_i32 = i32::from(atom.formal_charge) + dq;
            let new_q = i8::try_from(new_q_i32).map_err(|_| {
                format!(
                    "formal charge overflow on atom `{}` ({}): {new_q_i32}",
                    atom.id, atom.element
                )
            })?;
            diagnostics.push(format!(
                "Updated formal charge on {} ({}): {:+} -> {:+}",
                atom.id, atom.element, atom.formal_charge, new_q
            ));
            atom.formal_charge = new_q;
        }
        if let Some(&dr) = radical_delta.get(&atom.id)
            && dr != 0
        {
            let new_r_i32 = i32::from(atom.radical_electrons) + dr;
            if new_r_i32 < 0 {
                return Err(format!(
                    "radical electron underflow on atom `{}` ({}): {new_r_i32}",
                    atom.id, atom.element
                ));
            }
            let new_r = u8::try_from(new_r_i32).map_err(|_| {
                format!(
                    "radical electron overflow on atom `{}` ({}): {new_r_i32}",
                    atom.id, atom.element
                )
            })?;
            diagnostics.push(format!(
                "Updated radical electrons on {} ({}): {} -> {}",
                atom.id, atom.element, atom.radical_electrons, new_r
            ));
            atom.radical_electrons = new_r;
        }
    }

    // Verify net formal charge conservation.
    let initial_net_charge: i32 = scene.atoms.iter().map(|a| i32::from(a.formal_charge)).sum();
    let final_net_charge: i32 = next_scene
        .atoms
        .iter()
        .map(|a| i32::from(a.formal_charge))
        .sum();
    let charge_conserved = initial_net_charge == final_net_charge;
    if !charge_conserved {
        return Err(format!(
            "electron/charge conservation violated: initial net charge {initial_net_charge:+} != final net charge {final_net_charge:+}"
        ));
    }

    // Compute final effective Kekule bond order sums, enforce octet/duet/valence rules on all
    // atoms, and freeze inferred attached hydrogens into `implicit_h` whenever post-step
    // re-inference would drift from the mass-conserved hydrogen count.
    let final_bo = effective_bond_orders(&next_scene.atoms, &next_scene.bonds);

    for atom in &mut next_scene.atoms {
        let elem = atom.element.trim();
        let Some(v0) = main_group_valence_electrons(elem) else {
            continue;
        };
        let bo = final_bo.get(&atom.id).copied().unwrap_or(0);
        let h_cnt = attached_h.get(&atom.id).copied().unwrap_or(0);
        let b_total = bo + h_cnt;
        let q = i32::from(atom.formal_charge);
        let r = i32::from(atom.radical_electrons);

        let nonbonding = i32::from(v0) - q - b_total as i32;
        let shell_electrons = i32::from(v0) - q + b_total as i32;

        if nonbonding < 0 {
            return Err(format!(
                "valence violation on atom `{}` ({elem}): {b_total} covalent bond(s) with formal charge {q:+} leaves negative non-bonding electrons ({nonbonding})",
                atom.id
            ));
        }
        if nonbonding < r {
            return Err(format!(
                "electron count violation on atom `{}` ({elem}): {r} radical electron(s) exceed {nonbonding} non-bonding valence electron(s)",
                atom.id
            ));
        }

        if let Some(max_shell) = max_valence_shell_electrons(elem)
            && shell_electrons > i32::from(max_shell)
        {
            let rule = if max_shell == 2 {
                "duet"
            } else if max_shell == 8 {
                "octet"
            } else {
                "expanded-valence"
            };
            let extra_hint = if elem == "C" && b_total == 5 {
                " (pentavalent carbon)"
            } else {
                ""
            };
            return Err(format!(
                "{rule} violation on atom `{}` ({elem}){extra_hint}: {shell_electrons} valence-shell electrons ({b_total} bonds, charge {q:+}), maximum allowed is {max_shell}",
                atom.id
            ));
        }

        if atom.implicit_h == 0 && atom.explicit_h == 0 && h_cnt > 0 {
            let post_inferred =
                inferred_implicit_h(elem, bo, atom.formal_charge, atom.radical_electrons);
            if post_inferred != h_cnt {
                atom.implicit_h = u8::try_from(h_cnt).map_err(|_| {
                    format!(
                        "implicit hydrogen count overflow on atom `{}` ({elem}): {h_cnt}",
                        atom.id
                    )
                })?;
            }
        }

        if elem == "C" && shell_electrons == 6 && r == 0 && q > 0 {
            diagnostics.push(format!(
                "Formed sextet carbocation intermediate at {} (C+)",
                atom.id
            ));
        }
    }

    // Clear stale `SolidWedge` / `HashedWedge` tetrahedral stereobonds (and stale atomic `(R)/(S)`
    // CIP descriptors) on planarized sp2 / sp centers (carbocations, alkenes, alkynes, imines,
    // carbonyls, and trigonal-planar carbon radicals).
    clear_planarized_wedge_stereo(&mut next_scene, &final_bo, &attached_h, &mut diagnostics);

    next_scene
        .validate()
        .map_err(|e| format!("resulting intermediate failed SceneGraph validation: {e}"))?;

    diagnostics.push(format!(
        "Net formal charge conserved ({final_net_charge:+})"
    ));

    Ok(MechanismStepResult {
        next_scene,
        diagnostics,
        charge_conserved,
        initial_net_charge,
        final_net_charge,
        formed_bonds,
        cleaved_bonds,
        updated_bonds,
    })
}

/// Snaps freehand UI curved-arrow endpoints (`start_pt`, `end_pt` in scene points) to the
/// nearest atoms or bond midpoints within `snap_radius_pt`, inferring a chemically meaningful
/// [`MechanismArrow`].
///
/// - Starting on a radical atom (`radical_electrons > 0`) infers [`ArrowElectronKind::OneElectron`]
///   with [`ElectronSource::AtomRadical`]; otherwise starting on an atom infers
///   [`ArrowElectronKind::TwoElectron`] with [`ElectronSource::AtomLonePair`].
/// - Starting on a bond midpoint infers [`ArrowElectronKind::TwoElectron`] with
///   [`ElectronSource::BondPair`].
/// - Returns `None` if either endpoint lies outside `snap_radius_pt`, is non-finite, or snaps to
///   a chemically invalid self-loop / non-adjacent bond target.
#[must_use]
pub fn snap_curved_arrow_endpoints(
    scene: &SceneGraph,
    start_pt: [f64; 2],
    end_pt: [f64; 2],
    snap_radius_pt: f64,
) -> Option<MechanismArrow> {
    snap_curved_arrow_endpoints_internal(scene, start_pt, end_pt, snap_radius_pt, None)
}

/// Variant of [`snap_curved_arrow_endpoints`] where the caller explicitly selects the curved
/// arrow tool mode (`TwoElectron` full-barb vs `OneElectron` fishhook).
#[must_use]
pub fn snap_curved_arrow_endpoints_with_kind(
    scene: &SceneGraph,
    start_pt: [f64; 2],
    end_pt: [f64; 2],
    snap_radius_pt: f64,
    kind: ArrowElectronKind,
) -> Option<MechanismArrow> {
    snap_curved_arrow_endpoints_internal(scene, start_pt, end_pt, snap_radius_pt, Some(kind))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SnapTarget {
    Atom(AtomId),
    Bond(BondId),
}

fn snap_curved_arrow_endpoints_internal(
    scene: &SceneGraph,
    start_pt: [f64; 2],
    end_pt: [f64; 2],
    snap_radius_pt: f64,
    forced_kind: Option<ArrowElectronKind>,
) -> Option<MechanismArrow> {
    if !snap_radius_pt.is_finite()
        || snap_radius_pt <= 0.0
        || !start_pt[0].is_finite()
        || !start_pt[1].is_finite()
        || !end_pt[0].is_finite()
        || !end_pt[1].is_finite()
    {
        return None;
    }

    let atom_map: BTreeMap<AtomId, &SceneAtom> = scene.atoms.iter().map(|a| (a.id, a)).collect();
    let bond_map: BTreeMap<BondId, &SceneBond> = scene.bonds.iter().map(|b| (b.id, b)).collect();

    let start = nearest_snap_target(scene, &atom_map, start_pt, snap_radius_pt)?;
    let end = nearest_snap_target(scene, &atom_map, end_pt, snap_radius_pt)?;

    match (start, end) {
        (SnapTarget::Atom(s), SnapTarget::Atom(t)) => {
            if s == t {
                return None;
            }
            let src_atom = atom_map[&s];
            let (kind, source) = match forced_kind {
                Some(ArrowElectronKind::OneElectron) => {
                    let src = if src_atom.radical_electrons > 0 {
                        ElectronSource::AtomRadical(s)
                    } else {
                        ElectronSource::AtomLonePair(s)
                    };
                    (ArrowElectronKind::OneElectron, src)
                }
                Some(ArrowElectronKind::TwoElectron) => (
                    ArrowElectronKind::TwoElectron,
                    ElectronSource::AtomLonePair(s),
                ),
                None => {
                    if src_atom.radical_electrons > 0 {
                        (
                            ArrowElectronKind::OneElectron,
                            ElectronSource::AtomRadical(s),
                        )
                    } else {
                        (
                            ArrowElectronKind::TwoElectron,
                            ElectronSource::AtomLonePair(s),
                        )
                    }
                }
            };
            Some(MechanismArrow {
                kind,
                source,
                sink: ElectronSink::BondForm { from: s, to: t },
            })
        }
        (SnapTarget::Atom(s), SnapTarget::Bond(b_id)) => {
            let bond = bond_map.get(&b_id)?;
            let other = if bond.begin == s {
                bond.end
            } else if bond.end == s {
                bond.begin
            } else {
                return None;
            };
            let src_atom = atom_map[&s];
            let (kind, source) = match forced_kind {
                Some(ArrowElectronKind::OneElectron) => {
                    let src = if src_atom.radical_electrons > 0 {
                        ElectronSource::AtomRadical(s)
                    } else {
                        ElectronSource::AtomLonePair(s)
                    };
                    (ArrowElectronKind::OneElectron, src)
                }
                Some(ArrowElectronKind::TwoElectron) => (
                    ArrowElectronKind::TwoElectron,
                    ElectronSource::AtomLonePair(s),
                ),
                None => {
                    if src_atom.radical_electrons > 0 {
                        (
                            ArrowElectronKind::OneElectron,
                            ElectronSource::AtomRadical(s),
                        )
                    } else {
                        (
                            ArrowElectronKind::TwoElectron,
                            ElectronSource::AtomLonePair(s),
                        )
                    }
                }
            };
            Some(MechanismArrow {
                kind,
                source,
                sink: ElectronSink::BondForm { from: s, to: other },
            })
        }
        (SnapTarget::Bond(b_id), SnapTarget::Atom(t)) => {
            let bond = bond_map.get(&b_id)?;
            let kind = forced_kind.unwrap_or(ArrowElectronKind::TwoElectron);
            let sink = if t == bond.begin || t == bond.end {
                ElectronSink::Atom(t)
            } else {
                // Bond pair attacking an external atom: attach from the closer bond endpoint.
                let t_pos = atom_map[&t].position;
                let a_pos = atom_map[&bond.begin].position;
                let b_pos = atom_map[&bond.end].position;
                let d_a = (a_pos.x - t_pos.x).hypot(a_pos.y - t_pos.y);
                let d_b = (b_pos.x - t_pos.x).hypot(b_pos.y - t_pos.y);
                let pivot = if (d_a - d_b).abs() <= 1e-9 {
                    bond.begin.min(bond.end)
                } else if d_a < d_b {
                    bond.begin
                } else {
                    bond.end
                };
                ElectronSink::BondForm { from: pivot, to: t }
            };
            Some(MechanismArrow {
                kind,
                source: ElectronSource::BondPair(b_id),
                sink,
            })
        }
        (SnapTarget::Bond(b1_id), SnapTarget::Bond(b2_id)) => {
            if b1_id == b2_id {
                return None;
            }
            let b1 = bond_map.get(&b1_id)?;
            let b2 = bond_map.get(&b2_id)?;
            let (pivot, other) = shared_pivot((b1.begin, b1.end), (b2.begin, b2.end))?;
            let kind = forced_kind.unwrap_or(ArrowElectronKind::TwoElectron);
            Some(MechanismArrow {
                kind,
                source: ElectronSource::BondPair(b1_id),
                sink: ElectronSink::BondForm {
                    from: pivot,
                    to: other,
                },
            })
        }
    }
}

fn nearest_snap_target(
    scene: &SceneGraph,
    atom_map: &BTreeMap<AtomId, &SceneAtom>,
    pt: [f64; 2],
    snap_radius_pt: f64,
) -> Option<SnapTarget> {
    let mut best: Option<(f64, u8, u64, SnapTarget)> = None;

    for atom in &scene.atoms {
        let d = (atom.position.x - pt[0]).hypot(atom.position.y - pt[1]);
        if d <= snap_radius_pt {
            let cand = (d, 0u8, atom.id.0, SnapTarget::Atom(atom.id));
            if is_better_snap(&cand, best.as_ref()) {
                best = Some(cand);
            }
        }
    }

    for bond in &scene.bonds {
        let (Some(a), Some(b)) = (atom_map.get(&bond.begin), atom_map.get(&bond.end)) else {
            continue;
        };
        let mx = 0.5 * (a.position.x + b.position.x);
        let my = 0.5 * (a.position.y + b.position.y);
        let d = (mx - pt[0]).hypot(my - pt[1]);
        if d <= snap_radius_pt {
            let cand = (d, 1u8, bond.id.0, SnapTarget::Bond(bond.id));
            if is_better_snap(&cand, best.as_ref()) {
                best = Some(cand);
            }
        }
    }

    best.map(|(_, _, _, target)| target)
}

fn is_better_snap(
    cand: &(f64, u8, u64, SnapTarget),
    current: Option<&(f64, u8, u64, SnapTarget)>,
) -> bool {
    let Some(curr) = current else {
        return true;
    };
    if (cand.0 - curr.0).abs() > 1e-9 {
        cand.0 < curr.0
    } else {
        (cand.1, cand.2) < (curr.1, curr.2)
    }
}

// ============================================================================
// Internal arrow accounting helpers
// ============================================================================

#[allow(clippy::too_many_arguments)]
fn process_two_electron_arrow(
    arrow_num: usize,
    arrow: MechanismArrow,
    atom_map: &BTreeMap<AtomId, &SceneAtom>,
    bond_map: &BTreeMap<BondId, &SceneBond>,
    charge_delta: &mut BTreeMap<AtomId, i32>,
    lp_electrons_used: &mut BTreeMap<AtomId, u32>,
    bond_cleaved_orders: &mut BTreeMap<BondId, u32>,
    pair_formed_orders: &mut BTreeMap<(AtomId, AtomId), u32>,
) -> Result<(), String> {
    match (arrow.source, arrow.sink) {
        (ElectronSource::AtomRadical(a), _) => Err(format!(
            "arrow #{arrow_num}: radical source `{a}` must use ArrowElectronKind::OneElectron (fishhook), not TwoElectron"
        )),
        (ElectronSource::AtomLonePair(s), ElectronSink::BondForm { from, to }) => {
            ensure_atom(atom_map, s, arrow_num)?;
            ensure_atom(atom_map, from, arrow_num)?;
            ensure_atom(atom_map, to, arrow_num)?;
            if from == to {
                return Err(format!(
                    "arrow #{arrow_num}: cannot form self-loop bond on atom `{from}`"
                ));
            }
            let other = if s == from {
                to
            } else if s == to {
                from
            } else {
                return Err(format!(
                    "arrow #{arrow_num}: lone pair on `{s}` cannot form a bond between unrelated atoms `{from}` and `{to}`"
                ));
            };
            *lp_electrons_used.entry(s).or_insert(0) += 2;
            *charge_delta.entry(s).or_insert(0) += 1;
            *charge_delta.entry(other).or_insert(0) -= 1;
            *pair_formed_orders
                .entry(canonical_pair(s, other))
                .or_insert(0) += 1;
            Ok(())
        }
        (ElectronSource::AtomLonePair(s), ElectronSink::Atom(t)) => {
            ensure_atom(atom_map, s, arrow_num)?;
            ensure_atom(atom_map, t, arrow_num)?;
            if s == t {
                return Err(format!(
                    "arrow #{arrow_num}: self-arrow on atom `{s}` has no chemical effect"
                ));
            }
            // Curved arrow from a lone pair on `s` to another atom `t` forms covalent bond `s–t`.
            *lp_electrons_used.entry(s).or_insert(0) += 2;
            *charge_delta.entry(s).or_insert(0) += 1;
            *charge_delta.entry(t).or_insert(0) -= 1;
            *pair_formed_orders.entry(canonical_pair(s, t)).or_insert(0) += 1;
            Ok(())
        }
        (ElectronSource::BondPair(b_id), ElectronSink::Atom(t)) => {
            let bond = ensure_bond(bond_map, b_id, arrow_num)?;
            ensure_atom(atom_map, t, arrow_num)?;
            let donor_left = if t == bond.begin {
                bond.end
            } else if t == bond.end {
                bond.begin
            } else {
                return Err(format!(
                    "arrow #{arrow_num}: two-electron arrow from bond `{b_id}` ({}–{}) to non-endpoint atom `{t}` is ambiguous; use ElectronSink::BondForm {{ from, to }}",
                    bond.begin, bond.end
                ));
            };
            *bond_cleaved_orders.entry(b_id).or_insert(0) += 1;
            *charge_delta.entry(donor_left).or_insert(0) += 1;
            *charge_delta.entry(t).or_insert(0) -= 1;
            Ok(())
        }
        (ElectronSource::BondPair(b_id), ElectronSink::BondForm { from, to }) => {
            let bond = ensure_bond(bond_map, b_id, arrow_num)?;
            ensure_atom(atom_map, from, arrow_num)?;
            ensure_atom(atom_map, to, arrow_num)?;
            if from == to {
                return Err(format!(
                    "arrow #{arrow_num}: cannot form self-loop bond on atom `{from}`"
                ));
            }
            let src_pair = canonical_pair(bond.begin, bond.end);
            let dst_pair = canonical_pair(from, to);
            if src_pair == dst_pair {
                return Err(format!(
                    "arrow #{arrow_num}: pushing bond `{b_id}` onto itself is a no-op"
                ));
            }
            let Some((pivot, new_partner)) = shared_pivot((bond.begin, bond.end), (from, to))
            else {
                return Err(format!(
                    "arrow #{arrow_num}: bond `{b_id}` ({}–{}) shares no pivot atom with target bond ({from}–{to})",
                    bond.begin, bond.end
                ));
            };
            let leaving_end = if bond.begin == pivot {
                bond.end
            } else {
                bond.begin
            };
            *bond_cleaved_orders.entry(b_id).or_insert(0) += 1;
            *pair_formed_orders.entry(dst_pair).or_insert(0) += 1;
            *charge_delta.entry(leaving_end).or_insert(0) += 1;
            *charge_delta.entry(new_partner).or_insert(0) -= 1;
            Ok(())
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn process_one_electron_arrow(
    arrow_num: usize,
    arrow: MechanismArrow,
    atom_map: &BTreeMap<AtomId, &SceneAtom>,
    bond_map: &BTreeMap<BondId, &SceneBond>,
    charge_delta: &mut BTreeMap<AtomId, i32>,
    radical_delta: &mut BTreeMap<AtomId, i32>,
    lp_one_electron_removals: &mut BTreeMap<AtomId, u32>,
    radical_electrons_used: &mut BTreeMap<AtomId, u32>,
    fishhook_bond_cleave: &mut BTreeMap<BondId, (u32, u32)>,
    fishhook_bond_form: &mut BTreeMap<(AtomId, AtomId), (u32, u32)>,
    set_incoming: &mut BTreeMap<AtomId, u32>,
) -> Result<(), String> {
    match (arrow.source, arrow.sink) {
        (ElectronSource::BondPair(b_id), ElectronSink::Atom(t)) => {
            let bond = ensure_bond(bond_map, b_id, arrow_num)?;
            ensure_atom(atom_map, t, arrow_num)?;
            let entry = fishhook_bond_cleave.entry(b_id).or_insert((0, 0));
            if t == bond.begin {
                entry.0 += 1;
            } else if t == bond.end {
                entry.1 += 1;
            } else {
                return Err(format!(
                    "arrow #{arrow_num}: fishhook arrow from bond `{b_id}` ({}–{}) must terminate at one of its endpoints or a pivot-adjacent BondForm, not `{t}`",
                    bond.begin, bond.end
                ));
            }
            // The endpoint keeps its 1 owned electron as an unpaired radical electron (Δq = 0).
            *radical_delta.entry(t).or_insert(0) += 1;
            Ok(())
        }
        (ElectronSource::BondPair(b_id), ElectronSink::BondForm { from, to }) => {
            let bond = ensure_bond(bond_map, b_id, arrow_num)?;
            ensure_atom(atom_map, from, arrow_num)?;
            ensure_atom(atom_map, to, arrow_num)?;
            if from == to {
                return Err(format!(
                    "arrow #{arrow_num}: cannot form self-loop bond on atom `{from}`"
                ));
            }
            let src_pair = canonical_pair(bond.begin, bond.end);
            let dst_pair = canonical_pair(from, to);
            if src_pair == dst_pair {
                return Err(format!(
                    "arrow #{arrow_num}: pushing bond `{b_id}` onto itself is a no-op"
                ));
            }
            let Some((pivot, _other)) = shared_pivot((bond.begin, bond.end), (from, to)) else {
                return Err(format!(
                    "arrow #{arrow_num}: fishhook from bond `{b_id}` ({}–{}) shares no pivot atom with target bond ({from}–{to})",
                    bond.begin, bond.end
                ));
            };
            let cleave_entry = fishhook_bond_cleave.entry(b_id).or_insert((0, 0));
            if pivot == bond.begin {
                cleave_entry.0 += 1;
            } else {
                cleave_entry.1 += 1;
            }
            let form_entry = fishhook_bond_form.entry(dst_pair).or_insert((0, 0));
            if pivot == dst_pair.0 {
                form_entry.0 += 1;
            } else {
                form_entry.1 += 1;
            }
            // Pivot owned 1 e⁻ in old bond and owns 1 e⁻ in new bond: Δq = 0, Δrad = 0.
            Ok(())
        }
        (ElectronSource::AtomRadical(s), ElectronSink::BondForm { from, to }) => {
            ensure_atom(atom_map, s, arrow_num)?;
            ensure_atom(atom_map, from, arrow_num)?;
            ensure_atom(atom_map, to, arrow_num)?;
            if from == to {
                return Err(format!(
                    "arrow #{arrow_num}: cannot form self-loop bond on atom `{from}`"
                ));
            }
            if s != from && s != to {
                return Err(format!(
                    "arrow #{arrow_num}: radical on `{s}` cannot form a bond between unrelated atoms `{from}` and `{to}`"
                ));
            }
            let dst_pair = canonical_pair(from, to);
            let form_entry = fishhook_bond_form.entry(dst_pair).or_insert((0, 0));
            if s == dst_pair.0 {
                form_entry.0 += 1;
            } else {
                form_entry.1 += 1;
            }
            *radical_electrons_used.entry(s).or_insert(0) += 1;
            *radical_delta.entry(s).or_insert(0) -= 1;
            Ok(())
        }
        (ElectronSource::AtomRadical(s), ElectronSink::Atom(t)) => {
            ensure_atom(atom_map, s, arrow_num)?;
            ensure_atom(atom_map, t, arrow_num)?;
            if s == t {
                return Err(format!(
                    "arrow #{arrow_num}: self-arrow on atom `{s}` has no chemical effect"
                ));
            }
            // Single-electron transfer (SET) from radical `s` to atom `t`.
            *radical_electrons_used.entry(s).or_insert(0) += 1;
            *radical_delta.entry(s).or_insert(0) -= 1;
            *charge_delta.entry(s).or_insert(0) += 1;
            *charge_delta.entry(t).or_insert(0) -= 1;
            *set_incoming.entry(t).or_insert(0) += 1;
            Ok(())
        }
        (ElectronSource::AtomLonePair(s), ElectronSink::Atom(t)) => {
            ensure_atom(atom_map, s, arrow_num)?;
            ensure_atom(atom_map, t, arrow_num)?;
            if s == t {
                return Err(format!(
                    "arrow #{arrow_num}: self-arrow on atom `{s}` has no chemical effect"
                ));
            }
            // Single-electron transfer (SET) out of a lone pair on `s` onto `t`.
            // Multiple 1e⁻ fishhooks from the same lone pair are resolved modulo 2 in the caller.
            *lp_one_electron_removals.entry(s).or_insert(0) += 1;
            *charge_delta.entry(s).or_insert(0) += 1;
            *charge_delta.entry(t).or_insert(0) -= 1;
            *set_incoming.entry(t).or_insert(0) += 1;
            Ok(())
        }
        (ElectronSource::AtomLonePair(s), ElectronSink::BondForm { from, to }) => {
            ensure_atom(atom_map, s, arrow_num)?;
            ensure_atom(atom_map, from, arrow_num)?;
            ensure_atom(atom_map, to, arrow_num)?;
            if from == to {
                return Err(format!(
                    "arrow #{arrow_num}: cannot form self-loop bond on atom `{from}`"
                ));
            }
            if s != from && s != to {
                return Err(format!(
                    "arrow #{arrow_num}: lone pair on `{s}` cannot form a bond between unrelated atoms `{from}` and `{to}`"
                ));
            }
            let dst_pair = canonical_pair(from, to);
            let form_entry = fishhook_bond_form.entry(dst_pair).or_insert((0, 0));
            if s == dst_pair.0 {
                form_entry.0 += 1;
            } else {
                form_entry.1 += 1;
            }
            // Pulls 1 e⁻ out of a lone pair on `s` into the bond; net LP consumption and
            // remaining radical count are resolved modulo 2 across all fishhooks from `s`.
            *lp_one_electron_removals.entry(s).or_insert(0) += 1;
            Ok(())
        }
    }
}

fn ensure_atom(
    atom_map: &BTreeMap<AtomId, &SceneAtom>,
    id: AtomId,
    arrow_num: usize,
) -> Result<(), String> {
    if atom_map.contains_key(&id) {
        Ok(())
    } else {
        Err(format!(
            "arrow #{arrow_num}: references unknown atom `{id}`"
        ))
    }
}

fn ensure_bond<'a>(
    bond_map: &'a BTreeMap<BondId, &'a SceneBond>,
    id: BondId,
    arrow_num: usize,
) -> Result<&'a SceneBond, String> {
    bond_map
        .get(&id)
        .copied()
        .ok_or_else(|| format!("arrow #{arrow_num}: references unknown bond `{id}`"))
}

fn canonical_pair(a: AtomId, b: AtomId) -> (AtomId, AtomId) {
    if a <= b { (a, b) } else { (b, a) }
}

/// Returns `(pivot, other_endpoint_of_dst)` if unordered pairs `src` and `dst` share exactly
/// one common atom.
fn shared_pivot(src: (AtomId, AtomId), dst: (AtomId, AtomId)) -> Option<(AtomId, AtomId)> {
    let (u, v) = src;
    let (a, b) = dst;
    let a_in_src = a == u || a == v;
    let b_in_src = b == u || b == v;
    match (a_in_src, b_in_src) {
        (true, false) => Some((a, b)),
        (false, true) => Some((b, a)),
        _ => None,
    }
}

fn is_in_5_membered_aromatic_ring(
    arom_adj: &BTreeMap<AtomId, Vec<AtomId>>,
    start: AtomId,
) -> bool {
    let Some(n1) = arom_adj.get(&start) else {
        return false;
    };
    if n1.len() < 2 {
        return false;
    }
    for &a in n1 {
        let Some(n2) = arom_adj.get(&a) else {
            continue;
        };
        for &b in n2 {
            if b == start {
                continue;
            }
            let Some(n3) = arom_adj.get(&b) else {
                continue;
            };
            for &c in n3 {
                if c == start || c == a {
                    continue;
                }
                let Some(n4) = arom_adj.get(&c) else {
                    continue;
                };
                for &d in n4 {
                    if d == start || d == a || d == b {
                        continue;
                    }
                    if arom_adj.get(&d).is_some_and(|n5| n5.contains(&start)) {
                        return true;
                    }
                }
            }
        }
    }
    false
}

/// Computes effective Kekule covalent bond-order sums per atom, properly handling fused aromatic
/// bridgehead carbons (3 aromatic bonds -> 4) and 5-membered aromatic heteroatoms (furan O,
/// pyrrole N, thiophene S, phosphole P -> `arom_count`).
fn effective_bond_orders(atoms: &[SceneAtom], bonds: &[SceneBond]) -> BTreeMap<AtomId, u32> {
    let mut non_arom: BTreeMap<AtomId, u32> = BTreeMap::new();
    let mut arom_count: BTreeMap<AtomId, u32> = BTreeMap::new();
    let mut arom_adj: BTreeMap<AtomId, Vec<AtomId>> = BTreeMap::new();

    for bond in bonds {
        match bond.order {
            BondOrder::Single => {
                *non_arom.entry(bond.begin).or_insert(0) += 1;
                *non_arom.entry(bond.end).or_insert(0) += 1;
            }
            BondOrder::Double => {
                *non_arom.entry(bond.begin).or_insert(0) += 2;
                *non_arom.entry(bond.end).or_insert(0) += 2;
            }
            BondOrder::Triple => {
                *non_arom.entry(bond.begin).or_insert(0) += 3;
                *non_arom.entry(bond.end).or_insert(0) += 3;
            }
            BondOrder::Quadruple => {
                *non_arom.entry(bond.begin).or_insert(0) += 4;
                *non_arom.entry(bond.end).or_insert(0) += 4;
            }
            BondOrder::Aromatic => {
                *arom_count.entry(bond.begin).or_insert(0) += 1;
                *arom_count.entry(bond.end).or_insert(0) += 1;
                arom_adj.entry(bond.begin).or_default().push(bond.end);
                arom_adj.entry(bond.end).or_default().push(bond.begin);
            }
        }
    }

    let mut out = BTreeMap::new();
    for atom in atoms {
        let na = non_arom.get(&atom.id).copied().unwrap_or(0);
        let ac = arom_count.get(&atom.id).copied().unwrap_or(0);
        let arom_contrib = if ac == 0 {
            0
        } else if ac >= 2
            && matches!(atom.element.trim(), "N" | "O" | "S" | "P")
            && is_in_5_membered_aromatic_ring(&arom_adj, atom.id)
        {
            ac
        } else {
            (ac * 3) / 2
        };
        out.insert(atom.id, na + arom_contrib);
    }
    out
}

fn discrete_bond_order(order: BondOrder) -> Option<u32> {
    match order {
        BondOrder::Single => Some(1),
        BondOrder::Double => Some(2),
        BondOrder::Triple => Some(3),
        BondOrder::Quadruple => Some(4),
        BondOrder::Aromatic => None,
    }
}

fn bond_order_from_u32(order: u32) -> Option<BondOrder> {
    match order {
        1 => Some(BondOrder::Single),
        2 => Some(BondOrder::Double),
        3 => Some(BondOrder::Triple),
        4 => Some(BondOrder::Quadruple),
        _ => None,
    }
}

fn main_group_valence_electrons(element: &str) -> Option<u8> {
    match element {
        "H" | "D" | "T" | "Li" | "Na" | "K" | "Rb" | "Cs" => Some(1),
        "Be" | "Mg" | "Ca" | "Sr" | "Ba" => Some(2),
        "B" | "Al" | "Ga" | "In" => Some(3),
        "C" | "Si" | "Ge" | "Sn" => Some(4),
        "N" | "P" | "As" | "Sb" => Some(5),
        "O" | "S" | "Se" | "Te" => Some(6),
        "F" | "Cl" | "Br" | "I" | "At" => Some(7),
        "He" | "Ne" | "Ar" | "Kr" | "Xe" => Some(8),
        _ => None,
    }
}

fn max_valence_shell_electrons(element: &str) -> Option<u8> {
    match element {
        "H" | "D" | "T" | "He" => Some(2),
        "B" | "C" | "N" | "O" | "F" | "Ne" => Some(8),
        "Si" | "P" | "S" | "Se" | "As" | "Ge" => Some(12),
        "Cl" | "Br" | "I" | "At" => Some(14),
        _ => None,
    }
}

fn initial_attached_h(atom: &SceneAtom, initial_bo: u32) -> u32 {
    if atom.implicit_h > 0 || atom.explicit_h > 0 {
        u32::from(atom.implicit_h).saturating_add(u32::from(atom.explicit_h))
    } else {
        inferred_implicit_h(
            atom.element.trim(),
            initial_bo,
            atom.formal_charge,
            atom.radical_electrons,
        )
    }
}

fn inferred_implicit_h(
    element: &str,
    effective_bo: u32,
    formal_charge: i8,
    radical_electrons: u8,
) -> u32 {
    let used = effective_bo.saturating_add(u32::from(radical_electrons));
    let q = i32::from(formal_charge);
    match element {
        "C" | "Si" => {
            let target = (4 - q.abs()).max(0) as u32;
            target.saturating_sub(used)
        }
        "B" => {
            let target = (3 - q).max(0) as u32;
            target.saturating_sub(used)
        }
        "N" => {
            let target = (3 + q).max(0) as u32;
            target.saturating_sub(used)
        }
        "P" => {
            let allowed: &[u32] = match q {
                0 => &[3, 5],
                1 => &[4],
                -1 => &[2],
                _ => &[],
            };
            allowed
                .iter()
                .copied()
                .find(|&v| v >= used)
                .map_or(0, |v| v - used)
        }
        "O" => {
            let target = (2 + q).max(0) as u32;
            target.saturating_sub(used)
        }
        "S" | "Se" => {
            let allowed: &[u32] = match q {
                0 => &[2, 4, 6],
                1 => &[3, 5],
                -1 => &[1],
                _ => &[],
            };
            allowed
                .iter()
                .copied()
                .find(|&v| v >= used)
                .map_or(0, |v| v - used)
        }
        "F" | "Cl" | "Br" | "I" | "At" => match q {
            0 => 1u32.saturating_sub(used),
            1 => 2u32.saturating_sub(used),
            _ => 0,
        },
        _ => 0,
    }
}

/// Identifies neutral 2-connected `N` atoms inside 5-membered all-aromatic cycles (e.g., pyrrole,
/// indole) whose lone pair completes Hückel's 6π sextet and therefore carry 1 implicit NH when
/// imported from aromatic graphs with `implicit_h == 0`.
fn infer_pyrrolic_aromatic_nh(atoms: &[SceneAtom], bonds: &[SceneBond]) -> BTreeSet<AtomId> {
    let atom_map: BTreeMap<AtomId, &SceneAtom> = atoms.iter().map(|a| (a.id, a)).collect();
    let mut total_deg: BTreeMap<AtomId, usize> = BTreeMap::new();
    let mut arom_adj: BTreeMap<AtomId, Vec<AtomId>> = BTreeMap::new();
    for b in bonds {
        *total_deg.entry(b.begin).or_insert(0) += 1;
        *total_deg.entry(b.end).or_insert(0) += 1;
        if b.order == BondOrder::Aromatic {
            arom_adj.entry(b.begin).or_default().push(b.end);
            arom_adj.entry(b.end).or_default().push(b.begin);
        }
    }
    if arom_adj.len() < 5 {
        return BTreeSet::new();
    }
    for nbrs in arom_adj.values_mut() {
        nbrs.sort();
        nbrs.dedup();
    }

    let mut cycles: BTreeSet<[AtomId; 5]> = BTreeSet::new();
    let nodes: Vec<AtomId> = arom_adj.keys().copied().collect();
    for &v0 in &nodes {
        let Some(n0) = arom_adj.get(&v0) else { continue };
        for &v1 in n0 {
            if v1 <= v0 {
                continue;
            }
            let Some(n1) = arom_adj.get(&v1) else { continue };
            for &v2 in n1 {
                if v2 <= v0 || v2 == v1 {
                    continue;
                }
                let Some(n2) = arom_adj.get(&v2) else { continue };
                for &v3 in n2 {
                    if v3 <= v0 || v3 == v1 || v3 == v2 {
                        continue;
                    }
                    let Some(n3) = arom_adj.get(&v3) else { continue };
                    for &v4 in n3 {
                        if v4 <= v0 || v4 == v1 || v4 == v2 || v4 == v3 || v4 <= v1 {
                            continue;
                        }
                        if n0.contains(&v4) {
                            let mut cyc = [v0, v1, v2, v3, v4];
                            cyc.sort();
                            cycles.insert(cyc);
                        }
                    }
                }
            }
        }
    }

    let mut out = BTreeSet::new();
    for cyc in cycles {
        let mut fixed_pi = 0usize;
        let mut candidate_n = Vec::new();
        let mut ok = true;
        for aid in cyc {
            let Some(a) = atom_map.get(&aid) else {
                ok = false;
                break;
            };
            if out.contains(&aid) {
                fixed_pi += 2;
                continue;
            }
            let h_sum = a.implicit_h.saturating_add(a.explicit_h);
            let deg = total_deg.get(&aid).copied().unwrap_or(0);
            match (a.element.trim(), a.formal_charge, deg, h_sum) {
                ("C" | "Si", _, _, _) => fixed_pi += 1,
                ("O" | "S" | "Se", 0, 2, 0) => fixed_pi += 2,
                ("N", 0, 2, 0) if a.radical_electrons == 0 => candidate_n.push(aid),
                ("N", _, _, _) => fixed_pi += 2,
                _ => {
                    ok = false;
                    break;
                }
            }
        }
        if ok && !candidate_n.is_empty() && fixed_pi + candidate_n.len() < 6 {
            let needed = (6 - fixed_pi - candidate_n.len()).min(candidate_n.len());
            for aid in candidate_n.into_iter().take(needed) {
                out.insert(aid);
            }
        }
    }
    out
}

/// Auto-Kekulizes connected components of `BondOrder::Aromatic` bonds prior to curved-arrow
/// electron accounting, selecting the Kekulé resonance contributor most compatible with `arrows`
/// (preferring `Double` on aromatic bonds pushed as `ElectronSource::BondPair` and `Single` on
/// aromatic bonds incremented via `ElectronSink::BondForm`).
fn auto_kekulize_for_mechanism(
    scene: &SceneGraph,
    arrows: &[MechanismArrow],
    attached_h: &BTreeMap<AtomId, u32>,
) -> (SceneGraph, Vec<String>) {
    if !scene.bonds.iter().any(|b| b.order == BondOrder::Aromatic) {
        return (scene.clone(), Vec::new());
    }

    let atom_map: BTreeMap<AtomId, &SceneAtom> = scene.atoms.iter().map(|a| (a.id, a)).collect();

    // Score preferences per canonical aromatic atom pair based on `arrows`:
    // +100 if pushed as a BondPair source (must be Double so cleaving 1 π-pair leaves a σ-bond),
    // -50  if targeted by BondForm (prefer Single so adding 1 π-pair forms Double, not Triple).
    let mut pair_pref: BTreeMap<(AtomId, AtomId), i32> = BTreeMap::new();
    let mut bond_by_id: BTreeMap<BondId, (AtomId, AtomId)> = BTreeMap::new();
    for b in &scene.bonds {
        if b.order == BondOrder::Aromatic {
            bond_by_id.insert(b.id, canonical_pair(b.begin, b.end));
        }
    }
    for arrow in arrows {
        if let ElectronSource::BondPair(bid) = arrow.source
            && let Some(&pair) = bond_by_id.get(&bid)
        {
            *pair_pref.entry(pair).or_insert(0) += 100;
        }
        if let ElectronSink::BondForm { from, to } = arrow.sink {
            let pair = canonical_pair(from, to);
            if bond_by_id.values().any(|&p| p == pair) {
                *pair_pref.entry(pair).or_insert(0) -= 50;
            }
        }
    }

    // Build aromatic adjacency and count sigma + localized extra orders per atom.
    let mut arom_adj: BTreeMap<AtomId, Vec<AtomId>> = BTreeMap::new();
    let mut sigma_and_localized: BTreeMap<AtomId, u32> = BTreeMap::new();
    for b in &scene.bonds {
        match b.order {
            BondOrder::Aromatic => {
                *sigma_and_localized.entry(b.begin).or_insert(0) += 1;
                *sigma_and_localized.entry(b.end).or_insert(0) += 1;
                arom_adj.entry(b.begin).or_default().push(b.end);
                arom_adj.entry(b.end).or_default().push(b.begin);
            }
            BondOrder::Single => {
                *sigma_and_localized.entry(b.begin).or_insert(0) += 1;
                *sigma_and_localized.entry(b.end).or_insert(0) += 1;
            }
            BondOrder::Double => {
                *sigma_and_localized.entry(b.begin).or_insert(0) += 2;
                *sigma_and_localized.entry(b.end).or_insert(0) += 2;
            }
            BondOrder::Triple => {
                *sigma_and_localized.entry(b.begin).or_insert(0) += 3;
                *sigma_and_localized.entry(b.end).or_insert(0) += 3;
            }
            BondOrder::Quadruple => {
                *sigma_and_localized.entry(b.begin).or_insert(0) += 4;
                *sigma_and_localized.entry(b.end).or_insert(0) += 4;
            }
        }
    }
    for nbrs in arom_adj.values_mut() {
        nbrs.sort();
        nbrs.dedup();
    }

    let mut out_scene = scene.clone();
    let mut diagnostics = Vec::new();
    let mut seen: BTreeSet<AtomId> = BTreeSet::new();
    let mut double_pairs: BTreeSet<(AtomId, AtomId)> = BTreeSet::new();
    let mut kekulized_atoms: BTreeSet<AtomId> = BTreeSet::new();

    for &root in arom_adj.keys() {
        if !seen.insert(root) {
            continue;
        }
        let mut comp = vec![root];
        let mut q_idx = 0;
        while let Some(&curr) = comp.get(q_idx) {
            q_idx += 1;
            if let Some(nbrs) = arom_adj.get(&curr) {
                for &nxt in nbrs {
                    if seen.insert(nxt) {
                        comp.push(nxt);
                    }
                }
            }
        }
        if comp.len() > 256 {
            continue;
        }

        // Determine which atoms in `comp` need a π double bond (`need_pi == 1`).
        let mut open_atoms: BTreeSet<AtomId> = BTreeSet::new();
        let mut valid_comp = true;
        for &aid in &comp {
            let Some(atom) = atom_map.get(&aid) else {
                valid_comp = false;
                break;
            };
            let used = sigma_and_localized.get(&aid).copied().unwrap_or(0)
                + attached_h.get(&aid).copied().unwrap_or(0)
                + u32::from(atom.radical_electrons);
            let q = i32::from(atom.formal_charge);
            let need = match atom.element.trim() {
                "C" | "Si" => (4 - q.abs()) - (used as i32),
                "N" | "P" | "As" => (3 + q) - (used as i32),
                "O" | "S" | "Se" => (2 + q) - (used as i32),
                "B" => (3 - q) - (used as i32),
                _ => {
                    valid_comp = false;
                    break;
                }
            };
            match need {
                0 => {}
                1 => {
                    open_atoms.insert(aid);
                }
                _ => {
                    valid_comp = false;
                    break;
                }
            }
        }
        if !valid_comp || !open_atoms.len().is_multiple_of(2) {
            continue;
        }

        let mut best_matching: Option<(i32, BTreeSet<(AtomId, AtomId)>)> = None;
        let mut cur_matching: BTreeSet<(AtomId, AtomId)> = BTreeSet::new();
        let mut budget = 4_000usize;
        let has_prefs = comp.iter().any(|&u| {
            arom_adj.get(&u).is_some_and(|ns| {
                ns.iter()
                    .any(|&v| pair_pref.get(&canonical_pair(u, v)).copied().unwrap_or(0) != 0)
            })
        });

        search_kekule_matching(
            &arom_adj,
            &pair_pref,
            &mut open_atoms,
            &mut cur_matching,
            0,
            has_prefs,
            &mut budget,
            &mut best_matching,
        );

        if let Some((_, matched)) = best_matching {
            for &aid in &comp {
                kekulized_atoms.insert(aid);
            }
            double_pairs.extend(matched);
        }
    }

    if kekulized_atoms.is_empty() {
        return (out_scene, diagnostics);
    }

    let mut kekulized_bond_count = 0usize;
    for bond in &mut out_scene.bonds {
        if bond.order == BondOrder::Aromatic
            && kekulized_atoms.contains(&bond.begin)
            && kekulized_atoms.contains(&bond.end)
        {
            let pair = canonical_pair(bond.begin, bond.end);
            bond.order = if double_pairs.contains(&pair) {
                BondOrder::Double
            } else {
                BondOrder::Single
            };
            kekulized_bond_count += 1;
        }
    }
    if kekulized_bond_count > 0 {
        // Persist frozen hydrogen counts on Kekulized atoms (e.g., pyrrolic NH) so downstream
        // stages see identical molecular formulas.
        for atom in &mut out_scene.atoms {
            if kekulized_atoms.contains(&atom.id)
                && atom.implicit_h == 0
                && atom.explicit_h == 0
                && let Some(&h) = attached_h.get(&atom.id)
                && h > 0
                && let Ok(h_u8) = u8::try_from(h)
            {
                atom.implicit_h = h_u8;
            }
        }
        diagnostics.push(format!(
            "Auto-Kekulized {kekulized_bond_count} aromatic bond(s) into discrete single/double bonds"
        ));
    }

    (out_scene, diagnostics)
}

#[allow(clippy::too_many_arguments)]
fn search_kekule_matching(
    arom_adj: &BTreeMap<AtomId, Vec<AtomId>>,
    pair_pref: &BTreeMap<(AtomId, AtomId), i32>,
    open: &mut BTreeSet<AtomId>,
    current: &mut BTreeSet<(AtomId, AtomId)>,
    score: i32,
    explore_alternatives: bool,
    budget: &mut usize,
    best: &mut Option<(i32, BTreeSet<(AtomId, AtomId)>)>,
) {
    if open.is_empty() {
        if best.as_ref().is_none_or(|(best_s, _)| score > *best_s) {
            *best = Some((score, current.clone()));
        }
        return;
    }
    if *budget == 0 || (!explore_alternatives && best.is_some()) {
        return;
    }
    *budget -= 1;

    // Pick the most constrained open atom first; sort candidate neighbors by descending preference.
    let mut pick: Option<(AtomId, Vec<AtomId>)> = None;
    for &u in open.iter() {
        let mut partners: Vec<AtomId> = arom_adj
            .get(&u)
            .map(|ns| ns.iter().copied().filter(|n| open.contains(n)).collect())
            .unwrap_or_default();
        if partners.is_empty() {
            return;
        }
        if pick
            .as_ref()
            .is_none_or(|(_, best_p)| partners.len() < best_p.len())
        {
            partners.sort_by(|&a, &b| {
                let sa = pair_pref.get(&canonical_pair(u, a)).copied().unwrap_or(0);
                let sb = pair_pref.get(&canonical_pair(u, b)).copied().unwrap_or(0);
                sb.cmp(&sa).then_with(|| a.cmp(&b))
            });
            pick = Some((u, partners));
            if pick.as_ref().is_some_and(|(_, p)| p.len() == 1) {
                break;
            }
        }
    }
    let Some((u, partners)) = pick else {
        return;
    };

    open.remove(&u);
    for v in partners {
        let pair = canonical_pair(u, v);
        let delta = pair_pref.get(&pair).copied().unwrap_or(0);
        open.remove(&v);
        current.insert(pair);
        search_kekule_matching(
            arom_adj,
            pair_pref,
            open,
            current,
            score + delta,
            explore_alternatives,
            budget,
            best,
        );
        current.remove(&pair);
        open.insert(v);
        if !explore_alternatives && best.is_some() {
            break;
        }
    }
    open.insert(u);
}

/// Clears stale `SolidWedge` / `HashedWedge` stereobonds and tetrahedral `(R)/(S)` CIP labels on
/// atoms that have planarized into $sp^2$ or $sp$ centers (alkene/alkyne/imine/carbonyl endpoints,
/// sextet carbocations, and 3-coordinate carbon radicals).
fn clear_planarized_wedge_stereo(
    scene: &mut SceneGraph,
    final_bo: &BTreeMap<AtomId, u32>,
    attached_h: &BTreeMap<AtomId, u32>,
    diagnostics: &mut Vec<String>,
) {
    let mut has_multiple_bond: BTreeSet<AtomId> = BTreeSet::new();
    let mut heavy_degree: BTreeMap<AtomId, usize> = BTreeMap::new();
    for b in &scene.bonds {
        *heavy_degree.entry(b.begin).or_insert(0) += 1;
        *heavy_degree.entry(b.end).or_insert(0) += 1;
        if matches!(
            b.order,
            BondOrder::Double | BondOrder::Triple | BondOrder::Quadruple | BondOrder::Aromatic
        ) {
            has_multiple_bond.insert(b.begin);
            has_multiple_bond.insert(b.end);
        }
    }

    let mut planar_centers: BTreeSet<AtomId> = has_multiple_bond;
    for atom in &mut scene.atoms {
        let elem = atom.element.trim();
        let bo = final_bo.get(&atom.id).copied().unwrap_or(0);
        let h_cnt = attached_h.get(&atom.id).copied().unwrap_or(0);
        let b_total = bo + h_cnt;
        let is_sextet_carbocation =
            matches!(elem, "C" | "B") && atom.formal_charge > 0 && atom.radical_electrons == 0 && b_total <= 3;
        let is_planar_radical =
            elem == "C" && atom.formal_charge == 0 && atom.radical_electrons >= 1 && b_total <= 3;
        if is_sextet_carbocation || is_planar_radical {
            planar_centers.insert(atom.id);
        }
        if planar_centers.contains(&atom.id)
            && matches!(atom.cip.as_deref(), Some("R" | "S" | "r" | "s"))
        {
            atom.cip = None;
        }
    }

    for bond in &mut scene.bonds {
        if !matches!(bond.stereo, BondStereo::SolidWedge | BondStereo::HashedWedge) {
            continue;
        }
        let begin_planar = planar_centers.contains(&bond.begin);
        let end_planar_from_terminal = planar_centers.contains(&bond.end)
            && heavy_degree.get(&bond.begin).copied().unwrap_or(0) <= 1;
        if bond.order != BondOrder::Single || begin_planar || end_planar_from_terminal {
            bond.stereo = BondStereo::None;
            diagnostics.push(format!(
                "Cleared stale wedge stereochemistry on planarized center ({}–{})",
                bond.begin, bond.end
            ));
        }
    }
}

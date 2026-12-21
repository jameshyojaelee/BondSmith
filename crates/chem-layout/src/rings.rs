//! Smallest-ring perception (3..=8 membered cycles) for inward double-bond placement & mitering.

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use chem_model::{AtomId, BondId, SceneBond};

/// Perceived minimal cycle of size `3..=8` containing a set of atoms and bonds.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RingCycle {
    pub atoms: Vec<AtomId>,
    pub bonds: Vec<BondId>,
}

/// Finds all minimal rings of size `3..=8` (one shortest cycle per bond, deduplicated by atom set).
#[must_use]
pub fn find_small_rings(bonds: &[SceneBond]) -> Vec<RingCycle> {
    let mut adj: BTreeMap<AtomId, Vec<(AtomId, BondId)>> = BTreeMap::new();
    for b in bonds {
        adj.entry(b.begin).or_default().push((b.end, b.id));
        adj.entry(b.end).or_default().push((b.begin, b.id));
    }

    let mut seen_sets: BTreeSet<Vec<AtomId>> = BTreeSet::new();
    let mut rings = Vec::new();

    for seed in bonds {
        if let Some((path_atoms, path_bonds)) = shortest_alt_path(&adj, seed.begin, seed.end, seed.id, 7)
        {
            if path_atoms.len() < 3 {
                continue;
            }
            let mut key = path_atoms.clone();
            key.sort();
            if seen_sets.insert(key) {
                let mut cycle_bonds = path_bonds;
                cycle_bonds.push(seed.id);
                rings.push(RingCycle {
                    atoms: path_atoms,
                    bonds: cycle_bonds,
                });
            }
        }
    }

    // Sort smaller rings first (5/6-membered preferred over 7/8-membered when fused).
    rings.sort_by_key(|r| r.atoms.len());
    rings
}

fn shortest_alt_path(
    adj: &BTreeMap<AtomId, Vec<(AtomId, BondId)>>,
    start: AtomId,
    goal: AtomId,
    excluded_bond: BondId,
    max_edges: usize,
) -> Option<(Vec<AtomId>, Vec<BondId>)> {
    let mut queue: VecDeque<(AtomId, Vec<AtomId>, Vec<BondId>)> = VecDeque::new();
    let mut visited: BTreeSet<AtomId> = BTreeSet::new();
    visited.insert(start);
    queue.push_back((start, vec![start], Vec::new()));

    while let Some((curr, atoms, used_bonds)) = queue.pop_front() {
        if used_bonds.len() >= max_edges {
            continue;
        }
        let Some(neighbors) = adj.get(&curr) else {
            continue;
        };
        for &(next, bid) in neighbors {
            if bid == excluded_bond {
                continue;
            }
            if next == goal {
                let mut out_atoms = atoms;
                out_atoms.push(goal);
                let mut out_bonds = used_bonds;
                out_bonds.push(bid);
                return Some((out_atoms, out_bonds));
            }
            if visited.insert(next) {
                let mut next_atoms = atoms.clone();
                next_atoms.push(next);
                let mut next_bonds = used_bonds.clone();
                next_bonds.push(bid);
                queue.push_back((next, next_atoms, next_bonds));
            }
        }
    }
    None
}

//! 2D drawings from SMILES, and SMILES from drawings, without RDKit.
//!
//! The browser build uses this where the native apps call RDKit + CoordGen. Rings are regular
//! polygons fused edge to edge (bridged systems are relaxed from two starting shapes), chains
//! zigzag at 120 degrees, double-bond geometry and wedges follow the SMILES, and overlapping
//! branches are flipped about single bonds.

use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_3, PI, TAU};

use super::{
    ELEMENTS, IMPLICIT, Mol, SceneReader, missing_h, mol_from_scene, parse_smiles, read_wedges,
    same_parity, write_smiles,
};
use crate::{AtomId, BondId, BondOrder, BondStereo, SceneAtom, SceneBond, SceneGraph};

type P = (f64, f64);

/// Larger molecules are laid out by a server-class tool or not at all: the clash search is
/// quadratic in the number of atoms.
const MAX_ATOMS: usize = 400;
/// Maximum input byte length accepted by [`scene_from_smiles`] before invoking SMILES parsing.
const MAX_SMILES_BYTES: usize = 8_192;

/// A drawing made by [`scene_from_smiles`].
#[derive(Clone, Debug)]
pub struct Depiction {
    pub scene: SceneGraph,
    /// Stereocenters and double bonds of the SMILES whose configuration the drawing leaves
    /// undefined (no wedge, crossed double bond). Never drawn the wrong way round.
    pub omitted_stereo: usize,
}

/// Draws `smiles` with bonds of `bond_len_pt`, or `None` when it cannot be read or
/// `bond_len_pt` is non-finite / out of valid drawing bounds (`1.0..=500.0 pt`).
#[must_use]
pub fn scene_from_smiles(smiles: &str, style_id: &str, bond_len_pt: f64) -> Option<Depiction> {
    if smiles.len() > MAX_SMILES_BYTES
        || !bond_len_pt.is_finite()
        || !(1.0..=500.0).contains(&bond_len_pt)
    {
        return None;
    }
    let mol = parse_smiles(smiles.trim())?;
    if mol.atoms.len() > MAX_ATOMS {
        return None;
    }
    let depiction = draw(mol, style_id, bond_len_pt).0;
    depiction.scene.validate().ok()?;
    Some(depiction)
}

/// The drawing of `mol`, and `mol` without the stereochemistry the drawing leaves undefined.
fn draw(mut mol: Mol, style_id: &str, bond_len_pt: f64) -> (Depiction, Mol) {
    let pos = layout(&mol);
    let wedges = assign_wedges(&mol, &pos);
    let undefined: BTreeSet<usize> = (0..mol.bonds.len())
        .filter(|&i| {
            let b = &mol.bonds[i];
            let at = |x: usize| Some(pos[x]);
            b.ez.is_some() && !drawn_as_wanted(&mol, b.a, b.b, at)
        })
        .collect();

    let mut scene = SceneGraph::new(style_id);
    let (cx, cy) = bounds_center(&pos);
    let id = |x: usize| AtomId(x as u64 + 1);
    for (x, atom) in mol.atoms.iter().enumerate() {
        let element = match atom.z {
            0 => "*",
            z => ELEMENTS[usize::from(z)],
        };
        let mut a = SceneAtom::new(
            id(x),
            element,
            (pos[x].0 - cx) * bond_len_pt,
            (pos[x].1 - cy) * bond_len_pt,
        );
        a.formal_charge = atom.charge;
        a.implicit_h = atom.h;
        a.isotope = (atom.isotope > 0).then_some(atom.isotope);
        if atom.radical {
            let used = mol.neighbors(x).map(|(_, order)| order).sum::<u8>() + atom.h;
            a.radical_electrons = missing_h(atom.z, atom.charge, used).map_or(1, |n| n.max(1));
        }
        scene.atoms.push(a);
    }
    for (i, bond) in mol.bonds.iter().enumerate() {
        let order = match bond.order {
            2 => BondOrder::Double,
            3 => BondOrder::Triple,
            4 => BondOrder::Quadruple,
            _ => BondOrder::Single,
        };
        let (begin, stereo) = match wedges.get(&i) {
            Some(&(narrow, true)) => (narrow, BondStereo::SolidWedge),
            Some(&(narrow, false)) => (narrow, BondStereo::HashedWedge),
            None if undefined.contains(&i) => (bond.a, BondStereo::Wavy),
            None => (bond.a, BondStereo::None),
        };
        let mut b = SceneBond::new(
            BondId(i as u64 + 1),
            id(begin),
            id(bond.other(begin)),
            order,
        );
        b.stereo = stereo;
        scene.bonds.push(b);
    }
    let shown: BTreeSet<usize> = wedges.values().map(|w| w.0).collect();
    let mut omitted_stereo = undefined.len();
    for i in undefined {
        mol.bonds[i].ez = None;
    }
    for (x, atom) in mol.atoms.iter_mut().enumerate() {
        if atom.chiral.is_some() && !shown.contains(&x) {
            atom.chiral = None;
            omitted_stereo += 1;
        }
    }
    let depiction = Depiction {
        scene,
        omitted_stereo,
    };
    (depiction, mol)
}

/// SMILES of a drawing, with stereochemistry. Valid but not in RDKit's canonical atom order.
/// `None` for generic atoms, unreadable labels or impossible valences.
#[must_use]
pub fn scene_to_smiles(scene: &SceneGraph) -> Option<String> {
    mol_from_scene(scene).map(|mol| write_smiles(&mol))
}

// ------------------------------------------------------------------------------------- vectors

fn add(a: P, b: P) -> P {
    (a.0 + b.0, a.1 + b.1)
}
fn sub(a: P, b: P) -> P {
    (a.0 - b.0, a.1 - b.1)
}
fn scale(a: P, k: f64) -> P {
    (a.0 * k, a.1 * k)
}
fn dist(a: P, b: P) -> f64 {
    (a.0 - b.0).hypot(a.1 - b.1)
}
fn cross(a: P, b: P) -> f64 {
    a.0 * b.1 - a.1 * b.0
}
fn angle(from: P, to: P) -> f64 {
    (to.1 - from.1).atan2(to.0 - from.0)
}
fn polar(theta: f64) -> P {
    (theta.cos(), theta.sin())
}
fn mean(points: impl Iterator<Item = P>) -> P {
    let (mut sum, mut n) = ((0.0, 0.0), 0.0_f64);
    for p in points {
        sum = add(sum, p);
        n += 1.0;
    }
    scale(sum, 1.0 / n.max(1.0))
}
/// `p` mirrored on the line through `a` and `b`.
fn mirror(p: P, a: P, b: P) -> P {
    let d = sub(b, a);
    let len2 = (d.0 * d.0 + d.1 * d.1).max(1e-12);
    let v = sub(p, a);
    let along = scale(d, (v.0 * d.0 + v.1 * d.1) / len2);
    add(a, sub(scale(along, 2.0), v))
}
fn bounds_center(pos: &[P]) -> P {
    let fold = |f: fn(&P) -> f64| {
        pos.iter()
            .map(f)
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| {
                (lo.min(v), hi.max(v))
            })
    };
    let ((x0, x1), (y0, y1)) = (fold(|p| p.0), fold(|p| p.1));
    ((x0 + x1) / 2.0, (y0 + y1) / 2.0)
}
/// Whether segments `a-b` and `c-d` cross strictly inside both.
fn segments_cross(a: P, b: P, c: P, d: P) -> bool {
    let side = |p: P, q: P, r: P| cross(sub(q, p), sub(r, p));
    side(a, b, c) * side(a, b, d) < -1e-9 && side(c, d, a) * side(c, d, b) < -1e-9
}

/// Badness of a layout: crossing bonds, atoms on top of each other, atoms on foreign bonds.
fn clashes(mol: &Mol, pos: &[P], atoms: &[usize]) -> f64 {
    let inside: BTreeSet<usize> = atoms.iter().copied().collect();
    let bonds: Vec<(usize, usize)> = mol
        .bonds
        .iter()
        .filter(|b| inside.contains(&b.a) && inside.contains(&b.b))
        .map(|b| (b.a, b.b))
        .collect();
    let mut bad = 0.0;
    for (i, &x) in atoms.iter().enumerate() {
        for &y in &atoms[i + 1..] {
            let d = dist(pos[x], pos[y]);
            if d < 0.8 && mol.bond_between(x, y).is_none() {
                bad += 1.0 + 4.0 * (0.8 - d);
            }
        }
    }
    for (i, &(a, b)) in bonds.iter().enumerate() {
        for &(c, d) in &bonds[i + 1..] {
            if a != c
                && a != d
                && b != c
                && b != d
                && segments_cross(pos[a], pos[b], pos[c], pos[d])
            {
                bad += 3.0;
            }
        }
        let axis = sub(pos[b], pos[a]);
        let len2 = (axis.0 * axis.0 + axis.1 * axis.1).max(1e-12);
        for &x in atoms {
            if x == a || x == b {
                continue;
            }
            let v = sub(pos[x], pos[a]);
            let t = (v.0 * axis.0 + v.1 * axis.1) / len2;
            if t > 0.05 && t < 0.95 && cross(axis, v).abs() / len2.sqrt() < 0.25 {
                bad += 2.0;
            }
        }
    }
    bad
}

// --------------------------------------------------------------------------------- ring systems

/// Atoms of one group of rings that share atoms, with coordinates (unit bonds).
struct RingSystem {
    atoms: Vec<usize>,
    pos: BTreeMap<usize, P>,
}

fn ring_systems(mol: &Mol) -> Vec<RingSystem> {
    let rings = mol.small_rings(mol.atoms.len().max(3));
    let mut groups: Vec<(BTreeSet<usize>, Vec<Vec<usize>>)> = Vec::new();
    for ring in rings {
        let mut atoms: BTreeSet<usize> = ring.iter().copied().collect();
        let mut members = vec![ring];
        let (touching, rest): (Vec<_>, Vec<_>) = groups
            .into_iter()
            .partition(|(other, _)| !other.is_disjoint(&atoms));
        groups = rest;
        for (other, others) in touching {
            atoms.extend(other);
            members.extend(others);
        }
        groups.push((atoms, members));
    }
    groups
        .into_iter()
        .map(|(atoms, rings)| {
            let atoms: Vec<usize> = atoms.into_iter().collect();
            let pos = place_rings(mol, &atoms, rings);
            RingSystem { atoms, pos }
        })
        .collect()
}

/// Regular polygon with unit sides whose first two corners are `a` and `b`, on the side of the
/// edge away from `inside`.
fn polygon(n: usize, a: P, b: P, inside: P) -> Vec<P> {
    let turn = if cross(sub(b, a), sub(inside, a)) > 0.0 {
        -TAU / n as f64
    } else {
        TAU / n as f64
    };
    let mut out = vec![a, b];
    let mut heading = angle(a, b);
    while out.len() < n {
        heading += turn;
        let last = out[out.len() - 1];
        out.push(add(last, polar(heading)));
    }
    out
}

fn place_rings(mol: &Mol, atoms: &[usize], mut rings: Vec<Vec<usize>>) -> BTreeMap<usize, P> {
    let mut pos: BTreeMap<usize, P> = BTreeMap::new();
    let mut strained = false;
    // Start in the middle of the system: the ring that touches most others, large ones first.
    let shared = |r: &Vec<usize>| {
        rings
            .iter()
            .filter(|o| *o != r && o.iter().any(|x| r.contains(x)))
            .count()
    };
    let first = (0..rings.len())
        .max_by_key(|&i| (shared(&rings[i]), rings[i].len(), usize::MAX - i))
        .unwrap_or(0);
    let ring = rings.swap_remove(first);
    let radius = 0.5 / (PI / ring.len() as f64).sin();
    for (k, &x) in ring.iter().enumerate() {
        // A corner at the top; squares stand on an edge.
        let start = FRAC_PI_2 + if ring.len() == 4 { PI / 4.0 } else { 0.0 };
        pos.insert(
            x,
            scale(polar(start + TAU * k as f64 / ring.len() as f64), radius),
        );
    }

    while !rings.is_empty() {
        // Plain edge fusions first: they are exact and give bridges fixed anchors.
        let placed = |r: &Vec<usize>| r.iter().filter(|x| pos.contains_key(x)).count();
        let next = (0..rings.len())
            .filter(|&i| placed(&rings[i]) > 0)
            .min_by_key(|&i| (placed(&rings[i]) != 2, usize::MAX - placed(&rings[i]), i));
        let Some(next) = next else { break };
        let ring = rings.swap_remove(next);
        let n = ring.len();
        let known: Vec<bool> = ring.iter().map(|x| pos.contains_key(x)).collect();
        if known.iter().all(|&k| k) {
            strained |= ring
                .iter()
                .enumerate()
                .any(|(i, x)| (dist(pos[x], pos[&ring[(i + 1) % n]]) - 1.0).abs() > 0.05);
            continue;
        }
        let edge = (0..n).find(|&i| known[i] && known[(i + 1) % n]);
        if let Some(i) = edge {
            let (a, b) = (ring[i], ring[(i + 1) % n]);
            // The neighbors already drawn at the edge tell which side is taken.
            let inside = mean(
                mol.neighbors(a)
                    .chain(mol.neighbors(b))
                    .map(|(y, _)| y)
                    .filter(|&y| y != a && y != b)
                    .filter_map(|y| pos.get(&y).copied()),
            );
            let corners = polygon(n, pos[&a], pos[&b], inside);
            let fits = (0..n).all(|k| {
                let x = ring[(i + k) % n];
                pos.get(&x).is_none_or(|&p| dist(p, corners[k]) < 0.1)
            });
            if fits {
                for (k, &corner) in corners.iter().enumerate() {
                    pos.entry(ring[(i + k) % n]).or_insert(corner);
                }
                continue;
            }
        } else if known.iter().filter(|&&k| k).count() == 1 {
            // Spiro: the new ring points away from the bonds already at the shared atom.
            let i = known.iter().position(|&k| k).unwrap_or(0);
            let (x, r) = (ring[i], 0.5 / (PI / n as f64).sin());
            let taken = mean(mol.neighbors(x).filter_map(|(y, _)| pos.get(&y).copied()));
            let away = angle(taken, pos[&x]);
            let center = add(pos[&x], scale(polar(away), r));
            for k in 1..n {
                let theta = away + PI + TAU * k as f64 / n as f64;
                pos.insert(ring[(i + k) % n], add(center, scale(polar(theta), r)));
            }
            continue;
        }
        // Bridge: bend each missing stretch around the outside of what is there.
        strained = true;
        let middle = mean(pos.values().copied());
        let start = (0..n)
            .find(|&i| known[i] && !known[(i + 1) % n])
            .unwrap_or(0);
        let mut k = 0;
        while k < n {
            let from = (start + k) % n;
            let gap = (1..n)
                .take_while(|g| !pos.contains_key(&ring[(from + g) % n]))
                .count();
            if gap > 0 {
                let (a, b) = (pos[&ring[from]], pos[&ring[(from + gap + 1) % n]]);
                let chord = sub(b, a);
                let mut normal = (-chord.1, chord.0);
                let length = normal.0.hypot(normal.1).max(1e-6);
                normal = scale(normal, 1.0 / length);
                if cross(chord, sub(middle, a)) > 0.0 {
                    normal = scale(normal, -1.0);
                }
                let height = 0.45 * (gap as f64 + 1.0);
                for g in 1..=gap {
                    let t = g as f64 / (gap as f64 + 1.0);
                    let bulge = scale(normal, height * (PI * t).sin());
                    pos.insert(ring[(from + g) % n], add(add(a, scale(chord, t)), bulge));
                }
            }
            k += gap + 1;
        }
    }
    let crowded = |pos: &BTreeMap<usize, P>| {
        let mut all = vec![(0.0, 0.0); mol.atoms.len()];
        for (&x, &p) in pos {
            all[x] = p;
        }
        clashes(mol, &all, atoms)
    };
    if strained || crowded(&pos) > 0.0 {
        // Two starting shapes: the polygons built so far, and one from graph distances alone.
        let candidates = [relax(mol, atoms, &pos, 0), relax(mol, atoms, &pos, 300)];
        let cost = |p: &BTreeMap<usize, P>| {
            let uneven: f64 = mol
                .bonds
                .iter()
                .filter_map(|b| Some((dist(*p.get(&b.a)?, *p.get(&b.b)?) - 1.0).powi(2)))
                .sum();
            crowded(p) + 4.0 * uneven
        };
        let [a, b] = candidates;
        return if cost(&a) <= cost(&b) { a } else { b };
    }
    pos
}

/// Evens out a strained ring system. `stress_rounds` of pulling every pair towards its distance
/// along the bonds come first (0 keeps the given shape), then bond lengths, ring angles and
/// spacing are optimized locally.
fn relax(
    mol: &Mol,
    atoms: &[usize],
    start: &BTreeMap<usize, P>,
    stress_rounds: usize,
) -> BTreeMap<usize, P> {
    let n = atoms.len();
    let max_rounds = if n > 0 {
        (10_000_000usize / (n.saturating_mul(n)).max(1)).max(1)
    } else {
        0
    };
    let stress_rounds = stress_rounds.min(max_rounds);
    let index: BTreeMap<usize, usize> = atoms.iter().enumerate().map(|(i, &x)| (x, i)).collect();
    let mut p: Vec<P> = atoms.iter().map(|x| start[x]).collect();
    // Bond counts between all pairs.
    let mut hops = vec![vec![usize::MAX; n]; n];
    for (i, row) in hops.iter_mut().enumerate() {
        row[i] = 0;
        let mut queue = VecDeque::from([i]);
        while let Some(u) = queue.pop_front() {
            for (y, _) in mol.neighbors(atoms[u]) {
                if let Some(&v) = index.get(&y)
                    && row[v] == usize::MAX
                {
                    row[v] = row[u] + 1;
                    queue.push_back(v);
                }
            }
        }
    }
    let target = |h: usize| match h {
        1 => 1.0,
        2 => 1.73,
        3 => 2.3,
        _ => 0.75 * h as f64,
    };
    for _ in 0..stress_rounds {
        let old = p.clone();
        for i in 0..n {
            let (mut sum, mut weight) = ((0.0, 0.0), 0.0);
            for j in (0..n).filter(|&j| j != i && hops[i][j] != usize::MAX) {
                let want = target(hops[i][j]);
                let w = 1.0 / (want * want);
                let gap = sub(old[i], old[j]);
                let d = gap.0.hypot(gap.1).max(1e-6);
                sum = add(sum, scale(add(old[j], scale(gap, want / d)), w));
                weight += w;
            }
            if weight > 0.0 {
                p[i] = scale(sum, 1.0 / weight);
            }
        }
    }
    for round in 0..600 {
        let step = 0.2 * (1.0 - f64::from(round) / 700.0);
        let mut push = vec![(0.0, 0.0); n];
        for i in 0..n {
            for j in i + 1..n {
                let gap = sub(p[j], p[i]);
                let d = gap.0.hypot(gap.1).max(1e-6);
                let pull = match hops[i][j] {
                    1 => d - 1.0,
                    2 => 0.15 * (d - 1.6),
                    _ if d < 1.2 => 0.3 * (d - 1.2),
                    _ => continue,
                };
                let f = scale(gap, pull / d);
                push[i] = add(push[i], f);
                push[j] = sub(push[j], f);
            }
        }
        for (q, f) in p.iter_mut().zip(&push) {
            *q = add(*q, scale(*f, step));
        }
    }
    atoms.iter().copied().zip(p).collect()
}

// ------------------------------------------------------------------------------ whole molecule

/// Directions for `count` new bonds at a point with bonds at `taken`: evenly inside the widest gap.
fn free_directions(taken: &[f64], count: usize) -> Vec<f64> {
    let mut sorted: Vec<f64> = taken.iter().map(|t| t.rem_euclid(TAU)).collect();
    sorted.sort_by(f64::total_cmp);
    let (mut best, mut width) = (0.0, TAU);
    if !sorted.is_empty() {
        width = 0.0;
        for (i, &from) in sorted.iter().enumerate() {
            let to = sorted.get(i + 1).copied().unwrap_or(sorted[0] + TAU);
            if to - from > width + 1e-9 {
                (best, width) = (from, to - from);
            }
        }
    }
    (1..=count)
        .map(|k| best + width * k as f64 / (count as f64 + 1.0))
        .collect()
}

struct Layout<'a> {
    mol: &'a Mol,
    pos: Vec<Option<P>>,
    systems: Vec<RingSystem>,
    /// Ring system of each atom.
    system_of: Vec<Option<usize>>,
}

fn layout(mol: &Mol) -> Vec<P> {
    let systems = ring_systems(mol);
    let mut system_of = vec![None; mol.atoms.len()];
    for (s, system) in systems.iter().enumerate() {
        for &x in &system.atoms {
            system_of[x] = Some(s);
        }
    }
    let mut state = Layout {
        mol,
        pos: vec![None; mol.atoms.len()],
        systems,
        system_of,
    };
    // Components side by side, in SMILES order.
    let mut right_edge = None;
    for x in 0..mol.atoms.len() {
        if state.pos[x].is_some() {
            continue;
        }
        let component = state.component(x);
        state.place_component(&component);
        state.untangle(&component);
        let xs = || component.iter().filter_map(|&y| state.pos[y]).map(|p| p.0);
        let (lo, hi) = (
            xs().fold(f64::INFINITY, f64::min),
            xs().fold(f64::NEG_INFINITY, f64::max),
        );
        let shift = right_edge.map_or(0.0, |edge| edge + 1.8 - lo);
        for &y in &component {
            state.pos[y] = state.pos[y].map(|p| add(p, (shift, 0.0)));
        }
        right_edge = Some(hi + shift);
    }
    state
        .pos
        .into_iter()
        .map(Option::unwrap_or_default)
        .collect()
}

impl Layout<'_> {
    fn component(&self, start: usize) -> Vec<usize> {
        self.reachable(start, usize::MAX)
    }

    /// Atoms connected to `start` without passing through `without`; `start` comes first.
    fn reachable(&self, start: usize, without: usize) -> Vec<usize> {
        let mut seen = BTreeSet::from([start]);
        let mut order = vec![start];
        let mut head = 0;
        while let Some(&x) = order.get(head) {
            head += 1;
            for (y, _) in self.mol.neighbors(x) {
                if y != without && seen.insert(y) {
                    order.push(y);
                }
            }
        }
        order
    }

    fn at(&self, x: usize) -> P {
        self.pos[x].unwrap_or_default()
    }

    fn place_component(&mut self, component: &[usize]) {
        let largest = component
            .iter()
            .filter_map(|&x| self.system_of[x])
            .max_by_key(|&s| (self.systems[s].atoms.len(), usize::MAX - s));
        let mut queue = VecDeque::new();
        if let Some(s) = largest {
            for (&x, &p) in &self.systems[s].pos {
                self.pos[x] = Some(p);
                queue.push_back(x);
            }
        } else {
            // One end of the longest chain; breadth-first search ends on the farthest atom.
            let end = |from: usize| *self.component(from).last().unwrap_or(&from);
            let root = end(component[0]);
            self.pos[root] = Some((0.0, 0.0));
            queue.push_back(root);
        }
        while let Some(x) = queue.pop_front() {
            self.place_neighbors(x, &mut queue);
        }
    }

    /// Places everything bonded to `x` that has no position yet.
    fn place_neighbors(&mut self, x: usize, queue: &mut VecDeque<usize>) {
        let (placed, mut open): (Vec<usize>, Vec<usize>) = self
            .mol
            .neighbors(x)
            .map(|(y, _)| y)
            .partition(|&y| self.pos[y].is_some());
        if open.is_empty() {
            return;
        }
        // The longest branch continues the zigzag.
        open.sort_by_key(|&y| std::cmp::Reverse(self.reachable(y, x).len()));
        let here = self.at(x);
        let taken: Vec<f64> = placed.iter().map(|&y| angle(here, self.at(y))).collect();
        let linear = {
            let orders: Vec<u8> = self.mol.neighbors(x).map(|(_, o)| o).collect();
            orders.contains(&3) || orders.iter().filter(|&&o| o == 2).count() == 2
        } && self.mol.degree(x) == 2;

        let mut directions = match (placed.as_slice(), open.len()) {
            ([], 1) => vec![PI / 6.0],
            ([], 2) if linear => vec![0.0, PI],
            ([], 2) => vec![PI / 6.0, 5.0 * PI / 6.0],
            ([], n) => (0..n)
                .map(|k| PI / 6.0 + TAU * k as f64 / n as f64)
                .collect(),
            ([_], 1) if linear => vec![taken[0] + PI],
            (&[p], n @ (1 | 2)) if self.system_of[x].is_none() => {
                let side = self.preferred_side(p, x);
                let ahead = taken[0] + PI;
                [ahead + side * FRAC_PI_3, ahead - side * FRAC_PI_3][..n].to_vec()
            }
            ([_], 3) => {
                let ahead = taken[0] + PI;
                vec![ahead, ahead + FRAC_PI_2, ahead - FRAC_PI_2]
            }
            (_, n) => free_directions(&taken, n),
        };
        if let [p] = placed.as_slice()
            && !self.geometry_kept(*p, x, &open, &directions)
        {
            // Mirroring on the double bond swaps its two sides.
            let axis = taken[0] + PI;
            for d in &mut directions {
                *d = 2.0 * axis - *d;
            }
        }
        for (&y, &direction) in open.iter().zip(&directions) {
            if self.pos[y].is_some() {
                continue; // placed with a ring system in an earlier turn of this loop
            }
            let target = add(here, polar(direction));
            if let Some(s) = self.system_of[y] {
                self.attach_system(s, y, x, target, queue);
            } else {
                self.pos[y] = Some(target);
                queue.push_back(y);
            }
        }
    }

    /// Which way (+1 left, -1 right) a chain turns at `x`, coming from `p`: opposite to the turn
    /// it took at `p`.
    fn preferred_side(&self, p: usize, x: usize) -> f64 {
        let (from, here) = (self.at(p), self.at(x));
        let axis = sub(here, from);
        let before: f64 = self
            .mol
            .neighbors(p)
            .filter(|&(y, _)| y != x)
            .filter_map(|(y, _)| self.pos[y])
            .map(|q| cross(axis, sub(q, from)))
            .sum();
        // Neighbors of `p` lie to the left: continuing to the right is the extended form.
        if before.abs() < 1e-6 {
            if axis.1 > 0.0 { -1.0 } else { 1.0 }
        } else {
            -before.signum()
        }
    }

    /// Whether placing `open` along `directions` gives the double bond `p=x` its configuration.
    fn geometry_kept(&self, p: usize, x: usize, open: &[usize], directions: &[f64]) -> bool {
        let Some(bond) = self.mol.bond_between(p, x).map(|b| &self.mol.bonds[b]) else {
            return true;
        };
        let Some((na, nb, same)) = bond.ez else {
            return true;
        };
        let (at_p, at_x) = if bond.a == p { (na, nb) } else { (nb, na) };
        let Some(k) = open.iter().position(|&y| y == at_x) else {
            return true;
        };
        let (from, here) = (self.at(p), self.at(x));
        let axis = sub(here, from);
        let one = cross(axis, sub(self.at(at_p), from));
        let other = cross(axis, polar(directions[k]));
        ((one > 0.0) == (other > 0.0)) == same
    }

    /// Moves ring system `s` so that its atom `y` sits at `target` and faces `x`.
    fn attach_system(
        &mut self,
        s: usize,
        y: usize,
        x: usize,
        target: P,
        queue: &mut VecDeque<usize>,
    ) {
        let system = &self.systems[s];
        let own = system.pos[&y];
        let taken: Vec<f64> = self
            .mol
            .neighbors(y)
            .filter_map(|(z, _)| system.pos.get(&z))
            .map(|&q| angle(own, q))
            .collect();
        let outside = self.mol.degree(y) - taken.len();
        let facing = free_directions(&taken, outside)[0];
        let back = angle(target, self.at(x));
        let mut options = Vec::new();
        for flip in [false, true] {
            let moved: Vec<(usize, P)> = system
                .pos
                .iter()
                .map(|(&z, &q)| {
                    let mut v = sub(q, own);
                    let mut theta = v.1.atan2(v.0) - facing;
                    if flip {
                        theta = -theta;
                    }
                    let r = v.0.hypot(v.1);
                    v = scale(polar(back + theta), r);
                    (z, add(target, v))
                })
                .collect();
            let mut trial = self.pos.clone();
            for &(z, q) in &moved {
                trial[z] = Some(q);
            }
            let wrong = !drawn_as_wanted(self.mol, x, y, |z| trial[z]);
            let near: usize = moved
                .iter()
                .flat_map(|&(z, q)| self.pos.iter().flatten().map(move |&o| (z, q, o)))
                .filter(|&(z, q, o)| z != y && dist(q, o) < 0.8)
                .count();
            options.push(((wrong, near, flip), moved));
        }
        options.sort_by_key(|o| o.0);
        for (z, q) in options.swap_remove(0).1 {
            self.pos[z] = Some(q);
            queue.push_back(z);
        }
    }

    /// Moves branches out of each other's way: mirrored on their single bond where that is enough,
    /// otherwise swung sideways around the atom they hang on.
    fn untangle(&mut self, component: &[usize]) {
        let mut pos: Vec<P> = (0..self.pos.len()).map(|x| self.at(x)).collect();
        let mut bad = clashes(self.mol, &pos, component);
        if bad == 0.0 {
            return;
        }
        let in_ring = self.mol.ring_bonds();
        // `(fixed atom, first atom of the branch, branch)`, the smaller side of each bond.
        let branches: Vec<(usize, usize, Vec<usize>)> = self
            .mol
            .bonds
            .iter()
            .enumerate()
            .filter(|&(i, b)| b.order == 1 && !in_ring[i])
            .map(|(_, b)| {
                let (one, other) = (self.reachable(b.a, b.b), self.reachable(b.b, b.a));
                if one.len() <= other.len() {
                    (b.b, b.a, one)
                } else {
                    (b.a, b.b, other)
                }
            })
            .collect();
        // Each trial costs about the square of the size, so large molecules get fewer.
        let mut trials = 40_000_000 / (component.len() * component.len());
        let swings: Vec<f64> = [0.0, 15.0, 30.0, 45.0, 60.0, 90.0, 120.0]
            .iter()
            .flat_map(|&deg| [deg, -deg])
            .skip(1)
            .collect();
        for steps in [1, 1, swings.len(), swings.len(), swings.len()] {
            for (fixed, first, branch) in &branches {
                let mut best = None;
                for (flip, swing) in [true, false]
                    .into_iter()
                    .flat_map(|flip| swings[..steps].iter().map(move |&swing| (flip, swing)))
                {
                    if trials == 0 || (!flip && swing == 0.0) || (flip && branch.len() == 1) {
                        continue;
                    }
                    trials -= 1;
                    let turn = polar(swing.to_radians());
                    let origin = pos[*fixed];
                    let mut trial = pos.clone();
                    for &x in branch {
                        let p = if flip {
                            mirror(pos[x], origin, pos[*first])
                        } else {
                            pos[x]
                        };
                        let v = sub(p, origin);
                        let turned = (v.0 * turn.0 - v.1 * turn.1, v.0 * turn.1 + v.1 * turn.0);
                        trial[x] = add(origin, turned);
                    }
                    // A small price on bending keeps 120 degree angles wherever they fit.
                    let score = clashes(self.mol, &trial, component) + swing.abs() * 0.002;
                    if score + 1e-9 < best.as_ref().map_or(bad, |b: &(f64, Vec<P>)| b.0) {
                        best = Some((score, trial));
                    }
                }
                if let Some((_, moved)) = best {
                    pos = moved;
                    bad = clashes(self.mol, &pos, component);
                }
            }
            if bad == 0.0 {
                break;
            }
        }
        for &x in component {
            self.pos[x] = Some(pos[x]);
        }
    }
}

// -------------------------------------------------------------------------------------- stereo

/// Whether the double bond `x=y` (if it is one of known geometry) has its configuration at the
/// positions placed so far.
fn drawn_as_wanted(mol: &Mol, x: usize, y: usize, at: impl Fn(usize) -> Option<P>) -> bool {
    let Some(bond) = mol.bond_between(x, y).map(|b| &mol.bonds[b]) else {
        return true;
    };
    let Some((na, nb, same)) = bond.ez else {
        return true;
    };
    let (Some(a), Some(b), Some(na), Some(nb)) = (at(bond.a), at(bond.b), at(na), at(nb)) else {
        return true;
    };
    let axis = sub(b, a);
    let sine = |origin: P, end: P| cross(axis, sub(end, origin)) / (dist(a, b) * dist(origin, end));
    let (one, other) = (sine(a, na), sine(b, nb));
    one.abs().min(other.abs()) > 0.15 && ((one > 0.0) == (other > 0.0)) == same
}

/// Wedge per bond index: `(narrow end, solid)`. Every stereocenter gets one bond of its own.
fn assign_wedges(mol: &Mol, pos: &[P]) -> BTreeMap<usize, (usize, bool)> {
    let in_ring = mol.ring_bonds();
    let mut wedges = BTreeMap::new();
    let mut centers: Vec<usize> = (0..mol.atoms.len())
        .filter(|&x| mol.atoms[x].chiral.is_some())
        .collect();
    // Centers with only ring bonds have the least choice, so they pick first.
    centers.sort_by_key(|&x| mol.adj[x].iter().filter(|&&b| !in_ring[b]).count());
    for &x in &centers {
        let Some(wanted) = mol.atoms[x].chiral else {
            continue;
        };
        let mut options: Vec<usize> = mol.adj[x]
            .iter()
            .copied()
            .filter(|b| mol.bonds[*b].order == 1 && !wedges.contains_key(b))
            .collect();
        options.sort_by_key(|&b| {
            let y = mol.bonds[b].other(x);
            (
                mol.atoms[y].chiral.is_some(),
                in_ring[b],
                mol.degree(y),
                mol.atoms[y].z == super::C,
                y,
            )
        });
        for b in options {
            let drawn = drawn_configuration(mol, pos, x, mol.bonds[b].other(x));
            if let Some(solid) = drawn.and_then(|quad| same_parity(&quad, &wanted)) {
                wedges.insert(b, (x, solid));
                break;
            }
        }
    }
    wedges
}

/// The configuration a reader sees at `x` when its bond to `y` is a solid wedge.
fn drawn_configuration(mol: &Mol, pos: &[P], x: usize, y: usize) -> Option<[usize; 4]> {
    let mut scratch = mol.clone();
    scratch.atoms[x].chiral = None;
    let reader = SceneReader {
        pos: pos.iter().copied().map(Some).collect(),
        wedges: vec![(x, y, 1)],
        ..SceneReader::default()
    };
    read_wedges(&mut scratch, &reader);
    scratch.atoms[x]
        .chiral
        .filter(|quad| quad.iter().filter(|&&i| i == IMPLICIT).count() <= 1)
}

#[cfg(test)]
mod tests {
    use super::super::{CURATED_NAMES, StereoMode, isomorphic, normalized};
    use super::*;

    const L: f64 = 14.4;

    fn depict(smiles: &str) -> Depiction {
        scene_from_smiles(smiles, "acs_journal_14_4pt", L).unwrap_or_else(|| panic!("{smiles}"))
    }

    fn xy(scene: &SceneGraph) -> Vec<P> {
        scene
            .atoms
            .iter()
            .map(|a| (a.position.x, a.position.y))
            .collect()
    }

    #[test]
    fn benzene_is_a_regular_alternating_hexagon() {
        let scene = depict("c1ccccc1").scene;
        let p = xy(&scene);
        for x in &p {
            assert!((x.0.hypot(x.1) - L).abs() < 1e-6);
        }
        let doubles = scene.bonds.iter().filter(|b| b.order == BondOrder::Double);
        assert_eq!(doubles.count(), 3);
        assert!(scene.atoms.iter().all(|a| a.implicit_h == 1));
    }

    /// Fused and spiro rings, chains and substituents keep every bond at the style's length.
    #[test]
    fn unstrained_molecules_have_exact_bond_lengths_and_no_overlaps() {
        for smiles in [
            "CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O",
            "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
            "c1cc2ccc3cccc4ccc(c1)c2c34",
            "C1CCC2(CC1)OCCO2",
            "CC(C)(C)OC(=O)N[C@@H](Cc1ccccc1)C(=O)O",
            "O=C(OCC1c2ccccc2-c2ccccc12)N",
            "CCCCCCCCC#CC",
        ] {
            let d = depict(smiles);
            let p = xy(&d.scene);
            let mol = parse_smiles(smiles).unwrap();
            for b in &mol.bonds {
                assert!((dist(p[b.a], p[b.b]) - L).abs() < 1e-6, "{smiles}");
            }
            let unit: Vec<P> = p.iter().map(|q| scale(*q, 1.0 / L)).collect();
            let all: Vec<usize> = (0..p.len()).collect();
            assert_eq!(clashes(&mol, &unit, &all), 0.0, "{smiles}");
            assert!(d.omitted_stereo == 0, "{smiles}");
        }
    }

    #[test]
    fn stereo_marks_are_drawn_and_opposite_marks_differ() {
        for (one, other) in [
            ("C[C@H](N)C(=O)O", "C[C@@H](N)C(=O)O"),
            ("C/C=C/C(=O)O", "C/C=C\\C(=O)O"),
            ("F[C@](Cl)(Br)I", "F[C@@](Cl)(Br)I"),
        ] {
            let read = |s: &str| {
                let d = depict(s);
                assert!(d.omitted_stereo == 0, "{s}");
                mol_from_scene(&d.scene).unwrap()
            };
            assert!(isomorphic(&read(one), &read(other), StereoMode::Ignore));
            assert!(!isomorphic(&read(one), &read(other), StereoMode::Exact));
        }
    }

    /// Every built-in compound comes back from its drawing as the same molecule. The macrocycles
    /// are drawn as plain polygons, which cannot show an E double bond in the ring.
    #[test]
    fn built_in_compounds_survive_a_round_trip() {
        let (mut incomplete, mut unread) = (Vec::new(), Vec::new());
        for entry in CURATED_NAMES {
            let Some(mol) = parse_smiles(entry.smiles) else {
                panic!("{}", entry.canonical_name);
            };
            let (mut d, shown) = draw(mol, "acs_journal_14_4pt", L);
            // A plain drawing gives every double bond a geometry, also those the SMILES leaves open.
            for (bond, wanted) in d.scene.bonds.iter_mut().zip(&shown.bonds) {
                let planar =
                    |x: usize| matches!(shown.atoms[x].z, super::super::C | super::super::N);
                if wanted.order == 2 && wanted.ez.is_none() && planar(wanted.a) && planar(wanted.b)
                {
                    bond.stereo = BondStereo::Wavy;
                }
            }
            if d.omitted_stereo > 0 {
                incomplete.push((entry.canonical_name, d.omitted_stereo));
            }
            let Some(drawn) = mol_from_scene(&d.scene) else {
                unread.push(entry.canonical_name);
                continue;
            };
            let shown = normalized(shown);
            assert!(
                isomorphic(&shown, &drawn, StereoMode::Exact),
                "{}: {} drawn as {}",
                entry.canonical_name,
                write_smiles(&shown),
                write_smiles(&drawn)
            );
        }
        assert_eq!(
            incomplete,
            [("rifampicin", 1), ("ivermectin B1a", 1), ("brefeldin A", 2)]
        );
        // All built-in compounds (including F-, PF6-, and O2- salts) now survive a full round-trip.
        assert!(
            unread.is_empty(),
            "all built-in compounds should round-trip cleanly, unread: {unread:?}"
        );
    }

    /// Overlaps are left in cages (camphor, quinine) and a few ligands. The number may only shrink.
    #[test]
    fn crowded_drawings_stay_rare() {
        let crowded: Vec<&str> = CURATED_NAMES
            .iter()
            .filter(|entry| {
                let mol = parse_smiles(entry.smiles).unwrap();
                let pos = layout(&mol);
                clashes(&mol, &pos, &(0..pos.len()).collect::<Vec<_>>()) > 0.0
            })
            .map(|entry| entry.canonical_name)
            .collect();
        assert!(crowded.len() <= 37, "{} {crowded:?}", crowded.len());
        for clear in ["nifedipine", "dexamethasone", "XPhos", "atorvastatin"] {
            assert!(!crowded.contains(&clear), "{clear}");
        }
    }

    #[test]
    fn smiles_of_a_drawing_describe_the_same_molecule() {
        let smiles = "CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O";
        let back = scene_to_smiles(&depict(smiles).scene).unwrap();
        let read = |s: &str| normalized(parse_smiles(s).unwrap());
        assert!(isomorphic(&read(smiles), &read(&back), StereoMode::Exact));
    }

    #[test]
    fn salts_sit_side_by_side_and_bad_input_is_refused() {
        let p = xy(&depict("[Na+].[Cl-]").scene);
        assert!((p[1].0 - p[0].0).abs() > L);
        for bad in ["", "C(", "c1cccc1", "C1CC", "X"] {
            assert!(scene_from_smiles(bad, "s", L).is_none(), "{bad}");
        }
    }
}

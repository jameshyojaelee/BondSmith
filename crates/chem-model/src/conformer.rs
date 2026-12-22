//! Pure-Rust, zero-dependency, fast 2D-to-3D conformer generator & UFF-inspired geometry relaxer.
//!
//! Converts any BondSmith [`SceneGraph`] into a 3D ball-and-stick / stick / space-fill conformer
//! ([`Conformer3D`]) with deterministic stereochemistry preservation, saturated chair seeding,
//! aromatic planarity enforcement, explicit 3D implicit-hydrogen sprouting, and `.xyz` export.

use std::collections::{HashMap, HashSet, VecDeque};
use std::fmt::Write as _;

use serde::{Deserialize, Serialize};

use crate::ids::AtomId;
use crate::scene::{BondOrder, BondStereo, SceneAtom, SceneGraph};

/// Hard safety cap on the number of atoms emitted in a single 3D conformer.
pub const MAX_3D_ATOMS: usize = 600;

/// Canonical 2D-to-3D scale factor converting BondSmith ACS bond length (`14.4 pt`) to `1.50 Å`.
const DEFAULT_PT_TO_ANGSTROM: f64 = 1.50 / 14.4;

/// Tetrahedral angle in radians (`arccos(-1/3) ≈ 109.4712°`).
const TETRAHEDRAL_RAD: f64 = 1.910_633_236_249_018_6;

/// A single atom in a generated 3D conformer.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Atom3D {
    pub id: u64,
    pub element: String,
    pub x: f64,
    pub y: f64,
    pub z: f64,
    pub formal_charge: i8,
    pub cpk_color_hex: String,
    pub vdw_radius_a: f64,
    pub covalent_radius_a: f64,
    pub is_implicit_h: bool,
    pub is_chiral_center: bool,
}

/// A single bond in a generated 3D conformer.
///
/// `order` uses standard 3D bond-order encoding: `1` single, `2` double, `3` triple, `4` aromatic.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Bond3D {
    pub begin_idx: usize,
    pub end_idx: usize,
    pub order: u8,
}

/// Complete 3D conformer generated from a 2D [`SceneGraph`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Conformer3D {
    pub atoms: Vec<Atom3D>,
    pub bonds: Vec<Bond3D>,
    pub energy_kcal: f64,
    pub bounding_radius_a: f64,
    pub atom_count: usize,
    pub heavy_atom_count: usize,
}

/// Element properties for CPK rendering and force-field parameterization.
#[derive(Clone, Copy, Debug)]
struct ElementProps {
    cpk_hex: &'static str,
    vdw_a: f64,
    cov_a: f64,
}

fn canonical_element(raw: &str) -> String {
    let trimmed = raw.trim();
    if trimmed.is_empty() {
        return String::new();
    }
    let mut chars = trimmed.chars();
    let Some(first) = chars.next() else {
        return String::new();
    };
    let mut out = String::with_capacity(trimmed.len());
    out.extend(first.to_uppercase());
    for ch in chars {
        out.extend(ch.to_lowercase());
    }
    out
}

fn element_props(element: &str) -> ElementProps {
    let norm = canonical_element(element);
    match norm.as_str() {
        "H" | "D" | "T" => ElementProps {
            cpk_hex: "#FFFFFF",
            vdw_a: 1.20,
            cov_a: 0.31,
        },
        "C" => ElementProps {
            cpk_hex: "#909090",
            vdw_a: 1.70,
            cov_a: 0.76,
        },
        "N" => ElementProps {
            cpk_hex: "#3050F8",
            vdw_a: 1.55,
            cov_a: 0.71,
        },
        "O" => ElementProps {
            cpk_hex: "#FF0D0D",
            vdw_a: 1.52,
            cov_a: 0.66,
        },
        "F" => ElementProps {
            cpk_hex: "#90E050",
            vdw_a: 1.47,
            cov_a: 0.57,
        },
        "Cl" => ElementProps {
            cpk_hex: "#1FF01F",
            vdw_a: 1.75,
            cov_a: 1.02,
        },
        "Br" => ElementProps {
            cpk_hex: "#A62929",
            vdw_a: 1.85,
            cov_a: 1.20,
        },
        "I" => ElementProps {
            cpk_hex: "#940094",
            vdw_a: 1.98,
            cov_a: 1.39,
        },
        "S" => ElementProps {
            cpk_hex: "#FFFF30",
            vdw_a: 1.80,
            cov_a: 1.05,
        },
        "P" => ElementProps {
            cpk_hex: "#FF8000",
            vdw_a: 1.80,
            cov_a: 1.07,
        },
        "B" => ElementProps {
            cpk_hex: "#FFB5B5",
            vdw_a: 1.92,
            cov_a: 0.84,
        },
        "Si" => ElementProps {
            cpk_hex: "#F0C8A0",
            vdw_a: 2.10,
            cov_a: 1.11,
        },
        "Se" => ElementProps {
            cpk_hex: "#FFA100",
            vdw_a: 1.90,
            cov_a: 1.20,
        },
        "Li" => ElementProps {
            cpk_hex: "#CC80FF",
            vdw_a: 1.82,
            cov_a: 1.28,
        },
        "Na" => ElementProps {
            cpk_hex: "#AB5CF2",
            vdw_a: 2.27,
            cov_a: 1.66,
        },
        "K" => ElementProps {
            cpk_hex: "#8F40D4",
            vdw_a: 2.75,
            cov_a: 2.03,
        },
        "Mg" => ElementProps {
            cpk_hex: "#8AFF00",
            vdw_a: 1.73,
            cov_a: 1.41,
        },
        "Ca" => ElementProps {
            cpk_hex: "#3DFF00",
            vdw_a: 2.31,
            cov_a: 1.76,
        },
        "Fe" => ElementProps {
            cpk_hex: "#E06633",
            vdw_a: 2.04,
            cov_a: 1.32,
        },
        "Co" => ElementProps {
            cpk_hex: "#F090A0",
            vdw_a: 2.00,
            cov_a: 1.26,
        },
        "Ni" => ElementProps {
            cpk_hex: "#50D050",
            vdw_a: 1.63,
            cov_a: 1.24,
        },
        "Cu" => ElementProps {
            cpk_hex: "#C88033",
            vdw_a: 1.40,
            cov_a: 1.32,
        },
        "Zn" => ElementProps {
            cpk_hex: "#7D80B0",
            vdw_a: 1.39,
            cov_a: 1.22,
        },
        "Pd" => ElementProps {
            cpk_hex: "#006985",
            vdw_a: 1.63,
            cov_a: 1.39,
        },
        "Pt" => ElementProps {
            cpk_hex: "#D0D0E0",
            vdw_a: 1.75,
            cov_a: 1.36,
        },
        "Ru" => ElementProps {
            cpk_hex: "#248F8F",
            vdw_a: 2.05,
            cov_a: 1.46,
        },
        "Rh" => ElementProps {
            cpk_hex: "#0A7D8C",
            vdw_a: 2.00,
            cov_a: 1.42,
        },
        "Ir" => ElementProps {
            cpk_hex: "#175487",
            vdw_a: 2.00,
            cov_a: 1.41,
        },
        "Ag" => ElementProps {
            cpk_hex: "#C0C0C0",
            vdw_a: 1.72,
            cov_a: 1.45,
        },
        "Au" => ElementProps {
            cpk_hex: "#FFD123",
            vdw_a: 1.66,
            cov_a: 1.36,
        },
        _ => ElementProps {
            cpk_hex: "#B0B0B0",
            vdw_a: 1.70,
            cov_a: 0.77,
        },
    }
}

/// Returns the standard CPK hex color string for an element symbol.
#[must_use]
pub fn element_cpk_color(element: &str) -> &'static str {
    element_props(element).cpk_hex
}

/// Returns the van der Waals radius in Ångströms for an element symbol.
#[must_use]
pub fn element_vdw_radius(element: &str) -> f64 {
    element_props(element).vdw_a
}

/// Returns the single-bond covalent radius in Ångströms for an element symbol.
#[must_use]
pub fn element_covalent_radius(element: &str) -> f64 {
    element_props(element).cov_a
}

fn is_hydrogen_symbol(elem: &str) -> bool {
    matches!(canonical_element(elem).as_str(), "H" | "D" | "T")
}

/// Minimal 3D vector type for zero-dependency geometry and analytical force gradients.
#[derive(Clone, Copy, Debug, Default)]
struct Vec3 {
    x: f64,
    y: f64,
    z: f64,
}

impl Vec3 {
    const ZERO: Self = Self {
        x: 0.0,
        y: 0.0,
        z: 0.0,
    };

    const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    fn add(self, o: Self) -> Self {
        Self::new(self.x + o.x, self.y + o.y, self.z + o.z)
    }

    fn sub(self, o: Self) -> Self {
        Self::new(self.x - o.x, self.y - o.y, self.z - o.z)
    }

    fn scale(self, s: f64) -> Self {
        Self::new(self.x * s, self.y * s, self.z * s)
    }

    fn dot(self, o: Self) -> f64 {
        self.x * o.x + self.y * o.y + self.z * o.z
    }

    fn cross(self, o: Self) -> Self {
        Self::new(
            self.y * o.z - self.z * o.y,
            self.z * o.x - self.x * o.z,
            self.x * o.y - self.y * o.x,
        )
    }

    fn norm_sq(self) -> f64 {
        self.dot(self)
    }

    fn norm(self) -> f64 {
        self.norm_sq().sqrt()
    }

    fn normalized_or(self, fallback: Self) -> Self {
        let n = self.norm();
        if n > 1e-9 && n.is_finite() {
            self.scale(1.0 / n)
        } else {
            fallback
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Hybridization {
    Sp,
    Sp2,
    Sp3,
}

#[derive(Clone, Debug)]
struct InternalBond {
    a: usize,
    b: usize,
    order: u8,
    is_aromatic: bool,
    target_len: f64,
    k_bond: f64,
}

#[derive(Clone, Copy, Debug)]
struct AngleTerm {
    i: usize,
    c: usize,
    k: usize,
    is_linear: bool,
    cos_theta0: f64,
    k_eff: f64,
}

#[derive(Clone, Copy, Debug)]
struct WedgeConstraint {
    pivot: usize,
    target: usize,
    sign: f64, // +1.0 for SolidWedge (+z), -1.0 for HashedWedge (-z)
}

#[derive(Clone, Copy, Debug)]
enum ChiralTerm {
    Tetrahedral {
        n0: usize,
        n1: usize,
        n2: usize,
        n3: usize,
        target_sign: f64,
        v_min: f64,
    },
    Pyramidal {
        center: usize,
        n0: usize,
        n1: usize,
        n2: usize,
        target_sign: f64,
        v_min: f64,
    },
}

#[derive(Clone, Copy, Debug)]
struct QuadPlanarityTerm {
    a: usize,
    b: usize,
    c: usize,
    d: usize,
    k: f64,
}

fn bond_order_code(order: BondOrder) -> u8 {
    match order {
        BondOrder::Single => 1,
        BondOrder::Double => 2,
        BondOrder::Triple | BondOrder::Quadruple => 3,
        BondOrder::Aromatic => 4,
    }
}

fn target_bond_length(el_a: &str, el_b: &str, order: u8, is_aromatic: bool) -> f64 {
    let a = canonical_element(el_a);
    let b = canonical_element(el_b);
    let (e1, e2) = if a <= b {
        (a.as_str(), b.as_str())
    } else {
        (b.as_str(), a.as_str())
    };
    let eff_order = if is_aromatic { 4 } else { order };

    match (e1, e2, eff_order) {
        // Hydrogen bonds
        ("C", "H", _) | ("C", "D", _) | ("C", "T", _) => 1.09,
        ("H", "N", _) | ("D", "N", _) | ("N", "T", _) => 1.01,
        ("H", "O", _) | ("D", "O", _) | ("O", "T", _) => 0.96,
        ("H", "S", _) => 1.34,
        ("H", "P", _) => 1.42,
        ("B", "H", _) => 1.19,
        ("H", "Si", _) => 1.48,
        ("F", "H", _) => 0.92,
        ("Cl", "H", _) => 1.27,
        ("Br", "H", _) => 1.41,
        ("H", "I", _) => 1.61,
        ("H", "H", _) => 0.74,

        // Carbon-carbon
        ("C", "C", 1) => 1.53,
        ("C", "C", 2) => 1.34,
        ("C", "C", 3) => 1.20,
        ("C", "C", 4) => 1.40,

        // Carbon-heteroatom
        ("C", "N", 1) => 1.47,
        ("C", "N", 2) => 1.29,
        ("C", "N", 3) => 1.16,
        ("C", "N", 4) => 1.34,

        ("C", "O", 1) => 1.43,
        ("C", "O", 2) => 1.22,
        ("C", "O", 3) => 1.13,
        ("C", "O", 4) => 1.36,

        ("C", "S", 1) => 1.82,
        ("C", "S", 2) => 1.61,
        ("C", "S", 4) => 1.72,

        ("C", "P", 1) => 1.84,
        ("C", "P", 2) => 1.67,
        ("C", "F", _) => 1.35,
        ("C", "Cl", _) => 1.77,
        ("Br", "C", _) => 1.94,
        ("C", "I", _) => 2.14,
        ("B", "C", _) => 1.56,
        ("C", "Si", _) => 1.87,

        // Heteroatom-heteroatom
        ("N", "N", 1) => 1.45,
        ("N", "N", 2) => 1.25,
        ("N", "N", 3) => 1.10,
        ("N", "N", 4) => 1.33,
        ("N", "O", 1) => 1.40,
        ("N", "O", 2) => 1.22,
        ("N", "O", 4) => 1.32,
        ("O", "O", 1) => 1.48,
        ("O", "O", 2) => 1.21,
        ("O", "S", 1) => 1.66,
        ("O", "S", 2) => 1.45,
        ("O", "P", 1) => 1.62,
        ("O", "P", 2) => 1.48,
        ("S", "S", 1) => 2.05,
        ("N", "S", 1) => 1.68,
        ("O", "Si", 1) => 1.64,
        ("B", "O", 1) => 1.37,
        ("B", "N", 1) => 1.44,

        // General covalent-radii fallback with bond-order contraction
        _ => {
            let base = element_covalent_radius(e1) + element_covalent_radius(e2);
            let corr = match eff_order {
                4 => 0.12,
                2 => 0.18,
                3 => 0.32,
                _ => 0.0,
            };
            (base - corr).max(0.75)
        }
    }
}

fn bond_force_constant(order: u8, is_aromatic: bool, involves_h: bool) -> f64 {
    if involves_h {
        return 300.0;
    }
    if is_aromatic || order == 4 {
        return 460.0;
    }
    match order {
        2 => 540.0,
        3 => 680.0,
        _ => 360.0,
    }
}

/// Computes the number of implicit hydrogens to sprout for a heavy atom when `include_hydrogens`
/// is enabled. Respects explicit `atom.implicit_h`/`atom.explicit_h` if set; otherwise infers
/// standard organic valence from incident bond orders, formal charge, and radical electrons.
fn infer_implicit_h_count(
    atom: &SceneAtom,
    incident_orders: &[BondOrder],
    is_aromatic_atom: bool,
) -> usize {
    if is_hydrogen_symbol(&atom.element) {
        return 0;
    }
    let specified = usize::from(atom.implicit_h) + usize::from(atom.explicit_h);
    if specified > 0 {
        return specified.min(6);
    }

    let elem = canonical_element(&atom.element);
    // Compute bond order sum in half-units so aromatic bonds count as 1.5 (3 half-units).
    let mut half_bo: u32 = 0;
    let mut aromatic_bonds: u32 = 0;
    for &ord in incident_orders {
        match ord {
            BondOrder::Single => half_bo += 2,
            BondOrder::Double => half_bo += 4,
            BondOrder::Triple => half_bo += 6,
            BondOrder::Quadruple => half_bo += 8,
            BondOrder::Aromatic => {
                half_bo += 3;
                aromatic_bonds += 1;
            }
        }
    }
    // Round aromatic half-sums cleanly: 2 aromatic bonds = 6 half-units (bo=3),
    // 3 aromatic bonds = 9 half-units -> ceil to 5 (fused junction -> 0 H).
    let bo_sum: i32 = if aromatic_bonds > 0 {
        half_bo.div_ceil(2) as i32
    } else {
        (half_bo / 2) as i32
    };
    let rad = i32::from(atom.radical_electrons);
    let q = i32::from(atom.formal_charge);

    let target_valence: Option<i32> = match elem.as_str() {
        "C" => Some((4 - q.abs()).max(0)),
        "Si" => Some((4 - q.abs()).max(0)),
        "N" => {
            if q > 0 {
                Some((3 + q).min(4))
            } else if q < 0 {
                Some((3 + q).max(0))
            } else if bo_sum > 3 {
                Some(5)
            } else {
                Some(3)
            }
        }
        "O" => Some((2 + q).clamp(0, 3)),
        "S" => {
            if q != 0 {
                Some((2 + q).clamp(0, 4))
            } else if bo_sum <= 2 {
                Some(2)
            } else if bo_sum <= 4 {
                Some(4)
            } else {
                Some(6)
            }
        }
        "P" => {
            if q > 0 {
                Some(4)
            } else if q < 0 {
                Some(2)
            } else if bo_sum <= 3 {
                Some(3)
            } else {
                Some(5)
            }
        }
        "B" => {
            if q < 0 {
                Some(4)
            } else {
                Some(3)
            }
        }
        "F" | "Cl" | "Br" | "I" => {
            if q < 0 {
                Some(0)
            } else if bo_sum <= 1 {
                Some(1)
            } else {
                Some(bo_sum)
            }
        }
        "Se" => Some(if bo_sum <= 2 { 2 } else { bo_sum }),
        _ => None,
    };

    let Some(val) = target_valence else {
        return 0;
    };
    let mut needed = (val - bo_sum - rad).max(0) as usize;
    // Aromatic atoms in 6-membered or 5-membered rings never take more than 1 H.
    if is_aromatic_atom && needed > 1 {
        needed = 1;
    }
    needed
}

/// Finds elementary small rings of size 3..=7 deterministically via bounded shortest-path BFS
/// for each bond edge `(u, v)`.
fn find_small_rings(n: usize, adj: &[Vec<(usize, BondOrder)>]) -> Vec<Vec<usize>> {
    let mut rings: Vec<Vec<usize>> = Vec::new();
    let mut seen_sets: HashSet<Vec<usize>> = HashSet::new();

    for u in 0..n {
        for &(v, _) in &adj[u] {
            if u >= v {
                continue;
            }
            // BFS from u to v avoiding direct edge (u, v), max depth 6 (ring size <= 7).
            let mut parent: Vec<Option<usize>> = vec![None; n];
            let mut dist: Vec<u8> = vec![u8::MAX; n];
            let mut queue = VecDeque::new();
            dist[u] = 0;
            queue.push_back(u);

            while let Some(curr) = queue.pop_front() {
                let d = dist[curr];
                if d >= 6 {
                    continue;
                }
                for &(nb, _) in &adj[curr] {
                    if (curr == u && nb == v) || (curr == v && nb == u) {
                        continue;
                    }
                    if dist[nb] == u8::MAX {
                        dist[nb] = d + 1;
                        parent[nb] = Some(curr);
                        if nb == v {
                            // Reconstruct cycle u -> ... -> v
                            let mut cycle = vec![v];
                            let mut cur = v;
                            while let Some(p) = parent[cur] {
                                cycle.push(p);
                                cur = p;
                                if cur == u {
                                    break;
                                }
                            }
                            if cycle.len() >= 3 && cycle.len() <= 7 {
                                let mut key = cycle.clone();
                                key.sort_unstable();
                                if seen_sets.insert(key) {
                                    rings.push(cycle);
                                }
                            }
                            break;
                        }
                        queue.push_back(nb);
                    }
                }
            }
        }
    }

    // Sort deterministically by size then sorted vertices.
    rings.sort_by(|a, b| a.len().cmp(&b.len()).then_with(|| a.cmp(b)));
    rings
}

fn bond_order_between(adj: &[Vec<(usize, BondOrder)>], u: usize, v: usize) -> Option<BondOrder> {
    adj[u].iter().find(|&&(nb, _)| nb == v).map(|&(_, o)| o)
}

fn is_sp2_capable_ring_element(elem: &str) -> bool {
    matches!(
        canonical_element(elem).as_str(),
        "C" | "N" | "O" | "S" | "P" | "B" | "Se"
    )
}

/// Detects aromatic rings (explicit `BondOrder::Aromatic` as well as Kekulized 6- and 5-membered
/// aromatic rings such as benzene, pyridine, naphthalene, pyrrole, furan, and thiophene).
fn detect_aromaticity(
    n: usize,
    elements: &[String],
    adj: &[Vec<(usize, BondOrder)>],
    rings: &[Vec<usize>],
) -> (Vec<bool>, HashSet<(usize, usize)>, Vec<usize>) {
    let mut is_aromatic_atom = vec![false; n];
    let mut aromatic_bonds: HashSet<(usize, usize)> = HashSet::new();
    let mut aromatic_ring_indices: Vec<usize> = Vec::new();

    // 1. Any explicit BondOrder::Aromatic marks both endpoints and the bond.
    for (u, nbrs) in adj.iter().enumerate() {
        for &(v, ord) in nbrs {
            if ord == BondOrder::Aromatic {
                is_aromatic_atom[u] = true;
                is_aromatic_atom[v] = true;
                let pair = if u < v { (u, v) } else { (v, u) };
                aromatic_bonds.insert(pair);
            }
        }
    }

    // Collect all endocyclic ring edges so exocyclic double bonds (e.g. quinone/uracil C=O or C=S)
    // do not falsely satisfy aromaticity checks.
    let mut ring_bonds: HashSet<(usize, usize)> = HashSet::new();
    for ring in rings {
        let rlen = ring.len();
        for i in 0..rlen {
            let u = ring[i];
            let v = ring[(i + 1) % rlen];
            ring_bonds.insert(if u < v { (u, v) } else { (v, u) });
        }
    }

    // Helper: check if an atom has at least one endocyclic double or aromatic bond in any ring.
    let has_ring_double_or_arom = |u: usize| -> bool {
        adj[u].iter().any(|&(v, o)| {
            matches!(o, BondOrder::Double | BondOrder::Aromatic)
                && ring_bonds.contains(&if u < v { (u, v) } else { (v, u) })
        })
    };

    // Helper: check if any atom in `ring` carries an exocyclic double bond to O or S (e.g.
    // quinones, uracil, pyridones, thiouracil).
    let has_exocyclic_double_to_o_or_s = |ring: &[usize]| -> bool {
        ring.iter().any(|&u| {
            adj[u].iter().any(|&(v, o)| {
                o == BondOrder::Double
                    && !ring.contains(&v)
                    && matches!(canonical_element(&elements[v]).as_str(), "O" | "S")
            })
        })
    };

    // 2. Inspect 5- and 6-membered rings for explicit or Kekulized aromaticity.
    for (r_idx, ring) in rings.iter().enumerate() {
        let len = ring.len();
        if len != 5 && len != 6 {
            continue;
        }
        if !ring
            .iter()
            .all(|&u| is_sp2_capable_ring_element(&elements[u]))
        {
            continue;
        }

        let mut arom_count = 0usize;
        let mut double_count = 0usize;
        let mut has_triple = false;
        for i in 0..len {
            let u = ring[i];
            let v = ring[(i + 1) % len];
            match bond_order_between(adj, u, v) {
                Some(BondOrder::Aromatic) => arom_count += 1,
                Some(BondOrder::Double) => double_count += 1,
                Some(BondOrder::Triple | BondOrder::Quadruple) => has_triple = true,
                _ => {}
            }
        }
        if has_triple {
            continue;
        }

        let is_arom_ring = if arom_count == len {
            true
        } else if has_exocyclic_double_to_o_or_s(ring) {
            false
        } else if len == 6 {
            // Classic Kekule benzene/pyridine (3 alternating double bonds) or fused benzenoid ring
            // where all 6 atoms have at least one endocyclic double/aromatic bond.
            (double_count == 3 && ring.iter().all(|&u| has_ring_double_or_arom(u)))
                || (double_count + arom_count >= 2
                    && ring.iter().all(|&u| has_ring_double_or_arom(u)))
        } else {
            // 5-membered heteroaromatic (pyrrole/furan/thiophene/imidazole/oxazole/thiazole):
            // 2 endocyclic double bonds + at least 1 lone-pair donor (N, O, S, Se).
            let has_donor = ring.iter().any(|&u| {
                matches!(
                    canonical_element(&elements[u]).as_str(),
                    "N" | "O" | "S" | "Se"
                )
            });
            double_count == 2 && has_donor
        };

        if is_arom_ring {
            aromatic_ring_indices.push(r_idx);
            for i in 0..len {
                let u = ring[i];
                let v = ring[(i + 1) % len];
                is_aromatic_atom[u] = true;
                let pair = if u < v { (u, v) } else { (v, u) };
                aromatic_bonds.insert(pair);
            }
        }
    }

    (is_aromatic_atom, aromatic_bonds, aromatic_ring_indices)
}

fn classify_hybridization(
    elem: &str,
    formal_charge: i8,
    incident_orders: &[BondOrder],
    is_aromatic: bool,
) -> Hybridization {
    let mut double_count = 0usize;
    let mut triple_count = 0usize;
    for &ord in incident_orders {
        match ord {
            BondOrder::Double => double_count += 1,
            BondOrder::Triple | BondOrder::Quadruple => triple_count += 1,
            _ => {}
        }
    }
    if triple_count >= 1 || double_count >= 2 {
        return Hybridization::Sp;
    }
    if is_aromatic || double_count == 1 {
        return Hybridization::Sp2;
    }
    let norm = canonical_element(elem);
    if norm == "B" && formal_charge == 0 && incident_orders.len() <= 3 {
        return Hybridization::Sp2;
    }
    Hybridization::Sp3
}

/// Computes an orthonormal basis `(e1, e2)` perpendicular to unit vector `u`, biased toward `ref_dir`.
fn perp_basis(u: Vec3, ref_dir: Option<Vec3>) -> (Vec3, Vec3) {
    let candidate = ref_dir.unwrap_or_else(|| {
        if u.z.abs() < 0.9 {
            Vec3::new(0.0, 0.0, 1.0)
        } else {
            Vec3::new(1.0, 0.0, 0.0)
        }
    });
    let proj = candidate.sub(u.scale(candidate.dot(u)));
    let e1 = if proj.norm_sq() > 1e-6 {
        proj.normalized_or(Vec3::new(1.0, 0.0, 0.0))
    } else {
        let fallback = if u.x.abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        fallback
            .sub(u.scale(fallback.dot(u)))
            .normalized_or(Vec3::new(0.0, 1.0, 0.0))
    };
    let e2 = u.cross(e1).normalized_or(Vec3::new(0.0, 0.0, 1.0));
    (e1, e2)
}

/// Computes deterministic unit direction vectors for `h_count` sprouted hydrogens on atom `idx`.
fn sprout_hydrogen_directions(
    idx: usize,
    hyb: Hybridization,
    elem: &str,
    h_count: usize,
    existing_dirs: &[Vec3],
    second_neighbor_dir: Option<Vec3>,
) -> Vec<Vec3> {
    if h_count == 0 {
        return Vec::new();
    }
    let k = existing_dirs.len();
    let mut dirs = Vec::with_capacity(h_count);

    // Case 0: Isolated atom (CH4, NH3, H2O, BH3, HF, etc.)
    if k == 0 {
        let norm_el = canonical_element(elem);
        match (hyb, h_count) {
            (_, 1) => dirs.push(Vec3::new(1.0, 0.0, 0.0)),
            (Hybridization::Sp, 2) => {
                dirs.push(Vec3::new(1.0, 0.0, 0.0));
                dirs.push(Vec3::new(-1.0, 0.0, 0.0));
            }
            (Hybridization::Sp2, 2) => {
                dirs.push(Vec3::new(1.0, 0.0, 0.0));
                dirs.push(Vec3::new(-0.5, 3.0_f64.sqrt() * 0.5, 0.0));
            }
            (_, 2) => {
                let half = if norm_el == "O" {
                    52.25_f64.to_radians()
                } else {
                    TETRAHEDRAL_RAD * 0.5
                };
                dirs.push(Vec3::new(half.sin(), half.cos(), 0.0));
                dirs.push(Vec3::new(-half.sin(), half.cos(), 0.0));
            }
            (Hybridization::Sp2, 3) => {
                for j in 0..3 {
                    let ang = (j as f64) * std::f64::consts::TAU / 3.0;
                    dirs.push(Vec3::new(ang.cos(), ang.sin(), 0.0));
                }
            }
            (_, 3) => {
                let s = (1.0_f64 / 3.0).sqrt();
                dirs.push(Vec3::new(s, s, s));
                dirs.push(Vec3::new(s, -s, -s));
                dirs.push(Vec3::new(-s, s, -s));
            }
            (_, 4) => {
                let s = (1.0_f64 / 3.0).sqrt();
                dirs.push(Vec3::new(s, s, s));
                dirs.push(Vec3::new(s, -s, -s));
                dirs.push(Vec3::new(-s, s, -s));
                dirs.push(Vec3::new(-s, -s, s));
            }
            _ => {}
        }
        if dirs.len() == h_count {
            return dirs;
        }
    }

    // Case 1: Sp linear (180°)
    if hyb == Hybridization::Sp && k == 1 && h_count == 1 {
        dirs.push(existing_dirs[0].scale(-1.0));
        return dirs;
    }

    // Case 2: Sp2 trigonal planar (120°)
    if hyb == Hybridization::Sp2 {
        if k == 2 && h_count == 1 {
            let sum = existing_dirs[0].add(existing_dirs[1]);
            let fallback = Vec3::new(-existing_dirs[0].y, existing_dirs[0].x, 0.0)
                .normalized_or(Vec3::new(0.0, 1.0, 0.0));
            dirs.push(sum.scale(-1.0).normalized_or(fallback));
            return dirs;
        }
        if k == 1 && (h_count == 1 || h_count == 2) {
            let u = existing_dirs[0];
            // Pick plane containing second_neighbor_dir (so =CH2 / -CONH2 stays coplanar with
            // the double bond!), otherwise use the xy-plane.
            let in_plane_ref = second_neighbor_dir.unwrap_or_else(|| {
                let xy_perp = Vec3::new(-u.y, u.x, 0.0);
                if xy_perp.norm_sq() > 1e-6 {
                    xy_perp
                } else {
                    Vec3::new(1.0, 0.0, 0.0)
                }
            });
            let (t, _) = perp_basis(u, Some(in_plane_ref));
            let s3 = 3.0_f64.sqrt() * 0.5;
            dirs.push(u.scale(-0.5).add(t.scale(s3)).normalized_or(t));
            if h_count == 2 {
                dirs.push(u.scale(-0.5).sub(t.scale(s3)).normalized_or(t.scale(-1.0)));
            }
            return dirs;
        }
    }

    // Case 3: Sp3 tetrahedral (109.47°)
    if hyb == Hybridization::Sp3 {
        if k == 3 && h_count == 1 {
            let sum = existing_dirs[0]
                .add(existing_dirs[1])
                .add(existing_dirs[2]);
            if sum.norm() > 0.15 {
                dirs.push(sum.scale(-1.0).normalized_or(Vec3::new(0.0, 0.0, 1.0)));
            } else {
                // Nearly coplanar 3 neighbors without wedges: pick deterministic normal.
                let n = existing_dirs[1]
                    .sub(existing_dirs[0])
                    .cross(existing_dirs[2].sub(existing_dirs[0]))
                    .normalized_or(Vec3::new(0.0, 0.0, 1.0));
                let sign = if idx.is_multiple_of(2) { 1.0 } else { -1.0 };
                dirs.push(n.scale(sign));
            }
            return dirs;
        }
        if k == 2 && (h_count == 1 || h_count == 2) {
            let d0 = existing_dirs[0];
            let d1 = existing_dirs[1];
            let sum = d0.add(d1);
            let b = if sum.norm() > 1e-4 {
                sum.scale(-1.0).normalized_or(Vec3::new(0.0, 1.0, 0.0))
            } else {
                perp_basis(d0, None).0
            };
            let n_raw = d0.cross(d1);
            let n = if n_raw.norm() > 1e-4 {
                n_raw.normalized_or(Vec3::new(0.0, 0.0, 1.0))
            } else {
                perp_basis(b, Some(Vec3::new(0.0, 0.0, 1.0))).0
            };
            let cos_h = (TETRAHEDRAL_RAD * 0.5).cos(); // sqrt(1/3)
            let sin_h = (TETRAHEDRAL_RAD * 0.5).sin(); // sqrt(2/3)
            dirs.push(b.scale(cos_h).add(n.scale(sin_h)).normalized_or(b));
            if h_count == 2 {
                dirs.push(b.scale(cos_h).sub(n.scale(sin_h)).normalized_or(b));
            }
            return dirs;
        }
        if k == 1 && (1..=3).contains(&h_count) {
            let u = existing_dirs[0];
            let (e1, e2) = perp_basis(u, second_neighbor_dir);
            let cos_t = -1.0 / 3.0;
            let sin_t = (8.0_f64 / 9.0).sqrt();
            let phis: &[f64] = match h_count {
                1 => &[std::f64::consts::PI],
                2 => &[
                    std::f64::consts::FRAC_PI_3,
                    5.0 * std::f64::consts::FRAC_PI_3,
                ],
                _ => &[
                    std::f64::consts::FRAC_PI_3,
                    std::f64::consts::PI,
                    5.0 * std::f64::consts::FRAC_PI_3,
                ],
            };
            for &phi in phis {
                let radial = e1.scale(phi.cos()).add(e2.scale(phi.sin()));
                let dir = u.scale(cos_t).add(radial.scale(sin_t));
                dirs.push(dir.normalized_or(radial));
            }
            return dirs;
        }
    }

    // General fallback: greedily maximize minimum angular separation on a deterministic Fibonacci sphere.
    let mut occupied: Vec<Vec3> = existing_dirs.to_vec();
    occupied.extend(dirs.iter().copied());
    let golden_angle = std::f64::consts::PI * (3.0 - 5.0_f64.sqrt());
    let samples = 64usize;
    while dirs.len() < h_count {
        let mut best_dir = Vec3::new(0.0, 0.0, 1.0);
        let mut best_score = f64::NEG_INFINITY;
        for s in 0..samples {
            let y = 1.0 - (2.0 * (s as f64) + 1.0) / (samples as f64);
            let radius = (1.0 - y * y).max(0.0).sqrt();
            let theta = golden_angle * (s as f64);
            let cand = Vec3::new(theta.cos() * radius, y, theta.sin() * radius);
            let min_dist = occupied
                .iter()
                .map(|&o| 1.0 - cand.dot(o))
                .fold(f64::INFINITY, f64::min);
            if min_dist > best_score {
                best_score = min_dist;
                best_dir = cand;
            }
        }
        occupied.push(best_dir);
        dirs.push(best_dir);
    }

    dirs
}

/// Bitset for O(1) lookup of 1-2 (bonded) and 1-3 (angle) excluded non-bonded pairs.
struct ExclusionMatrix {
    n: usize,
    bits: Vec<u64>,
}

impl ExclusionMatrix {
    fn new(n: usize) -> Self {
        let total = n * n;
        Self {
            n,
            bits: vec![0u64; total.div_ceil(64)],
        }
    }

    fn set(&mut self, i: usize, j: usize) {
        let idx1 = i * self.n + j;
        self.bits[idx1 >> 6] |= 1u64 << (idx1 & 63);
        let idx2 = j * self.n + i;
        self.bits[idx2 >> 6] |= 1u64 << (idx2 & 63);
    }

    #[inline]
    fn is_excluded(&self, i: usize, j: usize) -> bool {
        let idx = i * self.n + j;
        (self.bits[idx >> 6] & (1u64 << (idx & 63))) != 0
    }
}

struct ForceField {
    bonds: Vec<InternalBond>,
    angles: Vec<AngleTerm>,
    oop_centers: Vec<(usize, usize, usize, usize, f64)>, // (center, n0, n1, n2, k)
    quad_planar: Vec<QuadPlanarityTerm>,
    chiral_terms: Vec<ChiralTerm>,
    wedges: Vec<WedgeConstraint>,
    vdw_radii: Vec<f64>,
    exclusions: ExclusionMatrix,
}

impl ForceField {
    /// Builds a Verlet pair list of non-excluded pairs within `r_cut + skin`.
    fn build_neighbor_list(&self, pos: &[Vec3], skin: f64) -> Vec<(usize, usize, f64)> {
        let n = pos.len();
        let mut pairs = Vec::new();
        for i in 0..n {
            let pi = pos[i];
            let ri = self.vdw_radii[i];
            for j in (i + 1)..n {
                if self.exclusions.is_excluded(i, j) {
                    continue;
                }
                let r_min = 0.85 * (ri + self.vdw_radii[j]);
                let cutoff = r_min + skin;
                let dx = pi.x - pos[j].x;
                if dx.abs() >= cutoff {
                    continue;
                }
                let dy = pi.y - pos[j].y;
                if dy.abs() >= cutoff {
                    continue;
                }
                let dz = pi.z - pos[j].z;
                if dz.abs() >= cutoff {
                    continue;
                }
                if dx * dx + dy * dy + dz * dz < cutoff * cutoff {
                    pairs.push((i, j, r_min));
                }
            }
        }
        pairs
    }

    /// Evaluates total potential energy (kcal/mol) and writes analytical forces into `forces`.
    fn eval(&self, pos: &[Vec3], forces: &mut [Vec3], nb_pairs: &[(usize, usize, f64)]) -> f64 {
        forces.fill(Vec3::ZERO);
        let mut energy = 0.0;

        // 1. Bond stretch
        for b in &self.bonds {
            let diff = pos[b.a].sub(pos[b.b]);
            let r_sq = diff.norm_sq();
            let (r, dir) = if r_sq > 1e-12 {
                let r = r_sq.sqrt();
                (r, diff.scale(1.0 / r))
            } else {
                let ang = ((b.a * 31 + b.b * 17) as f64) * 0.7;
                (1e-6, Vec3::new(ang.cos(), ang.sin(), 0.0))
            };
            let dr = r - b.target_len;
            energy += 0.5 * b.k_bond * dr * dr;
            let f_mag = -b.k_bond * dr;
            let fv = dir.scale(f_mag);
            forces[b.a] = forces[b.a].add(fv);
            forces[b.b] = forces[b.b].sub(fv);
        }

        // 2. Angle bend (cosine-harmonic; completely smooth and singularity-free)
        for ang in &self.angles {
            let v1 = pos[ang.i].sub(pos[ang.c]);
            let v2 = pos[ang.k].sub(pos[ang.c]);
            let r1 = v1.norm();
            let r2 = v2.norm();
            if r1 < 1e-6 || r2 < 1e-6 {
                continue;
            }
            let u1 = v1.scale(1.0 / r1);
            let u2 = v2.scale(1.0 / r2);
            let cos_t = u1.dot(u2).clamp(-1.0, 1.0);

            let de_dcos = if ang.is_linear {
                // E = k_eff * (1 + cos_t)
                energy += ang.k_eff * (1.0 + cos_t);
                ang.k_eff
            } else {
                // E = 0.5 * k_eff * (cos_t - cos_theta0)^2
                let dc = cos_t - ang.cos_theta0;
                energy += 0.5 * ang.k_eff * dc * dc;
                ang.k_eff * dc
            };

            let g_i = u2.sub(u1.scale(cos_t)).scale(de_dcos / r1);
            let g_k = u1.sub(u2.scale(cos_t)).scale(de_dcos / r2);
            forces[ang.i] = forces[ang.i].sub(g_i);
            forces[ang.k] = forces[ang.k].sub(g_k);
            forces[ang.c] = forces[ang.c].add(g_i.add(g_k));
        }

        // 3. Sp2 / aromatic center out-of-plane planarity
        for &(c, n0, n1, n2, k_oop) in &self.oop_centers {
            let v0 = pos[n0].sub(pos[c]);
            let v1 = pos[n1].sub(pos[c]);
            let v2 = pos[n2].sub(pos[c]);
            let w = v0.dot(v1.cross(v2));
            energy += 0.5 * k_oop * w * w;
            let coeff = k_oop * w;
            let g0 = v1.cross(v2).scale(coeff);
            let g1 = v2.cross(v0).scale(coeff);
            let g2 = v0.cross(v1).scale(coeff);
            forces[n0] = forces[n0].sub(g0);
            forces[n1] = forces[n1].sub(g1);
            forces[n2] = forces[n2].sub(g2);
            forces[c] = forces[c].add(g0.add(g1).add(g2));
        }

        // 4. Aromatic ring & double-bond 4-atom planarity
        for q in &self.quad_planar {
            let u1 = pos[q.b].sub(pos[q.a]);
            let u2 = pos[q.c].sub(pos[q.a]);
            let u3 = pos[q.d].sub(pos[q.a]);
            let w = u1.dot(u2.cross(u3));
            energy += 0.5 * q.k * w * w;
            let coeff = q.k * w;
            let gb = u2.cross(u3).scale(coeff);
            let gc = u3.cross(u1).scale(coeff);
            let gd = u1.cross(u2).scale(coeff);
            forces[q.b] = forces[q.b].sub(gb);
            forces[q.c] = forces[q.c].sub(gc);
            forces[q.d] = forces[q.d].sub(gd);
            forces[q.a] = forces[q.a].add(gb.add(gc).add(gd));
        }

        // 5. Chiral volume restraints (one-sided barrier preventing stereocenter inversion)
        let k_chiral = 18.0;
        for term in &self.chiral_terms {
            match *term {
                ChiralTerm::Tetrahedral {
                    n0,
                    n1,
                    n2,
                    n3,
                    target_sign,
                    v_min,
                } => {
                    let u1 = pos[n1].sub(pos[n0]);
                    let u2 = pos[n2].sub(pos[n0]);
                    let u3 = pos[n3].sub(pos[n0]);
                    let vol = u1.dot(u2.cross(u3));
                    if target_sign * vol < v_min {
                        let diff = vol - target_sign * v_min;
                        energy += 0.5 * k_chiral * diff * diff;
                        let coeff = k_chiral * diff;
                        let g1 = u2.cross(u3).scale(coeff);
                        let g2 = u3.cross(u1).scale(coeff);
                        let g3 = u1.cross(u2).scale(coeff);
                        forces[n1] = forces[n1].sub(g1);
                        forces[n2] = forces[n2].sub(g2);
                        forces[n3] = forces[n3].sub(g3);
                        forces[n0] = forces[n0].add(g1.add(g2).add(g3));
                    }
                }
                ChiralTerm::Pyramidal {
                    center,
                    n0,
                    n1,
                    n2,
                    target_sign,
                    v_min,
                } => {
                    let v0 = pos[n0].sub(pos[center]);
                    let v1 = pos[n1].sub(pos[center]);
                    let v2 = pos[n2].sub(pos[center]);
                    let vol = v0.dot(v1.cross(v2));
                    if target_sign * vol < v_min {
                        let diff = vol - target_sign * v_min;
                        energy += 0.5 * k_chiral * diff * diff;
                        let coeff = k_chiral * diff;
                        let g0 = v1.cross(v2).scale(coeff);
                        let g1 = v2.cross(v0).scale(coeff);
                        let g2 = v0.cross(v1).scale(coeff);
                        forces[n0] = forces[n0].sub(g0);
                        forces[n1] = forces[n1].sub(g1);
                        forces[n2] = forces[n2].sub(g2);
                        forces[center] = forces[center].add(g0.add(g1).add(g2));
                    }
                }
            }
        }

        // 6. Soft wedge z-handedness guard (zero force at equilibrium, prevents global z-flip)
        let k_wedge = 30.0;
        let min_wedge_dz = 0.35;
        for w in &self.wedges {
            let dz = pos[w.target].z - pos[w.pivot].z;
            if w.sign * dz < min_wedge_dz {
                let diff = dz - w.sign * min_wedge_dz;
                energy += 0.5 * k_wedge * diff * diff;
                let fz = -k_wedge * diff;
                forces[w.target].z += fz;
                forces[w.pivot].z -= fz;
            }
        }

        // 7. Soft non-bonded steric repulsion (pairs at graph distance >= 3 within 0.85*(r_i+r_j))
        let k_nb = 45.0;
        for &(i, j, r_min) in nb_pairs {
            let diff = pos[i].sub(pos[j]);
            let r_sq = diff.norm_sq();
            if r_sq >= r_min * r_min {
                continue;
            }
            let (r, dir) = if r_sq > 1e-12 {
                let r = r_sq.sqrt();
                (r, diff.scale(1.0 / r))
            } else {
                let ang = ((i * 53 + j * 19) as f64) * 0.9;
                (1e-6, Vec3::new(ang.cos(), ang.sin(), 0.25).normalized_or(Vec3::new(1.0, 0.0, 0.0)))
            };
            let overlap = r_min - r;
            energy += 0.5 * k_nb * overlap * overlap;
            let fv = dir.scale(k_nb * overlap);
            forces[i] = forces[i].add(fv);
            forces[j] = forces[j].sub(fv);
        }

        energy
    }
}

/// Generates a 3D conformer from a 2D [`SceneGraph`] using deterministic stereochemical seeding,
/// optional explicit 3D implicit-hydrogen sprouting, and fast UFF-inspired force-field relaxation.
#[must_use]
pub fn generate_conformer_3d(scene: &SceneGraph, include_hydrogens: bool) -> Conformer3D {
    if scene.atoms.is_empty() {
        return Conformer3D {
            atoms: Vec::new(),
            bonds: Vec::new(),
            energy_kcal: 0.0,
            bounding_radius_a: 0.0,
            atom_count: 0,
            heavy_atom_count: 0,
        };
    }

    // 1. Collect up to MAX_3D_ATOMS scene atoms and map AtomId -> dense index.
    let n_scene = scene.atoms.len().min(MAX_3D_ATOMS);
    let scene_atoms = &scene.atoms[..n_scene];
    let mut id_to_idx: HashMap<AtomId, usize> = HashMap::with_capacity(n_scene);
    let mut used_ids: HashSet<u64> = HashSet::with_capacity(n_scene * 2);
    let mut max_raw_id: u64 = 0;

    for (idx, a) in scene_atoms.iter().enumerate() {
        id_to_idx.insert(a.id, idx);
        let raw = a.id.raw();
        used_ids.insert(raw);
        if raw > max_raw_id {
            max_raw_id = raw;
        }
    }

    // Collect valid, deduplicated bonds within the kept scene atoms.
    let mut scene_bonds: Vec<(usize, usize, BondOrder, BondStereo)> = Vec::new();
    let mut seen_bond_pairs: HashSet<(usize, usize)> = HashSet::new();
    let mut adj: Vec<Vec<(usize, BondOrder)>> = vec![Vec::new(); n_scene];

    for b in &scene.bonds {
        let (Some(&u), Some(&v)) = (id_to_idx.get(&b.begin), id_to_idx.get(&b.end)) else {
            continue;
        };
        if u == v {
            continue;
        }
        let key = if u < v { (u, v) } else { (v, u) };
        if !seen_bond_pairs.insert(key) {
            continue;
        }
        scene_bonds.push((u, v, b.order, b.stereo));
        adj[u].push((v, b.order));
        adj[v].push((u, b.order));
    }

    // 2. Compute 2D-to-3D scale factor (default 14.4 pt -> 1.50 Å; adapt only if input scale is
    // wildly outside typical typographic point ranges [6.0, 40.0] pt).
    let mut bond_lens_pt: Vec<f64> = scene_bonds
        .iter()
        .filter_map(|&(u, v, _, _)| {
            let pu = scene_atoms[u].position;
            let pv = scene_atoms[v].position;
            if pu.is_finite() && pv.is_finite() {
                let d = (pu.x - pv.x).hypot(pu.y - pv.y);
                (d.is_finite() && d > 1e-4).then_some(d)
            } else {
                None
            }
        })
        .collect();
    let scale = if bond_lens_pt.is_empty() {
        DEFAULT_PT_TO_ANGSTROM
    } else {
        bond_lens_pt.sort_by(f64::total_cmp);
        let median = bond_lens_pt[bond_lens_pt.len() / 2];
        if (6.0..=40.0).contains(&median) {
            DEFAULT_PT_TO_ANGSTROM
        } else {
            let s = 1.50 / median;
            if s.is_finite() && s > 0.0 {
                s
            } else {
                DEFAULT_PT_TO_ANGSTROM
            }
        }
    };

    // Convert 2D coordinates to Ångströms, clamping extreme finite coordinates (> 1e6 Å)
    // before centroid summation so huge inputs cannot overflow centroid or force-field norms.
    const MAX_COORD_ANGSTROM: f64 = 1e6;
    let sanitize_coord = |v: f64| -> f64 {
        if !v.is_finite() {
            return 0.0;
        }
        let scaled = v * scale;
        if scaled.is_finite() {
            scaled.clamp(-MAX_COORD_ANGSTROM, MAX_COORD_ANGSTROM)
        } else if scaled.is_sign_positive() {
            MAX_COORD_ANGSTROM
        } else {
            -MAX_COORD_ANGSTROM
        }
    };
    let mut pos: Vec<Vec3> = Vec::with_capacity(n_scene * 2);
    let mut centroid = Vec3::ZERO;
    for a in scene_atoms {
        let p = Vec3::new(sanitize_coord(a.position.x), sanitize_coord(a.position.y), 0.0);
        centroid = centroid.add(p);
        pos.push(p);
    }
    centroid = centroid.scale(1.0 / (n_scene as f64));
    for p in &mut pos {
        *p = p.sub(centroid);
    }

    // Deterministically nudge exactly coincident atoms to avoid zero-length gradients.
    for i in 0..n_scene {
        for j in (i + 1)..n_scene {
            if pos[i].sub(pos[j]).norm_sq() < 1e-8 {
                let ang = ((i * 13 + j * 29) as f64) * 0.618;
                pos[j] = pos[j].add(Vec3::new(0.15 * ang.cos(), 0.15 * ang.sin(), 0.05));
            }
        }
    }

    // 3. Graph perception: rings, aromaticity, hybridization, chiral centers.
    let mut elements: Vec<String> = scene_atoms
        .iter()
        .map(|a| {
            let trimmed = a.element.trim();
            if trimmed.is_empty() {
                "C".to_owned()
            } else {
                trimmed.to_owned()
            }
        })
        .collect();
    let mut formal_charges: Vec<i8> = scene_atoms.iter().map(|a| a.formal_charge).collect();
    let mut atom_ids: Vec<u64> = scene_atoms.iter().map(|a| a.id.raw()).collect();
    let mut is_implicit_h: Vec<bool> = vec![false; n_scene];

    let rings = find_small_rings(n_scene, &adj);
    let (mut is_aromatic_atom, aromatic_bonds, aromatic_ring_indices) =
        detect_aromaticity(n_scene, &elements, &adj, &rings);

    let mut hybridizations: Vec<Hybridization> = (0..n_scene)
        .map(|i| {
            let ords: Vec<BondOrder> = adj[i].iter().map(|&(_, o)| o).collect();
            classify_hybridization(&elements[i], formal_charges[i], &ords, is_aromatic_atom[i])
        })
        .collect();

    // Precompute implicit hydrogen counts per scene atom.
    let implicit_h_counts: Vec<usize> = (0..n_scene)
        .map(|i| {
            let ords: Vec<BondOrder> = adj[i].iter().map(|&(_, o)| o).collect();
            infer_implicit_h_count(&scene_atoms[i], &ords, is_aromatic_atom[i])
        })
        .collect();

    // Identify chiral centers (sp3 atoms with 4 total substituents and either CIP label or wedge).
    let mut has_wedge_pivot = vec![false; n_scene];
    for &(u, _v, _ord, stereo) in &scene_bonds {
        if matches!(stereo, BondStereo::SolidWedge | BondStereo::HashedWedge) {
            has_wedge_pivot[u] = true;
        }
    }
    let mut is_chiral_center: Vec<bool> = (0..n_scene)
        .map(|i| {
            if hybridizations[i] != Hybridization::Sp3 || is_aromatic_atom[i] {
                return false;
            }
            let total_coord = adj[i].len() + implicit_h_counts[i];
            if total_coord != 4 {
                return false;
            }
            scene_atoms[i].cip.is_some() || has_wedge_pivot[i]
        })
        .collect();

    // 4. Initial 3D Z-seeding:
    //    4a. Saturated 6-membered rings -> real chair conformation (±0.25 Å alternating z).
    //    4b. Saturated 5-membered rings -> gentle envelope pucker.
    let mut seeded_ring_atom = vec![false; n_scene];
    for ring in &rings {
        let len = ring.len();
        if len == 6 {
            let all_sp3_single = ring.iter().all(|&u| {
                !is_aromatic_atom[u] && hybridizations[u] == Hybridization::Sp3
            }) && (0..len).all(|k| {
                bond_order_between(&adj, ring[k], ring[(k + 1) % len]) == Some(BondOrder::Single)
            });
            if all_sp3_single {
                // Align phase with any already-seeded shared atom (e.g. fused decalin).
                let mut phase = 1.0;
                for (k, &u) in ring.iter().enumerate() {
                    if seeded_ring_atom[u] && pos[u].z.abs() > 0.05 {
                        let expected_sign = if k % 2 == 0 { 1.0 } else { -1.0 };
                        if pos[u].z * expected_sign < 0.0 {
                            phase = -1.0;
                        }
                        break;
                    }
                }
                for (k, &u) in ring.iter().enumerate() {
                    if !seeded_ring_atom[u] {
                        let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
                        pos[u].z = 0.25 * sign * phase;
                        seeded_ring_atom[u] = true;
                    }
                }
            }
        } else if len == 5 {
            let all_sp3_single = ring.iter().all(|&u| {
                !is_aromatic_atom[u] && hybridizations[u] == Hybridization::Sp3
            }) && (0..len).all(|k| {
                bond_order_between(&adj, ring[k], ring[(k + 1) % len]) == Some(BondOrder::Single)
            });
            if all_sp3_single {
                let pucker = [0.24, -0.08, 0.04, 0.04, -0.08];
                for (k, &u) in ring.iter().enumerate() {
                    if !seeded_ring_atom[u] {
                        pos[u].z = pucker[k];
                        seeded_ring_atom[u] = true;
                    }
                }
            }
        }
    }

    //    4c. Respect 2D stereochemistry wedges (SolidWedge -> +0.75 Å, HashedWedge -> -0.75 Å).
    let mut wedges: Vec<WedgeConstraint> = Vec::new();
    let mut wedged_targets: HashSet<usize> = HashSet::new();
    for &(u, v, _ord, stereo) in &scene_bonds {
        let sign = match stereo {
            BondStereo::SolidWedge => 1.0,
            BondStereo::HashedWedge => -1.0,
            _ => continue,
        };
        if is_aromatic_atom[u] || hybridizations[u] != Hybridization::Sp3 {
            continue;
        }
        pos[v].z = pos[u].z + 0.75 * sign;
        wedged_targets.insert(v);
        wedges.push(WedgeConstraint {
            pivot: u,
            target: v,
            sign,
        });
    }

    //    4d. Deterministic alternating ±z offsets for un-wedged tetrahedral sp3 atoms so branched
    //        sp3 centers break planar symmetry (while keeping aromatic rings & sp2 planes flat).
    for u in 0..n_scene {
        if hybridizations[u] != Hybridization::Sp3 || is_aromatic_atom[u] {
            continue;
        }
        // Keep atoms directly attached to an sp2/aromatic atom in the sp2 plane.
        let attached_to_planar = adj[u]
            .iter()
            .any(|&(nb, _)| is_aromatic_atom[nb] || hybridizations[nb] == Hybridization::Sp2);

        if adj[u].len() >= 3 {
            // If all neighbors of a tertiary/quaternary sp3 center are coplanar, break symmetry.
            let max_dz = adj[u]
                .iter()
                .map(|&(nb, _)| (pos[nb].z - pos[u].z).abs())
                .fold(0.0_f64, f64::max);
            if max_dz < 0.05 {
                let mut alt = 1.0;
                for &(nb, _) in &adj[u] {
                    if !is_aromatic_atom[nb]
                        && hybridizations[nb] == Hybridization::Sp3
                        && !seeded_ring_atom[nb]
                        && !wedged_targets.contains(&nb)
                    {
                        pos[nb].z = pos[u].z + 0.35 * alt;
                        alt = -alt;
                    }
                }
            }
        } else if !seeded_ring_atom[u]
            && !wedged_targets.contains(&u)
            && !attached_to_planar
            && pos[u].z.abs() < 1e-6
        {
            // Subtle deterministic stagger along saturated acyclic chains.
            let sign = if u % 2 == 0 { 1.0 } else { -1.0 };
            pos[u].z = 0.12 * sign;
        }
    }

    // 5. Build complete bond list and optionally sprout explicit 3D implicit hydrogens.
    let mut bonds: Vec<InternalBond> = Vec::with_capacity(scene_bonds.len() + n_scene * 2);
    let mut full_adj: Vec<Vec<usize>> = vec![Vec::new(); n_scene];

    for &(u, v, ord, _stereo) in &scene_bonds {
        let key = if u < v { (u, v) } else { (v, u) };
        let is_arom = aromatic_bonds.contains(&key);
        let code = bond_order_code(ord);
        let target_len = target_bond_length(&elements[u], &elements[v], code, is_arom);
        let involves_h = is_hydrogen_symbol(&elements[u]) || is_hydrogen_symbol(&elements[v]);
        let k_bond = bond_force_constant(code, is_arom, involves_h);
        bonds.push(InternalBond {
            a: u,
            b: v,
            order: code,
            is_aromatic: is_arom,
            target_len,
            k_bond,
        });
        full_adj[u].push(v);
        full_adj[v].push(u);
    }

    if include_hydrogens {
        let mut next_h_id = max_raw_id.saturating_add(1).max(1_000_000);
        for i in 0..n_scene {
            if pos.len() >= MAX_3D_ATOMS {
                break;
            }
            let h_count = implicit_h_counts[i].min(MAX_3D_ATOMS - pos.len());
            if h_count == 0 {
                continue;
            }

            let pi = pos[i];
            let existing_dirs: Vec<Vec3> = full_adj[i]
                .iter()
                .map(|&nb| pos[nb].sub(pi).normalized_or(Vec3::new(1.0, 0.0, 0.0)))
                .collect();

            // Find a reference direction from a neighbor's neighbor for staggered / coplanar placement.
            let second_nb_dir = if full_adj[i].len() == 1 {
                let nb = full_adj[i][0];
                full_adj[nb]
                    .iter()
                    .copied()
                    .find(|&n2| n2 != i)
                    .map(|n2| pos[n2].sub(pos[nb]).normalized_or(Vec3::new(0.0, 1.0, 0.0)))
            } else {
                None
            };

            let dirs = sprout_hydrogen_directions(
                i,
                hybridizations[i],
                &elements[i],
                h_count,
                &existing_dirs,
                second_nb_dir,
            );
            let r_xh = target_bond_length(&elements[i], "H", 1, false);

            for dir in dirs {
                if pos.len() >= MAX_3D_ATOMS {
                    break;
                }
                while used_ids.contains(&next_h_id) {
                    next_h_id = next_h_id.wrapping_add(1);
                }
                used_ids.insert(next_h_id);
                let h_idx = pos.len();
                pos.push(pi.add(dir.scale(r_xh)));
                elements.push("H".to_owned());
                formal_charges.push(0);
                atom_ids.push(next_h_id);
                is_implicit_h.push(true);
                is_aromatic_atom.push(false);
                is_chiral_center.push(false);
                hybridizations.push(Hybridization::Sp3);
                full_adj.push(vec![i]);
                full_adj[i].push(h_idx);

                bonds.push(InternalBond {
                    a: i,
                    b: h_idx,
                    order: 1,
                    is_aromatic: false,
                    target_len: r_xh,
                    k_bond: bond_force_constant(1, false, true),
                });
                next_h_id = next_h_id.wrapping_add(1);
            }
        }
    }

    let n_total = pos.len();

    // 6. Build force-field terms (angles, planarity, chirality, non-bonded exclusions).
    // Map each ring interior angle (i, center, k) -> smallest ring size containing it.
    let mut ring_angle_size: HashMap<(usize, usize, usize), usize> = HashMap::new();
    for ring in &rings {
        let len = ring.len();
        for idx in 0..len {
            let prev = ring[(idx + len - 1) % len];
            let curr = ring[idx];
            let next = ring[(idx + 1) % len];
            let (a, b) = if prev < next {
                (prev, next)
            } else {
                (next, prev)
            };
            ring_angle_size
                .entry((a, curr, b))
                .and_modify(|s| *s = (*s).min(len))
                .or_insert(len);
        }
    }

    let mut angles: Vec<AngleTerm> = Vec::new();
    for c in 0..n_total {
        let nbrs = &full_adj[c];
        let deg = nbrs.len();
        // Skip atoms with degree < 2 or high-coordination (>4) metal centers.
        if !(2..=4).contains(&deg) {
            continue;
        }
        let c_elem = canonical_element(&elements[c]);
        for a_idx in 0..deg {
            for b_idx in (a_idx + 1)..deg {
                let i = nbrs[a_idx];
                let k = nbrs[b_idx];
                let (lo, hi) = if i < k { (i, k) } else { (k, i) };
                let ring_sz = ring_angle_size.get(&(lo, c, hi)).copied();

                let theta0_deg = match ring_sz {
                    Some(3) => 60.0,
                    Some(4) => 88.0,
                    Some(5) => {
                        if is_aromatic_atom[c] || hybridizations[c] == Hybridization::Sp2 {
                            108.0
                        } else {
                            105.5
                        }
                    }
                    Some(6) => {
                        if is_aromatic_atom[c] || hybridizations[c] == Hybridization::Sp2 {
                            120.0
                        } else {
                            TETRAHEDRAL_RAD.to_degrees()
                        }
                    }
                    _ => match hybridizations[c] {
                        Hybridization::Sp => 180.0,
                        Hybridization::Sp2 => 120.0,
                        Hybridization::Sp3 => {
                            if c_elem == "O" && deg == 2 {
                                104.5
                            } else if c_elem == "S" && deg == 2 {
                                96.0
                            } else {
                                TETRAHEDRAL_RAD.to_degrees()
                            }
                        }
                    },
                };

                let involves_h =
                    is_hydrogen_symbol(&elements[i]) || is_hydrogen_symbol(&elements[k]);
                let is_linear = theta0_deg > 175.0;
                if is_linear {
                    angles.push(AngleTerm {
                        i,
                        c,
                        k,
                        is_linear: true,
                        cos_theta0: -1.0,
                        k_eff: 80.0,
                    });
                } else {
                    let theta0 = theta0_deg.to_radians();
                    let sin_sq = theta0.sin().powi(2).max(0.15);
                    let k_theta = if involves_h { 42.0 } else { 60.0 };
                    angles.push(AngleTerm {
                        i,
                        c,
                        k,
                        is_linear: false,
                        cos_theta0: theta0.cos(),
                        k_eff: k_theta / sin_sq,
                    });
                }
            }
        }
    }

    // Out-of-plane planarity for Sp2 / aromatic centers with 3 neighbors.
    let mut oop_centers: Vec<(usize, usize, usize, usize, f64)> = Vec::new();
    for c in 0..n_total {
        if (is_aromatic_atom[c] || hybridizations[c] == Hybridization::Sp2)
            && full_adj[c].len() == 3
        {
            let k_oop = if is_aromatic_atom[c] { 55.0 } else { 40.0 };
            oop_centers.push((c, full_adj[c][0], full_adj[c][1], full_adj[c][2], k_oop));
        }
    }

    // 4-atom planarity for aromatic rings and double bonds between two Sp2 centers.
    let mut quad_planar: Vec<QuadPlanarityTerm> = Vec::new();
    for &r_idx in &aromatic_ring_indices {
        let ring = &rings[r_idx];
        let len = ring.len();
        for idx in 0..len {
            quad_planar.push(QuadPlanarityTerm {
                a: ring[idx],
                b: ring[(idx + 1) % len],
                c: ring[(idx + 2) % len],
                d: ring[(idx + 3) % len],
                k: 30.0,
            });
        }
    }
    for b in &bonds {
        if b.order == 2
            && !b.is_aromatic
            && hybridizations[b.a] == Hybridization::Sp2
            && hybridizations[b.b] == Hybridization::Sp2
        {
            let nbrs_a: Vec<usize> = full_adj[b.a].iter().copied().filter(|&x| x != b.b).collect();
            let nbrs_b: Vec<usize> = full_adj[b.b].iter().copied().filter(|&x| x != b.a).collect();
            for &na in &nbrs_a {
                for &nb in &nbrs_b {
                    quad_planar.push(QuadPlanarityTerm {
                        a: na,
                        b: b.a,
                        c: b.b,
                        d: nb,
                        k: 16.0,
                    });
                }
            }
        }
    }

    // Chiral volume restraints capturing seeded wedge/hash handedness.
    let mut chiral_terms: Vec<ChiralTerm> = Vec::new();
    for c in 0..n_scene {
        if !is_chiral_center[c] {
            continue;
        }
        let nbrs = &full_adj[c];
        if nbrs.len() == 4 {
            let (n0, n1, n2, n3) = (nbrs[0], nbrs[1], nbrs[2], nbrs[3]);
            let u1 = pos[n1].sub(pos[n0]);
            let u2 = pos[n2].sub(pos[n0]);
            let u3 = pos[n3].sub(pos[n0]);
            let vol = u1.dot(u2.cross(u3));
            let target_sign = if vol.abs() > 1e-4 {
                vol.signum()
            } else {
                1.0
            };
            chiral_terms.push(ChiralTerm::Tetrahedral {
                n0,
                n1,
                n2,
                n3,
                target_sign,
                v_min: 3.0,
            });
        } else if nbrs.len() == 3 {
            let (n0, n1, n2) = (nbrs[0], nbrs[1], nbrs[2]);
            let v0 = pos[n0].sub(pos[c]);
            let v1 = pos[n1].sub(pos[c]);
            let v2 = pos[n2].sub(pos[c]);
            let vol = v0.dot(v1.cross(v2));
            let target_sign = if vol.abs() > 1e-4 {
                vol.signum()
            } else {
                1.0
            };
            chiral_terms.push(ChiralTerm::Pyramidal {
                center: c,
                n0,
                n1,
                n2,
                target_sign,
                v_min: 1.0,
            });
        }
    }

    // Exclusions: graph distance <= 2 (1-2 bonded pairs and 1-3 angle pairs).
    let mut exclusions = ExclusionMatrix::new(n_total);
    for (u, nbrs) in full_adj.iter().enumerate() {
        exclusions.set(u, u);
        for &v in nbrs {
            exclusions.set(u, v);
        }
        for i in 0..nbrs.len() {
            for j in (i + 1)..nbrs.len() {
                exclusions.set(nbrs[i], nbrs[j]);
            }
        }
    }

    let vdw_radii: Vec<f64> = elements.iter().map(|e| element_vdw_radius(e)).collect();

    let ff = ForceField {
        bonds,
        angles,
        oop_centers,
        quad_planar,
        chiral_terms,
        wedges,
        vdw_radii,
        exclusions,
    };

    // 7. Fast deterministic FIRE / damped velocity-Verlet relaxation (~200 iterations).
    let mut forces = vec![Vec3::ZERO; n_total];
    let mut vel = vec![Vec3::ZERO; n_total];
    let mut best_pos = pos.clone();
    let mut nb_pairs = ff.build_neighbor_list(&pos, 1.4);
    let mut best_energy = ff.eval(&pos, &mut forces, &nb_pairs);

    if n_total >= 2 {
        let max_iters = 220usize;
        let mut dt = 0.020_f64;
        let dt_max = 0.042_f64;
        let dt_min = 0.006_f64;
        let mut alpha = 0.15_f64;
        let mut n_pos = 0usize;
        let max_disp = 0.10_f64;

        for iter in 0..max_iters {
            if iter > 0 && iter % 25 == 0 {
                nb_pairs = ff.build_neighbor_list(&pos, 1.4);
            }
            let energy = ff.eval(&pos, &mut forces, &nb_pairs);
            if energy.is_finite() && energy < best_energy {
                best_energy = energy;
                best_pos.clone_from(&pos);
            }

            let mut max_f_sq = 0.0_f64;
            let mut power = 0.0_f64;
            let mut v_sq_sum = 0.0_f64;
            let mut f_sq_sum = 0.0_f64;
            for i in 0..n_total {
                let fi = forces[i];
                let vi = vel[i];
                let f2 = fi.norm_sq();
                if f2 > max_f_sq {
                    max_f_sq = f2;
                }
                power += vi.dot(fi);
                v_sq_sum += vi.norm_sq();
                f_sq_sum += f2;
            }

            if iter >= 20 && max_f_sq < 1e-6 {
                break;
            }

            if power > 0.0 {
                if f_sq_sum > 1e-18 {
                    let ratio = (v_sq_sum / f_sq_sum).sqrt();
                    let one_minus_a = 1.0 - alpha;
                    let a_ratio = alpha * ratio;
                    for i in 0..n_total {
                        vel[i] = vel[i].scale(one_minus_a).add(forces[i].scale(a_ratio));
                    }
                }
                n_pos += 1;
                if n_pos > 5 {
                    dt = (dt * 1.08).min(dt_max);
                    alpha *= 0.99;
                }
            } else {
                vel.fill(Vec3::ZERO);
                dt = (dt * 0.5).max(dt_min);
                alpha = 0.15;
                n_pos = 0;
            }

            for i in 0..n_total {
                let mut vi = vel[i].add(forces[i].scale(dt));
                let mut disp = vi.scale(dt);
                let disp_sq = disp.norm_sq();
                if disp_sq > max_disp * max_disp {
                    let s = max_disp / disp_sq.sqrt();
                    disp = disp.scale(s);
                    vi = vi.scale(s);
                }
                vel[i] = vi;
                pos[i] = pos[i].add(disp);
            }
        }

        // Final energy check at the last iterate.
        nb_pairs = ff.build_neighbor_list(&pos, 1.4);
        let final_e = ff.eval(&pos, &mut forces, &nb_pairs);
        if final_e.is_finite() && final_e < best_energy {
            best_energy = final_e;
            best_pos = pos;
        }
    }

    // 8. Center final conformer at exact (0, 0, 0) and sanitize finiteness.
    for p in &mut best_pos {
        if !p.x.is_finite() {
            p.x = 0.0;
        }
        if !p.y.is_finite() {
            p.y = 0.0;
        }
        if !p.z.is_finite() {
            p.z = 0.0;
        }
    }
    let mut final_centroid = Vec3::ZERO;
    for &p in &best_pos {
        final_centroid = final_centroid.add(p);
    }
    final_centroid = final_centroid.scale(1.0 / (n_total as f64));
    for p in &mut best_pos {
        *p = p.sub(final_centroid);
    }

    let mut out_atoms = Vec::with_capacity(n_total);
    let mut bounding_radius_a = 0.0_f64;
    let mut heavy_atom_count = 0usize;

    for i in 0..n_total {
        let props = element_props(&elements[i]);
        let p = best_pos[i];
        let r_ext = p.norm() + props.vdw_a;
        if r_ext > bounding_radius_a {
            bounding_radius_a = r_ext;
        }
        if !is_hydrogen_symbol(&elements[i]) {
            heavy_atom_count += 1;
        }
        out_atoms.push(Atom3D {
            id: atom_ids[i],
            element: elements[i].clone(),
            x: p.x,
            y: p.y,
            z: p.z,
            formal_charge: formal_charges[i],
            cpk_color_hex: props.cpk_hex.to_owned(),
            vdw_radius_a: props.vdw_a,
            covalent_radius_a: props.cov_a,
            is_implicit_h: is_implicit_h[i],
            is_chiral_center: is_chiral_center[i],
        });
    }

    let out_bonds: Vec<Bond3D> = ff
        .bonds
        .into_iter()
        .map(|b| Bond3D {
            begin_idx: b.a,
            end_idx: b.b,
            order: b.order,
        })
        .collect();

    let energy_kcal = if best_energy.is_finite() {
        best_energy
    } else {
        0.0
    };

    Conformer3D {
        atom_count: out_atoms.len(),
        heavy_atom_count,
        atoms: out_atoms,
        bonds: out_bonds,
        energy_kcal,
        bounding_radius_a,
    }
}

/// Exports a [`Conformer3D`] in standard `.xyz` coordinate format.
#[must_use]
pub fn export_xyz(conf: &Conformer3D, title: &str) -> String {
    let clean_title: String = title
        .chars()
        .map(|c| if c == '\r' || c == '\n' { ' ' } else { c })
        .collect();

    let mut out = String::with_capacity(conf.atoms.len() * 44 + clean_title.len() + 16);
    let _ = writeln!(out, "{}", conf.atoms.len());
    let _ = writeln!(out, "{clean_title}");
    for atom in &conf.atoms {
        let el = if atom.element.trim().is_empty() {
            "X"
        } else {
            atom.element.trim()
        };
        let _ = writeln!(
            out,
            "{el:<2} {:12.6} {:12.6} {:12.6}",
            atom.x, atom.y, atom.z
        );
    }
    out
}

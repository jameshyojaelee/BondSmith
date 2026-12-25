//! Pure-Rust medicinal chemistry physicochemical descriptors, Lipinski/Veber rules,
//! Bickerton QED, functional-group pKa estimation, and clean-room structural alerts.
//!
//! Operates directly on [`Molecule2D`] (from RDKit) or on a lightweight [`DescriptorGraph`]
//! when `libchem_rdkit` is not loaded.

use std::collections::{HashSet, VecDeque};

use serde::{Deserialize, Serialize};

use crate::mass::Composition;
use crate::types::{BondKind, Molecule2D};

/// Lightweight atom node for [`DescriptorGraph`], usable without RDKit.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct DescriptorAtom {
    /// Atomic number (`1` = H, `6` = C, `7` = N, `8` = O, ...; `0` = dummy).
    pub atomic_num: u8,
    /// Mass number if isotopically labelled, else `0` (natural abundance).
    pub isotope: u16,
    /// Formal charge.
    pub formal_charge: i32,
    /// Implicit hydrogen count (not including explicit H atoms present as graph nodes).
    pub num_hs: u32,
    /// Whether this atom is aromatic.
    pub aromatic: bool,
}

impl DescriptorAtom {
    /// Creates a neutral, unlabelled atom with the given atomic number, implicit H count,
    /// and aromaticity flag.
    pub fn new(atomic_num: u8, num_hs: u32, aromatic: bool) -> Self {
        Self {
            atomic_num,
            isotope: 0,
            formal_charge: 0,
            num_hs,
            aromatic,
        }
    }
}

/// Lightweight bond edge for [`DescriptorGraph`], usable without RDKit.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct DescriptorBond {
    /// Index of begin atom in [`DescriptorGraph::atoms`].
    pub begin: usize,
    /// Index of end atom in [`DescriptorGraph::atoms`].
    pub end: usize,
    /// Kekulé bond order (or [`BondKind::Aromatic`]).
    pub kind: BondKind,
    /// Whether this bond is aromatic.
    pub aromatic: bool,
}

/// Lightweight molecular graph input for pure-Rust descriptor calculation when RDKit is not
/// loaded.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct DescriptorGraph {
    /// Graph atoms.
    pub atoms: Vec<DescriptorAtom>,
    /// Graph bonds.
    pub bonds: Vec<DescriptorBond>,
    /// Sum of formal charges across the molecule.
    pub net_charge: i32,
}

impl DescriptorGraph {
    /// Empty molecular graph.
    pub fn new() -> Self {
        Self::default()
    }

    /// Adds an atom and returns its index.
    pub fn add_atom(&mut self, atom: DescriptorAtom) -> usize {
        self.net_charge += atom.formal_charge;
        let idx = self.atoms.len();
        self.atoms.push(atom);
        idx
    }

    /// Adds a bond between `begin` and `end`.
    pub fn add_bond(&mut self, begin: usize, end: usize, kind: BondKind, aromatic: bool) {
        self.bonds.push(DescriptorBond {
            begin,
            end,
            kind,
            aromatic: aromatic || kind == BondKind::Aromatic,
        });
    }

    /// Computes elemental / isotopic [`Composition`] including implicit hydrogens.
    pub fn composition(&self) -> Composition {
        let mut comp = Composition::new();
        for a in &self.atoms {
            if a.atomic_num > 0 {
                comp.add(a.atomic_num, a.isotope, 1);
            }
            if a.num_hs > 0 {
                comp.add(1, 0, a.num_hs);
            }
        }
        comp.set_net_charge(self.net_charge);
        comp
    }
}

impl From<&Molecule2D> for DescriptorGraph {
    fn from(mol: &Molecule2D) -> Self {
        let atoms = mol
            .atoms
            .iter()
            .map(|a| DescriptorAtom {
                atomic_num: a.atomic_num,
                isotope: a.isotope,
                formal_charge: a.formal_charge,
                num_hs: a.num_hs,
                aromatic: a.aromatic,
            })
            .collect();
        let bonds = mol
            .bonds
            .iter()
            .map(|b| DescriptorBond {
                begin: b.begin as usize,
                end: b.end as usize,
                kind: b.kind,
                aromatic: b.aromatic || b.kind == BondKind::Aromatic,
            })
            .collect();
        Self {
            atoms,
            bonds,
            net_charge: mol.net_charge,
        }
    }
}

/// Whether an ionizable functional group is acidic (loses H⁺) or basic (gains H⁺).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PkaKind {
    /// Proton donor (HA ⇌ H⁺ + A⁻).
    Acidic,
    /// Proton acceptor (BH⁺ ⇌ H⁺ + B; reported value is pKₐ of conjugate acid BH⁺).
    Basic,
}

/// Estimated aqueous pKₐ for an ionizable functional group.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PkaEstimate {
    /// Atom index of the primary ionizable center in the input molecule/graph.
    pub atom_index: usize,
    /// Functional group classification (e.g. `"carboxylic acid"`, `"phenol"`, `"pyridine"`).
    pub group_name: String,
    /// Acidic or basic ionization.
    pub kind: PkaKind,
    /// Estimated aqueous pKₐ value.
    pub pka: f64,
    /// Short explanation of baseline value and substituent shifts applied.
    pub note: String,
}

/// Clean-room medicinal chemistry structural alert (reactive/promiscuous motif).
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct StructuralAlert {
    /// Alert class name (e.g. `"Michael acceptor"`, `"Nitroaromatic"`).
    pub name: String,
    /// Severity level (`"high"`, `"medium"`, or `"low"`).
    pub severity: String,
    /// Medicinal chemistry rationale for flagging this motif.
    pub description: String,
}

/// Complete medicinal chemistry physicochemical descriptor summary.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PhyschemDescriptors {
    /// Average molecular weight (Da, CIAAW standard atomic weights).
    pub molecular_weight: f64,
    /// Monoisotopic exact mass (Da, AME2020 + CODATA 2022 electron mass).
    pub exact_mass: f64,
    /// Wildman–Crippen (1999) atomic-contribution cLogP.
    pub clogp: f64,
    /// Ertl (2000) Topological Polar Surface Area (Å², N and O contributions).
    pub tpsa: f64,
    /// Lipinski H-bond donors (total N–H and O–H count).
    pub hbd: u32,
    /// Lipinski H-bond acceptors (total N + O atom count).
    pub hba: u32,
    /// Non-ring single bonds between non-terminal heavy atoms (excluding amides & triple-bond neighbors).
    pub rotatable_bonds: u32,
    /// Number of non-hydrogen heavy atoms.
    pub heavy_atom_count: u32,
    /// Number of rings in the Smallest Set of Smallest Rings (SSSR / cyclomatic number).
    pub ring_count: u32,
    /// Number of aromatic rings in the SSSR.
    pub aromatic_ring_count: u32,
    /// Fraction of carbon atoms that are sp³-hybridized (`0.0..=1.0`).
    pub fsp3: f64,
    /// Wildman–Crippen (1999) molar refractivity estimate (cm³/mol).
    pub molar_refractivity: f64,
    /// Number of Lipinski Rule-of-5 violations (`0..=4`).
    pub lipinski_violations: u32,
    /// True if `lipinski_violations <= 1`.
    pub lipinski_pass: bool,
    /// True if `rotatable_bonds <= 10 && tpsa <= 140.0` (Veber oral bioavailability criteria).
    pub veber_pass: bool,
    /// Bickerton et al. (2012) Quantitative Estimate of Drug-likeness (`0.0..=1.0`).
    pub qed: f64,
    /// Estimated aqueous pKₐ values for detected ionizable functional groups.
    pub pka_estimates: Vec<PkaEstimate>,
    /// Detected medicinal chemistry structural alerts.
    pub structural_alerts: Vec<StructuralAlert>,
}

/// Computes all physicochemical descriptors, drug-likeness scores, pKₐ estimates, and
/// structural alerts directly from a [`Molecule2D`].
pub fn compute_descriptors(mol: &Molecule2D) -> PhyschemDescriptors {
    let graph = DescriptorGraph::from(mol);
    let mut desc = compute_descriptors_from_graph(&graph);
    if desc.molecular_weight == 0.0 && mol.rdkit_avg_mw > 0.0 {
        desc.molecular_weight = mol.rdkit_avg_mw;
    }
    if desc.exact_mass == 0.0 && mol.rdkit_exact_mw > 0.0 {
        desc.exact_mass = mol.rdkit_exact_mw;
    }
    desc
}

/// Computes all physicochemical descriptors from a pure-Rust [`DescriptorGraph`].
pub fn compute_descriptors_from_graph(graph: &DescriptorGraph) -> PhyschemDescriptors {
    let ctx = MolContext::new(graph);
    let comp = graph.composition();
    let molecular_weight = comp.average_mass().unwrap_or(0.0);
    let exact_mass = comp.monoisotopic_mass().unwrap_or(0.0);

    let (clogp, molar_refractivity) = compute_wildman_crippen(&ctx);
    let tpsa = compute_tpsa_internal(&ctx, false);
    let hbd = compute_hbd(&ctx);
    let hba = compute_hba(&ctx);
    let rotatable_bonds = compute_rotatable_bonds(&ctx);
    let heavy_atom_count = ctx.heavy_atom_count;
    let ring_count = ctx.rings.len() as u32;
    let aromatic_ring_count = ctx.aromatic_ring_count;
    let fsp3 = compute_fsp3(&ctx);

    let mut lipinski_violations = 0u32;
    if molecular_weight > 500.0 {
        lipinski_violations += 1;
    }
    if clogp > 5.0 {
        lipinski_violations += 1;
    }
    if hbd > 5 {
        lipinski_violations += 1;
    }
    if hba > 10 {
        lipinski_violations += 1;
    }
    let lipinski_pass = lipinski_violations <= 1;
    let veber_pass = rotatable_bonds <= 10 && tpsa <= 140.0;

    let structural_alerts = detect_structural_alerts(&ctx);
    let qed = if graph.atoms.is_empty() {
        0.0
    } else {
        compute_qed(
            molecular_weight,
            clogp,
            hba,
            hbd,
            tpsa,
            rotatable_bonds,
            aromatic_ring_count,
            structural_alerts.len() as u32,
        )
    };
    let pka_estimates = estimate_pka(&ctx);

    PhyschemDescriptors {
        molecular_weight,
        exact_mass,
        clogp,
        tpsa,
        hbd,
        hba,
        rotatable_bonds,
        heavy_atom_count,
        ring_count,
        aromatic_ring_count,
        fsp3,
        molar_refractivity,
        lipinski_violations,
        lipinski_pass,
        veber_pass,
        qed,
        pka_estimates,
        structural_alerts,
    }
}

/// Computes Ertl (2000) Topological Polar Surface Area (Å²), optionally including S and P
/// contributions (`include_s_and_p = false` matches standard RDKit / PubChem / Veber TPSA).
pub fn compute_tpsa(graph: &DescriptorGraph, include_s_and_p: bool) -> f64 {
    let ctx = MolContext::new(graph);
    compute_tpsa_internal(&ctx, include_s_and_p)
}

// ============================================================================
// Internal molecular graph topology & ring perception
// ============================================================================

#[derive(Clone, Copy, Debug)]
struct AdjEntry {
    neighbor: usize,
    bond_idx: usize,
    kind: BondKind,
    aromatic: bool,
}

#[derive(Clone, Debug)]
struct RingInfo {
    atoms: Vec<usize>,
    bonds: Vec<usize>,
    aromatic: bool,
}

struct MolContext<'a> {
    graph: &'a DescriptorGraph,
    /// Heavy-atom adjacency list (only edges where both endpoints have `atomic_num > 1`).
    heavy_adj: Vec<Vec<AdjEntry>>,
    /// Total hydrogens attached to each atom (implicit `num_hs` + bonded explicit H nodes).
    total_hs: Vec<u32>,
    /// Whether each bond index is inside at least one ring (i.e., not a bridge).
    bond_in_ring: Vec<bool>,
    /// Whether each atom index is inside at least one ring.
    atom_in_ring: Vec<bool>,
    /// Whether each atom is in a 3-membered ring.
    atom_in_3_ring: Vec<bool>,
    /// Minimum Cycle Basis (SSSR) rings.
    rings: Vec<RingInfo>,
    /// Number of aromatic rings in `rings`.
    aromatic_ring_count: u32,
    /// Number of heavy atoms (`atomic_num > 1`).
    heavy_atom_count: u32,
    /// Number of rings each atom belongs to (in `rings`).
    atom_rings: Vec<Vec<usize>>,
}

impl<'a> MolContext<'a> {
    fn new(graph: &'a DescriptorGraph) -> Self {
        let n = graph.atoms.len();
        let m = graph.bonds.len();
        let mut heavy_adj: Vec<Vec<AdjEntry>> = vec![Vec::new(); n];
        let mut total_hs: Vec<u32> = graph.atoms.iter().map(|a| a.num_hs).collect();

        for (bi, b) in graph.bonds.iter().enumerate() {
            if b.begin >= n || b.end >= n || b.begin == b.end {
                continue;
            }
            let za = graph.atoms[b.begin].atomic_num;
            let zb = graph.atoms[b.end].atomic_num;
            if za == 1 && zb > 1 {
                total_hs[b.end] += 1;
            } else if zb == 1 && za > 1 {
                total_hs[b.begin] += 1;
            } else if za > 1 && zb > 1 {
                let arom = b.aromatic || b.kind == BondKind::Aromatic;
                heavy_adj[b.begin].push(AdjEntry {
                    neighbor: b.end,
                    bond_idx: bi,
                    kind: b.kind,
                    aromatic: arom,
                });
                heavy_adj[b.end].push(AdjEntry {
                    neighbor: b.begin,
                    bond_idx: bi,
                    kind: b.kind,
                    aromatic: arom,
                });
            }
        }

        let heavy_atom_count = graph.atoms.iter().filter(|a| a.atomic_num > 1).count() as u32;

        // 1. Exact bridge detection (Tarjan's algorithm) -> O(V + E) ring membership.
        let bond_in_ring = find_ring_bonds(n, m, &heavy_adj);
        let mut atom_in_ring = vec![false; n];
        for (bi, &in_r) in bond_in_ring.iter().enumerate() {
            if in_r {
                let b = &graph.bonds[bi];
                if b.begin < n && b.end < n {
                    atom_in_ring[b.begin] = true;
                    atom_in_ring[b.end] = true;
                }
            }
        }

        // 2. 3-membered ring detection (pair of heavy neighbors connected by a bond).
        let mut atom_in_3_ring = vec![false; n];
        for u in 0..n {
            if !atom_in_ring[u] {
                continue;
            }
            let adj = &heavy_adj[u];
            'outer: for i in 0..adj.len() {
                for j in (i + 1)..adj.len() {
                    let v = adj[i].neighbor;
                    let w = adj[j].neighbor;
                    if heavy_adj[v].iter().any(|e| e.neighbor == w) {
                        atom_in_3_ring[u] = true;
                        break 'outer;
                    }
                }
            }
        }

        // 3. Exact Minimum Cycle Basis (Horton's algorithm + GF(2) elimination) -> SSSR.
        let rings = find_sssr(graph, &heavy_adj, &bond_in_ring);
        let aromatic_ring_count = rings.iter().filter(|r| r.aromatic).count() as u32;
        let mut atom_rings = vec![Vec::new(); n];
        for (ri, r) in rings.iter().enumerate() {
            for &a in &r.atoms {
                atom_rings[a].push(ri);
            }
        }

        Self {
            graph,
            heavy_adj,
            total_hs,
            bond_in_ring,
            atom_in_ring,
            atom_in_3_ring,
            rings,
            aromatic_ring_count,
            heavy_atom_count,
            atom_rings,
        }
    }

    #[inline]
    fn is_heavy(&self, idx: usize) -> bool {
        self.graph.atoms[idx].atomic_num > 1
    }

    #[inline]
    fn z(&self, idx: usize) -> u8 {
        self.graph.atoms[idx].atomic_num
    }

    #[inline]
    fn is_aromatic(&self, idx: usize) -> bool {
        self.graph.atoms[idx].aromatic
    }

    /// Returns `(n_single, n_double, n_triple, n_aromatic)` among heavy-atom bonds of `idx`.
    fn bond_counts(&self, idx: usize) -> (u32, u32, u32, u32) {
        let mut s = 0;
        let mut d = 0;
        let mut t = 0;
        let mut a = 0;
        for e in &self.heavy_adj[idx] {
            if e.aromatic {
                a += 1;
            } else {
                match e.kind {
                    BondKind::Single | BondKind::Dative => s += 1,
                    BondKind::Double => d += 1,
                    BondKind::Triple => t += 1,
                    BondKind::Aromatic => a += 1,
                    _ => s += 1,
                }
            }
        }
        (s, d, t, a)
    }

    /// True if atom `u` is a carbonyl carbon `C(=O)` (including aromatic carbonyls like xanthines).
    fn is_carbonyl_c(&self, u: usize) -> bool {
        self.z(u) == 6
            && self
                .heavy_adj[u]
                .iter()
                .any(|e| !e.aromatic && e.kind == BondKind::Double && self.z(e.neighbor) == 8)
    }

    /// True if atom `u` is a thiocarbonyl carbon `C(=S)`.
    fn is_thiocarbonyl_c(&self, u: usize) -> bool {
        self.z(u) == 6
            && self
                .heavy_adj[u]
                .iter()
                .any(|e| !e.aromatic && e.kind == BondKind::Double && self.z(e.neighbor) == 16)
    }

    /// True if atom `u` is a sulfonyl sulfur `S(=O)2`.
    fn is_sulfonyl_s(&self, u: usize) -> bool {
        if self.z(u) != 16 {
            return false;
        }
        let ox_count = self.heavy_adj[u]
            .iter()
            .filter(|e| {
                let nb = e.neighbor;
                self.z(nb) == 8
                    && (e.kind == BondKind::Double
                        || (e.kind == BondKind::Single
                            && self.graph.atoms[nb].formal_charge == -1
                            && self.heavy_adj[nb].len() == 1))
            })
            .count();
        ox_count >= 2
    }

    /// True if atom `u` is a nitro nitrogen (`-N(=O)=O` or `-[N+](=O)[O-]`).
    fn is_nitro_n(&self, u: usize) -> bool {
        if self.z(u) != 7 || self.is_aromatic(u) {
            return false;
        }
        let mut ox_terminal = 0u32;
        for e in &self.heavy_adj[u] {
            let nb = e.neighbor;
            if self.z(nb) == 8
                && self.heavy_adj[nb].len() == 1
                && self.total_hs[nb] == 0
                && (e.kind == BondKind::Double || self.graph.atoms[nb].formal_charge == -1)
            {
                ox_terminal += 1;
            }
        }
        ox_terminal >= 2
    }

    /// True if atom `u` is a cyano carbon (`C#N`).
    fn is_cyano_c(&self, u: usize) -> bool {
        self.z(u) == 6
            && self
                .heavy_adj[u]
                .iter()
                .any(|e| !e.aromatic && e.kind == BondKind::Triple && self.z(e.neighbor) == 7)
    }

    /// True if atom `u` is an amide nitrogen (bonded to `C=O` or `C=S` by single bond, non-aromatic).
    fn is_amide_n(&self, u: usize) -> bool {
        self.z(u) == 7
            && !self.is_aromatic(u)
            && self.heavy_adj[u].iter().any(|e| {
                !e.aromatic
                    && e.kind == BondKind::Single
                    && (self.is_carbonyl_c(e.neighbor) || self.is_thiocarbonyl_c(e.neighbor))
            })
    }

    /// True if atom `u` is bonded to any heteroatom (`atomic_num` not in `{1, 6}`).
    fn has_heteroatom_neighbor(&self, u: usize) -> bool {
        self.heavy_adj[u]
            .iter()
            .any(|e| !matches!(self.z(e.neighbor), 1 | 6))
    }

    /// True if atom `u` is a halogen (`F, Cl, Br, I`).
    fn is_halogen(&self, u: usize) -> bool {
        matches!(self.z(u), 9 | 17 | 35 | 53)
    }
}

/// Tarjan's bridge-finding algorithm: a bond is in a ring iff it is NOT a bridge.
fn find_ring_bonds(n: usize, m: usize, adj: &[Vec<AdjEntry>]) -> Vec<bool> {
    let mut disc = vec![0u32; n];
    let mut low = vec![0u32; n];
    let mut is_bridge = vec![false; m];
    let mut timer = 0u32;

    // Iterative DFS to avoid stack overflow on giant molecules.
    for start in 0..n {
        if disc[start] != 0 || adj[start].is_empty() {
            continue;
        }
        // Stack entries: (node, parent_bond_idx, next_edge_cursor)
        let mut stack: Vec<(usize, Option<usize>, usize)> = Vec::new();
        timer += 1;
        disc[start] = timer;
        low[start] = timer;
        stack.push((start, None, 0));

        while let Some((u, parent_bond, cursor)) = stack.pop() {
            if cursor < adj[u].len() {
                stack.push((u, parent_bond, cursor + 1));
                let e = adj[u][cursor];
                if Some(e.bond_idx) == parent_bond {
                    continue;
                }
                let v = e.neighbor;
                if disc[v] == 0 {
                    timer += 1;
                    disc[v] = timer;
                    low[v] = timer;
                    stack.push((v, Some(e.bond_idx), 0));
                } else {
                    low[u] = low[u].min(disc[v]);
                }
            } else if let Some(pb) = parent_bond
                && let Some(&(parent, _, _)) = stack.last()
            {
                low[parent] = low[parent].min(low[u]);
                if low[u] > disc[parent] {
                    is_bridge[pb] = true;
                }
            }
        }
    }

    let mut in_ring = vec![false; m];
    for edges in adj.iter().take(n) {
        for e in edges {
            if !is_bridge[e.bond_idx] {
                in_ring[e.bond_idx] = true;
            }
        }
    }
    in_ring
}

/// Horton's exact Minimum Cycle Basis (SSSR) algorithm using BFS trees + GF(2) Gaussian
/// elimination over edge bitsets.
fn find_sssr(
    graph: &DescriptorGraph,
    adj: &[Vec<AdjEntry>],
    bond_in_ring: &[bool],
) -> Vec<RingInfo> {
    let n = graph.atoms.len();
    let m = graph.bonds.len();

    // Compute cyclomatic number on ring subgraph (edges with bond_in_ring == true).
    let mut ring_nodes = vec![false; n];
    let mut e_ring = 0usize;
    for (bi, &in_r) in bond_in_ring.iter().enumerate() {
        if in_r {
            e_ring += 1;
            ring_nodes[graph.bonds[bi].begin] = true;
            ring_nodes[graph.bonds[bi].end] = true;
        }
    }
    if e_ring == 0 {
        return Vec::new();
    }

    // Count vertices & connected components in the ring subgraph.
    let mut visited = vec![false; n];
    let mut v_ring = 0usize;
    let mut c_ring = 0usize;
    for start in 0..n {
        if !ring_nodes[start] || visited[start] {
            continue;
        }
        c_ring += 1;
        let mut q = VecDeque::new();
        q.push_back(start);
        visited[start] = true;
        while let Some(u) = q.pop_front() {
            v_ring += 1;
            for e in &adj[u] {
                if bond_in_ring[e.bond_idx] && !visited[e.neighbor] {
                    visited[e.neighbor] = true;
                    q.push_back(e.neighbor);
                }
            }
        }
    }
    let target_rank = e_ring.saturating_sub(v_ring) + c_ring;
    if target_rank == 0 {
        return Vec::new();
    }

    // Collect Horton candidate cycles from BFS rooted at each ring vertex.
    let mut candidates: Vec<Vec<usize>> = Vec::new();
    let mut seen_bond_sets: HashSet<Vec<usize>> = HashSet::new();

    for root in 0..n {
        if !ring_nodes[root] {
            continue;
        }
        let mut dist = vec![usize::MAX; n];
        let mut parent_node = vec![usize::MAX; n];
        let mut parent_bond = vec![usize::MAX; n];
        let mut q = VecDeque::new();
        dist[root] = 0;
        q.push_back(root);

        while let Some(u) = q.pop_front() {
            for e in &adj[u] {
                if !bond_in_ring[e.bond_idx] {
                    continue;
                }
                let v = e.neighbor;
                if dist[v] == usize::MAX {
                    dist[v] = dist[u] + 1;
                    parent_node[v] = u;
                    parent_bond[v] = e.bond_idx;
                    q.push_back(v);
                }
            }
        }

        // For every non-tree edge (u, v) in this component, trace paths to root.
        for (bi, &in_r) in bond_in_ring.iter().enumerate() {
            if !in_r {
                continue;
            }
            let b = &graph.bonds[bi];
            let u = b.begin;
            let v = b.end;
            if dist[u] == usize::MAX || dist[v] == usize::MAX {
                continue;
            }
            if parent_bond[u] == bi || parent_bond[v] == bi {
                continue;
            }
            // Only keep valid Horton cycles where the two paths intersect ONLY at `root`.
            let mut path_u_nodes = HashSet::new();
            let mut bonds = vec![bi];
            let mut cur = u;
            while cur != root {
                path_u_nodes.insert(cur);
                bonds.push(parent_bond[cur]);
                cur = parent_node[cur];
            }
            let mut cur_v = v;
            let mut disjoint = true;
            while cur_v != root {
                if path_u_nodes.contains(&cur_v) {
                    disjoint = false;
                    break;
                }
                bonds.push(parent_bond[cur_v]);
                cur_v = parent_node[cur_v];
            }
            if !disjoint {
                continue;
            }
            bonds.sort_unstable();
            if seen_bond_sets.insert(bonds.clone()) {
                candidates.push(bonds);
            }
        }
    }

    candidates.sort_by_key(Vec::len);

    // GF(2) Gaussian elimination over edge bitsets to select exact Minimum Cycle Basis.
    let words = m.div_ceil(64).max(1);
    let mut basis: Vec<(usize, Vec<u64>)> = Vec::with_capacity(target_rank);
    let mut selected: Vec<RingInfo> = Vec::with_capacity(target_rank);

    for bonds in candidates {
        if selected.len() == target_rank {
            break;
        }
        let mut vec_bits = vec![0u64; words];
        for &bi in &bonds {
            vec_bits[bi / 64] |= 1u64 << (bi % 64);
        }
        let mut reduced = vec_bits.clone();
        for (pivot, bvec) in &basis {
            if (reduced[pivot / 64] >> (pivot % 64)) & 1 == 1 {
                for (r, &bv) in reduced.iter_mut().zip(bvec.iter()) {
                    *r ^= bv;
                }
            }
        }
        // Find lowest set bit as pivot.
        if let Some(pivot) = first_set_bit(&reduced) {
            basis.push((pivot, reduced));
            let mut atom_set = Vec::with_capacity(bonds.len());
            let mut all_aromatic = true;
            for &bi in &bonds {
                let b = &graph.bonds[bi];
                if !b.aromatic
                    || !graph.atoms[b.begin].aromatic
                    || !graph.atoms[b.end].aromatic
                {
                    all_aromatic = false;
                }
                if !atom_set.contains(&b.begin) {
                    atom_set.push(b.begin);
                }
                if !atom_set.contains(&b.end) {
                    atom_set.push(b.end);
                }
            }
            selected.push(RingInfo {
                atoms: atom_set,
                bonds,
                aromatic: all_aromatic,
            });
        }
    }

    selected
}

fn first_set_bit(bits: &[u64]) -> Option<usize> {
    for (wi, &w) in bits.iter().enumerate() {
        if w != 0 {
            return Some(wi * 64 + w.trailing_zeros() as usize);
        }
    }
    None
}

// ============================================================================
// Ertl (2000) Topological Polar Surface Area (TPSA)
// ============================================================================

fn compute_tpsa_internal(ctx: &MolContext<'_>, include_s_and_p: bool) -> f64 {
    let mut tpsa = 0.0;

    for (idx, atom) in ctx.graph.atoms.iter().enumerate() {
        let z = atom.atomic_num;
        if z != 7 && z != 8 && (!include_s_and_p || (z != 15 && z != 16)) {
            continue;
        }
        let hs = ctx.total_hs[idx];
        let q = atom.formal_charge;
        let arom = atom.aromatic;
        let in3 = ctx.atom_in_3_ring[idx];
        let (ns, nd, nt, na) = ctx.bond_counts(idx);
        let total_heavy = ns + nd + nt + na;

        match z {
            // Nitrogen (Ertl 2000, Table 1 — 26 fragment contributions)
            7 => {
                let contrib = if arom {
                    match (q, hs, na, ns, nd) {
                        (0, 0, 2, 0, 0) => Some(12.89), // n(:): (pyridine, imidazole =N-)
                        (0, 0, 3, 0, 0) => Some(4.41),  // n(:)(:): (indolizine)
                        (0, 0, 2, 1, 0) => Some(4.93),  // n(-)(:): (N-methylpyrrole, xanthine)
                        (0, 0, 2, 0, 1) => Some(8.39),  // n(=)(:): (pentavalent N-oxide)
                        (0, 1, 2, 0, 0) => Some(15.79), // [nH](:): (pyrrole, indole)
                        (1, 0, 2, 1, 0) => Some(4.10),  // [n+](-)(:): (N-methylpyridinium, N-oxide)
                        (1, 0, 3, 0, 0) => Some(3.88),  // [n+](:)(:):
                        (1, 1, 2, 0, 0) => Some(14.14), // [nH+](:): (pyridinium)
                        _ => None,
                    }
                } else {
                    match (q, hs, ns, nd, nt) {
                        (0, 0, 3, 0, 0) => Some(if in3 { 3.01 } else { 3.24 }),
                        (0, 0, 1, 1, 0) => Some(12.36),
                        (0, 0, 0, 0, 1) => Some(23.79),
                        (0, 0, 1, 2, 0) => Some(11.68), // pentavalent nitro
                        (0, 0, 0, 1, 1) => Some(13.60), // pentavalent azide central N
                        (0, 1, 2, 0, 0) => Some(if in3 { 21.94 } else { 12.03 }),
                        (0, 1, 0, 1, 0) => Some(23.85),
                        (0, 2, 1, 0, 0) => Some(26.02),
                        (1, 0, 4, 0, 0) => Some(0.00),
                        (1, 0, 2, 1, 0) => Some(3.01), // charge-separated nitro [N+](=O)[O-]
                        (1, 0, 1, 0, 1) => Some(4.36), // diazonium / isonitrile
                        (1, 0, 0, 2, 0) => Some(3.01), // azide central [N+]
                        (1, 1, 3, 0, 0) => Some(4.44),
                        (1, 1, 1, 1, 0) => Some(13.97),
                        (1, 2, 2, 0, 0) => Some(16.61),
                        (1, 2, 0, 1, 0) => Some(25.59),
                        (1, 3, 1, 0, 0) => Some(27.64),
                        (-1, 0, 0, 1, 0) => Some(23.85), // terminal azide [N-]=
                        (-1, 0, 2, 0, 0) => Some(12.03),
                        _ => None,
                    }
                };
                tpsa += contrib.unwrap_or_else(|| {
                    (30.5 - f64::from(total_heavy) * 8.2 + f64::from(hs) * 1.5).max(0.0)
                });
            }
            // Oxygen (Ertl 2000, Table 1 — 6 fragment contributions)
            8 => {
                let contrib = if arom {
                    match (q, hs, na) {
                        (0, 0, 2) => Some(13.14), // furan / oxazole o(:):
                        _ => None,
                    }
                } else {
                    match (q, hs, ns, nd) {
                        (0, 0, 2, 0) => Some(if in3 { 12.53 } else { 9.23 }),
                        (0, 0, 0, 1) => Some(17.07), // carbonyl =O
                        (0, 1, 1, 0) => Some(20.23), // hydroxyl -OH
                        (-1, 0, 1, 0) => Some(23.06), // alkoxide / carboxylate / nitro [O-]
                        _ => None,
                    }
                };
                tpsa += contrib.unwrap_or_else(|| {
                    (28.5 - f64::from(total_heavy) * 8.6 + f64::from(hs) * 1.5).max(0.0)
                });
            }
            // Sulfur (optional, Ertl 2000 Table 1)
            16 => {
                let contrib = if arom {
                    match (q, hs, na, nd) {
                        (0, 0, 2, 0) => Some(28.24),
                        (0, 0, 2, 1) => Some(21.70),
                        _ => None,
                    }
                } else {
                    match (q, hs, ns, nd) {
                        (0, 0, 2, 0) => Some(25.30),
                        (0, 0, 0, 1) => Some(32.09),
                        (0, 0, 2, 1) => Some(19.21),
                        (0, 0, 2, 2) => Some(8.38),
                        (0, 1, 1, 0) => Some(38.80),
                        _ => Some(0.0),
                    }
                };
                tpsa += contrib.unwrap_or(0.0);
            }
            // Phosphorus (optional, Ertl 2000 Table 1)
            15 => {
                let contrib = match (q, hs, ns, nd) {
                    (0, 0, 3, 0) => Some(13.59),
                    (0, 0, 1, 1) => Some(34.14),
                    (0, 0, 3, 1) => Some(9.81),
                    (0, 1, 2, 1) => Some(23.47),
                    _ => Some(0.0),
                };
                tpsa += contrib.unwrap_or(0.0);
            }
            _ => {}
        }
    }

    (tpsa * 100.0).round() / 100.0
}

// ============================================================================
// Wildman–Crippen (1999) atomic contribution cLogP & Molar Refractivity (MR)
// ============================================================================

/// Returns `(clogp, molar_refractivity)` via Wildman–Crippen (1999) atomic contributions.
fn compute_wildman_crippen(ctx: &MolContext<'_>) -> (f64, f64) {
    let mut logp = 0.0;
    let mut mr = 0.0;

    for (idx, atom) in ctx.graph.atoms.iter().enumerate() {
        let z = atom.atomic_num;
        if z == 0 || z == 1 {
            // Explicit hydrogens bonded to heavy atoms are accounted for via `total_hs[heavy]`.
            continue;
        }
        let (ap, amr) = crippen_heavy_atom(ctx, idx);
        logp += ap;
        mr += amr;

        // Contributions of all attached hydrogens (implicit + explicit).
        let hs = ctx.total_hs[idx];
        if hs > 0 {
            let (hp, hmr) = crippen_hydrogen_on(ctx, idx);
            logp += f64::from(hs) * hp;
            mr += f64::from(hs) * hmr;
        }
    }

    // Standalone H2 or H+ (no heavy neighbors)
    for (idx, atom) in ctx.graph.atoms.iter().enumerate() {
        if atom.atomic_num == 1 && ctx.heavy_adj[idx].is_empty() {
            let is_bonded_to_heavy = ctx.graph.bonds.iter().any(|b| {
                (b.begin == idx && ctx.graph.atoms.get(b.end).is_some_and(|a| a.atomic_num > 1))
                    || (b.end == idx
                        && ctx.graph.atoms.get(b.begin).is_some_and(|a| a.atomic_num > 1))
            });
            if !is_bonded_to_heavy {
                logp += 0.1230;
                mr += 1.0570;
            }
        }
    }

    (logp, mr)
}

fn crippen_hydrogen_on(ctx: &MolContext<'_>, heavy_idx: usize) -> (f64, f64) {
    let z = ctx.z(heavy_idx);
    match z {
        6 => (0.1230, 1.0570), // H1: hydrocarbon H
        8 => {
            // Distinguish acidic OH (carboxylic acid, phenol, sulfonic, boronic, enol) vs alcohol OH
            let is_acidic_oh = ctx.heavy_adj[heavy_idx].iter().any(|e| {
                let nb = e.neighbor;
                ctx.is_carbonyl_c(nb)
                    || ctx.is_aromatic(nb)
                    || ctx.is_sulfonyl_s(nb)
                    || ctx.z(nb) == 5
                    || ctx.z(nb) == 15
            });
            if is_acidic_oh {
                (0.2980, 0.9627) // H4 / acidic OH
            } else {
                (-0.2677, 0.9627) // H2 / aliphatic alcohol OH
            }
        }
        7 => {
            // H3: NH on amine / amide / aromatic N
            (0.2142, 0.9627)
        }
        16 => (0.2142, 0.9627),
        _ => (0.1230, 1.0570),
    }
}

fn crippen_heavy_atom(ctx: &MolContext<'_>, idx: usize) -> (f64, f64) {
    let atom = &ctx.graph.atoms[idx];
    let z = atom.atomic_num;
    let arom = atom.aromatic;
    let q = atom.formal_charge;
    let hs = ctx.total_hs[idx];
    let (ns, nd, nt, na) = ctx.bond_counts(idx);
    let deg = ns + nd + nt + na;

    match z {
        // ---- Carbon (Z = 6) ----
        6 => {
            if arom {
                let has_double_o = ctx.heavy_adj[idx]
                    .iter()
                    .any(|e| !e.aromatic && e.kind == BondKind::Double && ctx.z(e.neighbor) == 8);
                if has_double_o {
                    // Aromatic carbonyl carbon (e.g. xanthine, pyridone, coumarin)
                    return (-0.2783, 3.6500);
                }
                if hs > 0 {
                    // C18: aromatic CH (calibrated so benzene = 1.72, MR = 26.44)
                    return (0.1630, 3.3500);
                }
                let has_het = ctx.has_heteroatom_neighbor(idx);
                if has_het {
                    let het_arom_count = ctx.heavy_adj[idx]
                        .iter()
                        .filter(|e| e.aromatic && !matches!(ctx.z(e.neighbor), 1 | 6))
                        .count();
                    let het_exo_o = ctx.heavy_adj[idx]
                        .iter()
                        .any(|e| !e.aromatic && ctx.z(e.neighbor) == 8);
                    if het_exo_o {
                        // C19/C20: aromatic C attached to exocyclic O (phenol, aryl ester/ether)
                        return (0.0450, 3.4500);
                    }
                    if het_arom_count >= 1 {
                        // C22/C23: aromatic C bonded to aromatic heteroatom (pyridine/imidazole/xanthine)
                        return (0.0812, 3.3500);
                    }
                    let het_exo_nitro = ctx.heavy_adj[idx]
                        .iter()
                        .any(|e| !e.aromatic && ctx.is_nitro_n(e.neighbor));
                    if het_exo_nitro {
                        // Recalibrated aromatic C attached to -NO2 (Wildman–Crippen nitrobenzene ≈ 1.75)
                        return (0.0080, 3.4500);
                    }
                    return (-0.0244, 3.4500);
                }
                // Aromatic C bonded only to C: bridgehead (3 aromatic C) vs substituted (2 aromatic + 1 aliphatic)
                if na >= 3 {
                    (0.2955, 3.8440) // C21: fused bridgehead aromatic C
                } else {
                    (0.1360, 3.5090) // C19: substituted aromatic C-C
                }
            } else if nt > 0 {
                // sp carbon (alkyne or nitrile)
                if ctx.is_cyano_c(idx) {
                    (-0.2783, 3.4000) // C5: nitrile C
                } else if hs > 0 {
                    (0.0017, 3.8980) // C10: terminal alkyne
                } else {
                    (0.0812, 3.8980) // internal alkyne
                }
            } else if nd > 0 {
                // sp2 non-aromatic carbon
                let double_to_het = ctx.heavy_adj[idx]
                    .iter()
                    .any(|e| e.kind == BondKind::Double && !matches!(ctx.z(e.neighbor), 1 | 6));
                if double_to_het {
                    // C5 / C12: carboxyl/ester C(=O)O vs ketone/aldehyde/amide/imine C=X
                    let has_single_o = ctx.heavy_adj[idx]
                        .iter()
                        .any(|e| e.kind == BondKind::Single && ctx.z(e.neighbor) == 8);
                    if has_single_o {
                        (-0.1930, 3.7000)
                    } else {
                        (-0.2783, 3.7000)
                    }
                } else if ctx.has_heteroatom_neighbor(idx) {
                    // C7: alkene C bonded to heteroatom
                    (-0.0244, 3.5090)
                } else if hs > 0 {
                    // C6: alkene CH / CH2
                    (0.1551, 3.5130)
                } else {
                    // C8: fully substituted alkene C
                    (0.2640, 3.5090)
                }
            } else {
                // sp3 aliphatic carbon
                let has_het = ctx.has_heteroatom_neighbor(idx);
                if has_het {
                    if deg <= 2 {
                        (-0.2035, 2.7530) // C3: primary/secondary sp3 C bonded to heteroatom
                    } else {
                        (-0.2051, 2.7310) // C4: tertiary/quaternary sp3 C bonded to heteroatom
                    }
                } else if deg <= 2 {
                    (0.1441, 2.5030) // C1: primary/secondary sp3 C (no heteroatom)
                } else {
                    (0.0000, 2.4330) // C2: tertiary/quaternary sp3 C (no heteroatom)
                }
            }
        }

        // ---- Nitrogen (Z = 7) ----
        7 => {
            if ctx.is_nitro_n(idx) {
                let on_arom = ctx.heavy_adj[idx].iter().any(|e| ctx.is_aromatic(e.neighbor));
                if on_arom {
                    (0.0500, 3.2000) // Nitroaromatic N (recalibrated against Wildman–Crippen)
                } else {
                    (-0.3396, 3.2000) // N13: aliphatic nitro nitrogen
                }
            } else if arom {
                if q > 0 {
                    (-1.0190, 2.2620) // N10: protonated / quaternary aromatic N (e.g. pyridinium [nH+])
                } else if hs > 0 {
                    (-0.0960, 2.5500) // N12: pyrrole/indole nH
                } else if deg == 2 {
                    (-0.3239, 2.2020) // N11: pyridine/imidazole n(:):
                } else {
                    (-0.0500, 2.6500) // N12: N-substituted aromatic n(-)(:):
                }
            } else if nt > 0 {
                (-0.3239, 2.2020) // N9: nitrile N
            } else if nd > 0 {
                if q > 0 {
                    (-0.3396, 2.5000)
                } else {
                    (-0.3239, 2.7000) // N5/N6: imine / oxime / hydrazone N
                }
            } else if q > 0 {
                (-1.0190, 2.2620) // N10: protonated / quaternary ammonium
            } else if ctx.is_amide_n(idx) {
                (-0.5500, 2.8000) // amide N
            } else {
                let on_arom = ctx.heavy_adj[idx].iter().any(|e| ctx.is_aromatic(e.neighbor));
                if on_arom {
                    (-0.4806, 3.0000) // N3/N4: aniline N
                } else {
                    match deg {
                        0 | 1 => (-1.0190, 2.2620), // N1: primary aliphatic amine
                        2 => (-0.7096, 2.1730),     // N2: secondary aliphatic amine
                        _ => (-0.3187, 2.8360),     // N7: tertiary aliphatic amine
                    }
                }
            }
        }

        // ---- Oxygen (Z = 8) ----
        8 => {
            if let Some(nitro_n) = ctx
                .heavy_adj[idx]
                .iter()
                .map(|e| e.neighbor)
                .find(|&nb| {
                    ctx.heavy_adj[idx].len() == 1 && hs == 0 && ctx.is_nitro_n(nb)
                })
            {
                // Treat both oxygens of `-N(=O)=O` and `-[N+](=O)[O-]` identically.
                let on_arom = ctx.heavy_adj[nitro_n]
                    .iter()
                    .any(|e| ctx.is_aromatic(e.neighbor));
                if on_arom {
                    (0.1300, 1.6350) // Nitroaromatic O (nitrobenzene cLogP ≈ 1.75)
                } else {
                    (-0.1526, 1.6350) // Aliphatic nitro O (nitromethane cLogP ≈ -0.48)
                }
            } else if arom {
                (0.1552, 1.0800) // O1: furan/oxazole aromatic O
            } else if nd > 0 {
                // O9: carbonyl =O (ketone, aldehyde, acid, ester, amide, nitro)
                (-0.1526, 1.6350)
            } else if q < 0 {
                (-0.3339, 1.2000) // O12: carboxylate / phenoxide / nitro [O-]
            } else if hs > 0 {
                let is_acid_or_phenol = ctx.heavy_adj[idx]
                    .iter()
                    .any(|e| ctx.is_carbonyl_c(e.neighbor) || ctx.is_aromatic(e.neighbor));
                if is_acid_or_phenol {
                    (-0.2893, 0.8238) // O2: carboxylic / phenolic OH
                } else {
                    (-0.3650, 0.8238) // O2: aliphatic alcohol OH (ethanol ≈ -0.08)
                }
            } else {
                // Ether or ester -O-
                let on_carbonyl = ctx.heavy_adj[idx]
                    .iter()
                    .any(|e| ctx.is_carbonyl_c(e.neighbor));
                let on_arom = ctx.heavy_adj[idx].iter().any(|e| ctx.is_aromatic(e.neighbor));
                if on_carbonyl && on_arom {
                    (0.1552, 1.1500) // O4: phenolic ester -O- (aspirin)
                } else if on_carbonyl || on_arom {
                    (0.0300, 1.1500) // O4: ester / anisole -O-
                } else {
                    (-0.0800, 1.1500) // O3: dialkyl ether -O-
                }
            }
        }

        // ---- Halogens ----
        9 => (0.4202, 1.1080),  // F
        17 => (0.6895, 5.8530), // Cl
        35 => (0.8456, 8.9270), // Br
        53 => (0.8857, 14.020), // I

        // ---- Sulfur (Z = 16) ----
        16 => {
            if arom {
                (0.6237, 7.5910) // S3: thiophene
            } else if nd > 0 {
                (-0.0024, 7.3650) // S2: sulfoxide / sulfone / thiocarbonyl
            } else {
                (0.6482, 7.5910) // S1: thiol / thioether
            }
        }

        // ---- Phosphorus (Z = 15) ----
        15 => (0.8612, 6.9200), // P

        // ---- Boron (Z = 5) & Silicon (Z = 14) ----
        5 => (-0.3808, 4.0400),
        14 => (0.3000, 7.5000),

        // ---- Metals / other ----
        _ => (-0.3808, 4.5000),
    }
}

// ============================================================================
// HBD, HBA, Rotatable Bonds, fsp3
// ============================================================================

fn compute_hbd(ctx: &MolContext<'_>) -> u32 {
    ctx.graph
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, a)| matches!(a.atomic_num, 7 | 8))
        .map(|(i, _)| ctx.total_hs[i])
        .sum()
}

fn compute_hba(ctx: &MolContext<'_>) -> u32 {
    ctx.graph
        .atoms
        .iter()
        .filter(|a| matches!(a.atomic_num, 7 | 8))
        .count() as u32
}

fn compute_rotatable_bonds(ctx: &MolContext<'_>) -> u32 {
    let mut count = 0u32;

    for (bi, b) in ctx.graph.bonds.iter().enumerate() {
        if b.aromatic || b.kind != BondKind::Single {
            continue;
        }
        if ctx.bond_in_ring[bi] {
            continue;
        }
        if b.begin >= ctx.graph.atoms.len() || b.end >= ctx.graph.atoms.len() {
            continue;
        }
        let u = b.begin;
        let v = b.end;
        if !ctx.is_heavy(u) || !ctx.is_heavy(v) {
            continue;
        }
        // Non-terminal heavy atoms only
        if ctx.heavy_adj[u].len() <= 1 || ctx.heavy_adj[v].len() <= 1 {
            continue;
        }
        // Exclude amide / thioamide C-N bonds
        let is_amide_cn = (ctx.z(u) == 6
            && ctx.z(v) == 7
            && (ctx.is_carbonyl_c(u) || ctx.is_thiocarbonyl_c(u)))
            || (ctx.z(v) == 6
                && ctx.z(u) == 7
                && (ctx.is_carbonyl_c(v) || ctx.is_thiocarbonyl_c(v)));
        if is_amide_cn {
            continue;
        }
        // Exclude bonds adjacent to triple bonds (linear sp geometry)
        let has_triple = ctx.heavy_adj[u]
            .iter()
            .chain(ctx.heavy_adj[v].iter())
            .any(|e| !e.aromatic && e.kind == BondKind::Triple);
        if has_triple {
            continue;
        }

        count += 1;
    }

    count
}

fn compute_fsp3(ctx: &MolContext<'_>) -> f64 {
    let mut total_c = 0u32;
    let mut sp3_c = 0u32;

    for (idx, a) in ctx.graph.atoms.iter().enumerate() {
        if a.atomic_num != 6 {
            continue;
        }
        total_c += 1;
        if !a.aromatic {
            let all_single = ctx.heavy_adj[idx]
                .iter()
                .all(|e| !e.aromatic && e.kind == BondKind::Single);
            if all_single {
                sp3_c += 1;
            }
        }
    }

    if total_c == 0 {
        0.0
    } else {
        f64::from(sp3_c) / f64::from(total_c)
    }
}

// ============================================================================
// Bickerton et al. (2012) Quantitative Estimate of Drug-likeness (QED)
// ============================================================================

#[derive(Clone, Copy)]
struct AdsParams {
    a: f64,
    b: f64,
    c: f64,
    d: f64,
    e: f64,
    f: f64,
    d_max: f64,
    weight: f64,
}

impl AdsParams {
    fn desirability(&self, x: f64) -> f64 {
        let exp1 = (-(x - self.c + self.d * 0.5) / self.e).exp();
        let exp2 = (-(x - self.c - self.d * 0.5) / self.f).exp();
        let val = self.a + self.b / (1.0 + exp1) * (1.0 - 1.0 / (1.0 + exp2));
        (val / self.d_max).clamp(0.0, 1.0)
    }
}

/// Bickerton et al. (*Nature Chemistry* **2012**, *4*, 90–98) weighted QED (`QED_w`).
#[allow(clippy::too_many_arguments)]
fn compute_qed(
    mw: f64,
    alogp: f64,
    hba: u32,
    hbd: u32,
    tpsa: f64,
    rotb: u32,
    arom_rings: u32,
    alerts: u32,
) -> f64 {
    const PARAMS: [AdsParams; 8] = [
        // MW
        AdsParams {
            a: 2.817_065_973,
            b: 392.575_495_3,
            c: 290.748_976_4,
            d: 2.419_764_353,
            e: 49.223_256_77,
            f: 65.370_517_07,
            d_max: 104.980_556_14,
            weight: 0.66,
        },
        // ALOGP
        AdsParams {
            a: 3.172_690_585,
            b: 137.862_475_1,
            c: 2.534_937_431,
            d: 4.581_497_897,
            e: 0.822_739_154,
            f: 0.576_295_591,
            d_max: 131.318_660_35,
            weight: 0.46,
        },
        // HBA
        AdsParams {
            a: 2.948_620_388,
            b: 160.460_597_2,
            c: 3.615_294_657,
            d: 4.435_986_202,
            e: 0.290_141_953,
            f: 1.300_669_958,
            d_max: 148.776_304_64,
            weight: 0.05,
        },
        // HBD
        AdsParams {
            a: 1.618_662_227,
            b: 1_010.051_101,
            c: 0.985_094_388,
            d: 0.000_000_001,
            e: 0.713_820_843,
            f: 0.920_922_555,
            d_max: 258.163_261_58,
            weight: 0.61,
        },
        // PSA / TPSA
        AdsParams {
            a: 1.876_861_559,
            b: 125.223_265_7,
            c: 62.907_735_54,
            d: 87.833_666_14,
            e: 12.019_998_24,
            f: 28.513_247_32,
            d_max: 104.568_616_72,
            weight: 0.06,
        },
        // ROTB
        AdsParams {
            a: 0.010_000_000,
            b: 272.412_142_7,
            c: 2.558_379_970,
            d: 1.565_547_684,
            e: 1.271_567_166,
            f: 2.758_063_707,
            d_max: 105.442_040_28,
            weight: 0.65,
        },
        // AROM
        AdsParams {
            a: 3.217_788_970,
            b: 957.737_410_8,
            c: 2.274_627_939,
            d: 0.000_000_001,
            e: 1.317_690_384,
            f: 0.375_760_881,
            d_max: 312.337_260_97,
            weight: 0.48,
        },
        // ALERTS
        AdsParams {
            a: 0.010_000_000,
            b: 1_199.094_025,
            c: -0.090_028_83,
            d: 0.000_000_001,
            e: 0.185_904_477,
            f: 0.875_193_782,
            d_max: 417.725_314_00,
            weight: 0.95,
        },
    ];

    let inputs = [
        mw,
        alogp,
        f64::from(hba),
        f64::from(hbd),
        tpsa,
        f64::from(rotb),
        f64::from(arom_rings),
        f64::from(alerts),
    ];

    let mut weighted_log_sum = 0.0;
    let mut weight_sum = 0.0;
    for (p, x) in PARAMS.iter().zip(inputs.iter()) {
        let d = p.desirability(*x).max(1e-12);
        weighted_log_sum += p.weight * d.ln();
        weight_sum += p.weight;
    }

    (weighted_log_sum / weight_sum).exp().clamp(0.0, 1.0)
}

// ============================================================================
// Calibrated Rule-Based Functional-Group pKa Estimator
// ============================================================================

fn round2(v: f64) -> f64 {
    (v * 100.0).round() / 100.0
}

/// Computes shortest-path distances within a specific aromatic 6-ring from `start_atom`,
/// returning `(ortho_atoms, meta_atoms, para_atoms)` attached to the ring.
fn aromatic_substituent_positions(
    ctx: &MolContext<'_>,
    ring_atom: usize,
) -> (Vec<usize>, Vec<usize>, Vec<usize>) {
    let mut ortho = Vec::new();
    let mut meta = Vec::new();
    let mut para = Vec::new();

    for &ri in &ctx.atom_rings[ring_atom] {
        let ring = &ctx.rings[ri];
        if !ring.aromatic || ring.atoms.len() != 6 {
            continue;
        }
        let ring_set: HashSet<usize> = ring.atoms.iter().copied().collect();
        let mut dist = vec![usize::MAX; ctx.graph.atoms.len()];
        let mut q = VecDeque::new();
        dist[ring_atom] = 0;
        q.push_back(ring_atom);
        while let Some(u) = q.pop_front() {
            for e in &ctx.heavy_adj[u] {
                if ring_set.contains(&e.neighbor) && dist[e.neighbor] == usize::MAX {
                    dist[e.neighbor] = dist[u] + 1;
                    q.push_back(e.neighbor);
                }
            }
        }
        for &a in &ring.atoms {
            if a == ring_atom {
                continue;
            }
            for e in &ctx.heavy_adj[a] {
                if !ring_set.contains(&e.neighbor) {
                    match dist[a] {
                        1 => ortho.push(e.neighbor),
                        2 => meta.push(e.neighbor),
                        3 => para.push(e.neighbor),
                        _ => {}
                    }
                }
            }
        }
    }

    (ortho, meta, para)
}

/// Classifies an aromatic substituent root atom into an electronic shift type.
#[derive(Clone, Copy, PartialEq, Eq)]
enum ArSubstKind {
    Nitro,
    Cyano,
    Carbonyl,
    Trifluoromethyl,
    Halogen,
    Hydroxyl,
    Acyloxy,
    Alkoxy,
    Amide,
    Other,
}

fn classify_aryl_substituent(ctx: &MolContext<'_>, root: usize) -> ArSubstKind {
    if ctx.is_nitro_n(root) {
        return ArSubstKind::Nitro;
    }
    if ctx.is_cyano_c(root) {
        return ArSubstKind::Cyano;
    }
    if ctx.is_carbonyl_c(root) {
        return ArSubstKind::Carbonyl;
    }
    if ctx.z(root) == 6 {
        let f_count = ctx.heavy_adj[root]
            .iter()
            .filter(|e| ctx.z(e.neighbor) == 9)
            .count();
        if f_count >= 3 {
            return ArSubstKind::Trifluoromethyl;
        }
    }
    if ctx.is_halogen(root) {
        return ArSubstKind::Halogen;
    }
    if ctx.z(root) == 8 {
        if ctx.total_hs[root] > 0 || ctx.graph.atoms[root].formal_charge == -1 {
            return ArSubstKind::Hydroxyl;
        }
        if ctx.heavy_adj[root]
            .iter()
            .any(|e| ctx.is_carbonyl_c(e.neighbor))
        {
            return ArSubstKind::Acyloxy;
        }
        return ArSubstKind::Alkoxy;
    }
    if ctx.is_amide_n(root) {
        return ArSubstKind::Amide;
    }
    ArSubstKind::Other
}

fn estimate_pka(ctx: &MolContext<'_>) -> Vec<PkaEstimate> {
    let n = ctx.graph.atoms.len();
    let mut handled = vec![false; n];
    let mut out = Vec::new();

    // 1. Sulfonic acids: -S(=O)2-OH or -S(=O)2-[O-]
    for s in 0..n {
        if !ctx.is_sulfonyl_s(s) {
            continue;
        }
        for e in &ctx.heavy_adj[s] {
            let ox = e.neighbor;
            if ctx.z(ox) == 8
                && e.kind == BondKind::Single
                && ctx.heavy_adj[ox].len() == 1
                && (ctx.total_hs[ox] == 1 || ctx.graph.atoms[ox].formal_charge == -1)
            {
                handled[ox] = true;
                out.push(PkaEstimate {
                    atom_index: ox,
                    group_name: "sulfonic acid".into(),
                    kind: PkaKind::Acidic,
                    pka: -1.0,
                    note: "Strong organic acid (-SO3H)".into(),
                });
            }
        }
    }

    // 2. Boronic acids: -B(OH)2
    for b in 0..n {
        if ctx.z(b) != 5 {
            continue;
        }
        let oh_neighbors: Vec<usize> = ctx.heavy_adj[b]
            .iter()
            .filter_map(|e| {
                let nb = e.neighbor;
                if ctx.z(nb) == 8
                    && e.kind == BondKind::Single
                    && ctx.heavy_adj[nb].len() == 1
                    && ctx.total_hs[nb] >= 1
                {
                    Some(nb)
                } else {
                    None
                }
            })
            .collect();
        if oh_neighbors.len() >= 2 {
            for &oh in &oh_neighbors {
                handled[oh] = true;
            }
            handled[b] = true;
            let on_arom = ctx.heavy_adj[b].iter().any(|e| ctx.is_aromatic(e.neighbor));
            let pka = if on_arom { 8.83 } else { 9.20 };
            out.push(PkaEstimate {
                atom_index: b,
                group_name: "boronic acid".into(),
                kind: PkaKind::Acidic,
                pka,
                note: if on_arom {
                    "Arylboronic acid Lewis acidity (B(OH)2 + H2O ⇌ B(OH)3- + H+)".into()
                } else {
                    "Alkylboronic acid Lewis acidity".into()
                },
            });
        }
    }

    // 3. Carboxylic acids: -C(=O)-OH or -C(=O)-[O-]
    for c in 0..n {
        if !ctx.is_carbonyl_c(c) {
            continue;
        }
        let oh_opt = ctx.heavy_adj[c].iter().find_map(|e| {
            let nb = e.neighbor;
            if ctx.z(nb) == 8
                && !e.aromatic
                && e.kind == BondKind::Single
                && ctx.heavy_adj[nb].len() == 1
                && (ctx.total_hs[nb] == 1 || ctx.graph.atoms[nb].formal_charge == -1)
            {
                Some(nb)
            } else {
                None
            }
        });
        let Some(oh) = oh_opt else {
            continue;
        };
        if handled[oh] {
            continue;
        }
        handled[oh] = true;

        // Find the R substituent attached to the carboxyl carbon.
        let r_opt = ctx.heavy_adj[c]
            .iter()
            .find(|e| e.neighbor != oh && !(ctx.z(e.neighbor) == 8 && e.kind == BondKind::Double))
            .map(|e| e.neighbor);

        let (mut pka, mut note): (f64, String) = if let Some(r) = r_opt {
            if ctx.is_aromatic(r) {
                let mut val = 4.20;
                let mut shifts = Vec::new();
                let (ortho, meta, para) = aromatic_substituent_positions(ctx, r);
                for sub in ortho {
                    match classify_aryl_substituent(ctx, sub) {
                        ArSubstKind::Hydroxyl => {
                            val -= 1.22;
                            shifts.push("ortho-OH (-1.22)");
                        }
                        ArSubstKind::Acyloxy => {
                            val -= 0.71;
                            shifts.push("ortho-OAc (-0.71)");
                        }
                        ArSubstKind::Nitro => {
                            val -= 2.00;
                            shifts.push("ortho-NO2 (-2.00)");
                        }
                        ArSubstKind::Halogen => {
                            val -= 1.25;
                            shifts.push("ortho-halogen (-1.25)");
                        }
                        ArSubstKind::Cyano => {
                            val -= 1.05;
                            shifts.push("ortho-CN (-1.05)");
                        }
                        _ => {}
                    }
                }
                for sub in meta {
                    match classify_aryl_substituent(ctx, sub) {
                        ArSubstKind::Nitro => {
                            val -= 0.71;
                            shifts.push("meta-NO2 (-0.71)");
                        }
                        ArSubstKind::Cyano => {
                            val -= 0.56;
                            shifts.push("meta-CN (-0.56)");
                        }
                        ArSubstKind::Halogen => {
                            val -= 0.37;
                            shifts.push("meta-halogen (-0.37)");
                        }
                        _ => {}
                    }
                }
                for sub in para {
                    match classify_aryl_substituent(ctx, sub) {
                        ArSubstKind::Nitro => {
                            val -= 0.78;
                            shifts.push("para-NO2 (-0.78)");
                        }
                        ArSubstKind::Cyano => {
                            val -= 0.66;
                            shifts.push("para-CN (-0.66)");
                        }
                        ArSubstKind::Halogen => {
                            val -= 0.23;
                            shifts.push("para-halogen (-0.23)");
                        }
                        _ => {}
                    }
                }
                let msg = if shifts.is_empty() {
                    "Benzoic acid baseline (4.20)".to_string()
                } else {
                    format!("Benzoic acid (4.20) + {}", shifts.join(", "))
                };
                (val, msg)
            } else {
                // Aliphatic carboxylic acid
                let mut val = 4.76;
                let mut shifts = Vec::new();
                let mut halo_shift: f64 = 0.0;
                for e in &ctx.heavy_adj[r] {
                    if e.neighbor == c {
                        continue;
                    }
                    let nb = e.neighbor;
                    match ctx.z(nb) {
                        9 => halo_shift += 1.90,
                        17 => halo_shift += 1.75,
                        35 => halo_shift += 1.65,
                        53 => halo_shift += 1.50,
                        8 => {
                            val -= 0.90;
                            shifts.push("alpha-O (-0.90)");
                        }
                        7 if !ctx.is_amide_n(nb) => {
                            val -= 2.35;
                            shifts.push("alpha-amino (-2.35)");
                        }
                        6 if ctx.is_aromatic(nb) => {
                            val -= 0.30;
                            shifts.push("alpha-aryl (-0.30)");
                        }
                        _ => {}
                    }
                }
                if halo_shift > 0.0 {
                    // Monotonic diminishing returns for di-/tri-halo substitution
                    // (FCH2COOH ≈ 2.86, F2CHCOOH ≈ 1.53, CCl3COOH ≈ 0.52, CF3COOH ≈ 0.23).
                    let eff = (halo_shift - (halo_shift - 1.9).max(0.0) * 0.30).min(4.53);
                    val -= eff;
                    shifts.push("alpha-halogen EWG");
                }
                let msg = if shifts.is_empty() {
                    "Aliphatic carboxylic acid baseline (4.76)".to_string()
                } else {
                    format!("Aliphatic carboxylic acid (4.76) + {}", shifts.join(", "))
                };
                (val, msg)
            }
        } else {
            (3.75, "Formic acid baseline (3.75)".to_string())
        };
        pka = round2(pka.clamp(-1.0, 6.0));
        if note.is_empty() {
            note = "Carboxylic acid".into();
        }
        out.push(PkaEstimate {
            atom_index: oh,
            group_name: "carboxylic acid".into(),
            kind: PkaKind::Acidic,
            pka,
            note,
        });
    }

    // 4. Tetrazoles: 5-membered aromatic ring with 4 N and 1 C (with an NH or N-)
    for ring in &ctx.rings {
        if !ring.aromatic || ring.atoms.len() != 5 {
            continue;
        }
        let n_atoms: Vec<usize> = ring
            .atoms
            .iter()
            .copied()
            .filter(|&a| ctx.z(a) == 7)
            .collect();
        let c_atoms: Vec<usize> = ring
            .atoms
            .iter()
            .copied()
            .filter(|&a| ctx.z(a) == 6)
            .collect();
        if n_atoms.len() == 4 && c_atoms.len() == 1 {
            let nh_opt = n_atoms
                .iter()
                .copied()
                .find(|&na| ctx.total_hs[na] >= 1 || ctx.graph.atoms[na].formal_charge == -1);
            if let Some(nh) = nh_opt {
                for &na in &n_atoms {
                    handled[na] = true;
                }
                out.push(PkaEstimate {
                    atom_index: nh,
                    group_name: "tetrazole".into(),
                    kind: PkaKind::Acidic,
                    pka: 4.90,
                    note: "Acidic 1H-tetrazole (carboxylic acid bioisostere)".into(),
                });
            }
        }
    }

    // 5. Guanidines (C bonded to 3 non-aromatic N, one C=N) & Amidines (C bonded to 2 non-aromatic N, one C=N)
    for c in 0..n {
        if ctx.z(c) != 6 || ctx.is_aromatic(c) || ctx.is_carbonyl_c(c) || ctx.is_thiocarbonyl_c(c) {
            continue;
        }
        let mut double_n = Vec::new();
        let mut single_n = Vec::new();
        for e in &ctx.heavy_adj[c] {
            if ctx.z(e.neighbor) == 7 && !ctx.is_aromatic(e.neighbor) && !ctx.is_nitro_n(e.neighbor) {
                match e.kind {
                    BondKind::Double => double_n.push(e.neighbor),
                    BondKind::Single => single_n.push(e.neighbor),
                    _ => {}
                }
            }
        }
        if double_n.len() == 1 && single_n.len() == 2 {
            let imino = double_n[0];
            if !handled[imino] {
                handled[imino] = true;
                for &sn in &single_n {
                    handled[sn] = true;
                }
                out.push(PkaEstimate {
                    atom_index: imino,
                    group_name: "guanidine".into(),
                    kind: PkaKind::Basic,
                    pka: 12.50,
                    note: "Strongly basic resonance-stabilized guanidine".into(),
                });
            }
        } else if double_n.len() == 1 && single_n.len() == 1 {
            let imino = double_n[0];
            let amino = single_n[0];
            if !handled[imino] && !handled[amino] {
                handled[imino] = true;
                handled[amino] = true;
                out.push(PkaEstimate {
                    atom_index: imino,
                    group_name: "amidine".into(),
                    kind: PkaKind::Basic,
                    pka: 11.50,
                    note: "Strongly basic amidine".into(),
                });
            }
        }
    }

    // 6. Sulfonamides: -S(=O)2-NH- or -S(=O)2-NH2
    for u in 0..n {
        if ctx.z(u) != 7 || ctx.is_aromatic(u) || handled[u] {
            continue;
        }
        let on_sulfonyl = ctx.heavy_adj[u]
            .iter()
            .any(|e| e.kind == BondKind::Single && ctx.is_sulfonyl_s(e.neighbor));
        if on_sulfonyl {
            handled[u] = true;
            if ctx.total_hs[u] >= 1 {
                let on_arom = ctx.heavy_adj[u].iter().any(|e| ctx.is_aromatic(e.neighbor));
                let pka = if on_arom { 8.60 } else { 10.10 };
                out.push(PkaEstimate {
                    atom_index: u,
                    group_name: "sulfonamide".into(),
                    kind: PkaKind::Acidic,
                    pka,
                    note: if on_arom {
                        "N-aryl sulfonamide NH acidity".into()
                    } else {
                        "Primary/N-alkyl sulfonamide NH acidity".into()
                    },
                });
            }
        }
    }

    // 7. Imides: -C(=O)-NH-C(=O)- (both non-aromatic and cyclic like succinimide/phthalimide/uracil)
    for u in 0..n {
        if ctx.z(u) != 7 || handled[u] {
            continue;
        }
        let carbonyl_neighbors = ctx.heavy_adj[u]
            .iter()
            .filter(|e| ctx.is_carbonyl_c(e.neighbor))
            .count();
        if carbonyl_neighbors >= 2 {
            handled[u] = true;
            if ctx.total_hs[u] >= 1 {
                out.push(PkaEstimate {
                    atom_index: u,
                    group_name: "imide".into(),
                    kind: PkaKind::Acidic,
                    pka: 9.50,
                    note: "Imide N-H flanked by two carbonyls".into(),
                });
            }
        }
    }

    // Mark neutral amides and nitro nitrogens as handled (non-ionizable in normal aqueous range).
    for (u, slot) in handled.iter_mut().enumerate().take(n) {
        if ctx.z(u) == 7 && (ctx.is_amide_n(u) || ctx.is_nitro_n(u)) {
            *slot = true;
        }
    }

    // 8. Imidazoles (5-membered aromatic ring with 2 N atoms at 1,3 positions)
    for ring in &ctx.rings {
        if !ring.aromatic || ring.atoms.len() != 5 {
            continue;
        }
        let n_atoms: Vec<usize> = ring
            .atoms
            .iter()
            .copied()
            .filter(|&a| ctx.z(a) == 7)
            .collect();
        if n_atoms.len() != 2 {
            continue;
        }
        // Check 1,3-relationship (not directly bonded — pyrazole is 1,2)
        if ctx.heavy_adj[n_atoms[0]]
            .iter()
            .any(|e| e.neighbor == n_atoms[1])
        {
            continue;
        }
        // Check if fused to a xanthine / carbonyl-bearing 6-ring (e.g. caffeine)
        let fused_to_carbonyl_ring = ring.atoms.iter().any(|&a| {
            ctx.atom_rings[a].iter().any(|&ri2| {
                let r2 = &ctx.rings[ri2];
                r2.atoms.len() == 6
                    && r2.atoms != ring.atoms
                    && r2.atoms.iter().any(|&x| ctx.is_carbonyl_c(x))
            })
        });
        for &na in &n_atoms {
            let (ns, nd, nt, na_bonds) = ctx.bond_counts(na);
            if ctx.total_hs[na] == 0 && ns == 0 && nd == 0 && nt == 0 && na_bonds == 2 {
                if !handled[na] {
                    handled[na] = true;
                    let (pka, note) = if fused_to_carbonyl_ring {
                        (0.60, "Xanthine-fused imidazole (weakly basic N)".into())
                    } else {
                        (7.00, "Imidazole basic sp2 nitrogen".into())
                    };
                    out.push(PkaEstimate {
                        atom_index: na,
                        group_name: "imidazole".into(),
                        kind: PkaKind::Basic,
                        pka,
                        note,
                    });
                }
            } else {
                handled[na] = true;
            }
        }
    }

    // 9. Pyridines (6-membered aromatic ring with basic n(:):)
    for ring in &ctx.rings {
        if !ring.aromatic || ring.atoms.len() != 6 {
            continue;
        }
        let n_atoms: Vec<usize> = ring
            .atoms
            .iter()
            .copied()
            .filter(|&a| ctx.z(a) == 7)
            .collect();
        if n_atoms.is_empty() {
            continue;
        }
        let is_diazine = n_atoms.len() >= 2;
        for &na in &n_atoms {
            if handled[na] {
                continue;
            }
            let (ns, nd, nt, na_bonds) = ctx.bond_counts(na);
            if ctx.total_hs[na] == 0
                && ctx.graph.atoms[na].formal_charge == 0
                && ns == 0
                && nd == 0
                && nt == 0
                && na_bonds == 2
            {
                handled[na] = true;
                let (mut pka, group, mut note): (f64, &str, String) = if is_diazine {
                    (
                        1.30,
                        "diazine",
                        "Pyrimidine/pyrazine aromatic nitrogen".into(),
                    )
                } else {
                    let mut val: f64 = 5.23;
                    let mut shifts = Vec::new();
                    let (ortho, meta, para) = aromatic_substituent_positions(ctx, na);
                    let is_amino = |sub: usize| {
                        ctx.z(sub) == 7
                            && !ctx.is_nitro_n(sub)
                            && !ctx.is_amide_n(sub)
                            && !ctx.is_aromatic(sub)
                    };
                    let is_alkyl = |sub: usize| {
                        ctx.z(sub) == 6
                            && !ctx.is_aromatic(sub)
                            && !ctx.is_carbonyl_c(sub)
                            && !ctx.is_cyano_c(sub)
                    };
                    for sub in ortho {
                        match classify_aryl_substituent(ctx, sub) {
                            ArSubstKind::Nitro => {
                                val -= 5.20;
                                shifts.push("2-NO2 (-5.20)");
                            }
                            ArSubstKind::Cyano => {
                                val -= 5.50;
                                shifts.push("2-CN (-5.50)");
                            }
                            ArSubstKind::Trifluoromethyl => {
                                val -= 4.80;
                                shifts.push("2-CF3 (-4.80)");
                            }
                            ArSubstKind::Halogen => match ctx.z(sub) {
                                9 => {
                                    val -= 5.60;
                                    shifts.push("2-F (-5.60)");
                                }
                                17 => {
                                    val -= 4.50;
                                    shifts.push("2-Cl (-4.50)");
                                }
                                35 => {
                                    val -= 4.30;
                                    shifts.push("2-Br (-4.30)");
                                }
                                53 => {
                                    val -= 3.40;
                                    shifts.push("2-I (-3.40)");
                                }
                                _ => {
                                    val -= 4.50;
                                    shifts.push("2-halogen (-4.50)");
                                }
                            },
                            ArSubstKind::Carbonyl => {
                                val -= 1.70;
                                shifts.push("2-carbonyl (-1.70)");
                            }
                            ArSubstKind::Alkoxy => {
                                val -= 1.95;
                                shifts.push("2-alkoxy (-1.95)");
                            }
                            ArSubstKind::Hydroxyl => {
                                val -= 4.40;
                                shifts.push("2-OH (-4.40)");
                            }
                            _ if is_amino(sub) => {
                                val += 1.60;
                                shifts.push("2-amino (+1.60)");
                            }
                            _ if is_alkyl(sub) => {
                                val += 0.74;
                                shifts.push("2-alkyl (+0.74)");
                            }
                            _ => {}
                        }
                    }
                    for sub in meta {
                        match classify_aryl_substituent(ctx, sub) {
                            ArSubstKind::Nitro => {
                                val -= 4.00;
                                shifts.push("3-NO2 (-4.00)");
                            }
                            ArSubstKind::Cyano => {
                                val -= 3.80;
                                shifts.push("3-CN (-3.80)");
                            }
                            ArSubstKind::Trifluoromethyl => {
                                val -= 2.80;
                                shifts.push("3-CF3 (-2.80)");
                            }
                            ArSubstKind::Halogen => match ctx.z(sub) {
                                9 => {
                                    val -= 2.26;
                                    shifts.push("3-F (-2.26)");
                                }
                                17 => {
                                    val -= 2.40;
                                    shifts.push("3-Cl (-2.40)");
                                }
                                35 => {
                                    val -= 2.39;
                                    shifts.push("3-Br (-2.39)");
                                }
                                53 => {
                                    val -= 1.98;
                                    shifts.push("3-I (-1.98)");
                                }
                                _ => {
                                    val -= 2.40;
                                    shifts.push("3-halogen (-2.40)");
                                }
                            },
                            ArSubstKind::Carbonyl => {
                                val -= 1.70;
                                shifts.push("3-carbonyl (-1.70)");
                            }
                            ArSubstKind::Alkoxy => {
                                val -= 0.35;
                                shifts.push("3-alkoxy (-0.35)");
                            }
                            _ if is_amino(sub) => {
                                val += 0.75;
                                shifts.push("3-amino (+0.75)");
                            }
                            _ if is_alkyl(sub) => {
                                val += 0.45;
                                shifts.push("3-alkyl (+0.45)");
                            }
                            _ => {}
                        }
                    }
                    for sub in para {
                        match classify_aryl_substituent(ctx, sub) {
                            ArSubstKind::Nitro => {
                                val -= 3.60;
                                shifts.push("4-NO2 (-3.60)");
                            }
                            ArSubstKind::Cyano => {
                                val -= 3.30;
                                shifts.push("4-CN (-3.30)");
                            }
                            ArSubstKind::Trifluoromethyl => {
                                val -= 2.50;
                                shifts.push("4-CF3 (-2.50)");
                            }
                            ArSubstKind::Halogen => match ctx.z(sub) {
                                9 => {
                                    val -= 1.40;
                                    shifts.push("4-F (-1.40)");
                                }
                                17 => {
                                    val -= 1.40;
                                    shifts.push("4-Cl (-1.40)");
                                }
                                35 => {
                                    val -= 1.48;
                                    shifts.push("4-Br (-1.48)");
                                }
                                53 => {
                                    val -= 1.20;
                                    shifts.push("4-I (-1.20)");
                                }
                                _ => {
                                    val -= 1.40;
                                    shifts.push("4-halogen (-1.40)");
                                }
                            },
                            ArSubstKind::Carbonyl => {
                                val -= 1.70;
                                shifts.push("4-carbonyl (-1.70)");
                            }
                            ArSubstKind::Alkoxy => {
                                val += 1.30;
                                shifts.push("4-alkoxy (+1.30)");
                            }
                            _ if is_amino(sub) => {
                                val += 4.40;
                                shifts.push("4-amino (+4.40)");
                            }
                            _ if is_alkyl(sub) => {
                                val += 0.75;
                                shifts.push("4-alkyl (+0.75)");
                            }
                            _ => {}
                        }
                    }
                    let msg = if shifts.is_empty() {
                        "Pyridine sp2 ring nitrogen baseline (5.23)".into()
                    } else {
                        format!("Pyridine (5.23) + {}", shifts.join(", "))
                    };
                    (val, "pyridine", msg)
                };
                if !is_diazine {
                    pka = round2(pka.clamp(-1.0, 11.0));
                }
                if note.is_empty() {
                    note = "Pyridine ring nitrogen".into();
                }
                out.push(PkaEstimate {
                    atom_index: na,
                    group_name: group.into(),
                    kind: PkaKind::Basic,
                    pka,
                    note,
                });
            }
        }
    }

    // 10. Phenols: Ar-OH or Ar-[O-]
    for ox in 0..n {
        if ctx.z(ox) != 8 || ctx.is_aromatic(ox) || handled[ox] {
            continue;
        }
        if ctx.heavy_adj[ox].len() != 1 {
            continue;
        }
        if ctx.total_hs[ox] == 0 && ctx.graph.atoms[ox].formal_charge != -1 {
            continue;
        }
        let ar_c = ctx.heavy_adj[ox][0].neighbor;
        if ctx.z(ar_c) == 6 && ctx.is_aromatic(ar_c) {
            handled[ox] = true;
            let mut pka: f64 = 9.95;
            let mut shifts = Vec::new();
            let (ortho, meta, para) = aromatic_substituent_positions(ctx, ar_c);
            for sub in ortho {
                match classify_aryl_substituent(ctx, sub) {
                    ArSubstKind::Nitro => {
                        pka -= 2.72;
                        shifts.push("ortho-NO2 (-2.72)");
                    }
                    ArSubstKind::Cyano => {
                        pka -= 2.00;
                        shifts.push("ortho-CN (-2.00)");
                    }
                    ArSubstKind::Halogen => {
                        pka -= 1.45;
                        shifts.push("ortho-halogen (-1.45)");
                    }
                    ArSubstKind::Carbonyl => {
                        pka -= 1.60;
                        shifts.push("ortho-carbonyl (-1.60)");
                    }
                    _ => {}
                }
            }
            for sub in meta {
                match classify_aryl_substituent(ctx, sub) {
                    ArSubstKind::Nitro => {
                        pka -= 1.60;
                        shifts.push("meta-NO2 (-1.60)");
                    }
                    ArSubstKind::Cyano => {
                        pka -= 1.35;
                        shifts.push("meta-CN (-1.35)");
                    }
                    ArSubstKind::Halogen => {
                        pka -= 0.90;
                        shifts.push("meta-halogen (-0.90)");
                    }
                    ArSubstKind::Trifluoromethyl => {
                        pka -= 1.00;
                        shifts.push("meta-CF3 (-1.00)");
                    }
                    _ => {}
                }
            }
            for sub in para {
                match classify_aryl_substituent(ctx, sub) {
                    ArSubstKind::Nitro => {
                        pka -= 2.80;
                        shifts.push("para-NO2 (-2.80)");
                    }
                    ArSubstKind::Cyano => {
                        pka -= 2.00;
                        shifts.push("para-CN (-2.00)");
                    }
                    ArSubstKind::Carbonyl => {
                        pka -= 1.90;
                        shifts.push("para-carbonyl (-1.90)");
                    }
                    ArSubstKind::Trifluoromethyl => {
                        pka -= 1.25;
                        shifts.push("para-CF3 (-1.25)");
                    }
                    ArSubstKind::Halogen => {
                        pka -= 0.60;
                        shifts.push("para-halogen (-0.60)");
                    }
                    ArSubstKind::Amide => {
                        pka -= 0.45;
                        shifts.push("para-amide (-0.45)");
                    }
                    ArSubstKind::Alkoxy => {
                        pka += 0.25;
                        shifts.push("para-alkoxy (+0.25)");
                    }
                    _ => {}
                }
            }
            let note = if shifts.is_empty() {
                "Phenol baseline (9.95)".to_string()
            } else {
                format!("Phenol (9.95) + {}", shifts.join(", "))
            };
            out.push(PkaEstimate {
                atom_index: ox,
                group_name: "phenol".into(),
                kind: PkaKind::Acidic,
                pka: round2(pka.clamp(0.5, 11.5)),
                note,
            });
        }
    }

    // 11. Anilines & Aliphatic amines
    for u in 0..n {
        if ctx.z(u) != 7 || ctx.is_aromatic(u) || handled[u] {
            continue;
        }
        let (ns, nd, nt, na) = ctx.bond_counts(u);
        if nd > 0 || nt > 0 || na > 0 {
            continue;
        }
        // Quaternary ammonium (4 heavy bonds) is permanently charged, not ionizable.
        if ns >= 4 {
            continue;
        }
        // Skip hydrazine N-N / hydroxylamine N-O from simple amine baseline
        if ctx.heavy_adj[u]
            .iter()
            .any(|e| matches!(ctx.z(e.neighbor), 7 | 8))
        {
            continue;
        }

        let arom_neighbors: Vec<usize> = ctx.heavy_adj[u]
            .iter()
            .filter_map(|e| ctx.is_aromatic(e.neighbor).then_some(e.neighbor))
            .collect();

        if !arom_neighbors.is_empty() {
            handled[u] = true;
            let mut pka: f64 = if arom_neighbors.len() >= 2 { 0.80 } else { 4.60 };
            let mut shifts = Vec::new();
            if arom_neighbors.len() == 1 {
                let ar_c = arom_neighbors[0];
                let (ortho, meta, para) = aromatic_substituent_positions(ctx, ar_c);
                for sub in para {
                    match classify_aryl_substituent(ctx, sub) {
                        ArSubstKind::Nitro => {
                            pka -= 3.60;
                            shifts.push("para-NO2 (-3.60)");
                        }
                        ArSubstKind::Cyano => {
                            pka -= 2.80;
                            shifts.push("para-CN (-2.80)");
                        }
                        ArSubstKind::Halogen => {
                            pka -= 0.65;
                            shifts.push("para-halogen (-0.65)");
                        }
                        ArSubstKind::Alkoxy => {
                            pka += 0.70;
                            shifts.push("para-alkoxy (+0.70)");
                        }
                        _ => {}
                    }
                }
                for sub in ortho {
                    if classify_aryl_substituent(ctx, sub) == ArSubstKind::Nitro {
                        pka -= 4.80;
                        shifts.push("ortho-NO2 (-4.80)");
                    }
                }
                for sub in meta {
                    if classify_aryl_substituent(ctx, sub) == ArSubstKind::Nitro {
                        pka -= 2.15;
                        shifts.push("meta-NO2 (-2.15)");
                    }
                }
            }
            let note = if shifts.is_empty() {
                "Aniline aromatic amine baseline (4.60)".to_string()
            } else {
                format!("Aniline (4.60) + {}", shifts.join(", "))
            };
            out.push(PkaEstimate {
                atom_index: u,
                group_name: "aniline".into(),
                kind: PkaKind::Basic,
                pka: round2(pka.clamp(-1.0, 7.0)),
                note,
            });
        } else if ns >= 1 {
            handled[u] = true;
            let (base, label): (f64, &str) = match ns {
                1 => (10.60, "primary aliphatic amine"),
                2 => (10.70, "secondary aliphatic amine"),
                _ => (9.80, "tertiary aliphatic amine"),
            };
            // Inductive depression from beta heteroatoms (e.g. morpholine, ethanolamine)
            let mut shift: f64 = 0.0;
            for e in &ctx.heavy_adj[u] {
                let c_alpha = e.neighbor;
                if ctx.z(c_alpha) == 6 {
                    for e2 in &ctx.heavy_adj[c_alpha] {
                        if e2.neighbor == u {
                            continue;
                        }
                        if matches!(ctx.z(e2.neighbor), 7 | 8 | 9 | 17) {
                            shift -= 1.1;
                        } else if ctx.is_aromatic(e2.neighbor) {
                            shift -= 0.9; // benzylamine ≈ 9.3–9.7
                        }
                    }
                }
            }
            let pka = round2((base + shift.max(-4.5)).clamp(4.0, 11.5));
            out.push(PkaEstimate {
                atom_index: u,
                group_name: label.into(),
                kind: PkaKind::Basic,
                pka,
                note: if shift < 0.0 {
                    format!("{label} ({base:.2}) with beta-inductive shift ({shift:.2})")
                } else {
                    format!("{label} baseline ({base:.2})")
                },
            });
        }
    }

    // 12. Thiols: R-SH
    for s in 0..n {
        if ctx.z(s) != 16 || ctx.is_aromatic(s) || handled[s] {
            continue;
        }
        if ctx.heavy_adj[s].len() == 1 && ctx.total_hs[s] == 1 {
            let nb = ctx.heavy_adj[s][0].neighbor;
            let is_arom = ctx.is_aromatic(nb);
            let pka = if is_arom { 6.60 } else { 10.20 };
            out.push(PkaEstimate {
                atom_index: s,
                group_name: if is_arom {
                    "thiophenol".into()
                } else {
                    "thiol".into()
                },
                kind: PkaKind::Acidic,
                pka,
                note: if is_arom {
                    "Aromatic thiol (thiophenol) acidity".into()
                } else {
                    "Aliphatic thiol (-SH) acidity".into()
                },
            });
        }
    }

    out.sort_by_key(|e| e.atom_index);
    out
}

// ============================================================================
// Clean-Room Medicinal Chemistry Structural Alerts
// ============================================================================

fn detect_structural_alerts(ctx: &MolContext<'_>) -> Vec<StructuralAlert> {
    let mut alerts: Vec<StructuralAlert> = Vec::new();
    let mut seen: HashSet<&'static str> = HashSet::new();
    let mut push = |key: &'static str, name: &str, severity: &str, description: &str| {
        if seen.insert(key) {
            alerts.push(StructuralAlert {
                name: name.to_string(),
                severity: severity.to_string(),
                description: description.to_string(),
            });
        }
    };

    let n = ctx.graph.atoms.len();

    // 1. Michael acceptor: non-aromatic C=C conjugated to C=O, C#N, or S(=O)2
    for b in &ctx.graph.bonds {
        if b.aromatic || b.kind != BondKind::Double {
            continue;
        }
        if b.begin >= n || b.end >= n {
            continue;
        }
        let u = b.begin;
        let v = b.end;
        if ctx.z(u) == 6 && ctx.z(v) == 6 && !ctx.is_aromatic(u) && !ctx.is_aromatic(v) {
            let is_ewg_attached = |c: usize, other: usize| {
                ctx.heavy_adj[c].iter().any(|e| {
                    e.neighbor != other
                        && !e.aromatic
                        && e.kind == BondKind::Single
                        && (ctx.is_carbonyl_c(e.neighbor)
                            || ctx.is_cyano_c(e.neighbor)
                            || ctx.is_sulfonyl_s(e.neighbor))
                })
            };
            if is_ewg_attached(u, v) || is_ewg_attached(v, u) {
                push(
                    "michael_acceptor",
                    "Michael acceptor",
                    "high",
                    "Alpha,beta-unsaturated electrophile (C=C conjugated to C=O, C#N, or SO2) prone to covalent thiol addition.",
                );
            }
        }
    }

    // 2. Acyl halide / Sulfonyl halide
    for u in 0..n {
        if ctx.is_carbonyl_c(u) || ctx.is_sulfonyl_s(u) {
            let has_hal = ctx.heavy_adj[u]
                .iter()
                .any(|e| e.kind == BondKind::Single && ctx.is_halogen(e.neighbor));
            if has_hal {
                push(
                    "acyl_halide",
                    "Acyl or sulfonyl halide",
                    "high",
                    "Highly reactive acylating/sulfonylating electrophile that hydrolyzes rapidly in aqueous media.",
                );
            }
        }
    }

    // 3. Epoxide / Aziridine (3-membered ring containing O or N and 2 C)
    for ring in &ctx.rings {
        if ring.atoms.len() == 3 {
            let c_cnt = ring.atoms.iter().filter(|&&a| ctx.z(a) == 6).count();
            let o_cnt = ring.atoms.iter().filter(|&&a| ctx.z(a) == 8).count();
            let n_cnt = ring.atoms.iter().filter(|&&a| ctx.z(a) == 7).count();
            if c_cnt == 2 && (o_cnt == 1 || n_cnt == 1) {
                push(
                    "epoxide_aziridine",
                    "Epoxide / aziridine",
                    "high",
                    "Strained 3-membered heterocycle reactive toward nucleophilic ring opening (alkylating liability).",
                );
            }
        }
    }

    // 4. Nitroaromatic
    for u in 0..n {
        if ctx.is_nitro_n(u) {
            let on_arom = ctx.heavy_adj[u].iter().any(|e| ctx.is_aromatic(e.neighbor));
            if on_arom {
                push(
                    "nitroaromatic",
                    "Nitroaromatic",
                    "high",
                    "Aromatic nitro group associated with mutagenic nitroreduction and hepatotoxicity risks.",
                );
            }
        }
    }

    // 5. Hydrazine / Hydrazone (non-aromatic N-N single bond)
    for b in &ctx.graph.bonds {
        if b.aromatic || b.kind != BondKind::Single || b.begin >= n || b.end >= n {
            continue;
        }
        let u = b.begin;
        let v = b.end;
        if ctx.z(u) == 7 && ctx.z(v) == 7 && !ctx.is_aromatic(u) && !ctx.is_aromatic(v) {
            // Exclude azides (N=N=N) which have their own alert
            let is_azide = ctx.heavy_adj[u].iter().any(|e| e.neighbor != v && ctx.z(e.neighbor) == 7)
                || ctx.heavy_adj[v].iter().any(|e| e.neighbor != u && ctx.z(e.neighbor) == 7);
            if !is_azide {
                push(
                    "hydrazine",
                    "Hydrazine / hydrazone",
                    "high",
                    "N-N motif linked to reactive metabolite formation and assay interference.",
                );
            }
        }
    }

    // 6. Aldehyde (-CH=O); exclude formate esters/formic acid (-O-CH=O) and formamides (R2N-CH=O)
    for u in 0..n {
        if ctx.is_carbonyl_c(u) && !ctx.is_aromatic(u) && ctx.total_hs[u] >= 1 {
            let is_formate_or_formamide = ctx.heavy_adj[u]
                .iter()
                .any(|e| e.kind == BondKind::Single && matches!(ctx.z(e.neighbor), 7 | 8));
            if !is_formate_or_formamide {
                push(
                    "aldehyde",
                    "Aldehyde",
                    "medium",
                    "Reactive aldehyde carbonyl prone to Schiff-base formation with biological amines and rapid oxidation.",
                );
            }
        }
    }

    // 7. Quinone (6-membered non-aromatic carbocycle with 2 C=O and 2 endocyclic C=C or
    //    fused aromatic C:C bonds, covering benzoquinones, 1,4-naphthoquinones, and
    //    9,10-anthraquinones)
    for ring in &ctx.rings {
        if ring.aromatic || ring.atoms.len() != 6 {
            continue;
        }
        if !ring.atoms.iter().all(|&a| ctx.z(a) == 6) {
            continue;
        }
        let carbonyls = ring.atoms.iter().filter(|&&a| ctx.is_carbonyl_c(a)).count();
        let endo_conjugated = ring
            .bonds
            .iter()
            .filter(|&&bi| {
                ctx.graph.bonds[bi].aromatic || ctx.graph.bonds[bi].kind == BondKind::Double
            })
            .count();
        if carbonyls == 2 && endo_conjugated >= 2 {
            push(
                "quinone",
                "Quinone",
                "high",
                "Redox-active quinone core capable of reactive oxygen species cycling and covalent Michael addition.",
            );
        }
    }

    // 8. Rhodanine / Ene-rhodanine (5-membered ring with S, N, C(=S), C(=O), C)
    for ring in &ctx.rings {
        if ring.atoms.len() != 5 {
            continue;
        }
        let s_ring = ring.atoms.iter().filter(|&&a| ctx.z(a) == 16).count();
        let n_ring = ring.atoms.iter().filter(|&&a| ctx.z(a) == 7).count();
        let c_ring = ring.atoms.iter().filter(|&&a| ctx.z(a) == 6).count();
        if s_ring == 1 && n_ring == 1 && c_ring == 3 {
            let has_co = ring.atoms.iter().any(|&a| ctx.is_carbonyl_c(a));
            let has_cs = ring.atoms.iter().any(|&a| ctx.is_thiocarbonyl_c(a));
            if has_co && has_cs {
                push(
                    "rhodanine",
                    "Rhodanine / ene-rhodanine",
                    "high",
                    "Frequent-hitter rhodanine scaffold associated with non-specific assay interference and photoreactivity.",
                );
            }
        }
    }

    // 9. Polyhalogenated aromatic (>= 3 halogens directly bonded to one aromatic ring)
    for ring in &ctx.rings {
        if !ring.aromatic {
            continue;
        }
        let ring_set: HashSet<usize> = ring.atoms.iter().copied().collect();
        let mut hal_count = 0usize;
        for &a in &ring.atoms {
            for e in &ctx.heavy_adj[a] {
                if !ring_set.contains(&e.neighbor) && ctx.is_halogen(e.neighbor) {
                    hal_count += 1;
                }
            }
        }
        if hal_count >= 3 {
            push(
                "polyhalogenated_aromatic",
                "Polyhalogenated aromatic",
                "medium",
                "Aromatic ring bearing three or more halogens; elevated lipophilicity and metabolic persistence risk.",
            );
        }
    }

    // 10. Thiourea (non-aromatic N-C(=S)-N)
    for c in 0..n {
        if ctx.is_thiocarbonyl_c(c) && !ctx.is_aromatic(c) {
            let n_neighbors = ctx.heavy_adj[c]
                .iter()
                .filter(|e| e.kind == BondKind::Single && ctx.z(e.neighbor) == 7)
                .count();
            if n_neighbors >= 2 {
                push(
                    "thiourea",
                    "Thiourea",
                    "medium",
                    "Thiourea motif associated with thyroid toxicity and cytochrome P450 bioactivation.",
                );
            }
        }
    }

    // 11. Peroxide (O-O single bond) & Azide (linear N-N-N)
    for b in &ctx.graph.bonds {
        if b.begin >= n || b.end >= n {
            continue;
        }
        let u = b.begin;
        let v = b.end;
        if b.kind == BondKind::Single && ctx.z(u) == 8 && ctx.z(v) == 8 {
            push(
                "peroxide",
                "Peroxide",
                "high",
                "Labile O-O peroxide bond prone to homolytic cleavage and oxidative reactivity.",
            );
        }
    }
    for u in 0..n {
        if ctx.z(u) == 7 && !ctx.is_aromatic(u) {
            let n_neighbors: Vec<&AdjEntry> = ctx.heavy_adj[u]
                .iter()
                .filter(|e| !e.aromatic && ctx.z(e.neighbor) == 7)
                .collect();
            if n_neighbors.len() == 2 {
                let has_mult = n_neighbors
                    .iter()
                    .any(|e| matches!(e.kind, BondKind::Double | BondKind::Triple));
                if has_mult && !ctx.atom_in_ring[u] {
                    push(
                        "azide",
                        "Organic azide",
                        "high",
                        "Energetic linear N3 azide functional group with chemical reactivity and safety hazards.",
                    );
                }
            }
        }
    }

    alerts
}

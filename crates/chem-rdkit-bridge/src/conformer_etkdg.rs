//! RDKit ETKDGv3 + MMFF94s/UFF conformer ensemble bridge, deterministic pure-Rust
//! torsion-aware fallback generator, and exact 3D geometry / 2D NOESY analytics.
//!
//! # Architecture
//!
//! 1. [`generate_conformer_ensemble`] first attempts to call the optional additive C ABI
//!    symbol `chem_bridge_embed_conformers_json` on the loaded `libchem_rdkit` bridge
//!    (RDKit ETKDGv3 + MMFF94s with automatic UFF fallback for boron/metals).
//! 2. When the loaded prebuilt `libchem_rdkit` binary does not yet export that optional
//!    symbol (`Ok(None)`) or when `libchem_rdkit` is unavailable (e.g. WASM or headless
//!    builds), it falls back cleanly to [`generate_conformer_ensemble_pure_rust`], which
//!    parses SMILES, builds 3D coordinates with explicit hydrogens, samples rotatable
//!    torsions across multiple deterministic seeds, minimizes a stretch/angle/torsion/steric
//!    force field, and assigns Boltzmann weights at `298.15 K`.
//! 3. Exact 3D measurements ([`measure_distance_angstrom`], [`measure_angle_deg`],
//!    [`measure_dihedral_deg`], [`measure_dihedral`]) and Boltzmann `r^-6`-averaged
//!    interproton distances ([`compute_boltzmann_noe_distances`]) power 3D structure
//!    viewers and 2D NOESY assignment pipelines.

use std::collections::{HashMap, HashSet, VecDeque};

use serde::{Deserialize, Serialize};

use crate::error::{BridgeError, StatusCode};

/// Standard room temperature in Kelvin used for Boltzmann population weighting.
pub const ROOM_TEMPERATURE_K: f64 = 298.15;

/// CODATA molar gas constant in kcal/(mol·K) (`8.31446261815324 / 4184.0`).
pub const GAS_CONSTANT_KCAL_MOL_K: f64 = 0.001_987_204_258_640_831_6;

/// Default maximum effective interproton distance (Å) reported for 2D NOESY scoring.
pub const DEFAULT_NOE_CUTOFF_ANGSTROM: f64 = 5.0;

/// Upper bound (exclusive) in Å for a strong NOE cross-peak (`< 2.5 Å`).
pub const NOE_STRONG_MAX_ANGSTROM: f64 = 2.5;

/// Upper bound (exclusive) in Å for a medium NOE cross-peak (`2.5–3.5 Å`).
pub const NOE_MEDIUM_MAX_ANGSTROM: f64 = 3.5;

/// Upper bound (inclusive) in Å for a weak NOE cross-peak (`3.5–5.0 Å`).
pub const NOE_WEAK_MAX_ANGSTROM: f64 = 5.0;

/// Method identifier reported when RDKit ETKDGv3 + MMFF94s generated the ensemble.
pub const METHOD_ETKDGV3_MMFF94S: &str = "etkdgv3_mmff94s";

/// Method identifier reported when the pure-Rust torsion fallback generated the ensemble.
pub const METHOD_PURE_RUST_FALLBACK: &str = "pure_rust_torsion_fallback";

/// Hard safety cap on total atoms (including explicit hydrogens) in the pure-Rust fallback.
const MAX_FALLBACK_ATOMS: usize = 600;

/// Tetrahedral angle in radians (`arccos(-1/3) ≈ 109.4712°`).
const TETRAHEDRAL_RAD: f64 = 1.910_633_236_249_018_6;

/// A single atom with 3D Cartesian coordinates in Ångströms.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Atom3DCoord {
    /// 0-based atom index within the conformer.
    pub index: usize,
    /// Atomic number (`1` = H, `6` = C, `7` = N, `8` = O, ...).
    pub atomic_num: u8,
    /// Element symbol (e.g. `"C"`, `"H"`, `"O"`, `"N"`).
    pub symbol: String,
    /// X coordinate in Ångströms.
    pub x: f64,
    /// Y coordinate in Ångströms.
    pub y: f64,
    /// Z coordinate in Ångströms.
    pub z: f64,
}

/// A covalent bond edge in a 3D conformer.
///
/// `order` uses standard 3D encoding: `1` single, `2` double, `3` triple, `4` aromatic.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct Bond3DEdge {
    /// 0-based index of the begin atom.
    pub begin_idx: usize,
    /// 0-based index of the end atom.
    pub end_idx: usize,
    /// Bond order (`1` single, `2` double, `3` triple, `4` aromatic).
    pub order: u8,
}

/// One energy-minimized 3D conformer entry in a Boltzmann-weighted ensemble.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Conformer3DEntry {
    /// Force-field potential energy in kcal/mol.
    pub energy_kcal: f64,
    /// Energy relative to the lowest-energy conformer in the ensemble (kcal/mol, `>= 0.0`).
    pub rel_energy_kcal: f64,
    /// Normalized Boltzmann population weight at the ensemble temperature (`sum == 1.0`).
    pub boltzmann_weight: f64,
    /// Force field label (`"mmff94s"`, `"mmff94"`, `"uff"`, or `"pure_rust_mm"`).
    pub force_field: String,
    /// Explicit-hydrogen Cartesian 3D coordinates.
    pub atoms: Vec<Atom3DCoord>,
    /// Covalent bond connectivity.
    pub bonds: Vec<Bond3DEdge>,
}

/// Multi-conformer 3D ensemble with Boltzmann populations at 298.15 K.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ConformerEnsemble {
    /// Input SMILES string.
    pub smiles: String,
    /// Generation engine (`"etkdgv3_mmff94s"`, `"etkdgv3_uff"`, `"pure_rust_torsion_fallback"`, ...).
    pub method: String,
    /// Temperature in Kelvin used for Boltzmann weighting (`298.15`).
    pub temperature_k: f64,
    /// Energy-ranked conformers (lowest energy first) whose `boltzmann_weight` values sum to `1.0`.
    pub conformers: Vec<Conformer3DEntry>,
}

/// Measured torsion / dihedral angle for a four-atom sequence `i-j-k-l`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DihedralMeasurement {
    /// Atom indices `[i, j, k, l]`.
    pub atoms: [usize; 4],
    /// Signed IUPAC dihedral angle in degrees (`-180.0..=180.0`).
    pub dihedral_deg: f64,
    /// Klyne–Prelog conformational descriptor (`"synperiplanar"`, `"synclinal"`,
    /// `"anticlinal"`, or `"antiperiplanar"`).
    pub conformation_class: String,
}

/// Qualitative 2D NOESY cross-peak intensity classification from effective distance `r_eff`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NoeIntensityClass {
    /// Strong NOE (`r_eff < 2.5 Å`).
    Strong,
    /// Medium NOE (`2.5 Å <= r_eff < 3.5 Å`).
    Medium,
    /// Weak NOE (`3.5 Å <= r_eff <= 5.0 Å`).
    Weak,
    /// Very weak / beyond standard 5.0 Å NOESY cutoff (`r_eff > 5.0 Å`).
    VeryWeak,
}

/// Boltzmann `r^-6`-averaged interproton (`H···H`) effective distance for 2D NOESY scoring.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct InterprotonNoeDistance {
    /// Atom index of the first proton (`atomic_num == 1`).
    pub atom_i: usize,
    /// Atom index of the second proton (`atomic_num == 1`).
    pub atom_j: usize,
    /// Atom index of the heavy atom bonded to `atom_i`, if any.
    pub heavy_parent_i: Option<usize>,
    /// Atom index of the heavy atom bonded to `atom_j`, if any.
    pub heavy_parent_j: Option<usize>,
    /// Boltzmann `r^-6`-averaged effective distance `r_eff = (sum_k w_k * r_k^(-6))^(-1/6)` in Å.
    pub r_eff_angstrom: f64,
    /// Minimum distance across populated conformers in Å.
    pub min_distance_angstrom: f64,
    /// Maximum distance across populated conformers in Å.
    pub max_distance_angstrom: f64,
    /// Relative NOE cross-peak intensity proxy `(2.0 / r_eff)^6`.
    pub relative_intensity: f64,
    /// Qualitative NOE intensity bucket (`strong`, `medium`, `weak`, `very_weak`).
    pub intensity_class: NoeIntensityClass,
    /// Shortest topological bond separation between `atom_i` and `atom_j`, if connected.
    pub bond_separation: Option<usize>,
}

#[derive(Deserialize)]
struct NativeEnsemblePayload {
    #[serde(default)]
    method: Option<String>,
    #[serde(default)]
    temperature_k: Option<f64>,
    conformers: Vec<Conformer3DEntry>,
}

/// Generates a Boltzmann-weighted 3D conformer ensemble for `smiles`.
///
/// Tries the native RDKit ETKDGv3 + MMFF94s/UFF bridge (`chem_bridge_embed_conformers_json`)
/// first. If `libchem_rdkit` is unavailable or the loaded binary predates the additive
/// conformer symbol (`Ok(None)`), falls back transparently to
/// [`generate_conformer_ensemble_pure_rust`].
pub fn generate_conformer_ensemble(
    smiles: &str,
    max_confs: usize,
    seed: u32,
) -> Result<ConformerEnsemble, BridgeError> {
    let trimmed = smiles.trim();
    if trimmed.is_empty() {
        return Err(BridgeError::InvalidInput("empty SMILES".into()));
    }
    if max_confs == 0 {
        return Err(BridgeError::InvalidInput(
            "max_confs must be at least 1".into(),
        ));
    }

    if let Ok(rd) = crate::bridge() {
        match rd.embed_conformers_etkdg(trimmed, max_confs, seed, true) {
            Ok(Some(json)) => return parse_native_conformer_json(smiles, &json),
            Ok(None) => {
                // Prebuilt libchem_rdkit lacks the optional symbol — use pure-Rust fallback.
            }
            Err(
                e @ (BridgeError::InvalidInput(_)
                | BridgeError::Native {
                    code: StatusCode::InvalidArgument | StatusCode::Parse | StatusCode::Chemistry,
                    ..
                }),
            ) => return Err(e),
            Err(_) => {
                // Transient/unavailable bridge failure — use pure-Rust fallback.
            }
        }
    }

    generate_conformer_ensemble_pure_rust(smiles, max_confs, seed)
}

/// Parses JSON produced by `chem_bridge_embed_conformers_json` into a validated
/// [`ConformerEnsemble`] with energy-sorted conformers and normalized Boltzmann weights.
pub fn parse_native_conformer_json(
    smiles: &str,
    json: &str,
) -> Result<ConformerEnsemble, BridgeError> {
    let mut payload: NativeEnsemblePayload = serde_json::from_str(json)?;
    if payload.conformers.is_empty() {
        return Err(BridgeError::Native {
            code: StatusCode::Internal,
            message: "conformer payload contained zero conformers".into(),
        });
    }

    let temperature_k = payload
        .temperature_k
        .filter(|&t| t.is_finite() && t > 0.0)
        .unwrap_or(ROOM_TEMPERATURE_K);

    payload.conformers.sort_by(|a, b| {
        a.energy_kcal
            .partial_cmp(&b.energy_kcal)
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    let energies: Vec<f64> = payload.conformers.iter().map(|c| c.energy_kcal).collect();
    let min_e = energies[0];
    let weights = boltzmann_weights_at_temperature(&energies, temperature_k);
    for (conf, w) in payload.conformers.iter_mut().zip(weights) {
        conf.rel_energy_kcal = (conf.energy_kcal - min_e).max(0.0);
        conf.boltzmann_weight = w;
    }

    let method = payload.method.unwrap_or_else(|| {
        let ff = payload.conformers[0].force_field.as_str();
        match ff {
            "mmff94s" => METHOD_ETKDGV3_MMFF94S.to_owned(),
            "mmff94" => "etkdgv3_mmff94".to_owned(),
            "uff" => "etkdgv3_uff".to_owned(),
            _ => METHOD_ETKDGV3_MMFF94S.to_owned(),
        }
    });

    Ok(ConformerEnsemble {
        smiles: smiles.to_owned(),
        method,
        temperature_k,
        conformers: payload.conformers,
    })
}

/// Computes normalized Boltzmann population weights `w_k = exp(-(E_k - E_min)/(R*T)) / Z`
/// from conformer energies in kcal/mol at `temperature_k` Kelvin.
pub fn boltzmann_weights_at_temperature(energies_kcal: &[f64], temperature_k: f64) -> Vec<f64> {
    if energies_kcal.is_empty() {
        return Vec::new();
    }
    if !temperature_k.is_finite() || temperature_k <= 0.0 {
        let u = 1.0 / energies_kcal.len() as f64;
        return vec![u; energies_kcal.len()];
    }
    let min_e = energies_kcal
        .iter()
        .copied()
        .filter(|e| e.is_finite())
        .fold(f64::INFINITY, f64::min);
    if !min_e.is_finite() {
        let u = 1.0 / energies_kcal.len() as f64;
        return vec![u; energies_kcal.len()];
    }
    let rt = GAS_CONSTANT_KCAL_MOL_K * temperature_k;
    let raw: Vec<f64> = energies_kcal
        .iter()
        .map(|&e| {
            if e.is_finite() {
                (-(e - min_e).max(0.0) / rt).exp()
            } else {
                0.0
            }
        })
        .collect();
    let sum: f64 = raw.iter().sum();
    if sum > 0.0 && sum.is_finite() {
        raw.into_iter().map(|w| w / sum).collect()
    } else {
        let u = 1.0 / energies_kcal.len() as f64;
        vec![u; energies_kcal.len()]
    }
}

/// Computes exact Boltzmann `r^-6`-averaged distance
/// `r_eff = (sum_k w_k * r_k^(-6) / sum_k w_k)^(-1/6)` from `(distance_angstrom, weight)` pairs.
pub fn boltzmann_average_r6(distances_and_weights: &[(f64, f64)]) -> Option<f64> {
    let mut inv6_sum = 0.0_f64;
    let mut w_sum = 0.0_f64;
    for &(r, w) in distances_and_weights {
        if r.is_finite() && w.is_finite() && r > 1e-6 && w > 0.0 {
            inv6_sum += w * r.powi(-6);
            w_sum += w;
        }
    }
    if w_sum <= 0.0 || inv6_sum <= 0.0 || !inv6_sum.is_finite() {
        return None;
    }
    let r_eff = (inv6_sum / w_sum).powf(-1.0 / 6.0);
    r_eff.is_finite().then_some(r_eff)
}

/// Classifies an effective interproton distance into standard 2D NOESY intensity buckets:
/// `strong < 2.5 Å`, `medium 2.5–3.5 Å`, `weak 3.5–5.0 Å`, `very_weak > 5.0 Å`.
pub fn classify_noe_intensity(r_eff_angstrom: f64) -> NoeIntensityClass {
    if r_eff_angstrom < NOE_STRONG_MAX_ANGSTROM {
        NoeIntensityClass::Strong
    } else if r_eff_angstrom < NOE_MEDIUM_MAX_ANGSTROM {
        NoeIntensityClass::Medium
    } else if r_eff_angstrom <= NOE_WEAK_MAX_ANGSTROM {
        NoeIntensityClass::Weak
    } else {
        NoeIntensityClass::VeryWeak
    }
}

fn find_atom(conf: &Conformer3DEntry, idx: usize) -> Option<&Atom3DCoord> {
    conf.atoms
        .get(idx)
        .filter(|a| a.index == idx)
        .or_else(|| conf.atoms.iter().find(|a| a.index == idx))
}

#[derive(Clone, Copy, Debug)]
struct Vec3(f64, f64, f64);

impl Vec3 {
    fn from_atom(a: &Atom3DCoord) -> Self {
        Self(a.x, a.y, a.z)
    }

    fn add(self, o: Self) -> Self {
        Self(self.0 + o.0, self.1 + o.1, self.2 + o.2)
    }

    fn sub(self, o: Self) -> Self {
        Self(self.0 - o.0, self.1 - o.1, self.2 - o.2)
    }

    fn scale(self, s: f64) -> Self {
        Self(self.0 * s, self.1 * s, self.2 * s)
    }

    fn dot(self, o: Self) -> f64 {
        self.0 * o.0 + self.1 * o.1 + self.2 * o.2
    }

    fn cross(self, o: Self) -> Self {
        Self(
            self.1 * o.2 - self.2 * o.1,
            self.2 * o.0 - self.0 * o.2,
            self.0 * o.1 - self.1 * o.0,
        )
    }

    fn norm_sq(self) -> f64 {
        self.dot(self)
    }

    fn norm(self) -> f64 {
        self.norm_sq().sqrt()
    }

    fn normalized(self) -> Option<Self> {
        let n = self.norm();
        if n > 1e-12 && n.is_finite() {
            Some(self.scale(1.0 / n))
        } else {
            None
        }
    }

    fn is_finite(self) -> bool {
        self.0.is_finite() && self.1.is_finite() && self.2.is_finite()
    }
}

/// Euclidean distance in Ångströms between atoms `i` and `j` in `conf`.
pub fn measure_distance_angstrom(conf: &Conformer3DEntry, i: usize, j: usize) -> Option<f64> {
    let a = find_atom(conf, i)?;
    let b = find_atom(conf, j)?;
    let d = Vec3::from_atom(b).sub(Vec3::from_atom(a)).norm();
    d.is_finite().then_some(d)
}

/// Valence / three-point angle `i-j-k` (vertex at `j`) in degrees (`0.0..=180.0`).
pub fn measure_angle_deg(conf: &Conformer3DEntry, i: usize, j: usize, k: usize) -> Option<f64> {
    let pi = Vec3::from_atom(find_atom(conf, i)?);
    let pj = Vec3::from_atom(find_atom(conf, j)?);
    let pk = Vec3::from_atom(find_atom(conf, k)?);
    let u = pi.sub(pj);
    let v = pk.sub(pj);
    let lu = u.norm();
    let lv = v.norm();
    if lu < 1e-12 || lv < 1e-12 || !lu.is_finite() || !lv.is_finite() {
        return None;
    }
    let cross_norm = u.cross(v).norm();
    let dot = u.dot(v);
    let deg = cross_norm.atan2(dot).to_degrees();
    deg.is_finite().then_some(deg)
}

/// Signed IUPAC dihedral / torsion angle `i-j-k-l` in degrees (`-180.0..=180.0`).
///
/// Convention: looking down the `j -> k` bond, clockwise rotation from `j -> i` to
/// `k -> l` is positive (`cis` / eclipsed = `0°`, `+gauche` = `+60°`, `-gauche` = `-60°`,
/// `anti` / trans = `180°`).
pub fn measure_dihedral_deg(
    conf: &Conformer3DEntry,
    i: usize,
    j: usize,
    k: usize,
    l: usize,
) -> Option<f64> {
    let pi = Vec3::from_atom(find_atom(conf, i)?);
    let pj = Vec3::from_atom(find_atom(conf, j)?);
    let pk = Vec3::from_atom(find_atom(conf, k)?);
    let pl = Vec3::from_atom(find_atom(conf, l)?);
    dihedral_deg_points(pi, pj, pk, pl)
}

fn dihedral_deg_points(pi: Vec3, pj: Vec3, pk: Vec3, pl: Vec3) -> Option<f64> {
    let b1 = pj.sub(pi);
    let b2 = pk.sub(pj);
    let b3 = pl.sub(pk);
    let u2 = b2.normalized()?;
    let n1 = b1.cross(b2);
    let n2 = b2.cross(b3);
    let n1_norm = n1.norm();
    let n2_norm = n2.norm();
    if n1_norm < 1e-12 || n2_norm < 1e-12 {
        return None;
    }
    let n1u = n1.scale(1.0 / n1_norm);
    let n2u = n2.scale(1.0 / n2_norm);
    let x = n1u.dot(n2u);
    let y = u2.dot(n1u.cross(n2u));
    let mut deg = y.atan2(x).to_degrees();
    if !deg.is_finite() {
        return None;
    }
    if deg <= -180.0 + 1e-12 {
        deg = 180.0;
    } else if deg.abs() < 1e-12 {
        deg = 0.0;
    }
    Some(deg)
}

/// Measures a signed dihedral `i-j-k-l` and attaches its Klyne–Prelog conformational class.
pub fn measure_dihedral(
    conf: &Conformer3DEntry,
    i: usize,
    j: usize,
    k: usize,
    l: usize,
) -> Option<DihedralMeasurement> {
    let dihedral_deg = measure_dihedral_deg(conf, i, j, k, l)?;
    let abs_deg = dihedral_deg.abs();
    let conformation_class = if abs_deg < 30.0 {
        "synperiplanar"
    } else if abs_deg < 90.0 {
        "synclinal"
    } else if abs_deg < 150.0 {
        "anticlinal"
    } else {
        "antiperiplanar"
    };
    Some(DihedralMeasurement {
        atoms: [i, j, k, l],
        dihedral_deg,
        conformation_class: conformation_class.to_owned(),
    })
}

/// Computes Boltzmann `r^-6`-averaged interproton (`H···H`) distances across `ensemble`
/// within `cutoff_angstrom` (typically `5.0 Å`) for direct 2D NOESY assignment.
///
/// Effective distances follow `r_eff = (sum_k w_k * r_k^(-6))^(-1/6)` and are returned
/// sorted from shortest (strongest NOE) to longest.
pub fn compute_boltzmann_noe_distances(
    ensemble: &ConformerEnsemble,
    cutoff_angstrom: f64,
) -> Vec<InterprotonNoeDistance> {
    let Some(first) = ensemble.conformers.first() else {
        return Vec::new();
    };
    if !cutoff_angstrom.is_finite() || cutoff_angstrom <= 0.0 {
        return Vec::new();
    }

    let proton_indices: Vec<usize> = first
        .atoms
        .iter()
        .filter(|a| a.atomic_num == 1)
        .map(|a| a.index)
        .collect();
    if proton_indices.len() < 2 {
        return Vec::new();
    }

    // Build adjacency list from the reference conformer topology for parent lookup & bond distance.
    let max_idx = first
        .atoms
        .iter()
        .map(|a| a.index)
        .max()
        .unwrap_or(0)
        .saturating_add(1);
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); max_idx];
    for b in &first.bonds {
        if b.begin_idx < max_idx && b.end_idx < max_idx {
            adj[b.begin_idx].push(b.end_idx);
            adj[b.end_idx].push(b.begin_idx);
        }
    }
    let heavy_parent = |h_idx: usize| -> Option<usize> {
        adj.get(h_idx)?
            .iter()
            .copied()
            .find(|&nbr| find_atom(first, nbr).is_some_and(|a| a.atomic_num > 1))
    };

    // Precompute shortest topological bond distances from each proton via BFS.
    let mut dist_maps: HashMap<usize, Vec<Option<usize>>> = HashMap::new();
    for &p_idx in &proton_indices {
        let mut d = vec![None; max_idx];
        if p_idx < max_idx {
            let mut q = VecDeque::new();
            d[p_idx] = Some(0);
            q.push_back(p_idx);
            while let Some(u) = q.pop_front() {
                let du = d[u].unwrap_or(0);
                for &v in &adj[u] {
                    if d[v].is_none() {
                        d[v] = Some(du + 1);
                        q.push_back(v);
                    }
                }
            }
        }
        dist_maps.insert(p_idx, d);
    }

    let mut results = Vec::new();
    let mut samples: Vec<(f64, f64)> = Vec::with_capacity(ensemble.conformers.len());

    for pi in 0..proton_indices.len() {
        let atom_i = proton_indices[pi];
        let parent_i = heavy_parent(atom_i);
        for &atom_j in &proton_indices[pi + 1..] {
            samples.clear();
            let mut min_d = f64::INFINITY;
            let mut max_d = 0.0_f64;

            for conf in &ensemble.conformers {
                let w = conf.boltzmann_weight;
                if !w.is_finite() || w <= 0.0 {
                    continue;
                }
                if let Some(r) = measure_distance_angstrom(conf, atom_i, atom_j)
                    && r > 1e-6
                    && r.is_finite()
                {
                    samples.push((r, w));
                    if r < min_d {
                        min_d = r;
                    }
                    if r > max_d {
                        max_d = r;
                    }
                }
            }

            let Some(r_eff) = boltzmann_average_r6(&samples) else {
                continue;
            };
            if r_eff > cutoff_angstrom {
                continue;
            }
            let relative_intensity = (2.0 / r_eff).powi(6);
            let intensity_class = classify_noe_intensity(r_eff);
            let bond_separation = dist_maps
                .get(&atom_i)
                .and_then(|m| m.get(atom_j).copied().flatten());

            results.push(InterprotonNoeDistance {
                atom_i,
                atom_j,
                heavy_parent_i: parent_i,
                heavy_parent_j: heavy_parent(atom_j),
                r_eff_angstrom: r_eff,
                min_distance_angstrom: min_d,
                max_distance_angstrom: max_d,
                relative_intensity,
                intensity_class,
                bond_separation,
            });
        }
    }

    results.sort_by(|a, b| {
        a.r_eff_angstrom
            .partial_cmp(&b.r_eff_angstrom)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| a.atom_i.cmp(&b.atom_i))
            .then_with(|| a.atom_j.cmp(&b.atom_j))
    });
    results
}

// ===========================================================================
// Pure-Rust deterministic torsion-aware conformer ensemble fallback

/// Deterministic SplitMix64 PRNG (zero external RNG dependencies).
#[derive(Clone, Debug)]
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self {
            state: seed ^ 0x9E37_79B9_7F4A_7C15,
        }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn next_f64(&mut self) -> f64 {
        // Uniform in [0, 1)
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    fn uniform(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next_f64()
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Hybridization {
    Sp,
    Sp2,
    Sp3,
    Hydrogen,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum BondDirHint {
    None,
    Up,
    Down,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ChiralSpec {
    None,
    /// `@` (`@TH1`): anticlockwise looking from first SMILES neighbor toward center.
    Ccw,
    /// `@@` (`@TH2`): clockwise looking from first SMILES neighbor toward center.
    Cw,
}

#[derive(Clone, Debug)]
struct ParsedAtom {
    atomic_num: u8,
    symbol: String,
    aromatic: bool,
    bracketed: bool,
    explicit_hs: u8,
    chiral: ChiralSpec,
}

#[derive(Clone, Debug)]
struct ParsedBond {
    u: usize,
    v: usize,
    order: u8,
    dir_from_u: BondDirHint,
}

#[derive(Clone, Debug)]
struct ParsedGraph {
    atoms: Vec<ParsedAtom>,
    bonds: Vec<ParsedBond>,
    /// Neighbor indices around each atom in exact Daylight SMILES order (preceding atom,
    /// bracket implicit H if `explicit_hs == 1`, ring-closure digits at their parse position,
    /// and subsequent branches/atoms).
    smiles_neighbors: Vec<Vec<usize>>,
    n_heavy: usize,
}

fn element_info(symbol: &str) -> Option<(u8, &'static str)> {
    match symbol {
        "H" | "D" | "T" => Some((1, "H")),
        "He" => Some((2, "He")),
        "Li" => Some((3, "Li")),
        "Be" => Some((4, "Be")),
        "B" => Some((5, "B")),
        "C" => Some((6, "C")),
        "N" => Some((7, "N")),
        "O" => Some((8, "O")),
        "F" => Some((9, "F")),
        "Ne" => Some((10, "Ne")),
        "Na" => Some((11, "Na")),
        "Mg" => Some((12, "Mg")),
        "Al" => Some((13, "Al")),
        "Si" => Some((14, "Si")),
        "P" => Some((15, "P")),
        "S" => Some((16, "S")),
        "Cl" => Some((17, "Cl")),
        "Ar" => Some((18, "Ar")),
        "K" => Some((19, "K")),
        "Ca" => Some((20, "Ca")),
        "Ti" => Some((22, "Ti")),
        "V" => Some((23, "V")),
        "Cr" => Some((24, "Cr")),
        "Mn" => Some((25, "Mn")),
        "Fe" => Some((26, "Fe")),
        "Co" => Some((27, "Co")),
        "Ni" => Some((28, "Ni")),
        "Cu" => Some((29, "Cu")),
        "Zn" => Some((30, "Zn")),
        "Ga" => Some((31, "Ga")),
        "Ge" => Some((32, "Ge")),
        "As" => Some((33, "As")),
        "Se" => Some((34, "Se")),
        "Br" => Some((35, "Br")),
        "Kr" => Some((36, "Kr")),
        "Ru" => Some((44, "Ru")),
        "Rh" => Some((45, "Rh")),
        "Pd" => Some((46, "Pd")),
        "Ag" => Some((47, "Ag")),
        "Sn" => Some((50, "Sn")),
        "Sb" => Some((51, "Sb")),
        "Te" => Some((52, "Te")),
        "I" => Some((53, "I")),
        "Ir" => Some((77, "Ir")),
        "Pt" => Some((78, "Pt")),
        "Au" => Some((79, "Au")),
        "Hg" => Some((80, "Hg")),
        "Pb" => Some((82, "Pb")),
        "Bi" => Some((83, "Bi")),
        _ => None,
    }
}

fn covalent_radius(z: u8) -> f64 {
    match z {
        1 => 0.31,
        5 => 0.84,
        6 => 0.76,
        7 => 0.71,
        8 => 0.66,
        9 => 0.57,
        14 => 1.11,
        15 => 1.07,
        16 => 1.05,
        17 => 1.02,
        34 => 1.20,
        35 => 1.20,
        53 => 1.39,
        _ => 1.25,
    }
}

fn vdw_params(z: u8) -> (f64, f64) {
    // (vdw_radius_angstrom, well_depth_kcal_mol)
    match z {
        1 => (1.20, 0.020),
        5 => (1.92, 0.095),
        6 => (1.70, 0.086),
        7 => (1.55, 0.120),
        8 => (1.52, 0.140),
        9 => (1.47, 0.061),
        14 => (2.10, 0.150),
        15 => (1.80, 0.200),
        16 => (1.80, 0.200),
        17 => (1.75, 0.220),
        35 => (1.85, 0.250),
        53 => (1.98, 0.300),
        _ => (1.85, 0.100),
    }
}

fn ideal_bond_length(z1: u8, z2: u8, order: u8) -> f64 {
    let (a, b) = if z1 <= z2 { (z1, z2) } else { (z2, z1) };
    match (a, b, order) {
        (1, 1, _) => 0.74,
        (1, 6, _) => 1.09,
        (1, 7, _) => 1.01,
        (1, 8, _) => 0.96,
        (1, 16, _) => 1.34,
        (1, 5, _) => 1.19,
        (6, 6, 1) => 1.54,
        (6, 6, 2) => 1.34,
        (6, 6, 3) => 1.20,
        (6, 6, 4) => 1.40,
        (6, 7, 1) => 1.47,
        (6, 7, 2) => 1.28,
        (6, 7, 3) => 1.16,
        (6, 7, 4) => 1.34,
        (6, 8, 1) => 1.43,
        (6, 8, 2) => 1.22,
        (6, 8, 4) => 1.36,
        (6, 9, _) => 1.35,
        (6, 17, _) => 1.77,
        (6, 35, _) => 1.94,
        (6, 53, _) => 2.14,
        (6, 16, 1) => 1.82,
        (6, 16, 2) => 1.61,
        (6, 16, 4) => 1.71,
        (5, 6, _) => 1.56,
        (5, 8, _) => 1.37,
        (7, 8, 1) => 1.40,
        (7, 8, 2) => 1.22,
        (8, 15, 1) => 1.60,
        (8, 15, 2) => 1.48,
        (8, 16, 1) => 1.58,
        (8, 16, 2) => 1.44,
        _ => {
            let base = covalent_radius(a) + covalent_radius(b);
            match order {
                2 => base * 0.87,
                3 => base * 0.78,
                4 => base * 0.91,
                _ => base,
            }
        }
    }
}

fn parse_smiles_pure_rust(smiles: &str) -> Result<ParsedGraph, BridgeError> {
    if !smiles.is_ascii() {
        return Err(BridgeError::InvalidInput(
            "non-ASCII character in SMILES".into(),
        ));
    }
    let bytes = smiles.as_bytes();
    if bytes.is_empty() {
        return Err(BridgeError::InvalidInput("empty SMILES".into()));
    }

    const MAX_PURE_RUST_SMILES_BYTES: usize = 8_192;
    const MAX_BRANCH_DEPTH: usize = 128;

    if smiles.len() > MAX_PURE_RUST_SMILES_BYTES {
        return Err(BridgeError::InvalidInput(format!(
            "SMILES length {} exceeds pure-Rust conformer limit {MAX_PURE_RUST_SMILES_BYTES}",
            smiles.len()
        )));
    }

    let mut atoms: Vec<ParsedAtom> = Vec::new();
    let mut bonds: Vec<ParsedBond> = Vec::new();
    let mut smiles_slots: Vec<Vec<Option<usize>>> = Vec::new();
    let mut branch_stack: Vec<Option<usize>> = Vec::new();
    let mut ring_open: HashMap<u32, (usize, Option<u8>, BondDirHint, usize)> = HashMap::new();
    let mut prev_atom: Option<usize> = None;
    let mut pending_order: Option<u8> = None;
    let mut pending_dir = BondDirHint::None;
    let mut i = 0usize;

    while i < bytes.len() {
        let ch = bytes[i];
        match ch {
            b' ' | b'\t' | b'\r' | b'\n' => {
                i += 1;
            }
            b'.' => {
                prev_atom = None;
                pending_order = None;
                pending_dir = BondDirHint::None;
                i += 1;
            }
            b'(' => {
                if prev_atom.is_none() {
                    return Err(BridgeError::InvalidInput(
                        "SMILES branch '(' without preceding atom".into(),
                    ));
                }
                if branch_stack.len() >= MAX_BRANCH_DEPTH {
                    return Err(BridgeError::InvalidInput(format!(
                        "SMILES branch nesting exceeds maximum depth {MAX_BRANCH_DEPTH}"
                    )));
                }
                branch_stack.push(prev_atom);
                i += 1;
            }
            b')' => {
                prev_atom = branch_stack.pop().ok_or_else(|| {
                    BridgeError::InvalidInput("unmatched ')' in SMILES".into())
                })?;
                pending_order = None;
                pending_dir = BondDirHint::None;
                i += 1;
            }
            b'-' => {
                pending_order = Some(1);
                pending_dir = BondDirHint::None;
                i += 1;
            }
            b'=' => {
                pending_order = Some(2);
                pending_dir = BondDirHint::None;
                i += 1;
            }
            b'#' => {
                pending_order = Some(3);
                pending_dir = BondDirHint::None;
                i += 1;
            }
            b':' => {
                pending_order = Some(4);
                pending_dir = BondDirHint::None;
                i += 1;
            }
            b'/' => {
                pending_order = Some(1);
                pending_dir = BondDirHint::Up;
                i += 1;
            }
            b'\\' => {
                pending_order = Some(1);
                pending_dir = BondDirHint::Down;
                i += 1;
            }
            b'0'..=b'9' | b'%' => {
                let Some(cur) = prev_atom else {
                    return Err(BridgeError::InvalidInput(
                        "SMILES ring closure without preceding atom".into(),
                    ));
                };
                let ring_num: u32 = if ch == b'%' {
                    if i + 2 >= bytes.len()
                        || !bytes[i + 1].is_ascii_digit()
                        || !bytes[i + 2].is_ascii_digit()
                    {
                        return Err(BridgeError::InvalidInput(
                            "malformed %NN ring closure in SMILES".into(),
                        ));
                    }
                    let num = u32::from(bytes[i + 1] - b'0') * 10 + u32::from(bytes[i + 2] - b'0');
                    i += 3;
                    num
                } else {
                    let num = u32::from(ch - b'0');
                    i += 1;
                    num
                };
                if let Some((open_atom, open_order, open_dir, open_slot)) =
                    ring_open.remove(&ring_num)
                {
                    if open_atom == cur {
                        return Err(BridgeError::InvalidInput(
                            "self-loop ring closure in SMILES".into(),
                        ));
                    }
                    if bonds
                        .iter()
                        .any(|b| (b.u == open_atom && b.v == cur) || (b.u == cur && b.v == open_atom))
                    {
                        return Err(BridgeError::InvalidInput(
                            "duplicate parallel bond in SMILES ring closure".into(),
                        ));
                    }
                    let order = pending_order.or(open_order).unwrap_or_else(|| {
                        if atoms[open_atom].aromatic && atoms[cur].aromatic {
                            4
                        } else {
                            1
                        }
                    });
                    // `dir_from_u` is stored from `open_atom -> cur`. When the directional
                    // slash appears only on the closing digit (`cur -> open_atom`), flip it.
                    let dir = if open_dir != BondDirHint::None {
                        open_dir
                    } else {
                        match pending_dir {
                            BondDirHint::Up => BondDirHint::Down,
                            BondDirHint::Down => BondDirHint::Up,
                            BondDirHint::None => BondDirHint::None,
                        }
                    };
                    smiles_slots[open_atom][open_slot] = Some(cur);
                    smiles_slots[cur].push(Some(open_atom));
                    bonds.push(ParsedBond {
                        u: open_atom,
                        v: cur,
                        order,
                        dir_from_u: dir,
                    });
                } else {
                    let open_slot = smiles_slots[cur].len();
                    smiles_slots[cur].push(None);
                    ring_open.insert(ring_num, (cur, pending_order, pending_dir, open_slot));
                }
                pending_order = None;
                pending_dir = BondDirHint::None;
            }
            b'[' => {
                let start = i + 1;
                let mut end = start;
                while end < bytes.len() && bytes[end] != b']' {
                    end += 1;
                }
                if end >= bytes.len() {
                    return Err(BridgeError::InvalidInput(
                        "unclosed '[' bracket atom in SMILES".into(),
                    ));
                }
                let inner = &smiles[start..end];
                let atom = parse_bracket_atom(inner)?;
                let reserve_bracket_h = atom.bracketed && atom.explicit_hs == 1;
                let idx = atoms.len();
                atoms.push(atom);
                smiles_slots.push(Vec::new());
                if let Some(prev) = prev_atom {
                    let order = pending_order.unwrap_or_else(|| {
                        if atoms[prev].aromatic && atoms[idx].aromatic {
                            4
                        } else {
                            1
                        }
                    });
                    smiles_slots[prev].push(Some(idx));
                    smiles_slots[idx].push(Some(prev));
                    bonds.push(ParsedBond {
                        u: prev,
                        v: idx,
                        order,
                        dir_from_u: pending_dir,
                    });
                }
                if reserve_bracket_h {
                    // Daylight SMILES places a single bracket-attached H immediately after
                    // the preceding atom (or first if the chiral atom starts the fragment).
                    smiles_slots[idx].push(None);
                }
                prev_atom = Some(idx);
                pending_order = None;
                pending_dir = BondDirHint::None;
                i = end + 1;
            }
            _ => {
                let (atom, step) = parse_organic_atom(&smiles[i..])?;
                let idx = atoms.len();
                atoms.push(atom);
                smiles_slots.push(Vec::new());
                if let Some(prev) = prev_atom {
                    let order = pending_order.unwrap_or_else(|| {
                        if atoms[prev].aromatic && atoms[idx].aromatic {
                            4
                        } else {
                            1
                        }
                    });
                    smiles_slots[prev].push(Some(idx));
                    smiles_slots[idx].push(Some(prev));
                    bonds.push(ParsedBond {
                        u: prev,
                        v: idx,
                        order,
                        dir_from_u: pending_dir,
                    });
                }
                prev_atom = Some(idx);
                pending_order = None;
                pending_dir = BondDirHint::None;
                i += step;
            }
        }
        if atoms.len() > MAX_FALLBACK_ATOMS {
            return Err(BridgeError::InvalidInput(format!(
                "SMILES exceeds pure-Rust fallback limit of {MAX_FALLBACK_ATOMS} atoms"
            )));
        }
    }

    if !branch_stack.is_empty() {
        return Err(BridgeError::InvalidInput("unclosed '(' in SMILES".into()));
    }
    if !ring_open.is_empty() {
        return Err(BridgeError::InvalidInput(
            "unclosed ring digit in SMILES".into(),
        ));
    }
    if atoms.is_empty() {
        return Err(BridgeError::InvalidInput(
            "SMILES contained no atoms".into(),
        ));
    }

    // Determine implicit hydrogen counts and append explicit H atoms (keeping original
    // atoms first, matching RDKit `MolOps::addHs`).
    let n_initial = atoms.len();
    let mut valence_half: Vec<u32> = vec![0; n_initial];
    let mut arom_bond_count: Vec<u32> = vec![0; n_initial];
    for b in &bonds {
        let half = match b.order {
            2 => 4,
            3 => 6,
            4 => {
                arom_bond_count[b.u] += 1;
                arom_bond_count[b.v] += 1;
                3
            }
            _ => 2,
        };
        valence_half[b.u] += half;
        valence_half[b.v] += half;
    }

    let mut hs_to_add: Vec<(usize, u8)> = Vec::new();
    for idx in 0..n_initial {
        let a = &atoms[idx];
        let add_h = if a.bracketed {
            a.explicit_hs
        } else {
            // Convert bond order sum (in half-units) to integer valence consumed.
            let used = valence_half[idx].div_ceil(2);
            if a.aromatic {
                match a.atomic_num {
                    6 => 4u32.saturating_sub(used) as u8,
                    7 => 3u32.saturating_sub(used) as u8,
                    5 => 3u32.saturating_sub(used) as u8,
                    15 => 3u32.saturating_sub(used) as u8,
                    _ => 0,
                }
            } else {
                let target: u32 = match a.atomic_num {
                    5 => 3,
                    6 => 4,
                    7 => {
                        if used <= 3 {
                            3
                        } else {
                            5
                        }
                    }
                    8 => 2,
                    15 => {
                        if used <= 3 {
                            3
                        } else {
                            5
                        }
                    }
                    16 => {
                        if used <= 2 {
                            2
                        } else if used <= 4 {
                            4
                        } else {
                            6
                        }
                    }
                    9 | 17 | 35 | 53 => 1,
                    _ => 0,
                };
                target.saturating_sub(used) as u8
            }
        };
        if add_h > 0 {
            hs_to_add.push((idx, add_h));
        }
    }

    let total_hs: usize = hs_to_add.iter().map(|&(_, c)| usize::from(c)).sum();
    if n_initial.saturating_add(total_hs) > MAX_FALLBACK_ATOMS {
        return Err(BridgeError::InvalidInput(format!(
            "SMILES with explicit hydrogens exceeds pure-Rust fallback limit of {MAX_FALLBACK_ATOMS} atoms"
        )));
    }

    for (parent, count) in hs_to_add {
        for _ in 0..count {
            let h_idx = atoms.len();
            atoms.push(ParsedAtom {
                atomic_num: 1,
                symbol: "H".to_owned(),
                aromatic: false,
                bracketed: false,
                explicit_hs: 0,
                chiral: ChiralSpec::None,
            });
            smiles_slots.push(vec![Some(parent)]);
            if let Some(slot) = smiles_slots[parent].iter_mut().find(|s| s.is_none()) {
                *slot = Some(h_idx);
            } else {
                smiles_slots[parent].push(Some(h_idx));
            }
            bonds.push(ParsedBond {
                u: parent,
                v: h_idx,
                order: 1,
                dir_from_u: BondDirHint::None,
            });
        }
    }

    let smiles_neighbors: Vec<Vec<usize>> = smiles_slots
        .into_iter()
        .map(|row| row.into_iter().flatten().collect())
        .collect();

    Ok(ParsedGraph {
        atoms,
        bonds,
        smiles_neighbors,
        n_heavy: n_initial,
    })
}

fn parse_organic_atom(slice: &str) -> Result<(ParsedAtom, usize), BridgeError> {
    if slice.starts_with("Cl") {
        return Ok((
            ParsedAtom {
                atomic_num: 17,
                symbol: "Cl".to_owned(),
                aromatic: false,
                bracketed: false,
                explicit_hs: 0,
                chiral: ChiralSpec::None,
            },
            2,
        ));
    }
    if slice.starts_with("Br") {
        return Ok((
            ParsedAtom {
                atomic_num: 35,
                symbol: "Br".to_owned(),
                aromatic: false,
                bracketed: false,
                explicit_hs: 0,
                chiral: ChiralSpec::None,
            },
            2,
        ));
    }
    let ch = slice.as_bytes()[0];
    let (z, sym, arom) = match ch {
        b'B' => (5, "B", false),
        b'C' => (6, "C", false),
        b'N' => (7, "N", false),
        b'O' => (8, "O", false),
        b'P' => (15, "P", false),
        b'S' => (16, "S", false),
        b'F' => (9, "F", false),
        b'I' => (53, "I", false),
        b'b' => (5, "B", true),
        b'c' => (6, "C", true),
        b'n' => (7, "N", true),
        b'o' => (8, "O", true),
        b'p' => (15, "P", true),
        b's' => (16, "S", true),
        _ => {
            return Err(BridgeError::InvalidInput(format!(
                "unexpected token '{}' in SMILES",
                ch as char
            )));
        }
    };
    Ok((
        ParsedAtom {
            atomic_num: z,
            symbol: sym.to_owned(),
            aromatic: arom,
            bracketed: false,
            explicit_hs: 0,
            chiral: ChiralSpec::None,
        },
        1,
    ))
}

fn parse_bracket_atom(inner: &str) -> Result<ParsedAtom, BridgeError> {
    if !inner.is_ascii() {
        return Err(BridgeError::InvalidInput(
            "non-ASCII character in bracket atom".into(),
        ));
    }
    let b = inner.as_bytes();
    let mut i = 0usize;
    // Skip optional isotope digits
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    if i >= b.len() {
        return Err(BridgeError::InvalidInput(format!(
            "empty element in bracket atom [{inner}]"
        )));
    }
    if !b[i].is_ascii_alphabetic() {
        return Err(BridgeError::InvalidInput(format!(
            "invalid element symbol in bracket atom [{inner}]"
        )));
    }
    let aromatic = b[i].is_ascii_lowercase();
    let sym_start = i;
    i += 1;
    if i < b.len() && b[i].is_ascii_lowercase() {
        let two = &inner[sym_start..=i];
        let title = format!("{}{}", two[..1].to_ascii_uppercase(), &two[1..]);
        if element_info(&title).is_some() {
            i += 1;
        }
    }
    let raw_sym = &inner[sym_start..i];
    let title_sym = if raw_sym.len() == 1 {
        raw_sym.to_ascii_uppercase()
    } else {
        format!("{}{}", raw_sym[..1].to_ascii_uppercase(), &raw_sym[1..])
    };
    let (atomic_num, canonical_sym) = element_info(&title_sym).ok_or_else(|| {
        BridgeError::InvalidInput(format!("unknown element '{raw_sym}' in bracket atom"))
    })?;

    // Parse Daylight tetrahedral chirality markers (`@`, `@@`, `@TH1`, `@TH2`).
    // Extended non-tetrahedral descriptors (`@AL`, `@SP`, `@TB`, `@OH`) are skipped safely.
    let mut chiral = ChiralSpec::None;
    if i < b.len() && b[i] == b'@' {
        i += 1;
        if i < b.len() && b[i] == b'@' {
            chiral = ChiralSpec::Cw;
            i += 1;
        } else if i + 2 < b.len() && &b[i..i + 2] == b"TH" && b[i + 2].is_ascii_digit() {
            chiral = match b[i + 2] {
                b'1' => ChiralSpec::Ccw,
                b'2' => ChiralSpec::Cw,
                _ => ChiralSpec::None,
            };
            i += 3;
        } else if i + 2 <= b.len()
            && matches!(&b[i..i + 2], b"AL" | b"SP" | b"TB" | b"OH")
        {
            i += 2;
            while i < b.len() && b[i].is_ascii_digit() {
                i += 1;
            }
        } else {
            chiral = ChiralSpec::Ccw;
        }
    }

    // Optional explicit hydrogen count (H, H0..H9)
    let mut explicit_hs = 0u8;
    if i < b.len() && b[i] == b'H' {
        i += 1;
        if i < b.len() && b[i].is_ascii_digit() {
            explicit_hs = b[i] - b'0';
            i += 1;
        } else {
            explicit_hs = 1;
        }
    }

    // Optional formal charge (+, -, ++, --, +2, -2, ...)
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        let mark = b[i];
        i += 1;
        if i < b.len() && b[i].is_ascii_digit() {
            while i < b.len() && b[i].is_ascii_digit() {
                i += 1;
            }
        } else {
            while i < b.len() && b[i] == mark {
                i += 1;
            }
        }
    }

    // Ignore optional :atom_class suffix
    if i < b.len() && b[i] == b':' {
        i += 1;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
    }

    if i != b.len() {
        return Err(BridgeError::InvalidInput(format!(
            "unparsed suffix '{}' in bracket atom [{inner}]",
            &inner[i..]
        )));
    }

    Ok(ParsedAtom {
        atomic_num,
        symbol: canonical_sym.to_owned(),
        aromatic,
        bracketed: true,
        explicit_hs,
        chiral,
    })
}

#[derive(Clone, Copy, Debug)]
struct ChiralCenter {
    center: usize,
    /// Four distinct bonded neighbors in exact Daylight SMILES order `[n0, n1, n2, n3]`.
    nbrs: [usize; 4],
    /// `+1.0` for `@` (CCW) and `-1.0` for `@@` (CW).
    target_sign: f64,
    /// Lower bound on `target_sign * V` (`0.7 * ideal_tetrahedral_volume`).
    min_vol: f64,
}

#[derive(Clone, Debug)]
struct MolTopology {
    graph: ParsedGraph,
    adj: Vec<Vec<(usize, u8, usize)>>, // (neighbor, order, bond_idx)
    hyb: Vec<Hybridization>,
    in_ring_bond: Vec<bool>,
    small_rings: Vec<Vec<usize>>,
    angles: Vec<(usize, usize, usize, f64, f64)>, // (i, j, k, cos_theta0_or_linear_flag, k_c)
    torsions: Vec<(usize, usize, usize, usize, f64, f64, f64)>, // (i,j,k,l, V, sign, n)
    oops: Vec<(usize, usize, usize, usize)>,      // (center, a, b, c)
    chiral_centers: Vec<ChiralCenter>,
    nonbonded_pairs: Vec<(usize, usize, f64, f64, f64)>, // (i, j, r_vdw_sq, eps, scale)
    rotatable_bonds: Vec<(usize, usize, Vec<usize>, bool)>, // (u, v, rotating_atoms, is_sp3_sp3)
}

fn build_topology(graph: ParsedGraph) -> MolTopology {
    let n = graph.atoms.len();
    let mut adj: Vec<Vec<(usize, u8, usize)>> = vec![Vec::new(); n];
    for (bi, b) in graph.bonds.iter().enumerate() {
        adj[b.u].push((b.v, b.order, bi));
        adj[b.v].push((b.u, b.order, bi));
    }

    // Detect ring bonds and extract smallest cycles (for ring seeding).
    let mut in_ring_bond = vec![false; graph.bonds.len()];
    let mut seen_rings: HashSet<Vec<usize>> = HashSet::new();
    let mut small_rings: Vec<Vec<usize>> = Vec::new();

    for (bi, b) in graph.bonds.iter().enumerate() {
        if let Some(path) = shortest_path_excluding_edge(n, &adj, b.u, b.v, bi) {
            in_ring_bond[bi] = true;
            if path.len() <= 10 {
                let mut key = path.clone();
                key.sort_unstable();
                if seen_rings.insert(key) {
                    small_rings.push(path);
                }
            }
        }
    }
    small_rings.sort_by_key(Vec::len);

    // Hybridization assignment.
    let mut hyb = vec![Hybridization::Sp3; n];
    for i in 0..n {
        if graph.atoms[i].atomic_num == 1 {
            hyb[i] = Hybridization::Hydrogen;
            continue;
        }
        let mut n_double = 0usize;
        let mut n_triple = 0usize;
        let mut has_arom = graph.atoms[i].aromatic;
        for &(_, order, _) in &adj[i] {
            match order {
                2 => n_double += 1,
                3 => n_triple += 1,
                4 => has_arom = true,
                _ => {}
            }
        }
        let z = graph.atoms[i].atomic_num;
        let deg = adj[i].len();
        // Hypervalent tetrahedral/pyramidal centers (sulfones/sulfonamides S(=O)2, sulfoxides S=O,
        // phosphates/phosphonates P(=O), and 4-coordinate borates [B-]) adopt tetrahedral Sp3
        // geometry rather than linear Sp or planar Sp2.
        hyb[i] = if (z == 16 && deg >= 3)
            || (z == 15 && deg >= 3)
            || (z == 5 && deg >= 4)
        {
            Hybridization::Sp3
        } else if n_triple > 0 || n_double >= 2 {
            Hybridization::Sp
        } else if has_arom || n_double == 1 || z == 5 {
            Hybridization::Sp2
        } else {
            Hybridization::Sp3
        };
    }
    // Amide/ester/aniline conjugation: neutral N (degree <= 3) or O (degree <= 2) bonded to
    // an sp2/aromatic C adopts near-sp2 planarity, while 4-coordinate quaternary ammonium
    // `[N@+]` remains tetrahedral Sp3 so its chirality is preserved.
    for i in 0..n {
        if matches!((graph.atoms[i].atomic_num, adj[i].len()), (7, 1..=3) | (8, 1..=2))
            && hyb[i] == Hybridization::Sp3
            && adj[i].iter().any(|&(nb, ord, _)| {
                ord == 1 && graph.atoms[nb].atomic_num == 6 && hyb[nb] == Hybridization::Sp2
            })
        {
            hyb[i] = Hybridization::Sp2;
        }
    }

    // Build all 1-3 angle terms.
    let mut angles = Vec::new();
    for j in 0..n {
        let nbrs = &adj[j];
        if nbrs.len() < 2 {
            continue;
        }
        let (theta0, k_a) = match hyb[j] {
            Hybridization::Sp => (std::f64::consts::PI, 80.0),
            Hybridization::Sp2 => (120.0_f64.to_radians(), 70.0),
            Hybridization::Sp3 | Hybridization::Hydrogen => {
                let t = match graph.atoms[j].atomic_num {
                    8 => 104.5_f64.to_radians(),
                    7 => 107.0_f64.to_radians(),
                    16 => 98.0_f64.to_radians(),
                    _ => TETRAHEDRAL_RAD,
                };
                (t, 60.0)
            }
        };
        let is_linear = theta0 > 175.0_f64.to_radians();
        let (c0, k_c) = if is_linear {
            (-2.0, k_a) // sentinel c0 < -1.5 indicates linear energy k_c * (1 + cos(theta))
        } else {
            let sin_t = theta0.sin();
            (theta0.cos(), k_a / (sin_t * sin_t).max(0.1))
        };
        for a in 0..nbrs.len() {
            for b in (a + 1)..nbrs.len() {
                angles.push((nbrs[a].0, j, nbrs[b].0, c0, k_c));
            }
        }
    }

    // Build all 1-4 torsion terms.
    let mut torsions = Vec::new();
    for b in &graph.bonds {
        let (j, k) = (b.u, b.v);
        if adj[j].len() < 2 || adj[k].len() < 2 {
            continue;
        }
        let (v_bar, sign, mult) = match b.order {
            2 => (8.0, -1.0, 2.0), // 0.5*V*(1 - cos(2*phi)): minima at 0 and 180 deg
            4 => (6.0, -1.0, 2.0), // aromatic planar
            3 => continue,
            _ => match (hyb[j], hyb[k]) {
                (Hybridization::Sp3, Hybridization::Sp3) => (0.35, 1.0, 3.0), // minima at ±60, 180
                (Hybridization::Sp2, Hybridization::Sp2) => (1.2, -1.0, 2.0), // conjugated planar
                _ => (0.15, 1.0, 3.0),
            },
        };
        for &(i_atom, _, _) in &adj[j] {
            if i_atom == k {
                continue;
            }
            for &(l_atom, _, _) in &adj[k] {
                if l_atom == j || l_atom == i_atom {
                    continue;
                }
                torsions.push((i_atom, j, k, l_atom, v_bar, sign, mult));
            }
        }
    }

    // Out-of-plane planarity terms for 3-coordinate sp2 centers.
    let mut oops = Vec::new();
    for c in 0..n {
        if hyb[c] == Hybridization::Sp2 && adj[c].len() == 3 {
            oops.push((c, adj[c][0].0, adj[c][1].0, adj[c][2].0));
        }
    }

    // Tetrahedral `@` / `@@` chiral centers with 4 distinct neighbors in exact SMILES order.
    let mut chiral_centers = Vec::new();
    for c in 0..n {
        let target_sign = match graph.atoms[c].chiral {
            ChiralSpec::Ccw => 1.0,
            ChiralSpec::Cw => -1.0,
            ChiralSpec::None => continue,
        };
        if hyb[c] != Hybridization::Sp3 {
            continue;
        }
        let sn = &graph.smiles_neighbors[c];
        if sn.len() != 4 {
            continue;
        }
        let nbrs = [sn[0], sn[1], sn[2], sn[3]];
        let all_distinct = nbrs[0] != nbrs[1]
            && nbrs[0] != nbrs[2]
            && nbrs[0] != nbrs[3]
            && nbrs[1] != nbrs[2]
            && nbrs[1] != nbrs[3]
            && nbrs[2] != nbrs[3];
        if !all_distinct {
            continue;
        }
        let mut r = [1.54_f64; 4];
        let mut all_bonded = true;
        for k in 0..4 {
            if let Some(&(_, ord, _)) = adj[c].iter().find(|&&(nb, _, _)| nb == nbrs[k]) {
                r[k] = ideal_bond_length(
                    graph.atoms[c].atomic_num,
                    graph.atoms[nbrs[k]].atomic_num,
                    ord,
                );
            } else {
                all_bonded = false;
                break;
            }
        }
        if !all_bonded {
            continue;
        }
        let ideal_vol = (4.0 / (3.0 * 3.0_f64.sqrt()))
            * (r[0] * r[1] * r[2] + r[0] * r[1] * r[3] + r[0] * r[2] * r[3] + r[1] * r[2] * r[3]);
        chiral_centers.push(ChiralCenter {
            center: c,
            nbrs,
            target_sign,
            min_vol: 0.70 * ideal_vol,
        });
    }

    // Topological pair separation (1-2, 1-3, 1-4, 1-5+) for non-bonded interactions.
    let mut pair_sep = vec![vec![99u8; n]; n];
    for (start, row) in pair_sep.iter_mut().enumerate() {
        let mut q = VecDeque::new();
        row[start] = 0;
        q.push_back(start);
        while let Some(u) = q.pop_front() {
            let d = row[u];
            if d >= 4 {
                continue;
            }
            for &(v, _, _) in &adj[u] {
                if row[v] > d + 1 {
                    row[v] = d + 1;
                    q.push_back(v);
                }
            }
        }
    }
    let mut nonbonded_pairs = Vec::new();
    for i in 0..n {
        let (ri, ei) = vdw_params(graph.atoms[i].atomic_num);
        for j in (i + 1)..n {
            let sep = pair_sep[i][j];
            if sep <= 2 {
                continue;
            }
            let scale = if sep == 3 { 0.5 } else { 1.0 };
            let (rj, ej) = vdw_params(graph.atoms[j].atomic_num);
            // Bondi vdW radii define collision diameter sigma = ri + rj (E(sigma) = 0),
            // so the LJ 12-6 minimum sits at r_min = 2^(1/6) * sigma.
            let r_min = 1.122_462_048_309_373 * (ri + rj);
            let eps = (ei * ej).sqrt();
            nonbonded_pairs.push((i, j, r_min * r_min, eps, scale));
        }
    }

    // Identify rotatable bonds: non-ring single bonds connecting two heavy atoms
    // where each endpoint has >= 2 neighbors.
    let mut rotatable_bonds = Vec::new();
    for (bi, b) in graph.bonds.iter().enumerate() {
        if b.order != 1 || in_ring_bond[bi] {
            continue;
        }
        if graph.atoms[b.u].atomic_num <= 1 || graph.atoms[b.v].atomic_num <= 1 {
            continue;
        }
        if adj[b.u].len() < 2 || adj[b.v].len() < 2 {
            continue;
        }
        // Prefer heavy-heavy torsions first; collect atoms on the smaller side of the cut.
        let side_v = reachable_without_edge(n, &adj, b.v, bi);
        let side_u = reachable_without_edge(n, &adj, b.u, bi);
        let (u, v, rotating) = if side_v.len() <= side_u.len() {
            (b.u, b.v, side_v)
        } else {
            (b.v, b.u, side_u)
        };
        let is_sp3_sp3 = hyb[u] == Hybridization::Sp3 && hyb[v] == Hybridization::Sp3;
        rotatable_bonds.push((u, v, rotating, is_sp3_sp3));
    }

    // Prioritize rotatable bonds that carry heavy atoms on both sides (so e.g. butane's
    // central C1-C2 bond comes first ahead of terminal methyl rotors).
    rotatable_bonds.sort_by_key(|(u, v, _, _)| {
        let u_heavy_other = adj[*u]
            .iter()
            .filter(|&&(nb, _, _)| nb != *v && graph.atoms[nb].atomic_num > 1)
            .count();
        let v_heavy_other = adj[*v]
            .iter()
            .filter(|&&(nb, _, _)| nb != *u && graph.atoms[nb].atomic_num > 1)
            .count();
        let both_heavy = u_heavy_other > 0 && v_heavy_other > 0;
        (if both_heavy { 0u8 } else { 1u8 }, *u, *v)
    });

    MolTopology {
        graph,
        adj,
        hyb,
        in_ring_bond,
        small_rings,
        angles,
        torsions,
        oops,
        chiral_centers,
        nonbonded_pairs,
        rotatable_bonds,
    }
}

fn shortest_path_excluding_edge(
    n: usize,
    adj: &[Vec<(usize, u8, usize)>],
    start: usize,
    goal: usize,
    skip_bond: usize,
) -> Option<Vec<usize>> {
    let mut parent = vec![None; n];
    let mut visited = vec![false; n];
    let mut q = VecDeque::new();
    visited[start] = true;
    q.push_back(start);
    while let Some(u) = q.pop_front() {
        if u == goal {
            let mut path = vec![goal];
            let mut cur = goal;
            while let Some(p) = parent[cur] {
                path.push(p);
                cur = p;
            }
            path.reverse();
            return Some(path);
        }
        for &(v, _, bi) in &adj[u] {
            if bi == skip_bond || visited[v] {
                continue;
            }
            visited[v] = true;
            parent[v] = Some(u);
            q.push_back(v);
        }
    }
    None
}

fn reachable_without_edge(
    n: usize,
    adj: &[Vec<(usize, u8, usize)>],
    start: usize,
    skip_bond: usize,
) -> Vec<usize> {
    let mut visited = vec![false; n];
    let mut out = Vec::new();
    let mut q = VecDeque::new();
    visited[start] = true;
    q.push_back(start);
    while let Some(u) = q.pop_front() {
        out.push(u);
        for &(v, _, bi) in &adj[u] {
            if bi == skip_bond || visited[v] {
                continue;
            }
            visited[v] = true;
            q.push_back(v);
        }
    }
    out
}

/// Builds deterministic initial 3D coordinates (Å) with ring chair pucker polarity
/// `pucker_sign` (`+1.0` or `-1.0`) so ring inversion explores both chair conformers
/// cleanly while preserving exact `@`/`@@` tetrahedral stereochemistry.
fn build_initial_coords_with_pucker(topo: &MolTopology, pucker_sign: f64) -> Vec<Vec3> {
    let n = topo.graph.atoms.len();
    let mut pos = vec![Vec3(0.0, 0.0, 0.0); n];
    let mut placed = vec![false; n];

    // Identify connected heavy-atom components (salts / multi-fragment SMILES).
    let mut comp_offset_x = 0.0_f64;

    for start in 0..topo.graph.n_heavy {
        if placed[start] {
            continue;
        }
        let origin = Vec3(comp_offset_x, 0.0, 0.0);

        // If this component contains a ring, seed the first ring in the component cleanly.
        let comp_atoms = component_heavy_atoms(topo, start);
        let comp_set: HashSet<usize> = comp_atoms.iter().copied().collect();

        let seed_ring = topo
            .small_rings
            .iter()
            .find(|r| r.iter().all(|a| comp_set.contains(a)));

        if let Some(ring) = seed_ring {
            place_seed_ring(topo, ring, origin, pucker_sign, &mut pos, &mut placed);
        } else {
            pos[start] = origin;
            placed[start] = true;
        }

        // Iteratively place fused rings sharing an already-placed edge.
        let mut progress = true;
        while progress {
            progress = false;
            for ring in &topo.small_rings {
                if !ring.iter().all(|a| comp_set.contains(a)) {
                    continue;
                }
                let placed_count = ring.iter().filter(|&&a| placed[a]).count();
                if placed_count == 0 || placed_count == ring.len() {
                    continue;
                }
                if place_attached_ring(topo, ring, pucker_sign, &mut pos, &mut placed) {
                    progress = true;
                }
            }
        }

        // Place remaining heavy atoms in BFS order from already-placed atoms.
        let mut queue: VecDeque<usize> = comp_atoms
            .iter()
            .copied()
            .filter(|&a| placed[a])
            .collect();
        while let Some(u) = queue.pop_front() {
            let unplaced_heavy: Vec<(usize, u8)> = topo.adj[u]
                .iter()
                .filter(|&&(v, _, _)| v < topo.graph.n_heavy && !placed[v])
                .map(|&(v, ord, _)| (v, ord))
                .collect();
            if unplaced_heavy.is_empty() {
                continue;
            }
            place_children_around(topo, u, &unplaced_heavy, &mut pos, &mut placed);
            for (v, _) in unplaced_heavy {
                queue.push_back(v);
            }
        }

        // Place explicit hydrogens around every heavy atom in this component.
        for &u in &comp_atoms {
            let unplaced_h: Vec<(usize, u8)> = topo.adj[u]
                .iter()
                .filter(|&&(v, _, _)| v >= topo.graph.n_heavy && !placed[v])
                .map(|&(v, ord, _)| (v, ord))
                .collect();
            if !unplaced_h.is_empty() {
                place_children_around(topo, u, &unplaced_h, &mut pos, &mut placed);
            }
        }

        let max_x = comp_atoms
            .iter()
            .map(|&a| pos[a].0)
            .fold(comp_offset_x, f64::max);
        comp_offset_x = max_x + 5.0;
    }

    // Handle any remaining hydrogen-only fragment (e.g. `[HH]`, `[H+]`).
    for idx in 0..n {
        if !placed[idx] {
            pos[idx] = Vec3(comp_offset_x, 0.0, 0.0);
            placed[idx] = true;
            for &(v, ord, _) in &topo.adj[idx] {
                if !placed[v] {
                    let r = ideal_bond_length(
                        topo.graph.atoms[idx].atomic_num,
                        topo.graph.atoms[v].atomic_num,
                        ord,
                    );
                    pos[v] = Vec3(comp_offset_x + r, 0.0, 0.0);
                    placed[v] = true;
                }
            }
            comp_offset_x += 4.0;
        }
    }

    // Apply any explicit E/Z double-bond stereo hints from SMILES `/` and `\` bonds.
    enforce_double_bond_stereo(topo, &mut pos);

    pos
}

fn component_heavy_atoms(topo: &MolTopology, start: usize) -> Vec<usize> {
    let mut visited = vec![false; topo.graph.n_heavy];
    let mut out = Vec::new();
    let mut q = VecDeque::new();
    visited[start] = true;
    q.push_back(start);
    while let Some(u) = q.pop_front() {
        out.push(u);
        for &(v, _, _) in &topo.adj[u] {
            if v < topo.graph.n_heavy && !visited[v] {
                visited[v] = true;
                q.push_back(v);
            }
        }
    }
    out
}

fn place_seed_ring(
    topo: &MolTopology,
    ring: &[usize],
    origin: Vec3,
    pucker_sign: f64,
    pos: &mut [Vec3],
    placed: &mut [bool],
) {
    let m = ring.len();
    let avg_len: f64 = (0..m)
        .map(|k| {
            let u = ring[k];
            let v = ring[(k + 1) % m];
            let ord = topo.adj[u]
                .iter()
                .find(|&&(nb, _, _)| nb == v)
                .map_or(1, |&(_, o, _)| o);
            ideal_bond_length(
                topo.graph.atoms[u].atomic_num,
                topo.graph.atoms[v].atomic_num,
                ord,
            )
        })
        .sum::<f64>()
        / (m as f64);
    let is_planar = ring.iter().all(|&a| topo.hyb[a] == Hybridization::Sp2);
    let pucker = if is_planar || m <= 4 {
        0.0
    } else if m == 6 {
        0.255 // authentic cyclohexane chair alternating ±0.255 Å
    } else {
        0.14
    };
    let xy_chord = (avg_len * avg_len - 4.0 * pucker * pucker)
        .max(0.25)
        .sqrt();
    let radius = xy_chord / (2.0 * (std::f64::consts::PI / m as f64).sin());

    for (k, &a) in ring.iter().enumerate() {
        let ang = 2.0 * std::f64::consts::PI * (k as f64) / (m as f64);
        let z = pucker_sign * if k % 2 == 0 { pucker } else { -pucker };
        pos[a] = origin.add(Vec3(radius * ang.cos(), radius * ang.sin(), z));
        placed[a] = true;
    }
}

fn place_attached_ring(
    topo: &MolTopology,
    ring: &[usize],
    pucker_sign: f64,
    pos: &mut [Vec3],
    placed: &mut [bool],
) -> bool {
    let m = ring.len();
    // Look for a contiguous placed edge (u, v) in `ring` where next atom is unplaced.
    for start in 0..m {
        let u = ring[start];
        let v = ring[(start + 1) % m];
        if placed[u] && placed[v] && !placed[ring[(start + 2) % m]] {
            let edge = pos[v].sub(pos[u]);
            let Some(e_x) = edge.normalized() else {
                return false;
            };
            let mid = pos[u].add(pos[v]).scale(0.5);

            // Pick normal pointing AWAY from already-placed neighbors of u and v.
            let mut inward = Vec3(0.0, 0.0, 0.0);
            for &anchor in &[u, v] {
                for &(nb, _, _) in &topo.adj[anchor] {
                    if nb != u && nb != v && placed[nb] {
                        inward = inward.add(pos[nb].sub(mid));
                    }
                }
            }
            // Orthogonalize inward against e_x; pick -inward as outward direction.
            let proj = inward.sub(e_x.scale(inward.dot(e_x)));
            let e_y = proj
                .normalized()
                .map(|p| p.scale(-1.0))
                .unwrap_or_else(|| orthogonal_unit(e_x));
            let e_z = e_x.cross(e_y);

            let edge_len = edge.norm().max(1.2);
            let half_angle = std::f64::consts::PI / (m as f64);
            let apothem = (0.5 * edge_len) / half_angle.tan();
            let radius = (0.5 * edge_len) / half_angle.sin();
            let center = mid.add(e_y.scale(apothem));

            // Angle of v from center in (e_x, e_y) basis:
            let rv = pos[v].sub(center);
            let ang_v = rv.dot(e_y).atan2(rv.dot(e_x));
            let ru = pos[u].sub(center);
            let ang_u = ru.dot(e_y).atan2(ru.dot(e_x));
            let mut step = ang_v - ang_u;
            while step > std::f64::consts::PI {
                step -= 2.0 * std::f64::consts::PI;
            }
            while step < -std::f64::consts::PI {
                step += 2.0 * std::f64::consts::PI;
            }
            let dir_sign = if step >= 0.0 { 1.0 } else { -1.0 };
            let delta = dir_sign * 2.0 * std::f64::consts::PI / (m as f64);

            let is_planar = ring.iter().all(|&a| topo.hyb[a] == Hybridization::Sp2);
            let pucker = if is_planar || m <= 4 { 0.0 } else { 0.18 };

            for k in 2..m {
                let idx = ring[(start + k) % m];
                if !placed[idx] {
                    let ang = ang_v + delta * ((k - 1) as f64);
                    let z_off = pucker_sign * if k % 2 == 0 { pucker } else { -pucker };
                    let p = center
                        .add(e_x.scale(radius * ang.cos()))
                        .add(e_y.scale(radius * ang.sin()))
                        .add(e_z.scale(z_off));
                    pos[idx] = p;
                    placed[idx] = true;
                }
            }
            return true;
        }
    }
    false
}

fn orthogonal_unit(v: Vec3) -> Vec3 {
    let cand = if v.0.abs() < 0.85 {
        Vec3(1.0, 0.0, 0.0)
    } else {
        Vec3(0.0, 1.0, 0.0)
    };
    v.cross(cand).normalized().unwrap_or(Vec3(0.0, 0.0, 1.0))
}

/// Signed tetrahedral volume `V = (p0 - p1) . ((p2 - p1) x (p3 - p1))`.
///
/// For four substituents `[n0, n1, n2, n3]` in Daylight SMILES order around a tetrahedral
/// center, `V > 0` corresponds to `@` (anticlockwise looking from `n0` toward the center)
/// and `V < 0` corresponds to `@@` (clockwise).
fn chiral_signed_volume(p0: Vec3, p1: Vec3, p2: Vec3, p3: Vec3) -> f64 {
    let a = p0.sub(p1);
    let b = p2.sub(p1);
    let c = p3.sub(p1);
    a.dot(b.cross(c))
}

fn all_chirals_valid(topo: &MolTopology, pos: &[Vec3]) -> bool {
    topo.chiral_centers.iter().all(|cc| {
        let [n0, n1, n2, n3] = cc.nbrs;
        let vol = chiral_signed_volume(pos[n0], pos[n1], pos[n2], pos[n3]);
        cc.target_sign * vol > 0.0
    })
}

fn place_children_around(
    topo: &MolTopology,
    parent: usize,
    children: &[(usize, u8)],
    pos: &mut [Vec3],
    placed: &mut [bool],
) {
    let p_pos = pos[parent];
    let existing_dirs: Vec<Vec3> = topo.adj[parent]
        .iter()
        .filter(|&&(nb, _, _)| placed[nb])
        .filter_map(|&(nb, _, _)| pos[nb].sub(p_pos).normalized())
        .collect();

    let hyb = topo.hyb[parent];

    // Pick a staggered reference plane using a grandparent vector when available.
    let ref_plane_hint: Option<Vec3> = topo.adj[parent]
        .iter()
        .find(|&&(nb, _, _)| placed[nb])
        .and_then(|&(nb, _, _)| {
            topo.adj[nb]
                .iter()
                .find(|&&(gp, _, _)| gp != parent && placed[gp])
                .and_then(|&(gp, _, _)| pos[gp].sub(pos[nb]).normalized())
        });

    if let Some(cc) = topo.chiral_centers.iter().find(|cc| cc.center == parent) {
        // Place tetrahedral substituents respecting exact Daylight `@` / `@@` signed parity,
        // including unplaced explicit H slots that will be populated in the hydrogen pass.
        let mut dir_map: HashMap<usize, Vec3> = HashMap::with_capacity(4);
        for &nb in &cc.nbrs {
            if placed[nb]
                && let Some(d) = pos[nb].sub(p_pos).normalized()
            {
                dir_map.insert(nb, d);
            }
        }
        // Order unplaced neighbors with `children` first (preserving zig-zag preference for
        // the first heavy child), followed by any remaining unplaced neighbors (e.g. implicit H).
        let mut ordered_unplaced: Vec<usize> = Vec::with_capacity(4);
        for &(ch, _) in children {
            if cc.nbrs.contains(&ch) && !dir_map.contains_key(&ch) && !ordered_unplaced.contains(&ch)
            {
                ordered_unplaced.push(ch);
            }
        }
        for &nb in &cc.nbrs {
            if !dir_map.contains_key(&nb) && !ordered_unplaced.contains(&nb) {
                ordered_unplaced.push(nb);
            }
        }

        if !ordered_unplaced.is_empty() && dir_map.len() + ordered_unplaced.len() == 4 {
            let mut slots = if dir_map.len() == 3 {
                let placed_list: Vec<Vec3> = cc
                    .nbrs
                    .iter()
                    .filter_map(|nb| dir_map.get(nb).copied())
                    .collect();
                let sum = placed_list[0].add(placed_list[1]).add(placed_list[2]);
                if sum.norm() < 0.45
                    && let Some(n) = placed_list[1]
                        .sub(placed_list[0])
                        .cross(placed_list[2].sub(placed_list[0]))
                        .normalized()
                {
                    // Nearly planar 3-neighbor ring junction: pick the side matching target parity.
                    let try_dir = |cand: Vec3| {
                        let mut d = [Vec3(0.0, 0.0, 0.0); 4];
                        for (k, &nb) in cc.nbrs.iter().enumerate() {
                            d[k] = dir_map.get(&nb).copied().unwrap_or(cand);
                        }
                        cc.target_sign * chiral_signed_volume(d[0], d[1], d[2], d[3])
                    };
                    if try_dir(n) >= try_dir(n.scale(-1.0)) {
                        vec![n]
                    } else {
                        vec![n.scale(-1.0)]
                    }
                } else {
                    choose_child_directions(Hybridization::Sp3, &existing_dirs, 1, ref_plane_hint)
                }
            } else {
                choose_child_directions(
                    Hybridization::Sp3,
                    &existing_dirs,
                    ordered_unplaced.len(),
                    ref_plane_hint,
                )
            };

            if ordered_unplaced.len() >= 2 && slots.len() == ordered_unplaced.len() {
                let eval_parity = |sl: &[Vec3]| -> f64 {
                    let mut d = [Vec3(0.0, 0.0, 0.0); 4];
                    for (k, &nb) in cc.nbrs.iter().enumerate() {
                        if let Some(&ed) = dir_map.get(&nb) {
                            d[k] = ed;
                        } else if let Some(u_idx) = ordered_unplaced.iter().position(|&x| x == nb) {
                            d[k] = sl[u_idx];
                        }
                    }
                    cc.target_sign * chiral_signed_volume(d[0], d[1], d[2], d[3])
                };
                if eval_parity(&slots) < 0.0 {
                    if slots.len() >= 3 {
                        // Swap slots 1 & 2 so slot 0 remains anti to grandparent for clean zig-zag.
                        slots.swap(1, 2);
                    } else {
                        slots.swap(0, 1);
                    }
                }
            }

            let mut assigned: HashMap<usize, Vec3> = HashMap::with_capacity(ordered_unplaced.len());
            for (&nb, dir) in ordered_unplaced.iter().zip(slots) {
                assigned.insert(nb, dir);
            }
            for &(child, ord) in children {
                let dir = assigned.get(&child).copied().unwrap_or_else(|| {
                    choose_child_directions(hyb, &existing_dirs, 1, ref_plane_hint)[0]
                });
                let r = ideal_bond_length(
                    topo.graph.atoms[parent].atomic_num,
                    topo.graph.atoms[child].atomic_num,
                    ord,
                );
                pos[child] = p_pos.add(dir.scale(r));
                placed[child] = true;
            }
            return;
        }
    }

    let dirs = choose_child_directions(hyb, &existing_dirs, children.len(), ref_plane_hint);

    for ((child, ord), dir) in children.iter().zip(dirs) {
        let r = ideal_bond_length(
            topo.graph.atoms[parent].atomic_num,
            topo.graph.atoms[*child].atomic_num,
            *ord,
        );
        pos[*child] = p_pos.add(dir.scale(r));
        placed[*child] = true;
    }
}

fn choose_child_directions(
    hyb: Hybridization,
    existing: &[Vec3],
    count: usize,
    ref_hint: Option<Vec3>,
) -> Vec<Vec3> {
    if count == 0 {
        return Vec::new();
    }

    // No existing neighbors (seed atom, e.g. CH4, NH3, H2O, CO2):
    if existing.is_empty() {
        return match hyb {
            Hybridization::Sp => {
                let base = [Vec3(1.0, 0.0, 0.0), Vec3(-1.0, 0.0, 0.0)];
                (0..count).map(|k| base[k % 2]).collect()
            }
            Hybridization::Sp2 => (0..count)
                .map(|k| {
                    let a = 2.0 * std::f64::consts::PI * (k as f64) / 3.0;
                    Vec3(a.cos(), a.sin(), 0.0)
                })
                .collect(),
            Hybridization::Sp3 | Hybridization::Hydrogen => {
                let s = 1.0 / 3.0_f64.sqrt();
                let tet = [
                    Vec3(s, s, s),
                    Vec3(s, -s, -s),
                    Vec3(-s, s, -s),
                    Vec3(-s, -s, s),
                ];
                (0..count).map(|k| tet[k % 4]).collect()
            }
        };
    }

    // 1 existing neighbor: construct orthonormal basis around axis = -existing[0].
    if existing.len() == 1 {
        let axis = existing[0].scale(-1.0);
        let e2 = ref_hint
            .and_then(|h| h.sub(axis.scale(h.dot(axis))).normalized())
            .unwrap_or_else(|| orthogonal_unit(axis));
        let e3 = axis.cross(e2);

        return match hyb {
            Hybridization::Sp => vec![axis; count],
            Hybridization::Sp2 => {
                let cos_a = 60.0_f64.to_radians().cos(); // 120 deg from existing -> 60 deg from -existing
                let sin_a = 60.0_f64.to_radians().sin();
                (0..count)
                    .map(|k| {
                        // First child trans (anti) to ref_hint for clean zig-zag chain!
                        let sgn = if k % 2 == 0 { -1.0 } else { 1.0 };
                        axis.scale(cos_a).add(e2.scale(sgn * sin_a))
                    })
                    .collect()
            }
            Hybridization::Sp3 | Hybridization::Hydrogen => {
                // Angle from -existing is (180° - 109.4712°) = 70.5288°.
                let cone = std::f64::consts::PI - TETRAHEDRAL_RAD;
                let cos_c = cone.cos();
                let sin_c = cone.sin();
                // Place first child anti (azimuth pi) to ref_hint so chains start all-trans!
                let phi0 = std::f64::consts::PI;
                (0..count)
                    .map(|k| {
                        let phi = phi0 + (k as f64) * (2.0 * std::f64::consts::PI / 3.0);
                        axis.scale(cos_c)
                            .add(e2.scale(sin_c * phi.cos()))
                            .add(e3.scale(sin_c * phi.sin()))
                    })
                    .collect()
            }
        };
    }

    // 2 existing neighbors: bisector and normal.
    if existing.len() == 2 {
        let sum = existing[0].add(existing[1]);
        let bisector = sum
            .normalized()
            .map(|b| b.scale(-1.0))
            .unwrap_or_else(|| orthogonal_unit(existing[0]));
        let normal = existing[0]
            .cross(existing[1])
            .normalized()
            .unwrap_or_else(|| orthogonal_unit(bisector));

        if hyb == Hybridization::Sp2 || count == 1 {
            return if hyb == Hybridization::Sp2 {
                vec![bisector; count]
            } else {
                // 3rd tetrahedral substituent (e.g. >CH- or >NH): out-of-plane by 54.7356°
                let half_tet = 0.5 * TETRAHEDRAL_RAD;
                vec![bisector
                    .scale(half_tet.cos())
                    .add(normal.scale(half_tet.sin()))]
            };
        }
        // 2 remaining tetrahedral sites (e.g. -CH2- hydrogens):
        let half_tet = 0.5 * TETRAHEDRAL_RAD;
        let c = half_tet.cos();
        let s = half_tet.sin();
        return (0..count)
            .map(|k| {
                let sgn = if k % 2 == 0 { 1.0 } else { -1.0 };
                bisector.scale(c).add(normal.scale(sgn * s))
            })
            .collect();
    }

    // 3+ existing neighbors (e.g. methine H on a tertiary carbon): opposite sum of unit vectors.
    let mut sum = Vec3(0.0, 0.0, 0.0);
    for &d in existing {
        sum = sum.add(d);
    }
    let dir = sum
        .normalized()
        .map(|s| s.scale(-1.0))
        .unwrap_or_else(|| orthogonal_unit(existing[0]));
    vec![dir; count]
}

fn enforce_double_bond_stereo(topo: &MolTopology, pos: &mut [Vec3]) {
    for (bi, b) in topo.graph.bonds.iter().enumerate() {
        if b.order != 2 || topo.in_ring_bond[bi] {
            continue;
        }
        // Look for directional single bonds `/` or `\` attached to `b.u` and `b.v`.
        let dir_u = find_directional_substituent(topo, b.u, b.v);
        let dir_v = find_directional_substituent(topo, b.v, b.u);
        let (Some((sub_u, up_u)), Some((sub_v, up_v))) = (dir_u, dir_v) else {
            continue;
        };
        let target_deg = if up_u == up_v { 0.0 } else { 180.0 };
        if let Some(cur_deg) = dihedral_deg_points(pos[sub_u], pos[b.u], pos[b.v], pos[sub_v]) {
            let delta = (target_deg - cur_deg).to_radians();
            if delta.abs() > 1e-3 {
                let side_v = reachable_without_edge(topo.graph.atoms.len(), &topo.adj, b.v, bi);
                rotate_atoms_around_bond(pos, b.u, b.v, &side_v, delta);
            }
        }
    }
}

/// Returns `(substituent_idx, is_up_from_db_atom)` if a directional `/` or `\` bond is
/// attached to `db_atom` (excluding `other_db_atom`).
fn find_directional_substituent(
    topo: &MolTopology,
    db_atom: usize,
    other_db_atom: usize,
) -> Option<(usize, bool)> {
    for &(nb, _, bi) in &topo.adj[db_atom] {
        if nb == other_db_atom {
            continue;
        }
        let bond = &topo.graph.bonds[bi];
        if bond.dir_from_u == BondDirHint::None {
            continue;
        }
        // `bond.dir_from_u` is recorded from `bond.u` -> `bond.v`.
        // If `db_atom == bond.u`, direction `db_atom -> nb` matches `dir_from_u`.
        // If `db_atom == bond.v`, direction `db_atom -> nb` is reversed!
        let is_up = if bond.u == db_atom {
            bond.dir_from_u == BondDirHint::Up
        } else {
            bond.dir_from_u == BondDirHint::Down
        };
        return Some((nb, is_up));
    }
    None
}

fn rotate_atoms_around_bond(
    pos: &mut [Vec3],
    u: usize,
    v: usize,
    atoms_to_rotate: &[usize],
    angle_rad: f64,
) {
    let origin = pos[u];
    let Some(axis) = pos[v].sub(origin).normalized() else {
        return;
    };
    let cos_a = angle_rad.cos();
    let sin_a = angle_rad.sin();
    for &idx in atoms_to_rotate {
        if idx == u || idx == v {
            continue;
        }
        let r = pos[idx].sub(origin);
        // Rodrigues' rotation formula: r' = r cos a + (axis x r) sin a + axis (axis . r)(1 - cos a)
        let rotated = r
            .scale(cos_a)
            .add(axis.cross(r).scale(sin_a))
            .add(axis.scale(axis.dot(r) * (1.0 - cos_a)));
        pos[idx] = origin.add(rotated);
    }
}

/// Evaluates our analytical stretch + angle + torsion + OOP + soft-core LJ energy (kcal/mol)
/// and accumulates its exact gradient `grad[i] = dE/dx_i`.
fn evaluate_energy_and_grad(topo: &MolTopology, pos: &[Vec3], grad: &mut [Vec3]) -> f64 {
    for g in grad.iter_mut() {
        *g = Vec3(0.0, 0.0, 0.0);
    }
    let mut energy = 0.0_f64;

    // 1. Bond stretch: 0.5 * k_b * (r - r0)^2
    for b in &topo.graph.bonds {
        let r0 = ideal_bond_length(
            topo.graph.atoms[b.u].atomic_num,
            topo.graph.atoms[b.v].atomic_num,
            b.order,
        );
        let k_b = match b.order {
            2 => 600.0,
            3 => 900.0,
            4 => 500.0,
            _ => 300.0,
        };
        let d = pos[b.v].sub(pos[b.u]);
        let r = d.norm().max(1e-6);
        let dr = r - r0;
        energy += 0.5 * k_b * dr * dr;
        let coeff = (k_b * dr) / r;
        let g = d.scale(coeff);
        grad[b.v] = grad[b.v].add(g);
        grad[b.u] = grad[b.u].sub(g);
    }

    // 2. Angle bend (singularity-free cosine harmonic):
    for &(i, j, k, c0, k_c) in &topo.angles {
        let u = pos[i].sub(pos[j]);
        let v = pos[k].sub(pos[j]);
        let lu = u.norm();
        let lv = v.norm();
        if lu < 1e-6 || lv < 1e-6 {
            continue;
        }
        let uh = u.scale(1.0 / lu);
        let vh = v.scale(1.0 / lv);
        let c = uh.dot(vh).clamp(-1.0, 1.0);
        let (de_dc, e_term) = if c0 < -1.5 {
            // Linear angle (theta0 = 180 deg): E = k_c * (1 + cos(theta))
            (k_c, k_c * (1.0 + c))
        } else {
            let dc = c - c0;
            (k_c * dc, 0.5 * k_c * dc * dc)
        };
        energy += e_term;
        let dc_du = vh.sub(uh.scale(c)).scale(1.0 / lu);
        let dc_dv = uh.sub(vh.scale(c)).scale(1.0 / lv);
        let gi = dc_du.scale(de_dc);
        let gk = dc_dv.scale(de_dc);
        grad[i] = grad[i].add(gi);
        grad[k] = grad[k].add(gk);
        grad[j] = grad[j].sub(gi.add(gk));
    }

    // 3. Torsion potential: 0.5 * V * (1 + sign * cos(n * phi))
    for &(i, j, k, l, v_bar, sign, mult) in &topo.torsions {
        let b1 = pos[j].sub(pos[i]);
        let b2 = pos[k].sub(pos[j]);
        let b3 = pos[l].sub(pos[k]);
        let l2 = b2.norm();
        if l2 < 1e-6 {
            continue;
        }
        let n1 = b1.cross(b2);
        let n2 = b2.cross(b3);
        let n1_sq = n1.norm_sq();
        let n2_sq = n2.norm_sq();
        if n1_sq < 1e-10 || n2_sq < 1e-10 {
            continue;
        }
        let inv_n1_n2 = 1.0 / (n1_sq * n2_sq).sqrt();
        let u2 = b2.scale(1.0 / l2);
        let cos_phi = (n1.dot(n2) * inv_n1_n2).clamp(-1.0, 1.0);
        let sin_phi = (u2.dot(n1.cross(n2)) * inv_n1_n2).clamp(-1.0, 1.0);
        let phi = sin_phi.atan2(cos_phi);

        energy += 0.5 * v_bar * (1.0 + sign * (mult * phi).cos());
        let de_dphi = -0.5 * v_bar * sign * mult * (mult * phi).sin();

        let dphi_di = n1.scale(-l2 / n1_sq);
        let dphi_dl = n2.scale(l2 / n2_sq);
        let p1 = b1.dot(b2) / (l2 * l2);
        let p3 = b3.dot(b2) / (l2 * l2);
        let dphi_dj = dphi_di.scale(-(1.0 + p1)).add(dphi_dl.scale(p3));
        let dphi_dk = dphi_di.scale(p1).sub(dphi_dl.scale(1.0 + p3));

        grad[i] = grad[i].add(dphi_di.scale(de_dphi));
        grad[j] = grad[j].add(dphi_dj.scale(de_dphi));
        grad[k] = grad[k].add(dphi_dk.scale(de_dphi));
        grad[l] = grad[l].add(dphi_dl.scale(de_dphi));
    }

    // 4. Out-of-plane planarity for 3-coordinate sp2 centers:
    //    E = 0.5 * k_oop * ((u x v) . w / (|u||v||w|))^2
    const K_OOP: f64 = 25.0;
    for &(c, a, b, d) in &topo.oops {
        let u = pos[a].sub(pos[c]);
        let v = pos[b].sub(pos[c]);
        let w = pos[d].sub(pos[c]);
        let lu = u.norm();
        let lv = v.norm();
        let lw = w.norm();
        if lu < 1e-6 || lv < 1e-6 || lw < 1e-6 {
            continue;
        }
        let uh = u.scale(1.0 / lu);
        let vh = v.scale(1.0 / lv);
        let wh = w.scale(1.0 / lw);
        let vol = uh.cross(vh).dot(wh);
        energy += 0.5 * K_OOP * vol * vol;
        let de_dvol = K_OOP * vol;

        // d(vol)/du = (vh x wh - vol * uh) / lu, etc.
        let gu = vh.cross(wh).sub(uh.scale(vol)).scale(de_dvol / lu);
        let gv = wh.cross(uh).sub(vh.scale(vol)).scale(de_dvol / lv);
        let gw = uh.cross(vh).sub(wh.scale(vol)).scale(de_dvol / lw);
        grad[a] = grad[a].add(gu);
        grad[b] = grad[b].add(gv);
        grad[d] = grad[d].add(gw);
        grad[c] = grad[c].sub(gu.add(gv).add(gw));
    }

    // 5. Soft-core Lennard-Jones 12-6 steric & dispersion non-bonded interactions:
    const SOFT_CORE_SQ: f64 = 0.04;
    for &(i, j, r_vdw_sq, eps, scale) in &topo.nonbonded_pairs {
        let d = pos[j].sub(pos[i]);
        let r2 = d.norm_sq();
        // Cut off beyond 3.0 * r_vdw (9 * r_vdw_sq) for speed on larger molecules.
        if r2 > 9.0 * r_vdw_sq {
            continue;
        }
        let r_eff2 = r2 + SOFT_CORE_SQ;
        let s = (r_vdw_sq / r_eff2).min(4.0);
        let s3 = s * s * s;
        let s6 = s3 * s3;
        let pre = scale * eps;
        // Shift energy by LJ value at cutoff (s_cut = 1/9 -> negligible ~ -2.7e-3)
        energy += pre * (s6 - 2.0 * s3);
        let factor = -12.0 * pre * (s6 - s3) / r_eff2;
        let g = d.scale(factor);
        grad[j] = grad[j].add(g);
        grad[i] = grad[i].sub(g);
    }

    // 6. Signed tetrahedral chiral-volume flat-bottom penalty so minimization never
    //    flattens or inverts `@` / `@@` stereocenters.
    const K_CHIRAL: f64 = 25.0;
    for cc in &topo.chiral_centers {
        let [n0, n1, n2, n3] = cc.nbrs;
        let a = pos[n0].sub(pos[n1]);
        let b = pos[n2].sub(pos[n1]);
        let c = pos[n3].sub(pos[n1]);
        let bxc = b.cross(c);
        let vol = a.dot(bxc);
        let signed_vol = cc.target_sign * vol;
        if signed_vol < cc.min_vol {
            let diff = cc.min_vol - signed_vol;
            energy += 0.5 * K_CHIRAL * diff * diff;
            let de_dvol = -K_CHIRAL * diff * cc.target_sign;
            let g0 = bxc.scale(de_dvol);
            let g2 = c.cross(a).scale(de_dvol);
            let g3 = a.cross(b).scale(de_dvol);
            grad[n0] = grad[n0].add(g0);
            grad[n2] = grad[n2].add(g2);
            grad[n3] = grad[n3].add(g3);
            grad[n1] = grad[n1].sub(g0.add(g2).add(g3));
        }
    }

    energy
}

/// Adaptive steepest-descent geometry optimizer with per-atom step clamping & backtracking.
fn minimize_geometry(topo: &MolTopology, pos: &mut [Vec3], max_iters: usize) -> f64 {
    let n = pos.len();
    if n <= 1 {
        return 0.0;
    }
    let mut grad = vec![Vec3(0.0, 0.0, 0.0); n];
    let mut trial = pos.to_vec();
    let mut energy = evaluate_energy_and_grad(topo, pos, &mut grad);
    let mut step_size = 0.004_f64;

    for _ in 0..max_iters {
        let max_g = grad.iter().map(|g| g.norm()).fold(0.0_f64, f64::max);
        if max_g < 1e-3 || !max_g.is_finite() {
            break;
        }

        // Clamp maximum single-atom displacement to 0.08 Å per iteration for stability.
        let max_disp = 0.08_f64;
        let eff_step = if step_size * max_g > max_disp {
            max_disp / max_g
        } else {
            step_size
        };

        for k in 0..n {
            trial[k] = pos[k].sub(grad[k].scale(eff_step));
        }

        let mut next_grad = vec![Vec3(0.0, 0.0, 0.0); n];
        let next_energy = evaluate_energy_and_grad(topo, &trial, &mut next_grad);

        if next_energy.is_finite() && next_energy <= energy + 1e-9 {
            pos.copy_from_slice(&trial);
            grad = next_grad;
            let improvement = energy - next_energy;
            energy = next_energy;
            step_size = (step_size * 1.18).min(0.05);
            if improvement < 1e-6 && max_g < 0.05 {
                break;
            }
        } else {
            step_size *= 0.45;
            if step_size < 1e-8 {
                break;
            }
        }
    }

    energy
}

/// Largest eigenvalue of a real 4×4 symmetric matrix via cyclic Jacobi rotations.
fn max_eigenvalue_sym4(mut m: [[f64; 4]; 4]) -> f64 {
    for _ in 0..50 {
        let mut p = 0usize;
        let mut q = 1usize;
        let mut max_off = 0.0_f64;
        for (i, row) in m.iter().enumerate() {
            for (j, &val) in row.iter().enumerate().skip(i + 1) {
                let av = val.abs();
                if av > max_off {
                    max_off = av;
                    p = i;
                    q = j;
                }
            }
        }
        if max_off < 1e-13 {
            break;
        }
        let app = m[p][p];
        let aqq = m[q][q];
        let apq = m[p][q];
        let tau = (aqq - app) / (2.0 * apq);
        let t = if tau >= 0.0 {
            1.0 / (tau + (1.0 + tau * tau).sqrt())
        } else {
            -1.0 / (-tau + (1.0 + tau * tau).sqrt())
        };
        let c = 1.0 / (1.0 + t * t).sqrt();
        let s = t * c;

        m[p][p] = app - t * apq;
        m[q][q] = aqq + t * apq;
        m[p][q] = 0.0;
        m[q][p] = 0.0;
        for r in 0..4 {
            if r != p && r != q {
                let arp = m[r][p];
                let arq = m[r][q];
                let nrp = c * arp - s * arq;
                let nrq = s * arp + c * arq;
                m[r][p] = nrp;
                m[p][r] = nrp;
                m[r][q] = nrq;
                m[q][r] = nrq;
            }
        }
    }
    m[0][0].max(m[1][1]).max(m[2][2]).max(m[3][3])
}

/// Exact proper-rotation (`det(R) = +1`, `SO(3)`) Kabsch RMSD (Å) via Horn's (1987)
/// unit-quaternion eigensystem.
///
/// Unlike distance-matrix RMSD, improper reflections (`det(R) = -1`) are forbidden, so
/// enantiomeric conformers such as `+gauche` and `-gauche` *n*-butane remain distinct and
/// preserve their true `2:1` statistical degeneracy.
fn kabsch_rmsd_proper(a: &[Vec3], b: &[Vec3], count: usize) -> f64 {
    if count < 2 {
        return 0.0;
    }
    let inv_n = 1.0 / (count as f64);
    let mut ca = Vec3(0.0, 0.0, 0.0);
    let mut cb = Vec3(0.0, 0.0, 0.0);
    for i in 0..count {
        ca = ca.add(a[i]);
        cb = cb.add(b[i]);
    }
    ca = ca.scale(inv_n);
    cb = cb.scale(inv_n);

    let mut sxx = 0.0_f64;
    let mut sxy = 0.0_f64;
    let mut sxz = 0.0_f64;
    let mut syx = 0.0_f64;
    let mut syy = 0.0_f64;
    let mut syz = 0.0_f64;
    let mut szx = 0.0_f64;
    let mut szy = 0.0_f64;
    let mut szz = 0.0_f64;
    let mut norm_sq_sum = 0.0_f64;

    for i in 0..count {
        let p = a[i].sub(ca);
        let q = b[i].sub(cb);
        norm_sq_sum += p.norm_sq() + q.norm_sq();
        sxx += p.0 * q.0;
        sxy += p.0 * q.1;
        sxz += p.0 * q.2;
        syx += p.1 * q.0;
        syy += p.1 * q.1;
        syz += p.1 * q.2;
        szx += p.2 * q.0;
        szy += p.2 * q.1;
        szz += p.2 * q.2;
    }

    let n_mat = [
        [sxx + syy + szz, syz - szy, szx - sxz, sxy - syx],
        [syz - szy, sxx - syy - szz, sxy + syx, szx + sxz],
        [szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy],
        [sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz],
    ];
    let lambda_max = max_eigenvalue_sym4(n_mat);
    let msd = ((norm_sq_sum - 2.0 * lambda_max) * inv_n).max(0.0);
    msd.sqrt()
}

/// Collects atoms in exocyclic subtrees attached to `root` without traversing any ring bond.
fn exocyclic_atoms_of(topo: &MolTopology, root: usize) -> Vec<usize> {
    let n = topo.graph.atoms.len();
    let mut visited = vec![false; n];
    let mut out = Vec::new();
    let mut q = VecDeque::new();
    visited[root] = true;
    for &(nb, _, bi) in &topo.adj[root] {
        if !topo.in_ring_bond[bi] && !visited[nb] {
            visited[nb] = true;
            q.push_back(nb);
        }
    }
    while let Some(u) = q.pop_front() {
        out.push(u);
        for &(v, _, bi) in &topo.adj[u] {
            if !topo.in_ring_bond[bi] && !visited[v] {
                visited[v] = true;
                q.push_back(v);
            }
        }
    }
    out
}

/// Pure-Rust deterministic torsion-aware conformer ensemble generator.
///
/// Used automatically as fallback when `libchem_rdkit` is unavailable or lacks the
/// additive `chem_bridge_embed_conformers_json` symbol, and callable directly in pure-Rust
/// environments.
pub fn generate_conformer_ensemble_pure_rust(
    smiles: &str,
    max_confs: usize,
    seed: u32,
) -> Result<ConformerEnsemble, BridgeError> {
    if smiles.trim().is_empty() {
        return Err(BridgeError::InvalidInput("empty SMILES".into()));
    }
    if max_confs == 0 {
        return Err(BridgeError::InvalidInput(
            "max_confs must be at least 1".into(),
        ));
    }

    let graph = parse_smiles_pure_rust(smiles.trim())?;
    let topo = build_topology(graph);
    let base_coords = build_initial_coords_with_pucker(&topo, 1.0);
    let has_sp3_ring = topo
        .small_rings
        .iter()
        .any(|r| r.len() >= 5 && r.iter().any(|&a| topo.hyb[a] == Hybridization::Sp3));
    let flipped_coords = has_sp3_ring.then(|| build_initial_coords_with_pucker(&topo, -1.0));
    let clamped_max = max_confs.min(64);

    let has_flexibility = !topo.rotatable_bonds.is_empty() || has_sp3_ring;

    let num_candidates = if !has_flexibility {
        1
    } else if clamped_max == 1 {
        if has_sp3_ring && !topo.chiral_centers.is_empty() {
            2
        } else {
            1
        }
    } else {
        (clamped_max * 3).clamp(6, 36)
    };

    let mut rng = SplitMix64::new(u64::from(seed).wrapping_mul(0x517C_C1B7_2722_0A95) ^ 0xA5A5_5A5A);
    let mut candidates: Vec<(f64, Vec<Vec3>)> = Vec::with_capacity(num_candidates);
    let mut fallback_c0: Option<(f64, Vec<Vec3>)> = None;

    for c_idx in 0..num_candidates {
        let mut coords = if let Some(ref fl) = flipped_coords
            && c_idx % 2 == 1
        {
            fl.clone()
        } else {
            base_coords.clone()
        };

        // Keep c_idx == 0 (primary chair/all-trans) and, when sp3 rings exist, c_idx == 1
        // (inverted chair) unperturbed so both clean chair conformers are always minimized.
        let should_perturb = c_idx > 0 && !(has_sp3_ring && c_idx == 1);
        if should_perturb {
            // Sample rotatable torsions across chemically preferred wells.
            for (rb_idx, (u, v, rotating, is_sp3_sp3)) in topo.rotatable_bonds.iter().enumerate() {
                let target_deg = if *is_sp3_sp3 {
                    if rb_idx == 0 && c_idx == 1 {
                        60.0
                    } else if rb_idx == 0 && c_idx == 2 {
                        -60.0
                    } else {
                        let wells = [180.0_f64, 60.0, -60.0];
                        let pick = wells[(rng.next_u64() as usize) % wells.len()];
                        pick + rng.uniform(-10.0, 10.0)
                    }
                } else {
                    let wells = [0.0_f64, 180.0, 60.0, -60.0, 120.0, -120.0];
                    let pick = wells[(rng.next_u64() as usize) % wells.len()];
                    pick + rng.uniform(-10.0, 10.0)
                };

                // Find canonical neighbor on each side to measure current torsion angle.
                let a_opt = topo.adj[*u]
                    .iter()
                    .filter(|&&(nb, _, _)| nb != *v)
                    .max_by_key(|&&(nb, _, _)| topo.graph.atoms[nb].atomic_num)
                    .map(|&(nb, _, _)| nb);
                let b_opt = topo.adj[*v]
                    .iter()
                    .filter(|&&(nb, _, _)| nb != *u)
                    .max_by_key(|&&(nb, _, _)| topo.graph.atoms[nb].atomic_num)
                    .map(|&(nb, _, _)| nb);

                if let (Some(a), Some(b)) = (a_opt, b_opt)
                    && let Some(cur_deg) =
                        dihedral_deg_points(coords[a], coords[*u], coords[*v], coords[b])
                {
                    let delta = (target_deg - cur_deg).to_radians();
                    rotate_atoms_around_bond(&mut coords, *u, *v, rotating, delta);
                }
            }

            // Perturb saturated rings (e.g. twist-boat / envelope excursions) without
            // shearing chiral substituents across their stereocenters.
            for ring in &topo.small_rings {
                if ring.len() >= 5 && ring.iter().any(|&a| topo.hyb[a] == Hybridization::Sp3) {
                    let flip = if c_idx % 4 >= 2 { -1.0 } else { 1.0 };
                    for (k, &a) in ring.iter().enumerate() {
                        let dz = flip * if k % 2 == 0 { 0.25 } else { -0.25 }
                            + rng.uniform(-0.08, 0.08);
                        let delta = Vec3(
                            rng.uniform(-0.05, 0.05),
                            rng.uniform(-0.05, 0.05),
                            dz,
                        );
                        coords[a] = coords[a].add(delta);
                        for exo in exocyclic_atoms_of(&topo, a) {
                            coords[exo] = coords[exo].add(delta);
                        }
                    }
                }
            }
        }

        let energy = minimize_geometry(&topo, &mut coords, 200);
        if energy.is_finite() && coords.iter().all(|p| p.is_finite()) {
            if all_chirals_valid(&topo, &coords) {
                candidates.push((energy, coords));
            } else if topo.chiral_centers.len() == 1 {
                // Mirror-invert single-stereocenter candidate and re-minimize to recover the
                // requested enantiomer instead of emitting the wrong stereoisomer.
                let mut mirrored = coords.clone();
                for p in &mut mirrored {
                    p.2 = -p.2;
                }
                let mirrored_energy = minimize_geometry(&topo, &mut mirrored, 200);
                if mirrored_energy.is_finite()
                    && mirrored.iter().all(|p| p.is_finite())
                    && all_chirals_valid(&topo, &mirrored)
                {
                    candidates.push((mirrored_energy, mirrored));
                }
            } else if topo.chiral_centers.is_empty() && c_idx == 0 {
                fallback_c0 = Some((energy, coords));
            }
        }
    }

    if candidates.is_empty()
        && topo.chiral_centers.is_empty()
        && let Some(c0) = fallback_c0
    {
        candidates.push(c0);
    }

    if candidates.is_empty() {
        return Err(BridgeError::Native {
            code: if topo.chiral_centers.is_empty() {
                StatusCode::Internal
            } else {
                StatusCode::Chemistry
            },
            message: if topo.chiral_centers.is_empty() {
                "pure-Rust conformer generator produced no finite conformers".into()
            } else {
                "pure-Rust conformer generator could not satisfy requested stereochemistry".into()
            },
        });
    }

    // Sort by ascending energy before greedy RMSD pruning so global minimum is always retained.
    candidates.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));

    let rmsd_count = if topo.graph.n_heavy >= 3 {
        topo.graph.n_heavy
    } else {
        topo.graph.atoms.len()
    };
    let rmsd_thresh = 0.15_f64;

    let mut kept: Vec<(f64, Vec<Vec3>)> = Vec::with_capacity(clamped_max);
    for (energy, coords) in candidates {
        let is_duplicate = kept
            .iter()
            .any(|(_, prev)| kabsch_rmsd_proper(&coords, prev, rmsd_count) < rmsd_thresh);
        if !is_duplicate {
            kept.push((energy, coords));
            if kept.len() >= clamped_max {
                break;
            }
        }
    }

    let energies: Vec<f64> = kept.iter().map(|(e, _)| *e).collect();
    let min_e = energies[0];
    let weights = boltzmann_weights_at_temperature(&energies, ROOM_TEMPERATURE_K);

    let bonds: Vec<Bond3DEdge> = topo
        .graph
        .bonds
        .iter()
        .map(|b| Bond3DEdge {
            begin_idx: b.u,
            end_idx: b.v,
            order: b.order,
        })
        .collect();

    let conformers: Vec<Conformer3DEntry> = kept
        .into_iter()
        .zip(weights)
        .map(|((energy_kcal, coords), boltzmann_weight)| {
            let atoms = topo
                .graph
                .atoms
                .iter()
                .enumerate()
                .map(|(index, a)| {
                    let p = coords[index];
                    Atom3DCoord {
                        index,
                        atomic_num: a.atomic_num,
                        symbol: a.symbol.clone(),
                        x: p.0,
                        y: p.1,
                        z: p.2,
                    }
                })
                .collect();
            Conformer3DEntry {
                energy_kcal,
                rel_energy_kcal: (energy_kcal - min_e).max(0.0),
                boltzmann_weight,
                force_field: "pure_rust_mm".to_owned(),
                atoms,
                bonds: bonds.clone(),
            }
        })
        .collect();

    Ok(ConformerEnsemble {
        smiles: smiles.to_owned(),
        method: METHOD_PURE_RUST_FALLBACK.to_owned(),
        temperature_k: ROOM_TEMPERATURE_K,
        conformers,
    })
}

#[cfg(test)]
mod unit_tests {
    use super::*;

    #[test]
    fn analytical_gradient_matches_finite_difference() {
        let graph = parse_smiles_pure_rust("CCCC").unwrap();
        let topo = build_topology(graph);
        let mut pos = build_initial_coords_with_pucker(&topo, 1.0);
        // Perturb slightly so every energy term has non-zero gradient.
        for (idx, p) in pos.iter_mut().enumerate() {
            p.0 += 0.03 * ((idx as f64) * 1.7).sin();
            p.1 += 0.03 * ((idx as f64) * 2.3).cos();
            p.2 += 0.03 * ((idx as f64) * 3.1).sin();
        }
        let mut grad = vec![Vec3(0.0, 0.0, 0.0); pos.len()];
        let _ = evaluate_energy_and_grad(&topo, &pos, &mut grad);

        let eps = 1e-6;
        let mut dummy = vec![Vec3(0.0, 0.0, 0.0); pos.len()];
        for idx in 0..pos.len() {
            for axis in 0..3 {
                let mut plus = pos.clone();
                let mut minus = pos.clone();
                match axis {
                    0 => {
                        plus[idx].0 += eps;
                        minus[idx].0 -= eps;
                    }
                    1 => {
                        plus[idx].1 += eps;
                        minus[idx].1 -= eps;
                    }
                    _ => {
                        plus[idx].2 += eps;
                        minus[idx].2 -= eps;
                    }
                }
                let e_plus = evaluate_energy_and_grad(&topo, &plus, &mut dummy);
                let e_minus = evaluate_energy_and_grad(&topo, &minus, &mut dummy);
                let fd = (e_plus - e_minus) / (2.0 * eps);
                let an = match axis {
                    0 => grad[idx].0,
                    1 => grad[idx].1,
                    _ => grad[idx].2,
                };
                assert!(
                    (fd - an).abs() < 1e-3 * (1.0 + fd.abs()),
                    "atom {idx} axis {axis}: fd={fd} vs analytical={an}"
                );
            }
        }
    }

    #[test]
    fn analytical_chiral_volume_gradient_matches_finite_difference() {
        let graph = parse_smiles_pure_rust("F[C@H](Cl)Br").unwrap();
        let topo = build_topology(graph);
        assert_eq!(topo.chiral_centers.len(), 1);
        let mut pos = build_initial_coords_with_pucker(&topo, 1.0);
        // Compress the chiral center slightly toward planar so the chiral-volume penalty is active.
        let center = pos[1];
        for p in &mut pos {
            p.2 = center.2 + (p.2 - center.2) * 0.45;
        }
        let mut grad = vec![Vec3(0.0, 0.0, 0.0); pos.len()];
        let _ = evaluate_energy_and_grad(&topo, &pos, &mut grad);

        let eps = 1e-6;
        let mut dummy = vec![Vec3(0.0, 0.0, 0.0); pos.len()];
        for idx in 0..pos.len() {
            for axis in 0..3 {
                let mut plus = pos.clone();
                let mut minus = pos.clone();
                match axis {
                    0 => {
                        plus[idx].0 += eps;
                        minus[idx].0 -= eps;
                    }
                    1 => {
                        plus[idx].1 += eps;
                        minus[idx].1 -= eps;
                    }
                    _ => {
                        plus[idx].2 += eps;
                        minus[idx].2 -= eps;
                    }
                }
                let e_plus = evaluate_energy_and_grad(&topo, &plus, &mut dummy);
                let e_minus = evaluate_energy_and_grad(&topo, &minus, &mut dummy);
                let fd = (e_plus - e_minus) / (2.0 * eps);
                let an = match axis {
                    0 => grad[idx].0,
                    1 => grad[idx].1,
                    _ => grad[idx].2,
                };
                assert!(
                    (fd - an).abs() < 1e-3 * (1.0 + fd.abs()),
                    "chiral atom {idx} axis {axis}: fd={fd} vs analytical={an}"
                );
            }
        }
    }

    #[test]
    fn kabsch_rmsd_proper_distinguishes_reflections_from_rotations() {
        // Asymmetric chiral 4-point cloud (like +gauche butane carbon backbone).
        let pts = [
            Vec3(0.6225, -0.719, -1.322),
            Vec3(-0.6225, 0.0, -0.770),
            Vec3(-0.6225, 0.0, 0.770),
            Vec3(0.6225, 0.719, 1.322),
        ];
        // Proper rotation (90 deg around z + translation): RMSD must be ~0.
        let rotated: Vec<Vec3> = pts
            .iter()
            .map(|p| Vec3(-p.1 + 3.0, p.0 - 2.0, p.2 + 5.0))
            .collect();
        let rmsd_rot = kabsch_rmsd_proper(&pts, &rotated, pts.len());
        assert!(rmsd_rot < 1e-9, "proper rotation RMSD = {rmsd_rot}");

        // Mirror reflection (y -> -y, turning +gauche into -gauche): RMSD must be > 0.4 Å.
        let reflected: Vec<Vec3> = pts.iter().map(|p| Vec3(p.0, -p.1, p.2)).collect();
        let rmsd_ref = kabsch_rmsd_proper(&pts, &reflected, pts.len());
        assert!(
            rmsd_ref > 0.40,
            "mirror reflection (+gauche vs -gauche) must not collapse: RMSD = {rmsd_ref}"
        );
    }

    #[test]
    fn parse_bracket_atom_rejects_non_ascii_without_panicking() {
        for bad in ["é", "α", "−", "C@−", "13C@é", "C@THé", "C@ALé"] {
            assert!(
                matches!(parse_bracket_atom(bad), Err(BridgeError::InvalidInput(_))),
                "expected InvalidInput for bracket atom [{bad}]"
            );
        }
    }

    #[test]
    fn quaternary_ammonium_on_aryl_carbon_stays_sp3_and_chiral() {
        // 4-coordinate [N@+] bonded to an aromatic carbon must stay Sp3 (not conjugated Sp2)
        // and register a tetrahedral chiral center.
        let graph = parse_smiles_pure_rust("c1ccccc1[N@+](C)(CC)CCC").unwrap();
        let topo = build_topology(graph);
        let n_idx = topo
            .graph
            .atoms
            .iter()
            .position(|a| a.atomic_num == 7)
            .expect("quaternary nitrogen");
        assert_eq!(topo.hyb[n_idx], Hybridization::Sp3);
        assert_eq!(topo.chiral_centers.len(), 1);
        assert_eq!(topo.chiral_centers[0].center, n_idx);

        // Neutral aniline nitrogen (3-coordinate) bonded to aromatic carbon still conjugates to Sp2.
        let aniline = build_topology(parse_smiles_pure_rust("c1ccccc1N").unwrap());
        let an_n = aniline
            .graph
            .atoms
            .iter()
            .position(|a| a.atomic_num == 7)
            .expect("aniline nitrogen");
        assert_eq!(aniline.hyb[an_n], Hybridization::Sp2);
    }
}

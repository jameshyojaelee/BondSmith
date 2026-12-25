//! Exact first-principles NMR spin-Hamiltonian simulator, graphical J-tree builder,
//! and bounded interactive Levenberg-Marquardt spin-system fitter (100% pure Rust, zero `unsafe`).
//!
//! Solves $\hat{H} = \sum_i \nu_i \hat{I}_{iz} + \sum_{i < j} J_{ij} \hat{\mathbf{I}}_i \cdot \hat{\mathbf{I}}_j$
//! using exact $SU(2)$ composite-spin symmetry reduction (`-CH2-`, `-CH3`, `-CF3`), per-isotope
//! $M_z$ block-diagonalization with exact secular heteronuclear truncation ($|\Delta\nu| \gg |J|$),
//! a pure-Rust symmetric cyclic Jacobi eigensolver, and a bounded LM fitter capped at `<= 6`
//! effective spin blocks ([`MAX_INTERACTIVE_FIT_BLOCKS`]) for `< 16 ms` 60 fps responsiveness.

use std::collections::HashMap;

use serde::{Deserialize, Serialize};

use crate::error::NmrDspError;
use crate::reference::{IUPAC_XI_1H, IUPAC_XI_13C, IUPAC_XI_15N, IUPAC_XI_19F, IUPAC_XI_31P};

/// Maximum spin blocks allowed in forward simulation.
pub const MAX_FORWARD_SIM_BLOCKS: usize = 8;
/// Maximum total spin-1/2 nuclei across composite blocks in forward simulation.
pub const MAX_FORWARD_SIM_NUCLEI: usize = 12;
/// Strict cap on effective spin blocks for interactive iterative fitting (`< 16 ms` budget).
pub const MAX_INTERACTIVE_FIT_BLOCKS: usize = 6;

fn inv_param(param: &'static str, reason: impl Into<String>) -> NmrDspError {
    NmrDspError::InvalidParameter { param, reason: reason.into() }
}

/// Supported spin-1/2 NMR-active isotopes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum SpinIsotope {
    #[serde(rename = "1H")] H1,
    #[serde(rename = "19F")] F19,
    #[serde(rename = "31P")] P31,
    #[serde(rename = "13C")] C13,
    #[serde(rename = "15N")] N15,
}

impl SpinIsotope {
    /// Compact array index in `0..5` for per-isotope $M_z$ conservation keys.
    #[must_use]
    pub const fn index(self) -> usize {
        match self { Self::H1 => 0, Self::F19 => 1, Self::P31 => 2, Self::C13 => 3, Self::N15 => 4 }
    }

    /// IUPAC 2001 `Xi` frequency ratio (%) relative to `1H`.
    #[must_use]
    pub const fn xi_ratio(self) -> f64 {
        match self {
            Self::H1 => IUPAC_XI_1H,
            Self::F19 => IUPAC_XI_19F,
            Self::P31 => IUPAC_XI_31P,
            Self::C13 => IUPAC_XI_13C,
            Self::N15 => IUPAC_XI_15N,
        }
    }

    /// Observe frequency (MHz) for `self` given reference observe isotope and frequency.
    #[must_use]
    pub fn spectrometer_mhz(self, observe: Self, observe_sf_mhz: f64) -> f64 {
        if self == observe { observe_sf_mhz } else { observe_sf_mhz * (self.xi_ratio() / observe.xi_ratio()) }
    }
}

/// A single spin-1/2 nucleus or magnetically equivalent composite group (`-CH2-`, `-CH3`, `-CF3`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SpinGroup {
    pub label: String,
    pub isotope: SpinIsotope,
    pub shift_ppm: f64,
    /// Number of magnetically equivalent spin-1/2 nuclei (`1..=6`).
    pub multiplicity: usize,
}

impl SpinGroup {
    /// Create a single spin-1/2 group (`multiplicity = 1`).
    #[must_use]
    pub fn single(label: impl Into<String>, isotope: SpinIsotope, shift_ppm: f64) -> Self {
        Self { label: label.into(), isotope, shift_ppm, multiplicity: 1 }
    }

    /// Create a magnetically equivalent composite spin group (e.g. `-CH2-`, `-CH3`, `-CF3`).
    #[must_use]
    pub fn composite(label: impl Into<String>, isotope: SpinIsotope, shift_ppm: f64, multiplicity: usize) -> Self {
        Self { label: label.into(), isotope, shift_ppm, multiplicity }
    }
}

/// Scalar spin-spin coupling $J_{ij}$ (Hz) between spin groups `i` and `j`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct SpinCoupling {
    pub i: usize,
    pub j: usize,
    pub j_hz: f64,
}

impl SpinCoupling {
    /// Construct a scalar coupling between spin groups `i` and `j`.
    #[must_use]
    pub const fn new(i: usize, j: usize, j_hz: f64) -> Self {
        Self { i, j, j_hz }
    }
}

/// Complete high-field NMR spin-system specification.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SpinSystem {
    pub observe: SpinIsotope,
    pub sf_mhz: f64,
    pub spins: Vec<SpinGroup>,
    pub couplings: Vec<SpinCoupling>,
    pub fwhm_hz: f64,
}

impl SpinSystem {
    /// Number of effective spin blocks (`spins.len()`).
    #[must_use]
    pub fn effective_spin_blocks(&self) -> usize { self.spins.len() }

    /// Total number of underlying spin-1/2 nuclei across all composite blocks.
    #[must_use]
    pub fn total_spin_half_nuclei(&self) -> usize { self.spins.iter().map(|s| s.multiplicity).sum() }

    /// Exact composite-spin irreducible representation list `(two_i_tuple, degeneracy_weight)`.
    #[must_use]
    pub fn composite_symmetry_subblocks(&self) -> Vec<(Vec<u8>, usize)> {
        let mut acc: Vec<(Vec<u8>, usize)> = vec![(Vec::with_capacity(self.spins.len()), 1)];
        for group in &self.spins {
            let irreps = composite_spin_irreps(group.multiplicity);
            let mut next = Vec::with_capacity(acc.len() * irreps.len());
            for (prefix, w) in &acc {
                for &(two_i, deg) in &irreps {
                    let mut v = prefix.clone();
                    v.push(two_i);
                    next.push((v, w * deg));
                }
            }
            acc = next;
        }
        acc
    }

    fn validate(&self, enforce_interactive_fit_limit: bool) -> Result<(), NmrDspError> {
        if self.spins.is_empty() {
            return Err(NmrDspError::EmptyInput { what: "spins" });
        }
        if !self.sf_mhz.is_finite() || self.sf_mhz <= 0.0 {
            return Err(inv_param("sf_mhz", "spectrometer frequency must be finite and positive"));
        }
        if !self.fwhm_hz.is_finite() || self.fwhm_hz <= 0.0 {
            return Err(inv_param("fwhm_hz", "Lorentzian fwhm_hz must be finite and positive"));
        }
        let n_blocks = self.effective_spin_blocks();
        if enforce_interactive_fit_limit && n_blocks > MAX_INTERACTIVE_FIT_BLOCKS {
            return Err(inv_param(
                "spins",
                format!(
                    "interactive spin fitting is capped at <= {MAX_INTERACTIVE_FIT_BLOCKS} effective spin blocks \
                     (received {n_blocks}) to guarantee the <16 ms 60 fps frame budget; \
                     use forward-sim mode (`simulate_spin_system`) for 7-8 block systems"
                ),
            ));
        }
        if n_blocks > MAX_FORWARD_SIM_BLOCKS {
            return Err(inv_param("spins", format!("spin system has {n_blocks} blocks, exceeding forward-sim limit of {MAX_FORWARD_SIM_BLOCKS}")));
        }
        let (mut total_nuclei, mut has_observed) = (0usize, false);
        for (idx, s) in self.spins.iter().enumerate() {
            if s.multiplicity == 0 || s.multiplicity > 6 {
                return Err(inv_param("multiplicity", format!("spin {idx} multiplicity {} not in 1..=6", s.multiplicity)));
            }
            if !s.shift_ppm.is_finite() {
                return Err(inv_param("shift_ppm", format!("spin {idx} has non-finite chemical shift")));
            }
            has_observed |= s.isotope == self.observe;
            total_nuclei += s.multiplicity;
        }
        if !has_observed {
            return Err(inv_param("observe", "no spin group matches the observed isotope"));
        }
        if total_nuclei > MAX_FORWARD_SIM_NUCLEI {
            return Err(inv_param("spins", format!("total spin-1/2 count {total_nuclei} exceeds {MAX_FORWARD_SIM_NUCLEI}")));
        }
        for c in &self.couplings {
            if c.i >= n_blocks || c.j >= n_blocks || c.i == c.j || !c.j_hz.is_finite() {
                return Err(inv_param("couplings", format!("invalid coupling ({}, {}, {})", c.i, c.j, c.j_hz)));
            }
        }
        Ok(())
    }
}

/// A single simulated NMR spectral transition line.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SpinTransition {
    pub freq_hz: f64,
    pub ppm: f64,
    /// Normalized integrated line intensity (total sum equals observed spin count).
    pub intensity: f64,
}

/// Hierarchical J-splitting tree node for 60 fps interactive multiplet UI rendering.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct JTreeNode {
    pub label: String,
    pub freq_hz: f64,
    pub ppm: f64,
    pub relative_intensity: f64,
    pub coupling_hz: Option<f64>,
    pub partner_label: Option<String>,
    pub depth: usize,
    pub children: Vec<JTreeNode>,
}

/// Output of exact forward spin-Hamiltonian simulation.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SpinSimResult {
    pub transitions: Vec<SpinTransition>,
    pub spectrum: Vec<f64>,
    pub freq_hz: Vec<f64>,
    pub ppm_axis: Vec<f64>,
    pub j_trees: Vec<JTreeNode>,
    pub symmetry_subblock_count: usize,
    pub max_matrix_dim: usize,
    pub secular_heteronuclear_couplings: usize,
}

/// Configuration for bounded Levenberg-Marquardt interactive spin-system fitting.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SpinFitConfig {
    pub max_iterations: usize,
    pub fit_fwhm: bool,
    pub shift_bound_hz: f64,
    pub j_bound_hz: f64,
    pub fwhm_bounds_hz: (f64, f64),
    pub shift_ties: Vec<(usize, usize)>,
    pub coupling_ties: Vec<(usize, usize)>,
    pub tie_identical_initial_params: bool,
    pub enable_coarse_stage: bool,
}

impl Default for SpinFitConfig {
    fn default() -> Self {
        Self {
            max_iterations: 40,
            fit_fwhm: true,
            shift_bound_hz: 15.0,
            j_bound_hz: 10.0,
            fwhm_bounds_hz: (0.1, 20.0),
            shift_ties: Vec::new(),
            coupling_ties: Vec::new(),
            tie_identical_initial_params: false,
            enable_coarse_stage: true,
        }
    }
}

/// Output of interactive bounded Levenberg-Marquardt spin-system fitting.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SpinFitResult {
    pub fitted_system: SpinSystem,
    pub refined_shifts_hz: Vec<f64>,
    pub refined_shifts_ppm: Vec<f64>,
    pub refined_couplings: Vec<SpinCoupling>,
    pub fitted_fwhm_hz: f64,
    pub amplitude_scale: f64,
    pub residual_rms: f64,
    pub normalized_rms: f64,
    pub iterations: usize,
    pub converged: bool,
    pub transitions: Vec<SpinTransition>,
    pub fitted_spectrum: Vec<f64>,
    pub j_trees: Vec<JTreeNode>,
}

/// Exact $SU(2)$ irreducible decomposition of $n$ magnetically equivalent spin-1/2 nuclei:
/// returns `(2 * I, degeneracy)` pairs in descending order of total spin $I$.
#[must_use]
pub fn composite_spin_irreps(n: usize) -> Vec<(u8, usize)> {
    (0..=(n / 2))
        .filter_map(|k| {
            let deg = binomial(n, k) - if k == 0 { 0 } else { binomial(n, k - 1) };
            (deg > 0).then_some(((n - 2 * k) as u8, deg))
        })
        .collect()
}

fn binomial(n: usize, k: usize) -> usize {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    (0..k).fold(1usize, |acc, i| acc * (n - i) / (i + 1))
}

/// Pure-Rust symmetric cyclic Jacobi eigensolver (`A = V diag(evals) V^T`, zero `unsafe`).
pub(crate) fn jacobi_symmetric_eigen(n: usize, a: &mut [f64]) -> (Vec<f64>, Vec<f64>) {
    if n == 0 { return (Vec::new(), Vec::new()); }
    if n == 1 { return (vec![a[0]], vec![1.0]); }
    if n == 2 {
        let (app, apq, aqq) = (a[0], a[1], a[3]);
        if apq.abs() <= 1e-15 * (app.abs() + aqq.abs()).max(1.0) {
            return (vec![app, aqq], vec![1.0, 0.0, 0.0, 1.0]);
        }
        let tau = (aqq - app) / (2.0 * apq);
        let t = tau.signum() / (tau.abs() + (1.0 + tau * tau).sqrt());
        let c = 1.0 / (1.0 + t * t).sqrt();
        let s = t * c;
        let h = t * apq;
        return (vec![app - h, aqq + h], vec![c, s, -s, c]);
    }

    let mut v = vec![0.0_f64; n * n];
    let mut scale = 1.0_f64;
    for i in 0..n {
        v[i * n + i] = 1.0;
        scale = scale.max(a[i * n + i].abs());
    }
    let tol = 1e-13 * scale;

    for sweep in 0..60 {
        let (mut max_off, mut sum_off) = (0.0_f64, 0.0_f64);
        for p in 0..n {
            for q in (p + 1)..n {
                let v_pq = a[p * n + q].abs();
                max_off = max_off.max(v_pq);
                sum_off += v_pq;
            }
        }
        if max_off <= tol {
            break;
        }
        let thresh = if sweep < 3 { 0.2 * sum_off / ((n * n) as f64) } else { 1e-15 * scale };

        for p in 0..(n - 1) {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                if apq.abs() <= thresh {
                    continue;
                }
                let (app, aqq) = (a[p * n + p], a[q * n + q]);
                let diff = aqq - app;
                let t = if apq.abs() < 1e-30 * diff.abs() {
                    apq / diff
                } else {
                    let tau = diff / (2.0 * apq);
                    if tau >= 0.0 { 1.0 / (tau + (1.0 + tau * tau).sqrt()) } else { -1.0 / (-tau + (1.0 + tau * tau).sqrt()) }
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;
                let tau_rot = s / (1.0 + c);
                let h = t * apq;
                a[p * n + p] = app - h;
                a[q * n + q] = aqq + h;
                a[p * n + q] = 0.0;
                a[q * n + p] = 0.0;

                for r in 0..n {
                    if r != p && r != q {
                        let (g, hr) = (a[r * n + p], a[r * n + q]);
                        let (ng, nh) = (g - s * (hr + g * tau_rot), hr + s * (g - hr * tau_rot));
                        a[r * n + p] = ng;
                        a[p * n + r] = ng;
                        a[r * n + q] = nh;
                        a[q * n + r] = nh;
                    }
                    let row = r * n;
                    let (vp, vq) = (v[row + p], v[row + q]);
                    v[row + p] = vp - s * (vq + vp * tau_rot);
                    v[row + q] = vq + s * (vp - vq * tau_rot);
                }
            }
        }
    }
    ((0..n).map(|i| a[i * n + i]).collect(), v)
}

#[derive(Debug)]
struct SimStats {
    symmetry_subblock_count: usize,
    max_matrix_dim: usize,
    secular_heteronuclear_couplings: usize,
}

struct MzBlock {
    states: Vec<Vec<i8>>,
    evals: Vec<f64>,
    evecs: Vec<f64>,
}

fn solve_transitions_core(system: &SpinSystem) -> Result<(Vec<SpinTransition>, SimStats), NmrDspError> {
    system.validate(false)?;
    let g_count = system.spins.len();
    let norm_factor = 2.0_f64.powi((system.total_spin_half_nuclei() as i32) - 1);

    // Per-isotope mean-centered frequencies maximize f64 precision in diagonalization.
    let (mut iso_sum, mut iso_cnt) = ([0.0_f64; 5], [0usize; 5]);
    let raw_freq_hz: Vec<f64> = system
        .spins
        .iter()
        .map(|sp| {
            let f = sp.shift_ppm * sp.isotope.spectrometer_mhz(system.observe, system.sf_mhz);
            let ii = sp.isotope.index();
            iso_sum[ii] += f;
            iso_cnt[ii] += 1;
            f
        })
        .collect();
    let mut iso_mean = [0.0_f64; 5];
    for ii in 0..5 {
        if iso_cnt[ii] > 0 { iso_mean[ii] = iso_sum[ii] / (iso_cnt[ii] as f64); }
    }
    let rel_freq_hz: Vec<f64> = system.spins.iter().enumerate().map(|(i, sp)| raw_freq_hz[i] - iso_mean[sp.isotope.index()]).collect();
    let obs_mean_hz = iso_mean[system.observe.index()];

    let mut j_mat = vec![0.0_f64; g_count * g_count];
    for c in &system.couplings {
        j_mat[c.i * g_count + c.j] += c.j_hz;
        j_mat[c.j * g_count + c.i] += c.j_hz;
    }
    let (mut all_pairs, mut homonuclear_pairs, mut secular_het_count) = (Vec::new(), Vec::new(), 0usize);
    for a in 0..g_count {
        for b in (a + 1)..g_count {
            let j_val = j_mat[a * g_count + b];
            if j_val.abs() > 1e-12 {
                all_pairs.push((a, b, j_val));
                if system.spins[a].isotope == system.spins[b].isotope { homonuclear_pairs.push((a, b, j_val)); } else { secular_het_count += 1; }
            }
        }
    }

    let obs_iso_idx = system.observe.index();
    let obs_spin_indices: Vec<usize> = system.spins.iter().enumerate().filter_map(|(i, s)| (s.isotope == system.observe).then_some(i)).collect();

    let subblocks = system.composite_symmetry_subblocks();
    let mut raw_transitions: Vec<(f64, f64)> = Vec::new();
    let mut max_matrix_dim = 1usize;

    for (two_is, weight) in &subblocks {
        let mut states_by_mz: HashMap<[i16; 5], Vec<Vec<i8>>> = HashMap::new();
        let mut cur = vec![0_i8; g_count];
        enumerate_basis_states(0, two_is, &system.spins, &mut cur, [0_i16; 5], &mut states_by_mz);

        let mut solved_blocks: HashMap<[i16; 5], MzBlock> = HashMap::with_capacity(states_by_mz.len());
        for (mz_key, states) in states_by_mz {
            let d = states.len();
            max_matrix_dim = max_matrix_dim.max(d);
            let mut h_mat = vec![0.0_f64; d * d];
            for (r, st) in states.iter().enumerate() {
                let mut diag = (0..g_count).map(|g| rel_freq_hz[g] * 0.5 * f64::from(st[g])).sum::<f64>();
                for &(a, b, j_val) in &all_pairs {
                    diag += j_val * 0.25 * f64::from(st[a]) * f64::from(st[b]);
                }
                h_mat[r * d + r] = diag;
            }
            if d > 1 && !homonuclear_pairs.is_empty() {
                let state_index: HashMap<&[i8], usize> =
                    states.iter().enumerate().map(|(idx, st)| (st.as_slice(), idx)).collect();
                let mut target = vec![0_i8; g_count];
                for (r, st) in states.iter().enumerate() {
                    for &(a, b, j_val) in &homonuclear_pairs {
                        for &(up, dn) in &[(a, b), (b, a)] {
                            if st[up] + 2 <= two_is[up] as i8 && st[dn] - 2 >= -(two_is[dn] as i8) {
                                target.copy_from_slice(st);
                                target[up] += 2;
                                target[dn] -= 2;
                                if let Some(&c) = state_index.get(target.as_slice())
                                    && c > r
                                {
                                    let elem = 0.5 * j_val * ladder_plus(two_is[up], st[up]) * ladder_plus(two_is[dn], target[dn]);
                                    h_mat[r * d + c] += elem;
                                    h_mat[c * d + r] += elem;
                                }
                            }
                        }
                    }
                }
            }
            let (evals, evecs) = jacobi_symmetric_eigen(d, &mut h_mat);
            solved_blocks.insert(mz_key, MzBlock { states, evals, evecs });
        }

        let mut keys: Vec<[i16; 5]> = solved_blocks.keys().copied().collect();
        keys.sort_unstable();
        let weight_scale = (*weight as f64) / norm_factor;
        let mut target_state = vec![0_i8; g_count];

        for key_lo in keys {
            let mut key_hi = key_lo;
            key_hi[obs_iso_idx] += 2;
            let (Some(lo), Some(hi)) = (solved_blocks.get(&key_lo), solved_blocks.get(&key_hi)) else {
                continue;
            };
            let (d_lo, d_hi) = (lo.states.len(), hi.states.len());
            let hi_map: HashMap<&[i8], usize> =
                hi.states.iter().enumerate().map(|(idx, st)| (st.as_slice(), idx)).collect();

            let mut fp_triplets: Vec<(usize, usize, f64)> = Vec::new();
            for (lo_idx, st_lo) in lo.states.iter().enumerate() {
                for &g in &obs_spin_indices {
                    if st_lo[g] + 2 <= two_is[g] as i8 {
                        target_state.copy_from_slice(st_lo);
                        target_state[g] += 2;
                        if let Some(&hi_idx) = hi_map.get(target_state.as_slice()) {
                            fp_triplets.push((hi_idx, lo_idx, ladder_plus(two_is[g], st_lo[g])));
                        }
                    }
                }
            }
            if fp_triplets.is_empty() {
                continue;
            }
            let mut tmp = vec![0.0_f64; d_hi * d_lo];
            for &(hi_r, lo_r, val) in &fp_triplets {
                for alpha in 0..d_lo {
                    tmp[hi_r * d_lo + alpha] += val * lo.evecs[lo_r * d_lo + alpha];
                }
            }
            for beta in 0..d_hi {
                let e_hi = hi.evals[beta];
                for alpha in 0..d_lo {
                    let amp: f64 = (0..d_hi)
                        .map(|hi_r| hi.evecs[hi_r * d_hi + beta] * tmp[hi_r * d_lo + alpha])
                        .sum();
                    let intensity = weight_scale * amp * amp;
                    if intensity > 1e-10 {
                        raw_transitions.push(((e_hi - lo.evals[alpha]) + obs_mean_hz, intensity));
                    }
                }
            }
        }
    }

    let transitions = coalesce_transitions(&mut raw_transitions, system.sf_mhz, 1e-5);
    Ok((transitions, SimStats { symmetry_subblock_count: subblocks.len(), max_matrix_dim, secular_heteronuclear_couplings: secular_het_count }))
}

fn enumerate_basis_states(
    g: usize,
    two_is: &[u8],
    spins: &[SpinGroup],
    cur: &mut [i8],
    mz_acc: [i16; 5],
    out: &mut HashMap<[i16; 5], Vec<Vec<i8>>>,
) {
    if g == two_is.len() {
        out.entry(mz_acc).or_default().push(cur.to_vec());
        return;
    }
    let (ti, iso_idx) = (two_is[g] as i8, spins[g].isotope.index());
    let mut tm = -ti;
    while tm <= ti {
        cur[g] = tm;
        let mut next_mz = mz_acc;
        next_mz[iso_idx] += i16::from(tm);
        enumerate_basis_states(g + 1, two_is, spins, cur, next_mz, out);
        tm += 2;
    }
}

#[inline]
fn ladder_plus(two_i: u8, two_m: i8) -> f64 {
    let (i, m) = (0.5 * f64::from(two_i), 0.5 * f64::from(two_m));
    (i * (i + 1.0) - m * (m + 1.0)).max(0.0).sqrt()
}

fn coalesce_transitions(raw: &mut [(f64, f64)], sf_mhz: f64, merge_tol_hz: f64) -> Vec<SpinTransition> {
    if raw.is_empty() {
        return Vec::new();
    }
    raw.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut merged = Vec::with_capacity(raw.len());
    let (mut f_num, mut inten_sum, mut f_ref) = (raw[0].0 * raw[0].1, raw[0].1, raw[0].0);
    for &(f, inten) in &raw[1..] {
        if (f - f_ref).abs() <= merge_tol_hz {
            f_num += f * inten;
            inten_sum += inten;
        } else {
            let freq_hz = f_num / inten_sum;
            merged.push(SpinTransition { freq_hz, ppm: freq_hz / sf_mhz, intensity: inten_sum });
            (f_num, inten_sum, f_ref) = (f * inten, inten, f);
        }
    }
    let freq_hz = f_num / inten_sum;
    merged.push(SpinTransition { freq_hz, ppm: freq_hz / sf_mhz, intensity: inten_sum });
    merged
}

/// Evaluate an area-normalized Lorentzian absorption lineshape envelope on `freq_hz`.
#[must_use]
pub fn evaluate_lorentzian_envelope(transitions: &[SpinTransition], freq_hz: &[f64], fwhm_hz: f64) -> Vec<f64> {
    let mut out = vec![0.0_f64; freq_hz.len()];
    evaluate_lorentzian_into(transitions, freq_hz, fwhm_hz, &mut out);
    out
}

fn evaluate_lorentzian_into(transitions: &[SpinTransition], freq_hz: &[f64], fwhm_hz: f64, out: &mut [f64]) {
    out.fill(0.0);
    let gamma = 0.5 * fwhm_hz;
    let (g2, pref) = (gamma * gamma, gamma / std::f64::consts::PI);
    for tr in transitions {
        let (a, f0) = (tr.intensity * pref, tr.freq_hz);
        for (dst, &f) in out.iter_mut().zip(freq_hz.iter()) {
            let df = f - f0;
            *dst += a / (df * df + g2);
        }
    }
}

/// Build structured graphical J-splitting trees ([`JTreeNode`]) for every observed spin group.
#[must_use]
pub fn build_j_trees(system: &SpinSystem) -> Vec<JTreeNode> {
    let g_count = system.spins.len();
    let mut adj: Vec<Vec<(usize, f64)>> = vec![Vec::new(); g_count];
    for c in &system.couplings {
        if c.i < g_count && c.j < g_count && c.i != c.j && c.j_hz.abs() > 1e-6 {
            adj[c.i].push((c.j, c.j_hz.abs()));
            adj[c.j].push((c.i, c.j_hz.abs()));
        }
    }
    for list in &mut adj {
        list.sort_by(|a, b| b.1.total_cmp(&a.1));
    }
    system
        .spins
        .iter()
        .enumerate()
        .filter(|(_, sp)| sp.isotope == system.observe)
        .map(|(idx, sp)| {
            build_j_tree_recursive(
                sp.label.clone(), sp.shift_ppm * system.sf_mhz, system.sf_mhz,
                sp.multiplicity as f64, None, None, 0, &adj[idx], &system.spins,
            )
        })
        .collect()
}

#[allow(clippy::too_many_arguments)]
fn build_j_tree_recursive(
    label: String,
    freq_hz: f64,
    sf_mhz: f64,
    relative_intensity: f64,
    coupling_hz: Option<f64>,
    partner_label: Option<String>,
    depth: usize,
    remaining_couplings: &[(usize, f64)],
    spins: &[SpinGroup],
) -> JTreeNode {
    let mut children = Vec::new();
    if let Some(&(partner_idx, j_hz)) = remaining_couplings.first() {
        let n_partner = spins[partner_idx].multiplicity;
        let p_label = spins[partner_idx].label.clone();
        let denom = (1usize << n_partner) as f64;
        for r in 0..=n_partner {
            let offset = (0.5 * (n_partner as f64) - (r as f64)) * j_hz;
            let weight = (binomial(n_partner, r) as f64) / denom;
            children.push(build_j_tree_recursive(
                format!("{label}[{r}]"), freq_hz + offset, sf_mhz, relative_intensity * weight,
                Some(j_hz), Some(p_label.clone()), depth + 1, &remaining_couplings[1..], spins,
            ));
        }
    }
    JTreeNode { label, freq_hz, ppm: freq_hz / sf_mhz, relative_intensity, coupling_hz, partner_label, depth, children }
}

/// Run exact forward quantum-mechanical spin-Hamiltonian simulation on `freq_hz`.
pub fn simulate_spin_system(system: &SpinSystem, freq_hz: &[f64]) -> Result<SpinSimResult, NmrDspError> {
    if freq_hz.is_empty() {
        return Err(NmrDspError::EmptyInput { what: "freq_hz" });
    }
    let (transitions, stats) = solve_transitions_core(system)?;
    let spectrum = evaluate_lorentzian_envelope(&transitions, freq_hz, system.fwhm_hz);
    let ppm_axis = freq_hz.iter().map(|&f| f / system.sf_mhz).collect();
    let j_trees = build_j_trees(system);
    Ok(SpinSimResult {
        transitions, spectrum, freq_hz: freq_hz.to_vec(), ppm_axis, j_trees,
        symmetry_subblock_count: stats.symmetry_subblock_count,
        max_matrix_dim: stats.max_matrix_dim,
        secular_heteronuclear_couplings: stats.secular_heteronuclear_couplings,
    })
}

/// Compute exact coalesced transitions without evaluating a spectrum grid.
pub fn simulate_spin_transitions(system: &SpinSystem) -> Result<Vec<SpinTransition>, NmrDspError> {
    Ok(solve_transitions_core(system)?.0)
}

#[derive(Debug, Clone)]
enum ParamTarget {
    Shift(Vec<usize>),
    Coupling(Vec<usize>),
    Fwhm,
}

#[derive(Debug, Clone)]
struct FitParam {
    target: ParamTarget,
    value: f64,
    lower: f64,
    upper: f64,
}

fn resolve_param_groups(
    n: usize,
    active: &[bool],
    explicit_ties: &[(usize, usize)],
    auto_tie: bool,
    are_equal: impl Fn(usize, usize) -> bool,
) -> Vec<Vec<usize>> {
    let mut parent: Vec<usize> = (0..n).collect();
    for &(child, master) in explicit_ties {
        if child < n && master < n {
            parent[child] = master;
        }
    }
    if auto_tie {
        for i in 0..n {
            for j in (i + 1)..n {
                if are_equal(i, j) {
                    parent[j] = parent[i];
                }
            }
        }
    }
    let mut groups: HashMap<usize, Vec<usize>> = HashMap::new();
    for (i, &is_act) in active.iter().enumerate() {
        if !is_act {
            continue;
        }
        let mut r = parent[i];
        while parent[r] != r {
            r = parent[r];
        }
        groups.entry(r).or_default().push(i);
    }
    let mut roots: Vec<usize> = groups.keys().copied().collect();
    roots.sort_unstable();
    roots.into_iter().filter_map(|r| groups.remove(&r)).collect()
}

fn build_fit_parameters(initial: &SpinSystem, freq_min: f64, freq_max: f64, config: &SpinFitConfig) -> Vec<FitParam> {
    let margin = (4.0 * config.shift_bound_hz).max(40.0);
    let active_spin: Vec<bool> = initial
        .spins
        .iter()
        .map(|sp| {
            let f = sp.shift_ppm * initial.sf_mhz;
            sp.isotope == initial.observe && f >= freq_min - margin && f <= freq_max + margin
        })
        .collect();
    let active_coupling: Vec<bool> = initial.couplings.iter().map(|c| active_spin[c.i] || active_spin[c.j]).collect();

    let mut params = Vec::new();
    for members in resolve_param_groups(
        initial.spins.len(), &active_spin, &config.shift_ties, config.tie_identical_initial_params,
        |i, j| initial.spins[i].isotope == initial.spins[j].isotope && (initial.spins[i].shift_ppm - initial.spins[j].shift_ppm).abs() < 1e-9,
    ) {
        let val = initial.spins[members[0]].shift_ppm * initial.sf_mhz;
        params.push(FitParam { target: ParamTarget::Shift(members), value: val, lower: val - config.shift_bound_hz, upper: val + config.shift_bound_hz });
    }
    for members in resolve_param_groups(
        initial.couplings.len(), &active_coupling, &config.coupling_ties, config.tie_identical_initial_params,
        |i, j| (initial.couplings[i].j_hz - initial.couplings[j].j_hz).abs() < 1e-9,
    ) {
        let val = initial.couplings[members[0]].j_hz;
        params.push(FitParam { target: ParamTarget::Coupling(members), value: val, lower: val - config.j_bound_hz, upper: val + config.j_bound_hz });
    }
    if config.fit_fwhm {
        let (f_lo, f_hi) = config.fwhm_bounds_hz;
        params.push(FitParam { target: ParamTarget::Fwhm, value: initial.fwhm_hz.clamp(f_lo, f_hi), lower: f_lo, upper: f_hi });
    }
    params
}

fn apply_params(base: &SpinSystem, params: &[FitParam], x: &[f64]) -> SpinSystem {
    let mut sys = base.clone();
    for (p, &val) in params.iter().zip(x.iter()) {
        match &p.target {
            ParamTarget::Shift(indices) => {
                for &idx in indices {
                    sys.spins[idx].shift_ppm = val / sys.sf_mhz;
                }
            }
            ParamTarget::Coupling(indices) => {
                for &idx in indices {
                    sys.couplings[idx].j_hz = val;
                }
            }
            ParamTarget::Fwhm => sys.fwhm_hz = val,
        }
    }
    sys
}

fn optimal_amplitude_scale(target: &[f64], model: &[f64]) -> f64 {
    let (mut dot_ys, mut dot_ss) = (0.0_f64, 0.0_f64);
    for (&y, &s) in target.iter().zip(model.iter()) {
        dot_ys += y * s;
        dot_ss += s * s;
    }
    if dot_ss > 1e-30 && dot_ys > 0.0 { dot_ys / dot_ss } else { 1.0 }
}

#[allow(clippy::too_many_arguments)]
fn eval_model_and_residual(
    base: &SpinSystem,
    params: &[FitParam],
    x: &[f64],
    fwhm_override: Option<f64>,
    freq_hz: &[f64],
    target: &[f64],
    model_buf: &mut [f64],
    res_buf: &mut [f64],
) -> Result<(f64, f64), NmrDspError> {
    let mut sys = apply_params(base, params, x);
    if let Some(fw) = fwhm_override {
        sys.fwhm_hz = fw;
    }
    let (transitions, _) = solve_transitions_core(&sys)?;
    evaluate_lorentzian_into(&transitions, freq_hz, sys.fwhm_hz, model_buf);
    let scale = optimal_amplitude_scale(target, model_buf);
    let mut sse = 0.0_f64;
    for ((r, &s), &y) in res_buf.iter_mut().zip(model_buf.iter()).zip(target.iter()) {
        let diff = scale * s - y;
        *r = diff;
        sse += diff * diff;
    }
    Ok((sse, scale))
}

fn convolve_lorentzian(freq_hz: &[f64], y: &[f64], gamma_extra_hz: f64) -> Vec<f64> {
    let m = freq_hz.len();
    if m < 3 || gamma_extra_hz <= 0.0 {
        return y.to_vec();
    }
    let df = ((freq_hz[m - 1] - freq_hz[0]).abs() / ((m - 1) as f64)).max(1e-9);
    let half_w = ((8.0 * gamma_extra_hz / df).ceil() as usize).clamp(4, m / 2);
    let g2 = gamma_extra_hz * gamma_extra_hz;
    let mut kernel: Vec<f64> = (-(half_w as isize)..=(half_w as isize))
        .map(|o| {
            let x = (o as f64) * df;
            gamma_extra_hz / (std::f64::consts::PI * (x * x + g2))
        })
        .collect();
    let ksum: f64 = kernel.iter().sum();
    for v in &mut kernel {
        *v /= ksum;
    }
    (0..m)
        .map(|i| {
            kernel
                .iter()
                .enumerate()
                .map(|(k, &kv)| kv * y[(i as isize + k as isize - half_w as isize).clamp(0, (m - 1) as isize) as usize])
                .sum()
        })
        .collect()
}

fn solve_linear_system(p: usize, a_in: &[f64], b_in: &[f64]) -> Option<Vec<f64>> {
    let (mut a, mut b) = (a_in.to_vec(), b_in.to_vec());
    for col in 0..p {
        let (mut pivot_row, mut pivot_abs) = (col, a[col * p + col].abs());
        for row in (col + 1)..p {
            let v = a[row * p + col].abs();
            if v > pivot_abs {
                (pivot_abs, pivot_row) = (v, row);
            }
        }
        if !pivot_abs.is_finite() || pivot_abs < 1e-24 {
            return None;
        }
        if pivot_row != col {
            for k in col..p {
                a.swap(col * p + k, pivot_row * p + k);
            }
            b.swap(col, pivot_row);
        }
        let diag = a[col * p + col];
        for row in (col + 1)..p {
            let factor = a[row * p + col] / diag;
            a[row * p + col] = 0.0;
            for k in (col + 1)..p {
                a[row * p + k] -= factor * a[col * p + k];
            }
            b[row] -= factor * b[col];
        }
    }
    let mut x = vec![0.0_f64; p];
    for i in (0..p).rev() {
        let sum = b[i] - ((i + 1)..p).map(|k| a[i * p + k] * x[k]).sum::<f64>();
        let diag = a[i * p + i];
        if !diag.is_finite() || diag.abs() < 1e-24 {
            return None;
        }
        x[i] = sum / diag;
    }
    Some(x)
}

#[allow(clippy::too_many_arguments)]
fn run_lm_stage(
    base: &SpinSystem,
    params: &[FitParam],
    x: &mut [f64],
    active_param_mask: &[bool],
    fwhm_override: Option<f64>,
    freq_hz: &[f64],
    target: &[f64],
    max_iters: usize,
) -> Result<(usize, bool, f64), NmrDspError> {
    let m = freq_hz.len();
    let active_indices: Vec<usize> = active_param_mask.iter().enumerate().filter_map(|(i, &a)| a.then_some(i)).collect();
    let p = active_indices.len();
    let (mut model_buf, mut res_cur) = (vec![0.0_f64; m], vec![0.0_f64; m]);
    let (mut sse_cur, mut scale_cur) =
        eval_model_and_residual(base, params, x, fwhm_override, freq_hz, target, &mut model_buf, &mut res_cur)?;
    if p == 0 {
        return Ok((0, true, scale_cur));
    }

    let (mut res_pert, mut jac, mut x_trial) = (vec![0.0_f64; m], vec![0.0_f64; p * m], x.to_vec());
    let (mut lambda, mut converged, mut iters) = (1e-2_f64, false, 0usize);

    for iter in 0..max_iters {
        iters = iter + 1;
        for (col_j, &param_idx) in active_indices.iter().enumerate() {
            let eps = match params[param_idx].target {
                ParamTarget::Fwhm => (1e-3 * x[param_idx]).max(1e-4),
                _ => 1e-4,
            };
            x_trial.copy_from_slice(x);
            let step = if x[param_idx] + eps <= params[param_idx].upper { eps } else { -eps };
            x_trial[param_idx] += step;
            let _ = eval_model_and_residual(
                base, params, &x_trial, fwhm_override, freq_hz, target, &mut model_buf, &mut res_pert,
            )?;
            let inv_step = 1.0 / step;
            for k in 0..m {
                jac[col_j * m + k] = (res_pert[k] - res_cur[k]) * inv_step;
            }
        }

        let (mut h, mut g) = (vec![0.0_f64; p * p], vec![0.0_f64; p]);
        for i in 0..p {
            let ri = &jac[i * m..(i + 1) * m];
            g[i] = -ri.iter().zip(res_cur.iter()).map(|(&a, &b)| a * b).sum::<f64>();
            for j in i..p {
                let rj = &jac[j * m..(j + 1) * m];
                let dot: f64 = ri.iter().zip(rj.iter()).map(|(&a, &b)| a * b).sum();
                h[i * p + j] = dot;
                h[j * p + i] = dot;
            }
        }

        let mut accepted = false;
        for _ in 0..8 {
            let mut h_damp = h.clone();
            for i in 0..p {
                h_damp[i * p + i] += lambda * h[i * p + i].max(1e-8);
            }
            let Some(dp) = solve_linear_system(p, &h_damp, &g) else {
                lambda *= 10.0;
                continue;
            };
            x_trial.copy_from_slice(x);
            let mut max_step = 0.0_f64;
            for (col_j, &param_idx) in active_indices.iter().enumerate() {
                let cand = (x[param_idx] + dp[col_j]).clamp(params[param_idx].lower, params[param_idx].upper);
                max_step = max_step.max((cand - x[param_idx]).abs());
                x_trial[param_idx] = cand;
            }
            if max_step < 1e-6 {
                (converged, accepted) = (true, true);
                break;
            }
            let (sse_new, scale_new) = eval_model_and_residual(
                base, params, &x_trial, fwhm_override, freq_hz, target, &mut model_buf, &mut res_pert,
            )?;
            if sse_new < sse_cur {
                let rel_drop = (sse_cur - sse_new) / sse_cur.max(1e-30);
                x.copy_from_slice(&x_trial);
                res_cur.copy_from_slice(&res_pert);
                (sse_cur, scale_cur, lambda, accepted) = (sse_new, scale_new, (lambda * 0.35).max(1e-7), true);
                if rel_drop < 1e-9 && max_step < 5e-4 {
                    converged = true;
                }
                break;
            }
            lambda = (lambda * 5.0).min(1e7);
        }
        if converged || !accepted {
            break;
        }
    }
    Ok((iters, converged, scale_cur))
}

/// Interactive bounded Levenberg-Marquardt spin-system fitter strictly capped at `<= 6`
/// effective spin blocks (`< 16 ms` 60 fps budget in release mode).
pub fn fit_spin_system(
    initial: &SpinSystem,
    freq_hz: &[f64],
    target_spectrum: &[f64],
    config: &SpinFitConfig,
) -> Result<SpinFitResult, NmrDspError> {
    initial.validate(true)?;
    if freq_hz.is_empty() || target_spectrum.is_empty() {
        return Err(NmrDspError::EmptyInput { what: "freq_hz / target_spectrum" });
    }
    if freq_hz.len() != target_spectrum.len() {
        return Err(inv_param("target_spectrum", "freq_hz and target_spectrum length mismatch"));
    }

    let f_min_all = freq_hz.iter().copied().fold(f64::INFINITY, f64::min);
    let f_max_all = freq_hz.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let (mut obs_min, mut obs_max) = (f64::INFINITY, f64::NEG_INFINITY);
    for sp in &initial.spins {
        if sp.isotope == initial.observe {
            let f = sp.shift_ppm * initial.sf_mhz;
            if f >= f_min_all - 50.0 && f <= f_max_all + 50.0 {
                (obs_min, obs_max) = (obs_min.min(f), obs_max.max(f));
            }
        }
    }
    let max_j_sum: f64 = initial.couplings.iter().map(|c| c.j_hz.abs()).sum();
    let pad = (max_j_sum + 2.5 * config.shift_bound_hz + 15.0 * initial.fwhm_hz).max(30.0);
    let crop_lo = if obs_min.is_finite() { (obs_min - pad).max(f_min_all) } else { f_min_all };
    let crop_hi = if obs_max.is_finite() { (obs_max + pad).min(f_max_all) } else { f_max_all };

    let mut active_indices: Vec<usize> = freq_hz
        .iter()
        .enumerate()
        .filter_map(|(i, &f)| (f >= crop_lo && f <= crop_hi).then_some(i))
        .collect();
    if active_indices.len() < 16 {
        active_indices = (0..freq_hz.len()).collect();
    }
    let stride = (active_indices.len() / 512).max(1);
    let fit_freq: Vec<f64> = active_indices.iter().step_by(stride).map(|&i| freq_hz[i]).collect();
    let fit_target: Vec<f64> = active_indices.iter().step_by(stride).map(|&i| target_spectrum[i]).collect();

    let params = build_fit_parameters(initial, f_min_all, f_max_all, config);
    let mut x: Vec<f64> = params.iter().map(|p| p.value).collect();
    let mut total_iters = 0usize;

    if config.enable_coarse_stage && fit_freq.len() >= 16 {
        let mut init_model = vec![0.0_f64; fit_freq.len()];
        let (init_tr, _) = solve_transitions_core(initial)?;
        evaluate_lorentzian_into(&init_tr, &fit_freq, initial.fwhm_hz, &mut init_model);
        if cosine_similarity(&init_model, &fit_target) < 0.88 {
            let gamma_extra = (2.5 * initial.fwhm_hz).max(2.5);
            let coarse_target = convolve_lorentzian(&fit_freq, &fit_target, gamma_extra);
            let mask_no_fwhm: Vec<bool> = params.iter().map(|p| !matches!(p.target, ParamTarget::Fwhm)).collect();
            let (c_iters, _, _) = run_lm_stage(
                initial, &params, &mut x, &mask_no_fwhm, Some(initial.fwhm_hz + 2.0 * gamma_extra),
                &fit_freq, &coarse_target, 14,
            )?;
            total_iters += c_iters;
        }
    }

    let (f_iters, converged, _) = run_lm_stage(
        initial, &params, &mut x, &vec![true; params.len()], None, &fit_freq, &fit_target, config.max_iterations,
    )?;
    total_iters += f_iters;

    let fitted_system = apply_params(initial, &params, &x);
    let (transitions, _) = solve_transitions_core(&fitted_system)?;
    let mut fitted_spectrum = evaluate_lorentzian_envelope(&transitions, freq_hz, fitted_system.fwhm_hz);
    let amplitude_scale = optimal_amplitude_scale(target_spectrum, &fitted_spectrum);

    let (mut sse, mut max_target) = (0.0_f64, 0.0_f64);
    for (s, &y) in fitted_spectrum.iter_mut().zip(target_spectrum.iter()) {
        *s *= amplitude_scale;
        let diff = *s - y;
        sse += diff * diff;
        max_target = max_target.max(y.abs());
    }
    let residual_rms = (sse / (target_spectrum.len() as f64)).sqrt();
    let normalized_rms = if max_target > 1e-30 { residual_rms / max_target } else { 0.0 };

    let refined_shifts_ppm: Vec<f64> = fitted_system.spins.iter().map(|s| s.shift_ppm).collect();
    let refined_shifts_hz: Vec<f64> = fitted_system
        .spins
        .iter()
        .map(|s| s.shift_ppm * s.isotope.spectrometer_mhz(fitted_system.observe, fitted_system.sf_mhz))
        .collect();
    let refined_couplings = fitted_system.couplings.clone();
    let fitted_fwhm_hz = fitted_system.fwhm_hz;
    let j_trees = build_j_trees(&fitted_system);

    Ok(SpinFitResult {
        fitted_system, refined_shifts_hz, refined_shifts_ppm, refined_couplings, fitted_fwhm_hz,
        amplitude_scale, residual_rms, normalized_rms, iterations: total_iters, converged,
        transitions, fitted_spectrum, j_trees,
    })
}

fn cosine_similarity(a: &[f64], b: &[f64]) -> f64 {
    let (mut dot, mut na, mut nb) = (0.0_f64, 0.0_f64, 0.0_f64);
    for (&x, &y) in a.iter().zip(b.iter()) {
        dot += x * y;
        na += x * x;
        nb += y * y;
    }
    let denom = (na * nb).sqrt();
    if denom > 1e-30 { dot / denom } else { 0.0 }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn composite_irreps_match_ch2_and_ch3_cf3() {
        assert_eq!(composite_spin_irreps(1), vec![(1, 1)]);
        assert_eq!(composite_spin_irreps(2), vec![(2, 1), (0, 1)]);
        assert_eq!(composite_spin_irreps(3), vec![(3, 1), (1, 2)]);
    }

    #[test]
    fn jacobi_diagonalizes_symmetric_matrix_accurately() {
        let mut a = vec![4.0, 1.0, -2.0, 2.0, 1.0, 2.0, 0.0, 1.0, -2.0, 0.0, 3.0, -2.0, 2.0, 1.0, -2.0, -1.0];
        let a_orig = a.clone();
        let (evals, evecs) = jacobi_symmetric_eigen(4, &mut a);
        for j in 0..4 {
            for i in 0..4 {
                let av: f64 = (0..4).map(|k| a_orig[i * 4 + k] * evecs[k * 4 + j]).sum();
                assert!((av - evals[j] * evecs[i * 4 + j]).abs() < 1e-11);
            }
        }
    }
}

//! BLAKE3 content-hashed in-memory 1D NMR processing DAG.
//!
//! Stages are keyed by `BLAKE3(parent_hash || stage_params)` so interactive phase drags
//! reuse the memoized `FreqDomainComplex` stage with zero re-FFT, and baseline or
//! reference tweaks reuse the phased real stage instantaneously.

use std::collections::HashMap;
use std::sync::Arc;

use num_complex::Complex64;
use serde::{Deserialize, Serialize};
use spectra_io::Bruker1D;

use crate::apodize::{Apodization, DcOffsetReport, apply_apodization, apply_first_point_scale, remove_dc_offset};
use crate::baseline::{BaselineMethod, BaselineResult, subtract_baseline_with_mask_in_place};
use crate::digital_filter::{
    DigitalFilterDecision, DigitalFilterMode, analyze_digital_filter,
    apply_post_fft_group_delay_phase, remove_digital_filter_convdta,
};
use crate::error::NmrDspError;
use crate::fft::FftCache;
use crate::phase::{
    AutoPhaseConfig, AutoPhaseResult, NMR1_FLAG_AUTO_PHASED, NMR1_FLAG_BASELINE_APPLIED,
    NMR1_FLAG_SOLVENT_REFERENCED, PhaseParams, auto_phase, bin_real_viewport,
    drag_phase_with_baseline_to_nmr1, encode_nmr1_envelope, is_phase_edited_pulprog,
    is_presat_watergate_pulprog, phase_real,
};
use crate::reference::{
    Solvent, SolventMultiplet, SolventReferenceResult, auto_reference_solvent_with_window,
    d2o_hod_ppm, parse_solvent, solvent_entry,
};

/// Deterministic non-destructive 1D processing recipe.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DspRecipe1D {
    /// Whether to truncate block-padded FIDs to `TD/2` before processing (`true` for TopSpin parity).
    pub truncate_to_td: bool,
    /// Digital filter removal mode.
    pub digital_filter: DigitalFilterMode,
    /// Apply tail-1/8 DC offset subtraction.
    pub dc_offset: bool,
    /// Skip DC offset automatically when tail RMS > 0.25 * head RMS.
    pub dc_guarded: bool,
    /// First-point multiplier (`Some(0.5)` for Bruker `FCOR=0.5`, `None` to skip).
    pub fcor: Option<f64>,
    /// Apodization window.
    pub apodization: Apodization,
    /// Target FFT size (`None` = next power of two >= `2 * N_td`, or `procs.si` if available).
    pub zero_fill_size: Option<usize>,
    /// Phase parameters (`None` = run hardened auto-phasing).
    pub manual_phase: Option<PhaseParams>,
    /// Baseline correction (`arPLS` by default).
    pub baseline: BaselineMethod,
    /// Run Fulmer (2010) / Gottlieb (1997) solvent auto-referencing.
    pub auto_reference: bool,
    /// Optional manual chemical shift offset delta (ppm) applied after referencing.
    pub manual_shift_delta_ppm: f64,
}

impl Default for DspRecipe1D {
    fn default() -> Self {
        Self {
            truncate_to_td: true,
            digital_filter: DigitalFilterMode::ModeAConvdtaTruncate,
            dc_offset: true,
            dc_guarded: true,
            fcor: Some(0.5),
            apodization: Apodization::Em { lb_hz: 0.3 },
            zero_fill_size: None,
            manual_phase: None,
            baseline: BaselineMethod::default(),
            auto_reference: true,
            manual_shift_delta_ppm: 0.0,
        }
    }
}

impl DspRecipe1D {
    /// Build a nucleus- and pulse-program-aware default 1D processing recipe for `exp`.
    ///
    /// Starts from [`Self::default()`] and, for `13C` or phase-edited pulse programs
    /// (`DEPT`, `DEPTQ`, `APT`, `CRAPT`, `PEND`), sets exponential line broadening to at
    /// least `1.0 Hz` (honoring `procs.lb` when finite and `> 1.0 Hz`) so auto-phasing
    /// operates at adequate SNR without first-order phase drift.
    #[must_use]
    pub fn for_experiment(exp: &Bruker1D) -> Self {
        let mut recipe = Self::default();
        let nuc = exp.acqus.nuc1.trim().trim_matches(['<', '>']).to_ascii_uppercase();
        let is_c13 = nuc == "C" || nuc.contains("13C") || nuc.contains("C13");
        if is_phase_edited_pulprog(&exp.acqus.pulprog) || is_c13 {
            let lb_hz = exp
                .procs()
                .map(|p| p.lb)
                .filter(|v| v.is_finite() && *v > 0.0)
                .unwrap_or(1.0)
                .max(1.0);
            recipe.apodization = Apodization::Em { lb_hz };
        }
        recipe
    }

    /// Build a TopSpin `efp`/`PKNL`-compatible recipe matching `exp.procs()`.
    #[must_use]
    pub fn topspin_mode_b(exp: &Bruker1D) -> Self {
        let (si, apod, phase) = if let Some(pr) = exp.procs() {
            let apod = if pr.wdw == 1 && pr.lb > 0.0 {
                Apodization::Em { lb_hz: pr.lb }
            } else {
                Apodization::None
            };
            (
                Some(pr.si),
                apod,
                Some(PhaseParams { ph0_deg: pr.phc0, ph1_deg: pr.phc1, pivot_frac: 0.0 }),
            )
        } else {
            (None, Apodization::None, None)
        };
        Self {
            truncate_to_td: true,
            digital_filter: DigitalFilterMode::ModeBTopSpinPostFft,
            dc_offset: false,
            dc_guarded: false,
            fcor: None,
            apodization: apod,
            zero_fill_size: si,
            manual_phase: phase,
            baseline: BaselineMethod::None,
            auto_reference: false,
            manual_shift_delta_ppm: 0.0,
        }
    }
}

/// Dyadic min-max mipmap pyramid for `O(W)` (`< 50 us`) idle pan/zoom rendering.
#[derive(Debug, Clone)]
pub struct MinMaxPyramid {
    /// Level 0 = full real spectrum (`f32`), Level `l` has `ceil(N / 2^l)` `[min, max]` pairs.
    levels: Vec<Vec<[f32; 2]>>,
    base_len: usize,
}

impl MinMaxPyramid {
    /// Build dyadic min-max pyramid from a real `f64` spectrum.
    #[must_use]
    pub fn build(real: &[f64]) -> Self {
        let base_len = real.len();
        if base_len == 0 {
            return Self { levels: Vec::new(), base_len: 0 };
        }
        let mut levels: Vec<Vec<[f32; 2]>> = Vec::new();
        let mut cur: Vec<[f32; 2]> = real
            .chunks(2)
            .map(|c| {
                let a = c[0];
                let b = c.get(1).copied().unwrap_or(a);
                #[allow(clippy::cast_possible_truncation)]
                [a.min(b) as f32, a.max(b) as f32]
            })
            .collect();
        while cur.len() > 1 {
            let next: Vec<[f32; 2]> = cur
                .chunks(2)
                .map(|c| {
                    let a = c[0];
                    let b = c.get(1).copied().unwrap_or(a);
                    [a[0].min(b[0]), a[1].max(b[1])]
                })
                .collect();
            levels.push(cur);
            cur = next;
        }
        levels.push(cur);
        Self { levels, base_len }
    }

    /// Number of mipmap levels stored.
    #[must_use]
    pub fn num_levels(&self) -> usize {
        self.levels.len()
    }

    /// Query lossless `[min, max]` envelope across `[k_start..k_end)` into `out_min_max`.
    pub fn query(
        &self,
        real: &[f64],
        k_start: usize,
        k_end: usize,
        out_min_max: &mut [f32],
    ) -> (f32, f32) {
        let num_bins = out_min_max.len() / 2;
        // Clamp `k_end` BEFORE the emptiness check: with `k_start > base_len` the unclamped
        // check passed and `k_end - k_start` underflowed (debug panic / release garbage bins).
        let k_end = k_end.min(self.base_len);
        if self.base_len == 0 || num_bins == 0 || k_start >= k_end {
            return (0.0, 0.0);
        }
        let span = k_end - k_start;
        let pts_per_bin = span / num_bins;
        if pts_per_bin < 4 || self.levels.is_empty() {
            return bin_real_viewport(real, k_start, k_end, out_min_max);
        }

        // Level `l` summarizes blocks of `2^(l+1)` points. Pick highest level where `2^(l+1) <= pts_per_bin / 2`.
        let mut lvl = 0usize;
        while lvl + 1 < self.levels.len() && (1usize << (lvl + 2)) <= (pts_per_bin / 2).max(1) {
            lvl += 1;
        }
        let block = 1usize << (lvl + 1);
        let arr = &self.levels[lvl];
        let mut gmin = f32::INFINITY;
        let mut gmax = f32::NEG_INFINITY;

        for b in 0..num_bins {
            let lo = k_start + (b * span) / num_bins;
            let hi = (k_start + ((b + 1) * span) / num_bins).max(lo + 1).min(k_end);
            let b_lo = (lo / block).min(arr.len() - 1);
            let b_hi = (hi.div_ceil(block)).min(arr.len()).max(b_lo + 1);
            let mut mn = f32::INFINITY;
            let mut mx = f32::NEG_INFINITY;
            for &[a, c] in &arr[b_lo..b_hi] {
                if a < mn {
                    mn = a;
                }
                if c > mx {
                    mx = c;
                }
            }
            if mn < gmin {
                gmin = mn;
            }
            if mx > gmax {
                gmax = mx;
            }
            out_min_max[2 * b] = mn;
            out_min_max[2 * b + 1] = mx;
        }
        (gmin, gmax)
    }
}

/// Processed 1D NMR spectrum + diagnostics + cached complex spectrum for 120fps drag-phasing.
#[derive(Debug, Clone)]
pub struct Processed1D {
    /// BLAKE3 digest of the raw FID input.
    pub raw_blake3: [u8; 32],
    /// BLAKE3 digest of the final stage key.
    pub stage_blake3: [u8; 32],
    /// Complex frequency-domain spectrum (Bruker ordered, post-FFT & Mode-B group delay if active),
    /// kept cached for `< 1.0 ms` interactive drag-phasing.
    pub freq_complex: Arc<[Complex64]>,
    /// Final phased & baseline-corrected real spectrum (Bruker ordered: index 0 = highest ppm).
    pub real: Arc<[f64]>,
    /// Dyadic min-max pyramid for instant pan/zoom.
    pub pyramid: Arc<MinMaxPyramid>,
    /// Leftmost chemical shift (ppm) after referencing.
    pub offset_ppm: f64,
    /// Spectral width (ppm).
    pub sw_ppm: f64,
    /// Spectral width (Hz).
    pub sw_hz: f64,
    /// Reference frequency (MHz).
    pub sf_mhz: f64,
    /// Digital filter decision (including `baseopt` double-shift guard status).
    pub digital_filter: DigitalFilterDecision,
    /// Optional DC offset report.
    pub dc_report: Option<DcOffsetReport>,
    /// Phase parameters applied.
    pub phase: PhaseParams,
    /// Auto-phase diagnostic when auto-phasing ran.
    pub auto_phase: Option<AutoPhaseResult>,
    /// Baseline estimation diagnostic.
    pub baseline: BaselineResult,
    /// Solvent auto-reference diagnostic when solvent referencing matched.
    pub solvent_ref: Option<SolventReferenceResult>,
    /// Status flags for `NMR1` header (`BASELINE | AUTO_PHASED | SOLVENT_REFERENCED`).
    pub nmr1_flags: u32,
    /// Number of cache hits during this evaluation.
    pub cache_hits: usize,
}

impl Processed1D {
    /// Chemical shift (ppm) at point index `k`.
    #[must_use]
    pub fn ppm_at(&self, k: f64) -> f64 {
        self.offset_ppm - (k / self.real.len().max(1) as f64) * self.sw_ppm
    }

    /// Encode the current processed real spectrum viewport `[k_start..k_end)` to Tier-2 `NMR1` bytes.
    #[must_use]
    pub fn viewport_to_nmr1(&self, k_start: usize, k_end: usize, num_bins: usize) -> Vec<u8> {
        let n = self.real.len().max(1);
        let k_end_c = k_end.min(n).max(k_start.min(n));
        let mut bins = vec![0.0_f32; num_bins * 2];
        let (y_min, y_max) = self.pyramid.query(&self.real, k_start, k_end_c, &mut bins);
        #[allow(clippy::cast_possible_truncation)]
        let ppm_left = self.ppm_at(k_start as f64) as f32;
        #[allow(clippy::cast_possible_truncation)]
        let ppm_right = self.ppm_at(k_end_c as f64) as f32;
        encode_nmr1_envelope(self.nmr1_flags, ppm_left, ppm_right, y_min, y_max, &bins)
    }

    /// Interactive 120fps drag-phasing directly from cached `freq_complex` -> Tier-2 `NMR1` bytes
    /// (zero re-FFT, `< 1.0 ms` on 256K points!). When baseline correction is active, subtracts
    /// the cached baseline during drag so the trace never jumps vertically on `pointerdown`.
    #[must_use]
    pub fn drag_phase_to_nmr1(
        &self,
        k_start: usize,
        k_end: usize,
        num_bins: usize,
        params: PhaseParams,
    ) -> Vec<u8> {
        let has_bl = (self.nmr1_flags & NMR1_FLAG_BASELINE_APPLIED) != 0
            && self.baseline.baseline.len() == self.freq_complex.len();
        let bl = has_bl.then_some(self.baseline.baseline.as_slice());
        self.drag_phase_with_baseline_to_nmr1(k_start, k_end, num_bins, params, bl)
    }

    /// Baseline-aware variant of [`Self::drag_phase_to_nmr1`], accepting an explicit optional
    /// baseline slice to subtract during live drag-phasing.
    #[must_use]
    pub fn drag_phase_with_baseline_to_nmr1(
        &self,
        k_start: usize,
        k_end: usize,
        num_bins: usize,
        params: PhaseParams,
        baseline: Option<&[f64]>,
    ) -> Vec<u8> {
        let flags = if baseline.is_some() {
            self.nmr1_flags | NMR1_FLAG_BASELINE_APPLIED
        } else {
            self.nmr1_flags & !NMR1_FLAG_BASELINE_APPLIED
        };
        drag_phase_with_baseline_to_nmr1(
            &self.freq_complex,
            baseline,
            self.offset_ppm,
            self.sw_ppm,
            k_start,
            k_end,
            num_bins,
            params,
            flags,
        )
    }
}

/// Default maximum number of cached entries per stage inside [`Pipeline1D`].
pub const DEFAULT_MAX_CACHE_ENTRIES: usize = 16;

type TdCacheEntry = (Arc<[Complex64]>, DigitalFilterDecision, Option<DcOffsetReport>);

/// Simple bounded LRU cache backed by a `HashMap` + monotonic access counter.
#[derive(Debug)]
struct BoundedLru<K, V> {
    entries: HashMap<K, (V, u64)>,
    max_entries: usize,
    tick: u64,
}

impl<K: Eq + std::hash::Hash + Clone, V> BoundedLru<K, V> {
    fn new(max_entries: usize) -> Self {
        Self { entries: HashMap::new(), max_entries, tick: 0 }
    }

    fn next_tick(&mut self) -> u64 {
        self.tick = self.tick.wrapping_add(1);
        self.tick
    }

    fn len(&self) -> usize {
        self.entries.len()
    }

    fn clear(&mut self) {
        self.entries.clear();
    }

    fn get(&mut self, key: &K) -> Option<&V> {
        let t = self.next_tick();
        self.entries.get_mut(key).map(|(v, last)| {
            *last = t;
            &*v
        })
    }

    fn insert(&mut self, key: K, val: V) {
        if self.max_entries == 0 {
            return;
        }
        let t = self.next_tick();
        if let Some(slot) = self.entries.get_mut(&key) {
            *slot = (val, t);
            return;
        }
        while self.entries.len() >= self.max_entries {
            self.evict_oldest();
        }
        self.entries.insert(key, (val, t));
    }

    fn set_max_entries(&mut self, max_entries: usize) {
        self.max_entries = max_entries;
        if max_entries == 0 {
            self.entries.clear();
        } else {
            while self.entries.len() > max_entries {
                self.evict_oldest();
            }
        }
    }

    fn evict_oldest(&mut self) {
        if let Some(oldest_key) = self
            .entries
            .iter()
            .min_by_key(|(_, (_, last))| *last)
            .map(|(k, _)| k.clone())
        {
            self.entries.remove(&oldest_key);
        }
    }
}

/// Content-hashed BLAKE3 stage cache for 1D NMR processing with bounded LRU eviction.
#[derive(Debug)]
pub struct Pipeline1D {
    fft: FftCache,
    max_cache_entries: usize,
    td_cache: BoundedLru<[u8; 32], TdCacheEntry>,
    freq_cache: BoundedLru<[u8; 32], Arc<[Complex64]>>,
}

impl Default for Pipeline1D {
    fn default() -> Self {
        Self::with_max_cache_entries(DEFAULT_MAX_CACHE_ENTRIES)
    }
}

fn hash_fid(fid: &[Complex64]) -> [u8; 32] {
    let mut h = blake3::Hasher::new();
    let mut chunk = [0u8; 4096];
    for slice in fid.chunks(256) {
        let mut off = 0;
        for z in slice {
            chunk[off..off + 8].copy_from_slice(&z.re.to_le_bytes());
            chunk[off + 8..off + 16].copy_from_slice(&z.im.to_le_bytes());
            off += 16;
        }
        h.update(&chunk[..off]);
    }
    *h.finalize().as_bytes()
}

fn hash_real_slice(real: &[f64], imag: Option<&[f64]>) -> [u8; 32] {
    let mut h = blake3::Hasher::new();
    h.update(b"pdata_1r_v1");
    let mut chunk = [0u8; 4096];
    for slice in real.chunks(512) {
        let mut off = 0;
        for &v in slice {
            chunk[off..off + 8].copy_from_slice(&v.to_le_bytes());
            off += 8;
        }
        h.update(&chunk[..off]);
    }
    if let Some(im) = imag {
        h.update(b"1i");
        for slice in im.chunks(512) {
            let mut off = 0;
            for &v in slice {
                chunk[off..off + 8].copy_from_slice(&v.to_le_bytes());
                off += 8;
            }
            h.update(&chunk[..off]);
        }
    }
    *h.finalize().as_bytes()
}

fn hash_stage(parent: &[u8; 32], tag: &[u8], payload: &[u8]) -> [u8; 32] {
    let mut h = blake3::Hasher::new();
    h.update(parent);
    h.update(tag);
    h.update(payload);
    *h.finalize().as_bytes()
}

/// Upper bound on the 1D zero-fill size (`SI`): `2^26` complex points (1 GiB of `Complex64`),
/// far above any real 1D acquisition (TopSpin 1D `SI` tops out at a few million points).
const MAX_SI_POINTS: usize = 1 << 26;

/// `true` for 13C polarization-transfer experiments (DEPT-45/90/135, INEPT): the deuterated
/// solvent carbon carries no protons and is absent from these spectra, so solvent
/// auto-referencing can only lock onto an analyte peak. On the BMRB corpus that silently
/// shifted DEPT ppm axes by up to 2.5 ppm.
fn solvent_carbon_invisible(nucleus: &str, pulprog: &str) -> bool {
    let nuc = nucleus.trim().trim_matches(['<', '>']).to_ascii_uppercase();
    let p = pulprog.trim().to_ascii_lowercase();
    matches!(nuc.as_str(), "13C" | "C13") && (p.contains("dept") || p.contains("inept"))
}

/// `true` for `1H` spectra in `D2O` acquired with water suppression (presat / WATERGATE /
/// excitation sculpting): the HOD peak at ~4.77 ppm is suppressed or inverted, so attempting
/// `D2O` auto-referencing locks onto residual edges/artifacts (e.g. `-0.446 ppm` on `bmse000001_1H`).
fn d2o_water_suppressed(nucleus: &str, solvent: &str, pulprog: &str) -> bool {
    let nuc = nucleus.trim().trim_matches(['<', '>']).to_ascii_uppercase();
    matches!(nuc.as_str(), "1H" | "H1")
        && parse_solvent(solvent) == Some(Solvent::D2O)
        && is_presat_watergate_pulprog(pulprog)
}

/// Tighten `1H` singlet solvent search window to `±0.20 ppm` when calibrated `procs` metadata
/// is already present so nearby aromatic peaks (e.g. phenyl at 7.45 ppm in `CDCl3`) cannot
/// hijack the lock.
fn singlet_procs_window(has_procs: bool, nucleus: &str, solvent: &str) -> Option<f64> {
    if !has_procs {
        return None;
    }
    let nuc = nucleus.trim().trim_matches(['<', '>']).to_ascii_uppercase();
    if !matches!(nuc.as_str(), "1H" | "H1") {
        return None;
    }
    let sv = parse_solvent(solvent)?;
    let entry = solvent_entry(sv);
    if entry.h1_mult == SolventMultiplet::Singlet { Some(0.20) } else { None }
}

/// Half-open `[lo..hi)` bin range covering the presat/WATERGATE water region (`HOD ± 0.8 ppm`)
/// so `arPLS` zero-weights the suppressed water trench instead of dragging the baseline down.
fn presat_water_exclusion_range(
    acq: &spectra_io::AcquisitionParams,
    offset_ppm: f64,
    sw_hz: f64,
    sf_mhz: f64,
    n: usize,
) -> Option<(usize, usize)> {
    if !is_presat_watergate_pulprog(&acq.pulprog)
        || n < 16
        || !(sw_hz.is_finite() && sw_hz > 0.0)
        || !(sf_mhz.is_finite() && sf_mhz > 0.0)
        || !offset_ppm.is_finite()
    {
        return None;
    }
    let center = d2o_hod_ppm(acq.te_kelvin.unwrap_or(298.15));
    let lo_ppm = center - 0.8;
    let hi_ppm = center + 0.8;
    let sw_ppm = sw_hz / sf_mhz;
    let ppm_per_bin = sw_ppm / n as f64;
    let idx_hi_ppm = ((offset_ppm - hi_ppm) / ppm_per_bin).floor().max(0.0);
    let idx_lo_ppm = ((offset_ppm - lo_ppm) / ppm_per_bin).ceil().min((n - 1) as f64);
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let a = idx_hi_ppm as usize;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let b = (idx_lo_ppm as usize + 1).min(n);
    if a < b { Some((a, b)) } else { None }
}

/// Apply pipeline baseline correction, automatically using symmetric `|di|` outlier rejection
/// for phase-edited pulse programs (`DEPT-135`, `DEPTQ`, `APT`, `CRAPT`, `PEND`) unless the
/// caller explicitly chose `AsLs`, and zero-weighting presat/WATERGATE water trenches.
fn apply_pipeline_baseline(
    real: &mut [f64],
    acq: &spectra_io::AcquisitionParams,
    method: BaselineMethod,
    offset_ppm: f64,
    sw_hz: f64,
    sf_mhz: f64,
) -> (BaselineResult, bool) {
    if matches!(method, BaselineMethod::None) {
        return (BaselineResult { baseline: vec![0.0; real.len()], iterations: 0, lambda: 0.0 }, false);
    }
    let effective_method = if is_phase_edited_pulprog(&acq.pulprog) {
        match method {
            BaselineMethod::ArPls { lambda, ratio, max_iter } => {
                BaselineMethod::SymmetricArPls { lambda, ratio, max_iter }
            }
            other => other,
        }
    } else {
        method
    };
    let mask = presat_water_exclusion_range(acq, offset_ppm, sw_hz, sf_mhz, real.len());
    let exclude = mask.as_slice();
    let res = subtract_baseline_with_mask_in_place(real, effective_method, exclude);
    (res, true)
}

fn next_pow2_min(n: usize) -> usize {
    n.max(1).next_power_of_two()
}

impl Pipeline1D {
    /// Create a fresh 1D pipeline with empty BLAKE3 stage cache (bounded at
    /// [`DEFAULT_MAX_CACHE_ENTRIES`]) and FFT planner.
    #[must_use]
    pub fn new() -> Self {
        Self::with_max_cache_entries(DEFAULT_MAX_CACHE_ENTRIES)
    }

    /// Create a fresh 1D pipeline with a custom per-stage LRU cache entry cap.
    #[must_use]
    pub fn with_max_cache_entries(max_entries: usize) -> Self {
        Self {
            fft: FftCache::new(),
            max_cache_entries: max_entries,
            td_cache: BoundedLru::new(max_entries),
            freq_cache: BoundedLru::new(max_entries),
        }
    }

    /// Maximum number of cached entries retained per pipeline stage.
    #[must_use]
    pub fn max_cache_entries(&self) -> usize {
        self.max_cache_entries
    }

    /// Update the per-stage LRU cache cap, immediately evicting the oldest entries if shrunk.
    pub fn set_max_cache_entries(&mut self, max_entries: usize) {
        self.max_cache_entries = max_entries;
        self.td_cache.set_max_entries(max_entries);
        self.freq_cache.set_max_entries(max_entries);
    }

    /// Clear all memoized time-domain and frequency-domain stages.
    pub fn clear_caches(&mut self) {
        self.td_cache.clear();
        self.freq_cache.clear();
    }

    /// Number of memoized FID content hashes currently cached (always `0`: full-slice SIMD
    /// BLAKE3 hashing is computed directly on every call to eliminate sample-fingerprint
    /// collisions).
    #[must_use]
    pub fn cached_fid_hash_entries(&self) -> usize {
        0
    }

    /// Number of memoized time-domain stages currently cached.
    #[must_use]
    pub fn cached_td_entries(&self) -> usize {
        self.td_cache.len()
    }

    /// Number of memoized complex frequency-domain spectra currently cached.
    #[must_use]
    pub fn cached_freq_entries(&self) -> usize {
        self.freq_cache.len()
    }

    /// Process a [`Bruker1D`] experiment according to `recipe` using BLAKE3 stage memoization.
    ///
    /// When the experiment has no raw `fid` (`fid` empty) but provides a processed `pdata/<n>/1r`
    /// spectrum alongside `procs`, loads `1r` directly via the processed-`1r` fast path (bypassing
    /// digital-filter/EM/FFT/auto-phase when `1i` is absent while still supporting optional
    /// baseline correction, solvent referencing, and `MinMaxPyramid`).
    ///
    /// # Errors
    /// Returns [`NmrDspError::EmptyInput`] if both the FID and processed `1r` are empty, or
    /// [`NmrDspError::InvalidParameter`] if spectral width or observe frequency is non-positive.
    #[allow(clippy::too_many_lines)]
    pub fn process_bruker(
        &mut self,
        exp: &Bruker1D,
        recipe: &DspRecipe1D,
    ) -> Result<Processed1D, NmrDspError> {
        let fid_slice = if recipe.truncate_to_td { exp.fid_td() } else { &exp.fid };
        let positive_finite = |v: f64| v.is_finite() && v > 0.0;
        let acq = &exp.acqus;

        if fid_slice.is_empty() {
            let Some(proc_spec) = exp.processed.as_ref().filter(|p| !p.real.is_empty()) else {
                return Err(NmrDspError::EmptyInput { what: "fid" });
            };
            let pr = &proc_spec.procs;
            let sw_hz = pr.sw_p_hz;
            let sf_mhz = pr.sf;
            let init_offset_ppm = pr.offset_ppm;
            if !positive_finite(sw_hz) || !positive_finite(sf_mhz) || !init_offset_ppm.is_finite() {
                return Err(NmrDspError::InvalidParameter {
                    param: "SW_p/SF/OFFSET",
                    reason: format!(
                        "must be finite (SW_p, SF > 0) (got sw_hz={sw_hz}, sf_mhz={sf_mhz}, offset_ppm={init_offset_ppm})"
                    ),
                });
            }
            let n = proc_spec.real.len();
            if n > MAX_SI_POINTS {
                return Err(NmrDspError::InvalidParameter {
                    param: "SI",
                    reason: format!("processed 1r size must be <= {MAX_SI_POINTS} (got {n})"),
                });
            }
            let sw_ppm = sw_hz / sf_mhz;
            let has_1i = proc_spec.imag.as_ref().is_some_and(|im| im.len() == n);
            let raw_blake3 = hash_real_slice(&proc_spec.real, proc_spec.imag.as_deref());

            let freq_complex: Arc<[Complex64]> = if let Some(im) = proc_spec.imag.as_ref().filter(|v| v.len() == n) {
                Arc::from(
                    proc_spec
                        .real
                        .iter()
                        .zip(im.iter())
                        .map(|(&re, &im_v)| Complex64::new(re, im_v))
                        .collect::<Vec<_>>(),
                )
            } else {
                Arc::from(
                    proc_spec
                        .real
                        .iter()
                        .map(|&re| Complex64::new(re, 0.0))
                        .collect::<Vec<_>>(),
                )
            };

            // Bypass digital-filter / EM / FFT / auto-phase for processed 1r.
            // If `1i` is present and caller provided manual phase, apply it; otherwise keep
            // TopSpin's pre-phased `1r` directly with `ph0 = 0, ph1 = 0`.
            let (phase, mut real) = if has_1i {
                if let Some(p) = recipe.manual_phase {
                    (p, phase_real(&freq_complex, p))
                } else {
                    (PhaseParams::default(), proc_spec.real.clone())
                }
            } else {
                (PhaseParams::default(), proc_spec.real.clone())
            };

            let mut flags = 0u32;
            let (baseline, bl_applied) = apply_pipeline_baseline(
                &mut real,
                acq,
                recipe.baseline,
                init_offset_ppm,
                sw_hz,
                sf_mhz,
            );
            if bl_applied {
                flags |= NMR1_FLAG_BASELINE_APPLIED;
            }

            let mut offset_ppm = init_offset_ppm;
            let do_reference = recipe.auto_reference
                && !solvent_carbon_invisible(&acq.nuc1, &acq.pulprog)
                && !d2o_water_suppressed(&acq.nuc1, &acq.solvent, &acq.pulprog);
            let solvent_ref = if do_reference {
                let win_override = singlet_procs_window(true, &acq.nuc1, &acq.solvent);
                let sr = auto_reference_solvent_with_window(
                    &real,
                    offset_ppm,
                    sw_hz,
                    sf_mhz,
                    &acq.nuc1,
                    &acq.solvent,
                    acq.te_kelvin,
                    win_override,
                );
                if let Some(ref r) = sr {
                    offset_ppm += r.delta_ppm;
                    flags |= NMR1_FLAG_SOLVENT_REFERENCED;
                }
                sr
            } else {
                None
            };
            offset_ppm += recipe.manual_shift_delta_ppm;

            let stage_blake3 = hash_stage(
                &raw_blake3,
                b"pdata_final_v1",
                &[
                    phase.ph0_deg.to_le_bytes(),
                    phase.ph1_deg.to_le_bytes(),
                    offset_ppm.to_le_bytes(),
                ]
                .concat(),
            );
            let pyramid = Arc::new(MinMaxPyramid::build(&real));
            let digital_filter = DigitalFilterDecision {
                resolved_grpdly: 0.0,
                source_is_analog: true,
                impulse_peak_idx: 0,
                impulse_peak_mag: 0.0,
                head_mag_0: 0.0,
                baseopt_already_shifted: false,
                effective_grpdly: 0.0,
            };

            return Ok(Processed1D {
                raw_blake3,
                stage_blake3,
                freq_complex,
                real: Arc::from(real),
                pyramid,
                offset_ppm,
                sw_ppm,
                sw_hz,
                sf_mhz,
                digital_filter,
                dc_report: None,
                phase,
                auto_phase: None,
                baseline,
                solvent_ref,
                nmr1_flags: flags,
                cache_hits: 0,
            });
        }

        // `f64::from_str` accepts `nan`/`inf`, so a corrupted acqus can carry non-finite values
        // that a plain `<= 0.0` check lets through (NaN compares false) -> NaN ppm axis.
        if !positive_finite(acq.sw_hz) || !positive_finite(acq.bf1) {
            return Err(NmrDspError::InvalidParameter {
                param: "SW_h/BF1",
                reason: format!(
                    "must be finite and > 0 (got sw_hz={}, bf1={})",
                    acq.sw_hz, acq.bf1
                ),
            });
        }

        let (init_offset_ppm, sw_hz, sf_mhz) = if let Some(pr) = exp.procs() {
            (pr.offset_ppm, pr.sw_p_hz, pr.sf)
        } else {
            let (left, _) = acq.raw_ppm_limits();
            (left, acq.sw_hz, acq.bf1)
        };
        if !positive_finite(sw_hz) || !positive_finite(sf_mhz) || !init_offset_ppm.is_finite() {
            return Err(NmrDspError::InvalidParameter {
                param: "SW_p/SF/OFFSET",
                reason: format!(
                    "must be finite (SW_p, SF > 0) (got sw_hz={sw_hz}, sf_mhz={sf_mhz}, offset_ppm={init_offset_ppm})"
                ),
            });
        }
        let sw_ppm = sw_hz / sf_mhz;

        // Direct SIMD BLAKE3 over the full FID slice (< 0.1 ms for 64K points), completely
        // eliminating interior-mutation hash collisions.
        let raw_blake3 = hash_fid(fid_slice);
        let mut cache_hits = 0usize;

        // Stage 1: Digital filter decision + Mode A removal + DC offset + FCOR
        let decision = analyze_digital_filter(acq, fid_slice);
        let mut td_params = Vec::with_capacity(64);
        td_params.push(match recipe.digital_filter {
            DigitalFilterMode::ModeAConvdtaTruncate => 1,
            DigitalFilterMode::ModeAConvdtaExact => 2,
            DigitalFilterMode::ModeBTopSpinPostFft => 3,
            DigitalFilterMode::None => 0,
        });
        td_params.push(u8::from(recipe.dc_offset));
        td_params.push(u8::from(recipe.dc_guarded));
        td_params.push(u8::from(recipe.fcor.is_some()));
        td_params.extend_from_slice(&recipe.fcor.unwrap_or(0.0).to_bits().to_le_bytes());
        td_params.extend_from_slice(&acq.digmod.to_le_bytes());
        td_params.extend_from_slice(&acq.dspfvs.to_le_bytes());
        td_params.extend_from_slice(&acq.decim.to_le_bytes());
        td_params.push(u8::from(acq.grpdly.is_some()));
        td_params.extend_from_slice(&acq.grpdly.unwrap_or(0.0).to_bits().to_le_bytes());
        td_params.push(u8::from(decision.baseopt_already_shifted));
        td_params.extend_from_slice(&decision.effective_grpdly.to_bits().to_le_bytes());
        let td_key = hash_stage(&raw_blake3, b"td_v2", &td_params);

        let (td_cleaned, df_decision, dc_report) = if let Some(cached) = self.td_cache.get(&td_key) {
            cache_hits += 1;
            cached.clone()
        } else {
            let mut work = match recipe.digital_filter {
                DigitalFilterMode::ModeAConvdtaTruncate => {
                    remove_digital_filter_convdta(fid_slice, decision.effective_grpdly, true, &mut self.fft)
                }
                DigitalFilterMode::ModeAConvdtaExact => {
                    remove_digital_filter_convdta(fid_slice, decision.effective_grpdly, false, &mut self.fft)
                }
                DigitalFilterMode::ModeBTopSpinPostFft | DigitalFilterMode::None => fid_slice.to_vec(),
            };
            let dc_rep = if recipe.dc_offset {
                Some(remove_dc_offset(&mut work, recipe.dc_guarded))
            } else {
                None
            };
            if let Some(fcor) = recipe.fcor
                && !matches!(recipe.digital_filter, DigitalFilterMode::ModeBTopSpinPostFft) {
                    apply_first_point_scale(&mut work, fcor);
                }
            let arc: Arc<[Complex64]> = Arc::from(work);
            self.td_cache.insert(td_key, (arc.clone(), decision, dc_rep));
            (arc, decision, dc_rep)
        };

        // Stage 2: Apodization + Zero-Fill + Bruker-ordered f64 FFT (+ Mode B post-FFT phase)
        let si = recipe
            .zero_fill_size
            .or_else(|| exp.procs().map(|p| p.si))
            .unwrap_or_else(|| next_pow2_min(td_cleaned.len().saturating_mul(2)));
        // `SI` comes from an untrusted `procs` file (or the recipe): `0` yields an empty spectrum
        // and a hostile `SI = 2^40` aborts the process on allocation failure.
        if si == 0 || si > MAX_SI_POINTS {
            return Err(NmrDspError::InvalidParameter {
                param: "SI",
                reason: format!("zero-fill size must be in 1..={MAX_SI_POINTS} (got {si})"),
            });
        }
        let mut freq_params = Vec::with_capacity(32);
        freq_params.extend_from_slice(&(si as u64).to_le_bytes());
        freq_params.extend_from_slice(&acq.sw_hz.to_le_bytes());
        match recipe.apodization {
            Apodization::None => freq_params.push(0),
            Apodization::Em { lb_hz } => {
                freq_params.push(1);
                freq_params.extend_from_slice(&lb_hz.to_le_bytes());
            }
            Apodization::Gm { lb_hz, gb } => {
                freq_params.push(2);
                freq_params.extend_from_slice(&lb_hz.to_le_bytes());
                freq_params.extend_from_slice(&gb.to_le_bytes());
            }
            Apodization::Sine { ssb } => {
                freq_params.push(3);
                freq_params.extend_from_slice(&ssb.to_le_bytes());
            }
            Apodization::Qsine { ssb } => {
                freq_params.push(4);
                freq_params.extend_from_slice(&ssb.to_le_bytes());
            }
            Apodization::Traf { lb_hz } => {
                freq_params.push(5);
                freq_params.extend_from_slice(&lb_hz.to_le_bytes());
            }
        }
        let freq_key = hash_stage(&td_key, b"freq_v1", &freq_params);

        let freq_complex = if let Some(cached) = self.freq_cache.get(&freq_key) {
            cache_hits += 1;
            cached.clone()
        } else {
            let mut work = td_cleaned.to_vec();
            apply_apodization(&mut work, acq.sw_hz, recipe.apodization);
            let mut spec = self.fft.bruker_spectrum(&work, si);
            if matches!(recipe.digital_filter, DigitalFilterMode::ModeBTopSpinPostFft) {
                apply_post_fft_group_delay_phase(&mut spec, df_decision.effective_grpdly);
            }
            let arc: Arc<[Complex64]> = Arc::from(spec);
            self.freq_cache.insert(freq_key, arc.clone());
            arc
        };

        // Stage 3: Phasing (manual or auto-dispatched high-pass ACME / wing-symmetry)
        let mut flags = 0u32;
        let (phase, auto_phase_res) = if let Some(p) = recipe.manual_phase {
            (p, None)
        } else {
            let cfg = AutoPhaseConfig {
                pulprog: acq.pulprog.clone(),
                solvent: acq.solvent.clone(),
                temp_k: acq.te_kelvin,
                offset_ppm: init_offset_ppm,
                sw_hz,
                sf_mhz,
                pivot_frac: 0.0,
                force_method: None,
                water_mask_ppm: None,
            };
            let res = auto_phase(&freq_complex, &cfg);
            flags |= NMR1_FLAG_AUTO_PHASED;
            (res.params, Some(res))
        };

        let mut real = phase_real(&freq_complex, phase);

        // Stage 4: Baseline correction (arPLS default; symmetric on phase-edited pulprogs,
        // water-masked on presat/WATERGATE pulprogs)
        let (baseline, bl_applied) = apply_pipeline_baseline(
            &mut real,
            acq,
            recipe.baseline,
            init_offset_ppm,
            sw_hz,
            sf_mhz,
        );
        if bl_applied {
            flags |= NMR1_FLAG_BASELINE_APPLIED;
        }

        // Stage 5: Solvent auto-referencing (Fulmer 2010 / Gottlieb 1997)
        let mut offset_ppm = init_offset_ppm;
        let do_reference = recipe.auto_reference
            && !solvent_carbon_invisible(&acq.nuc1, &acq.pulprog)
            && !d2o_water_suppressed(&acq.nuc1, &acq.solvent, &acq.pulprog);
        let solvent_ref = if do_reference {
            let win_override = singlet_procs_window(exp.procs().is_some(), &acq.nuc1, &acq.solvent);
            let sr = auto_reference_solvent_with_window(
                &real,
                offset_ppm,
                sw_hz,
                sf_mhz,
                &acq.nuc1,
                &acq.solvent,
                acq.te_kelvin,
                win_override,
            );
            if let Some(ref r) = sr {
                offset_ppm += r.delta_ppm;
                flags |= NMR1_FLAG_SOLVENT_REFERENCED;
            }
            sr
        } else {
            None
        };
        offset_ppm += recipe.manual_shift_delta_ppm;

        let stage_blake3 = hash_stage(
            &freq_key,
            b"final_v1",
            &[
                phase.ph0_deg.to_le_bytes(),
                phase.ph1_deg.to_le_bytes(),
                offset_ppm.to_le_bytes(),
            ]
            .concat(),
        );
        let pyramid = Arc::new(MinMaxPyramid::build(&real));

        Ok(Processed1D {
            raw_blake3,
            stage_blake3,
            freq_complex,
            real: Arc::from(real),
            pyramid,
            offset_ppm,
            sw_ppm,
            sw_hz,
            sf_mhz,
            digital_filter: df_decision,
            dc_report,
            phase,
            auto_phase: auto_phase_res,
            baseline,
            solvent_ref,
            nmr1_flags: flags,
            cache_hits,
        })
    }
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;

    use super::*;

    fn bmrb_fixture(id: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/oracle/fixtures/bmrb")
            .join(id)
    }

    #[test]
    fn pipeline_bounded_lru_and_cached_fid_hash_never_exceed_cap() {
        let exp = Bruker1D::read(bmrb_fixture("bmse000001_1H")).unwrap();
        let mut pipe = Pipeline1D::with_max_cache_entries(3);
        assert_eq!(pipe.max_cache_entries(), 3);

        // Process with 8 distinct apodization LBs -> freq_cache must stay capped at 3,
        // while td_cache and fid_hash_cache stay at 1 (reused on every slider update!).
        for step in 0..8 {
            let recipe = DspRecipe1D {
                apodization: Apodization::Em { lb_hz: 0.2 + 0.1 * step as f64 },
                manual_phase: Some(PhaseParams::default()),
                baseline: BaselineMethod::None,
                auto_reference: false,
                ..DspRecipe1D::default()
            };
            let proc = pipe.process_bruker(&exp, &recipe).unwrap();
            if step > 0 {
                assert_eq!(proc.cache_hits, 1, "td_cache must hit on every apodization slider drag");
            }
            assert!(pipe.cached_freq_entries() <= 3);
            assert_eq!(pipe.cached_td_entries(), 1);
            assert_eq!(pipe.cached_fid_hash_entries(), 0);
        }

        // Most recent 3 LBs (steps 5, 6, 7) must still be in freq_cache (cache_hits == 2),
        // while oldest (step 0) was evicted (cache_hits == 1).
        let recent_recipe = DspRecipe1D {
            apodization: Apodization::Em { lb_hz: 0.2 + 0.1 * 6.0 },
            manual_phase: Some(PhaseParams::default()),
            baseline: BaselineMethod::None,
            auto_reference: false,
            ..DspRecipe1D::default()
        };
        let hit_recent = pipe.process_bruker(&exp, &recent_recipe).unwrap();
        assert_eq!(hit_recent.cache_hits, 2, "recent entry must remain in LRU cache");

        let evicted_recipe = DspRecipe1D {
            apodization: Apodization::Em { lb_hz: 0.2 },
            manual_phase: Some(PhaseParams::default()),
            baseline: BaselineMethod::None,
            auto_reference: false,
            ..DspRecipe1D::default()
        };
        let miss_old = pipe.process_bruker(&exp, &evicted_recipe).unwrap();
        assert_eq!(miss_old.cache_hits, 1, "oldest entry must have been evicted by LRU");

        // Shrinking cap immediately evicts excess entries.
        pipe.set_max_cache_entries(1);
        assert_eq!(pipe.cached_freq_entries(), 1);
        pipe.clear_caches();
        assert_eq!(pipe.cached_freq_entries(), 0);
        assert_eq!(pipe.cached_td_entries(), 0);
        assert_eq!(pipe.cached_fid_hash_entries(), 0);
    }

    #[test]
    fn chunked_hash_fid_matches_elementwise_blake3() {
        let fid: Vec<Complex64> = (0..1027)
            .map(|i| Complex64::new((i as f64 * 0.37).sin(), (i as f64 * 0.71).cos()))
            .collect();
        let mut expected = blake3::Hasher::new();
        for z in &fid {
            expected.update(&z.re.to_le_bytes());
            expected.update(&z.im.to_le_bytes());
        }
        assert_eq!(hash_fid(&fid), *expected.finalize().as_bytes());
    }
}

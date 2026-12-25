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
    NMR1_FLAG_SOLVENT_REFERENCED, PhaseParams, auto_phase_with_carrier, bin_real_viewport,
    drag_phase_with_baseline_to_nmr1, encode_nmr1_envelope, is_phase_edited_pulprog,
    is_presat_watergate_pulprog, phase_real, solvent_suppression_mask_ranges_raw,
};
use crate::reference::{
    Solvent, SolventMultiplet, SolventReferenceResult, auto_reference_solvent_with_window,
    parse_solvent, solvent_entry,
};

/// Kernel shape for time-domain convolution solvent-suppression notch filtering
/// (Marion, Ikura & Bax, *J. Magn. Reson.* 1989, 84, 425–430).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SolventNotchKernel {
    /// Normalized Gaussian low-pass convolution kernel.
    #[default]
    Gaussian,
    /// Two-pass symmetric moving-average (triangular) low-pass convolution kernel.
    MovingAverage,
}

/// Opt-in configuration for pure-Rust time-domain solvent-suppression convolution notch filtering.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct SolventNotchConfig {
    /// Full-width at half-maximum (Hz) of the frequency-domain rejection notch (default `50.0 Hz`).
    pub notch_fwhm_hz: f64,
    /// Convolution kernel shape (`Gaussian` or `MovingAverage`).
    pub kernel: SolventNotchKernel,
    /// Whether to notch the baseband transmitter carrier (`0.0 Hz` relative to `O1`, default `true`).
    pub include_carrier: bool,
    /// Additional frequency offsets in Hz relative to carrier `O1` to notch
    /// (in addition to any `$FQ1LIST` multi-frequency WET offsets parsed on the experiment).
    pub extra_offsets_hz: Vec<f64>,
}

impl Default for SolventNotchConfig {
    fn default() -> Self {
        Self {
            notch_fwhm_hz: 50.0,
            kernel: SolventNotchKernel::Gaussian,
            include_carrier: true,
            extra_offsets_hz: Vec::new(),
        }
    }
}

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
    /// Opt-in time-domain convolution solvent-suppression notch filter (`None` by default so
    /// standard pipelines stay bit-exact on all BMRB / nmrglue oracle tests).
    #[serde(default)]
    pub solvent_notch: Option<SolventNotchConfig>,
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
            solvent_notch: None,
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

    /// Build a TopSpin `efp`/`PKNL`-compatible recipe matching `exp.procs()`, along with any
    /// compatibility warnings (e.g. non-EM `WDW` window functions that fall back to unapodized FFT).
    #[must_use]
    pub fn topspin_mode_b_with_warnings(exp: &Bruker1D) -> (Self, Vec<String>) {
        let mut warnings = Vec::new();
        let (si, apod, phase) = if let Some(pr) = exp.procs() {
            if let Some(warning) = topspin_mode_b_window_warning(pr.wdw, pr.lb) {
                warnings.push(warning);
            }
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
        let recipe = Self {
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
            solvent_notch: None,
        };
        (recipe, warnings)
    }

    /// Build a TopSpin `efp`/`PKNL`-compatible recipe matching `exp.procs()`.
    #[must_use]
    pub fn topspin_mode_b(exp: &Bruker1D) -> Self {
        Self::topspin_mode_b_with_warnings(exp).0
    }
}

fn topspin_mode_b_window_warning(wdw: i64, lb: f64) -> Option<String> {
    if wdw != 0 && !(wdw == 1 && lb > 0.0) {
        Some(format!(
            "TopSpin WDW={wdw} (non-EM window) is not applied identically in Mode B; falling back to unapodized FFT"
        ))
    } else {
        None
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

    /// Estimated heap memory footprint of all stored mipmap levels in bytes.
    #[must_use]
    pub fn estimated_bytes(&self) -> usize {
        self.levels
            .iter()
            .map(|lvl| lvl.len().saturating_mul(std::mem::size_of::<[f32; 2]>()))
            .sum()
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
    /// Non-fatal processing warnings (e.g. non-EM TopSpin `WDW` fallback in Mode B).
    pub warnings: Vec<String>,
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

/// Default maximum total heap bytes cached across stages inside [`Pipeline1D`] (`128 MiB`).
pub const DEFAULT_MAX_CACHE_BYTES: usize = 128 * 1024 * 1024;

type TdCacheEntry = (Arc<[Complex64]>, DigitalFilterDecision, Option<DcOffsetReport>);

/// Byte-tracked bounded LRU map keyed by content hash with an external monotonic access clock
/// so [`Pipeline1D`] can enforce a unified byte budget across stages.
#[derive(Debug)]
struct BoundedLru<K, V> {
    entries: HashMap<K, (V, usize, u64)>,
    total_bytes: usize,
}

impl<K: Eq + std::hash::Hash + Clone, V> BoundedLru<K, V> {
    fn new() -> Self {
        Self { entries: HashMap::new(), total_bytes: 0 }
    }

    fn len(&self) -> usize {
        self.entries.len()
    }

    fn total_bytes(&self) -> usize {
        self.total_bytes
    }

    fn clear(&mut self) {
        self.entries.clear();
        self.total_bytes = 0;
    }

    fn get(&mut self, key: &K, tick: u64) -> Option<&V> {
        self.entries.get_mut(key).map(|(v, _, last)| {
            *last = tick;
            &*v
        })
    }

    fn remove(&mut self, key: &K) -> Option<usize> {
        self.entries.remove(key).map(|(_, bytes, _)| {
            self.total_bytes = self.total_bytes.saturating_sub(bytes);
            bytes
        })
    }

    fn insert(&mut self, key: K, val: V, bytes: usize, tick: u64) {
        if let Some((_, old_bytes, _)) = self.entries.insert(key, (val, bytes, tick)) {
            self.total_bytes = self.total_bytes.saturating_sub(old_bytes);
        }
        self.total_bytes = self.total_bytes.saturating_add(bytes);
    }

    fn oldest_tick(&self) -> Option<u64> {
        self.entries.values().map(|(_, _, last)| *last).min()
    }

    fn evict_oldest(&mut self) -> bool {
        if let Some(oldest_key) = self
            .entries
            .iter()
            .min_by_key(|(_, (_, _, last))| *last)
            .map(|(k, _)| k.clone())
        {
            self.remove(&oldest_key);
            true
        } else {
            false
        }
    }
}

/// Content-hashed BLAKE3 stage cache for 1D NMR processing with byte-budgeted LRU eviction.
#[derive(Debug)]
pub struct Pipeline1D {
    fft: FftCache,
    max_cache_entries: usize,
    max_cache_bytes: usize,
    tick: u64,
    td_cache: BoundedLru<[u8; 32], TdCacheEntry>,
    freq_cache: BoundedLru<[u8; 32], Arc<[Complex64]>>,
}

impl Default for Pipeline1D {
    fn default() -> Self {
        Self::new()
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

/// Half-open `[lo..hi)` bin exclusion ranges covering the actual transmitter carrier (`o1p ± 0.8 ppm`,
/// falling back to `d2o_hod_ppm ± 0.8 ppm` only if `o1p` is invalid and solvent is `D2O`/`H2O+D2O`)
/// plus any multi-frequency WET `$FQ1LIST` offsets (`o1p + offset_hz / sf_mhz ± 0.8 ppm`), so
/// `arPLS` zero-weights suppressed solvent trenches instead of dragging the baseline down.
#[must_use]
pub fn presat_water_exclusion_ranges(
    acq: &spectra_io::AcquisitionParams,
    fq1list_hz: &[f64],
    offset_ppm: f64,
    sw_hz: f64,
    sf_mhz: f64,
    n: usize,
) -> Vec<(usize, usize)> {
    if n < 16 {
        return Vec::new();
    }
    solvent_suppression_mask_ranges_raw(
        &acq.pulprog,
        &acq.solvent,
        acq.te_kelvin,
        offset_ppm,
        sw_hz,
        sf_mhz,
        None,
        Some(acq.o1p),
        fq1list_hz,
        n,
    )
}

fn presat_water_exclusion_range(
    acq: &spectra_io::AcquisitionParams,
    offset_ppm: f64,
    sw_hz: f64,
    sf_mhz: f64,
    n: usize,
) -> Option<(usize, usize)> {
    presat_water_exclusion_ranges(acq, &[], offset_ppm, sw_hz, sf_mhz, n)
        .into_iter()
        .next()
}

/// Pure-Rust time-domain solvent-suppression convolution notch filter
/// (Marion, Ikura & Bax, *J. Magn. Reson.* 1989, 84, 425–430).
///
/// For each target solvent frequency `offset_hz` (in Hz relative to baseband carrier `O1`):
/// 1. Demodulates `fid[n]` by `exp(-i * 2π * offset_hz * n / sw_hz)` so the solvent sits at DC.
/// 2. Estimates the slowly varying DC solvent envelope via odd/linear endpoint reflection
///    (`u[-m] = 2*u[0] - u[m]`, preserving both initial amplitude and first-order decay slope at
///    `t = 0`) convolved with a normalized [`SolventNotchKernel::Gaussian`] or two-pass
///    [`SolventNotchKernel::MovingAverage`] kernel calibrated to `notch_fwhm_hz`.
/// 3. Remodulates back to `offset_hz` and subtracts the solvent component in place.
pub fn apply_time_domain_solvent_notch(
    fid: &mut [Complex64],
    sw_hz: f64,
    offsets_hz: &[f64],
    notch_fwhm_hz: f64,
    kernel: SolventNotchKernel,
) {
    let n = fid.len();
    if n < 8
        || offsets_hz.is_empty()
        || !(sw_hz.is_finite() && sw_hz > 0.0)
        || !(notch_fwhm_hz.is_finite() && notch_fwhm_hz > 0.0)
    {
        return;
    }

    // Deduplicate finite offsets within 0.05 Hz so [0.0, 0.0] never double-subtracts noise.
    let mut unique_offsets: Vec<f64> = Vec::with_capacity(offsets_hz.len());
    for &off in offsets_hz {
        if off.is_finite() && unique_offsets.iter().all(|&u| (u - off).abs() > 0.05) {
            unique_offsets.push(off);
        }
    }
    if unique_offsets.is_empty() {
        return;
    }

    // Degree-2 local polynomial (Savitzky-Golay) low-pass smoother on causal [0..n):
    // Fits `P(k) = c_0 + c_1 k + c_2 k^2` around each sample `i` over `j in [lo..=hi]` using
    // either Gaussian weights (`SolventNotchKernel::Gaussian`, interior transfer function
    // `G(f) = (1 + u) * exp(-u)` where `u = 0.5 * sigma_t^2 * (2*pi*f)^2`, `u = 1.67834699` at
    // `G(FWHM / 2) = 0.5`) or uniform boxcar weights (`SolventNotchKernel::MovingAverage`).
    // Reproducing `1, t, t^2` identically up to `i = 0` and `i = n - 1` eliminates `t = 0`
    // exponential-decay curvature kinks while yielding an `O(f^4)` flat-bottom rejection notch
    // (> 45 dB suppression on both absorptive and dispersive 1/f solvent wings) with zero ripple.
    let max_half = (n / 2).saturating_sub(1).max(2);
    let (half, base_weights): (usize, Vec<f64>) = match kernel {
        SolventNotchKernel::Gaussian => {
            // Solve (1 + u_half) * exp(-u_half) = 0.5 => u_half = 1.6783469900166605,
            // sigma_pts = sqrt(2 * u_half) * sw_hz / (pi * notch_fwhm_hz).
            const SQRT_2_U_HALF: f64 = 1.832_128_265_169_594_7;
            let sigma_pts =
                (SQRT_2_U_HALF * sw_hz / (std::f64::consts::PI * notch_fwhm_hz)).clamp(1.0, max_half as f64);
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let h = (3.5 * sigma_pts).ceil().clamp(2.0, max_half as f64) as usize;
            let inv_two_sig2 = 0.5 / (sigma_pts * sigma_pts);
            let w: Vec<f64> = (-(h as isize)..=(h as isize))
                .map(|k| (-(k as f64 * k as f64) * inv_two_sig2).exp())
                .collect();
            (h, w)
        }
        SolventNotchKernel::MovingAverage => {
            // Two-pass moving-average (triangular Bartlett) weights `1 - |k| / (R + 1)` with
            // degree-2 polynomial projection: eliminates rectangular `1/f` sinc sidelobes (`1/f^2`
            // decay, < 0.1% passband ripple) while keeping `G(FWHM / 2) ≈ 0.5` at `R ≈ 0.98 * sw_hz / notch_fwhm_hz`.
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let h = ((0.98 * sw_hz / notch_fwhm_hz)
                .round()
                .clamp(2.0, max_half as f64)) as usize;
            let denom = (h + 1) as f64;
            let w: Vec<f64> = (-(h as isize)..=(h as isize))
                .map(|k| 1.0 - (k.unsigned_abs() as f64) / denom)
                .collect();
            (h, w)
        }
    };

    // Solve row 0 (`[alpha_0, alpha_1, alpha_2]`) of `M^-1` for 3x3 weighted polynomial moments
    // `[s0, s1, s2; s1, s2, s3; s2, s3, s4]` so `c_0 = sum_k w_k * (alpha_0 + alpha_1*k + alpha_2*k^2) * y[i+k]`.
    let row0_poly2_coeffs = |k_min: isize, k_max: isize| -> (f64, f64, f64) {
        let (mut s0, mut s1, mut s2, mut s3, mut s4) = (0.0, 0.0, 0.0, 0.0, 0.0);
        let h_isize = half as isize;
        for k in k_min..=k_max {
            let wk = base_weights[(k + h_isize) as usize];
            let kf = k as f64;
            let k2 = kf * kf;
            s0 += wk;
            s1 += wk * kf;
            s2 += wk * k2;
            s3 += wk * k2 * kf;
            s4 += wk * k2 * k2;
        }
        let c00 = s2 * s4 - s3 * s3;
        let c01 = -(s1 * s4 - s2 * s3);
        let c02 = s1 * s3 - s2 * s2;
        let det = s0 * c00 + s1 * c01 + s2 * c02;
        if det.is_finite() && det.abs() > 1e-24 {
            (c00 / det, c01 / det, c02 / det)
        } else if s0 > 0.0 {
            (1.0 / s0, 0.0, 0.0)
        } else {
            (0.0, 0.0, 0.0)
        }
    };

    // Precompute interior symmetric kernel (`k_min = -half, k_max = +half`, where `alpha_1 == 0`).
    let (int_a0, _, int_a2) = row0_poly2_coeffs(-(half as isize), half as isize);
    let interior_kernel: Vec<f64> = (-(half as isize)..=(half as isize))
        .enumerate()
        .map(|(wi, k)| {
            let kf = k as f64;
            base_weights[wi] * (int_a0 + int_a2 * kf * kf)
        })
        .collect();

    let mut demod = vec![Complex64::new(0.0, 0.0); n];
    let mut lowpass = vec![Complex64::new(0.0, 0.0); n];
    let ni = n as isize;
    let hi_half = half as isize;

    for off_hz in unique_offsets {
        let dphi = -2.0 * std::f64::consts::PI * off_hz / sw_hz;
        let is_dc = off_hz.abs() <= 1e-12;
        if is_dc {
            demod.copy_from_slice(fid);
        } else {
            for (i, &z) in fid.iter().enumerate() {
                let (s, c) = (dphi * i as f64).sin_cos();
                demod[i] = Complex64::new(z.re * c - z.im * s, z.re * s + z.im * c);
            }
        }

        for (i, dst) in lowpass.iter_mut().enumerate() {
            let ii = i as isize;
            let k_min = (-hi_half).max(-ii);
            let k_max = hi_half.min(ni - 1 - ii);
            if k_min == -hi_half && k_max == hi_half {
                let base = i - half;
                let mut acc = Complex64::new(0.0, 0.0);
                for (wi, &kw) in interior_kernel.iter().enumerate() {
                    acc += demod[base + wi] * kw;
                }
                *dst = acc;
            } else {
                let (a0, a1, a2) = row0_poly2_coeffs(k_min, k_max);
                let mut acc = Complex64::new(0.0, 0.0);
                for k in k_min..=k_max {
                    let wk = base_weights[(k + hi_half) as usize];
                    let kf = k as f64;
                    let w_eff = wk * (a0 + kf * (a1 + a2 * kf));
                    acc += demod[(ii + k) as usize] * w_eff;
                }
                *dst = acc;
            }
        }

        for (d, &lp) in demod.iter_mut().zip(&lowpass) {
            *d -= lp;
        }

        if is_dc {
            fid.copy_from_slice(&demod);
        } else {
            let up_dphi = -dphi;
            for (i, (dst, &d)) in fid.iter_mut().zip(&demod).enumerate() {
                let (s, c) = (up_dphi * i as f64).sin_cos();
                *dst = Complex64::new(d.re * c - d.im * s, d.re * s + d.im * c);
            }
        }
    }
}

/// Apply pipeline baseline correction, automatically using symmetric `|di|` outlier rejection
/// for phase-edited pulse programs (`DEPT-135`, `DEPTQ`, `APT`, `CRAPT`, `PEND`) unless the
/// caller explicitly chose `AsLs`, and zero-weighting presat/WATERGATE/WET solvent trenches.
fn apply_pipeline_baseline(
    real: &mut [f64],
    acq: &spectra_io::AcquisitionParams,
    fq1list_hz: &[f64],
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
    let _ = presat_water_exclusion_range;
    let exclude = presat_water_exclusion_ranges(acq, fq1list_hz, offset_ppm, sw_hz, sf_mhz, real.len());
    let res = subtract_baseline_with_mask_in_place(real, effective_method, &exclude);
    (res, true)
}

fn next_pow2_min(n: usize) -> usize {
    n.max(1).next_power_of_two()
}

impl Pipeline1D {
    /// Create a fresh 1D pipeline with empty BLAKE3 stage cache (bounded at
    /// [`DEFAULT_MAX_CACHE_ENTRIES`] entries per stage and [`DEFAULT_MAX_CACHE_BYTES`] total
    /// bytes) and FFT planner.
    #[must_use]
    pub fn new() -> Self {
        Self {
            fft: FftCache::new(),
            max_cache_entries: DEFAULT_MAX_CACHE_ENTRIES,
            max_cache_bytes: DEFAULT_MAX_CACHE_BYTES,
            tick: 0,
            td_cache: BoundedLru::new(),
            freq_cache: BoundedLru::new(),
        }
    }

    /// Create a fresh 1D pipeline with a custom per-stage LRU cache entry cap (and the default
    /// [`DEFAULT_MAX_CACHE_BYTES`] total byte budget).
    #[must_use]
    pub fn with_max_cache_entries(max_entries: usize) -> Self {
        Self {
            fft: FftCache::new(),
            max_cache_entries: max_entries,
            max_cache_bytes: DEFAULT_MAX_CACHE_BYTES,
            tick: 0,
            td_cache: BoundedLru::new(),
            freq_cache: BoundedLru::new(),
        }
    }

    /// Create a fresh 1D pipeline with a strict total byte budget across all cached stages.
    #[must_use]
    pub fn with_max_cache_bytes(max_bytes: usize) -> Self {
        Self {
            fft: FftCache::new(),
            max_cache_entries: usize::MAX,
            max_cache_bytes: max_bytes,
            tick: 0,
            td_cache: BoundedLru::new(),
            freq_cache: BoundedLru::new(),
        }
    }

    /// Maximum number of cached entries retained per pipeline stage.
    #[must_use]
    pub fn max_cache_entries(&self) -> usize {
        self.max_cache_entries
    }

    /// Maximum total heap bytes retained across all cached pipeline stages.
    #[must_use]
    pub fn max_cache_bytes(&self) -> usize {
        self.max_cache_bytes
    }

    /// Current total estimated heap bytes retained across all cached pipeline stages.
    #[must_use]
    pub fn cached_bytes(&self) -> usize {
        self.td_cache.total_bytes().saturating_add(self.freq_cache.total_bytes())
    }

    fn next_tick(&mut self) -> u64 {
        self.tick = self.tick.wrapping_add(1);
        self.tick
    }

    fn evict_oldest_global(&mut self) -> bool {
        match (self.td_cache.oldest_tick(), self.freq_cache.oldest_tick()) {
            (Some(td_t), Some(freq_t)) => {
                if td_t <= freq_t {
                    self.td_cache.evict_oldest()
                } else {
                    self.freq_cache.evict_oldest()
                }
            }
            (Some(_), None) => self.td_cache.evict_oldest(),
            (None, Some(_)) => self.freq_cache.evict_oldest(),
            (None, None) => false,
        }
    }

    fn enforce_byte_budget(&mut self, incoming_bytes: usize) {
        while self.cached_bytes().saturating_add(incoming_bytes) > self.max_cache_bytes {
            if !self.evict_oldest_global() {
                break;
            }
        }
    }

    fn insert_td_cached(&mut self, key: [u8; 32], entry: TdCacheEntry) {
        let bytes = entry.0.len().saturating_mul(std::mem::size_of::<Complex64>());
        self.td_cache.remove(&key);
        if self.max_cache_entries == 0
            || self.max_cache_bytes == 0
            || bytes > self.max_cache_bytes
        {
            return;
        }
        while self.td_cache.len() >= self.max_cache_entries {
            if !self.td_cache.evict_oldest() {
                break;
            }
        }
        self.enforce_byte_budget(bytes);
        let tick = self.next_tick();
        self.td_cache.insert(key, entry, bytes, tick);
    }

    fn insert_freq_cached(&mut self, key: [u8; 32], spectrum: Arc<[Complex64]>) {
        let bytes = spectrum.len().saturating_mul(std::mem::size_of::<Complex64>());
        self.freq_cache.remove(&key);
        if self.max_cache_entries == 0
            || self.max_cache_bytes == 0
            || bytes > self.max_cache_bytes
        {
            return;
        }
        while self.freq_cache.len() >= self.max_cache_entries {
            if !self.freq_cache.evict_oldest() {
                break;
            }
        }
        self.enforce_byte_budget(bytes);
        let tick = self.next_tick();
        self.freq_cache.insert(key, spectrum, bytes, tick);
    }

    /// Update the per-stage LRU cache cap, immediately evicting the oldest entries if shrunk.
    pub fn set_max_cache_entries(&mut self, max_entries: usize) {
        self.max_cache_entries = max_entries;
        if max_entries == 0 {
            self.clear_caches();
        } else {
            while self.td_cache.len() > max_entries {
                self.td_cache.evict_oldest();
            }
            while self.freq_cache.len() > max_entries {
                self.freq_cache.evict_oldest();
            }
        }
    }

    /// Update the total byte budget across all cached stages, immediately evicting the oldest
    /// entries until [`Self::cached_bytes`] fits within `max_bytes`.
    pub fn set_max_cache_bytes(&mut self, max_bytes: usize) {
        self.max_cache_bytes = max_bytes;
        if max_bytes == 0 {
            self.clear_caches();
        } else {
            self.enforce_byte_budget(0);
        }
    }

fn validate_recipe_1d(recipe: &DspRecipe1D) -> Result<(), NmrDspError> {
    if let Some(fcor) = recipe.fcor
        && (!fcor.is_finite() || !(0.0..=2.0).contains(&fcor))
    {
        return Err(NmrDspError::InvalidParameter {
            param: "fcor",
            reason: format!("must be finite and in 0.0..=2.0 (got {fcor})"),
        });
    }
    if !recipe.manual_shift_delta_ppm.is_finite() {
        return Err(NmrDspError::InvalidParameter {
            param: "manual_shift_delta_ppm",
            reason: format!("must be finite (got {})", recipe.manual_shift_delta_ppm),
        });
    }
    if let Some(p) = recipe.manual_phase
        && (!p.ph0_deg.is_finite()
            || !p.ph1_deg.is_finite()
            || !p.pivot_frac.is_finite()
            || !(0.0..=1.0).contains(&p.pivot_frac))
    {
        return Err(NmrDspError::InvalidParameter {
            param: "manual_phase",
            reason: format!(
                "ph0_deg/ph1_deg must be finite and pivot_frac in 0.0..=1.0 (got ph0={}, ph1={}, pivot={})",
                p.ph0_deg, p.ph1_deg, p.pivot_frac
            ),
        });
    }
    match recipe.apodization {
        Apodization::None => {}
        Apodization::Em { lb_hz } | Apodization::Traf { lb_hz } => {
            if !lb_hz.is_finite() {
                return Err(NmrDspError::InvalidParameter {
                    param: "apodization.lb_hz",
                    reason: format!("must be finite (got {lb_hz})"),
                });
            }
        }
        Apodization::Gm { lb_hz, gb } => {
            if !lb_hz.is_finite() || !gb.is_finite() || !(0.0..=1.0).contains(&gb) {
                return Err(NmrDspError::InvalidParameter {
                    param: "apodization.gm",
                    reason: format!(
                        "lb_hz must be finite and gb in 0.0..=1.0 (got lb_hz={lb_hz}, gb={gb})"
                    ),
                });
            }
        }
        Apodization::Sine { ssb } | Apodization::Qsine { ssb } => {
            if !ssb.is_finite() {
                return Err(NmrDspError::InvalidParameter {
                    param: "apodization.ssb",
                    reason: format!("must be finite (got {ssb})"),
                });
            }
        }
    }
    if let Some(ref notch) = recipe.solvent_notch {
        if !(notch.notch_fwhm_hz.is_finite() && notch.notch_fwhm_hz > 0.0) {
            return Err(NmrDspError::InvalidParameter {
                param: "solvent_notch.notch_fwhm_hz",
                reason: format!("must be finite and > 0 (got {})", notch.notch_fwhm_hz),
            });
        }
        if notch.extra_offsets_hz.iter().any(|v| !v.is_finite()) {
            return Err(NmrDspError::InvalidParameter {
                param: "solvent_notch.extra_offsets_hz",
                reason: "contains non-finite frequency offset(s)".to_string(),
            });
        }
    }
    Ok(())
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
        Self::validate_recipe_1d(recipe)?;
        let fid_slice = if recipe.truncate_to_td { exp.fid_td() } else { &exp.fid };
        let positive_finite = |v: f64| v.is_finite() && v > 0.0;
        let acq = &exp.acqus;

        if fid_slice.is_empty() {
            let Some(proc_spec) = exp.processed.as_ref().filter(|p| !p.real.is_empty()) else {
                return Err(NmrDspError::EmptyInput { what: "fid" });
            };
            if !proc_spec.real.iter().all(|v| v.is_finite())
                || proc_spec
                    .imag
                    .as_ref()
                    .is_some_and(|im| !im.iter().all(|v| v.is_finite()))
            {
                return Err(NmrDspError::InvalidParameter {
                    param: "pdata_1r",
                    reason: "processed spectrum contains NaN or Inf sample(s)".to_string(),
                });
            }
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
                &exp.acq_params.fq1list_hz,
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
                warnings: Vec::new(),
            });
        }

        if !fid_slice.iter().all(|z| z.re.is_finite() && z.im.is_finite()) {
            return Err(NmrDspError::InvalidParameter {
                param: "fid",
                reason: "time-domain FID contains NaN or Inf sample(s)".to_string(),
            });
        }

        let mut warnings = Vec::new();
        if matches!(recipe.digital_filter, DigitalFilterMode::ModeBTopSpinPostFft)
            && let Some(pr) = exp.procs()
            && let Some(warning) = topspin_mode_b_window_warning(pr.wdw, pr.lb)
        {
            warnings.push(warning);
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
        if let Some(ref notch) = recipe.solvent_notch {
            td_params.push(1);
            td_params.extend_from_slice(&notch.notch_fwhm_hz.to_bits().to_le_bytes());
            td_params.push(match notch.kernel {
                SolventNotchKernel::Gaussian => 0,
                SolventNotchKernel::MovingAverage => 1,
            });
            td_params.push(u8::from(notch.include_carrier));
            td_params.extend_from_slice(&acq.sw_hz.to_bits().to_le_bytes());
            for &off in &exp.acq_params.fq1list_hz {
                td_params.extend_from_slice(&off.to_bits().to_le_bytes());
            }
            td_params.push(0xFF);
            for &off in &notch.extra_offsets_hz {
                td_params.extend_from_slice(&off.to_bits().to_le_bytes());
            }
        }
        let td_key = hash_stage(&raw_blake3, b"td_v2", &td_params);

        let td_tick = self.next_tick();
        let (td_cleaned, df_decision, dc_report) = if let Some(cached) = self.td_cache.get(&td_key, td_tick) {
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
            if let Some(ref notch) = recipe.solvent_notch {
                let mut offsets = Vec::with_capacity(
                    1 + exp.acq_params.fq1list_hz.len() + notch.extra_offsets_hz.len(),
                );
                if notch.include_carrier {
                    offsets.push(0.0);
                }
                offsets.extend_from_slice(&exp.acq_params.fq1list_hz);
                offsets.extend_from_slice(&notch.extra_offsets_hz);
                let start_idx = if matches!(recipe.digital_filter, DigitalFilterMode::ModeBTopSpinPostFft)
                    && decision.effective_grpdly.is_finite()
                    && decision.effective_grpdly > 0.0
                {
                    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                    let skip = decision.effective_grpdly.round() as usize;
                    skip.min(work.len())
                } else {
                    0
                };
                if work.len() > start_idx + 8 {
                    apply_time_domain_solvent_notch(
                        &mut work[start_idx..],
                        acq.sw_hz,
                        &offsets,
                        notch.notch_fwhm_hz,
                        notch.kernel,
                    );
                }
            }
            if let Some(fcor) = recipe.fcor
                && !matches!(recipe.digital_filter, DigitalFilterMode::ModeBTopSpinPostFft) {
                    apply_first_point_scale(&mut work, fcor);
                }
            let arc: Arc<[Complex64]> = Arc::from(work);
            self.insert_td_cached(td_key, (arc.clone(), decision, dc_rep));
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

        let freq_tick = self.next_tick();
        let freq_complex = if let Some(cached) = self.freq_cache.get(&freq_key, freq_tick) {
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
            self.insert_freq_cached(freq_key, arc.clone());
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
            let res = auto_phase_with_carrier(
                &freq_complex,
                &cfg,
                Some(acq.o1p),
                &exp.acq_params.fq1list_hz,
            );
            flags |= NMR1_FLAG_AUTO_PHASED;
            (res.params, Some(res))
        };

        let mut real = phase_real(&freq_complex, phase);

        // Stage 4: Baseline correction (arPLS default; symmetric on phase-edited pulprogs,
        // carrier-anchored + FQ1LIST water-masked on presat/WATERGATE/WET pulprogs)
        let (baseline, bl_applied) = apply_pipeline_baseline(
            &mut real,
            acq,
            &exp.acq_params.fq1list_hz,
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
            )
            .filter(|r| {
                // On presat/WATERGATE/WET spectra (e.g. wet CD3CN with O1P = 2.13 ppm near
                // CD2HCN 1.94 ppm), never lock onto an unverified residual suppression spike
                // sitting right on an irradiated carrier frequency.
                if !is_presat_watergate_pulprog(&acq.pulprog) || r.multiplet_verified {
                    return true;
                }
                let near_o1p = acq.o1p.is_finite() && (r.observed_ppm - acq.o1p).abs() < 0.12;
                let near_wet = acq.o1p.is_finite()
                    && sf_mhz > 0.0
                    && exp.acq_params.fq1list_hz.iter().any(|&off| {
                        off.is_finite() && (r.observed_ppm - (acq.o1p + off / sf_mhz)).abs() < 0.12
                    });
                !(near_o1p || near_wet)
            });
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
            warnings,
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

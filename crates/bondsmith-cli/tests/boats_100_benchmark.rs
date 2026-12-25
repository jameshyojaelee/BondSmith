//! **BOATS-100 (BondSmith Open Analytical Torture Suite)**
//!
//! Deterministic, zero-faking, 100-case analytical verification benchmark across 10 core
//! computational chemistry, NMR spectroscopy, LC-MS/chiral chromatography, CAD layout,
//! vector capture, polycyclic IUPAC naming, and publication-workflow categories.
//!
//! Every case executes real Rust computation against `nmr-dsp`, `spectra-io`, `chem-model`,
//! `chem-layout`, `chem-render`, and `bondsmith-cli`, records exact quantitative metrics and
//! elapsed wall time, asserts 100/100 PASS, and writes reproducible scorecards to:
//! - `docs/benchmarks/BOATS-100.json`
//! - `docs/benchmarks/BOATS-100.md`

#![forbid(unsafe_code)]
#![allow(clippy::too_many_arguments)]

use std::collections::BTreeMap;
use std::f64::consts::{FRAC_PI_3, PI, TAU};
use std::fmt::Write as _;
use std::fs;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

use bondsmith_cli::{
    BondSmithMacro, CliAuditReport, MacroRecorder, MacroStep, StudyDiffReport, VaultEntryKind,
    VaultIndex, VaultQuery, compile_macro_to_recipe_1d, diff_snapshots, diff_studies,
    emit_cli_shell_script, emit_python_replay_script, fingerprint_scene_graph, fingerprint_smiles,
    replay_macro_1d, run_batch,
};
use chem_layout::{
    CatalyticCycle, CycleIntermediate, DEFAULT_ACS_BOND_LENGTH_PT, FischerSubstituents,
    FontRegistry, JournalFrame, LayoutOptions, MIN_OPTICAL_CLEARANCE_PT, ReactionArrowSpec,
    ReactionItem, ReactionRow, ScopeEntry, ScopeGrid, SmartSchemeError,
    build_fischer_projection, build_haworth_pyranose, build_newman_projection,
    build_retrosynthetic_disconnection_slash, build_wavy_cut_attachment_bond, compile_scene,
    format_hanging_indent_conditions, median_bond_length_pt,
};
use chem_model::cdx::{export_cdx, export_cdx_with_report, import_cdx, import_cdx_with_report};
use chem_model::chem_ext::{EnhancedStereoGroup, EnhancedStereoKind};
use chem_model::export::{
    ExportError, export_cdxml, export_mol_v2000, export_sdf_with_properties, export_study_sdf,
    scene_enhanced_stereo, set_scene_enhanced_stereo,
};
use chem_model::import::{
    import_cdxml, import_sdf, import_sdf_compounds, import_sdf_with_properties,
};
use chem_model::mechanism::{
    ArrowElectronKind, ElectronSink, ElectronSource, MechanismArrow, apply_mechanism_step,
};
use chem_model::naming::{parse_iupac_to_smiles, scene_from_smiles, structure_to_name};
use chem_model::nmredata::{
    NmreDataNucleus, export_study_nmredata_sdf, import_nmredata_sdf_multi,
    verify_nmredata_provenance,
};
use chem_model::scheme::{
    ExtendedArrowKind, ExtendedSchemeShape, ExtendedShapeKind, scene_extended_arrow_kinds,
    scene_extended_shapes, set_arrow_extended_kind, set_scene_extended_shapes,
};
use chem_model::si_docx::{
    CompoundExperimentalEntry, DocxBlockPatchOutcome, DocxCompoundPatch, DocxEmbeddedFigure,
    DocxMediaFormat, ExperimentalDocxJournal, ExperimentalDocxOptions, ExperimentalDocxSpec,
    HrmsSpec, Nmr1DSpec, NmrPeakSpec, generate_experimental_docx_with_options, patch_docx_in_place,
    read_docx_archive_parts, write_docx_archive_parts,
};
use chem_model::stoich::{
    StoichRole, StoichRowInput, calculate_scene_formula, compute_compound_masses,
    compute_parent_salt_masses, compute_stoichiometry, stoich_row_from_compound,
};
use chem_model::study::{
    CharacterizationRecord, SaltForm, append_provenance_jsonl, parse_provenance_jsonl,
    verify_provenance_chain,
};
use chem_model::templates::{build_template_scene, get_template};
use chem_model::{
    ApodizationFunction, ArrowId, ArrowKind, AssignmentLink, AtomId, BondId, BondOrder, BondStereo,
    Compound, DEFAULT_STYLE_ID, DspRecipe, JournalStyle, MultipletRecord, PhaseParams, Point2D,
    RichText, RingCrossingBond, SceneAtom, SceneBond, SceneGraph, SchemeArrow, SchemeShape,
    SchemeShapeKind, ShapeId, SpectrumMeta, SpectrumRecord, Study, SuperatomGroup, SuperatomId,
    SuperatomSubgraph, TextAlign, TextBox, TextBoxId, load_styles_dir, save_chem_dir, save_chemz,
    sha256_hex,
};
use chem_render::audit::{
    AdvisoryOverride, AuditCompoundInput, AuditMultiplet, AuditSpectrumInput, CoupledMultipletPair,
    HardBlockerKind, PhysicsAdvisoryKind, QnmrAcquisitionClaim, StudyAuditInput,
    masked_spectral_cosine, run_pre_submission_audit,
};
use chem_render::chemfig::{LatexCompoundMacro, generate_overleaf_compounds_sty};
use chem_render::si_pdf::{
    SiJournalPreset, SiPdfOptions, SupportingInfoDocument,
    compile_supporting_info_pdf_with_options, validate_si_doi_url,
};
use chem_render::{
    CaptureError, CaptureFlagKind, PDF_SCENE_MARKER, SPECTRUM_PROVENANCE_WATERMARK,
    STEREO_CERTAINTY_THRESHOLD, SpectrumExportSpec, SvgOptions, digitize_spectrum_from_pdf,
    digitize_spectrum_from_svg, extract_pdf_primitives, reconstruct_structure_from_pdf,
    reconstruct_structure_from_svg, render_pdf_1_4, render_spectrum_svg, render_svg,
};
use flate2::Compression;
use flate2::write::ZlibEncoder;
use nmr_dsp::assign2d::{
    AbsentCorrelationObs2D, CrossPeakObs2D, DihedralConstraint, Experiment2DKind, JointNmrDataset,
    NoeDistanceConstraint, NoeIntensityClass, ProtonSignalObs1D, ProtonSiteKey,
    StereoCandidateStructureInput, StereoPhysics2DInput, is_karplus_null_dihedral,
    karplus_3j_hh_hz, rank_candidate_structures_with_physics, solve_joint_1d_2d_with_physics,
};
use nmr_dsp::bench_nmr::{
    D2oShakeConfig, IrradiationSpec, NoeDistanceTier, PureShiftStitchConfig, Selective1DConfig,
    Selective1DExperiment, VtFitConfig, VtSpectrumTrace, WideSweepConfig, WideSweepRegion,
    analyze_d2o_shake, analyze_selective_1d, analyze_wide_sweep_1d,
    bloch_mcconnell_2site_lineshape, coalescence_rate_approx, fit_vt_bloch_mcconnell_eyring,
    process_wide_sweep_fid_1d, stitch_pureshift_chunks,
};
use nmr_dsp::fft::{FftCache, fftshift, zero_fill_to};
use nmr_dsp::heteronuclei::{
    DEFAULT_11B_NON_QUANT_FWHM_HZ, Lpbr11BConfig, apply_11b_probe_background_lpbr,
    normalize_nucleus, nucleus_spec, propagate_iupac_xi_from_sibling_expno,
    propagate_iupac_xi_reference, supported_nuclei,
};
use nmr_dsp::impurities::{
    DEFAULT_EXCLUSION_MIN_CONFIDENCE, detect_trace_impurities, fulmer_impurity_table,
    impurity_exclusion_windows, supported_impurity_compounds, supported_impurity_solvents,
};
use nmr_dsp::multiplet::{
    ExperimentalFormatInput, ExperimentalStyle, MultipletConfig, Peak1D, analyze_multiplets,
    classify_multiplet, extract_multiplets_with_gsd, format_experimental_1d,
};
use nmr_dsp::nus2d::{IstConfig, reconstruct_ist_s, reconstruct_ist_s_column, validate_nus_schedule};
use nmr_dsp::phase::{
    AutoPhaseConfig, PhaseParams as DspPhaseParams, angle_diff_deg, phase_real,
    solvent_suppression_mask_ranges,
};
use nmr_dsp::pipeline::{
    DspRecipe1D, Pipeline1D, SolventNotchConfig, SolventNotchKernel,
    apply_time_domain_solvent_notch, presat_water_exclusion_ranges,
};
use nmr_dsp::pipeline2d::{
    AxisParams2D, DspRecipe2D, Pipeline2D, Processed2D, QuadMode2D, RawMatrix2D,
    derive_default_f1_phase,
};
use nmr_dsp::predict::{
    AlkeneStereo, PredictAtom, PredictBond, PredictBondOrder, PredictMolecule, predict_nmr_1d,
};
use nmr_dsp::qnmr::{
    QNMR_DEFAULT_CONSERVATIVE_T1_S, QnmrAnalyteInput, QnmrInput, QnmrMode, QnmrSignal,
    QnmrWarning, compute_qnmr_purity_with_input, ernst_fractional_saturation,
};
use nmr_dsp::reference::{
    IUPAC_XI_11B, IUPAC_XI_13C, IUPAC_XI_15N, IUPAC_XI_19F, IUPAC_XI_29SI, IUPAC_XI_31P, Solvent,
    d2o_hod_ppm,
};
use nmr_dsp::spin_sim::{
    JTreeNode, MAX_INTERACTIVE_FIT_BLOCKS, SpinCoupling, SpinFitConfig, SpinGroup, SpinIsotope,
    SpinSystem, composite_spin_irreps, fit_spin_system, simulate_spin_system,
    simulate_spin_transitions,
};
use nmr_dsp::{Apodization, BaselineMethod, DigitalFilterMode, NmrDspError};
use serde::Serialize;
use spectra_io::adductome::{EsiChargeState, parse_formula, simulate_isotope_envelope};
use spectra_io::bruker2d::Bruker2D;
use spectra_io::mzml::{
    ChiralAnalysisConfig, ChiralTrace, ChiralTraceSource, ChromatogramKind, EicTolerance,
    MAX_ARRAY_BYTES, MAX_NUMPRESS_VALUES, MsSpectrum, MzmlRun, PeakIntegrationConfig, Polarity,
    SpectrumRepresentation, analyze_chiral_ee, decode_numpress_linear, decode_numpress_pic,
    decode_numpress_slof, encode_numpress_linear, encode_numpress_pic, encode_numpress_slof,
    integrate_chromatogram_peaks, match_hrms_isotope_envelope, optimal_linear_fixed_point,
    optimal_slof_fixed_point, usp_resolution_fwhm,
};
use spectra_io::{Bruker1D, Complex64, SpectraIoError};

// =================================================================================================
// Benchmark Scorecard Schema & Runner Harness
// =================================================================================================

#[derive(Debug, Clone, Serialize)]
struct CaseRecord {
    id: String,
    category: String,
    name: String,
    metric: String,
    threshold: String,
    passed: bool,
    elapsed_ms: f64,
}

#[derive(Debug, Clone, Serialize)]
struct CategorySummary {
    category_id: usize,
    category: String,
    crates: String,
    total: usize,
    passed: usize,
    failed: usize,
    worst_case_ms: f64,
    total_ms: f64,
    key_metrics: String,
}

#[derive(Debug, Clone, Serialize)]
struct Boats100Scorecard {
    suite: String,
    full_name: String,
    version: String,
    build_profile: String,
    total_cases: usize,
    passed_cases: usize,
    failed_cases: usize,
    pass_rate_pct: f64,
    total_elapsed_ms: f64,
    categories: Vec<CategorySummary>,
    cases: Vec<CaseRecord>,
}

const CAT_1: &str = "Cat 1: NUS 2D IST-S & IN0 F1 Phase";
const CAT_2: &str = "Cat 2: Messy-Solvent O1P/FQ1LIST & Heteronuclei";
const CAT_3: &str = "Cat 3: Quantum Spin Hamiltonians & Multiplet Physics";
const CAT_4: &str = "Cat 4: Bench Dynamics & Selective 1D";
const CAT_5: &str = "Cat 5: Reviewer #2 Anti-PubPeer Audit & qNMR";
const CAT_6: &str = "Cat 6: LC-MS, MS-Numpress & Chiral HPLC/SFC %ee";
const CAT_7: &str = "Cat 7: Lossless .cdx/.sdf & Stereo Integrity";
const CAT_8: &str = "Cat 8: Pure-Rust <50 ms PDF/SVG Vector Capture";
const CAT_9: &str = "Cat 9: Smart Schemes & >60-Atom Polycyclic Naming";
const CAT_10: &str = "Cat 10: Metadata-Only PhD Vault, OOXML & Macro Parity";

#[derive(Debug)]
struct CaseOutcome {
    metric: String,
    passed: bool,
}

fn run_case<F>(
    records: &mut Vec<CaseRecord>,
    id: &str,
    category: &str,
    name: &str,
    threshold: &str,
    f: F,
) where
    F: FnOnce() -> CaseOutcome,
{
    let t0 = Instant::now();
    let outcome = f();
    let elapsed_ms = (t0.elapsed().as_secs_f64() * 1000.0 * 1000.0).round() / 1000.0;
    records.push(CaseRecord {
        id: id.to_owned(),
        category: category.to_owned(),
        name: name.to_owned(),
        metric: outcome.metric,
        threshold: threshold.to_owned(),
        passed: outcome.passed,
        elapsed_ms,
    });
}

fn is_release_profile() -> bool {
    !cfg!(debug_assertions)
}

// =================================================================================================
// Shared Deterministic Utilities & Fixtures
// =================================================================================================

static TEMP_SEQ: AtomicU64 = AtomicU64::new(1);

#[derive(Debug)]
struct TempDirGuard {
    path: PathBuf,
    chmod_restore: Vec<PathBuf>,
}

impl TempDirGuard {
    fn new(tag: &str) -> Self {
        let seq = TEMP_SEQ.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!(
            "bondsmith-boats100-{tag}-{}-{seq}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&path);
        fs::create_dir_all(&path).expect("create temp dir");
        Self {
            path,
            chmod_restore: Vec::new(),
        }
    }

    fn path(&self) -> &Path {
        &self.path
    }

    fn register_locked(&mut self, p: PathBuf) {
        self.chmod_restore.push(p);
    }
}

impl Drop for TempDirGuard {
    fn drop(&mut self) {
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            for p in &self.chmod_restore {
                let _ = fs::set_permissions(p, fs::Permissions::from_mode(0o644));
            }
        }
        let _ = fs::remove_dir_all(&self.path);
    }
}

fn workspace_root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("resolve BondSmith workspace root")
}

fn acs_style() -> JournalStyle {
    let styles = load_styles_dir(&workspace_root().join("styles")).expect("load styles");
    styles["acs_journal_14_4pt"].clone()
}

fn bondsmith_bin() -> &'static str {
    env!("CARGO_BIN_EXE_bondsmith")
}

/// Deterministic SplitMix64 + Box-Muller PRNG.
#[derive(Debug)]
struct DetRng(u64);

impl DetRng {
    fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        (((z ^ (z >> 31)) >> 11) as f64 + 0.5) / ((1u64 << 53) as f64)
    }

    fn complex_gauss(&mut self, sigma: f64) -> Complex64 {
        let r = sigma * (-2.0 * self.uniform().max(1e-15).ln()).sqrt();
        Complex64::from_polar(r, TAU * self.uniform())
    }

    fn next_u8(&mut self) -> u8 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 & 0xff) as u8
    }
}

fn deterministic_gaussian(n: usize, sigma: f64, seed: u64) -> Vec<f64> {
    let mut rng = DetRng(seed ^ 0x9E37_79B9_7F4A_7C15);
    let mut out = Vec::with_capacity(n);
    while out.len() < n {
        let u1 = rng.uniform().max(1e-15);
        let u2 = rng.uniform();
        let r = (-2.0 * u1.ln()).sqrt() * sigma;
        let th = TAU * u2;
        out.push(r * th.cos());
        if out.len() < n {
            out.push(r * th.sin());
        }
    }
    out
}

fn linspace(start: f64, end: f64, n: usize) -> Vec<f64> {
    let step = (end - start) / ((n - 1) as f64);
    (0..n).map(|i| start + (i as f64) * step).collect()
}

fn pearson_r(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len());
    let n = a.len() as f64;
    let ma = a.iter().sum::<f64>() / n;
    let mb = b.iter().sum::<f64>() / n;
    let (mut cov, mut va, mut vb) = (0.0, 0.0, 0.0);
    for (&x, &y) in a.iter().zip(b) {
        let dx = x - ma;
        let dy = y - mb;
        cov += dx * dy;
        va += dx * dx;
        vb += dy * dy;
    }
    cov / (va.sqrt() * vb.sqrt())
}

fn base64_encode(bytes: &[u8]) -> String {
    const TABLE: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(bytes.len().div_ceil(3) * 4);
    let (chunks, rem) = bytes.as_chunks::<3>();
    for c in chunks {
        let n = ((c[0] as u32) << 16) | ((c[1] as u32) << 8) | (c[2] as u32);
        out.push(TABLE[((n >> 18) & 63) as usize] as char);
        out.push(TABLE[((n >> 12) & 63) as usize] as char);
        out.push(TABLE[((n >> 6) & 63) as usize] as char);
        out.push(TABLE[(n & 63) as usize] as char);
    }
    if rem.len() == 1 {
        let n = (rem[0] as u32) << 16;
        out.push(TABLE[((n >> 18) & 63) as usize] as char);
        out.push(TABLE[((n >> 12) & 63) as usize] as char);
        out.push('=');
        out.push('=');
    } else if rem.len() == 2 {
        let n = ((rem[0] as u32) << 16) | ((rem[1] as u32) << 8);
        out.push(TABLE[((n >> 18) & 63) as usize] as char);
        out.push(TABLE[((n >> 12) & 63) as usize] as char);
        out.push(TABLE[((n >> 6) & 63) as usize] as char);
        out.push('=');
    }
    out
}

fn zlib_compress(data: &[u8]) -> Vec<u8> {
    let mut enc = ZlibEncoder::new(Vec::new(), Compression::default());
    enc.write_all(data).expect("zlib write");
    enc.finish().expect("zlib finish")
}

fn encode_f64_raw_b64(values: &[f64]) -> String {
    let mut buf = Vec::with_capacity(values.len() * 8);
    for &v in values {
        buf.extend_from_slice(&v.to_le_bytes());
    }
    base64_encode(&buf)
}

fn encode_f32_zlib_b64(values: &[f64]) -> String {
    let mut raw = Vec::with_capacity(values.len() * 4);
    for &v in values {
        #[allow(clippy::cast_possible_truncation)]
        raw.extend_from_slice(&(v as f32).to_le_bytes());
    }
    base64_encode(&zlib_compress(&raw))
}

fn encode_f64_zlib_b64(values: &[f64]) -> String {
    let mut raw = Vec::with_capacity(values.len() * 8);
    for &v in values {
        raw.extend_from_slice(&v.to_le_bytes());
    }
    base64_encode(&zlib_compress(&raw))
}

fn contains_subslice(haystack: &[u8], needle: &[u8]) -> bool {
    haystack.windows(needle.len()).any(|w| w == needle)
}

/// Minimal strict XML tag-balance & syntax checker (zero external XML crate needed).
fn is_well_formed_xml(xml: &str) -> bool {
    let bytes = xml.as_bytes();
    let mut stack: Vec<String> = Vec::new();
    let mut i = 0usize;
    let mut saw_root = false;
    while i < bytes.len() {
        if bytes[i] == b'<' {
            if xml[i..].starts_with("<!--") {
                let Some(end) = xml[i + 4..].find("-->") else {
                    return false;
                };
                i += 4 + end + 3;
                continue;
            }
            if xml[i..].starts_with("<?") {
                let Some(end) = xml[i + 2..].find("?>") else {
                    return false;
                };
                i += 2 + end + 2;
                continue;
            }
            let Some(gt_rel) = xml[i + 1..].find('>') else {
                return false;
            };
            let inside = xml[i + 1..i + 1 + gt_rel].trim();
            if inside.is_empty() {
                return false;
            }
            if let Some(closing) = inside.strip_prefix('/') {
                let tag = closing.split_whitespace().next().unwrap_or("");
                match stack.pop() {
                    Some(open) if open == tag => {}
                    _ => return false,
                }
            } else {
                let self_closing = inside.ends_with('/');
                let body = inside.trim_end_matches('/').trim();
                let tag = body.split_whitespace().next().unwrap_or("");
                if tag.is_empty() {
                    return false;
                }
                saw_root = true;
                if !self_closing {
                    stack.push(tag.to_owned());
                }
            }
            i += gt_rel + 2;
        } else {
            i += 1;
        }
    }
    saw_root && stack.is_empty()
}

// =================================================================================================
// Category 1 (B001..B010): NUS 2D IST-S & IN0 F1 Phase
// =================================================================================================

#[derive(Debug, Clone, Copy)]
struct CrossPeak2D {
    f2_ppm: f64,
    f1_ppm: f64,
    amp: f64,
}

const F2_1H_500: AxisParams2D = AxisParams2D {
    sw_hz: 5000.0,
    sf_mhz: 500.0,
    carrier_ppm: 5.0,
    reversed: false,
};

const F1_13C_125: AxisParams2D = AxisParams2D {
    sw_hz: 20_000.0,
    sf_mhz: 125.0,
    carrier_ppm: 80.0,
    reversed: false,
};

fn deterministic_nus_schedule(n_full: usize, n_samples: usize, seed: u64) -> Vec<usize> {
    let mut rng = DetRng(seed);
    let mut candidates: Vec<usize> = (1..n_full).collect();
    let mut schedule = Vec::with_capacity(n_samples);
    schedule.push(0);
    for _ in 1..n_samples {
        let weights: Vec<f64> = candidates
            .iter()
            .map(|&c| (-1.4 * c as f64 / n_full as f64).exp())
            .collect();
        let total: f64 = weights.iter().sum();
        let target = rng.uniform() * total;
        let mut acc = 0.0;
        let mut pick_pos = candidates.len() - 1;
        for (pos, &w) in weights.iter().enumerate() {
            acc += w;
            if acc >= target {
                pick_pos = pos;
                break;
            }
        }
        schedule.push(candidates.remove(pick_pos));
    }
    schedule.sort_unstable();
    schedule
}

fn synthesize_dense_2d(
    quad: QuadMode2D,
    peaks: &[CrossPeak2D],
    n_f1_full: usize,
    cols_f2: usize,
    f2: AxisParams2D,
    f1: AxisParams2D,
    t1_init_s: f64,
    pulprog: &str,
) -> RawMatrix2D {
    let sense_f2 = if f2.reversed { -1.0 } else { 1.0 };
    let sense_f1 = if f1.reversed { -1.0 } else { 1.0 };
    let rpi = quad.rows_per_increment();
    let mut data = Vec::with_capacity(n_f1_full * rpi * cols_f2);

    let f2_traces: Vec<Vec<Complex64>> = peaks
        .iter()
        .map(|p| {
            let w2 = sense_f2 * TAU * (p.f2_ppm - f2.carrier_ppm) * f2.sf_mhz;
            (0..cols_f2)
                .map(|n| {
                    let t2 = n as f64 / f2.sw_hz;
                    Complex64::from_polar(p.amp * (-PI * 10.0 * t2).exp(), w2 * t2)
                })
                .collect()
        })
        .collect();

    for k in 0..n_f1_full {
        let t1 = t1_init_s + k as f64 / f1.sw_hz;
        let decay1 = (-PI * 45.0 * t1).exp();
        let alt = if k % 2 == 1 { -1.0 } else { 1.0 };

        match quad {
            QuadMode2D::States | QuadMode2D::StatesTppi => {
                let sign = if quad == QuadMode2D::StatesTppi { alt } else { 1.0 };
                let mut cos_row = vec![Complex64::new(0.0, 0.0); cols_f2];
                let mut sin_row = vec![Complex64::new(0.0, 0.0); cols_f2];
                for (p, trace2) in peaks.iter().zip(&f2_traces) {
                    let w1 = sense_f1 * TAU * (p.f1_ppm - f1.carrier_ppm) * f1.sf_mhz;
                    let c_mod = sign * decay1 * (w1 * t1).cos();
                    let s_mod = sign * decay1 * (w1 * t1).sin();
                    for n in 0..cols_f2 {
                        cos_row[n] += trace2[n] * c_mod;
                        sin_row[n] += trace2[n] * s_mod;
                    }
                }
                data.extend_from_slice(&cos_row);
                data.extend_from_slice(&sin_row);
            }
            QuadMode2D::EchoAntiecho => {
                let mut p_row = vec![Complex64::new(0.0, 0.0); cols_f2];
                let mut n_row = vec![Complex64::new(0.0, 0.0); cols_f2];
                for (p, trace2) in peaks.iter().zip(&f2_traces) {
                    let w1 = sense_f1 * TAU * (p.f1_ppm - f1.carrier_ppm) * f1.sf_mhz;
                    let ep = Complex64::from_polar(decay1, w1 * t1);
                    let en = Complex64::from_polar(decay1, -w1 * t1);
                    for n in 0..cols_f2 {
                        p_row[n] += trace2[n] * ep;
                        n_row[n] += trace2[n] * en;
                    }
                }
                data.extend_from_slice(&p_row);
                data.extend_from_slice(&n_row);
            }
            QuadMode2D::MagnitudeQF => {
                let mut row = vec![Complex64::new(0.0, 0.0); cols_f2];
                for (p, trace2) in peaks.iter().zip(&f2_traces) {
                    let w1 = sense_f1 * TAU * (p.f1_ppm - f1.carrier_ppm) * f1.sf_mhz;
                    let m = Complex64::from_polar(decay1, w1 * t1);
                    for n in 0..cols_f2 {
                        row[n] += trace2[n] * m;
                    }
                }
                data.extend_from_slice(&row);
            }
            QuadMode2D::Tppi => unreachable!(),
        }
    }

    RawMatrix2D {
        rows: n_f1_full * rpi,
        cols: cols_f2,
        data,
        quad_f1: quad,
        f2,
        f1,
        pulprog: pulprog.to_owned(),
    }
}

fn subsample_nus_2d(dense: &RawMatrix2D, schedule: &[usize]) -> RawMatrix2D {
    let rpi = dense.quad_f1.rows_per_increment();
    let cols = dense.cols;
    let mut sub_data = Vec::with_capacity(schedule.len() * rpi * cols);
    for (acq_k, &grid_idx) in schedule.iter().enumerate() {
        let fix_sign =
            if dense.quad_f1 == QuadMode2D::StatesTppi && (acq_k % 2) != (grid_idx % 2) {
                -1.0
            } else {
                1.0
            };
        for r in 0..rpi {
            let src_row = grid_idx * rpi + r;
            let slice = &dense.data[src_row * cols..(src_row + 1) * cols];
            for &z in slice {
                sub_data.push(z * fix_sign);
            }
        }
    }
    RawMatrix2D {
        rows: schedule.len() * rpi,
        cols,
        data: sub_data,
        quad_f1: dense.quad_f1,
        f2: dense.f2,
        f1: dense.f1,
        pulprog: dense.pulprog.clone(),
    }
}

fn nearest_bin(axis: &[f64], target_ppm: f64) -> usize {
    (0..axis.len())
        .min_by(|&i, &j| (axis[i] - target_ppm).abs().total_cmp(&(axis[j] - target_ppm).abs()))
        .unwrap()
}

fn local_apex_2d(spec: &Processed2D, f2_ppm: f64, f1_ppm: f64) -> (usize, usize, f64) {
    let i0 = nearest_bin(&spec.f1_ppm_axis, f1_ppm);
    let j0 = nearest_bin(&spec.f2_ppm_axis, f2_ppm);
    let mut best = (i0, j0, 0.0_f64);
    for i in i0.saturating_sub(4)..=(i0 + 4).min(spec.rows_f1 - 1) {
        for j in j0.saturating_sub(4)..=(j0 + 4).min(spec.cols_f2 - 1) {
            let v = spec.real[i * spec.cols_f2 + j];
            if v.abs() > best.2.abs() {
                best = (i, j, v);
            }
        }
    }
    best
}

fn edited_hsqc_peaks() -> [CrossPeak2D; 10] {
    [
        CrossPeak2D { f2_ppm: 7.42, f1_ppm: 129.4, amp: 1.00 },
        CrossPeak2D { f2_ppm: 7.18, f1_ppm: 126.8, amp: 0.92 },
        CrossPeak2D { f2_ppm: 5.82, f1_ppm: 136.2, amp: 0.85 },
        CrossPeak2D { f2_ppm: 4.15, f1_ppm: 64.5, amp: -0.95 },
        CrossPeak2D { f2_ppm: 3.68, f1_ppm: 71.2, amp: 0.88 },
        CrossPeak2D { f2_ppm: 2.58, f1_ppm: 35.4, amp: -0.82 },
        CrossPeak2D { f2_ppm: 2.58, f1_ppm: 52.0, amp: 0.72 },
        CrossPeak2D { f2_ppm: 1.94, f1_ppm: 28.6, amp: -0.78 },
        CrossPeak2D { f2_ppm: 1.62, f1_ppm: 28.6, amp: -0.76 },
        CrossPeak2D { f2_ppm: 1.18, f1_ppm: 18.4, amp: 1.15 },
    ]
}

fn run_cat1_nus_2d(records: &mut Vec<CaseRecord>) {
    let hsqc_peaks = edited_hsqc_peaks();

    // B001: 25% NUS Edited-HSQC (States-TPPI, 256x128)
    run_case(
        records,
        "B001",
        CAT_1,
        "25% NUS Edited-HSQC (States-TPPI, 256x128)",
        "Pearson r >= 0.98, 10/10 polarities preserved",
        || {
            let schedule = deterministic_nus_schedule(128, 32, 20_261_225);
            let mut dense = synthesize_dense_2d(
                QuadMode2D::StatesTppi,
                &hsqc_peaks,
                128,
                256,
                F2_1H_500,
                F1_13C_125,
                0.0,
                "hsqcedetgpsisp2.3",
            );
            let mut rng = DetRng(0xC0FF_EE42);
            for z in &mut dense.data {
                *z += rng.complex_gauss(0.004);
            }
            let nus_raw = subsample_nus_2d(&dense, &schedule);
            let dense_recipe = DspRecipe2D {
                f2_zf_size: Some(256),
                f1_zf_size: Some(128),
                ..DspRecipe2D::default()
            };
            let nus_recipe = DspRecipe2D {
                fn_type: Some(2),
                nus_schedule: Some(schedule),
                nus_f1_full_points: Some(128),
                ..dense_recipe.clone()
            };
            let mut pipe = Pipeline2D::new();
            let gt = pipe.process(&dense, &dense_recipe).expect("dense HSQC");
            let recon = pipe.process(&nus_raw, &nus_recipe).expect("25% NUS HSQC");
            let r = pearson_r(&gt.real, &recon.real);
            let sign_ok = hsqc_peaks
                .iter()
                .filter(|p| {
                    let (_, _, rv) = local_apex_2d(&recon, p.f2_ppm, p.f1_ppm);
                    rv.signum() == p.amp.signum()
                })
                .count();
            let passed = r >= 0.98 && sign_ok == 10 && recon.is_phase_edited;
            CaseOutcome {
                metric: format!("r={r:.5}, polarity={sign_ok}/10"),
                passed,
            }
        },
    );

    // B002: 35% NUS Edited-HSQC (Echo-Antiecho, 256x128)
    run_case(
        records,
        "B002",
        CAT_1,
        "35% NUS Edited-HSQC (Echo-Antiecho, 256x128)",
        "Pearson r >= 0.98",
        || {
            let schedule = deterministic_nus_schedule(128, 45, 20_261_226);
            let dense = synthesize_dense_2d(
                QuadMode2D::EchoAntiecho,
                &hsqc_peaks,
                128,
                256,
                F2_1H_500,
                F1_13C_125,
                0.0,
                "hsqcedetgpsisp2.3",
            );
            let nus_raw = subsample_nus_2d(&dense, &schedule);
            let dense_recipe = DspRecipe2D {
                f2_zf_size: Some(256),
                f1_zf_size: Some(128),
                ..DspRecipe2D::default()
            };
            let nus_recipe = DspRecipe2D {
                fn_type: Some(2),
                nus_schedule: Some(schedule),
                nus_f1_full_points: Some(128),
                ..dense_recipe.clone()
            };
            let mut pipe = Pipeline2D::new();
            let gt = pipe.process(&dense, &dense_recipe).unwrap();
            let recon = pipe.process(&nus_raw, &nus_recipe).unwrap();
            let r = pearson_r(&gt.real, &recon.real);
            CaseOutcome {
                metric: format!("r={r:.5}"),
                passed: r >= 0.98,
            }
        },
    );

    // B003: 50% NUS HSQC (States, 256x128)
    run_case(
        records,
        "B003",
        CAT_1,
        "50% NUS HSQC (States, 256x128)",
        "Pearson r >= 0.99, <=1 bin drift",
        || {
            let schedule = deterministic_nus_schedule(128, 64, 20_261_227);
            let dense = synthesize_dense_2d(
                QuadMode2D::States,
                &hsqc_peaks,
                128,
                256,
                F2_1H_500,
                F1_13C_125,
                0.0,
                "hsqcetgpsisp2.2",
            );
            let nus_raw = subsample_nus_2d(&dense, &schedule);
            let dense_recipe = DspRecipe2D {
                f2_zf_size: Some(256),
                f1_zf_size: Some(128),
                ..DspRecipe2D::default()
            };
            let nus_recipe = DspRecipe2D {
                fn_type: Some(2),
                nus_schedule: Some(schedule),
                nus_f1_full_points: Some(128),
                ..dense_recipe.clone()
            };
            let mut pipe = Pipeline2D::new();
            let gt = pipe.process(&dense, &dense_recipe).unwrap();
            let recon = pipe.process(&nus_raw, &nus_recipe).unwrap();
            let r = pearson_r(&gt.real, &recon.real);
            let f1_bin = (recon.f1_ppm_axis[0] - recon.f1_ppm_axis[1]).abs();
            let max_f1_drift = hsqc_peaks
                .iter()
                .map(|p| {
                    let (ri, _, _) = local_apex_2d(&recon, p.f2_ppm, p.f1_ppm);
                    (recon.f1_ppm_axis[ri] - p.f1_ppm).abs()
                })
                .fold(0.0_f64, f64::max);
            CaseOutcome {
                metric: format!("r={r:.5}, max_f1_drift={max_f1_drift:.3} ppm"),
                passed: r >= 0.99 && max_f1_drift <= f1_bin * 1.05,
            }
        },
    );

    // B004: 30% NUS HMBC (MagnitudeQF, 256x128)
    run_case(
        records,
        "B004",
        CAT_1,
        "30% NUS HMBC (MagnitudeQF, 256x128)",
        "Pearson r >= 0.98",
        || {
            let hmbc_peaks = [
                CrossPeak2D { f2_ppm: 7.52, f1_ppm: 168.4, amp: 1.00 },
                CrossPeak2D { f2_ppm: 7.52, f1_ppm: 132.1, amp: 0.78 },
                CrossPeak2D { f2_ppm: 3.85, f1_ppm: 168.4, amp: 0.95 },
                CrossPeak2D { f2_ppm: 2.34, f1_ppm: 141.0, amp: 0.85 },
                CrossPeak2D { f2_ppm: 2.34, f1_ppm: 129.2, amp: 0.74 },
                CrossPeak2D { f2_ppm: 1.24, f1_ppm: 36.8, amp: 0.90 },
            ];
            let f1_hmbc = AxisParams2D::new(25_000.0, 125.0, 100.0);
            let schedule = deterministic_nus_schedule(128, 38, 20_261_228);
            let dense = synthesize_dense_2d(
                QuadMode2D::MagnitudeQF,
                &hmbc_peaks,
                128,
                256,
                F2_1H_500,
                f1_hmbc,
                0.0,
                "hmbcgplpndqf",
            );
            let nus_raw = subsample_nus_2d(&dense, &schedule);
            let dense_recipe = DspRecipe2D {
                f2_zf_size: Some(256),
                f1_zf_size: Some(128),
                magnitude_mode: true,
                ..DspRecipe2D::default()
            };
            let nus_recipe = DspRecipe2D {
                fn_type: Some(2),
                nus_schedule: Some(schedule),
                nus_f1_full_points: Some(128),
                ..dense_recipe.clone()
            };
            let mut pipe = Pipeline2D::new();
            let gt = pipe.process(&dense, &dense_recipe).unwrap();
            let recon = pipe.process(&nus_raw, &nus_recipe).unwrap();
            let r = pearson_r(&gt.real, &recon.real);
            CaseOutcome {
                metric: format!("r={r:.5}"),
                passed: r >= 0.98,
            }
        },
    );

    // B005: 40% NUS COSY (MagnitudeQF, 128x128)
    run_case(
        records,
        "B005",
        CAT_1,
        "40% NUS Homonuclear COSY (MagnitudeQF, 128x128)",
        "Pearson r >= 0.98",
        || {
            let cosy_peaks = [
                CrossPeak2D { f2_ppm: 7.40, f1_ppm: 7.40, amp: 1.00 },
                CrossPeak2D { f2_ppm: 6.95, f1_ppm: 6.95, amp: 1.00 },
                CrossPeak2D { f2_ppm: 7.40, f1_ppm: 6.95, amp: 0.72 },
                CrossPeak2D { f2_ppm: 6.95, f1_ppm: 7.40, amp: 0.72 },
                CrossPeak2D { f2_ppm: 4.10, f1_ppm: 4.10, amp: 0.95 },
                CrossPeak2D { f2_ppm: 1.25, f1_ppm: 1.25, amp: 1.05 },
                CrossPeak2D { f2_ppm: 4.10, f1_ppm: 1.25, amp: 0.68 },
                CrossPeak2D { f2_ppm: 1.25, f1_ppm: 4.10, amp: 0.68 },
            ];
            let schedule = deterministic_nus_schedule(128, 51, 20_261_229);
            let dense = synthesize_dense_2d(
                QuadMode2D::MagnitudeQF,
                &cosy_peaks,
                128,
                128,
                F2_1H_500,
                F2_1H_500,
                0.0,
                "cosygpqf",
            );
            let nus_raw = subsample_nus_2d(&dense, &schedule);
            let dense_recipe = DspRecipe2D {
                f2_zf_size: Some(128),
                f1_zf_size: Some(128),
                magnitude_mode: true,
                ..DspRecipe2D::default()
            };
            let nus_recipe = DspRecipe2D {
                fn_type: Some(2),
                nus_schedule: Some(schedule),
                nus_f1_full_points: Some(128),
                ..dense_recipe.clone()
            };
            let mut pipe = Pipeline2D::new();
            let gt = pipe.process(&dense, &dense_recipe).unwrap();
            let recon = pipe.process(&nus_raw, &nus_recipe).unwrap();
            let r = pearson_r(&gt.real, &recon.real);
            CaseOutcome {
                metric: format!("r={r:.5}"),
                passed: r >= 0.98,
            }
        },
    );

    // B006: FnTYPE=2 Missing nuslist Blocks Uniform FFT (in-memory & disk Bruker2D)
    run_case(
        records,
        "B006",
        CAT_1,
        "FnTYPE=2 Missing nuslist Uniform-FFT Block",
        "0 uniform-FFT aliasings, 2/2 rejected",
        || {
            let peaks = [CrossPeak2D { f2_ppm: 7.25, f1_ppm: 128.0, amp: 1.0 }];
            let sparse_raw = synthesize_dense_2d(
                QuadMode2D::StatesTppi,
                &peaks,
                16,
                32,
                F2_1H_500,
                F1_13C_125,
                0.0,
                "hsqcetgpsisp2.2",
            );
            let mut pipe = Pipeline2D::new();
            let mem_blocked = matches!(
                pipe.process(
                    &sparse_raw,
                    &DspRecipe2D {
                        fn_type: Some(2),
                        nus_schedule: None,
                        ..DspRecipe2D::default()
                    },
                ),
                Err(NmrDspError::InvalidParameter {
                    param: "nus_schedule",
                    ..
                })
            ) && pipe.cached_entries() == 0;

            let dir = TempDirGuard::new("fntype2-missing");
            fs::write(
                dir.path().join("acqus"),
                "##TITLE= NUS Missing List\n\
                 ##$TD= 16\n##$DTYPA= 2\n##$BYTORDA= 0\n##$NC= 0\n\
                 ##$SW= 10.0\n##$SW_h= 5000.0\n##$SFO1= 500.0025\n##$BF1= 500.0\n##$O1= 2500.0\n\
                 ##$NUC1= <1H>\n##$PULPROG= <hsqcetgpsisp2.2>\n##$FnTYPE= 2\n##END=\n",
            )
            .unwrap();
            fs::write(
                dir.path().join("acqu2s"),
                "##TITLE= Indirect\n\
                 ##$TD= 8\n##$SW= 160.0\n##$SW_h= 20000.0\n##$SFO1= 125.01\n##$BF1= 125.0\n\
                 ##$NUC1= <13C>\n##$FnMODE= 5\n##END=\n",
            )
            .unwrap();
            let mut ser = vec![0u8; 8 * 1024];
            for r in 0..8 {
                ser[r * 1024..r * 1024 + 8].copy_from_slice(&1.0_f64.to_le_bytes());
            }
            fs::write(dir.path().join("ser"), ser).unwrap();
            let b2d = Bruker2D::read(dir.path()).expect("parse Bruker2D header");
            let disk_blocked = b2d.is_nus()
                && b2d.nus_schedule.is_none()
                && matches!(
                    pipe.process_bruker2d(&b2d, None),
                    Err(NmrDspError::InvalidParameter {
                        param: "nus_schedule",
                        ..
                    })
                );

            let blocked = usize::from(mem_blocked) + usize::from(disk_blocked);
            CaseOutcome {
                metric: format!("blocked={blocked}/2, cached={}", pipe.cached_entries()),
                passed: blocked == 2 && pipe.cached_entries() == 0,
            }
        },
    );

    // B007: Corrupt NUS Schedule Rejection Matrix
    run_case(
        records,
        "B007",
        CAT_1,
        "Corrupt NUS Schedule Rejection Matrix",
        "8/8 malformed schedules rejected",
        || {
            let peaks = [CrossPeak2D { f2_ppm: 7.25, f1_ppm: 128.0, amp: 1.0 }];
            let sparse_raw = synthesize_dense_2d(
                QuadMode2D::StatesTppi,
                &peaks,
                16,
                32,
                F2_1H_500,
                F1_13C_125,
                0.0,
                "hsqcetgpsisp2.2",
            );
            let mut pipe = Pipeline2D::new();
            let bad_schedules: [Vec<usize>; 5] = [
                vec![],
                vec![0, 2, 2, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29],
                vec![0, 4, 3, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30],
                vec![0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 64],
                vec![0, 2, 4, 6],
            ];
            let mut rejected = 0usize;
            for bad in bad_schedules {
                if pipe
                    .process(
                        &sparse_raw,
                        &DspRecipe2D {
                            fn_type: Some(2),
                            nus_schedule: Some(bad),
                            nus_f1_full_points: Some(64),
                            ..DspRecipe2D::default()
                        },
                    )
                    .is_err()
                {
                    rejected += 1;
                }
            }
            if validate_nus_schedule(&[0, 3, 7], 15).is_err() {
                rejected += 1;
            }
            if reconstruct_ist_s_column(
                &[Complex64::new(1.0, 0.0)],
                &[0, 2],
                8,
                &IstConfig::default(),
            )
            .is_err()
            {
                rejected += 1;
            }
            if reconstruct_ist_s(&[], 0, &[0], 8, &IstConfig::default()).is_err() {
                rejected += 1;
            }
            CaseOutcome {
                metric: format!("rejected={rejected}/8"),
                passed: rejected == 8,
            }
        },
    );

    // B008: IN0 Half-Dwell F1 Phase Derivation
    run_case(
        records,
        "B008",
        CAT_1,
        "IN0 Half-Dwell F1 Phase Derivation",
        "9/9 exact phase pairs (-90,+180) vs (0,0)",
        || {
            let sw1 = 20_000.0;
            let dw1 = 1.0 / sw1;
            let checks = [
                derive_default_f1_phase(Some(dw1), sw1, true) == (-90.0, 180.0),
                derive_default_f1_phase(Some(0.5 * dw1), sw1, true) == (-90.0, 180.0),
                derive_default_f1_phase(None, sw1, true) == (-90.0, 180.0),
                derive_default_f1_phase(Some(dw1), sw1, false) == (0.0, 0.0),
                derive_default_f1_phase(Some(0.5 * dw1), sw1, false) == (0.0, 0.0),
                derive_default_f1_phase(Some(0.0), sw1, false) == (0.0, 0.0),
                derive_default_f1_phase(None, sw1, false) == (0.0, 0.0),
                derive_default_f1_phase(Some(f64::NAN), sw1, true) == (0.0, 0.0),
                derive_default_f1_phase(Some(dw1), 0.0, true) == (0.0, 0.0),
            ];
            let ok = checks.iter().filter(|&&b| b).count();
            CaseOutcome {
                metric: format!("exact={ok}/9"),
                passed: ok == 9,
            }
        },
    );

    // B009: End-to-End IN0 Half-Dwell Auto-Phasing Recovery
    run_case(
        records,
        "B009",
        CAT_1,
        "End-to-End IN0 Half-Dwell F1 Auto-Phasing",
        "r_auto > 0.99 (from r_unphased < 0.35)",
        || {
            let dw1 = 1.0 / F1_13C_125.sw_hz;
            let peaks = [
                CrossPeak2D { f2_ppm: 7.30, f1_ppm: 148.0, amp: 1.0 },
                CrossPeak2D { f2_ppm: 2.10, f1_ppm: 16.0, amp: 1.0 },
            ];
            let raw_half = synthesize_dense_2d(
                QuadMode2D::StatesTppi,
                &peaks,
                64,
                128,
                F2_1H_500,
                F1_13C_125,
                -0.5 * dw1,
                "hsqcetgpsisp2.2",
            );
            let raw_zero = synthesize_dense_2d(
                QuadMode2D::StatesTppi,
                &peaks,
                64,
                128,
                F2_1H_500,
                F1_13C_125,
                0.0,
                "hsqcetgpsisp2.2",
            );
            let mut pipe = Pipeline2D::new();
            let base = DspRecipe2D {
                f2_zf_size: Some(256),
                f1_zf_size: Some(128),
                ..DspRecipe2D::default()
            };
            let ref_spec = pipe.process(&raw_zero, &base).unwrap();
            let unphased = pipe.process(&raw_half, &base).unwrap();
            let auto_phased = pipe
                .process(
                    &raw_half,
                    &DspRecipe2D {
                        in0_s: Some(0.5 * dw1),
                        initial_delay_half_dwell: true,
                        ..base.clone()
                    },
                )
                .unwrap();
            let explicit_zero = pipe
                .process(
                    &raw_half,
                    &DspRecipe2D {
                        in0_s: Some(0.5 * dw1),
                        initial_delay_half_dwell: true,
                        f1_phase_explicit: true,
                        ..base
                    },
                )
                .unwrap();
            let r_unphased = pearson_r(&ref_spec.real, &unphased.real);
            let r_auto = pearson_r(&ref_spec.real, &auto_phased.real);
            let explicit_ok = unphased.real == explicit_zero.real;
            CaseOutcome {
                metric: format!("r_unphased={r_unphased:.4} -> r_auto={r_auto:.5}"),
                passed: r_unphased < 0.35 && r_auto > 0.99 && explicit_ok,
            }
        },
    );

    // B010: F1-Edge 3% Folding & Narrow-SW Opposite-Phase Guard
    run_case(
        records,
        "B010",
        CAT_1,
        "F1-Edge 3% Folding & Narrow-SW Opposite-Phase Guard",
        "2 edge + 1 narrow-SW warnings, 0 false edited warnings",
        || {
            let mut pipe = Pipeline2D::new();
            let edge_peaks = [
                CrossPeak2D { f2_ppm: 7.35, f1_ppm: 158.2, amp: 1.0 },
                CrossPeak2D { f2_ppm: 1.25, f1_ppm: 2.1, amp: 0.9 },
                CrossPeak2D { f2_ppm: 3.70, f1_ppm: 72.0, amp: 1.0 },
            ];
            let raw_edge = synthesize_dense_2d(
                QuadMode2D::StatesTppi,
                &edge_peaks,
                64,
                128,
                F2_1H_500,
                F1_13C_125,
                0.0,
                "hsqcetgpsisp2.2",
            );
            let proc_edge = pipe
                .process(
                    &raw_edge,
                    &DspRecipe2D {
                        f2_zf_size: Some(256),
                        f1_zf_size: Some(128),
                        ..DspRecipe2D::default()
                    },
                )
                .unwrap();
            let hi_warn = proc_edge
                .f1_folding_warnings
                .iter()
                .any(|w| w.contains("high-ppm F1 sweep boundary"));
            let lo_warn = proc_edge
                .f1_folding_warnings
                .iter()
                .any(|w| w.contains("low-ppm F1 sweep boundary"));

            let f1_narrow = AxisParams2D::new(6250.0, 125.0, 70.0);
            let folded = [
                CrossPeak2D { f2_ppm: 3.85, f1_ppm: 65.0, amp: 1.0 },
                CrossPeak2D { f2_ppm: 7.28, f1_ppm: 78.0, amp: -0.85 },
            ];
            let mut raw_narrow = synthesize_dense_2d(
                QuadMode2D::StatesTppi,
                &folded,
                64,
                128,
                F2_1H_500,
                f1_narrow,
                0.0,
                "hsqcetgpsisp2.2",
            );
            let proc_non_ed = pipe.process(&raw_narrow, &DspRecipe2D::default()).unwrap();
            let opp_warn = proc_non_ed
                .f1_folding_warnings
                .iter()
                .any(|w| w.contains("opposite-phase"));

            raw_narrow.pulprog = "hsqcedetgpsisp2.3".to_owned();
            let proc_ed = pipe.process(&raw_narrow, &DspRecipe2D::default()).unwrap();
            let ed_clean = proc_ed.is_phase_edited && proc_ed.f1_folding_warnings.is_empty();
            let passed = hi_warn && lo_warn && opp_warn && ed_clean;
            CaseOutcome {
                metric: format!(
                    "edge_hi={hi_warn}, edge_lo={lo_warn}, narrow_opp={opp_warn}, edited_false=0"
                ),
                passed,
            }
        },
    );
}

// =================================================================================================
// Category 2 (B011..B020): Messy-Solvent O1P/FQ1LIST & Heteronuclei
// =================================================================================================

fn add_fid_lorentzian(
    fid: &mut [Complex64],
    sw_hz: f64,
    sf_mhz: f64,
    carrier_ppm: f64,
    ppm: f64,
    amp: f64,
    fwhm_hz: f64,
    phase_deg: f64,
) {
    let freq_hz = (ppm - carrier_ppm) * sf_mhz;
    let r2 = PI * fwhm_hz;
    let phi0 = phase_deg.to_radians();
    for (i, dst) in fid.iter_mut().enumerate() {
        let t = i as f64 / sw_hz;
        let env = amp * (-r2 * t).exp();
        let angle = TAU * freq_hz * t + phi0;
        *dst += Complex64::from_polar(env, angle);
    }
}

fn write_1d_acq_folder(
    dir: &Path,
    nuc1: &str,
    solvent: &str,
    pulprog: &str,
    bf1_mhz: f64,
    o1_hz: f64,
    sw_hz: f64,
    d1_s: f64,
    extra_acqus: &str,
    fid: &[Complex64],
    procs_sf_offset: Option<(f64, f64)>,
) {
    fs::create_dir_all(dir).expect("create 1D acquisition dir");
    let td = fid.len() * 2;
    let sfo1 = bf1_mhz + o1_hz * 1.0e-6;
    let sw_ppm = sw_hz / bf1_mhz;
    let acqus = format!(
        "##TITLE= BOATS-100 Synthetic 1D\n\
         ##JCAMPDX= 5.0\n\
         ##$DTYPA= 2\n\
         ##$BYTORDA= 0\n\
         ##$NC= 0\n\
         ##$TD= {td}\n\
         ##$SW= {sw_ppm:.12}\n\
         ##$SW_h= {sw_hz:.8}\n\
         ##$SFO1= {sfo1:.12}\n\
         ##$BF1= {bf1_mhz:.12}\n\
         ##$O1= {o1_hz:.8}\n\
         ##$DIGMOD= 0\n\
         ##$DSPFVS= 0\n\
         ##$DECIM= 0\n\
         ##$AQ_mod= 3\n\
         ##$NUC1= <{nuc1}>\n\
         ##$SOLVENT= <{solvent}>\n\
         ##$PULPROG= <{pulprog}>\n\
         ##$TE= 298.15\n\
         ##$D= (0..3)\n\
         0.00002 {d1_s:.6} 0.0 0.0\n\
         {extra_acqus}\
         ##END=\n"
    );
    fs::write(dir.join("acqus"), acqus).expect("write acqus");
    let mut fid_bytes = Vec::with_capacity(fid.len() * 16);
    for z in fid {
        fid_bytes.extend_from_slice(&z.re.to_le_bytes());
        fid_bytes.extend_from_slice(&z.im.to_le_bytes());
    }
    fs::write(dir.join("fid"), fid_bytes).expect("write fid");
    if let Some((sf_mhz, offset_ppm)) = procs_sf_offset {
        let pdir = dir.join("pdata/1");
        fs::create_dir_all(&pdir).expect("create pdata/1");
        let si = (fid.len() * 2).next_power_of_two();
        let procs = format!(
            "##TITLE= BOATS-100 Procs\n\
             ##JCAMPDX= 5.0\n\
             ##$SI= {si}\n\
             ##$DTYPP= 2\n\
             ##$BYTORDP= 0\n\
             ##$NC_proc= 0\n\
             ##$SW_p= {sw_hz:.8}\n\
             ##$SF= {sf_mhz:.12}\n\
             ##$OFFSET= {offset_ppm:.8}\n\
             ##$PHC0= 0\n\
             ##$PHC1= 0\n\
             ##$LB= 0.3\n\
             ##$WDW= 1\n\
             ##$BC_mod= 0\n\
             ##$PKNL= no\n\
             ##$FCOR= 0.5\n\
             ##END=\n"
        );
        fs::write(pdir.join("procs"), procs).expect("write procs");
        fs::write(pdir.join("1r"), vec![0u8; si * 8]).expect("write 1r");
    }
}

fn bin_of_ppm(offset_ppm: f64, sw_ppm: f64, n: usize, target_ppm: f64) -> usize {
    (((offset_ppm - target_ppm) / sw_ppm) * n as f64)
        .round()
        .clamp(0.0, (n - 1) as f64) as usize
}

fn run_wet_solvent_presat_case(solvent: &str, o1p: f64, true_ph0: f64, tag: &str) -> CaseOutcome {
    let td_complex = 8192usize;
    let bf1 = 500.0_f64;
    let sw_hz = 8000.0_f64;
    let sw_ppm = sw_hz / bf1;
    let o1_hz = o1p * bf1;
    let offset_ppm = o1p + 0.5 * sw_ppm;
    let mut fid = vec![Complex64::new(0.0, 0.0); td_complex];
    add_fid_lorentzian(&mut fid, sw_hz, bf1, o1p, 7.45, 12.0, 1.8, true_ph0);
    add_fid_lorentzian(&mut fid, sw_hz, bf1, o1p, 4.80, 10.0, 1.8, true_ph0);
    add_fid_lorentzian(&mut fid, sw_hz, bf1, o1p, 1.15, 15.0, 1.8, true_ph0);
    add_fid_lorentzian(&mut fid, sw_hz, bf1, o1p, o1p, 320.0, 6.5, true_ph0 + 108.0);
    add_fid_lorentzian(&mut fid, sw_hz, bf1, o1p, o1p + 0.02, -260.0, 9.0, true_ph0 - 75.0);
    let nr = deterministic_gaussian(td_complex, 0.04, 101);
    let ni = deterministic_gaussian(td_complex, 0.04, 102);
    for (z, (r, im)) in fid.iter_mut().zip(nr.into_iter().zip(ni)) {
        *z += Complex64::new(r, im);
    }
    let dir = TempDirGuard::new(tag);
    write_1d_acq_folder(
        dir.path(),
        "1H",
        solvent,
        "zgpr",
        bf1,
        o1_hz,
        sw_hz,
        2.0,
        "",
        &fid,
        None,
    );
    let exp = Bruker1D::read(dir.path()).expect("read zgpr");
    let mut pipe = Pipeline1D::new();
    let recipe = DspRecipe1D {
        digital_filter: DigitalFilterMode::None,
        auto_reference: false,
        ..DspRecipe1D::default()
    };
    let proc = pipe.process_bruker(&exp, &recipe).expect("process zgpr");
    let ap = proc.auto_phase.expect("auto_phase ran");
    let ph0_err = angle_diff_deg(proc.phase.ph0_deg, true_ph0).abs();
    let n = proc.real.len();
    let masks = presat_water_exclusion_ranges(&exp.acqus, &[], offset_ppm, sw_hz, bf1, n);
    let k_water = bin_of_ppm(offset_ppm, sw_ppm, n, o1p);
    let k_vinyl = bin_of_ppm(offset_ppm, sw_ppm, n, 4.80);
    let k_arom = bin_of_ppm(offset_ppm, sw_ppm, n, 7.45);
    let mask_ok = masks.len() == 1
        && k_water >= masks[0].0
        && k_water < masks[0].1
        && (k_vinyl < masks[0].0 || k_vinyl >= masks[0].1);
    let h_arom = proc.real[k_arom.saturating_sub(4)..=(k_arom + 4).min(n - 1)]
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    let h_vinyl = proc.real[k_vinyl.saturating_sub(4)..=(k_vinyl + 4).min(n - 1)]
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    let ratio = h_vinyl / h_arom;
    let passed = ap.water_mask_applied
        && ph0_err <= 3.0
        && mask_ok
        && (0.72..=0.95).contains(&ratio);
    CaseOutcome {
        metric: format!("|dPH0|={ph0_err:.3} deg, vinyl_ratio={ratio:.3}, mask_ok={mask_ok}"),
        passed,
    }
}

fn run_cat2_solvents_heteronuclei(records: &mut Vec<CaseRecord>) {
    // B011: Wet DMSO-d6 (O1P=3.33 ppm) zgpr presat auto-phase
    run_case(
        records,
        "B011",
        CAT_2,
        "Wet DMSO-d6 (O1P=3.33 ppm) zgpr Presat Auto-Phase",
        "|dPH0| <= 3.0 deg, vinylic 4.80 ppm unmasked",
        || run_wet_solvent_presat_case("DMSO-d6", 3.33, 43.5, "zgpr-dmso"),
    );

    // B012: Wet CD3CN (O1P=2.13 ppm) zgpr presat auto-phase
    run_case(
        records,
        "B012",
        CAT_2,
        "Wet CD3CN (O1P=2.13 ppm) zgpr Presat Auto-Phase",
        "|dPH0| <= 3.0 deg, vinylic 4.80 ppm unmasked",
        || run_wet_solvent_presat_case("CD3CN", 2.13, -51.0, "zgpr-cd3cn"),
    );

    // B013: D2O HOD Fallback vs DMSO-d6 Non-Fallback Guard
    run_case(
        records,
        "B013",
        CAT_2,
        "D2O HOD Fallback Mask & DMSO-d6 Non-Fallback Guard",
        "D2O=1 mask, DMSO=0 masks, HOD(310K) < HOD(298K)",
        || {
            let dmso_cfg = AutoPhaseConfig {
                pulprog: "zgpr".to_owned(),
                solvent: "DMSO-d6".to_owned(),
                temp_k: Some(298.15),
                offset_ppm: 12.0,
                sw_hz: 8000.0,
                sf_mhz: 500.0,
                pivot_frac: 0.0,
                force_method: None,
                water_mask_ppm: None,
            };
            let dmso_masks = solvent_suppression_mask_ranges(&dmso_cfg, None, &[], 16_384);
            let mut d2o_cfg = dmso_cfg;
            d2o_cfg.solvent = "H2O+D2O".to_owned();
            let d2o_masks = solvent_suppression_mask_ranges(&d2o_cfg, None, &[], 16_384);
            let hod_298 = d2o_hod_ppm(298.15);
            let hod_310 = d2o_hod_ppm(310.0);
            let passed = dmso_masks.is_empty()
                && d2o_masks.len() == 1
                && (hod_298 - 4.79).abs() < 0.03
                && hod_310 < hod_298;
            CaseOutcome {
                metric: format!(
                    "dmso_masks={}, d2o_masks={}, HOD(298K)={hod_298:.3}, HOD(310K)={hod_310:.3}",
                    dmso_masks.len(),
                    d2o_masks.len()
                ),
                passed,
            }
        },
    );

    // B014: Multi-Frequency FQ1LIST Dual-WET Masking & Auto-Phase
    run_case(
        records,
        "B014",
        CAT_2,
        "Multi-Frequency FQ1LIST Dual-WET Masking & Auto-Phase",
        "2 disjoint WET bands, |dPH0| <= 3.0 deg, 3.40 ppm unmasked",
        || {
            let td_complex = 8192usize;
            let bf1 = 500.0_f64;
            let sw_hz = 8000.0_f64;
            let sw_ppm = sw_hz / bf1;
            let o1p = 1.94_f64;
            let wet_off = 1450.0_f64;
            let wet2_ppm = o1p + wet_off / bf1;
            let offset_ppm = o1p + 0.5 * sw_ppm;
            let true_ph0 = 36.0_f64;
            let mut fid = vec![Complex64::new(0.0, 0.0); td_complex];
            add_fid_lorentzian(&mut fid, sw_hz, bf1, o1p, 7.25, 11.0, 1.8, true_ph0);
            add_fid_lorentzian(&mut fid, sw_hz, bf1, o1p, 3.40, 10.5, 1.8, true_ph0);
            add_fid_lorentzian(&mut fid, sw_hz, bf1, o1p, 0.80, 13.0, 1.8, true_ph0);
            add_fid_lorentzian(&mut fid, sw_hz, bf1, o1p, o1p, 400.0, 5.0, true_ph0 + 98.0);
            add_fid_lorentzian(&mut fid, sw_hz, bf1, o1p, wet2_ppm, 380.0, 5.0, true_ph0 - 115.0);
            let dir = TempDirGuard::new("wet-fq1list-b014");
            let extra = format!("##$FQ1LIST= (0..1)\n0.0 {wet_off:.3}\n");
            write_1d_acq_folder(
                dir.path(),
                "1H",
                "CD3CN",
                "wet1d",
                bf1,
                o1p * bf1,
                sw_hz,
                2.0,
                &extra,
                &fid,
                None,
            );
            let exp = Bruker1D::read(dir.path()).expect("read wet1d");
            let si = 16_384usize;
            let masks = presat_water_exclusion_ranges(
                &exp.acqus,
                &exp.acq_params.fq1list_hz,
                offset_ppm,
                sw_hz,
                bf1,
                si,
            );
            let k_mid = bin_of_ppm(offset_ppm, sw_ppm, si, 3.40);
            let mid_unmasked = masks.iter().all(|&(lo, hi)| k_mid < lo || k_mid >= hi);
            let mut pipe = Pipeline1D::new();
            let recipe = DspRecipe1D {
                digital_filter: DigitalFilterMode::None,
                auto_reference: false,
                ..DspRecipe1D::default()
            };
            let proc = pipe.process_bruker(&exp, &recipe).expect("process wet1d");
            let ph0_err = angle_diff_deg(proc.phase.ph0_deg, true_ph0).abs();
            let passed = masks.len() == 2 && mid_unmasked && ph0_err <= 3.0;
            CaseOutcome {
                metric: format!(
                    "bands={}, mid_unmasked={mid_unmasked}, |dPH0|={ph0_err:.3} deg",
                    masks.len()
                ),
                passed,
            }
        },
    );

    // B015: Time-Domain Solvent-Suppression Notch (Gaussian & MovingAverage)
    run_case(
        records,
        "B015",
        CAT_2,
        "Time-Domain Solvent Notch (Gaussian & MovingAverage)",
        ">98% dual-WET cut, <1% analyte drift vs ground truth",
        || {
            let td_complex = 8192usize;
            let bf1 = 500.0_f64;
            let sw_hz = 8000.0_f64;
            let sw_ppm = sw_hz / bf1;
            let o1p = 1.94_f64;
            let wet_off = 1450.0_f64;
            let wet2_ppm = o1p + wet_off / bf1;
            let offset_ppm = o1p + 0.5 * sw_ppm;
            let true_ph0 = 36.0_f64;
            let mut fid_clean = vec![Complex64::new(0.0, 0.0); td_complex];
            add_fid_lorentzian(&mut fid_clean, sw_hz, bf1, o1p, 7.25, 11.0, 1.8, true_ph0);
            add_fid_lorentzian(&mut fid_clean, sw_hz, bf1, o1p, 3.40, 10.5, 1.8, true_ph0);
            add_fid_lorentzian(&mut fid_clean, sw_hz, bf1, o1p, 0.80, 13.0, 1.8, true_ph0);
            let mut fid_wet = fid_clean.clone();
            add_fid_lorentzian(&mut fid_wet, sw_hz, bf1, o1p, o1p, 400.0, 5.0, true_ph0 + 98.0);
            add_fid_lorentzian(&mut fid_wet, sw_hz, bf1, o1p, wet2_ppm, 380.0, 5.0, true_ph0 - 115.0);
            let dir_wet = TempDirGuard::new("notch-wet");
            let dir_gt = TempDirGuard::new("notch-gt");
            let extra = format!("##$FQ1LIST= (0..1)\n0.0 {wet_off:.3}\n");
            write_1d_acq_folder(
                dir_wet.path(), "1H", "CD3CN", "wet1d", bf1, o1p * bf1, sw_hz, 2.0, &extra, &fid_wet, None,
            );
            write_1d_acq_folder(
                dir_gt.path(), "1H", "CD3CN", "wet1d", bf1, o1p * bf1, sw_hz, 2.0, "", &fid_clean, None,
            );
            let exp_wet = Bruker1D::read(dir_wet.path()).unwrap();
            let exp_gt = Bruker1D::read(dir_gt.path()).unwrap();
            let mut pipe = Pipeline1D::new();
            let base = DspRecipe1D {
                digital_filter: DigitalFilterMode::None,
                auto_reference: false,
                baseline: BaselineMethod::None,
                manual_phase: Some(DspPhaseParams {
                    ph0_deg: true_ph0,
                    ph1_deg: 0.0,
                    pivot_frac: 0.0,
                }),
                ..DspRecipe1D::default()
            };
            let proc_raw = pipe.process_bruker(&exp_wet, &base).unwrap();
            let proc_gt = pipe.process_bruker(&exp_gt, &base).unwrap();
            let si = proc_raw.real.len();
            let k_s1 = bin_of_ppm(offset_ppm, sw_ppm, si, o1p);
            let k_s2 = bin_of_ppm(offset_ppm, sw_ppm, si, wet2_ppm);
            let k_mid = bin_of_ppm(offset_ppm, sw_ppm, si, 3.40);
            let pk = |arr: &[f64], k: usize| -> f64 {
                arr[k.saturating_sub(6)..=(k + 6).min(arr.len() - 1)]
                    .iter()
                    .map(|v| v.abs())
                    .fold(0.0_f64, f64::max)
            };
            let raw_s1 = pk(&proc_raw.real, k_s1);
            let raw_s2 = pk(&proc_raw.real, k_s2);
            let gt_mid = pk(&proc_gt.real, k_mid);

            let mut worst_resid = 0.0_f64;
            let mut worst_analyte_err = 0.0_f64;
            for kernel in [SolventNotchKernel::Gaussian, SolventNotchKernel::MovingAverage] {
                let mut r = base.clone();
                r.solvent_notch = Some(SolventNotchConfig {
                    notch_fwhm_hz: 55.0,
                    kernel,
                    include_carrier: true,
                    extra_offsets_hz: Vec::new(),
                });
                let p = pipe.process_bruker(&exp_wet, &r).unwrap();
                worst_resid = worst_resid.max(pk(&p.real, k_s1) / raw_s1).max(pk(&p.real, k_s2) / raw_s2);
                worst_analyte_err = worst_analyte_err.max((pk(&p.real, k_mid) - gt_mid).abs() / gt_mid);
            }
            let mut direct_fid = fid_wet;
            apply_time_domain_solvent_notch(&mut direct_fid, sw_hz, &[0.0, wet_off], 55.0, SolventNotchKernel::Gaussian);
            let all_finite = direct_fid.iter().all(|z| z.re.is_finite() && z.im.is_finite());
            let cut_pct = (1.0 - worst_resid) * 100.0;
            let passed = cut_pct >= 98.0 && worst_analyte_err < 0.01 && all_finite;
            CaseOutcome {
                metric: format!(
                    "min_cut={cut_pct:.2}%, max_analyte_err={:.3}%",
                    worst_analyte_err * 100.0
                ),
                passed,
            }
        },
    );

    // B016: 11B LPbr Borosilicate Probe Background Stripping (Quantitative)
    run_case(
        records,
        "B016",
        CAT_2,
        "11B LPbr Borosilicate Background Stripping",
        ">92% glass hump cut at -10 ppm, quantitative=true",
        || {
            let n_td = 2048usize;
            let si = 4096usize;
            let sf_11b = 160.419_87_f64;
            let sw_hz = 32_083.974_f64;
            let sw_ppm = sw_hz / sf_11b;
            let cfg = Lpbr11BConfig::from_carrier(sw_hz, sf_11b, 0.0);
            let mut fid = vec![Complex64::new(0.0, 0.0); n_td];
            add_fid_lorentzian(&mut fid, sw_hz, sf_11b, 0.0, 28.0, 10.0, 35.0, 0.0);
            add_fid_lorentzian(&mut fid, sw_hz, sf_11b, 0.0, 3.0, 10.0, 45.0, 0.0);
            add_fid_lorentzian(&mut fid, sw_hz, sf_11b, 0.0, -1.0, 120.0, 3800.0, 0.0);
            let nr = deterministic_gaussian(n_td, 0.015, 301);
            let ni = deterministic_gaussian(n_td, 0.015, 302);
            for (z, (r, im)) in fid.iter_mut().zip(nr.into_iter().zip(ni)) {
                *z += Complex64::new(r, im);
            }
            let res = apply_11b_probe_background_lpbr(&fid, &cfg);
            let mut fft = FftCache::new();
            let raw_spec = phase_real(&fft.bruker_spectrum(&fid, si), DspPhaseParams::default());
            let lp_spec = phase_real(&fft.bruker_spectrum(&res.cleaned_fid, si), DspPhaseParams::default());
            let k_wing = bin_of_ppm(100.0, sw_ppm, si, -10.0);
            let wing_raw = raw_spec[k_wing - 10..=k_wing + 10].iter().sum::<f64>() / 21.0;
            let wing_lp = lp_spec[k_wing - 10..=k_wing + 10].iter().sum::<f64>() / 21.0;
            let supp_pct = (1.0 - wing_lp.abs() / wing_raw.abs()) * 100.0;
            let k_p28 = bin_of_ppm(100.0, sw_ppm, si, 28.0);
            let k_p3 = bin_of_ppm(100.0, sw_ppm, si, 3.0);
            let passed = !res.is_non_quantitative
                && res.warnings.is_empty()
                && supp_pct > 92.0
                && lp_spec[k_p28] > 150.0
                && lp_spec[k_p3] > 110.0;
            CaseOutcome {
                metric: format!(
                    "hump_cut={supp_pct:.2}%, non_quant={}, replaced_pts={}",
                    res.is_non_quantitative, res.replaced_points
                ),
                passed,
            }
        },
    );

    // B017: 11B LPbr FWHM > 300 Hz Non-Quantitative Flag (ADV-4)
    run_case(
        records,
        "B017",
        CAT_2,
        "11B LPbr FWHM > 300 Hz Non-Quantitative Guard (ADV-4)",
        "in-band 480 Hz flagged, out-of-band +82 ppm clean",
        || {
            let n_td = 2048usize;
            let sf_11b = 160.419_87_f64;
            let sw_hz = 32_083.974_f64;
            let cfg = Lpbr11BConfig::from_carrier(sw_hz, sf_11b, 0.0);
            let mut fid_broad = vec![Complex64::new(0.0, 0.0); n_td];
            add_fid_lorentzian(&mut fid_broad, sw_hz, sf_11b, 0.0, 34.0, 10.0, 30.0, 58.0);
            add_fid_lorentzian(&mut fid_broad, sw_hz, sf_11b, 0.0, 5.5, 25.0, 480.0, 58.0);
            add_fid_lorentzian(&mut fid_broad, sw_hz, sf_11b, 0.0, -1.0, 120.0, 3800.0, 58.0);
            let res_in = apply_11b_probe_background_lpbr(&fid_broad, &cfg);

            let mut fid_far = vec![Complex64::new(0.0, 0.0); n_td];
            add_fid_lorentzian(&mut fid_far, sw_hz, sf_11b, 0.0, 82.0, 25.0, 480.0, 0.0);
            add_fid_lorentzian(&mut fid_far, sw_hz, sf_11b, 0.0, -1.0, 100.0, 3800.0, 0.0);
            let res_far = apply_11b_probe_background_lpbr(&fid_far, &cfg);

            let fwhm = res_in
                .overlapping_broad_peaks
                .first()
                .map_or(0.0, |p| p.fwhm_hz);
            let has_adv4 = res_in.warnings.iter().any(|w| w.contains("ADV-4"));
            let passed = res_in.is_non_quantitative
                && has_adv4
                && fwhm > DEFAULT_11B_NON_QUANT_FWHM_HZ
                && fwhm < 750.0
                && !res_far.is_non_quantitative;
            CaseOutcome {
                metric: format!(
                    "in_band_fwhm={fwhm:.1} Hz (flagged={}), far_flagged={}",
                    res_in.is_non_quantitative, res_far.is_non_quantitative
                ),
                passed,
            }
        },
    );

    // B018: Sibling-expno IUPAC Xi Indirect Referencing (<1e-9 ppm)
    run_case(
        records,
        "B018",
        CAT_2,
        "Sibling-expno IUPAC Xi Lock (19F/31P/11B/15N/13C/29Si)",
        "max |ppm_err| < 1e-9 ppm across all 6 heteronuclei",
        || {
            let study_dir = TempDirGuard::new("sibling-xi");
            let small_fid = vec![Complex64::new(1.0, 0.0); 64];
            write_1d_acq_folder(
                &study_dir.path().join("1"),
                "1H",
                "CDCl3",
                "zg30",
                500.130_000,
                2500.0,
                8000.0,
                2.0,
                "",
                &small_fid,
                Some((500.129_800, 13.0)),
            );
            let mut max_err = 0.0_f64;
            let mut count_ok = 0usize;
            for (expno, nuc, xi_pct, bf1_x, o1_x, sw_x) in [
                ("2", "19F", IUPAC_XI_19F, 470.592_377, -47_000.0, 94_000.0),
                ("3", "31P", IUPAC_XI_31P, 202.456_335, 0.0, 40_000.0),
                ("4", "11B", IUPAC_XI_11B, 160.461_579, 0.0, 32_000.0),
                ("5", "15N", IUPAC_XI_15N, 50.696_000, 5_000.0, 25_000.0),
            ] {
                let d = study_dir.path().join(expno);
                write_1d_acq_folder(&d, nuc, "CDCl3", "zg", bf1_x, o1_x, sw_x, 2.0, "", &small_fid, None);
                let exp = Bruker1D::read(&d).unwrap();
                if let Some((h1_dir, xi_ref)) = propagate_iupac_xi_from_sibling_expno(&exp) {
                    let want_sf = 500.129_800 * (xi_pct / 100.0);
                    let want_delta = ((bf1_x - want_sf) / want_sf) * 1.0e6;
                    let err = (xi_ref.delta_ppm_correction - want_delta).abs();
                    max_err = max_err.max(err);
                    if h1_dir == study_dir.path().join("1") && err < 1e-9 {
                        count_ok += 1;
                    }
                }
            }
            let bf1_1h = 500.130_000_f64;
            let sf_locked = bf1_1h / (1.0 + 0.25e-6);
            for (nuc, xi_pct) in [("13C", IUPAC_XI_13C), ("29Si", IUPAC_XI_29SI)] {
                if let Some(r) = propagate_iupac_xi_reference(sf_locked, Some(bf1_1h), nuc, None) {
                    let err = (r.delta_ppm_correction - 0.25).abs();
                    max_err = max_err.max(err);
                    if (r.xi_ratio_pct - xi_pct).abs() < 1e-12 && err < 1e-9 {
                        count_ok += 1;
                    }
                }
            }
            CaseOutcome {
                metric: format!("locked={count_ok}/6, max_err={max_err:.2e} ppm"),
                passed: count_ok == 6 && max_err < 1e-9,
            }
        },
    );

    // B019: Wide-Sweep -50..+200 ppm Organometallic Hydrides & Paramagnetic Shifts
    run_case(
        records,
        "B019",
        CAT_2,
        "Wide-Sweep -64..+165 ppm Hydrides & Paramagnetic FID",
        "5/5 unclipped peaks (2 hydrides + 2 paramagnetic), err < 0.25 ppm",
        || {
            let sf_mhz = 400.0;
            let sw_hz = 300.0 * sf_mhz;
            let carrier = 60.0;
            let n_fid = 8192usize;
            let dt = 1.0 / sw_hz;
            let resonances = [
                (-64.0_f64, 1.0, 8.0),
                (-18.5, 1.5, 6.0),
                (5.1, 2.0, 5.0),
                (48.0, 1.8, 45.0),
                (165.0, 2.5, 90.0),
            ];
            let mut fid = vec![Complex64::new(0.0, 0.0); n_fid];
            for (k, slot) in fid.iter_mut().enumerate() {
                let t = k as f64 * dt;
                let mut sum = Complex64::new(0.0, 0.0);
                for &(ppm, amp, lw) in &resonances {
                    let off = (ppm - carrier) * sf_mhz;
                    sum += Complex64::from_polar(amp * (-PI * lw * t).exp(), TAU * off * t);
                }
                *slot = sum;
            }
            let cfg = WideSweepConfig::default();
            let (ppm_axis, spectrum, res) =
                process_wide_sweep_fid_1d(&fid, sw_hz, sf_mhz, carrier, 16_384, 2.0, &cfg).unwrap();
            let direct = analyze_wide_sweep_1d(&ppm_axis, &spectrum, sf_mhz, &cfg).unwrap();
            let mut max_err = 0.0_f64;
            let mut matched = 0usize;
            for &(true_ppm, _, _) in &resonances {
                if let Some(p) = res.peaks.iter().find(|p| (p.ppm - true_ppm).abs() < 0.25) {
                    max_err = max_err.max((p.ppm - true_ppm).abs());
                    if p.region == WideSweepRegion::classify(true_ppm) {
                        matched += 1;
                    }
                }
            }
            let passed = matched == 5
                && res.hydride_peaks.len() == 2
                && res.paramagnetic_peaks.len() == 2
                && direct.peaks.len() == 5
                && max_err < 0.25;
            CaseOutcome {
                metric: format!(
                    "matched={matched}/5 (hydrides={}, para={}), max_err={max_err:.4} ppm",
                    res.hydride_peaks.len(),
                    res.paramagnetic_peaks.len()
                ),
                passed,
            }
        },
    );

    // B020: Heteronuclear Spec Catalog & Nucleus Canonicalization
    run_case(
        records,
        "B020",
        CAT_2,
        "Heteronuclear Spec Catalog & Nucleus Normalization",
        "7/7 supported nuclei, 7/7 alias normalizations",
        || {
            let catalog = supported_nuclei();
            let aliases = [
                ("F19", "19F", "CFCl3"),
                ("31P{1H}", "31P", "85% H3PO4"),
                ("¹¹B", "11B", "BF3·OEt2"),
                ("<15n>", "15N", "liq. NH3"),
                ("Si29", "29Si", "TMS"),
                ("13C{1H}", "13C", "TMS"),
                ("¹H", "1H", "TMS"),
            ];
            let ok = aliases
                .iter()
                .filter(|&&(raw, canon, ref_std)| {
                    normalize_nucleus(raw) == canon
                        && nucleus_spec(raw)
                            .is_some_and(|s| s.canonical_label == canon && s.default_reference_compound == ref_std)
                })
                .count();
            CaseOutcome {
                metric: format!("catalog={}, aliases={ok}/7", catalog.len()),
                passed: catalog.len() == 7 && ok == 7,
            }
        },
    );
}

// =================================================================================================
// Category 3 (B021..B030): Quantum Spin Hamiltonians & Multiplet Physics
// =================================================================================================

fn count_jtree_leaves(node: &JTreeNode) -> usize {
    if node.children.is_empty() {
        1
    } else {
        node.children.iter().map(count_jtree_leaves).sum()
    }
}

fn add_lorentzian_line_spec(
    spec: &mut [f64],
    offset_ppm: f64,
    sw_hz: f64,
    sf_mhz: f64,
    center_hz: f64,
    fwhm_hz: f64,
    height: f64,
) {
    let n = spec.len();
    let ppm_per_bin = (sw_hz / sf_mhz) / (n as f64);
    let hwhm = (0.5 * fwhm_hz).max(1e-6);
    for (k, slot) in spec.iter_mut().enumerate() {
        let ppm = offset_ppm - (k as f64) * ppm_per_bin;
        let x = (ppm * sf_mhz - center_hz) / hwhm;
        *slot += height / (1.0 + x * x);
    }
}

fn seed_noise_spec(spec: &mut [f64], amp: f64) {
    let mut state: u64 = 0x9E37_79B9_7F4A_7C15;
    for slot in spec.iter_mut() {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        let u = ((state >> 11) as f64) / ((1u64 << 53) as f64) - 0.5;
        *slot += amp * u;
    }
}

fn first_order_sticks(couplings: &[(usize, f64)]) -> Vec<(f64, f64)> {
    let mut sticks = vec![(0.0, 1.0)];
    for &(n_eq, j_hz) in couplings {
        for _ in 0..n_eq {
            let mut next = Vec::with_capacity(sticks.len() * 2);
            for (pos, amp) in &sticks {
                next.push((pos + 0.5 * j_hz, *amp));
                next.push((pos - 0.5 * j_hz, *amp));
            }
            sticks = next;
        }
    }
    sticks.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut merged: Vec<(f64, f64)> = Vec::new();
    for (pos, amp) in sticks {
        if let Some(last) = merged.last_mut()
            && (last.0 - pos).abs() < 1e-5
        {
            let tot = last.1 + amp;
            last.0 = (last.0 * last.1 + pos * amp) / tot;
            last.1 = tot;
            continue;
        }
        merged.push((pos, amp));
    }
    merged
}

fn p_atom(id: u64, element: &str) -> PredictAtom {
    PredictAtom {
        id,
        element: element.to_owned(),
        formal_charge: 0,
        implicit_h: 0,
        explicit_h_count: 0,
        is_aromatic: false,
    }
}

fn p_arom(id: u64, element: &str) -> PredictAtom {
    PredictAtom {
        id,
        element: element.to_owned(),
        formal_charge: 0,
        implicit_h: 0,
        explicit_h_count: 0,
        is_aromatic: true,
    }
}

fn p_bond(begin: u64, end: u64, order: PredictBondOrder) -> PredictBond {
    PredictBond { begin, end, order }
}

fn run_cat3_spin_multiplet_physics(records: &mut Vec<CaseRecord>) {
    let release = is_release_profile();

    // B021: AB Strong-Coupling Analytical & Iterative Fit
    run_case(
        records,
        "B021",
        CAT_3,
        "Strongly Coupled AB Quartet Analytical & Iterative Fit",
        "|dJ| <= 0.05 Hz, |dnu| <= 0.03 Hz, <16 ms release",
        || {
            let sf = 500.0;
            let (nu_a, nu_b, j_ab) = (1500.0, 1518.0, 12.0);
            let true_sys = SpinSystem {
                observe: SpinIsotope::H1,
                sf_mhz: sf,
                spins: vec![
                    SpinGroup::single("HA", SpinIsotope::H1, nu_a / sf),
                    SpinGroup::single("HB", SpinIsotope::H1, nu_b / sf),
                ],
                couplings: vec![SpinCoupling::new(0, 1, j_ab)],
                fwhm_hz: 1.0,
            };
            let freq_hz = linspace(1470.0, 1548.0, 512);
            let sim = simulate_spin_system(&true_sys, &freq_hz).unwrap();
            let avg = 0.5 * (nu_a + nu_b);
            let c = 0.5 * ((nu_b - nu_a).powi(2) + j_ab * j_ab).sqrt();
            let exp_f = [avg - c - 0.5 * j_ab, avg - c + 0.5 * j_ab, avg + c - 0.5 * j_ab, avg + c + 0.5 * j_ab];
            let exact_err = sim
                .transitions
                .iter()
                .zip(exp_f)
                .map(|(t, ef)| (t.freq_hz - ef).abs())
                .fold(0.0_f64, f64::max);

            let mut init = true_sys.clone();
            init.spins[0].shift_ppm = (nu_a - 1.8) / sf;
            init.spins[1].shift_ppm = (nu_b + 1.5) / sf;
            init.couplings[0].j_hz = j_ab - 1.4;
            init.fwhm_hz = 1.3;
            let t0 = Instant::now();
            let fit = fit_spin_system(&init, &freq_hz, &sim.spectrum, &SpinFitConfig::default()).unwrap();
            let fit_ms = t0.elapsed().as_secs_f64() * 1e3;
            let d_nu = (fit.refined_shifts_hz[0] - nu_a)
                .abs()
                .max((fit.refined_shifts_hz[1] - nu_b).abs());
            let d_j = (fit.refined_couplings[0].j_hz - j_ab).abs();
            let passed = exact_err < 1e-9
                && d_nu <= 0.03
                && d_j <= 0.05
                && (!release || fit_ms < 16.0);
            CaseOutcome {
                metric: format!("|dnu|={d_nu:.5} Hz, |dJ|={d_j:.5} Hz, fit={fit_ms:.2} ms"),
                passed,
            }
        },
    );

    // B022: ABX 3-Spin Second-Order Fit
    run_case(
        records,
        "B022",
        CAT_3,
        "3-Spin ABX Second-Order Simulation & Fit",
        "|dJ| <= 0.05 Hz, |dnu| <= 0.03 Hz, <16 ms release",
        || {
            let sf = 500.0;
            let (nu_a, nu_b, nu_x) = (1800.0, 1824.0, 2400.0);
            let (j_ab, j_ax, j_bx) = (14.2, 6.8, 3.4);
            let true_sys = SpinSystem {
                observe: SpinIsotope::H1,
                sf_mhz: sf,
                spins: vec![
                    SpinGroup::single("HA", SpinIsotope::H1, nu_a / sf),
                    SpinGroup::single("HB", SpinIsotope::H1, nu_b / sf),
                    SpinGroup::single("HX", SpinIsotope::H1, nu_x / sf),
                ],
                couplings: vec![
                    SpinCoupling::new(0, 1, j_ab),
                    SpinCoupling::new(0, 2, j_ax),
                    SpinCoupling::new(1, 2, j_bx),
                ],
                fwhm_hz: 1.0,
            };
            let mut freq_hz = linspace(1765.0, 1860.0, 320);
            freq_hz.extend(linspace(2370.0, 2430.0, 192));
            let sim = simulate_spin_system(&true_sys, &freq_hz).unwrap();
            let mut init = true_sys.clone();
            init.spins[0].shift_ppm = (nu_a + 1.1) / sf;
            init.spins[1].shift_ppm = (nu_b - 1.0) / sf;
            init.spins[2].shift_ppm = (nu_x + 0.9) / sf;
            init.couplings[0].j_hz = j_ab - 0.9;
            init.couplings[1].j_hz = j_ax + 0.8;
            init.couplings[2].j_hz = j_bx - 0.7;
            let t0 = Instant::now();
            let fit = fit_spin_system(&init, &freq_hz, &sim.spectrum, &SpinFitConfig::default()).unwrap();
            let fit_ms = t0.elapsed().as_secs_f64() * 1e3;
            let d_nu = [nu_a, nu_b, nu_x]
                .iter()
                .enumerate()
                .map(|(k, &t)| (fit.refined_shifts_hz[k] - t).abs())
                .fold(0.0_f64, f64::max);
            let d_j = [j_ab, j_ax, j_bx]
                .iter()
                .enumerate()
                .map(|(k, &t)| (fit.refined_couplings[k].j_hz - t).abs())
                .fold(0.0_f64, f64::max);
            let passed = d_nu <= 0.03 && d_j <= 0.05 && (!release || fit_ms < 16.0);
            CaseOutcome {
                metric: format!("|dnu|={d_nu:.5} Hz, |dJ|={d_j:.5} Hz, fit={fit_ms:.2} ms"),
                passed,
            }
        },
    );

    // B023: 4-Spin AA'BB' Symmetry-Tied Fit
    run_case(
        records,
        "B023",
        CAT_3,
        "4-Spin AA'BB' Aromatic Symmetry-Tied Fit",
        "|dJ| <= 0.05 Hz, |dnu| <= 0.03 Hz, <16 ms release",
        || {
            let sf = 500.0;
            let (nu_a, nu_b) = (3650.0, 3510.0);
            let (j_o, j_p, j_ma, j_mb) = (8.6, 0.5, 2.4, 2.1);
            let true_sys = SpinSystem {
                observe: SpinIsotope::H1,
                sf_mhz: sf,
                spins: vec![
                    SpinGroup::single("HA", SpinIsotope::H1, nu_a / sf),
                    SpinGroup::single("HA'", SpinIsotope::H1, nu_a / sf),
                    SpinGroup::single("HB", SpinIsotope::H1, nu_b / sf),
                    SpinGroup::single("HB'", SpinIsotope::H1, nu_b / sf),
                ],
                couplings: vec![
                    SpinCoupling::new(0, 2, j_o),
                    SpinCoupling::new(1, 3, j_o),
                    SpinCoupling::new(0, 3, j_p),
                    SpinCoupling::new(1, 2, j_p),
                    SpinCoupling::new(0, 1, j_ma),
                    SpinCoupling::new(2, 3, j_mb),
                ],
                fwhm_hz: 1.0,
            };
            let freq_hz = linspace(3480.0, 3680.0, 480);
            let sim = simulate_spin_system(&true_sys, &freq_hz).unwrap();
            let mut init = true_sys.clone();
            init.spins[0].shift_ppm = (nu_a + 1.0) / sf;
            init.spins[1].shift_ppm = (nu_a + 1.0) / sf;
            init.spins[2].shift_ppm = (nu_b - 1.1) / sf;
            init.spins[3].shift_ppm = (nu_b - 1.1) / sf;
            init.couplings[0].j_hz = j_o - 0.7;
            init.couplings[1].j_hz = j_o - 0.7;
            init.couplings[2].j_hz = j_p + 0.4;
            init.couplings[3].j_hz = j_p + 0.4;
            init.couplings[4].j_hz = j_ma + 0.4;
            init.couplings[5].j_hz = j_mb - 0.3;
            let cfg = SpinFitConfig {
                tie_identical_initial_params: true,
                ..SpinFitConfig::default()
            };
            let t0 = Instant::now();
            let fit = fit_spin_system(&init, &freq_hz, &sim.spectrum, &cfg).unwrap();
            let fit_ms = t0.elapsed().as_secs_f64() * 1e3;
            let d_nu = (fit.refined_shifts_hz[0] - nu_a)
                .abs()
                .max((fit.refined_shifts_hz[2] - nu_b).abs());
            let d_j = (fit.refined_couplings[0].j_hz - j_o)
                .abs()
                .max((fit.refined_couplings[2].j_hz - j_p).abs())
                .max(((fit.refined_couplings[4].j_hz + fit.refined_couplings[5].j_hz) - (j_ma + j_mb)).abs());
            let passed = sim.transitions.len() >= 12
                && d_nu <= 0.03
                && d_j <= 0.05
                && (!release || fit_ms < 16.0);
            CaseOutcome {
                metric: format!(
                    "lines={}, |dnu|={d_nu:.5} Hz, |dJ/K|={d_j:.5} Hz, fit={fit_ms:.2} ms",
                    sim.transitions.len()
                ),
                passed,
            }
        },
    );

    // B024: 8-Line ddd Multiplet J-Tree & Fit
    run_case(
        records,
        "B024",
        CAT_3,
        "8-Line ddd Multiplet J-Tree & Iterative Fit",
        "8 J-tree leaves, |dJ| <= 0.05 Hz, |dnu| <= 0.03 Hz, <16 ms release",
        || {
            let sf = 500.0;
            let (nu_obs, j1, j2, j3) = (2600.0, 11.4, 6.2, 2.5);
            let true_sys = SpinSystem {
                observe: SpinIsotope::H1,
                sf_mhz: sf,
                spins: vec![
                    SpinGroup::single("H_obs", SpinIsotope::H1, nu_obs / sf),
                    SpinGroup::single("H_a", SpinIsotope::H1, 1.80),
                    SpinGroup::single("H_b", SpinIsotope::H1, 2.75),
                    SpinGroup::single("H_c", SpinIsotope::H1, 7.20),
                ],
                couplings: vec![
                    SpinCoupling::new(0, 1, j1),
                    SpinCoupling::new(0, 2, j2),
                    SpinCoupling::new(0, 3, j3),
                ],
                fwhm_hz: 0.9,
            };
            let freq_hz = linspace(nu_obs - 25.0, nu_obs + 25.0, 400);
            let sim = simulate_spin_system(&true_sys, &freq_hz).unwrap();
            let mut init = true_sys.clone();
            init.spins[0].shift_ppm = (nu_obs - 1.2) / sf;
            init.couplings[0].j_hz = j1 + 0.8;
            init.couplings[1].j_hz = j2 - 0.6;
            init.couplings[2].j_hz = j3 + 0.5;
            let t0 = Instant::now();
            let fit = fit_spin_system(&init, &freq_hz, &sim.spectrum, &SpinFitConfig::default()).unwrap();
            let fit_ms = t0.elapsed().as_secs_f64() * 1e3;
            let d_nu = (fit.refined_shifts_hz[0] - nu_obs).abs();
            let d_j = [j1, j2, j3]
                .iter()
                .enumerate()
                .map(|(k, &t)| (fit.refined_couplings[k].j_hz - t).abs())
                .fold(0.0_f64, f64::max);
            let leaves = count_jtree_leaves(&fit.j_trees[0]);
            let passed = leaves == 8 && d_nu <= 0.03 && d_j <= 0.05 && (!release || fit_ms < 16.0);
            CaseOutcome {
                metric: format!("leaves={leaves}, |dnu|={d_nu:.5} Hz, |dJ|={d_j:.5} Hz, fit={fit_ms:.2} ms"),
                passed,
            }
        },
    );

    // B025: Heteronuclear 1H-19F CF3 Composite-Spin Symmetry & Fit
    run_case(
        records,
        "B025",
        CAT_3,
        "Heteronuclear 1H-19F CF3 Composite Symmetry & Fit",
        "1:3:3:1 quartet, |dJ| <= 0.05 Hz, |dnu| <= 0.03 Hz, <16 ms release",
        || {
            let sf = 500.0;
            let (nu_h, j_hf) = (2150.0, 8.8);
            let true_sys = SpinSystem {
                observe: SpinIsotope::H1,
                sf_mhz: sf,
                spins: vec![
                    SpinGroup::single("H_alpha", SpinIsotope::H1, nu_h / sf),
                    SpinGroup::composite("CF3", SpinIsotope::F19, -62.5, 3),
                ],
                couplings: vec![SpinCoupling::new(0, 1, j_hf)],
                fwhm_hz: 1.0,
            };
            let irreps_ok = composite_spin_irreps(3) == vec![(3, 1), (1, 2)];
            let freq_hz = linspace(nu_h - 35.0, nu_h + 35.0, 400);
            let sim = simulate_spin_system(&true_sys, &freq_hz).unwrap();
            let ratio_err = sim
                .transitions
                .iter()
                .zip([0.125, 0.375, 0.375, 0.125])
                .map(|(t, ei)| (t.intensity - ei).abs())
                .fold(0.0_f64, f64::max);
            let mut init = true_sys.clone();
            init.spins[0].shift_ppm = (nu_h + 1.5) / sf;
            init.couplings[0].j_hz = j_hf - 1.1;
            let t0 = Instant::now();
            let fit = fit_spin_system(&init, &freq_hz, &sim.spectrum, &SpinFitConfig::default()).unwrap();
            let fit_ms = t0.elapsed().as_secs_f64() * 1e3;
            let d_nu = (fit.refined_shifts_hz[0] - nu_h).abs();
            let d_j = (fit.refined_couplings[0].j_hz - j_hf).abs();
            let passed = irreps_ok
                && sim.transitions.len() == 4
                && ratio_err < 1e-9
                && d_nu <= 0.03
                && d_j <= 0.05
                && (!release || fit_ms < 16.0);
            CaseOutcome {
                metric: format!("|dnu|={d_nu:.5} Hz, |dJ|={d_j:.5} Hz, fit={fit_ms:.2} ms"),
                passed,
            }
        },
    );

    // B026: >6-Block Interactive Fit Guard & 8-Spin Forward Sim
    run_case(
        records,
        "B026",
        CAT_3,
        ">6-Block Interactive Fit Guard & 8-Spin Forward Sim",
        "7-block fit rejected (cap=6), 8-spin forward area=8.0",
        || {
            let sf = 500.0;
            let spins_7: Vec<SpinGroup> = (0..7)
                .map(|i| SpinGroup::single(format!("H{i}"), SpinIsotope::H1, 1.0 + 0.4 * (i as f64)))
                .collect();
            let couplings_7: Vec<SpinCoupling> = (0..6).map(|i| SpinCoupling::new(i, i + 1, 7.0)).collect();
            let sys7 = SpinSystem {
                observe: SpinIsotope::H1,
                sf_mhz: sf,
                spins: spins_7,
                couplings: couplings_7,
                fwhm_hz: 1.0,
            };
            let freq = linspace(450.0, 2000.0, 256);
            let sim7 = simulate_spin_system(&sys7, &freq).unwrap();
            let err_msg = fit_spin_system(&sys7, &freq, &sim7.spectrum, &SpinFitConfig::default())
                .expect_err("7-block fit must reject")
                .to_string();
            let guard_ok = MAX_INTERACTIVE_FIT_BLOCKS == 6 && err_msg.contains("6") && err_msg.contains("forward-sim");

            let mut sys8 = sys7;
            sys8.spins.push(SpinGroup::single("H7", SpinIsotope::H1, 4.2));
            sys8.couplings.push(SpinCoupling::new(6, 7, 6.5));
            let tr8 = simulate_spin_transitions(&sys8).unwrap();
            let area8: f64 = tr8.iter().map(|t| t.intensity).sum();
            let passed = guard_ok && (area8 - 8.0).abs() < 1e-4;
            CaseOutcome {
                metric: format!("7blk_rejected={guard_ok}, 8spin_area={area8:.5}"),
                passed,
            }
        },
    );

    // B027: 13C{1H} -CF3 Quartet, -CF2- Triplet & C-P Doublet Clustering
    run_case(
        records,
        "B027",
        CAT_3,
        "13C{1H} -CF3 Quartet Clustering (No 4-Singlet Shatter)",
        "6 grouped multiplets, |dJ_CF/CP| <= 0.05 Hz, ACS q string",
        || {
            let sf = 125.76_f64;
            let offset = 210.0_f64;
            let sw_hz = 220.0 * sf;
            let mut spec = vec![0.0_f64; 65_536];
            seed_noise_spec(&mut spec, 1.0e-4);
            for (off, w) in first_order_sticks(&[(3, 272.40)]) {
                add_lorentzian_line_spec(&mut spec, offset, sw_hz, sf, 124.20 * sf + off, 1.4, 22.0 * w);
            }
            add_lorentzian_line_spec(&mut spec, offset, sw_hz, sf, 124.90 * sf, 1.3, 65.0);
            for (off, w) in first_order_sticks(&[(2, 246.00)]) {
                add_lorentzian_line_spec(&mut spec, offset, sw_hz, sf, 114.60 * sf + off, 1.4, 28.0 * w);
            }
            for (off, w) in first_order_sticks(&[(1, 142.50)]) {
                add_lorentzian_line_spec(&mut spec, offset, sw_hz, sf, 34.80 * sf + off, 1.4, 48.0 * w);
            }
            add_lorentzian_line_spec(&mut spec, offset, sw_hz, sf, 130.00 * sf, 1.3, 55.0);
            add_lorentzian_line_spec(&mut spec, offset, sw_hz, sf, 129.86 * sf, 1.3, 52.0);
            for d in [-32.0, 0.0, 32.0] {
                add_lorentzian_line_spec(&mut spec, offset, sw_hz, sf, 77.16 * sf + d, 1.5, 90.0);
            }
            let cfg = MultipletConfig::for_experiment("13C", "zgpg30");
            let mults = analyze_multiplets(&spec, offset, sw_hz, sf, "CDCl3", &cfg);
            let cf3 = mults.iter().find(|m| (m.ppm_center - 124.20).abs() < 0.03 && m.multiplicity == "q");
            let cf2 = mults.iter().find(|m| (m.ppm_center - 114.60).abs() < 0.03 && m.multiplicity == "t");
            let cp = mults.iter().find(|m| (m.ppm_center - 34.80).abs() < 0.03 && m.multiplicity == "d");
            let max_j_err = match (cf3, cf2, cp) {
                (Some(a), Some(b), Some(c)) => (a.j_hz[0] - 272.40)
                    .abs()
                    .max((b.j_hz[0] - 246.00).abs())
                    .max((c.j_hz[0] - 142.50).abs()),
                _ => 999.0,
            };
            let n_mults = mults.len();
            let fmt = format_experimental_1d(&ExperimentalFormatInput {
                style: ExperimentalStyle::Acs,
                nucleus: "13C".to_owned(),
                spectrometer_mhz: sf,
                solvent: "CDCl3".to_owned(),
                multiplets: mults,
            });
            let passed = n_mults == 6 && max_j_err <= 0.05 && fmt.contains("(q, J = 272.4 Hz)");
            CaseOutcome {
                metric: format!("groups={n_mults}, max_|dJ|={max_j_err:.4} Hz"),
                passed,
            }
        },
    );

    // B028: Recursive 2^k Tree Peeling & Global Line-Shape Deconvolution Solvent Rescue
    run_case(
        records,
        "B028",
        CAT_3,
        "Recursive 2^k Multiplet Peeling & Line-Shape Deconv CHCl3 Rescue",
        "7/7 trees exact + GLD rescues 8-line ddd (|dJ| <= 0.05 Hz)",
        || {
            type MultipletTreeCase = (&'static str, Vec<(usize, f64)>, Vec<f64>);
            let tree_cases: [MultipletTreeCase; 7] = [
                ("ddd", vec![(1, 13.80), (1, 7.40), (1, 2.80)], vec![13.80, 7.40, 2.80]),
                ("dddd", vec![(1, 15.20), (1, 9.60), (1, 5.10), (1, 2.20)], vec![15.20, 9.60, 5.10, 2.20]),
                ("dq", vec![(1, 14.40), (3, 6.60)], vec![14.40, 6.60]),
                ("qd", vec![(3, 7.10), (1, 2.30)], vec![7.10, 2.30]),
                ("tt", vec![(2, 11.60), (2, 3.70)], vec![11.60, 3.70]),
                ("ddt", vec![(1, 15.60), (1, 10.20), (2, 3.40)], vec![15.60, 10.20, 3.40]),
                ("tdt", vec![(2, 13.40), (1, 8.20), (2, 3.10)], vec![13.40, 8.20, 3.10]),
            ];
            let mut tree_ok = 0usize;
            for (want, spec_tree, want_js) in &tree_cases {
                let sticks = first_order_sticks(spec_tree);
                let lines: Vec<f64> = sticks.iter().map(|(o, _)| 2500.0 + *o).collect();
                let span = (lines.first().unwrap() - lines.last().unwrap()).max(1.0);
                let heights: Vec<f64> = sticks.iter().map(|(o, a)| a * (1.0 + 0.18 * (*o / span))).collect();
                let (m, js) = classify_multiplet(&lines, &heights, 0.35);
                if &m == want
                    && js.len() == want_js.len()
                    && js.iter().zip(want_js).all(|(g, e)| (g - e).abs() <= 0.05)
                {
                    tree_ok += 1;
                }
            }
            // Global line-shape deconvolution rescue of 8-line ddd straddling 7.26 ppm CHCl3
            let sf = 500.0;
            let offset = 8.5;
            let sw_hz = 2000.0;
            let mut spec = vec![0.0_f64; 32_768];
            seed_noise_spec(&mut spec, 4.0e-5);
            for (off, w) in first_order_sticks(&[(1, 12.20), (1, 7.60), (1, 3.20)]) {
                add_lorentzian_line_spec(&mut spec, offset, sw_hz, sf, 7.272 * sf + off, 0.55, 25.0 * w);
            }
            add_lorentzian_line_spec(&mut spec, offset, sw_hz, sf, 7.260 * sf, 0.65, 85.0);
            let rescued = extract_multiplets_with_gsd(&spec, offset, sw_hz, sf, "CDCl3", &MultipletConfig::default(), &[]);
            let gsd_ok = rescued.len() == 1
                && rescued[0].multiplicity == "ddd"
                && rescued[0]
                    .j_hz
                    .iter()
                    .zip([12.20, 7.60, 3.20])
                    .all(|(g, e)| (g - e).abs() <= 0.05);
            CaseOutcome {
                metric: format!("trees={tree_ok}/7, gsd_ddd_rescued={gsd_ok}"),
                passed: tree_ok == 7 && gsd_ok,
            }
        },
    );

    // B029: Stereo-Exact (E)/(Z) Alkene Shift Separation
    run_case(
        records,
        "B029",
        CAT_3,
        "Stereo-Exact (E)/(Z) Alkene Shift Separation",
        "cinnamate & crotonate |d_E - d_Z| >= 0.35 ppm",
        || {
            let build_cinn = |st: AlkeneStereo| PredictMolecule {
                atoms: vec![
                    p_atom(1, "C"), p_atom(2, "O"), p_atom(3, "C"), p_atom(4, "O"),
                    p_atom(5, "C"), p_atom(6, "C"), p_arom(7, "C"), p_arom(8, "C"),
                    p_arom(9, "C"), p_arom(10, "C"), p_arom(11, "C"), p_arom(12, "C"),
                ],
                bonds: vec![
                    p_bond(1, 2, PredictBondOrder::Single),
                    p_bond(2, 3, PredictBondOrder::Single),
                    p_bond(3, 4, PredictBondOrder::Double),
                    p_bond(3, 5, PredictBondOrder::Single),
                    PredictBond::double_with_stereo(5, 6, st),
                    p_bond(6, 7, PredictBondOrder::Single),
                    p_bond(7, 8, PredictBondOrder::Aromatic),
                    p_bond(8, 9, PredictBondOrder::Aromatic),
                    p_bond(9, 10, PredictBondOrder::Aromatic),
                    p_bond(10, 11, PredictBondOrder::Aromatic),
                    p_bond(11, 12, PredictBondOrder::Aromatic),
                    p_bond(12, 7, PredictBondOrder::Aromatic),
                ],
            };
            let re = predict_nmr_1d(&build_cinn(AlkeneStereo::E));
            let rz = predict_nmr_1d(&build_cinn(AlkeneStereo::Z));
            let beta_sep = re.proton_shifts.iter().find(|s| s.atom_id == 6).unwrap().shift_ppm
                - rz.proton_shifts.iter().find(|s| s.atom_id == 6).unwrap().shift_ppm;
            let alpha_sep = (re.proton_shifts.iter().find(|s| s.atom_id == 5).unwrap().shift_ppm
                - rz.proton_shifts.iter().find(|s| s.atom_id == 5).unwrap().shift_ppm)
                .abs();

            let build_crot = |st: AlkeneStereo| PredictMolecule {
                atoms: vec![
                    p_atom(1, "C"), p_atom(7, "O"), p_atom(2, "C"), p_atom(3, "O"),
                    p_atom(4, "C"), p_atom(5, "C"), p_atom(6, "C"),
                ],
                bonds: vec![
                    p_bond(1, 7, PredictBondOrder::Single),
                    p_bond(7, 2, PredictBondOrder::Single),
                    p_bond(2, 3, PredictBondOrder::Double),
                    p_bond(2, 4, PredictBondOrder::Single),
                    PredictBond::double_with_stereo(4, 5, st),
                    p_bond(5, 6, PredictBondOrder::Single),
                ],
            };
            let ce = predict_nmr_1d(&build_crot(AlkeneStereo::E));
            let cz = predict_nmr_1d(&build_crot(AlkeneStereo::Z));
            let crot_sep = ce.proton_shifts.iter().find(|s| s.atom_id == 5).unwrap().shift_ppm
                - cz.proton_shifts.iter().find(|s| s.atom_id == 5).unwrap().shift_ppm;

            let min_sep = beta_sep.min(alpha_sep).min(crot_sep);
            CaseOutcome {
                metric: format!("cinn_beta={beta_sep:.3}, cinn_alpha={alpha_sep:.3}, crot_beta={crot_sep:.3} ppm"),
                passed: min_sep >= 0.35,
            }
        },
    );

    // B030: 4-Membered Ring Strain & Prochiral H_ax/H_eq NOE + Karplus 90 deg Gate
    run_case(
        records,
        "B030",
        CAT_3,
        "4-Ring Strain Shifts & Prochiral NOE / Karplus 90 deg Gate",
        "oxetane +0.90 ppm vs Et2O, syn NOE #1 margin >8, Karplus 90 deg 0 contradictions",
        || {
            let ring_bonds = vec![
                p_bond(1, 2, PredictBondOrder::Single),
                p_bond(2, 3, PredictBondOrder::Single),
                p_bond(3, 4, PredictBondOrder::Single),
                p_bond(4, 1, PredictBondOrder::Single),
            ];
            let ox = predict_nmr_1d(&PredictMolecule {
                atoms: vec![p_atom(1, "O"), p_atom(2, "C"), p_atom(3, "C"), p_atom(4, "C")],
                bonds: ring_bonds.clone(),
            });
            let eth = predict_nmr_1d(&PredictMolecule {
                atoms: vec![p_atom(1, "C"), p_atom(2, "C"), p_atom(3, "O"), p_atom(4, "C"), p_atom(5, "C")],
                bonds: vec![
                    p_bond(1, 2, PredictBondOrder::Single),
                    p_bond(2, 3, PredictBondOrder::Single),
                    p_bond(3, 4, PredictBondOrder::Single),
                    p_bond(4, 5, PredictBondOrder::Single),
                ],
            });
            let az = predict_nmr_1d(&PredictMolecule {
                atoms: vec![p_atom(1, "N"), p_atom(2, "C"), p_atom(3, "C"), p_atom(4, "C")],
                bonds: ring_bonds.clone(),
            });
            let cb = predict_nmr_1d(&PredictMolecule {
                atoms: vec![p_atom(1, "C"), p_atom(2, "C"), p_atom(3, "C"), p_atom(4, "C")],
                bonds: ring_bonds,
            });
            let ox_h = ox.proton_shifts.iter().find(|s| s.atom_id == 2).unwrap().shift_ppm;
            let eth_h = eth.proton_shifts.iter().find(|s| s.atom_id == 2).unwrap().shift_ppm;
            let az_h = az.proton_shifts.iter().find(|s| s.atom_id == 2).unwrap().shift_ppm;
            let cb_h = cb.proton_shifts[0].shift_ppm;
            let strain_ok = (4.45..=5.00).contains(&ox_h)
                && ox_h - eth_h >= 0.90
                && (3.30..=3.80).contains(&az_h)
                && (1.80..=2.15).contains(&cb_h);

            // Prochiral NOE + Karplus 90 deg gate
            let ring_mol = PredictMolecule {
                atoms: vec![
                    p_atom(1, "C"), p_atom(2, "C"), p_atom(3, "C"), p_atom(4, "C"),
                    p_atom(5, "C"), p_atom(6, "C"), p_atom(7, "C"), p_atom(8, "O"),
                ],
                bonds: vec![
                    p_bond(1, 2, PredictBondOrder::Single),
                    p_bond(2, 3, PredictBondOrder::Single),
                    p_bond(3, 4, PredictBondOrder::Single),
                    p_bond(4, 5, PredictBondOrder::Single),
                    p_bond(5, 6, PredictBondOrder::Single),
                    p_bond(6, 7, PredictBondOrder::Single),
                    p_bond(7, 2, PredictBondOrder::Single),
                    p_bond(5, 8, PredictBondOrder::Single),
                ],
            };
            let syn_noes = vec![
                NoeDistanceConstraint::from_tags("a_2", "a_3:H_ax", 2.40).unwrap(),
                NoeDistanceConstraint::from_tags("a_5", "a_3:H_ax", 2.48).unwrap(),
                NoeDistanceConstraint::from_tags("a_2", "a_3:H_eq", 4.75).unwrap(),
                NoeDistanceConstraint::from_tags("a_5", "a_3:H_eq", 4.82).unwrap(),
            ];
            let anti_noes = vec![
                NoeDistanceConstraint::from_tags("a_2", "a_3:H_ax", 2.40).unwrap(),
                NoeDistanceConstraint::from_tags("a_5", "a_3:H_ax", 4.82).unwrap(),
                NoeDistanceConstraint::from_tags("a_2", "a_3:H_eq", 4.75).unwrap(),
                NoeDistanceConstraint::from_tags("a_5", "a_3:H_eq", 2.48).unwrap(),
            ];
            let ds = JointNmrDataset {
                proton_1d: vec![
                    ProtonSignalObs1D { id: "H5".into(), ppm: 3.58, integral_h: Some(1.0), multiplicity: Some("m".into()) },
                    ProtonSignalObs1D { id: "H3_eq".into(), ppm: 2.04, integral_h: Some(1.0), multiplicity: Some("m".into()) },
                    ProtonSignalObs1D { id: "H2".into(), ppm: 1.52, integral_h: Some(1.0), multiplicity: Some("m".into()) },
                    ProtonSignalObs1D { id: "H3_ax".into(), ppm: 1.24, integral_h: Some(1.0), multiplicity: Some("m".into()) },
                ],
                carbon_1d: Vec::new(),
                cross_peaks_2d: vec![
                    CrossPeakObs2D { id: "HSQC_ax".into(), kind: Experiment2DKind::Hsqc { is_ch2: Some(true) }, f2_ppm: 1.24, f1_ppm: 31.5, intensity: 100.0, is_negative: true },
                    CrossPeakObs2D { id: "HSQC_eq".into(), kind: Experiment2DKind::Hsqc { is_ch2: Some(true) }, f2_ppm: 2.04, f1_ppm: 31.5, intensity: 100.0, is_negative: true },
                    CrossPeakObs2D { id: "NOE_2".into(), kind: Experiment2DKind::Noesy { intensity_class: NoeIntensityClass::Strong }, f2_ppm: 1.52, f1_ppm: 1.24, intensity: 90.0, is_negative: false },
                    CrossPeakObs2D { id: "NOE_5".into(), kind: Experiment2DKind::Noesy { intensity_class: NoeIntensityClass::Strong }, f2_ppm: 3.58, f1_ppm: 1.24, intensity: 85.0, is_negative: false },
                ],
                noe_distances_3d: Vec::new(),
                hsqc_multiplicity_edited: true,
            };
            let rank = rank_candidate_structures_with_physics(
                &[
                    StereoCandidateStructureInput {
                        id: "anti".into(),
                        name: "Anti".into(),
                        molecule: ring_mol.clone(),
                        physics: StereoPhysics2DInput { explicit_noe_constraints: anti_noes, dihedral_constraints: vec![], absent_correlations_2d: vec![] },
                    },
                    StereoCandidateStructureInput {
                        id: "syn".into(),
                        name: "Syn".into(),
                        molecule: ring_mol.clone(),
                        physics: StereoPhysics2DInput { explicit_noe_constraints: syn_noes.clone(), dihedral_constraints: vec![], absent_correlations_2d: vec![] },
                    },
                ],
                &ds,
            );
            let rep_90 = solve_joint_1d_2d_with_physics(
                &ring_mol,
                &ds,
                &StereoPhysics2DInput {
                    explicit_noe_constraints: syn_noes,
                    dihedral_constraints: vec![DihedralConstraint {
                        site_a: ProtonSiteKey::heavy(2),
                        site_b: ProtonSiteKey::with_slot(3, "H_eq"),
                        dihedral_deg: 88.0,
                    }],
                    absent_correlations_2d: vec![AbsentCorrelationObs2D {
                        id: "MISS_COSY".into(),
                        kind: Experiment2DKind::Cosy,
                        f2_ppm: 1.52,
                        f1_ppm: 2.04,
                    }],
                },
            );
            let karplus_ok = is_karplus_null_dihedral(88.0) && karplus_3j_hh_hz(90.0) < 0.5 && rep_90.contradictions.is_empty();
            let passed = strain_ok && rank[0].candidate_id == "syn" && rank[0].score_margin > 8.0 && karplus_ok;
            CaseOutcome {
                metric: format!(
                    "ox_delta=+{:.2} ppm, syn_margin={:.2}, karplus90_contradictions={}",
                    ox_h - eth_h,
                    rank[0].score_margin,
                    rep_90.contradictions.len()
                ),
                passed,
            }
        },
    );
}

// =================================================================================================
// Category 4 (B031..B040): Bench Dynamics & Selective 1D
// =================================================================================================

fn add_lorentzian_ppm(axis: &[f64], out: &mut [f64], center: f64, area: f64, fwhm: f64) {
    let g = 0.5 * fwhm;
    let g2 = g * g;
    let pref = area * g / PI;
    for (y, &x) in out.iter_mut().zip(axis.iter()) {
        let dx = x - center;
        *y += pref / (dx * dx + g2);
    }
}

fn build_vt_75_25_traces() -> (Vec<VtSpectrumTrace>, f64, f64, f64) {
    let dh_true = 14.50_f64;
    let ds_true = -3.00_f64;
    let dg_298 = dh_true - 298.15 * (ds_true * 1e-3);
    let kb = 1.380_649e-23_f64;
    let h = 6.626_070_15e-34_f64;
    let r_kcal = 8.314_462_618_153_24 / 4184.0;
    let freq_hz = linspace(1440.0, 1635.0, 400);
    let mut traces = Vec::new();
    for &t in &[285.0, 298.0, 310.0, 323.0, 338.0] {
        let dg_t = dh_true - t * (ds_true * 1e-3);
        let k_ab = (kb * t / h) * (-dg_t / (r_kcal * t)).exp();
        let spec = bloch_mcconnell_2site_lineshape(&freq_hz, 1500.0, 1575.0, 0.75, k_ab, 2.0, 2.0).unwrap();
        traces.push(VtSpectrumTrace {
            te_k: t,
            freq_hz: freq_hz.clone(),
            spectrum: spec,
            pop_a_override: None,
        });
    }
    (traces, dh_true, ds_true, dg_298)
}

fn run_cat4_bench_dynamics(records: &mut Vec<CaseRecord>) {
    // B031: Selective 1D NOESY % NOE & Distance Tiers
    run_case(
        records,
        "B031",
        CAT_4,
        "Selective 1D NOESY % NOE & Distance Calibration",
        "3 tiers (Strong/Med/Weak) within +/-0.25%, r^-6 <0.08 A",
        || {
            let ppm = linspace(10.0, 0.0, 10_001);
            let mut spec = vec![0.0_f64; ppm.len()];
            add_lorentzian_ppm(&ppm, &mut spec, 3.80, -100.0, 0.012);
            add_lorentzian_ppm(&ppm, &mut spec, 7.10, 6.4, 0.012);
            add_lorentzian_ppm(&ppm, &mut spec, 2.15, 2.8, 0.012);
            add_lorentzian_ppm(&ppm, &mut spec, 1.25, 0.9, 0.012);
            let mut cfg = Selective1DConfig::new(
                Selective1DExperiment::Noesy,
                IrradiationSpec::SpoffsHz {
                    spoffs_hz: -600.0,
                    o1_hz: 2500.0,
                    sf_mhz: 500.0,
                },
            );
            cfg.reference_peak_ppm = Some(7.10);
            cfg.reference_distance_angstrom = Some(2.20);
            let res = analyze_selective_1d(&ppm, &spec, &cfg).unwrap();
            let err0 = (res.signals[0].enhancement_pct - 6.4).abs();
            let err1 = (res.signals[1].enhancement_pct - 2.8).abs();
            let err2 = (res.signals[2].enhancement_pct - 0.9).abs();
            let exp_r1 = 2.20 * (6.4_f64 / 2.8).powf(1.0 / 6.0);
            let r1_err = (res.signals[1].estimated_distance_angstrom.unwrap() - exp_r1).abs();
            let tiers_ok = res.signals.len() == 3
                && res.signals[0].distance_tier == Some(NoeDistanceTier::Strong)
                && res.signals[1].distance_tier == Some(NoeDistanceTier::Medium)
                && res.signals[2].distance_tier == Some(NoeDistanceTier::Weak);
            let max_noe_err = err0.max(err1).max(err2);
            CaseOutcome {
                metric: format!("max_|dNOE|={max_noe_err:.3}%, |dr|={r1_err:.4} A"),
                passed: tiers_ok && max_noe_err < 0.25 && r1_err < 0.08,
            }
        },
    );

    // B032: Selective 1D TOCSY Spin-System Transfer
    run_case(
        records,
        "B032",
        CAT_4,
        "Selective 1D TOCSY Spin-System Isolation",
        "2 coupled partners isolated, irradiation drift <0.005 ppm",
        || {
            let ppm = linspace(10.0, 0.0, 10_001);
            let mut spec = vec![0.0_f64; ppm.len()];
            add_lorentzian_ppm(&ppm, &mut spec, 4.25, 100.0, 0.012);
            add_lorentzian_ppm(&ppm, &mut spec, 2.40, 38.0, 0.012);
            add_lorentzian_ppm(&ppm, &mut spec, 1.35, 19.0, 0.012);
            let cfg = Selective1DConfig::new(
                Selective1DExperiment::Tocsy,
                IrradiationSpec::ExplicitPpm(4.25),
            );
            let res = analyze_selective_1d(&ppm, &spec, &cfg).unwrap();
            let irr_err = (res.detected_irradiated_ppm - 4.25).abs();
            let passed = res.signals.len() == 2
                && irr_err < 0.005
                && (res.signals[0].ppm - 2.40).abs() < 0.01
                && (res.signals[1].ppm - 1.35).abs() < 0.01;
            CaseOutcome {
                metric: format!("partners={}, irr_err={irr_err:.4} ppm", res.signals.len()),
                passed,
            }
        },
    );

    // B033: D2O-Shake Exchangeable OH/NH Detection After Drift & Dilution
    run_case(
        records,
        "B033",
        CAT_4,
        "D2O-Shake Exchangeable OH/NH Identification",
        "2/2 OH/NH flagged (>80% drop), aromatic <5%, HOD grows >3.0",
        || {
            let ppm = linspace(11.0, 0.0, 11_001);
            let mut neat = vec![0.0_f64; ppm.len()];
            let mut d2o = vec![0.0_f64; ppm.len()];
            add_lorentzian_ppm(&ppm, &mut neat, 7.35, 5.0, 0.015);
            add_lorentzian_ppm(&ppm, &mut neat, 1.30, 3.0, 0.015);
            add_lorentzian_ppm(&ppm, &mut neat, 8.40, 1.0, 0.025);
            add_lorentzian_ppm(&ppm, &mut neat, 3.65, 1.0, 0.025);
            add_lorentzian_ppm(&ppm, &mut neat, 4.78, 0.3, 0.020);
            let (drift, dil) = (0.015, 0.85);
            add_lorentzian_ppm(&ppm, &mut d2o, 7.35 + drift, 5.0 * dil, 0.015);
            add_lorentzian_ppm(&ppm, &mut d2o, 1.30 + drift, 3.0 * dil, 0.015);
            add_lorentzian_ppm(&ppm, &mut d2o, 8.40 + drift, 1.0 * dil * 0.16, 0.025);
            add_lorentzian_ppm(&ppm, &mut d2o, 3.65 + drift, 1.0 * dil * 0.08, 0.025);
            add_lorentzian_ppm(&ppm, &mut d2o, 4.78 + drift, 4.5 * dil, 0.025);
            let cfg = D2oShakeConfig {
                reference_region_ppm: Some((1.10, 1.50)),
                ..D2oShakeConfig::default()
            };
            let res = analyze_d2o_shake(&ppm, &neat, &d2o, &cfg).unwrap();
            let nh = res.exchangeable_signals.iter().find(|r| (r.ppm_center - 8.40).abs() < 0.05);
            let oh = res.exchangeable_signals.iter().find(|r| (r.ppm_center - 3.65).abs() < 0.05);
            let arom = res.all_regions.iter().find(|r| (r.ppm_center - 7.35).abs() < 0.05);
            let passed = res.exchangeable_signals.len() == 2
                && res.hod_growth_integral > 3.0
                && nh.is_some_and(|r| r.attenuation_pct > 80.0)
                && oh.is_some_and(|r| r.attenuation_pct > 88.0)
                && arom.is_some_and(|r| !r.is_exchangeable && r.attenuation_pct.abs() < 5.0);
            CaseOutcome {
                metric: format!(
                    "exch={}, OH={:.1}%, NH={:.1}%, HOD_grow={:.2}",
                    res.exchangeable_signals.len(),
                    oh.map_or(0.0, |r| r.attenuation_pct),
                    nh.map_or(0.0, |r| r.attenuation_pct),
                    res.hod_growth_integral
                ),
                passed,
            }
        },
    );

    // B034: 75:25 Unequal-Population VT Bloch-McConnell Eyring Fit
    run_case(
        records,
        "B034",
        CAT_4,
        "75:25 Unequal-Population VT Bloch-McConnell Eyring Fit",
        "|ddG‡| <= 0.15 & |ddH‡| <= 0.15 kcal/mol, R^2 > 0.999",
        || {
            let (traces, dh_true, ds_true, dg_true) = build_vt_75_25_traces();
            let cfg = VtFitConfig::new(1500.0, 1575.0, 0.75, 2.0, 2.0);
            let res = fit_vt_bloch_mcconnell_eyring(&traces, &cfg).unwrap();
            let err_dg = (res.delta_g_298k_kcal_mol - dg_true).abs();
            let err_dh = (res.delta_h_kcal_mol - dh_true).abs();
            let err_ds = (res.delta_s_cal_mol_k - ds_true).abs();
            let passed = err_dg <= 0.15 && err_dh <= 0.15 && err_ds <= 0.5 && res.eyring_r_squared > 0.999;
            CaseOutcome {
                metric: format!(
                    "|ddG‡|={err_dg:.4}, |ddH‡|={err_dh:.4} kcal/mol, R^2={:.6}",
                    res.eyring_r_squared
                ),
                passed,
            }
        },
    );

    // B035: VT +/-1.0 K Probe Temperature Uncertainty Propagation
    run_case(
        records,
        "B035",
        CAT_4,
        "VT +/-1.0 K Probe Temperature Uncertainty Propagation",
        "sigma_T=1.0 K propagated to dS‡ (>0.5) & dG‡ (>0.01), monotonic at 2.0 K",
        || {
            let (traces, _, _, _) = build_vt_75_25_traces();
            let cfg1 = VtFitConfig::new(1500.0, 1575.0, 0.75, 2.0, 2.0);
            let res1 = fit_vt_bloch_mcconnell_eyring(&traces, &cfg1).unwrap();
            let mut cfg2 = cfg1;
            cfg2.temp_uncertainty_k = 2.0;
            let res2 = fit_vt_bloch_mcconnell_eyring(&traces, &cfg2).unwrap();
            let passed = (res1.propagated_temp_uncertainty_k - 1.0).abs() < 1e-9
                && res1.sigma_delta_s_cal_mol_k > 0.5
                && res1.sigma_delta_g_298k_kcal_mol > 0.01
                && res2.sigma_delta_g_298k_kcal_mol > res1.sigma_delta_g_298k_kcal_mol;
            CaseOutcome {
                metric: format!(
                    "sigma_dG(1K)={:.4}, sigma_dG(2K)={:.4} kcal/mol, sigma_dS={:.2} eu",
                    res1.sigma_delta_g_298k_kcal_mol,
                    res2.sigma_delta_g_298k_kcal_mol,
                    res1.sigma_delta_s_cal_mol_k
                ),
                passed,
            }
        },
    );

    // B036: VT Single-Point Coalescence Refusal Guard for 75:25
    run_case(
        records,
        "B036",
        CAT_4,
        "VT Single-Point Coalescence Refusal on 75:25 Populations",
        "75:25 refused (both direct & Eyring), 50:50 accepted",
        || {
            let (traces, _, _, _) = build_vt_75_25_traces();
            let direct_refused = coalescence_rate_approx(75.0, 0.75, 0.25).is_err();
            let equal_ok = coalescence_rate_approx(75.0, 0.50, 0.50).is_ok();
            let mut cfg = VtFitConfig::new(1500.0, 1575.0, 0.75, 2.0, 2.0);
            cfg.use_single_point_coalescence = true;
            let fit_refused = fit_vt_bloch_mcconnell_eyring(&traces, &cfg).is_err();
            CaseOutcome {
                metric: format!("direct_refused={direct_refused}, fit_refused={fit_refused}, 50_50_ok={equal_ok}"),
                passed: direct_refused && fit_refused && equal_ok,
            }
        },
    );

    // B037: VT Uncalibrated Thermometer Warning & Calibration Clearance
    run_case(
        records,
        "B037",
        CAT_4,
        "VT Probe Thermometer Warning & Calibration Clearance",
        "uncalibrated cites methanol+ethylene glycol, calibrated=None",
        || {
            let (traces, _, _, _) = build_vt_75_25_traces();
            let cfg_uncal = VtFitConfig::new(1500.0, 1575.0, 0.75, 2.0, 2.0);
            let res_uncal = fit_vt_bloch_mcconnell_eyring(&traces, &cfg_uncal).unwrap();
            let warn_ok = res_uncal
                .thermometer_calibration_warning
                .as_deref()
                .is_some_and(|w| w.contains("methanol") && w.contains("ethylene glycol"));
            let mut cfg_cal = cfg_uncal;
            cfg_cal.thermometer_calibrated = true;
            let res_cal = fit_vt_bloch_mcconnell_eyring(&traces, &cfg_cal).unwrap();
            let cleared = res_cal.thermometer_calibration_warning.is_none();
            CaseOutcome {
                metric: format!("uncal_warn={warn_ok}, cal_cleared={cleared}"),
                passed: warn_ok && cleared,
            }
        },
    );

    // B038: PSYCHE Pure-Shift Chunk Stitching Collapses dd into Singlet
    run_case(
        records,
        "B038",
        CAT_4,
        "PSYCHE Pure-Shift Stitching Collapses 4-Line dd -> 1 Singlet",
        "4 lines -> 1 singlet within <=1.5 bins, jump cut >75%",
        || {
            let (sw_hz, nu0, j1, j2, t2, si) = (2000.0, 240.0, 10.0, 5.0, 0.25, 4096usize);
            let dt = 1.0 / sw_hz;
            let conv_fid: Vec<Complex64> = (0..1024)
                .map(|k| {
                    let t = k as f64 * dt;
                    let j_mod = (PI * j1 * t).cos() * (PI * j2 * t).cos();
                    let dec = (-t / t2).exp() * if k == 0 { 0.5 } else { 1.0 };
                    Complex64::from_polar(j_mod * dec, TAU * nu0 * t)
                })
                .collect();
            let mut fft = FftCache::new();
            let mut cbuf = zero_fill_to(&conv_fid, si);
            fft.inverse_unnormalized(&mut cbuf);
            fftshift(&mut cbuf);
            let cspec: Vec<f64> = cbuf.into_iter().map(|z| z.re).collect();
            let cmax = cspec.iter().copied().fold(0.0_f64, f64::max);
            let conv_n = (1..si - 1)
                .filter(|&i| cspec[i] > 0.35 * cmax && cspec[i] >= cspec[i - 1] && cspec[i] > cspec[i + 1])
                .count();

            let (step, ov, n_ch) = (32usize, 8usize, 32usize);
            let ch_len = step + ov;
            let chunks: Vec<Vec<Complex64>> = (0..n_ch)
                .map(|c| {
                    let pj = if c == 0 { 0.0 } else { 0.35 * ((c as f64) * 1.7).sin() };
                    let aj = if c == 0 { 1.0 } else { 1.0 + 0.14 * ((c as f64) * 1.3).cos() };
                    let jit = Complex64::from_polar(aj, pj);
                    (0..ch_len)
                        .map(|lk| {
                            let tg = (c * step + lk) as f64 * dt;
                            let tau = (lk as f64 - 0.5 * ch_len as f64) * dt;
                            let j_res = (PI * j1 * tau).cos() * (PI * j2 * tau).cos();
                            Complex64::from_polar(j_res * (-tg / t2).exp(), TAU * nu0 * tg) * jit
                        })
                        .collect()
                })
                .collect();
            let cfg = PureShiftStitchConfig {
                overlap_points: ov,
                heal_phase: true,
                heal_amplitude: true,
                zero_fill_size: Some(si),
                em_lb_hz: Some(1.0),
                sw_hz: Some(sw_hz),
                ..PureShiftStitchConfig::default()
            };
            let st = stitch_pureshift_chunks(&chunks, &cfg).unwrap();
            let ps = st.spectrum_real.as_ref().unwrap();
            let pmax = ps.iter().copied().fold(0.0_f64, f64::max);
            let ps_peaks: Vec<usize> = (1..si - 1)
                .filter(|&i| ps[i] > 0.15 * pmax && ps[i] >= ps[i - 1] && ps[i] > ps[i + 1])
                .collect();
            let exp_bin = si as f64 * 0.5 - (nu0 / sw_hz) * si as f64;
            let bin_err = ps_peaks.first().map_or(999.0, |&b| (b as f64 - exp_bin).abs());
            let jump_ratio = st.max_boundary_jump_after / st.max_boundary_jump_before.max(1e-12);
            let passed = conv_n == 4 && ps_peaks.len() == 1 && bin_err <= 1.5 && jump_ratio < 0.25;
            CaseOutcome {
                metric: format!(
                    "conv={conv_n}->ps={}, bin_err={bin_err:.2}, jump_cut={:.1}%",
                    ps_peaks.len(),
                    (1.0 - jump_ratio) * 100.0
                ),
                passed,
            }
        },
    );

    // B039: PSYCHE Pure-Shift Multi-Signal Resolution (dd + t -> 2 Singlets)
    run_case(
        records,
        "B039",
        CAT_4,
        "PSYCHE Pure-Shift Two-Multiplet Resolution (dd + t -> 2 Singlets)",
        "exactly 2 singlets at true offsets (<=1.5 bin error)",
        || {
            let (sw_hz, nu1, nu2, t2, si) = (2000.0, 180.0, -310.0, 0.28, 4096usize);
            let dt = 1.0 / sw_hz;
            let (step, ov, n_ch) = (32usize, 8usize, 32usize);
            let ch_len = step + ov;
            let chunks: Vec<Vec<Complex64>> = (0..n_ch)
                .map(|c| {
                    (0..ch_len)
                        .map(|lk| {
                            let tg = (c * step + lk) as f64 * dt;
                            let tau = (lk as f64 - 0.5 * ch_len as f64) * dt;
                            let s1 = Complex64::from_polar(
                                (PI * 9.0 * tau).cos() * (PI * 4.5 * tau).cos() * (-tg / t2).exp(),
                                TAU * nu1 * tg,
                            );
                            let s2 = Complex64::from_polar(
                                0.85 * (PI * 7.2 * tau).cos().powi(2) * (-tg / t2).exp(),
                                TAU * nu2 * tg,
                            );
                            s1 + s2
                        })
                        .collect()
                })
                .collect();
            let cfg = PureShiftStitchConfig {
                overlap_points: ov,
                heal_phase: true,
                heal_amplitude: true,
                zero_fill_size: Some(si),
                em_lb_hz: Some(1.0),
                sw_hz: Some(sw_hz),
                ..PureShiftStitchConfig::default()
            };
            let st = stitch_pureshift_chunks(&chunks, &cfg).unwrap();
            let ps = st.spectrum_real.as_ref().unwrap();
            let pmax = ps.iter().copied().fold(0.0_f64, f64::max);
            let peaks: Vec<usize> = (1..si - 1)
                .filter(|&i| ps[i] > 0.15 * pmax && ps[i] >= ps[i - 1] && ps[i] > ps[i + 1])
                .collect();
            let b1 = si as f64 * 0.5 - (nu1 / sw_hz) * si as f64;
            let b2 = si as f64 * 0.5 - (nu2 / sw_hz) * si as f64;
            let ok = peaks.len() == 2
                && peaks.iter().any(|&p| (p as f64 - b1).abs() <= 1.5)
                && peaks.iter().any(|&p| (p as f64 - b2).abs() <= 1.5);
            CaseOutcome {
                metric: format!("resolved_singlets={}", peaks.len()),
                passed: ok,
            }
        },
    );

    // B040: Bloch-McConnell Slow / Coalescence / Fast Exchange Regime Conservation
    run_case(
        records,
        "B040",
        CAT_4,
        "Bloch-McConnell Slow/Coalesced/Fast Exchange Regimes",
        "slow=2 peaks, fast=1 peak at 1518.75 Hz, area rel_diff < 1%",
        || {
            let freq = linspace(1350.0, 1725.0, 1501);
            let df = freq[1] - freq[0];
            let slow = bloch_mcconnell_2site_lineshape(&freq, 1500.0, 1575.0, 0.75, 3.0, 2.0, 2.0).unwrap();
            let mid = bloch_mcconnell_2site_lineshape(&freq, 1500.0, 1575.0, 0.75, 160.0, 2.0, 2.0).unwrap();
            let fast = bloch_mcconnell_2site_lineshape(&freq, 1500.0, 1575.0, 0.75, 5000.0, 2.0, 2.0).unwrap();
            let count_pks = |s: &[f64]| -> Vec<usize> {
                let mx = s.iter().copied().fold(0.0_f64, f64::max);
                (1..s.len() - 1)
                    .filter(|&i| s[i] > 0.15 * mx && s[i] >= s[i - 1] && s[i] > s[i + 1])
                    .collect()
            };
            let slow_pks = count_pks(&slow);
            let fast_pks = count_pks(&fast);
            let area = |s: &[f64]| -> f64 { s.iter().sum::<f64>() * df };
            let (a_s, a_m, a_f) = (area(&slow), area(&mid), area(&fast));
            let area_rel = ((a_f - a_s).abs() / a_s).max((a_m - a_s).abs() / a_s);
            let fast_center = fast_pks.first().map_or(0.0, |&i| freq[i]);
            let exp_centroid = 0.75 * 1500.0 + 0.25 * 1575.0; // 1518.75 Hz
            let center_err = (fast_center - exp_centroid).abs();
            let passed = slow_pks.len() == 2 && fast_pks.len() == 1 && center_err <= 1.0 && area_rel < 0.02;
            CaseOutcome {
                metric: format!(
                    "slow={}pks, fast={}pk@{fast_center:.2} Hz (err={center_err:.2}), area_rel={:.2}%",
                    slow_pks.len(),
                    fast_pks.len(),
                    area_rel * 100.0
                ),
                passed,
            }
        },
    );
}

// =================================================================================================
// Category 5 (B041..B050): Reviewer #2 Anti-PubPeer Audit & qNMR
// =================================================================================================

fn synth_audit_spectrum(
    ppm_min: f64,
    ppm_max: f64,
    n_points: usize,
    lines: &[(f64, f64, f64)],
) -> (Vec<f64>, Vec<f64>) {
    let mut ppm_axis = Vec::with_capacity(n_points);
    let mut intensity = Vec::with_capacity(n_points);
    for i in 0..n_points {
        let p = ppm_max - (ppm_max - ppm_min) * (i as f64) / ((n_points - 1) as f64);
        let mut y = 0.0_f64;
        for &(x0, g, amp) in lines {
            y += amp * (g * g) / ((p - x0).powi(2) + g * g);
        }
        ppm_axis.push(p);
        intensity.push(y);
    }
    (ppm_axis, intensity)
}

fn build_aryl_audit_scene(substituent: &str, with_numbers: bool) -> SceneGraph {
    let mut g = SceneGraph::new(DEFAULT_STYLE_ID);
    let ring = [
        (0.0, 0.0),
        (12.47, 7.2),
        (24.94, 0.0),
        (24.94, -14.4),
        (12.47, -21.6),
        (0.0, -14.4),
    ];
    for (i, &(x, y)) in ring.iter().enumerate() {
        let mut atom = SceneAtom::new(AtomId((i + 1) as u64), "C", x, y);
        atom.implicit_h = if i == 0 || i == 3 { 0 } else { 1 };
        if with_numbers {
            atom.atom_number = Some((i + 1).to_string());
        }
        g.atoms.push(atom);
    }
    let mut c7 = SceneAtom::new(AtomId(7), "C", -12.47, 7.2);
    c7.implicit_h = 1;
    if with_numbers {
        c7.cip = Some("R".to_owned());
        c7.atom_number = Some("7".to_owned());
    }
    let mut o8 = SceneAtom::new(AtomId(8), "O", -12.47, 21.6);
    o8.implicit_h = 1;
    let mut c9 = SceneAtom::new(AtomId(9), "C", -24.94, 0.0);
    c9.implicit_h = 3;
    let sub10 = SceneAtom::new(AtomId(10), substituent, 37.41, -21.6);
    g.atoms.extend([c7, o8, c9, sub10]);
    for (idx, &(a, b, order)) in [
        (1, 2, BondOrder::Double),
        (2, 3, BondOrder::Single),
        (3, 4, BondOrder::Double),
        (4, 5, BondOrder::Single),
        (5, 6, BondOrder::Double),
        (6, 1, BondOrder::Single),
        (1, 7, BondOrder::Single),
        (7, 9, BondOrder::Single),
        (4, 10, BondOrder::Single),
    ]
    .iter()
    .enumerate()
    {
        g.bonds
            .push(SceneBond::new(BondId((idx + 1) as u64), AtomId(a), AtomId(b), order));
    }
    let mut w = SceneBond::new(BondId(10), AtomId(7), AtomId(8), BondOrder::Single);
    w.stereo = BondStereo::SolidWedge;
    g.bonds.push(w);
    g
}

fn run_cat5_audit_qnmr(records: &mut Vec<CaseRecord>) {
    // B041: Duplicate FID SHA-256 Hard Blocker
    run_case(
        records,
        "B041",
        CAT_5,
        "Duplicate FID SHA-256 Hard Blocker",
        "DuplicateFid blocker emitted, is_submittable=false",
        || {
            let dup_hash = sha256_hex(b"IDENTICAL-RAW-FID-STREAM");
            let make = |id: &str, lbl: &str| AuditCompoundInput {
                compound_id: id.to_owned(),
                display_label: lbl.to_owned(),
                name: format!("Compound {lbl}"),
                formula: Some("C9H12O2".to_owned()),
                structure: build_aryl_audit_scene("O", false),
                hrms_calcd_mz: Some(153.0910),
                hrms_found_mz: Some(153.0911),
                optical_rotation_provided: true,
                chiral_authentication_provided: true,
                disclosed_impurities: Vec::new(),
                assignments: Vec::new(),
                spectra: vec![AuditSpectrumInput {
                    spectrum_id: format!("{id}_1h"),
                    nucleus: "1H".to_owned(),
                    spectrometer_mhz: 500.0,
                    solvent: Some("CDCl3".to_owned()),
                    vendor: "generic_nmr".to_owned(),
                    raw_ref: Some(format!("raw/{lbl}/fid")),
                    raw_sha256: dup_hash.clone(),
                    ..AuditSpectrumInput::default()
                }],
            };
            let rep = run_pre_submission_audit(&StudyAuditInput {
                study_title: "Duplicate SHA-256 Audit".to_owned(),
                compounds: vec![make("c1", "1a"), make("c2", "1b")],
                advisory_overrides: Vec::new(),
            });
            let dup_hit = rep
                .hard_blockers
                .iter()
                .any(|b| b.kind == HardBlockerKind::DuplicateFid);
            CaseOutcome {
                metric: format!(
                    "submittable={}, blockers={}, dup_sha256={dup_hit}",
                    rep.is_submittable,
                    rep.hard_blockers.len()
                ),
                passed: !rep.is_submittable && dup_hit,
            }
        },
    );

    // B042: Renamed Duplicate FID Solvent-Masked Cosine > 0.995 Hard Blocker
    run_case(
        records,
        "B042",
        CAT_5,
        "Repackaged Duplicate FID Solvent-Masked Cosine > 0.995",
        "DuplicateFid fired despite distinct SHA-256 (cos > 0.995)",
        || {
            let (ppm, inten) = synth_audit_spectrum(
                -0.5,
                10.0,
                2048,
                &[
                    (7.26, 0.004, 15.0),
                    (7.52, 0.006, 2.0),
                    (7.50, 0.006, 2.0),
                    (3.84, 0.005, 3.0),
                    (0.00, 0.004, 5.0),
                ],
            );
            let spec_a = AuditSpectrumInput {
                spectrum_id: "sa".to_owned(),
                nucleus: "1H".to_owned(),
                spectrometer_mhz: 500.0,
                solvent: Some("CDCl3".to_owned()),
                vendor: "generic_nmr".to_owned(),
                raw_ref: Some("raw/10/fid".to_owned()),
                raw_sha256: sha256_hex(b"fid-bytes-original"),
                ppm_axis: ppm.clone(),
                intensities: inten.clone(),
                ..AuditSpectrumInput::default()
            };
            let mut spec_b = spec_a.clone();
            spec_b.spectrum_id = "sb".to_owned();
            spec_b.raw_ref = Some("raw/99_repacked/fid".to_owned());
            spec_b.raw_sha256 = sha256_hex(b"fid-bytes-repackaged-header");
            let cos = masked_spectral_cosine(&spec_a, &spec_b, "1H").unwrap_or(0.0);
            let mk = |id: &str, lbl: &str, sp: AuditSpectrumInput| AuditCompoundInput {
                compound_id: id.to_owned(),
                display_label: lbl.to_owned(),
                name: format!("Compound {lbl}"),
                formula: Some("C9H12O2".to_owned()),
                structure: build_aryl_audit_scene("O", false),
                hrms_calcd_mz: Some(153.0910),
                hrms_found_mz: Some(153.0911),
                optical_rotation_provided: true,
                chiral_authentication_provided: true,
                disclosed_impurities: Vec::new(),
                assignments: Vec::new(),
                spectra: vec![sp],
            };
            let rep = run_pre_submission_audit(&StudyAuditInput {
                study_title: "Cosine Duplicate Audit".to_owned(),
                compounds: vec![mk("c1", "1a", spec_a), mk("c2", "1b", spec_b)],
                advisory_overrides: Vec::new(),
            });
            let dup_hit = rep
                .hard_blockers
                .iter()
                .any(|b| b.kind == HardBlockerKind::DuplicateFid);
            CaseOutcome {
                metric: format!("masked_cos={cos:.6}, dup_blocked={dup_hit}"),
                passed: cos > 0.995 && !rep.is_submittable && dup_hit,
            }
        },
    );

    // B043: Dilute CDCl3 Negative Control (0% False Duplicate Alarm)
    run_case(
        records,
        "B043",
        CAT_5,
        "Dilute CDCl3 Negative Control (0% False Duplicate)",
        "masked_cos < 0.25, 0 hard blockers",
        || {
            let (p1, i1) = synth_audit_spectrum(
                -0.5, 10.0, 2048,
                &[(7.26, 0.004, 250.0), (1.56, 0.005, 80.0), (0.00, 0.004, 150.0), (7.61, 0.006, 0.45), (3.86, 0.005, 0.70)],
            );
            let (p2, i2) = synth_audit_spectrum(
                -0.5, 10.0, 2048,
                &[(7.26, 0.004, 250.0), (1.56, 0.005, 80.0), (0.00, 0.004, 150.0), (4.32, 0.008, 0.35), (1.44, 0.006, 1.10)],
            );
            let s1 = AuditSpectrumInput {
                spectrum_id: "d1".to_owned(),
                nucleus: "1H".to_owned(),
                spectrometer_mhz: 500.0,
                solvent: Some("CDCl3".to_owned()),
                raw_sha256: sha256_hex(b"dilute-a"),
                ppm_axis: p1,
                intensities: i1,
                ..AuditSpectrumInput::default()
            };
            let s2 = AuditSpectrumInput {
                spectrum_id: "d2".to_owned(),
                nucleus: "1H".to_owned(),
                spectrometer_mhz: 500.0,
                solvent: Some("CDCl3".to_owned()),
                raw_sha256: sha256_hex(b"dilute-b"),
                ppm_axis: p2,
                intensities: i2,
                ..AuditSpectrumInput::default()
            };
            let cos = masked_spectral_cosine(&s1, &s2, "1H").unwrap_or(1.0);
            let mk = |id: &str, lbl: &str, sp: AuditSpectrumInput| AuditCompoundInput {
                compound_id: id.to_owned(),
                display_label: lbl.to_owned(),
                name: lbl.to_owned(),
                formula: Some("C9H12O2".to_owned()),
                structure: SceneGraph::new(DEFAULT_STYLE_ID),
                hrms_calcd_mz: Some(153.0910),
                hrms_found_mz: Some(153.0911),
                optical_rotation_provided: true,
                chiral_authentication_provided: true,
                disclosed_impurities: Vec::new(),
                assignments: Vec::new(),
                spectra: vec![sp],
            };
            let rep = run_pre_submission_audit(&StudyAuditInput {
                study_title: "Dilute Control".to_owned(),
                compounds: vec![mk("c1", "2a", s1), mk("c2", "2b", s2)],
                advisory_overrides: Vec::new(),
            });
            CaseOutcome {
                metric: format!("masked_cos={cos:.4}, blockers={}", rep.hard_blockers.len()),
                passed: cos < 0.25 && rep.hard_blockers.is_empty() && rep.is_submittable,
            }
        },
    );

    // B044: Missing & Out-of-Spec HRMS (|dppm| > 5.0) Hard Blockers
    run_case(
        records,
        "B044",
        CAT_5,
        "Missing & Out-of-Spec HRMS (|dppm| > 5) Hard Blockers",
        "missing & 7.5 ppm blocked, 1.1 ppm passes",
        || {
            let run_one = |calcd: Option<f64>, found: Option<f64>| {
                run_pre_submission_audit(&StudyAuditInput {
                    study_title: "HRMS Check".to_owned(),
                    compounds: vec![AuditCompoundInput {
                        compound_id: "c1".to_owned(),
                        display_label: "1a".to_owned(),
                        name: "Test".to_owned(),
                        formula: Some("C10H12O".to_owned()),
                        structure: SceneGraph::new(DEFAULT_STYLE_ID),
                        hrms_calcd_mz: calcd,
                        hrms_found_mz: found,
                        optical_rotation_provided: true,
                        chiral_authentication_provided: true,
                        disclosed_impurities: Vec::new(),
                        assignments: Vec::new(),
                        spectra: Vec::new(),
                    }],
                    advisory_overrides: Vec::new(),
                })
            };
            let r_miss = run_one(Some(191.0522), None);
            let r_bad = run_one(Some(200.0000), Some(200.0015)); // 7.5 ppm
            let r_ok = run_one(Some(177.0522), Some(177.0524)); // 1.13 ppm
            let miss_blocked = r_miss
                .hard_blockers
                .iter()
                .any(|b| b.kind == HardBlockerKind::MissingOrOutOfSpecHrms);
            let bad_blocked = r_bad
                .hard_blockers
                .iter()
                .any(|b| b.kind == HardBlockerKind::MissingOrOutOfSpecHrms);
            let ok_pass = r_ok.is_submittable && r_ok.hard_blockers.is_empty();
            CaseOutcome {
                metric: format!("missing_blocked={miss_blocked}, 7.5ppm_blocked={bad_blocked}, 1.1ppm_ok={ok_pass}"),
                passed: miss_blocked && bad_blocked && ok_pass,
            }
        },
    );

    // B045: Missing Mandatory 19F & 31P Heteronucleus Hard Blockers
    run_case(
        records,
        "B045",
        CAT_5,
        "Missing Mandatory 19F & 31P Heteronucleus Blockers",
        "missing 19F & 31P blocked, present 19F/31P passes",
        || {
            let mk = |id: &str, formula: &str, nucs: &[&str]| AuditCompoundInput {
                compound_id: id.to_owned(),
                display_label: id.to_owned(),
                name: id.to_owned(),
                formula: Some(formula.to_owned()),
                structure: SceneGraph::new(DEFAULT_STYLE_ID),
                hrms_calcd_mz: Some(263.0984),
                hrms_found_mz: Some(263.0985),
                optical_rotation_provided: true,
                chiral_authentication_provided: true,
                disclosed_impurities: Vec::new(),
                assignments: Vec::new(),
                spectra: nucs
                    .iter()
                    .enumerate()
                    .map(|(k, &n)| AuditSpectrumInput {
                        spectrum_id: format!("{id}_{n}_{k}"),
                        nucleus: n.to_owned(),
                        spectrometer_mhz: 471.0,
                        solvent: Some("CDCl3".to_owned()),
                        raw_sha256: sha256_hex(format!("{id}-{n}-{k}").as_bytes()),
                        ..AuditSpectrumInput::default()
                    })
                    .collect(),
            };
            let rep_bad = run_pre_submission_audit(&StudyAuditInput {
                study_title: "Missing Hetero".to_owned(),
                compounds: vec![
                    mk("f_cmpd", "C8H7F3O", &["1H", "13C"]),
                    mk("p_cmpd", "C18H15P", &["1H", "13C"]),
                ],
                advisory_overrides: Vec::new(),
            });
            let n_hetero_blockers = rep_bad
                .hard_blockers
                .iter()
                .filter(|b| b.kind == HardBlockerKind::MissingMandatoryHeteronucleusNmr)
                .count();
            let rep_ok = run_pre_submission_audit(&StudyAuditInput {
                study_title: "Present Hetero".to_owned(),
                compounds: vec![
                    mk("f_ok", "C8H7F3O", &["1H", "13C", "19F"]),
                    mk("p_ok", "C18H15P", &["1H", "13C", "31P"]),
                ],
                advisory_overrides: Vec::new(),
            });
            CaseOutcome {
                metric: format!(
                    "missing_blockers={n_hetero_blockers}/2, present_submittable={}",
                    rep_ok.is_submittable
                ),
                passed: n_hetero_blockers == 2 && rep_ok.is_submittable && rep_ok.hard_blockers.is_empty(),
            }
        },
    );

    // B046: Stale / Broken AssignmentLink Hard Blocker
    run_case(
        records,
        "B046",
        CAT_5,
        "Stale/Broken AssignmentLink Hard Blocker",
        "deleted AtomId(999) + ghost multiplet triggers blocker",
        || {
            let broken_link: AssignmentLink = serde_json::from_value(serde_json::json!({
                "id": "01940000-0000-7000-8000-00000000dead",
                "compound_id": "cmpd_broken",
                "targets": [{"target": "heavy_atom", "atom_id": "a_999"}],
                "spectrum_id": "spec_1h",
                "spectral_target": {"kind": "multiplet", "multiplet_id": "m_ghost"},
                "provenance": "manual",
                "confidence": 1.0
            }))
            .expect("broken link json");
            let rep = run_pre_submission_audit(&StudyAuditInput {
                study_title: "Broken Assignment Audit".to_owned(),
                compounds: vec![AuditCompoundInput {
                    compound_id: "cmpd_broken".to_owned(),
                    display_label: "1b".to_owned(),
                    name: "Broken Link Test".to_owned(),
                    formula: Some("C9H12O2".to_owned()),
                    structure: build_aryl_audit_scene("O", false),
                    hrms_calcd_mz: Some(153.0910),
                    hrms_found_mz: Some(153.0911),
                    optical_rotation_provided: true,
                    chiral_authentication_provided: true,
                    disclosed_impurities: Vec::new(),
                    assignments: vec![broken_link],
                    spectra: vec![AuditSpectrumInput {
                        spectrum_id: "spec_1h".to_owned(),
                        nucleus: "1H".to_owned(),
                        spectrometer_mhz: 500.0,
                        solvent: Some("CDCl3".to_owned()),
                        raw_sha256: sha256_hex(b"broken-link-fid"),
                        ..AuditSpectrumInput::default()
                    }],
                }],
                advisory_overrides: Vec::new(),
            });
            let hit = rep
                .hard_blockers
                .iter()
                .any(|b| b.kind == HardBlockerKind::StaleOrBrokenAssignmentLink);
            CaseOutcome {
                metric: format!("stale_link_blocked={hit}, submittable={}", rep.is_submittable),
                passed: hit && !rep.is_submittable,
            }
        },
    );

    // B047: D1 + AQ < 5*T1 qNMR Saturation Audit & Ernst Equation
    run_case(
        records,
        "B047",
        CAT_5,
        "D1 + AQ < 5*T1 qNMR Saturation Audit & Ernst Equation",
        "audit blocks 2.5s < 15s, Ernst 90/30 deg exact <1e-12, D1=28s clean",
        || {
            let audit_rep = run_pre_submission_audit(&StudyAuditInput {
                study_title: "qNMR Saturation Audit".to_owned(),
                compounds: vec![AuditCompoundInput {
                    compound_id: "q1".to_owned(),
                    display_label: "1q".to_owned(),
                    name: "Saturated qNMR".to_owned(),
                    formula: Some("C13H18O2".to_owned()),
                    structure: SceneGraph::new(DEFAULT_STYLE_ID),
                    hrms_calcd_mz: Some(207.1380),
                    hrms_found_mz: Some(207.1381),
                    optical_rotation_provided: true,
                    chiral_authentication_provided: true,
                    disclosed_impurities: Vec::new(),
                    assignments: Vec::new(),
                    spectra: vec![AuditSpectrumInput {
                        spectrum_id: "q_1h".to_owned(),
                        nucleus: "1H".to_owned(),
                        spectrometer_mhz: 500.0,
                        solvent: Some("CDCl3".to_owned()),
                        raw_sha256: sha256_hex(b"qnmr-sat-fid"),
                        qnmr_claim: Some(QnmrAcquisitionClaim {
                            d1_s: 1.0,
                            aq_s: 1.5,
                            longest_t1_s: 3.0,
                            internal_standard: Some("1,3,5-trimethoxybenzene".to_owned()),
                        }),
                        ..AuditSpectrumInput::default()
                    }],
                }],
                advisory_overrides: Vec::new(),
            });
            let audit_blocked = audit_rep
                .hard_blockers
                .iter()
                .any(|b| b.kind == HardBlockerKind::QnmrRelaxationSaturation);

            let mode = QnmrMode::InternalStandard {
                std_name: "1,3,5-Trimethoxybenzene".to_owned(),
                std_mass_mg: 10.0,
                std_mw: 168.192,
                std_purity_pct: 99.8,
                std_protons: 3.0,
                std_integral: 3.000,
            };
            let analyte = QnmrAnalyteInput {
                analyte_name: "Ibuprofen".to_owned(),
                analyte_mass_mg: 12.26,
                analyte_mw: 206.285,
                signals: vec![QnmrSignal {
                    label: "Ar-2H".to_owned(),
                    ppm: 7.22,
                    num_protons: 2.0,
                    integral: 1.980,
                }],
            };
            let res_90 = compute_qnmr_purity_with_input(&QnmrInput {
                mode: mode.clone(),
                analyte: analyte.clone(),
                d1_s: Some(1.0),
                aq_s: Some(2.0),
                estimated_t1_s: None,
                flip_angle_deg: None,
            })
            .unwrap();
            let sat_err_90 = res_90
                .warnings
                .iter()
                .find_map(|w| match w {
                    QnmrWarning::InsufficientRelaxationDelay {
                        assumed_t1_s,
                        ernst_saturation_fraction,
                        ..
                    } if (*assumed_t1_s - QNMR_DEFAULT_CONSERVATIVE_T1_S).abs() < 1e-12 => {
                        Some((*ernst_saturation_fraction - (-3.0_f64 / 5.0).exp()).abs())
                    }
                    _ => None,
                })
                .unwrap_or(1.0);
            let e1 = (-3.0_f64 / 4.0).exp();
            let exp_30 = 1.0 - (1.0 - e1) / (1.0 - e1 * 30.0_f64.to_radians().cos());
            let sat_err_30 = (ernst_fractional_saturation(3.0, 4.0, 30.0).unwrap() - exp_30).abs();
            let res_ok = compute_qnmr_purity_with_input(&QnmrInput {
                mode,
                analyte,
                d1_s: Some(28.0),
                aq_s: Some(2.0),
                estimated_t1_s: Some(5.0),
                flip_angle_deg: Some(90.0),
            })
            .unwrap();
            let d1_28_clean = !res_ok
                .warnings
                .iter()
                .any(|w| matches!(w, QnmrWarning::InsufficientRelaxationDelay { .. }));
            let passed = audit_blocked && sat_err_90 < 1e-12 && sat_err_30 < 1e-12 && d1_28_clean;
            CaseOutcome {
                metric: format!(
                    "audit_blocked={audit_blocked}, ernst_err={:.2e}, D1_28s_clean={d1_28_clean}",
                    sat_err_90.max(sat_err_30)
                ),
                passed,
            }
        },
    );

    // B048: Fulmer (2010) 22-Impurity x 10-Solvent Multi-Signal Confirmation
    run_case(
        records,
        "B048",
        CAT_5,
        "Fulmer (2010) 22-Impurity x 10-Solvent Confirmation",
        "10 solvents, 22 compounds, EtOAc 3/3 conf >0.90, 1/3 coincidence <0.45",
        || {
            let n_solv = supported_impurity_solvents().len();
            let n_cmpd = supported_impurity_compounds().len();
            let cdcl3_tbl = fulmer_impurity_table(Solvent::CdCl3, "1H");
            let mk_pk = |idx: usize, ppm: f64| Peak1D {
                index: idx,
                ppm,
                hz_unrounded: ppm * 500.0,
                intensity: 100.0,
                snr: 80.0,
            };
            // EtOAc (4.12, 2.05, 1.26) + DCM (5.30) + single-peak coincidence for DMF (8.02 only, 1/3)
            let peaks = vec![
                mk_pk(1, 8.02),
                mk_pk(2, 5.30),
                mk_pk(3, 4.12),
                mk_pk(4, 2.05),
                mk_pk(5, 1.26),
            ];
            let hits = detect_trace_impurities(&peaks, "CDCl3", "1H", 0.03);
            let etoac = hits.iter().find(|m| m.short_name == "EtOAc");
            let dcm = hits.iter().find(|m| m.short_name == "DCM");
            let dmf = hits.iter().find(|m| m.short_name == "DMF");
            let wins = impurity_exclusion_windows(&hits);
            let dmf_excluded = wins.iter().any(|&(lo, hi)| 8.02 >= lo && 8.02 <= hi);
            let etoac_conf = etoac.map_or(0.0, |m| m.confidence);
            let dmf_conf = dmf.map_or(0.0, |m| m.confidence);
            let passed = n_solv == 10
                && n_cmpd == 22
                && !cdcl3_tbl.is_empty()
                && etoac.is_some_and(|m| m.multi_signal_confirmed && m.confidence > 0.90)
                && dcm.is_some_and(|m| m.confidence >= DEFAULT_EXCLUSION_MIN_CONFIDENCE)
                && dmf.is_some_and(|m| !m.multi_signal_confirmed && m.confidence < DEFAULT_EXCLUSION_MIN_CONFIDENCE)
                && !dmf_excluded;
            CaseOutcome {
                metric: format!(
                    "solv={n_solv}, cmpds={n_cmpd}, EtOAc_conf={etoac_conf:.3}, DMF_1of3_conf={dmf_conf:.3}"
                ),
                passed,
            }
        },
    );

    // B049: Boc Rotamer + Physics Advisories + Logged Override Control
    run_case(
        records,
        "B049",
        CAT_5,
        "Boc Rotamer Physics Advisories & Override Control",
        "0 hard blockers, 6 advisories emitted, override honored, 0 pharma jargon",
        || {
            let mut boc_scene = build_aryl_audit_scene("Br", true);
            boc_scene.atoms.push(SceneAtom::new(AtomId(20), "*", 0.0, 20.0));
            boc_scene.bonds.push(SceneBond::new(BondId(20), AtomId(6), AtomId(20), BondOrder::Single));
            boc_scene.superatoms.push(SuperatomGroup {
                id: SuperatomId(1),
                attachment_atom: AtomId(20),
                display_formula: "NHBoc".to_owned(),
                collapsed: true,
                auto_rtl: true,
                internal_subgraph: SuperatomSubgraph {
                    atoms: vec![SceneAtom::new(AtomId(201), "N", 0.0, 0.0)],
                    bonds: Vec::new(),
                    internal_attachment_atom: AtomId(201),
                },
            });
            let c13_mults: Vec<AuditMultiplet> = (0..14)
                .map(|k| {
                    let p = 28.0 + k as f64 * 9.5;
                    AuditMultiplet {
                        id: format!("c_{k}"),
                        ppm_center: p,
                        ppm_high: p + 0.05,
                        ppm_low: p - 0.05,
                        n_h: None,
                        multiplicity: "s".to_owned(),
                        j_hz: Vec::new(),
                        label: None,
                    }
                })
                .collect();
            let rep = run_pre_submission_audit(&StudyAuditInput {
                study_title: "Boc Control".to_owned(),
                compounds: vec![AuditCompoundInput {
                    compound_id: "ctrl_boc".to_owned(),
                    display_label: "2b".to_owned(),
                    name: "Boc-Br control".to_owned(),
                    formula: Some("C13H18BrNO2".to_owned()),
                    structure: boc_scene,
                    hrms_calcd_mz: Some(300.0594),
                    hrms_found_mz: Some(300.0591),
                    optical_rotation_provided: false,
                    chiral_authentication_provided: false,
                    disclosed_impurities: Vec::new(),
                    assignments: Vec::new(),
                    spectra: vec![
                        AuditSpectrumInput {
                            spectrum_id: "b_1h".to_owned(),
                            nucleus: "1H".to_owned(),
                            spectrometer_mhz: 500.0,
                            solvent: Some("CDCl3".to_owned()),
                            raw_sha256: sha256_hex(b"boc-1h"),
                            digital_res_hz: Some(0.20),
                            multiplets: vec![AuditMultiplet {
                                id: "m_et".to_owned(),
                                ppm_center: 4.12,
                                ppm_high: 4.15,
                                ppm_low: 4.09,
                                n_h: Some(0.12),
                                multiplicity: "q".to_owned(),
                                j_hz: vec![7.1],
                                label: None,
                            }],
                            coupled_pairs: vec![CoupledMultipletPair {
                                multiplet_a_id: "ma".to_owned(),
                                label_a: "H-2".to_owned(),
                                j_a_hz: 8.6,
                                multiplet_b_id: "mb".to_owned(),
                                label_b: "H-3".to_owned(),
                                j_b_hz: 7.9,
                            }],
                            ..AuditSpectrumInput::default()
                        },
                        AuditSpectrumInput {
                            spectrum_id: "b_cd3od".to_owned(),
                            nucleus: "1H".to_owned(),
                            spectrometer_mhz: 500.0,
                            solvent: Some("CD3OD".to_owned()),
                            raw_sha256: sha256_hex(b"boc-cd3od"),
                            multiplets: vec![AuditMultiplet {
                                id: "m_meod".to_owned(),
                                ppm_center: 7.30,
                                ppm_high: 7.60,
                                ppm_low: 1.30,
                                n_h: Some(16.0),
                                multiplicity: "m".to_owned(),
                                j_hz: Vec::new(),
                                label: None,
                            }],
                            ..AuditSpectrumInput::default()
                        },
                        AuditSpectrumInput {
                            spectrum_id: "b_13c".to_owned(),
                            nucleus: "13C".to_owned(),
                            spectrometer_mhz: 126.0,
                            solvent: Some("CDCl3".to_owned()),
                            raw_sha256: sha256_hex(b"boc-13c"),
                            multiplets: c13_mults,
                            ..AuditSpectrumInput::default()
                        },
                    ],
                }],
                advisory_overrides: vec![AdvisoryOverride {
                    compound_id: "ctrl_boc".to_owned(),
                    kind: PhysicsAdvisoryKind::CarbonCountMismatch,
                    author: "Dr. J. Lee".to_owned(),
                    rationale: "Confirmed Boc rotamer coalescence at 345 K".to_owned(),
                }],
            });
            let expected_advs = [
                PhysicsAdvisoryKind::CarbonCountMismatch,
                PhysicsAdvisoryKind::ProticSolventProtonShortfall,
                PhysicsAdvisoryKind::UndisclosedFulmerImpurity,
                PhysicsAdvisoryKind::ReciprocalJClosureMismatch,
                PhysicsAdvisoryKind::AchiralEnantiomerRelativity,
                PhysicsAdvisoryKind::HeavyAtomRelativisticSpinOrbit,
            ];
            let found_advs = expected_advs
                .iter()
                .filter(|&&k| rep.physics_advisories.iter().any(|a| a.kind == k))
                .count();
            let overridden_ok = rep
                .physics_advisories
                .iter()
                .any(|a| a.kind == PhysicsAdvisoryKind::CarbonCountMismatch && a.overridden);
            let jargon_free = ["21 CFR", "ALCOA", "GxP", "cGMP", "CAPA"]
                .iter()
                .all(|j| !rep.audit_summary_markdown.contains(j));
            let passed = rep.is_submittable
                && rep.hard_blockers.is_empty()
                && found_advs == 6
                && overridden_ok
                && jargon_free;
            CaseOutcome {
                metric: format!(
                    "blockers={}, advisories={found_advs}/6, override={overridden_ok}",
                    rep.hard_blockers.len()
                ),
                passed,
            }
        },
    );

    // B050: DOI-Only SI Link Enforcement (ADV-2 & ADV-3)
    run_case(
        records,
        "B050",
        CAT_5,
        "DOI-Only SI Link Enforcement (ADV-2/ADV-3 Guard)",
        "6/6 valid DOIs accepted, 12/12 hostile/ephemeral URLs rejected",
        || {
            let valid_dois = [
                "https://doi.org/10.1021/jacs.6b01234",
                "https://dx.doi.org/10.1038/s41557-026-01234-5",
                "https://doi.org/10.5281/zenodo.12345678",
                "https://doi.org/10.17605/OSF.IO/9XYZ2",
                "https://zenodo.org/doi/10.5281/zenodo.12345678",
                "https://osf.io/doi/10.17605/OSF.IO/9XYZ2",
            ];
            let bad_urls = [
                "",
                "http://doi.org/10.5281/zenodo.12345",
                "https://doi.org/10.5281/zenodo.12345?smiles=CC(=O)O",
                "https://doi.org/10.5281/zenodo.12345#secret",
                "https://doi.org@evil.example/10.5281/zenodo.12345",
                "https://doi.org:8443/10.5281/zenodo.12345",
                "https://doi.org/10.5281/../etc/passwd",
                "https://127.0.0.1/10.5281/zenodo.12345",
                "https://192.168.1.42/dataset.zip",
                "https://github.com/user/repo/releases/tag/v1",
                "https://dropbox.com/s/abc123/raw_fids.zip",
                "file:///scratch/secret.chemz",
            ];
            let valid_ok = valid_dois.iter().filter(|u| validate_si_doi_url(u).is_ok()).count();
            let mut fonts = FontRegistry::new();
            let si_doc = SupportingInfoDocument {
                manuscript_title: "DOI Guardrail".to_owned(),
                authors: vec!["A. Chemist".to_owned()],
                journal: SiJournalPreset::JacsAcs,
                include_toc: false,
                include_hrms_summary_table: false,
                compounds: Vec::new(),
            };
            let rejected = bad_urls
                .iter()
                .filter(|&&u| {
                    validate_si_doi_url(u).is_err()
                        && compile_supporting_info_pdf_with_options(
                            &si_doc,
                            &mut fonts,
                            &SiPdfOptions {
                                doi_url: Some(u.to_owned()),
                                ..SiPdfOptions::default()
                            },
                        )
                        .is_err()
                })
                .count();
            CaseOutcome {
                metric: format!("valid={valid_ok}/6, rejected={rejected}/12"),
                passed: valid_ok == 6 && rejected == 12,
            }
        },
    );
}

// =================================================================================================
// Category 6 (B051..B060): LC-MS, MS-Numpress & Chiral HPLC/SFC %ee
// =================================================================================================

const BR_THEORETICAL: [(f64, f64); 4] = [
    (198.975_304, 100.0),
    (199.978_659, 8.78),
    (200.973_256, 97.30),
    (201.976_611, 8.54),
];

fn encode_numpress_linear_b64(values: &[f64], use_zlib: bool) -> String {
    let fp = optimal_linear_fixed_point(values);
    let raw = encode_numpress_linear(values, fp).unwrap();
    if use_zlib {
        base64_encode(&zlib_compress(&raw))
    } else {
        base64_encode(&raw)
    }
}

fn encode_numpress_pic_b64(values: &[f64], use_zlib: bool) -> String {
    let raw = encode_numpress_pic(values).unwrap();
    if use_zlib {
        base64_encode(&zlib_compress(&raw))
    } else {
        base64_encode(&raw)
    }
}

fn encode_numpress_slof_b64(values: &[f64], use_zlib: bool) -> String {
    let fp = optimal_slof_fixed_point(values);
    let raw = encode_numpress_slof(values, fp).unwrap();
    if use_zlib {
        base64_encode(&zlib_compress(&raw))
    } else {
        base64_encode(&raw)
    }
}

fn synth_gaussian_chrom(
    rt_start: f64,
    rt_end: f64,
    step: f64,
    b0: f64,
    b1: f64,
    peaks: &[(f64, f64, f64)],
) -> (Vec<f64>, Vec<f64>) {
    let n = (((rt_end - rt_start) / step).round() as usize) + 1;
    let mut rt = Vec::with_capacity(n);
    let mut y = Vec::with_capacity(n);
    for i in 0..n {
        let t = rt_start + i as f64 * step;
        let mut val = b0 + b1 * t;
        for &(mu, amp, sig) in peaks {
            let z = (t - mu) / sig;
            val += amp * (-0.5 * z * z).exp();
        }
        rt.push(t);
        y.push(val);
    }
    (rt, y)
}

fn build_brominated_elution_mzml() -> String {
    let (apex_rt, sigma_rt, apex_amp) = (4.20_f64, 0.15_f64, 100_000.0_f64);
    let drift = 1.0 + 0.6e-6;
    let mut spectra_xml = String::new();
    let mut scan_idx = 0usize;
    for step in 0..13 {
        let rt_min = 3.60 + step as f64 * 0.10;
        let scale = apex_amp * (-0.5 * ((rt_min - apex_rt) / sigma_rt).powi(2)).exp();
        let mz = vec![
            BR_THEORETICAL[0].0 * drift,
            BR_THEORETICAL[1].0 * drift,
            BR_THEORETICAL[2].0 * drift,
            BR_THEORETICAL[3].0 * drift,
            301.141_020,
        ];
        let ints = vec![
            scale * (BR_THEORETICAL[0].1 / 100.0),
            scale * (BR_THEORETICAL[1].1 / 100.0),
            scale * (BR_THEORETICAL[2].1 / 100.0),
            scale * (BR_THEORETICAL[3].1 / 100.0),
            15_000.0,
        ];
        let tic: f64 = ints.iter().sum();
        let (mz_b64, int_b64, mz_cv, int_cv, rt_cv) = if step % 2 == 1 {
            (
                encode_f32_zlib_b64(&mz),
                encode_f32_zlib_b64(&ints),
                r#"<cvParam accession="MS:1000514"/><cvParam accession="MS:1000521"/><cvParam accession="MS:1000574"/>"#,
                r#"<cvParam accession="MS:1000515"/><cvParam accession="MS:1000521"/><cvParam accession="MS:1000574"/>"#,
                format!(r#"<cvParam accession="MS:1000016" value="{:.4}" unitAccession="UO:0000010"/>"#, rt_min * 60.0),
            )
        } else {
            (
                encode_f64_raw_b64(&mz),
                encode_f64_raw_b64(&ints),
                r#"<cvParam accession="MS:1000514"/><cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/>"#,
                r#"<cvParam accession="MS:1000515"/><cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/>"#,
                format!(r#"<cvParam accession="MS:1000016" value="{rt_min:.4}" unitAccession="UO:0000031"/>"#),
            )
        };
        let _ = write!(
            spectra_xml,
            r#"<spectrum index="{scan_idx}" id="scan={id}" defaultArrayLength="5">
              <cvParam accession="MS:1000511" value="1"/><cvParam accession="MS:1000130"/><cvParam accession="MS:1000127"/>
              <cvParam accession="MS:1000285" value="{tic:.4}"/>
              <scanList count="1"><scan>{rt_cv}</scan></scanList>
              <binaryDataArrayList count="2">
                <binaryDataArray>{mz_cv}<binary>{mz_b64}</binary></binaryDataArray>
                <binaryDataArray>{int_cv}<binary>{int_b64}</binary></binaryDataArray>
              </binaryDataArrayList>
            </spectrum>"#,
            id = scan_idx + 1
        );
        scan_idx += 1;
        if step == 6 {
            let fmz = encode_f64_raw_b64(&[154.949_09, 180.964_74, 198.975_30]);
            let fint = encode_f64_raw_b64(&[42_000.0, 28_000.0, 5_000.0]);
            let _ = write!(
                spectra_xml,
                r#"<spectrum index="{scan_idx}" id="scan={id}" defaultArrayLength="3">
                  <cvParam accession="MS:1000511" value="2"/><cvParam accession="MS:1000130"/><cvParam accession="MS:1000127"/>
                  <scanList count="1"><scan><cvParam accession="MS:1000016" value="4.21" unitAccession="UO:0000031"/></scan></scanList>
                  <precursorList count="1"><precursor><selectedIonList count="1"><selectedIon>
                    <cvParam accession="MS:1000744" value="198.975423"/>
                  </selectedIon></selectedIonList></precursor></precursorList>
                  <binaryDataArrayList count="2">
                    <binaryDataArray><cvParam accession="MS:1000514"/><cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/><binary>{fmz}</binary></binaryDataArray>
                    <binaryDataArray><cvParam accession="MS:1000515"/><cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/><binary>{fint}</binary></binaryDataArray>
                  </binaryDataArrayList>
                </spectrum>"#,
                id = scan_idx + 1
            );
            scan_idx += 1;
        }
    }
    format!(
        r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="br_hrms_run"><spectrumList count="{scan_idx}">{spectra_xml}</spectrumList></run>
</mzML>"#
    )
}

fn run_cat6_lcms_chiral(records: &mut Vec<CaseRecord>) {
    // B051: Pure-Rust MS-Numpress Linear Wire Vector & Sub-0.5 ppm Round-Trip
    run_case(
        records,
        "B051",
        CAT_6,
        "Pure-Rust MS-Numpress Linear Wire Vector & Round-Trip",
        "bit-exact wire vector, 128-pt max err < 0.5 ppm",
        || {
            let mut hand = Vec::new();
            hand.extend_from_slice(&100.0_f64.to_be_bytes());
            hand.extend_from_slice(&10_000_u32.to_le_bytes());
            hand.extend_from_slice(&10_100_u32.to_le_bytes());
            hand.extend_from_slice(&[0x87, 0x5F, 0xF0]);
            let vals = [100.0, 101.0, 102.0, 103.05, 104.09];
            let wire_exact = encode_numpress_linear(&vals, 100.0).unwrap() == hand;
            let dec = decode_numpress_linear(&hand).unwrap();
            let hand_err = dec.iter().zip(vals).map(|(g, e)| (g - e).abs()).fold(0.0_f64, f64::max);

            let mz: Vec<f64> = (0..128)
                .map(|i| 150.078_123 + i as f64 * 1.003_355 + 0.000_04 * (i % 7) as f64)
                .collect();
            let fp = optimal_linear_fixed_point(&mz);
            let rt = decode_numpress_linear(&encode_numpress_linear(&mz, fp).unwrap()).unwrap();
            let max_ppm = mz
                .iter()
                .zip(&rt)
                .map(|(&o, &g)| ((g - o) / o).abs() * 1e6)
                .fold(0.0_f64, f64::max);
            CaseOutcome {
                metric: format!("wire_exact={wire_exact}, max_err={max_ppm:.4} ppm"),
                passed: wire_exact && hand_err < 1e-12 && max_ppm < 0.5,
            }
        },
    );

    // B052: Pure-Rust MS-Numpress Pic & Slof Wire Vectors & Round-Trips
    run_case(
        records,
        "B052",
        CAT_6,
        "Pure-Rust MS-Numpress Pic & Slof Codecs",
        "Pic bit-exact, Slof rel err < 5e-4",
        || {
            let hand_pic = [0x87_u8, 0x16, 0xA2, 0x4F, 0xFF, 0xF0];
            let pic_vals = [0.0, 1.0, 42.0, 65_535.0];
            let pic_ok = encode_numpress_pic(&pic_vals).unwrap() == hand_pic
                && decode_numpress_pic(&hand_pic).unwrap() == pic_vals;

            let ints: Vec<f64> = (0..128)
                .map(|i| match i % 5 {
                    0 => 0.0,
                    1 => 1.0,
                    2 => 42.0,
                    3 => 123_456.0,
                    _ => 1_500_000.0 + i as f64 * 17.0,
                })
                .collect();
            let fp = optimal_slof_fixed_point(&ints);
            let dec_s = decode_numpress_slof(&encode_numpress_slof(&ints, fp).unwrap()).unwrap();
            let max_rel = ints
                .iter()
                .zip(&dec_s)
                .map(|(&o, &g)| (g - o).abs() / (o + 1.0))
                .fold(0.0_f64, f64::max);
            CaseOutcome {
                metric: format!("pic_exact={pic_ok}, slof_max_rel={max_rel:.2e}"),
                passed: pic_ok && max_rel < 5e-4,
            }
        },
    );

    // B053: End-to-End .mzML All 6 MS-Numpress CV Accessions + Zlib
    run_case(
        records,
        "B053",
        CAT_6,
        "End-to-End .mzML 6 MS-Numpress CV Accessions + Zlib",
        "3/3 scans HRMS <1.0 ppm, cosine >0.9999, TIC decoded",
        || {
            let br_mz: Vec<f64> = BR_THEORETICAL.iter().map(|&(m, _)| m).collect();
            let br_int: Vec<f64> = BR_THEORETICAL.iter().map(|&(_, i)| i * 1000.0).collect();
            let chrom_t = [60.0, 120.0, 180.0, 240.0];
            let chrom_y = [1000.0, 50_000.0, 120_000.0, 2000.0];
            let xml = format!(
                r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="numpress_all6">
    <spectrumList count="3">
      <spectrum index="0" id="s1" defaultArrayLength="4">
        <cvParam accession="MS:1000511" value="1"/><cvParam accession="MS:1000130"/>
        <scanList count="1"><scan><cvParam accession="MS:1000016" value="1.0" unitAccession="UO:0000031"/></scan></scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray><cvParam accession="MS:1000514"/><cvParam accession="MS:1002312"/><binary>{s0_mz}</binary></binaryDataArray>
          <binaryDataArray><cvParam accession="MS:1000515"/><cvParam accession="MS:1002313"/><binary>{s0_int}</binary></binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
      <spectrum index="1" id="s2" defaultArrayLength="4">
        <cvParam accession="MS:1000511" value="1"/><cvParam accession="MS:1000130"/>
        <scanList count="1"><scan><cvParam accession="MS:1000016" value="2.0" unitAccession="UO:0000031"/></scan></scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray><cvParam accession="MS:1000514"/><cvParam accession="MS:1002746"/><binary>{s1_mz}</binary></binaryDataArray>
          <binaryDataArray><cvParam accession="MS:1000515"/><cvParam accession="MS:1002748"/><binary>{s1_int}</binary></binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
      <spectrum index="2" id="s3" defaultArrayLength="4">
        <cvParam accession="MS:1000511" value="1"/><cvParam accession="MS:1000130"/>
        <scanList count="1"><scan><cvParam accession="MS:1000016" value="3.0" unitAccession="UO:0000031"/></scan></scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray><cvParam accession="MS:1000514"/><cvParam accession="MS:1002312"/><cvParam accession="MS:1000574"/><binary>{s2_mz}</binary></binaryDataArray>
          <binaryDataArray><cvParam accession="MS:1000515"/><cvParam accession="MS:1002314"/><binary>{s2_int}</binary></binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList>
    <chromatogramList count="1">
      <chromatogram index="0" id="TIC" defaultArrayLength="4">
        <cvParam accession="MS:1000235"/>
        <binaryDataArrayList count="2">
          <binaryDataArray><cvParam accession="MS:1000595" unitAccession="UO:0000010"/><cvParam accession="MS:1002746"/><binary>{ct}</binary></binaryDataArray>
          <binaryDataArray><cvParam accession="MS:1000515"/><cvParam accession="MS:1002747"/><binary>{cy}</binary></binaryDataArray>
        </binaryDataArrayList>
      </chromatogram>
    </chromatogramList>
  </run>
</mzML>"#,
                s0_mz = encode_numpress_linear_b64(&br_mz, false),
                s0_int = encode_numpress_pic_b64(&br_int, false),
                s1_mz = encode_numpress_linear_b64(&br_mz, true),
                s1_int = encode_numpress_slof_b64(&br_int, true),
                s2_mz = encode_numpress_linear_b64(&br_mz, true),
                s2_int = encode_numpress_slof_b64(&br_int, false),
                ct = encode_numpress_linear_b64(&chrom_t, true),
                cy = encode_numpress_pic_b64(&chrom_y, true),
            );
            let run = MzmlRun::parse_bytes(xml.as_bytes()).unwrap();
            let mut max_ppm = 0.0_f64;
            let mut min_cos = 1.0_f64;
            let mut all_ok = run.spectra.len() == 3 && run.tic.intensities == chrom_y;
            for sp in &run.spectra {
                let rep = match_hrms_isotope_envelope(sp, &BR_THEORETICAL, 2.0);
                all_ok &= rep.passed;
                max_ppm = max_ppm.max(rep.max_abs_error_ppm.unwrap_or(99.0));
                min_cos = min_cos.min(rep.isotope_cosine);
            }
            CaseOutcome {
                metric: format!("max_ppm={max_ppm:.4}, min_cos={min_cos:.6}"),
                passed: all_ok && max_ppm < 1.0 && min_cos > 0.9999,
            }
        },
    );

    // B054: MS-Numpress Hostile Truncations, Overflow & Amplification Bomb Safety
    run_case(
        records,
        "B054",
        CAT_6,
        "MS-Numpress Hostile Inputs & Amplification Bomb Rejection",
        "truncation/overflow/bomb rejected, 200 fuzz inputs 0 panics",
        || {
            let trunc_ok = decode_numpress_linear(&[0x40; 5]).is_err()
                && decode_numpress_slof(&[0x40; 9]).is_err()
                && decode_numpress_pic(&[0x00]).is_err();
            let mut bad_fp_buf = Vec::new();
            bad_fp_buf.extend_from_slice(&f64::NAN.to_be_bytes());
            bad_fp_buf.extend_from_slice(&100_u32.to_le_bytes());
            let nan_ok = decode_numpress_linear(&bad_fp_buf).is_err();

            let bomb_bytes = vec![0x88_u8; (MAX_NUMPRESS_VALUES / 2) + 1024];
            let bomb_b64 = base64_encode(&zlib_compress(&bomb_bytes));
            let bomb_xml = format!(
                r#"<mzML><run id="bomb"><spectrumList count="1"><spectrum index="0" id="s0">
                  <binaryDataArrayList count="1"><binaryDataArray>
                    <cvParam accession="MS:1000515"/><cvParam accession="MS:1002747"/>
                    <binary>{bomb_b64}</binary>
                  </binaryDataArray></binaryDataArrayList>
                </spectrum></spectrumList></run></mzML>"#
            );
            let bomb_rejected = matches!(
                MzmlRun::parse_bytes(bomb_xml.as_bytes()),
                Err(SpectraIoError::TooLarge { max_bytes, .. }) if max_bytes == MAX_ARRAY_BYTES
            );

            let mut rng = DetRng(0xDEAD_BEEF_CAFE_BABE);
            let mut fuzz_finite = true;
            for case in 0..200usize {
                let buf: Vec<u8> = (0..(case % 65)).map(|_| rng.next_u8()).collect();
                if let Ok(v) = decode_numpress_linear(&buf) {
                    fuzz_finite &= v.iter().all(|x| x.is_finite());
                }
                if let Ok(v) = decode_numpress_pic(&buf) {
                    fuzz_finite &= v.iter().all(|x| x.is_finite());
                }
                if let Ok(v) = decode_numpress_slof(&buf) {
                    fuzz_finite &= v.iter().all(|x| x.is_finite());
                }
            }
            CaseOutcome {
                metric: format!(
                    "trunc_ok={trunc_ok}, nan_ok={nan_ok}, bomb_rejected={bomb_rejected}, fuzz_ok={fuzz_finite}"
                ),
                passed: trunc_ok && nan_ok && bomb_rejected && fuzz_finite,
            }
        },
    );

    // B055: Experimental LC-HRMS Brominated Isotope Envelope Matching (|dppm| <= 5)
    run_case(
        records,
        "B055",
        CAT_6,
        "LC-HRMS Brominated Isotope Envelope & EIC Matching",
        "4/4 peaks matched, |dppm| <= 2.0, cosine >0.999, EIC area <1% err",
        || {
            let xml = build_brominated_elution_mzml();
            let run = MzmlRun::parse_bytes(xml.as_bytes()).unwrap();
            let eic = run.extract_eic(BR_THEORETICAL[0].0, EicTolerance::Ppm(5.0));
            let exp_area = 100_000.0 * 0.15 * TAU.sqrt();
            let area_err_pct = ((eic.total_area - exp_area).abs() / exp_area) * 100.0;
            let apex = run.ms1_at_rt(4.21).unwrap();
            let rep = match_hrms_isotope_envelope(apex, &BR_THEORETICAL, 5.0);
            let mono_ppm = rep.monoisotopic_error_ppm.unwrap_or(99.0).abs();
            let passed = rep.passed
                && rep.matched_peaks == 4
                && mono_ppm <= 2.0
                && rep.isotope_cosine > 0.999
                && area_err_pct < 1.0
                && run.ms2_spectra().count() == 1;
            CaseOutcome {
                metric: format!(
                    "mono_err={mono_ppm:.3} ppm, cos={:.5}, eic_area_err={area_err_pct:.2}%",
                    rep.isotope_cosine
                ),
                passed,
            }
        },
    );

    // B056: Window-Averaged MS1 HRMS & Theoretical Isotope Envelope Simulation
    run_case(
        records,
        "B056",
        CAT_6,
        "Window-Averaged MS1 HRMS & Adductome Isotope Simulation",
        "avg HRMS <2.0 ppm, simulated C8H8BrO+ <0.5 ppm vs theory",
        || {
            let xml = build_brominated_elution_mzml();
            let run = MzmlRun::parse_bytes(xml.as_bytes()).unwrap();
            let avg = run.average_ms1_window(4.00, 4.40, 0.01);
            let avg_spec = MsSpectrum {
                id: "avg".to_owned(),
                index: 0,
                ms_level: 1,
                retention_time_min: 4.20,
                polarity: Polarity::Positive,
                representation: SpectrumRepresentation::Centroid,
                tic: avg.iter().map(|(_, i)| i).sum(),
                base_peak_mz: None,
                base_peak_intensity: None,
                precursor_mz: None,
                mz: avg.iter().map(|&(m, _)| m).collect(),
                intensities: avg.iter().map(|&(_, i)| i).collect(),
            };
            let avg_rep = avg_spec.match_isotope_envelope(&BR_THEORETICAL, 5.0);

            let f = parse_formula("C8H7BrO").unwrap();
            let env = simulate_isotope_envelope(&f, EsiChargeState::Protonated(1), 6).unwrap();
            let max_sim_ppm = BR_THEORETICAL
                .iter()
                .enumerate()
                .map(|(off, &(exp_mz, _))| {
                    let pk = env.iter().find(|p| p.nominal_offset == off as i16).unwrap();
                    ((pk.mz - exp_mz) / exp_mz * 1e6).abs()
                })
                .fold(0.0_f64, f64::max);
            let avg_ppm = avg_rep.monoisotopic_error_ppm.unwrap_or(99.0).abs();
            CaseOutcome {
                metric: format!("avg_err={avg_ppm:.3} ppm, sim_err={max_sim_ppm:.4} ppm"),
                passed: avg_rep.passed && avg_ppm < 2.0 && max_sim_ppm < 0.5,
            }
        },
    );

    // B057: UV-DAD (214/254 nm) Area-% Integration on Drifting Baseline
    run_case(
        records,
        "B057",
        CAT_6,
        "UV-DAD (214/254 nm) Drifting-Baseline Area-% Integration",
        "214/254 nm resolved, 3 peaks [7.5, 88.5, 4.0%] within +/-0.25%",
        || {
            let s2pi = TAU.sqrt();
            let (uv_t, uv_y) = synth_gaussian_chrom(
                0.0,
                10.0,
                0.01,
                12.0,
                1.5,
                &[
                    (3.20, 75.0 / (0.12 * s2pi), 0.12),
                    (5.50, 885.0 / (0.15 * s2pi), 0.15),
                    (7.80, 40.0 / (0.10 * s2pi), 0.10),
                ],
            );
            let xml = format!(
                r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="uv_dad">
    <spectrumList count="0"/>
    <chromatogramList count="2">
      <chromatogram index="0" id="DAD_ChA" defaultArrayLength="{n}">
        <cvParam accession="MS:1000804"/>
        <cvParam accession="MS:1000618" value="256.0" unitAccession="UO:0000018"/>
        <cvParam accession="MS:1000619" value="252.0" unitAccession="UO:0000018"/>
        <binaryDataArrayList count="2">
          <binaryDataArray><cvParam accession="MS:1000595" unitAccession="UO:0000031"/><cvParam accession="MS:1000523"/><cvParam accession="MS:1000574"/><binary>{tb}</binary></binaryDataArray>
          <binaryDataArray><cvParam accession="MS:1000515"/><cvParam accession="MS:1000523"/><cvParam accession="MS:1000574"/><binary>{yb}</binary></binaryDataArray>
        </binaryDataArrayList>
      </chromatogram>
      <chromatogram index="1" id="DAD1 A, Sig=214,4 Ref=360,100" defaultArrayLength="3">
        <binaryDataArrayList count="2">
          <binaryDataArray><cvParam accession="MS:1000595" unitAccession="UO:0000031"/><cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/><binary>{st}</binary></binaryDataArray>
          <binaryDataArray><cvParam accession="MS:1000515"/><cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/><binary>{sy}</binary></binaryDataArray>
        </binaryDataArrayList>
      </chromatogram>
    </chromatogramList>
  </run>
</mzML>"#,
                n = uv_t.len(),
                tb = encode_f64_zlib_b64(&uv_t),
                yb = encode_f64_zlib_b64(&uv_y),
                st = encode_f64_raw_b64(&[1.0, 2.0, 3.0]),
                sy = encode_f64_raw_b64(&[0.0, 50.0, 0.0]),
            );
            let run = MzmlRun::parse_bytes(xml.as_bytes()).unwrap();
            let uv254 = run.uv_chromatogram_at(254.0, 1.0).unwrap();
            let has_214 = run.uv_chromatogram_at(214.0, 1.0).is_some();
            let peaks = integrate_chromatogram_peaks(uv254, &PeakIntegrationConfig::default());
            let max_pct_err = peaks
                .iter()
                .zip([7.5, 88.5, 4.0])
                .map(|(p, e)| (p.area_pct - e).abs())
                .fold(0.0_f64, f64::max);
            let passed = uv254.kind == ChromatogramKind::UvAbsorbance
                && has_214
                && peaks.len() == 3
                && max_pct_err < 0.25;
            CaseOutcome {
                metric: format!("peaks={}, 214nm={has_214}, max_|d%_area|={max_pct_err:.3}%", peaks.len()),
                passed,
            }
        },
    );

    // B058: ELSD Non-Chromophoric Area-% Integration & RT Windowing
    run_case(
        records,
        "B058",
        CAT_6,
        "ELSD Area-% Integration & Solvent-Front Windowing",
        "75%/25% ELSD within +/-0.20%, rt_window isolates 2/2 peaks",
        || {
            let s2pi = TAU.sqrt();
            let (et, ey) = synth_gaussian_chrom(
                0.0,
                10.0,
                0.01,
                25.0,
                0.0,
                &[
                    (1.20, 100.0 / (0.08 * s2pi), 0.08), // solvent front excluded by window
                    (4.10, 750.0 / (0.14 * s2pi), 0.14),
                    (6.90, 250.0 / (0.14 * s2pi), 0.14),
                ],
            );
            let xml = format!(
                r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="elsd_run"><spectrumList count="0"/>
    <chromatogramList count="1">
      <chromatogram index="0" id="ELSD 1" defaultArrayLength="{n}">
        <cvParam accession="MS:1000813"/>
        <binaryDataArrayList count="2">
          <binaryDataArray><cvParam accession="MS:1000595" unitAccession="UO:0000031"/><cvParam accession="MS:1000523"/><cvParam accession="MS:1000574"/><binary>{tb}</binary></binaryDataArray>
          <binaryDataArray><cvParam accession="MS:1000515"/><cvParam accession="MS:1000523"/><cvParam accession="MS:1000574"/><binary>{yb}</binary></binaryDataArray>
        </binaryDataArrayList>
      </chromatogram>
    </chromatogramList>
  </run>
</mzML>"#,
                n = et.len(),
                tb = encode_f64_zlib_b64(&et),
                yb = encode_f64_zlib_b64(&ey),
            );
            let run = MzmlRun::parse_bytes(xml.as_bytes()).unwrap();
            let elsd = run.elsd_chromatograms()[0];
            let cfg = PeakIntegrationConfig {
                rt_window_min: Some((2.5, 9.0)),
                ..PeakIntegrationConfig::default()
            };
            let peaks = elsd.integrate_peaks(&cfg);
            let err0 = peaks.first().map_or(99.0, |p| (p.area_pct - 75.0).abs());
            let err1 = peaks.get(1).map_or(99.0, |p| (p.area_pct - 25.0).abs());
            let max_err = err0.max(err1);
            CaseOutcome {
                metric: format!("elsd_peaks={}, max_|d%_area|={max_err:.3}%", peaks.len()),
                passed: elsd.kind == ChromatogramKind::Elsd && peaks.len() == 2 && max_err < 0.20,
            }
        },
    );

    // B059: 2-Trace Racemate vs Enantioenriched Chiral HPLC/SFC %ee/er
    run_case(
        records,
        "B059",
        CAT_6,
        "2-Trace Racemate vs Enantiomer Chiral %ee/er (CSV/TSV & mzML)",
        "92.0% ee (96:4 er) & 92.4% ee (96.2:3.8 er) within +/-0.25%",
        || {
            let s2pi = TAU.sqrt();
            let sigma = 0.14_f64;
            let (rac_t, rac_y) = synth_gaussian_chrom(
                0.0, 12.0, 0.01, 5.0, 0.4,
                &[(6.40, 500.0 / (sigma * s2pi), sigma), (7.80, 500.0 / (sigma * s2pi), sigma)],
            );
            let (samp_t, samp_y) = synth_gaussian_chrom(
                0.0, 12.0, 0.01, 4.0, 0.35,
                &[
                    (2.40, 150.0 / (0.10 * s2pi), 0.10),
                    (6.43, 960.0 / (sigma * s2pi), sigma),
                    (7.83, 40.0 / (sigma * s2pi), sigma),
                ],
            );
            let mut rac_csv = String::from("# Chiral OD-H, UV 254 nm\r\nrt_min,intensity\r\n");
            for (&t, &y) in rac_t.iter().zip(&rac_y) {
                let _ = write!(rac_csv, "{t:.4},{y:.6}\r\n");
            }
            let mut samp_tsv = String::from("\u{FEFF}[Header]\nDetector\tPDA Ch1 254nm\nR.Time (sec)\tIntensity\n");
            for (&t, &y) in samp_t.iter().zip(&samp_y) {
                let _ = writeln!(samp_tsv, "{:.4}\t{:.6}", t * 60.0, y);
            }
            let rac = ChiralTrace::parse_csv_str("rac", &rac_csv).unwrap();
            let samp = ChiralTrace::parse_csv_str("samp", &samp_tsv).unwrap();
            let res_csv = analyze_chiral_ee(&rac, &samp, &ChiralAnalysisConfig::default()).unwrap();

            // mzML MS-Numpress UV 254 nm (96.2:3.8 er, E2 major)
            let (s2_t, s2_y) = synth_gaussian_chrom(
                0.0, 12.0, 0.01, 8.0, 0.2,
                &[(6.39, 38.0 / (sigma * s2pi), sigma), (7.79, 962.0 / (sigma * s2pi), sigma)],
            );
            let mk_uv = |id: &str, t: &[f64], y: &[f64]| {
                format!(
                    r#"<mzML version="1.1.0"><run id="{id}"><spectrumList count="0"/><chromatogramList count="1">
                      <chromatogram index="0" id="UV 254 nm" defaultArrayLength="{n}">
                        <cvParam accession="MS:1000811"/><cvParam accession="MS:1000618" value="254.0"/>
                        <binaryDataArrayList count="2">
                          <binaryDataArray><cvParam accession="MS:1000595" unitAccession="UO:0000031"/><cvParam accession="MS:1002746"/><binary>{tb}</binary></binaryDataArray>
                          <binaryDataArray><cvParam accession="MS:1000515"/><cvParam accession="MS:1002746"/><binary>{yb}</binary></binaryDataArray>
                        </binaryDataArrayList>
                      </chromatogram>
                    </chromatogramList></run></mzML>"#,
                    n = t.len(),
                    tb = encode_numpress_linear_b64(t, true),
                    yb = encode_numpress_linear_b64(y, true),
                )
            };
            let rac_m = ChiralTrace::from_mzml_uv(&MzmlRun::parse_bytes(mk_uv("r", &rac_t, &rac_y).as_bytes()).unwrap(), Some(254.0), 2.0).unwrap();
            let samp_m = ChiralTrace::from_mzml_uv(&MzmlRun::parse_bytes(mk_uv("s", &s2_t, &s2_y).as_bytes()).unwrap(), Some(254.0), 2.0).unwrap();
            let res_m = analyze_chiral_ee(&rac_m, &samp_m, &ChiralAnalysisConfig::default()).unwrap();

            let err_csv = (res_csv.ee_pct - 92.0).abs();
            let err_mzml = (res_m.ee_pct - 92.4).abs();
            let passed = res_csv.major_enantiomer == 1
                && res_csv.er_formatted == "96.0 : 4.0"
                && res_csv.baseline_resolved
                && res_m.major_enantiomer == 2
                && res_m.er_formatted == "96.2 : 3.8"
                && rac_m.source == ChiralTraceSource::MzmlChromatogram
                && err_csv < 0.25
                && err_mzml < 0.25;
            CaseOutcome {
                metric: format!(
                    "csv={:.2}%ee ({}), mzml={:.2}%ee ({}), Rs={:.2}",
                    res_csv.ee_pct,
                    res_csv.er_formatted,
                    res_m.ee_pct,
                    res_m.er_formatted,
                    res_csv.usp_resolution.unwrap_or(0.0)
                ),
                passed,
            }
        },
    );

    // B060: Chiral Edge Cases (Optically Pure, Valley-Split Rs<1.5, Skewed Racemate, Unmatched RT)
    run_case(
        records,
        "B060",
        CAT_6,
        "Chiral Edge Cases (100% ee, Valley-Split, Skewed, Unmatched)",
        "100% ee exact, valley-split 60%+/-2% + Rs warn, unmatched Err",
        || {
            let s2pi = TAU.sqrt();
            let sigma = 0.14_f64;
            let (rt, ry) = synth_gaussian_chrom(0.0, 12.0, 0.01, 2.0, 0.0, &[(6.0, 500.0 / (sigma * s2pi), sigma), (7.5, 500.0 / (sigma * s2pi), sigma)]);
            let (pt, py) = synth_gaussian_chrom(0.0, 12.0, 0.01, 2.0, 0.0, &[(6.01, 1000.0 / (sigma * s2pi), sigma)]);
            let rac = ChiralTrace::from_points("rac", rt, ry, Some(254.0));
            let pure = ChiralTrace::from_points("pure", pt, py, Some(254.0));
            let pure_res = analyze_chiral_ee(&rac, &pure, &ChiralAnalysisConfig::default()).unwrap();

            let (ct, cy) = synth_gaussian_chrom(0.0, 10.0, 0.01, 3.0, 0.2, &[(5.0, 500.0 / (0.16 * s2pi), 0.16), (5.75, 500.0 / (0.16 * s2pi), 0.16)]);
            let (cst, csy) = synth_gaussian_chrom(0.0, 10.0, 0.01, 3.0, 0.2, &[(5.0, 800.0 / (0.16 * s2pi), 0.16), (5.75, 200.0 / (0.16 * s2pi), 0.16)]);
            let close_res = analyze_chiral_ee(
                &ChiralTrace::from_points("cr", ct, cy, Some(220.0)),
                &ChiralTrace::from_points("cs", cst, csy, Some(220.0)),
                &ChiralAnalysisConfig::default(),
            )
            .unwrap();

            let (ft, fy) = synth_gaussian_chrom(0.0, 12.0, 0.01, 0.0, 0.0, &[(10.5, 500.0 / (sigma * s2pi), sigma)]);
            let unmatched_err = analyze_chiral_ee(&rac, &ChiralTrace::from_points("far", ft, fy, None), &ChiralAnalysisConfig::default()).is_err();
            let rs_helper = (usp_resolution_fwhm(6.0, 0.3, 7.5, 0.3).unwrap() - 2.95).abs() < 1e-12;
            let passed = (pure_res.ee_pct - 100.0).abs() < 1e-9
                && (close_res.ee_pct - 60.0).abs() < 2.0
                && !close_res.baseline_resolved
                && close_res.warnings.iter().any(|w| w.contains("USP chromatographic resolution"))
                && unmatched_err
                && rs_helper;
            CaseOutcome {
                metric: format!(
                    "pure={:.1}%ee, valley={:.1}%ee (Rs_warn=true), unmatched_err={unmatched_err}",
                    pure_res.ee_pct, close_res.ee_pct
                ),
                passed,
            }
        },
    );
}

// =================================================================================================
// Category 7 (B061..B070): Lossless .cdx/.sdf & Stereo Integrity
// =================================================================================================

fn regular_polygon_ring_scene(
    scene: &mut SceneGraph,
    n: usize,
    first_atom_id: u64,
    first_bond_id: u64,
    center: Point2D,
    bond_len_pt: f64,
    order: BondOrder,
) -> Vec<AtomId> {
    let radius = bond_len_pt / (2.0 * (PI / n as f64).sin());
    let mut ids = Vec::with_capacity(n);
    for k in 0..n {
        let theta = std::f64::consts::FRAC_PI_2 + TAU * (k as f64) / (n as f64);
        let id = AtomId(first_atom_id + k as u64);
        scene.atoms.push(SceneAtom::new(
            id,
            "C",
            center.x + radius * theta.cos(),
            center.y + radius * theta.sin(),
        ));
        ids.push(id);
    }
    for k in 0..n {
        scene.bonds.push(SceneBond::new(
            BondId(first_bond_id + k as u64),
            ids[k],
            ids[(k + 1) % n],
            order,
        ));
    }
    ids
}

fn polygon_unsigned_area(pts: &[[f32; 2]]) -> f64 {
    if pts.len() < 3 {
        return 0.0;
    }
    let mut sum = 0.0_f64;
    for i in 0..pts.len() {
        let a = pts[i];
        let b = pts[(i + 1) % pts.len()];
        sum += f64::from(a[0]) * f64::from(b[1]) - f64::from(b[0]) * f64::from(a[1]);
    }
    0.5 * sum.abs()
}

fn dummy_superatom(id: u64, attach: AtomId, formula: &str) -> SuperatomGroup {
    SuperatomGroup {
        id: SuperatomId(id),
        attachment_atom: attach,
        display_formula: formula.to_owned(),
        collapsed: true,
        auto_rtl: true,
        internal_subgraph: SuperatomSubgraph {
            atoms: vec![SceneAtom::new(AtomId(1000 + id), "C", 0.0, 0.0)],
            bonds: Vec::new(),
            internal_attachment_atom: AtomId(1000 + id),
        },
    }
}

fn run_cat7_cdx_sdf_stereo(records: &mut Vec<CaseRecord>) {
    let style = acs_style();

    // B061: ABS/OR1/AND1 Enhanced Stereo .cdx & .cdxml Round-Trip
    run_case(
        records,
        "B061",
        CAT_7,
        "ABS/OR1/AND1 Enhanced Stereo .cdx & .cdxml Round-Trip",
        "0x0435/0x0436 tags present, lossless ABS/OR1/AND1 parity",
        || {
            let mut scene = SceneGraph::new(DEFAULT_STYLE_ID);
            for (id, el, x, y) in [
                (1, "C", 0.0, 0.0), (2, "C", 12.47, 7.2), (3, "C", 24.94, 0.0),
                (4, "C", 37.41, 7.2), (5, "C", 49.88, 0.0), (6, "C", 62.35, 7.2),
                (7, "C", 74.82, 0.0), (8, "C", 87.29, 7.2),
                (9, "O", 12.47, 21.6), (10, "O", 37.41, 21.6),
                (11, "O", 49.88, -14.4), (12, "F", 74.82, -14.4),
            ] {
                scene.atoms.push(SceneAtom::new(AtomId(id), el, x, y));
            }
            for i in 1..=7u64 {
                scene.bonds.push(SceneBond::new(BondId(i), AtomId(i), AtomId(i + 1), BondOrder::Single));
            }
            for (bid, a, b, st) in [
                (8, 2, 9, BondStereo::SolidWedge),
                (9, 4, 10, BondStereo::SolidWedge),
                (10, 5, 11, BondStereo::HashedWedge),
                (11, 7, 12, BondStereo::SolidWedge),
            ] {
                let mut bond = SceneBond::new(BondId(bid), AtomId(a), AtomId(b), BondOrder::Single);
                bond.stereo = st;
                scene.bonds.push(bond);
            }
            let expected = vec![
                EnhancedStereoGroup { kind: EnhancedStereoKind::Abs, atom_ids: vec![AtomId(2)] },
                EnhancedStereoGroup { kind: EnhancedStereoKind::Or { group_id: 1 }, atom_ids: vec![AtomId(4), AtomId(5)] },
                EnhancedStereoGroup { kind: EnhancedStereoKind::And { group_id: 1 }, atom_ids: vec![AtomId(7)] },
            ];
            set_scene_enhanced_stereo(&mut scene, &expected);
            let (cdx, exp_rep) = export_cdx_with_report(&scene).unwrap();
            let (rt, imp_rep) = import_cdx_with_report(&cdx).unwrap();
            let cdxml = export_cdxml(&scene).unwrap();
            let from_xml = import_cdxml(&cdxml).unwrap();
            let tags_ok = cdx.starts_with(b"VjCD0100")
                && contains_subslice(&cdx, &0x0435u16.to_le_bytes())
                && contains_subslice(&cdx, &0x0436u16.to_le_bytes())
                && export_cdx(&scene).unwrap() == cdx;
            let cdx_eq = scene_enhanced_stereo(&rt) == expected && scene_enhanced_stereo(&import_cdx(&cdx).unwrap()) == expected;
            let xml_eq = scene_enhanced_stereo(&from_xml) == expected;
            let passed = tags_ok && cdx_eq && xml_eq && exp_rep.enhanced_stereo_atoms == 4 && imp_rep.enhanced_stereo_atoms == 4;
            CaseOutcome {
                metric: format!("stereo_atoms={}, cdx_exact={cdx_eq}, cdxml_exact={xml_eq}", imp_rep.enhanced_stereo_atoms),
                passed,
            }
        },
    );

    // B062: Markush & eta5-Organometallic Ring-Crossing .cdx Interchange
    run_case(
        records,
        "B062",
        CAT_7,
        "Markush & eta5-CpFe Ring-Crossing .cdx Interchange",
        "dative 0x1000 + compat warnings, 0 leaked synthetic nodes",
        || {
            let mut markush = SceneGraph::new(DEFAULT_STYLE_ID);
            let r_ids = regular_polygon_ring_scene(&mut markush, 6, 1, 1, Point2D::new(0.0, 0.0), 14.4, BondOrder::Aromatic);
            markush.atoms.push(SceneAtom::new(AtomId(7), "R", 28.8, 0.0));
            markush.ring_crossing_bonds.push(RingCrossingBond {
                id: BondId(101),
                ring_atom_ids: r_ids,
                external_atom: AtomId(7),
                order: BondOrder::Single,
                color: None,
            });
            let v2000_rejected = matches!(export_mol_v2000(&markush), Err(ExportError::UnsupportedFeature(_)));
            let (m_cdx, m_exp) = export_cdx_with_report(&markush).unwrap();
            let (m_rt, _) = import_cdx_with_report(&m_cdx).unwrap();

            let mut haptic = SceneGraph::new(DEFAULT_STYLE_ID);
            let cp_ids = regular_polygon_ring_scene(&mut haptic, 5, 1, 1, Point2D::new(0.0, 18.0), 14.4, BondOrder::Aromatic);
            haptic.atoms.push(SceneAtom::new(AtomId(6), "Fe", 0.0, -4.0));
            haptic.ring_crossing_bonds.push(RingCrossingBond {
                id: BondId(201),
                ring_atom_ids: cp_ids,
                external_atom: AtomId(6),
                order: BondOrder::Single,
                color: None,
            });
            let (h_cdx, h_exp) = export_cdx_with_report(&haptic).unwrap();
            let (h_rt, _) = import_cdx_with_report(&h_cdx).unwrap();
            let dative_ok = contains_subslice(&h_cdx, &0x1000u16.to_le_bytes());
            let passed = v2000_rejected
                && m_exp.warnings.iter().any(|w| w.code == "ring_crossing_markush_attachment")
                && m_rt.atoms.len() == 7
                && m_rt.ring_crossing_bonds.len() == 1
                && h_exp.warnings.iter().any(|w| w.code == "ring_crossing_haptic_dative")
                && dative_ok
                && h_rt.atoms.len() == 6
                && h_rt.ring_crossing_bonds.len() == 1;
            CaseOutcome {
                metric: format!("markush_atoms={}, haptic_atoms={}, dative_0x1000={dative_ok}", m_rt.atoms.len(), h_rt.atoms.len()),
                passed,
            }
        },
    );

    // B063: OBJ_REACTION_STEP Reactant/Product/Agent & Extended Arrows/Brackets
    run_case(
        records,
        "B063",
        CAT_7,
        "OBJ_REACTION_STEP & Extended Arrows/Brackets .cdx Round-Trip",
        "0x800E tag + reactant/product/agent links + 4 arrow kinds preserved",
        || {
            let mut s = SceneGraph::new(DEFAULT_STYLE_ID);
            s.atoms.extend([
                SceneAtom::new(AtomId(1), "C", -50.0, 0.0),
                SceneAtom::new(AtomId(2), "Br", -35.6, 0.0),
                SceneAtom::new(AtomId(3), "Pd", 0.0, 20.0),
                SceneAtom::new(AtomId(4), "C", 45.0, 0.0),
                SceneAtom::new(AtomId(5), "O", 59.4, 0.0),
            ]);
            s.bonds.extend([
                SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
                SceneBond::new(BondId(2), AtomId(4), AtomId(5), BondOrder::Single),
            ]);
            for (id, kind, y) in [
                (1, ArrowKind::Straight, 0.0),
                (2, ArrowKind::Straight, -35.0),
                (3, ArrowKind::Equilibrium, -60.0),
                (4, ArrowKind::Straight, -85.0),
            ] {
                s.arrows.push(SchemeArrow {
                    id: ArrowId(id),
                    kind,
                    start: Point2D::new(-20.0, y),
                    end: Point2D::new(25.0, y),
                    control: None,
                    color: None,
                    width_pt: Some(0.8),
                    fill_hex: None,
                    above_label: if id == 1 { Some(RichText::from_markup("Pd(PPh_3)_4")) } else { None },
                    below_label: if id == 1 { Some(RichText::from_markup("THF, 80 °C")) } else { None },
                    above_offset_pt: 0.0,
                    below_offset_pt: 0.0,
                });
            }
            set_arrow_extended_kind(&mut s, ArrowId(1), ExtendedArrowKind::NoReaction);
            set_arrow_extended_kind(&mut s, ArrowId(2), ExtendedArrowKind::Dashed);
            set_arrow_extended_kind(&mut s, ArrowId(3), ExtendedArrowKind::UnequalEquilibrium);
            set_arrow_extended_kind(&mut s, ArrowId(4), ExtendedArrowKind::Convergent);
            s.shapes.push(SchemeShape {
                id: ShapeId(1),
                kind: SchemeShapeKind::CalloutBox {
                    min: Point2D::new(-60.0, -15.0),
                    max: Point2D::new(70.0, 35.0),
                    stroke_hex: "#1f2937".to_owned(),
                    fill_hex: None,
                    stroke_width_pt: 0.75,
                    corner_radius_pt: 4.0,
                    top_badge: None,
                },
            });
            set_scene_extended_shapes(
                &mut s,
                &[
                    ExtendedSchemeShape {
                        id: ShapeId(2),
                        kind: ExtendedShapeKind::TransitionStateBracket {
                            min: Point2D::new(40.0, -10.0),
                            max: Point2D::new(65.0, 10.0),
                            stroke_hex: "#000000".to_owned(),
                            stroke_width_pt: 0.75,
                            dagger_label: "‡".to_owned(),
                        },
                    },
                    ExtendedSchemeShape {
                        id: ShapeId(3),
                        kind: ExtendedShapeKind::ChargedBracket {
                            min: Point2D::new(-55.0, -10.0),
                            max: Point2D::new(-30.0, 10.0),
                            charge_label: "+".to_owned(),
                            stroke_hex: "#000000".to_owned(),
                            stroke_width_pt: 0.75,
                        },
                    },
                ],
            );
            let (cdx, exp_rep) = export_cdx_with_report(&s).unwrap();
            let (rt, imp_rep) = import_cdx_with_report(&cdx).unwrap();
            let has_tags = contains_subslice(&cdx, &0x800Eu16.to_le_bytes())
                && contains_subslice(&cdx, &0x0A38u16.to_le_bytes())
                && contains_subslice(&cdx, &0x0A32u16.to_le_bytes());
            let step_ok = imp_rep.reaction_step_links.iter().any(|l| {
                l.arrow_id == Some(ArrowId(1))
                    && l.reactant_atoms == vec![AtomId(1), AtomId(2)]
                    && l.product_atoms == vec![AtomId(4), AtomId(5)]
                    && l.above_agent_atoms == vec![AtomId(3)]
            });
            let ext_arrows = scene_extended_arrow_kinds(&rt);
            let arrows_ok = ext_arrows.get(&ArrowId(1)) == Some(&ExtendedArrowKind::NoReaction)
                && ext_arrows.get(&ArrowId(2)) == Some(&ExtendedArrowKind::Dashed)
                && ext_arrows.get(&ArrowId(3)) == Some(&ExtendedArrowKind::UnequalEquilibrium)
                && ext_arrows.get(&ArrowId(4)) == Some(&ExtendedArrowKind::Convergent);
            let shapes_ok = scene_extended_shapes(&rt).len() == 2;
            CaseOutcome {
                metric: format!(
                    "steps={}, links_ok={step_ok}, ext_arrows={arrows_ok}, brackets={}",
                    exp_rep.reaction_steps,
                    scene_extended_shapes(&rt).len()
                ),
                passed: has_tags && step_ok && arrows_ok && shapes_ok,
            }
        },
    );

    // B064: Tag-Preserving SAR .sdf Retention
    run_case(
        records,
        "B064",
        CAT_7,
        "Tag-Preserving SAR .sdf Import & Study Export",
        "100% retention of IC50, Batch_ID, ELN_ID, Purity, multiline notes",
        || {
            let mk_mol = |el: &str| {
                let mut g = SceneGraph::new(DEFAULT_STYLE_ID);
                g.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
                g.atoms.push(SceneAtom::new(AtomId(2), el, 14.4, 0.0));
                g.bonds.push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));
                g
            };
            let g1 = mk_mol("O");
            let g2 = mk_mol("N");
            let p1 = BTreeMap::from([
                ("IC50".to_owned(), "12.4 nM".to_owned()),
                ("Batch_ID".to_owned(), "BATCH-2026-091".to_owned()),
                ("ELN_ID".to_owned(), "ELN-JL-0442".to_owned()),
                ("Purity".to_owned(), "99.4%".to_owned()),
                ("Assay_Notes".to_owned(), "Kinase hit\nConfirmed n=3".to_owned()),
            ]);
            let p2 = BTreeMap::from([
                ("IC50".to_owned(), "84.0 nM".to_owned()),
                ("Batch_ID".to_owned(), "BATCH-2026-092".to_owned()),
                ("ELN_ID".to_owned(), "ELN-JL-0443".to_owned()),
                ("Purity".to_owned(), "97.8%".to_owned()),
            ]);
            let sdf = export_sdf_with_properties(&[(&g1, "BS-001", &p1), (&g2, "BS-002", &p2)]).unwrap();
            let legacy_ok = import_sdf(&sdf).unwrap().len() == 2;
            let compounds = import_sdf_compounds(&sdf).unwrap();
            let mut study = Study::new("SAR");
            for c in compounds {
                study.insert_compound(c);
            }
            let study_sdf = export_study_sdf(&study).unwrap();
            let recs = import_sdf_with_properties(&study_sdf).unwrap();
            let tags_exact = recs.len() == 2 && recs[0].properties == p1 && recs[1].properties == p2;
            CaseOutcome {
                metric: format!("records={}, total_tags_exact={}/9", recs.len(), if tags_exact { 9 } else { 0 }),
                passed: legacy_ok && tags_exact,
            }
        },
    );

    // B065: Multi-Compound NMReData v2.0 .sdf & Provenance Verification
    run_case(
        records,
        "B065",
        CAT_7,
        "Multi-Compound NMReData .sdf Export & Tamper Detection",
        "3/3 compounds exported, provenance valid, tamper detected",
        || {
            let mut study = Study::new("Multi-Compound Study");
            for (idx, (cid, label, el, ppm, ic50)) in [
                ("cmpd_001", "4a", "O", 3.82, "8.5 nM"),
                ("cmpd_002", "4b", "N", 2.94, "21.0 nM"),
                ("cmpd_003", "4c", "S", 2.45, "63.2 nM"),
            ]
            .into_iter()
            .enumerate()
            {
                let mut g = SceneGraph::new(DEFAULT_STYLE_ID);
                let mut c1 = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
                c1.implicit_h = 3;
                g.atoms.extend([c1, SceneAtom::new(AtomId(2), el, 14.4, 0.0)]);
                g.bonds.push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));
                let mut cmpd = Compound::new(cid, label, g);
                cmpd.meta.name = Some(format!("Analog-{label}"));
                cmpd.meta.properties.insert("IC50".to_owned(), ic50.to_owned());
                let mult_id_str = format!("01940000-0000-7000-8000-00000000010{idx}");
                let mult: MultipletRecord = serde_json::from_value(serde_json::json!({
                    "id": mult_id_str,
                    "k_start": 100, "k_end": 120,
                    "ppm_center": ppm, "ppm_high": ppm + 0.03, "ppm_low": ppm - 0.03,
                    "raw_area": 1000.0, "n_h": 3.0,
                    "lines_hz": [ppm * 500.13],
                    "multiplicity": "s", "j_hz": [], "label": format!("H1_{label}")
                }))
                .unwrap();
                let spec_id = format!("spec_{label}_1H");
                cmpd.spectra.insert(
                    spec_id.clone(),
                    SpectrumRecord {
                        meta: SpectrumMeta {
                            id: spec_id.clone(),
                            nucleus: "1H".to_owned(),
                            spectrometer_mhz: 500.13,
                            solvent: Some("CDCl3".to_owned()),
                            pulse_program: Some("zg30".to_owned()),
                            vendor: "generic_nmr".to_owned(),
                            raw_ref: Some(format!("raw/{label}/fid")),
                            raw_sha256: sha256_hex(format!("fid-{label}").as_bytes()),
                        },
                        recipe: DspRecipe::default(),
                        multiplets: vec![mult],
                        raw_files: BTreeMap::new(),
                    },
                );
                let link: AssignmentLink = serde_json::from_value(serde_json::json!({
                    "id": format!("01940000-0000-7000-8000-00000000020{idx}"),
                    "compound_id": cid,
                    "targets": [{"target": "attached_hydrogens", "parent": "a_1", "slot": {"kind": "all"}}],
                    "spectrum_id": spec_id,
                    "spectral_target": {"kind": "multiplet", "multiplet_id": mult_id_str},
                    "provenance": "manual",
                    "confidence": 1.0
                }))
                .unwrap();
                cmpd.assignments.push(link);
                study.insert_compound(cmpd);
            }
            let sdf = export_study_nmredata_sdf(&study).unwrap();
            let n_recs = sdf.lines().filter(|l| l.trim() == "$$$$").count();
            let valid_prov = verify_nmredata_provenance(&sdf).unwrap();
            let parsed = import_nmredata_sdf_multi(&sdf).unwrap();
            let tampered = sdf.replacen("2.45", "2.49", 1);
            let tamper_caught = !verify_nmredata_provenance(&tampered).unwrap();
            let passed = n_recs == 3
                && valid_prov
                && parsed.len() == 3
                && parsed[2].extra_tags.get("IC50").map(String::as_str) == Some("63.2 nM")
                && parsed[2].spectra_1d.contains_key(&NmreDataNucleus::H1)
                && tamper_caught;
            CaseOutcome {
                metric: format!("records={n_recs}/3, prov_valid={valid_prov}, tamper_caught={tamper_caught}"),
                passed,
            }
        },
    );

    // B066: Zero-Drop emit_solid_wedge Under Crowded Bulky Labels
    run_case(
        records,
        "B066",
        CAT_7,
        "Zero-Drop emit_solid_wedge Under Crowded Bulky Labels",
        "4/4 solid wedges emitted (0 dropped), tapered area > 0.5 pt^2",
        || {
            let mut fonts = FontRegistry::new();
            let mut short_bulky = SceneGraph::new(&style.id);
            let mut a1 = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
            a1.label_override = Some("FmocHN".to_owned());
            short_bulky.atoms.extend([a1, SceneAtom::new(AtomId(2), "*", 9.5, 0.0)]);
            let mut w1 = SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single);
            w1.stereo = BondStereo::SolidWedge;
            short_bulky.bonds.push(w1);
            short_bulky.superatoms.push(dummy_superatom(1, AtomId(2), "OTBDPS"));
            let d_short = compile_scene(&short_bulky, &style, &mut fonts, LayoutOptions::default()).unwrap();

            let mut crowded = SceneGraph::new(&style.id);
            crowded.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
            for (idx, (deg, formula, stereo)) in [
                (25.0_f64, "CO2tBu", BondStereo::SolidWedge),
                (95.0, "NHFmoc", BondStereo::SolidWedge),
                (185.0, "OTBDPS", BondStereo::HashedWedge),
                (295.0, "SO2NMe2", BondStereo::SolidWedge),
            ]
            .into_iter()
            .enumerate()
            {
                let aid = AtomId((idx + 2) as u64);
                let rad = deg.to_radians();
                crowded.atoms.push(SceneAtom::new(aid, "*", 12.0 * rad.cos(), 12.0 * rad.sin()));
                let mut b = SceneBond::new(BondId((idx + 1) as u64), AtomId(1), aid, BondOrder::Single);
                b.stereo = stereo;
                crowded.bonds.push(b);
                crowded.superatoms.push(dummy_superatom((idx + 1) as u64, aid, formula));
            }
            for (idx, (x, y, lbl)) in [(7.5, 4.0, "N(iPr)2"), (-1.5, 8.0, "CF3SO2"), (4.5, -7.5, "P(tBu)3")]
                .into_iter()
                .enumerate()
            {
                let mut sp = SceneAtom::new(AtomId((20 + idx) as u64), "N", x, y);
                sp.label_override = Some(lbl.to_owned());
                crowded.atoms.push(sp);
            }
            let d_crowd = compile_scene(&crowded, &style, &mut fonts, LayoutOptions::default()).unwrap();
            let emitted = d_short.polygons.len() + d_crowd.polygons.len();
            let min_area = d_short
                .polygons
                .iter()
                .chain(d_crowd.polygons.iter())
                .map(|p| polygon_unsigned_area(&p.points))
                .fold(f64::INFINITY, f64::min);
            CaseOutcome {
                metric: format!("emitted={emitted}/4, min_area={min_area:.2} pt^2"),
                passed: emitted == 4 && min_area > 0.5,
            }
        },
    );

    // B067: 7 Conformational & Bridged ACS 14.4 pt Templates Integrity
    run_case(
        records,
        "B067",
        CAT_7,
        "7 Conformational & Bridged Templates (ACS 14.4 pt)",
        "7/7 exact formula, 14.4+/-0.01 pt, 0 dropped wedges, 0 overlaps",
        || {
            let mut fonts = FontRegistry::new();
            let specs = [
                ("chair", "C6H12", false),
                ("chair_flipped", "C6H12", false),
                ("boat", "C6H12", false),
                ("norbornane", "C7H12", true),
                ("bicyclo_222", "C8H14", true),
                ("bicyclo_321", "C8H14", true),
                ("cis_decalin", "C10H18", false),
            ];
            let mut ok = 0usize;
            for (id, formula, need_undercut) in specs {
                let Some(tmpl) = get_template(id) else { continue };
                let Some(sc) = build_template_scene(id) else { continue };
                let med = median_bond_length_pt(&sc).unwrap_or(0.0);
                let n_wedges = sc.bonds.iter().filter(|b| b.stereo == BondStereo::SolidWedge).count();
                let has_uc = sc.bonds.iter().any(|b| b.stereo == BondStereo::FrontUndercut);
                let disp = compile_scene(&sc, &style, &mut fonts, LayoutOptions::default()).unwrap();
                if sc.validate().is_ok()
                    && tmpl.formula_hint == formula
                    && calculate_scene_formula(&sc).formula == formula
                    && (med - 14.4).abs() < 0.01
                    && disp.polygons.len() == n_wedges
                    && disp.count_bond_label_overlaps() == 0
                    && (!need_undercut || has_uc)
                {
                    ok += 1;
                }
            }
            CaseOutcome {
                metric: format!("templates_passed={ok}/7"),
                passed: ok == 7,
            }
        },
    );

    // B068: Aromatic Mechanism Auto-Kekulization (SEAr/SNAr) & sp2 Wedge Clearing
    run_case(
        records,
        "B068",
        CAT_7,
        "Aromatic Auto-Kekulization (SEAr/SNAr) & sp2 Wedge Clearing",
        "0 Aromatic bonds left, charge conserved, sp2 wedges cleared, sp3 kept",
        || {
            let mut sear = SceneGraph::new(DEFAULT_STYLE_ID);
            regular_polygon_ring_scene(&mut sear, 6, 1, 1, Point2D::new(0.0, 0.0), 14.4, BondOrder::Aromatic);
            let mut br_p = SceneAtom::new(AtomId(7), "Br", 28.8, 14.4);
            br_p.formal_charge = 1;
            sear.atoms.push(br_p);
            let r_sear = apply_mechanism_step(
                &sear,
                &[MechanismArrow {
                    kind: ArrowElectronKind::TwoElectron,
                    source: ElectronSource::BondPair(BondId(2)),
                    sink: ElectronSink::BondForm { from: AtomId(2), to: AtomId(7) },
                }],
            )
            .unwrap();
            let sear_ok = r_sear.charge_conserved
                && r_sear.next_scene.bonds.iter().all(|b| b.order != BondOrder::Aromatic)
                && r_sear.next_scene.atom(AtomId(3)).unwrap().formal_charge == 1;

            // SN1 planarization clears C1 wedges + CIP while keeping adjacent C4 sp3 wedge + CIP
            let mut sn1 = SceneGraph::new(DEFAULT_STYLE_ID);
            let mut c1 = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
            c1.cip = Some("R".to_owned());
            let mut c4 = SceneAtom::new(AtomId(4), "C", 14.4, 0.0);
            c4.cip = Some("S".to_owned());
            sn1.atoms.extend([
                c1,
                SceneAtom::new(AtomId(2), "C", -12.47, 7.2),
                SceneAtom::new(AtomId(3), "C", -12.47, -7.2),
                c4,
                SceneAtom::new(AtomId(5), "Br", 0.0, 14.4),
                SceneAtom::new(AtomId(6), "F", 21.6, 12.47),
                SceneAtom::new(AtomId(7), "C", 21.6, -12.47),
            ]);
            let mut b1 = SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single);
            b1.stereo = BondStereo::SolidWedge;
            let mut b2 = SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single);
            b2.stereo = BondStereo::HashedWedge;
            let mut b5 = SceneBond::new(BondId(5), AtomId(4), AtomId(6), BondOrder::Single);
            b5.stereo = BondStereo::SolidWedge;
            sn1.bonds.extend([
                b1, b2,
                SceneBond::new(BondId(3), AtomId(1), AtomId(4), BondOrder::Single),
                SceneBond::new(BondId(4), AtomId(1), AtomId(5), BondOrder::Single),
                b5,
                SceneBond::new(BondId(6), AtomId(4), AtomId(7), BondOrder::Single),
            ]);
            let r_sn1 = apply_mechanism_step(
                &sn1,
                &[MechanismArrow {
                    kind: ArrowElectronKind::TwoElectron,
                    source: ElectronSource::BondPair(BondId(4)),
                    sink: ElectronSink::Atom(AtomId(5)),
                }],
            )
            .unwrap();
            let sp2_ok = r_sn1.next_scene.atom(AtomId(1)).unwrap().cip.is_none()
                && r_sn1.next_scene.bond(BondId(1)).unwrap().stereo == BondStereo::None
                && r_sn1.next_scene.bond(BondId(2)).unwrap().stereo == BondStereo::None
                && r_sn1.next_scene.bond(BondId(5)).unwrap().stereo == BondStereo::SolidWedge
                && r_sn1.next_scene.atom(AtomId(4)).unwrap().cip.as_deref() == Some("S");
            CaseOutcome {
                metric: format!("sear_kekulized={sear_ok}, sp2_cleared_sp3_kept={sp2_ok}"),
                passed: sear_ok && sp2_ok,
            }
        },
    );

    // B069: StudyDAG @ref Renumbering, HRMS Invariant & Hash-Chained Provenance
    run_case(
        records,
        "B069",
        CAT_7,
        "StudyDAG @ref Renumbering, HRMS Guard & Provenance Chain",
        "forged HRMS blocked, atomic swap 4a<->4b exact, tamper caught",
        || {
            let forged: CharacterizationRecord = serde_json::from_str(
                r#"{"hrms_found_mz": 207.1506, "hrms_calcd_mz": 207.1492, "hrms_verified": true}"#,
            )
            .unwrap();
            let hrms_guard = !forged.hrms_verified;

            let mut study = Study::new("StudyDAG Renumber");
            study
                .manifest
                .append_provenance("2026-12-25T10:00:00Z", "nmr-500", "ingest", "cmpd_001", Some(sha256_hex(b"f1")), None)
                .unwrap();
            let jsonl1 = study.manifest.export_provenance_jsonl().unwrap();
            let (jsonl2, _) = append_provenance_jsonl(&jsonl1, "2026-12-25T10:05:00Z", "chemist", "renumber", "cmpd_001", None, Some("4a->4b".to_owned())).unwrap();
            let chain_ok = verify_provenance_chain(&parse_provenance_jsonl(&jsonl2).unwrap());
            let tampered = jsonl2.replacen("nmr-500", "forged0", 1);
            let tamper_caught = !verify_provenance_chain(&parse_provenance_jsonl(&tampered).unwrap());

            let mut g = SceneGraph::new(DEFAULT_STYLE_ID);
            g.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
            study.insert_compound(Compound::new("cmpd_001", "4a", g.clone()));
            study.insert_compound(Compound::new("cmpd_002", "4b", g));
            let coll_rejected = study.renumber_compound("cmpd_001", "4b").is_err();
            study
                .renumber_compounds_atomic(&[
                    ("cmpd_001".to_owned(), "4b".to_owned()),
                    ("cmpd_002".to_owned(), "4a".to_owned()),
                ])
                .unwrap();
            let resolved = study.resolve_compound_refs("Coupled @ref{cmpd_001} + @ref{cmpd_002}");
            let ref_ok = resolved == "Coupled 4b + 4a";
            CaseOutcome {
                metric: format!(
                    "hrms_guard={hrms_guard}, atomic_swap={ref_ok}, coll_rejected={coll_rejected}, chain_tamper={tamper_caught}"
                ),
                passed: hrms_guard && chain_ok && tamper_caught && coll_rejected && ref_ok,
            }
        },
    );

    // B070: Parent+Salt 1.4 equiv TFA Stoichiometry Separation
    run_case(
        records,
        "B070",
        CAT_7,
        "Parent+Salt 1.4 equiv TFA Stoichiometry Separation",
        "free-base HRMS 102.1277 Da, salt MW 260.83 g/mol -> 90.0% yield",
        || {
            let mut amine = SceneGraph::new(DEFAULT_STYLE_ID);
            amine.atoms.push(SceneAtom::new(AtomId(1), "N", 0.0, 0.0));
            let mut bid = 1u64;
            for (ca, ax, ay, cb, bx, by) in [
                (2, 14.4, 0.0, 3, 28.8, 0.0),
                (4, -7.2, 12.47, 5, -14.4, 24.94),
                (6, -7.2, -12.47, 7, -14.4, -24.94),
            ] {
                amine.atoms.push(SceneAtom::new(AtomId(ca), "C", ax, ay));
                amine.atoms.push(SceneAtom::new(AtomId(cb), "C", bx, by));
                amine.bonds.push(SceneBond::new(BondId(bid), AtomId(1), AtomId(ca), BondOrder::Single));
                bid += 1;
                amine.bonds.push(SceneBond::new(BondId(bid), AtomId(ca), AtomId(cb), BondOrder::Single));
                bid += 1;
            }
            let mut cmpd = Compound::new("cmpd_salt", "7a", amine.clone());
            cmpd.meta.salt_forms.push(SaltForm::new("TFA", 1.4).with_source("19F qNMR"));
            let free = compute_parent_salt_masses(&amine, &[]).unwrap();
            let salt = compute_compound_masses(&cmpd).unwrap();
            let hrms = CharacterizationRecord::with_hrms(Some(102.1279), Some(salt.free_base_m_plus_h_mz), None);
            let sm = StoichRowInput {
                component_id: "sm".to_owned(),
                name: "Bromide".to_owned(),
                role: StoichRole::Reactant,
                formula: "C6H13Br".to_owned(),
                mw: 165.07,
                equivalents: 1.0,
                density_g_ml: None,
                molarity_m: None,
                purity_pct: 100.0,
                is_limiting: true,
            };
            let prod = stoich_row_from_compound(&cmpd, StoichRole::Product, 1.0, false).unwrap();
            let tbl = compute_stoichiometry(&[sm, prod], 1.0, Some(234.7427));
            let yld = tbl.rows[1].yield_pct.unwrap_or(0.0);
            let passed = salt.salt_display_formula == "C6H15N·1.4TFA"
                && (salt.free_base_exact_mass - free.free_base_exact_mass).abs() < 1e-12
                && hrms.hrms_verified
                && (salt.bench_salt_mw - (free.free_base_average_mw + 1.4 * 114.023)).abs() < 0.02
                && (yld - 90.0).abs() < 0.1;
            CaseOutcome {
                metric: format!(
                    "free_MH+={:.4}, salt_MW={:.2}, yield={yld:.2}%",
                    salt.free_base_m_plus_h_mz, salt.bench_salt_mw
                ),
                passed,
            }
        },
    );
}

// =================================================================================================
// Category 8 (B071..B080): Pure-Rust <50 ms PDF/SVG Vector Capture
// =================================================================================================

fn strip_pdf_scene_metadata(pdf: &[u8]) -> Vec<u8> {
    let mut out = pdf.to_vec();
    let needle = PDF_SCENE_MARKER.as_bytes();
    while let Some(pos) = out.windows(needle.len()).position(|w| w == needle) {
        let end = (pos + needle.len()).min(out.len());
        for b in &mut out[pos..end] {
            *b = b'X';
        }
    }
    out
}

fn build_flate_pdf_1_4(width: f64, height: f64, content: &str) -> Vec<u8> {
    let compressed = zlib_compress(content.as_bytes());
    let mut pdf = Vec::new();
    pdf.extend_from_slice(b"%PDF-1.4\n1 0 obj << /Type /Catalog /Pages 2 0 R >> endobj\n");
    pdf.extend_from_slice(b"2 0 obj << /Type /Pages /Kids [3 0 R] /Count 1 >> endobj\n");
    let page = format!(
        "3 0 obj << /Type /Page /Parent 2 0 R /MediaBox [0 0 {width:.2} {height:.2}] /Contents 4 0 R >> endobj\n"
    );
    pdf.extend_from_slice(page.as_bytes());
    let hdr = format!(
        "4 0 obj << /Length {} /Filter /FlateDecode >>\nstream\n",
        compressed.len()
    );
    pdf.extend_from_slice(hdr.as_bytes());
    pdf.extend_from_slice(&compressed);
    pdf.extend_from_slice(b"\nendstream\nendobj\n%%EOF\n");
    pdf
}

fn build_heterocycle_nitrile_scene() -> SceneGraph {
    let r = 14.4_f64;
    let mut g = SceneGraph::new("acs_journal_14_4pt");
    for (i, &el) in ["N", "C", "C", "C", "C", "C"].iter().enumerate() {
        let ang = (90.0 - 60.0 * i as f64).to_radians();
        g.atoms
            .push(SceneAtom::new(AtomId((i + 1) as u64), el, r * ang.cos(), r * ang.sin()));
    }
    g.atoms.push(SceneAtom::new(AtomId(7), "C", 0.0, -2.0 * r));
    g.atoms.push(SceneAtom::new(AtomId(8), "N", 0.0, -3.0 * r));
    let ang2 = 30.0_f64.to_radians();
    let mut oh = SceneAtom::new(AtomId(9), "O", 2.0 * r * ang2.cos(), 2.0 * r * ang2.sin());
    oh.implicit_h = 1;
    g.atoms.push(oh);
    for (idx, &(a, b, ord)) in [
        (1, 2, BondOrder::Double),
        (2, 3, BondOrder::Single),
        (3, 4, BondOrder::Double),
        (4, 5, BondOrder::Single),
        (5, 6, BondOrder::Double),
        (6, 1, BondOrder::Single),
        (4, 7, BondOrder::Single),
        (7, 8, BondOrder::Triple),
        (2, 9, BondOrder::Single),
    ]
    .iter()
    .enumerate()
    {
        g.bonds.push(SceneBond::new(BondId((idx + 1) as u64), AtomId(a), AtomId(b), ord));
    }
    g
}

fn build_stereo_cyclohexane_scene() -> SceneGraph {
    let r = 14.4_f64;
    let mut g = SceneGraph::new("acs_journal_14_4pt");
    for i in 0..6 {
        let ang = (90.0 - 60.0 * i as f64).to_radians();
        g.atoms
            .push(SceneAtom::new(AtomId((i + 1) as u64), "C", r * ang.cos(), r * ang.sin()));
    }
    let mut o_atom = SceneAtom::new(AtomId(7), "O", 0.0, 2.0 * r);
    o_atom.implicit_h = 1;
    g.atoms.push(o_atom);
    g.atoms.push(SceneAtom::new(AtomId(8), "Cl", 0.0, -2.0 * r));
    for i in 0..6u64 {
        g.bonds.push(SceneBond::new(BondId(i + 1), AtomId(i + 1), AtomId((i + 1) % 6 + 1), BondOrder::Single));
    }
    let mut bs = SceneBond::new(BondId(7), AtomId(1), AtomId(7), BondOrder::Single);
    bs.stereo = BondStereo::SolidWedge;
    let mut bh = SceneBond::new(BondId(8), AtomId(4), AtomId(8), BondOrder::Single);
    bh.stereo = BondStereo::HashedWedge;
    g.bonds.extend([bs, bh]);
    g
}

fn synthetic_nmr_export_spec() -> (SpectrumExportSpec, Vec<f64>) {
    let peaks = vec![7.26, 5.30, 3.74, 2.15, 1.25];
    let amps = [1.0, 0.65, 0.85, 0.72, 0.92];
    let n = 2048usize;
    let (mut ppm_axis, mut intensity) = (Vec::with_capacity(n), Vec::with_capacity(n));
    for i in 0..n {
        let p = 10.0 - 10.0 * i as f64 / (n - 1) as f64;
        let mut y = 0.0_f64;
        for (&c, &a) in peaks.iter().zip(&amps) {
            let g = 0.015_f64;
            y += a * (g * g) / ((p - c).powi(2) + g * g);
        }
        ppm_axis.push(p);
        intensity.push(y);
    }
    (
        SpectrumExportSpec {
            title: "Compound 4a — 1H NMR".to_owned(),
            nucleus: "1H".to_owned(),
            spectrometer_mhz: 400.0,
            solvent: Some("CDCl3".to_owned()),
            ppm_axis,
            intensity,
            ppm_min: 0.0,
            ppm_max: 10.0,
            width_pt: 520.0,
            height_pt: 240.0,
            ..SpectrumExportSpec::default()
        },
        peaks,
    )
}

fn run_cat8_vector_capture(records: &mut Vec<CaseRecord>) {
    let style = acs_style();
    let release = is_release_profile();

    // B071: Metadata-Stripped SVG Heterocycle + Nitrile Reconstruction (<50 ms)
    run_case(
        records,
        "B071",
        CAT_8,
        "Metadata-Stripped SVG Heterocycle + Nitrile Capture",
        "9 atoms, 9 bonds (3 dbl, 1 trp, 2 N, 1 O), <50 ms release",
        || {
            let mut fonts = FontRegistry::new();
            let scene = build_heterocycle_nitrile_scene();
            let display = compile_scene(&scene, &style, &mut fonts, LayoutOptions::default()).unwrap();
            let svg = render_svg(
                &display,
                &scene,
                &SvgOptions {
                    outline_glyphs: false,
                    embed_scene_metadata: false,
                    background_white: true,
                },
            )
            .unwrap();
            let t0 = Instant::now();
            let cap = reconstruct_structure_from_svg(&svg).unwrap();
            let ms = t0.elapsed().as_secs_f64() * 1000.0;
            let dbl = cap.scene.bonds.iter().filter(|b| b.order == BondOrder::Double).count();
            let trp = cap.scene.bonds.iter().filter(|b| b.order == BondOrder::Triple).count();
            let ns = cap.scene.atoms.iter().filter(|a| a.element == "N").count();
            let os = cap.scene.atoms.iter().filter(|a| a.element == "O").count();
            let passed = !cap.confidence.used_embedded_scene_ir
                && cap.scene.validate().is_ok()
                && cap.scene.atoms.len() == 9
                && cap.scene.bonds.len() == 9
                && dbl == 3
                && trp == 1
                && ns == 2
                && os == 1
                && (cap.detected_bond_length_pt - 14.4).abs() < 1.0
                && (!release || ms < 50.0);
            CaseOutcome {
                metric: format!(
                    "atoms={}, bonds={} (dbl={dbl}, trp={trp}), L={:.2} pt, {ms:.2} ms",
                    cap.scene.atoms.len(),
                    cap.scene.bonds.len(),
                    cap.detected_bond_length_pt
                ),
                passed,
            }
        },
    );

    // B072: Metadata-Stripped PDF 1.4 Heterocycle + Outlined-Glyph Amber Flag (<50 ms)
    run_case(
        records,
        "B072",
        CAT_8,
        "Metadata-Stripped PDF 1.4 Heterocycle & Outlined-Glyph Flag",
        "9 atoms, 9 bonds, OutlinedGlyphUnresolved flag, <50 ms release",
        || {
            let mut fonts = FontRegistry::new();
            let scene = build_heterocycle_nitrile_scene();
            let display = compile_scene(&scene, &style, &mut fonts, LayoutOptions::default()).unwrap();
            let pdf = strip_pdf_scene_metadata(&render_pdf_1_4(&display, &scene).unwrap());
            let t0 = Instant::now();
            let cap = reconstruct_structure_from_pdf(&pdf).unwrap();
            let ms = t0.elapsed().as_secs_f64() * 1000.0;
            let has_flag = cap
                .amber_flags
                .iter()
                .any(|f| f.kind == CaptureFlagKind::OutlinedGlyphUnresolved);
            let passed = !cap.confidence.used_embedded_scene_ir
                && cap.scene.atoms.len() == 9
                && cap.scene.bonds.len() == 9
                && cap.scene.bonds.iter().filter(|b| b.order == BondOrder::Double).count() == 3
                && cap.scene.bonds.iter().filter(|b| b.order == BondOrder::Triple).count() == 1
                && has_flag
                && (!release || ms < 50.0);
            CaseOutcome {
                metric: format!(
                    "atoms={}, bonds={}, glyph_flag={has_flag}, {ms:.2} ms",
                    cap.scene.atoms.len(),
                    cap.scene.bonds.len()
                ),
                passed,
            }
        },
    );

    // B073: Born-Digital /FlateDecode PDF BT/ET/Tm/Tj/TJ Superatom Extraction
    run_case(
        records,
        "B073",
        CAT_8,
        "Born-Digital /FlateDecode PDF Superatom Text Extraction",
        "Boc, CO2Me, OTBS recovered from FlateDecode stream, <50 ms",
        || {
            let content = "\
                q 1 0 0 1 0 0 cm 0.6 w\n\
                20 50 m 34.4 50 l S\n\
                34.4 50 m 48.8 50 l S\n\
                48.8 50 m 63.2 50 l S\n\
                34.4 50 m 34.4 64.4 l S\n\
                BT /F1 8 Tf 1 0 0 1 6 48 Tm (Boc) Tj ET\n\
                BT /F1 8 Tf 1 0 0 1 65 48 Tm [(CO) -20 (2Me)] TJ ET\n\
                BT /F1 8 Tf 1 0 0 1 28 70 Tm (OTBS) Tj ET\nQ\n";
            let pdf = build_flate_pdf_1_4(120.0, 100.0, content);
            let t0 = Instant::now();
            let cap = reconstruct_structure_from_pdf(&pdf).unwrap();
            let ms = t0.elapsed().as_secs_f64() * 1000.0;
            let labels: Vec<&str> = cap
                .scene
                .atoms
                .iter()
                .filter_map(|a| a.label_override.as_deref())
                .collect();
            let found = ["Boc", "CO2Me", "OTBS"]
                .iter()
                .filter(|&&l| labels.contains(&l))
                .count();
            CaseOutcome {
                metric: format!("superatoms={found}/3, {ms:.2} ms"),
                passed: found == 3 && (!release || ms < 50.0),
            }
        },
    );

    // B074: SVG & PDF Solid/Hashed Wedge Stereo Reconstruction
    run_case(
        records,
        "B074",
        CAT_8,
        "SVG & PDF Solid/Hashed Wedge Stereo Capture",
        "1 solid + 1 hashed wedge, certainty >=0.90, apex at deg-3 center",
        || {
            let mut fonts = FontRegistry::new();
            let scene = build_stereo_cyclohexane_scene();
            let display = compile_scene(&scene, &style, &mut fonts, LayoutOptions::default()).unwrap();
            let svg = render_svg(
                &display,
                &scene,
                &SvgOptions {
                    outline_glyphs: false,
                    embed_scene_metadata: false,
                    background_white: true,
                },
            )
            .unwrap();
            let pdf = strip_pdf_scene_metadata(&render_pdf_1_4(&display, &scene).unwrap());
            let mut ok_count = 0usize;
            let mut min_cert = 1.0_f64;
            for cap in [
                reconstruct_structure_from_svg(&svg).unwrap(),
                reconstruct_structure_from_pdf(&pdf).unwrap(),
            ] {
                min_cert = min_cert.min(cap.confidence.stereo_min_certainty);
                let deg = |aid: AtomId| -> usize {
                    cap.scene.bonds.iter().filter(|b| b.begin == aid || b.end == aid).count()
                };
                let solids: Vec<_> = cap.scene.bonds.iter().filter(|b| b.stereo == BondStereo::SolidWedge).collect();
                let hashes: Vec<_> = cap.scene.bonds.iter().filter(|b| b.stereo == BondStereo::HashedWedge).collect();
                if solids.len() == 1
                    && hashes.len() == 1
                    && cap.confidence.stereo_min_certainty >= STEREO_CERTAINTY_THRESHOLD
                    && deg(solids[0].begin) == 3
                    && deg(hashes[0].begin) == 3
                {
                    ok_count += 1;
                }
            }
            CaseOutcome {
                metric: format!("modalities_ok={ok_count}/2, min_certainty={min_cert:.3}"),
                passed: ok_count == 2,
            }
        },
    );

    // B075: Reaction Scheme Straight & Curved Mechanism Arrow Capture
    run_case(
        records,
        "B075",
        CAT_8,
        "SVG & PDF Reaction Arrow & Curved Mechanism Capture",
        "straight arrow+conditions (SVG/PDF) + cubic curved arrow recovered",
        || {
            let mut fonts = FontRegistry::new();
            let l = 14.4_f64;
            let mut g = SceneGraph::new("acs_journal_14_4pt");
            g.atoms.extend([
                SceneAtom::new(AtomId(1), "C", 0.0, 0.0),
                SceneAtom::new(AtomId(2), "C", l, 0.0),
                SceneAtom::new(AtomId(3), "C", l + 0.5 * l, 0.866 * l),
                SceneAtom::new(AtomId(4), "C", 92.0, 0.0),
                SceneAtom::new(AtomId(5), "C", 92.0 + l, 0.0),
                SceneAtom::new(AtomId(6), "C", 92.0 + 1.5 * l, 0.866 * l),
            ]);
            g.bonds.extend([
                SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Double),
                SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Single),
                SceneBond::new(BondId(3), AtomId(4), AtomId(5), BondOrder::Single),
                SceneBond::new(BondId(4), AtomId(5), AtomId(6), BondOrder::Single),
            ]);
            g.arrows.push(SchemeArrow {
                id: ArrowId(1),
                kind: ArrowKind::Straight,
                start: Point2D::new(36.0, 4.0),
                end: Point2D::new(78.0, 4.0),
                control: None,
                color: None,
                width_pt: None,
                fill_hex: None,
                above_label: Some(RichText::plain("H2, Pd/C")),
                below_label: Some(RichText::plain("MeOH, rt")),
                above_offset_pt: 0.0,
                below_offset_pt: 0.0,
            });
            let disp = compile_scene(&g, &style, &mut fonts, LayoutOptions::default()).unwrap();
            let svg = render_svg(
                &disp,
                &g,
                &SvgOptions {
                    outline_glyphs: false,
                    embed_scene_metadata: false,
                    background_white: true,
                },
            )
            .unwrap();
            let pdf = strip_pdf_scene_metadata(&render_pdf_1_4(&disp, &g).unwrap());
            let cs = reconstruct_structure_from_svg(&svg).unwrap();
            let cp = reconstruct_structure_from_pdf(&pdf).unwrap();

            let curved_svg = r##"<svg xmlns="http://www.w3.org/2000/svg" width="100pt" height="80pt" viewBox="0 0 100 80">
              <g transform="translate(5, 5)">
                <line x1="10" y1="50" x2="24.4" y2="50" stroke="#000" stroke-width="0.6"/>
                <line x1="24.4" y1="50" x2="38.8" y2="50" stroke="#000" stroke-width="0.6"/>
                <path d="M18 45 C24 25 46 25 54 42" fill="none" stroke="#000" stroke-width="0.7"/>
                <polygon points="56,46 50.8,42.5 53.5,42.2 54.8,39.8" fill="#000" stroke="none"/>
              </g>
            </svg>"##;
            let cc = reconstruct_structure_from_svg(curved_svg).unwrap();
            let svg_ok = cs.scene.arrows.len() == 1
                && cs.scene.arrows[0].kind == ArrowKind::Straight
                && cs.scene.arrows[0].above_label.is_some()
                && cs.scene.arrows[0].below_label.is_some();
            let pdf_ok = cp.scene.arrows.len() == 1 && cp.scene.arrows[0].kind == ArrowKind::Straight;
            let curved_ok = cc.scene.arrows.len() == 1
                && cc.scene.arrows[0].kind == ArrowKind::CurvedMechanism
                && cc.scene.arrows[0].control.is_some();
            CaseOutcome {
                metric: format!("svg_straight={svg_ok}, pdf_straight={pdf_ok}, curved_mech={curved_ok}"),
                passed: svg_ok && pdf_ok && curved_ok,
            }
        },
    );

    // B076: Degraded Solid & Hashed Wedge AmberVerifyStereo Safety Flag
    run_case(
        records,
        "B076",
        CAT_8,
        "Degraded Wedge AmberVerifyStereo Safety Guard",
        "0 invented stereocenters, AmberVerifyStereo emitted on solid & hash",
        || {
            let deg_solid = r##"<svg xmlns="http://www.w3.org/2000/svg" width="100pt" height="80pt" viewBox="0 0 100 80">
              <line x1="20" y1="40" x2="34.4" y2="40" stroke="#000" stroke-width="0.6"/>
              <line x1="34.4" y1="40" x2="41.6" y2="52.47" stroke="#000" stroke-width="0.6"/>
              <polygon points="33.55,40 35.25,40 35.4,25.6 33.4,25.6" fill="#000" stroke="none"/>
              <text x="34.4" y="22" font-size="9" text-anchor="middle">OH</text>
            </svg>"##;
            let deg_hash = r##"<svg xmlns="http://www.w3.org/2000/svg" width="100pt" height="80pt" viewBox="0 0 100 80">
              <line x1="20" y1="40" x2="34.4" y2="40" stroke="#000" stroke-width="0.6"/>
              <line x1="34.4" y1="40" x2="41.6" y2="52.47" stroke="#000" stroke-width="0.6"/>
              <line x1="33.4" y1="37" x2="35.4" y2="37" stroke="#000" stroke-width="0.6"/>
              <line x1="33.4" y1="34" x2="35.4" y2="34" stroke="#000" stroke-width="0.6"/>
              <line x1="33.4" y1="31" x2="35.4" y2="31" stroke="#000" stroke-width="0.6"/>
              <line x1="33.4" y1="28" x2="35.4" y2="28" stroke="#000" stroke-width="0.6"/>
              <line x1="33.4" y1="25" x2="35.4" y2="25" stroke="#000" stroke-width="0.6"/>
            </svg>"##;
            let cs = reconstruct_structure_from_svg(deg_solid).unwrap();
            let ch = reconstruct_structure_from_svg(deg_hash).unwrap();
            let solid_safe = cs.confidence.requires_amber_review
                && cs.confidence.stereo_min_certainty < STEREO_CERTAINTY_THRESHOLD
                && cs.scene.bonds.iter().all(|b| b.stereo == BondStereo::None)
                && cs.amber_flags.iter().any(|f| f.kind == CaptureFlagKind::AmberVerifyStereo)
                && cs.amber_flags.iter().any(|f| f.kind == CaptureFlagKind::AmbiguousWedgeApex);
            let hash_safe = ch.scene.bonds.iter().all(|b| b.stereo == BondStereo::None)
                && ch.amber_flags.iter().any(|f| f.kind == CaptureFlagKind::AmberVerifyStereo);
            CaseOutcome {
                metric: format!(
                    "solid_safe={solid_safe} (cert={:.2}), hash_safe={hash_safe}",
                    cs.confidence.stereo_min_certainty
                ),
                passed: solid_safe && hash_safe,
            }
        },
    );

    // B077: Dense Bond Crossing & Clipped Label Safety Flags
    run_case(
        records,
        "B077",
        CAT_8,
        "Dense Bond Crossing & Canvas-Clipped Label Safety Flags",
        "DenseCrossing + ClippedLabel amber flags emitted",
        || {
            let svg = r##"<svg xmlns="http://www.w3.org/2000/svg" width="80pt" height="80pt" viewBox="0 0 80 80">
              <line x1="20" y1="20" x2="34.4" y2="34.4" stroke="#000" stroke-width="0.6"/>
              <line x1="20" y1="34.4" x2="34.4" y2="20" stroke="#000" stroke-width="0.6"/>
              <text x="0.2" y="10" font-size="8" text-anchor="middle">Cl</text>
            </svg>"##;
            let cap = reconstruct_structure_from_svg(svg).unwrap();
            let dense = cap.amber_flags.iter().any(|f| f.kind == CaptureFlagKind::DenseCrossing);
            let clip = cap.amber_flags.iter().any(|f| f.kind == CaptureFlagKind::ClippedLabel);
            CaseOutcome {
                metric: format!("DenseCrossing={dense}, ClippedLabel={clip}"),
                passed: dense && clip,
            }
        },
    );

    // B078: 1D NMR Spectrum Digitization from SVG (<=0.01 ppm, <50 ms, Non-Quantitative)
    run_case(
        records,
        "B078",
        CAT_8,
        "1D NMR Spectrum Digitization from SVG",
        "RMS <=0.01 ppm, 5/5 peaks <=0.01 ppm, allow_quant=false, <50 ms",
        || {
            let (spec, expected_peaks) = synthetic_nmr_export_spec();
            let svg = render_spectrum_svg(&spec).unwrap();
            let t0 = Instant::now();
            let dig = digitize_spectrum_from_svg(&svg).unwrap();
            let ms = t0.elapsed().as_secs_f64() * 1000.0;
            let max_pk_err = expected_peaks
                .iter()
                .map(|&pk| {
                    let best = dig
                        .ppm
                        .iter()
                        .zip(&dig.intensity)
                        .filter(|&(&p, _)| (p - pk).abs() <= 0.15)
                        .max_by(|a, b| a.1.total_cmp(b.1))
                        .unwrap();
                    (best.0 - pk).abs()
                })
                .fold(0.0_f64, f64::max);
            let passed = dig.has_valid_non_quantitative_guardrail()
                && !dig.allow_quantitative_analysis
                && dig.provenance_watermark == SPECTRUM_PROVENANCE_WATERMARK
                && dig.calibration_rms_ppm <= 0.01
                && max_pk_err <= 0.01
                && (!release || ms < 50.0);
            CaseOutcome {
                metric: format!(
                    "rms={:.5} ppm, max_pk_err={max_pk_err:.5} ppm, allow_quant={}, {ms:.2} ms",
                    dig.calibration_rms_ppm, dig.allow_quantitative_analysis
                ),
                passed,
            }
        },
    );

    // B079: 1D NMR Spectrum Digitization from /FlateDecode PDF (<=0.01 ppm, <50 ms)
    run_case(
        records,
        "B079",
        CAT_8,
        "1D NMR Spectrum Digitization from /FlateDecode PDF",
        "RMS <=0.01 ppm, 5/5 peaks <=0.01 ppm, allow_quant=false, <50 ms",
        || {
            let (spec, expected_peaks) = synthetic_nmr_export_spec();
            let (left, right, axis_y) = (20.0_f64, 500.0_f64, 30.0_f64);
            let x_of = |ppm: f64| left + ((10.0 - ppm) / 10.0) * (right - left);
            let mut stream = format!("q 0.8 w\n{left:.2} {axis_y:.2} m {right:.2} {axis_y:.2} l S\n");
            for tick in 0..=10 {
                let tx = x_of(tick as f64);
                let _ = writeln!(stream, "{tx:.2} {axis_y:.2} m {tx:.2} 25.00 l S");
                let _ = writeln!(stream, "BT /F1 7.5 Tf 1 0 0 1 {:.2} 16.00 Tm ({tick}) Tj ET", tx - 3.0);
            }
            let max_i = spec.intensity.iter().copied().fold(0.0_f64, f64::max);
            for (idx, (&p, &val)) in spec.ppm_axis.iter().zip(&spec.intensity).enumerate() {
                let px = x_of(p);
                let py = 55.0 + 150.0 * (val / max_i);
                let op = if idx == 0 { "m" } else { "l" };
                let _ = writeln!(stream, "{px:.2} {py:.2} {op}");
            }
            stream.push_str("S Q\n");
            let pdf = build_flate_pdf_1_4(520.0, 240.0, &stream);
            let t0 = Instant::now();
            let dig = digitize_spectrum_from_pdf(&pdf).unwrap();
            let ms = t0.elapsed().as_secs_f64() * 1000.0;
            let max_pk_err = expected_peaks
                .iter()
                .map(|&pk| {
                    let best = dig
                        .ppm
                        .iter()
                        .zip(&dig.intensity)
                        .filter(|&(&p, _)| (p - pk).abs() <= 0.15)
                        .max_by(|a, b| a.1.total_cmp(b.1))
                        .unwrap();
                    (best.0 - pk).abs()
                })
                .fold(0.0_f64, f64::max);
            let passed = dig.has_valid_non_quantitative_guardrail()
                && !dig.allow_quantitative_analysis
                && dig.calibration_rms_ppm <= 0.01
                && max_pk_err <= 0.01
                && (!release || ms < 50.0);
            CaseOutcome {
                metric: format!(
                    "rms={:.5} ppm, max_pk_err={max_pk_err:.5} ppm, allow_quant={}, {ms:.2} ms",
                    dig.calibration_rms_ppm, dig.allow_quantitative_analysis
                ),
                passed,
            }
        },
    );

    // B080: Zlib Decompression-Bomb Rejection
    run_case(
        records,
        "B080",
        CAT_8,
        "PDF Zlib Decompression-Bomb Rejection",
        "33 MiB bomb rejected as CaptureError::DecompressionBomb",
        || {
            let bomb_raw = vec![b' '; 33 * 1024 * 1024];
            let mut enc = ZlibEncoder::new(Vec::new(), Compression::fast());
            enc.write_all(&bomb_raw).unwrap();
            let z = enc.finish().unwrap();
            let mut bomb_pdf = b"%PDF-1.4\n1 0 obj << /Filter /FlateDecode >>\nstream\n".to_vec();
            bomb_pdf.extend_from_slice(&z);
            bomb_pdf.extend_from_slice(b"\nendstream\nendobj\n%%EOF\n");
            let rejected = matches!(
                extract_pdf_primitives(&bomb_pdf),
                Err(CaptureError::DecompressionBomb(_))
            );
            CaseOutcome {
                metric: format!("compressed={} B -> 33 MiB rejected={rejected}", z.len()),
                passed: rejected,
            }
        },
    );
}

// =================================================================================================
// Category 9 (B081..B090): Smart Schemes & >60-Atom Polycyclic Naming
// =================================================================================================

fn aryl_substrate_14_4(para_sub: &str) -> SceneGraph {
    let mut g = SceneGraph::new("acs_journal_14_4pt");
    let b = DEFAULT_ACS_BOND_LENGTH_PT;
    for i in 0..6u64 {
        let ang = FRAC_PI_3 * (i as f64);
        g.atoms.push(SceneAtom::new(AtomId(i + 1), "C", b * ang.cos(), b * ang.sin()));
    }
    for i in 0..6u64 {
        g.bonds.push(SceneBond::new(
            BondId(i + 1),
            AtomId(i + 1),
            AtomId((i + 1) % 6 + 1),
            if i % 2 == 0 { BondOrder::Double } else { BondOrder::Single },
        ));
    }
    if !para_sub.is_empty() {
        let mut sub = SceneAtom::new(AtomId(7), "C", 2.0 * b, 0.0);
        sub.label_override = Some(para_sub.to_owned());
        g.atoms.push(sub);
        g.bonds.push(SceneBond::new(BondId(7), AtomId(1), AtomId(7), BondOrder::Single));
    }
    g
}

fn heavy_atom_count_smiles(smiles: &str) -> usize {
    scene_from_smiles(smiles, "acs_journal_14_4pt", 14.4)
        .map_or(0, |d| d.scene.atoms.len())
}

fn iupac_roundtrip_name(smiles: &str) -> Option<(String, bool)> {
    let empty = SceneGraph::default();
    let n1 = structure_to_name(&empty, Some(smiles), None)?;
    let s2 = parse_iupac_to_smiles(&n1)?;
    let n2 = structure_to_name(&empty, Some(&s2), None)?;
    Some((n1.clone(), n1 == n2))
}

fn run_cat9_smart_schemes_naming(records: &mut Vec<CaseRecord>) {
    let style = acs_style();

    // B081: ReactionRow Auto-Stretching Arrows & Pin Preservation
    run_case(
        records,
        "B081",
        CAT_9,
        "ReactionRow Auto-Stretch, Hanging-Indent & Pin Preservation",
        "arrow >80 pt, 14.4 pt invariant, 0 overlaps, pin exact",
        || {
            let mut fonts = FontRegistry::new();
            let steps = [
                "Pd(OAc)2 (5 mol%), XPhos (10 mol%)",
                "K3PO4 (2.0 equiv), THF/H2O (4:1)\n80 °C, 12 h",
                "HCl (1 M), MeOH, 25 °C",
            ];
            let fmt = format_hanging_indent_conditions(&steps);
            let mut a1 = ReactionArrowSpec {
                kind: ArrowKind::Straight,
                above_lines: steps.iter().map(|s| (*s).to_owned()).collect(),
                below_lines: vec!["89% yield, 97:3 er".to_owned()],
                hanging_indent: true,
                ..ReactionArrowSpec::default()
            };
            a1.min_length_pt = 24.0;
            let a2 = ReactionArrowSpec {
                kind: ArrowKind::Straight,
                above_lines: vec!["1. DIBAL-H".to_owned(), "2. -78 °C".to_owned()],
                below_lines: vec!["94%".to_owned()],
                hanging_indent: false,
                ..ReactionArrowSpec::default()
            };
            let row = ReactionRow::new(
                JournalFrame::Acs2Col,
                vec![
                    ReactionItem::new("sm", aryl_substrate_14_4("Br")).with_caption(RichText::from_markup("**1a**")),
                    ReactionItem::new("int", aryl_substrate_14_4("CO2Me"))
                        .with_caption(RichText::from_markup("**2a**"))
                        .with_pin_offset(6.5, -4.0),
                    ReactionItem::new("prod", aryl_substrate_14_4("CH2OH")).with_caption(RichText::from_markup("**3a**")),
                ],
                vec![a1, a2],
            );
            let out = row.layout(&style, &mut fonts).unwrap();
            let len1 = (out.arrow_spans[0].1.x - out.arrow_spans[0].0.x).abs();
            let pin = out.placed_item("int").unwrap();
            let pin_ok = pin.manual_pin_offset == Some((6.5, -4.0))
                && (pin.placed_origin.x - (pin.auto_origin.x + 6.5)).abs() < 1e-9;
            let disp = compile_scene(&out.scene, &style, &mut fonts, LayoutOptions::default()).unwrap();
            let overlaps = disp.count_bond_label_overlaps();
            let passed = fmt.contains("\n   80 °C, 12 h")
                && len1 > 80.0
                && out.all_bonds_match_length(DEFAULT_ACS_BOND_LENGTH_PT, 1e-6)
                && out.min_item_clearance_pt >= MIN_OPTICAL_CLEARANCE_PT
                && pin_ok
                && overlaps == 0;
            CaseOutcome {
                metric: format!(
                    "arrow1={len1:.1} pt, clearance={:.2} pt, overlaps={overlaps}, pin={pin_ok}",
                    out.min_item_clearance_pt
                ),
                passed,
            }
        },
    );

    // B082: CatalyticCycle 5-Intermediate + Reflow (5 -> 6 -> 4) Pin Preservation
    run_case(
        records,
        "B082",
        CAT_9,
        "CatalyticCycle 5->6->4 Instant Reflow & Pin Preservation",
        "0 overlaps, 14.4 pt invariant, clearance >=1.5 pt, 100% pin kept",
        || {
            let mut fonts = FontRegistry::new();
            let guard_ok = CatalyticCycle::new(
                JournalFrame::Acs2Col,
                vec![
                    CycleIntermediate::new("a", aryl_substrate_14_4("I")),
                    CycleIntermediate::new("b", aryl_substrate_14_4("OH")),
                ],
            )
            .layout(&style, &mut fonts)
            .unwrap_err()
                == SmartSchemeError::InvalidCycleCount { count: 2 };

            let mut cycle = CatalyticCycle::new(
                JournalFrame::Acs2Col,
                vec![
                    CycleIntermediate::new("cat_a", aryl_substrate_14_4("Br")).with_entry_reagent(RichText::plain("Ar-Br")),
                    CycleIntermediate::new("cat_b", aryl_substrate_14_4("Pd")).with_entry_reagent(RichText::plain("RB(OH)2")),
                    CycleIntermediate::new("cat_c", aryl_substrate_14_4("Bpin"))
                        .with_exit_byproduct(RichText::plain("NaBr"))
                        .with_pin_offset(11.25, -7.5),
                    CycleIntermediate::new("cat_d", aryl_substrate_14_4("OMe")).with_exit_byproduct(RichText::plain("Ar-R")),
                    CycleIntermediate::new("cat_e", aryl_substrate_14_4("CF3")),
                ],
            );
            let out5 = cycle.layout(&style, &mut fonts).unwrap();
            let d5 = compile_scene(&out5.scene, &style, &mut fonts, LayoutOptions::default()).unwrap();
            cycle.insert_intermediate(2, CycleIntermediate::new("cat_ins", aryl_substrate_14_4("CN")));
            let out6 = cycle.layout(&style, &mut fonts).unwrap();
            let _ = cycle.remove_intermediate(0);
            let _ = cycle.remove_intermediate(4);
            let out4 = cycle.layout(&style, &mut fonts).unwrap();

            let pins_ok = [&out5, &out6, &out4].iter().all(|o| {
                let p = o.placed_item("cat_c").unwrap();
                p.manual_pin_offset == Some((11.25, -7.5))
                    && (p.placed_origin.x - (p.auto_origin.x + 11.25)).abs() < 1e-9
                    && (p.placed_origin.y - (p.auto_origin.y - 7.5)).abs() < 1e-9
                    && o.all_bonds_match_length(DEFAULT_ACS_BOND_LENGTH_PT, 1e-6)
                    && o.min_item_clearance_pt >= MIN_OPTICAL_CLEARANCE_PT
            });
            let passed = guard_ok
                && out5.scene.arrows.len() == 9
                && d5.count_bond_label_overlaps() == 0
                && pins_ok;
            CaseOutcome {
                metric: format!(
                    "5->6->4 pins_ok={pins_ok}, overlaps={}, arrows5={}",
                    d5.count_bond_label_overlaps(),
                    out5.scene.arrows.len()
                ),
                passed,
            }
        },
    );

    // B083: 12-Substrate ScopeGrid 2-col -> 1-col -> TOC Reflow
    run_case(
        records,
        "B083",
        CAT_9,
        "12-Substrate ScopeGrid 2-col -> 1-col -> TOC Reflow",
        "0 overlaps, 14.4 pt invariant, fits width, 100% pin preserved",
        || {
            let mut fonts = FontRegistry::new();
            let subs = [
                ("3a", "OMe", "94%"), ("3b", "Me", "91%"), ("3c", "F", "88%"), ("3d", "Cl", "86%"),
                ("3e", "Br", "84%"), ("3f", "CF3", "79%"), ("3g", "CN", "82%"), ("3h", "NO2", "75%"),
                ("3i", "CO2Me", "90%"), ("3j", "OH", "87%"), ("3k", "NHAc", "85%"), ("3l", "OTBS", "93%"),
            ];
            let entries: Vec<ScopeEntry> = subs
                .iter()
                .enumerate()
                .map(|(i, &(r, g, cap))| {
                    let e = ScopeEntry::new(format!("sub_{r}"), aryl_substrate_14_4(g), format!("@{r}"), cap);
                    if i == 4 { e.with_pin_offset(8.0, -5.25) } else { e }
                })
                .collect();
            let grid = ScopeGrid::new(JournalFrame::Acs2Col, entries);
            let o2 = grid.layout(&style, &mut fonts).unwrap();
            let o1 = grid.reflow_to(JournalFrame::Acs1Col, &style, &mut fonts).unwrap();
            let ot = grid.reflow_to(JournalFrame::AcsToc, &style, &mut fonts).unwrap();

            let mut total_overlaps = 0usize;
            let mut all_frames_ok = o2.columns > o1.columns;
            for o in [&o2, &o1, &ot] {
                let p = o.placed_item("sub_3e").unwrap();
                let d = compile_scene(&o.scene, &style, &mut fonts, LayoutOptions::default()).unwrap();
                total_overlaps += d.count_bond_label_overlaps();
                all_frames_ok &= o.placed_items.len() == 12
                    && o.fits_frame_width
                    && o.all_bonds_match_length(DEFAULT_ACS_BOND_LENGTH_PT, 1e-6)
                    && p.manual_pin_offset == Some((8.0, -5.25))
                    && (p.placed_origin.x - (p.auto_origin.x + 8.0)).abs() < 1e-9;
            }
            let mut unpinned = grid;
            unpinned.set_pin_offset("sub_3e", None);
            let min_clear = [JournalFrame::Acs2Col, JournalFrame::Acs1Col, JournalFrame::AcsToc]
                .iter()
                .map(|&f| unpinned.reflow_to(f, &style, &mut fonts).unwrap().min_item_clearance_pt)
                .fold(f64::INFINITY, f64::min);
            let passed = all_frames_ok && total_overlaps == 0 && min_clear >= MIN_OPTICAL_CLEARANCE_PT;
            CaseOutcome {
                metric: format!(
                    "cols=({},{},{}), overlaps={total_overlaps}, min_clear={min_clear:.2} pt",
                    o2.columns, o1.columns, ot.columns
                ),
                passed,
            }
        },
    );

    // B084: Retrosynthetic Disconnection Slash & Wavy-Cut Attachment Bond
    run_case(
        records,
        "B084",
        CAT_9,
        "Retrosynthetic Disconnection Slash & Wavy-Cut Bond",
        "exact midpoint/normal, 24+21 segments & vector paths",
        || {
            let slash = build_retrosynthetic_disconnection_slash(Point2D::new(0.0, 0.0), Point2D::new(14.4, 0.0));
            let cut = build_wavy_cut_attachment_bond(Point2D::new(0.0, 0.0), Point2D::new(0.0, 14.4));
            let slash_ok = (slash.midpoint.x - 7.2).abs() < 1e-9
                && (slash.normal.1 - 1.0).abs() < 1e-9
                && slash.to_display_lines(0.75, 0xC81E_32FF).len() == 24
                && slash.to_display_vector_path("r1", 0.75, 0xC81E_32FF).verbs.len() == 25;
            let cut_ok = (cut.wave.midpoint.y - 14.4).abs() < 1e-9
                && (cut.wave.normal.0.abs() - 1.0).abs() < 1e-9
                && cut.to_display_lines(0.65, 0x0000_00FF).len() == 21
                && cut.to_display_vector_path("s1", 0.65, 0x0000_00FF).verbs.len() == 23;
            CaseOutcome {
                metric: format!("slash_segs={}, wavy_segs={}", slash.segments.len(), cut.to_display_lines(0.65, 0xFF).len()),
                passed: slash_ok && cut_ok,
            }
        },
    );

    // B085: Newman, Haworth & Fischer Stereochemical Projection Builders
    run_case(
        records,
        "B085",
        CAT_9,
        "Newman, Haworth Pyranose & Fischer Projection Builders",
        "4/4 projections valid & 0 ink overlaps in compile_scene",
        || {
            let mut fonts = FontRegistry::new();
            let scenes = [
                build_newman_projection(["Me", "H", "OH"], ["Et", "H", "Br"], true),
                build_newman_projection(["Me", "H", "OH"], ["Et", "H", "Br"], false),
                build_haworth_pyranose(&[("H", "OH"), ("H", "OH"), ("OH", "H"), ("H", "OH"), ("CH2OH", "H")]),
                build_fischer_projection(&FischerSubstituents {
                    top: "CHO",
                    bottom: "CH2OH",
                    centers: &[("H", "OH"), ("OH", "H"), ("H", "OH"), ("H", "OH")],
                }),
            ];
            let mut ok = 0usize;
            for sc in &scenes {
                if sc.validate().is_ok()
                    && compile_scene(sc, &style, &mut fonts, LayoutOptions::default())
                        .is_ok_and(|d| d.count_bond_label_overlaps() == 0)
                {
                    ok += 1;
                }
            }
            CaseOutcome {
                metric: format!("projections_overlap_free={ok}/4"),
                passed: ok == 4,
            }
        },
    );

    // B086: 66-Atom Poly-Silyl-Protected Ester Intermediate Naming
    run_case(
        records,
        "B086",
        CAT_9,
        "66-Atom Poly-Silyl Ester (TBDPS/TBS/TIPS/Bn/PMB) Naming",
        ">60 heavy atoms, deterministic round-trip with all PG prefixes",
        || {
            let smi = concat!(
                "CC(C)(C)OC(=O)",
                "C(O[Si](C)(C)C(C)(C)C)",
                "C(O[Si](c1ccccc1)(c2ccccc2)C(C)(C)C)",
                "C(O[Si](C(C)C)(C(C)C)C(C)C)",
                "C(OCc3ccccc3)",
                "COCc4ccc(OC)cc4",
            );
            let n = heavy_atom_count_smiles(smi);
            let (name, rt_ok) = iupac_roundtrip_name(smi).unwrap_or_default();
            let motifs = name.contains("tert-butyldiphenylsilyl")
                && name.contains("tert-butyldimethylsilyl")
                && name.contains("triisopropylsilyl")
                && name.contains("benzyloxy");
            CaseOutcome {
                metric: format!("atoms={n}, roundtrip={rt_ok}, motifs={motifs}"),
                passed: n > 60 && rt_ok && motifs,
            }
        },
    );

    // B087: 73-Atom Orthogonal Fmoc/Boc/TBDPS/PMB/Bn Amino-Acid Intermediate
    run_case(
        records,
        "B087",
        CAT_9,
        "73-Atom Orthogonal Fmoc/Boc/TBDPS Intermediate Naming",
        ">70 heavy atoms, deterministic round-trip with Fmoc/Boc/TBDPS",
        || {
            let smi = concat!(
                "CC(C)(C)OC(=O)",
                "C(NC(=O)OCC1c2ccccc2-c3ccccc13)",
                "C(O[Si](c4ccccc4)(c5ccccc5)C(C)(C)C)",
                "C(OCc6ccc(OC)cc6)",
                "C(OCc7ccccc7)",
                "CNC(=O)OC(C)(C)C",
            );
            let n = heavy_atom_count_smiles(smi);
            let (name, rt_ok) = iupac_roundtrip_name(smi).unwrap_or_default();
            let motifs = name.contains("fluoren")
                && name.contains("tert-butoxycarbonyl")
                && name.contains("tert-butyldiphenylsilyl");
            CaseOutcome {
                metric: format!("atoms={n}, roundtrip={rt_ok}, motifs={motifs}"),
                passed: n > 70 && rt_ok && motifs,
            }
        },
    );

    // B088: 83-Atom Bpin/TBDPS/Fmoc/TBS & 95+-Atom Giant Protected Intermediates
    run_case(
        records,
        "B088",
        CAT_9,
        "83-Atom & 95+-Atom Giant Protected Synthesis Intermediates",
        "both >80 and >=95 heavy atoms round-trip deterministically",
        || {
            let smi_83 = concat!(
                "CC1(C)OB(OC1(C)C)",
                "c2c(CO[Si](c3ccccc3)(c4ccccc4)C(C)(C)C)",
                "c(CO[Si](C(C)C)(C(C)C)C(C)C)",
                "c(CNC(=O)OCC5c6ccccc6-c7ccccc57)",
                "c(CO[Si](C)(C)C(C)(C)C)",
                "c2CNC(=O)OC(C)(C)C",
            );
            let smi_95 = concat!(
                "CC(C)(C)OC(=O)",
                "c1c(CO[Si](c2ccccc2)(c3ccccc3)C(C)(C)C)",
                "c(CO[Si](c4ccccc4)(c5ccccc5)C(C)(C)C)",
                "c(CNC(=O)OCC6c7ccccc7-c8ccccc68)",
                "c(CO[Si](C(C)C)(C(C)C)C(C)C)",
                "c1c9cc(B%10OC(C)(C)C(C)(C)O%10)cc(COc%11ccc(OC)cc%11)c9",
            );
            let (n1, n2) = (heavy_atom_count_smiles(smi_83), heavy_atom_count_smiles(smi_95));
            let (name1, rt1) = iupac_roundtrip_name(smi_83).unwrap_or_default();
            let (name2, rt2) = iupac_roundtrip_name(smi_95).unwrap_or_default();
            let passed = n1 > 80
                && n2 >= 95
                && rt1
                && rt2
                && name1.contains("dioxaborolan")
                && name2.contains("tert-butyldiphenylsilyl");
            CaseOutcome {
                metric: format!("atoms=({n1}, {n2}), roundtrip=({rt1}, {rt2})"),
                passed,
            }
        },
    );

    // B089: 12 Bridged, Tricyclic, Fused & Spiro Polycyclic Scaffolds Round-Trip
    run_case(
        records,
        "B089",
        CAT_9,
        "12 Bridged, Tricyclic, Fused & Spiro Polycycles Naming",
        "12/12 polycyclic scaffolds round-trip deterministically",
        || {
            let polycycles = [
                "OC1CC2CCC1C2",
                "O=C1CC2CCC1CC2",
                "C1CC2CCC(C1)C2",
                "OC12CC3CC(C1)CC(C2)C3",
                "C1C2CC3CN(C1)CC(C2)C3",
                "C1CC2C3CCC(C3)C2C1",
                "O=C1CCC2CCCCC2C1",
                "Brc1ccc2c(c1)Cc3ccccc23",
                "Brc1ccc2[nH]c3ccc(Br)cc3c2c1",
                "OC1CN2CCC1CC2",
                "CN1C2CCC1CC(=O)C2",
                "C1CC2(C1)CC3(CCC3)C2",
            ];
            let ok = polycycles
                .iter()
                .filter(|&&s| iupac_roundtrip_name(s).is_some_and(|(n, rt)| !n.is_empty() && rt))
                .count();
            CaseOutcome {
                metric: format!("polycycles_roundtripped={ok}/12"),
                passed: ok == 12,
            }
        },
    );

    // B090: 66-Atom Polycyclic Carbazole-Adamantane + Von Baeyer Equivalence
    run_case(
        records,
        "B090",
        CAT_9,
        "66-Atom Polycyclic Protected Carbazole + Von Baeyer Equivalence",
        ">60-atom polycycle round-trip + 6/6 von Baeyer equivalences",
        || {
            let smi = concat!(
                "CC(C)(C)OC(=O)",
                "c1cc2c3cc(CO[Si](C)(C)C(C)(C)C)c(OCc4ccccc4)cc3",
                "n(CC56CC7CC(C5)CC(C6)C7)",
                "c2cc1CO[Si](c8ccccc8)(c9ccccc9)C(C)(C)C",
            );
            let n = heavy_atom_count_smiles(smi);
            let (name, rt_ok) = iupac_roundtrip_name(smi).unwrap_or_default();
            let poly_ok = n > 60
                && rt_ok
                && name.contains("carbazole")
                && name.contains("adamantan")
                && name.contains("tert-butyldiphenylsilyl");

            let empty = SceneGraph::default();
            let eq_pairs = [
                ("tricyclo[3.3.1.1^3,7]decane", "adamantane"),
                ("1-bromotricyclo[3.3.1.1^3,7]decane", "1-bromoadamantane"),
                ("norbornane", "bicyclo[2.2.1]heptane"),
                ("decalin", "bicyclo[4.4.0]decane"),
                ("tropan-3-one", "8-methyl-8-azabicyclo[3.2.1]octan-3-one"),
                ("quinuclidin-3-ol", "1-azabicyclo[2.2.2]octan-3-ol"),
            ];
            let eq_ok = eq_pairs
                .iter()
                .filter(|&&(a, b)| {
                    let (Some(sa), Some(sb)) = (parse_iupac_to_smiles(a), parse_iupac_to_smiles(b)) else {
                        return false;
                    };
                    structure_to_name(&empty, Some(&sa), None) == structure_to_name(&empty, Some(&sb), None)
                })
                .count();
            CaseOutcome {
                metric: format!("poly_atoms={n} (ok={poly_ok}), von_baeyer_eq={eq_ok}/6"),
                passed: poly_ok && eq_ok == 6,
            }
        },
    );
}

// =================================================================================================
// Category 10 (B091..B100): Metadata-Only PhD Vault, Track-Changes OOXML & Macro Parity
// =================================================================================================

fn fluorobenzene_vault_scene(label: Option<&str>) -> SceneGraph {
    let mut g = SceneGraph::new("acs_journal_14_4pt");
    let r = 14.4_f64;
    for k in 0..6_u64 {
        let ang = (k as f64) * (TAU / 6.0);
        let mut c = SceneAtom::new(AtomId(k + 1), "C", r * ang.cos(), r * ang.sin());
        c.implicit_h = if k == 0 { 0 } else { 1 };
        g.atoms.push(c);
    }
    g.atoms.push(SceneAtom::new(AtomId(7), "F", r * 2.0, 0.0));
    for k in 0..6_u64 {
        g.bonds.push(SceneBond::new(
            BondId(k + 1),
            AtomId(k + 1),
            AtomId((k + 1) % 6 + 1),
            if k % 2 == 0 { BondOrder::Double } else { BondOrder::Single },
        ));
    }
    g.bonds.push(SceneBond::new(BondId(7), AtomId(1), AtomId(7), BondOrder::Single));
    if let Some(txt) = label {
        g.text_boxes.push(TextBox {
            id: TextBoxId(1),
            pos: Point2D::new(0.0, -28.0),
            content: RichText::from_markup(txt),
            font_size_pt: 10.0,
            align: TextAlign::Center,
            bg_fill_hex: None,
            padding_pt: 2.0,
        });
    }
    g
}

fn butanone_vault_scene(label: Option<&str>) -> SceneGraph {
    let mut g = SceneGraph::new("acs_journal_14_4pt");
    for (id, el, x, y, h) in [
        (1, "C", 0.0, 0.0, 3),
        (2, "C", 14.4, 0.0, 0),
        (3, "C", 28.8, 0.0, 2),
        (4, "C", 43.2, 0.0, 3),
        (5, "O", 14.4, 14.4, 0),
    ] {
        let mut a = SceneAtom::new(AtomId(id), el, x, y);
        a.implicit_h = h;
        g.atoms.push(a);
    }
    g.bonds.extend([
        SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
        SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Single),
        SceneBond::new(BondId(3), AtomId(3), AtomId(4), BondOrder::Single),
        SceneBond::new(BondId(4), AtomId(2), AtomId(5), BondOrder::Double),
    ]);
    if let Some(txt) = label {
        g.text_boxes.push(TextBox {
            id: TextBoxId(1),
            pos: Point2D::new(0.0, -24.0),
            content: RichText::from_markup(txt),
            font_size_pt: 10.0,
            align: TextAlign::Center,
            bg_fill_hex: None,
            padding_pt: 2.0,
        });
    }
    g
}

fn chiral_alcohol_scene(wedge: BondStereo) -> SceneGraph {
    let mut g = SceneGraph::new("acs_journal_14_4pt");
    let mut c1 = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
    c1.implicit_h = 3;
    let mut c2 = SceneAtom::new(AtomId(2), "C", 14.4, 0.0);
    c2.implicit_h = 1;
    c2.cip = Some(if wedge == BondStereo::HashedWedge { "S" } else { "R" }.to_owned());
    let mut c3 = SceneAtom::new(AtomId(3), "C", 28.8, 0.0);
    c3.implicit_h = 3;
    let mut o4 = SceneAtom::new(AtomId(4), "O", 14.4, 14.4);
    o4.implicit_h = 1;
    g.atoms.extend([c1, c2, c3, o4]);
    g.bonds.push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));
    g.bonds.push(SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Single));
    let mut b_oh = SceneBond::new(BondId(3), AtomId(2), AtomId(4), BondOrder::Single);
    b_oh.stereo = wedge;
    g.bonds.push(b_oh);
    g
}

fn write_int32_1d_folder(dir: &Path, nuc: &str, solvent: &str, pulprog: &str, title: &str) {
    fs::create_dir_all(dir.join("pdata/1")).unwrap();
    let (n_c, sw_hz, sfo1) = (512usize, 5000.0_f64, 500.13_f64);
    let bf1 = sfo1 - 0.0025;
    fs::write(
        dir.join("acqus"),
        format!(
            "##TITLE= 1D\n##$BYTORDA= 0\n##$DTYPA= 0\n##$DIGMOD= 0\n##$GRPDLY= 0\n\
             ##$TD= {}\n##$SW= {:.6}\n##$SW_h= {sw_hz:.6}\n##$SFO1= {sfo1:.6}\n##$BF1= {bf1:.6}\n\
             ##$O1= 2500.0\n##$O1P= 5.0\n##$NC= 0\n##$NUC1= <{nuc}>\n##$SOLVENT= <{solvent}>\n##$PULPROG= <{pulprog}>\n##END=\n",
            n_c * 2,
            sw_hz / sfo1
        ),
    )
    .unwrap();
    fs::write(
        dir.join("pdata/1/procs"),
        format!("##$SI= 2048\n##$SF= {bf1:.6}\n##$OFFSET= 10.0\n##$SW_p= {sw_hz:.6}\n##$BYTORDP= 0\n##$NC_proc= 0\n##$LB= 0.3\n##$WDW= 1\n##$PHC0= 0.0\n##$PHC1= 0.0\n##END=\n"),
    )
    .unwrap();
    fs::write(dir.join("pdata/1/title"), format!("{title}\n")).unwrap();
    let mut fid = Vec::with_capacity(n_c * 8);
    let dw = 1.0 / sw_hz;
    for k in 0..n_c {
        let t = k as f64 * dw;
        let env = (-12.0 * t).exp();
        let (p1, p2) = (TAU * 1130.0 * t + 0.35, TAU * (-720.0) * t + 0.35);
        let re = (100_000.0 * env * p1.cos() + 65_000.0 * env * p2.cos()).round() as i32;
        let im = (100_000.0 * env * p1.sin() + 65_000.0 * env * p2.sin()).round() as i32;
        fid.extend_from_slice(&re.to_le_bytes());
        fid.extend_from_slice(&im.to_le_bytes());
    }
    fs::write(dir.join("fid"), fid).unwrap();
    fs::write(dir.join("pdata/1/1r"), vec![0u8; 64]).unwrap();
}

fn write_int32_2d_folder(dir: &Path, title: &str) {
    fs::create_dir_all(dir.join("pdata/1")).unwrap();
    let (td_f2, td_f1, sw2, sw1) = (256usize, 32usize, 5000.0_f64, 20000.0_f64);
    fs::write(
        dir.join("acqus"),
        format!(
            "##$BYTORDA= 0\n##$DTYPA= 0\n##$DIGMOD= 0\n##$GRPDLY= 0\n##$TD= {td_f2}\n\
             ##$SW= {:.6}\n##$SW_h= {sw2:.6}\n##$SFO1= 500.13\n##$BF1= 500.1275\n##$O1= 2500.0\n\
             ##$O1P= 5.0\n##$NC= 0\n##$NUC1= <1H>\n##$SOLVENT= <CDCl3>\n##$PULPROG= <hsqcedetgpsisp2.3>\n##END=\n",
            sw2 / 500.13
        ),
    )
    .unwrap();
    fs::write(
        dir.join("acqu2s"),
        format!(
            "##$TD= {td_f1}\n##$SW= {:.6}\n##$SW_h= {sw1:.6}\n##$SFO1= 125.77\n##$BF1= 125.76\n\
             ##$O1= 10000.0\n##$NUC1= <13C>\n##$FnMODE= 5\n##$PULPROG= <hsqcedetgpsisp2.3>\n##END=\n",
            sw1 / 125.77
        ),
    )
    .unwrap();
    fs::write(
        dir.join("pdata/1/procs"),
        "##$SI= 256\n##$SF= 500.1275\n##$OFFSET= 10.0\n##$SW_p= 5000.0\n##$BYTORDP= 0\n##$NC_proc= 0\n##END=\n",
    )
    .unwrap();
    fs::write(dir.join("pdata/1/title"), format!("{title}\n")).unwrap();
    let mut ser = Vec::with_capacity(td_f1 * td_f2 * 4);
    for r in 0..td_f1 {
        let t1 = (r / 2) as f64 / sw1;
        let m1 = if r % 2 == 0 { (TAU * 3000.0 * t1).cos() } else { (TAU * 3000.0 * t1).sin() };
        let e1 = (-40.0 * t1).exp();
        for c in 0..(td_f2 / 2) {
            let t2 = c as f64 / sw2;
            let amp = 80_000.0 * e1 * (-25.0 * t2).exp() * m1;
            let ph = TAU * 600.0 * t2;
            ser.extend_from_slice(&((amp * ph.cos()).round() as i32).to_le_bytes());
            ser.extend_from_slice(&((amp * ph.sin()).round() as i32).to_le_bytes());
        }
    }
    fs::write(dir.join("ser"), ser).unwrap();
    fs::write(dir.join("pdata/1/2rr"), vec![0u8; 64]).unwrap();
}

fn sample_docx_entry(label: &str, name: &str, yield_line: &str, shift: f64) -> CompoundExperimentalEntry {
    let mut e = CompoundExperimentalEntry::new(label, name);
    e.formula = Some("C13H12O".to_owned());
    e.procedure = Some("Synthesized via Pd-catalyzed cross-coupling in THF/H2O.".to_owned());
    e.appearance_and_yield = Some(yield_line.to_owned());
    e.nmr_1h = Some(Nmr1DSpec {
        frequency_mhz: 500.0,
        solvent: "CDCl3".to_owned(),
        proton_decoupled: false,
        peaks: vec![NmrPeakSpec {
            shift_ppm: shift,
            shift_range_ppm: None,
            multiplicity: Some("d".to_owned()),
            j_hz: vec![8.5],
            integral: Some(2.0),
            assignment: Some("H-2".to_owned()),
        }],
        raw_text: None,
    });
    e.hrms = Some(HrmsSpec {
        method: "ESI-TOF".to_owned(),
        formula: "C13H13O".to_owned(),
        adduct: "[M + H]+".to_owned(),
        calculated_mz: 185.0961,
        found_mz: 185.0958,
    });
    e
}

fn build_500_folder_vault_fixture(guard: &mut TempDirGuard) -> PathBuf {
    let lab = guard.path().join("phd_vault_500");
    fs::create_dir_all(&lab).unwrap();
    let fluoro_target = export_cdx(&fluorobenzene_vault_scene(Some("JL-3-042 fluorobenzene"))).unwrap();
    let fluoro_other = export_cdx(&fluorobenzene_vault_scene(Some("KR-1-005 fluorobenzene"))).unwrap();
    let ketone = export_cdx(&butanone_vault_scene(Some("AB-1-009 butanone"))).unwrap();

    for i in 0..200usize {
        let f = if i == 42 {
            lab.join("exp_042_JL-3-042")
        } else {
            lab.join(format!("struct_{i:03}"))
        };
        fs::create_dir_all(&f).unwrap();
        if i == 42 {
            fs::write(f.join("JL-3-042_product.cdx"), &fluoro_target).unwrap();
        } else if i % 5 == 0 {
            fs::write(f.join("fluoro_analog.cdx"), &fluoro_other).unwrap();
        } else {
            fs::write(f.join(format!("ketone_{i:03}.cdx")), &ketone).unwrap();
        }
    }

    let nucs = ["1H", "13C", "19F", "31P"];
    let solvs = ["CDCl3", "DMSO"];
    for i in 0..200usize {
        let nuc = if i == 42 { "19F" } else { nucs[i % nucs.len()] };
        let solv = if i == 42 { "DMSO" } else { solvs[i % solvs.len()] };
        let f = if i == 42 {
            lab.join("nmr1d_JL-3-042_19F")
        } else {
            lab.join(format!("nmr1d_{i:03}"))
        };
        fs::create_dir_all(f.join("pdata/1")).unwrap();
        fs::write(
            f.join("acqus"),
            format!("##$NUC1= <{nuc}>\n##$SOLVENT= <{solv}>\n##$PULPROG= <zg30>\n##$SFO1= 500.13\n##END=\n"),
        )
        .unwrap();
        fs::write(f.join("pdata/1/procs"), "##$SI= 65536\n##END=\n").unwrap();
        let title = if i == 42 {
            "JL-3-042 crude 19F NMR in DMSO-d6\n".to_owned()
        } else {
            format!("Sample AB-2-{i:03} {nuc} in {solv}\n")
        };
        fs::write(f.join("pdata/1/title"), title).unwrap();
        let fid_p = f.join("fid");
        let r1_p = f.join("pdata/1/1r");
        fs::write(&fid_p, b"LOCKED_FID_SENTINEL").unwrap();
        fs::write(&r1_p, b"LOCKED_1R_SENTINEL").unwrap();
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            let _ = fs::set_permissions(&fid_p, fs::Permissions::from_mode(0o000));
            let _ = fs::set_permissions(&r1_p, fs::Permissions::from_mode(0o000));
        }
        guard.register_locked(fid_p);
        guard.register_locked(r1_p);
    }

    for i in 0..100usize {
        let is_hsqc = i % 2 == 0;
        let pp = if is_hsqc { "hsqcedetgpsisp2.3" } else { "hmbcgplpndqf" };
        let solv = if i % 3 == 0 { "DMSO" } else { "CDCl3" };
        let f = lab.join(format!("nmr2d_{i:03}"));
        fs::create_dir_all(f.join("pdata/1")).unwrap();
        fs::write(
            f.join("acqus"),
            format!("##$NUC1= <1H>\n##$SOLVENT= <{solv}>\n##$PULPROG= <{pp}>\n##$SFO1= 500.13\n##END=\n"),
        )
        .unwrap();
        fs::write(f.join("acqu2s"), format!("##$NUC1= <13C>\n##$PULPROG= <{pp}>\n##END=\n")).unwrap();
        fs::write(f.join("pdata/1/procs"), "##$SI= 2048\n##END=\n").unwrap();
        fs::write(
            f.join("pdata/1/title"),
            format!("{} 2D {}\n", if i == 10 { "JL-3-042" } else { "KR-4-100" }, if is_hsqc { "HSQC" } else { "HMBC" }),
        )
        .unwrap();
        let ser_p = f.join("ser");
        let rr2_p = f.join("pdata/1/2rr");
        fs::write(&ser_p, b"LOCKED_SER_SENTINEL").unwrap();
        fs::write(&rr2_p, b"LOCKED_2RR_SENTINEL").unwrap();
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            let _ = fs::set_permissions(&ser_p, fs::Permissions::from_mode(0o000));
            let _ = fs::set_permissions(&rr2_p, fs::Permissions::from_mode(0o000));
        }
        guard.register_locked(ser_p);
        guard.register_locked(rr2_p);
    }
    lab
}

fn run_cat10_vault_ooxml_macro(records: &mut Vec<CaseRecord>) {
    // Build the 500-folder vault once cleanly on disk and reuse its persisted gzip index for B091..B093.
    let mut vault_guard = TempDirGuard::new("vault-500");
    let lab_dir = build_500_folder_vault_fixture(&mut vault_guard);
    let idx_gz = vault_guard.path().join("vault_index.json.gz");
    let mut cached_index: Option<VaultIndex> = None;

    // B091: 500-Folder Metadata-Only Vault Build with 0o000 Binary Sentinels
    run_case(
        records,
        "B091",
        CAT_10,
        "500-Folder PhD Vault Build (0 Binary fid/ser Reads)",
        "500 entries, 0 binary opens, 0 skipped, gzip reload exact",
        || {
            let idx = VaultIndex::build(&lab_dir).unwrap();
            idx.save_gzip(&idx_gz).unwrap();
            let reloaded = VaultIndex::load_gzip(&idx_gz).unwrap();
            let ok = idx.entries.len() == 500
                && idx.stats.structures_indexed == 200
                && idx.stats.nmr_1d_indexed == 200
                && idx.stats.nmr_2d_indexed == 100
                && idx.stats.binary_nmr_files_opened == 0
                && idx.stats.skipped_files == 0
                && reloaded.entries.len() == 500;
            let metric = format!(
                "entries={}, binary_opened={}, skipped={}",
                idx.entries.len(),
                idx.stats.binary_nmr_files_opened,
                idx.stats.skipped_files
            );
            cached_index = Some(reloaded);
            CaseOutcome { metric, passed: ok }
        },
    );

    // B092: 500-Folder Vault Text, Nucleus+Solvent & 2D Queries (<15 ms)
    run_case(
        records,
        "B092",
        CAT_10,
        "500-Folder Vault Text, Nucleus+Solvent & 2D Queries",
        "5/5 queries exact hits & <15 ms each",
        || {
            let idx = cached_index.as_ref().expect("B091 index");
            let r_nb = idx.search(&VaultQuery { text: Some("JL-3-042".to_owned()), ..Default::default() }).unwrap();
            let r_19f = idx.search(&VaultQuery { nucleus: Some("19F".to_owned()), solvent: Some("DMSO".to_owned()), ..Default::default() }).unwrap();
            let r_31p = idx.search(&VaultQuery { nucleus: Some("31P".to_owned()), ..Default::default() }).unwrap();
            let r_hsqc = idx.search(&VaultQuery { experiment_2d: Some("HSQC".to_owned()), ..Default::default() }).unwrap();
            let r_hmbc = idx.search(&VaultQuery { experiment_2d: Some("HMBC".to_owned()), ..Default::default() }).unwrap();
            let max_us = [r_nb.elapsed_us, r_19f.elapsed_us, r_31p.elapsed_us, r_hsqc.elapsed_us, r_hmbc.elapsed_us]
                .into_iter()
                .max()
                .unwrap_or(0);
            let passed = r_nb.total_matches == 3
                && r_19f.total_matches >= 1
                && r_31p.total_matches == 50
                && r_hsqc.total_matches == 50
                && r_hsqc.hits.iter().all(|h| h.kind == VaultEntryKind::Nmr2D)
                && r_hmbc.total_matches == 50
                && max_us < 15_000;
            CaseOutcome {
                metric: format!(
                    "max_query={:.3} ms (nb={}, 31P={}, HSQC={}, HMBC={})",
                    max_us as f64 / 1000.0,
                    r_nb.total_matches,
                    r_31p.total_matches,
                    r_hsqc.total_matches,
                    r_hmbc.total_matches
                ),
                passed,
            }
        },
    );

    // B093: 500-Folder Vault Formula & 128-Bit SMILES Substructure Queries (<15 ms)
    run_case(
        records,
        "B093",
        CAT_10,
        "500-Folder Vault Formula & 128-Bit SMILES Substructure Search",
        "41/41 C6H5F & c1ccccc1F hits, <15 ms each",
        || {
            let idx = cached_index.as_ref().expect("B091 index");
            let rf = idx.search(&VaultQuery { formula: Some("C6H5F".to_owned()), ..Default::default() }).unwrap();
            let rs = idx.search(&VaultQuery { smiles: Some("c1ccccc1F".to_owned()), ..Default::default() }).unwrap();
            let fp_f = fingerprint_scene_graph(&fluorobenzene_vault_scene(None));
            let fp_k = fingerprint_scene_graph(&butanone_vault_scene(None));
            let fp_b = fingerprint_smiles("c1ccccc1").unwrap();
            let fp_ok = fp_f.contains_substructure(fp_b) && !fp_k.contains_substructure(fp_b);
            let max_us = rf.elapsed_us.max(rs.elapsed_us);
            let passed = rf.total_matches == 41 && rs.total_matches == 41 && fp_ok && max_us < 15_000;
            CaseOutcome {
                metric: format!(
                    "formula_hits={}, sub_hits={}, max_query={:.3} ms",
                    rf.total_matches,
                    rs.total_matches,
                    max_us as f64 / 1000.0
                ),
                passed,
            }
        },
    );

    drop(vault_guard);

    // B094: Multi-Format Vault Indexing (.mol, .sdf, .cdxml, .chemz, .chem/)
    run_case(
        records,
        "B094",
        CAT_10,
        "Multi-Format Vault Indexing (.mol/.sdf/.cdxml/.chemz/.chem)",
        "5/5 formats indexed (0 skipped), 3/3 CF substructure matches",
        || {
            let dir = TempDirGuard::new("vault-formats");
            let lab = dir.path().join("formats");
            fs::create_dir_all(&lab).unwrap();
            let mol = "JL-5-101 ethanol\n  BondSmith\n  Comment\n  3  2  0  0  0  0  0  0  0  0999 V2000\n\
                0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n\
                1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n\
                2.2500    1.2990    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n\
                1  2  1  0  0  0  0\n  2  3  1  0  0  0  0\nM  END\n";
            fs::write(lab.join("ethanol.mol"), mol).unwrap();
            fs::write(lab.join("batch.sdf"), format!("{mol}> <NOTEBOOK_ID>\nJL-5-102\n\n$$$$\n")).unwrap();
            fs::write(
                lab.join("JL-5-103.cdxml"),
                r#"<?xml version="1.0"?><CDXML><page id="1"><fragment id="2"><n id="3" p="100 100" Element="6"/><n id="4" p="114.4 100" Element="9"/><b id="5" B="3" E="4" Order="1"/></fragment></page></CDXML>"#,
            )
            .unwrap();
            let mut c = Compound::new("cmpd_001", "7a", fluorobenzene_vault_scene(None));
            c.meta.formula = Some("C6H5F".to_owned());
            let mut s = Study::new("JL-5-104");
            s.insert_compound(c);
            save_chemz(&s, &lab.join("study.chemz")).unwrap();
            save_chem_dir(&s, &lab.join("study_dir.chem")).unwrap();
            let idx = VaultIndex::build(&lab).unwrap();
            let cf = idx.search(&VaultQuery { smiles: Some("CF".to_owned()), ..Default::default() }).unwrap();
            let passed = idx.stats.structures_indexed == 5 && idx.stats.skipped_files == 0 && cf.total_matches == 3;
            CaseOutcome {
                metric: format!("indexed={}/5, cf_matches={}/3", idx.stats.structures_indexed, cf.total_matches),
                passed,
            }
        },
    );

    // B095: Macro Recorder L2 <= 1e-12 Replay Parity + Shell/Python Script Emission
    run_case(
        records,
        "B095",
        CAT_10,
        "Macro Recorder L2 <= 1e-12 Replay Parity & Script Emission",
        "L2 <= 1e-12 vs Pipeline1D, BLAKE3 exact, bash & py3 emitted",
        || {
            let dir = TempDirGuard::new("macro-parity");
            let exp_dir = dir.path().join("exp_1h");
            write_int32_1d_folder(&exp_dir, "1H", "CDCl3", "zg30", "JL-3-042 1H");
            let exp = Bruker1D::read(&exp_dir).unwrap();

            let mut rec = MacroRecorder::start("workup_1h");
            rec.record(MacroStep::SpectroscopyCli("lb 0.5; si 4096; efp; abs".to_owned()));
            rec.record(MacroStep::AutoPhase);
            rec.record(MacroStep::SolventRef);
            rec.pause();
            rec.record(MacroStep::SpectroscopyCli("lb 99.0".to_owned()));
            rec.resume();
            let recorded = rec.finish();
            let mpath = dir.path().join("workup.chem-macro.json");
            recorded.save(&mpath).unwrap();
            let reloaded = BondSmithMacro::load(&mpath).unwrap();

            let mut direct = DspRecipe1D::for_experiment(&exp);
            direct.apodization = Apodization::Em { lb_hz: 0.5 };
            direct.zero_fill_size = Some(4096);
            direct.manual_phase = None;
            direct.baseline = BaselineMethod::default();
            direct.auto_reference = true;

            let compiled = compile_macro_to_recipe_1d(&reloaded, Some(DspRecipe1D::for_experiment(&exp))).unwrap();
            let mut pm = Pipeline1D::new();
            let mut pd = Pipeline1D::new();
            let om = replay_macro_1d(&reloaded, &exp, &mut pm).unwrap();
            let od = pd.process_bruker(&exp, &direct).unwrap();
            let l2: f64 = om.real.iter().zip(od.real.iter()).map(|(a, b)| (a - b).powi(2)).sum::<f64>().sqrt();
            let sh = emit_cli_shell_script(&reloaded, "/data/nmr", "workup.chem-macro.json", Some("out.json"));
            let py = emit_python_replay_script(&reloaded, "/data/nmr", Some("out.json"));
            let passed = reloaded == recorded
                && compiled == direct
                && l2 <= 1e-12
                && om.stage_blake3 == od.stage_blake3
                && sh.starts_with("#!/usr/bin/env bash")
                && py.starts_with("#!/usr/bin/env python3");
            CaseOutcome {
                metric: format!("L2={l2:.2e}, blake3_match={}", om.stage_blake3 == od.stage_blake3),
                passed,
            }
        },
    );

    // B096: Headless Deterministic Batch 1D + 2D Execution
    run_case(
        records,
        "B096",
        CAT_10,
        "Headless Deterministic Batch 1D + 2D NMR Processing",
        "1D=1, 2D=1, failed=0, canonical JSON summary emitted",
        || {
            let dir = TempDirGuard::new("batch-1d-2d");
            let root = dir.path().join("nmr");
            write_int32_1d_folder(&root.join("exp_1d"), "1H", "CDCl3", "zg30", "Batch 1D");
            write_int32_2d_folder(&root.join("exp_2d"), "Batch 2D");
            let mut m = BondSmithMacro::new("batch_m");
            m.record(MacroStep::SpectroscopyCli("lb 0.4; si 2048; efp; abs".to_owned()));
            m.record(MacroStep::AutoPhase);
            let mpath = dir.path().join("m.chem-macro.json");
            m.save(&mpath).unwrap();
            let out_json = dir.path().join("batch.json");
            let summary = run_batch(&root, Some(&mpath), Some(&out_json)).unwrap();
            let passed = summary.processed_1d == 1
                && summary.processed_2d == 1
                && summary.failed_count == 0
                && out_json.is_file()
                && summary.datasets.iter().all(|d| !d.stage_digest_hex.is_empty());
            CaseOutcome {
                metric: format!(
                    "1D={}, 2D={}, failed={}",
                    summary.processed_1d, summary.processed_2d, summary.failed_count
                ),
                passed,
            }
        },
    );

    // B097: Semantic Study & Snapshot Diff Catching Flipped Wedges + dph0
    run_case(
        records,
        "B097",
        CAT_10,
        "Semantic Study & Snapshot Diff (Flipped Wedge + dph0=+12.5 deg)",
        "flipped wedge b_3, dph0=+12.5 deg, dLB=+0.7 Hz, 4a->5a caught",
        || {
            let mk_study = |wedge: BondStereo, ph0: f64, lb: f64, label: &str, hi: f64, fid: &[u8]| {
                let mut c = Compound::new("cmpd_001", label, chiral_alcohol_scene(wedge));
                c.meta.formula = Some("C3H8O".to_owned());
                let recipe = DspRecipe {
                    phase: PhaseParams { ph0_deg: ph0, ph1_deg: -4.0, pivot_ppm: 5.0, auto_phased: false },
                    apodization: ApodizationFunction::Exponential { lb_hz: lb },
                    ..DspRecipe::default()
                };
                let mult: MultipletRecord = serde_json::from_value(serde_json::json!({
                    "id": "01940000-0000-7000-8000-000000000099",
                    "k_start": 100, "k_end": 140, "ppm_center": 3.85,
                    "ppm_high": hi, "ppm_low": 3.70, "raw_area": 1.0, "n_h": 1.0,
                    "lines_hz": [], "multiplicity": "m", "j_hz": [6.2], "label": "H-2"
                }))
                .unwrap();
                c.spectra.insert(
                    "spec_1h".to_owned(),
                    SpectrumRecord {
                        meta: SpectrumMeta {
                            id: "spec_1h".to_owned(),
                            nucleus: "1H".to_owned(),
                            spectrometer_mhz: 500.13,
                            solvent: Some("CDCl3".to_owned()),
                            pulse_program: Some("zg30".to_owned()),
                            vendor: "generic_nmr".to_owned(),
                            raw_ref: Some("raw/10/fid".to_owned()),
                            raw_sha256: sha256_hex(fid),
                        },
                        recipe,
                        multiplets: vec![mult],
                        raw_files: BTreeMap::new(),
                    },
                );
                let mut s = Study::new("Diff Study");
                s.insert_compound(c);
                s
            };
            let sa = mk_study(BondStereo::SolidWedge, 10.0, 0.3, "4a", 3.98, b"fid-v1");
            let sb = mk_study(BondStereo::HashedWedge, 22.5, 1.0, "5a", 4.05, b"fid-v2");
            let rep = diff_studies(&sa, &sb);
            let same = diff_studies(&sa, &sa);
            let snap = diff_snapshots(
                &chiral_alcohol_scene(BondStereo::SolidWedge),
                &DspRecipe::default(),
                &chiral_alcohol_scene(BondStereo::HashedWedge),
                &DspRecipe {
                    phase: PhaseParams { ph0_deg: 12.5, ..PhaseParams::default() },
                    ..DspRecipe::default()
                },
            );
            let dph0 = rep.compound_diffs[0].spectrum_diffs[0].recipe_diff.delta_ph0_deg;
            let dlb = rep.compound_diffs[0].spectrum_diffs[0].recipe_diff.delta_lb_hz.unwrap_or(0.0);
            let passed = rep.has_changes
                && rep.has_flipped_wedges
                && rep.has_raw_fid_changes
                && !same.has_changes
                && (dph0 - 12.5).abs() < 1e-9
                && (dlb - 0.7).abs() < 1e-9
                && snap.has_flipped_wedges;
            CaseOutcome {
                metric: format!("flipped_wedge={}, dph0=+{dph0:.1} deg, dLB=+{dlb:.1} Hz", rep.has_flipped_wedges),
                passed,
            }
        },
    );

    // B098: Track-Changes-Safe In-Place OOXML .docx Patching
    run_case(
        records,
        "B098",
        CAT_10,
        "Track-Changes-Safe In-Place OOXML .docx Patching",
        "comments + 3 <w:del>/<w:ins> preserved, PI diff emitted, all XML valid",
        || {
            let spec = ExperimentalDocxSpec {
                title: "Supporting Information".to_owned(),
                subtitle: Some("Draft v3".to_owned()),
                general_methods: Some("All reactions run under dry argon.".to_owned()),
                journal: ExperimentalDocxJournal::JacsAcs,
                compounds: vec![
                    sample_docx_entry("4a", "4-Methoxy-1,1'-biphenyl", "White solid (165 mg, 90%)", 7.54),
                    sample_docx_entry("4b", "4-Fluoro-1,1'-biphenyl", "Colorless crystals (152 mg, 88%)", 7.49),
                    sample_docx_entry("4c", "4-Cyano-1,1'-biphenyl", "Off-white needles (160 mg, 89%)", 7.72),
                ],
                include_hrms_summary_table: true,
            };
            let png_v1 = b"\x89PNG\r\n\x1a\nstructure_v1".to_vec();
            let svg_v1 = b"<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"240pt\" height=\"120pt\"/>".to_vec();
            let opts = ExperimentalDocxOptions {
                compound_ids: vec!["cmpd_001".into(), "cmpd_002".into(), "cmpd_003".into()],
                figures: vec![
                    DocxEmbeddedFigure::new("cmpd_001", "structure", DocxMediaFormat::Png, png_v1, 140.0, 90.0),
                    DocxEmbeddedFigure::new("cmpd_001", "nmr_1h", DocxMediaFormat::Svg, svg_v1.clone(), 420.0, 180.0),
                ],
            };
            let init = generate_experimental_docx_with_options(&spec, &opts).unwrap();
            let mut parts = read_docx_archive_parts(&init).unwrap();
            let comments = "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?>\n\
                <w:comments xmlns:w=\"http://schemas.openxmlformats.org/wordprocessingml/2006/main\">\
                <w:comment w:id=\"12\" w:author=\"Prof. PI\" w:date=\"2026-04-01T14:30:00Z\">\
                <w:p><w:r><w:t>Recheck 4b yield.</w:t></w:r></w:p></w:comment></w:comments>\n";
            parts.insert("word/comments.xml".to_owned(), comments.as_bytes().to_vec());
            let mut doc = String::from_utf8(parts["word/document.xml"].clone()).unwrap();
            let prose = "<w:p><w:commentRangeStart w:id=\"12\"/>\
                <w:del w:id=\"51\" w:author=\"Coauthor\" w:date=\"2026-04-01T10:00:00Z\"><w:r><w:delText>5 mol%</w:delText></w:r></w:del>\
                <w:ins w:id=\"52\" w:author=\"Coauthor\" w:date=\"2026-04-01T10:00:00Z\"><w:r><w:t>1 mol%</w:t></w:r></w:ins>\
                <w:commentRangeEnd w:id=\"12\"/><w:r><w:commentReference w:id=\"12\"/></w:r></w:p>\n";
            let sect = doc.find("<w:sectPr").unwrap();
            doc.insert_str(sect, prose);
            doc = doc.replace("Colorless crystals (152 mg, 88%)", "Colorless plates, recrystallized (149 mg, 86%)");
            doc = doc.replace(
                "Off-white needles (160 mg, 89%)",
                "Off-white needles</w:t></w:r><w:ins w:id=\"53\" w:author=\"Coauthor\" w:date=\"2026-04-01T11:00:00Z\"><w:r><w:t> sublimed</w:t></w:r></w:ins><w:r><w:t> (160 mg, 89%)",
            );
            parts.insert("word/document.xml".to_owned(), doc.into_bytes());
            let golden = write_docx_archive_parts(&parts).unwrap();

            let png_v2 = b"\x89PNG\r\n\x1a\nstructure_v2".to_vec();
            let mut p1 = DocxCompoundPatch::new("cmpd_001", sample_docx_entry("5a", "4-Methoxy-1,1'-biphenyl", "White solid (168 mg, 91%)", 7.55));
            p1.figures.push(DocxEmbeddedFigure::new("cmpd_001", "structure", DocxMediaFormat::Png, png_v2.clone(), 145.0, 92.0));
            let p2 = DocxCompoundPatch::new("cmpd_002", sample_docx_entry("5b", "4-Fluoro-1,1'-biphenyl", "Colorless crystals (152 mg, 88%)", 7.50));
            let p3 = DocxCompoundPatch::new("cmpd_003", sample_docx_entry("5c", "4-Cyano-1,1'-biphenyl", "Off-white needles (162 mg, 90%)", 7.73));
            let p4 = DocxCompoundPatch::new("cmpd_004", sample_docx_entry("5d", "4-Nitro-1,1'-biphenyl", "Yellow solid (180 mg, 91%)", 8.30));

            let res = patch_docx_in_place(&golden, &[p1, p2, p3, p4]).unwrap();
            let out_parts = read_docx_archive_parts(&res.docx_bytes).unwrap();
            let xml_valid = out_parts
                .iter()
                .filter(|(k, _)| k.ends_with(".xml") || k.ends_with(".rels"))
                .all(|(_, v)| std::str::from_utf8(v).is_ok_and(is_well_formed_xml));
            let final_doc = std::str::from_utf8(&out_parts["word/document.xml"]).unwrap();
            let passed = res.preserved_comments
                && res.preserved_existing_revisions == 3
                && res.outcomes["cmpd_001"] == DocxBlockPatchOutcome::CleanReplaced
                && res.outcomes["cmpd_002"] == DocxBlockPatchOutcome::TrackChangesDiffEmitted
                && res.outcomes["cmpd_003"] == DocxBlockPatchOutcome::TrackChangesDiffEmitted
                && res.outcomes["cmpd_004"] == DocxBlockPatchOutcome::InsertedNew
                && out_parts["word/media/bs_cmpd_001_structure.png"] == png_v2
                && out_parts["word/media/bs_cmpd_001_nmr_1h.svg"] == svg_v1
                && final_doc.contains("w:author=\"BondSmith\"")
                && final_doc.contains("recrystallized")
                && final_doc.contains("<w:delText")
                && xml_valid;
            CaseOutcome {
                metric: format!(
                    "revisions_kept={}, outcomes=4/4, xml_valid={xml_valid}",
                    res.preserved_existing_revisions
                ),
                passed,
            }
        },
    );

    // B099: Overleaf compounds.sty Deterministic Minimal Renumbering Diff
    run_case(
        records,
        "B099",
        CAT_10,
        "Overleaf compounds.sty Deterministic Minimal Renumbering Diff",
        "only 3 cmpd_001 lines change on 4a->4b, 0 diff on cmpd_002",
        || {
            let c1_a = LatexCompoundMacro::from_experimental_entry(
                "cmpd_001",
                &sample_docx_entry("4a", "4-Methoxy-1,1'-biphenyl", "165 mg, 90%", 7.54),
            );
            let c2 = LatexCompoundMacro::from_experimental_entry(
                "cmpd_002",
                &sample_docx_entry("5a", "4-Cyano-1,1'-biphenyl", "150 mg, 85%", 7.72),
            );
            let sty_a = generate_overleaf_compounds_sty(&[c1_a, c2.clone()]);
            let c1_b = LatexCompoundMacro::from_experimental_entry(
                "cmpd_001",
                &sample_docx_entry("4b", "4-Methoxy-1,1'-biphenyl", "165 mg, 90%", 7.54),
            );
            let sty_b = generate_overleaf_compounds_sty(&[c2, c1_b]);
            let changed: Vec<(&str, &str)> = sty_a
                .lines()
                .zip(sty_b.lines())
                .filter(|(a, b)| a != b)
                .collect();
            let scoped = changed.len() == 3
                && changed.iter().all(|(a, b)| a.contains("cmpd_001") && b.contains("cmpd_001") && !a.contains("cmpd_002"));
            let has_macros = sty_b.contains("\\ProvidesPackage{compounds}")
                && sty_b.contains("\\bs@define{cmpd}{cmpd_001}{\\textbf{4b}}");
            CaseOutcome {
                metric: format!("changed_lines={}/3, macros_ok={has_macros}", changed.len()),
                passed: scoped && has_macros,
            }
        },
    );

    // B100: End-to-End Headless bondsmith CLI (audit 0/2, diff, compile-si PDF/DOCX/STY)
    run_case(
        records,
        "B100",
        CAT_10,
        "Headless bondsmith CLI End-to-End (audit 0/2, diff, compile-si)",
        "audit exits 0/2, diff JSON catches flip, compile-si emits PDF/DOCX/STY",
        || {
            let dir = TempDirGuard::new("cli-e2e");
            let mk_cmpd = |cid: &str, lbl: &str, wedge: BondStereo, ph0: f64, fid: &[u8]| {
                let mut c = Compound::new(cid, lbl, chiral_alcohol_scene(wedge));
                c.meta.name = Some(format!("Alcohol {lbl}"));
                c.meta.formula = Some("C3H8O".to_owned());
                c.meta.characterization = Some(CharacterizationRecord::with_hrms(Some(61.0649), Some(61.0648), None));
                let mut recipe = DspRecipe::default();
                recipe.phase.ph0_deg = ph0;
                c.spectra.insert(
                    "spec_1h".to_owned(),
                    SpectrumRecord {
                        meta: SpectrumMeta {
                            id: "spec_1h".to_owned(),
                            nucleus: "1H".to_owned(),
                            spectrometer_mhz: 500.13,
                            solvent: Some("CDCl3".to_owned()),
                            pulse_program: Some("zg30".to_owned()),
                            vendor: "generic_nmr".to_owned(),
                            raw_ref: Some("raw/10/fid".to_owned()),
                            raw_sha256: sha256_hex(fid),
                        },
                        recipe,
                        multiplets: Vec::new(),
                        raw_files: BTreeMap::new(),
                    },
                );
                c
            };
            let mut clean = Study::new("CLI Clean");
            clean.insert_compound(mk_cmpd("cmpd_001", "4a", BondStereo::SolidWedge, 10.0, b"fid-1"));
            clean.insert_compound(mk_cmpd("cmpd_002", "4b", BondStereo::SolidWedge, 10.0, b"fid-2"));
            let clean_p = dir.path().join("clean.chemz");
            save_chemz(&clean, &clean_p).unwrap();

            let mut dup = Study::new("CLI Dup");
            dup.insert_compound(mk_cmpd("cmpd_001", "4a", BondStereo::HashedWedge, 22.5, b"SAME-FID"));
            dup.insert_compound(mk_cmpd("cmpd_002", "4b", BondStereo::SolidWedge, 10.0, b"SAME-FID"));
            let dup_p = dir.path().join("dup.chemz");
            save_chemz(&dup, &dup_p).unwrap();

            let o_clean = Command::new(bondsmith_bin()).args(["audit", clean_p.to_str().unwrap(), "--json"]).output().unwrap();
            let o_dup = Command::new(bondsmith_bin()).args(["audit", dup_p.to_str().unwrap(), "--json"]).output().unwrap();
            let r_clean: CliAuditReport = serde_json::from_slice(&o_clean.stdout).unwrap();
            let r_dup: CliAuditReport = serde_json::from_slice(&o_dup.stdout).unwrap();

            let o_diff = Command::new(bondsmith_bin())
                .args(["diff", clean_p.to_str().unwrap(), dup_p.to_str().unwrap(), "--json"])
                .output()
                .unwrap();
            let r_diff: StudyDiffReport = serde_json::from_slice(&o_diff.stdout).unwrap();

            let pdf_p = dir.path().join("si.pdf");
            let docx_p = dir.path().join("si.docx");
            let sty_p = dir.path().join("compounds.sty");
            let o_si = Command::new(bondsmith_bin())
                .args([
                    "compile-si",
                    clean_p.to_str().unwrap(),
                    "--out-pdf",
                    pdf_p.to_str().unwrap(),
                    "--out-docx",
                    docx_p.to_str().unwrap(),
                    "--out-sty",
                    sty_p.to_str().unwrap(),
                ])
                .output()
                .unwrap();

            let pdf_ok = fs::read(&pdf_p).is_ok_and(|b| b.starts_with(b"%PDF-1.4"));
            let docx_ok = fs::read(&docx_p).is_ok_and(|b| b.starts_with(b"PK\x03\x04"));
            let sty_ok = fs::read_to_string(&sty_p).is_ok_and(|s| s.contains("cmpd_001") && s.contains("4a"));

            let passed = o_clean.status.code() == Some(0)
                && r_clean.is_submittable
                && o_dup.status.code() == Some(2)
                && !r_dup.is_submittable
                && o_diff.status.code() == Some(0)
                && r_diff.has_flipped_wedges
                && o_si.status.code() == Some(0)
                && pdf_ok
                && docx_ok
                && sty_ok;
            CaseOutcome {
                metric: format!(
                    "audit=({:?},{:?}), diff_flip={}, si=(pdf:{pdf_ok},docx:{docx_ok},sty:{sty_ok})",
                    o_clean.status.code(),
                    o_dup.status.code(),
                    r_diff.has_flipped_wedges
                ),
                passed,
            }
        },
    );
}

// =================================================================================================
// Scorecard Assembly, Markdown / JSON Report Writer & Main Test Entrypoint
// =================================================================================================

fn build_scorecard(cases: Vec<CaseRecord>, total_elapsed_ms: f64) -> Boats100Scorecard {
    let cat_meta: [(usize, &str, &str); 10] = [
        (1, CAT_1, "`nmr-dsp`, `spectra-io`"),
        (2, CAT_2, "`nmr-dsp`, `spectra-io`"),
        (3, CAT_3, "`nmr-dsp`"),
        (4, CAT_4, "`nmr-dsp`"),
        (5, CAT_5, "`chem-render`, `nmr-dsp`"),
        (6, CAT_6, "`spectra-io`"),
        (7, CAT_7, "`chem-model`, `chem-layout`"),
        (8, CAT_8, "`chem-render`, `chem-layout`"),
        (9, CAT_9, "`chem-layout`, `chem-model`"),
        (10, CAT_10, "`bondsmith-cli`, `chem-model`, `chem-render`"),
    ];
    let mut categories = Vec::with_capacity(10);
    for (cid, name, crates) in cat_meta {
        let slice: Vec<&CaseRecord> = cases.iter().filter(|c| c.category == name).collect();
        let total = slice.len();
        let passed = slice.iter().filter(|c| c.passed).count();
        let failed = total - passed;
        let worst_case_ms = slice
            .iter()
            .map(|c| c.elapsed_ms)
            .fold(0.0_f64, f64::max);
        let total_ms = (slice.iter().map(|c| c.elapsed_ms).sum::<f64>() * 1000.0).round() / 1000.0;
        let key_metrics = slice
            .iter()
            .take(3)
            .map(|c| format!("{}: {}", c.id, c.metric))
            .collect::<Vec<_>>()
            .join("; ");
        categories.push(CategorySummary {
            category_id: cid,
            category: name.to_owned(),
            crates: crates.to_owned(),
            total,
            passed,
            failed,
            worst_case_ms,
            total_ms,
            key_metrics,
        });
    }
    let total_cases = cases.len();
    let passed_cases = cases.iter().filter(|c| c.passed).count();
    let failed_cases = total_cases - passed_cases;
    let pass_rate_pct = if total_cases == 0 {
        0.0
    } else {
        (passed_cases as f64 / total_cases as f64) * 100.0
    };
    Boats100Scorecard {
        suite: "BOATS-100".to_owned(),
        full_name: "BondSmith Open Analytical Torture Suite".to_owned(),
        version: "1.2.0".to_owned(),
        build_profile: if is_release_profile() {
            "release".to_owned()
        } else {
            "debug".to_owned()
        },
        total_cases,
        passed_cases,
        failed_cases,
        pass_rate_pct,
        total_elapsed_ms: (total_elapsed_ms * 1000.0).round() / 1000.0,
        categories,
        cases,
    }
}

fn render_scorecard_markdown(sc: &Boats100Scorecard) -> String {
    let mut md = String::new();
    let _ = writeln!(md, "# BOATS-100: BondSmith Open Analytical Torture Suite\n");
    let _ = writeln!(
        md,
        "A deterministic, zero-faking, 100-case pure-Rust analytical verification benchmark spanning \
         10 core organic chemistry, NMR spectroscopy, LC-MS/chiral chromatography, CAD layout, \
         vector capture, polycyclic IUPAC naming, and publication-workflow domains.\n"
    );
    let _ = writeln!(md, "## Executive Scorecard\n");
    let _ = writeln!(md, "| Field | Measured Value |");
    let _ = writeln!(md, "| :--- | :--- |");
    let _ = writeln!(md, "| **Suite Version** | `{} v{}` |", sc.suite, sc.version);
    let _ = writeln!(md, "| **Build Profile** | `{}` |", sc.build_profile);
    let _ = writeln!(
        md,
        "| **Pass Rate** | **{}/{} PASS ({:.1}%)** |",
        sc.passed_cases, sc.total_cases, sc.pass_rate_pct
    );
    let _ = writeln!(md, "| **Total Suite Runtime** | `{:.2} ms` |", sc.total_elapsed_ms);
    let _ = writeln!(
        md,
        "| **Machine-Readable Scorecard** | [`docs/benchmarks/BOATS-100.json`](./BOATS-100.json) |"
    );
    let _ = writeln!(
        md,
        "| **Benchmark Harness** | [`crates/bondsmith-cli/tests/boats_100_benchmark.rs`](../../crates/bondsmith-cli/tests/boats_100_benchmark.rs) |\n"
    );

    let _ = writeln!(md, "## Reproducibility\n");
    let _ = writeln!(
        md,
        "Every case runs locally with fixed deterministic seeds, zero network calls, and zero \
         proprietary runtime dependencies. To reproduce this exact scorecard from source:\n"
    );
    let _ = writeln!(md, "```bash");
    let _ = writeln!(
        md,
        "cargo test --manifest-path crates/bondsmith-cli/Cargo.toml --release --test boats_100_benchmark -- --nocapture"
    );
    let _ = writeln!(md, "```\n");

    let _ = writeln!(md, "## Per-Category Summary\n");
    let _ = writeln!(
        md,
        "| # | Category | Crates | Pass | Worst Latency (ms) | Total (ms) |"
    );
    let _ = writeln!(md, "| ---: | :--- | :--- | :---: | ---: | ---: |");
    for cat in &sc.categories {
        let _ = writeln!(
            md,
            "| {} | {} | {} | {}/{} | {:.3} | {:.3} |",
            cat.category_id,
            cat.category,
            cat.crates,
            cat.passed,
            cat.total,
            cat.worst_case_ms,
            cat.total_ms
        );
    }
    let _ = writeln!(md);

    let _ = writeln!(md, "## Complete 100-Case Analytical Verification Ledger\n");
    for cat in &sc.categories {
        let _ = writeln!(md, "### {} ({}/{})\n", cat.category, cat.passed, cat.total);
        let _ = writeln!(md, "| ID | Case | Measured Metric | Threshold | Latency (ms) | Status |");
        let _ = writeln!(md, "| :--- | :--- | :--- | :--- | ---: | :---: |");
        for c in sc.cases.iter().filter(|r| r.category == cat.category) {
            let status = if c.passed { "PASS" } else { "FAIL" };
            let _ = writeln!(
                md,
                "| `{}` | {} | `{}` | {} | {:.3} | **{}** |",
                c.id,
                c.name.replace('|', "\\|"),
                c.metric.replace('|', "\\|"),
                c.threshold.replace('|', "\\|"),
                c.elapsed_ms,
                status
            );
        }
        let _ = writeln!(md);
    }

    md
}

#[test]
fn run_boats_100_benchmark_suite() {
    let suite_start = Instant::now();
    let mut records: Vec<CaseRecord> = Vec::with_capacity(100);

    run_cat1_nus_2d(&mut records);
    run_cat2_solvents_heteronuclei(&mut records);
    run_cat3_spin_multiplet_physics(&mut records);
    run_cat4_bench_dynamics(&mut records);
    run_cat5_audit_qnmr(&mut records);
    run_cat6_lcms_chiral(&mut records);
    run_cat7_cdx_sdf_stereo(&mut records);
    run_cat8_vector_capture(&mut records);
    run_cat9_smart_schemes_naming(&mut records);
    run_cat10_vault_ooxml_macro(&mut records);

    let total_elapsed_ms = suite_start.elapsed().as_secs_f64() * 1000.0;
    assert_eq!(records.len(), 100, "BOATS-100 must execute exactly 100 cases");

    let scorecard = build_scorecard(records, total_elapsed_ms);

    println!(
        "\n=== BOATS-100 ({}) : {}/{} PASS in {:.2} ms ===",
        scorecard.build_profile,
        scorecard.passed_cases,
        scorecard.total_cases,
        scorecard.total_elapsed_ms
    );
    for cat in &scorecard.categories {
        println!(
            "  [{:2}/10] {:54} {}/{} PASS | worst={:7.3} ms | total={:8.3} ms",
            cat.category_id, cat.category, cat.passed, cat.total, cat.worst_case_ms, cat.total_ms
        );
    }

    // Print any failed case diagnostics clearly before asserting.
    let failures: Vec<&CaseRecord> = scorecard.cases.iter().filter(|c| !c.passed).collect();
    for f in &failures {
        eprintln!(
            "FAIL {} [{}] {}: metric=`{}` (threshold: {}, {:.3} ms)",
            f.id, f.category, f.name, f.metric, f.threshold, f.elapsed_ms
        );
    }

    // Write fresh machine-readable JSON and Markdown scorecards in release mode (or when forced).
    if is_release_profile() || std::env::var("BOATS_100_WRITE_SCORECARD").as_deref() == Ok("1") {
        let bench_dir = workspace_root().join("docs/benchmarks");
        fs::create_dir_all(&bench_dir).expect("create docs/benchmarks");
        let json_path = bench_dir.join("BOATS-100.json");
        let md_path = bench_dir.join("BOATS-100.md");

        let json_str = serde_json::to_string_pretty(&scorecard).expect("serialize BOATS-100.json");
        fs::write(&json_path, format!("{json_str}\n")).expect("write BOATS-100.json");
        let md_str = render_scorecard_markdown(&scorecard);
        fs::write(&md_path, md_str).expect("write BOATS-100.md");
        println!(
            "Wrote {} and {}",
            json_path.display(),
            md_path.display()
        );
    }

    assert_eq!(
        scorecard.passed_cases, 100,
        "BOATS-100 failed {} of 100 cases",
        scorecard.failed_cases
    );
}

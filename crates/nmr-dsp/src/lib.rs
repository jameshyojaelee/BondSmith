//! # nmr-dsp
//!
//! Pure-Rust `f64` 1D NMR DSP engine, BLAKE3 content-hashed stage DAG, hardened
//! `baseopt` (`DIGMOD=3`) digital filter guard, high-pass pre-flattened ACME &
//! sign-invariant wing-symmetry auto-phasing, `O(N)` pentadiagonal `LDL^T` `arPLS`
//! baseline correction, Fulmer (2010) / IUPAC `Xi` referencing, and 120fps fused
//! drag-phase + min-max `NMR1` Tier-2 binary viewport streaming.

pub mod apodize;
pub mod assign2d;
pub mod baseline;
pub mod bench_nmr;
pub mod contour2d;
pub mod deconv;
pub mod dft_giao;
pub mod digital_filter;
pub mod error;
pub mod fft;
pub mod forward_nmr_3d;
pub mod heteronuclei;
pub mod impurities;
pub mod multiplet;
pub mod nus2d;
pub mod phase;
pub mod pipeline;
pub mod pipeline2d;
pub mod predict;
pub mod pseudo2d;
pub mod qnmr;
pub mod reference;
pub mod spin_sim;

pub use apodize::{Apodization, DcOffsetReport, apply_apodization, apply_first_point_scale, remove_dc_offset};
pub use baseline::{
    ARPLS_DECIMATE_GRID, ARPLS_DECIMATE_THRESHOLD, BaselineMethod, BaselineResult,
    PentadiagonalWorkspace, auto_arpls_lambda, estimate_baseline, estimate_baseline_with_mask,
    subtract_baseline_in_place, subtract_baseline_with_mask_in_place,
};
pub use digital_filter::{
    DigitalFilterDecision, DigitalFilterMode, analyze_digital_filter, analyze_digital_filter_raw,
    apply_post_fft_group_delay_phase, remove_digital_filter_convdta,
};
pub use error::NmrDspError;
pub use fft::{FftCache, fftshift, ifftshift, zero_fill_to};
pub use multiplet::{
    ExperimentalFormatInput, ExperimentalStyle, IntegralRegion1D, MAX_FINITE_SNR, Multiplet1D,
    MultipletConfig, MultipletQcCode, MultipletQcIssue, MultipletQcReport, MultipletQcSeverity,
    Peak1D, analyze_multiplets, audit_integral_regions_qc, audit_multiplet_qc,
    calibrate_integrals, format_experimental_1d, integrate_region, pick_peaks_1d,
    solvent_exclusion_windows, solvent_exclusion_windows_for_nucleus,
};
pub use nus2d::{
    DEFAULT_IST_ALPHA_END, DEFAULT_IST_ALPHA_START, DEFAULT_IST_BREGMAN_STEP,
    DEFAULT_IST_CONVERGENCE_TOL, DEFAULT_IST_ITERATIONS, IstColumnResult, IstConfig, IstWorkspace,
    MAX_NUS_F1_POINTS, reconstruct_ist_s, reconstruct_ist_s_column, validate_nus_schedule,
};
pub use phase::{
    AutoPhaseConfig, AutoPhaseMethod, AutoPhaseResult, NMR1_FLAG_AUTO_PHASED,
    NMR1_FLAG_BASELINE_APPLIED, NMR1_FLAG_SOLVENT_REFERENCED, NMR1_HEADER_BYTES, NMR1_MAGIC,
    NMR1_VERSION, PhaseParams, angle_diff_deg, angle_diff_mod180_deg, auto_phase,
    bin_real_viewport, drag_phase_to_nmr1, drag_phase_with_baseline_to_nmr1, encode_nmr1_envelope,
    haar_mad_sigma, is_phase_edited_pulprog, is_presat_watergate_pulprog, phase_and_bin_viewport,
    phase_and_bin_viewport_with_baseline, phase_real, phase_real_into, wrap_deg_180,
};
pub use pipeline::{
    DEFAULT_MAX_CACHE_BYTES, DEFAULT_MAX_CACHE_ENTRIES, DspRecipe1D, MinMaxPyramid, Pipeline1D,
    Processed1D,
};
pub use pipeline2d::derive_default_f1_phase;
pub use reference::{
    FULMER_SOLVENT_TABLE, IUPAC_XI_1H, IUPAC_XI_13C, IUPAC_XI_15N, IUPAC_XI_19F, IUPAC_XI_31P,
    Solvent, SolventMultiplet, SolventReferenceEntry, SolventReferenceResult,
    auto_reference_solvent, auto_reference_solvent_with_window, d2o_hod_ppm, iupac_xi_ratio,
    parse_solvent, propagate_iupac_xi_sf, solvent_entry, stride4_mad_sigma,
};
pub use bench_nmr::{
    D2oShakeConfig, D2oShakeRegion, D2oShakeResult, DEFAULT_PROBE_TEMP_UNCERTAINTY_K,
    IrradiationSpec, MAX_COALESCENCE_POP_ASYMMETRY, NoeDistanceTier, PureShiftStitchConfig,
    PureShiftStitchResult, Selective1DConfig, Selective1DExperiment, Selective1DResult,
    Selective1DSignal, VtEyringResult, VtFitConfig, VtSpectrumTrace, VtTempRateFit,
    WideSweepConfig, WideSweepPeak, WideSweepRegion, WideSweepResult, analyze_d2o_shake,
    analyze_selective_1d, analyze_wide_sweep_1d, bloch_mcconnell_2site_lineshape,
    coalescence_rate_approx, fit_vt_bloch_mcconnell_eyring, process_wide_sweep_fid_1d,
    stitch_pureshift_chunks,
};
pub use spin_sim::{
    JTreeNode, MAX_FORWARD_SIM_BLOCKS, MAX_FORWARD_SIM_NUCLEI, MAX_INTERACTIVE_FIT_BLOCKS,
    SpinCoupling, SpinFitConfig, SpinFitResult, SpinGroup, SpinIsotope, SpinSimResult, SpinSystem,
    SpinTransition, build_j_trees, composite_spin_irreps, evaluate_lorentzian_envelope,
    fit_spin_system, simulate_spin_system, simulate_spin_transitions,
};

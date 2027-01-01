//! `bondsmith-engine` — Tauri-free unified pure-Rust chemistry CAD, 1D/2D NMR DSP, LC-MS/HRMS,
//! and publication engine shared by Desktop, iOS plugin, CLI, and WASM hosts.
//!
//! Zero `tauri` or `webkit2gtk` dependencies:
//! - Parameterized cleanly over [`host_fs::HostFs`] (`std::fs` on native, `bondsmith-memfs` on
//!   `wasm32`).
//! - Unifies [`backend::EngineCore`] with [`v05_engine::V05SessionState`] and lock-free
//!   [`snapshots::ViewportSnapshots`] (`RwLock<Option<Arc<...>>>`) so 120 Hz `BSDS`, `NMR1`,
//!   and `NMR2` reads never contend behind RDKit initialization or file I/O.
//! - Exposes [`capabilities::RuntimeCapabilities`] honoring `BONDSMITH_ZERO_EGRESS=1`.

#[cfg(target_arch = "wasm32")]
extern crate bondsmith_memfs as std;

pub mod backend;
pub mod bruker_import;
pub mod capabilities;
pub mod draw_ops;
pub mod examples;
pub mod host_fs;
pub mod impurity_exclusion;
pub mod ipc_wire;
pub mod keymap;
pub mod multi_spectra_import;
pub mod organic_ops;
pub mod payload;
pub mod scheme_ops;
pub mod scheme_templates;
pub mod snapshots;
pub mod superatoms;
pub mod v04_dto;
pub mod v05_dto;
pub mod v05_engine;
pub mod v05_pure;
pub mod v12_ops;
pub mod v13_ops;

pub use backend::{EngineCore, StudySaveReceiptDto, derive_folder_name, is_valid_inchikey};
pub use capabilities::{RuntimeCapabilities, is_zero_egress_enforced};
pub use host_fs::{HostFs, MemHostFs, NativeHostFs, default_host_fs, resolve_doc_path};
pub use snapshots::ViewportSnapshots;
pub use v05_dto::{DiscoveredNmrExperimentDto, OpenDetectedNmrResultDto};
pub use v05_engine::{V05SessionInner, V05SessionState, nmr_set_2d_linear_prediction_impl};
pub use v12_ops::{
    CompoundRenumberUpdateDto, ExportOverleafStyRequestDto, ExportOverleafStyResultDto,
    PatchDocxInPlaceRequestDto, PatchDocxInPlaceResultDto, PreSubmissionAuditReportDto,
    PreSubmissionAuditRequestDto, SpectroscopyCliContextDto, SpectroscopyCliResultDto,
    exec_spectroscopy_cli, export_overleaf_compounds_sty_impl, patch_docx_in_place_impl,
    renumber_compounds_atomic_impl, run_pre_submission_audit_impl,
};
pub use v13_ops::{
    CertifiedChiralEeReportDto, ChiralCertifiedRequest, PdaHomogeneityRequest,
    ms_analyze_chiral_certified_impl, ms_analyze_pda_homogeneity_impl,
};
#[cfg(not(target_arch = "wasm32"))]
pub use v13_ops::{
    BlurReactionPreviewRequest, CompoundLookupRequest, LookupStatusDto, NmrRefLookupRequest,
    OrdDepositRequestDto, ReactionLookupRequest, lookup_blur_reaction_preview_impl,
    lookup_compound_novelty_impl, lookup_export_verified_ord_impl, lookup_get_status_impl,
    lookup_reaction_precedents_impl, lookup_reference_nmr_impl,
};

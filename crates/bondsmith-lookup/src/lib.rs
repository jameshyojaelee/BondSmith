#![forbid(unsafe_code)]
#![warn(missing_debug_implementations)]

//! BondSmith v1.3 Offline-First Open Precedent, Patent/Novelty, Reference NMR Lookup,
//! and Verified SI-to-ORD Deposit Exporter.
//!
//! # Key Guarantees
//! - **Strict Legal Data Firewall (`license_firewall`)**:
//!   Enforces physical Collective Database Isolation for `CC BY-SA` shards (`ORD`, `ChEMBL`),
//!   demotes `Organic Syntheses` and `NC`/`ND` OA articles to `CC0` DOI metadata pointers,
//!   and hard-rejects bulk CAS Registry Numbers (`Wikidata P231`), `ODbL` (`NMRShiftDB2`),
//!   `NP-MRD`, and paywalled publisher full-text/SI PDFs.
//! - **Zero-Egress / Privacy Guards (`privacy`)**:
//!   Defaults to [`LookupPrivacyMode::StrictOffline`] (zero HTTP transport instantiated).
//!   Opt-in hybrid lookup requires 4-character InChIKey k-anonymity buckets
//!   ([`k_anonymity_inchikey_prefix`]) or pure-Rust peripheral-stripped reaction centers
//!   ([`blur_reaction_center`]) over a hardcoded HTTPS allowlist with rate limiting,
//!   SQLite LRU cache, and append-only `egress_audit.jsonl`.
//! - **Physically Isolated SQLite Shards (`shards`, `byoc`, `seed_pack`)**:
//!   Opens all 6 open shards as separate read-only SQLite handles (never `ATTACH`ed),
//!   plus an optional strictly separated local BYOC `.sdf`/`.smi` catalog.

pub mod byoc;
pub mod compounds;
pub mod error;
pub mod license_firewall;
pub mod nmr_ref;
pub mod ord_export;
pub mod privacy;
pub mod reactions;
pub mod seed_pack;
pub mod shards;

pub use byoc::{ByocCatalog, ByocCatalogEntry, ByocImportSummary};
pub use compounds::{
    ChemblBioactiveSummary, CompoundLookupQuery, CompoundLookupResponse, ExternalCompoundLink,
    NoveltyStatus, PatentCompoundHit, lookup_compound_novelty,
};
pub use error::LookupError;
pub use license_firewall::{
    DataLicense, FirewallDecision, IdentifierStripAudit, ProvenanceRecord, ShardIsolationTier,
    enforce_ingestion_policy, looks_like_cas_rn, strip_banned_identifiers,
    verify_physical_shard_separation,
};
pub use nmr_ref::{
    LitNmrOverlaySpec, LitNmrPeak, NMR_OVERLAY_DISCLAIMER, NmrRefLookupQuery, NmrRefLookupResponse,
    lookup_reference_nmr,
};
pub use ord_export::{
    OrdCharacterizationInput, OrdComponentInput, OrdComponentRole, OrdConditionInput,
    OrdDepositBundle, OrdDepositLicense, OrdDepositRequest, export_verified_ord_deposit,
};
pub use privacy::{
    BONDSMITH_ZERO_EGRESS_ENV, BlurredReactionOutboundPayload, BlurredReactionPreview,
    EgressAuditEntry, EgressLruCache, FEDERATED_HTTPS_ALLOWLIST, FederatedAllowlist,
    FederatedGateway, FederatedTransport, HostRateLimiter, KAnonymityOutboundPayload,
    KAnonymityPrefixQuery, LookupPrivacyMode, blur_reaction_center, k_anonymity_inchikey_prefix,
    resolve_privacy_mode, resolve_privacy_mode_with_env, validate_inchikey,
};
pub use reactions::{
    GreenSolventRating, OpenAlexMetaPointer, ReactionExemplar, ReactionLookupQuery,
    ReactionLookupResponse, ReagentTransferItem, ScaleClass, StoichiometryTransferPayload,
    TransformationClusterCard, classify_green_solvent, lookup_reaction_precedents,
};
pub use seed_pack::{SeedPackStats, materialize_seed_pack, open_in_memory_seed_pack};
pub use shards::{
    IsolatedShardManager, SHARD_CHEMBL_CC_BY_SA_3, SHARD_OPEN_NMR_CC0_CCBY,
    SHARD_OPENALEX_CC0_META, SHARD_ORD_CC_BY_SA_4, SHARD_SURECHEMBL_CC_BY_4, SHARD_USPTO_CC0,
    ShardAuditMeta, ShardPaths,
};

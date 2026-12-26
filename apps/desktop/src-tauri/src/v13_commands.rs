//! Thin Tauri v2 IPC command handlers for BondSmith v1.3:
//! - Offline-first open reaction precedent, patent/novelty, reference NMR lookup, and verified
//!   SI-to-ORD deposit export (`bondsmith_engine::v13_ops` -> `bondsmith-lookup`).
//! - Certified racemate-verified chiral `%ee` / `er` (`USP <621> Harmonized`, `USP Legacy Tangent`,
//!   `Foley-Dorsey EMG`, automatic rider skim) and Beer-Lambert guarded 3D PDA spectral
//!   homogeneity (`osi-ms-core`).

use bondsmith_engine::V05SessionState;
use bondsmith_engine::v13_ops::{
    BlurReactionPreviewRequest, BlurredReactionPreview, CertifiedChiralEeReportDto,
    ChiralCertifiedRequest, CompoundLookupRequest, CompoundLookupResponse, LookupStatusDto,
    NmrRefLookupRequest, NmrRefLookupResponse, OrdDepositBundle, OrdDepositRequestDto,
    PdaHomogeneityReport, PdaHomogeneityRequest, ReactionLookupRequest, ReactionLookupResponse,
    lookup_blur_reaction_preview_impl, lookup_compound_novelty_impl,
    lookup_export_verified_ord_impl, lookup_get_status_impl, lookup_reaction_precedents_impl,
    lookup_reference_nmr_impl, ms_analyze_chiral_certified_impl, ms_analyze_pda_homogeneity_impl,
};
use tauri::State;

#[tauri::command(async)]
pub fn lookup_get_status() -> Result<LookupStatusDto, String> {
    lookup_get_status_impl()
}

#[tauri::command]
pub fn lookup_blur_reaction_preview(
    req: BlurReactionPreviewRequest,
) -> Result<BlurredReactionPreview, String> {
    lookup_blur_reaction_preview_impl(&req)
}

#[tauri::command(async)]
pub fn lookup_reaction_precedents(
    req: ReactionLookupRequest,
) -> Result<ReactionLookupResponse, String> {
    lookup_reaction_precedents_impl(&req)
}

#[tauri::command(async)]
pub fn lookup_compound_novelty(
    req: CompoundLookupRequest,
) -> Result<CompoundLookupResponse, String> {
    lookup_compound_novelty_impl(&req)
}

#[tauri::command(async)]
pub fn lookup_reference_nmr(req: NmrRefLookupRequest) -> Result<NmrRefLookupResponse, String> {
    lookup_reference_nmr_impl(&req)
}

#[tauri::command(async)]
pub fn lookup_export_verified_ord(req: OrdDepositRequestDto) -> Result<OrdDepositBundle, String> {
    lookup_export_verified_ord_impl(&req)
}

#[tauri::command(async)]
pub fn ms_analyze_chiral_certified(
    req: ChiralCertifiedRequest,
    v05: State<'_, V05SessionState>,
) -> Result<CertifiedChiralEeReportDto, String> {
    ms_analyze_chiral_certified_impl(&req, Some(&v05))
}

#[tauri::command(async)]
pub fn ms_analyze_pda_homogeneity(
    req: PdaHomogeneityRequest,
    v05: State<'_, V05SessionState>,
) -> Result<PdaHomogeneityReport, String> {
    ms_analyze_pda_homogeneity_impl(&req, Some(&v05))
}

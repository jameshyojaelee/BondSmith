//! Unified pure-compute v0.5 facade routed directly through [`crate::v05_engine`].
//!
//! Eliminates all previously duplicated logic between `tauri-plugin-bondsmith`, `bondsmith-wasm`,
//! and `apps/desktop/src-tauri` while preserving the exact DTO shapes expected by existing callers.

use base64::Engine as _;
use base64::engine::general_purpose::STANDARD as BASE64;

use crate::backend::EngineCore;
use crate::v05_dto::{
    BiopolymerBuildDto, BuildHelmRequestDto, ChemfigExportRequestDto, DeconvRegionRequestDto,
    DeconvResultDto, DetectImpuritiesRequestDto, DetectImpuritiesResultDto,
    ExportChemfigResultDto, ExportNmreDataResultDto, ExportSiDocxRequestDto, ExportSiDocxResultDto,
    NmreDataExportRequestDto,
};
use crate::v05_engine::{
    StudyExportSnapshot, chem_build_helm_biopolymer_impl, chem_export_chemfig_impl,
    chem_export_nmredata_impl, chem_export_si_docx_impl, extract_active_1d_arrays,
    extract_active_1d_impurity_context, nmr_deconvolve_region_impl, nmr_detect_impurities_impl,
};

pub use crate::v05_dto::{
    AuthorsInputDto as AuthorsInput, BiopolymerBuildDto as BuildHelmBiopolymerResult,
    BuildHelmRequestDto as BuildHelmBiopolymerRequest,
    ChemfigExportRequestDto as ExportChemfigRequest,
    DeconvRegionRequestDto as DeconvolveNmrRegionRequest,
    DeconvResultDto as DeconvolveNmrRegionResult,
    DetectImpuritiesRequestDto as DetectNmrImpuritiesRequest,
    DetectImpuritiesResultDto as DetectNmrImpuritiesResult,
    DocxCompoundInputDto as DocxCompoundInput, DocxCompoundInputDto, DocxHrmsInputDto,
    DocxIrInputDto, DocxNmr1DInputDto, DocxNmrPeakInputDto, DocxOpticalRotationInputDto,
    DocxRfInputDto, ExportChemfigResultDto as ExportChemfigResult,
    ExportNmreDataResultDto as ExportNmreDataResult, ExportSiDocxRequestDto as ExportSiDocxRequest,
    ExportSiDocxResultDto as ExportSiDocxResult, MAX_1D_IPC_POINTS, MAX_IPC_PEAKS,
    NmreDataExportRequestDto as ExportNmreDataRequest, Peak1DInputDto as Peak1DInput,
};

/// Maximum compounds included in a single Supporting Information DOCX export.
pub const MAX_SI_COMPOUNDS: usize = 256;

/// Exports the active scene (or `req.scene_override`) as editable LaTeX `chemfig` or TikZ source.
pub fn run_export_chemfig(
    engine: &EngineCore,
    req: &ChemfigExportRequestDto,
) -> Result<ExportChemfigResultDto, String> {
    chem_export_chemfig_impl(&engine.scene, req)
}

/// Builds a FAIR NMReData v2.0 `.sdf` document in memory (stripping any filesystem write path).
pub fn run_export_nmredata(
    engine: &EngineCore,
    req: &NmreDataExportRequestDto,
) -> Result<ExportNmreDataResultDto, String> {
    let mut mem_req = req.clone();
    mem_req.path = None;
    chem_export_nmredata_impl(engine, &engine.v05, &mem_req)
}

/// Generates an OOXML Supporting Information `.docx` document in memory and returns both the
/// DTO and raw `.docx` bytes (stripping any filesystem write path).
pub fn run_export_si_docx(
    engine: &EngineCore,
    req: &ExportSiDocxRequestDto,
) -> Result<(ExportSiDocxResultDto, Vec<u8>), String> {
    let mut mem_req = req.clone();
    mem_req.output_path = None;
    let snap = StudyExportSnapshot::capture(engine);
    let dto = chem_export_si_docx_impl(&mem_req, Some(&snap))?;
    let bytes = dto
        .bytes_base64
        .as_deref()
        .ok_or_else(|| "SI DOCX export did not return bytes".to_owned())
        .and_then(|b64| {
            BASE64
                .decode(b64)
                .map_err(|e| format!("failed to decode SI DOCX bytes: {e}"))
        })?;
    Ok((dto, bytes))
}

/// Builds a peptide / DNA / RNA / modified oligonucleotide via the pure-Rust HELM engine.
pub fn run_build_helm_biopolymer(
    engine: &mut EngineCore,
    req: &BuildHelmRequestDto,
) -> Result<BiopolymerBuildDto, String> {
    chem_build_helm_biopolymer_impl(Some(engine), req)
}

/// Detects Fulmer (2010) 1D NMR trace solvent/reagent impurities.
pub fn run_detect_impurities(
    engine: &EngineCore,
    req: &DetectImpuritiesRequestDto,
) -> Result<DetectImpuritiesResultDto, String> {
    let ctx = extract_active_1d_impurity_context(engine);
    nmr_detect_impurities_impl(req, ctx.as_ref())
}

/// Performs bounded nonlinear least-squares 1D NMR line-shape deconvolution.
pub fn run_deconvolve_region(
    engine: &EngineCore,
    req: &DeconvRegionRequestDto,
) -> Result<DeconvResultDto, String> {
    let active = extract_active_1d_arrays(engine);
    nmr_deconvolve_region_impl(req, active.as_ref())
}

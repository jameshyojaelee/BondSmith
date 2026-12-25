//! Serde adapter DTOs, validation helpers, and wire mappers for BondSmith v1.1 IPC.
//!
//! All serialized request and response schemas match the finalized TypeScript wire contracts in:
//! - `apps/desktop/src/components/DftGiaoModal.tsx`
//! - `apps/desktop/src/components/AdductomicsModal.tsx`
//! - `apps/desktop/src/components/CaseVerificationModal.tsx`
//!
//! Request DTOs accept canonical `snake_case` plus resilient aliases where callers use alternate
//! spellings. All output types contain zero `unsafe`, zero non-finite floats, and clean `null`
//! serialization for optional channels.

use bondsmith_ai::case_referee::{
    HmbcScoreBreakdown, HrmsScoreBreakdown, HsqcScoreBreakdown, NoesyScoreBreakdown,
    Shift1DScoreBreakdown,
};
use bondsmith_ai::rdkit_gates::{
    CandidateProposal, CarbonMultiplicityCounts, CaseVerificationLoopReport, CriticDefect,
    DEFAULT_H1_INTEGRAL_TOL, DEFAULT_HRMS_PPM_TOL, DEFAULT_MAX_REPAIR_ROUNDS,
    DEFAULT_TARGET_SCORE, EvidenceTrail, Forward3dScore, Gate25Report, LoopRoundRecord,
    RepairDirective, VerifiedCandidateScore,
};
use nmr_dsp::dft_giao::{
    AtomBoltzmannShift, BoltzmannCoupling, BoltzmannDftNmrReport, ConformerPopulation,
    CustomDftLevel, DEFAULT_TEMPERATURE_K, DftDeckOutput, DftFunctionalPreset, DftSpectrumOptions,
    Dp4CandidateInput, Dp4Level, Dp4Options, Dp4ParameterSet, Dp4Report, EnergySource,
    ExperimentalShift, LinearScalingParams, NucleusErrorStats, QmAtom, QmConformerGeometry,
    QmEngine, QmNucleus, ScalingProvenance, SimulatedDftSpectrum1D, SimulatedSignal, SolventModel,
    TmsShielding,
};
use nmr_dsp::forward_nmr_3d::{
    AromaticRing3D, AtomShift3DPrediction, Coupling3DPrediction, External3dNmrResponse,
    ForwardNmr3DReport, Nucleus3D,
};
use serde::{Deserialize, Serialize};
use spectra_io::adductome::{
    AdductConfidenceTier, AdductMechanism, AdductPanelKind, DiagnosticRuleKind, EsiChargeState,
    MAX_ISOTOPE_OFFSET, MatchedMs2Diagnostic,
};
use spectra_io::mzml::Polarity;

use crate::v05_dto::{CaseEvidenceCitationWireDto, solvent_canonical_label};

/// Maximum batch byte budget accepted by `nmr_parse_dft_boltzmann` (`64 MiB`).
pub const MAX_DFT_BATCH_BYTES: usize = 64 * 1024 * 1024;

/// Allowed output file extensions for `nmr_save_dft_deck_file` (case-insensitive).
pub const ALLOWED_DFT_DECK_EXTENSIONS: &[&str] = &["inp", "gjf", "com", "xyz", "txt"];

/// Maximum number of conformers accepted by `nmr_predict_3d_forward`.
pub const MAX_FORWARD_3D_IPC_CONFORMERS: usize = 64;

/// Maximum observed peaks per NMR modality accepted by `ai_verify_structure_25_gates`.
pub const MAX_CASE_OBSERVED_PEAKS: usize = 2_048;

const fn default_multiplicity() -> u32 {
    1
}

const fn default_nprocs() -> u32 {
    4
}

const fn default_maxcore_mb() -> u32 {
    2_000
}

fn default_dft_nuclei() -> Vec<QmNucleus> {
    vec![QmNucleus::H1, QmNucleus::C13]
}

const fn default_temperature_k() -> f64 {
    DEFAULT_TEMPERATURE_K
}

const fn default_stoichiometry() -> u8 {
    1
}

const fn default_max_isotope_offset() -> usize {
    MAX_ISOTOPE_OFFSET
}

const fn default_ms1_ppm_tol() -> f64 {
    5.0
}

const fn default_ms2_ppm_tol() -> f64 {
    10.0
}

const fn default_min_isotope_cosine() -> f64 {
    spectra_io::mzml::DEFAULT_MIN_ISOTOPE_COSINE
}

const fn default_true() -> bool {
    true
}

const fn default_hrms_ppm_tol() -> f64 {
    DEFAULT_HRMS_PPM_TOL
}

const fn default_max_rounds() -> usize {
    DEFAULT_MAX_REPAIR_ROUNDS
}

const fn default_target_score() -> f64 {
    DEFAULT_TARGET_SCORE
}

const fn default_h1_integral_tol() -> f64 {
    DEFAULT_H1_INTEGRAL_TOL
}

// =============================================================================
// 1. DFT-GIAO Deck Generation, Saving, Boltzmann Averaging & DP4+ DTOs
// =============================================================================

/// User-defined DFT level DTO matching `CustomDftLevelDto` in `DftGiaoModal.tsx`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct CustomDftLevelDto {
    pub functional: String,
    pub basis: String,
    #[serde(default)]
    pub solvent: Option<String>,
    #[serde(default, alias = "solventModel")]
    pub solvent_model: Option<SolventModel>,
}

impl CustomDftLevelDto {
    /// Converts into [`CustomDftLevel`], honoring an optional fallback solvent model.
    #[must_use]
    pub fn into_core(self, fallback_model: Option<SolventModel>) -> CustomDftLevel {
        CustomDftLevel {
            functional: self.functional,
            basis: self.basis,
            solvent: self
                .solvent
                .map(|s| s.trim().to_owned())
                .filter(|s| !s.is_empty()),
            solvent_model: self
                .solvent_model
                .or(fallback_model)
                .unwrap_or(SolventModel::Smd),
        }
    }
}

/// Request DTO for `nmr_generate_dft_deck` matching `DftGiaoDeckRequest` in `DftGiaoModal.tsx`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DftGiaoDeckRequestDto {
    #[serde(default, alias = "compound_name", alias = "compoundName")]
    pub title: String,
    #[serde(default)]
    pub smiles: Option<String>,
    pub engine: QmEngine,
    #[serde(default)]
    pub preset: DftFunctionalPreset,
    #[serde(default, alias = "customLevel")]
    pub custom_level: Option<CustomDftLevelDto>,
    #[serde(default, alias = "solventModel")]
    pub solvent_model: Option<SolventModel>,
    #[serde(default)]
    pub atoms: Option<Vec<QmAtom>>,
    #[serde(default)]
    pub conformers: Option<Vec<QmConformerGeometry>>,
    #[serde(default)]
    pub charge: i32,
    #[serde(default = "default_multiplicity")]
    pub multiplicity: u32,
    #[serde(default = "default_nprocs")]
    pub nprocs: u32,
    #[serde(
        default = "default_maxcore_mb",
        alias = "memory_mb",
        alias = "memoryMb",
        alias = "maxcoreMb"
    )]
    pub maxcore_mb: u32,
    #[serde(
        default,
        alias = "calculate_couplings",
        alias = "calculateCouplings",
        alias = "computeJCouplings"
    )]
    pub compute_j_couplings: bool,
    #[serde(default = "default_dft_nuclei")]
    pub nuclei: Vec<QmNucleus>,
    #[serde(default, alias = "extraKeywords")]
    pub extra_keywords: Vec<String>,
    #[serde(default, alias = "boltzmannWindowKcal")]
    pub boltzmann_window_kcal: Option<f64>,
    #[serde(default, alias = "maxConformers", alias = "max_confs")]
    pub max_conformers: Option<usize>,
    #[serde(default, alias = "conformerIndex")]
    pub conformer_index: Option<usize>,
}

/// Response DTO for `nmr_generate_dft_deck` matching `DftGiaoDeckResponse` in `DftGiaoModal.tsx`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct DftGiaoDeckResponseDto {
    pub ok: bool,
    pub decks: Vec<DftDeckOutput>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub warnings: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub error: Option<String>,
}

/// Request DTO for `nmr_save_dft_deck_file`.
///
/// Supports both explicit `{ output_path, content }` payloads and `DftGiaoSaveDeckRequest`
/// (`{ engine, file_name, file_extension, deck }`) as well as spread payloads carrying both
/// `output_path` and `file_name` without triggering duplicate-field serde errors.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct DftGiaoSaveDeckRequestDto {
    #[serde(default, alias = "outputPath", alias = "path")]
    pub output_path: Option<String>,
    #[serde(default, alias = "fileName")]
    pub file_name: Option<String>,
    #[serde(default)]
    pub content: Option<String>,
    #[serde(default)]
    pub deck: Option<String>,
    #[serde(default)]
    pub engine: Option<QmEngine>,
    #[serde(default, alias = "fileExtension")]
    pub file_extension: Option<String>,
}

impl DftGiaoSaveDeckRequestDto {
    /// Returns the preferred output path (`output_path`, falling back to `file_name`).
    #[must_use]
    pub fn resolved_path(&self) -> Option<&str> {
        self.output_path
            .as_deref()
            .filter(|s| !s.is_empty())
            .or_else(|| self.file_name.as_deref().filter(|s| !s.is_empty()))
    }

    /// Returns the preferred deck body (`content`, falling back to `deck`).
    #[must_use]
    pub fn resolved_content(&self) -> Option<&str> {
        self.content.as_deref().or(self.deck.as_deref())
    }
}

/// Response DTO for `nmr_save_dft_deck_file` matching `DftGiaoSaveReceipt` in `DftGiaoModal.tsx`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct DftGiaoSaveReceiptDto {
    pub ok: bool,
    pub cancelled: bool,
    pub saved_path: Option<String>,
    pub bytes_written: usize,
    pub message: Option<String>,
}

/// Single conformer QM output entry matching `DftGiaoConformerInput` in `DftGiaoModal.tsx`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct DftGiaoConformerInputDto {
    #[serde(default, alias = "conformerId")]
    pub conformer_id: Option<String>,
    #[serde(default)]
    pub label: String,
    pub content: String,
    #[serde(default)]
    pub engine: Option<QmEngine>,
}

/// Wire scaling provenance aligned 1:1 with `ScalingProvenanceId` in `DftGiaoModal.tsx`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ScalingProvenanceDto {
    PublishedFit,
    NearestLevelTransfer,
    AbsoluteShieldingScale,
    #[serde(rename = "user_override", alias = "user_supplied")]
    UserOverride,
}

impl From<ScalingProvenance> for ScalingProvenanceDto {
    fn from(p: ScalingProvenance) -> Self {
        match p {
            ScalingProvenance::PublishedFit => Self::PublishedFit,
            ScalingProvenance::NearestLevelTransfer => Self::NearestLevelTransfer,
            ScalingProvenance::AbsoluteShieldingScale => Self::AbsoluteShieldingScale,
            ScalingProvenance::UserSupplied => Self::UserOverride,
        }
    }
}

impl From<ScalingProvenanceDto> for ScalingProvenance {
    fn from(p: ScalingProvenanceDto) -> Self {
        match p {
            ScalingProvenanceDto::PublishedFit => Self::PublishedFit,
            ScalingProvenanceDto::NearestLevelTransfer => Self::NearestLevelTransfer,
            ScalingProvenanceDto::AbsoluteShieldingScale => Self::AbsoluteShieldingScale,
            ScalingProvenanceDto::UserOverride => Self::UserSupplied,
        }
    }
}

/// Wire linear scaling parameters matching `LinearScalingParamsDto` in `DftGiaoModal.tsx`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LinearScalingParamsDto {
    pub nucleus: QmNucleus,
    pub slope: f64,
    pub intercept: f64,
    #[serde(default)]
    pub reference_compound: String,
    #[serde(default = "default_user_override_provenance")]
    pub provenance: ScalingProvenanceDto,
    #[serde(default)]
    pub source: String,
}

const fn default_user_override_provenance() -> ScalingProvenanceDto {
    ScalingProvenanceDto::UserOverride
}

impl From<LinearScalingParams> for LinearScalingParamsDto {
    fn from(p: LinearScalingParams) -> Self {
        Self {
            nucleus: p.nucleus,
            slope: p.slope,
            intercept: p.intercept,
            reference_compound: p.reference_compound,
            provenance: p.provenance.into(),
            source: p.source,
        }
    }
}

impl From<LinearScalingParamsDto> for LinearScalingParams {
    fn from(p: LinearScalingParamsDto) -> Self {
        Self {
            nucleus: p.nucleus,
            slope: p.slope,
            intercept: p.intercept,
            reference_compound: if p.reference_compound.trim().is_empty() {
                "TMS".to_owned()
            } else {
                p.reference_compound
            },
            provenance: p.provenance.into(),
            source: if p.source.trim().is_empty() {
                "user override".to_owned()
            } else {
                p.source
            },
        }
    }
}

/// Request DTO for `nmr_parse_dft_boltzmann` matching `DftGiaoParseRequest` in `DftGiaoModal.tsx`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DftGiaoParseRequestDto {
    #[serde(alias = "conformerOutputs", alias = "conformers")]
    pub conformer_outputs: Vec<DftGiaoConformerInputDto>,
    #[serde(default)]
    pub engine: Option<QmEngine>,
    #[serde(default)]
    pub preset: DftFunctionalPreset,
    #[serde(default = "default_temperature_k", alias = "temperatureK")]
    pub temperature_k: f64,
    #[serde(default, alias = "maxRelEnergyKcalMol")]
    pub max_rel_energy_kcal_mol: Option<f64>,
    #[serde(default, alias = "energySource")]
    pub energy_source: EnergySource,
    #[serde(default, alias = "symmetryGroups")]
    pub symmetry_groups: Vec<Vec<usize>>,
    #[serde(default)]
    pub nuclei: Vec<QmNucleus>,
    #[serde(
        default,
        alias = "customScaling",
        alias = "scaling_overrides",
        alias = "scalingOverrides"
    )]
    pub custom_scaling: Vec<LinearScalingParamsDto>,
    #[serde(default, alias = "experimentalShifts")]
    pub experimental_shifts: Vec<ExperimentalShift>,
    #[serde(default, alias = "solventModel")]
    pub solvent_model: Option<SolventModel>,
    #[serde(default, alias = "simulateOptions")]
    pub simulate_options: Option<DftSpectrumOptions>,
}

/// Simulated 1D DFT spectrum payload returned when `simulate_options` is provided.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SimulatedDftSpectrum1DDto {
    pub nucleus: QmNucleus,
    pub bf_mhz: f64,
    pub ppm_axis: Vec<f64>,
    pub intensity: Vec<f64>,
    pub max_intensity: f64,
    pub signals: Vec<SimulatedSignal>,
    pub warnings: Vec<String>,
}

impl From<SimulatedDftSpectrum1D> for SimulatedDftSpectrum1DDto {
    fn from(s: SimulatedDftSpectrum1D) -> Self {
        Self {
            nucleus: s.nucleus,
            bf_mhz: s.bf_mhz,
            ppm_axis: s.ppm,
            intensity: s.intensity,
            max_intensity: s.max_intensity,
            signals: s.signals,
            warnings: s.warnings,
        }
    }
}

/// Response DTO for `nmr_parse_dft_boltzmann` matching `DftGiaoBoltzmannResult` in `DftGiaoModal.tsx`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DftGiaoBoltzmannResultDto {
    pub ok: bool,
    pub preset: DftFunctionalPreset,
    pub temperature_k: f64,
    pub energy_source: Option<EnergySource>,
    pub conformers: Vec<ConformerPopulation>,
    pub shifts: Vec<AtomBoltzmannShift>,
    pub couplings: Vec<BoltzmannCoupling>,
    pub scaling: Vec<LinearScalingParamsDto>,
    pub error_stats: Vec<NucleusErrorStats>,
    pub warnings: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub simulated_spectrum: Option<SimulatedDftSpectrum1DDto>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub error: Option<String>,
}

impl DftGiaoBoltzmannResultDto {
    /// Adapts a core [`BoltzmannDftNmrReport`] plus optional simulated spectrum into the wire DTO.
    #[must_use]
    pub fn from_report(
        report: BoltzmannDftNmrReport,
        simulated_spectrum: Option<SimulatedDftSpectrum1D>,
    ) -> Self {
        Self {
            ok: true,
            preset: report.preset,
            temperature_k: report.temperature_k,
            energy_source: report.energy_source,
            conformers: report.conformers,
            shifts: report.shifts,
            couplings: report.couplings,
            scaling: report.scaling.into_iter().map(Into::into).collect(),
            error_stats: report.error_stats,
            warnings: report.warnings,
            simulated_spectrum: simulated_spectrum.map(Into::into),
            error: None,
        }
    }
}

/// Options DTO for `nmr_score_dp4_plus` matching `Dp4OptionsDto` in `DftGiaoModal.tsx`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Dp4OptionsDto {
    #[serde(default)]
    pub level: Dp4Level,
    #[serde(default, alias = "customParameters")]
    pub custom_parameters: Option<Dp4ParameterSet>,
    #[serde(default, alias = "tms_shielding", alias = "tmsShielding")]
    pub tms: Option<TmsShielding>,
    #[serde(default, alias = "shieldingPreset")]
    pub shielding_preset: Option<DftFunctionalPreset>,
    #[serde(default, alias = "shieldingLevel")]
    pub shielding_level: Option<Dp4Level>,
    #[serde(default, alias = "includeUnscaled")]
    pub include_unscaled: Option<bool>,
    #[serde(default, alias = "includeScaled")]
    pub include_scaled: Option<bool>,
}

impl From<&Dp4OptionsDto> for Dp4Options {
    fn from(dto: &Dp4OptionsDto) -> Self {
        Self {
            level: dto.level,
            custom_parameters: dto.custom_parameters.clone(),
            tms: dto.tms,
            shielding_preset: dto.shielding_preset,
            shielding_level: dto.shielding_level,
        }
    }
}

/// Request DTO for `nmr_score_dp4_plus` matching `DftGiaoDp4PlusRequest` in `DftGiaoModal.tsx`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DftGiaoDp4PlusRequestDto {
    pub candidates: Vec<Dp4CandidateInput>,
    #[serde(default)]
    pub options: Dp4OptionsDto,
}

/// Response DTO for `nmr_score_dp4_plus` matching `DftGiaoDp4PlusResult` in `DftGiaoModal.tsx`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DftGiaoDp4PlusResultDto {
    pub ok: bool,
    pub report: Option<Dp4Report>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub error: Option<String>,
}

// =============================================================================
// 2. 3D Forward NMR Prediction DTOs
// =============================================================================

/// Explicit 3D atom node for `nmr_predict_3d_forward` matching `Atom3DNodeDto` in `client.ts`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ForwardNmr3DAtomDto {
    #[serde(default)]
    pub id: Option<u64>,
    #[serde(alias = "symbol")]
    pub element: String,
    #[serde(default, alias = "formalCharge")]
    pub formal_charge: i8,
}

/// Explicit 3D covalent bond edge for `nmr_predict_3d_forward` matching `Bond3DEdgeInputDto`
/// in `client.ts`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct ForwardNmr3DBondDto {
    #[serde(alias = "beginIdx")]
    pub begin_idx: usize,
    #[serde(alias = "endIdx")]
    pub end_idx: usize,
    pub order: u8,
}

/// Explicit 3D conformer geometry frame for `nmr_predict_3d_forward` matching
/// `Conformer3DFrameDto` in `client.ts` plus `coords_angstrom`/`weight`/`energy_kcal_mol` aliases.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ForwardNmr3DConformerDto {
    #[serde(
        alias = "coords_angstrom",
        alias = "coordsAngstrom",
        alias = "coordinatesAngstrom"
    )]
    pub coordinates_angstrom: Vec<[f64; 3]>,
    #[serde(default, alias = "weight", alias = "boltzmannWeight")]
    pub boltzmann_weight: Option<f64>,
    #[serde(
        default,
        alias = "energy_kcal_mol",
        alias = "energyKcalMol",
        alias = "relEnergyKcalMol"
    )]
    pub rel_energy_kcal_mol: Option<f64>,
}

/// Request DTO for `nmr_predict_3d_forward` matching `ForwardNmr3DRequestDto` in `client.ts`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct ForwardNmr3DRequestDto {
    #[serde(default)]
    pub smiles: Option<String>,
    #[serde(default, alias = "sidecarUrl")]
    pub sidecar_url: Option<String>,
    #[serde(default, alias = "maxConformers", alias = "max_confs", alias = "maxConfs")]
    pub max_conformers: Option<usize>,
    #[serde(default)]
    pub seed: Option<u32>,
    #[serde(default)]
    pub atoms: Option<Vec<ForwardNmr3DAtomDto>>,
    #[serde(default)]
    pub bonds: Option<Vec<ForwardNmr3DBondDto>>,
    #[serde(default)]
    pub conformers: Option<Vec<ForwardNmr3DConformerDto>>,
    #[serde(default, alias = "temperatureK")]
    pub temperature_k: Option<f64>,
    #[serde(default)]
    pub solvent: Option<String>,
    #[serde(default)]
    pub nuclei: Option<Vec<Nucleus3D>>,
    #[serde(default, alias = "includeCouplings")]
    pub include_couplings: Option<bool>,
    #[serde(default, alias = "includePerConformer")]
    pub include_per_conformer: Option<bool>,
    #[serde(default, alias = "timeoutMs")]
    pub timeout_ms: Option<u64>,
}

/// Response DTO for `nmr_predict_3d_forward` emitting all core report fields flat at the top
/// level to match `ForwardNmr3DReportDto` in `client.ts` and `tauri_mock.js` 1:1.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ForwardNmr3DResponseDto {
    pub ok: bool,
    pub smiles: String,
    pub conformer_count: usize,
    pub method: String,
    pub used_rdkit: bool,
    pub force_field: String,
    pub used_sidecar: bool,
    pub sidecar: Option<External3dNmrResponse>,
    pub sidecar_error: Option<String>,
    pub elapsed_ms: f64,
    pub solvent: String,
    pub temperature_k: f64,
    pub conformer_weights: Vec<f64>,
    pub shifts: Vec<AtomShift3DPrediction>,
    pub couplings: Vec<Coupling3DPrediction>,
    pub aromatic_rings: Vec<AromaticRing3D>,
    pub warnings: Vec<String>,
}

impl ForwardNmr3DResponseDto {
    /// Builds a flat wire response DTO from a core [`ForwardNmr3DReport`] and execution metadata,
    /// formatting `solvent` with its canonical NMR label (e.g. `"CDCl3"`, `"DMSO-d6"`, `"D2O"`).
    #[allow(clippy::too_many_arguments)]
    #[must_use]
    pub fn from_report(
        smiles: String,
        conformer_count: usize,
        method: String,
        used_rdkit: bool,
        force_field: String,
        report: ForwardNmr3DReport,
        sidecar: Option<External3dNmrResponse>,
        sidecar_error: Option<String>,
        elapsed_ms: f64,
    ) -> Self {
        let used_sidecar = sidecar.is_some();
        Self {
            ok: true,
            smiles,
            conformer_count,
            method,
            used_rdkit,
            force_field,
            used_sidecar,
            sidecar,
            sidecar_error,
            elapsed_ms,
            solvent: solvent_canonical_label(report.solvent).to_owned(),
            temperature_k: report.temperature_k,
            conformer_weights: report.conformer_weights,
            shifts: report.shifts,
            couplings: report.couplings,
            aromatic_rings: report.aromatic_rings,
            warnings: report.warnings,
        }
    }
}

// =============================================================================
// 3. LC-HRMS/MS Adductomics Builder & .mzML Screener DTOs
// =============================================================================

/// Lowercase ionization polarity matching `AdductPolarity` in `AdductomicsModal.tsx`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AdductPolarityDto {
    #[default]
    #[serde(alias = "Positive", alias = "pos")]
    Positive,
    #[serde(alias = "Negative", alias = "neg")]
    Negative,
    #[serde(alias = "Unknown")]
    Unknown,
}

impl From<Polarity> for AdductPolarityDto {
    fn from(p: Polarity) -> Self {
        match p {
            Polarity::Positive => Self::Positive,
            Polarity::Negative => Self::Negative,
            Polarity::Unknown => Self::Unknown,
        }
    }
}

impl From<AdductPolarityDto> for Polarity {
    fn from(p: AdductPolarityDto) -> Self {
        match p {
            AdductPolarityDto::Positive => Self::Positive,
            AdductPolarityDto::Negative => Self::Negative,
            AdductPolarityDto::Unknown => Self::Unknown,
        }
    }
}

/// Wire adduct mechanism slug matching `AdductMechanismId` in `AdductomicsModal.tsx`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AdductMechanismIdDto {
    #[default]
    #[serde(alias = "MichaelAddition")]
    MichaelAddition,
    #[serde(alias = "EpoxideRingOpening")]
    EpoxideRingOpening,
    #[serde(alias = "SchiffBaseImine", alias = "schiff_base_imine")]
    SchiffBase,
    #[serde(alias = "AcylationEsterification", alias = "acylation_esterification")]
    Acylation,
    #[serde(alias = "Sn2Alkylation")]
    Sn2Alkylation,
    #[serde(alias = "Crosslink", alias = "leaving_group_crosslink")]
    Crosslink,
}

impl From<&AdductMechanism> for AdductMechanismIdDto {
    fn from(m: &AdductMechanism) -> Self {
        match m {
            AdductMechanism::MichaelAddition => Self::MichaelAddition,
            AdductMechanism::EpoxideRingOpening => Self::EpoxideRingOpening,
            AdductMechanism::SchiffBaseImine => Self::SchiffBase,
            AdductMechanism::AcylationEsterification { .. } => Self::Acylation,
            AdductMechanism::Sn2Alkylation { .. } => Self::Sn2Alkylation,
            AdductMechanism::Crosslink { .. } => Self::Crosslink,
        }
    }
}

/// Wire ESI charge state code matching `EsiChargeStateId` in `AdductomicsModal.tsx`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum EsiChargeStateIdDto {
    #[serde(rename = "MH+", alias = "[M+H]+", alias = "M+H")]
    MhPlus,
    #[serde(rename = "M2H2+", alias = "[M+2H]2+", alias = "M+2H")]
    M2h2Plus,
    #[serde(rename = "M3H3+", alias = "[M+3H]3+", alias = "M+3H")]
    M3h3Plus,
    #[serde(rename = "M4H4+", alias = "[M+4H]4+", alias = "M+4H")]
    M4h4Plus,
    #[serde(rename = "M5H5+", alias = "[M+5H]5+", alias = "M+5H")]
    M5h5Plus,
    #[serde(rename = "M6H6+", alias = "[M+6H]6+", alias = "M+6H")]
    M6h6Plus,
    #[serde(rename = "MNa+", alias = "[M+Na]+", alias = "M+Na")]
    MNaPlus,
    #[serde(rename = "M-H-", alias = "[M-H]-", alias = "M-H")]
    MMinusH,
}

impl EsiChargeStateIdDto {
    /// Converts to the core [`EsiChargeState`] enum.
    #[must_use]
    pub const fn to_core(self) -> EsiChargeState {
        match self {
            Self::MhPlus => EsiChargeState::Protonated(1),
            Self::M2h2Plus => EsiChargeState::Protonated(2),
            Self::M3h3Plus => EsiChargeState::Protonated(3),
            Self::M4h4Plus => EsiChargeState::Protonated(4),
            Self::M5h5Plus => EsiChargeState::Protonated(5),
            Self::M6h6Plus => EsiChargeState::Protonated(6),
            Self::MNaPlus => EsiChargeState::Sodiated,
            Self::MMinusH => EsiChargeState::Deprotonated,
        }
    }

    /// Converts from a core [`EsiChargeState`] (returns `None` for neutral or out-of-range states).
    #[must_use]
    pub const fn from_core(cs: EsiChargeState) -> Option<Self> {
        match cs {
            EsiChargeState::Protonated(1) => Some(Self::MhPlus),
            EsiChargeState::Protonated(2) => Some(Self::M2h2Plus),
            EsiChargeState::Protonated(3) => Some(Self::M3h3Plus),
            EsiChargeState::Protonated(4) => Some(Self::M4h4Plus),
            EsiChargeState::Protonated(5) => Some(Self::M5h5Plus),
            EsiChargeState::Protonated(6) => Some(Self::M6h6Plus),
            EsiChargeState::Sodiated => Some(Self::MNaPlus),
            EsiChargeState::Deprotonated => Some(Self::MMinusH),
            EsiChargeState::Neutral | EsiChargeState::Protonated(_) => None,
        }
    }
}

/// Request DTO for `ms_build_covalent_adduct` matching `AdductBuildRequest` in `AdductomicsModal.tsx`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct AdductBuildRequestDto {
    #[serde(alias = "nucleophileId")]
    pub nucleophile_id: String,
    #[serde(default, alias = "nucleophileLabel")]
    pub nucleophile_label: Option<String>,
    #[serde(default, alias = "customNucleophileFormula")]
    pub custom_nucleophile_formula: Option<String>,
    #[serde(alias = "electrophileId")]
    pub electrophile_id: String,
    #[serde(default, alias = "electrophileLabel")]
    pub electrophile_label: Option<String>,
    #[serde(default, alias = "customElectrophileFormula")]
    pub custom_electrophile_formula: Option<String>,
    #[serde(default)]
    pub mechanism: Option<AdductMechanismIdDto>,
    #[serde(default, alias = "leavingGroup", alias = "bridging_loss")]
    pub leaving_group: Option<String>,
    #[serde(default = "default_stoichiometry")]
    pub stoichiometry: u8,
    #[serde(default = "default_max_isotope_offset", alias = "maxIsotopeOffset")]
    pub max_isotope_offset: usize,
    #[serde(default, alias = "chargeStates")]
    pub charge_states: Option<Vec<EsiChargeStateIdDto>>,
}

/// Multi-charge ESI ladder row matching `AdductEsiIonDto` in `AdductomicsModal.tsx`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AdductEsiIonDto {
    pub charge_state: EsiChargeStateIdDto,
    pub adduct_label: String,
    pub polarity: AdductPolarityDto,
    pub charge: i8,
    pub mz: f64,
}

/// Simulated isotope envelope peak matching `AdductIsotopePeakDto` in `AdductomicsModal.tsx`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AdductIsotopePeakDto {
    pub nominal_offset: i16,
    pub offset_label: String,
    pub mz: f64,
    pub relative_intensity: f64,
    pub probability: f64,
}

/// Diagnostic MS/MS fragment rule matching `AdductDiagnosticFragmentDto` in `AdductomicsModal.tsx`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AdductDiagnosticFragmentDto {
    pub label: String,
    pub kind: DiagnosticRuleKind,
    pub target_da_or_mz: f64,
    pub polarity: AdductPolarityDto,
    pub is_signature: bool,
    pub formula_loss_or_ion: Option<String>,
    pub diagnostic_note: String,
}

/// Response DTO for `ms_build_covalent_adduct` matching `AdductBuildResult` in `AdductomicsModal.tsx`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AdductBuildResultDto {
    pub ok: bool,
    pub adduct_id: String,
    pub display_name: String,
    pub nucleophile_id: String,
    pub nucleophile_label: String,
    pub electrophile_id: String,
    pub electrophile_label: String,
    pub stoichiometry: u8,
    pub mechanism: AdductMechanismIdDto,
    pub mechanism_label: String,
    pub adduct_formula_hill: String,
    pub delta_mass_da: f64,
    pub monoisotopic_neutral_mass: f64,
    pub average_molecular_weight: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub smiles: Option<String>,
    pub esi_ladder: Vec<AdductEsiIonDto>,
    pub isotope_envelope: Vec<AdductIsotopePeakDto>,
    pub diagnostic_fragments: Vec<AdductDiagnosticFragmentDto>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub warnings: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub error: Option<String>,
}

/// Screening panel target row matching `AdductPanelTargetDto` in `AdductomicsModal.tsx`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AdductPanelTargetDto {
    #[serde(default)]
    pub target_id: String,
    #[serde(default)]
    pub name: String,
    #[serde(default)]
    pub source_panel: Option<String>,
    #[serde(default)]
    pub nucleophile_id: String,
    #[serde(default)]
    pub nucleophile_label: String,
    #[serde(default)]
    pub electrophile_id: String,
    #[serde(default)]
    pub electrophile_label: String,
    #[serde(default)]
    pub mechanism: Option<AdductMechanismIdDto>,
    #[serde(default)]
    pub leaving_group: Option<String>,
    #[serde(default)]
    pub formula_hill: String,
    #[serde(default)]
    pub monoisotopic_neutral_mass: Option<f64>,
    #[serde(default)]
    pub target_mz_pos: Option<f64>,
    #[serde(default)]
    pub target_mz_neg: Option<f64>,
    #[serde(default)]
    pub diagnostic_neutral_losses_da: Vec<f64>,
    #[serde(default)]
    pub diagnostic_product_ions_mz: Vec<f64>,
    #[serde(default = "default_true")]
    pub enabled: bool,
}

/// Request DTO for `ms_screen_mzml_adducts` matching `AdductScreenRequest` in `AdductomicsModal.tsx`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AdductScreenRequestDto {
    #[serde(default, alias = "mzmlPath")]
    pub mzml_path: Option<String>,
    #[serde(default)]
    pub polarity: AdductPolarityDto,
    #[serde(
        default = "default_ms1_ppm_tol",
        alias = "ms1_tol_ppm",
        alias = "ms1PpmTol"
    )]
    pub ms1_ppm_tol: f64,
    #[serde(
        default = "default_ms2_ppm_tol",
        alias = "ms2_tol_ppm",
        alias = "ms2PpmTol"
    )]
    pub ms2_ppm_tol: f64,
    #[serde(default = "default_min_isotope_cosine", alias = "minIsotopeCosine")]
    pub min_isotope_cosine: f64,
    #[serde(default, alias = "rtWindowMin")]
    pub rt_window_min: Option<f64>,
    #[serde(default, alias = "precursorIsolationDa")]
    pub precursor_isolation_da: Option<f64>,
    #[serde(default, alias = "minMs1Intensity")]
    pub min_ms1_intensity: Option<f64>,
    #[serde(default, alias = "minMs2Intensity")]
    pub min_ms2_intensity: Option<f64>,
    #[serde(default, alias = "chargeStates")]
    pub charge_states: Option<Vec<EsiChargeStateIdDto>>,
    #[serde(default, alias = "panelId")]
    pub panel_id: Option<AdductPanelKind>,
    #[serde(default)]
    pub targets: Vec<AdductPanelTargetDto>,
    #[serde(default, alias = "customTargets")]
    pub custom_targets: Vec<AdductPanelTargetDto>,
}

/// Matched MS/MS diagnostic peak matching `MatchedMs2DiagnosticDto` in `AdductomicsModal.tsx`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MatchedMs2DiagnosticDto {
    pub rule_label: String,
    pub kind: DiagnosticRuleKind,
    pub is_signature: bool,
    pub expected_da_or_mz: f64,
    pub observed_da_or_mz: f64,
    pub error_ppm: f64,
}

impl From<MatchedMs2Diagnostic> for MatchedMs2DiagnosticDto {
    fn from(m: MatchedMs2Diagnostic) -> Self {
        Self {
            rule_label: m.rule_label,
            kind: m.kind,
            is_signature: m.is_signature,
            expected_da_or_mz: m.expected_da_or_mz,
            observed_da_or_mz: m.observed_da_or_mz,
            error_ppm: m.error_ppm,
        }
    }
}

/// Ranked `.mzML` adduct screening hit matching `AdductScreenHitDto` in `AdductomicsModal.tsx`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AdductScreenHitDto {
    pub hit_id: String,
    pub target_id: String,
    pub adduct_name: String,
    pub adduct_formula_hill: String,
    pub charge_label: String,
    pub confidence_tier: AdductConfidenceTier,
    pub apex_rt_min: f64,
    pub theoretical_mz: f64,
    pub observed_mz: f64,
    pub ms1_error_ppm: f64,
    pub isotope_cosine: f64,
    pub apex_intensity: f64,
    pub matched_ms2_diagnostics: Vec<MatchedMs2DiagnosticDto>,
    pub polarity: AdductPolarityDto,
}

/// Response DTO for `ms_screen_mzml_adducts` matching `AdductScreenResult` in `AdductomicsModal.tsx`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AdductScreenResultDto {
    pub ok: bool,
    pub mzml_path: Option<String>,
    pub polarity: AdductPolarityDto,
    pub candidates_screened: usize,
    pub elapsed_ms: f64,
    pub ms1_scan_count: usize,
    pub ms2_scan_count: usize,
    pub tier1_confirmed_count: usize,
    pub tier2_putative_count: usize,
    pub tier3_ms1_only_count: usize,
    pub hits: Vec<AdductScreenHitDto>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub warnings: Vec<String>,
    pub summary: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub error: Option<String>,
    pub is_demo: bool,
    pub screened_ms1_ppm_tol: f64,
}

// =============================================================================
// 4. 25-Gate Deterministic CASE Verification DTOs
// =============================================================================

/// Observed NMR/MS evidence matching `CaseObservedEvidenceDto` in `CaseVerificationModal.tsx`.
///
/// Carries both the spectral evidence arrays and the modal's gate-policy options
/// (`expected_net_charge`, `allow_radicals`, `allow_multi_component`, `require_defined_stereo`,
/// `h1_integral_tolerance`) that `CaseVerificationModal.tsx` nests inside `req.observed`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct CaseObservedEvidenceDto {
    #[serde(default)]
    pub observed_1h_ppm: Vec<f64>,
    #[serde(default)]
    pub observed_13c_ppm: Vec<f64>,
    #[serde(default)]
    pub observed_hsqc: Vec<(f64, f64, bool)>,
    #[serde(default)]
    pub observed_hmbc: Vec<(f64, f64)>,
    #[serde(default)]
    pub observed_noesy: Vec<(f64, f64, String)>,
    #[serde(default)]
    pub observed_hrms_mh: Option<f64>,
    #[serde(default)]
    pub solvent: Option<String>,
    #[serde(default)]
    pub observed_carbon_multiplicities: Option<CarbonMultiplicityCounts>,
    #[serde(default)]
    pub observed_1h_integral_total: Option<f64>,
    #[serde(default)]
    pub h1_integral_tolerance: Option<f64>,
    #[serde(default)]
    pub observed_3j_hz: Vec<f64>,
    #[serde(default)]
    pub expected_net_charge: Option<i32>,
    #[serde(default)]
    pub allow_radicals: Option<bool>,
    #[serde(default)]
    pub allow_multi_component: Option<bool>,
    #[serde(default)]
    pub require_defined_stereo: Option<bool>,
}

/// Request DTO for `ai_verify_structure_25_gates` matching `CaseVerificationRequestDto` in
/// `CaseVerificationModal.tsx`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CaseVerificationRequestDto {
    pub candidates: Vec<CandidateProposal>,
    #[serde(default, alias = "targetFormula")]
    pub target_formula: Option<String>,
    #[serde(default, alias = "targetExactMassDa")]
    pub target_exact_mass_da: Option<f64>,
    #[serde(default = "default_hrms_ppm_tol", alias = "hrmsPpmTol")]
    pub hrms_ppm_tol: f64,
    #[serde(default = "default_max_rounds", alias = "maxRounds")]
    pub max_rounds: usize,
    #[serde(default = "default_target_score", alias = "targetScore")]
    pub target_score: f64,
    #[serde(default, alias = "minConfidenceMargin")]
    pub min_confidence_margin: f64,
    #[serde(default, alias = "useForwardNmr3d")]
    pub use_forward_nmr_3d: bool,
    #[serde(default, alias = "sidecarUrl")]
    pub sidecar_url: Option<String>,
    #[serde(default)]
    pub expected_net_charge: Option<i32>,
    #[serde(default)]
    pub allow_radicals: Option<bool>,
    #[serde(default)]
    pub allow_multi_component: Option<bool>,
    #[serde(default)]
    pub require_defined_stereo: Option<bool>,
    #[serde(default)]
    pub h1_integral_tolerance: Option<f64>,
    #[serde(default, alias = "observed_evidence")]
    pub observed: CaseObservedEvidenceDto,
}

impl CaseVerificationRequestDto {
    /// Resolves effective `expected_net_charge` (top-level overrides nested `observed`).
    #[must_use]
    pub fn effective_expected_net_charge(&self) -> i32 {
        self.expected_net_charge
            .or(self.observed.expected_net_charge)
            .unwrap_or(0)
    }

    /// Resolves effective `allow_radicals` (top-level overrides nested `observed`).
    #[must_use]
    pub fn effective_allow_radicals(&self) -> bool {
        self.allow_radicals
            .or(self.observed.allow_radicals)
            .unwrap_or(false)
    }

    /// Resolves effective `allow_multi_component` (top-level overrides nested `observed`).
    #[must_use]
    pub fn effective_allow_multi_component(&self) -> bool {
        self.allow_multi_component
            .or(self.observed.allow_multi_component)
            .unwrap_or(false)
    }

    /// Resolves effective `require_defined_stereo` (top-level overrides nested `observed`).
    #[must_use]
    pub fn effective_require_defined_stereo(&self) -> bool {
        self.require_defined_stereo
            .or(self.observed.require_defined_stereo)
            .unwrap_or(false)
    }

    /// Resolves effective `h1_integral_tolerance` (top-level overrides nested `observed`).
    #[must_use]
    pub fn effective_h1_integral_tolerance(&self) -> f64 {
        self.h1_integral_tolerance
            .or(self.observed.h1_integral_tolerance)
            .unwrap_or(default_h1_integral_tol())
    }
}

/// Wire candidate score matching `VerifiedCandidateScoreDto` in `CaseVerificationModal.tsx`,
/// normalizing 1D citation kinds to `"proton_1d"` and `"carbon_1d"`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VerifiedCandidateScoreDto {
    pub rank: usize,
    pub id: String,
    pub label: String,
    pub smiles: String,
    pub gate_report: Gate25Report,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub combined_score: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hrms: Option<HrmsScoreBreakdown>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub proton_1d: Option<Shift1DScoreBreakdown>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub carbon_13c: Option<Shift1DScoreBreakdown>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hsqc: Option<HsqcScoreBreakdown>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hmbc: Option<HmbcScoreBreakdown>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub noesy: Option<NoesyScoreBreakdown>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub forward_3d: Option<Forward3dScore>,
    #[serde(default)]
    pub citations: Vec<CaseEvidenceCitationWireDto>,
}

impl From<VerifiedCandidateScore> for VerifiedCandidateScoreDto {
    fn from(c: VerifiedCandidateScore) -> Self {
        Self {
            rank: c.rank,
            id: c.id,
            label: c.label,
            smiles: c.smiles,
            gate_report: c.gate_report,
            combined_score: c.combined_score,
            hrms: c.hrms,
            proton_1d: c.proton_1d,
            carbon_13c: c.carbon_13c,
            hsqc: c.hsqc,
            hmbc: c.hmbc,
            noesy: c.noesy,
            forward_3d: c.forward_3d,
            citations: c.citations.into_iter().map(Into::into).collect(),
        }
    }
}

/// Wire round record matching `LoopRoundRecordDto` in `CaseVerificationModal.tsx`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LoopRoundRecordDto {
    pub round: usize,
    pub candidates: Vec<VerifiedCandidateScoreDto>,
    pub defects: Vec<CriticDefect>,
    pub directives: Vec<RepairDirective>,
}

impl From<LoopRoundRecord> for LoopRoundRecordDto {
    fn from(r: LoopRoundRecord) -> Self {
        Self {
            round: r.round,
            candidates: r.candidates.into_iter().map(Into::into).collect(),
            defects: r.defects,
            directives: r.directives,
        }
    }
}

/// Wire report matching `CaseVerificationLoopReportDto` in `CaseVerificationModal.tsx`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CaseVerificationLoopReportDto {
    pub rounds: Vec<LoopRoundRecordDto>,
    pub ranked_candidates: Vec<VerifiedCandidateScoreDto>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stop_reason: Option<String>,
    pub evidence_trail: EvidenceTrail,
    pub markdown_summary: String,
}

impl From<CaseVerificationLoopReport> for CaseVerificationLoopReportDto {
    fn from(r: CaseVerificationLoopReport) -> Self {
        Self {
            rounds: r.rounds.into_iter().map(Into::into).collect(),
            ranked_candidates: r.ranked_candidates.into_iter().map(Into::into).collect(),
            stop_reason: r.stop_reason,
            evidence_trail: r.evidence_trail,
            markdown_summary: r.markdown_summary,
        }
    }
}

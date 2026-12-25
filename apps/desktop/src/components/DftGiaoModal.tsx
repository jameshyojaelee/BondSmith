import React, { useCallback, useEffect, useId, useMemo, useRef, useState } from "react";
import { useModalFocusTrap } from "../hooks/useModalFocusTrap";

// ---------------------------------------------------------------------------------------------
// Exported Types & Wire DTOs (1:1 snake_case parity with crates/nmr-dsp/src/dft_giao.rs)
// ---------------------------------------------------------------------------------------------

export type DftGiaoTabId = "export_deck" | "boltzmann_overlay" | "dp4_plus";

export type QmEngineId = "orca" | "gaussian" | "xtb_crest";

export type DftPresetId =
  | "mpw1pw91_6311g2dp_chcl3"
  | "mpw1pw91_6311g2dp_dmso"
  | "mpw1pw91_6311g2dp_gas"
  | "wb97xd_def2tzvp_chcl3"
  | "wb97xd_def2tzvp_dmso"
  | "b3lyp_6311g2dp_chcl3"
  | "pbe0_pcsseg2_chcl3"
  | "custom";

export type DftNucleus = "1H" | "13C" | "15N" | "19F" | "31P" | "11B" | "29Si";

export type SolventModelId = "smd" | "pcm";

export type EnergySourceId = "auto" | "gibbs" | "electronic";

export type ScalingProvenanceId =
  | "published_fit"
  | "nearest_level_transfer"
  | "absolute_shielding_scale"
  | "user_override";

export type Dp4LevelId =
  | "b3lyp631_gas"
  | "b3lyp6311_gas"
  | "b3lyp631_pcm"
  | "b3lyp6311_pcm"
  | "mpw1pw91631_gas"
  | "mpw1pw916311_gas"
  | "mpw1pw91631_pcm"
  | "mpw1pw916311_pcm";

export type Dp4HybridizationId = "sp2" | "sp3";

export type Dp4ComputedKind = "shielding" | "unscaled_shift";

export interface DftPresetOption {
  readonly id: DftPresetId;
  readonly label: string;
  readonly functional: string;
  readonly basis: string;
  readonly solvent: "CHCl3" | "DMSO" | "gas" | "custom";
  readonly solvent_model: SolventModelId | null;
  readonly supports_gaussian: boolean;
  readonly cheshire_1h_slope: number | null;
  readonly cheshire_1h_intercept: number | null;
  readonly cheshire_13c_slope: number | null;
  readonly cheshire_13c_intercept: number | null;
  readonly citation: string;
}

export interface CustomDftLevelDto {
  readonly functional: string;
  readonly basis: string;
  readonly solvent?: string | null;
  readonly solvent_model: SolventModelId;
}

export interface QmAtomDto {
  readonly element: string;
  readonly scene_atom_id?: string | null;
}

export interface QmConformerGeometryDto {
  readonly label: string;
  readonly coordinates_angstrom: ReadonlyArray<readonly [number, number, number]>;
}

export interface QmAtomMappingDto {
  readonly scene_atom_id?: string | null;
  readonly element: string;
  readonly qm_index: number;
}

export interface QmCommandDto {
  readonly program: string;
  readonly args: readonly string[];
}

export interface DftDeckOutputDto {
  readonly engine: QmEngineId;
  readonly preset: DftPresetId;
  readonly conformer_label: string;
  readonly conformer_index: number;
  readonly file_name: string;
  readonly deck: string;
  readonly commands: readonly QmCommandDto[];
  readonly atom_map: readonly QmAtomMappingDto[];
  readonly warnings: readonly string[];
}

export interface DftGiaoDeckRequest {
  readonly title: string;
  readonly engine: QmEngineId;
  readonly preset: DftPresetId;
  readonly custom_level?: CustomDftLevelDto | null;
  readonly atoms?: readonly QmAtomDto[];
  readonly conformers?: readonly QmConformerGeometryDto[];
  readonly charge: number;
  readonly multiplicity: number;
  readonly nprocs: number;
  readonly maxcore_mb: number;
  readonly compute_j_couplings: boolean;
  readonly nuclei: readonly DftNucleus[];
  readonly extra_keywords?: readonly string[];
  readonly boltzmann_window_kcal?: number;
}

export interface DftGiaoDeckResponse {
  readonly ok: boolean;
  readonly decks: readonly DftDeckOutputDto[];
  readonly warnings?: readonly string[];
  readonly error?: string | null;
}

export interface DftGiaoSaveDeckRequest {
  readonly engine: QmEngineId;
  readonly file_name: string;
  readonly file_extension: ".inp" | ".gjf" | ".xyz";
  readonly deck: string;
}

export interface DftGiaoSaveReceipt {
  readonly ok: boolean;
  readonly cancelled?: boolean;
  readonly saved_path?: string | null;
  readonly bytes_written?: number;
  readonly message?: string | null;
}

export interface DftGiaoConformerInput {
  readonly conformer_id: string;
  readonly label: string;
  readonly content: string;
}

export interface ExperimentalShiftDto {
  /** 1-based QM atom index (matching Rust `ExperimentalShift::atom_index`). */
  readonly atom_index: number;
  readonly shift_ppm: number;
}

export interface DftGiaoParseRequest {
  readonly conformer_outputs: readonly DftGiaoConformerInput[];
  readonly preset: DftPresetId;
  readonly temperature_k: number;
  readonly max_rel_energy_kcal_mol?: number | null;
  readonly energy_source: EnergySourceId;
  readonly custom_scaling?: readonly LinearScalingParamsDto[];
  readonly experimental_shifts: readonly ExperimentalShiftDto[];
}

export interface ConformerPopulationDto {
  readonly label: string;
  readonly energy_hartree: number | null;
  readonly relative_energy_kcal_mol: number;
  readonly weight: number;
  readonly retained: boolean;
}

export interface AtomBoltzmannShiftDto {
  readonly atom_index: number;
  readonly element: string;
  readonly nucleus: DftNucleus;
  readonly equivalence_class: number;
  /** Averaged isotropic shielding (ppm). Pass this, never `shift_ppm`, into DP4+. */
  readonly sigma_iso_ppm: number;
  readonly shift_ppm: number;
  readonly experimental_ppm: number | null;
  readonly error_ppm: number | null;
}

export interface BoltzmannCouplingDto {
  readonly class_a: number;
  readonly nucleus_a: DftNucleus;
  readonly count_a: number;
  readonly class_b: number;
  readonly nucleus_b: DftNucleus;
  readonly count_b: number;
  readonly j_hz: number;
}

export interface LinearScalingParamsDto {
  readonly nucleus: DftNucleus;
  readonly slope: number;
  readonly intercept: number;
  readonly reference_compound: string;
  readonly provenance: ScalingProvenanceId;
  readonly source: string;
}

export interface NucleusErrorStatsDto {
  readonly nucleus: DftNucleus;
  readonly count: number;
  readonly mae_ppm: number;
  readonly rmsd_ppm: number;
  readonly max_abs_err_ppm: number;
  readonly corrected_mae_ppm: number | null;
  readonly fit_slope: number | null;
  readonly fit_intercept_ppm: number | null;
}

export interface DftGiaoBoltzmannResult {
  readonly ok: boolean;
  readonly preset: DftPresetId;
  readonly temperature_k: number;
  readonly energy_source: EnergySourceId | null;
  readonly conformers: readonly ConformerPopulationDto[];
  readonly shifts: readonly AtomBoltzmannShiftDto[];
  readonly couplings: readonly BoltzmannCouplingDto[];
  readonly scaling?: readonly LinearScalingParamsDto[];
  readonly error_stats: readonly NucleusErrorStatsDto[];
  readonly warnings: readonly string[];
  readonly error?: string | null;
}

export interface DftSpectrumOptionsDto {
  readonly nucleus: DftNucleus;
  readonly bf_mhz: number;
  readonly ppm_max: number;
  readonly ppm_min: number;
  readonly n_points: number;
  readonly linewidth_hz: number;
  readonly apply_j_couplings: boolean;
  readonly proton_decoupled: boolean;
  readonly min_coupling_hz: number;
}

export interface DftGiaoOverlayRequest {
  readonly compound_name: string;
  readonly report: DftGiaoBoltzmannResult;
  readonly options: DftSpectrumOptionsDto;
}

export type Dp4ComputedDto =
  | { readonly kind: "shielding"; readonly ppm: number }
  | { readonly kind: "unscaled_shift"; readonly ppm: number };

export interface Dp4ObservationDto {
  readonly nucleus: "1H" | "13C";
  readonly hybridization: Dp4HybridizationId;
  readonly experimental_ppm: number;
  readonly computed: Dp4ComputedDto;
}

export interface Dp4CandidateInputDto {
  readonly label: string;
  readonly observations: readonly Dp4ObservationDto[];
}

export interface TmsShieldingDto {
  readonly h_ppm: number;
  readonly c_ppm: number;
}

export interface Dp4OptionsDto {
  readonly level: Dp4LevelId;
  readonly tms?: TmsShieldingDto | null;
  readonly shielding_preset?: DftPresetId | null;
}

export interface Dp4ProbabilityDto {
  readonly h_pct: number | null;
  readonly c_pct: number | null;
  readonly all_pct: number;
}

export interface Dp4LinearFitDto {
  readonly slope: number;
  readonly intercept_ppm: number;
  readonly corrected_mae_ppm: number;
  readonly max_abs_err_ppm: number;
}

export interface Dp4CandidateResultDto {
  readonly label: string;
  readonly rank: number;
  readonly udp4_plus: Dp4ProbabilityDto;
  readonly sdp4_plus: Dp4ProbabilityDto;
  readonly dp4_plus: Dp4ProbabilityDto;
  readonly ln_likelihood: number;
  readonly h_fit: Dp4LinearFitDto | null;
  readonly c_fit: Dp4LinearFitDto | null;
}

export interface Dp4ReportDto {
  readonly parameter_level: string;
  readonly candidates: readonly Dp4CandidateResultDto[];
  readonly best_label: string;
  readonly warnings: readonly string[];
}

export interface DftGiaoDp4PlusRequest {
  readonly candidates: readonly Dp4CandidateInputDto[];
  readonly options: Dp4OptionsDto;
}

export interface DftGiaoDp4PlusResult {
  readonly ok: boolean;
  readonly report?: Dp4ReportDto | null;
  readonly error?: string | null;
}

export interface DftGiaoModalProps {
  readonly open: boolean;
  readonly onClose: () => void;
  readonly compoundName?: string;
  readonly smiles?: string;
  readonly hasConformerEnsemble?: boolean;
  readonly conformerCount?: number;
  readonly hasActiveSpectrum?: boolean;
  readonly onGenerateDeck?: (req: DftGiaoDeckRequest) => Promise<DftGiaoDeckResponse>;
  readonly onParseAndAverage?: (req: DftGiaoParseRequest) => Promise<DftGiaoBoltzmannResult>;
  readonly onRunDp4Plus?: (req: DftGiaoDp4PlusRequest) => Promise<DftGiaoDp4PlusResult>;
  readonly onOverlaySimulatedSpectrum?: (
    payload: DftGiaoOverlayRequest,
  ) => void | boolean | Promise<void | boolean>;
  readonly onSaveDeckFile?: (
    payload: DftGiaoSaveDeckRequest,
  ) => void | boolean | DftGiaoSaveReceipt | Promise<void | boolean | DftGiaoSaveReceipt>;
  readonly onCopyDeck?: (deckText: string) => Promise<void>;
}

// ---------------------------------------------------------------------------------------------
// Constants & Catalogs (exact parity with crates/nmr-dsp/src/dft_giao.rs)
// ---------------------------------------------------------------------------------------------

export const MAX_QM_OUTPUT_BYTES = 32 * 1024 * 1024;
export const MAX_QM_BATCH_BYTES = 64 * 1024 * 1024;
export const MAX_QM_CONFORMERS = 1024;
const TEXTAREA_PREVIEW_LIMIT_BYTES = 256 * 1024;

const ENGINE_CONNECT_LABEL = "Connect BondSmith DFT engine";

export const DFT_QM_ENGINES: readonly {
  readonly id: QmEngineId;
  readonly label: string;
  readonly ext: ".inp" | ".gjf" | ".xyz";
  readonly detail: string;
}[] = [
  {
    id: "orca",
    label: "ORCA 6",
    ext: ".inp",
    detail: "GIAO NMR + EPRNMR shielding and spin-spin couplings",
  },
  {
    id: "gaussian",
    label: "Gaussian 16",
    ext: ".gjf",
    detail: "NMR=GIAO / SCRF with optional SpinSpin Mixed J-couplings",
  },
  {
    id: "xtb_crest",
    label: "xTB / CREST",
    ext: ".xyz",
    detail: "GFN2-xTB conformer search and ALPB Boltzmann ensemble",
  },
];

export const DFT_PRESETS: readonly DftPresetOption[] = [
  {
    id: "mpw1pw91_6311g2dp_chcl3",
    label: "mPW1PW91/6-311+G(2d,p) SMD CHCl3 [CHESHIRE 1b]",
    functional: "mPW1PW91",
    basis: "6-311+G(2d,p)",
    solvent: "CHCl3",
    solvent_model: "smd",
    supports_gaussian: true,
    cheshire_1h_slope: -1.0936,
    cheshire_1h_intercept: 31.8018,
    cheshire_13c_slope: -1.0533,
    cheshire_13c_intercept: 186.5242,
    citation: "CHESHIRE table 1b (SMD chloroform; Lodewyk et al., Chem. Rev. 2012, 112, 1839)",
  },
  {
    id: "mpw1pw91_6311g2dp_dmso",
    label: "mPW1PW91/6-311+G(2d,p) PCM DMSO [CHESHIRE 5]",
    functional: "mPW1PW91",
    basis: "6-311+G(2d,p)",
    solvent: "DMSO",
    solvent_model: "pcm",
    supports_gaussian: true,
    cheshire_1h_slope: -1.058,
    cheshire_1h_intercept: 31.7217,
    cheshire_13c_slope: -1.0496,
    cheshire_13c_intercept: 186.2534,
    citation: "CHESHIRE table 5 (default PCM DMSO scaling)",
  },
  {
    id: "mpw1pw91_6311g2dp_gas",
    label: "mPW1PW91/6-311+G(2d,p) Gas Phase [CHESHIRE 1a]",
    functional: "mPW1PW91",
    basis: "6-311+G(2d,p)",
    solvent: "gas",
    solvent_model: null,
    supports_gaussian: true,
    cheshire_1h_slope: -1.0734,
    cheshire_1h_intercept: 31.8996,
    cheshire_13c_slope: -1.0306,
    cheshire_13c_intercept: 185.4855,
    citation: "CHESHIRE table 1a (gas phase scaling)",
  },
  {
    id: "wb97xd_def2tzvp_chcl3",
    label: "wB97XD/def2-TZVP SMD CHCl3 [CHESHIRE 7]",
    functional: "wB97XD",
    basis: "def2-TZVP",
    solvent: "CHCl3",
    solvent_model: "smd",
    supports_gaussian: true,
    cheshire_1h_slope: -1.0988,
    cheshire_1h_intercept: 32.0004,
    cheshire_13c_slope: -1.0632,
    cheshire_13c_intercept: 187.2337,
    citation: "CHESHIRE table 7 (wB97XD/Def2TZVP SMD chloroform)",
  },
  {
    id: "wb97xd_def2tzvp_dmso",
    label: "wB97XD/def2-TZVP SMD DMSO [Nearest Transfer]",
    functional: "wB97XD",
    basis: "def2-TZVP",
    solvent: "DMSO",
    solvent_model: "smd",
    supports_gaussian: true,
    cheshire_1h_slope: -1.0988,
    cheshire_1h_intercept: 32.0004,
    cheshire_13c_slope: -1.0632,
    cheshire_13c_intercept: 187.2337,
    citation: "Nearest-level transfer from CHESHIRE table 7 (fitted in SMD chloroform)",
  },
  {
    id: "b3lyp_6311g2dp_chcl3",
    label: "B3LYP/6-311+G(2d,p) SMD CHCl3 [CHESHIRE 1b]",
    functional: "B3LYP",
    basis: "6-311+G(2d,p)",
    solvent: "CHCl3",
    solvent_model: "smd",
    supports_gaussian: true,
    cheshire_1h_slope: -1.0784,
    cheshire_1h_intercept: 31.8723,
    cheshire_13c_slope: -1.0537,
    cheshire_13c_intercept: 181.7815,
    citation: "CHESHIRE table 1b (B3LYP/6-311+G(2d,p) SMD chloroform)",
  },
  {
    id: "pbe0_pcsseg2_chcl3",
    label: "PBE0/pcSseg-2 SMD CHCl3 [ORCA only]",
    functional: "PBE0",
    basis: "pcSseg-2",
    solvent: "CHCl3",
    solvent_model: "smd",
    supports_gaussian: false,
    cheshire_1h_slope: -1.0958,
    cheshire_1h_intercept: 31.7532,
    cheshire_13c_slope: -1.0533,
    cheshire_13c_intercept: 187.3123,
    citation: "ORCA only (Gaussian 16 lacks built-in pcSseg-2); transfer from CHESHIRE table 1b",
  },
  {
    id: "custom",
    label: "Custom Level of Theory",
    functional: "",
    basis: "",
    solvent: "custom",
    solvent_model: "smd",
    supports_gaussian: true,
    cheshire_1h_slope: null,
    cheshire_1h_intercept: null,
    cheshire_13c_slope: null,
    cheshire_13c_intercept: null,
    citation: "User-defined functional, basis set, and solvation keywords",
  },
];

export const DP4_LEVELS: readonly {
  readonly id: Dp4LevelId;
  readonly label: string;
  readonly tms_h_ppm: number;
  readonly tms_c_ppm: number;
}[] = [
  {
    id: "mpw1pw91631_pcm",
    label: "mPW1PW91/6-31+G(d,p), PCM CHCl3 (Default DP4+)",
    tms_h_ppm: 31.559992,
    tms_c_ppm: 196.609475,
  },
  {
    id: "mpw1pw916311_pcm",
    label: "mPW1PW91/6-311+G(d,p), PCM CHCl3",
    tms_h_ppm: 31.779392,
    tms_c_ppm: 188.018525,
  },
  {
    id: "mpw1pw91631_gas",
    label: "mPW1PW91/6-31+G(d,p), gas phase",
    tms_h_ppm: 31.566092,
    tms_c_ppm: 196.095475,
  },
  {
    id: "mpw1pw916311_gas",
    label: "mPW1PW91/6-311+G(d,p), gas phase",
    tms_h_ppm: 32.06605,
    tms_c_ppm: 188.678675,
  },
  {
    id: "b3lyp631_pcm",
    label: "B3LYP/6-31+G(d,p), PCM CHCl3",
    tms_h_ppm: 31.635367,
    tms_c_ppm: 193.071425,
  },
  {
    id: "b3lyp6311_pcm",
    label: "B3LYP/6-311+G(d,p), PCM CHCl3",
    tms_h_ppm: 31.901642,
    tms_c_ppm: 183.888775,
  },
  {
    id: "b3lyp631_gas",
    label: "B3LYP/6-31+G(d,p), gas phase",
    tms_h_ppm: 31.637708,
    tms_c_ppm: 192.589825,
  },
  {
    id: "b3lyp6311_gas",
    label: "B3LYP/6-311+G(d,p), gas phase",
    tms_h_ppm: 31.901683,
    tms_c_ppm: 183.425275,
  },
];

const NUCLEUS_OPTIONS: readonly {
  readonly id: DftNucleus;
  readonly label: string;
  readonly element: string;
  readonly defaultBfMhz: number;
  readonly defaultPpmMax: number;
  readonly defaultPpmMin: number;
}[] = [
  { id: "1H", label: "¹H", element: "H", defaultBfMhz: 500, defaultPpmMax: 12, defaultPpmMin: -0.5 },
  { id: "13C", label: "¹³C", element: "C", defaultBfMhz: 125.76, defaultPpmMax: 220, defaultPpmMin: -5 },
  { id: "15N", label: "¹⁵N", element: "N", defaultBfMhz: 50.68, defaultPpmMax: 420, defaultPpmMin: -20 },
  { id: "19F", label: "¹⁹F", element: "F", defaultBfMhz: 470.59, defaultPpmMax: 50, defaultPpmMin: -250 },
  { id: "31P", label: "³¹P", element: "P", defaultBfMhz: 202.46, defaultPpmMax: 200, defaultPpmMin: -100 },
  { id: "11B", label: "¹¹B", element: "B", defaultBfMhz: 160.46, defaultPpmMax: 100, defaultPpmMin: -100 },
  { id: "29Si", label: "²⁹Si", element: "Si", defaultBfMhz: 99.36, defaultPpmMax: 80, defaultPpmMin: -180 },
];

const TAB_ORDER: readonly DftGiaoTabId[] = ["export_deck", "boltzmann_overlay", "dp4_plus"];

interface EditableConformerEntry {
  readonly id: string;
  readonly label: string;
  readonly content: string;
  readonly byteSize: number;
  readonly isLargeFile: boolean;
}

interface EditableDp4Candidate {
  readonly id: string;
  readonly label: string;
  readonly h1ComputedText: string;
  readonly c13ComputedText: string;
}

interface StatusBanner {
  readonly tone: "ok" | "error" | "info";
  readonly text: string;
}

// ---------------------------------------------------------------------------------------------
// Pure UI Helpers (validation, parsing text fields, formatting only; zero fabricated QM science)
// ---------------------------------------------------------------------------------------------

function getPresetById(id: DftPresetId): DftPresetOption {
  return DFT_PRESETS.find((p) => p.id === id) ?? DFT_PRESETS[0]!;
}

function getEngineMeta(id: QmEngineId) {
  return DFT_QM_ENGINES.find((e) => e.id === id) ?? DFT_QM_ENGINES[0]!;
}

function clampInt(raw: string, min: number, max: number, fallback: number): number {
  const trimmed = raw.trim();
  if (!/^-?\d+$/.test(trimmed)) return fallback;
  const parsed = Number.parseInt(trimmed, 10);
  if (!Number.isFinite(parsed)) return fallback;
  return Math.max(min, Math.min(max, parsed));
}

function clampTemperatureK(value: number): number {
  if (!Number.isFinite(value)) return 298.15;
  return Math.max(50, Math.min(1000, value));
}

function formatByteSize(bytes: number): string {
  if (bytes >= 1024 * 1024) return `${(bytes / (1024 * 1024)).toFixed(2)} MiB`;
  if (bytes >= 1024) return `${(bytes / 1024).toFixed(1)} KiB`;
  return `${bytes} B`;
}

function parseStrictNumberList(raw: string): { readonly ok: true; readonly values: number[] } | { readonly ok: false; readonly badToken: string } {
  if (!raw.trim()) return { ok: true, values: [] };
  const tokens = raw
    .split(/[\s,;]+/)
    .map((tok) => tok.trim())
    .filter(Boolean);
  const values: number[] = [];
  for (const tok of tokens) {
    const val = Number(tok);
    if (!Number.isFinite(val)) return { ok: false, badToken: tok };
    values.push(val);
  }
  return { ok: true, values };
}

function parseHybridizationList(
  raw: string,
): { readonly ok: true; readonly values: Dp4HybridizationId[] } | { readonly ok: false; readonly badToken: string } {
  if (!raw.trim()) return { ok: true, values: [] };
  const tokens = raw
    .split(/[\s,;]+/)
    .map((tok) => tok.trim().toLowerCase())
    .filter(Boolean);
  const values: Dp4HybridizationId[] = [];
  for (const tok of tokens) {
    if (tok === "sp2" || tok === "sp") {
      values.push("sp2");
    } else if (tok === "sp3") {
      values.push("sp3");
    } else {
      return { ok: false, badToken: tok };
    }
  }
  return { ok: true, values };
}

function defaultSpectrumOptionsFor(nucleus: DftNucleus): DftSpectrumOptionsDto {
  const meta = NUCLEUS_OPTIONS.find((n) => n.id === nucleus) ?? NUCLEUS_OPTIONS[0]!;
  return {
    nucleus,
    bf_mhz: meta.defaultBfMhz,
    ppm_max: meta.defaultPpmMax,
    ppm_min: meta.defaultPpmMin,
    n_points: 32_768,
    linewidth_hz: 1.0,
    apply_j_couplings: true,
    proton_decoupled: nucleus !== "1H" && nucleus !== "19F",
    min_coupling_hz: 0.5,
  };
}

function formatPctOrNa(val: number | null | undefined): string {
  return typeof val === "number" && Number.isFinite(val) ? `${val.toFixed(1)}%` : "N/A";
}

function buildLargeFileSnippet(content: string): string {
  const lines = content.split(/\r?\n/);
  if (lines.length <= 10) return content.slice(0, 1200);
  return [
    ...lines.slice(0, 4),
    `... (${lines.length - 8} lines omitted in preview; full content kept for Rust parser) ...`,
    ...lines.slice(-4),
  ].join("\n");
}

function buildDeckExtension(engine: QmEngineId, fileName: string): ".inp" | ".gjf" | ".xyz" {
  if (fileName.endsWith(".inp")) return ".inp";
  if (fileName.endsWith(".gjf")) return ".gjf";
  if (fileName.endsWith(".xyz")) return ".xyz";
  return getEngineMeta(engine).ext;
}

// ---------------------------------------------------------------------------------------------
// Scoped Styles (tokens.css variables + WCAG AA text & SC 1.4.11 >= 3:1 control borders)
// ---------------------------------------------------------------------------------------------

const SCOPED_STYLES = `
.bs-giao-backdrop {
  z-index: 54;
  padding-top: 34px;
}

.bs-giao-dialog {
  --bs-giao-control-border: color-mix(in srgb, var(--ink-muted) 80%, var(--bg-elevated));
  width: 900px;
  max-width: 96vw;
  max-height: 91vh;
  padding: 0;
  gap: 0;
  overflow: hidden;
  display: flex;
  flex-direction: column;
  background: var(--bg-elevated);
  border: 1px solid var(--border-strong);
  border-radius: 12px;
  box-shadow: 0 24px 56px rgba(var(--shadow-rgb), 0.24);
  color: var(--ink-primary);
  outline: none;
}

.bs-giao-dialog :is(button, input, select, textarea, [tabindex="0"], [tabindex="-1"]):focus-visible {
  outline: 2px solid var(--selection);
  outline-offset: 1px;
}

.bs-giao-dialog :is(button, input, select, textarea):disabled {
  opacity: 0.55;
  cursor: not-allowed;
}

.bs-giao-head {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 12px;
  padding: 13px 18px 11px;
  background: var(--bg-chrome);
  border-bottom: 1px solid var(--border-subtle);
  flex-shrink: 0;
}

.bs-giao-head-left {
  display: flex;
  flex-direction: column;
  gap: 2px;
  min-width: 0;
}

.bs-giao-title-row {
  display: flex;
  align-items: center;
  flex-wrap: wrap;
  gap: 8px;
}

.bs-giao-title-row h2 {
  margin: 0;
  font-size: 14px;
  font-weight: 650;
  letter-spacing: -0.01em;
  color: var(--ink-primary);
}

.bs-giao-badge {
  font-family: var(--font-mono);
  font-size: 10px;
  font-weight: 600;
  padding: 1px 7px;
  border-radius: 999px;
  background: var(--accent-tint);
  color: var(--accent-ink);
  border: 1px solid rgba(var(--accent-rgb), 0.3);
}

.bs-giao-sub {
  margin: 0;
  font-size: 11px;
  line-height: 1.4;
  color: var(--ink-muted);
}

.bs-giao-tabs {
  display: flex;
  align-items: center;
  gap: 4px;
  padding: 8px 18px 0;
  background: var(--bg-chrome);
  border-bottom: 1px solid var(--border-subtle);
  flex-shrink: 0;
  overflow-x: auto;
}

.bs-giao-tab {
  position: relative;
  display: inline-flex;
  align-items: center;
  gap: 6px;
  padding: 8px 12px 9px;
  border: 1px solid transparent;
  border-bottom: none;
  border-radius: 8px 8px 0 0;
  background: transparent;
  color: var(--ink-secondary);
  font-size: 12px;
  font-weight: 600;
  white-space: nowrap;
  cursor: pointer;
  transition: background 110ms ease, color 110ms ease;
}

.bs-giao-tab:hover:not(:disabled) {
  background: var(--bg-hover);
  color: var(--ink-primary);
}

.bs-giao-tab.is-active {
  background: var(--bg-elevated);
  border-color: var(--border-subtle);
  color: var(--accent-ink);
  margin-bottom: -1px;
  padding-bottom: 10px;
}

.bs-giao-tab-num {
  font-family: var(--font-mono);
  font-size: 10px;
  padding: 1px 5px;
  border-radius: 999px;
  background: var(--bg-segmented);
  color: var(--ink-secondary);
}

.bs-giao-tab.is-active .bs-giao-tab-num {
  background: var(--accent-tint);
  color: var(--accent-ink);
}

.bs-giao-body {
  padding: 15px 18px;
  overflow-y: auto;
  display: flex;
  flex-direction: column;
  gap: 14px;
  flex: 1;
  min-height: 0;
}

.bs-giao-context-bar {
  display: flex;
  align-items: center;
  justify-content: space-between;
  flex-wrap: wrap;
  gap: 8px;
  padding: 8px 11px;
  border-radius: 8px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
  font-size: 11.5px;
}

.bs-giao-context-main {
  display: flex;
  align-items: center;
  flex-wrap: wrap;
  gap: 8px;
  min-width: 0;
}

.bs-giao-pill {
  font-family: var(--font-mono);
  font-size: 10px;
  font-weight: 600;
  padding: 2px 7px;
  border-radius: 999px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  color: var(--ink-secondary);
  white-space: nowrap;
}

.bs-giao-pill.is-ok {
  border-color: var(--bs-ok-border, color-mix(in srgb, var(--ok) 40%, var(--border-subtle)));
  background: var(--bs-ok-bg, color-mix(in srgb, var(--ok) 14%, var(--bg-elevated)));
  color: var(--ok);
}

.bs-giao-pill.is-warn {
  border-color: var(--bs-warn-border, color-mix(in srgb, var(--lint-warning) 42%, var(--border-subtle)));
  background: var(--lint-warning-bg);
  color: var(--bs-warn-ink, color-mix(in srgb, var(--lint-warning) 88%, var(--ink-primary)));
}

.bs-giao-pill.is-info {
  border-color: var(--selection-soft);
  background: var(--info-bg);
  color: var(--info-ink);
}

.bs-giao-split {
  display: grid;
  grid-template-columns: minmax(290px, 1fr) minmax(320px, 1.12fr);
  gap: 14px;
  align-items: start;
}

@media (max-width: 760px) {
  .bs-giao-split {
    grid-template-columns: 1fr;
  }
}

.bs-giao-card {
  display: flex;
  flex-direction: column;
  gap: 11px;
  padding: 12px 13px;
  border-radius: 9px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
}

.bs-giao-section-head {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 8px;
  flex-wrap: wrap;
}

.bs-giao-section-label {
  font-size: 10.5px;
  font-weight: 650;
  letter-spacing: 0.06em;
  text-transform: uppercase;
  color: var(--ink-secondary);
}

.bs-giao-engine-grid {
  display: grid;
  grid-template-columns: repeat(3, minmax(0, 1fr));
  gap: 6px;
}

.bs-giao-engine-btn {
  display: flex;
  flex-direction: column;
  align-items: flex-start;
  gap: 2px;
  padding: 8px 9px;
  border-radius: 8px;
  border: 1px solid var(--bs-giao-control-border, var(--ink-muted));
  background: var(--bg-elevated);
  text-align: left;
  cursor: pointer;
  transition: border-color 110ms ease, background 110ms ease;
}

.bs-giao-engine-btn:hover:not(:disabled) {
  border-color: var(--ink-secondary);
  background: var(--bg-hover);
}

.bs-giao-engine-btn.is-active {
  border-color: var(--accent);
  background: var(--bg-active);
  box-shadow: 0 0 0 1px var(--accent);
}

.bs-giao-engine-name {
  font-size: 12px;
  font-weight: 650;
  color: var(--ink-primary);
}

.bs-giao-engine-ext {
  font-family: var(--font-mono);
  font-size: 10px;
  color: var(--ink-muted);
}

.bs-giao-field {
  display: flex;
  flex-direction: column;
  gap: 4px;
}

.bs-giao-field label {
  font-size: 11px;
  font-weight: 600;
  color: var(--ink-secondary);
}

.bs-giao-input,
.bs-giao-select,
.bs-giao-textarea {
  width: 100%;
  padding: 7px 9px;
  border-radius: 7px;
  border: 1px solid var(--bs-giao-control-border, var(--ink-muted));
  background: var(--bg-elevated);
  color: var(--ink-primary);
  font-size: 12px;
  outline: none;
  user-select: text;
}

.bs-giao-textarea {
  font-family: var(--font-mono);
  font-size: 11px;
  line-height: 1.45;
  resize: vertical;
  min-height: 88px;
}

.bs-giao-input:focus,
.bs-giao-select:focus,
.bs-giao-textarea:focus {
  border-color: var(--accent);
  box-shadow: 0 0 0 2px var(--accent-tint);
}

.bs-giao-row-3 {
  display: grid;
  grid-template-columns: repeat(3, minmax(0, 1fr));
  gap: 8px;
}

.bs-giao-row-2 {
  display: grid;
  grid-template-columns: repeat(2, minmax(0, 1fr));
  gap: 8px;
}

@media (max-width: 560px) {
  .bs-giao-row-3,
  .bs-giao-row-2 {
    grid-template-columns: 1fr;
  }
}

.bs-giao-nuclei-row {
  display: flex;
  flex-wrap: wrap;
  gap: 6px;
}

.bs-giao-check-chip {
  display: inline-flex;
  align-items: center;
  gap: 5px;
  padding: 5px 9px;
  border-radius: 7px;
  border: 1px solid var(--bs-giao-control-border, var(--ink-muted));
  background: var(--bg-elevated);
  color: var(--ink-primary);
  font-family: var(--font-mono);
  font-size: 11.5px;
  font-weight: 600;
  cursor: pointer;
}

.bs-giao-check-chip.is-on {
  border-color: var(--accent);
  background: var(--bg-active);
  color: var(--accent-ink);
}

.bs-giao-check-chip input[type="checkbox"] {
  accent-color: var(--accent);
  cursor: pointer;
}

.bs-giao-toggle-row {
  display: flex;
  align-items: flex-start;
  gap: 8px;
  padding: 8px 10px;
  border-radius: 7px;
  border: 1px solid var(--bs-giao-control-border, var(--ink-muted));
  background: var(--bg-elevated);
  cursor: pointer;
}

.bs-giao-toggle-row input[type="checkbox"] {
  margin-top: 2px;
  accent-color: var(--accent);
  cursor: pointer;
}

.bs-giao-deck-pre {
  margin: 0;
  padding: 11px 12px;
  border-radius: 8px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-canvas);
  color: var(--ink-primary);
  font-family: var(--font-mono);
  font-size: 11px;
  line-height: 1.5;
  overflow: auto;
  max-height: 320px;
  white-space: pre;
  user-select: text;
}

.bs-giao-empty-deck {
  padding: 18px 14px;
  border-radius: 8px;
  border: 1px dashed var(--bs-giao-control-border, var(--ink-muted));
  background: var(--bg-elevated);
  color: var(--ink-secondary);
  font-size: 11.5px;
  line-height: 1.5;
}

.bs-giao-actions-inline {
  display: flex;
  align-items: center;
  flex-wrap: wrap;
  gap: 6px;
}

.bs-giao-status {
  padding: 8px 11px;
  border-radius: 8px;
  border: 1px solid var(--bs-ok-border, color-mix(in srgb, var(--ok) 40%, var(--border-subtle)));
  background: var(--bs-ok-bg, color-mix(in srgb, var(--ok) 14%, var(--bg-elevated)));
  color: var(--ok);
  font-size: 11.5px;
  font-weight: 550;
  user-select: text;
}

.bs-giao-status.is-error {
  border-color: var(--bs-err-border, color-mix(in srgb, var(--lint-error) 44%, var(--border-subtle)));
  background: var(--lint-error-bg);
  color: var(--lint-error);
}

.bs-giao-status.is-info {
  border-color: var(--selection-soft);
  background: var(--info-bg);
  color: var(--info-ink);
}

.bs-giao-kpi-grid {
  display: grid;
  grid-template-columns: repeat(4, minmax(0, 1fr));
  gap: 8px;
}

@media (max-width: 660px) {
  .bs-giao-kpi-grid {
    grid-template-columns: repeat(2, minmax(0, 1fr));
  }
}

.bs-giao-kpi {
  padding: 9px 11px;
  border-radius: 8px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  display: flex;
  flex-direction: column;
  gap: 2px;
}

.bs-giao-kpi-label {
  font-size: 10px;
  font-weight: 600;
  text-transform: uppercase;
  letter-spacing: 0.05em;
  color: var(--ink-muted);
}

.bs-giao-kpi-val {
  font-family: var(--font-mono);
  font-size: 14px;
  font-weight: 700;
  font-variant-numeric: tabular-nums;
  color: var(--ink-primary);
}

.bs-giao-weight-list {
  display: flex;
  flex-direction: column;
  gap: 6px;
}

.bs-giao-weight-row {
  display: grid;
  grid-template-columns: minmax(120px, 1.2fr) minmax(110px, 1.8fr) auto auto;
  align-items: center;
  gap: 8px;
  font-size: 11.5px;
  font-variant-numeric: tabular-nums;
}

.bs-giao-bar-track {
  width: 100%;
  height: 8px;
  border-radius: 999px;
  background: var(--bg-segmented);
  overflow: hidden;
}

.bs-giao-bar-fill {
  height: 100%;
  border-radius: 999px;
  background: var(--accent);
  transition: width 160ms ease;
}

.bs-giao-bar-fill.is-ok {
  background: var(--ok);
}

.bs-giao-bar-fill.is-info {
  background: var(--info-ink);
}

.bs-giao-table-wrap {
  border: 1px solid var(--border-subtle);
  border-radius: 8px;
  overflow: auto;
  max-height: 250px;
  background: var(--bg-elevated);
}

.bs-giao-table {
  width: 100%;
  border-collapse: collapse;
  font-size: 11.5px;
  font-variant-numeric: tabular-nums;
}

.bs-giao-table th {
  position: sticky;
  top: 0;
  background: var(--bg-chrome);
  color: var(--ink-secondary);
  font-size: 10.5px;
  font-weight: 650;
  text-align: left;
  padding: 7px 9px;
  border-bottom: 1px solid var(--border-subtle);
  white-space: nowrap;
}

.bs-giao-table td {
  padding: 6px 9px;
  border-bottom: 1px solid var(--border-subtle);
  color: var(--ink-primary);
  user-select: text;
}

.bs-giao-table tr:last-child td {
  border-bottom: none;
}

.bs-giao-table-num {
  font-family: var(--font-mono);
  text-align: right;
}

.bs-giao-inline-exp {
  width: 76px;
  padding: 3px 6px;
  border-radius: 5px;
  border: 1px solid var(--bs-giao-control-border, var(--ink-muted));
  background: var(--bg-panel);
  color: var(--ink-primary);
  font-family: var(--font-mono);
  font-size: 11px;
  text-align: right;
  user-select: text;
}

.bs-giao-err-low {
  color: var(--ok);
  font-weight: 600;
}

.bs-giao-err-mid {
  color: var(--bs-warn-ink, color-mix(in srgb, var(--lint-warning) 88%, var(--ink-primary)));
  font-weight: 600;
}

.bs-giao-err-high {
  color: var(--lint-error);
  font-weight: 650;
}

.bs-giao-conf-item {
  display: flex;
  flex-direction: column;
  gap: 6px;
  padding: 9px 10px;
  border-radius: 8px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
}

.bs-giao-conf-head {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 8px;
}

.bs-giao-text-btn {
  border: none;
  background: transparent;
  padding: 2px 4px;
  color: var(--info-ink);
  font-size: 11px;
  font-weight: 600;
  cursor: pointer;
}

.bs-giao-text-btn:hover:not(:disabled) {
  text-decoration: underline;
}

.bs-giao-text-btn.is-danger {
  color: var(--lint-error);
}

.bs-giao-dp4-winner {
  display: flex;
  align-items: center;
  justify-content: space-between;
  flex-wrap: wrap;
  gap: 10px;
  padding: 11px 13px;
  border-radius: 9px;
  border: 1px solid var(--bs-ok-border, color-mix(in srgb, var(--ok) 40%, var(--border-subtle)));
  background: var(--bs-ok-bg, color-mix(in srgb, var(--ok) 14%, var(--bg-elevated)));
}

.bs-giao-dp4-card {
  display: flex;
  flex-direction: column;
  gap: 8px;
  padding: 11px 12px;
  border-radius: 9px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
}

.bs-giao-dp4-card.is-winner {
  border-color: var(--bs-ok-border, color-mix(in srgb, var(--ok) 48%, var(--border-subtle)));
  box-shadow: 0 0 0 1px var(--bs-ok-border, color-mix(in srgb, var(--ok) 40%, var(--border-subtle)));
}

.bs-giao-dp4-bars {
  display: grid;
  grid-template-columns: repeat(3, minmax(0, 1fr));
  gap: 10px;
}

@media (max-width: 680px) {
  .bs-giao-dp4-bars {
    grid-template-columns: 1fr;
  }
}

.bs-giao-dp4-metric {
  display: flex;
  flex-direction: column;
  gap: 4px;
}

.bs-giao-dp4-metric-top {
  display: flex;
  align-items: baseline;
  justify-content: space-between;
  gap: 6px;
  font-size: 11px;
  font-variant-numeric: tabular-nums;
}

.bs-giao-mode-seg {
  display: grid;
  grid-template-columns: 1fr 1fr;
  gap: 4px;
  padding: 2px;
  border-radius: 7px;
  background: var(--bg-segmented);
  border: 1px solid var(--bs-giao-control-border, var(--ink-muted));
}

.bs-giao-mode-btn {
  padding: 5px 8px;
  border: none;
  border-radius: 5px;
  background: transparent;
  color: var(--ink-secondary);
  font-size: 11px;
  font-weight: 600;
  cursor: pointer;
}

.bs-giao-mode-btn.is-active {
  background: var(--bg-elevated);
  color: var(--accent-ink);
  box-shadow: 0 1px 2px rgba(var(--shadow-rgb), 0.12);
}

.bs-giao-footer {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 10px;
  padding: 11px 18px;
  background: var(--bg-chrome);
  border-top: 1px solid var(--border-subtle);
  flex-shrink: 0;
  flex-wrap: wrap;
}

.bs-giao-footer-right {
  display: inline-flex;
  align-items: center;
  gap: 8px;
  margin-left: auto;
  flex-wrap: wrap;
}

.bs-giao-btn-disabled {
  opacity: 0.55;
  cursor: not-allowed;
}

.bs-giao-hidden-input {
  display: none;
}
`;

// ---------------------------------------------------------------------------------------------
// Component
// ---------------------------------------------------------------------------------------------

export const DftGiaoModal: React.FC<DftGiaoModalProps> = ({
  open,
  onClose,
  compoundName,
  smiles,
  hasConformerEnsemble = false,
  conformerCount = 0,
  hasActiveSpectrum = false,
  onGenerateDeck,
  onParseAndAverage,
  onRunDp4Plus,
  onOverlaySimulatedSpectrum,
  onSaveDeckFile,
  onCopyDeck,
}) => {
  const baseId = useId();
  const titleId = `${baseId}-title`;
  const presetSelectId = `${baseId}-preset`;
  const customFuncId = `${baseId}-custom-func`;
  const customBasisId = `${baseId}-custom-basis`;
  const customSolventId = `${baseId}-custom-solvent`;
  const customSolventModelId = `${baseId}-custom-solvent-model`;
  const chargeInputId = `${baseId}-charge`;
  const multInputId = `${baseId}-mult`;
  const windowInputId = `${baseId}-window`;
  const nprocsInputId = `${baseId}-nprocs`;
  const maxcoreInputId = `${baseId}-maxcore`;
  const parsePresetId = `${baseId}-parse-preset`;
  const customScale1HSlopeId = `${baseId}-custom-scale-1h-slope`;
  const customScale1HInterceptId = `${baseId}-custom-scale-1h-int`;
  const customScale13CSlopeId = `${baseId}-custom-scale-13c-slope`;
  const customScale13CInterceptId = `${baseId}-custom-scale-13c-int`;
  const energySourceId = `${baseId}-energy-source`;
  const tempInputId = `${baseId}-temp`;
  const dp4LevelId = `${baseId}-dp4-level`;
  const dp4ModeLabelId = `${baseId}-dp4-mode-label`;
  const exp1HInputId = `${baseId}-exp-1h`;
  const exp1HHybInputId = `${baseId}-exp-1h-hyb`;
  const exp13CInputId = `${baseId}-exp-13c`;
  const exp13CHybInputId = `${baseId}-exp-13c-hyb`;

  const idSeqRef = useRef<number>(2);
  const nextId = useCallback((prefix: string): string => {
    idSeqRef.current += 1;
    return `${prefix}-${idSeqRef.current}`;
  }, []);

  const [activeTab, setActiveTab] = useState<DftGiaoTabId>("export_deck");

  // Tab 1 state (Deck Export)
  const [engine, setEngine] = useState<QmEngineId>("orca");
  const [presetId, setPresetId] = useState<DftPresetId>("mpw1pw91_6311g2dp_chcl3");
  const [customFunctional, setCustomFunctional] = useState<string>("mPW1PW91");
  const [customBasis, setCustomBasis] = useState<string>("6-311+G(2d,p)");
  const [customSolvent, setCustomSolvent] = useState<string>("chloroform");
  const [customSolventModel, setCustomSolventModel] = useState<SolventModelId>("smd");
  const [chargeText, setChargeText] = useState<string>("0");
  const [multiplicityText, setMultiplicityText] = useState<string>("1");
  const [nprocsText, setNprocsText] = useState<string>("4");
  const [maxcoreText, setMaxcoreText] = useState<string>("2000");
  const [selectedNuclei, setSelectedNuclei] = useState<readonly DftNucleus[]>(["1H", "13C"]);
  const [includeFermiContactJ, setIncludeFermiContactJ] = useState<boolean>(false);
  const [boltzmannWindowKcal, setBoltzmannWindowKcal] = useState<number>(5.0);
  const [generatedDecks, setGeneratedDecks] = useState<readonly DftDeckOutputDto[]>([]);
  const [selectedDeckIndex, setSelectedDeckIndex] = useState<number>(0);
  const [deckStatus, setDeckStatus] = useState<StatusBanner | null>(null);

  // Tab 2 state (Boltzmann Parse & Overlay)
  const [conformerEntries, setConformerEntries] = useState<readonly EditableConformerEntry[]>([
    { id: "conf-1", label: "conf_01.out", content: "", byteSize: 0, isLargeFile: false },
  ]);
  const [parsePreset, setParsePreset] = useState<DftPresetId>("mpw1pw91_6311g2dp_chcl3");
  const [customScale1HSlope, setCustomScale1HSlope] = useState<string>("-1.0936");
  const [customScale1HIntercept, setCustomScale1HIntercept] = useState<string>("31.8018");
  const [customScale13CSlope, setCustomScale13CSlope] = useState<string>("-1.0533");
  const [customScale13CIntercept, setCustomScale13CIntercept] = useState<string>("186.5242");
  const [energySource, setEnergySource] = useState<EnergySourceId>("auto");
  const [temperatureText, setTemperatureText] = useState<string>("298.15");
  const [expShiftByIndex, setExpShiftByIndex] = useState<Readonly<Record<number, string>>>({});
  const [boltzmannResult, setBoltzmannResult] = useState<DftGiaoBoltzmannResult | null>(null);
  const [overlayNucleus, setOverlayNucleus] = useState<DftNucleus>("1H");
  const [parseStatus, setParseStatus] = useState<StatusBanner | null>(null);

  // Tab 3 state (DP4+ Diastereomer Referee)
  const [dp4Level, setDp4Level] = useState<Dp4LevelId>("mpw1pw91631_pcm");
  const [dp4ComputedKind, setDp4ComputedKind] = useState<Dp4ComputedKind>("shielding");
  const [dp4ShieldingPreset, setDp4ShieldingPreset] = useState<DftPresetId | null>(null);
  const [dp4Exp1H, setDp4Exp1H] = useState<string>("");
  const [dp4Hyb1H, setDp4Hyb1H] = useState<string>("");
  const [dp4Exp13C, setDp4Exp13C] = useState<string>("");
  const [dp4Hyb13C, setDp4Hyb13C] = useState<string>("");
  const [dp4Candidates, setDp4Candidates] = useState<readonly EditableDp4Candidate[]>([
    { id: "cand-1", label: "Isomer A", h1ComputedText: "", c13ComputedText: "" },
    { id: "cand-2", label: "Isomer B", h1ComputedText: "", c13ComputedText: "" },
  ]);
  const [dp4Result, setDp4Result] = useState<Dp4ReportDto | null>(null);
  const [dp4Status, setDp4Status] = useState<StatusBanner | null>(null);

  const [busyTask, setBusyTask] = useState<string | null>(null);
  const isBusy = busyTask !== null;

  const mountedRef = useRef(true);
  const openRef = useRef(open);
  const isBusyRef = useRef(false);
  const sessionSeqRef = useRef(0);
  const runSeqRef = useRef(0);
  const wasOpenRef = useRef(false);
  const prevContextRef = useRef(`${compoundName ?? ""}::${smiles ?? ""}`);
  const dialogRef = useRef<HTMLDivElement | null>(null);
  const fileInputRef = useRef<HTMLInputElement | null>(null);
  const tabRefs = useRef(new Map<DftGiaoTabId, HTMLButtonElement>());
  const engineRefs = useRef(new Map<QmEngineId, HTMLButtonElement>());
  const dp4ModeRefs = useRef(new Map<Dp4ComputedKind, HTMLButtonElement>());
  useModalFocusTrap(open, dialogRef);

  useEffect(() => {
    openRef.current = open;
  }, [open]);

  useEffect(() => {
    isBusyRef.current = isBusy;
  }, [isBusy]);

  useEffect(() => {
    mountedRef.current = true;
    return () => {
      mountedRef.current = false;
    };
  }, []);

  // Reopen clears stale status banners; close invalidates any in-flight async operations.
  useEffect(() => {
    if (open && !wasOpenRef.current) {
      sessionSeqRef.current += 1;
      setDeckStatus(null);
      setParseStatus(null);
      setDp4Status(null);
    } else if (!open && wasOpenRef.current) {
      sessionSeqRef.current += 1;
      runSeqRef.current += 1;
      isBusyRef.current = false;
      setBusyTask(null);
    }
    wasOpenRef.current = open;
  }, [open]);

  // Invalidate stale runs, deck outputs, and experimental shift indices when the active compound changes.
  useEffect(() => {
    const nextCtx = `${compoundName ?? ""}::${smiles ?? ""}`;
    if (prevContextRef.current === nextCtx) return;
    prevContextRef.current = nextCtx;
    sessionSeqRef.current += 1;
    runSeqRef.current += 1;
    isBusyRef.current = false;
    setBusyTask(null);
    setGeneratedDecks([]);
    setSelectedDeckIndex(0);
    setDeckStatus(null);
    setExpShiftByIndex({});
    setBoltzmannResult(null);
    setParseStatus(null);
    setDp4Result(null);
    setDp4Status(null);
    setDp4ShieldingPreset(null);
  }, [compoundName, smiles]);

  useEffect(() => {
    if (!open) return;
    const onKeyDown = (e: KeyboardEvent): void => {
      if (e.isComposing) return;
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopPropagation();
        if (!isBusyRef.current) onClose();
      }
    };
    window.addEventListener("keydown", onKeyDown, true);
    return () => window.removeEventListener("keydown", onKeyDown, true);
  }, [open, onClose]);

  const parsedCharge = clampInt(chargeText, -20, 20, 0);
  const parsedMultiplicity = clampInt(multiplicityText, 1, 21, 1);
  const parsedNprocs = clampInt(nprocsText, 1, 256, 4);
  const parsedMaxcore = clampInt(maxcoreText, 256, 262_144, 2000);

  const customLevelError = useMemo<string | null>(() => {
    if (presetId !== "custom") return null;
    if (!customFunctional.trim() || !customBasis.trim()) {
      return "Provide both a custom functional and basis set keyword.";
    }
    return null;
  }, [presetId, customFunctional, customBasis]);

  const deckRequest = useMemo<DftGiaoDeckRequest>(
    () => ({
      title: compoundName?.trim() || "BondSmith_NMR",
      engine,
      preset: presetId,
      custom_level:
        presetId === "custom"
          ? {
              functional: customFunctional.trim(),
              basis: customBasis.trim(),
              solvent: customSolvent.trim() || null,
              solvent_model: customSolventModel,
            }
          : null,
      charge: parsedCharge,
      multiplicity: parsedMultiplicity,
      nprocs: parsedNprocs,
      maxcore_mb: parsedMaxcore,
      compute_j_couplings: engine !== "xtb_crest" && includeFermiContactJ,
      nuclei: selectedNuclei.length > 0 ? selectedNuclei : ["1H", "13C"],
      boltzmann_window_kcal: boltzmannWindowKcal,
    }),
    [
      compoundName,
      engine,
      presetId,
      customFunctional,
      customBasis,
      customSolvent,
      customSolventModel,
      parsedCharge,
      parsedMultiplicity,
      parsedNprocs,
      parsedMaxcore,
      includeFermiContactJ,
      selectedNuclei,
      boltzmannWindowKcal,
    ],
  );

  // Clear previously generated decks whenever parameters change so stale decks are never saved.
  useEffect(() => {
    setGeneratedDecks([]);
    setSelectedDeckIndex(0);
  }, [deckRequest]);

  const customScalingEval = useMemo<
    | { readonly ok: true; readonly overrides: readonly LinearScalingParamsDto[] }
    | { readonly ok: false; readonly error: string }
  >(() => {
    if (parsePreset !== "custom") return { ok: true, overrides: [] };
    const parsePair = (
      nuc: "1H" | "13C",
      slopeRaw: string,
      intRaw: string,
    ): { readonly ok: true; readonly entry: LinearScalingParamsDto } | { readonly ok: false; readonly error: string } => {
      const slopeTrim = slopeRaw.trim();
      const intTrim = intRaw.trim();
      if (!slopeTrim || !intTrim) {
        return { ok: false, error: `Provide both ${nuc} scaling slope and intercept for Custom Level.` };
      }
      const slope = Number(slopeTrim);
      const intercept = Number(intTrim);
      if (!Number.isFinite(slope) || slope < -2.0 || slope > -0.5) {
        return { ok: false, error: `${nuc} scaling slope must be a finite number in [-2.0, -0.5].` };
      }
      if (!Number.isFinite(intercept) || Math.abs(intercept) > 100_000) {
        return { ok: false, error: `${nuc} scaling intercept must be a finite value within +/- 100,000 ppm.` };
      }
      return {
        ok: true,
        entry: {
          nucleus: nuc,
          slope,
          intercept,
          reference_compound: "TMS",
          provenance: "user_override",
          source: "User custom linear scaling",
        },
      };
    };
    const h1 = parsePair("1H", customScale1HSlope, customScale1HIntercept);
    if (!h1.ok) return h1;
    const c13 = parsePair("13C", customScale13CSlope, customScale13CIntercept);
    if (!c13.ok) return c13;
    return { ok: true, overrides: [h1.entry, c13.entry] };
  }, [
    parsePreset,
    customScale1HSlope,
    customScale1HIntercept,
    customScale13CSlope,
    customScale13CIntercept,
  ]);

  const customScalingError = customScalingEval.ok ? null : customScalingEval.error;

  const hasExpShifts = useMemo(
    () => Object.values(expShiftByIndex).some((v) => v.trim() !== ""),
    [expShiftByIndex],
  );

  const activeDeck: DftDeckOutputDto | null =
    generatedDecks[selectedDeckIndex] ?? generatedDecks[0] ?? null;
  const activePreset = useMemo(() => getPresetById(presetId), [presetId]);
  const parsePresetObj = useMemo(() => getPresetById(parsePreset), [parsePreset]);

  const selectEngine = useCallback(
    (nextEngine: QmEngineId) => {
      if (isBusyRef.current) return;
      setEngine(nextEngine);
      if (nextEngine === "gaussian" && presetId === "pbe0_pcsseg2_chcl3") {
        setPresetId("mpw1pw91_6311g2dp_chcl3");
        setDeckStatus({
          tone: "info",
          text: "Switched preset to mPW1PW91/6-311+G(2d,p) because Gaussian 16 has no built-in pcSseg-2 basis.",
        });
      }
    },
    [presetId],
  );

  const toggleNucleus = useCallback((nuc: DftNucleus) => {
    if (isBusyRef.current) return;
    setSelectedNuclei((prev) => {
      if (prev.includes(nuc)) {
        return prev.length > 1 ? prev.filter((item) => item !== nuc) : prev;
      }
      return [...prev, nuc];
    });
  }, []);

  const switchTab = useCallback((nextTab: DftGiaoTabId) => {
    if (isBusyRef.current) return;
    runSeqRef.current += 1;
    setActiveTab(nextTab);
  }, []);

  const handleGenerateDeck = useCallback(async () => {
    if (isBusyRef.current || !onGenerateDeck || customLevelError) return;
    if (engine === "gaussian" && presetId === "pbe0_pcsseg2_chcl3") {
      setDeckStatus({
        tone: "error",
        text: "Gaussian 16 has no built-in pcSseg-2 basis; choose ORCA 6 or a Gaussian-compatible preset.",
      });
      return;
    }
    const runSeq = ++runSeqRef.current;
    const sessionSeq = sessionSeqRef.current;
    const isCurrent = (): boolean =>
      mountedRef.current &&
      openRef.current &&
      runSeq === runSeqRef.current &&
      sessionSeq === sessionSeqRef.current;

    isBusyRef.current = true;
    setBusyTask("Generating QM input deck...");
    setDeckStatus(null);
    try {
      const res = await onGenerateDeck(deckRequest);
      if (!isCurrent()) return;
      if (res.ok && res.decks.length > 0) {
        setGeneratedDecks(res.decks);
        setSelectedDeckIndex(0);
        const allWarnings = [
          ...(res.warnings ?? []),
          ...res.decks.flatMap((d) => d.warnings ?? []),
        ];
        const warnText = allWarnings.length > 0 ? ` Note: ${allWarnings.join("; ")}` : "";
        setDeckStatus({
          tone: "ok",
          text: `Generated ${res.decks.length} deck${res.decks.length === 1 ? "" : "s"} (${res.decks[0]!.file_name}).${warnText}`,
        });
      } else {
        setGeneratedDecks([]);
        setDeckStatus({
          tone: "error",
          text: res.error || "DFT engine returned no input decks.",
        });
      }
    } catch (err) {
      if (!isCurrent()) return;
      setDeckStatus({
        tone: "error",
        text: err instanceof Error ? err.message : String(err),
      });
    } finally {
      if (isCurrent()) {
        isBusyRef.current = false;
        setBusyTask(null);
      }
    }
  }, [onGenerateDeck, customLevelError, engine, presetId, deckRequest]);

  const handleCopyDeck = useCallback(async () => {
    if (isBusyRef.current || !activeDeck) return;
    const runSeq = ++runSeqRef.current;
    const sessionSeq = sessionSeqRef.current;
    const isCurrent = (): boolean =>
      mountedRef.current &&
      openRef.current &&
      runSeq === runSeqRef.current &&
      sessionSeq === sessionSeqRef.current;

    isBusyRef.current = true;
    setBusyTask("Copying deck...");
    setDeckStatus(null);
    try {
      if (onCopyDeck) {
        await onCopyDeck(activeDeck.deck);
      } else if (navigator.clipboard?.writeText) {
        await navigator.clipboard.writeText(activeDeck.deck);
      } else {
        const prevActive =
          document.activeElement instanceof HTMLElement ? document.activeElement : null;
        const container = dialogRef.current ?? document.body;
        const ta = document.createElement("textarea");
        ta.value = activeDeck.deck;
        ta.setAttribute("readonly", "");
        ta.style.position = "fixed";
        ta.style.opacity = "0";
        ta.style.pointerEvents = "none";
        try {
          container.appendChild(ta);
          ta.focus({ preventScroll: true });
          ta.select();
          const copied = document.execCommand("copy");
          if (!copied) {
            throw new Error("Copy command was rejected by the browser.");
          }
        } finally {
          ta.remove();
          if (prevActive && prevActive.isConnected) {
            prevActive.focus({ preventScroll: true });
          }
        }
      }
      if (isCurrent()) {
        setDeckStatus({
          tone: "ok",
          text: `Copied ${activeDeck.file_name} (${activeDeck.deck.split("\n").length} lines) to clipboard.`,
        });
      }
    } catch (err) {
      if (isCurrent()) {
        setDeckStatus({
          tone: "error",
          text: `Clipboard copy failed: ${err instanceof Error ? err.message : String(err)}`,
        });
      }
    } finally {
      if (isCurrent()) {
        isBusyRef.current = false;
        setBusyTask(null);
      }
    }
  }, [activeDeck, onCopyDeck]);

  const handleSaveDeck = useCallback(async () => {
    if (isBusyRef.current || !activeDeck) return;
    const ext = buildDeckExtension(activeDeck.engine, activeDeck.file_name);
    const payload: DftGiaoSaveDeckRequest = {
      engine: activeDeck.engine,
      file_name: activeDeck.file_name,
      file_extension: ext,
      deck: activeDeck.deck,
    };

    if (onSaveDeckFile) {
      const runSeq = ++runSeqRef.current;
      const sessionSeq = sessionSeqRef.current;
      const isCurrent = (): boolean =>
        mountedRef.current &&
        openRef.current &&
        runSeq === runSeqRef.current &&
        sessionSeq === sessionSeqRef.current;

      isBusyRef.current = true;
      setBusyTask("Saving deck file...");
      setDeckStatus(null);
      try {
        const res = await onSaveDeckFile(payload);
        if (!isCurrent()) return;
        if (typeof res === "object" && res !== null) {
          if (res.cancelled) {
            setDeckStatus(null);
          } else if (res.ok) {
            setDeckStatus({
              tone: "ok",
              text: res.message || `Saved ${res.saved_path || payload.file_name}.`,
            });
          } else {
            setDeckStatus({
              tone: "error",
              text: res.message || "Could not save deck file.",
            });
          }
        } else if (res !== false) {
          setDeckStatus({
            tone: "ok",
            text: `Saved ${payload.file_name}.`,
          });
        }
      } catch (err) {
        if (isCurrent()) {
          setDeckStatus({
            tone: "error",
            text: err instanceof Error ? err.message : String(err),
          });
        }
      } finally {
        if (isCurrent()) {
          isBusyRef.current = false;
          setBusyTask(null);
        }
      }
      return;
    }

    // Browser download fallback with guaranteed cleanup and deferred Blob URL revocation.
    const url = URL.createObjectURL(new Blob([payload.deck], { type: "text/plain;charset=utf-8" }));
    const link = document.createElement("a");
    link.href = url;
    link.download = payload.file_name;
    try {
      document.body.appendChild(link);
      link.click();
      setDeckStatus({
        tone: "info",
        text: `Download started: ${payload.file_name}.`,
      });
    } catch (err) {
      setDeckStatus({
        tone: "error",
        text: `Download failed: ${err instanceof Error ? err.message : String(err)}`,
      });
    } finally {
      link.remove();
      window.setTimeout(() => URL.revokeObjectURL(url), 1000);
    }
  }, [activeDeck, onSaveDeckFile]);

  const handleLoadFiles = useCallback(
    async (files: FileList | null) => {
      if (isBusyRef.current || !files || files.length === 0) return;

      const existingNonEmpty = conformerEntries.filter((e) => e.content.trim().length > 0);
      if (existingNonEmpty.length + files.length > MAX_QM_CONFORMERS) {
        setParseStatus({
          tone: "error",
          text: `Conformer limit exceeded: maximum ${MAX_QM_CONFORMERS} conformer outputs allowed.`,
        });
        return;
      }

      // Enforce 32 MiB per-file cap and 64 MiB batch cap BEFORE calling file.text().
      const existingBytes = existingNonEmpty.reduce((acc, e) => acc + e.byteSize, 0);
      let batchBytes = existingBytes;
      const acceptedFiles: File[] = [];
      for (let i = 0; i < files.length; i += 1) {
        const file = files[i];
        if (!file) continue;
        if (file.size > MAX_QM_OUTPUT_BYTES) {
          setParseStatus({
            tone: "error",
            text: `File "${file.name}" (${formatByteSize(file.size)}) exceeds the 32 MiB per-file QM output limit.`,
          });
          return;
        }
        batchBytes += file.size;
        if (batchBytes > MAX_QM_BATCH_BYTES) {
          setParseStatus({
            tone: "error",
            text: `Total conformer output size exceeds the ${formatByteSize(MAX_QM_BATCH_BYTES)} batch limit.`,
          });
          return;
        }
        acceptedFiles.push(file);
      }

      if (acceptedFiles.length === 0) return;

      const runSeq = ++runSeqRef.current;
      const sessionSeq = sessionSeqRef.current;
      const isCurrent = (): boolean =>
        mountedRef.current &&
        openRef.current &&
        runSeq === runSeqRef.current &&
        sessionSeq === sessionSeqRef.current;

      isBusyRef.current = true;
      setBusyTask("Reading conformer files...");
      setParseStatus(null);
      try {
        const loaded: EditableConformerEntry[] = [];
        for (const file of acceptedFiles) {
          const content = await file.text();
          if (!isCurrent()) return;
          const byteSize = new TextEncoder().encode(content).byteLength;
          if (byteSize > MAX_QM_OUTPUT_BYTES) {
            throw new Error(
              `Decoded content of "${file.name}" (${formatByteSize(byteSize)}) exceeds the 32 MiB limit.`,
            );
          }
          loaded.push({
            id: nextId("file"),
            label: file.name,
            content,
            byteSize,
            isLargeFile: byteSize > TEXTAREA_PREVIEW_LIMIT_BYTES,
          });
        }
        if (!isCurrent() || loaded.length === 0) return;
        setConformerEntries((prev) => {
          const nonEmpty = prev.filter((p) => p.content.trim().length > 0);
          return [...nonEmpty, ...loaded];
        });
        setExpShiftByIndex({});
        setBoltzmannResult(null);
        setParseStatus({
          tone: "info",
          text: `Loaded ${loaded.length} conformer output file${loaded.length === 1 ? "" : "s"}.`,
        });
      } catch (err) {
        if (isCurrent()) {
          setParseStatus({
            tone: "error",
            text: `Could not read conformer file: ${err instanceof Error ? err.message : String(err)}`,
          });
        }
      } finally {
        if (isCurrent()) {
          isBusyRef.current = false;
          setBusyTask(null);
        }
      }
    },
    [conformerEntries, nextId],
  );

  const handleParseAndAverage = useCallback(async () => {
    if (isBusyRef.current || !onParseAndAverage) return;
    if (!customScalingEval.ok) {
      setParseStatus({ tone: "error", text: customScalingEval.error });
      return;
    }
    const nonEmpty = conformerEntries.filter((c) => c.content.trim().length > 0);
    if (nonEmpty.length === 0) {
      setParseStatus({
        tone: "error",
        text: "Paste or load at least one ORCA .out, Gaussian .log, or xTB .xyz output first.",
      });
      return;
    }

    let totalBytes = 0;
    for (const c of nonEmpty) {
      if (c.byteSize > MAX_QM_OUTPUT_BYTES) {
        setParseStatus({
          tone: "error",
          text: `Conformer "${c.label}" (${formatByteSize(c.byteSize)}) exceeds the ${formatByteSize(MAX_QM_OUTPUT_BYTES)} per-file limit.`,
        });
        return;
      }
      totalBytes += c.byteSize;
    }
    if (totalBytes > MAX_QM_BATCH_BYTES) {
      setParseStatus({
        tone: "error",
        text: `Total conformer output size (${formatByteSize(totalBytes)}) exceeds the ${formatByteSize(MAX_QM_BATCH_BYTES)} batch limit.`,
      });
      return;
    }

    const tempK = clampTemperatureK(Number(temperatureText));
    setTemperatureText(String(tempK));

    const experimentalShifts: ExperimentalShiftDto[] = [];
    for (const [idxStr, raw] of Object.entries(expShiftByIndex)) {
      const atomIndex = Number.parseInt(idxStr, 10);
      const shiftVal = Number(raw);
      if (raw.trim() && Number.isInteger(atomIndex) && atomIndex >= 1 && Number.isFinite(shiftVal)) {
        experimentalShifts.push({ atom_index: atomIndex, shift_ppm: shiftVal });
      }
    }

    const req: DftGiaoParseRequest = {
      conformer_outputs: nonEmpty.map((c) => ({
        conformer_id: c.id,
        label: c.label.trim() || c.id,
        content: c.content,
      })),
      preset: parsePreset,
      temperature_k: tempK,
      max_rel_energy_kcal_mol: null,
      energy_source: energySource,
      ...(customScalingEval.overrides.length > 0
        ? { custom_scaling: customScalingEval.overrides }
        : null),
      experimental_shifts: experimentalShifts,
    };

    const runSeq = ++runSeqRef.current;
    const sessionSeq = sessionSeqRef.current;
    const isCurrent = (): boolean =>
      mountedRef.current &&
      openRef.current &&
      runSeq === runSeqRef.current &&
      sessionSeq === sessionSeqRef.current;

    isBusyRef.current = true;
    setBusyTask("Parsing GIAO outputs and averaging...");
    setParseStatus(null);
    try {
      const res = await onParseAndAverage(req);
      if (!isCurrent()) return;
      if (res.ok) {
        setBoltzmannResult(res);
        const firstNuc = res.shifts[0]?.nucleus;
        if (firstNuc) setOverlayNucleus(firstNuc);
        setParseStatus({
          tone: "ok",
          text: `Boltzmann-averaged ${res.conformers.length} conformer${res.conformers.length === 1 ? "" : "s"} at ${res.temperature_k.toFixed(2)} K (${res.shifts.length} shielding tensors).`,
        });
      } else {
        setBoltzmannResult(null);
        setParseStatus({
          tone: "error",
          text: res.error || "Unable to parse conformer outputs.",
        });
      }
    } catch (err) {
      if (isCurrent()) {
        setParseStatus({
          tone: "error",
          text: err instanceof Error ? err.message : String(err),
        });
      }
    } finally {
      if (isCurrent()) {
        isBusyRef.current = false;
        setBusyTask(null);
      }
    }
  }, [
    onParseAndAverage,
    customScalingEval,
    conformerEntries,
    temperatureText,
    expShiftByIndex,
    parsePreset,
    energySource,
  ]);

  // Live recomputation of error_ppm, MAE, RMSD, and max_abs_err_ppm on inline experimental edits.
  const evaluatedBoltzmann = useMemo<DftGiaoBoltzmannResult | null>(() => {
    if (!boltzmannResult) return null;
    const shifts: AtomBoltzmannShiftDto[] = boltzmannResult.shifts.map((row) => {
      const hasEdit = Object.prototype.hasOwnProperty.call(expShiftByIndex, row.atom_index);
      const raw = expShiftByIndex[row.atom_index];
      const expVal = hasEdit
        ? raw !== undefined && raw.trim() !== "" && Number.isFinite(Number(raw))
          ? Number(raw)
          : null
        : row.experimental_ppm;
      const err = expVal !== null ? row.shift_ppm - expVal : null;
      return {
        ...row,
        experimental_ppm: expVal,
        error_ppm: err,
      };
    });

    const nucleiPresent = Array.from(new Set(shifts.map((s) => s.nucleus)));
    const errorStats: NucleusErrorStatsDto[] = [];
    for (const nuc of nucleiPresent) {
      const prevStat = boltzmannResult.error_stats.find((st) => st.nucleus === nuc);
      // Group by equivalence_class so each symmetry group counts once (matching Rust).
      const byClass = new Map<number, number>();
      for (const row of shifts) {
        if (row.nucleus === nuc && row.error_ppm !== null && !byClass.has(row.equivalence_class)) {
          byClass.set(row.equivalence_class, Math.abs(row.error_ppm));
        }
      }
      const absErrs = Array.from(byClass.values());
      if (absErrs.length === 0) continue;
      const mae = absErrs.reduce((a, b) => a + b, 0) / absErrs.length;
      const rmsd = Math.sqrt(absErrs.reduce((a, b) => a + b * b, 0) / absErrs.length);
      const maxAbs = Math.max(...absErrs);
      errorStats.push({
        nucleus: nuc,
        count: absErrs.length,
        mae_ppm: mae,
        rmsd_ppm: rmsd,
        max_abs_err_ppm: maxAbs,
        corrected_mae_ppm: prevStat?.corrected_mae_ppm ?? null,
        fit_slope: prevStat?.fit_slope ?? null,
        fit_intercept_ppm: prevStat?.fit_intercept_ppm ?? null,
      });
    }

    return {
      ...boltzmannResult,
      shifts,
      error_stats: errorStats,
    };
  }, [boltzmannResult, expShiftByIndex]);

  const availableOverlayNuclei = useMemo<readonly DftNucleus[]>(() => {
    if (!evaluatedBoltzmann) return [];
    return Array.from(new Set(evaluatedBoltzmann.shifts.map((s) => s.nucleus)));
  }, [evaluatedBoltzmann]);

  const handleOverlaySimulatedSpectrum = useCallback(async () => {
    if (
      isBusyRef.current ||
      !onOverlaySimulatedSpectrum ||
      !evaluatedBoltzmann ||
      evaluatedBoltzmann.shifts.length === 0
    ) {
      return;
    }
    const chosenNucleus = availableOverlayNuclei.includes(overlayNucleus)
      ? overlayNucleus
      : availableOverlayNuclei[0] ?? "1H";
    const matchingShifts = evaluatedBoltzmann.shifts.filter((s) => s.nucleus === chosenNucleus);
    if (matchingShifts.length === 0) {
      setParseStatus({
        tone: "error",
        text: `No calculated ${chosenNucleus} shifts available to overlay.`,
      });
      return;
    }

    const runSeq = ++runSeqRef.current;
    const sessionSeq = sessionSeqRef.current;
    const isCurrent = (): boolean =>
      mountedRef.current &&
      openRef.current &&
      runSeq === runSeqRef.current &&
      sessionSeq === sessionSeqRef.current;

    isBusyRef.current = true;
    setBusyTask("Overlaying simulated 1D spectrum...");
    setParseStatus(null);
    try {
      const res = await onOverlaySimulatedSpectrum({
        compound_name: compoundName?.trim() || "DFT-GIAO Boltzmann",
        report: evaluatedBoltzmann,
        options: defaultSpectrumOptionsFor(chosenNucleus),
      });
      if (!isCurrent()) return;
      if (res === false) {
        setParseStatus({
          tone: "error",
          text: "Overlay could not be applied to the active spectrum viewport.",
        });
      } else {
        setParseStatus({
          tone: "ok",
          text: `Overlaid ${matchingShifts.length} simulated ${chosenNucleus} resonances onto the 1D NMR canvas.`,
        });
      }
    } catch (err) {
      if (isCurrent()) {
        setParseStatus({
          tone: "error",
          text: err instanceof Error ? err.message : String(err),
        });
      }
    } finally {
      if (isCurrent()) {
        isBusyRef.current = false;
        setBusyTask(null);
      }
    }
  }, [
    onOverlaySimulatedSpectrum,
    evaluatedBoltzmann,
    availableOverlayNuclei,
    overlayNucleus,
    compoundName,
  ]);

  // Import RAW Boltzmann-averaged isotropic shieldings (sigma_iso_ppm), NEVER CHESHIRE-scaled shifts!
  const handleImportFromBoltzmannToDp4 = useCallback(() => {
    if (isBusyRef.current || !evaluatedBoltzmann || evaluatedBoltzmann.shifts.length === 0) return;

    // Deduplicate by equivalence_class so symmetry-equivalent atoms contribute one signal.
    const uniqueByClass = (nuc: "1H" | "13C"): AtomBoltzmannShiftDto[] => {
      const seen = new Set<number>();
      const out: AtomBoltzmannShiftDto[] = [];
      for (const row of evaluatedBoltzmann.shifts) {
        if (row.nucleus === nuc && !seen.has(row.equivalence_class)) {
          seen.add(row.equivalence_class);
          out.push(row);
        }
      }
      return out;
    };

    const h1All = uniqueByClass("1H");
    const c13All = uniqueByClass("13C");
    const h1Assigned = h1All.filter((r) => r.experimental_ppm !== null);
    const c13Assigned = c13All.filter((r) => r.experimental_ppm !== null);
    const useH1 = h1Assigned.length > 0 ? h1Assigned : h1All;
    const useC13 = c13Assigned.length > 0 ? c13Assigned : c13All;

    setDp4ComputedKind("shielding");
    setDp4ShieldingPreset(evaluatedBoltzmann.preset);
    setDp4Exp1H(
      h1Assigned.length > 0 ? h1Assigned.map((r) => r.experimental_ppm!.toFixed(2)).join(", ") : "",
    );
    setDp4Exp13C(
      c13Assigned.length > 0 ? c13Assigned.map((r) => r.experimental_ppm!.toFixed(2)).join(", ") : "",
    );
    setDp4Hyb1H(useH1.map((r) => (r.shift_ppm >= 4.5 ? "sp2" : "sp3")).join(", "));
    setDp4Hyb13C(useC13.map((r) => (r.shift_ppm >= 100.0 ? "sp2" : "sp3")).join(", "));

    setDp4Candidates((prev) => {
      const importedLabel = `${compoundName?.trim() || "Candidate 1"} (Boltzmann)`;
      const h1Sigma = useH1.map((r) => r.sigma_iso_ppm.toFixed(4)).join(", ");
      const c13Sigma = useC13.map((r) => r.sigma_iso_ppm.toFixed(4)).join(", ");
      if (prev.length === 0) {
        return [
          { id: nextId("cand"), label: importedLabel, h1ComputedText: h1Sigma, c13ComputedText: c13Sigma },
          { id: nextId("cand"), label: "Isomer B", h1ComputedText: "", c13ComputedText: "" },
        ];
      }
      return prev.map((cand, idx) =>
        idx === 0
          ? {
              ...cand,
              label: importedLabel,
              h1ComputedText: h1Sigma,
              c13ComputedText: c13Sigma,
            }
          : cand,
      );
    });

    const missingExpNote =
      (useH1.length > 0 && h1Assigned.length === 0) || (useC13.length > 0 && c13Assigned.length === 0)
        ? " Enter matching experimental shifts and verify sp2/sp3 hybridizations before running DP4+."
        : " Verify sp2/sp3 hybridizations and enter raw shieldings for the remaining candidates.";

    setDp4Status({
      tone: "info",
      text: `Imported raw Boltzmann isotropic shieldings (sigma_iso_ppm, unscaled) into Candidate 1.${missingExpNote}`,
    });
  }, [evaluatedBoltzmann, compoundName, nextId]);

  const handleRunDp4Plus = useCallback(async () => {
    if (isBusyRef.current || !onRunDp4Plus) return;

    if (dp4Candidates.length < 2 || dp4Candidates.length > 64) {
      setDp4Status({
        tone: "error",
        text: "DP4+ requires between 2 and 64 candidate isomers.",
      });
      return;
    }

    const exp1HRes = parseStrictNumberList(dp4Exp1H);
    if (!exp1HRes.ok) {
      setDp4Status({ tone: "error", text: `Invalid experimental 1H shift "${exp1HRes.badToken}".` });
      return;
    }
    const exp13CRes = parseStrictNumberList(dp4Exp13C);
    if (!exp13CRes.ok) {
      setDp4Status({ tone: "error", text: `Invalid experimental 13C shift "${exp13CRes.badToken}".` });
      return;
    }
    if (exp1HRes.values.length === 0 && exp13CRes.values.length === 0) {
      setDp4Status({
        tone: "error",
        text: "Provide experimental 1H and/or 13C chemical shifts before running DP4+.",
      });
      return;
    }

    const hyb1HRes = parseHybridizationList(dp4Hyb1H);
    if (!hyb1HRes.ok) {
      setDp4Status({
        tone: "error",
        text: `Invalid 1H hybridization "${hyb1HRes.badToken}". Use sp2 or sp3.`,
      });
      return;
    }
    const hyb13CRes = parseHybridizationList(dp4Hyb13C);
    if (!hyb13CRes.ok) {
      setDp4Status({
        tone: "error",
        text: `Invalid 13C hybridization "${hyb13CRes.badToken}". Use sp2 or sp3.`,
      });
      return;
    }

    if (exp1HRes.values.length > 0 && hyb1HRes.values.length !== exp1HRes.values.length) {
      setDp4Status({
        tone: "error",
        text: `Provide ${exp1HRes.values.length} 1H hybridization label${exp1HRes.values.length === 1 ? "" : "s"} (sp2 or sp3) to match experimental 1H shifts.`,
      });
      return;
    }
    if (exp13CRes.values.length > 0 && hyb13CRes.values.length !== exp13CRes.values.length) {
      setDp4Status({
        tone: "error",
        text: `Provide ${exp13CRes.values.length} 13C hybridization label${exp13CRes.values.length === 1 ? "" : "s"} (sp2 or sp3) to match experimental 13C shifts.`,
      });
      return;
    }

    // Validate unique non-empty candidate labels and matching computed lengths.
    const seenLabels = new Set<string>();
    const candidateInputs: Dp4CandidateInputDto[] = [];
    for (const cand of dp4Candidates) {
      const label = cand.label.trim();
      if (!label) {
        setDp4Status({ tone: "error", text: "Every DP4+ candidate must have a non-empty name." });
        return;
      }
      if (seenLabels.has(label)) {
        setDp4Status({
          tone: "error",
          text: `Duplicate candidate name "${label}". Each candidate must have a unique name.`,
        });
        return;
      }
      seenLabels.add(label);

      const calcHRes = parseStrictNumberList(cand.h1ComputedText);
      if (!calcHRes.ok) {
        setDp4Status({
          tone: "error",
          text: `Invalid 1H value "${calcHRes.badToken}" in candidate "${label}".`,
        });
        return;
      }
      const calcCRes = parseStrictNumberList(cand.c13ComputedText);
      if (!calcCRes.ok) {
        setDp4Status({
          tone: "error",
          text: `Invalid 13C value "${calcCRes.badToken}" in candidate "${label}".`,
        });
        return;
      }

      if (exp1HRes.values.length > 0 && calcHRes.values.length !== exp1HRes.values.length) {
        setDp4Status({
          tone: "error",
          text: `Candidate "${label}" has ${calcHRes.values.length} 1H values; expected ${exp1HRes.values.length}.`,
        });
        return;
      }
      if (exp13CRes.values.length > 0 && calcCRes.values.length !== exp13CRes.values.length) {
        setDp4Status({
          tone: "error",
          text: `Candidate "${label}" has ${calcCRes.values.length} 13C values; expected ${exp13CRes.values.length}.`,
        });
        return;
      }

      const observations: Dp4ObservationDto[] = [];
      for (let i = 0; i < exp1HRes.values.length; i += 1) {
        observations.push({
          nucleus: "1H",
          hybridization: hyb1HRes.values[i]!,
          experimental_ppm: exp1HRes.values[i]!,
          computed: { kind: dp4ComputedKind, ppm: calcHRes.values[i]! },
        });
      }
      for (let i = 0; i < exp13CRes.values.length; i += 1) {
        observations.push({
          nucleus: "13C",
          hybridization: hyb13CRes.values[i]!,
          experimental_ppm: exp13CRes.values[i]!,
          computed: { kind: dp4ComputedKind, ppm: calcCRes.values[i]! },
        });
      }
      candidateInputs.push({ label, observations });
    }

    const req: DftGiaoDp4PlusRequest = {
      candidates: candidateInputs,
      options: {
        level: dp4Level,
        shielding_preset: dp4ComputedKind === "shielding" ? dp4ShieldingPreset : null,
      },
    };

    const runSeq = ++runSeqRef.current;
    const sessionSeq = sessionSeqRef.current;
    const isCurrent = (): boolean =>
      mountedRef.current &&
      openRef.current &&
      runSeq === runSeqRef.current &&
      sessionSeq === sessionSeqRef.current;

    isBusyRef.current = true;
    setBusyTask("Computing DP4+ probabilities...");
    setDp4Status(null);
    try {
      const res = await onRunDp4Plus(req);
      if (!isCurrent()) return;
      if (res.ok && res.report) {
        setDp4Result(res.report);
        const bestCand = res.report.candidates.find((c) => c.label === res.report!.best_label);
        setDp4Status({
          tone: "ok",
          text: bestCand
            ? `DP4+ favors ${bestCand.label} (${bestCand.dp4_plus.all_pct.toFixed(2)}% combined probability).`
            : "DP4+ evaluation completed.",
        });
      } else {
        setDp4Result(null);
        setDp4Status({
          tone: "error",
          text: res.error || "DP4+ evaluation failed.",
        });
      }
    } catch (err) {
      if (isCurrent()) {
        setDp4Status({
          tone: "error",
          text: err instanceof Error ? err.message : String(err),
        });
      }
    } finally {
      if (isCurrent()) {
        isBusyRef.current = false;
        setBusyTask(null);
      }
    }
  }, [
    onRunDp4Plus,
    dp4Candidates,
    dp4Exp1H,
    dp4Exp13C,
    dp4Hyb1H,
    dp4Hyb13C,
    dp4ComputedKind,
    dp4Level,
    dp4ShieldingPreset,
  ]);

  const handleTabKeyDown = useCallback(
    (e: React.KeyboardEvent<HTMLDivElement>) => {
      if (isBusyRef.current) return;
      const idx = TAB_ORDER.indexOf(activeTab);
      const last = TAB_ORDER.length - 1;
      let nextIdx: number;
      if (e.key === "ArrowRight") nextIdx = idx === last ? 0 : idx + 1;
      else if (e.key === "ArrowLeft") nextIdx = idx === 0 ? last : idx - 1;
      else if (e.key === "Home") nextIdx = 0;
      else if (e.key === "End") nextIdx = last;
      else return;
      e.preventDefault();
      const target = TAB_ORDER[nextIdx];
      if (!target) return;
      switchTab(target);
      tabRefs.current.get(target)?.focus();
    },
    [activeTab, switchTab],
  );

  const handleEngineKeyDown = useCallback(
    (e: React.KeyboardEvent<HTMLDivElement>) => {
      if (isBusyRef.current) return;
      const order = DFT_QM_ENGINES.map((item) => item.id);
      const idx = order.indexOf(engine);
      const last = order.length - 1;
      let nextIdx: number;
      if (e.key === "ArrowRight" || e.key === "ArrowDown") nextIdx = idx === last ? 0 : idx + 1;
      else if (e.key === "ArrowLeft" || e.key === "ArrowUp") nextIdx = idx === 0 ? last : idx - 1;
      else if (e.key === "Home") nextIdx = 0;
      else if (e.key === "End") nextIdx = last;
      else return;
      e.preventDefault();
      const target = order[nextIdx];
      if (!target) return;
      selectEngine(target);
      engineRefs.current.get(target)?.focus();
    },
    [engine, selectEngine],
  );

  const handleDp4ModeKeyDown = useCallback(
    (e: React.KeyboardEvent<HTMLDivElement>) => {
      if (isBusyRef.current) return;
      const order: readonly Dp4ComputedKind[] = ["shielding", "unscaled_shift"];
      const idx = order.indexOf(dp4ComputedKind);
      let nextIdx: number;
      if (e.key === "ArrowRight" || e.key === "ArrowDown" || e.key === "ArrowLeft" || e.key === "ArrowUp") {
        nextIdx = (idx + 1) % order.length;
      } else if (e.key === "Home") {
        nextIdx = 0;
      } else if (e.key === "End") {
        nextIdx = order.length - 1;
      } else {
        return;
      }
      e.preventDefault();
      const target = order[nextIdx];
      if (!target) return;
      setDp4ComputedKind(target);
      setDp4ShieldingPreset(null);
      dp4ModeRefs.current.get(target)?.focus();
    },
    [dp4ComputedKind],
  );

  if (!open) return null;

  const errorToneClass = (nuc: DftNucleus, absDelta: number): string => {
    const low = nuc === "1H" ? 0.15 : 2.0;
    const mid = nuc === "1H" ? 0.35 : 4.5;
    if (absDelta <= low) return "bs-giao-err-low";
    if (absDelta <= mid) return "bs-giao-err-mid";
    return "bs-giao-err-high";
  };

  const h1Stats = evaluatedBoltzmann?.error_stats.find((s) => s.nucleus === "1H") ?? null;
  const c13Stats = evaluatedBoltzmann?.error_stats.find((s) => s.nucleus === "13C") ?? null;

  return (
    <div
      className="palette-backdrop bs-giao-backdrop"
      onMouseDown={(e) => {
        if (e.target === e.currentTarget && !isBusyRef.current) onClose();
      }}
    >
      <style>{SCOPED_STYLES}</style>
      <div
        ref={dialogRef}
        className="bs-giao-dialog"
        role="dialog"
        aria-modal="true"
        aria-labelledby={titleId}
        aria-busy={isBusy}
        tabIndex={-1}
      >
        <header className="bs-giao-head">
          <div className="bs-giao-head-left">
            <div className="bs-giao-title-row">
              <h2 id={titleId}>DFT-GIAO Boltzmann NMR &amp; DP4+ Workbench</h2>
              <span className="bs-giao-badge">QM / CHESHIRE</span>
            </div>
            <p className="bs-giao-sub">
              Export ORCA 6, Gaussian 16, or xTB/CREST input decks, Boltzmann-average GIAO shielding tensors, and adjudicate diastereomers with DP4+.
            </p>
          </div>
          <button
            type="button"
            className="chrome-icon-btn"
            disabled={isBusy}
            onClick={() => {
              if (!isBusyRef.current) onClose();
            }}
            aria-label="Close DFT-GIAO workbench"
            title="Close (Esc)"
          >
            ×
          </button>
        </header>

        <div
          className="bs-giao-tabs"
          role="tablist"
          aria-label="DFT-GIAO workflow tabs"
          onKeyDown={handleTabKeyDown}
        >
          {(
            [
              { id: "export_deck", num: "1", label: "Export QM Input Deck", panel: "deck" },
              { id: "boltzmann_overlay", num: "2", label: "Parse & Boltzmann Overlay", panel: "parse" },
              { id: "dp4_plus", num: "3", label: "DP4+ Diastereomer Referee", panel: "dp4" },
            ] as const
          ).map((t) => {
            const active = activeTab === t.id;
            return (
              <button
                key={t.id}
                ref={(el) => {
                  if (el) tabRefs.current.set(t.id, el);
                  else tabRefs.current.delete(t.id);
                }}
                type="button"
                role="tab"
                id={`${baseId}-tab-${t.panel}`}
                aria-selected={active}
                aria-controls={`${baseId}-panel-${t.panel}`}
                tabIndex={active ? 0 : -1}
                disabled={isBusy}
                className={`bs-giao-tab ${active ? "is-active" : ""}`}
                onClick={() => switchTab(t.id)}
              >
                <span className="bs-giao-tab-num">{t.num}</span>
                {t.label}
              </button>
            );
          })}
        </div>

        <div className="bs-giao-body">
          {/* Context summary bar */}
          <div className="bs-giao-context-bar">
            <div className="bs-giao-context-main">
              <strong>{compoundName?.trim() || "Active Molecule"}</strong>
              {smiles ? (
                <span className="mono muted" title={smiles}>
                  {smiles.length > 44 ? `${smiles.slice(0, 44)}...` : smiles}
                </span>
              ) : (
                <span className="muted">No SMILES attached</span>
              )}
            </div>
            <div className="bs-giao-actions-inline">
              <span className={`bs-giao-pill ${hasConformerEnsemble ? "is-ok" : "is-warn"}`}>
                {hasConformerEnsemble
                  ? `3D Ensemble: ${conformerCount} conformer${conformerCount === 1 ? "" : "s"}`
                  : "No 3D ensemble loaded"}
              </span>
              <span className={`bs-giao-pill ${hasActiveSpectrum ? "is-ok" : "is-info"}`}>
                {hasActiveSpectrum ? "1D Spectrum Active" : "No 1D Spectrum Open"}
              </span>
            </div>
          </div>

          {/* ================================================================= */}
          {/* TAB 1: EXPORT QM INPUT DECK                                       */}
          {/* ================================================================= */}
          {activeTab === "export_deck" && (
            <div
              id={`${baseId}-panel-deck`}
              role="tabpanel"
              aria-labelledby={`${baseId}-tab-deck`}
              className="bs-giao-split"
            >
              <div className="bs-giao-card">
                <div className="bs-giao-section-head">
                  <span className="bs-giao-section-label">QM Engine &amp; Level of Theory</span>
                </div>

                <div
                  className="bs-giao-engine-grid"
                  role="radiogroup"
                  aria-label="QM Engine"
                  onKeyDown={handleEngineKeyDown}
                >
                  {DFT_QM_ENGINES.map((eng) => {
                    const active = eng.id === engine;
                    return (
                      <button
                        key={eng.id}
                        ref={(el) => {
                          if (el) engineRefs.current.set(eng.id, el);
                          else engineRefs.current.delete(eng.id);
                        }}
                        type="button"
                        role="radio"
                        aria-checked={active}
                        tabIndex={active ? 0 : -1}
                        disabled={isBusy}
                        className={`bs-giao-engine-btn ${active ? "is-active" : ""}`}
                        onClick={() => selectEngine(eng.id)}
                      >
                        <span className="bs-giao-engine-name">{eng.label}</span>
                        <span className="bs-giao-engine-ext">{eng.ext}</span>
                      </button>
                    );
                  })}
                </div>

                <div className="bs-giao-field">
                  <label htmlFor={presetSelectId}>Functional / Basis / Solvent Preset</label>
                  <select
                    id={presetSelectId}
                    className="bs-giao-select"
                    disabled={isBusy}
                    value={presetId}
                    onChange={(e) => setPresetId(e.target.value as DftPresetId)}
                  >
                    {DFT_PRESETS.map((p) => {
                      const incompatible = engine === "gaussian" && !p.supports_gaussian;
                      return (
                        <option key={p.id} value={p.id} disabled={incompatible}>
                          {p.label}
                          {incompatible ? " (incompatible with Gaussian 16)" : ""}
                        </option>
                      );
                    })}
                  </select>
                  <span className="muted" style={{ fontSize: "10.5px" }}>
                    {activePreset.citation}
                  </span>
                </div>

                {presetId === "custom" && (
                  <div className="bs-giao-row-2">
                    <div className="bs-giao-field">
                      <label htmlFor={customFuncId}>Custom Functional</label>
                      <input
                        id={customFuncId}
                        type="text"
                        className="bs-giao-input mono"
                        disabled={isBusy}
                        value={customFunctional}
                        onChange={(e) => setCustomFunctional(e.target.value)}
                        placeholder="mPW1PW91"
                      />
                    </div>
                    <div className="bs-giao-field">
                      <label htmlFor={customBasisId}>Custom Basis</label>
                      <input
                        id={customBasisId}
                        type="text"
                        className="bs-giao-input mono"
                        disabled={isBusy}
                        value={customBasis}
                        onChange={(e) => setCustomBasis(e.target.value)}
                        placeholder="6-311+G(2d,p)"
                      />
                    </div>
                    <div className="bs-giao-field">
                      <label htmlFor={customSolventId}>Solvent (blank = gas)</label>
                      <input
                        id={customSolventId}
                        type="text"
                        className="bs-giao-input mono"
                        disabled={isBusy}
                        value={customSolvent}
                        onChange={(e) => setCustomSolvent(e.target.value)}
                        placeholder="chloroform"
                      />
                    </div>
                    <div className="bs-giao-field">
                      <label htmlFor={customSolventModelId}>Solvation Model</label>
                      <select
                        id={customSolventModelId}
                        className="bs-giao-select"
                        disabled={isBusy}
                        value={customSolventModel}
                        onChange={(e) => setCustomSolventModel(e.target.value as SolventModelId)}
                      >
                        <option value="smd">SMD</option>
                        <option value="pcm">PCM / CPCM</option>
                      </select>
                    </div>
                  </div>
                )}

                <div className="bs-giao-row-3">
                  <div className="bs-giao-field">
                    <label htmlFor={chargeInputId}>Charge</label>
                    <input
                      id={chargeInputId}
                      type="text"
                      inputMode="numeric"
                      className="bs-giao-input mono"
                      disabled={isBusy}
                      value={chargeText}
                      onChange={(e) => {
                        const next = e.target.value;
                        if (/^-?\d*$/.test(next)) setChargeText(next);
                      }}
                      onBlur={() => setChargeText(String(clampInt(chargeText, -20, 20, 0)))}
                    />
                  </div>
                  <div className="bs-giao-field">
                    <label htmlFor={multInputId}>Multiplicity</label>
                    <input
                      id={multInputId}
                      type="text"
                      inputMode="numeric"
                      className="bs-giao-input mono"
                      disabled={isBusy}
                      value={multiplicityText}
                      onChange={(e) => {
                        const next = e.target.value;
                        if (/^\d*$/.test(next)) setMultiplicityText(next);
                      }}
                      onBlur={() => setMultiplicityText(String(clampInt(multiplicityText, 1, 21, 1)))}
                    />
                  </div>
                  <div className="bs-giao-field">
                    <label htmlFor={windowInputId}>Boltzmann Window (kcal/mol)</label>
                    <input
                      id={windowInputId}
                      type="number"
                      min={0.5}
                      max={20}
                      step={0.5}
                      className="bs-giao-input mono"
                      disabled={isBusy}
                      value={boltzmannWindowKcal}
                      onChange={(e) => {
                        const v = Number(e.target.value);
                        setBoltzmannWindowKcal(
                          Number.isFinite(v) ? Math.max(0.5, Math.min(20, v)) : 5.0,
                        );
                      }}
                    />
                  </div>
                </div>

                <div className="bs-giao-row-2">
                  <div className="bs-giao-field">
                    <label htmlFor={nprocsInputId}>CPU Cores (nprocs)</label>
                    <input
                      id={nprocsInputId}
                      type="text"
                      inputMode="numeric"
                      className="bs-giao-input mono"
                      disabled={isBusy}
                      value={nprocsText}
                      onChange={(e) => {
                        if (/^\d*$/.test(e.target.value)) setNprocsText(e.target.value);
                      }}
                      onBlur={() => setNprocsText(String(clampInt(nprocsText, 1, 256, 4)))}
                    />
                  </div>
                  <div className="bs-giao-field">
                    <label htmlFor={maxcoreInputId}>Memory / Core (MB)</label>
                    <input
                      id={maxcoreInputId}
                      type="text"
                      inputMode="numeric"
                      className="bs-giao-input mono"
                      disabled={isBusy}
                      value={maxcoreText}
                      onChange={(e) => {
                        if (/^\d*$/.test(e.target.value)) setMaxcoreText(e.target.value);
                      }}
                      onBlur={() => setMaxcoreText(String(clampInt(maxcoreText, 256, 262_144, 2000)))}
                    />
                  </div>
                </div>

                <div className="bs-giao-field">
                  <span className="bs-giao-section-label">GIAO Shielding Nuclei</span>
                  <div className="bs-giao-nuclei-row">
                    {NUCLEUS_OPTIONS.map((nuc) => {
                      const checked = selectedNuclei.includes(nuc.id);
                      return (
                        <label
                          key={nuc.id}
                          className={`bs-giao-check-chip ${checked ? "is-on" : ""}`}
                        >
                          <input
                            type="checkbox"
                            checked={checked}
                            disabled={isBusy}
                            onChange={() => toggleNucleus(nuc.id)}
                          />
                          {nuc.label}
                        </label>
                      );
                    })}
                  </div>
                </div>

                <label className="bs-giao-toggle-row">
                  <input
                    type="checkbox"
                    checked={includeFermiContactJ}
                    onChange={(e) => setIncludeFermiContactJ(e.target.checked)}
                    disabled={isBusy || engine === "xtb_crest"}
                  />
                  <span>
                    <strong style={{ fontSize: "11.5px", display: "block" }}>
                      Compute spin-spin J-couplings
                    </strong>
                    <span className="muted" style={{ fontSize: "10.5px" }}>
                      {engine === "xtb_crest"
                        ? "Not applicable for xTB/CREST geometry search; switch to ORCA 6 or Gaussian 16."
                        : "Requests spin-spin couplings via the Rust deck builder (ORCA %eprnmr or Gaussian NMR=(GIAO,SpinSpin,Mixed))."}
                    </span>
                  </span>
                </label>

                {customLevelError && (
                  <div className="bs-giao-status is-error" role="alert">
                    {customLevelError}
                  </div>
                )}

                <button
                  type="button"
                  className={`primary-btn ${!onGenerateDeck || isBusy || customLevelError ? "bs-giao-btn-disabled" : ""}`}
                  disabled={!onGenerateDeck || isBusy || customLevelError !== null}
                  onClick={() => void handleGenerateDeck()}
                >
                  {!onGenerateDeck
                    ? ENGINE_CONNECT_LABEL
                    : busyTask
                      ? busyTask
                      : "Generate Deck from Active Structure"}
                </button>
              </div>

              <div className="bs-giao-card">
                <div className="bs-giao-section-head">
                  <span className="bs-giao-section-label">Generated Input Deck</span>
                  {activeDeck ? (
                    <span className="bs-giao-pill">{activeDeck.file_name}</span>
                  ) : (
                    <span className="bs-giao-pill">{getEngineMeta(engine).ext}</span>
                  )}
                </div>

                {generatedDecks.length > 1 && (
                  <div className="bs-giao-field">
                    <label htmlFor={`${baseId}-deck-conformer`}>Conformer Deck</label>
                    <select
                      id={`${baseId}-deck-conformer`}
                      className="bs-giao-select"
                      disabled={isBusy}
                      value={selectedDeckIndex}
                      onChange={(e) => setSelectedDeckIndex(Number(e.target.value))}
                    >
                      {generatedDecks.map((d, idx) => (
                        <option key={`${d.file_name}-${d.conformer_index}`} value={idx}>
                          {d.conformer_label} ({d.file_name})
                        </option>
                      ))}
                    </select>
                  </div>
                )}

                {activeDeck ? (
                  <>
                    <pre className="bs-giao-deck-pre" aria-label="Generated QM input deck">
                      {activeDeck.deck}
                    </pre>
                    {activeDeck.commands.length > 0 && (
                      <div className="muted mono" style={{ fontSize: "10.5px", userSelect: "text" }}>
                        Run: {activeDeck.commands.map((c) => `${c.program} ${c.args.join(" ")}`).join(" ; ")}
                      </div>
                    )}
                  </>
                ) : (
                  <div className="bs-giao-empty-deck">
                    {onGenerateDeck
                      ? "Click \"Generate Deck from Active Structure\" to synthesize exact ORCA 6, Gaussian 16, or xTB/CREST input files from the active 3D conformer geometry."
                      : `${ENGINE_CONNECT_LABEL} to generate exact ORCA 6, Gaussian 16, or xTB/CREST decks from the active 3D conformer geometry. No placeholder coordinates are fabricated in the UI.`}
                  </div>
                )}

                <div className="bs-giao-actions-inline">
                  <button
                    type="button"
                    className={`secondary-btn ${!activeDeck || isBusy ? "bs-giao-btn-disabled" : ""}`}
                    disabled={!activeDeck || isBusy}
                    onClick={() => void handleCopyDeck()}
                  >
                    Copy to Clipboard
                  </button>
                  <button
                    type="button"
                    className={`primary-btn ${!activeDeck || isBusy ? "bs-giao-btn-disabled" : ""}`}
                    disabled={!activeDeck || isBusy}
                    onClick={() => void handleSaveDeck()}
                  >
                    Save Deck ({activeDeck ? buildDeckExtension(activeDeck.engine, activeDeck.file_name) : getEngineMeta(engine).ext})
                  </button>
                </div>

                {deckStatus && (
                  <div
                    className={`bs-giao-status ${
                      deckStatus.tone === "error"
                        ? "is-error"
                        : deckStatus.tone === "info"
                          ? "is-info"
                          : ""
                    }`}
                    role="status"
                    aria-live="polite"
                  >
                    {deckStatus.text}
                  </div>
                )}
              </div>
            </div>
          )}

          {/* ================================================================= */}
          {/* TAB 2: PARSE & BOLTZMANN OVERLAY                                  */}
          {/* ================================================================= */}
          {activeTab === "boltzmann_overlay" && (
            <div
              id={`${baseId}-panel-parse`}
              role="tabpanel"
              aria-labelledby={`${baseId}-tab-parse`}
              style={{ display: "flex", flexDirection: "column", gap: "13px" }}
            >
              <div className="bs-giao-card">
                <div className="bs-giao-section-head">
                  <span className="bs-giao-section-label">
                    Multi-Conformer Outputs (ORCA .out, Gaussian .log, xTB .xyz; max 32 MiB/file)
                  </span>
                  <div className="bs-giao-actions-inline">
                    <input
                      ref={fileInputRef}
                      type="file"
                      multiple
                      accept=".out,.log,.xyz,.txt"
                      className="bs-giao-hidden-input"
                      disabled={isBusy}
                      onChange={(e) => {
                        void handleLoadFiles(e.target.files);
                        e.target.value = "";
                      }}
                    />
                    <button
                      type="button"
                      className="secondary-btn"
                      disabled={isBusy}
                      onClick={() => fileInputRef.current?.click()}
                    >
                      Load Files (.out / .log / .xyz)
                    </button>
                    <button
                      type="button"
                      className="secondary-btn"
                      disabled={isBusy || conformerEntries.length >= MAX_QM_CONFORMERS}
                      onClick={() =>
                        setConformerEntries((prev) => [
                          ...prev,
                          {
                            id: nextId("conf"),
                            label: `conf_${String(prev.length + 1).padStart(2, "0")}.out`,
                            content: "",
                            byteSize: 0,
                            isLargeFile: false,
                          },
                        ])
                      }
                    >
                      + Add Conformer
                    </button>
                  </div>
                </div>

                <div className="bs-giao-row-3">
                  <div className="bs-giao-field">
                    <label htmlFor={parsePresetId}>CHESHIRE Linear Scaling Preset</label>
                    <select
                      id={parsePresetId}
                      className="bs-giao-select"
                      disabled={isBusy}
                      value={parsePreset}
                      onChange={(e) => setParsePreset(e.target.value as DftPresetId)}
                    >
                      {DFT_PRESETS.map((p) => (
                        <option key={p.id} value={p.id}>
                          {p.label}
                        </option>
                      ))}
                    </select>
                    <span className="mono muted" style={{ fontSize: "10px" }}>
                      {parsePresetObj.cheshire_1h_slope !== null &&
                      parsePresetObj.cheshire_1h_intercept !== null &&
                      parsePresetObj.cheshire_13c_slope !== null &&
                      parsePresetObj.cheshire_13c_intercept !== null
                        ? `1H: m=${parsePresetObj.cheshire_1h_slope.toFixed(4)}, b=${parsePresetObj.cheshire_1h_intercept.toFixed(4)} | 13C: m=${parsePresetObj.cheshire_13c_slope.toFixed(4)}, b=${parsePresetObj.cheshire_13c_intercept.toFixed(4)}`
                        : `Custom override: 1H m=${customScale1HSlope || "?"}, b=${customScale1HIntercept || "?"} | 13C m=${customScale13CSlope || "?"}, b=${customScale13CIntercept || "?"}`}
                    </span>
                  </div>
                  <div className="bs-giao-field">
                    <label htmlFor={energySourceId}>Boltzmann Energy Source</label>
                    <select
                      id={energySourceId}
                      className="bs-giao-select"
                      disabled={isBusy}
                      value={energySource}
                      onChange={(e) => setEnergySource(e.target.value as EnergySourceId)}
                    >
                      <option value="auto">Auto (Gibbs if all present, else Electronic)</option>
                      <option value="gibbs">Gibbs Free Energy</option>
                      <option value="electronic">Electronic Single-Point Energy</option>
                    </select>
                  </div>
                  <div className="bs-giao-field">
                    <label htmlFor={tempInputId}>Boltzmann Temperature (50 to 1000 K)</label>
                    <input
                      id={tempInputId}
                      type="number"
                      min={50}
                      max={1000}
                      step={0.05}
                      className="bs-giao-input mono"
                      disabled={isBusy}
                      value={temperatureText}
                      onChange={(e) => setTemperatureText(e.target.value)}
                      onBlur={() => setTemperatureText(String(clampTemperatureK(Number(temperatureText))))}
                    />
                  </div>
                </div>

                {parsePreset === "custom" && (
                  <div className="bs-giao-row-2">
                    <div className="bs-giao-field">
                      <label htmlFor={customScale1HSlopeId}>Custom 1H Slope (-2.0 to -0.5)</label>
                      <input
                        id={customScale1HSlopeId}
                        type="text"
                        inputMode="decimal"
                        className="bs-giao-input mono"
                        disabled={isBusy}
                        value={customScale1HSlope}
                        onChange={(e) => setCustomScale1HSlope(e.target.value)}
                        placeholder="-1.0936"
                      />
                    </div>
                    <div className="bs-giao-field">
                      <label htmlFor={customScale1HInterceptId}>Custom 1H Intercept (ppm)</label>
                      <input
                        id={customScale1HInterceptId}
                        type="text"
                        inputMode="decimal"
                        className="bs-giao-input mono"
                        disabled={isBusy}
                        value={customScale1HIntercept}
                        onChange={(e) => setCustomScale1HIntercept(e.target.value)}
                        placeholder="31.8018"
                      />
                    </div>
                    <div className="bs-giao-field">
                      <label htmlFor={customScale13CSlopeId}>Custom 13C Slope (-2.0 to -0.5)</label>
                      <input
                        id={customScale13CSlopeId}
                        type="text"
                        inputMode="decimal"
                        className="bs-giao-input mono"
                        disabled={isBusy}
                        value={customScale13CSlope}
                        onChange={(e) => setCustomScale13CSlope(e.target.value)}
                        placeholder="-1.0533"
                      />
                    </div>
                    <div className="bs-giao-field">
                      <label htmlFor={customScale13CInterceptId}>Custom 13C Intercept (ppm)</label>
                      <input
                        id={customScale13CInterceptId}
                        type="text"
                        inputMode="decimal"
                        className="bs-giao-input mono"
                        disabled={isBusy}
                        value={customScale13CIntercept}
                        onChange={(e) => setCustomScale13CIntercept(e.target.value)}
                        placeholder="186.5242"
                      />
                    </div>
                  </div>
                )}

                {customScalingError && (
                  <div className="bs-giao-status is-error" role="alert">
                    {customScalingError}
                  </div>
                )}

                <div style={{ display: "flex", flexDirection: "column", gap: "8px" }}>
                  {conformerEntries.map((entry, idx) => (
                    <div key={entry.id} className="bs-giao-conf-item">
                      <div className="bs-giao-conf-head">
                        <div className="bs-giao-actions-inline">
                          <input
                            type="text"
                            aria-label={`Conformer ${idx + 1} label`}
                            className="bs-giao-input mono"
                            style={{ maxWidth: "240px", padding: "4px 8px", fontSize: "11px" }}
                            disabled={isBusy}
                            value={entry.label}
                            onChange={(e) => {
                              const val = e.target.value;
                              setConformerEntries((prev) =>
                                prev.map((c) => (c.id === entry.id ? { ...c, label: val } : c)),
                              );
                            }}
                          />
                          {entry.byteSize > 0 && (
                            <span className="bs-giao-pill">{formatByteSize(entry.byteSize)}</span>
                          )}
                        </div>
                        {conformerEntries.length > 1 && (
                          <button
                            type="button"
                            className="bs-giao-text-btn is-danger"
                            disabled={isBusy}
                            onClick={() => {
                              setConformerEntries((prev) => prev.filter((c) => c.id !== entry.id));
                              setExpShiftByIndex({});
                              setBoltzmannResult(null);
                            }}
                          >
                            Remove
                          </button>
                        )}
                      </div>
                      {entry.isLargeFile ? (
                        <pre className="bs-giao-deck-pre" style={{ maxHeight: "120px" }}>
                          {buildLargeFileSnippet(entry.content)}
                        </pre>
                      ) : (
                        <textarea
                          aria-label={`Conformer ${idx + 1} QM output text`}
                          className="bs-giao-textarea"
                          disabled={isBusy}
                          placeholder="Paste ORCA .out (FINAL SINGLE POINT ENERGY + CHEMICAL SHIELDING SUMMARY), Gaussian .log (SCF Done + Isotropic =), or xTB .xyz output..."
                          value={entry.content}
                          onChange={(e) => {
                            const val = e.target.value;
                            const byteSize = new TextEncoder().encode(val).byteLength;
                            if (byteSize > MAX_QM_OUTPUT_BYTES) {
                              setParseStatus({
                                tone: "error",
                                text: `Pasted content exceeds the ${formatByteSize(MAX_QM_OUTPUT_BYTES)} per-conformer limit.`,
                              });
                              return;
                            }
                            const otherBytes = conformerEntries.reduce(
                              (acc, item) => (item.id === entry.id ? acc : acc + item.byteSize),
                              0,
                            );
                            if (otherBytes + byteSize > MAX_QM_BATCH_BYTES) {
                              setParseStatus({
                                tone: "error",
                                text: `Total conformer output size (${formatByteSize(otherBytes + byteSize)}) exceeds the ${formatByteSize(MAX_QM_BATCH_BYTES)} batch limit.`,
                              });
                              return;
                            }
                            setConformerEntries((prev) =>
                              prev.map((c) =>
                                c.id === entry.id
                                  ? {
                                      ...c,
                                      content: val,
                                      byteSize,
                                      isLargeFile: byteSize > TEXTAREA_PREVIEW_LIMIT_BYTES,
                                    }
                                  : c,
                              ),
                            );
                            setExpShiftByIndex({});
                            setBoltzmannResult(null);
                            setParseStatus((prev) => (prev?.tone === "error" ? null : prev));
                          }}
                        />
                      )}
                    </div>
                  ))}
                </div>

                <div className="bs-giao-actions-inline">
                  <button
                    type="button"
                    className={`primary-btn ${!onParseAndAverage || isBusy || customScalingError !== null ? "bs-giao-btn-disabled" : ""}`}
                    disabled={!onParseAndAverage || isBusy || customScalingError !== null}
                    onClick={() => void handleParseAndAverage()}
                  >
                    {!onParseAndAverage
                      ? ENGINE_CONNECT_LABEL
                      : busyTask
                        ? busyTask
                        : "Parse & Boltzmann Average"}
                  </button>
                  <button
                    type="button"
                    className={`secondary-btn ${isBusy || !hasExpShifts ? "bs-giao-btn-disabled" : ""}`}
                    disabled={isBusy || !hasExpShifts}
                    title={
                      hasExpShifts
                        ? "Clear all entered experimental chemical shifts"
                        : "No experimental shifts are currently entered"
                    }
                    onClick={() => {
                      setExpShiftByIndex({});
                      setParseStatus({
                        tone: "info",
                        text: "Cleared all entered experimental shifts.",
                      });
                    }}
                  >
                    Clear Exp. Shifts
                  </button>
                </div>

                {parseStatus && (
                  <div
                    className={`bs-giao-status ${
                      parseStatus.tone === "error"
                        ? "is-error"
                        : parseStatus.tone === "info"
                          ? "is-info"
                          : ""
                    }`}
                    role="status"
                    aria-live="polite"
                  >
                    {parseStatus.text}
                  </div>
                )}
              </div>

              {evaluatedBoltzmann && (
                <>
                  {/* KPIs */}
                  <div className="bs-giao-kpi-grid">
                    <div className="bs-giao-kpi">
                      <span className="bs-giao-kpi-label">1H MAE / Max</span>
                      <span className="bs-giao-kpi-val">
                        {h1Stats
                          ? `${h1Stats.mae_ppm.toFixed(3)} / ${h1Stats.max_abs_err_ppm.toFixed(2)} ppm`
                          : "N/A"}
                      </span>
                    </div>
                    <div className="bs-giao-kpi">
                      <span className="bs-giao-kpi-label">1H RMSD</span>
                      <span className="bs-giao-kpi-val">
                        {h1Stats ? `${h1Stats.rmsd_ppm.toFixed(3)} ppm` : "N/A"}
                      </span>
                    </div>
                    <div className="bs-giao-kpi">
                      <span className="bs-giao-kpi-label">13C MAE / Max</span>
                      <span className="bs-giao-kpi-val">
                        {c13Stats
                          ? `${c13Stats.mae_ppm.toFixed(2)} / ${c13Stats.max_abs_err_ppm.toFixed(2)} ppm`
                          : "N/A"}
                      </span>
                    </div>
                    <div className="bs-giao-kpi">
                      <span className="bs-giao-kpi-label">13C RMSD</span>
                      <span className="bs-giao-kpi-val">
                        {c13Stats ? `${c13Stats.rmsd_ppm.toFixed(2)} ppm` : "N/A"}
                      </span>
                    </div>
                  </div>

                  {/* Conformer Boltzmann Weight Bars */}
                  <div className="bs-giao-card">
                    <div className="bs-giao-section-head">
                      <span className="bs-giao-section-label">
                        Boltzmann Population Weights ({evaluatedBoltzmann.temperature_k.toFixed(2)} K)
                      </span>
                      <span className="muted" style={{ fontSize: "11px" }}>
                        {evaluatedBoltzmann.conformers.length} conformer
                        {evaluatedBoltzmann.conformers.length === 1 ? "" : "s"}
                      </span>
                    </div>
                    <div className="bs-giao-weight-list">
                      {evaluatedBoltzmann.conformers.map((c, idx) => {
                        const pct = Math.max(0, Math.min(100, c.weight * 100));
                        return (
                          <div key={`${c.label}-${idx}`} className="bs-giao-weight-row">
                            <span
                              className="mono"
                              style={{ overflow: "hidden", textOverflow: "ellipsis" }}
                              title={
                                c.energy_hartree !== null
                                  ? `${c.label} (${c.energy_hartree.toFixed(6)} Eh)`
                                  : c.label
                              }
                            >
                              {c.label}
                              {!c.retained ? " (pruned)" : ""}
                            </span>
                            <div className="bs-giao-bar-track" aria-hidden="true">
                              <div className="bs-giao-bar-fill" style={{ width: `${pct.toFixed(1)}%` }} />
                            </div>
                            <span className="mono muted">
                              +{c.relative_energy_kcal_mol.toFixed(2)} kcal/mol
                            </span>
                            <span
                              className="mono"
                              style={{ fontWeight: 700, minWidth: "48px", textAlign: "right" }}
                            >
                              {pct.toFixed(1)}%
                            </span>
                          </div>
                        );
                      })}
                    </div>
                  </div>

                  {/* Shift Comparison Table + 1-Click Overlay */}
                  <div className="bs-giao-card">
                    <div className="bs-giao-section-head">
                      <span className="bs-giao-section-label">
                        Boltzmann Shielding &amp; Experimental Shift Comparison
                      </span>
                      <div className="bs-giao-actions-inline">
                        {availableOverlayNuclei.length > 1 && (
                          <select
                            aria-label="Nucleus for simulated 1D overlay"
                            className="bs-giao-select"
                            style={{ width: "auto", padding: "4px 8px", fontSize: "11px" }}
                            disabled={isBusy}
                            value={overlayNucleus}
                            onChange={(e) => setOverlayNucleus(e.target.value as DftNucleus)}
                          >
                            {availableOverlayNuclei.map((nuc) => (
                              <option key={nuc} value={nuc}>
                                {nuc}
                              </option>
                            ))}
                          </select>
                        )}
                        <button
                          type="button"
                          className={`primary-btn ${!onOverlaySimulatedSpectrum || isBusy || evaluatedBoltzmann.shifts.length === 0 ? "bs-giao-btn-disabled" : ""}`}
                          disabled={
                            !onOverlaySimulatedSpectrum || isBusy || evaluatedBoltzmann.shifts.length === 0
                          }
                          onClick={() => void handleOverlaySimulatedSpectrum()}
                        >
                          {onOverlaySimulatedSpectrum
                            ? "Overlay Simulated 1D Spectrum"
                            : ENGINE_CONNECT_LABEL}
                        </button>
                      </div>
                    </div>

                    {evaluatedBoltzmann.preset !== parsePreset && (
                      <div className="bs-giao-status is-info">
                        Scaling preset changed to {parsePresetObj.label}. Click "Parse &amp; Boltzmann Average" to recompute scaled shifts.
                      </div>
                    )}

                    {evaluatedBoltzmann.warnings.length > 0 && (
                      <div className="bs-giao-status is-info">
                        {evaluatedBoltzmann.warnings.join(" | ")}
                      </div>
                    )}

                    {evaluatedBoltzmann.shifts.length > 0 && (
                      <div className="bs-giao-table-wrap">
                        <table className="bs-giao-table">
                          <thead>
                            <tr>
                              <th>Atom</th>
                              <th>Nucleus</th>
                              <th className="bs-giao-table-num">Boltzmann σ_iso (ppm)</th>
                              <th className="bs-giao-table-num">Scaled δ_calc (ppm)</th>
                              <th className="bs-giao-table-num">δ_exp (ppm)</th>
                              <th className="bs-giao-table-num">Δδ (ppm)</th>
                            </tr>
                          </thead>
                          <tbody>
                            {evaluatedBoltzmann.shifts.map((row) => {
                              const atomLabel = `${row.element}${row.atom_index}`;
                              const inputVal = Object.prototype.hasOwnProperty.call(
                                expShiftByIndex,
                                row.atom_index,
                              )
                                ? expShiftByIndex[row.atom_index] ?? ""
                                : row.experimental_ppm !== null
                                  ? row.experimental_ppm.toFixed(2)
                                  : "";
                              return (
                                <tr key={`${row.element}-${row.atom_index}`}>
                                  <td className="mono" style={{ fontWeight: 650 }}>
                                    {atomLabel}
                                  </td>
                                  <td>
                                    <span className="bs-giao-pill">{row.nucleus}</span>
                                  </td>
                                  <td className="bs-giao-table-num">
                                    {row.sigma_iso_ppm.toFixed(2)}
                                  </td>
                                  <td className="bs-giao-table-num" style={{ fontWeight: 650 }}>
                                    {row.shift_ppm.toFixed(2)}
                                  </td>
                                  <td className="bs-giao-table-num">
                                    <input
                                      type="text"
                                      inputMode="decimal"
                                      aria-label={`Experimental shift for ${atomLabel}`}
                                      className="bs-giao-inline-exp"
                                      disabled={isBusy}
                                      placeholder="exp"
                                      value={inputVal}
                                      onChange={(e) => {
                                        const val = e.target.value;
                                        setExpShiftByIndex((prev) => ({
                                          ...prev,
                                          [row.atom_index]: val,
                                        }));
                                      }}
                                    />
                                  </td>
                                  <td
                                    className={`bs-giao-table-num ${
                                      row.error_ppm !== null
                                        ? errorToneClass(row.nucleus, Math.abs(row.error_ppm))
                                        : "muted"
                                    }`}
                                  >
                                    {row.error_ppm !== null
                                      ? `${row.error_ppm >= 0 ? "+" : ""}${row.error_ppm.toFixed(2)}`
                                      : "N/A"}
                                  </td>
                                </tr>
                              );
                            })}
                          </tbody>
                        </table>
                      </div>
                    )}
                  </div>
                </>
              )}
            </div>
          )}

          {/* ================================================================= */}
          {/* TAB 3: DP4+ DIASTEREOMER REFEREE                                  */}
          {/* ================================================================= */}
          {activeTab === "dp4_plus" && (
            <div
              id={`${baseId}-panel-dp4`}
              role="tabpanel"
              aria-labelledby={`${baseId}-tab-dp4`}
              style={{ display: "flex", flexDirection: "column", gap: "13px" }}
            >
              <div className="bs-giao-card">
                <div className="bs-giao-section-head">
                  <span className="bs-giao-section-label">
                    DP4+ Parameter Level &amp; Experimental Reference Shifts
                  </span>
                  <div className="bs-giao-actions-inline">
                    {evaluatedBoltzmann && evaluatedBoltzmann.shifts.length > 0 && (
                      <button
                        type="button"
                        className="bs-giao-text-btn"
                        disabled={isBusy}
                        onClick={handleImportFromBoltzmannToDp4}
                      >
                        Import Raw Shieldings from Tab 2
                      </button>
                    )}
                  </div>
                </div>

                <div className="bs-giao-row-2">
                  <div className="bs-giao-field">
                    <label htmlFor={dp4LevelId}>DP4+ Parameter Bank Level</label>
                    <select
                      id={dp4LevelId}
                      className="bs-giao-select"
                      disabled={isBusy}
                      value={dp4Level}
                      onChange={(e) => setDp4Level(e.target.value as Dp4LevelId)}
                    >
                      {DP4_LEVELS.map((lvl) => (
                        <option key={lvl.id} value={lvl.id}>
                          {lvl.label}
                        </option>
                      ))}
                    </select>
                  </div>
                  <div className="bs-giao-field">
                    <span id={dp4ModeLabelId} style={{ fontSize: "11px", fontWeight: 600, color: "var(--ink-secondary)" }}>
                      Candidate Computed Input Type
                    </span>
                    <div
                      className="bs-giao-mode-seg"
                      role="radiogroup"
                      aria-labelledby={dp4ModeLabelId}
                      onKeyDown={handleDp4ModeKeyDown}
                    >
                      <button
                        ref={(el) => {
                          if (el) dp4ModeRefs.current.set("shielding", el);
                          else dp4ModeRefs.current.delete("shielding");
                        }}
                        type="button"
                        role="radio"
                        aria-checked={dp4ComputedKind === "shielding"}
                        tabIndex={dp4ComputedKind === "shielding" ? 0 : -1}
                        disabled={isBusy}
                        className={`bs-giao-mode-btn ${dp4ComputedKind === "shielding" ? "is-active" : ""}`}
                        onClick={() => {
                          setDp4ComputedKind("shielding");
                          setDp4ShieldingPreset(null);
                        }}
                      >
                        Raw Shieldings (σ_iso)
                      </button>
                      <button
                        ref={(el) => {
                          if (el) dp4ModeRefs.current.set("unscaled_shift", el);
                          else dp4ModeRefs.current.delete("unscaled_shift");
                        }}
                        type="button"
                        role="radio"
                        aria-checked={dp4ComputedKind === "unscaled_shift"}
                        tabIndex={dp4ComputedKind === "unscaled_shift" ? 0 : -1}
                        disabled={isBusy}
                        className={`bs-giao-mode-btn ${dp4ComputedKind === "unscaled_shift" ? "is-active" : ""}`}
                        onClick={() => {
                          setDp4ComputedKind("unscaled_shift");
                          setDp4ShieldingPreset(null);
                        }}
                      >
                        Unscaled Shifts (σ_TMS - σ)
                      </button>
                    </div>
                  </div>
                </div>

                <span className="muted" style={{ fontSize: "10.5px" }}>
                  Enter raw isotropic shieldings (σ_iso) or unscaled TMS-referenced shifts. Never pass CHESHIRE linearly scaled shifts into DP4+.
                </span>

                <div className="bs-giao-row-2">
                  <div className="bs-giao-field">
                    <label htmlFor={exp1HInputId}>Experimental 1H Shifts (comma-separated ppm)</label>
                    <input
                      id={exp1HInputId}
                      type="text"
                      className="bs-giao-input mono"
                      disabled={isBusy}
                      value={dp4Exp1H}
                      onChange={(e) => setDp4Exp1H(e.target.value)}
                      placeholder="7.34, 7.21, 5.18, 4.12"
                    />
                  </div>
                  <div className="bs-giao-field">
                    <label htmlFor={exp1HHybInputId}>1H Carbon Hybridizations (sp2 / sp3)</label>
                    <input
                      id={exp1HHybInputId}
                      type="text"
                      className="bs-giao-input mono"
                      disabled={isBusy}
                      value={dp4Hyb1H}
                      onChange={(e) => setDp4Hyb1H(e.target.value)}
                      placeholder="sp2, sp2, sp2, sp3"
                    />
                  </div>
                </div>

                <div className="bs-giao-row-2">
                  <div className="bs-giao-field">
                    <label htmlFor={exp13CInputId}>Experimental 13C Shifts (comma-separated ppm)</label>
                    <input
                      id={exp13CInputId}
                      type="text"
                      className="bs-giao-input mono"
                      disabled={isBusy}
                      value={dp4Exp13C}
                      onChange={(e) => setDp4Exp13C(e.target.value)}
                      placeholder="171.4, 141.2, 73.5, 44.8"
                    />
                  </div>
                  <div className="bs-giao-field">
                    <label htmlFor={exp13CHybInputId}>13C Hybridizations (sp2 / sp3)</label>
                    <input
                      id={exp13CHybInputId}
                      type="text"
                      className="bs-giao-input mono"
                      disabled={isBusy}
                      value={dp4Hyb13C}
                      onChange={(e) => setDp4Hyb13C(e.target.value)}
                      placeholder="sp2, sp2, sp3, sp3"
                    />
                  </div>
                </div>
              </div>

              <div className="bs-giao-card">
                <div className="bs-giao-section-head">
                  <span className="bs-giao-section-label">
                    Candidate Diastereomers / Isomers ({dp4Candidates.length})
                  </span>
                  <button
                    type="button"
                    className="secondary-btn"
                    disabled={isBusy || dp4Candidates.length >= 64}
                    onClick={() =>
                      setDp4Candidates((prev) => [
                        ...prev,
                        {
                          id: nextId("cand"),
                          label: `Isomer ${prev.length + 1}`,
                          h1ComputedText: "",
                          c13ComputedText: "",
                        },
                      ])
                    }
                  >
                    + Add Candidate
                  </button>
                </div>

                <div style={{ display: "flex", flexDirection: "column", gap: "8px" }}>
                  {dp4Candidates.map((cand, idx) => {
                    const h1InputId = `${baseId}-cand-${cand.id}-1h`;
                    const c13InputId = `${baseId}-cand-${cand.id}-13c`;
                    const valueLabel =
                      dp4ComputedKind === "shielding" ? "Isotropic Shieldings σ_iso (ppm)" : "Unscaled Shifts (ppm)";
                    return (
                      <div key={cand.id} className="bs-giao-conf-item">
                        <div className="bs-giao-conf-head">
                          <input
                            type="text"
                            aria-label={`Candidate ${idx + 1} name`}
                            className="bs-giao-input"
                            style={{ maxWidth: "280px", padding: "5px 8px", fontWeight: 600 }}
                            disabled={isBusy}
                            value={cand.label}
                            onChange={(e) => {
                              const val = e.target.value;
                              setDp4Candidates((prev) =>
                                prev.map((item) =>
                                  item.id === cand.id ? { ...item, label: val } : item,
                                ),
                              );
                            }}
                          />
                          {dp4Candidates.length > 2 && (
                            <button
                              type="button"
                              className="bs-giao-text-btn is-danger"
                              disabled={isBusy}
                              onClick={() =>
                                setDp4Candidates((prev) => prev.filter((item) => item.id !== cand.id))
                              }
                            >
                              Remove
                            </button>
                          )}
                        </div>
                        <div className="bs-giao-row-2">
                          <div className="bs-giao-field">
                            <label htmlFor={h1InputId}>1H {valueLabel}</label>
                            <input
                              id={h1InputId}
                              type="text"
                              className="bs-giao-input mono"
                              disabled={isBusy}
                              value={cand.h1ComputedText}
                              placeholder="Ordered to match experimental 1H"
                              onChange={(e) => {
                                const val = e.target.value;
                                setDp4ShieldingPreset(null);
                                setDp4Candidates((prev) =>
                                  prev.map((item) =>
                                    item.id === cand.id ? { ...item, h1ComputedText: val } : item,
                                  ),
                                );
                              }}
                            />
                          </div>
                          <div className="bs-giao-field">
                            <label htmlFor={c13InputId}>13C {valueLabel}</label>
                            <input
                              id={c13InputId}
                              type="text"
                              className="bs-giao-input mono"
                              disabled={isBusy}
                              value={cand.c13ComputedText}
                              placeholder="Ordered to match experimental 13C"
                              onChange={(e) => {
                                const val = e.target.value;
                                setDp4ShieldingPreset(null);
                                setDp4Candidates((prev) =>
                                  prev.map((item) =>
                                    item.id === cand.id ? { ...item, c13ComputedText: val } : item,
                                  ),
                                );
                              }}
                            />
                          </div>
                        </div>
                      </div>
                    );
                  })}
                </div>

                <div className="bs-giao-actions-inline">
                  <button
                    type="button"
                    className={`primary-btn ${!onRunDp4Plus || isBusy ? "bs-giao-btn-disabled" : ""}`}
                    disabled={!onRunDp4Plus || isBusy}
                    onClick={() => void handleRunDp4Plus()}
                  >
                    {!onRunDp4Plus
                      ? ENGINE_CONNECT_LABEL
                      : busyTask
                        ? busyTask
                        : "Run DP4+ Probability Analysis"}
                  </button>
                </div>

                {dp4Status && (
                  <div
                    className={`bs-giao-status ${
                      dp4Status.tone === "error"
                        ? "is-error"
                        : dp4Status.tone === "info"
                          ? "is-info"
                          : ""
                    }`}
                    role="status"
                    aria-live="polite"
                  >
                    {dp4Status.text}
                  </div>
                )}
              </div>

              {dp4Result && dp4Result.candidates.length > 0 && (
                <div style={{ display: "flex", flexDirection: "column", gap: "10px" }}>
                  <div className="bs-giao-dp4-winner" role="status" aria-live="polite">
                    <div style={{ display: "flex", alignItems: "center", gap: "8px", flexWrap: "wrap" }}>
                      <span className="bs-giao-pill is-ok">DP4+ WINNER</span>
                      <strong style={{ fontSize: "13px" }}>{dp4Result.best_label}</strong>
                      <span className="muted" style={{ fontSize: "11px" }}>
                        ({dp4Result.parameter_level})
                      </span>
                    </div>
                    <span className="mono" style={{ fontSize: "15px", fontWeight: 700, color: "var(--ok)" }}>
                      {(
                        dp4Result.candidates.find((c) => c.label === dp4Result.best_label)?.dp4_plus
                          .all_pct ?? 0
                      ).toFixed(2)}
                      % DP4+
                    </span>
                  </div>

                  {dp4Result.warnings.length > 0 && (
                    <div className="bs-giao-status is-info">
                      {dp4Result.warnings.join(" | ")}
                    </div>
                  )}

                  {dp4Result.candidates.map((score) => {
                    const isWinner = score.rank === 1 || score.label === dp4Result.best_label;
                    return (
                      <div
                        key={score.label}
                        className={`bs-giao-dp4-card ${isWinner ? "is-winner" : ""}`}
                      >
                        <div className="bs-giao-section-head">
                          <div style={{ display: "flex", alignItems: "center", gap: "8px", flexWrap: "wrap" }}>
                            <span className="mono muted">#{score.rank}</span>
                            <strong style={{ fontSize: "12.5px" }}>{score.label}</strong>
                            {isWinner && <span className="bs-giao-pill is-ok">Favored Structure</span>}
                          </div>
                          <div
                            className="bs-giao-actions-inline mono"
                            style={{ fontSize: "10.5px", color: "var(--ink-secondary)" }}
                          >
                            <span>ln L {score.ln_likelihood.toFixed(2)}</span>
                            {score.h_fit && (
                              <span>1H CMAE {score.h_fit.corrected_mae_ppm.toFixed(3)} ppm</span>
                            )}
                            {score.c_fit && (
                              <span>13C CMAE {score.c_fit.corrected_mae_ppm.toFixed(2)} ppm</span>
                            )}
                          </div>
                        </div>

                        <div className="bs-giao-dp4-bars">
                          <div className="bs-giao-dp4-metric">
                            <div className="bs-giao-dp4-metric-top">
                              <span className="muted">uDP4+ (unscaled)</span>
                              <strong className="mono">{score.udp4_plus.all_pct.toFixed(2)}%</strong>
                            </div>
                            <div className="bs-giao-bar-track" aria-hidden="true">
                              <div
                                className="bs-giao-bar-fill is-info"
                                style={{
                                  width: `${Math.max(0, Math.min(100, score.udp4_plus.all_pct))}%`,
                                }}
                              />
                            </div>
                            <span className="mono muted" style={{ fontSize: "10px" }}>
                              1H: {formatPctOrNa(score.udp4_plus.h_pct)} · 13C:{" "}
                              {formatPctOrNa(score.udp4_plus.c_pct)}
                            </span>
                          </div>

                          <div className="bs-giao-dp4-metric">
                            <div className="bs-giao-dp4-metric-top">
                              <span className="muted">sDP4+ (scaled)</span>
                              <strong className="mono">{score.sdp4_plus.all_pct.toFixed(2)}%</strong>
                            </div>
                            <div className="bs-giao-bar-track" aria-hidden="true">
                              <div
                                className="bs-giao-bar-fill is-info"
                                style={{
                                  width: `${Math.max(0, Math.min(100, score.sdp4_plus.all_pct))}%`,
                                }}
                              />
                            </div>
                            <span className="mono muted" style={{ fontSize: "10px" }}>
                              1H: {formatPctOrNa(score.sdp4_plus.h_pct)} · 13C:{" "}
                              {formatPctOrNa(score.sdp4_plus.c_pct)}
                            </span>
                          </div>

                          <div className="bs-giao-dp4-metric">
                            <div className="bs-giao-dp4-metric-top">
                              <strong>Combined DP4+ %</strong>
                              <strong
                                className="mono"
                                style={{ color: isWinner ? "var(--ok)" : "var(--ink-primary)" }}
                              >
                                {score.dp4_plus.all_pct.toFixed(2)}%
                              </strong>
                            </div>
                            <div className="bs-giao-bar-track" aria-hidden="true">
                              <div
                                className={`bs-giao-bar-fill ${isWinner ? "is-ok" : ""}`}
                                style={{
                                  width: `${Math.max(0, Math.min(100, score.dp4_plus.all_pct))}%`,
                                }}
                              />
                            </div>
                            <span className="mono muted" style={{ fontSize: "10px" }}>
                              1H: {formatPctOrNa(score.dp4_plus.h_pct)} · 13C:{" "}
                              {formatPctOrNa(score.dp4_plus.c_pct)}
                            </span>
                          </div>
                        </div>
                      </div>
                    );
                  })}
                </div>
              )}
            </div>
          )}
        </div>

        <footer className="bs-giao-footer">
          <span className="muted" style={{ fontSize: "11px" }}>
            {busyTask ? busyTask : "CHESHIRE linear scaling + Boltzmann statistical mechanics + DP4+"}
          </span>
          <div className="bs-giao-footer-right">
            <button
              type="button"
              className={`secondary-btn ${isBusy ? "bs-giao-btn-disabled" : ""}`}
              disabled={isBusy}
              onClick={() => {
                if (!isBusyRef.current) onClose();
              }}
            >
              Close
            </button>
          </div>
        </footer>
      </div>
    </div>
  );
};

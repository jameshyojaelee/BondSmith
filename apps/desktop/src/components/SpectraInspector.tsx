import type { SpectrumOpenOptions } from "../ipc/client";
import React, { Suspense, lazy, useEffect, useMemo, useRef, useState } from "react";
import type { ChiralCertifiedResultDto } from "../ipc/client";

const ChiralPdaPanel = lazy(() =>
  import("./ChiralPdaPanel").then((m) => ({ default: m.ChiralPdaPanel })),
);
import type { SpectraState, ViewFigureFormat } from "../canvas/SpectraCanvas";
import {
  isProtonSpectrum,
  multipletDisplayLabel,
  multipletNormalizedH,
  type BrukerExperiment,
  type CompoundSummary,
  type DevBmrbFixture,
  type ExperimentalStyle,
  type ManualPeakDto,
  type MultipletDto,
  type SpectraExportFigureRequest,
  type Study1DTraceDto,
} from "../ipc/client";
import { stepsFromBoxes } from "../openSteps";
import { OpenSteps } from "./OpenSteps";
import { integralText, useIntegralDecimals } from "../integralDecimals";
import type { PpmRange, TypedRange } from "../canvas/publicationRange";
import { CopyLookSettings } from "./CopyLookSettings";
import { CONTOUR_PAIRS, contourPair, type ContourStyle } from "../contourStyle";
import { useEphemeralIpcTiming } from "../state/ephemeral";
import { pruneSelectedMultipletIds } from "../state/workspaceHelpers";
import {
  SpectraStackBar,
  type SpectraOverlayItem,
  type SpectraStackMode,
} from "./SpectraStackBar";
import { BlocksEnd, FoldingSection, SectionTitle, setSectionFolded } from "./FoldingSection";

export type ApodizationWindowKind = "NONE" | "EM" | "GM" | "SINE" | "QSINE" | "TRAF";
export type BaselineMode = "auto" | "spline_knots";
export type ZeroFillFactor = 1 | 2 | 4 | 8;
export type DeconvLineShapeModel = "PseudoVoigt" | "Lorentzian" | "Gaussian";
export type ContourPolarityMode = "positive" | "negative" | "both";
export type NmrNucleusId =
  | "1H"
  | "13C"
  | "DEPT-135"
  | "19F"
  | "31P"
  | "11B"
  | "15N"
  | "29Si";

export type RecipeStep = "apodization" | "phase" | "baseline" | "reference";

export interface ProcessingParamsPatch {
  readonly window?: ApodizationWindowKind;
  readonly lbHz?: number;
  readonly gb?: number;
  readonly ssb?: number;
  readonly zfFactor?: ZeroFillFactor;
  readonly pivotPpm?: number;
  readonly baselineMode?: BaselineMode;
  readonly splineKnotsPpm?: readonly number[];
}

export interface MultipletEditPatch {
  readonly label?: string;
  readonly multiplicity?: string;
  readonly j_hz?: readonly number[];
}

export interface ImpurityMatchedPeakDto {
  readonly signal_label: string;
  readonly shift_ppm: number;
  readonly observed_ppm: number;
  readonly multiplicity?: string;
  readonly delta_ppm?: number;
}

export interface TraceImpurityDto {
  readonly compound: string;
  readonly short_name: string;
  readonly nucleus?: string;
  readonly confidence: number;
  readonly coverage?: number;
  readonly matched_signal_count?: number;
  readonly expected_signal_count?: number;
  readonly multi_signal_confirmed?: boolean;
  readonly shifts_ppm?: readonly number[];
  readonly matched_peaks?: readonly ImpurityMatchedPeakDto[];
  /** The user takes it to be in the sample: it is labelled and, if wanted, not integrated. */
  readonly present?: boolean;
}

export interface DeconvComponentDto {
  readonly center_ppm: number;
  readonly amplitude: number;
  readonly fwhm_ppm: number;
  readonly fwhm_hz?: number;
  readonly eta?: number;
  readonly analytical_area: number;
  readonly relative_area_pct: number;
}

export interface DeconvResultDto {
  readonly model?: DeconvLineShapeModel;
  readonly components: readonly DeconvComponentDto[];
  readonly r_squared: number;
  readonly residual_rms?: number;
  readonly iterations?: number;
  readonly converged?: boolean;
}

export interface DeconvRequest {
  readonly model: DeconvLineShapeModel;
  readonly ppmHigh: number;
  readonly ppmLow: number;
  readonly maxPeaks?: number;
}

export interface QnmrComputeRequest {
  readonly standardName: string;
  readonly stdMassMg: number;
  readonly stdMw: number;
  readonly stdPurityPct: number;
  readonly stdProtons: number;
  readonly stdIntegral: number;
  readonly sampleMassMg: number;
  readonly sampleMw: number;
  readonly sampleProtons: number;
  readonly sampleIntegral: number;
}

export interface QnmrResultDto {
  readonly mean_purity_pct: number;
  readonly sd_purity_pct?: number | null;
  readonly rsd_pct?: number | null;
  readonly analyte_mmol?: number;
  readonly warnings?: readonly (string | { readonly kind: string; readonly [k: string]: unknown })[];
}

export interface CrossPeak2DDto {
  readonly id: string;
  readonly f2Ppm: number;
  readonly f1Ppm: number;
  readonly label?: string;
  readonly intensity?: number;
  readonly isPositive?: boolean;
  readonly assigned?: boolean;
}

export type Apodization2DKind = "none" | "em" | "sine" | "qsine";

export type Process2DParams = {
  readonly f2Apod: Apodization2DKind;
  readonly f2ApodParam: number; // LB (Hz) for em, shift_deg (0..180) for sine/qsine
  readonly f1Apod: Apodization2DKind;
  readonly f1ApodParam: number;
  readonly f2Ph0Deg: number;
  readonly f2Ph1Deg: number;
  readonly f1Ph0Deg: number;
  readonly f1Ph1Deg: number;
  readonly f1PhaseExplicit: boolean;
  readonly in0Seconds?: number | null;
  readonly initialDelayHalfDwell?: boolean;
  readonly fcorF1: number;
  readonly magnitudeMode: boolean;
  readonly t1NoiseSubtract: boolean;
  readonly baselineF2: boolean;
  readonly baselineF1: boolean;
};

export interface Nus2DStatusInfo {
  readonly reconstructed?: boolean;
  readonly enabled?: boolean;
  readonly method?: string;
  readonly algorithm?: string;
  readonly samplingPct?: number;
  readonly sampledPoints?: number;
  readonly fullF1Points?: number;
  readonly iterations?: number;
  readonly relativeResidual?: number;
  readonly fnType?: number;
}

export interface External1DProjectionOption {
  readonly id: string;
  readonly label: string;
  readonly nucleus?: string;
  readonly isSigned?: boolean;
}

export interface SpectraAcqMeta {
  readonly title?: string | null;
  readonly pulprog?: string | null;
  readonly d1_s?: number | null;
  readonly aq_s?: number | null;
  readonly ns?: number | null;
}

export interface OverlayTraceTransformItem {
  readonly id: string;
  readonly label: string;
  readonly color: string;
  readonly visible: boolean;
  readonly ppmOffset: number;
  readonly scaleY: number;
}

export interface SpectraInspectorProps {
  readonly state: SpectraState;
  readonly multiplets: readonly MultipletDto[];
  readonly devFixtures: readonly DevBmrbFixture[];
  readonly onUpdateState: (patch: Partial<SpectraState>) => void;
  readonly onAutoPhase: () => void;
  readonly onSolventLockRef: () => void;
  readonly onAnalyzeMultiplets: (expectedTotalH?: number | null) => void;
  readonly onDeleteMultiplet: (id: string) => void;
  readonly onCalibrateIntegral: (id: string, referenceH: number) => void;
  readonly onCopyExperimental: (style: ExperimentalStyle) => void;
  readonly onExportFigure: (req: SpectraExportFigureRequest) => void;
  /** Saves the 1D spectrum exactly as it is on screen, with the chosen labels. */
  readonly onExportViewFigure?: (format: ViewFigureFormat, labels: ViewFigureLabels) => void;
  readonly onCopyViewFigure?: (labels: ViewFigureLabels) => void;
  /** Figures of the range for a paper. */
  readonly publication?: {
    /** The bounds used where nothing is typed. */
    readonly usual: PpmRange | null;
    readonly typed: TypedRange;
    readonly onType: (next: TypedRange) => void;
    readonly onShow: () => void;
    readonly onExport: (format: ViewFigureFormat, labels: ViewFigureLabels) => void;
    readonly onCopy: (labels: ViewFigureLabels) => void;
  };
  readonly onExport2DFigure?: (format: "svg" | "pdf") => void;
  readonly onLoadBrukerFolder: (folderPath: string) => void;
  readonly onPickBrukerFolder: () => void;
  readonly onPickBrukerFile: () => void;
  readonly onPickBrukerFiles?: () => void;
  readonly onLoad2DFolder?: () => void;
  readonly onOpen2DFile?: () => void;
  readonly experiments: readonly BrukerExperiment[];
  readonly onSelectExperiment: (exp: BrukerExperiment) => void;
  readonly acqMeta?: SpectraAcqMeta | null;
  readonly stackMode?: SpectraStackMode;
  readonly onChangeStackMode?: (mode: SpectraStackMode) => void;
  readonly overlayItems?: readonly SpectraOverlayItem[];
  readonly overlayTransformItems?: readonly OverlayTraceTransformItem[];
  readonly study1DTraces?: readonly Study1DTraceDto[];
  readonly overlayLocked?: boolean;
  readonly onAddStudyTraceToOverlay?: (traceId: string) => void;
  readonly onUpdateOverlayTransform?: (
    traceId: string,
    patch: { readonly ppmOffset?: number; readonly scaleY?: number },
  ) => void;
  readonly onToggleOverlayLock?: () => void;
  readonly onToggleOverlayVisible?: (id: string) => void;
  readonly onRemoveOverlay?: (id: string) => void;
  readonly onAddOverlaySpectrum?: () => void;
  readonly showPredictedShifts?: boolean;
  readonly onTogglePredictedShifts?: (show: boolean) => void;
  readonly predictedShiftCount?: number;
  readonly onOpenMultiVendorFile?: () => void;
  readonly stackSpacingPct?: number;
  readonly onStackSpacingChange?: (pct: number) => void;
  /** Integrates one signal by hand (nuclei other than 1H are not integrated automatically). */
  readonly onIntegrateMultiplet?: (id: string) => void;
  readonly onFocusMultipletRegion?: (ppmHigh: number, ppmLow: number) => void;
  // v0.5-v1.0 Processing & Apodization
  readonly processingWindow?: ApodizationWindowKind;
  readonly gbParam?: number;
  readonly ssbParam?: number;
  readonly baselineMode?: BaselineMode;
  readonly splineKnotsPpm?: readonly number[];
  readonly onUpdateProcessingParams?: (patch: ProcessingParamsPatch) => void;
  /** Switches one processing step off, or on again with the values it had. */
  readonly onToggleStep?: (step: RecipeStep, on: boolean) => void;
  readonly pivotPickMode?: boolean;
  readonly onTogglePivotPickMode?: (active: boolean) => void;
  readonly onAddBaselineKnot?: (ppm?: number) => void;
  readonly onClearBaselineKnots?: () => void;
  // v0.5-v1.0 Manual Peak & Multiplet Editing
  readonly manualPeakMode?: boolean;
  readonly manualPeaks?: readonly ManualPeakDto[];
  readonly onToggleManualPeakMode?: (active: boolean) => void;
  readonly onEditMultiplet?: (id: string, patch: MultipletEditPatch) => void;
  readonly onMergeMultiplets?: (ids: readonly string[]) => void;
  /** The signal that peaks are put into by clicks on the spectrum. */
  readonly pickingFor?: string | null;
  readonly onPickFor?: (multipletId: string | null) => void;
  readonly onSplitMultiplet?: (id: string, splitPpm?: number) => void;
  readonly onClassifyMultipletFromPeaks?: (
    multipletId: string,
    peakPpms: readonly number[],
  ) => void;
  readonly onPreviewExperimental?: () => void;
  // v0.5-v1.0 Fulmer Trace Impurities
  readonly impurities?: readonly TraceImpurityDto[];
  readonly showImpurityBadges?: boolean;
  readonly onToggleImpurityBadges?: (show: boolean) => void;
  readonly onDetectImpurities?: () => void;
  readonly excludeImpuritiesFromIntegration?: boolean;
  readonly onToggleExcludeImpurities?: (exclude: boolean) => void;
  readonly onToggleImpurityPresent?: (shortName: string, exclude: boolean) => void;
  // v0.5-v1.0 Line-Shape Deconvolution
  readonly onRunDeconvolution?: (req: DeconvRequest) => void | Promise<void>;
  /** The region to fit is being chosen on the spectrum. */
  readonly deconvPicking?: boolean;
  /** Starts choosing it for this line shape; `null` stops. */
  readonly onPickDeconvRegion?: (model: DeconvLineShapeModel | null) => void;
  readonly deconvResult?: DeconvResultDto | null;
  /** Fits the same region again with another line shape. */
  readonly onRefitDeconv?: (model: DeconvLineShapeModel) => void;
  readonly onSignalsFromFit?: () => void;
  readonly deconvBusy?: boolean;
  // v0.5-v1.0 qNMR Purity
  readonly onComputeQnmr?: (req: QnmrComputeRequest) => void | boolean | Promise<void | boolean>;
  readonly qnmrResult?: QnmrResultDto | null;
  // v0.5-v1.0 Heteronuclei & 2D Mode Controls
  readonly onSelectNucleus?: (nucleus: NmrNucleusId) => void;
  readonly is2DMode?: boolean;
  readonly experiment2D?: string;
  readonly contourThreshold?: number;
  readonly onScaleContourThreshold?: (factor: number) => void;
  readonly contourLevels?: number;
  readonly onChangeContourLevels?: (levels: number) => void;
  readonly contourPolarity?: ContourPolarityMode;
  readonly onChangeContourPolarity?: (polarity: ContourPolarityMode) => void;
  readonly contourStyle?: ContourStyle;
  readonly onChangeContourStyle?: (style: ContourStyle) => void;
  readonly contourDark?: boolean;
  readonly onPick2DCrossPeaks?: () => void;
  readonly onClearAll2DPeaks?: () => void;
  readonly show2DMarkers?: boolean;
  readonly onToggleShow2DMarkers?: (show: boolean) => void;
  readonly autoPick2DOnOpen?: boolean;
  readonly onToggleAutoPick2DOnOpen?: (enabled: boolean) => void;
  readonly onJoint1D2DAutoAssign?: () => void;
  readonly crossPeaks2D?: readonly CrossPeak2DDto[];
  readonly onFocusCrossPeak2D?: (peak: CrossPeak2DDto) => void;
  readonly onDeleteCrossPeak2D?: (id: string) => void;
  // Issue #13: Copy Spectrum Across Compounds & Reaction Kinetics Series
  readonly studyCompounds?: readonly CompoundSummary[];
  readonly activeCompoundId?: string | null;
  readonly onCopySpectrumToCompound?: (targetCompoundId: string) => void;
  readonly onOpenKineticsSeries?: () => void;
  // Phase 0A/1/2: 2D Processing, NUS IST-S, F1 Folding & Docked External 1D Projections
  readonly process2DParams?: Partial<Process2DParams>;
  readonly process2DBusy?: boolean;
  readonly onRun2DProcess?: (params: Process2DParams) => void | Promise<void>;
  readonly lp1DParams?: {
    readonly mode: string;
    readonly order: number;
    readonly forwardPoints: number;
    readonly backwardPoints: number;
  };
  readonly onDeleteMultiplets?: (ids: readonly string[]) => void;
  readonly openOptions?: SpectrumOpenOptions;
  readonly onChangeOpenOptions?: (options: SpectrumOpenOptions) => void;
  readonly onShowTopspin?: (show: boolean) => void;
  readonly onReprocess?: () => void;
  readonly baselineKnotsHidden?: boolean;
  readonly onHideBaselineKnots?: (hidden: boolean) => void;
  readonly onApply1DLinearPrediction?: (
    mode: string,
    order: number,
    forwardPoints: number,
    backwardPoints: number,
  ) => void | Promise<void>;
  readonly lp2DParams?: {
    readonly enabled: boolean;
    readonly order: number;
    readonly points: number;
  };
  readonly onApply2DLinearPrediction?: (
    enabled: boolean,
    order: number,
    points: number,
  ) => void | Promise<void>;
  readonly external1DOptions?: readonly External1DProjectionOption[];
  readonly selectedExternalF2Id?: string | null;
  readonly selectedExternalF1Id?: string | null;
  readonly onSelectExternal1D?: (axis: "f2" | "f1", spectrumId: string | null) => void;
  readonly f1FoldingWarnings?: readonly string[];
  readonly nusInfo?: Nus2DStatusInfo | null;
  // v1.3 Small-Molecule Chiral HPLC %ee Certification & 3D PDA Homogeneity
  readonly activeMzmlName?: string | null;
  readonly pdaAvailable?: boolean;
  readonly onChiralCertifiedResult?: (result: ChiralCertifiedResultDto) => void;
}

interface NucleusMeta {
  readonly id: NmrNucleusId;
  readonly pretty: string;
  readonly refStandard: string;
}

const SUPPORTED_NUCLEI: readonly NucleusMeta[] = [
  { id: "1H", pretty: "¹H", refStandard: "TMS" },
  { id: "13C", pretty: "¹³C", refStandard: "TMS" },
  { id: "DEPT-135", pretty: "DEPT-135", refStandard: "CH/CH₃ +, CH₂ -" },
  { id: "19F", pretty: "¹⁹F", refStandard: "CFCl₃" },
  { id: "31P", pretty: "³¹P", refStandard: "85% H₃PO₄" },
  { id: "11B", pretty: "¹¹B", refStandard: "BF₃·OEt₂" },
  { id: "15N", pretty: "¹⁵N", refStandard: "NH₃ / MeNO₂" },
  { id: "29Si", pretty: "²⁹Si", refStandard: "TMS" },
];

const APODIZATION_WINDOWS: readonly ApodizationWindowKind[] = ["NONE", 
  "EM",
  "GM",
  "SINE",
  "QSINE",
  "TRAF",
];

const APODIZATION_2D_KINDS: readonly { readonly id: Apodization2DKind; readonly label: string }[] = [
  { id: "none", label: "None" },
  { id: "em", label: "EM" },
  { id: "sine", label: "SINE" },
  { id: "qsine", label: "QSINE" },
];

const DEFAULT_PROCESS_2D: Process2DParams = {
  f2Apod: "qsine",
  f2ApodParam: 90,
  f1Apod: "qsine",
  f1ApodParam: 90,
  f2Ph0Deg: 0,
  f2Ph1Deg: 0,
  f1Ph0Deg: 0,
  f1Ph1Deg: 0,
  f1PhaseExplicit: false,
  in0Seconds: null,
  initialDelayHalfDwell: false,
  fcorF1: 0.5,
  magnitudeMode: false,
  t1NoiseSubtract: false,
  baselineF2: false,
  baselineF1: false,
};

const ZERO_FILL_FACTORS: readonly ZeroFillFactor[] = [1, 2, 4, 8];

const DECONV_MODELS: readonly { readonly id: DeconvLineShapeModel; readonly label: string }[] = [
  { id: "PseudoVoigt", label: "PseudoVoigt" },
  { id: "Lorentzian", label: "Lorentzian" },
  { id: "Gaussian", label: "Gaussian" },
];

interface QnmrPreset {
  readonly id: string;
  readonly name: string;
  readonly mw: number;
  readonly protons: number;
  readonly hintPpm: string;
}

const QNMR_PRESETS: readonly QnmrPreset[] = [
  {
    id: "tmb",
    name: "1,3,5-Trimethoxybenzene",
    mw: 168.192,
    protons: 3,
    hintPpm: "6.08 ppm (3H) / 3.75 ppm (9H)",
  },
  {
    id: "maleic",
    name: "Maleic acid",
    mw: 116.072,
    protons: 2,
    hintPpm: "6.29 ppm (2H, DMSO-d₆)",
  },
  {
    id: "dmso2",
    name: "Dimethyl sulfone",
    mw: 94.128,
    protons: 6,
    hintPpm: "2.94 ppm (6H)",
  },
  {
    id: "benzyl_benzoate",
    name: "Benzyl benzoate",
    mw: 212.248,
    protons: 2,
    hintPpm: "5.35 ppm (2H)",
  },
  {
    id: "custom",
    name: "Custom Standard",
    mw: 150.0,
    protons: 1,
    hintPpm: "Enter MW and proton count",
  },
];

function normalizeNucleusId(raw: string | undefined, pulprog?: string): NmrNucleusId {
  const combined = `${raw ?? ""} ${pulprog ?? ""}`.toUpperCase();
  if (combined.includes("DEPT")) return "DEPT-135";
  const norm = (raw ?? "1H")
    .replace(/¹/g, "1")
    .replace(/²/g, "2")
    .replace(/³/g, "3")
    .replace(/⁹/g, "9")
    .replace(/⁵/g, "5")
    .trim()
    .toUpperCase()
    .replace(/[^A-Z0-9]/g, "");
  if (norm === "13C" || norm === "C13") return "13C";
  if (norm === "19F" || norm === "F19") return "19F";
  if (norm === "31P" || norm === "P31") return "31P";
  if (norm === "11B" || norm === "B11") return "11B";
  if (norm === "15N" || norm === "N15") return "15N";
  if (norm === "29SI" || norm === "SI29") return "29Si";
  return "1H";
}

function parseJList(raw: string): number[] {
  return raw
    .split(/[,\s;]+/)
    .map((tok) => Number(tok.trim()))
    .filter((v) => Number.isFinite(v) && v >= 0);
}

function formatQnmrWarning(
  w: string | { readonly kind: string; readonly [k: string]: unknown },
): string {
  if (typeof w === "string") return w;
  if (w.kind === "high_rsd" && typeof w.rsd_pct === "number") {
    return `High RSD (${w.rsd_pct.toFixed(2)}%) across signals`;
  }
  if (w.kind === "mean_purity_above_limit" && typeof w.purity_pct === "number") {
    return `Mean purity ${w.purity_pct.toFixed(1)}% exceeds 102%`;
  }
  if (w.kind === "single_signal") {
    return "Single signal: RSD consistency unavailable";
  }
  return w.kind.replace(/_/g, " ");
}

function confidenceTone(conf: number): { readonly label: string; readonly cls: string } {
  if (conf >= 0.75) return { label: "High", cls: "is-high" };
  if (conf >= 0.45) return { label: "Med", cls: "is-med" };
  return { label: "Low", cls: "is-low" };
}

const SCOPED_STYLES = `
.bs-spec-subcard {
  padding: 7px 8px;
  border-radius: 7px;
  background: var(--bg-elevated);
  border: 1px solid var(--border-subtle);
  display: flex;
  flex-direction: column;
  gap: 6px;
}

.bs-spec-row {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 6px;
}

.bs-spec-grid-2 {
  display: grid;
  grid-template-columns: repeat(2, minmax(0, 1fr));
  gap: 6px;
}

.bs-spec-field {
  display: flex;
  flex-direction: column;
  gap: 3px;
  min-width: 0;
}

.bs-spec-label {
  font-size: 10px;
  font-weight: 600;
  color: var(--ink-muted);
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 4px;
}

.bs-spec-range {
  width: 100%;
  accent-color: var(--accent);
  height: 14px;
  margin: 0;
  cursor: pointer;
}

.bs-spec-pill-group {
  display: flex;
  flex-wrap: wrap;
  gap: 4px;
}

.bs-spec-nuc-pill {
  padding: 2px 6px;
  border-radius: 5px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  color: var(--ink-secondary);
  font-family: var(--font-mono);
  font-size: 10px;
  font-weight: 600;
  cursor: pointer;
  line-height: 1.3;
}

.bs-spec-nuc-pill:hover:not(:disabled) {
  border-color: var(--border-strong);
  color: var(--ink-primary);
}

.bs-spec-nuc-pill.is-active {
  border-color: var(--accent);
  background: var(--bg-active);
  color: var(--accent-ink);
}

.bs-spec-nuc-pill:disabled {
  cursor: default;
}

.bs-spec-accordion-btn {
  width: 100%;
  padding: 0;
  border: none;
  background: transparent;
  display: flex;
  align-items: baseline;
  gap: 6px;
  cursor: pointer;
  text-align: left;
}

.bs-spec-accordion-btn .panel-section-title {
  margin-bottom: 0;
}

.bs-spec-caret {
  font-size: 10px;
  color: var(--ink-muted);
  font-family: var(--font-mono);
}

.bs-spec-badge {
  font-family: var(--font-mono);
  font-size: 9.5px;
  font-weight: 600;
  padding: 1px 5px;
  border-radius: 999px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-segmented);
  color: var(--ink-secondary);
  white-space: nowrap;
}

.bs-spec-badge.is-high {
  background: color-mix(in srgb, var(--ok) 14%, transparent);
  border-color: color-mix(in srgb, var(--ok) 40%, transparent);
  color: var(--ok);
}

.bs-spec-badge.is-med {
  background: var(--lint-warning-bg);
  border-color: color-mix(in srgb, var(--lint-warning) 40%, transparent);
  color: var(--lint-warning);
}

.bs-spec-badge.is-low {
  background: var(--bg-segmented);
  color: var(--ink-muted);
}

.bs-spec-badge.is-pos {
  background: var(--info-bg);
  color: var(--info-ink);
  border-color: var(--selection-soft);
}

.bs-spec-badge.is-neg {
  background: var(--accent-tint);
  color: var(--accent-ink);
  border-color: rgba(var(--accent-rgb), 0.35);
}

.bs-spec-toggle-btn {
  border: 1px solid var(--border-strong);
  background: var(--bg-elevated);
  color: var(--ink-secondary);
  border-radius: 6px;
  padding: 4px 7px;
  font-size: 10.5px;
  font-weight: 550;
  cursor: pointer;
  display: inline-flex;
  align-items: center;
  justify-content: center;
  gap: 4px;
}

.bs-spec-toggle-btn:hover {
  background: var(--bg-hover);
  color: var(--ink-primary);
}

.bs-spec-toggle-btn.is-active {
  border-color: var(--accent);
  background: var(--bg-active);
  color: var(--accent-ink);
}

.bs-spec-multiplet-edit {
  display: flex;
  flex-direction: column;
  gap: 5px;
  padding: 6px;
  margin-top: 3px;
  border-radius: 6px;
  background: var(--bg-panel);
  border: 1px solid var(--border-strong);
}

.bs-spec-impurity-list,
.bs-spec-deconv-list,
.bs-spec-xpeak-list {
  display: flex;
  flex-direction: column;
  gap: 4px;
  max-height: 150px;
  overflow-y: auto;
}

.bs-spec-item-row {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 6px;
  padding: 4px 6px;
  border-radius: 6px;
  background: var(--bg-panel);
  border: 1px solid var(--border-subtle);
  font-size: 10.5px;
}

.bs-spec-item-row.is-clickable {
  cursor: pointer;
}

.bs-spec-item-row.is-clickable:hover {
  border-color: var(--border-strong);
  background: var(--bg-hover);
}

.bs-spec-qnmr-readout {
  display: flex;
  align-items: baseline;
  justify-content: space-between;
  gap: 8px;
  padding: 7px 9px;
  border-radius: 7px;
  background: var(--bg-panel);
  border: 1px solid var(--border-strong);
}

.bs-spec-qnmr-pct {
  font-family: var(--font-mono);
  font-size: 16px;
  font-weight: 700;
  color: var(--accent-ink);
}

.bs-spec-knot-chips {
  display: flex;
  flex-wrap: wrap;
  gap: 4px;
}

.bs-spec-warning-banner {
  display: flex;
  align-items: flex-start;
  gap: 6px;
  padding: 6px 8px;
  border-radius: 6px;
  background: var(--lint-warning-bg);
  border: 1px solid color-mix(in srgb, var(--lint-warning) 42%, transparent);
  color: var(--lint-warning);
  font-size: 10.5px;
  line-height: 1.38;
}

.bs-spec-nus-banner {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 6px;
  padding: 5px 8px;
  border-radius: 6px;
  background: var(--info-bg);
  border: 1px solid var(--selection-soft);
  color: var(--info-ink);
  font-size: 10px;
}

.bs-spec-in0-readout {
  font-family: var(--font-mono);
  font-size: 9.5px;
  color: var(--ink-secondary);
  padding: 4px 6px;
  border-radius: 5px;
  background: var(--bg-panel);
  border: 1px dashed var(--border-strong);
  line-height: 1.35;
}
`;

const OPEN_STEP_CHOICES: readonly (readonly [
  "autoPhase" | "baseline" | "solventReference" | "lineBroadening",
  string,
])[] = [
  ["autoPhase", "Automatic phase"],
  ["baseline", "Baseline (arPLS)"],
  ["solventReference", "Solvent reference"],
  ["lineBroadening", "Line broadening (EM)"],
];

export interface ViewFigureLabels {
  readonly peakLabels: boolean;
  readonly integrals: boolean;
  readonly axisLabel: boolean;
  readonly insets: boolean;
  readonly reference: boolean;
  readonly onePeakColor: boolean;
  readonly title: boolean;
  readonly info: boolean;
  readonly transparent: boolean;
}

const FIGURE_LABELS_KEY = "bondsmith.spectra.figureLabels.v1";

const ContourColors: React.FC<{
  readonly style: ContourStyle;
  readonly dark: boolean;
  readonly onChange: (style: ContourStyle) => void;
}> = ({ style, dark, onChange }) => {
  const now = contourPair(style, dark);
  return (
    <div className="contour-colors">
      <span className="bs-spec-label">Colors</span>
      <div>
        <select
          className="solvent-select"
          aria-label="2D contour colors"
          value={style.pair}
          onChange={(e) => onChange({ ...style, ...now, pair: e.target.value })}
        >
          {CONTOUR_PAIRS.map(([name]) => (
            <option key={name}>{name}</option>
          ))}
          <option value="own">Own colors</option>
        </select>
        {(["positive", "negative"] as const).map((side) => (
          <label key={side} title={side === "positive" ? "Peaks up" : "Peaks down"}>
            {side === "positive" ? "Up" : "Down"}
            <input
              type="color"
              aria-label={side === "positive" ? "Color of peaks up" : "Color of peaks down"}
              value={now[side]}
              onChange={(e) => onChange({ ...style, ...now, [side]: e.target.value, pair: "own" })}
            />
          </label>
        ))}
      </div>
      <div className="segmented-choice" role="radiogroup" aria-label="2D contour shading">
        {([[false, "Plain"], [true, "Gradient"]] as const).map(([gradient, label]) => (
          <button
            key={label}
            type="button"
            role="radio"
            aria-checked={style.gradient === gradient}
            className={`choice-btn ${style.gradient === gradient ? "is-active" : ""}`}
            title={gradient ? "Weak levels pale, strong levels deep" : undefined}
            onClick={() => onChange({ ...style, gradient })}
          >
            {label}
          </button>
        ))}
      </div>
    </div>
  );
};

const FIGURE_LABEL_CHOICES: readonly (readonly [keyof ViewFigureLabels, string])[] = [
  ["peakLabels", "Peak labels"],
  ["integrals", "Integrals"],
  ["axisLabel", "Axis title"],
  ["insets", "Zoom insets"],
  ["reference", "Solvent reference"],
  ["onePeakColor", "Peaks in one color"],
  ["title", "Name"],
  ["info", "Nucleus, MHz, solvent"],
  ["transparent", "Transparent"],
];

function readFigureLabels(): ViewFigureLabels {
  const base: ViewFigureLabels = {
    peakLabels: true,
    integrals: true,
    axisLabel: true,
    insets: true,
    reference: true,
    onePeakColor: false,
    title: false,
    info: false,
    transparent: false,
  };
  try {
    const saved = JSON.parse(window.localStorage.getItem(FIGURE_LABELS_KEY) ?? "{}") as Partial<ViewFigureLabels>;
    const pick = (key: keyof ViewFigureLabels): boolean =>
      typeof saved[key] === "boolean" ? saved[key] : base[key];
    return {
      peakLabels: pick("peakLabels"),
      integrals: pick("integrals"),
      axisLabel: pick("axisLabel"),
      insets: pick("insets"),
      reference: pick("reference"),
      onePeakColor: pick("onePeakColor"),
      title: pick("title"),
      info: pick("info"),
      transparent: pick("transparent"),
    };
  } catch {
    return base;
  }
}

export const SpectraInspector: React.FC<SpectraInspectorProps> = React.memo(({
  state,
  multiplets,
  devFixtures,
  onUpdateState,
  onAutoPhase,
  onSolventLockRef,
  onAnalyzeMultiplets,
  onDeleteMultiplet,
  onCalibrateIntegral,
  onIntegrateMultiplet,
  onCopyExperimental,
  onExportFigure,
  onExportViewFigure,
  onCopyViewFigure,
  publication,
  onExport2DFigure,
  onLoadBrukerFolder,
  onPickBrukerFolder,
  onPickBrukerFile,
  onPickBrukerFiles,
  experiments,
  onSelectExperiment,
  acqMeta,
  stackMode,
  onChangeStackMode,
  overlayItems,
  overlayTransformItems,
  study1DTraces,
  overlayLocked = false,
  onAddStudyTraceToOverlay,
  onUpdateOverlayTransform,
  onToggleOverlayLock,
  onToggleOverlayVisible,
  onRemoveOverlay,
  onAddOverlaySpectrum,
  showPredictedShifts,
  onTogglePredictedShifts,
  predictedShiftCount,
  onOpenMultiVendorFile,
  stackSpacingPct,
  onStackSpacingChange,
  onFocusMultipletRegion,
  processingWindow,
  gbParam,
  ssbParam,
  baselineMode,
  splineKnotsPpm,
  onUpdateProcessingParams,
  onToggleStep,
  pivotPickMode,
  onTogglePivotPickMode,
  onAddBaselineKnot,
  onClearBaselineKnots,
  manualPeakMode,
  manualPeaks,
  onToggleManualPeakMode,
  onEditMultiplet,
  onMergeMultiplets,
  pickingFor = null,
  onPickFor,
  onSplitMultiplet,
  onClassifyMultipletFromPeaks,
  onPreviewExperimental,
  impurities,
  showImpurityBadges,
  onToggleImpurityBadges,
  onDetectImpurities,
  excludeImpuritiesFromIntegration,
  onToggleExcludeImpurities,
  onToggleImpurityPresent,
  onRunDeconvolution,
  deconvPicking = false,
  onPickDeconvRegion,
  onRefitDeconv,
  onSignalsFromFit,
  deconvResult,
  deconvBusy = false,
  onComputeQnmr,
  qnmrResult,
  onSelectNucleus,
  is2DMode = false,
  experiment2D,
  contourThreshold,
  onScaleContourThreshold,
  contourLevels,
  onChangeContourLevels,
  contourPolarity,
  onChangeContourPolarity,
  contourStyle,
  onChangeContourStyle,
  contourDark = false,
  onPick2DCrossPeaks,
  onClearAll2DPeaks,
  show2DMarkers = true,
  onToggleShow2DMarkers,
  autoPick2DOnOpen = true,
  onToggleAutoPick2DOnOpen,
  onJoint1D2DAutoAssign,
  crossPeaks2D,
  onFocusCrossPeak2D,
  onDeleteCrossPeak2D,
  studyCompounds,
  activeCompoundId,
  onCopySpectrumToCompound,
  onOpenKineticsSeries,
  process2DParams,
  process2DBusy = false,
  onRun2DProcess,
  lp1DParams,
  onDeleteMultiplets,
  openOptions,
  onChangeOpenOptions,
  onShowTopspin,
  onReprocess,
  baselineKnotsHidden = false,
  onHideBaselineKnots,
  onApply1DLinearPrediction,
  lp2DParams,
  onApply2DLinearPrediction,
  external1DOptions,
  selectedExternalF2Id,
  selectedExternalF1Id,
  onSelectExternal1D,
  f1FoldingWarnings,
  nusInfo,
  activeMzmlName,
  pdaAvailable = false,
  onChiralCertifiedResult,
}) => {
  const { rustIpcMs, spectraBytes } = useEphemeralIpcTiming();
  const activeNucleus = normalizeNucleusId(state.nucleus, state.pulprog);
  const isProton = isProtonSpectrum(state.nucleus) && activeNucleus === "1H";

  const [folderDraft, setFolderDraft] = useState<string>(
    state.loadedFolder ?? devFixtures[0]?.path ?? "tests/oracle/fixtures/bmrb/bmse000427_1H",
  );
  const [expectedH, setExpectedH] = useState<string>("");
  const [expStyle, setExpStyle] = useState<ExperimentalStyle>("acs");
  const [insetHigh, setInsetHigh] = useState<string>("");
  const [insetLow, setInsetLow] = useState<string>("");
  const [figureLabels, setFigureLabels] = useState<ViewFigureLabels>(readFigureLabels);
  const setFigureLabel = (key: keyof ViewFigureLabels, value: boolean): void => {
    const next = { ...figureLabels, [key]: value };
    setFigureLabels(next);
    try {
      window.localStorage.setItem(FIGURE_LABELS_KEY, JSON.stringify(next));
    } catch {
      // Storage may be unavailable; the choice then lasts until reload.
    }
  };
  const [exportTransparent, setExportTransparent] = useState<boolean>(true);
  const [calId, setCalId] = useState<string | null>(null);
  const [calVal, setCalVal] = useState<string>("1.0");
  const [localStackSpacing, setLocalStackSpacing] = useState<number>(35);
  const [lp1DOpen, setLp1DOpen] = useState<boolean>(false);
  const [lp1DMode, setLp1DMode] = useState<string>(lp1DParams?.mode ?? "off");
  const [lp1DOrder, setLp1DOrder] = useState<number>(lp1DParams?.order ?? 16);
  const [lp1DForwardPts, setLp1DForwardPts] = useState<number>(lp1DParams?.forwardPoints ?? 256);
  const [lp1DBackwardPts, setLp1DBackwardPts] = useState<number>(lp1DParams?.backwardPoints ?? 3);
  const [lp1DBusy, setLp1DBusy] = useState<boolean>(false);

  const [lp2DEnabled, setLp2DEnabled] = useState<boolean>(lp2DParams?.enabled ?? false);
  const [lp2DOrder, setLp2DOrder] = useState<number>(lp2DParams?.order ?? 8);
  const [lp2DPoints, setLp2DPoints] = useState<number>(lp2DParams?.points ?? 64);
  const [lp2DBusy, setLp2DBusy] = useState<boolean>(false);

  useEffect(() => {
    if (!lp1DParams) return;
    setLp1DMode(lp1DParams.mode || "off");
    if (Number.isFinite(lp1DParams.order)) setLp1DOrder(lp1DParams.order);
    if (Number.isFinite(lp1DParams.forwardPoints)) setLp1DForwardPts(lp1DParams.forwardPoints);
    if (Number.isFinite(lp1DParams.backwardPoints)) setLp1DBackwardPts(lp1DParams.backwardPoints);
  }, [lp1DParams?.mode, lp1DParams?.order, lp1DParams?.forwardPoints, lp1DParams?.backwardPoints]);

  useEffect(() => {
    if (!lp2DParams) return;
    setLp2DEnabled(Boolean(lp2DParams.enabled));
    if (Number.isFinite(lp2DParams.order)) setLp2DOrder(lp2DParams.order);
    if (Number.isFinite(lp2DParams.points)) setLp2DPoints(lp2DParams.points);
  }, [lp2DParams?.enabled, lp2DParams?.order, lp2DParams?.points]);
  const [copyTargetCompoundId, setCopyTargetCompoundId] = useState<string>("");

  // Processing & apodization local fallbacks (controlled props override when passed)
  const [localWindow, setLocalWindow] = useState<ApodizationWindowKind>("EM");
  const [localGb, setLocalGb] = useState<number>(0.15);
  const [localSsb, setLocalSsb] = useState<number>(2);
  const [localBaselineMode, setLocalBaselineMode] = useState<BaselineMode>("auto");
  const [localSplineKnots, setLocalSplineKnots] = useState<readonly number[]>([]);
  const [knotDraftPpm, setKnotDraftPpm] = useState<string>("");
  const [localPivotPick, setLocalPivotPick] = useState<boolean>(false);

  // Manual peak & multiplet editing state
  const [localManualPeakMode, setLocalManualPeakMode] = useState<boolean>(false);
  const [selectedMultipletIds, setSelectedMultipletIds] = useState<readonly string[]>([]);
  useEffect(() => {
    setSelectedMultipletIds((prev) => pruneSelectedMultipletIds(prev, multiplets));
  }, [multiplets]);
  const [editingId, setEditingId] = useState<string | null>(null);
  const [editLabel, setEditLabel] = useState<string>("");
  const [editMult, setEditMult] = useState<string>("");
  const [editJText, setEditJText] = useState<string>("");

  // Fulmer trace impurities accordion & fallbacks
  const [impuritiesOpen, setImpuritiesOpen] = useState<boolean>(
    Boolean(impurities && impurities.length > 0),
  );
  const [localShowImpurityBadges, setLocalShowImpurityBadges] = useState<boolean>(true);
  const [localExcludeImpurities, setLocalExcludeImpurities] = useState<boolean>(true);

  // Line-shape deconvolution state
  const [deconvOpen, setDeconvOpen] = useState<boolean>(Boolean(deconvResult));
  const [deconvModel, setDeconvModel] = useState<DeconvLineShapeModel>("PseudoVoigt");

  // qNMR purity calculator accordion state
  const [qnmrOpen, setQnmrOpen] = useState<boolean>(false);
  const [chiralPdaOpen, setChiralPdaOpen] = useState<boolean>(false);
  const [qnmrPresetId, setQnmrPresetId] = useState<string>("tmb");
  const [stdMassMg, setStdMassMg] = useState<string>("10.0");
  const [stdMw, setStdMw] = useState<string>("168.192");
  const [stdPurityPct, setStdPurityPct] = useState<string>("99.5");
  const [stdProtons, setStdProtons] = useState<string>("3");
  const [stdIntegral, setStdIntegral] = useState<string>("3.00");
  const [sampleMassMg, setSampleMassMg] = useState<string>("12.0");
  const [sampleMw, setSampleMw] = useState<string>("180.159");
  const [sampleProtons, setSampleProtons] = useState<string>("3");
  const [sampleIntegral, setSampleIntegral] = useState<string>("3.20");

  // 2D mode local fallbacks
  const [localContourThreshold, setLocalContourThreshold] = useState<number>(1.0);
  const [localContourLevels, setLocalContourLevels] = useState<number>(12);
  const [contourLevelsDraft, setContourLevelsDraft] = useState<string>(String(contourLevels ?? 12));
  const [localContourPolarity, setLocalContourPolarity] = useState<ContourPolarityMode>("both");
  const [localProc2D, setLocalProc2D] = useState<Process2DParams>(() => ({
    ...DEFAULT_PROCESS_2D,
    ...process2DParams,
  }));
  const [localExtF2Id, setLocalExtF2Id] = useState<string>("");
  const [localExtF1Id, setLocalExtF1Id] = useState<string>("");
  const [qnmrResultDirty, setQnmrResultDirty] = useState<boolean>(false);
  const qnmrRunSeqRef = useRef<number>(0);

  useEffect(() => {
    if (process2DParams) {
      setLocalProc2D((prev) => ({ ...prev, ...process2DParams }));
    }
  }, [process2DParams]);

  const markQnmrDirty = (): void => {
    qnmrRunSeqRef.current += 1;
    setQnmrResultDirty(true);
  };

  useEffect(() => {
    setQnmrResultDirty(false);
  }, [qnmrResult]);

  useEffect(() => {
    if (contourLevels !== undefined) {
      setContourLevelsDraft(String(contourLevels));
    }
  }, [contourLevels]);

  useEffect(() => {
    if (state.loadedFolder) {
      setFolderDraft(state.loadedFolder);
    }
  }, [state.loadedFolder]);

  useEffect(() => {
    if (impurities && impurities.length > 0) {
      setImpuritiesOpen(true);
    }
  }, [impurities]);

  useEffect(() => {
    if (deconvResult) {
      setDeconvOpen(true);
    }
  }, [deconvResult]);

  // Prune stale multiplet selections when multiplets list changes
  useEffect(() => {
    const valid = new Set(multiplets.map((m) => m.id));
    setSelectedMultipletIds((prev) => prev.filter((id) => valid.has(id)));
    if (editingId && !valid.has(editingId)) {
      setEditingId(null);
    }
  }, [multiplets, editingId]);

  const effectiveWindow = processingWindow ?? localWindow;
  const effectiveGb = gbParam ?? localGb;
  const effectiveSsb = ssbParam ?? localSsb;
  const effectiveBaselineMode = baselineMode ?? localBaselineMode;
  const effectiveSplineKnots = splineKnotsPpm ?? localSplineKnots;
  const effectivePivotPick = pivotPickMode ?? localPivotPick;
  const effectiveManualPeak = manualPeakMode ?? localManualPeakMode;
  const effectiveShowBadges = showImpurityBadges ?? localShowImpurityBadges;
  const effectiveExcludeImpurities = excludeImpuritiesFromIntegration ?? localExcludeImpurities;
  const effectiveContourThreshold = contourThreshold ?? localContourThreshold;
  const effectiveContourLevels = contourLevels ?? localContourLevels;
  const effectiveContourPolarity = contourPolarity ?? localContourPolarity;

  const activeNucleusMeta =
    SUPPORTED_NUCLEI.find((n) => n.id === activeNucleus) ?? SUPPORTED_NUCLEI[0]!;

  const emitProcessingPatch = (patch: ProcessingParamsPatch): void => {
    if (patch.window !== undefined) setLocalWindow(patch.window);
    if (patch.gb !== undefined) setLocalGb(patch.gb);
    if (patch.ssb !== undefined) setLocalSsb(patch.ssb);
    if (patch.baselineMode !== undefined) setLocalBaselineMode(patch.baselineMode);
    if (patch.splineKnotsPpm !== undefined) setLocalSplineKnots(patch.splineKnotsPpm);
    if (
      patch.lbHz !== undefined ||
      patch.zfFactor !== undefined ||
      patch.pivotPpm !== undefined
    ) {
      const statePatch: Partial<SpectraState> = {
        ...(patch.lbHz !== undefined ? { lbHz: patch.lbHz } : {}),
        ...(patch.zfFactor !== undefined ? { zfFactor: patch.zfFactor } : {}),
        ...(patch.pivotPpm !== undefined ? { pivotPpm: patch.pivotPpm } : {}),
      };
      onUpdateState(statePatch);
    }
    onUpdateProcessingParams?.(patch);
  };

  const integralDecimals = useIntegralDecimals();
  const processingSectionRef = useRef<HTMLElement | null>(null);
  const stepsOn: Readonly<Record<RecipeStep, boolean>> = {
    apodization: effectiveWindow !== "NONE",
    phase: Math.abs(state.ph0Deg) > 1e-6 || Math.abs(state.ph1Deg) > 1e-6,
    baseline: state.arplsEnabled || (effectiveBaselineMode === "spline_knots" && effectiveSplineKnots.length >= 2),
    reference: state.solventRefMatched || Math.abs(state.manualShiftDeltaPpm) > 1e-4,
  };
  const signedPpm = (v: number): string => `${v >= 0 ? "+" : "−"}${Math.abs(v).toFixed(3)} ppm`;
  const noSpectrum = !state.loadedFolder && !state.rawSha256;
  const stepToggle = (step: RecipeStep, label: string, on: boolean): React.ReactElement => (
    <label
      className="recipe-step-toggle"
      title={
        noSpectrum
          ? "Open a spectrum first"
          : state.topspinShown
          ? "TopSpin's result is shown as it is. Switch to Reprocessed to change the steps."
          : on
            ? "Switch this step off"
            : "Switch this step on again, with its last settings"
      }
    >
      <input
        type="checkbox"
        checked={on && !noSpectrum}
        disabled={!onToggleStep || noSpectrum || state.topspinShown === true}
        onChange={(e) => onToggleStep?.(step, e.target.checked)}
      />
      <strong>{label}</strong>
    </label>
  );
  const openStepTool = (tool: Partial<SpectraState>): void =>
    onUpdateState({ activeHud: "none", boxZoomActive: false, manualRefActive: false, integrateActive: false, ...tool });

  const parsedInset = (): { insetPpmHigh: number | null; insetPpmLow: number | null } => {
    const hi = insetHigh.trim() ? Number(insetHigh) : NaN;
    const lo = insetLow.trim() ? Number(insetLow) : NaN;
    if (Number.isFinite(hi) && Number.isFinite(lo) && hi > lo) {
      return { insetPpmHigh: hi, insetPpmLow: lo };
    }
    return { insetPpmHigh: null, insetPpmLow: null };
  };

  const toggleMultipletSelected = (id: string): void => {
    setSelectedMultipletIds((prev) =>
      prev.includes(id) ? prev.filter((item) => item !== id) : [...prev, id],
    );
  };

  const startEditingMultiplet = (m: MultipletDto): void => {
    setEditingId(m.id);
    setEditLabel(multipletDisplayLabel(m));
    setEditMult(m.multiplicity);
    setEditJText(m.j_hz.map((j) => j.toFixed(1)).join(", "));
  };

  const commitMultipletEdit = (id: string): void => {
    const patch: MultipletEditPatch = {
      label: editLabel.trim() || undefined,
      multiplicity: editMult.trim() || "m",
      j_hz: parseJList(editJText),
    };
    onEditMultiplet?.(id, patch);
    setEditingId(null);
  };

  // Instant local qNMR purity calculation (overridden by backend qnmrResult when supplied)
  const localQnmrEstimate = useMemo(() => {
    const mStd = Number(stdMassMg);
    const mwStd = Number(stdMw);
    const pStd = Number(stdPurityPct);
    const nStd = Number(stdProtons);
    const iStd = Number(stdIntegral);
    const mX = Number(sampleMassMg);
    const mwX = Number(sampleMw);
    const nX = Number(sampleProtons);
    const iX = Number(sampleIntegral);
    const nums = [mStd, mwStd, pStd, nStd, iStd, mX, mwX, nX, iX];
    if (!nums.every((v) => Number.isFinite(v) && v > 0) || pStd > 100) {
      return null;
    }
    const purityPct = (iX / iStd) * (nStd / nX) * (mwX / mwStd) * (mStd / mX) * pStd;
    const stdMmol = (mStd / mwStd) * (pStd / 100);
    const analyteMmol = stdMmol * (nStd / nX) * (iX / iStd);
    return Number.isFinite(purityPct) ? { purityPct, analyteMmol } : null;
  }, [
    stdMassMg,
    stdMw,
    stdPurityPct,
    stdProtons,
    stdIntegral,
    sampleMassMg,
    sampleMw,
    sampleProtons,
    sampleIntegral,
  ]);

  const handleSelectQnmrPreset = (presetId: string): void => {
    setQnmrPresetId(presetId);
    markQnmrDirty();
    const found = QNMR_PRESETS.find((p) => p.id === presetId);
    if (found && found.id !== "custom") {
      setStdMw(String(found.mw));
      setStdProtons(String(found.protons));
    }
  };

  const handleRunQnmr = async (): Promise<void> => {
    if (!localQnmrEstimate) return;
    const preset = QNMR_PRESETS.find((p) => p.id === qnmrPresetId);
    const req: QnmrComputeRequest = {
      standardName: preset?.name ?? "Custom Standard",
      stdMassMg: Number(stdMassMg),
      stdMw: Number(stdMw),
      stdPurityPct: Number(stdPurityPct),
      stdProtons: Number(stdProtons),
      stdIntegral: Number(stdIntegral),
      sampleMassMg: Number(sampleMassMg),
      sampleMw: Number(sampleMw),
      sampleProtons: Number(sampleProtons),
      sampleIntegral: Number(sampleIntegral),
    };
    if (!onComputeQnmr) {
      setQnmrResultDirty(false);
      return;
    }
    qnmrRunSeqRef.current += 1;
    const seq = qnmrRunSeqRef.current;
    try {
      const outcome = await onComputeQnmr(req);
      if (outcome !== false && seq === qnmrRunSeqRef.current) {
        setQnmrResultDirty(false);
      }
    } catch {
      // Keep qnmrResultDirty true when compute fails so stale results stay hidden.
    }
  };

  const displayedQnmrPct =
    (!qnmrResultDirty ? qnmrResult?.mean_purity_pct : undefined) ??
    localQnmrEstimate?.purityPct ??
    null;

  const commitContourLevelsDraft = (raw: string): void => {
    const parsed = Math.round(Number(raw));
    const clamped = Number.isFinite(parsed) ? Math.max(2, Math.min(32, parsed)) : effectiveContourLevels;
    setLocalContourLevels(clamped);
    setContourLevelsDraft(String(clamped));
    onChangeContourLevels?.(clamped);
  };

  const activePreset = QNMR_PRESETS.find((p) => p.id === qnmrPresetId) ?? QNMR_PRESETS[0]!;
  const impurityList = impurities ?? [];
  const crossPeakList = crossPeaks2D ?? [];
  const effectiveExtF2Id = selectedExternalF2Id !== undefined ? (selectedExternalF2Id ?? "") : localExtF2Id;
  const effectiveExtF1Id = selectedExternalF1Id !== undefined ? (selectedExternalF1Id ?? "") : localExtF1Id;
  const foldingWarningsList = f1FoldingWarnings ?? [];
  const nusActive = Boolean(nusInfo?.reconstructed ?? nusInfo?.enabled);
  const nusMethod = nusInfo?.method ?? nusInfo?.algorithm ?? "IST-S";

  const updateProc2D = (patch: Partial<Process2DParams>): void => {
    setLocalProc2D((prev) => ({ ...prev, ...patch }));
  };

  const in0AutoDefaultLabel = (() => {
    const halfDwell = Boolean(localProc2D.initialDelayHalfDwell);
    const autoPair = halfDwell ? "(-90°, +180°)" : "(0°, 0°)";
    const in0Us =
      localProc2D.in0Seconds != null && Number.isFinite(localProc2D.in0Seconds)
        ? ` · IN0 ${(localProc2D.in0Seconds * 1e6).toFixed(1)} µs`
        : "";
    if (!localProc2D.f1PhaseExplicit && Math.abs(localProc2D.f1Ph0Deg) < 1e-6 && Math.abs(localProc2D.f1Ph1Deg) < 1e-6) {
      return `IN0 auto-default active: F1 ${autoPair}${in0Us}`;
    }
    return `Explicit F1 phase (${localProc2D.f1Ph0Deg.toFixed(1)}°, ${localProc2D.f1Ph1Deg.toFixed(1)}°) · IN0 default ${autoPair}${in0Us}`;
  })();

  return (
    <aside
      className="inspector"
      aria-label={is2DMode ? "2D NMR inspector" : "1D NMR recipe stack inspector"}
    >
      <style>{SCOPED_STYLES}</style>

      {/* Input & Experiment Selection */}
      <FoldingSection id="input">
        <SectionTitle>
          {is2DMode
            ? `NMR Input${experiment2D ? ` (${experiment2D})` : ""}`
            : "NMR Input (Auto-Detect 1D & 2D)"}
        </SectionTitle>
        <button type="button" className="primary-btn wide" onClick={onPickBrukerFolder}>
          Open NMR Folder…
        </button>
        <button
          type="button"
          className="secondary-btn wide"
          onClick={onPickBrukerFiles ?? onPickBrukerFile}
          title="Auto-detect 1D & 2D spectra from ZIP archives, Bruker files, JCAMP-DX, Varian, JEOL, or CSV"
        >
          Open NMR ZIP / File…
        </button>
        {onOpenMultiVendorFile && !is2DMode && (
          <button
            type="button"
            className="secondary-btn wide"
            onClick={onOpenMultiVendorFile}
            title="Open JCAMP-DX (.jdx / .dx / .jcamp), Varian (.fid), JEOL (.jdf), Magritek, CSV/TSV, or Bruker spectrum"
          >
            Open JCAMP / Varian / CSV…
          </button>
        )}
        {!is2DMode && openOptions && onChangeOpenOptions && (
          <details className="spectra-open-options">
            <summary>
              When opening: <strong>{openOptions.useTopspin ? "TopSpin result" : "reprocess"}</strong>
            </summary>
            <div className="segmented-choice" role="radiogroup" aria-label="How to open Bruker spectra">
              {([[true, "TopSpin result"], [false, "Reprocess FID"]] as const).map(([useTopspin, label]) => (
                <button
                  key={label}
                  type="button"
                  role="radio"
                  aria-checked={openOptions.useTopspin === useTopspin}
                  className={`choice-btn ${openOptions.useTopspin === useTopspin ? "is-active" : ""}`}
                  onClick={() => {
                    if (openOptions.useTopspin !== useTopspin) {
                      onChangeOpenOptions({ ...openOptions, useTopspin });
                    }
                    if (Boolean(state.topspinShown) !== useTopspin) {
                      onShowTopspin?.(useTopspin);
                    }
                  }}
                >
                  {label}
                </button>
              ))}
            </div>
            <span className="bs-spec-label">Reprocessing includes</span>
            <label className="inspector-checkbox" title="A list of steps of your own, in place of the boxes">
              <input
                type="checkbox"
                checked={openOptions.sequence !== null}
                onChange={(e) =>
                  onChangeOpenOptions({
                    ...openOptions,
                    sequence: e.target.checked ? stepsFromBoxes(openOptions) : null,
                  })
                }
              />
              <span>My own list of steps</span>
            </label>
            {openOptions.sequence !== null ? (
              <OpenSteps
                steps={openOptions.sequence}
                onChange={(sequence) => onChangeOpenOptions({ ...openOptions, sequence })}
              />
            ) : (
              <>
                {OPEN_STEP_CHOICES.map(([key, label]) => (
                  <label key={key} className="inspector-checkbox">
                    <input
                      type="checkbox"
                      checked={openOptions[key]}
                      onChange={(e) => onChangeOpenOptions({ ...openOptions, [key]: e.target.checked })}
                    />
                    <span>{label}</span>
                  </label>
                ))}
                <label className="inspector-checkbox">
                  <span>Zero-fill</span>
                  <select
                    className="solvent-select"
                    aria-label="Zero-fill when opening"
                    value={openOptions.zeroFill}
                    onChange={(e) => onChangeOpenOptions({ ...openOptions, zeroFill: Number(e.target.value) })}
                  >
                    <option value={0}>Default</option>
                    <option value={1}>1x</option>
                    <option value={2}>2x</option>
                    <option value={4}>4x</option>
                  </select>
                </label>
              </>
            )}
            <p className="panel-hint">
              TopSpin result or Reprocess FID also switches the spectrum on screen. The steps apply to spectra
              opened from now on, or to this one with the button.
            </p>
            {onReprocess && (
              <button
                type="button"
                className="secondary-btn"
                title="Process the FID again with these settings. Phase and baseline points set by hand are dropped (undo brings them back)."
                onClick={onReprocess}
              >
                Apply to This Spectrum
              </button>
            )}
          </details>
        )}
        {!is2DMode && onOpenKineticsSeries && (
          <div className="inspector-row-actions" style={{ marginTop: 4 }}>
            <button
              type="button"
              className="secondary-btn"
              style={{ flex: 1, fontSize: 10.5, padding: "4px 6px" }}
              onClick={onOpenKineticsSeries}
              title="Stack 1D timepoint spectra and fit 1st-order reaction kinetics"
            >
              Series &amp; Kinetics…
            </button>
          </div>
        )}
        {studyCompounds && studyCompounds.length >= 2 && onCopySpectrumToCompound && (() => {
          const otherCompounds = studyCompounds.filter((c) => c.id !== activeCompoundId);
          if (otherCompounds.length === 0) return null;
          const selectedTarget =
            otherCompounds.some((c) => c.id === copyTargetCompoundId)
              ? copyTargetCompoundId
              : otherCompounds[0]!.id;
          return (
            <div className="bs-spec-field" style={{ marginTop: 6 }}>
              <span className="bs-spec-label">Copy Spectrum to Compound</span>
              <div style={{ display: "flex", gap: 4 }}>
                <select
                  className="solvent-select"
                  style={{ flex: 1, minWidth: 0 }}
                  aria-label="Target compound for spectrum copy"
                  value={selectedTarget}
                  onChange={(e) => setCopyTargetCompoundId(e.target.value)}
                >
                  {otherCompounds.map((c) => (
                    <option key={c.id} value={c.id}>
                      {c.label}
                    </option>
                  ))}
                </select>
                <button
                  type="button"
                  className="secondary-btn"
                  style={{ fontSize: 10.5, padding: "4px 8px", flexShrink: 0 }}
                  onClick={() => onCopySpectrumToCompound(selectedTarget)}
                >
                  Copy
                </button>
              </div>
            </div>
          );
        })()}
        <p className="panel-hint">
          {onOpenMultiVendorFile
            ? "Or drop a Bruker folder, .zip, .jdx/.dx, Varian .fid, .csv/.tsv, or 1r anywhere in the window."
            : "Or drop a folder, .zip, fid or 1r anywhere in the window."}
        </p>
        {experiments.length > 1 && (
          <div className="fixture-list" role="list" aria-label="Experiments found in this import">
            <div className="panel-subtitle">Experiments found ({experiments.length})</div>
            {experiments.map((exp) => {
              const active = state.loadedFolder === exp.path;
              return (
                <button
                  key={exp.path}
                  type="button"
                  role="listitem"
                  className={`fixture-btn ${active ? "is-active" : ""}`}
                  title={exp.path}
                  onClick={() => onSelectExperiment(exp)}
                >
                  {exp.label}
                </button>
              );
            })}
          </div>
        )}
        {devFixtures.length > 0 && (
          <label className="fixture-select-row">
            <span className="panel-subtitle">Built-in CC0 BMRB samples</span>
            <select
              className="solvent-select fixture-select"
              aria-label="Quick-load built-in BMRB sample"
              value=""
              onChange={(e) => {
                const path = e.target.value;
                if (!path) return;
                setFolderDraft(path);
                onLoadBrukerFolder(path);
              }}
            >
              <option value="">
                {devFixtures.find((fx) => fx.path === state.loadedFolder)?.label ?? "Choose a sample…"}
              </option>
              {devFixtures.map((fx) => (
                <option key={fx.id} value={fx.path}>
                  {fx.label}
                </option>
              ))}
            </select>
          </label>
        )}
        {!is2DMode && (
          <form
            className="smiles-form"
            onSubmit={(e) => {
              e.preventDefault();
              if (folderDraft.trim()) {
                onLoadBrukerFolder(folderDraft.trim());
              }
            }}
          >
            <input
              type="text"
              className="mono-input"
              value={folderDraft}
              onChange={(e) => setFolderDraft(e.target.value)}
              placeholder="/path/to/bruker/expno"
              aria-label="Bruker 1D FID folder path"
            />
            <button type="submit" className="primary-btn">
              Load 1D FID
            </button>
          </form>
        )}
      </FoldingSection>

      {/* Heteronuclei Strip */}
      <FoldingSection id="nucleus" aria-label="NMR nucleus and reference">
        <div className="bs-spec-row" style={{ marginBottom: 6 }}>
          <SectionTitle flush>
            Nucleus
          </SectionTitle>
          <span className="bs-spec-badge" title={`Primary IUPAC reference: ${activeNucleusMeta.refStandard}`}>
            {activeNucleusMeta.pretty} · {state.spectrometerMhz.toFixed(1)} MHz · {activeNucleusMeta.refStandard}
          </span>
        </div>
        <div className="bs-spec-pill-group" role="group" aria-label="Supported NMR nuclei">
          {SUPPORTED_NUCLEI.map((nuc) => {
            const active = activeNucleus === nuc.id;
            return (
              <button
                key={nuc.id}
                type="button"
                className={`bs-spec-nuc-pill ${active ? "is-active" : ""}`}
                disabled={!onSelectNucleus && !active}
                title={`${nuc.pretty} NMR (Ref: ${nuc.refStandard})`}
                aria-pressed={active}
                onClick={() => onSelectNucleus?.(nuc.id)}
              >
                {nuc.id}
              </button>
            );
          })}
        </div>
      </FoldingSection>

      {/* Acquisition Parameters (1D mode) */}
      {!is2DMode && (
        <FoldingSection id="acquisition" aria-label="Acquisition parameters">
          <SectionTitle>Acquisition Parameters</SectionTitle>
          <dl className="prop-grid">
            {acqMeta?.title && (
              <>
                <dt>Title</dt>
                <dd style={{ overflow: "hidden", textOverflow: "ellipsis", whiteSpace: "nowrap" }} title={acqMeta.title}>
                  {acqMeta.title}
                </dd>
              </>
            )}
            <dt>Pulse Program</dt>
            <dd className="mono">{acqMeta?.pulprog || state.pulprog || "—"}</dd>
            <dt>Solvent</dt>
            <dd className="mono">{state.solventName || "—"}</dd>
            <dt>Frequency</dt>
            <dd className="mono">{state.spectrometerMhz.toFixed(2)} MHz</dd>
            <dt>D1 / AQ</dt>
            <dd className="mono">
              {acqMeta?.d1_s != null ? `${acqMeta.d1_s.toFixed(2)} s` : "—"} /{" "}
              {acqMeta?.aq_s != null ? `${acqMeta.aq_s.toFixed(2)} s` : "—"}
            </dd>
            <dt>Scans (NS)</dt>
            <dd className="mono">{acqMeta?.ns != null ? String(acqMeta.ns) : "—"}</dd>
          </dl>
        </FoldingSection>
      )}

      {/* 2D Contour & Cross-Peaks Controls (when viewing a 2D spectrum) */}
      {is2DMode && (
        <FoldingSection id="contours" aria-label="2D contour and cross-peak controls">
          <div className="bs-spec-row" style={{ marginBottom: 6 }}>
            <SectionTitle flush>
              2D Contours{experiment2D ? ` · ${experiment2D}` : ""}
            </SectionTitle>
            <span className="bs-spec-badge">{crossPeakList.length} cross-peaks</span>
          </div>

          <div className="bs-spec-subcard">
            <div className="bs-spec-row">
              <span className="bs-spec-label">
                Threshold <strong className="mono">{effectiveContourThreshold.toFixed(2)}×</strong>
              </span>
              <div style={{ display: "inline-flex", gap: 4 }}>
                <button
                  type="button"
                  className="mini-link-btn mono"
                  title="Lower contour threshold (divide by 1.25)"
                  onClick={() => {
                    const next = Math.max(0.05, effectiveContourThreshold / 1.25);
                    setLocalContourThreshold(next);
                    onScaleContourThreshold?.(0.8);
                  }}
                >
                  ÷1.25
                </button>
                <button
                  type="button"
                  className="mini-link-btn mono"
                  title="Raise contour threshold (multiply by 1.25)"
                  onClick={() => {
                    const next = Math.min(100, effectiveContourThreshold * 1.25);
                    setLocalContourThreshold(next);
                    onScaleContourThreshold?.(1.25);
                  }}
                >
                  ×1.25
                </button>
              </div>
            </div>

            <div className="bs-spec-grid-2">
              <label className="bs-spec-field">
                <span className="bs-spec-label">Levels</span>
                <input
                  type="number"
                  min={2}
                  max={32}
                  step={1}
                  className="mono-input"
                  aria-label="2D contour level count"
                  value={contourLevelsDraft}
                  onChange={(e) => {
                    const nextRaw = e.target.value;
                    setContourLevelsDraft(nextRaw);
                    const parsed = Number(nextRaw);
                    if (nextRaw.trim() !== "" && Number.isInteger(parsed) && parsed >= 2 && parsed <= 32) {
                      setLocalContourLevels(parsed);
                      onChangeContourLevels?.(parsed);
                    }
                  }}
                  onBlur={() => commitContourLevelsDraft(contourLevelsDraft)}
                  onKeyDown={(e) => {
                    if (e.key === "Enter") {
                      e.preventDefault();
                      commitContourLevelsDraft(contourLevelsDraft);
                    }
                  }}
                />
              </label>

              <div className="bs-spec-field">
                <span className="bs-spec-label">Polarity</span>
                <div className="segmented-choice" role="radiogroup" aria-label="2D contour polarity">
                  {(
                    [
                      ["positive", "+"],
                      ["negative", "-"],
                      ["both", "±"],
                    ] as const
                  ).map(([mode, sym]) => (
                    <button
                      key={mode}
                      type="button"
                      role="radio"
                      aria-checked={effectiveContourPolarity === mode}
                      className={`choice-btn mono ${effectiveContourPolarity === mode ? "is-active" : ""}`}
                      onClick={() => {
                        setLocalContourPolarity(mode);
                        onChangeContourPolarity?.(mode);
                      }}
                    >
                      {sym}
                    </button>
                  ))}
                </div>
              </div>
            </div>

            {contourStyle && onChangeContourStyle && (
              <ContourColors style={contourStyle} dark={contourDark} onChange={onChangeContourStyle} />
            )}

            <div className="inspector-row-actions">
              <button
                type="button"
                className="secondary-btn"
                style={{ flex: 1 }}
                disabled={!onPick2DCrossPeaks}
                onClick={() => onPick2DCrossPeaks?.()}
              >
                Pick 2D Cross-Peaks
              </button>
              {onClearAll2DPeaks && (
                <button
                  type="button"
                  className="secondary-btn"
                  style={{ fontSize: 10.5, padding: "4px 8px" }}
                  disabled={crossPeakList.length === 0}
                  title="Clear all 2D cross-peak markers"
                  onClick={() => onClearAll2DPeaks()}
                >
                  Clear All
                </button>
              )}
              <button
                type="button"
                className="primary-btn"
                style={{ flex: 1 }}
                disabled={!onJoint1D2DAutoAssign}
                onClick={() => onJoint1D2DAutoAssign?.()}
              >
                Joint 1D+2D Auto-Assign
              </button>
            </div>

            {(onToggleShow2DMarkers || onToggleAutoPick2DOnOpen) && (
              <div className="bs-spec-grid-2" style={{ marginTop: 4 }}>
                {onToggleShow2DMarkers && (
                  <label className="inspector-checkbox" style={{ fontSize: 10.5 }} title="Toggle 2D cross-peak markers (Shift+M)">
                    <input
                      type="checkbox"
                      checked={show2DMarkers}
                      onChange={(e) => onToggleShow2DMarkers(e.target.checked)}
                    />
                    <span>Show markers (⇧M)</span>
                  </label>
                )}
                {onToggleAutoPick2DOnOpen && (
                  <label className="inspector-checkbox" style={{ fontSize: 10.5 }} title="Automatically pick 2D cross-peaks when opening a 2D spectrum">
                    <input
                      type="checkbox"
                      checked={autoPick2DOnOpen}
                      onChange={(e) => onToggleAutoPick2DOnOpen(e.target.checked)}
                    />
                    <span>Auto-pick on open</span>
                  </label>
                )}
              </div>
            )}
          </div>

          {crossPeakList.length > 0 && (
            <div className="bs-spec-xpeak-list" style={{ marginTop: 7 }} role="list" aria-label="2D cross-peaks">
              {crossPeakList.map((pk) => {
                const pos = pk.isPositive !== false;
                return (
                  <div
                    key={pk.id}
                    role="listitem"
                    className={`bs-spec-item-row ${onFocusCrossPeak2D ? "is-clickable" : ""}`}
                    onClick={() => onFocusCrossPeak2D?.(pk)}
                  >
                    <div style={{ display: "flex", alignItems: "center", gap: 5, minWidth: 0 }}>
                      <span className={`bs-spec-badge ${pos ? "is-pos" : "is-neg"}`}>
                        {pos ? "+" : "-"}
                      </span>
                      <span className="mono" style={{ overflow: "hidden", textOverflow: "ellipsis", whiteSpace: "nowrap" }}>
                        {pk.label ? `${pk.label} ` : ""}
                        ({pk.f2Ppm.toFixed(2)}, {pk.f1Ppm.toFixed(1)})
                      </span>
                    </div>
                    <div
                      style={{ display: "inline-flex", alignItems: "center", gap: 4, flexShrink: 0 }}
                      onClick={(e) => e.stopPropagation()}
                    >
                      {pk.assigned && <span className="bs-spec-badge is-high">Assigned</span>}
                      {onDeleteCrossPeak2D && (
                        <button
                          type="button"
                          className="compound-action danger"
                          aria-label={`Delete cross-peak ${pk.id}`}
                          onClick={() => onDeleteCrossPeak2D(pk.id)}
                        >
                          ×
                        </button>
                      )}
                    </div>
                  </div>
                );
              })}
            </div>
          )}
        </FoldingSection>
      )}

      {/* Stack & Overlay */}
      {onChangeStackMode && (
        <FoldingSection id="stack" aria-label="Spectrum stack and overlay">
          <div className="bs-spec-row" style={{ marginBottom: 6 }}>
            <SectionTitle flush>
              Stack &amp; Overlay
            </SectionTitle>
            {onToggleOverlayLock && (
              <label
                className="inspector-checkbox"
                style={{ fontSize: 10 }}
                title="Keep overlaid traces when loading or switching the primary 1D spectrum"
              >
                <input
                  type="checkbox"
                  checked={overlayLocked}
                  onChange={() => onToggleOverlayLock()}
                />
                <span>Keep overlays when switching</span>
              </label>
            )}
          </div>
          <div className="inspector-stack-bar-wrap">
            <SpectraStackBar
              traces={overlayItems ?? []}
              mode={stackMode ?? "single"}
              onModeChange={onChangeStackMode}
              onToggleTrace={onToggleOverlayVisible ?? (() => {})}
              onRemoveTrace={onRemoveOverlay ?? (() => {})}
              onAddTrace={onAddOverlaySpectrum ?? onOpenMultiVendorFile ?? onPickBrukerFile}
              stackSpacingPct={stackSpacingPct ?? localStackSpacing}
              onStackSpacingChange={onStackSpacingChange ?? setLocalStackSpacing}
              showPredicted={showPredictedShifts ?? false}
              onTogglePredicted={onTogglePredictedShifts ?? (() => {})}
              predictedCount={predictedShiftCount}
              predictedDisabled={!onTogglePredictedShifts}
              className="inspector-stack-bar"
            />
          </div>

          {onAddStudyTraceToOverlay && (
            <div className="bs-spec-field" style={{ marginTop: 8 }}>
              <span className="bs-spec-label">Overlay Open Study Spectrum</span>
              <select
                className="solvent-select"
                aria-label="Overlay open study 1D spectrum"
                value=""
                disabled={!study1DTraces || study1DTraces.length === 0}
                onChange={(e) => {
                  const tid = e.target.value;
                  if (tid) onAddStudyTraceToOverlay(tid);
                }}
              >
                <option value="">
                  {study1DTraces && study1DTraces.length > 0
                    ? `Pick from ${study1DTraces.length} open study 1D trace${study1DTraces.length === 1 ? "" : "s"}…`
                    : "No other study 1D spectra open yet"}
                </option>
                {(study1DTraces ?? []).map((tr) => {
                  const uniqueTraceKey = tr.id.includes("::")
                    ? tr.id
                    : `${tr.compound_id}::${tr.spectrum_id ?? tr.id}`;
                  const folderOrLabel = tr.folder_name || tr.label;
                  const titlePart = tr.title ? ` — ${tr.title}` : "";
                  return (
                    <option key={uniqueTraceKey} value={uniqueTraceKey}>
                      {tr.compound_label} · {folderOrLabel}
                      {titlePart} ({tr.nucleus} {tr.sf_mhz.toFixed(0)} MHz
                      {tr.is_active ? " · active" : ""})
                    </option>
                  );
                })}
              </select>
            </div>
          )}

          {overlayTransformItems && overlayTransformItems.length > 0 && onUpdateOverlayTransform && (
            <div style={{ display: "flex", flexDirection: "column", gap: 6, marginTop: 8 }}>
              {overlayTransformItems.map((tr) => (
                <div key={tr.id} className="bs-spec-subcard" style={{ padding: "6px 7px", gap: 5 }}>
                  <div className="bs-spec-row">
                    <span
                      style={{
                        display: "inline-flex",
                        alignItems: "center",
                        gap: 5,
                        fontSize: 10.5,
                        fontWeight: 600,
                        minWidth: 0,
                        overflow: "hidden",
                        textOverflow: "ellipsis",
                        whiteSpace: "nowrap",
                      }}
                      title={tr.label}
                    >
                      <span
                        style={{
                          width: 7,
                          height: 7,
                          borderRadius: 999,
                          background: tr.color,
                          flexShrink: 0,
                        }}
                      />
                      <span style={{ overflow: "hidden", textOverflow: "ellipsis" }}>{tr.label}</span>
                    </span>
                    <button
                      type="button"
                      className="mini-link-btn"
                      title="Reset shift and gain"
                      onClick={() => onUpdateOverlayTransform(tr.id, { ppmOffset: 0, scaleY: 1 })}
                    >
                      Reset
                    </button>
                  </div>
                  <div className="bs-spec-grid-2">
                    <label className="bs-spec-field">
                      <span className="bs-spec-label">Δppm shift</span>
                      <input
                        type="number"
                        step="0.01"
                        className="mono-input"
                        style={{ padding: "2px 5px", fontSize: 10.5 }}
                        aria-label={`Shift ${tr.label} in ppm`}
                        value={tr.ppmOffset}
                        onChange={(e) => {
                          const v = Number(e.target.value);
                          if (Number.isFinite(v)) {
                            onUpdateOverlayTransform(tr.id, { ppmOffset: v });
                          }
                        }}
                      />
                    </label>
                    <label className="bs-spec-field">
                      <span className="bs-spec-label">
                        <span>Gain ×</span>
                        <span className="mono">{tr.scaleY.toFixed(1)}×</span>
                      </span>
                      <input
                        type="range"
                        className="bs-spec-range"
                        min={0.1}
                        max={10}
                        step={0.1}
                        aria-label={`Vertical gain for ${tr.label}`}
                        value={Math.max(0.1, Math.min(10, tr.scaleY))}
                        onChange={(e) => {
                          const v = Number(e.target.value);
                          if (Number.isFinite(v)) {
                            onUpdateOverlayTransform(tr.id, { scaleY: v });
                          }
                        }}
                      />
                    </label>
                  </div>
                </div>
              ))}
            </div>
          )}
        </FoldingSection>
      )}

      {/* Processing & Apodization Controls (1D & Full 2D Processing + External Projections) */}
      <FoldingSection sectionRef={processingSectionRef} id={is2DMode ? "processing-2d" : "processing"} aria-label={is2DMode ? "2D processing and projections" : "Processing and apodization"}>
        <div className="bs-spec-row" style={{ marginBottom: 6 }}>
          <SectionTitle flush>
            {is2DMode ? "2D Processing & Projections" : "Processing & Apodization"}
          </SectionTitle>
          {is2DMode && nusActive && (
            <span
              className="bs-spec-badge is-pos"
              title={`Non-Uniform Sampling reconstructed via ${nusMethod}`}
            >
              NUS · {nusMethod}
              {nusInfo?.samplingPct != null ? ` ${nusInfo.samplingPct.toFixed(0)}%` : ""}
            </span>
          )}
        </div>

        {is2DMode ? (
          <div className="bs-spec-subcard">
            {/* NUS IST-S Reconstruction Status */}
            {nusActive && (
              <div className="bs-spec-nus-banner" role="status">
                <span>
                  <strong>{nusMethod}</strong> Compressed Sensing
                  {nusInfo?.sampledPoints != null && nusInfo?.fullF1Points != null
                    ? ` (${nusInfo.sampledPoints}/${nusInfo.fullF1Points} t1)`
                    : ""}
                </span>
                <span className="mono">
                  {nusInfo?.iterations != null ? `${nusInfo.iterations} it` : "Active"}
                  {nusInfo?.relativeResidual != null
                    ? ` · r=${nusInfo.relativeResidual.toExponential(1)}`
                    : ""}
                </span>
              </div>
            )}

            {/* F1 Folding / Aliasing Warning Banners */}
            {foldingWarningsList.length > 0 && (
              <div style={{ display: "flex", flexDirection: "column", gap: 4 }} role="alert">
                {foldingWarningsList.map((warn, idx) => (
                  <div key={idx} className="bs-spec-warning-banner">
                    <span aria-hidden="true">⚠</span>
                    <span>{warn}</span>
                  </div>
                ))}
              </div>
            )}

            {/* F2 Direct Dimension Apodization */}
            <div className="bs-spec-field">
              <span className="bs-spec-label">
                <span>F2 Apodization</span>
                <span className="mono">
                  {localProc2D.f2Apod === "none"
                    ? "Off"
                    : localProc2D.f2Apod === "em"
                      ? `LB ${localProc2D.f2ApodParam.toFixed(1)} Hz`
                      : `Shift ${localProc2D.f2ApodParam.toFixed(0)}°`}
                </span>
              </span>
              <div className="segmented-choice" role="radiogroup" aria-label="F2 apodization window">
                {APODIZATION_2D_KINDS.map((win) => (
                  <button
                    key={win.id}
                    type="button"
                    role="radio"
                    aria-checked={localProc2D.f2Apod === win.id}
                    className={`choice-btn mono ${localProc2D.f2Apod === win.id ? "is-active" : ""}`}
                    style={{ padding: "3px 4px", fontSize: 10 }}
                    onClick={() =>
                      updateProc2D({
                        f2Apod: win.id,
                        f2ApodParam: win.id === "em" ? 0.5 : win.id === "none" ? 0 : 90,
                      })
                    }
                  >
                    {win.label}
                  </button>
                ))}
              </div>
              {localProc2D.f2Apod !== "none" && (
                <input
                  type="range"
                  className="bs-spec-range"
                  aria-label="F2 apodization parameter"
                  min={localProc2D.f2Apod === "em" ? 0 : 0}
                  max={localProc2D.f2Apod === "em" ? 10 : 175}
                  step={localProc2D.f2Apod === "em" ? 0.1 : 5}
                  value={localProc2D.f2ApodParam}
                  onChange={(e) => updateProc2D({ f2ApodParam: Number(e.target.value) })}
                />
              )}
            </div>

            {/* F1 Indirect Dimension Apodization */}
            <div className="bs-spec-field">
              <span className="bs-spec-label">
                <span>F1 Apodization</span>
                <span className="mono">
                  {localProc2D.f1Apod === "none"
                    ? "Off"
                    : localProc2D.f1Apod === "em"
                      ? `LB ${localProc2D.f1ApodParam.toFixed(1)} Hz`
                      : `Shift ${localProc2D.f1ApodParam.toFixed(0)}°`}
                </span>
              </span>
              <div className="segmented-choice" role="radiogroup" aria-label="F1 apodization window">
                {APODIZATION_2D_KINDS.map((win) => (
                  <button
                    key={win.id}
                    type="button"
                    role="radio"
                    aria-checked={localProc2D.f1Apod === win.id}
                    className={`choice-btn mono ${localProc2D.f1Apod === win.id ? "is-active" : ""}`}
                    style={{ padding: "3px 4px", fontSize: 10 }}
                    onClick={() =>
                      updateProc2D({
                        f1Apod: win.id,
                        f1ApodParam: win.id === "em" ? 1.0 : win.id === "none" ? 0 : 90,
                      })
                    }
                  >
                    {win.label}
                  </button>
                ))}
              </div>
              {localProc2D.f1Apod !== "none" && (
                <input
                  type="range"
                  className="bs-spec-range"
                  aria-label="F1 apodization parameter"
                  min={0}
                  max={localProc2D.f1Apod === "em" ? 20 : 175}
                  step={localProc2D.f1Apod === "em" ? 0.2 : 5}
                  value={localProc2D.f1ApodParam}
                  onChange={(e) => updateProc2D({ f1ApodParam: Number(e.target.value) })}
                />
              )}
            </div>

            {/* F2 & F1 Phase Controls (PH0 / PH1) + IN0 Auto-Default Readout */}
            <div className="bs-spec-grid-2">
              <label className="bs-spec-field">
                <span className="bs-spec-label">F2 PH0 (°)</span>
                <input
                  type="number"
                  step="1"
                  min={-180}
                  max={180}
                  className="mono-input"
                  aria-label="F2 zero-order phase in degrees"
                  value={localProc2D.f2Ph0Deg}
                  onChange={(e) => {
                    const v = Number(e.target.value);
                    if (Number.isFinite(v)) updateProc2D({ f2Ph0Deg: v });
                  }}
                />
              </label>
              <label className="bs-spec-field">
                <span className="bs-spec-label">F2 PH1 (°)</span>
                <input
                  type="number"
                  step="1"
                  min={-360}
                  max={360}
                  className="mono-input"
                  aria-label="F2 first-order phase in degrees"
                  value={localProc2D.f2Ph1Deg}
                  onChange={(e) => {
                    const v = Number(e.target.value);
                    if (Number.isFinite(v)) updateProc2D({ f2Ph1Deg: v });
                  }}
                />
              </label>
              <label className="bs-spec-field">
                <span className="bs-spec-label">F1 PH0 (°)</span>
                <input
                  type="number"
                  step="1"
                  min={-180}
                  max={180}
                  className="mono-input"
                  aria-label="F1 zero-order phase in degrees"
                  value={localProc2D.f1Ph0Deg}
                  onChange={(e) => {
                    const v = Number(e.target.value);
                    if (Number.isFinite(v)) updateProc2D({ f1Ph0Deg: v, f1PhaseExplicit: true });
                  }}
                />
              </label>
              <label className="bs-spec-field">
                <span className="bs-spec-label">F1 PH1 (°)</span>
                <input
                  type="number"
                  step="1"
                  min={-360}
                  max={360}
                  className="mono-input"
                  aria-label="F1 first-order phase in degrees"
                  value={localProc2D.f1Ph1Deg}
                  onChange={(e) => {
                    const v = Number(e.target.value);
                    if (Number.isFinite(v)) updateProc2D({ f1Ph1Deg: v, f1PhaseExplicit: true });
                  }}
                />
              </label>
            </div>

            <div className="bs-spec-in0-readout" title="Automatic IN[0] initial delay phase policy">
              <div className="bs-spec-row">
                <span>{in0AutoDefaultLabel}</span>
                {localProc2D.f1PhaseExplicit && (
                  <button
                    type="button"
                    className="mini-link-btn"
                    onClick={() => updateProc2D({ f1Ph0Deg: 0, f1Ph1Deg: 0, f1PhaseExplicit: false })}
                  >
                    Auto IN0
                  </button>
                )}
              </div>
            </div>

            {/* 2D Toggles: Magnitude Mode, t1 Noise, Baseline F2/F1 */}
            <div className="bs-spec-grid-2">
              <label className="inspector-checkbox" style={{ fontSize: 10.5 }}>
                <input
                  type="checkbox"
                  checked={localProc2D.magnitudeMode}
                  onChange={(e) => updateProc2D({ magnitudeMode: e.target.checked })}
                />
                <span>Magnitude</span>
              </label>
              <label className="inspector-checkbox" style={{ fontSize: 10.5 }}>
                <input
                  type="checkbox"
                  checked={localProc2D.t1NoiseSubtract}
                  onChange={(e) => updateProc2D({ t1NoiseSubtract: e.target.checked })}
                />
                <span>t₁ Noise Sub</span>
              </label>
              <label className="inspector-checkbox" style={{ fontSize: 10.5 }}>
                <input
                  type="checkbox"
                  checked={localProc2D.baselineF2}
                  onChange={(e) => updateProc2D({ baselineF2: e.target.checked })}
                />
                <span>Baseline F2</span>
              </label>
              <label className="inspector-checkbox" style={{ fontSize: 10.5 }}>
                <input
                  type="checkbox"
                  checked={localProc2D.baselineF1}
                  onChange={(e) => updateProc2D({ baselineF1: e.target.checked })}
                />
                <span>Baseline F1</span>
              </label>
            </div>

            <button
              type="button"
              className="primary-btn wide"
              disabled={!onRun2DProcess || process2DBusy}
              onClick={() => void onRun2DProcess?.(localProc2D)}
            >
              {process2DBusy ? "Processing 2D Matrix…" : "Apply 2D Processing"}
            </button>

            {/* F1 Forward Linear Prediction (2D indirect dimension) */}
            {onApply2DLinearPrediction && (
              <div className="bs-spec-subcard" style={{ marginTop: 6, padding: "7px 8px", gap: 6 }}>
                <div className="bs-spec-row">
                  <span className="bs-spec-label" style={{ fontWeight: 600 }}>
                    F1 Forward Linear Prediction
                  </span>
                  <label className="inspector-checkbox" style={{ fontSize: 10.5 }}>
                    <input
                      type="checkbox"
                      checked={lp2DEnabled}
                      onChange={(e) => setLp2DEnabled(e.target.checked)}
                    />
                    <span>Enable F1 LP</span>
                  </label>
                </div>
                <div className="bs-spec-grid-2">
                  <label className="bs-spec-field">
                    <span className="bs-spec-label">Order</span>
                    <input
                      type="number"
                      min={4}
                      max={64}
                      step={1}
                      className="mono-input"
                      aria-label="2D F1 linear prediction order"
                      value={lp2DOrder}
                      disabled={!lp2DEnabled}
                      onChange={(e) => {
                        const v = Number(e.target.value);
                        if (Number.isFinite(v)) setLp2DOrder(Math.max(4, Math.min(64, Math.round(v))));
                      }}
                    />
                  </label>
                  <label className="bs-spec-field">
                    <span className="bs-spec-label">Extra F1 pts</span>
                    <input
                      type="number"
                      min={0}
                      max={1024}
                      step={8}
                      className="mono-input"
                      aria-label="2D F1 linear prediction extra points"
                      value={lp2DPoints}
                      disabled={!lp2DEnabled}
                      onChange={(e) => {
                        const v = Number(e.target.value);
                        if (Number.isFinite(v)) setLp2DPoints(Math.max(0, Math.min(1024, Math.round(v))));
                      }}
                    />
                  </label>
                </div>
                <button
                  type="button"
                  className="secondary-btn wide"
                  disabled={lp2DBusy}
                  onClick={() => {
                    setLp2DBusy(true);
                    void Promise.resolve(
                      onApply2DLinearPrediction(lp2DEnabled, lp2DOrder, lp2DPoints),
                    ).finally(() => setLp2DBusy(false));
                  }}
                >
                  {lp2DBusy ? "Applying F1 LP…" : "Apply F1 LP"}
                </button>
              </div>
            )}

            {/* Docked External High-Res 1D F2 / F1 Projection Selectors */}
            <div className="bs-spec-field" style={{ marginTop: 4 }}>
              <span className="bs-spec-label">Docked F2 (Top) 1D Trace</span>
              <select
                className="solvent-select"
                aria-label="Docked external F2 1D projection"
                value={effectiveExtF2Id}
                onChange={(e) => {
                  const val = e.target.value;
                  setLocalExtF2Id(val);
                  onSelectExternal1D?.("f2", val ? val : null);
                }}
              >
                <option value="">Internal 2D Skyline Projection</option>
                {(external1DOptions ?? []).map((opt) => (
                  <option key={opt.id} value={opt.id}>
                    Ext 1D · {opt.label}
                    {opt.isSigned ? " (signed)" : ""}
                  </option>
                ))}
              </select>
            </div>

            <div className="bs-spec-field">
              <span className="bs-spec-label">Docked F1 (Left) 1D Trace</span>
              <select
                className="solvent-select"
                aria-label="Docked external F1 1D projection"
                value={effectiveExtF1Id}
                onChange={(e) => {
                  const val = e.target.value;
                  setLocalExtF1Id(val);
                  onSelectExternal1D?.("f1", val ? val : null);
                }}
              >
                <option value="">Internal 2D Skyline Projection</option>
                {(external1DOptions ?? []).map((opt) => (
                  <option key={opt.id} value={opt.id}>
                    Ext 1D · {opt.label}
                    {opt.isSigned ? " (signed DEPT/CH₂)" : ""}
                  </option>
                ))}
              </select>
            </div>
          </div>
        ) : (
        <div className="bs-spec-subcard">
          <div className="bs-spec-field">
            <span className="bs-spec-label">Window Function</span>
            <div className="segmented-choice" role="radiogroup" aria-label="Apodization window">
              {APODIZATION_WINDOWS.map((win) => (
                <button
                  key={win}
                  type="button"
                  role="radio"
                  aria-checked={effectiveWindow === win}
                  className={`choice-btn mono ${effectiveWindow === win ? "is-active" : ""}`}
                  style={{ padding: "3px 4px", fontSize: 10 }}
                  onClick={() => emitProcessingPatch({ window: win })}
                >
                  {win}
                </button>
              ))}
            </div>
          </div>

          <div className="bs-spec-field">
            <div className="bs-spec-label">
              <span>LB (Hz)</span>
              <input
                type="number"
                step="0.1"
                min={-10}
                max={20}
                className="mono-input"
                aria-label="Line broadening in Hz"
                style={{ width: 64, padding: "2px 5px", textAlign: "right" }}
                value={Number.isFinite(state.lbHz) ? state.lbHz : 0.3}
                onChange={(e) => {
                  const v = Number(e.target.value);
                  if (Number.isFinite(v)) {
                    emitProcessingPatch({ lbHz: v });
                  }
                }}
              />
            </div>
            <input
              type="range"
              className="bs-spec-range"
              aria-label="Line broadening slider"
              min={effectiveWindow === "GM" ? -5 : 0}
              max={10}
              step={0.1}
              value={Math.max(-5, Math.min(10, Number.isFinite(state.lbHz) ? state.lbHz : 0.3))}
              onChange={(e) => {
                const v = Number(e.target.value);
                if (Number.isFinite(v)) {
                  emitProcessingPatch({ lbHz: v });
                }
              }}
            />
          </div>

          {effectiveWindow === "GM" && (
            <label className="bs-spec-field">
              <span className="bs-spec-label">
                <span>Gaussian Max (GB)</span>
                <span className="mono">{effectiveGb.toFixed(2)}</span>
              </span>
              <input
                type="range"
                className="bs-spec-range"
                aria-label="Gaussian broadening fraction"
                min={0.05}
                max={1.0}
                step={0.05}
                value={effectiveGb}
                onChange={(e) => emitProcessingPatch({ gb: Number(e.target.value) })}
              />
            </label>
          )}

          {(effectiveWindow === "SINE" || effectiveWindow === "QSINE") && (
            <label className="bs-spec-field">
              <span className="bs-spec-label">
                <span>Sine-Bell Shift (SSB)</span>
                <span className="mono">{effectiveSsb.toFixed(1)}</span>
              </span>
              <input
                type="range"
                className="bs-spec-range"
                aria-label="Sine-bell shift SSB"
                min={1}
                max={4}
                step={0.5}
                value={effectiveSsb}
                onChange={(e) => emitProcessingPatch({ ssb: Number(e.target.value) })}
              />
            </label>
          )}

          <div className="bs-spec-field">
            <span className="bs-spec-label">Zero-Fill</span>
            <div className="segmented-choice" role="radiogroup" aria-label="Zero-fill factor">
              {ZERO_FILL_FACTORS.map((zf) => (
                <button
                  key={zf}
                  type="button"
                  role="radio"
                  aria-checked={state.zfFactor === zf}
                  className={`choice-btn mono ${state.zfFactor === zf ? "is-active" : ""}`}
                  onClick={() => emitProcessingPatch({ zfFactor: zf })}
                >
                  {zf}x
                </button>
              ))}
            </div>
          </div>

          {/* 1D Linear Prediction (LP) collapsible subcard */}
          {onApply1DLinearPrediction && (
            <div className="bs-spec-subcard" style={{ padding: "6px 8px", gap: 6 }}>
              <button
                type="button"
                className="bs-spec-row"
                style={{
                  border: "none",
                  background: "transparent",
                  padding: 0,
                  width: "100%",
                  cursor: "pointer",
                  color: "inherit",
                  textAlign: "left",
                }}
                aria-expanded={lp1DOpen}
                onClick={() => setLp1DOpen((v) => !v)}
              >
                <span className="bs-spec-label" style={{ fontWeight: 600 }}>
                  Linear Prediction (LP)
                </span>
                <span className="mono" style={{ fontSize: 10, opacity: 0.8 }}>
                  {lp1DMode === "off" ? "Off" : lp1DMode} {lp1DOpen ? "▾" : "▸"}
                </span>
              </button>
              {lp1DOpen && (
                <>
                  <label className="bs-spec-field">
                    <span className="bs-spec-label">Mode</span>
                    <select
                      className="solvent-select"
                      aria-label="1D Linear Prediction mode"
                      value={lp1DMode}
                      onChange={(e) => {
                        const nextMode = e.target.value;
                        setLp1DMode(nextMode);
                        if ((nextMode === "forward" || nextMode === "both") && lp1DForwardPts === 0) {
                          setLp1DForwardPts(256);
                        }
                        if ((nextMode === "backward" || nextMode === "both") && lp1DBackwardPts === 0) {
                          setLp1DBackwardPts(3);
                        }
                      }}
                    >
                      <option value="off">Off</option>
                      <option value="forward">Forward (truncated FID)</option>
                      <option value="backward">Backward (first-point repair)</option>
                      <option value="both">Backward + Forward</option>
                    </select>
                  </label>
                  <div className="bs-spec-grid-2">
                    <label className="bs-spec-field">
                      <span className="bs-spec-label">Order (4–64)</span>
                      <input
                        type="number"
                        min={4}
                        max={64}
                        step={1}
                        className="mono-input"
                        aria-label="1D LP order"
                        value={lp1DOrder}
                        disabled={lp1DMode === "off"}
                        onChange={(e) => {
                          const v = Number(e.target.value);
                          if (Number.isFinite(v)) setLp1DOrder(Math.max(4, Math.min(64, Math.round(v))));
                        }}
                      />
                    </label>
                    <label className="bs-spec-field">
                      <span className="bs-spec-label">Forward pts</span>
                      <input
                        type="number"
                        min={0}
                        max={4096}
                        step={16}
                        className="mono-input"
                        aria-label="1D LP forward points"
                        value={lp1DForwardPts}
                        disabled={lp1DMode !== "forward" && lp1DMode !== "both"}
                        onChange={(e) => {
                          const v = Number(e.target.value);
                          if (Number.isFinite(v)) setLp1DForwardPts(Math.max(0, Math.min(4096, Math.round(v))));
                        }}
                      />
                    </label>
                  </div>
                  <label className="bs-spec-field">
                    <span className="bs-spec-label">Backward pts (0–64)</span>
                    <input
                      type="number"
                      min={0}
                      max={64}
                      step={1}
                      className="mono-input"
                      aria-label="1D LP backward points"
                      value={lp1DBackwardPts}
                      disabled={lp1DMode !== "backward" && lp1DMode !== "both"}
                      onChange={(e) => {
                        const v = Number(e.target.value);
                        if (Number.isFinite(v)) setLp1DBackwardPts(Math.max(0, Math.min(64, Math.round(v))));
                      }}
                    />
                  </label>
                  <button
                    type="button"
                    className="secondary-btn wide"
                    disabled={lp1DBusy}
                    onClick={() => {
                      setLp1DBusy(true);
                      void Promise.resolve(
                        onApply1DLinearPrediction(
                          lp1DMode,
                          lp1DOrder,
                          lp1DMode === "forward" || lp1DMode === "both" ? lp1DForwardPts : 0,
                          lp1DMode === "backward" || lp1DMode === "both" ? lp1DBackwardPts : 0,
                        ),
                      ).finally(() => setLp1DBusy(false));
                    }}
                  >
                    {lp1DBusy ? "Applying LP…" : "Apply LP"}
                  </button>
                </>
              )}
            </div>
          )}

          <div className="bs-spec-field">
            <span className="bs-spec-label">PH1 Pivot (ppm)</span>
            <div className="bs-spec-row">
              <input
                type="number"
                step="0.05"
                className="mono-input"
                aria-label="PH1 pivot ppm"
                style={{ width: 82, padding: "4px 6px" }}
                value={Number.isFinite(state.pivotPpm) ? Number(state.pivotPpm.toFixed(3)) : 0}
                onChange={(e) => {
                  const v = Number(e.target.value);
                  if (Number.isFinite(v)) {
                    emitProcessingPatch({ pivotPpm: v });
                  }
                }}
              />
              <button
                type="button"
                role="switch"
                aria-checked={effectivePivotPick}
                className={`bs-spec-toggle-btn ${effectivePivotPick ? "is-active" : ""}`}
                style={{ flex: 1 }}
                title="Click directly on the spectrum canvas to set the PH1 pivot"
                onClick={() => {
                  const next = !effectivePivotPick;
                  setLocalPivotPick(next);
                  onTogglePivotPickMode?.(next);
                }}
              >
                {effectivePivotPick ? "Picking Pivot…" : "Click Canvas to Set Pivot"}
              </button>
            </div>
          </div>

          <div className="bs-spec-field">
            <span className="bs-spec-label">Baseline Mode</span>
            <div className="segmented-choice" role="radiogroup" aria-label="Baseline correction mode">
              <button
                type="button"
                role="radio"
                aria-checked={effectiveBaselineMode === "auto"}
                className={`choice-btn ${effectiveBaselineMode === "auto" ? "is-active" : ""}`}
                onClick={() => emitProcessingPatch({ baselineMode: "auto" })}
              >
                Auto
              </button>
              <button
                type="button"
                role="radio"
                aria-checked={effectiveBaselineMode === "spline_knots"}
                className={`choice-btn ${effectiveBaselineMode === "spline_knots" ? "is-active" : ""}`}
                onClick={() => emitProcessingPatch({ baselineMode: "spline_knots" })}
              >
                Spline Knots
              </button>
            </div>
            {effectiveBaselineMode === "spline_knots" && baselineKnotsHidden && (
              <button
                type="button"
                className="secondary-btn"
                style={{ marginTop: 4, padding: "4px 6px", fontSize: 10.5 }}
                onClick={() => onHideBaselineKnots?.(false)}
              >
                Edit Knots ({effectiveSplineKnots.length})
              </button>
            )}
            {effectiveBaselineMode === "spline_knots" && !baselineKnotsHidden && (
              <div style={{ display: "flex", flexDirection: "column", gap: 5, marginTop: 4 }}>
                <div className="bs-spec-row">
                  <input
                    type="number"
                    step="0.05"
                    className="mono-input"
                    style={{ width: 80, padding: "3px 6px" }}
                    placeholder={state.pivotPpm.toFixed(2)}
                    aria-label="Baseline knot ppm"
                    value={knotDraftPpm}
                    onChange={(e) => setKnotDraftPpm(e.target.value)}
                  />
                  <button
                    type="button"
                    className="secondary-btn"
                    style={{ flex: 1, padding: "4px 6px", fontSize: 10.5 }}
                    onClick={() => {
                      const val = knotDraftPpm.trim() ? Number(knotDraftPpm) : state.pivotPpm;
                      if (!Number.isFinite(val)) return;
                      const nextKnots = [...effectiveSplineKnots, Number(val.toFixed(3))].sort(
                        (a, b) => b - a,
                      );
                      setLocalSplineKnots(nextKnots);
                      setKnotDraftPpm("");
                      if (onAddBaselineKnot) {
                        onAddBaselineKnot(val);
                      } else {
                        onUpdateProcessingParams?.({
                          baselineMode: "spline_knots",
                          splineKnotsPpm: nextKnots,
                        });
                      }
                    }}
                  >
                    + Add Knot
                  </button>
                  <button
                    type="button"
                    className="secondary-btn"
                    style={{ padding: "4px 6px", fontSize: 10.5 }}
                    disabled={effectiveSplineKnots.length === 0}
                    onClick={() => {
                      setLocalSplineKnots([]);
                      if (onClearBaselineKnots) {
                        onClearBaselineKnots();
                      } else {
                        onUpdateProcessingParams?.({
                          baselineMode: "spline_knots",
                          splineKnotsPpm: [],
                        });
                      }
                    }}
                  >
                    Clear
                  </button>
                </div>
                {effectiveSplineKnots.length > 0 && (
                  <div className="bs-spec-knot-chips">
                    {effectiveSplineKnots.map((k, idx) => (
                      <span key={`${k}-${idx}`} className="bs-spec-badge">
                        {k.toFixed(2)} ppm
                      </span>
                    ))}
                  </div>
                )}
                {onHideBaselineKnots && (
                  <button
                    type="button"
                    className="primary-btn"
                    style={{ padding: "4px 6px", fontSize: 10.5 }}
                    disabled={effectiveSplineKnots.length < 2}
                    title="Keep the baseline correction and hide its points"
                    onClick={() => onHideBaselineKnots(true)}
                  >
                    Done
                  </button>
                )}
              </div>
            )}
          </div>
        </div>
        )}
      </FoldingSection>

      {/* Peaks & Multiplets + Manual Peak/Multiplet Editing */}
      <FoldingSection id="peaks">
        <div className="bs-spec-row" style={{ marginBottom: 6 }}>
          <SectionTitle flush>
            Peaks &amp; Multiplets ({multiplets.length})
          </SectionTitle>
          <div style={{ display: "inline-flex", alignItems: "center", gap: 4 }}>
            {onPreviewExperimental && (
              <button
                type="button"
                className="mini-link-btn"
                title="Open editable Experimental NMR text preview (Shift+E)"
                onClick={onPreviewExperimental}
              >
                Exp. Text (⇧E)
              </button>
            )}
            <button
              type="button"
              role="switch"
              aria-checked={effectiveManualPeak}
              className={`bs-spec-toggle-btn ${effectiveManualPeak ? "is-active" : ""}`}
              style={{ padding: "2px 7px", fontSize: 10 }}
              title="Toggle manual peak add/delete mode on the spectrum canvas (K)"
              onClick={() => {
                const next = !effectiveManualPeak;
                setLocalManualPeakMode(next);
                onToggleManualPeakMode?.(next);
              }}
            >
              {effectiveManualPeak ? "Manual Peak: ON" : "Manual Peak"}
            </button>
          </div>
        </div>

        <div className="multiplet-action-row">
          {isProton && (
            <input
              type="number"
              min={1}
              step={1}
              className="mono-input tiny-h-input"
              value={expectedH}
              onChange={(e) => setExpectedH(e.target.value)}
              placeholder="Σ H"
              aria-label="Expected total proton count"
              title="Optional expected total H count for integral normalization"
            />
          )}
          <button
            type="button"
            className="primary-btn"
            style={{ flex: 1 }}
            onClick={() => {
              const n = isProton && expectedH.trim() ? Number(expectedH) : null;
              onAnalyzeMultiplets(n && Number.isFinite(n) && n > 0 ? n : null);
            }}
          >
            Auto-Pick Multiplets
          </button>
        </div>

        {multiplets.length > 0 && (
          <div className="inspector-row-actions" style={{ marginTop: 6 }}>
            <button
              type="button"
              className="secondary-btn"
              style={{ flex: 1, fontSize: 10.5, padding: "4px 6px" }}
              disabled={selectedMultipletIds.length < 2 || !onMergeMultiplets}
              title={
                selectedMultipletIds.length < 2
                  ? "Select 2 or more multiplets to merge"
                  : `Merge ${selectedMultipletIds.length} selected multiplets`
              }
              onClick={() => {
                if (selectedMultipletIds.length >= 2 && onMergeMultiplets) {
                  onMergeMultiplets(selectedMultipletIds);
                  setSelectedMultipletIds([]);
                }
              }}
            >
              Merge Selected ({selectedMultipletIds.length})
            </button>
            <button
              type="button"
              className="secondary-btn"
              style={{ flex: 1, fontSize: 10.5, padding: "4px 6px" }}
              disabled={selectedMultipletIds.length !== 1 || !onSplitMultiplet}
              title={
                selectedMultipletIds.length !== 1
                  ? "Select 1 multiplet to split at its midpoint"
                  : "Split selected multiplet"
              }
              onClick={() => {
                const targetId = selectedMultipletIds[0];
                if (!targetId || !onSplitMultiplet) return;
                const found = multiplets.find((item) => item.id === targetId);
                onSplitMultiplet(targetId, found?.ppm_center);
                setSelectedMultipletIds([]);
              }}
            >
              Split
            </button>
            {onDeleteMultiplets && (
              <button
                type="button"
                className="secondary-btn"
                style={{ flex: 1, fontSize: 10.5, padding: "4px 6px" }}
                disabled={multiplets.length === 0}
                title="Delete the checked signals, or all of them when none is checked. Manual peaks stay."
                onClick={() => {
                  onDeleteMultiplets(
                    selectedMultipletIds.length > 0 ? selectedMultipletIds : multiplets.map((m) => m.id),
                  );
                  setSelectedMultipletIds([]);
                }}
              >
                {selectedMultipletIds.length > 0 ? `Delete (${selectedMultipletIds.length})` : "Delete All"}
              </button>
            )}
          </div>
        )}

        {multiplets.length > 0 && (
          <div className="multiplet-list" role="list" aria-label="Detected multiplets">
            {multiplets.map((m) => {
              const displayLabel = multipletDisplayLabel(m);
              const normH = multipletNormalizedH(m);
              const canFocus = Boolean(onFocusMultipletRegion);
              const isSelected = selectedMultipletIds.includes(m.id);
              const isEditing = editingId === m.id;
              return (
                <div key={m.id} role="listitem">
                  <div
                    className="multiplet-row"
                    style={canFocus ? { cursor: "pointer" } : undefined}
                    title={canFocus ? "Click to zoom to multiplet" : undefined}
                    onClick={
                      canFocus
                        ? () => onFocusMultipletRegion?.(m.ppm_high, m.ppm_low)
                        : undefined
                    }
                  >
                    <div className="multiplet-head">
                    <div className="multiplet-main">
                      <input
                        type="checkbox"
                        checked={isSelected}
                        aria-label={`Select ${displayLabel}`}
                        onClick={(e) => e.stopPropagation()}
                        onChange={() => toggleMultipletSelected(m.id)}
                      />
                      <span className="mono multiplet-id">{displayLabel}</span>
                      <span className="mono">
                        δ{" "}
                        {(m.text || `${m.ppm_center.toFixed(2)} (${m.multiplicity})`)
                          .split(/\bJ(?= = )/)
                          .map((part, idx) => (
                            <React.Fragment key={idx}>
                              {idx > 0 && <i>J</i>}
                              {part}
                            </React.Fragment>
                          ))}
                      </span>
                    </div>
                    <div className="multiplet-values" onClick={(e) => e.stopPropagation()}>
                      {normH == null && calId !== m.id && onIntegrateMultiplet ? (
                          <button
                            type="button"
                            className="mini-link-btn"
                            title={`Integrate ${displayLabel}`}
                            onClick={() => onIntegrateMultiplet(m.id)}
                          >
                            ∫ Integrate
                          </button>
                        ) : (calId === m.id ? (
                          <form
                            className="multiplet-cal-inline"
                            onSubmit={(e) => {
                              e.preventDefault();
                              const v = Number(calVal);
                              if (Number.isFinite(v) && v > 0) onCalibrateIntegral(m.id, v);
                              setCalId(null);
                            }}
                          >
                            <input
                              autoFocus
                              type="number"
                              step="any"
                              min="0.01"
                              className="mono-input"
                              style={{ width: 48, padding: "2px 4px" }}
                              value={calVal}
                              onChange={(e) => setCalVal(e.target.value)}
                              onKeyDown={(e) => {
                                e.stopPropagation();
                                if (e.key === "Escape") setCalId(null);
                              }}
                            />
                            <button type="submit" className="mini-link-btn">
                              OK
                            </button>
                          </form>
                        ) : (
                          <button
                            type="button"
                            className="mini-link-btn mono"
                            title="Click to set this integral as the reference"
                            onClick={() => {
                              setCalId(m.id);
                              setCalVal(normH != null ? Math.abs(normH).toFixed(integralDecimals) : "1.0");
                            }}
                          >
                            {normH != null ? integralText(normH, integralDecimals) : "-"}
                          </button>
                        ))}
                      <button
                        type="button"
                        className="compound-action danger"
                        aria-label={`Delete ${displayLabel}`}
                        title="Delete multiplet"
                        onClick={() => onDeleteMultiplet(m.id)}
                      >
                        ×
                      </button>
                    </div>
                    </div>
                    <div className="multiplet-controls" onClick={(e) => e.stopPropagation()}>
                      {onClassifyMultipletFromPeaks && (() => {
                        const lo = Math.min(m.ppm_low, m.ppm_high);
                        const hi = Math.max(m.ppm_low, m.ppm_high);
                        const peaksInWindow = (manualPeaks ?? [])
                          .map((pk) => pk.ppm)
                          .filter((ppm) => ppm >= lo && ppm <= hi)
                          .sort((a, b) => b - a);
                        return (
                          <button
                            type="button"
                            className="mini-link-btn"
                            title={
                              peaksInWindow.length > 0
                                ? `Calculate multiplicity & J from ${peaksInWindow.length} manual peak${peaksInWindow.length === 1 ? "" : "s"} in ${lo.toFixed(2)}–${hi.toFixed(2)} ppm`
                                : `Pick manual peaks (K) inside ${lo.toFixed(2)}–${hi.toFixed(2)} ppm to calculate multiplicity & J`
                            }
                            aria-label={`Calculate J for ${displayLabel}`}
                            onClick={() => onClassifyMultipletFromPeaks(m.id, peaksInWindow)}
                          >
                            Calc J{peaksInWindow.length > 0 ? ` (${peaksInWindow.length})` : ""}
                          </button>
                        );
                      })()}
                      {onEditMultiplet && (
                        <button
                          type="button"
                          className="mini-link-btn"
                          title={`Edit ${displayLabel} multiplicity, J values, and label`}
                          aria-label={`Edit ${displayLabel}`}
                          onClick={() =>
                            isEditing ? setEditingId(null) : startEditingMultiplet(m)
                          }
                        >
                          {isEditing ? "Done" : "Edit"}
                        </button>
                      )}
                      {onPickFor && (
                        <button
                          type="button"
                          className={`mini-link-btn ${pickingFor === m.id ? "is-active" : ""}`}
                          aria-pressed={pickingFor === m.id}
                          title={`Then click the other peaks of ${displayLabel} on the spectrum, as many as there are. A peak that was a signal of its own leaves the list.`}
                          onClick={() => onPickFor(pickingFor === m.id ? null : m.id)}
                        >
                          {pickingFor === m.id ? "Done" : "Add peak"}
                        </button>
                      )}
                      {onSplitMultiplet && (
                        <button
                          type="button"
                          className="mini-link-btn"
                          title={`Split ${displayLabel} at δ ${m.ppm_center.toFixed(2)} ppm`}
                          aria-label={`Split ${displayLabel}`}
                          onClick={() => onSplitMultiplet(m.id, m.ppm_center)}
                        >
                          Split
                        </button>
                      )}
                    </div>
                  </div>
                  {isEditing && (
                    <form
                      className="bs-spec-multiplet-edit"
                      onSubmit={(e) => {
                        e.preventDefault();
                        commitMultipletEdit(m.id);
                      }}
                    >
                      <div className="bs-spec-grid-2">
                        <label className="bs-spec-field">
                          <span className="bs-spec-label">Label</span>
                          <input
                            type="text"
                            className="mono-input"
                            style={{ padding: "3px 5px" }}
                            value={editLabel}
                            onChange={(e) => setEditLabel(e.target.value)}
                            aria-label="Multiplet label"
                          />
                        </label>
                        <label className="bs-spec-field">
                          <span className="bs-spec-label">Multiplicity</span>
                          <input
                            type="text"
                            className="mono-input"
                            style={{ padding: "3px 5px" }}
                            value={editMult}
                            placeholder="dd, td, s, m"
                            onChange={(e) => setEditMult(e.target.value)}
                            aria-label="Multiplet multiplicity"
                          />
                        </label>
                      </div>
                      <label className="bs-spec-field">
                        <span className="bs-spec-label">J (Hz) comma-separated</span>
                        <input
                          type="text"
                          className="mono-input"
                          style={{ padding: "3px 5px" }}
                          value={editJText}
                          placeholder="7.8, 1.6"
                          onChange={(e) => setEditJText(e.target.value)}
                          aria-label="Multiplet J couplings in Hz"
                        />
                      </label>
                      <div className="inspector-row-actions">
                        <button type="submit" className="primary-btn" style={{ flex: 1, padding: "4px 6px", fontSize: 10.5 }}>
                          Save
                        </button>
                        <button
                          type="button"
                          className="secondary-btn"
                          style={{ padding: "4px 6px", fontSize: 10.5 }}
                          onClick={() => setEditingId(null)}
                        >
                          Cancel
                        </button>
                      </div>
                    </form>
                  )}
                </div>
              );
            })}
          </div>
        )}
      </FoldingSection>

      {/* Trace Impurities (Fulmer 2010) */}
      <FoldingSection id="impurities" aria-label="Trace impurities Fulmer">
        <button
          type="button"
          className="bs-spec-accordion-btn"
          aria-expanded={impuritiesOpen}
          onClick={() => setImpuritiesOpen((prev) => !prev)}
        >
          <span className="bs-spec-caret">{impuritiesOpen ? "▾" : "▸"}</span>
          <span className="panel-section-title">
            Trace Impurities (Fulmer){impurityList.length > 0 ? ` (${impurityList.length})` : ""}
          </span>
        </button>

        {impuritiesOpen && (
          <div className="bs-spec-subcard" style={{ marginTop: 7 }}>
            <div className="bs-spec-row">
              <button
                type="button"
                className="secondary-btn"
                style={{ flex: 1, fontSize: 10.5, padding: "4px 7px" }}
                disabled={!onDetectImpurities}
                onClick={() => onDetectImpurities?.()}
              >
                Scan {state.solventName || "Solvent"}
              </button>
              <button
                type="button"
                role="switch"
                aria-checked={effectiveShowBadges}
                className={`bs-spec-toggle-btn ${effectiveShowBadges ? "is-active" : ""}`}
                onClick={() => {
                  const next = !effectiveShowBadges;
                  setLocalShowImpurityBadges(next);
                  onToggleImpurityBadges?.(next);
                }}
              >
                {effectiveShowBadges ? "Badges: ON" : "Badges: OFF"}
              </button>
            </div>

            <label
              className="inspector-checkbox"
              title="Signals of the ticked impurities are left out of the integrals. A signal that also holds lines of your compound stays."
            >
              <input
                type="checkbox"
                checked={effectiveExcludeImpurities}
                onChange={(e) => {
                  setLocalExcludeImpurities(e.target.checked);
                  onToggleExcludeImpurities?.(e.target.checked);
                }}
              />
              <span>Leave ticked out of integration</span>
            </label>

            {impurityList.length === 0 ? (
              <p className="panel-hint" style={{ margin: 0 }}>
                No trace solvents or greases detected yet (EtOAc, DCM, H₂O, Silicone grease, THF, Et₂O, etc.).
              </p>
            ) : (
              <div className="bs-spec-impurity-list" role="list" aria-label="Detected trace impurities">
                {impurityList.map((imp) => {
                  const tone = confidenceTone(imp.confidence);
                  const shifts =
                    imp.shifts_ppm ??
                    imp.matched_peaks?.map((p) => p.observed_ppm) ??
                    [];
                  return (
                    <div key={`${imp.short_name}-${imp.compound}`} className="bs-spec-item-row" role="listitem">
                      <div style={{ display: "flex", flexDirection: "column", gap: 1, minWidth: 0 }}>
                        <div style={{ display: "flex", alignItems: "center", gap: 4 }}>
                          <strong style={{ fontSize: 11 }}>{imp.short_name}</strong>
                          <span className={`bs-spec-badge ${tone.cls}`}>
                            {tone.label} {Math.round(imp.confidence * 100)}%
                          </span>
                          {imp.multi_signal_confirmed && (
                            <span className="bs-spec-badge is-pos" title="Multi-signal Fulmer confirmation">
                              {imp.matched_signal_count}/{imp.expected_signal_count}
                            </span>
                          )}
                        </div>
                        {shifts.length > 0 && (
                          <span className="mono muted" style={{ fontSize: 9.5 }}>
                            δ {shifts.map((s) => s.toFixed(2)).join(", ")} ppm
                          </span>
                        )}
                      </div>
                      {onToggleImpurityPresent && (
                        <input
                          type="checkbox"
                          checked={imp.present === true}
                          aria-label={`${imp.short_name} is in the sample`}
                          title={imp.present ? "Not in the sample: take its label away" : "It is in the sample: label it"}
                          onChange={(e) => onToggleImpurityPresent(imp.short_name, e.target.checked)}
                        />
                      )}
                    </div>
                  );
                })}
              </div>
            )}
          </div>
        )}
      </FoldingSection>

      {/* Line-Shape Deconvolution (1D mode only) */}
      {!is2DMode && (
      <FoldingSection id="deconvolution" aria-label="Line-shape deconvolution">
        <button
          type="button"
          className="bs-spec-accordion-btn"
          aria-expanded={deconvOpen}
          onClick={() => setDeconvOpen((prev) => !prev)}
        >
          <span className="bs-spec-caret">{deconvOpen ? "▾" : "▸"}</span>
          <span className="panel-section-title">
            Line-Shape Deconvolution{deconvResult ? ` (${deconvResult.components.length})` : ""}
          </span>
        </button>

        {deconvOpen && (
          <div className="bs-spec-subcard" style={{ marginTop: 7 }}>
            <div className="segmented-choice" role="radiogroup" aria-label="Deconvolution line shape model">
              {DECONV_MODELS.map((m) => (
                <button
                  key={m.id}
                  type="button"
                  role="radio"
                  aria-checked={deconvModel === m.id}
                  className={`choice-btn ${deconvModel === m.id ? "is-active" : ""}`}
                  style={{ fontSize: 10, padding: "3px 4px" }}
                  disabled={deconvBusy}
                  onClick={() => {
                    if (deconvModel === m.id) return;
                    setDeconvModel(m.id);
                    if (deconvPicking) onPickDeconvRegion?.(m.id);
                    else if (deconvResult) onRefitDeconv?.(m.id);
                  }}
                >
                  {m.label}
                </button>
              ))}
            </div>

            <button
              type="button"
              className="primary-btn wide"
              disabled={!onRunDeconvolution || deconvBusy}
              onClick={() =>
                void onRunDeconvolution?.({
                  model: deconvModel,
                  ppmHigh: Math.max(state.ppmLeft, state.ppmRight),
                  ppmLow: Math.min(state.ppmLeft, state.ppmRight),
                })
              }
            >
              {deconvBusy ? "Fitting…" : "Deconvolve Visible Region"}
            </button>
            {onPickDeconvRegion && (
              <button
                type="button"
                className="secondary-btn wide"
                disabled={deconvBusy}
                aria-pressed={deconvPicking}
                title="Then drag over the signals on the spectrum, as for an integral"
                onClick={() => onPickDeconvRegion(deconvPicking ? null : deconvModel)}
              >
                {deconvPicking ? "Drag over the signals… (Esc)" : "Select Region"}
              </button>
            )}

            {deconvResult && (
              <>
                <div className="bs-spec-row">
                  <span className="mono" style={{ fontSize: 10.5 }}>
                    <strong>{deconvResult.components.length}</strong> peaks
                  </span>
                  <span className="mono" style={{ fontSize: 10.5 }}>
                    R² = <strong>{deconvResult.r_squared.toFixed(4)}</strong>
                  </span>
                  {deconvResult.converged !== undefined && (
                    <span className={`bs-spec-badge ${deconvResult.converged ? "is-high" : "is-med"}`}>
                      {deconvResult.converged ? "Converged" : "Max iter"}
                    </span>
                  )}
                </div>
                <div className="bs-spec-deconv-list" role="list" aria-label="Deconvolved components">
                  {deconvResult.components.map((c, idx) => (
                    <div key={`${c.center_ppm}-${idx}`} className="bs-spec-item-row" role="listitem">
                      <span className="mono">
                        #{idx + 1} δ {c.center_ppm.toFixed(3)}
                      </span>
                      <span className="mono muted" style={{ fontSize: 9.5 }}>
                        {c.fwhm_hz && c.fwhm_hz > 0
                          ? `${c.fwhm_hz.toFixed(1)} Hz`
                          : `${(c.fwhm_ppm * 1000).toFixed(1)} mppm`}
                      </span>
                      <span className="mono" title={`Analytical area: ${c.analytical_area.toPrecision(4)}`}>
                        {c.relative_area_pct.toFixed(1)}% ({c.analytical_area.toPrecision(3)})
                      </span>
                    </div>
                  ))}
                </div>
                {onSignalsFromFit && (
                  <>
                    <button
                      type="button"
                      className="secondary-btn wide"
                      title="Every peak of the fit becomes a signal with its own area, in place of what was picked in this region"
                      onClick={onSignalsFromFit}
                    >
                      Make signals from these peaks
                    </button>
                    <p className="panel-hint">
                      Then put each multiplet together with Add peak. Its integral is the sum of its peaks, also where
                      multiplets overlap; the dashed bracket only shows where it stands.
                    </p>
                  </>
                )}
              </>
            )}
          </div>
        )}
      </FoldingSection>
      )}

      {/* qNMR Purity Calculator Accordion (1D mode only) */}
      {!is2DMode && (
      <FoldingSection id="qnmr" aria-label="qNMR purity calculator">
        <button
          type="button"
          className="bs-spec-accordion-btn"
          aria-expanded={qnmrOpen}
          onClick={() => setQnmrOpen((prev) => !prev)}
        >
          <span className="bs-spec-caret">{qnmrOpen ? "▾" : "▸"}</span>
          <span className="panel-section-title">qNMR Purity</span>
        </button>

        {qnmrOpen && (
          <div className="bs-spec-subcard" style={{ marginTop: 7 }}>
            <label className="bs-spec-field">
              <span className="bs-spec-label">Internal Standard</span>
              <select
                className="solvent-select"
                aria-label="qNMR internal standard preset"
                value={qnmrPresetId}
                onChange={(e) => handleSelectQnmrPreset(e.target.value)}
              >
                {QNMR_PRESETS.map((p) => (
                  <option key={p.id} value={p.id}>
                    {p.name}
                  </option>
                ))}
              </select>
              <span className="muted" style={{ fontSize: 9.5 }}>
                {activePreset.hintPpm}
              </span>
            </label>

            <div className="bs-spec-grid-2">
              <label className="bs-spec-field">
                <span className="bs-spec-label">Std Mass (mg)</span>
                <input
                  type="number"
                  step="0.1"
                  min="0"
                  className="mono-input"
                  value={stdMassMg}
                  onChange={(e) => {
                    setStdMassMg(e.target.value);
                    markQnmrDirty();
                  }}
                />
              </label>
              <label className="bs-spec-field">
                <span className="bs-spec-label">Std MW (g/mol)</span>
                <input
                  type="number"
                  step="0.01"
                  min="0"
                  className="mono-input"
                  value={stdMw}
                  onChange={(e) => {
                    setStdMw(e.target.value);
                    markQnmrDirty();
                  }}
                />
              </label>
              <label className="bs-spec-field">
                <span className="bs-spec-label">Std Purity (%)</span>
                <input
                  type="number"
                  step="0.1"
                  min="0"
                  max="100"
                  className="mono-input"
                  value={stdPurityPct}
                  onChange={(e) => {
                    setStdPurityPct(e.target.value);
                    markQnmrDirty();
                  }}
                />
              </label>
              <label className="bs-spec-field">
                <span className="bs-spec-label">Std H / Area</span>
                <div style={{ display: "flex", gap: 4 }}>
                  <input
                    type="number"
                    step="1"
                    min="1"
                    className="mono-input"
                    aria-label="Standard protons"
                    value={stdProtons}
                    onChange={(e) => {
                      setStdProtons(e.target.value);
                      markQnmrDirty();
                    }}
                  />
                  <input
                    type="number"
                    step="0.01"
                    min="0"
                    className="mono-input"
                    aria-label="Standard integral"
                    value={stdIntegral}
                    onChange={(e) => {
                      setStdIntegral(e.target.value);
                      markQnmrDirty();
                    }}
                  />
                </div>
              </label>
              <label className="bs-spec-field">
                <span className="bs-spec-label">Sample Mass (mg)</span>
                <input
                  type="number"
                  step="0.1"
                  min="0"
                  className="mono-input"
                  value={sampleMassMg}
                  onChange={(e) => {
                    setSampleMassMg(e.target.value);
                    markQnmrDirty();
                  }}
                />
              </label>
              <label className="bs-spec-field">
                <span className="bs-spec-label">Sample MW</span>
                <input
                  type="number"
                  step="0.01"
                  min="0"
                  className="mono-input"
                  value={sampleMw}
                  onChange={(e) => {
                    setSampleMw(e.target.value);
                    markQnmrDirty();
                  }}
                />
              </label>
            </div>

            <div className="bs-spec-grid-2">
              <label className="bs-spec-field">
                <span className="bs-spec-label">Sample H</span>
                <input
                  type="number"
                  step="1"
                  min="1"
                  className="mono-input"
                  value={sampleProtons}
                  onChange={(e) => {
                    setSampleProtons(e.target.value);
                    markQnmrDirty();
                  }}
                />
              </label>
              <label className="bs-spec-field">
                <span className="bs-spec-label">Sample Integral</span>
                <input
                  type="number"
                  step="0.01"
                  min="0"
                  className="mono-input"
                  value={sampleIntegral}
                  onChange={(e) => {
                    setSampleIntegral(e.target.value);
                    markQnmrDirty();
                  }}
                />
              </label>
            </div>

            <div className="bs-spec-qnmr-readout" role="status">
              <span className="bs-spec-label">Purity (w/w)</span>
              <span className="bs-spec-qnmr-pct">
                {displayedQnmrPct !== null ? `${displayedQnmrPct.toFixed(2)}%` : "N/A"}
              </span>
            </div>

            {!qnmrResultDirty && qnmrResult?.rsd_pct != null && (
              <div className="bs-spec-row" style={{ fontSize: 10 }}>
                <span className="muted">RSD across signals</span>
                <span className="mono">{qnmrResult.rsd_pct.toFixed(2)}%</span>
              </div>
            )}

            {!qnmrResultDirty && qnmrResult?.warnings && qnmrResult.warnings.length > 0 && (
              <div style={{ display: "flex", flexDirection: "column", gap: 3 }}>
                {qnmrResult.warnings.map((w, i) => (
                  <span key={i} className="bs-spec-badge is-med" style={{ whiteSpace: "normal" }}>
                    {formatQnmrWarning(w)}
                  </span>
                ))}
              </div>
            )}

            {onComputeQnmr && (
              <button
                type="button"
                className="primary-btn wide"
                disabled={localQnmrEstimate === null}
                onClick={() => void handleRunQnmr()}
              >
                Compute qNMR Purity
              </button>
            )}
          </div>
        )}
      </FoldingSection>
      )}

      {/* Small-Molecule Chiral HPLC %ee & 3D PDA Spectral Homogeneity (1D/LC-MS mode only) */}
      {!is2DMode && (
      <FoldingSection id="chiral" aria-label="Chiral HPLC and 3D PDA homogeneity">
        <button
          type="button"
          className="bs-spec-accordion-btn"
          aria-expanded={chiralPdaOpen}
          onClick={() => setChiralPdaOpen((prev) => !prev)}
        >
          <span className="bs-spec-caret">{chiralPdaOpen ? "▾" : "▸"}</span>
          <span className="panel-section-title">
            Chiral HPLC %ee{pdaAvailable ? " & 3D PDA" : ""}
          </span>
        </button>

        {chiralPdaOpen && (
          <Suspense fallback={null}>
            <ChiralPdaPanel
              activeMzmlName={activeMzmlName}
              pdaAvailable={pdaAvailable}
              onChiralResult={onChiralCertifiedResult}
            />
          </Suspense>
        )}
      </FoldingSection>
      )}

      {/* Experimental & Figure Export */}
      <FoldingSection id={is2DMode ? "figure-2d" : "figure"}>
        <SectionTitle>
          {is2DMode ? "2D Figure Export" : "Experimental & Figure Export"}
        </SectionTitle>
        {!is2DMode && (
          <>
            <div className="segmented-choice" role="radiogroup" aria-label="Experimental journal style">
              {(
                [
                  ["acs", "ACS"],
                  ["nature", "Nature"],
                  ["rsc", "RSC"],
                ] as const
              ).map(([id, lbl]) => (
                <button
                  key={id}
                  type="button"
                  role="radio"
                  aria-checked={expStyle === id}
                  className={`choice-btn ${expStyle === id ? "is-active" : ""}`}
                  onClick={() => setExpStyle(id)}
                >
                  {lbl}
                </button>
              ))}
            </div>
            <div className="inspector-row-actions" style={{ marginTop: 6 }}>
              <button
                type="button"
                className="secondary-btn"
                style={{ flex: 1 }}
                onClick={() => onCopyExperimental(expStyle)}
              >
                Copy ({expStyle.toUpperCase()})
              </button>
              {onPreviewExperimental && (
                <button
                  type="button"
                  className="secondary-btn"
                  style={{ flex: 1 }}
                  title="Preview and edit experimental NMR text before copying (Shift+E)"
                  onClick={onPreviewExperimental}
                >
                  Preview &amp; Edit (⇧E)
                </button>
              )}
            </div>

            {onExportViewFigure && (
              <div className="inset-row" style={{ marginTop: 8 }}>
                <span className="panel-subtitle">Figure as on screen</span>
                <div className="figure-label-grid">
                  {FIGURE_LABEL_CHOICES.map(([key, label]) => (
                    <label key={key} className="inspector-checkbox">
                      <input
                        type="checkbox"
                        checked={figureLabels[key]}
                        onChange={(e) => setFigureLabel(key, e.target.checked)}
                      />
                      <span>{label}</span>
                    </label>
                  ))}
                </div>
                <div className="inspector-row-actions" style={{ marginTop: 6 }}>
                  {(["svg", "pdf", "png"] as const).map((format) => (
                    <button
                      key={format}
                      type="button"
                      className="secondary-btn"
                      style={{ flex: 1 }}
                      title="Same ppm range, height, colors and labels as on screen"
                      onClick={() => onExportViewFigure(format, figureLabels)}
                    >
                      {format.toUpperCase()}
                    </button>
                  ))}
                  {onCopyViewFigure && (
                    <button
                      type="button"
                      className="secondary-btn"
                      style={{ flex: 1 }}
                      title="Copies the figure as a PNG picture"
                      onClick={() => onCopyViewFigure(figureLabels)}
                    >
                      Copy PNG
                    </button>
                  )}
                </div>
                <CopyLookSettings />
              </div>
            )}
            {publication && (
              <div className="inset-row" style={{ marginTop: 10 }}>
                <span className="panel-subtitle">Figure of the range for a paper, ppm</span>
                <div className="inset-inputs">
                  {(["left", "right"] as const).map((side) => (
                    <React.Fragment key={side}>
                      {side === "right" && <span className="muted">–</span>}
                      <input
                        type="text"
                        inputMode="decimal"
                        className="mono-input"
                        value={publication.typed[side]}
                        placeholder={publication.usual ? String(Number(publication.usual[side].toFixed(2))) : ""}
                        title="For this spectrum alone. Empty: as set for its nucleus in Display, Range"
                        aria-label={side === "left" ? "Range for a paper, from ppm" : "Range for a paper, to ppm"}
                        onChange={(e) => publication.onType({ ...publication.typed, [side]: e.target.value })}
                        onKeyDown={(e) => e.key === "Enter" && publication.onShow()}
                      />
                    </React.Fragment>
                  ))}
                  <button
                    type="button"
                    className="secondary-btn"
                    title="Zooms the spectrum to this range (⇧F)"
                    onClick={publication.onShow}
                  >
                    Show
                  </button>
                </div>
                <div className="inspector-row-actions" style={{ marginTop: 6 }}>
                  {(["svg", "pdf", "png"] as const).map((format) => (
                    <button
                      key={format}
                      type="button"
                      className="secondary-btn"
                      style={{ flex: 1 }}
                      title="This range with the labels ticked above, whatever is on screen"
                      onClick={() => publication.onExport(format, figureLabels)}
                    >
                      {format.toUpperCase()}
                    </button>
                  ))}
                  <button
                    type="button"
                    className="secondary-btn"
                    style={{ flex: 1 }}
                    title="Copies this range as a PNG picture"
                    onClick={() => publication.onCopy(figureLabels)}
                  >
                    Copy PNG
                  </button>
                </div>
              </div>
            )}

            <div className="inset-row" style={{ marginTop: 8 }}>
              <span className="panel-subtitle">Full-range figure · zoom inset (optional ppm)</span>
              <div className="inset-inputs">
                <input
                  type="number"
                  step="0.1"
                  className="mono-input"
                  value={insetHigh}
                  onChange={(e) => setInsetHigh(e.target.value)}
                  placeholder="8.5"
                  aria-label="Inset high ppm"
                />
                <span className="muted">–</span>
                <input
                  type="number"
                  step="0.1"
                  className="mono-input"
                  value={insetLow}
                  onChange={(e) => setInsetLow(e.target.value)}
                  placeholder="6.8"
                  aria-label="Inset low ppm"
                />
              </div>
              <label className="inspector-checkbox">
                <input
                  type="checkbox"
                  checked={exportTransparent}
                  onChange={(e) => setExportTransparent(e.target.checked)}
                />
                <span>Transparent background</span>
              </label>
            </div>
          </>
        )}
        <div className="inspector-row-actions" style={{ marginTop: 6 }}>
          <button
            type="button"
            className="secondary-btn"
            style={{ flex: 1 }}
            onClick={() => {
              if (is2DMode && onExport2DFigure) {
                onExport2DFigure("svg");
              } else {
                onExportFigure({
                  format: "svg",
                  path: null,
                  transparentBg: exportTransparent,
                  ...parsedInset(),
                });
              }
            }}
          >
            {is2DMode ? "Export 2D SVG" : "Export SVG"}
          </button>
          <button
            type="button"
            className="secondary-btn"
            style={{ flex: 1 }}
            onClick={() => {
              if (is2DMode && onExport2DFigure) {
                onExport2DFigure("pdf");
              } else {
                onExportFigure({
                  format: "pdf",
                  path: null,
                  transparentBg: exportTransparent,
                  ...parsedInset(),
                });
              }
            }}
          >
            {is2DMode ? "Export 2D PDF" : "Export PDF"}
          </button>
        </div>
      </FoldingSection>

      {/* Non-Destructive Recipe Stack (1D mode only) */}
      {!is2DMode && (
      <FoldingSection id="recipe">
        <SectionTitle>Non-Destructive Recipe Stack</SectionTitle>
        <ol className="recipe-stack">
          <li className="recipe-step">
            <div className="recipe-step-head">
              <strong title="Always on: without it a Bruker FID gives no readable spectrum.">1. Digital Filter</strong>
              <span className="recipe-tag">DIGMOD={state.digmod} · always on</span>
            </div>
            <div className="recipe-step-detail">
              {state.baseoptAlreadyShifted
                ? "baseopt guard: FID already shifted (0 double-shift)"
                : "Mode A convdta + baseopt impulse guard"}
            </div>
          </li>

          <li className="recipe-step">
            <div className="recipe-step-head">
              {stepToggle("apodization", "2. Apodization & ZF", stepsOn.apodization)}
              <button
                type="button"
                className="mini-link-btn"
                title="Window function, line broadening and zero-fill"
                onClick={() => {
                  setSectionFolded("processing", false);
                  processingSectionRef.current?.scrollIntoView({ block: "start", behavior: "smooth" });
                }}
              >
                Edit
              </button>
            </div>
            <div className="recipe-step-detail">
              {stepsOn.apodization ? `${effectiveWindow} ${state.lbHz.toFixed(2)} Hz` : "No window function"} ·{" "}
              {state.zfFactor}× ZF
            </div>
          </li>

          <li className="recipe-step">
            <div className="recipe-step-head">
              {stepToggle("phase", "3. Phase Correction", stepsOn.phase)}
              <span className="recipe-step-actions">
                <button type="button" className="mini-link-btn" title="Automatic phase (⇧P)" onClick={onAutoPhase}>
                  Auto
                </button>
                <button
                  type="button"
                  className="mini-link-btn"
                  title="Phase by hand (P)"
                  onClick={() => openStepTool({ activeHud: "phase" })}
                >
                  Edit
                </button>
              </span>
            </div>
            <div className="recipe-step-detail mono">
              {stepsOn.phase
                ? `${state.autoPhaseMethod} · PH0 ${state.ph0Deg.toFixed(1)}° · PH1 ${state.ph1Deg.toFixed(1)}° · piv ${state.pivotPpm.toFixed(2)}`
                : "Off: PH0 0°, PH1 0°"}
            </div>
          </li>

          <li className="recipe-step">
            <div className="recipe-step-head">
              {stepToggle("baseline", "4. Baseline", stepsOn.baseline)}
              <button
                type="button"
                className="mini-link-btn"
                title="Baseline settings (B)"
                onClick={() => openStepTool({ activeHud: "baseline" })}
              >
                Edit
              </button>
            </div>
            <div className="recipe-step-detail mono">
              {!stepsOn.baseline
                ? "Off: baseline as measured"
                : effectiveBaselineMode === "spline_knots"
                  ? `Spline knots (${effectiveSplineKnots.length} anchors)`
                  : `arPLS · λ = 10^${state.arplsLog10Lambda.toFixed(1)}`}
            </div>
          </li>

          <li className="recipe-step">
            <div className="recipe-step-head">
              {stepToggle("reference", "5. Solvent Reference", stepsOn.reference)}
              <span className="recipe-step-actions">
                <button
                  type="button"
                  className="mini-link-btn"
                  title="Find the solvent signal (L)"
                  onClick={onSolventLockRef}
                >
                  Auto
                </button>
                <button
                  type="button"
                  className="mini-link-btn"
                  title="Click a signal and type its shift (R)"
                  onClick={() => openStepTool({ manualRefActive: true })}
                >
                  Edit
                </button>
              </span>
            </div>
            <div className="recipe-step-detail mono">
              {state.solventRefMatched && state.solventRefPpm != null
                ? `${state.solventName} signal set to ${state.solventRefPpm.toFixed(2)} ppm`
                : `${state.solventName} · axis as measured`}
              {state.solventRefMatched && state.solventRefDeltaPpm != null &&
                ` · axis moved ${signedPpm(state.solventRefDeltaPpm)}`}
              {Math.abs(state.manualShiftDeltaPpm) > 1e-4 && ` · by hand ${signedPpm(state.manualShiftDeltaPpm)}`}
            </div>
          </li>
        </ol>
      </FoldingSection>
      )}

      {/* Tier-2 Binary Stream */}
      <FoldingSection id="stream">
        <SectionTitle>Tier-2 Binary Stream</SectionTitle>
        <dl className="prop-grid">
          <dt>Wire Format</dt>
          <dd className="mono">{is2DMode ? "NMR2 (2D contours)" : "NMR1 (raw ArrayBuffer)"}</dd>
          {!is2DMode && (
            <>
              <dt>Window</dt>
              <dd className="mono">
                {state.ppmLeft.toFixed(2)} → {state.ppmRight.toFixed(2)} ppm
              </dd>
            </>
          )}
          <dt>Frame Size</dt>
          <dd className="mono">{(spectraBytes / 1024).toFixed(1)} KB</dd>
          <dt>Rust Frame Time</dt>
          <dd className="mono">{rustIpcMs.toFixed(2)} ms</dd>
          {state.rawSha256 && (
            <>
              <dt>FID SHA-256</dt>
              <dd className="mono">{state.rawSha256.slice(0, 12)}…</dd>
            </>
          )}
        </dl>
      </FoldingSection>

      <BlocksEnd />
    </aside>
  );
});

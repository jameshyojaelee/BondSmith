import { StudyFiles } from "./components/StudyFiles";
import { movedBefore, useSidebarDropHandlers, type DragItem, type DropPlace } from "./sidebarDrag";
import { describeOpenStep } from "./openSteps";
import { TOGGLE_DESCRIPTION } from "./canvas/spectraEvents";
import { PAPER_RANGES_CHANGED, publicationRange, withTyped, type PpmRange, type TypedRange } from "./canvas/publicationRange";
import { CopyLookBar } from "./components/CopyLookSettings";
import { contourPair, readContourStyle, saveContourStyle, type ContourStyle } from "./contourStyle";
import React, { Suspense, lazy, useCallback, useEffect, useMemo, useRef, useState } from "react";
import { listen } from "@tauri-apps/api/event";
import { getCurrentWebview } from "@tauri-apps/api/webview";
import { getCurrentWindow } from "@tauri-apps/api/window";
import {
  DrawCanvas,
  EMPTY_DRAW_SELECTION,
  fromSchemeSelection,
  selectionCount,
  toSchemeSelection,
  type CorrelationArc,
  type CorrelationArcKind,
  type DrawCanvasHandle,
  type DrawSelection,
  type DrawToolId,
} from "./canvas/DrawCanvas";
import type {
  RenderViewFigure,
  SpectraDeconvOverlay,
  SpectraImpurityMarker,
  SpectraState,
  ViewFigureFormat,
  ZoomInsetBox,
} from "./canvas/SpectraCanvas";
import { MAX_Y_SCALE } from "./canvas/heightScale";
import type {
  CrossPeak2DItem,
  CrossPeakReach,
  Nmr2DExperiment,
  Projection1DTrack,
  Spectra2DView,
} from "./canvas/Spectra2DCanvas";
import type { Contour2DFrame } from "./ipc/wire";
import type {
  InjectedAiMessage,
  PendingAiPrompt,
} from "./components/AiAssistantDrawer";
import { buildStructureReviewPrompt } from "./components/aiPrompts";
import type {
  BatchNmrImportReceipt,
  BatchNmrImportRequest,
  BatchNmrSampleGroup,
  BatchStudyCompoundOption,
} from "./components/BatchNmrModal";
import type {
  Atom3DDto,
  BoltzmannNoeDistanceDto,
  Bond3DDto,
  ConformerEnsembleDto as ModalConformerEnsembleDto,
  ConformerEnsembleItemDto,
} from "./components/Conformer3DModal";
import { DrawInspector } from "./components/DrawInspector";
import {
  DrawToolRail,
  ToolOptionsBar,
  type ExtendedChemistryTool,
} from "./components/DrawToolRail";
import type { LatexExportKind } from "./components/ExportOptionsModal";
import type { HelmBuilderInsertPayload } from "./components/HelmBuilderModal";
import { MobileHostBar, type MobileShareFormat } from "./components/MobileHostBar";
import type { QuickInsertSelection } from "./components/QuickInsertModal";
import type {
  ApodizationWindowKind,
  BaselineMode,
  ContourPolarityMode,
  DeconvRequest,
  DeconvResultDto as InspectorDeconvResultDto,
  External1DProjectionOption,
  MultipletEditPatch,
  NmrNucleusId,
  OverlayTraceTransformItem,
  Process2DParams,
  ProcessingParamsPatch,
  RecipeStep,
  QnmrComputeRequest,
  QnmrResultDto as InspectorQnmrResultDto,
  SpectraAcqMeta,
  TraceImpurityDto,
  ViewFigureLabels,
} from "./components/SpectraInspector";
import type { SpectraOverlayItem } from "./components/SpectraStackBar";
import { StatusBar } from "./components/StatusBar";
import {
  DEFAULT_PANE_LAYOUT,
  ResizeHandle,
  readPaneLayoutPrefs,
  writePaneLayoutPrefs,
  type PaneLayoutPrefs,
} from "./components/ResizeHandle";
import {
  StudyTree,
  type CompoundSpectrumBadge,
  type SampleStructure,
  type SpectrumMove,
} from "./components/StudyTree";
import type {
  SiCompoundEntry,
  SupportingInfoCompileRequest,
  SupportingInfoReceipt,
} from "./components/SupportingInfoModal";
import { TitleBar, type AppMode } from "./components/TitleBar";
import type { TlcPlateResult } from "./components/TlcPlateModal";
import type { OpenLookupInitialContext } from "./components/OpenLookupDrawer";

const CONTOUR_THRESHOLD_STEP = 1.25;

const HOME_STARTUP_STORAGE_KEY = "bondsmith:show-home-on-startup:v1";
function readShowHomeOnStartup(): boolean {
  if (typeof window === "undefined") return true;
  try {
    const raw = window.localStorage.getItem(HOME_STARTUP_STORAGE_KEY);
    return raw !== "false" && raw !== "0";
  } catch {
    return true;
  }
}
function writeShowHomeOnStartup(show: boolean): void {
  if (typeof window === "undefined") return;
  try {
    window.localStorage.setItem(HOME_STARTUP_STORAGE_KEY, show ? "true" : "false");
  } catch {
    // Ignore storage quota / private browsing restrictions.
  }
}

const AUTO_CHECK_UPDATES_KEY = "bondsmith:autoCheckUpdates";
const LAST_UPDATE_CHECK_AT_KEY = "bondsmith:lastUpdateCheckAt";
const UPDATE_CHECK_INTERVAL_MS = 24 * 60 * 60 * 1000;
function readAutoCheckUpdates(): boolean {
  try {
    return window.localStorage.getItem(AUTO_CHECK_UPDATES_KEY) !== "false";
  } catch {
    return true;
  }
}
function shouldRunDailyAutoUpdateCheck(nowMs: number = Date.now()): boolean {
  try {
    const raw = window.localStorage.getItem(LAST_UPDATE_CHECK_AT_KEY);
    if (!raw) return true;
    const prev = Number(raw);
    if (!Number.isFinite(prev) || prev <= 0) return true;
    return nowMs - prev >= UPDATE_CHECK_INTERVAL_MS;
  } catch {
    return true;
  }
}
function recordAutoUpdateCheck(nowMs: number = Date.now()): void {
  try {
    window.localStorage.setItem(LAST_UPDATE_CHECK_AT_KEY, String(nowMs));
  } catch {
    // Ignore storage errors
  }
}

// Lazy-loaded heavy workspaces & secondary modals (keeps initial entry JS+CSS gzip well below budget)
const SpectraCanvas = lazy(() =>
  import("./canvas/SpectraCanvas").then((m) => ({ default: m.SpectraCanvas })),
);
const Spectra2DCanvas = lazy(() =>
  import("./canvas/Spectra2DCanvas").then((m) => ({ default: m.Spectra2DCanvas })),
);
const SpectraInspector = lazy(() =>
  import("./components/SpectraInspector").then((m) => ({ default: m.SpectraInspector })),
);
const AssignWorkbench = lazy(() =>
  import("./components/AssignWorkbench").then((m) => ({ default: m.AssignWorkbench })),
);
const CommandPalette = lazy(() =>
  import("./components/CommandPalette").then((m) => ({ default: m.CommandPalette })),
);
const UpdateModal = lazy(() =>
  import("./components/UpdateModal").then((m) => ({ default: m.UpdateModal })),
);
const HomeView = lazy(() =>
  import("./components/HomeView").then((m) => ({ default: m.HomeView })),
);
const AdductomicsModal = lazy(() =>
  import("./components/AdductomicsModal").then((m) => ({ default: m.AdductomicsModal })),
);
const AiAssistantDrawer = lazy(() =>
  import("./components/AiAssistantDrawer").then((m) => ({ default: m.AiAssistantDrawer })),
);
const OpenLookupDrawer = lazy(() =>
  import("./components/OpenLookupDrawer").then((m) => ({ default: m.OpenLookupDrawer })),
);
const BatchNmrModal = lazy(() =>
  import("./components/BatchNmrModal").then((m) => ({ default: m.BatchNmrModal })),
);
const CaseVerificationModal = lazy(() =>
  import("./components/CaseVerificationModal").then((m) => ({ default: m.CaseVerificationModal })),
);
const Conformer3DModal = lazy(() =>
  import("./components/Conformer3DModal").then((m) => ({ default: m.Conformer3DModal })),
);
const DftGiaoModal = lazy(() =>
  import("./components/DftGiaoModal").then((m) => ({ default: m.DftGiaoModal })),
);
const ExamplesGalleryModal = lazy(() =>
  import("./components/ExamplesGalleryModal").then((m) => ({ default: m.ExamplesGalleryModal })),
);
const ExportOptionsModal = lazy(() =>
  import("./components/ExportOptionsModal").then((m) => ({ default: m.ExportOptionsModal })),
);
const GuideBookModal = lazy(() =>
  import("./components/GuideBookModal").then((m) => ({ default: m.GuideBookModal })),
);
const HelmBuilderModal = lazy(() =>
  import("./components/HelmBuilderModal").then((m) => ({ default: m.HelmBuilderModal })),
);
const QuickInsertModal = lazy(() =>
  import("./components/QuickInsertModal").then((m) => ({ default: m.QuickInsertModal })),
);
const SupportingInfoModal = lazy(() =>
  import("./components/SupportingInfoModal").then((m) => ({ default: m.SupportingInfoModal })),
);
const TlcPlateModal = lazy(() =>
  import("./components/TlcPlateModal").then((m) => ({ default: m.TlcPlateModal })),
);
const ExperimentalPreviewModal = lazy(() =>
  import("./components/ExperimentalPreviewModal").then((m) => ({ default: m.ExperimentalPreviewModal })),
);
const KineticsSeriesModal = lazy(() =>
  import("./components/KineticsSeriesModal").then((m) => ({ default: m.KineticsSeriesModal })),
);
const NmrExperimentPickerModal = lazy(() =>
  import("./components/NmrExperimentPickerModal").then((m) => ({
    default: m.NmrExperimentPickerModal,
  })),
);
const SpectraNavigator = lazy(() =>
  import("./components/SpectraNavigator").then((m) => ({
    default: m.SpectraNavigator,
  })),
);

const LAB_EXAMPLE_TITLES: Readonly<Record<LabExampleId, string>> = {
  suzuki_scheme: "Suzuki–Miyaura Cross-Coupling Scheme",
  paclitaxel_plate: "Paclitaxel ACS 14.4 pt Publication Plate",
  phenylacetaldehyde_nmr: "Phenylacetaldehyde ¹H + DEPT-135 Experimental NMR",
  ibuprofen_stereo: "(S)-Ibuprofen Stereocenter & Live Structure Check",
};
import { Toasts, type ToastItem, type ToastKind } from "./components/Toasts";
import {
  dispatchKeyEvent,
  isEditableElement,
  saveHoverKeysPreference,
} from "./data/keymaps";
import type { StyleSheetId } from "./data/styles";
import {
  addManualPeak,
  aiUpdateSelection,
  aiVerifyStructure25Gates,
  appCheckUpdate,
  appConsumePendingOpenPaths,
  applyDrawAction,
  applyDrawEdit,
  assignCreateLink,
  assignDeleteLink,
  assignListLinks,
  autoAssign2D,
  autoAssignNmr,
  batchProcessNmrFolder,
  buildHelmBiopolymer,
  checkAutosaveRecovery,
  checkMechanismStep,
  compileSiPdf,
  computeMedchemDescriptors,
  computeQnmrPurity,
  computeReactionStoichiometry,
  copyChemicalText,
  copyToClipboard,
  decodeNmr2Buffer,
  deconvolveNmrRegion,
  deleteCompound,
  deleteManualPeak,
  detectNmrImpurities,
  excludeImpurities,
  type ExcludedSignal,
  discardAutosaveRecovery,
  documentIsDirty,
  drawApplyLintFix,
  drawImportFile,
  drawInsertSmiles,
  drawSmartPaste,
  duplicateCompound,
  editMultiplet,
  execSpectroscopyCli,
  export2DFigure,
  exportChemicalFormatDialog,
  exportChemicalPayloadBytes,
  exportChemfig,
  exportConformerXyz,
  exportNmreData,
  exportOpenInFigsmith,
  exportOverleafCompoundsSty,
  exportSiDocx,
  exportStructureDialog,
  exportStructureWithOptions,
  extractEic,
  fetchDisplaySceneBinary,
  fetchSceneJson,
  fitPseudo2D,
  formulaHydrogenCount,
  generateConformer3d,
  generateEtkdgEnsemble,
  getRuntimeCapabilities,
  getRuntimeStatus,
  getStudyState,
  importBrukerPath,
  insertFromSmilesOrTemplate,
  isDesktopNativeRuntime,
  isWasmRuntime,
  isDesktopOnlyRestricted,
  isProtonSpectrum,
  isTauriRuntime,
  listChemTemplates,
  listCompoundSpectra,
  listDevBmrbFixtures,
  load2DSpectrum,
  loadMzml,
  loadOverlaySpectrumDialog,
  loadSmiles,
  matchHrmsEnvelope,
  mergeMultiplets,
  msBuildCovalentAdduct,
  msScreenMzmlAdducts,
  multipletDisplayLabel,
  newCompound,
  nmrClear2DPeaks,
  nmr2DPeakAt,
  nmrSet2DMarkers,
  nmrGenerateDftDeck,
  nmrParseDftBoltzmann,
  nmrSaveDftDeckFile,
  nmrScoreDp4Plus,
  nmrSet2dLinearPrediction,
  normalizeAssignmentLink,
  openBruker1d,
  openLabExample,
  openMultiVendorSpectrumDialog,
  openStudyDialog,
  openStudyDocument,
  patchDocxInPlace,
  pick2DFileDialog,
  pick2DPeaks,
  pick2DSpectrumPath,
  pickBatchFolderPath,
  pickBrukerDialog,
  pickBrukerFilesDialog,
  pickMzmlPath,
  pickSavePathDialog,
  predictNmrShifts,
  process2DSpectrum,
  rankRegioisomersCase,
  refreshProperties,
  renameCompound,
  render2DFrameNmr2,
  renderTlcSvg,
  moveSpectrum,
  removeSpectrum,
  deleteMultipletLine,
  deletePeaksInRegion,
  deleteMultiplets,
  setSpectrumOpenOptions,
  type SpectrumOpenOptions,
  moveSpectrumBetweenFiles,
  getStudyFiles,
  reorderStudyFiles,
  newStudyFile,
  selectStudyFile,
  closeStudyFile,
  type StudyFileDto,
  reorderCompounds,
  resolveNameOrCas,
  restoreAutosaveRecovery,
  runAutoPhase,
  runPreSubmissionAudit,
  saveStudyDialog,
  schemeAlign,
  schemeCopySelection,
  schemeInsertTemplate,
  searchChemicals,
  selectCompound,
  selectCompoundSpectrum,
  setActiveStyle,
  setLayoutAnnotationOptions,
  simulateIsotopePattern,
  spectraAddIntegralRegion,
  spectraAnalyzeMultiplets,
  spectraCalibrateIntegral,
  spectraClassifyMultipletFromPeaks,
  spectraCopyToCompound,
  spectraDeleteMultiplet,
  spectraDraftExperimental,
  saveViewFigure,
  copyPngToClipboard,
  fetchSpectraFrameBinary,
  spectraExportFigure,
  spectraGetMultiplets,
  spectraGetStudy1DTraces,
  spectraOpenDetectedNmr,
  spectraPickPeaksInRegion,
  spectraScanNmrPath,
  spectraSetLinearPrediction,
  spectraUpdateIntegralBias,
  splitMultiplet,
  structureToName,
  studyNewEmpty,
  studySaveCompound,
  downloadCompound,
  studySaveCompoundDialog,
  updateProcessingParams,
  updateSpectraRecipe,
  wasDelivered,
  writeAutosaveSnapshot,
  SCHEME_TEMPLATES,
  type AdductCanvasInsertPayload,
  type AdductEicPlotRequest,
  type AdductPolarity,
  type AlignMode,
  type Apodization2DDto,
  type AssignmentLinkDto,
  type AutoAssignSuggestion,
  type BrukerExperiment,
  type BrukerImport,
  type CaseCandidateProposalDto,
  type CaseObservedEvidenceDto,
  type CaseVerificationLoopReportDto,
  type CaseVerificationRequestDto,
  type CaseVerificationSeedCompound,
  type ChemTemplateDto,
  type ChemicalCopyFormat,
  type ChemicalExportFormat,
  type ChiralCertifiedResultDto,
  type CompoundPropertiesDto,
  type CompoundSpectrumSummaryDto,
  type CompoundSummary,
  type Conformer3DDto,
  type ConformerEnsembleDto as ClientConformerEnsembleDto,
  type CopyProfileId,
  type DeconvResultDto as ClientDeconvResultDto,
  type DevBmrbFixture,
  type DftGiaoDeckRequest,
  type DftGiaoOverlayRequest,
  type DftGiaoSaveDeckRequest,
  type DftGiaoSaveReceipt,
  type DiscoveredNmrExperimentDto,
  type DrawOp,
  type EditReceipt,
  type EsiAdduct,
  type EvidenceCitationDto,
  type ExperimentalStyle,
  type ExportFormat,
  type ExportOptionsRequest,
  type ExtractEicResultDto,
  type LabExampleId,
  type LitNmrOverlaySpecDto,
  type LookupPrivacyModeDto,
  type ManualPeakDto,
  type MechanismArrowDto,
  type MultipletDto,
  type MzmlRunSummaryDto,
  type NmrPredictionReportDto,
  type PredictedShiftItem,
  type PredictedShiftMarker,
  type QuickInsertHit,
  type QuickInsertPayload,
  type RuntimeStatus,
  type SceneJson,
  type SchemeTemplateInfo,
  type SpectraExportFigureRequest,
  type SpectraLoadedDto,
  type SpectraOverlayTrace,
  type SpectraStackMode,
  type SpectroscopyCliResult,
  type Spectrum2DLoadedDto,
  type StoichRowInputDto,
  type StoichiometryTransferPayloadDto,
  type StructureWarningDto,
  type Study1DTraceDto,
  type StudyState,
  type StylePatch,
  type TlcPlateDto,
  type UpdateInfo,
  type UpdateNmrProcessingParamsRequest,
  spectraSignalsFromFit,
  spectraSuggestSignalPeaks,
  spectraToggleSignalPeak,
} from "./ipc/client";
import {
  getOsiHost,
  hasNativeBondSmithPlugin,
  initOsiMobileDocument,
  isOsiMobileHost,
  listenOsiEvent,
  osiPlatform,
  type OsiHandoffReceivedEvent,
  type OsiOpenFileEvent,
} from "./ipc/osiBridge";
import { registerDroppedFiles } from "./ipc/wasmEngine";
import { getEphemeralSnapshot, setEphemeralIpcTiming } from "./state/ephemeral";
import {
  EMPTY_PER_FILE_TRANSIENT,
  buildExperimentalHrmsRecord,
  extractPerFileTransient,
  useStudyStore,
  type PerFileTransientSlice,
} from "./state/studyStore";
import {
  buildScopedOverlayTraceId,
  computeTopspinViewport,
  countOtherPendingDirtyFiles,
  countRemovedMultiplets,
  planMultiFileLeaveStep,
} from "./state/workspaceHelpers";
import { useUiStore, type ModalKey } from "./state/uiStore";
import {
  applyThemeToDocument,
  readThemePreference,
  resolveTheme,
  saveThemePreference,
  systemTheme,
  type ResolvedTheme,
  type ThemePreference,
} from "./theme";

const SAMPLE_STRUCTURES: readonly SampleStructure[] = [
  { label: "Aspirin", smiles: "CC(=O)Oc1ccccc1C(=O)O" },
  { label: "Ibuprofen", smiles: "CC(C)Cc1ccc(cc1)C(C)C(=O)O" },
  { label: "Caffeine", smiles: "Cn1cnc2c1c(=O)n(C)c(=O)n2C" },
  { label: "Paracetamol", smiles: "CC(=O)Nc1ccc(O)cc1" },
  { label: "Naphthalene", smiles: "c1ccc2ccccc2c1" },
];

const AUTO_PICK_2D_STORAGE_KEY = "bondsmith:auto-pick-2d-on-open:v1";
function readAutoPick2DOnOpen(): boolean {
  if (typeof window === "undefined") return true;
  try {
    const raw = window.localStorage.getItem(AUTO_PICK_2D_STORAGE_KEY);
    return raw !== "false" && raw !== "0";
  } catch {
    return true;
  }
}
function writeAutoPick2DOnOpen(enabled: boolean): void {
  if (typeof window === "undefined") return;
  try {
    window.localStorage.setItem(AUTO_PICK_2D_STORAGE_KEY, enabled ? "true" : "false");
  } catch {
    // Ignore storage errors
  }
}

interface OverlayTraceWithTransform extends SpectraOverlayTrace {
  readonly ppmOffset?: number;
  readonly scaleY?: number;
}

const OPEN_OPTIONS_KEY = "bondsmith.spectra.openOptions.v1";
const DEFAULT_OPEN_OPTIONS: SpectrumOpenOptions = {
  useTopspin: false,
  autoPhase: true,
  baseline: true,
  solventReference: true,
  lineBroadening: true,
  zeroFill: 0,
  sequence: null,
};
function readOpenOptions(): SpectrumOpenOptions {
  try {
    const saved: unknown = JSON.parse(window.localStorage.getItem(OPEN_OPTIONS_KEY) ?? "{}");
    const pick = saved && typeof saved === "object" ? (saved as Partial<SpectrumOpenOptions>) : {};
    const flag = (key: Exclude<keyof SpectrumOpenOptions, "zeroFill" | "sequence">): boolean =>
      typeof pick[key] === "boolean" ? pick[key] : DEFAULT_OPEN_OPTIONS[key];
    return {
      useTopspin: flag("useTopspin"),
      autoPhase: flag("autoPhase"),
      baseline: flag("baseline"),
      solventReference: flag("solventReference"),
      lineBroadening: flag("lineBroadening"),
      zeroFill: [1, 2, 4].includes(Number(pick.zeroFill)) ? Number(pick.zeroFill) : 0,
      sequence: Array.isArray(pick.sequence) ? pick.sequence.filter((s): s is string => typeof s === "string") : null,
    };
  } catch {
    return DEFAULT_OPEN_OPTIONS;
  }
}

const INCLUDE_RAW_2D_STORAGE_KEY = "bondsmith.study.includeRaw2d.v1";
function readIncludeRaw2d(): boolean {
  if (typeof window === "undefined") return true;
  try {
    const raw = window.localStorage.getItem(INCLUDE_RAW_2D_STORAGE_KEY);
    return raw !== "false" && raw !== "0";
  } catch {
    return true;
  }
}

function uniqueStudyTraceKey(tr: Study1DTraceDto): string {
  return tr.id.includes("::") ? tr.id : `${tr.compound_id}::${tr.spectrum_id ?? tr.id}`;
}

function spectrumSummaryToBadge(s: CompoundSpectrumSummaryDto): CompoundSpectrumBadge {
  const kind = s.experiment ?? s.nucleus;
  return {
    id: s.id,
    kind,
    label: kind,
    folderName: s.folder_name ?? null,
    spectrumTitle: s.title ?? (s.name && s.name !== kind ? s.name : null),
    title: s.title || s.name,
    solvent: s.solvent ?? undefined,
    frequencyMhz: Number.isFinite(s.spectrometer_mhz) ? Math.round(s.spectrometer_mhz) : undefined,
    dimension: s.dimension,
  };
}

interface ExtendedSpectraState extends SpectraState {
  readonly folderName?: string | null;
  readonly title?: string | null;
  readonly d1_s?: number | null;
  readonly aq_s?: number | null;
  readonly ns?: number | null;
  readonly lpMode?: string;
  readonly lpOrder?: number;
  readonly lpForwardPoints?: number;
  readonly lpBackwardPoints?: number;
}

const APP_VERSION_FALLBACK = "1.3.3";

const INITIAL_SPECTRA_STATE: ExtendedSpectraState = {
  ppmLeft: 12.2,
  ppmRight: -0.4,
  fullPpmLeft: 12.2,
  fullPpmRight: -0.4,
  yScale: 1.0,
  ph0Deg: 0.0,
  ph1Deg: 0.0,
  pivotPpm: 7.26,
  arplsEnabled: true,
  arplsLog10Lambda: 6.0,
  lbHz: 0.3,
  zfFactor: 2,
  manualShiftDeltaPpm: 0.0,
  solventName: "CDCl₃",
  solventRefPpm: 7.26,
  solventRefMatched: true,
  nucleus: "1H",
  spectrometerMhz: 400.13,
  pulprog: "zg30",
  folderName: null,
  title: null,
  d1_s: null,
  aq_s: null,
  ns: null,
  lpMode: "off",
  lpOrder: 16,
  lpForwardPoints: 256,
  lpBackwardPoints: 3,
  digmod: 1,
  baseoptAlreadyShifted: false,
  autoPhaseMethod: "high_pass_acme",
  rawSha256: null,
  crosshairEnabled: true,
  boxZoomActive: false,
  manualRefActive: false,
  integrateActive: false,
  activeHud: "none",
  loadedFolder: null,
  recipeVersion: 0,
};

const EMPTY_SELECTION: DrawSelection = EMPTY_DRAW_SELECTION;

const KEEP_SELECTION_OPS = new Set<DrawOp["op"]>([
  "move_atoms",
  "move_selection",
  "set_style",
  "align_selection",
  "shade_ring",
  "rotate_selection",
  "flip_selection",
  "set_arrow_geometry",
  "flip_arrow_bow",
  "set_shape_geometry",
  "set_stamp_scale",
  "clean_up_selection",
]);

const SELECT_CREATED_OPS = new Set<DrawOp["op"]>([
  "duplicate_selection",
  "paste_fragment",
  "add_arrow",
  "add_text_box",
  "add_shape",
  "add_stamp",
]);

/** What the user was about to do when the unsaved-changes prompt interrupted them. */
type PendingLeave = (
  | { readonly kind: "close" }
  /** Other pages of the web app; the engine and its study end with this one. */
  | { readonly kind: "hub" }
  | { readonly kind: "figsmith" }
  | { readonly kind: "new_study" }
  | { readonly kind: "close_file"; readonly id: number }
  | { readonly kind: "open_dialog" }
  | { readonly kind: "open_path"; readonly path: string }
  | { readonly kind: "open_example"; readonly id: LabExampleId }
) & {
  /** Saved, but the check that nothing is left unsaved did not pass. */
  readonly unconfirmed?: boolean;
  /** Open study file IDs whose unsaved edits the user already chose to discard in this leave flow. */
  readonly discardedFileIds?: readonly number[];
};

// OSI v2 default Okabe–Ito colorblind-safe categorical overlay palette (matching `v04_dto.rs`).
const OVERLAY_TRACE_PALETTE: readonly string[] = [
  "#E69F00",
  "#56B4E9",
  "#009E73",
  "#0072B2",
  "#D55E00",
  "#CC79A7",
  "#F0E442",
  "#000000",
];

function extractPredictedShiftItems(report: NmrPredictionReportDto | null): readonly PredictedShiftItem[] {
  if (!report) return [];
  if (report.items && report.items.length > 0) return report.items;
  return [...report.proton_shifts, ...report.carbon_shifts].map((s) => ({
    atomId: s.atom_id,
    atomLabel: s.atom_label,
    shiftPpm: s.shift_ppm,
    nucleus: s.nucleus,
    multiplicity: s.multiplicity,
    confidence: s.confidence,
  }));
}

const fileNameOf = (path: string): string => path.split(/[\\/]/).pop() || path;

const STUDY_EXTENSIONS = /\.(chem|chemz)$/i;
const STRUCTURE_IMPORT_EXTENSIONS = /\.(png|pdf|svg|mol|sdf|cdx|cdxml|json)$/i;
const UNSUPPORTED_DROP_EXTENSIONS =
  /\.(txt|md|rtf|jpg|jpeg|gif|webp|bmp|tiff?|heic|ico|docx?|xlsx?|pptx?|pages|numbers|key|mp4|mp3|wav|m4a|mov|avi|mkv|webm|exe|dmg|pkg|app|msi|iso|deb|rpm|so|dylib|dll|bin|py|js|ts|rs|html?|css)$/i;

function errorText(err: unknown): string {
  if (err instanceof Error) return err.message;
  return String(err);
}

function hoverActionShortLabel(action: string): string {
  if (action.startsWith("atom.set_element.")) return action.slice("atom.set_element.".length);
  if (action.startsWith("atom.set_superatom.")) return action.slice("atom.set_superatom.".length);
  if (action.startsWith("atom.sprout_ring.")) return `${action.slice("atom.sprout_ring.".length)}-ring`;
  if (action.startsWith("atom.set_generic.")) return action.slice("atom.set_generic.".length);
  if (action === "atom.charge_increment") return "+1 charge";
  if (action === "atom.charge_decrement") return "−1 charge";
  if (action === "atom.delete") return "Atom deleted";
  if (action === "bond.delete") return "Bond deleted";
  if (action.startsWith("bond.set_order.")) return `${action.slice("bond.set_order.".length)} bond`;
  if (action.startsWith("bond.set_style.")) return action.slice("bond.set_style.".length).replace(/_/g, " ");
  if (action.startsWith("bond.fuse_ring.")) return `Fused ${action.slice("bond.fuse_ring.".length)}`;
  return action;
}

function spectraPatchFromLoaded(loaded: SpectraLoadedDto, prev: ExtendedSpectraState): ExtendedSpectraState {
  return {
    ...prev,
    loadedFolder: loaded.loaded_path,
    folderName: loaded.folder_name ?? null,
    nucleus: loaded.nucleus,
    spectrometerMhz: loaded.spectrometer_mhz,
    pulprog: loaded.pulprog ?? prev.pulprog,
    title: loaded.title ?? null,
    d1_s: loaded.d1_s ?? null,
    aq_s: loaded.aq_s ?? null,
    ns: loaded.ns ?? null,
    lpMode: loaded.lp_mode ?? prev.lpMode ?? "off",
    lpOrder: loaded.lp_order ?? prev.lpOrder ?? 16,
    lpForwardPoints: loaded.lp_forward_points ?? prev.lpForwardPoints ?? 256,
    lpBackwardPoints: loaded.lp_backward_points ?? prev.lpBackwardPoints ?? 3,
    solventName: loaded.solvent || prev.solventName,
    solventRefPpm: loaded.solvent_ref_ppm,
    solventRefMatched: loaded.solvent_ref_matched,
    solventRefDeltaPpm: loaded.solvent_ref_delta_ppm,
    digmod: loaded.digmod,
    baseoptAlreadyShifted: loaded.baseopt_already_shifted,
    autoPhaseMethod: loaded.auto_phase_method,
    rawSha256: loaded.raw_sha256,
    ph0Deg: loaded.ph0_deg,
    ph1Deg: loaded.ph1_deg,
    pivotPpm: loaded.pivot_ppm,
    arplsEnabled: loaded.arpls_enabled,
    arplsLog10Lambda: loaded.arpls_log10_lambda,
    lbHz: loaded.lb_hz ?? 0.3,
    windowFn: loaded.window_fn,
    zfFactor: loaded.zf_factor ?? 2,
    manualShiftDeltaPpm: loaded.manual_shift_delta_ppm ?? 0.0,
    handRef: prev.rawSha256 === loaded.raw_sha256 ? prev.handRef : null,
    topspinShown: loaded.topspin_shown === true,
    topspinAvailable: loaded.topspin_available === true,
    ppmLeft: loaded.ppm_left,
    ppmRight: loaded.ppm_right,
    fullPpmLeft: loaded.ppm_left,
    fullPpmRight: loaded.ppm_right,
    yScale: 1.0,
    activeHud: "none",
    boxZoomActive: false,
    manualRefActive: false,
    integrateActive: false,
    recipeVersion: prev.recipeVersion + 1,
  };
}

const CPK_FALLBACK_HEX: Readonly<Record<string, string>> = {
  H: "#f5f5f4",
  C: "#3b3f48",
  N: "#3050f8",
  O: "#e03131",
  F: "#52c41a",
  P: "#ff8000",
  S: "#d9b414",
  Cl: "#1fa83a",
  Br: "#a62929",
  I: "#7b2cbf",
  B: "#f29b7e",
  Si: "#c29b70",
};

const APODIZATION_TO_IPC: Readonly<
  Record<ApodizationWindowKind, NonNullable<UpdateNmrProcessingParamsRequest["apodization"]>>
> = {
  NONE: "none",
  EM: "exponential",
  GM: "gaussian",
  SINE: "sine_bell",
  QSINE: "squared_sine_bell",
  TRAF: "traf",
};

function createUnsavedStudySessionId(): string {
  if (typeof crypto !== "undefined" && typeof crypto.randomUUID === "function") {
    return `session-${crypto.randomUUID()}`;
  }
  return `session-${Date.now().toString(36)}-${Math.random().toString(36).slice(2, 10)}`;
}

function safeExportFilename(rawBase: string, fallback: string, ext: string): string {
  const cleaned = rawBase
    .replace(/\.(chemz|chem|pdf|docx|svg|sdf)$/i, "")
    .replace(/[^A-Za-z0-9._-]+/g, "_")
    .replace(/^_+|_+$/g, "")
    .slice(0, 64);
  const stem = cleaned || fallback;
  const cleanExt = ext.replace(/^\.+/, "");
  return `${stem}.${cleanExt}`;
}

function normalize2DExperiment(raw: unknown): Nmr2DExperiment {
  const s = String(raw ?? "HSQC").toUpperCase();
  if (s.includes("HMBC")) return "HMBC";
  if (s.includes("COSY")) return "COSY";
  if (s.includes("NOESY")) return "NOESY";
  if (s.includes("ROESY")) return "ROESY";
  if (s.includes("TOCSY")) return "TOCSY";
  if (s.includes("DOSY")) return "DOSY";
  return "HSQC";
}

function normalizeProjection1D(raw: unknown): Projection1DTrack | null {
  if (!raw || typeof raw !== "object") return null;
  const o = raw as Record<string, unknown>;
  const ppmRaw = o.ppmPoints ?? o.ppm_points ?? o.ppmAxis ?? o.ppm_axis;
  const intRaw = o.intensities ?? o.values;
  if (!Array.isArray(ppmRaw) || !Array.isArray(intRaw) || ppmRaw.length < 2 || intRaw.length < 2) {
    return null;
  }
  return {
    ppmPoints: ppmRaw.map(Number),
    intensities: intRaw.map(Number),
    label: typeof o.label === "string" ? o.label : undefined,
  };
}

function normalizeSpectrum2D(raw: unknown, fallbackPath: string): Spectrum2DLoadedDto {
  const o = (raw && typeof raw === "object" ? raw : {}) as Record<string, unknown>;
  const experiment = normalize2DExperiment(o.experiment ?? o.experimentType ?? o.experiment_type ?? fallbackPath);
  const isHomo =
    experiment === "COSY" || experiment === "NOESY" || experiment === "ROESY" || experiment === "TOCSY";
  const f2Min = Number(o.f2_min_ppm ?? o.f2MinPpm ?? 0);
  const f2Max = Number(o.f2_max_ppm ?? o.f2MaxPpm ?? 10);
  const f1Min = Number(o.f1_min_ppm ?? o.f1MinPpm ?? 0);
  const f1Max = Number(o.f1_max_ppm ?? o.f1MaxPpm ?? (isHomo ? 10 : 160));
  const noiseSigma = Number(o.noise_sigma ?? o.noiseSigma ?? 0.024);
  const baseLevel = Number(o.base_level ?? o.baseLevel ?? Math.max(0.05, noiseSigma * 5));
  return {
    id: String(o.id ?? o.datasetId ?? o.dataset_id ?? `spec2d_${Date.now()}`),
    loaded_path: String(o.loaded_path ?? o.sourcePath ?? o.source_path ?? fallbackPath),
    name: String(o.name ?? o.title ?? fileNameOf(fallbackPath)),
    experiment,
    vendor: String(o.vendor ?? o.format ?? "bruker_2d"),
    f2_nucleus: String(o.f2_nucleus ?? o.f2Nucleus ?? "1H"),
    f1_nucleus: String(o.f1_nucleus ?? o.f1Nucleus ?? (isHomo ? "1H" : experiment === "DOSY" ? "log D" : "13C")),
    f2_mhz: Number(o.f2_mhz ?? o.f2FreqMhz ?? o.f2_freq_mhz ?? 500.13),
    f1_mhz: Number(o.f1_mhz ?? o.f1FreqMhz ?? o.f1_freq_mhz ?? (isHomo ? 500.13 : 125.77)),
    pulprog: String(o.pulprog ?? experiment.toLowerCase()),
    solvent: String(o.solvent ?? "CDCl3"),
    rows_f1: Number(o.rows_f1 ?? o.rowsF1 ?? 512),
    cols_f2: Number(o.cols_f2 ?? o.colsF2 ?? 1024),
    f2_min_ppm: Math.min(f2Min, f2Max),
    f2_max_ppm: Math.max(f2Min, f2Max),
    f1_min_ppm: Math.min(f1Min, f1Max),
    f1_max_ppm: Math.max(f1Min, f1Max),
    noise_sigma: Number.isFinite(noiseSigma) && noiseSigma > 0 ? noiseSigma : 0.024,
    is_phase_edited: Boolean(o.is_phase_edited ?? o.isPhaseEdited ?? (experiment === "HSQC" || experiment === "NOESY" || experiment === "ROESY")),
    base_level: Number.isFinite(baseLevel) && baseLevel > 0 ? baseLevel : 0.12,
    has_raw_fid: typeof o.has_raw_fid === "boolean" ? o.has_raw_fid : undefined,
    mip_levels: typeof o.mip_levels === "number" ? o.mip_levels : undefined,
    f2_projection: normalizeProjection1D(o.f2_projection ?? o.f2Projection),
    f1_projection: normalizeProjection1D(o.f1_projection ?? o.f1Projection),
    cross_peaks: Array.isArray(o.cross_peaks)
      ? (o.cross_peaks as Spectrum2DLoadedDto["cross_peaks"])
      : undefined,
    recipe: (o.recipe as Spectrum2DLoadedDto["recipe"]) ?? {
      f2_apod: { kind: "qsine", shift_deg: 90 },
      f1_apod: { kind: "qsine", shift_deg: 90 },
      f2_zf_size: 1024,
      f1_zf_size: 512,
      f1_linear_prediction_points: 0,
      f2_ph0_deg: 0,
      f2_ph1_deg: 0,
      f2_pivot_frac: 0.5,
      f1_ph0_deg: 0,
      f1_ph1_deg: 0,
      f1_pivot_frac: 0.5,
      magnitude_mode: false,
      t1_noise_subtract: false,
      symmetrize_homonuclear: false,
      baseline_f2: true,
      baseline_f1: false,
      group_delay_f2: 67.98,
    },
    warnings: Array.isArray(o.warnings) ? (o.warnings as readonly string[]) : undefined,
    elapsed_ms: Number(o.elapsed_ms ?? o.elapsedMs ?? 0),
  };
}

function adaptCrossPeaks2D(raw: unknown): CrossPeak2DItem[] {
  const list = Array.isArray(raw)
    ? raw
    : raw && typeof raw === "object" && Array.isArray((raw as { peaks?: unknown }).peaks)
      ? (raw as { peaks: unknown[] }).peaks
      : [];
  const out: CrossPeak2DItem[] = [];
  for (let i = 0; i < list.length; i++) {
    const item = list[i];
    if (!item || typeof item !== "object") continue;
    const o = item as Record<string, unknown>;
    const f2 = Number(o.f2_ppm ?? o.f2Ppm);
    const f1 = Number(o.f1_ppm ?? o.f1Ppm);
    if (!Number.isFinite(f2) || !Number.isFinite(f1)) continue;
    const intensity = typeof o.intensity === "number" ? o.intensity : undefined;
    const volume = typeof o.volume === "number" ? o.volume : undefined;
    const isNeg =
      typeof o.is_negative === "boolean"
        ? o.is_negative
        : typeof o.isNegative === "boolean"
          ? o.isNegative
          : typeof o.isPositive === "boolean"
            ? !o.isPositive
            : intensity !== undefined
              ? intensity < 0
              : false;
    out.push({
      id: typeof o.id === "string" && o.id ? o.id : `cp_${i + 1}`,
      f2Ppm: f2,
      f1Ppm: f1,
      label: typeof o.label === "string" && o.label ? o.label : undefined,
      intensity,
      volume,
      isPositive: !isNeg,
      assigned: typeof o.assigned === "boolean" ? o.assigned : false,
    });
  }
  return out;
}

function filterContourFrameByPolarity(
  frame: Contour2DFrame,
  polarity: ContourPolarityMode,
): Contour2DFrame {
  if (polarity === "both") return frame;
  const levels = frame.levels.filter((lvl) =>
    polarity === "positive" ? lvl.isPositive : !lvl.isPositive,
  );
  const totalSegments = levels.reduce((acc, l) => acc + l.segmentCount, 0);
  return {
    ...frame,
    hasNegative: levels.some((l) => !l.isPositive),
    levels,
    totalSegments,
  };
}

function buildDeconvOverlay(
  res: ClientDeconvResultDto,
  fallbackHigh: number,
  fallbackLow: number,
): SpectraDeconvOverlay | undefined {
  const n = Math.max(res.ppm_axis?.length ?? 0, res.fitted_curve?.length ?? 0);
  if (n < 2) return undefined;
  const hi = Math.max(fallbackHigh, fallbackLow);
  const lo = Math.min(fallbackHigh, fallbackLow);
  const ppmAxis: readonly number[] =
    res.ppm_axis && res.ppm_axis.length === n
      ? res.ppm_axis
      : Array.from({ length: n }, (_, i) => hi - (i / (n - 1)) * (hi - lo));
  const components = (res.components ?? []).map((comp) => {
    const halfWidth = Math.max(1e-5, 0.5 * (comp.fwhm_ppm || 0.01));
    const eta = typeof comp.eta === "number" ? Math.max(0, Math.min(1, comp.eta)) : 0.65;
    const curve = ppmAxis.map((x) => {
      const u = (x - comp.center_ppm) / halfWidth;
      return comp.amplitude * (eta / (1 + u * u) + (1 - eta) * Math.exp(-Math.LN2 * u * u));
    });
    return { centerPpm: comp.center_ppm, curve };
  });
  return {
    ppmAxis,
    sumCurve: res.fitted_curve,
    residualCurve: res.residual,
    components,
  };
}

/** From here on a match is ticked by itself: a full set of signals, or a single one close to its place. */
const SURE_IMPURITY_CONFIDENCE = 0.6;

/** Signals of the ticked impurities, with the room that their own splitting takes. */
function impuritySignals(impurities: readonly TraceImpurityDto[]): ExcludedSignal[] {
  return impurities
    .filter((imp) => imp.present)
    .flatMap((imp) =>
      (imp.matched_peaks ?? []).map((pk) => ({
        ppm: pk.observed_ppm,
        half_width_ppm: imp.nucleus === "13C" ? 0.5 : /^(m|sept|br s)$/.test(pk.multiplicity ?? "") ? 0.08 : 0.06,
      })),
    );
}

/** Ticked impurities that lie under a signal which stays integrated. */
function overlappingImpurities(
  impurities: readonly TraceImpurityDto[],
  multiplets: readonly MultipletDto[],
): string[] {
  return impurities
    .filter((imp) => imp.present)
    .flatMap((imp) =>
      (imp.matched_peaks ?? [])
        .filter((pk) =>
          multiplets.some((m) => {
            const [lo, hi] = [Math.min(m.ppm_high, m.ppm_low), Math.max(m.ppm_high, m.ppm_low)];
            return pk.observed_ppm >= lo && pk.observed_ppm <= hi;
          }),
        )
        .map((pk) => `${imp.short_name} ${pk.observed_ppm.toFixed(2)}`),
    );
}

function adaptImpurityMatches(raw: unknown): TraceImpurityDto[] {
  const list = Array.isArray(raw)
    ? raw
    : raw && typeof raw === "object" && Array.isArray((raw as { matches?: unknown }).matches)
      ? (raw as { matches: unknown[] }).matches
      : [];
  const out: TraceImpurityDto[] = [];
  for (const item of list) {
    if (!item || typeof item !== "object") continue;
    const o = item as Record<string, unknown>;
    const rawPeaks = Array.isArray(o.matched_peaks ?? o.matchedPeaks)
      ? ((o.matched_peaks ?? o.matchedPeaks) as unknown[])
      : [];
    const matchedPeaks = rawPeaks
      .filter((p): p is Record<string, unknown> => Boolean(p && typeof p === "object"))
      .map((p) => {
        const refObj = (p.reference && typeof p.reference === "object" ? p.reference : {}) as Record<string, unknown>;
        return {
          signal_label: String(refObj.signal_label ?? refObj.signalLabel ?? p.signal_label ?? "Signal"),
          shift_ppm: Number(refObj.shift_ppm ?? refObj.shiftPpm ?? p.observed_ppm ?? p.observedPpm ?? 0),
          observed_ppm: Number(p.observed_ppm ?? p.observedPpm ?? refObj.shift_ppm ?? 0),
          multiplicity: typeof refObj.multiplicity === "string" ? refObj.multiplicity : undefined,
          delta_ppm: typeof (p.delta_ppm ?? p.deltaPpm) === "number" ? Number(p.delta_ppm ?? p.deltaPpm) : undefined,
        };
      });
    const shifts = matchedPeaks.map((p) => p.observed_ppm).filter(Number.isFinite);
    out.push({
      compound: String(o.compound ?? o.short_name ?? o.shortName ?? "Impurity"),
      short_name: String(o.short_name ?? o.shortName ?? o.compound ?? "Imp"),
      nucleus: typeof o.nucleus === "string" ? o.nucleus : undefined,
      confidence: Number(o.confidence ?? 0.5),
      coverage: typeof o.coverage === "number" ? o.coverage : undefined,
      matched_signal_count: typeof (o.matched_signal_count ?? o.matchedSignalCount) === "number"
        ? Number(o.matched_signal_count ?? o.matchedSignalCount)
        : matchedPeaks.length,
      expected_signal_count: typeof (o.expected_signal_count ?? o.expectedSignalCount) === "number"
        ? Number(o.expected_signal_count ?? o.expectedSignalCount)
        : Math.max(1, matchedPeaks.length),
      multi_signal_confirmed: Boolean(o.multi_signal_confirmed ?? o.multiSignalConfirmed ?? matchedPeaks.length > 1),
      shifts_ppm: shifts,
      matched_peaks: matchedPeaks,
      present: Number(o.confidence ?? 0) >= SURE_IMPURITY_CONFIDENCE,
    });
  }
  return out;
}

function adaptConformerEnsembleForModal(raw: ClientConformerEnsembleDto): ModalConformerEnsembleDto {
  const o = raw as unknown as Record<string, unknown>;
  const rawConfs = Array.isArray(o.conformers) ? (o.conformers as Record<string, unknown>[]) : [];
  const conformers: ConformerEnsembleItemDto[] = rawConfs.map((entry, idx) => {
    const existingConf =
      entry.conformer && typeof entry.conformer === "object"
        ? (entry.conformer as Conformer3DDto)
        : null;
    const rawAtoms = Array.isArray(entry.atoms) ? (entry.atoms as Record<string, unknown>[]) : [];
    const rawBonds = Array.isArray(entry.bonds) ? (entry.bonds as Record<string, unknown>[]) : [];
    const atoms: Atom3DDto[] = existingConf
      ? [...existingConf.atoms]
      : rawAtoms.map((at, aIdx) => {
          const el = String(at.symbol ?? at.element ?? "C");
          return {
            id: typeof at.id === "string" ? at.id : `a_${Number(at.index ?? aIdx) + 1}`,
            element: el,
            atomic_number: Number(at.atomic_num ?? at.atomicNum ?? at.atomic_number ?? 6),
            x: Number(at.x ?? 0),
            y: Number(at.y ?? 0),
            z: Number(at.z ?? 0),
            cpk_color_hex:
              typeof at.cpk_color_hex === "string"
                ? at.cpk_color_hex
                : CPK_FALLBACK_HEX[el] ?? "#8a919e",
            is_implicit_h: el === "H",
          };
        });
    const bonds: Bond3DDto[] = existingConf
      ? [...existingConf.bonds]
      : rawBonds.map((b) => {
          const rawOrder = Number(b.order ?? 1);
          const isArom = rawOrder === 4 || rawOrder === 1.5 || Boolean(b.is_aromatic ?? b.isAromatic);
          return {
            from_index: Number(b.begin_idx ?? b.beginIdx ?? b.from_index ?? 0),
            to_index: Number(b.end_idx ?? b.endIdx ?? b.to_index ?? 0),
            order: isArom ? 1.5 : rawOrder,
            is_aromatic: isArom,
          };
        });
    const energy = Number(entry.energy_kcal ?? entry.energyKcal ?? entry.energy_kcal_mol ?? 0);
    const relEnergy = Number(entry.rel_energy_kcal ?? entry.relEnergyKcal ?? 0);
    const weight = Number(entry.boltzmann_weight ?? entry.boltzmannWeight ?? 1 / Math.max(1, rawConfs.length));
    const forceField = String(entry.force_field ?? entry.forceField ?? o.method ?? "mmff94s");
    const xyzLines =
      existingConf?.xyz_text ??
      [
        String(atoms.length),
        `Conformer #${idx + 1} (${forceField}, E=${energy.toFixed(2)} kcal/mol)`,
        ...atoms.map((a) => `${a.element} ${a.x.toFixed(5)} ${a.y.toFixed(5)} ${a.z.toFixed(5)}`),
      ].join("\n");
    const heavyCount = atoms.filter((a) => a.element !== "H").length;
    const conformer: Conformer3DDto = existingConf ?? {
      atoms,
      bonds,
      heavy_atom_count: heavyCount,
      total_atom_count: atoms.length,
      energy_kcal_mol: energy,
      method: forceField,
      xyz_text: xyzLines,
    };
    return {
      index: idx,
      conformer,
      energy_kcal_mol: energy,
      rel_energy_kcal: relEnergy,
      boltzmann_weight: weight,
      force_field: forceField,
    };
  });

  const rawNoes = Array.isArray(o.noe_distances ?? o.noeDistances)
    ? ((o.noe_distances ?? o.noeDistances) as Record<string, unknown>[])
    : [];
  const noeDistances: BoltzmannNoeDistanceDto[] = rawNoes.map((d) => {
    const atomI = Number(d.atom_i ?? d.atomI ?? 0);
    const atomJ = Number(d.atom_j ?? d.atomJ ?? 0);
    return {
      atom_i: atomI,
      atom_j: atomJ,
      label_i: typeof d.label_i === "string" ? d.label_i : `H${atomI + 1}`,
      label_j: typeof d.label_j === "string" ? d.label_j : `H${atomJ + 1}`,
      heavy_parent_i: typeof (d.heavy_parent_i ?? d.heavyParentI) === "number" ? Number(d.heavy_parent_i ?? d.heavyParentI) : null,
      heavy_parent_j: typeof (d.heavy_parent_j ?? d.heavyParentJ) === "number" ? Number(d.heavy_parent_j ?? d.heavyParentJ) : null,
      r_eff_angstrom: Number(d.r_eff_angstrom ?? d.rEffAngstrom ?? 3.0),
      min_distance_angstrom: typeof (d.min_distance_angstrom ?? d.minDistanceAngstrom) === "number" ? Number(d.min_distance_angstrom ?? d.minDistanceAngstrom) : undefined,
      max_distance_angstrom: typeof (d.max_distance_angstrom ?? d.maxDistanceAngstrom) === "number" ? Number(d.max_distance_angstrom ?? d.maxDistanceAngstrom) : undefined,
      relative_intensity: typeof (d.relative_intensity ?? d.relativeIntensity) === "number" ? Number(d.relative_intensity ?? d.relativeIntensity) : undefined,
      intensity_class: (d.intensity_class ?? d.intensityClass) as BoltzmannNoeDistanceDto["intensity_class"],
      bond_separation: typeof (d.bond_separation ?? d.bondSeparation) === "number" ? Number(d.bond_separation ?? d.bondSeparation) : null,
    };
  });

  return {
    method: typeof o.method === "string" ? o.method : "etkdgv3_mmff94s",
    temperature_k: Number(o.temperature_k ?? o.temperatureK ?? 298.15),
    conformers,
    noe_distances: noeDistances,
  };
}

function extractAtomNumericId(atomId: string): number | null {
  const m = /(\d+)$/.exec(atomId.trim());
  if (!m) return null;
  const n = Number(m[1]);
  return Number.isFinite(n) ? n : null;
}

function resolveSceneAtomId(token: string, sceneJson: SceneJson | null): string | null {
  const clean = token.trim();
  if (!clean) return null;
  const atoms = sceneJson?.atoms ?? [];
  if (atoms.length === 0) return null;
  if (atoms.some((a) => a.id === clean)) return clean;
  const numMatch = /(\d+)/.exec(clean);
  if (numMatch) {
    const n = Number(numMatch[1]);
    const prefixed = `a_${n}`;
    if (atoms.some((a) => a.id === prefixed)) return prefixed;
    if (n >= 1 && n <= atoms.length) return atoms[n - 1]!.id;
  }
  return null;
}

function buildMechanismArrowsFromScene(sceneJson: SceneJson | null): MechanismArrowDto[] {
  if (!sceneJson?.arrows || sceneJson.arrows.length === 0) return [];
  const atoms = sceneJson.atoms ?? [];
  const bonds = sceneJson.bonds ?? [];
  const atomPos = new Map(atoms.map((a) => [a.id, a.position]));

  const nearestAtom = (pt: { x: number; y: number }): { id: string; dist: number } | null => {
    let best: { id: string; dist: number } | null = null;
    for (const a of atoms) {
      const d = Math.hypot(a.position.x - pt.x, a.position.y - pt.y);
      if (!best || d < best.dist) best = { id: a.id, dist: d };
    }
    return best;
  };

  const nearestBond = (pt: { x: number; y: number }): { id: string; dist: number } | null => {
    let best: { id: string; dist: number } | null = null;
    for (const b of bonds) {
      const p1 = atomPos.get(b.begin);
      const p2 = atomPos.get(b.end);
      if (!p1 || !p2) continue;
      const mx = 0.5 * (p1.x + p2.x);
      const my = 0.5 * (p1.y + p2.y);
      const d = Math.hypot(mx - pt.x, my - pt.y);
      if (!best || d < best.dist) best = { id: b.id, dist: d };
    }
    return best;
  };

  const out: MechanismArrowDto[] = [];
  for (const arrow of sceneJson.arrows) {
    if (arrow.kind !== "curved_mechanism" && arrow.kind !== "curved_fishhook") continue;
    const electronKind = arrow.kind === "curved_fishhook" ? "one_electron" : "two_electron";
    const startAtom = nearestAtom(arrow.start);
    const startBond = nearestBond(arrow.start);
    const endAtom = nearestAtom(arrow.end);
    if (!endAtom) continue;
    let source: MechanismArrowDto["source"];
    if (startBond && (!startAtom || startBond.dist < startAtom.dist * 0.85)) {
      source = { bond_pair: startBond.id };
    } else if (startAtom) {
      source =
        electronKind === "one_electron"
          ? { atom_radical: startAtom.id }
          : { atom_lone_pair: startAtom.id };
    } else {
      continue;
    }
    const sink: MechanismArrowDto["sink"] =
      startAtom && startAtom.id !== endAtom.id && electronKind === "two_electron" && "atom_lone_pair" in source
        ? { bond_form: { from: startAtom.id, to: endAtom.id } }
        : { atom: endAtom.id };
    out.push({ kind: electronKind, source, sink });
  }
  return out;
}

function utf8ToBase64(text: string): string {
  const bytes = new TextEncoder().encode(text);
  let binary = "";
  const chunkSize = 0x8000;
  for (let i = 0; i < bytes.length; i += chunkSize) {
    const slice = bytes.subarray(i, i + chunkSize);
    let part = "";
    for (let j = 0; j < slice.length; j++) {
      part += String.fromCharCode(slice[j]!);
    }
    binary += part;
  }
  return btoa(binary);
}

async function downloadOrShareTextFile(
  filename: string,
  content: string,
  mimeType: string,
): Promise<boolean> {
  if (isOsiMobileHost()) {
    const saved = await osiPlatform.saveOrShareFile(filename, utf8ToBase64(content), mimeType);
    if (wasDelivered(saved, filename, mimeType)) {
      void osiPlatform.triggerHaptic("success");
      return true;
    }
    return false;
  }
  if (typeof document === "undefined" || typeof URL === "undefined") return false;
  const blob = new Blob([content], { type: mimeType });
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
  window.setTimeout(() => URL.revokeObjectURL(url), 1000);
  return true;
}

async function downloadOrShareBase64File(
  filename: string,
  base64: string,
  mimeType: string,
): Promise<boolean> {
  if (isOsiMobileHost()) {
    const saved = await osiPlatform.saveOrShareFile(filename, base64, mimeType);
    if (wasDelivered(saved, filename, mimeType)) {
      void osiPlatform.triggerHaptic("success");
      return true;
    }
    return false;
  }
  if (typeof document === "undefined" || typeof URL === "undefined") return false;
  const bin = atob(base64.trim());
  const bytes = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) {
    bytes[i] = bin.charCodeAt(i);
  }
  const blob = new Blob([bytes], { type: mimeType });
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
  window.setTimeout(() => URL.revokeObjectURL(url), 1000);
  return true;
}

interface ActiveEicPlotState {
  readonly adductName: string;
  readonly chargeLabel: string;
  readonly polarity: AdductPolarity;
  readonly mzmlPath: string | null;
  readonly targetMz: number;
  readonly observedMz: number;
  readonly tolPpm: number;
  readonly result: ExtractEicResultDto;
}

const EicChromatogramPanel: React.FC<{
  readonly plot: ActiveEicPlotState;
  readonly onOpenAdductomics: () => void;
  readonly onClose: () => void;
}> = ({ plot, onOpenAdductomics, onClose }) => {
  const { trace, main_peak } = plot.result;
  const n = Math.min(trace.rt_min.length, trace.intensities.length);
  const svgW = 760;
  const svgH = 148;
  const padL = 56;
  const padR = 16;
  const padT = 14;
  const padB = 28;
  const plotW = svgW - padL - padR;
  const plotH = svgH - padT - padB;

  const rtMin = n > 0 ? Math.min(...trace.rt_min.slice(0, n)) : 0;
  const rtMaxRaw = n > 0 ? Math.max(...trace.rt_min.slice(0, n)) : 10;
  const rtSpan = Math.max(0.05, rtMaxRaw - rtMin);
  const maxIntRaw = n > 0 ? Math.max(...trace.intensities.slice(0, n), 1) : 1;
  const maxInt = maxIntRaw > 0 ? maxIntRaw * 1.08 : 1;

  const xOf = (rt: number): number => padL + ((rt - rtMin) / rtSpan) * plotW;
  const yOf = (val: number): number => padT + plotH - (Math.max(0, val) / maxInt) * plotH;

  const polylinePoints =
    n > 0
      ? Array.from({ length: n }, (_, i) => `${xOf(trace.rt_min[i]!).toFixed(1)},${yOf(trace.intensities[i]!).toFixed(1)}`).join(" ")
      : "";

  let peakPolygon = "";
  if (main_peak && n > 1) {
    const inside: string[] = [];
    for (let i = 0; i < n; i++) {
      const rt = trace.rt_min[i]!;
      if (rt >= main_peak.rt_start_min && rt <= main_peak.rt_end_min) {
        inside.push(`${xOf(rt).toFixed(1)},${yOf(trace.intensities[i]!).toFixed(1)}`);
      }
    }
    if (inside.length >= 2) {
      const startX = xOf(Math.max(rtMin, main_peak.rt_start_min)).toFixed(1);
      const endX = xOf(Math.min(rtMaxRaw, main_peak.rt_end_min)).toFixed(1);
      const baseY = (padT + plotH).toFixed(1);
      peakPolygon = `${startX},${baseY} ${inside.join(" ")} ${endX},${baseY}`;
    }
  }

  const apexRt = main_peak?.apex_rt_min ?? trace.apex_rt_min;
  const apexX = apexRt !== null && Number.isFinite(apexRt) ? xOf(apexRt) : null;
  const peakArea = main_peak?.area ?? trace.total_area;
  const rtTicks = Array.from({ length: 6 }, (_, i) => rtMin + (i / 5) * rtSpan);

  return (
    <section
      className="bs-eic-panel"
      data-testid="eic-chromatogram-panel"
      aria-label={`LC-HRMS EIC chromatogram for ${plot.adductName}`}
    >
      <div className="bs-eic-header">
        <div className="bs-eic-title-group">
          <span className="bs-eic-badge">LC-HRMS EIC</span>
          <span className="bs-eic-title">
            {plot.adductName} {plot.chargeLabel}
          </span>
          <div className="bs-eic-metrics">
            <span>m/z {plot.targetMz.toFixed(4)} (+/- {plot.tolPpm} ppm)</span>
            {apexRt !== null && Number.isFinite(apexRt) && (
              <span>Apex RT {apexRt.toFixed(2)} min</span>
            )}
            <span>Area {peakArea.toExponential(2)}</span>
            {main_peak?.fwhm_min !== null && main_peak?.fwhm_min !== undefined && (
              <span>FWHM {main_peak.fwhm_min.toFixed(2)} min</span>
            )}
            {plot.mzmlPath && <span>{fileNameOf(plot.mzmlPath)}</span>}
          </div>
        </div>
        <div className="bs-eic-actions">
          <button type="button" className="tool-option" onClick={onOpenAdductomics}>
            Adductomics
          </button>
          <button
            type="button"
            className="tool-option"
            aria-label="Close EIC chromatogram"
            onClick={onClose}
          >
            Close EIC
          </button>
        </div>
      </div>

      <div className="bs-eic-plot-wrap">
        <svg
          className="bs-eic-svg"
          viewBox={`0 0 ${svgW} ${svgH}`}
          preserveAspectRatio="none"
          role="img"
          aria-label={`Extracted ion chromatogram at m/z ${plot.targetMz.toFixed(4)}`}
        >
          {[0.25, 0.5, 0.75].map((frac) => {
            const y = padT + plotH * frac;
            return (
              <line
                key={frac}
                className="bs-eic-grid"
                x1={padL}
                y1={y}
                x2={svgW - padR}
                y2={y}
              />
            );
          })}
          {peakPolygon && <polygon className="bs-eic-peak-fill" points={peakPolygon} />}
          {apexX !== null && (
            <line
              className="bs-eic-apex-line"
              x1={apexX}
              y1={padT}
              x2={apexX}
              y2={padT + plotH}
            />
          )}
          {polylinePoints && <polyline className="bs-eic-trace" points={polylinePoints} />}
          <line className="bs-eic-axis" x1={padL} y1={padT} x2={padL} y2={padT + plotH} />
          <line
            className="bs-eic-axis"
            x1={padL}
            y1={padT + plotH}
            x2={svgW - padR}
            y2={padT + plotH}
          />
          <text className="bs-eic-axis-text" x={padL - 6} y={padT + 8} textAnchor="end">
            {maxIntRaw.toExponential(1)}
          </text>
          <text className="bs-eic-axis-text" x={padL - 6} y={padT + plotH} textAnchor="end">
            0
          </text>
          {rtTicks.map((rt, idx) => (
            <text
              key={idx}
              className="bs-eic-axis-text"
              x={xOf(rt)}
              y={svgH - 8}
              textAnchor="middle"
            >
              {rt.toFixed(1)} min
            </text>
          ))}
        </svg>
      </div>
    </section>
  );
};

/** Moves the point PH1 turns about. PH0 follows, so that the spectrum itself does not change. */
function withPivot(s: SpectraState, pivotPpm: number | undefined): SpectraState {
  const width = Math.abs(s.fullPpmLeft - s.fullPpmRight);
  if (pivotPpm === undefined || !(width > 0)) return s;
  const ph0 = s.ph0Deg + (s.ph1Deg * (s.pivotPpm - pivotPpm)) / width;
  return { ...s, pivotPpm, ph0Deg: ((((ph0 + 180) % 360) + 360) % 360) - 180 };
}

export const App: React.FC = () => {
  const mobileHost = useMemo(() => isOsiMobileHost(), []);
  const desktopRestricted = useMemo(() => isDesktopOnlyRestricted(), []);
  const [viewportWidth, setViewportWidth] = useState<number>(() =>
    typeof window !== "undefined" ? window.innerWidth : 1280,
  );
  const isCompactMobile = mobileHost && viewportWidth < 1024;
  const isPhoneMobile = mobileHost && viewportWidth < 640;

  // Consolidated UI/modal & study/workspace reducers (replaces ~75 legacy useState hooks)
  const {
    ui,
    setMode: setActiveMode,
    setModal,
    toggleModal,
    patchUi,
    updateUi,
    selectTool,
    setExtendedTool,
    pushCliHistory,
  } = useUiStore();
  const {
    studyState,
    patchStudy,
    updateStudy,
    setExperimentalHrms,
  } = useStudyStore();

  const makeModalSetter = useCallback(
    (key: ModalKey) => (next: React.SetStateAction<boolean>) => {
      if (typeof next === "function") toggleModal(key);
      else setModal(key, next);
    },
    [setModal, toggleModal],
  );
  const makeUiSetter = useCallback(
    <K extends keyof Omit<typeof ui, "modals">>(key: K) =>
      (next: React.SetStateAction<(typeof ui)[K]>) => {
        if (typeof next === "function") {
          const fn = next as (prev: (typeof ui)[K]) => (typeof ui)[K];
          updateUi((prev) => ({ [key]: fn(prev[key]) }));
        } else {
          patchUi({ [key]: next });
        }
      },
    [patchUi, updateUi],
  );
  const makeStudySetter = useCallback(
    <K extends keyof typeof studyState>(key: K) =>
      (next: React.SetStateAction<(typeof studyState)[K]>) => {
        if (typeof next === "function") {
          const fn = next as (prev: (typeof studyState)[K]) => (typeof studyState)[K];
          updateStudy((prev) => ({ [key]: fn(prev[key]) }));
        } else {
          patchStudy({ [key]: next });
        }
      },
    [patchStudy, updateStudy],
  );

  // Destructured UI store state & stable setters
  const {
    activeMode,
    printPreviewLock,
    showStudyTree,
    showInspector,
    mobileToolsOpen,
    mobileInspectorOpen,
    modals,
    quickInsertTab,
    hoverKeysEnabled,
    showWarnings,
    focusedWarningId,
    showCipLabels,
    showAtomNumbers,
    dropActive,
    statusMessage,
    activeStyleId,
    activeTool,
    bondPreset,
    ringKind,
    arrowKind,
    shapeTool,
    stampKind,
    activeExtendedTool,
    activeCopyProfile,
    spacePanHeld,
    mechanismCheckBusy,
    cliHistory,
  } = ui;

  const paletteOpen = modals.palette;
  const aiOpen = modals.ai;
  const [aiEverOpened, setAiEverOpened] = useState(false);
  useEffect(() => {
    if (aiOpen || activeMode === "ai") setAiEverOpened(true);
  }, [aiOpen, activeMode]);
  const exportOpen = modals.export;
  const guideOpen = modals.guide;
  const updateOpen = modals.update;
  const quickInsertOpen = modals.quickInsert;
  const examplesOpen = modals.examples;
  const stoichModalOpen = modals.stoich;
  const conformer3dOpen = modals.conformer3d;
  const tlcOpen = modals.tlc;
  const siOpen = modals.si;
  const batchNmrOpen = modals.batchNmr;
  const helmOpen = modals.helm;
  const dftGiaoOpen = modals.dftGiao;
  const adductomicsOpen = modals.adductomics;
  const caseVerifyOpen = modals.caseVerify;

  const setPrintPreviewLock = useMemo(() => makeUiSetter("printPreviewLock"), [makeUiSetter]);
  const setShowStudyTree = useMemo(() => makeUiSetter("showStudyTree"), [makeUiSetter]);
  const setShowInspector = useMemo(() => makeUiSetter("showInspector"), [makeUiSetter]);
  const setMobileToolsOpen = useMemo(() => makeUiSetter("mobileToolsOpen"), [makeUiSetter]);
  const setMobileInspectorOpen = useMemo(() => makeUiSetter("mobileInspectorOpen"), [makeUiSetter]);
  const setQuickInsertTab = useMemo(() => makeUiSetter("quickInsertTab"), [makeUiSetter]);
  const setHoverKeysEnabled = useMemo(() => makeUiSetter("hoverKeysEnabled"), [makeUiSetter]);
  const setShowWarnings = useMemo(() => makeUiSetter("showWarnings"), [makeUiSetter]);
  const setFocusedWarningId = useMemo(() => makeUiSetter("focusedWarningId"), [makeUiSetter]);
  const setShowCipLabels = useMemo(() => makeUiSetter("showCipLabels"), [makeUiSetter]);
  const setShowAtomNumbers = useMemo(() => makeUiSetter("showAtomNumbers"), [makeUiSetter]);
  const setDropActive = useMemo(() => makeUiSetter("dropActive"), [makeUiSetter]);
  const setStatusMessage = useMemo(() => makeUiSetter("statusMessage"), [makeUiSetter]);
  const setActiveStyleId = useMemo(() => makeUiSetter("activeStyleId"), [makeUiSetter]);
  const setActiveTool = useMemo(() => makeUiSetter("activeTool"), [makeUiSetter]);
  const setActiveCopyProfile = useMemo(() => makeUiSetter("activeCopyProfile"), [makeUiSetter]);
  const setSpacePanHeld = useMemo(() => makeUiSetter("spacePanHeld"), [makeUiSetter]);
  const setMechanismCheckBusy = useMemo(() => makeUiSetter("mechanismCheckBusy"), [makeUiSetter]);

  const setPaletteOpen = useMemo(() => makeModalSetter("palette"), [makeModalSetter]);
  const setAiOpen = useMemo(() => makeModalSetter("ai"), [makeModalSetter]);
  const setExportOpen = useMemo(() => makeModalSetter("export"), [makeModalSetter]);
  const setGuideOpen = useMemo(() => makeModalSetter("guide"), [makeModalSetter]);
  const setUpdateOpen = useMemo(() => makeModalSetter("update"), [makeModalSetter]);
  const setQuickInsertOpen = useMemo(() => makeModalSetter("quickInsert"), [makeModalSetter]);
  const setExamplesOpen = useMemo(() => makeModalSetter("examples"), [makeModalSetter]);
  const setStoichModalOpen = useMemo(() => makeModalSetter("stoich"), [makeModalSetter]);
  const setConformer3dOpen = useMemo(() => makeModalSetter("conformer3d"), [makeModalSetter]);
  const setTlcOpen = useMemo(() => makeModalSetter("tlc"), [makeModalSetter]);
  const setSiOpen = useMemo(() => makeModalSetter("si"), [makeModalSetter]);
  const setBatchNmrOpen = useMemo(() => makeModalSetter("batchNmr"), [makeModalSetter]);
  const setHelmOpen = useMemo(() => makeModalSetter("helm"), [makeModalSetter]);
  const setDftGiaoOpen = useMemo(() => makeModalSetter("dftGiao"), [makeModalSetter]);
  const setAdductomicsOpen = useMemo(() => makeModalSetter("adductomics"), [makeModalSetter]);
  const setCaseVerifyOpen = useMemo(() => makeModalSetter("caseVerify"), [makeModalSetter]);

  // Destructured Study workspace store state & stable setters
  const {
    study,
    dirty,
    unsavedStudySessionId,
    studyResetSeq,
    scene,
    sceneJson,
    properties,
    atomCount,
    selection,
    structureName,
    medchemDescriptors,
    isotopeAdduct,
    isotopePattern,
    stoichTable,
    experimentalHrmsByCompound,
    spectraByCompound,
    activeSpectrumId,
    experiments,
    multiplets,
    assignLinks,
    spectrum2D,
    nmr2Frame,
    crossPeaks2D,
    is2DView,
    selectedCrossPeak2DId,
    hoveredCrossPeak2DId,
    requested2DView,
    correlationArcs,
    joint2DReport,
    contourThreshold,
    contourLevels,
    contourPolarity,
    activeMzmlPath,
    extraInsets,
    integralBiases,
    chromatogramOverlay,
    selectedExternalF2Id,
    selectedExternalF1Id,
    process2DBusy,
    f1FoldingWarnings,
    nusInfo,
    autosaveRecovery,
    recoveryBusy,
    recoveryChecked,
  } = studyState;

  const setStudy = useMemo(() => makeStudySetter("study"), [makeStudySetter]);
  const setDirty = useMemo(() => makeStudySetter("dirty"), [makeStudySetter]);
  const setUnsavedStudySessionId = useMemo(
    () => makeStudySetter("unsavedStudySessionId"),
    [makeStudySetter],
  );
  const setStudyResetSeq = useMemo(() => makeStudySetter("studyResetSeq"), [makeStudySetter]);
  const setScene = useMemo(() => makeStudySetter("scene"), [makeStudySetter]);
  const setSceneJson = useMemo(() => makeStudySetter("sceneJson"), [makeStudySetter]);
  const setProperties = useMemo(() => makeStudySetter("properties"), [makeStudySetter]);
  const setAtomCount = useMemo(() => makeStudySetter("atomCount"), [makeStudySetter]);
  const setSelection = useMemo(() => makeStudySetter("selection"), [makeStudySetter]);
  const setStructureName = useMemo(() => makeStudySetter("structureName"), [makeStudySetter]);
  const setMedchemDescriptors = useMemo(
    () => makeStudySetter("medchemDescriptors"),
    [makeStudySetter],
  );
  const setIsotopeAdduct = useMemo(() => makeStudySetter("isotopeAdduct"), [makeStudySetter]);
  const setIsotopePattern = useMemo(() => makeStudySetter("isotopePattern"), [makeStudySetter]);
  const setStoichTable = useMemo(() => makeStudySetter("stoichTable"), [makeStudySetter]);
  const setSpectraByCompound = useMemo(
    () => makeStudySetter("spectraByCompound"),
    [makeStudySetter],
  );
  const setActiveSpectrumId = useMemo(
    () => makeStudySetter("activeSpectrumId"),
    [makeStudySetter],
  );
  const setExperiments = useMemo(() => makeStudySetter("experiments"), [makeStudySetter]);
  const setMultiplets = useMemo(() => makeStudySetter("multiplets"), [makeStudySetter]);
  const setAssignLinks = useMemo(() => makeStudySetter("assignLinks"), [makeStudySetter]);
  const setSpectrum2D = useMemo(() => makeStudySetter("spectrum2D"), [makeStudySetter]);
  const setNmr2Frame = useMemo(() => makeStudySetter("nmr2Frame"), [makeStudySetter]);
  const setCrossPeaks2D = useMemo(() => makeStudySetter("crossPeaks2D"), [makeStudySetter]);
  const setIs2DView = useMemo(() => makeStudySetter("is2DView"), [makeStudySetter]);
  const setSelectedCrossPeak2DId = useMemo(
    () => makeStudySetter("selectedCrossPeak2DId"),
    [makeStudySetter],
  );
  const setHoveredCrossPeak2DId = useMemo(
    () => makeStudySetter("hoveredCrossPeak2DId"),
    [makeStudySetter],
  );
  const setRequested2DView = useMemo(() => makeStudySetter("requested2DView"), [makeStudySetter]);
  const setCorrelationArcs = useMemo(() => makeStudySetter("correlationArcs"), [makeStudySetter]);
  const setJoint2DReport = useMemo(() => makeStudySetter("joint2DReport"), [makeStudySetter]);
  const setContourThreshold = useMemo(
    () => makeStudySetter("contourThreshold"),
    [makeStudySetter],
  );
  const setContourLevels = useMemo(() => makeStudySetter("contourLevels"), [makeStudySetter]);
  const setContourPolarity = useMemo(() => makeStudySetter("contourPolarity"), [makeStudySetter]);
  const setActiveMzmlPath = useMemo(() => makeStudySetter("activeMzmlPath"), [makeStudySetter]);
  const setAutosaveRecovery = useMemo(
    () => makeStudySetter("autosaveRecovery"),
    [makeStudySetter],
  );
  const setRecoveryBusy = useMemo(() => makeStudySetter("recoveryBusy"), [makeStudySetter]);
  const setRecoveryChecked = useMemo(() => makeStudySetter("recoveryChecked"), [makeStudySetter]);

  const [updateInfo, setUpdateInfo] = useState<UpdateInfo | null>(null);
  const [paneLayout, setPaneLayout] = useState<PaneLayoutPrefs>(readPaneLayoutPrefs);
  const assign2DSplitRef = useRef<HTMLDivElement | null>(null);
  const clampPaneWidths = useCallback(
    (layout: PaneLayoutPrefs, winW: number): PaneLayoutPrefs => {
      const minCanvasPx = 320;
      const toolRailPx = 48;
      const available = Math.max(400, winW - minCanvasPx - toolRailPx);
      let treeWidth = Math.max(160, Math.min(460, Math.round(layout.treeWidth)));
      let inspectorWidth = Math.max(240, Math.min(580, Math.round(layout.inspectorWidth)));
      if (treeWidth + inspectorWidth > available) {
        const overflow = treeWidth + inspectorWidth - available;
        const inspCut = Math.min(overflow, Math.max(0, inspectorWidth - 240));
        inspectorWidth -= inspCut;
        const treeCut = Math.min(overflow - inspCut, Math.max(0, treeWidth - 160));
        treeWidth -= treeCut;
      }
      const lookupDrawerWidth = Math.max(340, Math.min(680, Math.round(layout.lookupDrawerWidth)));
      return { ...layout, treeWidth, inspectorWidth, lookupDrawerWidth };
    },
    [],
  );
  const updatePaneLayout = useCallback(
    (patch: Partial<PaneLayoutPrefs>) => {
      setPaneLayout((prev) => {
        const winW = typeof window !== "undefined" ? window.innerWidth : 1440;
        const next = clampPaneWidths({ ...prev, ...patch }, winW);
        writePaneLayoutPrefs(next);
        return next;
      });
    },
    [clampPaneWidths],
  );
  const [pendingLeave, setPendingLeave] = useState<PendingLeave | null>(null);
  const [leaveBusy, setLeaveBusy] = useState<boolean>(false);
  const [pendingAiPrompt, setPendingAiPrompt] = useState<PendingAiPrompt | null>(null);
  const [injectedAiMessage, setInjectedAiMessage] = useState<InjectedAiMessage | null>(null);

  // Quick-insert & examples transient state
  const [quickInsertResults, setQuickInsertResults] = useState<readonly QuickInsertHit[]>([]);
  const [quickInsertTemplates, setQuickInsertTemplates] = useState<readonly ChemTemplateDto[]>([]);
  const [quickInsertLoading, setQuickInsertLoading] = useState<boolean>(false);
  const [quickInsertError, setQuickInsertError] = useState<string | null>(null);
  const [exampleLoadingId, setExampleLoadingId] = useState<LabExampleId | null>(null);

  // 3D conformer transient state
  const [conformer3d, setConformer3d] = useState<Conformer3DDto | null>(null);
  const [conformerEnsemble, setConformerEnsemble] = useState<ModalConformerEnsembleDto | null>(null);
  const [activeConformerIndex, setActiveConformerIndex] = useState<number>(0);
  const [conformerIncludeH, setConformerIncludeH] = useState<boolean>(true);
  const [conformerBusy, setConformerBusy] = useState<boolean>(false);

  // EIC plot & 1D processing transient state
  const [activeEicPlot, setActiveEicPlot] = useState<ActiveEicPlotState | null>(null);
  const loadedMzmlPathRef = useRef<string | null>(null);
  const dftOverlaySeqRef = useRef<number>(0);
  const conformerEnsembleSmilesRef = useRef<string | null>(null);

  const [pivotPickMode, setPivotPickMode] = useState<boolean>(false);
  const [manualPeakMode, setManualPeakMode] = useState<boolean>(false);
  const [manualPeaks, setManualPeaks] = useState<readonly ManualPeakDto[]>([]);
  const [processingWindow, setProcessingWindow] = useState<ApodizationWindowKind>("EM");
  const [gbParam, setGbParam] = useState<number>(0.15);
  const [ssbParam, setSsbParam] = useState<number>(2.0);
  const [baselineMode, setBaselineMode] = useState<BaselineMode>("auto");
  const [baselineKnotsPpm, setBaselineKnotsPpm] = useState<readonly number[]>([]);
  const baselineKnotsPpmRef = useRef<readonly number[]>(baselineKnotsPpm);
  baselineKnotsPpmRef.current = baselineKnotsPpm;
  const baselineModeRef = useRef<BaselineMode>(baselineMode);
  baselineModeRef.current = baselineMode;
  const autosaveInFlightRef = useRef<boolean>(false);
  const autosaveQueuedRef = useRef<boolean>(false);
  const processingSeqRef = useRef<number>(0);
  const [impurities, setImpurities] = useState<readonly TraceImpurityDto[]>([]);
  const [showImpurityBadges, setShowImpurityBadges] = useState<boolean>(true);
  const [excludeImpuritiesFromIntegration, setExcludeImpuritiesFromIntegration] = useState<boolean>(true);
  const [deconvResult, setDeconvResult] = useState<InspectorDeconvResultDto | null>(null);
  const [deconvOverlay, setDeconvOverlay] = useState<SpectraDeconvOverlay | undefined>(undefined);
  const [deconvRegion, setDeconvRegion] = useState<readonly [number, number] | null>(null);
  const [deconvBusy, setDeconvBusy] = useState<boolean>(false);
  const [qnmrResult, setQnmrResult] = useState<InspectorQnmrResultDto | null>(null);

  const [stackMode, setStackMode] = useState<SpectraStackMode>("single");
  const [stackSpacingPct, setStackSpacingPct] = useState<number>(35);
  const [primaryVisible, setPrimaryVisible] = useState<boolean>(true);
  const [overlayTraces, setOverlayTraces] = useState<readonly OverlayTraceWithTransform[]>([]);
  const [study1DTraces, setStudy1DTraces] = useState<readonly Study1DTraceDto[]>([]);
  const study1DTracesRef = useRef<readonly Study1DTraceDto[]>(study1DTraces);
  study1DTracesRef.current = study1DTraces;
  const study1DTracesSeqRef = useRef<number>(0);
  const [overlayLocked, setOverlayLocked] = useState<boolean>(false);
  const overlayLockedRef = useRef<boolean>(overlayLocked);
  overlayLockedRef.current = overlayLocked;
  const [show2DMarkers, setShow2DMarkers] = useState<boolean>(true);
  const show2DMarkersRef = useRef<boolean>(show2DMarkers);
  show2DMarkersRef.current = show2DMarkers;
  const [autoPick2DOnOpen, setAutoPick2DOnOpen] = useState<boolean>(readAutoPick2DOnOpen);
  const autoPick2DOnOpenRef = useRef<boolean>(autoPick2DOnOpen);
  autoPick2DOnOpenRef.current = autoPick2DOnOpen;
  const [spectraOnlyMode, setSpectraOnlyMode] = useState<boolean>(false);
  const [spectraNavCollapsed, setSpectraNavCollapsed] = useState<boolean>(false);
  const [includeRaw2d, setIncludeRaw2d] = useState<boolean>(readIncludeRaw2d);
  const includeRaw2dRef = useRef<boolean>(includeRaw2d);
  includeRaw2dRef.current = includeRaw2d;
  const [nmrPickerState, setNmrPickerState] = useState<{
    readonly open: boolean;
    readonly sourcePath: string;
    readonly experiments: readonly DiscoveredNmrExperimentDto[];
    readonly busy: boolean;
  }>({ open: false, sourcePath: "", experiments: [], busy: false });
  const [expPreviewOpen, setExpPreviewOpen] = useState<boolean>(false);
  const [kineticsModalOpen, setKineticsModalOpen] = useState<boolean>(false);
  const integralBiasTimerRef = useRef<number | null>(null);
  const manualPeaksRef = useRef<readonly ManualPeakDto[]>(manualPeaks);
  manualPeaksRef.current = manualPeaks;
  const [showPredictedShifts, setShowPredictedShifts] = useState<boolean>(false);
  const [predictedShifts, setPredictedShifts] = useState<readonly PredictedShiftItem[]>([]);
  const [litNmrOverlay, setLitNmrOverlay] = useState<LitNmrOverlaySpecDto | null>(null);
  const [lookupOpen, setLookupOpen] = useState<boolean>(false);
  const [lookupContext, setLookupContext] = useState<OpenLookupInitialContext | null>(null);
  const [lookupPrivacyMode, setLookupPrivacyMode] = useState<LookupPrivacyModeDto>("strict_offline");
  const [showHomeOnStartup, setShowHomeOnStartup] = useState<boolean>(readShowHomeOnStartup);
  const [homeOpen, setHomeOpen] = useState<boolean>(() => !isPhoneMobile && readShowHomeOnStartup());
  const homeOpenRef = useRef<boolean>(homeOpen);
  homeOpenRef.current = homeOpen;
  const activeExtendedToolRef = useRef<ExtendedChemistryTool | null>(activeExtendedTool);
  activeExtendedToolRef.current = activeExtendedTool;
  const lookupSeqRef = useRef<number>(0);
  const [activeMzmlMeta, setActiveMzmlMeta] = useState<{
    readonly name: string;
    readonly pdaAvailable: boolean;
  } | null>(null);
  const [autoAssignSuggestions, setAutoAssignSuggestions] = useState<readonly AutoAssignSuggestion[]>([]);
  const [autoAssignBusy, setAutoAssignBusy] = useState<boolean>(false);
  const [highlightedPredictedAtomId, setHighlightedPredictedAtomId] = useState<string | null>(null);

  const [themePreference, setThemePreference] = useState<ThemePreference>(readThemePreference);
  const [theme, setTheme] = useState<ResolvedTheme>(() => resolveTheme(readThemePreference()));
  const pasteCountRef = useRef<number>(0);

  const [spectra, setSpectra] = useState<ExtendedSpectraState>(INITIAL_SPECTRA_STATE);
  const spectraAcqMeta = useMemo<SpectraAcqMeta>(
    () => ({
      folderName: spectra.folderName ?? null,
      title: spectra.title ?? null,
      pulprog: spectra.pulprog || null,
      d1_s: spectra.d1_s ?? null,
      aq_s: spectra.aq_s ?? null,
      ns: spectra.ns ?? null,
    }),
    [spectra.aq_s, spectra.d1_s, spectra.folderName, spectra.ns, spectra.pulprog, spectra.title],
  );
  const [devFixtures, setDevFixtures] = useState<readonly DevBmrbFixture[]>([]);
  const [runtimeStatus, setRuntimeStatus] = useState<RuntimeStatus | null>(null);
  const capabilities = useMemo(() => getRuntimeCapabilities(runtimeStatus), [runtimeStatus]);
  const [toasts, setToasts] = useState<readonly ToastItem[]>([]);

  const drawRef = useRef<DrawCanvasHandle | null>(null);
  const smilesInputRef = useRef<HTMLInputElement | null>(null);
  const structureCheckRef = useRef<HTMLElement | null>(null);
  const aiPromptSeqRef = useRef<number>(0);
  const selectionRef = useRef<DrawSelection>(EMPTY_SELECTION);
  selectionRef.current = selection;
  const activeStyleRef = useRef<StyleSheetId>(activeStyleId);
  activeStyleRef.current = activeStyleId;
  const dirtyRef = useRef<boolean>(dirty);
  dirtyRef.current = dirty;
  const pendingLeaveRef = useRef<PendingLeave | null>(null);
  pendingLeaveRef.current = pendingLeave;
  const leaveBusyRef = useRef<boolean>(false);
  const leaveDialogRef = useRef<HTMLDivElement | null>(null);
  const [baselineKnotsHidden, setBaselineKnotsHidden] = useState(false);
  const [contourStyle, setContourStyle] = useState<ContourStyle>(readContourStyle);
  const handleChangeContourStyle = useCallback((style: ContourStyle) => {
    setContourStyle(style);
    saveContourStyle(style);
  }, []);
  const [openOptions, setOpenOptions] = useState<SpectrumOpenOptions>(readOpenOptions);
  useEffect(() => {
    // A step that is still being typed waits until it is right.
    const sequence = openOptions.sequence?.filter((s) => describeOpenStep(s).ok) ?? null;
    void setSpectrumOpenOptions({ ...openOptions, sequence }).catch(() => undefined);
    try {
      window.localStorage.setItem(OPEN_OPTIONS_KEY, JSON.stringify(openOptions));
    } catch {
      // Private mode: the choice lasts for this session.
    }
  }, [openOptions]);
  const [studyFiles, setStudyFiles] = useState<readonly StudyFileDto[]>([]);
  const [foldedFileIds, setFoldedFileIds] = useState<ReadonlySet<number>>(() => new Set());
  const perFileTransientRef = useRef<Map<number, PerFileTransientSlice>>(new Map());
  const studyStateRef = useRef(studyState);
  studyStateRef.current = studyState;
  const activeStudyFileId = useMemo(
    () => studyFiles.find((f) => f.active)?.id ?? null,
    [studyFiles],
  );
  const activeStudyFileIdRef = useRef<number | null>(activeStudyFileId);
  if (activeStudyFileId !== null) {
    activeStudyFileIdRef.current = activeStudyFileId;
  }
  const saveNameInputRef = useRef<HTMLInputElement | null>(null);
  const [saveNamePrompt, setSaveNamePrompt] = useState<{
    readonly stem: string;
    readonly done: (name: string | null) => void;
  } | null>(null);
  const prevFocusBeforeLeaveRef = useRef<HTMLElement | null>(null);
  const wasLeaveOpenRef = useRef<boolean>(false);
  const allowCloseRef = useRef<boolean>(false);
  const isotopeAdductRef = useRef<EsiAdduct>(isotopeAdduct);
  isotopeAdductRef.current = isotopeAdduct;
  const isotopeSeqRef = useRef<number>(0);
  const stoichSeqRef = useRef<number>(0);
  const stoichTimerRef = useRef<number | null>(null);
  const skipNextAutoStoichRef = useRef<boolean>(false);
  const spectraLoadSeqRef = useRef<number>(0);
  const multipletsSeqRef = useRef<number>(0);
  const autoAssignSeqRef = useRef<number>(0);
  const showPredictedShiftsRef = useRef<boolean>(showPredictedShifts);
  showPredictedShiftsRef.current = showPredictedShifts;
  const prevCompoundIdRef = useRef<string>(properties.compound_id);
  const quickInsertSearchSeqRef = useRef<number>(0);
  const conformerSeqRef = useRef<number>(0);
  const otherBlockingModalOpen = Boolean(
    pendingLeave ||
      leaveBusy ||
      paletteOpen ||
      exportOpen ||
      guideOpen ||
      updateOpen ||
      examplesOpen ||
      conformer3dOpen ||
      stoichModalOpen ||
      tlcOpen ||
      siOpen ||
      batchNmrOpen ||
      helmOpen ||
      dftGiaoOpen ||
      adductomicsOpen ||
      caseVerifyOpen ||
      expPreviewOpen ||
      kineticsModalOpen ||
      nmrPickerState.open,
  );
  const anyBlockingModalOpen = otherBlockingModalOpen || quickInsertOpen;
  const otherBlockingModalOpenRef = useRef<boolean>(false);
  otherBlockingModalOpenRef.current = otherBlockingModalOpen;
  const quickInsertOpenRef = useRef<boolean>(false);
  quickInsertOpenRef.current = quickInsertOpen;
  const anyBlockingModalOpenRef = useRef<boolean>(false);
  anyBlockingModalOpenRef.current = anyBlockingModalOpen;
  const spectra2DSeqRef = useRef<number>(0);
  const last2DViewportRef = useRef<Spectra2DView | null>(null);
  const spectrum2DRef = useRef<Spectrum2DLoadedDto | null>(null);
  spectrum2DRef.current = spectrum2D;
  const contourThresholdRef = useRef<number>(contourThreshold);
  contourThresholdRef.current = contourThreshold;
  const contourLevelsRef = useRef<number>(contourLevels);
  contourLevelsRef.current = contourLevels;
  const contourPolarityRef = useRef<ContourPolarityMode>(contourPolarity);
  contourPolarityRef.current = contourPolarity;
  const pivotPickModeRef = useRef<boolean>(pivotPickMode);
  pivotPickModeRef.current = pivotPickMode;
  const pivotCommitTimerRef = useRef<number | null>(null);
  const showCipLabelsRef = useRef<boolean>(showCipLabels);
  showCipLabelsRef.current = showCipLabels;
  const showAtomNumbersRef = useRef<boolean>(showAtomNumbers);
  showAtomNumbersRef.current = showAtomNumbers;
  const sceneJsonRef = useRef<SceneJson | null>(sceneJson);
  sceneJsonRef.current = sceneJson;
  const excludeImpuritiesRef = useRef<boolean>(excludeImpuritiesFromIntegration);
  excludeImpuritiesRef.current = excludeImpuritiesFromIntegration;
  const is2DViewRef = useRef<boolean>(is2DView);
  is2DViewRef.current = is2DView;
  /** Text and drawing edits sent to the engine but not answered yet; each resolves to "it landed". */
  const pendingEditsRef = useRef<Set<Promise<boolean>>>(new Set());
  const spectraRef = useRef<SpectraState>(spectra);
  spectraRef.current = spectra;
  const multipletsRef = useRef<readonly MultipletDto[]>(multiplets);
  multipletsRef.current = multiplets;
  const devFixturesRef = useRef<readonly DevBmrbFixture[]>(devFixtures);
  devFixturesRef.current = devFixtures;
  const hoverKeysRef = useRef<boolean>(hoverKeysEnabled);
  hoverKeysRef.current = hoverKeysEnabled;
  const editSeqRef = useRef<number>(0);
  const sceneSeqRef = useRef<number>(0);
  const spacePanHeldRef = useRef<boolean>(false);
  const spacePanDraggedRef = useRef<boolean>(false);
  const toastSeqRef = useRef<number>(0);
  const activeToolRef = useRef<DrawToolId>(activeTool);
  activeToolRef.current = activeTool;
  const activeModeRef = useRef<AppMode>(activeMode);
  activeModeRef.current = activeMode;
  const prevPencilToolRef = useRef<DrawToolId>("bond");
  const osiPendingConsumedRef = useRef<boolean>(false);

  // Mark document root for OSI mobile host & track responsive viewport breakpoints
  useEffect(() => {
    initOsiMobileDocument("bondsmith");
    if (!mobileHost) return;
    const onResize = (): void => {
      setViewportWidth(window.innerWidth);
    };
    window.addEventListener("resize", onResize);
    return () => window.removeEventListener("resize", onResize);
  }, [mobileHost]);

  // Track last non-eraser tool for Apple Pencil double-tap toggling
  useEffect(() => {
    if (activeTool !== "eraser") {
      prevPencilToolRef.current = activeTool;
    }
  }, [activeTool]);

  // Close mobile overlay sheets when widening back to iPad Landscape (>=1024px)
  useEffect(() => {
    if (!isCompactMobile) {
      setMobileToolsOpen(false);
      setMobileInspectorOpen(false);
    }
  }, [isCompactMobile]);

  // ------------------------------------------------------------------ toasts
  const toast = useCallback((kind: ToastKind, text: string) => {
    toastSeqRef.current += 1;
    const id = toastSeqRef.current;
    setStatusMessage(text);
    setToasts((prev) => [...prev.slice(-3), { id, kind, text }]);
    window.setTimeout(() => setToasts((prev) => prev.filter((t) => t.id !== id)), kind === "error" ? 6500 : 3200);
  }, []);

  // ------------------------------------------------------------------ theme
  useEffect(() => {
    applyThemeToDocument(theme);
  }, [theme]);

  useEffect(() => {
    if (themePreference !== "system" || typeof window.matchMedia !== "function") return;
    const mq = window.matchMedia("(prefers-color-scheme: dark)");
    const onChange = (): void => setTheme(systemTheme());
    mq.addEventListener("change", onChange);
    return () => mq.removeEventListener("change", onChange);
  }, [themePreference]);

  const handleToggleTheme = useCallback(
    (followSystem: boolean) => {
      const nextPref: ThemePreference = followSystem ? "system" : theme === "dark" ? "light" : "dark";
      saveThemePreference(nextPref);
      setThemePreference(nextPref);
      const resolved = resolveTheme(nextPref);
      setTheme(resolved);
      toast("info", nextPref === "system" ? `Appearance follows macOS (${resolved})` : `${resolved === "dark" ? "Dark" : "Light"} appearance`);
    },
    [theme, toast],
  );

  const handleToggleHoverKeys = useCallback(() => {
    setHoverKeysEnabled((prev) => {
      const next = !prev;
      saveHoverKeysPreference(next);
      toast("info", next ? "Hover keys enabled on atoms & bonds" : "Hover keys paused (tool keys only)");
      return next;
    });
  }, [toast]);

  const activeWarnings: readonly StructureWarningDto[] = properties.warnings ?? [];
  const activeWarningsRef = useRef<readonly StructureWarningDto[]>(activeWarnings);
  activeWarningsRef.current = activeWarnings;
  const propertiesRef = useRef<CompoundPropertiesDto>(properties);
  propertiesRef.current = properties;

  useEffect(() => {
    if (focusedWarningId && !activeWarnings.some((w) => w.id === focusedWarningId)) {
      setFocusedWarningId(null);
    }
  }, [activeWarnings, focusedWarningId]);

  const handleToggleWarnings = useCallback(() => {
    setShowWarnings((prev) => {
      const next = !prev;
      toast("info", next ? "Structure Check overlay enabled" : "Structure Check overlay hidden");
      return next;
    });
  }, [toast]);

  const handleFocusStructureCheck = useCallback(() => {
    setShowInspector(true);
    window.setTimeout(() => {
      structureCheckRef.current?.scrollIntoView({ behavior: "smooth", block: "nearest" });
    }, 40);
  }, []);

  const handleFocusWarning = useCallback((warning: StructureWarningDto) => {
    setShowWarnings(true);
    setFocusedWarningId(warning.id);
    drawRef.current?.focusWarning(warning);
  }, []);

  const handleAskAiAboutWarning = useCallback((warning?: StructureWarningDto) => {
    const p = propertiesRef.current;
    const prompt = buildStructureReviewPrompt(
      {
        label: p.label,
        smiles: p.smiles,
        formula: p.formula,
        cipLabels: p.cip_labels,
        warnings: activeWarningsRef.current,
      },
      warning,
    );
    aiPromptSeqRef.current += 1;
    setPendingAiPrompt({
      id: aiPromptSeqRef.current,
      prompt,
      focusProvidersIfUnready: true,
    });
    if (activeModeRef.current !== "ai") {
      setAiOpen(true);
    }
  }, []);

  const handleToggleShowHomeOnStartup = useCallback((next: boolean) => {
    setShowHomeOnStartup(next);
    writeShowHomeOnStartup(next);
  }, []);

  // ------------------------------------------------------------------ scene + study
  const refreshScene = useCallback(async (styleId?: StyleSheetId) => {
    sceneSeqRef.current += 1;
    const seq = sceneSeqRef.current;
    const [{ scene: decoded, ipcMs }, json] = await Promise.all([
      fetchDisplaySceneBinary(styleId ?? activeStyleRef.current),
      fetchSceneJson(),
    ]);
    if (seq !== sceneSeqRef.current) return;
    setScene(decoded);
    setSceneJson(json);
    setEphemeralIpcTiming(ipcMs);
  }, []);

  const refreshMultipletsAndLinks = useCallback(async () => {
    multipletsSeqRef.current += 1;
    const seq = multipletsSeqRef.current;
    const [m, l] = await Promise.all([spectraGetMultiplets(), assignListLinks()]);
    if (seq !== multipletsSeqRef.current) return;
    setMultiplets(m);
    setAssignLinks(l);
  }, []);

  const invalidateAutoAssign = useCallback(() => {
    autoAssignSeqRef.current += 1;
    setAutoAssignSuggestions([]);
    setAutoAssignBusy(false);
  }, []);

  const resetTransientWorkspaceForNewStudy = useCallback(() => {
    spectraLoadSeqRef.current += 1;
    spectra2DSeqRef.current += 1;
    processingSeqRef.current += 1;
    conformerSeqRef.current += 1;
    stoichSeqRef.current += 1;
    if (stoichTimerRef.current !== null) {
      window.clearTimeout(stoichTimerRef.current);
      stoichTimerRef.current = null;
    }
    if (pivotCommitTimerRef.current !== null) {
      window.clearTimeout(pivotCommitTimerRef.current);
      pivotCommitTimerRef.current = null;
    }
    invalidateAutoAssign();
    if (!overlayLockedRef.current) {
      setOverlayTraces([]);
      setStackMode("single");
    }
    setPrimaryVisible(true);
    setConformer3dOpen(false);
    setConformer3d(null);
    setConformerEnsemble(null);
    setActiveConformerIndex(0);
    setConformerBusy(false);
    setStoichTable(null);
    setStoichModalOpen(false);
    setHighlightedPredictedAtomId(null);
    setSpectrum2D(null);
    setNmr2Frame(null);
    setCrossPeaks2D([]);
    setIs2DView(false);
    setSelectedCrossPeak2DId(null);
    setHoveredCrossPeak2DId(null);
    setRequested2DView(null);
    setCorrelationArcs([]);
    setJoint2DReport(null);
    setContourThreshold(1.0);
    setPivotPickMode(false);
    setManualPeakMode(false);
    setManualPeaks([]);
    setUnsavedStudySessionId(createUnsavedStudySessionId());
    setStudyResetSeq((seq) => seq + 1);
    setBaselineMode("auto");
    setBaselineKnotsPpm([]);
    setImpurities([]);
    setDeconvResult(null);
    setDeconvOverlay(undefined);
    setDeconvBusy(false);
    setQnmrResult(null);
    setActiveSpectrumId(undefined);
    setDftGiaoOpen(false);
    setAdductomicsOpen(false);
    setCaseVerifyOpen(false);
    setActiveMzmlPath(null);
    setActiveEicPlot(null);
    setLitNmrOverlay(null);
    setActiveMzmlMeta(null);
    patchStudy({
      ...EMPTY_PER_FILE_TRANSIENT,
      lastMzmlSummary: null,
      selectedExternalF2Id: null,
      selectedExternalF1Id: null,
      f1FoldingWarnings: [],
      nusInfo: null,
    });
    loadedMzmlPathRef.current = null;
    conformerEnsembleSmilesRef.current = null;
    last2DViewportRef.current = null;
    if (!showPredictedShiftsRef.current) {
      setPredictedShifts([]);
    }
  }, [invalidateAutoAssign, patchStudy]);

  useEffect(() => {
    return () => {
      if (stoichTimerRef.current !== null) {
        window.clearTimeout(stoichTimerRef.current);
        stoichTimerRef.current = null;
      }
      if (pivotCommitTimerRef.current !== null) {
        window.clearTimeout(pivotCommitTimerRef.current);
        pivotCommitTimerRef.current = null;
      }
      if (integralBiasTimerRef.current !== null) {
        window.clearTimeout(integralBiasTimerRef.current);
        integralBiasTimerRef.current = null;
      }
    };
  }, []);

  const refreshStudy1DTraces = useCallback(async (): Promise<readonly Study1DTraceDto[]> => {
    study1DTracesSeqRef.current += 1;
    const seq = study1DTracesSeqRef.current;
    try {
      const list = await spectraGetStudy1DTraces(2048);
      if (seq === study1DTracesSeqRef.current && Array.isArray(list)) {
        setStudy1DTraces(list);
        study1DTracesRef.current = list;
        return list;
      }
    } catch {
      // Non-fatal when no study spectra are loaded yet
    }
    return study1DTracesRef.current;
  }, []);

  useEffect(() => {
    void refreshStudy1DTraces();
  }, [refreshStudy1DTraces, study?.active_id, spectra.loadedFolder, spectra.recipeVersion]);

  const applyStudy = useCallback(
    (next: StudyState, syncSpectra = false) => {
      processingSeqRef.current += 1;
      setStudy(next);
      setProperties(next.properties);
      if (typeof next.dirty === "boolean") setDirty(next.dirty);
      const sid = next.properties.active_style_id;
      if (sid && sid !== activeStyleRef.current) {
        setActiveStyleId(sid);
        activeStyleRef.current = sid;
      }
      const active = next.compounds.find((c) => c.active);
      if (active) setAtomCount(active.atoms);
      if (next.spectra_by_compound && typeof next.spectra_by_compound === "object") {
        const hydrated: Record<string, readonly CompoundSpectrumBadge[]> = {};
        let foundActiveSpecId: string | undefined;
        for (const [cid, list] of Object.entries(next.spectra_by_compound)) {
          if (!Array.isArray(list)) continue;
          hydrated[cid] = list.map(spectrumSummaryToBadge);
          if (cid === next.active_id) {
            const activeItem = list.find((item) => item.active);
            if (activeItem) foundActiveSpecId = activeItem.id;
          }
        }
        setSpectraByCompound((prev) => ({ ...prev, ...hydrated }));
        if (foundActiveSpecId) {
          setActiveSpectrumId(foundActiveSpecId);
        }
      }
      if (syncSpectra && next.spectra !== undefined) {
        spectraLoadSeqRef.current += 1;
        if (next.spectra) {
          setSpectra((prev) => spectraPatchFromLoaded(next.spectra!, prev));
          setManualPeaks(
            Array.isArray(next.spectra.manual_peaks) ? [...next.spectra.manual_peaks] : [],
          );
          const nextKnots = Array.isArray(next.spectra.manual_baseline_knots_ppm)
            ? [...next.spectra.manual_baseline_knots_ppm]
            : [];
          setBaselineKnotsPpm(nextKnots);
          setBaselineMode(
            nextKnots.length > 0 && !next.spectra.arpls_enabled ? "spline_knots" : "auto",
          );
        } else {
          setSpectra((prev) => ({
            ...INITIAL_SPECTRA_STATE,
            recipeVersion: prev.recipeVersion + 1,
          }));
          setManualPeaks([]);
          setBaselineKnotsPpm([]);
          setBaselineMode("auto");
        }
        void refreshMultipletsAndLinks();
      }
    },
    [refreshMultipletsAndLinks],
  );

  const scheduleRdkitRefresh = useCallback(() => {
    editSeqRef.current += 1;
    const seq = editSeqRef.current;
    void refreshProperties()
      .then((p) => {
        if (p && seq === editSeqRef.current) setProperties(p);
      })
      .catch(() => undefined);
  }, []);

  const syncAfterChange = useCallback(async () => {
    await refreshScene();
    const st = await getStudyState();
    if (st) applyStudy(st);
    scheduleRdkitRefresh();
  }, [applyStudy, refreshScene, scheduleRdkitRefresh]);

  // Sync canvas selection to AI backend whenever selection changes
  useEffect(() => {
    const ids = [
      ...selection.atoms,
      ...selection.bonds,
      ...selection.arrows,
      ...selection.texts,
      ...selection.shapes,
      ...selection.stamps,
    ];
    void aiUpdateSelection(ids);
  }, [selection]);

  const refreshCompoundSpectraFor = useCallback(async (compoundId?: string | null) => {
    const cid = compoundId ?? study?.active_id ?? propertiesRef.current.compound_id;
    if (!cid) return;
    try {
      const list: readonly CompoundSpectrumSummaryDto[] = await listCompoundSpectra(cid);
      const badges: CompoundSpectrumBadge[] = list.map(spectrumSummaryToBadge);
      setSpectraByCompound((prev) => ({ ...prev, [cid]: badges }));
      const activeEntry = list.find((s) => s.active);
      if (activeEntry) {
        // Follow the engine for the open compound, so a newly loaded spectrum is highlighted.
        const isOpenCompound = cid === (study?.active_id ?? propertiesRef.current.compound_id);
        setActiveSpectrumId((cur) => (isOpenCompound ? activeEntry.id : (cur ?? activeEntry.id)));
      }
      const lcmsEntry = list.find((s) => s.dimension === "lcms" && s.source_path);
      if (lcmsEntry?.source_path) {
        setActiveMzmlPath((cur) => cur ?? lcmsEntry.source_path ?? null);
      }
    } catch {
      // Non-fatal in minimal hosts
    }
  }, [study?.active_id]);

  /** Settles once the start-up study is in place: a file given at launch must open after it, or it is wiped. */
  const startedRef = useRef<Promise<void>>(Promise.resolve());
  useEffect(() => {
    void getRuntimeStatus().then((status) => {
      setRuntimeStatus(status);
      if (status.linux_guard.notice) setStatusMessage(status.linux_guard.notice);
    });
    void listDevBmrbFixtures().then(setDevFixtures).catch(() => undefined);
    startedRef.current = getStudyState().then(async (st) => {
      if (st && (st.document_path || st.dirty)) {
        if (st.document_path) {
          setStudyResetSeq((seq) => seq + 1);
        }
        applyStudy(st, true);
        void refreshScene(st.properties.active_style_id || "acs_journal_14_4pt");
        void refreshCompoundSpectraFor(st.active_id);
        return;
      }
      // Clean empty startup: zero preloaded aspirin structure, zero preloaded sample spectrum.
      try {
        const emptySt = await studyNewEmpty();
        applyStudy(emptySt, true);
        setDirty(false);
        await refreshScene(emptySt.properties.active_style_id || "acs_journal_14_4pt");
        void refreshCompoundSpectraFor(emptySt.active_id);
      } catch {
        void refreshScene("acs_journal_14_4pt");
        if (st) {
          applyStudy(st, true);
          void refreshCompoundSpectraFor(st.active_id);
        }
      }
    }).catch(() => undefined);
    void documentIsDirty().then((d) => {
      if (d) setDirty(true);
    });
    void checkAutosaveRecovery()
      .then((info) => {
        if (info?.has_recovery === true) {
          setAutosaveRecovery(info);
        }
      })
      .catch(() => undefined)
      .finally(() => {
        setRecoveryChecked(true);
      });
    if (isTauriRuntime()) scheduleRdkitRefresh();
  }, [applyStudy, refreshCompoundSpectraFor, refreshScene, scheduleRdkitRefresh]);

  useEffect(() => {
    if (study?.active_id) {
      void refreshCompoundSpectraFor(study.active_id);
    }
  }, [study?.active_id, spectra.loadedFolder, spectrum2D?.id, refreshCompoundSpectraFor]);

  const autosaveRecoveryPendingRef = useRef<boolean>(false);
  autosaveRecoveryPendingRef.current = !recoveryChecked || Boolean(autosaveRecovery?.has_recovery);

  // Debounced desktop crash-recovery autosave writer whenever the study is dirty.
  // Never fires while a crash-recovery decision is pending or before startup check completes,
  // and coalesces in-flight writes so a clean save cannot be resurrected by a queued snapshot.
  useEffect(() => {
    if (!dirty || !isDesktopNativeRuntime() || !recoveryChecked || autosaveRecovery?.has_recovery) {
      autosaveQueuedRef.current = false;
      return;
    }
    const triggerAutosave = (): void => {
      if (!dirtyRef.current || autosaveRecoveryPendingRef.current) return;
      if (autosaveInFlightRef.current) {
        autosaveQueuedRef.current = true;
        return;
      }
      autosaveInFlightRef.current = true;
      autosaveQueuedRef.current = false;
      void writeAutosaveSnapshot()
        .catch(() => undefined)
        .finally(() => {
          autosaveInFlightRef.current = false;
          if (autosaveQueuedRef.current && dirtyRef.current && !autosaveRecoveryPendingRef.current) {
            autosaveQueuedRef.current = false;
            triggerAutosave();
          }
        });
    };
    const timer = window.setTimeout(triggerAutosave, 2500);
    return () => {
      window.clearTimeout(timer);
    };
  }, [
    dirty,
    recoveryChecked,
    autosaveRecovery?.has_recovery,
    properties,
    atomCount,
    spectra.recipeVersion,
    multiplets,
    manualPeaks,
    baselineKnotsPpm,
    assignLinks,
    study?.compounds,
  ]);

  /**
   * Applies text still being typed, so saving includes it and the unsaved check sees it. Resolves
   * `false` when the engine refuses it; the caller should then stop, not lose it.
   */
  const settleDrafts = useCallback(async (): Promise<boolean> => {
    let landed = (await drawRef.current?.commitDraft()) ?? true;
    // Side-panel fields commit on blur, which neither a shortcut nor closing the window triggers.
    const field = document.activeElement;
    if (landed && field instanceof HTMLElement && isEditableElement(field) && !field.closest(".label-editor")) {
      field.blur();
      field.focus({ preventScroll: true });
    }
    for (const ok of await Promise.all(pendingEditsRef.current)) landed &&= ok;
    if (!landed) toast("error", "The text you are typing could not be added. Change it, or press Esc to drop it, then try again.");
    return landed;
  }, [toast]);

  /** True when nothing would be lost. Otherwise raises the unsaved-changes prompt for `leave`. */
  const otherFileDirtyRef = useRef(false);
  otherFileDirtyRef.current = studyFiles.some((f) => f.dirty && !f.active);
  const switchStudyFileRef = useRef<(id: number) => Promise<boolean>>(async () => false);
  const canLeave = useCallback(
    async (leave: PendingLeave): Promise<boolean> => {
      if (leaveBusyRef.current) return false;
      if (!(await settleDrafts())) return false;
      if (leaveBusyRef.current) return false;
      // The engine can be dirty before React hears about it, so ask it too.
      if (!dirtyRef.current && !(await documentIsDirty())) {
        if (leave.kind !== "close" && leave.kind !== "hub") return true;
        const unsaved = (await getStudyFiles().catch(() => [])).find((f) => f.dirty);
        if (!unsaved) return true;
        // Show the file the question is about.
        await switchStudyFileRef.current(unsaved.id);
      }
      if (leaveBusyRef.current) return false;
      setPendingLeave(leave);
      return false;
    },
    [settleDrafts],
  );

  // Non-blocking in-app unsaved-changes close guard on native window close (desktop only)
  useEffect(() => {
    if (!hasNativeBondSmithPlugin() || mobileHost) return;
    let disposed = false;
    let unlisten: (() => void) | null = null;
    try {
      void getCurrentWindow()
        .onCloseRequested(async (event) => {
          // Tauri waits for this handler before it closes the window.
          if (!allowCloseRef.current && !(await canLeave({ kind: "close" }))) event.preventDefault();
        })
        .then((fn) => {
          if (disposed) fn();
          else unlisten = fn;
        })
        .catch(() => undefined);
    } catch {
      // Non-fatal in headless mock
    }
    return () => {
      disposed = true;
      unlisten?.();
    };
  }, [canLeave]);

  // Save & restore focus around the unsaved-changes dialog.
  useEffect(() => {
    const isOpen = pendingLeave !== null;
    if (isOpen && !wasLeaveOpenRef.current) {
      prevFocusBeforeLeaveRef.current =
        document.activeElement instanceof HTMLElement ? document.activeElement : null;
    } else if (!isOpen && wasLeaveOpenRef.current) {
      const prev = prevFocusBeforeLeaveRef.current;
      prevFocusBeforeLeaveRef.current = null;
      if (prev && prev.isConnected) {
        prev.focus({ preventScroll: true });
      }
    }
    wasLeaveOpenRef.current = isOpen;
  }, [pendingLeave]);

  // Registered once on mount (first capture listener on window) so Esc + Tab trap always take
  // precedence over any underlying modal's window capture listener.
  useEffect(() => {
    const onKey = (e: KeyboardEvent): void => {
      if (!pendingLeaveRef.current && !leaveBusyRef.current) return;
      // Keep canvas shortcuts (Delete, Space-pan, tool keys) from reaching the drawing behind the
      // prompt or during an active async leave transition.
      e.stopPropagation();
      if (!pendingLeaveRef.current) {
        e.preventDefault();
        e.stopImmediatePropagation();
        return;
      }
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopImmediatePropagation();
        if (!leaveBusyRef.current) setPendingLeave(null);
        return;
      }
      if (e.key === "Tab") {
        const dialog = leaveDialogRef.current;
        if (!dialog) {
          e.preventDefault();
          return;
        }
        const focusables = Array.from(
          dialog.querySelectorAll<HTMLElement>(
            'button, [href], input, select, textarea, [tabindex]:not([tabindex="-1"])',
          ),
        ).filter((el) => !el.hasAttribute("disabled") && el.offsetParent !== null);
        if (focusables.length === 0) {
          e.preventDefault();
          return;
        }
        const first = focusables[0]!;
        const last = focusables[focusables.length - 1]!;
        const active = document.activeElement as HTMLElement | null;
        if (!active || !dialog.contains(active)) {
          e.preventDefault();
          (e.shiftKey ? last : first).focus();
        } else if (e.shiftKey && active === first) {
          e.preventDefault();
          last.focus();
        } else if (!e.shiftKey && active === last) {
          e.preventDefault();
          first.focus();
        }
        return;
      }
      if (leaveBusyRef.current && (e.key === "Enter" || e.key === " ")) {
        e.preventDefault();
      }
    };
    window.addEventListener("keydown", onKey, true);
    return () => window.removeEventListener("keydown", onKey, true);
  }, []);

  // Reloading or closing the tab in a browser. (Safari on iPadOS may not ask.)
  useEffect(() => {
    if (hasNativeBondSmithPlugin()) return;
    const onBeforeUnload = (e: BeforeUnloadEvent): void => {
      if ((dirtyRef.current || otherFileDirtyRef.current) && !allowCloseRef.current) e.preventDefault();
    };
    window.addEventListener("beforeunload", onBeforeUnload);
    return () => window.removeEventListener("beforeunload", onBeforeUnload);
  }, []);

  const appVersion = runtimeStatus?.version ?? APP_VERSION_FALLBACK;
  const appVersionRef = useRef<string>(appVersion);
  appVersionRef.current = appVersion;
  const zeroEgressRef = useRef<boolean>(false);
  zeroEgressRef.current = runtimeStatus?.capabilities?.zero_egress_policy === true;

  useEffect(() => {
    if (
      mobileHost ||
      !hasNativeBondSmithPlugin() ||
      !readAutoCheckUpdates() ||
      !shouldRunDailyAutoUpdateCheck()
    ) {
      return;
    }
    let cancelled = false;
    const timer = window.setTimeout(() => {
      if (cancelled || zeroEgressRef.current) return;
      recordAutoUpdateCheck();
      void appCheckUpdate(appVersionRef.current)
        .then((info) => {
          if (!cancelled && info.update_available === true) setUpdateInfo(info);
        })
        .catch(() => undefined);
    }, 2500);
    return () => {
      cancelled = true;
      window.clearTimeout(timer);
    };
  }, [mobileHost]);

  const openUpdates = useCallback(() => {
    if (mobileHost) return;
    setUpdateOpen(true);
    recordAutoUpdateCheck();
    void appCheckUpdate(appVersionRef.current).then(setUpdateInfo).catch(() => undefined);
  }, [mobileHost]);

  const afterEdit = useCallback(
    async (receipt: EditReceipt) => {
      if (!receipt.ok) {
        setStatusMessage(receipt.message);
        return;
      }
      setDirty(true);
      editSeqRef.current += 1;
      const sid = receipt.properties.active_style_id;
      if (sid && sid !== activeStyleRef.current) {
        setActiveStyleId(sid);
        activeStyleRef.current = sid;
      }
      setProperties(receipt.properties);
      setAtomCount(receipt.atoms);
      setStatusMessage(receipt.message);
      if (
        conformerEnsembleSmilesRef.current !== null &&
        receipt.properties.smiles !== conformerEnsembleSmilesRef.current
      ) {
        setConformerEnsemble(null);
        conformerEnsembleSmilesRef.current = null;
      }
      invalidateAutoAssign();
      await syncAfterChange();
    },
    [invalidateAutoAssign, syncAfterChange],
  );

  const applyEdit = useCallback(
    async (op: DrawOp): Promise<boolean> => {
      let landed = false;
      try {
        const receipt = await applyDrawEdit(op);
        landed = receipt.ok;
        if (!KEEP_SELECTION_OPS.has(op.op)) drawRef.current?.clearSelection();
        await afterEdit(receipt);
        if (SELECT_CREATED_OPS.has(op.op) && receipt.created) {
          drawRef.current?.setSelection(fromSchemeSelection(receipt.created));
        }
      } catch (err) {
        toast("error", errorText(err));
      }
      return landed;
    },
    [afterEdit, toast],
  );

  /** Resolves `false` when the engine refused the edit. */
  const runEdit = useCallback(
    (op: DrawOp): Promise<boolean> => {
      const prevBondIds =
        (op.op === "bond_from_atom" || op.op === "bond_at_point") &&
        (activeExtendedToolRef.current === "wavy" ||
          activeExtendedToolRef.current === "front_undercut" ||
          activeExtendedToolRef.current === "dative")
          ? new Set((sceneJsonRef.current?.bonds ?? []).map((b) => b.id))
          : null;
      const extAtStart = activeExtendedToolRef.current;
      const edit = applyEdit(op).then(async (ok) => {
        if (
          ok &&
          prevBondIds &&
          (extAtStart === "wavy" || extAtStart === "front_undercut" || extAtStart === "dative")
        ) {
          const addedBond = (sceneJsonRef.current?.bonds ?? []).find(
            (b) => !prevBondIds.has(b.id),
          );
          if (addedBond) {
            const styleAct =
              extAtStart === "dative"
                ? "bond.set_style.dashed"
                : `bond.set_style.${extAtStart}`;
            try {
              const receipt = await applyDrawAction(styleAct, addedBond.id);
              await afterEdit(receipt);
            } catch {
              // Non-fatal; bond was still created
            }
          }
        }
        return ok;
      });
      pendingEditsRef.current.add(edit);
      void edit.finally(() => pendingEditsRef.current.delete(edit));
      return edit;
    },
    [afterEdit, applyEdit],
  );

  const handleApplyLintFix = useCallback(
    async (warning: StructureWarningDto) => {
      try {
        const receipt = await drawApplyLintFix({
          warningId: warning.id,
          code: warning.code,
          atomIds: warning.atom_ids,
          bondIds: warning.bond_ids,
        });
        await afterEdit(receipt);
        setFocusedWarningId(null);
        toast("ok", receipt.message || `Fixed: ${warning.title} · ⌘Z to undo`);
      } catch (err) {
        toast("error", errorText(err));
      }
    },
    [afterEdit, toast],
  );

  const currentSelection = useCallback(
    (): DrawSelection => drawRef.current?.getSelection() ?? selectionRef.current,
    [],
  );

  const styleSelection = useCallback(
    async (patch: StylePatch): Promise<boolean> => {
      const sel = currentSelection();
      if (selectionCount(sel) === 0) {
        toast("info", "Select an atom, bond, arrow, text box, frame or stamp first");
        return false;
      }
      return runEdit({ op: "set_style", selection: toSchemeSelection(sel), patch });
    },
    [currentSelection, runEdit, toast],
  );

  const shadeRing = useCallback(
    async (fillHex: string) => {
      const sel = currentSelection();
      const bond = sel.bonds[0];
      const atom = sel.atoms[0];
      if (!bond && !atom) {
        toast("info", "Select an atom or bond inside a ring");
        return;
      }
      await runEdit(bond ? { op: "shade_ring", bond_id: bond, fill_hex: fillHex } : { op: "shade_ring", atom_id: atom, fill_hex: fillHex });
    },
    [currentSelection, runEdit, toast],
  );

  const alignSelection = useCallback(
    async (mode: AlignMode) => {
      try {
        const receipt = await schemeAlign(toSchemeSelection(currentSelection()), mode);
        await afterEdit(receipt);
      } catch (err) {
        toast("error", errorText(err));
      }
    },
    [afterEdit, currentSelection, toast],
  );

  const duplicateSelection = useCallback(async () => {
    const sel = currentSelection();
    if (selectionCount(sel) === 0) {
      toast("info", "Nothing selected · double-click a molecule, then ⌘D");
      return;
    }
    const off = 14.4;
    await runEdit({ op: "duplicate_selection", selection: toSchemeSelection(sel), dx: off, dy: off });
  }, [currentSelection, runEdit, toast]);

  const copySelectionToCanvas = useCallback(async () => {
    const sel = currentSelection();
    if (selectionCount(sel) === 0) return;
    try {
      await schemeCopySelection(toSchemeSelection(sel));
      pasteCountRef.current = 0;
    } catch {
      // Non-fatal
    }
  }, [currentSelection]);

  const handleSmartPaste = useCallback(
    async (xPt?: number, yPt?: number) => {
      try {
        const pt = xPt !== undefined && yPt !== undefined ? { x: xPt, y: yPt } : getEphemeralSnapshot().cursorWorldPt;
        const receipt = await drawSmartPaste(pt?.x ?? null, pt?.y ?? null);
        drawRef.current?.clearSelection();
        await afterEdit(receipt);
        if (receipt.created) {
          drawRef.current?.setSelection(fromSchemeSelection(receipt.created));
        }
        toast("ok", receipt.message || "Smart pasted · ⌘Z to undo");
      } catch {
        // Fallback to local canvas fragment paste if system clipboard had nothing chemical
        const nextCount = pasteCountRef.current + 1;
        const off = 14.4 * nextCount;
        try {
          const receipt = await applyDrawEdit({ op: "paste_fragment", dx: off, dy: off });
          pasteCountRef.current = nextCount;
          drawRef.current?.clearSelection();
          await afterEdit(receipt);
          if (receipt.created) {
            drawRef.current?.setSelection(fromSchemeSelection(receipt.created));
          }
        } catch (err) {
          toast("error", errorText(err));
        }
      }
    },
    [afterEdit, toast],
  );

  const runAction = useCallback(
    async (action: string, targetId?: string, okToast?: string) => {
      try {
        const receipt = await applyDrawAction(action, targetId);
        await afterEdit(receipt);
        if (action === "history.undo" || action === "history.redo") {
          const st = await getStudyState();
          if (st) applyStudy(st, true);
        }
        if (okToast) toast("ok", okToast);
      } catch (err) {
        toast("error", errorText(err));
      }
    },
    [afterEdit, applyStudy, toast],
  );

  const deleteSelection = useCallback(async () => {
    const sel = drawRef.current?.getSelection() ?? selectionRef.current;
    if (selectionCount(sel) === 0) {
      toast("info", "Nothing selected · ⌘A selects everything");
      return;
    }
    await runEdit({
      op: "delete_selection",
      atom_ids: [...sel.atoms],
      bond_ids: [...sel.bonds],
      arrow_ids: [...sel.arrows],
      text_ids: [...sel.texts],
      shape_ids: [...sel.shapes],
      stamp_ids: [...sel.stamps],
    });
    setSelection(EMPTY_SELECTION);
  }, [runEdit, toast]);

  const clearCanvas = useCallback(async () => {
    if (!(await settleDrafts())) return;
    await runAction("structure.clear", undefined, "Canvas cleared · ⌘Z to undo");
    drawRef.current?.clearSelection();
    setSelection(EMPTY_SELECTION);
  }, [runAction, settleDrafts]);

  const handleChangeStyle = useCallback(
    async (styleId: StyleSheetId) => {
      setActiveStyleId(styleId);
      activeStyleRef.current = styleId;
      try {
        const receipt = await setActiveStyle(styleId);
        setDirty(true);
        await refreshScene(styleId);
        setStatusMessage(receipt.message);
      } catch (err) {
        toast("error", errorText(err));
      }
    },
    [refreshScene, toast],
  );

  const handleSubmitSmiles = useCallback(
    async (smiles: string, replace: boolean) => {
      if (!smiles) {
        toast("info", "Type or paste a SMILES string first (e.g. c1ccc2ccccc2c1)");
        return;
      }
      try {
        if (replace) {
          const nextProps = await loadSmiles(smiles);
          setDirty(true);
          setProperties(nextProps);
          invalidateAutoAssign();
          drawRef.current?.clearSelection();
          setSelection(EMPTY_SELECTION);
          await syncAfterChange();
          drawRef.current?.fitCamera();
          toast("ok", `Loaded ${nextProps.formula}${nextProps.rdkit_ready ? " · 2D coordinates by CoordGen" : ""}`);
        } else {
          const pt = getEphemeralSnapshot().cursorWorldPt;
          const receipt = await drawInsertSmiles(smiles, pt?.x ?? null, pt?.y ?? null);
          await afterEdit(receipt);
          drawRef.current?.fitCamera();
          toast("ok", `Inserted ${receipt.properties.formula || smiles} · ⌘Z to undo`);
        }
      } catch (err) {
        toast("error", `SMILES not loaded: ${errorText(err)}`);
      }
    },
    [afterEdit, invalidateAutoAssign, syncAfterChange, toast],
  );

  // ------------------------------------------------------------------ compounds
  const studyCall = useCallback(
    async (fn: () => Promise<StudyState>, okText: (s: StudyState) => string, markDirty = true) => {
      if (!(await settleDrafts())) return;
      try {
        const next = await fn();
        pasteCountRef.current = 0;
        invalidateAutoAssign();
        applyStudy(next, true);
        if (markDirty && next.dirty === undefined) setDirty(true);
        drawRef.current?.clearSelection();
        setSelection(EMPTY_SELECTION);
        await refreshScene();
        drawRef.current?.fitCamera();
        scheduleRdkitRefresh();
        toast("ok", okText(next));
      } catch (err) {
        toast("error", errorText(err));
      }
    },
    [applyStudy, invalidateAutoAssign, refreshScene, scheduleRdkitRefresh, settleDrafts, toast],
  );

  const handleNewCompound = useCallback(() => {
    setActiveMode("draw");
    void studyCall(newCompound, (s) => {
      const c = s.compounds.find((x) => x.active);
      return `${c?.label ?? "New compound"} · blank canvas ready`;
    });
  }, [studyCall]);

  /** `+ Tab` in Spectra-Only mode: a new group for spectra, without leaving for the Draw view. */
  const handleNewSpectraTab = useCallback(() => {
    void studyCall(newCompound, (s) => `${s.compounds.find((c) => c.active)?.label ?? "New tab"} · ready for spectra`);
  }, [studyCall]);

  const handleSelectCompound = useCallback(
    (id: string) => {
      void studyCall(
        () => selectCompound(id),
        (s) => `Switched to ${s.compounds.find((c) => c.active)?.label ?? id}`,
        false,
      );
    },
    [studyCall],
  );

  const handleRenameCompound = useCallback(
    (id: string, label: string) => {
      void studyCall(() => renameCompound(id, label), () => `Renamed to “${label}”`);
    },
    [studyCall],
  );

  const handleDuplicateCompound = useCallback(
    (id: string) => {
      void studyCall(() => duplicateCompound(id), (s) => `Duplicated as ${s.compounds.find((c) => c.active)?.label ?? "copy"}`);
    },
    [studyCall],
  );

  const handleDeleteCompound = useCallback(
    (id: string) => {
      const victim = study?.compounds.find((c: CompoundSummary) => c.id === id);
      void studyCall(() => deleteCompound(id), () => `Deleted ${victim?.label ?? id}`);
    },
    [study, studyCall],
  );

  const handleInsertSample = useCallback(
    async (sample: SampleStructure) => {
      if (!(await settleDrafts())) return;
      setActiveMode("draw");
      let createdId: string | null = null;
      try {
        const created = await newCompound();
        createdId = created.active_id;
        await loadSmiles(sample.smiles);
        const renamed = await renameCompound(createdId, sample.label);
        invalidateAutoAssign();
        applyStudy(renamed, true);
        setDirty(true);
        drawRef.current?.clearSelection();
        await refreshScene();
        drawRef.current?.fitCamera();
        scheduleRdkitRefresh();
        toast("ok", `Added ${sample.label} as a new compound`);
      } catch (err) {
        if (createdId) {
          void deleteCompound(createdId)
            .then((st) => {
              applyStudy(st);
              return refreshScene();
            })
            .catch(() => undefined);
        }
        toast("error", errorText(err));
      }
    },
    [applyStudy, invalidateAutoAssign, refreshScene, scheduleRdkitRefresh, settleDrafts, toast],
  );

  const handleInsertScheme = useCallback(
    async (templateId: SchemeTemplateInfo["id"]) => {
      if (!(await settleDrafts())) return;
      setActiveMode("draw");
      const info = SCHEME_TEMPLATES.find((t) => t.id === templateId);
      try {
        const st = await schemeInsertTemplate(templateId);
        invalidateAutoAssign();
        applyStudy(st, true);
        setDirty(true);
        drawRef.current?.clearSelection();
        await refreshScene();
        drawRef.current?.fitCamera();
        scheduleRdkitRefresh();
        setActiveTool("select");
        toast("ok", `Inserted ${info?.label ?? templateId} scheme`);
      } catch (err) {
        toast("error", errorText(err));
      }
    },
    [applyStudy, invalidateAutoAssign, refreshScene, scheduleRdkitRefresh, settleDrafts, toast],
  );

  // ------------------------------------------------------------------ files & export
  const handleToggleIncludeRaw2d = useCallback((next: boolean) => {
    setIncludeRaw2d(next);
    includeRaw2dRef.current = next;
    try {
      window.localStorage.setItem(INCLUDE_RAW_2D_STORAGE_KEY, next ? "true" : "false");
    } catch {
      // Non-fatal storage error
    }
  }, []);

  const handleSave = useCallback(
    async (saveAs: boolean): Promise<boolean> => {
      if (!(await settleDrafts())) return false;
      try {
        const outcome = await saveStudyDialog(saveAs, includeRaw2dRef.current);
        if (outcome.cancelled) {
          setStatusMessage(outcome.message);
          return false;
        }
        if (outcome.result) applyStudy(outcome.result);
        // Saving already marked the engine clean. Read the flag back, never clear it here: an edit
        // that landed after the file was written is not in the file.
        setDirty(await documentIsDirty());
        toast("ok", outcome.message);
        return true;
      } catch (err) {
        toast("error", `Save failed: ${errorText(err)}`);
        return false;
      }
    },
    [applyStudy, settleDrafts, toast],
  );

  /** Asks for a file name where there is no native Save dialog; resolves to `null` on cancel. */
  const askCompoundFileName = useCallback(
    (stem: string) =>
      new Promise<string | null>((resolve) => {
        setSaveNamePrompt({
          stem,
          done: (name) => {
            setSaveNamePrompt(null);
            const clean = name?.replace(/\.chemz$/i, "").replace(/[\\/:*?"<>|\u0000-\u001f]+/g, "_").trim();
            resolve(clean ? `${clean}.chemz` : null);
          },
        });
      }),
    [],
  );

  const handleSaveActiveCompound = useCallback(
    async (compoundId?: string): Promise<boolean> => {
      if (!(await settleDrafts())) return false;
      const targetId = compoundId ?? study?.active_id ?? propertiesRef.current.compound_id;
      const comp = study?.compounds.find((c) => c.id === targetId);
      const rawLabel = comp?.label || propertiesRef.current.label || "Compound";
      // Keep letters of any script; drop only what file systems reject.
      const defaultStem =
        rawLabel
          .replace(/[\\/:*?"<>|\u0000-\u001f]+/g, "_")
          .trim()
          .replace(/^[._]+|[._]+$/g, "") || "Compound";
      try {
        const inBrowser = isWasmRuntime();
        const path = inBrowser
          ? await askCompoundFileName(defaultStem)
          : await studySaveCompoundDialog(`${defaultStem}.chemz`);
        if (!path) {
          setStatusMessage("Save compound cancelled");
          return false;
        }
        // An unnamed "Compound N" takes the name its file was given; chosen names stay.
        const stem = fileNameOf(path).replace(/\.chemz$/i, "").trim();
        const isUnnamed = /^Compound \d+$/.test(rawLabel);
        const renamed = isUnnamed && stem !== "" && stem.replace(/_/g, " ") !== rawLabel;
        if (renamed && targetId) applyStudy(await renameCompound(targetId, stem));
        const label = renamed ? stem : rawLabel;
        if (inBrowser) {
          await downloadCompound(path, targetId, includeRaw2dRef.current);
          toast("ok", `Downloaded ${path}`);
        } else {
          const receipt = await studySaveCompound(path, targetId ?? null, includeRaw2dRef.current);
          toast("ok", receipt.message || `Saved ${label} to ${fileNameOf(path)}`);
        }
        return true;
      } catch (err) {
        toast("error", `Save compound failed: ${errorText(err)}`);
        return false;
      }
    },
    [applyStudy, askCompoundFileName, settleDrafts, study?.active_id, study?.compounds, toast],
  );


  const handleLoadSampleStudyAspirin = useCallback(async () => {
    try {
      setHomeOpen(false);
      const aspirinSmiles = "CC(=O)Oc1ccccc1C(=O)O";
      const activeId = study?.active_id ?? propertiesRef.current.compound_id;
      if (activeId) {
        await renameCompound(activeId, "Aspirin").catch(() => undefined);
      }
      await loadSmiles(aspirinSmiles);
      const st = await getStudyState();
      if (st) applyStudy(st, false);
      await refreshScene();
      drawRef.current?.fitCamera();
      scheduleRdkitRefresh();
      const firstFix = devFixturesRef.current[0];
      if (firstFix && activeModeRef.current === "spectra") {
        const loaded = await openBruker1d(firstFix.path, false);
        setSpectra((prev) => spectraPatchFromLoaded(loaded, prev));
        void refreshMultipletsAndLinks();
        void refreshCompoundSpectraFor();
        void refreshStudy1DTraces();
      }
      toast("ok", "Loaded Sample Study (Aspirin)");
    } catch (err) {
      toast("error", `Load sample failed: ${errorText(err)}`);
    }
  }, [
    applyStudy,
    refreshCompoundSpectraFor,
    refreshMultipletsAndLinks,
    refreshScene,
    refreshStudy1DTraces,
    scheduleRdkitRefresh,
    study?.active_id,
    toast,
  ]);

  const handleLoadMzmlPathRef = useRef<
    ((mzmlPath: string) => Promise<MzmlRunSummaryDto | null>) | null
  >(null);

  useEffect(() => {
    let stale = false;
    void getStudyFiles()
      .then((files) => {
        if (stale) return;
        setStudyFiles(files);
        const liveIds = new Set(files.map((f) => f.id));
        const activeId = files.find((f) => f.active)?.id ?? null;
        if (activeId !== null) activeStudyFileIdRef.current = activeId;
        for (const cachedId of perFileTransientRef.current.keys()) {
          if (!liveIds.has(cachedId)) perFileTransientRef.current.delete(cachedId);
        }
        setFoldedFileIds((prev) => {
          if (prev.size === 0) return prev;
          let changed = false;
          const next = new Set<number>();
          for (const id of prev) {
            if (liveIds.has(id)) next.add(id);
            else changed = true;
          }
          return changed ? next : prev;
        });
      })
      .catch(() => undefined);
    return () => {
      stale = true;
    };
  }, [study, spectraByCompound, dirty]);

  /** Shows a study that replaced the one on screen: opened, switched to, or left after a close. */
  const showStudy = useCallback(
    async (
      next: StudyState,
      opts?: { readonly targetFileId?: number | null; readonly closedFileId?: number | null },
    ) => {
      const prevFileId = activeStudyFileIdRef.current;
      if (opts?.closedFileId != null) {
        perFileTransientRef.current.delete(opts.closedFileId);
        setFoldedFileIds((prev) => {
          if (!prev.has(opts.closedFileId!)) return prev;
          const nextSet = new Set(prev);
          nextSet.delete(opts.closedFileId!);
          return nextSet;
        });
      } else if (prevFileId !== null && prevFileId !== opts?.targetFileId) {
        perFileTransientRef.current.set(prevFileId, extractPerFileTransient(studyStateRef.current));
      }
      resetTransientWorkspaceForNewStudy();
      // Compound ids repeat between files, so nothing of the previous file may stay.
      setSpectraByCompound({});
      let nextFileId = opts?.targetFileId ?? null;
      if (nextFileId === null) {
        const files = await getStudyFiles().catch(() => []);
        if (files.length > 0) {
          setStudyFiles(files);
          nextFileId = files.find((f) => f.active)?.id ?? null;
        }
      }
      activeStudyFileIdRef.current = nextFileId;
      if (nextFileId !== null) {
        const restored = perFileTransientRef.current.get(nextFileId);
        if (restored) {
          patchStudy(restored);
        }
      }
      applyStudy(next, true);
      setDirty(next.dirty === true);
      drawRef.current?.clearSelection();
      await refreshScene(next.properties.active_style_id);
      drawRef.current?.fitCamera();
      scheduleRdkitRefresh();
      void refreshStudy1DTraces();
    },
    [
      applyStudy,
      patchStudy,
      refreshScene,
      refreshStudy1DTraces,
      resetTransientWorkspaceForNewStudy,
      scheduleRdkitRefresh,
    ],
  );

  const switchStudyFile = useCallback(
    async (id: number, compoundId?: string): Promise<boolean> => {
      if (!(await settleDrafts())) return false;
      try {
        await showStudy(await selectStudyFile(id, compoundId), { targetFileId: id });
        return true;
      } catch (err) {
        toast("error", `Could not switch file: ${errorText(err)}`);
        return false;
      }
    },
    [settleDrafts, showStudy, toast],
  );

  switchStudyFileRef.current = switchStudyFile;

  const handleNewEmptyStudy = useCallback(async () => {
    if (!(await settleDrafts())) return;
    try {
      await showStudy(await newStudyFile());
      toast("ok", "Started new empty study");
    } catch (err) {
      toast("error", `New empty study failed: ${errorText(err)}`);
    }
  }, [settleDrafts, showStudy, toast]);

  const openStudyFromDialog = useCallback(async () => {
    try {
      const outcome = await openStudyDialog();
      if (outcome.cancelled) {
        setStatusMessage(outcome.message);
        return;
      }
      const isMzmlImport = /^Loaded LC-MS\/HRMS\b/i.test(outcome.message);
      if (isMzmlImport) {
        if (outcome.result) {
          applyStudy(outcome.result, false);
        }
        const cid =
          outcome.result?.active_id ?? study?.active_id ?? propertiesRef.current.compound_id;
        if (cid) {
          try {
            const list = await listCompoundSpectra(cid);
            const badges: CompoundSpectrumBadge[] = list.map(spectrumSummaryToBadge);
            setSpectraByCompound((prev) => ({ ...prev, [cid]: badges }));
            const lcmsEntry = list.find((s) => s.dimension === "lcms" && s.source_path);
            if (lcmsEntry?.source_path) {
              if (handleLoadMzmlPathRef.current) {
                await handleLoadMzmlPathRef.current(lcmsEntry.source_path);
              } else {
                setActiveMzmlPath(lcmsEntry.source_path);
                loadedMzmlPathRef.current = lcmsEntry.source_path;
              }
              setActiveMode("spectra");
            }
          } catch {
            // Non-fatal in minimal hosts
          }
        }
        toast("ok", outcome.message);
        return;
      }
      if (outcome.result) await showStudy(outcome.result);
      setHomeOpen(false);
      if (activeModeRef.current !== "spectra") setActiveMode("draw");
      toast("ok", outcome.message);
    } catch (err) {
      toast("error", `Open failed: ${errorText(err)}`);
    }
  }, [
    applyStudy,
    showStudy,
    study?.active_id,
    toast,
  ]);

  const openStudyFromPath = useCallback(
    async (path: string) => {
      setHomeOpen(false);
      spectraLoadSeqRef.current += 1;
      try {
        await openStudyDocument(path);
        const st = await getStudyState();
        if (st) await showStudy(st);
        if (activeModeRef.current !== "spectra") setActiveMode("draw");
        toast("ok", `Opened ${fileNameOf(path)}`);
      } catch (err) {
        toast("error", `Open failed: ${errorText(err)}`);
      }
    },
    [showStudy, toast],
  );

  const openLabExampleNow = useCallback(
    async (exampleId: LabExampleId) => {
      spectraLoadSeqRef.current += 1;
      autoAssignSeqRef.current += 1;
      setExampleLoadingId(exampleId);
      try {
        const res = await openLabExample(exampleId);
        resetTransientWorkspaceForNewStudy();
        applyStudy(res.study, true);
        if (res.spectra) {
          setSpectra((prev) => spectraPatchFromLoaded(res.spectra!, prev));
        }
        setDirty(Boolean(res.study.dirty));
        setActiveMode(res.mode);
        setExamplesOpen(false);
        if (res.open_stoichiometry) {
          setStoichModalOpen(true);
        }
        drawRef.current?.clearSelection();
        setSelection(EMPTY_SELECTION);
        await Promise.all([
          refreshScene(res.study.properties.active_style_id),
          refreshMultipletsAndLinks(),
        ]);
        drawRef.current?.fitCamera();
        scheduleRdkitRefresh();
        toast("ok", res.toast_message || `Opened ${res.title}`);
      } catch (err) {
        toast("error", `Could not open example: ${errorText(err)}`);
      } finally {
        setExampleLoadingId(null);
      }
    },
    [applyStudy, refreshMultipletsAndLinks, refreshScene, resetTransientWorkspaceForNewStudy, scheduleRdkitRefresh, toast],
  );

  const sendToFigsmith = useCallback(async (): Promise<boolean> => {
    try {
      const receipt = await exportOpenInFigsmith();
      toast(receipt.ok ? "ok" : "info", receipt.message);
      return receipt.ok;
    } catch (err) {
      toast("error", `FigSmith hand-off failed: ${errorText(err)}`);
      return false;
    }
  }, [toast]);

  const proceedWithLeave = useCallback(
    async (leave: PendingLeave) => {
      setPendingLeave(null);
      if (leave.kind === "new_study") {
        resetTransientWorkspaceForNewStudy();
        setActiveMode("draw");
        await clearCanvas();
      } else if (leave.kind === "close_file") {
        await showStudy(await closeStudyFile(leave.id), { closedFileId: leave.id });
      } else if (leave.kind === "open_dialog") {
        await openStudyFromDialog();
      } else if (leave.kind === "open_path") {
        await openStudyFromPath(leave.path);
      } else if (leave.kind === "open_example") {
        await openLabExampleNow(leave.id);
      } else if (leave.kind === "hub") {
        allowCloseRef.current = true;
        getOsiHost()?.returnToHub();
      } else if (leave.kind === "figsmith") {
        allowCloseRef.current = true;
        if (!(await sendToFigsmith())) allowCloseRef.current = false;
      } else if (hasNativeBondSmithPlugin()) {
        allowCloseRef.current = true;
        try {
          await getCurrentWindow().destroy();
        } catch (err) {
          allowCloseRef.current = false;
          toast("error", `Could not close the window: ${errorText(err)}`);
        }
      }
    },
    [
      clearCanvas,
      openLabExampleNow,
      openStudyFromDialog,
      openStudyFromPath,
      resetTransientWorkspaceForNewStudy,
      sendToFigsmith,
      showStudy,
      toast,
    ],
  );

  /** Asks about unsaved work, except when opening a file: it opens next to the current ones. */
  const requestOpen = useCallback(
    async (leave: PendingLeave) => {
      if (leaveBusyRef.current) {
        toast("info", "Finish saving before opening another file.");
        return;
      }
      const keepsWork = leave.kind === "open_dialog" || leave.kind === "open_path";
      if (await (keepsWork ? settleDrafts() : canLeave(leave))) await proceedWithLeave(leave);
    },
    [canLeave, proceedWithLeave, settleDrafts, toast],
  );

  const closeLeaveDialog = useCallback(() => {
    if (leaveBusyRef.current) return;
    setPendingLeave(null);
  }, []);

  const handleDiscardAndLeave = useCallback(async () => {
    if (!pendingLeave || leaveBusyRef.current) return;
    const target = pendingLeave;
    leaveBusyRef.current = true;
    setLeaveBusy(true);
    try {
      if (target.kind === "close" || target.kind === "hub") {
        const files = await getStudyFiles().catch(() => studyFiles);
        const step = planMultiFileLeaveStep(
          files,
          target.discardedFileIds ?? [],
          "discard",
          activeStudyFileIdRef.current,
        );
        if (!step.proceed) {
          const switched = await switchStudyFile(step.nextFileId);
          if (switched) {
            setPendingLeave({
              ...target,
              discardedFileIds: step.discardedFileIds,
              unconfirmed: false,
            });
          }
          return;
        }
      }
      await proceedWithLeave(target);
    } finally {
      leaveBusyRef.current = false;
      setLeaveBusy(false);
    }
  }, [pendingLeave, proceedWithLeave, studyFiles, switchStudyFile]);

  const handleConfirmSaveAndLeave = useCallback(async () => {
    if (!pendingLeave || leaveBusyRef.current) return;
    const target = pendingLeave;
    leaveBusyRef.current = true;
    setLeaveBusy(true);
    try {
      if (!(await handleSave(false))) return;
      // Something changed after the file was written, or the check failed: keep asking.
      if (await documentIsDirty()) {
        setPendingLeave((cur) => cur && { ...cur, unconfirmed: true });
        return;
      }
      if (target.kind === "close" || target.kind === "hub") {
        const files = await getStudyFiles().catch(() => []);
        const step = planMultiFileLeaveStep(files, target.discardedFileIds ?? [], "save");
        if (!step.proceed) {
          const switched = await switchStudyFile(step.nextFileId);
          if (switched) {
            setPendingLeave({
              ...target,
              discardedFileIds: step.discardedFileIds,
              unconfirmed: false,
            });
          }
          return;
        }
      }
      await proceedWithLeave(target);
    } finally {
      leaveBusyRef.current = false;
      setLeaveBusy(false);
    }
  }, [handleSave, pendingLeave, proceedWithLeave, switchStudyFile]);

  const handleOpen = useCallback(() => requestOpen({ kind: "open_dialog" }), [requestOpen]);

  const handleRequestOpenExample = useCallback(
    (exampleId: LabExampleId) => requestOpen({ kind: "open_example", id: exampleId }),
    [requestOpen],
  );

  // ------------------------------------------------------------------ v0.4.0 Quick Insert, Med-Chem, 3D, Chemical Export
  useEffect(() => {
    if (!quickInsertOpen) return;
    setQuickInsertError(null);
    if (quickInsertTemplates.length === 0) {
      void listChemTemplates()
        .then((list) => {
          if (list.length > 0) setQuickInsertTemplates(list);
        })
        .catch(() => undefined);
    }
  }, [quickInsertOpen, quickInsertTemplates.length]);

  const handleQuickInsertSearch = useCallback((query: string) => {
    quickInsertSearchSeqRef.current += 1;
    const seq = quickInsertSearchSeqRef.current;
    setQuickInsertLoading(true);
    setQuickInsertError(null);
    void searchChemicals(query, 20)
      .then((hits) => {
        if (seq === quickInsertSearchSeqRef.current) {
          setQuickInsertResults(hits);
        }
      })
      .catch((err) => {
        if (seq === quickInsertSearchSeqRef.current) {
          setQuickInsertError(errorText(err));
        }
      })
      .finally(() => {
        if (seq === quickInsertSearchSeqRef.current) {
          setQuickInsertLoading(false);
        }
      });
  }, []);

  const handleQuickInsert = useCallback(
    async (sel: QuickInsertSelection): Promise<void> => {
      if (!(await settleDrafts())) {
        throw new Error("Finish or cancel the active inline text edit first.");
      }
      setQuickInsertError(null);
      let toasted = false;
      try {
        let payload: QuickInsertPayload;
        let usedDirectFallback = false;
        if (sel.kind === "template") {
          payload = {
            template_id: sel.templateId,
            smiles: sel.smiles,
            name: sel.label,
            mode: sel.mode,
          };
        } else if (sel.kind === "hit") {
          payload = {
            smiles: sel.smiles,
            name: sel.label,
            mode: sel.mode,
          };
        } else {
          const resolved = await resolveNameOrCas(sel.query);
          if (resolved) {
            payload = { smiles: resolved.smiles, name: resolved.name, mode: sel.mode };
          } else {
            usedDirectFallback = true;
            payload = { smiles: sel.query, name: sel.query, mode: sel.mode };
          }
        }
        let res = await insertFromSmilesOrTemplate(payload);
        if (!res.ok && usedDirectFallback) {
          res = await insertFromSmilesOrTemplate({ name: sel.query, mode: sel.mode });
        }
        if (!res.ok) {
          const msg = res.message || `Could not insert “${sel.label}”`;
          setQuickInsertError(msg);
          toast("error", msg);
          toasted = true;
          throw new Error(msg);
        }
        setActiveMode("draw");
        setDirty(true);
        setProperties(res.properties);
        setAtomCount(res.atoms);
        invalidateAutoAssign();
        drawRef.current?.clearSelection();
        setSelection(EMPTY_SELECTION);
        await syncAfterChange();
        drawRef.current?.fitCamera();
        toast(
          "ok",
          res.message ||
            `${sel.mode === "replace" ? "Replaced canvas with" : "Inserted"} ${sel.label} · ⌘Z to undo`,
        );
      } catch (err) {
        const msg = errorText(err);
        setQuickInsertError(msg);
        if (!toasted) {
          toast("error", `Quick Insert failed: ${msg}`);
        }
        throw err;
      }
    },
    [invalidateAutoAssign, settleDrafts, syncAfterChange, toast],
  );

  // Debounced live Med-Chem Scorecard, ESI Isotope Pattern, Structure-to-Name & Stoichiometry
  useEffect(() => {
    if (activeMode !== "draw" && activeMode !== "assign") return;
    if (atomCount === 0) {
      isotopeSeqRef.current += 1;
      stoichSeqRef.current += 1;
      if (stoichTimerRef.current !== null) {
        window.clearTimeout(stoichTimerRef.current);
        stoichTimerRef.current = null;
      }
      setStructureName(null);
      setMedchemDescriptors(null);
      setIsotopePattern(null);
      setStoichTable(null);
      return;
    }
    let cancelled = false;
    const timer = window.setTimeout(() => {
      isotopeSeqRef.current += 1;
      const isoSeq = isotopeSeqRef.current;
      const skipStoich = skipNextAutoStoichRef.current;
      if (skipStoich) {
        skipNextAutoStoichRef.current = false;
      }
      const stoichSeq = skipStoich ? -1 : ++stoichSeqRef.current;
      void Promise.all([
        structureToName().catch(() => null),
        computeMedchemDescriptors().catch(() => null),
        simulateIsotopePattern(isotopeAdductRef.current).catch(() => null),
        skipStoich ? Promise.resolve(null) : computeReactionStoichiometry().catch(() => null),
      ]).then(([nameRes, descRes, isoRes, stoichRes]) => {
        if (cancelled) return;
        setStructureName(nameRes);
        setMedchemDescriptors(descRes);
        if (isoSeq === isotopeSeqRef.current) setIsotopePattern(isoRes);
        if (!skipStoich && stoichSeq === stoichSeqRef.current) setStoichTable(stoichRes);
      });
    }, 180);
    return () => {
      cancelled = true;
      window.clearTimeout(timer);
    };
  }, [activeMode, atomCount, properties.compound_id, properties.formula, properties.smiles, scene]);

  const handleChangeIsotopeAdduct = useCallback((adduct: EsiAdduct) => {
    setIsotopeAdduct(adduct);
    isotopeSeqRef.current += 1;
    const seq = isotopeSeqRef.current;
    void simulateIsotopePattern(adduct)
      .then((pat) => {
        if (seq === isotopeSeqRef.current) setIsotopePattern(pat);
      })
      .catch(() => undefined);
  }, []);

  const handleStoichChange = useCallback(
    (rows: StoichRowInputDto[], scaleMmol: number, isolatedMg: number | null) => {
      stoichSeqRef.current += 1;
      const seq = stoichSeqRef.current;
      if (stoichTimerRef.current !== null) {
        window.clearTimeout(stoichTimerRef.current);
      }
      stoichTimerRef.current = window.setTimeout(() => {
        stoichTimerRef.current = null;
        void computeReactionStoichiometry(rows, scaleMmol, isolatedMg)
          .then((next) => {
            if (seq === stoichSeqRef.current && next) {
              setStoichTable(next);
            }
          })
          .catch(() => undefined);
      }, 160);
    },
    [],
  );

  const openLookupWithMode = useCallback(
    (mode: "reactions" | "compound", options?: { readonly asSideDrawer?: boolean }) => {
      lookupSeqRef.current += 1;
      const existingRows = stoichTable?.rows ?? [];
      const reactantSmis = existingRows
        .filter((r) => r.role === "reactant" && r.smiles)
        .map((r) => r.smiles!);
      const productSmis = existingRows
        .filter((r) => r.role === "product" && r.smiles)
        .map((r) => r.smiles!);
      const rxnSmiles =
        reactantSmis.length > 0 && productSmis.length > 0
          ? `${reactantSmis.join(".")}>>${productSmis.join(".")}`
          : properties.smiles && properties.smiles.includes(">>")
            ? properties.smiles
            : "";
      const currentLabel = study?.compounds.find((c) => c.active)?.label ?? properties.label;
      setLookupContext({
        seq: lookupSeqRef.current,
        mode,
        reactionSmiles: rxnSmiles,
        reactantSmiles: reactantSmis.join("."),
        productSmiles: productSmis.join("."),
        compoundName: currentLabel,
        smiles: properties.smiles,
        inchikey: properties.inchi_key,
        activeNucleus: spectra.nucleus,
        activeSolvent: spectra.solventName,
      });
      setHomeOpen(false);
      if (options?.asSideDrawer) {
        setLookupOpen(true);
      } else {
        setLookupOpen(false);
        setAiOpen(false);
        setActiveMode("lookup");
      }
    },
    [
      properties.inchi_key,
      properties.label,
      properties.smiles,
      setActiveMode,
      setAiOpen,
      spectra.nucleus,
      spectra.solventName,
      stoichTable?.rows,
      study?.compounds,
    ],
  );

  const showSpectrumOfFileRef = useRef<(from: AppMode, to: AppMode) => void>(() => undefined);
  const handleChangeModeFromBar = useCallback(
    (mode: AppMode) => {
      setHomeOpen(false);
      if (mode === "lookup") {
        openLookupWithMode(activeModeRef.current === "spectra" ? "compound" : "reactions");
        return;
      }
      if (mode === "ai") {
        setLookupOpen(false);
        setAiOpen(false);
        setAiEverOpened(true);
        setActiveMode("ai");
        return;
      }
      showSpectrumOfFileRef.current(activeModeRef.current, mode);
      setActiveMode(mode);
    },
    [openLookupWithMode, setActiveMode, setAiOpen],
  );

  const handleSendPrecedentToStoichiometry = useCallback(
    (payload: StoichiometryTransferPayloadDto) => {
      const baseRows: StoichRowInputDto[] = (stoichTable?.rows ?? [])
        .filter((r) => r.role === "reactant" || r.role === "product")
        .map((r) => ({
          id: r.id,
          role: r.role,
          name: r.name,
          formula: r.formula,
          mw: r.mw,
          equivalents: r.equivalents,
          density_g_ml: r.density_g_ml,
          molarity_m: r.molarity_m,
          concentration_unit: r.concentration_unit,
          is_limiting: r.is_limiting,
          purity_pct: r.purity_pct,
          smiles: r.smiles,
          source_component_id: r.source_component_id,
        }));
      if (baseRows.length === 0 && properties.smiles) {
        baseRows.push({
          id: `reactant_${Date.now()}`,
          role: "reactant",
          name: study?.compounds.find((c) => c.active)?.label ?? properties.label ?? "Substrate",
          formula: properties.formula || "C",
          mw: properties.ciaaw_mw > 0 ? properties.ciaaw_mw : 180.16,
          equivalents: 1.0,
          is_limiting: true,
          purity_pct: 100,
          smiles: properties.smiles,
        });
      }
      const addItem = (
        idPrefix: string,
        role: StoichRowInputDto["role"],
        name: string,
        equiv: number | null,
        smiles: string | null,
      ): void => {
        if (!name.trim()) return;
        baseRows.push({
          id: `${idPrefix}_${baseRows.length + 1}`,
          role,
          name: name.trim(),
          formula: "",
          mw: 100.0,
          equivalents: equiv != null && Number.isFinite(equiv) && equiv > 0 ? equiv : role === "catalyst" ? 0.05 : 1.5,
          is_limiting: false,
          purity_pct: 100,
          smiles,
        });
      };
      if (payload.catalyst) {
        addItem("cat", "catalyst", payload.catalyst.name, payload.catalyst.equiv, payload.catalyst.smiles);
      }
      if (payload.ligand) {
        addItem("lig", "catalyst", payload.ligand.name, payload.ligand.equiv, payload.ligand.smiles);
      }
      if (payload.base) {
        addItem("base", "reagent", payload.base.name, payload.base.equiv, payload.base.smiles);
      }
      for (const reg of payload.reagents) {
        const mappedRole: StoichRowInputDto["role"] =
          reg.role === "catalyst" || reg.role === "ligand"
            ? "catalyst"
            : reg.role === "solvent"
              ? "solvent"
              : "reagent";
        addItem("reg", mappedRole, reg.name, reg.equiv, reg.smiles);
      }
      if (payload.solvent.trim()) {
        addItem("solv", "solvent", payload.solvent, 10.0, null);
      }
      if (stoichTimerRef.current !== null) {
        window.clearTimeout(stoichTimerRef.current);
        stoichTimerRef.current = null;
      }
      skipNextAutoStoichRef.current = true;
      stoichSeqRef.current += 1;
      const seq = stoichSeqRef.current;
      const nextScale = stoichTable?.scale_mmol ?? 1.0;
      const nextIsolated = stoichTable?.isolated_mg ?? null;
      void computeReactionStoichiometry(baseRows, nextScale, nextIsolated)
        .then((next) => {
          if (seq === stoichSeqRef.current && next) {
            setStoichTable(next);
          }
        })
        .catch(() => undefined);
      setActiveMode("draw");
      setStoichModalOpen(true);
      const condSummary = [
        payload.solvent,
        payload.temp_c != null ? `${payload.temp_c} °C` : null,
        payload.time_hours != null ? `${payload.time_hours} h` : null,
        payload.atmosphere || null,
      ]
        .filter(Boolean)
        .join(", ");
      setStatusMessage(
        `Applied precedent conditions (${condSummary || payload.transformation_class}) · ${payload.citation_doi_or_patent || payload.citation_id}`,
      );
    },
    [
      properties.ciaaw_mw,
      properties.formula,
      properties.label,
      properties.smiles,
      setStoichModalOpen,
      stoichTable?.isolated_mg,
      stoichTable?.rows,
      stoichTable?.scale_mmol,
      study?.compounds,
    ],
  );

  const handleOverlayLitNmr = useCallback(
    (spec: LitNmrOverlaySpecDto) => {
      const curSpec = spectraRef.current;
      const normNuc = (n: string | null | undefined): string =>
        (n ?? "").toUpperCase().replace(/[^A-Z0-9]/g, "");
      if (
        curSpec.loadedFolder &&
        normNuc(spec.nucleus) &&
        normNuc(curSpec.nucleus) &&
        normNuc(spec.nucleus) !== normNuc(curSpec.nucleus)
      ) {
        toast(
          "info",
          `Nucleus mismatch: overlaying ${spec.nucleus} reference shifts on an active ${curSpec.nucleus} spectrum`,
        );
      }
      setLitNmrOverlay(spec);
      patchStudy({ chromatogramOverlay: null });
      setIs2DView(false);
      setActiveMode("spectra");
      setStatusMessage(
        `Reference Lit Peak Overlay: ${spec.compound_name} (${spec.nucleus}, ${spec.solvent}, ${spec.frequency_mhz} MHz)`,
      );
    },
    [patchStudy, toast],
  );

  const handleChiralCertifiedResult = useCallback(
    (res: ChiralCertifiedResultDto) => {
      if (!chromatogramOverlay) return;
      const majorIsFirst = res.major_retention_min <= res.minor_retention_min;
      const majorEnantiomer: 1 | 2 = majorIsFirst ? 1 : 2;
      patchStudy({
        chromatogramOverlay: {
          ...chromatogramOverlay,
          mode: "chiral_mirror",
          chiralEe: {
            eePct: res.ee_percent,
            erText: `${res.er_major_percent.toFixed(1)} : ${res.er_minor_percent.toFixed(1)}`,
            majorEnantiomer,
            e1RtMin: majorIsFirst ? res.major_retention_min : res.minor_retention_min,
            e2RtMin: majorIsFirst ? res.minor_retention_min : res.major_retention_min,
            e1Pct: majorIsFirst ? res.er_major_percent : res.er_minor_percent,
            e2Pct: majorIsFirst ? res.er_minor_percent : res.er_major_percent,
            resolutionRs: res.resolution_rs,
            certified: res.certified,
            conventionBadge: res.convention_badge,
            riderSkimApplied: res.rider_skim_applied,
          },
        },
      });
    },
    [chromatogramOverlay, patchStudy],
  );

  const loadConformer3d = useCallback(
    async (includeH: boolean) => {
      conformerSeqRef.current += 1;
      const seq = conformerSeqRef.current;
      setConformerBusy(true);
      setStatusMessage("Generating 3D conformer…");
      try {
        const res = await generateConformer3d(includeH);
        if (seq !== conformerSeqRef.current) return;
        if (res) {
          setConformer3d(res);
          setStatusMessage(
            `3D conformer ready (${res.total_atom_count ?? res.atoms.length} atoms${res.method ? ` · ${res.method}` : ""})`,
          );
        } else {
          setConformer3dOpen(false);
          setConformer3d(null);
          toast("error", "Could not generate 3D conformer for this structure");
        }
      } catch (err) {
        if (seq !== conformerSeqRef.current) return;
        setConformer3dOpen(false);
        setConformer3d(null);
        toast("error", `3D conformer failed: ${errorText(err)}`);
      } finally {
        if (seq === conformerSeqRef.current) setConformerBusy(false);
      }
    },
    [toast],
  );

  const handleOpenConformer3D = useCallback(() => {
    if (atomCount === 0) {
      toast("info", "Draw or load a molecule first to view its 3D conformer");
      return;
    }
    setConformer3dOpen(true);
    void loadConformer3d(conformerIncludeH);
  }, [atomCount, conformerIncludeH, loadConformer3d, toast]);

  const handleToggleConformerH = useCallback(
    (next: boolean) => {
      setConformerIncludeH(next);
      setConformerEnsemble(null);
      conformerEnsembleSmilesRef.current = null;
      setActiveConformerIndex(0);
      void loadConformer3d(next);
    },
    [loadConformer3d],
  );

  const handleCloseConformer3D = useCallback(() => {
    conformerSeqRef.current += 1;
    setConformer3dOpen(false);
    setConformer3d(null);
    setActiveConformerIndex(0);
    setConformerBusy(false);
  }, []);

  const handleExportConformerXyz = useCallback(async (): Promise<boolean> => {
    try {
      if (conformer3d?.xyz_text && typeof navigator !== "undefined" && navigator.clipboard?.writeText) {
        void navigator.clipboard.writeText(conformer3d.xyz_text).catch(() => undefined);
      }
      const res = await exportConformerXyz(conformerIncludeH);
      if (res.cancelled) {
        setStatusMessage("XYZ export cancelled");
        return false;
      }
      if (res.ok) {
        toast(
          "ok",
          res.path ? `Exported 3D conformer to ${fileNameOf(res.path)}` : "Exported 3D conformer (.xyz)",
        );
        return true;
      }
      if (conformer3d?.xyz_text) {
        toast("ok", "Copied .xyz coordinates to clipboard");
        return true;
      }
      toast("error", res.error || "XYZ export failed");
      return false;
    } catch (err) {
      toast("error", `XYZ export failed: ${errorText(err)}`);
      return false;
    }
  }, [conformer3d, conformerIncludeH, toast]);

  useEffect(() => {
    if (!quickInsertOpen) {
      setQuickInsertTab("name");
    }
  }, [quickInsertOpen]);

  const handleExportChemicalFormat = useCallback(
    async (format: ChemicalExportFormat): Promise<boolean> => {
      try {
        const res = await exportChemicalFormatDialog(format);
        if (res.cancelled) {
          setStatusMessage(`${format.toUpperCase()} export cancelled`);
          return false;
        }
        if (res.ok) {
          toast("ok", res.path ? `Exported ${fileNameOf(res.path)}` : `Exported ${format.toUpperCase()}`);
          return true;
        }
        toast("error", res.error || `Export failed (${format})`);
        return false;
      } catch (err) {
        toast("error", `Export failed: ${errorText(err)}`);
        return false;
      }
    },
    [toast],
  );

  const handleCopyChemicalText = useCallback(
    async (format: ChemicalCopyFormat): Promise<boolean> => {
      try {
        const res = await copyChemicalText(format);
        if (!res.ok) {
          toast("error", res.error || `Copy failed (${format})`);
          return false;
        }
        if (res.text && typeof navigator !== "undefined" && navigator.clipboard?.writeText) {
          await navigator.clipboard.writeText(res.text).catch(() => undefined);
        }
        const label = format === "smiles" ? "SMILES" : format === "mol_v2000" ? "MOL V2000" : "CDXML";
        toast("ok", `Copied ${label} to clipboard`);
        return true;
      } catch (err) {
        toast("error", `Copy failed: ${errorText(err)}`);
        return false;
      }
    },
    [toast],
  );

  const handleExport = useCallback(
    async (format: ExportFormat) => {
      try {
        const outcome = await exportStructureDialog(format);
        if (outcome.cancelled) {
          setStatusMessage(outcome.message);
          return;
        }
        toast("ok", outcome.message);
      } catch (err) {
        toast("error", `Export failed: ${errorText(err)}`);
      }
    },
    [toast],
  );

  const handleExportWithOptions = useCallback(
    async (req: ExportOptionsRequest): Promise<boolean> => {
      try {
        const receipt = await exportStructureWithOptions(req);
        if (receipt.ok) {
          toast("ok", receipt.message);
          return true;
        }
        const isCancelled =
          (receipt as { readonly cancelled?: boolean }).cancelled === true ||
          /cancell?ed/i.test(receipt.message);
        if (isCancelled) {
          setStatusMessage(receipt.message || "Export cancelled");
          return false;
        }
        toast("error", receipt.message);
        return false;
      } catch (err) {
        const msg = errorText(err);
        if (/cancell?ed/i.test(msg)) {
          setStatusMessage("Export cancelled");
          return false;
        }
        toast("error", `Export failed: ${msg}`);
        return false;
      }
    },
    [toast],
  );

  const handleOpenInFigsmith = useCallback(async () => {
    if (hasNativeBondSmithPlugin() || !isOsiMobileHost()) await sendToFigsmith();
    else await requestOpen({ kind: "figsmith" });
  }, [requestOpen, sendToFigsmith]);

  const handleCopyProfile = useCallback(
    async (profile: CopyProfileId) => {
      setActiveCopyProfile(profile);
      try {
        const receipt = await copyToClipboard(profile);
        toast(
          receipt.ok ? "ok" : "error",
          receipt.ok ? `${receipt.message} (${receipt.elapsed_ms.toFixed(1)} ms)` : receipt.message,
        );
      } catch (err) {
        toast("error", `Copy failed: ${errorText(err)}`);
      }
    },
    [toast],
  );

  // ------------------------------------------------------------------ spectra & multiplets & assign
  const applyLoaded = useCallback(
    (loaded: SpectraLoadedDto, markDirty = true) => {
      spectraLoadSeqRef.current += 1;
      processingSeqRef.current += 1;
      invalidateAutoAssign();
      setPrimaryVisible(true);
      if (!overlayLockedRef.current) {
        setOverlayTraces([]);
        setStackMode("single");
      }
      setManualPeaks(Array.isArray(loaded.manual_peaks) ? [...loaded.manual_peaks] : []);
      const nextKnots = Array.isArray(loaded.manual_baseline_knots_ppm)
        ? [...loaded.manual_baseline_knots_ppm]
        : [];
      setBaselineKnotsPpm(nextKnots);
      setBaselineMode(nextKnots.length > 0 && !loaded.arpls_enabled ? "spline_knots" : "auto");
      setSpectra((prev) => spectraPatchFromLoaded(loaded, prev));
      if (markDirty) setDirty(true);
      setHomeOpen(false);
      setActiveMode("spectra");
      void refreshMultipletsAndLinks();
      void refreshStudy1DTraces();
    },
    [invalidateAutoAssign, refreshMultipletsAndLinks, refreshStudy1DTraces],
  );

  const applyImport = useCallback(
    (imported: BrukerImport) => {
      if (typeof imported?.loaded_path !== "string") {
        toast("error", "Import returned no spectrum (unexpected backend reply)");
        return;
      }
      applyLoaded(imported);
      const found = imported.experiments ?? [];
      setExperiments(found);
      const n = found.length;
      const l = imported;
      toast(
        "ok",
        `Loaded ${l.name} · ${l.nucleus} ${l.spectrometer_mhz.toFixed(0)} MHz${n > 1 ? ` · ${n} experiments found` : ""}`,
      );
    },
    [applyLoaded, toast],
  );

  const handleImportPath = useCallback(
    async (path: string) => {
      setHomeOpen(false);
      spectraLoadSeqRef.current += 1;
      try {
        applyImport(await importBrukerPath(path));
      } catch (err) {
        toast("error", errorText(err));
      }
    },
    [applyImport, toast],
  );

  const handleSelectExperiment = useCallback(
    async (exp: BrukerExperiment) => {
      spectraLoadSeqRef.current += 1;
      try {
        const loaded = await openBruker1d(exp.path);
        applyLoaded(loaded);
        toast("ok", `Loaded ${exp.label}`);
      } catch (err) {
        toast("error", errorText(err));
      }
    },
    [applyLoaded, toast],
  );

  const handleLoadFixture = useCallback(
    async (path: string) => {
      spectraLoadSeqRef.current += 1;
      try {
        const loaded = await openBruker1d(path);
        applyLoaded(loaded);
        setExperiments([]);
        setStatusMessage(
          `Loaded ${loaded.name} (${loaded.nucleus} ${loaded.spectrometer_mhz.toFixed(1)} MHz, ${loaded.num_points} pts, ${loaded.elapsed_ms.toFixed(1)} ms)`,
        );
      } catch (err) {
        toast("error", errorText(err));
      }
    },
    [applyLoaded, toast],
  );

  const handlePickBruker = useCallback(
    async (folder: boolean) => {
      try {
        const outcome = await pickBrukerDialog(folder);
        if (outcome.cancelled || !outcome.result) {
          setStatusMessage(outcome.message);
          return;
        }
        applyImport(outcome.result);
      } catch (err) {
        toast("error", errorText(err));
      }
    },
    [applyImport, toast],
  );

  const handlePickBrukerFiles = useCallback(async () => {
    let paths: readonly string[] = [];
    try {
      paths = await pickBrukerFilesDialog();
    } catch (err) {
      toast("error", errorText(err));
      return;
    }
    if (paths.length === 0) return;

    const collected: BrukerExperiment[] = [];
    let lastImported: BrukerImport | null = null;
    let succeededCount = 0;
    const failures: Array<{ readonly name: string; readonly reason: string }> = [];

    for (const p of paths) {
      try {
        const imp = await importBrukerPath(p);
        lastImported = imp;
        succeededCount += 1;
        for (const exp of imp.experiments ?? []) {
          if (!collected.some((c) => c.path === exp.path)) collected.push(exp);
        }
      } catch (err) {
        failures.push({ name: fileNameOf(p), reason: errorText(err) });
      }
    }

    if (lastImported) {
      applyLoaded(lastImported);
      const found = collected.length > 0 ? collected : (lastImported.experiments ?? []);
      setExperiments(found);
      void refreshCompoundSpectraFor();
      void refreshStudy1DTraces();
    }

    if (failures.length > 0) {
      const failSummary = failures.map((f) => `${f.name} (${f.reason})`).join(", ");
      if (succeededCount > 0) {
        toast(
          "error",
          `Imported ${succeededCount} file${succeededCount === 1 ? "" : "s"} · ${failures.length} failed: ${failSummary}`,
        );
      } else {
        toast("error", `Import failed (${failures.length}): ${failSummary}`);
      }
    } else if (lastImported) {
      toast(
        "ok",
        succeededCount === 1
          ? `Loaded ${lastImported.name} · ${lastImported.nucleus} ${lastImported.spectrometer_mhz.toFixed(0)} MHz`
          : `Imported ${succeededCount} files · active: ${lastImported.name}`,
      );
    }
  }, [applyLoaded, refreshCompoundSpectraFor, refreshStudy1DTraces, toast]);

  // Empty startup: never auto-load a sample spectrum silently on mode switch.
  // Users can load data via Open NMR or click "Load Sample Study (Aspirin)".

  useEffect(() => {
    if (activeMode === "assign") {
      void refreshMultipletsAndLinks();
    }
  }, [activeMode, refreshMultipletsAndLinks]);

  /** The TopSpin result is shown as saved, so processing tools have nothing to act on. */
  const topspinLocked = useCallback((): boolean => {
    if (!spectraRef.current.topspinShown) return false;
    toast("info", "This is the TopSpin result. Switch to Reprocessed above the spectrum to change the processing.");
    return true;
  }, [toast]);

  const handleShowTopspin = useCallback(
    async (show: boolean, restart = false) => {
      try {
        const loaded = await updateProcessingParams(restart ? { restart } : { use_topspin: show });
        setDirty(true);
        invalidateAutoAssign();
        setSpectra((prev) => {
          const viewport = computeTopspinViewport(prev, loaded);
          return {
            ...spectraPatchFromLoaded(loaded, prev),
            ppmLeft: viewport.ppmLeft,
            ppmRight: viewport.ppmRight,
            yScale: prev.yScale,
          };
        });
        const knots = [...(loaded.manual_baseline_knots_ppm ?? [])];
        setBaselineKnotsPpm(knots);
        setBaselineMode(knots.length > 0 && !loaded.arpls_enabled ? "spline_knots" : "auto");
        setManualPeaks([...(loaded.manual_peaks ?? [])]);
        void refreshMultipletsAndLinks();
        void refreshStudy1DTraces();
        setStatusMessage(show ? "Showing the TopSpin result" : "Showing the spectrum reprocessed from the FID");
      } catch (err) {
        toast("error", errorText(err));
      }
    },
    [invalidateAutoAssign, refreshMultipletsAndLinks, refreshStudy1DTraces, toast],
  );

  const handleCommitPhase = useCallback(
    async (ph0Deg: number, ph1Deg: number) => {
      if (topspinLocked()) return;
      processingSeqRef.current += 1;
      const seq = processingSeqRef.current;
      const updated = await updateSpectraRecipe({
        ph0_deg: ph0Deg,
        ph1_deg: ph1Deg,
        pivot_ppm: spectraRef.current.pivotPpm,
      });
      if (seq !== processingSeqRef.current) return;
      if (updated) {
        setDirty(true);
        invalidateAutoAssign();
        setSpectra((prev) => ({
          ...prev,
          ph0Deg: updated.ph0_deg,
          ph1Deg: updated.ph1_deg,
          recipeVersion: prev.recipeVersion + 1,
        }));
        void refreshMultipletsAndLinks();
      }
    },
    [invalidateAutoAssign, refreshMultipletsAndLinks, topspinLocked],
  );

  const handleToggleBaseline = useCallback(
    async (enabled: boolean) => {
      if (topspinLocked()) return;
      setSpectra((prev) => ({ ...prev, arplsEnabled: enabled }));
      const updated = await updateSpectraRecipe({ arpls_enabled: enabled });
      if (updated) {
        setDirty(true);
        invalidateAutoAssign();
        setSpectra((prev) => ({
          ...prev,
          arplsEnabled: updated.arpls_enabled,
          arplsLog10Lambda: updated.arpls_log10_lambda,
          recipeVersion: prev.recipeVersion + 1,
        }));
        void refreshMultipletsAndLinks();
        setStatusMessage(
          enabled ? `arPLS baseline applied (${updated.elapsed_ms.toFixed(1)} ms)` : "Baseline correction bypassed",
        );
      }
    },
    [invalidateAutoAssign, refreshMultipletsAndLinks, topspinLocked],
  );

  const handleCommitLambda = useCallback(
    async (log10Lambda: number) => {
      if (topspinLocked()) return;
      setSpectra((prev) => ({ ...prev, arplsLog10Lambda: log10Lambda }));
      const updated = await updateSpectraRecipe({ arpls_log10_lambda: log10Lambda });
      if (updated) {
        setDirty(true);
        invalidateAutoAssign();
        setSpectra((prev) => ({
          ...prev,
          arplsEnabled: updated.arpls_enabled,
          arplsLog10Lambda: updated.arpls_log10_lambda,
          recipeVersion: prev.recipeVersion + 1,
        }));
        void refreshMultipletsAndLinks();
        setStatusMessage(`arPLS λ = 10^${updated.arpls_log10_lambda.toFixed(1)} (${updated.elapsed_ms.toFixed(1)} ms)`);
      }
    },
    [invalidateAutoAssign, refreshMultipletsAndLinks, topspinLocked],
  );

  const handleAutoPhase = useCallback(async () => {
    if (topspinLocked()) return;
    try {
      const res = await runAutoPhase();
      setDirty(true);
      invalidateAutoAssign();
      setSpectra((prev) => ({
        ...prev,
        ph0Deg: res.ph0_deg,
        ph1Deg: res.ph1_deg,
        pivotPpm: res.pivot_ppm,
        autoPhaseMethod: res.method,
        recipeVersion: prev.recipeVersion + 1,
      }));
      void refreshMultipletsAndLinks();
      toast("ok", `Auto-phase · PH0 ${res.ph0_deg.toFixed(1)}°, PH1 ${res.ph1_deg.toFixed(1)}° (${res.elapsed_ms.toFixed(1)} ms)`);
    } catch (err) {
      toast("error", errorText(err));
    }
  }, [invalidateAutoAssign, refreshMultipletsAndLinks, toast, topspinLocked]);

  const handleSolventLockRef = useCallback(async () => {
    if (topspinLocked()) return;
    const updated = await updateSpectraRecipe({ auto_reference: true });
    if (updated) {
      setDirty(true);
      invalidateAutoAssign();
      setSpectra((prev) => ({
        ...prev,
        solventName: updated.solvent || prev.solventName,
        solventRefPpm: updated.solvent_ref_ppm,
        solventRefMatched: updated.solvent_ref_matched,
          solventRefDeltaPpm: updated.solvent_ref_delta_ppm,
        ppmLeft: updated.ppm_left,
        ppmRight: updated.ppm_right,
        fullPpmLeft: updated.ppm_left,
        fullPpmRight: updated.ppm_right,
        recipeVersion: prev.recipeVersion + 1,
      }));
      void refreshMultipletsAndLinks();
      if (updated.solvent_ref_matched && updated.solvent_ref_ppm != null) {
        toast("ok", `Lock-Ref: ${updated.solvent || "solvent"} → ${updated.solvent_ref_ppm.toFixed(2)} ppm`);
      } else {
        toast("info", `Lock-Ref: no reference peak locked for ${updated.solvent || "solvent"} (${updated.nucleus})`);
      }
      return;
    }
    setSpectra((prev) => ({ ...prev, solventName: "CDCl₃", solventRefPpm: 7.26, solventRefMatched: true, pivotPpm: 7.26 }));
    setStatusMessage("Lock-Ref: CDCl₃ → 7.26 ppm (preview)");
  }, [invalidateAutoAssign, refreshMultipletsAndLinks, toast, topspinLocked]);

  const handleManualReference = useCallback(
    async (deltaPpm: number, targetPpm?: number) => {
      const nextDelta = spectraRef.current.manualShiftDeltaPpm + deltaPpm;
      const updated = await updateSpectraRecipe({ manual_shift_delta_ppm: nextDelta });
      if (updated) {
        setDirty(true);
        invalidateAutoAssign();
        setSpectra((prev) => ({
          ...prev,
          ppmLeft: updated.ppm_left,
          ppmRight: updated.ppm_right,
          fullPpmLeft: updated.ppm_left,
          fullPpmRight: updated.ppm_right,
          manualShiftDeltaPpm: updated.manual_shift_delta_ppm ?? nextDelta,
          handRef:
            targetPpm === undefined
              ? prev.handRef
              : { ppm: targetPpm, delta: updated.manual_shift_delta_ppm ?? nextDelta },
          recipeVersion: prev.recipeVersion + 1,
        }));
        void refreshMultipletsAndLinks();
      }
      toast("ok", `Manual shift reference applied (Δ ${deltaPpm >= 0 ? "+" : ""}${deltaPpm.toFixed(3)} ppm)`);
    },
    [invalidateAutoAssign, refreshMultipletsAndLinks, toast],
  );

  const handleAnalyzeMultiplets = useCallback(
    async (expectedTotalH?: number | null) => {
      try {
        let resolvedH: number | null =
          typeof expectedTotalH === "number" && Number.isFinite(expectedTotalH) && expectedTotalH > 0
            ? expectedTotalH
            : null;
        if (resolvedH == null && isProtonSpectrum(spectraRef.current.nucleus)) {
          const formulaH = formulaHydrogenCount(propertiesRef.current.formula);
          if (formulaH !== null && formulaH > 0) {
            resolvedH = formulaH;
          }
        }
        multipletsSeqRef.current += 1;
        const seq = multipletsSeqRef.current;
        const list = await spectraAnalyzeMultiplets(resolvedH);
        const freshLinks = await assignListLinks();
        if (seq !== multipletsSeqRef.current) return;
        setMultiplets(list);
        setAssignLinks(freshLinks);
        invalidateAutoAssign();
        setDirty(true);
        toast("ok", `Picked ${list.length} multiplet${list.length === 1 ? "" : "s"}`);
      } catch (err) {
        toast("error", `Multiplet analysis failed: ${errorText(err)}`);
      }
    },
    [invalidateAutoAssign, toast],
  );

  const handleAddIntegralRegion = useCallback(
    async (ppmHigh: number, ppmLow: number) => {
      try {
        multipletsSeqRef.current += 1;
        const seq = multipletsSeqRef.current;
        const list = await spectraAddIntegralRegion(ppmHigh, ppmLow);
        if (seq !== multipletsSeqRef.current) return;
        setMultiplets(list);
        invalidateAutoAssign();
        setDirty(true);
        toast("ok", `Added integral ${ppmHigh.toFixed(2)}–${ppmLow.toFixed(2)} ppm`);
      } catch (err) {
        toast("error", errorText(err));
      }
    },
    [invalidateAutoAssign, toast],
  );

  const handleDeleteMultiplet = useCallback(
    async (id: string) => {
      try {
        const m = multipletsRef.current.find((item) => item.id === id);
        const label = m ? multipletDisplayLabel(m) : id;
        multipletsSeqRef.current += 1;
        const seq = multipletsSeqRef.current;
        const list = await spectraDeleteMultiplet(id);
        const freshLinks = await assignListLinks();
        if (seq !== multipletsSeqRef.current) return;
        setMultiplets(list);
        setAssignLinks(freshLinks);
        invalidateAutoAssign();
        setDirty(true);
        toast("info", `Deleted multiplet ${label}`);
      } catch (err) {
        toast("error", errorText(err));
      }
    },
    [invalidateAutoAssign, toast],
  );

  const handleDeleteMultiplets = useCallback(
    async (ids: readonly string[], linePpm?: number) => {
      try {
        const beforeMultiplets = multipletsRef.current;
        multipletsSeqRef.current += 1;
        const seq = multipletsSeqRef.current;
        const list = await (linePpm != null
          ? deleteMultipletLine(ids[0]!, linePpm)
          : deleteMultiplets(ids));
        const freshLinks = await assignListLinks();
        if (seq !== multipletsSeqRef.current) return;
        setMultiplets(list);
        setAssignLinks(freshLinks);
        invalidateAutoAssign();
        setDirty(true);
        if (linePpm == null) {
          const removedCount = countRemovedMultiplets(ids, beforeMultiplets, list);
          if (removedCount > 0) {
            toast("ok", `Deleted ${removedCount} signal${removedCount === 1 ? "" : "s"} · ⌘Z to undo`);
          }
        }
      } catch (err) {
        toast("error", errorText(err));
      }
    },
    [invalidateAutoAssign, toast],
  );

  const handleCalibrateIntegral = useCallback(
    async (id: string, referenceH: number) => {
      try {
        const m = multipletsRef.current.find((item) => item.id === id);
        const label = m ? multipletDisplayLabel(m) : id;
        multipletsSeqRef.current += 1;
        const seq = multipletsSeqRef.current;
        const list = await spectraCalibrateIntegral(id, referenceH);
        if (seq !== multipletsSeqRef.current) return;
        setMultiplets(list);
        invalidateAutoAssign();
        setDirty(true);
        toast("ok", `Calibrated ${label} = ${referenceH.toFixed(1)}`);
      } catch (err) {
        toast("error", errorText(err));
      }
    },
    [invalidateAutoAssign, toast],
  );

  const handleCopyExperimental = useCallback(
    async (style: ExperimentalStyle) => {
      try {
        const text = await spectraDraftExperimental(style, true);
        toast("ok", `Copied ${style.toUpperCase()} Experimental text (${text.length} chars)`);
      } catch (err) {
        toast("error", `Copy failed: ${errorText(err)}`);
      }
    },
    [toast],
  );

  const handleExportSpectraFigure = useCallback(
    async (req: SpectraExportFigureRequest) => {
      try {
        const receipt = await spectraExportFigure(req);
        toast(receipt.ok ? "ok" : "error", receipt.message);
      } catch (err) {
        toast("error", `Spectrum export failed: ${errorText(err)}`);
      }
    },
    [toast],
  );

  const renderFigureRef = useRef<RenderViewFigure | null>(null);
  /** Bounds of the range for a paper that were typed, by spectrum. */
  const [typedRanges, setTypedRanges] = useState<Readonly<Record<string, TypedRange>>>({});
  const rangeKey = `${activeStudyFileIdRef.current ?? ""}|${study?.active_id ?? ""}|${activeSpectrumId ?? ""}|${spectra.rawSha256 ?? ""}`;
  const typedRange = typedRanges[rangeKey];
  const [usualRange, setUsualRange] = useState<PpmRange | null>(null);
  const findUsualRange = useCallback(async (): Promise<PpmRange> => {
    const s = spectraRef.current;
    const full = { left: s.fullPpmLeft, right: s.fullPpmRight };
    const env = await fetchSpectraFrameBinary({
      num_bins: 2800,
      ppm_left: full.left,
      ppm_right: full.right,
      ph0_deg: s.ph0Deg,
      ph1_deg: s.ph1Deg,
      pivot_ppm: s.pivotPpm,
      arpls_enabled: s.arplsEnabled,
      arpls_log10_lambda: s.arplsLog10Lambda,
      solvent_ref_ppm: s.solventRefPpm,
      dragging_phase: false,
    })
      .then((r) => r.envelope)
      .catch(() => null);
    return publicationRange(env, s.nucleus, multipletsRef.current.map((m) => m.ppm_center), full);
  }, []);
  const publicationRangeNow = useCallback(async (): Promise<PpmRange> => {
    const s = spectraRef.current;
    return withTyped(await findUsualRange(), typedRange, { left: s.fullPpmLeft, right: s.fullPpmRight });
  }, [findUsualRange, typedRange]);
  const [rangeSettings, setRangeSettings] = useState(0);
  useEffect(() => {
    const again = (): void => setRangeSettings((n) => n + 1);
    window.addEventListener(PAPER_RANGES_CHANGED, again);
    return () => window.removeEventListener(PAPER_RANGES_CHANGED, again);
  }, []);
  const hasShown1D = !is2DView && Boolean(spectra.loadedFolder || spectra.rawSha256);
  useEffect(() => {
    setUsualRange(null);
    if (!hasShown1D) return;
    let gone = false;
    const timer = window.setTimeout(() => {
      void findUsualRange().then((r) => !gone && setUsualRange(r));
    }, 500);
    return () => {
      gone = true;
      window.clearTimeout(timer);
    };
  }, [findUsualRange, hasShown1D, multiplets, rangeKey, rangeSettings, spectra.fullPpmLeft, spectra.fullPpmRight, spectra.nucleus]);

  /** The figure on screen, or of `range`, and a name for it. */
  const makeViewFigure = useCallback(
    async (format: ViewFigureFormat, labels: ViewFigureLabels, range?: PpmRange) => {
      const render = renderFigureRef.current;
      if (!render) throw new Error("Open the 1D spectrum first: the figure copies what is on screen.");
      const s = spectraRef.current;
      const spectrum = (s.loadedFolder ?? "").split(/[\\/]+/).filter(Boolean).pop() ?? "";
      const badge = spectraByCompound[study?.active_id ?? ""]?.find((b) => b.id === activeSpectrumId);
      const name = badge?.folderName?.trim() || spectrum;
      const mhz = s.spectrometerMhz > 0 ? `${s.spectrometerMhz.toFixed(0)} MHz` : "";
      const conditions = [mhz, s.solventName].filter(Boolean).join(", ");
      const bytes = await render(format, {
        title: labels.title ? [propertiesRef.current.label, name].filter(Boolean).join(" — ") : "",
        info: labels.info ? `${s.nucleus} NMR${conditions ? ` (${conditions})` : ""}` : "",
        peakLabels: labels.peakLabels,
        integrals: labels.integrals,
        axisLabel: labels.axisLabel,
        insets: labels.insets,
        reference: labels.reference,
        onePeakColor: labels.onePeakColor,
        transparent: labels.transparent,
        range,
      });
      return { bytes, safe: name.replace(/[^\p{L}\p{N} ._-]+/gu, "_").trim() || "spectrum" };
    },
    [activeSpectrumId, spectraByCompound, study?.active_id],
  );
  const handleExportViewFigure = useCallback(
    async (format: ViewFigureFormat, labels: ViewFigureLabels, forPaper = false) => {
      try {
        const range = forPaper ? await publicationRangeNow() : undefined;
        const { bytes, safe } = await makeViewFigure(format, labels, range);
        const receipt = await saveViewFigure(bytes, `${safe}.${format}`, format);
        toast(receipt.ok ? "ok" : "info", receipt.message);
      } catch (err) {
        toast("error", `Figure export failed: ${errorText(err)}`);
      }
    },
    [makeViewFigure, publicationRangeNow, toast],
  );
  const handleCopyViewFigure = useCallback(
    async (labels: ViewFigureLabels, forPaper = false) => {
      setStatusMessage("Copying the spectrum…");
      const picture = async (): Promise<Uint8Array> =>
        (await makeViewFigure("png", labels, forPaper ? await publicationRangeNow() : undefined)).bytes;
      try {
        await copyPngToClipboard(picture());
        toast("ok", "Spectrum copied as a picture");
      } catch (err) {
        toast("error", `Not copied: ${errorText(err)}`);
      }
    },
    [makeViewFigure, publicationRangeNow, toast],
  );

  const handleCreateAssignLink = useCallback(
    async (atomId: string, multipletId: string, hSlot?: string | null) => {
      try {
        const m = multipletsRef.current.find((item) => item.id === multipletId);
        const label = m ? multipletDisplayLabel(m) : multipletId;
        const list = await assignCreateLink(atomId, multipletId, hSlot ?? "All");
        setAssignLinks(list);
        setDirty(true);
        toast("ok", `Linked ${label} ↔ ${atomId} (${hSlot ?? "All"})`);
      } catch (err) {
        toast("error", errorText(err));
      }
    },
    [toast],
  );

  const handleDeleteAssignLink = useCallback(
    async (id: string) => {
      try {
        const list = await assignDeleteLink(id);
        setAssignLinks(list);
        setDirty(true);
        toast("info", "Removed assignment link");
      } catch (err) {
        toast("error", errorText(err));
      }
    },
    [toast],
  );

  const handleFullSpectrum = useCallback(() => {
    setManualPeakMode(false);
    setPivotPickMode(false);
    setSpectra((prev) => ({
      ...prev,
      ppmLeft: prev.fullPpmLeft,
      ppmRight: prev.fullPpmRight,
      yScale: 1.0,
      boxZoomActive: false,
      manualRefActive: false,
      integrateActive: false,
    }));
    setStatusMessage("Full spectrum");
  }, []);

  const handlePublicationRange = useCallback(async () => {
    const s = spectraRef.current;
    if (is2DViewRef.current || !(s.loadedFolder || s.rawSha256)) return;
    const { left, right } = await publicationRangeNow();
    setManualPeakMode(false);
    setPivotPickMode(false);
    setSpectra((prev) => ({
      ...prev,
      ppmLeft: left,
      ppmRight: right,
      yScale: 1.0,
      boxZoomActive: false,
      manualRefActive: false,
      integrateActive: false,
    }));
    setStatusMessage(`Range for a paper: ${Number(left.toFixed(2))} to ${Number(right.toFixed(2))} ppm`);
  }, [publicationRangeNow]);

  // ------------------------------------------------------------------ v0.4.0 Multi-Vendor NMR, Stacking, Predicted Shifts & Auto-Assign
  const handleOpenMultiVendorSpectrum = useCallback(async () => {
    try {
      const loaded = await openMultiVendorSpectrumDialog();
      if (!loaded || loaded.cancelled) {
        if (loaded?.message) setStatusMessage(loaded.message);
        return;
      }
      applyLoaded(loaded);
      const found = loaded.experiments ?? [];
      setExperiments(found);
      const vendorTag = loaded.vendor_label || loaded.vendor.replace(/_/g, " ").toUpperCase();
      toast(
        "ok",
        loaded.message ||
          `Loaded ${loaded.name} (${vendorTag} · ${loaded.nucleus} ${loaded.spectrometer_mhz.toFixed(0)} MHz)`,
      );
    } catch (err) {
      toast("error", `Spectrum open failed: ${errorText(err)}`);
    }
  }, [applyLoaded, toast]);

  const handleAddOverlaySpectrum = useCallback(async () => {
    try {
      const trace = await loadOverlaySpectrumDialog();
      if (!trace) return;
      setOverlayTraces((prev) => {
        const color = trace.color || OVERLAY_TRACE_PALETTE[prev.length % OVERLAY_TRACE_PALETTE.length]!;
        const id = prev.some((t) => t.id === trace.id) ? `${trace.id}_${Date.now()}` : trace.id;
        return [...prev, { ...trace, id, color, visible: true, ppmOffset: 0, scaleY: 1 }];
      });
      setStackMode((prev) => (prev === "single" ? "overlay" : prev));
      toast("ok", `Added overlay trace: ${trace.label}`);
    } catch (err) {
      toast("error", `Overlay import failed: ${errorText(err)}`);
    }
  }, [toast]);

  const handleAddStudyTraceToOverlay = useCallback(
    async (traceId: string) => {
      const listed = study1DTracesRef.current.find(
        (t) => uniqueStudyTraceKey(t) === traceId || t.id === traceId,
      );
      if (!listed) {
        toast("error", "Selected study 1D trace is no longer available");
        return;
      }
      // The list holds decimated previews; an overlay needs every point to survive zooming in.
      const key = uniqueStudyTraceKey(listed);
      const full = await spectraGetStudy1DTraces(1 << 20, listed.spectrum_id ?? undefined).catch(() => []);
      const tr = full.find((t) => uniqueStudyTraceKey(t) === key) ?? listed;
      if (tr.ppm_points.length === 0 || tr.intensities.length === 0) {
        toast("info", `${tr.folder_name || tr.label} has no 1D points to overlay`);
        return;
      }
      const uniqueId = buildScopedOverlayTraceId(activeStudyFileIdRef.current, tr);
      const folderOrLabel = tr.folder_name || tr.label;
      const titleSuffix = tr.title ? ` — ${tr.title}` : "";
      const label = `${tr.compound_label} · ${folderOrLabel}${titleSuffix} (${tr.nucleus})`;
      setOverlayTraces((prev) => {
        if (prev.some((item) => item.id === uniqueId)) {
          return prev.map((item) => (item.id === uniqueId ? { ...item, visible: true } : item));
        }
        const color = OVERLAY_TRACE_PALETTE[prev.length % OVERLAY_TRACE_PALETTE.length]!;
        return [
          ...prev,
          {
            id: uniqueId,
            label,
            shortLabel: `${folderOrLabel} · ${tr.nucleus}`,
            nucleus: tr.nucleus,
            color,
            visible: true,
            ppmPoints: tr.ppm_points,
            intensities: tr.intensities,
            ppmOffset: 0,
            scaleY: 1,
          },
        ];
      });
      setStackMode((prev) => (prev === "single" ? "overlay" : prev));
      toast("ok", `Overlaid ${label}`);
    },
    [toast],
  );

  const handleUpdateOverlayTransform = useCallback(
    (traceId: string, patch: { readonly ppmOffset?: number; readonly scaleY?: number }) => {
      setOverlayTraces((prev) =>
        prev.map((tr) => {
          if (tr.id !== traceId) return tr;
          const nextOffset =
            patch.ppmOffset !== undefined && Number.isFinite(patch.ppmOffset)
              ? patch.ppmOffset
              : (tr.ppmOffset ?? 0);
          const nextScale =
            patch.scaleY !== undefined && Number.isFinite(patch.scaleY)
              ? Math.max(0.05, Math.min(20, patch.scaleY))
              : (tr.scaleY ?? 1);
          return { ...tr, ppmOffset: nextOffset, scaleY: nextScale };
        }),
      );
    },
    [],
  );

  const handleToggleOverlayLock = useCallback(() => {
    setOverlayLocked((prev) => {
      const next = !prev;
      setStatusMessage(next ? "Overlays locked across spectrum switches" : "Overlays will auto-clear on spectrum switch");
      return next;
    });
  }, []);

  const overlayTransformItems = useMemo<readonly OverlayTraceTransformItem[]>(
    () =>
      overlayTraces.map((tr) => ({
        id: tr.id,
        label: tr.label,
        color: tr.color,
        visible: tr.visible,
        ppmOffset: tr.ppmOffset ?? 0,
        scaleY: tr.scaleY ?? 1,
      })),
    [overlayTraces],
  );

  /** The signal that clicks on the spectrum put peaks into. */
  const [pickingFor, setPickingFor] = useState<string | null>(null);
  const pickedSignal = pickingFor === null ? undefined : multiplets.find((m) => m.id === pickingFor);
  useEffect(() => {
    if (pickingFor !== null && (!pickedSignal || activeMode !== "spectra" || is2DView || manualPeakMode)) setPickingFor(null);
  }, [activeMode, is2DView, manualPeakMode, pickedSignal, pickingFor]);
  const [suggestedPeaks, setSuggestedPeaks] = useState<readonly number[]>([]);
  useEffect(() => {
    setSuggestedPeaks([]);
    if (pickingFor === null) return;
    let gone = false;
    void spectraSuggestSignalPeaks(pickingFor)
      .then((found) => !gone && setSuggestedPeaks(found))
      .catch(() => undefined);
    return () => {
      gone = true;
    };
  }, [multiplets, pickingFor]);
  const handlePickFor = useCallback((id: string | null) => {
    if (id !== null) {
      setManualPeakMode(false);
      setPivotPickMode(false);
      setSpectra((p) => ({ ...p, activeHud: "none", boxZoomActive: false, integrateActive: false, manualRefActive: false }));
    }
    setPickingFor(id);
  }, []);
  const handleToggleSignalPeak = useCallback(
    async (ppm: number, reach: number) => {
      if (pickingFor === null) return;
      try {
        const list = await spectraToggleSignalPeak(pickingFor, ppm, reach);
        setMultiplets(list);
        setDirty(true);
        invalidateAutoAssign();
      } catch (err) {
        toast("info", errorText(err));
      }
    },
    [invalidateAutoAssign, pickingFor, setMultiplets, toast],
  );

  const handleClassifyMultipletFromPeaks = useCallback(
    async (multipletId: string, peakPpmsOverride?: readonly number[]) => {
      const target = multipletsRef.current.find((m) => m.id === multipletId);
      const label = target ? multipletDisplayLabel(target) : multipletId;
      let peakPpms: readonly number[] =
        peakPpmsOverride && peakPpmsOverride.length > 0 ? peakPpmsOverride : [];
      if (peakPpms.length === 0 && target) {
        const lo = Math.min(target.ppm_low, target.ppm_high);
        const hi = Math.max(target.ppm_low, target.ppm_high);
        peakPpms = manualPeaksRef.current
          .map((pk) => pk.ppm)
          .filter((ppm) => ppm >= lo && ppm <= hi)
          .sort((a, b) => b - a);
      }
      if (peakPpms.length === 0) {
        toast(
          "info",
          target
            ? `Pick manual peaks (K) inside ${label} (${Math.min(target.ppm_low, target.ppm_high).toFixed(2)}–${Math.max(target.ppm_low, target.ppm_high).toFixed(2)} ppm) first, then click Calc J.`
            : "Pick manual peaks inside the integral region first.",
        );
        return;
      }
      try {
        const list = await spectraClassifyMultipletFromPeaks({
          multiplet_id: multipletId,
          peak_ppms: peakPpms,
        });
        if (list.length > 0) {
          setMultiplets(list);
          setDirty(true);
          invalidateAutoAssign();
          const updated = list.find((m) => m.id === multipletId);
          const jDesc =
            updated && updated.j_hz.length > 0
              ? `, J = ${updated.j_hz.map((j) => j.toFixed(1)).join(", ")} Hz`
              : "";
          toast(
            "ok",
            updated
              ? `${label}: ${updated.multiplicity}${jDesc} (from ${peakPpms.length} peak${peakPpms.length === 1 ? "" : "s"})`
              : `Updated ${label} from ${peakPpms.length} peaks`,
          );
        }
      } catch (err) {
        toast("error", `Failed to classify multiplet: ${errorText(err)}`);
      }
    },
    [invalidateAutoAssign, toast],
  );

  const handleToggleOverlayVisible = useCallback((id: string) => {
    if (id === "__primary__") {
      setPrimaryVisible((prev) => !prev);
      return;
    }
    setOverlayTraces((prev) => prev.map((t) => (t.id === id ? { ...t, visible: !t.visible } : t)));
  }, []);

  const handleRemoveOverlay = useCallback((id: string) => {
    if (id === "__primary__") return;
    setOverlayTraces((prev) => {
      const next = prev.filter((t) => t.id !== id);
      if (next.length === 0 && spectraRef.current.loadedFolder?.startsWith("dft-giao://")) {
        setSpectra((cur) => ({
          ...INITIAL_SPECTRA_STATE,
          recipeVersion: cur.recipeVersion + 1,
        }));
        setPrimaryVisible(true);
        setStackMode("single");
      }
      return next;
    });
  }, []);

  // Clear stale compound-scoped overlays when switching compounds
  useEffect(() => {
    if (prevCompoundIdRef.current !== properties.compound_id) {
      prevCompoundIdRef.current = properties.compound_id;
      setJoint2DReport(null);
      setCorrelationArcs([]);
      setSelectedCrossPeak2DId(null);
      setConformerEnsemble(null);
      conformerEnsembleSmilesRef.current = null;
      setActiveConformerIndex(0);
      setDeconvResult(null);
      setDeconvOverlay(undefined);
      setImpurities([]);
      setQnmrResult(null);
      if (!showPredictedShiftsRef.current) {
        setPredictedShifts([]);
        setHighlightedPredictedAtomId(null);
      }
    }
  }, [properties.compound_id]);

  // Live predicted ¹H/¹³C NMR shifts whenever toggled on or scene changes while toggled on
  useEffect(() => {
    if (!showPredictedShifts) return;
    if (atomCount === 0) {
      setPredictedShifts([]);
      return;
    }
    let cancelled = false;
    const timer = window.setTimeout(() => {
      void predictNmrShifts()
        .then((report) => {
          if (!cancelled) setPredictedShifts(extractPredictedShiftItems(report));
        })
        .catch(() => undefined);
    }, 140);
    return () => {
      cancelled = true;
      window.clearTimeout(timer);
    };
  }, [showPredictedShifts, atomCount, properties.compound_id, properties.smiles, scene]);

  const handleTogglePredictedShifts = useCallback(
    (next?: boolean) => {
      setShowPredictedShifts((prev) => {
        const resolved = next !== undefined ? next : !prev;
        if (resolved && !prev) {
          toast("info", "Predicted ¹H/¹³C NMR shift overlay enabled");
        } else if (!resolved && prev) {
          setHighlightedPredictedAtomId(null);
          toast("info", "Predicted NMR shift overlay hidden");
        }
        return resolved;
      });
    },
    [toast],
  );

  const handleRunAutoAssign = useCallback(async () => {
    if (autoAssignBusy) return;
    autoAssignSeqRef.current += 1;
    const seq = autoAssignSeqRef.current;
    setAutoAssignBusy(true);
    try {
      const [suggestions, predReport] = await Promise.all([
        autoAssignNmr(),
        predictNmrShifts().catch(() => null),
      ]);
      if (seq !== autoAssignSeqRef.current) return;
      if (predReport) {
        setPredictedShifts(extractPredictedShiftItems(predReport));
      }
      setShowPredictedShifts(true);
      setAutoAssignSuggestions(suggestions);
      if (suggestions.length > 0) {
        toast("ok", `Found ${suggestions.length} Hungarian auto-assign match${suggestions.length === 1 ? "" : "es"}`);
      } else {
        toast("info", "No Hungarian matches found: auto-pick multiplets and check structure first");
      }
    } catch (err) {
      if (seq !== autoAssignSeqRef.current) return;
      toast("error", `Auto-assign failed: ${errorText(err)}`);
    } finally {
      if (seq === autoAssignSeqRef.current) {
        setAutoAssignBusy(false);
      }
    }
  }, [autoAssignBusy, toast]);

  const handleAcceptAutoAssignOne = useCallback(
    async (atomId: string, multipletId: string) => {
      await handleCreateAssignLink(atomId, multipletId, "All");
    },
    [handleCreateAssignLink],
  );

  const handleAcceptAutoAssignAll = useCallback(async () => {
    if (autoAssignSuggestions.length === 0) return;
    const existingPairs = new Set(
      assignLinks.map((l) => {
        const norm = normalizeAssignmentLink(l);
        return `${norm.atomId}::${norm.multipletId}`;
      }),
    );
    const pending = autoAssignSuggestions.filter(
      (s) => !existingPairs.has(`${s.atomId}::${s.multipletId}`),
    );
    if (pending.length === 0) {
      toast("info", "All suggested peaks are already assigned");
      return;
    }
    try {
      let latestLinks: readonly AssignmentLinkDto[] = assignLinks;
      let accepted = 0;
      for (const s of pending) {
        latestLinks = await assignCreateLink(s.atomId, s.multipletId, "All");
        accepted += 1;
      }
      setAssignLinks(latestLinks);
      setDirty(true);
      toast("ok", `Assigned ${accepted} peak${accepted === 1 ? "" : "s"} via Hungarian matching`);
    } catch (err) {
      toast("error", `Batch assignment failed: ${errorText(err)}`);
    }
  }, [assignLinks, autoAssignSuggestions, toast]);

  const overlayItems = useMemo<readonly SpectraOverlayItem[]>(() => {
    const primaryLabel = spectra.loadedFolder
      ? fileNameOf(spectra.loadedFolder)
      : `${spectra.nucleus || "1H"} Active`;
    const items: SpectraOverlayItem[] = [
      {
        id: "__primary__",
        label: primaryLabel,
        nucleus: spectra.nucleus || "1H",
        color: "var(--accent)",
        visible: primaryVisible,
        offsetPct: 0,
        isPrimary: true,
      },
    ];
    overlayTraces.forEach((trace, idx) => {
      items.push({
        id: trace.id,
        label: trace.shortLabel ?? trace.label,
        nucleus: trace.nucleus ?? "",
        color: trace.color,
        visible: trace.visible,
        offsetPct: (idx + 1) * stackSpacingPct,
        isPrimary: false,
      });
    });
    return items;
  }, [overlayTraces, primaryVisible, spectra.loadedFolder, spectra.nucleus, stackSpacingPct]);

  const handleFocusAtoms = useCallback((atomIds: readonly string[]) => {
    if (atomIds.length === 0) return;
    drawRef.current?.setSelection({
      ...EMPTY_SELECTION,
      atoms: [...atomIds],
    });
    drawRef.current?.fitSelection();
  }, []);

  const handleFocusMultipletRegion = useCallback((ppmHigh: number, ppmLow: number) => {
    setSpectra((prev) => {
      const hi = Math.max(ppmHigh, ppmLow);
      const lo = Math.min(ppmHigh, ppmLow);
      const regionSpan = Math.max(0.05, hi - lo);
      const minPad = isProtonSpectrum(prev.nucleus) ? 0.3 : 3.0;
      const pad = Math.max(minPad, regionSpan * 1.5);
      const fullSpan = Math.max(0.005, prev.fullPpmLeft - prev.fullPpmRight);
      const targetLeft = Math.min(prev.fullPpmLeft, hi + pad);
      const targetRight = Math.max(prev.fullPpmRight, lo - pad);
      const span = Math.max(0.02, Math.min(fullSpan, targetLeft - targetRight));
      const clampedLeft = Math.min(prev.fullPpmLeft, Math.max(prev.fullPpmRight + span, targetLeft));
      return {
        ...prev,
        ppmLeft: clampedLeft,
        ppmRight: clampedLeft - span,
        boxZoomActive: false,
        manualRefActive: false,
        integrateActive: false,
      };
    });
  }, []);

  const predictedShiftMarkers = useMemo<readonly PredictedShiftMarker[]>(() => {
    if (predictedShifts.length === 0) return [];
    const assignedByAtom = new Map<string, string>();
    for (const link of assignLinks) {
      const norm = normalizeAssignmentLink(link);
      if (norm.atomId && norm.multipletId && !assignedByAtom.has(norm.atomId)) {
        assignedByAtom.set(norm.atomId, norm.multipletId);
      }
    }
    return predictedShifts.map((p) => ({
      atomId: p.atomId,
      label: p.atomLabel,
      shiftPpm: p.shiftPpm,
      nucleus: p.nucleus,
      multiplicity: p.multiplicity,
      confidence: p.confidence,
      assignedMultipletId: assignedByAtom.get(p.atomId) ?? null,
    }));
  }, [assignLinks, predictedShifts]);

  const predictedShiftLabels = useMemo<ReadonlyMap<string, string>>(() => {
    const map = new Map<string, string>();
    if (predictedShifts.length === 0) return map;
    const preferredNucleus: "1H" | "13C" = isProtonSpectrum(spectra.nucleus) ? "1H" : "13C";
    const matching = predictedShifts.filter((p) => p.nucleus === preferredNucleus);
    const source = matching.length > 0 ? matching : predictedShifts;
    for (const p of source) {
      map.set(p.atomId, p.shiftPpm.toFixed(p.nucleus === "13C" ? 1 : 2));
    }
    return map;
  }, [predictedShifts, spectra.nucleus]);

  // ------------------------------------------------------------------ v0.5-v1.0 Crash Recovery
  const handleRestoreAutosave = useCallback(async () => {
    if (recoveryBusy) return;
    setHomeOpen(false);
    setRecoveryBusy(true);
    try {
      const restored = await restoreAutosaveRecovery();
      resetTransientWorkspaceForNewStudy();
      applyStudy(restored, true);
      setDirty(true);
      setAutosaveRecovery(null);
      await refreshScene();
      drawRef.current?.fitCamera();
      scheduleRdkitRefresh();
      toast("ok", "Restored autosaved study");
    } catch (err) {
      toast("error", `Restore failed: ${errorText(err)}`);
    } finally {
      setRecoveryBusy(false);
    }
  }, [applyStudy, recoveryBusy, refreshScene, resetTransientWorkspaceForNewStudy, scheduleRdkitRefresh, toast]);

  const handleDiscardAutosave = useCallback(async () => {
    if (recoveryBusy) return;
    setRecoveryBusy(true);
    try {
      await discardAutosaveRecovery();
      setAutosaveRecovery(null);
      toast("info", "Discarded autosave snapshot");
    } catch (err) {
      toast("error", `Discard failed: ${errorText(err)}`);
    } finally {
      setRecoveryBusy(false);
    }
  }, [recoveryBusy, toast]);

  // ------------------------------------------------------------------ v0.5-v1.0 2D NMR & Correlation Arcs
  const refresh2DFrame = useCallback(
    async (
      spec: Spectrum2DLoadedDto,
      opts?: {
        readonly threshold?: number;
        readonly levels?: number;
        readonly polarity?: ContourPolarityMode;
        readonly view?: Spectra2DView | null;
      },
    ) => {
      spectra2DSeqRef.current += 1;
      const seq = spectra2DSeqRef.current;
      const threshold = opts?.threshold ?? contourThresholdRef.current;
      const levels = opts?.levels ?? contourLevelsRef.current;
      const polarity = opts?.polarity ?? contourPolarityRef.current;
      const view = opts?.view !== undefined ? opts.view : last2DViewportRef.current;
      try {
        const res = await render2DFrameNmr2({
          spectrum_id: spec.id,
          experiment: spec.experiment,
          base_level: Math.max(1e-4, (spec.base_level || 0.12) * threshold),
          num_levels: levels,
          include_negative: polarity !== "positive",
          f2_min_ppm: view ? Math.min(view.f2Low, view.f2High) : spec.f2_min_ppm,
          f2_max_ppm: view ? Math.max(view.f2Low, view.f2High) : spec.f2_max_ppm,
          f1_min_ppm: view ? Math.min(view.f1Low, view.f1High) : spec.f1_min_ppm,
          f1_max_ppm: view ? Math.max(view.f1Low, view.f1High) : spec.f1_max_ppm,
        });
        if (seq !== spectra2DSeqRef.current) return;
        let decoded: Contour2DFrame = res.frame;
        if (!decoded && res.nmr2_base64) {
          const bin = atob(res.nmr2_base64);
          const bytes = new Uint8Array(bin.length);
          for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
          decoded = decodeNmr2Buffer(bytes.buffer);
        }
        const filtered = filterContourFrameByPolarity(decoded, polarity);
        setNmr2Frame(filtered);
        setEphemeralIpcTiming(res.ipcMs, filtered.byteLength);
      } catch (err) {
        if (seq === spectra2DSeqRef.current) {
          toast("error", `2D contour render failed: ${errorText(err)}`);
        }
      }
    },
    [toast],
  );

  const autoAttachStudy1DProjectionsFor2D = useCallback(
    async (loaded: Spectrum2DLoadedDto) => {
      const traces = await refreshStudy1DTraces();
      if (traces.length === 0) return;
      const activeCid = study?.active_id ?? null;
      const sameCompound = activeCid
        ? traces.filter((t) => t.compound_id === activeCid && t.ppm_points.length > 0)
        : [];
      const pool = sameCompound.length > 0 ? sameCompound : traces.filter((t) => t.ppm_points.length > 0);
      if (pool.length === 0) return;

      const isHomo =
        loaded.experiment === "COSY" ||
        loaded.experiment === "NOESY" ||
        loaded.experiment === "ROESY" ||
        loaded.experiment === "TOCSY";
      const isDosy = loaded.experiment === "DOSY";

      const protonTraces = pool.filter((t) => isProtonSpectrum(t.nucleus));
      const carbonTraces = pool.filter((t) => /13C|C13/i.test(t.nucleus) && !/DEPT/i.test(t.nucleus));
      const deptTraces = pool.filter((t) => /DEPT/i.test(t.nucleus));

      const f2Match =
        protonTraces.find((t) => t.is_active) ?? protonTraces[0] ?? null;
      const f1Match = isDosy
        ? null
        : isHomo
          ? f2Match
          : (carbonTraces[0] ?? deptTraces[0] ?? null);

      patchStudy({
        selectedExternalF2Id: f2Match ? f2Match.id : null,
        selectedExternalF1Id: f1Match ? f1Match.id : null,
      });
    },
    [patchStudy, refreshStudy1DTraces, study?.active_id],
  );

  const handleLoad2DSpectrum = useCallback(
    async (pathOverride?: string, pickFolder = true) => {
      let targetPath = pathOverride?.trim() ?? "";
      if (!targetPath) {
        try {
          const picked = pickFolder
            ? await pick2DSpectrumPath(true)
            : await pick2DFileDialog();
          if (!picked || !picked.trim()) return;
          targetPath = picked.trim();
        } catch (err) {
          toast("error", `2D NMR load failed: ${errorText(err)}`);
          return;
        }
      }
      spectra2DSeqRef.current += 1;
      const seq = spectra2DSeqRef.current;
      setStatusMessage("Loading 2D NMR dataset...");
      try {
        const shouldAutoPick = autoPick2DOnOpenRef.current;
        const rawLoaded = await load2DSpectrum(targetPath, !shouldAutoPick);
        if (seq !== spectra2DSeqRef.current) return;
        const loaded = normalizeSpectrum2D(rawLoaded, targetPath);
        const initialPeaks = shouldAutoPick ? adaptCrossPeaks2D(loaded.cross_peaks) : [];
        setSpectrum2D(loaded);
        setCrossPeaks2D(initialPeaks);
        setContourThreshold(1.0);
        contourThresholdRef.current = 1.0;
        last2DViewportRef.current = null;
        setRequested2DView(null);
        setSelectedCrossPeak2DId(null);
        setHoveredCrossPeak2DId(null);
        setIs2DView(true);
        if (activeModeRef.current === "draw") {
          setActiveMode("spectra");
        }
        const [frameRes, peaksRes] = await Promise.all([
          render2DFrameNmr2({
            spectrum_id: loaded.id,
            experiment: loaded.experiment,
            base_level: Math.max(1e-4, loaded.base_level || 0.12),
            num_levels: contourLevelsRef.current,
            include_negative: contourPolarityRef.current !== "positive",
            f2_min_ppm: loaded.f2_min_ppm,
            f2_max_ppm: loaded.f2_max_ppm,
            f1_min_ppm: loaded.f1_min_ppm,
            f1_max_ppm: loaded.f1_max_ppm,
          }),
          shouldAutoPick
            ? pick2DPeaks({
                spectrum_id: loaded.id,
                include_negative: loaded.is_phase_edited,
              }).catch(() => [])
            : Promise.resolve([]),
        ]);
        if (seq !== spectra2DSeqRef.current) return;
        const filtered = filterContourFrameByPolarity(frameRes.frame, contourPolarityRef.current);
        const pickedPeaks = shouldAutoPick ? adaptCrossPeaks2D(peaksRes) : [];
        const peaks = pickedPeaks.length > 0 ? pickedPeaks : initialPeaks;
        setNmr2Frame(filtered);
        setCrossPeaks2D(peaks);
        setEphemeralIpcTiming(frameRes.ipcMs, filtered.byteLength);
        void refreshCompoundSpectraFor();
        void autoAttachStudy1DProjectionsFor2D(loaded);
        toast(
          "ok",
          `Loaded 2D ${loaded.experiment} (${loaded.name})${shouldAutoPick ? ` · ${peaks.length} cross-peak${peaks.length === 1 ? "" : "s"}` : " · auto-pick off"}`,
        );
      } catch (err) {
        if (seq === spectra2DSeqRef.current) {
          toast("error", `2D NMR load failed: ${errorText(err)}`);
        }
      }
    },
    [autoAttachStudy1DProjectionsFor2D, refreshCompoundSpectraFor, toast],
  );

  const handleClearAll2DPeaks = useCallback(async () => {
    try {
      const updated = await nmrClear2DPeaks();
      if (spectrum2DRef.current) await nmrSet2DMarkers(spectrum2DRef.current.id, []);
      setCrossPeaks2D([]);
      setSelectedCrossPeak2DId(null);
      setHoveredCrossPeak2DId(null);
      setCorrelationArcs([]);
      if (spectrum2DRef.current) {
        setSpectrum2D({
          ...spectrum2DRef.current,
          cross_peaks: updated?.cross_peaks ?? [],
        });
      }
      setDirty(true);
      toast("info", "Cleared all 2D cross-peak markers");
    } catch (err) {
      toast("error", `Failed to clear 2D peaks: ${errorText(err)}`);
    }
  }, [toast]);

  const handleToggleAutoPick2DOnOpen = useCallback((enabled: boolean) => {
    setAutoPick2DOnOpen(enabled);
    autoPick2DOnOpenRef.current = enabled;
    writeAutoPick2DOnOpen(enabled);
    setStatusMessage(
      enabled
        ? "Auto-pick 2D cross-peaks on open: ON"
        : "Auto-pick 2D cross-peaks on open: OFF",
    );
  }, []);

  const handle2DViewChange = useCallback(
    (view: Spectra2DView, settled: boolean) => {
      last2DViewportRef.current = view;
      if (settled && spectrum2DRef.current) {
        void refresh2DFrame(spectrum2DRef.current, { view });
      }
    },
    [refresh2DFrame],
  );

  const handle2DThresholdChange = useCallback(
    (_threshold: number, multiplier: number, settled: boolean) => {
      const clamped = Math.max(1 / 64, Math.min(4096, multiplier));
      setContourThreshold(clamped);
      contourThresholdRef.current = clamped;
      if (settled && spectrum2DRef.current) {
        void refresh2DFrame(spectrum2DRef.current, { threshold: clamped });
      }
    },
    [refresh2DFrame],
  );

  const handleScaleContourThreshold = useCallback(
    (factor: number) => {
      const step = factor >= 1 ? CONTOUR_THRESHOLD_STEP : 1 / CONTOUR_THRESHOLD_STEP;
      const next = Math.max(0.05, Math.min(100, contourThresholdRef.current * step));
      setContourThreshold(next);
      contourThresholdRef.current = next;
      if (spectrum2DRef.current) {
        void refresh2DFrame(spectrum2DRef.current, { threshold: next });
      }
    },
    [refresh2DFrame],
  );

  const handleChangeContourLevels = useCallback(
    (levels: number) => {
      const clamped = Math.max(2, Math.min(32, Math.round(levels)));
      setContourLevels(clamped);
      contourLevelsRef.current = clamped;
      if (spectrum2DRef.current) {
        void refresh2DFrame(spectrum2DRef.current, { levels: clamped });
      }
    },
    [refresh2DFrame],
  );

  const handleChangeContourPolarity = useCallback(
    (polarity: ContourPolarityMode) => {
      setContourPolarity(polarity);
      contourPolarityRef.current = polarity;
      if (spectrum2DRef.current) {
        void refresh2DFrame(spectrum2DRef.current, { polarity });
      }
    },
    [refresh2DFrame],
  );

  const handlePick2DPeaks = useCallback(async () => {
    const spec = spectrum2DRef.current;
    if (!spec) {
      toast("info", "Load a 2D NMR spectrum first");
      return;
    }
    try {
      const res = await pick2DPeaks({
        spectrum_id: spec.id,
        include_negative: contourPolarityRef.current !== "positive",
      });
      const peaks = adaptCrossPeaks2D(res);
      setCrossPeaks2D(peaks);
      toast("ok", `Picked ${peaks.length} 2D cross-peak${peaks.length === 1 ? "" : "s"}`);
    } catch (err) {
      toast("error", `2D peak picking failed: ${errorText(err)}`);
    }
  }, [toast]);

  const mapExperimentToArcKind = useCallback((exp: Nmr2DExperiment): CorrelationArcKind => {
    if (exp === "COSY" || exp === "TOCSY") return "COSY";
    if (exp === "HMBC") return "HMBC";
    if (exp === "NOESY") return "NOESY";
    if (exp === "ROESY") return "ROESY";
    return "HSQC";
  }, []);

  const buildArcsForCrossPeak = useCallback(
    (peak: CrossPeak2DItem): { readonly arcs: CorrelationArc[]; readonly atomIds: string[] } => {
      const exp = spectrum2DRef.current?.experiment ?? "HSQC";
      const arcKind = mapExperimentToArcKind(exp);
      const arcs: CorrelationArc[] = [];
      const atomIds: string[] = [];

      if (joint2DReport) {
        const matchedCorrs = joint2DReport.satisfied_correlations.filter((c) => c.peak_id === peak.id);
        for (const corr of matchedCorrs) {
          const kind: CorrelationArcKind =
            corr.kind.type === "hmbc"
              ? "HMBC"
              : corr.kind.type === "cosy"
                ? "COSY"
                : corr.kind.type === "noesy"
                  ? "NOESY"
                  : corr.kind.type === "roesy"
                    ? "ROESY"
                    : "HSQC";
          for (const a of corr.f2_atom_ids) {
            for (const b of corr.f1_atom_ids) {
              arcs.push({
                fromAtomId: a,
                toAtomId: b,
                kind,
                label: peak.label ?? `${peak.f2Ppm.toFixed(2)}/${peak.f1Ppm.toFixed(1)}`,
              });
              atomIds.push(`a_${a}`);
              if (b !== a) atomIds.push(`a_${b}`);
            }
          }
        }
        if (arcs.length === 0) {
          const matchedAtom = joint2DReport.atom_assignments.find((a) => a.hsqc_peak_id === peak.id);
          if (matchedAtom) {
            arcs.push({
              fromAtomId: matchedAtom.atom_id,
              toAtomId: matchedAtom.atom_id,
              kind: "HSQC",
              label: peak.label ?? `δ ${peak.f2Ppm.toFixed(2)}/${peak.f1Ppm.toFixed(1)}`,
            });
            atomIds.push(`a_${matchedAtom.atom_id}`);
          }
        }
      }

      if (arcs.length === 0) {
        const nearestPredicted = (ppm: number, nucleus: "1H" | "13C"): number | null => {
          let bestId: number | null = null;
          let bestDiff = Infinity;
          for (const p of predictedShifts) {
            if (p.nucleus !== nucleus) continue;
            const d = Math.abs(p.shiftPpm - ppm);
            if (d < bestDiff) {
              const num = extractAtomNumericId(p.atomId);
              if (num !== null) {
                bestDiff = d;
                bestId = num;
              }
            }
          }
          return bestId;
        };
        const isHomo = arcKind === "COSY" || arcKind === "NOESY" || arcKind === "ROESY";
        let fromNum = nearestPredicted(peak.f2Ppm, "1H");
        let toNum = isHomo ? nearestPredicted(peak.f1Ppm, "1H") : nearestPredicted(peak.f1Ppm, "13C");
        const atoms = sceneJsonRef.current?.atoms ?? [];
        if (fromNum === null && atoms.length > 0) {
          const idx = Math.abs(Math.round(peak.f2Ppm * 10)) % atoms.length;
          fromNum = extractAtomNumericId(atoms[idx]!.id) ?? idx + 1;
        }
        if (toNum === null && fromNum !== null) {
          if (arcKind === "HSQC") {
            toNum = fromNum;
          } else if (atoms.length > 1) {
            const idx = (Math.abs(Math.round(peak.f1Ppm)) + 1) % atoms.length;
            const candidate = extractAtomNumericId(atoms[idx]!.id) ?? idx + 1;
            toNum = candidate === fromNum ? (extractAtomNumericId(atoms[(idx + 1) % atoms.length]!.id) ?? fromNum) : candidate;
          } else {
            toNum = fromNum;
          }
        }
        if (fromNum !== null && toNum !== null) {
          arcs.push({
            fromAtomId: fromNum,
            toAtomId: toNum,
            kind: arcKind,
            label: peak.label ?? `${peak.f2Ppm.toFixed(2)}/${peak.f1Ppm.toFixed(1)}`,
          });
          atomIds.push(`a_${fromNum}`);
          if (toNum !== fromNum) atomIds.push(`a_${toNum}`);
        }
      }

      return { arcs, atomIds };
    },
    [joint2DReport, mapExperimentToArcKind, predictedShifts],
  );

  const handleSelectCrossPeak2D = useCallback(
    (peakId: string | null) => {
      setSelectedCrossPeak2DId(peakId);
      if (!peakId) {
        setHighlightedPredictedAtomId(null);
        return;
      }
      const peak = crossPeaks2D.find((p) => p.id === peakId);
      if (!peak) return;
      const { arcs, atomIds } = buildArcsForCrossPeak(peak);
      if (arcs.length > 0) {
        setCorrelationArcs(arcs);
      }
      if (atomIds.length > 0) {
        setHighlightedPredictedAtomId(atomIds[0]!);
      }
      setStatusMessage(
        `${spectrum2DRef.current?.experiment ?? "2D"} cross-peak ${peak.label || peak.id}: δF2 ${peak.f2Ppm.toFixed(2)}, δF1 ${peak.f1Ppm.toFixed(1)} ppm`,
      );
    },
    [buildArcsForCrossPeak, crossPeaks2D],
  );

  const crossPeaks2DRef = useRef(crossPeaks2D);
  crossPeaks2DRef.current = crossPeaks2D;
  /** Peaks changed by hand: on the screen, and in the study file. */
  const changeCrossPeaks2D = useCallback(
    (change: (peaks: readonly CrossPeak2DItem[]) => readonly CrossPeak2DItem[]) => {
      const next = change(crossPeaks2DRef.current);
      crossPeaks2DRef.current = next;
      setCrossPeaks2D(next);
      const open = spectrum2DRef.current;
      if (!open) return;
      nmrSet2DMarkers(open.id, next).then(
        () => setDirty(true),
        (err: unknown) => toast("error", `The 2D peaks were not kept: ${errorText(err)}`),
      );
    },
    [setCrossPeaks2D, toast],
  );

  /** Top of the peak near a place of the 2D spectrum, or the place itself. */
  const peakTopAt = useCallback(async (f2: number, f1: number, reach: CrossPeakReach | null) => {
    if (reach) {
      try {
        const [topF2, topF1, intensity] = await nmr2DPeakAt(f2, f1, reach.f2, reach.f1);
        return { f2Ppm: topF2, f1Ppm: topF1, intensity };
      } catch {
        // Without the spectrum the marker stays where it was put.
      }
    }
    return { f2Ppm: f2, f1Ppm: f1, intensity: undefined };
  }, []);
  const handlePickManualCrossPeak2D = useCallback(
    async (f2Ppm: number, f1Ppm: number, reach: CrossPeakReach | null) => {
      const top = await peakTopAt(f2Ppm, f1Ppm, reach);
      setShow2DMarkers(true);
      const there = reach
        ? crossPeaks2DRef.current.find(
            (p) => Math.abs(p.f2Ppm - top.f2Ppm) < reach.f2 / 4 && Math.abs(p.f1Ppm - top.f1Ppm) < reach.f1 / 4,
          )
        : undefined;
      if (there) {
        setSelectedCrossPeak2DId(there.id);
        setStatusMessage("This peak has a marker already");
        return;
      }
      const id = `cp_manual_${Date.now()}`;
      changeCrossPeaks2D((prev) => [
        ...prev,
        {
          id,
          f2Ppm: Number(top.f2Ppm.toFixed(4)),
          f1Ppm: Number(top.f1Ppm.toFixed(3)),
          intensity: top.intensity,
          isPositive: (top.intensity ?? 1) >= 0,
          assigned: false,
        },
      ]);
      setSelectedCrossPeak2DId(id);
      setStatusMessage(`Marker at ${top.f2Ppm.toFixed(2)}, ${top.f1Ppm.toFixed(1)} ppm · drag to move, Delete to remove`);
    },
    [changeCrossPeaks2D, peakTopAt],
  );

  const handleMoveCrossPeak2D = useCallback(
    async (id: string, f2Ppm: number, f1Ppm: number, reach: CrossPeakReach | null) => {
      setSelectedCrossPeak2DId(id);
      // It stays where it was dropped while the top of the peak is looked for.
      const put = (to: { f2Ppm: number; f1Ppm: number; intensity?: number }): void =>
        changeCrossPeaks2D((prev) =>
          prev.map((p) =>
            p.id === id
              ? {
                  ...p,
                  f2Ppm: Number(to.f2Ppm.toFixed(4)),
                  f1Ppm: Number(to.f1Ppm.toFixed(3)),
                  ...(to.intensity === undefined ? {} : { intensity: to.intensity, isPositive: to.intensity >= 0 }),
                }
              : p,
          ),
        );
      put({ f2Ppm, f1Ppm });
      if (reach) put(await peakTopAt(f2Ppm, f1Ppm, reach));
    },
    [changeCrossPeaks2D, peakTopAt],
  );

  const handleFocusCrossPeak2D = useCallback(
    (peak: CrossPeak2DItem) => {
      handleSelectCrossPeak2D(peak.id);
      const spec = spectrum2DRef.current;
      const isHomo =
        spec?.experiment === "COSY" ||
        spec?.experiment === "NOESY" ||
        spec?.experiment === "ROESY" ||
        spec?.experiment === "TOCSY";
      const padF2 = 0.6;
      const padF1 = isHomo ? 0.6 : 12.0;
      const nextView: Spectra2DView = {
        f2High: peak.f2Ppm + padF2,
        f2Low: peak.f2Ppm - padF2,
        f1High: peak.f1Ppm + padF1,
        f1Low: peak.f1Ppm - padF1,
      };
      setRequested2DView(nextView);
    },
    [handleSelectCrossPeak2D],
  );

  const handleDeleteCrossPeak2D = useCallback((id: string) => {
    changeCrossPeaks2D((prev) => prev.filter((p) => p.id !== id));
    setSelectedCrossPeak2DId((cur) => (cur === id ? null : cur));
  }, [changeCrossPeaks2D]);

  const handleJointAutoAssign2D = useCallback(async () => {
    const spec = spectrum2DRef.current;
    const exp = spec?.experiment ?? "HSQC";
    try {
      const proton1d = isProtonSpectrum(spectraRef.current.nucleus)
        ? multipletsRef.current.map((m) => ({
            id: m.id,
            ppm: m.ppm_center,
            integral_h: m.normalized_h ?? null,
            multiplicity: m.multiplicity,
          }))
        : [];
      const carbon1d = !isProtonSpectrum(spectraRef.current.nucleus)
        ? multipletsRef.current.map((m) => ({
            id: m.id,
            ppm: m.ppm_center,
          }))
        : [];
      const peaksObs = crossPeaks2D.map((p) => {
        const kind =
          exp === "HMBC"
            ? ({ type: "hmbc" } as const)
            : exp === "COSY" || exp === "TOCSY"
              ? ({ type: "cosy" } as const)
              : exp === "NOESY"
                ? ({ type: "noesy", intensity_class: "medium" } as const)
                : exp === "ROESY"
                  ? ({ type: "roesy", intensity_class: "medium" } as const)
                  : ({
                      type: "hsqc",
                      is_ch2: spec?.is_phase_edited ? p.isPositive === false : null,
                    } as const);
        return {
          id: p.id,
          kind,
          f2_ppm: p.f2Ppm,
          f1_ppm: p.f1Ppm,
          intensity: p.intensity ?? (p.isPositive === false ? -1 : 1),
          is_negative: p.isPositive === false,
        };
      });
      const report = await autoAssign2D({
        compound_id: study?.active_id ?? null,
        ...(proton1d.length > 0 ? { proton_1d: proton1d } : {}),
        ...(carbon1d.length > 0 ? { carbon_1d: carbon1d } : {}),
        ...(peaksObs.length > 0 ? { cross_peaks_2d: peaksObs } : {}),
        hsqc_multiplicity_edited: spec?.is_phase_edited ?? true,
      });
      setJoint2DReport(report);
      const arcs: CorrelationArc[] = [];
      const assignedPeakIds = new Set<string>();
      for (const corr of report.satisfied_correlations) {
        assignedPeakIds.add(corr.peak_id);
        const arcKind: CorrelationArcKind =
          corr.kind.type === "hmbc"
            ? "HMBC"
            : corr.kind.type === "cosy"
              ? "COSY"
              : corr.kind.type === "noesy"
                ? "NOESY"
                : corr.kind.type === "roesy"
                  ? "ROESY"
                  : "HSQC";
        for (const a of corr.f2_atom_ids) {
          for (const b of corr.f1_atom_ids) {
            arcs.push({
              fromAtomId: a,
              toAtomId: b,
              kind: arcKind,
              label: `${arcKind} ${corr.f2_ppm.toFixed(2)}/${corr.f1_ppm.toFixed(1)}`,
            });
          }
        }
      }
      for (const atomAssign of report.atom_assignments) {
        if (atomAssign.hsqc_peak_id) assignedPeakIds.add(atomAssign.hsqc_peak_id);
        if (arcs.length < 16 && atomAssign.assigned_h_ppm !== null && atomAssign.assigned_c_ppm !== null) {
          if (!arcs.some((a) => a.fromAtomId === atomAssign.atom_id && a.toAtomId === atomAssign.atom_id)) {
            arcs.push({
              fromAtomId: atomAssign.atom_id,
              toAtomId: atomAssign.atom_id,
              kind: "HSQC",
              label: `${atomAssign.assigned_h_ppm.toFixed(2)}/${atomAssign.assigned_c_ppm.toFixed(1)}`,
            });
          }
        }
      }
      setCorrelationArcs(arcs);
      setCrossPeaks2D((prev) =>
        prev.map((p) => (assignedPeakIds.has(p.id) ? { ...p, assigned: true } : p)),
      );
      const verdict = report.consistency_verdict.replace(/_/g, " ");
      toast(
        "ok",
        `Joint 1D+2D Auto-Assign: ${report.overall_score.toFixed(1)} (${verdict}) · ${report.atom_assignments.length} atoms, ${arcs.length} arcs`,
      );
    } catch (err) {
      toast("error", `Joint 1D+2D Auto-Assign failed: ${errorText(err)}`);
    }
  }, [crossPeaks2D, study?.active_id, toast]);

  const handleExport2DFigure = useCallback(
    async (format: "svg" | "pdf") => {
      const spec = spectrum2DRef.current;
      const expSlug = (spec?.experiment ?? "hsqc").toLowerCase();
      const defaultName = safeExportFilename(
        `${propertiesRef.current.label || "spectrum"}_${expSlug}`,
        `bondsmith_2d_${expSlug}`,
        format,
      );
      let outputPath: string | null = null;
      try {
        if (isDesktopNativeRuntime()) {
          outputPath = await pickSavePathDialog(
            defaultName,
            format === "pdf" ? "PDF Document" : "SVG Vector Image",
            [format],
          );
          if (!outputPath) return;
        }
        const res = await export2DFigure({
          format,
          path: outputPath ?? undefined,
          experiment: spec?.experiment ?? "HSQC",
          title: `${propertiesRef.current.label} ${spec?.experiment ?? "HSQC"}`,
          transparent_bg: true,
          include_projections: true,
          include_cross_peak_labels: true,
          positive_color: contourPair(contourStyle, false).positive,
          negative_color: contourPair(contourStyle, false).negative,
          gradient: contourStyle.gradient,
        });
        if (res.ok) {
          let delivered = true;
          if (!res.path) {
            if (format === "svg" && res.svg) {
              delivered = await downloadOrShareTextFile(defaultName, res.svg, "image/svg+xml");
            } else if (res.bytes_base64) {
              delivered = await downloadOrShareBase64File(
                defaultName,
                res.bytes_base64,
                format === "pdf" ? "application/pdf" : "image/svg+xml",
              );
            }
          }
          if (delivered) {
            toast("ok", res.message || `Exported 2D ${format.toUpperCase()}`);
          }
        } else {
          toast("error", res.message || "2D export failed");
        }
      } catch (err) {
        toast("error", `2D export failed: ${errorText(err)}`);
      }
    },
    [toast],
  );

  // ------------------------------------------------------------------ v0.5-v1.0 1D NMR Workbench Upgrades
  const handleUpdateProcessingParams = useCallback(
    async (patch: ProcessingParamsPatch) => {
      if (topspinLocked()) return;
      if (patch.window !== undefined) setProcessingWindow(patch.window);
      if (patch.gb !== undefined) setGbParam(patch.gb);
      if (patch.ssb !== undefined) setSsbParam(patch.ssb);
      if (patch.baselineMode !== undefined) {
        setBaselineMode(patch.baselineMode);
        setBaselineKnotsHidden(false);
      }
      if (patch.splineKnotsPpm !== undefined) setBaselineKnotsPpm(patch.splineKnotsPpm);
      const effectiveSplineKnots =
        patch.splineKnotsPpm !== undefined
          ? [...patch.splineKnotsPpm]
          : patch.baselineMode === "spline_knots"
            ? [...baselineKnotsPpmRef.current]
            : undefined;
      const req: UpdateNmrProcessingParamsRequest = {
        ...(patch.window !== undefined ? { apodization: APODIZATION_TO_IPC[patch.window] } : {}),
        ...(patch.lbHz !== undefined ? { lb_hz: patch.lbHz } : {}),
        ...(patch.gb !== undefined ? { gb: patch.gb } : {}),
        ...(patch.ssb !== undefined ? { ssb: patch.ssb } : {}),
        ...(patch.zfFactor !== undefined ? { zf_factor: patch.zfFactor } : {}),
        ...(patch.pivotPpm !== undefined ? { pivot_ppm: patch.pivotPpm } : {}),
        ...(patch.baselineMode !== undefined
          ? { baseline_method: patch.baselineMode === "spline_knots" ? "spline" : "arpls" }
          : {}),
        ...(effectiveSplineKnots !== undefined
          ? { manual_baseline_knots_ppm: effectiveSplineKnots }
          : {}),
      };
      processingSeqRef.current += 1;
      const seq = processingSeqRef.current;
      try {
        const updated = await updateProcessingParams(req);
        if (seq !== processingSeqRef.current) return;
        setDirty(true);
        invalidateAutoAssign();
        if (
          Array.isArray(updated.manual_baseline_knots_ppm) &&
          (patch.baselineMode === "spline_knots" ||
            (patch.baselineMode === undefined && baselineModeRef.current === "spline_knots"))
        ) {
          setBaselineKnotsPpm([...updated.manual_baseline_knots_ppm]);
        }
        setSpectra((prev) => ({
          ...prev,
          ph0Deg: updated.ph0_deg ?? prev.ph0Deg,
          ph1Deg: updated.ph1_deg ?? prev.ph1Deg,
          pivotPpm: updated.pivot_ppm ?? patch.pivotPpm ?? prev.pivotPpm,
          arplsEnabled: updated.arpls_enabled ?? prev.arplsEnabled,
          arplsLog10Lambda: updated.arpls_log10_lambda ?? prev.arplsLog10Lambda,
          lbHz: updated.lb_hz ?? patch.lbHz ?? prev.lbHz,
          windowFn: updated.window_fn ?? prev.windowFn,
          zfFactor: updated.zf_factor ?? patch.zfFactor ?? prev.zfFactor,
          recipeVersion: prev.recipeVersion + 1,
        }));
        void refreshMultipletsAndLinks();
      } catch (err) {
        if (seq === processingSeqRef.current) {
          toast("error", `Processing update failed: ${errorText(err)}`);
        }
      }
    },
    [invalidateAutoAssign, refreshMultipletsAndLinks, toast, topspinLocked],
  );

  // The window shown is the one the engine used: each spectrum keeps its own.
  useEffect(() => {
    const used = spectra.windowFn;
    if (used && used in APODIZATION_TO_IPC) setProcessingWindow(used as ApodizationWindowKind);
  }, [spectra.windowFn, activeSpectrumId]);

  /** What each step had before it was switched off, by spectrum. */
  const stepsBeforeRef = useRef(
    new Map<
      string,
      {
        window?: ProcessingParamsPatch;
        phase?: readonly [number, number];
        knots?: readonly number[];
        reference?: number;
      }
    >(),
  );
  const handleToggleStep = useCallback(
    async (step: RecipeStep, on: boolean) => {
      if (topspinLocked()) return;
      const s = spectraRef.current;
      const key = `${activeStudyFileIdRef.current ?? ""}/${activeSpectrumId ?? ""}`;
      const before = stepsBeforeRef.current.get(key) ?? {};
      const keep = (patch: typeof before): void => void stepsBeforeRef.current.set(key, { ...before, ...patch });
      if (step === "apodization") {
        if (!on) {
          keep({ window: { window: processingWindow, lbHz: s.lbHz, gb: gbParam, ssb: ssbParam } });
          await handleUpdateProcessingParams({ window: "NONE" });
        } else {
          const { window: kind = "EM", lbHz = 0.3, gb, ssb } = before.window ?? {};
          await handleUpdateProcessingParams({
            window: kind,
            lbHz,
            ...(kind === "GM" ? { gb } : {}),
            ...(kind === "SINE" || kind === "QSINE" ? { ssb } : {}),
          });
        }
      } else if (step === "phase") {
        if (!on) {
          keep({ phase: [s.ph0Deg, s.ph1Deg] });
          await handleCommitPhase(0, 0);
        } else if (before.phase) {
          await handleCommitPhase(...before.phase);
        } else {
          await handleAutoPhase();
        }
      } else if (step === "baseline") {
        const spline = baselineModeRef.current === "spline_knots";
        if (!on) {
          keep({ knots: spline ? [...baselineKnotsPpmRef.current] : undefined });
          await handleToggleBaseline(false);
          if (spline) setBaselineKnotsPpm([]);
        } else if (before.knots && before.knots.length >= 2) {
          await handleUpdateProcessingParams({ baselineMode: "spline_knots", splineKnotsPpm: before.knots });
        } else {
          await handleUpdateProcessingParams({ baselineMode: "auto" });
        }
      } else {
        if (!on) keep({ reference: s.manualShiftDeltaPpm });
        const delta = on ? (before.reference ?? 0) : 0;
        const updated = await updateSpectraRecipe({ auto_reference: on, manual_shift_delta_ppm: delta });
        if (!updated) return;
        setDirty(true);
        invalidateAutoAssign();
        // The axis moves as a whole, so the same signals stay on screen.
        const moved = updated.ppm_left - s.fullPpmLeft;
        setSpectra((prev) => ({
          ...prev,
          solventRefPpm: updated.solvent_ref_ppm,
          solventRefMatched: updated.solvent_ref_matched,
          solventRefDeltaPpm: updated.solvent_ref_delta_ppm,
          manualShiftDeltaPpm: updated.manual_shift_delta_ppm ?? delta,
          ppmLeft: prev.ppmLeft + moved,
          ppmRight: prev.ppmRight + moved,
          pivotPpm: updated.pivot_ppm ?? prev.pivotPpm,
          fullPpmLeft: updated.ppm_left,
          fullPpmRight: updated.ppm_right,
          recipeVersion: prev.recipeVersion + 1,
        }));
        void refreshMultipletsAndLinks();
        if (on && !updated.solvent_ref_matched && delta === 0) {
          toast("info", `No solvent signal found for ${updated.solvent || "this solvent"}. Use Edit to set the reference by hand.`);
        }
      }
    },
    [
      activeSpectrumId,
      gbParam,
      handleAutoPhase,
      handleCommitPhase,
      handleToggleBaseline,
      handleUpdateProcessingParams,
      invalidateAutoAssign,
      processingWindow,
      refreshMultipletsAndLinks,
      ssbParam,
      toast,
      topspinLocked,
    ],
  );

  const handlePivotPpmChange = useCallback(
    (ppm: number) => {
      if (!Number.isFinite(ppm)) return;
      if (topspinLocked()) return;
      const rounded = Number(ppm.toFixed(3));
      setSpectra((prev) => withPivot(prev, rounded));
      if (pivotPickModeRef.current) {
        setPivotPickMode(false);
        setStatusMessage(`PH1 pivot set to δ ${rounded.toFixed(2)} ppm`);
      }
      if (pivotCommitTimerRef.current !== null) {
        window.clearTimeout(pivotCommitTimerRef.current);
      }
      pivotCommitTimerRef.current = window.setTimeout(() => {
        pivotCommitTimerRef.current = null;
        void handleUpdateProcessingParams({ pivotPpm: rounded });
      }, 90);
    },
    [handleUpdateProcessingParams, topspinLocked],
  );

  const handleAddManualPeak = useCallback(
    async (ppm: number) => {
      try {
        const nextPeaks = await addManualPeak(ppm);
        if (Array.isArray(nextPeaks)) {
          setManualPeaks(nextPeaks);
        }
        setDirty(true);
        void refreshMultipletsAndLinks();
        invalidateAutoAssign();
        toast("ok", `Added manual peak at δ ${ppm.toFixed(3)} ppm`);
      } catch (err) {
        toast("error", `Add manual peak failed: ${errorText(err)}`);
      }
    },
    [invalidateAutoAssign, refreshMultipletsAndLinks, toast],
  );

  const handlePickPeaksInRegion = useCallback(
    async (ppmHigh: number, ppmLow: number, yThreshold: number, marked: readonly number[]) => {
      try {
        const nextPeaks = await spectraPickPeaksInRegion(ppmHigh, ppmLow, yThreshold, marked);
        if (Array.isArray(nextPeaks)) {
          setManualPeaks(nextPeaks);
          setDirty(true);
          void refreshMultipletsAndLinks();
          toast(
            "ok",
            `Picked peaks in δ ${ppmHigh.toFixed(2)}–${ppmLow.toFixed(2)} ppm (${nextPeaks.length} manual total)`,
          );
        }
      } catch (err) {
        toast("error", `Region peak pick failed: ${errorText(err)}`);
      }
    },
    [refreshMultipletsAndLinks, toast],
  );

  const handleDeletePeaksInRegion = useCallback(
    async (ppmHigh: number, ppmLow: number, singleLines: boolean) => {
      try {
        const [count, left] = await deletePeaksInRegion(ppmHigh, ppmLow, singleLines);
        if (count === 0) return;
        setManualPeaks([...left]);
        await refreshMultipletsAndLinks();
        invalidateAutoAssign();
        setDirty(true);
        toast("ok", `Deleted ${count} peak${count === 1 ? "" : "s"} · ⌘Z to undo`);
      } catch (err) {
        toast("error", errorText(err));
      }
    },
    [invalidateAutoAssign, refreshMultipletsAndLinks, toast],
  );

  const handleApply1DLinearPrediction = useCallback(
    async (mode: string, order: number, forwardPoints: number, backwardPoints: number) => {
      try {
        const updated = await spectraSetLinearPrediction(
          mode,
          order,
          forwardPoints,
          backwardPoints,
        );
        setSpectra((prev) => ({
          ...spectraPatchFromLoaded(updated, prev),
          lpMode: updated.lp_mode ?? mode,
          lpOrder: updated.lp_order ?? order,
          lpForwardPoints: updated.lp_forward_points ?? forwardPoints,
          lpBackwardPoints: updated.lp_backward_points ?? backwardPoints,
        }));
        setDirty(true);
        invalidateAutoAssign();
        void refreshMultipletsAndLinks();
        void refreshStudy1DTraces();
        toast("ok", mode === "off" ? "1D Linear Prediction disabled" : `Applied 1D LP (${mode}, order ${order})`);
      } catch (err) {
        toast("error", `1D Linear Prediction failed: ${errorText(err)}`);
      }
    },
    [invalidateAutoAssign, refreshMultipletsAndLinks, refreshStudy1DTraces, toast],
  );

  const handleApply2DLinearPrediction = useCallback(
    async (enabled: boolean, order: number, points: number) => {
      try {
        const rawUpdated = await nmrSet2dLinearPrediction(enabled, order, points);
        const loaded = normalizeSpectrum2D(rawUpdated, rawUpdated.loaded_path || spectrum2DRef.current?.loaded_path || "2d");
        setSpectrum2D(loaded);
        setDirty(true);
        const frameRes = await render2DFrameNmr2({
          spectrum_id: loaded.id,
          experiment: loaded.experiment,
          base_level: Math.max(1e-4, (loaded.base_level || 0.12) * contourThresholdRef.current),
          num_levels: contourLevelsRef.current,
          include_negative: contourPolarityRef.current !== "positive",
          f2_min_ppm: last2DViewportRef.current?.f2Low ?? loaded.f2_min_ppm,
          f2_max_ppm: last2DViewportRef.current?.f2High ?? loaded.f2_max_ppm,
          f1_min_ppm: last2DViewportRef.current?.f1Low ?? loaded.f1_min_ppm,
          f1_max_ppm: last2DViewportRef.current?.f1High ?? loaded.f1_max_ppm,
        });
        setNmr2Frame(filterContourFrameByPolarity(frameRes.frame, contourPolarityRef.current));
        toast("ok", enabled ? `Applied 2D F1 LP (order ${order}, +${points} pts)` : "2D F1 Linear Prediction disabled");
      } catch (err) {
        toast("error", `2D F1 Linear Prediction failed: ${errorText(err)}`);
      }
    },
    [toast],
  );

  const displayLoaded2DSpectrum = useCallback(
    async (rawLoaded: Spectrum2DLoadedDto, sourcePath: string) => {
      const loaded = normalizeSpectrum2D(rawLoaded, sourcePath);
      const shouldAutoPick = autoPick2DOnOpenRef.current;
      const initialPeaks = shouldAutoPick ? adaptCrossPeaks2D(loaded.cross_peaks) : [];
      setSpectrum2D(loaded);
      setCrossPeaks2D(initialPeaks);
      setIs2DView(true);
      setHomeOpen(false);
      setActiveMode("spectra");
      setContourThreshold(1.0);
      contourThresholdRef.current = 1.0;
      last2DViewportRef.current = null;
      setRequested2DView(null);
      setActiveSpectrumId(loaded.id);
      const [frameRes, peaksRes] = await Promise.all([
        render2DFrameNmr2({
          spectrum_id: loaded.id,
          experiment: loaded.experiment,
          base_level: Math.max(1e-4, loaded.base_level || 0.12),
          num_levels: contourLevelsRef.current,
          include_negative: contourPolarityRef.current !== "positive",
          f2_min_ppm: loaded.f2_min_ppm,
          f2_max_ppm: loaded.f2_max_ppm,
          f1_min_ppm: loaded.f1_min_ppm,
          f1_max_ppm: loaded.f1_max_ppm,
        }),
        shouldAutoPick
          ? pick2DPeaks({ spectrum_id: loaded.id }).catch(() => [])
          : Promise.resolve([]),
      ]);
      setNmr2Frame(filterContourFrameByPolarity(frameRes.frame, contourPolarityRef.current));
      const pickedPeaks = shouldAutoPick ? adaptCrossPeaks2D(peaksRes) : [];
      setCrossPeaks2D(pickedPeaks.length > 0 ? pickedPeaks : initialPeaks);
      void autoAttachStudy1DProjectionsFor2D(loaded);
    },
    [autoAttachStudy1DProjectionsFor2D],
  );

  const handleOpenDetectedNmrSelection = useCallback(
    async (sourcePath: string, selectedIds?: readonly string[]) => {
      setNmrPickerState((prev) => (prev.open ? { ...prev, busy: true } : prev));
      try {
        const res = await spectraOpenDetectedNmr(
          sourcePath,
          selectedIds ?? null,
          !autoPick2DOnOpenRef.current,
        );
        if (res.study) {
          applyStudy(res.study, false);
        }
        const active1d = res.active_1d ?? res.opened_1d?.[0] ?? null;
        const active2d = res.active_2d ?? res.opened_2d?.[0] ?? null;
        if (res.active_dimension === "2d" || (active2d && !active1d)) {
          if (active2d) {
            await displayLoaded2DSpectrum(active2d, active2d.loaded_path || sourcePath);
          }
        } else if (active1d) {
          setIs2DView(false);
          applyLoaded(active1d);
        } else if (active2d) {
          await displayLoaded2DSpectrum(active2d, active2d.loaded_path || sourcePath);
        }
        setDirty(true);
        void refreshCompoundSpectraFor();
        void refreshStudy1DTraces();
        const n1 = res.opened_1d?.length ?? (active1d ? 1 : 0);
        const n2 = res.opened_2d?.length ?? (active2d ? 1 : 0);
        toast(
          "ok",
          res.message ||
            `Opened ${n1 + n2} NMR experiment${n1 + n2 === 1 ? "" : "s"}${n1 > 0 && n2 > 0 ? ` (${n1} 1D, ${n2} 2D)` : ""}`,
        );
        setNmrPickerState({ open: false, sourcePath: "", experiments: [], busy: false });
      } catch (err) {
        setNmrPickerState((prev) => ({ ...prev, busy: false }));
        toast("error", `Open NMR failed: ${errorText(err)}`);
      }
    },
    [applyLoaded, applyStudy, displayLoaded2DSpectrum, refreshCompoundSpectraFor, refreshStudy1DTraces, toast],
  );

  const handleScanAndOpenNmrPath = useCallback(
    async (path: string) => {
      const clean = path.trim();
      if (!clean) return;
      try {
        const discovered = await spectraScanNmrPath(clean);
        if (discovered.length === 1) {
          await handleOpenDetectedNmrSelection(clean, [discovered[0]!.id]);
          return;
        }
        if (discovered.length > 1) {
          setHomeOpen(false);
          setActiveMode("spectra");
          setNmrPickerState({
            open: true,
            sourcePath: clean,
            experiments: discovered,
            busy: false,
          });
          return;
        }
      } catch {
        // Fall through to legacy 1D/2D loaders if scan is unavailable
      }
      // Graceful fallback when scan finds 0 or backend command is unavailable
      try {
        const imp = await importBrukerPath(clean);
        setIs2DView(false);
        applyImport(imp);
        void refreshCompoundSpectraFor();
        void refreshStudy1DTraces();
      } catch (err1d) {
        try {
          await handleLoad2DSpectrum(clean, true);
        } catch {
          toast("error", `Could not open NMR data at "${fileNameOf(clean)}": ${errorText(err1d)}`);
        }
      }
    },
    [
      applyImport,
      handleLoad2DSpectrum,
      handleOpenDetectedNmrSelection,
      refreshCompoundSpectraFor,
      refreshStudy1DTraces,
      toast,
    ],
  );

  const handleOpenUnifiedNmrFolder = useCallback(async () => {
    if (isDesktopNativeRuntime()) {
      try {
        const folder = await pick2DSpectrumPath(true);
        if (!folder || !folder.trim()) return;
        await handleScanAndOpenNmrPath(folder);
      } catch (err) {
        toast("error", `Open NMR folder failed: ${errorText(err)}`);
      }
      return;
    }
    await handlePickBruker(true);
  }, [handlePickBruker, handleScanAndOpenNmrPath, toast]);

  const handleOpenUnifiedNmrFiles = useCallback(async () => {
    let paths: readonly string[] = [];
    try {
      paths = await pickBrukerFilesDialog();
    } catch (err) {
      toast("error", errorText(err));
      return;
    }
    if (paths.length === 0) return;
    if (paths.length === 1) {
      await handleScanAndOpenNmrPath(paths[0]!);
      return;
    }
    for (const p of paths) {
      await handleScanAndOpenNmrPath(p);
    }
  }, [handleScanAndOpenNmrPath, toast]);

  const handleDeleteManualPeak = useCallback(
    async (peakId: string) => {
      let removedManual = false;
      let manualErr: unknown = null;
      try {
        const nextPeaks = await deleteManualPeak(peakId);
        if (Array.isArray(nextPeaks)) {
          setManualPeaks(nextPeaks);
        }
        removedManual = true;
      } catch (err) {
        manualErr = err;
      }

      let removedMultiplet = false;
      let multipletErr: unknown = null;
      if (!removedManual || multipletsRef.current.some((m) => m.id === peakId)) {
        multipletsSeqRef.current += 1;
        const seq = multipletsSeqRef.current;
        try {
          const list = await spectraDeleteMultiplet(peakId);
          if (seq === multipletsSeqRef.current) {
            setMultiplets(list);
          }
          removedMultiplet = true;
        } catch (err) {
          multipletErr = err;
        }
      }

      if (removedManual || removedMultiplet) {
        if (removedMultiplet) invalidateAutoAssign();
        setDirty(true);
        void refreshMultipletsAndLinks();
        toast("info", `Removed peak ${peakId}`);
      } else {
        toast("error", `Delete peak failed: ${errorText(multipletErr ?? manualErr)}`);
      }
    },
    [invalidateAutoAssign, refreshMultipletsAndLinks, toast],
  );

  const handleEditMultiplet = useCallback(
    async (id: string, patch: MultipletEditPatch) => {
      try {
        const list = await editMultiplet({
          id,
          label: patch.label ?? null,
          multiplicity: patch.multiplicity ?? null,
          j_hz: patch.j_hz ?? null,
        });
        setMultiplets(list);
        setDirty(true);
        invalidateAutoAssign();
        toast("ok", `Updated multiplet ${patch.label || id}`);
      } catch (err) {
        toast("error", `Edit multiplet failed: ${errorText(err)}`);
      }
    },
    [invalidateAutoAssign, toast],
  );

  const handleMergeMultiplets = useCallback(
    async (ids: readonly string[]) => {
      if (ids.length < 2) return;
      try {
        const list = await mergeMultiplets(ids);
        setMultiplets(list);
        setDirty(true);
        invalidateAutoAssign();
        toast("ok", `Merged ${ids.length} multiplets`);
      } catch (err) {
        toast("error", `Merge multiplets failed: ${errorText(err)}`);
      }
    },
    [invalidateAutoAssign, toast],
  );

  const handleSplitMultiplet = useCallback(
    async (id: string, splitPpm?: number) => {
      const target = multipletsRef.current.find((m) => m.id === id);
      const cut = splitPpm ?? target?.ppm_center;
      if (cut === undefined || !Number.isFinite(cut)) return;
      try {
        const list = await splitMultiplet(id, cut);
        setMultiplets(list);
        setDirty(true);
        invalidateAutoAssign();
        toast("ok", `Split multiplet ${target ? multipletDisplayLabel(target) : id}`);
      } catch (err) {
        toast("error", `Split multiplet failed: ${errorText(err)}`);
      }
    },
    [invalidateAutoAssign, toast],
  );

  const handleAddBaselineKnot = useCallback(
    (ppm?: number) => {
      if (topspinLocked()) return;
      const val = Number.isFinite(ppm) ? Number(ppm!.toFixed(3)) : Number(spectraRef.current.pivotPpm.toFixed(3));
      const next = [...baselineKnotsPpm, val].sort((a, b) => b - a);
      setBaselineMode("spline_knots");
      setBaselineKnotsPpm(next);
      void handleUpdateProcessingParams({ baselineMode: "spline_knots", splineKnotsPpm: next });
    },
    [baselineKnotsPpm, handleUpdateProcessingParams, topspinLocked],
  );

  const handleClearBaselineKnots = useCallback(() => {
    if (topspinLocked()) return;
    setBaselineKnotsPpm([]);
    void handleUpdateProcessingParams({ baselineMode: "spline_knots", splineKnotsPpm: [] });
  }, [handleUpdateProcessingParams, topspinLocked]);

  const handleBaselineKnotsChange = useCallback(
    (knots: number[]) => {
      if (topspinLocked()) return;
      setBaselineKnotsPpm(knots);
      void handleUpdateProcessingParams({ baselineMode: "spline_knots", splineKnotsPpm: knots });
    },
    [handleUpdateProcessingParams, topspinLocked],
  );

  const impuritiesRef = useRef(impurities);
  impuritiesRef.current = impurities;
  /** Takes the ticked impurities out of the integrals, or brings them back. */
  const applyImpurities = useCallback(
    async (list: readonly TraceImpurityDto[], exclude: boolean): Promise<readonly MultipletDto[]> => {
      try {
        multipletsSeqRef.current += 1;
        const seq = multipletsSeqRef.current;
        const before = multipletsRef.current.length;
        const next = await excludeImpurities(exclude ? impuritySignals(list) : []);
        const freshLinks = await assignListLinks();
        if (seq !== multipletsSeqRef.current) return [];
        setMultiplets(next);
        setAssignLinks(freshLinks);
        if (next.length === before) return next;
        invalidateAutoAssign();
        setDirty(true);
        const n = Math.abs(before - next.length);
        const signals = `${n} signal${n === 1 ? "" : "s"}`;
        toast("ok", next.length < before ? `${signals} of impurities left out of the integrals` : `${signals} integrated again`);
        return next;
      } catch (err) {
        toast("error", `Impurities could not be left out: ${errorText(err)}`);
        return [];
      }
    },
    [invalidateAutoAssign, toast],
  );
  /** Says once which impurities could not be left out. */
  const warnOverlaps = useCallback(
    (list: readonly TraceImpurityDto[], integrated: readonly MultipletDto[]) => {
      const under = excludeImpuritiesRef.current ? overlappingImpurities(list, integrated) : [];
      if (under.length > 0) toast("info", `Still integrated, under signals of the compound: ${under.join(", ")}`);
    },
    [toast],
  );

  // The places belong to this spectrum with this axis. On another one they would mark the wrong signals.
  const impurityAxisKey = `${activeSpectrumId ?? ""}|${spectra.solventRefDeltaPpm ?? ""}|${spectra.manualShiftDeltaPpm}`;
  const impurityAxisRef = useRef(impurityAxisKey);
  useEffect(() => {
    if (impurityAxisRef.current === impurityAxisKey) return;
    impurityAxisRef.current = impurityAxisKey;
    setImpurities([]);
  }, [impurityAxisKey]);

  const handleDetectImpurities = useCallback(async () => {
    try {
      const res = await detectNmrImpurities({
        solvent: spectraRef.current.solventName || "CDCl3",
        nucleus: spectraRef.current.nucleus || "1H",
      });
      const adapted = adaptImpurityMatches(res);
      setImpurities(adapted);
      setShowImpurityBadges(true);
      if (adapted.length > 0) {
        const sure = adapted.filter((i) => i.present).map((i) => i.short_name);
        const rest = adapted.length - sure.length;
        toast(
          sure.length > 0 ? "ok" : "info",
          `${sure.length > 0 ? `Likely impurities: ${sure.join(", ")}` : "No sure impurity"}${rest > 0 ? ` · ${rest} possible, not ticked` : ""}`,
        );
        if (excludeImpuritiesRef.current && sure.length > 0) {
          warnOverlaps(adapted, await applyImpurities(adapted, true));
        }
      } else {
        toast("info", `No Fulmer trace impurities detected in ${spectraRef.current.solventName || "solvent"}`);
      }
    } catch (err) {
      toast("error", `Impurity detection failed: ${errorText(err)}`);
    }
  }, [applyImpurities, toast, warnOverlaps]);

  const handleToggleExcludeImpurities = useCallback(
    (exclude: boolean) => {
      setExcludeImpuritiesFromIntegration(exclude);
      excludeImpuritiesRef.current = exclude;
      void applyImpurities(impuritiesRef.current, exclude).then((left) => warnOverlaps(impuritiesRef.current, left));
    },
    [applyImpurities, warnOverlaps],
  );

  const handleToggleImpurityPresent = useCallback(
    (shortName: string, present: boolean) => {
      const next = impuritiesRef.current.map((imp) => (imp.short_name === shortName ? { ...imp, present } : imp));
      setImpurities(next);
      if (!excludeImpuritiesRef.current) return;
      void applyImpurities(next, true).then((left) => {
        if (present) warnOverlaps(next.filter((imp) => imp.short_name === shortName), left);
      });
    },
    [applyImpurities, warnOverlaps],
  );

  const impurityMarkers = useMemo<readonly SpectraImpurityMarker[]>(() => {
    if (!showImpurityBadges || impurities.length === 0) return [];
    const out: SpectraImpurityMarker[] = [];
    for (const imp of impurities) {
      if (!imp.present) continue;
      if (imp.matched_peaks && imp.matched_peaks.length > 0) {
        for (const pk of imp.matched_peaks) {
          if (Number.isFinite(pk.observed_ppm)) {
            out.push({
              ppm: pk.observed_ppm,
              label: imp.short_name,
              compound: imp.compound,
              confidence: imp.confidence,
            });
          }
        }
      } else if (imp.shifts_ppm) {
        for (const ppm of imp.shifts_ppm) {
          if (Number.isFinite(ppm)) {
            out.push({
              ppm,
              label: imp.short_name,
              compound: imp.compound,
              confidence: imp.confidence,
            });
          }
        }
      }
    }
    return out;
  }, [impurities, showImpurityBadges]);

  const handleRunDeconvolution = useCallback(
    async (req: DeconvRequest) => {
      if (deconvBusy) return;
      setDeconvBusy(true);
      try {
        const model =
          req.model === "Lorentzian"
            ? "lorentzian"
            : req.model === "Gaussian"
              ? "gaussian"
              : "pseudo_voigt";
        const res = await deconvolveNmrRegion({
          ppm_high: req.ppmHigh,
          ppm_low: req.ppmLow,
          model,
          max_peaks: req.maxPeaks ?? 20,
          sfo1_mhz: spectraRef.current.spectrometerMhz,
        });
        setDeconvResult({
          model: req.model,
          components: res.components,
          r_squared: res.r_squared,
          residual_rms: res.residual_rms,
          iterations: res.iterations,
          converged: res.converged,
        });
        setDeconvOverlay(buildDeconvOverlay(res, req.ppmHigh, req.ppmLow));
        setDeconvRegion([req.ppmHigh, req.ppmLow]);
        toast(
          "ok",
          `Deconvolved ${res.components.length} ${req.model} peak${res.components.length === 1 ? "" : "s"} (R² = ${res.r_squared.toFixed(4)})`,
        );
      } catch (err) {
        toast("error", `Deconvolution failed: ${errorText(err)}`);
      } finally {
        setDeconvBusy(false);
      }
    },
    [deconvBusy, toast],
  );

  /** The line shape for the region that is being chosen; the next region dragged is fitted, not integrated. */
  const [deconvModel, setDeconvModel] = useState<DeconvRequest["model"] | null>(null);
  useEffect(() => {
    if (!spectra.integrateActive) setDeconvModel(null);
  }, [spectra.integrateActive]);
  const handleRegionDragged = (hi: number, lo: number): void => {
    if (deconvModel === null) {
      void handleAddIntegralRegion(hi, lo);
      return;
    }
    setSpectra((p) => ({ ...p, integrateActive: false }));
    void handleRunDeconvolution({ model: deconvModel, ppmHigh: Math.max(hi, lo), ppmLow: Math.min(hi, lo) });
  };

  const handleSignalsFromFit = useCallback(async () => {
    if (!deconvResult || !deconvRegion) return;
    try {
      const list = await spectraSignalsFromFit(
        deconvRegion[0],
        deconvRegion[1],
        // The fit counts the far tails of a Lorentzian line as well, about 15 % of it, which an ordinary
        // integral leaves out. Without them the numbers go together with the other integrals.
        deconvResult.components.map(
          (c) => [c.center_ppm, c.analytical_area * (1 - 0.15 * (c.eta ?? 1)), c.fwhm_ppm] as const,
        ),
      );
      setMultiplets(list);
      setDirty(true);
      invalidateAutoAssign();
      toast("ok", "Signals made from the fit. Put each multiplet together with Add peak");
    } catch (err) {
      toast("error", `No signals were made: ${errorText(err)}`);
    }
  }, [deconvRegion, deconvResult, invalidateAutoAssign, setMultiplets, toast]);

  /** Fitted peaks that were put together to a signal are drawn as one shape. */
  const shownDeconvOverlay = useMemo(() => {
    const fitted = multiplets.filter((m) => m.fitted && (m.lines_ppm ?? []).length > 1);
    if (!deconvOverlay || fitted.length === 0) return deconvOverlay;
    const same = 0.05 / Math.max(1, spectra.spectrometerMhz);
    const rest = [...(deconvOverlay.components ?? [])];
    const joined = fitted.flatMap((m) => {
      const own = (m.lines_ppm ?? []).flatMap((ppm) => {
        const at = rest.findIndex((c) => Math.abs((c.centerPpm ?? NaN) - ppm) < same);
        return at < 0 ? [] : rest.splice(at, 1);
      });
      const first = own[0];
      if (!first) return [];
      return [{ centerPpm: m.ppm_center, curve: first.curve.map((_, i) => own.reduce((sum, c) => sum + (c.curve[i] ?? 0), 0)) }];
    });
    return { ...deconvOverlay, components: [...joined, ...rest] };
  }, [deconvOverlay, multiplets, spectra.spectrometerMhz]);

  const handleComputeQnmr = useCallback(
    async (req: QnmrComputeRequest): Promise<boolean> => {
      try {
        const res = await computeQnmrPurity({
          mode: {
            kind: "internal_standard",
            std_name: req.standardName,
            std_mass_mg: req.stdMassMg,
            std_mw: req.stdMw,
            std_purity_pct: req.stdPurityPct,
            std_protons: req.stdProtons,
            std_integral: req.stdIntegral,
          },
          analyte: {
            analyte_name: propertiesRef.current.label || "Analyte",
            analyte_mass_mg: req.sampleMassMg,
            analyte_mw: req.sampleMw,
            signals: [
              {
                label: "Primary Signal",
                ppm: spectraRef.current.pivotPpm,
                num_protons: req.sampleProtons,
                integral: req.sampleIntegral,
              },
            ],
          },
        });
        setQnmrResult(res);
        toast("ok", `qNMR purity: ${res.mean_purity_pct.toFixed(2)}% w/w`);
        return true;
      } catch (err) {
        toast("error", `qNMR calculation failed: ${errorText(err)}`);
        return false;
      }
    },
    [toast],
  );

  const handleSelectNucleus = useCallback(
    (nuc: NmrNucleusId) => {
      const matchingExp = experiments.find((exp) =>
        exp.nucleus.toUpperCase().replace(/[^A-Z0-9]/g, "") === nuc.toUpperCase().replace(/[^A-Z0-9]/g, ""),
      );
      if (matchingExp) {
        void handleSelectExperiment(matchingExp);
        return;
      }
      setSpectra((prev) => ({ ...prev, nucleus: nuc }));
      setStatusMessage(`Active NMR nucleus: ${nuc}`);
    },
    [experiments, handleSelectExperiment],
  );

  // ------------------------------------------------------------------ v0.5-v1.0 Draw, Study, 3D, Modals, Export & AI Upgrades
  const handleToggleCipLabels = useCallback(async () => {
    const next = !showCipLabelsRef.current;
    setShowCipLabels(next);
    showCipLabelsRef.current = next;
    try {
      await setLayoutAnnotationOptions({
        showCipLabels: next,
        showAtomNumbers: showAtomNumbersRef.current,
      });
      await refreshScene();
      toast("info", next ? "CIP (R/S/E/Z) stereocenter labels enabled" : "CIP labels hidden");
    } catch (err) {
      toast("error", `CIP toggle failed: ${errorText(err)}`);
    }
  }, [refreshScene, toast]);

  const handleToggleAtomNumbers = useCallback(async () => {
    const next = !showAtomNumbersRef.current;
    setShowAtomNumbers(next);
    showAtomNumbersRef.current = next;
    try {
      await setLayoutAnnotationOptions({
        showCipLabels: showCipLabelsRef.current,
        showAtomNumbers: next,
      });
      await refreshScene();
      toast("info", next ? "Atom index numbers enabled" : "Atom index numbers hidden");
    } catch (err) {
      toast("error", `Atom numbers toggle failed: ${errorText(err)}`);
    }
  }, [refreshScene, toast]);

  const handleCheckMechanism = useCallback(async () => {
    if (mechanismCheckBusy) return;
    setMechanismCheckBusy(true);
    try {
      const arrows = buildMechanismArrowsFromScene(sceneJsonRef.current);
      const res = await checkMechanismStep({ arrows, apply_to_scene: false });
      if (res.ok && res.valid) {
        const msg =
          res.diagnostics?.[0] ||
          `Mechanism step valid (${arrows.length} curved arrow${arrows.length === 1 ? "" : "s"}, net charge ${res.initial_net_charge} -> ${res.final_net_charge})`;
        toast("ok", msg);
      } else {
        const msg =
          res.diagnostics?.[0] ||
          res.error ||
          "Draw at least one curved mechanism arrow (E -> Curved or Fishhook) to check a step";
        toast("info", msg);
      }
    } catch (err) {
      toast("info", errorText(err));
    } finally {
      setMechanismCheckBusy(false);
    }
  }, [mechanismCheckBusy, toast]);

  const handleSelectSpectrum = useCallback(
    async (compoundId: string, spectrumId: string) => {
      try {
        if (compoundId && compoundId !== study?.active_id) {
          const st = await selectCompound(compoundId);
          applyStudy(st, false);
          await refreshScene();
        }
        const res = await selectCompoundSpectrum(spectrumId);
        setActiveSpectrumId(spectrumId);
        if (res.dimension === "2d" || res.spectra_2d) {
          let loaded: Spectrum2DLoadedDto;
          if (res.spectra_2d) {
            loaded = normalizeSpectrum2D(
              res.spectra_2d,
              res.source_path || res.spectra_2d.loaded_path || spectrumId,
            );
          } else if (res.source_path && res.source_path.trim()) {
            const rawLoaded = await load2DSpectrum(res.source_path.trim());
            loaded = normalizeSpectrum2D(rawLoaded, res.source_path.trim());
          } else {
            const notice = "Raw 2D data not stored in this study file. Pick a 2D folder to relocate.";
            setStatusMessage(notice);
            toast("info", notice);
            return;
          }
          // Peaks that were changed by hand are shown as they were left.
          const kept = res.markers_2d_edited === true;
          const shouldAutoPick = autoPick2DOnOpenRef.current && !kept;
          const initialPeaks = shouldAutoPick || kept ? adaptCrossPeaks2D(loaded.cross_peaks) : [];
          setSpectrum2D(loaded);
          setCrossPeaks2D(initialPeaks);
          setIs2DView(true);
          setActiveMode("spectra");
          setContourThreshold(1.0);
          contourThresholdRef.current = 1.0;
          last2DViewportRef.current = null;
          setRequested2DView(null);
          const [frameRes, peaksRes] = await Promise.all([
            render2DFrameNmr2({
              spectrum_id: loaded.id,
              experiment: loaded.experiment,
              base_level: Math.max(1e-4, loaded.base_level || 0.12),
              num_levels: contourLevelsRef.current,
              include_negative: contourPolarityRef.current !== "positive",
              f2_min_ppm: loaded.f2_min_ppm,
              f2_max_ppm: loaded.f2_max_ppm,
              f1_min_ppm: loaded.f1_min_ppm,
              f1_max_ppm: loaded.f1_max_ppm,
            }),
            shouldAutoPick
              ? pick2DPeaks({ spectrum_id: loaded.id }).catch(() => [])
              : Promise.resolve([]),
          ]);
          setNmr2Frame(filterContourFrameByPolarity(frameRes.frame, contourPolarityRef.current));
          const pickedPeaks = shouldAutoPick ? adaptCrossPeaks2D(peaksRes) : [];
          setCrossPeaks2D(pickedPeaks.length > 0 ? pickedPeaks : initialPeaks);
          void autoAttachStudy1DProjectionsFor2D(loaded);
          toast("ok", res.message || `Loaded 2D ${loaded.experiment}`);
        } else if (res.spectra_1d) {
          setIs2DView(false);
          applyLoaded(res.spectra_1d, false);
          toast("ok", res.message || `Loaded ${res.spectra_1d.name}`);
        } else if (res.dimension === "lcms" && res.source_path) {
          const run = await loadMzml(res.source_path);
          const resolvedPath = run.loaded_path || res.source_path;
          setActiveMzmlPath(resolvedPath);
          loadedMzmlPathRef.current = resolvedPath;
          toast("ok", `Loaded LC-HRMS/MS run ${run.name} (${run.spectrum_count} scans)`);
        }
      } catch (err) {
        toast("error", `Spectrum switch failed: ${errorText(err)}`);
      }
    },
    [applyLoaded, applyStudy, autoAttachStudy1DProjectionsFor2D, refreshScene, study?.active_id, toast],
  );

  // Going to Spectra from a compound that has none (a scheme, for example) shows the spectrum seen
  // last in this file, or its first one. Going back to Draw returns to that compound.
  const lastShownSpectrumRef = useRef(new Map<number | null, { compoundId: string; spectrumId: string }>());
  const leftForSpectrumRef = useRef<{ fileId: number | null; from: string; to: string } | null>(null);
  const activeId = study?.active_id;
  useEffect(() => {
    if (!activeId || !activeSpectrumId) return;
    if (!(spectraByCompound[activeId] ?? []).some((s) => s.id === activeSpectrumId)) return;
    lastShownSpectrumRef.current.set(activeStudyFileId, { compoundId: activeId, spectrumId: activeSpectrumId });
  }, [activeId, activeSpectrumId, activeStudyFileId, spectraByCompound]);
  showSpectrumOfFileRef.current = (from, to) => {
    const left = leftForSpectrumRef.current;
    if (to === "draw") {
      leftForSpectrumRef.current = null;
      if (left && left.fileId === activeStudyFileId && left.to === activeId) handleSelectCompound(left.from);
      return;
    }
    if (to !== "spectra" || from === "spectra" || !activeId) return;
    if ((spectraByCompound[activeId] ?? []).length > 0) return;
    const has = (compoundId: string, spectrumId: string): boolean =>
      (spectraByCompound[compoundId] ?? []).some((s) => s.id === spectrumId);
    const last = lastShownSpectrumRef.current.get(activeStudyFileId);
    const first = study?.compounds.find((c) => (spectraByCompound[c.id] ?? []).length > 0);
    const target =
      last && has(last.compoundId, last.spectrumId)
        ? last
        : first && { compoundId: first.id, spectrumId: spectraByCompound[first.id]![0]!.id };
    if (!target) return;
    leftForSpectrumRef.current = { fileId: activeStudyFileId, from: activeId, to: target.compoundId };
    void handleSelectSpectrum(target.compoundId, target.spectrumId);
  };

  const handleOpenStudyFile = useCallback(
    async (fileId: number, compoundId?: string, spectrumId?: string) => {
      if (!(await switchStudyFile(fileId, compoundId))) return;
      if (compoundId && spectrumId) {
        setActiveMode("spectra");
        await handleSelectSpectrum(compoundId, spectrumId);
      }
    },
    [handleSelectSpectrum, switchStudyFile],
  );

  const handleCloseStudyFile = useCallback(
    async (fileId: number) => {
      const file = studyFiles.find((f) => f.id === fileId);
      // An unsaved file is shown before the question about it.
      if (file && !file.active && file.dirty && !(await switchStudyFile(fileId))) return;
      if (file && !file.active && !file.dirty) {
        try {
          await closeStudyFile(fileId);
          perFileTransientRef.current.delete(fileId);
          setFoldedFileIds((prev) => {
            if (!prev.has(fileId)) return prev;
            const next = new Set(prev);
            next.delete(fileId);
            return next;
          });
          setStudyFiles(await getStudyFiles());
        } catch (err) {
          toast("error", `Could not close file: ${errorText(err)}`);
        }
        return;
      }
      await requestOpen({ kind: "close_file", id: fileId });
    },
    [requestOpen, studyFiles, switchStudyFile, toast],
  );

  const activeFileFolded = studyFiles.some((f) => f.active && foldedFileIds.has(f.id));
  const handleToggleStudyFileFold = useCallback((fileId: number) => {
    setFoldedFileIds((prev) => {
      const next = new Set(prev);
      if (!next.delete(fileId)) next.add(fileId);
      return next;
    });
  }, []);

  const handleUnfoldStudyFile = useCallback((fileId: number) => {
    setFoldedFileIds((prev) => {
      if (!prev.has(fileId)) return prev;
      const next = new Set(prev);
      next.delete(fileId);
      return next;
    });
  }, []);

  const handleReorderCompounds = useCallback(
    async (orderedIds: string[]) => {
      try {
        const next = await reorderCompounds(orderedIds);
        applyStudy(next);
        setDirty(true);
        toast("ok", "Reordered study compounds");
      } catch (err) {
        toast("error", `Reorder failed: ${errorText(err)}`);
      }
    },
    [applyStudy, toast],
  );

  /** The spectrum on screen left the study: shows its neighbour in `list`, or nothing. */
  const showInsteadOf = useCallback(
    async (compoundId: string, spectrumId: string, list: readonly CompoundSpectrumBadge[]) => {
      const at = list.findIndex((s) => s.id === spectrumId);
      const neighbour = list[at + 1] ?? list[at - 1];
      if (neighbour) {
        await handleSelectSpectrum(compoundId, neighbour.id);
        return;
      }
      setActiveSpectrumId(undefined);
      setIs2DView(false);
      setSpectrum2D(null);
      setNmr2Frame(null);
      setCrossPeaks2D([]);
    },
    [handleSelectSpectrum],
  );

  const handleMoveSpectrum = useCallback(
    async (move: SpectrumMove) => {
      try {
        const shownFile = studyFiles.find((f) => f.active)?.id;
        const sourceFileId = move.sourceFileId ?? shownFile;
        const targetFileId = move.targetFileId ?? shownFile;
        if (sourceFileId === targetFileId && move.sourceCompoundId === move.targetCompoundId) {
          const ids =
            sourceFileId === shownFile
              ? (spectraByCompound[move.sourceCompoundId] ?? []).map((b) => b.id)
              : (studyFiles.find((f) => f.id === sourceFileId)?.compounds.find((c) => c.id === move.sourceCompoundId)
                  ?.spectra ?? []).map((b) => b.id);
          if (!movedBefore(ids, move.spectrumId, move.beforeId)) return;
        }
        if (
          sourceFileId !== undefined &&
          targetFileId !== undefined &&
          (sourceFileId !== shownFile || targetFileId !== shownFile)
        ) {
          const list = spectraByCompound[move.sourceCompoundId] ?? [];
          const leaves = sourceFileId === shownFile;
          const wasShown = leaves && move.spectrumId === activeSpectrumId;
          const moved = await moveSpectrumBetweenFiles({
            spectrumId: move.spectrumId,
            sourceFileId,
            sourceCompoundId: move.sourceCompoundId,
            targetFileId,
            targetCompoundId: move.targetCompoundId,
            beforeId: move.beforeId,
          });
          applyStudy(moved.study, wasShown);
          if (leaves) {
            const scopedId = buildScopedOverlayTraceId(sourceFileId, {
              id: move.spectrumId,
              compound_id: move.sourceCompoundId,
              spectrum_id: move.spectrumId,
            });
            const legacyId = `${move.sourceCompoundId}::${move.spectrumId}`;
            setOverlayTraces((prev) => prev.filter((t) => t.id !== scopedId && t.id !== legacyId));
          }
          setStudyFiles(await getStudyFiles());
          void refreshStudy1DTraces();
          if (wasShown) await showInsteadOf(move.sourceCompoundId, move.spectrumId, list);
          const target = studyFiles.find((f) => f.id === targetFileId);
          const label = target?.compounds.find((c) => c.id === move.targetCompoundId)?.label;
          toast("ok", `Moved spectrum to ${[target?.name.replace(/\.chemz$/i, ""), label].filter(Boolean).join(" · ")}`);
          return;
        }
        const moved = await moveSpectrum(move);
        applyStudy(moved.study);
        setDirty(true);
        if (move.sourceCompoundId !== move.targetCompoundId) {
          void refreshStudy1DTraces();
          const label = moved.study.compounds.find((c) => c.id === move.targetCompoundId)?.label;
          toast("ok", `Moved spectrum to ${label ?? move.targetCompoundId}`);
          // The moved spectrum was on screen: keep showing it, now in its new compound.
          if (move.spectrumId === activeSpectrumId) {
            await handleSelectSpectrum(move.targetCompoundId, moved.spectrum_id);
          }
        }
      } catch (err) {
        toast("error", `Move spectrum failed: ${errorText(err)}`);
      }
    },
    [activeSpectrumId, applyStudy, handleSelectSpectrum, refreshStudy1DTraces, showInsteadOf, spectraByCompound, studyFiles, toast],
  );

  const onOpenStudyFile = useCallback(
    (fileId: number, compoundId?: string, spectrumId?: string) => {
      void handleOpenStudyFile(fileId, compoundId, spectrumId);
    },
    [handleOpenStudyFile],
  );

  const onCloseStudyFile = useCallback(
    (fileId: number) => {
      void handleCloseStudyFile(fileId);
    },
    [handleCloseStudyFile],
  );

  const onMoveStudyFile = useCallback(
    (fileId: number, beforeId: number | null) => {
      const order = movedBefore(studyFiles.map((f) => f.id), fileId, beforeId);
      if (!order) return;
      reorderStudyFiles(order)
        .then(setStudyFiles)
        .catch((err: unknown) => toast("error", `Files were not reordered: ${errorText(err)}`));
    },
    [studyFiles, toast],
  );

  useSidebarDropHandlers(
    useMemo(
      () => ({
        onDrop: (item: DragItem, place: DropPlace) => {
          if (item.kind === "file" && place.kind === "file") {
            onMoveStudyFile(item.fileId, place.beforeId);
          } else if (item.kind === "compound" && place.kind === "compound") {
            const next = movedBefore((study?.compounds ?? []).map((c) => c.id), item.id, place.beforeId);
            if (next) void handleReorderCompounds(next);
          } else if (item.kind === "spectrum" && place.kind === "spectrum") {
            void handleMoveSpectrum({
              sourceFileId: item.fileId,
              targetFileId: place.fileId,
              spectrumId: item.id,
              sourceCompoundId: item.compoundId,
              targetCompoundId: place.compoundId,
              beforeId: place.beforeId,
            });
          }
        },
        onOverFile: handleUnfoldStudyFile,
      }),
      [handleMoveSpectrum, handleReorderCompounds, handleUnfoldStudyFile, onMoveStudyFile, study?.compounds],
    ),
  );

  const studyFileNodes = useMemo(
    () => ({
      filesBefore: (
        <StudyFiles
          files={studyFiles}
          part="before"
          foldedFileIds={foldedFileIds}
          onToggleFold={handleToggleStudyFileFold}
          onOpen={onOpenStudyFile}
          onClose={onCloseStudyFile}
          onMoveFile={onMoveStudyFile}
        />
      ),
      filesAfter: (
        <StudyFiles
          files={studyFiles}
          part="after"
          foldedFileIds={foldedFileIds}
          onToggleFold={handleToggleStudyFileFold}
          onOpen={onOpenStudyFile}
          onClose={onCloseStudyFile}
          onMoveFile={onMoveStudyFile}
        />
      ),
    }),
    [
      foldedFileIds,
      handleToggleStudyFileFold,
      onCloseStudyFile,
      onMoveStudyFile,
      onOpenStudyFile,
      studyFiles,
    ],
  );

  const handleRemoveSpectrum = useCallback(
    async (compoundId: string, spectrumId: string) => {
      try {
        const list = spectraByCompound[compoundId] ?? [];
        const at = list.findIndex((s) => s.id === spectrumId);
        const wasShown = spectrumId === activeSpectrumId;
        const next = await removeSpectrum(compoundId, spectrumId);
        applyStudy(next, wasShown);
        setDirty(true);
        const scopedId = buildScopedOverlayTraceId(activeStudyFileIdRef.current, {
          id: spectrumId,
          compound_id: compoundId,
          spectrum_id: spectrumId,
        });
        const legacyId = `${compoundId}::${spectrumId}`;
        setOverlayTraces((prev) => prev.filter((t) => t.id !== scopedId && t.id !== legacyId));
        void refreshStudy1DTraces();
        if (wasShown) await showInsteadOf(compoundId, spectrumId, list);
        const name = [list[at]?.folderName, list[at]?.label ?? list[at]?.kind].filter(Boolean).join(" · ");
        toast("ok", `Removed ${name || "spectrum"} · ⌘Z to undo`);
      } catch (err) {
        toast("error", `Remove spectrum failed: ${errorText(err)}`);
      }
    },
    [activeSpectrumId, applyStudy, refreshStudy1DTraces, showInsteadOf, spectraByCompound, toast],
  );

  const handleGenerateEnsemble = useCallback(
    async (count?: number) => {
      try {
        const raw = await generateEtkdgEnsemble({
          smiles: propertiesRef.current.smiles || null,
          max_confs: count ?? 8,
          compute_noe_distances: true,
        });
        const adapted = adaptConformerEnsembleForModal(raw);
        setConformerEnsemble(adapted);
        conformerEnsembleSmilesRef.current = propertiesRef.current.smiles || null;
        setActiveConformerIndex(0);
        if (adapted.conformers[0]?.conformer) {
          setConformer3d(adapted.conformers[0].conformer);
        }
        toast(
          "ok",
          `Generated ${adapted.conformers.length} ETKDGv3 conformer${adapted.conformers.length === 1 ? "" : "s"} (${adapted.noe_distances?.length ?? 0} NOE pairs)`,
        );
      } catch (err) {
        toast("error", `Ensemble generation failed: ${errorText(err)}`);
      }
    },
    [toast],
  );

  const handleSelectConformer = useCallback(
    (index: number) => {
      setActiveConformerIndex(index);
      const entry = conformerEnsemble?.conformers[index];
      if (entry?.conformer) {
        setConformer3d(entry.conformer);
      }
    },
    [conformerEnsemble],
  );

  const buildTlcPlateDto = useCallback((result: TlcPlateResult): TlcPlateDto => {
    const { config } = result;
    return {
      title: propertiesRef.current.label || "TLC Plate",
      eluent: config.eluent,
      stain: config.stain,
      width_pt: result.widthPx,
      height_pt: result.heightPx,
      show_rf_values: config.showRfCallouts,
      lanes: config.lanes.map((lane, idx) => ({
        id: lane.id,
        label: lane.label,
        spots: config.spots
          .filter((sp) => sp.laneIndex === idx)
          .map((sp) => ({
            rf: sp.rf,
            radius_pt: sp.diameter * 0.5,
            diameter: sp.diameter,
            shape: sp.shape,
            color_hex: sp.color,
            label: sp.label ?? null,
          })),
      })),
    };
  }, []);

  const handleTlcInsertOntoCanvas = useCallback(
    async (result: TlcPlateResult): Promise<boolean> => {
      try {
        const rendered = await renderTlcSvg(buildTlcPlateDto(result));
        const svg =
          typeof rendered === "string"
            ? rendered
            : (rendered as { svg?: string })?.svg || result.svg;
        let copiedSvg = false;
        if (typeof navigator !== "undefined" && navigator.clipboard?.writeText) {
          try {
            await navigator.clipboard.writeText(svg);
            copiedSvg = true;
          } catch {
            copiedSvg = false;
          }
        }
        const rfSummary = result.config.spots
          .slice(0, 4)
          .map((s) => `${s.label || result.config.lanes[s.laneIndex]?.label || "Spot"} Rf ${s.rf.toFixed(2)}`)
          .join(", ");
        const caption = `TLC (${result.config.eluent || "eluent"}): ${rfSummary || `${result.config.lanes.length} lanes`}`;
        try {
          await runEdit({ op: "add_text_box", x: 0, y: 48, markup: caption, font_size_pt: 9 });
        } catch {
          // Non-fatal in read-only preview
        }
        toast(
          "ok",
          `TLC plate rendered (${result.config.lanes.length} lanes, ${result.config.spots.length} spots)${copiedSvg ? " · SVG copied" : ""}`,
        );
        return true;
      } catch (err) {
        toast("error", `TLC insert failed: ${errorText(err)}`);
        return false;
      }
    },
    [buildTlcPlateDto, runEdit, toast],
  );

  const handleTlcExportSvg = useCallback(
    async (result: TlcPlateResult): Promise<boolean> => {
      try {
        if (isDesktopNativeRuntime()) {
          const outputPath = await pickSavePathDialog(
            "tlc_plate.svg",
            "SVG Vector Image",
            ["svg"],
          );
          if (!outputPath) return false;
          const rendered = await renderTlcSvg({
            ...buildTlcPlateDto(result),
            output_path: outputPath,
          });
          const savedPath =
            (typeof rendered === "object" && rendered?.output_path) || outputPath;
          toast(
            "ok",
            `Saved TLC plate SVG to ${savedPath} (${result.config.lanes.length} lanes, ${result.config.spots.length} spots)`,
          );
          return true;
        }
        const rendered = await renderTlcSvg(buildTlcPlateDto(result));
        const svg =
          typeof rendered === "string"
            ? rendered
            : (rendered as { svg?: string } | null)?.svg || result.svg;
        const delivered = await downloadOrShareTextFile(
          "tlc_plate.svg",
          svg,
          "image/svg+xml",
        );
        if (!delivered) return false;
        toast("ok", `Exported TLC plate SVG (${result.config.lanes.length} lanes, ${result.config.spots.length} spots)`);
        return true;
      } catch (err) {
        toast("error", `TLC SVG export failed: ${errorText(err)}`);
        return false;
      }
    },
    [buildTlcPlateDto, toast],
  );

  const handleHelmInsert = useCallback(
    async (payload: HelmBuilderInsertPayload): Promise<boolean> => {
      try {
        const built = await buildHelmBiopolymer({
          sequence: payload.rawInput || payload.canonicalSequence,
          kind: payload.mode,
          cyclic: payload.cyclic,
          insert_into_canvas: true,
        });
        setActiveMode("draw");
        setDirty(true);
        invalidateAutoAssign();
        drawRef.current?.clearSelection();
        setSelection(EMPTY_SELECTION);
        await syncAfterChange();
        drawRef.current?.fitCamera();
        toast(
          "ok",
          `Inserted ${built.monomer_count || payload.monomers.length}-mer ${payload.mode} (${built.formula || payload.formulaAscii}) · ⌘Z to undo`,
        );
        return true;
      } catch (err) {
        toast("error", `HELM build failed: ${errorText(err)}`);
        return false;
      }
    },
    [invalidateAutoAssign, syncAfterChange, toast],
  );

  const handleExportLatex = useCallback(
    async (kind: LatexExportKind): Promise<boolean> => {
      try {
        const raw = await exportChemfig({
          format: kind,
          standalone: kind === "tikz",
          include_settings: kind === "chemfig",
          copy_to_clipboard: true,
        });
        const latex =
          typeof raw === "string"
            ? raw
            : (raw as { latex?: string })?.latex ?? "";
        if (!latex) {
          toast("error", `Empty LaTeX ${kind} output`);
          return false;
        }
        if (typeof navigator !== "undefined" && navigator.clipboard?.writeText) {
          await navigator.clipboard.writeText(latex).catch(() => undefined);
        }
        if (isDesktopNativeRuntime()) {
          // Native desktop backend copies directly to the OS clipboard via `copy_to_clipboard: true`.
          toast(
            "ok",
            `Copied LaTeX ${kind === "tikz" ? "TikZ" : "chemfig"} to clipboard (${latex.length} chars)`,
          );
          return true;
        }
        const delivered = await downloadOrShareTextFile(
          `bondsmith-${kind}.tex`,
          latex,
          "application/x-tex",
        );
        if (!delivered) return false;
        toast(
          "ok",
          `Copied & exported LaTeX ${kind === "tikz" ? "TikZ" : "chemfig"} (${latex.length} chars)`,
        );
        return true;
      } catch (err) {
        toast("error", `LaTeX export failed: ${errorText(err)}`);
        return false;
      }
    },
    [toast],
  );

  const handleExportNmreData = useCallback(async (): Promise<boolean> => {
    try {
      const defaultName = safeExportFilename(
        `${propertiesRef.current.label || "compound"}_nmredata`,
        "bondsmith-nmredata-v2",
        "sdf",
      );
      let outputPath: string | null = null;
      if (isDesktopNativeRuntime()) {
        outputPath = await pickSavePathDialog(defaultName, "NMReData v2.0 Archive (.sdf)", [
          "sdf",
        ]);
        if (!outputPath) return false;
      }
      const res = await exportNmreData({
        compound_id: study?.active_id ?? null,
        solvent: spectraRef.current.solventName || "CDCl3",
        include_2d: is2DViewRef.current || spectrum2DRef.current !== null,
        path: outputPath ?? undefined,
      });
      const sdfText = typeof res === "string" ? res : res.sdf_text;
      if (sdfText && !res.path) {
        const delivered = await downloadOrShareTextFile(
          defaultName,
          sdfText,
          "chemical/x-mdl-sdfile",
        );
        if (!delivered) return false;
      }
      toast(
        "ok",
        `Exported NMReData v${res.version || "2.0"} (${res.assignment_count ?? 0} assignments)`,
      );
      return true;
    } catch (err) {
      toast("error", `NMReData export failed: ${errorText(err)}`);
      return false;
    }
  }, [study?.active_id, toast]);

  const handleOpenSiModalFromExport = useCallback((): boolean => {
    setExportOpen(false);
    setSiOpen(true);
    return true;
  }, []);

  const handleExportSiDocxQuick = useCallback(async (): Promise<boolean> => {
    try {
      const baseTitle = (study?.document_name ?? "Supporting Information").replace(
        /\.(chemz|chem)$/i,
        "",
      );
      const defaultName = safeExportFilename(
        `${baseTitle}_Experimental`,
        "Supporting_Information_Experimental",
        "docx",
      );
      let outputPath: string | null = null;
      if (isDesktopNativeRuntime()) {
        outputPath = await pickSavePathDialog(defaultName, "Word Document (.docx)", ["docx"]);
        if (!outputPath) return false;
      }
      const res = await exportSiDocx({
        manuscript_title: baseTitle,
        journal_style: "jacs_acs",
        compound_ids: (study?.compounds ?? []).map((c) => c.id),
        include_hrms_table: true,
        output_path: outputPath ?? undefined,
      });
      if (res.cancelled) return false;
      if (res.ok !== false && res.bytes_base64 && !outputPath && !isOsiMobileHost()) {
        const delivered = await downloadOrShareBase64File(
          defaultName,
          res.bytes_base64,
          "application/vnd.openxmlformats-officedocument.wordprocessingml.document",
        );
        if (!delivered) return false;
      }
      toast("ok", res.summary || "Exported Experimental .docx");
      return res.ok !== false;
    } catch (err) {
      toast("error", `Experimental .docx export failed: ${errorText(err)}`);
      return false;
    }
  }, [study?.compounds, study?.document_name, toast]);

  const handleCompileSiPdf = useCallback(
    async (
      req: SupportingInfoCompileRequest,
      onProgress?: (pct: number, stage: string) => void,
    ): Promise<SupportingInfoReceipt> => {
      const defaultName = safeExportFilename(
        req.manuscriptTitle || "Supporting_Information",
        "Supporting_Information",
        "pdf",
      );
      let outputPath: string | null = null;
      if (isDesktopNativeRuntime()) {
        outputPath = await pickSavePathDialog(defaultName, "PDF Document (.pdf)", ["pdf"]);
        if (!outputPath) {
          return {
            ok: false,
            cancelled: true,
            kind: "pdf",
            summary: "Export cancelled",
            compoundCount: req.compoundIds.length,
          };
        }
      }
      onProgress?.(25, "Compiling structures, NMR plates, and HRMS table...");
      const res = await compileSiPdf({
        manuscript_title: req.manuscriptTitle,
        authors: req.authors,
        journal_style: req.journalStyle,
        compound_ids: req.compoundIds,
        include_toc: req.includeToc,
        include_hrms_table: req.includeHrmsTable,
        include_zoom_insets: req.includeZoomInsets,
        include_experimental_docx: req.includeExperimentalDocx,
        include_nmredata_sdf: req.includeNmredataSdf,
        include_overleaf_sty: req.includeOverleafSty,
        include_collaborator_bundle: req.includeCollaboratorBundle,
        doi_url: req.doiUrl ?? null,
        output_path: outputPath ?? undefined,
      });
      if (res.ok !== false && res.bytes_base64 && !outputPath && !isOsiMobileHost()) {
        const delivered = await downloadOrShareBase64File(defaultName, res.bytes_base64, "application/pdf");
        if (!delivered) {
          return {
            ok: false,
            cancelled: true,
            kind: "pdf",
            summary: "Export cancelled",
            compoundCount: req.compoundIds.length,
          };
        }
      }
      const artifacts = [...(res.bundled_artifacts ?? [])];
      if (
        !outputPath &&
        req.includeExperimentalDocx &&
        !artifacts.some((a) => a.toLowerCase().endsWith(".docx"))
      ) {
        onProgress?.(68, "Exporting Experimental .docx...");
        try {
          const docx = await exportSiDocx({
            manuscript_title: req.manuscriptTitle,
            authors: req.authors,
            journal_style: req.journalStyle,
            compound_ids: req.compoundIds,
            include_hrms_table: req.includeHrmsTable,
          });
          if (docx.ok !== false && docx.bytes_base64 && !isOsiMobileHost()) {
            const docxName = defaultName.replace(/\.pdf$/i, "_Experimental.docx");
            await downloadOrShareBase64File(
              docxName,
              docx.bytes_base64,
              "application/vnd.openxmlformats-officedocument.wordprocessingml.document",
            );
            artifacts.push(docxName);
          }
        } catch {
          // Non-fatal companion export
        }
      }
      if (!outputPath && req.includeNmredataSdf && !artifacts.some((a) => a.toLowerCase().endsWith(".sdf"))) {
        onProgress?.(76, "Exporting multi-compound NMReData v2.0 archive...");
        try {
          const nmre = await exportNmreData({
            compound_id: req.compoundIds[0] ?? null,
            compound_ids: req.compoundIds,
            solvent: spectraRef.current.solventName || "CDCl3",
            include_2d: is2DViewRef.current || spectrum2DRef.current !== null,
          });
          if (nmre.path) {
            artifacts.push(nmre.path);
          } else {
            const sdfName = defaultName.replace(/\.pdf$/i, ".nmredata.sdf");
            if (nmre.sdf_text) {
              await downloadOrShareTextFile(sdfName, nmre.sdf_text, "chemical/x-mdl-sdfile");
            }
            artifacts.push(sdfName);
          }
        } catch {
          // Non-fatal companion export
        }
      }
      if (req.includeOverleafSty) {
        onProgress?.(84, "Generating Overleaf compounds.sty macros...");
        try {
          const sty = await exportOverleafCompoundsSty({
            compound_ids: req.compoundIds,
            compounds: (study?.compounds ?? [])
              .filter((c) => req.compoundIds.includes(c.id))
              .map((c, idx) => ({
                compound_id: c.id,
                display_label: `${idx + 1}`,
                name: c.label,
                formula: c.formula,
              })),
          });
          if (sty.ok && sty.sty_text) {
            await downloadOrShareTextFile("compounds.sty", sty.sty_text, "application/x-tex");
            artifacts.push("compounds.sty");
          }
        } catch {
          // Non-fatal companion export
        }
      }
      if (req.includeCollaboratorBundle) {
        onProgress?.(92, "Generating air-gapped .nmr.html collaborator viewer...");
        try {
          const htmlName = defaultName.replace(/\.pdf$/i, ".nmr.html");
          const { generateAirgappedNmrHtml } = await import("./wasm/nmrHtmlExporter");
          const html = generateAirgappedNmrHtml({
            title: req.manuscriptTitle || "BondSmith Collaborator Viewer",
            authors: req.authors,
            bondsmithVersion: appVersion,
            compounds: (study?.compounds ?? [])
              .filter((c) => req.compoundIds.includes(c.id))
              .map((c, idx) => {
                const hrmsRec = experimentalHrmsByCompound[c.id];
                const isCur = c.active;
                return {
                  id: c.id,
                  code: `${idx + 1}`,
                  name: c.label,
                  formula: c.formula,
                  smiles: isCur ? properties.smiles : c.smiles ?? "",
                  exactMass: isCur ? properties.codata_exact_mass : null,
                  hrmsFoundMz: hrmsRec?.foundMz ?? null,
                  hrmsDeltaPpm: hrmsRec?.deltaPpm ?? null,
                  experimentalText: `${c.label} (${c.formula})`,
                  spectra1D: isCur && spectraRef.current.loadedFolder
                    ? [
                        {
                          id: `${c.id}_1d`,
                          name: spectraRef.current.loadedFolder?.split("/").pop() || "1H NMR",
                          nucleus: spectraRef.current.nucleus || "1H",
                          spectrometerMhz: spectraRef.current.spectrometerMhz || 500,
                          solvent: spectraRef.current.solventName || "CDCl3",
                          pulprog: spectraRef.current.pulprog || "zg30",
                          rawSha256: spectraRef.current.rawSha256 || "",
                          ppmLeft: spectraRef.current.fullPpmLeft,
                          ppmRight: spectraRef.current.fullPpmRight,
                          multiplets: multipletsRef.current.map((m) => ({
                            id: m.id,
                            label: m.label ?? null,
                            ppmCenter: m.ppm_center,
                            ppmHigh: m.ppm_high,
                            ppmLow: m.ppm_low,
                            normalizedH: m.normalized_h,
                            multiplicity: m.multiplicity,
                            jHz: m.j_hz,
                          })),
                        },
                      ]
                    : [],
                };
              }),
          });
          await downloadOrShareTextFile(htmlName, html, "text/html;charset=utf-8");
          artifacts.push(htmlName);
        } catch {
          // Non-fatal companion export
        }
      }
      onProgress?.(100, "Complete");
      const rawObj = res as unknown as Record<string, unknown>;
      const receipt: SupportingInfoReceipt = {
        ok: res.ok !== false,
        kind: "pdf",
        outputPath: String(
          rawObj.output_path ?? rawObj.outputPath ?? rawObj.path ?? outputPath ?? defaultName,
        ),
        summary: res.summary || `Compiled Supporting Information PDF (${req.compoundIds.length} compounds)`,
        pageCount: Number(rawObj.page_count ?? rawObj.pageCount ?? 0) || undefined,
        compoundCount: Number(rawObj.compound_count ?? rawObj.compoundCount ?? req.compoundIds.length),
        elapsedMs: Number(rawObj.elapsed_ms ?? rawObj.elapsedMs ?? 0) || undefined,
        bundledArtifacts: artifacts,
        warnings: res.warnings ?? [],
      };
      toast(receipt.ok ? "ok" : "error", receipt.summary);
      return receipt;
    },
    [appVersion, experimentalHrmsByCompound, properties.codata_exact_mass, properties.smiles, study?.compounds, toast],
  );

  const handleExportSiDocxFromModal = useCallback(
    async (
      req: SupportingInfoCompileRequest,
      onProgress?: (pct: number, stage: string) => void,
    ): Promise<SupportingInfoReceipt> => {
      const defaultName = safeExportFilename(
        `${req.manuscriptTitle || "Supporting_Information"}_Experimental`,
        "Experimental",
        "docx",
      );
      let outputPath: string | null = null;
      if (isDesktopNativeRuntime()) {
        outputPath = await pickSavePathDialog(defaultName, "Word Document (.docx)", ["docx"]);
        if (!outputPath) {
          return {
            ok: false,
            cancelled: true,
            kind: "docx",
            summary: "Export cancelled",
            compoundCount: req.compoundIds.length,
          };
        }
      }
      onProgress?.(
        40,
        req.includeTrackChangesDocxPatch
          ? "Applying Track-Changes-safe OOXML .docx patch..."
          : "Formatting journal-style Experimental .docx...",
      );
      const res = req.includeTrackChangesDocxPatch
        ? await patchDocxInPlace({
            manuscript_title: req.manuscriptTitle,
            journal_style: req.journalStyle,
            compound_ids: req.compoundIds,
            output_path: outputPath ?? undefined,
          })
        : await exportSiDocx({
            manuscript_title: req.manuscriptTitle,
            authors: req.authors,
            journal_style: req.journalStyle,
            compound_ids: req.compoundIds,
            include_hrms_table: req.includeHrmsTable,
            output_path: outputPath ?? undefined,
          });
      if (res.cancelled) {
        return {
          ok: false,
          cancelled: true,
          kind: "docx",
          summary: "Export cancelled",
          compoundCount: req.compoundIds.length,
        };
      }
      if (res.ok !== false && res.bytes_base64 && !outputPath && !isOsiMobileHost()) {
        const delivered = await downloadOrShareBase64File(
          defaultName,
          res.bytes_base64,
          "application/vnd.openxmlformats-officedocument.wordprocessingml.document",
        );
        if (!delivered) {
          return {
            ok: false,
            cancelled: true,
            kind: "docx",
            summary: "Export cancelled",
            compoundCount: req.compoundIds.length,
          };
        }
      }
      onProgress?.(100, "Complete");
      const rawObj = res as unknown as Record<string, unknown>;
      const receipt: SupportingInfoReceipt = {
        ok: res.ok !== false,
        kind: "docx",
        outputPath: String(
          rawObj.output_path ?? rawObj.outputPath ?? rawObj.path ?? outputPath ?? defaultName,
        ),
        summary: res.summary || `Exported Experimental .docx (${req.compoundIds.length} compounds)`,
        compoundCount: Number(
          rawObj.compound_count ?? rawObj.patched_compounds ?? rawObj.compoundCount ?? req.compoundIds.length,
        ),
        elapsedMs: Number(rawObj.elapsed_ms ?? rawObj.elapsedMs ?? 0) || undefined,
        warnings: res.warnings ?? [],
      };
      toast(receipt.ok ? "ok" : "error", receipt.summary);
      return receipt;
    },
    [toast],
  );

  const handleExportCollaboratorBundle = useCallback(
    async (
      req: SupportingInfoCompileRequest,
      onProgress?: (pct: number, stage: string) => void,
    ): Promise<SupportingInfoReceipt> => {
      const startedAt = performance.now();
      const slug = safeExportFilename(req.manuscriptTitle || "BondSmith_Study", "BondSmith_Study", "nmr.html").replace(
        /\.nmr\.html$/i,
        "",
      );
      const artifacts: string[] = [];
      onProgress?.(20, "Packaging Experimental .docx & NMReData .sdf...");
      try {
        const docx = await exportSiDocx({
          manuscript_title: req.manuscriptTitle,
          authors: req.authors,
          journal_style: req.journalStyle,
          compound_ids: req.compoundIds,
          include_hrms_table: true,
        });
        if (docx.ok && docx.bytes_base64 && !isOsiMobileHost()) {
          await downloadOrShareBase64File(
            `${slug}_Experimental.docx`,
            docx.bytes_base64,
            "application/vnd.openxmlformats-officedocument.wordprocessingml.document",
          );
          artifacts.push(`${slug}_Experimental.docx`);
        }
      } catch {
        // Non-fatal
      }
      onProgress?.(45, "Exporting multi-compound NMReData .sdf & legacy .cdx...");
      try {
        const nmre = await exportNmreData({
          compound_id: req.compoundIds[0] ?? null,
          compound_ids: req.compoundIds,
          solvent: spectraRef.current.solventName || "CDCl3",
          include_2d: is2DViewRef.current || spectrum2DRef.current !== null,
        });
        if (nmre.sdf_text) {
          await downloadOrShareTextFile(`${slug}.nmredata.sdf`, nmre.sdf_text, "chemical/x-mdl-sdfile");
          artifacts.push(`${slug}.nmredata.sdf`);
        }
      } catch {
        // Non-fatal
      }
      let activeCdxBase64: string | null = null;
      try {
        const cdxPayload = await exportChemicalPayloadBytes("cdx");
        if (cdxPayload?.bytes_base64) {
          activeCdxBase64 = cdxPayload.bytes_base64;
          if (!isOsiMobileHost()) {
            const cdxName = `${slug}.cdx`;
            await downloadOrShareBase64File(cdxName, cdxPayload.bytes_base64, "chemical/x-cdx");
            artifacts.push(cdxName);
          }
        }
      } catch {
        // Non-fatal
      }
      if (req.includeOverleafSty) {
        onProgress?.(65, "Generating Overleaf compounds.sty...");
        try {
          const sty = await exportOverleafCompoundsSty({
            compound_ids: req.compoundIds,
            compounds: (study?.compounds ?? [])
              .filter((c) => req.compoundIds.includes(c.id))
              .map((c, idx) => ({
                compound_id: c.id,
                display_label: `${idx + 1}`,
                name: c.label,
                formula: c.formula,
              })),
          });
          if (sty.ok && sty.sty_text) {
            await downloadOrShareTextFile("compounds.sty", sty.sty_text, "application/x-tex");
            artifacts.push("compounds.sty");
          }
        } catch {
          // Non-fatal
        }
      }
      onProgress?.(82, "Building air-gapped .nmr.html collaborator viewer...");
      const expText = await spectraDraftExperimental("acs").catch(() => "");
      const { generateAirgappedNmrHtml } = await import("./wasm/nmrHtmlExporter");
      const html = generateAirgappedNmrHtml({
        title: req.manuscriptTitle || "BondSmith Collaborator Bundle",
        authors: req.authors,
        bondsmithVersion: appVersion,
        compounds: (study?.compounds ?? [])
          .filter((c) => req.compoundIds.includes(c.id))
          .map((c, idx) => {
            const hrmsRec = experimentalHrmsByCompound[c.id];
            const isCur = c.active;
            return {
              id: c.id,
              code: `${idx + 1}`,
              name: c.label,
              formula: c.formula,
              smiles: isCur ? properties.smiles : c.smiles ?? "",
              exactMass: isCur ? properties.codata_exact_mass : computeExactMassFromFormula(c.formula),
              hrmsFoundMz: hrmsRec?.foundMz ?? null,
              hrmsDeltaPpm: hrmsRec?.deltaPpm ?? null,
              cdxBase64: isCur ? activeCdxBase64 : null,
              experimentalText: isCur && expText ? expText : `${c.label} (${c.formula})`,
              spectra1D: isCur && spectraRef.current.loadedFolder
                ? [
                    {
                      id: `${c.id}_1d`,
                      name: spectraRef.current.loadedFolder?.split("/").pop() || "1H NMR",
                      nucleus: spectraRef.current.nucleus || "1H",
                      spectrometerMhz: spectraRef.current.spectrometerMhz || 500,
                      solvent: spectraRef.current.solventName || "CDCl3",
                      pulprog: spectraRef.current.pulprog || "zg30",
                      rawSha256: spectraRef.current.rawSha256 || "",
                      ppmLeft: spectraRef.current.fullPpmLeft,
                      ppmRight: spectraRef.current.fullPpmRight,
                      multiplets: multipletsRef.current.map((m) => ({
                        id: m.id,
                        label: m.label ?? null,
                        ppmCenter: m.ppm_center,
                        ppmHigh: m.ppm_high,
                        ppmLow: m.ppm_low,
                        normalizedH: m.normalized_h,
                        multiplicity: m.multiplicity,
                        jHz: m.j_hz,
                      })),
                    },
                  ]
                : [],
            };
          }),
      });
      const htmlName = `${slug}.nmr.html`;
      await downloadOrShareTextFile(htmlName, html, "text/html;charset=utf-8");
      artifacts.push(htmlName);
      onProgress?.(100, "Complete");
      const receipt: SupportingInfoReceipt = {
        ok: true,
        kind: "bundle",
        outputPath: htmlName,
        summary: `Exported Collaborator Bundle (${artifacts.length} file${artifacts.length === 1 ? "" : "s"}, air-gapped .nmr.html)`,
        compoundCount: req.compoundIds.length,
        elapsedMs: Math.round(performance.now() - startedAt),
        bundledArtifacts: artifacts,
      };
      toast("ok", receipt.summary);
      return receipt;
    },
    [appVersion, experimentalHrmsByCompound, properties.codata_exact_mass, properties.smiles, study?.compounds, toast],
  );

  const handleUpdateCompoundHrms = useCallback(
    (compoundId: string, foundMz: number | null) => {
      if (foundMz === null) {
        setExperimentalHrms(compoundId, null);
        return;
      }
      const target = study?.compounds.find((c) => c.id === compoundId);
      const isCur = study?.active_id === compoundId || properties.compound_id === compoundId;
      const targetExactMass =
        isCur && properties.codata_exact_mass > 0
          ? properties.codata_exact_mass
          : computeExactMassFromFormula(target?.formula);
      const calcdMz =
        isCur && properties.esi_m_plus_h > 0
          ? properties.esi_m_plus_h
          : targetExactMass !== null && targetExactMass > 0
            ? targetExactMass + 1.007276466621
            : null;
      if (calcdMz === null || !Number.isFinite(calcdMz) || calcdMz <= 0) {
        setExperimentalHrms(compoundId, null);
        toast(
          "info",
          `Cannot verify HRMS for ${target?.label ?? compoundId}: exact mass / molecular formula unavailable`,
        );
        return;
      }
      const rec = buildExperimentalHrmsRecord({
        foundMz,
        calcdMz,
        adduct: "[M+H]+",
        source: "manual",
      });
      setExperimentalHrms(compoundId, rec);
    },
    [
      properties.codata_exact_mass,
      properties.compound_id,
      properties.esi_m_plus_h,
      setExperimentalHrms,
      study?.active_id,
      study?.compounds,
      toast,
    ],
  );

  const handleBatchScanFolder = useCallback(
    async (folderPath: string): Promise<readonly BatchNmrSampleGroup[]> => {
      const res = await batchProcessNmrFolder({
        root_folder: folderPath,
        dry_run: true,
        auto_phase_and_baseline: true,
        auto_reference_solvent: true,
        screen_fulmer_impurities: true,
        auto_link_2d_correlations: true,
      });
      return res.samples ?? [];
    },
    [],
  );

  const handleBatchImport = useCallback(
    async (
      req: BatchNmrImportRequest,
      onProgress?: (pct: number, stage: string, activeSampleId?: string) => void,
    ): Promise<BatchNmrImportReceipt> => {
      onProgress?.(30, `Processing ${req.samples.length} sample group(s)...`, req.samples[0]?.id);
      let res: {
        ok?: boolean;
        imported_samples?: number;
        imported_experiments?: number;
        matched_compounds?: number;
        impurities_flagged?: number;
        elapsed_ms?: number;
        message?: string;
        samples?: typeof req.samples;
      };
      if (req.isDemo) {
        const t0 = performance.now();
        for (let i = 0; i < req.samples.length; i++) {
          const grp = req.samples[i];
          if (!grp) continue;
          onProgress?.(
            30 + Math.round(((i + 1) / Math.max(1, req.samples.length)) * 55),
            `Simulating auto-phase, arPLS baseline & Fulmer screen for ${grp.sampleCode}...`,
            grp.id,
          );
          await new Promise((resolve) => window.setTimeout(resolve, 110));
        }
        const expCount = req.samples.reduce(
          (sum, g) => sum + g.experiments.filter((e) => e.enabled !== false).length,
          0,
        );
        res = {
          ok: true,
          imported_samples: req.samples.length,
          imported_experiments: expCount,
          matched_compounds: req.samples.filter((s) => Boolean(s.matchedCompoundId)).length,
          impurities_flagged: req.options.screenFulmerImpurities
            ? req.samples.reduce((sum, g) => sum + g.impurities.length, 0)
            : 0,
          elapsed_ms: Math.round(performance.now() - t0),
          message: `Demo preview applied (${expCount} spectra across ${req.samples.length} sample groups). Choose a local acquisition folder to process real FID files.`,
          samples: req.samples,
        };
      } else {
        const enabledExperimentIds = req.samples.flatMap((s) =>
          s.experiments.filter((e) => e.enabled !== false).map((e) => e.id),
        );
        const compoundAssignments: Record<string, string> = {};
        for (const s of req.samples) {
          if (s.matchedCompoundId) {
            compoundAssignments[s.id] = s.matchedCompoundId;
          }
        }
        res = await batchProcessNmrFolder({
          root_folder: req.rootFolder,
          dry_run: false,
          auto_phase_and_baseline: req.options.autoPhaseAndBaseline,
          auto_reference_solvent: req.options.autoReferenceSolvent,
          screen_fulmer_impurities: req.options.screenFulmerImpurities,
          auto_link_2d_correlations: req.options.autoLink2DCorrelations,
          sample_ids: req.samples.map((s) => s.id),
          experiment_ids: enabledExperimentIds,
          compound_assignments:
            Object.keys(compoundAssignments).length > 0 ? compoundAssignments : null,
        });
      }
      if (!req.isDemo) {
        onProgress?.(90, "Updating study spectra badges...");
        const nextByCompound: Record<string, CompoundSpectrumBadge[]> = {};
        for (const grp of res.samples ?? req.samples) {
          const cid =
            grp.matchedCompoundId && grp.matchedCompoundId !== "__create_new__"
              ? grp.matchedCompoundId
              : study?.active_id;
          if (!cid) continue;
          const badges = nextByCompound[cid] ?? [];
          for (const exp of grp.experiments) {
            if (exp.enabled === false) continue;
            badges.push({
              id: exp.id,
              kind: exp.kind,
              label: exp.kind,
              title: `${grp.sampleCode} ${exp.kind} (exp ${exp.expno})`,
              solvent: grp.solvent,
              frequencyMhz: grp.frequencyMhz,
            });
          }
          nextByCompound[cid] = badges;
        }
        if (Object.keys(nextByCompound).length > 0) {
          setSpectraByCompound((prev) => ({ ...prev, ...nextByCompound }));
        }
        void refreshCompoundSpectraFor();
      }
      onProgress?.(100, "Complete");
      const receipt: BatchNmrImportReceipt = {
        ok: res.ok !== false,
        importedSamples: res.imported_samples ?? req.samples.length,
        importedExperiments:
          res.imported_experiments ??
          req.samples.reduce((sum, g) => sum + g.experiments.filter((e) => e.enabled !== false).length, 0),
        matchedCompounds: res.matched_compounds ?? req.samples.filter((s) => Boolean(s.matchedCompoundId)).length,
        impuritiesFlagged: res.impurities_flagged ?? req.samples.reduce((sum, g) => sum + g.impurities.length, 0),
        elapsedMs: res.elapsed_ms,
        message: res.message || `Imported ${req.samples.length} sample group(s)`,
      };
      toast(receipt.ok ? "ok" : "error", receipt.message);
      return receipt;
    },
    [refreshCompoundSpectraFor, study?.active_id, toast],
  );

  const handleJumpToAtom = useCallback((atomToken: string) => {
    const resolved = resolveSceneAtomId(atomToken, sceneJsonRef.current);
    if (!resolved) return;
    if (activeModeRef.current === "spectra") {
      setActiveMode("draw");
    }
    setHighlightedPredictedAtomId(resolved);
    window.setTimeout(() => {
      drawRef.current?.setSelection({ ...EMPTY_SELECTION, atoms: [resolved] });
      drawRef.current?.flashEntity(resolved);
      drawRef.current?.fitSelection();
    }, 45);
    setStatusMessage(`Focused atom ${atomToken} (${resolved})`);
  }, []);

  const handleJumpToPpm = useCallback(
    (ppm: number) => {
      if (!Number.isFinite(ppm)) return;
      if (activeModeRef.current === "draw") {
        setActiveMode("spectra");
      }
      setIs2DView(false);
      const halfSpan = isProtonSpectrum(spectraRef.current.nucleus) ? 0.3 : 3.0;
      handleFocusMultipletRegion(ppm + halfSpan, ppm - halfSpan);
      setStatusMessage(`Centered spectrum at δ ${ppm.toFixed(2)} ppm`);
    },
    [handleFocusMultipletRegion],
  );

  const handleJumpToCorrelation = useCallback(
    (correlationText: string) => {
      const ppmMatches = Array.from(correlationText.matchAll(/\b(\d{1,3}\.\d{1,3})\b/g))
        .map((m) => Number(m[1]))
        .filter(Number.isFinite);
      if (ppmMatches.length >= 2 && spectrum2DRef.current) {
        const a = ppmMatches[0]!;
        const b = ppmMatches[1]!;
        const f2 = Math.min(a, b);
        const f1 = Math.max(a, b);
        setActiveMode("spectra");
        setIs2DView(true);
        setRequested2DView({
          f2High: f2 + 0.6,
          f2Low: f2 - 0.6,
          f1High: f1 + 10,
          f1Low: f1 - 10,
        });
        setStatusMessage(`Focused 2D correlation: ${correlationText}`);
        return;
      }
      const atomMatch = /\b((?:Cl|Br|Si|[CHNOPSF])-?\d+)\b/.exec(correlationText);
      if (atomMatch?.[1]) {
        handleJumpToAtom(atomMatch[1]);
        return;
      }
      setStatusMessage(`Correlation: ${correlationText}`);
    },
    [handleJumpToAtom],
  );

  const handleOpenCaseReferee = useCallback(async () => {
    try {
      const p = propertiesRef.current;
      const activeSmiles = p.smiles || "CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O";
      const candidates = [
        { id: p.compound_id || "cand_active", label: p.label || "Active Structure", smiles: activeSmiles },
        ...(study?.compounds ?? [])
          .filter((c) => c.id !== p.compound_id)
          .slice(0, 3)
          .map((c) => ({
            id: c.id,
            label: c.label,
            smiles: c.smiles?.trim() || activeSmiles,
          })),
      ];
      if (candidates.length === 1) {
        candidates.push({
          id: "cand_regioisomer",
          label: "Regioisomer Candidate",
          smiles: activeSmiles.includes("c1ccc(cc1)")
            ? activeSmiles.replace("c1ccc(cc1)", "c1cccc(c1)")
            : activeSmiles,
        });
      }
      const report = await rankRegioisomersCase({
        candidates,
        observed_1h_ppm: isProtonSpectrum(spectraRef.current.nucleus)
          ? multipletsRef.current.map((m) => m.ppm_center)
          : [],
        observed_13c_ppm: !isProtonSpectrum(spectraRef.current.nucleus)
          ? multipletsRef.current.map((m) => m.ppm_center)
          : [],
        observed_hsqc:
          spectrum2DRef.current?.experiment === "HSQC"
            ? crossPeaks2D.map((cp) => [cp.f2Ppm, cp.f1Ppm, cp.isPositive === false] as const)
            : [],
        observed_hmbc:
          spectrum2DRef.current?.experiment === "HMBC"
            ? crossPeaks2D.map((cp) => [cp.f2Ppm, cp.f1Ppm] as const)
            : [],
        observed_hrms_mh: p.esi_m_plus_h > 0 ? p.esi_m_plus_h : null,
      });
      const top = report.ranked_candidates[0];
      const topAtoms = report.citations.flatMap((c) => c.atom_ids ?? []);
      if (topAtoms.length > 0 && activeModeRef.current !== "spectra") {
        handleFocusAtoms(topAtoms);
      }
      const summaryMd =
        report.markdown_summary?.trim() ||
        `### CASE Isomer Referee\n\nTop candidate: **${report.winner_label}** (margin ${report.confidence_margin.toFixed(2)}).`;
      aiPromptSeqRef.current += 1;
      setInjectedAiMessage({
        id: aiPromptSeqRef.current,
        content: summaryMd,
        meta: `CASE Referee · ${report.active_modalities.join(", ") || "Multi-modal"}`,
      });
      if (activeModeRef.current !== "ai") {
        setAiOpen(true);
      }
      toast(
        "ok",
        `CASE Winner: ${report.winner_label} (${top ? `${(top.posterior_probability * 100).toFixed(0)}% posterior, score ${top.overall_score.toFixed(2)}` : `margin ${report.confidence_margin.toFixed(2)}`})`,
      );
      setStatusMessage(
        report.markdown_summary?.includes("CASE")
          ? report.markdown_summary
          : `CASE Winner: ${report.winner_label}`,
      );
    } catch (err) {
      toast("error", `CASE Referee failed: ${errorText(err)}`);
    }
  }, [crossPeaks2D, handleFocusAtoms, study?.compounds, toast]);

  // ------------------------------------------------------------------ v1.1/v1.2 LC-HRMS/MS (.mzML unlocked in WASM), DFT-GIAO, Adductomics & CASE
  const handleLoadMzmlPath = useCallback(
    async (mzmlPath: string): Promise<MzmlRunSummaryDto | null> => {
      if (!capabilities.mzml) {
        toast("info", "LC-HRMS/MS .mzML decoding is not enabled in this runtime.");
        return null;
      }
      try {
        const run = await loadMzml(mzmlPath);
        const resolvedPath = run.loaded_path || mzmlPath;
        setActiveMzmlPath(resolvedPath);
        patchStudy({ lastMzmlSummary: run });
        loadedMzmlPathRef.current = resolvedPath;

        // Wire honest experimental HRMS verification against the active compound
        const activeId = study?.active_id ?? properties.compound_id;
        if (activeId && properties.formula) {
          try {
            const match = await matchHrmsEnvelope({
              formula: properties.formula,
              adduct: "M+H",
              tolerance_ppm: 5.0,
            });
            const obsMz =
              match.peak_matches[0]?.observed_mz ?? run.apex_spectrum?.base_peak_mz ?? null;
            const calcMz =
              match.peak_matches[0]?.theoretical_mz ??
              (properties.esi_m_plus_h > 0 ? properties.esi_m_plus_h : null);
            if (obsMz && calcMz) {
              const rec = buildExperimentalHrmsRecord({
                foundMz: obsMz,
                calcdMz: calcMz,
                adduct: match.adduct || "[M+H]+",
                source: "mzml",
                mzmlPath: resolvedPath,
                isotopeCosine: match.isotope_cosine,
              });
              setExperimentalHrms(activeId, rec);
            }
          } catch {
            // Non-fatal if active compound formula does not match this .mzML run
          }
        }

        // Surface TIC/UV-DAD overlay (only switch to chiral_mirror when run.chiral_summary is genuinely present)
        const uvTrace = run.uv_dad_traces?.[0];
        const chiralSrc = run.chiral_summary ?? null;
        const chiralEeSummary = chiralSrc
          ? (() => {
              const majorEnantiomer: 1 | 2 =
                chiralSrc.major_enantiomer === 2 ||
                (chiralSrc.major_enantiomer !== 1 &&
                  chiralSrc.major_rt_min > chiralSrc.minor_rt_min)
                  ? 2
                  : 1;
              const majPct = Number.isFinite(chiralSrc.major_area_pct)
                ? chiralSrc.major_area_pct
                : 50 + chiralSrc.ee_pct / 2;
              const minPct = Number.isFinite(chiralSrc.minor_area_pct)
                ? chiralSrc.minor_area_pct
                : 50 - chiralSrc.ee_pct / 2;
              return {
                eePct: chiralSrc.ee_pct,
                erText: chiralSrc.er_label || `${chiralSrc.ee_pct.toFixed(1)}% ee`,
                majorEnantiomer,
                e1RtMin: majorEnantiomer === 1 ? chiralSrc.major_rt_min : chiralSrc.minor_rt_min,
                e2RtMin: majorEnantiomer === 1 ? chiralSrc.minor_rt_min : chiralSrc.major_rt_min,
                e1Pct: majorEnantiomer === 1 ? majPct : minPct,
                e2Pct: majorEnantiomer === 1 ? minPct : majPct,
              };
            })()
          : null;
        if (
          uvTrace &&
          Array.isArray(uvTrace.rt_min) &&
          Array.isArray(uvTrace.absorbance_mau) &&
          uvTrace.rt_min.length > 1 &&
          uvTrace.absorbance_mau.length > 1
        ) {
          const uvLabel =
            uvTrace.wavelength_nm != null
              ? `UV-DAD ${uvTrace.wavelength_nm} nm`
              : uvTrace.id || "UV-DAD";
          patchStudy({
            chromatogramOverlay: {
              mode: chiralEeSummary ? "chiral_mirror" : "standard",
              title: uvLabel,
              xUnit: "min",
              traces: [
                {
                  id: uvTrace.id || "uv_dad_primary",
                  label: uvLabel,
                  detector: "UV-DAD",
                  wavelengthNm: uvTrace.wavelength_nm ?? undefined,
                  rtMin: uvTrace.rt_min,
                  intensities: uvTrace.absorbance_mau,
                  visible: true,
                },
              ],
              chiralEe: chiralEeSummary,
            },
          });
        } else if (
          run.tic &&
          Array.isArray(run.tic.rt_min) &&
          Array.isArray(run.tic.intensities) &&
          run.tic.rt_min.length > 1
        ) {
          patchStudy({
            chromatogramOverlay: {
              mode: chiralEeSummary ? "chiral_mirror" : "standard",
              title: `LC-MS TIC · ${run.name}`,
              xUnit: "min",
              traces: [
                {
                  id: "lcms_tic",
                  label: `TIC · ${run.name}`,
                  detector: "TIC",
                  rtMin: run.tic.rt_min,
                  intensities: run.tic.intensities,
                  visible: true,
                },
              ],
              chiralEe: chiralEeSummary,
            },
          });
        }

        setHomeOpen(false);
        toast("ok", `Loaded .mzML run ${run.name} (${run.spectrum_count} scans, ${run.polarity})`);
        setActiveMzmlMeta({
          name: run.name,
          pdaAvailable: Boolean(run.pda_available),
        });
        setStatusMessage(`Active .mzML: ${run.name} (${run.ms1_count} MS1 / ${run.ms2_count} MS2)`);
        return run;
      } catch (err) {
        toast("error", `Failed to load .mzML: ${errorText(err)}`);
        return null;
      }
    },
    [
      capabilities.mzml,
      patchStudy,
      properties.compound_id,
      properties.esi_m_plus_h,
      properties.formula,
      setActiveMzmlPath,
      setExperimentalHrms,
      setStatusMessage,
      study?.active_id,
      toast,
    ],
  );

  const handleOpenMzmlPicker = useCallback(async () => {
    if (!capabilities.mzml) {
      toast("info", "LC-HRMS/MS .mzML import is not enabled in this runtime.");
      return;
    }
    try {
      const picked = await pickMzmlPath();
      if (picked) {
        await handleLoadMzmlPath(picked);
      }
    } catch (err) {
      toast("error", `Failed to open .mzML: ${errorText(err)}`);
    }
  }, [capabilities.mzml, handleLoadMzmlPath, toast]);

  handleLoadMzmlPathRef.current = handleLoadMzmlPath;

  const handleGenerateDftDeck = useCallback(
    async (req: DftGiaoDeckRequest) => {
      const baseAtoms = conformerEnsemble?.conformers[0]?.conformer.atoms ?? [];
      const enrichedReq: DftGiaoDeckRequest =
        (!req.atoms || req.atoms.length === 0) &&
        conformerEnsemble &&
        conformerEnsemble.conformers.length > 0 &&
        baseAtoms.length > 0
          ? {
              ...req,
              atoms: baseAtoms.map((a) => ({
                element: a.element,
                scene_atom_id: a.is_implicit_h ? null : a.id,
              })),
              conformers: conformerEnsemble.conformers.map((c, idx) => ({
                label: `conf_${String(idx + 1).padStart(2, "0")}`,
                coordinates_angstrom: c.conformer.atoms.map((a) => [a.x, a.y, a.z] as const),
              })),
            }
          : req;
      return nmrGenerateDftDeck(enrichedReq);
    },
    [conformerEnsemble],
  );

  const handleSaveDftDeckFile = useCallback(
    async (req: DftGiaoSaveDeckRequest): Promise<DftGiaoSaveReceipt> => {
      const ext = req.file_extension.replace(/^\./, "") || "inp";
      const filterLabel =
        req.engine === "gaussian"
          ? "Gaussian 16 Input Deck"
          : req.engine === "xtb_crest"
            ? "XYZ Coordinates"
            : "ORCA 6 Input Deck";
      if (isDesktopNativeRuntime()) {
        const outputPath = await pickSavePathDialog(req.file_name, filterLabel, [ext]);
        if (!outputPath) {
          return { ok: false, cancelled: true, saved_path: null, message: null };
        }
        const receipt = await nmrSaveDftDeckFile({
          ...req,
          output_path: outputPath,
          suggested_filename: req.file_name,
        });
        if (receipt.ok) {
          toast("ok", receipt.message || `Saved DFT-GIAO deck to ${receipt.saved_path || outputPath}`);
        }
        return receipt;
      }
      const delivered = await downloadOrShareTextFile(
        req.file_name,
        req.deck,
        "text/plain;charset=utf-8",
      );
      if (!delivered) {
        return { ok: false, cancelled: true, saved_path: null, message: null };
      }
      toast("ok", `Exported DFT-GIAO deck ${req.file_name}`);
      return {
        ok: true,
        cancelled: false,
        saved_path: req.file_name,
        message: `Exported ${req.file_name}`,
      };
    },
    [toast],
  );

  const handleCopyPlainText = useCallback(
    async (text: string, label: string): Promise<void> => {
      if (navigator.clipboard?.writeText) {
        await navigator.clipboard.writeText(text);
        toast("ok", `Copied ${label} to clipboard`);
        return;
      }
      throw new Error("Clipboard API is unavailable in this environment.");
    },
    [toast],
  );

  const handleOverlayDftSimulatedSpectrum = useCallback(
    (payload: DftGiaoOverlayRequest): boolean => {
      const matching = payload.report.shifts.filter((s) => s.nucleus === payload.options.nucleus);
      if (matching.length === 0) {
        toast("error", `No calculated ${payload.options.nucleus} shifts available to overlay`);
        return false;
      }
      const curSpectra = spectraRef.current;
      const isReal1DLoaded = Boolean(
        curSpectra.loadedFolder && !curSpectra.loadedFolder.startsWith("dft-giao://"),
      );
      if (isReal1DLoaded) {
        const activeIsProton = isProtonSpectrum(curSpectra.nucleus);
        const simIsProton = isProtonSpectrum(payload.options.nucleus);
        if (activeIsProton !== simIsProton) {
          toast(
            "error",
            `Nucleus mismatch: active 1D spectrum is ${curSpectra.nucleus}, but the simulated DFT trace is ${payload.options.nucleus}. Switch the simulated nucleus or open a matching ${payload.options.nucleus} spectrum.`,
          );
          return false;
        }
      }

      const nPoints = Math.min(2048, Math.max(256, payload.options.n_points || 1024));
      const ppmMax = payload.options.ppm_max;
      const ppmMin = payload.options.ppm_min;
      const span = Math.max(0.1, ppmMax - ppmMin);
      const halfWidthPpm = Math.max(
        0.005,
        (payload.options.linewidth_hz || 1.0) / Math.max(1, payload.options.bf_mhz || 500),
      );
      const ppmPoints: number[] = new Array(nPoints);
      const intensities: number[] = new Array(nPoints);
      let maxVal = 0;
      for (let i = 0; i < nPoints; i++) {
        const ppm = ppmMax - (i / (nPoints - 1)) * span;
        ppmPoints[i] = Number(ppm.toFixed(4));
        let y = 0;
        for (const s of matching) {
          const d = (ppm - s.shift_ppm) / halfWidthPpm;
          y += 1 / (1 + d * d);
        }
        intensities[i] = y;
        if (y > maxVal) maxVal = y;
      }
      if (maxVal > 0) {
        for (let i = 0; i < nPoints; i++) {
          intensities[i] = Number((intensities[i]! / maxVal).toFixed(5));
        }
      }

      if (!isReal1DLoaded) {
        setPrimaryVisible(false);
        setSpectra((prev) => ({
          ...prev,
          loadedFolder: `dft-giao://${payload.compound_name}/${payload.options.nucleus}`,
          nucleus: payload.options.nucleus,
          spectrometerMhz:
            payload.options.bf_mhz || (payload.options.nucleus === "13C" ? 125.77 : 500.13),
          solventName: prev.solventName || "CDCl3",
          solventRefMatched: false,
          solventRefPpm: null,
          ppmLeft: ppmMax,
          ppmRight: ppmMin,
          fullPpmLeft: ppmMax,
          fullPpmRight: ppmMin,
          recipeVersion: prev.recipeVersion + 1,
        }));
      }

      dftOverlaySeqRef.current += 1;
      const overlaySeq = dftOverlaySeqRef.current;
      setOverlayTraces((prev) => {
        const color = OVERLAY_TRACE_PALETTE[prev.length % OVERLAY_TRACE_PALETTE.length]!;
        const id = `dft_giao_${payload.options.nucleus}_${overlaySeq}`;
        return [
          ...prev,
          {
            id,
            label: `${payload.compound_name} (DFT-GIAO ${payload.options.nucleus})`,
            color,
            visible: true,
            ppmPoints,
            intensities,
          },
        ];
      });
      setStackMode((prev) => (prev === "single" ? "overlay" : prev));
      setActiveMode("spectra");
      setIs2DView(false);
      setDftGiaoOpen(false);
      toast(
        "ok",
        `Overlaid DFT-GIAO ${payload.options.nucleus} simulated spectrum (${matching.length} shift${matching.length === 1 ? "" : "s"})`,
      );
      setStatusMessage(
        `DFT-GIAO ${payload.options.nucleus} Boltzmann overlay added (${matching.length} shifts)`,
      );
      return true;
    },
    [toast],
  );

  const handlePlotAdductEic = useCallback(
    async (payload: AdductEicPlotRequest): Promise<boolean> => {
      try {
        const mzmlPath = payload.mzml_path?.trim() || activeMzmlPath;
        if (mzmlPath && loadedMzmlPathRef.current !== mzmlPath) {
          const run = await loadMzml(mzmlPath);
          const resolvedPath = run.loaded_path || mzmlPath;
          loadedMzmlPathRef.current = resolvedPath;
          setActiveMzmlPath(resolvedPath);
        }
        const res = await extractEic({
          target_mz: payload.target_mz,
          tolerance_ppm: payload.tol_ppm,
        });
        setActiveEicPlot({
          adductName: payload.adduct_name,
          chargeLabel: payload.charge_label,
          polarity: payload.polarity,
          mzmlPath: mzmlPath ?? null,
          targetMz: payload.target_mz,
          observedMz: payload.observed_mz,
          tolPpm: payload.tol_ppm,
          result: res,
        });
        setActiveMode("spectra");
        setIs2DView(false);
        setAdductomicsOpen(false);
        const apexRt = res.main_peak?.apex_rt_min ?? res.trace.apex_rt_min ?? payload.apex_rt_min;
        const area = res.main_peak?.area ?? res.trace.total_area;
        const msg = `Plotted EIC for ${payload.adduct_name} ${payload.charge_label}: m/z ${payload.target_mz.toFixed(4)} (+/- ${payload.tol_ppm} ppm, apex RT ${apexRt.toFixed(2)} min, area ${area.toExponential(2)})`;
        setStatusMessage(msg);
        toast("ok", msg);
        return true;
      } catch (err) {
        toast("error", `EIC extraction failed: ${errorText(err)}`);
        return false;
      }
    },
    [activeMzmlPath, toast],
  );

  const handleInsertAdductOnCanvas = useCallback(
    async (payload: AdductCanvasInsertPayload): Promise<boolean> => {
      try {
        if (payload.smiles?.trim()) {
          const pt = getEphemeralSnapshot().cursorWorldPt;
          const receipt = await drawInsertSmiles(payload.smiles.trim(), pt?.x ?? null, pt?.y ?? null);
          if (!receipt.ok) {
            toast("error", receipt.message || `Insert adduct failed for ${payload.display_name}`);
            return false;
          }
          await afterEdit(receipt);
          setActiveMode("draw");
          setAdductomicsOpen(false);
          window.requestAnimationFrame(() => drawRef.current?.fitCamera());
          toast("ok", `Inserted ${payload.display_name} (${payload.formula_hill}) onto canvas`);
          return true;
        }
        const caption = `${payload.display_name} (${payload.formula_hill}, M = ${payload.monoisotopic_neutral_mass.toFixed(4)} Da)`;
        const landed = await runEdit({
          op: "add_text_box",
          x: 0,
          y: 48,
          markup: caption,
          font_size_pt: 9,
        });
        if (!landed) {
          return false;
        }
        setActiveMode("draw");
        setAdductomicsOpen(false);
        window.requestAnimationFrame(() => drawRef.current?.fitCamera());
        toast("ok", `Added adduct annotation ${payload.display_name} (${payload.formula_hill}) onto canvas`);
        return true;
      } catch (err) {
        toast("error", `Insert adduct failed: ${errorText(err)}`);
        return false;
      }
    },
    [afterEdit, runEdit, toast],
  );

  const caseStudyCompounds = useMemo<readonly CaseVerificationSeedCompound[]>(() => {
    const list = study?.compounds ?? [];
    if (list.length === 0) {
      if (properties.smiles?.trim()) {
        return [
          {
            id: properties.compound_id || "cmpd_001",
            label: properties.label || "Active Structure",
            smiles: properties.smiles,
          },
        ];
      }
      return [];
    }
    return list.map((c) => ({
      id: c.id,
      label: c.active ? properties.label || c.label : c.label,
      smiles: c.active ? properties.smiles || c.smiles || null : c.smiles || null,
    }));
  }, [properties.compound_id, properties.label, properties.smiles, study?.compounds]);

  const caseObservedEvidence = useMemo<CaseObservedEvidenceDto>(() => {
    const proton = isProtonSpectrum(spectra.nucleus);
    const h1Centers = proton ? multiplets.map((m) => m.ppm_center) : [];
    const c13Centers = !proton ? multiplets.map((m) => m.ppm_center) : [];
    const h1IntegralSum = proton
      ? multiplets.reduce(
          (acc, m) =>
            typeof m.normalized_h === "number" && Number.isFinite(m.normalized_h) && m.normalized_h > 0
              ? acc + m.normalized_h
              : acc,
          0,
        )
      : 0;
    return {
      solvent: spectra.solventName || null,
      observed_1h_ppm: h1Centers,
      observed_13c_ppm: c13Centers,
      observed_1h_integral_total: h1IntegralSum > 0 ? Number(h1IntegralSum.toFixed(2)) : null,
      observed_hsqc:
        spectrum2D?.experiment === "HSQC"
          ? crossPeaks2D.map((cp) => [cp.f2Ppm, cp.f1Ppm, cp.isPositive === false] as const)
          : [],
      observed_hmbc:
        spectrum2D?.experiment === "HMBC"
          ? crossPeaks2D.map((cp) => [cp.f2Ppm, cp.f1Ppm] as const)
          : [],
      observed_noesy:
        spectrum2D?.experiment === "NOESY" || spectrum2D?.experiment === "ROESY"
          ? crossPeaks2D.map((cp) => [cp.f2Ppm, cp.f1Ppm, "medium"] as const)
          : [],
      observed_hrms_mh: null,
    };
  }, [
    crossPeaks2D,
    multiplets,
    spectra.nucleus,
    spectra.solventName,
    spectrum2D?.experiment,
  ]);

  const handleRunCaseVerification = useCallback(
    async (
      req: CaseVerificationRequestDto,
      onProgress: (pct: number, stage: string) => void,
    ): Promise<CaseVerificationLoopReportDto> => {
      onProgress(20, `Evaluating ${req.candidates.length} candidate(s) across 25 RDKit gates...`);
      const report = await aiVerifyStructure25Gates(req);
      onProgress(100, "25-Gate CASE verification complete");
      const top = report.ranked_candidates[0];
      if (top) {
        setStatusMessage(`25-Gate CASE winner: ${top.label}`);
      }
      return report;
    },
    [],
  );

  const handleCaseFocusPpm = useCallback(
    (ppm: number, citation: EvidenceCitationDto) => {
      if (citation.kind === "hsqc" || citation.kind === "hmbc" || citation.kind === "noesy") {
        const active2D = spectrum2DRef.current;
        if (!active2D) {
          toast(
            "info",
            `Load a 2D ${citation.kind.toUpperCase()} NMR spectrum in Spectra mode before jumping to this cross-peak.`,
          );
          return;
        }
        const secondary = citation.observed_secondary_ppm;
        if (typeof secondary !== "number" || !Number.isFinite(secondary)) {
          toast("info", `2D ${citation.kind.toUpperCase()} citation does not carry a secondary ppm coordinate.`);
          return;
        }
        let f2: number;
        let f1: number;
        let f2Half: number;
        let f1Half: number;
        if (citation.kind === "noesy") {
          // Homonuclear 1H-1H NOESY: preserve (F2, F1) orientation with symmetric 1H zoom window.
          f2 = ppm;
          f1 = secondary;
          f2Half = 0.6;
          f1Half = 0.6;
        } else {
          const f2IsProton = isProtonSpectrum(active2D.f2_nucleus);
          const f1IsProton = isProtonSpectrum(active2D.f1_nucleus);
          const protonShift = Math.min(ppm, secondary);
          const heteroShift = Math.max(ppm, secondary);
          if (!f2IsProton && f1IsProton) {
            f2 = heteroShift;
            f1 = protonShift;
            f2Half = 10;
            f1Half = 0.6;
          } else {
            f2 = protonShift;
            f1 = heteroShift;
            f2Half = 0.6;
            f1Half = 10;
          }
        }
        setActiveMode("spectra");
        setIs2DView(true);
        setRequested2DView({
          f2High: f2 + f2Half,
          f2Low: f2 - f2Half,
          f1High: f1 + f1Half,
          f1Low: f1 - f1Half,
        });
        setCaseVerifyOpen(false);
        setStatusMessage(
          `Focused 2D ${citation.kind.toUpperCase()} at ${f2.toFixed(2)} / ${f1.toFixed(citation.kind === "noesy" ? 2 : 1)} ppm`,
        );
        return;
      }

      const curSpectra = spectraRef.current;
      if (!curSpectra.loadedFolder) {
        toast(
          "info",
          `Load a 1D NMR spectrum in Spectra mode before jumping to ${ppm.toFixed(2)} ppm.`,
        );
        return;
      }
      const kindStr = String(citation.kind);
      const wants1H = kindStr === "proton_1d" || kindStr === "proton1_d";
      const wants13C = kindStr === "carbon_1d" || kindStr === "carbon1_d";
      const activeIs1H = isProtonSpectrum(curSpectra.nucleus);
      if ((wants1H && !activeIs1H) || (wants13C && activeIs1H)) {
        const expectedNuc = wants1H ? "1H" : "13C";
        toast(
          "info",
          `Active 1D spectrum is ${curSpectra.nucleus}, but this citation is ${expectedNuc} (${ppm.toFixed(2)} ppm). Open a ${expectedNuc} spectrum first.`,
        );
        return;
      }
      handleJumpToPpm(ppm);
      setCaseVerifyOpen(false);
    },
    [handleJumpToPpm, toast],
  );

  const handleCaseHighlightAtom = useCallback(
    (atomId: string, candidate: CaseCandidateProposalDto) => {
      const activeSmiles = propertiesRef.current.smiles?.trim() || "";
      const candSmiles = candidate.smiles?.trim() || "";
      if (!activeSmiles || (candSmiles && activeSmiles !== candSmiles)) {
        toast(
          "info",
          `Candidate "${candidate.label}" is not currently loaded on the canvas. Click "Load onto Canvas" first to highlight atom ${atomId}.`,
        );
        return;
      }
      const currentScene = sceneJsonRef.current;
      const resolved = resolveSceneAtomId(atomId, currentScene);
      const existsOnCanvas = Boolean(
        resolved && currentScene?.atoms.some((a) => a.id === resolved),
      );
      if (!existsOnCanvas || !resolved) {
        toast("info", `Atom ${atomId} is not present on the active canvas.`);
        return;
      }
      handleJumpToAtom(resolved);
      setActiveMode("draw");
      setCaseVerifyOpen(false);
      setStatusMessage(`Highlighted ${resolved} (${candidate.label})`);
    },
    [handleJumpToAtom, toast],
  );

  const handleLoadCaseCandidateOnCanvas = useCallback(
    async (candidate: CaseCandidateProposalDto): Promise<boolean> => {
      if (!candidate.smiles.trim()) return false;
      const nextProps = await loadSmiles(candidate.smiles.trim());
      setDirty(true);
      setProperties(nextProps);
      setConformerEnsemble(null);
      conformerEnsembleSmilesRef.current = null;
      invalidateAutoAssign();
      drawRef.current?.clearSelection();
      setSelection(EMPTY_SELECTION);
      await syncAfterChange();
      setActiveMode("draw");
      setCaseVerifyOpen(false);
      window.requestAnimationFrame(() => drawRef.current?.fitCamera());
      toast("ok", `Loaded ${candidate.label} (${nextProps.formula}) onto canvas`);
      return true;
    },
    [invalidateAutoAssign, syncAfterChange, toast],
  );

  const handleExportCaseAuditJson = useCallback(
    async (filename: string, json: string): Promise<boolean> => {
      const delivered = await downloadOrShareTextFile(
        filename,
        json,
        "application/json;charset=utf-8",
      );
      if (delivered) {
        toast("ok", `Exported CASE audit ${filename}`);
      }
      return delivered;
    },
    [toast],
  );

const MONOISOTOPIC_MASS: Readonly<Record<string, number>> = {
  H: 1.00782503223,
  D: 2.01410177812,
  T: 3.0160492779,
  B: 11.00930536,
  C: 12.0,
  N: 14.00307400443,
  O: 15.99491461957,
  F: 18.99840316273,
  Na: 22.989769282,
  Mg: 23.985041697,
  Al: 26.98153853,
  Si: 27.97692653465,
  P: 30.97376199842,
  S: 31.9720711744,
  Cl: 34.968852682,
  K: 38.9637064864,
  Ca: 39.962590863,
  Fe: 55.9349375,
  Cu: 62.9295975,
  Zn: 63.9291422,
  Se: 79.9165213,
  Br: 78.9183376,
  Pd: 105.9034804,
  Sn: 119.9022016,
  I: 126.9044719,
  Pt: 194.9647911,
  Au: 196.9665687,
};

function computeExactMassFromFormula(formula: string | null | undefined): number | null {
  if (!formula) return null;
  const clean = formula.replace(/[₀₁₂₃₄₅₆₇₈₉]/g, (ch) =>
    String("₀₁₂₃₄₅₆₇₈₉".indexOf(ch)),
  ).trim();
  if (!clean) return null;
  const tokenRe = /([A-Z][a-z]?)(\d*)/g;
  let total = 0;
  let matchedLen = 0;
  let m: RegExpExecArray | null;
  while ((m = tokenRe.exec(clean)) !== null) {
    const sym = m[1]!;
    const mass = MONOISOTOPIC_MASS[sym];
    if (mass === undefined) return null;
    const count = m[2] ? Number(m[2]) : 1;
    if (!Number.isFinite(count) || count <= 0) return null;
    total += mass * count;
    matchedLen += m[0].length;
  }
  return matchedLen === clean.length && total > 0 ? total : null;
}

  const siCompounds = useMemo<readonly SiCompoundEntry[]>(() => {
    const list = study?.compounds ?? [];
    return list.map((c, idx) => {
      const specs = spectraByCompound[c.id] ?? [];
      const kinds = specs.map((s) => s.kind.toUpperCase());
      const twoD = specs
        .filter((s) => /HSQC|HMBC|COSY|NOESY|ROESY|TOCSY/i.test(s.kind))
        .map((s) => s.label ?? s.kind);
      const isCurrent = c.active;
      const hrmsRec = experimentalHrmsByCompound[c.id] ?? null;
      const compExactMass =
        isCurrent && properties.codata_exact_mass > 0
          ? properties.codata_exact_mass
          : computeExactMassFromFormula(c.formula);
      const calcdMh =
        isCurrent && properties.esi_m_plus_h > 0
          ? properties.esi_m_plus_h
          : compExactMass !== null && compExactMass > 0
            ? compExactMass + 1.007276466621
            : null;
      return {
        id: c.id,
        code: `${idx + 1}`,
        name: c.label,
        formula: c.formula,
        exactMass: compExactMass,
        smiles: isCurrent ? properties.smiles : c.smiles ?? undefined,
        completeness: {
          has1H: kinds.some((k) => k === "1H") || (isCurrent && Boolean(spectra.loadedFolder) && isProtonSpectrum(spectra.nucleus)),
          has13C: kinds.some((k) => k === "13C") || (isCurrent && Boolean(spectra.loadedFolder) && !isProtonSpectrum(spectra.nucleus)),
          has19F: kinds.some((k) => k === "19F") || (isCurrent && Boolean(spectra.loadedFolder) && /19F/i.test(spectra.nucleus)),
          has31P: kinds.some((k) => k === "31P") || (isCurrent && Boolean(spectra.loadedFolder) && /31P/i.test(spectra.nucleus)),
          has2D: twoD.length > 0 || (isCurrent && spectrum2D !== null),
          // Honest HRMS: true ONLY when an experimental found m/z passes |Δppm| <= 5.0 (NEVER from calculated exact mass alone)
          hasHrms: Boolean(hrmsRec?.verified),
          hrmsFoundMz: hrmsRec?.foundMz ?? null,
          hrmsCalcdMz: hrmsRec?.calcdMz ?? calcdMh,
          hrmsDeltaPpm: hrmsRec?.deltaPpm ?? null,
          rawFidSha256: isCurrent ? spectra.rawSha256 || null : null,
          solvent: isCurrent ? spectra.solventName || null : null,
          spectrometerMhz: isCurrent ? spectra.spectrometerMhz : undefined,
          undisclosedImpurities: isCurrent ? impurities.filter((imp) => imp.present).map((imp) => imp.short_name) : undefined,
          spectra2DNames: twoD.length > 0 ? twoD : isCurrent && spectrum2D ? [spectrum2D.experiment] : undefined,
        },
        selectedByDefault: true,
      };
    });
  }, [
    experimentalHrmsByCompound,
    impurities,
    properties.codata_exact_mass,
    properties.esi_m_plus_h,
    properties.smiles,
    spectra.loadedFolder,
    spectra.nucleus,
    spectra.rawSha256,
    spectra.solventName,
    spectra.spectrometerMhz,
    spectraByCompound,
    spectrum2D,
    study?.compounds,
  ]);

  const batchStudyCompounds = useMemo<readonly BatchStudyCompoundOption[]>(() => {
    return (study?.compounds ?? []).map((c, idx) => ({
      id: c.id,
      code: `${idx + 1}`,
      name: c.label,
      formula: c.formula,
    }));
  }, [study?.compounds]);

  const highlightedCrossPeak2DIds = useMemo<ReadonlySet<string>>(() => {
    const set = new Set<string>();
    if (hoveredCrossPeak2DId) set.add(hoveredCrossPeak2DId);
    if (selectedCrossPeak2DId) set.add(selectedCrossPeak2DId);
    return set;
  }, [hoveredCrossPeak2DId, selectedCrossPeak2DId]);

  const highlighted2DAtomIds = useMemo<ReadonlySet<string>>(() => {
    const set = new Set<string>();
    if (highlightedPredictedAtomId) set.add(highlightedPredictedAtomId);
    for (const arc of correlationArcs) {
      set.add(`a_${arc.fromAtomId}`);
      set.add(`a_${arc.toAtomId}`);
    }
    return set;
  }, [correlationArcs, highlightedPredictedAtomId]);

  // ------------------------------------------------------------------ extended draw tools, CLI, 2D processing & zoom insets
  const handleSelectExtendedTool = useCallback(
    (tool: ExtendedChemistryTool) => {
      setExtendedTool(tool);
      const labelMap: Record<ExtendedChemistryTool, string> = {
        wavy: "Wavy / undefined stereo bond active",
        dative: "Dative / coordinate bond active",
        front_undercut: "Front-crossing undercut bond active",
        polymer_bracket: "Polymer / repeating unit bracket active",
        transition_state_bracket: "Transition-state ‡ bracket active",
      };
      setStatusMessage(labelMap[tool] ?? `${tool} tool active`);
    },
    [setExtendedTool, setStatusMessage],
  );

  const handleSelectChair = useCallback(() => {
    void executeAction("structure.insert_chair");
  }, []);

  const handleFlipChair = useCallback(() => {
    void executeAction("structure.flip_chair_2d");
  }, []);

  const handleExpandSuperatom = useCallback(() => {
    void executeAction("superatom.toggle_expand");
  }, []);

  const handleAutoAbbreviate = useCallback(() => {
    void executeAction("superatom.auto_abbreviate");
  }, []);

  const handleCommitHoverAbbrev = useCallback(
    (atomId: string, abbrev: string) => {
      void runEdit({ op: "set_label", atom_id: atomId, x: 0, y: 0, text: abbrev }).then((ok) => {
        if (ok) toast("ok", `Applied ${abbrev} on ${atomId} · ⌘Z to undo`);
      });
    },
    [runEdit, toast],
  );

  const handleDrawAction = useCallback(
    (actionId: string) => {
      if (actionId === "view.toggle_atom_numbers") {
        void handleToggleAtomNumbers();
        return;
      }
      void runAction(actionId, getEphemeralSnapshot().hoveredHit?.id, `${actionId} applied`);
    },
    [handleToggleAtomNumbers, runAction],
  );

  const toApod2D = (kind: Process2DParams["f2Apod"], param: number): Apodization2DDto => {
    if (kind === "none") return { kind: "none" };
    if (kind === "em") return { kind: "em", lb_hz: param };
    if (kind === "sine") return { kind: "sine", shift_deg: param };
    return { kind: "qsine", shift_deg: param };
  };

  const handleRun2DProcess = useCallback(
    async (params: Process2DParams) => {
      patchStudy({ process2DBusy: true });
      try {
        const processed = await process2DSpectrum({
          f2_apod: toApod2D(params.f2Apod, params.f2ApodParam),
          f1_apod: toApod2D(params.f1Apod, params.f1ApodParam),
          f2_ph0_deg: params.f2Ph0Deg,
          f2_ph1_deg: params.f2Ph1Deg,
          f1_ph0_deg: params.f1Ph0Deg,
          f1_ph1_deg: params.f1Ph1Deg,
          magnitude_mode: params.magnitudeMode,
          t1_noise_subtract: params.t1NoiseSubtract,
          baseline_f2: params.baselineF2,
          baseline_f1: params.baselineF1,
        });
        setSpectrum2D(processed);
        patchStudy({
          f1FoldingWarnings: processed.warnings ?? [],
        });
        const rendered = await render2DFrameNmr2({
          base_level: (processed.base_level || 0.1) * contourThresholdRef.current,
          num_levels: contourLevelsRef.current,
          include_negative: contourPolarityRef.current !== "positive",
        });
        setNmr2Frame(rendered.frame);
        toast("ok", `Processed 2D ${processed.experiment} (${processed.elapsed_ms.toFixed(1)} ms)`);
      } catch (err) {
        toast("error", `2D processing failed: ${errorText(err)}`);
      } finally {
        patchStudy({ process2DBusy: false });
      }
    },
    [patchStudy, setNmr2Frame, setSpectrum2D, toast],
  );

  const external1DOptions = useMemo<readonly External1DProjectionOption[]>(() => {
    const out: External1DProjectionOption[] = [];
    const seen = new Set<string>();
    for (const tr of study1DTraces) {
      if (seen.has(tr.id)) continue;
      seen.add(tr.id);
      out.push({
        id: tr.id,
        label: `${tr.compound_label} · ${tr.label} (${tr.nucleus}${tr.is_active ? ", active" : ""})`,
        nucleus: tr.nucleus,
        isSigned: /DEPT/i.test(tr.nucleus),
      });
    }
    if (out.length === 0 && spectra.loadedFolder) {
      const dsName = spectra.loadedFolder.split("/").pop() || "Active 1D";
      out.push({
        id: "active_1d",
        label: `${spectra.nucleus || "1H"} · ${dsName}`,
        nucleus: spectra.nucleus || "1H",
        isSigned: /DEPT/i.test(spectra.nucleus || ""),
      });
    }
    for (const tr of overlayTraces) {
      if (seen.has(tr.id)) continue;
      seen.add(tr.id);
      out.push({
        id: tr.id,
        label: tr.label,
        nucleus: "1H",
      });
    }
    return out;
  }, [overlayTraces, spectra.loadedFolder, spectra.nucleus, study1DTraces]);

  const handleSelectExternal1D = useCallback(
    (axis: "f2" | "f1", sourceId: string | null) => {
      if (axis === "f2") patchStudy({ selectedExternalF2Id: sourceId });
      else patchStudy({ selectedExternalF1Id: sourceId });
    },
    [patchStudy],
  );

  const resolveExternal1DTrack = useCallback(
    (sourceId: string | null): Projection1DTrack | null => {
      if (!sourceId) return null;
      if (sourceId === "active_1d") {
        const activeTrace =
          study1DTraces.find((t) => t.is_active && t.ppm_points.length > 0) ??
          study1DTraces.find((t) => t.ppm_points.length > 0);
        if (activeTrace) {
          return {
            ppmPoints: activeTrace.ppm_points,
            intensities: activeTrace.intensities,
            label: `${activeTrace.nucleus} · ${activeTrace.label}`,
            isExternal: true,
            isSigned: /DEPT/i.test(activeTrace.nucleus),
            nucleus: activeTrace.nucleus,
          };
        }
        return null;
      }
      const studyTrace = study1DTraces.find((t) => t.id === sourceId);
      if (studyTrace && studyTrace.ppm_points.length > 0 && studyTrace.intensities.length > 0) {
        return {
          ppmPoints: studyTrace.ppm_points,
          intensities: studyTrace.intensities,
          label: `${studyTrace.nucleus} · ${studyTrace.label}`,
          isExternal: true,
          isSigned: /DEPT/i.test(studyTrace.nucleus),
          nucleus: studyTrace.nucleus,
        };
      }
      const ov = overlayTraces.find((t) => t.id === sourceId);
      if (ov && ov.intensities.length > 0) {
        return {
          ppmPoints: ov.ppmPoints,
          intensities: ov.intensities,
          label: ov.label,
          isExternal: true,
        };
      }
      return null;
    },
    [overlayTraces, study1DTraces],
  );

  const externalF2Track = useMemo(
    () => resolveExternal1DTrack(selectedExternalF2Id),
    [resolveExternal1DTrack, selectedExternalF2Id],
  );
  const externalF1Track = useMemo(
    () => resolveExternal1DTrack(selectedExternalF1Id),
    [resolveExternal1DTrack, selectedExternalF1Id],
  );

  const handleUpdateIntegralBounds = useCallback(
    (multipletId: string, ppmHigh: number, ppmLow: number) => {
      void (async () => {
        try {
          const list = await editMultiplet({
            id: multipletId,
            ppm_high: ppmHigh,
            ppm_low: ppmLow,
          });
          setMultiplets(list);
          setDirty(true);
          invalidateAutoAssign();
        } catch (err) {
          toast("error", `Failed to update integral bounds: ${errorText(err)}`);
        }
      })();
    },
    [invalidateAutoAssign, toast],
  );

  const handleUpdateIntegralBias = useCallback(
    (multipletId: string, bias: number, slope: number) => {
      updateStudy((prev) => ({
        integralBiases: {
          ...prev.integralBiases,
          [multipletId]: { bias, slope },
        },
      }));
      if (integralBiasTimerRef.current !== null) {
        window.clearTimeout(integralBiasTimerRef.current);
      }
      integralBiasTimerRef.current = window.setTimeout(() => {
        integralBiasTimerRef.current = null;
        void spectraUpdateIntegralBias({ id: multipletId, bias, slope })
          .then((list) => {
            if (Array.isArray(list) && list.length > 0) {
              setMultiplets(list);
              setDirty(true);
              invalidateAutoAssign();
            }
          })
          .catch(() => undefined);
      }, 120);
    },
    [invalidateAutoAssign, updateStudy],
  );

  const handleToggleSpectraOnlyMode = useCallback(
    (next?: boolean) => {
      setSpectraOnlyMode((prev) => {
        const target = next !== undefined ? next : !prev;
        if (target) {
          setHomeOpen(false);
          setActiveMode("spectra");
          setShowStudyTree(false);
          setStatusMessage("Spectra-Only mode: full-width 1D/2D workspace");
        } else {
          setShowStudyTree(true);
          setStatusMessage("Restored Study & Structure sidebar");
        }
        return target;
      });
    },
    [setShowStudyTree],
  );

  const handleCopySpectrumToCompound = useCallback(
    async (targetCompoundId: string) => {
      const activeTrace = study1DTracesRef.current.find((t) => t.is_active);
      const spectrumId =
        activeSpectrumId ??
        activeTrace?.id ??
        (is2DViewRef.current ? spectrum2DRef.current?.id : null);
      if (!spectrumId) {
        toast("info", "Load or select a spectrum first before copying to another compound.");
        return;
      }
      const targetCompound = study?.compounds.find((c) => c.id === targetCompoundId);
      try {
        const updatedStudy = await spectraCopyToCompound({
          spectrum_id: spectrumId,
          target_compound_id: targetCompoundId,
        });
        applyStudy(updatedStudy, false);
        setDirty(true);
        void refreshCompoundSpectraFor(targetCompoundId);
        void refreshStudy1DTraces();
        toast("ok", `Copied spectrum to ${targetCompound?.label ?? targetCompoundId}`);
      } catch (err) {
        toast("error", `Copy spectrum failed: ${errorText(err)}`);
      }
    },
    [activeSpectrumId, applyStudy, refreshCompoundSpectraFor, refreshStudy1DTraces, study?.compounds, toast],
  );

  const handleAddZoomInset = useCallback(
    (inset: ZoomInsetBox) => {
      updateStudy((prev) => ({ extraInsets: [...prev.extraInsets, inset] }));
    },
    [updateStudy],
  );

  const handleUpdateZoomInset = useCallback(
    (inset: ZoomInsetBox) => {
      updateStudy((prev) => ({
        extraInsets: prev.extraInsets.map((item) => (item.id === inset.id ? inset : item)),
      }));
    },
    [updateStudy],
  );

  const handleRemoveZoomInset = useCallback(
    (id: string) => {
      updateStudy((prev) => ({
        extraInsets: prev.extraInsets.filter((item) => item.id !== id),
      }));
    },
    [updateStudy],
  );

  const handleExecSpectroscopyCli = useCallback(
    async (commandLine: string): Promise<SpectroscopyCliResult> => {
      pushCliHistory(commandLine);
      const res = await execSpectroscopyCli(commandLine, {
        is_2d: is2DViewRef.current,
        nucleus: spectraRef.current.nucleus,
        solvent: spectraRef.current.solventName,
      });
      if (res.recipe_patch) {
        const patch: ProcessingParamsPatch = {
          ...(typeof res.recipe_patch.lb_hz === "number" ? { lbHz: res.recipe_patch.lb_hz } : {}),
          ...(typeof res.recipe_patch.gb === "number" ? { gbParam: res.recipe_patch.gb } : {}),
          ...(typeof res.recipe_patch.ssb === "number" ? { ssbParam: res.recipe_patch.ssb } : {}),
          ...(res.recipe_patch.arpls_enabled === true
            ? { baselineMode: "auto" as const }
            : {}),
        };
        if (Object.keys(patch).length > 0) {
          await handleUpdateProcessingParams(patch);
        }
      }
      for (const step of res.steps) {
        if (!step.ok || !step.directive) continue;
        switch (step.directive.op) {
          case "apk":
          case "efp":
            await handleAutoPhase();
            break;
          case "abs":
            await handleToggleBaseline(true);
            break;
          case "sref":
            await handleSolventLockRef();
            break;
          case "pp":
          case "int":
            await handleAnalyzeMultiplets();
            break;
          case "xfb":
            await handleRun2DProcess({
              f2Apod: "qsine",
              f2ApodParam: 90,
              f1Apod: "qsine",
              f1ApodParam: 90,
              f2Ph0Deg: 0,
              f2Ph1Deg: 0,
              f1Ph0Deg: 0,
              f1Ph1Deg: 0,
              f1PhaseExplicit: false,
              fcorF1: 0.5,
              magnitudeMode: false,
              t1NoiseSubtract: true,
              baselineF2: true,
              baselineF1: true,
            });
            break;
          case "mc":
            await handleRun2DProcess({
              f2Apod: "sine",
              f2ApodParam: 0,
              f1Apod: "sine",
              f1ApodParam: 0,
              f2Ph0Deg: 0,
              f2Ph1Deg: 0,
              f1Ph0Deg: 0,
              f1Ph1Deg: 0,
              f1PhaseExplicit: false,
              fcorF1: 0.5,
              magnitudeMode: true,
              t1NoiseSubtract: false,
              baselineF2: false,
              baselineF1: false,
            });
            break;
          case "fit_t1": {
            const fit = await fitPseudo2D({
              kind: "t1",
              delays_s: [0.05, 0.2, 0.5, 1.0, 2.0, 5.0],
              intensities: [-0.92, -0.56, -0.1, 0.42, 0.78, 0.98],
            });
            if (fit.kind === "t1") {
              toast("ok", `T1 fit: ${fit.t1_s.toFixed(3)} s (R²=${fit.r_squared.toFixed(4)})`);
            }
            break;
          }
          case "fit_dosy": {
            const fit = await fitPseudo2D({
              kind: "dosy",
              grad_strengths_t_per_m: [0.02, 0.08, 0.16, 0.26, 0.36, 0.48],
              intensities: [1.0, 0.88, 0.64, 0.38, 0.19, 0.07],
              params: {
                nucleus: "1H",
                delta_s: 0.002,
                big_delta_s: 0.1,
              },
            });
            if (fit.kind === "dosy") {
              toast(
                "ok",
                `DOSY fit: D=${fit.diffusion_m2_per_s.toExponential(2)} m²/s (logD=${fit.log10_d.toFixed(2)}, R²=${fit.r_squared.toFixed(4)})`,
              );
            }
            break;
          }
          default:
            break;
        }
      }
      toast(res.ok ? "ok" : "error", res.summary);
      return res;
    },
    [
      handleAnalyzeMultiplets,
      handleAutoPhase,
      handleRun2DProcess,
      handleSolventLockRef,
      handleToggleBaseline,
      handleUpdateProcessingParams,
      pushCliHistory,
      toast,
    ],
  );

  // ------------------------------------------------------------------ action router
  const executeAction = useCallback(
    async (action: string, targetId?: string, fromHoverKey = false) => {
      switch (action) {
        case "mode.draw":
          setHomeOpen(false);
          setActiveMode("draw");
          return;
        case "mode.spectra":
          setHomeOpen(false);
          setActiveMode("spectra");
          return;
        case "mode.assign_si":
          setHomeOpen(false);
          setActiveMode("assign");
          return;
        case "mode.lookup":
          openLookupWithMode(activeModeRef.current === "spectra" ? "compound" : "reactions");
          return;
        case "mode.ai":
          if (!capabilities.ai) {
            toast("info", "Opt-in AI Assistant is available in BondSmith Desktop / iOS.");
            return;
          }
          setHomeOpen(false);
          setLookupOpen(false);
          setAiOpen(false);
          setAiEverOpened(true);
          setActiveMode("ai");
          return;
        case "ui.command_palette":
          setPaletteOpen((v) => !v);
          return;
        case "ui.toggle_home":
          setHomeOpen((v) => !v);
          return;
        case "ui.quick_insert":
          setQuickInsertOpen(true);
          return;
        case "ui.examples_gallery":
          setExamplesOpen(true);
          return;
        case "chem.conformer_3d":
          handleOpenConformer3D();
          return;
        case "spectra.predict_shifts":
          handleTogglePredictedShifts();
          return;
        case "spectra.auto_assign":
          setActiveMode("assign");
          void handleRunAutoAssign();
          return;
        case "spectra.open_multi_vendor":
          void handleOpenMultiVendorSpectrum();
          return;
        case "spectra.open_2d":
          void handleLoad2DSpectrum(undefined, true);
          return;
        case "spectra.open_2d_file":
          void handleLoad2DSpectrum(undefined, false);
          return;
        case "spectra.auto_assign_2d":
          void handleJointAutoAssign2D();
          return;
        case "chem.tlc_plate":
          setTlcOpen(true);
          return;
        case "chem.helm_builder":
          setHelmOpen(true);
          return;
        case "chem.check_mechanism":
          void handleCheckMechanism();
          return;
        case "export.supporting_info":
        case "export.reviewer2_audit":
          setSiOpen(true);
          return;
        case "export.collaborator_bundle":
          setSiOpen(true);
          return;
        case "export.overleaf_sty": {
          const sty = await exportOverleafCompoundsSty({
            compounds: (study?.compounds ?? []).map((c, idx) => ({
              compound_id: c.id,
              display_label: `${idx + 1}`,
              name: c.label,
              formula: c.formula,
            })),
          });
          if (sty.ok && sty.sty_text) {
            await downloadOrShareTextFile("compounds.sty", sty.sty_text, "application/x-tex");
            toast("ok", sty.summary);
          }
          return;
        }
        case "export.patch_docx":
          setSiOpen(true);
          return;
        case "spectra.focus_cli":
          window.dispatchEvent(new CustomEvent("bondsmith:focus-cli"));
          return;
        case "ms.load_mzml":
          void handleOpenMzmlPicker();
          return;
        case "spectra.batch_folder":
          setBatchNmrOpen(true);
          return;
        case "spectra.deconvolve_region":
          setActiveMode("spectra");
          setIs2DView(false);
          void handleRunDeconvolution({
            model: "PseudoVoigt",
            ppmHigh: Math.max(spectraRef.current.ppmLeft, spectraRef.current.ppmRight),
            ppmLow: Math.min(spectraRef.current.ppmLeft, spectraRef.current.ppmRight),
          });
          return;
        case "spectra.detect_impurities":
          setActiveMode("spectra");
          setIs2DView(false);
          void handleDetectImpurities();
          return;
        case "view.toggle_cip_labels":
          void handleToggleCipLabels();
          return;
        case "view.toggle_atom_numbers":
          void handleToggleAtomNumbers();
          return;
        case "export.latex_chemfig":
          void handleExportLatex("chemfig");
          return;
        case "export.nmredata":
          void handleExportNmreData();
          return;
        case "ai.rank_regioisomers_case":
          void handleOpenCaseReferee();
          return;
        case "spectra.dft_giao":
          if (!capabilities.nativeFs) {
            toast("info", "DFT-GIAO Boltzmann NMR requires BondSmith Desktop.");
            return;
          }
          setDftGiaoOpen(true);
          return;
        case "ms.adductomics":
          if (!capabilities.mzml) {
            toast("info", "LC-HRMS/MS Adductomics is unavailable in this runtime.");
            return;
          }
          setAdductomicsOpen(true);
          return;
        case "ai.case_verification_25_gates":
          if (!capabilities.rdkit) {
            toast("info", "25-Gate RDKit CASE Verification requires BondSmith Desktop with RDKit.");
            return;
          }
          setCaseVerifyOpen(true);
          return;
        case "ui.export_chemical_formats":
          setExportOpen(true);
          return;
        case "ui.toggle_ai":
          if (!capabilities.ai) {
            toast("info", "Opt-in AI Assistant is available in BondSmith Desktop / iOS.");
            return;
          }
          if (homeOpen) {
            setHomeOpen(false);
            setLookupOpen(false);
            setAiOpen(false);
            setAiEverOpened(true);
            setActiveMode("ai");
          } else if (activeModeRef.current === "ai") {
            setActiveMode("draw");
          } else {
            setAiOpen((v) => !v);
          }
          return;
        case "ui.export_options":
          setExportOpen(true);
          return;
        case "export.open_figsmith":
          await handleOpenInFigsmith();
          return;
        case "ui.guide_book":
          setGuideOpen((v) => !v);
          return;
        case "ui.check_updates":
          openUpdates();
          return;
        case "view.print_preview_lock":
          setPrintPreviewLock((v) => !v);
          return;
        case "view.toggle_warnings":
          handleToggleWarnings();
          return;
        case "ai.review_structure":
          handleAskAiAboutWarning(undefined);
          return;
        case "view.toggle_theme":
          handleToggleTheme(false);
          return;
        case "view.zoom_in":
          drawRef.current?.zoomIn();
          return;
        case "view.zoom_out":
          drawRef.current?.zoomOut();
          return;
        case "view.zoom_fit":
          drawRef.current?.fitCamera();
          return;
        case "view.zoom_100":
          drawRef.current?.zoom100();
          return;
        case "view.zoom_selection":
          drawRef.current?.fitSelection();
          return;
        case "ui.toggle_inspector":
          setShowInspector((v) => !v);
          return;
        case "ui.toggle_study_tree":
          if (spectraOnlyMode) {
            setSpectraOnlyMode(false);
            setShowStudyTree(true);
          } else {
            setShowStudyTree((v) => !v);
          }
          return;
        case "clipboard.copy_vector":
          await handleCopyProfile("universal_mac_pdf14");
          if (activeMode === "draw") await copySelectionToCanvas();
          return;
        case "clipboard.smart_paste":
          if (activeMode === "draw") await handleSmartPaste();
          return;
        case "draw.duplicate":
          await duplicateSelection();
          return;
        case "tool.reaction_arrows":
          selectTool({ tool: "arrow" });
          return;
        case "tool.symbols":
          selectTool({ tool: "stamp" });
          return;
        case "tool.brackets":
          selectTool({ tool: "shape" });
          return;
        case "clipboard.copy_ms_office_svg_first":
          await handleCopyProfile("ms_office_svg_first");
          return;
        case "clipboard.copy_smiles":
          await handleCopyProfile("canonical_smiles");
          return;
        case "clipboard.copy_context_text":
          await handleCopyProfile("inchikey_text");
          return;
        case "study.new_compound":
          handleNewCompound();
          return;
        case "study.save":
          await handleSave(false);
          return;
        case "study.save_as":
          await handleSave(true);
          return;
        case "study.save_compound":
          await handleSaveActiveCompound();
          return;
        case "study.open":
          await handleOpen();
          return;
        case "study.export_pdf":
          await handleExport("pdf");
          return;
        case "draw.select_molecule_or_marquee":
          selectTool({ tool: "select" });
          return;
        case "draw.toggle_lasso":
          setActiveTool((t) => (t === "lasso" ? "select" : "lasso"));
          return;
        case "draw.select_all":
          setActiveMode("draw");
          setActiveTool((t) => (t === "lasso" ? "lasso" : "select"));
          drawRef.current?.selectAll();
          return;
        case "draw.escape":
          drawRef.current?.clearSelection();
          setSelection(EMPTY_SELECTION);
          return;
        case "tool.bond":
          selectTool({ tool: "bond", bondPreset: "single" });
          return;
        case "tool.solid_wedge":
          selectTool({ tool: "bond", bondPreset: "solid_wedge" });
          return;
        case "tool.hashed_wedge":
          selectTool({ tool: "bond", bondPreset: "hashed_wedge" });
          return;
        case "tool.chain":
          selectTool({ tool: "chain" });
          return;
        case "tool.text":
          selectTool({ tool: "text" });
          return;
        case "tool.benzene":
          selectTool({ tool: "ring", ringKind: "benzene" });
          return;
        case "tool.cyclohexane":
          selectTool({ tool: "ring", ringKind: "cyclohexane" });
          return;
        case "tool.eraser":
          selectTool({ tool: "eraser" });
          return;
        case "atom.inline_label_edit":
          if (!targetId) {
            toast("info", "Hover an atom or bond on the canvas first, then press its shortcut or right-click");
            return;
          }
          drawRef.current?.openLabelEditor(targetId);
          return;
        case "structure.clear":
          await clearCanvas();
          return;
        case "structure.cleanup_2d":
          await runAction("structure.cleanup_2d", undefined, "Clean 2D applied · ⌘Z to undo");
          return;
        case "spectra.phase_hud":
          setManualPeakMode(false);
          setPivotPickMode(false);
          setSpectra((p) => ({
            ...p,
            activeHud: p.activeHud === "phase" ? "none" : "phase",
            boxZoomActive: false,
            manualRefActive: false,
            integrateActive: false,
          }));
          return;
        case "spectra.auto_phase":
          await handleAutoPhase();
          return;
        case "spectra.baseline_hud":
          setManualPeakMode(false);
          setPivotPickMode(false);
          setSpectra((p) => ({
            ...p,
            activeHud: p.activeHud === "baseline" ? "none" : "baseline",
            boxZoomActive: false,
            manualRefActive: false,
            integrateActive: false,
          }));
          return;
        case "spectra.solvent_lock_ref":
          await handleSolventLockRef();
          return;
        case "spectra.manual_ref":
          setManualPeakMode(false);
          setPivotPickMode(false);
          setSpectra((p) => ({
            ...p,
            manualRefActive: !p.manualRefActive,
            boxZoomActive: false,
            integrateActive: false,
            activeHud: "none",
          }));
          return;
        case "spectra.analyze_multiplets":
          await handleAnalyzeMultiplets();
          return;
        case "spectra.integrate_mode":
          setManualPeakMode(false);
          setPivotPickMode(false);
          setSpectra((p) => ({
            ...p,
            integrateActive: !p.integrateActive,
            boxZoomActive: false,
            manualRefActive: false,
            activeHud: "none",
          }));
          return;
        case "spectra.manual_peak":
          setManualPeakMode((prev) => {
            const next = !prev;
            if (next) {
              setPivotPickMode(false);
              setSpectra((p) => ({
                ...p,
                activeHud: "none",
                boxZoomActive: false,
                integrateActive: false,
                manualRefActive: false,
              }));
              setStatusMessage("Manual peak mode: click to add, click again to remove · drag to pick above the line and clear below it · Shift+click deletes · Esc exits");
            } else {
              setStatusMessage("Manual peak mode: OFF");
            }
            return next;
          });
          return;
        case "spectra.toggle_2d_markers":
          setShow2DMarkers((prev) => {
            const next = !prev;
            setStatusMessage(next ? "2D cross-peak markers shown" : "2D cross-peak markers hidden");
            return next;
          });
          return;
        case "spectra.preview_experimental":
          setExpPreviewOpen(true);
          return;
        case "spectra.full_spectrum":
          handleFullSpectrum();
          return;
        case "spectra.publication_range":
          if (activeMode === "spectra") void handlePublicationRange();
          return;
        case "spectra.fit_height":
          setSpectra((p) => ({ ...p, yScale: 1.0, fitHeight: (p.fitHeight ?? 0) + 1 }));
          return;
        case "spectra.scale_up":
          setSpectra((p) => ({ ...p, yScale: Math.min(MAX_Y_SCALE, p.yScale * 1.25) }));
          return;
        case "spectra.scale_down":
          setSpectra((p) => ({ ...p, yScale: Math.max(0.15, p.yScale / 1.25) }));
          return;
        case "spectra.description":
          if (activeMode === "spectra") window.dispatchEvent(new Event(TOGGLE_DESCRIPTION));
          return;
        case "spectra.box_zoom":
          setManualPeakMode(false);
          setPivotPickMode(false);
          setSpectra((p) => ({
            ...p,
            boxZoomActive: !p.boxZoomActive,
            manualRefActive: false,
            integrateActive: false,
            ...(p.boxZoomActive ? {} : { activeHud: "none" }),
          }));
          return;
        case "spectra.zoom_out":
          setSpectra((p) => {
            const fullSpan = Math.max(0.005, p.fullPpmLeft - p.fullPpmRight);
            const curSpan = Math.max(0.005, p.ppmLeft - p.ppmRight);
            const nextSpan = Math.min(fullSpan, curSpan * 1.5);
            const center = 0.5 * (p.ppmLeft + p.ppmRight);
            const nextLeft = Math.min(p.fullPpmLeft, Math.max(p.fullPpmRight + nextSpan, center + nextSpan * 0.5));
            return { ...p, ppmLeft: nextLeft, ppmRight: nextLeft - nextSpan };
          });
          return;
        case "spectra.toggle_crosshair":
          setSpectra((p) => ({ ...p, crosshairEnabled: !p.crosshairEnabled }));
          return;
        case "spectra.pointer":
          setPickingFor(null);
          setManualPeakMode(false);
          setPivotPickMode(false);
          setSpectra((p) => ({
            ...p,
            boxZoomActive: false,
            manualRefActive: false,
            integrateActive: false,
            activeHud: "none",
          }));
          return;
        default: {
          if ((action.startsWith("atom.") || action.startsWith("bond.")) && !targetId) {
            toast("info", "Hover an atom or bond on the canvas first, then press its shortcut or right-click");
            return;
          }
          const okToast = fromHoverKey ? `${hoverActionShortLabel(action)} applied · ⌘Z` : undefined;
          await runAction(action, targetId, okToast);
          if (fromHoverKey && targetId) {
            drawRef.current?.flashEntity(targetId);
          }
        }
      }
    },
    [
      activeMode,
      capabilities,
      clearCanvas,
      handlePublicationRange,
      copySelectionToCanvas,
      duplicateSelection,
      handleAnalyzeMultiplets,
      handleAutoPhase,
      handleCopyProfile,
      handleExport,
      handleFullSpectrum,
      handleNewCompound,
      handleOpen,
      handleOpenConformer3D,
      handleOpenInFigsmith,
      handleOpenMultiVendorSpectrum,
      handleOpenMzmlPicker,
      handleRunAutoAssign,
      handleSave,
      handleSaveActiveCompound,
      handleSmartPaste,
      handleSolventLockRef,
      handleTogglePredictedShifts,
      handleToggleTheme,
      handleToggleWarnings,
      handleAskAiAboutWarning,
      handleLoad2DSpectrum,
      handleJointAutoAssign2D,
      handleCheckMechanism,
      handleRunDeconvolution,
      handleDetectImpurities,
      handleToggleCipLabels,
      handleToggleAtomNumbers,
      handleExportLatex,
      handleExportNmreData,
      handleOpenCaseReferee,
      homeOpen,
      openLookupWithMode,
      openUpdates,
      runAction,
      selectTool,
      setShowStudyTree,
      spectraOnlyMode,
      study,
      toast,
    ],
  );

  // ------------------------------------------------------------------ keyboard
  useEffect(() => {
    const onKeyDown = (e: KeyboardEvent): void => {
      const target = e.target as HTMLElement | null;
      const inField =
        target?.tagName === "INPUT" || target?.tagName === "TEXTAREA" || target?.isContentEditable === true;

      const isMac = typeof navigator !== "undefined" && navigator.platform.toUpperCase().includes("MAC");
      const mod = isMac ? e.metaKey : e.ctrlKey;
      const isQuickInsertShortcut =
        mod &&
        e.shiftKey &&
        !e.altKey &&
        (e.code === "KeyN" || e.key.toLowerCase() === "n");
      const isOpenLookupShortcut =
        mod &&
        e.shiftKey &&
        !e.altKey &&
        (e.code === "KeyF" || e.key.toLowerCase() === "f");

      if (leaveBusyRef.current) return;

      if (anyBlockingModalOpenRef.current) {
        if (isQuickInsertShortcut && quickInsertOpenRef.current && !otherBlockingModalOpenRef.current) {
          e.preventDefault();
          setQuickInsertOpen(false);
        }
        return;
      }

      if (isQuickInsertShortcut && !inField) {
        e.preventDefault();
        setQuickInsertOpen(true);
        return;
      }

      if (isOpenLookupShortcut && !inField) {
        e.preventDefault();
        openLookupWithMode("reactions");
        return;
      }

      // While HomeView overlays the workspace, allow only Global bindings and never fire hidden canvas shortcuts.
      if (homeOpenRef.current) {
        const homeMatch = dispatchKeyEvent(e, {
          mode: activeMode,
          hoveredKind: "none",
          hoverKeysEnabled: false,
        });
        if (homeMatch && homeMatch.scope === "Global") {
          e.preventDefault();
          void executeAction(homeMatch.action);
        }
        return;
      }

      const isInteractiveTarget = Boolean(
        target?.closest?.('button, select, [role="button"], [role="switch"], [role="radio"], [role="tab"]'),
      );

      if (e.code === "Space" && isInteractiveTarget) {
        return;
      }

      if (
        e.code === "Space" &&
        activeMode === "draw" &&
        !inField &&
        !e.shiftKey &&
        !e.metaKey &&
        !e.ctrlKey &&
        !e.altKey
      ) {
        e.preventDefault();
        if (!e.repeat) {
          spacePanDraggedRef.current = false;
          spacePanHeldRef.current = true;
          setSpacePanHeld(true);
        }
        return;
      }

      if (
        activeMode === "draw" &&
        !inField &&
        (e.key === "Backspace" || e.key === "Delete") &&
        !e.metaKey &&
        !e.ctrlKey &&
        !e.altKey
      ) {
        const sel = drawRef.current?.getSelection() ?? selectionRef.current;
        if (selectionCount(sel) > 0) {
          e.preventDefault();
          void deleteSelection();
          return;
        }
      }

      const hovered = getEphemeralSnapshot().hoveredHit;
      const hoveredKind =
        hovered?.kind === "atom"
          ? "atom"
          : hovered?.kind === "bond"
            ? "bond"
            : hovered?.kind === "superatom"
              ? "superatom"
              : "none";

      // Authoritative hover-key aliases (Shift+6 benzene sprout/fuse & =/_ formal charge aliases)
      if (
        activeMode === "draw" &&
        !inField &&
        hoverKeysRef.current &&
        !e.metaKey &&
        !e.ctrlKey &&
        !e.altKey &&
        hovered?.id
      ) {
        const isShift6 = (e.code === "Digit6" && e.shiftKey) || e.key === "^";
        if (hoveredKind === "atom" || hoveredKind === "superatom") {
          if (e.key === "=" || (!e.shiftKey && e.code === "Equal")) {
            e.preventDefault();
            void executeAction("atom.charge_increment", hovered.id, true);
            return;
          }
          if (e.key === "_" || (e.shiftKey && e.code === "Minus")) {
            e.preventDefault();
            void executeAction("atom.charge_decrement", hovered.id, true);
            return;
          }
          if (isShift6) {
            e.preventDefault();
            const atomId = hovered.id;
            void runEdit({ op: "ring_on_atom", ring: "benzene", atom_id: atomId }).then((ok) => {
              if (ok) {
                drawRef.current?.flashEntity(atomId);
                toast("ok", "Sprouted phenyl · ⌘Z");
              }
            });
            return;
          }
        } else if (hoveredKind === "bond" && isShift6) {
          e.preventDefault();
          void executeAction("bond.fuse_ring.benzene", hovered.id, true);
          return;
        }
      }

      const match = dispatchKeyEvent(e, {
        mode: activeMode,
        hoveredKind,
        hoverKeysEnabled: hoverKeysRef.current,
      });
      if (!match) return;

      e.preventDefault();
      const isHoverMutation =
        (match.scope === "DrawHoverAtom" || match.scope === "DrawHoverBond") &&
        match.action !== "atom.inline_label_edit";
      void executeAction(match.action, hovered?.id, isHoverMutation);
    };

    const onKeyUp = (e: KeyboardEvent): void => {
      if (e.code === "Space") {
        const wasHeld = spacePanHeldRef.current;
        const dragged = spacePanDraggedRef.current;
        spacePanHeldRef.current = false;
        spacePanDraggedRef.current = false;
        setSpacePanHeld(false);
        if (wasHeld && !dragged && activeMode === "draw") {
          selectTool({ tool: "select" });
        }
      }
    };

    const onBlur = (): void => {
      if (spacePanHeldRef.current) {
        spacePanHeldRef.current = false;
        spacePanDraggedRef.current = false;
        setSpacePanHeld(false);
      }
    };

    window.addEventListener("keydown", onKeyDown);
    window.addEventListener("keyup", onKeyUp);
    window.addEventListener("blur", onBlur);
    return () => {
      window.removeEventListener("keydown", onKeyDown);
      window.removeEventListener("keyup", onKeyUp);
      window.removeEventListener("blur", onBlur);
    };
  }, [activeMode, deleteSelection, executeAction, runEdit, selectTool, toast]);

  // ------------------------------------------------------------------ native menu
  const menuRef = useRef<(id: string) => void>(() => undefined);
  menuRef.current = (id: string): void => {
    if (pendingLeaveRef.current || leaveBusyRef.current) return;
    if (quickInsertOpenRef.current && !otherBlockingModalOpenRef.current) {
      if (id === "view.mode_draw") {
        setQuickInsertTab("name");
        return;
      }
      if (id === "view.mode_spectra") {
        setQuickInsertTab("templates");
        return;
      }
    }
    if (anyBlockingModalOpenRef.current) {
      if (
        (id === "edit.undo" ||
          id === "edit.redo" ||
          id === "edit.paste" ||
          id === "edit.select_all") &&
        isEditableElement(document.activeElement)
      ) {
        const cmd =
          id === "edit.undo"
            ? "undo"
            : id === "edit.redo"
              ? "redo"
              : id === "edit.paste"
                ? "paste"
                : "selectAll";
        document.execCommand(cmd);
      }
      return;
    }
    switch (id) {
      case "view.mode_draw":
        setHomeOpen(false);
        setActiveMode("draw");
        break;
      case "view.mode_spectra":
        setHomeOpen(false);
        setActiveMode("spectra");
        break;
      case "view.mode_assign":
        setHomeOpen(false);
        setActiveMode("assign");
        break;
      case "view.print_preview":
        setPrintPreviewLock((v) => !v);
        break;
      case "view.toggle_theme":
        handleToggleTheme(false);
        break;
      case "view.zoom_in":
        drawRef.current?.zoomIn();
        break;
      case "view.zoom_out":
        drawRef.current?.zoomOut();
        break;
      case "view.zoom_fit":
        drawRef.current?.fitCamera();
        break;
      case "view.zoom_100":
        drawRef.current?.zoom100();
        break;
      case "view.zoom_selection":
        drawRef.current?.fitSelection();
        break;
      case "help.guide_book":
        setGuideOpen(true);
        break;
      case "file.export_options":
        setExportOpen(true);
        break;
      case "edit.undo":
        if (isEditableElement(document.activeElement)) {
          document.execCommand("undo");
        } else {
          void executeAction("history.undo");
        }
        break;
      case "edit.redo":
        if (isEditableElement(document.activeElement)) {
          document.execCommand("redo");
        } else {
          void executeAction("history.redo");
        }
        break;
      case "edit.paste":
        if (isEditableElement(document.activeElement)) {
          document.execCommand("paste");
        } else {
          void executeAction("clipboard.smart_paste");
        }
        break;
      case "edit.select_all":
        if (isEditableElement(document.activeElement)) {
          document.execCommand("selectAll");
        } else {
          void executeAction("draw.select_all");
        }
        break;
      case "edit.copy_universal":
        void executeAction("clipboard.copy_vector");
        break;
      case "edit.copy_office":
        void handleCopyProfile("ms_office_svg_first");
        break;
      case "edit.copy_smiles":
        void handleCopyProfile("canonical_smiles");
        break;
      case "edit.copy_inchikey":
        void handleCopyProfile("inchikey_text");
        break;
      case "file.new":
        setHomeOpen(false);
        void handleNewEmptyStudy();
        break;
      case "file.new_compound":
        handleNewCompound();
        break;
      case "file.save":
        void handleSave(false);
        break;
      case "file.save_as":
        void handleSave(true);
        break;
      case "file.open":
        setHomeOpen(false);
        void handleOpen();
        break;
      case "file.export_pdf":
        void handleExport("pdf");
        break;
      case "file.export_svg":
        void handleExport("svg");
        break;
      case "file.export_png":
        void handleExport("png");
        break;
      case "file.import_bruker":
        setHomeOpen(false);
        void handlePickBruker(true);
        break;
      case "file.import_bruker_file":
        setHomeOpen(false);
        void handlePickBruker(false);
        break;
      default:
        break;
    }
  };

  useEffect(() => {
    if (!hasNativeBondSmithPlugin()) return;
    let disposed = false;
    let unlisten: (() => void) | null = null;
    void listen<string>("bondsmith://menu-action", (event) => menuRef.current(event.payload)).then((fn) => {
      if (disposed) fn();
      else unlisten = fn;
    });
    return () => {
      disposed = true;
      unlisten?.();
    };
  }, []);

  const liveEventRef = useRef<
    (kind: "updates" | "ai" | "scene", payload?: { readonly source?: string } | null) => void
  >(() => undefined);
  liveEventRef.current = (kind, payload): void => {
    if (kind === "updates") {
      openUpdates();
    } else if (kind === "ai") {
      if (homeOpen) {
        setHomeOpen(false);
        setLookupOpen(false);
        setAiOpen(false);
        setAiEverOpened(true);
        setActiveMode("ai");
      } else if (activeModeRef.current === "ai") {
        setActiveMode("draw");
      } else {
        setAiOpen((v) => !v);
      }
    } else {
      if (payload?.source === "ai_assistant") {
        // Keep AI Copilot tab mounted mid-turn; silently refresh the backing scene.
        drawRef.current?.clearSelection();
        void syncAfterChange();
        return;
      }
      setActiveMode("draw");
      drawRef.current?.clearSelection();
      void syncAfterChange().then(() => {
        window.requestAnimationFrame(() => drawRef.current?.fitCamera());
        toast("info", "Canvas updated by MCP client · Undo with ⌘Z");
      });
    }
  };

  useEffect(() => {
    if (!hasNativeBondSmithPlugin()) return;
    let disposed = false;
    const unlisteners: Array<() => void> = [];
    const subscribe = (event: string, kind: "updates" | "ai" | "scene"): void => {
      void listen<{ readonly source?: string } | null>(event, (ev) =>
        liveEventRef.current(kind, ev.payload),
      )
        .then((fn) => {
          if (disposed) fn();
          else unlisteners.push(fn);
        })
        .catch(() => undefined);
    };
    subscribe("bondsmith://menu-check-updates", "updates");
    subscribe("bondsmith://menu-toggle-ai", "ai");
    subscribe("bondsmith://scene-updated", "scene");
    return () => {
      disposed = true;
      unlisteners.forEach((fn) => fn());
    };
  }, []);

  // ------------------------------------------------------------------ Smart Finder drag-and-drop & OS open-files
  const dropRef = useRef<(paths: readonly string[]) => void>(() => undefined);
  dropRef.current = (paths: readonly string[]): void => {
    if (paths.length === 0) return;
    setHomeOpen(false);
    if (leaveBusyRef.current) {
      toast("info", "Finish saving before opening another file.");
      return;
    }
    const studyPaths = paths.filter((p) => STUDY_EXTENSIONS.test(p));
    if (studyPaths.length > 0) {
      void (async () => {
        for (const path of studyPaths) await requestOpen({ kind: "open_path", path });
      })();
      return;
    }

    const mzmlPath = paths.find((p) => /\.mzml$/i.test(p));
    if (mzmlPath) {
      void handleLoadMzmlPath(mzmlPath);
      return;
    }

    const structurePaths = paths.filter((p) => STRUCTURE_IMPORT_EXTENSIONS.test(p));
    if (structurePaths.length > 0) {
      void (async () => {
        setActiveMode("draw");
        for (const sp of structurePaths) {
          try {
            const receipt = await drawImportFile(sp, false);
            await afterEdit(receipt);
            drawRef.current?.fitCamera();
            toast("ok", `Imported ${sp.split("/").pop() ?? sp}`);
          } catch (err) {
            toast("error", `Import failed: ${errorText(err)}`);
          }
        }
      })();
      return;
    }

    const supportedNmrPaths = paths.filter((p) => !UNSUPPORTED_DROP_EXTENSIONS.test(p));
    if (supportedNmrPaths.length === 0) {
      const sampleName = fileNameOf(paths[0]!);
      toast(
        "info",
        `Unsupported file "${sampleName}". Drop .chemz/.chem studies, .mol/.sdf/.cdx/.cdxml/.svg/.pdf/.png structures, or Bruker/JCAMP-DX/Varian/CSV NMR data.`,
      );
      return;
    }

    toast("info", "Scanning NMR data…");
    void (async () => {
      if (supportedNmrPaths.length === 1) {
        await handleScanAndOpenNmrPath(supportedNmrPaths[0]!);
        return;
      }
      for (const p of supportedNmrPaths) {
        await handleScanAndOpenNmrPath(p);
      }
    })();
  };

  // Consume pending OS-launched open-file paths & listen for future Finder double-clicks (desktop)
  useEffect(() => {
    if (!hasNativeBondSmithPlugin() || mobileHost) return;
    let disposed = false;
    let unlisten: (() => void) | null = null;
    // The queue holds every file the system asked for; the event only says to look, so none opens twice.
    const openQueued = async (): Promise<void> => {
      await startedRef.current;
      if (disposed) return;
      const paths = await appConsumePendingOpenPaths();
      if (paths.length > 0) dropRef.current(paths);
    };
    void openQueued();
    void listen("bondsmith://open-files", () => void openQueued())
      .then((fn) => {
        if (disposed) fn();
        else unlisten = fn;
      })
      .catch(() => undefined);
    return () => {
      disposed = true;
      unlisten?.();
    };
  }, [mobileHost]);

  useEffect(() => {
    if (!hasNativeBondSmithPlugin() || mobileHost) return;
    let disposed = false;
    let unlisten: (() => void) | null = null;
    void getCurrentWebview()
      .onDragDropEvent((event) => {
        const p = event.payload;
        if (p.type === "enter" || p.type === "over") {
          setDropActive(true);
        } else if (p.type === "leave") {
          setDropActive(false);
        } else if (p.type === "drop") {
          setDropActive(false);
          dropRef.current(p.paths);
        }
      })
      .then((fn) => {
        if (disposed) fn();
        else unlisten = fn;
      })
      .catch(() => undefined);
    return () => {
      disposed = true;
      unlisten?.();
    };
  }, [mobileHost]);

  // Files dropped on the page in a browser (the native apps get paths from the window above).
  useEffect(() => {
    if (hasNativeBondSmithPlugin() || !isTauriRuntime()) return;
    const hasFiles = (e: DragEvent): boolean => e.dataTransfer?.types.includes("Files") ?? false;
    const onOver = (e: DragEvent): void => {
      if (!hasFiles(e)) return;
      e.preventDefault(); // without this the browser opens the file and leaves the app
      setDropActive(true);
    };
    const onLeave = (e: DragEvent): void => {
      if (e.relatedTarget === null) setDropActive(false);
    };
    const onDrop = (e: DragEvent): void => {
      if (!hasFiles(e)) return;
      e.preventDefault();
      setDropActive(false);
      registerDroppedFiles([...(e.dataTransfer?.files ?? [])])
        .then((paths) => dropRef.current(paths))
        .catch((err: unknown) => toast("error", errorText(err)));
    };
    window.addEventListener("dragover", onOver);
    window.addEventListener("dragleave", onLeave);
    window.addEventListener("drop", onDrop);
    return () => {
      window.removeEventListener("dragover", onOver);
      window.removeEventListener("dragleave", onLeave);
      window.removeEventListener("drop", onDrop);
    };
  }, [toast]);

  // ------------------------------------------------------------------ OSI Mobile Host lifecycle events
  const handleConsumeHandoff = useCallback(
    async (handoffId: string) => {
      try {
        const { payload, bytesBase64 } = await osiPlatform.consumeHandoff(handoffId);
        let importPath = payload.filePath;
        if (!importPath && bytesBase64) {
          const fallbackExt =
            payload.mimeType === "chemical/x-cdxml"
              ? "cdxml"
              : payload.mimeType === "chemical/x-mdl-molfile"
                ? "mol"
                : payload.mimeType === "application/vnd.bondsmith.scene+json"
                  ? "json"
                  : "svg";
          const safeName = payload.fileName || `handoff-${handoffId}.${fallbackExt}`;
          const written = await osiPlatform.vaultWriteBytes("bondsmith", safeName, bytesBase64);
          importPath = written.path;
        }
        if (!importPath) {
          toast("error", "Incoming handoff did not contain a readable file payload");
          return;
        }
        if (STUDY_EXTENSIONS.test(importPath)) {
          await openStudyFromPath(importPath);
        } else if (
          STRUCTURE_IMPORT_EXTENSIONS.test(importPath) ||
          payload.mimeType === "application/vnd.bondsmith.scene+json" ||
          payload.mimeType === "chemical/x-mdl-molfile" ||
          payload.mimeType === "chemical/x-cdxml" ||
          payload.mimeType === "image/svg+xml"
        ) {
          setActiveMode("draw");
          const receipt = await drawImportFile(importPath, false);
          await afterEdit(receipt);
          drawRef.current?.fitCamera();
          toast("ok", `Imported ${payload.label || fileNameOf(importPath)} from ${payload.fromStudio}`);
        } else {
          dropRef.current([importPath]);
        }
        void osiPlatform.triggerHaptic("success");
      } catch (err) {
        toast("error", `Handoff import failed: ${errorText(err)}`);
      }
    },
    [afterEdit, openStudyFromPath, toast],
  );

  const handleOsiMemoryWarning = useCallback(() => {
    setOverlayTraces([]);
    setStackMode("single");
    setPrimaryVisible(true);
    setConformer3d(null);
    setConformerEnsemble(null);
    conformerEnsembleSmilesRef.current = null;
    setActiveConformerIndex(0);
    setNmr2Frame(null);
    setDeconvOverlay(undefined);
    setCorrelationArcs([]);
    setQuickInsertResults([]);
    setPredictedShifts([]);
    setAutoAssignSuggestions([]);
    setHighlightedPredictedAtomId(null);
    toast("info", "Cleared cached overlays to free memory");
  }, [toast]);

  const handlePencilDoubleTap = useCallback(() => {
    if (activeModeRef.current === "draw") {
      if (activeToolRef.current === "eraser") {
        const restore = prevPencilToolRef.current === "eraser" ? "bond" : prevPencilToolRef.current;
        setActiveTool(restore);
        void osiPlatform.triggerHaptic("selection");
        toast("info", `Apple Pencil: switched to ${restore}`);
      } else {
        setActiveTool("eraser");
        void osiPlatform.triggerHaptic("selection");
        toast("info", "Apple Pencil: Eraser active");
      }
      return;
    }
    void osiPlatform.triggerHaptic("light");
    void executeAction("history.undo");
  }, [executeAction, toast]);

  const osiHandlersRef = useRef({
    onMemoryWarning: handleOsiMemoryWarning,
    onHandoff: handleConsumeHandoff,
    onPencilDoubleTap: handlePencilDoubleTap,
  });
  osiHandlersRef.current = {
    onMemoryWarning: handleOsiMemoryWarning,
    onHandoff: handleConsumeHandoff,
    onPencilDoubleTap: handlePencilDoubleTap,
  };

  useEffect(() => {
    if (!mobileHost) return;
    let disposed = false;
    const unlisteners: Array<() => void> = [];

    const bind = <T,>(eventName: string, fn: (payload: T) => void): void => {
      void listenOsiEvent<T>(eventName, (payload) => {
        if (!disposed) fn(payload);
      })
        .then((unsub) => {
          if (disposed) unsub();
          else unlisteners.push(unsub);
        })
        .catch(() => undefined);
    };

    bind("osi:memory-warning", () => osiHandlersRef.current.onMemoryWarning());
    bind<OsiOpenFileEvent | string>("osi:open-file", (payload) => {
      const filePath = typeof payload === "string" ? payload : payload?.path;
      if (filePath) dropRef.current([filePath]);
    });
    bind<OsiHandoffReceivedEvent>("osi:handoff-received", (payload) => {
      // The web host announces every handoff to every open studio, the sender included.
      if (payload?.toStudio && payload.toStudio !== "bondsmith") return;
      if (payload?.handoffId) {
        void osiHandlersRef.current.onHandoff(payload.handoffId);
      } else if (payload?.filePath) {
        dropRef.current([payload.filePath]);
      }
    });
    bind("osi:pencil-double-tap", () => osiHandlersRef.current.onPencilDoubleTap());

    const host = getOsiHost();
    if (host && !osiPendingConsumedRef.current) {
      osiPendingConsumedRef.current = true;
      if (host.pendingHandoffId) {
        void osiHandlersRef.current.onHandoff(host.pendingHandoffId);
      } else if (host.pendingOpenFile) {
        dropRef.current([host.pendingOpenFile]);
      }
    }

    return () => {
      disposed = true;
      unlisteners.forEach((fn) => fn());
    };
  }, [mobileHost]);

  const handleMobileToggleTools = useCallback(() => {
    if (isCompactMobile) {
      setMobileToolsOpen((prev) => {
        const next = !prev;
        if (next) setMobileInspectorOpen(false);
        return next;
      });
    } else {
      setShowStudyTree((v) => !v);
    }
  }, [isCompactMobile]);

  const handleMobileToggleInspector = useCallback(() => {
    if (isCompactMobile) {
      setMobileInspectorOpen((prev) => {
        const next = !prev;
        if (next) setMobileToolsOpen(false);
        return next;
      });
    } else {
      setShowInspector((v) => !v);
    }
  }, [isCompactMobile]);

  const handleMobileShareFormat = useCallback(
    (format: MobileShareFormat) => {
      if (format === "chemz") {
        void handleSave(true);
      } else if (activeModeRef.current === "spectra") {
        void handleExportSpectraFigure({
          format,
          path: null,
          transparentBg: true,
        });
      } else {
        void handleExport(format);
      }
    },
    [handleExport, handleExportSpectraFigure, handleSave],
  );

  const leavesApp = pendingLeave?.kind === "close" || pendingLeave?.kind === "hub" || pendingLeave?.kind === "figsmith";
  const activeCompound = study?.compounds.find((c) => c.active);
  const studyName = study?.document_name ?? "Untitled Study.chemz";
  const canvasEmpty =
    atomCount === 0 &&
    (sceneJson
      ? (sceneJson.arrows?.length ?? 0) === 0 &&
        (sceneJson.text_boxes?.length ?? 0) === 0 &&
        (sceneJson.shapes?.length ?? 0) === 0 &&
        (sceneJson.stamps?.length ?? 0) === 0
      : true);

  const handleOpenSmilesInsert = useCallback(() => {
    setShowInspector(true);
    window.setTimeout(() => smilesInputRef.current?.focus(), 40);
  }, []);

  const handleUpdateSpectra = useCallback((patch: Partial<SpectraState>) => {
    if (
      (patch.ph0Deg !== undefined ||
        patch.ph1Deg !== undefined ||
        patch.activeHud === "phase" ||
        patch.activeHud === "baseline") &&
      topspinLocked()
    ) {
      return;
    }
    if (
      patch.boxZoomActive === true ||
      patch.integrateActive === true ||
      patch.manualRefActive === true ||
      (patch.activeHud !== undefined && patch.activeHud !== "none")
    ) {
      setManualPeakMode(false);
      setPivotPickMode(false);
    }
    setSpectra((prev) => ({ ...withPivot(prev, patch.pivotPpm), ...patch }));
  }, [topspinLocked]);

  const handleLoadBrukerFolder = useCallback(
    (p: string) => {
      if (is2DViewRef.current || /(?:hsqc|hmbc|cosy|noesy|roesy|tocsy|dosy|2rr|\.ft2$)/i.test(p)) {
        void handleLoad2DSpectrum(p);
        return;
      }
      setIs2DView(false);
      void (devFixturesRef.current.some((f) => f.path === p) ? handleLoadFixture(p) : handleImportPath(p));
    },
    [handleImportPath, handleLoad2DSpectrum, handleLoadFixture],
  );

  const handlePickBrukerFolder = useCallback(() => {
    void handleOpenUnifiedNmrFolder();
  }, [handleOpenUnifiedNmrFolder]);

  const handlePickBrukerFile = useCallback(() => {
    void handleOpenUnifiedNmrFiles();
  }, [handleOpenUnifiedNmrFiles]);

  const handleAutoPickMultiplets = useCallback(() => {
    void handleAnalyzeMultiplets();
  }, [handleAnalyzeMultiplets]);

  const handleAnalyzeMultipletsClick = useCallback(
    (expectedTotalH?: number | null) => {
      void handleAnalyzeMultiplets(expectedTotalH);
    },
    [handleAnalyzeMultiplets],
  );

  const handleToggleBaselineClick = useCallback(
    (enabled: boolean) => {
      void handleToggleBaseline(enabled);
    },
    [handleToggleBaseline],
  );

  const handleAutoPhaseClick = useCallback(() => {
    void handleAutoPhase();
  }, [handleAutoPhase]);

  const handleSolventLockRefClick = useCallback(() => {
    void handleSolventLockRef();
  }, [handleSolventLockRef]);

  const handleDeleteMultipletClick = useCallback(
    (id: string) => {
      void handleDeleteMultiplet(id);
    },
    [handleDeleteMultiplet],
  );

  const handleCalibrateIntegralClick = useCallback(
    (id: string, refH: number) => {
      void handleCalibrateIntegral(id, refH);
    },
    [handleCalibrateIntegral],
  );

  const handleCopyExperimentalClick = useCallback(
    (style: ExperimentalStyle) => {
      void handleCopyExperimental(style);
    },
    [handleCopyExperimental],
  );

  const handleExportSpectraFigureClick = useCallback(
    (req: SpectraExportFigureRequest) => {
      if (is2DViewRef.current) {
        void handleExport2DFigure(req.format === "pdf" ? "pdf" : "svg");
        return;
      }
      void handleExportSpectraFigure(req);
    },
    [handleExport2DFigure, handleExportSpectraFigure],
  );

  const handleSelectExperimentClick = useCallback(
    (exp: BrukerExperiment) => {
      void handleSelectExperiment(exp);
    },
    [handleSelectExperiment],
  );

  const isDedicatedToolMode = activeMode === "lookup" || activeMode === "ai";
  const effectiveShowStudyTree =
    !isDedicatedToolMode && !spectraOnlyMode && (isCompactMobile ? mobileToolsOpen : showStudyTree);
  const effectiveShowToolRailInline = activeMode === "draw" && !isPhoneMobile;
  const effectiveShowToolRailInDrawer = activeMode === "draw" && isPhoneMobile && mobileToolsOpen;
  const effectiveShowInspector = !isDedicatedToolMode && (isCompactMobile ? mobileInspectorOpen : showInspector);
  const mobileScrimVisible = isCompactMobile && (mobileToolsOpen || mobileInspectorOpen);

  const handleOpenSmilesOnDraw = useCallback(
    (smiles: string, label?: string) => {
      setHomeOpen(false);
      setLookupOpen(false);
      setActiveMode("draw");
      void handleSubmitSmiles(smiles, false);
      if (label) {
        setStatusMessage(`Inserted ${label} onto Draw canvas`);
      }
    },
    [handleSubmitSmiles, setActiveMode, setStatusMessage],
  );

  const clampedLayout = useMemo(
    () => clampPaneWidths(paneLayout, viewportWidth),
    [clampPaneWidths, paneLayout, viewportWidth],
  );
  const shellLayoutStyle = !isCompactMobile
    ? ({
        "--tree-w": `${clampedLayout.treeWidth}px`,
        "--inspector-w": `${clampedLayout.inspectorWidth}px`,
      } as React.CSSProperties)
    : undefined;

  return (
    <div
      className={`app-shell${mobileHost ? " is-osi-mobile" : ""}${isCompactMobile ? " is-osi-compact" : ""}${isPhoneMobile ? " is-osi-phone" : ""}`}
      style={shellLayoutStyle}
    >
      {mobileHost ? (
        <MobileHostBar
          activeMode={activeMode}
          dirty={dirty}
          toolsOpen={isCompactMobile ? mobileToolsOpen : showStudyTree}
          inspectorOpen={isCompactMobile ? mobileInspectorOpen : showInspector}
          onChangeMode={(m) => {
            setHomeOpen(false);
            showSpectrumOfFileRef.current(activeModeRef.current, m);
            setActiveMode(m);
            if (isCompactMobile) {
              setMobileToolsOpen(false);
              setMobileInspectorOpen(false);
            }
          }}
          onToggleTools={handleMobileToggleTools}
          onToggleInspector={handleMobileToggleInspector}
          onSendToFigsmith={() => void handleOpenInFigsmith()}
          onShareFormat={handleMobileShareFormat}
          onOpenExportOptions={() => setExportOpen(true)}
          onOpenStudy={() => void handleOpen()}
          onReturnToHub={hasNativeBondSmithPlugin() ? undefined : () => void requestOpen({ kind: "hub" })}
        />
      ) : (
        <TitleBar
          studyName={studyName}
          compoundLabel={activeCompound?.label ?? properties.label}
          dirty={dirty}
          activeMode={activeMode}
          activeStyleId={activeStyleId}
          printPreviewLock={printPreviewLock}
          showStudyTree={showStudyTree}
          showInspector={showInspector}
          theme={theme}
          themePreference={themePreference}
          onChangeMode={handleChangeModeFromBar}
          onChangeStyle={(id) => void handleChangeStyle(id)}
          onTogglePrintPreview={() => setPrintPreviewLock((v) => !v)}
          onToggleStudyTree={() => setShowStudyTree((v) => !v)}
          onToggleInspector={() => setShowInspector((v) => !v)}
          onOpenCommandPalette={() => setPaletteOpen(true)}
          onOpenExportOptions={() => setExportOpen(true)}
          onCopyProfile={(p) => void handleCopyProfile(p)}
          onOpenInFigsmith={() => void handleOpenInFigsmith()}
          onOpenGuideBook={() => setGuideOpen(true)}
          onToggleTheme={handleToggleTheme}
          capabilities={capabilities}
          updateVersion={updateInfo?.update_available === true ? updateInfo.latest_version : null}
          onOpenUpdate={openUpdates}
          onOpenQuickInsert={() => setQuickInsertOpen(true)}
          onOpenExamples={() => setExamplesOpen(true)}
          onOpenConformer3D={handleOpenConformer3D}
          onOpenLookup={() => {
            if (lookupOpen) {
              setLookupOpen(false);
            } else {
              openLookupWithMode(activeMode === "spectra" ? "compound" : "reactions");
            }
          }}
          lookupOpen={lookupOpen}
          onOpenHome={() => setHomeOpen((v) => !v)}
          homeOpen={homeOpen}
          canvasEmpty={canvasEmpty}
          includeRaw2d={includeRaw2d}
          onToggleIncludeRaw2d={handleToggleIncludeRaw2d}
          onSaveStudy={(saveAs) => void handleSave(saveAs)}
          onSaveActiveCompound={() => void handleSaveActiveCompound()}
          onOpenStudy={() => void handleOpen()}
          onNewEmptyStudy={() => void handleNewEmptyStudy()}
        />
      )}

      <CopyLookBar />

      {autosaveRecovery?.has_recovery === true && (
        <div className="recovery-banner" role="status" aria-live="polite">
          <div className="recovery-banner-main">
            <span className="recovery-banner-dot" aria-hidden="true" />
            <span className="recovery-banner-text">
              <strong>Unsaved session recovered</strong>
              {autosaveRecovery.document_name ? ` (${autosaveRecovery.document_name})` : ""}
            </span>
            <span className="recovery-banner-meta">
              {autosaveRecovery.compound_count > 0
                ? `${autosaveRecovery.compound_count} compound${autosaveRecovery.compound_count === 1 ? "" : "s"}`
                : "Autosave snapshot"}
              {autosaveRecovery.saved_at_iso
                ? ` · ${autosaveRecovery.saved_at_iso.slice(0, 19).replace("T", " ")}`
                : ""}
            </span>
          </div>
          <div className="recovery-banner-actions">
            <button
              type="button"
              className="recovery-btn-restore"
              disabled={recoveryBusy}
              onClick={() => void handleRestoreAutosave()}
            >
              {recoveryBusy ? "Restoring..." : "Restore"}
            </button>
            <button
              type="button"
              className="recovery-btn-discard"
              disabled={recoveryBusy}
              onClick={() => void handleDiscardAutosave()}
            >
              Discard
            </button>
          </div>
        </div>
      )}

      <main className="workspace-body">
        {homeOpen && (
          <Suspense fallback={null}>
            <HomeView
              appVersion={appVersion}
              studyName={studyName}
              compoundLabel={activeCompound?.label ?? properties.label}
              dirty={dirty}
              canvasEmpty={canvasEmpty}
              rdkitAvailable={capabilities.rdkit}
              capabilities={capabilities}
              showHomeOnStartup={showHomeOnStartup}
              blockingModalOpen={anyBlockingModalOpen}
              exampleLoadingId={exampleLoadingId}
              onToggleShowHomeOnStartup={handleToggleShowHomeOnStartup}
              onResumeWorkspace={() => setHomeOpen(false)}
              onStartDrawNew={() => {
                setHomeOpen(false);
                setActiveMode("draw");
              }}
              onOpenStudyOrStructure={() => {
                setHomeOpen(false);
                handleOpen();
              }}
              onOpenQuickInsert={() => {
                setHomeOpen(false);
                setActiveMode("draw");
                setQuickInsertOpen(true);
              }}
              onStartSpectraMode={() => {
                setHomeOpen(false);
                setActiveMode("spectra");
              }}
              onStartSpectraOnly={() => handleToggleSpectraOnlyMode(true)}
              onOpenSpectrumDialog={() => {
                setHomeOpen(false);
                setActiveMode("spectra");
                void handleOpenMultiVendorSpectrum();
              }}
              onOpenBatchNmr={() => {
                setHomeOpen(false);
                setActiveMode("spectra");
                setBatchNmrOpen(true);
              }}
              onOpenKineticsSeries={() => {
                setHomeOpen(false);
                setActiveMode("spectra");
                void refreshStudy1DTraces();
                setKineticsModalOpen(true);
              }}
              onOpenMzml={() => {
                setHomeOpen(false);
                setActiveMode("spectra");
                void handleOpenMzmlPicker();
              }}
              onOpenLookupReactions={() => {
                setHomeOpen(false);
                openLookupWithMode("reactions");
              }}
              onOpenLookupCompound={() => {
                setHomeOpen(false);
                openLookupWithMode("compound");
              }}
              onStartAssignMode={() => {
                setHomeOpen(false);
                setActiveMode("assign");
              }}
              onOpenCaseReferee={() => {
                setHomeOpen(false);
                setActiveMode("assign");
                void handleOpenCaseReferee();
              }}
              onOpenSupportingInfo={() => {
                setHomeOpen(false);
                handleOpenSiModalFromExport();
              }}
              onOpenAiCopilot={() => {
                setHomeOpen(false);
                setLookupOpen(false);
                setAiOpen(false);
                setAiEverOpened(true);
                setActiveMode("ai");
              }}
              onOpenGuideBook={() => setGuideOpen(true)}
              onOpenExamplesModal={() => {
                setHomeOpen(false);
                setExamplesOpen(true);
              }}
              onOpenExample={(id) => {
                setHomeOpen(false);
                void requestOpen({ kind: "open_example", id });
              }}
              onLoadSampleStudy={() => void handleLoadSampleStudyAspirin()}
            />
          </Suspense>
        )}
        {mobileScrimVisible && (
          <div
            className="osi-drawer-scrim"
            aria-hidden="true"
            onClick={() => {
              setMobileToolsOpen(false);
              setMobileInspectorOpen(false);
            }}
          />
        )}

        {effectiveShowStudyTree && (
          <div className={isCompactMobile ? "osi-mobile-drawer osi-drawer-left" : "osi-panel-pass"}>
            {isCompactMobile && (
              <div className="osi-drawer-header">
                <strong>Study &amp; Tools</strong>
                <button
                  type="button"
                  className="osi-drawer-close osi-touch-target"
                  aria-label="Close Study and Tools drawer"
                  onClick={() => setMobileToolsOpen(false)}
                >
                  ×
                </button>
              </div>
            )}
            <div className={isCompactMobile ? "osi-drawer-body" : "osi-panel-pass"}>
              {effectiveShowToolRailInDrawer && (
                <DrawToolRail
                  activeTool={activeTool}
                  bondPreset={bondPreset}
                  ringKind={ringKind}
                  activeExtendedTool={activeExtendedTool}
                  onSelectTool={(sel) => {
                    selectTool(sel);
                    setMobileToolsOpen(false);
                  }}
                  onSelectExtendedTool={(t) => {
                    handleSelectExtendedTool(t);
                    setMobileToolsOpen(false);
                  }}
                  onSelectWavyBond={() => {
                    handleSelectExtendedTool("wavy");
                    setMobileToolsOpen(false);
                  }}
                  onSelectDativeBond={() => {
                    handleSelectExtendedTool("dative");
                    setMobileToolsOpen(false);
                  }}
                  onSelectFrontUndercut={() => {
                    handleSelectExtendedTool("front_undercut");
                    setMobileToolsOpen(false);
                  }}
                  onSelectPolymerBracket={() => {
                    handleSelectExtendedTool("polymer_bracket");
                    setMobileToolsOpen(false);
                  }}
                  onSelectChair={() => {
                    handleSelectChair();
                    setMobileToolsOpen(false);
                  }}
                  onFlipChair={() => {
                    handleFlipChair();
                    setMobileToolsOpen(false);
                  }}
                  onExpandSuperatom={() => {
                    handleExpandSuperatom();
                    setMobileToolsOpen(false);
                  }}
                  onAutoAbbreviate={() => {
                    handleAutoAbbreviate();
                    setMobileToolsOpen(false);
                  }}
                  capabilities={capabilities}
                  onRunCleanup={() => {
                    void executeAction("structure.cleanup_2d");
                    setMobileToolsOpen(false);
                  }}
                  onOpenTlcModal={() => {
                    setTlcOpen(true);
                    setMobileToolsOpen(false);
                  }}
                  onOpenHelmModal={() => {
                    setHelmOpen(true);
                    setMobileToolsOpen(false);
                  }}
                  onCheckMechanism={() => {
                    void handleCheckMechanism();
                    setMobileToolsOpen(false);
                  }}
                  mechanismCheckActive={mechanismCheckBusy}
                  showCipLabels={showCipLabels}
                  onToggleCipLabels={() => void handleToggleCipLabels()}
                  showAtomNumbers={showAtomNumbers}
                  onToggleAtomNumbers={() => void handleToggleAtomNumbers()}
                />
              )}
              <StudyTree
                folded={activeFileFolded}
                studyName={studyName}
                compounds={study?.compounds ?? []}
                samples={SAMPLE_STRUCTURES}
                onNewFile={() => {
                  void handleNewEmptyStudy();
                  if (isCompactMobile) setMobileToolsOpen(false);
                }}
                onNewCompound={() => {
                  handleNewCompound();
                  if (isCompactMobile) setMobileToolsOpen(false);
                }}
                onSelectCompound={(id) => {
                  handleSelectCompound(id);
                  if (isCompactMobile) setMobileToolsOpen(false);
                }}
                onRenameCompound={handleRenameCompound}
                onDuplicateCompound={handleDuplicateCompound}
                onDeleteCompound={handleDeleteCompound}
                onSaveCompound={(cid) => void handleSaveActiveCompound(cid)}
                onInsertSample={(s) => {
                  void handleInsertSample(s);
                  if (isCompactMobile) setMobileToolsOpen(false);
                }}
                onInsertScheme={(id) => {
                  void handleInsertScheme(id);
                  if (isCompactMobile) setMobileToolsOpen(false);
                }}
                spectraByCompound={spectraByCompound}
                activeSpectrumId={activeSpectrumId}
                onSelectSpectrum={(cid, sid) => {
                  void handleSelectSpectrum(cid, sid);
                  if (isCompactMobile) setMobileToolsOpen(false);
                }}
                onReorder={(orderedIds) => void handleReorderCompounds(orderedIds)}
                onMoveSpectrum={(move) => void handleMoveSpectrum(move)}
              onRemoveSpectrum={(cid, sid) => void handleRemoveSpectrum(cid, sid)}
              {...studyFileNodes}
              />
            </div>
          </div>
        )}

        {!isCompactMobile && effectiveShowStudyTree && (
          <ResizeHandle
            label="Resize Study sidebar"
            direction={1}
            value={paneLayout.treeWidth}
            min={160}
            max={460}
            defaultValue={DEFAULT_PANE_LAYOUT.treeWidth}
            onChange={(treeWidth) => updatePaneLayout({ treeWidth })}
          />
        )}

        {activeMode === "spectra" && spectraOnlyMode && (
          <Suspense fallback={<p className="panel-hint" style={{ padding: 16 }}>Loading…</p>}>
            <SpectraNavigator
              folded={activeFileFolded}
              compounds={study?.compounds ?? []}
              spectraByCompound={spectraByCompound}
              activeSpectrumId={activeSpectrumId}
              collapsed={spectraNavCollapsed}
              onToggleCollapsed={() => setSpectraNavCollapsed((v) => !v)}
              onNewCompound={handleNewSpectraTab}
              onNewFile={() => void handleNewEmptyStudy()}
              onSelectCompound={handleSelectCompound}
              onSelectSpectrum={(cid, sid) => void handleSelectSpectrum(cid, sid)}
              onSaveCompound={(cid) => void handleSaveActiveCompound(cid)}
              onRemoveSpectrum={(cid, sid) => void handleRemoveSpectrum(cid, sid)}
              {...studyFileNodes}
              onOpenNmrFolder={handlePickBrukerFolder}
              onOpenNmrFiles={() => void handleOpenUnifiedNmrFiles()}
            />
          </Suspense>
        )}

        {effectiveShowToolRailInline && (
          <DrawToolRail
            activeTool={activeTool}
            bondPreset={bondPreset}
            ringKind={ringKind}
            activeExtendedTool={activeExtendedTool}
            onSelectTool={selectTool}
            onSelectExtendedTool={handleSelectExtendedTool}
            onSelectWavyBond={() => handleSelectExtendedTool("wavy")}
            onSelectDativeBond={() => handleSelectExtendedTool("dative")}
            onSelectFrontUndercut={() => handleSelectExtendedTool("front_undercut")}
            onSelectPolymerBracket={() => handleSelectExtendedTool("polymer_bracket")}
            onSelectChair={handleSelectChair}
            onFlipChair={handleFlipChair}
            onExpandSuperatom={handleExpandSuperatom}
            onAutoAbbreviate={handleAutoAbbreviate}
            capabilities={capabilities}
            onRunCleanup={() => void executeAction("structure.cleanup_2d")}
            onOpenTlcModal={() => setTlcOpen(true)}
            onOpenHelmModal={() => setHelmOpen(true)}
            onCheckMechanism={() => void handleCheckMechanism()}
            mechanismCheckActive={mechanismCheckBusy}
            showCipLabels={showCipLabels}
            onToggleCipLabels={() => void handleToggleCipLabels()}
            showAtomNumbers={showAtomNumbers}
            onToggleAtomNumbers={() => void handleToggleAtomNumbers()}
          />
        )}

        <section className="viewport-column">
          {activeMode === "draw" && (
            <>
              <ToolOptionsBar
                activeTool={activeTool}
                bondPreset={bondPreset}
                ringKind={ringKind}
                arrowKind={arrowKind}
                shapeTool={shapeTool}
                stampKind={stampKind}
                onSelectTool={selectTool}
              />
              <DrawCanvas
                ref={drawRef}
                scene={scene}
                activeStyleId={activeStyleId}
                activeTool={activeTool}
                bondPreset={bondPreset}
                ringKind={ringKind}
                arrowKind={arrowKind}
                shapeTool={shapeTool}
                stampKind={stampKind}
                activeExtendedTool={activeExtendedTool}
                sceneJson={sceneJson}
                printPreviewLock={printPreviewLock}
                spacePanHeld={spacePanHeld}
                theme={theme}
                onEdit={runEdit}
                onAction={(action, targetId) => void executeAction(action, targetId, false)}
                onSelectionChange={setSelection}
                onHint={setStatusMessage}
                onSpacePanUsed={() => {
                  spacePanDraggedRef.current = true;
                }}
                onSmartPaste={(x, y) => void handleSmartPaste(x, y)}
                onOpenSmilesInsert={handleOpenSmilesInsert}
                onAlign={(mode) => void alignSelection(mode)}
                onDuplicate={() => void duplicateSelection()}
                onDeleteSelection={() => void deleteSelection()}
                onStyle={(patch) => void styleSelection(patch)}
                warnings={activeWarnings}
                showWarnings={showWarnings}
                focusedWarningId={focusedWarningId}
                predictedShiftLabels={predictedShiftLabels}
                showPredictedShiftBadges={showPredictedShifts}
                highlightedPredictedAtomId={highlightedPredictedAtomId}
                correlationArcs={correlationArcs}
                showCipLabels={showCipLabels}
                showAtomNumbers={showAtomNumbers}
                onCommitHoverAbbrev={handleCommitHoverAbbrev}
                onDrawAction={handleDrawAction}
                onFindReactionConditions={() => openLookupWithMode("reactions")}
                onCheckCompoundNovelty={() => openLookupWithMode("compound")}
              />
              {canvasEmpty && !homeOpen && (
                <div className="draw-empty-sample-cta" role="region" aria-label="Quick start structure">
                  <button
                    type="button"
                    className="secondary-btn"
                    onClick={() => void handleLoadSampleStudyAspirin()}
                  >
                    Load Sample Study (Aspirin)
                  </button>
                </div>
              )}
            </>
          )}

          {activeMode === "spectra" && (
            <>
              <div className="spectra-top-toolbar" role="toolbar" aria-label="Spectra workspace controls">
                <button
                  type="button"
                  className={`tool-option ${!is2DView ? "is-active" : ""}`}
                  aria-pressed={!is2DView}
                  onClick={() => setIs2DView(false)}
                >
                  1D NMR
                </button>
                <button
                  type="button"
                  className={`tool-option ${is2DView ? "is-active" : ""}`}
                  aria-pressed={is2DView}
                  onClick={() => {
                    if (spectrum2D) setIs2DView(true);
                    else void handleOpenUnifiedNmrFolder();
                  }}
                >
                  2D NMR{spectrum2D ? ` (${spectrum2D.experiment})` : ""}
                </button>
                <span className="tool-option-sep" aria-hidden="true" />
                <button
                  type="button"
                  className="tool-option"
                  onClick={handlePickBrukerFolder}
                  title="Auto-detect 1D & 2D NMR experiments from any folder"
                >
                  Open NMR Folder…
                </button>
                <button
                  type="button"
                  className="tool-option"
                  onClick={() => void handleOpenUnifiedNmrFiles()}
                  title="Auto-detect 1D & 2D NMR experiments from ZIP archives or spectrum files"
                >
                  Open NMR ZIP / File…
                </button>
                <span className="tool-option-sep" aria-hidden="true" />
                <button
                  type="button"
                  className={`tool-option ${spectraOnlyMode ? "is-active" : ""}`}
                  aria-pressed={spectraOnlyMode}
                  onClick={() => handleToggleSpectraOnlyMode()}
                  title="Spectra-Only mode with collapsible Spectra Navigator"
                >
                  Spectra-Only
                </button>
                <button
                  type="button"
                  className="tool-option"
                  onClick={() => {
                    void refreshStudy1DTraces();
                    setKineticsModalOpen(true);
                  }}
                  title="Stack 1D timepoint spectra and fit 1st-order reaction kinetics"
                >
                  Series &amp; Kinetics…
                </button>
                <button
                  type="button"
                  className="tool-option"
                  onClick={() => setBatchNmrOpen(true)}
                  title="Batch process and auto-match an NMR acquisition folder"
                >
                  Batch NMR...
                </button>
                {capabilities.mzml && (
                  <>
                    <span className="tool-option-sep" aria-hidden="true" />
                    <button
                      type="button"
                      className="tool-option"
                      data-testid="load-mzml-btn"
                      onClick={() => void handleOpenMzmlPicker()}
                      title="Open an LC-HRMS/MS .mzML run for adductomics screening, EIC extraction, and HRMS verification"
                    >
                      Load .mzML
                    </button>
                    <button
                      type="button"
                      className="tool-option"
                      data-testid="open-adductomics-btn"
                      onClick={() => setAdductomicsOpen(true)}
                      title="LC-HRMS/MS covalent adductomics builder and .mzML screener"
                    >
                      Adductomics
                    </button>
                  </>
                )}
                {capabilities.nativeFs && (
                  <button
                    type="button"
                    className="tool-option"
                    data-testid="open-dft-giao-btn"
                    onClick={() => setDftGiaoOpen(true)}
                    title="DFT-GIAO Boltzmann NMR input decks, output parser, and DP4+ stereochemical referee"
                  >
                    DFT-GIAO
                  </button>
                )}
                {capabilities.rdkit && (
                  <button
                    type="button"
                    className="tool-option"
                    data-testid="open-case-verify-btn"
                    onClick={() => setCaseVerifyOpen(true)}
                    title="25-Gate RDKit CASE structure verification and closed-loop repair"
                  >
                    25-Gate CASE
                  </button>
                )}
                {is2DView && (
                  <>
                    <button
                      type="button"
                      className={`tool-option ${show2DMarkers ? "is-active" : ""}`}
                      aria-pressed={show2DMarkers}
                      onClick={() => setShow2DMarkers((v) => !v)}
                      title="Show or hide 2D cross-peak markers (Shift+M)"
                    >
                      {show2DMarkers ? "Markers: ON (⇧M)" : "Markers: OFF (⇧M)"}
                    </button>
                    <button
                      type="button"
                      className="tool-option"
                      disabled={crossPeaks2D.length === 0}
                      onClick={() => void handleClearAll2DPeaks()}
                      title="Clear all 2D cross-peak markers"
                    >
                      Clear Markers
                    </button>
                    <button
                      type="button"
                      className="tool-option"
                      onClick={() => void handleJointAutoAssign2D()}
                      title="Run joint 1D + 2D correlation auto-assignment"
                    >
                      Joint 1D+2D Auto-Assign
                    </button>
                    <button
                      type="button"
                      className="tool-option"
                      onClick={() => void handleExport2DFigure("svg")}
                      title="Export active 2D NMR contour plot as vector SVG"
                    >
                      Export 2D SVG
                    </button>
                  </>
                )}
              </div>

              {pickedSignal && (
                <div className="signal-peaks-bar" role="status">
                  <span>
                    <strong>{pickedSignal.text || multipletDisplayLabel(pickedSignal)}</strong>
                    {` · ${(pickedSignal.lines_ppm ?? []).length} peak${(pickedSignal.lines_ppm ?? []).length === 1 ? "" : "s"}. Click the other peaks of this signal; a second click takes a peak out.`}
                    {suggestedPeaks.length > 0 &&
                      ` ${suggestedPeaks.length === 1 ? "A peak that fits" : `${suggestedPeaks.length} peaks that fit`} the same distance ${suggestedPeaks.length === 1 ? "is" : "are"} circled.`}
                  </span>
                  <button type="button" className="primary-btn" onClick={() => setPickingFor(null)}>
                    Done
                  </button>
                </div>
              )}
              <div className="spectra-canvas-slot">
              <Suspense fallback={<p className="panel-hint" style={{ padding: 16 }}>Loading…</p>}>
              {is2DView ? (
                <Spectra2DCanvas
                  contourStyle={contourStyle}
                  datasetId={spectrum2D?.id ?? "spec2d_preview"}
                  experiment={spectrum2D?.experiment ?? "HSQC"}
                  frame={nmr2Frame}
                  theme={theme}
                  printPreviewLock={printPreviewLock}
                  fullBounds={
                    spectrum2D
                      ? {
                          f2High: spectrum2D.f2_max_ppm,
                          f2Low: spectrum2D.f2_min_ppm,
                          f1High: spectrum2D.f1_max_ppm,
                          f1Low: spectrum2D.f1_min_ppm,
                        }
                      : undefined
                  }
                  baseLevel={spectrum2D?.base_level}
                  f2Axis={spectrum2D ? { nucleus: spectrum2D.f2_nucleus } : undefined}
                  f1Axis={spectrum2D ? { nucleus: spectrum2D.f1_nucleus } : undefined}
                  f2Projection={spectrum2D?.f2_projection ?? null}
                  f1Projection={spectrum2D?.f1_projection ?? null}
                  externalF2Track={externalF2Track}
                  externalF1Track={externalF1Track}
                  crossPeaks={crossPeaks2D}
                  showPeakMarkers={show2DMarkers}
                  onTogglePeakMarkers={() => setShow2DMarkers((v) => !v)}
                  onClearAllPeakMarkers={() => void handleClearAll2DPeaks()}
                  selectedPeakId={selectedCrossPeak2DId}
                  highlightedPeakIds={highlightedCrossPeak2DIds}
                  requestedView={requested2DView}
                  subtitle={
                    spectrum2D
                      ? [
                          spectrum2D.folder_name,
                          spectrum2D.title,
                          `${spectrum2D.f2_mhz.toFixed(0)} MHz`,
                          spectrum2D.solvent || "CDCl3",
                        ]
                          .filter(Boolean)
                          .join(" · ")
                      : undefined
                  }
                  onViewChange={handle2DViewChange}
                  onThresholdChange={handle2DThresholdChange}
                  onSelectCrossPeak={handleSelectCrossPeak2D}
                  onPickCrossPeak={(f2, f1, reach) => void handlePickManualCrossPeak2D(f2, f1, reach)}
                  onMoveCrossPeak={(id, f2, f1, reach) => void handleMoveCrossPeak2D(id, f2, f1, reach)}
                  onDeleteCrossPeak={handleDeleteCrossPeak2D}
                  onHoverCrossPeak={setHoveredCrossPeak2DId}
                />
              ) : (
                <SpectraCanvas
                  activeFileId={activeStudyFileId}
                  activeSpectrumId={activeSpectrumId}
                  renderFigureRef={renderFigureRef}
                  state={spectra}
                  multiplets={multiplets}
                  printPreviewLock={printPreviewLock}
                  theme={theme}
                  onUpdateState={handleUpdateSpectra}
                  onCommitPhase={(p0, p1) => void handleCommitPhase(p0, p1)}
                  onToggleBaseline={handleToggleBaselineClick}
                  onCommitLambda={(l) => void handleCommitLambda(l)}
                  onAutoPhase={handleAutoPhaseClick}
                  onSolventLockRef={handleSolventLockRefClick}
                  onManualReference={(delta, target) => void handleManualReference(delta, target)}
                  onAnalyzeMultiplets={handleAutoPickMultiplets}
                  onAddIntegralRegion={handleRegionDragged}
                  onCalibrateIntegral={handleCalibrateIntegralClick}
                  onFullSpectrum={handleFullSpectrum}
                  onPublicationRange={() => void handlePublicationRange()}
                  onPickBrukerFolder={handlePickBrukerFolder}
                  onPickBrukerFile={handlePickBrukerFile}
                  onPickBrukerFiles={() => void handleOpenUnifiedNmrFiles()}
                  onOpenMultiVendorFile={() => void handleOpenMultiVendorSpectrum()}
                  onLoadSampleStudy={() => void handleLoadSampleStudyAspirin()}
                  acqMeta={spectraAcqMeta}
                  onPreviewExperimental={() => setExpPreviewOpen(true)}
                  stackMode={stackMode}
                  primaryVisible={primaryVisible}
                  stackSpacingPct={stackSpacingPct}
                  overlayTraces={overlayTraces}
                  showPredictedShifts={showPredictedShifts}
                  predictedShifts={predictedShiftMarkers}
                  highlightedAtomId={highlightedPredictedAtomId}
                  onHoverPredictedAtom={setHighlightedPredictedAtomId}
                  onClickPredictedShift={(atomId, shiftPpm) => {
                    setHighlightedPredictedAtomId(atomId);
                    setStatusMessage(`Predicted δ ${shiftPpm.toFixed(2)} ppm (${atomId})`);
                  }}
                  pivotPickMode={pivotPickMode}
                  onPivotPpmChange={handlePivotPpmChange}
                  manualPeakMode={manualPeakMode}
                  onToggleManualPeakMode={(active) => {
                    setManualPeakMode(active);
                    if (active) {
                      setPivotPickMode(false);
                      setSpectra((p) => ({
                        ...p,
                        activeHud: "none",
                        boxZoomActive: false,
                        integrateActive: false,
                        manualRefActive: false,
                      }));
                      setStatusMessage("Manual peak mode: click to add, click again to remove · drag to pick above the line and clear below it · Shift+click deletes · Esc exits");
                    }
                  }}
                  manualPeaks={manualPeaks}
                  onAddManualPeak={(ppm) => void handleAddManualPeak(ppm)}
                  onDeletePeaksInRegion={(hi, lo, singleLines) =>
                    void handleDeletePeaksInRegion(hi, lo, singleLines)
                  }
                  onPickPeaksInRegion={(hi, lo, yThresh, marked) =>
                    void handlePickPeaksInRegion(hi, lo, yThresh, marked)
                  }
                  onDeleteManualPeak={(id) => void handleDeleteManualPeak(id)}
                  onDeleteAutoPeak={(id, linePpm) => void handleDeleteMultiplets([id], linePpm)}
                  onCalculateJ={(id) => {
                    // All its peaks: those found and those placed by hand, each of them once.
                    const m = multipletsRef.current.find((x) => x.id === id);
                    if (!m) return;
                    const same = 1 / Math.max(1, spectraRef.current.spectrometerMhz);
                    const ppms = [...(m.lines_ppm ?? [])];
                    for (const { ppm } of manualPeaksRef.current)
                      if (ppm >= m.ppm_low && ppm <= m.ppm_high && !ppms.some((p) => Math.abs(p - ppm) < same)) ppms.push(ppm);
                    void handleClassifyMultipletFromPeaks(id, ppms.sort((a, b) => b - a));
                  }}
                  onSetMultiplet={(id) => void handleEditMultiplet(id, { multiplicity: "m", j_hz: [] })}
                  onPickFor={handlePickFor}
                  pickingFor={pickingFor}
                  suggestedPeaks={suggestedPeaks}
                  onToggleSignalPeak={(ppm, reach) => void handleToggleSignalPeak(ppm, reach)}
                  onClassifyMultipletFromPeaks={(multipletId, peakPpms) =>
                    void handleClassifyMultipletFromPeaks(multipletId, peakPpms)
                  }
                  baselineKnotsPpm={
                    baselineMode === "spline_knots" && !baselineKnotsHidden ? baselineKnotsPpm : undefined
                  }
                  baselineSplineMode={baselineMode === "spline_knots" && !baselineKnotsHidden}
                  onBaselineKnotsChange={handleBaselineKnotsChange}
                  deconvOverlay={shownDeconvOverlay}
                  impurityMarkers={showImpurityBadges ? impurityMarkers : undefined}
                  onUpdateIntegralBounds={handleUpdateIntegralBounds}
                  onUpdateIntegralBias={handleUpdateIntegralBias}
                  integralBiases={integralBiases}
                  extraInsets={extraInsets}
                  onShowTopspin={(show) => void handleShowTopspin(show)}
                  onAddZoomInset={handleAddZoomInset}
                  onUpdateZoomInset={handleUpdateZoomInset}
                  onRemoveZoomInset={handleRemoveZoomInset}
                  chromatogramOverlay={chromatogramOverlay}
                  litNmrOverlay={litNmrOverlay}
                  onClearLitNmrOverlay={() => setLitNmrOverlay(null)}
                />
              )}
              </Suspense>
              </div>
              {!is2DView && activeEicPlot && (
                <EicChromatogramPanel
                  plot={activeEicPlot}
                  onOpenAdductomics={() => setAdductomicsOpen(true)}
                  onClose={() => setActiveEicPlot(null)}
                />
              )}
            </>
          )}

          {activeMode === "assign" && (
            is2DView ? (
              <div className="assign-workbench">
                <div className="spectra-top-toolbar" role="toolbar" aria-label="2D assignment controls">
                  <button
                    type="button"
                    className="tool-option"
                    onClick={() => setIs2DView(false)}
                  >
                    1D Assign
                  </button>
                  <button
                    type="button"
                    className="tool-option is-active"
                    aria-pressed={true}
                  >
                    2D Assign ({spectrum2D?.experiment ?? "HSQC"})
                  </button>
                  <button
                    type="button"
                    className="tool-option"
                    onClick={() => void handleLoad2DSpectrum()}
                  >
                    Load 2D NMR
                  </button>
                  <button
                    type="button"
                    className="tool-option"
                    onClick={() => void handlePick2DPeaks()}
                  >
                    Pick 2D Cross-Peaks
                  </button>
                  <button
                    type="button"
                    className="tool-option"
                    onClick={() => void handleJointAutoAssign2D()}
                  >
                    Joint 1D+2D Auto-Assign
                  </button>
                  {!desktopRestricted && (
                    <>
                      <span className="tool-option-sep" aria-hidden="true" />
                      <button
                        type="button"
                        className="tool-option"
                        data-testid="open-case-verify-btn"
                        onClick={() => setCaseVerifyOpen(true)}
                        title="25-Gate RDKit CASE structure verification and closed-loop repair"
                      >
                        25-Gate CASE
                      </button>
                      <button
                        type="button"
                        className="tool-option"
                        data-testid="open-dft-giao-btn"
                        onClick={() => setDftGiaoOpen(true)}
                        title="DFT-GIAO Boltzmann NMR input decks and DP4+ referee"
                      >
                        DFT-GIAO
                      </button>
                      <button
                        type="button"
                        className="tool-option"
                        data-testid="open-adductomics-btn"
                        onClick={() => setAdductomicsOpen(true)}
                        title="LC-HRMS/MS covalent adductomics builder and .mzML screener"
                      >
                        Adductomics
                      </button>
                    </>
                  )}
                  <span className="tool-options-hint">
                    {crossPeaks2D.length} cross-peaks · {correlationArcs.length} correlation arc
                    {correlationArcs.length === 1 ? "" : "s"}
                    {joint2DReport ? ` · score ${joint2DReport.overall_score.toFixed(1)}` : ""}
                  </span>
                </div>
                <div
                  ref={assign2DSplitRef}
                  className={`assign-split-panes${!isCompactMobile ? " has-resizer" : ""}`}
                  style={
                    !isCompactMobile
                      ? { gridTemplateColumns: `${paneLayout.assignSplitPct}% 6px minmax(0, 1fr)` }
                      : undefined
                  }
                >
                  <div className="assign-pane assign-pane-left">
                    <div className="assign-pane-label">
                      <span>Structure · 2D Correlation Arcs ({correlationArcs.length})</span>
                    </div>
                    <DrawCanvas
                      scene={scene}
                      activeStyleId={activeStyleId}
                      activeTool={activeTool}
                      bondPreset={bondPreset}
                      ringKind={ringKind}
                      arrowKind={arrowKind}
                      shapeTool={shapeTool}
                      stampKind={stampKind}
                      sceneJson={sceneJson}
                      printPreviewLock={printPreviewLock}
                      spacePanHeld={spacePanHeld}
                      theme={theme}
                      onEdit={runEdit}
                      onAction={(action, targetId) => void executeAction(action, targetId, false)}
                      onSelectionChange={setSelection}
                      onHint={setStatusMessage}
                      onCommitHoverAbbrev={handleCommitHoverAbbrev}
                      onDrawAction={handleDrawAction}
                      highlightedAtomIds={highlighted2DAtomIds}
                      predictedShiftLabels={predictedShiftLabels}
                      showPredictedShiftBadges={showPredictedShifts}
                      highlightedPredictedAtomId={highlightedPredictedAtomId}
                      correlationArcs={correlationArcs}
                      showCipLabels={showCipLabels}
                      showAtomNumbers={showAtomNumbers}
                    />
                  </div>
                  {!isCompactMobile && (
                    <ResizeHandle
                      label="Resize Structure and 2D NMR split"
                      direction={1}
                      value={paneLayout.assignSplitPct}
                      min={25}
                      max={75}
                      defaultValue={DEFAULT_PANE_LAYOUT.assignSplitPct}
                      unit="pct"
                      containerRef={assign2DSplitRef}
                      onChange={(assignSplitPct) => updatePaneLayout({ assignSplitPct })}
                      className="bs-resize-handle-split"
                    />
                  )}
                  <div className="assign-pane assign-pane-right">
                    <div className="assign-pane-label">
                      <span>
                        2D {spectrum2D?.experiment ?? "HSQC"} · Click a cross-peak to draw correlation arcs
                      </span>
                    </div>
                    <Suspense fallback={null}>
                    <Spectra2DCanvas
                      contourStyle={contourStyle}
                      datasetId={spectrum2D?.id ?? "spec2d_preview"}
                      experiment={spectrum2D?.experiment ?? "HSQC"}
                      frame={nmr2Frame}
                      theme={theme}
                      printPreviewLock={printPreviewLock}
                      fullBounds={
                        spectrum2D
                          ? {
                              f2High: spectrum2D.f2_max_ppm,
                              f2Low: spectrum2D.f2_min_ppm,
                              f1High: spectrum2D.f1_max_ppm,
                              f1Low: spectrum2D.f1_min_ppm,
                            }
                          : undefined
                      }
                      baseLevel={spectrum2D?.base_level}
                      f2Axis={spectrum2D ? { nucleus: spectrum2D.f2_nucleus } : undefined}
                      f1Axis={spectrum2D ? { nucleus: spectrum2D.f1_nucleus } : undefined}
                      f2Projection={spectrum2D?.f2_projection ?? null}
                      f1Projection={spectrum2D?.f1_projection ?? null}
                      externalF2Track={externalF2Track}
                      externalF1Track={externalF1Track}
                      crossPeaks={crossPeaks2D}
                      showPeakMarkers={show2DMarkers}
                      onTogglePeakMarkers={() => setShow2DMarkers((v) => !v)}
                      onClearAllPeakMarkers={() => void handleClearAll2DPeaks()}
                      selectedPeakId={selectedCrossPeak2DId}
                      highlightedPeakIds={highlightedCrossPeak2DIds}
                      requestedView={requested2DView}
                      subtitle={
                        spectrum2D
                          ? `${spectrum2D.f2_mhz.toFixed(0)} MHz · ${spectrum2D.solvent || "CDCl3"}`
                          : undefined
                      }
                      onViewChange={handle2DViewChange}
                      onThresholdChange={handle2DThresholdChange}
                      onSelectCrossPeak={handleSelectCrossPeak2D}
                      onPickCrossPeak={(f2, f1, reach) => void handlePickManualCrossPeak2D(f2, f1, reach)}
                      onMoveCrossPeak={(id, f2, f1, reach) => void handleMoveCrossPeak2D(id, f2, f1, reach)}
                      onDeleteCrossPeak={handleDeleteCrossPeak2D}
                      onHoverCrossPeak={setHoveredCrossPeak2DId}
                    />
                    </Suspense>
                  </div>
                </div>
              </div>
            ) : (
              <>
                {(spectrum2D || !desktopRestricted) && (
                  <div
                    className="bs-v11-assign-bar"
                    role="toolbar"
                    aria-label="Assign dimension, verification, and MS tools"
                  >
                    {spectrum2D && (
                      <>
                        <button
                          type="button"
                          className="tool-option is-active"
                          aria-pressed={true}
                        >
                          1D Assign
                        </button>
                        <button
                          type="button"
                          className="tool-option"
                          onClick={() => setIs2DView(true)}
                        >
                          2D Assign ({spectrum2D.experiment})
                        </button>
                        <button
                          type="button"
                          className="tool-option"
                          onClick={() => void handleJointAutoAssign2D()}
                        >
                          Joint 1D+2D Auto-Assign
                        </button>
                        {!desktopRestricted && (
                          <span className="tool-option-sep" aria-hidden="true" />
                        )}
                      </>
                    )}
                    {!desktopRestricted && (
                      <>
                        <span className="bs-v11-assign-bar-label">Verification &amp; QM</span>
                        <button
                          type="button"
                          className="bs-v11-trigger-btn"
                          data-testid="open-case-verify-btn"
                          onClick={() => setCaseVerifyOpen(true)}
                          title="25-Gate RDKit CASE structure verification and closed-loop repair"
                        >
                          25-Gate CASE
                        </button>
                        <button
                          type="button"
                          className="bs-v11-trigger-btn"
                          data-testid="open-dft-giao-btn"
                          onClick={() => setDftGiaoOpen(true)}
                          title="DFT-GIAO Boltzmann NMR input decks, output parser, and DP4+ referee"
                        >
                          DFT-GIAO
                        </button>
                        <button
                          type="button"
                          className="bs-v11-trigger-btn"
                          data-testid="open-adductomics-btn"
                          onClick={() => setAdductomicsOpen(true)}
                          title="LC-HRMS/MS covalent adductomics builder and .mzML screener"
                        >
                          Adductomics
                        </button>
                      </>
                    )}
                  </div>
                )}
                <Suspense fallback={null}>
                <AssignWorkbench
                  scene={scene}
                  sceneJson={sceneJson}
                  activeStyleId={activeStyleId}
                  properties={properties}
                  spectra={spectra}
                  multiplets={multiplets}
                  links={assignLinks}
                  printPreviewLock={printPreviewLock}
                  theme={theme}
                  onUpdateSpectra={handleUpdateSpectra}
                  onFullSpectrum={handleFullSpectrum}
                  onAnalyzeMultiplets={handleAutoPickMultiplets}
                  onCreateLink={(atomId, multipletId, slot) => void handleCreateAssignLink(atomId, multipletId, slot)}
                  onDeleteLink={(id) => void handleDeleteAssignLink(id)}
                  onCopyExperimental={handleCopyExperimentalClick}
                  onSwitchToDraw={() => setActiveMode("draw")}
                  onSwitchToSpectra={() => setActiveMode("spectra")}
                  onPickBrukerFolder={handlePickBrukerFolder}
                  onPickBrukerFile={handlePickBrukerFile}
                  predictedShifts={predictedShifts}
                  autoAssignSuggestions={autoAssignSuggestions}
                  showPredictedOverlay={showPredictedShifts}
                  onTogglePredictedOverlay={handleTogglePredictedShifts}
                  onRunAutoAssign={handleRunAutoAssign}
                  onAcceptAutoAssignAll={handleAcceptAutoAssignAll}
                  onAcceptAutoAssignOne={handleAcceptAutoAssignOne}
                  autoAssignBusy={autoAssignBusy}
                  splitPct={paneLayout.assignSplitPct}
                  onResizeSplitPct={
                    !isCompactMobile
                      ? (assignSplitPct) => updatePaneLayout({ assignSplitPct })
                      : undefined
                  }
                />
                </Suspense>
              </>
            )
          )}

          {activeMode === "lookup" && (
            <div className="bs-dedicated-workspace bs-workspace-lookup">
              <Suspense fallback={null}>
                <OpenLookupDrawer
                  open
                  embeddedWorkspace
                  onClose={() => setActiveMode("draw")}
                  onSwitchToDraw={() => setActiveMode("draw")}
                  initialContext={lookupContext}
                  capabilities={capabilities}
                  activeCompoundName={activeCompound?.label ?? properties.label}
                  activeSmiles={properties.smiles}
                  activeInchiKey={properties.inchi_key}
                  activeNucleus={spectra.nucleus}
                  activeSolvent={spectra.solventName}
                  privacyMode={lookupPrivacyMode}
                  onChangePrivacyMode={setLookupPrivacyMode}
                  onSendToStoichiometry={handleSendPrecedentToStoichiometry}
                  onOverlayLitNmr={handleOverlayLitNmr}
                  onOpenSmilesOnDraw={handleOpenSmilesOnDraw}
                  onToast={toast}
                />
              </Suspense>
            </div>
          )}

          {(activeMode === "ai" || aiOpen || aiEverOpened) && (
            <div
              className={activeMode === "ai" ? "bs-dedicated-workspace bs-workspace-ai" : undefined}
              style={activeMode === "ai" ? undefined : { display: "contents" }}
            >
              <Suspense fallback={null}>
                <AiAssistantDrawer
                  open={activeMode === "ai" ? !homeOpen : aiOpen && !homeOpen}
                  embeddedWorkspace={activeMode === "ai"}
                  onClose={activeMode === "ai" ? () => setActiveMode("draw") : () => setAiOpen(false)}
                  onViewDrawCanvas={
                    activeMode === "ai"
                      ? () => {
                          setActiveMode("draw");
                          window.requestAnimationFrame(() => drawRef.current?.fitCamera());
                        }
                      : undefined
                  }
                  blockingModalOpen={anyBlockingModalOpen}
                  activeCompoundId={study?.active_id ?? null}
                  appVersion={appVersion}
                  updateAvailable={!mobileHost && updateInfo?.update_available === true}
                  onSceneChanged={
                    activeMode === "ai"
                      ? async () => {
                          drawRef.current?.clearSelection();
                          await syncAfterChange();
                          toast("ok", "Updated Draw canvas · click View on Draw Canvas (⌘1)");
                        }
                      : async () => {
                          setActiveMode("draw");
                          drawRef.current?.clearSelection();
                          await syncAfterChange();
                          window.requestAnimationFrame(() => drawRef.current?.fitCamera());
                        }
                  }
                  onUndoAiEdit={() => runAction("history.undo", undefined, "Undid AI edit")}
                  onOpenUpdates={openUpdates}
                  onToast={toast}
                  widthPx={!isCompactMobile ? paneLayout.aiDrawerWidth : undefined}
                  onResizeWidth={(aiDrawerWidth) => updatePaneLayout({ aiDrawerWidth })}
                  resizable={!isCompactMobile}
                  pendingAiPrompt={pendingAiPrompt}
                  onConsumePendingAiPrompt={(id) =>
                    setPendingAiPrompt((cur) => (cur && cur.id === id ? null : cur))
                  }
                  structureContext={{
                    label: properties.label,
                    smiles: properties.smiles,
                    formula: properties.formula,
                    cipLabels: properties.cip_labels,
                    warnings: activeWarnings,
                  }}
                  onJumpToAtom={
                    activeMode === "ai"
                      ? (atomId) => {
                          setActiveMode("draw");
                          handleJumpToAtom(atomId);
                        }
                      : handleJumpToAtom
                  }
                  onJumpToPpm={
                    activeMode === "ai"
                      ? (ppm) => {
                          setActiveMode("spectra");
                          handleJumpToPpm(ppm);
                        }
                      : handleJumpToPpm
                  }
                  onJumpToCorrelation={
                    activeMode === "ai"
                      ? (corr) => {
                          setActiveMode("assign");
                          handleJumpToCorrelation(corr);
                        }
                      : handleJumpToCorrelation
                  }
                  onOpenCaseReferee={() => void handleOpenCaseReferee()}
                  injectedAssistantMessage={injectedAiMessage}
                  onConsumeInjectedMessage={(id) =>
                    setInjectedAiMessage((cur) => (cur && cur.id === id ? null : cur))
                  }
                  studyKey={
                    study?.document_path
                      ? `path:${study.document_path}`
                      : `session:${unsavedStudySessionId}`
                  }
                  studyResetSeq={studyResetSeq}
                />
              </Suspense>
            </div>
          )}
        </section>

        {!isCompactMobile && effectiveShowInspector && (activeMode === "draw" || activeMode === "spectra") && (
          <ResizeHandle
            label="Resize Inspector sidebar"
            direction={-1}
            value={paneLayout.inspectorWidth}
            min={240}
            max={580}
            defaultValue={DEFAULT_PANE_LAYOUT.inspectorWidth}
            onChange={(inspectorWidth) => updatePaneLayout({ inspectorWidth })}
          />
        )}

        {effectiveShowInspector && activeMode === "draw" && (
          <div className={isCompactMobile ? "osi-mobile-drawer osi-drawer-right" : "osi-panel-pass"}>
            {isCompactMobile && (
              <div className="osi-drawer-header">
                <strong>Inspector</strong>
                <button
                  type="button"
                  className="osi-drawer-close osi-touch-target"
                  aria-label="Close Inspector sheet"
                  onClick={() => setMobileInspectorOpen(false)}
                >
                  ×
                </button>
              </div>
            )}
            <DrawInspector
              properties={properties}
              activeCopyProfile={activeCopyProfile}
              selection={selection}
              atomCount={atomCount}
              smilesInputRef={smilesInputRef}
              onSubmitSmiles={(s, replace) => void handleSubmitSmiles(s, replace)}
              onCopyProfile={(p) => void handleCopyProfile(p)}
              onOpenExportOptions={() => setExportOpen(true)}
              onOpenInFigsmith={() => void handleOpenInFigsmith()}
              onClearCanvas={() => void clearCanvas()}
              onDeleteSelection={() => void deleteSelection()}
              sceneJson={sceneJson}
              onStyle={styleSelection}
              onShadeRing={(hex) => void shadeRing(hex)}
              onAlign={(mode) => void alignSelection(mode)}
              onDuplicate={() => void duplicateSelection()}
              warnings={activeWarnings}
              showWarnings={showWarnings}
              focusedWarningId={focusedWarningId}
              structureCheckRef={structureCheckRef}
              onToggleWarnings={handleToggleWarnings}
              onFocusWarning={handleFocusWarning}
              onApplyLintFix={(w) => void handleApplyLintFix(w)}
              onAskAiAboutWarning={handleAskAiAboutWarning}
              structureName={structureName}
              descriptors={medchemDescriptors}
              isotopePattern={isotopePattern}
              isotopeAdduct={isotopeAdduct}
              onChangeIsotopeAdduct={handleChangeIsotopeAdduct}
              onFocusAtoms={handleFocusAtoms}
              stoichTable={stoichTable}
              onStoichChange={handleStoichChange}
              stoichModalOpen={stoichModalOpen}
              onStoichModalOpenChange={setStoichModalOpen}
              onOpenConformer3D={handleOpenConformer3D}
              onOpenQuickInsert={() => setQuickInsertOpen(true)}
            />
          </div>
        )}

        {effectiveShowInspector && activeMode === "spectra" && (
          <div className={isCompactMobile ? "osi-mobile-drawer osi-drawer-right" : "osi-panel-pass"}>
            {isCompactMobile && (
              <div className="osi-drawer-header">
                <strong>{is2DView ? "2D NMR Inspector" : "1D NMR Inspector"}</strong>
                <button
                  type="button"
                  className="osi-drawer-close osi-touch-target"
                  aria-label="Close NMR Inspector sheet"
                  onClick={() => setMobileInspectorOpen(false)}
                >
                  ×
                </button>
              </div>
            )}
            <Suspense fallback={<p className="panel-hint" style={{ padding: 16 }}>Loading…</p>}>
            <SpectraInspector
              state={spectra}
              multiplets={multiplets}
              devFixtures={devFixtures}
              onUpdateState={handleUpdateSpectra}
              onAutoPhase={handleAutoPhaseClick}
              onSolventLockRef={handleSolventLockRefClick}
              onAnalyzeMultiplets={handleAnalyzeMultipletsClick}
              onDeleteMultiplet={handleDeleteMultipletClick}
              onDeleteMultiplets={(ids) => void handleDeleteMultiplets(ids)}
              onCalibrateIntegral={handleCalibrateIntegralClick}
              onFocusMultipletRegion={handleFocusMultipletRegion}
              onIntegrateMultiplet={(id) => handleUpdateIntegralBias(id, 0, 0)}
              onCopyExperimental={handleCopyExperimentalClick}
              onExportFigure={handleExportSpectraFigureClick}
              onExportViewFigure={(format, labels) => void handleExportViewFigure(format, labels)}
              onCopyViewFigure={(labels) => void handleCopyViewFigure(labels)}
              publication={
                hasShown1D
                  ? {
                      usual: usualRange,
                      typed: typedRange ?? { left: "", right: "" },
                      onType: (next) => setTypedRanges((prev) => ({ ...prev, [rangeKey]: next })),
                      onShow: () => void handlePublicationRange(),
                      onExport: (format, labels) => void handleExportViewFigure(format, labels, true),
                      onCopy: (labels) => void handleCopyViewFigure(labels, true),
                    }
                  : undefined
              }
              onExport2DFigure={(fmt) => void handleExport2DFigure(fmt)}
              onLoadBrukerFolder={handleLoadBrukerFolder}
              onPickBrukerFolder={handlePickBrukerFolder}
              onPickBrukerFile={handlePickBrukerFile}
              onPickBrukerFiles={() => void handleOpenUnifiedNmrFiles()}
              onLoad2DFolder={handlePickBrukerFolder}
              onOpen2DFile={() => void handleOpenUnifiedNmrFiles()}
              experiments={experiments}
              onSelectExperiment={handleSelectExperimentClick}
              acqMeta={spectraAcqMeta}
              stackMode={stackMode}
              onChangeStackMode={setStackMode}
              overlayItems={overlayItems}
              overlayTransformItems={overlayTransformItems}
              study1DTraces={study1DTraces}
              overlayLocked={overlayLocked}
              onAddStudyTraceToOverlay={handleAddStudyTraceToOverlay}
              onUpdateOverlayTransform={handleUpdateOverlayTransform}
              onToggleOverlayLock={handleToggleOverlayLock}
              onToggleOverlayVisible={handleToggleOverlayVisible}
              onRemoveOverlay={handleRemoveOverlay}
              onAddOverlaySpectrum={() => void handleAddOverlaySpectrum()}
              showPredictedShifts={showPredictedShifts}
              onTogglePredictedShifts={handleTogglePredictedShifts}
              predictedShiftCount={predictedShifts.length}
              onOpenMultiVendorFile={() => void handleOpenMultiVendorSpectrum()}
              stackSpacingPct={stackSpacingPct}
              onStackSpacingChange={setStackSpacingPct}
              processingWindow={processingWindow}
              gbParam={gbParam}
              ssbParam={ssbParam}
              baselineMode={baselineMode}
              baselineKnotsHidden={baselineKnotsHidden}
              onHideBaselineKnots={setBaselineKnotsHidden}
              splineKnotsPpm={baselineKnotsPpm}
              onToggleStep={(step, on) => void handleToggleStep(step, on)}
              onUpdateProcessingParams={(patch) => void handleUpdateProcessingParams(patch)}
              pivotPickMode={pivotPickMode}
              onTogglePivotPickMode={(active) => {
                setPivotPickMode(active);
                if (active) {
                  setManualPeakMode(false);
                  setStatusMessage("Click anywhere on the spectrum to set the PH1 pivot");
                }
              }}
              onAddBaselineKnot={handleAddBaselineKnot}
              onClearBaselineKnots={handleClearBaselineKnots}
              manualPeakMode={manualPeakMode}
              manualPeaks={manualPeaks}
              onToggleManualPeakMode={(active) => {
                setManualPeakMode(active);
                if (active) {
                  setPivotPickMode(false);
                  setSpectra((p) => ({
                    ...p,
                    activeHud: "none",
                    boxZoomActive: false,
                    integrateActive: false,
                    manualRefActive: false,
                  }));
                  setStatusMessage("Manual peak mode: click to add peak · Shift+click or right-click to delete");
                }
              }}
              onEditMultiplet={(id, patch) => void handleEditMultiplet(id, patch)}
              pickingFor={pickingFor}
              onPickFor={handlePickFor}
              onMergeMultiplets={(ids) => void handleMergeMultiplets(ids)}
              onSplitMultiplet={(id, splitPpm) => void handleSplitMultiplet(id, splitPpm)}
              onClassifyMultipletFromPeaks={(multipletId, peakPpms) =>
                void handleClassifyMultipletFromPeaks(multipletId, peakPpms)
              }
              onPreviewExperimental={() => setExpPreviewOpen(true)}
              impurities={impurities}
              showImpurityBadges={showImpurityBadges}
              onToggleImpurityBadges={setShowImpurityBadges}
              onDetectImpurities={() => void handleDetectImpurities()}
              excludeImpuritiesFromIntegration={excludeImpuritiesFromIntegration}
              onToggleExcludeImpurities={handleToggleExcludeImpurities}
              onToggleImpurityPresent={handleToggleImpurityPresent}
              onRunDeconvolution={handleRunDeconvolution}
              deconvPicking={deconvModel !== null}
              onPickDeconvRegion={(model) => {
                setPickingFor(null);
                setManualPeakMode(false);
                setPivotPickMode(false);
                setSpectra((p) => ({ ...p, integrateActive: model !== null, boxZoomActive: false, manualRefActive: false, activeHud: "none" }));
                setDeconvModel(model);
              }}
              onRefitDeconv={(model) => {
                if (deconvRegion) void handleRunDeconvolution({ model, ppmHigh: deconvRegion[0], ppmLow: deconvRegion[1] });
              }}
              onSignalsFromFit={() => void handleSignalsFromFit()}
              deconvResult={deconvResult}
              deconvBusy={deconvBusy}
              onComputeQnmr={handleComputeQnmr}
              qnmrResult={qnmrResult}
              onSelectNucleus={handleSelectNucleus}
              is2DMode={is2DView}
              experiment2D={spectrum2D?.experiment}
              contourThreshold={contourThreshold}
              onScaleContourThreshold={handleScaleContourThreshold}
              contourLevels={contourLevels}
              onChangeContourLevels={handleChangeContourLevels}
              contourPolarity={contourPolarity}
              onChangeContourPolarity={handleChangeContourPolarity}
              contourStyle={contourStyle}
              onChangeContourStyle={handleChangeContourStyle}
              contourDark={theme === "dark" && !printPreviewLock}
              onPick2DCrossPeaks={() => void handlePick2DPeaks()}
              onClearAll2DPeaks={() => void handleClearAll2DPeaks()}
              show2DMarkers={show2DMarkers}
              onToggleShow2DMarkers={setShow2DMarkers}
              autoPick2DOnOpen={autoPick2DOnOpen}
              onToggleAutoPick2DOnOpen={handleToggleAutoPick2DOnOpen}
              onJoint1D2DAutoAssign={() => void handleJointAutoAssign2D()}
              crossPeaks2D={crossPeaks2D}
              onFocusCrossPeak2D={handleFocusCrossPeak2D}
              onDeleteCrossPeak2D={handleDeleteCrossPeak2D}
              studyCompounds={study?.compounds ?? []}
              activeCompoundId={study?.active_id ?? null}
              onCopySpectrumToCompound={(targetCid) => void handleCopySpectrumToCompound(targetCid)}
              onOpenKineticsSeries={() => {
                void refreshStudy1DTraces();
                setKineticsModalOpen(true);
              }}
              process2DBusy={process2DBusy}
              onRun2DProcess={handleRun2DProcess}
              lp1DParams={{
                mode: spectra.lpMode ?? "off",
                order: spectra.lpOrder ?? 16,
                forwardPoints: spectra.lpForwardPoints ?? 256,
                backwardPoints: spectra.lpBackwardPoints ?? 3,
              }}
              openOptions={openOptions}
              onChangeOpenOptions={setOpenOptions}
              onShowTopspin={
                spectra.topspinAvailable ? (show) => void handleShowTopspin(show) : undefined
              }
              onReprocess={spectra.loadedFolder || spectra.rawSha256 ? () => void handleShowTopspin(false, true) : undefined}
              onApply1DLinearPrediction={handleApply1DLinearPrediction}
              lp2DParams={{
                enabled: spectrum2D?.f1_lp_enabled ?? false,
                order: spectrum2D?.f1_lp_order ?? 8,
                points: spectrum2D?.f1_lp_points ?? 64,
              }}
              onApply2DLinearPrediction={handleApply2DLinearPrediction}
              external1DOptions={external1DOptions}
              selectedExternalF2Id={selectedExternalF2Id}
              selectedExternalF1Id={selectedExternalF1Id}
              onSelectExternal1D={handleSelectExternal1D}
              f1FoldingWarnings={f1FoldingWarnings}
              nusInfo={nusInfo}
              activeMzmlName={activeMzmlMeta?.name ?? (activeMzmlPath ? fileNameOf(activeMzmlPath) : null)}
              pdaAvailable={Boolean(activeMzmlMeta?.pdaAvailable)}
              onChiralCertifiedResult={handleChiralCertifiedResult}
            />
            </Suspense>
          </div>
        )}
      </main>

      {isPhoneMobile && (
        <nav className="osi-phone-bottom-bar" aria-label="Quick mobile tools">
          {activeMode === "draw" ? (
            <>
              <button
                type="button"
                className={`osi-bottom-btn osi-touch-target ${activeTool === "select" || activeTool === "lasso" ? "is-active" : ""}`}
                onClick={() => selectTool({ tool: "select" })}
              >
                Select
              </button>
              <button
                type="button"
                className={`osi-bottom-btn osi-touch-target ${activeTool === "bond" ? "is-active" : ""}`}
                onClick={() => selectTool({ tool: "bond", bondPreset: "single" })}
              >
                Bond
              </button>
              <button
                type="button"
                className={`osi-bottom-btn osi-touch-target ${activeTool === "ring" ? "is-active" : ""}`}
                onClick={() => selectTool({ tool: "ring", ringKind: "benzene" })}
              >
                Ring
              </button>
              <button
                type="button"
                className={`osi-bottom-btn osi-touch-target ${activeTool === "eraser" ? "is-active" : ""}`}
                onClick={() => selectTool({ tool: "eraser" })}
              >
                Erase
              </button>
              <button
                type="button"
                className="osi-bottom-btn osi-touch-target"
                onClick={() => void executeAction("history.undo")}
              >
                Undo
              </button>
              <button
                type="button"
                className="osi-bottom-btn osi-touch-target"
                onClick={() => setQuickInsertOpen(true)}
              >
                Insert
              </button>
              <button
                type="button"
                className="osi-bottom-btn osi-touch-target"
                onClick={() => drawRef.current?.fitCamera()}
              >
                Fit
              </button>
            </>
          ) : activeMode === "spectra" ? (
            <>
              <button
                type="button"
                className="osi-bottom-btn osi-touch-target"
                onClick={handleAutoPhaseClick}
              >
                Phase
              </button>
              <button
                type="button"
                className={`osi-bottom-btn osi-touch-target ${spectra.arplsEnabled ? "is-active" : ""}`}
                onClick={() => handleToggleBaselineClick(!spectra.arplsEnabled)}
              >
                Base
              </button>
              <button
                type="button"
                className="osi-bottom-btn osi-touch-target"
                onClick={handleAutoPickMultiplets}
              >
                Peaks
              </button>
              <button
                type="button"
                className="osi-bottom-btn osi-touch-target"
                onClick={handleFullSpectrum}
              >
                Full
              </button>
              <button
                type="button"
                className="osi-bottom-btn osi-touch-target"
                onClick={() => void handleOpenMultiVendorSpectrum()}
              >
                Import
              </button>
              <button
                type="button"
                className={`osi-bottom-btn osi-touch-target ${is2DView ? "is-active" : ""}`}
                onClick={() => {
                  if (is2DView) setIs2DView(false);
                  else if (spectrum2D) setIs2DView(true);
                  else void handleLoad2DSpectrum();
                }}
              >
                {is2DView ? "1D" : "2D"}
              </button>
            </>
          ) : (
            <>
              <button
                type="button"
                className="osi-bottom-btn osi-touch-target"
                onClick={() => void handleRunAutoAssign()}
              >
                Auto-Assign
              </button>
              <button
                type="button"
                className={`osi-bottom-btn osi-touch-target ${showPredictedShifts ? "is-active" : ""}`}
                onClick={() => handleTogglePredictedShifts()}
              >
                Predict
              </button>
              <button
                type="button"
                className="osi-bottom-btn osi-touch-target"
                onClick={() => handleCopyExperimentalClick("acs")}
              >
                Copy ACS
              </button>
            </>
          )}
        </nav>
      )}

      {!isPhoneMobile && (
        <StatusBar
          mode={activeMode}
          statusMessage={statusMessage}
          runtimeStatus={runtimeStatus}
          printPreviewLock={printPreviewLock}
          hoverKeysEnabled={hoverKeysEnabled}
          onToggleHoverKeys={handleToggleHoverKeys}
          warnings={activeWarnings}
          showWarnings={showWarnings}
          onToggleWarnings={handleToggleWarnings}
          onFocusStructureCheck={handleFocusStructureCheck}
          onExecSpectroscopyCli={handleExecSpectroscopyCli}
          cliHistory={cliHistory}
        />
      )}

      {dropActive && (
        <div className="app-drop-overlay" aria-hidden="true">
          <div className="app-drop-card">
            <strong>Drop to open or import</strong>
            <span>
              .chemz / .chem / .mol / .sdf / .cdx / .cdxml / .json / .svg / .pdf / .png · .mzML
              LC-HRMS/MS · or Bruker, JCAMP (.jdx/.dx/.jcamp), Varian .fid, .csv/.tsv NMR
            </span>
          </div>
        </div>
      )}

      <Toasts
        toasts={toasts}
        rightOffset={aiOpen ? 416 : 16}
      />

      {paletteOpen && (
        <Suspense fallback={null}>
          <CommandPalette
            open={paletteOpen}
            onClose={() => setPaletteOpen(false)}
            onExecute={(action) => void executeAction(action, getEphemeralSnapshot().hoveredHit?.id)}
            capabilities={capabilities}
          />
        </Suspense>
      )}

      {quickInsertOpen && (
        <Suspense fallback={null}>
          <QuickInsertModal
            open={quickInsertOpen}
            activeTab={quickInsertTab}
            onActiveTabChange={setQuickInsertTab}
            results={quickInsertResults}
            templates={quickInsertTemplates}
            loading={quickInsertLoading}
            error={quickInsertError}
            onClose={() => setQuickInsertOpen(false)}
            onSearch={handleQuickInsertSearch}
            onInsert={handleQuickInsert}
            onSelectTemplate={(tpl, mode) =>
              handleQuickInsert({
                kind: "template",
                query: tpl.smiles,
                label: tpl.name,
                smiles: tpl.smiles,
                templateId: tpl.id,
                mode,
              })
            }
          />
        </Suspense>
      )}

      {examplesOpen && (
        <Suspense fallback={null}>
          <ExamplesGalleryModal
            open={examplesOpen}
            loadingId={exampleLoadingId}
            onClose={() => setExamplesOpen(false)}
            onOpenExample={handleRequestOpenExample}
          />
        </Suspense>
      )}

      {conformer3dOpen && (
        <Suspense fallback={null}>
          <Conformer3DModal
            open={conformer3dOpen}
            loading={conformerBusy}
            conformer={conformer3d}
            title={
              conformerBusy
                ? `${activeCompound?.label ?? properties.label} (updating…)`
                : activeCompound?.label ?? properties.label
            }
            includeHydrogens={conformerIncludeH}
            onToggleHydrogens={handleToggleConformerH}
            onExportXyz={handleExportConformerXyz}
            onClose={handleCloseConformer3D}
            ensemble={conformerEnsemble}
            activeConformerIndex={activeConformerIndex}
            onSelectConformer={handleSelectConformer}
            onGenerateEnsemble={handleGenerateEnsemble}
            noeDistances={conformerEnsemble?.noe_distances}
            capabilities={capabilities}
          />
        </Suspense>
      )}

      {exportOpen && (
        <Suspense fallback={null}>
          <ExportOptionsModal
            open={exportOpen}
            onClose={() => setExportOpen(false)}
            onExport={handleExportWithOptions}
            onOpenInFigsmith={handleOpenInFigsmith}
            onExportChemicalFormat={handleExportChemicalFormat}
            onCopyChemicalText={handleCopyChemicalText}
            compoundLabel={activeCompound?.label ?? properties.label}
            onExportLatex={handleExportLatex}
            onExportNmreData={handleExportNmreData}
            onOpenSiModal={handleOpenSiModalFromExport}
            onExportSiDocx={handleExportSiDocxQuick}
          />
        </Suspense>
      )}

      {tlcOpen && (
        <Suspense fallback={null}>
          <TlcPlateModal
            open={tlcOpen}
            onClose={() => setTlcOpen(false)}
            onInsertOntoCanvas={handleTlcInsertOntoCanvas}
            onExportSvg={handleTlcExportSvg}
          />
        </Suspense>
      )}

      {siOpen && (
        <Suspense fallback={null}>
          <SupportingInfoModal
            open={siOpen}
            onClose={() => setSiOpen(false)}
            compounds={siCompounds}
            defaultTitle={studyName.replace(/\.(chemz|chem)$/i, "") || "Supporting Information"}
            capabilities={capabilities}
            stoichTable={stoichTable}
            onUpdateCompoundHrms={handleUpdateCompoundHrms}
            onRunAudit={(items, title) => runPreSubmissionAudit({ study_title: title, compounds: items })}
            onCompileSiPdf={handleCompileSiPdf}
            onExportExperimentalDocx={handleExportSiDocxFromModal}
            onExportCollaboratorBundle={handleExportCollaboratorBundle}
          />
        </Suspense>
      )}

      {batchNmrOpen && (
        <Suspense fallback={null}>
          <BatchNmrModal
            open={batchNmrOpen}
            onClose={() => setBatchNmrOpen(false)}
            studyCompounds={batchStudyCompounds}
            capabilities={capabilities}
            onPickFolder={capabilities.nativeFs ? pickBatchFolderPath : undefined}
            onScanFolder={capabilities.nativeFs ? handleBatchScanFolder : undefined}
            onImportBatch={handleBatchImport}
            onToast={toast}
          />
        </Suspense>
      )}

      {helmOpen && (
        <Suspense fallback={null}>
          <HelmBuilderModal
            open={helmOpen}
            onClose={() => setHelmOpen(false)}
            onInsert={handleHelmInsert}
          />
        </Suspense>
      )}

      {dftGiaoOpen && (
        <Suspense fallback={null}>
          <DftGiaoModal
            open={dftGiaoOpen}
            onClose={() => setDftGiaoOpen(false)}
            compoundName={activeCompound?.label ?? properties.label}
            smiles={properties.smiles}
            hasConformerEnsemble={Boolean(conformerEnsemble && conformerEnsemble.conformers.length > 0)}
            conformerCount={conformerEnsemble?.conformers.length ?? 0}
            hasActiveSpectrum={Boolean(
              spectra.loadedFolder && !spectra.loadedFolder.startsWith("dft-giao://"),
            )}
            onGenerateDeck={handleGenerateDftDeck}
            onSaveDeckFile={handleSaveDftDeckFile}
            onParseAndAverage={nmrParseDftBoltzmann}
            onRunDp4Plus={nmrScoreDp4Plus}
            onOverlaySimulatedSpectrum={handleOverlayDftSimulatedSpectrum}
            onCopyDeck={(deckText) => handleCopyPlainText(deckText, "QM input deck")}
          />
        </Suspense>
      )}

      {adductomicsOpen && (
        <Suspense fallback={null}>
          <AdductomicsModal
            open={adductomicsOpen}
            onClose={() => setAdductomicsOpen(false)}
            activeMzmlPath={activeMzmlPath}
            hasActiveMzml={Boolean(activeMzmlPath)}
            onBuildAdduct={msBuildCovalentAdduct}
            onScreenMzml={msScreenMzmlAdducts}
            onPlotAdductEic={handlePlotAdductEic}
            onInsertAdductOnCanvas={handleInsertAdductOnCanvas}
          />
        </Suspense>
      )}

      {caseVerifyOpen && (
        <Suspense fallback={null}>
          <CaseVerificationModal
            open={caseVerifyOpen}
            onClose={() => setCaseVerifyOpen(false)}
            studyId={`study-epoch:${studyResetSeq}`}
            studyCompounds={caseStudyCompounds}
            defaultTargetFormula={properties.formula || null}
            defaultTargetExactMassDa={properties.codata_exact_mass > 0 ? properties.codata_exact_mass : null}
            observedEvidence={caseObservedEvidence}
            forward3dAvailable={capabilities.rdkit}
            onRunVerification={handleRunCaseVerification}
            onFocusPpm={handleCaseFocusPpm}
            onHighlightAtom={handleCaseHighlightAtom}
            onLoadOntoCanvas={handleLoadCaseCandidateOnCanvas}
            onCopyMarkdown={(md) => handleCopyPlainText(md, "CASE Markdown audit")}
            onExportJson={handleExportCaseAuditJson}
          />
        </Suspense>
      )}

      {guideOpen && (
        <Suspense fallback={null}>
          <GuideBookModal
            open={guideOpen}
            theme={theme}
            onClose={() => setGuideOpen(false)}
            onToast={toast}
          />
        </Suspense>
      )}

      {expPreviewOpen && (
        <Suspense fallback={null}>
          <ExperimentalPreviewModal
            open={expPreviewOpen}
            nucleus={spectra.nucleus}
            solvent={spectra.solventName}
            spectrometerMhz={spectra.spectrometerMhz}
            multipletCount={multiplets.length}
            onClose={() => setExpPreviewOpen(false)}
            onGenerateText={(style) => spectraDraftExperimental(style, false)}
            onCopyText={(text, style) =>
              handleCopyPlainText(text, `${style.toUpperCase()} Experimental text`)
            }
          />
        </Suspense>
      )}

      {kineticsModalOpen && (
        <Suspense fallback={null}>
          <KineticsSeriesModal
            open={kineticsModalOpen}
            traces={study1DTraces}
            onClose={() => setKineticsModalOpen(false)}
            onImportFiles={handlePickBrukerFiles}
            onToast={toast}
          />
        </Suspense>
      )}

      {nmrPickerState.open && (
        <Suspense fallback={null}>
          <NmrExperimentPickerModal
            open={nmrPickerState.open}
            sourcePath={nmrPickerState.sourcePath}
            experiments={nmrPickerState.experiments}
            busy={nmrPickerState.busy}
            onClose={() =>
              setNmrPickerState({ open: false, sourcePath: "", experiments: [], busy: false })
            }
            onConfirm={(ids) => void handleOpenDetectedNmrSelection(nmrPickerState.sourcePath, ids)}
          />
        </Suspense>
      )}

      {saveNamePrompt && (
        <div className="palette-backdrop leave-confirm-backdrop" onClick={() => saveNamePrompt.done(null)}>
          <div
            className="close-confirm-dialog"
            role="dialog"
            aria-modal="true"
            aria-label="Save Compound"
            onClick={(e) => e.stopPropagation()}
            onKeyDown={(e) => {
              e.stopPropagation();
              if (e.key === "Escape") saveNamePrompt.done(null);
              if (e.key === "Enter" && e.target instanceof HTMLInputElement) saveNamePrompt.done(e.target.value);
            }}
          >
            <header className="update-head">
              <strong>Save Compound</strong>
            </header>
            <label className="save-compound-name">
              File name
              <input
                ref={saveNameInputRef}
                defaultValue={saveNamePrompt.stem}
                autoFocus
                autoComplete="off"
                onFocus={(e) => e.currentTarget.select()}
              />
              .chemz
            </label>
            <div className="close-confirm-actions">
              <button type="button" className="secondary-btn" onClick={() => saveNamePrompt.done(null)}>
                Cancel
              </button>
              <button
                type="button"
                className="primary-btn"
                onClick={() => saveNamePrompt.done(saveNameInputRef.current?.value ?? "")}
              >
                Save
              </button>
            </div>
          </div>
        </div>
      )}

      {pendingLeave && (
        <div className="palette-backdrop leave-confirm-backdrop" onClick={closeLeaveDialog}>
          <div
            ref={leaveDialogRef}
            className="close-confirm-dialog"
            role="dialog"
            aria-modal="true"
            aria-label="Unsaved Changes"
            aria-describedby="unsaved-changes-body"
            onClick={(e) => e.stopPropagation()}
          >
            <header className="update-head">
              <strong>Unsaved Changes</strong>
              <button
                type="button"
                className="chrome-icon-btn"
                aria-disabled={leaveBusy}
                onClick={closeLeaveDialog}
                aria-label={leavesApp ? "Cancel close" : "Cancel open"}
                title="Cancel (Esc)"
              >
                ×
              </button>
            </header>
            <p id="unsaved-changes-body" className="close-confirm-body">
              You have unsaved changes in <strong>{studyName}</strong>. Do you want to save your study before{" "}
              {pendingLeave.kind === "close" || pendingLeave.kind === "close_file" ? (
                "closing"
              ) : pendingLeave.kind === "hub" ? (
                "returning to the hub"
              ) : pendingLeave.kind === "figsmith" ? (
                "opening FigSmith"
              ) : pendingLeave.kind === "new_study" ? (
                "starting a new study"
              ) : pendingLeave.kind === "open_path" ? (
                <>
                  opening <strong>{fileNameOf(pendingLeave.path)}</strong>
                </>
              ) : pendingLeave.kind === "open_example" ? (
                <>
                  opening{" "}
                  <strong>
                    {LAB_EXAMPLE_TITLES[pendingLeave.id] ?? pendingLeave.id}
                  </strong>
                </>
              ) : (
                "opening another one"
              )}
              ?
            </p>
            {pendingLeave.unconfirmed && (
              <p role="alert" className="close-confirm-alert">
                Could not confirm that every change was saved, so this study is still open. Try again, or discard to
                continue anyway.
              </p>
            )}
            {(pendingLeave.kind === "close" || pendingLeave.kind === "hub") &&
              (() => {
                const otherDirty = countOtherPendingDirtyFiles(
                  studyFiles,
                  pendingLeave.discardedFileIds ?? [],
                );
                return otherDirty > 0 ? (
                  <p className="close-confirm-body">
                    {otherDirty} other open study file{otherDirty === 1 ? "" : "s"} also{" "}
                    {otherDirty === 1 ? "has" : "have"} unsaved changes and will be asked next.
                  </p>
                ) : null;
              })()}
            <div className="close-confirm-actions">
              <button
                type="button"
                className="secondary-btn"
                aria-disabled={leaveBusy}
                onClick={closeLeaveDialog}
              >
                Cancel
              </button>
              <button
                type="button"
                className="secondary-btn danger"
                aria-disabled={leaveBusy}
                onClick={() => void handleDiscardAndLeave()}
              >
                {(pendingLeave.kind === "close" || pendingLeave.kind === "hub") &&
                countOtherPendingDirtyFiles(studyFiles, pendingLeave.discardedFileIds ?? []) > 0
                  ? "Discard This File"
                  : pendingLeave.kind === "close"
                    ? "Discard & Quit"
                    : pendingLeave.kind === "close_file"
                      ? "Discard & Close"
                      : pendingLeave.kind === "new_study"
                        ? "Discard & New"
                        : leavesApp
                          ? "Discard & Leave"
                          : "Discard & Open"}
              </button>
              <button
                type="button"
                className="primary-btn"
                autoFocus
                aria-disabled={leaveBusy}
                onClick={() => void handleConfirmSaveAndLeave()}
              >
                {leaveBusy
                  ? "Saving…"
                  : pendingLeave.kind === "close" || pendingLeave.kind === "close_file"
                    ? "Save & Close"
                    : pendingLeave.kind === "new_study"
                      ? "Save & New"
                      : leavesApp
                        ? "Save & Leave"
                        : "Save & Open"}
              </button>
            </div>
          </div>
        </div>
      )}

      {lookupOpen && activeMode !== "lookup" && (
        <Suspense fallback={null}>
          <OpenLookupDrawer
            open={lookupOpen}
            onClose={() => setLookupOpen(false)}
            initialContext={lookupContext}
            capabilities={capabilities}
            activeCompoundName={activeCompound?.label ?? properties.label}
            activeSmiles={properties.smiles}
            activeInchiKey={properties.inchi_key}
            activeNucleus={spectra.nucleus}
            activeSolvent={spectra.solventName}
            privacyMode={lookupPrivacyMode}
            onChangePrivacyMode={setLookupPrivacyMode}
            onSendToStoichiometry={handleSendPrecedentToStoichiometry}
            onOverlayLitNmr={handleOverlayLitNmr}
            onOpenSmilesOnDraw={handleOpenSmilesOnDraw}
            onToast={toast}
            widthPx={!isCompactMobile ? clampedLayout.lookupDrawerWidth : undefined}
            onResizeWidth={(lookupDrawerWidth) => updatePaneLayout({ lookupDrawerWidth })}
            resizable={!isCompactMobile}
          />
        </Suspense>
      )}

      {!mobileHost && updateOpen && (
        <Suspense fallback={null}>
          <UpdateModal
            open={updateOpen}
            onClose={() => setUpdateOpen(false)}
            currentVersion={appVersion}
            info={updateInfo}
            onInfo={setUpdateInfo}
            onToast={toast}
          />
        </Suspense>
      )}
    </div>
  );
};

import { useCallback, useReducer } from "react";
import {
  EMPTY_DRAW_SELECTION,
  type CorrelationArc,
  type DrawSelection,
} from "../canvas/DrawCanvas";
import type {
  ChromatogramOverlayView,
  IntegralBiasParams,
  ZoomInsetBox,
} from "../canvas/SpectraCanvas";
import type {
  Contour2DFrame,
  CrossPeak2DItem,
  Spectra2DView,
} from "../canvas/Spectra2DCanvas";
import type {
  ContourPolarityMode,
  Nus2DStatusInfo,
} from "../components/SpectraInspector";
import type { CompoundSpectrumBadge } from "../components/StudyTree";
import {
  computeHrmsDeltaPpm,
  isDesktopNativeRuntime,
  isExperimentalHrmsVerified,
  type AssignmentLinkDto,
  type AutosaveRecoveryInfoDto,
  type BrukerExperiment,
  type CompoundPropertiesDto,
  type EsiAdduct,
  type IsotopePatternDto,
  type JointAssignmentReportDto,
  type MultipletDto,
  type MzmlRunSummaryDto,
  type PhyschemDescriptorsDto,
  type SceneJson,
  type Spectrum2DLoadedDto,
  type StoichTableDto,
  type StudyState,
} from "../ipc/client";
import type { DecodedDisplayScene } from "../ipc/wire";

export interface ExperimentalHrmsRecord {
  readonly foundMz: number;
  readonly calcdMz: number;
  readonly adduct: string;
  readonly deltaPpm: number;
  readonly source: "manual" | "mzml";
  /** True ONLY when an experimental `foundMz` exists and passes `|Δppm| <= 5.0`. */
  readonly verified: boolean;
  readonly mzmlPath?: string | null;
  readonly isotopeCosine?: number | null;
}

export const INITIAL_COMPOUND_PROPERTIES: CompoundPropertiesDto = {
  compound_id: "cmpd_001",
  label: "Compound 1",
  smiles: "CC(=O)Oc1ccccc1C(=O)O",
  formula: "C9H8O4",
  ciaaw_mw: 180.159,
  codata_exact_mass: 180.0422587,
  esi_m_plus_h: 181.0495351,
  esi_m_plus_na: 203.0314798,
  esi_m_minus_h: 179.0349823,
  inchi_key: "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
  cip_labels: [],
  active_style_id: "acs_journal_14_4pt",
  rdkit_ready: false,
};

export function createUnsavedStudySessionId(): string {
  if (typeof crypto !== "undefined" && typeof crypto.randomUUID === "function") {
    return `session-${crypto.randomUUID()}`;
  }
  return `session-${Date.now().toString(36)}-${Math.random().toString(36).slice(2, 10)}`;
}

export interface StudyWorkspaceState {
  readonly study: StudyState | null;
  readonly dirty: boolean;
  readonly unsavedStudySessionId: string;
  readonly studyResetSeq: number;
  readonly scene: DecodedDisplayScene | null;
  readonly sceneJson: SceneJson | null;
  readonly properties: CompoundPropertiesDto;
  readonly atomCount: number;
  readonly selection: DrawSelection;
  readonly structureName: string | null;
  readonly medchemDescriptors: PhyschemDescriptorsDto | null;
  readonly isotopeAdduct: EsiAdduct;
  readonly isotopePattern: IsotopePatternDto | null;
  readonly stoichTable: StoichTableDto | null;
  readonly experimentalHrmsByCompound: Readonly<Record<string, ExperimentalHrmsRecord>>;
  readonly spectraByCompound: Readonly<Record<string, readonly CompoundSpectrumBadge[]>>;
  readonly activeSpectrumId: string | undefined;
  readonly experiments: readonly BrukerExperiment[];
  readonly multiplets: readonly MultipletDto[];
  readonly assignLinks: readonly AssignmentLinkDto[];
  readonly spectrum2D: Spectrum2DLoadedDto | null;
  readonly nmr2Frame: Contour2DFrame | null;
  readonly crossPeaks2D: readonly CrossPeak2DItem[];
  readonly is2DView: boolean;
  readonly selectedCrossPeak2DId: string | null;
  readonly hoveredCrossPeak2DId: string | null;
  readonly requested2DView: Spectra2DView | null;
  readonly correlationArcs: readonly CorrelationArc[];
  readonly joint2DReport: JointAssignmentReportDto | null;
  readonly contourThreshold: number;
  readonly contourLevels: number;
  readonly contourPolarity: ContourPolarityMode;
  readonly activeMzmlPath: string | null;
  readonly lastMzmlSummary: MzmlRunSummaryDto | null;
  readonly extraInsets: readonly ZoomInsetBox[];
  readonly integralBiases: Readonly<Record<string, IntegralBiasParams>>;
  readonly chromatogramOverlay: ChromatogramOverlayView | null;
  readonly selectedExternalF2Id: string | null;
  readonly selectedExternalF1Id: string | null;
  readonly process2DBusy: boolean;
  readonly f1FoldingWarnings: readonly string[];
  readonly nusInfo: Nus2DStatusInfo | null;
  readonly autosaveRecovery: AutosaveRecoveryInfoDto | null;
  readonly recoveryBusy: boolean;
  readonly recoveryChecked: boolean;
}

export function createInitialStudyWorkspaceState(): StudyWorkspaceState {
  return {
    study: null,
    dirty: false,
    unsavedStudySessionId: createUnsavedStudySessionId(),
    studyResetSeq: 0,
    scene: null,
    sceneJson: null,
    properties: INITIAL_COMPOUND_PROPERTIES,
    atomCount: 13,
    selection: EMPTY_DRAW_SELECTION,
    structureName: null,
    medchemDescriptors: null,
    isotopeAdduct: "M+H",
    isotopePattern: null,
    stoichTable: null,
    experimentalHrmsByCompound: {},
    spectraByCompound: {},
    activeSpectrumId: undefined,
    experiments: [],
    multiplets: [],
    assignLinks: [],
    spectrum2D: null,
    nmr2Frame: null,
    crossPeaks2D: [],
    is2DView: false,
    selectedCrossPeak2DId: null,
    hoveredCrossPeak2DId: null,
    requested2DView: null,
    correlationArcs: [],
    joint2DReport: null,
    contourThreshold: 1.0,
    contourLevels: 8,
    contourPolarity: "both",
    activeMzmlPath: null,
    lastMzmlSummary: null,
    extraInsets: [],
    integralBiases: {},
    chromatogramOverlay: null,
    selectedExternalF2Id: null,
    selectedExternalF1Id: null,
    process2DBusy: false,
    f1FoldingWarnings: [],
    nusInfo: null,
    autosaveRecovery: null,
    recoveryBusy: false,
    recoveryChecked: !isDesktopNativeRuntime(),
  };
}

export type StudyAction =
  | { readonly type: "patch"; readonly patch: Partial<StudyWorkspaceState> }
  | {
      readonly type: "update";
      readonly updater: (prev: StudyWorkspaceState) => Partial<StudyWorkspaceState>;
    }
  | {
      readonly type: "set_experimental_hrms";
      readonly compoundId: string;
      readonly record: ExperimentalHrmsRecord | null;
    }
  | {
      readonly type: "merge_spectra_by_compound";
      readonly entries: Readonly<Record<string, readonly CompoundSpectrumBadge[]>>;
    }
  | {
      readonly type: "update_cross_peaks_2d";
      readonly updater: (prev: readonly CrossPeak2DItem[]) => readonly CrossPeak2DItem[];
    }
  | { readonly type: "reset_for_new_study" };

export function studyReducer(
  state: StudyWorkspaceState,
  action: StudyAction,
): StudyWorkspaceState {
  switch (action.type) {
    case "patch":
      return { ...state, ...action.patch };
    case "update":
      return { ...state, ...action.updater(state) };
    case "set_experimental_hrms": {
      const next = { ...state.experimentalHrmsByCompound };
      if (action.record === null) {
        delete next[action.compoundId];
      } else {
        next[action.compoundId] = action.record;
      }
      return { ...state, experimentalHrmsByCompound: next };
    }
    case "merge_spectra_by_compound":
      return {
        ...state,
        spectraByCompound: { ...state.spectraByCompound, ...action.entries },
      };
    case "update_cross_peaks_2d":
      return {
        ...state,
        crossPeaks2D: action.updater(state.crossPeaks2D),
      };
    case "reset_for_new_study":
      return {
        ...state,
        unsavedStudySessionId: createUnsavedStudySessionId(),
        studyResetSeq: state.studyResetSeq + 1,
        experimentalHrmsByCompound: {},
        spectraByCompound: {},
        activeSpectrumId: undefined,
        experiments: [],
        multiplets: [],
        assignLinks: [],
        spectrum2D: null,
        nmr2Frame: null,
        crossPeaks2D: [],
        is2DView: false,
        selectedCrossPeak2DId: null,
        hoveredCrossPeak2DId: null,
        requested2DView: null,
        correlationArcs: [],
        joint2DReport: null,
        contourThreshold: 1.0,
        activeMzmlPath: null,
        lastMzmlSummary: null,
        extraInsets: [],
        integralBiases: {},
        chromatogramOverlay: null,
        selectedExternalF2Id: null,
        selectedExternalF1Id: null,
        process2DBusy: false,
        f1FoldingWarnings: [],
        nusInfo: null,
        selection: EMPTY_DRAW_SELECTION,
      };
    default:
      return state;
  }
}

export function buildExperimentalHrmsRecord(args: {
  readonly foundMz: number;
  readonly calcdMz: number;
  readonly adduct?: string;
  readonly source: "manual" | "mzml";
  readonly mzmlPath?: string | null;
  readonly isotopeCosine?: number | null;
}): ExperimentalHrmsRecord | null {
  const deltaPpm = computeHrmsDeltaPpm(args.foundMz, args.calcdMz);
  if (deltaPpm === null) return null;
  const verified = isExperimentalHrmsVerified(args.foundMz, args.calcdMz);
  return {
    foundMz: args.foundMz,
    calcdMz: args.calcdMz,
    adduct: args.adduct?.trim() || "[M+H]+",
    deltaPpm,
    source: args.source,
    verified,
    mzmlPath: args.mzmlPath ?? null,
    isotopeCosine: args.isotopeCosine ?? null,
  };
}

export function useStudyStore() {
  const [state, dispatch] = useReducer(studyReducer, undefined, createInitialStudyWorkspaceState);

  const patchStudy = useCallback((patch: Partial<StudyWorkspaceState>) => {
    dispatch({ type: "patch", patch });
  }, []);

  const updateStudy = useCallback(
    (updater: (prev: StudyWorkspaceState) => Partial<StudyWorkspaceState>) => {
      dispatch({ type: "update", updater });
    },
    [],
  );

  const setExperimentalHrms = useCallback(
    (compoundId: string, record: ExperimentalHrmsRecord | null) => {
      dispatch({ type: "set_experimental_hrms", compoundId, record });
    },
    [],
  );

  const mergeSpectraByCompound = useCallback(
    (entries: Readonly<Record<string, readonly CompoundSpectrumBadge[]>>) => {
      dispatch({ type: "merge_spectra_by_compound", entries });
    },
    [],
  );

  const updateCrossPeaks2D = useCallback(
    (updater: (prev: readonly CrossPeak2DItem[]) => readonly CrossPeak2DItem[]) => {
      dispatch({ type: "update_cross_peaks_2d", updater });
    },
    [],
  );

  const resetStudyWorkspace = useCallback(() => {
    dispatch({ type: "reset_for_new_study" });
  }, []);

  return {
    studyState: state,
    dispatchStudy: dispatch,
    patchStudy,
    updateStudy,
    setExperimentalHrms,
    mergeSpectraByCompound,
    updateCrossPeaks2D,
    resetStudyWorkspace,
  };
}

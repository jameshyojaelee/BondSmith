import { useCallback, useMemo, useReducer } from "react";
import type { DrawToolId } from "../canvas/DrawCanvas";
import type { ExtendedChemistryTool, ToolSelection } from "../components/DrawToolRail";
import type { AppMode } from "../components/TitleBar";
import { readHoverKeysPreference } from "../data/keymaps";
import type { StyleSheetId } from "../data/styles";
import type {
  ArrowKind,
  BondPreset,
  CopyProfileId,
  RingKind,
  ShapeTool,
  StampKind,
} from "../ipc/client";
import { isOsiMobileHost } from "../ipc/osiBridge";

export type ModalKey =
  | "palette"
  | "ai"
  | "export"
  | "guide"
  | "update"
  | "quickInsert"
  | "examples"
  | "stoich"
  | "conformer3d"
  | "tlc"
  | "si"
  | "batchNmr"
  | "helm"
  | "dftGiao"
  | "adductomics"
  | "caseVerify";

export type ModalOpenMap = Readonly<Record<ModalKey, boolean>>;

export interface UiState {
  readonly activeMode: AppMode;
  readonly printPreviewLock: boolean;
  readonly showStudyTree: boolean;
  readonly showInspector: boolean;
  readonly mobileToolsOpen: boolean;
  readonly mobileInspectorOpen: boolean;
  readonly modals: ModalOpenMap;
  readonly quickInsertTab: "name" | "templates";
  readonly hoverKeysEnabled: boolean;
  readonly showWarnings: boolean;
  readonly focusedWarningId: string | null;
  readonly showCipLabels: boolean;
  readonly showAtomNumbers: boolean;
  readonly dropActive: boolean;
  readonly statusMessage: string;
  readonly activeStyleId: StyleSheetId;
  readonly activeTool: DrawToolId;
  readonly bondPreset: BondPreset;
  readonly ringKind: RingKind;
  readonly arrowKind: ArrowKind;
  readonly shapeTool: ShapeTool;
  readonly stampKind: StampKind;
  readonly activeExtendedTool: ExtendedChemistryTool | null;
  readonly activeCopyProfile: CopyProfileId;
  readonly spacePanHeld: boolean;
  readonly mechanismCheckBusy: boolean;
  readonly cliHistory: readonly string[];
}

export const INITIAL_MODALS: ModalOpenMap = {
  palette: false,
  ai: false,
  export: false,
  guide: false,
  update: false,
  quickInsert: false,
  examples: false,
  stoich: false,
  conformer3d: false,
  tlc: false,
  si: false,
  batchNmr: false,
  helm: false,
  dftGiao: false,
  adductomics: false,
  caseVerify: false,
};

export function createInitialUiState(): UiState {
  const mobile = isOsiMobileHost();
  return {
    activeMode: "draw",
    printPreviewLock: false,
    showStudyTree: !mobile,
    showInspector: mobile ? typeof window !== "undefined" && window.innerWidth >= 1024 : true,
    mobileToolsOpen: false,
    mobileInspectorOpen: false,
    modals: INITIAL_MODALS,
    quickInsertTab: "name",
    hoverKeysEnabled: readHoverKeysPreference(),
    showWarnings: true,
    focusedWarningId: null,
    showCipLabels: false,
    showAtomNumbers: false,
    dropActive: false,
    statusMessage: "Ready · hover an atom or bond and press a key",
    activeStyleId: "acs_journal_14_4pt",
    activeTool: "bond",
    bondPreset: "single",
    ringKind: "benzene",
    arrowKind: "straight",
    shapeTool: "callout_box",
    stampKind: "photo_cat_cycle",
    activeExtendedTool: null,
    activeCopyProfile: "universal_mac_pdf14",
    spacePanHeld: false,
    mechanismCheckBusy: false,
    cliHistory: [],
  };
}

export type UiAction =
  | { readonly type: "set_mode"; readonly mode: AppMode }
  | { readonly type: "set_modal"; readonly key: ModalKey; readonly open: boolean }
  | { readonly type: "toggle_modal"; readonly key: ModalKey }
  | { readonly type: "patch"; readonly patch: Partial<Omit<UiState, "modals">> }
  | {
      readonly type: "update";
      readonly updater: (prev: UiState) => Partial<Omit<UiState, "modals">>;
    }
  | { readonly type: "select_tool"; readonly sel: ToolSelection }
  | { readonly type: "set_extended_tool"; readonly tool: ExtendedChemistryTool | null }
  | { readonly type: "push_cli_history"; readonly command: string };

export function uiReducer(state: UiState, action: UiAction): UiState {
  switch (action.type) {
    case "set_mode":
      return state.activeMode === action.mode ? state : { ...state, activeMode: action.mode };
    case "set_modal":
      if (state.modals[action.key] === action.open) return state;
      return {
        ...state,
        modals: { ...state.modals, [action.key]: action.open },
      };
    case "toggle_modal":
      return {
        ...state,
        modals: { ...state.modals, [action.key]: !state.modals[action.key] },
      };
    case "patch":
      return { ...state, ...action.patch };
    case "update":
      return { ...state, ...action.updater(state) };
    case "select_tool": {
      const s = action.sel;
      return {
        ...state,
        activeTool: s.tool,
        bondPreset: s.bondPreset ?? state.bondPreset,
        ringKind: s.ringKind ?? state.ringKind,
        arrowKind: s.arrowKind ?? state.arrowKind,
        shapeTool: s.shapeTool ?? state.shapeTool,
        stampKind: s.stampKind ?? state.stampKind,
        activeExtendedTool: s.extendedTool ?? null,
      };
    }
    case "set_extended_tool":
      return {
        ...state,
        activeExtendedTool: action.tool,
        activeTool:
          action.tool === "polymer_bracket"
            ? "shape"
            : action.tool !== null
              ? "bond"
              : state.activeTool,
      };
    case "push_cli_history": {
      const clean = action.command.trim();
      if (!clean) return state;
      const deduped = state.cliHistory.filter((item) => item !== clean);
      return {
        ...state,
        cliHistory: [...deduped.slice(-29), clean],
      };
    }
    default:
      return state;
  }
}

export function isOtherBlockingModal(modals: ModalOpenMap): boolean {
  return Boolean(
    modals.palette ||
      modals.export ||
      modals.guide ||
      modals.update ||
      modals.examples ||
      modals.conformer3d ||
      modals.stoich ||
      modals.tlc ||
      modals.si ||
      modals.batchNmr ||
      modals.helm ||
      modals.dftGiao ||
      modals.adductomics ||
      modals.caseVerify,
  );
}

export function useUiStore() {
  const [state, dispatch] = useReducer(uiReducer, undefined, createInitialUiState);

  const setMode = useCallback((mode: AppMode) => {
    dispatch({ type: "set_mode", mode });
  }, []);

  const setModal = useCallback((key: ModalKey, open: boolean) => {
    dispatch({ type: "set_modal", key, open });
  }, []);

  const toggleModal = useCallback((key: ModalKey) => {
    dispatch({ type: "toggle_modal", key });
  }, []);

  const patchUi = useCallback((patch: Partial<Omit<UiState, "modals">>) => {
    dispatch({ type: "patch", patch });
  }, []);

  const updateUi = useCallback((updater: (prev: UiState) => Partial<Omit<UiState, "modals">>) => {
    dispatch({ type: "update", updater });
  }, []);

  const selectTool = useCallback((sel: ToolSelection) => {
    dispatch({ type: "select_tool", sel });
  }, []);

  const setExtendedTool = useCallback((tool: ExtendedChemistryTool | null) => {
    dispatch({ type: "set_extended_tool", tool });
  }, []);

  const pushCliHistory = useCallback((command: string) => {
    dispatch({ type: "push_cli_history", command });
  }, []);

  const otherBlockingModalOpen = useMemo(() => isOtherBlockingModal(state.modals), [state.modals]);
  const anyBlockingModalOpen = otherBlockingModalOpen || state.modals.quickInsert;

  return {
    ui: state,
    dispatchUi: dispatch,
    setMode,
    setModal,
    toggleModal,
    patchUi,
    updateUi,
    selectTool,
    setExtendedTool,
    pushCliHistory,
    otherBlockingModalOpen,
    anyBlockingModalOpen,
  };
}

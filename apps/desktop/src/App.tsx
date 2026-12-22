import React, { useCallback, useEffect, useRef, useState } from "react";
import { listen } from "@tauri-apps/api/event";
import { getCurrentWebview } from "@tauri-apps/api/webview";
import { getCurrentWindow } from "@tauri-apps/api/window";
import {
  DrawCanvas,
  EMPTY_DRAW_SELECTION,
  fromSchemeSelection,
  selectionCount,
  toSchemeSelection,
  type DrawCanvasHandle,
  type DrawSelection,
  type DrawToolId,
} from "./canvas/DrawCanvas";
import { SpectraCanvas, type SpectraState } from "./canvas/SpectraCanvas";
import {
  AiAssistantDrawer,
  buildStructureReviewPrompt,
  type PendingAiPrompt,
} from "./components/AiAssistantDrawer";
import { AssignWorkbench } from "./components/AssignWorkbench";
import { CommandPalette } from "./components/CommandPalette";
import { DrawInspector } from "./components/DrawInspector";
import { DrawToolRail, ToolOptionsBar, type ToolSelection } from "./components/DrawToolRail";
import { ExportOptionsModal } from "./components/ExportOptionsModal";
import { GuideBookModal } from "./components/GuideBookModal";
import { SpectraInspector } from "./components/SpectraInspector";
import { StatusBar } from "./components/StatusBar";
import { StudyTree, type SampleStructure } from "./components/StudyTree";
import { TitleBar, type AppMode } from "./components/TitleBar";
import { Toasts, type ToastItem, type ToastKind } from "./components/Toasts";
import { UpdateModal, readAutoCheckUpdates } from "./components/UpdateModal";
import {
  dispatchKeyEvent,
  isEditableElement,
  readHoverKeysPreference,
  saveHoverKeysPreference,
} from "./data/keymaps";
import type { StyleSheetId } from "./data/styles";
import {
  aiUpdateSelection,
  appCheckUpdate,
  appConsumePendingOpenPaths,
  applyDrawAction,
  applyDrawEdit,
  assignCreateLink,
  assignDeleteLink,
  assignListLinks,
  copyToClipboard,
  deleteCompound,
  documentIsDirty,
  drawApplyLintFix,
  drawImportFile,
  drawInsertSmiles,
  drawSmartPaste,
  duplicateCompound,
  exportOpenInFigsmith,
  exportStructureDialog,
  exportStructureWithOptions,
  fetchDisplaySceneBinary,
  fetchSceneJson,
  formulaHydrogenCount,
  getRuntimeStatus,
  getStudyState,
  importBrukerPath,
  isProtonSpectrum,
  isTauriRuntime,
  listDevBmrbFixtures,
  loadSmiles,
  multipletDisplayLabel,
  newCompound,
  openBruker1d,
  openStudyDialog,
  openStudyDocument,
  pickBrukerDialog,
  refreshProperties,
  renameCompound,
  runAutoPhase,
  saveStudyDialog,
  schemeAlign,
  schemeCopySelection,
  schemeInsertTemplate,
  selectCompound,
  setActiveStyle,
  spectraAddIntegralRegion,
  spectraAnalyzeMultiplets,
  spectraCalibrateIntegral,
  spectraDeleteMultiplet,
  spectraDraftExperimental,
  spectraExportFigure,
  spectraGetMultiplets,
  updateSpectraRecipe,
  SCHEME_TEMPLATES,
  type AlignMode,
  type ArrowKind,
  type AssignmentLinkDto,
  type BondPreset,
  type BrukerExperiment,
  type BrukerImport,
  type CompoundPropertiesDto,
  type CompoundSummary,
  type CopyProfileId,
  type DevBmrbFixture,
  type DrawOp,
  type EditReceipt,
  type ExperimentalStyle,
  type ExportFormat,
  type ExportOptionsRequest,
  type MultipletDto,
  type RingKind,
  type RuntimeStatus,
  type SceneJson,
  type SchemeTemplateInfo,
  type ShapeTool,
  type SpectraExportFigureRequest,
  type SpectraLoadedDto,
  type StampKind,
  type StructureWarningDto,
  type StudyState,
  type StylePatch,
  type UpdateInfo,
} from "./ipc/client";
import type { DecodedDisplayScene } from "./ipc/wire";
import { getEphemeralSnapshot, setEphemeralIpcTiming } from "./state/ephemeral";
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

const APP_VERSION_FALLBACK = "0.3.0";

const INITIAL_PROPERTIES: CompoundPropertiesDto = {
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

const INITIAL_SPECTRA_STATE: SpectraState = {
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
  | { readonly kind: "open_dialog" }
  | { readonly kind: "open_path"; readonly path: string }
) & { /** Saved, but the check that nothing is left unsaved did not pass. */ readonly unconfirmed?: boolean };

const fileNameOf = (path: string): string => path.split(/[\\/]/).pop() || path;

const STUDY_EXTENSIONS = /\.(chem|chemz)$/i;
const STRUCTURE_IMPORT_EXTENSIONS = /\.(png|pdf|svg|mol|sdf|cdxml|json)$/i;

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

function spectraPatchFromLoaded(loaded: SpectraLoadedDto, prev: SpectraState): SpectraState {
  return {
    ...prev,
    loadedFolder: loaded.loaded_path,
    nucleus: loaded.nucleus,
    spectrometerMhz: loaded.spectrometer_mhz,
    pulprog: loaded.pulprog,
    solventName: loaded.solvent || prev.solventName,
    solventRefPpm: loaded.solvent_ref_ppm,
    solventRefMatched: loaded.solvent_ref_matched,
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
    zfFactor: loaded.zf_factor ?? 2,
    manualShiftDeltaPpm: loaded.manual_shift_delta_ppm ?? 0.0,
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

export const App: React.FC = () => {
  const [activeMode, setActiveMode] = useState<AppMode>("draw");
  const [printPreviewLock, setPrintPreviewLock] = useState<boolean>(false);
  const [showStudyTree, setShowStudyTree] = useState<boolean>(true);
  const [showInspector, setShowInspector] = useState<boolean>(true);
  const [paletteOpen, setPaletteOpen] = useState<boolean>(false);
  const [aiOpen, setAiOpen] = useState<boolean>(false);
  const [exportOpen, setExportOpen] = useState<boolean>(false);
  const [guideOpen, setGuideOpen] = useState<boolean>(false);
  const [updateOpen, setUpdateOpen] = useState<boolean>(false);
  const [updateInfo, setUpdateInfo] = useState<UpdateInfo | null>(null);
  const [pendingLeave, setPendingLeave] = useState<PendingLeave | null>(null);
  const [dirty, setDirty] = useState<boolean>(false);
  const [hoverKeysEnabled, setHoverKeysEnabled] = useState<boolean>(readHoverKeysPreference);
  const [showWarnings, setShowWarnings] = useState<boolean>(true);
  const [focusedWarningId, setFocusedWarningId] = useState<string | null>(null);
  const [pendingAiPrompt, setPendingAiPrompt] = useState<PendingAiPrompt | null>(null);

  const [themePreference, setThemePreference] = useState<ThemePreference>(readThemePreference);
  const [theme, setTheme] = useState<ResolvedTheme>(() => resolveTheme(readThemePreference()));

  const [activeStyleId, setActiveStyleId] = useState<StyleSheetId>("acs_journal_14_4pt");
  const [activeTool, setActiveTool] = useState<DrawToolId>("bond");
  const [bondPreset, setBondPreset] = useState<BondPreset>("single");
  const [ringKind, setRingKind] = useState<RingKind>("benzene");
  const [arrowKind, setArrowKind] = useState<ArrowKind>("straight");
  const [shapeTool, setShapeTool] = useState<ShapeTool>("callout_box");
  const [stampKind, setStampKind] = useState<StampKind>("photo_cat_cycle");
  const [sceneJson, setSceneJson] = useState<SceneJson | null>(null);
  const pasteCountRef = useRef<number>(0);
  const [activeCopyProfile, setActiveCopyProfile] = useState<CopyProfileId>("universal_mac_pdf14");
  const [spacePanHeld, setSpacePanHeld] = useState<boolean>(false);
  const [selection, setSelection] = useState<DrawSelection>(EMPTY_SELECTION);

  const [scene, setScene] = useState<DecodedDisplayScene | null>(null);
  const [properties, setProperties] = useState<CompoundPropertiesDto>(INITIAL_PROPERTIES);
  const [atomCount, setAtomCount] = useState<number>(13);
  const [study, setStudy] = useState<StudyState | null>(null);
  const [spectra, setSpectra] = useState<SpectraState>(INITIAL_SPECTRA_STATE);
  const [multiplets, setMultiplets] = useState<readonly MultipletDto[]>([]);
  const [assignLinks, setAssignLinks] = useState<readonly AssignmentLinkDto[]>([]);
  const [experiments, setExperiments] = useState<readonly BrukerExperiment[]>([]);
  const [devFixtures, setDevFixtures] = useState<readonly DevBmrbFixture[]>([]);
  const [runtimeStatus, setRuntimeStatus] = useState<RuntimeStatus | null>(null);
  const [dropActive, setDropActive] = useState<boolean>(false);

  const [statusMessage, setStatusMessage] = useState<string>("Ready · hover an atom or bond and press a key");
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
  const allowCloseRef = useRef<boolean>(false);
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
  const autoLoadedRef = useRef<boolean>(false);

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
    setAiOpen(true);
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
    const [m, l] = await Promise.all([spectraGetMultiplets(), assignListLinks()]);
    setMultiplets(m);
    setAssignLinks(l);
  }, []);

  const applyStudy = useCallback(
    (next: StudyState, syncSpectra = false) => {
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
      if (syncSpectra && next.spectra !== undefined) {
        if (next.spectra) {
          setSpectra((prev) => spectraPatchFromLoaded(next.spectra!, prev));
        } else {
          setSpectra((prev) => ({
            ...INITIAL_SPECTRA_STATE,
            recipeVersion: prev.recipeVersion + 1,
          }));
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

  useEffect(() => {
    void getRuntimeStatus().then((status) => {
      setRuntimeStatus(status);
      if (status.linux_guard.notice) setStatusMessage(status.linux_guard.notice);
    });
    void listDevBmrbFixtures().then(setDevFixtures);
    void refreshScene("acs_journal_14_4pt");
    void getStudyState().then((st) => {
      if (st) applyStudy(st, true);
    });
    void documentIsDirty().then((d) => {
      if (d) setDirty(true);
    });
    if (isTauriRuntime()) scheduleRdkitRefresh();
  }, [applyStudy, refreshScene, scheduleRdkitRefresh]);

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
  const canLeave = useCallback(
    async (leave: PendingLeave): Promise<boolean> => {
      if (!(await settleDrafts())) return false;
      // The engine can be dirty before React hears about it, so ask it too.
      if (!dirtyRef.current && !(await documentIsDirty())) return true;
      setPendingLeave(leave);
      return false;
    },
    [settleDrafts],
  );

  // Non-blocking in-app unsaved-changes close guard on native window close
  useEffect(() => {
    if (!isTauriRuntime()) return;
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

  useEffect(() => {
    if (!pendingLeave) return;
    const onKey = (e: KeyboardEvent): void => {
      // Keep canvas shortcuts (Delete, Space-pan, tool keys) from reaching the drawing behind the
      // prompt. Native Enter / Space / Tab behaviour on the focused button is unaffected.
      e.stopPropagation();
      if (e.key === "Escape") {
        e.preventDefault();
        setPendingLeave(null);
      }
    };
    window.addEventListener("keydown", onKey, true);
    return () => window.removeEventListener("keydown", onKey, true);
  }, [pendingLeave]);

  const appVersion = runtimeStatus?.version ?? APP_VERSION_FALLBACK;
  const appVersionRef = useRef<string>(appVersion);
  appVersionRef.current = appVersion;

  useEffect(() => {
    if (!isTauriRuntime() || !readAutoCheckUpdates()) return;
    let cancelled = false;
    const timer = window.setTimeout(() => {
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
  }, []);

  const openUpdates = useCallback(() => {
    setUpdateOpen(true);
    void appCheckUpdate(appVersionRef.current).then(setUpdateInfo).catch(() => undefined);
  }, []);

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
      await syncAfterChange();
    },
    [syncAfterChange],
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
      const edit = applyEdit(op);
      pendingEditsRef.current.add(edit);
      void edit.finally(() => pendingEditsRef.current.delete(edit));
      return edit;
    },
    [applyEdit],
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
    async (patch: StylePatch) => {
      const sel = currentSelection();
      if (selectionCount(sel) === 0) {
        toast("info", "Select an atom, bond, arrow, text box, frame or stamp first");
        return;
      }
      await runEdit({ op: "set_style", selection: toSchemeSelection(sel), patch });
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
        if (okToast) toast("ok", okToast);
      } catch (err) {
        toast("error", errorText(err));
      }
    },
    [afterEdit, toast],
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
    await runAction("structure.clear", undefined, "Canvas cleared · ⌘Z to undo");
    drawRef.current?.clearSelection();
    setSelection(EMPTY_SELECTION);
  }, [runAction]);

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
          drawRef.current?.clearSelection();
          setSelection(EMPTY_SELECTION);
          await syncAfterChange();
          drawRef.current?.fitCamera();
          toast("ok", `Loaded ${nextProps.formula} · 2D coordinates by CoordGen`);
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
    [afterEdit, syncAfterChange, toast],
  );

  // ------------------------------------------------------------------ compounds
  const studyCall = useCallback(
    async (fn: () => Promise<StudyState>, okText: (s: StudyState) => string, markDirty = true) => {
      try {
        const next = await fn();
        pasteCountRef.current = 0;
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
    [applyStudy, refreshScene, scheduleRdkitRefresh, toast],
  );

  const handleNewCompound = useCallback(() => {
    setActiveMode("draw");
    void studyCall(newCompound, (s) => {
      const c = s.compounds.find((x) => x.active);
      return `${c?.label ?? "New compound"} · blank canvas ready`;
    });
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
      setActiveMode("draw");
      let createdId: string | null = null;
      try {
        const created = await newCompound();
        createdId = created.active_id;
        await loadSmiles(sample.smiles);
        const renamed = await renameCompound(createdId, sample.label);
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
    [applyStudy, refreshScene, scheduleRdkitRefresh, toast],
  );

  const handleInsertScheme = useCallback(
    async (templateId: SchemeTemplateInfo["id"]) => {
      setActiveMode("draw");
      const info = SCHEME_TEMPLATES.find((t) => t.id === templateId);
      try {
        const st = await schemeInsertTemplate(templateId);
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
    [applyStudy, refreshScene, scheduleRdkitRefresh, toast],
  );

  // ------------------------------------------------------------------ files & export
  const handleSave = useCallback(
    async (saveAs: boolean): Promise<boolean> => {
      if (!(await settleDrafts())) return false;
      try {
        const outcome = await saveStudyDialog(saveAs);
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

  const openStudyFromDialog = useCallback(async () => {
    try {
      const outcome = await openStudyDialog();
      if (outcome.cancelled) {
        setStatusMessage(outcome.message);
        return;
      }
      if (outcome.result) {
        applyStudy(outcome.result, true);
        setActiveStyleId(outcome.result.properties.active_style_id);
        activeStyleRef.current = outcome.result.properties.active_style_id;
      }
      setDirty(false);
      setActiveMode("draw");
      drawRef.current?.clearSelection();
      await refreshScene();
      drawRef.current?.fitCamera();
      scheduleRdkitRefresh();
      toast("ok", outcome.message);
    } catch (err) {
      toast("error", `Open failed: ${errorText(err)}`);
    }
  }, [applyStudy, refreshScene, scheduleRdkitRefresh, toast]);

  const openStudyFromPath = useCallback(
    async (path: string) => {
      try {
        await openStudyDocument(path);
        const st = await getStudyState();
        if (st) applyStudy(st, true);
        setDirty(false);
        setActiveMode("draw");
        drawRef.current?.clearSelection();
        await refreshScene();
        drawRef.current?.fitCamera();
        scheduleRdkitRefresh();
        toast("ok", `Opened ${fileNameOf(path)}`);
      } catch (err) {
        toast("error", `Open failed: ${errorText(err)}`);
      }
    },
    [applyStudy, refreshScene, scheduleRdkitRefresh, toast],
  );

  const proceedWithLeave = useCallback(
    async (leave: PendingLeave) => {
      setPendingLeave(null);
      if (leave.kind === "open_dialog") {
        await openStudyFromDialog();
      } else if (leave.kind === "open_path") {
        await openStudyFromPath(leave.path);
      } else if (isTauriRuntime()) {
        allowCloseRef.current = true;
        try {
          await getCurrentWindow().destroy();
        } catch (err) {
          allowCloseRef.current = false;
          toast("error", `Could not close the window: ${errorText(err)}`);
        }
      }
    },
    [openStudyFromDialog, openStudyFromPath, toast],
  );

  /** Opening replaces every compound and the undo history, so ask first when work is unsaved. */
  const requestOpen = useCallback(
    async (leave: PendingLeave) => {
      if (await canLeave(leave)) await proceedWithLeave(leave);
    },
    [canLeave, proceedWithLeave],
  );

  const handleConfirmSaveAndLeave = useCallback(async () => {
    if (!pendingLeave) return;
    if (!(await handleSave(false))) return;
    // Something changed after the file was written, or the check failed: keep asking.
    if (await documentIsDirty()) {
      setPendingLeave((cur) => cur && { ...cur, unconfirmed: true });
      return;
    }
    await proceedWithLeave(pendingLeave);
  }, [handleSave, pendingLeave, proceedWithLeave]);

  const handleOpen = useCallback(() => requestOpen({ kind: "open_dialog" }), [requestOpen]);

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
    async (req: ExportOptionsRequest) => {
      try {
        const receipt = await exportStructureWithOptions(req);
        toast(receipt.ok ? "ok" : "error", receipt.message);
      } catch (err) {
        toast("error", `Export failed: ${errorText(err)}`);
      }
    },
    [toast],
  );

  const handleOpenInFigsmith = useCallback(async () => {
    try {
      const receipt = await exportOpenInFigsmith();
      toast(receipt.ok ? "ok" : "info", receipt.message);
    } catch (err) {
      toast("error", `FigSmith hand-off failed: ${errorText(err)}`);
    }
  }, [toast]);

  const handleCopyProfile = useCallback(
    async (profile: CopyProfileId) => {
      setActiveCopyProfile(profile);
      try {
        const receipt = await copyToClipboard(profile);
        toast("ok", `${receipt.message} (${receipt.elapsed_ms.toFixed(1)} ms)`);
      } catch (err) {
        toast("error", `Copy failed: ${errorText(err)}`);
      }
    },
    [toast],
  );

  // ------------------------------------------------------------------ spectra & multiplets & assign
  const applyLoaded = useCallback(
    (loaded: SpectraLoadedDto, markDirty = true) => {
      setSpectra((prev) => spectraPatchFromLoaded(loaded, prev));
      if (markDirty) setDirty(true);
      setActiveMode("spectra");
      void refreshMultipletsAndLinks();
    },
    [refreshMultipletsAndLinks],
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

  // Entering Spectra or Assign with nothing loaded opens the first built-in BMRB sample (when bundled).
  useEffect(() => {
    if ((activeMode !== "spectra" && activeMode !== "assign") || spectra.loadedFolder || autoLoadedRef.current) return;
    const first = devFixtures[0];
    if (!first) return;
    autoLoadedRef.current = true;
    void openBruker1d(first.path)
      .then((loaded) => {
        setSpectra((prev) => spectraPatchFromLoaded(loaded, prev));
        void refreshMultipletsAndLinks();
      })
      .catch(() => undefined);
  }, [activeMode, devFixtures, refreshMultipletsAndLinks, spectra.loadedFolder]);

  useEffect(() => {
    if (activeMode === "assign") {
      void refreshMultipletsAndLinks();
    }
  }, [activeMode, refreshMultipletsAndLinks]);

  const handleCommitPhase = useCallback(
    async (ph0Deg: number, ph1Deg: number) => {
      const updated = await updateSpectraRecipe({ ph0_deg: ph0Deg, ph1_deg: ph1Deg });
      if (updated) {
        setDirty(true);
        setSpectra((prev) => ({
          ...prev,
          ph0Deg: updated.ph0_deg,
          ph1Deg: updated.ph1_deg,
          recipeVersion: prev.recipeVersion + 1,
        }));
        void refreshMultipletsAndLinks();
      }
    },
    [refreshMultipletsAndLinks],
  );

  const handleToggleBaseline = useCallback(
    async (enabled: boolean) => {
      setSpectra((prev) => ({ ...prev, arplsEnabled: enabled }));
      const updated = await updateSpectraRecipe({ arpls_enabled: enabled });
      if (updated) {
        setDirty(true);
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
    [refreshMultipletsAndLinks],
  );

  const handleCommitLambda = useCallback(
    async (log10Lambda: number) => {
      setSpectra((prev) => ({ ...prev, arplsLog10Lambda: log10Lambda }));
      const updated = await updateSpectraRecipe({ arpls_log10_lambda: log10Lambda });
      if (updated) {
        setDirty(true);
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
    [refreshMultipletsAndLinks],
  );

  const handleAutoPhase = useCallback(async () => {
    try {
      const res = await runAutoPhase();
      setDirty(true);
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
  }, [refreshMultipletsAndLinks, toast]);

  const handleSolventLockRef = useCallback(async () => {
    const updated = await updateSpectraRecipe({ auto_reference: true });
    if (updated) {
      setDirty(true);
      setSpectra((prev) => ({
        ...prev,
        solventName: updated.solvent || prev.solventName,
        solventRefPpm: updated.solvent_ref_ppm,
        solventRefMatched: updated.solvent_ref_matched,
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
  }, [refreshMultipletsAndLinks, toast]);

  const handleManualReference = useCallback(
    async (deltaPpm: number) => {
      const nextDelta = spectraRef.current.manualShiftDeltaPpm + deltaPpm;
      const updated = await updateSpectraRecipe({ manual_shift_delta_ppm: nextDelta });
      if (updated) {
        setDirty(true);
        setSpectra((prev) => ({
          ...prev,
          ppmLeft: updated.ppm_left,
          ppmRight: updated.ppm_right,
          fullPpmLeft: updated.ppm_left,
          fullPpmRight: updated.ppm_right,
          manualShiftDeltaPpm: updated.manual_shift_delta_ppm ?? nextDelta,
          recipeVersion: prev.recipeVersion + 1,
        }));
        void refreshMultipletsAndLinks();
      }
      toast("ok", `Manual shift reference applied (Δ ${deltaPpm >= 0 ? "+" : ""}${deltaPpm.toFixed(3)} ppm)`);
    },
    [refreshMultipletsAndLinks, toast],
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
        const list = await spectraAnalyzeMultiplets(resolvedH);
        setMultiplets(list);
        const freshLinks = await assignListLinks();
        setAssignLinks(freshLinks);
        setDirty(true);
        toast("ok", `Picked ${list.length} multiplet${list.length === 1 ? "" : "s"}`);
      } catch (err) {
        toast("error", `Multiplet analysis failed: ${errorText(err)}`);
      }
    },
    [toast],
  );

  const handleAddIntegralRegion = useCallback(
    async (ppmHigh: number, ppmLow: number) => {
      try {
        const list = await spectraAddIntegralRegion(ppmHigh, ppmLow);
        setMultiplets(list);
        setDirty(true);
        toast("ok", `Added integral ${ppmHigh.toFixed(2)}–${ppmLow.toFixed(2)} ppm`);
      } catch (err) {
        toast("error", errorText(err));
      }
    },
    [toast],
  );

  const handleDeleteMultiplet = useCallback(
    async (id: string) => {
      try {
        const m = multipletsRef.current.find((item) => item.id === id);
        const label = m ? multipletDisplayLabel(m) : id;
        const list = await spectraDeleteMultiplet(id);
        setMultiplets(list);
        const freshLinks = await assignListLinks();
        setAssignLinks(freshLinks);
        setDirty(true);
        toast("info", `Deleted multiplet ${label}`);
      } catch (err) {
        toast("error", errorText(err));
      }
    },
    [toast],
  );

  const handleCalibrateIntegral = useCallback(
    async (id: string, referenceH: number) => {
      try {
        const m = multipletsRef.current.find((item) => item.id === id);
        const label = m ? multipletDisplayLabel(m) : id;
        const list = await spectraCalibrateIntegral(id, referenceH);
        setMultiplets(list);
        setDirty(true);
        toast("ok", `Calibrated ${label} = ${referenceH.toFixed(1)} H`);
      } catch (err) {
        toast("error", errorText(err));
      }
    },
    [toast],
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

  // ------------------------------------------------------------------ tools
  const selectTool = useCallback((sel: ToolSelection) => {
    setActiveTool(sel.tool);
    if (sel.bondPreset) setBondPreset(sel.bondPreset);
    if (sel.ringKind) setRingKind(sel.ringKind);
    if (sel.arrowKind) setArrowKind(sel.arrowKind);
    if (sel.shapeTool) setShapeTool(sel.shapeTool);
    if (sel.stampKind) setStampKind(sel.stampKind);
  }, []);

  // ------------------------------------------------------------------ action router
  const executeAction = useCallback(
    async (action: string, targetId?: string, fromHoverKey = false) => {
      switch (action) {
        case "mode.draw":
          setActiveMode("draw");
          return;
        case "mode.spectra":
          setActiveMode("spectra");
          return;
        case "mode.assign_si":
          setActiveMode("assign");
          return;
        case "ui.command_palette":
          setPaletteOpen((v) => !v);
          return;
        case "ui.toggle_ai":
          setAiOpen((v) => !v);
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
          setShowStudyTree((v) => !v);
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
          setSpectra((p) => ({
            ...p,
            integrateActive: !p.integrateActive,
            boxZoomActive: false,
            manualRefActive: false,
            activeHud: "none",
          }));
          return;
        case "spectra.full_spectrum":
          handleFullSpectrum();
          return;
        case "spectra.fit_height":
          setSpectra((p) => ({ ...p, yScale: 1.0 }));
          return;
        case "spectra.scale_up":
          setSpectra((p) => ({ ...p, yScale: Math.min(64, p.yScale * 1.25) }));
          return;
        case "spectra.scale_down":
          setSpectra((p) => ({ ...p, yScale: Math.max(0.15, p.yScale / 1.25) }));
          return;
        case "spectra.box_zoom":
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
      clearCanvas,
      copySelectionToCanvas,
      duplicateSelection,
      handleAnalyzeMultiplets,
      handleAutoPhase,
      handleCopyProfile,
      handleExport,
      handleFullSpectrum,
      handleNewCompound,
      handleOpen,
      handleOpenInFigsmith,
      handleSave,
      handleSmartPaste,
      handleSolventLockRef,
      handleToggleTheme,
      handleToggleWarnings,
      handleAskAiAboutWarning,
      openUpdates,
      runAction,
      selectTool,
    ],
  );

  // ------------------------------------------------------------------ keyboard
  useEffect(() => {
    const onKeyDown = (e: KeyboardEvent): void => {
      const target = e.target as HTMLElement | null;
      const inField =
        target?.tagName === "INPUT" || target?.tagName === "TEXTAREA" || target?.isContentEditable === true;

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
  }, [activeMode, deleteSelection, executeAction, selectTool]);

  // ------------------------------------------------------------------ native menu
  const menuRef = useRef<(id: string) => void>(() => undefined);
  menuRef.current = (id: string): void => {
    switch (id) {
      case "view.mode_draw":
        setActiveMode("draw");
        break;
      case "view.mode_spectra":
        setActiveMode("spectra");
        break;
      case "view.mode_assign":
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
        setActiveMode("draw");
        void clearCanvas();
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
        void handlePickBruker(true);
        break;
      case "file.import_bruker_file":
        void handlePickBruker(false);
        break;
      default:
        break;
    }
  };

  useEffect(() => {
    if (!isTauriRuntime()) return;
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

  const liveEventRef = useRef<(kind: "updates" | "ai" | "scene") => void>(() => undefined);
  liveEventRef.current = (kind): void => {
    if (kind === "updates") {
      openUpdates();
    } else if (kind === "ai") {
      setAiOpen((v) => !v);
    } else {
      setActiveMode("draw");
      drawRef.current?.clearSelection();
      void syncAfterChange().then(() => toast("info", "Canvas updated by MCP client · Undo with ⌘Z"));
    }
  };

  useEffect(() => {
    if (!isTauriRuntime()) return;
    let disposed = false;
    const unlisteners: Array<() => void> = [];
    const subscribe = (event: string, kind: "updates" | "ai" | "scene"): void => {
      void listen(event, () => liveEventRef.current(kind))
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
    const studyPath = paths.find((p) => STUDY_EXTENSIONS.test(p));
    if (studyPath) {
      void requestOpen({ kind: "open_path", path: studyPath });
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

    toast("info", "Importing NMR data…");
    void (async () => {
      const collected: BrukerExperiment[] = [];
      let lastImported: BrukerImport | null = null;
      for (const p of paths) {
        try {
          const imp = await importBrukerPath(p);
          lastImported = imp;
          for (const exp of imp.experiments ?? []) {
            if (!collected.some((c) => c.path === exp.path)) collected.push(exp);
          }
        } catch (err) {
          if (paths.length === 1) {
            toast("error", errorText(err));
            return;
          }
        }
      }
      if (lastImported) {
        applyImport({ ...lastImported, experiments: collected.length > 0 ? collected : lastImported.experiments });
      } else {
        toast("error", "No supported structure or NMR file found in dropped items");
      }
    })();
  };

  // Consume pending OS-launched open-file paths & listen for future Finder double-clicks
  useEffect(() => {
    if (!isTauriRuntime()) return;
    let disposed = false;
    let unlisten: (() => void) | null = null;
    void appConsumePendingOpenPaths().then((paths) => {
      if (!disposed && paths.length > 0) dropRef.current(paths);
    });
    void listen<string[]>("bondsmith://open-files", (event) => {
      if (Array.isArray(event.payload) && event.payload.length > 0) {
        dropRef.current(event.payload);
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
  }, []);

  useEffect(() => {
    if (!isTauriRuntime()) return;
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
  }, []);

  const activeCompound = study?.compounds.find((c) => c.active);
  const studyName = study?.document_name ?? "Untitled Study.chemz";

  const handleOpenSmilesInsert = useCallback(() => {
    setShowInspector(true);
    window.setTimeout(() => smilesInputRef.current?.focus(), 40);
  }, []);

  const handleUpdateSpectra = useCallback((patch: Partial<SpectraState>) => {
    setSpectra((prev) => ({ ...prev, ...patch }));
  }, []);

  const handleLoadBrukerFolder = useCallback(
    (p: string) => {
      void (devFixturesRef.current.some((f) => f.path === p) ? handleLoadFixture(p) : handleImportPath(p));
    },
    [handleImportPath, handleLoadFixture],
  );

  const handlePickBrukerFolder = useCallback(() => {
    void handlePickBruker(true);
  }, [handlePickBruker]);

  const handlePickBrukerFile = useCallback(() => {
    void handlePickBruker(false);
  }, [handlePickBruker]);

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
      void handleExportSpectraFigure(req);
    },
    [handleExportSpectraFigure],
  );

  const handleSelectExperimentClick = useCallback(
    (exp: BrukerExperiment) => {
      void handleSelectExperiment(exp);
    },
    [handleSelectExperiment],
  );

  return (
    <div className="app-shell">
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
        onChangeMode={setActiveMode}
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
        aiOpen={aiOpen}
        onToggleAi={() => setAiOpen((v) => !v)}
        updateVersion={updateInfo?.update_available === true ? updateInfo.latest_version : null}
        onOpenUpdate={openUpdates}
      />

      <main className="workspace-body">
        {showStudyTree && (
          <StudyTree
            studyName={studyName}
            compounds={study?.compounds ?? []}
            samples={SAMPLE_STRUCTURES}
            onNewCompound={handleNewCompound}
            onSelectCompound={handleSelectCompound}
            onRenameCompound={handleRenameCompound}
            onDuplicateCompound={handleDuplicateCompound}
            onDeleteCompound={handleDeleteCompound}
            onInsertSample={(s) => void handleInsertSample(s)}
            onInsertScheme={(id) => void handleInsertScheme(id)}
          />
        )}

        {activeMode === "draw" && (
          <DrawToolRail
            activeTool={activeTool}
            bondPreset={bondPreset}
            ringKind={ringKind}
            onSelectTool={selectTool}
            onRunCleanup={() => void executeAction("structure.cleanup_2d")}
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
              />
            </>
          )}

          {activeMode === "spectra" && (
            <SpectraCanvas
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
              onManualReference={(delta) => void handleManualReference(delta)}
              onAnalyzeMultiplets={handleAutoPickMultiplets}
              onAddIntegralRegion={(hi, lo) => void handleAddIntegralRegion(hi, lo)}
              onCalibrateIntegral={handleCalibrateIntegralClick}
              onFullSpectrum={handleFullSpectrum}
              onPickBrukerFolder={handlePickBrukerFolder}
              onPickBrukerFile={handlePickBrukerFile}
            />
          )}

          {activeMode === "assign" && (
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
            />
          )}
        </section>

        {showInspector && activeMode === "draw" && (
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
            onStyle={(patch) => void styleSelection(patch)}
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
          />
        )}

        {showInspector && activeMode === "spectra" && (
          <SpectraInspector
            state={spectra}
            multiplets={multiplets}
            devFixtures={devFixtures}
            onUpdateState={handleUpdateSpectra}
            onToggleBaseline={handleToggleBaselineClick}
            onAutoPhase={handleAutoPhaseClick}
            onSolventLockRef={handleSolventLockRefClick}
            onAnalyzeMultiplets={handleAnalyzeMultipletsClick}
            onDeleteMultiplet={handleDeleteMultipletClick}
            onCalibrateIntegral={handleCalibrateIntegralClick}
            onCopyExperimental={handleCopyExperimentalClick}
            onExportFigure={handleExportSpectraFigureClick}
            onLoadBrukerFolder={handleLoadBrukerFolder}
            onPickBrukerFolder={handlePickBrukerFolder}
            onPickBrukerFile={handlePickBrukerFile}
            experiments={experiments}
            onSelectExperiment={handleSelectExperimentClick}
          />
        )}
      </main>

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
      />

      {dropActive && (
        <div className="app-drop-overlay" aria-hidden="true">
          <div className="app-drop-card">
            <strong>Drop to open or import</strong>
            <span>.chemz / .mol / .sdf / .cdxml / .json / .svg / .pdf / .png · or Bruker 1D NMR folder / .zip</span>
          </div>
        </div>
      )}

      <Toasts
        toasts={toasts}
        rightOffset={aiOpen ? 416 : 16}
      />

      <CommandPalette
        open={paletteOpen}
        onClose={() => setPaletteOpen(false)}
        onExecute={(action) => void executeAction(action, getEphemeralSnapshot().hoveredHit?.id)}
      />

      <ExportOptionsModal
        open={exportOpen}
        onClose={() => setExportOpen(false)}
        onExport={handleExportWithOptions}
        onOpenInFigsmith={handleOpenInFigsmith}
      />

      <GuideBookModal
        open={guideOpen}
        theme={theme}
        onClose={() => setGuideOpen(false)}
        onToast={toast}
      />

      {pendingLeave && (
        <div className="palette-backdrop export-backdrop" onClick={() => setPendingLeave(null)}>
          <div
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
                onClick={() => setPendingLeave(null)}
                aria-label={pendingLeave.kind === "close" ? "Cancel close" : "Cancel open"}
                title="Cancel (Esc)"
              >
                ×
              </button>
            </header>
            <p id="unsaved-changes-body" className="close-confirm-body">
              You have unsaved changes in <strong>{studyName}</strong>. Do you want to save your study before{" "}
              {pendingLeave.kind === "close" ? (
                "closing"
              ) : pendingLeave.kind === "open_path" ? (
                <>
                  opening <strong>{fileNameOf(pendingLeave.path)}</strong>
                </>
              ) : (
                "opening another one"
              )}
              ?
            </p>
            {pendingLeave.unconfirmed && (
              <p role="alert" className="close-confirm-body">
                Could not confirm that every change was saved, so this study is still open. Try again, or discard to
                continue anyway.
              </p>
            )}
            <div className="close-confirm-actions">
              <button type="button" className="secondary-btn" onClick={() => setPendingLeave(null)}>
                Cancel
              </button>
              <button
                type="button"
                className="secondary-btn danger"
                onClick={() => void proceedWithLeave(pendingLeave)}
              >
                {pendingLeave.kind === "close" ? "Discard & Quit" : "Discard & Open"}
              </button>
              <button
                type="button"
                className="primary-btn"
                autoFocus
                onClick={() => void handleConfirmSaveAndLeave()}
              >
                {pendingLeave.kind === "close" ? "Save & Close" : "Save & Open"}
              </button>
            </div>
          </div>
        </div>
      )}

      <AiAssistantDrawer
        open={aiOpen}
        onClose={() => setAiOpen(false)}
        activeCompoundId={study?.active_id ?? null}
        appVersion={appVersion}
        updateAvailable={updateInfo?.update_available === true}
        onSceneChanged={async () => {
          setActiveMode("draw");
          drawRef.current?.clearSelection();
          await syncAfterChange();
        }}
        onUndoAiEdit={() => runAction("history.undo", undefined, "Undid AI edit")}
        onOpenUpdates={openUpdates}
        onToast={toast}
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
      />

      <UpdateModal
        open={updateOpen}
        onClose={() => setUpdateOpen(false)}
        currentVersion={appVersion}
        info={updateInfo}
        onInfo={setUpdateInfo}
        onToast={toast}
      />
    </div>
  );
};

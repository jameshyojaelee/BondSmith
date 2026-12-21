import React, { useCallback, useEffect, useRef, useState } from "react";
import { listen } from "@tauri-apps/api/event";
import { getCurrentWebview } from "@tauri-apps/api/webview";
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
import type { SchedulerTelemetry } from "./canvas/scheduler";
import { AiAssistantDrawer } from "./components/AiAssistantDrawer";
import { AssignPreview } from "./components/AssignPreview";
import { CommandPalette } from "./components/CommandPalette";
import { DrawInspector } from "./components/DrawInspector";
import { DrawToolRail, ToolOptionsBar, type ToolSelection } from "./components/DrawToolRail";
import { SpectraInspector } from "./components/SpectraInspector";
import { StatusBar } from "./components/StatusBar";
import { StudyTree, type SampleStructure } from "./components/StudyTree";
import { TitleBar, type AppMode } from "./components/TitleBar";
import { Toasts, type ToastItem, type ToastKind } from "./components/Toasts";
import { UpdateModal, readAutoCheckUpdates } from "./components/UpdateModal";
import { dispatchKeyEvent, isEditableElement } from "./data/keymaps";
import type { StyleSheetId } from "./data/styles";
import {
  appCheckUpdate,
  applyDrawAction,
  applyDrawEdit,
  copyToClipboard,
  deleteCompound,
  duplicateCompound,
  exportStructureDialog,
  fetchDisplaySceneBinary,
  getRuntimeStatus,
  getStudyState,
  importBrukerPath,
  isTauriRuntime,
  listDevBmrbFixtures,
  loadSmiles,
  newCompound,
  openBruker1d,
  openStudyDialog,
  openStudyDocument,
  pickBrukerDialog,
  fetchSceneJson,
  refreshProperties,
  renameCompound,
  runAutoPhase,
  saveStudyDialog,
  schemeAlign,
  schemeCopySelection,
  schemeInsertTemplate,
  selectCompound,
  setActiveStyle,
  updateSpectraRecipe,
  SCHEME_TEMPLATES,
  type AlignMode,
  type ArrowKind,
  type BondPreset,
  type BrukerExperiment,
  type BrukerImport,
  type CompoundPropertiesDto,
  type CompoundSummary,
  type CopyProfileId,
  type DevBmrbFixture,
  type DrawOp,
  type EditReceipt,
  type ExportFormat,
  type RingKind,
  type RuntimeStatus,
  type SceneJson,
  type SchemeTemplateInfo,
  type ShapeTool,
  type SpectraLoadedDto,
  type StampKind,
  type StudyState,
  type StylePatch,
  type UpdateInfo,
} from "./ipc/client";
import type { DecodedDisplayScene, DecodedHitEntry } from "./ipc/wire";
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

/** Shown until `get_runtime_status` reports the real `CARGO_PKG_VERSION`. */
const APP_VERSION_FALLBACK = "0.2.0";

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
  activeHud: "none",
  loadedFolder: null,
  recipeVersion: 0,
};

const IDLE_TELEMETRY: SchedulerTelemetry = {
  hz: 0,
  idle: true,
  lastRenderMs: 0,
  totalFrames: 0,
};

const EMPTY_SELECTION: DrawSelection = EMPTY_DRAW_SELECTION;
/** Edits after which the current selection stays live (move, restyle, align, ring shading). */
const KEEP_SELECTION_OPS = new Set<DrawOp["op"]>([
  "move_atoms",
  "move_selection",
  "set_style",
  "align_selection",
  "shade_ring",
]);
/** Edits whose freshly created objects become the new selection (duplicates, pastes, new scheme objects). */
const SELECT_CREATED_OPS = new Set<DrawOp["op"]>([
  "duplicate_selection",
  "paste_fragment",
  "add_arrow",
  "add_text_box",
  "add_shape",
  "add_stamp",
]);
const STUDY_EXTENSIONS = /\.(chem|chemz)$/i;

function errorText(err: unknown): string {
  if (err instanceof Error) return err.message;
  return String(err);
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
    ppmLeft: loaded.ppm_left,
    ppmRight: loaded.ppm_right,
    fullPpmLeft: loaded.ppm_left,
    fullPpmRight: loaded.ppm_right,
    yScale: 1.0,
    activeHud: "none",
    boxZoomActive: false,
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
  const [updateOpen, setUpdateOpen] = useState<boolean>(false);
  const [updateInfo, setUpdateInfo] = useState<UpdateInfo | null>(null);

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
  const [experiments, setExperiments] = useState<readonly BrukerExperiment[]>([]);
  const [devFixtures, setDevFixtures] = useState<readonly DevBmrbFixture[]>([]);
  const [runtimeStatus, setRuntimeStatus] = useState<RuntimeStatus | null>(null);
  const [dropActive, setDropActive] = useState<boolean>(false);

  const [telemetry, setTelemetry] = useState<SchedulerTelemetry>(IDLE_TELEMETRY);
  const [rustIpcMs, setRustIpcMs] = useState<number>(0);
  const [spectraBytes, setSpectraBytes] = useState<number>(0);
  const [hoveredHit, setHoveredHit] = useState<DecodedHitEntry | null>(null);
  const [cursorWorldPt, setCursorWorldPt] = useState<{ x: number; y: number } | null>(null);
  const [cursorPpm, setCursorPpm] = useState<number | null>(null);
  const [statusMessage, setStatusMessage] = useState<string>("Ready · hover an atom or bond and press a key");
  const [toasts, setToasts] = useState<readonly ToastItem[]>([]);

  const drawRef = useRef<DrawCanvasHandle | null>(null);
  const hoveredHitRef = useRef<DecodedHitEntry | null>(null);
  hoveredHitRef.current = hoveredHit;
  const selectionRef = useRef<DrawSelection>(EMPTY_SELECTION);
  selectionRef.current = selection;
  const activeStyleRef = useRef<StyleSheetId>(activeStyleId);
  activeStyleRef.current = activeStyleId;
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
    setRustIpcMs(ipcMs);
  }, []);

  const applyStudy = useCallback((next: StudyState) => {
    setStudy(next);
    setProperties(next.properties);
    const sid = next.properties.active_style_id;
    if (sid && sid !== activeStyleRef.current) {
      setActiveStyleId(sid);
      activeStyleRef.current = sid;
    }
    const active = next.compounds.find((c) => c.active);
    if (active) setAtomCount(active.atoms);
  }, []);

  /** RDKit-quality properties land after the fast pure-Rust ones; stale answers are dropped. */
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

  useEffect(() => {
    void getRuntimeStatus().then((status) => {
      setRuntimeStatus(status);
      if (status.linux_guard.notice) setStatusMessage(status.linux_guard.notice);
    });
    void listDevBmrbFixtures().then(setDevFixtures);
    void refreshScene("acs_journal_14_4pt");
    void getStudyState().then((st) => {
      if (st) applyStudy(st);
    });
    if (isTauriRuntime()) scheduleRdkitRefresh();
  }, [applyStudy, refreshScene, scheduleRdkitRefresh]);

  const appVersion = runtimeStatus?.version ?? APP_VERSION_FALLBACK;
  const appVersionRef = useRef<string>(appVersion);
  appVersionRef.current = appVersion;

  // Silent launch-time update check: a no-op when disabled, offline, private, or failing.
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

  const runEdit = useCallback(
    async (op: DrawOp) => {
      try {
        const receipt = await applyDrawEdit(op);
        if (!KEEP_SELECTION_OPS.has(op.op)) drawRef.current?.clearSelection();
        await afterEdit(receipt);
        if (SELECT_CREATED_OPS.has(op.op) && receipt.created) {
          drawRef.current?.setSelection(fromSchemeSelection(receipt.created));
        }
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

  /** ⌘C also keeps the selection in the in-app canvas clipboard (⌘V pastes it with fresh ids). */
  const copySelectionToCanvas = useCallback(async () => {
    const sel = currentSelection();
    if (selectionCount(sel) === 0) return;
    try {
      await schemeCopySelection(toSchemeSelection(sel));
      pasteCountRef.current = 0;
    } catch {
      // Non-fatal: vector copy already ran.
    }
  }, [currentSelection]);

  const pasteCanvasFragment = useCallback(async () => {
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
  }, [afterEdit, toast]);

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
        await refreshScene(styleId);
        setStatusMessage(receipt.message);
      } catch (err) {
        toast("error", errorText(err));
      }
    },
    [refreshScene, toast],
  );

  const handleSubmitSmiles = useCallback(
    async (smiles: string) => {
      if (!smiles) {
        toast("info", "Type or paste a SMILES string first (e.g. c1ccc2ccccc2c1)");
        return;
      }
      try {
        const nextProps = await loadSmiles(smiles);
        setProperties(nextProps);
        drawRef.current?.clearSelection();
        setSelection(EMPTY_SELECTION);
        await syncAfterChange();
        drawRef.current?.fitCamera();
        toast("ok", `Loaded ${nextProps.formula} · 2D coordinates by CoordGen`);
      } catch (err) {
        toast("error", `SMILES not loaded: ${errorText(err)}`);
      }
    },
    [syncAfterChange, toast],
  );

  // ------------------------------------------------------------------ compounds
  const studyCall = useCallback(
    async (fn: () => Promise<StudyState>, okText: (s: StudyState) => string) => {
      try {
        const next = await fn();
        pasteCountRef.current = 0;
        applyStudy(next);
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
      setActiveMode("draw");
      void studyCall(
        () => selectCompound(id),
        (s) => `Switched to ${s.compounds.find((c) => c.active)?.label ?? id}`,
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
        applyStudy(renamed);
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
        applyStudy(st);
        drawRef.current?.clearSelection();
        await refreshScene();
        drawRef.current?.fitCamera();
        scheduleRdkitRefresh();
        setActiveTool("select");
        toast("ok", `Inserted ${info?.label ?? templateId} scheme · after ${info?.citation ?? ""}`);
      } catch (err) {
        toast("error", errorText(err));
      }
    },
    [applyStudy, refreshScene, scheduleRdkitRefresh, toast],
  );

  // ------------------------------------------------------------------ files
  const handleSave = useCallback(
    async (saveAs: boolean) => {
      try {
        const outcome = await saveStudyDialog(saveAs);
        if (outcome.cancelled) {
          setStatusMessage(outcome.message);
          return;
        }
        if (outcome.result) applyStudy(outcome.result);
        toast("ok", outcome.message);
      } catch (err) {
        toast("error", `Save failed: ${errorText(err)}`);
      }
    },
    [applyStudy, toast],
  );

  const handleOpen = useCallback(async () => {
    try {
      const outcome = await openStudyDialog();
      if (outcome.cancelled) {
        setStatusMessage(outcome.message);
        return;
      }
      if (outcome.result) {
        applyStudy(outcome.result);
        setActiveStyleId(outcome.result.properties.active_style_id);
        activeStyleRef.current = outcome.result.properties.active_style_id;
      }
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

  // ------------------------------------------------------------------ spectra
  const applyLoaded = useCallback((loaded: SpectraLoadedDto) => {
    setSpectra((prev) => spectraPatchFromLoaded(loaded, prev));
    setActiveMode("spectra");
  }, []);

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

  /** Smart import of any path: expno, fid / acqus, pdata/1/1r, a parent sample folder or a .zip. */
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

  // Entering Spectra with nothing loaded opens the first built-in BMRB sample (when bundled).
  useEffect(() => {
    if (activeMode !== "spectra" || spectra.loadedFolder || autoLoadedRef.current) return;
    const first = devFixtures[0];
    if (!first) return;
    autoLoadedRef.current = true;
    void handleLoadFixture(first.path);
  }, [activeMode, devFixtures, handleLoadFixture, spectra.loadedFolder]);

  const handleCommitPhase = useCallback(async (ph0Deg: number, ph1Deg: number) => {
    const updated = await updateSpectraRecipe({ ph0_deg: ph0Deg, ph1_deg: ph1Deg });
    if (updated) {
      setSpectra((prev) => ({
        ...prev,
        ph0Deg: updated.ph0_deg,
        ph1Deg: updated.ph1_deg,
        recipeVersion: prev.recipeVersion + 1,
      }));
    }
  }, []);

  const handleToggleBaseline = useCallback(async (enabled: boolean) => {
    setSpectra((prev) => ({ ...prev, arplsEnabled: enabled }));
    const updated = await updateSpectraRecipe({ arpls_enabled: enabled });
    if (updated) {
      setSpectra((prev) => ({
        ...prev,
        arplsEnabled: updated.arpls_enabled,
        arplsLog10Lambda: updated.arpls_log10_lambda,
        recipeVersion: prev.recipeVersion + 1,
      }));
      setStatusMessage(
        enabled ? `arPLS baseline applied (${updated.elapsed_ms.toFixed(1)} ms)` : "Baseline correction bypassed",
      );
    }
  }, []);

  const handleCommitLambda = useCallback(async (log10Lambda: number) => {
    setSpectra((prev) => ({ ...prev, arplsLog10Lambda: log10Lambda }));
    const updated = await updateSpectraRecipe({ arpls_log10_lambda: log10Lambda });
    if (updated) {
      setSpectra((prev) => ({
        ...prev,
        arplsEnabled: updated.arpls_enabled,
        arplsLog10Lambda: updated.arpls_log10_lambda,
        recipeVersion: prev.recipeVersion + 1,
      }));
      setStatusMessage(`arPLS λ = 10^${updated.arpls_log10_lambda.toFixed(1)} (${updated.elapsed_ms.toFixed(1)} ms)`);
    }
  }, []);

  const handleAutoPhase = useCallback(async () => {
    try {
      const res = await runAutoPhase();
      setSpectra((prev) => ({
        ...prev,
        ph0Deg: res.ph0_deg,
        ph1Deg: res.ph1_deg,
        pivotPpm: res.pivot_ppm,
        autoPhaseMethod: res.method,
        recipeVersion: prev.recipeVersion + 1,
      }));
      toast("ok", `Auto-phase · PH0 ${res.ph0_deg.toFixed(1)}°, PH1 ${res.ph1_deg.toFixed(1)}° (${res.elapsed_ms.toFixed(1)} ms)`);
    } catch (err) {
      toast("error", errorText(err));
    }
  }, [toast]);

  const handleSolventLockRef = useCallback(async () => {
    const updated = await updateSpectraRecipe({ auto_reference: true });
    if (updated) {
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
      if (updated.solvent_ref_matched && updated.solvent_ref_ppm != null) {
        toast("ok", `Lock-Ref: ${updated.solvent || "solvent"} → ${updated.solvent_ref_ppm.toFixed(2)} ppm`);
      } else {
        toast(
          "info",
          `Lock-Ref: no reference peak locked for ${updated.solvent || "solvent"} (${updated.nucleus})`,
        );
      }
      return;
    }
    setSpectra((prev) => ({ ...prev, solventName: "CDCl₃", solventRefPpm: 7.26, solventRefMatched: true, pivotPpm: 7.26 }));
    setStatusMessage("Lock-Ref: CDCl₃ → 7.26 ppm (preview)");
  }, [toast]);

  const handleFullSpectrum = useCallback(() => {
    setSpectra((prev) => ({
      ...prev,
      ppmLeft: prev.fullPpmLeft,
      ppmRight: prev.fullPpmRight,
      yScale: 1.0,
      boxZoomActive: false,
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
    async (action: string, targetId?: string) => {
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
        case "ui.check_updates":
          openUpdates();
          return;
        case "view.print_preview_lock":
          setPrintPreviewLock((v) => !v);
          return;
        case "view.toggle_theme":
          handleToggleTheme(false);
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
          if (activeMode === "draw") await pasteCanvasFragment();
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
          if (targetId) drawRef.current?.openLabelEditor(targetId);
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
          }));
          return;
        case "spectra.solvent_lock_ref":
          await handleSolventLockRef();
          return;
        case "spectra.full_spectrum":
          handleFullSpectrum();
          return;
        case "spectra.fit_height":
          setSpectra((p) => ({ ...p, yScale: 1.0 }));
          return;
        case "spectra.box_zoom":
          setSpectra((p) => ({
            ...p,
            boxZoomActive: !p.boxZoomActive,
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
          setSpectra((p) => ({ ...p, boxZoomActive: false, activeHud: "none" }));
          return;
        default:
          // Every remaining keymap action (atom.*, bond.*, history.*, structure.flip_*) is a Rust edit.
          await runAction(action, targetId);
      }
    },
    [
      activeMode,
      clearCanvas,
      copySelectionToCanvas,
      duplicateSelection,
      pasteCanvasFragment,
      handleAutoPhase,
      handleCopyProfile,
      handleExport,
      handleFullSpectrum,
      handleNewCompound,
      handleOpen,
      handleSave,
      handleSolventLockRef,
      handleToggleTheme,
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

      // A live selection wins over hover: ⌘A then ⌫ / Delete removes everything in one undo step.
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

      const hovered = hoveredHitRef.current;
      const hoveredKind =
        hovered?.kind === "atom"
          ? "atom"
          : hovered?.kind === "bond"
            ? "bond"
            : hovered?.kind === "superatom"
              ? "superatom"
              : "none";

      const match = dispatchKeyEvent(e, { mode: activeMode, hoveredKind });
      if (!match) return;

      e.preventDefault();
      void executeAction(match.action, hovered?.id);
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
        // "New Blank Canvas": clears the active compound (one undo step).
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

  // Native menu (Check for Updates… / AI Assistant & MCP…) + Live MCP Bridge pushes.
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

  // ------------------------------------------------------------------ app-wide Finder drag-and-drop
  const dropRef = useRef<(paths: readonly string[]) => void>(() => undefined);
  dropRef.current = (paths: readonly string[]): void => {
    if (paths.length === 0) return;
    const studyPath = paths.find((p) => STUDY_EXTENSIONS.test(p));
    if (studyPath) {
      void (async () => {
        try {
          await openStudyDocument(studyPath);
          const st = await getStudyState();
          if (st) applyStudy(st);
          setActiveMode("draw");
          drawRef.current?.clearSelection();
          await refreshScene();
          drawRef.current?.fitCamera();
          scheduleRdkitRefresh();
          toast("ok", `Opened ${studyPath.split("/").pop() ?? studyPath}`);
        } catch (err) {
          toast("error", `Open failed: ${errorText(err)}`);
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
        toast("error", "No supported NMR experiment found in dropped files");
      }
    })();
  };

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

  return (
    <div className="app-shell">
      <TitleBar
        studyName={studyName}
        compoundLabel={activeCompound?.label ?? properties.label}
        activeMode={activeMode}
        printPreviewLock={printPreviewLock}
        showStudyTree={showStudyTree}
        showInspector={showInspector}
        theme={theme}
        themePreference={themePreference}
        onChangeMode={setActiveMode}
        onTogglePrintPreview={() => setPrintPreviewLock((v) => !v)}
        onToggleStudyTree={() => setShowStudyTree((v) => !v)}
        onToggleInspector={() => setShowInspector((v) => !v)}
        onOpenCommandPalette={() => setPaletteOpen(true)}
        onToggleTheme={handleToggleTheme}
        onNewCompound={handleNewCompound}
        onOpen={() => void handleOpen()}
        onSave={() => void handleSave(false)}
        onClearCanvas={() => void clearCanvas()}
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
                onHoverChange={(hit, pt) => {
                  setHoveredHit(hit);
                  setCursorWorldPt(pt);
                }}
                onTelemetry={setTelemetry}
                onEdit={(op) => void runEdit(op)}
                onSelectionChange={setSelection}
                onHint={setStatusMessage}
                onSpacePanUsed={() => {
                  spacePanDraggedRef.current = true;
                }}
              />
            </>
          )}

          {activeMode === "spectra" && (
            <SpectraCanvas
              state={spectra}
              printPreviewLock={printPreviewLock}
              theme={theme}
              onUpdateState={(patch) => setSpectra((prev) => ({ ...prev, ...patch }))}
              onCommitPhase={(p0, p1) => void handleCommitPhase(p0, p1)}
              onToggleBaseline={(enabled) => void handleToggleBaseline(enabled)}
              onCommitLambda={(l) => void handleCommitLambda(l)}
              onAutoPhase={() => void handleAutoPhase()}
              onSolventLockRef={() => void handleSolventLockRef()}
              onFullSpectrum={handleFullSpectrum}
              onPickBrukerFolder={() => void handlePickBruker(true)}
              onPickBrukerFile={() => void handlePickBruker(false)}
              onTelemetry={setTelemetry}
              onRustFrameTiming={(ipcMs, bytes) => {
                setRustIpcMs(ipcMs);
                setSpectraBytes(bytes);
              }}
              onCursorPpm={setCursorPpm}
            />
          )}

          {activeMode === "assign" && (
            <AssignPreview
              properties={properties}
              spectra={spectra}
              onSwitchToDraw={() => setActiveMode("draw")}
              onSwitchToSpectra={() => setActiveMode("spectra")}
            />
          )}
        </section>

        {showInspector && activeMode === "draw" && (
          <DrawInspector
            properties={properties}
            activeStyleId={activeStyleId}
            activeCopyProfile={activeCopyProfile}
            selection={selection}
            atomCount={atomCount}
            onSubmitSmiles={(s) => void handleSubmitSmiles(s)}
            onChangeStyle={(id) => void handleChangeStyle(id)}
            onCopyProfile={(p) => void handleCopyProfile(p)}
            onSave={(saveAs) => void handleSave(saveAs)}
            onOpen={() => void handleOpen()}
            onExport={(f) => void handleExport(f)}
            onClearCanvas={() => void clearCanvas()}
            onDeleteSelection={() => void deleteSelection()}
            sceneJson={sceneJson}
            onStyle={(patch) => void styleSelection(patch)}
            onShadeRing={(hex) => void shadeRing(hex)}
            onAlign={(mode) => void alignSelection(mode)}
            onDuplicate={() => void duplicateSelection()}
            onInsertScheme={(id) => void handleInsertScheme(id)}
          />
        )}

        {showInspector && activeMode === "spectra" && (
          <SpectraInspector
            state={spectra}
            devFixtures={devFixtures}
            lastIpcMs={rustIpcMs}
            lastPayloadBytes={spectraBytes}
            onUpdateState={(patch) => setSpectra((prev) => ({ ...prev, ...patch }))}
            onToggleBaseline={(enabled) => void handleToggleBaseline(enabled)}
            onAutoPhase={() => void handleAutoPhase()}
            onSolventLockRef={() => void handleSolventLockRef()}
            onLoadBrukerFolder={(p) => void (devFixtures.some((f) => f.path === p) ? handleLoadFixture(p) : handleImportPath(p))}
            onPickBrukerFolder={() => void handlePickBruker(true)}
            onPickBrukerFile={() => void handlePickBruker(false)}
            experiments={experiments}
            onSelectExperiment={(exp) => void handleSelectExperiment(exp)}
          />
        )}
      </main>

      <StatusBar
        mode={activeMode}
        telemetry={telemetry}
        rustIpcMs={rustIpcMs}
        hoveredHit={hoveredHit}
        cursorWorldPt={cursorWorldPt}
        cursorPpm={cursorPpm}
        statusMessage={statusMessage}
        runtimeStatus={runtimeStatus}
        printPreviewLock={printPreviewLock}
      />

      {dropActive && (
        <div className="app-drop-overlay" aria-hidden="true">
          <div className="app-drop-card">
            <strong>Drop to import 1D NMR</strong>
            <span>Bruker experiment or sample folder · .zip · fid / acqus / pdata/1/1r</span>
          </div>
        </div>
      )}

      <Toasts
        toasts={toasts}
        rightOffset={
          aiOpen
            ? 416
            : showInspector && activeMode !== "assign"
              ? "calc(var(--inspector-w) + 16px)"
              : 16
        }
      />

      <CommandPalette
        open={paletteOpen}
        onClose={() => setPaletteOpen(false)}
        onExecute={(action) => void executeAction(action, hoveredHit?.id)}
      />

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

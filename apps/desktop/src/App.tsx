import React, { useCallback, useEffect, useRef, useState } from "react";
import { listen } from "@tauri-apps/api/event";
import { getCurrentWebview } from "@tauri-apps/api/webview";
import { DrawCanvas, type DrawCanvasHandle, type DrawSelection, type DrawToolId } from "./canvas/DrawCanvas";
import { SpectraCanvas, type SpectraState } from "./canvas/SpectraCanvas";
import type { SchedulerTelemetry } from "./canvas/scheduler";
import { AssignPreview } from "./components/AssignPreview";
import { CommandPalette } from "./components/CommandPalette";
import { DrawInspector } from "./components/DrawInspector";
import { DrawToolRail, ToolOptionsBar, type ToolSelection } from "./components/DrawToolRail";
import { SpectraInspector } from "./components/SpectraInspector";
import { StatusBar } from "./components/StatusBar";
import { StudyTree, type SampleStructure } from "./components/StudyTree";
import { TitleBar, type AppMode } from "./components/TitleBar";
import { Toasts, type ToastItem, type ToastKind } from "./components/Toasts";
import { dispatchKeyEvent } from "./data/keymaps";
import type { StyleSheetId } from "./data/styles";
import {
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
  refreshProperties,
  renameCompound,
  runAutoPhase,
  saveStudyDialog,
  selectCompound,
  setActiveStyle,
  updateSpectraRecipe,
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
  type SpectraLoadedDto,
  type StudyState,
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

const EMPTY_SELECTION: DrawSelection = { atoms: [], bonds: [] };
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

  const [themePreference, setThemePreference] = useState<ThemePreference>(readThemePreference);
  const [theme, setTheme] = useState<ResolvedTheme>(() => resolveTheme(readThemePreference()));

  const [activeStyleId, setActiveStyleId] = useState<StyleSheetId>("acs_journal_14_4pt");
  const [activeTool, setActiveTool] = useState<DrawToolId>("bond");
  const [bondPreset, setBondPreset] = useState<BondPreset>("single");
  const [ringKind, setRingKind] = useState<RingKind>("benzene");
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
    const { scene: decoded, ipcMs } = await fetchDisplaySceneBinary(styleId ?? activeStyleRef.current);
    setScene(decoded);
    setRustIpcMs(ipcMs);
  }, []);

  const applyStudy = useCallback((next: StudyState) => {
    setStudy(next);
    setProperties(next.properties);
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

  const afterEdit = useCallback(
    async (receipt: EditReceipt) => {
      editSeqRef.current += 1;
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
        drawRef.current?.clearSelection();
        await afterEdit(receipt);
      } catch (err) {
        toast("error", errorText(err));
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
    if (sel.atoms.length === 0 && sel.bonds.length === 0) {
      toast("info", "Nothing selected · ⌘A selects everything");
      return;
    }
    await runEdit({ op: "delete_selection", atom_ids: [...sel.atoms], bond_ids: [...sel.bonds] });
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
        await syncAfterChange();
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
        applyStudy(next);
        drawRef.current?.clearSelection();
        setSelection(EMPTY_SELECTION);
        await refreshScene();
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
      try {
        const created = await newCompound();
        const activeId = created.active_id;
        await loadSmiles(sample.smiles);
        const renamed = await renameCompound(activeId, sample.label);
        applyStudy(renamed);
        drawRef.current?.clearSelection();
        await refreshScene();
        scheduleRdkitRefresh();
        toast("ok", `Added ${sample.label} as a new compound`);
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
        ppmLeft: updated.ppm_left,
        ppmRight: updated.ppm_right,
        fullPpmLeft: updated.ppm_left,
        fullPpmRight: updated.ppm_right,
        recipeVersion: prev.recipeVersion + 1,
      }));
      toast("ok", `Lock-Ref: ${updated.solvent || "solvent"} → ${updated.solvent_ref_ppm.toFixed(2)} ppm`);
      return;
    }
    setSpectra((prev) => ({ ...prev, solventName: "CDCl₃", solventRefPpm: 7.26, pivotPpm: 7.26 }));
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
          setSpectra((p) => ({ ...p, activeHud: p.activeHud === "phase" ? "none" : "phase" }));
          return;
        case "spectra.auto_phase":
          await handleAutoPhase();
          return;
        case "spectra.baseline_hud":
          setSpectra((p) => ({ ...p, activeHud: p.activeHud === "baseline" ? "none" : "baseline" }));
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
          setSpectra((p) => ({ ...p, boxZoomActive: !p.boxZoomActive }));
          return;
        case "spectra.zoom_out":
          setSpectra((p) => {
            const center = 0.5 * (p.ppmLeft + p.ppmRight);
            const maxSpan = Math.max(18, p.fullPpmLeft - p.fullPpmRight);
            const nextSpan = Math.min(maxSpan, (p.ppmLeft - p.ppmRight) * 1.5);
            return { ...p, ppmLeft: center + nextSpan * 0.5, ppmRight: center - nextSpan * 0.5 };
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
      clearCanvas,
      handleAutoPhase,
      handleCopyProfile,
      handleExport,
      handleFullSpectrum,
      handleNewCompound,
      handleOpen,
      handleSave,
      handleSolventLockRef,
      handleToggleTheme,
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

      if (e.code === "Space" && activeMode === "draw" && !e.repeat && !inField) {
        setSpacePanHeld(true);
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
        if (sel.atoms.length > 0 || sel.bonds.length > 0) {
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
      if (e.code === "Space") setSpacePanHeld(false);
    };

    window.addEventListener("keydown", onKeyDown);
    window.addEventListener("keyup", onKeyUp);
    return () => {
      window.removeEventListener("keydown", onKeyDown);
      window.removeEventListener("keyup", onKeyUp);
    };
  }, [activeMode, deleteSelection, executeAction]);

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
      case "edit.copy_universal":
        void handleCopyProfile("universal_mac_pdf14");
        break;
      case "edit.copy_office":
        void handleCopyProfile("ms_office_svg_first");
        break;
      case "edit.copy_smiles":
        void handleCopyProfile("canonical_smiles");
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

  // ------------------------------------------------------------------ app-wide Finder drag-and-drop
  const dropRef = useRef<(paths: readonly string[]) => void>(() => undefined);
  dropRef.current = (paths: readonly string[]): void => {
    const first = paths[0];
    if (!first) return;
    if (STUDY_EXTENSIONS.test(first)) {
      void (async () => {
        try {
          await openStudyDocument(first);
          const st = await getStudyState();
          if (st) applyStudy(st);
          setActiveMode("draw");
          drawRef.current?.clearSelection();
          await refreshScene();
          scheduleRdkitRefresh();
          toast("ok", `Opened ${first.split("/").pop() ?? first}`);
        } catch (err) {
          toast("error", `Open failed: ${errorText(err)}`);
        }
      })();
      return;
    }
    toast("info", "Importing NMR data…");
    void handleImportPath(first);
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
                onSelectTool={selectTool}
              />
              <DrawCanvas
                ref={drawRef}
                scene={scene}
                activeStyleId={activeStyleId}
                activeTool={activeTool}
                bondPreset={bondPreset}
                ringKind={ringKind}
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

      <Toasts toasts={toasts} />

      <CommandPalette
        open={paletteOpen}
        onClose={() => setPaletteOpen(false)}
        onExecute={(action) => void executeAction(action, hoveredHit?.id)}
      />
    </div>
  );
};

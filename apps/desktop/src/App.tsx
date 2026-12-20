import React, { useCallback, useEffect, useRef, useState } from "react";
import { listen } from "@tauri-apps/api/event";
import { DrawCanvas, type DrawToolId } from "./canvas/DrawCanvas";
import { SpectraCanvas, type SpectraState } from "./canvas/SpectraCanvas";
import type { SchedulerTelemetry } from "./canvas/scheduler";
import { AssignPreview } from "./components/AssignPreview";
import { CommandPalette } from "./components/CommandPalette";
import { DrawInspector } from "./components/DrawInspector";
import { DrawToolRail } from "./components/DrawToolRail";
import { SpectraInspector } from "./components/SpectraInspector";
import { StatusBar } from "./components/StatusBar";
import { StudyTree, type StudyCompoundSummary } from "./components/StudyTree";
import { TitleBar, type AppMode } from "./components/TitleBar";
import { dispatchKeyEvent } from "./data/keymaps";
import type { StyleSheetId } from "./data/styles";
import {
  applyDrawAction,
  copyToClipboard,
  fetchDisplaySceneBinary,
  getRuntimeStatus,
  isTauriRuntime,
  listDevBmrbFixtures,
  loadSmiles,
  openBruker1d,
  openStudyDocument,
  runAutoPhase,
  saveStudyDocument,
  setActiveStyle,
  updateSpectraRecipe,
  type CompoundPropertiesDto,
  type CopyProfileId,
  type DevBmrbFixture,
  type RuntimeStatus,
} from "./ipc/client";
import type { DecodedDisplayScene, DecodedHitEntry } from "./ipc/wire";

const INITIAL_COMPOUNDS: readonly StudyCompoundSummary[] = [
  {
    id: "cmpd_001",
    label: "1a · Acetylsalicylic Acid",
    smiles: "CC(=O)Oc1ccccc1C(=O)O",
    formula: "C9H8O4",
    spectraLabel: "¹H 400 MHz (CDCl₃)",
  },
  {
    id: "cmpd_002",
    label: "2a · (S)-Ibuprofen",
    smiles: "CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O",
    formula: "C13H18O2",
    spectraLabel: "¹H 400 MHz (CDCl₃)",
  },
  {
    id: "cmpd_003",
    label: "3a · Caffeine",
    smiles: "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    formula: "C8H10N4O2",
    spectraLabel: "¹³C 100 MHz (CDCl₃)",
  },
];

const INITIAL_PROPERTIES: CompoundPropertiesDto = {
  compound_id: "cmpd_001",
  label: "Acetylsalicylic Acid (1a)",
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

export const App: React.FC = () => {
  const [activeMode, setActiveMode] = useState<AppMode>("draw");
  const [printPreviewLock, setPrintPreviewLock] = useState<boolean>(false);
  const [showStudyTree, setShowStudyTree] = useState<boolean>(true);
  const [showInspector, setShowInspector] = useState<boolean>(true);
  const [paletteOpen, setPaletteOpen] = useState<boolean>(false);

  const [activeStyleId, setActiveStyleId] = useState<StyleSheetId>("acs_journal_14_4pt");
  const [activeTool, setActiveTool] = useState<DrawToolId>("bond");
  const [activeCopyProfile, setActiveCopyProfile] = useState<CopyProfileId>("universal_mac_pdf14");
  const [spacePanHeld, setSpacePanHeld] = useState<boolean>(false);

  const [scene, setScene] = useState<DecodedDisplayScene | null>(null);
  const [properties, setProperties] = useState<CompoundPropertiesDto>(INITIAL_PROPERTIES);
  const [spectra, setSpectra] = useState<SpectraState>(INITIAL_SPECTRA_STATE);
  const [devFixtures, setDevFixtures] = useState<readonly DevBmrbFixture[]>([]);
  const [runtimeStatus, setRuntimeStatus] = useState<RuntimeStatus | null>(null);

  const [telemetry, setTelemetry] = useState<SchedulerTelemetry>(IDLE_TELEMETRY);
  const [rustIpcMs, setRustIpcMs] = useState<number>(0);
  const [spectraBytes, setSpectraBytes] = useState<number>(0);
  const [hoveredHit, setHoveredHit] = useState<DecodedHitEntry | null>(null);
  const [cursorWorldPt, setCursorWorldPt] = useState<{ x: number; y: number } | null>(null);
  const [cursorPpm, setCursorPpm] = useState<number | null>(null);
  const [statusMessage, setStatusMessage] = useState<string>(
    "Ready · Organic Hover Keymap active",
  );

  const hoveredHitRef = useRef<DecodedHitEntry | null>(null);
  hoveredHitRef.current = hoveredHit;

  const refreshScene = useCallback(async (styleId: StyleSheetId) => {
    const { scene: decoded, ipcMs } = await fetchDisplaySceneBinary(styleId);
    setScene(decoded);
    setRustIpcMs(ipcMs);
  }, []);

  useEffect(() => {
    void getRuntimeStatus().then((status) => {
      setRuntimeStatus(status);
      if (status.linux_guard.notice) {
        setStatusMessage(status.linux_guard.notice);
      }
    });
    void listDevBmrbFixtures().then(setDevFixtures);
    void refreshScene("acs_journal_14_4pt");
  }, [refreshScene]);

  const handleChangeStyle = useCallback(
    async (styleId: StyleSheetId) => {
      setActiveStyleId(styleId);
      const receipt = await setActiveStyle(styleId);
      await refreshScene(styleId);
      setStatusMessage(receipt.message);
    },
    [refreshScene],
  );

  const handleSubmitSmiles = useCallback(
    async (smiles: string) => {
      try {
        const nextProps = await loadSmiles(smiles);
        setProperties(nextProps);
        await refreshScene(activeStyleId);
        setStatusMessage(`Loaded ${nextProps.formula} (${nextProps.inchi_key}) via RDKit CoordGen 2D`);
      } catch (err) {
        setStatusMessage(`RDKit error: ${String(err)}`);
      }
    },
    [activeStyleId, refreshScene],
  );

  const handleCopyProfile = useCallback(async (profile: CopyProfileId) => {
    setActiveCopyProfile(profile);
    try {
      const receipt = await copyToClipboard(profile);
      setStatusMessage(`${receipt.message} (${receipt.elapsed_ms.toFixed(1)} ms)`);
    } catch (err) {
      setStatusMessage(`Clipboard error: ${String(err)}`);
    }
  }, []);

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
        enabled
          ? `arPLS baseline applied (${updated.elapsed_ms.toFixed(1)} ms)`
          : "Baseline correction bypassed",
      );
    }
  }, []);

  const handleAutoPhase = useCallback(async () => {
    const res = await runAutoPhase();
    setSpectra((prev) => ({
      ...prev,
      ph0Deg: res.ph0_deg,
      ph1Deg: res.ph1_deg,
      pivotPpm: res.pivot_ppm,
      autoPhaseMethod: res.method,
      recipeVersion: prev.recipeVersion + 1,
    }));
    setStatusMessage(
      `Auto-Phase [${res.method}] (${res.elapsed_ms.toFixed(2)} ms · PH0 ${res.ph0_deg.toFixed(1)}°, PH1 ${res.ph1_deg.toFixed(1)}°)`,
    );
  }, []);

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
      setStatusMessage(
        `Fulmer 2010 Lock-Ref: ${updated.solvent} → ${updated.solvent_ref_ppm.toFixed(2)} ppm`,
      );
      return;
    }
    setSpectra((prev) => ({
      ...prev,
      solventName: "CDCl₃",
      solventRefPpm: 7.26,
      pivotPpm: 7.26,
    }));
    setStatusMessage("Solvent Lock-Ref applied: CDCl₃ → 7.26 ppm (Fulmer 2010)");
  }, []);

  const handleFullSpectrum = useCallback(() => {
    setSpectra((prev) => ({
      ...prev,
      ppmLeft: prev.fullPpmLeft,
      ppmRight: prev.fullPpmRight,
      yScale: 1.0,
      boxZoomActive: false,
    }));
    setStatusMessage("Reset to full 1D spectrum window");
  }, []);

  const handleDropBrukerFolder = useCallback(async (folderPath: string) => {
    try {
      const loaded = await openBruker1d(folderPath);
      setSpectra((prev) => ({
        ...prev,
        loadedFolder: loaded.loaded_path,
        nucleus: loaded.nucleus,
        spectrometerMhz: loaded.spectrometer_mhz,
        pulprog: loaded.pulprog,
        solventName: loaded.solvent || "CDCl₃",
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
        recipeVersion: prev.recipeVersion + 1,
      }));
      setActiveMode("spectra");
      setStatusMessage(
        `Loaded ${loaded.name} (${loaded.nucleus} ${loaded.spectrometer_mhz.toFixed(1)} MHz, ${loaded.num_points} pts, ${loaded.elapsed_ms.toFixed(1)} ms)`,
      );
    } catch (err) {
      setStatusMessage(`Bruker 1D load failed: ${String(err)}`);
    }
  }, []);

  const handleSaveDocument = useCallback(async (ext: "chem" | "chemz") => {
    try {
      const receipt = await saveStudyDocument(`HL-042_Study.${ext}`);
      setStatusMessage(`${receipt.message} (${receipt.elapsed_ms.toFixed(1)} ms)`);
    } catch (err) {
      setStatusMessage(`Save failed: ${String(err)}`);
    }
  }, []);

  const handleOpenDocument = useCallback(async () => {
    try {
      const reopened = await openStudyDocument("HL-042_Study.chem");
      if (reopened) {
        setProperties(reopened);
        setActiveStyleId(reopened.active_style_id);
        await refreshScene(reopened.active_style_id);
        setStatusMessage(`Opened ${reopened.label} from HL-042_Study.chem`);
      } else {
        setStatusMessage("Opened study preview");
      }
    } catch (err) {
      setStatusMessage(`Open failed: ${String(err)}`);
    }
  }, [refreshScene]);

  const executeAction = useCallback(
    async (action: string, targetId?: string) => {
      switch (action) {
        case "mode.draw":
          setActiveMode("draw");
          setStatusMessage("Mode: ⌘1 Draw");
          return;
        case "mode.spectra":
          setActiveMode("spectra");
          setStatusMessage("Mode: ⌘2 Spectra");
          return;
        case "mode.assign_si":
          setActiveMode("assign");
          setStatusMessage("Mode: ⌘3 Assign Preview");
          return;
        case "ui.command_palette":
          setPaletteOpen((v) => !v);
          return;
        case "view.print_preview_lock":
          setPrintPreviewLock((v) => !v);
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
        case "draw.select_molecule_or_marquee":
          setActiveTool("select");
          return;
        case "draw.toggle_lasso":
          setActiveTool("lasso");
          return;
        case "tool.bond":
          setActiveTool("bond");
          return;
        case "tool.chain":
          setActiveTool("chain");
          return;
        case "tool.text":
          setActiveTool("text");
          return;
        case "tool.brackets":
          setActiveTool("brackets");
          return;
        case "tool.reaction_arrows":
          setActiveTool("arrows");
          return;
        case "tool.benzene":
        case "tool.cyclohexane":
          setActiveTool("rings");
          return;
        case "tool.eraser":
          setActiveTool("eraser");
          return;
        case "spectra.phase_hud":
          setSpectra((p) => ({ ...p, activeHud: p.activeHud === "phase" ? "none" : "phase" }));
          return;
        case "spectra.auto_phase":
          await handleAutoPhase();
          return;
        case "spectra.baseline_hud":
          setSpectra((p) => ({
            ...p,
            activeHud: p.activeHud === "baseline" ? "none" : "baseline",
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
        default: {
          try {
            const receipt = await applyDrawAction(action, targetId);
            await refreshScene(activeStyleId);
            setStatusMessage(receipt.message);
          } catch (err) {
            setStatusMessage(`Edit error: ${String(err)}`);
          }
        }
      }
    },
    [
      activeStyleId,
      handleAutoPhase,
      handleCopyProfile,
      handleFullSpectrum,
      handleSolventLockRef,
      refreshScene,
    ],
  );

  useEffect(() => {
    const onKeyDown = (e: KeyboardEvent): void => {
      if (e.code === "Space" && activeMode === "draw" && !e.repeat) {
        const target = e.target as HTMLElement | null;
        if (target?.tagName !== "INPUT" && target?.tagName !== "TEXTAREA") {
          setSpacePanHeld(true);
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
        setSpacePanHeld(false);
      }
    };

    window.addEventListener("keydown", onKeyDown);
    window.addEventListener("keyup", onKeyUp);
    return () => {
      window.removeEventListener("keydown", onKeyDown);
      window.removeEventListener("keyup", onKeyUp);
    };
  }, [activeMode, executeAction]);

  useEffect(() => {
    if (!isTauriRuntime()) return;
    let unlisten: (() => void) | null = null;
    void listen<string>("bondsmith://menu-action", (event) => {
      switch (event.payload) {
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
        case "edit.copy_universal":
          void handleCopyProfile("universal_mac_pdf14");
          break;
        case "edit.copy_office":
          void handleCopyProfile("ms_office_svg_first");
          break;
        case "edit.copy_smiles":
          void handleCopyProfile("canonical_smiles");
          break;
        case "file.save":
          void handleSaveDocument("chem");
          break;
        case "file.open":
          void handleOpenDocument();
          break;
        default:
          break;
      }
    }).then((fn) => {
      unlisten = fn;
    });
    return () => {
      unlisten?.();
    };
  }, [handleCopyProfile, handleOpenDocument, handleSaveDocument]);

  return (
    <div className="app-shell">
      <TitleBar
        studyName="HL-042_Study.chem"
        activeMode={activeMode}
        printPreviewLock={printPreviewLock}
        showStudyTree={showStudyTree}
        showInspector={showInspector}
        onChangeMode={setActiveMode}
        onTogglePrintPreview={() => setPrintPreviewLock((v) => !v)}
        onToggleStudyTree={() => setShowStudyTree((v) => !v)}
        onToggleInspector={() => setShowInspector((v) => !v)}
        onOpenCommandPalette={() => setPaletteOpen(true)}
      />

      <main className="workspace-body">
        {showStudyTree && (
          <StudyTree
            compounds={INITIAL_COMPOUNDS}
            activeCompoundId={properties.compound_id}
            activeMode={activeMode}
            onSelectCompound={(c) => {
              setActiveMode("draw");
              void handleSubmitSmiles(c.smiles);
            }}
            onSelectSpectrum={(c) => {
              setActiveMode("spectra");
              void handleSubmitSmiles(c.smiles);
            }}
          />
        )}

        {activeMode === "draw" && (
          <DrawToolRail
            activeTool={activeTool}
            onSelectTool={setActiveTool}
            onRunCleanup={() => void executeAction("structure.cleanup_2d")}
          />
        )}

        <section className="viewport-column">
          {activeMode === "draw" && (
            <DrawCanvas
              scene={scene}
              activeStyleId={activeStyleId}
              activeTool={activeTool}
              printPreviewLock={printPreviewLock}
              spacePanHeld={spacePanHeld}
              onHoverChange={(hit, pt) => {
                setHoveredHit(hit);
                setCursorWorldPt(pt);
              }}
              onTelemetry={setTelemetry}
              onCommitGhostBond={(fromId, toId, angleDeg) => {
                void executeAction(
                  toId
                    ? `bond.merge(${fromId}->${toId})`
                    : `bond.sprout(${fromId}@${angleDeg}deg)`,
                  fromId,
                );
              }}
            />
          )}

          {activeMode === "spectra" && (
            <SpectraCanvas
              state={spectra}
              printPreviewLock={printPreviewLock}
              onUpdateState={(patch) => setSpectra((prev) => ({ ...prev, ...patch }))}
              onCommitPhase={(p0, p1) => void handleCommitPhase(p0, p1)}
              onAutoPhase={() => void handleAutoPhase()}
              onSolventLockRef={() => void handleSolventLockRef()}
              onFullSpectrum={handleFullSpectrum}
              onDropBrukerFolder={(folder) => void handleDropBrukerFolder(folder)}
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
            onSubmitSmiles={(s) => void handleSubmitSmiles(s)}
            onChangeStyle={(id) => void handleChangeStyle(id)}
            onCopyProfile={(p) => void handleCopyProfile(p)}
            onSaveDocument={(ext) => void handleSaveDocument(ext)}
            onOpenDocument={() => void handleOpenDocument()}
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
            onLoadBrukerFolder={(p) => void handleDropBrukerFolder(p)}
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

      <CommandPalette
        open={paletteOpen}
        onClose={() => setPaletteOpen(false)}
        onExecute={(action) => void executeAction(action, hoveredHit?.id)}
      />
    </div>
  );
};

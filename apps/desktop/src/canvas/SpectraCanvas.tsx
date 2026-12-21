import React, { useEffect, useLayoutEffect, useRef, useState } from "react";
import {
  fetchSpectraFrameBinary,
  isProtonSpectrum,
  multipletDisplayLabel,
  multipletNormalizedH,
  type MultipletDto,
  type SpectraFrameRequest,
} from "../ipc/client";
import type { DecodedNmrEnvelope } from "../ipc/wire";
import {
  setEphemeralCursorPpm,
  setEphemeralIpcTiming,
  setEphemeralTelemetry,
} from "../state/ephemeral";
import { canvasPalette, type ResolvedTheme } from "../theme";
import { DemandScheduler, type SchedulerTelemetry } from "./scheduler";
import { attachSpectraTrackpadNormalizer } from "./trackpad";

export type ActiveSpectraHud = "none" | "phase" | "baseline";

export interface SpectraState {
  readonly ppmLeft: number;
  readonly ppmRight: number;
  readonly fullPpmLeft: number;
  readonly fullPpmRight: number;
  readonly yScale: number;
  readonly ph0Deg: number;
  readonly ph1Deg: number;
  readonly pivotPpm: number;
  readonly arplsEnabled: boolean;
  readonly arplsLog10Lambda: number;
  readonly lbHz: number;
  readonly zfFactor: number;
  readonly manualShiftDeltaPpm: number;
  readonly solventName: string;
  readonly solventRefPpm: number | null;
  readonly solventRefMatched: boolean;
  readonly nucleus: string;
  readonly spectrometerMhz: number;
  readonly pulprog: string;
  readonly digmod: number;
  readonly baseoptAlreadyShifted: boolean;
  readonly autoPhaseMethod: string;
  readonly rawSha256: string | null;
  readonly crosshairEnabled: boolean;
  readonly boxZoomActive: boolean;
  readonly manualRefActive: boolean;
  readonly integrateActive: boolean;
  readonly activeHud: ActiveSpectraHud;
  readonly loadedFolder: string | null;
  readonly recipeVersion: number;
}

export interface SpectraCanvasProps {
  readonly state: SpectraState;
  readonly multiplets: readonly MultipletDto[];
  readonly printPreviewLock: boolean;
  readonly theme: ResolvedTheme;
  readonly onUpdateState: (patch: Partial<SpectraState>) => void;
  readonly onCommitPhase: (ph0Deg: number, ph1Deg: number) => void;
  readonly onToggleBaseline: (enabled: boolean) => void;
  readonly onCommitLambda: (log10Lambda: number) => void;
  readonly onAutoPhase: () => void;
  readonly onSolventLockRef: () => void;
  readonly onManualReference: (deltaPpm: number) => void;
  readonly onAnalyzeMultiplets: () => void;
  readonly onAddIntegralRegion: (ppmHigh: number, ppmLow: number) => void;
  readonly onCalibrateIntegral: (id: string, referenceH: number) => void;
  readonly onFullSpectrum: () => void;
  readonly onPickBrukerFolder: () => void;
  readonly onPickBrukerFile: () => void;
  readonly onTelemetry?: (telemetry: SchedulerTelemetry) => void;
  readonly onRustFrameTiming?: (ipcMs: number, byteLength: number) => void;
  readonly onCursorPpm?: (ppm: number | null) => void;
  /** Compact interactive mode used by `⌘3 Assign` split view. */
  readonly assignMode?: boolean;
  readonly armedMultipletId?: string | null;
  readonly highlightedMultipletIds?: ReadonlySet<string>;
  readonly assignedMultipletIds?: ReadonlySet<string>;
  readonly onSelectMultiplet?: (multipletId: string) => void;
  readonly onHoverMultiplet?: (multipletId: string | null) => void;
}

const PAD_LEFT = 18;
const PAD_RIGHT = 18;
const PAD_TOP_MIN = 30;
const PAD_TOP_CLEARANCE = 18;
const PAD_BOTTOM_MIN = 88;
const PAD_BOTTOM_CLEARANCE = 48;
const FALLBACK_DOCK_COMPACT = 48;
const FALLBACK_DOCK_HUD = 136;
const MIN_BOX_ZOOM_SPAN_PPM = 0.005;

function padTopFor(measuredTopHudHeight: number, assignMode: boolean): number {
  if (assignMode) return 24;
  if (measuredTopHudHeight > 0) {
    return Math.max(PAD_TOP_MIN, Math.ceil(measuredTopHudHeight) + PAD_TOP_CLEARANCE);
  }
  return 44;
}

function padBottomFor(hud: ActiveSpectraHud, measuredDockHeight: number, assignMode: boolean): number {
  if (assignMode) return 44;
  const dockHeight =
    measuredDockHeight > 0
      ? measuredDockHeight
      : hud !== "none"
        ? FALLBACK_DOCK_HUD
        : FALLBACK_DOCK_COMPACT;
  return Math.max(PAD_BOTTOM_MIN, Math.ceil(dockHeight) + PAD_BOTTOM_CLEARANCE);
}

interface IntegralBadgeBox {
  readonly id: string;
  readonly label: string;
  readonly x: number;
  readonly y: number;
  readonly w: number;
  readonly h: number;
  readonly currentH: number;
}

export const SpectraCanvas: React.FC<SpectraCanvasProps> = ({
  state,
  multiplets,
  printPreviewLock,
  theme,
  onUpdateState,
  onCommitPhase,
  onToggleBaseline,
  onCommitLambda,
  onAutoPhase,
  onSolventLockRef,
  onManualReference,
  onAnalyzeMultiplets,
  onAddIntegralRegion,
  onCalibrateIntegral,
  onFullSpectrum,
  onPickBrukerFolder,
  onPickBrukerFile,
  onTelemetry,
  onRustFrameTiming,
  onCursorPpm,
  assignMode = false,
  armedMultipletId = null,
  highlightedMultipletIds,
  assignedMultipletIds,
  onSelectMultiplet,
  onHoverMultiplet,
}) => {
  const containerRef = useRef<HTMLDivElement | null>(null);
  const canvasRef = useRef<HTMLCanvasElement | null>(null);
  const topHudRef = useRef<HTMLDivElement | null>(null);
  const topHudHeightRef = useRef<number>(0);
  const hudDockRef = useRef<HTMLDivElement | null>(null);
  const dockHeightRef = useRef<number>(0);
  const cachedRectRef = useRef<{ left: number; top: number; width: number; height: number }>({
    left: 0,
    top: 0,
    width: 800,
    height: 460,
  });

  // Offscreen Layer-0 cache (trace + grid + peak ticks + integral curves + multiplet brackets)
  const layer0CanvasRef = useRef<HTMLCanvasElement | null>(null);
  const layer0DirtyRef = useRef<boolean>(true);
  const integralBoxesRef = useRef<IntegralBadgeBox[]>([]);

  const schedulerRef = useRef<DemandScheduler | null>(null);

  const stateRef = useRef<SpectraState>(state);
  stateRef.current = state;
  const multipletsRef = useRef<readonly MultipletDto[]>(multiplets);
  multipletsRef.current = multiplets;
  const printLockRef = useRef<boolean>(printPreviewLock);
  printLockRef.current = printPreviewLock;
  const themeRef = useRef<ResolvedTheme>(theme);
  themeRef.current = theme;
  const assignModeRef = useRef<boolean>(assignMode);
  assignModeRef.current = assignMode;
  const armedMultipletRef = useRef<string | null>(armedMultipletId);
  armedMultipletRef.current = armedMultipletId;
  const highlightedMultipletsRef = useRef<ReadonlySet<string> | undefined>(highlightedMultipletIds);
  highlightedMultipletsRef.current = highlightedMultipletIds;
  const assignedMultipletsRef = useRef<ReadonlySet<string> | undefined>(assignedMultipletIds);
  assignedMultipletsRef.current = assignedMultipletIds;

  const envelopeRef = useRef<DecodedNmrEnvelope | null>(null);
  const cursorPxRef = useRef<{ x: number; y: number } | null>(null);
  const boxZoomDragRef = useRef<{ startX: number; currentX: number; mode: "zoom" | "integrate" } | null>(null);
  const panDragRef = useRef<{ startX: number; origLeft: number; origRight: number } | null>(null);
  const phaseDragRef = useRef<{
    startX: number;
    startY: number;
    origPh0: number;
    origPh1: number;
    isPh1: boolean;
  } | null>(null);
  const draggingPhaseRef = useRef<boolean>(false);
  const draggingLambdaRef = useRef<boolean>(false);
  const inFlightRef = useRef<boolean>(false);
  const queuedRequestRef = useRef<boolean>(false);

  const [lastIpcMs, setLastIpcMs] = useState<number>(0);
  const [lastPayloadBytes, setLastPayloadBytes] = useState<number>(0);
  const [refPopover, setRefPopover] = useState<{ clickedPpm: number; x: number; y: number } | null>(null);
  const [refDraft, setRefDraft] = useState<string>("7.26");
  const [calPopover, setCalPopover] = useState<{ id: string; label: string; x: number; y: number } | null>(null);
  const [calDraft, setCalDraft] = useState<string>("1.0");

  const callbacksRef = useRef({
    onUpdateState,
    onCommitPhase,
    onCommitLambda,
    onManualReference,
    onAddIntegralRegion,
    onCalibrateIntegral,
    onTelemetry,
    onRustFrameTiming,
    onCursorPpm,
    onSelectMultiplet,
    onHoverMultiplet,
  });
  callbacksRef.current = {
    onUpdateState,
    onCommitPhase,
    onCommitLambda,
    onManualReference,
    onAddIntegralRegion,
    onCalibrateIntegral,
    onTelemetry,
    onRustFrameTiming,
    onCursorPpm,
    onSelectMultiplet,
    onHoverMultiplet,
  };

  const requestBinaryFrame = useRef<() => void>(() => {});

  useEffect(() => {
    const fetchLatest = async (): Promise<void> => {
      if (inFlightRef.current) {
        queuedRequestRef.current = true;
        return;
      }
      inFlightRef.current = true;
      try {
        const container = containerRef.current;
        const cssW = Math.max(320, Math.floor(container?.clientWidth ?? 900));
        const dpr = Math.min(2, window.devicePixelRatio || 1);
        const numBins = Math.max(
          512,
          Math.min(2800, Math.round((cssW - PAD_LEFT - PAD_RIGHT) * dpr)),
        );
        const s = stateRef.current;
        const req: SpectraFrameRequest = {
          num_bins: numBins,
          ppm_left: s.ppmLeft,
          ppm_right: s.ppmRight,
          ph0_deg: s.ph0Deg,
          ph1_deg: s.ph1Deg,
          pivot_ppm: s.pivotPpm,
          arpls_enabled: s.arplsEnabled,
          arpls_log10_lambda: s.arplsLog10Lambda,
          solvent_ref_ppm: s.solventRefPpm,
          dragging_phase: draggingPhaseRef.current,
        };
        const { envelope, ipcMs } = await fetchSpectraFrameBinary(req);
        envelopeRef.current = envelope;
        layer0DirtyRef.current = true;
        setLastIpcMs(ipcMs);
        setLastPayloadBytes(envelope.byteLength);
        if (!assignModeRef.current) {
          setEphemeralIpcTiming(ipcMs, envelope.byteLength);
        }
        callbacksRef.current.onRustFrameTiming?.(ipcMs, envelope.byteLength);
        schedulerRef.current?.markDirty();
      } finally {
        inFlightRef.current = false;
        if (queuedRequestRef.current) {
          queuedRequestRef.current = false;
          void fetchLatest();
        }
      }
    };

    requestBinaryFrame.current = () => {
      void fetchLatest();
    };

    void fetchLatest();
  }, []);

  useEffect(() => {
    requestBinaryFrame.current();
  }, [
    state.ppmLeft,
    state.ppmRight,
    state.ph0Deg,
    state.ph1Deg,
    state.pivotPpm,
    state.arplsEnabled,
    state.arplsLog10Lambda,
    state.solventRefPpm,
    state.recipeVersion,
  ]);

  useLayoutEffect(() => {
    const dock = hudDockRef.current;
    if (dock) {
      dockHeightRef.current = dock.getBoundingClientRect().height;
    }
    const topHud = topHudRef.current;
    if (topHud) {
      topHudHeightRef.current = topHud.getBoundingClientRect().height;
    }
    layer0DirtyRef.current = true;
    schedulerRef.current?.markDirty();
  }, [state.activeHud, state.loadedFolder, state.digmod, state.autoPhaseMethod, assignMode]);

  useEffect(() => {
    if (assignMode) {
      setRefPopover(null);
      setCalPopover(null);
    }
  }, [assignMode]);

  useEffect(() => {
    layer0DirtyRef.current = true;
    schedulerRef.current?.markDirty();
  }, [
    state.yScale,
    state.crosshairEnabled,
    state.boxZoomActive,
    state.manualRefActive,
    state.integrateActive,
    state.activeHud,
    state.nucleus,
    printPreviewLock,
    theme,
    multiplets,
    armedMultipletId,
    highlightedMultipletIds,
    assignedMultipletIds,
  ]);

  useEffect(() => {
    const finishSliders = (): void => {
      if (draggingPhaseRef.current && !phaseDragRef.current) {
        draggingPhaseRef.current = false;
        const s = stateRef.current;
        callbacksRef.current.onCommitPhase(s.ph0Deg, s.ph1Deg);
      }
      if (draggingLambdaRef.current) {
        draggingLambdaRef.current = false;
        callbacksRef.current.onCommitLambda(stateRef.current.arplsLog10Lambda);
      }
    };
    window.addEventListener("pointerup", finishSliders);
    window.addEventListener("pointercancel", finishSliders);
    return () => {
      window.removeEventListener("pointerup", finishSliders);
      window.removeEventListener("pointercancel", finishSliders);
    };
  }, []);

  useEffect(() => {
    const container = containerRef.current;
    const canvas = canvasRef.current;
    if (!container || !canvas) return;

    const layer0 = document.createElement("canvas");
    layer0CanvasRef.current = layer0;

    const refreshCachedRect = (): void => {
      const r = container.getBoundingClientRect();
      cachedRectRef.current = { left: r.left, top: r.top, width: r.width, height: r.height };
    };
    refreshCachedRect();

    const xToPpm = (xCss: number, cssW: number): number => {
      const plotW = Math.max(1, cssW - PAD_LEFT - PAD_RIGHT);
      const frac = Math.max(0, Math.min(1, (xCss - PAD_LEFT) / plotW));
      const s = stateRef.current;
      const left = envelopeRef.current?.ppmLeft ?? s.ppmLeft;
      const right = envelopeRef.current?.ppmRight ?? s.ppmRight;
      return left - frac * (left - right);
    };

    const ppmToX = (ppm: number, cssW: number, left: number, right: number): number => {
      const plotW = Math.max(1, cssW - PAD_LEFT - PAD_RIGHT);
      const frac = (left - ppm) / Math.max(1e-5, left - right);
      return PAD_LEFT + frac * plotW;
    };

    // ---------------------------------------------------------------------------------------
    // Layer 0: Offscreen NMR grid + trace + multiplet bands + peak ticks + integral curves
    // ---------------------------------------------------------------------------------------
    const rasterizeLayer0 = (cssW: number, cssH: number, dpr: number, padTop: number, padBottom: number): void => {
      const targetW = Math.max(1, Math.round(cssW * dpr));
      const targetH = Math.max(1, Math.round(cssH * dpr));
      if (layer0.width !== targetW || layer0.height !== targetH) {
        layer0.width = targetW;
        layer0.height = targetH;
      }
      const ctx = layer0.getContext("2d");
      if (!ctx) return;

      const s = stateRef.current;
      const isPrint = printLockRef.current;
      const pal = canvasPalette(themeRef.current);
      const plotW = Math.max(1, cssW - PAD_LEFT - PAD_RIGHT);
      const plotH = Math.max(1, cssH - padTop - padBottom);
      const env = envelopeRef.current;
      const hasNegativePeaks = env ? env.yMin < -0.25 * Math.max(1e-6, env.yMax) : false;
      const baselineY = padTop + plotH * (hasNegativePeaks ? 0.56 : 0.84);

      ctx.save();
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

      ctx.fillStyle = isPrint ? "#FFFFFF" : pal.paper;
      ctx.fillRect(0, 0, cssW, cssH);

      const ppmL = env?.ppmLeft ?? s.ppmLeft;
      const ppmR = env?.ppmRight ?? s.ppmRight;
      const span = Math.max(MIN_BOX_ZOOM_SPAN_PPM, ppmL - ppmR);
      const rawStep = span / Math.max(4, Math.floor(plotW / 95));
      const mag = 10 ** Math.floor(Math.log10(rawStep));
      const norm = rawStep / mag;
      const niceStep = norm < 1.5 ? mag : norm < 3.5 ? 2 * mag : norm < 7.5 ? 5 * mag : 10 * mag;
      const firstTick = Math.floor(ppmL / niceStep) * niceStep;

      ctx.font = '500 10.5px "JetBrains Mono", monospace';
      ctx.textAlign = "center";
      ctx.textBaseline = "top";

      for (let tick = firstTick; tick >= ppmR - 1e-6; tick -= niceStep) {
        const x = ppmToX(tick, cssW, ppmL, ppmR);
        if (x < PAD_LEFT - 1 || x > cssW - PAD_RIGHT + 1) continue;

        if (!isPrint) {
          ctx.strokeStyle = pal.grid;
          ctx.lineWidth = 1;
          ctx.beginPath();
          ctx.moveTo(x, padTop);
          ctx.lineTo(x, cssH - padBottom);
          ctx.stroke();
        }

        ctx.strokeStyle = isPrint ? "#000000" : pal.axis;
        ctx.lineWidth = 1;
        ctx.beginPath();
        ctx.moveTo(x, cssH - padBottom);
        ctx.lineTo(x, cssH - padBottom + 5);
        ctx.stroke();

        ctx.fillStyle = isPrint ? "#000000" : pal.axisLabel;
        const decimals = niceStep < 0.001 ? 4 : niceStep < 0.01 ? 3 : niceStep < 0.1 ? 2 : niceStep < 1 ? 1 : 0;
        ctx.fillText(tick.toFixed(decimals), x, cssH - padBottom + 8);
      }

      ctx.strokeStyle = isPrint ? "#000000" : pal.axis;
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(PAD_LEFT, cssH - padBottom);
      ctx.lineTo(cssW - PAD_RIGHT, cssH - padBottom);
      ctx.stroke();

      ctx.fillStyle = isPrint ? "#000000" : pal.axisLabel;
      ctx.textAlign = "right";
      ctx.fillText("δ (ppm)", cssW - PAD_RIGHT, cssH - padBottom + 22);

      // Draw multiplet bands, peak ticks, brackets & integral step curves with greedy horizontal de-overlapping
      const mults = multipletsRef.current;
      const isProton = isProtonSpectrum(s.nucleus);
      const boxes: IntegralBadgeBox[] = [];
      if (mults.length > 0 && !isPrint) {
        const armedId = armedMultipletRef.current;
        const hlSet = highlightedMultipletsRef.current;
        const assignedSet = assignedMultipletsRef.current;
        const visible = mults
          .map((m) => {
            const xHi = ppmToX(m.ppm_high, cssW, ppmL, ppmR);
            const xLo = ppmToX(m.ppm_low, cssW, ppmL, ppmR);
            const xMin = Math.max(PAD_LEFT, Math.min(xHi, xLo));
            const xMax = Math.min(cssW - PAD_RIGHT, Math.max(xHi, xLo));
            const xMid = ppmToX(m.ppm_center, cssW, ppmL, ppmR);
            return { m, xMin, xMax, xMid };
          })
          .filter((item) => item.xMax >= PAD_LEFT && item.xMin <= cssW - PAD_RIGHT)
          .sort((a, b) => a.xMid - b.xMid);

        const topRowEndX = [-Infinity, -Infinity, -Infinity];
        const badgeRowEndX = [-Infinity, -Infinity];
        const minLabelGap = 4;

        for (const { m, xMin, xMax, xMid } of visible) {
          const isArmed = armedId === m.id;
          const isHl = hlSet?.has(m.id) ?? false;
          const isAssigned = assignedSet?.has(m.id) ?? false;
          const bandW = Math.max(6, xMax - xMin);
          const displayLabel = multipletDisplayLabel(m);
          const rawNormH = multipletNormalizedH(m);

          // Translucent vertical multiplet band
          ctx.fillStyle = isArmed || isHl
            ? pal.selectionSoft
            : isAssigned
              ? "rgba(16, 185, 129, 0.14)"
              : pal.selectionFaint;
          ctx.fillRect(xMin, padTop, bandW, plotH);

          // Greedy horizontal de-overlapping for top δ shift labels (up to 3 staggered rows)
          const ppmText = `${m.ppm_center.toFixed(2)}`;
          const labelW = Math.ceil(ppmText.length * 6.0 + 6);
          const halfW = labelW * 0.5;
          let labelX = Math.max(PAD_LEFT + halfW, Math.min(cssW - PAD_RIGHT - halfW, xMid));
          let chosenRow = -1;
          for (let r = 0; r < topRowEndX.length; r++) {
            if (labelX - halfW >= topRowEndX[r]! + minLabelGap) {
              chosenRow = r;
              break;
            }
          }
          if (chosenRow === -1) {
            chosenRow = 0;
            for (let r = 1; r < topRowEndX.length; r++) {
              if (topRowEndX[r]! < topRowEndX[chosenRow]!) chosenRow = r;
            }
            labelX = Math.min(
              cssW - PAD_RIGHT - halfW,
              Math.max(labelX, topRowEndX[chosenRow]! + minLabelGap + halfW),
            );
          }
          topRowEndX[chosenRow] = labelX + halfW;

          const labelY = padTop + 1 + chosenRow * 12;
          const tickColor = isArmed || isHl ? pal.selection : isAssigned ? "#10b981" : pal.axisLabel;
          ctx.strokeStyle = tickColor;
          ctx.lineWidth = isArmed || isHl ? 1.5 : 1;
          ctx.beginPath();
          ctx.moveTo(labelX, labelY + 11);
          ctx.lineTo(xMid, labelY + 18);
          ctx.stroke();

          ctx.fillStyle = tickColor;
          ctx.font = '600 9.5px "JetBrains Mono", monospace';
          ctx.textAlign = "center";
          ctx.textBaseline = "top";
          ctx.fillText(ppmText, labelX, labelY);

          if (!isProton) continue;

          // Sigmoid-like integral step curve over the multiplet region (1H only)
          const stepHVal = rawNormH ?? 1.0;
          const stepBaseY = Math.min(cssH - padBottom - 10, baselineY + 8);
          const stepH = Math.min(28, Math.max(8, stepHVal * 7));
          ctx.strokeStyle = isArmed || isHl ? pal.selection : "#0f766e";
          ctx.lineWidth = 1.25;
          ctx.beginPath();
          ctx.moveTo(xMin, stepBaseY);
          ctx.bezierCurveTo(
            xMin + bandW * 0.45,
            stepBaseY,
            xMin + bandW * 0.55,
            stepBaseY - stepH,
            xMax,
            stepBaseY - stepH,
          );
          ctx.stroke();

          // Multiplet bracket & clickable H-count badge just above the ppm axis (2-row greedy de-overlap)
          const bracketY = cssH - padBottom - 16;
          ctx.strokeStyle = isArmed || isHl ? pal.selection : "#0f766e";
          ctx.lineWidth = 1.2;
          ctx.beginPath();
          ctx.moveTo(xMin, bracketY - 3);
          ctx.lineTo(xMin, bracketY);
          ctx.lineTo(xMax, bracketY);
          ctx.lineTo(xMax, bracketY - 3);
          ctx.stroke();

          const hText = rawNormH != null ? `${rawNormH.toFixed(1)}H` : "—";
          const bw = Math.max(28, Math.ceil(hText.length * 6.2 + 8));
          let bx = Math.max(PAD_LEFT, Math.min(cssW - PAD_RIGHT - bw, xMid - bw * 0.5));
          let badgeRow = -1;
          for (let r = 0; r < badgeRowEndX.length; r++) {
            if (bx >= badgeRowEndX[r]! + minLabelGap) {
              badgeRow = r;
              break;
            }
          }
          if (badgeRow === -1) {
            badgeRow = badgeRowEndX[1]! < badgeRowEndX[0]! ? 1 : 0;
            bx = Math.min(cssW - PAD_RIGHT - bw, Math.max(bx, badgeRowEndX[badgeRow]! + minLabelGap));
          }
          badgeRowEndX[badgeRow] = bx + bw;
          const by = badgeRow === 0 ? bracketY + 2 : bracketY - 16;

          ctx.fillStyle = isArmed || isHl ? pal.selection : pal.pillBg;
          ctx.fillRect(bx, by, bw, 13);
          ctx.fillStyle = isArmed || isHl ? "#ffffff" : pal.pillText;
          ctx.font = '600 9px "JetBrains Mono", monospace';
          ctx.textAlign = "center";
          ctx.textBaseline = "middle";
          ctx.fillText(hText, bx + bw * 0.5, by + 6.5);
          boxes.push({ id: m.id, label: displayLabel, x: bx, y: by, w: bw, h: 13, currentH: rawNormH ?? 1.0 });
        }
      }
      integralBoxesRef.current = boxes;

      if (!assignModeRef.current && s.activeHud === "phase" && !isPrint) {
        const pivotX = ppmToX(s.pivotPpm, cssW, ppmL, ppmR);
        if (pivotX >= PAD_LEFT && pivotX <= cssW - PAD_RIGHT) {
          ctx.save();
          ctx.strokeStyle = pal.accent;
          ctx.setLineDash([4, 4]);
          ctx.lineWidth = 1.25;
          ctx.beginPath();
          ctx.moveTo(pivotX, padTop);
          ctx.lineTo(pivotX, cssH - padBottom);
          ctx.stroke();
          ctx.restore();
        }
      }

      if (env && env.numBins > 0) {
        const bins = env.minMaxBins;
        const n = env.numBins;
        const maxAbs = Math.max(1e-6, Math.abs(env.yMax), Math.abs(env.yMin));
        const yPxPerUnit = ((plotH * (hasNegativePeaks ? 0.42 : 0.72)) / maxAbs) * s.yScale;

        ctx.save();
        ctx.beginPath();
        ctx.rect(PAD_LEFT, padTop, plotW, plotH);
        ctx.clip();

        ctx.strokeStyle = isPrint ? "#000000" : pal.trace;
        ctx.lineWidth = isPrint ? 0.9 : 1.15;
        ctx.lineJoin = "bevel";
        ctx.beginPath();

        for (let i = 0; i < n; i++) {
          const x = PAD_LEFT + (i / Math.max(1, n - 1)) * plotW;
          const vMin = bins[i * 2]!;
          const vMax = bins[i * 2 + 1]!;
          const yLow = baselineY - vMin * yPxPerUnit;
          const yHigh = baselineY - vMax * yPxPerUnit;
          if (i === 0) {
            ctx.moveTo(x, yLow);
            ctx.lineTo(x, yHigh);
          } else {
            ctx.lineTo(x, yLow);
            ctx.lineTo(x, yHigh);
          }
        }
        ctx.stroke();
        ctx.restore();
      }

      ctx.restore();
      layer0DirtyRef.current = false;
    };

    // ---------------------------------------------------------------------------------------
    // Layer 1: Blit Layer-0 + draw crosshair & active zoom/integrate drag box (< 0.15 ms!)
    // ---------------------------------------------------------------------------------------
    const drawFrame = (): void => {
      const rect = cachedRectRef.current;
      const cssW = Math.max(1, Math.floor(rect.width));
      const cssH = Math.max(1, Math.floor(rect.height));
      const dpr = Math.min(3, window.devicePixelRatio || 1);

      const targetW = Math.round(cssW * dpr);
      const targetH = Math.round(cssH * dpr);
      if (canvas.width !== targetW || canvas.height !== targetH) {
        canvas.width = targetW;
        canvas.height = targetH;
        layer0DirtyRef.current = true;
      }

      const s = stateRef.current;
      const isPrint = printLockRef.current;
      const pal = canvasPalette(themeRef.current);
      const padTop = padTopFor(topHudHeightRef.current, assignModeRef.current);
      const padBottom = padBottomFor(s.activeHud, dockHeightRef.current, assignModeRef.current);
      const axisY = cssH - padBottom;
      canvas.dataset.padTop = String(padTop);
      canvas.dataset.axisY = String(axisY);
      canvas.dataset.labelBottomY = String(axisY + 33);

      if (layer0DirtyRef.current) {
        rasterizeLayer0(cssW, cssH, dpr, padTop, padBottom);
      }

      const ctx = canvas.getContext("2d");
      if (!ctx) return;

      ctx.save();
      ctx.setTransform(1, 0, 0, 1, 0, 0);
      ctx.drawImage(layer0, 0, 0);
      ctx.restore();

      const plotW = Math.max(1, cssW - PAD_LEFT - PAD_RIGHT);
      const plotH = Math.max(1, cssH - padTop - padBottom);
      const env = envelopeRef.current;
      const ppmL = env?.ppmLeft ?? s.ppmLeft;
      const ppmR = env?.ppmRight ?? s.ppmRight;

      ctx.save();
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

      if (boxZoomDragRef.current) {
        const drag = boxZoomDragRef.current;
        const xA = Math.min(drag.startX, drag.currentX);
        const xB = Math.max(drag.startX, drag.currentX);
        ctx.fillStyle = drag.mode === "integrate" ? "rgba(15, 118, 110, 0.14)" : pal.selectionFaint;
        ctx.fillRect(xA, padTop, xB - xA, plotH);
        ctx.strokeStyle = drag.mode === "integrate" ? "#0f766e" : pal.selection;
        ctx.lineWidth = 1.25;
        ctx.strokeRect(xA, padTop, xB - xA, plotH);
      }

      if (s.crosshairEnabled && cursorPxRef.current && !isPrint) {
        const { x, y } = cursorPxRef.current;
        if (x >= PAD_LEFT && x <= cssW - PAD_RIGHT && y >= padTop && y <= cssH - padBottom) {
          const isManualRef = !assignModeRef.current && s.manualRefActive;
          ctx.save();
          ctx.strokeStyle = isManualRef ? pal.accent : pal.axis;
          ctx.setLineDash([3, 3]);
          ctx.lineWidth = 1;
          ctx.beginPath();
          ctx.moveTo(x, padTop);
          ctx.lineTo(x, cssH - padBottom);
          ctx.moveTo(PAD_LEFT, y);
          ctx.lineTo(cssW - PAD_RIGHT, y);
          ctx.stroke();
          ctx.setLineDash([]);
          const ppmHere = ppmL - ((x - PAD_LEFT) / plotW) * (ppmL - ppmR);
          const label = isManualRef ? `Ref δ ${ppmHere.toFixed(3)} ppm` : `δ ${ppmHere.toFixed(3)} ppm`;
          const pillW = Math.max(92, Math.ceil(label.length * 6.8 + 16));
          const lx = Math.max(PAD_LEFT + 4, Math.min(x + 8, cssW - PAD_RIGHT - pillW - 4));
          ctx.fillStyle = pal.pillBg;
          ctx.fillRect(lx, padTop + 4, pillW, 17);
          ctx.fillStyle = pal.pillText;
          ctx.font = '600 10.5px "JetBrains Mono", monospace';
          ctx.textAlign = "left";
          ctx.textBaseline = "middle";
          ctx.fillText(label, lx + 6, padTop + 12.5);
          ctx.restore();
        }
      }

      ctx.restore();
    };

    const scheduler = new DemandScheduler(
      () => drawFrame(),
      (t) => {
        if (!assignModeRef.current) setEphemeralTelemetry(t);
        callbacksRef.current.onTelemetry?.(t);
      },
    );
    schedulerRef.current = scheduler;
    scheduler.markDirty();

    const resizeObserver = new ResizeObserver(() => {
      refreshCachedRect();
      const dock = hudDockRef.current;
      if (dock) dockHeightRef.current = dock.getBoundingClientRect().height;
      const topHud = topHudRef.current;
      if (topHud) topHudHeightRef.current = topHud.getBoundingClientRect().height;
      layer0DirtyRef.current = true;
      scheduler.markDirty();
      requestBinaryFrame.current();
    });
    resizeObserver.observe(container);

    const onWindowResize = (): void => refreshCachedRect();
    window.addEventListener("resize", onWindowResize);

    const dockResizeObserver = new ResizeObserver(() => {
      const dock = hudDockRef.current;
      if (dock) dockHeightRef.current = dock.getBoundingClientRect().height;
      const topHud = topHudRef.current;
      if (topHud) topHudHeightRef.current = topHud.getBoundingClientRect().height;
      layer0DirtyRef.current = true;
      scheduler.markDirty();
    });
    if (hudDockRef.current) {
      dockResizeObserver.observe(hudDockRef.current);
    }
    if (topHudRef.current) {
      dockResizeObserver.observe(topHudRef.current);
    }

    const clampPpmWindow = (
      left: number,
      right: number,
      fullLeft: number,
      fullRight: number,
    ): { ppmLeft: number; ppmRight: number } => {
      const fullSpan = Math.max(MIN_BOX_ZOOM_SPAN_PPM, fullLeft - fullRight);
      const span = Math.max(MIN_BOX_ZOOM_SPAN_PPM, Math.min(fullSpan, left - right));
      const clampedLeft = Math.min(fullLeft, Math.max(fullRight + span, left));
      return { ppmLeft: clampedLeft, ppmRight: clampedLeft - span };
    };

    const detachTrackpad = attachSpectraTrackpadNormalizer(canvas, {
      onPanPpmFraction: (deltaFrac) => {
        const s = stateRef.current;
        const span = s.ppmLeft - s.ppmRight;
        const shift = -deltaFrac * span * 0.75;
        callbacksRef.current.onUpdateState(
          clampPpmWindow(s.ppmLeft + shift, s.ppmLeft + shift - span, s.fullPpmLeft, s.fullPpmRight),
        );
      },
      onZoomX: (factor, clientX) => {
        const rect = cachedRectRef.current;
        const anchorPpm = xToPpm(clientX - rect.left, rect.width);
        const s = stateRef.current;
        const curLeft = envelopeRef.current?.ppmLeft ?? s.ppmLeft;
        const curRight = envelopeRef.current?.ppmRight ?? s.ppmRight;
        const span = Math.max(MIN_BOX_ZOOM_SPAN_PPM, curLeft - curRight);
        const fullSpan = Math.max(MIN_BOX_ZOOM_SPAN_PPM, s.fullPpmLeft - s.fullPpmRight);
        const nextSpan = Math.max(MIN_BOX_ZOOM_SPAN_PPM, Math.min(fullSpan, span / factor));
        const frac = (curLeft - anchorPpm) / span;
        const nextLeft = anchorPpm + frac * nextSpan;
        callbacksRef.current.onUpdateState(
          clampPpmWindow(nextLeft, nextLeft - nextSpan, s.fullPpmLeft, s.fullPpmRight),
        );
      },
      onScaleY: (factor) => {
        const s = stateRef.current;
        const nextY = Math.max(0.15, Math.min(64, s.yScale * factor));
        callbacksRef.current.onUpdateState({ yScale: nextY });
      },
    });

    const findMultipletAtPpm = (ppm: number, cssW: number): MultipletDto | null => {
      const s = stateRef.current;
      const ppmL = envelopeRef.current?.ppmLeft ?? s.ppmLeft;
      const ppmR = envelopeRef.current?.ppmRight ?? s.ppmRight;
      const plotW = Math.max(1, cssW - PAD_LEFT - PAD_RIGHT);
      const padPpm = (6 / plotW) * Math.max(MIN_BOX_ZOOM_SPAN_PPM, ppmL - ppmR);
      let best: MultipletDto | null = null;
      let bestDist = Infinity;
      for (const m of multipletsRef.current) {
        if (ppm <= m.ppm_high + padPpm && ppm >= m.ppm_low - padPpm) {
          const dist = Math.abs(ppm - m.ppm_center);
          if (dist < bestDist) {
            best = m;
            bestDist = dist;
          }
        }
      }
      return best;
    };

    const onContextMenu = (e: MouseEvent): void => {
      if (!assignModeRef.current && stateRef.current.activeHud === "phase") {
        e.preventDefault();
      }
    };

    const onPointerDown = (e: PointerEvent): void => {
      setRefPopover(null);
      setCalPopover(null);
      const rect = cachedRectRef.current;
      const xCss = e.clientX - rect.left;
      const yCss = e.clientY - rect.top;
      const s = stateRef.current;

      // Check clickable integral calibration badge first (1H spectra only, when not in assign/phase/zoom mode)
      if (
        !assignModeRef.current &&
        isProtonSpectrum(s.nucleus) &&
        s.activeHud === "none" &&
        !s.manualRefActive &&
        !s.boxZoomActive &&
        !s.integrateActive
      ) {
        const hitBox = integralBoxesRef.current.find(
          (b) => xCss >= b.x && xCss <= b.x + b.w && yCss >= b.y && yCss <= b.y + b.h,
        );
        if (hitBox) {
          setCalDraft(hitBox.currentH.toFixed(1));
          setCalPopover({
            id: hitBox.id,
            label: hitBox.label,
            x: Math.min(hitBox.x, Math.max(12, rect.width - 180)),
            y: Math.max(12, hitBox.y - 70),
          });
          return;
        }
      }

      // Assign mode: clicking a multiplet band selects/arms it
      if (assignModeRef.current && e.button === 0) {
        const ppm = xToPpm(xCss, rect.width);
        const hitM = findMultipletAtPpm(ppm, rect.width);
        if (hitM) {
          callbacksRef.current.onSelectMultiplet?.(hitM.id);
          return;
        }
      }

      // Manual Reference mode: click peak -> open shift input popover
      if (!assignModeRef.current && s.manualRefActive && e.button === 0) {
        const clickedPpm = xToPpm(xCss, rect.width);
        setRefDraft((s.solventRefPpm ?? clickedPpm).toFixed(2));
        setRefPopover({
          clickedPpm,
          x: Math.max(12, Math.min(xCss, rect.width - 210)),
          y: Math.max(40, Math.min(yCss, rect.height - 130)),
        });
        return;
      }

      canvas.setPointerCapture(e.pointerId);

      if (!assignModeRef.current && s.activeHud === "phase") {
        const isPh1 = e.button === 2 || e.altKey;
        draggingPhaseRef.current = true;
        phaseDragRef.current = {
          startX: e.clientX,
          startY: e.clientY,
          origPh0: s.ph0Deg,
          origPh1: s.ph1Deg,
          isPh1,
        };
        return;
      }

      if (!assignModeRef.current && s.integrateActive && e.button === 0) {
        boxZoomDragRef.current = { startX: xCss, currentX: xCss, mode: "integrate" };
        scheduler.markDirty();
        return;
      }

      if (!assignModeRef.current && s.boxZoomActive && e.button === 0) {
        boxZoomDragRef.current = { startX: xCss, currentX: xCss, mode: "zoom" };
        scheduler.markDirty();
        return;
      }

      if (e.button === 0 || e.button === 1) {
        panDragRef.current = {
          startX: e.clientX,
          origLeft: envelopeRef.current?.ppmLeft ?? s.ppmLeft,
          origRight: envelopeRef.current?.ppmRight ?? s.ppmRight,
        };
      }
    };

    const onPointerMove = (e: PointerEvent): void => {
      const rect = cachedRectRef.current;
      const xCss = e.clientX - rect.left;
      const yCss = e.clientY - rect.top;
      cursorPxRef.current = { x: xCss, y: yCss };

      const ppm = xToPpm(xCss, rect.width);
      if (!assignModeRef.current) setEphemeralCursorPpm(ppm);
      callbacksRef.current.onCursorPpm?.(ppm);

      if (assignModeRef.current) {
        const m = findMultipletAtPpm(ppm, rect.width);
        callbacksRef.current.onHoverMultiplet?.(m?.id ?? null);
      }

      if (phaseDragRef.current) {
        const drag = phaseDragRef.current;
        const dy = drag.startY - e.clientY;
        const dx = e.clientX - drag.startX;
        const deltaDeg = dy * 0.45 + dx * 0.15;
        if (drag.isPh1) {
          callbacksRef.current.onUpdateState({
            ph1Deg: Math.max(-360, Math.min(360, drag.origPh1 + deltaDeg)),
          });
        } else {
          callbacksRef.current.onUpdateState({
            ph0Deg: Math.max(-180, Math.min(180, drag.origPh0 + deltaDeg)),
          });
        }
        return;
      }

      if (boxZoomDragRef.current) {
        boxZoomDragRef.current.currentX = xCss;
        scheduler.markDirty();
        return;
      }

      if (panDragRef.current) {
        const s = stateRef.current;
        const plotW = Math.max(1, rect.width - PAD_LEFT - PAD_RIGHT);
        const span = panDragRef.current.origLeft - panDragRef.current.origRight;
        const dxPx = e.clientX - panDragRef.current.startX;
        const shiftPpm = (dxPx / plotW) * span;
        callbacksRef.current.onUpdateState(
          clampPpmWindow(
            panDragRef.current.origLeft + shiftPpm,
            panDragRef.current.origRight + shiftPpm,
            s.fullPpmLeft,
            s.fullPpmRight,
          ),
        );
        return;
      }

      if (stateRef.current.crosshairEnabled) {
        scheduler.markDirty();
      }
    };

    const finishPointer = (e: PointerEvent, cancelled: boolean): void => {
      if (canvas.hasPointerCapture(e.pointerId)) {
        canvas.releasePointerCapture(e.pointerId);
      }
      panDragRef.current = null;
      if (phaseDragRef.current) {
        phaseDragRef.current = null;
        draggingPhaseRef.current = false;
        const s = stateRef.current;
        callbacksRef.current.onCommitPhase(s.ph0Deg, s.ph1Deg);
      }
      if (boxZoomDragRef.current) {
        const rect = cachedRectRef.current;
        const drag = boxZoomDragRef.current;
        const x1 = Math.min(drag.startX, drag.currentX);
        const x2 = Math.max(drag.startX, drag.currentX);
        boxZoomDragRef.current = null;
        if (!cancelled && x2 - x1 > 10) {
          const s = stateRef.current;
          let leftPpm = xToPpm(x1, rect.width);
          let rightPpm = xToPpm(x2, rect.width);
          if (drag.mode === "integrate") {
            callbacksRef.current.onAddIntegralRegion(Math.max(leftPpm, rightPpm), Math.min(leftPpm, rightPpm));
            callbacksRef.current.onUpdateState({ integrateActive: false });
          } else {
            if (leftPpm - rightPpm < MIN_BOX_ZOOM_SPAN_PPM) {
              const mid = 0.5 * (leftPpm + rightPpm);
              leftPpm = mid + MIN_BOX_ZOOM_SPAN_PPM * 0.5;
              rightPpm = mid - MIN_BOX_ZOOM_SPAN_PPM * 0.5;
            }
            callbacksRef.current.onUpdateState({
              ...clampPpmWindow(leftPpm, rightPpm, s.fullPpmLeft, s.fullPpmRight),
              boxZoomActive: false,
            });
          }
        } else {
          scheduler.markDirty();
        }
      }
    };

    const onPointerUp = (e: PointerEvent): void => finishPointer(e, false);
    const onPointerCancel = (e: PointerEvent): void => finishPointer(e, true);

    const onPointerLeave = (): void => {
      cursorPxRef.current = null;
      if (!assignModeRef.current) setEphemeralCursorPpm(null);
      callbacksRef.current.onCursorPpm?.(null);
      if (assignModeRef.current) callbacksRef.current.onHoverMultiplet?.(null);
      if (stateRef.current.crosshairEnabled) {
        scheduler.markDirty();
      }
    };

    canvas.addEventListener("contextmenu", onContextMenu);
    canvas.addEventListener("pointerdown", onPointerDown);
    canvas.addEventListener("pointermove", onPointerMove);
    canvas.addEventListener("pointerup", onPointerUp);
    canvas.addEventListener("pointercancel", onPointerCancel);
    canvas.addEventListener("pointerleave", onPointerLeave);

    return () => {
      resizeObserver.disconnect();
      dockResizeObserver.disconnect();
      window.removeEventListener("resize", onWindowResize);
      detachTrackpad();
      canvas.removeEventListener("contextmenu", onContextMenu);
      canvas.removeEventListener("pointerdown", onPointerDown);
      canvas.removeEventListener("pointermove", onPointerMove);
      canvas.removeEventListener("pointerup", onPointerUp);
      canvas.removeEventListener("pointercancel", onPointerCancel);
      canvas.removeEventListener("pointerleave", onPointerLeave);
      if (!assignModeRef.current) {
        setEphemeralCursorPpm(null);
      }
      scheduler.dispose();
    };
  }, []);

  return (
    <div
      ref={containerRef}
      className={`viewport-stage ${printPreviewLock ? "is-print-lock" : ""}`}
      aria-label={assignMode ? "BondSmith Assign Spectra Canvas" : "BondSmith 1D NMR Spectra Canvas"}
    >
      <canvas
        ref={canvasRef}
        className="viewport-canvas"
        style={{
          cursor:
            !assignMode && state.activeHud === "phase"
              ? "ns-resize"
              : !assignMode && (state.boxZoomActive || state.manualRefActive || state.integrateActive)
                ? "crosshair"
                : assignMode
                  ? "pointer"
                  : "default",
        }}
      />

      {!assignMode && (
        <div ref={topHudRef} className="spectra-badge-bar">
          <span className="spectra-pill-badge">
            {state.nucleus} {state.spectrometerMhz.toFixed(1)} MHz · {state.solventName} (
            {state.solventRefMatched && state.solventRefPpm != null
              ? `${state.solventRefPpm.toFixed(2)} ppm · Fulmer 2010`
              : "unreferenced"}
            )
          </span>
          {!state.loadedFolder && (
            <span className="spectra-pill-badge subtle">Synthetic preview</span>
          )}
          <span className="spectra-badge-spacer" />
          {state.loadedFolder && (
            <>
              <button type="button" className="spectra-import-btn is-primary" onClick={onPickBrukerFolder}>
                Open Bruker Folder…
              </button>
              <button type="button" className="spectra-import-btn" onClick={onPickBrukerFile}>
                Open ZIP / File…
              </button>
            </>
          )}
          {state.digmod === 3 && (
            <span className="spectra-pill-badge subtle">
              baseopt DIGMOD=3 {state.baseoptAlreadyShifted ? "(guard: shifted)" : "(guard: active)"}
            </span>
          )}
          {state.autoPhaseMethod === "wing_symmetry" && (
            <span className="spectra-pill-badge subtle">DEPT WingSymmetry</span>
          )}
          <span className="spectra-pill-badge mono">
            NMR1 {(lastPayloadBytes / 1024).toFixed(1)} KB · {lastIpcMs.toFixed(2)} ms
          </span>
        </div>
      )}

      {/* Manual Shift Reference popover */}
      {!assignMode && refPopover && (
        <form
          className="spectra-inline-popover"
          style={{ left: refPopover.x, top: refPopover.y }}
          onSubmit={(e) => {
            e.preventDefault();
            const target = Number(refDraft);
            if (Number.isFinite(target)) {
              const delta = target - refPopover.clickedPpm;
              onManualReference(delta);
              onUpdateState({ manualRefActive: false });
            }
            setRefPopover(null);
          }}
        >
          <div className="popover-section-title">
            Reference δ {refPopover.clickedPpm.toFixed(3)} ppm to:
          </div>
          <input
            autoFocus
            type="number"
            step="0.001"
            className="mono-input"
            value={refDraft}
            aria-label="Target chemical shift in ppm"
            onChange={(e) => setRefDraft(e.target.value)}
            onKeyDown={(e) => {
              e.stopPropagation();
              if (e.key === "Escape") setRefPopover(null);
            }}
          />
          <div className="popover-btn-row">
            <button type="button" className="secondary-btn" onClick={() => setRefPopover(null)}>
              Cancel
            </button>
            <button type="submit" className="primary-btn">
              Apply Shift
            </button>
          </div>
        </form>
      )}

      {/* Integral H calibration popover */}
      {!assignMode && isProtonSpectrum(state.nucleus) && calPopover && (
        <form
          className="spectra-inline-popover"
          style={{ left: calPopover.x, top: calPopover.y }}
          onSubmit={(e) => {
            e.preventDefault();
            const refH = Number(calDraft);
            if (Number.isFinite(refH) && refH > 0) {
              onCalibrateIntegral(calPopover.id, refH);
            }
            setCalPopover(null);
          }}
        >
          <div className="popover-section-title">Calibrate {calPopover.label} Integral (H)</div>
          <input
            autoFocus
            type="number"
            step="0.5"
            min="0.1"
            className="mono-input"
            value={calDraft}
            aria-label="Reference proton count"
            onChange={(e) => setCalDraft(e.target.value)}
            onKeyDown={(e) => {
              e.stopPropagation();
              if (e.key === "Escape") setCalPopover(null);
            }}
          />
          <div className="popover-btn-row">
            <button type="button" className="secondary-btn" onClick={() => setCalPopover(null)}>
              Cancel
            </button>
            <button type="submit" className="primary-btn">
              Set H
            </button>
          </div>
        </form>
      )}

      {!assignMode && (
        <div ref={hudDockRef} className="spectra-hud-dock">
          {state.activeHud === "phase" && (
            <div className="spectra-floating-hud">
              <div className="hud-header">
                <strong>Phase</strong>
                <span className="hud-hint">Drag: PH0 · ⌥/Right-drag: PH1</span>
                <span className="hud-metric">Rust: {lastIpcMs.toFixed(2)} ms</span>
              </div>
              <div className="hud-controls">
                <label className="hud-slider">
                  <span>PH0 {state.ph0Deg.toFixed(1)}°</span>
                  <input
                    type="range"
                    min={-180}
                    max={180}
                    step={0.5}
                    value={state.ph0Deg}
                    onPointerDown={() => {
                      draggingPhaseRef.current = true;
                    }}
                    onPointerUp={(e) => {
                      draggingPhaseRef.current = false;
                      onCommitPhase(Number((e.target as HTMLInputElement).value), state.ph1Deg);
                    }}
                    onPointerCancel={() => {
                      draggingPhaseRef.current = false;
                      onCommitPhase(stateRef.current.ph0Deg, stateRef.current.ph1Deg);
                    }}
                    onKeyUp={(e) => {
                      onCommitPhase(Number((e.target as HTMLInputElement).value), state.ph1Deg);
                    }}
                    onChange={(e) => onUpdateState({ ph0Deg: Number(e.target.value) })}
                  />
                </label>
                <label className="hud-slider">
                  <span>PH1 {state.ph1Deg.toFixed(1)}°</span>
                  <input
                    type="range"
                    min={-360}
                    max={360}
                    step={0.5}
                    value={state.ph1Deg}
                    onPointerDown={() => {
                      draggingPhaseRef.current = true;
                    }}
                    onPointerUp={(e) => {
                      draggingPhaseRef.current = false;
                      onCommitPhase(state.ph0Deg, Number((e.target as HTMLInputElement).value));
                    }}
                    onPointerCancel={() => {
                      draggingPhaseRef.current = false;
                      onCommitPhase(stateRef.current.ph0Deg, stateRef.current.ph1Deg);
                    }}
                    onKeyUp={(e) => {
                      onCommitPhase(state.ph0Deg, Number((e.target as HTMLInputElement).value));
                    }}
                    onChange={(e) => onUpdateState({ ph1Deg: Number(e.target.value) })}
                  />
                </label>
                <button type="button" className="hud-btn" onClick={onAutoPhase}>
                  ⇧P Auto
                </button>
                <button
                  type="button"
                  className="hud-btn"
                  onClick={() => {
                    onUpdateState({ ph0Deg: 0, ph1Deg: 0 });
                    onCommitPhase(0, 0);
                  }}
                >
                  Zero
                </button>
              </div>
            </div>
          )}

          {state.activeHud === "baseline" && (
            <div className="spectra-floating-hud">
              <div className="hud-header">
                <strong>Baseline · arPLS</strong>
                <span className="hud-hint">smoothness λ: release slider to apply</span>
                <span className="hud-metric">λ = 10^{state.arplsLog10Lambda.toFixed(1)}</span>
              </div>
              <div className="hud-controls">
                <label className="hud-toggle">
                  <input
                    type="checkbox"
                    checked={state.arplsEnabled}
                    onChange={(e) => onToggleBaseline(e.target.checked)}
                  />
                  <span>Enable arPLS</span>
                </label>
                <label className="hud-slider">
                  <span>log₁₀(λ)</span>
                  <input
                    type="range"
                    min={3}
                    max={9}
                    step={0.1}
                    value={state.arplsLog10Lambda}
                    disabled={!state.arplsEnabled}
                    onPointerDown={() => {
                      draggingLambdaRef.current = true;
                    }}
                    onChange={(e) => onUpdateState({ arplsLog10Lambda: Number(e.target.value) })}
                    onPointerUp={(e) => {
                      draggingLambdaRef.current = false;
                      onCommitLambda(Number((e.target as HTMLInputElement).value));
                    }}
                    onPointerCancel={() => {
                      draggingLambdaRef.current = false;
                      onCommitLambda(stateRef.current.arplsLog10Lambda);
                    }}
                    onKeyUp={(e) => onCommitLambda(Number((e.target as HTMLInputElement).value))}
                  />
                </label>
              </div>
            </div>
          )}

          <div className="spectra-pill-bar" role="toolbar" aria-label="1D NMR quick actions">
            <button
              type="button"
              className={`pill-action ${state.activeHud === "phase" ? "is-active" : ""}`}
              onClick={() =>
                onUpdateState({
                  activeHud: state.activeHud === "phase" ? "none" : "phase",
                  boxZoomActive: false,
                  manualRefActive: false,
                  integrateActive: false,
                })
              }
            >
              <kbd>P</kbd> Phase
            </button>
            <button type="button" className="pill-action" onClick={onAutoPhase}>
              <kbd>⇧P</kbd> Auto-Phase
            </button>
            <button
              type="button"
              className={`pill-action ${state.activeHud === "baseline" ? "is-active" : ""}`}
              onClick={() =>
                onUpdateState({
                  activeHud: state.activeHud === "baseline" ? "none" : "baseline",
                  boxZoomActive: false,
                  manualRefActive: false,
                  integrateActive: false,
                })
              }
            >
              <kbd>B</kbd> Baseline
            </button>
            <button type="button" className="pill-action" onClick={onSolventLockRef}>
              <kbd>L</kbd> Lock-Ref
            </button>
            <button
              type="button"
              className={`pill-action ${state.manualRefActive ? "is-active" : ""}`}
              onClick={() =>
                onUpdateState({
                  manualRefActive: !state.manualRefActive,
                  boxZoomActive: false,
                  integrateActive: false,
                  activeHud: "none",
                })
              }
              title="Click a peak to set manual shift reference (R)"
            >
              <kbd>R</kbd> Ref
            </button>
            <button
              type="button"
              className="pill-action"
              onClick={() => onAnalyzeMultiplets()}
              title="Auto-pick peaks & multiplets (M)"
            >
              <kbd>M</kbd> Auto-Pick
            </button>
            <button
              type="button"
              className={`pill-action ${state.integrateActive ? "is-active" : ""}`}
              onClick={() =>
                onUpdateState({
                  integrateActive: !state.integrateActive,
                  boxZoomActive: false,
                  manualRefActive: false,
                  activeHud: "none",
                })
              }
              title="Drag across a signal to add an integral region (I)"
            >
              <kbd>I</kbd> Integrate
            </button>
            <button type="button" className="pill-action" onClick={onFullSpectrum}>
              <kbd>F</kbd> Full
            </button>
            <button
              type="button"
              className={`pill-action ${state.boxZoomActive ? "is-active" : ""}`}
              onClick={() =>
                onUpdateState({
                  boxZoomActive: !state.boxZoomActive,
                  manualRefActive: false,
                  integrateActive: false,
                  ...(state.boxZoomActive ? {} : { activeHud: "none" }),
                })
              }
            >
              <kbd>Z</kbd> Box Zoom
            </button>
          </div>
        </div>
      )}

      {!state.loadedFolder && !assignMode && (
        <div className="spectra-empty-card" role="region" aria-label="Import NMR data">
          <strong>Import a 1D NMR spectrum</strong>
          <span>
            Drop a Bruker experiment folder, a sample folder with several experiments, a zipped folder, or the
            fid / acqus / pdata/1/1r file anywhere in the window.
          </span>
          <div className="spectra-empty-actions">
            <button type="button" className="primary-btn" onClick={onPickBrukerFolder}>
              Open Bruker Folder…
            </button>
            <button type="button" className="secondary-btn" onClick={onPickBrukerFile}>
              Open ZIP / File…
            </button>
          </div>
        </div>
      )}
    </div>
  );
};

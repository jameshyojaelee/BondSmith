import React, { useEffect, useLayoutEffect, useRef, useState } from "react";
import {
  fetchSpectraFrameBinary,
  type SpectraFrameRequest,
} from "../ipc/client";
import type { DecodedNmrEnvelope } from "../ipc/wire";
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
  readonly activeHud: ActiveSpectraHud;
  readonly loadedFolder: string | null;
  readonly recipeVersion: number;
}

export interface SpectraCanvasProps {
  readonly state: SpectraState;
  readonly printPreviewLock: boolean;
  readonly theme: ResolvedTheme;
  readonly onUpdateState: (patch: Partial<SpectraState>) => void;
  readonly onCommitPhase: (ph0Deg: number, ph1Deg: number) => void;
  /** Same handler as the Inspector arPLS toggle (always reaches `spectra_update_recipe`). */
  readonly onToggleBaseline: (enabled: boolean) => void;
  readonly onCommitLambda: (log10Lambda: number) => void;
  readonly onAutoPhase: () => void;
  readonly onSolventLockRef: () => void;
  readonly onFullSpectrum: () => void;
  /** Native folder picker (expno, sample folder with several expnos). */
  readonly onPickBrukerFolder: () => void;
  /** Native file picker (.zip of a Bruker folder, or fid / acqus / 1r inside one). */
  readonly onPickBrukerFile: () => void;
  readonly onTelemetry: (telemetry: SchedulerTelemetry) => void;
  readonly onRustFrameTiming: (ipcMs: number, byteLength: number) => void;
  readonly onCursorPpm: (ppm: number | null) => void;
}

const PAD_LEFT = 18;
const PAD_RIGHT = 18;
const PAD_TOP = 26;
// Room below the ppm axis for the floating quick-action pill bar (and expanded Phase/Baseline HUD).
const PAD_BOTTOM_MIN = 88;
const PAD_BOTTOM_CLEARANCE = 48;
const FALLBACK_DOCK_COMPACT = 48;
const FALLBACK_DOCK_HUD = 136;
const MIN_BOX_ZOOM_SPAN_PPM = 0.005;

function padBottomFor(hud: ActiveSpectraHud, measuredDockHeight: number): number {
  const dockHeight =
    measuredDockHeight > 0
      ? measuredDockHeight
      : hud !== "none"
        ? FALLBACK_DOCK_HUD
        : FALLBACK_DOCK_COMPACT;
  return Math.max(PAD_BOTTOM_MIN, Math.ceil(dockHeight) + PAD_BOTTOM_CLEARANCE);
}

export const SpectraCanvas: React.FC<SpectraCanvasProps> = ({
  state,
  printPreviewLock,
  theme,
  onUpdateState,
  onCommitPhase,
  onToggleBaseline,
  onCommitLambda,
  onAutoPhase,
  onSolventLockRef,
  onFullSpectrum,
  onPickBrukerFolder,
  onPickBrukerFile,
  onTelemetry,
  onRustFrameTiming,
  onCursorPpm,
}) => {
  const containerRef = useRef<HTMLDivElement | null>(null);
  const canvasRef = useRef<HTMLCanvasElement | null>(null);
  const hudDockRef = useRef<HTMLDivElement | null>(null);
  const dockHeightRef = useRef<number>(0);
  const schedulerRef = useRef<DemandScheduler | null>(null);

  const stateRef = useRef<SpectraState>(state);
  stateRef.current = state;
  const printLockRef = useRef<boolean>(printPreviewLock);
  printLockRef.current = printPreviewLock;
  const themeRef = useRef<ResolvedTheme>(theme);
  themeRef.current = theme;

  const envelopeRef = useRef<DecodedNmrEnvelope | null>(null);
  const cursorPxRef = useRef<{ x: number; y: number } | null>(null);
  const boxZoomDragRef = useRef<{ startX: number; currentX: number } | null>(null);
  const panDragRef = useRef<{
    startX: number;
    origLeft: number;
    origRight: number;
  } | null>(null);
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

  const callbacksRef = useRef({
    onUpdateState,
    onCommitPhase,
    onCommitLambda,
    onTelemetry,
    onRustFrameTiming,
    onCursorPpm,
  });
  callbacksRef.current = {
    onUpdateState,
    onCommitPhase,
    onCommitLambda,
    onTelemetry,
    onRustFrameTiming,
    onCursorPpm,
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
        const cssW = Math.max(400, Math.floor(container?.clientWidth ?? 1000));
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
        setLastIpcMs(ipcMs);
        setLastPayloadBytes(envelope.byteLength);
        callbacksRef.current.onRustFrameTiming(ipcMs, envelope.byteLength);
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

  // Re-fetch Tier-2 NMR1 binary envelope whenever DSP/axis/recipe params change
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

  // Measure floating HUD dock height synchronously after HUD changes so axis clearance updates immediately
  useLayoutEffect(() => {
    const dock = hudDockRef.current;
    if (dock) {
      dockHeightRef.current = dock.getBoundingClientRect().height;
    }
    schedulerRef.current?.markDirty();
  }, [state.activeHud]);

  // Redraw locally without IPC on Y-scale / overlay toggles
  useEffect(() => {
    schedulerRef.current?.markDirty();
  }, [state.yScale, state.crosshairEnabled, state.boxZoomActive, state.activeHud, printPreviewLock, theme]);

  // Window-level pointerup/pointercancel safety net for PH0/PH1 and arPLS sliders
  // (releasing off the <input> element would otherwise drop onPointerUp and leave draggingPhaseRef stuck).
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

    const drawFrame = (): void => {
      const rect = container.getBoundingClientRect();
      const cssW = Math.max(1, Math.floor(rect.width));
      const cssH = Math.max(1, Math.floor(rect.height));
      const dpr = Math.min(3, window.devicePixelRatio || 1);

      const targetW = Math.round(cssW * dpr);
      const targetH = Math.round(cssH * dpr);
      if (canvas.width !== targetW || canvas.height !== targetH) {
        canvas.width = targetW;
        canvas.height = targetH;
      }

      const ctx = canvas.getContext("2d");
      if (!ctx) return;

      const s = stateRef.current;
      const isPrint = printLockRef.current;
      const pal = canvasPalette(themeRef.current);
      const measuredDockH = hudDockRef.current?.getBoundingClientRect().height ?? dockHeightRef.current;
      if (measuredDockH > 0) {
        dockHeightRef.current = measuredDockH;
      }
      const padBottom = padBottomFor(s.activeHud, dockHeightRef.current);
      const axisY = cssH - padBottom;
      canvas.dataset.axisY = String(axisY);
      canvas.dataset.labelBottomY = String(axisY + 33);
      const plotW = Math.max(1, cssW - PAD_LEFT - PAD_RIGHT);
      const plotH = Math.max(1, cssH - PAD_TOP - padBottom);

      const env = envelopeRef.current;
      const hasNegativePeaks = env ? env.yMin < -0.25 * Math.max(1e-6, env.yMax) : false;
      const baselineY = PAD_TOP + plotH * (hasNegativePeaks ? 0.56 : 0.84);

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
          ctx.moveTo(x, PAD_TOP);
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

      if (s.activeHud === "phase" && !isPrint) {
        const pivotX = ppmToX(s.pivotPpm, cssW, ppmL, ppmR);
        if (pivotX >= PAD_LEFT && pivotX <= cssW - PAD_RIGHT) {
          ctx.save();
          ctx.strokeStyle = pal.accent;
          ctx.setLineDash([4, 4]);
          ctx.lineWidth = 1.25;
          ctx.beginPath();
          ctx.moveTo(pivotX, PAD_TOP);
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
        ctx.rect(PAD_LEFT, PAD_TOP, plotW, plotH);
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

      if (boxZoomDragRef.current) {
        const xA = Math.min(boxZoomDragRef.current.startX, boxZoomDragRef.current.currentX);
        const xB = Math.max(boxZoomDragRef.current.startX, boxZoomDragRef.current.currentX);
        ctx.fillStyle = pal.accentFaint;
        ctx.fillRect(xA, PAD_TOP, xB - xA, plotH);
        ctx.strokeStyle = pal.accent;
        ctx.lineWidth = 1.25;
        ctx.strokeRect(xA, PAD_TOP, xB - xA, plotH);
      }

      if (s.crosshairEnabled && cursorPxRef.current && !isPrint) {
        const { x, y } = cursorPxRef.current;
        if (x >= PAD_LEFT && x <= cssW - PAD_RIGHT && y >= PAD_TOP && y <= cssH - padBottom) {
          ctx.save();
          ctx.strokeStyle = pal.axis;
          ctx.setLineDash([3, 3]);
          ctx.lineWidth = 1;
          ctx.beginPath();
          ctx.moveTo(x, PAD_TOP);
          ctx.lineTo(x, cssH - padBottom);
          ctx.moveTo(PAD_LEFT, y);
          ctx.lineTo(cssW - PAD_RIGHT, y);
          ctx.stroke();
          ctx.setLineDash([]);
          // Crosshair ppm readout pill (monospace width sizing without canvas text measurement)
          const ppmHere = ppmL - ((x - PAD_LEFT) / plotW) * (ppmL - ppmR);
          const label = `δ ${ppmHere.toFixed(3)} ppm`;
          const pillW = Math.max(92, Math.ceil(label.length * 6.8 + 16));
          const lx = Math.max(PAD_LEFT + 4, Math.min(x + 8, cssW - PAD_RIGHT - pillW - 4));
          ctx.fillStyle = pal.pillBg;
          ctx.fillRect(lx, PAD_TOP + 4, pillW, 17);
          ctx.fillStyle = pal.pillText;
          ctx.font = '600 10.5px "JetBrains Mono", monospace';
          ctx.textAlign = "left";
          ctx.textBaseline = "middle";
          ctx.fillText(label, lx + 6, PAD_TOP + 12.5);
          ctx.restore();
        }
      }

      ctx.restore();
    };

    const scheduler = new DemandScheduler(
      () => drawFrame(),
      (t) => callbacksRef.current.onTelemetry(t),
    );
    schedulerRef.current = scheduler;
    scheduler.markDirty();

    const resizeObserver = new ResizeObserver(() => {
      const dock = hudDockRef.current;
      if (dock) {
        dockHeightRef.current = dock.getBoundingClientRect().height;
      }
      scheduler.markDirty();
      requestBinaryFrame.current();
    });
    resizeObserver.observe(container);

    const dockResizeObserver = new ResizeObserver(() => {
      const dock = hudDockRef.current;
      if (dock) {
        dockHeightRef.current = dock.getBoundingClientRect().height;
      }
      scheduler.markDirty();
    });
    if (hudDockRef.current) {
      dockResizeObserver.observe(hudDockRef.current);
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
        const rect = canvas.getBoundingClientRect();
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

    const onContextMenu = (e: MouseEvent): void => {
      if (stateRef.current.activeHud === "phase") {
        e.preventDefault();
      }
    };

    const onPointerDown = (e: PointerEvent): void => {
      canvas.setPointerCapture(e.pointerId);
      const rect = canvas.getBoundingClientRect();
      const xCss = e.clientX - rect.left;
      const s = stateRef.current;

      if (s.activeHud === "phase") {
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

      if (s.boxZoomActive && e.button === 0) {
        boxZoomDragRef.current = { startX: xCss, currentX: xCss };
        scheduler.markDirty();
        return;
      }

      // Idle mouse-drag horizontal pan (left or middle button).
      if (e.button === 0 || e.button === 1) {
        panDragRef.current = {
          startX: e.clientX,
          origLeft: envelopeRef.current?.ppmLeft ?? s.ppmLeft,
          origRight: envelopeRef.current?.ppmRight ?? s.ppmRight,
        };
      }
    };

    const onPointerMove = (e: PointerEvent): void => {
      const rect = canvas.getBoundingClientRect();
      const xCss = e.clientX - rect.left;
      const yCss = e.clientY - rect.top;
      cursorPxRef.current = { x: xCss, y: yCss };

      const ppm = xToPpm(xCss, rect.width);
      callbacksRef.current.onCursorPpm(ppm);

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
        const rect = canvas.getBoundingClientRect();
        const x1 = Math.min(boxZoomDragRef.current.startX, boxZoomDragRef.current.currentX);
        const x2 = Math.max(boxZoomDragRef.current.startX, boxZoomDragRef.current.currentX);
        boxZoomDragRef.current = null;
        if (!cancelled && x2 - x1 > 10) {
          const s = stateRef.current;
          let leftPpm = xToPpm(x1, rect.width);
          let rightPpm = xToPpm(x2, rect.width);
          if (leftPpm - rightPpm < MIN_BOX_ZOOM_SPAN_PPM) {
            const mid = 0.5 * (leftPpm + rightPpm);
            leftPpm = mid + MIN_BOX_ZOOM_SPAN_PPM * 0.5;
            rightPpm = mid - MIN_BOX_ZOOM_SPAN_PPM * 0.5;
          }
          callbacksRef.current.onUpdateState({
            ...clampPpmWindow(leftPpm, rightPpm, s.fullPpmLeft, s.fullPpmRight),
            boxZoomActive: false,
          });
        } else {
          scheduler.markDirty();
        }
      }
    };

    const onPointerUp = (e: PointerEvent): void => finishPointer(e, false);
    const onPointerCancel = (e: PointerEvent): void => finishPointer(e, true);

    const onPointerLeave = (): void => {
      cursorPxRef.current = null;
      callbacksRef.current.onCursorPpm(null);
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
      detachTrackpad();
      canvas.removeEventListener("contextmenu", onContextMenu);
      canvas.removeEventListener("pointerdown", onPointerDown);
      canvas.removeEventListener("pointermove", onPointerMove);
      canvas.removeEventListener("pointerup", onPointerUp);
      canvas.removeEventListener("pointercancel", onPointerCancel);
      canvas.removeEventListener("pointerleave", onPointerLeave);
      scheduler.dispose();
    };
  }, []);

  return (
    <div
      ref={containerRef}
      className={`viewport-stage ${printPreviewLock ? "is-print-lock" : ""}`}
      aria-label="BondSmith 1D NMR Spectra Canvas"
    >
      <canvas
        ref={canvasRef}
        className="viewport-canvas"
        style={{
          cursor:
            state.activeHud === "phase"
              ? "ns-resize"
              : state.boxZoomActive
                ? "crosshair"
                : "default",
        }}
      />

      <div className="spectra-badge-bar">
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
              })
            }
          >
            <kbd>B</kbd> Baseline
          </button>
          <button type="button" className="pill-action" onClick={onSolventLockRef}>
            <kbd>L</kbd> Lock-Ref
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
                ...(state.boxZoomActive ? {} : { activeHud: "none" }),
              })
            }
          >
            <kbd>Z</kbd> Box Zoom
          </button>
        </div>
      </div>

      {!state.loadedFolder && (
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

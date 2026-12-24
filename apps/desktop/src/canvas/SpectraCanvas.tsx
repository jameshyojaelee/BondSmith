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

export type SpectraStackMode = "single" | "overlay" | "stacked";

export interface SpectraOverlayTrace {
  readonly id: string;
  readonly label: string;
  readonly color: string;
  readonly visible: boolean;
  readonly ppmPoints: readonly number[];
  readonly intensities: readonly number[];
  readonly offsetY?: number;
}

export interface PredictedShiftMarker {
  readonly atomId: string;
  readonly label: string;
  readonly shiftPpm: number;
  readonly nucleus: "1H" | "13C";
  readonly multiplicity?: string;
  readonly confidence?: number;
  readonly assignedMultipletId?: string | null;
}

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
  readonly onOpenMultiVendorFile?: () => void;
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
  /** Multi-spectrum display mode (`"single"` default). */
  readonly stackMode?: "single" | "overlay" | "stacked";
  /** Visibility toggle for the primary spectrum in `"overlay"` / `"stacked"` modes (default `true`). */
  readonly primaryVisible?: boolean;
  /** Inter-trace vertical lane spacing percentage (0–100, default `35`) in `"stacked"` mode. */
  readonly stackSpacingPct?: number;
  /** Additional comparison traces rendered in `"overlay"` or `"stacked"` mode. */
  readonly overlayTraces?: readonly SpectraOverlayTrace[];
  /** Toggle for the archival predicted shift stick + Lorentzian ghost track. */
  readonly showPredictedShifts?: boolean;
  /** Predicted ¹H / ¹³C chemical shift markers for the active structure. */
  readonly predictedShifts?: readonly PredictedShiftMarker[];
  /** Atom currently highlighted on the companion structure canvas. */
  readonly highlightedAtomId?: string | null;
  /** Fires when the pointer hovers or leaves a predicted shift stick. */
  readonly onHoverPredictedAtom?: (atomId: string | null) => void;
  /** Fires when the user clicks a predicted shift stick. */
  readonly onClickPredictedShift?: (atomId: string, shiftPpm: number) => void;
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
const PALM_REJECT_WINDOW_MS = 350;
const PALM_CONTACT_MAX_PX = 36;
const LONG_PRESS_MS = 500;
const LONG_PRESS_MOVE_SLOP_PX = 8;
const DOUBLE_TAP_MS = 320;
const DOUBLE_TAP_SLOP_PX = 28;
const PHASE_AXIS_LOCK_PX = 8;

function triggerOsiHaptic(style: "light" | "medium" | "selection" | "success"): void {
  if (typeof window === "undefined" || !("__OSI_HOST__" in window && (window as unknown as { __OSI_HOST__?: unknown }).__OSI_HOST__)) return;
  const invoke = (window as unknown as { __TAURI__?: { core?: { invoke?: (c: string, a?: Record<string, unknown>) => Promise<unknown> } }; __TAURI_INTERNALS__?: { invoke?: (c: string, a?: Record<string, unknown>) => Promise<unknown> } }).__TAURI__?.core?.invoke
    ?? (window as unknown as { __TAURI_INTERNALS__?: { invoke?: (c: string, a?: Record<string, unknown>) => Promise<unknown> } }).__TAURI_INTERNALS__?.invoke;
  void invoke?.("plugin:osi-platform|trigger_haptic", { style }).catch(() => {});
}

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

interface PredictedStickHit {
  readonly atomId: string;
  readonly label: string;
  readonly shiftPpm: number;
  readonly nucleus: "1H" | "13C";
  readonly multiplicity?: string;
  readonly confidence?: number;
  readonly assignedMultipletId?: string | null;
  readonly x: number;
  readonly yTop: number;
  readonly yBase: number;
}

interface TraceAmplitudeStats {
  readonly maxAbs: number;
  readonly hasNegative: boolean;
}

const traceStatsCache = new WeakMap<readonly number[], TraceAmplitudeStats>();

function computeTraceAmplitudeStats(intensities: readonly number[]): TraceAmplitudeStats {
  const cached = traceStatsCache.get(intensities);
  if (cached) return cached;
  let maxPos = 0;
  let minNeg = 0;
  for (let i = 0; i < intensities.length; i++) {
    const v = intensities[i];
    if (v === undefined || !Number.isFinite(v)) continue;
    if (v > maxPos) maxPos = v;
    if (v < minNeg) minNeg = v;
  }
  const maxAbs = Math.max(1e-6, maxPos, Math.abs(minNeg));
  const hasNegative = minNeg < -0.25 * Math.max(1e-6, maxPos);
  const stats: TraceAmplitudeStats = { maxAbs, hasNegative };
  traceStatsCache.set(intensities, stats);
  return stats;
}

function resolveSpectrumNucleus(nucleus?: string | null): "1H" | "13C" | null {
  if (isProtonSpectrum(nucleus)) return "1H";
  if (!nucleus) return null;
  const norm = nucleus
    .replace(/¹/g, "1")
    .replace(/²/g, "2")
    .replace(/³/g, "3")
    .trim()
    .toUpperCase()
    .replace(/[^A-Z0-9]/g, "");
  if (norm === "13C" || norm === "C13" || norm === "C" || norm.includes("13C") || norm.includes("DEPT")) {
    return "13C";
  }
  return null;
}

function resolveOverlayColor(hex: string, darkMode: boolean): string {
  const norm = hex.trim().toLowerCase();
  if (darkMode) {
    if (norm === "#000000" || norm === "#000" || norm === "#111214") {
      return "#eceef2";
    }
    return hex;
  }
  if (norm === "#f0e442") {
    return "#B59F00";
  }
  return hex;
}

function truncateLabel(text: string, maxChars: number): string {
  const trimmed = text.trim();
  if (trimmed.length <= maxChars) return trimmed;
  return `${trimmed.slice(0, Math.max(1, maxChars - 1))}…`;
}

function activeSpectrumLabel(state: SpectraState): string {
  if (state.loadedFolder) {
    const parts = state.loadedFolder.split(/[\\/]+/).filter(Boolean);
    const leaf = parts[parts.length - 1];
    if (leaf) return truncateLabel(leaf, 20);
  }
  return truncateLabel(`${state.nucleus || "1H"} Active`, 20);
}

function traceRoundedRectPath(
  ctx: CanvasRenderingContext2D,
  x: number,
  y: number,
  w: number,
  h: number,
  radius: number,
): void {
  const r = Math.min(radius, w * 0.5, h * 0.5);
  ctx.beginPath();
  ctx.moveTo(x + r, y);
  ctx.arcTo(x + w, y, x + w, y + h, r);
  ctx.arcTo(x + w, y + h, x, y + h, r);
  ctx.arcTo(x, y + h, x, y, r);
  ctx.arcTo(x, y, x + w, y, r);
  ctx.closePath();
}

function detectMonotonicOrder(arr: readonly number[], len: number): "desc" | "asc" | "none" {
  if (len < 2) return "none";
  const first = arr[0]!;
  const last = arr[len - 1]!;
  if (!Number.isFinite(first) || !Number.isFinite(last) || first === last) return "none";
  const desc = first > last;
  const step = Math.max(1, Math.floor(len / 8));
  let prev = first;
  for (let i = step; i < len; i += step) {
    const cur = arr[i]!;
    if (!Number.isFinite(cur)) return "none";
    if (desc ? cur > prev : cur < prev) return "none";
    prev = cur;
  }
  return desc ? "desc" : "asc";
}

function binarySearchDescendingRange(
  ppmPoints: readonly number[],
  len: number,
  ppmL: number,
  ppmR: number,
): { start: number; end: number } {
  let lo = 0;
  let hi = len - 1;
  while (lo < hi) {
    const mid = (lo + hi) >>> 1;
    if (ppmPoints[mid]! > ppmL) lo = mid + 1;
    else hi = mid;
  }
  const start = Math.max(0, lo - 1);

  lo = start;
  hi = len - 1;
  while (lo < hi) {
    const mid = (lo + hi + 1) >>> 1;
    if (ppmPoints[mid]! >= ppmR) lo = mid;
    else hi = mid - 1;
  }
  const end = Math.min(len - 1, lo + 1);
  return { start, end };
}

function binarySearchAscendingRange(
  ppmPoints: readonly number[],
  len: number,
  ppmL: number,
  ppmR: number,
): { start: number; end: number } {
  let lo = 0;
  let hi = len - 1;
  while (lo < hi) {
    const mid = (lo + hi) >>> 1;
    if (ppmPoints[mid]! < ppmR) lo = mid + 1;
    else hi = mid;
  }
  const start = Math.max(0, lo - 1);

  lo = start;
  hi = len - 1;
  while (lo < hi) {
    const mid = (lo + hi + 1) >>> 1;
    if (ppmPoints[mid]! <= ppmL) lo = mid;
    else hi = mid - 1;
  }
  const end = Math.min(len - 1, lo + 1);
  return { start, end };
}

function resolveTraceOffsetPx(offsetY: number | undefined, refHeight: number): number {
  if (offsetY === undefined || !Number.isFinite(offsetY) || offsetY === 0) return 0;
  return Math.abs(offsetY) <= 2 ? offsetY * refHeight : offsetY;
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
  onOpenMultiVendorFile,
  onTelemetry,
  onRustFrameTiming,
  onCursorPpm,
  assignMode = false,
  armedMultipletId = null,
  highlightedMultipletIds,
  assignedMultipletIds,
  onSelectMultiplet,
  onHoverMultiplet,
  stackMode = "single",
  primaryVisible = true,
  stackSpacingPct = 35,
  overlayTraces,
  showPredictedShifts = false,
  predictedShifts,
  highlightedAtomId = null,
  onHoverPredictedAtom,
  onClickPredictedShift,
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
  const predictedStickHitsRef = useRef<PredictedStickHit[]>([]);
  const ghostBoundsRef = useRef<{ top: number; bottom: number; active: boolean }>({
    top: 0,
    bottom: 0,
    active: false,
  });
  const hoveredPredictedAtomRef = useRef<string | null>(null);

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
  const stackModeRef = useRef<SpectraStackMode>(stackMode);
  stackModeRef.current = stackMode;
  const primaryVisibleRef = useRef<boolean>(primaryVisible);
  primaryVisibleRef.current = primaryVisible;
  const stackSpacingPctRef = useRef<number>(stackSpacingPct);
  stackSpacingPctRef.current = stackSpacingPct;
  const overlayTracesRef = useRef<readonly SpectraOverlayTrace[] | undefined>(overlayTraces);
  overlayTracesRef.current = overlayTraces;
  const showPredictedShiftsRef = useRef<boolean>(showPredictedShifts);
  showPredictedShiftsRef.current = showPredictedShifts;
  const predictedShiftsRef = useRef<readonly PredictedShiftMarker[] | undefined>(predictedShifts);
  predictedShiftsRef.current = predictedShifts;
  const highlightedAtomIdRef = useRef<string | null>(highlightedAtomId);
  highlightedAtomIdRef.current = highlightedAtomId;

  const envelopeRef = useRef<DecodedNmrEnvelope | null>(null);
  const cursorPxRef = useRef<{ x: number; y: number } | null>(null);
  const activeTouchesRef = useRef<Map<number, { x: number; y: number }>>(new Map());
  const lastPenActiveMsRef = useRef<number>(0);
  const boxZoomDragRef = useRef<{
    pointerId: number;
    pointerType: string;
    startX: number;
    currentX: number;
    mode: "zoom" | "integrate";
  } | null>(null);
  const panDragRef = useRef<{
    pointerId: number;
    pointerType: string;
    startX: number;
    startY: number;
    origLeft: number;
    origRight: number;
    moved: boolean;
  } | null>(null);
  const phaseDragRef = useRef<{
    pointerId: number;
    pointerType: string;
    startX: number;
    startY: number;
    origPh0: number;
    origPh1: number;
    isPh1: boolean;
    axisLock: "none" | "ph0" | "ph1";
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
    onFullSpectrum,
    onTelemetry,
    onRustFrameTiming,
    onCursorPpm,
    onSelectMultiplet,
    onHoverMultiplet,
    onHoverPredictedAtom,
    onClickPredictedShift,
  });
  callbacksRef.current = {
    onUpdateState,
    onCommitPhase,
    onCommitLambda,
    onManualReference,
    onAddIntegralRegion,
    onCalibrateIntegral,
    onFullSpectrum,
    onTelemetry,
    onRustFrameTiming,
    onCursorPpm,
    onSelectMultiplet,
    onHoverMultiplet,
    onHoverPredictedAtom,
    onClickPredictedShift,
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
    state.loadedFolder,
    printPreviewLock,
    theme,
    multiplets,
    armedMultipletId,
    highlightedMultipletIds,
    assignedMultipletIds,
    stackMode,
    primaryVisible,
    stackSpacingPct,
    overlayTraces,
    showPredictedShifts,
    predictedShifts,
  ]);

  // Structure-to-spectrum predicted shift highlighting renders in Layer 1 without re-rasterizing Layer 0.
  useEffect(() => {
    schedulerRef.current?.markDirty();
  }, [highlightedAtomId]);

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

    // Reusable scratch buffers for zero-GC pixel-column min-max overlay decimation
    let bucketMin = new Float32Array(0);
    let bucketMax = new Float32Array(0);
    let bucketHas = new Uint8Array(0);

    const drawOverlayTrace = (
      ctx: CanvasRenderingContext2D,
      trace: SpectraOverlayTrace,
      ppmL: number,
      ppmR: number,
      plotW: number,
      baseY: number,
      yRangePx: number,
      alpha: number,
      lineWidth: number,
      darkMode: boolean,
      fallbackColor: string,
    ): void => {
      const len = Math.min(trace.ppmPoints.length, trace.intensities.length);
      if (len === 0) return;
      const span = Math.max(MIN_BOX_ZOOM_SPAN_PPM, ppmL - ppmR);
      const stats = computeTraceAmplitudeStats(trace.intensities);
      const yPxPerUnit = yRangePx / stats.maxAbs;

      const order = detectMonotonicOrder(trace.ppmPoints, len);
      let startIdx = 0;
      let endIdx = len - 1;
      if (order === "desc") {
        const range = binarySearchDescendingRange(trace.ppmPoints, len, ppmL, ppmR);
        startIdx = range.start;
        endIdx = range.end;
      } else if (order === "asc") {
        const range = binarySearchAscendingRange(trace.ppmPoints, len, ppmL, ppmR);
        startIdx = range.start;
        endIdx = range.end;
      }

      const visibleCount = endIdx - startIdx + 1;
      if (visibleCount <= 0) return;

      ctx.save();
      ctx.strokeStyle = resolveOverlayColor(trace.color || fallbackColor, darkMode);
      ctx.globalAlpha = alpha;
      ctx.lineWidth = lineWidth;
      ctx.lineJoin = "bevel";
      ctx.beginPath();

      const nCols = Math.max(1, Math.ceil(plotW));
      if (order !== "none" && visibleCount > nCols * 2.5) {
        if (bucketMin.length < nCols) {
          bucketMin = new Float32Array(nCols);
          bucketMax = new Float32Array(nCols);
          bucketHas = new Uint8Array(nCols);
        }
        bucketHas.fill(0, 0, nCols);

        for (let i = startIdx; i <= endIdx; i++) {
          const ppm = trace.ppmPoints[i]!;
          const val = trace.intensities[i]!;
          if (!Number.isFinite(ppm) || !Number.isFinite(val)) continue;
          const col = Math.floor(((ppmL - ppm) / span) * nCols);
          if (col < 0 || col >= nCols) continue;
          if (bucketHas[col] === 0) {
            bucketHas[col] = 1;
            bucketMin[col] = val;
            bucketMax[col] = val;
          } else {
            if (val < bucketMin[col]!) bucketMin[col] = val;
            if (val > bucketMax[col]!) bucketMax[col] = val;
          }
        }

        let started = false;
        for (let col = 0; col < nCols; col++) {
          if (bucketHas[col] === 0) continue;
          const x = PAD_LEFT + col + 0.5;
          const yLow = baseY - bucketMin[col]! * yPxPerUnit;
          const yHigh = baseY - bucketMax[col]! * yPxPerUnit;
          if (!started) {
            ctx.moveTo(x, yLow);
            ctx.lineTo(x, yHigh);
            started = true;
          } else {
            ctx.lineTo(x, yLow);
            ctx.lineTo(x, yHigh);
          }
        }
      } else {
        let started = false;
        for (let i = startIdx; i <= endIdx; i++) {
          const ppm = trace.ppmPoints[i]!;
          const val = trace.intensities[i]!;
          if (!Number.isFinite(ppm) || !Number.isFinite(val)) {
            started = false;
            continue;
          }
          const x = PAD_LEFT + ((ppmL - ppm) / span) * plotW;
          const y = baseY - val * yPxPerUnit;
          if (!started) {
            ctx.moveTo(x, y);
            started = true;
          } else {
            ctx.lineTo(x, y);
          }
        }
      }

      ctx.stroke();
      ctx.restore();
    };

    const drawActiveEnvelope = (
      ctx: CanvasRenderingContext2D,
      env: DecodedNmrEnvelope,
      plotW: number,
      baseY: number,
      yRangePx: number,
      isPrint: boolean,
      traceColor: string,
    ): void => {
      const bins = env.minMaxBins;
      const n = env.numBins;
      if (n <= 0) return;
      const maxAbs = Math.max(1e-6, Math.abs(env.yMax), Math.abs(env.yMin));
      const yPxPerUnit = yRangePx / maxAbs;

      ctx.strokeStyle = isPrint ? "#000000" : traceColor;
      ctx.lineWidth = isPrint ? 0.9 : 1.15;
      ctx.lineJoin = "bevel";
      ctx.beginPath();

      for (let i = 0; i < n; i++) {
        const x = PAD_LEFT + (i / Math.max(1, n - 1)) * plotW;
        const vMin = bins[i * 2]!;
        const vMax = bins[i * 2 + 1]!;
        const yLow = baseY - vMin * yPxPerUnit;
        const yHigh = baseY - vMax * yPxPerUnit;
        if (i === 0) {
          ctx.moveTo(x, yLow);
          ctx.lineTo(x, yHigh);
        } else {
          ctx.lineTo(x, yLow);
          ctx.lineTo(x, yHigh);
        }
      }
      ctx.stroke();
    };

    // ---------------------------------------------------------------------------------------
    // Layer 0: Offscreen NMR grid + trace(s) + multiplet bands + integral curves + ghost track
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
      const resolvedTheme = themeRef.current;
      const pal = canvasPalette(resolvedTheme);
      const plotW = Math.max(1, cssW - PAD_LEFT - PAD_RIGHT);
      const axisY = cssH - padBottom;
      const plotH = Math.max(1, axisY - padTop);
      const env = envelopeRef.current;
      const hasNegativePeaks = env ? env.yMin < -0.25 * Math.max(1e-6, env.yMax) : false;

      const currentNucleus = resolveSpectrumNucleus(s.nucleus);
      const matchingPredicted =
        showPredictedShiftsRef.current && currentNucleus && predictedShiftsRef.current
          ? predictedShiftsRef.current.filter(
              (m) => m.nucleus === currentNucleus && Number.isFinite(m.shiftPpm),
            )
          : [];
      const hasPredictedTrack = matchingPredicted.length > 0;
      const ghostTrackH = hasPredictedTrack
        ? Math.max(36, Math.min(116, Math.round(plotH * 0.22)))
        : 0;
      const ghostTopY = axisY - ghostTrackH;
      const ghostBaseY = axisY - 4;
      ghostBoundsRef.current = { top: ghostTopY, bottom: axisY, active: hasPredictedTrack };
      if (!hasPredictedTrack && hoveredPredictedAtomRef.current !== null) {
        hoveredPredictedAtomRef.current = null;
      }

      const expPlotBottom = hasPredictedTrack ? ghostTopY - 4 : axisY;
      const expPlotH = Math.max(40, expPlotBottom - padTop);

      const mode = stackModeRef.current;
      const showPrimary = mode === "single" ? true : primaryVisibleRef.current;
      const rawOverlays = overlayTracesRef.current ?? [];
      const visibleOverlays =
        mode === "single"
          ? []
          : rawOverlays.filter(
              (t) => t.visible && t.ppmPoints.length > 0 && t.intensities.length > 0,
            );
      const isStacked = mode === "stacked" && visibleOverlays.length > 0;
      const isOverlay = mode === "overlay" && visibleOverlays.length > 0;

      const mults = multipletsRef.current;
      const laneCount = isStacked ? Math.max(1, (showPrimary ? 1 : 0) + visibleOverlays.length) : 1;
      const spacingNorm = Math.max(0, Math.min(100, stackSpacingPctRef.current)) / 100;
      const lanesTop = isStacked ? padTop + (mults.length > 0 && !isPrint ? 28 : 6) : padTop;
      const lanesAreaH = isStacked ? Math.max(1, expPlotBottom - lanesTop) : expPlotH;
      const stackStepPx = isStacked && laneCount > 1 ? spacingNorm * (lanesAreaH / laneCount) : 0;
      const laneH = isStacked
        ? Math.max(24, lanesAreaH - (laneCount - 1) * stackStepPx)
        : expPlotH;
      const activeBaselineY = isStacked
        ? expPlotBottom - laneH * (hasNegativePeaks ? 0.44 : 0.14)
        : padTop + expPlotH * (hasNegativePeaks ? 0.56 : 0.84);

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
          ctx.lineTo(x, axisY);
          ctx.stroke();
        }

        ctx.strokeStyle = isPrint ? "#000000" : pal.axis;
        ctx.lineWidth = 1;
        ctx.beginPath();
        ctx.moveTo(x, axisY);
        ctx.lineTo(x, axisY + 5);
        ctx.stroke();

        ctx.fillStyle = isPrint ? "#000000" : pal.axisLabel;
        const decimals = niceStep < 0.001 ? 4 : niceStep < 0.01 ? 3 : niceStep < 0.1 ? 2 : niceStep < 1 ? 1 : 0;
        ctx.fillText(tick.toFixed(decimals), x, axisY + 8);
      }

      ctx.strokeStyle = isPrint ? "#000000" : pal.axis;
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(PAD_LEFT, axisY);
      ctx.lineTo(cssW - PAD_RIGHT, axisY);
      ctx.stroke();

      ctx.fillStyle = isPrint ? "#000000" : pal.axisLabel;
      ctx.textAlign = "right";
      ctx.fillText("δ (ppm)", cssW - PAD_RIGHT, axisY + 22);

      // Draw multiplet bands, peak ticks, brackets & integral step curves with greedy horizontal de-overlapping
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
          ctx.fillRect(xMin, padTop, bandW, expPlotH);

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
          const stepBaseY = Math.min(expPlotBottom - 10, activeBaselineY + 8);
          const stepMaxH = isStacked ? Math.min(22, Math.max(8, laneH * 0.34)) : 28;
          const stepH = Math.min(stepMaxH, Math.max(8, stepHVal * 7));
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

          // Multiplet bracket & clickable H-count badge just above the experimental bottom edge (2-row greedy de-overlap)
          const bracketY = expPlotBottom - 16;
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
          ctx.lineTo(pivotX, expPlotBottom);
          ctx.stroke();
          ctx.restore();
        }
      }

      // Render experimental spectrum trace(s): single, overlay, or vertically stacked lanes
      const useDarkOverlay = !isPrint && resolvedTheme === "dark";
      ctx.save();
      ctx.beginPath();
      ctx.rect(PAD_LEFT, padTop, plotW, expPlotH);
      ctx.clip();

      if (isStacked) {
        const guideStroke = isPrint
          ? "rgba(0, 0, 0, 0.2)"
          : resolvedTheme === "dark"
            ? "rgba(236, 238, 242, 0.14)"
            : "rgba(17, 18, 20, 0.12)";
        const labelBackdrop = isPrint
          ? "rgba(255, 255, 255, 0.88)"
          : resolvedTheme === "dark"
            ? "rgba(12, 13, 16, 0.82)"
            : "rgba(255, 255, 255, 0.88)";

        const drawLaneBaselineAndLabel = (
          laneTopY: number,
          laneBaseY: number,
          label: string,
          swatchColor: string,
        ): void => {
          ctx.save();
          ctx.strokeStyle = guideStroke;
          ctx.lineWidth = 0.85;
          ctx.beginPath();
          ctx.moveTo(PAD_LEFT, laneBaseY);
          ctx.lineTo(cssW - PAD_RIGHT, laneBaseY);
          ctx.stroke();

          const text = truncateLabel(label, 24);
          const pillW = Math.min(Math.floor(plotW * 0.45), Math.ceil(text.length * 5.8 + 18));
          const pillH = 14;
          const pillX = cssW - PAD_RIGHT - pillW - 2;
          const pillY = Math.max(laneTopY + 2, Math.min(expPlotBottom - pillH - 2, laneBaseY - pillH - 3));

          traceRoundedRectPath(ctx, pillX, pillY, pillW, pillH, 3);
          ctx.fillStyle = labelBackdrop;
          ctx.fill();

          ctx.fillStyle = swatchColor;
          ctx.fillRect(pillX + 4, pillY + 5.5, 7, 3);

          ctx.fillStyle = isPrint ? "#111111" : pal.axisLabel;
          ctx.font = '600 9.5px "JetBrains Mono", monospace';
          ctx.textAlign = "right";
          ctx.textBaseline = "middle";
          ctx.fillText(text, pillX + pillW - 4, pillY + pillH * 0.5);
          ctx.restore();
        };

        // Lane 0 (bottom): Active spectrum (when visible)
        if (showPrimary) {
          const activeLaneTop = Math.max(lanesTop, expPlotBottom - laneH);
          const activeYRange = laneH * (hasNegativePeaks ? 0.40 : 0.78) * s.yScale;
          drawLaneBaselineAndLabel(
            activeLaneTop,
            activeBaselineY,
            activeSpectrumLabel(s),
            isPrint ? "#000000" : pal.trace,
          );
          if (env && env.numBins > 0) {
            drawActiveEnvelope(ctx, env, plotW, activeBaselineY, activeYRange, isPrint, pal.trace);
          }
        }

        // Subsequent lanes (stacked upward): Visible overlay traces driven smoothly by stackSpacingPct
        for (let idx = 0; idx < visibleOverlays.length; idx++) {
          const trace = visibleOverlays[idx]!;
          const laneIdx = showPrimary ? idx + 1 : idx;
          const laneBottom = expPlotBottom - laneIdx * stackStepPx;
          const laneTop = Math.max(lanesTop, laneBottom - laneH);
          const stats = computeTraceAmplitudeStats(trace.intensities);
          const laneBaseY =
            laneBottom -
            laneH * (stats.hasNegative ? 0.44 : 0.14) -
            resolveTraceOffsetPx(trace.offsetY, laneH);
          const laneYRange = laneH * (stats.hasNegative ? 0.40 : 0.78) * s.yScale;
          const traceColor = resolveOverlayColor(trace.color || pal.selection, useDarkOverlay);

          drawLaneBaselineAndLabel(laneTop, laneBaseY, trace.label, traceColor);
          drawOverlayTrace(
            ctx,
            trace,
            ppmL,
            ppmR,
            plotW,
            laneBaseY,
            laneYRange,
            isPrint ? 0.88 : 0.88,
            isPrint ? 1.0 : 1.25,
            useDarkOverlay,
            pal.selection,
          );
        }
      } else {
        // Single or Overlay mode
        if (isOverlay) {
          for (let idx = 0; idx < visibleOverlays.length; idx++) {
            const trace = visibleOverlays[idx]!;
            const stats = computeTraceAmplitudeStats(trace.intensities);
            const traceBaseY = activeBaselineY - resolveTraceOffsetPx(trace.offsetY, expPlotH);
            const traceYRange =
              expPlotH * (hasNegativePeaks || stats.hasNegative ? 0.42 : 0.72) * s.yScale;
            drawOverlayTrace(
              ctx,
              trace,
              ppmL,
              ppmR,
              plotW,
              traceBaseY,
              traceYRange,
              isPrint ? 0.85 : 0.78,
              isPrint ? 1.0 : 1.25,
              useDarkOverlay,
              pal.selection,
            );
          }
        }

        if (showPrimary && env && env.numBins > 0) {
          const activeYRange = expPlotH * (hasNegativePeaks ? 0.42 : 0.72) * s.yScale;
          drawActiveEnvelope(ctx, env, plotW, activeBaselineY, activeYRange, isPrint, pal.trace);
        }
      }

      ctx.restore();

      // Overlay mode: sleek subtle color legend chip in upper-right corner
      if (isOverlay) {
        const legendEntries: Array<{ label: string; color: string }> = [
          ...(showPrimary
            ? [{ label: activeSpectrumLabel(s), color: isPrint ? "#000000" : pal.trace }]
            : []),
          ...visibleOverlays.map((t) => ({
            label: truncateLabel(t.label, 22),
            color: resolveOverlayColor(t.color || pal.selection, useDarkOverlay),
          })),
        ];
        const rowH = 14;
        const padY = 5;
        const maxRows = Math.max(2, Math.floor((expPlotH - 20) / rowH));
        const shownEntries =
          legendEntries.length > maxRows
            ? [
                ...legendEntries.slice(0, maxRows - 1),
                { label: `+${legendEntries.length - (maxRows - 1)} more`, color: pal.axisLabel },
              ]
            : legendEntries;

        let maxChars = 6;
        for (let i = 0; i < shownEntries.length; i++) {
          const len = shownEntries[i]!.label.length;
          if (len > maxChars) maxChars = len;
        }
        const chipW = Math.min(Math.floor(plotW * 0.44), Math.max(88, Math.ceil(maxChars * 5.8 + 26)));
        const chipH = padY * 2 + shownEntries.length * rowH;
        const chipX = cssW - PAD_RIGHT - chipW - 6;
        const chipY = padTop + (mults.length > 0 && !isPrint ? 36 : 6);

        ctx.save();
        traceRoundedRectPath(ctx, chipX, chipY, chipW, chipH, 5);
        ctx.fillStyle = isPrint
          ? "rgba(255, 255, 255, 0.94)"
          : resolvedTheme === "dark"
            ? "rgba(16, 18, 24, 0.84)"
            : "rgba(255, 255, 255, 0.88)";
        ctx.fill();
        ctx.strokeStyle = isPrint
          ? "rgba(0, 0, 0, 0.18)"
          : resolvedTheme === "dark"
            ? "rgba(236, 238, 242, 0.14)"
            : "rgba(17, 18, 20, 0.12)";
        ctx.lineWidth = 1;
        ctx.stroke();

        ctx.font = '600 9.5px "JetBrains Mono", monospace';
        ctx.textAlign = "left";
        ctx.textBaseline = "middle";
        for (let i = 0; i < shownEntries.length; i++) {
          const item = shownEntries[i]!;
          const rowCenterY = chipY + padY + i * rowH + rowH * 0.5;
          ctx.fillStyle = item.color;
          ctx.fillRect(chipX + 7, rowCenterY - 1.5, 9, 3);
          ctx.fillStyle = isPrint ? "#111111" : pal.ink;
          ctx.fillText(item.label, chipX + 21, rowCenterY);
        }
        ctx.restore();
      }

      // Predicted ¹H / ¹³C Shift Stick + Lorentzian Ghost Track along bottom edge of plot
      const stickHits: PredictedStickHit[] = [];
      if (hasPredictedTrack && currentNucleus) {
        const isCarbon = currentNucleus === "13C";
        const isDark = resolvedTheme === "dark";

        const stripTint = isPrint
          ? "rgba(0, 0, 0, 0.025)"
          : isCarbon
            ? isDark
              ? "rgba(251, 191, 36, 0.035)"
              : "rgba(217, 119, 6, 0.035)"
            : isDark
              ? "rgba(129, 140, 248, 0.045)"
              : "rgba(79, 70, 229, 0.035)";
        const lorentzFill = isPrint
          ? "rgba(0, 0, 0, 0.08)"
          : isCarbon
            ? isDark
              ? "rgba(251, 191, 36, 0.15)"
              : "rgba(217, 119, 6, 0.14)"
            : isDark
              ? "rgba(129, 140, 248, 0.16)"
              : "rgba(79, 70, 229, 0.13)";
        const lorentzStroke = isPrint
          ? "rgba(0, 0, 0, 0.42)"
          : isCarbon
            ? isDark
              ? "rgba(251, 191, 36, 0.56)"
              : "rgba(180, 83, 9, 0.52)"
            : isDark
              ? "rgba(129, 140, 248, 0.58)"
              : "rgba(67, 56, 202, 0.50)";
        const stickInk = isPrint
          ? "rgba(0, 0, 0, 0.78)"
          : isCarbon
            ? isDark
              ? "rgba(252, 211, 77, 0.80)"
              : "rgba(180, 83, 9, 0.78)"
            : isDark
              ? "rgba(165, 180, 252, 0.82)"
              : "rgba(67, 56, 202, 0.76)";
        const assignedStickInk = isPrint ? "rgba(0, 0, 0, 0.9)" : isDark ? "#34d399" : "#059669";

        ctx.save();
        ctx.beginPath();
        ctx.rect(PAD_LEFT, ghostTopY, plotW, ghostTrackH);
        ctx.clip();

        ctx.fillStyle = stripTint;
        ctx.fillRect(PAD_LEFT, ghostTopY, plotW, ghostTrackH);

        // Archival top hairline separator
        ctx.save();
        ctx.strokeStyle = isPrint
          ? "rgba(0, 0, 0, 0.22)"
          : isDark
            ? "rgba(236, 238, 242, 0.15)"
            : "rgba(17, 18, 20, 0.13)";
        ctx.lineWidth = 1;
        ctx.setLineDash([3, 3]);
        ctx.beginPath();
        ctx.moveTo(PAD_LEFT, ghostTopY + 0.5);
        ctx.lineTo(cssW - PAD_RIGHT, ghostTopY + 0.5);
        ctx.stroke();
        ctx.restore();

        // Compact left micro-tag
        const tagText = isCarbon ? "Pred ¹³C" : "Pred ¹H";
        ctx.fillStyle = lorentzStroke;
        ctx.font = '600 8.5px "JetBrains Mono", monospace';
        ctx.textAlign = "left";
        ctx.textBaseline = "top";
        ctx.fillText(tagText, PAD_LEFT + 5, ghostTopY + 3);

        // Lorentzian ghost envelope
        const gamma = isCarbon
          ? Math.max(0.06, Math.min(0.6, span * 0.0022))
          : Math.max(0.006, Math.min(0.045, span * 0.0022));
        const lorentzPad = gamma * 10;
        const nearMarkers = matchingPredicted.filter(
          (m) => m.shiftPpm >= ppmR - lorentzPad && m.shiftPpm <= ppmL + lorentzPad,
        );

        const usableH = Math.max(12, ghostBaseY - ghostTopY - 14);
        if (nearMarkers.length > 0) {
          const stepPx = 2;
          const nSamples = Math.max(2, Math.ceil(plotW / stepPx) + 1);
          const samples = new Float32Array(nSamples);
          let maxVal = 0;

          for (let si = 0; si < nSamples; si++) {
            const xOff = Math.min(plotW, si * stepPx);
            const ppm = ppmL - (xOff / plotW) * span;
            let acc = 0;
            for (let mi = 0; mi < nearMarkers.length; mi++) {
              const m = nearMarkers[mi]!;
              const d = (ppm - m.shiftPpm) / gamma;
              if (d > 9 || d < -9) continue;
              const conf =
                m.confidence != null && Number.isFinite(m.confidence)
                  ? Math.max(0, Math.min(1, m.confidence))
                  : 1;
              acc += (0.55 + 0.45 * conf) / (1 + d * d);
            }
            samples[si] = acc;
            if (acc > maxVal) maxVal = acc;
          }

          if (maxVal > 1e-6) {
            const lorentzMaxH = usableH * 0.84;
            ctx.beginPath();
            ctx.moveTo(PAD_LEFT, ghostBaseY);
            for (let si = 0; si < nSamples; si++) {
              const x = PAD_LEFT + Math.min(plotW, si * stepPx);
              const y = ghostBaseY - (samples[si]! / maxVal) * lorentzMaxH;
              ctx.lineTo(x, y);
            }
            ctx.lineTo(PAD_LEFT + plotW, ghostBaseY);
            ctx.closePath();
            ctx.fillStyle = lorentzFill;
            ctx.fill();

            ctx.beginPath();
            for (let si = 0; si < nSamples; si++) {
              const x = PAD_LEFT + Math.min(plotW, si * stepPx);
              const y = ghostBaseY - (samples[si]! / maxVal) * lorentzMaxH;
              if (si === 0) ctx.moveTo(x, y);
              else ctx.lineTo(x, y);
            }
            ctx.strokeStyle = lorentzStroke;
            ctx.lineWidth = 1.05;
            ctx.stroke();
          }
        }

        // Crisp ppm stick stems & non-overlapping compact labels (H2, C4, etc.)
        const visibleMarkers = matchingPredicted
          .map((m) => ({ m, x: ppmToX(m.shiftPpm, cssW, ppmL, ppmR) }))
          .filter((item) => item.x >= PAD_LEFT && item.x <= cssW - PAD_RIGHT)
          .sort((a, b) => a.x - b.x);

        const stickMaxH = Math.max(12, usableH * 0.92);
        const allowTwoRows = ghostTrackH >= 50;
        const labelRowEndX = allowTwoRows ? [PAD_LEFT + 56, PAD_LEFT + 4] : [PAD_LEFT + 56];

        ctx.font = '600 9px "JetBrains Mono", monospace';
        ctx.textAlign = "center";
        ctx.textBaseline = "top";

        for (let i = 0; i < visibleMarkers.length; i++) {
          const { m, x } = visibleMarkers[i]!;
          const conf =
            m.confidence != null && Number.isFinite(m.confidence)
              ? Math.max(0, Math.min(1, m.confidence))
              : 1;
          const stickH = stickMaxH * (0.60 + 0.40 * conf);
          const yTop = ghostBaseY - stickH;
          const isAssigned = Boolean(m.assignedMultipletId);

          ctx.strokeStyle = isAssigned ? assignedStickInk : stickInk;
          ctx.lineWidth = isAssigned ? 1.35 : 1.1;
          ctx.beginPath();
          ctx.moveTo(x, ghostBaseY);
          ctx.lineTo(x, yTop);
          ctx.stroke();

          ctx.fillStyle = isAssigned ? assignedStickInk : stickInk;
          ctx.beginPath();
          ctx.arc(x, yTop, isAssigned ? 2.1 : 1.65, 0, Math.PI * 2);
          ctx.fill();

          stickHits.push({
            atomId: m.atomId,
            label: m.label,
            shiftPpm: m.shiftPpm,
            nucleus: m.nucleus,
            multiplicity: m.multiplicity,
            confidence: m.confidence,
            assignedMultipletId: m.assignedMultipletId,
            x,
            yTop,
            yBase: ghostBaseY,
          });

          const compact = truncateLabel(m.label, 8);
          const labelW = Math.ceil(compact.length * 5.6 + 4);
          const lx = Math.max(
            PAD_LEFT + 2,
            Math.min(cssW - PAD_RIGHT - labelW - 2, x - labelW * 0.5),
          );
          let chosenRow = -1;
          for (let r = 0; r < labelRowEndX.length; r++) {
            if (lx >= labelRowEndX[r]! + 3) {
              chosenRow = r;
              break;
            }
          }
          if (chosenRow !== -1) {
            labelRowEndX[chosenRow] = lx + labelW;
            const ly = ghostTopY + 2 + chosenRow * 10;
            ctx.fillStyle = isAssigned ? assignedStickInk : stickInk;
            ctx.fillText(compact, lx + labelW * 0.5, ly);
          }
        }

        ctx.restore();
      }
      predictedStickHitsRef.current = stickHits;

      ctx.restore();
      layer0DirtyRef.current = false;
    };

    // ---------------------------------------------------------------------------------------
    // Layer 1: Blit Layer-0 + draw predicted stick highlight, crosshair & zoom/integrate box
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
      const resolvedTheme = themeRef.current;
      const pal = canvasPalette(resolvedTheme);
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
      const plotH = Math.max(1, axisY - padTop);
      const env = envelopeRef.current;
      const ppmL = env?.ppmLeft ?? s.ppmLeft;
      const ppmR = env?.ppmRight ?? s.ppmRight;

      ctx.save();
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

      // Highlight active/hovered predicted shift stick cleanly in Layer 1
      const ghostBounds = ghostBoundsRef.current;
      const extHlAtom = highlightedAtomIdRef.current;
      const hovHlAtom = hoveredPredictedAtomRef.current;
      if (
        ghostBounds.active &&
        !isPrint &&
        (extHlAtom !== null || hovHlAtom !== null) &&
        predictedStickHitsRef.current.length > 0
      ) {
        const isDark = resolvedTheme === "dark";
        const hits = predictedStickHitsRef.current;
        for (let i = 0; i < hits.length; i++) {
          const hit = hits[i]!;
          if (hit.atomId !== extHlAtom && hit.atomId !== hovHlAtom) continue;

          const isCarbon = hit.nucleus === "13C";
          const vividColor = isCarbon
            ? isDark
              ? "#fbbf24"
              : "#d97706"
            : isDark
              ? "#818cf8"
              : "#4f46e5";
          const haloFill = isCarbon
            ? isDark
              ? "rgba(251, 191, 36, 0.24)"
              : "rgba(217, 119, 6, 0.20)"
            : isDark
              ? "rgba(129, 140, 248, 0.26)"
              : "rgba(79, 70, 229, 0.20)";
          const pillTextColor = isCarbon && isDark ? "#0c0d10" : "#ffffff";

          // Soft highlight column inside ghost strip
          ctx.fillStyle = haloFill;
          ctx.fillRect(hit.x - 6, ghostBounds.top, 12, ghostBounds.bottom - ghostBounds.top);

          // Vertical dashed comparison guide extending up across the experimental spectrum
          ctx.save();
          ctx.strokeStyle = vividColor;
          ctx.globalAlpha = 0.45;
          ctx.lineWidth = 1;
          ctx.setLineDash([3, 3]);
          ctx.beginPath();
          ctx.moveTo(hit.x, padTop);
          ctx.lineTo(hit.x, ghostBounds.top);
          ctx.stroke();
          ctx.restore();

          // Bright highlighted stick + cap halo
          ctx.strokeStyle = vividColor;
          ctx.lineWidth = 2.25;
          ctx.beginPath();
          ctx.moveTo(hit.x, hit.yBase);
          ctx.lineTo(hit.x, hit.yTop);
          ctx.stroke();

          ctx.fillStyle = haloFill;
          ctx.beginPath();
          ctx.arc(hit.x, hit.yTop, 5.5, 0, Math.PI * 2);
          ctx.fill();

          ctx.fillStyle = vividColor;
          ctx.beginPath();
          ctx.arc(hit.x, hit.yTop, 2.8, 0, Math.PI * 2);
          ctx.fill();

          // Compact callout pill above ghost strip divider
          const ppmFormatted = hit.shiftPpm.toFixed(isCarbon ? 1 : 2);
          const multSuffix = hit.multiplicity ? ` (${hit.multiplicity})` : "";
          const callout = `${hit.label}${multSuffix} · ${ppmFormatted} ppm`;
          const pillW = Math.ceil(callout.length * 5.9 + 12);
          const pillH = 16;
          const px = Math.max(
            PAD_LEFT + 2,
            Math.min(cssW - PAD_RIGHT - pillW - 2, hit.x - pillW * 0.5),
          );
          const py = Math.max(padTop + 4, ghostBounds.top - pillH - 3);

          traceRoundedRectPath(ctx, px, py, pillW, pillH, 4);
          ctx.fillStyle = vividColor;
          ctx.fill();

          ctx.fillStyle = pillTextColor;
          ctx.font = '600 9.5px "JetBrains Mono", monospace';
          ctx.textAlign = "center";
          ctx.textBaseline = "middle";
          ctx.fillText(callout, px + pillW * 0.5, py + pillH * 0.5);
        }
      }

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
        if (x >= PAD_LEFT && x <= cssW - PAD_RIGHT && y >= padTop && y <= axisY) {
          const isManualRef = !assignModeRef.current && s.manualRefActive;
          ctx.save();
          ctx.strokeStyle = isManualRef ? pal.accent : pal.axis;
          ctx.setLineDash([3, 3]);
          ctx.lineWidth = 1;
          ctx.beginPath();
          ctx.moveTo(x, padTop);
          ctx.lineTo(x, axisY);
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

    const findPredictedStickAt = (xCss: number, yCss: number): PredictedStickHit | null => {
      const bounds = ghostBoundsRef.current;
      if (!bounds.active) return null;
      if (yCss < bounds.top - 4 || yCss > bounds.bottom + 4) return null;
      const hits = predictedStickHitsRef.current;
      let best: PredictedStickHit | null = null;
      let bestDist = 11;
      for (let i = 0; i < hits.length; i++) {
        const hit = hits[i]!;
        const dist = Math.abs(hit.x - xCss);
        if (dist < bestDist) {
          best = hit;
          bestDist = dist;
        }
      }
      return best;
    };

    const activeTouches = activeTouchesRef.current;
    const rejectedTouchIds = new Set<number>();
    let pinchState: {
      startMidX: number;
      startDist: number;
      origLeft: number;
      origRight: number;
      anchorPpm: number;
    } | null = null;
    let longPressTimer: number | null = null;
    let longPressOrigin: { pointerId: number; clientX: number; clientY: number } | null = null;
    let longPressFiredPointerId: number | null = null;
    let pendingTouchBadge: { pointerId: number; box: IntegralBadgeBox } | null = null;
    let lastTouchTap: { timeMs: number; x: number; y: number } | null = null;

    const isTouchOrPen = (pointerType: string): boolean => pointerType === "touch" || pointerType === "pen";
    const isLargePalmContact = (e: PointerEvent): boolean =>
      e.pointerType === "touch" && (e.width > PALM_CONTACT_MAX_PX || e.height > PALM_CONTACT_MAX_PX);

    const cancelLongPress = (): void => {
      if (longPressTimer !== null) {
        window.clearTimeout(longPressTimer);
        longPressTimer = null;
      }
      longPressOrigin = null;
    };

    const findIntegralBadgeAt = (xCss: number, yCss: number, padPx = 0): IntegralBadgeBox | null => {
      for (let i = 0; i < integralBoxesRef.current.length; i++) {
        const b = integralBoxesRef.current[i]!;
        if (xCss >= b.x - padPx && xCss <= b.x + b.w + padPx && yCss >= b.y - padPx && yCss <= b.y + b.h + padPx) {
          return b;
        }
      }
      return null;
    };

    const openIntegralCalPopover = (box: IntegralBadgeBox, rect: { width: number; height: number }): void => {
      setCalDraft(box.currentH.toFixed(1));
      setCalPopover({
        id: box.id,
        label: box.label,
        x: Math.max(12, Math.min(box.x, Math.max(12, rect.width - 180))),
        y: Math.max(12, box.y - 70),
      });
    };

    const anchorPinchFromTouches = (): void => {
      if (activeTouches.size < 2) {
        pinchState = null;
        return;
      }
      const iter = activeTouches.values();
      const p1 = iter.next().value as { x: number; y: number };
      const p2 = iter.next().value as { x: number; y: number };
      const rect = cachedRectRef.current;
      const plotW = Math.max(1, rect.width - PAD_LEFT - PAD_RIGHT);
      const s = stateRef.current;
      const origLeft = envelopeRef.current?.ppmLeft ?? s.ppmLeft;
      const origRight = envelopeRef.current?.ppmRight ?? s.ppmRight;
      const origSpan = Math.max(MIN_BOX_ZOOM_SPAN_PPM, origLeft - origRight);
      const startMidX = 0.5 * (p1.x + p2.x);
      const midFrac = (startMidX - rect.left - PAD_LEFT) / plotW;
      const anchorPpm = origLeft - midFrac * origSpan;
      pinchState = {
        startMidX,
        startDist: Math.max(12, Math.hypot(p2.x - p1.x, p2.y - p1.y)),
        origLeft,
        origRight,
        anchorPpm,
      };
    };

    const onContextMenu = (e: MouseEvent): void => {
      if (!assignModeRef.current && stateRef.current.activeHud === "phase") {
        e.preventDefault();
      }
    };

    const onPointerDown = (e: PointerEvent): void => {
      setRefPopover(null);
      setCalPopover(null);

      if (e.pointerType === "pen") {
        lastPenActiveMsRef.current = performance.now();
        if (panDragRef.current?.pointerType === "touch") {
          cancelLongPress();
          panDragRef.current = null;
        }
      }

      if (e.pointerType === "touch") {
        if (isLargePalmContact(e)) {
          rejectedTouchIds.add(e.pointerId);
          return;
        }
        const nextTouchCount = activeTouches.has(e.pointerId) ? activeTouches.size : activeTouches.size + 1;
        if (nextTouchCount === 1 && performance.now() - lastPenActiveMsRef.current < PALM_REJECT_WINDOW_MS) {
          rejectedTouchIds.add(e.pointerId);
          return;
        }
        activeTouches.set(e.pointerId, { x: e.clientX, y: e.clientY });
        canvas.setPointerCapture(e.pointerId);
        if (activeTouches.size >= 2) {
          cancelLongPress();
          pendingTouchBadge = null;
          lastTouchTap = null;
          panDragRef.current = null;
          boxZoomDragRef.current = null;
          if (phaseDragRef.current) {
            phaseDragRef.current = null;
            draggingPhaseRef.current = false;
            requestBinaryFrame.current();
          }
          anchorPinchFromTouches();
          scheduler.markDirty();
          return;
        }
      }

      const rect = cachedRectRef.current;
      const xCss = e.clientX - rect.left;
      const yCss = e.clientY - rect.top;
      const s = stateRef.current;
      const pointerType = e.pointerType || "mouse";
      const touchOrPen = isTouchOrPen(pointerType);
      const isNeutralMode =
        !assignModeRef.current &&
        s.activeHud === "none" &&
        !s.manualRefActive &&
        !s.boxZoomActive &&
        !s.integrateActive;

      // Predicted shift stick click (works in both Spectra and Assign modes when not in a drag/ref tool)
      if (e.button === 0 && (assignModeRef.current || isNeutralMode)) {
        const hitStick = findPredictedStickAt(xCss, yCss);
        if (hitStick) {
          if (touchOrPen) triggerOsiHaptic("selection");
          callbacksRef.current.onClickPredictedShift?.(hitStick.atomId, hitStick.shiftPpm);
          return;
        }
      }

      // Check clickable integral calibration badge (1H spectra only, when not in assign/phase/zoom mode)
      const hitBadge =
        isNeutralMode && isProtonSpectrum(s.nucleus)
          ? findIntegralBadgeAt(xCss, yCss, touchOrPen ? 6 : 0)
          : null;
      if (hitBadge && !touchOrPen) {
        openIntegralCalPopover(hitBadge, rect);
        return;
      }

      // Assign mode: clicking a multiplet band selects/arms it
      if (assignModeRef.current && e.button === 0 && !touchOrPen) {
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
        if (touchOrPen) triggerOsiHaptic("selection");
        return;
      }

      canvas.setPointerCapture(e.pointerId);

      if (!assignModeRef.current && s.activeHud === "phase") {
        const isPh1 = e.button === 2 || e.altKey;
        draggingPhaseRef.current = true;
        phaseDragRef.current = {
          pointerId: e.pointerId,
          pointerType,
          startX: e.clientX,
          startY: e.clientY,
          origPh0: s.ph0Deg,
          origPh1: s.ph1Deg,
          isPh1,
          axisLock: "none",
        };
        return;
      }

      if (!assignModeRef.current && s.integrateActive && e.button === 0) {
        boxZoomDragRef.current = {
          pointerId: e.pointerId,
          pointerType,
          startX: xCss,
          currentX: xCss,
          mode: "integrate",
        };
        scheduler.markDirty();
        return;
      }

      if (!assignModeRef.current && s.boxZoomActive && e.button === 0) {
        boxZoomDragRef.current = {
          pointerId: e.pointerId,
          pointerType,
          startX: xCss,
          currentX: xCss,
          mode: "zoom",
        };
        scheduler.markDirty();
        return;
      }

      if (e.button === 0 || e.button === 1) {
        if (touchOrPen && hitBadge) {
          pendingTouchBadge = { pointerId: e.pointerId, box: hitBadge };
        }
        panDragRef.current = {
          pointerId: e.pointerId,
          pointerType,
          startX: e.clientX,
          startY: e.clientY,
          origLeft: envelopeRef.current?.ppmLeft ?? s.ppmLeft,
          origRight: envelopeRef.current?.ppmRight ?? s.ppmRight,
          moved: false,
        };

        // 500ms Long-Press on integral badge or multiplet peak (touch / stationary Apple Pencil)
        if (touchOrPen && (isNeutralMode || assignModeRef.current)) {
          const ppmAtDown = xToPpm(xCss, rect.width);
          const hitMultiplet = findMultipletAtPpm(ppmAtDown, rect.width);
          if (hitBadge || hitMultiplet) {
            cancelLongPress();
            const originPointerId = e.pointerId;
            const originClientX = e.clientX;
            const originClientY = e.clientY;
            const originXCss = xCss;
            const originYCss = yCss;
            longPressOrigin = { pointerId: originPointerId, clientX: originClientX, clientY: originClientY };
            longPressTimer = window.setTimeout(() => {
              longPressTimer = null;
              longPressOrigin = null;
              if (pinchState !== null || activeTouches.size > 1) return;
              if (panDragRef.current?.pointerId !== originPointerId || panDragRef.current.moved) return;

              longPressFiredPointerId = originPointerId;
              panDragRef.current = null;
              pendingTouchBadge = null;
              lastTouchTap = null;
              const curRect = cachedRectRef.current;
              const curState = stateRef.current;

              if (assignModeRef.current && hitMultiplet) {
                triggerOsiHaptic("medium");
                callbacksRef.current.onSelectMultiplet?.(hitMultiplet.id);
                return;
              }
              if (hitBadge && isProtonSpectrum(curState.nucleus)) {
                triggerOsiHaptic("medium");
                openIntegralCalPopover(hitBadge, curRect);
                return;
              }
              if (hitMultiplet) {
                triggerOsiHaptic("medium");
                if (isProtonSpectrum(curState.nucleus)) {
                  const matchingBox = integralBoxesRef.current.find((b) => b.id === hitMultiplet.id);
                  if (matchingBox) {
                    openIntegralCalPopover(matchingBox, curRect);
                  } else {
                    const normH = multipletNormalizedH(hitMultiplet) ?? 1.0;
                    setCalDraft(normH.toFixed(1));
                    setCalPopover({
                      id: hitMultiplet.id,
                      label: multipletDisplayLabel(hitMultiplet),
                      x: Math.max(12, Math.min(originXCss, Math.max(12, curRect.width - 180))),
                      y: Math.max(12, Math.min(originYCss - 70, Math.max(12, curRect.height - 130))),
                    });
                  }
                } else {
                  setRefDraft(hitMultiplet.ppm_center.toFixed(2));
                  setRefPopover({
                    clickedPpm: hitMultiplet.ppm_center,
                    x: Math.max(12, Math.min(originXCss, Math.max(12, curRect.width - 210))),
                    y: Math.max(40, Math.min(originYCss, Math.max(40, curRect.height - 130))),
                  });
                }
              }
            }, LONG_PRESS_MS);
          }
        }
      }
    };

    const onPointerMove = (e: PointerEvent): void => {
      if (e.pointerType === "pen") {
        lastPenActiveMsRef.current = performance.now();
      }
      if (e.pointerType === "touch") {
        if (rejectedTouchIds.has(e.pointerId)) return;
        if (isLargePalmContact(e)) {
          rejectedTouchIds.add(e.pointerId);
          activeTouches.delete(e.pointerId);
          if (longPressOrigin?.pointerId === e.pointerId) cancelLongPress();
          if (panDragRef.current?.pointerId === e.pointerId) panDragRef.current = null;
          if (activeTouches.size < 2) pinchState = null;
          else anchorPinchFromTouches();
          return;
        }
        if (activeTouches.has(e.pointerId)) {
          activeTouches.set(e.pointerId, { x: e.clientX, y: e.clientY });
        }
        if (pinchState && activeTouches.size >= 2) {
          const iter = activeTouches.values();
          const p1 = iter.next().value as { x: number; y: number };
          const p2 = iter.next().value as { x: number; y: number };
          const rect = cachedRectRef.current;
          const plotW = Math.max(1, rect.width - PAD_LEFT - PAD_RIGHT);
          const s = stateRef.current;
          const curMidX = 0.5 * (p1.x + p2.x);
          const curDist = Math.max(12, Math.hypot(p2.x - p1.x, p2.y - p1.y));
          const origSpan = Math.max(MIN_BOX_ZOOM_SPAN_PPM, pinchState.origLeft - pinchState.origRight);
          const fullSpan = Math.max(MIN_BOX_ZOOM_SPAN_PPM, s.fullPpmLeft - s.fullPpmRight);
          const zoomRatio = curDist / pinchState.startDist;
          const nextSpan = Math.max(MIN_BOX_ZOOM_SPAN_PPM, Math.min(fullSpan, origSpan / zoomRatio));
          const curMidFrac = (curMidX - rect.left - PAD_LEFT) / plotW;
          const nextLeft = pinchState.anchorPpm + curMidFrac * nextSpan;
          callbacksRef.current.onUpdateState(
            clampPpmWindow(nextLeft, nextLeft - nextSpan, s.fullPpmLeft, s.fullPpmRight),
          );
          return;
        }
      }

      if (longPressOrigin && longPressOrigin.pointerId === e.pointerId) {
        if (Math.hypot(e.clientX - longPressOrigin.clientX, e.clientY - longPressOrigin.clientY) > LONG_PRESS_MOVE_SLOP_PX) {
          cancelLongPress();
        }
      }

      const rect = cachedRectRef.current;
      const xCss = e.clientX - rect.left;
      const yCss = e.clientY - rect.top;
      cursorPxRef.current = { x: xCss, y: yCss };

      const ppm = xToPpm(xCss, rect.width);
      if (!assignModeRef.current) setEphemeralCursorPpm(ppm);
      callbacksRef.current.onCursorPpm?.(ppm);

      const isDragging = Boolean(phaseDragRef.current || boxZoomDragRef.current || panDragRef.current);
      let hoverChanged = false;
      if (!isDragging) {
        const hitStick = findPredictedStickAt(xCss, yCss);
        const nextAtomId = hitStick?.atomId ?? null;
        if (hoveredPredictedAtomRef.current !== nextAtomId) {
          hoveredPredictedAtomRef.current = nextAtomId;
          callbacksRef.current.onHoverPredictedAtom?.(nextAtomId);
          hoverChanged = true;
        }
        if (assignModeRef.current) {
          if (hitStick) {
            callbacksRef.current.onHoverMultiplet?.(hitStick.assignedMultipletId ?? null);
          } else {
            const m = findMultipletAtPpm(ppm, rect.width);
            callbacksRef.current.onHoverMultiplet?.(m?.id ?? null);
          }
        }
      }

      if (phaseDragRef.current) {
        const drag = phaseDragRef.current;
        if (drag.pointerId !== e.pointerId) return;
        const dy = drag.startY - e.clientY;
        const dx = e.clientX - drag.startX;
        if (isTouchOrPen(drag.pointerType)) {
          // 1-Finger 120fps Touch/Pencil NMR Drag-Phasing: horizontal -> PH0, vertical (or Shift/Alt) -> PH1
          if (drag.axisLock === "none" && Math.hypot(dx, dy) >= PHASE_AXIS_LOCK_PX) {
            drag.axisLock = Math.abs(dy) > Math.abs(dx) * 1.25 ? "ph1" : "ph0";
          }
          const usePh1 =
            e.shiftKey ||
            e.altKey ||
            drag.axisLock === "ph1" ||
            (drag.axisLock === "none" && Math.abs(dy) > Math.abs(dx) * 1.25);
          if (usePh1) {
            callbacksRef.current.onUpdateState({
              ph1Deg: Math.max(-360, Math.min(360, drag.origPh1 + dy * 0.6)),
            });
          } else {
            callbacksRef.current.onUpdateState({
              ph0Deg: Math.max(-180, Math.min(180, drag.origPh0 + dx * 0.45)),
            });
          }
        } else {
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
        }
        return;
      }

      if (boxZoomDragRef.current) {
        if (boxZoomDragRef.current.pointerId !== e.pointerId) return;
        boxZoomDragRef.current.currentX = xCss;
        scheduler.markDirty();
        return;
      }

      if (panDragRef.current) {
        const pan = panDragRef.current;
        if (pan.pointerId !== e.pointerId) return;
        const distPx = Math.hypot(e.clientX - pan.startX, e.clientY - pan.startY);
        if (!pan.moved && isTouchOrPen(pan.pointerType) && distPx <= LONG_PRESS_MOVE_SLOP_PX) {
          return;
        }
        if (distPx > 3) {
          pan.moved = true;
          if (pendingTouchBadge?.pointerId === e.pointerId) {
            pendingTouchBadge = null;
          }
        }
        const s = stateRef.current;
        const plotW = Math.max(1, rect.width - PAD_LEFT - PAD_RIGHT);
        const span = pan.origLeft - pan.origRight;
        const dxPx = e.clientX - pan.startX;
        const shiftPpm = (dxPx / plotW) * span;
        callbacksRef.current.onUpdateState(
          clampPpmWindow(
            pan.origLeft + shiftPpm,
            pan.origRight + shiftPpm,
            s.fullPpmLeft,
            s.fullPpmRight,
          ),
        );
        return;
      }

      if (hoverChanged || stateRef.current.crosshairEnabled) {
        scheduler.markDirty();
      }
    };

    const finishPointer = (e: PointerEvent, cancelled: boolean): void => {
      if (canvas.hasPointerCapture(e.pointerId)) {
        canvas.releasePointerCapture(e.pointerId);
      }
      if (e.pointerType === "touch") {
        if (rejectedTouchIds.delete(e.pointerId)) return;
        activeTouches.delete(e.pointerId);
        if (activeTouches.size < 2) {
          pinchState = null;
        } else {
          anchorPinchFromTouches();
        }
      }
      if (longPressOrigin?.pointerId === e.pointerId) {
        cancelLongPress();
      }
      if (longPressFiredPointerId === e.pointerId) {
        longPressFiredPointerId = null;
        return;
      }

      const activePan = panDragRef.current;
      if (activePan && activePan.pointerId === e.pointerId) {
        panDragRef.current = null;
        const badgeTap = pendingTouchBadge?.pointerId === e.pointerId ? pendingTouchBadge.box : null;
        if (pendingTouchBadge?.pointerId === e.pointerId) pendingTouchBadge = null;

        if (!cancelled && !activePan.moved && isTouchOrPen(activePan.pointerType)) {
          const rect = cachedRectRef.current;
          const xCss = e.clientX - rect.left;
          const s = stateRef.current;
          if (badgeTap && !assignModeRef.current && isProtonSpectrum(s.nucleus)) {
            triggerOsiHaptic("selection");
            openIntegralCalPopover(badgeTap, rect);
            lastTouchTap = null;
            return;
          }
          if (assignModeRef.current) {
            const ppm = xToPpm(xCss, rect.width);
            const hitM = findMultipletAtPpm(ppm, rect.width);
            if (hitM) {
              triggerOsiHaptic("selection");
              callbacksRef.current.onSelectMultiplet?.(hitM.id);
              lastTouchTap = null;
              return;
            }
          }
          // Double-tap in neutral mode resets to full spectrum
          const now = performance.now();
          if (
            lastTouchTap &&
            now - lastTouchTap.timeMs <= DOUBLE_TAP_MS &&
            Math.hypot(e.clientX - lastTouchTap.x, e.clientY - lastTouchTap.y) <= DOUBLE_TAP_SLOP_PX
          ) {
            lastTouchTap = null;
            triggerOsiHaptic("selection");
            callbacksRef.current.onFullSpectrum();
          } else {
            lastTouchTap = { timeMs: now, x: e.clientX, y: e.clientY };
          }
        } else if (activePan.moved) {
          lastTouchTap = null;
        }
      }

      if (phaseDragRef.current && phaseDragRef.current.pointerId === e.pointerId) {
        const drag = phaseDragRef.current;
        phaseDragRef.current = null;
        draggingPhaseRef.current = false;
        const s = stateRef.current;
        callbacksRef.current.onCommitPhase(s.ph0Deg, s.ph1Deg);
        if (!cancelled && isTouchOrPen(drag.pointerType)) {
          triggerOsiHaptic("light");
        }
      }
      if (boxZoomDragRef.current && boxZoomDragRef.current.pointerId === e.pointerId) {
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
            if (isTouchOrPen(drag.pointerType)) triggerOsiHaptic("light");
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
            if (isTouchOrPen(drag.pointerType)) triggerOsiHaptic("selection");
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
      let hoverCleared = false;
      if (hoveredPredictedAtomRef.current !== null) {
        hoveredPredictedAtomRef.current = null;
        callbacksRef.current.onHoverPredictedAtom?.(null);
        hoverCleared = true;
      }
      if (hoverCleared || stateRef.current.crosshairEnabled) {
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
      cancelLongPress();
      activeTouches.clear();
      rejectedTouchIds.clear();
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
      style={{ touchAction: "none" }}
      aria-label={assignMode ? "BondSmith Assign Spectra Canvas" : "BondSmith 1D NMR Spectra Canvas"}
    >
      <canvas
        ref={canvasRef}
        className="viewport-canvas"
        style={{
          touchAction: "none",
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
            Drop a Bruker experiment folder, a sample folder with several experiments, a zipped folder, a JCAMP-DX
            (.jdx/.dx/.jcamp), Varian (.fid), CSV/TSV, or the fid / acqus / pdata/1/1r file anywhere in the window.
          </span>
          <div className="spectra-empty-actions">
            <button type="button" className="primary-btn" onClick={onPickBrukerFolder}>
              Open Bruker Folder…
            </button>
            <button type="button" className="secondary-btn" onClick={onPickBrukerFile}>
              Open ZIP / File…
            </button>
            {onOpenMultiVendorFile && (
              <button type="button" className="secondary-btn" onClick={onOpenMultiVendorFile}>
                Open JCAMP / Varian / CSV…
              </button>
            )}
          </div>
        </div>
      )}
    </div>
  );
};

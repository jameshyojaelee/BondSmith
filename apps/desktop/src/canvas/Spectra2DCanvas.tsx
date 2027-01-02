import React, { useEffect, useLayoutEffect, useRef, useState } from "react";
import { contourPair, gradientColor, type ContourStyle } from "../contourStyle";
import {
  NMR2_FLAG_HAS_NEGATIVE,
  NMR2_HEADER_BYTES,
  NMR2_LEVEL_DESCRIPTOR_BYTES,
  NMR2_MAX_LEVELS,
  NMR2_SEGMENT_BYTES,
  NMR2_VERSION,
  decodeNmr2Buffer,
  type Contour2DFrame,
  type Contour2DLevel,
} from "../ipc/wire";
import { setEphemeralCursorPpm, setEphemeralTelemetry } from "../state/ephemeral";
import { canvasPalette, type CanvasPalette, type ResolvedTheme } from "../theme";
import { DemandScheduler, type SchedulerTelemetry } from "./scheduler";

export {
  NMR2_FLAG_HAS_NEGATIVE,
  NMR2_HEADER_BYTES,
  NMR2_LEVEL_DESCRIPTOR_BYTES,
  NMR2_MAX_LEVELS,
  NMR2_SEGMENT_BYTES,
  NMR2_VERSION,
  decodeNmr2Buffer,
  type Contour2DFrame,
  type Contour2DLevel,
};

/**
 * 120fps 2D NMR contour viewport (COSY / HSQC / HMBC / NOESY / ROESY / TOCSY / DOSY).
 *
 * Same demand-driven design as `SpectraCanvas`: nothing is scheduled while idle (0 Hz).
 * - Layer 0 (offscreen): grid, axes, contours, docked F2 / F1 projection tracks, cross-peak pins.
 *   Contours live in their own bitmap so a pan / zoom gesture blits it instead of re-stroking
 *   up to 120k segments per frame; it is re-stroked once the gesture settles.
 * - Layer 1 (visible canvas): crosshair, readout, box-zoom rectangle, hover / selection rings.
 *   Pointer moves only touch Layer 1 and never cause a React render.
 *
 * Orientation follows NMR convention: F2 descends left to right, F1 descends bottom to top, so
 * a homonuclear diagonal runs from the bottom-left to the top-right corner.
 */

// ---------------------------------------------------------------------------------------------
// Component types
// ---------------------------------------------------------------------------------------------

export type Nmr2DExperiment = "COSY" | "HSQC" | "HMBC" | "NOESY" | "ROESY" | "TOCSY" | "DOSY";

/** Axis window. `High` is drawn at the left (F2) or the bottom (F1). */
export interface Spectra2DView {
  readonly f2High: number;
  readonly f2Low: number;
  readonly f1High: number;
  readonly f1Low: number;
}

export interface Spectra2DAxis {
  /** `"1H"`, `"13C"`, `"15N"`, ... */
  readonly nucleus?: string;
  /** Replaces the `δ` label, for example `"log D"` for a DOSY diffusion axis. */
  readonly label?: string;
  /** Defaults to `"ppm"`; pass `""` for a unitless axis. */
  readonly unit?: string;
  readonly readoutDecimals?: number;
}

/** How far, in ppm, a marker may go from the pointer to the top of a peak. */
export interface CrossPeakReach {
  readonly f2: number;
  readonly f1: number;
}

export interface CrossPeak2DItem {
  readonly id: string;
  readonly f2Ppm: number;
  readonly f1Ppm: number;
  readonly label?: string;
  readonly intensity?: number;
  readonly volume?: number;
  /** `false` for a negative peak, such as CH2 in a multiplicity-edited HSQC. */
  readonly isPositive?: boolean;
  readonly assigned?: boolean;
}

export interface Projection1DTrack {
  /** Monotonic axis values (ascending or descending), same length as `intensities`. */
  readonly ppmPoints: ArrayLike<number>;
  readonly intensities: ArrayLike<number>;
  readonly label?: string;
  /** True when the 1D trace carries signed negative peaks (e.g. DEPT-135 CH2 inversion). */
  readonly isSigned?: boolean;
  /** True when docked from an external high-resolution 1D experiment (1H / 13C / DEPT). */
  readonly isExternal?: boolean;
  /** Optional nucleus tag (e.g. `"1H"`, `"13C"`, `"DEPT-135"`). */
  readonly nucleus?: string;
}

/** Shared type alias for docked external high-resolution 1D traces along F2/F1 margins. */
export type External1DTrack = Projection1DTrack;

export interface Spectra2DCanvasProps {
  /** Changing this resets the view and the contour threshold. */
  readonly datasetId: string;
  readonly experiment: Nmr2DExperiment;
  readonly frame: Contour2DFrame | null;
  readonly theme: ResolvedTheme;
  readonly printPreviewLock?: boolean;
  /**
   * Full spectral window. Pass it whenever frames are extracted per viewport; without it the
   * bounds of the first frame of each `datasetId` are used.
   */
  readonly fullBounds?: Spectra2DView;
  /**
   * Absolute intensity of threshold multiplier 1.0, constant for a dataset. Without it the
   * lowest level of the first frame of each `datasetId` is used.
   */
  readonly baseLevel?: number;
  readonly f2Axis?: Spectra2DAxis;
  readonly f1Axis?: Spectra2DAxis;
  readonly f2Projection?: Projection1DTrack | null;
  readonly f1Projection?: Projection1DTrack | null;
  /** Optional docked external high-res 1D trace (1H / 13C / DEPT-135) overriding the top F2 margin. */
  readonly externalF2Track?: External1DTrack | null;
  /** Optional docked external high-res 1D trace (1H / 13C / DEPT-135) overriding the left F1 margin. */
  readonly externalF1Track?: External1DTrack | null;
  readonly crossPeaks?: readonly CrossPeak2DItem[];
  readonly selectedPeakId?: string | null;
  /** Peaks lit up from elsewhere, for example by hovering an atom on the structure canvas. */
  readonly highlightedPeakIds?: ReadonlySet<string>;
  /** Controls visibility of 2D cross-peak markers (default `true`). */
  readonly showPeakMarkers?: boolean;
  /** Fires when the user toggles 2D cross-peak marker visibility (`⇧M`). */
  readonly onTogglePeakMarkers?: () => void;
  /** Fires when the user requests clearing all 2D cross-peak markers. */
  readonly onClearAllPeakMarkers?: () => void;
  /** Applied once per new object. This is a command, so do not echo `onViewChange` into it. */
  readonly requestedView?: Spectra2DView | null;
  /** Hides the badges and the toolbar and stops publishing to the status bar (split views). */
  readonly compact?: boolean;
  /** Extra header text, for example `"500 MHz · CDCl3"`. */
  readonly subtitle?: string;
  readonly contourStyle?: ContourStyle;
  /** Fires at most once per rendered frame; `settled` marks the end of a gesture. */
  readonly onViewChange?: (view: Spectra2DView, settled: boolean) => void;
  /**
   * New absolute contour floor. Raising it hides levels locally at once; going below the
   * extracted floor needs a new `frame` from the host. Without this callback the threshold
   * cannot go below the base level.
   */
  readonly onThresholdChange?: (threshold: number, multiplier: number, settled: boolean) => void;
  /** `null` when an empty spot is clicked. */
  readonly onSelectCrossPeak?: (peakId: string | null) => void;
  /** Click on an empty spot in Pick mode. The Pick button is hidden without this callback. */
  readonly onPickCrossPeak?: (f2Ppm: number, f1Ppm: number, reach: CrossPeakReach | null) => void;
  /** A marker was dragged to a new place. */
  readonly onMoveCrossPeak?: (peakId: string, f2Ppm: number, f1Ppm: number, reach: CrossPeakReach | null) => void;
  /** Delete was pressed with a marker selected. */
  readonly onDeleteCrossPeak?: (peakId: string) => void;
  readonly onHoverCrossPeak?: (peakId: string | null) => void;
  readonly onCursorPpm?: (cursor: { readonly f2Ppm: number; readonly f1Ppm: number } | null) => void;
  readonly onTelemetry?: (telemetry: SchedulerTelemetry) => void;
}

// ---------------------------------------------------------------------------------------------
// Constants and pure helpers
// ---------------------------------------------------------------------------------------------

const F2_TRACK_H = 64;
const F1_TRACK_W = 72;
const TRACK_GAP = 6;
const EDGE_PAD = 10;
const F1_AXIS_W = 58;
const PAD_TOP_BARE = 12;
const PAD_BOTTOM_BARE = 44;
const PAD_BOTTOM_CLEARANCE = 50;

const SETTLE_MS = 120;
/** Below this many visible segments the contours are re-stroked live instead of blitted. */
const LIVE_STROKE_SEGMENTS = 12_000;
const STROKE_CHUNK_SEGMENTS = 4096;
const MIN_SPAN_FRACTION = 5e-4;

export const CONTOUR_THRESHOLD_STEP = 1.25;
const THRESHOLD_STEP = CONTOUR_THRESHOLD_STEP;
const THRESHOLD_MIN = 1 / 64;
const THRESHOLD_MAX = 4096;
const PROJ_GAIN_MIN = 0.25;
const PROJ_GAIN_MAX = 50;
/** Absorbs the f64 to f32 rounding of level values so the base level is never culled at 1.0. */
const LEVEL_TOLERANCE = 1e-4;

const DRAG_SLOP_MOUSE_PX = 3;
const DRAG_SLOP_TOUCH_PX = 8;
const BOX_MIN_PX = 8;
const PIN_HIT_MOUSE_PX = 9;
const PIN_HIT_TOUCH_PX = 20;
const DOUBLE_TAP_MS = 320;
const DOUBLE_TAP_SLOP_PX = 28;
const MAX_PIN_LABELS = 150;

const MONO = '"JetBrains Mono", monospace';

const HOMONUCLEAR: ReadonlySet<Nmr2DExperiment> = new Set(["COSY", "NOESY", "ROESY", "TOCSY"]);

type Region = "plot" | "f2" | "f1";
type PointerMode = "navigate" | "zoom" | "pick";

interface PlotLayout {
  readonly left: number;
  readonly right: number;
  readonly top: number;
  readonly bottom: number;
  readonly w: number;
  readonly h: number;
  readonly f2TrackTop: number;
  readonly f1TrackLeft: number;
}

interface ResolvedAxis {
  readonly title: string;
  readonly symbol: string;
  readonly unit: string;
  readonly decimals: number;
}

const SUPERSCRIPT_DIGITS = "⁰¹²³⁴⁵⁶⁷⁸⁹";

function formatNucleus(nucleus: string): string {
  return nucleus.replace(/^\d+/, (n) => n.replace(/\d/g, (d) => SUPERSCRIPT_DIGITS[Number(d)] ?? d));
}

function defaultNucleus(axis: "f1" | "f2", experiment: Nmr2DExperiment): string {
  return axis === "f1" && (experiment === "HSQC" || experiment === "HMBC") ? "13C" : "1H";
}

function resolveAxis(
  axis: "f1" | "f2",
  experiment: Nmr2DExperiment,
  spec: Spectra2DAxis | undefined,
): ResolvedAxis {
  const isDiffusion = axis === "f1" && experiment === "DOSY";
  const label = spec?.label ?? (isDiffusion ? "log D" : undefined);
  const unit = spec?.unit ?? (label !== undefined ? "" : "ppm");
  const nucleus = spec?.nucleus ?? defaultNucleus(axis, experiment);
  const name = label ?? `${formatNucleus(nucleus)} δ`;
  return {
    title: unit ? `${name} (${unit})` : name,
    symbol: label ?? (axis === "f2" ? "δF2" : "δF1"),
    unit,
    decimals: spec?.readoutDecimals ?? (label === undefined && /^1H$/i.test(nucleus) ? 3 : 2),
  };
}

function computeLayout(cssW: number, cssH: number, padTop: number, padBottom: number): PlotLayout {
  const left = EDGE_PAD + F1_TRACK_W + TRACK_GAP;
  const top = padTop + F2_TRACK_H + TRACK_GAP;
  const w = Math.max(1, cssW - F1_AXIS_W - left);
  const h = Math.max(1, cssH - padBottom - top);
  return {
    left,
    top,
    w,
    h,
    right: left + w,
    bottom: top + h,
    f2TrackTop: padTop,
    f1TrackLeft: EDGE_PAD,
  };
}

/** Fits `[high, low]` inside `[fullHigh, fullLow]`, keeping its span when possible. */
function clampAxis(high: number, low: number, fullHigh: number, fullLow: number): [number, number] {
  const fullSpan = fullHigh - fullLow;
  const span = Math.max(fullSpan * MIN_SPAN_FRACTION, Math.min(fullSpan, high - low));
  const center = 0.5 * (high + low);
  const nextHigh = Math.min(fullHigh, Math.max(fullLow + span, center + 0.5 * span));
  return [nextHigh, nextHigh - span];
}

function clampView(view: Spectra2DView, full: Spectra2DView): Spectra2DView {
  const [f2High, f2Low] = clampAxis(view.f2High, view.f2Low, full.f2High, full.f2Low);
  const [f1High, f1Low] = clampAxis(view.f1High, view.f1Low, full.f1High, full.f1Low);
  return { f2High, f2Low, f1High, f1Low };
}

/** Orders the bounds and widens an empty axis; returns `null` when a bound is not finite. */
function normalizeBounds(b: Spectra2DView): Spectra2DView | null {
  if (![b.f2High, b.f2Low, b.f1High, b.f1Low].every(Number.isFinite)) return null;
  const order = (a: number, c: number): [number, number] => {
    const hi = Math.max(a, c);
    const lo = Math.min(a, c);
    const pad = Math.max(0.5, Math.abs(hi) * 1e-6);
    return hi > lo ? [hi, lo] : [hi + pad, lo - pad];
  };
  const [f2High, f2Low] = order(b.f2High, b.f2Low);
  const [f1High, f1Low] = order(b.f1High, b.f1Low);
  return { f2High, f2Low, f1High, f1Low };
}

function sameView(a: Spectra2DView | null, b: Spectra2DView | null): boolean {
  if (a === b) return true;
  return (
    a !== null &&
    b !== null &&
    a.f2High === b.f2High &&
    a.f2Low === b.f2Low &&
    a.f1High === b.f1High &&
    a.f1Low === b.f1Low
  );
}

function xOf(f2: number, v: Spectra2DView, l: PlotLayout): number {
  return l.left + ((v.f2High - f2) / (v.f2High - v.f2Low)) * l.w;
}

function yOf(f1: number, v: Spectra2DView, l: PlotLayout): number {
  return l.top + ((f1 - v.f1Low) / (v.f1High - v.f1Low)) * l.h;
}

function f2At(x: number, v: Spectra2DView, l: PlotLayout): number {
  return v.f2High - ((x - l.left) / l.w) * (v.f2High - v.f2Low);
}

function f1At(y: number, v: Spectra2DView, l: PlotLayout): number {
  return v.f1Low + ((y - l.top) / l.h) * (v.f1High - v.f1Low);
}

function regionAt(x: number, y: number, l: PlotLayout): Region | null {
  const inX = x >= l.left && x <= l.right;
  const inY = y >= l.top && y <= l.bottom;
  if (inX && inY) return "plot";
  if (inX) return "f2";
  if (inY) return "f1";
  return null;
}

function projectionTrackAt(x: number, y: number, l: PlotLayout): "f2" | "f1" | null {
  if (x >= l.left && x <= l.right && y >= l.f2TrackTop && y <= l.f2TrackTop + F2_TRACK_H) {
    return "f2";
  }
  if (x >= l.f1TrackLeft && x <= l.f1TrackLeft + F1_TRACK_W && y >= l.top && y <= l.bottom) {
    return "f1";
  }
  return null;
}

function formatProjectionGain(gain: number): string {
  return gain >= 10 ? gain.toFixed(0) : gain.toFixed(1);
}

function niceStep(span: number, targetTicks: number): number {
  const raw = span / Math.max(2, targetTicks);
  const mag = 10 ** Math.floor(Math.log10(raw));
  const norm = raw / mag;
  return norm < 1.5 ? mag : norm < 3.5 ? 2 * mag : norm < 7.5 ? 5 * mag : 10 * mag;
}

function forEachTick(high: number, low: number, step: number, fn: (value: number, text: string) => void): void {
  const decimals = Math.max(0, Math.min(6, -Math.floor(Math.log10(step) + 1e-9)));
  const last = Math.ceil(low / step - 1e-6);
  for (let k = Math.floor(high / step + 1e-6); k >= last; k--) {
    const value = k * step;
    // `+ 0` turns a rounded "-0" into "0".
    fn(value, (Number(value.toFixed(decimals)) + 0).toFixed(decimals));
  }
}

/** Index range `[start, end]` of a monotonic axis covering `[low, high]`, one point wider per side. */
function visibleRange(axis: ArrayLike<number>, n: number, high: number, low: number): [number, number] {
  const descending = axis[0]! > axis[n - 1]!;
  const firstNotBefore = (isBefore: (v: number) => boolean): number => {
    let lo = 0;
    let hi = n;
    while (lo < hi) {
      const mid = (lo + hi) >>> 1;
      if (isBefore(axis[mid]!)) lo = mid + 1;
      else hi = mid;
    }
    return lo;
  };
  const start = firstNotBefore(descending ? (v) => v > high : (v) => v < low);
  const end = firstNotBefore(descending ? (v) => v >= low : (v) => v <= high);
  return [Math.max(0, start - 1), Math.min(n - 1, end)];
}

function lowestLevel(frame: Contour2DFrame): number {
  let min = Infinity;
  for (const level of frame.levels) min = Math.min(min, Math.abs(level.levelValue));
  return min;
}

function formatCompactMetric(value: number): string {
  const abs = Math.abs(value);
  if (abs === 0) return "0";
  if (abs >= 1e4 || abs < 1e-2) return value.toExponential(2);
  return abs >= 100 ? value.toFixed(0) : value.toFixed(2);
}

function polarityLegend(experiment: Nmr2DExperiment): { readonly positive: string; readonly negative: string } {
  return experiment === "HSQC"
    ? { positive: "CH, CH₃", negative: "CH₂" }
    : { positive: "Positive", negative: "Negative" };
}

function sizeCanvas(canvas: HTMLCanvasElement, w: number, h: number): boolean {
  if (canvas.width === w && canvas.height === h) return false;
  canvas.width = w;
  canvas.height = h;
  return true;
}

// ---------------------------------------------------------------------------------------------
// Component
// ---------------------------------------------------------------------------------------------

/** Imperative surface shared between the React toolbar / prop effects and the canvas effect. */
interface CanvasController {
  readonly invalidate: (what: "contours" | "layer0" | "layer1") => void;
  readonly resetDataset: () => void;
  readonly commitView: (view: Spectra2DView) => void;
  readonly resetView: () => void;
  readonly scaleThreshold: (factor: number) => void;
  readonly resetThreshold: () => void;
  readonly remeasure: () => void;
  readonly refreshCursorStyle: () => void;
}

export const Spectra2DCanvas: React.FC<Spectra2DCanvasProps> = (props) => {
  const {
    datasetId,
    experiment,
    frame,
    theme,
    printPreviewLock = false,
    fullBounds,
    baseLevel,
    f2Axis,
    f1Axis,
    f2Projection,
    f1Projection,
    externalF2Track,
    externalF1Track,
    crossPeaks,
    selectedPeakId,
    highlightedPeakIds,
    showPeakMarkers,
    onTogglePeakMarkers,
    onClearAllPeakMarkers,
    requestedView,
    compact = false,
    subtitle,
    contourStyle,
    onPickCrossPeak,
    onDeleteCrossPeak,
  } = props;

  const containerRef = useRef<HTMLDivElement | null>(null);
  const canvasRef = useRef<HTMLCanvasElement | null>(null);
  const badgeBarRef = useRef<HTMLDivElement | null>(null);
  const dockRef = useRef<HTMLDivElement | null>(null);
  const thresholdReadoutRef = useRef<HTMLSpanElement | null>(null);
  const controllerRef = useRef<CanvasController | null>(null);

  const propsRef = useRef(props);
  propsRef.current = props;

  const [mode, setMode] = useState<PointerMode>("navigate");
  const modeRef = useRef<PointerMode>(mode);
  modeRef.current = mode;

  const [localShowPeakMarkers, setLocalShowPeakMarkers] = useState<boolean>(true);
  const effectiveShowPeakMarkers =
    showPeakMarkers !== undefined ? showPeakMarkers : localShowPeakMarkers;
  const showPeakMarkersRef = useRef<boolean>(effectiveShowPeakMarkers);
  showPeakMarkersRef.current = effectiveShowPeakMarkers;

  const [f2Gain, setF2Gain] = useState<number>(1.0);
  const [f1Gain, setF1Gain] = useState<number>(1.0);
  const f2GainRef = useRef<number>(1.0);
  const f1GainRef = useRef<number>(1.0);
  f2GainRef.current = f2Gain;
  f1GainRef.current = f1Gain;

  // View state lives in refs: gestures must not go through React.
  const viewRef = useRef<Spectra2DView | null>(null);
  const fullRef = useRef<Spectra2DView | null>(null);
  const baseLevelRef = useRef<number>(0);
  const multiplierRef = useRef<number>(1);
  const loadedDatasetRef = useRef<string | null>(null);

  useEffect(() => {
    const container = containerRef.current;
    const canvas = canvasRef.current;
    if (!container || !canvas) return;

    const layer0 = document.createElement("canvas");
    const contourBitmap = document.createElement("canvas");
    let contourView: Spectra2DView | null = null;
    let contourSegmentsDrawn = 0;
    let layer0Dirty = true;
    let contoursDirty = true;
    let layer0Rasters = 0;
    let contourRasters = 0;

    let rect = { left: 0, top: 0, width: 0, height: 0 };
    let padTop = PAD_TOP_BARE;
    let padBottom = PAD_BOTTOM_BARE;
    let layout = computeLayout(1, 1, padTop, padBottom);

    let cursor: { x: number; y: number } | null = null;
    let hoveredPeakId: string | null = null;
    let settleTimer: number | null = null;
    let pendingView: "none" | "live" | "settled" = "none";
    let pendingThreshold: "none" | "live" | "settled" = "none";

    let drag: {
      readonly pointerId: number;
      readonly touch: boolean;
      readonly button: number;
      readonly kind: "pan" | "box" | "marker";
      readonly markerId?: string;
      readonly region: Region;
      readonly startX: number;
      readonly startY: number;
      readonly origin: Spectra2DView;
      x: number;
      y: number;
      moved: boolean;
    } | null = null;
    const touches = new Map<number, { x: number; y: number }>();
    const rejectedTouchIds = new Set<number>();
    let activePenId: number | null = null;
    let lastPenActiveMs = 0;
    const PALM_CONTACT_MAX_PX = 36;
    const PALM_REJECT_WINDOW_MS = 350;
    const isLargePalmContact = (ev: PointerEvent): boolean =>
      ev.pointerType === "touch" && (ev.width > PALM_CONTACT_MAX_PX || ev.height > PALM_CONTACT_MAX_PX);
    let pinch: {
      readonly dist: number;
      readonly origin: Spectra2DView;
      readonly anchorF2: number;
      readonly anchorF1: number;
    } | null = null;
    let lastTap: { readonly timeMs: number; readonly x: number; readonly y: number } | null = null;

    const measure = (): void => {
      const r = container.getBoundingClientRect();
      rect = { left: r.left, top: r.top, width: r.width, height: r.height };
      const badge = badgeBarRef.current?.getBoundingClientRect();
      const dock = dockRef.current?.getBoundingClientRect();
      padTop = badge && badge.height > 0 ? Math.ceil(badge.bottom - r.top) + 10 : PAD_TOP_BARE;
      padBottom = dock && dock.height > 0 ? Math.ceil(dock.height) + PAD_BOTTOM_CLEARANCE : PAD_BOTTOM_BARE;
    };

    const cutoff = (): number => baseLevelRef.current * multiplierRef.current * (1 - LEVEL_TOLERANCE);

    const isLevelVisible = (level: Contour2DLevel, floor: number): boolean =>
      level.segmentCount > 0 && Math.abs(level.levelValue) >= floor;

    const visibleSegments = (): number => {
      const floor = cutoff();
      let total = 0;
      for (const level of propsRef.current.frame?.levels ?? []) {
        if (isLevelVisible(level, floor)) total += level.segmentCount;
      }
      return total;
    };

    // -----------------------------------------------------------------------------------------
    // Contour bitmap
    // -----------------------------------------------------------------------------------------
    const rasterizeContours = (view: Spectra2DView, dpr: number): void => {
      sizeCanvas(contourBitmap, Math.max(1, Math.round(layout.w * dpr)), Math.max(1, Math.round(layout.h * dpr)));
      const ctx = contourBitmap.getContext("2d");
      if (!ctx) return;
      contourRasters += 1;
      canvas.dataset.contourRasters = String(contourRasters);
      contourView = view;
      contoursDirty = false;
      contourSegmentsDrawn = 0;

      const p = propsRef.current;
      const isPrint = p.printPreviewLock ?? false;
      const colors = contourPair(p.contourStyle, p.theme === "dark" && !isPrint);
      const w = layout.w;
      const h = layout.h;
      ctx.setTransform(1, 0, 0, 1, 0, 0);
      ctx.clearRect(0, 0, contourBitmap.width, contourBitmap.height);
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      ctx.lineWidth = isPrint ? 0.8 : 1;
      ctx.lineCap = "butt";

      const floor = cutoff();
      const levels = (p.frame?.levels ?? []).filter((level) => isLevelVisible(level, floor));
      let lo = Infinity;
      let hi = 0;
      for (const level of levels) {
        lo = Math.min(lo, Math.abs(level.levelValue));
        hi = Math.max(hi, Math.abs(level.levelValue));
      }
      const logRange = hi > lo && lo > 0 ? Math.log(hi / lo) : 0;
      const sx = w / (view.f2High - view.f2Low);
      const sy = h / (view.f1High - view.f1Low);

      for (const level of levels) {
        const color = level.isPositive ? colors.positive : colors.negative;
        const t = logRange > 0 ? Math.log(Math.abs(level.levelValue) / lo) / logRange : 1;
        const gradient = p.contourStyle?.gradient ?? false;
        ctx.strokeStyle = gradient ? gradientColor(color, t, isPrint ? "light" : p.theme) : color;
        // Outer levels are lighter so the peak centre reads as the strongest ink.
        ctx.globalAlpha = gradient ? 1 : 0.6 + 0.4 * t;
        const seg = level.segments;
        let inPath = 0;
        ctx.beginPath();
        for (let i = 0; i < seg.length; i += 4) {
          const xa = (view.f2High - seg[i]!) * sx;
          const ya = (seg[i + 1]! - view.f1Low) * sy;
          const xb = (view.f2High - seg[i + 2]!) * sx;
          const yb = (seg[i + 3]! - view.f1Low) * sy;
          if (!Number.isFinite(xa) || !Number.isFinite(ya) || !Number.isFinite(xb) || !Number.isFinite(yb)) continue;
          if ((xa < 0 && xb < 0) || (xa > w && xb > w) || (ya < 0 && yb < 0) || (ya > h && yb > h)) continue;
          ctx.moveTo(xa, ya);
          ctx.lineTo(xb, yb);
          contourSegmentsDrawn += 1;
          if (++inPath === STROKE_CHUNK_SEGMENTS) {
            ctx.stroke();
            ctx.beginPath();
            inPath = 0;
          }
        }
        if (inPath > 0) ctx.stroke();
      }
      ctx.globalAlpha = 1;
    };

    // -----------------------------------------------------------------------------------------
    // Layer 0: grid + contours + projections + axes + pins
    // -----------------------------------------------------------------------------------------

    /**
     * Strokes a 1D margin track (internal projection or docked external high-res 1H/13C/DEPT-135),
     * preserving signed negative excursions (e.g. DEPT-135 CH2 peaks) instead of collapsing to |v|.
     */
    const drawTrack = (
      ctx: CanvasRenderingContext2D,
      track: Projection1DTrack | null | undefined,
      axis: "f2" | "f1",
      view: Spectra2DView,
      pal: CanvasPalette,
      ink: string,
      colors: { readonly positive: string; readonly negative: string },
      isExternalDocked: boolean,
    ): void => {
      const isF2 = axis === "f2";
      const n = track ? Math.min(track.ppmPoints.length, track.intensities.length) : 0;
      if (!track || n < 2) {
        ctx.save();
        ctx.fillStyle = pal.axisLabel;
        ctx.font = `500 10px ${MONO}`;
        ctx.textAlign = "center";
        ctx.textBaseline = "middle";
        if (isF2) {
          ctx.translate(layout.left + layout.w / 2, layout.f2TrackTop + F2_TRACK_H / 2);
        } else {
          ctx.translate(layout.f1TrackLeft + F1_TRACK_W / 2, layout.top + layout.h / 2);
          ctx.rotate(-Math.PI / 2);
        }
        ctx.fillText(isF2 ? "No F2 projection" : "No F1 projection", 0, 0);
        ctx.restore();
        return;
      }

      const high = isF2 ? view.f2High : view.f1High;
      const low = isF2 ? view.f2Low : view.f1Low;
      const [start, end] = visibleRange(track.ppmPoints, n, high, low);
      let min = 0;
      let max = 0;
      for (let i = start; i <= end; i++) {
        const v = track.intensities[i]!;
        if (!Number.isFinite(v)) continue;
        if (v < min) min = v;
        if (v > max) max = v;
      }
      const range = max - min;
      if (!(range > 0) || !Number.isFinite(range)) return;

      const isDeptLabel = Boolean(
        track.nucleus?.toUpperCase().includes("DEPT") || track.label?.toUpperCase().includes("DEPT"),
      );
      const hasSignedNegative =
        Boolean(track.isSigned || isDeptLabel) || min < -0.05 * Math.max(1e-9, max);

      // `along` runs down the axis in pixels, `out` runs away from the plot.
      const gain = isF2 ? f2GainRef.current : f1GainRef.current;
      const extent = (isF2 ? F2_TRACK_H : F1_TRACK_W) - 8;
      const zero = 4 + (-min / range) * extent;
      const zeroPx = isF2
        ? layout.f2TrackTop + F2_TRACK_H - zero
        : layout.f1TrackLeft + F1_TRACK_W - zero;

      const traceTrackPath = (targetCtx: CanvasRenderingContext2D): void => {
        let started = false;
        const moveOrLine = (along: number, v: number): void => {
          const out = zero + ((v * gain) / range) * extent;
          const px = isF2 ? along : layout.f1TrackLeft + F1_TRACK_W - out;
          const py = isF2 ? layout.f2TrackTop + F2_TRACK_H - out : along;
          if (!started) {
            targetCtx.moveTo(px, py);
            started = true;
          } else {
            targetCtx.lineTo(px, py);
          }
        };
        targetCtx.beginPath();
        const decimate = end - start > 2.5 * (isF2 ? layout.w : layout.h);
        let column = NaN;
        let colMin = 0;
        let colMax = 0;
        for (let i = start; i <= end; i++) {
          const v = track.intensities[i]!;
          const at = track.ppmPoints[i]!;
          if (!Number.isFinite(v) || !Number.isFinite(at)) {
            started = false;
            continue;
          }
          const along = isF2 ? xOf(at, view, layout) : yOf(at, view, layout);
          if (!decimate) {
            moveOrLine(along, v);
            continue;
          }
          const col = Math.floor(along);
          if (col !== column) {
            if (!Number.isNaN(column)) {
              moveOrLine(column + 0.5, colMin);
              moveOrLine(column + 0.5, colMax);
            }
            column = col;
            colMin = v;
            colMax = v;
          } else if (v < colMin) colMin = v;
          else if (v > colMax) colMax = v;
        }
        if (decimate && !Number.isNaN(column)) {
          moveOrLine(column + 0.5, colMin);
          moveOrLine(column + 0.5, colMax);
        }
      };

      ctx.save();
      ctx.beginPath();
      if (isF2) ctx.rect(layout.left, layout.f2TrackTop, layout.w, F2_TRACK_H);
      else ctx.rect(layout.f1TrackLeft, layout.top, F1_TRACK_W, layout.h);
      ctx.clip();

      // Subtle zero-baseline guide for signed traces (e.g. DEPT-135 CH/CH3 positive vs CH2 negative)
      if (hasSignedNegative) {
        ctx.save();
        ctx.strokeStyle = pal.axis;
        ctx.globalAlpha = 0.4;
        ctx.setLineDash([2, 3]);
        ctx.lineWidth = 0.85;
        ctx.beginPath();
        if (isF2) {
          ctx.moveTo(layout.left, zeroPx);
          ctx.lineTo(layout.right, zeroPx);
        } else {
          ctx.moveTo(zeroPx, layout.top);
          ctx.lineTo(zeroPx, layout.bottom);
        }
        ctx.stroke();
        ctx.restore();

        // Stroke positive side (above/left of zero) and negative side (below/right of zero) in distinct polarity colors
        ctx.save();
        ctx.beginPath();
        if (isF2) {
          ctx.rect(layout.left, layout.f2TrackTop, layout.w, Math.max(0, zeroPx - layout.f2TrackTop + 0.5));
        } else {
          ctx.rect(layout.f1TrackLeft, layout.top, Math.max(0, zeroPx - layout.f1TrackLeft + 0.5), layout.h);
        }
        ctx.clip();
        ctx.strokeStyle = isExternalDocked ? colors.positive : ink;
        ctx.lineWidth = isExternalDocked ? 1.15 : 1;
        ctx.lineJoin = "bevel";
        traceTrackPath(ctx);
        ctx.stroke();
        ctx.restore();

        ctx.save();
        ctx.beginPath();
        if (isF2) {
          ctx.rect(layout.left, zeroPx - 0.5, layout.w, Math.max(0, layout.f2TrackTop + F2_TRACK_H - zeroPx + 0.5));
        } else {
          ctx.rect(zeroPx - 0.5, layout.top, Math.max(0, layout.f1TrackLeft + F1_TRACK_W - zeroPx + 0.5), layout.h);
        }
        ctx.clip();
        ctx.strokeStyle = colors.negative;
        ctx.lineWidth = isExternalDocked ? 1.15 : 1;
        ctx.lineJoin = "bevel";
        traceTrackPath(ctx);
        ctx.stroke();
        ctx.restore();
      } else {
        ctx.strokeStyle = ink;
        ctx.lineWidth = isExternalDocked ? 1.15 : 1;
        ctx.lineJoin = "bevel";
        traceTrackPath(ctx);
        ctx.stroke();
      }

      const rawLabel = track.label ?? (isExternalDocked ? `${track.nucleus ?? (isF2 ? "1H" : "13C")} 1D` : undefined);
      const displayLabel = rawLabel
        ? isExternalDocked || track.isExternal
          ? `EXT · ${rawLabel}`
          : rawLabel
        : undefined;
      if (displayLabel) {
        ctx.fillStyle = isExternalDocked || track.isExternal ? colors.positive : pal.axisLabel;
        ctx.font = `600 9.5px ${MONO}`;
        ctx.textAlign = "left";
        ctx.textBaseline = "top";
        if (isF2) {
          ctx.fillText(displayLabel, layout.left + 4, layout.f2TrackTop + 2);
        } else {
          ctx.save();
          ctx.translate(layout.f1TrackLeft + 2, layout.bottom - 4);
          ctx.rotate(-Math.PI / 2);
          ctx.fillText(displayLabel, 0, 0);
          ctx.restore();
        }
      }
      if (Math.abs(gain - 1.0) >= 0.01) {
        const badgeText = `${isF2 ? "F2" : "F1"} ×${formatProjectionGain(gain)}`;
        ctx.font = `600 9px ${MONO}`;
        const bw = Math.ceil(ctx.measureText(badgeText).width) + 8;
        const bh = 14;
        const bx = isF2 ? layout.right - bw - 3 : layout.f1TrackLeft + 2;
        const by = isF2 ? layout.f2TrackTop + 2 : layout.top + 3;
        ctx.fillStyle = pal.pillBg;
        ctx.fillRect(bx, by, bw, bh);
        ctx.fillStyle = pal.pillText;
        ctx.textAlign = "left";
        ctx.textBaseline = "middle";
        ctx.fillText(badgeText, bx + 4, by + bh / 2 + 0.5);
      }
      ctx.restore();
    };

    /** Place of a marker on the canvas; the one being dragged follows the pointer. */
    const markerXY = (peak: CrossPeak2DItem, view: Spectra2DView): { readonly x: number; readonly y: number } =>
      drag?.kind === "marker" && drag.moved && drag.markerId === peak.id
        ? { x: drag.x, y: drag.y }
        : { x: xOf(peak.f2Ppm, view, layout), y: yOf(peak.f1Ppm, view, layout) };

    const drawPins = (
      ctx: CanvasRenderingContext2D,
      view: Spectra2DView,
      ink: string,
      colors: { readonly positive: string; readonly negative: string },
      paper: string,
    ): void => {
      const placed: Array<{ x: number; y: number; w: number }> = [];
      let labels = 0;
      ctx.font = `600 9.5px ${MONO}`;
      ctx.textAlign = "left";
      ctx.textBaseline = "middle";
      for (const peak of propsRef.current.crossPeaks ?? []) {
        const { x, y } = markerXY(peak, view);
        if (!(x >= layout.left && x <= layout.right && y >= layout.top && y <= layout.bottom)) continue;
        ctx.beginPath();
        ctx.arc(x, y, 3.4, 0, Math.PI * 2);
        ctx.fillStyle = peak.assigned ? (peak.isPositive === false ? colors.negative : colors.positive) : paper;
        ctx.fill();
        ctx.strokeStyle = ink;
        ctx.lineWidth = 1.2;
        ctx.stroke();

        if (!peak.label || labels >= MAX_PIN_LABELS) continue;
        const w = ctx.measureText(peak.label).width;
        const lx = x + 7 + w > layout.right ? x - 7 - w : x + 7;
        const ly = Math.max(layout.top + 6, y - 7);
        if (placed.some((b) => Math.abs(b.y - ly) < 11 && lx < b.x + b.w + 3 && b.x < lx + w + 3)) continue;
        placed.push({ x: lx, y: ly, w });
        labels += 1;
        ctx.lineWidth = 3;
        ctx.strokeStyle = paper;
        ctx.strokeText(peak.label, lx, ly);
        ctx.fillStyle = ink;
        ctx.fillText(peak.label, lx, ly);
      }
    };

    const rasterizeLayer0 = (view: Spectra2DView | null, cssW: number, cssH: number, dpr: number): void => {
      const ctx = layer0.getContext("2d");
      if (!ctx) return;
      layer0Rasters += 1;
      canvas.dataset.layer0Rasters = String(layer0Rasters);
      layer0Dirty = false;

      const p = propsRef.current;
      const isPrint = p.printPreviewLock ?? false;
      const pal = canvasPalette(isPrint ? "light" : p.theme);
      const paper = isPrint ? "#FFFFFF" : pal.paper;
      const ink = isPrint ? "#000000" : pal.ink;
      const axisInk = isPrint ? "#000000" : pal.axis;
      const labelInk = isPrint ? "#000000" : pal.axisLabel;
      const colors = contourPair(p.contourStyle, p.theme === "dark" && !isPrint);

      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      ctx.fillStyle = paper;
      ctx.fillRect(0, 0, cssW, cssH);

      const message = (text: string): void => {
        ctx.fillStyle = labelInk;
        ctx.font = `500 11.5px ${MONO}`;
        ctx.textAlign = "center";
        ctx.textBaseline = "middle";
        ctx.fillText(text, layout.left + layout.w / 2, layout.top + layout.h / 2);
      };

      if (!view) {
        message("No 2D spectrum loaded");
        return;
      }

      const f2 = resolveAxis("f2", p.experiment, p.f2Axis);
      const f1 = resolveAxis("f1", p.experiment, p.f1Axis);
      const f2Step = niceStep(view.f2High - view.f2Low, layout.w / 80);
      const f1Step = niceStep(view.f1High - view.f1Low, layout.h / 56);

      if (!isPrint) {
        ctx.strokeStyle = pal.grid;
        ctx.lineWidth = 1;
        ctx.beginPath();
        forEachTick(view.f2High, view.f2Low, f2Step, (value) => {
          const x = Math.round(xOf(value, view, layout)) + 0.5;
          ctx.moveTo(x, layout.top);
          ctx.lineTo(x, layout.bottom);
        });
        forEachTick(view.f1High, view.f1Low, f1Step, (value) => {
          const y = Math.round(yOf(value, view, layout)) + 0.5;
          ctx.moveTo(layout.left, y);
          ctx.lineTo(layout.right, y);
        });
        ctx.stroke();
      }

      ctx.save();
      ctx.beginPath();
      ctx.rect(layout.left, layout.top, layout.w, layout.h);
      ctx.clip();
      if (HOMONUCLEAR.has(p.experiment)) {
        const hi = Math.max(view.f2High, view.f1High);
        const lo = Math.min(view.f2Low, view.f1Low);
        ctx.strokeStyle = axisInk;
        ctx.globalAlpha = 0.45;
        ctx.setLineDash([4, 4]);
        ctx.lineWidth = 1;
        ctx.beginPath();
        ctx.moveTo(xOf(hi, view, layout), yOf(hi, view, layout));
        ctx.lineTo(xOf(lo, view, layout), yOf(lo, view, layout));
        ctx.stroke();
        ctx.setLineDash([]);
        ctx.globalAlpha = 1;
      }
      if (contourView) {
        // Places the bitmap where its own axis window falls in the current view (identity at rest).
        const x = xOf(contourView.f2High, view, layout);
        const y = yOf(contourView.f1Low, view, layout);
        ctx.drawImage(
          contourBitmap,
          x,
          y,
          xOf(contourView.f2Low, view, layout) - x,
          yOf(contourView.f1High, view, layout) - y,
        );
      }
      ctx.restore();

      const hasExternalF2 = Boolean(
        p.externalF2Track &&
          Math.min(p.externalF2Track.ppmPoints.length, p.externalF2Track.intensities.length) >= 2,
      );
      const hasExternalF1 = Boolean(
        p.externalF1Track &&
          Math.min(p.externalF1Track.ppmPoints.length, p.externalF1Track.intensities.length) >= 2,
      );
      drawTrack(
        ctx,
        hasExternalF2 ? p.externalF2Track : p.f2Projection,
        "f2",
        view,
        pal,
        ink,
        colors,
        hasExternalF2,
      );
      drawTrack(
        ctx,
        hasExternalF1 ? p.externalF1Track : p.f1Projection,
        "f1",
        view,
        pal,
        ink,
        colors,
        hasExternalF1,
      );

      ctx.strokeStyle = axisInk;
      ctx.lineWidth = 1;
      ctx.strokeRect(layout.left - 0.5, layout.top - 0.5, layout.w + 1, layout.h + 1);
      ctx.fillStyle = labelInk;
      ctx.font = `500 10.5px ${MONO}`;
      ctx.beginPath();
      ctx.textAlign = "center";
      ctx.textBaseline = "top";
      forEachTick(view.f2High, view.f2Low, f2Step, (value, text) => {
        const x = xOf(value, view, layout);
        ctx.moveTo(x, layout.bottom);
        ctx.lineTo(x, layout.bottom + 5);
        ctx.fillText(text, x, layout.bottom + 8);
      });
      ctx.textAlign = "left";
      ctx.textBaseline = "middle";
      forEachTick(view.f1High, view.f1Low, f1Step, (value, text) => {
        const y = yOf(value, view, layout);
        ctx.moveTo(layout.right, y);
        ctx.lineTo(layout.right + 5, y);
        ctx.fillText(text, layout.right + 8, y);
      });
      ctx.stroke();

      ctx.textAlign = "right";
      ctx.textBaseline = "top";
      ctx.fillText(f2.title, layout.right, layout.bottom + 23);
      ctx.save();
      ctx.translate(cssW - 4, layout.top + layout.h / 2);
      ctx.rotate(-Math.PI / 2);
      ctx.textAlign = "center";
      ctx.textBaseline = "bottom";
      ctx.fillText(f1.title, 0, 0);
      ctx.restore();

      if (!p.frame) message("Loading contours");
      else if (contourSegmentsDrawn === 0) message("No contours above the threshold");
      if (showPeakMarkersRef.current) {
        drawPins(ctx, view, ink, colors, paper);
      }
    };

    // -----------------------------------------------------------------------------------------
    // Layer 1: rings + box zoom + crosshair + readout
    // -----------------------------------------------------------------------------------------
    const drawPill = (
      ctx: CanvasRenderingContext2D,
      pal: CanvasPalette,
      text: string,
      place: (w: number, h: number) => { x: number; y: number },
      minX: number,
      maxX: number,
    ): void => {
      ctx.font = `600 10.5px ${MONO}`;
      const w = Math.ceil(ctx.measureText(text).width) + 12;
      const h = 17;
      const at = place(w, h);
      const x = Math.max(minX, Math.min(at.x, maxX - w));
      ctx.fillStyle = pal.pillBg;
      ctx.fillRect(x, at.y, w, h);
      ctx.fillStyle = pal.pillText;
      ctx.textAlign = "left";
      ctx.textBaseline = "middle";
      ctx.fillText(text, x + 6, at.y + h / 2 + 0.5);
    };

    const drawInteraction = (ctx: CanvasRenderingContext2D, view: Spectra2DView, cssW: number): void => {
      const p = propsRef.current;
      const pal = canvasPalette(p.theme);
      const f2 = resolveAxis("f2", p.experiment, p.f2Axis);
      const f1 = resolveAxis("f1", p.experiment, p.f1Axis);
      const withUnit = (text: string, unit: string): string => (unit ? `${text} ${unit}` : text);

      let hovered: CrossPeak2DItem | null = null;
      if (showPeakMarkersRef.current) {
        for (const peak of p.crossPeaks ?? []) {
          const isHovered = peak.id === hoveredPeakId;
          const isSelected = peak.id === p.selectedPeakId;
          if (isHovered) hovered = peak;
          if (!isHovered && !isSelected && !p.highlightedPeakIds?.has(peak.id)) continue;
          const { x, y } = markerXY(peak, view);
          if (regionAt(x, y, layout) !== "plot") continue;
          ctx.beginPath();
          ctx.arc(x, y, isSelected ? 8 : 7, 0, Math.PI * 2);
          ctx.fillStyle = pal.selectionSoft;
          ctx.fill();
          ctx.strokeStyle = pal.selection;
          ctx.lineWidth = isSelected ? 2.25 : 1.5;
          ctx.stroke();
        }
      }

      if (drag?.kind === "box" && drag.moved) {
        const box = boxRect(drag);
        ctx.fillStyle = pal.selectionFaint;
        ctx.fillRect(box.x0, box.y0, box.x1 - box.x0, box.y1 - box.y0);
        ctx.strokeStyle = pal.selection;
        ctx.lineWidth = 1.25;
        ctx.strokeRect(box.x0, box.y0, box.x1 - box.x0, box.y1 - box.y0);
      }

      const region = cursor ? regionAt(cursor.x, cursor.y, layout) : null;
      if (!cursor || !region) return;
      const showF2 = region !== "f1";
      const showF1 = region !== "f2";
      const x = cursor.x;
      const y = cursor.y;
      ctx.strokeStyle = modeRef.current === "pick" ? pal.accent : pal.axis;
      ctx.lineWidth = 1;
      ctx.setLineDash([3, 3]);
      ctx.beginPath();
      if (showF2) {
        ctx.moveTo(x, layout.f2TrackTop);
        ctx.lineTo(x, layout.bottom);
      }
      if (showF1) {
        ctx.moveTo(layout.f1TrackLeft, y);
        ctx.lineTo(layout.right, y);
      }
      ctx.stroke();
      ctx.setLineDash([]);

      const f2Text = f2At(x, view, layout).toFixed(f2.decimals);
      const f1Text = f1At(y, view, layout).toFixed(f1.decimals);
      const minX = layout.left;
      if (showF2) {
        drawPill(ctx, pal, f2Text, (w) => ({ x: x - w / 2, y: layout.bottom + 5 }), minX, layout.right);
      }
      if (showF1) {
        drawPill(ctx, pal, f1Text, (_w, h) => ({ x: layout.right + 3, y: y - h / 2 }), minX, cssW);
      }
      if (region !== "plot") return;

      const sharedUnit = f2.unit === f1.unit;
      const above = y - 26 >= layout.top;
      let pillText: string;
      if (hovered) {
        const peakF2 = hovered.f2Ppm.toFixed(f2.decimals);
        const peakF1 = hovered.f1Ppm.toFixed(f1.decimals);
        const peakF2Part = withUnit(`${f2.symbol} ${peakF2}`, sharedUnit ? "" : f2.unit);
        const peakCoords = `${peakF2Part} · ${withUnit(`${f1.symbol} ${peakF1}`, f1.unit)}`;
        const details: string[] = [hovered.label ?? hovered.id, peakCoords];
        if (hovered.isPositive === false) {
          details.push(p.experiment === "HSQC" ? "CH₂ (-)" : "(-)");
        }
        if (hovered.intensity !== undefined && Number.isFinite(hovered.intensity)) {
          details.push(`I ${formatCompactMetric(hovered.intensity)}`);
        } else if (hovered.volume !== undefined && Number.isFinite(hovered.volume)) {
          details.push(`V ${formatCompactMetric(hovered.volume)}`);
        }
        if (hovered.assigned) details.push("✓");
        pillText = details.join(" · ");
      } else {
        const f2Part = withUnit(`${f2.symbol} ${f2Text}`, sharedUnit ? "" : f2.unit);
        pillText = `${f2Part} · ${withUnit(`${f1.symbol} ${f1Text}`, f1.unit)}`;
      }
      drawPill(
        ctx,
        pal,
        pillText,
        (_w, h) => ({ x: x + 10, y: above ? y - h - 8 : y + 10 }),
        minX + 2,
        layout.right - 2,
      );
    };

    const drawFrame = (): void => {
      const cssW = rect.width;
      const cssH = rect.height;
      if (cssW < 1 || cssH < 1) return;
      const dpr = Math.min(3, window.devicePixelRatio || 1);
      const pxW = Math.max(1, Math.round(cssW * dpr));
      const pxH = Math.max(1, Math.round(cssH * dpr));
      const nextLayout = computeLayout(cssW, cssH, padTop, padBottom);
      const resized = sizeCanvas(canvas, pxW, pxH);
      if (sizeCanvas(layer0, pxW, pxH) || resized || nextLayout.w !== layout.w || nextLayout.h !== layout.h) {
        contoursDirty = true;
        layer0Dirty = true;
      }
      if (nextLayout.top !== layout.top) layer0Dirty = true;
      layout = nextLayout;
      canvas.dataset.plotRect = `${layout.left},${layout.top},${layout.w},${layout.h}`;

      const view = viewRef.current;
      if (view) {
        const stale = !sameView(contourView, view);
        // While a gesture runs, heavy frames keep the stretched bitmap until `settle`.
        if (contoursDirty || (stale && (settleTimer === null || visibleSegments() <= LIVE_STROKE_SEGMENTS))) {
          rasterizeContours(view, dpr);
          layer0Dirty = true;
        }
      } else {
        contourView = null;
      }
      if (layer0Dirty) rasterizeLayer0(view, cssW, cssH, dpr);

      const ctx = canvas.getContext("2d");
      if (!ctx) return;
      ctx.setTransform(1, 0, 0, 1, 0, 0);
      ctx.drawImage(layer0, 0, 0);
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      if (view && !propsRef.current.printPreviewLock) drawInteraction(ctx, view, cssW);

      const readout = thresholdReadoutRef.current;
      const readoutText = `×${multiplierRef.current.toFixed(2)}`;
      if (readout && readout.textContent !== readoutText) readout.textContent = readoutText;

      // Coalesced host notifications: at most one of each per rendered frame.
      if (view && pendingView !== "none") {
        const settled = pendingView === "settled";
        pendingView = "none";
        propsRef.current.onViewChange?.(view, settled);
      }
      if (pendingThreshold !== "none") {
        const settled = pendingThreshold === "settled";
        pendingThreshold = "none";
        const m = multiplierRef.current;
        propsRef.current.onThresholdChange?.(baseLevelRef.current * m, m, settled);
      }
    };

    const scheduler = new DemandScheduler(drawFrame, (t) => {
      if (!propsRef.current.compact) setEphemeralTelemetry(t);
      propsRef.current.onTelemetry?.(t);
    });

    // -----------------------------------------------------------------------------------------
    // View and threshold changes
    // -----------------------------------------------------------------------------------------
    let viewTouched = false;
    let thresholdTouched = false;

    const settle = (): void => {
      settleTimer = null;
      if (viewTouched) pendingView = "settled";
      if (thresholdTouched) pendingThreshold = "settled";
      viewTouched = false;
      thresholdTouched = false;
      scheduler.markDirty();
    };

    const startSettleTimer = (): void => {
      if (settleTimer !== null) window.clearTimeout(settleTimer);
      settleTimer = window.setTimeout(settle, SETTLE_MS);
    };

    /** One step of a continuous gesture. */
    const moveView = (next: Spectra2DView): void => {
      const full = fullRef.current;
      if (!full) return;
      const clamped = clampView(next, full);
      if (sameView(clamped, viewRef.current)) return;
      viewRef.current = clamped;
      layer0Dirty = true;
      viewTouched = true;
      pendingView = "live";
      startSettleTimer();
      scheduler.markDirty();
    };

    /** A discrete jump: drawn at full quality right away. */
    const commitView = (next: Spectra2DView): void => {
      const full = fullRef.current;
      const normalized = normalizeBounds(next);
      if (!full || !normalized) return;
      if (settleTimer !== null) window.clearTimeout(settleTimer);
      settleTimer = null;
      if (thresholdTouched) pendingThreshold = "settled";
      viewTouched = false;
      thresholdTouched = false;
      viewRef.current = clampView(normalized, full);
      layer0Dirty = true;
      pendingView = "settled";
      scheduler.markDirty();
    };

    const resetView = (): void => {
      if (fullRef.current) commitView(fullRef.current);
    };

    const setThreshold = (next: number): void => {
      const frameNow = propsRef.current.frame;
      if (!frameNow || baseLevelRef.current <= 0) return;
      const hostExtracts = propsRef.current.onThresholdChange !== undefined;
      let top = THRESHOLD_MAX;
      if (!hostExtracts) {
        top = 1;
        for (const level of frameNow.levels) top = Math.max(top, Math.abs(level.levelValue) / baseLevelRef.current);
      }
      const clamped = Math.max(hostExtracts ? THRESHOLD_MIN : 1, Math.min(top, next));
      if (clamped === multiplierRef.current) return;
      const before = visibleSegments();
      multiplierRef.current = clamped;
      if (visibleSegments() !== before) contoursDirty = true;
      thresholdTouched = true;
      pendingThreshold = "live";
      startSettleTimer();
      scheduler.markDirty();
    };

    const zoomAt = (factor: number, x: number, y: number): void => {
      const view = viewRef.current;
      const full = fullRef.current;
      if (!view || !full) return;
      const region = regionAt(x, y, layout);
      const cx = Math.max(layout.left, Math.min(layout.right, x));
      const cy = Math.max(layout.top, Math.min(layout.bottom, y));
      const scaleAxis = (
        high: number,
        low: number,
        fullHigh: number,
        fullLow: number,
        anchor: number,
      ): [number, number] => {
        const fullSpan = fullHigh - fullLow;
        const span = Math.max(fullSpan * MIN_SPAN_FRACTION, Math.min(fullSpan, (high - low) / factor));
        const k = span / (high - low);
        return [anchor + (high - anchor) * k, anchor - (anchor - low) * k];
      };
      const [f2High, f2Low] =
        region === "f1"
          ? [view.f2High, view.f2Low]
          : scaleAxis(view.f2High, view.f2Low, full.f2High, full.f2Low, f2At(cx, view, layout));
      const [f1High, f1Low] =
        region === "f2"
          ? [view.f1High, view.f1Low]
          : scaleAxis(view.f1High, view.f1Low, full.f1High, full.f1Low, f1At(cy, view, layout));
      moveView({ f2High, f2Low, f1High, f1Low });
    };

    // -----------------------------------------------------------------------------------------
    // Pointer and wheel input
    // -----------------------------------------------------------------------------------------
    const boxRect = (d: NonNullable<typeof drag>): { x0: number; y0: number; x1: number; y1: number } => {
      const cx = Math.max(layout.left, Math.min(layout.right, d.x));
      const cy = Math.max(layout.top, Math.min(layout.bottom, d.y));
      const w = Math.abs(cx - d.startX);
      const h = Math.abs(cy - d.startY);
      // A drag along a track, or a flat drag in the plot, zooms one axis only.
      const f2Only = d.region === "f2" || (d.region === "plot" && h < BOX_MIN_PX);
      const f1Only = d.region === "f1" || (d.region === "plot" && w < BOX_MIN_PX);
      return {
        x0: f1Only ? layout.left : Math.min(cx, d.startX),
        x1: f1Only ? layout.right : Math.max(cx, d.startX),
        y0: f2Only ? layout.top : Math.min(cy, d.startY),
        y1: f2Only ? layout.bottom : Math.max(cy, d.startY),
      };
    };

    const findPeakAt = (x: number, y: number, radius: number): CrossPeak2DItem | null => {
      if (!showPeakMarkersRef.current) return null;
      const view = viewRef.current;
      if (!view || regionAt(x, y, layout) !== "plot") return null;
      let best: CrossPeak2DItem | null = null;
      let bestDist = radius;
      for (const peak of propsRef.current.crossPeaks ?? []) {
        const px = xOf(peak.f2Ppm, view, layout);
        const py = yOf(peak.f1Ppm, view, layout);
        if (regionAt(px, py, layout) !== "plot") continue;
        const dist = Math.hypot(px - x, py - y);
        if (dist <= bestDist) {
          best = peak;
          bestDist = dist;
        }
      }
      return best;
    };

    const refreshCursorStyle = (): void => {
      canvas.style.cursor =
        (drag?.kind === "pan" || drag?.kind === "marker") && drag.moved
          ? "grabbing"
          : hoveredPeakId !== null
            ? "pointer"
            : modeRef.current === "navigate"
              ? "default"
              : "crosshair";
    };

    const setHovered = (id: string | null): void => {
      if (hoveredPeakId === id) return;
      hoveredPeakId = id;
      refreshCursorStyle();
      propsRef.current.onHoverCrossPeak?.(id);
    };

    const publishCursor = (): void => {
      const view = viewRef.current;
      const region = cursor && view ? regionAt(cursor.x, cursor.y, layout) : null;
      const at =
        cursor && view && region === "plot"
          ? { f2Ppm: f2At(cursor.x, view, layout), f1Ppm: f1At(cursor.y, view, layout) }
          : null;
      if (!propsRef.current.compact) setEphemeralCursorPpm(at ? at.f2Ppm : null);
      propsRef.current.onCursorPpm?.(at);
    };

    const beginPinch = (): void => {
      const view = viewRef.current;
      const [a, b] = [...touches.values()];
      if (!view || !a || !b) {
        pinch = null;
        return;
      }
      pinch = {
        dist: Math.max(12, Math.hypot(b.x - a.x, b.y - a.y)),
        origin: view,
        anchorF2: f2At((a.x + b.x) / 2, view, layout),
        anchorF1: f1At((a.y + b.y) / 2, view, layout),
      };
    };

    const movePinch = (): void => {
      const full = fullRef.current;
      const [a, b] = [...touches.values()];
      if (!pinch || !full || !a || !b) return;
      const ratio = Math.max(12, Math.hypot(b.x - a.x, b.y - a.y)) / pinch.dist;
      const spanFor = (origin: number, fullSpan: number): number =>
        Math.max(fullSpan * MIN_SPAN_FRACTION, Math.min(fullSpan, origin / ratio));
      const f2Span = spanFor(pinch.origin.f2High - pinch.origin.f2Low, full.f2High - full.f2Low);
      const f1Span = spanFor(pinch.origin.f1High - pinch.origin.f1Low, full.f1High - full.f1Low);
      // Keeps the anchor under the moving midpoint of the two fingers.
      const f2High = pinch.anchorF2 + (((a.x + b.x) / 2 - layout.left) / layout.w) * f2Span;
      const f1Low = pinch.anchorF1 - (((a.y + b.y) / 2 - layout.top) / layout.h) * f1Span;
      moveView({ f2High, f2Low: f2High - f2Span, f1High: f1Low + f1Span, f1Low });
    };

    const onPointerDown = (e: PointerEvent): void => {
      const r = container.getBoundingClientRect();
      rect = { left: r.left, top: r.top, width: r.width, height: r.height };
      const x = e.clientX - rect.left;
      const y = e.clientY - rect.top;
      const view = viewRef.current;
      const isTouch = e.pointerType === "touch";
      if (e.pointerType === "pen") {
        activePenId = e.pointerId;
        lastPenActiveMs = performance.now();
        for (const tid of touches.keys()) rejectedTouchIds.add(tid);
        touches.clear();
        pinch = null;
        if (drag?.touch) {
          drag = null;
          refreshCursorStyle();
        }
      }
      if (isTouch) {
        if (
          activePenId !== null ||
          isLargePalmContact(e) ||
          (touches.size === 0 && performance.now() - lastPenActiveMs < PALM_REJECT_WINDOW_MS)
        ) {
          rejectedTouchIds.add(e.pointerId);
          return;
        }
        touches.set(e.pointerId, { x, y });
        if (touches.size >= 2) {
          canvas.setPointerCapture(e.pointerId);
          drag = null;
          lastTap = null;
          cursor = null;
          beginPinch();
          scheduler.markDirty();
          return;
        }
      }
      const region = regionAt(x, y, layout);
      if (!view || !region || drag || (e.button !== 0 && e.button !== 1)) return;
      canvas.setPointerCapture(e.pointerId);
      const box = e.button === 0 && (modeRef.current === "zoom" || (modeRef.current === "navigate" && e.shiftKey));
      const marker =
        e.button === 0 && !box && propsRef.current.onMoveCrossPeak
          ? findPeakAt(x, y, isTouch ? PIN_HIT_TOUCH_PX : PIN_HIT_MOUSE_PX)
          : null;
      cursor = { x, y };
      drag = {
        pointerId: e.pointerId,
        touch: isTouch || e.pointerType === "pen",
        button: e.button,
        kind: box ? "box" : marker ? "marker" : "pan",
        markerId: marker?.id,
        region,
        startX: x,
        startY: y,
        origin: view,
        x,
        y,
        moved: false,
      };
      scheduler.markDirty();
    };

    const onPointerMove = (e: PointerEvent): void => {
      if (e.pointerType === "pen") {
        lastPenActiveMs = performance.now();
      }
      if (e.pointerType === "touch") {
        if (rejectedTouchIds.has(e.pointerId)) return;
        if (isLargePalmContact(e)) {
          rejectedTouchIds.add(e.pointerId);
          touches.delete(e.pointerId);
          if (drag?.pointerId === e.pointerId) {
            drag = null;
            refreshCursorStyle();
          }
          if (touches.size < 2) pinch = null;
          else beginPinch();
          if (touches.size === 0) {
            cursor = null;
            publishCursor();
            scheduler.markDirty();
          }
          return;
        }
      }
      const x = e.clientX - rect.left;
      const y = e.clientY - rect.top;
      if (touches.has(e.pointerId)) touches.set(e.pointerId, { x, y });
      if (pinch) {
        movePinch();
        return;
      }
      cursor = { x, y };

      if (drag && drag.pointerId === e.pointerId) {
        drag.x = x;
        drag.y = y;
        const slop = drag.touch ? DRAG_SLOP_TOUCH_PX : DRAG_SLOP_MOUSE_PX;
        if (!drag.moved && Math.hypot(x - drag.startX, y - drag.startY) > slop) {
          drag.moved = true;
          setHovered(null);
          refreshCursorStyle();
        }
        if (drag.moved && drag.kind === "marker") layer0Dirty = true;
        if (drag.moved && drag.kind === "pan") {
          const o = drag.origin;
          const dF2 = drag.region === "f1" ? 0 : ((x - drag.startX) / layout.w) * (o.f2High - o.f2Low);
          const dF1 = drag.region === "f2" ? 0 : ((y - drag.startY) / layout.h) * (o.f1High - o.f1Low);
          moveView({
            f2High: o.f2High + dF2,
            f2Low: o.f2Low + dF2,
            f1High: o.f1High - dF1,
            f1Low: o.f1Low - dF1,
          });
        }
      } else {
        setHovered(findPeakAt(x, y, e.pointerType === "mouse" ? PIN_HIT_MOUSE_PX : PIN_HIT_TOUCH_PX)?.id ?? null);
      }
      publishCursor();
      scheduler.markDirty();
    };

    const finishPointer = (e: PointerEvent, cancelled: boolean): void => {
      if (canvas.hasPointerCapture(e.pointerId)) canvas.releasePointerCapture(e.pointerId);
      if (e.pointerType === "pen" && activePenId === e.pointerId) {
        activePenId = null;
        lastPenActiveMs = performance.now();
      }
      if (e.pointerType === "touch" && rejectedTouchIds.delete(e.pointerId)) {
        return;
      }
      if (touches.delete(e.pointerId) && pinch) {
        // The remaining finger does not start a pan: it would jump by the pinch offset.
        if (touches.size < 2) pinch = null;
        else beginPinch();
        if (touches.size === 0) {
          cursor = null;
          publishCursor();
          scheduler.markDirty();
        }
        return;
      }
      if (!drag || drag.pointerId !== e.pointerId) {
        if (e.pointerType === "touch" && touches.size === 0) {
          cursor = null;
          publishCursor();
          scheduler.markDirty();
        }
        return;
      }
      const d = drag;
      drag = null;
      refreshCursorStyle();
      if (d.touch) cursor = null;
      scheduler.markDirty();
      const view = viewRef.current;
      if (d.kind === "marker") layer0Dirty = true;
      if (cancelled || !view) return;
      // Shift puts the marker exactly where the pointer is.
      const reach = (px: number): CrossPeakReach | null =>
        e.shiftKey
          ? null
          : { f2: (px / layout.w) * (view.f2High - view.f2Low), f1: (px / layout.h) * (view.f1High - view.f1Low) };

      if (d.moved) {
        lastTap = null;
        if (d.kind === "marker" && d.markerId) {
          const x = Math.max(layout.left, Math.min(layout.right, d.x));
          const y = Math.max(layout.top, Math.min(layout.bottom, d.y));
          propsRef.current.onMoveCrossPeak?.(d.markerId, f2At(x, view, layout), f1At(y, view, layout), reach(8));
          return;
        }
        if (d.kind !== "box") return;
        const box = boxRect(d);
        // A box that never grew past the minimum in either direction is a slipped click.
        if (Math.max(Math.abs(d.x - d.startX), Math.abs(d.y - d.startY)) < BOX_MIN_PX) return;
        setMode("navigate");
        commitView({
          f2High: f2At(box.x0, view, layout),
          f2Low: f2At(box.x1, view, layout),
          f1High: f1At(box.y1, view, layout),
          f1Low: f1At(box.y0, view, layout),
        });
        return;
      }
      if (d.button !== 0) return;

      const peak = findPeakAt(d.startX, d.startY, d.touch ? PIN_HIT_TOUCH_PX : PIN_HIT_MOUSE_PX);
      if (peak) {
        lastTap = null;
        propsRef.current.onSelectCrossPeak?.(peak.id);
        return;
      }
      if (modeRef.current === "pick") {
        if (d.region === "plot") {
          propsRef.current.onPickCrossPeak?.(f2At(d.startX, view, layout), f1At(d.startY, view, layout), reach(14));
        }
        return;
      }
      propsRef.current.onSelectCrossPeak?.(null);

      // Mouse double-clicks arrive as `dblclick`; WebKit does not send that for touch or pen here.
      if (!d.touch) return;
      const now = performance.now();
      if (
        lastTap &&
        now - lastTap.timeMs <= DOUBLE_TAP_MS &&
        Math.hypot(d.startX - lastTap.x, d.startY - lastTap.y) <= DOUBLE_TAP_SLOP_PX
      ) {
        lastTap = null;
        resetView();
      } else {
        lastTap = { timeMs: now, x: d.startX, y: d.startY };
      }
    };

    const onPointerUp = (e: PointerEvent): void => finishPointer(e, false);
    const onPointerCancel = (e: PointerEvent): void => finishPointer(e, true);

    const onPointerLeave = (): void => {
      if (drag) return;
      cursor = null;
      setHovered(null);
      publishCursor();
      scheduler.markDirty();
    };

    const onDoubleClick = (e: MouseEvent): void => {
      const x = e.clientX - rect.left;
      const y = e.clientY - rect.top;
      const projTrack = projectionTrackAt(x, y, layout);
      if (projTrack === "f2" && Math.abs(f2GainRef.current - 1.0) >= 0.01) {
        f2GainRef.current = 1.0;
        setF2Gain(1.0);
        layer0Dirty = true;
        scheduler.markDirty();
        return;
      }
      if (projTrack === "f1" && Math.abs(f1GainRef.current - 1.0) >= 0.01) {
        f1GainRef.current = 1.0;
        setF1Gain(1.0);
        layer0Dirty = true;
        scheduler.markDirty();
        return;
      }
      if (modeRef.current === "pick" || !regionAt(x, y, layout) || findPeakAt(x, y, PIN_HIT_MOUSE_PX)) return;
      resetView();
    };

    const onWheel = (e: WheelEvent): void => {
      e.preventDefault();
      const unit = e.deltaMode === 1 ? 18 : 1;
      let dx = e.deltaX * unit;
      let dy = e.deltaY * unit;
      const wx = e.clientX - rect.left;
      const wy = e.clientY - rect.top;
      const projTrack = projectionTrackAt(wx, wy, layout);
      if (projTrack !== null && !e.ctrlKey && !e.altKey && dy !== 0) {
        // Scroll over docked F2/F1 1D projection track scales that projection's vertical intensity gain.
        const factor = Math.exp(-dy * 0.003);
        if (projTrack === "f2") {
          const next = Math.max(PROJ_GAIN_MIN, Math.min(PROJ_GAIN_MAX, f2GainRef.current * factor));
          if (Math.abs(next - f2GainRef.current) > 1e-4) {
            f2GainRef.current = next;
            setF2Gain(next);
            layer0Dirty = true;
            scheduler.markDirty();
          }
        } else {
          const next = Math.max(PROJ_GAIN_MIN, Math.min(PROJ_GAIN_MAX, f1GainRef.current * factor));
          if (Math.abs(next - f1GainRef.current) > 1e-4) {
            f1GainRef.current = next;
            setF1Gain(next);
            layer0Dirty = true;
            scheduler.markDirty();
          }
        }
        return;
      }
      if (e.ctrlKey || e.altKey) {
        // Trackpad pinch arrives as ctrl + wheel.
        zoomAt(Math.exp(-dy * (e.ctrlKey ? 0.012 : 0.003)), e.clientX - rect.left, e.clientY - rect.top);
        return;
      }
      if (e.shiftKey && dx === 0) {
        dx = dy;
        dy = 0;
      }
      if (Math.abs(dx) > Math.abs(dy)) {
        const view = viewRef.current;
        if (!view) return;
        const shift = (dx / layout.w) * (view.f2High - view.f2Low);
        moveView({ ...view, f2High: view.f2High - shift, f2Low: view.f2Low - shift });
      } else if (dy !== 0) {
        // Scroll up lowers the floor (/1.25 per step) so weaker contours appear; scroll down raises (*1.25).
        const steps =
          e.deltaMode === 1
            ? Math.sign(e.deltaY) * Math.max(1, Math.abs(e.deltaY) / 3)
            : dy / 100;
        setThreshold(multiplierRef.current * THRESHOLD_STEP ** steps);
      }
    };

    controllerRef.current = {
      invalidate: (what) => {
        if (what === "contours") contoursDirty = true;
        if (what !== "layer1") layer0Dirty = true;
        scheduler.markDirty();
      },
      resetDataset: () => {
        if (settleTimer !== null) {
          window.clearTimeout(settleTimer);
          settleTimer = null;
        }
        viewTouched = false;
        thresholdTouched = false;
        pendingView = "none";
        pendingThreshold = "none";
        drag = null;
        pinch = null;
        touches.clear();
        rejectedTouchIds.clear();
        activePenId = null;
        lastTap = null;
        cursor = null;
        hoveredPeakId = null;
        contourView = null;
        contoursDirty = true;
        layer0Dirty = true;
        refreshCursorStyle();
        publishCursor();
      },
      commitView,
      resetView,
      scaleThreshold: (factor) => setThreshold(multiplierRef.current * factor),
      resetThreshold: () => setThreshold(1),
      remeasure: () => {
        measure();
        scheduler.markDirty();
      },
      refreshCursorStyle,
    };

    measure();
    refreshCursorStyle();
    scheduler.markDirty();

    const resizeObserver = new ResizeObserver(() => {
      measure();
      scheduler.markDirty();
    });
    resizeObserver.observe(container);
    if (badgeBarRef.current) resizeObserver.observe(badgeBarRef.current);
    if (dockRef.current) resizeObserver.observe(dockRef.current);

    // The first paint may use fallback metrics; redraw once the bundled mono face is ready.
    let disposed = false;
    void document.fonts?.ready.then(() => {
      if (disposed) return;
      layer0Dirty = true;
      scheduler.markDirty();
    });

    canvas.addEventListener("pointerdown", onPointerDown);
    canvas.addEventListener("pointermove", onPointerMove);
    canvas.addEventListener("pointerup", onPointerUp);
    canvas.addEventListener("pointercancel", onPointerCancel);
    canvas.addEventListener("pointerleave", onPointerLeave);
    canvas.addEventListener("dblclick", onDoubleClick);
    canvas.addEventListener("wheel", onWheel, { passive: false });

    return () => {
      disposed = true;
      controllerRef.current = null;
      resizeObserver.disconnect();
      if (settleTimer !== null) window.clearTimeout(settleTimer);
      canvas.removeEventListener("pointerdown", onPointerDown);
      canvas.removeEventListener("pointermove", onPointerMove);
      canvas.removeEventListener("pointerup", onPointerUp);
      canvas.removeEventListener("pointercancel", onPointerCancel);
      canvas.removeEventListener("pointerleave", onPointerLeave);
      canvas.removeEventListener("dblclick", onDoubleClick);
      canvas.removeEventListener("wheel", onWheel);
      if (!propsRef.current.compact) setEphemeralCursorPpm(null);
      scheduler.dispose();
    };
    // The badge bar and dock only exist outside compact mode, so they are re-observed with it.
  }, [compact]);

  // Full bounds, base level and dataset switches. Keyed on values so inline objects are harmless.
  useEffect(() => {
    const switched = loadedDatasetRef.current !== datasetId;
    if (switched) {
      loadedDatasetRef.current = datasetId;
      viewRef.current = null;
      fullRef.current = null;
      baseLevelRef.current = 0;
      multiplierRef.current = 1;
      f2GainRef.current = 1.0;
      f1GainRef.current = 1.0;
      setF2Gain(1.0);
      setF1Gain(1.0);
      controllerRef.current?.resetDataset();
    }
    const hostBounds = fullBounds ? normalizeBounds(fullBounds) : null;
    if (hostBounds) {
      fullRef.current = hostBounds;
    } else if (!fullRef.current && frame) {
      fullRef.current = normalizeBounds({
        f2High: frame.f2Max,
        f2Low: frame.f2Min,
        f1High: frame.f1Max,
        f1Low: frame.f1Min,
      });
    }
    if (fullRef.current) {
      viewRef.current = viewRef.current ? clampView(viewRef.current, fullRef.current) : fullRef.current;
    }
    if (baseLevel !== undefined && Number.isFinite(baseLevel) && baseLevel > 0) {
      baseLevelRef.current = baseLevel;
    } else if (frame && frame.levels.length > 0) {
      const lowest = lowestLevel(frame);
      if (
        Number.isFinite(lowest) &&
        lowest > 0 &&
        (baseLevelRef.current === 0 || (multiplierRef.current >= 1 && lowest < baseLevelRef.current))
      ) {
        baseLevelRef.current = lowest;
      }
    }
    controllerRef.current?.invalidate("contours");
  }, [
    datasetId,
    frame,
    baseLevel,
    fullBounds?.f2High,
    fullBounds?.f2Low,
    fullBounds?.f1High,
    fullBounds?.f1Low,
  ]);

  useEffect(() => {
    if (requestedView) controllerRef.current?.commitView(requestedView);
  }, [requestedView]);

  useEffect(() => {
    controllerRef.current?.invalidate("contours");
  }, [theme, printPreviewLock, contourStyle]);

  useEffect(() => {
    controllerRef.current?.invalidate("layer0");
  }, [
    experiment,
    crossPeaks,
    effectiveShowPeakMarkers,
    f2Gain,
    f1Gain,
    f2Projection,
    f1Projection,
    externalF2Track,
    externalF1Track,
    f2Axis?.nucleus,
    f2Axis?.label,
    f2Axis?.unit,
    f2Axis?.readoutDecimals,
    f1Axis?.nucleus,
    f1Axis?.label,
    f1Axis?.unit,
    f1Axis?.readoutDecimals,
  ]);

  useEffect(() => {
    controllerRef.current?.invalidate("layer1");
  }, [selectedPeakId, highlightedPeakIds]);

  useEffect(() => {
    controllerRef.current?.refreshCursorStyle();
    controllerRef.current?.invalidate("layer1");
  }, [mode]);

  // Delete removes the selected marker.
  useEffect(() => {
    if (!selectedPeakId || !onDeleteCrossPeak || !effectiveShowPeakMarkers) return;
    const onKey = (e: KeyboardEvent): void => {
      const at = e.target as HTMLElement | null;
      if (e.key !== "Delete" && e.key !== "Backspace") return;
      if (at?.isContentEditable || (at && /^(INPUT|TEXTAREA|SELECT)$/.test(at.tagName))) return;
      e.preventDefault();
      e.stopImmediatePropagation();
      onDeleteCrossPeak(selectedPeakId);
    };
    window.addEventListener("keydown", onKey, true);
    return () => window.removeEventListener("keydown", onKey, true);
  }, [effectiveShowPeakMarkers, onDeleteCrossPeak, selectedPeakId]);

  const canPick = onPickCrossPeak !== undefined;
  useEffect(() => {
    if (!canPick) setMode((m) => (m === "pick" ? "navigate" : m));
  }, [canPick]);

  const hasNegative = frame?.hasNegative ?? false;
  useLayoutEffect(() => {
    controllerRef.current?.remeasure();
  }, [compact, hasNegative, subtitle, experiment]);

  const nuclei = [
    formatNucleus(f2Axis?.nucleus ?? defaultNucleus("f2", experiment)),
    experiment === "DOSY" ? null : formatNucleus(f1Axis?.nucleus ?? defaultNucleus("f1", experiment)),
  ].filter(Boolean);
  const colors = contourPair(contourStyle, theme === "dark" && !printPreviewLock);
  const legend = polarityLegend(experiment);
  const toggleMode = (next: PointerMode): void => setMode((m) => (m === next ? "navigate" : next));

  return (
    <div
      ref={containerRef}
      className={`viewport-stage ${printPreviewLock ? "is-print-lock" : ""}`}
      style={{ touchAction: "none" }}
      aria-label="BondSmith 2D NMR Contour Canvas"
    >
      {/* Taken out of flow so the bitmap size can never feed back into the measured container. */}
      <canvas
        ref={canvasRef}
        className="viewport-canvas"
        style={{ position: "absolute", inset: 0, touchAction: "none" }}
      />

      {!compact && (
        <div ref={badgeBarRef} className="spectra-badge-bar">
          <span className="spectra-pill-badge">
            {experiment} · {nuclei.join(" / ")}
            {subtitle ? ` · ${subtitle}` : ""}
          </span>
          {hasNegative && (
            <span className="spectra-pill-badge subtle">
              <span style={{ color: colors.positive }}>●</span> {legend.positive}{" "}
              <span style={{ color: colors.negative }}>●</span> {legend.negative}
            </span>
          )}
          {Math.abs(f2Gain - 1.0) >= 0.01 && (
            <button
              type="button"
              className="spectra-pill-badge spectra-2d-gain-pill"
              title="F2 projection gain (double-click F2 track or click to reset to ×1.0)"
              onClick={() => {
                f2GainRef.current = 1.0;
                setF2Gain(1.0);
              }}
            >
              F2 ×{formatProjectionGain(f2Gain)} ↺
            </button>
          )}
          {Math.abs(f1Gain - 1.0) >= 0.01 && (
            <button
              type="button"
              className="spectra-pill-badge spectra-2d-gain-pill"
              title="F1 projection gain (double-click F1 track or click to reset to ×1.0)"
              onClick={() => {
                f1GainRef.current = 1.0;
                setF1Gain(1.0);
              }}
            >
              F1 ×{formatProjectionGain(f1Gain)} ↺
            </button>
          )}
        </div>
      )}

      {!compact && (
        <div ref={dockRef} className="spectra-hud-dock">
          <div className="spectra-pill-bar" role="toolbar" aria-label="2D NMR quick actions">
            <button
              type="button"
              className={`pill-action ${mode === "zoom" ? "is-active" : ""}`}
              aria-pressed={mode === "zoom"}
              title="Drag a box to zoom (or hold Shift and drag)"
              onClick={() => toggleMode("zoom")}
            >
              Box Zoom
            </button>
            {canPick && (
              <button
                type="button"
                className={`pill-action ${mode === "pick" ? "is-active" : ""}`}
                aria-pressed={mode === "pick"}
                title="Click a peak to put a marker on its top; Shift + click puts it exactly there. Drag a marker to move it, Delete removes it."
                onClick={() => toggleMode("pick")}
              >
                Pick Peak
              </button>
            )}
            <button
              type="button"
              className="pill-action"
              aria-label="Lower contour threshold"
              title="Lower the threshold: show weaker signals (scroll up)"
              onClick={() => controllerRef.current?.scaleThreshold(1 / THRESHOLD_STEP)}
            >
              −
            </button>
            <button
              type="button"
              className="pill-action mono"
              aria-label="Reset contour threshold"
              title="Contour threshold. Click to reset."
              onClick={() => controllerRef.current?.resetThreshold()}
            >
              {/* Written by the draw loop so scrolling never re-renders React. */}
              <span ref={thresholdReadoutRef} />
            </button>
            <button
              type="button"
              className="pill-action"
              aria-label="Raise contour threshold"
              title="Raise the threshold: hide weaker signals (scroll down)"
              onClick={() => controllerRef.current?.scaleThreshold(THRESHOLD_STEP)}
            >
              +
            </button>
            <button
              type="button"
              className="pill-action"
              title="Show the full spectrum (double-click)"
              onClick={() => controllerRef.current?.resetView()}
            >
              Full
            </button>
            <button
              type="button"
              className={`pill-action ${effectiveShowPeakMarkers ? "is-active" : ""}`}
              aria-pressed={effectiveShowPeakMarkers}
              title="Show or hide 2D cross-peak markers (⇧M)"
              onClick={() => {
                if (onTogglePeakMarkers) {
                  onTogglePeakMarkers();
                } else {
                  setLocalShowPeakMarkers((prev) => !prev);
                }
              }}
            >
              <kbd>⇧M</kbd> {effectiveShowPeakMarkers ? "Markers: On" : "Markers: Off"}
            </button>
            {onClearAllPeakMarkers && (
              <button
                type="button"
                className="pill-action spectra-2d-clear-markers-btn"
                disabled={(crossPeaks?.length ?? 0) === 0}
                title="Clear all 2D cross-peak markers"
                onClick={onClearAllPeakMarkers}
              >
                Clear All Markers
              </button>
            )}
          </div>
        </div>
      )}
    </div>
  );
};

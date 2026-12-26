import React, { useEffect, useLayoutEffect, useRef, useState } from "react";
import {
  fetchSpectraFrameBinary,
  isProtonSpectrum,
  multipletDisplayLabel,
  multipletNormalizedH,
  type LitNmrOverlaySpecDto,
  type LitNmrPeakDto,
  type ManualPeakDto,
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

export interface SpectraDeconvComponent {
  readonly centerPpm: number;
  readonly curve: readonly number[];
}

export interface SpectraDeconvOverlay {
  readonly ppmAxis: readonly number[];
  readonly sumCurve: readonly number[];
  readonly residualCurve?: readonly number[];
  readonly components: readonly SpectraDeconvComponent[];
}

export interface SpectraImpurityMarker {
  readonly ppm: number;
  readonly label: string;
  readonly compound: string;
  readonly confidence: number;
}

export interface IntegralBiasParams {
  readonly bias: number;
  readonly slope: number;
}

export interface ZoomInsetBox {
  readonly id: string;
  readonly ppmHigh: number;
  readonly ppmLow: number;
  /** Normalized `[0, 1]` placement inside the main experimental plot box. */
  readonly xNorm: number;
  readonly yNorm: number;
  readonly wNorm: number;
  readonly hNorm: number;
  readonly title?: string;
  readonly yGain?: number;
}

export type ChromatogramDetectorKind =
  | "UV-DAD"
  | "ELSD"
  | "CAD"
  | "TIC"
  | "EIC"
  | "Chiral-HPLC"
  | "Chiral-SFC";

export interface ChromatogramPeakAnnotation {
  readonly rtMin: number;
  readonly rtStartMin?: number;
  readonly rtEndMin?: number;
  readonly areaPct?: number;
  readonly label?: string;
  readonly enantiomer?: 1 | 2;
}

export interface ChromatogramChannelTrace {
  readonly id: string;
  readonly label: string;
  readonly detector: ChromatogramDetectorKind;
  readonly wavelengthNm?: number;
  readonly color?: string;
  readonly rtMin: readonly number[];
  readonly intensities: readonly number[];
  readonly peaks?: readonly ChromatogramPeakAnnotation[];
  readonly visible?: boolean;
}

export interface ChiralEeSummary {
  readonly eePct: number;
  readonly erText: string;
  readonly majorEnantiomer: 1 | 2;
  readonly e1RtMin: number;
  readonly e2RtMin: number;
  readonly e1Pct: number;
  readonly e2Pct: number;
  readonly resolutionRs?: number | null;
  readonly columnName?: string;
  readonly mobilePhase?: string;
  readonly certified?: boolean;
  readonly conventionBadge?: string;
  readonly riderSkimApplied?: boolean;
}

export interface ChromatogramOverlayView {
  readonly mode: "standard" | "chiral_mirror";
  readonly title?: string;
  readonly xUnit?: string;
  readonly rtStartMin?: number;
  readonly rtEndMin?: number;
  readonly traces: readonly ChromatogramChannelTrace[];
  readonly racemateTrace?: ChromatogramChannelTrace | null;
  readonly chiralEe?: ChiralEeSummary | null;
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
  /** Click-to-place mode for the interactive PH1 pivot indicator. */
  readonly pivotPickMode?: boolean;
  /** Fires live and on commit when the PH1 pivot is dragged or placed. */
  readonly onPivotPpmChange?: (ppm: number) => void;
  /** Manual peak pick & delete mode (click snaps to local extremum; Shift+click or right-click deletes). */
  readonly manualPeakMode?: boolean;
  /** Manually picked peaks rendered as ticks on the spectrum and hit-testable for deletion. */
  readonly manualPeaks?: readonly ManualPeakDto[];
  /** Fires with the snapped local-extremum ppm when adding a manual peak. */
  readonly onAddManualPeak?: (ppm: number) => void;
  /** Fires with the target peak/multiplet id when deleting a peak marker. */
  readonly onDeleteManualPeak?: (peakId: string) => void;
  /** Optional spline baseline knot positions in ppm. */
  readonly baselineKnotsPpm?: readonly number[];
  /** Enables dragging, inserting, and deleting spline baseline diamond anchors. */
  readonly baselineSplineMode?: boolean;
  /** Fires when spline baseline knots are dragged, added, or removed. */
  readonly onBaselineKnotsChange?: (knotsPpm: number[]) => void;
  /** Optional Voigt/Lorentzian peak deconvolution overlay (components, sum, residual). */
  readonly deconvOverlay?: SpectraDeconvOverlay;
  /** Optional Fulmer trace impurity markers rendered as muted non-overlapping pills. */
  readonly impurityMarkers?: readonly SpectraImpurityMarker[];
  /** Optional callback when an integral region's left/right bounds are dragged on canvas. */
  readonly onUpdateIntegralBounds?: (multipletId: string, ppmHigh: number, ppmLow: number) => void;
  /** Optional callback when an integral region's bias/slope tilt is adjusted on canvas. */
  readonly onUpdateIntegralBias?: (multipletId: string, bias: number, slope: number) => void;
  /** Optional controlled per-multiplet integral bias/slope map. */
  readonly integralBiases?: Readonly<Record<string, IntegralBiasParams>>;
  /** Optional WYSIWYG zoom inset boxes (created via Alt+drag or supplied by host). */
  readonly extraInsets?: readonly ZoomInsetBox[];
  readonly onAddZoomInset?: (inset: ZoomInsetBox) => void;
  readonly onUpdateZoomInset?: (inset: ZoomInsetBox) => void;
  readonly onRemoveZoomInset?: (id: string) => void;
  /** Optional 1D Chromatography (UV-DAD / ELSD) or Chiral HPLC/SFC %ee mirror overlay. */
  readonly chromatogramOverlay?: ChromatogramOverlayView | null;
  /** Optional open BMRB / CC BY 4.0 literature reference peak stick overlay on active FID. */
  readonly litNmrOverlay?: LitNmrOverlaySpecDto | null;
  /** Callback to dismiss the active literature NMR reference overlay. */
  readonly onClearLitNmrOverlay?: () => void;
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

interface IntegralRegionHit {
  readonly id: string;
  readonly label: string;
  readonly ppmHigh: number;
  readonly ppmLow: number;
  readonly xMin: number;
  readonly xMax: number;
  readonly bracketY: number;
  readonly stepBaseY: number;
  readonly stepH: number;
  readonly topHandleX: number;
  readonly topHandleY: number;
  readonly bias: number;
  readonly slope: number;
}

interface ZoomInsetHit {
  readonly inset: ZoomInsetBox;
  readonly x: number;
  readonly y: number;
  readonly w: number;
  readonly h: number;
  readonly headerH: number;
  readonly closeX: number;
  readonly closeY: number;
  readonly closeSize: number;
  readonly resizeSize: number;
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

interface PeakMarkerHit {
  readonly id: string;
  readonly ppm: number;
  readonly x: number;
  readonly labelX: number;
  readonly labelY: number;
  readonly labelW: number;
}

interface ImpurityPillHit {
  readonly marker: SpectraImpurityMarker;
  readonly x: number;
  readonly y: number;
  readonly w: number;
  readonly h: number;
  readonly anchorX: number;
  readonly anchorY: number;
}

interface BaselineKnotPoint {
  readonly origIdx: number;
  readonly ppm: number;
  readonly x: number;
  readonly y: number;
}

interface PlotMetrics {
  readonly padTop: number;
  readonly expPlotBottom: number;
  readonly expPlotH: number;
  readonly activeBaselineY: number;
  readonly activeYRange: number;
  readonly hasNegativePeaks: boolean;
}

const OKABE_ITO_DECONV_LIGHT: readonly string[] = [
  "#0072B2", // blue
  "#E69F00", // orange
  "#009E73", // bluish green
  "#CC79A7", // reddish purple
  "#56B4E9", // sky blue
  "#D55E00", // vermilion
  "#B59F00", // high-contrast yellow-ochre on light paper
];

const OKABE_ITO_DECONV_DARK: readonly string[] = [
  "#56B4E9", // sky blue
  "#E69F00", // orange
  "#009E73", // bluish green
  "#CC79A7", // reddish purple
  "#0072B2", // blue
  "#D55E00", // vermilion
  "#F0E442", // yellow
];

function sampleEnvelopeBaselineValue(env: DecodedNmrEnvelope | null, ppm: number): number {
  if (!env || env.numBins < 2) return 0;
  const span = env.ppmLeft - env.ppmRight;
  if (Math.abs(span) < 1e-6) return 0;
  const frac = (env.ppmLeft - ppm) / span;
  if (frac < -0.02 || frac > 1.02) return 0;
  const centerIdx = Math.max(0, Math.min(env.numBins - 1, Math.round(frac * (env.numBins - 1))));
  const i0 = Math.max(0, centerIdx - 2);
  const i1 = Math.min(env.numBins - 1, centerIdx + 2);
  const vals: number[] = [];
  for (let i = i0; i <= i1; i++) {
    const vMin = env.minMaxBins[i * 2] ?? 0;
    const vMax = env.minMaxBins[i * 2 + 1] ?? 0;
    const mid = 0.5 * (vMin + vMax);
    if (Number.isFinite(mid)) vals.push(mid);
  }
  if (vals.length === 0) return 0;
  vals.sort((a, b) => a - b);
  return vals[vals.length >> 1]!;
}

function sampleEnvelopeLocalPeakValue(
  env: DecodedNmrEnvelope | null,
  ppm: number,
  radiusBins = 4,
): number {
  if (!env || env.numBins < 2) return 0;
  const span = env.ppmLeft - env.ppmRight;
  if (Math.abs(span) < 1e-6) return 0;
  const frac = (env.ppmLeft - ppm) / span;
  if (frac < 0 || frac > 1) return 0;
  const centerIdx = Math.max(0, Math.min(env.numBins - 1, Math.round(frac * (env.numBins - 1))));
  const i0 = Math.max(0, centerIdx - radiusBins);
  const i1 = Math.min(env.numBins - 1, centerIdx + radiusBins);
  let best = 0;
  for (let i = i0; i <= i1; i++) {
    const vMax = env.minMaxBins[i * 2 + 1] ?? 0;
    if (Number.isFinite(vMax) && vMax > best) best = vMax;
  }
  return best;
}

interface CumulativeIntegralSample {
  readonly ppm: number;
  readonly frac: number;
}

/**
 * Computes the true numerical cumulative integral curve directly from actual spectral samples
 * inside `[ppmLow, ppmHigh]` with linear chord + interactive bias/slope baseline subtraction:
 * `I_cum(k) = sum_{j<=k} (y[j] - (b0 + b1 * x[j]))`.
 */
function computeTrueCumulativeIntegral(
  env: DecodedNmrEnvelope | null,
  ppmHigh: number,
  ppmLow: number,
  bias = 0,
  slope = 0,
): readonly CumulativeIntegralSample[] {
  if (!env || env.numBins < 2) return [];
  const span = env.ppmLeft - env.ppmRight;
  if (Math.abs(span) < 1e-7) return [];
  const hi = Math.max(ppmHigh, ppmLow);
  const lo = Math.min(ppmHigh, ppmLow);
  const n = env.numBins;

  const fracStart = Math.max(0, Math.min(1, (env.ppmLeft - hi) / span));
  const fracEnd = Math.max(0, Math.min(1, (env.ppmLeft - lo) / span));
  const iStart = Math.max(0, Math.min(n - 1, Math.floor(Math.min(fracStart, fracEnd) * (n - 1))));
  const iEnd = Math.max(0, Math.min(n - 1, Math.ceil(Math.max(fracStart, fracEnd) * (n - 1))));
  const count = iEnd - iStart + 1;
  if (count < 2) return [];

  const bins = env.minMaxBins;
  const ys = new Float64Array(count);
  let minY = Infinity;
  let maxY = -Infinity;
  for (let k = 0; k < count; k++) {
    const idx = iStart + k;
    const vMin = bins[idx * 2] ?? 0;
    const vMax = bins[idx * 2 + 1] ?? 0;
    const mid = Number.isFinite(vMin) && Number.isFinite(vMax) ? 0.5 * (vMin + vMax) : 0;
    ys[k] = mid;
    if (mid < minY) minY = mid;
    if (mid > maxY) maxY = mid;
  }

  // Median of up to 3 endpoint samples stabilizes the linear chord against single-bin noise.
  const medianAt = (center: number): number => {
    const loIdx = Math.max(0, center - 1);
    const hiIdx = Math.min(count - 1, center + 1);
    const vals: number[] = [];
    for (let j = loIdx; j <= hiIdx; j++) vals.push(ys[j]!);
    vals.sort((a, b) => a - b);
    return vals[vals.length >> 1] ?? 0;
  };
  const yLeft = medianAt(0);
  const yRight = medianAt(count - 1);
  const regionSpanY = Math.max(
    1e-9,
    maxY - minY,
    0.05 * Math.max(Math.abs(env.yMax), Math.abs(env.yMin)),
  );

  const chordCum = new Float64Array(count);
  const adjCum = new Float64Array(count);
  const b0Chord = yLeft;
  const b1Chord = yRight - yLeft;
  const b0Adj = yLeft + bias * regionSpanY * 0.25;
  const b1Adj = b1Chord + slope * regionSpanY * 0.5;

  let prevChord = ys[0]! - b0Chord;
  let prevAdj = ys[0]! - b0Adj;
  let chordAcc = 0;
  let adjAcc = 0;
  let maxAbsChord = 0;
  const invDenomCount = 1 / Math.max(1, count - 1);

  for (let k = 1; k < count; k++) {
    const u = k * invDenomCount;
    const curChord = ys[k]! - (b0Chord + b1Chord * u);
    const curAdj = ys[k]! - (b0Adj + b1Adj * u);
    chordAcc += 0.5 * (prevChord + curChord);
    adjAcc += 0.5 * (prevAdj + curAdj);
    chordCum[k] = chordAcc;
    adjCum[k] = adjAcc;
    const absC = Math.abs(chordAcc);
    if (absC > maxAbsChord) maxAbsChord = absC;
    prevChord = curChord;
    prevAdj = curAdj;
  }

  const endChord = chordCum[count - 1] ?? 0;
  const normDenom = Math.max(1e-9, Math.abs(endChord), maxAbsChord);
  const sign = endChord < -1e-9 ? -1 : 1;

  const stride = Math.max(1, Math.floor(count / 96));
  const out: CumulativeIntegralSample[] = [];
  for (let k = 0; k < count; k += stride) {
    const idx = iStart + k;
    const ppm = env.ppmLeft - (idx / Math.max(1, n - 1)) * span;
    const rawFrac = (sign * adjCum[k]!) / normDenom;
    const frac = Math.max(-0.35, Math.min(1.45, Number.isFinite(rawFrac) ? rawFrac : 0));
    out.push({ ppm, frac });
  }
  if ((count - 1) % stride !== 0) {
    const idx = iEnd;
    const ppm = env.ppmLeft - (idx / Math.max(1, n - 1)) * span;
    const rawFrac = (sign * adjCum[count - 1]!) / normDenom;
    const frac = Math.max(-0.35, Math.min(1.45, Number.isFinite(rawFrac) ? rawFrac : 0));
    out.push({ ppm, frac });
  }
  return out;
}

function snapToLocalExtremum(
  env: DecodedNmrEnvelope | null,
  targetPpm: number,
  plotW: number,
  nucleus?: string,
): { readonly ppm: number; readonly yValue: number; readonly snapped: boolean } {
  if (!env || env.numBins < 2) {
    return { ppm: targetPpm, yValue: 0, snapped: false };
  }
  const span = env.ppmLeft - env.ppmRight;
  const absSpan = Math.abs(span);
  if (absSpan < 1e-6) {
    return { ppm: targetPpm, yValue: 0, snapped: false };
  }
  const n = env.numBins;
  const binStep = absSpan / Math.max(1, n - 1);
  const maxHalfPpm = isProtonSpectrum(nucleus) ? 0.15 : 1.5;
  const halfPpm = Math.max(binStep * 2, Math.min(maxHalfPpm, (16 / Math.max(1, plotW)) * absSpan));
  const binRadius = Math.max(2, Math.round((halfPpm / absSpan) * (n - 1)));
  const centerFrac = Math.max(0, Math.min(1, (env.ppmLeft - targetPpm) / span));
  const centerIdx = Math.round(centerFrac * (n - 1));
  const i0 = Math.max(0, centerIdx - binRadius);
  const i1 = Math.min(n - 1, centerIdx + binRadius);

  const hasNeg = env.yMin < -0.25 * Math.max(1e-6, env.yMax);
  let bestIdx = centerIdx;
  let bestScore = -Infinity;
  let bestYVal = 0;

  for (let i = i0; i <= i1; i++) {
    const vMin = env.minMaxBins[i * 2] ?? 0;
    const vMax = env.minMaxBins[i * 2 + 1] ?? 0;
    const distBias = 1e-7 * Math.abs(i - centerIdx);
    let score: number;
    let yVal: number;
    if (hasNeg) {
      const aMin = Math.abs(vMin);
      const aMax = Math.abs(vMax);
      if (aMin > aMax) {
        score = aMin - distBias;
        yVal = vMin;
      } else {
        score = aMax - distBias;
        yVal = vMax;
      }
    } else {
      score = vMax - distBias;
      yVal = vMax;
    }
    if (score > bestScore) {
      bestScore = score;
      bestIdx = i;
      bestYVal = yVal;
    }
  }

  const bestPpm = env.ppmLeft - (bestIdx / Math.max(1, n - 1)) * span;
  return { ppm: bestPpm, yValue: bestYVal, snapped: true };
}

function sortBaselineKnots(knots: readonly number[], reference?: readonly number[]): number[] {
  const clean = knots.filter((v) => Number.isFinite(v));
  const ascending =
    reference !== undefined && reference.length >= 2 && reference[0]! < reference[reference.length - 1]!;
  return clean.sort((a, b) => (ascending ? a - b : b - a));
}

function drawMonotoneCubicSpline(
  ctx: CanvasRenderingContext2D,
  pts: ReadonlyArray<{ readonly x: number; readonly y: number }>,
): void {
  const n = pts.length;
  if (n < 2) return;
  if (n === 2) {
    ctx.beginPath();
    ctx.moveTo(pts[0]!.x, pts[0]!.y);
    ctx.lineTo(pts[1]!.x, pts[1]!.y);
    ctx.stroke();
    return;
  }

  const dx = new Float64Array(n - 1);
  const slopes = new Float64Array(n - 1);
  for (let i = 0; i < n - 1; i++) {
    const d = Math.max(1e-3, pts[i + 1]!.x - pts[i]!.x);
    dx[i] = d;
    slopes[i] = (pts[i + 1]!.y - pts[i]!.y) / d;
  }

  const tangents = new Float64Array(n);
  tangents[0] = slopes[0]!;
  tangents[n - 1] = slopes[n - 2]!;
  for (let i = 1; i < n - 1; i++) {
    const s0 = slopes[i - 1]!;
    const s1 = slopes[i]!;
    if (s0 * s1 <= 0) {
      tangents[i] = 0;
    } else {
      const w1 = 2 * dx[i]! + dx[i - 1]!;
      const w2 = dx[i]! + 2 * dx[i - 1]!;
      tangents[i] = (w1 + w2) / (w1 / s0 + w2 / s1);
    }
  }

  ctx.beginPath();
  ctx.moveTo(pts[0]!.x, pts[0]!.y);
  for (let i = 0; i < n - 1; i++) {
    const p0 = pts[i]!;
    const p1 = pts[i + 1]!;
    const step = dx[i]! / 3;
    ctx.bezierCurveTo(
      p0.x + step,
      p0.y + tangents[i]! * step,
      p1.x - step,
      p1.y - tangents[i + 1]! * step,
      p1.x,
      p1.y,
    );
  }
  ctx.stroke();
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
  pivotPickMode = false,
  onPivotPpmChange,
  manualPeakMode = false,
  manualPeaks,
  onAddManualPeak,
  onDeleteManualPeak,
  baselineKnotsPpm,
  baselineSplineMode = false,
  onBaselineKnotsChange,
  deconvOverlay,
  impurityMarkers,
  onUpdateIntegralBounds,
  onUpdateIntegralBias,
  integralBiases,
  extraInsets,
  onAddZoomInset,
  onUpdateZoomInset,
  onRemoveZoomInset,
  chromatogramOverlay = null,
  litNmrOverlay = null,
  onClearLitNmrOverlay,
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
  const integralRegionsRef = useRef<IntegralRegionHit[]>([]);
  const zoomInsetHitsRef = useRef<ZoomInsetHit[]>([]);
  const localInsetsRef = useRef<ZoomInsetBox[]>([]);
  const localIntegralBoundsRef = useRef<Map<string, { ppmHigh: number; ppmLow: number }>>(new Map());
  const localIntegralBiasesRef = useRef<Map<string, IntegralBiasParams>>(new Map());
  const hoveredIntegralHandleRef = useRef<{ id: string; part: "left" | "right" | "bias" } | null>(null);
  const hoveredInsetActionRef = useRef<{ id: string; part: "move" | "resize" | "close" } | null>(null);
  const integralHandleDragRef = useRef<{
    pointerId: number;
    pointerType: string;
    id: string;
    part: "left" | "right" | "bias";
    mode: "bounds" | "bias";
    startClientX: number;
    startClientY: number;
    origHigh: number;
    origLow: number;
    origBias: number;
    origSlope: number;
    curHigh: number;
    curLow: number;
    curBias: number;
    curSlope: number;
    moved: boolean;
  } | null>(null);
  const insetDragRef = useRef<{
    pointerId: number;
    pointerType: string;
    id: string;
    part: "move" | "resize";
    startClientX: number;
    startClientY: number;
    origInset: ZoomInsetBox;
    curInset: ZoomInsetBox;
    moved: boolean;
  } | null>(null);
  const peakMarkerHitsRef = useRef<PeakMarkerHit[]>([]);
  const impurityPillHitsRef = useRef<ImpurityPillHit[]>([]);
  const predictedStickHitsRef = useRef<PredictedStickHit[]>([]);
  const plotMetricsRef = useRef<PlotMetrics>({
    padTop: 44,
    expPlotBottom: 360,
    expPlotH: 316,
    activeBaselineY: 310,
    activeYRange: 220,
    hasNegativePeaks: false,
  });
  const ghostBoundsRef = useRef<{ top: number; bottom: number; active: boolean }>({
    top: 0,
    bottom: 0,
    active: false,
  });
  const hoveredPredictedAtomRef = useRef<string | null>(null);
  const hoveredImpurityIdxRef = useRef<number | null>(null);
  const hoveredPivotRef = useRef<boolean>(false);
  const hoveredBaselineKnotRef = useRef<number | null>(null);
  const hoveredPeakMarkerRef = useRef<PeakMarkerHit | null>(null);
  const shiftHeldRef = useRef<boolean>(false);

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
  const pivotPickModeRef = useRef<boolean>(pivotPickMode);
  pivotPickModeRef.current = pivotPickMode;
  const manualPeakModeRef = useRef<boolean>(manualPeakMode);
  manualPeakModeRef.current = manualPeakMode;
  const manualPeaksRef = useRef<readonly ManualPeakDto[] | undefined>(manualPeaks);
  manualPeaksRef.current = manualPeaks;
  const baselineKnotsPpmRef = useRef<readonly number[] | undefined>(baselineKnotsPpm);
  baselineKnotsPpmRef.current = baselineKnotsPpm;
  const baselineSplineModeRef = useRef<boolean>(baselineSplineMode);
  baselineSplineModeRef.current = baselineSplineMode;
  const deconvOverlayRef = useRef<SpectraDeconvOverlay | undefined>(deconvOverlay);
  deconvOverlayRef.current = deconvOverlay;
  const impurityMarkersRef = useRef<readonly SpectraImpurityMarker[] | undefined>(impurityMarkers);
  impurityMarkersRef.current = impurityMarkers;
  const integralBiasesRef = useRef<Readonly<Record<string, IntegralBiasParams>> | undefined>(integralBiases);
  integralBiasesRef.current = integralBiases;
  const extraInsetsRef = useRef<readonly ZoomInsetBox[] | undefined>(extraInsets);
  extraInsetsRef.current = extraInsets;
  const chromatogramOverlayRef = useRef<ChromatogramOverlayView | null>(chromatogramOverlay);
  chromatogramOverlayRef.current = chromatogramOverlay;
  const litNmrOverlayRef = useRef<LitNmrOverlaySpecDto | null>(litNmrOverlay);
  litNmrOverlayRef.current = litNmrOverlay;
  const litPeakHitsRef = useRef<Array<{ peak: LitNmrPeakDto; x: number; topY: number; bottomY: number }>>([]);
  const hoveredLitPeakIdxRef = useRef<number | null>(null);

  const envelopeRef = useRef<DecodedNmrEnvelope | null>(null);
  const cursorPxRef = useRef<{ x: number; y: number } | null>(null);
  const activeTouchesRef = useRef<Map<number, { x: number; y: number }>>(new Map());
  const activePenIdRef = useRef<number | null>(null);
  const lastPenActiveMsRef = useRef<number>(0);
  const pivotPreviewPpmRef = useRef<number | null>(null);
  const pivotDragRef = useRef<{
    pointerId: number;
    pointerType: string;
    origPivotPpm: number;
    currentPpm: number;
    lastEmittedPpm: number;
  } | null>(null);
  const baselineKnotDragRef = useRef<{
    pointerId: number;
    pointerType: string;
    knotIndex: number;
    origKnots: number[];
    currentKnots: number[];
    moved: boolean;
  } | null>(null);
  const lastRightClickActionMsRef = useRef<number>(0);
  const boxZoomDragRef = useRef<{
    pointerId: number;
    pointerType: string;
    startX: number;
    currentX: number;
    mode: "zoom" | "integrate" | "inset";
  } | null>(null);
  const panDragRef = useRef<{
    pointerId: number;
    pointerType: string;
    button: number;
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
    onPivotPpmChange,
    onAddManualPeak,
    onDeleteManualPeak,
    onBaselineKnotsChange,
    onUpdateIntegralBounds,
    onUpdateIntegralBias,
    onAddZoomInset,
    onUpdateZoomInset,
    onRemoveZoomInset,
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
    onPivotPpmChange,
    onAddManualPeak,
    onDeleteManualPeak,
    onBaselineKnotsChange,
    onUpdateIntegralBounds,
    onUpdateIntegralBias,
    onAddZoomInset,
    onUpdateZoomInset,
    onRemoveZoomInset,
  };

  const requestBinaryFrame = useRef<() => void>(() => {});

  useEffect(() => {
    let disposed = false;
    const fetchLatest = async (): Promise<void> => {
      if (disposed) return;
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
        if (disposed) return;
        envelopeRef.current = envelope;
        layer0DirtyRef.current = true;
        setLastIpcMs(ipcMs);
        setLastPayloadBytes(envelope.byteLength);
        if (!assignModeRef.current) {
          setEphemeralIpcTiming(ipcMs, envelope.byteLength);
        }
        callbacksRef.current.onRustFrameTiming?.(ipcMs, envelope.byteLength);
        schedulerRef.current?.markDirty();
      } catch {
        // Ignore transient binary frame errors (e.g. during rapid spectrum switch or unmount)
      } finally {
        inFlightRef.current = false;
        if (!disposed && queuedRequestRef.current) {
          queuedRequestRef.current = false;
          void fetchLatest();
        }
      }
    };

    requestBinaryFrame.current = () => {
      if (!disposed) void fetchLatest();
    };

    void fetchLatest();
    return () => {
      disposed = true;
    };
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
    manualPeaks,
    armedMultipletId,
    highlightedMultipletIds,
    assignedMultipletIds,
    stackMode,
    primaryVisible,
    stackSpacingPct,
    overlayTraces,
    showPredictedShifts,
    predictedShifts,
    deconvOverlay,
    impurityMarkers,
    integralBiases,
    chromatogramOverlay,
    litNmrOverlay,
  ]);

  // Clear stale local integral overrides once host `multiplets` prop updates
  useEffect(() => {
    localIntegralBoundsRef.current.clear();
  }, [multiplets]);

  // Layer-1-only overlays & interactive modes redraw without re-rasterizing Layer 0.
  useEffect(() => {
    schedulerRef.current?.markDirty();
  }, [
    highlightedAtomId,
    pivotPickMode,
    manualPeakMode,
    baselineKnotsPpm,
    baselineSplineMode,
    state.pivotPpm,
    extraInsets,
  ]);

  useEffect(() => {
    const finishSliders = (): void => {
      if (draggingPhaseRef.current && !phaseDragRef.current && !pivotDragRef.current) {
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

    const drawDeconvCurve = (
      ctx: CanvasRenderingContext2D,
      ppmAxis: readonly number[],
      values: readonly number[],
      ppmL: number,
      ppmR: number,
      plotW: number,
      baseY: number,
      yPxPerUnit: number,
      opts: {
        readonly strokeStyle: string;
        readonly lineWidth: number;
        readonly alpha: number;
        readonly dash?: readonly number[];
        readonly fillAlpha?: number;
      },
    ): void => {
      const len = Math.min(ppmAxis.length, values.length);
      if (len < 2) return;
      const span = Math.max(MIN_BOX_ZOOM_SPAN_PPM, ppmL - ppmR);
      const order = detectMonotonicOrder(ppmAxis, len);
      let startIdx = 0;
      let endIdx = len - 1;
      if (order === "desc") {
        const range = binarySearchDescendingRange(ppmAxis, len, ppmL, ppmR);
        startIdx = range.start;
        endIdx = range.end;
      } else if (order === "asc") {
        const range = binarySearchAscendingRange(ppmAxis, len, ppmL, ppmR);
        startIdx = range.start;
        endIdx = range.end;
      }
      const visibleCount = endIdx - startIdx + 1;
      if (visibleCount < 2) return;

      const nCols = Math.max(1, Math.ceil(plotW));
      const useDecimation = order !== "none" && visibleCount > nCols * 2.5;

      const buildPolyline = (): { firstX: number; lastX: number; hasPoints: boolean } => {
        let firstX = PAD_LEFT;
        let lastX = PAD_LEFT;
        let started = false;
        ctx.beginPath();

        if (useDecimation) {
          if (bucketMin.length < nCols) {
            bucketMin = new Float32Array(nCols);
            bucketMax = new Float32Array(nCols);
            bucketHas = new Uint8Array(nCols);
          }
          bucketHas.fill(0, 0, nCols);
          for (let i = startIdx; i <= endIdx; i++) {
            const ppm = ppmAxis[i]!;
            const val = values[i]!;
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
          for (let col = 0; col < nCols; col++) {
            if (bucketHas[col] === 0) continue;
            const x = PAD_LEFT + col + 0.5;
            const yLow = baseY - bucketMin[col]! * yPxPerUnit;
            const yHigh = baseY - bucketMax[col]! * yPxPerUnit;
            if (!started) {
              firstX = x;
              ctx.moveTo(x, yLow);
              ctx.lineTo(x, yHigh);
              started = true;
            } else {
              ctx.lineTo(x, yLow);
              ctx.lineTo(x, yHigh);
            }
            lastX = x;
          }
        } else {
          for (let i = startIdx; i <= endIdx; i++) {
            const ppm = ppmAxis[i]!;
            const val = values[i]!;
            if (!Number.isFinite(ppm) || !Number.isFinite(val)) {
              started = false;
              continue;
            }
            const x = PAD_LEFT + ((ppmL - ppm) / span) * plotW;
            const y = baseY - val * yPxPerUnit;
            if (!started) {
              firstX = x;
              ctx.moveTo(x, y);
              started = true;
            } else {
              ctx.lineTo(x, y);
            }
            lastX = x;
          }
        }
        return { firstX, lastX, hasPoints: started };
      };

      if (opts.fillAlpha && opts.fillAlpha > 0) {
        ctx.save();
        const bounds = buildPolyline();
        if (bounds.hasPoints) {
          ctx.lineTo(bounds.lastX, baseY);
          ctx.lineTo(bounds.firstX, baseY);
          ctx.closePath();
          ctx.fillStyle = opts.strokeStyle;
          ctx.globalAlpha = opts.fillAlpha;
          ctx.fill();
        }
        ctx.restore();
      }

      ctx.save();
      const bounds = buildPolyline();
      if (bounds.hasPoints) {
        ctx.strokeStyle = opts.strokeStyle;
        ctx.lineWidth = opts.lineWidth;
        ctx.lineJoin = "bevel";
        ctx.globalAlpha = opts.alpha;
        if (opts.dash && opts.dash.length > 0) {
          ctx.setLineDash([...opts.dash]);
        }
        ctx.stroke();
      }
      ctx.restore();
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
      const primaryActiveYRange = isStacked
        ? laneH * (hasNegativePeaks ? 0.40 : 0.78) * s.yScale
        : expPlotH * (hasNegativePeaks ? 0.42 : 0.72) * s.yScale;
      plotMetricsRef.current = {
        padTop,
        expPlotBottom,
        expPlotH,
        activeBaselineY,
        activeYRange: primaryActiveYRange,
        hasNegativePeaks,
      };

      ctx.save();
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

      ctx.fillStyle = isPrint ? "#FFFFFF" : pal.paper;
      ctx.fillRect(0, 0, cssW, cssH);

      // Optional 1D Chromatography (UV-DAD 214/254 nm, ELSD) or Chiral HPLC/SFC %ee Mirror Overlay
      const chroma = chromatogramOverlayRef.current;
      const visibleChromaTraces = chroma
        ? chroma.traces.filter(
            (t) =>
              t.visible !== false &&
              t.rtMin.length >= 2 &&
              t.intensities.length >= 2,
          )
        : [];
      if (chroma && visibleChromaTraces.length > 0) {
        integralBoxesRef.current = [];
        integralRegionsRef.current = [];
        peakMarkerHitsRef.current = [];
        impurityPillHitsRef.current = [];
        predictedStickHitsRef.current = [];

        const isMirror = chroma.mode === "chiral_mirror";
        const racemate =
          isMirror &&
          chroma.racemateTrace &&
          chroma.racemateTrace.rtMin.length >= 2 &&
          chroma.racemateTrace.intensities.length >= 2
            ? chroma.racemateTrace
            : null;
        const allChroma = racemate ? [...visibleChromaTraces, racemate] : visibleChromaTraces;

        let minRt = chroma.rtStartMin ?? Infinity;
        let maxRt = chroma.rtEndMin ?? -Infinity;
        if (!Number.isFinite(minRt) || !Number.isFinite(maxRt) || maxRt <= minRt) {
          minRt = Infinity;
          maxRt = -Infinity;
          for (const tr of allChroma) {
            const len = Math.min(tr.rtMin.length, tr.intensities.length);
            for (let i = 0; i < len; i++) {
              const t = tr.rtMin[i]!;
              if (!Number.isFinite(t)) continue;
              if (t < minRt) minRt = t;
              if (t > maxRt) maxRt = t;
            }
          }
          if (!Number.isFinite(minRt) || !Number.isFinite(maxRt) || maxRt <= minRt) {
            minRt = 0;
            maxRt = 20;
          }
        }
        const rtSpan = Math.max(1e-4, maxRt - minRt);
        const rtToX = (rt: number): number => PAD_LEFT + ((rt - minRt) / rtSpan) * plotW;

        const rawRtStep = rtSpan / Math.max(4, Math.floor(plotW / 90));
        const rtMag = 10 ** Math.floor(Math.log10(rawRtStep));
        const rtNorm = rawRtStep / rtMag;
        const niceRtStep =
          rtNorm < 1.5 ? rtMag : rtNorm < 3.5 ? 2 * rtMag : rtNorm < 7.5 ? 5 * rtMag : 10 * rtMag;
        const firstRtTick = Math.ceil(minRt / niceRtStep) * niceRtStep;
        const rtDec = niceRtStep < 0.1 ? 2 : niceRtStep < 1 ? 1 : 0;

        ctx.font = '500 10.5px "JetBrains Mono", monospace';
        ctx.textAlign = "center";
        ctx.textBaseline = "top";
        for (let tick = firstRtTick; tick <= maxRt + 1e-6; tick += niceRtStep) {
          const x = rtToX(tick);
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
          ctx.fillText(tick.toFixed(rtDec), x, axisY + 8);
        }

        ctx.strokeStyle = isPrint ? "#000000" : pal.axis;
        ctx.lineWidth = 1;
        ctx.beginPath();
        ctx.moveTo(PAD_LEFT, axisY);
        ctx.lineTo(cssW - PAD_RIGHT, axisY);
        ctx.stroke();
        ctx.fillStyle = isPrint ? "#000000" : pal.axisLabel;
        ctx.textAlign = "right";
        ctx.fillText(`t_R (${chroma.xUnit ?? "min"})`, cssW - PAD_RIGHT, axisY + 22);

        const useDarkChroma = !isPrint && resolvedTheme === "dark";
        const paletteChroma = useDarkChroma ? OKABE_ITO_DECONV_DARK : OKABE_ITO_DECONV_LIGHT;
        const baseChromaY = isMirror ? padTop + expPlotH * 0.52 : padTop + expPlotH * 0.88;
        const upperH = isMirror ? expPlotH * 0.40 * Math.min(2.2, Math.max(0.4, s.yScale)) : expPlotH * 0.74 * Math.min(2.2, Math.max(0.4, s.yScale));
        const lowerH = expPlotH * 0.38 * Math.min(2.2, Math.max(0.4, s.yScale));

        ctx.save();
        ctx.beginPath();
        ctx.rect(PAD_LEFT, padTop, plotW, expPlotH);
        ctx.clip();

        if (isMirror) {
          ctx.strokeStyle = isPrint ? "#000000" : pal.axis;
          ctx.lineWidth = 1;
          ctx.beginPath();
          ctx.moveTo(PAD_LEFT, baseChromaY);
          ctx.lineTo(cssW - PAD_RIGHT, baseChromaY);
          ctx.stroke();

          if (chroma.chiralEe) {
            const ee = chroma.chiralEe;
            ctx.save();
            ctx.strokeStyle = useDarkChroma ? "rgba(148, 163, 184, 0.42)" : "rgba(71, 85, 105, 0.35)";
            ctx.setLineDash([3, 3]);
            ctx.lineWidth = 1;
            for (const ert of [ee.e1RtMin, ee.e2RtMin]) {
              const ex = rtToX(ert);
              if (ex >= PAD_LEFT && ex <= cssW - PAD_RIGHT) {
                ctx.beginPath();
                ctx.moveTo(ex, padTop + 8);
                ctx.lineTo(ex, expPlotBottom - 6);
                ctx.stroke();
              }
            }
            ctx.restore();
          }
        }

        const drawChromaTrace = (
          tr: ChromatogramChannelTrace,
          color: string,
          direction: 1 | -1,
          ampH: number,
          fillAlpha: number,
        ): void => {
          const len = Math.min(tr.rtMin.length, tr.intensities.length);
          if (len < 2) return;
          let maxAbs = 0;
          for (let i = 0; i < len; i++) {
            const v = tr.intensities[i]!;
            if (Number.isFinite(v) && Math.abs(v) > maxAbs) maxAbs = Math.abs(v);
          }
          if (!(maxAbs > 0)) return;
          const yScalePx = ampH / maxAbs;

          if (fillAlpha > 0) {
            ctx.save();
            ctx.beginPath();
            ctx.moveTo(rtToX(tr.rtMin[0]!), baseChromaY);
            for (let i = 0; i < len; i++) {
              const rt = tr.rtMin[i]!;
              const v = tr.intensities[i]!;
              if (!Number.isFinite(rt) || !Number.isFinite(v)) continue;
              ctx.lineTo(rtToX(rt), baseChromaY - direction * v * yScalePx);
            }
            ctx.lineTo(rtToX(tr.rtMin[len - 1]!), baseChromaY);
            ctx.closePath();
            ctx.fillStyle = color;
            ctx.globalAlpha = fillAlpha;
            ctx.fill();
            ctx.restore();
          }

          ctx.save();
          ctx.strokeStyle = isPrint ? "#000000" : color;
          ctx.lineWidth = isPrint ? 1.0 : 1.45;
          ctx.lineJoin = "round";
          ctx.beginPath();
          let started = false;
          for (let i = 0; i < len; i++) {
            const rt = tr.rtMin[i]!;
            const v = tr.intensities[i]!;
            if (!Number.isFinite(rt) || !Number.isFinite(v)) {
              started = false;
              continue;
            }
            const x = rtToX(rt);
            const y = baseChromaY - direction * v * yScalePx;
            if (!started) {
              ctx.moveTo(x, y);
              started = true;
            } else {
              ctx.lineTo(x, y);
            }
          }
          ctx.stroke();
          ctx.restore();

          // Peak apex ticks & area% annotations
          if (tr.peaks && tr.peaks.length > 0) {
            ctx.save();
            ctx.font = '600 9.2px "JetBrains Mono", monospace';
            ctx.textAlign = "center";
            ctx.textBaseline = direction === 1 ? "bottom" : "top";
            for (const pk of tr.peaks) {
              if (!Number.isFinite(pk.rtMin)) continue;
              const px = rtToX(pk.rtMin);
              if (px < PAD_LEFT + 4 || px > cssW - PAD_RIGHT - 4) continue;
              // Sample nearest intensity for apex height
              let apexVal = 0;
              let bestDt = Infinity;
              for (let i = 0; i < len; i++) {
                const dt = Math.abs(tr.rtMin[i]! - pk.rtMin);
                if (dt < bestDt) {
                  bestDt = dt;
                  apexVal = tr.intensities[i] ?? 0;
                }
              }
              const py = baseChromaY - direction * apexVal * yScalePx;
              const lbl =
                pk.label ??
                (pk.enantiomer
                  ? `E${pk.enantiomer} ${pk.rtMin.toFixed(2)}m${pk.areaPct !== undefined ? ` (${pk.areaPct.toFixed(1)}%)` : ""}`
                  : `${pk.rtMin.toFixed(2)}m${pk.areaPct !== undefined ? ` · ${pk.areaPct.toFixed(1)}%` : ""}`);
              ctx.fillStyle = isPrint ? "#000000" : color;
              const labelY =
                direction === 1
                  ? Math.max(padTop + 14, py - 5)
                  : Math.min(expPlotBottom - 14, py + 5);
              ctx.fillText(lbl, px, labelY);
            }
            ctx.restore();
          }
        };

        for (let idx = 0; idx < visibleChromaTraces.length; idx++) {
          const tr = visibleChromaTraces[idx]!;
          const col = resolveOverlayColor(
            tr.color ?? paletteChroma[idx % paletteChroma.length]!,
            useDarkChroma,
          );
          drawChromaTrace(tr, col, 1, upperH, isMirror ? 0.14 : 0.08);
        }

        if (racemate) {
          const racCol = resolveOverlayColor(
            racemate.color ?? (useDarkChroma ? "#f87171" : "#b91c1c"),
            useDarkChroma,
          );
          drawChromaTrace(racemate, racCol, -1, lowerH, 0.12);
          ctx.save();
          ctx.fillStyle = racCol;
          ctx.font = '600 9px "JetBrains Mono", monospace';
          ctx.textAlign = "left";
          ctx.textBaseline = "bottom";
          ctx.fillText(`▾ Racemate (${racemate.label})`, PAD_LEFT + 6, expPlotBottom - 4);
          ctx.restore();
        }

        ctx.restore();

        // Top-right Chiral %ee summary card OR UV-DAD/ELSD channel legend
        if (isMirror && chroma.chiralEe) {
          const ee = chroma.chiralEe;
          const certTag = ee.certified ? " · Certified" : "";
          const line1 = `${ee.eePct.toFixed(1)}% ee · er ${ee.erText}${certTag}`;
          const line2Parts = [`E1 ${ee.e1Pct.toFixed(1)}% (${ee.e1RtMin.toFixed(2)}m)`, `E2 ${ee.e2Pct.toFixed(1)}% (${ee.e2RtMin.toFixed(2)}m)`];
          if (ee.resolutionRs != null && Number.isFinite(ee.resolutionRs)) {
            line2Parts.push(`Rs ${ee.resolutionRs.toFixed(2)}`);
          }
          const line2 = line2Parts.join(" · ");
          const line3 = [ee.conventionBadge, ee.columnName, ee.mobilePhase].filter(Boolean).join(" · ");
          const lines = line3 ? [line1, line2, line3] : [line1, line2];
          const maxLen = Math.max(...lines.map((l) => l.length));
          const cardW = Math.min(Math.floor(plotW * 0.56), Math.max(154, Math.ceil(maxLen * 5.8 + 20)));
          const cardH = 12 + lines.length * 14;
          const cardX = cssW - PAD_RIGHT - cardW - 6;
          const cardY = padTop + 6;
          ctx.save();
          traceRoundedRectPath(ctx, cardX, cardY, cardW, cardH, 6);
          ctx.fillStyle = isPrint
            ? "rgba(255,255,255,0.96)"
            : useDarkChroma
              ? "rgba(16, 18, 24, 0.88)"
              : "rgba(255, 255, 255, 0.92)";
          ctx.fill();
          ctx.strokeStyle = isPrint ? "#000000" : pal.selection;
          ctx.lineWidth = 1;
          ctx.stroke();
          ctx.textAlign = "left";
          ctx.textBaseline = "middle";
          ctx.font = '700 10.5px "JetBrains Mono", monospace';
          ctx.fillStyle = isPrint ? "#000000" : pal.selection;
          ctx.fillText(line1, cardX + 9, cardY + 13);
          ctx.font = '500 9px "JetBrains Mono", monospace';
          ctx.fillStyle = isPrint ? "#111111" : pal.ink;
          ctx.fillText(line2, cardX + 9, cardY + 27);
          if (line3) {
            ctx.fillStyle = isPrint ? "#444444" : pal.axisLabel;
            ctx.fillText(truncateLabel(line3, 44), cardX + 9, cardY + 41);
          }
          ctx.restore();
        } else {
          const entries = visibleChromaTraces.map((tr, i) => ({
            label:
              tr.wavelengthNm != null
                ? `${tr.detector} ${tr.wavelengthNm} nm`
                : `${tr.detector} · ${truncateLabel(tr.label, 16)}`,
            color: resolveOverlayColor(
              tr.color ?? paletteChroma[i % paletteChroma.length]!,
              useDarkChroma,
            ),
          }));
          const rowH = 14;
          const maxLen = Math.max(10, ...entries.map((e) => e.label.length));
          const cardW = Math.min(Math.floor(plotW * 0.44), Math.ceil(maxLen * 5.8 + 26));
          const cardH = 10 + entries.length * rowH;
          const cardX = cssW - PAD_RIGHT - cardW - 6;
          const cardY = padTop + 6;
          ctx.save();
          traceRoundedRectPath(ctx, cardX, cardY, cardW, cardH, 5);
          ctx.fillStyle = isPrint
            ? "rgba(255,255,255,0.94)"
            : useDarkChroma
              ? "rgba(16, 18, 24, 0.86)"
              : "rgba(255, 255, 255, 0.90)";
          ctx.fill();
          ctx.strokeStyle = isPrint
            ? "rgba(0,0,0,0.2)"
            : useDarkChroma
              ? "rgba(236,238,242,0.16)"
              : "rgba(17,18,20,0.14)";
          ctx.lineWidth = 1;
          ctx.stroke();
          ctx.font = '600 9.5px "JetBrains Mono", monospace';
          ctx.textAlign = "left";
          ctx.textBaseline = "middle";
          entries.forEach((ent, idx) => {
            const ry = cardY + 5 + idx * rowH + rowH * 0.5;
            ctx.fillStyle = ent.color;
            ctx.fillRect(cardX + 7, ry - 1.5, 9, 3);
            ctx.fillStyle = isPrint ? "#111111" : pal.ink;
            ctx.fillText(ent.label, cardX + 20, ry);
          });
          ctx.restore();
        }

        ctx.restore();
        layer0DirtyRef.current = false;
        return;
      }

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

      // Draw multiplet bands, peak ticks, brackets & true numerical cumulative integral curves
      const isProton = isProtonSpectrum(s.nucleus);
      const boxes: IntegralBadgeBox[] = [];
      const regionHits: IntegralRegionHit[] = [];
      const peakHits: PeakMarkerHit[] = [];
      if (mults.length > 0 && !isPrint) {
        const armedId = armedMultipletRef.current;
        const hlSet = highlightedMultipletsRef.current;
        const assignedSet = assignedMultipletsRef.current;
        const visible = mults
          .map((m) => {
            const boundOverride = localIntegralBoundsRef.current.get(m.id);
            const effHigh = boundOverride ? Math.max(boundOverride.ppmHigh, boundOverride.ppmLow) : Math.max(m.ppm_high, m.ppm_low);
            const effLow = boundOverride ? Math.min(boundOverride.ppmHigh, boundOverride.ppmLow) : Math.min(m.ppm_high, m.ppm_low);
            const xHi = ppmToX(effHigh, cssW, ppmL, ppmR);
            const xLo = ppmToX(effLow, cssW, ppmL, ppmR);
            const xMin = Math.max(PAD_LEFT, Math.min(xHi, xLo));
            const xMax = Math.min(cssW - PAD_RIGHT, Math.max(xHi, xLo));
            const xMid = ppmToX(0.5 * (effHigh + effLow), cssW, ppmL, ppmR);
            return { m, effHigh, effLow, xMin, xMax, xMid };
          })
          .filter((item) => item.xMax >= PAD_LEFT && item.xMin <= cssW - PAD_RIGHT)
          .sort((a, b) => a.xMid - b.xMid);

        const topRowEndX = [-Infinity, -Infinity, -Infinity];
        const badgeRowEndX = [-Infinity, -Infinity];
        const minLabelGap = 4;

        for (const { m, effHigh, effLow, xMin, xMax, xMid } of visible) {
          const isArmed = armedId === m.id;
          const isHl = hlSet?.has(m.id) ?? false;
          const isAssigned = assignedSet?.has(m.id) ?? false;
          const bandW = Math.max(6, xMax - xMin);
          const displayLabel = multipletDisplayLabel(m);
          const rawNormH = multipletNormalizedH(m);
          const biasState =
            localIntegralBiasesRef.current.get(m.id) ??
            integralBiasesRef.current?.[m.id] ?? { bias: 0, slope: 0 };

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
          peakHits.push({
            id: m.id,
            ppm: m.ppm_center,
            x: xMid,
            labelX,
            labelY,
            labelW,
          });

          if (!isProton) continue;

          // True numerical cumulative integral curve from actual spectral samples with chord + bias/slope baseline subtraction
          const stepHVal = rawNormH ?? 1.0;
          const stepBaseY = Math.min(expPlotBottom - 18, activeBaselineY + 6);
          const stepMaxH = isStacked ? Math.min(26, Math.max(10, laneH * 0.36)) : Math.min(48, Math.max(16, expPlotH * 0.22));
          const stepH = Math.min(stepMaxH, Math.max(10, stepHVal * 9));
          const cumSamples = computeTrueCumulativeIntegral(
            env,
            effHigh,
            effLow,
            biasState.bias,
            biasState.slope,
          );
          const integralStroke = isArmed || isHl ? pal.selection : "#0f766e";
          ctx.strokeStyle = integralStroke;
          ctx.lineWidth = 1.35;
          ctx.lineJoin = "round";
          ctx.beginPath();
          if (cumSamples.length >= 2) {
            for (let si = 0; si < cumSamples.length; si++) {
              const pt = cumSamples[si]!;
              const sx = Math.max(PAD_LEFT, Math.min(cssW - PAD_RIGHT, ppmToX(pt.ppm, cssW, ppmL, ppmR)));
              const sy = Math.max(padTop + 6, Math.min(expPlotBottom - 4, stepBaseY - pt.frac * stepH));
              if (si === 0) ctx.moveTo(sx, sy);
              else ctx.lineTo(sx, sy);
            }
          } else {
            ctx.moveTo(xMin, stepBaseY);
            ctx.lineTo(xMax, stepBaseY - stepH);
          }
          ctx.stroke();

          // Subtle top tilt handle anchor at curve midpoint (interactive on Layer 1)
          const midSample =
            cumSamples.length > 0 ? cumSamples[cumSamples.length >> 1]! : { ppm: 0.5 * (effHigh + effLow), frac: 0.5 };
          const topHandleX = Math.max(PAD_LEFT + 3, Math.min(cssW - PAD_RIGHT - 3, ppmToX(midSample.ppm, cssW, ppmL, ppmR)));
          const topHandleY = Math.max(padTop + 8, Math.min(expPlotBottom - 20, stepBaseY - midSample.frac * stepH));

          // Multiplet bracket with left/right edge drag handles & clickable H-count badge
          const bracketY = expPlotBottom - 16;
          ctx.strokeStyle = integralStroke;
          ctx.lineWidth = 1.2;
          ctx.beginPath();
          ctx.moveTo(xMin, bracketY - 4);
          ctx.lineTo(xMin, bracketY);
          ctx.lineTo(xMax, bracketY);
          ctx.lineTo(xMax, bracketY - 4);
          ctx.stroke();

          // Subtle draggable left/right bound grip ticks
          ctx.fillStyle = integralStroke;
          ctx.fillRect(xMin - 1.5, bracketY - 4.5, 3, 5);
          ctx.fillRect(xMax - 1.5, bracketY - 4.5, 3, 5);

          regionHits.push({
            id: m.id,
            label: displayLabel,
            ppmHigh: effHigh,
            ppmLow: effLow,
            xMin,
            xMax,
            bracketY,
            stepBaseY,
            stepH,
            topHandleX,
            topHandleY,
            bias: biasState.bias,
            slope: biasState.slope,
          });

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
      integralRegionsRef.current = regionHits;
      // Render manually picked peak ticks & register hit targets so Shift+click / right-click can delete them
      const manPeaks = manualPeaksRef.current;
      if (manPeaks && manPeaks.length > 0) {
        const visibleManual = manPeaks
          .filter((pk) => Number.isFinite(pk.ppm))
          .map((pk) => ({ pk, x: ppmToX(pk.ppm, cssW, ppmL, ppmR) }))
          .filter((item) => item.x >= PAD_LEFT && item.x <= cssW - PAD_RIGHT)
          .sort((a, b) => a.x - b.x);
        const manualRowEndX = [-Infinity, -Infinity];
        const manualColor = isPrint ? "#000000" : pal.accent;
        const baseLabelTop = padTop + (mults.length > 0 && !isPrint ? 42 : 2);

        ctx.save();
        ctx.font = '600 9.5px "JetBrains Mono", monospace';
        ctx.textAlign = "center";
        ctx.textBaseline = "top";

        for (const { pk, x } of visibleManual) {
          const ppmText = pk.ppm.toFixed(2);
          const labelW = Math.ceil(ppmText.length * 6.0 + 8);
          const halfW = labelW * 0.5;
          let labelX = Math.max(PAD_LEFT + halfW, Math.min(cssW - PAD_RIGHT - halfW, x));
          let chosenRow = -1;
          for (let r = 0; r < manualRowEndX.length; r++) {
            if (labelX - halfW >= manualRowEndX[r]! + 4) {
              chosenRow = r;
              break;
            }
          }
          if (chosenRow === -1) {
            chosenRow = manualRowEndX[1]! < manualRowEndX[0]! ? 1 : 0;
            labelX = Math.min(
              cssW - PAD_RIGHT - halfW,
              Math.max(labelX, manualRowEndX[chosenRow]! + 4 + halfW),
            );
          }
          manualRowEndX[chosenRow] = labelX + halfW;
          const labelY = baseLabelTop + chosenRow * 12;

          ctx.strokeStyle = manualColor;
          ctx.lineWidth = 1.25;
          ctx.beginPath();
          ctx.moveTo(labelX, labelY + 11);
          ctx.lineTo(x, labelY + 20);
          ctx.stroke();

          const py = labelY + 21;
          ctx.fillStyle = manualColor;
          ctx.beginPath();
          ctx.moveTo(x, py - 2.5);
          ctx.lineTo(x + 2.5, py);
          ctx.lineTo(x, py + 2.5);
          ctx.lineTo(x - 2.5, py);
          ctx.closePath();
          ctx.fill();

          ctx.fillText(ppmText, labelX, labelY);
          peakHits.push({
            id: pk.id,
            ppm: pk.ppm,
            x,
            labelX,
            labelY,
            labelW,
          });
        }
        ctx.restore();
      }

      integralBoxesRef.current = boxes;
      peakMarkerHitsRef.current = peakHits;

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

      // Voigt / Lorentzian Deconvolution Overlay (Okabe-Ito components + fit sum + optional residual)
      const deconv = deconvOverlayRef.current;
      if (deconv && deconv.ppmAxis.length >= 2) {
        let fallbackDeconvMax = computeTraceAmplitudeStats(deconv.sumCurve).maxAbs;
        if (deconv.sumCurve.length === 0) {
          for (let ci = 0; ci < deconv.components.length; ci++) {
            const cMax = computeTraceAmplitudeStats(deconv.components[ci]!.curve).maxAbs;
            if (cMax > fallbackDeconvMax) fallbackDeconvMax = cMax;
          }
        }
        const deconvMaxAbs =
          env && env.numBins > 0
            ? Math.max(1e-6, Math.abs(env.yMax), Math.abs(env.yMin))
            : fallbackDeconvMax;
        const deconvYPxPerUnit = primaryActiveYRange / deconvMaxAbs;
        const compPalette = useDarkOverlay ? OKABE_ITO_DECONV_DARK : OKABE_ITO_DECONV_LIGHT;

        // 1. Optional residual curve near baseline
        if (deconv.residualCurve && deconv.residualCurve.length >= 2) {
          drawDeconvCurve(
            ctx,
            deconv.ppmAxis,
            deconv.residualCurve,
            ppmL,
            ppmR,
            plotW,
            activeBaselineY,
            deconvYPxPerUnit,
            {
              strokeStyle: isPrint
                ? "rgba(0, 0, 0, 0.45)"
                : useDarkOverlay
                  ? "rgba(148, 163, 184, 0.72)"
                  : "rgba(100, 116, 139, 0.72)",
              lineWidth: 1.0,
              alpha: 0.78,
              dash: [2, 2],
            },
          );
        }

        // 2. Individual Voigt/Lorentzian component peaks (translucent Okabe-Ito fill + dashed stroke)
        for (let ci = 0; ci < deconv.components.length; ci++) {
          const comp = deconv.components[ci]!;
          if (comp.curve.length < 2) continue;
          const compColor = isPrint ? "#333333" : compPalette[ci % compPalette.length]!;
          drawDeconvCurve(
            ctx,
            deconv.ppmAxis,
            comp.curve,
            ppmL,
            ppmR,
            plotW,
            activeBaselineY,
            deconvYPxPerUnit,
            {
              strokeStyle: compColor,
              lineWidth: isPrint ? 0.9 : 1.25,
              alpha: isPrint ? 0.75 : 0.84,
              dash: [4, 3],
              fillAlpha: isPrint ? 0.06 : useDarkOverlay ? 0.16 : 0.12,
            },
          );

          // Subtle center tick beneath baseline at component centerPpm
          if (Number.isFinite(comp.centerPpm)) {
            const cx = ppmToX(comp.centerPpm, cssW, ppmL, ppmR);
            if (cx >= PAD_LEFT && cx <= cssW - PAD_RIGHT) {
              ctx.save();
              ctx.strokeStyle = compColor;
              ctx.globalAlpha = 0.85;
              ctx.lineWidth = 1.25;
              ctx.beginPath();
              ctx.moveTo(cx, activeBaselineY);
              ctx.lineTo(cx, Math.min(expPlotBottom - 1, activeBaselineY + 4));
              ctx.stroke();
              ctx.restore();
            }
          }
        }

        // 3. Total fit sum curve
        if (deconv.sumCurve.length >= 2) {
          drawDeconvCurve(
            ctx,
            deconv.ppmAxis,
            deconv.sumCurve,
            ppmL,
            ppmR,
            plotW,
            activeBaselineY,
            deconvYPxPerUnit,
            {
              strokeStyle: isPrint ? "#000000" : "#D55E00",
              lineWidth: isPrint ? 1.1 : 1.5,
              alpha: 0.92,
            },
          );
        }
      }

      ctx.restore();

      // Compact deconvolution micro-legend (upper-left inside plot, below multiplet labels)
      if (deconv && deconv.ppmAxis.length >= 2 && !isPrint) {
        const nComp = deconv.components.length;
        const hasRes = Boolean(deconv.residualCurve && deconv.residualCurve.length >= 2);
        const legendText = hasRes
          ? `Voigt fit · ${nComp} ${nComp === 1 ? "peak" : "peaks"} + residual`
          : `Voigt fit · ${nComp} ${nComp === 1 ? "peak" : "peaks"}`;
        const chipW = Math.min(Math.floor(plotW * 0.45), Math.ceil(legendText.length * 5.7 + 22));
        const chipH = 16;
        const chipX = PAD_LEFT + 6;
        const chipY = padTop + (mults.length > 0 ? 38 : 6);
        ctx.save();
        traceRoundedRectPath(ctx, chipX, chipY, chipW, chipH, 4);
        ctx.fillStyle =
          resolvedTheme === "dark" ? "rgba(16, 18, 24, 0.84)" : "rgba(255, 255, 255, 0.88)";
        ctx.fill();
        ctx.strokeStyle =
          resolvedTheme === "dark" ? "rgba(236, 238, 242, 0.14)" : "rgba(17, 18, 20, 0.12)";
        ctx.lineWidth = 1;
        ctx.stroke();
        ctx.fillStyle = "#D55E00";
        ctx.fillRect(chipX + 6, chipY + 6.5, 8, 3);
        ctx.fillStyle = pal.ink;
        ctx.font = '600 9px "JetBrains Mono", monospace';
        ctx.textAlign = "left";
        ctx.textBaseline = "middle";
        ctx.fillText(legendText, chipX + 18, chipY + chipH * 0.5);
        ctx.restore();
      }

      // Fulmer Trace Impurity Badges (subtle non-overlapping muted amber/gray pills above impurity peaks)
      const impurityHits: ImpurityPillHit[] = [];
      const rawImpurities = impurityMarkersRef.current;
      if (!isPrint && rawImpurities && rawImpurities.length > 0) {
        const isDark = resolvedTheme === "dark";
        const envMaxAbs = env ? Math.max(1e-6, Math.abs(env.yMax), Math.abs(env.yMin)) : 1;
        const visibleImpurities = rawImpurities
          .filter((m) => Number.isFinite(m.ppm))
          .map((m) => ({ m, x: ppmToX(m.ppm, cssW, ppmL, ppmR) }))
          .filter((item) => item.x >= PAD_LEFT + 2 && item.x <= cssW - PAD_RIGHT - 2)
          .sort((a, b) => a.x - b.x);

        const pillH = 14;
        const minTopY = padTop + (mults.length > 0 ? 40 : 6);
        const maxBottomY = Math.max(minTopY + pillH, activeBaselineY - 12);
        const placedRects: Array<{ x1: number; y1: number; x2: number; y2: number }> = [];

        const overlapsAny = (x1: number, y1: number, x2: number, y2: number): boolean => {
          for (let r = 0; r < placedRects.length; r++) {
            const box = placedRects[r]!;
            if (x1 < box.x2 + 4 && x2 + 4 > box.x1 && y1 < box.y2 + 3 && y2 + 3 > box.y1) {
              return true;
            }
          }
          return false;
        };

        ctx.save();
        ctx.font = '600 8.8px "JetBrains Mono", monospace';
        ctx.textAlign = "center";
        ctx.textBaseline = "middle";

        for (let i = 0; i < visibleImpurities.length; i++) {
          const { m, x } = visibleImpurities[i]!;
          const peakVal = sampleEnvelopeLocalPeakValue(env, m.ppm, 4);
          const rawPeakY = activeBaselineY - peakVal * (primaryActiveYRange / envMaxAbs);
          const anchorY = Math.max(minTopY + 10, Math.min(activeBaselineY, rawPeakY));

          const displayTag = truncateLabel(m.label || m.compound, 16);
          const pillW = Math.max(26, Math.ceil(displayTag.length * 5.4 + 10));
          let px = Math.max(PAD_LEFT + 2, Math.min(cssW - PAD_RIGHT - pillW - 2, x - pillW * 0.5));
          let py = Math.max(minTopY, Math.min(maxBottomY - pillH, anchorY - pillH - 8));

          // Resolve collisions by stepping upward first, then downward, then horizontal nudge
          let attempts = 0;
          while (overlapsAny(px, py, px + pillW, py + pillH) && attempts < 8) {
            if (py - (pillH + 3) >= minTopY) {
              py -= pillH + 3;
            } else {
              break;
            }
            attempts++;
          }
          if (overlapsAny(px, py, px + pillW, py + pillH)) {
            let downY = Math.min(maxBottomY - pillH, anchorY - pillH - 8);
            for (let step = 1; step <= 6; step++) {
              const candY = downY + step * (pillH + 3);
              if (candY + pillH <= maxBottomY && !overlapsAny(px, candY, px + pillW, candY + pillH)) {
                py = candY;
                break;
              }
            }
          }
          if (overlapsAny(px, py, px + pillW, py + pillH)) {
            const offsets = [16, -16, 30, -30];
            for (let oi = 0; oi < offsets.length; oi++) {
              const candX = Math.max(
                PAD_LEFT + 2,
                Math.min(cssW - PAD_RIGHT - pillW - 2, px + offsets[oi]!),
              );
              if (!overlapsAny(candX, py, candX + pillW, py + pillH)) {
                px = candX;
                break;
              }
            }
          }

          placedRects.push({ x1: px, y1: py, x2: px + pillW, y2: py + pillH });

          const confNorm = Number.isFinite(m.confidence)
            ? m.confidence > 1
              ? Math.min(1, m.confidence / 100)
              : Math.max(0, m.confidence)
            : 1;
          const highConf = confNorm >= 0.65;
          const leaderColor = isDark
            ? highConf
              ? "rgba(217, 170, 92, 0.36)"
              : "rgba(156, 163, 175, 0.28)"
            : highConf
              ? "rgba(161, 114, 48, 0.38)"
              : "rgba(107, 114, 128, 0.32)";
          const pillFill = isDark
            ? highConf
              ? "rgba(42, 36, 26, 0.88)"
              : "rgba(32, 34, 40, 0.86)"
            : highConf
              ? "rgba(250, 245, 235, 0.92)"
              : "rgba(243, 244, 246, 0.90)";
          const pillStroke = isDark
            ? highConf
              ? "rgba(217, 170, 92, 0.42)"
              : "rgba(156, 163, 175, 0.32)"
            : highConf
              ? "rgba(180, 128, 56, 0.44)"
              : "rgba(120, 126, 136, 0.36)";
          const pillText = isDark
            ? highConf
              ? "#d8bc86"
              : "#a5acb8"
            : highConf
              ? "#7a5824"
              : "#5c626e";

          // Subtle dashed vertical leader down to impurity peak
          if (anchorY > py + pillH + 1) {
            ctx.save();
            ctx.strokeStyle = leaderColor;
            ctx.lineWidth = 0.95;
            ctx.setLineDash([2, 2]);
            ctx.beginPath();
            ctx.moveTo(px + pillW * 0.5, py + pillH);
            ctx.lineTo(x, anchorY);
            ctx.stroke();
            ctx.restore();
          }

          ctx.fillStyle = pillStroke;
          ctx.beginPath();
          ctx.arc(x, anchorY, 2, 0, Math.PI * 2);
          ctx.fill();

          traceRoundedRectPath(ctx, px, py, pillW, pillH, 3.5);
          ctx.fillStyle = pillFill;
          ctx.fill();
          ctx.strokeStyle = pillStroke;
          ctx.lineWidth = 0.9;
          ctx.stroke();

          ctx.fillStyle = pillText;
          ctx.fillText(displayTag, px + pillW * 0.5, py + pillH * 0.5 + 0.5);

          impurityHits.push({
            marker: m,
            x: px,
            y: py,
            w: pillW,
            h: pillH,
            anchorX: x,
            anchorY,
          });
        }
        ctx.restore();
      }
      impurityPillHitsRef.current = impurityHits;
      if (
        hoveredImpurityIdxRef.current !== null &&
        hoveredImpurityIdxRef.current >= impurityHits.length
      ) {
        hoveredImpurityIdxRef.current = null;
      }

      // Open Literature Reference ¹H / ¹³C NMR Stick Overlay (dashed vertical markers)
      const litHits: Array<{ peak: LitNmrPeakDto; x: number; topY: number; bottomY: number }> = [];
      const activeLitOverlay = litNmrOverlayRef.current;
      if (activeLitOverlay && activeLitOverlay.peaks.length > 0) {
        const isDarkLit = resolvedTheme === "dark";
        const stickColor = isPrint
          ? "rgba(0, 0, 0, 0.55)"
          : isDarkLit
            ? "rgba(45, 212, 191, 0.85)"
            : "rgba(13, 148, 136, 0.85)";
        const topStickY = padTop + (mults.length > 0 && !isPrint ? 34 : 10);
        const maxInt = activeLitOverlay.peaks.reduce(
          (acc, p) => Math.max(acc, p.integration && p.integration > 0 ? p.integration : 1),
          1,
        );
        ctx.save();
        ctx.strokeStyle = stickColor;
        ctx.fillStyle = stickColor;
        ctx.lineWidth = isPrint ? 0.9 : 1.3;
        ctx.font = '600 8.5px "JetBrains Mono", monospace';
        ctx.textAlign = "center";
        ctx.textBaseline = "bottom";

        for (const pk of activeLitOverlay.peaks) {
          if (!Number.isFinite(pk.ppm)) continue;
          const x = ppmToX(pk.ppm, cssW, ppmL, ppmR);
          if (x < PAD_LEFT || x > cssW - PAD_RIGHT) continue;
          const relH = pk.integration && pk.integration > 0
            ? Math.max(0.32, Math.min(1.0, pk.integration / maxInt))
            : 0.72;
          const stickSpan = Math.max(24, (activeBaselineY - topStickY) * 0.62 * relH);
          const peakTopY = Math.max(topStickY, activeBaselineY - stickSpan);

          ctx.save();
          ctx.setLineDash([4, 3]);
          ctx.beginPath();
          ctx.moveTo(x, activeBaselineY);
          ctx.lineTo(x, peakTopY);
          ctx.stroke();
          ctx.restore();

          ctx.beginPath();
          ctx.moveTo(x, peakTopY - 3);
          ctx.lineTo(x + 3, peakTopY);
          ctx.lineTo(x, peakTopY + 3);
          ctx.lineTo(x - 3, peakTopY);
          ctx.closePath();
          ctx.fill();

          if (!isPrint) {
            const lbl = pk.multiplicity ? `${pk.ppm.toFixed(2)} ${pk.multiplicity}` : pk.ppm.toFixed(2);
            ctx.fillText(lbl, x, peakTopY - 4);
          }

          litHits.push({ peak: pk, x, topY: peakTopY - 8, bottomY: activeBaselineY });
        }
        ctx.restore();
      }
      litPeakHitsRef.current = litHits;
      if (hoveredLitPeakIdxRef.current !== null && hoveredLitPeakIdxRef.current >= litHits.length) {
        hoveredLitPeakIdxRef.current = null;
      }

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

      const metrics = plotMetricsRef.current;
      const isDark = resolvedTheme === "dark";

      // Manual Spline Baseline Curve & Draggable Diamond Anchors (Layer 1 for 120fps dragging)
      const activeBaselineKnots = baselineKnotDragRef.current
        ? baselineKnotDragRef.current.currentKnots
        : baselineKnotsPpmRef.current;
      if (!isPrint && activeBaselineKnots && activeBaselineKnots.length > 0) {
        const splineEditing = !assignModeRef.current && baselineSplineModeRef.current;
        const envMaxAbs = env ? Math.max(1e-6, Math.abs(env.yMax), Math.abs(env.yMin)) : 1;
        const knotPts: BaselineKnotPoint[] = [];
        for (let i = 0; i < activeBaselineKnots.length; i++) {
          const ppmVal = activeBaselineKnots[i];
          if (ppmVal === undefined || !Number.isFinite(ppmVal)) continue;
          const kx = ppmToX(ppmVal, cssW, ppmL, ppmR);
          const baseVal = sampleEnvelopeBaselineValue(env, ppmVal);
          const rawKy = metrics.activeBaselineY - baseVal * (metrics.activeYRange / envMaxAbs);
          const ky = Math.max(metrics.padTop + 8, Math.min(metrics.expPlotBottom - 8, rawKy));
          knotPts.push({ origIdx: i, ppm: ppmVal, x: kx, y: ky });
        }
        knotPts.sort((a, b) => a.x - b.x);

        const knotColor = isDark ? "#2dd4bf" : "#009E73";
        if (knotPts.length >= 2) {
          ctx.save();
          ctx.beginPath();
          ctx.rect(PAD_LEFT, metrics.padTop, plotW, metrics.expPlotH);
          ctx.clip();
          ctx.strokeStyle = knotColor;
          ctx.lineWidth = splineEditing ? 1.75 : 1.25;
          ctx.globalAlpha = splineEditing ? 0.88 : 0.62;
          if (!splineEditing) ctx.setLineDash([5, 3]);
          drawMonotoneCubicSpline(ctx, knotPts);
          ctx.restore();
        }

        const draggedIdx = baselineKnotDragRef.current?.knotIndex ?? null;
        const hoveredIdx = hoveredBaselineKnotRef.current;
        for (let i = 0; i < knotPts.length; i++) {
          const kp = knotPts[i]!;
          if (kp.x < PAD_LEFT - 6 || kp.x > cssW - PAD_RIGHT + 6) continue;
          const isDragged = draggedIdx === kp.origIdx;
          const isHovered = splineEditing && hoveredIdx === kp.origIdx;
          const isDeletePreview = isHovered && shiftHeldRef.current && !isDragged;
          const r = isDragged || isHovered ? 6.5 : splineEditing ? 5.2 : 4.0;
          const strokeCol = isDeletePreview
            ? pal.danger
            : isDragged
              ? pal.selection
              : knotColor;

          ctx.save();
          if (isDragged || isHovered) {
            ctx.beginPath();
            ctx.arc(kp.x, kp.y, r + 4.5, 0, Math.PI * 2);
            ctx.fillStyle = isDeletePreview
              ? pal.dangerSoft
              : isDark
                ? "rgba(45, 212, 191, 0.22)"
                : "rgba(0, 158, 115, 0.18)";
            ctx.fill();
          }

          ctx.beginPath();
          ctx.moveTo(kp.x, kp.y - r);
          ctx.lineTo(kp.x + r, kp.y);
          ctx.lineTo(kp.x, kp.y + r);
          ctx.lineTo(kp.x - r, kp.y);
          ctx.closePath();
          ctx.fillStyle = isDragged || isHovered ? strokeCol : pal.paper;
          ctx.globalAlpha = splineEditing || isDragged ? 0.96 : 0.72;
          ctx.fill();
          ctx.strokeStyle = isDragged || isHovered ? pal.paper : strokeCol;
          ctx.lineWidth = isDragged || isHovered ? 1.5 : 1.4;
          ctx.stroke();

          if (isDragged || isHovered) {
            const label = isDeletePreview
              ? `Remove knot ${kp.ppm.toFixed(2)} ppm`
              : `Knot δ ${kp.ppm.toFixed(2)} ppm`;
            const pw = Math.ceil(label.length * 5.8 + 12);
            const ph = 16;
            const px = Math.max(PAD_LEFT + 2, Math.min(cssW - PAD_RIGHT - pw - 2, kp.x - pw * 0.5));
            const py = Math.max(metrics.padTop + 2, kp.y - r - ph - 5);
            traceRoundedRectPath(ctx, px, py, pw, ph, 4);
            ctx.fillStyle = isDeletePreview ? pal.danger : pal.pillBg;
            ctx.globalAlpha = 0.96;
            ctx.fill();
            ctx.fillStyle = isDeletePreview ? "#ffffff" : pal.pillText;
            ctx.font = '600 9.5px "JetBrains Mono", monospace';
            ctx.textAlign = "center";
            ctx.textBaseline = "middle";
            ctx.fillText(label, px + pw * 0.5, py + ph * 0.5);
          }
          ctx.restore();
        }
      }

      // Interactive PH1 Pivot Indicator + Draggable Handle + Click-to-Place Live Preview
      if (!assignModeRef.current && !isPrint && (s.activeHud === "phase" || pivotPickModeRef.current || pivotDragRef.current !== null)) {
        const displayPivotPpm = pivotPreviewPpmRef.current ?? s.pivotPpm;
        const pivotX = ppmToX(displayPivotPpm, cssW, ppmL, ppmR);
        const pivotDragging = pivotDragRef.current !== null;
        const pivotHot = pivotDragging || hoveredPivotRef.current;

        if (pivotX >= PAD_LEFT && pivotX <= cssW - PAD_RIGHT) {
          ctx.save();
          if (pivotHot) {
            ctx.fillStyle = pal.accentFaint;
            ctx.fillRect(pivotX - 4, metrics.padTop, 8, metrics.expPlotBottom - metrics.padTop);
          }
          ctx.strokeStyle = pal.accent;
          ctx.setLineDash(pivotDragging ? [] : [4, 4]);
          ctx.lineWidth = pivotHot ? 1.85 : 1.25;
          ctx.beginPath();
          ctx.moveTo(pivotX, metrics.padTop);
          ctx.lineTo(pivotX, metrics.expPlotBottom);
          ctx.stroke();
          ctx.setLineDash([]);

          // Top draggable handle pill + downward pointer diamond
          const pivotLabel = `PH1 ${displayPivotPpm.toFixed(2)} ppm`;
          const handleW = Math.ceil(pivotLabel.length * 5.8 + 14);
          const handleH = 16;
          const hx = Math.max(
            PAD_LEFT + 2,
            Math.min(cssW - PAD_RIGHT - handleW - 2, pivotX - handleW * 0.5),
          );
          const hy = metrics.padTop + 2;

          traceRoundedRectPath(ctx, hx, hy, handleW, handleH, 4);
          ctx.fillStyle = pivotHot ? pal.accent : pal.pillBg;
          ctx.fill();
          ctx.strokeStyle = pal.accent;
          ctx.lineWidth = pivotHot ? 1.4 : 1.0;
          ctx.stroke();

          ctx.fillStyle = pivotHot ? "#ffffff" : pal.pillText;
          ctx.font = '600 9.5px "JetBrains Mono", monospace';
          ctx.textAlign = "center";
          ctx.textBaseline = "middle";
          ctx.fillText(pivotLabel, hx + handleW * 0.5, hy + handleH * 0.5);

          // Diamond grab marker on the pivot axis
          const dy = hy + handleH + 5;
          const dr = pivotHot ? 5.0 : 4.0;
          ctx.beginPath();
          ctx.moveTo(pivotX, dy - dr);
          ctx.lineTo(pivotX + dr, dy);
          ctx.lineTo(pivotX, dy + dr);
          ctx.lineTo(pivotX - dr, dy);
          ctx.closePath();
          ctx.fillStyle = pal.accent;
          ctx.fill();
          ctx.strokeStyle = pal.paper;
          ctx.lineWidth = 1.25;
          ctx.stroke();
          ctx.restore();
        }

        // Click-to-place ghost guide in pivotPickMode when hovering away from the active handle
        if (pivotPickModeRef.current && !pivotDragging && !hoveredPivotRef.current && cursorPxRef.current) {
          const { x, y } = cursorPxRef.current;
          if (x >= PAD_LEFT && x <= cssW - PAD_RIGHT && y >= metrics.padTop && y <= metrics.expPlotBottom) {
            const hoverPpm = ppmL - ((x - PAD_LEFT) / plotW) * (ppmL - ppmR);
            ctx.save();
            ctx.strokeStyle = pal.accent;
            ctx.globalAlpha = 0.52;
            ctx.setLineDash([2, 3]);
            ctx.lineWidth = 1.15;
            ctx.beginPath();
            ctx.moveTo(x, metrics.padTop);
            ctx.lineTo(x, metrics.expPlotBottom);
            ctx.stroke();
            ctx.setLineDash([]);

            const ghostText = `Place pivot δ ${hoverPpm.toFixed(2)} ppm`;
            const gw = Math.ceil(ghostText.length * 5.7 + 12);
            const gh = 16;
            const gx = Math.max(PAD_LEFT + 2, Math.min(cssW - PAD_RIGHT - gw - 2, x + 8));
            const gy = Math.max(metrics.padTop + 22, Math.min(metrics.expPlotBottom - gh - 4, y - 22));
            traceRoundedRectPath(ctx, gx, gy, gw, gh, 4);
            ctx.globalAlpha = 0.92;
            ctx.fillStyle = pal.accent;
            ctx.fill();
            ctx.fillStyle = "#ffffff";
            ctx.font = '600 9.5px "JetBrains Mono", monospace';
            ctx.textAlign = "center";
            ctx.textBaseline = "middle";
            ctx.fillText(ghostText, gx + gw * 0.5, gy + gh * 0.5);
            ctx.restore();
          }
        }
      }

      // Manual Peak Pick & Delete Mode Live Snap Preview
      if (
        !assignModeRef.current &&
        !isPrint &&
        manualPeakModeRef.current &&
        s.activeHud === "none" &&
        !s.boxZoomActive &&
        !s.integrateActive &&
        !s.manualRefActive &&
        !pivotPickModeRef.current &&
        cursorPxRef.current &&
        !panDragRef.current &&
        !pivotDragRef.current &&
        !baselineKnotDragRef.current &&
        !boxZoomDragRef.current
      ) {
        const { x, y } = cursorPxRef.current;
        if (x >= PAD_LEFT && x <= cssW - PAD_RIGHT && y >= metrics.padTop && y <= metrics.expPlotBottom) {
          const hoveredPeak = hoveredPeakMarkerRef.current;
          if (hoveredPeak && shiftHeldRef.current) {
            ctx.save();
            ctx.strokeStyle = pal.danger;
            ctx.lineWidth = 1.6;
            ctx.setLineDash([3, 2]);
            ctx.beginPath();
            ctx.moveTo(hoveredPeak.x, metrics.padTop);
            ctx.lineTo(hoveredPeak.x, metrics.expPlotBottom);
            ctx.stroke();
            ctx.setLineDash([]);

            const delLabel = `Delete peak δ ${hoveredPeak.ppm.toFixed(2)} ppm`;
            const dw = Math.ceil(delLabel.length * 5.8 + 12);
            const dh = 16;
            const dx = Math.max(
              PAD_LEFT + 2,
              Math.min(cssW - PAD_RIGHT - dw - 2, hoveredPeak.x - dw * 0.5),
            );
            const dy = Math.max(metrics.padTop + 2, Math.min(metrics.expPlotBottom - dh - 4, y - 22));
            traceRoundedRectPath(ctx, dx, dy, dw, dh, 4);
            ctx.fillStyle = pal.danger;
            ctx.fill();
            ctx.fillStyle = "#ffffff";
            ctx.font = '600 9.5px "JetBrains Mono", monospace';
            ctx.textAlign = "center";
            ctx.textBaseline = "middle";
            ctx.fillText(delLabel, dx + dw * 0.5, dy + dh * 0.5);
            ctx.restore();
          } else {
            const rawPpm = ppmL - ((x - PAD_LEFT) / plotW) * (ppmL - ppmR);
            const snap = snapToLocalExtremum(env, rawPpm, plotW, s.nucleus);
            const snapX = ppmToX(snap.ppm, cssW, ppmL, ppmR);
            const envMaxAbs = env ? Math.max(1e-6, Math.abs(env.yMax), Math.abs(env.yMin)) : 1;
            const rawSnapY = metrics.activeBaselineY - snap.yValue * (metrics.activeYRange / envMaxAbs);
            const snapY = Math.max(metrics.padTop + 4, Math.min(metrics.expPlotBottom - 4, rawSnapY));

            ctx.save();
            ctx.strokeStyle = pal.selection;
            ctx.globalAlpha = 0.55;
            ctx.lineWidth = 1.1;
            ctx.setLineDash([3, 3]);
            ctx.beginPath();
            ctx.moveTo(snapX, metrics.padTop);
            ctx.lineTo(snapX, metrics.expPlotBottom);
            ctx.stroke();
            ctx.setLineDash([]);

            ctx.globalAlpha = 1;
            ctx.beginPath();
            ctx.arc(snapX, snapY, 6.5, 0, Math.PI * 2);
            ctx.fillStyle = pal.selectionSoft;
            ctx.fill();
            ctx.beginPath();
            ctx.arc(snapX, snapY, 3.0, 0, Math.PI * 2);
            ctx.fillStyle = pal.selection;
            ctx.fill();
            ctx.strokeStyle = pal.paper;
            ctx.lineWidth = 1.2;
            ctx.stroke();

            const pickText = `+ Peak δ ${snap.ppm.toFixed(3)} ppm`;
            const pw = Math.ceil(pickText.length * 5.8 + 12);
            const ph = 16;
            const px = Math.max(PAD_LEFT + 2, Math.min(cssW - PAD_RIGHT - pw - 2, snapX + 9));
            const py = Math.max(metrics.padTop + 4, Math.min(metrics.expPlotBottom - ph - 4, snapY - 22));
            traceRoundedRectPath(ctx, px, py, pw, ph, 4);
            ctx.fillStyle = pal.pillBg;
            ctx.fill();
            ctx.fillStyle = pal.pillText;
            ctx.font = '600 9.5px "JetBrains Mono", monospace';
            ctx.textAlign = "center";
            ctx.textBaseline = "middle";
            ctx.fillText(pickText, px + pw * 0.5, py + ph * 0.5);
            ctx.restore();
          }
        }
      }

      // Hovered Fulmer Trace Impurity Badge detail callout (Layer 1)
      if (!isPrint && hoveredImpurityIdxRef.current !== null) {
        const hit = impurityPillHitsRef.current[hoveredImpurityIdxRef.current];
        if (hit) {
          const m = hit.marker;
          const confNorm = Number.isFinite(m.confidence)
            ? m.confidence > 1
              ? Math.min(1, m.confidence / 100)
              : Math.max(0, m.confidence)
            : null;
          const pct = confNorm !== null ? `${Math.round(confNorm * 100)}%` : "";
          const tip = `${m.compound} · ${m.ppm.toFixed(2)} ppm${pct ? ` (${pct})` : ""}`;
          const tw = Math.ceil(tip.length * 5.7 + 12);
          const th = 16;
          const tx = Math.max(PAD_LEFT + 2, Math.min(cssW - PAD_RIGHT - tw - 2, hit.x + hit.w * 0.5 - tw * 0.5));
          const ty = Math.max(metrics.padTop + 2, hit.y - th - 4);
          ctx.save();
          traceRoundedRectPath(ctx, tx, ty, tw, th, 4);
          ctx.fillStyle = pal.pillBg;
          ctx.fill();
          ctx.fillStyle = pal.pillText;
          ctx.font = '600 9.2px "JetBrains Mono", monospace';
          ctx.textAlign = "center";
          ctx.textBaseline = "middle";
          ctx.fillText(tip, tx + tw * 0.5, ty + th * 0.5);
          ctx.restore();
        }
      }

      // Hovered Open Literature Reference NMR Peak Tooltip (Layer 1)
      if (!isPrint && hoveredLitPeakIdxRef.current !== null) {
        const hit = litPeakHitsRef.current[hoveredLitPeakIdxRef.current];
        const ov = litNmrOverlayRef.current;
        if (hit && ov) {
          const pk = hit.peak;
          const jTxt = pk.j_hz.length > 0 ? ` · J=${pk.j_hz.map((j) => j.toFixed(1)).join(",")} Hz` : "";
          const intTxt = pk.integration != null ? ` · ${pk.integration.toFixed(1)}H` : "";
          const asgTxt = pk.assignment ? ` · ${pk.assignment}` : "";
          const tip = `Ref ${ov.nucleus} δ ${pk.ppm.toFixed(2)} (${pk.multiplicity || "s"})${jTxt}${intTxt}${asgTxt}`;
          const tw = Math.min(Math.floor(cssW - PAD_LEFT - PAD_RIGHT - 8), Math.ceil(tip.length * 5.6 + 14));
          const th = 18;
          const tx = Math.max(PAD_LEFT + 2, Math.min(cssW - PAD_RIGHT - tw - 2, hit.x - tw * 0.5));
          const ty = Math.max(metrics.padTop + 2, hit.topY - th - 4);
          ctx.save();
          traceRoundedRectPath(ctx, tx, ty, tw, th, 4);
          ctx.fillStyle = pal.pillBg;
          ctx.fill();
          ctx.strokeStyle = "rgba(13, 148, 136, 0.7)";
          ctx.lineWidth = 1;
          ctx.stroke();
          ctx.fillStyle = pal.pillText;
          ctx.font = '600 9.2px "JetBrains Mono", monospace';
          ctx.textAlign = "center";
          ctx.textBaseline = "middle";
          ctx.fillText(tip, tx + tw * 0.5, ty + th * 0.5);
          ctx.restore();
        }
      }

      // Interactive Integral Bounds & Bias/Slope Tilt Handles (Layer 1 for crisp 120fps feedback)
      if (!assignModeRef.current && !isPrint && !chromatogramOverlayRef.current && integralRegionsRef.current.length > 0) {
        const activeDrag = integralHandleDragRef.current;
        const hoveredHandle = hoveredIntegralHandleRef.current;
        for (const reg of integralRegionsRef.current) {
          const isHot = hoveredHandle?.id === reg.id || activeDrag?.id === reg.id;
          if (!isHot) {
            // Subtle top tilt anchor diamond so users discover bias/slope leveling
            ctx.save();
            ctx.fillStyle = "rgba(15, 118, 110, 0.45)";
            ctx.beginPath();
            ctx.arc(reg.topHandleX, reg.topHandleY, 2.3, 0, Math.PI * 2);
            ctx.fill();
            ctx.restore();
            continue;
          }
          const leftHot = (hoveredHandle?.id === reg.id && hoveredHandle.part === "left") || (activeDrag?.id === reg.id && activeDrag.part === "left");
          const rightHot = (hoveredHandle?.id === reg.id && hoveredHandle.part === "right") || (activeDrag?.id === reg.id && activeDrag.part === "right");
          const biasHot = (hoveredHandle?.id === reg.id && hoveredHandle.part === "bias") || (activeDrag?.id === reg.id && activeDrag.mode === "bias");

          ctx.save();
          // Vertical edge guide lines when dragging/hovering edge handles
          if (leftHot || rightHot) {
            const gx = leftHot ? reg.xMin : reg.xMax;
            ctx.strokeStyle = pal.selection;
            ctx.lineWidth = 1.25;
            ctx.setLineDash([3, 2]);
            ctx.beginPath();
            ctx.moveTo(gx, metrics.padTop);
            ctx.lineTo(gx, metrics.expPlotBottom);
            ctx.stroke();
            ctx.setLineDash([]);
          }

          const drawEdgeKnob = (kx: number, active: boolean): void => {
            ctx.fillStyle = active ? pal.selection : "#0f766e";
            ctx.strokeStyle = pal.paper;
            ctx.lineWidth = 1.25;
            ctx.beginPath();
            ctx.arc(kx, reg.bracketY - 2, active ? 4.8 : 3.6, 0, Math.PI * 2);
            ctx.fill();
            ctx.stroke();
          };
          drawEdgeKnob(reg.xMin, leftHot);
          drawEdgeKnob(reg.xMax, rightHot);

          // Top bias/slope tilt diamond handle
          const tr = biasHot ? 5.2 : 3.8;
          ctx.beginPath();
          ctx.moveTo(reg.topHandleX, reg.topHandleY - tr);
          ctx.lineTo(reg.topHandleX + tr, reg.topHandleY);
          ctx.lineTo(reg.topHandleX, reg.topHandleY + tr);
          ctx.lineTo(reg.topHandleX - tr, reg.topHandleY);
          ctx.closePath();
          ctx.fillStyle = biasHot ? pal.accent : "#0f766e";
          ctx.fill();
          ctx.strokeStyle = pal.paper;
          ctx.lineWidth = 1.2;
          ctx.stroke();

          // Live feedback pill
          const pillMsg =
            activeDrag?.id === reg.id && activeDrag.mode === "bias"
              ? `Bias ${activeDrag.curBias >= 0 ? "+" : ""}${activeDrag.curBias.toFixed(2)} · Slope ${activeDrag.curSlope >= 0 ? "+" : ""}${activeDrag.curSlope.toFixed(2)}`
              : activeDrag?.id === reg.id
                ? `Bounds δ ${activeDrag.curHigh.toFixed(2)}–${activeDrag.curLow.toFixed(2)} ppm`
                : biasHot
                  ? "Drag: Bias · Horizontal: Slope"
                  : "Drag edge: Bounds · ⇧Drag: Tilt";
          const pw = Math.ceil(pillMsg.length * 5.7 + 12);
          const ph = 16;
          const anchorX = biasHot ? reg.topHandleX : leftHot ? reg.xMin : reg.xMax;
          const anchorY = biasHot ? reg.topHandleY - 12 : reg.bracketY - 14;
          const px = Math.max(PAD_LEFT + 2, Math.min(cssW - PAD_RIGHT - pw - 2, anchorX - pw * 0.5));
          const py = Math.max(metrics.padTop + 2, anchorY - ph);
          traceRoundedRectPath(ctx, px, py, pw, ph, 4);
          ctx.fillStyle = pal.pillBg;
          ctx.fill();
          ctx.fillStyle = pal.pillText;
          ctx.font = '600 9.2px "JetBrains Mono", monospace';
          ctx.textAlign = "center";
          ctx.textBaseline = "middle";
          ctx.fillText(pillMsg, px + pw * 0.5, py + ph * 0.5);
          ctx.restore();
        }
      }

      // On-Canvas WYSIWYG Zoom Inset Boxes (Alt+Drag created or host-supplied) with local auto-normalized gain & leader callouts
      const rawInsets = extraInsetsRef.current ?? localInsetsRef.current;
      const insetHits: ZoomInsetHit[] = [];
      if (!assignModeRef.current && !chromatogramOverlayRef.current && rawInsets.length > 0) {
        const activeInsetDrag = insetDragRef.current;
        for (let ii = 0; ii < rawInsets.length; ii++) {
          const baseInset = rawInsets[ii]!;
          const inset =
            activeInsetDrag && activeInsetDrag.id === baseInset.id
              ? activeInsetDrag.curInset
              : baseInset;
          const ix = PAD_LEFT + Math.max(0.01, Math.min(0.84, inset.xNorm)) * plotW;
          const iy = metrics.padTop + Math.max(0.01, Math.min(0.76, inset.yNorm)) * metrics.expPlotH;
          const iw = Math.max(110, Math.min(plotW * 0.72, inset.wNorm * plotW));
          const ih = Math.max(76, Math.min(metrics.expPlotH * 0.72, inset.hNorm * metrics.expPlotH));
          const headerH = isPrint ? 15 : 18;
          const closeSize = 13;
          const resizeSize = 11;
          const closeX = ix + iw - closeSize - 4;
          const closeY = iy + Math.floor((headerH - closeSize) * 0.5);

          const hi = Math.max(inset.ppmHigh, inset.ppmLow);
          const lo = Math.min(inset.ppmHigh, inset.ppmLow);
          const srcXHi = ppmToX(hi, cssW, ppmL, ppmR);
          const srcXLo = ppmToX(lo, cssW, ppmL, ppmR);
          const clampedSrcL = Math.max(PAD_LEFT, Math.min(cssW - PAD_RIGHT, Math.min(srcXHi, srcXLo)));
          const clampedSrcR = Math.max(PAD_LEFT, Math.min(cssW - PAD_RIGHT, Math.max(srcXHi, srcXLo)));

          // Crisp leader callout lines from inset bottom corners to source region on main trace
          ctx.save();
          ctx.strokeStyle = isPrint
            ? "rgba(0, 0, 0, 0.45)"
            : isDark
              ? "rgba(148, 163, 184, 0.52)"
              : "rgba(71, 85, 105, 0.45)";
          ctx.lineWidth = 0.9;
          ctx.setLineDash([3, 3]);
          ctx.beginPath();
          ctx.moveTo(ix + 4, iy + ih);
          ctx.lineTo(clampedSrcL, metrics.activeBaselineY);
          ctx.moveTo(ix + iw - 4, iy + ih);
          ctx.lineTo(clampedSrcR, metrics.activeBaselineY);
          ctx.stroke();
          ctx.setLineDash([]);

          // Source highlight bracket on main baseline
          ctx.strokeStyle = isPrint ? "#000000" : pal.selection;
          ctx.lineWidth = 1.4;
          ctx.beginPath();
          ctx.moveTo(clampedSrcL, metrics.activeBaselineY + 3);
          ctx.lineTo(clampedSrcL, metrics.activeBaselineY + 7);
          ctx.lineTo(clampedSrcR, metrics.activeBaselineY + 7);
          ctx.lineTo(clampedSrcR, metrics.activeBaselineY + 3);
          ctx.stroke();

          // Inset card frame
          const insetHot = hoveredInsetActionRef.current?.id === inset.id || activeInsetDrag?.id === inset.id;
          traceRoundedRectPath(ctx, ix, iy, iw, ih, isPrint ? 1 : 5);
          ctx.fillStyle = isPrint ? "#FFFFFF" : pal.paper;
          ctx.fill();
          ctx.strokeStyle = isPrint
            ? "#000000"
            : insetHot
              ? pal.selection
              : isDark
                ? "rgba(236, 238, 242, 0.28)"
                : "rgba(17, 18, 20, 0.24)";
          ctx.lineWidth = insetHot ? 1.4 : 1;
          ctx.stroke();

          // Header bar
          if (!isPrint) {
            ctx.fillStyle = isDark ? "rgba(255, 255, 255, 0.05)" : "rgba(15, 23, 42, 0.04)";
            ctx.fillRect(ix + 1, iy + 1, iw - 2, headerH - 1);
            ctx.strokeStyle = isDark ? "rgba(236, 238, 242, 0.12)" : "rgba(17, 18, 20, 0.1)";
            ctx.lineWidth = 0.8;
            ctx.beginPath();
            ctx.moveTo(ix, iy + headerH);
            ctx.lineTo(ix + iw, iy + headerH);
            ctx.stroke();
          }

          const titleText = inset.title ?? `δ ${hi.toFixed(2)}–${lo.toFixed(2)} ppm`;
          ctx.fillStyle = isPrint ? "#000000" : pal.ink;
          ctx.font = '600 9px "JetBrains Mono", monospace';
          ctx.textAlign = "left";
          ctx.textBaseline = "middle";
          ctx.fillText(truncateLabel(titleText, Math.max(10, Math.floor((iw - 28) / 5.5))), ix + 6, iy + headerH * 0.5);

          if (!isPrint) {
            const closeHot = hoveredInsetActionRef.current?.id === inset.id && hoveredInsetActionRef.current.part === "close";
            ctx.fillStyle = closeHot ? pal.danger : pal.axisLabel;
            ctx.font = '700 11px "JetBrains Mono", monospace';
            ctx.textAlign = "center";
            ctx.textBaseline = "middle";
            ctx.fillText("×", closeX + closeSize * 0.5, closeY + closeSize * 0.5);
          }

          // Local auto-normalized spectral trace inside inset
          const innerL = ix + 6;
          const innerR = ix + iw - 6;
          const innerT = iy + headerH + 4;
          const innerB = iy + ih - 15;
          const innerW = Math.max(8, innerR - innerL);
          const innerH = Math.max(12, innerB - innerT);

          ctx.save();
          ctx.beginPath();
          ctx.rect(innerL, innerT, innerW, innerH + 2);
          ctx.clip();

          if (env && env.numBins >= 2) {
            const envSpan = Math.max(1e-7, env.ppmLeft - env.ppmRight);
            const f0 = Math.max(0, Math.min(1, (env.ppmLeft - hi) / envSpan));
            const f1 = Math.max(0, Math.min(1, (env.ppmLeft - lo) / envSpan));
            const bStart = Math.max(0, Math.min(env.numBins - 1, Math.floor(Math.min(f0, f1) * (env.numBins - 1))));
            const bEnd = Math.max(0, Math.min(env.numBins - 1, Math.ceil(Math.max(f0, f1) * (env.numBins - 1))));
            let localMaxPos = 0;
            let localMinNeg = 0;
            for (let bi = bStart; bi <= bEnd; bi++) {
              const vMin = env.minMaxBins[bi * 2] ?? 0;
              const vMax = env.minMaxBins[bi * 2 + 1] ?? 0;
              if (Number.isFinite(vMax) && vMax > localMaxPos) localMaxPos = vMax;
              if (Number.isFinite(vMin) && vMin < localMinNeg) localMinNeg = vMin;
            }
            const localHasNeg = localMinNeg < -0.25 * Math.max(1e-9, localMaxPos);
            const localMaxAbs = Math.max(1e-9, localMaxPos, Math.abs(localMinNeg));
            const gain = inset.yGain && Number.isFinite(inset.yGain) && inset.yGain > 0 ? inset.yGain : 1;
            const localBaseY = localHasNeg ? innerT + innerH * 0.54 : innerB - 2;
            const localAmp = innerH * (localHasNeg ? 0.42 : 0.84) * gain;
            const localScale = localAmp / localMaxAbs;

            ctx.strokeStyle = isPrint ? "#000000" : pal.trace;
            ctx.lineWidth = isPrint ? 0.85 : 1.1;
            ctx.lineJoin = "bevel";
            ctx.beginPath();
            const localSpan = Math.max(1e-7, hi - lo);
            let started = false;
            for (let bi = bStart; bi <= bEnd; bi++) {
              const ppmBin = env.ppmLeft - (bi / Math.max(1, env.numBins - 1)) * envSpan;
              const bx = innerL + ((hi - ppmBin) / localSpan) * innerW;
              const yLow = localBaseY - (env.minMaxBins[bi * 2] ?? 0) * localScale;
              const yHigh = localBaseY - (env.minMaxBins[bi * 2 + 1] ?? 0) * localScale;
              if (!started) {
                ctx.moveTo(bx, yLow);
                ctx.lineTo(bx, yHigh);
                started = true;
              } else {
                ctx.lineTo(bx, yLow);
                ctx.lineTo(bx, yHigh);
              }
            }
            ctx.stroke();
          }
          ctx.restore();

          // Inset mini bottom axis + 3 ticks (high, mid, low ppm)
          ctx.strokeStyle = isPrint ? "#000000" : pal.axis;
          ctx.lineWidth = 0.8;
          ctx.beginPath();
          ctx.moveTo(innerL, innerB);
          ctx.lineTo(innerR, innerB);
          ctx.stroke();
          ctx.fillStyle = isPrint ? "#000000" : pal.axisLabel;
          ctx.font = '500 8.5px "JetBrains Mono", monospace';
          ctx.textBaseline = "top";
          const midPpm = 0.5 * (hi + lo);
          const insetDec = hi - lo < 0.2 ? 3 : 2;
          ctx.textAlign = "left";
          ctx.fillText(hi.toFixed(insetDec), innerL, innerB + 2);
          ctx.textAlign = "center";
          ctx.fillText(midPpm.toFixed(insetDec), innerL + innerW * 0.5, innerB + 2);
          ctx.textAlign = "right";
          ctx.fillText(lo.toFixed(insetDec), innerR, innerB + 2);

          // Resize corner grip (non-print)
          if (!isPrint) {
            ctx.strokeStyle = isDark ? "rgba(236, 238, 242, 0.35)" : "rgba(17, 18, 20, 0.28)";
            ctx.lineWidth = 1;
            ctx.beginPath();
            ctx.moveTo(ix + iw - 9, iy + ih - 2);
            ctx.lineTo(ix + iw - 2, iy + ih - 9);
            ctx.moveTo(ix + iw - 5, iy + ih - 2);
            ctx.lineTo(ix + iw - 2, iy + ih - 5);
            ctx.stroke();
          }

          ctx.restore();
          insetHits.push({
            inset,
            x: ix,
            y: iy,
            w: iw,
            h: ih,
            headerH,
            closeX,
            closeY,
            closeSize,
            resizeSize,
          });
        }
      }
      zoomInsetHitsRef.current = insetHits;

      if (boxZoomDragRef.current) {
        const drag = boxZoomDragRef.current;
        const xA = Math.min(drag.startX, drag.currentX);
        const xB = Math.max(drag.startX, drag.currentX);
        const isInsetDrag = drag.mode === "inset";
        ctx.fillStyle =
          drag.mode === "integrate"
            ? "rgba(15, 118, 110, 0.14)"
            : isInsetDrag
              ? "rgba(217, 119, 6, 0.14)"
              : pal.selectionFaint;
        ctx.fillRect(xA, padTop, xB - xA, plotH);
        ctx.strokeStyle =
          drag.mode === "integrate"
            ? "#0f766e"
            : isInsetDrag
              ? "#d97706"
              : pal.selection;
        ctx.lineWidth = 1.25;
        if (isInsetDrag) ctx.setLineDash([4, 3]);
        ctx.strokeRect(xA, padTop, xB - xA, plotH);
        if (isInsetDrag) {
          ctx.setLineDash([]);
          const pA = xToPpm(xA, cssW);
          const pB = xToPpm(xB, cssW);
          const lbl = `Zoom Inset δ ${Math.max(pA, pB).toFixed(2)}–${Math.min(pA, pB).toFixed(2)} ppm`;
          const pw = Math.ceil(lbl.length * 5.8 + 12);
          const px = Math.max(PAD_LEFT + 2, Math.min(cssW - PAD_RIGHT - pw - 2, 0.5 * (xA + xB) - pw * 0.5));
          traceRoundedRectPath(ctx, px, padTop + 6, pw, 16, 4);
          ctx.fillStyle = "#d97706";
          ctx.fill();
          ctx.fillStyle = "#ffffff";
          ctx.font = '600 9.2px "JetBrains Mono", monospace';
          ctx.textAlign = "center";
          ctx.textBaseline = "middle";
          ctx.fillText(lbl, px + pw * 0.5, padTop + 14);
        }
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

    const isHitOnPivot = (xCss: number, yCss: number, cssW: number, touchOrPen: boolean): boolean => {
      const s = stateRef.current;
      if (assignModeRef.current || printLockRef.current) return false;
      if (s.activeHud !== "phase" && !pivotPickModeRef.current) return false;
      const metrics = plotMetricsRef.current;
      if (yCss < metrics.padTop - 4 || yCss > metrics.expPlotBottom + 4) return false;
      const env = envelopeRef.current;
      const ppmL = env?.ppmLeft ?? s.ppmLeft;
      const ppmR = env?.ppmRight ?? s.ppmRight;
      const displayPivotPpm = pivotPreviewPpmRef.current ?? s.pivotPpm;
      const pivotX = ppmToX(displayPivotPpm, cssW, ppmL, ppmR);
      if (pivotX < PAD_LEFT - 4 || pivotX > cssW - PAD_RIGHT + 4) return false;
      const tolX = touchOrPen ? 16 : 9;
      if (Math.abs(xCss - pivotX) <= tolX) return true;
      // Also hit-test the top handle pill
      const pivotLabel = `PH1 ${displayPivotPpm.toFixed(2)} ppm`;
      const handleW = Math.ceil(pivotLabel.length * 5.8 + 14);
      const hx = Math.max(
        PAD_LEFT + 2,
        Math.min(cssW - PAD_RIGHT - handleW - 2, pivotX - handleW * 0.5),
      );
      const hy = metrics.padTop + 2;
      const pad = touchOrPen ? 6 : 2;
      return xCss >= hx - pad && xCss <= hx + handleW + pad && yCss >= hy - pad && yCss <= hy + 24 + pad;
    };

    const findBaselineKnotAt = (xCss: number, yCss: number, cssW: number, touchOrPen: boolean): number | null => {
      if (assignModeRef.current || printLockRef.current || !baselineSplineModeRef.current) return null;
      const knots = baselineKnotDragRef.current?.currentKnots ?? baselineKnotsPpmRef.current;
      if (!knots || knots.length === 0) return null;
      const s = stateRef.current;
      const env = envelopeRef.current;
      const ppmL = env?.ppmLeft ?? s.ppmLeft;
      const ppmR = env?.ppmRight ?? s.ppmRight;
      const metrics = plotMetricsRef.current;
      const envMaxAbs = env ? Math.max(1e-6, Math.abs(env.yMax), Math.abs(env.yMin)) : 1;
      const maxDist = touchOrPen ? 18 : 11;
      let bestIdx: number | null = null;
      let bestDist = maxDist;
      for (let i = 0; i < knots.length; i++) {
        const ppmVal = knots[i];
        if (ppmVal === undefined || !Number.isFinite(ppmVal)) continue;
        const kx = ppmToX(ppmVal, cssW, ppmL, ppmR);
        if (kx < PAD_LEFT - 8 || kx > cssW - PAD_RIGHT + 8) continue;
        const baseVal = sampleEnvelopeBaselineValue(env, ppmVal);
        const rawKy = metrics.activeBaselineY - baseVal * (metrics.activeYRange / envMaxAbs);
        const ky = Math.max(metrics.padTop + 8, Math.min(metrics.expPlotBottom - 8, rawKy));
        const d = Math.hypot(xCss - kx, yCss - ky);
        if (d <= bestDist) {
          bestDist = d;
          bestIdx = i;
        }
      }
      return bestIdx;
    };

    const findPeakMarkerNear = (xCss: number, yCss: number, touchOrPen: boolean): PeakMarkerHit | null => {
      const metrics = plotMetricsRef.current;
      if (yCss < metrics.padTop - 6 || yCss > metrics.expPlotBottom + 6) return null;
      const hits = peakMarkerHitsRef.current;
      if (hits.length === 0) return null;
      const pad = touchOrPen ? 8 : 4;
      // Direct hit on top ppm label first (reverse order so manual peaks win ties/overlaps over auto-multiplets)
      for (let i = hits.length - 1; i >= 0; i--) {
        const h = hits[i]!;
        if (
          xCss >= h.labelX - h.labelW * 0.5 - pad &&
          xCss <= h.labelX + h.labelW * 0.5 + pad &&
          yCss >= h.labelY - pad &&
          yCss <= h.labelY + 18 + pad
        ) {
          return h;
        }
      }
      // Horizontal proximity to peak center line (reverse order with strict `<` so manual peaks win ties)
      const maxDx = touchOrPen ? 18 : 13;
      let best: PeakMarkerHit | null = null;
      let bestDx = maxDx;
      for (let i = hits.length - 1; i >= 0; i--) {
        const h = hits[i]!;
        const dx = Math.abs(xCss - h.x);
        if (dx < bestDx || (best === null && dx <= bestDx)) {
          bestDx = dx;
          best = h;
        }
      }
      return best;
    };

    const findImpurityPillAt = (xCss: number, yCss: number): number | null => {
      const hits = impurityPillHitsRef.current;
      for (let i = 0; i < hits.length; i++) {
        const h = hits[i]!;
        if (xCss >= h.x - 2 && xCss <= h.x + h.w + 2 && yCss >= h.y - 2 && yCss <= h.y + h.h + 2) {
          return i;
        }
      }
      return null;
    };

    const findIntegralHandleAt = (
      xCss: number,
      yCss: number,
      touchOrPen: boolean,
    ): { readonly region: IntegralRegionHit; readonly part: "left" | "right" | "bias" } | null => {
      if (assignModeRef.current || printLockRef.current || chromatogramOverlayRef.current) return null;
      const regs = integralRegionsRef.current;
      if (regs.length === 0) return null;
      const tol = touchOrPen ? 14 : 8;
      // Check top bias/slope diamond first
      for (let i = regs.length - 1; i >= 0; i--) {
        const r = regs[i]!;
        if (Math.hypot(xCss - r.topHandleX, yCss - r.topHandleY) <= tol) {
          return { region: r, part: "bias" };
        }
      }
      // Then check left/right edge bound handles along the bracket
      for (let i = regs.length - 1; i >= 0; i--) {
        const r = regs[i]!;
        if (Math.abs(yCss - (r.bracketY - 2)) <= tol + 4) {
          if (Math.abs(xCss - r.xMin) <= tol) return { region: r, part: "left" };
          if (Math.abs(xCss - r.xMax) <= tol) return { region: r, part: "right" };
        }
      }
      return null;
    };

    const findZoomInsetHitAt = (
      xCss: number,
      yCss: number,
    ): { readonly hit: ZoomInsetHit; readonly part: "close" | "resize" | "move" } | null => {
      if (assignModeRef.current || printLockRef.current || chromatogramOverlayRef.current) return null;
      const hits = zoomInsetHitsRef.current;
      for (let i = hits.length - 1; i >= 0; i--) {
        const h = hits[i]!;
        if (xCss < h.x || xCss > h.x + h.w || yCss < h.y || yCss > h.y + h.h) continue;
        if (
          xCss >= h.closeX - 3 &&
          xCss <= h.closeX + h.closeSize + 3 &&
          yCss >= h.closeY - 3 &&
          yCss <= h.closeY + h.closeSize + 3
        ) {
          return { hit: h, part: "close" };
        }
        if (xCss >= h.x + h.w - h.resizeSize - 3 && yCss >= h.y + h.h - h.resizeSize - 3) {
          return { hit: h, part: "resize" };
        }
        return { hit: h, part: "move" };
      }
      return null;
    };

    const updateDynamicCursor = (): void => {
      const s = stateRef.current;
      let next = "default";
      if (insetDragRef.current) {
        next = insetDragRef.current.part === "resize" ? "nwse-resize" : "grabbing";
      } else if (integralHandleDragRef.current) {
        next = integralHandleDragRef.current.mode === "bias" ? "ns-resize" : "ew-resize";
      } else if (hoveredInsetActionRef.current) {
        next =
          hoveredInsetActionRef.current.part === "close"
            ? "pointer"
            : hoveredInsetActionRef.current.part === "resize"
              ? "nwse-resize"
              : "grab";
      } else if (hoveredIntegralHandleRef.current) {
        next = hoveredIntegralHandleRef.current.part === "bias" ? "ns-resize" : "ew-resize";
      } else if (pivotDragRef.current || hoveredPivotRef.current) {
        next = "ew-resize";
      } else if (baselineKnotDragRef.current) {
        next = "grabbing";
      } else if (hoveredBaselineKnotRef.current !== null && !assignModeRef.current && baselineSplineModeRef.current) {
        next = "ew-resize";
      } else if (!assignModeRef.current && pivotPickModeRef.current) {
        next = "crosshair";
      } else if (!assignModeRef.current && (manualPeakModeRef.current || baselineSplineModeRef.current)) {
        next = "crosshair";
      } else if (!assignModeRef.current && s.activeHud === "phase") {
        next = "ns-resize";
      } else if (!assignModeRef.current && (s.boxZoomActive || s.manualRefActive || s.integrateActive)) {
        next = "crosshair";
      } else if (assignModeRef.current) {
        next = "pointer";
      }
      if (canvas.style.cursor !== next) {
        canvas.style.cursor = next;
      }
    };

    const clampPivotPpm = (rawPpm: number): number => {
      const s = stateRef.current;
      const minFull = Math.min(s.fullPpmLeft, s.fullPpmRight);
      const maxFull = Math.max(s.fullPpmLeft, s.fullPpmRight);
      return Math.max(minFull, Math.min(maxFull, rawPpm));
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
      if (assignModeRef.current) return;
      const s = stateRef.current;
      if (s.activeHud === "phase") {
        e.preventDefault();
        return;
      }
      if (manualPeakModeRef.current) {
        e.preventDefault();
        const rect = cachedRectRef.current;
        const hitPeak = findPeakMarkerNear(e.clientX - rect.left, e.clientY - rect.top, false);
        if (hitPeak) {
          lastRightClickActionMsRef.current = performance.now();
          callbacksRef.current.onDeleteManualPeak?.(hitPeak.id);
        }
        return;
      }
      if (baselineSplineModeRef.current) {
        e.preventDefault();
        const rect = cachedRectRef.current;
        const knotIdx = findBaselineKnotAt(e.clientX - rect.left, e.clientY - rect.top, rect.width, false);
        if (knotIdx !== null && baselineKnotsPpmRef.current) {
          lastRightClickActionMsRef.current = performance.now();
          const nextKnots = baselineKnotsPpmRef.current.filter((_, idx) => idx !== knotIdx);
          callbacksRef.current.onBaselineKnotsChange?.(sortBaselineKnots(nextKnots, baselineKnotsPpmRef.current));
        }
      }
    };

    const onPointerDown = (e: PointerEvent): void => {
      setRefPopover(null);
      setCalPopover(null);
      shiftHeldRef.current = e.shiftKey;

      if (e.pointerType === "pen") {
        activePenIdRef.current = e.pointerId;
        lastPenActiveMsRef.current = performance.now();
        for (const tid of activeTouches.keys()) rejectedTouchIds.add(tid);
        activeTouches.clear();
        pinchState = null;
        cancelLongPress();
        pendingTouchBadge = null;
        lastTouchTap = null;
        if (panDragRef.current?.pointerType === "touch") {
          panDragRef.current = null;
        }
        if (boxZoomDragRef.current?.pointerType === "touch") {
          boxZoomDragRef.current = null;
        }
        if (phaseDragRef.current?.pointerType === "touch") {
          phaseDragRef.current = null;
          draggingPhaseRef.current = false;
          requestBinaryFrame.current();
        }
        if (pivotDragRef.current?.pointerType === "touch") {
          const orig = pivotDragRef.current.origPivotPpm;
          pivotDragRef.current = null;
          pivotPreviewPpmRef.current = null;
          draggingPhaseRef.current = false;
          callbacksRef.current.onUpdateState({ pivotPpm: orig });
          callbacksRef.current.onPivotPpmChange?.(orig);
          requestBinaryFrame.current();
        }
        if (baselineKnotDragRef.current?.pointerType === "touch") {
          baselineKnotDragRef.current = null;
        }
      }

      if (e.pointerType === "touch") {
        if (activePenIdRef.current !== null || isLargePalmContact(e)) {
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
          if (pivotDragRef.current) {
            const orig = pivotDragRef.current.origPivotPpm;
            pivotDragRef.current = null;
            pivotPreviewPpmRef.current = null;
            draggingPhaseRef.current = false;
            callbacksRef.current.onUpdateState({ pivotPpm: orig });
            callbacksRef.current.onPivotPpmChange?.(orig);
            requestBinaryFrame.current();
          }
          if (baselineKnotDragRef.current) {
            baselineKnotDragRef.current = null;
          }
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
        !s.integrateActive &&
        !pivotPickModeRef.current &&
        !manualPeakModeRef.current &&
        !baselineSplineModeRef.current;

      // Right-click deletion is handled exclusively in `onContextMenu` so long holds or
      // mouseup-contextmenu platforms never trigger duplicate deletions.
      if (!assignModeRef.current && e.button === 2 && (manualPeakModeRef.current || baselineSplineModeRef.current)) {
        return;
      }

      // Interactive PH1 Pivot drag (when Phase HUD or pivotPickMode is active) OR click-to-place in pivotPickMode
      if (
        !assignModeRef.current &&
        e.button === 0 &&
        (pivotPickModeRef.current || (s.activeHud === "phase" && isHitOnPivot(xCss, yCss, rect.width, touchOrPen)))
      ) {
        const onExistingPivot = isHitOnPivot(xCss, yCss, rect.width, touchOrPen);
        if (onExistingPivot || pivotPickModeRef.current) {
          const origPivotPpm = s.pivotPpm;
          const nextPpm = onExistingPivot ? origPivotPpm : clampPivotPpm(xToPpm(xCss, rect.width));
          canvas.setPointerCapture(e.pointerId);
          draggingPhaseRef.current = true;
          pivotPreviewPpmRef.current = nextPpm;
          pivotDragRef.current = {
            pointerId: e.pointerId,
            pointerType,
            origPivotPpm,
            currentPpm: nextPpm,
            lastEmittedPpm: nextPpm,
          };
          if (!onExistingPivot) {
            callbacksRef.current.onUpdateState({ pivotPpm: nextPpm });
            callbacksRef.current.onPivotPpmChange?.(nextPpm);
            if (touchOrPen) triggerOsiHaptic("selection");
          }
          updateDynamicCursor();
          scheduler.markDirty();
          return;
        }
      }

      // Manual Spline Baseline Knot Editing: drag or Shift+click delete an existing diamond anchor
      if (!assignModeRef.current && baselineSplineModeRef.current && e.button === 0) {
        const knotIdx = findBaselineKnotAt(xCss, yCss, rect.width, touchOrPen);
        if (knotIdx !== null && baselineKnotsPpmRef.current) {
          if (e.shiftKey) {
            const nextKnots = baselineKnotsPpmRef.current.filter((_, idx) => idx !== knotIdx);
            callbacksRef.current.onBaselineKnotsChange?.(sortBaselineKnots(nextKnots, baselineKnotsPpmRef.current));
            if (touchOrPen) triggerOsiHaptic("light");
            scheduler.markDirty();
            return;
          }
          canvas.setPointerCapture(e.pointerId);
          const origKnots = [...baselineKnotsPpmRef.current];
          baselineKnotDragRef.current = {
            pointerId: e.pointerId,
            pointerType,
            knotIndex: knotIdx,
            origKnots,
            currentKnots: [...origKnots],
            moved: false,
          };
          if (touchOrPen) triggerOsiHaptic("selection");
          updateDynamicCursor();
          scheduler.markDirty();
          return;
        }
      }

      // Manual Peak Pick & Delete Mode: Shift+click near a peak marker deletes immediately
      if (!assignModeRef.current && manualPeakModeRef.current && e.button === 0 && e.shiftKey) {
        const hitPeak = findPeakMarkerNear(xCss, yCss, touchOrPen);
        if (hitPeak) {
          callbacksRef.current.onDeleteManualPeak?.(hitPeak.id);
          if (touchOrPen) triggerOsiHaptic("light");
          scheduler.markDirty();
          return;
        }
      }

      // Predicted shift stick click (works in both Spectra and Assign modes when not in a drag/ref tool)
      if (e.button === 0 && (assignModeRef.current || isNeutralMode)) {
        const hitStick = findPredictedStickAt(xCss, yCss);
        if (hitStick) {
          if (touchOrPen) triggerOsiHaptic("selection");
          callbacksRef.current.onClickPredictedShift?.(hitStick.atomId, hitStick.shiftPpm);
          return;
        }
      }

      // Check interactive on-canvas WYSIWYG Zoom Inset boxes (close / resize / move)
      if (!assignModeRef.current && e.button === 0 && !e.altKey) {
        const insetHit = findZoomInsetHitAt(xCss, yCss);
        if (insetHit) {
          if (insetHit.part === "close") {
            const removeId = insetHit.hit.inset.id;
            localInsetsRef.current = localInsetsRef.current.filter((item) => item.id !== removeId);
            callbacksRef.current.onRemoveZoomInset?.(removeId);
            hoveredInsetActionRef.current = null;
            updateDynamicCursor();
            scheduler.markDirty();
            return;
          }
          canvas.setPointerCapture(e.pointerId);
          insetDragRef.current = {
            pointerId: e.pointerId,
            pointerType,
            id: insetHit.hit.inset.id,
            part: insetHit.part,
            startClientX: e.clientX,
            startClientY: e.clientY,
            origInset: insetHit.hit.inset,
            curInset: insetHit.hit.inset,
            moved: false,
          };
          updateDynamicCursor();
          scheduler.markDirty();
          return;
        }
      }

      // Check interactive Integral Bounds (left/right edge handles) & Bias/Slope tilt handles
      if (isNeutralMode && e.button === 0 && !e.altKey && isProtonSpectrum(s.nucleus)) {
        const ih = findIntegralHandleAt(xCss, yCss, touchOrPen);
        if (ih) {
          canvas.setPointerCapture(e.pointerId);
          const mode: "bounds" | "bias" = ih.part === "bias" || e.shiftKey ? "bias" : "bounds";
          integralHandleDragRef.current = {
            pointerId: e.pointerId,
            pointerType,
            id: ih.region.id,
            part: ih.part,
            mode,
            startClientX: e.clientX,
            startClientY: e.clientY,
            origHigh: ih.region.ppmHigh,
            origLow: ih.region.ppmLow,
            origBias: ih.region.bias,
            origSlope: ih.region.slope,
            curHigh: ih.region.ppmHigh,
            curLow: ih.region.ppmLow,
            curBias: ih.region.bias,
            curSlope: ih.region.slope,
            moved: false,
          };
          updateDynamicCursor();
          scheduler.markDirty();
          return;
        }
      }

      // Alt+drag spawns an on-canvas WYSIWYG zoom inset box (outside Phase HUD)
      if (!assignModeRef.current && !chromatogramOverlayRef.current && e.altKey && e.button === 0 && s.activeHud !== "phase") {
        canvas.setPointerCapture(e.pointerId);
        boxZoomDragRef.current = {
          pointerId: e.pointerId,
          pointerType,
          startX: xCss,
          currentX: xCss,
          mode: "inset",
        };
        scheduler.markDirty();
        return;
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
          button: e.button,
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
      shiftHeldRef.current = e.shiftKey;

      const ppm = xToPpm(xCss, rect.width);
      if (!assignModeRef.current) setEphemeralCursorPpm(ppm);
      callbacksRef.current.onCursorPpm?.(ppm);

      if (pivotDragRef.current) {
        const drag = pivotDragRef.current;
        if (drag.pointerId !== e.pointerId) return;
        const nextPpm = clampPivotPpm(xToPpm(xCss, rect.width));
        drag.currentPpm = nextPpm;
        pivotPreviewPpmRef.current = nextPpm;
        if (Math.abs(nextPpm - drag.lastEmittedPpm) > 1e-6) {
          drag.lastEmittedPpm = nextPpm;
          callbacksRef.current.onUpdateState({ pivotPpm: nextPpm });
          callbacksRef.current.onPivotPpmChange?.(nextPpm);
        }
        scheduler.markDirty();
        return;
      }

      if (baselineKnotDragRef.current) {
        const drag = baselineKnotDragRef.current;
        if (drag.pointerId !== e.pointerId) return;
        const nextPpm = clampPivotPpm(xToPpm(xCss, rect.width));
        if (Math.abs(nextPpm - (drag.currentKnots[drag.knotIndex] ?? nextPpm)) > 1e-6) {
          drag.moved = true;
          drag.currentKnots[drag.knotIndex] = nextPpm;
        }
        // Pure 120fps local preview during drag; commit ONE IPC call on pointerup.
        scheduler.markDirty();
        return;
      }

      if (insetDragRef.current) {
        const drag = insetDragRef.current;
        if (drag.pointerId !== e.pointerId) return;
        const plotWNow = Math.max(1, rect.width - PAD_LEFT - PAD_RIGHT);
        const plotHNow = Math.max(1, plotMetricsRef.current.expPlotH);
        const dxNorm = (e.clientX - drag.startClientX) / plotWNow;
        const dyNorm = (e.clientY - drag.startClientY) / plotHNow;
        if (Math.hypot(e.clientX - drag.startClientX, e.clientY - drag.startClientY) > 2) {
          drag.moved = true;
        }
        if (drag.part === "move") {
          const nextX = Math.max(0.01, Math.min(0.99 - drag.origInset.wNorm, drag.origInset.xNorm + dxNorm));
          const nextY = Math.max(0.01, Math.min(0.98 - drag.origInset.hNorm, drag.origInset.yNorm + dyNorm));
          drag.curInset = { ...drag.origInset, xNorm: nextX, yNorm: nextY };
        } else {
          const nextW = Math.max(0.18, Math.min(0.72, drag.origInset.wNorm + dxNorm));
          const nextH = Math.max(0.18, Math.min(0.72, drag.origInset.hNorm + dyNorm));
          drag.curInset = { ...drag.origInset, wNorm: nextW, hNorm: nextH };
        }
        scheduler.markDirty();
        return;
      }

      if (integralHandleDragRef.current) {
        const drag = integralHandleDragRef.current;
        if (drag.pointerId !== e.pointerId) return;
        const dist = Math.hypot(e.clientX - drag.startClientX, e.clientY - drag.startClientY);
        if (dist > 2) drag.moved = true;
        if (drag.mode === "bias") {
          const nextBias = Math.max(-2.5, Math.min(2.5, drag.origBias + (drag.startClientY - e.clientY) * 0.008));
          const nextSlope = Math.max(-2.5, Math.min(2.5, drag.origSlope + (e.clientX - drag.startClientX) * 0.008));
          drag.curBias = nextBias;
          drag.curSlope = nextSlope;
          localIntegralBiasesRef.current.set(drag.id, { bias: nextBias, slope: nextSlope });
        } else {
          const curPpm = xToPpm(xCss, rect.width);
          if (drag.part === "left") {
            const clampedHigh = Math.max(drag.origLow + MIN_BOX_ZOOM_SPAN_PPM, curPpm);
            drag.curHigh = clampedHigh;
          } else {
            const clampedLow = Math.min(drag.origHigh - MIN_BOX_ZOOM_SPAN_PPM, curPpm);
            drag.curLow = clampedLow;
          }
          localIntegralBoundsRef.current.set(drag.id, { ppmHigh: drag.curHigh, ppmLow: drag.curLow });
        }
        layer0DirtyRef.current = true;
        scheduler.markDirty();
        return;
      }

      const isDragging = Boolean(
        phaseDragRef.current ||
          boxZoomDragRef.current ||
          panDragRef.current ||
          insetDragRef.current ||
          integralHandleDragRef.current,
      );
      let hoverChanged = false;
      if (!isDragging) {
        const hitInset = findZoomInsetHitAt(xCss, yCss);
        const nextInsetHov = hitInset ? { id: hitInset.hit.inset.id, part: hitInset.part } : null;
        if (
          hoveredInsetActionRef.current?.id !== nextInsetHov?.id ||
          hoveredInsetActionRef.current?.part !== nextInsetHov?.part
        ) {
          hoveredInsetActionRef.current = nextInsetHov;
          hoverChanged = true;
        }
        const hitIntHandle = findIntegralHandleAt(xCss, yCss, isTouchOrPen(e.pointerType || "mouse"));
        const nextIntHov = hitIntHandle ? { id: hitIntHandle.region.id, part: hitIntHandle.part } : null;
        if (
          hoveredIntegralHandleRef.current?.id !== nextIntHov?.id ||
          hoveredIntegralHandleRef.current?.part !== nextIntHov?.part
        ) {
          hoveredIntegralHandleRef.current = nextIntHov;
          hoverChanged = true;
        }
        const hitStick = findPredictedStickAt(xCss, yCss);
        const nextAtomId = hitStick?.atomId ?? null;
        if (hoveredPredictedAtomRef.current !== nextAtomId) {
          hoveredPredictedAtomRef.current = nextAtomId;
          callbacksRef.current.onHoverPredictedAtom?.(nextAtomId);
          hoverChanged = true;
        }
        const nextPivotHover = isHitOnPivot(xCss, yCss, rect.width, isTouchOrPen(e.pointerType || "mouse"));
        if (hoveredPivotRef.current !== nextPivotHover) {
          hoveredPivotRef.current = nextPivotHover;
          hoverChanged = true;
        }
        const nextKnotHover = findBaselineKnotAt(xCss, yCss, rect.width, isTouchOrPen(e.pointerType || "mouse"));
        if (hoveredBaselineKnotRef.current !== nextKnotHover) {
          hoveredBaselineKnotRef.current = nextKnotHover;
          hoverChanged = true;
        }
        const nextPeakHover =
          !assignModeRef.current && manualPeakModeRef.current
            ? findPeakMarkerNear(xCss, yCss, isTouchOrPen(e.pointerType || "mouse"))
            : null;
        if (hoveredPeakMarkerRef.current?.id !== nextPeakHover?.id) {
          hoveredPeakMarkerRef.current = nextPeakHover;
          hoverChanged = true;
        }
        const nextImpurityHover = findImpurityPillAt(xCss, yCss);
        if (hoveredImpurityIdxRef.current !== nextImpurityHover) {
          hoveredImpurityIdxRef.current = nextImpurityHover;
          hoverChanged = true;
        }
        let nextLitHover: number | null = null;
        if (litPeakHitsRef.current.length > 0) {
          let bestDist = 10;
          for (let i = 0; i < litPeakHitsRef.current.length; i++) {
            const h = litPeakHitsRef.current[i]!;
            if (yCss >= h.topY - 6 && yCss <= h.bottomY + 4) {
              const d = Math.abs(xCss - h.x);
              if (d <= bestDist) {
                bestDist = d;
                nextLitHover = i;
              }
            }
          }
        }
        if (hoveredLitPeakIdxRef.current !== nextLitHover) {
          hoveredLitPeakIdxRef.current = nextLitHover;
          hoverChanged = true;
        }
        updateDynamicCursor();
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

      if (
        hoverChanged ||
        stateRef.current.crosshairEnabled ||
        (!assignModeRef.current && (pivotPickModeRef.current || manualPeakModeRef.current))
      ) {
        scheduler.markDirty();
      }
    };

    const finishPointer = (e: PointerEvent, cancelled: boolean): void => {
      if (canvas.hasPointerCapture(e.pointerId)) {
        canvas.releasePointerCapture(e.pointerId);
      }
      if (e.pointerType === "pen" && activePenIdRef.current === e.pointerId) {
        activePenIdRef.current = null;
        lastPenActiveMsRef.current = performance.now();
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

      if (insetDragRef.current && insetDragRef.current.pointerId === e.pointerId) {
        const drag = insetDragRef.current;
        insetDragRef.current = null;
        if (!cancelled && drag.moved) {
          if (extraInsetsRef.current === undefined) {
            localInsetsRef.current = localInsetsRef.current.map((item) =>
              item.id === drag.id ? drag.curInset : item,
            );
          }
          callbacksRef.current.onUpdateZoomInset?.(drag.curInset);
          if (isTouchOrPen(drag.pointerType)) triggerOsiHaptic("light");
        }
        updateDynamicCursor();
        scheduler.markDirty();
        return;
      }

      if (integralHandleDragRef.current && integralHandleDragRef.current.pointerId === e.pointerId) {
        const drag = integralHandleDragRef.current;
        integralHandleDragRef.current = null;
        if (cancelled) {
          localIntegralBoundsRef.current.delete(drag.id);
          localIntegralBiasesRef.current.set(drag.id, { bias: drag.origBias, slope: drag.origSlope });
          layer0DirtyRef.current = true;
        } else if (drag.moved) {
          if (drag.mode === "bias") {
            callbacksRef.current.onUpdateIntegralBias?.(drag.id, drag.curBias, drag.curSlope);
          } else {
            callbacksRef.current.onUpdateIntegralBounds?.(drag.id, drag.curHigh, drag.curLow);
          }
          if (isTouchOrPen(drag.pointerType)) triggerOsiHaptic("light");
        }
        updateDynamicCursor();
        scheduler.markDirty();
        return;
      }

      if (pivotDragRef.current && pivotDragRef.current.pointerId === e.pointerId) {
        const drag = pivotDragRef.current;
        pivotDragRef.current = null;
        pivotPreviewPpmRef.current = null;
        draggingPhaseRef.current = false;
        const finalPpm = cancelled ? drag.origPivotPpm : drag.currentPpm;
        if (Math.abs(finalPpm - drag.lastEmittedPpm) > 1e-6) {
          callbacksRef.current.onUpdateState({ pivotPpm: finalPpm });
          callbacksRef.current.onPivotPpmChange?.(finalPpm);
        }
        requestBinaryFrame.current();
        if (!cancelled && isTouchOrPen(drag.pointerType)) {
          triggerOsiHaptic("light");
        }
        updateDynamicCursor();
        scheduler.markDirty();
        return;
      }

      if (baselineKnotDragRef.current && baselineKnotDragRef.current.pointerId === e.pointerId) {
        const drag = baselineKnotDragRef.current;
        baselineKnotDragRef.current = null;
        if (!cancelled && drag.moved) {
          const finalKnots = sortBaselineKnots(drag.currentKnots, baselineKnotsPpmRef.current);
          callbacksRef.current.onBaselineKnotsChange?.(finalKnots);
          if (isTouchOrPen(drag.pointerType)) {
            triggerOsiHaptic("light");
          }
        }
        updateDynamicCursor();
        scheduler.markDirty();
        return;
      }

      const activePan = panDragRef.current;
      if (activePan && activePan.pointerId === e.pointerId) {
        panDragRef.current = null;
        const badgeTap = pendingTouchBadge?.pointerId === e.pointerId ? pendingTouchBadge.box : null;
        if (pendingTouchBadge?.pointerId === e.pointerId) pendingTouchBadge = null;

        // Click-without-drag in manualPeakMode or baselineSplineMode (primary button / pen / touch only)
        if (!cancelled && !activePan.moved && activePan.button === 0 && !assignModeRef.current && !e.shiftKey) {
          const rect = cachedRectRef.current;
          const xCss = e.clientX - rect.left;
          const yCss = e.clientY - rect.top;
          const metrics = plotMetricsRef.current;
          const inPlot =
            xCss >= PAD_LEFT && xCss <= rect.width - PAD_RIGHT && yCss >= metrics.padTop && yCss <= metrics.expPlotBottom;
          if (manualPeakModeRef.current && inPlot) {
            const plotW = Math.max(1, rect.width - PAD_LEFT - PAD_RIGHT);
            const rawPpm = xToPpm(xCss, rect.width);
            const snapped = snapToLocalExtremum(envelopeRef.current, rawPpm, plotW, stateRef.current.nucleus);
            callbacksRef.current.onAddManualPeak?.(snapped.ppm);
            if (isTouchOrPen(activePan.pointerType)) triggerOsiHaptic("selection");
            lastTouchTap = null;
            scheduler.markDirty();
            return;
          }
          if (baselineSplineModeRef.current && inPlot) {
            const newPpm = clampPivotPpm(xToPpm(xCss, rect.width));
            const existing = baselineKnotsPpmRef.current ?? [];
            const nextKnots = sortBaselineKnots([...existing, newPpm], existing);
            callbacksRef.current.onBaselineKnotsChange?.(nextKnots);
            if (isTouchOrPen(activePan.pointerType)) triggerOsiHaptic("selection");
            lastTouchTap = null;
            scheduler.markDirty();
            return;
          }
        }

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
          } else if (drag.mode === "inset") {
            const hi = Math.max(leftPpm, rightPpm);
            const lo = Math.min(leftPpm, rightPpm);
            if (hi - lo >= MIN_BOX_ZOOM_SPAN_PPM) {
              const existing = extraInsetsRef.current ?? localInsetsRef.current;
              const slot = existing.length % 3;
              const newInset: ZoomInsetBox = {
                id: `inset_${Date.now().toString(36)}_${Math.random().toString(36).slice(2, 6)}`,
                ppmHigh: hi,
                ppmLow: lo,
                xNorm: [0.04, 0.34, 0.62][slot] ?? 0.04,
                yNorm: 0.04 + Math.floor(existing.length / 3) * 0.08,
                wNorm: 0.34,
                hNorm: 0.34,
                title: `δ ${hi.toFixed(2)}–${lo.toFixed(2)} ppm`,
              };
              if (extraInsetsRef.current === undefined) {
                localInsetsRef.current = [...localInsetsRef.current, newInset];
              }
              callbacksRef.current.onAddZoomInset?.(newInset);
              if (isTouchOrPen(drag.pointerType)) triggerOsiHaptic("selection");
            }
            scheduler.markDirty();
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
      if (hoveredPivotRef.current) {
        hoveredPivotRef.current = false;
        hoverCleared = true;
      }
      if (hoveredBaselineKnotRef.current !== null) {
        hoveredBaselineKnotRef.current = null;
        hoverCleared = true;
      }
      if (hoveredPeakMarkerRef.current !== null) {
        hoveredPeakMarkerRef.current = null;
        hoverCleared = true;
      }
      if (hoveredImpurityIdxRef.current !== null) {
        hoveredImpurityIdxRef.current = null;
        hoverCleared = true;
      }
      if (hoveredLitPeakIdxRef.current !== null) {
        hoveredLitPeakIdxRef.current = null;
        hoverCleared = true;
      }
      if (hoveredIntegralHandleRef.current !== null) {
        hoveredIntegralHandleRef.current = null;
        hoverCleared = true;
      }
      if (hoveredInsetActionRef.current !== null) {
        hoveredInsetActionRef.current = null;
        hoverCleared = true;
      }
      updateDynamicCursor();
      if (
        hoverCleared ||
        stateRef.current.crosshairEnabled ||
        (!assignModeRef.current && (pivotPickModeRef.current || manualPeakModeRef.current))
      ) {
        scheduler.markDirty();
      }
    };

    const onShiftKeyChange = (e: KeyboardEvent): void => {
      if (e.key !== "Shift") return;
      const next = e.type === "keydown";
      if (shiftHeldRef.current !== next) {
        shiftHeldRef.current = next;
        if (!assignModeRef.current && (manualPeakModeRef.current || baselineSplineModeRef.current)) {
          scheduler.markDirty();
        }
      }
    };

    window.addEventListener("keydown", onShiftKeyChange);
    window.addEventListener("keyup", onShiftKeyChange);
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
      window.removeEventListener("keydown", onShiftKeyChange);
      window.removeEventListener("keyup", onShiftKeyChange);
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
            !assignMode && (pivotPickMode || manualPeakMode || baselineSplineMode)
              ? "crosshair"
              : !assignMode && state.activeHud === "phase"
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
          {chromatogramOverlay ? (
            <span className="spectra-pill-badge">
              {chromatogramOverlay.mode === "chiral_mirror"
                ? `Chiral %ee Mirror${chromatogramOverlay.chiralEe ? ` · ${chromatogramOverlay.chiralEe.eePct.toFixed(1)}% ee` : ""}`
                : chromatogramOverlay.title ?? "1D Chromatography (UV-DAD / ELSD)"}
            </span>
          ) : (
            <span className="spectra-pill-badge">
              {state.nucleus} {state.spectrometerMhz.toFixed(1)} MHz · {state.solventName} (
              {state.solventRefMatched && state.solventRefPpm != null
                ? `${state.solventRefPpm.toFixed(2)} ppm · Fulmer 2010`
                : "unreferenced"}
              )
            </span>
          )}
          {!state.loadedFolder && !chromatogramOverlay && (
            <span className="spectra-pill-badge subtle">Synthetic preview</span>
          )}
          {litNmrOverlay && !chromatogramOverlay && (
            <span
              className="spectra-pill-badge"
              style={{
                borderColor: "rgba(13, 148, 136, 0.55)",
                display: "inline-flex",
                alignItems: "center",
                gap: 6,
              }}
              title={litNmrOverlay.overlay_disclaimer || litNmrOverlay.attribution}
            >
              <span>
                Reference Lit Peak Overlay: {litNmrOverlay.compound_name} ({litNmrOverlay.nucleus},{" "}
                {litNmrOverlay.solvent}, {litNmrOverlay.frequency_mhz} MHz · {litNmrOverlay.source_doi || litNmrOverlay.source_id} ·{" "}
                {String(litNmrOverlay.license).toUpperCase()})
              </span>
              {onClearLitNmrOverlay && (
                <button
                  type="button"
                  onClick={onClearLitNmrOverlay}
                  aria-label="Remove Reference Lit Peak Overlay"
                  title="Remove reference literature overlay"
                  style={{
                    border: "none",
                    background: "transparent",
                    color: "inherit",
                    cursor: "pointer",
                    fontWeight: 700,
                    padding: "0 2px",
                  }}
                >
                  ×
                </button>
              )}
            </span>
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
                <span className="hud-hint">Drag: PH0 · ⌥/Right-drag: PH1 · Drag pivot line</span>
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

      {!state.loadedFolder && !assignMode && !chromatogramOverlay && (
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

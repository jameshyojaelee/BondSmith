import { VectorRecorder, toPdf, toSvg } from "./vectorFigure";
import { asIntegralDecimals, DISPLAY_SAVED, INTEGRAL_DECIMALS, integralText, type IntegralDecimals } from "../integralDecimals";
import { TOGGLE_DESCRIPTION } from "./spectraEvents";
import type { PpmRange } from "./publicationRange";
import { CopyLookSettings } from "../components/CopyLookSettings";
import { PaperRangeSettings } from "../components/PaperRangeSettings";
import { LOOK_SHOWN, copyLook, readShown, viewingCopyLook, writeShown } from "../copyLook";
import React, { useCallback, useEffect, useLayoutEffect, useRef, useState, useSyncExternalStore } from "react";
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
import {
  buildHeightLockRecipeKey,
  computePngExportDimensions,
  shouldDisarmInset,
} from "../state/workspaceHelpers";
import { canvasPalette, type ResolvedTheme } from "../theme";
import { MAX_Y_SCALE } from "./heightScale";
import { DemandScheduler, type SchedulerTelemetry } from "./scheduler";
import { attachSpectraTrackpadNormalizer } from "./trackpad";
import { SPECTRA_SHEETS, isSpectraSheet, onSpectraSheet, readSpectraSheet, setSpectraSheet, sheetSize } from "./spectraSheet";

export type ActiveSpectraHud = "none" | "phase" | "baseline";

export type SpectraStackMode = "single" | "overlay" | "stacked" | "split";

export interface SpectraOverlayTrace {
  readonly id: string;
  readonly label: string;
  /** Label for tight places: folder and nucleus only. */
  readonly shortLabel?: string;
  readonly nucleus?: string;
  readonly color: string;
  readonly visible: boolean;
  readonly ppmPoints: readonly number[];
  readonly intensities: readonly number[];
  readonly offsetY?: number;
  readonly ppmOffset?: number;
  readonly scaleY?: number;
}

export type OverlayTrace = SpectraOverlayTrace;

/** One pane of the split view above the active spectrum. */
interface SplitPane {
  readonly id: string;
  readonly top: number;
  readonly bottom: number;
  /** Same nucleus as the active spectrum: the pane follows its ppm window. */
  readonly linked: boolean;
  readonly ppmLeft: number;
  readonly ppmRight: number;
  readonly fullLeft: number;
  readonly fullRight: number;
}

function nucleusKey(nucleus?: string | null): string {
  const plain = (nucleus ?? "").normalize("NFKD").toUpperCase();
  if (plain.includes("DEPT")) return "13C";
  return /\d+[A-Z]+/.exec(plain)?.[0] ?? plain.trim();
}

export interface SpectraAcqMeta {
  readonly folderName?: string | null;
  readonly title?: string | null;
  readonly pulprog?: string | null;
  readonly d1_s?: number | null;
  readonly aq_s?: number | null;
  readonly ns?: number | null;
}

export type SpectraBaselineDisplayMode = "auto" | "fixed";
export type SpectraPeakLabelMode = "center" | "all_peaks";
export type SpectraPeakLabelDecimals = 1 | 2 | 3 | 4;
export type SpectraFontFamily = "mono" | "sans" | "serif";
export type SpectraLabelOrientation = "vertical" | "horizontal";
export type SpectraPeakLabelPlacement = "top" | "above_peak";
export type SpectraIntegralLabelStyle = "plain" | "badge";

export interface SpectraDisplayPrefs {
  readonly showGrid: boolean;
  /** Draw hand-picked peak labels in the color of the automatic ones. */
  readonly onePeakColor: boolean;
  readonly showIntegralBands: boolean;
  readonly showIntegralCurves: boolean;
  /** Empty string uses the active theme's default trace color. */
  readonly traceColor: string;
  readonly traceLineWidth: number;
  readonly baselineMode: SpectraBaselineDisplayMode;
  /** `fixed` keeps peak heights while moving and zooming; `auto` refits them to the visible window. */
  readonly panIntensityMode: "fixed" | "auto";
  readonly baselineOffsetPct: number;
  readonly deptBaselineOffsetPct: number;
  readonly peakLabelMode: SpectraPeakLabelMode;
  /** Multiplicity, J and number of H over every signal. */
  readonly describeSignals: boolean;
  /** M1, M2… next to the shifts. */
  readonly showSignalNames: boolean;
  /** `null` uses nucleus default (2 for 1H, 1 for 13C/other). */
  readonly peakLabelDecimals: SpectraPeakLabelDecimals | null;
  readonly peakLabelOrientation: SpectraLabelOrientation;
  readonly peakLabelPlacement: SpectraPeakLabelPlacement;
  readonly peakLabelFont: SpectraFontFamily;
  readonly peakLabelSize: number;
  readonly peakLabelColor: string;
  readonly integralLabelOrientation: SpectraLabelOrientation;
  readonly integralLabelStyle: SpectraIntegralLabelStyle;
  readonly integralLabelFont: SpectraFontFamily;
  readonly integralLabelSize: number;
  readonly integralDecimals: IntegralDecimals;
  readonly integralLabelColor: string;
}

const DEFAULT_SPECTRA_DISPLAY_PREFS: SpectraDisplayPrefs = {
  showGrid: true,
  onePeakColor: false,
  showIntegralBands: true,
  showIntegralCurves: true,
  traceColor: "",
  traceLineWidth: 0.75,
  baselineMode: "auto",
  panIntensityMode: "fixed",
  baselineOffsetPct: 12,
  deptBaselineOffsetPct: 50,
  peakLabelMode: "center",
  describeSignals: false,
  showSignalNames: true,
  peakLabelDecimals: null,
  peakLabelOrientation: "vertical",
  peakLabelPlacement: "top",
  peakLabelFont: "mono",
  peakLabelSize: 10,
  peakLabelColor: "",
  integralLabelOrientation: "horizontal",
  integralLabelStyle: "plain",
  integralLabelFont: "mono",
  integralLabelSize: 10.5,
  integralDecimals: 1,
  integralLabelColor: "",
};

function resolveSpectraFont(family: SpectraFontFamily, sizePx: number, weight = 600): string {
  const stack =
    family === "sans"
      ? 'Inter, -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif'
      : family === "serif"
        ? 'Georgia, "Times New Roman", serif'
        : '"JetBrains Mono", ui-monospace, monospace';
  return `${weight} ${sizePx.toFixed(1)}px ${stack}`;
}

function layoutMonotonicSlots(
  peakXs: readonly number[],
  minX: number,
  maxX: number,
  minGap: number,
): number[] {
  const n = peakXs.length;
  if (n === 0) return [];
  const xs = peakXs.map((x) => Math.max(minX, Math.min(maxX, x)));
  if (n === 1) return xs;

  for (let pass = 0; pass < 14; pass++) {
    for (let i = 1; i < n; i++) {
      if (xs[i]! < xs[i - 1]! + minGap) {
        xs[i] = xs[i - 1]! + minGap;
      }
    }
    if (xs[n - 1]! > maxX) {
      xs[n - 1] = maxX;
    }
    for (let i = n - 2; i >= 0; i--) {
      if (xs[i]! > xs[i + 1]! - minGap) {
        xs[i] = xs[i + 1]! - minGap;
      }
    }
    if (xs[0]! < minX) {
      xs[0] = minX;
      for (let i = 1; i < n; i++) {
        if (xs[i]! < xs[i - 1]! + minGap) {
          xs[i] = Math.min(maxX, xs[i - 1]! + minGap);
        }
      }
    }
    for (let i = 0; i < n; i++) {
      const lo = i === 0 ? minX : xs[i - 1]! + minGap;
      const hi = i === n - 1 ? maxX : xs[i + 1]! - minGap;
      if (lo <= hi) {
        const target = Math.max(lo, Math.min(hi, peakXs[i]!));
        xs[i] = xs[i]! + (target - xs[i]!) * 0.45;
      }
    }
  }
  xs[0] = Math.max(minX, Math.min(maxX, xs[0]!));
  for (let i = 1; i < n; i++) {
    xs[i] = Math.max(xs[i - 1]! + minGap, Math.min(maxX, xs[i]!));
  }
  if (xs[n - 1]! > maxX) {
    xs[n - 1] = maxX;
    for (let i = n - 2; i >= 0; i--) {
      xs[i] = Math.min(xs[i]!, xs[i + 1]! - minGap);
    }
  }
  return xs;
}

/**
 * Places for labels of one width in a row, left to right: as near to their signals as possible, and a
 * crowded group is centred on its signals. `null` when they do not fit.
 */
function centredSlots(wanted: readonly number[], minX: number, maxX: number, pitch: number): number[] | null {
  const n = wanted.length;
  if ((n - 1) * pitch > maxX - minX) return null;
  const groups: { sum: number; count: number }[] = [];
  const at = (g: { sum: number; count: number }): number => g.sum / g.count;
  wanted.forEach((x, i) => {
    groups.push({ sum: x - i * pitch, count: 1 });
    while (groups.length > 1 && at(groups[groups.length - 2]!) > at(groups[groups.length - 1]!)) {
      const last = groups.pop()!;
      const prev = groups[groups.length - 1]!;
      prev.sum += last.sum;
      prev.count += last.count;
    }
  });
  const out: number[] = [];
  for (const g of groups) {
    const start = Math.max(minX, Math.min(maxX - (n - 1) * pitch, at(g)));
    for (let k = 0; k < g.count; k++) out.push(start + out.length * pitch);
  }
  return out;
}

/** Where the signal is that the axis was referenced to; `null` when there is none. */
function referencePpm(s: SpectraState): number | null {
  const delta = s.manualShiftDeltaPpm;
  if (s.handRef && Math.abs(s.handRef.delta - delta) < 1e-6) return s.handRef.ppm;
  return s.solventRefMatched && s.solventRefPpm != null ? s.solventRefPpm + delta : null;
}

const TRACE_COLOR_SWATCHES: readonly { readonly value: string; readonly label: string }[] = [
  { value: "", label: "Theme default" },
  { value: "#e2e8f0", label: "Slate Light" },
  { value: "#38bdf8", label: "Sky Blue" },
  { value: "#22c55e", label: "Emerald" },
  { value: "#f59e0b", label: "Amber" },
  { value: "#f43f5e", label: "Rose" },
  { value: "#a78bfa", label: "Violet" },
  { value: "#0f172a", label: "Ink Slate" },
];

function isDeptSpectrum(nucleus: string, pulprog: string): boolean {
  const n = (nucleus || "").toUpperCase();
  const p = (pulprog || "").toUpperCase();
  return n.includes("DEPT") || p.includes("DEPT");
}

function readSpectraDisplayPrefs(saved?: string): SpectraDisplayPrefs {
  try {
    const raw = saved ?? readShown("display");
    if (!raw) return DEFAULT_SPECTRA_DISPLAY_PREFS;
    const parsed = JSON.parse(raw) as Partial<SpectraDisplayPrefs> | null;
    if (!parsed || typeof parsed !== "object") return DEFAULT_SPECTRA_DISPLAY_PREFS;
    const lw = Number(parsed.traceLineWidth);
    const offset = Number(parsed.baselineOffsetPct);
    const deptOffset = Number(parsed.deptBaselineOffsetPct);
    const dec = parsed.peakLabelDecimals;
    const peakSize = Number(parsed.peakLabelSize);
    const intSize = Number(parsed.integralLabelSize);
    const parseFont = (v: unknown, fallback: SpectraFontFamily): SpectraFontFamily =>
      v === "mono" || v === "sans" || v === "serif" ? v : fallback;
    return {
      onePeakColor: parsed.onePeakColor === true,
      showGrid:
        typeof parsed.showGrid === "boolean"
          ? parsed.showGrid
          : DEFAULT_SPECTRA_DISPLAY_PREFS.showGrid,
      showIntegralBands:
        typeof parsed.showIntegralBands === "boolean"
          ? parsed.showIntegralBands
          : DEFAULT_SPECTRA_DISPLAY_PREFS.showIntegralBands,
      showIntegralCurves:
        typeof parsed.showIntegralCurves === "boolean"
          ? parsed.showIntegralCurves
          : DEFAULT_SPECTRA_DISPLAY_PREFS.showIntegralCurves,
      traceColor: typeof parsed.traceColor === "string" ? parsed.traceColor : "",
      traceLineWidth: Number.isFinite(lw) ? Math.max(0.5, Math.min(3.0, lw)) : 0.75,
      baselineMode: parsed.baselineMode === "fixed" ? "fixed" : "auto",
      panIntensityMode: parsed.panIntensityMode === "auto" ? "auto" : "fixed",
      baselineOffsetPct: Number.isFinite(offset) ? Math.max(0, Math.min(90, offset)) : 12,
      deptBaselineOffsetPct: Number.isFinite(deptOffset) ? Math.max(0, Math.min(90, deptOffset)) : 50,
      peakLabelMode: parsed.peakLabelMode === "all_peaks" ? "all_peaks" : "center",
      describeSignals: parsed.describeSignals === true,
      showSignalNames: parsed.showSignalNames !== false,
      peakLabelDecimals:
        dec === 1 || dec === 2 || dec === 3 || dec === 4 ? dec : null,
      peakLabelOrientation:
        parsed.peakLabelOrientation === "horizontal" || parsed.peakLabelOrientation === "vertical"
          ? parsed.peakLabelOrientation
          : DEFAULT_SPECTRA_DISPLAY_PREFS.peakLabelOrientation,
      peakLabelPlacement:
        parsed.peakLabelPlacement === "above_peak" || parsed.peakLabelPlacement === "top"
          ? parsed.peakLabelPlacement
          : DEFAULT_SPECTRA_DISPLAY_PREFS.peakLabelPlacement,
      peakLabelFont: parseFont(parsed.peakLabelFont, DEFAULT_SPECTRA_DISPLAY_PREFS.peakLabelFont),
      peakLabelSize: Number.isFinite(peakSize)
        ? Math.max(8, Math.min(16, peakSize))
        : DEFAULT_SPECTRA_DISPLAY_PREFS.peakLabelSize,
      peakLabelColor: typeof parsed.peakLabelColor === "string" ? parsed.peakLabelColor : "",
      integralLabelOrientation:
        parsed.integralLabelOrientation === "vertical" || parsed.integralLabelOrientation === "horizontal"
          ? parsed.integralLabelOrientation
          : DEFAULT_SPECTRA_DISPLAY_PREFS.integralLabelOrientation,
      integralLabelStyle:
        parsed.integralLabelStyle === "badge" || parsed.integralLabelStyle === "plain"
          ? parsed.integralLabelStyle
          : DEFAULT_SPECTRA_DISPLAY_PREFS.integralLabelStyle,
      integralLabelFont: parseFont(
        parsed.integralLabelFont,
        DEFAULT_SPECTRA_DISPLAY_PREFS.integralLabelFont,
      ),
      integralDecimals: asIntegralDecimals(parsed.integralDecimals),
      integralLabelSize: Number.isFinite(intSize)
        ? Math.max(8, Math.min(16, intSize))
        : DEFAULT_SPECTRA_DISPLAY_PREFS.integralLabelSize,
      integralLabelColor:
        typeof parsed.integralLabelColor === "string" ? parsed.integralLabelColor : "",
    };
  } catch {
    return DEFAULT_SPECTRA_DISPLAY_PREFS;
  }
}

function saveSpectraDisplayPrefs(prefs: SpectraDisplayPrefs): void {
  try {
    writeShown("display", JSON.stringify(prefs));
    window.dispatchEvent(new Event(DISPLAY_SAVED));
  } catch {
    // Non-fatal storage error
  }
}

/** What stands between the shift and the peak in the description mode, such as `d, J = 8.7 Hz, 2H`. */
function signalText(m: MultipletDto): string {
  return /\((.*)\)/.exec(m.text ?? "")?.[1] ?? m.multiplicity;
}

/** Nearly every carbon is a singlet, so only a coupling is worth a description there. */
function describedText(m: MultipletDto, nucleus: string): string {
  const text = signalText(m);
  return text.trim() === "s" && !isProtonSpectrum(nucleus) ? "" : text;
}

/** A signal whose peaks were all removed by hand: its integral stays, without peak labels. */
function hasNoPeaks(m: MultipletDto): boolean {
  return m.multiplicity === "m" && (m.lines_hz?.length ?? 0) === 0 && (m.j_hz?.length ?? 0) === 0;
}

function extractMultipletLinePpms(
  m: MultipletDto,
  sfMhz: number,
  manualPeaksInRegion: readonly ManualPeakDto[],
): number[] {
  const out: number[] = [];
  const maybeLinesPpm = (m as MultipletDto & { readonly lines_ppm?: readonly number[] }).lines_ppm;
  if (Array.isArray(maybeLinesPpm) && maybeLinesPpm.length > 0) {
    for (const p of maybeLinesPpm) {
      if (Number.isFinite(p)) out.push(p);
    }
  } else if (Array.isArray(m.lines_hz) && m.lines_hz.length > 0 && Number.isFinite(sfMhz) && sfMhz > 0) {
    for (const hz of m.lines_hz) {
      if (Number.isFinite(hz)) out.push(hz / sfMhz);
    }
  }
  for (const pk of manualPeaksInRegion) {
    if (Number.isFinite(pk.ppm)) out.push(pk.ppm);
  }
  if (out.length === 0 && !hasNoPeaks(m) && Number.isFinite(m.ppm_center)) {
    out.push(m.ppm_center);
  }
  out.sort((a, b) => b - a);
  const deduped: number[] = [];
  for (const p of out) {
    if (deduped.length === 0 || Math.abs(deduped[deduped.length - 1]! - p) > 5e-4) {
      deduped.push(p);
    }
  }
  return deduped;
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
  /** Height of its baseline above the box bottom, in percent. */
  readonly baselinePct?: number;
  /** Window it was created with; Full returns to it. */
  readonly homeHigh?: number;
  readonly homeLow?: number;
  /** Spectrum it belongs to; an inset is not shown over other spectra. */
  readonly source?: string;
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
  /** Counts requests to fit the height to the visible signals. */
  readonly fitHeight?: number;
  readonly ph0Deg: number;
  readonly ph1Deg: number;
  readonly pivotPpm: number;
  readonly arplsEnabled: boolean;
  readonly arplsLog10Lambda: number;
  readonly lbHz: number;
  /** Window function the engine used (`NONE`, `EM`, …). */
  readonly windowFn?: string;
  readonly zfFactor: number;
  readonly manualShiftDeltaPpm: number;
  /** TopSpin's `1r` is on screen instead of the reprocessed FID. */
  readonly topspinShown?: boolean;
  readonly topspinAvailable?: boolean;
  readonly solventName: string;
  readonly solventRefPpm: number | null;
  readonly solventRefMatched: boolean;
  /** How far the solvent reference moved the axis. */
  readonly solventRefDeltaPpm?: number | null;
  /** A signal set to a shift by hand, and the axis correction that came from it. */
  readonly handRef?: { readonly ppm: number; readonly delta: number } | null;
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
  readonly onManualReference: (deltaPpm: number, targetPpm?: number) => void;
  readonly onAnalyzeMultiplets: () => void;
  readonly onAddIntegralRegion: (ppmHigh: number, ppmLow: number) => void;
  readonly onCalibrateIntegral: (id: string, referenceH: number) => void;
  readonly onFullSpectrum: () => void;
  /** Shows the range for a paper. */
  readonly onPublicationRange?: () => void;
  readonly onPickBrukerFolder: () => void;
  readonly onPickBrukerFile: () => void;
  /** Optional multi-file / multi-ZIP picker callback (falls back to `onPickBrukerFile`). */
  readonly onPickBrukerFiles?: () => void;
  readonly onOpenMultiVendorFile?: () => void;
  /** Optional acquisition metadata shown in the compact top strip whenever a spectrum is loaded. */
  readonly acqMeta?: SpectraAcqMeta | null;
  /** Optional callback to open Experimental Text Preview & Copy (`⇧E`). */
  readonly onPreviewExperimental?: () => void;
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
  readonly stackMode?: SpectraStackMode;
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
  /** Optional toggle callback for the toolbar Manual Peak (`K`) button. */
  readonly onToggleManualPeakMode?: (active: boolean) => void;
  /** Manually picked peaks rendered as ticks on the spectrum and hit-testable for deletion. */
  readonly manualPeaks?: readonly ManualPeakDto[];
  /** Fires with the snapped local-extremum ppm when adding a manual peak. */
  readonly onAddManualPeak?: (ppm: number) => void;
  /** Fires when horizontal threshold-drag peak picking finishes in Manual Peak mode. */
  /** `singleLines`: labels stand for separate lines, so only the lines in the range go. */
  readonly onDeletePeaksInRegion?: (ppmHigh: number, ppmLow: number, singleLines: boolean) => void;
  readonly onPickPeaksInRegion?: (
    ppmHigh: number,
    ppmLow: number,
    yThreshold: number,
    marked: readonly number[],
  ) => void;
  /** Fires with the target peak/multiplet id when deleting a peak marker. */
  readonly onDeleteManualPeak?: (peakId: string) => void;
  /** `linePpm` is set when the label stands for one line of the signal, not for the whole signal. */
  readonly onDeleteAutoPeak?: (id: string, linePpm?: number) => void;
  /** Optional 1-click sample study loader displayed on the empty Spectra import card. */
  readonly onLoadSampleStudy?: () => void;
  /** Fires when manual peaks are placed/edited inside an existing integral region to reclassify multiplicity & J. */
  /** Multiplicity and J from the peaks of a signal. */
  readonly onCalculateJ?: (multipletId: string) => void;
  /** Calls a signal a multiplet, without couplings. */
  readonly onSetMultiplet?: (multipletId: string) => void;
  /** Starts to put a signal together peak by peak. */
  readonly onPickFor?: (multipletId: string) => void;
  /** The signal that a click on a peak puts the peak into, or takes it out of. */
  readonly pickingFor?: string | null;
  /** Peaks that would go on with its pattern, in ppm; they are only marked. */
  readonly suggestedPeaks?: readonly number[];
  readonly onToggleSignalPeak?: (ppm: number, reachPpm: number) => void;
  readonly onClassifyMultipletFromPeaks?: (multipletId: string, peakPpms: readonly number[]) => void;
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
  /** Active open study file ID, used to scope inset & vertical-height caches across files. */
  readonly activeFileId?: number | null;
  /** Active spectrum ID within the study, used to scope inset & vertical-height caches. */
  readonly activeSpectrumId?: string;
  /** Filled in by the canvas so the figure export can redraw the current view. */
  readonly renderFigureRef?: React.MutableRefObject<RenderViewFigure | null>;
  /** Optional callback when an integral region's bias/slope tilt is adjusted on canvas. */
  readonly onUpdateIntegralBias?: (multipletId: string, bias: number, slope: number) => void;
  /** Optional controlled per-multiplet integral bias/slope map. */
  readonly integralBiases?: Readonly<Record<string, IntegralBiasParams>>;
  /** Optional WYSIWYG zoom inset boxes (created via Alt+drag or supplied by host). */
  readonly extraInsets?: readonly ZoomInsetBox[];
  readonly onAddZoomInset?: (inset: ZoomInsetBox) => void;
  readonly onShowTopspin?: (show: boolean) => void;
  readonly onUpdateZoomInset?: (inset: ZoomInsetBox) => void;
  readonly onRemoveZoomInset?: (id: string) => void;
  /** Optional 1D Chromatography (UV-DAD / ELSD) or Chiral HPLC/SFC %ee mirror overlay. */
  readonly chromatogramOverlay?: ChromatogramOverlayView | null;
  /** Optional open BMRB / CC BY 4.0 literature reference peak stick overlay on active FID. */
  readonly litNmrOverlay?: LitNmrOverlaySpecDto | null;
  /** Callback to dismiss the active literature NMR reference overlay. */
  readonly onClearLitNmrOverlay?: () => void;
}

const INSET_BASELINE_PCT = 14;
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

/** Room above the plot, and below its axis, on a paper sheet: no toolbars lie over it. */
const SHEET_PAD_TOP = 10;
const SHEET_PAD_BOTTOM = 38;
/** Between a paper sheet and the toolbars or the edge of the window. */
const SHEET_MARGIN = 10;

/** How far outside the number of an integral a click still means that number. */
const INTEGRAL_NUMBER_PAD_PX = 8;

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

/** Whether the trace has a maximum above `threshold` between two horizontal positions. */
function hasPeakAbove(
  env: DecodedNmrEnvelope | null,
  x1: number,
  x2: number,
  plotW: number,
  threshold: number,
): boolean {
  if (!env || env.numBins < 3) return false;
  const last = env.numBins - 1;
  const from = Math.max(1, Math.floor(((x1 - PAD_LEFT) / plotW) * last));
  const to = Math.min(last - 1, Math.ceil(((x2 - PAD_LEFT) / plotW) * last));
  for (let i = from; i <= to; i++) {
    const v = env.minMaxBins[i * 2 + 1]!;
    if (v >= threshold && v >= env.minMaxBins[i * 2 - 1]! && v > env.minMaxBins[i * 2 + 3]!) return true;
  }
  return false;
}

const PHASE_INPUT_COMMIT_DEBOUNCE_MS = 300;

/**
 * One phase angle: a number to type or step by 0.1 degree, and a slider over the whole range. The
 * slider moves by `degPerPx` for each pixel of the pointer, much slower than the pointer itself.
 */
function PhaseControl({
  name,
  value,
  limit,
  degPerPx,
  onDragging,
  onLive,
  onCommit,
}: {
  readonly name: string;
  readonly value: number;
  readonly limit: number;
  readonly degPerPx: number;
  readonly onDragging: (on: boolean) => void;
  readonly onLive: (value: number) => void;
  readonly onCommit: (value: number) => void;
}) {
  const [draft, setDraft] = useState<string | null>(null);
  const commitTimerRef = useRef<number | null>(null);
  const pendingCommitRef = useRef<number | null>(null);
  const onCommitRef = useRef(onCommit);
  onCommitRef.current = onCommit;
  const dragRef = useRef<{ x: number; value: number } | null>(null);
  const clamp = (v: number): number => Math.round(Math.max(-limit, Math.min(limit, v)) * 100) / 100;
  const clearScheduledCommit = (): void => {
    if (commitTimerRef.current !== null) {
      window.clearTimeout(commitTimerRef.current);
      commitTimerRef.current = null;
    }
  };
  const flushCommit = (overrideValue?: number): void => {
    clearScheduledCommit();
    const target = overrideValue !== undefined ? clamp(overrideValue) : pendingCommitRef.current;
    pendingCommitRef.current = null;
    if (target !== null) {
      onCommitRef.current(target);
    }
  };
  const scheduleCommit = (v: number): void => {
    const next = clamp(v);
    onLive(next);
    pendingCommitRef.current = next;
    clearScheduledCommit();
    commitTimerRef.current = window.setTimeout(() => {
      commitTimerRef.current = null;
      const target = pendingCommitRef.current;
      pendingCommitRef.current = null;
      if (target !== null) {
        onCommitRef.current(target);
      }
    }, PHASE_INPUT_COMMIT_DEBOUNCE_MS);
  };
  useEffect(() => {
    return () => {
      clearScheduledCommit();
    };
  }, []);
  const finish = (v: number): void => {
    clearScheduledCommit();
    pendingCommitRef.current = null;
    onDragging(false);
    dragRef.current = null;
    onCommitRef.current(clamp(v));
  };
  return (
    <div className="hud-slider">
      <label className="hud-phase-value">
        <span>{name}</span>
        <input
          type="number"
          step={0.1}
          min={-limit}
          max={limit}
          aria-label={`${name} in degrees`}
          title="Arrow keys: 0.1°, with Shift 1°"
          value={draft ?? value.toFixed(1)}
          onChange={(e) => {
            setDraft(e.target.value);
            const v = Number(e.target.value);
            if (e.target.value.trim() !== "" && Number.isFinite(v)) scheduleCommit(v);
          }}
          onBlur={() => {
            setDraft(null);
            flushCommit();
          }}
          onKeyDown={(e) => {
            const up = e.key === "ArrowUp" ? 1 : e.key === "ArrowDown" ? -1 : 0;
            if (up !== 0) {
              e.preventDefault();
              setDraft(null);
              scheduleCommit(value + up * (e.shiftKey ? 1 : 0.1));
            } else if (e.key === "Enter") {
              e.preventDefault();
              const parsed = draft !== null && draft.trim() !== "" ? Number(draft) : NaN;
              setDraft(null);
              if (Number.isFinite(parsed)) {
                const next = clamp(parsed);
                onLive(next);
                flushCommit(next);
              } else {
                flushCommit();
              }
            }
            e.stopPropagation();
          }}
        />
        <span>°</span>
      </label>
      <input
        type="range"
        aria-label={`${name} slider`}
        min={-limit}
        max={limit}
        step="any"
        value={value}
        title="Drag slowly changes the value; Shift: 10× finer"
        onMouseDown={(e) => {
          // The browser would jump to the pointer.
          e.preventDefault();
          e.currentTarget.focus();
        }}
        onPointerDown={(e) => {
          if (e.button !== 0) return;
          e.currentTarget.setPointerCapture(e.pointerId);
          clearScheduledCommit();
          pendingCommitRef.current = null;
          dragRef.current = { x: e.clientX, value };
          onDragging(true);
        }}
        onPointerMove={(e) => {
          const drag = dragRef.current;
          if (!drag) return;
          drag.value += (e.clientX - drag.x) * degPerPx * (e.shiftKey ? 0.1 : 1);
          drag.value = Math.max(-limit, Math.min(limit, drag.value));
          drag.x = e.clientX;
          onLive(clamp(drag.value));
        }}
        onPointerUp={() => dragRef.current && finish(dragRef.current.value)}
        onPointerCancel={() => dragRef.current && finish(dragRef.current.value)}
        onBlur={() => flushCommit()}
        onKeyDown={(e) => {
          const step =
            e.key === "ArrowUp" || e.key === "ArrowRight" ? 1 : e.key === "ArrowDown" || e.key === "ArrowLeft" ? -1 : 0;
          if (step === 0) return;
          e.preventDefault();
          e.stopPropagation();
          scheduleCommit(value + step * (e.shiftKey ? 1 : 0.1));
        }}
        onChange={() => undefined}
      />
    </div>
  );
}

/** The signal under the pointer: where its buttons go, and the place of its description. */
interface SignalActions {
  readonly id: string;
  readonly x: number;
  readonly y: number;
  readonly mark: { readonly left: number; readonly top: number; readonly width: number; readonly height: number };
}

interface PeakMarkerHit {
  readonly id: string;
  readonly ppm: number;
  readonly x: number;
  readonly labelX: number;
  readonly labelY: number;
  readonly labelW: number;
  readonly labelH?: number;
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

/** How near the pointer must be to the top of a signal to mean that signal. */
const REF_PEAK_REACH_PX = 9;

/** The signal under the pointer, if one stands out of the noise there and can be seen. */
function peakUnderPointer(
  env: DecodedNmrEnvelope | null,
  targetPpm: number,
  plotW: number,
  pxPerUnit: number,
): { readonly ppm: number; readonly yValue: number } | null {
  if (!env || env.numBins < 8) return null;
  const span = env.ppmLeft - env.ppmRight;
  if (Math.abs(span) < 1e-6) return null;
  const n = env.numBins;
  const perPx = (n - 1) / Math.max(1, plotW);
  const center = Math.round(((env.ppmLeft - targetPpm) / span) * (n - 1));
  const reach = Math.max(2, Math.round(REF_PEAK_REACH_PX * perPx));
  const i0 = Math.max(0, center - reach);
  const i1 = Math.min(n - 1, center + reach);
  let best = -1;
  for (let i = i0; i <= i1; i++) {
    if (best < 0 || (env.minMaxBins[i * 2 + 1] ?? 0) > (env.minMaxBins[best * 2 + 1] ?? 0)) best = i;
  }
  // At the edge of the reach it is the slope of a signal that is farther away.
  if (best <= i0 || best >= i1) return null;
  const top = env.minMaxBins[best * 2 + 1] ?? 0;
  const lowest = (from: number, to: number): number => {
    let low = Infinity;
    for (let i = Math.max(0, from); i <= Math.min(n - 1, to); i++) low = Math.min(low, env.minMaxBins[i * 2 + 1] ?? 0);
    return low;
  };
  const rise = top - Math.max(lowest(best - reach, best), lowest(best, best + reach));
  const steps: number[] = [];
  for (let i = 1; i < n; i += 3) steps.push(Math.abs((env.minMaxBins[i * 2 + 1] ?? 0) - (env.minMaxBins[i * 2 - 1] ?? 0)));
  steps.sort((a, b) => a - b);
  const noise = steps[steps.length >> 1] ?? 0;
  if (rise * pxPerUnit < 3 || rise < 6 * noise) return null;
  return { ppm: env.ppmLeft - (best / (n - 1)) * span, yValue: top };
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

export type ViewFigureFormat = "svg" | "pdf" | "png";

/** What goes into a figure of the current view besides the trace itself. */
export interface ViewFigureOptions {
  /** Compound and spectrum name, top left; empty to leave out. */
  readonly title: string;
  /** For example `1H NMR (400 MHz, CDCl3)`, top right; empty to leave out. */
  readonly info: string;
  readonly peakLabels: boolean;
  readonly integrals: boolean;
  readonly axisLabel: boolean;
  readonly insets: boolean;
  /** The signal the axis was referenced to, in blue. */
  readonly reference: boolean;
  /** Hand-picked and automatic peak labels look the same. */
  readonly onePeakColor: boolean;
  readonly transparent: boolean;
  /** Another range than on screen, as high as it fits. */
  readonly range?: PpmRange;
}

/** Draws the spectrum exactly as it is on screen (range, height, colors, labels) into a file. */
export type RenderViewFigure = (format: ViewFigureFormat, opts: ViewFigureOptions) => Promise<Uint8Array>;

const NO_PEAKS: readonly number[] = [];

export const SpectraCanvas: React.FC<SpectraCanvasProps> = ({
  activeFileId = null,
  activeSpectrumId,
  renderFigureRef,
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
  onPublicationRange,
  onPickBrukerFolder,
  onPickBrukerFile,
  onPickBrukerFiles,
  onOpenMultiVendorFile,
  acqMeta = null,
  onPreviewExperimental,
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
  onToggleManualPeakMode,
  manualPeaks,
  onAddManualPeak,
  onDeletePeaksInRegion,
  onPickPeaksInRegion,
  onDeleteManualPeak,
  onDeleteAutoPeak,
  onLoadSampleStudy,
  onCalculateJ,
  onSetMultiplet,
  onPickFor,
  pickingFor = null,
  suggestedPeaks = NO_PEAKS,
  onToggleSignalPeak,
  onClassifyMultipletFromPeaks,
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
  onShowTopspin,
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
  const sheet = useSyncExternalStore(onSpectraSheet, readSpectraSheet);
  /** Where the drawing lies in the stage and how much it is scaled: `x = left + k * (its own x)`. */
  const placeRef = useRef<{ left: number; top: number; k: number; paper: boolean }>({ left: 0, top: 0, k: 1, paper: false });
  const layoutSheetRef = useRef<() => void>(() => undefined);
  /** Place and size of the drawing in its own pixels. */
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
  /** Armed by the Inset button: the next drag over the spectrum adds a zoom inset. */
  const [insetArmed, setInsetArmed] = useState(false);
  const insetArmedRef = useRef(false);
  insetArmedRef.current = insetArmed;
  const activeFileIdRef = useRef<number | null>(activeFileId);
  activeFileIdRef.current = activeFileId;
  const activeSpectrumIdRef = useRef<string | undefined>(activeSpectrumId);
  activeSpectrumIdRef.current = activeSpectrumId;
  const localIntegralBoundsRef = useRef<Map<string, { ppmHigh: number; ppmLow: number }>>(new Map());
  const localIntegralBiasesRef = useRef<Map<string, IntegralBiasParams>>(new Map());
  const hoveredIntegralHandleRef = useRef<{ id: string; part: "left" | "right" | "bias" } | null>(null);
  const hoveredInsetActionRef = useRef<{ id: string; part: "move" | "resize" | "close" } | null>(null);
  const hoveredIntegralNumberRef = useRef<string | null>(null);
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
  const splitPanesRef = useRef<readonly SplitPane[]>([]);
  /** Top of the active spectrum's plot; lower than the toolbar edge when panes sit above it. */
  const primaryTopRef = useRef<number | null>(null);
  const paneWindowsRef = useRef<Map<string, { readonly left: number; readonly right: number }>>(new Map());
  const paneYScaleRef = useRef<Map<string, number>>(new Map());
  const hoverPaneIdRef = useRef<string | null>(null);
  const paneDragRef = useRef<{
    readonly pointerId: number;
    readonly pane: SplitPane;
    readonly startX: number;
    curX: number;
    readonly zoom: boolean;
  } | null>(null);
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
  const [localManualPeakMode, setLocalManualPeakMode] = useState<boolean>(false);
  const effectiveManualPeakMode = onToggleManualPeakMode ? manualPeakMode : (manualPeakMode || localManualPeakMode);
  const manualPeakModeRef = useRef<boolean>(effectiveManualPeakMode);
  manualPeakModeRef.current = effectiveManualPeakMode;
  const pickingForRef = useRef<string | null>(pickingFor);
  pickingForRef.current = pickingFor;
  const suggestedPeaksRef = useRef(suggestedPeaks);
  suggestedPeaksRef.current = suggestedPeaks;
  useEffect(() => {
    schedulerRef.current?.markDirty();
  }, [pickingFor, suggestedPeaks]);
  const [displayPrefs, setDisplayPrefs] = useState<SpectraDisplayPrefs>(() => readSpectraDisplayPrefs());
  const displayPrefsRef = useRef<SpectraDisplayPrefs>(displayPrefs);
  displayPrefsRef.current = displayPrefs;
  // The buttons beside the description of a signal, while the pointer is on either.
  const [signalActions, setSignalActions] = useState<SignalActions | null>(null);
  const signalActionsTimerRef = useRef<number | null>(null);
  const keepSignalActions = useCallback((next: SignalActions | null) => {
    if (signalActionsTimerRef.current !== null) window.clearTimeout(signalActionsTimerRef.current);
    signalActionsTimerRef.current = null;
    if (next) setSignalActions((cur) => (cur?.id === next.id ? cur : next));
    else signalActionsTimerRef.current = window.setTimeout(() => setSignalActions(null), 300);
  }, []);
  const [displayPopoverOpen, setDisplayPopoverOpen] = useState<boolean>(false);
  const [displayPopoverTab, setDisplayPopoverTab] = useState<"trace" | "peaks" | "integrals" | "range">("trace");
  const [dismissedImportCard, setDismissedImportCard] = useState<boolean>(false);
  const hasLoadedSpectrum = Boolean(
    (state.loadedFolder && state.loadedFolder.trim().length > 0) ||
      (state.rawSha256 && state.rawSha256.trim().length > 0),
  );
  const hasLoadedSpectrumRef = useRef<boolean>(hasLoadedSpectrum);
  hasLoadedSpectrumRef.current = hasLoadedSpectrum;
  const prevHasLoadedSpectrumRef = useRef<boolean>(hasLoadedSpectrum);
  const updateDisplayPrefs = (patch: Partial<SpectraDisplayPrefs>): void => {
    const next: SpectraDisplayPrefs = { ...displayPrefsRef.current, ...patch };
    displayPrefsRef.current = next;
    saveSpectraDisplayPrefs(next);
    setDisplayPrefs(next);
  };
  // The settings of copies are viewed on the screen, or no longer.
  useEffect(() => {
    const onShown = (): void => {
      const next = { ...readSpectraDisplayPrefs(), panIntensityMode: displayPrefsRef.current.panIntensityMode };
      displayPrefsRef.current = next;
      setDisplayPrefs(next);
      if (viewingCopyLook()) setDisplayPopoverOpen(true);
      layer0DirtyRef.current = true;
      schedulerRef.current?.markDirty();
    };
    window.addEventListener(LOOK_SHOWN, onShown);
    return () => window.removeEventListener(LOOK_SHOWN, onShown);
  }, []);
  const toggleDescription = (): void => {
    setSignalActions(null);
    updateDisplayPrefs({ describeSignals: !displayPrefsRef.current.describeSignals });
    layer0DirtyRef.current = true;
    schedulerRef.current?.markDirty();
  };
  const toggleDescriptionRef = useRef(toggleDescription);
  toggleDescriptionRef.current = toggleDescription;
  useEffect(() => {
    const onKey = (): void => toggleDescriptionRef.current();
    window.addEventListener(TOGGLE_DESCRIPTION, onKey);
    return () => window.removeEventListener(TOGGLE_DESCRIPTION, onKey);
  }, []);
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
  const peakThresholdDragRef = useRef<{
    pointerId: number;
    pointerType: string;
    startX: number;
    curX: number;
    curY: number;
    /** Started with Shift: the range deletes marked peaks whatever its height. */
    remove: boolean;
    active: boolean;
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
  const rulerRef = useRef<HTMLDivElement | null>(null);
  const draggingLambdaRef = useRef<boolean>(false);
  const inFlightRef = useRef<boolean>(false);
  /** Vertical scale on screen, kept while moving and zooming with a fixed height. */
  const heightLockRef = useRef<{
    readonly sourceKey: string;
    readonly recipeKey: string;
    readonly fitHeight: number;
    /** Highest signal of the last window, to notice a change of units after reprocessing. */
    readonly windowMax: number;
    readonly yMin: number;
    readonly yMax: number;
  } | null>(null);
  const queuedRequestRef = useRef<boolean>(false);

  const [lastIpcMs, setLastIpcMs] = useState<number>(0);
  const [lastPayloadBytes, setLastPayloadBytes] = useState<number>(0);
  const [refPopover, setRefPopover] = useState<{ clickedPpm: number; x: number; y: number } | null>(null);
  const [refDraft, setRefDraft] = useState<string>("7.26");
  const [calPopover, setCalPopover] = useState<{ id: string; label: string; x: number; y: number; at: number } | null>(null);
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
    onDeletePeaksInRegion,
    onPickPeaksInRegion,
    onDeleteManualPeak,
    onDeleteAutoPeak,
    onToggleSignalPeak,
    onClassifyMultipletFromPeaks,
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
    onDeletePeaksInRegion,
    onPickPeaksInRegion,
    onDeleteManualPeak,
    onDeleteAutoPeak,
    onToggleSignalPeak,
    onClassifyMultipletFromPeaks,
    onBaselineKnotsChange,
    onUpdateIntegralBounds,
    onUpdateIntegralBias,
    onAddZoomInset,
    onUpdateZoomInset,
    onRemoveZoomInset,
  };

  const requestBinaryFrame = useRef<() => void>(() => {});

  // PH1 turns about the highest signal in view, unless another point was chosen: the left edge, where
  // a new phase starts, would turn every signal at once.
  useEffect(() => {
    const env = envelopeRef.current;
    if (state.activeHud !== "phase" || !env || draggingPhaseRef.current) return;
    if (Math.abs(state.pivotPpm - state.fullPpmLeft) > 0.01) return;
    let top = 0;
    let at = -1;
    for (let i = 0; i < env.numBins; i++) {
      const v = env.minMaxBins[i * 2 + 1] ?? 0;
      if (v > top) {
        top = v;
        at = i;
      }
    }
    if (at < 0) return;
    const ppm = env.ppmLeft - ((at + 0.5) / env.numBins) * (env.ppmLeft - env.ppmRight);
    callbacksRef.current.onUpdateState({ pivotPpm: Number(ppm.toFixed(3)) });
  }, [state.activeHud, state.pivotPpm, state.fullPpmLeft, state.recipeVersion]);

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
        const cssW = Math.max(320, Math.floor(placeRef.current.paper ? cachedRectRef.current.width : (container?.clientWidth ?? 900)));
        // Two bins per CSS pixel even on 1x displays, so narrow peaks keep their shape.
        const dpr = 2;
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
        // The engine reports the extrema of the visible window. With `auto` they always set the
        // height. With `fixed` the height is taken from the whole spectrum and stays the same while
        // moving and zooming, until "Fit Vertical Height" is asked for.
        const eps = 1e-4 * Math.abs(s.fullPpmLeft - s.fullPpmRight);
        const whole = req.ppm_left >= s.fullPpmLeft - eps && req.ppm_right <= s.fullPpmRight + eps;
        const sourceKey = [
          activeFileIdRef.current ?? "",
          activeSpectrumIdRef.current ?? "",
          s.loadedFolder,
          s.rawSha256,
          s.nucleus,
        ].join("|");
        const recipeKey = buildHeightLockRecipeKey(s);
        const windowMax = Math.max(1e-30, Math.abs(envelope.yMax), Math.abs(envelope.yMin));
        const lock = heightLockRef.current;
        const held =
          displayPrefsRef.current.panIntensityMode === "fixed" &&
          !whole &&
          lock !== null &&
          lock.sourceKey === sourceKey &&
          lock.fitHeight === (s.fitHeight ?? 0);
        // Reprocessing can change the units: then keep the height relative to the visible signals.
        const units = held && lock.recipeKey !== recipeKey ? windowMax / lock.windowMax : 1;
        const yMin = held ? lock.yMin * units : envelope.yMin;
        const yMax = held ? lock.yMax * units : envelope.yMax;
        heightLockRef.current = {
          sourceKey,
          recipeKey,
          fitHeight: s.fitHeight ?? 0,
          windowMax,
          yMin,
          yMax,
        };
        envelopeRef.current = held ? { ...envelope, yMin, yMax } : envelope;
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
    state.fitHeight,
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
  }, [state.activeHud, state.loadedFolder, state.rawSha256, state.digmod, state.autoPhaseMethod, acqMeta, assignMode]);

  useEffect(() => {
    if (prevHasLoadedSpectrumRef.current && !hasLoadedSpectrum) {
      setDismissedImportCard(false);
    }
    prevHasLoadedSpectrumRef.current = hasLoadedSpectrum;
  }, [hasLoadedSpectrum]);

  useEffect(() => {
    if (assignMode) {
      setRefPopover(null);
      setCalPopover(null);
      setDisplayPopoverOpen(false);
    }
  }, [assignMode]);

  useEffect(() => {
    if (
      !onToggleManualPeakMode &&
      localManualPeakMode &&
      (state.boxZoomActive || state.integrateActive || state.manualRefActive || state.activeHud !== "none")
    ) {
      setLocalManualPeakMode(false);
    }
  }, [
    onToggleManualPeakMode,
    localManualPeakMode,
    state.boxZoomActive,
    state.integrateActive,
    state.manualRefActive,
    state.activeHud,
  ]);

  useEffect(() => {
    if (
      insetArmed &&
      shouldDisarmInset({
        boxZoomActive: state.boxZoomActive,
        integrateActive: state.integrateActive,
        manualRefActive: state.manualRefActive,
        activeHud: state.activeHud,
        manualPeakMode: effectiveManualPeakMode,
        pivotPickMode,
        assignMode,
      })
    ) {
      insetArmedRef.current = false;
      setInsetArmed(false);
    }
  }, [
    insetArmed,
    state.boxZoomActive,
    state.integrateActive,
    state.manualRefActive,
    state.activeHud,
    effectiveManualPeakMode,
    pivotPickMode,
    assignMode,
  ]);

  useEffect(() => {
    const onEsc = (e: KeyboardEvent): void => {
      if (e.key === "Escape") {
        if (peakThresholdDragRef.current) {
          peakThresholdDragRef.current = null;
          schedulerRef.current?.markDirty();
        }
        if (insetArmedRef.current) {
          insetArmedRef.current = false;
          setInsetArmed(false);
        }
        if (displayPopoverOpen) setDisplayPopoverOpen(false);
        if (!onToggleManualPeakMode && localManualPeakMode) setLocalManualPeakMode(false);
      }
    };
    // Capture phase: the app's own Esc handler re-renders, which would replace this listener before it runs.
    window.addEventListener("keydown", onEsc, true);
    return () => window.removeEventListener("keydown", onEsc, true);
  }, [displayPopoverOpen, localManualPeakMode, onToggleManualPeakMode]);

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
    state.pulprog,
    state.loadedFolder,
    state.rawSha256,
    printPreviewLock,
    theme,
    displayPrefs,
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
    effectiveManualPeakMode,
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
      const paper = assignModeRef.current ? null : sheetSize(readSpectraSheet());
      container.classList.toggle("has-paper", paper !== null);
      if (!paper) {
        placeRef.current = { left: 0, top: 0, k: 1, paper: false };
        cachedRectRef.current = { left: r.left, top: r.top, width: r.width, height: r.height };
        canvas.removeAttribute("data-paper");
        for (const side of ["left", "top", "width", "height"] as const) canvas.style[side] = "";
        return;
      }
      // Paper keeps its own size in the drawing; only its picture is scaled to the free room.
      const hud = topHudRef.current?.getBoundingClientRect();
      const dock = hudDockRef.current?.getBoundingClientRect();
      const from = (hud && hud.height > 0 ? hud.bottom - r.top : 0) + SHEET_MARGIN;
      const to = (dock && dock.height > 0 ? dock.top - r.top : r.height) - SHEET_MARGIN;
      const k = Math.max(0.1, Math.min((r.width - 2 * SHEET_MARGIN) / paper.width, (to - from) / paper.height));
      const left = (r.width - paper.width * k) / 2;
      const top = Math.max(from, from + (to - from - paper.height * k) / 2);
      placeRef.current = { left, top, k, paper: true };
      cachedRectRef.current = { left: (r.left + left) / k, top: (r.top + top) / k, ...paper };
      canvas.dataset.paper = "true";
      canvas.style.left = `${left}px`;
      canvas.style.top = `${top}px`;
      canvas.style.width = `${paper.width * k}px`;
      canvas.style.height = `${paper.height * k}px`;
    };
    refreshCachedRect();
    layoutSheetRef.current = () => {
      refreshCachedRect();
      layer0DirtyRef.current = true;
      schedulerRef.current?.markDirty();
      requestBinaryFrame.current();
    };
    const screenPads = (): readonly [number, number] =>
      placeRef.current.paper
        ? [SHEET_PAD_TOP, SHEET_PAD_BOTTOM]
        : [
            padTopFor(topHudHeightRef.current, assignModeRef.current),
            padBottomFor(stateRef.current.activeHud, dockHeightRef.current, assignModeRef.current),
          ];

    // On scaled paper the pointer is given in the pixels of the drawing.
    const onPaper = new WeakMap<object, (e: never) => void>();
    const inSheet = <E extends MouseEvent>(handler: (e: E) => void): ((e: E) => void) => {
      const known = onPaper.get(handler) as ((e: E) => void) | undefined;
      if (known) return known;
      const scaled = (e: E): void => {
        const { k } = placeRef.current;
        if (k === 1) {
          handler(e);
          return;
        }
        handler(
          new Proxy(e, {
            get: (target, key) => {
              const value: unknown = Reflect.get(target, key, target);
              if (key === "clientX" || key === "clientY") return (value as number) / k;
              return typeof value === "function" ? (value as (...a: unknown[]) => unknown).bind(target) : value;
            },
          }),
        );
      };
      onPaper.set(handler, scaled);
      return scaled;
    };

    const xToPpm = (xCss: number, cssW: number): number => {
      const plotW = Math.max(1, cssW - PAD_LEFT - PAD_RIGHT);
      const frac = Math.max(0, Math.min(1, (xCss - PAD_LEFT) / plotW));
      const s = stateRef.current;
      const left = envelopeRef.current?.ppmLeft ?? s.ppmLeft;
      const right = envelopeRef.current?.ppmRight ?? s.ppmRight;
      return left - frac * (left - right);
    };

    const refPeakAt = (xCss: number, cssW: number): { readonly ppm: number; readonly yValue: number } | null => {
      const env = envelopeRef.current;
      const range = plotMetricsRef.current.activeYRange / (env ? Math.max(1e-6, Math.abs(env.yMax), Math.abs(env.yMin)) : 1);
      return peakUnderPointer(env, xToPpm(xCss, cssW), Math.max(1, cssW - PAD_LEFT - PAD_RIGHT), range);
    };

    /** The top of a signal from the data itself, near a place read from the screen. */
    const exactPeak = async (ppm: number, cssW: number): Promise<number> => {
      const s = stateRef.current;
      const perPx = Math.abs(xToPpm(PAD_LEFT, cssW) - xToPpm(cssW - PAD_RIGHT, cssW)) / Math.max(1, cssW - PAD_LEFT - PAD_RIGHT);
      const half = Math.max(0.002, 1.5 * perPx);
      try {
        const { envelope } = await fetchSpectraFrameBinary({
          num_bins: 512,
          ppm_left: ppm + half,
          ppm_right: ppm - half,
          ph0_deg: s.ph0Deg,
          ph1_deg: s.ph1Deg,
          pivot_ppm: s.pivotPpm,
          arpls_enabled: s.arplsEnabled,
          arpls_log10_lambda: s.arplsLog10Lambda,
          solvent_ref_ppm: s.solventRefPpm,
          dragging_phase: false,
        });
        const top = (i: number): number => envelope.minMaxBins[i * 2 + 1] ?? 0;
        let first = 0;
        for (let i = 1; i < envelope.numBins; i++) if (top(i) > top(first)) first = i;
        let last = first;
        while (last + 1 < envelope.numBins && top(last + 1) === top(first)) last++;
        const at = (first + last) / 2 / Math.max(1, envelope.numBins - 1);
        return envelope.ppmLeft - at * (envelope.ppmLeft - envelope.ppmRight);
      } catch {
        return ppm;
      }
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
    /** Overlay columns per CSS pixel. */
    let overlayRes = 1;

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
      const ppmOffset =
        trace.ppmOffset !== undefined && Number.isFinite(trace.ppmOffset) ? trace.ppmOffset : 0;
      const scaleY =
        trace.scaleY !== undefined && Number.isFinite(trace.scaleY)
          ? Math.max(0, trace.scaleY)
          : 1;
      const stats = computeTraceAmplitudeStats(trace.intensities);
      const yPxPerUnit = (yRangePx * scaleY) / stats.maxAbs;

      const searchPpmL = ppmL - ppmOffset;
      const searchPpmR = ppmR - ppmOffset;
      const order = detectMonotonicOrder(trace.ppmPoints, len);
      let startIdx = 0;
      let endIdx = len - 1;
      if (order === "desc") {
        const range = binarySearchDescendingRange(trace.ppmPoints, len, searchPpmL, searchPpmR);
        startIdx = range.start;
        endIdx = range.end;
      } else if (order === "asc") {
        const range = binarySearchAscendingRange(trace.ppmPoints, len, searchPpmL, searchPpmR);
        startIdx = range.start;
        endIdx = range.end;
      }

      const visibleCount = endIdx - startIdx + 1;
      if (visibleCount <= 0) return;

      ctx.save();
      ctx.strokeStyle = resolveOverlayColor(trace.color || fallbackColor, darkMode);
      // Same as the active trace: never stroke below one device pixel, or the line shows dots.
      const minWidth = 1.05 / Math.max(0.1, Math.abs(ctx.getTransform().a) || 1);
      ctx.globalAlpha = lineWidth < minWidth ? alpha * (lineWidth / minWidth) : alpha;
      ctx.lineWidth = Math.max(minWidth, lineWidth);
      ctx.lineJoin = "round";
      ctx.beginPath();

      const nCols = Math.max(1, Math.ceil(plotW * overlayRes));
      const colW = plotW / nCols;
      if (order !== "none" && visibleCount > nCols * 2.5) {
        if (bucketMin.length < nCols) {
          bucketMin = new Float32Array(nCols);
          bucketMax = new Float32Array(nCols);
          bucketHas = new Uint8Array(nCols);
        }
        bucketHas.fill(0, 0, nCols);

        for (let i = startIdx; i <= endIdx; i++) {
          const rawPpm = trace.ppmPoints[i]!;
          const val = trace.intensities[i]!;
          if (!Number.isFinite(rawPpm) || !Number.isFinite(val)) continue;
          const ppm = rawPpm + ppmOffset;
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
        let prevY = baseY;
        for (let col = 0; col < nCols; col++) {
          if (bucketHas[col] === 0) continue;
          const x = PAD_LEFT + (col + 0.5) * colW;
          const yLow = baseY - bucketMin[col]! * yPxPerUnit;
          const yHigh = baseY - bucketMax[col]! * yPxPerUnit;
          const highFirst = started && Math.abs(prevY - yHigh) < Math.abs(prevY - yLow);
          const yEnter = highFirst ? yHigh : yLow;
          const yExit = highFirst ? yLow : yHigh;
          if (!started) ctx.moveTo(x - 0.4 * colW, yEnter);
          else if ((yEnter - prevY) * (yExit - yEnter) < 0) ctx.lineTo(x - 0.4 * colW, yEnter);
          ctx.lineTo(x + 0.4 * colW, yExit);
          started = true;
          prevY = yExit;
        }
      } else {
        let started = false;
        for (let i = startIdx; i <= endIdx; i++) {
          const rawPpm = trace.ppmPoints[i]!;
          const val = trace.intensities[i]!;
          if (!Number.isFinite(rawPpm) || !Number.isFinite(val)) {
            started = false;
            continue;
          }
          const ppm = rawPpm + ppmOffset;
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
      traceLineWidth: number,
      left = PAD_LEFT,
    ): void => {
      const bins = env.minMaxBins;
      const n = env.numBins;
      // Without a spectrum the engine answers with a sample one: an empty compound shows only the axis.
      if (n <= 0 || !hasLoadedSpectrumRef.current) return;
      const maxAbs = Math.max(1e-6, Math.abs(env.yMax), Math.abs(env.yMin));
      const yPxPerUnit = yRangePx / maxAbs;

      ctx.strokeStyle = isPrint ? "#000000" : traceColor;
      const lineWidth = isPrint ? Math.min(1.0, traceLineWidth) : traceLineWidth;
      // Browsers draw strokes thinner than one device pixel as separate hairline segments that
      // overlap at every vertex, which shows up as dots. Stroke just above one device pixel and
      // lower the opacity instead: same visual weight, no dots.
      const minWidth = 1.05 / Math.max(0.1, Math.abs(ctx.getTransform().a) || 1);
      const prevAlpha = ctx.globalAlpha;
      if (!isPrint && lineWidth < minWidth) {
        ctx.lineWidth = minWidth;
        ctx.globalAlpha = prevAlpha * (lineWidth / minWidth);
      } else {
        ctx.lineWidth = lineWidth;
      }
      ctx.lineJoin = "round";
      ctx.lineCap = "round";
      ctx.beginPath();

      // Within a bin the trace runs from one extremum to the other across the bin width. Drawing
      // that as a slanted segment (not a vertical bar) keeps the flanks thin and free of steps.
      const halfBinPx = (0.4 * plotW) / Math.max(1, n - 1);
      let prevY = baseY;
      for (let i = 0; i < n; i++) {
        const x = left + (i / Math.max(1, n - 1)) * plotW;
        const vMin = bins[i * 2]!;
        const vMax = bins[i * 2 + 1]!;
        const yLow = baseY - vMin * yPxPerUnit;
        const yHigh = baseY - vMax * yPxPerUnit;
        const isPointSample = Math.abs(yHigh - yLow) < 0.25;
        if (isPointSample) {
          if (i === 0) ctx.moveTo(x, yHigh);
          else ctx.lineTo(x, yHigh);
          prevY = yHigh;
          continue;
        }
        // Enter each bin at the extremum nearest to where the previous bin ended. A fixed
        // min -> max order doubles back on every falling flank and thickens the trace.
        const highFirst = i > 0 && Math.abs(prevY - yHigh) < Math.abs(prevY - yLow);
        const yEnter = highFirst ? yHigh : yLow;
        const yExit = highFirst ? yLow : yHigh;
        if (i === 0) ctx.moveTo(x - halfBinPx, yEnter);
        // On a steady slope the entry point adds nothing but a small kink, so skip it.
        else if ((yEnter - prevY) * (yExit - yEnter) < 0) ctx.lineTo(x - halfBinPx, yEnter);
        ctx.lineTo(x + halfBinPx, yExit);
        prevY = yExit;
      }
      ctx.stroke();
      ctx.globalAlpha = prevAlpha;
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
    /** Counts redraws of the main view; insets redraw with it. */
    let layer0Version = 0;
    const rasterizeLayer0 = (
      cssW: number,
      cssH: number,
      dpr: number,
      outerTop: number,
      padBottom: number,
      figure?: { readonly ctx: CanvasRenderingContext2D; readonly opts: ViewFigureOptions },
      /** Draw a zoom inset: into `canvas` for the screen, or at `(ox, oy)` of the figure. */
      view?: { readonly canvas?: HTMLCanvasElement; readonly ox: number; readonly oy: number },
    ): void => {
      const target = view?.canvas ?? layer0;
      const targetW = Math.max(1, Math.round(cssW * dpr));
      const targetH = Math.max(1, Math.round(cssH * dpr));
      if (!figure && (target.width !== targetW || target.height !== targetH)) {
        target.width = targetW;
        target.height = targetH;
      }
      const ctx = figure ? figure.ctx : target.getContext("2d");
      if (!ctx) return;

      const s = stateRef.current;
      const isPrint = printLockRef.current;
      // Figures go on white paper, whatever the app theme is.
      const resolvedTheme = figure ? "light" : themeRef.current;
      const pal = canvasPalette(resolvedTheme);
      const plotW = Math.max(1, cssW - PAD_LEFT - PAD_RIGHT);
      const axisY = cssH - padBottom;
      overlayRes = figure ? 3 : dpr;
      // Split view: the active spectrum keeps the bottom pane, with everything drawn for it below
      // confined there by `padTop`; the other spectra take equal panes above.
      const splitTraces =
        stackModeRef.current === "split"
          ? (overlayTracesRef.current ?? []).filter(
              (t) => t.visible && t.ppmPoints.length > 0 && t.intensities.length > 0,
            )
          : [];
      const paneH = (axisY - outerTop) / (splitTraces.length + 1);
      const padTop = splitTraces.length > 0 ? Math.round(axisY - paneH) : outerTop;
      if (!figure) primaryTopRef.current = padTop;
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
        mode === "single" || mode === "split"
          ? []
          : rawOverlays.filter(
              (t) => t.visible && t.ppmPoints.length > 0 && t.intensities.length > 0,
            );
      const isStacked = mode === "stacked" && visibleOverlays.length > 0;
      const isOverlay = mode === "overlay" && visibleOverlays.length > 0;

      const mults = multipletsRef.current;
      const prefs = displayPrefsRef.current;
      const isDept = isDeptSpectrum(s.nucleus, s.pulprog);
      const effectiveBaselineOffsetPct = isDept ? prefs.deptBaselineOffsetPct : prefs.baselineOffsetPct;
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
        : prefs.baselineMode === "fixed"
          ? expPlotBottom - (effectiveBaselineOffsetPct / 100) * expPlotH
          : padTop + expPlotH * (hasNegativePeaks ? 0.56 : 0.84);
      // Whole descriptions are long: the tallest peak ends below them.
      const describe = prefs.describeSignals && !isStacked && !isPrint && !assignModeRef.current;
      const describedH = describe
        ? (Math.max(0, ...mults.map((m) => describedText(m, s.nucleus).length)) + (prefs.showSignalNames ? 10 : 7)) * prefs.peakLabelSize * 0.62 + 40
        : 0;
      const singleYRange = Math.min(
        expPlotH * (hasNegativePeaks || isDept ? 0.42 : 0.72),
        describe
          ? Math.max(60, activeBaselineY - padTop - describedH)
          : // In a low view the top row of names and shifts stays free as well.
            prefs.showSignalNames && mults.length > 0 && prefs.peakLabelPlacement !== "above_peak"
            ? Math.max(60, activeBaselineY - padTop - prefs.peakLabelSize * 4.5 - 26)
            : Infinity,
      );
      const primaryActiveYRange = isStacked
        ? laneH * (hasNegativePeaks ? 0.40 : 0.78) * s.yScale
        : singleYRange * s.yScale;
      const resolvedPrimaryTraceColor = isPrint ? "#000000" : prefs.traceColor || pal.trace;
      const resolvedPrimaryLineWidth = prefs.traceLineWidth;
      plotMetricsRef.current = {
        padTop,
        expPlotBottom,
        expPlotH,
        activeBaselineY,
        activeYRange: primaryActiveYRange,
        hasNegativePeaks,
      };

      ctx.save();
      ctx.setTransform(dpr, 0, 0, dpr, figure ? (view?.ox ?? 0) * dpr : 0, figure ? (view?.oy ?? 0) * dpr : 0);

      ctx.fillStyle = isPrint || figure ? "#FFFFFF" : pal.paper;
      if (!figure?.opts.transparent) ctx.fillRect(0, 0, cssW, cssH);

      // Optional 1D Chromatography (UV-DAD 214/254 nm, ELSD) or Chiral HPLC/SFC %ee Mirror Overlay
      const chroma = chromatogramOverlayRef.current;
      const visibleChromaTraces = chroma
        ? chroma.traces.filter(
            (t) =>
              t.visible !== false &&
              Array.isArray(t.rtMin) &&
              Array.isArray(t.intensities) &&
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
          Array.isArray(chroma.racemateTrace.rtMin) &&
          Array.isArray(chroma.racemateTrace.intensities) &&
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
          if (!isPrint && prefs.showGrid) {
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

        if (!isPrint && prefs.showGrid) {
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
      ctx.textAlign = "center";
      if (figure?.opts.axisLabel !== false) ctx.fillText("δ (ppm)", (PAD_LEFT + cssW - PAD_RIGHT) / 2, axisY + 22);

      const panes: SplitPane[] = [];
      splitTraces.forEach((trace, idx) => {
        const top = Math.round(axisY - paneH * (idx + 2));
        const bottom = Math.round(axisY - paneH * (idx + 1));
        const shift = trace.ppmOffset ?? 0;
        const first = trace.ppmPoints[0]! + shift;
        const last = trace.ppmPoints[trace.ppmPoints.length - 1]! + shift;
        const fullLeft = Math.max(first, last);
        const fullRight = Math.min(first, last);
        const linked = !trace.nucleus || nucleusKey(trace.nucleus) === nucleusKey(s.nucleus);
        const own = paneWindowsRef.current.get(trace.id);
        const pane: SplitPane = {
          id: trace.id,
          top,
          bottom,
          linked,
          ppmLeft: linked ? ppmL : (own?.left ?? fullLeft),
          ppmRight: linked ? ppmR : (own?.right ?? fullRight),
          fullLeft,
          fullRight,
        };
        panes.push(pane);

        const paneAxisY = linked ? bottom - 6 : bottom - 22;
        const paneSpan = Math.max(MIN_BOX_ZOOM_SPAN_PPM, pane.ppmLeft - pane.ppmRight);
        const raw = paneSpan / Math.max(4, Math.floor(plotW / 95));
        const mag10 = 10 ** Math.floor(Math.log10(raw));
        const n10 = raw / mag10;
        const step = n10 < 1.5 ? mag10 : n10 < 3.5 ? 2 * mag10 : n10 < 7.5 ? 5 * mag10 : 10 * mag10;
        const digits = Math.min(4, Math.max(0, -Math.floor(Math.log10(step) + 1e-9)));
        ctx.save();
        ctx.lineWidth = 1;
        ctx.font = '500 10.5px "JetBrains Mono", monospace';
        ctx.textAlign = "center";
        ctx.textBaseline = "top";
        for (let tick = Math.floor(pane.ppmLeft / step) * step; tick >= pane.ppmRight - 1e-6; tick -= step) {
          const x = ppmToX(tick, cssW, pane.ppmLeft, pane.ppmRight);
          if (x < PAD_LEFT - 1 || x > cssW - PAD_RIGHT + 1) continue;
          if (!isPrint && prefs.showGrid) {
            ctx.strokeStyle = pal.grid;
            ctx.beginPath();
            ctx.moveTo(x, top);
            ctx.lineTo(x, paneAxisY);
            ctx.stroke();
          }
          if (linked) continue;
          ctx.strokeStyle = isPrint ? "#000000" : pal.axis;
          ctx.beginPath();
          ctx.moveTo(x, paneAxisY);
          ctx.lineTo(x, paneAxisY + 4);
          ctx.stroke();
          ctx.fillStyle = isPrint ? "#000000" : pal.axisLabel;
          ctx.fillText((Math.abs(tick) < step * 1e-6 ? 0 : tick).toFixed(digits), x, paneAxisY + 6);
        }
        ctx.strokeStyle = isPrint ? "#000000" : pal.axis;
        if (!linked) {
          ctx.beginPath();
          ctx.moveTo(PAD_LEFT, paneAxisY);
          ctx.lineTo(cssW - PAD_RIGHT, paneAxisY);
          ctx.stroke();
        }
        // Border to the pane below.
        ctx.globalAlpha = 0.35;
        ctx.beginPath();
        ctx.moveTo(PAD_LEFT, bottom);
        ctx.lineTo(cssW - PAD_RIGHT, bottom);
        ctx.stroke();
        ctx.globalAlpha = 1;

        const dark = !isPrint && resolvedTheme === "dark";
        const stats = computeTraceAmplitudeStats(trace.intensities);
        const areaH = Math.max(12, paneAxisY - top);
        ctx.beginPath();
        ctx.rect(PAD_LEFT, top, plotW, areaH);
        ctx.clip();
        drawOverlayTrace(
          ctx,
          trace,
          pane.ppmLeft,
          pane.ppmRight,
          plotW,
          top + areaH * (stats.hasNegative ? 0.56 : 0.92),
          areaH * (stats.hasNegative ? 0.42 : 0.76) * (paneYScaleRef.current.get(trace.id) ?? 1),
          1,
          isPrint ? 1 : resolvedPrimaryLineWidth,
          dark,
          pal.selection,
        );
        ctx.font = resolveSpectraFont("sans", 11, 600);
        ctx.textAlign = "left";
        ctx.textBaseline = "top";
        ctx.fillStyle = resolveOverlayColor(trace.color || pal.selection, dark);
        ctx.fillText(trace.shortLabel ?? trace.label, PAD_LEFT + 4, top + 5);
        ctx.restore();
      });
      if (!figure) splitPanesRef.current = panes;
      if (panes.length > 0) {
        ctx.save();
        ctx.font = resolveSpectraFont("sans", 11, 600);
        ctx.textAlign = "left";
        ctx.textBaseline = "top";
        ctx.fillStyle = resolvedPrimaryTraceColor;
        ctx.fillText(`${activeSpectrumLabel(s)} · ${s.nucleus}`, PAD_LEFT + 4, padTop + 5);
        ctx.restore();
      }

      // Draw multiplet bands, peak ticks, brackets & true numerical cumulative integral curves
      const isProton = isProtonSpectrum(s.nucleus);
      const effectivePeakDecimals: SpectraPeakLabelDecimals =
        prefs.peakLabelDecimals ?? (isProton ? 2 : 1);
      const onePeakColor = prefs.onePeakColor || figure?.opts.onePeakColor === true;
      const renderedManualPeakIds = new Set<string>();
      const boxes: IntegralBadgeBox[] = [];
      const regionHits: IntegralRegionHit[] = [];
      const peakHits: PeakMarkerHit[] = [];
      interface PendingPeakLabel {
        readonly id: string;
        readonly ppm: number;
        readonly text: string;
        /** Description between the shift and the peak. */
        readonly note?: string;
        /** M1, M2… in the top row. */
        readonly name?: string;
        readonly peakX: number;
        readonly peakY: number;
        readonly intensity: number;
        readonly color: string;
        readonly bold: boolean;
        readonly isManual: boolean;
        readonly isReference?: boolean;
      }
      let pendingPeakLabels: PendingPeakLabel[] = [];
      const envMaxAbsForLabels = env ? Math.max(1e-6, Math.abs(env.yMax), Math.abs(env.yMin)) : 1;
      const yPxPerUnitForLabels = primaryActiveYRange / envMaxAbsForLabels;

      // Descriptions stand right over their signals; with the shifts at the peaks they go between the two.
      const notesApart = prefs.describeSignals && !assignModeRef.current && prefs.peakLabelPlacement !== "above_peak";
      const pendingNotes: {
        readonly id: string;
        readonly ppm: number;
        readonly text: string;
        readonly x: number;
        readonly xMin: number;
        readonly xMax: number;
        readonly color: string;
        readonly bold: boolean;
      }[] = [];
      /** The highest point of the trace between two places of the plot. */
      const traceTop = (x0: number, x1: number): number => {
        let best = 0;
        for (let x = x0; x <= x1; x += 2) best = Math.max(best, sampleEnvelopeLocalPeakValue(env, xToPpm(x, cssW), 2));
        return activeBaselineY - best * yPxPerUnitForLabels;
      };

      const queuePeakLabel = (
        targetId: string,
        peakPpm: number,
        anchorX: number,
        baseColor: string,
        boldLine: boolean,
        isManual: boolean,
        note?: string,
        name?: string,
      ): void => {
        if (anchorX < PAD_LEFT || anchorX > cssW - PAD_RIGHT) return;
        const val = sampleEnvelopeLocalPeakValue(env, peakPpm, 3);
        const rawPeakY = activeBaselineY - val * yPxPerUnitForLabels;
        const clampedPeakY = Math.max(padTop + 16, Math.min(activeBaselineY - 2, rawPeakY));
        pendingPeakLabels.push({
          id: targetId,
          ppm: peakPpm,
          text: peakPpm.toFixed(effectivePeakDecimals),
          note,
          name,
          peakX: anchorX,
          peakY: clampedPeakY,
          intensity: Math.abs(val),
          color: prefs.peakLabelColor ? prefs.peakLabelColor : baseColor,
          bold: boldLine,
          isManual,
        });
      };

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

        const badgeRowEndX = [-Infinity, -Infinity];
        const minLabelGap = 4;
        // The numbers stand under the brackets in one row; where they would have to move aside, in two.
        const oneRow = assignModeRef.current && !figure;
        const turned = !oneRow && prefs.integralLabelOrientation === "vertical";
        const badged = prefs.integralLabelStyle === "badge";
        ctx.font = resolveSpectraFont(prefs.integralLabelFont, prefs.integralLabelSize, 600);
        const numberText = (m: MultipletDto): string => {
          const h = multipletNormalizedH(m);
          return h === null ? "—" : integralText(h, prefs.integralDecimals);
        };
        const numberH = turned
          ? Math.max(22, ...visible.map((v) => Math.ceil(ctx.measureText(numberText(v.m)).width) + (badged ? 8 : 4)))
          : Math.max(13, Math.ceil(prefs.integralLabelSize + (badged ? 4 : 2)));
        // Numbers that are too close move aside to both sides, with a line to their brackets.
        const numberW = turned
          ? Math.max(14, Math.ceil(prefs.integralLabelSize + (badged ? 6 : 2)))
          : Math.max(24, ...visible.map((v) => Math.ceil(ctx.measureText(numberText(v.m)).width) + (badged ? 10 : 4)));
        const inPlot = (x: number): number =>
          Math.max(PAD_LEFT + numberW * 0.5, Math.min(cssW - PAD_RIGHT - numberW * 0.5, x));
        const wantedXs = visible.map((v) => inPlot(0.5 * (v.xMin + v.xMax)));
        const slots = (pitch: number): number[] | null => centredSlots(wantedXs, inPlot(-Infinity), inPlot(Infinity), pitch);
        const movesAside = (xs: readonly number[] | null): boolean =>
          xs === null || xs.some((x, i) => Math.abs(x - wantedXs[i]!) > 2);
        const singleRow = oneRow ? null : slots(numberW + (turned ? 3 : 4));
        // In two rows they alternate, and the line to a lower number goes between the two above it.
        const rowGap = 7;
        const twoRows = !oneRow && !turned && movesAside(singleRow) ? slots((numberW + rowGap) / 2) : null;
        const numberXs = twoRows ?? singleRow;
        const numberRows: number[] = [];
        twoRows?.forEach((x, i) => {
          const apart = i === 0 || x - twoRows[i - 1]! >= numberW + rowGap - 0.01;
          numberRows.push(apart ? 0 : 1 - numberRows[i - 1]!);
        });
        const lead = numberXs !== null && (twoRows !== null || movesAside(numberXs)) ? 12 : 0;
        const under = oneRow
          ? 16
          : turned || numberXs
            ? numberH + 4 + lead + (numberRows.includes(1) ? numberH + 3 : 0)
            : numberH * 2 + 5;
        // Assign has room for one row only: each number stands right under its signal, the larger integrals first.
        // The others come back as soon as the spectrum is zoomed in; the table below lists them all.
        const shownIntegrals = new Set<string>();
        if (assignModeRef.current && !figure) {
          const taken: [number, number][] = [];
          const rank = (m: MultipletDto): number =>
            m.id === armedId || hlSet?.has(m.id) ? Infinity : Math.abs(multipletNormalizedH(m) ?? 0);
          ctx.font = resolveSpectraFont(prefs.integralLabelFont, prefs.integralLabelSize, 600);
          for (const { m, xMid } of [...visible].sort((a, b) => rank(b.m) - rank(a.m))) {
            const w = Math.max(20, ctx.measureText(numberText(m)).width + 4);
            const [x0, x1] = [xMid - w / 2, xMid + w / 2];
            if (taken.some(([a, b]) => x0 < b + 2 && x1 > a - 2)) continue;
            taken.push([x0, x1]);
            shownIntegrals.add(m.id);
          }
        }

        for (const [index, { m, effHigh, effLow, xMin, xMax, xMid }] of visible.entries()) {
          const isArmed = !figure && armedId === m.id;
          const isHl = !figure && (hlSet?.has(m.id) ?? false);
          const isAssigned = assignedSet?.has(m.id) ?? false;
          const bandW = Math.max(6, xMax - xMin);
          const displayLabel = multipletDisplayLabel(m);
          const rawNormH = multipletNormalizedH(m);
          const biasState =
            localIntegralBiasesRef.current.get(m.id) ??
            integralBiasesRef.current?.[m.id] ?? {
              bias: m.bias ?? 0,
              slope: m.slope ?? 0,
            };

          // Translucent vertical multiplet band (toggleable in Display Settings)
          // Signals on nuclei other than 1H have no integral until the user integrates them.
          const integrated = isProton || rawNormH != null;
          if (integrated && figure?.opts.integrals !== false && (prefs.showIntegralBands || assignModeRef.current)) {
            ctx.fillStyle = isArmed || isHl
              ? pal.selectionSoft
              : isAssigned
                ? "rgba(16, 185, 129, 0.14)"
                : pal.selectionFaint;
            ctx.fillRect(xMin, padTop, bandW, expPlotH);
          }

          const tickColor = isArmed || isHl ? pal.selection : isAssigned ? "#10b981" : pal.axisLabel;
          const name = prefs.showSignalNames ? displayLabel : undefined;
          if (notesApart) {
            const text = describedText(m, s.nucleus);
            const x = ppmToX(m.ppm_center, cssW, ppmL, ppmR);
            if (text && x >= PAD_LEFT && x <= cssW - PAD_RIGHT)
              pendingNotes.push({
                id: m.id,
                ppm: m.ppm_center,
                text,
                x,
                xMin,
                xMax,
                color: prefs.peakLabelColor ? prefs.peakLabelColor : tickColor,
                bold: isArmed || isHl,
              });
          }
          if (prefs.peakLabelMode === "all_peaks" && (!prefs.describeSignals || assignModeRef.current || notesApart)) {
            const manualInside = (manualPeaksRef.current ?? []).filter(
              (pk) => Number.isFinite(pk.ppm) && pk.ppm >= effLow && pk.ppm <= effHigh,
            );
            for (const pk of manualInside) renderedManualPeakIds.add(pk.id);
            const linePpms = extractMultipletLinePpms(m, s.spectrometerMhz, manualInside);
            const named = [...linePpms].sort((p, q) => p - q)[linePpms.length >> 1];
            for (const linePpm of linePpms) {
              const matchedManual = manualInside.find((pk) => Math.abs(pk.ppm - linePpm) <= 5e-4);
              const lineX = ppmToX(linePpm, cssW, ppmL, ppmR);
              queuePeakLabel(
                matchedManual ? matchedManual.id : m.id,
                linePpm,
                lineX,
                matchedManual && !onePeakColor ? pal.accent : tickColor,
                isArmed || isHl,
                Boolean(matchedManual),
                undefined,
                linePpm === named ? name : undefined,
              );
            }
          } else if (prefs.describeSignals && !assignModeRef.current) {
            queuePeakLabel(
              m.id,
              m.ppm_center,
              ppmToX(m.ppm_center, cssW, ppmL, ppmR),
              tickColor,
              isArmed || isHl,
              false,
              notesApart ? undefined : describedText(m, s.nucleus) || undefined,
              name,
            );
          } else if (!hasNoPeaks(m)) {
            queuePeakLabel(
              m.id,
              m.ppm_center,
              ppmToX(m.ppm_center, cssW, ppmL, ppmR),
              tickColor,
              isArmed || isHl,
              false,
              undefined,
              name,
            );
          }
          if (!integrated || figure?.opts.integrals === false) continue;

          // True numerical cumulative integral curve from actual spectral samples with chord + bias/slope baseline subtraction
          const stepHVal = Math.abs(rawNormH ?? 1.0);
          const stepBaseY = Math.min(expPlotBottom - under - 2, activeBaselineY + 6);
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
          // The curve would run over everything between the limits, also over the other signals there.
          if (prefs.showIntegralCurves && !m.fitted) {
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
          }

          // Subtle top tilt handle anchor at curve midpoint (interactive on Layer 1)
          const midSample =
            cumSamples.length > 0 ? cumSamples[cumSamples.length >> 1]! : { ppm: 0.5 * (effHigh + effLow), frac: 0.5 };
          const topHandleX = Math.max(PAD_LEFT + 3, Math.min(cssW - PAD_RIGHT - 3, ppmToX(midSample.ppm, cssW, ppmL, ppmR)));
          const topHandleY = Math.max(padTop + 8, Math.min(expPlotBottom - 20, stepBaseY - midSample.frac * stepH));

          // Multiplet bracket with left/right edge drag handles & clickable H-count label
          const bracketY = expPlotBottom - under;
          ctx.strokeStyle = integralStroke;
          ctx.lineWidth = 1.2;
          ctx.beginPath();
          // Dashed: the number is the area of fitted lines, not of what lies between the ends.
          if (m.fitted) ctx.setLineDash([3, 2.5]);
          ctx.moveTo(xMin, bracketY - 4);
          ctx.lineTo(xMin, bracketY);
          ctx.lineTo(xMax, bracketY);
          ctx.lineTo(xMax, bracketY - 4);
          ctx.stroke();

          ctx.setLineDash([]);
          // Subtle draggable left/right bound grip ticks
          ctx.fillStyle = integralStroke;
          if (!m.fitted) {
            ctx.fillRect(xMin - 1.5, bracketY - 4.5, 3, 5);
            ctx.fillRect(xMax - 1.5, bracketY - 4.5, 3, 5);
          }

          if (!m.fitted) regionHits.push({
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

          const hText = numberText(m);
          const intFontSize = prefs.integralLabelSize;
          const intFontStr = resolveSpectraFont(prefs.integralLabelFont, intFontSize, 600);
          ctx.font = intFontStr;
          const measuredTextW = Math.ceil(ctx.measureText(hText).width);
          const underSignal = assignModeRef.current && !figure;
          if (underSignal && !shownIntegrals.has(m.id)) continue;
          const isVerticalInt = turned;
          const isBadgeInt = badged;
          const bw = isVerticalInt
            ? Math.max(14, Math.ceil(intFontSize + (isBadgeInt ? 6 : 2)))
            : Math.max(24, measuredTextW + (isBadgeInt ? 10 : 4));
          const bh = isVerticalInt
            ? Math.max(22, measuredTextW + (isBadgeInt ? 8 : 4))
            : Math.max(13, Math.ceil(intFontSize + (isBadgeInt ? 4 : 2)));

          let bx = Math.max(PAD_LEFT, Math.min(cssW - PAD_RIGHT - bw, xMid - bw * 0.5));
          let badgeRow = underSignal ? 0 : numberXs ? (numberRows[index] ?? 0) : -1;
          if (numberXs) bx = numberXs[index]! - bw * 0.5;
          // Turned numbers that are too close move aside instead of taking a second row.
          for (let r = 0; badgeRow < 0 && r < (isVerticalInt ? 1 : badgeRowEndX.length); r++) {
            if (bx >= badgeRowEndX[r]! + minLabelGap) {
              badgeRow = r;
              break;
            }
          }
          if (badgeRow === -1) {
            badgeRow = !isVerticalInt && badgeRowEndX[1]! < badgeRowEndX[0]! ? 1 : 0;
            bx = Math.min(cssW - PAD_RIGHT - bw, Math.max(bx, badgeRowEndX[badgeRow]! + minLabelGap));
          }
          badgeRowEndX[badgeRow] = bx + bw;
          const by = bracketY + 2 + lead + (isVerticalInt || badgeRow === 0 ? 0 : bh + (twoRows ? 3 : 1));

          if (lead > 0) {
            const from = 0.5 * (xMin + xMax);
            ctx.strokeStyle = isArmed || isHl ? pal.selection : integralStroke;
            ctx.lineWidth = 0.95;
            ctx.beginPath();
            ctx.moveTo(from, bracketY);
            ctx.lineTo(from, bracketY + 2);
            ctx.lineTo(bx + bw * 0.5, bracketY + lead - 1);
            ctx.lineTo(bx + bw * 0.5, by);
            ctx.stroke();
          }

          const resolvedIntColor =
            isArmed || isHl
              ? pal.selection
              : prefs.integralLabelColor
                ? prefs.integralLabelColor
                : isBadgeInt
                  ? pal.pillText
                  : pal.ink;

          ctx.save();
          if (isBadgeInt) {
            ctx.fillStyle = isArmed || isHl ? pal.selection : pal.pillBg;
            traceRoundedRectPath(ctx, bx, by, bw, bh, 3);
            ctx.fill();
            ctx.fillStyle = isArmed || isHl ? "#ffffff" : resolvedIntColor;
          } else {
            ctx.fillStyle = resolvedIntColor;
          }
          ctx.font = intFontStr;
          ctx.textAlign = "center";
          ctx.textBaseline = "middle";
          if (isVerticalInt) {
            ctx.translate(bx + bw * 0.5, by + bh * 0.5);
            ctx.rotate(-Math.PI / 2);
            ctx.fillText(hText, 0, 0);
          } else {
            ctx.fillText(hText, bx + bw * 0.5, by + bh * 0.5);
          }
          ctx.restore();
          boxes.push({ id: m.id, label: displayLabel, x: bx, y: by, w: bw, h: bh, currentH: rawNormH ?? 1.0 });
        }
      }
      integralRegionsRef.current = regionHits;

      // Queue standalone manually picked peaks into the unified non-crossing peak-label layout
      const manPeaks = manualPeaksRef.current;
      if (manPeaks && manPeaks.length > 0) {
        const manualColor = isPrint ? "#000000" : onePeakColor ? pal.axisLabel : pal.accent;
        for (const pk of manPeaks) {
          if (!Number.isFinite(pk.ppm) || renderedManualPeakIds.has(pk.id)) continue;
          const x = ppmToX(pk.ppm, cssW, ppmL, ppmR);
          queuePeakLabel(pk.id, pk.ppm, x, manualColor, false, true);
        }
      }

      // The signal the axis was referenced to, in blue (red is for peaks picked by hand)
      const refPpm = hasLoadedSpectrumRef.current ? referencePpm(s) : null;
      if (refPpm !== null && !isPrint && !chromatogramOverlayRef.current && figure?.opts.reference !== false) {
        const refX = ppmToX(refPpm, cssW, ppmL, ppmR);
        const blue = figure && onePeakColor ? pal.axisLabel : resolvedTheme === "dark" && !figure ? "#60a5fa" : "#2563eb";
        const halfPpm = 2 / Math.max(1, s.spectrometerMhz);
        // A label that is there already turns blue instead of getting a second one beside it.
        let nearest = -1;
        pendingPeakLabels.forEach((l, i) => {
          const d = Math.abs(l.ppm - refPpm);
          if (d <= halfPpm && (nearest < 0 || d < Math.abs(pendingPeakLabels[nearest]!.ppm - refPpm))) nearest = i;
        });
        if (nearest < 0) {
          queuePeakLabel("", refPpm, refX, blue, true, true);
          nearest = pendingPeakLabels.findIndex((l) => l.id === "");
        }
        pendingPeakLabels = pendingPeakLabels.map((l, i) =>
          i === nearest ? { ...l, color: blue, bold: true, isReference: true } : l,
        );
      }

      let namesH = 0;
      // Render all visible peak labels using strictly monotonic non-crossing layout
      if (pendingPeakLabels.length > 0 && figure?.opts.peakLabels !== false) {
        pendingPeakLabels.sort((a, b) => a.peakX - b.peakX);
        const peakFontSize = prefs.peakLabelSize;
        const peakFontStr = resolveSpectraFont(prefs.peakLabelFont, peakFontSize, 600);
        const isVerticalPeaks = prefs.peakLabelOrientation === "vertical" || (prefs.describeSignals && !assignModeRef.current && !notesApart);
        const isAbovePeak = prefs.peakLabelPlacement === "above_peak";
        const slotMinX = PAD_LEFT + 6;
        const slotMaxX = Math.max(slotMinX, cssW - PAD_RIGHT - 6);
        const availW = Math.max(1, slotMaxX - slotMinX);

        ctx.save();
        ctx.font = peakFontStr;
        let maxTextW = 0;
        for (let i = 0; i < pendingPeakLabels.length; i++) {
          const w = ctx.measureText(pendingPeakLabels[i]!.text).width;
          if (w > maxTextW) maxTextW = w;
        }
        maxTextW = Math.ceil(Math.max(maxTextW, peakFontSize * 2.2));
        // Descriptions stand in a row of their own under the shifts.
        const shiftH = maxTextW;
        const noteH = Math.ceil(
          Math.max(0, ...pendingPeakLabels.map((l) => (l.note ? ctx.measureText(l.note).width : 0))),
        );
        if (noteH > 0) maxTextW += noteH + 10;
        const minPitch = isVerticalPeaks ? peakFontSize + 3 : maxTextW + 6;
        const maxSlots = Math.max(1, Math.floor(availW / minPitch) + 1);

        let selectedLabels = pendingPeakLabels;
        if (pendingPeakLabels.length > maxSlots) {
          // Prioritize manual peaks and tallest signals, then restore strict left-to-right order
          const prioritized = pendingPeakLabels
            .map((item, idx) => ({ item, idx }))
            .sort((a, b) => {
              if (a.item.isReference !== b.item.isReference) return a.item.isReference ? -1 : 1;
              if (a.item.isManual !== b.item.isManual) return a.item.isManual ? -1 : 1;
              return b.item.intensity - a.item.intensity;
            })
            .slice(0, maxSlots)
            .sort((a, b) => a.item.peakX - b.item.peakX);
          selectedLabels = prioritized.map((p) => p.item);
        }

        const labelXs = layoutMonotonicSlots(
          selectedLabels.map((l) => l.peakX),
          isVerticalPeaks ? slotMinX : Math.min(slotMaxX, slotMinX + maxTextW * 0.5),
          isVerticalPeaks ? slotMaxX : Math.max(slotMinX, slotMaxX - maxTextW * 0.5),
          minPitch,
        );

        // Names lie in the top row, also over turned shifts; where they are close they take turns in two or three.
        const nameStep = Math.ceil(peakFontSize + 1);
        const nameEnds: number[] = [];
        const nameRows = selectedLabels.map((item, i) => {
          if (!item.name) return -1;
          const half = ctx.measureText(item.name).width * 0.5;
          let row = nameEnds.findIndex((end) => labelXs[i]! - half > end + 2);
          if (row < 0) row = nameEnds.length < 3 ? nameEnds.length : 2;
          nameEnds[row] = labelXs[i]! + half;
          return row;
        });
        namesH = nameEnds.length * nameStep;
        const rowTop = padTop + namesH;
        const drawName = (i: number, textTop: number): void => {
          const row = nameRows[i]!;
          if (row < 0) return;
          const item = selectedLabels[i]!;
          const half = ctx.measureText(item.name!).width * 0.5;
          ctx.save();
          ctx.font = peakFontStr;
          ctx.fillStyle = item.color;
          ctx.textAlign = "center";
          ctx.textBaseline = "alphabetic";
          const y = isAbovePeak ? textTop - 2 - row * nameStep : padTop + namesH - 2 - row * nameStep;
          ctx.fillText(item.name!, Math.max(PAD_LEFT + half, Math.min(cssW - PAD_RIGHT - half, labelXs[i]!)), y);
          ctx.restore();
        };

        if (isVerticalPeaks) {
          const topLabelBottom = rowTop + maxTextW + 4;
          const prevLabelBottoms: number[] = [];
          for (let i = 0; i < selectedLabels.length; i++) {
            const item = selectedLabels[i]!;
            const lx = labelXs[i]!;
            let labelBottom = topLabelBottom;
            let stemBottom = labelBottom + 6;
            let fanY = stemBottom + 10;
            let tickBottom = fanY + 6;

            if (isAbovePeak) {
              tickBottom = Math.max(topLabelBottom + 18, Math.min(activeBaselineY - 3, item.peakY - 4));
              fanY = tickBottom - 5;
              stemBottom = fanY - 8;
              labelBottom = Math.max(topLabelBottom, stemBottom - 4);
              // Local collision bump if previous nearby vertical text overlaps vertically
              if (i > 0 && Math.abs(lx - labelXs[i - 1]!) < minPitch + 1) {
                const prevB = prevLabelBottoms[i - 1]!;
                if (Math.abs(labelBottom - prevB) < maxTextW + 4) {
                  labelBottom = Math.max(topLabelBottom, Math.min(labelBottom, prevB));
                  stemBottom = labelBottom + 4;
                  fanY = Math.min(tickBottom - 2, stemBottom + 8);
                }
              }
            }
            // Without a description only the shift is there.
            if (noteH > 0 && !item.note && !isAbovePeak) {
              labelBottom = rowTop + shiftH + 4;
              stemBottom = labelBottom + 6;
              fanY = stemBottom + 10;
              tickBottom = fanY + 6;
            }
            const noteW = item.note ? ctx.measureText(item.note).width : 0;
            const shiftBottom = !item.note
              ? labelBottom
              : isAbovePeak
                ? labelBottom - noteW - 10
                : rowTop + shiftH + 4;
            prevLabelBottoms.push(labelBottom);

            // 3-segment non-crossing leader line: vertical tick -> diagonal fan -> vertical stem
            ctx.strokeStyle = item.color;
            ctx.lineWidth = item.bold ? 1.45 : 0.95;
            ctx.beginPath();
            ctx.moveTo(item.peakX, tickBottom);
            ctx.lineTo(item.peakX, fanY);
            ctx.lineTo(lx, stemBottom);
            ctx.lineTo(lx, labelBottom);
            if (item.note) {
              ctx.moveTo(lx, labelBottom - noteW - 5);
              ctx.lineTo(lx, shiftBottom);
            }
            ctx.stroke();

            if (item.isManual && !(figure && onePeakColor)) {
              const py = tickBottom + 2;
              ctx.fillStyle = item.color;
              ctx.beginPath();
              ctx.moveTo(item.peakX, py - 2.3);
              ctx.lineTo(item.peakX + 2.3, py);
              ctx.lineTo(item.peakX, py + 2.3);
              ctx.lineTo(item.peakX - 2.3, py);
              ctx.closePath();
              ctx.fill();
            }

            // Vertical text reading bottom-to-top, zero background box
            ctx.save();
            ctx.translate(lx, labelBottom - 2);
            ctx.rotate(-Math.PI / 2);
            ctx.fillStyle = item.color;
            ctx.font = peakFontStr;
            ctx.textAlign = "left";
            ctx.textBaseline = "middle";
            if (item.note) ctx.fillText(item.note, 0, 0);
            ctx.fillText(item.text, labelBottom - shiftBottom, 0);
            ctx.restore();
            drawName(i, shiftBottom - 2 - ctx.measureText(item.text).width);

            if (item.id !== "") peakHits.push({
              id: item.id,
              ppm: item.ppm,
              x: item.peakX,
              labelX: lx,
              labelY: shiftBottom - shiftH - 2,
              labelW: peakFontSize + 4,
              labelH: labelBottom - shiftBottom + shiftH + 4,
            });
          }
        } else {
          // Horizontal single-row strictly monotonic non-crossing layout
          const topLabelY = rowTop + 1;
          const textH = Math.ceil(peakFontSize + 2);
          for (let i = 0; i < selectedLabels.length; i++) {
            const item = selectedLabels[i]!;
            const lx = labelXs[i]!;
            let labelY = topLabelY;
            let stemBottom = labelY + textH + 4;
            let fanY = stemBottom + 8;
            let tickBottom = fanY + 5;

            if (isAbovePeak) {
              tickBottom = Math.max(topLabelY + textH + 16, Math.min(activeBaselineY - 3, item.peakY - 4));
              fanY = tickBottom - 4;
              stemBottom = fanY - 7;
              labelY = Math.max(topLabelY, stemBottom - textH - 2);
            }

            ctx.strokeStyle = item.color;
            ctx.lineWidth = item.bold ? 1.45 : 0.95;
            ctx.beginPath();
            ctx.moveTo(item.peakX, tickBottom);
            ctx.lineTo(item.peakX, fanY);
            ctx.lineTo(lx, stemBottom);
            ctx.lineTo(lx, labelY + textH + 1);
            ctx.stroke();

            if (item.isManual && !(figure && onePeakColor)) {
              const py = tickBottom + 2;
              ctx.fillStyle = item.color;
              ctx.beginPath();
              ctx.moveTo(item.peakX, py - 2.3);
              ctx.lineTo(item.peakX + 2.3, py);
              ctx.lineTo(item.peakX, py + 2.3);
              ctx.lineTo(item.peakX - 2.3, py);
              ctx.closePath();
              ctx.fill();
            }

            ctx.fillStyle = item.color;
            ctx.font = peakFontStr;
            ctx.textAlign = "center";
            ctx.textBaseline = "top";
            ctx.fillText(item.text, lx, labelY);
            drawName(i, labelY);

            const itemW = Math.ceil(ctx.measureText(item.text).width + 6);
            if (item.id !== "") peakHits.push({
              id: item.id,
              ppm: item.ppm,
              x: item.peakX,
              labelX: lx,
              labelY,
              labelW: itemW,
              labelH: textH + 4,
            });
          }
        }
        ctx.restore();
      }

      if (pendingNotes.length > 0 && figure?.opts.peakLabels !== false) {
        const size = prefs.peakLabelSize;
        ctx.save();
        ctx.font = resolveSpectraFont(prefs.peakLabelFont, size, 600);
        const widths = pendingNotes.map((n) => ctx.measureText(n.text).width);
        // The row of the shifts ends here.
        const shiftRow = ctx.measureText("0".repeat(effectivePeakDecimals + 3)).width;
        const ceiling = padTop + namesH + (prefs.peakLabelOrientation === "vertical" ? shiftRow : size) + 30;
        const tops = pendingNotes.map((n) => traceTop(n.xMin, n.xMax));
        const pitch = size + 3;
        const minX = PAD_LEFT + 6;
        const maxX = cssW - PAD_RIGHT - 6;
        // Each text takes the free place nearest to the top of its own peak, the highest peaks first.
        // Peaks have different heights, so texts side by side need no common row. A text without a
        // free place nearby is left out until the spectrum is zoomed in.
        interface Place {
          readonly x: number;
          readonly bottom: number;
          readonly w: number;
          readonly line: readonly [number, number, number, number] | null;
        }
        const taken: Place[] = [];
        const half = pitch * 0.5;
        const crosses = (p: NonNullable<Place["line"]>, q: NonNullable<Place["line"]>): boolean => {
          const side = (a: typeof p, x: number, y: number): number =>
            (a[2] - a[0]) * (y - a[1]) - (a[3] - a[1]) * (x - a[0]);
          return (
            side(p, q[0], q[1]) * side(p, q[2], q[3]) < 0 && side(q, p[0], p[1]) * side(q, p[2], p[3]) < 0
          );
        };
        const through = (l: NonNullable<Place["line"]>, p: Place): boolean => {
          for (let t = 0; t <= 1; t += 0.1) {
            const x = l[0] + (l[2] - l[0]) * t;
            const y = l[1] + (l[3] - l[1]) * t;
            if (Math.abs(x - p.x) < half && y < p.bottom + 1 && y > p.bottom - p.w - 1) return true;
          }
          return false;
        };
        const order = pendingNotes.map((_, i) => i).sort((p, q) => tops[p]! - tops[q]!);
        for (const i of order) {
          const n = pendingNotes[i]!;
          const w = widths[i]!;
          let best: Place | null = null;
          let bestCost = Infinity;
          for (let step = 0; step <= 40; step++) {
            const reach = step * 3;
            if (reach >= bestCost) break;
            for (const dx of step === 0 ? [0] : [reach, -reach]) {
              const x = n.x + dx;
              if (x < minX || x > maxX) continue;
              const moved = Math.abs(dx) > 3;
              // Over the trace and, where they are drawn, over the integral curves.
              const curves = prefs.showIntegralCurves
                ? regionHits
                    .filter((r) => r.xMax >= x - half && r.xMin <= x + half)
                    .map((r) => r.stepBaseY - r.stepH)
                : [];
              const under = Math.min(traceTop(x - half, x + half), ...curves);
              let bottom = Math.min(under, moved ? tops[i]! - 8 : tops[i]!) - 6;
              // A peak that leaves no room over it has the text beside it.
              if (bottom - w < ceiling) bottom = ceiling + w;
              if (bottom > under - 2) continue;
              for (let again = true; again; ) {
                const hit = taken.find(
                  (t) => Math.abs(t.x - x) < pitch && bottom > t.bottom - t.w - 4 && bottom - w < t.bottom + 4,
                );
                again = hit !== undefined;
                if (hit) bottom = hit.bottom - hit.w - 5;
              }
              if (bottom - w < ceiling - 0.5) continue;
              const line: Place["line"] =
                tops[i]! - 2 > bottom + 4 && (moved || tops[i]! - bottom > 14) ? [x, bottom + 2, n.x, tops[i]! - 2] : null;
              const cost = Math.abs(dx) + 0.4 * Math.max(0, tops[i]! - 6 - bottom);
              if (cost >= bestCost) continue;
              const place = { x, bottom, w, line };
              if (taken.some((t) => (line && (through(line, t) || (t.line && crosses(line, t.line)))) || (t.line && through(t.line, place))))
                continue;
              best = place;
              bestCost = cost;
            }
          }
          if (!best) continue;
          taken.push(best);
          const { x, bottom, line } = best;
          ctx.strokeStyle = n.color;
          ctx.fillStyle = n.color;
          ctx.lineWidth = n.bold ? 1.45 : 0.95;
          if (line) {
            ctx.beginPath();
            ctx.moveTo(line[0], line[1]);
            ctx.lineTo(line[2], line[3]);
            ctx.stroke();
          }
          ctx.save();
          ctx.translate(x, bottom);
          ctx.rotate(-Math.PI / 2);
          ctx.textAlign = "left";
          ctx.textBaseline = "middle";
          ctx.fillText(n.text, 0, 0);
          ctx.restore();
          peakHits.push({
            id: n.id,
            ppm: n.ppm,
            x: n.x,
            labelX: x,
            labelY: bottom - w - 2,
            labelW: size + 4,
            labelH: w + 4,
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
            resolvedPrimaryTraceColor,
          );
          if (env && env.numBins > 0) {
            drawActiveEnvelope(
              ctx,
              env,
              plotW,
              activeBaselineY,
              activeYRange,
              isPrint,
              resolvedPrimaryTraceColor,
              resolvedPrimaryLineWidth,
            );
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
            isPrint ? 1.0 : resolvedPrimaryLineWidth,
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
              isPrint ? 1.0 : resolvedPrimaryLineWidth,
              useDarkOverlay,
              pal.selection,
            );
          }
        }

        if (!isPrint && !view && prefs.baselineMode === "fixed") {
          ctx.save();
          ctx.strokeStyle = useDarkOverlay
            ? "rgba(236, 238, 242, 0.2)"
            : "rgba(17, 18, 20, 0.16)";
          ctx.lineWidth = 0.85;
          ctx.setLineDash([4, 4]);
          ctx.beginPath();
          ctx.moveTo(PAD_LEFT, activeBaselineY);
          ctx.lineTo(cssW - PAD_RIGHT, activeBaselineY);
          ctx.stroke();
          ctx.restore();
        }

        if (showPrimary && env && env.numBins > 0) {
          const activeYRange = singleYRange * s.yScale;
          drawActiveEnvelope(
            ctx,
            env,
            plotW,
            activeBaselineY,
            activeYRange,
            isPrint,
            resolvedPrimaryTraceColor,
            resolvedPrimaryLineWidth,
          );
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
      if (!figure && !view) layer0Version += 1;
    };

    // A zoom inset is a second view of the spectrum with its own ppm window and vertical scale. The
    // drawing and pointer code above and below reads the view from refs, so an inset is handled by
    // putting its values into those refs for the duration of one synchronous call.
    interface InsetView {
      readonly canvas: HTMLCanvasElement;
      env: DecodedNmrEnvelope | null;
      envScope: string;
      rasterKey: string;
      rasterEnv: DecodedNmrEnvelope | null;
      busy: Promise<void> | null;
      ox: number;
      oy: number;
      w: number;
      h: number;
      /** Values of `hitRefs` after its last redraw. */
      hits: unknown[];
    }
    const INSET_PAD_BOTTOM = 21;
    const insetViews = new Map<string, InsetView>();
    const insetEnvelopes = new Map<string, DecodedNmrEnvelope>();
    const hitRefs: readonly { current: unknown }[] = [
      plotMetricsRef,
      integralBoxesRef,
      integralRegionsRef,
      peakMarkerHitsRef,
      impurityPillHitsRef,
      predictedStickHitsRef,
      litPeakHitsRef,
      ghostBoundsRef,
      primaryTopRef,
      splitPanesRef,
    ];
    /** Pointer state, given in the coordinates of the view under the pointer. */
    const pointerRefs: readonly { current: unknown }[] = [
      cursorPxRef,
      boxZoomDragRef,
      peakThresholdDragRef,
      hoveredIntegralHandleRef,
      hoveredBaselineKnotRef,
      hoveredImpurityIdxRef,
      hoveredLitPeakIdxRef,
      hoveredPeakMarkerRef,
      hoveredPivotRef,
      hoveredPredictedAtomRef,
    ];
    /** Inset under the pointer, or `null` for the main view. */
    let pointerView: string | null = null;
    /** View that owns the drag in progress. */
    let capturedView: string | null | undefined;
    /** Inset whose values are in the refs right now. */
    let enteredView: string | null = null;
    const viewOffset = { x: 0, y: 0 };

    const withRefs = <T,>(refs: readonly { current: unknown }[], values: readonly unknown[], fn: () => T): T => {
      const saved = refs.map((ref) => ref.current);
      refs.forEach((ref, i) => {
        ref.current = values[i];
      });
      try {
        return fn();
      } finally {
        refs.forEach((ref, i) => {
          ref.current = saved[i];
        });
      }
    };

    const spectrumSource = (): string => `${stateRef.current.loadedFolder ?? ""}|${stateRef.current.nucleus}`;
    const shownInsets = (): readonly ZoomInsetBox[] => {
      const source = spectrumSource();
      return (extraInsetsRef.current ?? localInsetsRef.current).filter((i) => !i.source || i.source === source);
    };
    const updateInset = (next: ZoomInsetBox): void => {
      const put = (list: readonly ZoomInsetBox[]): ZoomInsetBox[] => list.map((i) => (i.id === next.id ? next : i));
      if (extraInsetsRef.current === undefined) localInsetsRef.current = put(localInsetsRef.current);
      else extraInsetsRef.current = put(extraInsetsRef.current);
      callbacksRef.current.onUpdateZoomInset?.(next);
      schedulerRef.current?.markDirty();
    };

    const insetViewOf = (id: string): InsetView => {
      let view = insetViews.get(id);
      if (!view) {
        view = {
          canvas: document.createElement("canvas"),
          env: null,
          envScope: "",
          rasterKey: "",
          rasterEnv: null,
          busy: null,
          ox: 0,
          oy: 0,
          w: 1,
          h: 1,
          hits: hitRefs.map((ref) => ref.current),
        };
        insetViews.set(id, view);
      }
      return view;
    };

    const insetScope = (): string =>
      [
        activeFileIdRef.current ?? "",
        activeSpectrumIdRef.current ?? "",
        stateRef.current.rawSha256 ?? "",
        stateRef.current.loadedFolder ?? "",
        stateRef.current.nucleus,
      ].join("|");

    /** Brings the inset's data up to date: the main trace has too few points per ppm to enlarge. */
    const loadInset = (inset: ZoomInsetBox): InsetView => {
      const view = insetViewOf(inset.id);
      const s = stateRef.current;
      const scope = insetScope();
      if (view.envScope !== scope) {
        view.env = null;
        view.rasterEnv = null;
        view.rasterKey = "";
        view.envScope = scope;
      }
      const hi = Math.max(inset.ppmHigh, inset.ppmLow);
      const lo = Math.min(inset.ppmHigh, inset.ppmLow);
      const keyOf = (a: number, b: number): string =>
        [
          scope,
          a,
          b,
          s.recipeVersion,
          s.ph0Deg,
          s.ph1Deg,
          s.pivotPpm,
          s.arplsEnabled,
          s.arplsLog10Lambda,
          s.solventRefPpm ?? "",
        ].join("|");
      // With a fixed height an enlarged inset keeps the scale of the range it was made with.
      const homeHi = inset.homeHigh ?? hi;
      const homeLo = inset.homeLow ?? lo;
      const fixed = displayPrefsRef.current.panIntensityMode === "fixed";
      const ready = insetEnvelopes.get(keyOf(hi, lo));
      const home = fixed ? insetEnvelopes.get(keyOf(homeHi, homeLo)) : ready;
      if (ready && home) {
        if (view.env?.minMaxBins !== ready.minMaxBins || view.env.yMax !== home.yMax || view.env.yMin !== home.yMin) {
          view.env = home === ready ? ready : { ...ready, yMax: home.yMax, yMin: home.yMin };
        }
        return view;
      }
      const [wantHi, wantLo] = ready ? [homeHi, homeLo] : [hi, lo];
      const key = keyOf(wantHi, wantLo);
      // One request at a time per inset; the redraw after it asks for the newest window.
      if (view.busy) return view;
      view.busy = fetchSpectraFrameBinary({
        num_bins: 1024,
        ppm_left: wantHi,
        ppm_right: wantLo,
        ph0_deg: s.ph0Deg,
        ph1_deg: s.ph1Deg,
        pivot_ppm: s.pivotPpm,
        arpls_enabled: s.arplsEnabled,
        arpls_log10_lambda: s.arplsLog10Lambda,
        solvent_ref_ppm: s.solventRefPpm,
        dragging_phase: false,
      })
        .then(({ envelope }) => {
          // The box is scaled to its own highest signal.
          let yMax = 0;
          let yMin = 0;
          for (let i = 0; i < envelope.numBins; i++) {
            yMin = Math.min(yMin, envelope.minMaxBins[i * 2] ?? 0);
            yMax = Math.max(yMax, envelope.minMaxBins[i * 2 + 1] ?? 0);
          }
          if (insetEnvelopes.size > 32) insetEnvelopes.clear();
          insetEnvelopes.set(key, { ...envelope, yMax: Math.max(1e-9, yMax), yMin });
        })
        .catch(() => undefined)
        .finally(() => {
          view.busy = null;
          schedulerRef.current?.markDirty();
        });
      return view;
    };

    /** Runs drawing or pointer code as if the inset were the whole canvas. */
    const inInset = <T,>(inset: ZoomInsetBox, view: InsetView, fn: () => T): T => {
      const main = callbacksRef.current;
      const rect = cachedRectRef.current;
      const hi = Math.max(inset.ppmHigh, inset.ppmLow);
      const lo = Math.min(inset.ppmHigh, inset.ppmLow);
      // The box has a baseline height of its own, whatever is set for the main view.
      const baselinePct = inset.baselinePct ?? (view.env && view.env.yMin < -0.25 * view.env.yMax ? 50 : INSET_BASELINE_PCT);
      const home = { homeHigh: inset.homeHigh ?? hi, homeLow: inset.homeLow ?? lo };
      const refs: readonly { current: unknown }[] = [
        ...hitRefs,
        envelopeRef,
        stateRef,
        cachedRectRef,
        callbacksRef,
        stackModeRef,
        showPredictedShiftsRef,
        zoomInsetHitsRef,
        displayPrefsRef,
      ];
      const values: readonly unknown[] = [
        ...view.hits,
        view.env,
        { ...stateRef.current, ppmLeft: hi, ppmRight: lo, yScale: inset.yGain ?? 1 },
        { left: rect.left + view.ox, top: rect.top + view.oy, width: view.w, height: view.h },
        {
          ...main,
          onUpdateState: ({ ppmLeft, ppmRight, yScale, ...rest }: Partial<SpectraState>): void => {
            if (ppmLeft !== undefined || ppmRight !== undefined || yScale !== undefined) {
              callbacksRef.current = main;
              updateInset({
                ...inset,
                ...home,
                ppmHigh: ppmLeft ?? hi,
                ppmLow: ppmRight ?? lo,
                yGain: yScale ?? inset.yGain ?? 1,
              });
            }
            if (Object.keys(rest).length > 0) main.onUpdateState(rest);
          },
          onFullSpectrum: (): void => {
            callbacksRef.current = main;
            updateInset({ ...inset, ...home, ppmHigh: home.homeHigh, ppmLow: home.homeLow, yGain: 1 });
          },
        },
        "single",
        false,
        [],
        {
          ...displayPrefsRef.current,
          baselineMode: "fixed",
          baselineOffsetPct: baselinePct,
          deptBaselineOffsetPct: baselinePct,
        } satisfies SpectraDisplayPrefs,
      ];
      const outer = enteredView;
      enteredView = inset.id;
      viewOffset.x = view.ox;
      viewOffset.y = view.oy;
      try {
        return withRefs(refs, values, fn);
      } finally {
        enteredView = outer;
        viewOffset.x = 0;
        viewOffset.y = 0;
      }
    };

    const insetAt = (xCss: number, yCss: number): string | null => {
      if (assignModeRef.current || printLockRef.current || chromatogramOverlayRef.current) return null;
      const hits = zoomInsetHitsRef.current;
      for (let i = hits.length - 1; i >= 0; i--) {
        const h = hits[i]!;
        if (xCss < h.x || xCss > h.x + h.w || yCss < h.y || yCss > h.y + h.h) continue;
        // The header moves the box and the corner resizes it.
        const inCorner = xCss >= h.x + h.w - h.resizeSize - 3 && yCss >= h.y + h.h - h.resizeSize - 3;
        return yCss > h.y + h.headerH && !inCorner ? h.inset.id : null;
      }
      return null;
    };

    const enterPointerView = (id: string | null): void => {
      if (id === pointerView) return;
      pointerView = id;
      for (const ref of pointerRefs) ref.current = ref === hoveredPivotRef ? false : null;
      hoveredInsetActionRef.current = null;
      schedulerRef.current?.markDirty();
    };
    /** Runs `fn` in the view under the pointer. */
    const inPointerView = (fn: () => void): void => {
      const inset = pointerView === null ? undefined : shownInsets().find((i) => i.id === pointerView);
      if (!inset) {
        fn();
        return;
      }
      inInset(inset, insetViewOf(inset.id), fn);
    };
    const routed =
      <E extends MouseEvent>(handler: (e: E) => void) =>
      (e: E): void => {
        const rect = cachedRectRef.current;
        enterPointerView(
          capturedView !== undefined ? capturedView : insetAt(e.clientX - rect.left, e.clientY - rect.top),
        );
        if (e.type === "pointerdown") capturedView = pointerView;
        try {
          inPointerView(() => handler(e));
        } finally {
          if (e.type === "pointerup" || e.type === "pointercancel") capturedView = undefined;
        }
      };

    /** Zoom inset boxes with leader lines, for the screen and for figures. */
    const drawInsets = (
      ctx: CanvasRenderingContext2D,
      cssW: number,
      dpr: number,
      figure?: ViewFigureOptions,
    ): ZoomInsetHit[] => {
      const isPrint = printLockRef.current;
      const resolvedTheme = figure ? "light" : themeRef.current;
      const isDark = resolvedTheme === "dark";
      const pal = canvasPalette(resolvedTheme);
      const metrics = plotMetricsRef.current;
      const plotW = Math.max(1, cssW - PAD_LEFT - PAD_RIGHT);
      const ppmL = envelopeRef.current?.ppmLeft ?? stateRef.current.ppmLeft;
      const ppmR = envelopeRef.current?.ppmRight ?? stateRef.current.ppmRight;
      const allInsets = extraInsetsRef.current ?? localInsetsRef.current;
      if (insetViews.size > 0) {
        const liveIds = new Set(allInsets.map((i) => i.id));
        for (const [id, view] of insetViews) {
          if (!liveIds.has(id)) {
            view.canvas.width = 0;
            view.canvas.height = 0;
            insetViews.delete(id);
          }
        }
      }
      const rawInsets = shownInsets();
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
          const insetHot = !figure && (hoveredInsetActionRef.current?.id === inset.id || activeInsetDrag?.id === inset.id);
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

          if (!isPrint && !figure) {
            const closeHot = hoveredInsetActionRef.current?.id === inset.id && hoveredInsetActionRef.current.part === "close";
            ctx.fillStyle = closeHot ? pal.danger : pal.axisLabel;
            ctx.font = '700 11px "JetBrains Mono", monospace';
            ctx.textAlign = "center";
            ctx.textBaseline = "middle";
            ctx.fillText("×", closeX + closeSize * 0.5, closeY + closeSize * 0.5);
          }

          // The spectrum itself, drawn by the same code as the main view.
          const view = loadInset(inset);
          view.ox = Math.round(ix + 1);
          view.oy = Math.round(iy + headerH);
          view.w = Math.floor(iw - 2);
          view.h = Math.floor(ih - headerH - 1);
          const wasDirty = layer0DirtyRef.current;
          if (figure) {
            ctx.save();
            ctx.beginPath();
            ctx.rect(view.ox, view.oy, view.w, view.h);
            ctx.clip();
            inInset(inset, view, () => rasterizeLayer0(view.w, view.h, dpr, 2, INSET_PAD_BOTTOM, { ctx, opts: figure }, view));
            ctx.restore();
          } else {
            const key = [layer0Version, view.w, view.h, dpr, inset.yGain ?? 1, inset.baselinePct ?? ""].join("|");
            if (view.rasterKey !== key || view.rasterEnv !== view.env || wasDirty) {
              view.rasterKey = key;
              view.rasterEnv = view.env;
              inInset(inset, view, () => {
                rasterizeLayer0(view.w, view.h, dpr, 2, INSET_PAD_BOTTOM, undefined, view);
                view.hits = hitRefs.map((ref) => ref.current);
              });
            }
            ctx.drawImage(view.canvas, view.ox, view.oy, view.w, view.h);
          }
          layer0DirtyRef.current = wasDirty;

          // Resize corner grip (screen only)
          if (!isPrint && !figure) {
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
      return insetHits;
    };

    // Figure of the current view: the Layer-0 drawing code aimed at a file instead of the screen.
    // The plot area keeps its on-screen size; only the room taken by the toolbars is dropped.
    const renderFigure: RenderViewFigure = async (format, opts) => {
      // Copies can have a look of their own, the sheet included.
      const look = copyLook();
      const place = placeRef.current;
      const screenRect = cachedRectRef.current;
      const sheetOfCopy = look && isSpectraSheet(look.sheet) ? look.sheet : readSpectraSheet();
      const paper = assignModeRef.current ? null : sheetSize(sheetOfCopy);
      const box = container.getBoundingClientRect();
      const copyPlace = { left: 0, top: 0, k: 1, paper: paper !== null };
      const rect = { left: box.left, top: box.top, ...(paper ?? { width: box.width, height: box.height }) };
      const width = Math.max(1, Math.floor(rect.width));
      const hasHeader = opts.title !== "" || opts.info !== "";
      const top = hasHeader ? 30 : 10;
      const bottom = opts.axisLabel ? 38 : 24;
      // Paper keeps its size, whatever is written around the plot.
      const around = paper
        ? top + bottom
        : padTopFor(topHudHeightRef.current, assignModeRef.current) +
          padBottomFor(stateRef.current.activeHud, dockHeightRef.current, assignModeRef.current);
      const plotH = Math.max(40, Math.floor(rect.height) - around);
      const height = top + plotH + bottom;
      const draw = (ctx: CanvasRenderingContext2D, scale: number): void => {
        rasterizeLayer0(width, height, scale, top, bottom, { ctx, opts });
        if (opts.insets) {
          ctx.save();
          ctx.setTransform(scale, 0, 0, scale, 0, 0);
          drawInsets(ctx, width, scale, opts);
          ctx.restore();
        }
        if (hasHeader) {
          ctx.save();
          ctx.setTransform(scale, 0, 0, scale, 0, 0);
          ctx.fillStyle = "#1f2937";
          ctx.textBaseline = "middle";
          ctx.textAlign = "left";
          ctx.font = resolveSpectraFont("sans", 12, 600);
          if (opts.title) ctx.fillText(opts.title, PAD_LEFT, 14);
          ctx.textAlign = "right";
          ctx.font = resolveSpectraFont("sans", 11, 600);
          if (opts.info) ctx.fillText(opts.info, width - PAD_RIGHT, 14);
          ctx.restore();
        }
      };
      if (opts.insets) {
        await Promise.all(shownInsets().map((inset) => loadInset(inset).busy));
      }
      let ranged: { readonly state: SpectraState; readonly env: NonNullable<typeof envelopeRef.current> } | null = null;
      if (opts.range) {
        const at = stateRef.current;
        const { left, right } = opts.range;
        const { envelope } = await fetchSpectraFrameBinary({
          num_bins: 2800,
          ppm_left: left,
          ppm_right: right,
          ph0_deg: at.ph0Deg,
          ph1_deg: at.ph1Deg,
          pivot_ppm: at.pivotPpm,
          arpls_enabled: at.arplsEnabled,
          arpls_log10_lambda: at.arplsLog10Lambda,
          solvent_ref_ppm: at.solventRefPpm,
          dragging_phase: false,
        });
        ranged = { state: { ...at, ppmLeft: left, ppmRight: right, yScale: 1 }, env: envelope };
      }
      // Drawn at once, and the screen has its own look and size back before anything is waited for.
      const drawCopy = (ctx: CanvasRenderingContext2D, scale: number): void => {
        const onScreen = displayPrefsRef.current;
        const [screenState, screenEnv] = [stateRef.current, envelopeRef.current];
        if (ranged) {
          stateRef.current = ranged.state;
          envelopeRef.current = ranged.env;
        }
        // How the height follows the zoom stays as on screen.
        if (look)
          displayPrefsRef.current = {
            ...readSpectraDisplayPrefs(look.display),
            panIntensityMode: onScreen.panIntensityMode,
          };
        placeRef.current = copyPlace;
        cachedRectRef.current = rect;
        try {
          draw(ctx, scale);
        } finally {
          displayPrefsRef.current = onScreen;
          stateRef.current = screenState;
          envelopeRef.current = screenEnv;
          placeRef.current = place;
          cachedRectRef.current = screenRect;
          // The drawing code also stores hit areas; refresh them for the screen layout.
          layer0DirtyRef.current = true;
          schedulerRef.current?.markDirty();
        }
      };
      if (format === "png") {
        const { scale, bitmapWidth, bitmapHeight } = computePngExportDimensions(width, height, 4);
        const bitmap = document.createElement("canvas");
        bitmap.width = bitmapWidth;
        bitmap.height = bitmapHeight;
        const ctx = bitmap.getContext("2d");
        if (!ctx) throw new Error("2D canvas is unavailable");
        drawCopy(ctx, scale);
        const blob = await new Promise<Blob | null>((resolve) => bitmap.toBlob(resolve, "image/png"));
        if (!blob) throw new Error("the picture is too large for this browser");
        return new Uint8Array(await blob.arrayBuffer());
      }
      const rec = new VectorRecorder(width, height);
      drawCopy(rec as unknown as CanvasRenderingContext2D, 1);
      return format === "svg" ? new TextEncoder().encode(toSvg(rec)) : toPdf(rec);
    };
    if (renderFigureRef) renderFigureRef.current = renderFigure;

    // ---------------------------------------------------------------------------------------
    // Layer 1: Blit Layer-0 + draw predicted stick highlight, crosshair & zoom/integrate box
    // ---------------------------------------------------------------------------------------
    const drawFrame = (): void => {
      const rect = cachedRectRef.current;
      const cssW = Math.max(1, Math.floor(rect.width));
      const cssH = Math.max(1, Math.floor(rect.height));
      const dpr = Math.min(3, window.devicePixelRatio || 1) * placeRef.current.k;

      const targetW = Math.round(cssW * dpr);
      const targetH = Math.round(cssH * dpr);
      if (canvas.width !== targetW || canvas.height !== targetH) {
        canvas.width = targetW;
        canvas.height = targetH;
        layer0DirtyRef.current = true;
      }

      const [outerTop, padBottom] = screenPads();
      const axisY = cssH - padBottom;
      canvas.dataset.padTop = String(outerTop);
      canvas.dataset.axisY = String(axisY);
      canvas.dataset.labelBottomY = String(axisY + 33);

      if (layer0DirtyRef.current) {
        rasterizeLayer0(cssW, cssH, dpr, outerTop, padBottom);
      }

      const ctx = canvas.getContext("2d");
      if (!ctx) return;

      ctx.save();
      ctx.setTransform(1, 0, 0, 1, 0, 0);
      ctx.drawImage(layer0, 0, 0);
      ctx.restore();

      const drawMain = (): void => drawInteraction(ctx, cssW, cssH, dpr, outerTop, padBottom);
      const inset = pointerView === null ? undefined : shownInsets().find((i) => i.id === pointerView);
      if (!inset) {
        drawMain();
        return;
      }
      // Crosshair, hover marks and drag boxes belong to the inset under the pointer.
      withRefs(pointerRefs, pointerRefs.map((ref) => (ref === hoveredPivotRef ? false : null)), drawMain);
      const view = insetViewOf(inset.id);
      ctx.save();
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      ctx.beginPath();
      ctx.rect(view.ox, view.oy, view.w, view.h);
      ctx.clip();
      inInset(inset, view, () => drawInteraction(ctx, view.w, view.h, dpr, 2, INSET_PAD_BOTTOM));
      ctx.restore();
    };

    /** What changes with the pointer: hover marks, crosshair, drag boxes, and the insets. */
    const drawInteraction = (
      ctx: CanvasRenderingContext2D,
      cssW: number,
      cssH: number,
      dpr: number,
      outerTop: number,
      padBottom: number,
    ): void => {
      const s = stateRef.current;
      const isPrint = printLockRef.current;
      const resolvedTheme = themeRef.current;
      const pal = canvasPalette(resolvedTheme);
      const axisY = cssH - padBottom;
      const padTop = primaryTopRef.current ?? outerTop;
      const plotW = Math.max(1, cssW - PAD_LEFT - PAD_RIGHT);
      const plotH = Math.max(1, axisY - padTop);
      const env = envelopeRef.current;
      const ppmL = env?.ppmLeft ?? s.ppmLeft;
      const ppmR = env?.ppmRight ?? s.ppmRight;

      ctx.save();
      ctx.setTransform(dpr, 0, 0, dpr, viewOffset.x * dpr, viewOffset.y * dpr);

      const paneDrag = paneDragRef.current;
      if (paneDrag?.zoom) {
        const x1 = Math.max(PAD_LEFT, Math.min(paneDrag.startX, paneDrag.curX));
        const x2 = Math.min(cssW - PAD_RIGHT, Math.max(paneDrag.startX, paneDrag.curX));
        ctx.fillStyle = "rgba(37, 99, 235, 0.12)";
        ctx.fillRect(x1, paneDrag.pane.top, Math.max(1, x2 - x1), paneDrag.pane.bottom - paneDrag.pane.top);
      }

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

      // Peaks to choose from while a signal is put together: full dots are in it, rings are not.
      if (!assignModeRef.current && !isPrint && pickingForRef.current && env) {
        const perUnit = metrics.activeYRange / Math.max(1e-6, Math.abs(env.yMax), Math.abs(env.yMin));
        const mhz = Math.max(1, s.spectrometerMhz);
        ctx.save();
        ctx.beginPath();
        ctx.rect(PAD_LEFT, metrics.padTop, cssW - PAD_LEFT - PAD_RIGHT, metrics.expPlotBottom - metrics.padTop);
        ctx.clip();
        ctx.lineWidth = 1.6;
        ctx.strokeStyle = pal.accent;
        for (const m of multipletsRef.current) {
          const inIt = m.id === pickingForRef.current;
          for (const ppm of m.lines_ppm ?? (m.lines_hz ?? []).map((hz) => hz / mhz)) {
            const x = ppmToX(ppm, cssW, s.ppmLeft, s.ppmRight);
            if (x < PAD_LEFT || x > cssW - PAD_RIGHT) continue;
            const y = Math.max(
              metrics.padTop + 7,
              metrics.activeBaselineY - sampleEnvelopeLocalPeakValue(env, ppm, 3) * perUnit - 7,
            );
            ctx.beginPath();
            ctx.arc(x, y, inIt ? 5 : 3.5, 0, 2 * Math.PI);
            ctx.globalAlpha = inIt ? 1 : 0.55;
            ctx.fillStyle = inIt ? pal.accent : pal.paper;
            ctx.fill();
            ctx.stroke();
          }
        }
        // At the same distance as the lines of the signal: a click adds them.
        ctx.globalAlpha = 1;
        ctx.strokeStyle = pal.selection;
        for (const ppm of suggestedPeaksRef.current) {
          const x = ppmToX(ppm, cssW, s.ppmLeft, s.ppmRight);
          if (x < PAD_LEFT || x > cssW - PAD_RIGHT) continue;
          const y = Math.max(
            metrics.padTop + 7,
            metrics.activeBaselineY - sampleEnvelopeLocalPeakValue(env, ppm, 3) * perUnit - 7,
          );
          ctx.lineWidth = 2.4;
          ctx.beginPath();
          ctx.arc(x, y, 8, 0, 2 * Math.PI);
          ctx.globalAlpha = 0.18;
          ctx.fillStyle = pal.selection;
          ctx.fill();
          ctx.globalAlpha = 1;
          ctx.stroke();
          ctx.lineWidth = 1;
          ctx.setLineDash([3, 3]);
          ctx.beginPath();
          ctx.moveTo(x, Math.max(metrics.padTop, y - 34));
          ctx.lineTo(x, y - 9);
          ctx.stroke();
          ctx.setLineDash([]);
        }
        ctx.restore();
      }

      // Horizontal Threshold-Drag Peak Picking Live Band & Local Maxima Preview
      if (
        !assignModeRef.current &&
        !isPrint &&
        manualPeakModeRef.current &&
        peakThresholdDragRef.current?.active
      ) {
        const drag = peakThresholdDragRef.current;
        const x1 = Math.max(PAD_LEFT, Math.min(drag.startX, drag.curX));
        const x2 = Math.min(cssW - PAD_RIGHT, Math.max(drag.startX, drag.curX));
        const threshY = Math.max(metrics.padTop, Math.min(metrics.expPlotBottom, drag.curY));
        const envMaxAbs = env ? Math.max(1e-6, Math.abs(env.yMax), Math.abs(env.yMin)) : 1;
        const yPxPerUnit = metrics.activeYRange / envMaxAbs;
        const yThreshold = (metrics.activeBaselineY - threshY) / Math.max(1e-9, yPxPerUnit);
        const pct = Math.max(0, Math.min(100, (yThreshold / envMaxAbs) * 100));

        ctx.save();
        // Translucent highlighted band from plot top down to curY (startY is ignored!)
        ctx.fillStyle = pal.selectionSoft;
        ctx.fillRect(x1, metrics.padTop, Math.max(1, x2 - x1), Math.max(1, threshY - metrics.padTop));

        // Vertical region boundaries
        ctx.strokeStyle = pal.selection;
        ctx.globalAlpha = 0.55;
        ctx.lineWidth = 1;
        ctx.setLineDash([3, 3]);
        ctx.beginPath();
        ctx.moveTo(x1, metrics.padTop);
        ctx.lineTo(x1, metrics.expPlotBottom);
        ctx.moveTo(x2, metrics.padTop);
        ctx.lineTo(x2, metrics.expPlotBottom);
        ctx.stroke();

        // Crisp horizontal threshold line at curY
        ctx.globalAlpha = 1;
        ctx.strokeStyle = pal.accent;
        ctx.lineWidth = 1.6;
        ctx.setLineDash([5, 3]);
        ctx.beginPath();
        ctx.moveTo(x1, threshY);
        ctx.lineTo(x2, threshY);
        ctx.stroke();
        ctx.setLineDash([]);

        // Detect and highlight local maxima above curY inside [x1, x2]
        let previewCount = 0;
        const markedCount = peakMarkerHitsRef.current.filter((h) => h.x >= x1 && h.x <= x2).length;
        const removes = drag.remove || (markedCount > 0 && !hasPeakAbove(env, x1, x2, plotW, yThreshold));
        if (!removes && env && env.numBins >= 3) {
          const nBins = env.numBins;
          const bins = env.minMaxBins;
          const iStart = Math.max(1, Math.floor(((x1 - PAD_LEFT) / plotW) * (nBins - 1)));
          const iEnd = Math.min(nBins - 2, Math.ceil(((x2 - PAD_LEFT) / plotW) * (nBins - 1)));
          let lastPx = -Infinity;
          for (let i = iStart; i <= iEnd; i++) {
            const vCur = bins[i * 2 + 1]!;
            const vPrev = bins[(i - 1) * 2 + 1]!;
            const vNext = bins[(i + 1) * 2 + 1]!;
            if (vCur >= yThreshold && vCur >= vPrev && vCur > vNext) {
              const px = PAD_LEFT + (i / Math.max(1, nBins - 1)) * plotW;
              if (px - lastPx < 3) continue;
              lastPx = px;
              const py = Math.max(
                metrics.padTop + 3,
                Math.min(metrics.expPlotBottom - 3, metrics.activeBaselineY - vCur * yPxPerUnit),
              );
              previewCount += 1;
              ctx.strokeStyle = pal.accent;
              ctx.lineWidth = 1.1;
              ctx.beginPath();
              ctx.moveTo(px, Math.max(metrics.padTop + 2, py - 9));
              ctx.lineTo(px, py - 3);
              ctx.stroke();

              ctx.fillStyle = pal.accent;
              ctx.beginPath();
              ctx.arc(px, py, 3.2, 0, Math.PI * 2);
              ctx.fill();
              ctx.strokeStyle = pal.paper;
              ctx.lineWidth = 1;
              ctx.stroke();
            }
          }
        }

        // Live HUD readout
        const hudText = removes
          ? `Delete ${markedCount} peak${markedCount === 1 ? "" : "s"}`
          : `Threshold: ${pct.toFixed(1)}% · ${previewCount} peak${previewCount === 1 ? "" : "s"}`;
        const hw = Math.ceil(hudText.length * 5.8 + 14);
        const hh = 18;
        const hx = Math.max(PAD_LEFT + 4, Math.min(cssW - PAD_RIGHT - hw - 4, x2 - hw));
        const hy = Math.max(metrics.padTop + 4, Math.min(metrics.expPlotBottom - hh - 4, threshY - hh - 5));
        traceRoundedRectPath(ctx, hx, hy, hw, hh, 4);
        ctx.fillStyle = removes ? pal.danger : pal.pillBg;
        ctx.fill();
        ctx.strokeStyle = pal.accent;
        ctx.lineWidth = 1;
        ctx.stroke();
        ctx.fillStyle = removes ? "#ffffff" : pal.pillText;
        ctx.font = '600 9.5px "JetBrains Mono", monospace';
        ctx.textAlign = "center";
        ctx.textBaseline = "middle";
        ctx.fillText(hudText, hx + hw * 0.5, hy + hh * 0.5);
        ctx.restore();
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
        !boxZoomDragRef.current &&
        !peakThresholdDragRef.current?.active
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
        const number = activeDrag
          ? undefined
          : integralBoxesRef.current.find((b) => b.id === hoveredIntegralNumberRef.current);
        if (number) {
          ctx.save();
          traceRoundedRectPath(ctx, number.x - 3, number.y - 2, number.w + 6, number.h + 4, 4);
          ctx.strokeStyle = pal.selection;
          ctx.lineWidth = 1.25;
          ctx.stroke();
          ctx.restore();
        }
        for (const reg of integralRegionsRef.current) {
          const isHot = hoveredHandle?.id === reg.id || activeDrag?.id === reg.id;
          if (!isHot) {
            // The tilt anchor sits on the integral curve; alone it reads as a stray dot.
            if (!displayPrefsRef.current.showIntegralCurves) continue;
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

          if (displayPrefsRef.current.showIntegralCurves) {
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
          }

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

      if (enteredView === null) zoomInsetHitsRef.current = drawInsets(ctx, cssW, dpr);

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
        const { x: pointerX, y } = cursorPxRef.current;
        if (pointerX >= PAD_LEFT && pointerX <= cssW - PAD_RIGHT && y >= padTop && y <= axisY) {
          const isManualRef = !assignModeRef.current && s.manualRefActive;
          // In Ref mode the line jumps to the signal that a click would take.
          const refPeak = isManualRef ? refPeakAt(pointerX, cssW) : null;
          const x = refPeak ? ppmToX(refPeak.ppm, cssW, ppmL, ppmR) : pointerX;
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
          if (refPeak) {
            const m = plotMetricsRef.current;
            const unit = m.activeYRange / (env ? Math.max(1e-6, Math.abs(env.yMax), Math.abs(env.yMin)) : 1);
            ctx.beginPath();
            ctx.arc(x, Math.max(padTop + 4, m.activeBaselineY - refPeak.yValue * unit), 5, 0, Math.PI * 2);
            ctx.stroke();
          }
          const label = isManualRef ? `${refPeak ? "Ref peak" : "Ref"} δ ${ppmHere.toFixed(3)} ppm` : `δ ${ppmHere.toFixed(3)} ppm`;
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
      if (placeRef.current.paper) refreshCachedRect();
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

    const paneAt = (yCss: number): SplitPane | null =>
      stackModeRef.current === "split"
        ? (splitPanesRef.current.find((p) => yCss >= p.top && yCss < p.bottom) ?? null)
        : null;
    /** The pane under the pointer, if it has a ppm window of its own. */
    const hoveredOwnPane = (): SplitPane | null =>
      splitPanesRef.current.find((p) => p.id === hoverPaneIdRef.current && !p.linked) ?? null;
    const setPaneWindow = (pane: SplitPane, left: number, right: number): void => {
      if (pane.linked) {
        const s = stateRef.current;
        callbacksRef.current.onUpdateState(clampPpmWindow(left, right, s.fullPpmLeft, s.fullPpmRight));
        return;
      }
      const w = clampPpmWindow(left, right, pane.fullLeft, pane.fullRight);
      paneWindowsRef.current.set(pane.id, { left: w.ppmLeft, right: w.ppmRight });
      layer0DirtyRef.current = true;
      scheduler.markDirty();
    };

    const detachTrackpad = attachSpectraTrackpadNormalizer(canvas, {
      onPanPpmFraction: (deltaFrac) => inPointerView(() => {
        const own = hoveredOwnPane();
        if (own) {
          const move = -deltaFrac * (own.ppmLeft - own.ppmRight) * 0.75;
          setPaneWindow(own, own.ppmLeft + move, own.ppmRight + move);
          return;
        }
        const s = stateRef.current;
        const span = s.ppmLeft - s.ppmRight;
        const shift = -deltaFrac * span * 0.75;
        callbacksRef.current.onUpdateState(
          clampPpmWindow(s.ppmLeft + shift, s.ppmLeft + shift - span, s.fullPpmLeft, s.fullPpmRight),
        );
      }),
      onZoomX: (factor, screenX) => inPointerView(() => {
        const clientX = screenX / placeRef.current.k;
        const rect = cachedRectRef.current;
        const own = hoveredOwnPane();
        if (own) {
          const at = (clientX - rect.left - PAD_LEFT) / Math.max(1, rect.width - PAD_LEFT - PAD_RIGHT);
          const ownSpan = own.ppmLeft - own.ppmRight;
          const newSpan = Math.max(MIN_BOX_ZOOM_SPAN_PPM, Math.min(own.fullLeft - own.fullRight, ownSpan / factor));
          const left = own.ppmLeft - at * ownSpan + at * newSpan;
          setPaneWindow(own, left, left - newSpan);
          return;
        }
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
      }),
      onScaleY: (factor) => inPointerView(() => {
        const paneId = hoverPaneIdRef.current;
        if (paneId !== null && splitPanesRef.current.some((p) => p.id === paneId)) {
          const cur = paneYScaleRef.current.get(paneId) ?? 1;
          paneYScaleRef.current.set(paneId, Math.max(0.15, Math.min(MAX_Y_SCALE, cur * factor)));
          layer0DirtyRef.current = true;
          scheduler.markDirty();
          return;
        }
        const s = stateRef.current;
        const nextY = Math.max(0.15, Math.min(MAX_Y_SCALE, s.yScale * factor));
        callbacksRef.current.onUpdateState({ yScale: nextY });
      }),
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
      const tolX = touchOrPen ? 16 : 5;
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
      // Direct hit on top/vertical ppm label first (reverse order so manual peaks win ties/overlaps over auto-multiplets)
      for (let i = hits.length - 1; i >= 0; i--) {
        const h = hits[i]!;
        const boxH = h.labelH ?? 18;
        if (
          xCss >= h.labelX - h.labelW * 0.5 - pad &&
          xCss <= h.labelX + h.labelW * 0.5 + pad &&
          yCss >= h.labelY - pad &&
          yCss <= h.labelY + boxH + pad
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

    /** Removes the peak a label stands for: a hand-picked one, or an automatic signal. */
    const deletePeak = (hit: PeakMarkerHit): void => {
      if (manualPeaksRef.current?.some((pk) => pk.id === hit.id)) {
        callbacksRef.current.onDeleteManualPeak?.(hit.id);
        notifyClassifyMultipletForPpm(hit.ppm, { kind: "remove", id: hit.id });
      } else {
        callbacksRef.current.onDeleteAutoPeak?.(
          hit.id,
          displayPrefsRef.current.peakLabelMode === "all_peaks" ? hit.ppm : undefined,
        );
      }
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
        if (
          displayPrefsRef.current.showIntegralCurves &&
          Math.hypot(xCss - r.topHandleX, yCss - r.topHandleY) <= tol
        ) {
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
      } else if (hoveredIntegralNumberRef.current !== null) {
        next = "pointer";
      } else if (hoveredIntegralHandleRef.current) {
        next = hoveredIntegralHandleRef.current.part === "bias" ? "ns-resize" : "ew-resize";
      } else if (pivotDragRef.current || hoveredPivotRef.current) {
        next = "ew-resize";
      } else if (baselineKnotDragRef.current) {
        next = "grabbing";
      } else if (hoveredBaselineKnotRef.current !== null && !assignModeRef.current && baselineSplineModeRef.current) {
        next = "ew-resize";
      } else if (!assignModeRef.current && (pivotPickModeRef.current || pickingForRef.current)) {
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

    // The nearest number within `padPx`: the areas around neighbors overlap.
    const findIntegralBadgeAt = (xCss: number, yCss: number, padPx = 0): IntegralBadgeBox | null => {
      let best: IntegralBadgeBox | null = null;
      let bestDist = Infinity;
      for (const b of integralBoxesRef.current) {
        const dx = Math.max(b.x - xCss, 0, xCss - b.x - b.w);
        const dy = Math.max(b.y - yCss, 0, yCss - b.y - b.h);
        const dist = Math.hypot(dx, dy);
        if (dx <= padPx && dy <= padPx && dist < bestDist) {
          best = b;
          bestDist = dist;
        }
      }
      return best;
    };

    const openIntegralCalPopover = (box: IntegralBadgeBox, rect: { width: number; height: number }): void => {
      const top = Math.min(...integralBoxesRef.current.map((b) => b.y), box.y);
      const next = {
        id: box.id,
        label: box.label,
        x: viewOffset.x + Math.max(12, Math.min(box.x, Math.max(12, rect.width - 180))),
        // Above the numbers, so that they stay in view.
        y: viewOffset.y + Math.max(12, top - 112),
        at: performance.now(),
      };
      // Not before the mouse press is over: it would take the focus away from the field.
      window.setTimeout(() => {
        setCalDraft(Math.abs(box.currentH).toFixed(displayPrefsRef.current.integralDecimals));
        setCalPopover(next);
      }, 0);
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

    const notifyClassifyMultipletForPpm = (
      targetPpm: number,
      action: { readonly kind: "add"; readonly ppm: number } | { readonly kind: "remove"; readonly id: string },
    ): void => {
      const classifyCb = callbacksRef.current.onClassifyMultipletFromPeaks;
      if (!classifyCb) return;
      let best: { readonly id: string; readonly hi: number; readonly lo: number; readonly span: number } | null = null;
      for (const m of multipletsRef.current) {
        const override = localIntegralBoundsRef.current.get(m.id);
        const hi = override ? Math.max(override.ppmHigh, override.ppmLow) : Math.max(m.ppm_high, m.ppm_low);
        const lo = override ? Math.min(override.ppmHigh, override.ppmLow) : Math.min(m.ppm_high, m.ppm_low);
        if (targetPpm >= lo && targetPpm <= hi) {
          const span = hi - lo;
          if (!best || span < best.span) {
            best = { id: m.id, hi, lo, span };
          }
        }
      }
      if (!best) return;
      const existing = (manualPeaksRef.current ?? []).filter((pk) => {
        if (!Number.isFinite(pk.ppm)) return false;
        if (action.kind === "remove" && pk.id === action.id) return false;
        return pk.ppm >= best!.lo && pk.ppm <= best!.hi;
      });
      const ppms = existing.map((pk) => pk.ppm);
      if (action.kind === "add") ppms.push(action.ppm);
      ppms.sort((a, b) => b - a);
      const deduped = ppms.filter((p, idx, arr) => idx === 0 || Math.abs(arr[idx - 1]! - p) > 5e-4);
      if (deduped.length > 0) {
        classifyCb(best.id, deduped);
      }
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
          deletePeak(hitPeak);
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

    // Panes above the active spectrum: drag pans, Box Zoom selects a range, double click resets.
    const onPanePointerDown = (e: PointerEvent): void => {
      const rect = cachedRectRef.current;
      const pane = paneAt(e.clientY - rect.top);
      hoverPaneIdRef.current = pane?.id ?? null;
      if (!pane) return;
      e.stopImmediatePropagation();
      if (e.button !== 0 || paneDragRef.current) return;
      canvas.setPointerCapture(e.pointerId);
      const x = e.clientX - rect.left;
      paneDragRef.current = { pointerId: e.pointerId, pane, startX: x, curX: x, zoom: stateRef.current.boxZoomActive };
    };
    const onPanePointerMove = (e: PointerEvent): void => {
      const rect = cachedRectRef.current;
      const drag = paneDragRef.current;
      if (!drag) {
        if (e.buttons === 0) hoverPaneIdRef.current = paneAt(e.clientY - rect.top)?.id ?? null;
        return;
      }
      e.stopImmediatePropagation();
      if (drag.pointerId !== e.pointerId) return;
      drag.curX = e.clientX - rect.left;
      if (drag.zoom) {
        scheduler.markDirty();
        return;
      }
      const { pane } = drag;
      const move =
        ((drag.curX - drag.startX) / Math.max(1, rect.width - PAD_LEFT - PAD_RIGHT)) * (pane.ppmLeft - pane.ppmRight);
      if (move !== 0) setPaneWindow(pane, pane.ppmLeft + move, pane.ppmRight + move);
    };
    const onPanePointerEnd = (e: PointerEvent): void => {
      const drag = paneDragRef.current;
      if (!drag || drag.pointerId !== e.pointerId) return;
      e.stopImmediatePropagation();
      paneDragRef.current = null;
      if (drag.zoom && e.type === "pointerup" && Math.abs(drag.curX - drag.startX) > 4) {
        const w = Math.max(1, cachedRectRef.current.width - PAD_LEFT - PAD_RIGHT);
        const { pane } = drag;
        const toPpm = (x: number): number => pane.ppmLeft - ((x - PAD_LEFT) / w) * (pane.ppmLeft - pane.ppmRight);
        setPaneWindow(pane, toPpm(Math.min(drag.startX, drag.curX)), toPpm(Math.max(drag.startX, drag.curX)));
      }
      scheduler.markDirty();
    };
    const onPaneDoubleClick = (e: MouseEvent): void => {
      if (!assignModeRef.current && stateRef.current.activeHud === "phase") {
        const rect = cachedRectRef.current;
        const ppm = clampPivotPpm(xToPpm(e.clientX - rect.left, rect.width));
        callbacksRef.current.onUpdateState({ pivotPpm: ppm });
        callbacksRef.current.onPivotPpmChange?.(ppm);
        scheduler.markDirty();
        return;
      }
      const pane = paneAt(e.clientY - cachedRectRef.current.top);
      if (!pane) {
        if (!assignModeRef.current && stateRef.current.boxZoomActive) {
          callbacksRef.current.onFullSpectrum();
          // Showing the full spectrum leaves every tool; here the zoom goes on.
          callbacksRef.current.onUpdateState({ boxZoomActive: true });
        }
        return;
      }
      if (pane.linked) setPaneWindow(pane, stateRef.current.fullPpmLeft, stateRef.current.fullPpmRight);
      paneYScaleRef.current.delete(pane.id);
      paneWindowsRef.current.delete(pane.id);
      layer0DirtyRef.current = true;
      scheduler.markDirty();
    };

    const onPointerDown = (e: PointerEvent): void => {
      setRefPopover(null);
      setCalPopover(null);
      setDisplayPopoverOpen(false);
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
        !insetArmedRef.current &&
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

      // Manual Peak Pick & Delete Mode: Shift+click deletes; primary press starts click or horizontal threshold-drag
      if (!assignModeRef.current && manualPeakModeRef.current && e.button === 0) {
        if (e.shiftKey) {
          const hitPeak = findPeakMarkerNear(xCss, yCss, touchOrPen);
          if (hitPeak) {
            deletePeak(hitPeak);
            if (touchOrPen) triggerOsiHaptic("light");
            scheduler.markDirty();
            return;
          }
        }
          const metrics = plotMetricsRef.current;
          const inPlot =
            xCss >= PAD_LEFT &&
            xCss <= rect.width - PAD_RIGHT &&
            yCss >= metrics.padTop &&
            yCss <= metrics.expPlotBottom;
          if (inPlot) {
            canvas.setPointerCapture(e.pointerId);
            peakThresholdDragRef.current = {
              pointerId: e.pointerId,
              pointerType,
              startX: xCss,
              curX: xCss,
              curY: yCss,
              remove: e.shiftKey,
              active: false,
            };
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
      if (isNeutralMode && e.button === 0 && !e.altKey) {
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
      if (!assignModeRef.current && !chromatogramOverlayRef.current && (e.altKey || insetArmedRef.current) && e.button === 0 && s.activeHud !== "phase") {
        insetArmedRef.current = false;
        setInsetArmed(false);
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

      // Check clickable integral calibration badge (when not in assign/phase/zoom mode)
      const hitBadge =
        isNeutralMode
          ? findIntegralBadgeAt(xCss, yCss, INTEGRAL_NUMBER_PAD_PX)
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
        // On a signal (or its number) the top of the signal counts, beside one the place itself.
        const label = peakMarkerHitsRef.current.find(
          (h) =>
            Math.abs(xCss - h.labelX) <= h.labelW * 0.5 + 2 && yCss >= h.labelY - 2 && yCss <= h.labelY + (h.labelH ?? 18) + 2,
        );
        const near = refPeakAt(label ? ppmToX(label.ppm, rect.width, envelopeRef.current?.ppmLeft ?? s.ppmLeft, envelopeRef.current?.ppmRight ?? s.ppmRight) : xCss, rect.width);
        const clickedPpm = near?.ppm ?? label?.ppm ?? xToPpm(xCss, rect.width);
        setRefDraft((s.solventRefPpm ?? clickedPpm).toFixed(2));
        const next = {
          clickedPpm,
          x: viewOffset.x + Math.max(12, Math.min(xCss, rect.width - 210)),
          y: viewOffset.y + Math.max(40, Math.min(yCss, rect.height - 130)),
        };
        // Not before the mouse press is over: it would take the focus away from the field.
        window.setTimeout(() => setRefPopover(next), 0);
        if (near) {
          // The screen shows less than the data: read the exact top from a narrow piece of the spectrum.
          void exactPeak(near.ppm, rect.width).then((ppm) =>
            setRefPopover((open) => (open?.clickedPpm === clickedPpm ? { ...open, clickedPpm: ppm } : open)),
          );
        }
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
              if (hitBadge) {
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
                    setCalDraft(Math.abs(normH).toFixed(displayPrefsRef.current.integralDecimals));
                    setCalPopover({
                      id: hitMultiplet.id,
                      label: multipletDisplayLabel(hitMultiplet),
                      x: Math.max(12, Math.min(originXCss, Math.max(12, curRect.width - 180))),
                      y: Math.max(12, Math.min(originYCss - 70, Math.max(12, curRect.height - 130))),
                      at: performance.now(),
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
        const st = stateRef.current;
        const numbersClickable =
          !hitInset &&
          !assignModeRef.current &&
          st.activeHud === "none" &&
          !st.manualRefActive &&
          !st.boxZoomActive &&
          !st.integrateActive &&
          !pivotPickModeRef.current &&
          !manualPeakModeRef.current &&
          !insetArmedRef.current &&
          !baselineSplineModeRef.current;
        const onNumber = numbersClickable ? findIntegralBadgeAt(xCss, yCss) : null;
        const hitIntHandle = onNumber
          ? null
          : findIntegralHandleAt(xCss, yCss, isTouchOrPen(e.pointerType || "mouse"));
        const nextNumber =
          onNumber ??
          (numbersClickable && !hitIntHandle ? findIntegralBadgeAt(xCss, yCss, INTEGRAL_NUMBER_PAD_PX) : null);
        if (hoveredIntegralNumberRef.current !== (nextNumber?.id ?? null)) {
          hoveredIntegralNumberRef.current = nextNumber?.id ?? null;
          hoverChanged = true;
        }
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
        if (!assignModeRef.current && displayPrefsRef.current.describeSignals) {
          // The description is the later one of the two labels of a signal.
          const on = [...peakMarkerHitsRef.current].reverse().find(
            (h) =>
              Math.abs(xCss - h.labelX) <= h.labelW * 0.5 + 2 &&
              yCss >= h.labelY &&
              yCss <= h.labelY + (h.labelH ?? 18) &&
              multipletsRef.current.some((m) => m.id === h.id),
          );
          keepSignalActions(
            on
              ? {
                  id: on.id,
                  mark: {
                    left: on.labelX - on.labelW * 0.5 - 1,
                    top: on.labelY - 1,
                    width: on.labelW + 2,
                    height: (on.labelH ?? 18) + 2,
                  },
                  // Right below the text, so that the descriptions beside it stay in reach.
                  x: viewOffset.x + Math.max(4, Math.min(rect.width - 200, on.labelX - 12)),
                  y: viewOffset.y + on.labelY + (on.labelH ?? 18) + 1,
                }
              : null,
          );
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
          // Up and down only. About 10 degrees per 70 px, and ten times finer with Shift. The start
          // point moves along, so pressing or releasing Shift in the middle of a drag causes no jump.
          const deltaDeg = dy * (e.shiftKey ? 0.015 : 0.15) * (drag.isPh1 ? 2 : 1);
          drag.startX = e.clientX;
          drag.startY = e.clientY;
          if (drag.isPh1) {
            callbacksRef.current.onUpdateState({
              ph1Deg: (drag.origPh1 = Math.max(-360, Math.min(360, drag.origPh1 + deltaDeg))),
            });
          } else {
            callbacksRef.current.onUpdateState({
              ph0Deg: (drag.origPh0 = Math.max(-180, Math.min(180, drag.origPh0 + deltaDeg))),
            });
          }
        }
        return;
      }

      if (peakThresholdDragRef.current && peakThresholdDragRef.current.pointerId === e.pointerId) {
        const drag = peakThresholdDragRef.current;
        drag.curX = xCss;
        drag.curY = yCss;
        if (Math.abs(drag.curX - drag.startX) >= 6) {
          drag.active = true;
        }
        scheduler.markDirty();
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
        } else if (drag.part !== "bias") {
          // The edge handles lie over the numbers of narrow signals: a click without a drag is for the number.
          const rect = cachedRectRef.current;
          const box = findIntegralBadgeAt(e.clientX - rect.left, e.clientY - rect.top, INTEGRAL_NUMBER_PAD_PX);
          if (box) openIntegralCalPopover(box, rect);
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

      if (peakThresholdDragRef.current && peakThresholdDragRef.current.pointerId === e.pointerId) {
        const drag = peakThresholdDragRef.current;
        peakThresholdDragRef.current = null;
        if (!cancelled) {
          const rect = cachedRectRef.current;
          const metrics = plotMetricsRef.current;
          const plotW = Math.max(1, rect.width - PAD_LEFT - PAD_RIGHT);
          if (drag.remove && Math.abs(drag.curX - drag.startX) < 6) {
            // Shift+click beside a peak: nothing to delete, and it must not add one.
          } else if (Math.abs(drag.curX - drag.startX) < 6) {
            const rawPpm = xToPpm(drag.curX, rect.width);
            const snapped = snapToLocalExtremum(envelopeRef.current, rawPpm, plotW, stateRef.current.nucleus);
            // Clicking a peak that is already picked removes it (toggle).
            const ppmPerPx = Math.abs(xToPpm(PAD_LEFT, rect.width) - xToPpm(PAD_LEFT + plotW, rect.width)) / plotW;
            const picked = (manualPeaksRef.current ?? [])
              .filter((pk) => Number.isFinite(pk.ppm) && Math.abs(pk.ppm - snapped.ppm) <= 2 * ppmPerPx)
              .sort((a, b) => Math.abs(a.ppm - snapped.ppm) - Math.abs(b.ppm - snapped.ppm))[0];
            // The number itself, or the peak that a label marks. Other lines of a multiplet can
            // still be picked by hand.
            const shown = peakMarkerHitsRef.current;
            const marked =
              shown.find(
                (h) =>
                  Math.abs(drag.startX - h.labelX) <= h.labelW * 0.5 + 2 &&
                  drag.curY >= h.labelY - 2 &&
                  drag.curY <= h.labelY + (h.labelH ?? 18) + 2,
              ) ?? (picked ? undefined : shown.find((h) => Math.abs(h.ppm - snapped.ppm) <= 2 * ppmPerPx));
            if (marked) {
              deletePeak(marked);
            } else if (picked) {
              callbacksRef.current.onDeleteManualPeak?.(picked.id);
              notifyClassifyMultipletForPpm(picked.ppm, { kind: "remove", id: picked.id });
            } else {
              callbacksRef.current.onAddManualPeak?.(snapped.ppm);
              notifyClassifyMultipletForPpm(snapped.ppm, { kind: "add", ppm: snapped.ppm });
            }
          } else {
            const clampedX1 = Math.max(PAD_LEFT, Math.min(rect.width - PAD_RIGHT, drag.startX));
            const clampedX2 = Math.max(PAD_LEFT, Math.min(rect.width - PAD_RIGHT, drag.curX));
            const ppmA = xToPpm(clampedX1, rect.width);
            const ppmB = xToPpm(clampedX2, rect.width);
            const ppmHigh = Math.max(ppmA, ppmB);
            const ppmLow = Math.min(ppmA, ppmB);
            const clampedCurY = Math.max(metrics.padTop, Math.min(metrics.expPlotBottom, drag.curY));
            const env = envelopeRef.current;
            const envMaxAbs = env ? Math.max(1e-6, Math.abs(env.yMax), Math.abs(env.yMin)) : 1;
            const yPxPerUnit = metrics.activeYRange / envMaxAbs;
            const yThreshold = (metrics.activeBaselineY - clampedCurY) / Math.max(1e-9, yPxPerUnit);
            const marked = peakMarkerHitsRef.current.some(
              (h) => h.x >= Math.min(clampedX1, clampedX2) && h.x <= Math.max(clampedX1, clampedX2),
            );
            if (
              drag.remove ||
              (marked &&
                !hasPeakAbove(env, Math.min(clampedX1, clampedX2), Math.max(clampedX1, clampedX2), plotW, yThreshold))
            ) {
              if (marked) {
                callbacksRef.current.onDeletePeaksInRegion?.(
                  ppmHigh,
                  ppmLow,
                  displayPrefsRef.current.peakLabelMode === "all_peaks",
                );
              }
            } else {
              const byHand = new Set((manualPeaksRef.current ?? []).map((pk) => pk.id));
              const automatic = peakMarkerHitsRef.current.filter((h) => !byHand.has(h.id)).map((h) => h.ppm);
              callbacksRef.current.onPickPeaksInRegion?.(ppmHigh, ppmLow, yThreshold, automatic);
            }
          }
          if (isTouchOrPen(drag.pointerType)) triggerOsiHaptic("selection");
        }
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
          if (pickingForRef.current && inPlot) {
            const ppm = xToPpm(xCss, rect.width);
            const reach = Math.abs(ppm - xToPpm(xCss + (isTouchOrPen(activePan.pointerType) ? 16 : 8), rect.width));
            callbacksRef.current.onToggleSignalPeak?.(ppm, reach);
            lastTouchTap = null;
            return;
          }
          if (manualPeakModeRef.current && inPlot) {
            const plotW = Math.max(1, rect.width - PAD_LEFT - PAD_RIGHT);
            const rawPpm = xToPpm(xCss, rect.width);
            const snapped = snapToLocalExtremum(envelopeRef.current, rawPpm, plotW, stateRef.current.nucleus);
            callbacksRef.current.onAddManualPeak?.(snapped.ppm);
            notifyClassifyMultipletForPpm(snapped.ppm, { kind: "add", ppm: snapped.ppm });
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
          if (badgeTap && !assignModeRef.current) {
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
            // Keep Integrate sticky so consecutive integrals can be drawn until pressing Esc or picking another tool.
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
                yNorm: 0.1 + Math.floor(existing.length / 3) * 0.08,
                wNorm: 0.34,
                hNorm: 0.34,
                source: spectrumSource(),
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
            // Keep Box Zoom sticky for consecutive zooms until pressing Esc or switching tools.
            callbacksRef.current.onUpdateState({
              ...clampPpmWindow(leftPpm, rightPpm, s.fullPpmLeft, s.fullPpmRight),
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
      if (capturedView === undefined) enterPointerView(null);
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
      if (hoveredIntegralNumberRef.current !== null) {
        hoveredIntegralNumberRef.current = null;
        hoverCleared = true;
      }
      if (hoverPaneIdRef.current !== null) {
        hoverPaneIdRef.current = null;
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
    const routedHandlers = {
      onContextMenu: routed(onContextMenu),
      onPaneDoubleClick: routed(onPaneDoubleClick),
      onPointerDown: routed(onPointerDown),
      onPointerMove: routed(onPointerMove),
      onPointerUp: routed(onPointerUp),
      onPointerCancel: routed(onPointerCancel),
    };
    canvas.addEventListener("contextmenu", inSheet(routedHandlers.onContextMenu));
    // Registered first, so that they can keep events in the upper panes from the handlers below.
    // Right button held: the distance from where it was pressed, for reading a coupling. Nothing is kept.
    let ruler: { id: number; fromX: number; from: number; ppmAt: (clientX: number) => number } | null = null;
    const hideRuler = (): void => {
      ruler = null;
      if (rulerRef.current) rulerRef.current.hidden = true;
    };
    const drawRuler = (clientX: number): void => {
      const box = rulerRef.current;
      const label = box?.firstElementChild as HTMLElement | null | undefined;
      if (!ruler || !box || !label) return;
      const rect = cachedRectRef.current;
      const place = placeRef.current;
      const inStage = (at: number): number => place.left + (at - rect.left) * place.k;
      const x = Math.max(rect.left + PAD_LEFT, Math.min(rect.left + rect.width - PAD_RIGHT, clientX));
      const ppm = Math.abs(ruler.ppmAt(x) - ruler.from);
      const mhz = stateRef.current.spectrometerMhz;
      const hz = ppm * mhz;
      label.textContent = `${mhz > 0 ? `J = ${hz.toFixed(hz < 100 ? 2 : 1)} Hz · ` : ""}Δ ${ppm.toFixed(4)} ppm`;
      box.hidden = false;
      const start = inStage(Math.min(ruler.fromX, x));
      box.style.left = `${start}px`;
      box.style.width = `${Math.abs(x - ruler.fromX) * place.k}px`;
      box.style.top = `${place.top + plotMetricsRef.current.padTop * place.k}px`;
      box.style.height = `${(plotMetricsRef.current.expPlotBottom - plotMetricsRef.current.padTop) * place.k}px`;
      const half = label.offsetWidth / 2 + 4;
      const mid = Math.max(
        inStage(rect.left) + half,
        Math.min(inStage(rect.left + rect.width) - half, inStage((ruler.fromX + x) / 2)),
      );
      label.style.left = `${mid - start}px`;
    };
    const onRulerDown = (e: PointerEvent): void => {
      const s = stateRef.current;
      if (
        e.button !== 2 ||
        e.pointerType === "touch" ||
        s.activeHud === "phase" ||
        manualPeakModeRef.current ||
        baselineSplineModeRef.current ||
        chromatogramOverlayRef.current
      ) {
        return;
      }
      e.stopImmediatePropagation();
      const rect = { ...cachedRectRef.current };
      const pane = paneAt(e.clientY - rect.top);
      if (!pane) enterPointerView(insetAt(e.clientX - rect.left, e.clientY - rect.top));
      const ppmAt = pane
        ? (clientX: number): number =>
            pane.ppmLeft -
            ((clientX - rect.left - PAD_LEFT) / Math.max(1, rect.width - PAD_LEFT - PAD_RIGHT)) *
              (pane.ppmLeft - pane.ppmRight)
        : (clientX: number): number => {
            let ppm = 0;
            inPointerView(() => {
              ppm = xToPpm(clientX - cachedRectRef.current.left, cachedRectRef.current.width);
            });
            return ppm;
          };
      ruler = { id: e.pointerId, fromX: e.clientX, from: ppmAt(e.clientX), ppmAt };
      canvas.setPointerCapture(e.pointerId);
    };
    const onRulerMove = (e: PointerEvent): void => {
      if (!ruler || e.pointerId !== ruler.id) return;
      e.stopImmediatePropagation();
      if ((e.buttons & 2) === 0) hideRuler();
      else drawRuler(e.clientX);
    };
    const onRulerEnd = (e: PointerEvent): void => {
      if (!ruler || e.pointerId !== ruler.id) return;
      e.stopImmediatePropagation();
      hideRuler();
    };
    const onRulerMenu = (e: MouseEvent): void => e.preventDefault();
    canvas.addEventListener("pointerdown", inSheet(onRulerDown));
    canvas.addEventListener("pointermove", inSheet(onRulerMove));
    canvas.addEventListener("pointerup", inSheet(onRulerEnd));
    canvas.addEventListener("pointercancel", inSheet(onRulerEnd));
    canvas.addEventListener("contextmenu", inSheet(onRulerMenu));
    canvas.addEventListener("pointerdown", inSheet(onPanePointerDown));
    canvas.addEventListener("pointermove", inSheet(onPanePointerMove));
    canvas.addEventListener("pointerup", inSheet(onPanePointerEnd));
    canvas.addEventListener("pointercancel", inSheet(onPanePointerEnd));
    canvas.addEventListener("dblclick", inSheet(routedHandlers.onPaneDoubleClick));
    canvas.addEventListener("pointerdown", inSheet(routedHandlers.onPointerDown));
    canvas.addEventListener("pointermove", inSheet(routedHandlers.onPointerMove));
    canvas.addEventListener("pointerup", inSheet(routedHandlers.onPointerUp));
    canvas.addEventListener("pointercancel", inSheet(routedHandlers.onPointerCancel));
    canvas.addEventListener("pointerleave", inSheet(onPointerLeave));

    return () => {
      resizeObserver.disconnect();
      dockResizeObserver.disconnect();
      window.removeEventListener("resize", onWindowResize);
      window.removeEventListener("keydown", onShiftKeyChange);
      window.removeEventListener("keyup", onShiftKeyChange);
      detachTrackpad();
      canvas.removeEventListener("contextmenu", inSheet(routedHandlers.onContextMenu));
      canvas.removeEventListener("pointerdown", inSheet(onPanePointerDown));
      canvas.removeEventListener("pointermove", inSheet(onPanePointerMove));
      canvas.removeEventListener("pointerup", inSheet(onPanePointerEnd));
      canvas.removeEventListener("pointercancel", inSheet(onPanePointerEnd));
      canvas.removeEventListener("dblclick", inSheet(routedHandlers.onPaneDoubleClick));
      canvas.removeEventListener("pointerdown", inSheet(onRulerDown));
      canvas.removeEventListener("pointermove", inSheet(onRulerMove));
      canvas.removeEventListener("pointerup", inSheet(onRulerEnd));
      canvas.removeEventListener("pointercancel", inSheet(onRulerEnd));
      canvas.removeEventListener("contextmenu", inSheet(onRulerMenu));
      hideRuler();
      canvas.removeEventListener("pointerdown", inSheet(routedHandlers.onPointerDown));
      canvas.removeEventListener("pointermove", inSheet(routedHandlers.onPointerMove));
      canvas.removeEventListener("pointerup", inSheet(routedHandlers.onPointerUp));
      canvas.removeEventListener("pointercancel", inSheet(routedHandlers.onPointerCancel));
      canvas.removeEventListener("pointerleave", inSheet(onPointerLeave));
      cancelLongPress();
      activeTouches.clear();
      rejectedTouchIds.clear();
      if (renderFigureRef && renderFigureRef.current === renderFigure) {
        renderFigureRef.current = null;
      }
      for (const view of insetViews.values()) {
        view.canvas.width = 0;
        view.canvas.height = 0;
      }
      insetViews.clear();
      insetEnvelopes.clear();
      if (!assignModeRef.current) {
        setEphemeralCursorPpm(null);
      }
      scheduler.dispose();
    };
  }, []);

  const isDeptActive = isDeptSpectrum(state.nucleus, state.pulprog);
  const currentBaselineOffsetPct = isDeptActive
    ? displayPrefs.deptBaselineOffsetPct
    : displayPrefs.baselineOffsetPct;
  const effectivePeakDecimalsUi: SpectraPeakLabelDecimals =
    displayPrefs.peakLabelDecimals ?? (isProtonSpectrum(state.nucleus) ? 2 : 1);
  const handlePickFiles = onPickBrukerFiles ?? onPickBrukerFile;
  const clearManualPeakIfActive = (): void => {
    if (!effectiveManualPeakMode) return;
    if (onToggleManualPeakMode) onToggleManualPeakMode(false);
    else setLocalManualPeakMode(false);
  };
  const clearInsetArmedIfActive = (): void => {
    if (!insetArmedRef.current) return;
    insetArmedRef.current = false;
    setInsetArmed(false);
  };
  const acqFolder = acqMeta?.folderName?.trim() || "";
  const acqTitle = acqMeta?.title?.trim() || "";
  const acqPulprog = acqMeta?.pulprog?.trim() || state.pulprog?.trim() || "";
  const acqItems: string[] = [];
  if (acqFolder) acqItems.push(acqFolder);
  if (acqTitle) acqItems.push(acqTitle);
  acqItems.push(`${state.nucleus} ${state.spectrometerMhz.toFixed(1)} MHz`);
  if (acqPulprog) acqItems.push(acqPulprog);
  if (acqMeta?.d1_s != null && Number.isFinite(acqMeta.d1_s)) {
    acqItems.push(`D1 = ${acqMeta.d1_s.toFixed(2)} s`);
  }
  if (acqMeta?.aq_s != null && Number.isFinite(acqMeta.aq_s)) {
    acqItems.push(`AQ = ${acqMeta.aq_s.toFixed(2)} s`);
  }
  if (acqMeta?.ns != null && Number.isFinite(acqMeta.ns)) {
    acqItems.push(`NS = ${Math.round(acqMeta.ns)}`);
  }

  useEffect(() => layoutSheetRef.current(), [sheet, hasLoadedSpectrum]);

  /** The frame around the description that the buttons belong to. */
  const markOnStage = (m: SignalActions["mark"]) => {
    const { left, top, k, paper } = placeRef.current;
    return paper
      ? { left: left + m.left * k, top: top + m.top * k, width: m.width * k, height: m.height * k }
      : m;
  };
  /** Where a small form goes that was placed in the drawing; `above` of it must stay clear of the numbers below. */
  const onStage = (x: number, y: number, above: number): { left: number; top: number } => {
    const { left, top, k, paper } = placeRef.current;
    if (!paper) return { left: x, top: y };
    const room = (containerRef.current?.clientWidth ?? 800) - 220;
    return { left: Math.max(8, Math.min(room, left + x * k)), top: Math.max(8, top + (y + above) * k - above) };
  };

  return (
    <div
      ref={containerRef}
      className={`viewport-stage ${printPreviewLock ? "is-print-lock" : ""}`}
      style={{ touchAction: "none" }}
      aria-label={assignMode ? "BondSmith Assign Spectra Canvas" : "BondSmith 1D NMR Spectra Canvas"}
    >
      <div ref={rulerRef} className="spectra-ruler" hidden>
        <span />
      </div>
      <canvas
        ref={canvasRef}
        className="viewport-canvas"
        style={{
          touchAction: "none",
          cursor:
            !assignMode && (pivotPickMode || effectiveManualPeakMode || baselineSplineMode)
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
            <>
              {hasLoadedSpectrum && (acqFolder || acqTitle) && (
                <span
                  className="spectra-pill-badge spectra-folder-title-badge"
                  title={[acqFolder, acqTitle].filter(Boolean).join(" — ")}
                >
                  {acqFolder && <strong className="mono">{acqFolder}</strong>}
                  {acqFolder && acqTitle && <span aria-hidden="true"> · </span>}
                  {acqTitle && (
                    <span className="spectra-title-truncate">
                      {acqTitle.length > 42 ? `${acqTitle.slice(0, 41)}…` : acqTitle}
                    </span>
                  )}
                </span>
              )}
              {hasLoadedSpectrum && (
                <span className="spectra-pill-badge">
                  {state.nucleus} {state.spectrometerMhz.toFixed(1)} MHz · {state.solventName} (
                  {state.solventRefMatched && state.solventRefPpm != null
                    ? `${state.solventRefPpm.toFixed(2)} ppm · Fulmer 2010`
                    : state.topspinShown
                      ? "TopSpin reference"
                      : "unreferenced"}
                  )
                </span>
              )}
              {state.topspinAvailable && onShowTopspin && (
                <span
                  className="spectra-seg-group"
                  role="group"
                  aria-label="Processing shown"
                  style={{ pointerEvents: "auto" }}
                >
                  <button
                    type="button"
                    className={`spectra-seg-btn ${state.topspinShown ? "" : "is-active"}`}
                    aria-pressed={!state.topspinShown}
                    title="Spectrum processed here from the FID"
                    onClick={() => state.topspinShown && onShowTopspin(false)}
                  >
                    Reprocessed
                  </button>
                  <button
                    type="button"
                    className={`spectra-seg-btn ${state.topspinShown ? "is-active" : ""}`}
                    aria-pressed={state.topspinShown === true}
                    title="Spectrum as TopSpin saved it (pdata 1r)"
                    onClick={() => !state.topspinShown && onShowTopspin(true)}
                  >
                    TopSpin
                  </button>
                </span>
              )}
            </>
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
          {hasLoadedSpectrum && (
            <>
              <button type="button" className="spectra-import-btn is-primary" onClick={onPickBrukerFolder}>
                Open NMR Folder…
              </button>
              <button type="button" className="spectra-import-btn" onClick={handlePickFiles}>
                Open NMR ZIP / File…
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
          {hasLoadedSpectrum && (
            <span className="spectra-pill-badge mono">
              NMR1 {(lastPayloadBytes / 1024).toFixed(1)} KB · {lastIpcMs.toFixed(2)} ms
            </span>
          )}
          {hasLoadedSpectrum && !chromatogramOverlay && acqItems.length > 0 && (
            <div className="spectra-acq-strip" aria-label="Acquisition parameters">
              {acqItems.map((item, idx) => (
                <span key={`${idx}-${item}`} className="spectra-acq-item">
                  {idx > 0 && <span className="spectra-acq-sep" aria-hidden="true">·</span>}
                  <span>{item}</span>
                </span>
              ))}
            </div>
          )}
        </div>
      )}

      {/* Manual Shift Reference popover */}
      {!assignMode && refPopover && (
        <form
          className="spectra-inline-popover"
          style={onStage(refPopover.x, refPopover.y, 0)}
          onSubmit={(e) => {
            e.preventDefault();
            const target = Number(refDraft);
            if (Number.isFinite(target)) {
              const delta = target - refPopover.clickedPpm;
              onManualReference(delta, target);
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
            onFocus={(e) => e.currentTarget.select()}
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

      {!assignMode && signalActions && (
        <div className="spectra-signal-mark" style={markOnStage(signalActions.mark)} aria-hidden="true" />
      )}
      {!assignMode && signalActions && (
        <div
          className="spectra-signal-actions"
          style={onStage(signalActions.x, signalActions.y, 0)}
          onMouseEnter={() => keepSignalActions(signalActions)}
          onMouseLeave={() => keepSignalActions(null)}
        >
          <button
            type="button"
            title="Multiplicity and J from the peaks of this signal: those placed by hand, or those found"
            onClick={() => onCalculateJ?.(signalActions.id)}
          >
            Calculate J
          </button>
          <button
            type="button"
            title="Describe it as a multiplet (m), without J"
            onClick={() => onSetMultiplet?.(signalActions.id)}
          >
            As multiplet
          </button>
          {onPickFor && (
            <button
              type="button"
              title="Then click the other peaks of this signal: a doublet, a quartet, a septet. Other peaks may lie between."
              onClick={() => {
                onPickFor(signalActions.id);
                setSignalActions(null);
              }}
            >
              Add peak
            </button>
          )}
        </div>
      )}

      {/* Integral calibration popover */}
      {!assignMode && calPopover && (
        <form
          key={calPopover.at}
          className="spectra-inline-popover"
          style={onStage(calPopover.x, calPopover.y, 112)}
          onSubmit={(e) => {
            e.preventDefault();
            const refH = Number(calDraft);
            if (Number.isFinite(refH) && refH > 0) {
              onCalibrateIntegral(calPopover.id, refH);
            }
            setCalPopover(null);
          }}
        >
          <div className="popover-section-title">Set {calPopover.label} integral to</div>
          <input
            autoFocus
            type="number"
            step="any"
            min="0.01"
            className="mono-input"
            value={calDraft}
            aria-label="Reference integral value"
            onFocus={(e) => e.currentTarget.select()}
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
              Set
            </button>
          </div>
        </form>
      )}

      {!assignMode && (
        <div ref={hudDockRef} className="spectra-hud-dock">
          {state.activeHud === "phase" && (
            <div className="spectra-floating-hud is-phase">
              <div className="hud-header">
                <strong>Phase</strong>
                <span className="hud-hint">Drag up/down: PH0 · Right button: PH1 · Shift: 10× finer · Dashed line: pivot, drag it or double-click a peak</span>
                <span className="hud-metric">Rust: {lastIpcMs.toFixed(2)} ms</span>
              </div>
              <div className="hud-controls">
                <PhaseControl
                  name="PH0"
                  value={state.ph0Deg}
                  limit={180}
                  degPerPx={0.15}
                  onDragging={(on) => {
                    draggingPhaseRef.current = on;
                  }}
                  onLive={(v) => onUpdateState({ ph0Deg: v })}
                  onCommit={(v) => onCommitPhase(v, stateRef.current.ph1Deg)}
                />
                <PhaseControl
                  name="PH1"
                  value={state.ph1Deg}
                  limit={360}
                  degPerPx={0.3}
                  onDragging={(on) => {
                    draggingPhaseRef.current = on;
                  }}
                  onLive={(v) => onUpdateState({ ph1Deg: v })}
                  onCommit={(v) => onCommitPhase(stateRef.current.ph0Deg, v)}
                />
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

          {displayPopoverOpen && (
            <div
              className="spectra-display-popover"
              role="dialog"
              aria-label="Spectra display settings"
              onPointerDown={(e) => e.stopPropagation()}
            >
              <div className="spectra-display-head">
                <strong>Display Settings</strong>
                <button
                  type="button"
                  className="spectra-display-close"
                  aria-label="Close display settings"
                  onClick={() => setDisplayPopoverOpen(false)}
                >
                  ×
                </button>
              </div>

              <div className="spectra-display-section">
                <span className="spectra-display-label">Sheet</span>
                <div className="spectra-seg-group" role="group" aria-label="Sheet size">
                  {SPECTRA_SHEETS.map(([id, label]) => (
                    <button
                      key={id}
                      type="button"
                      className={`spectra-seg-btn ${sheet === id ? "is-active" : ""}`}
                      aria-pressed={sheet === id}
                      title={
                        id === "window"
                          ? "The spectrum fills the window"
                          : "Paper of a fixed size: a smaller window only scales it. Saved and copied figures have this size."
                      }
                      onClick={() => setSpectraSheet(id)}
                    >
                      {label}
                    </button>
                  ))}
                </div>
              </div>

              <div className="spectra-seg-group spectra-display-tabs" role="tablist" aria-label="Display settings tabs">
                <button
                  type="button"
                  role="tab"
                  aria-selected={displayPopoverTab === "trace"}
                  className={`spectra-seg-btn ${displayPopoverTab === "trace" ? "is-active" : ""}`}
                  onClick={() => setDisplayPopoverTab("trace")}
                >
                  Trace &amp; Grid
                </button>
                <button
                  type="button"
                  role="tab"
                  aria-selected={displayPopoverTab === "peaks"}
                  className={`spectra-seg-btn ${displayPopoverTab === "peaks" ? "is-active" : ""}`}
                  onClick={() => setDisplayPopoverTab("peaks")}
                >
                  Peak Labels
                </button>
                <button
                  type="button"
                  role="tab"
                  aria-selected={displayPopoverTab === "integrals"}
                  className={`spectra-seg-btn ${displayPopoverTab === "integrals" ? "is-active" : ""}`}
                  onClick={() => setDisplayPopoverTab("integrals")}
                >
                  Integrals
                </button>
                <button
                  type="button"
                  role="tab"
                  aria-selected={displayPopoverTab === "range"}
                  className={`spectra-seg-btn ${displayPopoverTab === "range" ? "is-active" : ""}`}
                  onClick={() => setDisplayPopoverTab("range")}
                >
                  Range
                </button>
              </div>

              {displayPopoverTab === "range" && <PaperRangeSettings />}

              {displayPopoverTab === "trace" && (
                <>
                  <div className="spectra-display-section">
                    <span className="spectra-display-label">Plot Grid</span>
                    <label className="spectra-display-check">
                      <input
                        type="checkbox"
                        checked={displayPrefs.showGrid}
                        onChange={(e) => updateDisplayPrefs({ showGrid: e.target.checked })}
                      />
                      <span>Show vertical grid lines</span>
                    </label>
                  </div>

                  <div className="spectra-display-section">
                    <span className="spectra-display-label">Trace Color &amp; Width</span>
                    <div className="spectra-swatch-row" role="group" aria-label="Trace color swatches">
                      {TRACE_COLOR_SWATCHES.map((sw) => {
                        const active = displayPrefs.traceColor === sw.value;
                        return (
                          <button
                            key={sw.value || "default"}
                            type="button"
                            className={`spectra-swatch-btn ${active ? "is-active" : ""} ${!sw.value ? "is-default" : ""}`}
                            style={sw.value ? { backgroundColor: sw.value } : undefined}
                            title={sw.label}
                            aria-label={sw.label}
                            aria-pressed={active}
                            onClick={() => updateDisplayPrefs({ traceColor: sw.value })}
                          />
                        );
                      })}
                      <label className="spectra-swatch-custom" title="Custom trace color">
                        <input
                          type="color"
                          aria-label="Custom trace color"
                          value={displayPrefs.traceColor || (theme === "dark" ? "#38bdf8" : "#0f172a")}
                          onChange={(e) => updateDisplayPrefs({ traceColor: e.target.value })}
                        />
                      </label>
                    </div>
                    <label className="spectra-display-slider">
                      <span>Line width: {displayPrefs.traceLineWidth.toFixed(2)} px</span>
                      <input
                        type="range"
                        min={0.5}
                        max={3.0}
                        step={0.05}
                        value={displayPrefs.traceLineWidth}
                        onChange={(e) =>
                          updateDisplayPrefs({
                            traceLineWidth: Math.max(0.5, Math.min(3.0, Number(e.target.value))),
                          })
                        }
                      />
                    </label>
                  </div>

                  <div className="spectra-display-section">
                    <div className="spectra-display-row">
                      <span
                        className="spectra-display-label"
                        title="Fixed keeps peak heights when you move or zoom along the ppm axis (H fits them once). Auto always refits them to the tallest visible peak."
                      >
                        Height on Zoom / Move
                      </span>
                      <div className="spectra-seg-group" role="group" aria-label="Peak height on zoom and move">
                        <button
                          type="button"
                          className={`spectra-seg-btn ${displayPrefs.panIntensityMode === "fixed" ? "is-active" : ""}`}
                          onClick={() => {
                            updateDisplayPrefs({ panIntensityMode: "fixed" });
                            requestBinaryFrame.current?.();
                          }}
                        >
                          Fixed
                        </button>
                        <button
                          type="button"
                          className={`spectra-seg-btn ${displayPrefs.panIntensityMode === "auto" ? "is-active" : ""}`}
                          onClick={() => {
                            updateDisplayPrefs({ panIntensityMode: "auto" });
                            requestBinaryFrame.current?.();
                          }}
                        >
                          Auto
                        </button>
                      </div>
                    </div>
                    <div className="spectra-display-row">
                      <span className="spectra-display-label">Baseline Anchor</span>
                      <div className="spectra-seg-group" role="group" aria-label="Baseline anchor mode">
                        <button
                          type="button"
                          className={`spectra-seg-btn ${displayPrefs.baselineMode === "fixed" ? "is-active" : ""}`}
                          onClick={() => updateDisplayPrefs({ baselineMode: "fixed" })}
                        >
                          Fixed
                        </button>
                        <button
                          type="button"
                          className={`spectra-seg-btn ${displayPrefs.baselineMode === "auto" ? "is-active" : ""}`}
                          onClick={() => updateDisplayPrefs({ baselineMode: "auto" })}
                        >
                          Auto
                        </button>
                      </div>
                    </div>
                    {displayPrefs.baselineMode === "fixed" && (
                      <label className="spectra-display-slider">
                        <span>
                          Baseline height: {Math.round(currentBaselineOffsetPct)}%
                          {isDeptActive ? " (DEPT)" : ""}
                        </span>
                        <input
                          type="range"
                          min={0}
                          max={90}
                          step={1}
                          value={currentBaselineOffsetPct}
                          onChange={(e) => {
                            const v = Math.max(0, Math.min(90, Number(e.target.value)));
                            updateDisplayPrefs(
                              isDeptActive ? { deptBaselineOffsetPct: v } : { baselineOffsetPct: v },
                            );
                          }}
                        />
                      </label>
                    )}
                    {(extraInsets ?? localInsetsRef.current)
                      .filter((inset) => !inset.source || inset.source === `${state.loadedFolder ?? ""}|${state.nucleus}`)
                      .map((inset) => {
                        const pct = inset.baselinePct ?? INSET_BASELINE_PCT;
                        return (
                          <label key={inset.id} className="spectra-display-slider">
                            <span>
                              Inset {inset.ppmHigh.toFixed(2)}–{inset.ppmLow.toFixed(2)} baseline: {Math.round(pct)}%
                            </span>
                            <input
                              type="range"
                              min={0}
                              max={90}
                              step={1}
                              value={pct}
                              onChange={(e) => {
                                const next = { ...inset, baselinePct: Number(e.target.value) };
                                if (!extraInsets) {
                                  localInsetsRef.current = localInsetsRef.current.map((i) => (i.id === next.id ? next : i));
                                }
                                onUpdateZoomInset?.(next);
                                schedulerRef.current?.markDirty();
                              }}
                            />
                          </label>
                        );
                      })}
                  </div>
                </>
              )}

              {displayPopoverTab === "peaks" && (
                <div className="spectra-display-section">
                  <div className="spectra-display-row">
                    <span className="spectra-display-label">Mode</span>
                    <div className="spectra-seg-group" role="group" aria-label="Peak label mode">
                      <button
                        type="button"
                        className={`spectra-seg-btn ${displayPrefs.peakLabelMode === "center" ? "is-active" : ""}`}
                        onClick={() => updateDisplayPrefs({ peakLabelMode: "center" })}
                      >
                        Center
                      </button>
                      <button
                        type="button"
                        className={`spectra-seg-btn ${displayPrefs.peakLabelMode === "all_peaks" ? "is-active" : ""}`}
                        onClick={() => updateDisplayPrefs({ peakLabelMode: "all_peaks" })}
                      >
                        All Peaks
                      </button>
                    </div>
                  </div>

                  <label className="spectra-display-check">
                    <input
                      type="checkbox"
                      checked={displayPrefs.showSignalNames}
                      onChange={(e) => updateDisplayPrefs({ showSignalNames: e.target.checked })}
                    />
                    <span>Signal names (M1, M2…)</span>
                  </label>

                  <div className="spectra-display-row">
                    <span className="spectra-display-label">Orientation</span>
                    <div className="spectra-seg-group" role="group" aria-label="Peak label orientation">
                      <button
                        type="button"
                        className={`spectra-seg-btn ${displayPrefs.peakLabelOrientation === "vertical" ? "is-active" : ""}`}
                        onClick={() => updateDisplayPrefs({ peakLabelOrientation: "vertical" })}
                      >
                        Vertical
                      </button>
                      <button
                        type="button"
                        className={`spectra-seg-btn ${displayPrefs.peakLabelOrientation === "horizontal" ? "is-active" : ""}`}
                        onClick={() => updateDisplayPrefs({ peakLabelOrientation: "horizontal" })}
                      >
                        Horizontal
                      </button>
                    </div>
                  </div>

                  <div className="spectra-display-row">
                    <span className="spectra-display-label">Placement</span>
                    <div className="spectra-seg-group" role="group" aria-label="Peak label placement">
                      <button
                        type="button"
                        className={`spectra-seg-btn ${displayPrefs.peakLabelPlacement === "top" ? "is-active" : ""}`}
                        onClick={() => updateDisplayPrefs({ peakLabelPlacement: "top" })}
                      >
                        Top Row
                      </button>
                      <button
                        type="button"
                        className={`spectra-seg-btn ${displayPrefs.peakLabelPlacement === "above_peak" ? "is-active" : ""}`}
                        onClick={() => updateDisplayPrefs({ peakLabelPlacement: "above_peak" })}
                      >
                        Above Peak
                      </button>
                    </div>
                  </div>

                  <label className="spectra-display-check">
                    <input
                      type="checkbox"
                      checked={displayPrefs.onePeakColor}
                      onChange={(e) => updateDisplayPrefs({ onePeakColor: e.target.checked })}
                    />
                    <span>Same color for manual and automatic peaks</span>
                  </label>
                  <div className="spectra-display-row">
                    <span className="spectra-display-label">Decimals</span>
                    <div className="spectra-seg-group" role="group" aria-label="Peak shift decimal places">
                      {([1, 2, 3, 4] as const).map((dec) => (
                        <button
                          key={dec}
                          type="button"
                          className={`spectra-seg-btn ${effectivePeakDecimalsUi === dec ? "is-active" : ""}`}
                          aria-pressed={effectivePeakDecimalsUi === dec}
                          onClick={() => updateDisplayPrefs({ peakLabelDecimals: dec })}
                        >
                          {dec}
                        </button>
                      ))}
                    </div>
                  </div>

                  <div className="spectra-display-row">
                    <span className="spectra-display-label">Font</span>
                    <div className="spectra-seg-group" role="group" aria-label="Peak label font family">
                      {(["mono", "sans", "serif"] as const).map((fam) => (
                        <button
                          key={fam}
                          type="button"
                          className={`spectra-seg-btn ${displayPrefs.peakLabelFont === fam ? "is-active" : ""}`}
                          onClick={() => updateDisplayPrefs({ peakLabelFont: fam })}
                        >
                          {fam === "mono" ? "Mono" : fam === "sans" ? "Sans" : "Serif"}
                        </button>
                      ))}
                    </div>
                  </div>

                  <label className="spectra-display-slider">
                    <span>Font size: {displayPrefs.peakLabelSize.toFixed(1)} px</span>
                    <input
                      type="range"
                      min={8}
                      max={16}
                      step={0.5}
                      value={displayPrefs.peakLabelSize}
                      onChange={(e) =>
                        updateDisplayPrefs({
                          peakLabelSize: Math.max(8, Math.min(16, Number(e.target.value))),
                        })
                      }
                    />
                  </label>

                  <div className="spectra-display-row">
                    <span className="spectra-display-label">Color</span>
                    <div className="spectra-swatch-row">
                      <button
                        type="button"
                        className={`spectra-swatch-btn is-default ${displayPrefs.peakLabelColor === "" ? "is-active" : ""}`}
                        title="Theme default"
                        aria-label="Theme default peak label color"
                        onClick={() => updateDisplayPrefs({ peakLabelColor: "" })}
                      />
                      <label className="spectra-swatch-custom" title="Custom peak label color">
                        <input
                          type="color"
                          aria-label="Custom peak label color"
                          value={displayPrefs.peakLabelColor || (theme === "dark" ? "#e2e8f0" : "#0f172a")}
                          onChange={(e) => updateDisplayPrefs({ peakLabelColor: e.target.value })}
                        />
                      </label>
                    </div>
                  </div>
                </div>
              )}

              {displayPopoverTab === "integrals" && (
                <div className="spectra-display-section">
                  <label className="spectra-display-check">
                    <input
                      type="checkbox"
                      checked={displayPrefs.showIntegralBands}
                      onChange={(e) => updateDisplayPrefs({ showIntegralBands: e.target.checked })}
                    />
                    <span>Show shaded integral bands</span>
                  </label>
                  <label className="spectra-display-check">
                    <input
                      type="checkbox"
                      checked={displayPrefs.showIntegralCurves}
                      onChange={(e) => updateDisplayPrefs({ showIntegralCurves: e.target.checked })}
                    />
                    <span>Show integral step curves</span>
                  </label>

                  <div className="spectra-display-row">
                    <span className="spectra-display-label">Label Style</span>
                    <div className="spectra-seg-group" role="group" aria-label="Integral label style">
                      <button
                        type="button"
                        className={`spectra-seg-btn ${displayPrefs.integralLabelStyle === "plain" ? "is-active" : ""}`}
                        onClick={() => updateDisplayPrefs({ integralLabelStyle: "plain" })}
                      >
                        Plain
                      </button>
                      <button
                        type="button"
                        className={`spectra-seg-btn ${displayPrefs.integralLabelStyle === "badge" ? "is-active" : ""}`}
                        onClick={() => updateDisplayPrefs({ integralLabelStyle: "badge" })}
                      >
                        Badge
                      </button>
                    </div>
                  </div>

                  <div className="spectra-display-row">
                    <span className="spectra-display-label">Orientation</span>
                    <div className="spectra-seg-group" role="group" aria-label="Integral label orientation">
                      <button
                        type="button"
                        className={`spectra-seg-btn ${displayPrefs.integralLabelOrientation === "horizontal" ? "is-active" : ""}`}
                        onClick={() => updateDisplayPrefs({ integralLabelOrientation: "horizontal" })}
                      >
                        Horizontal
                      </button>
                      <button
                        type="button"
                        className={`spectra-seg-btn ${displayPrefs.integralLabelOrientation === "vertical" ? "is-active" : ""}`}
                        onClick={() => updateDisplayPrefs({ integralLabelOrientation: "vertical" })}
                      >
                        Vertical
                      </button>
                    </div>
                  </div>

                  <div className="spectra-display-row">
                    <span className="spectra-display-label">Font</span>
                    <div className="spectra-seg-group" role="group" aria-label="Integral label font family">
                      {(["mono", "sans", "serif"] as const).map((fam) => (
                        <button
                          key={fam}
                          type="button"
                          className={`spectra-seg-btn ${displayPrefs.integralLabelFont === fam ? "is-active" : ""}`}
                          onClick={() => updateDisplayPrefs({ integralLabelFont: fam })}
                        >
                          {fam === "mono" ? "Mono" : fam === "sans" ? "Sans" : "Serif"}
                        </button>
                      ))}
                    </div>
                  </div>

                  <div className="spectra-display-row">
                    <span className="spectra-display-label">Decimals</span>
                    <div className="spectra-seg-group" role="group" aria-label="Integral decimal places">
                      {INTEGRAL_DECIMALS.map((dec) => (
                        <button
                          key={dec}
                          type="button"
                          className={`spectra-seg-btn ${displayPrefs.integralDecimals === dec ? "is-active" : ""}`}
                          aria-pressed={displayPrefs.integralDecimals === dec}
                          onClick={() => updateDisplayPrefs({ integralDecimals: dec })}
                        >
                          {dec}
                        </button>
                      ))}
                    </div>
                  </div>

                  <label className="spectra-display-slider">
                    <span>Font size: {displayPrefs.integralLabelSize.toFixed(1)} px</span>
                    <input
                      type="range"
                      min={8}
                      max={16}
                      step={0.5}
                      value={displayPrefs.integralLabelSize}
                      onChange={(e) =>
                        updateDisplayPrefs({
                          integralLabelSize: Math.max(8, Math.min(16, Number(e.target.value))),
                        })
                      }
                    />
                  </label>

                  <div className="spectra-display-row">
                    <span className="spectra-display-label">Color</span>
                    <div className="spectra-swatch-row">
                      <button
                        type="button"
                        className={`spectra-swatch-btn is-default ${displayPrefs.integralLabelColor === "" ? "is-active" : ""}`}
                        title="Theme default"
                        aria-label="Theme default integral label color"
                        onClick={() => updateDisplayPrefs({ integralLabelColor: "" })}
                      />
                      <label className="spectra-swatch-custom" title="Custom integral label color">
                        <input
                          type="color"
                          aria-label="Custom integral label color"
                          value={displayPrefs.integralLabelColor || (theme === "dark" ? "#e2e8f0" : "#0f172a")}
                          onChange={(e) => updateDisplayPrefs({ integralLabelColor: e.target.value })}
                        />
                      </label>
                    </div>
                  </div>
                </div>
              )}
              <CopyLookSettings />
            </div>
          )}

          <div className="spectra-pill-bar" role="toolbar" aria-label="1D NMR quick actions">
            <button
              type="button"
              className={`pill-action ${state.activeHud === "phase" ? "is-active" : ""}`}
              onClick={() => {
                clearManualPeakIfActive();
                clearInsetArmedIfActive();
                onUpdateState({
                  activeHud: state.activeHud === "phase" ? "none" : "phase",
                  boxZoomActive: false,
                  manualRefActive: false,
                  integrateActive: false,
                });
              }}
            >
              <kbd>P</kbd> Phase
            </button>
            <button type="button" className="pill-action" onClick={onAutoPhase}>
              <kbd>⇧P</kbd> Auto-Phase
            </button>
            <button
              type="button"
              className={`pill-action ${state.activeHud === "baseline" ? "is-active" : ""}`}
              onClick={() => {
                clearManualPeakIfActive();
                clearInsetArmedIfActive();
                onUpdateState({
                  activeHud: state.activeHud === "baseline" ? "none" : "baseline",
                  boxZoomActive: false,
                  manualRefActive: false,
                  integrateActive: false,
                });
              }}
            >
              <kbd>B</kbd> Baseline
            </button>
            <button type="button" className="pill-action" onClick={onSolventLockRef}>
              <kbd>L</kbd> Lock-Ref
            </button>
            <button
              type="button"
              className={`pill-action ${state.manualRefActive ? "is-active" : ""}`}
              onClick={() => {
                clearManualPeakIfActive();
                clearInsetArmedIfActive();
                onUpdateState({
                  manualRefActive: !state.manualRefActive,
                  boxZoomActive: false,
                  integrateActive: false,
                  activeHud: "none",
                });
              }}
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
              className={`pill-action ${effectiveManualPeakMode ? "is-active" : ""}`}
              aria-pressed={effectiveManualPeakMode}
              onClick={() => {
                clearInsetArmedIfActive();
                const next = !effectiveManualPeakMode;
                if (onToggleManualPeakMode) {
                  onToggleManualPeakMode(next);
                } else {
                  setLocalManualPeakMode(next);
                }
                if (next) {
                  onUpdateState({
                    boxZoomActive: false,
                    manualRefActive: false,
                    integrateActive: false,
                    activeHud: "none",
                  });
                }
              }}
              title="Manual Peak Picking (sticky — Shift+click or right-click deletes; Esc exits) (K)"
            >
              <kbd>K</kbd> Manual Peak
            </button>
            <button
              type="button"
              className={`pill-action ${state.integrateActive ? "is-active" : ""}`}
              onClick={() => {
                clearManualPeakIfActive();
                clearInsetArmedIfActive();
                onUpdateState({
                  integrateActive: !state.integrateActive,
                  boxZoomActive: false,
                  manualRefActive: false,
                  activeHud: "none",
                });
              }}
              title="Drag across signals to add integrals (sticky; Esc exits) (I)"
            >
              <kbd>I</kbd> Integrate
            </button>
            <button
              type="button"
              className="pill-action"
              onClick={() => {
                paneWindowsRef.current.clear();
                paneYScaleRef.current.clear();
                layer0DirtyRef.current = true;
                schedulerRef.current?.markDirty();
                onFullSpectrum();
              }}
            >
              <kbd>F</kbd> Full
            </button>
            {onPublicationRange && (
              <button
                type="button"
                className="pill-action"
                title="The range for a paper. Other bounds: Display, Range, or for this spectrum alone in the right panel, Figure Export. (⇧F)"
                onClick={() => {
                  paneWindowsRef.current.clear();
                  paneYScaleRef.current.clear();
                  onPublicationRange();
                }}
              >
                <kbd>⇧F</kbd> Paper
              </button>
            )}
            <button
              type="button"
              className={`pill-action ${state.boxZoomActive ? "is-active" : ""}`}
              onClick={() => {
                clearManualPeakIfActive();
                clearInsetArmedIfActive();
                onUpdateState({
                  boxZoomActive: !state.boxZoomActive,
                  manualRefActive: false,
                  integrateActive: false,
                  ...(state.boxZoomActive ? {} : { activeHud: "none" }),
                });
              }}
              title="Box Zoom (sticky — Esc exits; double-click shows the full spectrum) (Z)"
            >
              <kbd>Z</kbd> Box Zoom
            </button>
            <button
              type="button"
              className={`pill-action ${insetArmed ? "is-active" : ""}`}
              aria-pressed={insetArmed}
              onClick={() => {
                clearManualPeakIfActive();
                const next = !insetArmedRef.current;
                insetArmedRef.current = next;
                setInsetArmed(next);
                onUpdateState({
                  boxZoomActive: false,
                  manualRefActive: false,
                  integrateActive: false,
                  activeHud: "none",
                });
              }}
              title="Zoom inset: click, then drag across the signals to enlarge (or Alt+drag)"
            >
              Inset
            </button>
            <button
              type="button"
              className={`pill-action ${displayPrefs.describeSignals ? "is-active" : ""}`}
              aria-pressed={displayPrefs.describeSignals}
              onClick={toggleDescription}
              title="Show multiplicity, J and number of H on every signal (D)"
            >
              <kbd>D</kbd> Description
            </button>
            <button
              type="button"
              className={`pill-action ${displayPopoverOpen ? "is-active" : ""}`}
              aria-expanded={displayPopoverOpen}
              onClick={() => setDisplayPopoverOpen((open) => !open)}
              title="Display settings: integral bands & curves, trace color/width, fixed baseline, peak labels & decimals"
            >
              Display
            </button>
            {onPreviewExperimental && (
              <button
                type="button"
                className="pill-action"
                onClick={onPreviewExperimental}
                title="Preview & Copy Experimental Text (⇧E)"
              >
                <kbd>⇧E</kbd> Exp. Text
              </button>
            )}
          </div>
        </div>
      )}

      {!hasLoadedSpectrum && !dismissedImportCard && !assignMode && !chromatogramOverlay && (
        <div className="spectra-empty-card" role="region" aria-label="Import NMR data">
          <div className="spectra-empty-card-head">
            <strong>Import 1D or 2D NMR Spectra</strong>
            <button
              type="button"
              className="spectra-empty-close"
              aria-label="Close import prompt"
              title="Dismiss import card"
              onClick={() => setDismissedImportCard(true)}
            >
              ×
            </button>
          </div>
          <span>
            Auto-detects 1D &amp; 2D experiments from any Bruker folder, multi-experiment sample folder,
            ZIP archive, JCAMP-DX (.jdx/.dx/.jcamp), Varian (.fid), JEOL (.jdf), or CSV/TSV file.
          </span>
          <span className="spectra-empty-tip">
            Tip: Drop folders or ZIP archives anywhere on this window to scan and choose any combination of 1D &amp; 2D spectra.
          </span>
          <div className="spectra-empty-actions">
            <button type="button" className="primary-btn" onClick={onPickBrukerFolder}>
              Open NMR Folder…
            </button>
            <button type="button" className="secondary-btn" onClick={handlePickFiles}>
              Open NMR ZIP / File…
            </button>
            {onOpenMultiVendorFile && (
              <button type="button" className="secondary-btn" onClick={onOpenMultiVendorFile}>
                JCAMP / Varian / CSV…
              </button>
            )}
            {onLoadSampleStudy && (
              <button type="button" className="secondary-btn" onClick={onLoadSampleStudy}>
                Load Sample Study (Aspirin)
              </button>
            )}
          </div>
        </div>
      )}
    </div>
  );
};

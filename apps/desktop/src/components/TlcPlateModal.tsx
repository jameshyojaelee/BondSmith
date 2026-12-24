import React, { useCallback, useEffect, useId, useMemo, useRef, useState } from "react";
import { useModalFocusTrap } from "../hooks/useModalFocusTrap";

/**
 * Interactive TLC Plate Builder modal for synthetic & analytical chemists.
 *
 * Generates publication-ready standalone vector SVG plates (and interactive live previews)
 * with configurable lanes (2 to 8), eluent labels, authentic TLC stain presets, draggable
 * spots with Rf / diameter / shape / tailing / intensity / color / annotation controls,
 * and clean callbacks for canvas insertion or SVG export.
 */

export type TlcStainPresetId =
  | "uv254"
  | "kmno4"
  | "ninhydrin"
  | "pma"
  | "i2"
  | "cam"
  | "anisaldehyde";

export type TlcSpotShape = "round" | "oval" | "tailing" | "fronting";

export interface TlcStainPreset {
  readonly id: TlcStainPresetId;
  readonly label: string;
  readonly captionLabel: string;
  readonly plateFill: string;
  readonly plateBorder: string;
  readonly defaultSpotColor: string;
  readonly lineInk: string;
  readonly description: string;
}

export interface TlcLane {
  readonly id: string;
  readonly label: string;
}

export interface TlcSpot {
  readonly id: string;
  readonly laneIndex: number;
  /** Retention factor in [0.00, 1.00]. */
  readonly rf: number;
  /** Visual spot radius/diameter scale in SVG units (4..22). */
  readonly diameter: number;
  readonly shape: TlcSpotShape;
  /** Stretch / tailing factor in [0, 1]. */
  readonly tailing: number;
  /** Optical density / opacity in [0.15, 1.0]. */
  readonly intensity: number;
  /** Optional custom hex color override; omit or empty to inherit active stain color. */
  readonly color?: string;
  /** Optional short spot label (e.g. "SM", "1a", "prod"). */
  readonly label?: string;
}

export interface TlcPlateConfig {
  readonly lanes: readonly TlcLane[];
  readonly spots: readonly TlcSpot[];
  readonly eluent: string;
  readonly stain: TlcStainPresetId;
  readonly publicationMonochrome: boolean;
  readonly showRfCallouts: boolean;
  readonly showEluentCaption: boolean;
  readonly showStainBadge: boolean;
}

export interface TlcPlateResult {
  readonly config: TlcPlateConfig;
  readonly svg: string;
  readonly widthPx: number;
  readonly heightPx: number;
}

export interface TlcPlateModalProps {
  readonly open: boolean;
  readonly onClose: () => void;
  readonly initialConfig?: Partial<TlcPlateConfig>;
  readonly onInsertOntoCanvas?: (result: TlcPlateResult) => void | boolean | Promise<void | boolean>;
  readonly onExportSvg?: (result: TlcPlateResult) => void | boolean | Promise<void | boolean>;
  readonly title?: string;
}

export const TLC_STAIN_PRESETS: readonly TlcStainPreset[] = [
  {
    id: "uv254",
    label: "UV 254 nm",
    captionLabel: "UV (254 nm)",
    plateFill: "#dff2d4",
    plateBorder: "#7a9b6d",
    defaultSpotColor: "#1d271e",
    lineInk: "#283629",
    description: "Fluorescence quenching on F254 silica",
  },
  {
    id: "kmno4",
    label: "KMnO₄",
    captionLabel: "KMnO₄ stain",
    plateFill: "#f1d7e4",
    plateBorder: "#a87791",
    defaultSpotColor: "#d99b00",
    lineInk: "#542c41",
    description: "Alkenes, alkynes, alcohols & oxidizable groups",
  },
  {
    id: "ninhydrin",
    label: "Ninhydrin",
    captionLabel: "Ninhydrin",
    plateFill: "#faf3e6",
    plateBorder: "#b8a68a",
    defaultSpotColor: "#6d2879",
    lineInk: "#433425",
    description: "Primary/secondary amines & amino acids",
  },
  {
    id: "pma",
    label: "PMA",
    captionLabel: "PMA stain",
    plateFill: "#ebf2d6",
    plateBorder: "#8f9e69",
    defaultSpotColor: "#1b3d6f",
    lineInk: "#323c20",
    description: "Phosphomolybdic acid (general organic stain)",
  },
  {
    id: "i2",
    label: "I₂",
    captionLabel: "I₂ vapor",
    plateFill: "#f7eedb",
    plateBorder: "#b69f78",
    defaultSpotColor: "#8b4f18",
    lineInk: "#493822",
    description: "Reversible iodine chamber visualization",
  },
  {
    id: "cam",
    label: "CAM",
    captionLabel: "CAM (Hanessian)",
    plateFill: "#eef4f8",
    plateBorder: "#8ca4b5",
    defaultSpotColor: "#1c4d8f",
    lineInk: "#233748",
    description: "Ceric ammonium molybdate (general stain)",
  },
  {
    id: "anisaldehyde",
    label: "Anisaldehyde",
    captionLabel: "p-Anisaldehyde",
    plateFill: "#f6ece5",
    plateBorder: "#b39485",
    defaultSpotColor: "#7e2553",
    lineInk: "#422c24",
    description: "Nucleophiles, alcohols, aldehydes & terpenes",
  },
];

const ELUENT_PRESETS: readonly string[] = [
  "20% EtOAc / Hexanes",
  "30% EtOAc / Hexanes",
  "50% EtOAc / Hexanes",
  "5% MeOH / DCM",
  "10% MeOH / DCM",
];

const SPOT_COLOR_SWATCHES: readonly { readonly hex: string; readonly name: string }[] = [
  { hex: "", name: "Stain Default" },
  { hex: "#0072B2", name: "Okabe-Ito Navy" },
  { hex: "#009E73", name: "Okabe-Ito Teal" },
  { hex: "#D55E00", name: "Okabe-Ito Vermilion" },
  { hex: "#E69F00", name: "Okabe-Ito Orange" },
  { hex: "#CC79A7", name: "Okabe-Ito Purple" },
  { hex: "#111214", name: "Carbon Ink" },
];

const DEFAULT_LANE_NAMES: readonly string[] = ["SM", "Co", "Rxn", "Std", "F1", "F2", "F3", "F4"];

const MIN_LANES = 2;
const MAX_LANES = 8;

// ---------------------------------------------------------------------------------------------
// Geometry & Pure SVG Generator
// ---------------------------------------------------------------------------------------------

interface PlateGeometry {
  readonly width: number;
  readonly height: number;
  readonly plateX: number;
  readonly plateY: number;
  readonly plateW: number;
  readonly plateH: number;
  readonly solventFrontY: number;
  readonly baselineY: number;
  readonly travelH: number;
  readonly laneCentersX: readonly number[];
}

function clamp(v: number, lo: number, hi: number): number {
  return Number.isFinite(v) ? Math.max(lo, Math.min(hi, v)) : lo;
}

function round2(v: number): number {
  return Math.round(v * 100) / 100;
}

function escapeXml(text: string): string {
  return text
    .replace(/[\u0000-\u0008\u000B\u000C\u000E-\u001F]/g, "")
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;")
    .replace(/'/g, "&apos;");
}

function getStainPreset(id: TlcStainPresetId): TlcStainPreset {
  return TLC_STAIN_PRESETS.find((p) => p.id === id) ?? TLC_STAIN_PRESETS[0]!;
}

function formatCalloutText(spot: TlcSpot): string {
  return spot.label?.trim() ? `${spot.label.trim()} (${spot.rf.toFixed(2)})` : `Rf ${spot.rf.toFixed(2)}`;
}

function stableConfigPrefix(config: TlcPlateConfig): string {
  const sig = `${config.stain}|${config.eluent}|${config.lanes.map((l) => l.label).join(",")}|${config.spots
    .map((s) => `${s.laneIndex}:${s.rf}:${s.diameter}:${s.shape}:${s.color ?? ""}`)
    .join(";")}`;
  let h = 2166136261;
  for (let i = 0; i < sig.length; i++) {
    h ^= sig.charCodeAt(i);
    h = Math.imul(h, 16777619);
  }
  return `tlc-${(h >>> 0).toString(36)}`;
}

function computePlateGeometry(config: TlcPlateConfig): PlateGeometry {
  const laneCount = clamp(config.lanes.length, MIN_LANES, MAX_LANES);
  const marginLeft = 26;
  let maxCalloutChars = 7;
  if (config.showRfCallouts) {
    for (const spot of config.spots) {
      maxCalloutChars = Math.max(maxCalloutChars, formatCalloutText(spot).length);
    }
  }
  const marginRight = config.showRfCallouts ? Math.max(82, Math.ceil(maxCalloutChars * 5.8) + 20) : 26;
  const marginTop = 22;
  const captionLines =
    (config.showEluentCaption && config.eluent.trim() ? 1 : 0) +
    (config.showStainBadge ? 1 : 0);
  const marginBottom = 34 + captionLines * 15;

  const lanePitch = laneCount <= 4 ? 42 : laneCount <= 6 ? 36 : 31;
  const plateW = Math.max(136, laneCount * lanePitch + 28);
  const plateH = 224;
  const plateX = marginLeft;
  const plateY = marginTop;
  const solventFrontY = plateY + 24;
  const baselineY = plateY + plateH - 32;
  const travelH = baselineY - solventFrontY;

  const innerPadX = 20;
  const usableW = plateW - innerPadX * 2;
  const laneCentersX: number[] = [];
  for (let i = 0; i < laneCount; i++) {
    const cx =
      laneCount === 1
        ? plateX + plateW / 2
        : plateX + innerPadX + (usableW * (i + 0.5)) / laneCount;
    laneCentersX.push(round2(cx));
  }

  return {
    width: Math.round(plateX + plateW + marginRight),
    height: Math.round(plateY + plateH + marginBottom),
    plateX,
    plateY,
    plateW,
    plateH,
    solventFrontY,
    baselineY,
    travelH,
    laneCentersX,
  };
}

function rfToY(rf: number, g: PlateGeometry): number {
  return g.baselineY - clamp(rf, 0, 1) * g.travelH;
}

function yToRf(y: number, g: PlateGeometry): number {
  return round2(clamp((g.baselineY - y) / g.travelH, 0, 1));
}

interface SpotShapeGeom {
  readonly cx: number;
  readonly cy: number;
  readonly rx: number;
  readonly ry: number;
  readonly tailPath?: string;
}

function computeSpotGeometry(spot: TlcSpot, g: PlateGeometry): SpotShapeGeom {
  const laneIdx = clamp(spot.laneIndex, 0, Math.max(0, g.laneCentersX.length - 1));
  const cx = g.laneCentersX[laneIdx] ?? g.plateX + g.plateW / 2;
  const cy = rfToY(spot.rf, g);
  const r = clamp(spot.diameter, 4, 22) * 0.55;
  const t = clamp(spot.tailing, 0, 1);

  if (spot.shape === "oval") {
    return {
      cx,
      cy,
      rx: round2(r * (1.28 + t * 0.55)),
      ry: round2(r * Math.max(0.58, 0.84 - t * 0.16)),
    };
  }

  if (spot.shape === "tailing" || spot.shape === "fronting") {
    const rx = round2(r * 0.96);
    const ry = round2(r * 0.9);
    const dir = spot.shape === "tailing" ? 1 : -1;
    const rawStretch = r * (1.35 + t * 3.1);
    const maxLen =
      dir > 0 ? Math.max(ry, g.baselineY - cy) : Math.max(ry, cy - g.solventFrontY);
    const stretch = Math.min(rawStretch, maxLen);
    const tipY = round2(cy + dir * stretch);
    const shoulderY = round2(cy + dir * ry * 0.55);
    const waistX = round2(rx * 0.42);
    const waistY = round2(cy + dir * stretch * 0.58);
    // Smooth teardrop contour: rounded head + tapered diffusion tail
    const tailPath = [
      `M ${round2(cx - rx)} ${round2(cy)}`,
      `C ${round2(cx - rx)} ${round2(cy - dir * ry * 1.15)}, ${round2(cx + rx)} ${round2(cy - dir * ry * 1.15)}, ${round2(cx + rx)} ${round2(cy)}`,
      `C ${round2(cx + rx)} ${shoulderY}, ${round2(cx + waistX)} ${waistY}, ${round2(cx)} ${tipY}`,
      `C ${round2(cx - waistX)} ${waistY}, ${round2(cx - rx)} ${shoulderY}, ${round2(cx - rx)} ${round2(cy)}`,
      "Z",
    ].join(" ");
    return { cx, cy, rx, ry, tailPath };
  }

  // Round (slight natural vertical broadening if tailing > 0)
  return {
    cx,
    cy,
    rx: round2(r),
    ry: round2(r * (1 + t * 0.35)),
  };
}

interface ResolvedCallout {
  readonly spotId: string;
  readonly spotX: number;
  readonly spotY: number;
  readonly labelY: number;
  readonly text: string;
}

function layoutRfCallouts(spots: readonly TlcSpot[], g: PlateGeometry): readonly ResolvedCallout[] {
  if (spots.length === 0) return [];
  const raw = spots
    .map((spot) => {
      const sg = computeSpotGeometry(spot, g);
      const text = formatCalloutText(spot);
      return {
        spotId: spot.id,
        spotX: sg.cx + sg.rx + 2,
        spotY: sg.cy,
        labelY: sg.cy,
        text,
      };
    })
    .sort((a, b) => a.spotY - b.spotY);

  const minGap = 12;
  const topBound = g.solventFrontY;
  const bottomBound = g.baselineY;
  const placed = raw.map((item) => ({ ...item }));

  // Forward pass: push overlapping labels down
  for (let i = 1; i < placed.length; i++) {
    const prev = placed[i - 1]!;
    const cur = placed[i]!;
    if (cur.labelY - prev.labelY < minGap) {
      cur.labelY = prev.labelY + minGap;
    }
  }
  // Clamp bottom and backward pass
  const last = placed[placed.length - 1];
  if (last && last.labelY > bottomBound) {
    last.labelY = bottomBound;
    for (let i = placed.length - 2; i >= 0; i--) {
      const next = placed[i + 1]!;
      const cur = placed[i]!;
      if (next.labelY - cur.labelY < minGap) {
        cur.labelY = Math.max(topBound, next.labelY - minGap);
      }
    }
  }
  return placed;
}

/** Generates a clean, self-contained vector SVG for the given TLC plate configuration. */
export function buildTlcPlateSvg(config: TlcPlateConfig): TlcPlateResult {
  const g = computePlateGeometry(config);
  const preset = getStainPreset(config.stain);
  const mono = config.publicationMonochrome;
  const plateFill = mono ? "#ffffff" : preset.plateFill;
  const plateBorder = mono ? "#111214" : preset.plateBorder;
  const lineInk = mono ? "#111214" : preset.lineInk;
  const captionInk = "#111214";
  const mutedInk = "#595c64";

  const idPrefix = stableConfigPrefix(config);
  const defs: string[] = [];
  const spotEls: string[] = [];

  config.spots.forEach((spot, idx) => {
    const sg = computeSpotGeometry(spot, g);
    const fillHex = mono ? "#111214" : spot.color?.trim() || preset.defaultSpotColor;
    const opacity = clamp(spot.intensity, 0.15, 1);
    const gradId = `${idPrefix}-spot-${idx}`;
    const fy =
      spot.shape === "tailing" ? "30%" : spot.shape === "fronting" ? "70%" : "50%";

    defs.push(
      `<radialGradient id="${gradId}" cx="50%" cy="${fy}" r="55%">` +
        `<stop offset="0%" stop-color="${escapeXml(fillHex)}" stop-opacity="${round2(opacity)}" />` +
        `<stop offset="58%" stop-color="${escapeXml(fillHex)}" stop-opacity="${round2(opacity * 0.72)}" />` +
        `<stop offset="100%" stop-color="${escapeXml(fillHex)}" stop-opacity="0" />` +
      `</radialGradient>`,
    );

    const strokeAttr = mono
      ? ` stroke="#111214" stroke-opacity="${round2(Math.min(0.85, opacity * 0.75))}" stroke-width="0.75"`
      : "";

    if (sg.tailPath) {
      spotEls.push(`<path d="${sg.tailPath}" fill="url(#${gradId})"${strokeAttr} />`);
    } else {
      spotEls.push(
        `<ellipse cx="${round2(sg.cx)}" cy="${round2(sg.cy)}" rx="${sg.rx}" ry="${sg.ry}" fill="url(#${gradId})"${strokeAttr} />`,
      );
    }
  });

  const laneTickEls: string[] = [];
  config.lanes.forEach((lane, i) => {
    const cx = g.laneCentersX[i];
    if (cx === undefined) return;
    laneTickEls.push(
      `<line x1="${cx}" y1="${g.baselineY - 3.5}" x2="${cx}" y2="${g.baselineY + 3.5}" stroke="${lineInk}" stroke-width="1" />`,
      `<text x="${cx}" y="${g.baselineY + 16}" text-anchor="middle" font-family="Arimo, sans-serif" font-size="10.5" font-weight="600" fill="${lineInk}">${escapeXml(lane.label || `L${i + 1}`)}</text>`,
    );
  });

  const calloutEls: string[] = [];
  if (config.showRfCallouts) {
    const callouts = layoutRfCallouts(config.spots, g);
    const labelX = g.plateX + g.plateW + 10;
    const elbowX = g.plateX + g.plateW + 4;
    for (const c of callouts) {
      calloutEls.push(
        `<polyline points="${round2(c.spotX)},${round2(c.spotY)} ${elbowX},${round2(c.spotY)} ${labelX - 2},${round2(c.labelY)}" fill="none" stroke="${mutedInk}" stroke-width="0.75" stroke-dasharray="2 2" opacity="0.75" />`,
        `<text x="${labelX}" y="${round2(c.labelY + 3)}" font-family="JetBrains Mono, monospace" font-size="9" font-weight="500" fill="${captionInk}">${escapeXml(c.text)}</text>`,
      );
    }
  }

  const captionEls: string[] = [];
  let captionY = g.plateY + g.plateH + 17;
  const plateCenterX = round2(g.plateX + g.plateW / 2);
  if (config.showEluentCaption && config.eluent.trim()) {
    captionEls.push(
      `<text x="${plateCenterX}" y="${captionY}" text-anchor="middle" font-family="Arimo, sans-serif" font-size="10.5" font-weight="600" fill="${captionInk}">${escapeXml(config.eluent.trim())}</text>`,
    );
    captionY += 14;
  }
  if (config.showStainBadge) {
    const stainNote = mono ? `${preset.captionLabel} (B&W)` : preset.captionLabel;
    captionEls.push(
      `<text x="${plateCenterX}" y="${captionY}" text-anchor="middle" font-family="Arimo, sans-serif" font-size="9.5" fill="${mutedInk}">${escapeXml(stainNote)}</text>`,
    );
  }

  const clipId = `${idPrefix}-clip`;
  const svg = [
    `<svg xmlns="http://www.w3.org/2000/svg" width="${g.width}" height="${g.height}" viewBox="0 0 ${g.width} ${g.height}" role="img" aria-label="TLC plate diagram">`,
    `  <defs>`,
    `    <clipPath id="${clipId}"><rect x="${g.plateX}" y="${g.plateY}" width="${g.plateW}" height="${g.plateH}" rx="4" /></clipPath>`,
    ...defs.map((d) => `    ${d}`),
    `  </defs>`,
    `  <rect x="0" y="0" width="${g.width}" height="${g.height}" fill="#ffffff" rx="6" />`,
    `  <rect x="${g.plateX}" y="${g.plateY}" width="${g.plateW}" height="${g.plateH}" rx="4" fill="${plateFill}" stroke="${plateBorder}" stroke-width="1.25" />`,
    `  <line x1="${g.plateX + 6}" y1="${g.solventFrontY}" x2="${g.plateX + g.plateW - 6}" y2="${g.solventFrontY}" stroke="${lineInk}" stroke-width="0.9" stroke-dasharray="4 3" opacity="0.7" />`,
    `  <text x="${g.plateX - 4}" y="${g.solventFrontY + 3}" text-anchor="end" font-family="JetBrains Mono, monospace" font-size="8" fill="${mutedInk}">SF</text>`,
    `  <line x1="${g.plateX + 6}" y1="${g.baselineY}" x2="${g.plateX + g.plateW - 6}" y2="${g.baselineY}" stroke="${lineInk}" stroke-width="1" opacity="0.85" />`,
    `  <text x="${g.plateX - 4}" y="${g.baselineY + 3}" text-anchor="end" font-family="JetBrains Mono, monospace" font-size="8" fill="${mutedInk}">0</text>`,
    `  <g clip-path="url(#${clipId})">`,
    ...spotEls.map((el) => `    ${el}`),
    `  </g>`,
    ...laneTickEls.map((el) => `  ${el}`),
    ...calloutEls.map((el) => `  ${el}`),
    ...captionEls.map((el) => `  ${el}`),
    `</svg>`,
  ].join("\n");

  return {
    config,
    svg,
    widthPx: g.width,
    heightPx: g.height,
  };
}

// ---------------------------------------------------------------------------------------------
// Default config & presets
// ---------------------------------------------------------------------------------------------

function makeId(prefix: string): string {
  return `${prefix}-${Math.random().toString(36).slice(2, 8)}`;
}

function buildDefaultConfig(overrides?: Partial<TlcPlateConfig>): TlcPlateConfig {
  const lanes: readonly TlcLane[] =
    overrides?.lanes && overrides.lanes.length >= MIN_LANES
      ? overrides.lanes.slice(0, MAX_LANES)
      : [
          { id: "lane-0", label: "SM" },
          { id: "lane-1", label: "Co" },
          { id: "lane-2", label: "Rxn" },
        ];

  const spots: readonly TlcSpot[] =
    overrides?.spots ??
    [
      {
        id: "spot-sm-1",
        laneIndex: 0,
        rf: 0.62,
        diameter: 11,
        shape: "round",
        tailing: 0.1,
        intensity: 0.85,
        label: "SM",
      },
      {
        id: "spot-co-1",
        laneIndex: 1,
        rf: 0.62,
        diameter: 10,
        shape: "round",
        tailing: 0.1,
        intensity: 0.55,
      },
      {
        id: "spot-co-2",
        laneIndex: 1,
        rf: 0.34,
        diameter: 11,
        shape: "oval",
        tailing: 0.25,
        intensity: 0.8,
      },
      {
        id: "spot-rxn-1",
        laneIndex: 2,
        rf: 0.34,
        diameter: 12,
        shape: "oval",
        tailing: 0.25,
        intensity: 0.9,
        label: "Prod",
      },
    ];

  return {
    lanes,
    spots,
    eluent: overrides?.eluent ?? "30% EtOAc / Hexanes",
    stain: overrides?.stain ?? "uv254",
    publicationMonochrome: overrides?.publicationMonochrome ?? false,
    showRfCallouts: overrides?.showRfCallouts ?? true,
    showEluentCaption: overrides?.showEluentCaption ?? true,
    showStainBadge: overrides?.showStainBadge ?? true,
  };
}

// ---------------------------------------------------------------------------------------------
// Scoped Styles (using tokens.css variables only)
// ---------------------------------------------------------------------------------------------

const SCOPED_STYLES = `
.bs-tlc-backdrop {
  z-index: 54;
  padding-top: 38px;
}

.bs-tlc-dialog {
  width: 820px;
  max-width: 96vw;
  max-height: 91vh;
  padding: 0;
  gap: 0;
  overflow: hidden;
  display: flex;
  flex-direction: column;
  background: var(--bg-elevated);
  border: 1px solid var(--border-strong);
  border-radius: 12px;
  box-shadow: 0 24px 56px rgba(var(--shadow-rgb), 0.24);
  color: var(--ink-primary);
}

.bs-tlc-head {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 12px;
  padding: 13px 18px 11px;
  background: var(--bg-chrome);
  border-bottom: 1px solid var(--border-subtle);
}

.bs-tlc-head-left {
  display: flex;
  flex-direction: column;
  gap: 2px;
  min-width: 0;
}

.bs-tlc-title-row {
  display: flex;
  align-items: center;
  gap: 8px;
}

.bs-tlc-title-row h2 {
  margin: 0;
  font-size: 14px;
  font-weight: 650;
  letter-spacing: -0.01em;
  color: var(--ink-primary);
}

.bs-tlc-badge {
  font-family: var(--font-mono);
  font-size: 10px;
  font-weight: 600;
  padding: 1px 7px;
  border-radius: 999px;
  background: var(--accent-tint);
  color: var(--accent-ink);
  border: 1px solid rgba(var(--accent-rgb), 0.28);
}

.bs-tlc-sub {
  margin: 0;
  font-size: 11px;
  color: var(--ink-muted);
}

.bs-tlc-close {
  width: 26px;
  height: 26px;
  border-radius: 6px;
  border: 1px solid transparent;
  background: transparent;
  color: var(--ink-secondary);
  font-size: 16px;
  line-height: 1;
  cursor: pointer;
  display: inline-flex;
  align-items: center;
  justify-content: center;
}

.bs-tlc-close:hover {
  background: var(--bg-hover);
  border-color: var(--border-subtle);
  color: var(--ink-primary);
}

.bs-tlc-body {
  display: grid;
  grid-template-columns: minmax(280px, 1fr) minmax(320px, 1.15fr);
  min-height: 0;
  flex: 1;
  overflow: hidden;
}

@media (max-width: 720px) {
  .bs-tlc-body {
    grid-template-columns: 1fr;
    overflow-y: auto;
  }
}

.bs-tlc-preview-pane {
  display: flex;
  flex-direction: column;
  gap: 10px;
  padding: 15px 16px;
  background: var(--bg-panel);
  border-right: 1px solid var(--border-subtle);
  overflow-y: auto;
}

.bs-tlc-stage {
  display: flex;
  align-items: center;
  justify-content: center;
  padding: 12px;
  border-radius: 10px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-canvas);
  min-height: 300px;
  position: relative;
}

.bs-tlc-svg {
  max-width: 100%;
  height: auto;
  display: block;
  touch-action: none;
  user-select: none;
}

.bs-tlc-stage-meta {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 8px;
  font-size: 11px;
  color: var(--ink-muted);
}

.bs-tlc-quick-row {
  display: flex;
  flex-wrap: wrap;
  gap: 5px;
}

.bs-tlc-chip {
  padding: 4px 8px;
  border-radius: 6px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  color: var(--ink-secondary);
  font-size: 11px;
  font-weight: 550;
  cursor: pointer;
  transition: border-color 100ms ease, background 100ms ease, color 100ms ease;
}

.bs-tlc-chip:hover {
  border-color: var(--border-strong);
  background: var(--bg-hover);
  color: var(--ink-primary);
}

.bs-tlc-chip.is-active {
  border-color: var(--accent);
  background: var(--bg-active);
  color: var(--accent-ink);
}

.bs-tlc-controls-pane {
  display: flex;
  flex-direction: column;
  gap: 13px;
  padding: 15px 18px;
  overflow-y: auto;
}

.bs-tlc-section {
  display: flex;
  flex-direction: column;
  gap: 8px;
}

.bs-tlc-section + .bs-tlc-section {
  padding-top: 12px;
  border-top: 1px solid var(--border-subtle);
}

.bs-tlc-section-head {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 8px;
}

.bs-tlc-section-title {
  font-size: 10.5px;
  font-weight: 650;
  letter-spacing: 0.06em;
  text-transform: uppercase;
  color: var(--ink-secondary);
}

.bs-tlc-lane-counts {
  display: inline-flex;
  gap: 3px;
  background: var(--bg-segmented);
  padding: 2px;
  border-radius: 7px;
  border: 1px solid var(--border-subtle);
}

.bs-tlc-count-btn {
  min-width: 24px;
  height: 22px;
  padding: 0 5px;
  border-radius: 5px;
  border: none;
  background: transparent;
  color: var(--ink-secondary);
  font-family: var(--font-mono);
  font-size: 11px;
  font-weight: 600;
  cursor: pointer;
}

.bs-tlc-count-btn.is-active {
  background: var(--bg-elevated);
  color: var(--accent-ink);
  box-shadow: 0 1px 2px rgba(var(--shadow-rgb), 0.12);
}

.bs-tlc-lane-grid {
  display: grid;
  grid-template-columns: repeat(4, minmax(0, 1fr));
  gap: 6px;
}

.bs-tlc-lane-input-wrap {
  display: flex;
  align-items: center;
  gap: 4px;
  padding: 3px 6px;
  border-radius: 6px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
}

.bs-tlc-lane-num {
  font-family: var(--font-mono);
  font-size: 10px;
  color: var(--ink-muted);
}

.bs-tlc-lane-input {
  width: 100%;
  min-width: 0;
  border: none;
  background: transparent;
  color: var(--ink-primary);
  font-size: 11.5px;
  font-weight: 600;
  outline: none;
  user-select: text;
}

.bs-tlc-input {
  width: 100%;
  padding: 6px 9px;
  border-radius: 7px;
  border: 1px solid var(--border-strong);
  background: var(--bg-panel);
  color: var(--ink-primary);
  font-size: 12px;
  outline: none;
  user-select: text;
}

.bs-tlc-input:focus {
  border-color: var(--accent);
  box-shadow: 0 0 0 2px var(--accent-tint);
}

.bs-tlc-stain-grid {
  display: flex;
  flex-wrap: wrap;
  gap: 5px;
}

.bs-tlc-stain-pill {
  display: inline-flex;
  align-items: center;
  gap: 5px;
  padding: 4px 8px;
  border-radius: 7px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
  color: var(--ink-primary);
  font-size: 11px;
  font-weight: 550;
  cursor: pointer;
}

.bs-tlc-stain-pill:hover {
  border-color: var(--border-strong);
  background: var(--bg-hover);
}

.bs-tlc-stain-pill.is-active {
  border-color: var(--accent);
  background: var(--bg-elevated);
  box-shadow: 0 0 0 1px var(--accent);
}

.bs-tlc-stain-swatch {
  width: 10px;
  height: 10px;
  border-radius: 999px;
  border: 1px solid rgba(var(--shadow-rgb), 0.25);
  flex-shrink: 0;
}

.bs-tlc-check-row {
  display: flex;
  flex-wrap: wrap;
  gap: 12px;
  font-size: 11.5px;
  color: var(--ink-secondary);
}

.bs-tlc-check-row label {
  display: inline-flex;
  align-items: center;
  gap: 5px;
  cursor: pointer;
}

.bs-tlc-check-row input[type="checkbox"] {
  accent-color: var(--accent);
}

.bs-tlc-spot-tabs {
  display: flex;
  flex-wrap: wrap;
  gap: 4px;
}

.bs-tlc-spot-card {
  display: flex;
  flex-direction: column;
  gap: 9px;
  padding: 10px 11px;
  border-radius: 8px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
}

.bs-tlc-field-grid {
  display: grid;
  grid-template-columns: repeat(2, minmax(0, 1fr));
  gap: 8px 10px;
}

.bs-tlc-field {
  display: flex;
  flex-direction: column;
  gap: 4px;
}

.bs-tlc-field.is-full {
  grid-column: 1 / -1;
}

.bs-tlc-field-label {
  display: flex;
  align-items: center;
  justify-content: space-between;
  font-size: 11px;
  font-weight: 600;
  color: var(--ink-secondary);
}

.bs-tlc-slider-row {
  display: flex;
  align-items: center;
  gap: 8px;
}

.bs-tlc-slider-row input[type="range"] {
  flex: 1;
  accent-color: var(--accent);
  cursor: pointer;
}

.bs-tlc-num-input {
  width: 58px;
  padding: 4px 6px;
  border-radius: 6px;
  border: 1px solid var(--border-strong);
  background: var(--bg-elevated);
  color: var(--ink-primary);
  font-family: var(--font-mono);
  font-size: 11px;
  text-align: right;
  user-select: text;
}

.bs-tlc-select {
  width: 100%;
  padding: 5px 7px;
  border-radius: 6px;
  border: 1px solid var(--border-strong);
  background: var(--bg-elevated);
  color: var(--ink-primary);
  font-size: 11.5px;
}

.bs-tlc-swatch-row {
  display: flex;
  align-items: center;
  flex-wrap: wrap;
  gap: 5px;
}

.bs-tlc-swatch-btn {
  width: 18px;
  height: 18px;
  border-radius: 999px;
  border: 1px solid var(--border-strong);
  padding: 0;
  cursor: pointer;
}

.bs-tlc-swatch-btn.is-default {
  background: linear-gradient(135deg, var(--ink-primary) 0 50%, var(--bg-elevated) 50% 100%);
}

.bs-tlc-swatch-btn.is-active {
  box-shadow: 0 0 0 2px var(--bg-panel), 0 0 0 3.5px var(--accent);
}

.bs-tlc-spot-actions {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 6px;
  padding-top: 4px;
  border-top: 1px solid var(--border-subtle);
}

.bs-tlc-danger-btn {
  padding: 4px 9px;
  border-radius: 6px;
  border: 1px solid rgba(var(--accent-rgb), 0.35);
  background: transparent;
  color: var(--danger);
  font-size: 11px;
  font-weight: 600;
  cursor: pointer;
}

.bs-tlc-danger-btn:hover {
  background: var(--accent-tint);
}

.bs-tlc-footer {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 10px;
  padding: 11px 18px;
  background: var(--bg-chrome);
  border-top: 1px solid var(--border-subtle);
}

.bs-tlc-footer-status {
  font-size: 11px;
  color: var(--ink-muted);
  display: flex;
  align-items: center;
  gap: 8px;
}

.bs-tlc-toast {
  color: var(--ok);
  font-weight: 600;
}

.bs-tlc-footer-actions {
  display: inline-flex;
  align-items: center;
  gap: 8px;
}
`;

// ---------------------------------------------------------------------------------------------
// Modal Component
// ---------------------------------------------------------------------------------------------

export const TlcPlateModal: React.FC<TlcPlateModalProps> = ({
  open,
  onClose,
  initialConfig,
  onInsertOntoCanvas,
  onExportSvg,
  title = "TLC Plate Builder",
}) => {
  const titleId = useId();
  const previewSvgPrefix = useId().replace(/[^a-zA-Z0-9_-]/g, "");
  const [config, setConfig] = useState<TlcPlateConfig>(() => buildDefaultConfig(initialConfig));
  const [selectedSpotId, setSelectedSpotId] = useState<string | null>(() => {
    const initial = buildDefaultConfig(initialConfig);
    return initial.spots[0]?.id ?? null;
  });
  const [hoverInfo, setHoverInfo] = useState<{
    readonly laneIndex: number;
    readonly rf: number;
    readonly y: number;
  } | null>(null);
  const [busyAction, setBusyAction] = useState<"insert" | "export" | null>(null);
  const [statusMessage, setStatusMessage] = useState<string | null>(null);

  const svgRef = useRef<SVGSVGElement | null>(null);
  const dragRef = useRef<{
    readonly pointerId: number;
    readonly spotId: string;
    moved: boolean;
  } | null>(null);
  const prevOpenRef = useRef(false);
  const dialogRef = useRef<HTMLDivElement | null>(null);
  useModalFocusTrap(open, dialogRef);

  // Sync initialConfig when modal transitions from closed to open.
  useEffect(() => {
    if (open && !prevOpenRef.current) {
      const next = buildDefaultConfig(initialConfig);
      setConfig(next);
      setSelectedSpotId(next.spots[0]?.id ?? null);
      setStatusMessage(null);
      setBusyAction(null);
    }
    prevOpenRef.current = open;
  }, [open, initialConfig]);

  // Escape to close (capture phase so dialog/input stopPropagation cannot swallow Escape;
  // stops propagation so underlying workbench Escape listeners never fire).
  useEffect(() => {
    if (!open) return;
    const onKeyDown = (e: KeyboardEvent): void => {
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopPropagation();
        if (busyAction === null) onClose();
      }
    };
    window.addEventListener("keydown", onKeyDown, true);
    return () => window.removeEventListener("keydown", onKeyDown, true);
  }, [open, busyAction, onClose]);

  const geometry = useMemo(() => computePlateGeometry(config), [config]);
  const preset = useMemo(() => getStainPreset(config.stain), [config.stain]);
  const plateResult = useMemo(() => buildTlcPlateSvg(config), [config]);
  const callouts = useMemo(
    () => (config.showRfCallouts ? layoutRfCallouts(config.spots, geometry) : []),
    [config.showRfCallouts, config.spots, geometry],
  );

  const selectedSpot = useMemo(
    () => config.spots.find((s) => s.id === selectedSpotId) ?? null,
    [config.spots, selectedSpotId],
  );

  const updateSpot = useCallback((spotId: string, patch: Partial<TlcSpot>) => {
    setConfig((prev) => ({
      ...prev,
      spots: prev.spots.map((s) => (s.id === spotId ? { ...s, ...patch } : s)),
    }));
  }, []);

  const addSpot = useCallback(
    (laneIndex: number, rf: number) => {
      const id = makeId("spot");
      const newSpot: TlcSpot = {
        id,
        laneIndex: clamp(laneIndex, 0, config.lanes.length - 1),
        rf: round2(clamp(rf, 0, 1)),
        diameter: 11,
        shape: "round",
        tailing: 0.15,
        intensity: 0.85,
      };
      setConfig((prev) => ({ ...prev, spots: [...prev.spots, newSpot] }));
      setSelectedSpotId(id);
    },
    [config.lanes.length],
  );

  const duplicateSelectedSpot = useCallback(() => {
    if (!selectedSpot) return;
    const id = makeId("spot");
    const nextLane = (selectedSpot.laneIndex + 1) % config.lanes.length;
    const copy: TlcSpot = {
      ...selectedSpot,
      id,
      laneIndex: nextLane,
      label: selectedSpot.label ? `${selectedSpot.label}'` : undefined,
    };
    setConfig((prev) => ({ ...prev, spots: [...prev.spots, copy] }));
    setSelectedSpotId(id);
  }, [config.lanes.length, selectedSpot]);

  // Keep selectedSpotId valid after deletions or lane shrinking (pure, StrictMode-safe).
  useEffect(() => {
    if (selectedSpotId !== null && !config.spots.some((s) => s.id === selectedSpotId)) {
      setSelectedSpotId(config.spots[0]?.id ?? null);
    }
  }, [config.spots, selectedSpotId]);

  const deleteSpot = useCallback((spotId: string) => {
    setConfig((prev) => ({
      ...prev,
      spots: prev.spots.filter((s) => s.id !== spotId),
    }));
  }, []);

  const setLaneCount = useCallback((nextCount: number) => {
    const count = clamp(nextCount, MIN_LANES, MAX_LANES);
    setConfig((prev) => {
      const nextLanes: TlcLane[] = [];
      for (let i = 0; i < count; i++) {
        const existing = prev.lanes[i];
        nextLanes.push(
          existing ?? { id: `lane-${i}`, label: DEFAULT_LANE_NAMES[i] ?? `L${i + 1}` },
        );
      }
      const nextSpots = prev.spots.filter((s) => s.laneIndex < count);
      return { ...prev, lanes: nextLanes, spots: nextSpots };
    });
  }, []);

  const setLaneLabel = useCallback((index: number, label: string) => {
    setConfig((prev) => ({
      ...prev,
      lanes: prev.lanes.map((lane, i) => (i === index ? { ...lane, label } : lane)),
    }));
  }, []);

  const applyStarterPreset = useCallback((kind: "rxn" | "fractions" | "clear") => {
    if (kind === "clear") {
      setConfig((prev) => ({ ...prev, spots: [] }));
      setSelectedSpotId(null);
      return;
    }
    if (kind === "rxn") {
      const fresh = buildDefaultConfig();
      setConfig((prev) => ({ ...prev, lanes: fresh.lanes, spots: fresh.spots }));
      setSelectedSpotId(fresh.spots[0]?.id ?? null);
      return;
    }
    const lanes: TlcLane[] = [
      { id: "lane-0", label: "Crude" },
      { id: "lane-1", label: "F1" },
      { id: "lane-2", label: "F2" },
      { id: "lane-3", label: "F3" },
      { id: "lane-4", label: "F4" },
    ];
    const spots: TlcSpot[] = [
      { id: makeId("spot"), laneIndex: 0, rf: 0.76, diameter: 10, shape: "round", tailing: 0.1, intensity: 0.65 },
      { id: makeId("spot"), laneIndex: 0, rf: 0.45, diameter: 12, shape: "oval", tailing: 0.25, intensity: 0.9, label: "Target" },
      { id: makeId("spot"), laneIndex: 0, rf: 0.14, diameter: 10, shape: "tailing", tailing: 0.55, intensity: 0.55 },
      { id: makeId("spot"), laneIndex: 1, rf: 0.76, diameter: 10, shape: "round", tailing: 0.1, intensity: 0.75 },
      { id: makeId("spot"), laneIndex: 2, rf: 0.45, diameter: 11, shape: "oval", tailing: 0.2, intensity: 0.85 },
      { id: makeId("spot"), laneIndex: 3, rf: 0.45, diameter: 12, shape: "oval", tailing: 0.25, intensity: 0.9 },
      { id: makeId("spot"), laneIndex: 4, rf: 0.14, diameter: 10, shape: "tailing", tailing: 0.5, intensity: 0.7 },
    ];
    setConfig((prev) => ({ ...prev, lanes, spots }));
    setSelectedSpotId(spots[1]?.id ?? null);
  }, []);

  // Convert client coordinates into SVG user-space coordinates
  const clientToSvgPoint = useCallback(
    (clientX: number, clientY: number): { x: number; y: number } | null => {
      const svg = svgRef.current;
      if (!svg) return null;
      const rect = svg.getBoundingClientRect();
      if (rect.width <= 0 || rect.height <= 0) return null;
      return {
        x: ((clientX - rect.left) / rect.width) * geometry.width,
        y: ((clientY - rect.top) / rect.height) * geometry.height,
      };
    },
    [geometry.height, geometry.width],
  );

  const nearestLaneIndex = useCallback(
    (svgX: number): number => {
      let bestIdx = 0;
      let bestDist = Infinity;
      geometry.laneCentersX.forEach((cx, idx) => {
        const d = Math.abs(cx - svgX);
        if (d < bestDist) {
          bestDist = d;
          bestIdx = idx;
        }
      });
      return bestIdx;
    },
    [geometry.laneCentersX],
  );

  const handleSvgPointerMove = useCallback(
    (e: React.PointerEvent<SVGSVGElement>) => {
      const pt = clientToSvgPoint(e.clientX, e.clientY);
      if (!pt) return;
      const inPlate =
        pt.x >= geometry.plateX &&
        pt.x <= geometry.plateX + geometry.plateW &&
        pt.y >= geometry.solventFrontY - 8 &&
        pt.y <= geometry.baselineY + 8;

      if (inPlate) {
        const laneIndex = nearestLaneIndex(pt.x);
        const rf = yToRf(pt.y, geometry);
        setHoverInfo({ laneIndex, rf, y: rfToY(rf, geometry) });
      } else {
        setHoverInfo(null);
      }

      const activeDrag = dragRef.current;
      if (activeDrag && activeDrag.pointerId === e.pointerId) {
        activeDrag.moved = true;
        const laneIndex = nearestLaneIndex(pt.x);
        const rf = yToRf(pt.y, geometry);
        updateSpot(activeDrag.spotId, { laneIndex, rf });
      }
    },
    [clientToSvgPoint, geometry, nearestLaneIndex, updateSpot],
  );

  const handleSvgPointerUp = useCallback((e: React.PointerEvent<SVGSVGElement>) => {
    const activeDrag = dragRef.current;
    if (activeDrag && activeDrag.pointerId === e.pointerId) {
      if (e.currentTarget.hasPointerCapture(e.pointerId)) {
        e.currentTarget.releasePointerCapture(e.pointerId);
      }
      dragRef.current = null;
    }
  }, []);

  const handlePlateBackgroundClick = useCallback(
    (e: React.MouseEvent<SVGRectElement>) => {
      if (dragRef.current?.moved) return;
      const pt = clientToSvgPoint(e.clientX, e.clientY);
      if (!pt) return;
      if (pt.y < geometry.solventFrontY - 4 || pt.y > geometry.baselineY + 4) return;
      const laneIndex = nearestLaneIndex(pt.x);
      const rf = yToRf(pt.y, geometry);
      addSpot(laneIndex, rf);
    },
    [addSpot, clientToSvgPoint, geometry, nearestLaneIndex],
  );

  const handleSpotPointerDown = useCallback(
    (e: React.PointerEvent<SVGElement>, spotId: string) => {
      e.stopPropagation();
      setSelectedSpotId(spotId);
      const svg = svgRef.current;
      if (svg) {
        svg.setPointerCapture(e.pointerId);
      }
      dragRef.current = { pointerId: e.pointerId, spotId, moved: false };
    },
    [],
  );

  const handleSpotKeyDown = useCallback(
    (e: React.KeyboardEvent<SVGElement>, spot: TlcSpot) => {
      const step = e.shiftKey ? 0.05 : 0.01;
      if (e.key === "ArrowUp") {
        e.preventDefault();
        updateSpot(spot.id, { rf: round2(clamp(spot.rf + step, 0, 1)) });
      } else if (e.key === "ArrowDown") {
        e.preventDefault();
        updateSpot(spot.id, { rf: round2(clamp(spot.rf - step, 0, 1)) });
      } else if (e.key === "ArrowLeft" && spot.laneIndex > 0) {
        e.preventDefault();
        updateSpot(spot.id, { laneIndex: spot.laneIndex - 1 });
      } else if (e.key === "ArrowRight" && spot.laneIndex < config.lanes.length - 1) {
        e.preventDefault();
        updateSpot(spot.id, { laneIndex: spot.laneIndex + 1 });
      } else if (e.key === "Delete" || e.key === "Backspace") {
        e.preventDefault();
        deleteSpot(spot.id);
      }
    },
    [config.lanes.length, deleteSpot, updateSpot],
  );

  const handleExportSvg = useCallback(async () => {
    setBusyAction("export");
    setStatusMessage(null);
    try {
      if (onExportSvg) {
        const res = await Promise.resolve(onExportSvg(plateResult));
        if (res !== false) {
          setStatusMessage("Exported SVG");
        }
      } else {
        // Standalone client-side download fallback when no host callback is wired.
        const blob = new Blob([plateResult.svg], { type: "image/svg+xml;charset=utf-8" });
        const url = URL.createObjectURL(blob);
        const link = document.createElement("a");
        link.href = url;
        link.download = "tlc-plate.svg";
        document.body.appendChild(link);
        link.click();
        link.remove();
        URL.revokeObjectURL(url);
        setStatusMessage("Downloaded tlc-plate.svg");
      }
    } finally {
      setBusyAction(null);
    }
  }, [onExportSvg, plateResult]);

  const handleInsertOntoCanvas = useCallback(async () => {
    if (!onInsertOntoCanvas) {
      setStatusMessage("Ready for canvas insertion");
      return;
    }
    setBusyAction("insert");
    setStatusMessage(null);
    try {
      const res = await Promise.resolve(onInsertOntoCanvas(plateResult));
      if (res !== false) {
        onClose();
      }
    } finally {
      setBusyAction(null);
    }
  }, [onClose, onInsertOntoCanvas, plateResult]);

  if (!open) return null;

  const mono = config.publicationMonochrome;
  const plateFill = mono ? "#ffffff" : preset.plateFill;
  const plateBorder = mono ? "#111214" : preset.plateBorder;
  const lineInk = mono ? "#111214" : preset.lineInk;

  return (
    <div
      className="palette-backdrop bs-tlc-backdrop"
      role="presentation"
      onMouseDown={(e) => {
        if (e.target === e.currentTarget && busyAction === null) onClose();
      }}
    >
      <style>{SCOPED_STYLES}</style>
      <div
        ref={dialogRef}
        className="bs-tlc-dialog"
        role="dialog"
        aria-modal="true"
        aria-labelledby={titleId}
        tabIndex={-1}
        onKeyDown={(e) => e.stopPropagation()}
      >
        {/* Header */}
        <header className="bs-tlc-head">
          <div className="bs-tlc-head-left">
            <div className="bs-tlc-title-row">
              <h2 id={titleId}>{title}</h2>
              <span className="bs-tlc-badge">
                {config.lanes.length} Lanes · Vector SVG
              </span>
            </div>
            <p className="bs-tlc-sub">
              Click a lane to add a spot, drag spots to adjust Rf or lane, or fine-tune in the inspector.
            </p>
          </div>
          <button
            type="button"
            className="bs-tlc-close"
            aria-label="Close TLC Plate Builder"
            title="Close (Esc)"
            disabled={busyAction !== null}
            onClick={() => {
              if (busyAction === null) onClose();
            }}
          >
            ×
          </button>
        </header>

        {/* Body: Live Interactive SVG Preview (Left) + Controls (Right) */}
        <div className="bs-tlc-body">
          <div className="bs-tlc-preview-pane">
            <div className="bs-tlc-stage">
              <svg
                ref={svgRef}
                className="bs-tlc-svg"
                width={geometry.width}
                height={geometry.height}
                viewBox={`0 0 ${geometry.width} ${geometry.height}`}
                role="img"
                aria-label="Interactive TLC plate preview"
                onPointerMove={handleSvgPointerMove}
                onPointerUp={handleSvgPointerUp}
                onPointerCancel={handleSvgPointerUp}
                onPointerLeave={() => setHoverInfo(null)}
              >
                <defs>
                  <clipPath id={`${previewSvgPrefix}-clip`}>
                    <rect
                      x={geometry.plateX}
                      y={geometry.plateY}
                      width={geometry.plateW}
                      height={geometry.plateH}
                      rx={4}
                    />
                  </clipPath>
                  {config.spots.map((spot) => {
                    const fillHex = mono
                      ? "#111214"
                      : spot.color?.trim() || preset.defaultSpotColor;
                    const opacity = clamp(spot.intensity, 0.15, 1);
                    const fy =
                      spot.shape === "tailing"
                        ? "30%"
                        : spot.shape === "fronting"
                          ? "70%"
                          : "50%";
                    return (
                      <radialGradient
                        key={`grad-${spot.id}`}
                        id={`${previewSvgPrefix}-grad-${spot.id}`}
                        cx="50%"
                        cy={fy}
                        r="55%"
                      >
                        <stop offset="0%" stopColor={fillHex} stopOpacity={round2(opacity)} />
                        <stop
                          offset="58%"
                          stopColor={fillHex}
                          stopOpacity={round2(opacity * 0.72)}
                        />
                        <stop offset="100%" stopColor={fillHex} stopOpacity={0} />
                      </radialGradient>
                    );
                  })}
                </defs>

                {/* Paper backdrop */}
                <rect
                  x={0}
                  y={0}
                  width={geometry.width}
                  height={geometry.height}
                  fill="#ffffff"
                  rx={6}
                />

                {/* Silica plate surface (click to add spot) */}
                <rect
                  x={geometry.plateX}
                  y={geometry.plateY}
                  width={geometry.plateW}
                  height={geometry.plateH}
                  rx={4}
                  fill={plateFill}
                  stroke={plateBorder}
                  strokeWidth={1.25}
                  style={{ cursor: "crosshair" }}
                  onClick={handlePlateBackgroundClick}
                />

                {/* Subtle vertical lane guides */}
                {geometry.laneCentersX.map((cx, i) => (
                  <line
                    key={`guide-${i}`}
                    x1={cx}
                    y1={geometry.solventFrontY}
                    x2={cx}
                    y2={geometry.baselineY}
                    stroke={lineInk}
                    strokeWidth={0.5}
                    strokeDasharray="2 4"
                    opacity={0.18}
                    pointerEvents="none"
                  />
                ))}

                {/* Solvent front & baseline */}
                <line
                  x1={geometry.plateX + 6}
                  y1={geometry.solventFrontY}
                  x2={geometry.plateX + geometry.plateW - 6}
                  y2={geometry.solventFrontY}
                  stroke={lineInk}
                  strokeWidth={0.9}
                  strokeDasharray="4 3"
                  opacity={0.7}
                  pointerEvents="none"
                />
                <text
                  x={geometry.plateX - 4}
                  y={geometry.solventFrontY + 3}
                  textAnchor="end"
                  fontFamily="JetBrains Mono, monospace"
                  fontSize={8}
                  fill="#595c64"
                >
                  SF
                </text>

                <line
                  x1={geometry.plateX + 6}
                  y1={geometry.baselineY}
                  x2={geometry.plateX + geometry.plateW - 6}
                  y2={geometry.baselineY}
                  stroke={lineInk}
                  strokeWidth={1}
                  opacity={0.85}
                  pointerEvents="none"
                />
                <text
                  x={geometry.plateX - 4}
                  y={geometry.baselineY + 3}
                  textAnchor="end"
                  fontFamily="JetBrains Mono, monospace"
                  fontSize={8}
                  fill="#595c64"
                >
                  0
                </text>

                {/* Live hover Rf guide */}
                {hoverInfo && (
                  <line
                    x1={geometry.plateX + 4}
                    y1={hoverInfo.y}
                    x2={geometry.plateX + geometry.plateW - 4}
                    y2={hoverInfo.y}
                    stroke="#2563eb"
                    strokeWidth={0.75}
                    strokeDasharray="2 2"
                    opacity={0.55}
                    pointerEvents="none"
                  />
                )}

                {/* Spots clipped inside silica plate */}
                <g clipPath={`url(#${previewSvgPrefix}-clip)`}>
                  {config.spots.map((spot) => {
                    const sg = computeSpotGeometry(spot, geometry);
                    const isSelected = spot.id === selectedSpotId;
                    const opacity = clamp(spot.intensity, 0.15, 1);
                    const laneName = config.lanes[spot.laneIndex]?.label ?? `L${spot.laneIndex + 1}`;
                    return (
                      <g
                        key={spot.id}
                        tabIndex={0}
                        role="button"
                        aria-label={`Spot in lane ${laneName}, Rf ${spot.rf.toFixed(2)}${spot.label ? `, ${spot.label}` : ""}`}
                        style={{ cursor: "grab" }}
                        onFocus={() => setSelectedSpotId(spot.id)}
                        onPointerDown={(e) => handleSpotPointerDown(e, spot.id)}
                        onKeyDown={(e) => handleSpotKeyDown(e, spot)}
                      >
                        {sg.tailPath ? (
                          <path
                            d={sg.tailPath}
                            fill={`url(#${previewSvgPrefix}-grad-${spot.id})`}
                            stroke={mono ? "#111214" : "none"}
                            strokeOpacity={mono ? round2(Math.min(0.85, opacity * 0.75)) : 0}
                            strokeWidth={mono ? 0.75 : 0}
                          />
                        ) : (
                          <ellipse
                            cx={round2(sg.cx)}
                            cy={round2(sg.cy)}
                            rx={sg.rx}
                            ry={sg.ry}
                            fill={`url(#${previewSvgPrefix}-grad-${spot.id})`}
                            stroke={mono ? "#111214" : "none"}
                            strokeOpacity={mono ? round2(Math.min(0.85, opacity * 0.75)) : 0}
                            strokeWidth={mono ? 0.75 : 0}
                          />
                        )}
                        {isSelected && (
                          <ellipse
                            cx={round2(sg.cx)}
                            cy={round2(sg.cy)}
                            rx={Math.max(7, sg.rx + 3.5)}
                            ry={Math.max(7, sg.ry + 3.5)}
                            fill="none"
                            stroke="#2563eb"
                            strokeWidth={1.35}
                            strokeDasharray="3 2"
                            pointerEvents="none"
                          />
                        )}
                      </g>
                    );
                  })}
                </g>

                {/* Lane origin ticks & labels */}
                {config.lanes.map((lane, i) => {
                  const cx = geometry.laneCentersX[i];
                  if (cx === undefined) return null;
                  return (
                    <g key={lane.id} pointerEvents="none">
                      <line
                        x1={cx}
                        y1={geometry.baselineY - 3.5}
                        x2={cx}
                        y2={geometry.baselineY + 3.5}
                        stroke={lineInk}
                        strokeWidth={1}
                      />
                      <text
                        x={cx}
                        y={geometry.baselineY + 16}
                        textAnchor="middle"
                        fontFamily="Arimo, sans-serif"
                        fontSize={10.5}
                        fontWeight={600}
                        fill={lineInk}
                      >
                        {lane.label || `L${i + 1}`}
                      </text>
                    </g>
                  );
                })}

                {/* Rf callouts */}
                {config.showRfCallouts &&
                  callouts.map((c) => {
                    const labelX = geometry.plateX + geometry.plateW + 10;
                    const elbowX = geometry.plateX + geometry.plateW + 4;
                    const isSelected = c.spotId === selectedSpotId;
                    return (
                      <g key={`rf-${c.spotId}`} pointerEvents="none">
                        <polyline
                          points={`${round2(c.spotX)},${round2(c.spotY)} ${elbowX},${round2(c.spotY)} ${labelX - 2},${round2(c.labelY)}`}
                          fill="none"
                          stroke={isSelected ? "#2563eb" : "#595c64"}
                          strokeWidth={isSelected ? 1 : 0.75}
                          strokeDasharray="2 2"
                          opacity={isSelected ? 0.95 : 0.75}
                        />
                        <text
                          x={labelX}
                          y={round2(c.labelY + 3)}
                          fontFamily="JetBrains Mono, monospace"
                          fontSize={9}
                          fontWeight={isSelected ? 700 : 500}
                          fill={isSelected ? "#2563eb" : "#111214"}
                        >
                          {c.text}
                        </text>
                      </g>
                    );
                  })}

                {/* Bottom captions */}
                {config.showEluentCaption && config.eluent.trim() && (
                  <text
                    x={round2(geometry.plateX + geometry.plateW / 2)}
                    y={geometry.plateY + geometry.plateH + 17}
                    textAnchor="middle"
                    fontFamily="Arimo, sans-serif"
                    fontSize={10.5}
                    fontWeight={600}
                    fill="#111214"
                  >
                    {config.eluent.trim()}
                  </text>
                )}
                {config.showStainBadge && (
                  <text
                    x={round2(geometry.plateX + geometry.plateW / 2)}
                    y={
                      geometry.plateY +
                      geometry.plateH +
                      17 +
                      (config.showEluentCaption && config.eluent.trim() ? 14 : 0)
                    }
                    textAnchor="middle"
                    fontFamily="Arimo, sans-serif"
                    fontSize={9.5}
                    fill="#595c64"
                  >
                    {mono ? `${preset.captionLabel} (B&W)` : preset.captionLabel}
                  </text>
                )}
              </svg>
            </div>

            <div className="bs-tlc-stage-meta">
              <span className="mono">
                {hoverInfo
                  ? `Lane ${hoverInfo.laneIndex + 1} (${config.lanes[hoverInfo.laneIndex]?.label ?? ""}) · Rf ${hoverInfo.rf.toFixed(2)}`
                  : "Hover plate for Rf · click empty area to add spot"}
              </span>
              <span className="mono">
                {geometry.width} × {geometry.height} px
              </span>
            </div>

            <div className="bs-tlc-quick-row" role="group" aria-label="Starter plate templates">
              <button
                type="button"
                className="bs-tlc-chip"
                onClick={() => applyStarterPreset("rxn")}
              >
                Rxn Monitor (SM / Co / Rxn)
              </button>
              <button
                type="button"
                className="bs-tlc-chip"
                onClick={() => applyStarterPreset("fractions")}
              >
                Column Fractions (5 lanes)
              </button>
              <button
                type="button"
                className="bs-tlc-chip"
                onClick={() => applyStarterPreset("clear")}
              >
                Clear Spots
              </button>
            </div>
          </div>

          {/* Right Pane: Plate Setup + Spot Inspector */}
          <div className="bs-tlc-controls-pane">
            {/* 1. Lanes */}
            <section className="bs-tlc-section" aria-label="Lane configuration">
              <div className="bs-tlc-section-head">
                <span className="bs-tlc-section-title">Lanes (2 to 8)</span>
                <div className="bs-tlc-lane-counts" role="radiogroup" aria-label="Lane count">
                  {[2, 3, 4, 5, 6, 7, 8].map((n) => (
                    <button
                      key={n}
                      type="button"
                      role="radio"
                      aria-checked={config.lanes.length === n}
                      className={`bs-tlc-count-btn ${config.lanes.length === n ? "is-active" : ""}`}
                      onClick={() => setLaneCount(n)}
                    >
                      {n}
                    </button>
                  ))}
                </div>
              </div>
              <div className="bs-tlc-lane-grid">
                {config.lanes.map((lane, i) => (
                  <label key={lane.id} className="bs-tlc-lane-input-wrap">
                    <span className="bs-tlc-lane-num">{i + 1}</span>
                    <input
                      className="bs-tlc-lane-input"
                      value={lane.label}
                      maxLength={10}
                      aria-label={`Lane ${i + 1} label`}
                      onChange={(e) => setLaneLabel(i, e.target.value)}
                      onKeyDown={(e) => e.stopPropagation()}
                    />
                  </label>
                ))}
              </div>
            </section>

            {/* 2. Eluent & Stain */}
            <section className="bs-tlc-section" aria-label="Eluent and stain">
              <div className="bs-tlc-section-head">
                <span className="bs-tlc-section-title">Eluent &amp; Visualization</span>
              </div>
              <input
                className="bs-tlc-input"
                value={config.eluent}
                placeholder="e.g. 30% EtOAc / Hexanes"
                aria-label="Eluent label"
                onChange={(e) => setConfig((prev) => ({ ...prev, eluent: e.target.value }))}
                onKeyDown={(e) => e.stopPropagation()}
              />
              <div className="bs-tlc-quick-row">
                {ELUENT_PRESETS.map((elu) => (
                  <button
                    key={elu}
                    type="button"
                    className={`bs-tlc-chip ${config.eluent === elu ? "is-active" : ""}`}
                    onClick={() => setConfig((prev) => ({ ...prev, eluent: elu }))}
                  >
                    {elu}
                  </button>
                ))}
              </div>

              <div className="bs-tlc-stain-grid" role="radiogroup" aria-label="Stain preset">
                {TLC_STAIN_PRESETS.map((st) => {
                  const active = config.stain === st.id;
                  return (
                    <button
                      key={st.id}
                      type="button"
                      role="radio"
                      aria-checked={active}
                      className={`bs-tlc-stain-pill ${active ? "is-active" : ""}`}
                      title={st.description}
                      onClick={() => setConfig((prev) => ({ ...prev, stain: st.id }))}
                    >
                      <span
                        className="bs-tlc-stain-swatch"
                        style={{
                          background: `radial-gradient(circle, ${st.defaultSpotColor} 45%, ${st.plateFill} 55%)`,
                        }}
                        aria-hidden="true"
                      />
                      {st.label}
                    </button>
                  );
                })}
              </div>

              <div className="bs-tlc-check-row">
                <label>
                  <input
                    type="checkbox"
                    checked={config.showRfCallouts}
                    onChange={(e) =>
                      setConfig((prev) => ({ ...prev, showRfCallouts: e.target.checked }))
                    }
                  />
                  Rf callouts
                </label>
                <label>
                  <input
                    type="checkbox"
                    checked={config.showEluentCaption}
                    onChange={(e) =>
                      setConfig((prev) => ({ ...prev, showEluentCaption: e.target.checked }))
                    }
                  />
                  Eluent caption
                </label>
                <label>
                  <input
                    type="checkbox"
                    checked={config.publicationMonochrome}
                    onChange={(e) =>
                      setConfig((prev) => ({
                        ...prev,
                        publicationMonochrome: e.target.checked,
                      }))
                    }
                  />
                  Publication B&amp;W
                </label>
              </div>
            </section>

            {/* 3. Spot Editor */}
            <section className="bs-tlc-section" aria-label="Spot editor">
              <div className="bs-tlc-section-head">
                <span className="bs-tlc-section-title">
                  Spots ({config.spots.length})
                </span>
                <button
                  type="button"
                  className="bs-tlc-chip"
                  onClick={() =>
                    addSpot(
                      selectedSpot ? selectedSpot.laneIndex : Math.min(2, config.lanes.length - 1),
                      0.5,
                    )
                  }
                >
                  + Add Spot
                </button>
              </div>

              {config.spots.length > 0 && (
                <div className="bs-tlc-spot-tabs" role="tablist" aria-label="Select spot">
                  {config.spots.map((spot, idx) => {
                    const laneName = config.lanes[spot.laneIndex]?.label ?? `L${spot.laneIndex + 1}`;
                    const active = spot.id === selectedSpotId;
                    return (
                      <button
                        key={spot.id}
                        type="button"
                        role="tab"
                        aria-selected={active}
                        className={`bs-tlc-chip ${active ? "is-active" : ""}`}
                        onClick={() => setSelectedSpotId(spot.id)}
                      >
                        #{idx + 1} {laneName} · {spot.rf.toFixed(2)}
                      </button>
                    );
                  })}
                </div>
              )}

              {selectedSpot ? (
                <div className="bs-tlc-spot-card">
                  <div className="bs-tlc-field-grid">
                    <label className="bs-tlc-field">
                      <span className="bs-tlc-field-label">Lane</span>
                      <select
                        className="bs-tlc-select"
                        aria-label="Spot lane"
                        value={selectedSpot.laneIndex}
                        onChange={(e) =>
                          updateSpot(selectedSpot.id, { laneIndex: Number(e.target.value) })
                        }
                      >
                        {config.lanes.map((lane, idx) => (
                          <option key={lane.id} value={idx}>
                            Lane {idx + 1} ({lane.label || `L${idx + 1}`})
                          </option>
                        ))}
                      </select>
                    </label>

                    <label className="bs-tlc-field">
                      <span className="bs-tlc-field-label">Spot Label (optional)</span>
                      <input
                        className="bs-tlc-input"
                        style={{ padding: "4px 7px", fontSize: 11.5 }}
                        value={selectedSpot.label ?? ""}
                        maxLength={14}
                        placeholder="e.g. SM, 1a"
                        onChange={(e) =>
                          updateSpot(selectedSpot.id, { label: e.target.value || undefined })
                        }
                        onKeyDown={(e) => e.stopPropagation()}
                      />
                    </label>

                    <div className="bs-tlc-field is-full">
                      <span className="bs-tlc-field-label">
                        <span>Rf (Retention Factor)</span>
                        <span className="mono">{selectedSpot.rf.toFixed(2)}</span>
                      </span>
                      <div className="bs-tlc-slider-row">
                        <input
                          type="range"
                          min={0}
                          max={1}
                          step={0.01}
                          aria-label="Rf slider"
                          value={selectedSpot.rf}
                          onChange={(e) =>
                            updateSpot(selectedSpot.id, { rf: round2(Number(e.target.value)) })
                          }
                        />
                        <input
                          type="number"
                          className="bs-tlc-num-input"
                          min={0}
                          max={1}
                          step={0.01}
                          aria-label="Rf numeric value"
                          value={selectedSpot.rf}
                          onChange={(e) => {
                            const next = Number(e.target.value);
                            if (Number.isFinite(next)) {
                              updateSpot(selectedSpot.id, { rf: round2(clamp(next, 0, 1)) });
                            }
                          }}
                          onKeyDown={(e) => e.stopPropagation()}
                        />
                      </div>
                    </div>

                    <div className="bs-tlc-field">
                      <span className="bs-tlc-field-label">
                        <span>Diameter</span>
                        <span className="mono">{selectedSpot.diameter}</span>
                      </span>
                      <div className="bs-tlc-slider-row">
                        <input
                          type="range"
                          min={4}
                          max={22}
                          step={1}
                          aria-label="Spot diameter"
                          value={selectedSpot.diameter}
                          onChange={(e) =>
                            updateSpot(selectedSpot.id, { diameter: Number(e.target.value) })
                          }
                        />
                      </div>
                    </div>

                    <div className="bs-tlc-field">
                      <span className="bs-tlc-field-label">
                        <span>Intensity</span>
                        <span className="mono">{Math.round(selectedSpot.intensity * 100)}%</span>
                      </span>
                      <div className="bs-tlc-slider-row">
                        <input
                          type="range"
                          min={0.15}
                          max={1}
                          step={0.05}
                          aria-label="Spot intensity"
                          value={selectedSpot.intensity}
                          onChange={(e) =>
                            updateSpot(selectedSpot.id, {
                              intensity: round2(Number(e.target.value)),
                            })
                          }
                        />
                      </div>
                    </div>

                    <label className="bs-tlc-field">
                      <span className="bs-tlc-field-label">Shape</span>
                      <select
                        className="bs-tlc-select"
                        aria-label="Spot shape"
                        value={selectedSpot.shape}
                        onChange={(e) =>
                          updateSpot(selectedSpot.id, {
                            shape: e.target.value as TlcSpotShape,
                          })
                        }
                      >
                        <option value="round">Round</option>
                        <option value="oval">Oval (overloaded)</option>
                        <option value="tailing">Tailing (polar streak)</option>
                        <option value="fronting">Fronting</option>
                      </select>
                    </label>

                    <div className="bs-tlc-field">
                      <span className="bs-tlc-field-label">
                        <span>Tailing / Stretch</span>
                        <span className="mono">{Math.round(selectedSpot.tailing * 100)}%</span>
                      </span>
                      <div className="bs-tlc-slider-row">
                        <input
                          type="range"
                          min={0}
                          max={1}
                          step={0.05}
                          aria-label="Spot tailing"
                          value={selectedSpot.tailing}
                          onChange={(e) =>
                            updateSpot(selectedSpot.id, {
                              tailing: round2(Number(e.target.value)),
                            })
                          }
                        />
                      </div>
                    </div>

                    <div className="bs-tlc-field is-full">
                      <span className="bs-tlc-field-label">Spot Color Override</span>
                      <div className="bs-tlc-swatch-row" role="group" aria-label="Spot color">
                        {SPOT_COLOR_SWATCHES.map((sw) => {
                          const cur = (selectedSpot.color ?? "").toLowerCase();
                          const active = cur === sw.hex.toLowerCase();
                          return (
                            <button
                              key={sw.name}
                              type="button"
                              className={`bs-tlc-swatch-btn ${sw.hex === "" ? "is-default" : ""} ${active ? "is-active" : ""}`}
                              style={sw.hex ? { background: sw.hex } : undefined}
                              title={sw.name}
                              aria-label={sw.name}
                              aria-pressed={active}
                              onClick={() =>
                                updateSpot(selectedSpot.id, { color: sw.hex || undefined })
                              }
                            />
                          );
                        })}
                        <input
                          type="color"
                          aria-label="Custom spot color"
                          title="Custom spot color"
                          value={selectedSpot.color || preset.defaultSpotColor}
                          style={{
                            width: 24,
                            height: 20,
                            padding: 0,
                            border: "1px solid var(--border-strong)",
                            borderRadius: 4,
                            background: "transparent",
                            cursor: "pointer",
                          }}
                          onChange={(e) =>
                            updateSpot(selectedSpot.id, { color: e.target.value })
                          }
                        />
                      </div>
                    </div>
                  </div>

                  <div className="bs-tlc-spot-actions">
                    <button
                      type="button"
                      className="bs-tlc-chip"
                      onClick={duplicateSelectedSpot}
                    >
                      Duplicate to Next Lane
                    </button>
                    <button
                      type="button"
                      className="bs-tlc-danger-btn"
                      onClick={() => deleteSpot(selectedSpot.id)}
                    >
                      Delete Spot
                    </button>
                  </div>
                </div>
              ) : (
                <div className="bs-tlc-spot-card" style={{ fontSize: 11.5, color: "var(--ink-muted)" }}>
                  No spot selected. Click anywhere on the TLC plate preview or press &quot;+ Add Spot&quot;.
                </div>
              )}
            </section>
          </div>
        </div>

        {/* Footer */}
        <footer className="bs-tlc-footer">
          <div className="bs-tlc-footer-status">
            <span>
              {config.lanes.length} lanes · {config.spots.length} spot
              {config.spots.length === 1 ? "" : "s"} · {preset.label}
            </span>
            {statusMessage && (
              <span className="bs-tlc-toast" role="status" aria-live="polite">
                ✓ {statusMessage}
              </span>
            )}
          </div>
          <div className="bs-tlc-footer-actions">
            <button
              type="button"
              className="secondary-btn"
              disabled={busyAction !== null}
              onClick={() => {
                if (busyAction === null) onClose();
              }}
            >
              Close
            </button>
            <button
              type="button"
              className="secondary-btn"
              disabled={busyAction !== null}
              onClick={() => void handleExportSvg()}
            >
              {busyAction === "export" ? "Exporting..." : "Export SVG"}
            </button>
            <button
              type="button"
              className="primary-btn"
              disabled={busyAction !== null}
              onClick={() => void handleInsertOntoCanvas()}
            >
              {busyAction === "insert" ? "Inserting..." : "Insert onto Canvas"}
            </button>
          </div>
        </footer>
      </div>
    </div>
  );
};

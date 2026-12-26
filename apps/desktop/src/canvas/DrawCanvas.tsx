import React, { forwardRef, useEffect, useImperativeHandle, useLayoutEffect, useMemo, useRef, useState } from "react";
import {
  getKeymapBindings,
  isEditableElement,
  readHoverKeysPreference,
  readKeymapProfile,
} from "../data/keymaps";
import { cmToPt, getStyleSpec, type StyleSheetId } from "../data/styles";
import {
  previewDrawEdit,
  richTextToMarkup,
  type AlignMode,
  type ArrowKind,
  type BondPreset,
  type DrawOp,
  type EditPreview,
  type RingKind,
  type SceneJson,
  type SchemeSelection,
  type ShapeTool,
  type StampKind,
  type StructureWarningDto,
  type StylePatch,
  type WarningSeverity,
} from "../ipc/client";
import { isSchemeHitKind, type DecodedDisplayScene, type DecodedHitEntry, type SchemeHitKind } from "../ipc/wire";
import { setEphemeralHover, setEphemeralTelemetry } from "../state/ephemeral";
import { canvasPalette, themeBackdrop, themeInk, type ResolvedTheme } from "../theme";
import { isCurvedArrowKind, ReadOnlyHitCache, type LayoutUnit, type SnapGuideResult } from "./hitCache";
import { DemandScheduler, type SchedulerTelemetry } from "./scheduler";
import { attachDrawTrackpadNormalizer } from "./trackpad";

export type DrawToolId =
  | "select"
  | "lasso"
  | "bond"
  | "ring"
  | "chain"
  | "text"
  | "eraser"
  | "arrow"
  | "shape"
  | "stamp";

export interface DrawSelection {
  readonly atoms: readonly string[];
  readonly bonds: readonly string[];
  readonly arrows: readonly string[];
  readonly texts: readonly string[];
  readonly shapes: readonly string[];
  readonly stamps: readonly string[];
}

export const EMPTY_DRAW_SELECTION: DrawSelection = {
  atoms: [],
  bonds: [],
  arrows: [],
  texts: [],
  shapes: [],
  stamps: [],
};

export function selectionCount(sel: DrawSelection): number {
  return sel.atoms.length + sel.bonds.length + sel.arrows.length + sel.texts.length + sel.shapes.length + sel.stamps.length;
}

/** UI selection -> Rust `SchemeSelection` payload. */
export function toSchemeSelection(sel: DrawSelection): SchemeSelection {
  return {
    atom_ids: [...sel.atoms],
    bond_ids: [...sel.bonds],
    arrow_ids: [...sel.arrows],
    text_ids: [...sel.texts],
    shape_ids: [...sel.shapes],
    stamp_ids: [...sel.stamps],
  };
}

/** Rust `created` ids (receipt) -> UI selection. */
export function fromSchemeSelection(sel: Partial<SchemeSelection>): DrawSelection {
  return {
    atoms: [...(sel.atom_ids ?? [])],
    bonds: [...(sel.bond_ids ?? [])],
    arrows: [...(sel.arrow_ids ?? [])],
    texts: [...(sel.text_ids ?? [])],
    shapes: [...(sel.shape_ids ?? [])],
    stamps: [...(sel.stamp_ids ?? [])],
  };
}

export interface DrawCanvasHandle {
  /** Opens the inline label editor over `targetId` (atom / superatom id). */
  openLabelEditor(targetId: string): void;
  /**
   * Applies text still being typed in an inline editor. Resolves `false`, with the editor and its
   * text restored, when the edit is refused; `true` when it landed or there was nothing to apply.
   */
  commitDraft(): Promise<boolean>;
  selectAll(): void;
  clearSelection(): void;
  getSelection(): DrawSelection;
  setSelection(sel: DrawSelection): void;
  fitCamera(): void;
  fitSelection(): void;
  zoomIn(): void;
  zoomOut(): void;
  zoom100(): void;
  setZoomPct(pct: number): void;
  getZoomPct(): number;
  flashEntity(id: string): void;
  focusWarning(warning: StructureWarningDto): void;
}

export type CorrelationArcKind = "COSY" | "HMBC" | "NOESY" | "ROESY" | "HSQC";

export interface CorrelationArc {
  readonly fromAtomId: number;
  readonly toAtomId: number;
  readonly kind: CorrelationArcKind;
  readonly label?: string;
  readonly color?: string;
}

export interface DrawCanvasProps {
  readonly scene: DecodedDisplayScene | null;
  readonly activeStyleId: StyleSheetId;
  readonly activeTool: DrawToolId;
  readonly bondPreset: BondPreset;
  readonly ringKind: RingKind;
  readonly arrowKind: ArrowKind;
  readonly shapeTool: ShapeTool;
  readonly stampKind: StampKind;
  /** Canonical scene JSON (inline editors & curved arrow hit/handles). */
  readonly sceneJson: SceneJson | null;
  readonly printPreviewLock: boolean;
  readonly spacePanHeld: boolean;
  readonly theme: ResolvedTheme;
  /** Resolves `false` when the edit was refused. */
  readonly onEdit: (op: DrawOp) => void | Promise<boolean>;
  readonly onAction?: (action: string, targetId?: string) => void;
  readonly onSelectionChange: (selection: DrawSelection) => void;
  readonly onHint?: (text: string) => void;
  readonly onSpacePanUsed?: () => void;
  readonly onSmartPaste?: (xPt?: number, yPt?: number) => void;
  readonly onOpenSmilesInsert?: () => void;
  readonly onAlign?: (mode: AlignMode) => void;
  readonly onDuplicate?: () => void;
  readonly onDeleteSelection?: () => void;
  readonly onStyle?: (patch: StylePatch) => void;
  readonly onHoverChange?: (entry: DecodedHitEntry | null, worldPt: { x: number; y: number } | null) => void;
  readonly onTelemetry?: (telemetry: SchedulerTelemetry) => void;
  /** Read-only interactive mode used by `⌘3 Assign` split view. */
  readonly readOnly?: boolean;
  readonly highlightedAtomIds?: ReadonlySet<string>;
  readonly assignedAtomIds?: ReadonlySet<string>;
  readonly armedHint?: string | null;
  readonly onAtomClick?: (atomId: string, altKey: boolean) => void;
  readonly onAtomHover?: (atomId: string | null) => void;
  /** Live non-blocking structure lint diagnostics (never painted in Print Preview Lock). */
  readonly warnings?: readonly StructureWarningDto[];
  readonly showWarnings?: boolean;
  readonly focusedWarningId?: string | null;
  /** Optional predicted NMR shift badges on atoms (atomId -> compact ppm string like `"7.42"` or `"128.4"`). */
  readonly predictedShiftLabels?: ReadonlyMap<string, string>;
  readonly showPredictedShiftBadges?: boolean;
  readonly highlightedPredictedAtomId?: string | null;
  /** Optional 2D NMR correlation arcs (COSY / HMBC / NOESY / ROESY / HSQC) rendered as publication arrows. */
  readonly correlationArcs?: readonly CorrelationArc[];
  /** Optional toggle controlling CIP stereochemical status-hint readouts alongside compiler-rendered badges. */
  readonly showCipLabels?: boolean;
  /** Optional toggle controlling atom-number status-hint readouts alongside compiler-rendered badges. */
  readonly showAtomNumbers?: boolean;
  /** Enables curved-arrow mechanism snap rings for lone pairs, bonds, and atoms (default `true`). */
  readonly enableMechanismSnap?: boolean;
  /** Optional callback when enter-free type-on-hover commits an abbreviation (e.g. `OTBDPS`, `NHBoc`, `BPin`). */
  readonly onCommitHoverAbbrev?: (atomId: string, abbrev: string) => void;
  /** Optional callback for synthesis draw actions (`structure.insert_chair`, `structure.flip_chair_2d`, `superatom.toggle_expand`, `view.toggle_atom_numbers`, `atom.properties_popover`, `superatom.auto_abbreviate`). */
  readonly onDrawAction?: (actionId: string) => void;
  /** Open Lookup Surface 1: Right-click reaction arrow -> Find Proven Conditions. */
  readonly onFindReactionConditions?: (arrowId?: string | null) => void;
  /** Open Lookup Surface 2: Right-click structure -> Check Novelty, Patents & Reference ¹H/¹³C NMR. */
  readonly onCheckCompoundNovelty?: (atomOrBondId?: string | null) => void;
}

interface Camera {
  cx: number;
  cy: number;
  /** Screen CSS pixels per PostScript point. */
  pxPerPt: number;
}

const BASE_PX_PER_PT = 4.2;
const PALM_REJECT_WINDOW_MS = 350;
const PALM_CONTACT_MAX_PX = 36;
const LONG_PRESS_MS = 500;
const LONG_PRESS_MOVE_SLOP_PX = 8;
const PEN_DRAG_SLOP_PX = 5;
const HOVER_ABBREV_SINGLE_COMMIT_MS = 380;
const HOVER_ABBREV_MULTI_COMMIT_MS = 680;

/** Canonical chemistry capitalization table for enter-free type-on-hover abbreviations. */
const HOVER_ABBREV_CANONICAL: Readonly<Record<string, string>> = {
  otbdps: "OTBDPS",
  nhboc: "NHBoc",
  bpin: "BPin",
  osem: "OSEM",
  co2tbu: "CO2tBu",
  pph3: "PPh3",
  otbs: "OTBS",
  otbdms: "OTBDMS",
  otms: "OTMS",
  otips: "OTIPS",
  otes: "OTES",
  obn: "OBn",
  obz: "OBz",
  oac: "OAc",
  omom: "OMOM",
  othp: "OTHP",
  opmb: "OPMB",
  opiv: "OPiv",
  ots: "OTs",
  oms: "OMs",
  otf: "OTf",
  ome: "OMe",
  oet: "OEt",
  oipr: "OiPr",
  otbu: "OtBu",
  oph: "OPh",
  ocf3: "OCF3",
  oh: "OH",
  nh2: "NH2",
  nhme: "NHMe",
  nhet: "NHEt",
  nme2: "NMe2",
  net2: "NEt2",
  nhac: "NHAc",
  nhbz: "NHBz",
  nhcbz: "NHCbz",
  nhfmoc: "NHFmoc",
  nhts: "NHTs",
  nhms: "NHMs",
  nhtf: "NHTf",
  nhbn: "NHBn",
  nbn2: "NBn2",
  nboc2: "NBoc2",
  nphth: "NPhth",
  n3: "N3",
  no2: "NO2",
  cn: "CN",
  nc: "NC",
  cf3: "CF3",
  chf2: "CHF2",
  ccl3: "CCl3",
  ch2oh: "CH2OH",
  cho: "CHO",
  cooh: "COOH",
  co2h: "CO2H",
  co2me: "CO2Me",
  co2et: "CO2Et",
  co2bn: "CO2Bn",
  co2allyl: "CO2Allyl",
  conh2: "CONH2",
  conme2: "CONMe2",
  so2me: "SO2Me",
  so2ph: "SO2Ph",
  so2cf3: "SO2CF3",
  sotbu: "SOtBu",
  sme: "SMe",
  sph: "SPh",
  sbn: "SBn",
  sh: "SH",
  bf3k: "BF3K",
  boh2: "B(OH)2",
  bmida: "BMIDA",
  snme3: "SnMe3",
  snbu3: "SnBu3",
  sime3: "TMS",
  siph3: "SiPh3",
  tbu: "t-Bu",
  "t-bu": "t-Bu",
  nbu: "n-Bu",
  "n-bu": "n-Bu",
  sbu: "s-Bu",
  "s-bu": "s-Bu",
  ibu: "i-Bu",
  "i-bu": "i-Bu",
  ipr: "i-Pr",
  "i-pr": "i-Pr",
  npr: "n-Pr",
  "n-pr": "n-Pr",
  me: "Me",
  et: "Et",
  ph: "Ph",
  bn: "Bn",
  bz: "Bz",
  ac: "Ac",
  boc: "Boc",
  cbz: "Cbz",
  fmoc: "Fmoc",
  piv: "Piv",
  sem: "SEM",
  mom: "MOM",
  thp: "THP",
  pmb: "PMB",
  tms: "TMS",
  tbs: "TBS",
  tbdms: "TBDMS",
  tbdps: "TBDPS",
  tips: "TIPS",
  tes: "TES",
  ts: "Ts",
  ms: "Ms",
  tf: "Tf",
  ns: "Ns",
  mes: "Mes",
  cy: "Cy",
  py: "Py",
  pcy3: "PCy3",
  pbu3: "PBu3",
  dppf: "dppf",
  cl: "Cl",
  br: "Br",
  si: "Si",
  sn: "Sn",
  li: "Li",
  mgbr: "MgBr",
  mgcl: "MgCl",
  znbr: "ZnBr",
  pd: "Pd",
  cu: "Cu",
  fe: "Fe",
  ru: "Ru",
  rh: "Rh",
  ir: "Ir",
  ni: "Ni",
  pt: "Pt",
};

const HOVER_ABBREV_KEYS = Object.keys(HOVER_ABBREV_CANONICAL);

function canonicalizeHoverAbbrev(raw: string): string {
  const clean = raw.trim();
  if (!clean) return "";
  const lower = clean.toLowerCase();
  const exact = HOVER_ABBREV_CANONICAL[lower];
  if (exact) return exact;
  if (clean.length === 1) return clean.toUpperCase();
  return clean[0]!.toUpperCase() + clean.slice(1);
}

function hasHoverAbbrevPrefixMatch(raw: string): boolean {
  const lower = raw.toLowerCase();
  if (!lower) return false;
  return HOVER_ABBREV_KEYS.some((k) => k.startsWith(lower));
}

function lookupSingleCharHoverAtomAction(ch: string): string | null {
  const bindings = getKeymapBindings(readKeymapProfile());
  const hit = bindings.find((b) => b.scope === "DrawHoverAtom" && b.chord === ch);
  return hit?.action ?? null;
}

const HOVER_OVERLAY_STYLES = `
.hover-abbrev-ghost-pill {
  position: absolute;
  z-index: 32;
  transform: translate(-50%, calc(-100% - 14px));
  display: inline-flex;
  align-items: center;
  gap: 6px;
  padding: 4px 9px;
  border-radius: 999px;
  background: var(--bg-elevated);
  border: 1.5px solid var(--accent);
  box-shadow: 0 8px 22px rgba(var(--shadow-rgb), 0.22);
  color: var(--ink-primary);
  font-family: var(--font-mono);
  font-size: 12px;
  font-weight: 700;
  letter-spacing: -0.01em;
  pointer-events: none;
  white-space: nowrap;
}
.hover-abbrev-ghost-pill .ghost-hint {
  font-family: var(--font-ui);
  font-size: 9.5px;
  font-weight: 500;
  color: var(--ink-muted);
}
.atom-props-popover {
  position: absolute;
  z-index: 36;
  min-width: 196px;
  padding: 10px 11px;
  border-radius: 10px;
  background: var(--bg-elevated);
  border: 1px solid var(--border-strong);
  box-shadow: 0 14px 36px rgba(var(--shadow-rgb), 0.24);
  color: var(--ink-primary);
  font-family: var(--font-ui);
  font-size: 11.5px;
  display: flex;
  flex-direction: column;
  gap: 8px;
}
.atom-props-header {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 8px;
  font-weight: 600;
  font-size: 11.5px;
}
.atom-props-row {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 6px;
}
.atom-props-btn-row {
  display: inline-flex;
  align-items: center;
  gap: 4px;
}
.atom-props-btn {
  border: 1px solid var(--border-strong);
  background: var(--bg-panel);
  color: var(--ink-primary);
  border-radius: 6px;
  padding: 3px 7px;
  font-family: var(--font-mono);
  font-size: 10.5px;
  font-weight: 600;
  cursor: pointer;
}
.atom-props-btn:hover {
  background: var(--bg-hover);
  border-color: var(--accent);
}
`;

function triggerOsiHaptic(style: "light" | "medium" | "selection" | "success"): void {
  if (typeof window === "undefined" || !("__OSI_HOST__" in window && (window as unknown as { __OSI_HOST__?: unknown }).__OSI_HOST__)) return;
  const invoke = (window as unknown as { __TAURI__?: { core?: { invoke?: (c: string, a?: Record<string, unknown>) => Promise<unknown> } }; __TAURI_INTERNALS__?: { invoke?: (c: string, a?: Record<string, unknown>) => Promise<unknown> } }).__TAURI__?.core?.invoke
    ?? (window as unknown as { __TAURI_INTERNALS__?: { invoke?: (c: string, a?: Record<string, unknown>) => Promise<unknown> } }).__TAURI_INTERNALS__?.invoke;
  void invoke?.("plugin:osi-platform|trigger_haptic", { style }).catch(() => {});
}

type HandleDragKind =
  | { readonly kind: "rotate"; readonly pivotX: number; readonly pivotY: number; readonly startAngleRad: number; curDeg: number }
  | { readonly kind: "arrow_start"; readonly id: string; readonly endX: number; readonly endY: number; readonly ctrlX: number | null; readonly ctrlY: number | null; readonly curved: boolean }
  | { readonly kind: "arrow_end"; readonly id: string; readonly startX: number; readonly startY: number; readonly ctrlX: number | null; readonly ctrlY: number | null; readonly curved: boolean }
  | { readonly kind: "arrow_ctrl"; readonly id: string; readonly startX: number; readonly startY: number; readonly endX: number; readonly endY: number }
  | { readonly kind: "shape_resize"; readonly id: string; readonly corner: "nw" | "ne" | "sw" | "se" | "n" | "s" | "e" | "w"; readonly origMinX: number; readonly origMinY: number; readonly origMaxX: number; readonly origMaxY: number }
  | { readonly kind: "stamp_scale"; readonly id: string; readonly cx: number; readonly cy: number; readonly origScale: number; readonly startDist: number };

type PressMode = "pending" | "pan" | "bond" | "chain" | "marquee" | "lasso" | "move" | "arrow" | "shape" | "handle";

interface SelSets {
  atoms: Set<string>;
  bonds: Set<string>;
  arrows: Set<string>;
  texts: Set<string>;
  shapes: Set<string>;
  stamps: Set<string>;
}

type ObjectSetKey = "arrows" | "texts" | "shapes" | "stamps";

const OBJECT_SET: Record<SchemeHitKind, ObjectSetKey> = {
  arrow: "arrows",
  textbox: "texts",
  shape: "shapes",
  stamp: "stamps",
};

function emptySets(): SelSets {
  return { atoms: new Set(), bonds: new Set(), arrows: new Set(), texts: new Set(), shapes: new Set(), stamps: new Set() };
}

function setsToSelection(s: SelSets): DrawSelection {
  return {
    atoms: [...s.atoms],
    bonds: [...s.bonds],
    arrows: [...s.arrows],
    texts: [...s.texts],
    shapes: [...s.shapes],
    stamps: [...s.stamps],
  };
}

function selectionToSets(s: DrawSelection): SelSets {
  return {
    atoms: new Set(s.atoms),
    bonds: new Set(s.bonds),
    arrows: new Set(s.arrows),
    texts: new Set(s.texts),
    shapes: new Set(s.shapes),
    stamps: new Set(s.stamps),
  };
}

function setsSize(s: SelSets): number {
  return s.atoms.size + s.bonds.size + s.arrows.size + s.texts.size + s.shapes.size + s.stamps.size;
}

interface AlignGuide {
  readonly axis: "h" | "v";
  readonly at: number;
  readonly from: number;
  readonly to: number;
}

type FloatEditor =
  | { readonly kind: "label"; readonly atomId: string | null; readonly wx: number; readonly wy: number; readonly sx: number; readonly sy: number }
  | { readonly kind: "text"; readonly textId: string | null; readonly wx: number; readonly wy: number; readonly sx: number; readonly sy: number }
  | { readonly kind: "arrow"; readonly arrowId: string; readonly sx: number; readonly sy: number };

interface ContextMenuState {
  readonly kind: "atom" | "bond" | "arrow" | "empty";
  readonly targetId: string | null;
  readonly wx: number;
  readonly wy: number;
  readonly rawX: number;
  readonly rawY: number;
  readonly sx: number;
  readonly sy: number;
  readonly label?: string;
}

interface MechanismSnapTarget {
  readonly key: string;
  readonly kind: "lone_pair" | "radical" | "bond" | "atom";
  readonly id: string;
  readonly x: number;
  readonly y: number;
  readonly centerX: number;
  readonly centerY: number;
  readonly badge: string;
  readonly shortTag: string;
  readonly lonePairs: number;
  readonly radicalElectrons: number;
}

interface Press {
  mode: PressMode;
  pointerId: number;
  pointerType: string;
  startClientX: number;
  startClientY: number;
  startX: number;
  startY: number;
  curX: number;
  curY: number;
  hit: DecodedHitEntry | null;
  shift: boolean;
  alt: boolean;
  origCx: number;
  origCy: number;
  lasso: Array<[number, number]>;
  moveAtoms: Set<string>;
  duplicate: boolean;
  snapDx: number;
  snapDy: number;
  moveBox: { minX: number; minY: number; maxX: number; maxY: number } | null;
  targets: LayoutUnit[];
  guides: AlignGuide[];
  handle?: HandleDragKind;
  mechStartSnap?: MechanismSnapTarget | null;
  mechEndSnap?: MechanismSnapTarget | null;
}

interface PreviewState {
  key: string | null;
  data: EditPreview | null;
  offX: number;
  offY: number;
}

interface ScreenRect {
  readonly minX: number;
  readonly minY: number;
  readonly maxX: number;
  readonly maxY: number;
}

const CLICK_SLOP_PX = 4;
const HIT_TOL_PT = 2.6;
const ALIGN_SNAP_PT = 4;
const DEFAULT_ARROW_BONDS = 3;
const HANDLE_HIT_PX = 9;
const ROTATE_STEM_PX = 20;

const ARROW_KIND_LABEL: Record<ArrowKind, string> = {
  straight: "→",
  block_wide: "block",
  equilibrium: "⇌",
  retrosynthetic: "⇒ retro",
  curved_mechanism: "curved",
  curved_fishhook: "fishhook",
  curved_byproduct: "byproduct",
  resonance: "↔",
};

const TEXT_SUGGESTIONS = ["**3a**", "*hν*", "–CO_2", "{#2563eb|*this work*}", "R^1", "92%"];
const LABEL_SUGGESTIONS = ["OH", "NH2", "NHBoc", "CO2Me", "CF3", "Ph", "TMS", "NO2", "CHO", "COOH", "OMe", "Cl", "Br"];

const MINI_SWATCHES: ReadonlyArray<{ readonly hex: string; readonly name: string }> = [
  { hex: "", name: "Default" },
  { hex: "#c81e32", name: "Crimson" },
  { hex: "#2563eb", name: "Cobalt" },
  { hex: "#7c3aed", name: "Purple" },
  { hex: "#0f766e", name: "Teal" },
  { hex: "#10b981", name: "Mint" },
  { hex: "#d97706", name: "Amber" },
];

const CTX_ELEMENTS: ReadonlyArray<{ readonly el: string; readonly key: string }> = [
  { el: "C", key: "C" },
  { el: "N", key: "N" },
  { el: "O", key: "O" },
  { el: "S", key: "S" },
  { el: "P", key: "P" },
  { el: "F", key: "F" },
  { el: "Cl", key: "L" },
  { el: "Br", key: "B" },
  { el: "I", key: "I" },
];

const CTX_GROUPS = ["Me", "Et", "Ph", "Boc", "Bpin", "Fmoc", "N3"];

function drawRoundedRectPath(
  ctx: CanvasRenderingContext2D,
  x: number,
  y: number,
  w: number,
  h: number,
  r: number,
): void {
  const rad = Math.min(r, w * 0.5, h * 0.5);
  ctx.beginPath();
  ctx.moveTo(x + rad, y);
  ctx.arcTo(x + w, y, x + w, y + h, rad);
  ctx.arcTo(x + w, y + h, x, y + h, rad);
  ctx.arcTo(x, y + h, x, y, rad);
  ctx.arcTo(x, y, x + w, y, rad);
  ctx.closePath();
}

/**
 * Precomputes unit vectors pointing away from each atom's attached bonds (in display space, Y-down),
 * so predicted NMR shift badges never obscure bond lines or atom labels.
 */
function computeAtomOutwardVectors(
  cache: ReadOnlyHitCache,
  scene: DecodedDisplayScene | null,
): Map<string, { readonly ux: number; readonly uy: number }> {
  const sums = new Map<string, { sx: number; sy: number; refX: number; refY: number; count: number }>();
  for (const b of cache.allBonds()) {
    const dx = b.x2 - b.x1;
    const dy = b.y2 - b.y1;
    const len = Math.hypot(dx, dy);
    if (len < 1e-4) continue;
    const ux = dx / len;
    const uy = dy / len;

    const accA = sums.get(b.a);
    if (accA) {
      accA.sx += ux;
      accA.sy += uy;
      accA.count += 1;
    } else {
      sums.set(b.a, { sx: ux, sy: uy, refX: ux, refY: uy, count: 1 });
    }

    const accB = sums.get(b.b);
    if (accB) {
      accB.sx -= ux;
      accB.sy -= uy;
      accB.count += 1;
    } else {
      sums.set(b.b, { sx: -ux, sy: -uy, refX: -ux, refY: -uy, count: 1 });
    }
  }

  const sceneCx = scene ? 0.5 * (scene.boundsMinX + scene.boundsMaxX) : 0;
  const sceneCy = scene ? 0.5 * (scene.boundsMinY + scene.boundsMaxY) : 0;
  const out = new Map<string, { readonly ux: number; readonly uy: number }>();

  for (const a of cache.allAtoms()) {
    const acc = sums.get(a.id);
    if (!acc || acc.count === 0) {
      out.set(a.id, { ux: 0.7071, uy: -0.7071 });
      continue;
    }
    const mag = Math.hypot(acc.sx, acc.sy);
    if (mag >= 0.15) {
      out.set(a.id, { ux: -acc.sx / mag, uy: -acc.sy / mag });
    } else {
      // Nearly collinear or symmetric bonds: pick the perpendicular pointing away from scene center.
      let px = -acc.refY;
      let py = acc.refX;
      const toOutX = a.anchorX - sceneCx;
      const toOutY = a.anchorY - sceneCy;
      if (px * toOutX + py * toOutY < 0) {
        px = -px;
        py = -py;
      } else if (Math.abs(px * toOutX + py * toOutY) < 1e-3 && py > 0) {
        px = -px;
        py = -py;
      }
      const pLen = Math.hypot(px, py);
      out.set(a.id, pLen > 1e-4 ? { ux: px / pLen, uy: py / pLen } : { ux: 0.7071, uy: -0.7071 });
    }
  }
  return out;
}

function isAtomish(h: DecodedHitEntry | null): h is DecodedHitEntry & { readonly kind: "atom" | "superatom" } {
  return h !== null && (h.kind === "atom" || h.kind === "superatom");
}

function snapArrowEnd(p: { startX: number; startY: number; curX: number; curY: number }): {
  x: number;
  y: number;
  deg: number;
} {
  const dx = p.curX - p.startX;
  const dy = p.curY - p.startY;
  const len = Math.hypot(dx, dy);
  const step = (15 * Math.PI) / 180;
  const snapped = Math.round(Math.atan2(dy, dx) / step) * step;
  return {
    x: p.startX + Math.cos(snapped) * len,
    y: p.startY + Math.sin(snapped) * len,
    deg: Math.round((snapped * 180) / Math.PI),
  };
}

function displayAngleLabel(deg: number): string {
  let a = -deg;
  while (a <= -180) a += 360;
  while (a > 180) a -= 360;
  return `${Math.round(a)}°`;
}

function cssLuminance(css: string): number {
  const rgb = css.match(/rgba?\(\s*(\d+)\s*,\s*(\d+)\s*,\s*(\d+)/i);
  if (rgb) {
    return (0.2126 * Number(rgb[1]) + 0.7152 * Number(rgb[2]) + 0.0722 * Number(rgb[3])) / 255;
  }
  const hex = css.trim().match(/^#([0-9a-f]{6}|[0-9a-f]{3})$/i);
  if (hex) {
    const h = hex[1]!;
    const r = h.length === 3 ? parseInt(h[0]! + h[0]!, 16) : parseInt(h.slice(0, 2), 16);
    const g = h.length === 3 ? parseInt(h[1]! + h[1]!, 16) : parseInt(h.slice(2, 4), 16);
    const b = h.length === 3 ? parseInt(h[2]! + h[2]!, 16) : parseInt(h.slice(4, 6), 16);
    return (0.2126 * r + 0.7152 * g + 0.0722 * b) / 255;
  }
  return 0;
}

type WarningStyleSpec = {
  readonly stroke: string;
  readonly fill: string;
  readonly focusFill: string;
  readonly icon: string;
  readonly rank: number;
};

const WARNING_COLORS_LIGHT: Record<WarningSeverity, WarningStyleSpec> = {
  error: {
    stroke: "#b91c1c",
    fill: "rgba(185, 28, 28, 0.11)",
    focusFill: "rgba(185, 28, 28, 0.22)",
    icon: "✕",
    rank: 3,
  },
  warning: {
    stroke: "#b45309",
    fill: "rgba(180, 83, 9, 0.12)",
    focusFill: "rgba(180, 83, 9, 0.23)",
    icon: "⚠",
    rank: 2,
  },
  info: {
    stroke: "#2563eb",
    fill: "rgba(37, 99, 235, 0.09)",
    focusFill: "rgba(37, 99, 235, 0.19)",
    icon: "ℹ",
    rank: 1,
  },
};

const WARNING_COLORS_DARK: Record<WarningSeverity, WarningStyleSpec> = {
  error: {
    stroke: "#f87171",
    fill: "rgba(248, 113, 113, 0.16)",
    focusFill: "rgba(248, 113, 113, 0.28)",
    icon: "✕",
    rank: 3,
  },
  warning: {
    stroke: "#fbbf24",
    fill: "rgba(251, 191, 36, 0.16)",
    focusFill: "rgba(251, 191, 36, 0.28)",
    icon: "⚠",
    rank: 2,
  },
  info: {
    stroke: "#60a5fa",
    fill: "rgba(96, 165, 250, 0.16)",
    focusFill: "rgba(96, 165, 250, 0.28)",
    icon: "ℹ",
    rank: 1,
  },
};

function warningColorsFor(theme: ResolvedTheme): Record<WarningSeverity, WarningStyleSpec> {
  return theme === "dark" ? WARNING_COLORS_DARK : WARNING_COLORS_LIGHT;
}

const WARNING_COLORS = WARNING_COLORS_LIGHT;

function findWarningForHit(
  hit: DecodedHitEntry | null,
  warnings: readonly StructureWarningDto[],
  cache: ReadOnlyHitCache,
): StructureWarningDto | null {
  if (!hit || warnings.length === 0) return null;
  let best: StructureWarningDto | null = null;
  const atomId = isAtomish(hit) ? cache.atomIdFor(hit.id) : null;
  const bondId = hit.kind === "bond" ? hit.id : null;
  if (!atomId && !bondId) return null;
  for (let i = 0; i < warnings.length; i++) {
    const w = warnings[i]!;
    const matches =
      (atomId !== null && w.atom_ids.includes(atomId)) ||
      (bondId !== null && w.bond_ids.includes(bondId));
    if (!matches) continue;
    if (!best || WARNING_COLORS[w.severity].rank > WARNING_COLORS[best.severity].rank) {
      best = w;
    }
  }
  return best;
}

function resolveWarningDisplayPoint(
  w: StructureWarningDto,
  cache: ReadOnlyHitCache,
  scene: DecodedDisplayScene | null,
): { x: number; y: number } {
  let sx = 0;
  let sy = 0;
  let count = 0;
  for (const aid of w.atom_ids) {
    const a = cache.atom(aid);
    if (a) {
      sx += a.anchorX;
      sy += a.anchorY;
      count += 1;
    }
  }
  if (count > 0) return { x: sx / count, y: sy / count };
  for (const bid of w.bond_ids) {
    const b = cache.bond(bid);
    if (b) {
      sx += 0.5 * (b.x1 + b.x2);
      sy += 0.5 * (b.y1 + b.y2);
      count += 1;
    }
  }
  if (count > 0) return { x: sx / count, y: sy / count };
  if (scene) {
    const cy = 0.5 * (scene.boundsMinY + scene.boundsMaxY);
    if (Math.abs(-w.y_pt - cy) < Math.abs(w.y_pt - cy)) {
      return { x: w.x_pt, y: -w.y_pt };
    }
  }
  return { x: w.x_pt, y: w.y_pt };
}

interface SceneAtomExtended {
  readonly cip?: string | null;
  readonly atom_number?: string | number | null;
  readonly atomNumber?: string | number | null;
  readonly formal_charge?: number | null;
  readonly implicit_h?: number | null;
  readonly explicit_h?: number | null;
}

interface SceneBondExtended {
  readonly cip?: string | null;
}

function formatCipBadge(raw: string | null | undefined): string | null {
  if (!raw) return null;
  const trimmed = raw.trim();
  if (!trimmed) return null;
  if (trimmed.startsWith("(") && trimmed.endsWith(")")) return trimmed;
  return `(${trimmed})`;
}

function formatAtomNumber(raw: string | number | null | undefined): string | null {
  if (raw === null || raw === undefined) return null;
  const trimmed = String(raw).trim();
  return trimmed.length > 0 ? trimmed : null;
}

function readAtomCipAndNumber(
  atomId: string,
  sceneJson: SceneJson | null,
): { readonly symbol: string; readonly cip: string | null; readonly atomNumber: string | null } {
  const atom = sceneJson?.atoms?.find((a) => a.id === atomId);
  const ext = atom as (typeof atom & SceneAtomExtended) | undefined;
  const symbol = atom?.label_override || atom?.element || "C";
  const cip = formatCipBadge(ext?.cip);
  const atomNumber = formatAtomNumber(ext?.atom_number ?? ext?.atomNumber);
  return { symbol, cip, atomNumber };
}

function readBondCip(bondId: string, sceneJson: SceneJson | null): string | null {
  const bond = sceneJson?.bonds?.find((b) => b.id === bondId);
  const ext = bond as (typeof bond & SceneBondExtended) | undefined;
  return formatCipBadge(ext?.cip);
}

function resolveCorrelationAtom(
  numericId: number,
  cache: ReadOnlyHitCache,
  _sceneJson: SceneJson | null,
): DecodedHitEntry | undefined {
  if (!Number.isFinite(numericId)) return undefined;
  const byPrefixed = cache.atom(`a_${numericId}`);
  if (byPrefixed) return byPrefixed;
  const byBare = cache.atom(String(numericId));
  if (byBare) return byBare;
  return undefined;
}

const CORRELATION_ARC_DEFAULTS: Record<
  CorrelationArcKind,
  { readonly color: string; readonly lineWidth: number; readonly dashed: boolean; readonly heads: "none" | "end" | "both" }
> = {
  HMBC: { color: "#0072B2", lineWidth: 1.75, dashed: false, heads: "end" },
  COSY: { color: "#D55E00", lineWidth: 2.75, dashed: false, heads: "none" },
  NOESY: { color: "#009E73", lineWidth: 1.75, dashed: true, heads: "both" },
  ROESY: { color: "#009E73", lineWidth: 1.75, dashed: true, heads: "both" },
  HSQC: { color: "#CC79A7", lineWidth: 1.65, dashed: true, heads: "end" },
};

function drawPublicationArrowhead(
  ctx: CanvasRenderingContext2D,
  tipX: number,
  tipY: number,
  angleRad: number,
  lengthPx = 8.5,
  halfWidthPx = 3.4,
): void {
  const cos = Math.cos(angleRad);
  const sin = Math.sin(angleRad);
  const bx = tipX - cos * lengthPx;
  const by = tipY - sin * lengthPx;
  const nx = -sin * halfWidthPx;
  const ny = cos * halfWidthPx;
  const notchX = tipX - cos * (lengthPx * 0.78);
  const notchY = tipY - sin * (lengthPx * 0.78);
  ctx.beginPath();
  ctx.moveTo(tipX, tipY);
  ctx.lineTo(bx + nx, by + ny);
  ctx.lineTo(notchX, notchY);
  ctx.lineTo(bx - nx, by - ny);
  ctx.closePath();
  ctx.fill();
}

function mainGroupValenceElectrons(element: string): number | null {
  switch (element) {
    case "H":
    case "D":
    case "T":
    case "Li":
    case "Na":
    case "K":
      return 1;
    case "Be":
    case "Mg":
    case "Ca":
      return 2;
    case "B":
    case "Al":
      return 3;
    case "C":
    case "Si":
    case "Ge":
      return 4;
    case "N":
    case "P":
    case "As":
      return 5;
    case "O":
    case "S":
    case "Se":
      return 6;
    case "F":
    case "Cl":
    case "Br":
    case "I":
      return 7;
    default:
      return null;
  }
}

function bondOrderNumeric(order?: string): number {
  switch ((order ?? "single").toLowerCase()) {
    case "double":
      return 2;
    case "triple":
      return 3;
    case "quadruple":
      return 4;
    case "aromatic":
      return 1.5;
    default:
      return 1;
  }
}

function inferredImplicitHydrogens(element: string, bondOrderSum: number, formalCharge: number, radicals: number): number {
  const used = Math.ceil(bondOrderSum) + radicals;
  switch (element) {
    case "C":
    case "Si":
      return Math.max(0, Math.max(0, 4 - Math.abs(formalCharge)) - used);
    case "B":
      return Math.max(0, Math.max(0, 3 - formalCharge) - used);
    case "N":
      return Math.max(0, Math.max(0, 3 + formalCharge) - used);
    case "P": {
      const allowed = formalCharge === 0 ? [3, 5] : formalCharge === 1 ? [4] : formalCharge === -1 ? [2] : [];
      const target = allowed.find((v) => v >= used);
      return target !== undefined ? target - used : 0;
    }
    case "O":
      return Math.max(0, Math.max(0, 2 + formalCharge) - used);
    case "S":
    case "Se": {
      const allowed = formalCharge === 0 ? [2, 4, 6] : formalCharge === 1 ? [3, 5] : formalCharge === -1 ? [1] : [];
      const target = allowed.find((v) => v >= used);
      return target !== undefined ? target - used : 0;
    }
    case "F":
    case "Cl":
    case "Br":
    case "I":
      return formalCharge === 0 ? Math.max(0, 1 - used) : formalCharge === 1 ? Math.max(0, 2 - used) : 0;
    default:
      return 0;
  }
}

function inferAtomElectrons(
  atomId: string,
  sceneJson: SceneJson | null,
  cache: ReadOnlyHitCache,
): { readonly element: string; readonly lonePairs: number; readonly radicalElectrons: number } {
  const atom = sceneJson?.atoms?.find((a) => a.id === atomId);
  const ext = atom as (typeof atom & SceneAtomExtended) | undefined;
  const element = (atom?.element || "C").trim();
  const radicalElectrons = atom?.radical_electrons ?? 0;
  const formalCharge = ext?.formal_charge ?? 0;
  const valence = mainGroupValenceElectrons(element);
  if (valence === null) {
    return { element, lonePairs: 0, radicalElectrons };
  }

  let bondOrderSum = 0;
  if (sceneJson?.bonds) {
    for (let i = 0; i < sceneJson.bonds.length; i++) {
      const b = sceneJson.bonds[i]!;
      if (b.begin === atomId || b.end === atomId) {
        bondOrderSum += bondOrderNumeric(b.order);
      }
    }
  } else {
    for (const b of cache.allBonds()) {
      if (b.a === atomId || b.b === atomId) bondOrderSum += 1;
    }
  }

  const explicitH = ext?.explicit_h ?? 0;
  const implicitH = ext?.implicit_h ?? 0;
  const attachedH =
    explicitH > 0 || implicitH > 0
      ? explicitH + implicitH
      : inferredImplicitHydrogens(element, bondOrderSum, formalCharge, radicalElectrons);
  const nonBonding = valence - formalCharge - Math.round(bondOrderSum) - attachedH - radicalElectrons;
  const lonePairs = Math.max(0, Math.floor(nonBonding / 2));
  return { element, lonePairs, radicalElectrons };
}

function findMechanismSnapTargets(
  worldX: number,
  worldY: number,
  role: "source" | "sink",
  excludeKey: string | null,
  isFishhook: boolean,
  cache: ReadOnlyHitCache,
  sceneJson: SceneJson | null,
  outwardVectors: ReadonlyMap<string, { readonly ux: number; readonly uy: number }>,
  snapRadiusPt = 7.8,
  nearbyRadiusPt = 34,
): { readonly active: MechanismSnapTarget | null; readonly nearby: readonly MechanismSnapTarget[] } {
  const nearby: MechanismSnapTarget[] = [];
  let active: MechanismSnapTarget | null = null;
  let bestScore = Infinity;

  const bondOrderMap = new Map<string, string>();
  if (sceneJson?.bonds) {
    for (let i = 0; i < sceneJson.bonds.length; i++) {
      const b = sceneJson.bonds[i]!;
      bondOrderMap.set(b.id, b.order);
    }
  }

  // Atoms & atom lone-pair / radical sites
  for (const a of cache.allAtoms()) {
    const dCenter = Math.hypot(worldX - a.anchorX, worldY - a.anchorY);
    if (dCenter > nearbyRadiusPt) continue;
    const info = inferAtomElectrons(a.id, sceneJson, cache);
    const dir = outwardVectors.get(a.id) ?? { ux: 0.7071, uy: -0.7071 };

    let kind: MechanismSnapTarget["kind"] = "atom";
    let anchorX = a.anchorX;
    let anchorY = a.anchorY;
    let badge = `${info.element} atom`;
    let shortTag = info.element;

    if (role === "source") {
      if (info.radicalElectrons > 0 && (isFishhook || info.lonePairs === 0)) {
        kind = "radical";
        anchorX = a.anchorX + dir.ux * 2.4;
        anchorY = a.anchorY + dir.uy * 2.4;
        badge = `Rad · ${info.element}`;
        shortTag = "Rad";
      } else if (info.lonePairs > 0) {
        kind = "lone_pair";
        anchorX = a.anchorX + dir.ux * 2.6;
        anchorY = a.anchorY + dir.uy * 2.6;
        badge = `LP · ${info.element}`;
        shortTag = "LP";
      }
    }

    const key = `atom:${a.id}`;
    if (key === excludeKey) continue;

    const target: MechanismSnapTarget = {
      key,
      kind,
      id: a.id,
      x: anchorX,
      y: anchorY,
      centerX: a.anchorX,
      centerY: a.anchorY,
      badge,
      shortTag,
      lonePairs: info.lonePairs,
      radicalElectrons: info.radicalElectrons,
    };

    // Only clutter nearby preview rings with strong electron sources when role === "source"
    if (role === "sink" || kind === "lone_pair" || kind === "radical" || dCenter <= snapRadiusPt * 1.4) {
      nearby.push(target);
    }

    const dSnap = Math.min(dCenter, Math.hypot(worldX - anchorX, worldY - anchorY));
    if (dSnap <= snapRadiusPt) {
      // Slight preference for lone pairs / radicals as electron sources
      const bias = role === "source" && (kind === "lone_pair" || kind === "radical") ? -0.9 : 0;
      const score = dSnap + bias;
      if (score < bestScore) {
        bestScore = score;
        active = target;
      }
    }
  }

  // Covalent bonds (midpoint targets)
  for (const b of cache.allBonds()) {
    const mx = 0.5 * (b.x1 + b.x2);
    const my = 0.5 * (b.y1 + b.y2);
    const dMid = Math.hypot(worldX - mx, worldY - my);
    if (dMid > nearbyRadiusPt) continue;
    const key = `bond:${b.id}`;
    if (key === excludeKey) continue;
    const rawOrder = (bondOrderMap.get(b.id) ?? "single").toLowerCase();
    const isPi = rawOrder === "double" || rawOrder === "triple" || rawOrder === "aromatic";

    const target: MechanismSnapTarget = {
      key,
      kind: "bond",
      id: b.id,
      x: mx,
      y: my,
      centerX: mx,
      centerY: my,
      badge: isPi ? "π bond" : "Bond",
      shortTag: isPi ? "π" : "Bond",
      lonePairs: 0,
      radicalElectrons: 0,
    };
    nearby.push(target);

    if (dMid <= snapRadiusPt) {
      const bias = role === "source" && isPi ? -0.5 : 0;
      const score = dMid + bias;
      if (score < bestScore) {
        bestScore = score;
        active = target;
      }
    }
  }

  return { active, nearby };
}

/** Human-readable chemistry description for StatusBar & delayed hover chip (never raw internal IDs). */
function describeHoverEntry(
  hit: DecodedHitEntry | null,
  sceneJson: SceneJson | null,
  cache?: ReadOnlyHitCache,
  opts?: { readonly showCip?: boolean; readonly showAtomNumbers?: boolean },
): { status: string | null; chip: string | null } {
  if (!hit) return { status: null, chip: null };
  const includeCip = opts?.showCip !== false;
  const includeNum = opts?.showAtomNumbers !== false;
  if (hit.kind === "atom" || hit.kind === "superatom") {
    const resolvedId = cache ? cache.atomIdFor(hit.id) : hit.id;
    const info = readAtomCipAndNumber(resolvedId, sceneJson);
    const parts = [info.symbol];
    if (includeNum && info.atomNumber) parts.push(`#${info.atomNumber}`);
    if (includeCip && info.cip) parts.push(info.cip);
    const head = parts.join(" ");
    return {
      status: `${head} · press N S F Cl Br · 3–6 ring · ↩ label`,
      chip: `${head} · N O S F · 3–6 · ↩`,
    };
  }
  if (hit.kind === "bond") {
    const bond = sceneJson?.bonds?.find((b) => b.id === hit.id);
    const ord = bond?.order ? bond.order.charAt(0).toUpperCase() + bond.order.slice(1) : "Single";
    const bondCip = includeCip ? readBondCip(hit.id, sceneJson) : null;
    const head = bondCip ? `${ord} bond ${bondCip}` : `${ord} bond`;
    const chipHead = bondCip ? `${ord} ${bondCip}` : ord;
    return {
      status: `${head} · 1/2/3 · W/H wedge · a/z fuse`,
      chip: `${chipHead} · 1/2/3 · W/H · a`,
    };
  }
  if (hit.kind === "arrow") {
    return { status: "Reaction arrow · drag endpoints · double-click conditions", chip: null };
  }
  if (hit.kind === "textbox") {
    return { status: "Text caption · double-click to edit", chip: null };
  }
  if (hit.kind === "shape") {
    return { status: "Frame · drag handles to resize", chip: null };
  }
  if (hit.kind === "stamp") {
    return { status: "Chemistry stamp · drag corner to scale", chip: null };
  }
  return { status: null, chip: null };
}

export const DrawCanvas = forwardRef<DrawCanvasHandle, DrawCanvasProps>(function DrawCanvas(
  {
    scene,
    activeStyleId,
    activeTool,
    bondPreset,
    ringKind,
    arrowKind,
    shapeTool,
    stampKind,
    sceneJson,
    printPreviewLock,
    spacePanHeld,
    theme,
    onEdit,
    onAction,
    onSelectionChange,
    onHint,
    onSpacePanUsed,
    onSmartPaste,
    onOpenSmilesInsert,
    onAlign,
    onDuplicate,
    onDeleteSelection,
    onStyle,
    onHoverChange,
    onTelemetry,
    readOnly = false,
    highlightedAtomIds,
    assignedAtomIds,
    armedHint,
    onAtomClick,
    onAtomHover,
    warnings = [],
    showWarnings = true,
    focusedWarningId = null,
    predictedShiftLabels,
    showPredictedShiftBadges = false,
    highlightedPredictedAtomId = null,
    correlationArcs,
    showCipLabels,
    showAtomNumbers,
    enableMechanismSnap = true,
    onCommitHoverAbbrev,
    onDrawAction,
    onFindReactionConditions,
    onCheckCompoundNovelty,
  },
  ref,
) {
  const containerRef = useRef<HTMLDivElement | null>(null);
  const canvasRef = useRef<HTMLCanvasElement | null>(null);
  const cachedRectRef = useRef<{ left: number; top: number; width: number; height: number }>({
    left: 0,
    top: 0,
    width: 800,
    height: 600,
  });

  const layer0CanvasRef = useRef<HTMLCanvasElement | null>(null);
  const layer0DirtyRef = useRef<boolean>(true);

  const schedulerRef = useRef<DemandScheduler | null>(null);
  const hitCacheRef = useRef<ReadOnlyHitCache>(new ReadOnlyHitCache());
  const sceneRef = useRef<DecodedDisplayScene | null>(scene);
  const styleIdRef = useRef<StyleSheetId>(activeStyleId);
  const toolRef = useRef<DrawToolId>(activeTool);
  const presetRef = useRef<BondPreset>(bondPreset);
  const ringRef = useRef<RingKind>(ringKind);
  const arrowKindRef = useRef<ArrowKind>(arrowKind);
  const shapeToolRef = useRef<ShapeTool>(shapeTool);
  const stampKindRef = useRef<StampKind>(stampKind);
  const sceneJsonRef = useRef<SceneJson | null>(sceneJson);
  sceneJsonRef.current = sceneJson;
  const printLockRef = useRef<boolean>(printPreviewLock);
  const spacePanRef = useRef<boolean>(spacePanHeld);
  const themeRef = useRef<ResolvedTheme>(theme);
  const readOnlyRef = useRef<boolean>(readOnly);
  readOnlyRef.current = readOnly;
  const highlightedAtomsRef = useRef<ReadonlySet<string> | undefined>(highlightedAtomIds);
  highlightedAtomsRef.current = highlightedAtomIds;
  const assignedAtomsRef = useRef<ReadonlySet<string> | undefined>(assignedAtomIds);
  assignedAtomsRef.current = assignedAtomIds;
  const warningsRef = useRef<readonly StructureWarningDto[]>(warnings);
  warningsRef.current = warnings;
  const showWarningsRef = useRef<boolean>(showWarnings);
  showWarningsRef.current = showWarnings;
  const focusedWarningIdRef = useRef<string | null>(focusedWarningId);
  focusedWarningIdRef.current = focusedWarningId;
  const predictedShiftLabelsRef = useRef<ReadonlyMap<string, string> | undefined>(predictedShiftLabels);
  predictedShiftLabelsRef.current = predictedShiftLabels;
  const showPredictedShiftBadgesRef = useRef<boolean>(showPredictedShiftBadges);
  showPredictedShiftBadgesRef.current = showPredictedShiftBadges;
  const highlightedPredictedAtomIdRef = useRef<string | null>(highlightedPredictedAtomId);
  highlightedPredictedAtomIdRef.current = highlightedPredictedAtomId;
  const correlationArcsRef = useRef<readonly CorrelationArc[] | undefined>(correlationArcs);
  correlationArcsRef.current = correlationArcs;
  const showCipLabelsRef = useRef<boolean | undefined>(showCipLabels);
  showCipLabelsRef.current = showCipLabels;
  const showAtomNumbersRef = useRef<boolean | undefined>(showAtomNumbers);
  showAtomNumbersRef.current = showAtomNumbers;
  const enableMechanismSnapRef = useRef<boolean>(enableMechanismSnap);
  enableMechanismSnapRef.current = enableMechanismSnap;
  const atomOutwardVectorsRef = useRef<Map<string, { readonly ux: number; readonly uy: number }>>(new Map());

  const cameraRef = useRef<Camera>({ cx: 22, cy: 0, pxPerPt: BASE_PX_PER_PT });
  const cameraFittedRef = useRef<boolean>(false);
  const hoveredRef = useRef<DecodedHitEntry | null>(null);
  const lastWorldRef = useRef<{ x: number; y: number } | null>(null);
  const pressRef = useRef<Press | null>(null);
  const activeTouchesRef = useRef<Map<number, { x: number; y: number }>>(new Map());
  const activePenIdRef = useRef<number | null>(null);
  const lastPenActiveMsRef = useRef<number>(0);
  const zoomHudRef = useRef<HTMLDivElement | null>(null);
  const snapGuideRef = useRef<SnapGuideResult | null>(null);
  const chainBadgeRef = useRef<{ x: number; y: number; text: string } | null>(null);
  const selectionRef = useRef<SelSets>(emptySets());
  const flashRef = useRef<{ id: string; until: number } | null>(null);
  const flashTimerRef = useRef<number | null>(null);

  const previewRef = useRef<PreviewState>({ key: null, data: null, offX: 0, offY: 0 });
  const wantedPreviewRef = useRef<{ key: string; offX: number; offY: number } | null>(null);
  const pendingPreviewRef = useRef<{ key: string; op: DrawOp } | null>(null);
  const previewInFlightRef = useRef<boolean>(false);
  const refreshHoverRef = useRef<() => void>(() => {});
  const hoverChipTimerRef = useRef<number | null>(null);

  const [editor, setEditor] = useState<FloatEditor | null>(null);
  const editorOpenRef = useRef<boolean>(false);
  editorOpenRef.current = editor !== null;
  const [labelDraft, setLabelDraft] = useState<string>("");
  const [belowDraft, setBelowDraft] = useState<string>("");
  const labelCancelledRef = useRef<boolean>(false);
  /** The open editor until something commits or closes it, so one draft can never commit twice. */
  const editorRef = useRef<FloatEditor | null>(null);
  editorRef.current = editor;
  /** What the open editor started with, to tell typed text from an untouched editor. */
  const openedDraftRef = useRef<{ readonly label: string; readonly below: string }>({ label: "", below: "" });

  const [zoomPct, setZoomPctState] = useState<number>(100);
  const [zoomMenuOpen, setZoomMenuOpen] = useState<boolean>(false);
  const [miniPopover, setMiniPopover] = useState<"none" | "color" | "badge" | "align">("none");
  const [selectionBoxScreen, setSelectionBoxScreen] = useState<ScreenRect | null>(null);
  const [isDraggingOverlay, setIsDraggingOverlay] = useState<boolean>(false);
  const [flipBowPos, setFlipBowPos] = useState<{ id: string; x: number; y: number } | null>(null);
  const [ctxMenu, setCtxMenu] = useState<ContextMenuState | null>(null);
  const ctxMenuOpenRef = useRef<boolean>(false);
  ctxMenuOpenRef.current = ctxMenu !== null;
  const [hoverChip, setHoverChip] = useState<{ text: string; severity?: WarningSeverity; x: number; y: number } | null>(null);
  const [hoverAbbrevState, setHoverAbbrevState] = useState<{
    readonly atomId: string;
    readonly raw: string;
    readonly preview: string;
    readonly wx: number;
    readonly wy: number;
    readonly sx: number;
    readonly sy: number;
  } | null>(null);
  const hoverAbbrevRef = useRef<{
    atomId: string;
    raw: string;
    wx: number;
    wy: number;
    sx: number;
    sy: number;
  } | null>(null);
  const hoverAbbrevTimerRef = useRef<number | null>(null);
  const [atomPropsPopover, setAtomPropsPopover] = useState<{
    readonly atomId: string;
    readonly label: string;
    readonly charge: number;
    readonly wx: number;
    readonly wy: number;
    readonly sx: number;
    readonly sy: number;
  } | null>(null);
  const atomPropsPopoverRef = useRef<HTMLDivElement | null>(null);
  const miniBarRef = useRef<HTMLDivElement | null>(null);
  const ctxMenuRef = useRef<HTMLDivElement | null>(null);
  const [miniBarSize, setMiniBarSize] = useState<{ width: number; height: number }>({ width: 0, height: 0 });

  const callbacksRef = useRef({
    onHoverChange,
    onTelemetry,
    onEdit,
    onAction,
    onSelectionChange,
    onHint,
    onSpacePanUsed,
    onSmartPaste,
    onOpenSmilesInsert,
    onAlign,
    onDuplicate,
    onDeleteSelection,
    onStyle,
    onAtomClick,
    onAtomHover,
    onCommitHoverAbbrev,
    onDrawAction,
  });
  callbacksRef.current = {
    onHoverChange,
    onTelemetry,
    onEdit,
    onAction,
    onSelectionChange,
    onHint,
    onSpacePanUsed,
    onSmartPaste,
    onOpenSmilesInsert,
    onAlign,
    onDuplicate,
    onDeleteSelection,
    onStyle,
    onAtomClick,
    onAtomHover,
    onCommitHoverAbbrev,
    onDrawAction,
  };

  const markDirty = (): void => schedulerRef.current?.markDirty();

  const syncZoomDisplay = (): void => {
    const pct = Math.max(10, Math.round((cameraRef.current.pxPerPt / BASE_PX_PER_PT) * 100));
    setZoomPctState((prev) => (prev === pct ? prev : pct));
  };

  const computeSelectionWorldBox = (sel: SelSets): ScreenRect | null => {
    const cache = hitCacheRef.current;
    let minX = Infinity;
    let minY = Infinity;
    let maxX = -Infinity;
    let maxY = -Infinity;
    const grow = (x0: number, y0: number, x1: number, y1: number): void => {
      if (x0 < minX) minX = x0;
      if (y0 < minY) minY = y0;
      if (x1 > maxX) maxX = x1;
      if (y1 > maxY) maxY = y1;
    };
    for (const id of sel.atoms) {
      const a = cache.atom(id);
      if (a) grow(a.anchorX - 4, a.anchorY - 4, a.anchorX + 4, a.anchorY + 4);
    }
    for (const id of sel.bonds) {
      const b = cache.bond(id);
      if (b) grow(Math.min(b.x1, b.x2), Math.min(b.y1, b.y2), Math.max(b.x1, b.x2), Math.max(b.y1, b.y2));
    }
    for (const key of ["arrows", "texts", "shapes", "stamps"] as const) {
      for (const id of sel[key]) {
        const o = cache.object(id);
        if (o) grow(o.minX, o.minY, o.maxX, o.maxY);
      }
    }
    return Number.isFinite(minX) ? { minX, minY, maxX, maxY } : null;
  };

  const worldToLocalPx = (wx: number, wy: number): [number, number] => {
    const rect = cachedRectRef.current;
    const cam = cameraRef.current;
    return [rect.width * 0.5 + (wx - cam.cx) * cam.pxPerPt, rect.height * 0.5 + (wy - cam.cy) * cam.pxPerPt];
  };

  const syncSelectionOverlay = (): void => {
    if (readOnlyRef.current) {
      setSelectionBoxScreen(null);
      setFlipBowPos(null);
      return;
    }
    const sel = selectionRef.current;
    const wbox = computeSelectionWorldBox(sel);
    if (!wbox || setsSize(sel) === 0) {
      setSelectionBoxScreen(null);
      setFlipBowPos(null);
      setMiniPopover("none");
      return;
    }
    const [x1, y1] = worldToLocalPx(wbox.minX, wbox.minY);
    const [x2, y2] = worldToLocalPx(wbox.maxX, wbox.maxY);
    setSelectionBoxScreen({
      minX: Math.min(x1, x2),
      minY: Math.min(y1, y2),
      maxX: Math.max(x1, x2),
      maxY: Math.max(y1, y2),
    });

    // If a single curved arrow is selected, position the Flip Bow badge near its control point.
    if (
      sel.arrows.size === 1 &&
      sel.atoms.size === 0 &&
      sel.bonds.size === 0 &&
      sel.texts.size === 0 &&
      sel.shapes.size === 0 &&
      sel.stamps.size === 0
    ) {
      const aid = [...sel.arrows][0]!;
      const curve = hitCacheRef.current.arrowCurve(aid);
      if (curve && curve.curved) {
        const [bx, by] = worldToLocalPx(curve.cx, curve.cy);
        setFlipBowPos({ id: aid, x: bx, y: by - 22 });
      } else {
        setFlipBowPos(null);
      }
    } else {
      setFlipBowPos(null);
    }
  };

  const emitSelection = (): void => {
    callbacksRef.current.onSelectionChange(setsToSelection(selectionRef.current));
    syncSelectionOverlay();
    markDirty();
  };

  const fitBounds = (minX: number, minY: number, maxX: number, maxY: number): void => {
    const domRect = containerRef.current?.getBoundingClientRect();
    if (domRect && domRect.width > 10 && domRect.height > 10) {
      cachedRectRef.current = { left: domRect.left, top: domRect.top, width: domRect.width, height: domRect.height };
    }
    const rect = cachedRectRef.current;
    const w = Math.max(120, rect.width || containerRef.current?.clientWidth || 800);
    const h = Math.max(120, rect.height || containerRef.current?.clientHeight || 600);
    const bw = Math.max(28, maxX - minX);
    const bh = Math.max(28, maxY - minY);
    const pad = readOnlyRef.current ? 34 : 42;
    const pxPerPt = Math.max(0.8, Math.min(24, Math.min(w / (bw + pad), h / (bh + pad))));
    cameraRef.current = {
      cx: 0.5 * (minX + maxX),
      cy: 0.5 * (minY + maxY),
      pxPerPt,
    };
    cameraFittedRef.current = true;
    layer0DirtyRef.current = true;
    syncZoomDisplay();
    syncSelectionOverlay();
    markDirty();
  };

  const setZoomFactor = (nextPxPerPt: number): void => {
    cameraRef.current.pxPerPt = Math.max(0.8, Math.min(24, nextPxPerPt));
    layer0DirtyRef.current = true;
    syncZoomDisplay();
    syncSelectionOverlay();
    markDirty();
  };

  const panToWarningIfOffCenter = (w: StructureWarningDto): void => {
    const pt = resolveWarningDisplayPoint(w, hitCacheRef.current, sceneRef.current);
    const rect = cachedRectRef.current;
    const [sx, sy] = worldToLocalPx(pt.x, pt.y);
    const marginX = rect.width * 0.2;
    const marginY = rect.height * 0.2;
    const offCenter =
      rect.width > 0 &&
      rect.height > 0 &&
      (sx < marginX || sx > rect.width - marginX || sy < marginY || sy > rect.height - marginY);
    if (offCenter) {
      cameraRef.current.cx = pt.x;
      cameraRef.current.cy = pt.y;
      layer0DirtyRef.current = true;
      syncSelectionOverlay();
    }
    markDirty();
  };

  const beginDraft = (label: string, below = ""): void => {
    labelCancelledRef.current = false;
    openedDraftRef.current = { label, below };
    setLabelDraft(label);
    setBelowDraft(below);
  };

  const openEditorAt = (atomId: string | null, wx: number, wy: number): void => {
    const [sx, sy] = worldToLocalPx(wx, wy);
    beginDraft("");
    setEditor({ kind: "label", atomId, wx, wy, sx, sy });
  };

  const openTextEditorAt = (textId: string | null, wx: number, wy: number): void => {
    const [sx, sy] = worldToLocalPx(wx, wy);
    const existing = textId ? sceneJsonRef.current?.text_boxes?.find((t) => t.id === textId) : undefined;
    beginDraft(existing ? richTextToMarkup(existing.content) : "");
    setEditor({ kind: "text", textId, wx, wy, sx, sy });
  };

  const openArrowEditor = (arrowId: string): void => {
    const hit = hitCacheRef.current.object(arrowId);
    if (!hit) return;
    const [sx, sy] = worldToLocalPx(0.5 * (hit.anchorX + hit.auxX), 0.5 * (hit.anchorY + hit.auxY));
    const arrow = sceneJsonRef.current?.arrows?.find((a) => a.id === arrowId);
    beginDraft(richTextToMarkup(arrow?.above_label), richTextToMarkup(arrow?.below_label));
    setEditor({ kind: "arrow", arrowId, sx, sy });
  };
  const openArrowEditorRef = useRef(openArrowEditor);
  openArrowEditorRef.current = openArrowEditor;
  const openTextEditorRef = useRef(openTextEditorAt);
  openTextEditorRef.current = openTextEditorAt;

  const triggerFlash = (id: string): void => {
    flashRef.current = { id, until: performance.now() + 280 };
    markDirty();
    if (flashTimerRef.current !== null) window.clearTimeout(flashTimerRef.current);
    flashTimerRef.current = window.setTimeout(() => {
      flashRef.current = null;
      flashTimerRef.current = null;
      markDirty();
    }, 290);
  };

  useImperativeHandle(ref, () => ({
    openLabelEditor: (targetId: string) => {
      const atom = hitCacheRef.current.atom(targetId);
      if (atom) openEditorAt(hitCacheRef.current.atomIdFor(targetId), atom.anchorX, atom.anchorY);
    },
    commitDraft: async () => {
      const ed = editorRef.current;
      const opened = openedDraftRef.current;
      if (!ed || (labelDraft === opened.label && belowDraft === opened.below)) return true;
      if (await commitEditor(labelDraft, belowDraft)) return true;
      setEditor(ed);
      return false;
    },
    selectAll: () => {
      const cache = hitCacheRef.current;
      const sets = emptySets();
      for (const a of cache.allAtoms()) sets.atoms.add(a.id);
      for (const b of cache.allBonds()) sets.bonds.add(b.id);
      for (const o of cache.allObjects()) {
        if (isSchemeHitKind(o.kind)) sets[OBJECT_SET[o.kind]].add(o.id);
      }
      selectionRef.current = sets;
      emitSelection();
    },
    clearSelection: () => {
      selectionRef.current = emptySets();
      emitSelection();
    },
    getSelection: () => setsToSelection(selectionRef.current),
    setSelection: (sel: DrawSelection) => {
      selectionRef.current = selectionToSets(sel);
      emitSelection();
    },
    fitCamera: () => {
      const cur = sceneRef.current;
      if (cur && cur.hitEntries.length > 0) {
        fitBounds(cur.boundsMinX, cur.boundsMinY, cur.boundsMaxX, cur.boundsMaxY);
      } else {
        cameraRef.current = { cx: 0, cy: 0, pxPerPt: BASE_PX_PER_PT };
        layer0DirtyRef.current = true;
        syncZoomDisplay();
        markDirty();
      }
    },
    fitSelection: () => {
      const wbox = computeSelectionWorldBox(selectionRef.current);
      if (wbox) {
        fitBounds(wbox.minX, wbox.minY, wbox.maxX, wbox.maxY);
      } else {
        const cur = sceneRef.current;
        if (cur && cur.hitEntries.length > 0) {
          fitBounds(cur.boundsMinX, cur.boundsMinY, cur.boundsMaxX, cur.boundsMaxY);
        }
      }
    },
    zoomIn: () => setZoomFactor(cameraRef.current.pxPerPt * 1.25),
    zoomOut: () => setZoomFactor(cameraRef.current.pxPerPt / 1.25),
    zoom100: () => setZoomFactor(BASE_PX_PER_PT),
    setZoomPct: (pct: number) => setZoomFactor((BASE_PX_PER_PT * pct) / 100),
    getZoomPct: () => Math.round((cameraRef.current.pxPerPt / BASE_PX_PER_PT) * 100),
    flashEntity: (id: string) => {
      triggerFlash(id);
    },
    focusWarning: (warning: StructureWarningDto) => {
      panToWarningIfOffCenter(warning);
    },
  }));

  useEffect(() => {
    setEditor(null);
    sceneRef.current = scene;
    const cache = hitCacheRef.current;
    if (scene) {
      cache.load(scene.hitEntries);
      cache.loadArrowCurves(sceneJsonRef.current);
      atomOutwardVectorsRef.current = computeAtomOutwardVectors(cache, scene);
      const sel = selectionRef.current;
      const live = (ids: Set<string>): Set<string> => new Set([...ids].filter((id) => cache.object(id) !== undefined));
      selectionRef.current = {
        atoms: new Set([...sel.atoms].filter((id) => cache.atom(id) !== undefined)),
        bonds: new Set([...sel.bonds].filter((id) => cache.bond(id) !== undefined)),
        arrows: live(sel.arrows),
        texts: live(sel.texts),
        shapes: live(sel.shapes),
        stamps: live(sel.stamps),
      };
      callbacksRef.current.onSelectionChange(setsToSelection(selectionRef.current));
      if (scene.hitEntries.length > 0 && readOnlyRef.current) {
        fitBounds(scene.boundsMinX, scene.boundsMinY, scene.boundsMaxX, scene.boundsMaxY);
      } else if (!cameraFittedRef.current && scene.hitEntries.length > 0) {
        cameraFittedRef.current = true;
        cameraRef.current.cx = 0.5 * (scene.boundsMinX + scene.boundsMaxX);
        cameraRef.current.cy = 0.5 * (scene.boundsMinY + scene.boundsMaxY);
      }
      syncSelectionOverlay();
    } else {
      atomOutwardVectorsRef.current = new Map();
    }
    previewRef.current = { key: null, data: null, offX: 0, offY: 0 };
    wantedPreviewRef.current = null;
    layer0DirtyRef.current = true;
    refreshHoverRef.current();
    markDirty();
  }, [scene]);

  useEffect(() => {
    hitCacheRef.current.loadArrowCurves(sceneJson);
    syncSelectionOverlay();
    markDirty();
  }, [sceneJson]);

  useEffect(() => {
    markDirty();
  }, [
    highlightedAtomIds,
    assignedAtomIds,
    predictedShiftLabels,
    showPredictedShiftBadges,
    highlightedPredictedAtomId,
    correlationArcs,
    enableMechanismSnap,
  ]);

  useEffect(() => {
    refreshHoverRef.current();
    markDirty();
  }, [showCipLabels, showAtomNumbers]);

  useEffect(() => {
    warningsRef.current = warnings;
    showWarningsRef.current = showWarnings;
    refreshHoverRef.current();
    markDirty();
  }, [warnings, showWarnings]);

  useEffect(() => {
    focusedWarningIdRef.current = focusedWarningId;
    if (focusedWarningId) {
      const target = warningsRef.current.find((w) => w.id === focusedWarningId);
      if (target) {
        panToWarningIfOffCenter(target);
        return;
      }
    }
    markDirty();
  }, [focusedWarningId]);

  useEffect(() => {
    styleIdRef.current = activeStyleId;
    layer0DirtyRef.current = true;
    markDirty();
  }, [activeStyleId]);

  useEffect(() => {
    toolRef.current = activeTool;
    presetRef.current = bondPreset;
    ringRef.current = ringKind;
    arrowKindRef.current = arrowKind;
    shapeToolRef.current = shapeTool;
    stampKindRef.current = stampKind;
    previewRef.current = { key: null, data: null, offX: 0, offY: 0 };
    wantedPreviewRef.current = null;
    refreshHoverRef.current();
    markDirty();
  }, [activeTool, bondPreset, ringKind, arrowKind, shapeTool, stampKind]);

  useEffect(() => {
    printLockRef.current = printPreviewLock;
    if (printPreviewLock) {
      setHoverChip(null);
    }
    layer0DirtyRef.current = true;
    markDirty();
  }, [printPreviewLock]);

  useEffect(() => {
    themeRef.current = theme;
    layer0DirtyRef.current = true;
    markDirty();
  }, [theme]);

  useEffect(() => {
    spacePanRef.current = spacePanHeld;
  }, [spacePanHeld]);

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
    if (readOnlyRef.current && sceneRef.current && sceneRef.current.hitEntries.length > 0) {
      const s = sceneRef.current;
      fitBounds(s.boundsMinX, s.boundsMinY, s.boundsMaxX, s.boundsMaxY);
    }

    const screenToWorld = (clientX: number, clientY: number): { x: number; y: number } => {
      const rect = cachedRectRef.current;
      const cam = cameraRef.current;
      return {
        x: cam.cx + (clientX - rect.left - rect.width * 0.5) / cam.pxPerPt,
        y: cam.cy + (clientY - rect.top - rect.height * 0.5) / cam.pxPerPt,
      };
    };

    const worldToScreen = (wx: number, wy: number, w: number, h: number): [number, number] => {
      const cam = cameraRef.current;
      return [w * 0.5 + (wx - cam.cx) * cam.pxPerPt, h * 0.5 + (wy - cam.cy) * cam.pxPerPt];
    };

    // ---------------------------------------------------------------------------------------
    // Rust dry-run ghost previews
    // ---------------------------------------------------------------------------------------
    const pumpPreview = (): void => {
      if (previewInFlightRef.current || !pendingPreviewRef.current) return;
      const job = pendingPreviewRef.current;
      pendingPreviewRef.current = null;
      previewInFlightRef.current = true;
      void previewDrawEdit(job.op)
        .then((data) => {
          const wanted = wantedPreviewRef.current;
          if (wanted && wanted.key === job.key) {
            previewRef.current = { key: job.key, data, offX: wanted.offX, offY: wanted.offY };
            scheduler.markDirty();
          }
        })
        .finally(() => {
          previewInFlightRef.current = false;
          pumpPreview();
        });
    };

    const wantPreview = (key: string | null, op: DrawOp | null, offX = 0, offY = 0): void => {
      if (key === null || op === null) {
        wantedPreviewRef.current = null;
        if (previewRef.current.key !== null) {
          previewRef.current = { key: null, data: null, offX: 0, offY: 0 };
          scheduler.markDirty();
        }
        return;
      }
      wantedPreviewRef.current = { key, offX, offY };
      if (previewRef.current.key === key) {
        previewRef.current.offX = offX;
        previewRef.current.offY = offY;
        scheduler.markDirty();
        return;
      }
      if (previewRef.current.key !== null) {
        previewRef.current = { key: null, data: null, offX: 0, offY: 0 };
        scheduler.markDirty();
      }
      pendingPreviewRef.current = { key, op };
      pumpPreview();
    };

    const updateHoverPreview = (hit: DecodedHitEntry | null, world: { x: number; y: number }): void => {
      if (readOnlyRef.current || printLockRef.current) {
        wantPreview(null, null);
        return;
      }
      const tool = toolRef.current;
      const preset = presetRef.current;
      const ring = ringRef.current;
      if (tool === "ring") {
        if (isAtomish(hit)) {
          wantPreview(`ring_atom:${ring}:${hit.id}`, { op: "ring_on_atom", ring, atom_id: hit.id });
        } else if (hit?.kind === "bond") {
          wantPreview(`fuse:${ring}:${hit.id}`, { op: "fuse_ring", ring, bond_id: hit.id });
        } else {
          wantPreview(`stamp:${ring}`, { op: "stamp_ring", ring, x: 0, y: 0 }, world.x, world.y);
        }
      } else if (tool === "bond") {
        if (isAtomish(hit)) {
          wantPreview(`bond_atom:${preset}:${hit.id}`, { op: "bond_from_atom", atom_id: hit.id, preset });
        } else if (hit?.kind === "bond") {
          wantPreview(`bond_click:${preset}:${hit.id}`, { op: "bond_click", bond_id: hit.id, preset });
        } else {
          wantPreview(`bond_pt:${preset}`, { op: "bond_at_point", x: 0, y: 0, preset }, world.x, world.y);
        }
      } else if (tool === "eraser") {
        if (isAtomish(hit)) {
          wantPreview(`erase_atom:${hit.id}`, { op: "erase_atom", atom_id: hit.id });
        } else if (hit?.kind === "bond") {
          wantPreview(`erase_bond:${hit.id}`, { op: "erase_bond", bond_id: hit.id });
        } else {
          wantPreview(null, null);
        }
      } else {
        wantPreview(null, null);
      }
    };

    const publishHover = (hit: DecodedHitEntry | null, world: { x: number; y: number } | null): void => {
      const desc = describeHoverEntry(hit, sceneJsonRef.current, hitCacheRef.current, {
        showCip: showCipLabelsRef.current,
        showAtomNumbers: showAtomNumbersRef.current,
      });
      const warn =
        !readOnlyRef.current && !printLockRef.current && showWarningsRef.current
          ? findWarningForHit(hit, warningsRef.current, hitCacheRef.current)
          : null;
      const statusText = warn
        ? `${WARNING_COLORS[warn.severity].icon} ${warn.title}${desc.status ? ` · ${desc.status}` : ""}`
        : desc.status;
      if (!readOnlyRef.current) {
        setEphemeralHover(hit, world, statusText, warn?.severity ?? null);
      }
      callbacksRef.current.onHoverChange?.(hit, world);
      if (readOnlyRef.current) {
        const atomId = isAtomish(hit) ? hitCacheRef.current.atomIdFor(hit.id) : null;
        callbacksRef.current.onAtomHover?.(atomId);
      }
    };

    const refreshHover = (): void => {
      const world = lastWorldRef.current;
      if (!world || pressRef.current) return;
      const hit = hitCacheRef.current.queryPoint(world.x, world.y, HIT_TOL_PT);
      hoveredRef.current = hit;
      publishHover(hit, world);
      updateHoverPreview(hit, world);
      scheduler.markDirty();
    };
    refreshHoverRef.current = refreshHover;

    // ---------------------------------------------------------------------------------------
    // Handle hit-testing for direct manipulation (selection rotation, arrow endpoints/bow, shapes, stamps)
    // ---------------------------------------------------------------------------------------
    const hitTestHandle = (localX: number, localY: number): HandleDragKind | null => {
      if (readOnlyRef.current || printLockRef.current) return null;
      const sel = selectionRef.current;
      if (setsSize(sel) === 0) return null;
      const rect = cachedRectRef.current;
      const toScreen = (x: number, y: number): [number, number] => worldToScreen(x, y, rect.width, rect.height);
      const near = (hx: number, hy: number): boolean => Math.hypot(localX - hx, localY - hy) <= HANDLE_HIT_PX;

      // Single arrow direct handles: Start, End, Control (for curved arrows)
      if (
        sel.arrows.size === 1 &&
        sel.atoms.size === 0 &&
        sel.bonds.size === 0 &&
        sel.texts.size === 0 &&
        sel.shapes.size === 0 &&
        sel.stamps.size === 0
      ) {
        const id = [...sel.arrows][0]!;
        const curve = hitCacheRef.current.arrowCurve(id);
        const obj = hitCacheRef.current.object(id);
        const x1 = curve ? curve.x1 : obj?.anchorX ?? 0;
        const y1 = curve ? curve.y1 : obj?.anchorY ?? 0;
        const x2 = curve ? curve.x2 : obj?.auxX ?? 0;
        const y2 = curve ? curve.y2 : obj?.auxY ?? 0;
        const curved = Boolean(curve?.curved);
        const cx = curve ? curve.cx : 0.5 * (x1 + x2);
        const cy = curve ? curve.cy : 0.5 * (y1 + y2);

        const [sx1, sy1] = toScreen(x1, y1);
        const [sx2, sy2] = toScreen(x2, y2);
        if (near(sx1, sy1)) {
          return { kind: "arrow_start", id, endX: x2, endY: y2, ctrlX: curved ? cx : null, ctrlY: curved ? cy : null, curved };
        }
        if (near(sx2, sy2)) {
          return { kind: "arrow_end", id, startX: x1, startY: y1, ctrlX: curved ? cx : null, ctrlY: curved ? cy : null, curved };
        }
        if (curved) {
          const [scx, scy] = toScreen(cx, cy);
          if (near(scx, scy)) {
            return { kind: "arrow_ctrl", id, startX: x1, startY: y1, endX: x2, endY: y2 };
          }
        }
        // Rotation knob is hidden on single-arrow selections; do not hit-test it.
        return null;
      }

      // Single shape resize handles (matched to the 4 px outward visual handles)
      if (
        sel.shapes.size === 1 &&
        sel.atoms.size === 0 &&
        sel.bonds.size === 0 &&
        sel.arrows.size === 0 &&
        sel.texts.size === 0 &&
        sel.stamps.size === 0
      ) {
        const id = [...sel.shapes][0]!;
        const o = hitCacheRef.current.object(id);
        if (o) {
          const [bx1, by1] = toScreen(o.minX, o.minY);
          const [bx2, by2] = toScreen(o.maxX, o.maxY);
          const rx1 = Math.min(bx1, bx2) - 4;
          const ry1 = Math.min(by1, by2) - 4;
          const rx2 = Math.max(bx1, bx2) + 4;
          const ry2 = Math.max(by1, by2) + 4;
          const mx = 0.5 * (rx1 + rx2);
          const my = 0.5 * (ry1 + ry2);
          const corners: Array<["nw" | "ne" | "sw" | "se" | "n" | "s" | "e" | "w", number, number]> = [
            ["nw", rx1, ry1],
            ["ne", rx2, ry1],
            ["sw", rx1, ry2],
            ["se", rx2, ry2],
            ["n", mx, ry1],
            ["s", mx, ry2],
            ["w", rx1, my],
            ["e", rx2, my],
          ];
          for (const [corner, hx, hy] of corners) {
            if (near(hx, hy)) {
              return { kind: "shape_resize", id, corner, origMinX: o.minX, origMinY: o.minY, origMaxX: o.maxX, origMaxY: o.maxY };
            }
          }
        }
      }

      // Single stamp corner scale handle
      if (
        sel.stamps.size === 1 &&
        sel.atoms.size === 0 &&
        sel.bonds.size === 0 &&
        sel.arrows.size === 0 &&
        sel.texts.size === 0 &&
        sel.shapes.size === 0
      ) {
        const id = [...sel.stamps][0]!;
        const o = hitCacheRef.current.object(id);
        if (o) {
          const [x2, y2] = toScreen(o.maxX, o.maxY);
          if (near(x2 + 3, y2 + 3)) {
            const stamp = sceneJsonRef.current?.stamps?.find((s) => s.id === id);
            const cx = 0.5 * (o.minX + o.maxX);
            const cy = 0.5 * (o.minY + o.maxY);
            const [scx, scy] = toScreen(cx, cy);
            return {
              kind: "stamp_scale",
              id,
              cx,
              cy,
              origScale: stamp?.scale ?? 1,
              startDist: Math.max(8, Math.hypot(localX - scx, localY - scy)),
            };
          }
        }
      }

      // General selection top-center rotation knob
      const wbox = computeSelectionWorldBox(sel);
      if (wbox) {
        const [x1, y1] = toScreen(wbox.minX, wbox.minY);
        const [x2, y2] = toScreen(wbox.maxX, wbox.maxY);
        const rx = 0.5 * (x1 + x2);
        const ry = Math.min(y1, y2) - ROTATE_STEM_PX;
        if (near(rx, ry)) {
          const pivotX = 0.5 * (wbox.minX + wbox.maxX);
          const pivotY = 0.5 * (wbox.minY + wbox.maxY);
          const [pcx, pcy] = toScreen(pivotX, pivotY);
          return {
            kind: "rotate",
            pivotX,
            pivotY,
            startAngleRad: Math.atan2(localY - pcy, localX - pcx),
            curDeg: 0,
          };
        }
      }

      return null;
    };

    // ---------------------------------------------------------------------------------------
    // Layer 0: Rust BSDS primitives (cached bitmap)
    // ---------------------------------------------------------------------------------------
    const rasterizeLayer0 = (cssW: number, cssH: number, dpr: number): void => {
      const targetW = Math.max(1, Math.round(cssW * dpr));
      const targetH = Math.max(1, Math.round(cssH * dpr));
      if (layer0.width !== targetW || layer0.height !== targetH) {
        layer0.width = targetW;
        layer0.height = targetH;
      }

      const ctx = layer0.getContext("2d");
      if (!ctx) return;

      const isPrint = printLockRef.current;
      const th = themeRef.current;
      const pal = canvasPalette(th);
      const ink = (css: string): string => (isPrint ? "#000000" : themeInk(css, th));
      const glyphInk = (css: string): string =>
        isPrint ? (cssLuminance(css) > 0.85 ? css : "#000000") : themeInk(css, th);
      const backdropInk = (css: string): string => (isPrint ? css : themeBackdrop(css, th));
      ctx.save();
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

      ctx.fillStyle = isPrint ? "#FFFFFF" : pal.paper;
      ctx.fillRect(0, 0, cssW, cssH);

      const cam = cameraRef.current;
      if (!isPrint && !readOnlyRef.current && cam.pxPerPt >= 2.0) {
        const stepPx = 14.4 * cam.pxPerPt;
        if (stepPx >= 18) {
          const offsetX = (cssW * 0.5 - cam.cx * cam.pxPerPt) % stepPx;
          const offsetY = (cssH * 0.5 - cam.cy * cam.pxPerPt) % stepPx;
          ctx.fillStyle = pal.grid;
          for (let x = offsetX < 0 ? offsetX + stepPx : offsetX; x < cssW; x += stepPx) {
            for (let y = offsetY < 0 ? offsetY + stepPx : offsetY; y < cssH; y += stepPx) {
              ctx.fillRect(x - 0.7, y - 0.7, 1.4, 1.4);
            }
          }
        }
      }

      if (isPrint) {
        const spec = getStyleSpec(styleIdRef.current);
        if (spec.singleColumnCm !== null && spec.doubleColumnCm !== null) {
          const half1 = cmToPt(spec.singleColumnCm) * 0.5;
          const half2 = cmToPt(spec.doubleColumnCm) * 0.5;
          const [left1X] = worldToScreen(cam.cx - half1, 0, cssW, cssH);
          const [left2X] = worldToScreen(cam.cx - half2, 0, cssW, cssH);
          const label1X = Math.max(12, left1X + 6);
          const label2X = Math.max(12, left2X + 6);
          const labelsCollide = Math.abs(label1X - label2X) < 165;
          const drawColumnRule = (cm: number, label: string, color: string, labelY: number): void => {
            const halfPt = cmToPt(cm) * 0.5;
            const [leftX] = worldToScreen(cam.cx - halfPt, 0, cssW, cssH);
            const [rightX] = worldToScreen(cam.cx + halfPt, 0, cssW, cssH);
            ctx.save();
            ctx.strokeStyle = color;
            ctx.lineWidth = 1;
            ctx.setLineDash([5, 4]);
            ctx.beginPath();
            ctx.moveTo(leftX, 24);
            ctx.lineTo(leftX, cssH - 16);
            ctx.moveTo(rightX, 24);
            ctx.lineTo(rightX, cssH - 16);
            ctx.stroke();
            ctx.setLineDash([]);
            ctx.fillStyle = color;
            ctx.font = '600 10px "JetBrains Mono", monospace';
            ctx.fillText(`${label} (${cm.toFixed(2)} cm)`, Math.max(12, leftX + 6), labelY);
            ctx.restore();
          };
          drawColumnRule(spec.singleColumnCm, `${spec.shortName} 1-Col`, "rgba(0, 0, 0, 0.72)", 18);
          drawColumnRule(spec.doubleColumnCm, `${spec.shortName} 2-Col`, "rgba(200, 30, 50, 0.7)", labelsCollide ? 32 : 18);
        }
      }

      const currentScene = sceneRef.current;
      if (currentScene) {
        const [sbx1, sby1] = worldToScreen(currentScene.boundsMinX, currentScene.boundsMinY, cssW, cssH);
        const [sbx2, sby2] = worldToScreen(currentScene.boundsMaxX, currentScene.boundsMaxY, cssW, cssH);
        canvas.dataset.sceneMinX = String(Math.round(Math.min(sbx1, sbx2)));
        canvas.dataset.sceneMinY = String(Math.round(Math.min(sby1, sby2)));
        canvas.dataset.sceneMaxX = String(Math.round(Math.max(sbx1, sbx2)));
        canvas.dataset.sceneMaxY = String(Math.round(Math.max(sby1, sby2)));
      }
      if (currentScene) {
        ctx.translate(cssW * 0.5 - cam.cx * cam.pxPerPt, cssH * 0.5 - cam.cy * cam.pxPerPt);
        ctx.scale(cam.pxPerPt, cam.pxPerPt);

        const fillPolygons = (polys: DecodedDisplayScene["polygons"], paint = ink): void => {
          for (let i = 0; i < polys.length; i++) {
            const poly = polys[i]!;
            if (poly.points.length < 6) continue;
            ctx.fillStyle = paint(poly.colorCss);
            ctx.beginPath();
            ctx.moveTo(poly.points[0]!, poly.points[1]!);
            for (let j = 2; j < poly.points.length; j += 2) {
              ctx.lineTo(poly.points[j]!, poly.points[j + 1]!);
            }
            ctx.closePath();
            ctx.fill();
          }
        };
        const strokeLines = (lines: DecodedDisplayScene["lines"], paint = ink): void => {
          for (let i = 0; i < lines.length; i++) {
            const line = lines[i]!;
            ctx.strokeStyle = paint(line.colorCss);
            ctx.lineWidth = line.widthPt;
            ctx.lineCap = line.cap;
            ctx.setLineDash(line.dashed ? [2.4, 1.8] : []);
            ctx.beginPath();
            ctx.moveTo(line.x1, line.y1);
            ctx.lineTo(line.x2, line.y2);
            ctx.stroke();
          }
          ctx.setLineDash([]);
        };

        fillPolygons(currentScene.backdropPolygons, backdropInk);
        strokeLines(currentScene.backdropLines, backdropInk);
        strokeLines(currentScene.lines);
        fillPolygons(currentScene.polygons);

        ctx.textAlign = "left";
        ctx.textBaseline = "alphabetic";
        for (let i = 0; i < currentScene.glyphRuns.length; i++) {
          const run = currentScene.glyphRuns[i]!;
          const weight = run.bold ? "700" : "400";
          const slant = run.italic ? "italic" : "normal";
          ctx.font = `${slant} ${weight} ${run.fontSizePt}px "${run.fontFamily}", sans-serif`;
          ctx.fillStyle = glyphInk(run.colorCss);
          ctx.fillText(run.text, run.x, run.y);
        }
      }

      ctx.restore();
      layer0DirtyRef.current = false;
    };

    // ---------------------------------------------------------------------------------------
    // Layer 1: selection frame + handles, hover halos, ghosts, snap guides, Assign highlights
    // ---------------------------------------------------------------------------------------
    const drawGhostBond = (
      ctx: CanvasRenderingContext2D,
      x1: number,
      y1: number,
      x2: number,
      y2: number,
      order: number,
      stereo: number,
      color: string,
      cam: Camera,
    ): void => {
      const len = Math.max(1e-6, Math.hypot(x2 - x1, y2 - y1));
      const nx = -(y2 - y1) / len;
      const ny = (x2 - x1) / len;
      ctx.strokeStyle = color;
      ctx.fillStyle = color;
      ctx.lineWidth = Math.max(1.4, 0.55 * cam.pxPerPt * 0.5);
      ctx.lineCap = "round";
      if (stereo === 1) {
        const w = 1.25 * cam.pxPerPt;
        ctx.beginPath();
        ctx.moveTo(x1, y1);
        ctx.lineTo(x2 + nx * w, y2 + ny * w);
        ctx.lineTo(x2 - nx * w, y2 - ny * w);
        ctx.closePath();
        ctx.fill();
        return;
      }
      if (stereo === 2) {
        const steps = 6;
        for (let k = 1; k <= steps; k++) {
          const t = k / steps;
          const w = 1.25 * cam.pxPerPt * t;
          const cx = x1 + (x2 - x1) * t;
          const cy = y1 + (y2 - y1) * t;
          ctx.beginPath();
          ctx.moveTo(cx + nx * w, cy + ny * w);
          ctx.lineTo(cx - nx * w, cy - ny * w);
          ctx.stroke();
        }
        return;
      }
      const sep = 1.35 * cam.pxPerPt;
      const offsets = order === 2 ? [-0.5, 0.5] : order >= 3 ? [-1, 0, 1] : [0];
      for (const o of offsets) {
        ctx.beginPath();
        ctx.moveTo(x1 + nx * sep * o, y1 + ny * sep * o);
        ctx.lineTo(x2 + nx * sep * o, y2 + ny * sep * o);
        ctx.stroke();
      }
    };

    const drawHandleKnob = (ctx: CanvasRenderingContext2D, x: number, y: number, fill: string, stroke: string, radius = 4): void => {
      ctx.beginPath();
      ctx.arc(x, y, radius, 0, Math.PI * 2);
      ctx.fillStyle = fill;
      ctx.fill();
      ctx.strokeStyle = stroke;
      ctx.lineWidth = 1.5;
      ctx.stroke();
    };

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

      if (layer0DirtyRef.current) {
        rasterizeLayer0(cssW, cssH, dpr);
      }

      const ctx = canvas.getContext("2d");
      if (!ctx) return;

      ctx.save();
      ctx.setTransform(1, 0, 0, 1, 0, 0);
      ctx.drawImage(layer0, 0, 0);
      ctx.restore();

      if (printLockRef.current) return;

      const cam = cameraRef.current;
      const pal = canvasPalette(themeRef.current);
      const tool = toolRef.current;
      const cache = hitCacheRef.current;
      const press = pressRef.current;
      const toScreen = (x: number, y: number): [number, number] => worldToScreen(x, y, cssW, cssH);
      const isDark = themeRef.current === "dark";

      // Optional predicted NMR shift badges & indigo halo (never painted in Print Preview Lock; zero ctx.measureText)
      const drawPredictedShiftOverlays = (): void => {
        const rawHighlightId = highlightedPredictedAtomIdRef.current;
        const highlightedId = rawHighlightId ? cache.atomIdFor(rawHighlightId) : null;
        const haloOuterR = Math.max(13, 4.8 * cam.pxPerPt);
        const haloInnerR = Math.max(10, 3.8 * cam.pxPerPt);

        if (highlightedId) {
          const ha = cache.atom(highlightedId);
          if (ha) {
            const [hsx, hsy] = toScreen(ha.anchorX, ha.anchorY);
            ctx.save();
            ctx.beginPath();
            ctx.arc(hsx, hsy, haloOuterR, 0, Math.PI * 2);
            ctx.fillStyle = isDark ? "rgba(129, 140, 248, 0.22)" : "rgba(99, 102, 241, 0.16)";
            ctx.fill();
            ctx.beginPath();
            ctx.arc(hsx, hsy, haloInnerR, 0, Math.PI * 2);
            ctx.strokeStyle = isDark ? "#818cf8" : "#4f46e5";
            ctx.lineWidth = 2;
            ctx.stroke();
            ctx.restore();
          }
        }

        if (!showPredictedShiftBadgesRef.current) return;
        const shiftMap = predictedShiftLabelsRef.current;
        if (!shiftMap || shiftMap.size === 0) return;

        const outwardVectors = atomOutwardVectorsRef.current;

        const drawShiftPill = (atomId: string, rawVal: string, isHighlighted: boolean): void => {
          const trimmed = rawVal.trim();
          if (!trimmed) return;
          if (!isHighlighted && cam.pxPerPt < 1.5) return;
          const resolvedId = cache.atomIdFor(atomId);
          const a = cache.atom(resolvedId);
          if (!a) return;

          const text = trimmed.startsWith("δ") ? trimmed : `δ ${trimmed}`;
          const fontSize = isHighlighted ? 10 : 9.5;
          const padX = 5.5;
          // Monospace fixed-advance estimate — zero ctx.measureText calls in render loop
          const pillW = Math.ceil(text.length * fontSize * 0.63 + padX * 2);
          const pillH = Math.round(fontSize + 5.5);
          const radius = pillH * 0.5;

          const dir = outwardVectors.get(resolvedId) ?? { ux: 0.7071, uy: -0.7071 };
          const [sx, sy] = toScreen(a.anchorX, a.anchorY);
          const atomHalfW = Math.max(5, 0.5 * (a.maxX - a.minX) * cam.pxPerPt);
          const atomHalfH = Math.max(5, 0.5 * (a.maxY - a.minY) * cam.pxPerPt);
          const atomClear = Math.abs(dir.ux) * atomHalfW + Math.abs(dir.uy) * atomHalfH;
          const pillClear = Math.abs(dir.ux) * (pillW * 0.5) + Math.abs(dir.uy) * (pillH * 0.5);
          const gapPx = Math.max(4, Math.min(7, 1.35 * cam.pxPerPt));
          const dist = atomClear + pillClear + gapPx;
          const px = sx + dir.ux * dist;
          const py = sy + dir.uy * dist;

          ctx.save();
          if (isHighlighted) {
            const leadStart = Math.max(haloInnerR, atomClear);
            const leadEnd = Math.max(leadStart, dist - pillClear);
            if (leadEnd > leadStart + 1) {
              ctx.strokeStyle = isDark ? "rgba(129, 140, 248, 0.65)" : "rgba(79, 70, 229, 0.55)";
              ctx.lineWidth = 1;
              ctx.beginPath();
              ctx.moveTo(sx + dir.ux * leadStart, sy + dir.uy * leadStart);
              ctx.lineTo(sx + dir.ux * leadEnd, sy + dir.uy * leadEnd);
              ctx.stroke();
            }
          }

          drawRoundedRectPath(ctx, px - pillW * 0.5, py - pillH * 0.5, pillW, pillH, radius);
          if (isHighlighted) {
            ctx.fillStyle = isDark ? "#6366f1" : "#4f46e5";
            ctx.strokeStyle = isDark ? "#c7d2fe" : "#312e81";
          } else {
            ctx.fillStyle = isDark ? "rgba(22, 24, 34, 0.90)" : "rgba(248, 250, 252, 0.92)";
            ctx.strokeStyle = isDark ? "rgba(129, 140, 248, 0.42)" : "rgba(99, 102, 241, 0.34)";
          }
          ctx.fill();
          ctx.lineWidth = 1;
          ctx.stroke();

          ctx.fillStyle = isHighlighted ? "#ffffff" : isDark ? "#c7d2fe" : "#3730a3";
          ctx.font = `600 ${fontSize}px "JetBrains Mono", ui-monospace, monospace`;
          ctx.textAlign = "center";
          ctx.textBaseline = "middle";
          ctx.fillText(text, px, py + 0.5);
          ctx.restore();
        };

        let highlightedEntry: { readonly id: string; readonly val: string } | null = null;
        for (const [atomId, val] of shiftMap) {
          const resolvedId = cache.atomIdFor(atomId);
          if (highlightedId && resolvedId === highlightedId) {
            highlightedEntry = { id: resolvedId, val };
            continue;
          }
          drawShiftPill(resolvedId, val, false);
        }
        if (highlightedEntry) {
          drawShiftPill(highlightedEntry.id, highlightedEntry.val, true);
        }
      };

      // Optional 2D NMR Correlation Arc Overlay (HMBC / COSY / NOESY / ROESY / HSQC publication arrows)
      const drawCorrelationArcs = (): void => {
        const arcs = correlationArcsRef.current;
        if (!arcs || arcs.length === 0) return;
        const curScene = sceneRef.current;
        const curJson = sceneJsonRef.current;
        const outwardVectors = atomOutwardVectorsRef.current;
        const sceneCxPt = curScene ? 0.5 * (curScene.boundsMinX + curScene.boundsMaxX) : 0;
        const sceneCyPt = curScene ? 0.5 * (curScene.boundsMinY + curScene.boundsMaxY) : 0;
        const [sceneCxPx, sceneCyPx] = toScreen(sceneCxPt, sceneCyPt);

        // Cache fragment centroids in screen space so arcs curve cleanly outward from each molecule
        const fragCentroidCache = new Map<string, readonly [number, number]>();
        const fragmentCentroidPx = (atomId: string): readonly [number, number] => {
          const cached = fragCentroidCache.get(atomId);
          if (cached) return cached;
          const frag = cache.fragmentOf(atomId);
          let sx = 0;
          let sy = 0;
          let cnt = 0;
          for (const id of frag.atoms) {
            const a = cache.atom(id);
            if (!a) continue;
            const [ax, ay] = toScreen(a.anchorX, a.anchorY);
            sx += ax;
            sy += ay;
            cnt += 1;
          }
          const centroid: readonly [number, number] = cnt > 0 ? [sx / cnt, sy / cnt] : [sceneCxPx, sceneCyPx];
          for (const id of frag.atoms) fragCentroidCache.set(id, centroid);
          return centroid;
        };

        const pairCounts = new Map<string, number>();

        for (let i = 0; i < arcs.length; i++) {
          const arc = arcs[i]!;
          const fromAtom = resolveCorrelationAtom(arc.fromAtomId, cache, curJson);
          const toAtom = resolveCorrelationAtom(arc.toAtomId, cache, curJson);
          if (!fromAtom || !toAtom) continue;

          const spec = CORRELATION_ARC_DEFAULTS[arc.kind] ?? CORRELATION_ARC_DEFAULTS.HMBC;
          const strokeColor = arc.color || spec.color;
          const [fx, fy] = toScreen(fromAtom.anchorX, fromAtom.anchorY);
          const [tx, ty] = toScreen(toAtom.anchorX, toAtom.anchorY);

          // Self-atom HSQC marker (1-bond C-H correlation on a single heavy atom)
          if (fromAtom.id === toAtom.id) {
            if (arc.kind !== "HSQC") continue;
            const r = Math.max(9, 3.6 * cam.pxPerPt);
            ctx.save();
            ctx.beginPath();
            ctx.arc(fx, fy, r, 0, Math.PI * 2);
            ctx.strokeStyle = strokeColor;
            ctx.lineWidth = 1.6;
            ctx.setLineDash([3, 2.5]);
            ctx.stroke();
            ctx.setLineDash([]);
            if (arc.label) {
              const lbl = arc.label.trim();
              if (lbl) {
                const pw = Math.ceil(lbl.length * 5.6 + 10);
                const ph = 14;
                const dir = outwardVectors.get(fromAtom.id) ?? { ux: 0.7071, uy: -0.7071 };
                const lx = fx + dir.ux * (r + pw * 0.5 + 4);
                const ly = fy + dir.uy * (r + ph * 0.5 + 4);
                drawRoundedRectPath(ctx, lx - pw * 0.5, ly - ph * 0.5, pw, ph, ph * 0.5);
                ctx.fillStyle = pal.paper;
                ctx.fill();
                ctx.strokeStyle = strokeColor;
                ctx.lineWidth = 1;
                ctx.stroke();
                ctx.fillStyle = strokeColor;
                ctx.font = '600 8.8px "JetBrains Mono", ui-monospace, monospace';
                ctx.textAlign = "center";
                ctx.textBaseline = "middle";
                ctx.fillText(lbl, lx, ly + 0.5);
              }
            }
            ctx.restore();
            continue;
          }

          const dx = tx - fx;
          const dy = ty - fy;
          const chordLen = Math.hypot(dx, dy);
          if (chordLen < 4) continue;

          const pairKey = fromAtom.id < toAtom.id ? `${fromAtom.id}|${toAtom.id}` : `${toAtom.id}|${fromAtom.id}`;
          const pairIdx = pairCounts.get(pairKey) ?? 0;
          pairCounts.set(pairKey, pairIdx + 1);

          const mx = 0.5 * (fx + tx);
          const my = 0.5 * (fy + ty);
          let nx = -dy / chordLen;
          let ny = dx / chordLen;

          const [molCx, molCy] = fragmentCentroidPx(fromAtom.id);
          const outDot = nx * (mx - molCx) + ny * (my - molCy);
          if (Math.abs(outDot) > 1.5) {
            if (outDot < 0) {
              nx = -nx;
              ny = -ny;
            }
          } else {
            const vA = outwardVectors.get(fromAtom.id);
            const vB = outwardVectors.get(toAtom.id);
            const avgUx = (vA?.ux ?? 0) + (vB?.ux ?? 0);
            const avgUy = (vA?.uy ?? -1) + (vB?.uy ?? -1);
            if (nx * avgUx + ny * avgUy < 0) {
              nx = -nx;
              ny = -ny;
            }
          }

          const baseFactor = arc.kind === "COSY" ? 0.22 : 0.30;
          const bowPx = Math.max(14, Math.min(78, chordLen * (baseFactor + pairIdx * 0.14)));
          const cx = mx + nx * bowPx;
          const cy = my + ny * bowPx;

          // Trim endpoints cleanly outside atom labels along the curve end tangents
          const clearance = Math.min(chordLen * 0.26, Math.max(7.5, Math.min(13, 2.7 * cam.pxPerPt)));
          const t0x = cx - fx;
          const t0y = cy - fy;
          const t0Len = Math.max(1e-4, Math.hypot(t0x, t0y));
          const p0x = fx + (t0x / t0Len) * clearance;
          const p0y = fy + (t0y / t0Len) * clearance;

          const t1x = tx - cx;
          const t1y = ty - cy;
          const t1Len = Math.max(1e-4, Math.hypot(t1x, t1y));
          const p1x = tx - (t1x / t1Len) * clearance;
          const p1y = ty - (t1y / t1Len) * clearance;

          const headLen = arc.kind === "COSY" ? 7.5 : 8.5;
          const headHalfW = arc.kind === "COSY" ? 3.2 : 3.4;

          // Pull shaft slightly back from arrowhead tip so thick strokes do not blunt the tip
          const shaftEndPull = spec.heads === "end" || spec.heads === "both" ? headLen * 0.55 : 0;
          const shaftStartPull = spec.heads === "both" ? headLen * 0.55 : 0;
          const s0x = p0x + (t0x / t0Len) * shaftStartPull;
          const s0y = p0y + (t0y / t0Len) * shaftStartPull;
          const s1x = p1x - (t1x / t1Len) * shaftEndPull;
          const s1y = p1y - (t1y / t1Len) * shaftEndPull;

          ctx.save();
          // Subtle paper under-halo keeps publication curves legible over bonds
          ctx.strokeStyle = pal.paper;
          ctx.globalAlpha = 0.62;
          ctx.lineWidth = spec.lineWidth + 2.4;
          ctx.lineCap = "round";
          ctx.beginPath();
          ctx.moveTo(s0x, s0y);
          ctx.quadraticCurveTo(cx, cy, s1x, s1y);
          ctx.stroke();

          ctx.globalAlpha = 0.94;
          ctx.strokeStyle = strokeColor;
          ctx.fillStyle = strokeColor;
          ctx.lineWidth = spec.lineWidth;
          ctx.lineCap = "round";
          if (spec.dashed) {
            ctx.setLineDash(arc.kind === "HSQC" ? [3, 2.5] : [5, 3.5]);
          }
          ctx.beginPath();
          ctx.moveTo(s0x, s0y);
          ctx.quadraticCurveTo(cx, cy, s1x, s1y);
          ctx.stroke();
          ctx.setLineDash([]);

          if (spec.heads === "end" || spec.heads === "both") {
            drawPublicationArrowhead(ctx, p1x, p1y, Math.atan2(t1y, t1x), headLen, headHalfW);
          }
          if (spec.heads === "both") {
            drawPublicationArrowhead(ctx, p0x, p0y, Math.atan2(-t0y, -t0x), headLen, headHalfW);
          }
          if (arc.kind === "COSY") {
            // Subtle crisp endpoint beads on bold COSY coupling curves
            ctx.beginPath();
            ctx.arc(p0x, p0y, 2.2, 0, Math.PI * 2);
            ctx.arc(p1x, p1y, 2.2, 0, Math.PI * 2);
            ctx.fill();
          }

          if (arc.label) {
            const lbl = arc.label.trim();
            if (lbl) {
              const apexX = 0.25 * p0x + 0.5 * cx + 0.25 * p1x;
              const apexY = 0.25 * p0y + 0.5 * cy + 0.25 * p1y;
              const pw = Math.ceil(lbl.length * 5.6 + 10);
              const ph = 14;
              drawRoundedRectPath(ctx, apexX - pw * 0.5, apexY - ph * 0.5, pw, ph, ph * 0.5);
              ctx.fillStyle = pal.paper;
              ctx.globalAlpha = 0.94;
              ctx.fill();
              ctx.strokeStyle = strokeColor;
              ctx.lineWidth = 1;
              ctx.stroke();
              ctx.fillStyle = strokeColor;
              ctx.font = '600 8.8px "JetBrains Mono", ui-monospace, monospace';
              ctx.textAlign = "center";
              ctx.textBaseline = "middle";
              ctx.fillText(lbl, apexX, apexY + 0.5);
            }
          }
          ctx.restore();
        }
      };

      // CIP & Atom-Number crisp status-hint readout pills on hovered/highlighted atoms
      const drawCipAndAtomNumberReadouts = (): void => {
        const curJson = sceneJsonRef.current;
        if (!curJson) return;
        const includeCip = showCipLabelsRef.current !== false;
        const includeNum = showAtomNumbersRef.current !== false;
        if (!includeCip && !includeNum) return;

        const targetAtomIds = new Set<string>();
        const hovered = hoveredRef.current;
        if (isAtomish(hovered)) {
          targetAtomIds.add(cache.atomIdFor(hovered.id));
        }
        const hlSet = highlightedAtomsRef.current;
        if (hlSet) {
          for (const id of hlSet) targetAtomIds.add(cache.atomIdFor(id));
        }
        const predHl = highlightedPredictedAtomIdRef.current;
        if (predHl) {
          targetAtomIds.add(cache.atomIdFor(predHl));
        }
        if (targetAtomIds.size === 0) return;

        const outwardVectors = atomOutwardVectorsRef.current;
        const shiftMap = showPredictedShiftBadgesRef.current ? predictedShiftLabelsRef.current : undefined;

        for (const atomId of targetAtomIds) {
          const a = cache.atom(atomId);
          if (!a) continue;
          const info = readAtomCipAndNumber(atomId, curJson);
          const hasNum = includeNum && info.atomNumber !== null;
          const hasCip = includeCip && info.cip !== null;
          if (!hasNum && !hasCip) continue;

          const parts: string[] = [];
          if (hasNum) parts.push(`${info.symbol}#${info.atomNumber}`);
          if (hasCip) parts.push(`CIP ${info.cip}`);
          const text = parts.join(" · ");

          const fontSize = 9.2;
          const padX = 5.5;
          const pillW = Math.ceil(text.length * fontSize * 0.62 + padX * 2);
          const pillH = 15;
          const rawDir = outwardVectors.get(atomId) ?? { ux: 0.7071, uy: -0.7071 };
          // If a predicted shift pill already occupies the outward direction, offset cleanly perpendicular
          const hasShiftOnAtom = Boolean(shiftMap && shiftMap.has(atomId));
          const dir = hasShiftOnAtom ? { ux: -rawDir.uy, uy: rawDir.ux } : rawDir;

          const [sx, sy] = toScreen(a.anchorX, a.anchorY);
          const atomHalfW = Math.max(6, 0.5 * (a.maxX - a.minX) * cam.pxPerPt);
          const atomHalfH = Math.max(6, 0.5 * (a.maxY - a.minY) * cam.pxPerPt);
          const atomClear = Math.abs(dir.ux) * atomHalfW + Math.abs(dir.uy) * atomHalfH;
          const pillClear = Math.abs(dir.ux) * (pillW * 0.5) + Math.abs(dir.uy) * (pillH * 0.5);
          const dist = atomClear + pillClear + 6;
          const px = Math.max(pillW * 0.5 + 4, Math.min(cssW - pillW * 0.5 - 4, sx + dir.ux * dist));
          const py = Math.max(pillH * 0.5 + 4, Math.min(cssH - pillH * 0.5 - 4, sy + dir.uy * dist));

          ctx.save();
          drawRoundedRectPath(ctx, px - pillW * 0.5, py - pillH * 0.5, pillW, pillH, pillH * 0.5);
          ctx.fillStyle = isDark ? "rgba(18, 22, 32, 0.92)" : "rgba(255, 255, 255, 0.94)";
          ctx.fill();
          ctx.strokeStyle = hasCip
            ? isDark
              ? "#38bdf8"
              : "#0072B2"
            : isDark
              ? "rgba(203, 213, 225, 0.5)"
              : "rgba(71, 85, 105, 0.45)";
          ctx.lineWidth = 1.05;
          ctx.stroke();

          ctx.fillStyle = hasCip
            ? isDark
              ? "#7dd3fc"
              : "#0072B2"
            : isDark
              ? "#e2e8f0"
              : "#334155";
          ctx.font = `600 ${fontSize}px "JetBrains Mono", ui-monospace, monospace`;
          ctx.textAlign = "center";
          ctx.textBaseline = "middle";
          ctx.fillText(text, px, py + 0.5);
          ctx.restore();
        }

        // Also show crisp CIP (E)/(Z) readout pill for a hovered stereogenic double bond
        if (includeCip && hovered?.kind === "bond") {
          const bondCip = readBondCip(hovered.id, curJson);
          const b = bondCip ? cache.bond(hovered.id) : undefined;
          if (bondCip && b) {
            const [x1, y1] = toScreen(b.x1, b.y1);
            const [x2, y2] = toScreen(b.x2, b.y2);
            const mx = 0.5 * (x1 + x2);
            const my = 0.5 * (y1 + y2);
            const len = Math.max(1e-4, Math.hypot(x2 - x1, y2 - y1));
            const nx = -(y2 - y1) / len;
            const ny = (x2 - x1) / len;
            const text = `CIP ${bondCip}`;
            const pillW = Math.ceil(text.length * 5.7 + 11);
            const pillH = 15;
            const px = Math.max(pillW * 0.5 + 4, Math.min(cssW - pillW * 0.5 - 4, mx + nx * 16));
            const py = Math.max(pillH * 0.5 + 4, Math.min(cssH - pillH * 0.5 - 4, my + ny * 16));
            ctx.save();
            drawRoundedRectPath(ctx, px - pillW * 0.5, py - pillH * 0.5, pillW, pillH, pillH * 0.5);
            ctx.fillStyle = isDark ? "rgba(18, 22, 32, 0.92)" : "rgba(255, 255, 255, 0.94)";
            ctx.fill();
            ctx.strokeStyle = isDark ? "#38bdf8" : "#0072B2";
            ctx.lineWidth = 1.05;
            ctx.stroke();
            ctx.fillStyle = isDark ? "#7dd3fc" : "#0072B2";
            ctx.font = '600 9.2px "JetBrains Mono", ui-monospace, monospace';
            ctx.textAlign = "center";
            ctx.textBaseline = "middle";
            ctx.fillText(text, px, py + 0.5);
            ctx.restore();
          }
        }
      };

      // Glowing snap target ring for mechanism electron-pushing curved arrows
      const drawMechanismSnapRing = (
        target: MechanismSnapTarget,
        active: boolean,
        role: "source" | "sink",
      ): void => {
        const [tx, ty] = toScreen(target.x, target.y);
        const [cx, cy] = toScreen(target.centerX, target.centerY);
        const isLp = target.kind === "lone_pair";
        const isRad = target.kind === "radical";
        const isBond = target.kind === "bond";
        const ringColor = isRad
          ? pal.danger
          : isLp
            ? isDark
              ? "#fbbf24"
              : "#d97706"
            : role === "sink"
              ? isDark
                ? "#34d399"
                : "#009E73"
              : pal.selection;
        const glowColor = isRad
          ? pal.dangerSoft
          : isLp
            ? isDark
              ? "rgba(251, 191, 36, 0.24)"
              : "rgba(217, 119, 6, 0.18)"
            : role === "sink"
              ? isDark
                ? "rgba(52, 211, 153, 0.24)"
                : "rgba(0, 158, 115, 0.18)"
              : pal.selectionSoft;

        ctx.save();
        if (!active) {
          const r = isBond ? 5.2 : 6.0;
          ctx.beginPath();
          ctx.arc(tx, ty, r, 0, Math.PI * 2);
          ctx.fillStyle = glowColor;
          ctx.globalAlpha = 0.55;
          ctx.fill();
          ctx.strokeStyle = ringColor;
          ctx.globalAlpha = 0.58;
          ctx.lineWidth = 1.1;
          ctx.setLineDash([2.5, 2.5]);
          ctx.stroke();
          ctx.setLineDash([]);
          ctx.restore();
          return;
        }

        // Active snapped target: soft outer glow halo + crisp inner ring
        const outerR = Math.max(11, 3.8 * cam.pxPerPt);
        const innerR = Math.max(6.8, 2.3 * cam.pxPerPt);
        ctx.beginPath();
        ctx.arc(tx, ty, outerR, 0, Math.PI * 2);
        ctx.fillStyle = glowColor;
        ctx.fill();

        ctx.beginPath();
        ctx.arc(tx, ty, innerR, 0, Math.PI * 2);
        ctx.strokeStyle = ringColor;
        ctx.lineWidth = 1.9;
        ctx.stroke();

        // Lone-pair dual-dot indicator perpendicular to atom outward vector
        if (isLp) {
          const vx = tx - cx;
          const vy = ty - cy;
          const vLen = Math.hypot(vx, vy);
          const px = vLen > 0.5 ? -vy / vLen : 0;
          const py = vLen > 0.5 ? vx / vLen : 1;
          ctx.fillStyle = ringColor;
          ctx.beginPath();
          ctx.arc(tx + px * 2.4, ty + py * 2.4, 1.85, 0, Math.PI * 2);
          ctx.arc(tx - px * 2.4, ty - py * 2.4, 1.85, 0, Math.PI * 2);
          ctx.fill();
        } else {
          ctx.fillStyle = ringColor;
          ctx.beginPath();
          ctx.arc(tx, ty, 2.4, 0, Math.PI * 2);
          ctx.fill();
        }
        ctx.restore();
      };

      ctx.save();
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

      // Read-only Assign mode: draw assigned atom badges & cross-highlighted atoms
      if (readOnlyRef.current) {
        const assigned = assignedAtomsRef.current;
        if (assigned) {
          for (const id of assigned) {
            const a = cache.atom(id);
            if (!a) continue;
            const [sx, sy] = toScreen(a.anchorX, a.anchorY);
            ctx.beginPath();
            ctx.arc(sx, sy, Math.max(8, 3.2 * cam.pxPerPt), 0, Math.PI * 2);
            ctx.fillStyle = "rgba(16, 185, 129, 0.18)";
            ctx.fill();
            ctx.strokeStyle = "#10b981";
            ctx.lineWidth = 1.5;
            ctx.stroke();
          }
        }
        const highlighted = highlightedAtomsRef.current;
        if (highlighted) {
          for (const id of highlighted) {
            const a = cache.atom(id);
            if (!a) continue;
            const [sx, sy] = toScreen(a.anchorX, a.anchorY);
            ctx.beginPath();
            ctx.arc(sx, sy, Math.max(11, 4.2 * cam.pxPerPt), 0, Math.PI * 2);
            ctx.fillStyle = pal.selectionSoft;
            ctx.fill();
            ctx.strokeStyle = pal.selection;
            ctx.lineWidth = 2;
            ctx.stroke();
          }
        }
        const hovered = hoveredRef.current;
        if (isAtomish(hovered)) {
          const a = cache.atom(hovered.id) ?? hovered;
          const [sx, sy] = toScreen(a.anchorX, a.anchorY);
          ctx.beginPath();
          ctx.arc(sx, sy, Math.max(9, 3.8 * cam.pxPerPt), 0, Math.PI * 2);
          ctx.fillStyle = pal.selectionFaint;
          ctx.fill();
          ctx.strokeStyle = pal.selection;
          ctx.lineWidth = 1.5;
          ctx.stroke();
        }
        drawCorrelationArcs();
        drawPredictedShiftOverlays();
        drawCipAndAtomNumberReadouts();
        ctx.restore();
        return;
      }

      const objectRect = (o: DecodedHitEntry, dx = 0, dy = 0): [number, number, number, number] => {
        const [x1, y1] = toScreen(o.minX + dx, o.minY + dy);
        const [x2, y2] = toScreen(o.maxX + dx, o.maxY + dy);
        return [Math.min(x1, x2) - 3, Math.min(y1, y2) - 3, Math.abs(x2 - x1) + 6, Math.abs(y2 - y1) + 6];
      };

      // Live non-blocking Structure Check halos (NEVER painted in Print Preview Lock or when disabled)
      const activeWarnings = warningsRef.current;
      if (showWarningsRef.current && !printLockRef.current && activeWarnings.length > 0) {
        const focusedId = focusedWarningIdRef.current;
        const themeWarnings = warningColorsFor(themeRef.current);
        for (let i = 0; i < activeWarnings.length; i++) {
          const w = activeWarnings[i]!;
          const style = themeWarnings[w.severity] ?? themeWarnings.warning;
          const isFocused = focusedId === w.id;
          let drewAny = false;

          // Subtle dashed glow lines alongside offending bonds
          for (const bid of w.bond_ids) {
            const b = cache.bond(bid);
            if (!b) continue;
            drewAny = true;
            const [x1, y1] = toScreen(b.x1, b.y1);
            const [x2, y2] = toScreen(b.x2, b.y2);
            const dx = x2 - x1;
            const dy = y2 - y1;
            const len = Math.max(1e-4, Math.hypot(dx, dy));
            const nx = -dy / len;
            const ny = dx / len;
            const off = Math.max(3.5, 1.25 * cam.pxPerPt);

            ctx.save();
            ctx.strokeStyle = isFocused ? style.focusFill : style.fill;
            ctx.lineWidth = isFocused ? Math.max(9, 2.9 * cam.pxPerPt) : Math.max(6, 2.0 * cam.pxPerPt);
            ctx.lineCap = "round";
            ctx.beginPath();
            ctx.moveTo(x1, y1);
            ctx.lineTo(x2, y2);
            ctx.stroke();

            ctx.strokeStyle = style.stroke;
            ctx.lineWidth = isFocused ? 2.0 : 1.5;
            ctx.setLineDash([4, 3]);
            ctx.beginPath();
            ctx.moveTo(x1 + nx * off, y1 + ny * off);
            ctx.lineTo(x2 + nx * off, y2 + ny * off);
            ctx.moveTo(x1 - nx * off, y1 - ny * off);
            ctx.lineTo(x2 - nx * off, y2 - ny * off);
            ctx.stroke();
            ctx.setLineDash([]);
            ctx.restore();
          }

          // Subtle 1.5 px dashed halos around offending atoms
          const atomR = Math.max(9, 3.6 * cam.pxPerPt);
          for (const aid of w.atom_ids) {
            const a = cache.atom(aid);
            if (!a) continue;
            drewAny = true;
            const [sx, sy] = toScreen(a.anchorX, a.anchorY);
            ctx.save();
            ctx.beginPath();
            ctx.arc(sx, sy, atomR, 0, Math.PI * 2);
            ctx.fillStyle = isFocused ? style.focusFill : style.fill;
            ctx.fill();
            ctx.strokeStyle = style.stroke;
            ctx.lineWidth = isFocused ? 2.0 : 1.5;
            ctx.setLineDash([4, 3]);
            ctx.stroke();
            ctx.setLineDash([]);
            if (isFocused) {
              ctx.beginPath();
              ctx.arc(sx, sy, atomR + 4.5, 0, Math.PI * 2);
              ctx.strokeStyle = style.stroke;
              ctx.lineWidth = 2.0;
              ctx.globalAlpha = 0.85;
              ctx.stroke();
            }
            ctx.restore();
          }

          // Fallback halo at warning centroid if no atom/bond ID matched
          if (!drewAny) {
            const pt = resolveWarningDisplayPoint(w, cache, sceneRef.current);
            const [sx, sy] = toScreen(pt.x, pt.y);
            ctx.save();
            ctx.beginPath();
            ctx.arc(sx, sy, atomR, 0, Math.PI * 2);
            ctx.fillStyle = isFocused ? style.focusFill : style.fill;
            ctx.fill();
            ctx.strokeStyle = style.stroke;
            ctx.lineWidth = isFocused ? 2.0 : 1.5;
            ctx.setLineDash([4, 3]);
            ctx.stroke();
            ctx.setLineDash([]);
            ctx.restore();
          }
        }
      }

      // Selection rendering using dedicated --selection cobalt blue (never colliding with crimson O atoms!)
      const sel = selectionRef.current;
      const moving = press?.mode === "move" || press?.mode === "handle";
      let rotKnobTopPx: number | null = null;
      if (setsSize(sel) > 0) {
        // Subtle bond & atom tint (no noisy pink discs!)
        if (sel.bonds.size > 0) {
          ctx.strokeStyle = pal.selectionSoft;
          ctx.lineCap = "round";
          ctx.lineWidth = Math.max(5, 1.9 * cam.pxPerPt);
          for (const id of sel.bonds) {
            const b = cache.bond(id);
            if (!b) continue;
            const [x1, y1] = toScreen(b.x1, b.y1);
            const [x2, y2] = toScreen(b.x2, b.y2);
            ctx.beginPath();
            ctx.moveTo(x1, y1);
            ctx.lineTo(x2, y2);
            ctx.stroke();
          }
        }
        if (sel.atoms.size > 0) {
          ctx.fillStyle = pal.selectionSoft;
          const r = Math.max(4.5, 1.8 * cam.pxPerPt);
          for (const id of sel.atoms) {
            const a = cache.atom(id);
            if (!a) continue;
            const [sx, sy] = toScreen(a.anchorX, a.anchorY);
            ctx.beginPath();
            ctx.arc(sx, sy, r, 0, Math.PI * 2);
            ctx.fill();
          }
        }
        for (const key of ["arrows", "texts", "shapes", "stamps"] as const) {
          for (const id of sel[key]) {
            const o = cache.object(id);
            if (!o) continue;
            const [rx, ry, rw, rh] = objectRect(o);
            ctx.fillStyle = pal.selectionFaint;
            ctx.fillRect(rx, ry, rw, rh);
          }
        }

        // Crisp 1 px --selection bounding frame + 8 handles + top-center 15° rotation knob
        const wbox = computeSelectionWorldBox(sel);
        if (wbox && !moving) {
          const [bx1, by1] = toScreen(wbox.minX, wbox.minY);
          const [bx2, by2] = toScreen(wbox.maxX, wbox.maxY);
          const rx = Math.min(bx1, bx2) - 4;
          const ry = Math.min(by1, by2) - 4;
          const rw = Math.abs(bx2 - bx1) + 8;
          const rh = Math.abs(by2 - by1) + 8;

          ctx.strokeStyle = pal.selection;
          ctx.lineWidth = 1;
          ctx.strokeRect(rx, ry, rw, rh);

          const singleArrow =
            sel.arrows.size === 1 &&
            sel.atoms.size === 0 &&
            sel.bonds.size === 0 &&
            sel.texts.size === 0 &&
            sel.shapes.size === 0 &&
            sel.stamps.size === 0;

          if (singleArrow) {
            const aid = [...sel.arrows][0]!;
            const curve = cache.arrowCurve(aid);
            const obj = cache.object(aid);
            const ax1 = curve ? curve.x1 : obj?.anchorX ?? 0;
            const ay1 = curve ? curve.y1 : obj?.anchorY ?? 0;
            const ax2 = curve ? curve.x2 : obj?.auxX ?? 0;
            const ay2 = curve ? curve.y2 : obj?.auxY ?? 0;
            const [sx1, sy1] = toScreen(ax1, ay1);
            const [sx2, sy2] = toScreen(ax2, ay2);
            if (curve && curve.curved) {
              const [scx, scy] = toScreen(curve.cx, curve.cy);
              ctx.save();
              ctx.strokeStyle = pal.selection;
              ctx.lineWidth = 1;
              ctx.setLineDash([3, 3]);
              ctx.beginPath();
              ctx.moveTo(sx1, sy1);
              ctx.lineTo(scx, scy);
              ctx.lineTo(sx2, sy2);
              ctx.stroke();
              ctx.restore();
              drawHandleKnob(ctx, scx, scy, pal.selection, pal.paper, 4.5);
            }
            drawHandleKnob(ctx, sx1, sy1, pal.paper, pal.selection, 4.5);
            drawHandleKnob(ctx, sx2, sy2, pal.paper, pal.selection, 4.5);
          } else {
            // 8 square handles on bounding box
            const pts: Array<[number, number]> = [
              [rx, ry],
              [rx + rw * 0.5, ry],
              [rx + rw, ry],
              [rx + rw, ry + rh * 0.5],
              [rx + rw, ry + rh],
              [rx + rw * 0.5, ry + rh],
              [rx, ry + rh],
              [rx, ry + rh * 0.5],
            ];
            for (const [hx, hy] of pts) {
              ctx.fillStyle = pal.paper;
              ctx.strokeStyle = pal.selection;
              ctx.lineWidth = 1.25;
              ctx.fillRect(hx - 3, hy - 3, 6, 6);
              ctx.strokeRect(hx - 3, hy - 3, 6, 6);
            }

            // Top-center rotation stem & knob
            const rotX = rx + rw * 0.5;
            const rotY = ry - ROTATE_STEM_PX + 4;
            rotKnobTopPx = rotY - 4.5;
            ctx.strokeStyle = pal.selection;
            ctx.lineWidth = 1;
            ctx.beginPath();
            ctx.moveTo(rotX, ry);
            ctx.lineTo(rotX, rotY);
            ctx.stroke();
            drawHandleKnob(ctx, rotX, rotY, pal.paper, pal.selection, 4.5);
          }
        }
      }
      canvas.dataset.rotKnobTop = rotKnobTopPx !== null ? String(Math.round(rotKnobTopPx)) : "";

      // Brief flash ring after hover-key mutation
      const flash = flashRef.current;
      if (flash && flash.until > performance.now()) {
        const a = cache.atom(flash.id);
        const b = cache.bond(flash.id);
        if (a) {
          const [sx, sy] = toScreen(a.anchorX, a.anchorY);
          ctx.beginPath();
          ctx.arc(sx, sy, Math.max(12, 4.6 * cam.pxPerPt), 0, Math.PI * 2);
          ctx.fillStyle = pal.selectionSoft;
          ctx.fill();
          ctx.strokeStyle = pal.selection;
          ctx.lineWidth = 2;
          ctx.stroke();
        } else if (b) {
          const [x1, y1] = toScreen(b.x1, b.y1);
          const [x2, y2] = toScreen(b.x2, b.y2);
          ctx.strokeStyle = pal.selection;
          ctx.lineWidth = Math.max(6, 2.2 * cam.pxPerPt);
          ctx.lineCap = "round";
          ctx.beginPath();
          ctx.moveTo(x1, y1);
          ctx.lineTo(x2, y2);
          ctx.stroke();
        }
      }

      // Hover halo (eraser = crimson danger target; normal = cobalt selection tint)
      const hovered = hoveredRef.current;
      if (hovered && !moving && !(press && press.mode !== "pending")) {
        const danger = tool === "eraser";
        const stroke = danger ? pal.danger : pal.selection;
        const fill = danger ? pal.dangerSoft : pal.selectionFaint;
        if (isAtomish(hovered)) {
          const a = cache.atom(hovered.id) ?? hovered;
          const [sx, sy] = toScreen(a.anchorX, a.anchorY);
          ctx.beginPath();
          ctx.arc(sx, sy, Math.max(8, 3.6 * cam.pxPerPt), 0, Math.PI * 2);
          ctx.fillStyle = fill;
          ctx.fill();
          ctx.strokeStyle = stroke;
          ctx.lineWidth = 1.5;
          ctx.stroke();
        } else if (isSchemeHitKind(hovered.kind)) {
          const [rx, ry, rw, rh] = objectRect(hovered);
          ctx.fillStyle = fill;
          ctx.fillRect(rx, ry, rw, rh);
          ctx.strokeStyle = stroke;
          ctx.lineWidth = 1.25;
          ctx.strokeRect(rx, ry, rw, rh);
        } else if (hovered.kind === "bond") {
          const b = cache.bond(hovered.id);
          if (b) {
            const [x1, y1] = toScreen(b.x1, b.y1);
            const [x2, y2] = toScreen(b.x2, b.y2);
            ctx.strokeStyle = danger ? pal.dangerSoft : pal.selectionSoft;
            ctx.lineWidth = Math.max(7, 2.4 * cam.pxPerPt);
            ctx.lineCap = "round";
            ctx.beginPath();
            ctx.moveTo(x1, y1);
            ctx.lineTo(x2, y2);
            ctx.stroke();
          }
        }
      }

      // Rust dry-run ghost preview (rings, bonds, chains, eraser)
      const pv = previewRef.current;
      if (pv.data) {
        ctx.save();
        ctx.globalAlpha = 0.85;
        for (const b of pv.data.removed) {
          const [x1, y1] = toScreen(b.x1, b.y1);
          const [x2, y2] = toScreen(b.x2, b.y2);
          ctx.strokeStyle = pal.danger;
          ctx.lineWidth = Math.max(2.5, 0.9 * cam.pxPerPt);
          ctx.setLineDash([5, 4]);
          ctx.beginPath();
          ctx.moveTo(x1, y1);
          ctx.lineTo(x2, y2);
          ctx.stroke();
          ctx.setLineDash([]);
        }
        for (const p of pv.data.removed_atoms) {
          const [sx, sy] = toScreen(p[0], p[1]);
          ctx.strokeStyle = pal.danger;
          ctx.lineWidth = 2;
          const r = Math.max(5, 2 * cam.pxPerPt);
          ctx.beginPath();
          ctx.moveTo(sx - r, sy - r);
          ctx.lineTo(sx + r, sy + r);
          ctx.moveTo(sx + r, sy - r);
          ctx.lineTo(sx - r, sy + r);
          ctx.stroke();
        }
        for (const b of pv.data.added) {
          const [x1, y1] = toScreen(b.x1 + pv.offX, b.y1 + pv.offY);
          const [x2, y2] = toScreen(b.x2 + pv.offX, b.y2 + pv.offY);
          drawGhostBond(ctx, x1, y1, x2, y2, b.order, b.stereo, pal.ghost, cam);
        }
        ctx.fillStyle = pal.ghost;
        for (const p of pv.data.new_atoms) {
          const [sx, sy] = toScreen(p[0] + pv.offX, p[1] + pv.offY);
          ctx.beginPath();
          ctx.arc(sx, sy, 2.2, 0, Math.PI * 2);
          ctx.fill();
        }
        ctx.restore();
      }

      // Direct handle drag previews (rotation, arrow endpoints/bow, shape resize, stamp scale)
      if (press?.mode === "handle" && press.handle) {
        const h = press.handle;
        ctx.save();
        ctx.strokeStyle = pal.selection;
        ctx.lineWidth = 1.5;
        ctx.setLineDash([4, 3]);
        if (h.kind === "rotate") {
          const rad = (h.curDeg * Math.PI) / 180;
          const cos = Math.cos(rad);
          const sin = Math.sin(rad);
          const rotPt = (wx: number, wy: number): [number, number] => {
            const dx = wx - h.pivotX;
            const dy = wy - h.pivotY;
            return toScreen(h.pivotX + dx * cos - dy * sin, h.pivotY + dx * sin + dy * cos);
          };
          for (const b of cache.allBonds()) {
            if (!sel.atoms.has(b.a) && !sel.atoms.has(b.b) && !sel.bonds.has(b.id)) continue;
            const [x1, y1] = rotPt(b.x1, b.y1);
            const [x2, y2] = rotPt(b.x2, b.y2);
            ctx.beginPath();
            ctx.moveTo(x1, y1);
            ctx.lineTo(x2, y2);
            ctx.stroke();
          }
          const [px, py] = toScreen(h.pivotX, h.pivotY);
          ctx.setLineDash([]);
          ctx.fillStyle = pal.pillBg;
          ctx.fillRect(px - 22, py - 24, 44, 17);
          ctx.fillStyle = pal.pillText;
          ctx.font = '600 10.5px "JetBrains Mono", monospace';
          ctx.textAlign = "center";
          ctx.fillText(`${Math.round(-h.curDeg)}°`, px, py - 12);
          ctx.textAlign = "left";
        } else if (h.kind === "arrow_start" || h.kind === "arrow_end" || h.kind === "arrow_ctrl") {
          const curved = h.kind === "arrow_ctrl" || h.curved;
          const handleSnap =
            curved &&
            enableMechanismSnapRef.current &&
            !press.alt &&
            (h.kind === "arrow_start" || h.kind === "arrow_end")
              ? findMechanismSnapTargets(
                  press.curX,
                  press.curY,
                  h.kind === "arrow_start" ? "source" : "sink",
                  null,
                  cache.arrowCurve(h.id)?.kind === "curved_fishhook",
                  cache,
                  sceneJsonRef.current,
                  atomOutwardVectorsRef.current,
                )
              : null;
          if (handleSnap) {
            const role = h.kind === "arrow_start" ? "source" : "sink";
            for (let i = 0; i < handleSnap.nearby.length; i++) {
              const t = handleSnap.nearby[i]!;
              if (t.key !== handleSnap.active?.key) drawMechanismSnapRing(t, false, role);
            }
            if (handleSnap.active) drawMechanismSnapRing(handleSnap.active, true, role);
          }
          const dragX = handleSnap?.active ? handleSnap.active.x : press.curX;
          const dragY = handleSnap?.active ? handleSnap.active.y : press.curY;
          const sx = h.kind === "arrow_start" ? dragX : h.startX;
          const sy = h.kind === "arrow_start" ? dragY : h.startY;
          const ex = h.kind === "arrow_end" ? dragX : h.endX;
          const ey = h.kind === "arrow_end" ? dragY : h.endY;
          const cx = h.kind === "arrow_ctrl" ? press.curX : h.ctrlX ?? 0.5 * (sx + ex);
          const cy = h.kind === "arrow_ctrl" ? press.curY : h.ctrlY ?? 0.5 * (sy + ey);
          const [p1x, p1y] = toScreen(sx, sy);
          const [p2x, p2y] = toScreen(ex, ey);
          const [pcx, pcy] = toScreen(cx, cy);
          ctx.beginPath();
          ctx.moveTo(p1x, p1y);
          if (curved) ctx.quadraticCurveTo(pcx, pcy, p2x, p2y);
          else ctx.lineTo(p2x, p2y);
          ctx.stroke();
          ctx.setLineDash([]);
          drawHandleKnob(ctx, p1x, p1y, pal.paper, pal.selection, 4.5);
          drawHandleKnob(ctx, p2x, p2y, pal.paper, pal.selection, 4.5);
          if (curved) drawHandleKnob(ctx, pcx, pcy, pal.selection, pal.paper, 4.5);
        } else if (h.kind === "shape_resize") {
          const minX = h.corner.includes("w") ? Math.min(press.curX, h.origMaxX - 6) : h.origMinX;
          const maxX = h.corner.includes("e") ? Math.max(press.curX, h.origMinX + 6) : h.origMaxX;
          const minY = h.corner.includes("n") ? Math.min(press.curY, h.origMaxY - 6) : h.origMinY;
          const maxY = h.corner.includes("s") ? Math.max(press.curY, h.origMinY + 6) : h.origMaxY;
          const [x1, y1] = toScreen(minX, minY);
          const [x2, y2] = toScreen(maxX, maxY);
          ctx.fillStyle = pal.selectionFaint;
          ctx.fillRect(x1, y1, x2 - x1, y2 - y1);
          ctx.strokeRect(x1, y1, x2 - x1, y2 - y1);
        } else if (h.kind === "stamp_scale") {
          const [scx, scy] = toScreen(h.cx, h.cy);
          const [ccx, ccy] = toScreen(press.curX, press.curY);
          const r = Math.max(8, Math.hypot(ccx - scx, ccy - scy));
          ctx.beginPath();
          ctx.arc(scx, scy, r, 0, Math.PI * 2);
          ctx.stroke();
        }
        ctx.restore();
      }

      // Move / ⌥-duplicate drag ghost (with real quadratic curves for curved arrows!)
      if (press?.mode === "move") {
        const dx = press.snapDx;
        const dy = press.snapDy;
        ctx.save();
        ctx.strokeStyle = pal.selection;
        ctx.lineWidth = 1;
        ctx.setLineDash([5, 4]);
        for (const g of press.guides) {
          if (g.axis === "h") {
            const [x1, y1] = toScreen(g.from, g.at);
            const [x2] = toScreen(g.to, g.at);
            ctx.beginPath();
            ctx.moveTo(x1, y1);
            ctx.lineTo(x2, y1);
            ctx.stroke();
          } else {
            const [x1, y1] = toScreen(g.at, g.from);
            const [, y2] = toScreen(g.at, g.to);
            ctx.beginPath();
            ctx.moveTo(x1, y1);
            ctx.lineTo(x1, y2);
            ctx.stroke();
          }
        }
        ctx.setLineDash([]);
        ctx.restore();
        ctx.save();
        ctx.globalAlpha = 0.9;
        ctx.strokeStyle = pal.selection;
        ctx.lineWidth = 1.4;
        ctx.setLineDash([3, 3]);
        for (const key of ["arrows", "texts", "shapes", "stamps"] as const) {
          for (const id of sel[key]) {
            const o = cache.object(id);
            if (!o) continue;
            if (o.kind === "arrow") {
              const curve = cache.arrowCurve(id);
              if (curve && curve.curved) {
                const [ax, ay] = toScreen(curve.x1 + dx, curve.y1 + dy);
                const [cx, cy] = toScreen(curve.cx + dx, curve.cy + dy);
                const [bx, by] = toScreen(curve.x2 + dx, curve.y2 + dy);
                ctx.beginPath();
                ctx.moveTo(ax, ay);
                ctx.quadraticCurveTo(cx, cy, bx, by);
                ctx.stroke();
                continue;
              }
              const [ax, ay] = toScreen(o.anchorX + dx, o.anchorY + dy);
              const [bx, by] = toScreen(o.auxX + dx, o.auxY + dy);
              ctx.beginPath();
              ctx.moveTo(ax, ay);
              ctx.lineTo(bx, by);
              ctx.stroke();
              continue;
            }
            const [rx, ry, rw, rh] = objectRect(o, dx, dy);
            ctx.strokeRect(rx, ry, rw, rh);
          }
        }
        ctx.setLineDash([]);
        if (press.duplicate && press.moveBox) {
          const [bx, by] = toScreen(press.moveBox.maxX + dx, press.moveBox.minY + dy);
          ctx.globalAlpha = 1;
          ctx.fillStyle = pal.pillBg;
          ctx.fillRect(bx + 6, by - 20, 24, 16);
          ctx.fillStyle = pal.pillText;
          ctx.font = '700 12px "JetBrains Mono", monospace';
          ctx.fillText("+", bx + 14, by - 8);
        }
        for (const b of cache.allBonds()) {
          const ma = press.moveAtoms.has(b.a);
          const mb = press.moveAtoms.has(b.b);
          if (!ma && !mb) continue;
          const [x1, y1] = toScreen(b.x1 + (ma ? dx : 0), b.y1 + (ma ? dy : 0));
          const [x2, y2] = toScreen(b.x2 + (mb ? dx : 0), b.y2 + (mb ? dy : 0));
          drawGhostBond(ctx, x1, y1, x2, y2, 1, 0, pal.selection, cam);
        }
        ctx.fillStyle = pal.selection;
        for (const id of press.moveAtoms) {
          const a = cache.atom(id);
          if (!a) continue;
          const [sx, sy] = toScreen(a.anchorX + dx, a.anchorY + dy);
          ctx.beginPath();
          ctx.arc(sx, sy, 2.4, 0, Math.PI * 2);
          ctx.fill();
        }
        ctx.restore();
      }

      // Bond drag snap guide
      const snap = snapGuideRef.current;
      if (snap && press?.mode === "bond") {
        const [x1, y1] = toScreen(snap.startX, snap.startY);
        const [x2, y2] = toScreen(snap.endX, snap.endY);
        ctx.save();
        ctx.strokeStyle = pal.ghost;
        ctx.lineWidth = 1.75;
        ctx.setLineDash([4, 3]);
        ctx.beginPath();
        ctx.moveTo(x1, y1);
        ctx.lineTo(x2, y2);
        ctx.stroke();
        ctx.setLineDash([]);
        ctx.beginPath();
        ctx.arc(x2, y2, snap.mergeTarget ? 10 : 4.5, 0, Math.PI * 2);
        ctx.fillStyle = snap.mergeTarget ? pal.selectionSoft : pal.selectionFaint;
        ctx.fill();
        ctx.stroke();
        const mx = (x1 + x2) * 0.5 + 10;
        const my = (y1 + y2) * 0.5 - 10;
        ctx.fillStyle = pal.pillBg;
        ctx.fillRect(mx - 5, my - 11, 46, 16);
        ctx.fillStyle = pal.pillText;
        ctx.font = '600 10px "JetBrains Mono", monospace';
        ctx.fillText(snap.mergeTarget ? "merge" : displayAngleLabel(snap.snappedAngleDeg), mx, my + 1);
        ctx.restore();
      }

      // Mechanism curved-arrow hover snap preview (highlights valid lone pairs, bonds, and atoms)
      if (
        !press &&
        tool === "arrow" &&
        isCurvedArrowKind(arrowKindRef.current) &&
        enableMechanismSnapRef.current &&
        lastWorldRef.current
      ) {
        const hoverSnap = findMechanismSnapTargets(
          lastWorldRef.current.x,
          lastWorldRef.current.y,
          "source",
          null,
          arrowKindRef.current === "curved_fishhook",
          cache,
          sceneJsonRef.current,
          atomOutwardVectorsRef.current,
        );
        for (let i = 0; i < hoverSnap.nearby.length; i++) {
          const t = hoverSnap.nearby[i]!;
          if (t.key !== hoverSnap.active?.key) {
            drawMechanismSnapRing(t, false, "source");
          }
        }
        if (hoverSnap.active) {
          drawMechanismSnapRing(hoverSnap.active, true, "source");
          const [sx, sy] = toScreen(hoverSnap.active.x, hoverSnap.active.y);
          const badgeText = hoverSnap.active.badge;
          const bw = Math.ceil(badgeText.length * 5.9 + 12);
          const bh = 16;
          const bx = Math.max(4, Math.min(cssW - bw - 4, sx + 12));
          const by = Math.max(4, Math.min(cssH - bh - 4, sy - 22));
          ctx.save();
          drawRoundedRectPath(ctx, bx, by, bw, bh, 4);
          ctx.fillStyle = pal.pillBg;
          ctx.fill();
          ctx.fillStyle = pal.pillText;
          ctx.font = '600 9.5px "JetBrains Mono", monospace';
          ctx.textAlign = "center";
          ctx.textBaseline = "middle";
          ctx.fillText(badgeText, bx + bw * 0.5, by + bh * 0.5);
          ctx.restore();
        }
      }

      // Arrow tool drag ghost (curved kinds show a real quadratic curve + glowing snap rings!)
      if (press?.mode === "arrow") {
        const curved = isCurvedArrowKind(arrowKindRef.current);
        let endPt = snapArrowEnd(press);
        let activeSink: MechanismSnapTarget | null = null;
        if (curved && enableMechanismSnapRef.current && !press.alt) {
          const sinkResult = findMechanismSnapTargets(
            press.curX,
            press.curY,
            "sink",
            press.mechStartSnap?.key ?? null,
            arrowKindRef.current === "curved_fishhook",
            cache,
            sceneJsonRef.current,
            atomOutwardVectorsRef.current,
          );
          if (press.mechStartSnap) {
            drawMechanismSnapRing(press.mechStartSnap, true, "source");
          }
          for (let i = 0; i < sinkResult.nearby.length; i++) {
            const t = sinkResult.nearby[i]!;
            if (t.key !== sinkResult.active?.key) {
              drawMechanismSnapRing(t, false, "sink");
            }
          }
          if (sinkResult.active) {
            activeSink = sinkResult.active;
            drawMechanismSnapRing(activeSink, true, "sink");
            endPt = {
              x: activeSink.x,
              y: activeSink.y,
              deg: Math.round((Math.atan2(activeSink.y - press.startY, activeSink.x - press.startX) * 180) / Math.PI),
            };
          }
        }
        const [x1, y1] = toScreen(press.startX, press.startY);
        const [x2, y2] = toScreen(endPt.x, endPt.y);
        const vx = x2 - x1;
        const vy = y2 - y1;
        const len = Math.max(1e-4, Math.hypot(vx, vy));
        const cx = 0.5 * (x1 + x2) + (vy / len) * (len * 0.35);
        const cy = 0.5 * (y1 + y2) - (vx / len) * (len * 0.35);
        const ang = curved ? Math.atan2(y2 - cy, x2 - cx) : Math.atan2(y2 - y1, x2 - x1);
        const head = 9;
        ctx.save();
        ctx.strokeStyle = activeSink ? (isDark ? "#34d399" : "#009E73") : pal.ghost;
        ctx.fillStyle = activeSink ? (isDark ? "#34d399" : "#009E73") : pal.ghost;
        ctx.lineWidth = 1.75;
        ctx.setLineDash(arrowKindRef.current === "retrosynthetic" || activeSink ? [] : [5, 3]);
        ctx.beginPath();
        ctx.moveTo(x1, y1);
        if (curved) ctx.quadraticCurveTo(cx, cy, x2, y2);
        else ctx.lineTo(x2, y2);
        ctx.stroke();
        ctx.setLineDash([]);
        ctx.beginPath();
        ctx.moveTo(x2, y2);
        ctx.lineTo(x2 - head * Math.cos(ang - 0.4), y2 - head * Math.sin(ang - 0.4));
        if (arrowKindRef.current !== "curved_fishhook") {
          ctx.lineTo(x2 - head * Math.cos(ang + 0.4), y2 - head * Math.sin(ang + 0.4));
        }
        ctx.closePath();
        ctx.fill();
        const pillLabel =
          curved && (press.mechStartSnap || activeSink)
            ? `${ARROW_KIND_LABEL[arrowKindRef.current]} · ${press.mechStartSnap?.shortTag ?? "pt"} → ${activeSink?.shortTag ?? displayAngleLabel(endPt.deg)}`
            : `${ARROW_KIND_LABEL[arrowKindRef.current]} ${displayAngleLabel(endPt.deg)}`;
        const pillW = Math.max(88, Math.ceil(pillLabel.length * 6.0 + 14));
        const mx = Math.max(8, Math.min(cssW - pillW - 4, (x1 + x2) * 0.5 + 8));
        const my = Math.max(16, Math.min(cssH - 12, (y1 + y2) * 0.5 - 14));
        ctx.fillStyle = pal.pillBg;
        ctx.fillRect(mx - 5, my - 11, pillW, 16);
        ctx.fillStyle = pal.pillText;
        ctx.font = '600 10px "JetBrains Mono", monospace';
        ctx.fillText(pillLabel, mx, my + 1);
        ctx.restore();
      }

      // Framing-shape tool drag ghost
      if (press?.mode === "shape") {
        const [x1, y1] = toScreen(press.startX, press.startY);
        const [x2, y2] = toScreen(press.curX, press.curY);
        const rx = Math.min(x1, x2);
        const ry = Math.min(y1, y2);
        const rw = Math.abs(x2 - x1);
        const rh = Math.abs(y2 - y1);
        ctx.save();
        ctx.strokeStyle = pal.ghost;
        ctx.lineWidth = 1.5;
        ctx.setLineDash([5, 3]);
        const shTool = shapeToolRef.current;
        if (shTool === "arc_bracket") {
          const r = 0.5 * Math.max(rw, rh);
          ctx.beginPath();
          ctx.arc(rx + rw / 2, ry + rh / 2, r, (-340 * Math.PI) / 180, (-200 * Math.PI) / 180);
          ctx.stroke();
        } else {
          if (shTool === "header_bar") {
            ctx.fillStyle = pal.selectionFaint;
            ctx.fillRect(rx, ry, rw, rh);
          }
          ctx.strokeRect(rx, ry, rw, rh);
        }
        ctx.restore();
      }

      // Chain carbon-count badge
      const badge = chainBadgeRef.current;
      if (badge && press?.mode === "chain") {
        const [bx, by] = toScreen(badge.x, badge.y);
        ctx.fillStyle = pal.pillBg;
        ctx.fillRect(bx + 12, by - 22, 34, 17);
        ctx.fillStyle = pal.pillText;
        ctx.font = '700 11px "JetBrains Mono", monospace';
        ctx.fillText(badge.text, bx + 17, by - 9);
      }

      // Marquee / lasso
      if (press?.mode === "marquee") {
        const [x1, y1] = toScreen(press.startX, press.startY);
        const [x2, y2] = toScreen(press.curX, press.curY);
        ctx.fillStyle = pal.selectionFaint;
        ctx.strokeStyle = pal.selection;
        ctx.lineWidth = 1;
        ctx.setLineDash([4, 3]);
        ctx.fillRect(Math.min(x1, x2), Math.min(y1, y2), Math.abs(x2 - x1), Math.abs(y2 - y1));
        ctx.strokeRect(Math.min(x1, x2), Math.min(y1, y2), Math.abs(x2 - x1), Math.abs(y2 - y1));
        ctx.setLineDash([]);
      } else if (press?.mode === "lasso" && press.lasso.length > 1) {
        ctx.beginPath();
        press.lasso.forEach(([wx, wy], i) => {
          const [sx, sy] = toScreen(wx, wy);
          if (i === 0) ctx.moveTo(sx, sy);
          else ctx.lineTo(sx, sy);
        });
        ctx.closePath();
        ctx.fillStyle = pal.selectionFaint;
        ctx.fill();
        ctx.strokeStyle = pal.selection;
        ctx.setLineDash([4, 3]);
        ctx.lineWidth = 1;
        ctx.stroke();
        ctx.setLineDash([]);
      }

      drawCorrelationArcs();
      drawPredictedShiftOverlays();
      drawCipAndAtomNumberReadouts();

      ctx.restore();
    };

    const scheduler = new DemandScheduler(
      () => drawFrame(),
      (t) => {
        if (!readOnlyRef.current) setEphemeralTelemetry(t);
        callbacksRef.current.onTelemetry?.(t);
      },
    );
    schedulerRef.current = scheduler;
    scheduler.markDirty();

    const resizeObserver = new ResizeObserver(() => {
      refreshCachedRect();
      if (readOnlyRef.current && sceneRef.current && sceneRef.current.hitEntries.length > 0) {
        const s = sceneRef.current;
        fitBounds(s.boundsMinX, s.boundsMinY, s.boundsMaxX, s.boundsMaxY);
        return;
      }
      layer0DirtyRef.current = true;
      syncSelectionOverlay();
      scheduler.markDirty();
    });
    resizeObserver.observe(container);

    const onWindowResize = (): void => {
      refreshCachedRect();
      syncSelectionOverlay();
    };
    window.addEventListener("resize", onWindowResize);

    const detachTrackpad = attachDrawTrackpadNormalizer(canvas, {
      onPan: (dxPx, dyPx) => {
        const cam = cameraRef.current;
        cam.cx -= dxPx / cam.pxPerPt;
        cam.cy -= dyPx / cam.pxPerPt;
        layer0DirtyRef.current = true;
        syncSelectionOverlay();
        scheduler.markDirty();
      },
      onZoom: (factor, clientX, clientY) => {
        const before = screenToWorld(clientX, clientY);
        const cam = cameraRef.current;
        cam.pxPerPt = Math.max(0.8, Math.min(24, cam.pxPerPt * factor));
        const after = screenToWorld(clientX, clientY);
        cam.cx += before.x - after.x;
        cam.cy += before.y - after.y;
        layer0DirtyRef.current = true;
        syncZoomDisplay();
        syncSelectionOverlay();
        scheduler.markDirty();
      },
    });

    // ---------------------------------------------------------------------------------------
    // Pointer interaction (Desktop mouse/trackpad + iOS/iPadOS Touch & Apple Pencil)
    // ---------------------------------------------------------------------------------------
    const styleLen = (): number => getStyleSpec(styleIdRef.current).fixedBondLengthPt;
    const activeTouches = activeTouchesRef.current;
    const rejectedTouchIds = new Set<number>();
    let pinchState: { midX: number; midY: number; dist: number } | null = null;
    let longPressTimer: number | null = null;
    let longPressOrigin: { pointerId: number; clientX: number; clientY: number } | null = null;
    let lastSnapHapticKey: string | null = null;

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

    const cancelActivePress = (): void => {
      pressRef.current = null;
      snapGuideRef.current = null;
      chainBadgeRef.current = null;
      lastSnapHapticKey = null;
      setIsDraggingOverlay(false);
      wantPreview(null, null);
    };

    const anchorPinchFromTouches = (): void => {
      if (activeTouches.size < 2) {
        pinchState = null;
        return;
      }
      const iter = activeTouches.values();
      const p1 = iter.next().value as { x: number; y: number };
      const p2 = iter.next().value as { x: number; y: number };
      pinchState = {
        midX: 0.5 * (p1.x + p2.x),
        midY: 0.5 * (p1.y + p2.y),
        dist: Math.max(1, Math.hypot(p2.x - p1.x, p2.y - p1.y)),
      };
    };

    const openContextMenuAt = (clientX: number, clientY: number): void => {
      if (readOnlyRef.current || printLockRef.current) return;
      const rect = cachedRectRef.current;
      const localX = clientX - rect.left;
      const localY = clientY - rect.top;
      const world = screenToWorld(clientX, clientY);
      const hit = hitCacheRef.current.queryPoint(world.x, world.y, HIT_TOL_PT);
      setHoverChip(null);
      if (isAtomish(hit)) {
        const atomId = hitCacheRef.current.atomIdFor(hit.id);
        const atom = sceneJsonRef.current?.atoms?.find((a) => a.id === atomId);
        setCtxMenu({
          kind: "atom",
          targetId: atomId,
          wx: world.x,
          wy: world.y,
          rawX: localX,
          rawY: localY,
          sx: Math.max(8, Math.min(localX, Math.max(8, rect.width - 230))),
          sy: Math.max(8, Math.min(localY, Math.max(8, rect.height - 290))),
          label: atom?.label_override || atom?.element || "Atom",
        });
      } else if (hit?.kind === "bond") {
        setCtxMenu({
          kind: "bond",
          targetId: hit.id,
          wx: world.x,
          wy: world.y,
          rawX: localX,
          rawY: localY,
          sx: Math.max(8, Math.min(localX, Math.max(8, rect.width - 230))),
          sy: Math.max(8, Math.min(localY, Math.max(8, rect.height - 240))),
          label: "Bond",
        });
      } else if (hit?.kind === "arrow") {
        setCtxMenu({
          kind: "arrow",
          targetId: hit.id,
          wx: world.x,
          wy: world.y,
          rawX: localX,
          rawY: localY,
          sx: Math.max(8, Math.min(localX, Math.max(8, rect.width - 250))),
          sy: Math.max(8, Math.min(localY, Math.max(8, rect.height - 160))),
          label: "Reaction Arrow",
        });
      } else {
        setCtxMenu({
          kind: "empty",
          targetId: null,
          wx: world.x,
          wy: world.y,
          rawX: localX,
          rawY: localY,
          sx: Math.max(8, Math.min(localX, Math.max(8, rect.width - 230))),
          sy: Math.max(8, Math.min(localY, Math.max(8, rect.height - 190))),
        });
      }
    };

    const isOverActiveSelection = (hit: DecodedHitEntry | null, world: { x: number; y: number }): boolean => {
      const sel = selectionRef.current;
      if (setsSize(sel) === 0) return false;
      if (hit) {
        if (isSchemeHitKind(hit.kind)) {
          if (sel[OBJECT_SET[hit.kind]].has(hit.id)) return true;
        } else if (hit.kind === "bond") {
          if (sel.bonds.has(hit.id)) return true;
        } else if (sel.atoms.has(hitCacheRef.current.atomIdFor(hit.id))) {
          return true;
        }
      }
      const wbox = computeSelectionWorldBox(sel);
      if (!wbox) return false;
      return world.x >= wbox.minX - HIT_TOL_PT && world.x <= wbox.maxX + HIT_TOL_PT && world.y >= wbox.minY - HIT_TOL_PT && world.y <= wbox.maxY + HIT_TOL_PT;
    };

    const setCursor = (hit: DecodedHitEntry | null, localX?: number, localY?: number): void => {
      let c = "default";
      const handleHit =
        !readOnlyRef.current && !spacePanRef.current && localX !== undefined && localY !== undefined
          ? hitTestHandle(localX, localY)
          : null;
      if (readOnlyRef.current) {
        c = isAtomish(hit) ? "pointer" : "grab";
      } else if (spacePanRef.current) {
        c = "grab";
      } else if (handleHit) {
        c = handleHit.kind === "rotate" ? "grab" : handleHit.kind === "shape_resize" ? "nwse-resize" : "crosshair";
      } else {
        const tool = toolRef.current;
        if (tool === "text") c = isAtomish(hit) || hit?.kind === "textbox" ? "text" : "copy";
        else if (tool === "arrow" || tool === "shape" || tool === "stamp") c = hit?.kind === "arrow" ? "pointer" : "crosshair";
        else if (tool === "select" || tool === "lasso") {
          const sel = selectionRef.current;
          const onSel =
            hit !== null &&
            (isSchemeHitKind(hit.kind)
              ? sel[OBJECT_SET[hit.kind]].has(hit.id)
              : sel.atoms.has(hitCacheRef.current.atomIdFor(hit.id)) || sel.bonds.has(hit.id));
          c = hit ? (onSel ? "move" : "pointer") : tool === "lasso" ? "crosshair" : "default";
        } else c = hit ? "pointer" : "crosshair";
      }
      if (canvas.style.cursor !== c) canvas.style.cursor = c;
    };

    const atomsForSelection = (): Set<string> => {
      const sel = selectionRef.current;
      const out = new Set<string>(sel.atoms);
      for (const id of sel.bonds) {
        const b = hitCacheRef.current.bond(id);
        if (b) {
          out.add(b.a);
          out.add(b.b);
        }
      }
      return out;
    };

    const setKeyFor = (hit: DecodedHitEntry): keyof SelSets =>
      isSchemeHitKind(hit.kind) ? OBJECT_SET[hit.kind] : hit.kind === "bond" ? "bonds" : "atoms";

    const collectSelection = (additive: boolean, inside: (x: number, y: number) => boolean): SelSets => {
      const cache = hitCacheRef.current;
      const out = additive ? selectionRef.current : emptySets();
      for (const a of cache.allAtoms()) {
        if (inside(a.anchorX, a.anchorY)) out.atoms.add(a.id);
      }
      for (const b of cache.allBonds()) {
        if (out.atoms.has(b.a) && out.atoms.has(b.b)) out.bonds.add(b.id);
      }
      for (const o of cache.allObjects()) {
        if (!isSchemeHitKind(o.kind)) continue;
        const hitIt =
          o.kind === "shape"
            ? inside(o.minX, o.minY) && inside(o.maxX, o.minY) && inside(o.maxX, o.maxY) && inside(o.minX, o.maxY)
            : inside(0.5 * (o.minX + o.maxX), 0.5 * (o.minY + o.maxY));
        if (hitIt) out[OBJECT_SET[o.kind]].add(o.id);
      }
      return out;
    };

    const beginAlignment = (p: Press): void => {
      const cache = hitCacheRef.current;
      const sel = selectionRef.current;
      let minX = Infinity;
      let minY = Infinity;
      let maxX = -Infinity;
      let maxY = -Infinity;
      const grow = (x0: number, y0: number, x1: number, y1: number): void => {
        minX = Math.min(minX, x0);
        minY = Math.min(minY, y0);
        maxX = Math.max(maxX, x1);
        maxY = Math.max(maxY, y1);
      };
      for (const id of p.moveAtoms) {
        const a = cache.atom(id);
        if (a) grow(a.anchorX, a.anchorY, a.anchorX, a.anchorY);
      }
      for (const key of ["arrows", "texts", "shapes", "stamps"] as const) {
        for (const id of sel[key]) {
          const o = cache.object(id);
          if (o) grow(o.minX, o.minY, o.maxX, o.maxY);
        }
      }
      p.moveBox = Number.isFinite(minX) ? { minX, minY, maxX, maxY } : null;
      p.targets = cache.layoutUnits().filter((u) => {
        if (u.objectId !== null) {
          const o = cache.object(u.objectId);
          return !(o && isSchemeHitKind(o.kind) && sel[OBJECT_SET[o.kind]].has(u.objectId));
        }
        for (const a of u.atoms) if (p.moveAtoms.has(a)) return false;
        return true;
      });
      p.snapDx = 0;
      p.snapDy = 0;
      p.guides = [];
    };

    const updateAlignment = (p: Press): void => {
      let dx = p.curX - p.startX;
      let dy = p.curY - p.startY;
      const guides: AlignGuide[] = [];
      const box = p.moveBox;
      if (box) {
        const cx = 0.5 * (box.minX + box.maxX) + dx;
        const cy = 0.5 * (box.minY + box.maxY) + dy;
        let bestX: LayoutUnit | null = null;
        let bestY: LayoutUnit | null = null;
        let bx = ALIGN_SNAP_PT;
        let by = ALIGN_SNAP_PT;
        for (const u of p.targets) {
          const ux = 0.5 * (u.minX + u.maxX);
          const uy = 0.5 * (u.minY + u.maxY);
          if (Math.abs(ux - cx) <= bx) {
            bx = Math.abs(ux - cx);
            bestX = u;
          }
          if (Math.abs(uy - cy) <= by) {
            by = Math.abs(uy - cy);
            bestY = u;
          }
        }
        if (bestY) {
          const uy = 0.5 * (bestY.minY + bestY.maxY);
          dy += uy - cy;
          guides.push({
            axis: "h",
            at: uy,
            from: Math.min(bestY.minX, box.minX + dx) - 6,
            to: Math.max(bestY.maxX, box.maxX + dx) + 6,
          });
        }
        if (bestX) {
          const ux = 0.5 * (bestX.minX + bestX.maxX);
          dx += ux - cx;
          guides.push({
            axis: "v",
            at: ux,
            from: Math.min(bestX.minY, box.minY + dy) - 6,
            to: Math.max(bestX.maxY, box.maxY + dy) + 6,
          });
        }
      }
      p.snapDx = dx;
      p.snapDy = dy;
      p.guides = guides;
    };

    const commitClick = (p: Press): void => {
      if (readOnlyRef.current) {
        if (isAtomish(p.hit)) {
          callbacksRef.current.onAtomClick?.(hitCacheRef.current.atomIdFor(p.hit.id), p.alt);
        }
        return;
      }
      const tool = toolRef.current;
      const preset = presetRef.current;
      const ring = ringRef.current;
      const hit = p.hit;
      const emit = callbacksRef.current.onEdit;
      switch (tool) {
        case "select":
        case "lasso": {
          const sel = selectionRef.current;
          if (!hit) {
            if (!p.shift) selectionRef.current = emptySets();
          } else {
            const key = setKeyFor(hit);
            const id = key === "atoms" ? hitCacheRef.current.atomIdFor(hit.id) : hit.id;
            const set = sel[key];
            if (p.shift) {
              if (set.has(id)) set.delete(id);
              else set.add(id);
            } else {
              const next = emptySets();
              next[key].add(id);
              selectionRef.current = next;
            }
          }
          emitSelection();
          return;
        }
        case "bond":
          if (isAtomish(hit)) emit({ op: "bond_from_atom", atom_id: hit.id, preset });
          else if (hit?.kind === "bond") emit({ op: "bond_click", bond_id: hit.id, preset });
          else emit({ op: "bond_at_point", x: p.startX, y: p.startY, preset });
          if (isTouchOrPen(p.pointerType)) triggerOsiHaptic("light");
          return;
        case "ring":
          if (isAtomish(hit)) emit({ op: "ring_on_atom", ring, atom_id: hit.id });
          else if (hit?.kind === "bond") emit({ op: "fuse_ring", ring, bond_id: hit.id });
          else emit({ op: "stamp_ring", ring, x: p.startX, y: p.startY });
          if (isTouchOrPen(p.pointerType)) triggerOsiHaptic("light");
          return;
        case "chain":
          if (isAtomish(hit)) emit({ op: "bond_from_atom", atom_id: hit.id, preset: "single" });
          else emit({ op: "chain", from_atom_id: null, x: p.startX, y: p.startY, angle_deg: 0, bonds: 2 });
          if (isTouchOrPen(p.pointerType)) triggerOsiHaptic("light");
          return;
        case "text":
          if (isAtomish(hit)) {
            const a = hitCacheRef.current.atom(hit.id) ?? hit;
            openEditorAt(hitCacheRef.current.atomIdFor(hit.id), a.anchorX, a.anchorY);
          } else if (hit?.kind === "textbox") {
            openTextEditorRef.current(hit.id, hit.minX, hit.minY);
          } else if (hit?.kind === "arrow") {
            openArrowEditorRef.current(hit.id);
          } else if (p.shift) {
            openEditorAt(null, p.startX, p.startY);
          } else {
            openTextEditorRef.current(null, p.startX, p.startY);
          }
          return;
        case "arrow":
          if (hit?.kind === "arrow") {
            openArrowEditorRef.current(hit.id);
          } else {
            const len = DEFAULT_ARROW_BONDS * styleLen();
            emit({ op: "add_arrow", kind: arrowKindRef.current, x1: p.startX, y1: p.startY, x2: p.startX + len, y2: p.startY });
          }
          return;
        case "shape":
          callbacksRef.current.onHint?.("Drag a rectangle to place the frame");
          return;
        case "stamp":
          emit({
            op: "add_stamp",
            kind: stampKindRef.current,
            x: p.startX,
            y: p.startY,
            on_arrow_id: hit?.kind === "arrow" ? hit.id : null,
          });
          return;
        case "eraser":
          if (isAtomish(hit)) emit({ op: "erase_atom", atom_id: hit.id });
          else if (hit?.kind === "bond") emit({ op: "erase_bond", bond_id: hit.id });
          else if (hit && isSchemeHitKind(hit.kind)) {
            const sel = emptySets();
            sel[OBJECT_SET[hit.kind]].add(hit.id);
            const s2 = setsToSelection(sel);
            emit({
              op: "delete_selection",
              atom_ids: [],
              bond_ids: [],
              arrow_ids: s2.arrows,
              text_ids: s2.texts,
              shape_ids: s2.shapes,
              stamp_ids: s2.stamps,
            });
          }
          return;
      }
    };

    const beginDrag = (p: Press): void => {
      if (readOnlyRef.current) {
        p.mode = "pan";
        return;
      }
      const tool = toolRef.current;
      const hit = p.hit;
      wantPreview(null, null);
      setIsDraggingOverlay(true);
      if (tool === "bond") {
        if (hit?.kind === "bond") return;
        p.mode = "bond";
      } else if (tool === "chain") {
        p.mode = "chain";
      } else if (tool === "arrow") {
        p.mode = "arrow";
      } else if (tool === "shape") {
        p.mode = "shape";
      } else if (tool === "select" || tool === "lasso") {
        if (hit) {
          const sel = selectionRef.current;
          const key = setKeyFor(hit);
          const id = key === "atoms" ? hitCacheRef.current.atomIdFor(hit.id) : hit.id;
          if (!sel[key].has(id)) {
            const next = emptySets();
            if (key === "atoms" || key === "bonds") {
              const anchorAtom = key === "bonds" ? hitCacheRef.current.bond(id)?.a ?? id : id;
              const frag = hitCacheRef.current.fragmentOf(anchorAtom);
              next.atoms = frag.atoms;
              next.bonds = frag.bonds;
            } else {
              next[key].add(id);
            }
            selectionRef.current = next;
            emitSelection();
          }
          p.mode = "move";
          p.duplicate = p.alt;
          p.moveAtoms = atomsForSelection();
          beginAlignment(p);
        } else {
          p.mode = tool === "lasso" ? "lasso" : "marquee";
          p.lasso = [[p.startX, p.startY]];
        }
      }
    };

    const updateDrag = (p: Press): void => {
      if (p.mode === "handle" && p.handle) {
        if (p.handle.kind === "rotate") {
          const rect = cachedRectRef.current;
          const [pcx, pcy] = worldToScreen(p.handle.pivotX, p.handle.pivotY, rect.width, rect.height);
          const [curSx, curSy] = worldToScreen(p.curX, p.curY, rect.width, rect.height);
          const curRad = Math.atan2(curSy - pcy, curSx - pcx);
          const rawDeg = ((curRad - p.handle.startAngleRad) * 180) / Math.PI;
          p.handle.curDeg = p.shift ? rawDeg : Math.round(rawDeg / 15) * 15;
        }
        scheduler.markDirty();
        return;
      }
      if (p.mode === "bond") {
        const from = isAtomish(p.hit) ? hitCacheRef.current.atom(p.hit.id) ?? p.hit : null;
        const sx = from ? from.anchorX : p.startX;
        const sy = from ? from.anchorY : p.startY;
        const snap = hitCacheRef.current.computeSnapGuide(
          sx,
          sy,
          from ? hitCacheRef.current.atomIdFor(p.hit!.id) : null,
          p.curX,
          p.curY,
          styleLen(),
        );
        snapGuideRef.current = snap;
        if (isTouchOrPen(p.pointerType)) {
          const snapKey = snap.mergeTarget ? `merge:${snap.mergeTarget.id}` : `angle:${snap.snappedAngleDeg}`;
          if (snapKey !== lastSnapHapticKey) {
            lastSnapHapticKey = snapKey;
            triggerOsiHaptic("selection");
          }
        }
      } else if (p.mode === "chain") {
        const from = isAtomish(p.hit) ? hitCacheRef.current.atom(p.hit.id) ?? p.hit : null;
        const sx = from ? from.anchorX : p.startX;
        const sy = from ? from.anchorY : p.startY;
        const dist = Math.hypot(p.curX - sx, p.curY - sy);
        const step = (15 * Math.PI) / 180;
        const angle = Math.round(Math.atan2(p.curY - sy, p.curX - sx) / step) * 15;
        const bonds = Math.max(1, Math.min(40, Math.round(dist / (styleLen() * Math.cos(Math.PI / 6)))));
        const carbons = from ? bonds : bonds + 1;
        chainBadgeRef.current = { x: p.curX, y: p.curY, text: `C${carbons}` };
        if (isTouchOrPen(p.pointerType)) {
          const snapKey = `chain:${angle}:${bonds}`;
          if (snapKey !== lastSnapHapticKey) {
            lastSnapHapticKey = snapKey;
            triggerOsiHaptic("selection");
          }
        }
        const op: DrawOp = {
          op: "chain",
          from_atom_id: from ? p.hit!.id : null,
          x: p.startX,
          y: p.startY,
          angle_deg: angle,
          bonds,
        };
        wantPreview(`chain:${op.from_atom_id ?? `${p.startX.toFixed(2)},${p.startY.toFixed(2)}`}:${angle}:${bonds}`, op);
      } else if (p.mode === "arrow") {
        if (isCurvedArrowKind(arrowKindRef.current) && enableMechanismSnapRef.current && !p.alt) {
          const sink = findMechanismSnapTargets(
            p.curX,
            p.curY,
            "sink",
            p.mechStartSnap?.key ?? null,
            arrowKindRef.current === "curved_fishhook",
            hitCacheRef.current,
            sceneJsonRef.current,
            atomOutwardVectorsRef.current,
          ).active;
          p.mechEndSnap = sink;
          if (isTouchOrPen(p.pointerType)) {
            const snapKey = sink ? `mech_sink:${sink.key}` : `arrow:${snapArrowEnd(p).deg}`;
            if (snapKey !== lastSnapHapticKey) {
              lastSnapHapticKey = snapKey;
              triggerOsiHaptic("selection");
            }
          }
        } else {
          p.mechEndSnap = null;
          if (isTouchOrPen(p.pointerType)) {
            const snapKey = `arrow:${snapArrowEnd(p).deg}`;
            if (snapKey !== lastSnapHapticKey) {
              lastSnapHapticKey = snapKey;
              triggerOsiHaptic("selection");
            }
          }
        }
      } else if (p.mode === "move") {
        updateAlignment(p);
      } else if (p.mode === "lasso") {
        const last = p.lasso[p.lasso.length - 1]!;
        if (Math.hypot(last[0] - p.curX, last[1] - p.curY) * cameraRef.current.pxPerPt > 3) {
          p.lasso.push([p.curX, p.curY]);
        }
      }
      scheduler.markDirty();
    };

    const finishDrag = (p: Press): void => {
      setIsDraggingOverlay(false);
      const emit = callbacksRef.current.onEdit;
      const preset = presetRef.current;
      if (p.mode === "handle" && p.handle) {
        const h = p.handle;
        if (h.kind === "rotate" && Math.abs(h.curDeg) >= 1) {
          emit({
            op: "rotate_selection",
            selection: toSchemeSelection(setsToSelection(selectionRef.current)),
            angle_deg: h.curDeg,
            pivot_x: h.pivotX,
            pivot_y: h.pivotY,
          });
        } else if (h.kind === "arrow_start") {
          const snapStart =
            h.curved && enableMechanismSnapRef.current && !p.alt
              ? findMechanismSnapTargets(
                  p.curX,
                  p.curY,
                  "source",
                  null,
                  hitCacheRef.current.arrowCurve(h.id)?.kind === "curved_fishhook",
                  hitCacheRef.current,
                  sceneJsonRef.current,
                  atomOutwardVectorsRef.current,
                ).active
              : null;
          emit({
            op: "set_arrow_geometry",
            id: h.id,
            start_x: snapStart ? snapStart.x : p.curX,
            start_y: snapStart ? snapStart.y : p.curY,
            end_x: h.endX,
            end_y: h.endY,
            control_x: h.ctrlX,
            control_y: h.ctrlY,
          });
        } else if (h.kind === "arrow_end") {
          const snapEnd =
            h.curved && enableMechanismSnapRef.current && !p.alt
              ? findMechanismSnapTargets(
                  p.curX,
                  p.curY,
                  "sink",
                  null,
                  hitCacheRef.current.arrowCurve(h.id)?.kind === "curved_fishhook",
                  hitCacheRef.current,
                  sceneJsonRef.current,
                  atomOutwardVectorsRef.current,
                ).active
              : null;
          emit({
            op: "set_arrow_geometry",
            id: h.id,
            start_x: h.startX,
            start_y: h.startY,
            end_x: snapEnd ? snapEnd.x : p.curX,
            end_y: snapEnd ? snapEnd.y : p.curY,
            control_x: h.ctrlX,
            control_y: h.ctrlY,
          });
        } else if (h.kind === "arrow_ctrl") {
          emit({
            op: "set_arrow_geometry",
            id: h.id,
            start_x: h.startX,
            start_y: h.startY,
            end_x: h.endX,
            end_y: h.endY,
            control_x: p.curX,
            control_y: p.curY,
          });
        } else if (h.kind === "shape_resize") {
          const minX = h.corner.includes("w") ? Math.min(p.curX, h.origMaxX - 6) : h.origMinX;
          const maxX = h.corner.includes("e") ? Math.max(p.curX, h.origMinX + 6) : h.origMaxX;
          const minY = h.corner.includes("n") ? Math.min(p.curY, h.origMaxY - 6) : h.origMinY;
          const maxY = h.corner.includes("s") ? Math.max(p.curY, h.origMinY + 6) : h.origMaxY;
          emit({
            op: "set_shape_geometry",
            id: h.id,
            x: minX,
            y: minY,
            width: Math.max(8, maxX - minX),
            height: Math.max(8, maxY - minY),
          });
        } else if (h.kind === "stamp_scale") {
          const rect = cachedRectRef.current;
          const [scx, scy] = worldToScreen(h.cx, h.cy, rect.width, rect.height);
          const [ccx, ccy] = worldToScreen(p.curX, p.curY, rect.width, rect.height);
          const dist = Math.max(8, Math.hypot(ccx - scx, ccy - scy));
          const nextScale = Math.max(0.4, Math.min(3.5, (h.origScale * dist) / h.startDist));
          emit({ op: "set_stamp_scale", id: h.id, scale: Number(nextScale.toFixed(2)) });
        }
        return;
      }

      if (p.mode === "bond") {
        const snap = snapGuideRef.current;
        if (snap) {
          if (isAtomish(p.hit)) {
            emit({
              op: "bond_from_atom",
              atom_id: p.hit.id,
              preset,
              angle_deg: snap.mergeTarget ? null : snap.snappedAngleDeg,
              to_atom_id: snap.mergeTarget ? snap.mergeTarget.id : null,
            });
          } else {
            emit({ op: "bond_at_point", x: p.startX, y: p.startY, preset, angle_deg: snap.snappedAngleDeg });
          }
          if (isTouchOrPen(p.pointerType)) triggerOsiHaptic("light");
        }
      } else if (p.mode === "chain") {
        const key = wantedPreviewRef.current?.key;
        const from = isAtomish(p.hit) ? hitCacheRef.current.atom(p.hit.id) ?? p.hit : null;
        const sx = from ? from.anchorX : p.startX;
        const sy = from ? from.anchorY : p.startY;
        const dist = Math.hypot(p.curX - sx, p.curY - sy);
        const angle = Math.round(Math.atan2(p.curY - sy, p.curX - sx) / ((15 * Math.PI) / 180)) * 15;
        const bonds = Math.max(1, Math.min(40, Math.round(dist / (styleLen() * Math.cos(Math.PI / 6)))));
        if (key !== undefined) {
          emit({
            op: "chain",
            from_atom_id: from ? p.hit!.id : null,
            x: p.startX,
            y: p.startY,
            angle_deg: angle,
            bonds,
          });
          if (isTouchOrPen(p.pointerType)) triggerOsiHaptic("light");
        }
      } else if (p.mode === "marquee") {
        const minX = Math.min(p.startX, p.curX);
        const maxX = Math.max(p.startX, p.curX);
        const minY = Math.min(p.startY, p.curY);
        const maxY = Math.max(p.startY, p.curY);
        const inRect = (x: number, y: number): boolean => x >= minX && x <= maxX && y >= minY && y <= maxY;
        selectionRef.current = collectSelection(p.shift, inRect);
        emitSelection();
      } else if (p.mode === "lasso") {
        const poly = p.lasso;
        const inside = (x: number, y: number): boolean => {
          let c = false;
          for (let i = 0, j = poly.length - 1; i < poly.length; j = i++) {
            const [xi, yi] = poly[i]!;
            const [xj, yj] = poly[j]!;
            if (yi > y !== yj > y && x < ((xj - xi) * (y - yi)) / (yj - yi + 1e-12) + xi) c = !c;
          }
          return c;
        };
        selectionRef.current = collectSelection(p.shift, inside);
        emitSelection();
      } else if (p.mode === "move") {
        const dx = p.snapDx;
        const dy = p.snapDy;
        const selection = toSchemeSelection(setsToSelection(selectionRef.current));
        if (setsSize(selectionRef.current) > 0) {
          const objects = selection.arrow_ids.length + selection.text_ids.length + selection.shape_ids.length + selection.stamp_ids.length;
          if (p.duplicate) {
            if (Math.hypot(dx, dy) > 0.05) {
              emit({ op: "duplicate_selection", selection, dx, dy });
            }
          } else if (Math.hypot(dx, dy) > 0.05) {
            if (objects === 0 && p.moveAtoms.size > 0) emit({ op: "move_atoms", atom_ids: [...p.moveAtoms], dx, dy });
            else emit({ op: "move_selection", selection, dx, dy });
          }
        }
      } else if (p.mode === "arrow") {
        const snappedSink =
          isCurvedArrowKind(arrowKindRef.current) && enableMechanismSnapRef.current && !p.alt
            ? p.mechEndSnap ??
              findMechanismSnapTargets(
                p.curX,
                p.curY,
                "sink",
                p.mechStartSnap?.key ?? null,
                arrowKindRef.current === "curved_fishhook",
                hitCacheRef.current,
                sceneJsonRef.current,
                atomOutwardVectorsRef.current,
              ).active
            : null;
        const end = snappedSink ? { x: snappedSink.x, y: snappedSink.y } : snapArrowEnd(p);
        if (Math.hypot(end.x - p.startX, end.y - p.startY) >= 2) {
          emit({ op: "add_arrow", kind: arrowKindRef.current, x1: p.startX, y1: p.startY, x2: end.x, y2: end.y });
          if (snappedSink && isTouchOrPen(p.pointerType)) triggerOsiHaptic("light");
        }
      } else if (p.mode === "shape") {
        if (Math.abs(p.curX - p.startX) >= 2 && Math.abs(p.curY - p.startY) >= 2) {
          const shTool = shapeToolRef.current;
          emit({
            op: "add_shape",
            shape: shTool,
            x1: p.startX,
            y1: p.startY,
            x2: p.curX,
            y2: p.curY,
            title: shTool === "header_bar" ? "**Header**" : null,
          });
        }
      }
      snapGuideRef.current = null;
      chainBadgeRef.current = null;
      lastSnapHapticKey = null;
      wantPreview(null, null);
    };

    const scheduleHoverChip = (hit: DecodedHitEntry | null, localX: number, localY: number): void => {
      if (hoverChipTimerRef.current !== null) {
        window.clearTimeout(hoverChipTimerRef.current);
        hoverChipTimerRef.current = null;
      }
      setHoverChip(null);
      if (readOnlyRef.current || printLockRef.current || !hit) return;
      const warn = showWarningsRef.current
        ? findWarningForHit(hit, warningsRef.current, hitCacheRef.current)
        : null;
      const desc = describeHoverEntry(hit, sceneJsonRef.current, hitCacheRef.current, {
        showCip: showCipLabelsRef.current,
        showAtomNumbers: showAtomNumbersRef.current,
      });
      const chipText = warn ? `${WARNING_COLORS[warn.severity].icon} ${warn.title}` : desc.chip;
      if (!chipText) return;
      const delayMs = warn ? 110 : 350;
      const severity = warn?.severity;
      hoverChipTimerRef.current = window.setTimeout(() => {
        if (hoveredRef.current?.id === hit.id && !pressRef.current) {
          setHoverChip({ text: chipText, severity, x: localX + 14, y: localY + 14 });
        }
      }, delayMs);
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
          if (pressRef.current?.pointerId === e.pointerId) cancelActivePress();
          if (longPressOrigin?.pointerId === e.pointerId) cancelLongPress();
          if (activeTouches.size < 2) pinchState = null;
          else anchorPinchFromTouches();
          scheduler.markDirty();
          return;
        }
        if (activeTouches.has(e.pointerId)) {
          activeTouches.set(e.pointerId, { x: e.clientX, y: e.clientY });
        }
        if (pinchState && activeTouches.size >= 2) {
          const iter = activeTouches.values();
          const p1 = iter.next().value as { x: number; y: number };
          const p2 = iter.next().value as { x: number; y: number };
          const newMidX = 0.5 * (p1.x + p2.x);
          const newMidY = 0.5 * (p1.y + p2.y);
          const newDist = Math.max(1, Math.hypot(p2.x - p1.x, p2.y - p1.y));
          const cam = cameraRef.current;
          cam.cx -= (newMidX - pinchState.midX) / cam.pxPerPt;
          cam.cy -= (newMidY - pinchState.midY) / cam.pxPerPt;
          if (pinchState.dist >= 8 && newDist >= 8) {
            const factor = newDist / pinchState.dist;
            if (Number.isFinite(factor) && factor > 0 && Math.abs(factor - 1) > 1e-4) {
              const before = screenToWorld(newMidX, newMidY);
              cam.pxPerPt = Math.max(0.8, Math.min(24, cam.pxPerPt * factor));
              const after = screenToWorld(newMidX, newMidY);
              cam.cx += before.x - after.x;
              cam.cy += before.y - after.y;
            }
          }
          pinchState = { midX: newMidX, midY: newMidY, dist: newDist };
          layer0DirtyRef.current = true;
          syncZoomDisplay();
          syncSelectionOverlay();
          scheduler.markDirty();
          return;
        }
        if (!pressRef.current) return;
      }

      if (longPressOrigin && longPressOrigin.pointerId === e.pointerId) {
        if (Math.hypot(e.clientX - longPressOrigin.clientX, e.clientY - longPressOrigin.clientY) > LONG_PRESS_MOVE_SLOP_PX) {
          cancelLongPress();
        }
      }

      const rect = cachedRectRef.current;
      const localX = e.clientX - rect.left;
      const localY = e.clientY - rect.top;
      const world = screenToWorld(e.clientX, e.clientY);
      lastWorldRef.current = world;
      const p = pressRef.current;
      if (p) {
        if (p.pointerId !== e.pointerId) return;
        if (hoverChipTimerRef.current !== null) {
          window.clearTimeout(hoverChipTimerRef.current);
          hoverChipTimerRef.current = null;
        }
        setHoverChip(null);
        if (p.mode === "pan") {
          if (spacePanRef.current && Math.hypot(e.clientX - p.startClientX, e.clientY - p.startClientY) > CLICK_SLOP_PX) {
            callbacksRef.current.onSpacePanUsed?.();
          }
          const cam = cameraRef.current;
          cam.cx = p.origCx - (e.clientX - p.startClientX) / cam.pxPerPt;
          cam.cy = p.origCy - (e.clientY - p.startClientY) / cam.pxPerPt;
          layer0DirtyRef.current = true;
          syncSelectionOverlay();
          scheduler.markDirty();
          return;
        }
        p.curX = world.x;
        p.curY = world.y;
        if (p.mode === "arrow" || p.mode === "handle") {
          p.alt = e.altKey;
          p.shift = e.shiftKey;
        }
        if (p.mode === "pending") {
          const dragSlop =
            p.pointerType === "touch"
              ? LONG_PRESS_MOVE_SLOP_PX
              : p.pointerType === "pen"
                ? PEN_DRAG_SLOP_PX
                : CLICK_SLOP_PX;
          if (Math.hypot(e.clientX - p.startClientX, e.clientY - p.startClientY) > dragSlop) {
            cancelLongPress();
            beginDrag(p);
          }
        }
        if (p.mode !== "pending") updateDrag(p);
        publishHover(hoveredRef.current, world);
        return;
      }

      // Hover path: drives desktop mouse hover AND Apple Pencil Hover Preview (pointerType === "pen", buttons === 0)
      const hit = hitCacheRef.current.queryPoint(world.x, world.y, HIT_TOL_PT);
      const prev = hoveredRef.current;
      if (hit?.id !== prev?.id || hit?.kind !== prev?.kind) {
        hoveredRef.current = hit;
        scheduler.markDirty();
        scheduleHoverChip(hit, localX, localY);
        if (
          hit &&
          e.pointerType === "pen" &&
          e.buttons === 0 &&
          (toolRef.current === "bond" || toolRef.current === "ring" || toolRef.current === "chain") &&
          (isAtomish(hit) || hit.kind === "bond")
        ) {
          triggerOsiHaptic("selection");
        }
      }
      updateHoverPreview(hit, world);
      if (
        !readOnlyRef.current &&
        !printLockRef.current &&
        toolRef.current === "arrow" &&
        isCurvedArrowKind(arrowKindRef.current) &&
        enableMechanismSnapRef.current
      ) {
        scheduler.markDirty();
      }
      setCursor(hit, localX, localY);
      publishHover(hit, world);
    };

    const onPointerDown = (e: PointerEvent): void => {
      setCtxMenu(null);
      setZoomMenuOpen(false);
      setMiniPopover("none");
      setHoverChip(null);

      if (e.pointerType === "pen") {
        activePenIdRef.current = e.pointerId;
        lastPenActiveMsRef.current = performance.now();
        for (const tid of activeTouches.keys()) rejectedTouchIds.add(tid);
        activeTouches.clear();
        pinchState = null;
        // Cancel incidental single-finger palm touch if Apple Pencil touches down
        if (pressRef.current?.pointerType === "touch") {
          cancelLongPress();
          cancelActivePress();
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
          cancelActivePress();
          anchorPinchFromTouches();
          scheduler.markDirty();
          return;
        }
      }

      if (e.button !== 0 && e.button !== 1) return;
      const pan = spacePanRef.current || e.button === 1;
      if (printLockRef.current && !pan) return;
      canvas.setPointerCapture(e.pointerId);
      const rect = cachedRectRef.current;
      const localX = e.clientX - rect.left;
      const localY = e.clientY - rect.top;
      const world = screenToWorld(e.clientX, e.clientY);
      const cam = cameraRef.current;
      const pointerType = e.pointerType || "mouse";
      lastSnapHapticKey = null;

      const handleHit = !pan ? hitTestHandle(localX, localY) : null;
      if (handleHit) {
        setIsDraggingOverlay(true);
        pressRef.current = {
          mode: "handle",
          pointerId: e.pointerId,
          pointerType,
          startClientX: e.clientX,
          startClientY: e.clientY,
          startX: world.x,
          startY: world.y,
          curX: world.x,
          curY: world.y,
          hit: null,
          shift: e.shiftKey,
          alt: e.altKey,
          origCx: cam.cx,
          origCy: cam.cy,
          lasso: [],
          moveAtoms: new Set(),
          duplicate: false,
          snapDx: 0,
          snapDy: 0,
          moveBox: null,
          targets: [],
          guides: [],
          handle: handleHit,
        };
        return;
      }

      const downHit = pan ? null : hitCacheRef.current.queryPoint(world.x, world.y, HIT_TOL_PT);
      const mechStartSnap =
        !pan &&
        !readOnlyRef.current &&
        !e.altKey &&
        toolRef.current === "arrow" &&
        isCurvedArrowKind(arrowKindRef.current) &&
        enableMechanismSnapRef.current
          ? findMechanismSnapTargets(
              world.x,
              world.y,
              "source",
              null,
              arrowKindRef.current === "curved_fishhook",
              hitCacheRef.current,
              sceneJsonRef.current,
              atomOutwardVectorsRef.current,
            ).active
          : null;
      pressRef.current = {
        mode: pan ? "pan" : "pending",
        pointerId: e.pointerId,
        pointerType,
        startClientX: e.clientX,
        startClientY: e.clientY,
        startX: mechStartSnap ? mechStartSnap.x : world.x,
        startY: mechStartSnap ? mechStartSnap.y : world.y,
        curX: world.x,
        curY: world.y,
        hit: downHit,
        shift: e.shiftKey,
        alt: e.altKey,
        origCx: cam.cx,
        origCy: cam.cy,
        lasso: [],
        moveAtoms: new Set(),
        duplicate: false,
        snapDx: 0,
        snapDy: 0,
        moveBox: null,
        targets: [],
        guides: [],
        mechStartSnap,
        mechEndSnap: null,
      };
      if (pan) canvas.style.cursor = "grabbing";

      // 500ms Long-Press Context Menu on touch / stationary Apple Pencil
      if (!pan && !readOnlyRef.current && !printLockRef.current && isTouchOrPen(pointerType)) {
        cancelLongPress();
        const originPointerId = e.pointerId;
        const originClientX = e.clientX;
        const originClientY = e.clientY;
        const originWorld = world;
        longPressOrigin = { pointerId: originPointerId, clientX: originClientX, clientY: originClientY };
        longPressTimer = window.setTimeout(() => {
          longPressTimer = null;
          longPressOrigin = null;
          const activePress = pressRef.current;
          if (
            !activePress ||
            activePress.pointerId !== originPointerId ||
            activePress.mode !== "pending" ||
            pinchState !== null ||
            activeTouches.size > 1
          ) {
            return;
          }
          const lpHit = activePress.hit;
          const canOpenMenu =
            isAtomish(lpHit) ||
            lpHit?.kind === "bond" ||
            isOverActiveSelection(lpHit, originWorld) ||
            toolRef.current === "select" ||
            toolRef.current === "lasso";
          if (!canOpenMenu) return;
          cancelActivePress();
          triggerOsiHaptic("medium");
          openContextMenuAt(originClientX, originClientY);
          scheduler.markDirty();
        }, LONG_PRESS_MS);
      }
    };

    const onPointerUp = (e: PointerEvent): void => {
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
      const p = pressRef.current;
      if (!p || p.pointerId !== e.pointerId) return;
      pressRef.current = null;
      if (p.mode === "pending") commitClick(p);
      else if (p.mode !== "pan") finishDrag(p);
      else setIsDraggingOverlay(false);
      scheduler.markDirty();
      refreshHover();
    };

    const onPointerCancel = (e: PointerEvent): void => {
      if (canvas.hasPointerCapture(e.pointerId)) {
        canvas.releasePointerCapture(e.pointerId);
      }
      if (e.pointerType === "pen" && activePenIdRef.current === e.pointerId) {
        activePenIdRef.current = null;
        lastPenActiveMsRef.current = performance.now();
      }
      if (e.pointerType === "touch") {
        rejectedTouchIds.delete(e.pointerId);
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
      if (pressRef.current && pressRef.current.pointerId !== e.pointerId) return;
      cancelActivePress();
      scheduler.markDirty();
    };

    const onDoubleClick = (e: MouseEvent): void => {
      if (readOnlyRef.current || printLockRef.current) return;
      const tool = toolRef.current;
      const world = screenToWorld(e.clientX, e.clientY);
      const hit = hitCacheRef.current.queryPoint(world.x, world.y, HIT_TOL_PT);
      if (hit?.kind === "arrow" && (tool === "select" || tool === "lasso" || tool === "arrow")) {
        openArrowEditorRef.current(hit.id);
        return;
      }
      if (hit?.kind === "textbox" && (tool === "select" || tool === "lasso")) {
        openTextEditorRef.current(hit.id, hit.minX, hit.minY);
        return;
      }
      if (tool !== "select" && tool !== "lasso") return;
      if (!hit || isSchemeHitKind(hit.kind)) return;
      const atomId =
        hit.kind === "bond" ? hitCacheRef.current.bond(hit.id)?.a : hitCacheRef.current.atomIdFor(hit.id);
      if (!atomId) return;
      const frag = hitCacheRef.current.fragmentOf(atomId);
      const next = e.shiftKey ? selectionRef.current : emptySets();
      for (const id of frag.atoms) next.atoms.add(id);
      for (const id of frag.bonds) next.bonds.add(id);
      selectionRef.current = next;
      emitSelection();
    };

    const onContextMenu = (e: MouseEvent): void => {
      if (readOnlyRef.current || printLockRef.current) return;
      e.preventDefault();
      openContextMenuAt(e.clientX, e.clientY);
    };

    const onPointerLeave = (): void => {
      lastWorldRef.current = null;
      if (hoverChipTimerRef.current !== null) {
        window.clearTimeout(hoverChipTimerRef.current);
        hoverChipTimerRef.current = null;
      }
      setHoverChip(null);
      if (hoveredRef.current !== null) {
        hoveredRef.current = null;
        scheduler.markDirty();
      }
      if (!pressRef.current) wantPreview(null, null);
      publishHover(null, null);
    };

    canvas.addEventListener("pointermove", onPointerMove);
    canvas.addEventListener("pointerdown", onPointerDown);
    canvas.addEventListener("pointerup", onPointerUp);
    canvas.addEventListener("pointercancel", onPointerCancel);
    canvas.addEventListener("pointerleave", onPointerLeave);
    canvas.addEventListener("dblclick", onDoubleClick);
    canvas.addEventListener("contextmenu", onContextMenu);

    return () => {
      resizeObserver.disconnect();
      window.removeEventListener("resize", onWindowResize);
      detachTrackpad();
      canvas.removeEventListener("pointermove", onPointerMove);
      canvas.removeEventListener("pointerdown", onPointerDown);
      canvas.removeEventListener("pointerup", onPointerUp);
      canvas.removeEventListener("pointercancel", onPointerCancel);
      canvas.removeEventListener("pointerleave", onPointerLeave);
      canvas.removeEventListener("dblclick", onDoubleClick);
      canvas.removeEventListener("contextmenu", onContextMenu);
      if (hoverChipTimerRef.current !== null) window.clearTimeout(hoverChipTimerRef.current);
      if (flashTimerRef.current !== null) window.clearTimeout(flashTimerRef.current);
      cancelLongPress();
      activeTouches.clear();
      rejectedTouchIds.clear();
      if (!readOnlyRef.current) {
        setEphemeralHover(null, null, null);
      }
      refreshHoverRef.current = () => {};
      scheduler.dispose();
    };
  }, []);

  const closeEditor = (): void => setEditor(null);

  const commitEditor = async (text: string, below?: string): Promise<boolean> => {
    const ed = editorRef.current;
    editorRef.current = null;
    setEditor(null);
    if (!ed) return true;
    const emit = async (op: DrawOp): Promise<boolean> => (await callbacksRef.current.onEdit(op)) !== false;
    if (ed.kind === "label") {
      const clean = text.trim();
      if (clean.length === 0) return true;
      return emit({ op: "set_label", atom_id: ed.atomId, x: ed.wx, y: ed.wy, text: clean });
    } else if (ed.kind === "text") {
      const clean = text.trim();
      if (clean.length === 0) return true;
      if (ed.textId) {
        return emit({
          op: "set_style",
          selection: toSchemeSelection({ ...EMPTY_DRAW_SELECTION, texts: [ed.textId] }),
          patch: { markup: clean },
        });
      } else {
        return emit({ op: "add_text_box", x: ed.wx, y: ed.wy, markup: clean });
      }
    } else {
      return emit({
        op: "set_style",
        selection: toSchemeSelection({ ...EMPTY_DRAW_SELECTION, arrows: [ed.arrowId] }),
        patch: { above: text, below: below ?? "" },
      });
    }
  };

  const inputKeys = (e: React.KeyboardEvent<HTMLInputElement>): void => {
    e.stopPropagation();
    if (e.key === "Enter") void commitEditor(labelDraft, belowDraft);
    else if (e.key === "Escape") {
      labelCancelledRef.current = true;
      closeEditor();
    }
  };

  const textareaKeys = (e: React.KeyboardEvent<HTMLTextAreaElement>): void => {
    e.stopPropagation();
    if (e.key === "Enter" && (!e.shiftKey || e.metaKey || e.ctrlKey)) {
      e.preventDefault();
      void commitEditor(labelDraft, belowDraft);
    } else if (e.key === "Escape") {
      labelCancelledRef.current = true;
      closeEditor();
    }
  };

  const miniVisible = Boolean(
    selectionBoxScreen && !isDraggingOverlay && !readOnly && !printPreviewLock && !editor && !ctxMenu,
  );

  // Measure floating mini-toolbar width/height so horizontal clamping & rotation-knob clearance are exact
  useLayoutEffect(() => {
    const el = miniBarRef.current;
    if (!miniVisible || !el) return;
    const measure = (): void => {
      const r = el.getBoundingClientRect();
      setMiniBarSize((prev) =>
        Math.abs(prev.width - r.width) > 0.5 || Math.abs(prev.height - r.height) > 0.5
          ? { width: r.width, height: r.height }
          : prev,
      );
    };
    measure();
    const ro = new ResizeObserver(measure);
    ro.observe(el);
    return () => ro.disconnect();
  }, [miniVisible, selectionBoxScreen]);

  // Clamp right-click context menu inside viewport-stage using measured dimensions
  useLayoutEffect(() => {
    if (!ctxMenu || !ctxMenuRef.current) return;
    const stageRect = containerRef.current?.getBoundingClientRect() ?? cachedRectRef.current;
    const menuRect = ctxMenuRef.current.getBoundingClientRect();
    const clampedX = Math.max(8, Math.min(ctxMenu.rawX, Math.max(8, stageRect.width - menuRect.width - 8)));
    const clampedY = Math.max(8, Math.min(ctxMenu.rawY, Math.max(8, stageRect.height - menuRect.height - 8)));
    if (Math.abs(clampedX - ctxMenu.sx) > 0.5 || Math.abs(clampedY - ctxMenu.sy) > 0.5) {
      setCtxMenu((prev) => (prev ? { ...prev, sx: clampedX, sy: clampedY } : null));
    }
  }, [ctxMenu]);

  // Clamped screen coordinates for the floating contextual mini-toolbar
  const miniBarStyle = useMemo<React.CSSProperties | null>(() => {
    if (!miniVisible || !selectionBoxScreen) {
      return null;
    }
    const rect = containerRef.current?.getBoundingClientRect() ?? cachedRectRef.current;
    const barW = miniBarSize.width > 0 ? miniBarSize.width : 360;
    const barH = miniBarSize.height > 0 ? miniBarSize.height : 34;
    const cx = 0.5 * (selectionBoxScreen.minX + selectionBoxScreen.maxX);
    // Rotation knob sits at minY - 20 (radius 4.5 => top at minY - 24.5); keep >= 10px above it or flip below.
    const desiredTop = selectionBoxScreen.minY - Math.max(68, barH + 34);
    const flippedTop = Math.min(Math.max(46, rect.height - barH - 12), selectionBoxScreen.maxY + 14);
    const isFlipped = desiredTop < 46;
    let top = isFlipped ? flippedTop : desiredTop;
    const effectiveW = Math.min(barW, Math.max(0, rect.width - 16));
    const halfW = effectiveW * 0.5;
    const zoomHudTop = rect.height - 48;
    const zoomHudRight = 156;
    let minLeftEdge = 8;
    if (isFlipped && top + barH > zoomHudTop) {
      if (rect.width >= effectiveW + zoomHudRight + 8) {
        minLeftEdge = zoomHudRight;
      } else {
        top = Math.max(46, zoomHudTop - barH - 4);
      }
    }
    const left =
      rect.width <= effectiveW + minLeftEdge + 8
        ? Math.max(8 + halfW, rect.width * 0.5)
        : Math.max(minLeftEdge + halfW, Math.min(rect.width - 8 - halfW, cx));
    return { left, top };
  }, [miniVisible, selectionBoxScreen, miniBarSize]);

  const currentSel = setsToSelection(selectionRef.current);
  const firstBond = sceneJson?.bonds?.find((b) => b.id === currentSel.bonds[0]);

  useEffect(() => {
    if (!ctxMenu && !zoomMenuOpen && miniPopover === "none" && !atomPropsPopover) return;
    const onDocKeyDown = (e: KeyboardEvent): void => {
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopPropagation();
        setCtxMenu(null);
        setZoomMenuOpen(false);
        setMiniPopover("none");
        setAtomPropsPopover(null);
      }
    };
    const onDocPointerDown = (e: PointerEvent): void => {
      const target = e.target as Node | null;
      if (!target) return;
      if (ctxMenuRef.current?.contains(target)) return;
      if (miniBarRef.current?.contains(target)) return;
      if (zoomHudRef.current?.contains(target)) return;
      if (atomPropsPopoverRef.current?.contains(target)) return;
      setCtxMenu(null);
      setZoomMenuOpen(false);
      setMiniPopover("none");
      setAtomPropsPopover(null);
    };
    document.addEventListener("keydown", onDocKeyDown, true);
    document.addEventListener("pointerdown", onDocPointerDown, true);
    return () => {
      document.removeEventListener("keydown", onDocKeyDown, true);
      document.removeEventListener("pointerdown", onDocPointerDown, true);
    };
  }, [ctxMenu, zoomMenuOpen, miniPopover, atomPropsPopover]);

  // Enter-free type-on-hover abbreviation buffer + synthesis shortcuts (0, Shift+F, Mod+E, ', /, Shift+Mod+A)
  useEffect(() => {
    if (readOnly) return;

    const clearHoverBuffer = (): void => {
      if (hoverAbbrevTimerRef.current !== null) {
        window.clearTimeout(hoverAbbrevTimerRef.current);
        hoverAbbrevTimerRef.current = null;
      }
      hoverAbbrevRef.current = null;
      setHoverAbbrevState(null);
    };

    const flashAtomNow = (atomId: string): void => {
      flashRef.current = { id: atomId, until: performance.now() + 260 };
      if (flashTimerRef.current !== null) window.clearTimeout(flashTimerRef.current);
      flashTimerRef.current = window.setTimeout(() => {
        flashRef.current = null;
        markDirty();
      }, 280);
      markDirty();
    };

    const commitHoverBuffer = (): void => {
      const buf = hoverAbbrevRef.current;
      clearHoverBuffer();
      if (!buf || !buf.raw.trim()) return;
      const raw = buf.raw.trim();
      if (raw.length === 1) {
        const singleAction = lookupSingleCharHoverAtomAction(raw.toLowerCase());
        if (singleAction && callbacksRef.current.onAction) {
          callbacksRef.current.onAction(singleAction, buf.atomId);
          flashAtomNow(buf.atomId);
          return;
        }
      }
      const canonical = canonicalizeHoverAbbrev(raw);
      if (!canonical) return;
      if (callbacksRef.current.onCommitHoverAbbrev) {
        callbacksRef.current.onCommitHoverAbbrev(buf.atomId, canonical);
      } else {
        void callbacksRef.current.onEdit({
          op: "set_label",
          atom_id: buf.atomId,
          x: buf.wx,
          y: buf.wy,
          text: canonical,
        });
      }
      flashAtomNow(buf.atomId);
      callbacksRef.current.onHint?.(`Applied ${canonical} · ⌘Z`);
    };

    const scheduleBufferCommit = (delayMs: number): void => {
      if (hoverAbbrevTimerRef.current !== null) {
        window.clearTimeout(hoverAbbrevTimerRef.current);
      }
      hoverAbbrevTimerRef.current = window.setTimeout(() => {
        commitHoverBuffer();
      }, delayMs);
    };

    const openAtomPropsFor = (atomId: string): void => {
      const hit = hitCacheRef.current.atom(atomId);
      const atomJson = sceneJsonRef.current?.atoms?.find((a) => a.id === atomId);
      const wx = hit?.anchorX ?? atomJson?.position?.x ?? 0;
      const wy = hit?.anchorY ?? atomJson?.position?.y ?? 0;
      const [sxRaw, syRaw] = worldToLocalPx(wx, wy);
      const rect = cachedRectRef.current;
      const sx = Math.max(12, Math.min(Math.max(12, rect.width - 216), sxRaw + 16));
      const sy = Math.max(12, Math.min(Math.max(12, rect.height - 150), syRaw - 24));
      const rawCharge = (atomJson as { readonly formal_charge?: number; readonly charge?: number } | undefined);
      setAtomPropsPopover({
        atomId,
        label: atomJson?.label_override ?? atomJson?.element ?? "C",
        charge: rawCharge?.formal_charge ?? rawCharge?.charge ?? 0,
        wx,
        wy,
        sx,
        sy,
      });
    };

    const onCaptureKeyDown = (e: KeyboardEvent): void => {
      if (readOnlyRef.current || printLockRef.current || editorOpenRef.current || ctxMenuOpenRef.current) return;
      if (isEditableElement(e.target)) return;
      if (pressRef.current && pressRef.current.mode !== "pending") return;

      const isMac = typeof navigator !== "undefined" && navigator.platform.toUpperCase().includes("MAC");
      const mod = isMac ? e.metaKey : e.ctrlKey;
      const hovered = hoveredRef.current;
      const hoveredAtomId = isAtomish(hovered) ? hitCacheRef.current.atomIdFor(hovered.id) : null;

      // Active enter-free hover abbreviation buffer controls
      const activeBuf = hoverAbbrevRef.current;
      if (activeBuf) {
        if (hoveredAtomId !== activeBuf.atomId) {
          commitHoverBuffer();
        } else if (e.key === "Escape") {
          e.preventDefault();
          e.stopPropagation();
          clearHoverBuffer();
          return;
        } else if (e.key === "Enter" || e.key === " " || e.code === "Space") {
          e.preventDefault();
          e.stopPropagation();
          commitHoverBuffer();
          return;
        } else if (e.key === "Backspace") {
          e.preventDefault();
          e.stopPropagation();
          const nextRaw = activeBuf.raw.slice(0, -1);
          if (!nextRaw) {
            clearHoverBuffer();
          } else {
            activeBuf.raw = nextRaw;
            setHoverAbbrevState({
              ...activeBuf,
              preview: canonicalizeHoverAbbrev(nextRaw),
            });
            scheduleBufferCommit(
              nextRaw.length === 1 ? HOVER_ABBREV_SINGLE_COMMIT_MS : HOVER_ABBREV_MULTI_COMMIT_MS,
            );
          }
          return;
        } else if (!mod && !e.altKey && e.key.length === 1 && /^[a-zA-Z0-9-]$/.test(e.key)) {
          e.preventDefault();
          e.stopPropagation();
          if (activeBuf.raw.length < 14) {
            const nextRaw = activeBuf.raw + e.key;
            activeBuf.raw = nextRaw;
            setHoverAbbrevState({
              ...activeBuf,
              preview: canonicalizeHoverAbbrev(nextRaw),
            });
            scheduleBufferCommit(HOVER_ABBREV_MULTI_COMMIT_MS);
          }
          return;
        } else if (!mod && !e.altKey) {
          commitHoverBuffer();
        }
      }

      // Synthesis shortcuts: Mod+E (Expand/Contract Superatom) & Shift+Mod+A (SMARTS Auto-Abbreviate)
      if (mod && !e.altKey) {
        const keyLower = e.key.toLowerCase();
        if (!e.shiftKey && keyLower === "e") {
          if (callbacksRef.current.onDrawAction) {
            e.preventDefault();
            e.stopPropagation();
            callbacksRef.current.onDrawAction("superatom.toggle_expand");
          }
          return;
        }
        if (e.shiftKey && keyLower === "a") {
          if (callbacksRef.current.onDrawAction) {
            e.preventDefault();
            e.stopPropagation();
            callbacksRef.current.onDrawAction("superatom.auto_abbreviate");
          }
          return;
        }
      }

      if (mod || e.altKey) return;

      // Synthesis shortcuts without Mod: 0 (Chair), Shift+F (2D Chair Flip), ' (Atom #), / (Atom Properties Popover)
      if (e.key === "0" && !e.shiftKey) {
        if (callbacksRef.current.onDrawAction) {
          e.preventDefault();
          e.stopPropagation();
          callbacksRef.current.onDrawAction("structure.insert_chair");
        }
        return;
      }
      if (e.shiftKey && (e.key === "F" || e.code === "KeyF")) {
        if (callbacksRef.current.onDrawAction) {
          e.preventDefault();
          e.stopPropagation();
          callbacksRef.current.onDrawAction("structure.flip_chair_2d");
        }
        return;
      }
      if (e.key === "'" && !e.shiftKey) {
        if (callbacksRef.current.onDrawAction) {
          e.preventDefault();
          e.stopPropagation();
          callbacksRef.current.onDrawAction("view.toggle_atom_numbers");
        }
        return;
      }
      if (e.key === "/" && !e.shiftKey) {
        const targetAtom =
          hoveredAtomId ??
          (selectionRef.current.atoms.size === 1 ? [...selectionRef.current.atoms][0]! : null);
        if (targetAtom) {
          e.preventDefault();
          e.stopPropagation();
          openAtomPropsFor(targetAtom);
          if (callbacksRef.current.onDrawAction) {
            callbacksRef.current.onDrawAction("atom.properties_popover");
          } else {
            callbacksRef.current.onAction?.("atom.properties_popover", targetAtom);
          }
        } else if (callbacksRef.current.onDrawAction) {
          e.preventDefault();
          e.stopPropagation();
          callbacksRef.current.onDrawAction("atom.properties_popover");
        }
        return;
      }

      // Start enter-free type-on-hover buffer on unshifted lowercase letter when hovering an atom
      if (
        hoveredAtomId &&
        !e.shiftKey &&
        e.key.length === 1 &&
        /^[a-z]$/.test(e.key) &&
        readHoverKeysPreference() &&
        hasHoverAbbrevPrefixMatch(e.key)
      ) {
        e.preventDefault();
        e.stopPropagation();
        const hitAtom = hitCacheRef.current.atom(hoveredAtomId) ?? hovered;
        const wx = hitAtom?.anchorX ?? 0;
        const wy = hitAtom?.anchorY ?? 0;
        const [sx, sy] = worldToLocalPx(wx, wy);
        const nextBuf = { atomId: hoveredAtomId, raw: e.key, wx, wy, sx, sy };
        hoverAbbrevRef.current = nextBuf;
        setHoverAbbrevState({
          ...nextBuf,
          preview: canonicalizeHoverAbbrev(e.key),
        });
        scheduleBufferCommit(HOVER_ABBREV_SINGLE_COMMIT_MS);
      }
    };

    window.addEventListener("keydown", onCaptureKeyDown, true);
    return () => {
      window.removeEventListener("keydown", onCaptureKeyDown, true);
      if (hoverAbbrevTimerRef.current !== null) {
        window.clearTimeout(hoverAbbrevTimerRef.current);
        hoverAbbrevTimerRef.current = null;
      }
    };
  }, [readOnly]);

  return (
    <div
      ref={containerRef}
      className={`viewport-stage ${printPreviewLock ? "is-print-lock" : ""} ${readOnly ? "is-readonly" : ""}`}
      style={{ touchAction: "none" }}
      aria-label={readOnly ? "BondSmith Assign Structure Canvas" : "BondSmith Draw Canvas"}
    >
      <style>{HOVER_OVERLAY_STYLES}</style>
      <canvas ref={canvasRef} className="viewport-canvas" style={{ touchAction: "none" }} />

      {readOnly && armedHint && (
        <div className="assign-armed-banner">{armedHint}</div>
      )}

      {/* Enter-free type-on-hover abbreviation ghost pill */}
      {hoverAbbrevState && !printPreviewLock && !readOnly && (
        <div
          className="hover-abbrev-ghost-pill"
          style={{ left: hoverAbbrevState.sx, top: hoverAbbrevState.sy }}
          role="status"
          aria-live="polite"
        >
          <span>{hoverAbbrevState.preview}</span>
          <span className="ghost-hint">Space / ↩ / pause</span>
        </div>
      )}

      {/* Atom Properties Popover (opened via `/` shortcut) */}
      {atomPropsPopover && !printPreviewLock && !readOnly && (
        <div
          ref={atomPropsPopoverRef}
          className="atom-props-popover"
          style={{ left: atomPropsPopover.sx, top: atomPropsPopover.sy }}
          role="dialog"
          aria-label="Atom properties"
          onPointerDown={(e) => e.stopPropagation()}
        >
          <div className="atom-props-header">
            <span>Atom Properties · {atomPropsPopover.label}</span>
            <button
              type="button"
              className="atom-props-btn"
              aria-label="Close atom properties"
              onClick={() => setAtomPropsPopover(null)}
            >
              ×
            </button>
          </div>
          <div className="atom-props-row">
            <span>Formal Charge ({atomPropsPopover.charge >= 0 ? `+${atomPropsPopover.charge}` : atomPropsPopover.charge})</span>
            <span className="atom-props-btn-row">
              <button
                type="button"
                className="atom-props-btn"
                onClick={() => {
                  onAction?.("atom.charge_decrement", atomPropsPopover.atomId);
                  setAtomPropsPopover((p) => (p ? { ...p, charge: p.charge - 1 } : null));
                }}
              >
                −1
              </button>
              <button
                type="button"
                className="atom-props-btn"
                onClick={() => {
                  onAction?.("atom.charge_increment", atomPropsPopover.atomId);
                  setAtomPropsPopover((p) => (p ? { ...p, charge: p.charge + 1 } : null));
                }}
              >
                +1
              </button>
            </span>
          </div>
          <div className="atom-props-row">
            <span>Quick Isotope / Label</span>
            <span className="atom-props-btn-row">
              <button
                type="button"
                className="atom-props-btn"
                onClick={() => {
                  onAction?.("atom.set_element.D", atomPropsPopover.atomId);
                  setAtomPropsPopover(null);
                }}
              >
                D (²H)
              </button>
              <button
                type="button"
                className="atom-props-btn"
                onClick={() => {
                  const id = atomPropsPopover.atomId;
                  setAtomPropsPopover(null);
                  onAction?.("atom.inline_label_edit", id);
                }}
              >
                Edit Label…
              </button>
            </span>
          </div>
        </div>
      )}

      {/* Subtle delayed near-cursor hover chip */}
      {hoverChip && !printPreviewLock && !editor && !ctxMenu && !isDraggingOverlay && (
        <div
          className={`canvas-hover-chip ${hoverChip.severity ? `is-${hoverChip.severity}` : ""}`}
          style={{ left: hoverChip.x, top: hoverChip.y }}
          aria-hidden="true"
        >
          {hoverChip.text}
        </div>
      )}

      {/* Flip Bow badge for single selected curved arrow */}
      {flipBowPos && !isDraggingOverlay && !readOnly && !printPreviewLock && (
        <button
          type="button"
          className="flip-bow-badge"
          style={{ left: flipBowPos.x, top: Math.max(12, flipBowPos.y) }}
          onClick={() => onEdit({ op: "flip_arrow_bow", id: flipBowPos.id })}
          title="Flip curved arrow bow direction"
        >
          Flip Bow
        </button>
      )}

      {/* Floating Contextual Mini-Toolbar above selection */}
      {miniBarStyle && (
        <div
          ref={miniBarRef}
          className="selection-mini-toolbar"
          style={miniBarStyle}
          role="toolbar"
          aria-label="Selection quick actions"
          onPointerDown={(e) => e.stopPropagation()}
        >
          <div className="mini-tool-group">
            <button
              type="button"
              className="mini-tool-btn"
              onClick={() => setMiniPopover((v) => (v === "color" ? "none" : "color"))}
              title="Color"
            >
              <span className="mini-color-dot" /> Color ▾
            </button>
            {miniPopover === "color" && (
              <div className="mini-popover swatch-popover">
                {MINI_SWATCHES.map((sw) => (
                  <button
                    key={sw.name}
                    type="button"
                    className={`swatch ${sw.hex === "" ? "swatch-default" : ""}`}
                    style={sw.hex ? { background: sw.hex } : undefined}
                    title={sw.name}
                    aria-label={`Color ${sw.name}`}
                    onClick={() => {
                      onStyle?.({ color: sw.hex });
                      setMiniPopover("none");
                    }}
                  />
                ))}
              </div>
            )}
          </div>
          {currentSel.bonds.length > 0 && (
            <>
              <button
                type="button"
                className={`mini-tool-btn ${firstBond?.bold ? "is-active" : ""}`}
                onClick={() => onStyle?.({ bold: !firstBond?.bold })}
              >
                Bold
              </button>
              <button
                type="button"
                className={`mini-tool-btn ${firstBond?.dashed_highlight ? "is-active" : ""}`}
                onClick={() => onStyle?.({ dashed: !firstBond?.dashed_highlight })}
              >
                Dashed
              </button>
            </>
          )}
          {currentSel.atoms.length > 0 && (
            <div className="mini-tool-group">
              <button
                type="button"
                className="mini-tool-btn"
                onClick={() => setMiniPopover((v) => (v === "badge" ? "none" : "badge"))}
              >
                Badge ▾
              </button>
              {miniPopover === "badge" && (
                <div className="mini-popover list-popover">
                  <button
                    type="button"
                    onClick={() => {
                      onStyle?.({ badge: { radius_pt: 5.5, fill_hex: "#10b981" } });
                      setMiniPopover("none");
                    }}
                  >
                    Mint Sphere
                  </button>
                  <button
                    type="button"
                    onClick={() => {
                      onStyle?.({ badge: { radius_pt: 6.5, fill_hex: "#2563eb", label: "PG", label_color_hex: "#ffffff" } });
                      setMiniPopover("none");
                    }}
                  >
                    Blue PG
                  </button>
                  <button
                    type="button"
                    onClick={() => {
                      onStyle?.({ clear_badge: true });
                      setMiniPopover("none");
                    }}
                  >
                    Remove Badge
                  </button>
                </div>
              )}
            </div>
          )}
          <span className="mini-tool-sep" />
          <button
            type="button"
            className="mini-tool-btn"
            onClick={() =>
              onEdit({
                op: "flip_selection",
                selection: toSchemeSelection(currentSel),
                axis: "horizontal",
              })
            }
            title="Flip selection horizontally"
          >
            Flip
          </button>
          <button
            type="button"
            className="mini-tool-btn"
            onClick={() =>
              onEdit({
                op: "clean_up_selection",
                selection: toSchemeSelection(currentSel),
              })
            }
            title="Clean Up 2D selection"
          >
            Clean 2D
          </button>
          <div className="mini-tool-group">
            <button
              type="button"
              className="mini-tool-btn"
              onClick={() => setMiniPopover((v) => (v === "align" ? "none" : "align"))}
            >
              Align ▾
            </button>
            {miniPopover === "align" && (
              <div className="mini-popover list-popover">
                <button
                  type="button"
                  onClick={() => {
                    onAlign?.("center_y");
                    setMiniPopover("none");
                  }}
                >
                  Center Y
                </button>
                <button
                  type="button"
                  onClick={() => {
                    onAlign?.("center_x");
                    setMiniPopover("none");
                  }}
                >
                  Center X
                </button>
                <button
                  type="button"
                  onClick={() => {
                    onAlign?.("distribute_horizontally");
                    setMiniPopover("none");
                  }}
                >
                  Distribute H
                </button>
              </div>
            )}
          </div>
          <button type="button" className="mini-tool-btn" onClick={() => onDuplicate?.()} title="Duplicate (⌘D)">
            Duplicate
          </button>
          <button type="button" className="mini-tool-btn danger" onClick={() => onDeleteSelection?.()} title="Delete (⌫)">
            Delete
          </button>
        </div>
      )}

      {/* Right-Click Context Menu */}
      {ctxMenu && !readOnly && (
        <div
          ref={ctxMenuRef}
          className="canvas-context-menu"
          style={{ left: ctxMenu.sx, top: ctxMenu.sy }}
          role="menu"
          aria-label="Canvas context menu"
          onPointerDown={(e) => e.stopPropagation()}
        >
          {ctxMenu.kind === "atom" && ctxMenu.targetId && (
            <>
              <div className="ctx-section-label">Element ({ctxMenu.label})</div>
              <div className="ctx-chip-grid">
                {CTX_ELEMENTS.map((item) => (
                  <button
                    key={item.el}
                    type="button"
                    className="ctx-chip-btn"
                    role="menuitem"
                    onClick={() => {
                      onAction?.(`atom.set_element.${item.el}`, ctxMenu.targetId!);
                      setCtxMenu(null);
                    }}
                  >
                    <span>{item.el}</span>
                    <kbd>{item.key}</kbd>
                  </button>
                ))}
              </div>
              <div className="ctx-divider" />
              <div className="ctx-row-pair">
                <button
                  type="button"
                  className="ctx-menu-item"
                  role="menuitem"
                  onClick={() => {
                    onAction?.("atom.charge_increment", ctxMenu.targetId!);
                    setCtxMenu(null);
                  }}
                >
                  <span>Charge +</span>
                  <kbd>+</kbd>
                </button>
                <button
                  type="button"
                  className="ctx-menu-item"
                  role="menuitem"
                  onClick={() => {
                    onAction?.("atom.charge_decrement", ctxMenu.targetId!);
                    setCtxMenu(null);
                  }}
                >
                  <span>Charge −</span>
                  <kbd>−</kbd>
                </button>
              </div>
              <div className="ctx-section-label">Quick Groups</div>
              <div className="ctx-chip-wrap">
                {CTX_GROUPS.map((g) => (
                  <button
                    key={g}
                    type="button"
                    className="ctx-mini-chip"
                    role="menuitem"
                    onClick={() => {
                      onEdit({ op: "set_label", atom_id: ctxMenu.targetId!, x: ctxMenu.wx, y: ctxMenu.wy, text: g });
                      setCtxMenu(null);
                    }}
                  >
                    {g}
                  </button>
                ))}
              </div>
              <div className="ctx-section-label">Sprout Ring</div>
              <div className="ctx-chip-wrap">
                {([3, 4, 5, 6] as const).map((n) => (
                  <button
                    key={n}
                    type="button"
                    className="ctx-mini-chip"
                    role="menuitem"
                    onClick={() => {
                      onAction?.(`atom.sprout_ring.${n}`, ctxMenu.targetId!);
                      setCtxMenu(null);
                    }}
                  >
                    {n}-ring <kbd>{n}</kbd>
                  </button>
                ))}
              </div>
              <div className="ctx-divider" />
              <button
                type="button"
                className="ctx-menu-item"
                role="menuitem"
                onClick={() => {
                  const id = ctxMenu.targetId!;
                  setCtxMenu(null);
                  const a = hitCacheRef.current.atom(id);
                  if (a) openEditorAt(id, a.anchorX, a.anchorY);
                }}
              >
                <span>Edit Label…</span>
                <kbd>↩</kbd>
              </button>
              {onCheckCompoundNovelty && (
                <button
                  type="button"
                  className="ctx-menu-item"
                  role="menuitem"
                  onClick={() => {
                    const id = ctxMenu.targetId;
                    setCtxMenu(null);
                    onCheckCompoundNovelty(id);
                  }}
                >
                  <span>Check Novelty, Patents &amp; Ref NMR…</span>
                </button>
              )}
              <button
                type="button"
                className="ctx-menu-item danger"
                role="menuitem"
                onClick={() => {
                  onEdit({ op: "erase_atom", atom_id: ctxMenu.targetId! });
                  setCtxMenu(null);
                }}
              >
                <span>Delete Atom</span>
                <kbd>⌫</kbd>
              </button>
            </>
          )}

          {ctxMenu.kind === "bond" && ctxMenu.targetId && (
            <>
              <div className="ctx-section-label">Bond Order</div>
              <div className="ctx-chip-wrap">
                {(
                  [
                    ["Single", "bond.set_order.single", "1"],
                    ["Double", "bond.set_order.double", "2"],
                    ["Triple", "bond.set_order.triple", "3"],
                  ] as const
                ).map(([lbl, act, k]) => (
                  <button
                    key={act}
                    type="button"
                    className="ctx-mini-chip"
                    role="menuitem"
                    onClick={() => {
                      onAction?.(act, ctxMenu.targetId!);
                      setCtxMenu(null);
                    }}
                  >
                    {lbl} <kbd>{k}</kbd>
                  </button>
                ))}
              </div>
              <div className="ctx-section-label">Stereo &amp; Style</div>
              <div className="ctx-chip-wrap">
                {(
                  [
                    ["Wedge", "bond.set_style.solid_wedge", "W"],
                    ["Hash", "bond.set_style.hashed_wedge", "H"],
                    ["Bold", "bond.set_style.bold", "B"],
                    ["Dashed", "bond.set_style.dashed", "D"],
                    ["Wavy", "bond.set_style.wavy", "Y"],
                  ] as const
                ).map(([lbl, act, k]) => (
                  <button
                    key={act}
                    type="button"
                    className="ctx-mini-chip"
                    role="menuitem"
                    onClick={() => {
                      onAction?.(act, ctxMenu.targetId!);
                      setCtxMenu(null);
                    }}
                  >
                    {lbl} <kbd>{k}</kbd>
                  </button>
                ))}
              </div>
              <div className="ctx-section-label">Fuse Ring</div>
              <div className="ctx-chip-wrap">
                {(
                  [
                    ["Benzene", "bond.fuse_ring.benzene", "a"],
                    ["Cp", "bond.fuse_ring.cyclopentadiene", "z"],
                    ["3", "bond.fuse_ring.3", "⇧3"],
                    ["4", "bond.fuse_ring.4", "4"],
                    ["5", "bond.fuse_ring.5", "5"],
                    ["6", "bond.fuse_ring.6", "6"],
                    ["7", "bond.fuse_ring.7", "7"],
                    ["8", "bond.fuse_ring.8", "8"],
                  ] as const
                ).map(([lbl, act, k]) => (
                  <button
                    key={act}
                    type="button"
                    className="ctx-mini-chip"
                    role="menuitem"
                    onClick={() => {
                      onAction?.(act, ctxMenu.targetId!);
                      setCtxMenu(null);
                    }}
                  >
                    {lbl} <kbd>{k}</kbd>
                  </button>
                ))}
              </div>
              <div className="ctx-divider" />
              {onCheckCompoundNovelty && (
                <button
                  type="button"
                  className="ctx-menu-item"
                  role="menuitem"
                  onClick={() => {
                    const id = ctxMenu.targetId;
                    setCtxMenu(null);
                    onCheckCompoundNovelty(id);
                  }}
                >
                  <span>Check Novelty, Patents &amp; Ref NMR…</span>
                </button>
              )}
              <button
                type="button"
                className="ctx-menu-item danger"
                role="menuitem"
                onClick={() => {
                  onEdit({ op: "erase_bond", bond_id: ctxMenu.targetId! });
                  setCtxMenu(null);
                }}
              >
                <span>Delete Bond</span>
                <kbd>⌫</kbd>
              </button>
            </>
          )}

          {ctxMenu.kind === "arrow" && ctxMenu.targetId && (
            <>
              <div className="ctx-section-label">Reaction Arrow</div>
              {onFindReactionConditions && (
                <button
                  type="button"
                  className="ctx-menu-item"
                  role="menuitem"
                  onClick={() => {
                    const id = ctxMenu.targetId;
                    setCtxMenu(null);
                    onFindReactionConditions(id);
                  }}
                >
                  <span>Find Proven Conditions…</span>
                  <kbd>⌘⇧F</kbd>
                </button>
              )}
              {onCheckCompoundNovelty && (
                <button
                  type="button"
                  className="ctx-menu-item"
                  role="menuitem"
                  onClick={() => {
                    setCtxMenu(null);
                    onCheckCompoundNovelty(null);
                  }}
                >
                  <span>Check Novelty, Patents &amp; Ref NMR…</span>
                </button>
              )}
              <div className="ctx-divider" />
              <button
                type="button"
                className="ctx-menu-item danger"
                role="menuitem"
                onClick={() => {
                  onEdit({
                    op: "delete_selection",
                    atom_ids: [],
                    bond_ids: [],
                    arrow_ids: [ctxMenu.targetId!],
                  });
                  setCtxMenu(null);
                }}
              >
                <span>Delete Arrow</span>
                <kbd>⌫</kbd>
              </button>
            </>
          )}

          {ctxMenu.kind === "empty" && (
            <>
              <button
                type="button"
                className="ctx-menu-item"
                role="menuitem"
                onClick={() => {
                  onSmartPaste?.(ctxMenu.wx, ctxMenu.wy);
                  setCtxMenu(null);
                }}
              >
                <span>Smart Paste</span>
                <kbd>⌘V</kbd>
              </button>
              <button
                type="button"
                className="ctx-menu-item"
                role="menuitem"
                onClick={() => {
                  onOpenSmilesInsert?.();
                  setCtxMenu(null);
                }}
              >
                <span>Insert SMILES…</span>
              </button>
              <div className="ctx-divider" />
              <button
                type="button"
                className="ctx-menu-item"
                role="menuitem"
                onClick={() => {
                  onAction?.("draw.select_all");
                  setCtxMenu(null);
                }}
              >
                <span>Select All</span>
                <kbd>⌘A</kbd>
              </button>
              <button
                type="button"
                className="ctx-menu-item"
                role="menuitem"
                onClick={() => {
                  onAction?.("structure.cleanup_2d");
                  setCtxMenu(null);
                }}
              >
                <span>Clean Up 2D</span>
                <kbd>⇧⌘K</kbd>
              </button>
              <button
                type="button"
                className="ctx-menu-item"
                role="menuitem"
                onClick={() => {
                  const cur = sceneRef.current;
                  if (cur && cur.hitEntries.length > 0) {
                    fitBounds(cur.boundsMinX, cur.boundsMinY, cur.boundsMaxX, cur.boundsMaxY);
                  }
                  setCtxMenu(null);
                }}
              >
                <span>Fit to Window</span>
                <kbd>⌘0</kbd>
              </button>
              {(onFindReactionConditions || onCheckCompoundNovelty) && (
                <>
                  <div className="ctx-divider" />
                  {onFindReactionConditions && (
                    <button
                      type="button"
                      className="ctx-menu-item"
                      role="menuitem"
                      onClick={() => {
                        setCtxMenu(null);
                        onFindReactionConditions(null);
                      }}
                    >
                      <span>Find Proven Conditions…</span>
                      <kbd>⌘⇧F</kbd>
                    </button>
                  )}
                  {onCheckCompoundNovelty && (
                    <button
                      type="button"
                      className="ctx-menu-item"
                      role="menuitem"
                      onClick={() => {
                        setCtxMenu(null);
                        onCheckCompoundNovelty(null);
                      }}
                    >
                      <span>Check Novelty &amp; Ref NMR…</span>
                    </button>
                  )}
                </>
              )}
            </>
          )}
        </div>
      )}

      {/* Inline editors */}
      {editor?.kind === "label" && (
        <div className="label-editor" style={{ left: editor.sx, top: editor.sy }}>
          <input
            autoFocus
            className="label-editor-input"
            value={labelDraft}
            placeholder={editor.atomId ? "OH, NHBoc, CO2Me…" : "New atom: N, OH, Ph…"}
            aria-label="Atom label or abbreviation"
            spellCheck={false}
            onChange={(e) => setLabelDraft(e.target.value)}
            onKeyDown={inputKeys}
            onBlur={() => {
              if (!labelCancelledRef.current && labelDraft.trim()) void commitEditor(labelDraft);
              else closeEditor();
            }}
          />
          <div className="label-editor-chips">
            {LABEL_SUGGESTIONS.map((s) => (
              <button
                key={s}
                type="button"
                className="label-chip"
                onMouseDown={(e) => {
                  e.preventDefault();
                  void commitEditor(s);
                }}
              >
                {s}
              </button>
            ))}
          </div>
        </div>
      )}

      {editor?.kind === "text" && (
        <div className="label-editor rich-editor" style={{ left: editor.sx, top: editor.sy }}>
          <textarea
            autoFocus
            rows={2}
            className="label-editor-input label-editor-textarea"
            value={labelDraft}
            placeholder="**bold** *italic* CO_2 R^1 {#2563eb|colour}"
            aria-label="Rich caption text"
            spellCheck={false}
            onChange={(e) => setLabelDraft(e.target.value)}
            onKeyDown={textareaKeys}
            onBlur={() => {
              if (!labelCancelledRef.current && labelDraft.trim()) void commitEditor(labelDraft);
              else closeEditor();
            }}
          />
          <div className="label-editor-chips">
            {TEXT_SUGGESTIONS.map((s) => (
              <button
                key={s}
                type="button"
                className="label-chip"
                onMouseDown={(e) => {
                  e.preventDefault();
                  setLabelDraft((d) => (d ? `${d} ${s}` : s));
                }}
              >
                {s}
              </button>
            ))}
          </div>
          <div className="rich-editor-hint">↩ commit · ⇧↩ newline · esc cancel</div>
        </div>
      )}

      {editor?.kind === "arrow" && (
        <div className="label-editor rich-editor" style={{ left: editor.sx, top: editor.sy }}>
          <textarea
            autoFocus
            rows={2}
            className="label-editor-input label-editor-textarea"
            value={labelDraft}
            placeholder="Above: Pd(OAc)_2 (5 mol%)\nXPhos (10 mol%)"
            aria-label="Text above the arrow"
            spellCheck={false}
            onChange={(e) => setLabelDraft(e.target.value)}
            onKeyDown={textareaKeys}
          />
          <textarea
            rows={2}
            className="label-editor-input label-editor-textarea"
            value={belowDraft}
            placeholder="Below: K_2CO_3, THF/H_2O\n80 °C, 12 h"
            aria-label="Text below the arrow"
            spellCheck={false}
            onChange={(e) => setBelowDraft(e.target.value)}
            onKeyDown={textareaKeys}
          />
          <div className="label-editor-chips">
            <button
              type="button"
              className="label-chip"
              onMouseDown={(e) => {
                e.preventDefault();
                void commitEditor(labelDraft, belowDraft);
              }}
            >
              Apply
            </button>
            <button
              type="button"
              className="label-chip"
              onMouseDown={(e) => {
                e.preventDefault();
                labelCancelledRef.current = true;
                closeEditor();
              }}
            >
              Cancel
            </button>
            <span className="rich-editor-hint">⇧↩ newline · ↩ apply</span>
          </div>
        </div>
      )}

      {/* Bottom-left Zoom HUD */}
      {!printPreviewLock && !readOnly && (
        <div ref={zoomHudRef} className="zoom-hud" role="toolbar" aria-label="Canvas zoom controls">
          <button
            type="button"
            className="zoom-hud-btn"
            onClick={() => setZoomFactor(cameraRef.current.pxPerPt / 1.25)}
            title="Zoom Out (⌘−)"
            aria-label="Zoom out"
          >
            −
          </button>
          <div className="zoom-hud-pct-wrap">
            <button
              type="button"
              className="zoom-hud-pct mono"
              onClick={() => setZoomMenuOpen((v) => !v)}
              title="Zoom presets"
              aria-label="Zoom level"
              aria-expanded={zoomMenuOpen}
            >
              {zoomPct}%
            </button>
            {zoomMenuOpen && (
              <div className="zoom-hud-popover" role="menu">
                <button
                  type="button"
                  role="menuitem"
                  onClick={() => {
                    setZoomFactor(BASE_PX_PER_PT * 0.5);
                    setZoomMenuOpen(false);
                  }}
                >
                  <span>50%</span>
                </button>
                <button
                  type="button"
                  role="menuitem"
                  onClick={() => {
                    setZoomFactor(BASE_PX_PER_PT);
                    setZoomMenuOpen(false);
                  }}
                >
                  <span>100%</span>
                  <kbd>⌥⌘0</kbd>
                </button>
                <button
                  type="button"
                  role="menuitem"
                  onClick={() => {
                    setZoomFactor(BASE_PX_PER_PT * 2);
                    setZoomMenuOpen(false);
                  }}
                >
                  <span>200%</span>
                </button>
                <div className="ctx-divider" />
                <button
                  type="button"
                  role="menuitem"
                  onClick={() => {
                    const cur = sceneRef.current;
                    if (cur && cur.hitEntries.length > 0) {
                      fitBounds(cur.boundsMinX, cur.boundsMinY, cur.boundsMaxX, cur.boundsMaxY);
                    }
                    setZoomMenuOpen(false);
                  }}
                >
                  <span>Fit All</span>
                  <kbd>⌘0</kbd>
                </button>
                <button
                  type="button"
                  role="menuitem"
                  onClick={() => {
                    const wbox = computeSelectionWorldBox(selectionRef.current);
                    if (wbox) fitBounds(wbox.minX, wbox.minY, wbox.maxX, wbox.maxY);
                    setZoomMenuOpen(false);
                  }}
                >
                  <span>Fit Selection</span>
                  <kbd>⇧1</kbd>
                </button>
              </div>
            )}
          </div>
          <button
            type="button"
            className="zoom-hud-btn"
            onClick={() => setZoomFactor(cameraRef.current.pxPerPt * 1.25)}
            title="Zoom In (⌘=)"
            aria-label="Zoom in"
          >
            +
          </button>
          <button
            type="button"
            className="zoom-hud-btn zoom-hud-fit"
            onClick={() => {
              const cur = sceneRef.current;
              if (cur && cur.hitEntries.length > 0) {
                fitBounds(cur.boundsMinX, cur.boundsMinY, cur.boundsMaxX, cur.boundsMaxY);
              }
            }}
            title="Fit structure to viewport (⌘0)"
            aria-label="Fit to window"
          >
            Fit
          </button>
        </div>
      )}

      {printPreviewLock && (
        <div className="print-lock-badge">
          Print Preview Lock · #FFFFFF / #000000 · {getStyleSpec(activeStyleId).shortName}
        </div>
      )}
    </div>
  );
});

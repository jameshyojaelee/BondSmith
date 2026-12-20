import { forwardRef, useEffect, useImperativeHandle, useRef, useState } from "react";
import { cmToPt, getStyleSpec, type StyleSheetId } from "../data/styles";
import {
  previewDrawEdit,
  type BondPreset,
  type DrawOp,
  type EditPreview,
  type RingKind,
} from "../ipc/client";
import type { DecodedDisplayScene, DecodedHitEntry } from "../ipc/wire";
import { canvasPalette, themeInk, type ResolvedTheme } from "../theme";
import { ReadOnlyHitCache, type SnapGuideResult } from "./hitCache";
import { DemandScheduler, type SchedulerTelemetry } from "./scheduler";
import { attachDrawTrackpadNormalizer } from "./trackpad";

export type DrawToolId = "select" | "lasso" | "bond" | "ring" | "chain" | "text" | "eraser";

export interface DrawSelection {
  readonly atoms: readonly string[];
  readonly bonds: readonly string[];
}

export interface DrawCanvasHandle {
  /** Opens the inline label editor over `targetId` (atom / superatom id). */
  openLabelEditor(targetId: string): void;
  selectAll(): void;
  clearSelection(): void;
  getSelection(): DrawSelection;
}

export interface DrawCanvasProps {
  readonly scene: DecodedDisplayScene | null;
  readonly activeStyleId: StyleSheetId;
  readonly activeTool: DrawToolId;
  readonly bondPreset: BondPreset;
  readonly ringKind: RingKind;
  readonly printPreviewLock: boolean;
  readonly spacePanHeld: boolean;
  readonly theme: ResolvedTheme;
  readonly onHoverChange: (entry: DecodedHitEntry | null, worldPt: { x: number; y: number } | null) => void;
  readonly onTelemetry: (telemetry: SchedulerTelemetry) => void;
  readonly onEdit: (op: DrawOp) => void;
  readonly onSelectionChange: (selection: DrawSelection) => void;
}

interface Camera {
  cx: number;
  cy: number;
  /** Screen CSS pixels per PostScript point. */
  pxPerPt: number;
}

type PressMode = "pending" | "pan" | "bond" | "chain" | "marquee" | "lasso" | "move";

interface Press {
  mode: PressMode;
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
}

interface PreviewState {
  key: string | null;
  data: EditPreview | null;
  offX: number;
  offY: number;
}

const CLICK_SLOP_PX = 4;
const HIT_TOL_PT = 2.6;
const LABEL_SUGGESTIONS = ["OH", "NH2", "NHBoc", "CO2Me", "CF3", "Ph", "TMS", "NO2", "CHO", "COOH", "OMe", "Cl", "Br"];

function isAtomish(h: DecodedHitEntry | null): h is DecodedHitEntry & { readonly kind: "atom" | "superatom" } {
  return h !== null && (h.kind === "atom" || h.kind === "superatom");
}

/** Conventional counter-clockwise angle label for a display-space (Y-down) angle. */
function displayAngleLabel(deg: number): string {
  let a = -deg;
  while (a <= -180) a += 360;
  while (a > 180) a -= 360;
  return `${Math.round(a)}°`;
}

export const DrawCanvas = forwardRef<DrawCanvasHandle, DrawCanvasProps>(function DrawCanvas(
  {
    scene,
    activeStyleId,
    activeTool,
    bondPreset,
    ringKind,
    printPreviewLock,
    spacePanHeld,
    theme,
    onHoverChange,
    onTelemetry,
    onEdit,
    onSelectionChange,
  },
  ref,
) {
  const containerRef = useRef<HTMLDivElement | null>(null);
  const canvasRef = useRef<HTMLCanvasElement | null>(null);

  // Offscreen Layer-0 bitmap cache (re-rasterized ONLY when scene, camera, DPR, theme or Print Preview changes)
  const layer0CanvasRef = useRef<HTMLCanvasElement | null>(null);
  const layer0DirtyRef = useRef<boolean>(true);

  const schedulerRef = useRef<DemandScheduler | null>(null);
  const hitCacheRef = useRef<ReadOnlyHitCache>(new ReadOnlyHitCache());
  const sceneRef = useRef<DecodedDisplayScene | null>(scene);
  const styleIdRef = useRef<StyleSheetId>(activeStyleId);
  const toolRef = useRef<DrawToolId>(activeTool);
  const presetRef = useRef<BondPreset>(bondPreset);
  const ringRef = useRef<RingKind>(ringKind);
  const printLockRef = useRef<boolean>(printPreviewLock);
  const spacePanRef = useRef<boolean>(spacePanHeld);
  const themeRef = useRef<ResolvedTheme>(theme);

  const cameraRef = useRef<Camera>({ cx: 22, cy: 0, pxPerPt: 4.2 });
  const cameraFittedRef = useRef<boolean>(false);
  const hoveredRef = useRef<DecodedHitEntry | null>(null);
  const lastWorldRef = useRef<{ x: number; y: number } | null>(null);
  const pressRef = useRef<Press | null>(null);
  const snapGuideRef = useRef<SnapGuideResult | null>(null);
  const chainBadgeRef = useRef<{ x: number; y: number; text: string } | null>(null);
  const selectionRef = useRef<{ atoms: Set<string>; bonds: Set<string> }>({ atoms: new Set(), bonds: new Set() });

  const previewRef = useRef<PreviewState>({ key: null, data: null, offX: 0, offY: 0 });
  const wantedPreviewRef = useRef<{ key: string; offX: number; offY: number } | null>(null);
  const pendingPreviewRef = useRef<{ key: string; op: DrawOp } | null>(null);
  const previewInFlightRef = useRef<boolean>(false);
  const refreshHoverRef = useRef<() => void>(() => {});

  const [labelEdit, setLabelEdit] = useState<{
    atomId: string | null;
    wx: number;
    wy: number;
    sx: number;
    sy: number;
  } | null>(null);
  const [labelDraft, setLabelDraft] = useState<string>("");
  const labelCancelledRef = useRef<boolean>(false);

  const callbacksRef = useRef({ onHoverChange, onTelemetry, onEdit, onSelectionChange });
  callbacksRef.current = { onHoverChange, onTelemetry, onEdit, onSelectionChange };

  const markDirty = (): void => schedulerRef.current?.markDirty();

  const emitSelection = (): void => {
    const sel = selectionRef.current;
    callbacksRef.current.onSelectionChange({ atoms: [...sel.atoms], bonds: [...sel.bonds] });
    markDirty();
  };

  const worldToClient = (wx: number, wy: number): { x: number; y: number } => {
    const canvas = canvasRef.current;
    const rect = canvas?.getBoundingClientRect();
    const cam = cameraRef.current;
    const w = rect?.width ?? 0;
    const h = rect?.height ?? 0;
    return { x: w * 0.5 + (wx - cam.cx) * cam.pxPerPt, y: h * 0.5 + (wy - cam.cy) * cam.pxPerPt };
  };

  const openEditorAt = (atomId: string | null, wx: number, wy: number): void => {
    const p = worldToClient(wx, wy);
    labelCancelledRef.current = false;
    setLabelDraft("");
    setLabelEdit({ atomId, wx, wy, sx: p.x, sy: p.y });
  };

  useImperativeHandle(ref, () => ({
    openLabelEditor: (targetId: string) => {
      const atom = hitCacheRef.current.atom(targetId);
      if (atom) openEditorAt(hitCacheRef.current.atomIdFor(targetId), atom.anchorX, atom.anchorY);
    },
    selectAll: () => {
      const cache = hitCacheRef.current;
      selectionRef.current = {
        atoms: new Set([...cache.allAtoms()].map((a) => a.id)),
        bonds: new Set([...cache.allBonds()].map((b) => b.id)),
      };
      emitSelection();
    },
    clearSelection: () => {
      selectionRef.current = { atoms: new Set(), bonds: new Set() };
      emitSelection();
    },
    getSelection: () => ({
      atoms: [...selectionRef.current.atoms],
      bonds: [...selectionRef.current.bonds],
    }),
  }));

  // Keep refs synced and mark dirty on prop changes
  useEffect(() => {
    sceneRef.current = scene;
    const cache = hitCacheRef.current;
    if (scene) {
      cache.load(scene.hitEntries);
      // Drop stale selection ids; invalidate cached ghost previews (scene changed).
      const sel = selectionRef.current;
      selectionRef.current = {
        atoms: new Set([...sel.atoms].filter((id) => cache.atom(id) !== undefined)),
        bonds: new Set([...sel.bonds].filter((id) => cache.bond(id) !== undefined)),
      };
      callbacksRef.current.onSelectionChange({
        atoms: [...selectionRef.current.atoms],
        bonds: [...selectionRef.current.bonds],
      });
      if (!cameraFittedRef.current && scene.hitEntries.length > 0) {
        cameraFittedRef.current = true;
        cameraRef.current.cx = 0.5 * (scene.boundsMinX + scene.boundsMaxX);
        cameraRef.current.cy = 0.5 * (scene.boundsMinY + scene.boundsMaxY);
      }
    }
    previewRef.current = { key: null, data: null, offX: 0, offY: 0 };
    wantedPreviewRef.current = null;
    layer0DirtyRef.current = true;
    refreshHoverRef.current();
    markDirty();
  }, [scene]);

  useEffect(() => {
    styleIdRef.current = activeStyleId;
    layer0DirtyRef.current = true;
    markDirty();
  }, [activeStyleId]);

  useEffect(() => {
    toolRef.current = activeTool;
    presetRef.current = bondPreset;
    ringRef.current = ringKind;
    previewRef.current = { key: null, data: null, offX: 0, offY: 0 };
    wantedPreviewRef.current = null;
    refreshHoverRef.current();
    markDirty();
  }, [activeTool, bondPreset, ringKind]);

  useEffect(() => {
    printLockRef.current = printPreviewLock;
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

    const screenToWorld = (clientX: number, clientY: number): { x: number; y: number } => {
      const rect = canvas.getBoundingClientRect();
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
    // Rust dry-run ghost previews (single source of truth; coalesced, never more than 1 in flight)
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
      const tool = toolRef.current;
      const preset = presetRef.current;
      const ring = ringRef.current;
      if (printLockRef.current) {
        wantPreview(null, null);
        return;
      }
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

    const refreshHover = (): void => {
      const world = lastWorldRef.current;
      if (!world || pressRef.current) return;
      const hit = hitCacheRef.current.queryPoint(world.x, world.y, HIT_TOL_PT);
      hoveredRef.current = hit;
      callbacksRef.current.onHoverChange(hit, world);
      updateHoverPreview(hit, world);
      scheduler.markDirty();
    };
    refreshHoverRef.current = refreshHover;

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
      ctx.save();
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

      ctx.fillStyle = isPrint ? "#FFFFFF" : pal.paper;
      ctx.fillRect(0, 0, cssW, cssH);

      const cam = cameraRef.current;
      if (!isPrint && cam.pxPerPt >= 2.0) {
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

      // Print Preview Lock: exact journal 1-column & 2-column rulers (always on white paper)
      if (isPrint) {
        const spec = getStyleSpec(styleIdRef.current);
        if (spec.singleColumnCm !== null && spec.doubleColumnCm !== null) {
          const drawColumnRule = (cm: number, label: string, color: string): void => {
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
            ctx.fillText(`${label} (${cm.toFixed(2)} cm)`, Math.max(12, leftX + 6), 18);
            ctx.restore();
          };
          drawColumnRule(spec.singleColumnCm, `${spec.shortName} 1-Col`, "rgba(0, 0, 0, 0.72)");
          drawColumnRule(spec.doubleColumnCm, `${spec.shortName} 2-Col`, "rgba(200, 30, 50, 0.7)");
        }
      }

      // Render Rust-emitted BSDS primitives ONLY (zero independent TS typography/clipping)
      const currentScene = sceneRef.current;
      if (currentScene) {
        ctx.translate(cssW * 0.5 - cam.cx * cam.pxPerPt, cssH * 0.5 - cam.cy * cam.pxPerPt);
        ctx.scale(cam.pxPerPt, cam.pxPerPt);

        for (let i = 0; i < currentScene.polygons.length; i++) {
          const poly = currentScene.polygons[i]!;
          if (poly.points.length < 6) continue;
          ctx.fillStyle = ink(poly.colorCss);
          ctx.beginPath();
          ctx.moveTo(poly.points[0]!, poly.points[1]!);
          for (let j = 2; j < poly.points.length; j += 2) {
            ctx.lineTo(poly.points[j]!, poly.points[j + 1]!);
          }
          ctx.closePath();
          ctx.fill();
        }

        for (let i = 0; i < currentScene.lines.length; i++) {
          const line = currentScene.lines[i]!;
          ctx.strokeStyle = ink(line.colorCss);
          ctx.lineWidth = line.widthPt;
          ctx.lineCap = line.cap;
          ctx.setLineDash(line.dashed ? [2.2, 1.8] : []);
          ctx.beginPath();
          ctx.moveTo(line.x1, line.y1);
          ctx.lineTo(line.x2, line.y2);
          ctx.stroke();
        }
        ctx.setLineDash([]);

        ctx.textAlign = "left";
        ctx.textBaseline = "alphabetic";
        for (let i = 0; i < currentScene.glyphRuns.length; i++) {
          const run = currentScene.glyphRuns[i]!;
          const weight = run.bold ? "700" : "400";
          const slant = run.italic ? "italic" : "normal";
          ctx.font = `${slant} ${weight} ${run.fontSizePt}px "${run.fontFamily}", sans-serif`;
          ctx.fillStyle = ink(run.colorCss);
          ctx.fillText(run.text, run.x, run.y);
        }
      }

      ctx.restore();
      layer0DirtyRef.current = false;
    };

    // ---------------------------------------------------------------------------------------
    // Layer 1: hover halos, selection, ghost previews, marquee / lasso, snap guides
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

      ctx.save();
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

      // Selection halos
      const sel = selectionRef.current;
      const moving = press?.mode === "move";
      if (sel.atoms.size > 0 || sel.bonds.size > 0) {
        ctx.strokeStyle = pal.accentSoft;
        ctx.lineCap = "round";
        ctx.lineWidth = Math.max(6, 2.2 * cam.pxPerPt);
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
        for (const id of sel.atoms) {
          const a = cache.atom(id);
          if (!a) continue;
          const [sx, sy] = toScreen(a.anchorX, a.anchorY);
          ctx.beginPath();
          ctx.arc(sx, sy, Math.max(6, 2.6 * cam.pxPerPt), 0, Math.PI * 2);
          ctx.fillStyle = pal.accentSoft;
          ctx.fill();
          ctx.strokeStyle = pal.accent;
          ctx.lineWidth = 1.25;
          ctx.stroke();
          ctx.strokeStyle = pal.accentSoft;
          ctx.lineWidth = Math.max(6, 2.2 * cam.pxPerPt);
        }
      }

      // Hover halo (eraser = crimson danger target)
      const hovered = hoveredRef.current;
      if (hovered && !moving && !(press && press.mode !== "pending")) {
        const danger = tool === "eraser";
        const stroke = danger ? pal.danger : pal.accent;
        const fill = danger ? pal.dangerSoft : pal.accentFaint;
        if (isAtomish(hovered)) {
          const a = cache.atom(hovered.id) ?? hovered;
          const [sx, sy] = toScreen(a.anchorX, a.anchorY);
          ctx.beginPath();
          ctx.arc(sx, sy, Math.max(9, 4.0 * cam.pxPerPt), 0, Math.PI * 2);
          ctx.fillStyle = fill;
          ctx.fill();
          ctx.strokeStyle = stroke;
          ctx.lineWidth = 1.5;
          ctx.stroke();
        } else if (hovered.kind === "bond") {
          const b = cache.bond(hovered.id);
          if (b) {
            const [x1, y1] = toScreen(b.x1, b.y1);
            const [x2, y2] = toScreen(b.x2, b.y2);
            ctx.strokeStyle = danger ? pal.dangerSoft : pal.accentSoft;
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

      // Move-drag ghost: incident bonds translated live
      if (press?.mode === "move") {
        const dx = press.curX - press.startX;
        const dy = press.curY - press.startY;
        ctx.save();
        ctx.globalAlpha = 0.9;
        for (const b of cache.allBonds()) {
          const ma = press.moveAtoms.has(b.a);
          const mb = press.moveAtoms.has(b.b);
          if (!ma && !mb) continue;
          const [x1, y1] = toScreen(b.x1 + (ma ? dx : 0), b.y1 + (ma ? dy : 0));
          const [x2, y2] = toScreen(b.x2 + (mb ? dx : 0), b.y2 + (mb ? dy : 0));
          drawGhostBond(ctx, x1, y1, x2, y2, 1, 0, pal.ghost, cam);
        }
        ctx.fillStyle = pal.ghost;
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

      // Bond drag: 15-degree snap guide + magnetic merge halo + CCW angle pill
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
        ctx.fillStyle = snap.mergeTarget ? pal.accentSoft : pal.accentFaint;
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
        ctx.fillStyle = pal.accentFaint;
        ctx.strokeStyle = pal.accent;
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
        ctx.fillStyle = pal.accentFaint;
        ctx.fill();
        ctx.strokeStyle = pal.accent;
        ctx.setLineDash([4, 3]);
        ctx.lineWidth = 1;
        ctx.stroke();
        ctx.setLineDash([]);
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
      layer0DirtyRef.current = true;
      scheduler.markDirty();
    });
    resizeObserver.observe(container);

    const detachTrackpad = attachDrawTrackpadNormalizer(canvas, {
      onPan: (dxPx, dyPx) => {
        const cam = cameraRef.current;
        cam.cx -= dxPx / cam.pxPerPt;
        cam.cy -= dyPx / cam.pxPerPt;
        layer0DirtyRef.current = true;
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
        scheduler.markDirty();
      },
    });

    // ---------------------------------------------------------------------------------------
    // Pointer interaction
    // ---------------------------------------------------------------------------------------
    const styleLen = (): number => getStyleSpec(styleIdRef.current).fixedBondLengthPt;

    const setCursor = (hit: DecodedHitEntry | null): void => {
      const tool = toolRef.current;
      let c = "default";
      if (spacePanRef.current) c = "grab";
      else if (tool === "text") c = isAtomish(hit) ? "text" : "copy";
      else if (tool === "select" || tool === "lasso") {
        const sel = selectionRef.current;
        const onSel =
          hit !== null &&
          (sel.atoms.has(hitCacheRef.current.atomIdFor(hit.id)) || sel.bonds.has(hit.id));
        c = hit ? (onSel ? "move" : "pointer") : tool === "lasso" ? "crosshair" : "default";
      } else c = hit ? "pointer" : "crosshair";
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

    const commitClick = (p: Press): void => {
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
            if (!p.shift) selectionRef.current = { atoms: new Set(), bonds: new Set() };
          } else {
            const isBond = hit.kind === "bond";
            const id = isBond ? hit.id : hitCacheRef.current.atomIdFor(hit.id);
            const set = isBond ? sel.bonds : sel.atoms;
            if (p.shift) {
              if (set.has(id)) set.delete(id);
              else set.add(id);
            } else {
              selectionRef.current = {
                atoms: isBond ? new Set() : new Set([id]),
                bonds: isBond ? new Set([id]) : new Set(),
              };
            }
          }
          emitSelection();
          return;
        }
        case "bond":
          if (isAtomish(hit)) emit({ op: "bond_from_atom", atom_id: hit.id, preset });
          else if (hit?.kind === "bond") emit({ op: "bond_click", bond_id: hit.id, preset });
          else emit({ op: "bond_at_point", x: p.startX, y: p.startY, preset });
          return;
        case "ring":
          if (isAtomish(hit)) emit({ op: "ring_on_atom", ring, atom_id: hit.id });
          else if (hit?.kind === "bond") emit({ op: "fuse_ring", ring, bond_id: hit.id });
          else emit({ op: "stamp_ring", ring, x: p.startX, y: p.startY });
          return;
        case "chain":
          if (isAtomish(hit)) emit({ op: "bond_from_atom", atom_id: hit.id, preset: "single" });
          else emit({ op: "chain", from_atom_id: null, x: p.startX, y: p.startY, angle_deg: 0, bonds: 2 });
          return;
        case "text":
          if (isAtomish(hit)) {
            const a = hitCacheRef.current.atom(hit.id) ?? hit;
            openEditorAt(hitCacheRef.current.atomIdFor(hit.id), a.anchorX, a.anchorY);
          } else if (!hit) {
            openEditorAt(null, p.startX, p.startY);
          }
          return;
        case "eraser":
          if (isAtomish(hit)) emit({ op: "erase_atom", atom_id: hit.id });
          else if (hit?.kind === "bond") emit({ op: "erase_bond", bond_id: hit.id });
          return;
      }
    };

    const beginDrag = (p: Press): void => {
      const tool = toolRef.current;
      const hit = p.hit;
      wantPreview(null, null);
      if (tool === "bond") {
        if (hit?.kind === "bond") return; // clicks only
        p.mode = "bond";
      } else if (tool === "chain") {
        p.mode = "chain";
      } else if (tool === "select" || tool === "lasso") {
        if (hit) {
          const sel = selectionRef.current;
          const id = hit.kind === "bond" ? hit.id : hitCacheRef.current.atomIdFor(hit.id);
          const inSel = hit.kind === "bond" ? sel.bonds.has(id) : sel.atoms.has(id);
          if (!inSel) {
            // Dragging an unselected item grabs its whole molecule (⌥ = just this atom / bond).
            if (p.alt) {
              selectionRef.current =
                hit.kind === "bond"
                  ? { atoms: new Set(), bonds: new Set([id]) }
                  : { atoms: new Set([id]), bonds: new Set() };
            } else {
              const anchorAtom =
                hit.kind === "bond" ? hitCacheRef.current.bond(id)?.a ?? id : id;
              selectionRef.current = hitCacheRef.current.fragmentOf(anchorAtom);
            }
            emitSelection();
          }
          p.mode = "move";
          p.moveAtoms = atomsForSelection();
        } else {
          p.mode = tool === "lasso" ? "lasso" : "marquee";
          p.lasso = [[p.startX, p.startY]];
        }
      }
    };

    const updateDrag = (p: Press): void => {
      if (p.mode === "bond") {
        const from = isAtomish(p.hit) ? hitCacheRef.current.atom(p.hit.id) ?? p.hit : null;
        const sx = from ? from.anchorX : p.startX;
        const sy = from ? from.anchorY : p.startY;
        snapGuideRef.current = hitCacheRef.current.computeSnapGuide(
          sx,
          sy,
          from ? hitCacheRef.current.atomIdFor(p.hit!.id) : null,
          p.curX,
          p.curY,
          styleLen(),
        );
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
        const op: DrawOp = {
          op: "chain",
          from_atom_id: from ? p.hit!.id : null,
          x: p.startX,
          y: p.startY,
          angle_deg: angle,
          bonds,
        };
        wantPreview(`chain:${op.from_atom_id ?? `${p.startX.toFixed(2)},${p.startY.toFixed(2)}`}:${angle}:${bonds}`, op);
      } else if (p.mode === "lasso") {
        const last = p.lasso[p.lasso.length - 1]!;
        if (Math.hypot(last[0] - p.curX, last[1] - p.curY) * cameraRef.current.pxPerPt > 3) {
          p.lasso.push([p.curX, p.curY]);
        }
      }
      scheduler.markDirty();
    };

    const finishDrag = (p: Press): void => {
      const emit = callbacksRef.current.onEdit;
      const preset = presetRef.current;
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
        }
      } else if (p.mode === "marquee") {
        const minX = Math.min(p.startX, p.curX);
        const maxX = Math.max(p.startX, p.curX);
        const minY = Math.min(p.startY, p.curY);
        const maxY = Math.max(p.startY, p.curY);
        const base = p.shift ? selectionRef.current : { atoms: new Set<string>(), bonds: new Set<string>() };
        const atoms = new Set(base.atoms);
        for (const a of hitCacheRef.current.allAtoms()) {
          if (a.anchorX >= minX && a.anchorX <= maxX && a.anchorY >= minY && a.anchorY <= maxY) atoms.add(a.id);
        }
        const bonds = new Set(base.bonds);
        for (const b of hitCacheRef.current.allBonds()) {
          if (atoms.has(b.a) && atoms.has(b.b)) bonds.add(b.id);
        }
        selectionRef.current = { atoms, bonds };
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
        const base = p.shift ? selectionRef.current : { atoms: new Set<string>(), bonds: new Set<string>() };
        const atoms = new Set(base.atoms);
        for (const a of hitCacheRef.current.allAtoms()) {
          if (inside(a.anchorX, a.anchorY)) atoms.add(a.id);
        }
        const bonds = new Set(base.bonds);
        for (const b of hitCacheRef.current.allBonds()) {
          if (atoms.has(b.a) && atoms.has(b.b)) bonds.add(b.id);
        }
        selectionRef.current = { atoms, bonds };
        emitSelection();
      } else if (p.mode === "move") {
        const dx = p.curX - p.startX;
        const dy = p.curY - p.startY;
        if (Math.hypot(dx, dy) > 0.05 && p.moveAtoms.size > 0) {
          emit({ op: "move_atoms", atom_ids: [...p.moveAtoms], dx, dy });
        }
      }
      snapGuideRef.current = null;
      chainBadgeRef.current = null;
      wantPreview(null, null);
    };

    const onPointerMove = (e: PointerEvent): void => {
      const world = screenToWorld(e.clientX, e.clientY);
      lastWorldRef.current = world;
      const p = pressRef.current;
      if (p) {
        if (p.mode === "pan") {
          const cam = cameraRef.current;
          cam.cx = p.origCx - (e.clientX - p.startClientX) / cam.pxPerPt;
          cam.cy = p.origCy - (e.clientY - p.startClientY) / cam.pxPerPt;
          layer0DirtyRef.current = true;
          scheduler.markDirty();
          return;
        }
        p.curX = world.x;
        p.curY = world.y;
        if (p.mode === "pending") {
          if (Math.hypot(e.clientX - p.startClientX, e.clientY - p.startClientY) > CLICK_SLOP_PX) {
            beginDrag(p);
          }
        }
        if (p.mode !== "pending") updateDrag(p);
        callbacksRef.current.onHoverChange(hoveredRef.current, world);
        return;
      }

      const hit = hitCacheRef.current.queryPoint(world.x, world.y, HIT_TOL_PT);
      const prev = hoveredRef.current;
      if (hit?.id !== prev?.id || hit?.kind !== prev?.kind) {
        hoveredRef.current = hit;
        scheduler.markDirty();
      }
      updateHoverPreview(hit, world);
      setCursor(hit);
      callbacksRef.current.onHoverChange(hit, world);
    };

    const onPointerDown = (e: PointerEvent): void => {
      if (e.button !== 0 && e.button !== 1) return;
      canvas.setPointerCapture(e.pointerId);
      const world = screenToWorld(e.clientX, e.clientY);
      const cam = cameraRef.current;
      const pan = spacePanRef.current || e.button === 1;
      pressRef.current = {
        mode: pan ? "pan" : "pending",
        startClientX: e.clientX,
        startClientY: e.clientY,
        startX: world.x,
        startY: world.y,
        curX: world.x,
        curY: world.y,
        hit: pan ? null : hitCacheRef.current.queryPoint(world.x, world.y, HIT_TOL_PT),
        shift: e.shiftKey,
        alt: e.altKey,
        origCx: cam.cx,
        origCy: cam.cy,
        lasso: [],
        moveAtoms: new Set(),
      };
      if (pan) canvas.style.cursor = "grabbing";
    };

    const onPointerUp = (e: PointerEvent): void => {
      if (canvas.hasPointerCapture(e.pointerId)) {
        canvas.releasePointerCapture(e.pointerId);
      }
      const p = pressRef.current;
      pressRef.current = null;
      if (!p) return;
      if (p.mode === "pending") commitClick(p);
      else if (p.mode !== "pan") finishDrag(p);
      scheduler.markDirty();
      refreshHover();
    };

    const onPointerCancel = (): void => {
      pressRef.current = null;
      snapGuideRef.current = null;
      chainBadgeRef.current = null;
      wantPreview(null, null);
      scheduler.markDirty();
    };

    const onDoubleClick = (e: MouseEvent): void => {
      const tool = toolRef.current;
      if (tool !== "select" && tool !== "lasso") return;
      const world = screenToWorld(e.clientX, e.clientY);
      const hit = hitCacheRef.current.queryPoint(world.x, world.y, HIT_TOL_PT);
      if (!hit) return;
      const atomId =
        hit.kind === "bond" ? hitCacheRef.current.bond(hit.id)?.a : hitCacheRef.current.atomIdFor(hit.id);
      if (!atomId) return;
      selectionRef.current = hitCacheRef.current.fragmentOf(atomId);
      emitSelection();
    };

    const onPointerLeave = (): void => {
      lastWorldRef.current = null;
      if (hoveredRef.current !== null) {
        hoveredRef.current = null;
        scheduler.markDirty();
      }
      if (!pressRef.current) wantPreview(null, null);
      callbacksRef.current.onHoverChange(null, null);
    };

    canvas.addEventListener("pointermove", onPointerMove);
    canvas.addEventListener("pointerdown", onPointerDown);
    canvas.addEventListener("pointerup", onPointerUp);
    canvas.addEventListener("pointercancel", onPointerCancel);
    canvas.addEventListener("pointerleave", onPointerLeave);
    canvas.addEventListener("dblclick", onDoubleClick);

    return () => {
      resizeObserver.disconnect();
      detachTrackpad();
      canvas.removeEventListener("pointermove", onPointerMove);
      canvas.removeEventListener("pointerdown", onPointerDown);
      canvas.removeEventListener("pointerup", onPointerUp);
      canvas.removeEventListener("pointercancel", onPointerCancel);
      canvas.removeEventListener("pointerleave", onPointerLeave);
      canvas.removeEventListener("dblclick", onDoubleClick);
      refreshHoverRef.current = () => {};
      scheduler.dispose();
    };
  }, []);

  const commitLabel = (text: string): void => {
    const edit = labelEdit;
    setLabelEdit(null);
    const clean = text.trim();
    if (!edit || clean.length === 0) return;
    callbacksRef.current.onEdit({ op: "set_label", atom_id: edit.atomId, x: edit.wx, y: edit.wy, text: clean });
  };

  return (
    <div
      ref={containerRef}
      className={`viewport-stage ${printPreviewLock ? "is-print-lock" : ""}`}
      aria-label="BondSmith Draw Canvas"
    >
      <canvas ref={canvasRef} className="viewport-canvas" />
      {labelEdit && (
        <div className="label-editor" style={{ left: labelEdit.sx, top: labelEdit.sy }}>
          <input
            autoFocus
            className="label-editor-input"
            value={labelDraft}
            placeholder={labelEdit.atomId ? "OH, NHBoc, CO2Me…" : "New atom: N, OH, Ph…"}
            aria-label="Atom label or abbreviation"
            spellCheck={false}
            onChange={(e) => setLabelDraft(e.target.value)}
            onKeyDown={(e) => {
              e.stopPropagation();
              if (e.key === "Enter") commitLabel(labelDraft);
              else if (e.key === "Escape") {
                labelCancelledRef.current = true;
                setLabelEdit(null);
              }
            }}
            onBlur={() => {
              if (!labelCancelledRef.current && labelDraft.trim()) commitLabel(labelDraft);
              else setLabelEdit(null);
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
                  commitLabel(s);
                }}
              >
                {s}
              </button>
            ))}
          </div>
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

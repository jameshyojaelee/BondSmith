import React, { useEffect, useRef } from "react";
import { cmToPt, getStyleSpec, type StyleSheetId } from "../data/styles";
import type { DecodedDisplayScene, DecodedHitEntry } from "../ipc/wire";
import { ReadOnlyHitCache, type SnapGuideResult } from "./hitCache";
import { DemandScheduler, type SchedulerTelemetry } from "./scheduler";
import { attachDrawTrackpadNormalizer } from "./trackpad";

export type DrawToolId =
  | "select"
  | "lasso"
  | "bond"
  | "rings"
  | "chain"
  | "text"
  | "arrows"
  | "brackets"
  | "eraser"
  | "cleanup";

export interface DrawCanvasProps {
  readonly scene: DecodedDisplayScene | null;
  readonly activeStyleId: StyleSheetId;
  readonly activeTool: DrawToolId;
  readonly printPreviewLock: boolean;
  readonly spacePanHeld: boolean;
  readonly onHoverChange: (entry: DecodedHitEntry | null, worldPt: { x: number; y: number } | null) => void;
  readonly onTelemetry: (telemetry: SchedulerTelemetry) => void;
  readonly onCommitGhostBond: (fromId: string, toId: string | null, angleDeg: number) => void;
}

interface Camera {
  cx: number;
  cy: number;
  /** Screen CSS pixels per PostScript point. */
  pxPerPt: number;
}

export const DrawCanvas: React.FC<DrawCanvasProps> = ({
  scene,
  activeStyleId,
  activeTool,
  printPreviewLock,
  spacePanHeld,
  onHoverChange,
  onTelemetry,
  onCommitGhostBond,
}) => {
  const containerRef = useRef<HTMLDivElement | null>(null);
  const canvasRef = useRef<HTMLCanvasElement | null>(null);

  // Offscreen Layer-0 bitmap cache (re-rasterized ONLY when scene, camera, DPR, or Print Preview changes)
  const layer0CanvasRef = useRef<HTMLCanvasElement | null>(null);
  const layer0DirtyRef = useRef<boolean>(true);

  const schedulerRef = useRef<DemandScheduler | null>(null);
  const hitCacheRef = useRef<ReadOnlyHitCache>(new ReadOnlyHitCache());
  const sceneRef = useRef<DecodedDisplayScene | null>(scene);
  const styleIdRef = useRef<StyleSheetId>(activeStyleId);
  const toolRef = useRef<DrawToolId>(activeTool);
  const printLockRef = useRef<boolean>(printPreviewLock);
  const spacePanRef = useRef<boolean>(spacePanHeld);

  const cameraRef = useRef<Camera>({ cx: 10, cy: -8, pxPerPt: 4.4 });
  const hoveredRef = useRef<DecodedHitEntry | null>(null);
  const dragPanRef = useRef<{ startX: number; startY: number; origCx: number; origCy: number } | null>(null);
  const ghostAnchorRef = useRef<DecodedHitEntry | null>(null);
  const snapGuideRef = useRef<SnapGuideResult | null>(null);

  const callbacksRef = useRef({ onHoverChange, onTelemetry, onCommitGhostBond });
  callbacksRef.current = { onHoverChange, onTelemetry, onCommitGhostBond };

  // Keep refs synced and mark dirty on prop changes
  useEffect(() => {
    sceneRef.current = scene;
    if (scene) {
      hitCacheRef.current.load(scene.hitEntries);
    }
    layer0DirtyRef.current = true;
    schedulerRef.current?.markDirty();
  }, [scene]);

  useEffect(() => {
    styleIdRef.current = activeStyleId;
    layer0DirtyRef.current = true;
    schedulerRef.current?.markDirty();
  }, [activeStyleId]);

  useEffect(() => {
    toolRef.current = activeTool;
    schedulerRef.current?.markDirty();
  }, [activeTool]);

  useEffect(() => {
    printLockRef.current = printPreviewLock;
    layer0DirtyRef.current = true;
    schedulerRef.current?.markDirty();
  }, [printPreviewLock]);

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
      const sx = clientX - rect.left;
      const sy = clientY - rect.top;
      return {
        x: cam.cx + (sx - rect.width * 0.5) / cam.pxPerPt,
        y: cam.cy + (sy - rect.height * 0.5) / cam.pxPerPt,
      };
    };

    const worldToScreen = (wx: number, wy: number, w: number, h: number): [number, number] => {
      const cam = cameraRef.current;
      return [
        w * 0.5 + (wx - cam.cx) * cam.pxPerPt,
        h * 0.5 + (wy - cam.cy) * cam.pxPerPt,
      ];
    };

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
      ctx.save();
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

      // Paper background
      ctx.fillStyle = isPrint ? "#FFFFFF" : "#FCFDFE";
      ctx.fillRect(0, 0, cssW, cssH);

      // Subtle architectural dot grid (hidden in Print Preview Lock)
      const cam = cameraRef.current;
      if (!isPrint && cam.pxPerPt >= 2.0) {
        const stepPt = 14.4;
        const stepPx = stepPt * cam.pxPerPt;
        if (stepPx >= 18) {
          const offsetX = (cssW * 0.5 - cam.cx * cam.pxPerPt) % stepPx;
          const offsetY = (cssH * 0.5 - cam.cy * cam.pxPerPt) % stepPx;
          ctx.fillStyle = "rgba(148, 163, 184, 0.24)";
          for (let x = offsetX < 0 ? offsetX + stepPx : offsetX; x < cssW; x += stepPx) {
            for (let y = offsetY < 0 ? offsetY + stepPx : offsetY; y < cssH; y += stepPx) {
              ctx.fillRect(x - 0.6, y - 0.6, 1.2, 1.2);
            }
          }
        }
      }

      // Print Preview Lock: exact journal 1-column & 2-column rulers
      if (isPrint) {
        const spec = getStyleSpec(styleIdRef.current);
        if (spec.singleColumnCm !== null && spec.doubleColumnCm !== null) {
          const drawColumnRule = (cm: number, label: string, color: string): void => {
            const halfPt = cmToPt(cm) * 0.5;
            const [leftX] = worldToScreen(-halfPt, 0, cssW, cssH);
            const [rightX] = worldToScreen(halfPt, 0, cssW, cssH);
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

          drawColumnRule(spec.singleColumnCm, `${spec.shortName} 1-Col`, "rgba(15, 118, 110, 0.72)");
          drawColumnRule(spec.doubleColumnCm, `${spec.shortName} 2-Col`, "rgba(37, 99, 235, 0.55)");
        }
      }

      // Render Rust-emitted BSDS primitives ONLY (zero independent TS typography/clipping)
      const currentScene = sceneRef.current;
      if (currentScene) {
        ctx.translate(cssW * 0.5 - cam.cx * cam.pxPerPt, cssH * 0.5 - cam.cy * cam.pxPerPt);
        ctx.scale(cam.pxPerPt, cam.pxPerPt);

        // 1. Filled polygons (solid wedges, arrowheads)
        for (let i = 0; i < currentScene.polygons.length; i++) {
          const poly = currentScene.polygons[i]!;
          if (poly.points.length < 6) continue;
          ctx.fillStyle = isPrint ? "#000000" : poly.colorCss;
          ctx.beginPath();
          ctx.moveTo(poly.points[0]!, poly.points[1]!);
          for (let j = 2; j < poly.points.length; j += 2) {
            ctx.lineTo(poly.points[j]!, poly.points[j + 1]!);
          }
          ctx.closePath();
          ctx.fill();
        }

        // 2. Lines (already bond-tip clipped & mitered by Rust)
        for (let i = 0; i < currentScene.lines.length; i++) {
          const line = currentScene.lines[i]!;
          ctx.strokeStyle = isPrint ? "#000000" : line.colorCss;
          ctx.lineWidth = line.widthPt;
          ctx.lineCap = line.cap;
          ctx.setLineDash(line.dashed ? [2.2, 1.8] : []);
          ctx.beginPath();
          ctx.moveTo(line.x1, line.y1);
          ctx.lineTo(line.x2, line.y2);
          ctx.stroke();
        }
        ctx.setLineDash([]);

        // 3. Positioned glyph runs (baseline coordinates emitted exclusively by Rust)
        ctx.textAlign = "left";
        ctx.textBaseline = "alphabetic";
        for (let i = 0; i < currentScene.glyphRuns.length; i++) {
          const run = currentScene.glyphRuns[i]!;
          const weight = run.bold ? "700" : "400";
          const slant = run.italic ? "italic" : "normal";
          ctx.font = `${slant} ${weight} ${run.fontSizePt}px "${run.fontFamily}", sans-serif`;
          ctx.fillStyle = isPrint ? "#000000" : run.colorCss;
          ctx.fillText(run.text, run.x, run.y);
        }
      }

      ctx.restore();
      layer0DirtyRef.current = false;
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

      // Blit cached Layer-0 bitmap in 1 GPU/compositor copy
      ctx.save();
      ctx.setTransform(1, 0, 0, 1, 0, 0);
      ctx.drawImage(layer0, 0, 0);
      ctx.restore();

      // Layer-1 Active Overlay (120Hz hover halos, 15-degree snap guides, ghost previews)
      const cam = cameraRef.current;
      ctx.save();
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

      const hovered = hoveredRef.current;
      if (hovered && !printLockRef.current) {
        const [sx, sy] = worldToScreen(hovered.anchorX, hovered.anchorY, cssW, cssH);
        if (hovered.kind === "atom" || hovered.kind === "superatom") {
          ctx.beginPath();
          ctx.arc(sx, sy, Math.max(9, 4.2 * cam.pxPerPt), 0, Math.PI * 2);
          ctx.fillStyle = "rgba(15, 118, 110, 0.14)";
          ctx.fill();
          ctx.strokeStyle = "rgba(15, 118, 110, 0.85)";
          ctx.lineWidth = 1.5;
          ctx.stroke();
        } else if (hovered.kind === "bond") {
          const halfX = hovered.auxX * 0.5;
          const halfY = hovered.auxY * 0.5;
          const [x1, y1] = worldToScreen(hovered.anchorX - halfX, hovered.anchorY - halfY, cssW, cssH);
          const [x2, y2] = worldToScreen(hovered.anchorX + halfX, hovered.anchorY + halfY, cssW, cssH);
          ctx.strokeStyle = "rgba(15, 118, 110, 0.28)";
          ctx.lineWidth = Math.max(7, 2.4 * cam.pxPerPt);
          ctx.lineCap = "round";
          ctx.beginPath();
          ctx.moveTo(x1, y1);
          ctx.lineTo(x2, y2);
          ctx.stroke();
        }
      }

      const snap = snapGuideRef.current;
      if (snap) {
        const [x1, y1] = worldToScreen(snap.startX, snap.startY, cssW, cssH);
        const [x2, y2] = worldToScreen(snap.endX, snap.endY, cssW, cssH);

        // 15-degree dashed guide + ghost bond preview
        ctx.save();
        ctx.strokeStyle = snap.mergeTarget ? "#0F766E" : "#1D4ED8";
        ctx.lineWidth = 1.75;
        ctx.setLineDash([4, 3]);
        ctx.beginPath();
        ctx.moveTo(x1, y1);
        ctx.lineTo(x2, y2);
        ctx.stroke();
        ctx.setLineDash([]);

        // Magnetic merge ring or end vertex
        ctx.beginPath();
        ctx.arc(x2, y2, snap.mergeTarget ? 10 : 4.5, 0, Math.PI * 2);
        ctx.fillStyle = snap.mergeTarget
          ? "rgba(15, 118, 110, 0.22)"
          : "rgba(29, 78, 216, 0.18)";
        ctx.fill();
        ctx.stroke();

        // Compact angle pill
        const mx = (x1 + x2) * 0.5 + 8;
        const my = (y1 + y2) * 0.5 - 8;
        ctx.fillStyle = "rgba(15, 23, 42, 0.86)";
        ctx.fillRect(mx - 4, my - 11, 44, 16);
        ctx.fillStyle = "#F8FAFC";
        ctx.font = '500 10px "JetBrains Mono", monospace';
        ctx.fillText(`${snap.snappedAngleDeg}°`, mx, my + 1);
        ctx.restore();
      }

      ctx.restore();
    };

    const scheduler = new DemandScheduler(
      () => drawFrame(),
      (t) => callbacksRef.current.onTelemetry(t),
    );
    schedulerRef.current = scheduler;

    // Initial single paint (then strictly 0 Hz idle!)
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

    const onPointerMove = (e: PointerEvent): void => {
      if (dragPanRef.current) {
        const cam = cameraRef.current;
        cam.cx = dragPanRef.current.origCx - (e.clientX - dragPanRef.current.startX) / cam.pxPerPt;
        cam.cy = dragPanRef.current.origCy - (e.clientY - dragPanRef.current.startY) / cam.pxPerPt;
        layer0DirtyRef.current = true;
        scheduler.markDirty();
        return;
      }

      const world = screenToWorld(e.clientX, e.clientY);

      if (ghostAnchorRef.current) {
        const styleSpec = getStyleSpec(styleIdRef.current);
        snapGuideRef.current = hitCacheRef.current.computeSnapGuide(
          ghostAnchorRef.current,
          world.x,
          world.y,
          styleSpec.fixedBondLengthPt,
        );
        scheduler.markDirty();
        return;
      }

      const hit = hitCacheRef.current.queryPoint(world.x, world.y, 2.2);
      const prev = hoveredRef.current;
      if (hit?.id !== prev?.id || hit?.kind !== prev?.kind) {
        hoveredRef.current = hit;
        scheduler.markDirty();
      }
      callbacksRef.current.onHoverChange(hit, world);
    };

    const onPointerDown = (e: PointerEvent): void => {
      canvas.setPointerCapture(e.pointerId);
      if (spacePanRef.current || e.button === 1) {
        const cam = cameraRef.current;
        dragPanRef.current = {
          startX: e.clientX,
          startY: e.clientY,
          origCx: cam.cx,
          origCy: cam.cy,
        };
        return;
      }

      if (e.button === 0 && toolRef.current === "bond") {
        const world = screenToWorld(e.clientX, e.clientY);
        const hit = hitCacheRef.current.queryPoint(world.x, world.y, 3.0);
        if (hit && (hit.kind === "atom" || hit.kind === "superatom")) {
          ghostAnchorRef.current = hit;
          const styleSpec = getStyleSpec(styleIdRef.current);
          snapGuideRef.current = hitCacheRef.current.computeSnapGuide(
            hit,
            world.x,
            world.y,
            styleSpec.fixedBondLengthPt,
          );
          scheduler.markDirty();
        }
      }
    };

    const onPointerUp = (e: PointerEvent): void => {
      if (canvas.hasPointerCapture(e.pointerId)) {
        canvas.releasePointerCapture(e.pointerId);
      }
      dragPanRef.current = null;
      if (ghostAnchorRef.current && snapGuideRef.current) {
        callbacksRef.current.onCommitGhostBond(
          ghostAnchorRef.current.id,
          snapGuideRef.current.mergeTarget?.id ?? null,
          snapGuideRef.current.snappedAngleDeg,
        );
        ghostAnchorRef.current = null;
        snapGuideRef.current = null;
        scheduler.markDirty();
      }
    };

    const onPointerLeave = (): void => {
      if (hoveredRef.current !== null) {
        hoveredRef.current = null;
        scheduler.markDirty();
      }
      callbacksRef.current.onHoverChange(null, null);
    };

    canvas.addEventListener("pointermove", onPointerMove);
    canvas.addEventListener("pointerdown", onPointerDown);
    canvas.addEventListener("pointerup", onPointerUp);
    canvas.addEventListener("pointerleave", onPointerLeave);

    return () => {
      resizeObserver.disconnect();
      detachTrackpad();
      canvas.removeEventListener("pointermove", onPointerMove);
      canvas.removeEventListener("pointerdown", onPointerDown);
      canvas.removeEventListener("pointerup", onPointerUp);
      canvas.removeEventListener("pointerleave", onPointerLeave);
      scheduler.dispose();
    };
  }, []);

  return (
    <div
      ref={containerRef}
      className={`viewport-stage ${printPreviewLock ? "is-print-lock" : ""}`}
      aria-label="BondSmith 120Hz Draw Canvas"
    >
      <canvas
        ref={canvasRef}
        className="viewport-canvas"
        style={{ cursor: spacePanHeld ? "grab" : activeTool === "bond" ? "crosshair" : "default" }}
      />
      {printPreviewLock && (
        <div className="print-lock-badge">
          Print Preview Lock · #FFFFFF / #000000 · {getStyleSpec(activeStyleId).shortName}
        </div>
      )}
    </div>
  );
};

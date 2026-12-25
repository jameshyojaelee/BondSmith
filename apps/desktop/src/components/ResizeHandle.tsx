import React, { useCallback, useRef, useState } from "react";

export interface PaneLayoutPrefs {
  readonly treeWidth: number;
  readonly inspectorWidth: number;
  readonly aiDrawerWidth: number;
  readonly assignSplitPct: number;
}

export const DEFAULT_PANE_LAYOUT: PaneLayoutPrefs = {
  treeWidth: 224,
  inspectorWidth: 292,
  aiDrawerWidth: 420,
  assignSplitPct: 50,
};

const PANE_LAYOUT_STORAGE_KEY = "bondsmith:paneLayout:v1";

function clamp(v: number, min: number, max: number): number {
  if (!Number.isFinite(v)) return min;
  return Math.max(min, Math.min(max, v));
}

export function readPaneLayoutPrefs(): PaneLayoutPrefs {
  if (typeof window === "undefined") return DEFAULT_PANE_LAYOUT;
  try {
    const raw = window.localStorage.getItem(PANE_LAYOUT_STORAGE_KEY);
    if (!raw) return DEFAULT_PANE_LAYOUT;
    const parsed = JSON.parse(raw) as Partial<Record<keyof PaneLayoutPrefs, unknown>>;
    return {
      treeWidth:
        typeof parsed.treeWidth === "number"
          ? clamp(Math.round(parsed.treeWidth), 160, 460)
          : DEFAULT_PANE_LAYOUT.treeWidth,
      inspectorWidth:
        typeof parsed.inspectorWidth === "number"
          ? clamp(Math.round(parsed.inspectorWidth), 240, 580)
          : DEFAULT_PANE_LAYOUT.inspectorWidth,
      aiDrawerWidth:
        typeof parsed.aiDrawerWidth === "number"
          ? clamp(Math.round(parsed.aiDrawerWidth), 320, 860)
          : DEFAULT_PANE_LAYOUT.aiDrawerWidth,
      assignSplitPct:
        typeof parsed.assignSplitPct === "number"
          ? clamp(Math.round(parsed.assignSplitPct * 10) / 10, 25, 75)
          : DEFAULT_PANE_LAYOUT.assignSplitPct,
    };
  } catch {
    return DEFAULT_PANE_LAYOUT;
  }
}

export function writePaneLayoutPrefs(prefs: PaneLayoutPrefs): void {
  if (typeof window === "undefined") return;
  try {
    window.localStorage.setItem(PANE_LAYOUT_STORAGE_KEY, JSON.stringify(prefs));
  } catch {
    // Ignore storage quota or private browsing restrictions.
  }
}

export interface ResizeHandleProps {
  /** Accessible name describing which panel this handle resizes. */
  readonly label: string;
  /**
   * Drag delta sign:
   * - `1`: dragging right increases value (left sidebar or left split pane)
   * - `-1`: dragging left increases value (right inspector or right drawer)
   */
  readonly direction: 1 | -1;
  /** Current pixel width (or percentage when `unit === "pct"`). */
  readonly value: number;
  readonly min: number;
  readonly max: number;
  /** Default value restored on double-click or Home key. */
  readonly defaultValue: number;
  readonly onChange: (nextValue: number) => void;
  /** Optional container ref used when `unit === "pct"` to convert pointer px deltas to %. */
  readonly containerRef?: React.RefObject<HTMLElement | null>;
  readonly unit?: "px" | "pct";
  readonly className?: string;
}

export const ResizeHandle: React.FC<ResizeHandleProps> = ({
  label,
  direction,
  value,
  min,
  max,
  defaultValue,
  onChange,
  containerRef,
  unit = "px",
  className = "",
}) => {
  const [dragging, setDragging] = useState(false);
  const dragRef = useRef<{
    pointerId: number;
    startX: number;
    startValue: number;
    containerWidth: number;
  } | null>(null);

  const finishDrag = useCallback((el: HTMLDivElement | null, pointerId?: number) => {
    dragRef.current = null;
    setDragging(false);
    document.body.classList.remove("bs-is-resizing-col");
    if (el && pointerId !== undefined) {
      try {
        if (el.hasPointerCapture(pointerId)) {
          el.releasePointerCapture(pointerId);
        }
      } catch {
        // Ignore already-released capture.
      }
    }
  }, []);

  const handlePointerDown = useCallback(
    (e: React.PointerEvent<HTMLDivElement>) => {
      if (e.button !== 0) return;
      e.preventDefault();
      const el = e.currentTarget;
      const containerWidth = containerRef?.current?.getBoundingClientRect().width ?? 0;
      dragRef.current = {
        pointerId: e.pointerId,
        startX: e.clientX,
        startValue: value,
        containerWidth,
      };
      setDragging(true);
      document.body.classList.add("bs-is-resizing-col");
      try {
        el.setPointerCapture(e.pointerId);
      } catch {
        // Non-capturing pointer environments still receive mousemove on element.
      }
    },
    [containerRef, value],
  );

  const handlePointerMove = useCallback(
    (e: React.PointerEvent<HTMLDivElement>) => {
      const state = dragRef.current;
      if (!state || e.pointerId !== state.pointerId) return;
      const dx = (e.clientX - state.startX) * direction;
      if (unit === "pct") {
        const width = Math.max(state.containerWidth, 240);
        const nextPct = clamp(state.startValue + (dx / width) * 100, min, max);
        onChange(Math.round(nextPct * 10) / 10);
      } else {
        onChange(Math.round(clamp(state.startValue + dx, min, max)));
      }
    },
    [direction, max, min, onChange, unit],
  );

  const handlePointerUp = useCallback(
    (e: React.PointerEvent<HTMLDivElement>) => {
      if (!dragRef.current || e.pointerId !== dragRef.current.pointerId) return;
      finishDrag(e.currentTarget, e.pointerId);
    },
    [finishDrag],
  );

  const handleKeyDown = useCallback(
    (e: React.KeyboardEvent<HTMLDivElement>) => {
      const step = unit === "pct" ? 2 : 16;
      if (e.key === "ArrowLeft") {
        e.preventDefault();
        onChange(clamp(value - step * direction, min, max));
      } else if (e.key === "ArrowRight") {
        e.preventDefault();
        onChange(clamp(value + step * direction, min, max));
      } else if (e.key === "Home") {
        e.preventDefault();
        onChange(defaultValue);
      }
    },
    [defaultValue, direction, max, min, onChange, unit, value],
  );

  return (
    <div
      role="separator"
      aria-label={label}
      aria-orientation="vertical"
      aria-valuemin={min}
      aria-valuemax={max}
      aria-valuenow={Math.round(value)}
      tabIndex={0}
      title={`${label} (drag to resize · double-click to reset)`}
      className={`bs-resize-handle${dragging ? " is-dragging" : ""}${className ? ` ${className}` : ""}`}
      onPointerDown={handlePointerDown}
      onPointerMove={handlePointerMove}
      onPointerUp={handlePointerUp}
      onPointerCancel={handlePointerUp}
      onDoubleClick={() => onChange(defaultValue)}
      onKeyDown={handleKeyDown}
    />
  );
};

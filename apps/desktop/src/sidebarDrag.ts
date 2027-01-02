import { useEffect, useSyncExternalStore } from "react";
import type React from "react";

/**
 * Dragging files, compounds and spectra in the sidebar, and blocks in the right panel. It follows the pointer instead of the
 * browser's own drag and drop: on a Mac the window takes that for files from Finder, and nothing
 * inside the page gets it.
 *
 * Marks in the page: `data-file-head` on the head of a file, `data-compound-id` on a compound (with
 * `data-file-id` in a file that is not on screen) and `data-spectrum-id` on a spectrum inside it; in the right panel
 * `data-block-id` on a block.
 */
export type DragItem =
  | { readonly kind: "block"; readonly id: string }
  | { readonly kind: "file"; readonly fileId: number }
  | { readonly kind: "compound"; readonly id: string }
  | { readonly kind: "spectrum"; readonly fileId?: number; readonly compoundId: string; readonly id: string };

/** Each goes before `beforeId`, or to the end when it is `null`. */
export type DropPlace =
  | { readonly kind: "block"; readonly beforeId: string | null }
  | { readonly kind: "file"; readonly beforeId: number | null }
  | { readonly kind: "compound"; readonly beforeId: string | null }
  | {
      readonly kind: "spectrum";
      readonly fileId?: number;
      readonly compoundId: string;
      readonly beforeId: string | null;
    };

export interface SidebarDrag {
  readonly item: DragItem;
  readonly place: DropPlace | null;
}

let drag: SidebarDrag | null = null;
const listeners = new Set<() => void>();

function publish(next: SidebarDrag | null): void {
  if (JSON.stringify(next) === JSON.stringify(drag)) return;
  drag = next;
  for (const l of listeners) l();
}

export function useSidebarDrag(): SidebarDrag | null {
  return useSyncExternalStore(
    (l) => {
      listeners.add(l);
      return () => listeners.delete(l);
    },
    () => drag,
  );
}

const fileIdOf = (el: HTMLElement): number | undefined =>
  el.dataset.fileId === undefined ? undefined : Number(el.dataset.fileId);

/** The first of `rows` whose middle is under the pointer, so the dragged one goes before it. */
function rowBelow(rows: Iterable<HTMLElement>, y: number): HTMLElement | null {
  for (const row of rows) {
    const r = row.getBoundingClientRect();
    if (y < r.top + r.height / 2) return row;
  }
  return null;
}

function findPlace(item: DragItem, list: HTMLElement, x: number, y: number): DropPlace | null {
  const box = list.getBoundingClientRect();
  if (x < box.left - 40 || x > box.right + 40) return null;
  if (item.kind === "file") {
    const row = rowBelow(list.querySelectorAll<HTMLElement>("[data-file-head]"), y);
    return { kind: "file", beforeId: row ? Number(row.dataset.fileHead) : null };
  }
  if (item.kind === "compound") {
    const row = rowBelow(list.querySelectorAll<HTMLElement>("[data-compound-id]:not([data-file-id])"), y);
    return { kind: "compound", beforeId: row?.dataset.compoundId ?? null };
  }
  if (item.kind === "block") {
    // By the titles, in the order seen on screen: a block can be taller than the window.
    const blocks = [...list.querySelectorAll<HTMLElement>("[data-block-id]")].sort(
      (a, b) => a.getBoundingClientRect().top - b.getBoundingClientRect().top,
    );
    const at = blocks.findIndex((b) => {
      const r = (b.firstElementChild ?? b).getBoundingClientRect();
      return y < r.top + r.height / 2;
    });
    return { kind: "block", beforeId: blocks[at]?.dataset.blockId ?? null };
  }
  const inside = Math.max(box.left + 12, Math.min(box.right - 12, x));
  const card = document.elementFromPoint(inside, y)?.closest<HTMLElement>("[data-compound-id]");
  if (!card || !list.contains(card)) return null;
  const row = rowBelow(card.querySelectorAll<HTMLElement>("[data-spectrum-id]"), y);
  return {
    kind: "spectrum",
    fileId: fileIdOf(card),
    compoundId: card.dataset.compoundId ?? "",
    beforeId: row?.dataset.spectrumId ?? null,
  };
}

export interface SidebarDropHandlers {
  readonly onDrop: (item: DragItem, place: DropPlace) => void;
  /** A spectrum is held over the head of a file. */
  readonly onOverFile?: (fileId: number) => void;
}

let handlers: SidebarDropHandlers | null = null;

/** The sidebar says what a drop does. */
export function useSidebarDropHandlers(next: SidebarDropHandlers): void {
  useEffect(() => {
    handlers = next;
    return () => {
      if (handlers === next) handlers = null;
    };
  }, [next]);
}

/** For `onPointerDown` of a row: a click stays a click, a move of more than 5 px drags. */
export function beginSidebarDrag(
  e: React.PointerEvent<HTMLElement>,
  item: DragItem,
  onDrop?: (place: DropPlace) => void,
): void {
  if (e.button !== 0 || e.pointerType === "touch") return;
  if ((e.target as HTMLElement).closest("input, textarea")) return;
  const list = e.currentTarget.closest<HTMLElement>(".tree-list, .spectra-nav-groups, .inspector");
  if (!list) return;
  e.stopPropagation();
  const start = { x: e.clientX, y: e.clientY };
  let at = start;
  let active = false;
  let scroll = 0;
  let over: { readonly id: number; readonly since: number } | null = null;

  const look = (): void => {
    publish({ item, place: findPlace(item, list, at.x, at.y) });
    if (item.kind !== "spectrum") return;
    const head = document.elementFromPoint(at.x, at.y)?.closest<HTMLElement>("[data-file-head]");
    const id = head ? Number(head.dataset.fileHead) : null;
    if (id === null) over = null;
    else if (over?.id !== id) over = { id, since: performance.now() };
    else if (performance.now() - over.since > 450) handlers?.onOverFile?.(id);
  };
  // Keeps going while the pointer rests: the list scrolls at its edges, a folded file opens.
  const tick = (): void => {
    const box = list.getBoundingClientRect();
    const edge = 28;
    if (at.y < box.top + edge) list.scrollTop -= 7;
    else if (at.y > box.bottom - edge) list.scrollTop += 7;
    look();
    scroll = requestAnimationFrame(tick);
  };
  const onMove = (ev: PointerEvent): void => {
    at = { x: ev.clientX, y: ev.clientY };
    if (!active) {
      if (Math.hypot(at.x - start.x, at.y - start.y) < 5) return;
      active = true;
      document.body.classList.add("is-sidebar-dragging");
      window.getSelection()?.removeAllRanges();
      tick();
    }
    ev.preventDefault();
  };
  const end = (drop: boolean): void => {
    window.removeEventListener("pointermove", onMove);
    window.removeEventListener("pointerup", onUp);
    window.removeEventListener("pointercancel", onCancel);
    window.removeEventListener("blur", onCancel);
    window.removeEventListener("keydown", onKey, true);
    cancelAnimationFrame(scroll);
    if (!active) return;
    document.body.classList.remove("is-sidebar-dragging");
    // The button under the pointer is not to take this for a click.
    const noClick = (ev: MouseEvent): void => {
      ev.stopPropagation();
      ev.preventDefault();
    };
    window.addEventListener("click", noClick, { capture: true, once: true });
    window.setTimeout(() => window.removeEventListener("click", noClick, true), 0);
    const place = drop ? findPlace(item, list, at.x, at.y) : null;
    publish(null);
    if (!place) return;
    if (onDrop) onDrop(place);
    else handlers?.onDrop(item, place);
  };
  const onUp = (ev: PointerEvent): void => {
    at = { x: ev.clientX, y: ev.clientY };
    end(true);
  };
  const onCancel = (): void => end(false);
  const onKey = (ev: KeyboardEvent): void => {
    if (ev.key !== "Escape" || !active) return;
    ev.preventDefault();
    ev.stopPropagation();
    end(false);
  };
  window.addEventListener("pointermove", onMove);
  window.addEventListener("pointerup", onUp);
  window.addEventListener("pointercancel", onCancel);
  window.addEventListener("blur", onCancel);
  window.addEventListener("keydown", onKey, true);
}

/** `ids` with `id` put before `beforeId` (or last); `null` when that changes nothing. */
export function movedBefore<T>(ids: readonly T[], id: T, beforeId: T | null): T[] | null {
  if (!ids.includes(id) || beforeId === id) return null;
  const next = ids.filter((x) => x !== id);
  const at = beforeId === null ? next.length : next.indexOf(beforeId);
  if (at < 0) return null;
  next.splice(at, 0, id);
  return next.every((x, i) => x === ids[i]) ? null : next;
}

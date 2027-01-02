import React, { createContext, useContext, useEffect, useMemo, useState } from "react";
import { beginSidebarDrag, movedBefore, useSidebarDrag } from "../sidebarDrag";

/**
 * The blocks of the right panel fold on a click on their title and move when dragged by it (or with
 * Alt+Up/Down). Both are kept after a restart.
 */
const KEY = "bondsmith.spectra.foldedBlocks.v1";
const ORDER_KEY = "bondsmith.spectra.blockOrder.v1";
const CHANGED = "bondsmith:spectra-blocks";

/** As they come. A block of 1D and its counterpart of 2D share a place. */
const BLOCKS = [
  "input", "nucleus", "acquisition", "contours", "stack", "processing", "peaks",
  "impurities", "deconvolution", "qnmr", "chiral", "figure", "recipe", "stream",
] as const;
const placeOf = (id: string): string => id.replace(/-2d$/, "");

function readOrder(): readonly string[] {
  try {
    const saved: unknown = JSON.parse(window.localStorage.getItem(ORDER_KEY) ?? "[]");
    const known = (Array.isArray(saved) ? saved : []).filter((id) => (BLOCKS as readonly unknown[]).includes(id));
    const order = [...new Set(known as string[])];
    // A block that a newer version added goes after the one it follows by default.
    BLOCKS.forEach((id, i) => {
      if (!order.includes(id)) order.splice(i === 0 ? 0 : order.indexOf(BLOCKS[i - 1]!) + 1, 0, id);
    });
    return order;
  } catch {
    return BLOCKS;
  }
}

let order = readOrder();

function setOrder(next: readonly string[]): void {
  order = next;
  try {
    window.localStorage.setItem(ORDER_KEY, JSON.stringify(next));
  } catch {
    // It holds until the program is closed.
  }
  window.dispatchEvent(new Event(CHANGED));
}

function moveBlock(id: string, beforeId: string | null): void {
  const next = movedBefore(order, id, beforeId);
  if (next) setOrder(next);
}

/** Alt+Up/Down: past the next block that is on screen. */
function stepBlock(section: HTMLElement, id: string, delta: -1 | 1): void {
  const shown = [...(section.parentElement?.querySelectorAll<HTMLElement>("[data-block-id]") ?? [])].map(
    (b) => b.dataset.blockId ?? "",
  );
  const seen = order.filter((o) => shown.includes(o));
  const to = seen.indexOf(id) + delta;
  if (to < 0 || to >= seen.length) return;
  moveBlock(id, (delta < 0 ? seen[to] : seen[to + 1]) ?? null);
}

const isTitle = (e: React.SyntheticEvent): boolean =>
  (e.target as HTMLElement).closest(".section-fold, .bs-spec-accordion-btn") !== null;

function readFolded(): ReadonlySet<string> {
  try {
    const ids: unknown = JSON.parse(window.localStorage.getItem(KEY) ?? "[]");
    return new Set(Array.isArray(ids) ? ids.filter((id): id is string => typeof id === "string") : []);
  } catch {
    return new Set();
  }
}

let folded = readFolded();

export function setSectionFolded(id: string, fold: boolean): void {
  if (folded.has(id) === fold) return;
  const next = new Set(folded);
  if (fold) next.add(id);
  else next.delete(id);
  folded = next;
  try {
    window.localStorage.setItem(KEY, JSON.stringify([...next]));
  } catch {
    // It folds until the program is closed.
  }
  window.dispatchEvent(new Event(CHANGED));
}

const Fold = createContext<{ readonly folded: boolean; readonly toggle: () => void } | null>(null);

interface FoldingSectionProps extends React.HTMLAttributes<HTMLElement> {
  readonly id: string;
  readonly sectionRef?: React.Ref<HTMLElement>;
}

/** Its first child holds the `SectionTitle`; everything after it is hidden while the block is folded. */
export const FoldingSection: React.FC<FoldingSectionProps> = ({ id, sectionRef, children, ...rest }) => {
  const block = placeOf(id);
  const read = (): string => `${folded.has(id) ? 1 : 0}:${order.indexOf(block)}`;
  const [seen, setSeen] = useState(read);
  useEffect(() => {
    const again = (): void => setSeen(read());
    again();
    window.addEventListener(CHANGED, again);
    return () => window.removeEventListener(CHANGED, again);
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [id]);
  const isFolded = seen.startsWith("1");
  const value = useMemo(() => ({ folded: isFolded, toggle: () => setSectionFolded(id, !isFolded) }), [id, isFolded]);
  const drag = useSidebarDrag();
  const dragged = drag?.item.kind === "block" && drag.item.id === block;
  const dropHere = drag?.place?.kind === "block" && drag.place.beforeId === block;
  return (
    <section
      ref={sectionRef}
      {...rest}
      className={`inspector-section ${isFolded ? "is-folded" : ""} ${dragged ? "is-dragging" : ""} ${dropHere ? "is-drop-before" : ""}`}
      style={{ order: Number(seen.slice(2)) + 1 }}
      data-block-id={block}
      onPointerDown={(e) => {
        if (!isTitle(e)) return;
        beginSidebarDrag(e, { kind: "block", id: block }, (place) => {
          if (place.kind === "block") moveBlock(block, place.beforeId);
        });
      }}
      onKeyDown={(e) => {
        if (!e.altKey || (e.key !== "ArrowUp" && e.key !== "ArrowDown") || !isTitle(e)) return;
        e.preventDefault();
        e.stopPropagation();
        stepBlock(e.currentTarget, block, e.key === "ArrowUp" ? -1 : 1);
      }}
    >
      <Fold.Provider value={value}>{children}</Fold.Provider>
    </section>
  );
};

/** At the end of the panel: where a block dropped last goes, and the way back to the usual order. */
export const BlocksEnd: React.FC = () => {
  const drag = useSidebarDrag();
  const usual = (): boolean => order.every((id, i) => id === BLOCKS[i]);
  const [isUsual, setIsUsual] = useState(usual);
  useEffect(() => {
    const again = (): void => setIsUsual(usual());
    window.addEventListener(CHANGED, again);
    return () => window.removeEventListener(CHANGED, again);
  }, []);
  const dropLast = drag?.place?.kind === "block" && drag.place.beforeId === null;
  if (isUsual && !dropLast) return null;
  return (
    <div className={`inspector-blocks-end ${dropLast ? "is-drop-before" : ""}`} style={{ order: BLOCKS.length + 1 }}>
      {!isUsual && (
        <button type="button" className="mini-link-btn" onClick={() => setOrder(BLOCKS)}>
          Usual order of blocks
        </button>
      )}
    </div>
  );
};

export const SectionTitle: React.FC<{ readonly children: React.ReactNode; readonly flush?: boolean }> = ({
  children,
  flush = false,
}) => {
  const fold = useContext(Fold);
  return (
    <div className="panel-section-title" style={flush ? { marginBottom: 0 } : undefined}>
      <button
        type="button"
        className="section-fold"
        aria-expanded={!fold?.folded}
        title={`${fold?.folded ? "Click to show" : "Click to fold"}, drag to move`}
        onClick={() => fold?.toggle()}
      >
        <span className="bs-spec-caret" aria-hidden="true">{fold?.folded ? "▸" : "▾"}</span>
        <span>{children}</span>
      </button>
    </div>
  );
};

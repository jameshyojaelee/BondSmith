import React, { useEffect, useMemo, useRef, useState } from "react";
import { ALL_PALETTE_BINDINGS, formatChord, type KeyBinding } from "../data/keymaps";

export interface CommandPaletteProps {
  readonly open: boolean;
  readonly onClose: () => void;
  readonly onExecute: (action: string) => void;
}

const SCOPE_LABEL: Record<KeyBinding["scope"], string> = {
  Global: "Global",
  DrawOpenSpace: "Draw",
  DrawHoverAtom: "Hover Atom",
  DrawHoverBond: "Hover Bond",
  Spectra: "Spectra",
};

const V04_PALETTE_BINDINGS: readonly KeyBinding[] = [
  {
    scope: "Global",
    chord: "Shift+Mod+N",
    action: "ui.quick_insert",
    description: "Quick Insert Name / CAS / Template (⇧⌘N)",
    keywords: "quick insert name cas smiles iupac template boc binap omnibar",
  },
  {
    scope: "Global",
    chord: "Menu",
    action: "ui.examples_gallery",
    description: "Lab Examples Gallery",
    keywords: "examples gallery suzuki paclitaxel ibuprofen phenylacetaldehyde demo",
  },
  {
    scope: "DrawOpenSpace",
    chord: "Menu",
    action: "chem.conformer_3d",
    description: "3D Conformer Viewer",
    keywords: "3d conformer xyz view ball stick spacefill geometry",
  },
  {
    scope: "Spectra",
    chord: "Menu",
    action: "spectra.predict_shifts",
    description: "Predict ¹H/¹³C NMR Shifts",
    keywords: "predict nmr shifts 1h 13c chemical shift overlay ghost",
  },
  {
    scope: "Spectra",
    chord: "Menu",
    action: "spectra.auto_assign",
    description: "Auto-Assign NMR (Hungarian)",
    keywords: "auto assign hungarian nmr peaks match multiplet",
  },
  {
    scope: "Spectra",
    chord: "Menu",
    action: "spectra.open_multi_vendor",
    description: "Open JCAMP-DX / Varian / CSV Spectrum",
    keywords: "open jcamp dx jdx varian agilent csv tsv spectrum nmr",
  },
  {
    scope: "Global",
    chord: "Menu",
    action: "ui.export_chemical_formats",
    description: "Export CDX / CDXML / MOL / SDF / XYZ",
    keywords: "export cdx cdxml mol sdf xyz v2000 v3000 interchange",
  },
];

const PALETTE_ITEMS: readonly KeyBinding[] = [
  ...ALL_PALETTE_BINDINGS,
  ...V04_PALETTE_BINDINGS,
];

export const CommandPalette: React.FC<CommandPaletteProps> = ({
  open,
  onClose,
  onExecute,
}) => {
  const [query, setQuery] = useState("");
  const [activeIndex, setActiveIndex] = useState(0);
  const listRef = useRef<HTMLDivElement | null>(null);

  const matches = useMemo<readonly KeyBinding[]>(() => {
    const q = query.trim().toLowerCase();
    if (!q) return PALETTE_ITEMS.slice(0, 14);
    const scored: Array<{ item: KeyBinding; score: number }> = [];
    for (const b of PALETTE_ITEMS) {
      const desc = b.description.toLowerCase();
      const act = b.action.toLowerCase();
      const chord = b.chord.toLowerCase();
      const kw = (b.keywords ?? "").toLowerCase();
      let score = 0;
      if (desc.startsWith(q)) score = 100;
      else if (desc.includes(q)) score = 70;
      else if (kw.includes(q)) score = 60;
      else if (act.includes(q)) score = 40;
      else if (chord.includes(q)) score = 20;
      if (score > 0) scored.push({ item: b, score });
    }
    scored.sort((a, b) => b.score - a.score);
    return scored.slice(0, 14).map((s) => s.item);
  }, [query]);

  useEffect(() => {
    setActiveIndex(0);
  }, [query, open]);

  useEffect(() => {
    if (!open) return;
    const onKey = (e: KeyboardEvent): void => {
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopPropagation();
        onClose();
      }
    };
    window.addEventListener("keydown", onKey, true);
    return () => window.removeEventListener("keydown", onKey, true);
  }, [open, onClose]);

  useEffect(() => {
    if (!open) return;
    const activeEl = listRef.current?.querySelector<HTMLElement>(".palette-row.is-active");
    activeEl?.scrollIntoView({ block: "nearest" });
  }, [activeIndex, open, matches]);

  if (!open) return null;

  const runItem = (item: KeyBinding | undefined): void => {
    if (!item) return;
    onExecute(item.action);
    setQuery("");
    setActiveIndex(0);
    onClose();
  };

  return (
    <div className="palette-backdrop" onClick={onClose}>
      <div
        className="palette-dialog"
        role="dialog"
        aria-modal="true"
        aria-label="BondSmith Command Palette"
        onClick={(e) => e.stopPropagation()}
      >
        <input
          type="text"
          className="palette-input"
          autoFocus
          value={query}
          onChange={(e) => setQuery(e.target.value)}
          onKeyDown={(e) => {
            if (e.key === "Escape") {
              e.preventDefault();
              e.stopPropagation();
              onClose();
            } else if (e.key === "ArrowDown") {
              e.preventDefault();
              setActiveIndex((idx) => (matches.length > 0 ? (idx + 1) % matches.length : 0));
            } else if (e.key === "ArrowUp") {
              e.preventDefault();
              setActiveIndex((idx) =>
                matches.length > 0 ? (idx - 1 + matches.length) % matches.length : 0,
              );
            } else if (e.key === "Enter") {
              e.preventDefault();
              runItem(matches[activeIndex] ?? matches[0]);
            }
          }}
          placeholder="Search commands, elements, rings, NMR actions (e.g. Nitrogen, Benzene, Zoom, Guide)…"
        />
        <div ref={listRef} className="palette-list" role="listbox" aria-label="Matching commands">
          {matches.length === 0 ? (
            <div className="palette-empty">No matching commands for “{query}”</div>
          ) : (
            matches.map((item, idx) => {
              const active = idx === activeIndex;
              return (
                <button
                  key={`${item.scope}:${item.action}:${item.chord}`}
                  type="button"
                  role="option"
                  aria-selected={active}
                  className={`palette-row ${active ? "is-active" : ""}`}
                  onMouseEnter={() => setActiveIndex(idx)}
                  onClick={() => runItem(item)}
                >
                  <span className="palette-desc">{item.description}</span>
                  <span className="palette-meta">
                    <span className="palette-scope">{SCOPE_LABEL[item.scope]}</span>
                    <kbd>{formatChord(item.chord)}</kbd>
                  </span>
                </button>
              );
            })
          )}
        </div>
      </div>
    </div>
  );
};

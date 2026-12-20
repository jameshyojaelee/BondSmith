import React, { useMemo, useState } from "react";
import { ALL_PALETTE_BINDINGS, type KeyBinding } from "../data/keymaps";

export interface CommandPaletteProps {
  readonly open: boolean;
  readonly onClose: () => void;
  readonly onExecute: (action: string) => void;
}

export const CommandPalette: React.FC<CommandPaletteProps> = ({
  open,
  onClose,
  onExecute,
}) => {
  const [query, setQuery] = useState("");

  const matches = useMemo<readonly KeyBinding[]>(() => {
    const q = query.trim().toLowerCase();
    if (!q) return ALL_PALETTE_BINDINGS.slice(0, 12);
    return ALL_PALETTE_BINDINGS.filter(
      (b) =>
        b.description.toLowerCase().includes(q) ||
        b.action.toLowerCase().includes(q) ||
        b.chord.toLowerCase().includes(q),
    ).slice(0, 12);
  }, [query]);

  if (!open) return null;

  return (
    <div className="palette-backdrop" onClick={onClose}>
      <div
        className="palette-dialog"
        role="dialog"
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
              onClose();
            } else if (e.key === "Enter" && matches[0]) {
              onExecute(matches[0].action);
              setQuery("");
              onClose();
            }
          }}
          placeholder="Type a command (e.g. Phase, Print Preview, MS Office Copy, Clean Up)..."
        />
        <div className="palette-list">
          {matches.map((item) => (
            <button
              key={`${item.scope}:${item.chord}`}
              type="button"
              className="palette-row"
              onClick={() => {
                onExecute(item.action);
                setQuery("");
                onClose();
              }}
            >
              <span className="palette-desc">{item.description}</span>
              <span className="palette-meta">
                <span className="palette-scope">{item.scope}</span>
                <kbd>{item.chord}</kbd>
              </span>
            </button>
          ))}
        </div>
      </div>
    </div>
  );
};

import React, { useEffect, useState } from "react";
import type { ExportFormat, ExportOptionsRequest } from "../ipc/client";

export interface ExportOptionsModalProps {
  readonly open: boolean;
  readonly onClose: () => void;
  readonly onExport: (req: ExportOptionsRequest) => Promise<void>;
  readonly onOpenInFigsmith: () => Promise<void>;
}

export const ExportOptionsModal: React.FC<ExportOptionsModalProps> = ({
  open,
  onClose,
  onExport,
  onOpenInFigsmith,
}) => {
  const [format, setFormat] = useState<ExportFormat>("svg");
  const [transparentBg, setTransparentBg] = useState<boolean>(true);
  const [outlineText, setOutlineText] = useState<boolean>(false);
  const [dpi, setDpi] = useState<number>(600);
  const [busy, setBusy] = useState<boolean>(false);

  useEffect(() => {
    if (!open) return;
    const onKey = (e: KeyboardEvent): void => {
      if (e.key === "Escape") {
        e.preventDefault();
        onClose();
      }
    };
    window.addEventListener("keydown", onKey, true);
    return () => window.removeEventListener("keydown", onKey, true);
  }, [open, onClose]);

  if (!open) return null;

  const textAlwaysOutlined = format !== "svg";

  const submit = async (): Promise<void> => {
    setBusy(true);
    try {
      await onExport({
        format,
        path: null,
        transparentBg,
        outlineText: textAlwaysOutlined ? true : outlineText,
        dpi,
      });
      onClose();
    } finally {
      setBusy(false);
    }
  };

  return (
    <div className="palette-backdrop export-backdrop" onClick={onClose}>
      <div
        className="export-dialog"
        role="dialog"
        aria-modal="true"
        aria-label="Export Structure Options"
        onClick={(e) => e.stopPropagation()}
      >
        <header className="update-head">
          <strong>Export Structure</strong>
          <button type="button" className="chrome-icon-btn" onClick={onClose} aria-label="Close export modal">
            ×
          </button>
        </header>

        <div className="export-field">
          <span className="export-field-label">Format</span>
          <div className="segmented-choice" role="radiogroup" aria-label="Export format">
            {(
              [
                ["svg", "SVG"],
                ["pdf", "PDF 1.4"],
                ["png", "PNG"],
              ] as const
            ).map(([id, label]) => (
              <button
                key={id}
                type="button"
                role="radio"
                aria-checked={format === id}
                className={`choice-btn ${format === id ? "is-active" : ""}`}
                onClick={() => setFormat(id)}
              >
                {label}
              </button>
            ))}
          </div>
        </div>

        <div className="export-field">
          <span className="export-field-label">Background</span>
          <div className="segmented-choice" role="radiogroup" aria-label="Export background">
            <button
              type="button"
              role="radio"
              aria-checked={!transparentBg}
              className={`choice-btn ${!transparentBg ? "is-active" : ""}`}
              onClick={() => setTransparentBg(false)}
            >
              White (#FFFFFF)
            </button>
            <button
              type="button"
              role="radio"
              aria-checked={transparentBg}
              className={`choice-btn ${transparentBg ? "is-active" : ""}`}
              onClick={() => setTransparentBg(true)}
            >
              Transparent
            </button>
          </div>
        </div>

        <div className="export-field">
          <span className="export-field-label">
            Text{textAlwaysOutlined ? " (PDF & PNG always outline glyphs)" : ""}
          </span>
          <div className="segmented-choice" role="radiogroup" aria-label="Text rendering mode">
            <button
              type="button"
              role="radio"
              aria-checked={!textAlwaysOutlined && !outlineText}
              disabled={textAlwaysOutlined}
              className={`choice-btn ${!textAlwaysOutlined && !outlineText ? "is-active" : ""}`}
              onClick={() => setOutlineText(false)}
            >
              Editable text
            </button>
            <button
              type="button"
              role="radio"
              aria-checked={textAlwaysOutlined || outlineText}
              disabled={textAlwaysOutlined}
              className={`choice-btn ${textAlwaysOutlined || outlineText ? "is-active" : ""}`}
              onClick={() => setOutlineText(true)}
            >
              Outlined paths
            </button>
          </div>
        </div>

        <div className="export-field">
          <span className="export-field-label">Resolution (PNG DPI)</span>
          <div className="segmented-choice" role="radiogroup" aria-label="PNG DPI">
            {([300, 600, 1200] as const).map((val) => (
              <button
                key={val}
                type="button"
                role="radio"
                aria-checked={dpi === val}
                disabled={format !== "png"}
                className={`choice-btn ${dpi === val ? "is-active" : ""}`}
                onClick={() => setDpi(val)}
              >
                {val} dpi
              </button>
            ))}
          </div>
        </div>

        <footer className="export-actions">
          <button
            type="button"
            className="secondary-btn"
            disabled={busy}
            onClick={() => {
              setBusy(true);
              void onOpenInFigsmith()
                .then(() => onClose())
                .finally(() => setBusy(false));
            }}
          >
            Open in FigSmith…
          </button>
          <span className="update-spacer" />
          <button type="button" className="secondary-btn" onClick={onClose}>
            Cancel
          </button>
          <button type="button" className="primary-btn" disabled={busy} onClick={() => void submit()}>
            {busy ? "Exporting…" : `Export ${format.toUpperCase()}…`}
          </button>
        </footer>
      </div>
    </div>
  );
};

import React, { useState } from "react";
import type { CompoundSummary } from "../ipc/client";
import { spectrumDrag, spectrumDropBefore, type DraggedSpectrum, type CompoundSpectrumBadge, type SpectrumMove } from "./StudyTree";
import { PlusIcon } from "./Icons";

export interface SpectraNavigatorProps {
  readonly compounds: readonly CompoundSummary[];
  readonly spectraByCompound: Readonly<Record<string, readonly CompoundSpectrumBadge[]>>;
  readonly activeSpectrumId?: string;
  readonly collapsed: boolean;
  readonly onToggleCollapsed: () => void;
  readonly onNewCompound: () => void;
  readonly onNewFile?: () => void;
  readonly onSelectCompound: (compoundId: string) => void;
  readonly onSelectSpectrum: (compoundId: string, spectrumId: string) => void;
  readonly onSaveCompound: (compoundId: string) => void;
  readonly onMoveSpectrum: (move: SpectrumMove) => void;
  readonly onRemoveSpectrum: (compoundId: string, spectrumId: string) => void;
  /** The list of the open file is folded: only the file itself is shown. */
  readonly folded?: boolean;
  readonly filesBefore?: React.ReactNode;
  readonly filesAfter?: React.ReactNode;
  readonly onOpenNmrFolder: () => void;
  readonly onOpenNmrFiles: () => void;
}

const SaveTabIcon: React.FC = () => (
  <svg
    width={12}
    height={12}
    viewBox="0 0 16 16"
    fill="none"
    stroke="currentColor"
    strokeWidth={1.6}
    strokeLinecap="round"
    strokeLinejoin="round"
    aria-hidden="true"
  >
    <path d="M3 2.5h8l2.5 2.5v8.5h-11v-11Z" />
    <path d="M5.5 2.5v3.5h5v-3.5" />
    <rect x="5" y="9" width="6" height="4.5" />
  </svg>
);

export const SpectraNavigator: React.FC<SpectraNavigatorProps> = React.memo(({
  compounds,
  spectraByCompound,
  activeSpectrumId,
  collapsed,
  onToggleCollapsed,
  onNewCompound,
  onNewFile,
  onSelectCompound,
  onSelectSpectrum,
  onSaveCompound,
  onMoveSpectrum,
  onRemoveSpectrum,
  folded = false,
  filesBefore,
  filesAfter,
  onOpenNmrFolder,
  onOpenNmrFiles,
}) => {
  const [dragged, setDragged] = useState<DraggedSpectrum | null>(null);
  /** Drop place: before `beforeId`, or last in the compound when `null`. */
  const [drop, setDrop] = useState<{ readonly compoundId: string; readonly beforeId: string | null } | null>(null);
  const endDrag = (): void => {
    spectrumDrag.current = null;
    setDragged(null);
    setDrop(null);
  };

  if (collapsed) {
    return (
      <aside className="spectra-nav is-collapsed" aria-label="Spectra Navigator (collapsed)">
        <button
          type="button"
          className="spectra-nav-collapse-btn"
          title="Expand Spectra Navigator"
          aria-label="Expand Spectra Navigator"
          onClick={onToggleCollapsed}
        >
          ▸
        </button>
        <button
          type="button"
          className="spectra-nav-rail-btn"
          title="New Tab / Compound"
          aria-label="New Tab / Compound"
          onClick={onNewCompound}
        >
          <PlusIcon size={13} />
        </button>
      </aside>
    );
  }

  return (
    <aside className="spectra-nav" aria-label="Spectra Navigator">
      <div className="spectra-nav-head">
        <span className="panel-section-title" style={{ marginBottom: 0 }}>
          Spectra Navigator
        </span>
        <div className="spectra-nav-head-actions">
          {onNewFile && (
            <button
              type="button"
              className="tree-add-btn"
              title="New file: an empty study next to the open ones"
              onClick={onNewFile}
            >
              <PlusIcon size={11} /> File
            </button>
          )}
          <button
            type="button"
            className="tree-add-btn"
            title="New Tab / Compound (⌘N)"
            onClick={onNewCompound}
          >
            <PlusIcon size={11} /> Tab
          </button>
          <button
            type="button"
            className="spectra-nav-collapse-btn"
            title="Collapse Spectra Navigator"
            aria-label="Collapse Spectra Navigator"
            onClick={onToggleCollapsed}
          >
            ◂
          </button>
        </div>
      </div>

      <div className="spectra-nav-open-row">
        <button type="button" className="primary-btn" onClick={onOpenNmrFolder}>
          + Open NMR…
        </button>
        <button
          type="button"
          className="secondary-btn"
          onClick={onOpenNmrFiles}
          title="Open NMR ZIP archive or spectrum file"
        >
          ZIP / File
        </button>
      </div>

      <div className="spectra-nav-groups" role="list" aria-label="Compound spectrum groups">
        {filesBefore}
        {(folded ? [] : compounds).map((c, idx) => {
          const pages = spectraByCompound[c.id] ?? [];
          return (
            <div
              key={c.id}
              role="listitem"
              className={`spectra-nav-group ${c.active ? "is-active" : ""} ${pages.length === 0 && drop?.compoundId === c.id ? "is-drop-target" : ""}`}
              onDragOver={(e) => {
                if (!(dragged ?? spectrumDrag.current)) return;
                e.preventDefault();
                e.dataTransfer.dropEffect = "move";
                const beforeId = spectrumDropBefore(e.currentTarget, e.clientY);
                if (drop?.compoundId !== c.id || drop.beforeId !== beforeId) {
                  setDrop({ compoundId: c.id, beforeId });
                }
              }}
              onDragLeave={(e) => {
                if (!e.currentTarget.contains(e.relatedTarget as Node | null)) setDrop(null);
              }}
              onDrop={(e) => {
                const from = dragged ?? spectrumDrag.current;
                if (!from) return;
                e.preventDefault();
                const beforeId = spectrumDropBefore(e.currentTarget, e.clientY);
                endDrag();
                if (from.fileId === undefined && from.compoundId === c.id) {
                  const at = pages.findIndex((s) => s.id === from.id);
                  if (beforeId === from.id || beforeId === (pages[at + 1]?.id ?? null)) return;
                }
                onMoveSpectrum({
                  sourceFileId: from.fileId,
                  spectrumId: from.id,
                  sourceCompoundId: from.compoundId,
                  targetCompoundId: c.id,
                  beforeId,
                });
              }}
            >
              <div className="spectra-nav-group-head">
                <button
                  type="button"
                  className="spectra-nav-group-btn"
                  onClick={() => onSelectCompound(c.id)}
                  title={`Switch to ${c.label}`}
                >
                  <span className="spectra-nav-tab-num mono">{idx + 1}</span>
                  <span className="spectra-nav-tab-label">{c.label}</span>
                  <span className="spectra-nav-tab-count mono">{pages.length}</span>
                </button>
                <button
                  type="button"
                  className="compound-action"
                  title={`Save ${c.label} to separate .chemz (⌥⌘S)`}
                  aria-label={`Save tab ${c.label}`}
                  onClick={() => onSaveCompound(c.id)}
                >
                  <SaveTabIcon />
                </button>
              </div>

              {pages.length === 0 ? (
                <div className="spectra-nav-empty">No spectra loaded</div>
              ) : (
                <div className="spectra-nav-pages" role="group" aria-label={`${c.label} spectra`}>
                  {pages.map((spec) => {
                    const isActive = activeSpectrumId !== undefined && activeSpectrumId === spec.id;
                    const kindText = spec.label ?? spec.kind;
                    const folderText = spec.folderName?.trim() || "";
                    const primaryText = folderText ? `${folderText} · ${kindText}` : kindText;
                    const subtitleText = spec.spectrumTitle?.trim() || "";
                    const dimBadge =
                      spec.dimension === "2d"
                        ? "2D"
                        : spec.dimension === "lcms"
                          ? "MS"
                          : "1D";
                    const tooltip = [
                      primaryText,
                      subtitleText,
                      spec.frequencyMhz ? `${spec.frequencyMhz} MHz` : "",
                      spec.solvent || "",
                    ]
                      .filter(Boolean)
                      .join(" · ");

                    return (
                      <div key={spec.id} className="spectrum-row">
                      <button
                        type="button"
                        className={`spectra-nav-page ${isActive ? "is-active" : ""} ${dragged?.id === spec.id && dragged.compoundId === c.id ? "is-dragging" : ""} ${drop?.compoundId === c.id && drop.beforeId === spec.id ? "is-drop-before" : ""} ${drop?.compoundId === c.id && drop.beforeId === null && spec === pages[pages.length - 1] ? "is-drop-after" : ""}`}
                        data-spectrum-id={spec.id}
                        draggable
                        onDragStart={(e) => {
                          spectrumDrag.current = { compoundId: c.id, id: spec.id };
                          setDragged(spectrumDrag.current);
                          e.dataTransfer.effectAllowed = "move";
                          e.dataTransfer.setData("text/plain", spec.id);
                        }}
                        onDragEnd={endDrag}
                        aria-pressed={isActive}
                        title={tooltip}
                        onClick={() => onSelectSpectrum(c.id, spec.id)}
                      >
                        <div className="spectra-nav-page-top">
                          <span className={`nmr-dim-badge is-${dimBadge.toLowerCase()}`}>
                            {dimBadge}
                          </span>
                          <span className="spectra-nav-page-label mono">{primaryText}</span>
                        </div>
                        {subtitleText && (
                          <span className="spectra-nav-page-sub">{subtitleText}</span>
                        )}
                      </button>
                      <button
                        type="button"
                        className="spectrum-remove"
                        title="Remove spectrum (⌘Z to undo)"
                        aria-label={`Remove spectrum ${primaryText}`}
                        onClick={() => onRemoveSpectrum(c.id, spec.id)}
                      >
                        ×
                      </button>
                      </div>
                    );
                  })}
                </div>
              )}
            </div>
          );
        })}
        {filesAfter}
      </div>
    </aside>
  );
});

export default SpectraNavigator;

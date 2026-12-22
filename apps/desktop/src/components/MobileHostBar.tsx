import React, { useEffect, useRef, useState } from "react";
import { getOsiHost, osiPlatform } from "../ipc/osiBridge";
import type { AppMode } from "./TitleBar";

export type MobileShareFormat = "svg" | "pdf" | "chemz";

export interface MobileHostBarProps {
  readonly activeMode: AppMode;
  readonly dirty: boolean;
  readonly toolsOpen: boolean;
  readonly inspectorOpen: boolean;
  readonly onChangeMode: (mode: AppMode) => void;
  readonly onToggleTools: () => void;
  readonly onToggleInspector: () => void;
  readonly onSendToFigsmith: () => void;
  readonly onShareFormat: (format: MobileShareFormat) => void;
  readonly onOpenExportOptions: () => void;
  readonly onOpenStudy: () => void;
  /** Replaces leaving at once, where that would lose unsaved work. */
  readonly onReturnToHub?: () => void;
}

const MODE_OPTIONS: ReadonlyArray<{ readonly mode: AppMode; readonly label: string }> = [
  { mode: "draw", label: "Draw" },
  { mode: "spectra", label: "1D NMR" },
  { mode: "assign", label: "Assign" },
];

/**
 * Compact, safe-area-aware mobile host bar mounted ONLY when running inside
 * the unified OpenScienceInfra-iOS shell (`window.__OSI_HOST__`).
 */
export const MobileHostBar: React.FC<MobileHostBarProps> = React.memo(
  ({
    activeMode,
    dirty,
    toolsOpen,
    inspectorOpen,
    onChangeMode,
    onToggleTools,
    onToggleInspector,
    onSendToFigsmith,
    onShareFormat,
    onOpenExportOptions,
    onOpenStudy,
    onReturnToHub,
  }) => {
    const host = getOsiHost();
    const [shareMenuOpen, setShareMenuOpen] = useState(false);
    const shareWrapRef = useRef<HTMLDivElement | null>(null);

    useEffect(() => {
      if (!shareMenuOpen) return;
      const onPointerDown = (e: PointerEvent): void => {
        if (shareWrapRef.current && !shareWrapRef.current.contains(e.target as Node)) {
          setShareMenuOpen(false);
        }
      };
      const onKeyDown = (e: KeyboardEvent): void => {
        if (e.key === "Escape") setShareMenuOpen(false);
      };
      window.addEventListener("pointerdown", onPointerDown);
      window.addEventListener("keydown", onKeyDown);
      return () => {
        window.removeEventListener("pointerdown", onPointerDown);
        window.removeEventListener("keydown", onKeyDown);
      };
    }, [shareMenuOpen]);

    if (!host) return null;

    return (
      <header className="osi-mobile-host-bar" role="banner" aria-label="BondSmith mobile host bar">
        <div className="osi-host-bar-left">
          <button
            type="button"
            className="osi-host-btn osi-hub-btn osi-touch-target"
            onClick={() => {
              void osiPlatform.triggerHaptic("light");
              if (onReturnToHub) onReturnToHub();
              else host.returnToHub();
            }}
            aria-label="Return to Open Science Infra Hub"
          >
            ← Hub
          </button>

          <div className="osi-brand-pill" title="BondSmith">
            <span className="osi-brand-dot" aria-hidden="true" />
            <span className="osi-brand-name">BondSmith</span>
            {dirty && (
              <span className="osi-brand-dirty" aria-label="Unsaved changes">
                ●
              </span>
            )}
          </div>
        </div>

        <nav className="osi-mode-switch" aria-label="BondSmith workspace modes">
          {MODE_OPTIONS.map(({ mode, label }) => {
            const active = activeMode === mode;
            return (
              <button
                key={mode}
                type="button"
                className={`osi-mode-btn osi-touch-target ${active ? "is-active" : ""}`}
                aria-pressed={active}
                onClick={() => {
                  if (!active) {
                    void osiPlatform.triggerHaptic("selection");
                    onChangeMode(mode);
                  }
                }}
              >
                {label}
              </button>
            );
          })}
        </nav>

        <div className="osi-host-bar-right" ref={shareWrapRef}>
          <button
            type="button"
            className={`osi-host-btn osi-drawer-toggle osi-touch-target ${toolsOpen ? "is-active" : ""}`}
            aria-pressed={toolsOpen}
            aria-label="Toggle Tools and Study drawer"
            onClick={() => {
              void osiPlatform.triggerHaptic("selection");
              onToggleTools();
            }}
          >
            Tools
          </button>

          <button
            type="button"
            className={`osi-host-btn osi-drawer-toggle osi-touch-target ${inspectorOpen ? "is-active" : ""}`}
            aria-pressed={inspectorOpen}
            aria-label="Toggle Inspector sheet"
            onClick={() => {
              void osiPlatform.triggerHaptic("selection");
              onToggleInspector();
            }}
          >
            Inspector
          </button>

          <button
            type="button"
            className="osi-host-btn osi-figsmith-btn osi-touch-target"
            onClick={() => {
              void osiPlatform.triggerHaptic("light");
              onSendToFigsmith();
            }}
            aria-label="Send editable SVG to FigSmith"
          >
            <span className="osi-figsmith-label-full">Send to FigSmith</span>
            <span className="osi-figsmith-label-short">FigSmith</span>
          </button>

          <div className="osi-share-anchor">
            <button
              type="button"
              className={`osi-host-btn osi-share-btn osi-touch-target ${shareMenuOpen ? "is-open" : ""}`}
              aria-expanded={shareMenuOpen}
              aria-haspopup="menu"
              onClick={() => {
                void osiPlatform.triggerHaptic("light");
                setShareMenuOpen((v) => !v);
              }}
            >
              Share
            </button>

            {shareMenuOpen && (
              <div className="osi-share-popover" role="menu" aria-label="Share and export options">
                <button
                  type="button"
                  role="menuitem"
                  className="osi-share-item osi-touch-target"
                  onClick={() => {
                    setShareMenuOpen(false);
                    void osiPlatform.triggerHaptic("light");
                    onShareFormat("svg");
                  }}
                >
                  <span>Share Editable SVG</span>
                  <span className="osi-share-tag">SVG</span>
                </button>
                <button
                  type="button"
                  role="menuitem"
                  className="osi-share-item osi-touch-target"
                  onClick={() => {
                    setShareMenuOpen(false);
                    void osiPlatform.triggerHaptic("light");
                    onShareFormat("pdf");
                  }}
                >
                  <span>Share PDF 1.4</span>
                  <span className="osi-share-tag">PDF</span>
                </button>
                <button
                  type="button"
                  role="menuitem"
                  className="osi-share-item osi-touch-target"
                  onClick={() => {
                    setShareMenuOpen(false);
                    void osiPlatform.triggerHaptic("light");
                    onShareFormat("chemz");
                  }}
                >
                  <span>Save / Share Study</span>
                  <span className="osi-share-tag">.chemz</span>
                </button>
                <div className="osi-share-divider" />
                <button
                  type="button"
                  role="menuitem"
                  className="osi-share-item osi-touch-target"
                  onClick={() => {
                    setShareMenuOpen(false);
                    void osiPlatform.triggerHaptic("light");
                    onOpenStudy();
                  }}
                >
                  <span>Open Study / Structure…</span>
                  <span className="osi-share-tag">Files</span>
                </button>
                <button
                  type="button"
                  role="menuitem"
                  className="osi-share-item osi-touch-target"
                  onClick={() => {
                    setShareMenuOpen(false);
                    void osiPlatform.triggerHaptic("light");
                    onOpenExportOptions();
                  }}
                >
                  <span>More Export Formats…</span>
                  <span className="osi-share-tag">All</span>
                </button>
              </div>
            )}
          </div>
        </div>
      </header>
    );
  },
);

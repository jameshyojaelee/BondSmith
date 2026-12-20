import React from "react";
import { InspectorIcon, PrintLockIcon, SidebarIcon } from "./Icons";

export type AppMode = "draw" | "spectra" | "assign";

export interface TitleBarProps {
  readonly studyName: string;
  readonly activeMode: AppMode;
  readonly printPreviewLock: boolean;
  readonly showStudyTree: boolean;
  readonly showInspector: boolean;
  readonly onChangeMode: (mode: AppMode) => void;
  readonly onTogglePrintPreview: () => void;
  readonly onToggleStudyTree: () => void;
  readonly onToggleInspector: () => void;
  readonly onOpenCommandPalette: () => void;
}

export const TitleBar: React.FC<TitleBarProps> = ({
  studyName,
  activeMode,
  printPreviewLock,
  showStudyTree,
  showInspector,
  onChangeMode,
  onTogglePrintPreview,
  onToggleStudyTree,
  onToggleInspector,
  onOpenCommandPalette,
}) => {
  return (
    <header className="titlebar" data-tauri-drag-region>
      <div className="titlebar-left" data-tauri-drag-region>
        {/* Traffic light clearance for macOS TitleBarStyle::Overlay */}
        <div className="traffic-light-spacer" data-tauri-drag-region />
        <button
          type="button"
          className={`chrome-icon-btn ${showStudyTree ? "is-active" : ""}`}
          onClick={onToggleStudyTree}
          title="Toggle Study Tree (⇧⌘B)"
        >
          <SidebarIcon />
        </button>
        <div className="study-breadcrumb" data-tauri-drag-region>
          <span className="brand-dot" />
          <span className="study-filename">{studyName}</span>
        </div>
      </div>

      <nav className="mode-segmented" aria-label="Workspace modes">
        <button
          type="button"
          className={`mode-tab ${activeMode === "draw" ? "is-active" : ""}`}
          onClick={() => onChangeMode("draw")}
        >
          <span className="mode-shortcut">⌘1</span> Draw
        </button>
        <button
          type="button"
          className={`mode-tab ${activeMode === "spectra" ? "is-active" : ""}`}
          onClick={() => onChangeMode("spectra")}
        >
          <span className="mode-shortcut">⌘2</span> Spectra
        </button>
        <button
          type="button"
          className={`mode-tab ${activeMode === "assign" ? "is-active" : ""}`}
          onClick={() => onChangeMode("assign")}
        >
          <span className="mode-shortcut">⌘3</span> Assign
        </button>
      </nav>

      <div className="titlebar-right" data-tauri-drag-region>
        <button
          type="button"
          className="chrome-pill-btn"
          onClick={onOpenCommandPalette}
          title="Command Palette (⌘K)"
        >
          ⌘K
        </button>
        <button
          type="button"
          className={`chrome-pill-btn ${printPreviewLock ? "is-accent" : ""}`}
          onClick={onTogglePrintPreview}
          title="Publication Print Preview Lock (⇧⌘P)"
        >
          <PrintLockIcon size={13} />
          <span>Print</span>
        </button>
        <button
          type="button"
          className={`chrome-icon-btn ${showInspector ? "is-active" : ""}`}
          onClick={onToggleInspector}
          title="Toggle Inspector (⌘\)"
        >
          <InspectorIcon />
        </button>
      </div>
    </header>
  );
};

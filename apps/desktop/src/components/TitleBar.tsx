import React from "react";
import type { ResolvedTheme, ThemePreference } from "../theme";
import {
  ClearIcon,
  InspectorIcon,
  MoonIcon,
  OpenIcon,
  PlusIcon,
  PrintLockIcon,
  SaveIcon,
  SidebarIcon,
  SunIcon,
} from "./Icons";

export type AppMode = "draw" | "spectra" | "assign";

export interface TitleBarProps {
  readonly studyName: string;
  readonly compoundLabel: string;
  readonly activeMode: AppMode;
  readonly printPreviewLock: boolean;
  readonly showStudyTree: boolean;
  readonly showInspector: boolean;
  readonly theme: ResolvedTheme;
  readonly themePreference: ThemePreference;
  readonly onChangeMode: (mode: AppMode) => void;
  readonly onTogglePrintPreview: () => void;
  readonly onToggleStudyTree: () => void;
  readonly onToggleInspector: () => void;
  readonly onOpenCommandPalette: () => void;
  readonly onToggleTheme: (followSystem: boolean) => void;
  readonly onNewCompound: () => void;
  readonly onOpen: () => void;
  readonly onSave: () => void;
  readonly onClearCanvas: () => void;
  readonly aiOpen: boolean;
  readonly onToggleAi: () => void;
  /** Newer release version (e.g. `0.2.1`) when an update is available, else `null`. */
  readonly updateVersion: string | null;
  readonly onOpenUpdate: () => void;
}

export const TitleBar: React.FC<TitleBarProps> = ({
  studyName,
  compoundLabel,
  activeMode,
  printPreviewLock,
  showStudyTree,
  showInspector,
  theme,
  themePreference,
  onChangeMode,
  onTogglePrintPreview,
  onToggleStudyTree,
  onToggleInspector,
  onOpenCommandPalette,
  onToggleTheme,
  onNewCompound,
  onOpen,
  onSave,
  onClearCanvas,
  aiOpen,
  onToggleAi,
  updateVersion,
  onOpenUpdate,
}) => {
  const themeTitle =
    `Appearance: ${theme === "dark" ? "Dark" : "Light"}` +
    (themePreference === "system" ? " (following macOS)" : " (manual)") +
    ` · click for ${theme === "dark" ? "Light" : "Dark"} · ⌥-click: follow system (⇧⌘D)`;
  return (
    <header className="titlebar" data-tauri-drag-region>
      <div className="titlebar-left" data-tauri-drag-region>
        {/* Traffic light clearance for macOS TitleBarStyle::Overlay */}
        <div className="traffic-light-spacer" data-tauri-drag-region />
        <button
          type="button"
          className={`chrome-icon-btn ${showStudyTree ? "is-active" : ""}`}
          onClick={onToggleStudyTree}
          title="Toggle Compounds drawer (⇧⌘B)"
          aria-label="Toggle Compounds drawer"
        >
          <SidebarIcon />
        </button>
        <div className="study-breadcrumb" data-tauri-drag-region title={studyName}>
          <span className="brand-dot" />
          <span className="study-filename">{studyName}</span>
          <span className="study-sep">/</span>
          <span className="study-compound">{compoundLabel}</span>
        </div>
      </div>

      <nav className="mode-segmented" aria-label="Workspace modes">
        {(
          [
            ["draw", "⌘1", "Draw"],
            ["spectra", "⌘2", "Spectra"],
            ["assign", "⌘3", "Assign"],
          ] as const
        ).map(([mode, key, label]) => (
          <button
            key={mode}
            type="button"
            className={`mode-tab ${activeMode === mode ? "is-active" : ""}`}
            onClick={() => onChangeMode(mode)}
          >
            <span className="mode-shortcut">{key}</span> {label}
          </button>
        ))}
      </nav>

      <div className="titlebar-right" data-tauri-drag-region>
        <button
          type="button"
          className="chrome-pill-btn is-primary"
          onClick={onNewCompound}
          title="New Compound (⌘N)"
          aria-label="New Compound"
        >
          <PlusIcon />
          <span className="pill-label-always">New</span>
        </button>
        <button type="button" className="chrome-pill-btn" onClick={onOpen} title="Open study… (⌘O)">
          <OpenIcon />
          <span className="pill-label">Open</span>
        </button>
        <button type="button" className="chrome-pill-btn" onClick={onSave} title="Save study (⌘S) · Save As… (⇧⌘S)">
          <SaveIcon />
          <span className="pill-label">Save</span>
        </button>
        {activeMode === "draw" && (
          <button
            type="button"
            className="chrome-pill-btn"
            onClick={onClearCanvas}
            title="Clear the board: remove every atom of this compound (⌥⌘⌫ · undo with ⌘Z)"
          >
            <ClearIcon />
            <span className="pill-label">Clear</span>
          </button>
        )}
        <span className="titlebar-divider" />
        {updateVersion && (
          <button
            type="button"
            className="chrome-pill-btn update-pill"
            onClick={onOpenUpdate}
            title={`BondSmith v${updateVersion} is available · click for details`}
          >
            Update v{updateVersion}
          </button>
        )}
        <button
          type="button"
          className={`chrome-pill-btn ai-toggle-btn ${aiOpen ? "is-accent" : ""}`}
          onClick={onToggleAi}
          title="AI Assistant & MCP Hub (⇧⌘I)"
          aria-pressed={aiOpen}
        >
          AI &amp; MCP
        </button>
        <button type="button" className="chrome-pill-btn" onClick={onOpenCommandPalette} title="Command Palette (⌘K)">
          ⌘K
        </button>
        <button
          type="button"
          className={`chrome-pill-btn ${printPreviewLock ? "is-accent" : ""}`}
          onClick={onTogglePrintPreview}
          title="Publication Print Preview Lock: white paper, black ink, journal columns (⇧⌘P)"
        >
          <PrintLockIcon size={13} />
          <span className="pill-label">Print</span>
        </button>
        <button
          type="button"
          className="chrome-icon-btn theme-toggle"
          onClick={(e) => onToggleTheme(e.altKey)}
          title={themeTitle}
          aria-label={themeTitle}
        >
          {theme === "dark" ? <MoonIcon /> : <SunIcon />}
        </button>
        <button
          type="button"
          className={`chrome-icon-btn ${showInspector ? "is-active" : ""}`}
          onClick={onToggleInspector}
          title="Toggle Inspector (⌘\)"
          aria-label="Toggle Inspector"
        >
          <InspectorIcon />
        </button>
      </div>
    </header>
  );
};

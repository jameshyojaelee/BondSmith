import React, { useEffect, useRef, useState } from "react";
import { CANONICAL_STYLES, getStyleSpec, type StyleSheetId } from "../data/styles";
import type { CopyProfileId } from "../ipc/client";
import type { ResolvedTheme, ThemePreference } from "../theme";
import {
  ExportIcon,
  InspectorIcon,
  MoonIcon,
  PrintLockIcon,
  SidebarIcon,
  SunIcon,
} from "./Icons";

export type AppMode = "draw" | "spectra" | "assign";

export interface TitleBarProps {
  readonly studyName: string;
  readonly compoundLabel: string;
  readonly dirty: boolean;
  readonly activeMode: AppMode;
  readonly activeStyleId: StyleSheetId;
  readonly printPreviewLock: boolean;
  readonly showStudyTree: boolean;
  readonly showInspector: boolean;
  readonly theme: ResolvedTheme;
  readonly themePreference: ThemePreference;
  readonly onChangeMode: (mode: AppMode) => void;
  readonly onChangeStyle: (styleId: StyleSheetId) => void;
  readonly onTogglePrintPreview: () => void;
  readonly onToggleStudyTree: () => void;
  readonly onToggleInspector: () => void;
  readonly onOpenCommandPalette: () => void;
  readonly onOpenExportOptions: () => void;
  readonly onCopyProfile: (profile: CopyProfileId) => void;
  readonly onOpenInFigsmith: () => void;
  readonly onOpenGuideBook: () => void;
  readonly onToggleTheme: (followSystem: boolean) => void;
  readonly aiOpen: boolean;
  readonly onToggleAi: () => void;
  readonly updateVersion: string | null;
  readonly onOpenUpdate: () => void;
}

const SHORT_STYLE_CHIP: Record<StyleSheetId, string> = {
  acs_journal_14_4pt: "ACS",
  rsc_journal_12_2pt: "RSC",
  wiley_angewandte: "Wiley",
  nature_research: "Nature",
  slide_16_9_hd: "Slide 16:9",
};

export const TitleBar: React.FC<TitleBarProps> = React.memo(({
  studyName,
  compoundLabel,
  dirty,
  activeMode,
  activeStyleId,
  printPreviewLock,
  showStudyTree,
  showInspector,
  theme,
  themePreference,
  onChangeMode,
  onChangeStyle,
  onTogglePrintPreview,
  onToggleStudyTree,
  onToggleInspector,
  onOpenCommandPalette,
  onOpenExportOptions,
  onCopyProfile,
  onOpenInFigsmith,
  onOpenGuideBook,
  onToggleTheme,
  aiOpen,
  onToggleAi,
  updateVersion,
  onOpenUpdate,
}) => {
  const [openMenu, setOpenMenu] = useState<"none" | "style" | "export">("none");
  const menuHostRef = useRef<HTMLDivElement | null>(null);

  useEffect(() => {
    if (openMenu === "none") return;
    const onPointerDown = (e: PointerEvent): void => {
      if (menuHostRef.current && !menuHostRef.current.contains(e.target as Node)) {
        setOpenMenu("none");
      }
    };
    const onKeyDown = (e: KeyboardEvent): void => {
      if (e.key === "Escape") setOpenMenu("none");
    };
    window.addEventListener("pointerdown", onPointerDown);
    window.addEventListener("keydown", onKeyDown);
    return () => {
      window.removeEventListener("pointerdown", onPointerDown);
      window.removeEventListener("keydown", onKeyDown);
    };
  }, [openMenu]);

  const themeTitle =
    `Appearance: ${theme === "dark" ? "Dark" : "Light"}` +
    (themePreference === "system" ? " (following macOS)" : " (manual)") +
    ` · click for ${theme === "dark" ? "Light" : "Dark"} · ⌥-click: follow system (⇧⌘D)`;

  const activeStyleSpec = getStyleSpec(activeStyleId);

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
        <div className="study-breadcrumb" data-tauri-drag-region title={dirty ? `${studyName} (unsaved changes)` : studyName}>
          {dirty && <span className="dirty-indicator" aria-label="Unsaved changes">●</span>}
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

      <div className="titlebar-right" ref={menuHostRef} data-tauri-drag-region>
        {/* Journal Style selector chip + Print Preview Lock inside popover */}
        <div className="titlebar-popover-anchor">
          <button
            type="button"
            className={`chrome-pill-btn style-chip-btn ${printPreviewLock ? "is-accent" : ""} ${openMenu === "style" ? "is-open" : ""}`}
            onClick={() => setOpenMenu((m) => (m === "style" ? "none" : "style"))}
            title={`Journal Style: ${activeStyleSpec.name} · Print Preview Lock (⇧⌘P)`}
            aria-label={`Journal Style: ${SHORT_STYLE_CHIP[activeStyleId]}`}
            aria-expanded={openMenu === "style"}
          >
            <span>Style: {SHORT_STYLE_CHIP[activeStyleId]}</span>
            {printPreviewLock && <PrintLockIcon size={12} />}
            <span className="caret" aria-hidden="true">▾</span>
          </button>
          {openMenu === "style" && (
            <div className="titlebar-popover style-popover" role="menu" aria-label="Journal style and print preview">
              <div className="popover-section-title">Journal Style</div>
              <div className="style-list">
                {CANONICAL_STYLES.map((style) => {
                  const active = style.id === activeStyleId;
                  return (
                    <button
                      key={style.id}
                      type="button"
                      role="menuitemradio"
                      aria-checked={active}
                      className={`style-option ${active ? "is-active" : ""}`}
                      onClick={() => {
                        onChangeStyle(style.id);
                        setOpenMenu("none");
                      }}
                    >
                      <span className="style-option-name">{style.name}</span>
                      <span className="style-option-meta">
                        L={style.fixedBondLengthPt}pt · w={style.plainLineWidthPt}pt · {style.atomFontFamily} {style.atomFontSizePt}pt
                      </span>
                    </button>
                  );
                })}
              </div>
              <div className="popover-divider" />
              <button
                type="button"
                role="menuitemcheckbox"
                aria-checked={printPreviewLock}
                className={`popover-action-row ${printPreviewLock ? "is-active" : ""}`}
                onClick={() => {
                  onTogglePrintPreview();
                  setOpenMenu("none");
                }}
              >
                <span className="popover-row-left">
                  <PrintLockIcon size={13} />
                  <span>Print Preview Lock</span>
                </span>
                <kbd>⇧⌘P</kbd>
              </button>
            </div>
          )}
        </div>

        {/* Export / Share popover */}
        <div className="titlebar-popover-anchor">
          <button
            type="button"
            className={`chrome-pill-btn export-chip-btn ${openMenu === "export" ? "is-open" : ""}`}
            onClick={() => setOpenMenu((m) => (m === "export" ? "none" : "export"))}
            title="Export & Share (⇧⌘E)"
            aria-label="Export and Share"
            aria-expanded={openMenu === "export"}
          >
            <ExportIcon size={13} />
            <span className="pill-label">Export</span>
            <span className="caret" aria-hidden="true">▾</span>
          </button>
          {openMenu === "export" && (
            <div className="titlebar-popover export-popover" role="menu" aria-label="Export and share options">
              <button
                type="button"
                role="menuitem"
                className="popover-action-row"
                onClick={() => {
                  onOpenExportOptions();
                  setOpenMenu("none");
                }}
              >
                <span>Export Options (SVG / PDF / PNG)…</span>
                <kbd>⇧⌘E</kbd>
              </button>
              <div className="popover-divider" />
              <button
                type="button"
                role="menuitem"
                className="popover-action-row"
                onClick={() => {
                  onCopyProfile("universal_mac_pdf14");
                  setOpenMenu("none");
                }}
              >
                <span>Copy Universal (PDF 1.4)</span>
                <kbd>⌘C</kbd>
              </button>
              <button
                type="button"
                role="menuitem"
                className="popover-action-row"
                onClick={() => {
                  onCopyProfile("ms_office_svg_first");
                  setOpenMenu("none");
                }}
              >
                <span>Copy MS Office (SVG-first)</span>
                <kbd>⇧⌥⌘C</kbd>
              </button>
              <div className="popover-divider" />
              <button
                type="button"
                role="menuitem"
                className="popover-action-row"
                onClick={() => {
                  onOpenInFigsmith();
                  setOpenMenu("none");
                }}
              >
                <span>Open in FigSmith…</span>
              </button>
            </div>
          )}
        </div>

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
          className="chrome-icon-btn guide-book-btn"
          onClick={onOpenGuideBook}
          title="BondSmith Guide Book (?)"
          aria-label="Open BondSmith Guide Book"
        >
          ?
        </button>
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
});

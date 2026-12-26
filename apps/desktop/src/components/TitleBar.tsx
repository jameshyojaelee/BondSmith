import React, { useEffect, useLayoutEffect, useRef, useState } from "react";
import { CANONICAL_STYLES, getStyleSpec, type StyleSheetId } from "../data/styles";
import type { CopyProfileId, RuntimeCapabilities } from "../ipc/client";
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
  /** Kept optional for backwards-compatibility; AI & MCP is strictly opt-in via ⇧⌘I / Command Palette. */
  readonly aiOpen?: boolean;
  readonly onToggleAi?: () => void;
  readonly capabilities?: RuntimeCapabilities;
  readonly updateVersion: string | null;
  readonly onOpenUpdate: () => void;
  readonly onOpenQuickInsert?: () => void;
  readonly onOpenExamples?: () => void;
  readonly onOpenConformer3D?: () => void;
  readonly onOpenLookup?: () => void;
  readonly lookupOpen?: boolean;
  readonly canvasEmpty?: boolean;
}

const SHORT_STYLE_CHIP: Record<StyleSheetId, string> = {
  acs_journal_14_4pt: "ACS",
  rsc_journal_12_2pt: "RSC",
  wiley_angewandte: "Wiley",
  nature_research: "Nature",
  slide_16_9_hd: "Slide 16:9",
};

const TITLEBAR_RESPONSIVE_STYLE_ID = "bondsmith-titlebar-responsive-styles";

const TITLEBAR_RESPONSIVE_CSS = `
.titlebar-quick-btn {
  flex-shrink: 0;
}

.titlebar-quick-icon {
  display: none;
  flex-shrink: 0;
}

.titlebar-quick-label-short {
  display: none;
}

@media (max-width: 1240px) {
  .titlebar-quick-btn {
    padding: 0 6px;
    font-size: 10.5px;
  }
  .titlebar-quick-label-full {
    display: none;
  }
  .titlebar-quick-label-short {
    display: inline;
  }
  .titlebar-style-prefix {
    display: none;
  }
}

@media (max-width: 1160px) {
  .titlebar-quick-btn.is-iconify {
    width: 26px;
    min-width: 26px;
    padding: 0;
    justify-content: center;
  }
  .titlebar-quick-btn.is-iconify .titlebar-quick-label,
  .titlebar-quick-btn.is-iconify .titlebar-quick-label-full,
  .titlebar-quick-btn.is-iconify .titlebar-quick-label-short {
    display: none;
  }
  .titlebar-quick-btn.is-iconify .titlebar-quick-icon {
    display: inline-flex;
  }
  .titlebar-quick-btn.is-compact-3d {
    padding: 0 5px;
    min-width: 26px;
  }
}
`;

function ensureTitleBarResponsiveStyles(): void {
  if (typeof document === "undefined") return;
  if (document.getElementById(TITLEBAR_RESPONSIVE_STYLE_ID)) return;
  const style = document.createElement("style");
  style.id = TITLEBAR_RESPONSIVE_STYLE_ID;
  style.textContent = TITLEBAR_RESPONSIVE_CSS;
  document.head.appendChild(style);
}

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
  capabilities,
  updateVersion,
  onOpenUpdate,
  onOpenQuickInsert,
  onOpenExamples,
  onOpenConformer3D,
  onOpenLookup,
  lookupOpen = false,
  canvasEmpty = false,
}) => {
  const [openMenu, setOpenMenu] = useState<"none" | "style" | "export">("none");
  const menuHostRef = useRef<HTMLDivElement | null>(null);

  useLayoutEffect(() => {
    ensureTitleBarResponsiveStyles();
  }, []);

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
        {onOpenQuickInsert && (
          <button
            type="button"
            className="chrome-pill-btn titlebar-quick-btn is-iconify"
            onClick={onOpenQuickInsert}
            title="Quick Insert by Name, SMILES, or CAS (⇧⌘N)"
            aria-label="Quick Insert"
          >
            <svg
              className="titlebar-quick-icon"
              width="13"
              height="13"
              viewBox="0 0 16 16"
              fill="none"
              stroke="currentColor"
              strokeWidth="1.7"
              strokeLinecap="round"
              strokeLinejoin="round"
              aria-hidden="true"
            >
              <line x1="8" y1="3" x2="8" y2="13" />
              <line x1="3" y1="8" x2="13" y2="8" />
            </svg>
            <span className="titlebar-quick-label">Insert</span>
          </button>
        )}
        {onOpenExamples && (
          <button
            type="button"
            className="chrome-pill-btn titlebar-quick-btn is-iconify"
            onClick={onOpenExamples}
            title="Browse Curated Chemistry Examples"
            aria-label="Examples"
          >
            <svg
              className="titlebar-quick-icon"
              width="13"
              height="13"
              viewBox="0 0 16 16"
              fill="none"
              stroke="currentColor"
              strokeWidth="1.5"
              strokeLinecap="round"
              strokeLinejoin="round"
              aria-hidden="true"
            >
              <rect x="2.2" y="2.2" width="4.6" height="4.6" rx="1" />
              <rect x="9.2" y="2.2" width="4.6" height="4.6" rx="1" />
              <rect x="2.2" y="9.2" width="4.6" height="4.6" rx="1" />
              <rect x="9.2" y="9.2" width="4.6" height="4.6" rx="1" />
            </svg>
            <span className="titlebar-quick-label-full">Examples</span>
            <span className="titlebar-quick-label-short">Lab</span>
          </button>
        )}
        {onOpenConformer3D && (activeMode === "draw" || activeMode === "assign") && (
          <button
            type="button"
            className="chrome-pill-btn titlebar-quick-btn is-compact-3d"
            onClick={onOpenConformer3D}
            title="Open 3D Conformer Viewer"
            aria-label="3D Conformer Viewer"
          >
            3D
          </button>
        )}
        {onOpenLookup && (
          <button
            type="button"
            className={`chrome-pill-btn titlebar-quick-btn is-iconify ${lookupOpen ? "is-accent" : ""}`}
            onClick={onOpenLookup}
            title="Open Precedent, Patent Novelty & Reference NMR Lookup (⌘⇧F)"
            aria-label="Open Lookup"
          >
            <svg
              className="titlebar-quick-icon"
              width="13"
              height="13"
              viewBox="0 0 16 16"
              fill="none"
              stroke="currentColor"
              strokeWidth="1.6"
              strokeLinecap="round"
              strokeLinejoin="round"
              aria-hidden="true"
            >
              <circle cx="7" cy="7" r="4.5" />
              <line x1="10.4" y1="10.4" x2="14" y2="14" />
            </svg>
            <span className="titlebar-quick-label">Lookup</span>
          </button>
        )}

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
            <span>
              <span className="titlebar-style-prefix">Style: </span>
              {SHORT_STYLE_CHIP[activeStyleId]}
            </span>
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
                disabled={canvasEmpty}
                title={canvasEmpty ? "Draw or insert a molecule first" : undefined}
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
                disabled={canvasEmpty}
                title={canvasEmpty ? "Draw or insert a molecule first" : undefined}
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
                disabled={canvasEmpty}
                title={canvasEmpty ? "Draw or insert a molecule first" : undefined}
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
                disabled={canvasEmpty}
                title={canvasEmpty ? "Draw or insert a molecule first" : undefined}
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
          className="chrome-pill-btn"
          onClick={onOpenCommandPalette}
          title={
            capabilities?.ai
              ? "Command Palette (⌘K · AI Assistant opt-in via ⇧⌘I)"
              : "Command Palette (⌘K)"
          }
        >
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

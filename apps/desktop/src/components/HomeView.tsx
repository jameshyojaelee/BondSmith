import React, { useEffect, useState } from "react";
import { lookupGetStatus, type LookupStatusDto, type RuntimeCapabilities } from "../ipc/client";
import { LAB_EXAMPLES, type LabExampleId } from "../data/labExamples";

export const HOME_STARTUP_STORAGE_KEY = "bondsmith:show-home-on-startup:v1";

export function readShowHomeOnStartup(): boolean {
  if (typeof window === "undefined") return true;
  try {
    const raw = window.localStorage.getItem(HOME_STARTUP_STORAGE_KEY);
    if (raw === "false" || raw === "0") return false;
    return true;
  } catch {
    return true;
  }
}

export function writeShowHomeOnStartup(show: boolean): void {
  if (typeof window === "undefined") return;
  try {
    window.localStorage.setItem(HOME_STARTUP_STORAGE_KEY, show ? "true" : "false");
  } catch {
    // Ignore storage quota / private browsing restrictions.
  }
}

export interface HomeViewProps {
  readonly appVersion: string;
  readonly studyName: string;
  readonly compoundLabel: string;
  readonly dirty: boolean;
  readonly canvasEmpty: boolean;
  readonly rdkitAvailable: boolean;
  readonly capabilities: RuntimeCapabilities;
  readonly showHomeOnStartup: boolean;
  readonly blockingModalOpen?: boolean;
  readonly exampleLoadingId?: LabExampleId | null;
  readonly onToggleShowHomeOnStartup: (next: boolean) => void;
  readonly onResumeWorkspace: () => void;
  readonly onStartDrawNew: () => void;
  readonly onOpenStudyOrStructure: () => void;
  readonly onOpenQuickInsert: () => void;
  readonly onStartSpectraMode: () => void;
  readonly onStartSpectraOnly?: () => void;
  readonly onOpenSpectrumDialog: () => void;
  readonly onOpenBatchNmr: () => void;
  readonly onOpenKineticsSeries?: () => void;
  readonly onOpenMzml: () => void;
  readonly onOpenLookupReactions: () => void;
  readonly onOpenLookupCompound: () => void;
  readonly onStartAssignMode: () => void;
  readonly onOpenCaseReferee: () => void;
  readonly onOpenSupportingInfo: () => void;
  readonly onOpenAiCopilot: () => void;
  readonly onOpenGuideBook: () => void;
  readonly onOpenExamplesModal: () => void;
  readonly onOpenExample: (exampleId: LabExampleId) => void;
  readonly onLoadSampleStudy?: () => void;
}

type HomeSection = "hub" | "examples";

export const HomeView: React.FC<HomeViewProps> = ({
  appVersion,
  studyName,
  compoundLabel,
  dirty,
  canvasEmpty,
  rdkitAvailable,
  capabilities,
  showHomeOnStartup,
  blockingModalOpen = false,
  exampleLoadingId = null,
  onToggleShowHomeOnStartup,
  onResumeWorkspace,
  onStartDrawNew,
  onOpenStudyOrStructure,
  onOpenQuickInsert,
  onStartSpectraMode,
  onStartSpectraOnly,
  onOpenSpectrumDialog,
  onOpenBatchNmr,
  onOpenKineticsSeries,
  onOpenMzml,
  onOpenLookupReactions,
  onOpenLookupCompound,
  onStartAssignMode,
  onOpenCaseReferee,
  onOpenSupportingInfo,
  onOpenAiCopilot,
  onOpenGuideBook,
  onOpenExamplesModal,
  onOpenExample,
  onLoadSampleStudy,
}) => {
  const [section, setSection] = useState<HomeSection>("hub");
  const [lookupStatus, setLookupStatus] = useState<LookupStatusDto | null>(null);

  useEffect(() => {
    let active = true;
    if (capabilities.open_lookup === false) return;
    void lookupGetStatus()
      .then((st) => {
        if (active) setLookupStatus(st);
      })
      .catch(() => undefined);
    return () => {
      active = false;
    };
  }, [capabilities.open_lookup]);

  useEffect(() => {
    if (blockingModalOpen) return;
    const onKeyDown = (e: KeyboardEvent): void => {
      if (e.key === "Escape" && !e.defaultPrevented) {
        e.preventDefault();
        onResumeWorkspace();
      }
    };
    window.addEventListener("keydown", onKeyDown);
    return () => window.removeEventListener("keydown", onKeyDown);
  }, [blockingModalOpen, onResumeWorkspace]);

  const totalLookupRows =
    (lookupStatus?.reaction_count ?? 0) +
    (lookupStatus?.compound_count ?? 0) +
    (lookupStatus?.nmr_ref_count ?? 0);
  const lookupBadgeText =
    capabilities.open_lookup === false
      ? "Browser WASM"
      : totalLookupRows > 10_000
        ? `Open Lookup · ${totalLookupRows.toLocaleString()} offline records`
        : lookupStatus
          ? `Open Lookup · ${totalLookupRows.toLocaleString()} seed records`
          : "Open Lookup · Offline-First";

  return (
    <div className="bs-home-root" role="region" aria-label="BondSmith Home and Task Launcher">
      <aside className="bs-home-nav" aria-label="Home navigation">
        <div className="bs-home-brand">
          <svg
            className="bs-home-logo"
            width="24"
            height="24"
            viewBox="0 0 28 28"
            fill="none"
            aria-hidden="true"
          >
            <polygon
              points="14,3 23.5,8.5 23.5,19.5 14,25 4.5,19.5 4.5,8.5"
              stroke="currentColor"
              strokeWidth="2"
              fill="rgba(200, 30, 50, 0.12)"
            />
            <polygon
              points="14,7.5 19.6,10.7 19.6,17.3 14,20.5 8.4,17.3 8.4,10.7"
              stroke="currentColor"
              strokeWidth="1.4"
              strokeDasharray="2 1.8"
            />
            <circle cx="14" cy="14" r="2.2" fill="currentColor" />
          </svg>
          <div>
            <strong>BondSmith</strong>
            <span className="bs-home-ver">v{appVersion}</span>
          </div>
        </div>

        <nav className="bs-home-nav-list">
          <button
            type="button"
            className={`bs-home-nav-btn ${section === "hub" ? "is-active" : ""}`}
            onClick={() => setSection("hub")}
          >
            <svg width="15" height="15" viewBox="0 0 16 16" fill="none" stroke="currentColor" strokeWidth="1.6" aria-hidden="true">
              <path d="M2.5 7.5 8 2.8l5.5 4.7v6h-3.8V9.8H6.3v3.7H2.5v-6Z" strokeLinejoin="round" />
            </svg>
            <span>Task Hub</span>
          </button>

          <button
            type="button"
            className={`bs-home-nav-btn ${section === "examples" ? "is-active" : ""}`}
            onClick={() => setSection("examples")}
          >
            <svg width="15" height="15" viewBox="0 0 16 16" fill="none" stroke="currentColor" strokeWidth="1.6" aria-hidden="true">
              <rect x="2.2" y="2.5" width="4.8" height="4.8" rx="1" />
              <rect x="9" y="2.5" width="4.8" height="4.8" rx="1" />
              <rect x="2.2" y="9" width="4.8" height="4.8" rx="1" />
              <rect x="9" y="9" width="4.8" height="4.8" rx="1" />
            </svg>
            <span>Lab Examples</span>
          </button>

          <button
            type="button"
            className="bs-home-nav-btn"
            onClick={onResumeWorkspace}
          >
            <svg width="15" height="15" viewBox="0 0 16 16" fill="none" stroke="currentColor" strokeWidth="1.6" aria-hidden="true">
              <polygon points="5,3.2 13,8 5,12.8" strokeLinejoin="round" />
            </svg>
            <span className="bs-home-nav-truncate">
              {canvasEmpty ? "Blank Canvas" : `Resume · ${compoundLabel || studyName}`}
            </span>
            {dirty && <span className="bs-home-dirty-dot" title="Unsaved changes" />}
          </button>

          <div className="bs-home-nav-divider" />

          {capabilities.open_lookup !== false && (
            <button
              type="button"
              className="bs-home-nav-btn"
              onClick={onOpenLookupReactions}
            >
              <svg width="15" height="15" viewBox="0 0 16 16" fill="none" stroke="currentColor" strokeWidth="1.6" aria-hidden="true">
                <circle cx="7.2" cy="7.2" r="4.4" />
                <line x1="10.5" y1="10.5" x2="14" y2="14" strokeLinecap="round" />
              </svg>
              <span>Open Lookup</span>
              <kbd>⌘4</kbd>
            </button>
          )}

          {capabilities.ai && (
            <button
              type="button"
              className="bs-home-nav-btn"
              onClick={onOpenAiCopilot}
            >
              <svg width="15" height="15" viewBox="0 0 16 16" fill="none" stroke="currentColor" strokeWidth="1.6" aria-hidden="true">
                <path d="M8 2.2 9.4 6l3.8 1.4-3.8 1.4L8 12.6 6.6 8.8 2.8 7.4 6.6 6 8 2.2Z" strokeLinejoin="round" />
              </svg>
              <span>AI Copilot</span>
              <kbd>⌘5</kbd>
            </button>
          )}

          <button
            type="button"
            className="bs-home-nav-btn"
            onClick={onOpenGuideBook}
          >
            <svg width="15" height="15" viewBox="0 0 16 16" fill="none" stroke="currentColor" strokeWidth="1.6" aria-hidden="true">
              <path d="M3 2.8h4.2c1 0 1.8.6 1.8 1.6v9.1c0-.8-.7-1.4-1.6-1.4H3V2.8Z" />
              <path d="M13 2.8H8.8c-1 0-1.8.6-1.8 1.6v9.1c0-.8.7-1.4 1.6-1.4H13V2.8Z" />
            </svg>
            <span>Guide Book</span>
          </button>
        </nav>

        <div className="bs-home-nav-foot">
          <label className="bs-home-startup-toggle">
            <input
              type="checkbox"
              checked={showHomeOnStartup}
              onChange={(e) => onToggleShowHomeOnStartup(e.target.checked)}
            />
            <span>Show Home on startup</span>
          </label>
          <div className="bs-home-shortcut-hint">
            <span>Jump back anytime</span>
            <kbd>⇧⌘H</kbd>
          </div>
        </div>
      </aside>

      <div className="bs-home-main">
        <div className="bs-home-well">
          {/* Precision scientific studio hero band with corner crop marks */}
          <section className="bs-home-hero" aria-label="BondSmith overview and quick start">
            <span className="bs-crop bs-crop-tl" aria-hidden="true" />
            <span className="bs-crop bs-crop-tr" aria-hidden="true" />
            <span className="bs-crop bs-crop-bl" aria-hidden="true" />
            <span className="bs-crop bs-crop-br" aria-hidden="true" />

            <div className="bs-home-hero-copy">
              <div className="bs-home-pills">
                <span className="bs-home-pill is-accent">MIT Open Source · 100% Offline</span>
                <span className="bs-home-pill">
                  {rdkitAvailable ? "RDKit + InChI 1.07 Ready" : "Pure-Rust Engine"}
                </span>
                <span className="bs-home-pill">{lookupBadgeText}</span>
              </div>
              <h1>What are you working on today?</h1>
              <p>
                Choose a studio module below to start drawing, processing raw NMR &amp; LC-MS data,
                searching offline reaction precedents &amp; patents, or assembling Supporting Information.
              </p>
              <div className="bs-home-hero-actions">
                <button
                  type="button"
                  className="chrome-pill-btn is-primary bs-home-cta"
                  onClick={onStartDrawNew}
                >
                  New Structure Canvas
                </button>
                <button
                  type="button"
                  className="chrome-pill-btn bs-home-cta"
                  onClick={onOpenStudyOrStructure}
                >
                  Open File / Study…
                </button>
                <button
                  type="button"
                  className="chrome-pill-btn bs-home-cta"
                  onClick={onOpenSpectrumDialog}
                >
                  Import NMR / MS…
                </button>
                {onLoadSampleStudy && (
                  <button
                    type="button"
                    className="chrome-pill-btn bs-home-cta"
                    onClick={onLoadSampleStudy}
                  >
                    Load Sample Study (Aspirin)
                  </button>
                )}
              </div>
              <div className="bs-home-drop-hint">
                Tip: Drop any <code>.chemz</code>, <code>.cdx</code>, <code>.mol</code>, <code>.sdf</code>,{" "}
                <code>.jdx</code>, <code>.mzML</code>, or Bruker folder anywhere on this window to open directly.
              </div>
            </div>

            <div className="bs-home-hero-art" aria-hidden="true">
              <svg viewBox="0 0 210 150" fill="none">
                <g stroke="currentColor" strokeWidth="1.5" opacity="0.22">
                  <polygon points="56,36 78,49 78,75 56,88 34,75 34,49" />
                  <line x1="40" y1="53" x2="40" y2="71" />
                  <line x1="56" y1="42" x2="72" y2="51" />
                  <line x1="56" y1="82" x2="72" y2="73" />
                  <line x1="78" y1="62" x2="104" y2="62" />
                  <polygon points="126,36 148,49 148,75 126,88 104,75 104,49" />
                  <line x1="148" y1="49" x2="170" y2="36" />
                </g>
                <path
                  d="M14 128 H48 L52 124 L56 128 H76 L80 96 L83 128 L87 104 L91 128 H118 L122 86 L126 128 H144 L148 111 L152 128 H196"
                  stroke="var(--accent, #c81e32)"
                  strokeWidth="1.9"
                  strokeLinecap="round"
                  strokeLinejoin="round"
                  opacity="0.72"
                />
                <circle cx="170" cy="36" r="4" fill="var(--accent, #c81e32)" opacity="0.75" />
              </svg>
            </div>
          </section>

          {section === "hub" && (
            <>
              <div className="bs-home-section-head">
                <h2>Choose a Workspace</h2>
                <span>Instrument-style task launcher — click any card to jump straight in</span>
              </div>

              <section className="bs-home-task-grid" aria-label="Primary BondSmith tasks">
                {/* 1. Draw & Reaction Schemes */}
                <article className="bs-home-card" onClick={onStartDrawNew}>
                  <div className="bs-home-card-top">
                    <span className="bs-home-card-icon is-draw" aria-hidden="true">
                      <svg width="20" height="20" viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="1.8">
                        <polygon points="12,3 20,7.5 20,16.5 12,21 4,16.5 4,7.5" strokeLinejoin="round" />
                        <line x1="12" y1="7" x2="16.5" y2="9.6" />
                        <line x1="7.5" y1="9.6" x2="7.5" y2="14.4" />
                        <line x1="12" y1="17" x2="16.5" y2="14.4" />
                      </svg>
                    </span>
                    <kbd>⌘1</kbd>
                  </div>
                  <h3>Draw &amp; Reaction Schemes</h3>
                  <p>
                    Hover-key organic CAD, 64 templates, ACS/RSC/Nature styles, stoichiometry tables,
                    organometallics, and lossless <code>.cdx</code> / <code>.mol</code> / <code>.sdf</code>.
                  </p>
                  <div className="bs-home-card-actions" onClick={(e) => e.stopPropagation()}>
                    <button type="button" className="bs-home-chip is-primary" onClick={onStartDrawNew}>
                      Open Canvas
                    </button>
                    <button type="button" className="bs-home-chip" onClick={onOpenQuickInsert}>
                      Name / SMILES Insert
                    </button>
                    <button type="button" className="bs-home-chip" onClick={onOpenStudyOrStructure}>
                      Open .cdx/.mol
                    </button>
                  </div>
                </article>

                {/* 2. NMR & LC-MS Spectroscopy */}
                <article className="bs-home-card" onClick={onStartSpectraMode}>
                  <div className="bs-home-card-top">
                    <span className="bs-home-card-icon is-spectra" aria-hidden="true">
                      <svg width="20" height="20" viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="1.8" strokeLinecap="round" strokeLinejoin="round">
                        <path d="M2 18h4l2-9 2 9 2-13 2 13 2-6 2 6h4" />
                      </svg>
                    </span>
                    <kbd>⌘2</kbd>
                  </div>
                  <h3>NMR &amp; LC-MS Spectroscopy</h3>
                  <p>
                    120 fps 1D &amp; 2D NUS <code>IST-S</code> NMR (Bruker, Varian, JEOL, <code>.jdx</code>),
                    qNMR, Fulmer impurities, plus streaming <code>.mzML</code> Chiral <code>%ee</code> &amp; 3D PDA.
                  </p>
                  <div className="bs-home-card-actions" onClick={(e) => e.stopPropagation()}>
                    <button type="button" className="bs-home-chip is-primary" onClick={onOpenSpectrumDialog}>
                      Open Spectrum
                    </button>
                    {onStartSpectraOnly && (
                      <button
                        type="button"
                        className="bs-home-chip"
                        onClick={onStartSpectraOnly}
                        title="Full-width 1D/2D NMR workspace with no structure panel required"
                      >
                        Spectra-Only
                      </button>
                    )}
                    {onOpenKineticsSeries && (
                      <button
                        type="button"
                        className="bs-home-chip"
                        onClick={onOpenKineticsSeries}
                        title="Stack 1D timepoint series and fit reaction kinetics"
                      >
                        Series &amp; Kinetics…
                      </button>
                    )}
                    <button type="button" className="bs-home-chip" onClick={onOpenBatchNmr}>
                      Batch Folder
                    </button>
                    {capabilities.mzml && (
                      <button type="button" className="bs-home-chip" onClick={onOpenMzml}>
                        Open .mzML
                      </button>
                    )}
                  </div>
                </article>

                {/* 3. Open Lookup (Precedents, Patents & Ref NMR) */}
                <article
                  className="bs-home-card"
                  aria-disabled={capabilities.open_lookup === false}
                  style={capabilities.open_lookup === false ? { cursor: "default", opacity: 0.6 } : undefined}
                  title={capabilities.open_lookup === false ? "Only in the desktop app" : undefined}
                  onClick={capabilities.open_lookup === false ? undefined : onOpenLookupReactions}
                >
                  <div className="bs-home-card-top">
                    <span className="bs-home-card-icon is-lookup" aria-hidden="true">
                      <svg width="20" height="20" viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="1.8" strokeLinecap="round" strokeLinejoin="round">
                        <circle cx="10.5" cy="10.5" r="6.5" />
                        <line x1="15.5" y1="15.5" x2="21" y2="21" />
                        <path d="M8.5 10.5h4M10.5 8.5v4" />
                      </svg>
                    </span>
                    <kbd>⌘4</kbd>
                  </div>
                  <h3>Open Lookup (Precedents &amp; Patents)</h3>
                  <p>
                    Search proven flask &amp; HTE reaction conditions, DOCDB patent novelty, BMRB reference
                    <code>¹H</code>/<code>¹³C</code> NMR overlays, and verified SI→ORD export with a Privacy Shield.
                  </p>
                  <div className="bs-home-card-actions" onClick={(e) => e.stopPropagation()}>
                    <button
                      type="button"
                      className="bs-home-chip is-primary"
                      disabled={capabilities.open_lookup === false}
                      onClick={onOpenLookupReactions}
                    >
                      Find Conditions
                    </button>
                    <button
                      type="button"
                      className="bs-home-chip"
                      disabled={capabilities.open_lookup === false}
                      onClick={onOpenLookupCompound}
                    >
                      Novelty &amp; Ref NMR
                    </button>
                  </div>
                </article>

                {/* 4. Assign & Structure Elucidation (CASE) */}
                <article className="bs-home-card" onClick={onStartAssignMode}>
                  <div className="bs-home-card-top">
                    <span className="bs-home-card-icon is-assign" aria-hidden="true">
                      <svg width="20" height="20" viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="1.8" strokeLinecap="round" strokeLinejoin="round">
                        <circle cx="6.5" cy="6.5" r="3" />
                        <circle cx="17.5" cy="17.5" r="3" />
                        <path d="M9.5 6.5h4a4 4 0 0 1 4 4v4" />
                        <path d="M14.5 17.5h-4a4 4 0 0 1-4-4v-4" />
                      </svg>
                    </span>
                    <kbd>⌘3</kbd>
                  </div>
                  <h3>Assign &amp; Elucidation (CASE)</h3>
                  <p>
                    Split structure-to-spectrum assignment, 1-click Hungarian peak matching, shift
                    prediction, DFT-GIAO / DP4+ scoring, and 25-gate regioisomer ranking.
                  </p>
                  <div className="bs-home-card-actions" onClick={(e) => e.stopPropagation()}>
                    <button type="button" className="bs-home-chip is-primary" onClick={onStartAssignMode}>
                      Assign View
                    </button>
                    <button type="button" className="bs-home-chip" onClick={onOpenCaseReferee}>
                      Rank Isomers (CASE)
                    </button>
                  </div>
                </article>

                {/* 5. Supporting Info & Reviewer #2 Pre-Flight */}
                <article className="bs-home-card" onClick={onOpenSupportingInfo}>
                  <div className="bs-home-card-top">
                    <span className="bs-home-card-icon is-si" aria-hidden="true">
                      <svg width="20" height="20" viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="1.8" strokeLinecap="round" strokeLinejoin="round">
                        <path d="M6 3h8l5 5v13H6V3Z" />
                        <path d="M14 3v5h5" />
                        <path d="m9 14 2 2 4-4" />
                      </svg>
                    </span>
                    <span className="bs-home-tag">90s SI</span>
                  </div>
                  <h3>Supporting Info &amp; Reviewer #2</h3>
                  <p>
                    Compile publication-ready SI PDFs, experimental <code>.docx</code> text, and NMReData v2.0
                    with automated duplicate-FID, HRMS spec, and heteronucleus pre-flight checks.
                  </p>
                  <div className="bs-home-card-actions" onClick={(e) => e.stopPropagation()}>
                    <button type="button" className="bs-home-chip is-primary" onClick={onOpenSupportingInfo}>
                      Build Supporting Info
                    </button>
                  </div>
                </article>

                {/* 6. AI Chemistry Copilot */}
                <article
                  className="bs-home-card"
                  onClick={capabilities.ai ? onOpenAiCopilot : onOpenGuideBook}
                >
                  <div className="bs-home-card-top">
                    <span className="bs-home-card-icon is-ai" aria-hidden="true">
                      <svg width="20" height="20" viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="1.8" strokeLinecap="round" strokeLinejoin="round">
                        <path d="M12 3 14.3 9.7 21 12l-6.7 2.3L12 21l-2.3-6.7L3 12l6.7-2.3L12 3Z" />
                      </svg>
                    </span>
                    <kbd>⌘5</kbd>
                  </div>
                  <h3>AI Chemistry Copilot</h3>
                  <p>
                    Real-time live thinking, instant model handoffs &amp; <code>/compact</code>, 1-click
                    Claude / ChatGPT / Gemini subscription sign-in or offline Ollama, plus 28 local MCP tools.
                  </p>
                  <div className="bs-home-card-actions" onClick={(e) => e.stopPropagation()}>
                    <button
                      type="button"
                      className="bs-home-chip is-primary"
                      disabled={!capabilities.ai}
                      onClick={onOpenAiCopilot}
                    >
                      Open AI Copilot
                    </button>
                  </div>
                </article>
              </section>
            </>
          )}

          {/* Curated Wet-Lab Examples row (visible in both Hub and Examples views) */}
          <div className="bs-home-section-head">
            <h2>{section === "examples" ? "Curated Wet-Lab Examples" : "Or Jump Into a Real Lab Example"}</h2>
            <button type="button" className="ai-link-btn" onClick={onOpenExamplesModal}>
              Full Gallery →
            </button>
          </div>

          <section className="bs-home-examples-grid" aria-label="Curated lab examples">
            {LAB_EXAMPLES.map((ex) => {
              const busy = exampleLoadingId === ex.id;
              return (
                <button
                  key={ex.id}
                  type="button"
                  className={`bs-home-example-card ${ex.featuredHero ? "is-featured" : ""}`}
                  disabled={Boolean(exampleLoadingId)}
                  onClick={() => onOpenExample(ex.id)}
                >
                  <div className="bs-home-example-meta">
                    <span className="bs-home-tag">{ex.categoryTag}</span>
                    <span className="bs-home-example-sub">{ex.metaTag}</span>
                  </div>
                  <strong>{ex.title}</strong>
                  <p>{ex.description}</p>
                  <span className="bs-home-example-cta">
                    {busy ? "Loading study…" : `${ex.ctaLabel} →`}
                  </span>
                </button>
              );
            })}
          </section>
        </div>
      </div>
    </div>
  );
};

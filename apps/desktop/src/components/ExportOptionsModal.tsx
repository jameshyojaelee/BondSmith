import React, { useEffect, useRef, useState } from "react";
import type { ExportFormat, ExportOptionsRequest } from "../ipc/client";

export type ChemicalExportFormat =
  | "cdx"
  | "cdxml"
  | "mol_v2000"
  | "mol_v3000"
  | "sdf"
  | "xyz";

export type ChemicalCopyFormat = "smiles" | "mol_v2000" | "cdxml";

export type LatexExportKind = "chemfig" | "tikz";

export interface ExportOptionsModalProps {
  readonly open: boolean;
  readonly onClose: () => void;
  readonly onExport: (req: ExportOptionsRequest) => void | boolean | Promise<void | boolean>;
  readonly onOpenInFigsmith: () => void | boolean | Promise<void | boolean>;
  readonly onExportChemicalFormat?: (
    format: ChemicalExportFormat,
  ) => void | boolean | Promise<void | boolean>;
  readonly onCopyChemicalText?: (
    format: ChemicalCopyFormat,
  ) => void | boolean | Promise<void | boolean>;
  readonly compoundLabel?: string;
  // v0.5-v1.0 Manuscript & Archives Export Hub
  readonly onExportLatex?: (
    kind: LatexExportKind,
  ) => void | boolean | Promise<void | boolean>;
  readonly onExportNmreData?: () => void | boolean | Promise<void | boolean>;
  readonly onOpenSiModal?: () => void | boolean | Promise<void | boolean>;
  readonly onExportSiDocx?: () => void | boolean | Promise<void | boolean>;
}

type PublicationPresetId = "svg_editable" | "svg_outlined" | "pdf_1_4" | "png_600";

interface PublicationPreset {
  readonly id: PublicationPresetId;
  readonly title: string;
  readonly badge: string;
  readonly subtitle: string;
  readonly format: ExportFormat;
  readonly outlineText: boolean;
  readonly defaultDpi?: number;
}

interface ChemicalFormatItem {
  readonly id: ChemicalExportFormat;
  readonly ext: string;
  readonly title: string;
  readonly subtitle: string;
}

interface ClipboardFormatItem {
  readonly id: ChemicalCopyFormat;
  readonly label: string;
  readonly badge: string;
}

const PUBLICATION_PRESETS: readonly PublicationPreset[] = [
  {
    id: "svg_editable",
    title: "Editable Semantic SVG",
    badge: "SVG",
    subtitle: "Illustrator / FigSmith · live text",
    format: "svg",
    outlineText: false,
  },
  {
    id: "svg_outlined",
    title: "Outlined SVG",
    badge: "SVG",
    subtitle: "Vector paths · font-independent",
    format: "svg",
    outlineText: true,
  },
  {
    id: "pdf_1_4",
    title: "Strict PDF 1.4",
    badge: "PDF",
    subtitle: "Archival journal print vector",
    format: "pdf",
    outlineText: true,
  },
  {
    id: "png_600",
    title: "600-DPI PNG",
    badge: "PNG",
    subtitle: "pHYs = 23622 px/m · raster",
    format: "png",
    outlineText: true,
    defaultDpi: 600,
  },
];

const CHEMICAL_FORMATS: readonly ChemicalFormatItem[] = [
  {
    id: "cdx",
    ext: ".cdx",
    title: "Binary CDX",
    subtitle: "Compact binary chemical archive",
  },
  {
    id: "cdxml",
    ext: ".cdxml",
    title: "CDXML",
    subtitle: "XML chemical structure exchange",
  },
  {
    id: "mol_v2000",
    ext: ".mol",
    title: "CTfile V2000",
    subtitle: "Classic 2D/3D connection table",
  },
  {
    id: "mol_v3000",
    ext: ".mol",
    title: "CTfile V3000",
    subtitle: "Enhanced stereo & >999 atoms",
  },
  {
    id: "sdf",
    ext: ".sdf",
    title: "Multi-record SDF",
    subtitle: "Compound table + properties",
  },
  {
    id: "xyz",
    ext: ".xyz",
    title: "3D XYZ Coordinates",
    subtitle: "Cartesian 3D conformer geometry",
  },
];

type ManuscriptArchiveId =
  | "latex_chemfig"
  | "latex_tikz"
  | "nmredata"
  | "si_pdf"
  | "si_docx";

interface ManuscriptArchiveItem {
  readonly id: ManuscriptArchiveId;
  readonly ext: string;
  readonly title: string;
  readonly subtitle: string;
}

const MANUSCRIPT_ARCHIVE_ITEMS: readonly ManuscriptArchiveItem[] = [
  {
    id: "latex_chemfig",
    ext: ".tex",
    title: "LaTeX chemfig (.tex)",
    subtitle: "Editable chemfig macros & schemes",
  },
  {
    id: "latex_tikz",
    ext: ".tex",
    title: "Standalone TikZ (.tex)",
    subtitle: "Exact publication TikZ vector source",
  },
  {
    id: "nmredata",
    ext: ".sdf",
    title: "NMReData v2.0 (.sdf)",
    subtitle: "Structure + 1D/2D NMR assignments",
  },
  {
    id: "si_pdf",
    ext: ".pdf",
    title: "Supporting Info PDF",
    subtitle: "Multi-compound SI compiler & plates",
  },
  {
    id: "si_docx",
    ext: ".docx",
    title: "Experimental (.docx)",
    subtitle: "Formatted journal experimental text",
  },
];

const CLIPBOARD_FORMATS: readonly ClipboardFormatItem[] = [
  { id: "smiles", label: "Copy SMILES", badge: "TXT" },
  { id: "mol_v2000", label: "Copy MOL V2000", badge: "MOL" },
  { id: "cdxml", label: "Copy CDXML", badge: "XML" },
];

function pngPhysPixelsPerMeter(dpi: number): number {
  return Math.round(dpi / 0.0254);
}

const SCOPED_STYLES = `
.bs-exp-dialog.export-dialog {
  width: 600px;
  max-width: 94vw;
  max-height: 90vh;
  padding: 0;
  gap: 0;
  overflow: hidden;
  display: flex;
  flex-direction: column;
}

.bs-exp-head {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 10px;
  padding: 13px 18px 11px;
  background: var(--bg-chrome);
  border-bottom: 1px solid var(--border-subtle);
}

.bs-exp-head-title {
  display: flex;
  align-items: baseline;
  gap: 8px;
  min-width: 0;
}

.bs-exp-head-title strong {
  font-size: 13.5px;
  font-weight: 650;
  color: var(--ink-primary);
  letter-spacing: -0.01em;
}

.bs-exp-compound-pill {
  font-family: var(--font-mono);
  font-size: 10.5px;
  color: var(--ink-muted);
  background: var(--bg-elevated);
  border: 1px solid var(--border-subtle);
  border-radius: 999px;
  padding: 1px 8px;
  overflow: hidden;
  text-overflow: ellipsis;
  white-space: nowrap;
}

.bs-exp-body {
  padding: 14px 18px 16px;
  overflow-y: auto;
  display: flex;
  flex-direction: column;
  gap: 15px;
}

.bs-exp-section {
  display: flex;
  flex-direction: column;
  gap: 9px;
}

.bs-exp-section + .bs-exp-section {
  padding-top: 13px;
  border-top: 1px solid var(--border-subtle);
}

.bs-exp-section-head {
  display: flex;
  align-items: baseline;
  justify-content: space-between;
  gap: 8px;
}

.bs-exp-section-title {
  font-size: 10.5px;
  font-weight: 650;
  letter-spacing: 0.06em;
  text-transform: uppercase;
  color: var(--ink-secondary);
}

.bs-exp-section-note {
  font-size: 11px;
  color: var(--ink-muted);
}

.bs-exp-preset-grid {
  display: grid;
  grid-template-columns: repeat(2, minmax(0, 1fr));
  gap: 7px;
}

.bs-exp-preset-card {
  display: flex;
  flex-direction: column;
  align-items: flex-start;
  gap: 3px;
  padding: 9px 11px;
  border-radius: 8px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
  color: var(--ink-primary);
  text-align: left;
  cursor: pointer;
  transition: border-color 110ms ease, background 110ms ease, box-shadow 110ms ease;
}

.bs-exp-preset-card:hover {
  border-color: var(--border-strong);
  background: var(--bg-hover);
}

.bs-exp-preset-card.is-active {
  border-color: var(--accent);
  background: var(--bg-elevated);
  box-shadow: 0 0 0 1px var(--accent), 0 2px 6px rgba(var(--shadow-rgb), 0.06);
}

.bs-exp-preset-top {
  width: 100%;
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 6px;
}

.bs-exp-preset-name {
  font-size: 12px;
  font-weight: 600;
  color: var(--ink-primary);
}

.bs-exp-badge {
  font-family: var(--font-mono);
  font-size: 9.5px;
  font-weight: 600;
  padding: 1px 6px;
  border-radius: 5px;
  background: var(--bg-segmented);
  border: 1px solid var(--border-subtle);
  color: var(--ink-secondary);
  flex-shrink: 0;
}

.bs-exp-preset-card.is-active .bs-exp-badge {
  background: var(--accent-tint);
  border-color: rgba(var(--accent-rgb), 0.35);
  color: var(--accent-ink);
}

.bs-exp-preset-sub {
  font-size: 10.5px;
  color: var(--ink-muted);
  line-height: 1.3;
}

.bs-exp-options-row {
  display: grid;
  grid-template-columns: repeat(2, minmax(0, 1fr));
  gap: 10px;
  padding: 10px 11px;
  border-radius: 8px;
  background: var(--bg-panel);
  border: 1px solid var(--border-subtle);
}

.bs-exp-options-row .bs-exp-field-full {
  grid-column: 1 / -1;
}

.bs-exp-chem-grid {
  display: grid;
  grid-template-columns: repeat(3, minmax(0, 1fr));
  gap: 7px;
}

.bs-exp-chem-btn {
  display: flex;
  flex-direction: column;
  align-items: flex-start;
  gap: 3px;
  padding: 8px 10px;
  border-radius: 8px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
  color: var(--ink-primary);
  text-align: left;
  cursor: pointer;
  transition: border-color 110ms ease, background 110ms ease;
}

.bs-exp-chem-btn:hover:not(:disabled) {
  border-color: var(--border-strong);
  background: var(--bg-hover);
}

.bs-exp-chem-btn:disabled {
  opacity: 0.5;
  cursor: not-allowed;
}

.bs-exp-chem-btn.is-done {
  border-color: var(--ok);
}

.bs-exp-chem-top {
  width: 100%;
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 5px;
}

.bs-exp-chem-ext {
  font-family: var(--font-mono);
  font-size: 11px;
  font-weight: 650;
  color: var(--accent-ink);
}

.bs-exp-chem-btn.is-done .bs-exp-chem-ext {
  color: var(--ok);
}

.bs-exp-chem-state {
  font-size: 9.5px;
  font-weight: 600;
  color: var(--ok);
}

.bs-exp-chem-title {
  font-size: 11.5px;
  font-weight: 600;
  color: var(--ink-primary);
}

.bs-exp-chem-sub {
  font-size: 10px;
  color: var(--ink-muted);
  line-height: 1.25;
}

.bs-exp-clip-row {
  display: grid;
  grid-template-columns: repeat(3, minmax(0, 1fr));
  gap: 7px;
}

.bs-exp-clip-btn {
  display: inline-flex;
  align-items: center;
  justify-content: space-between;
  gap: 6px;
  padding: 7px 10px;
  border-radius: 7px;
  border: 1px solid var(--border-strong);
  background: var(--bg-elevated);
  color: var(--ink-primary);
  font-size: 11.5px;
  font-weight: 550;
  cursor: pointer;
  transition: background 100ms ease, border-color 100ms ease;
}

.bs-exp-clip-btn:hover:not(:disabled) {
  background: var(--bg-hover);
}

.bs-exp-clip-btn:disabled {
  opacity: 0.5;
  cursor: not-allowed;
}

.bs-exp-clip-btn.is-copied {
  border-color: var(--ok);
  color: var(--ok);
}

.bs-exp-footer {
  padding: 11px 18px 13px;
  background: var(--bg-chrome);
  border-top: 1px solid var(--border-subtle);
}

@media (max-width: 560px) {
  .bs-exp-preset-grid,
  .bs-exp-options-row,
  .bs-exp-chem-grid,
  .bs-exp-clip-row {
    grid-template-columns: 1fr;
  }
}
`;

export const ExportOptionsModal: React.FC<ExportOptionsModalProps> = ({
  open,
  onClose,
  onExport,
  onOpenInFigsmith,
  onExportChemicalFormat,
  onCopyChemicalText,
  compoundLabel,
  onExportLatex,
  onExportNmreData,
  onOpenSiModal,
  onExportSiDocx,
}) => {
  const [format, setFormat] = useState<ExportFormat>("svg");
  const [transparentBg, setTransparentBg] = useState<boolean>(true);
  const [outlineText, setOutlineText] = useState<boolean>(false);
  const [dpi, setDpi] = useState<number>(600);
  const [busy, setBusy] = useState<boolean>(false);
  const [chemBusyFormat, setChemBusyFormat] = useState<ChemicalExportFormat | null>(null);
  const [chemDoneFormat, setChemDoneFormat] = useState<ChemicalExportFormat | null>(null);
  const [archiveBusyId, setArchiveBusyId] = useState<ManuscriptArchiveId | null>(null);
  const [archiveDoneId, setArchiveDoneId] = useState<ManuscriptArchiveId | null>(null);
  const [copyBusyFormat, setCopyBusyFormat] = useState<ChemicalCopyFormat | null>(null);
  const [copiedFormat, setCopiedFormat] = useState<ChemicalCopyFormat | null>(null);

  const chemTimerRef = useRef<number | null>(null);
  const archiveTimerRef = useRef<number | null>(null);
  const copyTimerRef = useRef<number | null>(null);

  const clearFeedbackTimers = (): void => {
    if (chemTimerRef.current !== null) {
      window.clearTimeout(chemTimerRef.current);
      chemTimerRef.current = null;
    }
    if (archiveTimerRef.current !== null) {
      window.clearTimeout(archiveTimerRef.current);
      archiveTimerRef.current = null;
    }
    if (copyTimerRef.current !== null) {
      window.clearTimeout(copyTimerRef.current);
      copyTimerRef.current = null;
    }
  };

  useEffect(() => {
    if (!open) {
      setChemBusyFormat(null);
      setChemDoneFormat(null);
      setArchiveBusyId(null);
      setArchiveDoneId(null);
      setCopyBusyFormat(null);
      setCopiedFormat(null);
      clearFeedbackTimers();
      return;
    }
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
    return () => {
      clearFeedbackTimers();
    };
  }, []);

  if (!open) return null;

  const textAlwaysOutlined = format !== "svg";
  const anyBusy = busy || chemBusyFormat !== null || archiveBusyId !== null;

  const activePresetId: PublicationPresetId =
    format === "svg"
      ? outlineText
        ? "svg_outlined"
        : "svg_editable"
      : format === "pdf"
        ? "pdf_1_4"
        : "png_600";

  const selectPreset = (preset: PublicationPreset): void => {
    setFormat(preset.format);
    setOutlineText(preset.outlineText);
    if (preset.defaultDpi !== undefined) {
      setDpi(preset.defaultDpi);
    }
  };

  const submit = async (): Promise<void> => {
    setBusy(true);
    try {
      const result = await onExport({
        format,
        path: null,
        transparentBg,
        outlineText: textAlwaysOutlined ? true : outlineText,
        dpi,
      });
      if (result !== false) {
        onClose();
      }
    } catch {
      // Keep modal open on failure; caller reports error
    } finally {
      setBusy(false);
    }
  };

  const handleChemicalExport = async (chemFormat: ChemicalExportFormat): Promise<void> => {
    if (!onExportChemicalFormat || anyBusy) return;
    setChemBusyFormat(chemFormat);
    setChemDoneFormat(null);
    try {
      const result = await onExportChemicalFormat(chemFormat);
      if (result !== false) {
        setChemDoneFormat(chemFormat);
        if (chemTimerRef.current !== null) {
          window.clearTimeout(chemTimerRef.current);
        }
        chemTimerRef.current = window.setTimeout(() => {
          chemTimerRef.current = null;
          setChemDoneFormat(null);
        }, 2200);
      }
    } catch {
      // Do not show green confirmation on error
    } finally {
      setChemBusyFormat(null);
    }
  };

  const handleManuscriptArchiveAction = async (
    id: ManuscriptArchiveId,
  ): Promise<void> => {
    if (anyBusy) return;
    const handler =
      id === "latex_chemfig"
        ? onExportLatex
          ? () => onExportLatex("chemfig")
          : null
        : id === "latex_tikz"
          ? onExportLatex
            ? () => onExportLatex("tikz")
            : null
          : id === "nmredata"
            ? onExportNmreData ?? null
            : id === "si_pdf"
              ? onOpenSiModal ?? null
              : onExportSiDocx ?? null;
    if (!handler) return;

    setArchiveBusyId(id);
    setArchiveDoneId(null);
    try {
      const result = await handler();
      if (result !== false) {
        if (id === "si_pdf") {
          onClose();
          return;
        }
        setArchiveDoneId(id);
        if (archiveTimerRef.current !== null) {
          window.clearTimeout(archiveTimerRef.current);
        }
        archiveTimerRef.current = window.setTimeout(() => {
          archiveTimerRef.current = null;
          setArchiveDoneId(null);
        }, 2200);
      }
    } catch {
      // Do not show green confirmation on error
    } finally {
      setArchiveBusyId(null);
    }
  };

  const handleClipboardCopy = async (copyFormat: ChemicalCopyFormat): Promise<void> => {
    if (!onCopyChemicalText || copyBusyFormat !== null) return;
    setCopyBusyFormat(copyFormat);
    try {
      const result = await onCopyChemicalText(copyFormat);
      if (result !== false) {
        setCopiedFormat(copyFormat);
        if (copyTimerRef.current !== null) {
          window.clearTimeout(copyTimerRef.current);
        }
        copyTimerRef.current = window.setTimeout(() => {
          copyTimerRef.current = null;
          setCopiedFormat(null);
        }, 1800);
      }
    } catch {
      // Do not show green confirmation on error
    } finally {
      setCopyBusyFormat(null);
    }
  };

  const primaryExportLabel =
    format === "svg"
      ? outlineText
        ? "Export Outlined SVG…"
        : "Export Editable SVG…"
      : format === "pdf"
        ? "Export PDF 1.4…"
        : `Export ${dpi}-DPI PNG…`;

  return (
    <div className="palette-backdrop export-backdrop" onClick={onClose}>
      <style>{SCOPED_STYLES}</style>
      <div
        className="export-dialog bs-exp-dialog"
        role="dialog"
        aria-modal="true"
        aria-label="Export Structure Options"
        onClick={(e) => e.stopPropagation()}
      >
        <header className="bs-exp-head">
          <div className="bs-exp-head-title">
            <strong>Export &amp; Chemical Interchange</strong>
            {compoundLabel && <span className="bs-exp-compound-pill">{compoundLabel}</span>}
          </div>
          <button
            type="button"
            className="chrome-icon-btn"
            onClick={onClose}
            aria-label="Close export modal"
          >
            ×
          </button>
        </header>

        <div className="bs-exp-body">
          {/* 1. Publication Figures */}
          <section className="bs-exp-section" aria-label="Publication Figures">
            <div className="bs-exp-section-head">
              <span className="bs-exp-section-title">Publication Figures</span>
              <span className="bs-exp-section-note">
                {format === "png"
                  ? `PNG metadata pHYs = ${pngPhysPixelsPerMeter(dpi)} px/m`
                  : format === "pdf"
                    ? "Strict PDF 1.4 · outlined typography"
                    : outlineText
                      ? "Paths outlined for universal rendering"
                      : "Semantic groups & editable labels"}
              </span>
            </div>

            <div className="bs-exp-preset-grid" role="radiogroup" aria-label="Export format">
              {PUBLICATION_PRESETS.map((preset) => {
                const isActive = activePresetId === preset.id;
                const dynamicTitle =
                  preset.id === "png_600" && format === "png" ? `${dpi}-DPI PNG` : preset.title;
                const dynamicSub =
                  preset.id === "png_600" && format === "png"
                    ? `pHYs = ${pngPhysPixelsPerMeter(dpi)} px/m · raster`
                    : preset.subtitle;
                return (
                  <button
                    key={preset.id}
                    type="button"
                    role="radio"
                    aria-checked={isActive}
                    className={`bs-exp-preset-card ${isActive ? "is-active" : ""}`}
                    onClick={() => selectPreset(preset)}
                  >
                    <div className="bs-exp-preset-top">
                      <span className="bs-exp-preset-name">{dynamicTitle}</span>
                      <span className="bs-exp-badge">{preset.badge}</span>
                    </div>
                    <span className="bs-exp-preset-sub">{dynamicSub}</span>
                  </button>
                );
              })}
            </div>

            <div className="bs-exp-options-row">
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
                  Text{textAlwaysOutlined ? " (outlined in PDF/PNG)" : ""}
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

              <div className="export-field bs-exp-field-full">
                <span className="export-field-label">
                  Resolution (PNG DPI · pHYs = {pngPhysPixelsPerMeter(dpi)})
                </span>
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
            </div>
          </section>

          {/* 2. Chemical Interchange */}
          <section className="bs-exp-section" aria-label="Chemical Interchange">
            <div className="bs-exp-section-head">
              <span className="bs-exp-section-title">Chemical Interchange</span>
              <span className="bs-exp-section-note">
                1-click save · 2D connection tables, XML &amp; 3D coordinates
              </span>
            </div>

            <div className="bs-exp-chem-grid">
              {CHEMICAL_FORMATS.map((item) => {
                const isBusy = chemBusyFormat === item.id;
                const isDone = chemDoneFormat === item.id;
                return (
                  <button
                    key={item.id}
                    type="button"
                    className={`bs-exp-chem-btn ${isDone ? "is-done" : ""}`}
                    disabled={!onExportChemicalFormat || anyBusy}
                    title={
                      onExportChemicalFormat
                        ? `Save structure as ${item.title} (${item.ext})`
                        : `${item.title} (${item.ext}) export unavailable in this context`
                    }
                    onClick={() => void handleChemicalExport(item.id)}
                  >
                    <div className="bs-exp-chem-top">
                      <span className="bs-exp-chem-ext">{item.ext}</span>
                      {isBusy ? (
                        <span className="bs-exp-section-note">Saving…</span>
                      ) : isDone ? (
                        <span className="bs-exp-chem-state">Saved ✓</span>
                      ) : null}
                    </div>
                    <span className="bs-exp-chem-title">{item.title}</span>
                    <span className="bs-exp-chem-sub">{item.subtitle}</span>
                  </button>
                );
              })}
            </div>
          </section>

          {/* 3. Manuscript & Archives */}
          <section className="bs-exp-section" aria-label="Manuscript and Archives">
            <div className="bs-exp-section-head">
              <span className="bs-exp-section-title">Manuscript &amp; Archives</span>
              <span className="bs-exp-section-note">
                LaTeX source, NMReData v2.0 &amp; Supporting Info packages
              </span>
            </div>

            <div className="bs-exp-chem-grid">
              {MANUSCRIPT_ARCHIVE_ITEMS.map((item) => {
                const available =
                  item.id === "latex_chemfig" || item.id === "latex_tikz"
                    ? Boolean(onExportLatex)
                    : item.id === "nmredata"
                      ? Boolean(onExportNmreData)
                      : item.id === "si_pdf"
                        ? Boolean(onOpenSiModal)
                        : Boolean(onExportSiDocx);
                const isBusy = archiveBusyId === item.id;
                const isDone = archiveDoneId === item.id;
                return (
                  <button
                    key={item.id}
                    type="button"
                    className={`bs-exp-chem-btn ${isDone ? "is-done" : ""}`}
                    disabled={!available || anyBusy}
                    title={
                      available
                        ? item.title
                        : `${item.title} unavailable in this context`
                    }
                    onClick={() => void handleManuscriptArchiveAction(item.id)}
                  >
                    <div className="bs-exp-chem-top">
                      <span className="bs-exp-chem-ext">{item.ext}</span>
                      {isBusy ? (
                        <span className="bs-exp-section-note">
                          {item.id === "si_pdf" ? "Opening…" : "Saving…"}
                        </span>
                      ) : isDone ? (
                        <span className="bs-exp-chem-state">Saved ✓</span>
                      ) : null}
                    </div>
                    <span className="bs-exp-chem-title">{item.title}</span>
                    <span className="bs-exp-chem-sub">{item.subtitle}</span>
                  </button>
                );
              })}
            </div>
          </section>

          {/* 4. Quick Clipboard Copy */}
          <section className="bs-exp-section" aria-label="Quick Clipboard Copy">
            <div className="bs-exp-section-head">
              <span className="bs-exp-section-title">Quick Clipboard Copy</span>
              <span className="bs-exp-section-note">Instant plain-text chemical payloads</span>
            </div>

            <div className="bs-exp-clip-row">
              {CLIPBOARD_FORMATS.map((item) => {
                const isCopying = copyBusyFormat === item.id;
                const isCopied = copiedFormat === item.id;
                return (
                  <button
                    key={item.id}
                    type="button"
                    className={`bs-exp-clip-btn ${isCopied ? "is-copied" : ""}`}
                    disabled={!onCopyChemicalText || copyBusyFormat !== null}
                    title={
                      onCopyChemicalText
                        ? item.label
                        : `${item.label} unavailable in this context`
                    }
                    onClick={() => void handleClipboardCopy(item.id)}
                  >
                    <span>
                      {isCopying ? "Copying…" : isCopied ? "Copied ✓" : item.label}
                    </span>
                    <span className="bs-exp-badge">{item.badge}</span>
                  </button>
                );
              })}
            </div>
          </section>
        </div>

        <footer className="export-actions bs-exp-footer">
          <button
            type="button"
            className="secondary-btn"
            disabled={anyBusy}
            onClick={() => {
              setBusy(true);
              void Promise.resolve(onOpenInFigsmith())
                .then((res) => {
                  if (res !== false) onClose();
                })
                .catch(() => undefined)
                .finally(() => setBusy(false));
            }}
          >
            Open in FigSmith…
          </button>
          <span className="update-spacer" />
          <button type="button" className="secondary-btn" onClick={onClose}>
            Cancel
          </button>
          <button
            type="button"
            className="primary-btn"
            disabled={anyBusy}
            onClick={() => void submit()}
          >
            {busy ? "Exporting…" : primaryExportLabel}
          </button>
        </footer>
      </div>
    </div>
  );
};

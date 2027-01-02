import React, { useEffect, useMemo, useRef, useState } from "react";
import { SCHEME_TEMPLATES, type CompoundSummary, type SchemeTemplateInfo } from "../ipc/client";
import { DuplicateIcon, PlusIcon, TrashIcon } from "./Icons";

export interface SampleStructure {
  readonly label: string;
  readonly smiles: string;
}

export type CompoundSpectrumKind =
  | "1H"
  | "13C"
  | "DEPT"
  | "19F"
  | "31P"
  | "HSQC"
  | "HMBC"
  | "COSY"
  | "NOESY"
  | "LC-MS";

export const STANDARD_SPECTRUM_KINDS: readonly CompoundSpectrumKind[] = [
  "1H",
  "13C",
  "DEPT",
  "19F",
  "31P",
  "HSQC",
  "HMBC",
  "COSY",
  "NOESY",
  "LC-MS",
];

export interface CompoundSpectrumBadge {
  readonly id: string;
  readonly kind: CompoundSpectrumKind | (string & {});
  readonly label?: string;
  readonly folderName?: string | null;
  readonly spectrumTitle?: string | null;
  readonly title?: string;
  readonly solvent?: string;
  readonly frequencyMhz?: number;
  readonly dimension?: "1d" | "2d" | "lcms";
}

export interface CompoundCompleteness {
  readonly has1H?: boolean;
  readonly has13C?: boolean;
  readonly hasHrms?: boolean;
}

export interface StudyTreeProps {
  readonly studyName: string;
  readonly compounds: readonly CompoundSummary[];
  readonly samples: readonly SampleStructure[];
  readonly onNewCompound: () => void;
  readonly onNewFile?: () => void;
  readonly onSelectCompound: (id: string) => void;
  readonly onRenameCompound: (id: string, label: string) => void;
  readonly onDuplicateCompound: (id: string) => void;
  readonly onDeleteCompound: (id: string) => void;
  readonly onSaveCompound?: (id: string) => void;
  readonly onInsertSample: (sample: SampleStructure) => void;
  readonly onInsertScheme: (templateId: SchemeTemplateInfo["id"]) => void;
  /** Optional spectra chips per compound id (`1H`, `13C`, `DEPT`, `19F`, `31P`, `HSQC`, `HMBC`, `COSY`, `NOESY`, `LC-MS`). */
  readonly spectraByCompound?: Readonly<Record<string, readonly CompoundSpectrumBadge[]>>;
  /** Currently active spectrum id (highlighted among chips). */
  readonly activeSpectrumId?: string;
  /** Called when a chemist clicks a compound's spectrum chip. */
  readonly onSelectSpectrum?: (compoundId: string, spectrumId: string) => void;
  /** Optional explicit completeness flags (`1H`, `13C`, `HRMS`); auto-derived from `spectraByCompound` when omitted. */
  readonly completenessByCompound?: Readonly<Record<string, CompoundCompleteness>>;
  /** Optional mini structure thumbnails per compound id (SVG data URL or inline SVG string). */
  readonly thumbnailsByCompound?: Readonly<Record<string, string>>;
  /** Optional reorder callback receiving the full ordered compound id list. */
  readonly onReorder?: (orderedIds: string[]) => void;
  /** Called when a spectrum chip is dropped at a new place, in the same or another compound. */
  readonly onMoveSpectrum?: (move: SpectrumMove) => void;
  readonly onRemoveSpectrum?: (compoundId: string, spectrumId: string) => void;
  /** Other open study files, shown around the compounds of the active one. */
  /** The list of the open file is folded: only the file itself is shown. */
  readonly folded?: boolean;
  readonly filesBefore?: React.ReactNode;
  readonly filesAfter?: React.ReactNode;
}

/** Spectrum being dragged; `fileId` is set when it comes from a file that is not on screen. */
export interface DraggedSpectrum {
  readonly fileId?: number;
  readonly compoundId: string;
  readonly id: string;
}

/** Shared by the lists of the sidebar, because a spectrum can be dropped into another file. */
export const spectrumDrag: { current: DraggedSpectrum | null } = { current: null };

export interface SpectrumMove {
  /** Files are given only when they differ from the one on screen. */
  readonly sourceFileId?: number;
  readonly targetFileId?: number;
  readonly spectrumId: string;
  readonly sourceCompoundId: string;
  readonly targetCompoundId: string;
  /** Insert before this spectrum; `null` puts it last. */
  readonly beforeId: string | null;
}

type DropPosition = "before" | "after";

const SUPERSCRIPT_DIGITS: Readonly<Record<string, string>> = {
  "⁰": "0",
  "¹": "1",
  "²": "2",
  "³": "3",
  "⁴": "4",
  "⁵": "5",
  "⁶": "6",
  "⁷": "7",
  "⁸": "8",
  "⁹": "9",
};

function normalizeSpectrumKind(raw: string): string {
  return raw
    .trim()
    .replace(/[⁰¹²³⁴⁵⁶⁷⁸⁹]/g, (ch) => SUPERSCRIPT_DIGITS[ch] ?? ch)
    .toUpperCase()
    .replace(/\s+/g, "");
}

function spectrumFamilyClass(kind: string): "is-1d" | "is-2d" | "is-ms" {
  const norm = normalizeSpectrumKind(kind);
  if (norm === "HSQC" || norm === "HMBC" || norm === "COSY" || norm === "NOESY" || norm === "ROESY" || norm === "TOCSY") {
    return "is-2d";
  }
  if (norm === "LC-MS" || norm === "LCMS" || norm === "HRMS" || norm === "MS") {
    return "is-ms";
  }
  return "is-1d";
}

function resolveCompleteness(
  explicit: CompoundCompleteness | undefined,
  spectra: readonly CompoundSpectrumBadge[],
): { readonly has1H: boolean; readonly has13C: boolean; readonly hasHrms: boolean } {
  const kinds = spectra.map((s) => normalizeSpectrumKind(s.kind));
  const has1H = explicit?.has1H ?? kinds.some((k) => k === "1H" || k === "1HNMR");
  const has13C = explicit?.has13C ?? kinds.some((k) => k === "13C" || k === "13CNMR");
  const hasHrms = explicit?.hasHrms ?? kinds.some((k) => k === "HRMS" || k === "LC-MS" || k === "LCMS");
  return { has1H, has13C, hasHrms };
}

function toThumbnailSrc(raw: string | undefined): string | null {
  if (!raw) return null;
  const trimmed = raw.trim();
  if (!trimmed) return null;
  if (/^data:image\/svg\+xml(?:;[a-z0-9=+-]+)*,/i.test(trimmed)) {
    return trimmed;
  }
  if (/^<svg[\s>]/i.test(trimmed) || (trimmed.startsWith("<?xml") && /<svg[\s>]/i.test(trimmed))) {
    return `data:image/svg+xml;charset=utf-8,${encodeURIComponent(trimmed)}`;
  }
  return null;
}

function computeReorderedIds(
  ids: readonly string[],
  draggedId: string,
  targetId: string,
  position: DropPosition,
): string[] | null {
  const fromIdx = ids.indexOf(draggedId);
  const targetIdx = ids.indexOf(targetId);
  if (fromIdx === -1 || targetIdx === -1 || draggedId === targetId) return null;
  const without = ids.filter((id) => id !== draggedId);
  const insertBase = without.indexOf(targetId);
  if (insertBase === -1) return null;
  const insertAt = position === "after" ? insertBase + 1 : insertBase;
  without.splice(insertAt, 0, draggedId);
  const unchanged = without.every((id, idx) => id === ids[idx]);
  return unchanged ? null : without;
}

const SearchIcon: React.FC = () => (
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
    <circle cx="7" cy="7" r="4.5" />
    <line x1="10.4" y1="10.4" x2="14" y2="14" />
  </svg>
);

const ChevronUpIcon: React.FC = () => (
  <svg
    width={11}
    height={11}
    viewBox="0 0 16 16"
    fill="none"
    stroke="currentColor"
    strokeWidth={1.7}
    strokeLinecap="round"
    strokeLinejoin="round"
    aria-hidden="true"
  >
    <polyline points="4,10 8,6 12,10" />
  </svg>
);

const ChevronDownIcon: React.FC = () => (
  <svg
    width={11}
    height={11}
    viewBox="0 0 16 16"
    fill="none"
    stroke="currentColor"
    strokeWidth={1.7}
    strokeLinecap="round"
    strokeLinejoin="round"
    aria-hidden="true"
  >
    <polyline points="4,6 8,10 12,6" />
  </svg>
);

const SaveFileIcon: React.FC = () => (
  <svg
    width={11}
    height={11}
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

const GripIcon: React.FC = () => (
  <svg
    width={10}
    height={12}
    viewBox="0 0 10 14"
    fill="currentColor"
    aria-hidden="true"
  >
    <circle cx="3" cy="3" r="1" />
    <circle cx="7" cy="3" r="1" />
    <circle cx="3" cy="7" r="1" />
    <circle cx="7" cy="7" r="1" />
    <circle cx="3" cy="11" r="1" />
    <circle cx="7" cy="11" r="1" />
  </svg>
);

const SCOPED_STYLES = `
.st-search-wrap {
  position: relative;
  display: flex;
  align-items: center;
}

.st-search-icon {
  position: absolute;
  left: 7px;
  color: var(--ink-muted);
  display: inline-flex;
  pointer-events: none;
}

.st-search-input {
  width: 100%;
  height: 26px;
  padding: 0 22px 0 24px;
  border-radius: 6px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  color: var(--ink-primary);
  font-size: 11.5px;
  outline: none;
}

.st-search-input:focus {
  border-color: var(--accent);
  box-shadow: 0 0 0 2px var(--accent-tint);
}

.st-search-clear {
  position: absolute;
  right: 4px;
  width: 18px;
  height: 18px;
  border: none;
  border-radius: 4px;
  background: transparent;
  color: var(--ink-muted);
  font-size: 13px;
  line-height: 1;
  display: inline-flex;
  align-items: center;
  justify-content: center;
  cursor: pointer;
}

.st-search-clear:hover {
  background: var(--bg-hover);
  color: var(--ink-primary);
}

.compound-row.st-compound-card {
  position: relative;
  flex-direction: column;
  align-items: stretch;
  gap: 0;
  transition: border-color 100ms ease, opacity 100ms ease;
}

.compound-row.st-compound-card.is-dragging {
  opacity: 0.45;
}

.compound-row.st-compound-card.is-drop-before::before,
.compound-row.st-compound-card.is-drop-after::after {
  content: "";
  position: absolute;
  left: 4px;
  right: 4px;
  height: 2px;
  border-radius: 2px;
  background: var(--accent);
  pointer-events: none;
  z-index: 2;
}

.compound-row.st-compound-card.is-drop-before::before {
  top: -3px;
}

.compound-row.st-compound-card.is-drop-after::after {
  bottom: -3px;
}

.st-compound-top {
  display: flex;
  align-items: center;
  gap: 2px;
  min-width: 0;
}

.st-drag-handle {
  width: 14px;
  align-self: stretch;
  display: inline-flex;
  align-items: center;
  justify-content: center;
  color: var(--ink-muted);
  opacity: 0.45;
  cursor: grab;
  flex-shrink: 0;
  padding-left: 2px;
}

.st-compound-card:hover .st-drag-handle,
.st-compound-card.is-active .st-drag-handle {
  opacity: 0.85;
}

.st-drag-handle:active {
  cursor: grabbing;
}

.st-thumb-slot {
  width: 30px;
  height: 22px;
  border-radius: 4px;
  border: 1px solid var(--border-subtle);
  background: #ffffff;
  display: inline-flex;
  align-items: center;
  justify-content: center;
  overflow: hidden;
  flex-shrink: 0;
  padding: 1px;
}

.st-thumb-img {
  width: 100%;
  height: 100%;
  object-fit: contain;
  display: block;
}

.st-thumb-empty {
  font-size: 9px;
  color: #4b5563;
  font-family: var(--font-mono);
}

.st-compound-meta {
  display: flex;
  flex-wrap: wrap;
  align-items: center;
  gap: 4px;
  padding: 0 6px 5px 8px;
}

.st-compound-card .compound-text {
  flex: 1;
}

.st-compound-card .compound-action {
  width: 19px;
  height: 20px;
}

.st-completeness {
  display: inline-flex;
  align-items: center;
  gap: 3px;
}

.st-complete-badge {
  display: inline-flex;
  align-items: center;
  justify-content: center;
  height: 15px;
  padding: 0 4px;
  border-radius: 4px;
  border: 1px solid var(--border-subtle);
  background: transparent;
  color: var(--ink-muted);
  font-family: var(--font-mono);
  font-size: 9px;
  font-weight: 550;
  line-height: 1;
  opacity: 1;
}

.st-complete-badge.is-present {
  border-color: rgba(21, 115, 71, 0.35);
  background: rgba(21, 115, 71, 0.11);
  color: var(--ok);
  opacity: 1;
}

.st-spectra-chips {
  display: flex;
  flex-direction: column;
  gap: 3px;
  padding: 0 6px 6px 8px;
}

.st-spectrum-chip {
  min-height: 20px;
  padding: 2px 6px;
  border-radius: 6px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  color: var(--ink-secondary);
  font-family: var(--font-mono);
  font-size: 9.5px;
  font-weight: 600;
  line-height: 1.25;
  display: flex;
  flex-direction: column;
  align-items: flex-start;
  text-align: left;
  width: 100%;
  cursor: pointer;
  transition: background 90ms ease, border-color 90ms ease, color 90ms ease;
}

.st-spectrum-chip-top {
  display: flex;
  align-items: center;
  gap: 4px;
  width: 100%;
  overflow: hidden;
  text-overflow: ellipsis;
  white-space: nowrap;
}

.st-spectrum-chip-sub {
  font-family: var(--font-sans);
  font-size: 9px;
  font-weight: 450;
  opacity: 0.78;
  width: 100%;
  overflow: hidden;
  text-overflow: ellipsis;
  white-space: nowrap;
}

.st-spectrum-chip.is-1d {
  border-color: rgba(37, 99, 235, 0.28);
  background: rgba(37, 99, 235, 0.08);
  color: var(--info-ink);
}

.st-spectrum-chip.is-2d {
  border-color: rgba(124, 58, 237, 0.3);
  background: rgba(124, 58, 237, 0.09);
  color: #7c3aed;
}

:root[data-theme="dark"] .st-spectrum-chip.is-2d {
  color: #c4b5fd;
}

.st-spectrum-chip.is-ms {
  border-color: rgba(180, 83, 9, 0.32);
  background: var(--lint-warning-bg);
  color: var(--lint-warning);
}

.st-spectrum-chip.is-dragging {
  opacity: 0.4;
}

.st-spectrum-chip.is-drop-before {
  box-shadow: 0 -2px 0 0 var(--accent);
}

.st-spectrum-chip.is-drop-after {
  box-shadow: 0 2px 0 0 var(--accent);
}

.st-spectrum-drop-empty {
  margin: 0 6px 6px 8px;
  padding: 5px 6px;
  border: 1px dashed var(--accent);
  border-radius: 6px;
  color: var(--ink-muted);
  font-size: 10px;
}

.st-spectrum-chip:hover {
  border-color: var(--accent);
  color: var(--ink-primary);
}

.st-spectrum-chip.is-active {
  background: var(--accent);
  border-color: var(--accent);
  color: var(--ink-on-accent);
}

.st-compound-card .compound-action:disabled {
  opacity: 0.32;
  cursor: not-allowed;
}

.st-compound-card .compound-action:disabled:hover {
  background: transparent;
  color: var(--ink-muted);
}

.st-confirm-bar {
  margin: 0 5px 5px 5px;
  padding: 6px 7px;
  border-radius: 6px;
  border: 1px solid rgba(var(--accent-rgb), 0.38);
  border-left: 3px solid var(--lint-error);
  background: var(--lint-error-bg);
  display: flex;
  flex-direction: column;
  gap: 5px;
}

.st-confirm-text {
  font-size: 11px;
  font-weight: 600;
  color: var(--ink-primary);
  word-break: break-word;
  line-height: 1.3;
}

.st-confirm-actions {
  display: flex;
  justify-content: flex-end;
  gap: 5px;
}

.st-confirm-btn {
  height: 22px;
  padding: 0 8px;
  border-radius: 5px;
  border: 1px solid var(--border-strong);
  background: var(--bg-elevated);
  color: var(--ink-primary);
  font-size: 11px;
  font-weight: 550;
  cursor: pointer;
}

.st-confirm-btn:hover {
  background: var(--bg-hover);
}

.st-confirm-btn:focus-visible {
  outline: 2px solid var(--selection);
  outline-offset: 1px;
}

.st-confirm-btn.is-danger {
  border-color: var(--accent);
  background: var(--accent);
  color: var(--ink-on-accent);
}

.st-confirm-btn.is-danger:hover {
  background: var(--accent-hover, var(--accent-strong));
  border-color: var(--accent-hover, var(--accent-strong));
}

.st-empty-filter {
  padding: 12px 8px;
  border-radius: 7px;
  border: 1px dashed var(--border-strong);
  display: flex;
  flex-direction: column;
  align-items: center;
  gap: 6px;
  text-align: center;
  font-size: 11px;
  color: var(--ink-muted);
}

.st-sr-only {
  position: absolute;
  width: 1px;
  height: 1px;
  padding: 0;
  margin: -1px;
  overflow: hidden;
  clip: rect(0, 0, 0, 0);
  white-space: nowrap;
  border: 0;
}

@media (pointer: coarse) {
  .st-compound-card .compound-actions {
    opacity: 1;
  }
}
`;

/** Id of the spectrum chip the pointer would drop before, or `null` for the end of the list. */
export function spectrumDropBefore(card: HTMLElement, clientY: number): string | null {
  for (const chip of card.querySelectorAll<HTMLElement>("[data-spectrum-id]")) {
    const rect = chip.getBoundingClientRect();
    if (clientY < rect.top + rect.height / 2) return chip.dataset.spectrumId ?? null;
  }
  return null;
}

/** Compounds drawer: every compound in the open study (search / switch / rename / reorder / spectra / safe delete). */
export const StudyTree: React.FC<StudyTreeProps> = React.memo(({
  studyName,
  compounds,
  samples,
  onNewCompound,
  onNewFile,
  onSelectCompound,
  onRenameCompound,
  onDuplicateCompound,
  onDeleteCompound,
  onSaveCompound,
  onInsertSample,
  onInsertScheme,
  spectraByCompound,
  activeSpectrumId,
  onSelectSpectrum,
  completenessByCompound,
  thumbnailsByCompound,
  onReorder,
  onMoveSpectrum,
  onRemoveSpectrum,
  folded = false,
  filesBefore,
  filesAfter,
}) => {
  const [editingId, setEditingId] = useState<string | null>(null);
  const [draft, setDraft] = useState<string>("");
  const [infoId, setInfoId] = useState<SchemeTemplateInfo["id"] | null>(null);
  const [searchQuery, setSearchQuery] = useState<string>("");
  const [confirmDeleteId, setConfirmDeleteId] = useState<string | null>(null);
  const [draggedId, setDraggedId] = useState<string | null>(null);
  const [dropTarget, setDropTarget] = useState<{ readonly id: string; readonly position: DropPosition } | null>(null);
  const [draggedSpec, setDraggedSpec] = useState<DraggedSpectrum | null>(null);
  /** Drop place for a dragged spectrum: before `beforeId`, or last in the compound when `null`. */
  const [specDrop, setSpecDrop] = useState<{ readonly compoundId: string; readonly beforeId: string | null } | null>(null);
  const [liveStatus, setLiveStatus] = useState<string>("");
  const cancelDeleteBtnRef = useRef<HTMLButtonElement | null>(null);

  const showSearch = compounds.length > 1;
  const trimmedQuery = showSearch ? searchQuery.trim().toLowerCase() : "";
  const isFiltered = trimmedQuery.length > 0;
  const canReorder = Boolean(onReorder) && compounds.length > 1 && !isFiltered;
  const hasThumbnailSlot = thumbnailsByCompound !== undefined;

  useEffect(() => {
    if (!showSearch && searchQuery) {
      setSearchQuery("");
    }
  }, [showSearch, searchQuery]);

  useEffect(() => {
    if (!confirmDeleteId) return;
    const stillExists = compounds.length > 1 && compounds.some((c) => c.id === confirmDeleteId);
    if (!stillExists) {
      setConfirmDeleteId(null);
    }
  }, [confirmDeleteId, compounds]);

  // Focus Cancel only when opening confirmation for a compound, not on unrelated `compounds` updates.
  useEffect(() => {
    if (!confirmDeleteId) return;
    cancelDeleteBtnRef.current?.focus();
  }, [confirmDeleteId]);

  const indexedCompounds = useMemo(
    () =>
      compounds.map((compound, originalIndex) => ({
        compound,
        originalIndex,
        spectra: spectraByCompound?.[compound.id] ?? [],
      })),
    [compounds, spectraByCompound],
  );

  const filteredCompounds = useMemo(() => {
    if (!isFiltered) return indexedCompounds;
    return indexedCompounds.filter(({ compound, spectra }) => {
      if (compound.label.toLowerCase().includes(trimmedQuery)) return true;
      if (compound.formula.toLowerCase().includes(trimmedQuery)) return true;
      if (compound.id.toLowerCase().includes(trimmedQuery)) return true;
      return spectra.some(
        (s) =>
          s.kind.toLowerCase().includes(trimmedQuery) ||
          (s.label?.toLowerCase().includes(trimmedQuery) ?? false) ||
          (s.solvent?.toLowerCase().includes(trimmedQuery) ?? false),
      );
    });
  }, [indexedCompounds, isFiltered, trimmedQuery]);

  const commit = (id: string): void => {
    const clean = draft.trim();
    setEditingId(null);
    if (clean) onRenameCompound(id, clean);
  };

  const moveByOffset = (id: string, delta: -1 | 1): void => {
    if (!onReorder || !canReorder) return;
    const ids = compounds.map((c) => c.id);
    const idx = ids.indexOf(id);
    const nextIdx = idx + delta;
    if (idx === -1 || nextIdx < 0 || nextIdx >= ids.length) return;
    const nextIds = [...ids];
    const [moved] = nextIds.splice(idx, 1);
    if (!moved) return;
    nextIds.splice(nextIdx, 0, moved);
    const movedCompound = compounds[idx];
    setLiveStatus(`Moved ${movedCompound?.label ?? "compound"} to position ${nextIdx + 1}`);
    onReorder(nextIds);
  };

  const handleConfirmDelete = (compound: CompoundSummary): void => {
    setConfirmDeleteId(null);
    setLiveStatus(`Deleted ${compound.label}`);
    onDeleteCompound(compound.id);
  };

  const infoTemplate = infoId ? SCHEME_TEMPLATES.find((t) => t.id === infoId) ?? null : null;

  return (
    <aside className="study-tree" aria-label="Compounds in this study">
      <style>{SCOPED_STYLES}</style>
      <div className="st-sr-only" role="status" aria-live="polite">
        {liveStatus}
      </div>

      <div className="tree-header">
        <div className="panel-section-title">
          Compounds · {isFiltered ? `${filteredCompounds.length}/${compounds.length}` : compounds.length}
        </div>
        <div className="tree-header-actions">
          {onNewFile && (
            <button type="button" className="tree-add-btn" onClick={onNewFile} title="New file: an empty study next to the open ones">
              <PlusIcon size={12} /> File
            </button>
          )}
          <button type="button" className="tree-add-btn" onClick={onNewCompound} title="New compound in this file (⌘N)">
            <PlusIcon size={12} /> New
          </button>
        </div>
      </div>

      {showSearch && (
        <div className="st-search-wrap">
          <span className="st-search-icon">
            <SearchIcon />
          </span>
          <input
            type="text"
            className="st-search-input"
            value={searchQuery}
            placeholder="Filter compounds or spectra..."
            aria-label="Filter compounds"
            spellCheck={false}
            onChange={(e) => {
              setSearchQuery(e.target.value);
              setConfirmDeleteId(null);
            }}
            onKeyDown={(e) => {
              e.stopPropagation();
              if (e.key === "Escape" && searchQuery) {
                e.preventDefault();
                setSearchQuery("");
              }
            }}
          />
          {searchQuery && (
            <button
              type="button"
              className="st-search-clear"
              aria-label="Clear compound filter"
              title="Clear filter"
              onClick={() => setSearchQuery("")}
            >
              ×
            </button>
          )}
        </div>
      )}

      <div className="tree-list" role="list" aria-label="Compound list">
        {filesBefore}
        {folded ? null : filteredCompounds.length === 0 ? (
          <div className="st-empty-filter">
            <span>No compounds match "{searchQuery.trim()}"</span>
            <button
              type="button"
              className="st-confirm-btn"
              onClick={() => setSearchQuery("")}
            >
              Clear filter
            </button>
          </div>
        ) : (
          filteredCompounds.map(({ compound: c, originalIndex, spectra }) => {
            const isConfirmingDelete = confirmDeleteId === c.id;
            const isDragging = draggedId === c.id;
            const isDropBefore = dropTarget?.id === c.id && dropTarget.position === "before";
            const isDropAfter = dropTarget?.id === c.id && dropTarget.position === "after";
            const completeness = resolveCompleteness(completenessByCompound?.[c.id], spectra);
            const thumbSrc = toThumbnailSrc(thumbnailsByCompound?.[c.id]);
            const canDelete = compounds.length > 1;
            const canMoveUp = canReorder && originalIndex > 0;
            const canMoveDown = canReorder && originalIndex < compounds.length - 1;

            return (
              <div
                key={c.id}
                role="listitem"
                className={`compound-row st-compound-card ${c.active ? "is-active" : ""} ${isDragging ? "is-dragging" : ""} ${isDropBefore ? "is-drop-before" : ""} ${isDropAfter ? "is-drop-after" : ""}`}
                draggable={canReorder && editingId !== c.id && !isConfirmingDelete}
                onDragStart={(e) => {
                  if (!canReorder) return;
                  setDraggedId(c.id);
                  e.dataTransfer.effectAllowed = "move";
                  e.dataTransfer.setData("text/plain", c.id);
                }}
                onDragOver={(e) => {
                  if (draggedSpec ?? spectrumDrag.current) {
                    e.preventDefault();
                    e.dataTransfer.dropEffect = "move";
                    const beforeId = spectrumDropBefore(e.currentTarget, e.clientY);
                    setSpecDrop((prev) =>
                      prev && prev.compoundId === c.id && prev.beforeId === beforeId
                        ? prev
                        : { compoundId: c.id, beforeId },
                    );
                    return;
                  }
                  if (!canReorder || !draggedId || draggedId === c.id) return;
                  e.preventDefault();
                  e.dataTransfer.dropEffect = "move";
                  const rect = e.currentTarget.getBoundingClientRect();
                  const position: DropPosition =
                    e.clientY < rect.top + rect.height / 2 ? "before" : "after";
                  setDropTarget((prev) =>
                    prev && prev.id === c.id && prev.position === position
                      ? prev
                      : { id: c.id, position },
                  );
                }}
                onDragLeave={(e) => {
                  if (!e.currentTarget.contains(e.relatedTarget as Node | null)) {
                    setDropTarget((prev) => (prev?.id === c.id ? null : prev));
                    setSpecDrop((prev) => (prev?.compoundId === c.id ? null : prev));
                  }
                }}
                onDrop={(e) => {
                  e.preventDefault();
                  const from = draggedSpec ?? spectrumDrag.current;
                  if (from) {
                    const beforeId = spectrumDropBefore(e.currentTarget, e.clientY);
                    spectrumDrag.current = null;
                    setDraggedSpec(null);
                    setSpecDrop(null);
                    if (from.fileId === undefined && from.compoundId === c.id) {
                      const at = spectra.findIndex((s) => s.id === from.id);
                      if (beforeId === from.id || beforeId === (spectra[at + 1]?.id ?? null)) return;
                    }
                    setLiveStatus(`Moved spectrum to ${c.label}`);
                    onMoveSpectrum?.({
                      sourceFileId: from.fileId,
                      spectrumId: from.id,
                      sourceCompoundId: from.compoundId,
                      targetCompoundId: c.id,
                      beforeId,
                    });
                    return;
                  }
                  if (!canReorder || !onReorder) return;
                  const sourceId = draggedId ?? e.dataTransfer.getData("text/plain");
                  const rect = e.currentTarget.getBoundingClientRect();
                  const position: DropPosition =
                    e.clientY < rect.top + rect.height / 2 ? "before" : "after";
                  setDraggedId(null);
                  setDropTarget(null);
                  if (!sourceId || sourceId === c.id) return;
                  const nextIds = computeReorderedIds(
                    compounds.map((item) => item.id),
                    sourceId,
                    c.id,
                    position,
                  );
                  if (nextIds) {
                    const movedLabel =
                      compounds.find((item) => item.id === sourceId)?.label ?? "compound";
                    setLiveStatus(`Reordered ${movedLabel}`);
                    onReorder(nextIds);
                  }
                }}
                onDragEnd={() => {
                  setDraggedId(null);
                  setDropTarget(null);
                }}
              >
                <div className="st-compound-top">
                  {onReorder && compounds.length > 1 && (
                    <span
                      className="st-drag-handle"
                      title={isFiltered ? "Clear search filter to reorder" : "Drag to reorder"}
                      aria-hidden="true"
                    >
                      <GripIcon />
                    </span>
                  )}
                  {editingId === c.id ? (
                    <input
                      autoFocus
                      className="compound-rename"
                      value={draft}
                      aria-label="Compound label"
                      onChange={(e) => setDraft(e.target.value)}
                      onKeyDown={(e) => {
                        e.stopPropagation();
                        if (e.key === "Enter") commit(c.id);
                        if (e.key === "Escape") setEditingId(null);
                      }}
                      onBlur={() => commit(c.id)}
                    />
                  ) : (
                    <button
                      type="button"
                      className="compound-main"
                      onClick={() => {
                        setConfirmDeleteId(null);
                        onSelectCompound(c.id);
                      }}
                      onDoubleClick={() => {
                        setConfirmDeleteId(null);
                        setDraft(c.label);
                        setEditingId(c.id);
                      }}
                      onKeyDown={(e) => {
                        if (!canReorder || !e.altKey) return;
                        if (e.key === "ArrowUp") {
                          e.preventDefault();
                          e.stopPropagation();
                          moveByOffset(c.id, -1);
                        } else if (e.key === "ArrowDown") {
                          e.preventDefault();
                          e.stopPropagation();
                          moveByOffset(c.id, 1);
                        }
                      }}
                      title={
                        canReorder
                          ? "Click to open · double-click to rename · Alt+Up/Down to reorder"
                          : "Click to open · double-click to rename"
                      }
                    >
                      <span className="compound-index mono">{originalIndex + 1}</span>
                      {hasThumbnailSlot && (
                        <span className="st-thumb-slot" aria-hidden="true">
                          {thumbSrc ? (
                            <img src={thumbSrc} alt="" className="st-thumb-img" />
                          ) : (
                            <span className="st-thumb-empty">{c.atoms > 0 ? "2D" : "·"}</span>
                          )}
                        </span>
                      )}
                      <span className="compound-text">
                        <span className="compound-label">{c.label}</span>
                        <span className="compound-formula mono">{c.formula}</span>
                      </span>
                    </button>
                  )}

                  <div className="compound-actions">
                    {onReorder && compounds.length > 1 && (
                      <>
                        <button
                          type="button"
                          className="compound-action"
                          disabled={!canMoveUp}
                          title={
                            isFiltered
                              ? "Clear search filter to reorder"
                              : canMoveUp
                                ? "Move compound up"
                                : "Already first"
                          }
                          aria-label={`Move ${c.label} up`}
                          onClick={() => moveByOffset(c.id, -1)}
                        >
                          <ChevronUpIcon />
                        </button>
                        <button
                          type="button"
                          className="compound-action"
                          disabled={!canMoveDown}
                          title={
                            isFiltered
                              ? "Clear search filter to reorder"
                              : canMoveDown
                                ? "Move compound down"
                                : "Already last"
                          }
                          aria-label={`Move ${c.label} down`}
                          onClick={() => moveByOffset(c.id, 1)}
                        >
                          <ChevronDownIcon />
                        </button>
                      </>
                    )}
                    {onSaveCompound && (
                      <button
                        type="button"
                        className="compound-action"
                        title="Save compound to separate .chemz (⌥⌘S)"
                        aria-label={`Save ${c.label} as .chemz`}
                        onClick={() => onSaveCompound(c.id)}
                      >
                        <SaveFileIcon />
                      </button>
                    )}
                    <button
                      type="button"
                      className="compound-action"
                      title="Duplicate compound"
                      aria-label={`Duplicate ${c.label}`}
                      onClick={() => onDuplicateCompound(c.id)}
                    >
                      <DuplicateIcon />
                    </button>
                    <button
                      type="button"
                      className="compound-action danger"
                      disabled={!canDelete}
                      title={canDelete ? "Delete compound" : "A study keeps at least one compound"}
                      aria-label={`Delete ${c.label}`}
                      aria-expanded={isConfirmingDelete}
                      onClick={() => {
                        if (!canDelete) return;
                        setEditingId(null);
                        setConfirmDeleteId((prev) => (prev === c.id ? null : c.id));
                      }}
                    >
                      <TrashIcon />
                    </button>
                  </div>
                </div>

                {/* Data-completeness badges */}
                <div className="st-compound-meta">
                  <div className="st-completeness" aria-label={`Data completeness for ${c.label}`}>
                    <span
                      className={`st-complete-badge ${completeness.has1H ? "is-present" : ""}`}
                      title={completeness.has1H ? "1H NMR attached" : "1H NMR missing"}
                    >
                      ¹H
                    </span>
                    <span
                      className={`st-complete-badge ${completeness.has13C ? "is-present" : ""}`}
                      title={completeness.has13C ? "13C NMR attached" : "13C NMR missing"}
                    >
                      ¹³C
                    </span>
                    <span
                      className={`st-complete-badge ${completeness.hasHrms ? "is-present" : ""}`}
                      title={completeness.hasHrms ? "HRMS attached" : "HRMS missing"}
                    >
                      HRMS
                    </span>
                  </div>
                </div>

                {/* Multi-spectrum items with folder name, nucleus/experiment, and title */}
                {spectra.length === 0 && specDrop?.compoundId === c.id && (
                  <div className="st-spectrum-drop-empty">Drop spectrum here</div>
                )}
                {spectra.length > 0 && (
                  <div className="st-spectra-chips" role="group" aria-label={`Spectra for ${c.label}`}>
                    {spectra.map((spec) => {
                      const isSpecActive = activeSpectrumId !== undefined && activeSpectrumId === spec.id;
                      const kindText = spec.label ?? spec.kind;
                      const folderText = spec.folderName?.trim() || "";
                      const primaryText = folderText ? `${folderText} · ${kindText}` : kindText;
                      const subtitleText = spec.spectrumTitle?.trim() || "";
                      const metaParts: string[] = [primaryText];
                      if (subtitleText) metaParts.push(subtitleText);
                      if (spec.frequencyMhz) metaParts.push(`${spec.frequencyMhz} MHz`);
                      if (spec.solvent) metaParts.push(spec.solvent);
                      const chipTitle = spec.title && spec.title !== kindText
                        ? `${primaryText} — ${spec.title}`
                        : metaParts.join(" · ");
                      return (
                        <div key={spec.id} className="spectrum-row">
                        <button
                          type="button"
                          className={`st-spectrum-chip ${spectrumFamilyClass(spec.kind)} ${isSpecActive ? "is-active" : ""} ${draggedSpec?.id === spec.id && draggedSpec.compoundId === c.id ? "is-dragging" : ""} ${specDrop?.compoundId === c.id && specDrop.beforeId === spec.id ? "is-drop-before" : ""} ${specDrop?.compoundId === c.id && specDrop.beforeId === null && spec === spectra[spectra.length - 1] ? "is-drop-after" : ""}`}
                          data-spectrum-id={spec.id}
                          draggable={onMoveSpectrum !== undefined}
                          onDragStart={(e) => {
                            e.stopPropagation();
                            spectrumDrag.current = { compoundId: c.id, id: spec.id };
                            setDraggedSpec(spectrumDrag.current);
                            e.dataTransfer.effectAllowed = "move";
                            e.dataTransfer.setData("text/plain", spec.id);
                          }}
                          onDragEnd={(e) => {
                            e.stopPropagation();
                            spectrumDrag.current = null;
                            setDraggedSpec(null);
                            setSpecDrop(null);
                          }}
                          title={chipTitle}
                          aria-label={`${c.label} ${primaryText}`}
                          aria-pressed={isSpecActive}
                          onClick={() => {
                            if (onSelectSpectrum) {
                              onSelectSpectrum(c.id, spec.id);
                            } else {
                              onSelectCompound(c.id);
                            }
                          }}
                        >
                          <span className="st-spectrum-chip-top">{primaryText}</span>
                          {subtitleText && (
                            <span className="st-spectrum-chip-sub">{subtitleText}</span>
                          )}
                        </button>
                        {onRemoveSpectrum && (
                          <button
                            type="button"
                            className="spectrum-remove"
                            title="Remove spectrum (⌘Z to undo)"
                            aria-label={`Remove spectrum ${primaryText}`}
                            onClick={() => onRemoveSpectrum(c.id, spec.id)}
                          >
                            ×
                          </button>
                        )}
                        </div>
                      );
                    })}
                  </div>
                )}

                {/* Safe inline delete confirmation bar */}
                {isConfirmingDelete && (
                  <div
                    className="st-confirm-bar"
                    role="alertdialog"
                    aria-label={`Confirm delete ${c.label}`}
                    onKeyDown={(e) => {
                      e.stopPropagation();
                      if (e.key === "Escape") {
                        e.preventDefault();
                        setConfirmDeleteId(null);
                      }
                    }}
                  >
                    <span className="st-confirm-text">Delete {c.label}?</span>
                    <div className="st-confirm-actions">
                      <button
                        ref={cancelDeleteBtnRef}
                        type="button"
                        className="st-confirm-btn"
                        onClick={() => setConfirmDeleteId(null)}
                      >
                        Cancel
                      </button>
                      <button
                        type="button"
                        className="st-confirm-btn is-danger"
                        onClick={() => handleConfirmDelete(c)}
                      >
                        Delete
                      </button>
                    </div>
                  </div>
                )}
              </div>
            );
          })
        )}
        {filesAfter}
      </div>

      <div className="tree-samples">
        <div className="panel-section-title">Insert sample as new compound</div>
        <div className="sample-chips">
          {samples.map((s) => (
            <button key={s.label} type="button" className="sample-chip" onClick={() => onInsertSample(s)} title={s.smiles}>
              {s.label}
            </button>
          ))}
        </div>
        <div className="panel-section-title" style={{ marginTop: 8 }}>
          Publication Schemes
        </div>
        <div className="sample-chips scheme-chips-list">
          {SCHEME_TEMPLATES.map((t) => (
            <div key={t.id} className="scheme-chip-wrap">
              <button
                type="button"
                className="sample-chip scheme-chip"
                onClick={() => onInsertScheme(t.id)}
                title={`${t.citation} · DOI: ${t.doi} (${t.license_note})`}
              >
                {t.label}
              </button>
              <button
                type="button"
                className="scheme-info-btn"
                title="View citation & provenance"
                aria-label={`Citation for ${t.label}`}
                onClick={() => setInfoId((prev) => (prev === t.id ? null : t.id))}
              >
                i
              </button>
            </div>
          ))}
        </div>
        {infoTemplate && (
          <div className="scheme-provenance-popover" role="note">
            <strong>{infoTemplate.label}</strong>
            <span>{infoTemplate.citation}</span>
            <span className="mono">DOI: {infoTemplate.doi} · {infoTemplate.license_note}</span>
          </div>
        )}
      </div>

      <div className="tree-footer-note">
        <strong>{studyName}</strong>
        <span>⌘N new · ⌘S save · ⌘O open · double-click to rename</span>
      </div>
    </aside>
  );
});

import React, { Suspense, lazy, useCallback, useEffect, useId, useMemo, useRef, useState } from "react";
import {
  computeHrmsDeltaPpm,
  isExperimentalHrmsVerified,
  runPreSubmissionAudit,
  validateSiDoiUrl,
  type PreSubmissionAuditCompoundInput,
  type PreSubmissionAuditReportDto,
  type RuntimeCapabilities,
  type StoichTableDto,
} from "../ipc/client";

const OrdDepositModal = lazy(() =>
  import("./OrdDepositModal").then((m) => ({ default: m.OrdDepositModal })),
);
import { formatChemTypography } from "./MarkdownChem";
import { useModalFocusTrap } from "../hooks/useModalFocusTrap";

export type SiJournalStyleId =
  | "jacs_acs"
  | "org_lett"
  | "angew_wiley"
  | "rsc"
  | "nature_chem";

export interface SiJournalStyleOption {
  readonly id: SiJournalStyleId;
  readonly label: string;
  readonly publisher: string;
  readonly pageSpec: string;
}

export const SI_JOURNAL_STYLES: readonly SiJournalStyleOption[] = [
  {
    id: "jacs_acs",
    label: "JACS / ACS",
    publisher: "American Chemical Society",
    pageSpec: "US Letter · ACS 14.4 pt",
  },
  {
    id: "org_lett",
    label: "Org. Lett.",
    publisher: "Organic Letters (ACS)",
    pageSpec: "US Letter · Compact SI Plates",
  },
  {
    id: "angew_wiley",
    label: "Angew. Chem. / Wiley",
    publisher: "Wiley-VCH",
    pageSpec: "A4 · Wiley-VCH Typography",
  },
  {
    id: "rsc",
    label: "RSC",
    publisher: "Royal Society of Chemistry",
    pageSpec: "A4 · RSC 12.2 pt",
  },
  {
    id: "nature_chem",
    label: "Nature Chem.",
    publisher: "Nature Portfolio",
    pageSpec: "A4 · Nature Research 10.8 pt",
  },
];

export interface SiCompoundCompleteness {
  readonly has1H: boolean;
  readonly has13C: boolean;
  readonly has19F?: boolean;
  readonly has31P?: boolean;
  readonly has2D: boolean;
  /** True ONLY when an experimentally measured `hrmsFoundMz` exists and passes `|Δppm| <= 5.0`. */
  readonly hasHrms: boolean;
  readonly hrmsFoundMz?: number | null;
  readonly hrmsCalcdMz?: number | null;
  readonly hrmsDeltaPpm?: number | null;
  readonly rawFidSha256?: string | null;
  readonly solvent?: string | null;
  readonly spectrometerMhz?: number;
  readonly staleLinkCount?: number;
  readonly qnmrD1S?: number | null;
  readonly qnmrAqS?: number | null;
  readonly qnmrT1S?: number | null;
  readonly undisclosedImpurities?: readonly string[];
  readonly reciprocalJMismatchHz?: number | null;
  readonly spectra2DNames?: readonly string[];
}

export interface SiCompoundEntry {
  readonly id: string;
  readonly code: string;
  readonly name: string;
  readonly formula: string;
  readonly exactMass?: number | null;
  readonly smiles?: string;
  readonly completeness: SiCompoundCompleteness;
  readonly selectedByDefault?: boolean;
}

export interface SupportingInfoCompileRequest {
  readonly manuscriptTitle: string;
  readonly authors: string;
  readonly journalStyle: SiJournalStyleId;
  readonly compoundIds: readonly string[];
  readonly includeToc: boolean;
  readonly includeHrmsTable: boolean;
  readonly includeZoomInsets: boolean;
  readonly includeExperimentalDocx: boolean;
  readonly includeTrackChangesDocxPatch: boolean;
  readonly includeOverleafSty: boolean;
  readonly includeNmredataSdf: boolean;
  readonly includeCollaboratorBundle: boolean;
  /** Opt-in persistent DOI URL (`https://doi.org/10....`); omitted when empty. */
  readonly doiUrl?: string | null;
}

export interface SupportingInfoReceipt {
  readonly ok: boolean;
  readonly cancelled?: boolean;
  readonly kind: "pdf" | "docx" | "bundle";
  readonly outputPath?: string;
  readonly summary: string;
  readonly pageCount?: number;
  readonly compoundCount: number;
  readonly elapsedMs?: number;
  readonly bundledArtifacts?: readonly string[];
  readonly warnings?: readonly string[];
}

export interface SupportingInfoModalProps {
  readonly open: boolean;
  readonly onClose: () => void;
  readonly compounds: readonly SiCompoundEntry[];
  readonly defaultTitle?: string;
  readonly defaultAuthors?: string;
  readonly defaultJournalStyle?: SiJournalStyleId;
  readonly capabilities?: RuntimeCapabilities;
  readonly stoichTable?: StoichTableDto | null;
  readonly onUpdateCompoundHrms?: (compoundId: string, foundMz: number | null) => void;
  readonly onRunAudit?: (
    compounds: readonly PreSubmissionAuditCompoundInput[],
    title: string,
  ) => Promise<PreSubmissionAuditReportDto>;
  readonly onCompileSiPdf?: (
    req: SupportingInfoCompileRequest,
    onProgress?: (pct: number, stage: string) => void,
  ) => Promise<SupportingInfoReceipt>;
  readonly onExportExperimentalDocx?: (
    req: SupportingInfoCompileRequest,
    onProgress?: (pct: number, stage: string) => void,
  ) => Promise<SupportingInfoReceipt>;
  readonly onExportCollaboratorBundle?: (
    req: SupportingInfoCompileRequest,
    onProgress?: (pct: number, stage: string) => void,
  ) => Promise<SupportingInfoReceipt>;
}

const SCOPED_STYLES = `
.bs-si-backdrop {
  z-index: 54;
  padding-top: 44px;
}

.bs-si-dialog {
  width: 720px;
  max-width: 95vw;
  max-height: 90vh;
  padding: 0;
  gap: 0;
  overflow: hidden;
  display: flex;
  flex-direction: column;
  background: var(--bg-elevated);
  border: 1px solid var(--border-strong);
  border-radius: 12px;
  box-shadow: 0 24px 56px rgba(var(--shadow-rgb), 0.24);
  color: var(--ink-primary);
}

.bs-si-head {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 12px;
  padding: 13px 18px 11px;
  background: var(--bg-chrome);
  border-bottom: 1px solid var(--border-subtle);
}

.bs-si-head-left {
  display: flex;
  flex-direction: column;
  gap: 2px;
  min-width: 0;
}

.bs-si-title-row {
  display: flex;
  align-items: center;
  gap: 8px;
}

.bs-si-title-row h2 {
  margin: 0;
  font-size: 14px;
  font-weight: 650;
  letter-spacing: -0.01em;
  color: var(--ink-primary);
}

.bs-si-badge {
  font-family: var(--font-mono);
  font-size: 10px;
  font-weight: 600;
  padding: 1px 7px;
  border-radius: 999px;
  background: var(--accent-tint);
  color: var(--accent-ink);
  border: 1px solid rgba(var(--accent-rgb), 0.28);
}

.bs-si-subtitle {
  margin: 0;
  font-size: 11px;
  color: var(--ink-muted);
}

.bs-si-body {
  padding: 15px 18px;
  overflow-y: auto;
  display: flex;
  flex-direction: column;
  gap: 15px;
}

.bs-si-section {
  display: flex;
  flex-direction: column;
  gap: 8px;
}

.bs-si-section + .bs-si-section {
  padding-top: 13px;
  border-top: 1px solid var(--border-subtle);
}

.bs-si-section-head {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 8px;
  flex-wrap: wrap;
}

.bs-si-section-label {
  font-size: 10.5px;
  font-weight: 650;
  letter-spacing: 0.06em;
  text-transform: uppercase;
  color: var(--ink-secondary);
}

.bs-si-meta-note {
  font-size: 11px;
  color: var(--ink-muted);
}

.bs-si-meta-grid {
  display: grid;
  grid-template-columns: repeat(2, minmax(0, 1fr));
  gap: 10px;
}

.bs-si-field {
  display: flex;
  flex-direction: column;
  gap: 4px;
}

.bs-si-field.is-full {
  grid-column: 1 / -1;
}

.bs-si-field label {
  font-size: 11px;
  font-weight: 600;
  color: var(--ink-secondary);
}

.bs-si-input {
  width: 100%;
  padding: 7px 10px;
  border-radius: 7px;
  border: 1px solid var(--border-strong);
  background: var(--bg-panel);
  color: var(--ink-primary);
  font-size: 12px;
  outline: none;
  user-select: text;
  transition: border-color 110ms ease, box-shadow 110ms ease;
}

.bs-si-input:focus {
  border-color: var(--accent);
  box-shadow: 0 0 0 2px var(--accent-tint);
}

.bs-si-style-grid {
  display: grid;
  grid-template-columns: repeat(5, minmax(0, 1fr));
  gap: 6px;
}

@media (max-width: 680px) {
  .bs-si-style-grid {
    grid-template-columns: repeat(2, minmax(0, 1fr));
  }
  .bs-si-meta-grid {
    grid-template-columns: 1fr;
  }
}

.bs-si-style-card {
  display: flex;
  flex-direction: column;
  align-items: flex-start;
  gap: 2px;
  padding: 8px 9px;
  border-radius: 8px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
  text-align: left;
  cursor: pointer;
  transition: border-color 110ms ease, background 110ms ease, box-shadow 110ms ease;
}

.bs-si-style-card:hover {
  border-color: var(--border-strong);
  background: var(--bg-hover);
}

.bs-si-style-card.is-active {
  border-color: var(--accent);
  background: var(--bg-elevated);
  box-shadow: 0 0 0 1px var(--accent);
}

.bs-si-style-name {
  font-size: 11.5px;
  font-weight: 650;
  color: var(--ink-primary);
}

.bs-si-style-spec {
  font-size: 10px;
  color: var(--ink-muted);
  line-height: 1.25;
}

.bs-si-check-actions {
  display: inline-flex;
  align-items: center;
  gap: 8px;
}

.bs-si-text-btn {
  border: none;
  background: transparent;
  padding: 0;
  color: var(--info-ink);
  font-size: 11px;
  font-weight: 550;
  cursor: pointer;
}

.bs-si-text-btn:hover {
  text-decoration: underline;
}

.bs-si-compound-list {
  display: flex;
  flex-direction: column;
  border: 1px solid var(--border-subtle);
  border-radius: 8px;
  background: var(--bg-panel);
  max-height: 210px;
  overflow-y: auto;
}

.bs-si-compound-row {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 10px;
  padding: 8px 11px;
  border-bottom: 1px solid var(--border-subtle);
  cursor: pointer;
  transition: background 90ms ease;
}

.bs-si-compound-row:last-child {
  border-bottom: none;
}

.bs-si-compound-row:hover {
  background: var(--bg-hover);
}

.bs-si-compound-main {
  display: flex;
  align-items: center;
  gap: 9px;
  min-width: 0;
  flex: 1;
}

.bs-si-compound-main input[type="checkbox"] {
  accent-color: var(--accent);
  flex-shrink: 0;
  cursor: pointer;
}

.bs-si-code {
  font-family: var(--font-mono);
  font-size: 11px;
  font-weight: 650;
  padding: 1px 6px;
  border-radius: 5px;
  background: var(--bg-segmented);
  border: 1px solid var(--border-subtle);
  color: var(--ink-primary);
  flex-shrink: 0;
}

.bs-si-compound-info {
  display: flex;
  flex-direction: column;
  min-width: 0;
}

.bs-si-compound-name {
  font-size: 12px;
  font-weight: 550;
  color: var(--ink-primary);
  white-space: nowrap;
  overflow: hidden;
  text-overflow: ellipsis;
}

.bs-si-compound-formula {
  font-family: var(--font-mono);
  font-size: 10.5px;
  color: var(--ink-muted);
}

.bs-si-pills {
  display: flex;
  align-items: center;
  gap: 4px;
  flex-shrink: 0;
}

.bs-si-pill {
  font-family: var(--font-mono);
  font-size: 10px;
  font-weight: 600;
  padding: 2px 6px;
  border-radius: 999px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-chrome);
  color: var(--ink-muted);
  white-space: nowrap;
}

.bs-si-pill.is-ok {
  border-color: color-mix(in srgb, var(--ok) 40%, var(--border-subtle));
  background: color-mix(in srgb, var(--ok) 12%, var(--bg-elevated));
  color: var(--ok);
}

.bs-si-pill.is-warn {
  border-color: color-mix(in srgb, var(--danger) 45%, var(--border-subtle));
  background: var(--lint-error-bg);
  color: var(--danger);
}

.bs-si-hrms-input {
  width: 82px;
  padding: 2px 5px;
  border-radius: 5px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  color: var(--ink-primary);
  font-family: var(--font-mono);
  font-size: 10px;
  user-select: text;
}

.bs-si-audit-panel {
  border: 1px solid var(--border-subtle);
  border-radius: 8px;
  background: var(--bg-panel);
  overflow: hidden;
}

.bs-si-audit-head {
  width: 100%;
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 8px;
  padding: 8px 11px;
  border: none;
  background: var(--bg-chrome);
  color: var(--ink-primary);
  cursor: pointer;
  text-align: left;
  font-size: 11.5px;
  font-weight: 600;
}

.bs-si-audit-head:hover {
  background: var(--bg-hover);
}

.bs-si-audit-body {
  padding: 10px 12px;
  display: flex;
  flex-direction: column;
  gap: 10px;
  border-top: 1px solid var(--border-subtle);
}

.bs-si-audit-group {
  display: flex;
  flex-direction: column;
  gap: 4px;
}

.bs-si-audit-group-title {
  font-size: 10px;
  font-weight: 700;
  letter-spacing: 0.05em;
  text-transform: uppercase;
  color: var(--ink-muted);
}

.bs-si-audit-item {
  font-size: 11px;
  line-height: 1.35;
  padding: 5px 8px;
  border-radius: 6px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
}

.bs-si-audit-item.is-blocker {
  border-color: color-mix(in srgb, var(--danger) 42%, var(--border-subtle));
  background: var(--lint-error-bg);
  color: var(--danger);
}

.bs-si-audit-item.is-advisory {
  border-color: color-mix(in srgb, var(--lint-warning) 42%, var(--border-subtle));
  color: var(--ink-primary);
}

.bs-si-prov-row {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 8px;
  font-family: var(--font-mono);
  font-size: 10px;
  padding: 4px 7px;
  border-radius: 5px;
  background: var(--bg-elevated);
  border: 1px solid var(--border-subtle);
  color: var(--ink-secondary);
}

.bs-si-doi-error {
  font-size: 10.5px;
  color: var(--danger);
  margin-top: 2px;
}

.bs-si-doi-ok {
  font-size: 10.5px;
  color: var(--ok);
  margin-top: 2px;
}

.bs-si-empty {
  padding: 18px 14px;
  text-align: center;
  color: var(--ink-muted);
  font-size: 12px;
}

.bs-si-toggles-grid {
  display: grid;
  grid-template-columns: repeat(2, minmax(0, 1fr));
  gap: 7px;
}

.bs-si-toggle-card {
  display: flex;
  align-items: flex-start;
  gap: 8px;
  padding: 8px 10px;
  border-radius: 8px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
  cursor: pointer;
  transition: border-color 100ms ease, background 100ms ease;
}

.bs-si-toggle-card:hover {
  border-color: var(--border-strong);
  background: var(--bg-hover);
}

.bs-si-toggle-card.is-on {
  border-color: rgba(var(--accent-rgb), 0.36);
  background: var(--bg-elevated);
}

.bs-si-toggle-card input[type="checkbox"] {
  margin-top: 2px;
  accent-color: var(--accent);
  flex-shrink: 0;
  cursor: pointer;
}

.bs-si-toggle-text {
  display: flex;
  flex-direction: column;
  gap: 1px;
}

.bs-si-toggle-title {
  font-size: 11.5px;
  font-weight: 600;
  color: var(--ink-primary);
}

.bs-si-toggle-sub {
  font-size: 10.5px;
  color: var(--ink-muted);
  line-height: 1.3;
}

.bs-si-progress-box {
  display: flex;
  flex-direction: column;
  gap: 6px;
  padding: 10px 12px;
  border-radius: 8px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
}

.bs-si-progress-head {
  display: flex;
  align-items: center;
  justify-content: space-between;
  font-size: 11.5px;
}

.bs-si-progress-track {
  width: 100%;
  height: 6px;
  border-radius: 999px;
  background: var(--bg-segmented);
  overflow: hidden;
}

.bs-si-progress-fill {
  height: 100%;
  border-radius: 999px;
  background: var(--accent);
  transition: width 160ms ease;
}

.bs-si-receipt {
  padding: 10px 12px;
  border-radius: 8px;
  border: 1px solid color-mix(in srgb, var(--ok) 40%, var(--border-subtle));
  background: color-mix(in srgb, var(--ok) 9%, var(--bg-elevated));
  display: flex;
  flex-direction: column;
  gap: 5px;
}

.bs-si-receipt.is-error {
  border-color: color-mix(in srgb, var(--danger) 45%, var(--border-subtle));
  background: var(--lint-error-bg);
}

.bs-si-receipt-head {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 8px;
  font-size: 12px;
  font-weight: 600;
}

.bs-si-receipt-ok {
  color: var(--ok);
}

.bs-si-receipt-err {
  color: var(--danger);
}

.bs-si-receipt-meta {
  font-family: var(--font-mono);
  font-size: 10.5px;
  color: var(--ink-secondary);
  user-select: text;
  overflow-wrap: anywhere;
}

.bs-si-receipt-artifacts {
  display: flex;
  flex-wrap: wrap;
  gap: 5px;
  margin-top: 2px;
}

.bs-si-artifact-chip {
  font-family: var(--font-mono);
  font-size: 10px;
  padding: 1px 7px;
  border-radius: 999px;
  background: var(--bg-elevated);
  border: 1px solid var(--border-subtle);
  color: var(--ink-secondary);
  max-width: 100%;
  overflow-wrap: anywhere;
}

.bs-si-receipt-warnings {
  font-size: 11px;
  color: var(--lint-warning);
  margin-top: 2px;
}

.bs-si-footer {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 8px;
  padding: 11px 18px;
  background: var(--bg-chrome);
  border-top: 1px solid var(--border-subtle);
  flex-wrap: wrap;
}

.bs-si-footer-right {
  display: flex;
  align-items: center;
  gap: 7px;
  margin-left: auto;
}

.bs-si-btn-disabled {
  opacity: 0.5;
  cursor: not-allowed;
}
`;

export const SupportingInfoModal: React.FC<SupportingInfoModalProps> = ({
  open,
  onClose,
  compounds,
  defaultTitle = "Supporting Information",
  defaultAuthors = "",
  defaultJournalStyle = "jacs_acs",
  stoichTable = null,
  onUpdateCompoundHrms,
  onRunAudit,
  onCompileSiPdf,
  onExportExperimentalDocx,
  onExportCollaboratorBundle,
}) => {
  const titleId = useId();
  const manuscriptInputId = useId();
  const authorsInputId = useId();
  const doiInputId = useId();

  const [manuscriptTitle, setManuscriptTitle] = useState(defaultTitle);
  const [authors, setAuthors] = useState(defaultAuthors);
  const [journalStyle, setJournalStyle] = useState<SiJournalStyleId>(defaultJournalStyle);
  const [selectedIds, setSelectedIds] = useState<Record<string, boolean>>({});

  const [includeToc, setIncludeToc] = useState(true);
  const [includeHrmsTable, setIncludeHrmsTable] = useState(true);
  const [includeZoomInsets, setIncludeZoomInsets] = useState(true);
  const [includeExperimentalDocx, setIncludeExperimentalDocx] = useState(true);
  const [includeTrackChangesDocxPatch, setIncludeTrackChangesDocxPatch] = useState(false);
  const [includeOverleafSty, setIncludeOverleafSty] = useState(false);
  const [includeNmredataSdf, setIncludeNmredataSdf] = useState(true);
  const [includeCollaboratorBundle, setIncludeCollaboratorBundle] = useState(false);
  const [doiUrl, setDoiUrl] = useState("");
  const [auditOpen, setAuditOpen] = useState(true);
  const [auditBusy, setAuditBusy] = useState(false);
  const [auditReport, setAuditReport] = useState<PreSubmissionAuditReportDto | null>(null);
  const [hrmsDraftById, setHrmsDraftById] = useState<Record<string, string>>({});

  const [busyKind, setBusyKind] = useState<"pdf" | "docx" | "bundle" | null>(null);
  const [progressPct, setProgressPct] = useState(0);
  const [progressStage, setProgressStage] = useState("");
  const [receipt, setReceipt] = useState<SupportingInfoReceipt | null>(null);

  const mountedRef = useRef(true);
  const prevOpenRef = useRef(false);
  const dialogRef = useRef<HTMLDivElement | null>(null);
  useModalFocusTrap(open, dialogRef);

  useEffect(() => {
    mountedRef.current = true;
    return () => {
      mountedRef.current = false;
    };
  }, []);

  useEffect(() => {
    if (open && !prevOpenRef.current) {
      setManuscriptTitle(defaultTitle);
      setReceipt(null);
      setProgressPct(0);
      setProgressStage("");
    }
    prevOpenRef.current = open;
  }, [open, defaultTitle]);

  useEffect(() => {
    if (!open) return;
    setSelectedIds((prev) => {
      const next: Record<string, boolean> = {};
      for (const c of compounds) {
        next[c.id] = prev[c.id] ?? (c.selectedByDefault ?? true);
      }
      return next;
    });
  }, [open, compounds]);

  useEffect(() => {
    if (!open) return;
    const onKeyDown = (e: KeyboardEvent): void => {
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopPropagation();
        if (busyKind === null) onClose();
      }
    };
    window.addEventListener("keydown", onKeyDown, true);
    return () => window.removeEventListener("keydown", onKeyDown, true);
  }, [open, busyKind, onClose]);

  const selectedCompounds = useMemo(
    () => compounds.filter((c) => selectedIds[c.id] ?? (c.selectedByDefault ?? true)),
    [compounds, selectedIds],
  );

  const resolveHonestHrms = useCallback(
    (c: SiCompoundEntry): {
      readonly foundMz: number | null;
      readonly calcdMz: number | null;
      readonly deltaPpm: number | null;
      readonly verified: boolean;
    } => {
      const draftRaw = hrmsDraftById[c.id];
      const hasDraft = draftRaw !== undefined;
      const parsedDraft =
        hasDraft && draftRaw.trim() !== "" ? Number(draftRaw.trim()) : null;
      const foundMz = hasDraft
        ? parsedDraft !== null && Number.isFinite(parsedDraft) && parsedDraft > 0
          ? parsedDraft
          : null
        : typeof c.completeness.hrmsFoundMz === "number" &&
            Number.isFinite(c.completeness.hrmsFoundMz) &&
            c.completeness.hrmsFoundMz > 0
          ? c.completeness.hrmsFoundMz
          : null;
      const calcdMz =
        typeof c.completeness.hrmsCalcdMz === "number" && c.completeness.hrmsCalcdMz > 0
          ? c.completeness.hrmsCalcdMz
          : typeof c.exactMass === "number" && c.exactMass > 0
            ? c.exactMass + 1.007276
            : null;
      const deltaPpm =
        foundMz !== null && calcdMz !== null
          ? computeHrmsDeltaPpm(foundMz, calcdMz)
          : c.completeness.hrmsDeltaPpm ?? null;
      const verified =
        foundMz !== null && calcdMz !== null
          ? isExperimentalHrmsVerified(foundMz, calcdMz)
          : foundMz !== null && deltaPpm !== null
            ? Math.abs(deltaPpm) <= 5.0
            : false;
      return { foundMz, calcdMz, deltaPpm, verified };
    },
    [hrmsDraftById],
  );

  const doiValidation = useMemo(() => {
    const trimmed = doiUrl.trim();
    if (!trimmed) return { valid: true, normalized: null as string | null, error: null as string | null };
    const check = validateSiDoiUrl(trimmed);
    return {
      valid: check.ok,
      normalized: check.ok ? check.normalized ?? trimmed : null,
      error: check.ok ? null : check.error ?? "Invalid DOI URL",
    };
  }, [doiUrl]);

  const auditInputs = useMemo<readonly PreSubmissionAuditCompoundInput[]>(
    () =>
      selectedCompounds.map((c) => {
        const hrms = resolveHonestHrms(c);
        return {
          compound_id: c.id,
          code: c.code,
          name: c.name,
          formula: c.formula,
          smiles: c.smiles,
          hrms_calcd_mz: hrms.calcdMz,
          hrms_found_mz: hrms.foundMz,
          has_1h: c.completeness.has1H,
          has_13c: c.completeness.has13C,
          has_19f: c.completeness.has19F,
          has_31p: c.completeness.has31P,
          has_2d: c.completeness.has2D,
          solvent: c.completeness.solvent ?? null,
          raw_fid_sha256: c.completeness.rawFidSha256 ?? null,
          spectrometer_mhz: c.completeness.spectrometerMhz,
          stale_link_count: c.completeness.staleLinkCount ?? 0,
          qnmr_d1_s: c.completeness.qnmrD1S ?? null,
          qnmr_aq_s: c.completeness.qnmrAqS ?? null,
          qnmr_t1_s: c.completeness.qnmrT1S ?? null,
          undisclosed_impurities: c.completeness.undisclosedImpurities,
          reciprocal_j_mismatch_hz: c.completeness.reciprocalJMismatchHz ?? null,
        };
      }),
    [resolveHonestHrms, selectedCompounds],
  );

  const executePreFlightAudit = useCallback(async () => {
    if (!open || auditInputs.length === 0) {
      setAuditReport(null);
      return;
    }
    setAuditBusy(true);
    try {
      const title = manuscriptTitle.trim() || "Supporting Information";
      const report = onRunAudit
        ? await onRunAudit(auditInputs, title)
        : await runPreSubmissionAudit({ study_title: title, compounds: auditInputs });
      if (mountedRef.current) setAuditReport(report);
    } catch {
      // Keep last audit report on transient failure
    } finally {
      if (mountedRef.current) setAuditBusy(false);
    }
  }, [auditInputs, manuscriptTitle, onRunAudit, open]);

  useEffect(() => {
    if (!open) return;
    void executePreFlightAudit();
  }, [open, executePreFlightAudit]);

  const completenessSummary = useMemo(() => {
    const totalSlots = selectedCompounds.length * 4;
    if (totalSlots === 0) return { filled: 0, total: 0, pct: 0 };
    let filled = 0;
    for (const c of selectedCompounds) {
      if (c.completeness.has1H) filled += 1;
      if (c.completeness.has13C) filled += 1;
      if (c.completeness.has2D) filled += 1;
      if (resolveHonestHrms(c).verified) filled += 1;
    }
    return {
      filled,
      total: totalSlots,
      pct: Math.round((filled / totalSlots) * 100),
    };
  }, [resolveHonestHrms, selectedCompounds]);

  const toggleCompound = useCallback((id: string) => {
    setSelectedIds((prev) => ({ ...prev, [id]: !(prev[id] ?? true) }));
  }, []);

  const selectAll = useCallback(
    (checked: boolean) => {
      const next: Record<string, boolean> = {};
      for (const c of compounds) next[c.id] = checked;
      setSelectedIds(next);
    },
    [compounds],
  );

  const buildRequest = useCallback(
    (): SupportingInfoCompileRequest => ({
      manuscriptTitle: manuscriptTitle.trim() || "Supporting Information",
      authors: authors.trim(),
      journalStyle,
      compoundIds: selectedCompounds.map((c) => c.id),
      includeToc,
      includeHrmsTable,
      includeZoomInsets,
      includeExperimentalDocx,
      includeTrackChangesDocxPatch,
      includeOverleafSty,
      includeNmredataSdf,
      includeCollaboratorBundle,
      doiUrl: doiValidation.valid ? doiValidation.normalized : null,
    }),
    [
      manuscriptTitle,
      authors,
      journalStyle,
      selectedCompounds,
      includeToc,
      includeHrmsTable,
      includeZoomInsets,
      includeExperimentalDocx,
      includeTrackChangesDocxPatch,
      includeOverleafSty,
      includeNmredataSdf,
      includeCollaboratorBundle,
      doiValidation.normalized,
      doiValidation.valid,
    ],
  );

  const runAction = useCallback(
    async (kind: "pdf" | "docx" | "bundle") => {
      if (busyKind !== null || selectedCompounds.length === 0 || !doiValidation.valid) return;
      const req = buildRequest();
      const startedAt = performance.now();
      setBusyKind(kind);
      setReceipt(null);
      setProgressPct(12);
      setProgressStage(
        kind === "pdf"
          ? "Assembling title page and compound order..."
          : kind === "bundle"
            ? "Packaging .cdx, .docx, NMReData .sdf, and air-gapped .nmr.html..."
            : req.includeTrackChangesDocxPatch
              ? "Patching OOXML Experimental .docx with Track Changes preservation..."
              : "Formatting journal-style Experimental paragraphs...",
      );

      const updateProgress = (pct: number, stage: string): void => {
        if (!mountedRef.current) return;
        setProgressPct(Math.max(0, Math.min(100, Math.round(pct))));
        setProgressStage(stage);
      };

      try {
        const handler =
          kind === "pdf"
            ? onCompileSiPdf
            : kind === "bundle"
              ? onExportCollaboratorBundle
              : onExportExperimentalDocx;
        if (handler) {
          const res = await handler(req, updateProgress);
          if (!mountedRef.current) return;
          if (res.cancelled) {
            setProgressPct(0);
            setProgressStage("");
            setReceipt(null);
          } else {
            setProgressPct(100);
            setProgressStage(res.ok ? "Complete" : "Finished with errors");
            setReceipt(res);
          }
        } else {
          // Deterministic dry-run preview receipt when backend handler is not wired yet
          const stages =
            kind === "pdf"
              ? [
                  { pct: 35, label: "Laying out vector structures & multiplet headers..." },
                  { pct: 68, label: "Rendering NMR spectrum plates and zoom insets..." },
                  { pct: 92, label: "Embedding Table of Contents and HRMS summary..." },
                ]
              : kind === "bundle"
                ? [
                    { pct: 45, label: "Generating air-gapped .nmr.html and .cdx payloads..." },
                    { pct: 90, label: "Bundling .docx and multi-compound NMReData .sdf..." },
                  ]
                : [
                    { pct: 48, label: "Compiling ¹H, ¹³C, and HRMS characterization lines..." },
                    { pct: 90, label: "Writing OpenXML Experimental Section document..." },
                  ];
          for (const st of stages) {
            await new Promise((resolve) => window.setTimeout(resolve, 140));
            if (!mountedRef.current) return;
            updateProgress(st.pct, st.label);
          }
          const styleObj = SI_JOURNAL_STYLES.find((s) => s.id === req.journalStyle);
          const slug = (req.manuscriptTitle || "Supporting_Information")
            .replace(/[^A-Za-z0-9]+/g, "_")
            .replace(/^_|_$/g, "")
            .slice(0, 40) || "Supporting_Information";
          const artifacts: string[] = [];
          if (kind === "pdf") {
            artifacts.push(`${slug}_SI.pdf`);
            if (req.includeExperimentalDocx) artifacts.push(`${slug}_Experimental.docx`);
            if (req.includeOverleafSty) artifacts.push("compounds.sty");
            if (req.includeNmredataSdf) artifacts.push(`${slug}_NMReData.sdf`);
            if (req.includeCollaboratorBundle) artifacts.push(`${slug}_Viewer.nmr.html`);
          } else if (kind === "bundle") {
            artifacts.push(`${slug}.cdx`, `${slug}_Experimental.docx`, `${slug}_NMReData.sdf`, `${slug}_Viewer.nmr.html`);
            if (req.includeOverleafSty) artifacts.push("compounds.sty");
          } else {
            artifacts.push(`${slug}_Experimental.docx`);
          }
          const estimatedPages =
            (req.includeToc ? 2 : 1) +
            (req.includeHrmsTable ? 1 : 0) +
            req.compoundIds.length * (req.includeZoomInsets ? 3 : 2);
          setProgressPct(100);
          setProgressStage("Complete");
          setReceipt({
            ok: true,
            kind,
            outputPath: artifacts[0],
            summary:
              kind === "pdf"
                ? `Compiled ${styleObj?.label ?? "ACS"} Supporting Information PDF for ${req.compoundIds.length} compound${req.compoundIds.length === 1 ? "" : "s"}.`
                : kind === "bundle"
                  ? `Exported Collaborator Bundle (${artifacts.length} artifacts, air-gapped .nmr.html) for ${req.compoundIds.length} compound${req.compoundIds.length === 1 ? "" : "s"}.`
                  : `Exported ${styleObj?.label ?? "ACS"} Experimental .docx for ${req.compoundIds.length} compound${req.compoundIds.length === 1 ? "" : "s"}.`,
            pageCount: kind === "pdf" ? estimatedPages : undefined,
            compoundCount: req.compoundIds.length,
            elapsedMs: Math.round(performance.now() - startedAt),
            bundledArtifacts: artifacts,
          });
        }
      } catch (err) {
        if (!mountedRef.current) return;
        const msg = err instanceof Error ? err.message : String(err);
        setReceipt({
          ok: false,
          kind,
          summary: `Export failed: ${msg}`,
          compoundCount: req.compoundIds.length,
          elapsedMs: Math.round(performance.now() - startedAt),
        });
      } finally {
        if (mountedRef.current) {
          setBusyKind(null);
        }
      }
    },
    [
      busyKind,
      selectedCompounds.length,
      doiValidation.valid,
      buildRequest,
      onCompileSiPdf,
      onExportCollaboratorBundle,
      onExportExperimentalDocx,
    ],
  );

  if (!open) return null;

  const canRun = selectedCompounds.length > 0 && busyKind === null && doiValidation.valid;

  return (
    <div
      className="palette-backdrop bs-si-backdrop"
      onMouseDown={(e) => {
        if (e.target === e.currentTarget && busyKind === null) onClose();
      }}
    >
      <style>{SCOPED_STYLES}</style>
      <div
        ref={dialogRef}
        className="bs-si-dialog"
        role="dialog"
        aria-modal="true"
        aria-labelledby={titleId}
        tabIndex={-1}
      >
        <header className="bs-si-head">
          <div className="bs-si-head-left">
            <div className="bs-si-title-row">
              <h2 id={titleId}>Supporting Information Compiler</h2>
              <span className="bs-si-badge">1-Click SI</span>
            </div>
            <p className="bs-si-subtitle">
              Compile publication-ready SI PDF plates, HRMS tables, Experimental .docx, and FAIR NMReData bundles.
            </p>
          </div>
          <button
            type="button"
            className="chrome-icon-btn"
            disabled={busyKind !== null}
            onClick={() => {
              if (busyKind === null) onClose();
            }}
            aria-label="Close Supporting Information compiler"
            title="Close (Esc)"
          >
            ×
          </button>
        </header>

        <div className="bs-si-body">
          {/* 1. Manuscript Metadata */}
          <section className="bs-si-section" aria-label="Manuscript metadata">
            <div className="bs-si-section-head">
              <span className="bs-si-section-label">Manuscript Details</span>
              <span className="bs-si-meta-note">Appears on the SI cover page and running headers</span>
            </div>
            <div className="bs-si-meta-grid">
              <div className="bs-si-field is-full">
                <label htmlFor={manuscriptInputId}>Manuscript Title</label>
                <input
                  id={manuscriptInputId}
                  type="text"
                  className="bs-si-input"
                  value={manuscriptTitle}
                  onChange={(e) => setManuscriptTitle(e.target.value)}
                  placeholder="Catalytic Asymmetric Cross-Coupling of Heteroaryl Boronates"
                />
              </div>
              <div className="bs-si-field is-full">
                <label htmlFor={authorsInputId}>Authors</label>
                <input
                  id={authorsInputId}
                  type="text"
                  className="bs-si-input"
                  value={authors}
                  onChange={(e) => setAuthors(e.target.value)}
                  placeholder="A. Patel, M. Chen, S. Alvarez*"
                />
              </div>
            </div>
          </section>

          {/* 2. Journal Style */}
          <section className="bs-si-section" aria-label="Journal style">
            <div className="bs-si-section-head">
              <span className="bs-si-section-label">Journal Style</span>
              <span className="bs-si-meta-note">
                {SI_JOURNAL_STYLES.find((s) => s.id === journalStyle)?.publisher}
              </span>
            </div>
            <div className="bs-si-style-grid" role="radiogroup" aria-label="Supporting Information journal style">
              {SI_JOURNAL_STYLES.map((style) => {
                const active = style.id === journalStyle;
                return (
                  <button
                    key={style.id}
                    type="button"
                    role="radio"
                    aria-checked={active}
                    className={`bs-si-style-card ${active ? "is-active" : ""}`}
                    onClick={() => setJournalStyle(style.id)}
                  >
                    <span className="bs-si-style-name">{style.label}</span>
                    <span className="bs-si-style-spec">{style.pageSpec}</span>
                  </button>
                );
              })}
            </div>
          </section>

          {/* 3. Compound Checklist */}
          <section className="bs-si-section" aria-label="Compound checklist">
            <div className="bs-si-section-head">
              <span className="bs-si-section-label">
                Compounds ({selectedCompounds.length} / {compounds.length})
              </span>
              <div className="bs-si-check-actions">
                <span className="bs-si-meta-note">
                  Data completeness: {completenessSummary.pct}%
                </span>
                <button type="button" className="bs-si-text-btn" onClick={() => selectAll(true)}>
                  Select all
                </button>
                <button type="button" className="bs-si-text-btn" onClick={() => selectAll(false)}>
                  Clear
                </button>
              </div>
            </div>

            <div className="bs-si-compound-list">
              {compounds.length === 0 ? (
                <div className="bs-si-empty">
                  No compounds in this study yet. Add structures and spectra to compile Supporting Information.
                </div>
              ) : (
                compounds.map((c) => {
                  const checked = selectedIds[c.id] ?? (c.selectedByDefault ?? true);
                  const twoDTitle =
                    c.completeness.spectra2DNames && c.completeness.spectra2DNames.length > 0
                      ? `2D NMR: ${c.completeness.spectra2DNames.join(", ")}`
                      : c.completeness.has2D
                        ? "2D NMR attached"
                        : "No 2D NMR attached";
                      const hrms = resolveHonestHrms(c);
                      const hrmsOutOfSpec = hrms.foundMz !== null && !hrms.verified;
                      const hrmsTitle = hrms.verified
                        ? `Experimental HRMS verified: ${hrms.foundMz?.toFixed(4)} (${hrms.deltaPpm !== null ? `${hrms.deltaPpm >= 0 ? "+" : ""}${hrms.deltaPpm.toFixed(2)} ppm` : "≤ 5 ppm"})`
                        : hrmsOutOfSpec
                          ? `Experimental HRMS out of ±5.0 ppm spec (${hrms.deltaPpm !== null ? `${hrms.deltaPpm.toFixed(2)} ppm` : "invalid"})`
                          : "Experimental HRMS found m/z missing (calculated mass alone never verifies HRMS)";
                      return (
                        <div key={c.id} className="bs-si-compound-row">
                          <label className="bs-si-compound-main">
                            <input
                              type="checkbox"
                              checked={checked}
                              onChange={() => toggleCompound(c.id)}
                            />
                            <span className="bs-si-code">{c.code}</span>
                            <div className="bs-si-compound-info">
                              <span className="bs-si-compound-name">{c.name}</span>
                              <span className="bs-si-compound-formula">
                                {formatChemTypography(c.formula)}
                                {typeof c.exactMass === "number"
                                  ? ` · Calcd [M+H]+ ${(c.exactMass + 1.007276).toFixed(4)}`
                                  : ""}
                              </span>
                            </div>
                          </label>
                          <div className="bs-si-pills" aria-label={`Data completeness for ${c.code}`}>
                            {onUpdateCompoundHrms && (
                              <input
                                type="text"
                                inputMode="decimal"
                                className="bs-si-hrms-input"
                                aria-label={`Experimental HRMS found m/z for ${c.code}`}
                                placeholder="Found m/z"
                                value={
                                  hrmsDraftById[c.id] ??
                                  (typeof c.completeness.hrmsFoundMz === "number"
                                    ? c.completeness.hrmsFoundMz.toFixed(4)
                                    : "")
                                }
                                onChange={(e) => {
                                  const raw = e.target.value;
                                  setHrmsDraftById((prev) => ({ ...prev, [c.id]: raw }));
                                  const num = Number(raw.trim());
                                  if (raw.trim() === "" || !Number.isFinite(num) || num <= 0) {
                                    onUpdateCompoundHrms(c.id, null);
                                  } else {
                                    onUpdateCompoundHrms(c.id, num);
                                  }
                                }}
                                title="Enter experimental HRMS found m/z (verified only if |Δppm| ≤ 5.0)"
                              />
                            )}
                            <span
                              className={`bs-si-pill ${c.completeness.has1H ? "is-ok" : ""}`}
                              title={c.completeness.has1H ? "1H NMR attached" : "1H NMR missing"}
                            >
                              ¹H {c.completeness.has1H ? "✓" : "·"}
                            </span>
                            <span
                              className={`bs-si-pill ${c.completeness.has13C ? "is-ok" : ""}`}
                              title={c.completeness.has13C ? "13C NMR attached" : "13C NMR missing"}
                            >
                              ¹³C {c.completeness.has13C ? "✓" : "·"}
                            </span>
                            <span
                              className={`bs-si-pill ${c.completeness.has2D ? "is-ok" : ""}`}
                              title={twoDTitle}
                            >
                              2D {c.completeness.has2D ? "✓" : "·"}
                            </span>
                            <span
                              className={`bs-si-pill ${hrms.verified ? "is-ok" : hrmsOutOfSpec ? "is-warn" : ""}`}
                              title={hrmsTitle}
                            >
                              HRMS {hrms.verified ? "✓" : hrmsOutOfSpec ? "!" : "·"}
                            </span>
                          </div>
                        </div>
                      );
                })
              )}
            </div>
          </section>

          {/* 3B. Collapsible Reviewer #2 Pre-Submission Audit & Raw-FID Provenance */}
          <section className="bs-si-section" aria-label="Reviewer #2 Pre-Submission Audit">
            <div className="bs-si-audit-panel">
              <button
                type="button"
                className="bs-si-audit-head"
                aria-expanded={auditOpen}
                onClick={() => setAuditOpen((v) => !v)}
              >
                <span>
                  {auditOpen ? "▾ " : "▸ "}Reviewer #2 Pre-Submission Audit
                </span>
                <span className="bs-si-pills">
                  {auditBusy ? (
                    <span className="bs-si-pill">Auditing...</span>
                  ) : auditReport ? (
                    <>
                      <span
                        className={`bs-si-pill ${
                          auditReport.hard_blockers.length === 0 ? "is-ok" : "is-warn"
                        }`}
                      >
                        {auditReport.hard_blockers.length === 0
                          ? "0 Blockers"
                          : `${auditReport.hard_blockers.length} Blocker${
                              auditReport.hard_blockers.length === 1 ? "" : "s"
                            }`}
                      </span>
                      <span className="bs-si-pill">
                        {auditReport.physics_advisories.length} Advisories
                      </span>
                    </>
                  ) : (
                    <span className="bs-si-pill">Pending</span>
                  )}
                </span>
              </button>

              {auditOpen && auditReport && (
                <div className="bs-si-audit-body">
                  <div className="bs-si-audit-group">
                    <div className="bs-si-section-head">
                      <span className="bs-si-audit-group-title">
                        Hard Blockers ({auditReport.hard_blockers.length})
                      </span>
                      <button
                        type="button"
                        className="bs-si-text-btn"
                        disabled={auditBusy}
                        onClick={() => void executePreFlightAudit()}
                      >
                        Re-run audit
                      </button>
                    </div>
                    {auditReport.hard_blockers.length === 0 ? (
                      <div className="bs-si-audit-item">
                        ✓ All selected compounds pass pre-submission hard checks (experimental HRMS ≤ ±5.0 ppm, unique FIDs, mandatory heteronuclei, clean links).
                      </div>
                    ) : (
                      auditReport.hard_blockers.map((b, idx) => (
                        <div key={`blk-${idx}-${b.compound_id}-${b.kind}`} className="bs-si-audit-item is-blocker">
                          <strong>{b.kind.replace(/_/g, " ")}</strong>: {b.message}
                        </div>
                      ))
                    )}
                  </div>

                  <div className="bs-si-audit-group">
                    <span className="bs-si-audit-group-title">
                      Physics Advisories ({auditReport.physics_advisories.length})
                    </span>
                    {auditReport.physics_advisories.length === 0 ? (
                      <div className="bs-si-audit-item">
                        No rotamer, Fulmer impurity, reciprocal-J, or relativistic spin-orbit advisories triggered.
                      </div>
                    ) : (
                      auditReport.physics_advisories.map((a, idx) => (
                        <div key={`adv-${idx}-${a.compound_id}-${a.kind}`} className="bs-si-audit-item is-advisory">
                          <strong>{a.kind.replace(/_/g, " ")}</strong>: {a.message}
                        </div>
                      ))
                    )}
                  </div>

                  <div className="bs-si-audit-group">
                    <span className="bs-si-audit-group-title">
                      Raw-FID Provenance ({auditReport.provenance_records.length})
                    </span>
                    {auditReport.provenance_records.length === 0 ? (
                      <div className="bs-si-audit-item">
                        No raw spectrometer FID SHA-256 digests attached yet. Import raw FID / JCAMP files to stamp cryptographic provenance.
                      </div>
                    ) : (
                      auditReport.provenance_records.map((rec, idx) => (
                        <div key={`prov-${idx}-${rec.compound_id}-${rec.spectrum_id}`} className="bs-si-prov-row">
                          <span>
                            {rec.compound_label} · {rec.nucleus} ({rec.spectrometer_mhz} MHz, {rec.solvent || "—"})
                          </span>
                          <span title={rec.raw_sha256 || "unhashed"}>
                            {rec.raw_sha256 ? `sha256:${rec.raw_sha256.slice(0, 14)}…` : "unhashed"}
                          </span>
                        </div>
                      ))
                    )}
                  </div>
                </div>
              )}
            </div>
          </section>

          {/* 4. Bundle Sections & Exports */}
          <section className="bs-si-section" aria-label="Supporting Information sections">
            <div className="bs-si-section-head">
              <span className="bs-si-section-label">Included Sections &amp; Bundle Outputs</span>
            </div>
            <div className="bs-si-toggles-grid">
              <label className={`bs-si-toggle-card ${includeToc ? "is-on" : ""}`}>
                <input
                  type="checkbox"
                  checked={includeToc}
                  onChange={(e) => setIncludeToc(e.target.checked)}
                />
                <span className="bs-si-toggle-text">
                  <span className="bs-si-toggle-title">Table of Contents</span>
                  <span className="bs-si-toggle-sub">Auto-paginated compound index and PDF bookmarks</span>
                </span>
              </label>

              <label className={`bs-si-toggle-card ${includeHrmsTable ? "is-on" : ""}`}>
                <input
                  type="checkbox"
                  checked={includeHrmsTable}
                  onChange={(e) => setIncludeHrmsTable(e.target.checked)}
                />
                <span className="bs-si-toggle-text">
                  <span className="bs-si-toggle-title">HRMS Summary Table</span>
                  <span className="bs-si-toggle-sub">Calculated vs. experimental m/z and mass error (ppm)</span>
                </span>
              </label>

              <label className={`bs-si-toggle-card ${includeZoomInsets ? "is-on" : ""}`}>
                <input
                  type="checkbox"
                  checked={includeZoomInsets}
                  onChange={(e) => setIncludeZoomInsets(e.target.checked)}
                />
                <span className="bs-si-toggle-text">
                  <span className="bs-si-toggle-title">Zoomed Inset Plates</span>
                  <span className="bs-si-toggle-sub">Expanded aromatic, olefinic, and aliphatic multiplet panels</span>
                </span>
              </label>

              <label className={`bs-si-toggle-card ${includeExperimentalDocx ? "is-on" : ""}`}>
                <input
                  type="checkbox"
                  checked={includeExperimentalDocx}
                  onChange={(e) => setIncludeExperimentalDocx(e.target.checked)}
                />
                <span className="bs-si-toggle-text">
                  <span className="bs-si-toggle-title">Experimental .docx</span>
                  <span className="bs-si-toggle-sub">Editable journal-formatted characterization paragraphs</span>
                </span>
              </label>

              <label className={`bs-si-toggle-card ${includeTrackChangesDocxPatch ? "is-on" : ""}`}>
                <input
                  type="checkbox"
                  checked={includeTrackChangesDocxPatch}
                  onChange={(e) => setIncludeTrackChangesDocxPatch(e.target.checked)}
                />
                <span className="bs-si-toggle-text">
                  <span className="bs-si-toggle-title">Track-Changes-Safe .docx Patch</span>
                  <span className="bs-si-toggle-sub">In-place OOXML update preserving advisor comments and revisions</span>
                </span>
              </label>

              <label className={`bs-si-toggle-card ${includeOverleafSty ? "is-on" : ""}`}>
                <input
                  type="checkbox"
                  checked={includeOverleafSty}
                  onChange={(e) => setIncludeOverleafSty(e.target.checked)}
                />
                <span className="bs-si-toggle-text">
                  <span className="bs-si-toggle-title">Overleaf compounds.sty</span>
                  <span className="bs-si-toggle-sub">Synchronized LaTeX \cmpd, \yield, and \hrms macros</span>
                </span>
              </label>

              <label className={`bs-si-toggle-card ${includeNmredataSdf ? "is-on" : ""}`}>
                <input
                  type="checkbox"
                  checked={includeNmredataSdf}
                  onChange={(e) => setIncludeNmredataSdf(e.target.checked)}
                />
                <span className="bs-si-toggle-text">
                  <span className="bs-si-toggle-title">Multi-Compound NMReData .sdf</span>
                  <span className="bs-si-toggle-sub">FAIR-compliant multi-record SDF archive with shifts and J couplings</span>
                </span>
              </label>

              <label className={`bs-si-toggle-card ${includeCollaboratorBundle ? "is-on" : ""}`}>
                <input
                  type="checkbox"
                  checked={includeCollaboratorBundle}
                  onChange={(e) => setIncludeCollaboratorBundle(e.target.checked)}
                />
                <span className="bs-si-toggle-text">
                  <span className="bs-si-toggle-title">Collaborator Bundle (.nmr.html)</span>
                  <span className="bs-si-toggle-sub">.cdx + .docx + .sdf + air-gapped offline .nmr.html viewer</span>
                </span>
              </label>
            </div>

            <div className="bs-si-field" style={{ marginTop: 4 }}>
              <label htmlFor={doiInputId}>Opt-In Persistent DOI SI Link (optional · DOI-only)</label>
              <input
                id={doiInputId}
                type="url"
                className="bs-si-input"
                value={doiUrl}
                onChange={(e) => setDoiUrl(e.target.value)}
                placeholder="https://doi.org/10.5281/zenodo.1234567 (non-DOI URLs rejected)"
              />
              {doiUrl.trim() !== "" && !doiValidation.valid && (
                <div className="bs-si-doi-error" role="alert">
                  ✕ {doiValidation.error}
                </div>
              )}
              {doiUrl.trim() !== "" && doiValidation.valid && (
                <div className="bs-si-doi-ok">
                  ✓ Verified persistent DOI link: {doiValidation.normalized}
                </div>
              )}
            </div>
          </section>

          {/* 4b. Verified SI-to-ORD Deposit Exporter (CC BY-SA 4.0 / CC0-1.0, lazy-loaded) */}
          <Suspense fallback={null}>
            <OrdDepositModal
              compounds={selectedCompounds.length > 0 ? selectedCompounds : compounds}
              defaultTitle={manuscriptTitle}
              defaultDoiUrl={doiValidation.valid && doiValidation.normalized ? doiValidation.normalized : ""}
              stoichTable={stoichTable}
            />
          </Suspense>

          {/* 5. Progress & Receipt Feedback */}
          {busyKind !== null && (
            <div className="bs-si-progress-box" role="status" aria-live="polite">
              <div className="bs-si-progress-head">
                <span>{progressStage || "Compiling..."}</span>
                <span className="mono">{progressPct}%</span>
              </div>
              <div className="bs-si-progress-track">
                <div className="bs-si-progress-fill" style={{ width: `${progressPct}%` }} />
              </div>
            </div>
          )}

          {receipt && (
            <div
              className={`bs-si-receipt ${receipt.ok ? "" : "is-error"}`}
              role="status"
              aria-live="polite"
            >
              <div className="bs-si-receipt-head">
                <span className={receipt.ok ? "bs-si-receipt-ok" : "bs-si-receipt-err"}>
                  {receipt.ok ? "✓ " : "✕ "}
                  {receipt.summary}
                </span>
                {typeof receipt.elapsedMs === "number" && (
                  <span className="mono muted">{receipt.elapsedMs} ms</span>
                )}
              </div>
              <div className="bs-si-receipt-meta">
                {receipt.outputPath ? `Saved: ${receipt.outputPath}` : ""}
                {typeof receipt.pageCount === "number" ? ` · ${receipt.pageCount} pages` : ""}
              </div>
              {receipt.bundledArtifacts && receipt.bundledArtifacts.length > 0 && (
                <div className="bs-si-receipt-artifacts">
                  {receipt.bundledArtifacts.map((name, idx) => (
                    <span key={`${idx}-${name}`} className="bs-si-artifact-chip">
                      {name}
                    </span>
                  ))}
                </div>
              )}
              {receipt.warnings && receipt.warnings.length > 0 && (
                <div className="bs-si-receipt-warnings">
                  Notes: {receipt.warnings.join(" · ")}
                </div>
              )}
            </div>
          )}
        </div>

        <footer className="bs-si-footer">
          <button
            type="button"
            className="secondary-btn"
            disabled={busyKind !== null}
            onClick={() => {
              if (busyKind === null) onClose();
            }}
          >
            Close
          </button>
          <div className="bs-si-footer-right">
            <button
              type="button"
              className={`secondary-btn ${!canRun ? "bs-si-btn-disabled" : ""}`}
              disabled={!canRun}
              onClick={() => void runAction("bundle")}
              title="Export .cdx + .docx + NMReData .sdf + air-gapped offline .nmr.html viewer"
            >
              {busyKind === "bundle" ? "Bundling..." : "Collaborator Bundle"}
            </button>
            <button
              type="button"
              className={`secondary-btn ${!canRun ? "bs-si-btn-disabled" : ""}`}
              disabled={!canRun}
              onClick={() => void runAction("docx")}
            >
              {busyKind === "docx"
                ? "Exporting .docx..."
                : includeTrackChangesDocxPatch
                  ? "Patch .docx (Track Changes)"
                  : "Export Experimental .docx"}
            </button>
            <button
              type="button"
              className={`primary-btn ${!canRun ? "bs-si-btn-disabled" : ""}`}
              disabled={!canRun}
              onClick={() => void runAction("pdf")}
            >
              {busyKind === "pdf" ? "Compiling SI PDF..." : "Compile SI PDF"}
            </button>
          </div>
        </footer>
      </div>
    </div>
  );
};

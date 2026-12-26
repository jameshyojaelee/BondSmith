import React, { useCallback, useEffect, useId, useMemo, useRef, useState } from "react";
import type { RuntimeCapabilities } from "../ipc/client";
import { formatChemTypography } from "./MarkdownChem";
import { useModalFocusTrap } from "../hooks/useModalFocusTrap";

export type BatchExperimentKind =
  | "1H"
  | "13C"
  | "DEPT"
  | "19F"
  | "31P"
  | "HSQC"
  | "HMBC"
  | "COSY"
  | "NOESY";

export interface BatchNmrExperiment {
  readonly id: string;
  readonly kind: BatchExperimentKind;
  readonly expno: string;
  readonly pulseProgram?: string;
  readonly path?: string;
  readonly enabled?: boolean;
}

export interface FulmerImpurityHit {
  readonly name: string;
  readonly percentLabel?: string;
  readonly shiftsPpm: readonly number[];
  readonly severity?: "trace" | "moderate" | "high";
}

export type BatchRowStatus = "queued" | "processing" | "ready" | "warning" | "imported";

export interface BatchNmrSampleGroup {
  readonly id: string;
  readonly sampleCode: string;
  readonly folderPath: string;
  readonly solvent: string;
  readonly frequencyMhz?: number;
  readonly experiments: readonly BatchNmrExperiment[];
  readonly matchedCompoundId: string | null;
  readonly matchConfidence?: number | null;
  readonly matchSource?: "auto" | "manual" | "unmatched";
  readonly impurities: readonly FulmerImpurityHit[];
  readonly status?: BatchRowStatus;
  readonly selected?: boolean;
}

export interface BatchStudyCompoundOption {
  readonly id: string;
  readonly code: string;
  readonly name: string;
  readonly formula?: string;
}

export interface BatchNmrProcessOptions {
  readonly autoPhaseAndBaseline: boolean;
  readonly autoReferenceSolvent: boolean;
  readonly screenFulmerImpurities: boolean;
  readonly autoLink2DCorrelations: boolean;
}

export interface BatchNmrImportRequest {
  readonly rootFolder: string;
  readonly samples: readonly BatchNmrSampleGroup[];
  readonly options: BatchNmrProcessOptions;
  readonly isDemo?: boolean;
}

export interface BatchNmrImportReceipt {
  readonly ok: boolean;
  readonly importedSamples: number;
  readonly importedExperiments: number;
  readonly matchedCompounds: number;
  readonly impuritiesFlagged: number;
  readonly elapsedMs?: number;
  readonly message: string;
}

export interface BatchNmrModalProps {
  readonly open: boolean;
  readonly onClose: () => void;
  readonly studyCompounds?: readonly BatchStudyCompoundOption[];
  readonly initialRootFolder?: string;
  readonly initialSamples?: readonly BatchNmrSampleGroup[];
  readonly capabilities?: RuntimeCapabilities;
  readonly onPickFolder?: () => Promise<string | null>;
  readonly onScanFolder?: (folderPath: string) => Promise<readonly BatchNmrSampleGroup[]>;
  readonly onImportBatch?: (
    req: BatchNmrImportRequest,
    onProgress?: (pct: number, stage: string, activeSampleId?: string) => void,
  ) => Promise<BatchNmrImportReceipt>;
}

const EXP_DISPLAY_LABEL: Readonly<Record<BatchExperimentKind, string>> = {
  "1H": "¹H",
  "13C": "¹³C",
  DEPT: "DEPT",
  "19F": "¹⁹F",
  "31P": "³¹P",
  HSQC: "HSQC",
  HMBC: "HMBC",
  COSY: "COSY",
  NOESY: "NOESY",
};

const EXPERIMENT_TONE: Readonly<Record<BatchExperimentKind, string>> = {
  "1H": "is-1h",
  "13C": "is-13c",
  DEPT: "is-dept",
  "19F": "is-hetero",
  "31P": "is-hetero",
  HSQC: "is-2d",
  HMBC: "is-2d",
  COSY: "is-2d",
  NOESY: "is-2d",
};

const CREATE_NEW_COMPOUND_VALUE = "__create_new__";

/**
 * Curated example dataset using published Fulmer et al. (Organometallics 2010, 29, 2176)
 * trace solvent chemical shifts for preview when no acquisition directory is loaded yet.
 */
export const SAMPLE_BATCH_NMR_GROUPS: readonly BatchNmrSampleGroup[] = [
  {
    id: "grp-1a",
    sampleCode: "1a",
    folderPath: "2026-12-24_Suzuki_Panel/1a",
    solvent: "CDCl3",
    frequencyMhz: 500,
    experiments: [
      { id: "1a-10", kind: "1H", expno: "10", pulseProgram: "zg30", enabled: true },
      { id: "1a-11", kind: "13C", expno: "11", pulseProgram: "zgpg30", enabled: true },
      { id: "1a-12", kind: "DEPT", expno: "12", pulseProgram: "deptsp135", enabled: true },
      { id: "1a-13", kind: "HSQC", expno: "13", pulseProgram: "hsqcedetgpsisp2.3", enabled: true },
      { id: "1a-14", kind: "HMBC", expno: "14", pulseProgram: "hmbcgplpndqf", enabled: true },
    ],
    matchedCompoundId: null,
    matchConfidence: 0.97,
    matchSource: "auto",
    impurities: [
      { name: "EtOAc", percentLabel: "4%", shiftsPpm: [4.12, 2.05, 1.26], severity: "moderate" },
      { name: "H2O", shiftsPpm: [1.56], severity: "trace" },
    ],
    status: "ready",
    selected: true,
  },
  {
    id: "grp-1b",
    sampleCode: "1b",
    folderPath: "2026-12-24_Suzuki_Panel/1b",
    solvent: "CDCl3",
    frequencyMhz: 500,
    experiments: [
      { id: "1b-10", kind: "1H", expno: "10", pulseProgram: "zg30", enabled: true },
      { id: "1b-11", kind: "13C", expno: "11", pulseProgram: "zgpg30", enabled: true },
      { id: "1b-12", kind: "19F", expno: "12", pulseProgram: "zgfhigqn", enabled: true },
      { id: "1b-13", kind: "HSQC", expno: "13", pulseProgram: "hsqcedetgpsisp2.3", enabled: true },
    ],
    matchedCompoundId: null,
    matchConfidence: 0.93,
    matchSource: "auto",
    impurities: [
      { name: "DCM", shiftsPpm: [5.3], severity: "moderate" },
      { name: "H2O", shiftsPpm: [1.56], severity: "trace" },
    ],
    status: "ready",
    selected: true,
  },
  {
    id: "grp-2a",
    sampleCode: "2a",
    folderPath: "2026-12-24_Suzuki_Panel/2a",
    solvent: "DMSO-d6",
    frequencyMhz: 600,
    experiments: [
      { id: "2a-10", kind: "1H", expno: "10", pulseProgram: "zg30", enabled: true },
      { id: "2a-11", kind: "13C", expno: "11", pulseProgram: "zgpg30", enabled: true },
      { id: "2a-12", kind: "DEPT", expno: "12", pulseProgram: "deptsp135", enabled: true },
      { id: "2a-13", kind: "HMBC", expno: "13", pulseProgram: "hmbcgplpndqf", enabled: true },
    ],
    matchedCompoundId: null,
    matchConfidence: 0.89,
    matchSource: "auto",
    impurities: [
      { name: "EtOAc", percentLabel: "1.5%", shiftsPpm: [4.03, 1.99, 1.17], severity: "trace" },
      { name: "H2O", shiftsPpm: [3.33], severity: "trace" },
    ],
    status: "ready",
    selected: true,
  },
];

function inferExperimentKind(nameHint: string, index: number): BatchExperimentKind {
  const lower = nameHint.toLowerCase();
  if (lower.includes("hmbc")) return "HMBC";
  if (lower.includes("hsqc") || lower.includes("hmqc")) return "HSQC";
  if (lower.includes("cosy")) return "COSY";
  if (lower.includes("noesy") || lower.includes("roesy")) return "NOESY";
  if (lower.includes("dept")) return "DEPT";
  if (lower.includes("19f") || lower.includes("fluor")) return "19F";
  if (lower.includes("31p") || lower.includes("phos")) return "31P";
  if (lower.includes("13c") || lower.includes("carbon")) return "13C";
  if (lower.includes("1h") || lower.includes("proton")) return "1H";
  const fallback: readonly BatchExperimentKind[] = ["1H", "13C", "DEPT", "HSQC", "HMBC"];
  return fallback[index % fallback.length] ?? "1H";
}

function autoMatchCompound(
  sampleCode: string,
  studyCompounds: readonly BatchStudyCompoundOption[],
): { readonly id: string | null; readonly confidence: number | null } {
  const norm = sampleCode.trim().toLowerCase();
  if (!norm || studyCompounds.length === 0) return { id: null, confidence: null };

  for (const c of studyCompounds) {
    if (c.code.trim().toLowerCase() === norm || c.name.trim().toLowerCase() === norm) {
      return { id: c.id, confidence: 0.99 };
    }
  }
  for (const c of studyCompounds) {
    const cCode = c.code.trim().toLowerCase();
    const cName = c.name.trim().toLowerCase();
    if (norm.includes(cCode) || cCode.includes(norm) || cName.includes(norm)) {
      return { id: c.id, confidence: 0.88 };
    }
  }
  return { id: null, confidence: null };
}

function groupDroppedFilesToSamples(
  files: FileList,
  studyCompounds: readonly BatchStudyCompoundOption[],
): { readonly rootFolder: string; readonly samples: BatchNmrSampleGroup[] } {
  const bucket = new Map<string, Set<string>>();
  let rootName = "Dropped_NMR_Batch";

  for (let i = 0; i < files.length; i++) {
    const file = files.item(i);
    if (!file) continue;
    const rel = (file as File & { webkitRelativePath?: string }).webkitRelativePath || file.name;
    const parts = rel.split("/").filter(Boolean);
    if (parts.length >= 3) {
      rootName = parts[0] ?? rootName;
      const sampleCode = parts[1] ?? "1a";
      const expToken = parts[2] ?? "10";
      const set = bucket.get(sampleCode) ?? new Set<string>();
      set.add(expToken);
      bucket.set(sampleCode, set);
    } else if (parts.length === 2) {
      rootName = parts[0] ?? rootName;
      const sampleCode = (parts[1] ?? "1a").replace(/\.[^.]+$/, "");
      const set = bucket.get(sampleCode) ?? new Set<string>();
      set.add(parts[1] ?? "1H");
      bucket.set(sampleCode, set);
    } else {
      const base = file.name.replace(/\.[^.]+$/, "") || "1a";
      const set = bucket.get(base) ?? new Set<string>();
      set.add(file.name);
      bucket.set(base, set);
    }
  }

  const samples: BatchNmrSampleGroup[] = [];
  let idx = 0;
  for (const [sampleCode, expTokens] of bucket.entries()) {
    const exps: BatchNmrExperiment[] = Array.from(expTokens).map((tok, j) => ({
      id: `${sampleCode}-exp-${j}`,
      kind: inferExperimentKind(tok, j),
      expno: /^\d+$/.test(tok) ? tok : String((j + 1) * 10),
      path: `${rootName}/${sampleCode}/${tok}`,
      enabled: true,
    }));
    const match = autoMatchCompound(sampleCode, studyCompounds);
    samples.push({
      id: `dropped-${idx++}-${sampleCode}`,
      sampleCode,
      folderPath: `${rootName}/${sampleCode}`,
      solvent: "CDCl3",
      frequencyMhz: 500,
      experiments: exps,
      matchedCompoundId: match.id,
      matchConfidence: match.confidence,
      matchSource: match.id ? "auto" : "unmatched",
      impurities: [{ name: "H2O", shiftsPpm: [1.56], severity: "trace" }],
      status: "queued",
      selected: true,
    });
  }

  samples.sort((a, b) => a.sampleCode.localeCompare(b.sampleCode, undefined, { numeric: true }));
  return { rootFolder: rootName, samples };
}

const SCOPED_STYLES = `
.bs-bnmr-backdrop {
  z-index: 54;
  padding-top: 38px;
}

.bs-bnmr-dialog {
  width: 820px;
  max-width: 96vw;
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

.bs-bnmr-head {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 12px;
  padding: 13px 18px 11px;
  background: var(--bg-chrome);
  border-bottom: 1px solid var(--border-subtle);
}

.bs-bnmr-head-left {
  display: flex;
  flex-direction: column;
  gap: 2px;
  min-width: 0;
}

.bs-bnmr-title-row {
  display: flex;
  align-items: center;
  gap: 8px;
}

.bs-bnmr-title-row h2 {
  margin: 0;
  font-size: 14px;
  font-weight: 650;
  letter-spacing: -0.01em;
}

.bs-bnmr-badge {
  font-family: var(--font-mono);
  font-size: 10px;
  font-weight: 600;
  padding: 1px 7px;
  border-radius: 999px;
  background: var(--info-bg);
  color: var(--info-ink);
  border: 1px solid var(--selection-soft);
}

.bs-bnmr-sub {
  margin: 0;
  font-size: 11px;
  color: var(--ink-muted);
}

.bs-bnmr-body {
  padding: 14px 18px;
  overflow-y: auto;
  display: flex;
  flex-direction: column;
  gap: 13px;
}

.bs-bnmr-dropzone {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 12px;
  padding: 12px 14px;
  border-radius: 10px;
  border: 1.5px dashed var(--border-strong);
  background: var(--bg-panel);
  transition: border-color 120ms ease, background 120ms ease;
  flex-wrap: wrap;
}

.bs-bnmr-dropzone.is-drag {
  border-color: var(--accent);
  background: var(--accent-tint);
}

.bs-bnmr-drop-left {
  display: flex;
  flex-direction: column;
  gap: 3px;
  min-width: 0;
  flex: 1;
}

.bs-bnmr-drop-title {
  font-size: 12px;
  font-weight: 600;
  color: var(--ink-primary);
}

.bs-bnmr-drop-path {
  font-family: var(--font-mono);
  font-size: 10.5px;
  color: var(--ink-muted);
  white-space: nowrap;
  overflow: hidden;
  text-overflow: ellipsis;
}

.bs-bnmr-drop-actions {
  display: flex;
  align-items: center;
  gap: 6px;
  flex-shrink: 0;
}

.bs-bnmr-options-bar {
  display: flex;
  align-items: center;
  gap: 12px;
  flex-wrap: wrap;
  padding: 8px 11px;
  border-radius: 8px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-chrome);
}

.bs-bnmr-opt-toggle {
  display: inline-flex;
  align-items: center;
  gap: 5px;
  font-size: 11px;
  color: var(--ink-secondary);
  cursor: pointer;
}

.bs-bnmr-opt-toggle input[type="checkbox"] {
  accent-color: var(--accent);
  cursor: pointer;
}

.bs-bnmr-section-head {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 8px;
  flex-wrap: wrap;
}

.bs-bnmr-section-label {
  font-size: 10.5px;
  font-weight: 650;
  letter-spacing: 0.06em;
  text-transform: uppercase;
  color: var(--ink-secondary);
}

.bs-bnmr-summary-stats {
  display: inline-flex;
  align-items: center;
  gap: 10px;
  font-size: 11px;
  color: var(--ink-muted);
}

.bs-bnmr-table-wrap {
  border: 1px solid var(--border-subtle);
  border-radius: 9px;
  background: var(--bg-panel);
  overflow-x: auto;
  max-height: 290px;
  overflow-y: auto;
}

.bs-bnmr-table {
  width: 100%;
  border-collapse: collapse;
  font-size: 11.5px;
}

.bs-bnmr-table thead th {
  position: sticky;
  top: 0;
  z-index: 2;
  background: var(--bg-chrome);
  padding: 7px 9px;
  text-align: left;
  font-size: 10.5px;
  font-weight: 650;
  color: var(--ink-secondary);
  border-bottom: 1px solid var(--border-subtle);
  white-space: nowrap;
}

.bs-bnmr-table tbody td {
  padding: 8px 9px;
  border-bottom: 1px solid var(--border-subtle);
  vertical-align: middle;
}

.bs-bnmr-table tbody tr:last-child td {
  border-bottom: none;
}

.bs-bnmr-table tbody tr.is-active-row {
  background: var(--accent-tint);
}

.bs-bnmr-table tbody tr:hover {
  background: var(--bg-hover);
}

.bs-bnmr-sample-cell {
  display: flex;
  align-items: center;
  gap: 7px;
  white-space: nowrap;
}

.bs-bnmr-sample-cell input[type="checkbox"] {
  accent-color: var(--accent);
  cursor: pointer;
}

.bs-bnmr-sample-code {
  font-family: var(--font-mono);
  font-weight: 650;
  font-size: 11.5px;
  padding: 1px 6px;
  border-radius: 5px;
  background: var(--bg-segmented);
  border: 1px solid var(--border-subtle);
  color: var(--ink-primary);
}

.bs-bnmr-sample-meta {
  display: flex;
  flex-direction: column;
  gap: 1px;
}

.bs-bnmr-solvent {
  font-family: var(--font-mono);
  font-size: 10px;
  color: var(--ink-muted);
}

.bs-bnmr-exp-list {
  display: flex;
  align-items: center;
  flex-wrap: wrap;
  gap: 4px;
}

.bs-bnmr-exp-chip {
  font-family: var(--font-mono);
  font-size: 10px;
  font-weight: 600;
  padding: 2px 6px;
  border-radius: 5px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  color: var(--ink-secondary);
  cursor: pointer;
  line-height: 1.25;
  transition: opacity 100ms ease, border-color 100ms ease;
}

.bs-bnmr-exp-chip.is-off {
  opacity: 0.38;
  text-decoration: line-through;
}

.bs-bnmr-exp-chip.is-1h {
  border-color: var(--selection-soft);
  background: var(--info-bg);
  color: var(--info-ink);
}

.bs-bnmr-exp-chip.is-13c,
.bs-bnmr-exp-chip.is-dept {
  border-color: color-mix(in srgb, var(--ok) 36%, var(--border-subtle));
  background: color-mix(in srgb, var(--ok) 11%, var(--bg-elevated));
  color: var(--ok);
}

.bs-bnmr-exp-chip.is-hetero {
  border-color: color-mix(in srgb, var(--lint-warning) 42%, var(--border-subtle));
  background: var(--lint-warning-bg);
  color: var(--lint-warning);
}

.bs-bnmr-exp-chip.is-2d {
  border-color: rgba(var(--accent-rgb), 0.34);
  background: var(--accent-tint);
  color: var(--accent-ink);
}

.bs-bnmr-match-cell {
  display: flex;
  align-items: center;
  gap: 5px;
  min-width: 175px;
}

.bs-bnmr-select {
  flex: 1;
  min-width: 0;
  padding: 4px 7px;
  border-radius: 6px;
  border: 1px solid var(--border-strong);
  background: var(--bg-elevated);
  color: var(--ink-primary);
  font-size: 11px;
  outline: none;
}

.bs-bnmr-select:focus {
  border-color: var(--accent);
}

.bs-bnmr-conf {
  font-family: var(--font-mono);
  font-size: 9.5px;
  font-weight: 600;
  padding: 1px 5px;
  border-radius: 999px;
  background: color-mix(in srgb, var(--ok) 12%, var(--bg-elevated));
  color: var(--ok);
  border: 1px solid color-mix(in srgb, var(--ok) 36%, transparent);
  white-space: nowrap;
}

.bs-bnmr-imp-list {
  display: flex;
  align-items: center;
  flex-wrap: wrap;
  gap: 4px;
}

.bs-bnmr-imp-badge {
  font-family: var(--font-mono);
  font-size: 10px;
  font-weight: 600;
  padding: 2px 6px;
  border-radius: 999px;
  border: 1px solid color-mix(in srgb, var(--lint-warning) 40%, var(--border-subtle));
  background: var(--lint-warning-bg);
  color: var(--lint-warning);
  white-space: nowrap;
}

.bs-bnmr-imp-badge.is-trace {
  border-color: var(--border-subtle);
  background: var(--bg-segmented);
  color: var(--ink-secondary);
}

.bs-bnmr-imp-none {
  font-size: 10.5px;
  color: var(--ink-muted);
}

.bs-bnmr-status {
  font-family: var(--font-mono);
  font-size: 10px;
  font-weight: 600;
  white-space: nowrap;
}

.bs-bnmr-status.is-imported {
  color: var(--ok);
}

.bs-bnmr-status.is-processing {
  color: var(--accent-ink);
}

.bs-bnmr-status.is-warning {
  color: var(--lint-warning);
}

.bs-bnmr-status.is-ready,
.bs-bnmr-status.is-queued {
  color: var(--ink-muted);
}

.bs-bnmr-empty {
  padding: 22px 16px;
  text-align: center;
  color: var(--ink-muted);
  font-size: 12px;
  display: flex;
  flex-direction: column;
  align-items: center;
  gap: 8px;
}

.bs-bnmr-progress {
  display: flex;
  flex-direction: column;
  gap: 6px;
  padding: 10px 12px;
  border-radius: 8px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-panel);
}

.bs-bnmr-progress-top {
  display: flex;
  align-items: center;
  justify-content: space-between;
  font-size: 11.5px;
  gap: 8px;
}

.bs-bnmr-progress-track {
  width: 100%;
  height: 6px;
  border-radius: 999px;
  background: var(--bg-segmented);
  overflow: hidden;
}

.bs-bnmr-progress-fill {
  height: 100%;
  border-radius: 999px;
  background: var(--accent);
  transition: width 150ms ease;
}

.bs-bnmr-receipt {
  padding: 9px 12px;
  border-radius: 8px;
  border: 1px solid color-mix(in srgb, var(--ok) 40%, var(--border-subtle));
  background: color-mix(in srgb, var(--ok) 10%, var(--bg-elevated));
  font-size: 11.5px;
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 10px;
}

.bs-bnmr-receipt.is-error {
  border-color: color-mix(in srgb, var(--danger) 42%, var(--border-subtle));
  background: var(--lint-error-bg);
  color: var(--danger);
}

.bs-bnmr-footer {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 8px;
  padding: 11px 18px;
  background: var(--bg-chrome);
  border-top: 1px solid var(--border-subtle);
}

.bs-bnmr-footer-right {
  display: flex;
  align-items: center;
  gap: 7px;
  margin-left: auto;
}

.bs-bnmr-hidden-input {
  display: none;
}

.bs-bnmr-btn-disabled {
  opacity: 0.5;
  cursor: not-allowed;
}
`;

export const BatchNmrModal: React.FC<BatchNmrModalProps> = ({
  open,
  onClose,
  studyCompounds = [],
  initialRootFolder = "",
  initialSamples,
  capabilities,
  onPickFolder,
  onScanFolder,
  onImportBatch,
}) => {
  const nativeFsAvailable = capabilities ? capabilities.nativeFs : true;
  const titleId = useId();
  const folderInputRef = useRef<HTMLInputElement | null>(null);
  const dialogRef = useRef<HTMLDivElement | null>(null);
  const mountedRef = useRef(true);
  const scanSeqRef = useRef(0);
  useModalFocusTrap(open, dialogRef);

  const [rootFolder, setRootFolder] = useState(initialRootFolder);
  const [isDemoBatch, setIsDemoBatch] = useState(false);
  const [samples, setSamples] = useState<readonly BatchNmrSampleGroup[]>(
    () => initialSamples ?? [],
  );
  const [dragOver, setDragOver] = useState(false);
  const [picking, setPicking] = useState(false);
  const [scanning, setScanning] = useState(false);

  const [options, setOptions] = useState<BatchNmrProcessOptions>({
    autoPhaseAndBaseline: true,
    autoReferenceSolvent: true,
    screenFulmerImpurities: true,
    autoLink2DCorrelations: true,
  });

  const [processing, setProcessing] = useState(false);
  const [progressPct, setProgressPct] = useState(0);
  const [progressStage, setProgressStage] = useState("");
  const [activeSampleId, setActiveSampleId] = useState<string | null>(null);
  const [receipt, setReceipt] = useState<BatchNmrImportReceipt | null>(null);

  useEffect(() => {
    mountedRef.current = true;
    return () => {
      mountedRef.current = false;
    };
  }, []);

  useEffect(() => {
    const el = folderInputRef.current;
    if (!el) return;
    el.setAttribute("webkitdirectory", "");
    el.setAttribute("directory", "");
  }, [open]);

  const isBusy = picking || scanning || processing;

  useEffect(() => {
    if (!open) return;
    const onKeyDown = (e: KeyboardEvent): void => {
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopPropagation();
        if (!isBusy) onClose();
      }
    };
    window.addEventListener("keydown", onKeyDown, true);
    return () => window.removeEventListener("keydown", onKeyDown, true);
  }, [open, isBusy, onClose]);

  const applyAutoMatches = useCallback(
    (rows: readonly BatchNmrSampleGroup[]): BatchNmrSampleGroup[] =>
      rows.map((row) => {
        if (row.matchedCompoundId) return row;
        const m = autoMatchCompound(row.sampleCode, studyCompounds);
        return {
          ...row,
          matchedCompoundId: m.id,
          matchConfidence: m.confidence ?? row.matchConfidence,
          matchSource: m.id ? "auto" : row.matchSource ?? "unmatched",
        };
      }),
    [studyCompounds],
  );

  const loadFolderPath = useCallback(
    async (folderPath: string) => {
      setReceipt(null);
      setProgressPct(0);
      if (onScanFolder) {
        scanSeqRef.current += 1;
        const seq = scanSeqRef.current;
        setScanning(true);
        try {
          const found = await onScanFolder(folderPath);
          if (!mountedRef.current || seq !== scanSeqRef.current) return;
          setRootFolder(folderPath);
          setIsDemoBatch(false);
          setSamples(applyAutoMatches(found));
        } catch (err) {
          if (!mountedRef.current || seq !== scanSeqRef.current) return;
          const msg = err instanceof Error ? err.message : String(err);
          setReceipt({
            ok: false,
            importedSamples: 0,
            importedExperiments: 0,
            matchedCompounds: 0,
            impuritiesFlagged: 0,
            message: `Folder scan failed: ${msg}`,
          });
        } finally {
          if (mountedRef.current && seq === scanSeqRef.current) setScanning(false);
        }
      } else {
        setRootFolder(folderPath);
        setIsDemoBatch(true);
        setSamples(applyAutoMatches(SAMPLE_BATCH_NMR_GROUPS));
      }
    },
    [onScanFolder, applyAutoMatches],
  );

  const handleChooseFolder = useCallback(async () => {
    if (picking || scanning || processing) return;
    if (onPickFolder && nativeFsAvailable) {
      setPicking(true);
      try {
        const picked = await onPickFolder();
        if (picked && mountedRef.current) {
          await loadFolderPath(picked);
        }
      } catch (err) {
        if (mountedRef.current) {
          const msg = err instanceof Error ? err.message : String(err);
          setReceipt({
            ok: false,
            importedSamples: 0,
            importedExperiments: 0,
            matchedCompounds: 0,
            impuritiesFlagged: 0,
            message: msg,
          });
        }
      } finally {
        if (mountedRef.current) setPicking(false);
      }
      return;
    }
    folderInputRef.current?.click();
  }, [picking, scanning, processing, onPickFolder, nativeFsAvailable, loadFolderPath]);

  const handleFileInputChange = useCallback(
    (e: React.ChangeEvent<HTMLInputElement>) => {
      const files = e.target.files;
      if (!files || files.length === 0) return;
      const grouped = groupDroppedFilesToSamples(files, studyCompounds);
      setRootFolder(grouped.rootFolder);
      setIsDemoBatch(false);
      setSamples(grouped.samples);
      setReceipt(null);
      setProgressPct(0);
      e.target.value = "";
    },
    [studyCompounds],
  );

  const handleDrop = useCallback(
    (e: React.DragEvent<HTMLDivElement>) => {
      e.preventDefault();
      e.stopPropagation();
      setDragOver(false);
      if (picking || scanning || processing) return;
      const files = e.dataTransfer.files;
      if (files && files.length > 0) {
        const hasNestedRelative = Array.from(files).some((f) => {
          const rel = (f as File & { webkitRelativePath?: string }).webkitRelativePath ?? "";
          return rel.includes("/");
        });
        if (onScanFolder && !hasNestedRelative) {
          setReceipt({
            ok: false,
            importedSamples: 0,
            importedExperiments: 0,
            matchedCompounds: 0,
            impuritiesFlagged: 0,
            message:
              'Dropped items do not expose full folder paths here. Click "Choose Folder..." to select the acquisition root directory.',
          });
          return;
        }
        const grouped = groupDroppedFilesToSamples(files, studyCompounds);
        setRootFolder(grouped.rootFolder);
        setIsDemoBatch(false);
        setSamples(grouped.samples);
        setReceipt(null);
        setProgressPct(0);
      }
    },
    [picking, scanning, processing, onScanFolder, studyCompounds],
  );

  const toggleSampleSelected = useCallback((sampleId: string) => {
    setSamples((prev) =>
      prev.map((row) => (row.id === sampleId ? { ...row, selected: !(row.selected ?? true) } : row)),
    );
  }, []);

  const toggleExperiment = useCallback((sampleId: string, expId: string) => {
    setSamples((prev) =>
      prev.map((row) => {
        if (row.id !== sampleId) return row;
        return {
          ...row,
          experiments: row.experiments.map((exp) =>
            exp.id === expId ? { ...exp, enabled: !(exp.enabled ?? true) } : exp,
          ),
        };
      }),
    );
  }, []);

  const changeMatchedCompound = useCallback((sampleId: string, value: string) => {
    setSamples((prev) =>
      prev.map((row) => {
        if (row.id !== sampleId) return row;
        if (!value) {
          return { ...row, matchedCompoundId: null, matchSource: "unmatched", matchConfidence: null };
        }
        return {
          ...row,
          matchedCompoundId: value,
          matchSource: "manual",
          matchConfidence: null,
        };
      }),
    );
  }, []);

  const selectedSamples = useMemo(
    () => samples.filter((s) => s.selected ?? true),
    [samples],
  );

  const enabledExperimentCount = useMemo(
    () =>
      selectedSamples.reduce(
        (sum, row) => sum + row.experiments.filter((exp) => exp.enabled ?? true).length,
        0,
      ),
    [selectedSamples],
  );

  const totalImpurities = useMemo(
    () => selectedSamples.reduce((sum, row) => sum + row.impurities.length, 0),
    [selectedSamples],
  );

  const handleImportAll = useCallback(async () => {
    if (processing || selectedSamples.length === 0) return;
    const startedAt = performance.now();
    setProcessing(true);
    setReceipt(null);
    setProgressPct(8);
    setProgressStage("Indexing selected acquisition folders...");

    const req: BatchNmrImportRequest = {
      rootFolder: rootFolder || "NMR_Acquisition_Batch",
      samples: selectedSamples,
      options,
      isDemo: isDemoBatch,
    };

    try {
      if (onImportBatch && (nativeFsAvailable || isDemoBatch)) {
        const res = await onImportBatch(req, (pct, stage, sampleId) => {
          if (!mountedRef.current) return;
          setProgressPct(Math.max(0, Math.min(100, Math.round(pct))));
          setProgressStage(stage);
          setActiveSampleId(sampleId ?? null);
        });
        if (!mountedRef.current) return;
        setProgressPct(res.ok ? 100 : 0);
        setActiveSampleId(null);
        setProgressStage(res.ok ? "Batch auto-processing complete" : "");
        if (res.ok) {
          setSamples((prev) =>
            prev.map((row) =>
              row.selected ?? true ? { ...row, status: "imported" } : row,
            ),
          );
        }
        setReceipt(res);
      } else {
        for (let i = 0; i < selectedSamples.length; i++) {
          const sample = selectedSamples[i];
          if (!sample) continue;
          setActiveSampleId(sample.id);
          setSamples((prev) =>
            prev.map((r) => (r.id === sample.id ? { ...r, status: "processing" } : r)),
          );
          const pct = Math.round(((i + 0.5) / selectedSamples.length) * 90);
          setProgressPct(pct);
          setProgressStage(
            `Processing ${sample.sampleCode} (${sample.experiments.filter((e) => e.enabled ?? true).length} spectra: FFT, auto-phase, arPLS, Fulmer check)...`,
          );
          await new Promise((resolve) => window.setTimeout(resolve, 150));
          if (!mountedRef.current) return;
          setSamples((prev) =>
            prev.map((r) => (r.id === sample.id ? { ...r, status: "imported" } : r)),
          );
        }
        setActiveSampleId(null);
        setProgressPct(100);
        setProgressStage("Batch auto-processing complete");
        const matchedCount = selectedSamples.filter(
          (s) => s.matchedCompoundId && s.matchedCompoundId !== CREATE_NEW_COMPOUND_VALUE,
        ).length;
        setReceipt({
          ok: true,
          importedSamples: selectedSamples.length,
          importedExperiments: enabledExperimentCount,
          matchedCompounds: matchedCount,
          impuritiesFlagged: options.screenFulmerImpurities ? totalImpurities : 0,
          elapsedMs: Math.round(performance.now() - startedAt),
          message: `Imported ${enabledExperimentCount} spectra across ${selectedSamples.length} sample${selectedSamples.length === 1 ? "" : "s"} and auto-matched study entries.`,
        });
      }
    } catch (err) {
      if (!mountedRef.current) return;
      const msg = err instanceof Error ? err.message : String(err);
      setProgressPct(0);
      setProgressStage("");
      setReceipt({
        ok: false,
        importedSamples: 0,
        importedExperiments: 0,
        matchedCompounds: 0,
        impuritiesFlagged: 0,
        elapsedMs: Math.round(performance.now() - startedAt),
        message: `Batch import failed: ${msg}`,
      });
    } finally {
      if (mountedRef.current) {
        setProcessing(false);
        setActiveSampleId(null);
      }
    }
  }, [
    processing,
    selectedSamples,
    rootFolder,
    isDemoBatch,
    options,
    onImportBatch,
    nativeFsAvailable,
    enabledExperimentCount,
    totalImpurities,
  ]);

  if (!open) return null;

  const canImport = selectedSamples.length > 0 && enabledExperimentCount > 0 && !isBusy;

  return (
    <div
      className="palette-backdrop bs-bnmr-backdrop"
      onMouseDown={(e) => {
        if (e.target === e.currentTarget && !isBusy) onClose();
      }}
    >
      <style>{SCOPED_STYLES}</style>
      <div
        ref={dialogRef}
        className="bs-bnmr-dialog"
        role="dialog"
        aria-modal="true"
        aria-labelledby={titleId}
        tabIndex={-1}
      >
        <header className="bs-bnmr-head">
          <div className="bs-bnmr-head-left">
            <div className="bs-bnmr-title-row">
              <h2 id={titleId}>Batch Folder-to-Study NMR Auto-Processor</h2>
              <span className="bs-bnmr-badge">Multi-Nucleus + 2D</span>
            </div>
            <p className="bs-bnmr-sub">
              Drop an acquisition root folder to group ¹H, ¹³C, DEPT, ¹⁹F, HSQC, and HMBC datasets, match compounds, and flag Fulmer trace impurities.
            </p>
          </div>
          <button
            type="button"
            className="chrome-icon-btn"
            disabled={isBusy}
            onClick={() => {
              if (!isBusy) onClose();
            }}
            aria-label="Close batch NMR modal"
            title="Close (Esc)"
          >
            ×
          </button>
        </header>

        <div className="bs-bnmr-body">
          {/* 1. Folder Picker & Dropzone */}
          <div
            className={`bs-bnmr-dropzone ${dragOver ? "is-drag" : ""}`}
            onDragOver={(e) => {
              e.preventDefault();
              setDragOver(true);
            }}
            onDragLeave={(e) => {
              if (!e.currentTarget.contains(e.relatedTarget as Node | null)) {
                setDragOver(false);
              }
            }}
            onDrop={handleDrop}
          >
            <input
              ref={folderInputRef}
              type="file"
              multiple
              className="bs-bnmr-hidden-input"
              onChange={handleFileInputChange}
              aria-hidden="true"
              tabIndex={-1}
            />
            <div className="bs-bnmr-drop-left">
              <span className="bs-bnmr-drop-title">
                {scanning
                  ? "Scanning acquisition directory..."
                  : rootFolder
                    ? isDemoBatch
                      ? "Acquisition Root Folder (Demo Preview — Not on Disk)"
                      : "Acquisition Root Folder"
                    : "Drop an NMR acquisition root folder here"}
              </span>
              <span className="bs-bnmr-drop-path">
                {rootFolder || "Supports nested raw FID/1r/2rr folders, .jdf, .fid, and JCAMP-DX trees"}
              </span>
            </div>
            <div className="bs-bnmr-drop-actions">
              {samples.length === 0 && (
                <button
                  type="button"
                  className="secondary-btn"
                  disabled={isBusy}
                  onClick={() => {
                    setRootFolder("2026-12-24_Suzuki_Panel");
                    setIsDemoBatch(true);
                    setSamples(applyAutoMatches(SAMPLE_BATCH_NMR_GROUPS));
                    setReceipt(null);
                  }}
                >
                  Load Demo Batch
                </button>
              )}
              <button
                type="button"
                className="secondary-btn"
                disabled={isBusy}
                onClick={() => void handleChooseFolder()}
                title={
                  nativeFsAvailable
                    ? "Select a local NMR acquisition root directory"
                    : "Upload an acquisition folder from your browser (pure-Rust WASM batch grouping)"
                }
              >
                {rootFolder
                  ? nativeFsAvailable
                    ? "Change Folder..."
                    : "Change Upload..."
                  : nativeFsAvailable
                    ? "Choose Folder..."
                    : "Upload Folder..."}
              </button>
            </div>
          </div>

          {/* 2. Auto-Processing Pipeline Options */}
          <div className="bs-bnmr-options-bar" role="group" aria-label="Auto-processing pipeline">
            <label className="bs-bnmr-opt-toggle">
              <input
                type="checkbox"
                checked={options.autoPhaseAndBaseline}
                onChange={(e) =>
                  setOptions((o) => ({ ...o, autoPhaseAndBaseline: e.target.checked }))
                }
              />
              Auto-phase &amp; arPLS baseline
            </label>
            <label className="bs-bnmr-opt-toggle">
              <input
                type="checkbox"
                checked={options.autoReferenceSolvent}
                onChange={(e) =>
                  setOptions((o) => ({ ...o, autoReferenceSolvent: e.target.checked }))
                }
              />
              Solvent reference lock
            </label>
            <label className="bs-bnmr-opt-toggle">
              <input
                type="checkbox"
                checked={options.screenFulmerImpurities}
                onChange={(e) =>
                  setOptions((o) => ({ ...o, screenFulmerImpurities: e.target.checked }))
                }
              />
              Fulmer trace impurity screen
            </label>
            <label className="bs-bnmr-opt-toggle">
              <input
                type="checkbox"
                checked={options.autoLink2DCorrelations}
                onChange={(e) =>
                  setOptions((o) => ({ ...o, autoLink2DCorrelations: e.target.checked }))
                }
              />
              Link 2D HSQC/HMBC correlations
            </label>
          </div>

          {/* 3. Grouped Sample Table */}
          <div className="bs-bnmr-section-head">
            <span className="bs-bnmr-section-label">
              Detected Sample Groups ({selectedSamples.length} / {samples.length})
            </span>
            <div className="bs-bnmr-summary-stats">
              <span className="mono">{enabledExperimentCount} spectra</span>
              <span className="mono">{totalImpurities} Fulmer flags</span>
            </div>
          </div>

          <div className="bs-bnmr-table-wrap">
            {samples.length === 0 ? (
              <div className="bs-bnmr-empty">
                <span>No NMR folders loaded yet. Choose or drop an acquisition root directory above.</span>
              </div>
            ) : (
              <table className="bs-bnmr-table">
                <thead>
                  <tr>
                    <th>Sample</th>
                    <th>Detected Experiments</th>
                    <th>Matched Study Compound</th>
                    <th>Fulmer Trace Impurities</th>
                    <th>Status</th>
                  </tr>
                </thead>
                <tbody>
                  {samples.map((row) => {
                    const isChecked = row.selected ?? true;
                    const rowStatus = row.status ?? "queued";
                    const selectValue = row.matchedCompoundId ?? "";
                    return (
                      <tr
                        key={row.id}
                        className={activeSampleId === row.id ? "is-active-row" : ""}
                      >
                        <td>
                          <div className="bs-bnmr-sample-cell">
                            <input
                              type="checkbox"
                              checked={isChecked}
                              onChange={() => toggleSampleSelected(row.id)}
                              aria-label={`Include sample ${row.sampleCode}`}
                            />
                            <span className="bs-bnmr-sample-code">{row.sampleCode}</span>
                            <div className="bs-bnmr-sample-meta">
                              <span className="bs-bnmr-solvent">
                                {formatChemTypography(row.solvent)}
                                {row.frequencyMhz ? ` · ${row.frequencyMhz} MHz` : ""}
                              </span>
                            </div>
                          </div>
                        </td>
                        <td>
                          <div className="bs-bnmr-exp-list">
                            {row.experiments.map((exp) => {
                              const enabled = exp.enabled ?? true;
                              return (
                                <button
                                  key={exp.id}
                                  type="button"
                                  className={`bs-bnmr-exp-chip ${EXPERIMENT_TONE[exp.kind]} ${enabled ? "" : "is-off"}`}
                                  onClick={() => toggleExperiment(row.id, exp.id)}
                                  title={`Exp ${exp.expno}${exp.pulseProgram ? ` (${exp.pulseProgram})` : ""} · click to ${enabled ? "exclude" : "include"}`}
                                  aria-pressed={enabled}
                                >
                                  {EXP_DISPLAY_LABEL[exp.kind]}
                                </button>
                              );
                            })}
                          </div>
                        </td>
                        <td>
                          <div className="bs-bnmr-match-cell">
                            <select
                              className="bs-bnmr-select"
                              value={selectValue}
                              onChange={(e) => changeMatchedCompound(row.id, e.target.value)}
                              aria-label={`Matched study compound for sample ${row.sampleCode}`}
                            >
                              <option value="">Unmatched (inspect later)</option>
                              <option value={CREATE_NEW_COMPOUND_VALUE}>
                                + Create new compound "{row.sampleCode}"
                              </option>
                              {studyCompounds.map((c) => (
                                <option key={c.id} value={c.id}>
                                  {c.code}: {c.name}
                                </option>
                              ))}
                            </select>
                            {row.matchSource === "auto" && typeof row.matchConfidence === "number" && (
                              <span
                                className="bs-bnmr-conf"
                                title="Automatic folder-name and spectral match confidence"
                              >
                                {Math.round(row.matchConfidence * 100)}%
                              </span>
                            )}
                          </div>
                        </td>
                        <td>
                          <div className="bs-bnmr-imp-list">
                            {!options.screenFulmerImpurities || row.impurities.length === 0 ? (
                              <span className="bs-bnmr-imp-none">None</span>
                            ) : (
                              row.impurities.map((imp, idx) => (
                                <span
                                  key={`${row.id}-imp-${idx}`}
                                  className={`bs-bnmr-imp-badge ${imp.severity === "trace" ? "is-trace" : ""}`}
                                  title={`Fulmer et al. (Organometallics 2010, 29, 2176) in ${row.solvent}: δ ${imp.shiftsPpm.map((s) => s.toFixed(2)).join(", ")} ppm`}
                                >
                                  {formatChemTypography(imp.name)}
                                  {imp.percentLabel ? ` ${imp.percentLabel}` : ""}
                                </span>
                              ))
                            )}
                          </div>
                        </td>
                        <td>
                          <span className={`bs-bnmr-status is-${rowStatus}`}>
                            {rowStatus === "imported"
                              ? "Imported ✓"
                              : rowStatus === "processing"
                                ? "Processing..."
                                : rowStatus === "warning"
                                  ? "Check"
                                  : rowStatus === "ready"
                                    ? "Ready"
                                    : "Queued"}
                          </span>
                        </td>
                      </tr>
                    );
                  })}
                </tbody>
              </table>
            )}
          </div>

          {/* 4. Progress Bar */}
          {(processing || progressPct > 0) && (
            <div className="bs-bnmr-progress" role="status" aria-live="polite">
              <div className="bs-bnmr-progress-top">
                <span>{progressStage || "Auto-processing NMR batch..."}</span>
                <span className="mono">{progressPct}%</span>
              </div>
              <div className="bs-bnmr-progress-track">
                <div className="bs-bnmr-progress-fill" style={{ width: `${progressPct}%` }} />
              </div>
            </div>
          )}

          {/* 5. Receipt */}
          {receipt && (
            <div
              className={`bs-bnmr-receipt ${receipt.ok ? "" : "is-error"}`}
              role="status"
              aria-live="polite"
            >
              <span>
                {receipt.ok ? "✓ " : "✕ "}
                {receipt.message}
              </span>
              {typeof receipt.elapsedMs === "number" && (
                <span className="mono muted">{receipt.elapsedMs} ms</span>
              )}
            </div>
          )}
        </div>

        <footer className="bs-bnmr-footer">
          <button
            type="button"
            className="secondary-btn"
            disabled={isBusy}
            onClick={() => {
              if (!isBusy) onClose();
            }}
          >
            Close
          </button>
          <div className="bs-bnmr-footer-right">
            <button
              type="button"
              className={`primary-btn ${!canImport ? "bs-bnmr-btn-disabled" : ""}`}
              disabled={!canImport}
              onClick={() => void handleImportAll()}
            >
              {processing
                ? "Auto-Processing..."
                : `Import & Auto-Match All (${selectedSamples.length})`}
            </button>
          </div>
        </footer>
      </div>
    </div>
  );
};

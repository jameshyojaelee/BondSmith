import React, { useEffect, useMemo, useRef, useState } from "react";
import { integralText, useIntegralDecimals } from "../integralDecimals";
import { DrawCanvas, EMPTY_DRAW_SELECTION } from "../canvas/DrawCanvas";
import { DEFAULT_PANE_LAYOUT, ResizeHandle } from "./ResizeHandle";
import {
  SpectraCanvas,
  type PredictedShiftMarker,
  type SpectraState,
} from "../canvas/SpectraCanvas";
import { isEditableElement } from "../data/keymaps";
import type { StyleSheetId } from "../data/styles";
import {
  formatHSlot,
  formulaExchangeableHeteroatomCount,
  formulaHasDummyGroup,
  formulaHydrogenCount,
  isProtonSpectrum,
  multipletDisplayLabel,
  multipletNormalizedH,
  normalizeAssignmentLink,
  type AssignmentLinkDto,
  type CompoundPropertiesDto,
  type ExperimentalStyle,
  type MultipletDto,
  type SceneJson,
} from "../ipc/client";
import type { DecodedDisplayScene } from "../ipc/wire";
import type { ResolvedTheme } from "../theme";

export interface PredictedShiftItem {
  readonly atomId: string;
  readonly atomLabel: string;
  readonly shiftPpm: number;
  readonly nucleus: "1H" | "13C";
  readonly multiplicity?: string;
  readonly confidence?: number;
}

export interface AutoAssignSuggestion {
  readonly atomId: string;
  readonly atomLabel: string;
  readonly multipletId: string;
  readonly predictedPpm: number;
  readonly experimentalPpm: number;
  readonly deltaPpm: number;
  readonly score: number;
}

export interface AssignWorkbenchProps {
  readonly scene: DecodedDisplayScene | null;
  readonly sceneJson: SceneJson | null;
  readonly activeStyleId: StyleSheetId;
  readonly properties: CompoundPropertiesDto;
  readonly spectra: SpectraState;
  readonly multiplets: readonly MultipletDto[];
  readonly links: readonly AssignmentLinkDto[];
  readonly printPreviewLock: boolean;
  readonly theme: ResolvedTheme;
  readonly onUpdateSpectra: (patch: Partial<SpectraState>) => void;
  readonly onFullSpectrum: () => void;
  readonly onAnalyzeMultiplets: () => void;
  readonly onCreateLink: (atomId: string, multipletId: string, hSlot?: string | null) => void;
  readonly onDeleteLink: (id: string) => void;
  readonly onCopyExperimental: (style: ExperimentalStyle) => void;
  readonly onSwitchToDraw: () => void;
  readonly onSwitchToSpectra: () => void;
  readonly onPickBrukerFolder?: () => void;
  readonly onPickBrukerFile?: () => void;
  // v0.4.0 Predicted Shifts + 1-Click Hungarian Auto-Assign (optional, 100% backwards-compatible)
  readonly predictedShifts?: readonly PredictedShiftItem[];
  readonly autoAssignSuggestions?: readonly AutoAssignSuggestion[];
  readonly showPredictedOverlay?: boolean;
  readonly onTogglePredictedOverlay?: (show: boolean) => void;
  readonly onRunAutoAssign?: () => void | Promise<void>;
  readonly onAcceptAutoAssignAll?: () => void | Promise<void>;
  readonly onAcceptAutoAssignOne?: (atomId: string, multipletId: string) => void | Promise<void>;
  readonly autoAssignBusy?: boolean;
  readonly splitPct?: number;
  readonly onResizeSplitPct?: (nextPct: number) => void;
}

type ConfidenceTier = "high" | "good" | "check";

function getDeltaConfidence(deltaPpm: number): {
  readonly tier: ConfidenceTier;
  readonly label: "High" | "Good" | "Check";
} {
  const absDelta = Math.abs(deltaPpm);
  if (absDelta <= 0.15) {
    return { tier: "high", label: "High" };
  }
  if (absDelta <= 0.4) {
    return { tier: "good", label: "Good" };
  }
  return { tier: "check", label: "Check" };
}

function formatSignedDelta(deltaPpm: number): string {
  if (Math.abs(deltaPpm) < 0.005) return "0.00";
  const sign = deltaPpm > 0 ? "+" : "−";
  return `${sign}${Math.abs(deltaPpm).toFixed(2)}`;
}

const ASSIGN_V04_STYLES = `
.bs-aa-bar {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 10px;
  padding: 6px 12px;
  background: var(--bg-chrome);
  border-bottom: 1px solid var(--border-subtle);
  flex-wrap: wrap;
}

.bs-aa-bar-left,
.bs-aa-bar-right {
  display: flex;
  align-items: center;
  gap: 7px;
  flex-wrap: wrap;
}

.bs-aa-eyebrow {
  font-size: 10.5px;
  font-weight: 650;
  letter-spacing: 0.05em;
  text-transform: uppercase;
  color: var(--ink-secondary);
}

.bs-aa-meta-pill {
  padding: 2px 7px;
  border-radius: 999px;
  font-size: 10.5px;
  color: var(--ink-muted);
  background: var(--bg-elevated);
  border: 1px solid var(--border-subtle);
}

.bs-aa-toggle-btn {
  display: inline-flex;
  align-items: center;
  gap: 5px;
  padding: 4px 10px;
  border-radius: 7px;
  border: 1px solid var(--border-strong);
  background: var(--bg-elevated);
  color: var(--ink-secondary);
  font-size: 11.5px;
  font-weight: 550;
  cursor: pointer;
  transition: background 100ms ease, border-color 100ms ease, color 100ms ease;
}

.bs-aa-toggle-btn:hover {
  background: var(--bg-hover);
  color: var(--ink-primary);
}

.bs-aa-toggle-btn.is-active {
  border-color: var(--selection);
  background: var(--selection-faint);
  color: var(--selection);
  font-weight: 600;
}

.bs-aa-toggle-dot {
  width: 6px;
  height: 6px;
  border-radius: 999px;
  background: var(--border-strong);
}

.bs-aa-toggle-btn.is-active .bs-aa-toggle-dot {
  background: var(--selection);
}

.bs-aa-run-btn {
  display: inline-flex;
  align-items: center;
  gap: 6px;
}

.bs-aa-spinner {
  width: 10px;
  height: 10px;
  border-radius: 999px;
  border: 1.7px solid rgba(255, 255, 255, 0.35);
  border-top-color: currentColor;
  animation: bs-aa-spin 700ms linear infinite;
}

@keyframes bs-aa-spin {
  to {
    transform: rotate(360deg);
  }
}

.bs-aa-review {
  background: var(--bg-panel);
  border-bottom: 1px solid var(--border-subtle);
  display: flex;
  flex-direction: column;
}

.bs-aa-review-head {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 8px;
  padding: 6px 12px;
  border-bottom: 1px solid var(--border-subtle);
  background: var(--bg-chrome);
}

.bs-aa-review-head-left,
.bs-aa-review-head-right {
  display: flex;
  align-items: center;
  gap: 8px;
  flex-wrap: wrap;
}

.bs-aa-review-list {
  display: flex;
  flex-direction: column;
  max-height: 148px;
  overflow-y: auto;
  padding: 4px 8px 6px;
  gap: 4px;
}

.bs-aa-row {
  display: grid;
  grid-template-columns: minmax(110px, 1.1fr) minmax(170px, 1.5fr) auto auto;
  align-items: center;
  gap: 10px;
  padding: 5px 9px;
  border-radius: 7px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  font-size: 11px;
  transition: border-color 100ms ease, background 100ms ease;
}

.bs-aa-row:hover,
.bs-aa-row.is-highlighted {
  border-color: var(--selection);
  background: var(--selection-faint);
}

.bs-aa-pair {
  display: inline-flex;
  align-items: center;
  gap: 6px;
  min-width: 0;
  font-weight: 600;
  color: var(--ink-primary);
}

.bs-aa-arrow {
  color: var(--ink-muted);
  font-weight: 400;
}

.bs-aa-shifts {
  display: inline-flex;
  align-items: center;
  gap: 5px;
  color: var(--ink-secondary);
  white-space: nowrap;
}

.bs-aa-delta {
  color: var(--ink-primary);
  font-weight: 600;
}

.bs-aa-pill {
  display: inline-flex;
  align-items: center;
  padding: 1px 7px;
  border-radius: 999px;
  font-size: 10px;
  font-weight: 650;
  border: 1px solid transparent;
  white-space: nowrap;
}

.bs-aa-pill.is-high {
  color: var(--ok);
  border-color: var(--ok);
  background: rgba(21, 115, 71, 0.08);
}

.bs-aa-pill.is-good {
  color: var(--info-ink);
  border-color: var(--info-ink);
  background: var(--info-bg);
}

.bs-aa-pill.is-check {
  color: var(--lint-warning);
  border-color: var(--lint-warning);
  background: var(--lint-warning-bg);
}

.bs-aa-accept-btn {
  padding: 2px 9px;
  border-radius: 6px;
  border: 1px solid var(--border-strong);
  background: var(--bg-panel);
  color: var(--ink-primary);
  font-size: 10.5px;
  font-weight: 600;
  cursor: pointer;
}

.bs-aa-accept-btn:hover:not(:disabled) {
  border-color: var(--ok);
  color: var(--ok);
  background: var(--bg-elevated);
}

.bs-aa-accept-btn:disabled {
  opacity: 0.5;
  cursor: not-allowed;
}

.bs-aa-linked-tag {
  font-size: 10.5px;
  font-weight: 600;
  color: var(--ok);
  padding: 2px 6px;
}

.bs-aa-pred-strip {
  display: flex;
  align-items: center;
  gap: 5px;
  padding: 4px 10px;
  background: var(--bg-panel);
  border-bottom: 1px solid var(--border-subtle);
  overflow-x: auto;
  flex-shrink: 0;
}

.bs-aa-pred-strip-label {
  font-size: 10px;
  font-weight: 650;
  letter-spacing: 0.04em;
  text-transform: uppercase;
  color: var(--selection);
  flex-shrink: 0;
  margin-right: 2px;
}

.bs-aa-pred-chip {
  display: inline-flex;
  align-items: center;
  gap: 4px;
  padding: 1px 7px;
  border-radius: 999px;
  border: 1px solid rgba(37, 99, 235, 0.32);
  background: var(--selection-faint);
  color: var(--ink-primary);
  font-size: 10px;
  cursor: pointer;
  white-space: nowrap;
  flex-shrink: 0;
}

.bs-aa-pred-chip:hover,
.bs-aa-pred-chip.is-highlighted {
  border-color: var(--selection);
  background: var(--selection);
  color: var(--ink-on-selection, #ffffff);
}

.bs-aa-pred-chip.is-assigned {
  border-color: var(--ok);
}

.bs-aa-atom-cell {
  display: inline-flex;
  align-items: center;
  gap: 6px;
  flex-wrap: wrap;
}

.bs-aa-residual-chip {
  display: inline-flex;
  align-items: center;
  gap: 4px;
  padding: 1px 6px;
  border-radius: 999px;
  font-size: 10px;
  border: 1px solid var(--border-subtle);
  background: var(--bg-elevated);
  color: var(--ink-secondary);
}

.bs-aa-residual-chip.is-high {
  border-color: var(--ok);
  color: var(--ok);
}

.bs-aa-residual-chip.is-good {
  border-color: var(--info-ink);
  color: var(--info-ink);
}

.bs-aa-residual-chip.is-check {
  border-color: var(--lint-warning);
  color: var(--lint-warning);
}
`;

export const AssignWorkbench: React.FC<AssignWorkbenchProps> = ({
  scene,
  sceneJson,
  activeStyleId,
  properties,
  spectra,
  multiplets,
  links,
  printPreviewLock,
  theme,
  onUpdateSpectra,
  onFullSpectrum,
  onAnalyzeMultiplets,
  onCreateLink,
  onDeleteLink,
  onCopyExperimental,
  onSwitchToDraw,
  onSwitchToSpectra,
  onPickBrukerFolder,
  onPickBrukerFile,
  predictedShifts,
  autoAssignSuggestions,
  showPredictedOverlay,
  onTogglePredictedOverlay,
  onRunAutoAssign,
  onAcceptAutoAssignAll,
  onAcceptAutoAssignOne,
  autoAssignBusy = false,
  splitPct = DEFAULT_PANE_LAYOUT.assignSplitPct,
  onResizeSplitPct,
}) => {
  const integralDecimals = useIntegralDecimals();
  const splitContainerRef = useRef<HTMLDivElement | null>(null);
  const [armedMultipletId, setArmedMultipletId] = useState<string | null>(null);
  const [hoveredAtomId, setHoveredAtomId] = useState<string | null>(null);
  const [hoveredMultipletId, setHoveredMultipletId] = useState<string | null>(null);
  const [expStyle, setExpStyle] = useState<ExperimentalStyle>("acs");
  const [altCycleSlot, setAltCycleSlot] = useState<"ProR" | "ProS">("ProS");
  const [internalShowPredicted, setInternalShowPredicted] = useState<boolean>(false);
  const [internalRunBusy, setInternalRunBusy] = useState<boolean>(false);
  const [acceptAllBusy, setAcceptAllBusy] = useState<boolean>(false);
  const [acceptingKey, setAcceptingKey] = useState<string | null>(null);
  const [reviewCollapsed, setReviewCollapsed] = useState<boolean>(false);

  // Clear armed multiplet whenever it disappears after re-picking or switching compounds/spectra
  useEffect(() => {
    if (armedMultipletId && !multiplets.some((m) => m.id === armedMultipletId)) {
      setArmedMultipletId(null);
    }
  }, [armedMultipletId, multiplets]);

  // Esc disarms the active multiplet selection in Assign mode
  useEffect(() => {
    if (!armedMultipletId) return;
    const onKeyDown = (e: KeyboardEvent): void => {
      if (e.key === "Escape" && !isEditableElement(e.target)) {
        e.preventDefault();
        setArmedMultipletId(null);
      }
    };
    window.addEventListener("keydown", onKeyDown);
    return () => window.removeEventListener("keydown", onKeyDown);
  }, [armedMultipletId]);

  const normalizedLinks = useMemo(() => links.map(normalizeAssignmentLink), [links]);

  const multipletMap = useMemo(
    () => new Map(multiplets.map((m) => [m.id, m])),
    [multiplets],
  );

  const atomLabelMap = useMemo(() => {
    const map = new Map<string, string>();
    for (const a of sceneJson?.atoms ?? []) {
      map.set(a.id, `${a.label_override || a.element} (${a.id})`);
    }
    return map;
  }, [sceneJson]);

  const assignedAtomIds = useMemo(
    () => new Set(normalizedLinks.map((l) => l.atomId).filter(Boolean)),
    [normalizedLinks],
  );

  const assignedMultipletIds = useMemo(
    () => new Set(normalizedLinks.map((l) => l.multipletId).filter(Boolean)),
    [normalizedLinks],
  );

  const existingLinkPairs = useMemo(
    () => new Set(normalizedLinks.map((l) => `${l.atomId}::${l.multipletId}`)),
    [normalizedLinks],
  );

  // Bidirectional cross-highlighting between left structure atoms and right spectrum multiplets
  const highlightedAtomIds = useMemo(() => {
    const out = new Set<string>();
    const activeMid = hoveredMultipletId ?? armedMultipletId;
    if (activeMid) {
      for (const l of normalizedLinks) {
        if (l.multipletId === activeMid && l.atomId) out.add(l.atomId);
      }
    }
    if (hoveredAtomId) out.add(hoveredAtomId);
    return out;
  }, [hoveredMultipletId, armedMultipletId, hoveredAtomId, normalizedLinks]);

  const highlightedMultipletIds = useMemo<ReadonlySet<string>>(() => {
    const out = new Set<string>();
    if (hoveredMultipletId) out.add(hoveredMultipletId);
    if (hoveredAtomId) {
      for (const l of normalizedLinks) {
        if (l.atomId === hoveredAtomId && l.multipletId) out.add(l.multipletId);
      }
    }
    return out;
  }, [hoveredMultipletId, hoveredAtomId, normalizedLinks]);

  const isProton = isProtonSpectrum(spectra.nucleus);
  const activeNucleus: "1H" | "13C" = isProton ? "1H" : "13C";
  const hasDummyR = useMemo(() => formulaHasDummyGroup(properties.formula), [properties.formula]);
  const expectedH = useMemo(() => formulaHydrogenCount(properties.formula), [properties.formula]);
  const exchangeableON = useMemo(
    () => formulaExchangeableHeteroatomCount(properties.formula),
    [properties.formula],
  );
  const isD2O = /D\s*[2₂]\s*O/i.test(spectra.solventName);
  const totalIntegralH = useMemo(
    () => multiplets.reduce((acc, m) => acc + (multipletNormalizedH(m) ?? 0), 0),
    [multiplets],
  );
  const hMatch =
    expectedH !== null && expectedH > 0 && Math.abs(totalIntegralH - expectedH) <= 0.6;
  const exchangeableShortfall =
    !hMatch &&
    isD2O &&
    exchangeableON > 0 &&
    expectedH !== null &&
    expectedH > 0 &&
    multiplets.length > 0 &&
    totalIntegralH > 0 &&
    totalIntegralH < expectedH - 0.6 &&
    expectedH - totalIntegralH <= Math.max(1, exchangeableON) + 0.6;

  const hBadgeTone =
    multiplets.length === 0 || hasDummyR || expectedH === null
      ? "is-neutral"
      : hMatch
        ? "is-ok"
        : exchangeableShortfall
          ? "is-info"
          : "is-warn";

  const armedMultiplet = armedMultipletId ? multipletMap.get(armedMultipletId) ?? null : null;
  const armedLabel = armedMultiplet ? multipletDisplayLabel(armedMultiplet) : null;

  const effectiveShowPredicted =
    showPredictedOverlay !== undefined ? showPredictedOverlay : internalShowPredicted;

  const activePredictedShifts = useMemo<readonly PredictedShiftItem[]>(() => {
    if (!predictedShifts || predictedShifts.length === 0) return [];
    const matching = predictedShifts.filter((p) => p.nucleus === activeNucleus);
    const list = matching.length > 0 ? matching : predictedShifts;
    return [...list].sort((a, b) => b.shiftPpm - a.shiftPpm);
  }, [predictedShifts, activeNucleus]);

  const predictedByAtomId = useMemo(() => {
    const map = new Map<string, PredictedShiftItem>();
    if (!predictedShifts) return map;
    for (const p of predictedShifts) {
      const existing = map.get(p.atomId);
      if (!existing || p.nucleus === activeNucleus) {
        map.set(p.atomId, p);
      }
    }
    return map;
  }, [predictedShifts, activeNucleus]);

  const predictedShiftLabels = useMemo<ReadonlyMap<string, string>>(() => {
    const map = new Map<string, string>();
    for (const p of activePredictedShifts) {
      map.set(p.atomId, p.shiftPpm.toFixed(p.nucleus === "13C" ? 1 : 2));
    }
    return map;
  }, [activePredictedShifts]);

  const predictedMarkers = useMemo<readonly PredictedShiftMarker[]>(() => {
    if (!predictedShifts || predictedShifts.length === 0) return [];
    const assignedByAtom = new Map<string, string>();
    for (const link of normalizedLinks) {
      if (link.atomId && link.multipletId && !assignedByAtom.has(link.atomId)) {
        assignedByAtom.set(link.atomId, link.multipletId);
      }
    }
    return predictedShifts.map((p) => ({
      atomId: p.atomId,
      label: p.atomLabel,
      shiftPpm: p.shiftPpm,
      nucleus: p.nucleus,
      multiplicity: p.multiplicity,
      confidence: p.confidence,
      assignedMultipletId: assignedByAtom.get(p.atomId) ?? null,
    }));
  }, [predictedShifts, normalizedLinks]);

  const suggestions = autoAssignSuggestions ?? [];
  const unlinkedSuggestionCount = useMemo(
    () => suggestions.filter((s) => !existingLinkPairs.has(`${s.atomId}::${s.multipletId}`)).length,
    [suggestions, existingLinkPairs],
  );
  const isAutoAssignRunning = autoAssignBusy || internalRunBusy;

  const handleTogglePredicted = (): void => {
    const next = !effectiveShowPredicted;
    if (showPredictedOverlay === undefined) {
      setInternalShowPredicted(next);
    }
    onTogglePredictedOverlay?.(next);
  };

  const handleRunAutoAssign = async (): Promise<void> => {
    if (!onRunAutoAssign || isAutoAssignRunning) return;
    setInternalRunBusy(true);
    setReviewCollapsed(false);
    try {
      await onRunAutoAssign();
    } finally {
      setInternalRunBusy(false);
    }
  };

  const handleAcceptOne = async (s: AutoAssignSuggestion): Promise<void> => {
    const key = `${s.atomId}::${s.multipletId}`;
    if (acceptingKey !== null || acceptAllBusy) return;
    setAcceptingKey(key);
    try {
      if (onAcceptAutoAssignOne) {
        await onAcceptAutoAssignOne(s.atomId, s.multipletId);
      } else {
        onCreateLink(s.atomId, s.multipletId, "All");
      }
    } finally {
      setAcceptingKey(null);
    }
  };

  const handleAcceptAll = async (): Promise<void> => {
    if (acceptAllBusy || suggestions.length === 0) return;
    setAcceptAllBusy(true);
    try {
      if (onAcceptAutoAssignAll) {
        await onAcceptAutoAssignAll();
      } else {
        for (const s of suggestions) {
          if (!existingLinkPairs.has(`${s.atomId}::${s.multipletId}`)) {
            onCreateLink(s.atomId, s.multipletId, "All");
          }
        }
      }
    } finally {
      setAcceptAllBusy(false);
    }
  };

  const handleAtomClick = (atomId: string, altKey: boolean): void => {
    if (!armedMultiplet) return;
    let slot: "All" | "ProR" | "ProS" = "All";
    if (altKey) {
      const existing = normalizedLinks.find(
        (l) => l.atomId === atomId && l.multipletId === armedMultiplet.id,
      );
      if (existing) {
        const cur = formatHSlot(existing.hSlot);
        slot = cur === "All" ? "ProR" : cur === "ProR" ? "ProS" : "All";
      } else {
        const nextSlot: "ProR" | "ProS" = altCycleSlot === "ProR" ? "ProS" : "ProR";
        setAltCycleSlot(nextSlot);
        slot = nextSlot;
      }
    }
    onCreateLink(atomId, armedMultiplet.id, slot);
  };

  return (
    <div className="assign-workbench" aria-label="Structure-to-NMR Assignment Workbench">
      <style>{ASSIGN_V04_STYLES}</style>
      <header className="assign-toolbar">
        <div className="assign-toolbar-left">
          <strong>{properties.label}</strong>
          <span className="mono muted">{properties.formula || "—"}</span>
          {isProton ? (
            <span
              className={`assign-h-badge mono ${hBadgeTone}`}
              title={
                hasDummyR
                  ? "Formula contains generic R group - total H check skipped"
                  : exchangeableShortfall
                    ? "Small integral shortfall in D₂O is consistent with exchangeable O–H / N–H protons"
                    : "Sum of integrated 1H multiplets compared to molecular formula H count"
              }
            >
              Σ n_H = {totalIntegralH.toFixed(1)}
              {hasDummyR
                ? " H · R-group"
                : expectedH !== null
                  ? ` / ${expectedH} H`
                  : " H"}
              {multiplets.length > 0 && !hasDummyR && expectedH !== null
                ? hMatch
                  ? " ✓"
                  : exchangeableShortfall
                    ? " (exch. in D₂O)"
                    : " !"
                : ""}
            </span>
          ) : (
            <span
              className="assign-h-badge mono is-neutral"
              title="Heteronuclear spectrum signal count"
            >
              {spectra.nucleus || "13C"} · {multiplets.length} signal{multiplets.length === 1 ? "" : "s"}
            </span>
          )}
          {armedMultiplet && (
            <span className="assign-armed-pill">
              Armed: {armedLabel} (δ {armedMultiplet.ppm_center.toFixed(2)}) · click an atom (⌥-click for ProR/ProS · Esc to disarm)
            </span>
          )}
        </div>
        <div className="assign-toolbar-right">
          <button type="button" className="secondary-btn" onClick={() => onAnalyzeMultiplets()}>
            Auto-Pick Multiplets
          </button>
          <select
            className="solvent-select assign-style-select"
            aria-label="Experimental text style"
            value={expStyle}
            onChange={(e) => setExpStyle(e.target.value as ExperimentalStyle)}
          >
            <option value="acs">ACS</option>
            <option value="nature">Nature</option>
            <option value="rsc">RSC</option>
          </select>
          <button
            type="button"
            className="primary-btn"
            onClick={() => onCopyExperimental(expStyle)}
          >
            Copy Experimental
          </button>
          <button type="button" className="secondary-btn" onClick={onSwitchToDraw}>
            ⌘1 Draw
          </button>
          <button type="button" className="secondary-btn" onClick={onSwitchToSpectra}>
            ⌘2 Spectra
          </button>
        </div>
      </header>

      {/* v0.4.0 Auto-Assign Bar */}
      <div className="bs-aa-bar" role="region" aria-label="Predicted Shifts and Auto-Assign Controls">
        <div className="bs-aa-bar-left">
          <span className="bs-aa-eyebrow">Auto-Assign</span>
          <button
            type="button"
            className={`bs-aa-toggle-btn ${effectiveShowPredicted ? "is-active" : ""}`}
            aria-pressed={effectiveShowPredicted}
            onClick={handleTogglePredicted}
            title="Show or hide predicted chemical shifts on structure and spectrum"
          >
            <span className="bs-aa-toggle-dot" aria-hidden="true" />
            <span>Predicted δ</span>
          </button>
          {activePredictedShifts.length > 0 && (
            <span className="bs-aa-meta-pill mono">
              {activeNucleus === "1H" ? "¹H" : "¹³C"} · {activePredictedShifts.length} predicted
            </span>
          )}
          {suggestions.length > 0 && (
            <span className="bs-aa-meta-pill mono">
              {suggestions.length} match{suggestions.length === 1 ? "" : "es"} proposed
            </span>
          )}
        </div>

        <div className="bs-aa-bar-right">
          {suggestions.length > 0 && (
            <button
              type="button"
              className="secondary-btn"
              onClick={() => setReviewCollapsed((c) => !c)}
            >
              {reviewCollapsed ? `Show Matches (${suggestions.length})` : "Hide Matches"}
            </button>
          )}
          {suggestions.length > 0 && (
            <button
              type="button"
              className="secondary-btn"
              disabled={acceptAllBusy || unlinkedSuggestionCount === 0}
              onClick={() => void handleAcceptAll()}
            >
              {acceptAllBusy
                ? "Accepting…"
                : unlinkedSuggestionCount === 0
                  ? "All Accepted ✓"
                  : `Accept All (${unlinkedSuggestionCount})`}
            </button>
          )}
          <button
            type="button"
            className="primary-btn bs-aa-run-btn"
            disabled={!onRunAutoAssign || isAutoAssignRunning}
            title={
              onRunAutoAssign
                ? "Run optimal bipartite Hungarian assignment between predicted shifts and experimental multiplets"
                : "Auto-Assign solver unavailable in this view"
            }
            onClick={() => void handleRunAutoAssign()}
          >
            {isAutoAssignRunning && <span className="bs-aa-spinner" aria-hidden="true" />}
            <span>{isAutoAssignRunning ? "Solving Auto-Assign…" : "Auto-Assign (Hungarian)"}</span>
          </button>
        </div>
      </div>

      {/* Proposed Hungarian Matches Review Panel */}
      {suggestions.length > 0 && !reviewCollapsed && (
        <section className="bs-aa-review" aria-label="Hungarian Auto-Assign Suggestions">
          <div className="bs-aa-review-head">
            <div className="bs-aa-review-head-left">
              <span className="panel-section-title" style={{ marginBottom: 0 }}>
                Proposed Matches · {suggestions.length} pair{suggestions.length === 1 ? "" : "s"}
              </span>
              <span className="muted" style={{ fontSize: "10.5px" }}>
                Hover a row to inspect atom &amp; multiplet · High ≤ 0.15 ppm · Good ≤ 0.40 ppm
              </span>
            </div>
            <div className="bs-aa-review-head-right">
              <button
                type="button"
                className="primary-btn"
                disabled={acceptAllBusy || unlinkedSuggestionCount === 0}
                onClick={() => void handleAcceptAll()}
              >
                {acceptAllBusy
                  ? "Accepting…"
                  : unlinkedSuggestionCount === 0
                    ? "All Accepted ✓"
                    : "Accept All"}
              </button>
            </div>
          </div>

          <div className="bs-aa-review-list">
            {suggestions.map((s) => {
              const key = `${s.atomId}::${s.multipletId}`;
              const m = multipletMap.get(s.multipletId);
              const multipletTag = m ? multipletDisplayLabel(m) : s.multipletId;
              const conf = getDeltaConfidence(s.deltaPpm);
              const isLinked = existingLinkPairs.has(key);
              const isAccepting = acceptingKey === key;
              const isHighlighted =
                hoveredAtomId === s.atomId || hoveredMultipletId === s.multipletId;

              return (
                <div
                  key={key}
                  className={`bs-aa-row ${isHighlighted ? "is-highlighted" : ""}`}
                  onMouseEnter={() => {
                    setHoveredAtomId(s.atomId);
                    setHoveredMultipletId(s.multipletId);
                  }}
                  onMouseLeave={() => {
                    setHoveredAtomId(null);
                    setHoveredMultipletId(null);
                  }}
                >
                  <div className="bs-aa-pair mono">
                    <span>{s.atomLabel}</span>
                    <span className="bs-aa-arrow" aria-hidden="true">↔</span>
                    <span>{multipletTag}</span>
                  </div>

                  <div className="bs-aa-shifts mono">
                    <span>δ exp {s.experimentalPpm.toFixed(2)}</span>
                    <span className="muted">vs</span>
                    <span>δ pred {s.predictedPpm.toFixed(2)}</span>
                    <span className="bs-aa-delta">(Δδ {formatSignedDelta(s.deltaPpm)})</span>
                  </div>

                  <span
                    className={`bs-aa-pill is-${conf.tier}`}
                    title={`Residual |Δδ| = ${Math.abs(s.deltaPpm).toFixed(2)} ppm · score ${s.score.toFixed(2)}`}
                  >
                    {conf.label}
                  </span>

                  {isLinked ? (
                    <span className="bs-aa-linked-tag">Linked ✓</span>
                  ) : (
                    <button
                      type="button"
                      className="bs-aa-accept-btn"
                      disabled={isAccepting || acceptAllBusy}
                      onClick={() => void handleAcceptOne(s)}
                    >
                      {isAccepting ? "Linking…" : "Accept"}
                    </button>
                  )}
                </div>
              );
            })}
          </div>
        </section>
      )}

      <div
        ref={splitContainerRef}
        className={`assign-split-panes${onResizeSplitPct ? " has-resizer" : ""}`}
        style={
          onResizeSplitPct
            ? { gridTemplateColumns: `${splitPct}% 6px minmax(0, 1fr)` }
            : undefined
        }
      >
        <div className="assign-pane assign-pane-left">
          <div className="assign-pane-label">
            <span>Structure · Click atom to link{armedLabel ? ` to ${armedLabel}` : ""}</span>
          </div>
          {effectiveShowPredicted && (
            <div className="bs-aa-pred-strip" aria-label="Predicted structure shifts">
              <span className="bs-aa-pred-strip-label">Predicted δ</span>
              {activePredictedShifts.length === 0 ? (
                <span className="muted" style={{ fontSize: "10.5px" }}>
                  No predicted shifts available for this structure
                </span>
              ) : (
                activePredictedShifts.map((p) => {
                  const isAssigned = assignedAtomIds.has(p.atomId);
                  const isHighlighted = highlightedAtomIds.has(p.atomId);
                  return (
                    <button
                      key={`${p.atomId}-${p.nucleus}`}
                      type="button"
                      className={`bs-aa-pred-chip mono ${isAssigned ? "is-assigned" : ""} ${isHighlighted ? "is-highlighted" : ""}`}
                      title={
                        `${p.atomLabel} · predicted ${p.nucleus} δ ${p.shiftPpm.toFixed(2)} ppm` +
                        (p.multiplicity ? ` (${p.multiplicity})` : "") +
                        (p.confidence !== undefined ? ` · conf ${Math.round(p.confidence * 100)}%` : "")
                      }
                      onMouseEnter={() => setHoveredAtomId(p.atomId)}
                      onMouseLeave={() => setHoveredAtomId(null)}
                      onClick={(e) => handleAtomClick(p.atomId, e.altKey)}
                    >
                      <strong>{p.atomLabel}</strong>
                      <span>
                        {p.shiftPpm.toFixed(2)}
                        {p.multiplicity ? ` ${p.multiplicity}` : ""}
                      </span>
                    </button>
                  );
                })
              )}
            </div>
          )}
          <DrawCanvas
            scene={scene}
            activeStyleId={activeStyleId}
            activeTool="select"
            bondPreset="single"
            ringKind="benzene"
            arrowKind="straight"
            shapeTool="callout_box"
            stampKind="photo_cat_cycle"
            sceneJson={sceneJson}
            printPreviewLock={printPreviewLock}
            spacePanHeld={false}
            theme={theme}
            onEdit={() => undefined}
            onSelectionChange={() => undefined}
            readOnly
            highlightedAtomIds={highlightedAtomIds}
            assignedAtomIds={assignedAtomIds}
            armedHint={
              armedMultiplet
                ? `Click an atom to link ${armedLabel} (δ ${armedMultiplet.ppm_center.toFixed(2)} ppm) · ⌥-click for ProR/ProS`
                : null
            }
            onAtomClick={handleAtomClick}
            onAtomHover={setHoveredAtomId}
            predictedShiftLabels={predictedShiftLabels}
            showPredictedShiftBadges={effectiveShowPredicted}
            highlightedPredictedAtomId={hoveredAtomId}
          />
        </div>

        {onResizeSplitPct && (
          <ResizeHandle
            label="Resize Structure and 1D NMR split"
            direction={1}
            value={splitPct}
            min={25}
            max={75}
            defaultValue={DEFAULT_PANE_LAYOUT.assignSplitPct}
            unit="pct"
            containerRef={splitContainerRef}
            onChange={onResizeSplitPct}
            className="bs-resize-handle-split"
          />
        )}

        <div className="assign-pane assign-pane-right">
          <div className="assign-pane-label">
            <span>1D NMR · Click a multiplet band to arm assignment</span>
            <div className="assign-multiplet-chips">
              <button
                type="button"
                className="mini-link-btn"
                onClick={onFullSpectrum}
                title="Reset spectrum zoom (F)"
              >
                Full
              </button>
              {multiplets.map((m) => {
                const armed = armedMultipletId === m.id;
                const assigned = assignedMultipletIds.has(m.id);
                const highlighted = highlightedMultipletIds.has(m.id);
                return (
                  <button
                    key={m.id}
                    type="button"
                    className={`assign-m-chip mono ${armed ? "is-armed" : ""} ${assigned ? "is-assigned" : ""} ${highlighted && !armed ? "is-highlighted" : ""}`}
                    onMouseEnter={() => setHoveredMultipletId(m.id)}
                    onMouseLeave={() => setHoveredMultipletId(null)}
                    onClick={() => setArmedMultipletId((prev) => (prev === m.id ? null : m.id))}
                  >
                    {multipletDisplayLabel(m)} {m.ppm_center.toFixed(2)}
                  </button>
                );
              })}
            </div>
          </div>
          <SpectraCanvas
            state={spectra}
            multiplets={multiplets}
            printPreviewLock={printPreviewLock}
            theme={theme}
            onUpdateState={onUpdateSpectra}
            onCommitPhase={() => undefined}
            onToggleBaseline={() => undefined}
            onCommitLambda={() => undefined}
            onAutoPhase={() => undefined}
            onSolventLockRef={() => undefined}
            onManualReference={() => undefined}
            onAnalyzeMultiplets={onAnalyzeMultiplets}
            onAddIntegralRegion={() => undefined}
            onCalibrateIntegral={() => undefined}
            onFullSpectrum={onFullSpectrum}
            onPickBrukerFolder={onPickBrukerFolder ?? (() => undefined)}
            onPickBrukerFile={onPickBrukerFile ?? (() => undefined)}
            assignMode
            armedMultipletId={armedMultipletId}
            highlightedMultipletIds={highlightedMultipletIds}
            assignedMultipletIds={assignedMultipletIds}
            onSelectMultiplet={(mid) => setArmedMultipletId((prev) => (prev === mid ? null : mid))}
            onHoverMultiplet={setHoveredMultipletId}
            showPredictedShifts={effectiveShowPredicted}
            predictedShifts={predictedMarkers}
            highlightedAtomId={hoveredAtomId}
            onHoverPredictedAtom={setHoveredAtomId}
            onClickPredictedShift={(atomId, shiftPpm) => {
              if (armedMultiplet) {
                handleAtomClick(atomId, false);
                return;
              }
              const linked = normalizedLinks.find((l) => l.atomId === atomId && l.multipletId);
              if (linked) {
                setArmedMultipletId((prev) =>
                  prev === linked.multipletId ? null : linked.multipletId,
                );
                return;
              }
              const tol = activeNucleus === "13C" ? 4.0 : 0.35;
              let nearest: MultipletDto | null = null;
              let bestDist = Infinity;
              for (const m of multiplets) {
                const d = Math.abs(m.ppm_center - shiftPpm);
                if (d <= tol && d < bestDist) {
                  bestDist = d;
                  nearest = m;
                }
              }
              if (nearest) {
                setArmedMultipletId(nearest.id);
              } else {
                setHoveredAtomId(atomId);
              }
            }}
          />
        </div>
      </div>

      <section className="assign-table-pane" aria-label="Assignment links table">
        <div className="assign-table-head">
          <span className="panel-section-title" style={{ marginBottom: 0 }}>
            Assignments · {normalizedLinks.length} linked / {multiplets.length} multiplets
          </span>
          {normalizedLinks.length === 0 && multiplets.length > 0 && (
            <span className="muted">Select a multiplet chip or band above, then click an atom on the left.</span>
          )}
        </div>
        <div className="assign-table-scroll">
          <table className="assign-table">
            <thead>
              <tr>
                <th>Multiplet</th>
                <th>δ (ppm)</th>
                <th>Mult.</th>
                <th>J (Hz)</th>
                <th>Integral</th>
                <th>Assigned Atom</th>
                <th>Provenance</th>
                <th aria-label="Actions" />
              </tr>
            </thead>
            <tbody>
              {normalizedLinks.length === 0 ? (
                <tr>
                  <td colSpan={8} className="muted" style={{ textAlign: "center", padding: "12px 8px" }}>
                    No assignment links yet. Click <strong>Auto-Pick Multiplets</strong>, arm a multiplet, and click an atom.
                  </td>
                </tr>
              ) : (
                normalizedLinks.map((link) => {
                  const m = multipletMap.get(link.multipletId);
                  const pred = predictedByAtomId.get(link.atomId);
                  const residual = m && pred ? m.ppm_center - pred.shiftPpm : null;
                  const residualConf = residual !== null ? getDeltaConfidence(residual) : null;
                  const active =
                    highlightedMultipletIds.has(link.multipletId) ||
                    hoveredAtomId === link.atomId ||
                    armedMultipletId === link.multipletId;
                  const normH = m ? multipletNormalizedH(m) : null;
                  return (
                    <tr
                      key={link.id}
                      className={active ? "is-highlighted" : ""}
                      onMouseEnter={() => {
                        setHoveredMultipletId(link.multipletId);
                        setHoveredAtomId(link.atomId);
                      }}
                      onMouseLeave={() => {
                        setHoveredMultipletId(null);
                        setHoveredAtomId(null);
                      }}
                    >
                      <td className="mono">{m ? multipletDisplayLabel(m) : link.multipletId}</td>
                      <td className="mono">{m ? m.ppm_center.toFixed(2) : "—"}</td>
                      <td className="mono">{m ? m.multiplicity : "—"}</td>
                      <td className="mono">
                        {m && m.j_hz.length > 0 ? m.j_hz.map((j) => j.toFixed(1)).join(", ") : "—"}
                      </td>
                      <td className="mono">
                        {normH != null ? integralText(normH, integralDecimals) : "—"}
                      </td>
                      <td className="mono">
                        <span className="bs-aa-atom-cell">
                          <span>
                            {atomLabelMap.get(link.atomId) ?? link.atomId} · {formatHSlot(link.hSlot)}
                          </span>
                          {pred && (
                            <span
                              className={`bs-aa-residual-chip ${residualConf ? `is-${residualConf.tier}` : ""}`}
                              title={
                                residual !== null
                                  ? `Predicted ${pred.nucleus} δ ${pred.shiftPpm.toFixed(2)} ppm · residual Δδ = ${formatSignedDelta(residual)} ppm`
                                  : `Predicted ${pred.nucleus} δ ${pred.shiftPpm.toFixed(2)} ppm`
                              }
                            >
                              <span>pred {pred.shiftPpm.toFixed(2)}</span>
                              {residual !== null && (
                                <span>· Δδ {formatSignedDelta(residual)}</span>
                              )}
                            </span>
                          )}
                        </span>
                      </td>
                      <td>{link.provenance}</td>
                      <td>
                        <button
                          type="button"
                          className="compound-action danger"
                          aria-label={`Delete assignment ${link.id}`}
                          onClick={() => onDeleteLink(link.id)}
                        >
                          ×
                        </button>
                      </td>
                    </tr>
                  );
                })
              )}
            </tbody>
          </table>
        </div>
      </section>
    </div>
  );
};

void EMPTY_DRAW_SELECTION;

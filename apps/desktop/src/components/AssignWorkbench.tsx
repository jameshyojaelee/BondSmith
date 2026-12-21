import React, { useEffect, useMemo, useState } from "react";
import { DrawCanvas, EMPTY_DRAW_SELECTION } from "../canvas/DrawCanvas";
import { SpectraCanvas, type SpectraState } from "../canvas/SpectraCanvas";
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
}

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
}) => {
  const [armedMultipletId, setArmedMultipletId] = useState<string | null>(null);
  const [hoveredAtomId, setHoveredAtomId] = useState<string | null>(null);
  const [hoveredMultipletId, setHoveredMultipletId] = useState<string | null>(null);
  const [expStyle, setExpStyle] = useState<ExperimentalStyle>("acs");
  const [altCycleSlot, setAltCycleSlot] = useState<"ProR" | "ProS">("ProS");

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
      <header className="assign-toolbar">
        <div className="assign-toolbar-left">
          <strong>{properties.label}</strong>
          <span className="mono muted">{properties.formula || "—"}</span>
          {isProton ? (
            <span
              className={`assign-h-badge mono ${hBadgeTone}`}
              title={
                hasDummyR
                  ? "Formula contains generic R group — total H check skipped"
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

      <div className="assign-split-panes">
        <div className="assign-pane assign-pane-left">
          <div className="assign-pane-label">
            <span>Structure · Click atom to link{armedLabel ? ` to ${armedLabel}` : ""}</span>
          </div>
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
          />
        </div>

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
            onPickBrukerFolder={() => undefined}
            onPickBrukerFile={() => undefined}
            assignMode
            armedMultipletId={armedMultipletId}
            highlightedMultipletIds={highlightedMultipletIds}
            assignedMultipletIds={assignedMultipletIds}
            onSelectMultiplet={(mid) => setArmedMultipletId((prev) => (prev === mid ? null : mid))}
            onHoverMultiplet={setHoveredMultipletId}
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
                <th>Integral H</th>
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
                        {isProton && normH != null ? `${normH.toFixed(1)}H` : "—"}
                      </td>
                      <td className="mono">
                        {atomLabelMap.get(link.atomId) ?? link.atomId} · {formatHSlot(link.hSlot)}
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

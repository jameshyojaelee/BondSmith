import React, { useState } from "react";
import type {
  AlignMode,
  CompoundPropertiesDto,
  CopyProfileId,
  SceneJson,
  StructureWarningDto,
  StylePatch,
} from "../ipc/client";
import { selectionCount, type DrawSelection } from "../canvas/DrawCanvas";
import { ClearIcon, ExportIcon } from "./Icons";
import { SchemeStylePanel } from "./SchemeStylePanel";

export interface DrawInspectorProps {
  readonly properties: CompoundPropertiesDto;
  readonly activeCopyProfile: CopyProfileId;
  readonly selection: DrawSelection;
  readonly atomCount: number;
  readonly smilesInputRef?: React.RefObject<HTMLInputElement | null>;
  readonly onSubmitSmiles: (smiles: string, replace: boolean) => void;
  readonly onCopyProfile: (profile: CopyProfileId) => void;
  readonly onOpenExportOptions: () => void;
  readonly onOpenInFigsmith: () => void;
  readonly onClearCanvas: () => void;
  readonly onDeleteSelection: () => void;
  readonly sceneJson: SceneJson | null;
  readonly onStyle: (patch: StylePatch) => void;
  readonly onShadeRing: (fillHex: string) => void;
  readonly onAlign: (mode: AlignMode) => void;
  readonly onDuplicate: () => void;
  readonly warnings: readonly StructureWarningDto[];
  readonly showWarnings: boolean;
  readonly focusedWarningId: string | null;
  readonly structureCheckRef?: React.RefObject<HTMLElement | null>;
  readonly onToggleWarnings: () => void;
  readonly onFocusWarning: (warning: StructureWarningDto) => void;
  readonly onApplyLintFix: (warning: StructureWarningDto) => void;
  readonly onAskAiAboutWarning: (warning?: StructureWarningDto) => void;
}

/** Human-readable selection count: shows atoms (without double-counting bonds) or scheme object count. */
function formatSelectionDeleteLabel(sel: DrawSelection): string {
  const parts: string[] = [];
  if (sel.atoms.length > 0) {
    parts.push(`${sel.atoms.length} atom${sel.atoms.length === 1 ? "" : "s"}`);
  } else if (sel.bonds.length > 0) {
    parts.push(`${sel.bonds.length} bond${sel.bonds.length === 1 ? "" : "s"}`);
  }
  const objs = sel.arrows.length + sel.texts.length + sel.shapes.length + sel.stamps.length;
  if (objs > 0) {
    parts.push(`${objs} object${objs === 1 ? "" : "s"}`);
  }
  return parts.length > 0 ? `Delete selection (${parts.join(" + ")})` : "Delete selection";
}

export const DrawInspector: React.FC<DrawInspectorProps> = React.memo(({
  properties,
  activeCopyProfile,
  selection,
  atomCount,
  smilesInputRef,
  onSubmitSmiles,
  onCopyProfile,
  onOpenExportOptions,
  onOpenInFigsmith,
  onClearCanvas,
  onDeleteSelection,
  sceneJson,
  onStyle,
  onShadeRing,
  onAlign,
  onDuplicate,
  warnings,
  showWarnings,
  focusedWarningId,
  structureCheckRef,
  onToggleWarnings,
  onFocusWarning,
  onApplyLintFix,
  onAskAiAboutWarning,
}) => {
  const [smilesDraft, setSmilesDraft] = useState<string>("");
  const [replaceOnSmiles, setReplaceOnSmiles] = useState<boolean>(false);
  const [propsExpanded, setPropsExpanded] = useState<boolean>(false);
  const [copyMenuOpen, setCopyMenuOpen] = useState<boolean>(false);

  const handleSubmit = (e: React.FormEvent<HTMLFormElement>): void => {
    e.preventDefault();
    onSubmitSmiles(smilesDraft.trim(), replaceOnSmiles);
  };

  const noAtoms = atomCount === 0;
  const hasSchemeObjects =
    (sceneJson?.arrows?.length ?? 0) > 0 ||
    (sceneJson?.text_boxes?.length ?? 0) > 0 ||
    (sceneJson?.shapes?.length ?? 0) > 0 ||
    (sceneJson?.stamps?.length ?? 0) > 0;
  const canvasEmpty = noAtoms && !hasSchemeObjects;
  const selCount = selectionCount(selection);
  const hasSelection = selCount > 0;
  const rdkitPending = !properties.rdkit_ready && !noAtoms;

  const activeCopyLabel =
    activeCopyProfile === "ms_office_svg_first"
      ? "Copy · MS Office (SVG)"
      : activeCopyProfile === "canonical_smiles"
        ? "Copy · Canonical SMILES"
        : activeCopyProfile === "inchikey_text"
          ? "Copy · InChIKey"
          : "Copy · Universal (PDF 1.4)";

  return (
    <aside className="inspector" aria-label="Structure inspector">
      {hasSelection && (
        <SchemeStylePanel
          selection={selection}
          scene={sceneJson}
          onStyle={onStyle}
          onShadeRing={onShadeRing}
          onAlign={onAlign}
          onDuplicate={onDuplicate}
        />
      )}

      <section className="inspector-section">
        <div className="inspector-section-head">
          <div className="panel-section-title">Properties · {properties.label}</div>
          {hasSelection && !noAtoms && (
            <button
              type="button"
              className="mini-link-btn"
              onClick={() => setPropsExpanded((v) => !v)}
            >
              {propsExpanded ? "Collapse" : "Details"}
            </button>
          )}
        </div>
        {noAtoms ? (
          <p className="inspector-caption">
            {hasSchemeObjects
              ? "Scheme-only canvas (0 atoms). Add a molecule with Benzene (J) or Bond (X) for live mass/SMILES."
              : <>Empty canvas. Pick <strong>Benzene</strong> (J) and click anywhere, or drag with <strong>Bond</strong> (X).</>}
          </p>
        ) : hasSelection && !propsExpanded ? (
          <div className="prop-summary-line mono">
            <strong>{properties.formula}</strong> · MW {properties.ciaaw_mw.toFixed(2)} · [M+H]⁺ {properties.esi_m_plus_h.toFixed(4)}
          </div>
        ) : (
          <dl className="prop-grid">
            <dt>Formula</dt>
            <dd className="mono emphasis">{properties.formula}</dd>
            <dt>CIAAW 2021 MW</dt>
            <dd className="mono">{properties.ciaaw_mw.toFixed(3)}</dd>
            <dt>CODATA Exact Mass</dt>
            <dd className="mono">{properties.codata_exact_mass.toFixed(6)}</dd>
            <dt>[M + H]⁺</dt>
            <dd className="mono">{properties.esi_m_plus_h.toFixed(5)}</dd>
            <dt>[M + Na]⁺</dt>
            <dd className="mono">{properties.esi_m_plus_na.toFixed(5)}</dd>
            <dt>[M − H]⁻</dt>
            <dd className="mono">{properties.esi_m_minus_h.toFixed(5)}</dd>
            {properties.cip_labels.length > 0 && (
              <>
                <dt>CIP Stereo</dt>
                <dd className="mono small-wrap">{properties.cip_labels.join(", ")}</dd>
              </>
            )}
            <dt>SMILES</dt>
            <dd className="mono small-wrap">{properties.smiles || (rdkitPending ? "computing…" : "—")}</dd>
            <dt>InChIKey</dt>
            <dd className="mono small-wrap">{properties.inchi_key}</dd>
          </dl>
        )}
        <div className="inspector-row-actions">
          {hasSelection && (
            <button type="button" className="secondary-btn danger" onClick={onDeleteSelection}>
              {formatSelectionDeleteLabel(selection)}
            </button>
          )}
          <button
            type="button"
            className="secondary-btn"
            onClick={onClearCanvas}
            disabled={canvasEmpty}
            title="⌥⌘⌫ · undo with ⌘Z"
          >
            <ClearIcon size={12} /> Clear canvas
          </button>
        </div>
      </section>

      <section
        ref={structureCheckRef}
        className="inspector-section structure-check-section"
        aria-label="Structure Check"
        data-warning-count={warnings.length}
      >
        {warnings.length === 0 ? (
          <div className="structure-check-clean-row">
            <span className="lint-ok-text">✓ Structure Check · No valence or stereo issues</span>
            <button
              type="button"
              className="mini-link-btn"
              onClick={() => onAskAiAboutWarning(undefined)}
              title="Ask your connected AI for a deeper review (tautomerism, stereochemistry, synthetic feasibility)"
            >
              Ask AI
            </button>
          </div>
        ) : (
          <>
            <div className="inspector-section-head">
              <div className="panel-section-title">Structure Check ({warnings.length})</div>
              <div className="structure-check-head-actions">
                <button
                  type="button"
                  className="mini-link-btn"
                  onClick={onToggleWarnings}
                  title="Toggle on-canvas warning halos"
                >
                  {showWarnings ? "Hide" : "Show"}
                </button>
                <button
                  type="button"
                  className="mini-link-btn"
                  onClick={() => onAskAiAboutWarning(undefined)}
                  title="Ask your connected AI to review all structure warnings"
                >
                  Ask AI (All)
                </button>
              </div>
            </div>
            <div className="lint-list">
              {warnings.map((w) => (
                <div
                  key={w.id}
                  className={`lint-card is-${w.severity} ${focusedWarningId === w.id ? "is-focused" : ""}`}
                  data-warning-id={w.id}
                  data-warning-code={w.code}
                  role="button"
                  tabIndex={0}
                  onClick={() => onFocusWarning(w)}
                  onKeyDown={(e) => {
                    if (e.key === "Enter" || e.key === " ") {
                      e.preventDefault();
                      onFocusWarning(w);
                    }
                  }}
                >
                  <div className="lint-card-head">
                    <span className={`lint-sev-dot is-${w.severity}`} aria-hidden="true" />
                    <span className="lint-card-title" title={w.title}>
                      {w.title}
                    </span>
                    <span className="lint-cat-badge">{w.category}</span>
                  </div>
                  <p className="lint-card-msg">{w.message}</p>
                  <div className="lint-card-actions" onClick={(e) => e.stopPropagation()}>
                    {w.can_auto_fix && (
                      <button
                        type="button"
                        className="lint-fix-btn"
                        title={w.fix_hint || "Apply 1-click deterministic fix"}
                        onClick={() => onApplyLintFix(w)}
                      >
                        Fix
                      </button>
                    )}
                    <button
                      type="button"
                      className="lint-ai-btn"
                      onClick={() => onAskAiAboutWarning(w)}
                      title="Ask your connected AI to explain and resolve this warning"
                    >
                      Ask My AI
                    </button>
                  </div>
                </div>
              ))}
            </div>
          </>
        )}
      </section>

      <section className="inspector-section">
        <div className="panel-section-title">Copy as…</div>
        <div className="copy-split-row">
          <button
            type="button"
            className="copy-btn is-active copy-split-main"
            onClick={() => onCopyProfile(activeCopyProfile)}
            disabled={canvasEmpty}
          >
            <span>{activeCopyLabel}</span>
            <kbd>⌘C</kbd>
          </button>
          <button
            type="button"
            className="secondary-btn copy-split-toggle"
            aria-label="More copy formats"
            aria-expanded={copyMenuOpen}
            onClick={() => setCopyMenuOpen((v) => !v)}
          >
            ▾
          </button>
        </div>
        {copyMenuOpen && (
          <div className="action-stack" style={{ marginTop: 6 }}>
            <button
              type="button"
              className={`copy-btn ${activeCopyProfile === "universal_mac_pdf14" ? "is-active" : ""}`}
              onClick={() => {
                onCopyProfile("universal_mac_pdf14");
                setCopyMenuOpen(false);
              }}
              disabled={canvasEmpty}
            >
              <span>Vector · Universal (PDF 1.4)</span>
              <kbd>⌘C</kbd>
            </button>
            <button
              type="button"
              className={`copy-btn ${activeCopyProfile === "ms_office_svg_first" ? "is-active" : ""}`}
              onClick={() => {
                onCopyProfile("ms_office_svg_first");
                setCopyMenuOpen(false);
              }}
              disabled={canvasEmpty}
            >
              <span>Vector · MS Office (SVG-first)</span>
              <kbd>⇧⌥⌘C</kbd>
            </button>
            <button
              type="button"
              className={`copy-btn ${activeCopyProfile === "canonical_smiles" ? "is-active" : ""}`}
              onClick={() => {
                onCopyProfile("canonical_smiles");
                setCopyMenuOpen(false);
              }}
              disabled={noAtoms}
            >
              <span>Canonical SMILES (live)</span>
              <kbd>⌥⌘C</kbd>
            </button>
            <button
              type="button"
              className={`copy-btn ${activeCopyProfile === "inchikey_text" ? "is-active" : ""}`}
              onClick={() => {
                onCopyProfile("inchikey_text");
                setCopyMenuOpen(false);
              }}
              disabled={noAtoms}
            >
              <span>InChIKey</span>
              <kbd>⇧⌘C</kbd>
            </button>
          </div>
        )}
      </section>

      <section className="inspector-section">
        <div className="panel-section-title">Insert SMILES → CoordGen 2D</div>
        <form onSubmit={handleSubmit} className="smiles-form">
          <input
            ref={smilesInputRef}
            type="text"
            className="mono-input"
            value={smilesDraft}
            onChange={(e) => setSmilesDraft(e.target.value)}
            placeholder="e.g. c1ccc2ccccc2c1"
            aria-label="SMILES input"
            spellCheck={false}
          />
          <label className="inspector-checkbox">
            <input
              type="checkbox"
              checked={replaceOnSmiles}
              onChange={(e) => setReplaceOnSmiles(e.target.checked)}
            />
            <span>Replace current structure</span>
          </label>
          <button type="submit" className="primary-btn">
            {replaceOnSmiles ? "Replace with 2D" : "Insert at Canvas"}
          </button>
        </form>
      </section>

      <section className="inspector-section">
        <div className="panel-section-title">Export &amp; Hand-Off</div>
        <div className="inspector-row-actions">
          <button
            type="button"
            className="secondary-btn"
            onClick={onOpenExportOptions}
            disabled={canvasEmpty}
            title="Export Options (⇧⌘E)"
          >
            <ExportIcon /> Export Options…
          </button>
          <button
            type="button"
            className="secondary-btn"
            onClick={onOpenInFigsmith}
            disabled={canvasEmpty}
          >
            Open in FigSmith…
          </button>
        </div>
      </section>
    </aside>
  );
});

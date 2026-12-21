import React, { useState } from "react";
import { CANONICAL_STYLES, type StyleSheetId } from "../data/styles";
import type {
  AlignMode,
  CompoundPropertiesDto,
  CopyProfileId,
  ExportFormat,
  SceneJson,
  SchemeTemplateInfo,
  StylePatch,
} from "../ipc/client";
import { selectionCount, type DrawSelection } from "../canvas/DrawCanvas";
import { ClearIcon, ExportIcon, OpenIcon, SaveIcon } from "./Icons";
import { SchemeStylePanel, SchemeTemplateMenu } from "./SchemeStylePanel";

export interface DrawInspectorProps {
  readonly properties: CompoundPropertiesDto;
  readonly activeStyleId: StyleSheetId;
  readonly activeCopyProfile: CopyProfileId;
  readonly selection: DrawSelection;
  readonly atomCount: number;
  readonly onSubmitSmiles: (smiles: string) => void;
  readonly onChangeStyle: (styleId: StyleSheetId) => void;
  readonly onCopyProfile: (profile: CopyProfileId) => void;
  readonly onSave: (saveAs: boolean) => void;
  readonly onOpen: () => void;
  readonly onExport: (format: ExportFormat) => void;
  readonly onClearCanvas: () => void;
  readonly onDeleteSelection: () => void;
  readonly sceneJson: SceneJson | null;
  readonly onStyle: (patch: StylePatch) => void;
  readonly onShadeRing: (fillHex: string) => void;
  readonly onAlign: (mode: AlignMode) => void;
  readonly onDuplicate: () => void;
  readonly onInsertScheme: (templateId: SchemeTemplateInfo["id"]) => void;
}

export const DrawInspector: React.FC<DrawInspectorProps> = ({
  properties,
  activeStyleId,
  activeCopyProfile,
  selection,
  atomCount,
  onSubmitSmiles,
  onChangeStyle,
  onCopyProfile,
  onSave,
  onOpen,
  onExport,
  onClearCanvas,
  onDeleteSelection,
  sceneJson,
  onStyle,
  onShadeRing,
  onAlign,
  onDuplicate,
  onInsertScheme,
}) => {
  const [smilesDraft, setSmilesDraft] = useState<string>("");

  const handleSubmit = (e: React.FormEvent<HTMLFormElement>): void => {
    e.preventDefault();
    {
      onSubmitSmiles(smilesDraft.trim());
    }
  };

  const noAtoms = atomCount === 0;
  const hasSchemeObjects =
    (sceneJson?.arrows?.length ?? 0) > 0 ||
    (sceneJson?.text_boxes?.length ?? 0) > 0 ||
    (sceneJson?.shapes?.length ?? 0) > 0 ||
    (sceneJson?.stamps?.length ?? 0) > 0;
  const canvasEmpty = noAtoms && !hasSchemeObjects;
  const selCount = selectionCount(selection);
  const rdkitPending = !properties.rdkit_ready && !noAtoms;

  return (
    <aside className="inspector" aria-label="Structure inspector">
      <SchemeStylePanel
        selection={selection}
        scene={sceneJson}
        onStyle={onStyle}
        onShadeRing={onShadeRing}
        onAlign={onAlign}
        onDuplicate={onDuplicate}
      />
      <section className="inspector-section">
        <div className="panel-section-title">Live Properties · {properties.label}</div>
        {noAtoms ? (
          <p className="inspector-caption">
            {hasSchemeObjects
              ? "Scheme-only canvas (0 atoms). Add a molecule with Benzene (J) or Bond (X) for live mass/SMILES."
              : <>Empty canvas. Pick <strong>Benzene</strong> (J) and click anywhere, or drag with <strong>Bond</strong> (X).</>}
          </p>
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
          {selCount > 0 && (
            <button type="button" className="secondary-btn danger" onClick={onDeleteSelection}>
              Delete selection ({selCount})
            </button>
          )}
          <button type="button" className="secondary-btn" onClick={onClearCanvas} disabled={canvasEmpty} title="⌥⌘⌫ · undo with ⌘Z">
            <ClearIcon size={12} /> Clear canvas
          </button>
        </div>
      </section>

      <SchemeTemplateMenu onInsert={onInsertScheme} />

      <section className="inspector-section">
        <div className="panel-section-title">Study · Save / Open / Export</div>
        <div className="doc-btn-row">
          <button type="button" className="secondary-btn" onClick={onOpen} title="⌘O">
            <OpenIcon size={12} /> Open…
          </button>
          <button type="button" className="secondary-btn" onClick={() => onSave(false)} title="⌘S">
            <SaveIcon size={12} /> Save
          </button>
          <button type="button" className="secondary-btn" onClick={() => onSave(true)} title="⇧⌘S">
            Save As…
          </button>
        </div>
        <div className="doc-btn-row" style={{ marginTop: 5 }}>
          {(["pdf", "svg", "png"] as const).map((f) => (
            <button key={f} type="button" className="secondary-btn" onClick={() => onExport(f)} disabled={canvasEmpty}>
              <ExportIcon /> {f === "pdf" ? "PDF 1.4" : f === "svg" ? "SVG" : "PNG 600"}
            </button>
          ))}
        </div>
      </section>

      <section className="inspector-section">
        <div className="panel-section-title">Copy to Clipboard</div>
        <div className="action-stack">
          <button
            type="button"
            className={`copy-btn ${activeCopyProfile === "universal_mac_pdf14" ? "is-active" : ""}`}
            onClick={() => onCopyProfile("universal_mac_pdf14")}
            disabled={canvasEmpty}
          >
            <span>Vector · Universal (PDF 1.4)</span>
            <kbd>⌘C</kbd>
          </button>
          <button
            type="button"
            className={`copy-btn ${activeCopyProfile === "ms_office_svg_first" ? "is-active" : ""}`}
            onClick={() => onCopyProfile("ms_office_svg_first")}
            disabled={canvasEmpty}
          >
            <span>Vector · MS Office (SVG-first)</span>
            <kbd>⇧⌥⌘C</kbd>
          </button>
          <button
            type="button"
            className={`copy-btn ${activeCopyProfile === "canonical_smiles" ? "is-active" : ""}`}
            onClick={() => onCopyProfile("canonical_smiles")}
            disabled={noAtoms}
          >
            <span>Canonical SMILES (live)</span>
            <kbd>⌥⌘C</kbd>
          </button>
          <button
            type="button"
            className={`copy-btn ${activeCopyProfile === "inchikey_text" ? "is-active" : ""}`}
            onClick={() => onCopyProfile("inchikey_text")}
            disabled={noAtoms}
          >
            <span>InChIKey</span>
            <kbd>⇧⌘C</kbd>
          </button>
        </div>
      </section>

      <section className="inspector-section">
        <div className="panel-section-title">Replace with SMILES → CoordGen 2D</div>
        <form onSubmit={handleSubmit} className="smiles-form">
          <input
            type="text"
            className="mono-input"
            value={smilesDraft}
            onChange={(e) => setSmilesDraft(e.target.value)}
            placeholder="e.g. c1ccc2ccccc2c1"
            aria-label="SMILES input"
            spellCheck={false}
          />
          <button type="submit" className="primary-btn">
            Generate 2D (undoable)
          </button>
        </form>
      </section>

      <section className="inspector-section">
        <div className="panel-section-title">Journal Style</div>
        <div className="style-list">
          {CANONICAL_STYLES.map((style) => {
            const active = style.id === activeStyleId;
            return (
              <button
                key={style.id}
                type="button"
                className={`style-option ${active ? "is-active" : ""}`}
                onClick={() => onChangeStyle(style.id)}
              >
                <span className="style-option-name">{style.name}</span>
                <span className="style-option-meta">
                  L={style.fixedBondLengthPt}pt · w={style.plainLineWidthPt}pt · {style.atomFontFamily} {style.atomFontSizePt}pt
                </span>
              </button>
            );
          })}
        </div>
      </section>
    </aside>
  );
};

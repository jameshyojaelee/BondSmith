import React, { useState } from "react";
import { CANONICAL_STYLES, type StyleSheetId } from "../data/styles";
import type { CompoundPropertiesDto, CopyProfileId } from "../ipc/client";

export interface DrawInspectorProps {
  readonly properties: CompoundPropertiesDto;
  readonly activeStyleId: StyleSheetId;
  readonly activeCopyProfile: CopyProfileId;
  readonly onSubmitSmiles: (smiles: string) => void;
  readonly onChangeStyle: (styleId: StyleSheetId) => void;
  readonly onCopyProfile: (profile: CopyProfileId) => void;
  readonly onSaveDocument: (ext: "chem" | "chemz") => void;
  readonly onOpenDocument: () => void;
}

export const DrawInspector: React.FC<DrawInspectorProps> = ({
  properties,
  activeStyleId,
  activeCopyProfile,
  onSubmitSmiles,
  onChangeStyle,
  onCopyProfile,
  onSaveDocument,
  onOpenDocument,
}) => {
  const [smilesDraft, setSmilesDraft] = useState<string>(properties.smiles);

  React.useEffect(() => {
    setSmilesDraft(properties.smiles);
  }, [properties.smiles]);

  const handleSubmit = (e: React.FormEvent<HTMLFormElement>): void => {
    e.preventDefault();
    if (smilesDraft.trim().length > 0) {
      onSubmitSmiles(smilesDraft.trim());
    }
  };

  return (
    <aside className="inspector" aria-label="Structure inspector">
      <section className="inspector-section">
        <div className="panel-section-title">SMILES → RDKit CoordGen 2D</div>
        <form onSubmit={handleSubmit} className="smiles-form">
          <input
            type="text"
            className="mono-input"
            value={smilesDraft}
            onChange={(e) => setSmilesDraft(e.target.value)}
            placeholder="CC(=O)Oc1ccccc1C(=O)O"
            aria-label="Canonical SMILES input"
          />
          <button type="submit" className="primary-btn">
            Generate 2D
          </button>
        </form>
      </section>

      <section className="inspector-section">
        <div className="panel-section-title">Compound Properties</div>
        <dl className="prop-grid">
          <dt>Formula</dt>
          <dd className="mono">{properties.formula}</dd>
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
          <dt>InChIKey</dt>
          <dd className="mono small-wrap">{properties.inchi_key}</dd>
        </dl>
      </section>

      <section className="inspector-section">
        <div className="panel-section-title">Canonical Journal Style</div>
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

      <section className="inspector-section">
        <div className="panel-section-title">Native Multi-Format Copy</div>
        <div className="action-stack">
          <button
            type="button"
            className={`copy-btn ${activeCopyProfile === "universal_mac_pdf14" ? "is-active" : ""}`}
            onClick={() => onCopyProfile("universal_mac_pdf14")}
          >
            <span>Universal Mac (PDF 1.4)</span>
            <kbd>⌘C</kbd>
          </button>
          <button
            type="button"
            className={`copy-btn ${activeCopyProfile === "ms_office_svg_first" ? "is-active" : ""}`}
            onClick={() => onCopyProfile("ms_office_svg_first")}
          >
            <span>MS Office (SVG-First)</span>
            <kbd>⇧⌥⌘C</kbd>
          </button>
          <button
            type="button"
            className={`copy-btn ${activeCopyProfile === "canonical_smiles" ? "is-active" : ""}`}
            onClick={() => onCopyProfile("canonical_smiles")}
          >
            <span>Copy Canonical SMILES</span>
            <kbd>⌥⌘C</kbd>
          </button>
        </div>
      </section>

      <section className="inspector-section">
        <div className="panel-section-title">Study Package (.chem / .chemz)</div>
        <div className="doc-btn-row">
          <button type="button" className="secondary-btn" onClick={onOpenDocument}>
            Open
          </button>
          <button type="button" className="secondary-btn" onClick={() => onSaveDocument("chem")}>
            Save .chem
          </button>
          <button type="button" className="secondary-btn" onClick={() => onSaveDocument("chemz")}>
            Export .chemz
          </button>
        </div>
      </section>
    </aside>
  );
};

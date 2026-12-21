import React from "react";
import type { CompoundPropertiesDto } from "../ipc/client";
import type { SpectraState } from "../canvas/SpectraCanvas";

export interface AssignPreviewProps {
  readonly properties: CompoundPropertiesDto;
  readonly spectra: SpectraState;
  readonly onSwitchToDraw: () => void;
  readonly onSwitchToSpectra: () => void;
}

/**
 * Calm v0.2 preview of `⌘3 Assign` showing the unified `ChemTargetId` data model
 * (`HeavyAtom` / `AttachedHydrogens` / `SuperatomSubAtom`) without premature v1.0
 * 2D correlation or SI PDF compiler bloat.
 */
export const AssignPreview: React.FC<AssignPreviewProps> = ({
  properties,
  spectra,
  onSwitchToDraw,
  onSwitchToSpectra,
}) => {
  return (
    <div className="assign-preview">
      <div className="assign-banner">
        <div>
          <h2>{properties.label} — Unified Assign Preview (v0.2)</h2>
          <p>
            Single source of truth: <code>structure.scene.json</code> ↔ <code>assignments.json</code> using JS-safe prefixed <code>AtomId</code> strings and <code>ChemTargetId</code> hydrogen slots.
          </p>
        </div>
        <div className="assign-actions">
          <button type="button" className="secondary-btn" onClick={onSwitchToDraw}>
            Open in ⌘1 Draw
          </button>
          <button type="button" className="secondary-btn" onClick={onSwitchToSpectra}>
            Open in ⌘2 Spectra
          </button>
        </div>
      </div>

      <div className="assign-cards">
        <div className="assign-card">
          <div className="panel-section-title">Linked Compound</div>
          <dl className="prop-grid">
            <dt>Symbolic ID</dt>
            <dd className="mono">{properties.compound_id}</dd>
            <dt>Formula</dt>
            <dd className="mono">{properties.formula}</dd>
            <dt>CIAAW MW</dt>
            <dd className="mono">{properties.ciaaw_mw.toFixed(3)}</dd>
            <dt>InChIKey</dt>
            <dd className="mono small-wrap">{properties.inchi_key}</dd>
          </dl>
        </div>

        <div className="assign-card">
          <div className="panel-section-title">Linked 1D Spectrum</div>
          <dl className="prop-grid">
            <dt>Solvent</dt>
            <dd className="mono">
              {spectra.solventName} ({spectra.solventRefPpm != null ? `${spectra.solventRefPpm.toFixed(2)} ppm` : "unreferenced"})
            </dd>
            <dt>Phase</dt>
            <dd className="mono">
              PH0 {spectra.ph0Deg.toFixed(1)}° / PH1 {spectra.ph1Deg.toFixed(1)}°
            </dd>
            <dt>Baseline</dt>
            <dd className="mono">
              {spectra.arplsEnabled ? `arPLS (λ=10^${spectra.arplsLog10Lambda.toFixed(1)})` : "Off"}
            </dd>
            <dt>Visible Window</dt>
            <dd className="mono">
              {spectra.ppmLeft.toFixed(2)} → {spectra.ppmRight.toFixed(2)} ppm
            </dd>
          </dl>
        </div>
      </div>

      <div className="assign-table-card">
        <div className="panel-section-title">ChemTargetId Assignment Schema (v0.2 Preview)</div>
        <table className="assign-table">
          <thead>
            <tr>
              <th>Target</th>
              <th>ChemTargetId</th>
              <th>δ (ppm)</th>
              <th>Multiplicity</th>
              <th>Provenance</th>
            </tr>
          </thead>
          <tbody>
            <tr>
              <td>OAc –CH₃</td>
              <td className="mono">AttachedHydrogens(a_113, All)</td>
              <td className="mono">2.35</td>
              <td className="mono">s, 3H</td>
              <td>Manual (v0.2 schema preview)</td>
            </tr>
            <tr>
              <td>Ar H-3</td>
              <td className="mono">AttachedHydrogens(a_103, All)</td>
              <td className="mono">7.13</td>
              <td className="mono">dd, 1H</td>
              <td>Manual (v0.2 schema preview)</td>
            </tr>
            <tr>
              <td>Ar H-6</td>
              <td className="mono">AttachedHydrogens(a_101, All)</td>
              <td className="mono">8.10</td>
              <td className="mono">dd, 1H</td>
              <td>Manual (v0.2 schema preview)</td>
            </tr>
          </tbody>
        </table>
      </div>
    </div>
  );
};

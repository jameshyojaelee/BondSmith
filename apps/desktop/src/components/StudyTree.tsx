import React from "react";
import type { AppMode } from "./TitleBar";

export interface StudyCompoundSummary {
  readonly id: string;
  readonly label: string;
  readonly smiles: string;
  readonly formula: string;
  readonly spectraLabel: string;
}

export interface StudyTreeProps {
  readonly compounds: readonly StudyCompoundSummary[];
  readonly activeCompoundId: string;
  readonly activeMode: AppMode;
  readonly onSelectCompound: (compound: StudyCompoundSummary) => void;
  readonly onSelectSpectrum: (compound: StudyCompoundSummary) => void;
}

export const StudyTree: React.FC<StudyTreeProps> = ({
  compounds,
  activeCompoundId,
  activeMode,
  onSelectCompound,
  onSelectSpectrum,
}) => {
  return (
    <aside className="study-tree" aria-label="Study tree">
      <div className="panel-section-title">Study Tree</div>
      <div className="tree-list">
        {compounds.map((cmpd) => {
          const isSelected = cmpd.id === activeCompoundId;
          return (
            <div key={cmpd.id} className="tree-group">
              <button
                type="button"
                className={`tree-row ${isSelected && activeMode === "draw" ? "is-active" : ""}`}
                onClick={() => onSelectCompound(cmpd)}
              >
                <span className="tree-dot" />
                <span className="tree-name">{cmpd.label}</span>
                <span className="tree-meta">{cmpd.formula}</span>
              </button>
              <button
                type="button"
                className={`tree-child-row ${isSelected && activeMode === "spectra" ? "is-active" : ""}`}
                onClick={() => onSelectSpectrum(cmpd)}
              >
                <span className="tree-branch">└</span>
                <span>{cmpd.spectraLabel}</span>
              </button>
            </div>
          );
        })}
      </div>

      <div className="tree-footer-note">
        <strong>v0.1 Scope</strong>
        <span>.chem package · 1D Bruker FID · 0 Hz idle viewport</span>
      </div>
    </aside>
  );
};

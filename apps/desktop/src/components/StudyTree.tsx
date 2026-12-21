import React, { useState } from "react";
import { SCHEME_TEMPLATES, type CompoundSummary, type SchemeTemplateInfo } from "../ipc/client";
import { DuplicateIcon, PlusIcon, TrashIcon } from "./Icons";

export interface SampleStructure {
  readonly label: string;
  readonly smiles: string;
}

export interface StudyTreeProps {
  readonly studyName: string;
  readonly compounds: readonly CompoundSummary[];
  readonly samples: readonly SampleStructure[];
  readonly onNewCompound: () => void;
  readonly onSelectCompound: (id: string) => void;
  readonly onRenameCompound: (id: string, label: string) => void;
  readonly onDuplicateCompound: (id: string) => void;
  readonly onDeleteCompound: (id: string) => void;
  readonly onInsertSample: (sample: SampleStructure) => void;
  readonly onInsertScheme: (templateId: SchemeTemplateInfo["id"]) => void;
}

/** Compounds drawer: every compound in the open study (new / switch / rename / duplicate / delete). */
export const StudyTree: React.FC<StudyTreeProps> = React.memo(({
  studyName,
  compounds,
  samples,
  onNewCompound,
  onSelectCompound,
  onRenameCompound,
  onDuplicateCompound,
  onDeleteCompound,
  onInsertSample,
  onInsertScheme,
}) => {
  const [editingId, setEditingId] = useState<string | null>(null);
  const [draft, setDraft] = useState<string>("");
  const [infoId, setInfoId] = useState<SchemeTemplateInfo["id"] | null>(null);

  const commit = (id: string): void => {
    const clean = draft.trim();
    setEditingId(null);
    if (clean) onRenameCompound(id, clean);
  };

  const infoTemplate = infoId ? SCHEME_TEMPLATES.find((t) => t.id === infoId) ?? null : null;

  return (
    <aside className="study-tree" aria-label="Compounds in this study">
      <div className="tree-header">
        <div className="panel-section-title">Compounds · {compounds.length}</div>
        <button type="button" className="tree-add-btn" onClick={onNewCompound} title="New Compound (⌘N)">
          <PlusIcon size={12} /> New
        </button>
      </div>
      <div className="tree-list">
        {compounds.map((c, i) => (
          <div key={c.id} className={`compound-row ${c.active ? "is-active" : ""}`}>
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
                onClick={() => onSelectCompound(c.id)}
                onDoubleClick={() => {
                  setDraft(c.label);
                  setEditingId(c.id);
                }}
                title="Click to open · double-click to rename"
              >
                <span className="compound-index mono">{i + 1}</span>
                <span className="compound-text">
                  <span className="compound-label">{c.label}</span>
                  <span className="compound-formula mono">{c.formula}</span>
                </span>
              </button>
            )}
            <div className="compound-actions">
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
                title={compounds.length > 1 ? "Delete compound" : "A study keeps at least one compound"}
                aria-label={`Delete ${c.label}`}
                onClick={() => onDeleteCompound(c.id)}
              >
                <TrashIcon />
              </button>
            </div>
          </div>
        ))}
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

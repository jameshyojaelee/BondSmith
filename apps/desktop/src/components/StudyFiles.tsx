import React, { useState } from "react";
import type { StudyFileDto } from "../ipc/client";
import { spectrumDrag, spectrumDropBefore, type SpectrumMove } from "./StudyTree";

interface StudyFilesProps {
  readonly files: readonly StudyFileDto[];
  /** Files listed above the open compounds end with the active one; the rest go below. */
  readonly part: "before" | "after";
  /** Folded file IDs shared across the `before` and `after` splits so switching active files preserves fold state. */
  readonly foldedFileIds: ReadonlySet<number>;
  readonly onToggleFold: (fileId: number) => void;
  readonly onUnfold: (fileId: number) => void;
  readonly onOpen: (fileId: number, compoundId?: string, spectrumId?: string) => void;
  readonly onClose: (fileId: number) => void;
  readonly onMoveSpectrum: (move: SpectrumMove) => void;
}

/** Top level of the sidebar tree: study file, then its compounds, then their spectra. */
export const StudyFiles: React.FC<StudyFilesProps> = ({
  files,
  part,
  foldedFileIds,
  onToggleFold,
  onUnfold,
  onOpen,
  onClose,
  onMoveSpectrum,
}) => {
  /** Drop place: before `beforeId`, or last in the compound when `null`. */
  const [drop, setDrop] = useState<{ readonly key: string; readonly beforeId: string | null } | null>(null);
  /** Handlers that let a compound of a file that is not on screen take a spectrum. */
  const dropTarget = (file: StudyFileDto, compoundId: string): React.HTMLAttributes<HTMLElement> => {
    const key = `${file.id}:${compoundId}`;
    return {
      onDragOver: (e) => {
        if (!spectrumDrag.current) return;
        e.preventDefault();
        e.stopPropagation();
        e.dataTransfer.dropEffect = "move";
        const beforeId = spectrumDropBefore(e.currentTarget, e.clientY);
        setDrop((prev) => (prev?.key === key && prev.beforeId === beforeId ? prev : { key, beforeId }));
      },
      onDragLeave: (e) => {
        if (!e.currentTarget.contains(e.relatedTarget as Node | null)) setDrop(null);
      },
      onDrop: (e) => {
        const from = spectrumDrag.current;
        if (!from) return;
        e.preventDefault();
        e.stopPropagation();
        const beforeId = spectrumDropBefore(e.currentTarget, e.clientY);
        spectrumDrag.current = null;
        setDrop(null);
        if (from.fileId === file.id && from.compoundId === compoundId) {
          const list = file.compounds.find((c) => c.id === compoundId)?.spectra ?? [];
          const at = list.findIndex((s) => s.id === from.id);
          if (beforeId === from.id || beforeId === (list[at + 1]?.id ?? null)) return;
        }
        onMoveSpectrum({
          sourceFileId: from.fileId,
          targetFileId: file.id,
          spectrumId: from.id,
          sourceCompoundId: from.compoundId,
          targetCompoundId: compoundId,
          beforeId,
        });
      },
    };
  };
  const activeAt = files.findIndex((f) => f.active);
  const shown = part === "before" ? files.slice(0, activeAt + 1) : files.slice(activeAt + 1);
  return (
    <>
      {shown.map((file) => {
        const name = file.name.replace(/\.(chemz|chem)$/i, "");
        const isOpen = !foldedFileIds.has(file.id);
        return (
          <div key={file.id} className="study-file" role="group" aria-label={`File ${name}`}>
            <div
              className={`study-file-head ${file.active ? "is-active" : ""}`}
              onDragEnter={() => {
                if (spectrumDrag.current && foldedFileIds.has(file.id)) {
                  onUnfold(file.id);
                }
              }}
            >
              <button
                type="button"
                className="study-file-fold"
                aria-expanded={isOpen}
                aria-label={`${isOpen ? "Fold" : "Unfold"} ${name}`}
                onClick={() => onToggleFold(file.id)}
              >
                {isOpen ? "▾" : "▸"}
              </button>
              <button
                type="button"
                className="study-file-name"
                title={file.dirty ? `${file.name} (unsaved changes)` : file.name}
                aria-current={file.active}
                onClick={() => !file.active && onOpen(file.id)}
              >
                {name}
                {file.dirty && <span aria-label="Unsaved changes"> ●</span>}
                {!isOpen && <span className="study-file-count"> · {file.compounds.length}</span>}
              </button>
              <button
                type="button"
                className="study-file-close"
                title="Close file"
                aria-label={`Close file ${name}`}
                onClick={() => onClose(file.id)}
              >
                ×
              </button>
            </div>
            {!file.active && isOpen && (
              <div className="study-file-body">
                {file.compounds.map((c) => (
                  <div
                    key={c.id}
                    className={`study-file-drop ${drop?.key === `${file.id}:${c.id}` && drop.beforeId === null ? "is-drop-after" : ""}`}
                    {...dropTarget(file, c.id)}
                  >
                    <button type="button" className="study-file-compound" onClick={() => onOpen(file.id, c.id)}>
                      {c.label}
                    </button>
                    {c.spectra.map((s) => (
                      <button
                        key={s.id}
                        type="button"
                        className={`study-file-spectrum mono ${drop?.key === `${file.id}:${c.id}` && drop.beforeId === s.id ? "is-drop-before" : ""}`}
                        data-spectrum-id={s.id}
                        draggable
                        onDragStart={(e) => {
                          e.stopPropagation();
                          spectrumDrag.current = { fileId: file.id, compoundId: c.id, id: s.id };
                          e.dataTransfer.effectAllowed = "move";
                          e.dataTransfer.setData("text/plain", s.id);
                        }}
                        onDragEnd={() => {
                          spectrumDrag.current = null;
                          setDrop(null);
                        }}
                        onClick={() => onOpen(file.id, c.id, s.id)}
                      >
                        {[s.folder_name, s.experiment ?? s.nucleus].filter(Boolean).join(" · ")}
                      </button>
                    ))}
                  </div>
                ))}
              </div>
            )}
          </div>
        );
      })}
    </>
  );
};

import type React from "react";
import type { StudyFileDto } from "../ipc/client";
import { beginSidebarDrag, useSidebarDrag } from "../sidebarDrag";

interface StudyFilesProps {
  readonly files: readonly StudyFileDto[];
  /** Files listed above the open compounds end with the active one; the rest go below. */
  readonly part: "before" | "after";
  /** Folded file IDs shared across the `before` and `after` splits so switching active files preserves fold state. */
  readonly foldedFileIds: ReadonlySet<number>;
  readonly onToggleFold: (fileId: number) => void;
  readonly onOpen: (fileId: number, compoundId?: string, spectrumId?: string) => void;
  readonly onClose: (fileId: number) => void;
  /** Alt+Up/Down on the name. */
  readonly onMoveFile: (fileId: number, beforeId: number | null) => void;
}

/** Top level of the sidebar tree: study file, then its compounds, then their spectra. */
export const StudyFiles: React.FC<StudyFilesProps> = ({
  files,
  part,
  foldedFileIds,
  onToggleFold,
  onOpen,
  onClose,
  onMoveFile,
}) => {
  const drag = useSidebarDrag();
  const spectrumPlace = drag?.place?.kind === "spectrum" ? drag.place : null;
  const moveByKey = (id: number, delta: -1 | 1): void => {
    const at = files.findIndex((f) => f.id === id);
    const to = at + delta;
    if (to < 0 || to >= files.length) return;
    onMoveFile(id, (delta < 0 ? files[to]?.id : files[to + 1]?.id) ?? null);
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
              className={`study-file-head ${file.active ? "is-active" : ""} ${drag?.item.kind === "file" && drag.item.fileId === file.id ? "is-dragging" : ""} ${drag?.place?.kind === "file" && drag.place.beforeId === file.id ? "is-drop-before" : ""}`}
              data-file-head={file.id}
              onPointerDown={(e) => {
                if (files.length > 1) beginSidebarDrag(e, { kind: "file", fileId: file.id });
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
                title={`${file.name}${file.dirty ? " (unsaved changes)" : ""}${files.length > 1 ? " · drag to reorder" : ""}`}
                aria-current={file.active}
                onClick={() => !file.active && onOpen(file.id)}
                onKeyDown={(e) => {
                  if (!e.altKey || (e.key !== "ArrowUp" && e.key !== "ArrowDown")) return;
                  e.preventDefault();
                  e.stopPropagation();
                  moveByKey(file.id, e.key === "ArrowUp" ? -1 : 1);
                }}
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
                {file.compounds.map((c) => {
                  const place =
                    spectrumPlace?.fileId === file.id && spectrumPlace.compoundId === c.id ? spectrumPlace : null;
                  return (
                  <div
                    key={c.id}
                    className={`study-file-drop ${place?.beforeId === null ? "is-drop-after" : ""}`}
                    data-compound-id={c.id}
                    data-file-id={file.id}
                  >
                    <button type="button" className="study-file-compound" onClick={() => onOpen(file.id, c.id)}>
                      {c.label}
                    </button>
                    {c.spectra.map((s) => (
                      <button
                        key={s.id}
                        type="button"
                        className={`study-file-spectrum mono ${place?.beforeId === s.id ? "is-drop-before" : ""}`}
                        data-spectrum-id={s.id}
                        onPointerDown={(e) =>
                          beginSidebarDrag(e, { kind: "spectrum", fileId: file.id, compoundId: c.id, id: s.id })
                        }
                        onClick={() => onOpen(file.id, c.id, s.id)}
                      >
                        {[s.folder_name, s.experiment ?? s.nucleus].filter(Boolean).join(" · ")}
                      </button>
                    ))}
                  </div>
                  );
                })}
              </div>
            )}
          </div>
        );
      })}
    </>
  );
};

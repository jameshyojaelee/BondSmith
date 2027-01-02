import type React from "react";
import { useState } from "react";
import { applyCopyLook, saveCopyLook, setCopyLook, useCopyLook, viewCopyLook } from "../copyLook";

/** "Figures have their own look": a switch, and a button that saves the present settings for them. */
export const CopyLookSettings: React.FC = () => {
  const { on, saved, viewing } = useCopyLook();
  const [done, setDone] = useState(false);
  return (
    <div className="copy-look">
      <label
        className="spectra-display-check"
        title="Copied pictures and saved figures use the saved settings, whatever is set for the screen. The same for all files."
      >
        <input type="checkbox" checked={on} onChange={(e) => setCopyLook(e.target.checked)} />
        <span>Figures with saved settings</span>
      </label>
      <div className="copy-look-actions">
        <button
          type="button"
          className={`secondary-btn ${viewing ? "is-active" : ""}`}
          disabled={!saved}
          aria-pressed={viewing}
          title={saved ? "Shows the saved settings on the screen, where they can be changed" : "Nothing is saved yet"}
          onClick={() => viewCopyLook(!viewing)}
        >
          View
        </button>
        <button
          type="button"
          className="secondary-btn"
          disabled={!saved}
          title="The screen gets the saved settings"
          onClick={applyCopyLook}
        >
          Apply to screen
        </button>
        <button
          type="button"
          className="secondary-btn"
          disabled={viewing}
          title={viewing ? "Changes are saved at once while the settings are viewed" : saved ? "Replaces the settings saved before" : "Sheet, labels, integrals, fonts, colors and lines as they are now"}
          onClick={() => {
            saveCopyLook();
            setDone(true);
            window.setTimeout(() => setDone(false), 1500);
          }}
        >
          {viewing ? "Auto-saved" : done ? "Saved" : "Save current"}
        </button>
      </div>
    </div>
  );
};

/** Over the spectrum while the saved settings are viewed, so that it is clear what the changes go into. */
export const CopyLookBar: React.FC = () => {
  const { viewing } = useCopyLook();
  if (!viewing) return null;
  return (
    <div className="copy-look-bar" role="status">
      <span>
        <strong>Settings of figures.</strong> Every change is saved at once, for figures only.
      </span>
      <button type="button" className="secondary-btn" onClick={applyCopyLook}>
        Apply to screen
      </button>
      <button type="button" className="secondary-btn" onClick={() => viewCopyLook(false)}>
        Done
      </button>
    </div>
  );
};

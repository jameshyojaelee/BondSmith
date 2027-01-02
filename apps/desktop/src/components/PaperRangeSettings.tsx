import type React from "react";
import { useEffect, useState } from "react";
import {
  DEFAULT_PAPER_RANGES,
  PAPER_NUCLEI,
  PAPER_RANGES_CHANGED,
  readPaperRanges,
  savePaperRanges,
  type PaperNucleus,
} from "../canvas/publicationRange";

/** The bounds of the range for a paper (⇧F), for every nucleus. */
export const PaperRangeSettings: React.FC = () => {
  const [now, setNow] = useState(readPaperRanges);
  useEffect(() => {
    const again = (): void => setNow(readPaperRanges());
    window.addEventListener(PAPER_RANGES_CHANGED, again);
    return () => window.removeEventListener(PAPER_RANGES_CHANGED, again);
  }, []);
  const change = (id: PaperNucleus, side: "left" | "right", value: string): void =>
    savePaperRanges({
      ...now,
      ranges: { ...now.ranges, [id]: { left: "", right: "", ...now.ranges[id], [side]: value } },
    });
  return (
    <div className="spectra-display-section">
      <span className="spectra-display-label">Range for a paper (⇧F), ppm</span>
      {PAPER_NUCLEI.map(([id, label]) => (
        <div key={id} className="paper-range-row">
          <span>{label}</span>
          {(["left", "right"] as const).map((side) => (
            <input
              key={side}
              type="text"
              inputMode="decimal"
              className="mono-input"
              aria-label={`${id}, ${side === "left" ? "from" : "to"} ppm`}
              placeholder="whole"
              value={now.ranges[id]?.[side] ?? ""}
              onChange={(e) => change(id, side, e.target.value)}
            />
          ))}
        </div>
      ))}
      <label className="spectra-display-check">
        <input type="checkbox" checked={now.widen} onChange={(e) => savePaperRanges({ ...now, widen: e.target.checked })} />
        <span>Wider when there are peaks outside</span>
      </label>
      <button type="button" className="secondary-btn" onClick={() => savePaperRanges(DEFAULT_PAPER_RANGES)}>
        Reset
      </button>
    </div>
  );
};

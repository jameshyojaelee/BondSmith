import type React from "react";
import { DEFAULT_OPEN_STEPS, OPEN_STEPS, describeOpenStep } from "../openSteps";

/** The steps every FID goes through when it is opened; they can be changed, moved, added and removed. */
export const OpenSteps: React.FC<{
  readonly steps: readonly string[];
  readonly onChange: (steps: readonly string[]) => void;
}> = ({ steps, onChange }) => {
  const move = (from: number, to: number): void => {
    const next = [...steps];
    const [step] = next.splice(from, 1);
    next.splice(to, 0, step!);
    onChange(next);
  };
  return (
    <div className="open-steps">
      <ol>
        {steps.map((step, i) => {
          const { name, ok } = describeOpenStep(step);
          return (
            <li key={i} className={ok ? "" : "is-wrong"}>
              <input
                className="mono-input"
                aria-label={`Step ${i + 1}`}
                aria-invalid={!ok}
                spellCheck={false}
                value={step}
                onChange={(e) => onChange(steps.map((s, k) => (k === i ? e.target.value : s)))}
              />
              <button type="button" aria-label={`Move step ${i + 1} up`} title="Move up" disabled={i === 0} onClick={() => move(i, i - 1)}>
                ↑
              </button>
              <button type="button" aria-label={`Move step ${i + 1} down`} title="Move down" disabled={i === steps.length - 1} onClick={() => move(i, i + 1)}>
                ↓
              </button>
              <button type="button" aria-label={`Remove step ${i + 1}`} title="Remove" onClick={() => onChange(steps.filter((_, k) => k !== i))}>
                ×
              </button>
              <small>{ok || name.startsWith("Unknown") || name === "Empty step" ? name : `Check the numbers. ${name}`}</small>
            </li>
          );
        })}
      </ol>
      <div className="open-steps-add">
        <select
          className="solvent-select"
          aria-label="Add a step"
          value=""
          onChange={(e) => e.target.value && onChange([...steps, e.target.value])}
        >
          <option value="">Add a step…</option>
          {OPEN_STEPS.map(([verb, name, example]) => (
            <option key={verb} value={example}>
              {verb}: {name}
            </option>
          ))}
        </select>
        <button type="button" className="secondary-btn" onClick={() => onChange(DEFAULT_OPEN_STEPS)}>
          Reset
        </button>
      </div>
      <p className="panel-hint">
        Used for every Bruker 1D opened from now on. The processing is always calculated as window, zero-fill, FT,
        phase, baseline, reference, wherever those steps stand. Order matters for pp and int, and the last of two
        windows counts.
      </p>
    </div>
  );
};

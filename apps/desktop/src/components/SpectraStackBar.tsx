import React from "react";

export type SpectraStackMode = "single" | "overlay" | "stacked";

export interface SpectraOverlayItem {
  readonly id: string;
  readonly label: string;
  readonly nucleus: string;
  readonly color: string;
  readonly visible: boolean;
  readonly offsetPct: number;
  readonly isPrimary: boolean;
}

export interface SpectraStackBarProps {
  readonly traces: readonly SpectraOverlayItem[];
  readonly mode: SpectraStackMode;
  readonly onModeChange: (mode: SpectraStackMode) => void;
  readonly onToggleTrace: (id: string) => void;
  readonly onRemoveTrace: (id: string) => void;
  readonly onAddTrace: () => void;
  readonly stackSpacingPct: number;
  readonly onStackSpacingChange: (pct: number) => void;
  readonly showPredicted: boolean;
  readonly onTogglePredicted: (show: boolean) => void;
  readonly activeTraceId?: string | null;
  readonly onSelectTrace?: (id: string) => void;
  readonly predictedCount?: number;
  readonly predictedDisabled?: boolean;
  readonly className?: string;
}

const MODE_OPTIONS: readonly { readonly id: SpectraStackMode; readonly label: string }[] = [
  { id: "single", label: "Single" },
  { id: "overlay", label: "Overlay" },
  { id: "stacked", label: "Stacked" },
];

const EyeOpenIcon: React.FC = () => (
  <svg
    width={12}
    height={12}
    viewBox="0 0 16 16"
    fill="none"
    stroke="currentColor"
    strokeWidth={1.5}
    strokeLinecap="round"
    strokeLinejoin="round"
    aria-hidden="true"
  >
    <path d="M1.8 8C3.2 5.2 5.4 3.8 8 3.8C10.6 3.8 12.8 5.2 14.2 8C12.8 10.8 10.6 12.2 8 12.2C5.4 12.2 3.2 10.8 1.8 8Z" />
    <circle cx="8" cy="8" r="2" />
  </svg>
);

const EyeClosedIcon: React.FC = () => (
  <svg
    width={12}
    height={12}
    viewBox="0 0 16 16"
    fill="none"
    stroke="currentColor"
    strokeWidth={1.5}
    strokeLinecap="round"
    strokeLinejoin="round"
    aria-hidden="true"
  >
    <path d="M2.2 2.2L13.8 13.8" />
    <path d="M6.4 4.1C6.9 3.9 7.4 3.8 8 3.8C10.6 3.8 12.8 5.2 14.2 8C13.6 9.2 12.8 10.2 11.8 10.9" />
    <path d="M9.6 11.9C9.1 12.1 8.6 12.2 8 12.2C5.4 12.2 3.2 10.8 1.8 8C2.5 6.6 3.4 5.5 4.5 4.8" />
  </svg>
);

const StackGapIcon: React.FC = () => (
  <svg
    width={12}
    height={12}
    viewBox="0 0 16 16"
    fill="none"
    stroke="currentColor"
    strokeWidth={1.45}
    strokeLinecap="round"
    strokeLinejoin="round"
    aria-hidden="true"
  >
    <line x1="2.5" y1="3.5" x2="13.5" y2="3.5" />
    <line x1="2.5" y1="8" x2="13.5" y2="8" />
    <line x1="2.5" y1="12.5" x2="13.5" y2="12.5" />
  </svg>
);

const PredictedPeakIcon: React.FC = () => (
  <svg
    width={12}
    height={12}
    viewBox="0 0 16 16"
    fill="none"
    stroke="currentColor"
    strokeWidth={1.5}
    strokeLinecap="round"
    strokeLinejoin="round"
    aria-hidden="true"
  >
    <path d="M2 12.5H5.2L6.6 4.2L8.2 12.5H10.1L11.2 7.2L12.4 12.5H14" />
  </svg>
);

const HairlineDivider: React.FC = () => (
  <span
    aria-hidden="true"
    style={{
      width: 1,
      height: 16,
      background: "var(--border-subtle)",
      flexShrink: 0,
      margin: "0 1px",
    }}
  />
);

export const SpectraStackBar: React.FC<SpectraStackBarProps> = ({
  traces,
  mode,
  onModeChange,
  onToggleTrace,
  onRemoveTrace,
  onAddTrace,
  stackSpacingPct,
  onStackSpacingChange,
  showPredicted,
  onTogglePredicted,
  activeTraceId = null,
  onSelectTrace,
  predictedCount,
  predictedDisabled = false,
  className,
}) => {
  const clampedSpacing = Math.min(100, Math.max(0, Math.round(stackSpacingPct)));

  return (
    <div
      role="toolbar"
      aria-label="Multi-spectrum stack and overlay controls"
      className={className}
      style={{
        display: "inline-flex",
        alignItems: "center",
        flexWrap: "wrap",
        gap: 6,
        minHeight: 34,
        maxWidth: "100%",
        padding: "3px 7px",
        borderRadius: 11,
        background: "var(--bg-glass)",
        border: "1px solid var(--border-strong)",
        boxShadow: "0 4px 16px rgba(var(--shadow-rgb), 0.10)",
        backdropFilter: "blur(10px)",
        WebkitBackdropFilter: "blur(10px)",
        fontSize: 11.5,
      }}
    >
      {/* Mode segmented pill: Single | Overlay | Stacked */}
      <div
        role="radiogroup"
        aria-label="Spectrum display mode"
        style={{
          display: "inline-flex",
          alignItems: "center",
          gap: 2,
          padding: 2,
          borderRadius: 7,
          background: "var(--bg-segmented)",
          border: "1px solid var(--border-subtle)",
          flexShrink: 0,
        }}
      >
        {MODE_OPTIONS.map((opt) => {
          const isActive = mode === opt.id;
          return (
            <button
              key={opt.id}
              type="button"
              role="radio"
              aria-checked={isActive}
              className={`choice-btn ${isActive ? "is-active" : ""}`}
              onClick={() => onModeChange(opt.id)}
              style={{
                padding: "3px 8px",
                fontSize: 11,
                lineHeight: 1.2,
                borderRadius: 5,
                whiteSpace: "nowrap",
              }}
            >
              {opt.label}
            </button>
          );
        })}
      </div>

      <HairlineDivider />

      {/* Loaded trace chips */}
      <div
        style={{
          display: "inline-flex",
          alignItems: "center",
          flexWrap: "wrap",
          gap: 4,
          minWidth: 0,
        }}
      >
        {traces.length === 0 ? (
          <span
            style={{
              fontSize: 11,
              color: "var(--ink-muted)",
              padding: "0 4px",
              whiteSpace: "nowrap",
            }}
          >
            No traces
          </span>
        ) : (
          traces.map((trace) => {
            const isSelected = activeTraceId === trace.id;
            const isDimmedBySingle = mode === "single" && !trace.isPrimary && !isSelected;
            const visuallyVisible = trace.visible && !isDimmedBySingle;

            const handleChipPrimaryClick = (): void => {
              if (onSelectTrace) {
                onSelectTrace(trace.id);
              } else {
                onToggleTrace(trace.id);
              }
            };

            return (
              <div
                key={trace.id}
                style={{
                  display: "inline-flex",
                  alignItems: "center",
                  gap: 5,
                  height: 24,
                  padding: trace.isPrimary ? "0 4px 0 7px" : "0 3px 0 7px",
                  borderRadius: 999,
                  background: isSelected ? "var(--bg-active)" : "var(--bg-elevated)",
                  border: `1px ${trace.visible ? "solid" : "dashed"} ${
                    isSelected ? "rgba(var(--accent-rgb), 0.45)" : "var(--border-strong)"
                  }`,
                  opacity: visuallyVisible ? 1 : 0.56,
                  maxWidth: 210,
                  transition: "opacity 100ms ease, background 100ms ease",
                }}
              >
                <button
                  type="button"
                  onClick={handleChipPrimaryClick}
                  title={
                    mode === "stacked"
                      ? `${trace.label} (${trace.nucleus}, offset ${Math.round(trace.offsetPct)}%)`
                      : `${trace.label} (${trace.nucleus})`
                  }
                  style={{
                    display: "inline-flex",
                    alignItems: "center",
                    gap: 5,
                    border: "none",
                    background: "transparent",
                    padding: 0,
                    margin: 0,
                    cursor: "pointer",
                    minWidth: 0,
                    color: "var(--ink-primary)",
                  }}
                >
                  <span
                    aria-hidden="true"
                    style={{
                      width: 7,
                      height: 7,
                      borderRadius: "50%",
                      flexShrink: 0,
                      background: trace.visible ? trace.color : "transparent",
                      border: `1.5px solid ${trace.color}`,
                    }}
                  />
                  <span
                    style={{
                      fontSize: 11,
                      fontWeight: trace.isPrimary ? 600 : 500,
                      whiteSpace: "nowrap",
                      overflow: "hidden",
                      textOverflow: "ellipsis",
                      maxWidth: 112,
                    }}
                  >
                    {trace.label}
                  </span>
                  {trace.nucleus && (
                    <span
                      className="mono"
                      style={{
                        fontSize: 9.5,
                        color: "var(--ink-muted)",
                        flexShrink: 0,
                      }}
                    >
                      {trace.nucleus}
                    </span>
                  )}
                </button>

                <button
                  type="button"
                  className="chrome-icon-btn"
                  aria-label={`${trace.visible ? "Hide" : "Show"} ${trace.label}`}
                  aria-pressed={trace.visible}
                  title={trace.visible ? "Hide trace" : "Show trace"}
                  onClick={() => onToggleTrace(trace.id)}
                  style={{
                    width: 18,
                    height: 18,
                    padding: 0,
                    borderRadius: 999,
                    color: trace.visible ? "var(--ink-secondary)" : "var(--ink-muted)",
                  }}
                >
                  {trace.visible ? <EyeOpenIcon /> : <EyeClosedIcon />}
                </button>

                {!trace.isPrimary && (
                  <button
                    type="button"
                    className="chrome-icon-btn"
                    aria-label={`Remove ${trace.label}`}
                    title={`Remove ${trace.label}`}
                    onClick={() => onRemoveTrace(trace.id)}
                    style={{
                      width: 18,
                      height: 18,
                      padding: 0,
                      borderRadius: 999,
                      fontSize: 12,
                      lineHeight: 1,
                      color: "var(--ink-muted)",
                    }}
                  >
                    ×
                  </button>
                )}
              </div>
            );
          })
        )}

        {/* + Add Trace button */}
        <button
          type="button"
          className="chrome-pill-btn"
          onClick={onAddTrace}
          title="Load another Bruker, JCAMP-DX (.jdx), Varian, or CSV spectrum into the stack"
          style={{
            height: 24,
            padding: "0 8px",
            borderRadius: 999,
            border: "1px dashed var(--border-strong)",
            fontSize: 11,
            fontWeight: 500,
            color: "var(--ink-secondary)",
          }}
        >
          + Add Trace…
        </button>
      </div>

      {/* Vertical stack spacing slider — shown strictly in Stacked mode */}
      {mode === "stacked" && (
        <>
          <HairlineDivider />
          <label
            title="Vertical offset spacing between stacked spectra"
            style={{
              display: "inline-flex",
              alignItems: "center",
              gap: 5,
              height: 24,
              padding: "0 7px",
              borderRadius: 7,
              background: "var(--bg-panel)",
              border: "1px solid var(--border-subtle)",
              color: "var(--ink-secondary)",
              fontSize: 10.5,
              flexShrink: 0,
              cursor: "default",
            }}
          >
            <StackGapIcon />
            <span>Offset</span>
            <input
              type="range"
              min={0}
              max={100}
              step={1}
              value={clampedSpacing}
              aria-label="Stacked vertical spacing"
              onChange={(e) => onStackSpacingChange(Number(e.target.value))}
              style={{
                width: 64,
                height: 14,
                margin: 0,
                accentColor: "var(--accent)",
                cursor: "pointer",
              }}
            />
            <span
              className="mono"
              style={{
                minWidth: 28,
                textAlign: "right",
                fontSize: 10,
                color: "var(--ink-primary)",
              }}
            >
              {clampedSpacing}%
            </span>
          </label>
        </>
      )}

      <HairlineDivider />

      {/* Predicted Shifts toggle pill */}
      <button
        type="button"
        role="switch"
        aria-checked={showPredicted}
        disabled={predictedDisabled}
        className={`pill-action ${showPredicted ? "is-active" : ""}`}
        onClick={() => onTogglePredicted(!showPredicted)}
        title="Overlay offline ¹H / ¹³C predicted shift markers on the experimental spectrum"
        style={{
          height: 24,
          padding: "0 9px",
          fontSize: 11,
          border: showPredicted ? "1px solid var(--accent)" : "1px solid var(--border-strong)",
          background: showPredicted ? "var(--accent)" : "var(--bg-panel)",
          color: showPredicted ? "var(--ink-on-accent)" : "var(--ink-primary)",
          opacity: predictedDisabled ? 0.45 : 1,
          cursor: predictedDisabled ? "not-allowed" : "pointer",
          flexShrink: 0,
        }}
      >
        <PredictedPeakIcon />
        <span>Predicted Shifts</span>
        {typeof predictedCount === "number" && (
          <span
            className="mono"
            style={{
              fontSize: 9.5,
              padding: "0 4px",
              borderRadius: 999,
              background: showPredicted ? "rgba(255, 255, 255, 0.22)" : "var(--bg-segmented)",
              color: showPredicted ? "var(--ink-on-accent)" : "var(--ink-secondary)",
            }}
          >
            {predictedCount}
          </span>
        )}
      </button>
    </div>
  );
};

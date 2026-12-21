import React, { useState } from "react";
import type { RuntimeStatus, StructureWarningDto } from "../ipc/client";
import { useEphemeralSnapshot } from "../state/ephemeral";
import type { AppMode } from "./TitleBar";

export interface StatusBarProps {
  readonly mode: AppMode;
  readonly statusMessage: string;
  readonly runtimeStatus: RuntimeStatus | null;
  readonly printPreviewLock: boolean;
  readonly hoverKeysEnabled?: boolean;
  readonly onToggleHoverKeys?: () => void;
  readonly warnings?: readonly StructureWarningDto[];
  readonly showWarnings?: boolean;
  readonly onToggleWarnings?: () => void;
  readonly onFocusStructureCheck?: () => void;
}

export const StatusBar: React.FC<StatusBarProps> = React.memo(({
  mode,
  statusMessage,
  runtimeStatus,
  printPreviewLock,
  hoverKeysEnabled = true,
  onToggleHoverKeys,
  warnings = [],
  showWarnings = true,
  onToggleWarnings,
  onFocusStructureCheck,
}) => {
  const { hoveredHit, cursorWorldPt, hoverLabel, hoverWarningSeverity, cursorPpm, telemetry, rustIpcMs } =
    useEphemeralSnapshot();
  const [showDevTelemetry, setShowDevTelemetry] = useState<boolean>(false);

  let errorCount = 0;
  let warningCount = 0;
  let infoCount = 0;
  for (let i = 0; i < warnings.length; i++) {
    const sev = warnings[i]!.severity;
    if (sev === "error") errorCount += 1;
    else if (sev === "warning") warningCount += 1;
    else infoCount += 1;
  }
  const hasIssues = warnings.length > 0;
  const lintPillTone = errorCount > 0 ? "is-error" : warningCount > 0 ? "is-warning" : infoCount > 0 ? "is-info" : "is-valid";
  const lintPillParts: string[] = [];
  if (errorCount > 0) lintPillParts.push(`✕ ${errorCount} error${errorCount === 1 ? "" : "s"}`);
  if (warningCount > 0) lintPillParts.push(`⚠ ${warningCount} warning${warningCount === 1 ? "" : "s"}`);
  if (infoCount > 0 && lintPillParts.length === 0) lintPillParts.push(`ℹ ${infoCount} note${infoCount === 1 ? "" : "s"}`);
  const lintPillLabel = hasIssues ? lintPillParts.join(" · ") : "✓ Valid";
  const lintPillTooltip = hasIssues
    ? `Structure Check: ${lintPillLabel} (click to view in Inspector · ⌥-click to toggle on-canvas halos)`
    : showWarnings
      ? "Structure Check: ON (click to toggle)"
      : "Structure Check: OFF (click to toggle)";

  const promotionLabel =
    runtimeStatus?.promotion_status === "unlocked_via_features"
      ? "120Hz ProMotion"
      : runtimeStatus?.promotion_status === "native_mac_os26_plus"
        ? "macOS 26 Native 120Hz"
        : runtimeStatus?.promotion_status === "mas_build_disabled"
          ? "60Hz (MAS)"
          : "Demand-Driven";

  return (
    <footer
      className="status-bar"
      aria-label="Viewport telemetry status bar"
      title="⌥-click to toggle Rust IPC & refresh telemetry"
      onClick={(e) => {
        if (e.altKey) setShowDevTelemetry((v) => !v);
      }}
    >
      <div className="status-left">
        <span className="status-item">{statusMessage}</span>
        {mode === "draw" && hoveredHit && hoverLabel && (
          <span
            className={`status-badge ${hoverWarningSeverity ? `is-lint-${hoverWarningSeverity}` : ""}`}
            data-hit-kind={hoveredHit.kind}
            data-hit-id={hoveredHit.id}
          >
            {hoverLabel}
          </span>
        )}
        {mode === "draw" && cursorWorldPt && (
          <span className="status-item mono muted">
            ({cursorWorldPt.x.toFixed(1)}, {cursorWorldPt.y.toFixed(1)}) pt
          </span>
        )}
        {mode === "spectra" && cursorPpm !== null && (
          <span className="status-badge mono">δ {cursorPpm.toFixed(3)} ppm</span>
        )}
      </div>

      <div className="status-right">
        {mode === "draw" && (onToggleWarnings || onFocusStructureCheck) && (
          <button
            type="button"
            className={`status-lint-pill ${lintPillTone} ${!showWarnings ? "is-overlay-off" : ""}`}
            data-warning-count={warnings.length}
            onClick={(e) => {
              e.stopPropagation();
              if (hasIssues && !e.altKey) {
                onFocusStructureCheck?.();
              } else {
                onToggleWarnings?.();
              }
            }}
            title={lintPillTooltip}
          >
            {lintPillLabel}
          </button>
        )}
        {mode === "draw" && onToggleHoverKeys && (
          <button
            type="button"
            className={`status-toggle-btn ${hoverKeysEnabled ? "is-on" : ""}`}
            onClick={(e) => {
              e.stopPropagation();
              onToggleHoverKeys();
            }}
            title="Toggle single-key hover editing on atoms & bonds"
          >
            Hover keys: {hoverKeysEnabled ? "On" : "Off"}
          </button>
        )}
        {printPreviewLock && <span className="status-badge accent">Print Lock</span>}
        {showDevTelemetry && (
          <>
            <span className="status-item mono muted">
              Rust IPC: {rustIpcMs.toFixed(2)} ms
            </span>
            <span className="status-item muted">{promotionLabel}</span>
          </>
        )}
        <span
          className={`hz-telemetry mono ${telemetry.idle ? "is-idle" : "is-active"}`}
          title="Live demand-driven canvas redraw rate (strictly 0 Hz when idle; ⌥-click bar for IPC telemetry)"
        >
          <span className="hz-dot" />
          {telemetry.idle ? "0 Hz idle" : `${telemetry.hz} Hz`}
        </span>
      </div>
    </footer>
  );
});

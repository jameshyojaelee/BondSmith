import React from "react";
import type { SchedulerTelemetry } from "../canvas/scheduler";
import type { RuntimeStatus } from "../ipc/client";
import type { DecodedHitEntry } from "../ipc/wire";
import type { AppMode } from "./TitleBar";

export interface StatusBarProps {
  readonly mode: AppMode;
  readonly telemetry: SchedulerTelemetry;
  readonly rustIpcMs: number;
  readonly hoveredHit: DecodedHitEntry | null;
  readonly cursorWorldPt: { x: number; y: number } | null;
  readonly cursorPpm: number | null;
  readonly statusMessage: string;
  readonly runtimeStatus: RuntimeStatus | null;
  readonly printPreviewLock: boolean;
}

export const StatusBar: React.FC<StatusBarProps> = ({
  mode,
  telemetry,
  rustIpcMs,
  hoveredHit,
  cursorWorldPt,
  cursorPpm,
  statusMessage,
  runtimeStatus,
  printPreviewLock,
}) => {
  const promotionLabel =
    runtimeStatus?.promotion_status === "unlocked_via_features"
      ? "120Hz ProMotion"
      : runtimeStatus?.promotion_status === "native_mac_os26_plus"
        ? "macOS 26 Native 120Hz"
        : runtimeStatus?.promotion_status === "mas_build_disabled"
          ? "60Hz (MAS)"
          : "Demand-Driven";

  return (
    <footer className="status-bar" aria-label="Viewport telemetry status bar">
      <div className="status-left">
        <span className="status-item">{statusMessage}</span>
        {mode === "draw" && hoveredHit && (
          <span className="status-badge mono">
            {hoveredHit.kind}: {hoveredHit.id}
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
        {printPreviewLock && <span className="status-badge accent">Print Lock</span>}
        <span className="status-item mono muted">
          Rust IPC: {rustIpcMs.toFixed(2)} ms
        </span>
        <span className="status-item muted">{promotionLabel}</span>
        <span
          className={`hz-telemetry mono ${telemetry.idle ? "is-idle" : "is-active"}`}
          title="Live demand-driven canvas redraw rate (strictly 0 Hz when idle)"
        >
          <span className="hz-dot" />
          {telemetry.idle ? "0 Hz idle" : `${telemetry.hz} Hz`}
        </span>
      </div>
    </footer>
  );
};

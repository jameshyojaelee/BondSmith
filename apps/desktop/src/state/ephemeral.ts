import { useSyncExternalStore } from "react";
import type { SchedulerTelemetry } from "../canvas/scheduler";
import type { WarningSeverity } from "../ipc/client";
import type { DecodedHitEntry } from "../ipc/wire";

export interface EphemeralHoverState {
  readonly hoveredHit: DecodedHitEntry | null;
  readonly cursorWorldPt: { readonly x: number; readonly y: number } | null;
  readonly hoverLabel: string | null;
  readonly hoverWarningSeverity: WarningSeverity | null;
}

export interface EphemeralSnapshot {
  readonly hoveredHit: DecodedHitEntry | null;
  readonly cursorWorldPt: { readonly x: number; readonly y: number } | null;
  readonly hoverLabel: string | null;
  readonly hoverWarningSeverity: WarningSeverity | null;
  readonly cursorPpm: number | null;
  readonly telemetry: SchedulerTelemetry;
  readonly rustIpcMs: number;
  readonly spectraBytes: number;
}

const IDLE_TELEMETRY: SchedulerTelemetry = {
  hz: 0,
  idle: true,
  lastRenderMs: 0,
  totalFrames: 0,
};

let snapshot: EphemeralSnapshot = {
  hoveredHit: null,
  cursorWorldPt: null,
  hoverLabel: null,
  hoverWarningSeverity: null,
  cursorPpm: null,
  telemetry: IDLE_TELEMETRY,
  rustIpcMs: 0,
  spectraBytes: 0,
};

export interface EphemeralIpcTiming {
  readonly rustIpcMs: number;
  readonly spectraBytes: number;
}

const listeners = new Set<() => void>();
const ipcTimingListeners = new Set<() => void>();
let ipcTimingSnapshot: EphemeralIpcTiming = { rustIpcMs: 0, spectraBytes: 0 };

function emit(): void {
  for (const fn of listeners) fn();
}

function emitIpcTiming(): void {
  for (const fn of ipcTimingListeners) fn();
}

export function subscribeEphemeral(listener: () => void): () => void {
  listeners.add(listener);
  return () => {
    listeners.delete(listener);
  };
}

export function getEphemeralSnapshot(): EphemeralSnapshot {
  return snapshot;
}

export function useEphemeralSnapshot(): EphemeralSnapshot {
  return useSyncExternalStore(subscribeEphemeral, getEphemeralSnapshot, getEphemeralSnapshot);
}

export function subscribeEphemeralIpcTiming(listener: () => void): () => void {
  ipcTimingListeners.add(listener);
  return () => {
    ipcTimingListeners.delete(listener);
  };
}

export function getEphemeralIpcTiming(): EphemeralIpcTiming {
  return ipcTimingSnapshot;
}

/** Slice hook that notifies ONLY when `rustIpcMs` or `spectraBytes` changes (0 re-renders on 120 Hz hover/cursor). */
export function useEphemeralIpcTiming(): EphemeralIpcTiming {
  return useSyncExternalStore(
    subscribeEphemeralIpcTiming,
    getEphemeralIpcTiming,
    getEphemeralIpcTiming,
  );
}

export function setEphemeralHover(
  hoveredHit: DecodedHitEntry | null,
  cursorWorldPt: { readonly x: number; readonly y: number } | null,
  hoverLabel: string | null = null,
  hoverWarningSeverity: WarningSeverity | null = null,
): void {
  if (
    snapshot.hoveredHit?.id === hoveredHit?.id &&
    snapshot.hoveredHit?.kind === hoveredHit?.kind &&
    snapshot.hoverLabel === hoverLabel &&
    snapshot.hoverWarningSeverity === hoverWarningSeverity &&
    snapshot.cursorWorldPt?.x === cursorWorldPt?.x &&
    snapshot.cursorWorldPt?.y === cursorWorldPt?.y
  ) {
    return;
  }
  snapshot = { ...snapshot, hoveredHit, cursorWorldPt, hoverLabel, hoverWarningSeverity };
  emit();
}

export function setEphemeralCursorPpm(cursorPpm: number | null): void {
  if (snapshot.cursorPpm === cursorPpm) return;
  snapshot = { ...snapshot, cursorPpm };
  emit();
}

export function setEphemeralTelemetry(telemetry: SchedulerTelemetry): void {
  const prev = snapshot.telemetry;
  if (
    prev.hz === telemetry.hz &&
    prev.idle === telemetry.idle &&
    prev.totalFrames === telemetry.totalFrames
  ) {
    return;
  }
  snapshot = { ...snapshot, telemetry };
  emit();
}

export function setEphemeralIpcTiming(rustIpcMs: number, spectraBytes?: number): void {
  const nextBytes = spectraBytes ?? snapshot.spectraBytes;
  if (snapshot.rustIpcMs === rustIpcMs && snapshot.spectraBytes === nextBytes) return;
  snapshot = { ...snapshot, rustIpcMs, spectraBytes: nextBytes };
  ipcTimingSnapshot = { rustIpcMs, spectraBytes: nextBytes };
  emit();
  emitIpcTiming();
}

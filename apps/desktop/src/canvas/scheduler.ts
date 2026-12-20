/**
 * Strict 0 Hz Idle Demand-Driven Frame Scheduler.
 *
 * NEVER runs a continuous `requestAnimationFrame` loop.
 * Schedules at most ONE `requestAnimationFrame` ONLY when input, drag-phasing,
 * camera motion, resize, or Rust IPC explicitly marks the viewport dirty.
 * Emits live Hz telemetry that drops cleanly to `0 Hz` when idle.
 */

export interface SchedulerTelemetry {
  readonly hz: number;
  readonly idle: boolean;
  readonly lastRenderMs: number;
  readonly totalFrames: number;
}

export class DemandScheduler {
  private rafId: number | null = null;
  private idleTimerId: number | null = null;
  private lastTimestamp = 0;
  private readonly frameTimestamps: number[] = [];
  private totalFrames = 0;
  private lastRenderMs = 0;
  private readonly onFrame: (dtMs: number) => void;
  private readonly onTelemetry: (telemetry: SchedulerTelemetry) => void;
  private disposed = false;

  constructor(
    onFrame: (dtMs: number) => void,
    onTelemetry: (telemetry: SchedulerTelemetry) => void,
  ) {
    this.onFrame = onFrame;
    this.onTelemetry = onTelemetry;
  }

  /** Marks the viewport dirty and schedules a single rAF if not already queued. */
  public markDirty(): void {
    if (this.disposed || this.rafId !== null) return;
    this.rafId = window.requestAnimationFrame(this.executeFrame);
  }

  private readonly executeFrame = (timestamp: number): void => {
    this.rafId = null;
    if (this.disposed) return;

    const dtMs = this.lastTimestamp > 0 ? Math.min(100, timestamp - this.lastTimestamp) : 8.33;
    this.lastTimestamp = timestamp;

    const t0 = performance.now();
    this.onFrame(dtMs);
    this.lastRenderMs = performance.now() - t0;
    this.totalFrames += 1;

    // Sliding 1-second window for active Hz readout
    this.frameTimestamps.push(timestamp);
    const cutoff = timestamp - 1000;
    while (this.frameTimestamps.length > 0 && this.frameTimestamps[0]! < cutoff) {
      this.frameTimestamps.shift();
    }

    this.onTelemetry({
      hz: this.frameTimestamps.length,
      idle: false,
      lastRenderMs: this.lastRenderMs,
      totalFrames: this.totalFrames,
    });

    // Reset single idle decay timer (uses setTimeout, NEVER requestAnimationFrame)
    if (this.idleTimerId !== null) {
      window.clearTimeout(this.idleTimerId);
    }
    this.idleTimerId = window.setTimeout(() => {
      this.idleTimerId = null;
      if (this.disposed || this.rafId !== null) return;
      this.frameTimestamps.length = 0;
      this.lastTimestamp = 0;
      this.onTelemetry({
        hz: 0,
        idle: true,
        lastRenderMs: this.lastRenderMs,
        totalFrames: this.totalFrames,
      });
    }, 450);
  };

  public dispose(): void {
    this.disposed = true;
    if (this.rafId !== null) {
      window.cancelAnimationFrame(this.rafId);
      this.rafId = null;
    }
    if (this.idleTimerId !== null) {
      window.clearTimeout(this.idleTimerId);
      this.idleTimerId = null;
    }
  }
}

import RBush from "rbush";
import type { DecodedHitEntry, HitKind } from "../ipc/wire";

interface HitBoxItem {
  minX: number;
  minY: number;
  maxX: number;
  maxY: number;
  entry: DecodedHitEntry;
}

export interface SnapGuideResult {
  readonly startX: number;
  readonly startY: number;
  readonly endX: number;
  readonly endY: number;
  readonly snappedAngleDeg: number;
  readonly mergeTarget: DecodedHitEntry | null;
}

const PRIORITY: Record<HitKind, number> = {
  atom: 4,
  superatom: 3,
  bond: 2,
  anchor: 1,
  label: 0,
};

/**
 * Read-only TypeScript `rbush` spatial hit cache populated exclusively from
 * Rust-emitted `HitIndexBuffer` AABBs.
 *
 * Delivers sub-15 us zero-IPC hover queries, 15-degree angular snap guides,
 * and magnetic atom-merge detection for Layer-1 interactive ghost overlays.
 */
export class ReadOnlyHitCache {
  private readonly tree = new RBush<HitBoxItem>();

  public load(entries: readonly DecodedHitEntry[]): void {
    this.tree.clear();
    const items: HitBoxItem[] = entries.map((entry) => ({
      minX: entry.minX,
      minY: entry.minY,
      maxX: entry.maxX,
      maxY: entry.maxY,
      entry,
    }));
    this.tree.load(items);
  }

  public queryPoint(xPt: number, yPt: number, tolerancePt = 1.5): DecodedHitEntry | null {
    const candidates = this.tree.search({
      minX: xPt - tolerancePt,
      minY: yPt - tolerancePt,
      maxX: xPt + tolerancePt,
      maxY: yPt + tolerancePt,
    });
    if (candidates.length === 0) return null;

    let best: DecodedHitEntry | null = null;
    let bestPriority = -1;
    let bestDistSq = Infinity;

    for (let i = 0; i < candidates.length; i++) {
      const entry = candidates[i]!.entry;
      const prio = PRIORITY[entry.kind];
      const dx = xPt - entry.anchorX;
      const dy = yPt - entry.anchorY;
      const d2 = dx * dx + dy * dy;

      if (prio > bestPriority || (prio === bestPriority && d2 < bestDistSq)) {
        best = entry;
        bestPriority = prio;
        bestDistSq = d2;
      }
    }
    return best;
  }

  /**
   * Computes a 15-degree angular snap guide from `anchor` toward cursor `(cursorX, cursorY)`
   * and checks for magnetic atom merge targets within `mergeRadiusPt`.
   */
  public computeSnapGuide(
    anchor: DecodedHitEntry,
    cursorX: number,
    cursorY: number,
    fixedBondLengthPt: number,
    mergeRadiusPt = 4.5,
  ): SnapGuideResult {
    const mergeCandidate = this.queryPoint(cursorX, cursorY, mergeRadiusPt);
    if (
      mergeCandidate &&
      mergeCandidate.kind === "atom" &&
      mergeCandidate.id !== anchor.id
    ) {
      const angleDeg =
        (Math.atan2(mergeCandidate.anchorY - anchor.anchorY, mergeCandidate.anchorX - anchor.anchorX) *
          180) /
        Math.PI;
      return {
        startX: anchor.anchorX,
        startY: anchor.anchorY,
        endX: mergeCandidate.anchorX,
        endY: mergeCandidate.anchorY,
        snappedAngleDeg: Math.round(angleDeg),
        mergeTarget: mergeCandidate,
      };
    }

    const rawAngle = Math.atan2(cursorY - anchor.anchorY, cursorX - anchor.anchorX);
    const stepRad = (15 * Math.PI) / 180;
    const snappedRad = Math.round(rawAngle / stepRad) * stepRad;
    const snappedAngleDeg = Math.round((snappedRad * 180) / Math.PI);

    return {
      startX: anchor.anchorX,
      startY: anchor.anchorY,
      endX: anchor.anchorX + Math.cos(snappedRad) * fixedBondLengthPt,
      endY: anchor.anchorY + Math.sin(snappedRad) * fixedBondLengthPt,
      snappedAngleDeg,
      mergeTarget: null,
    };
  }
}

import RBush from "rbush";
import { isSchemeHitKind, type DecodedHitEntry, type HitKind } from "../ipc/wire";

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
  /** Display-space angle (degrees, Y-down) sent verbatim to Rust. */
  readonly snappedAngleDeg: number;
  readonly mergeTarget: DecodedHitEntry | null;
}

export interface BondEnds {
  readonly id: string;
  readonly a: string;
  readonly b: string;
  readonly x1: number;
  readonly y1: number;
  readonly x2: number;
  readonly y2: number;
}

/** One independently movable artboard unit (a connected molecule or one scheme object), display space. */
export interface LayoutUnit {
  readonly key: string;
  readonly minX: number;
  readonly minY: number;
  readonly maxX: number;
  readonly maxY: number;
  /** Atom ids for molecule units (empty for scheme objects). */
  readonly atoms: ReadonlySet<string>;
  /** Scheme object id for object units (`null` for molecules). */
  readonly objectId: string | null;
}

const PRIORITY: Record<HitKind, number> = {
  atom: 6,
  superatom: 5,
  bond: 4,
  stamp: 4,
  arrow: 3,
  textbox: 2,
  label: 1,
  // Framing shapes only catch clicks near their border, and lose to anything drawn inside them.
  shape: 0,
};

/**
 * Read-only TypeScript `rbush` spatial hit cache populated exclusively from
 * Rust-emitted `HitIndexBuffer` AABBs (display space, Y-down).
 *
 * Bond hit entries follow the Rust `compile_scene` convention: `anchor` = bond midpoint,
 * `aux` = absolute END point, so START = `2 * anchor - aux`.
 * Atom-label boxes (`label`) are folded into their atom so hovering the glyphs targets the atom.
 */
export class ReadOnlyHitCache {
  private readonly tree = new RBush<HitBoxItem>();
  private readonly atoms = new Map<string, DecodedHitEntry>();
  private readonly bondEnds = new Map<string, BondEnds>();
  private readonly superToAtom = new Map<string, string>();
  private readonly adjacency = new Map<string, string[]>();
  private readonly objects = new Map<string, DecodedHitEntry>();

  public load(entries: readonly DecodedHitEntry[]): void {
    this.tree.clear();
    this.atoms.clear();
    this.bondEnds.clear();
    this.superToAtom.clear();
    this.adjacency.clear();
    this.objects.clear();

    const items: HitBoxItem[] = [];
    for (const raw of entries) {
      const entry: DecodedHitEntry =
        raw.kind === "label" ? { ...raw, kind: "atom", auxX: 0, auxY: 0 } : raw;
      if (raw.kind === "atom") this.atoms.set(raw.id, raw);
      if (isSchemeHitKind(raw.kind)) this.objects.set(raw.id, raw);
      items.push({ minX: entry.minX, minY: entry.minY, maxX: entry.maxX, maxY: entry.maxY, entry });
    }
    this.tree.load(items);

    const atomAt = (x: number, y: number): string | null => {
      for (const [id, a] of this.atoms) {
        if (Math.abs(a.anchorX - x) < 0.02 && Math.abs(a.anchorY - y) < 0.02) return id;
      }
      return null;
    };
    for (const e of entries) {
      if (e.kind === "bond") {
        const x2 = e.auxX;
        const y2 = e.auxY;
        const x1 = 2 * e.anchorX - x2;
        const y1 = 2 * e.anchorY - y2;
        const a = atomAt(x1, y1);
        const b = atomAt(x2, y2);
        if (a && b) {
          this.bondEnds.set(e.id, { id: e.id, a, b, x1, y1, x2, y2 });
          this.adjacency.set(a, [...(this.adjacency.get(a) ?? []), b]);
          this.adjacency.set(b, [...(this.adjacency.get(b) ?? []), a]);
        }
      } else if (e.kind === "superatom") {
        const a = atomAt(e.anchorX, e.anchorY);
        if (a) this.superToAtom.set(e.id, a);
      }
    }
  }

  public atom(id: string): DecodedHitEntry | undefined {
    return this.atoms.get(this.superToAtom.get(id) ?? id);
  }

  public allAtoms(): IterableIterator<DecodedHitEntry> {
    return this.atoms.values();
  }

  public allBonds(): IterableIterator<BondEnds> {
    return this.bondEnds.values();
  }

  public bond(id: string): BondEnds | undefined {
    return this.bondEnds.get(id);
  }

  /** Scheme object hit entry (`arr_*`, `txt_*`, `shp_*`, `stm_*`). */
  public object(id: string): DecodedHitEntry | undefined {
    return this.objects.get(id);
  }

  public allObjects(): IterableIterator<DecodedHitEntry> {
    return this.objects.values();
  }

  /**
   * Every movable unit on the artboard: connected molecules (AABB of atom anchors) and scheme
   * objects (Rust-emitted AABBs). Used for live smart-alignment guides while dragging.
   */
  public layoutUnits(): LayoutUnit[] {
    const units: LayoutUnit[] = [];
    const seen = new Set<string>();
    for (const id of this.atoms.keys()) {
      if (seen.has(id)) continue;
      const frag = this.fragmentOf(id).atoms;
      let minX = Infinity;
      let minY = Infinity;
      let maxX = -Infinity;
      let maxY = -Infinity;
      for (const a of frag) {
        seen.add(a);
        const e = this.atoms.get(a);
        if (!e) continue;
        minX = Math.min(minX, e.anchorX);
        minY = Math.min(minY, e.anchorY);
        maxX = Math.max(maxX, e.anchorX);
        maxY = Math.max(maxY, e.anchorY);
      }
      if (Number.isFinite(minX)) units.push({ key: `mol:${id}`, minX, minY, maxX, maxY, atoms: frag, objectId: null });
    }
    for (const o of this.objects.values()) {
      units.push({
        key: `obj:${o.id}`,
        minX: o.minX,
        minY: o.minY,
        maxX: o.maxX,
        maxY: o.maxY,
        atoms: new Set(),
        objectId: o.id,
      });
    }
    return units;
  }

  /** Maps `s_N` superatom ids to their attachment atom id (identity for atom ids). */
  public atomIdFor(id: string): string {
    return this.superToAtom.get(id) ?? id;
  }

  /** Connected fragment (atom ids + bond ids) containing `atomId`. */
  public fragmentOf(atomId: string): { atoms: Set<string>; bonds: Set<string> } {
    const start = this.atomIdFor(atomId);
    const atoms = new Set<string>([start]);
    const queue = [start];
    while (queue.length > 0) {
      const cur = queue.pop()!;
      for (const n of this.adjacency.get(cur) ?? []) {
        if (!atoms.has(n)) {
          atoms.add(n);
          queue.push(n);
        }
      }
    }
    const bonds = new Set<string>();
    for (const b of this.bondEnds.values()) {
      if (atoms.has(b.a) && atoms.has(b.b)) bonds.add(b.id);
    }
    return { atoms, bonds };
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
      let d2: number;
      const ends = entry.kind === "bond" ? this.bondEnds.get(entry.id) : undefined;
      if (entry.kind === "arrow") {
        // Arrow convention: anchor = start, aux = end (AABB also covers its labels).
        const vx = entry.auxX - entry.anchorX;
        const vy = entry.auxY - entry.anchorY;
        const len2 = Math.max(1e-9, vx * vx + vy * vy);
        const t = Math.max(0, Math.min(1, ((xPt - entry.anchorX) * vx + (yPt - entry.anchorY) * vy) / len2));
        const px = entry.anchorX + t * vx - xPt;
        const py = entry.anchorY + t * vy - yPt;
        d2 = px * px + py * py;
      } else if (entry.kind === "shape") {
        const height = entry.maxY - entry.minY;
        const edge = Math.min(
          Math.abs(xPt - entry.minX),
          Math.abs(xPt - entry.maxX),
          Math.abs(yPt - entry.minY),
          Math.abs(yPt - entry.maxY),
        );
        const inside = xPt >= entry.minX && xPt <= entry.maxX && yPt >= entry.minY && yPt <= entry.maxY;
        // Solid HeaderBar banners are compact filled strips (<= 28 pt tall): hit anywhere inside.
        // Tall framing boxes (CalloutBox / ArcBracket) only catch clicks near their border.
        if (inside && height <= 28) {
          d2 = 0;
        } else if (inside && edge > tolerancePt + 1.5) {
          continue;
        } else {
          d2 = edge * edge;
        }
      } else if (ends) {
        // Distance to the bond SEGMENT (not its midpoint) so long bonds hover naturally.
        const vx = ends.x2 - ends.x1;
        const vy = ends.y2 - ends.y1;
        const len2 = Math.max(1e-9, vx * vx + vy * vy);
        const t = Math.max(0, Math.min(1, ((xPt - ends.x1) * vx + (yPt - ends.y1) * vy) / len2));
        const px = ends.x1 + t * vx - xPt;
        const py = ends.y1 + t * vy - yPt;
        d2 = px * px + py * py;
        if (d2 > (tolerancePt + 1.2) ** 2) continue;
      } else {
        const dx = xPt - entry.anchorX;
        const dy = yPt - entry.anchorY;
        d2 = dx * dx + dy * dy;
      }

      if (prio > bestPriority || (prio === bestPriority && d2 < bestDistSq)) {
        best = entry;
        bestPriority = prio;
        bestDistSq = d2;
      }
    }
    return best;
  }

  /**
   * 15-degree angular snap guide from `(startX, startY)` toward the cursor (display space),
   * with magnetic merge onto an existing atom within `mergeRadiusPt`.
   */
  public computeSnapGuide(
    startX: number,
    startY: number,
    anchorId: string | null,
    cursorX: number,
    cursorY: number,
    fixedBondLengthPt: number,
    mergeRadiusPt = 4.5,
  ): SnapGuideResult {
    const mergeCandidate = this.queryPoint(cursorX, cursorY, mergeRadiusPt);
    if (
      mergeCandidate &&
      mergeCandidate.kind === "atom" &&
      mergeCandidate.id !== anchorId
    ) {
      const angleDeg =
        (Math.atan2(mergeCandidate.anchorY - startY, mergeCandidate.anchorX - startX) * 180) / Math.PI;
      return {
        startX,
        startY,
        endX: mergeCandidate.anchorX,
        endY: mergeCandidate.anchorY,
        snappedAngleDeg: angleDeg,
        mergeTarget: mergeCandidate,
      };
    }

    const rawAngle = Math.atan2(cursorY - startY, cursorX - startX);
    const stepRad = (15 * Math.PI) / 180;
    const snappedRad = Math.round(rawAngle / stepRad) * stepRad;
    const snappedAngleDeg = Math.round((snappedRad * 180) / Math.PI);

    return {
      startX,
      startY,
      endX: startX + Math.cos(snappedRad) * fixedBondLengthPt,
      endY: startY + Math.sin(snappedRad) * fixedBondLengthPt,
      snappedAngleDeg,
      mergeTarget: null,
    };
  }
}

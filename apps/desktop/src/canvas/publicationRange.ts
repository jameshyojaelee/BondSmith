import type { DecodedNmrEnvelope } from "../ipc/wire";

/** The range of a spectrum in a paper, in ppm; `left` is the larger number. */
export interface PpmRange {
  readonly left: number;
  readonly right: number;
}

/** What was typed instead of the usual bounds; empty where the usual one holds. */
export interface TypedRange {
  readonly left: string;
  readonly right: string;
}

export const PAPER_NUCLEI = [
  ["1H", "¹H"],
  ["13C", "¹³C, DEPT"],
  ["19F", "¹⁹F"],
  ["31P", "³¹P"],
  ["11B", "¹¹B"],
  ["15N", "¹⁵N"],
  ["29Si", "²⁹Si"],
] as const;
export type PaperNucleus = (typeof PAPER_NUCLEI)[number][0];

export interface PaperRanges {
  /** Wider when there are peaks outside. */
  readonly widen: boolean;
  /** Empty bounds: the whole spectrum. */
  readonly ranges: Readonly<Partial<Record<PaperNucleus, TypedRange>>>;
}

export const DEFAULT_PAPER_RANGES: PaperRanges = {
  widen: true,
  ranges: { "1H": { left: "10", right: "0" }, "13C": { left: "210", right: "0" } },
};
const KEY = "bondsmith.spectra.paperRanges.v1";
export const PAPER_RANGES_CHANGED = "bondsmith:spectra-paper-ranges";

export function readPaperRanges(): PaperRanges {
  try {
    const s = JSON.parse(window.localStorage.getItem(KEY) ?? "null") as Partial<PaperRanges> | null;
    if (!s || typeof s.ranges !== "object" || s.ranges === null) return DEFAULT_PAPER_RANGES;
    const saved = s.ranges;
    const text = (v: unknown): string => (typeof v === "string" ? v : "");
    return {
      widen: s.widen !== false,
      ranges: Object.fromEntries(
        PAPER_NUCLEI.map(([id]) => [id, { left: text(saved[id]?.left), right: text(saved[id]?.right) }]),
      ),
    };
  } catch {
    return DEFAULT_PAPER_RANGES;
  }
}

export function savePaperRanges(next: PaperRanges): void {
  try {
    window.localStorage.setItem(KEY, JSON.stringify(next));
  } catch {
    return;
  }
  window.dispatchEvent(new Event(PAPER_RANGES_CHANGED));
}

function paperNucleus(nucleus: string): PaperNucleus | null {
  const n = nucleus.toUpperCase();
  if (n.includes("DEPT")) return "13C";
  // 1H last: it is in the names of some experiments on other nuclei.
  return [...PAPER_NUCLEI].reverse().find(([id]) => n.includes(id.toUpperCase()))?.[0] ?? null;
}

/**
 * The usual bounds, wider where a peak lies outside or on a bound: one that was picked, or one that
 * stands clear of the noise. `env` is the whole spectrum.
 */
export function publicationRange(
  env: DecodedNmrEnvelope | null,
  nucleus: string,
  picked: readonly number[],
  full: PpmRange,
): PpmRange {
  const { widen, ranges } = readPaperRanges();
  const id = paperNucleus(nucleus);
  const typed = id ? ranges[id] : undefined;
  if (!typed || (typed.left.trim() === "" && typed.right.trim() === "")) return full;
  const usual = withTyped(full, typed, full);
  if (!widen) return usual;
  const [pad, step] = id === "1H" ? [0.2, 0.5] : [2, 5];
  const outside = picked.filter((p) => Number.isFinite(p));
  if (env && env.numBins > 0) {
    const low = (i: number): number => env.minMaxBins[i * 2] ?? 0;
    const high = (i: number): number => env.minMaxBins[i * 2 + 1] ?? 0;
    // Peaks that point down, as in DEPT, count as well.
    const tops = Array.from({ length: env.numBins }, (_, i) => Math.max(high(i), -low(i)));
    const spans = tops.map((_, i) => high(i) - low(i));
    const median = (v: readonly number[]): number => [...v].sort((a, b) => a - b)[v.length >> 1] ?? 0;
    const level = median(tops);
    const least = Math.max(10 * median(spans), 0.005 * Math.max(...tops));
    tops.forEach((t, i) => {
      if (t - level > least) outside.push(env.ppmLeft - ((i + 0.5) / env.numBins) * (env.ppmLeft - env.ppmRight));
    });
  }
  // A peak right on a bound, such as TMS at 0, would be cut in half.
  const near = pad / 4;
  const high = Math.max(...outside.filter((p) => p > usual.left - near), -Infinity);
  const low = Math.min(...outside.filter((p) => p < usual.right + near), Infinity);
  return {
    left: Math.min(full.left, Number.isFinite(high) ? Math.ceil((high + pad) / step) * step : usual.left),
    right: Math.max(full.right, Number.isFinite(low) ? Math.floor((low - pad) / step) * step : usual.right),
  };
}

/** The typed bounds in place of the usual ones, inside the spectrum and in the right order. */
export function withTyped(usual: PpmRange, typed: TypedRange | undefined, full: PpmRange): PpmRange {
  const read = (text: string | undefined, other: number): number => {
    const v = Number((text ?? "").trim().replace(",", "."));
    return (text ?? "").trim() !== "" && Number.isFinite(v) ? v : other;
  };
  const a = read(typed?.left, usual.left);
  const b = read(typed?.right, usual.right);
  const left = Math.min(full.left, Math.max(a, b));
  const right = Math.max(full.right, Math.min(a, b));
  return left - right > 0.01 ? { left, right } : usual;
}

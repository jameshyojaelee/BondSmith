import type { ResolvedTheme } from "./theme";

const KEY = "bondsmith.spectra.contourStyle.v1";

/** How the contours of a 2D spectrum are colored: one color for peaks up, one for peaks down. */
export interface ContourStyle {
  /** One of the pairs below, or "own". */
  readonly pair: string;
  readonly positive: string;
  readonly negative: string;
  /** Weak levels are pale and strong ones deep. */
  readonly gradient: boolean;
}

/** Name, then up and down in the light theme, then up and down in the dark theme. */
export const CONTOUR_PAIRS: readonly (readonly [string, string, string, string, string])[] = [
  ["Blue / orange", "#0072b2", "#d55e00", "#009e73", "#e69f00"],
  ["Red / blue", "#dc1414", "#1428dc", "#ff6b6b", "#7f9bff"],
  ["Black / red", "#1a1a1a", "#d01c1c", "#e8e8e8", "#ff6b6b"],
  ["Green / violet", "#1b7837", "#762a83", "#5ccf8f", "#c79bff"],
];

const isHex = (h: unknown): h is string => typeof h === "string" && /^#[0-9a-f]{6}$/i.test(h);
const DEFAULT: ContourStyle = { pair: CONTOUR_PAIRS[0]![0], positive: "#0072b2", negative: "#d55e00", gradient: false };

export function readContourStyle(): ContourStyle {
  try {
    const s = JSON.parse(window.localStorage.getItem(KEY) ?? "null") as Partial<ContourStyle> | null;
    if (!s) return DEFAULT;
    const pair = s.pair === "own" || CONTOUR_PAIRS.some(([n]) => n === s.pair) ? s.pair! : DEFAULT.pair;
    return {
      pair,
      positive: isHex(s.positive) ? s.positive : DEFAULT.positive,
      negative: isHex(s.negative) ? s.negative : DEFAULT.negative,
      gradient: s.gradient === true,
    };
  } catch {
    return DEFAULT;
  }
}

export function saveContourStyle(style: ContourStyle): void {
  try {
    window.localStorage.setItem(KEY, JSON.stringify(style));
  } catch {
    // The choice lasts for this session.
  }
}

export function contourPair(
  style: ContourStyle | undefined,
  dark: boolean,
): { readonly positive: string; readonly negative: string } {
  const s = style ?? DEFAULT;
  if (s.pair === "own") return { positive: s.positive, negative: s.negative };
  const p = CONTOUR_PAIRS.find(([n]) => n === s.pair) ?? CONTOUR_PAIRS[0]!;
  return dark ? { positive: p[3], negative: p[4] } : { positive: p[1], negative: p[2] };
}

/** Color of a level at `t`, from 0 for the lowest to 1 for the highest. */
export function gradientColor(color: string, t: number, theme: ResolvedTheme): string {
  const c = [1, 3, 5].map((i) => parseInt(color.slice(i, i + 2), 16));
  const [pale, deep] = theme === "dark" ? [30, 255] : [255, 0];
  const [to, k] = t < 0.5 ? [pale, 0.62 * (1 - t * 2)] : [deep, 0.6 * (t * 2 - 1)];
  return `rgb(${c.map((v) => Math.round(v + (to - v) * k)).join(", ")})`;
}

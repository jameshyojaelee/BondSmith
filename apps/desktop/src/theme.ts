/**
 * Appearance (Dark / Light) management.
 *
 * - Defaults to the macOS / OS appearance (`prefers-color-scheme`).
 * - An explicit user choice persists in `localStorage` (`bondsmith.theme`).
 * - Print Preview Lock ignores the theme entirely (canvases force #FFFFFF paper / #000000 ink).
 */

export type ThemePreference = "system" | "light" | "dark";
export type ResolvedTheme = "light" | "dark";

const STORAGE_KEY = "bondsmith.theme";

export function readThemePreference(): ThemePreference {
  try {
    const raw = window.localStorage.getItem(STORAGE_KEY);
    if (raw === "light" || raw === "dark" || raw === "system") return raw;
  } catch {
    // Storage unavailable (private mode / sandbox): fall back to the system appearance.
  }
  return "system";
}

export function saveThemePreference(pref: ThemePreference): void {
  try {
    window.localStorage.setItem(STORAGE_KEY, pref);
  } catch {
    // Non-fatal: the choice still applies for this session.
  }
}

export function systemTheme(): ResolvedTheme {
  if (typeof window === "undefined" || typeof window.matchMedia !== "function") return "light";
  return window.matchMedia("(prefers-color-scheme: dark)").matches ? "dark" : "light";
}

export function resolveTheme(pref: ThemePreference): ResolvedTheme {
  return pref === "system" ? systemTheme() : pref;
}

/** Applies the resolved theme to `<html>` (CSS tokens + native form controls). */
export function applyThemeToDocument(theme: ResolvedTheme): void {
  const root = document.documentElement;
  root.dataset.theme = theme;
  root.style.colorScheme = theme;
}

/** Canvas2D palette shared by the Draw and Spectra viewports. */
export interface CanvasPalette {
  readonly paper: string;
  readonly ink: string;
  readonly grid: string;
  readonly axis: string;
  readonly axisLabel: string;
  readonly accent: string;
  readonly accentSoft: string;
  readonly accentFaint: string;
  readonly danger: string;
  readonly dangerSoft: string;
  readonly ghost: string;
  readonly trace: string;
  readonly pillBg: string;
  readonly pillText: string;
}

export const DARK_PALETTE: CanvasPalette = {
  paper: "#0c0d10",
  ink: "#eceef2",
  grid: "rgba(236, 238, 242, 0.075)",
  axis: "#5b6170",
  axisLabel: "#a9afbb",
  accent: "#d92d3a",
  accentSoft: "rgba(217, 45, 58, 0.22)",
  accentFaint: "rgba(217, 45, 58, 0.12)",
  danger: "#f43f5e",
  dangerSoft: "rgba(244, 63, 94, 0.26)",
  ghost: "#f43f5e",
  trace: "#eceef2",
  pillBg: "rgba(236, 238, 242, 0.94)",
  pillText: "#0c0d10",
};

export const LIGHT_PALETTE: CanvasPalette = {
  paper: "#ffffff",
  ink: "#111214",
  grid: "rgba(17, 18, 20, 0.09)",
  axis: "#8a8f99",
  axisLabel: "#4a4f58",
  accent: "#c81e32",
  accentSoft: "rgba(200, 30, 50, 0.16)",
  accentFaint: "rgba(200, 30, 50, 0.08)",
  danger: "#c81e32",
  dangerSoft: "rgba(200, 30, 50, 0.2)",
  ghost: "#c81e32",
  trace: "#111214",
  pillBg: "rgba(17, 18, 20, 0.9)",
  pillText: "#f7f6f2",
};

export function canvasPalette(theme: ResolvedTheme): CanvasPalette {
  return theme === "dark" ? DARK_PALETTE : LIGHT_PALETTE;
}

const inkCache = new Map<string, string>();

/**
 * Remaps a Rust-emitted BSDS colour for on-screen display (never for export / print):
 * - Near-neutral dark ink (`#000000`, `#111111`, `#0f172a`, ...) -> platinum `#eceef2` in Dark Mode,
 *   carbon `#111214` in Light Mode (decided by luminance + chroma, not exact hex).
 * - Element accent colours (O, N, S, halogens) keep their hue and are lightened 40% in Dark Mode.
 */
export function themeInk(css: string, theme: ResolvedTheme): string {
  const key = `${theme}|${css}`;
  const cached = inkCache.get(key);
  if (cached) return cached;
  const m = /^rgba?\((\d+),\s*(\d+),\s*(\d+)(?:,\s*([\d.]+))?\)$/.exec(css.trim());
  let out = css;
  if (m) {
    const r = Number(m[1]);
    const g = Number(m[2]);
    const b = Number(m[3]);
    const a = m[4] !== undefined ? Number(m[4]) : 1;
    const lum = (0.2126 * r + 0.7152 * g + 0.0722 * b) / 255;
    const chroma = Math.max(r, g, b) - Math.min(r, g, b);
    const neutralDark = lum < 0.32 && chroma < 48;
    if (neutralDark) {
      out = theme === "dark" ? `rgba(236,238,242,${a})` : `rgba(17,18,20,${a})`;
    } else if (theme === "dark") {
      const lift = (c: number): number => Math.round(c + (255 - c) * 0.4);
      out = `rgba(${lift(r)},${lift(g)},${lift(b)},${a})`;
    }
  }
  inkCache.set(key, out);
  return out;
}

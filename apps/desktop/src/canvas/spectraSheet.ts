/** The sheet the 1D spectrum is drawn on: as large as the window, or paper that is only scaled to fit it. */
export type SpectraSheet = "window" | "a4-landscape" | "a4-portrait";

export const SPECTRA_SHEETS: readonly (readonly [SpectraSheet, string])[] = [
  ["window", "Window"],
  ["a4-landscape", "A4 landscape"],
  ["a4-portrait", "A4 portrait"],
];

const PX_PER_MM = 96 / 25.4;
const A4 = [297 * PX_PER_MM, 210 * PX_PER_MM] as const;

/** Paper size in CSS pixels; `null` when the window sets it. */
export function sheetSize(sheet: SpectraSheet): { readonly width: number; readonly height: number } | null {
  if (sheet === "a4-landscape") return { width: A4[0], height: A4[1] };
  if (sheet === "a4-portrait") return { width: A4[1], height: A4[0] };
  return null;
}

const SHEET_KEY = "bondsmith.spectra.sheet.v1";
const SHEET_EVENT = "bondsmith:spectra-sheet";
let current: SpectraSheet | null = null;

export const isSpectraSheet = (v: unknown): v is SpectraSheet => SPECTRA_SHEETS.some(([id]) => id === v);

export function readSpectraSheet(): SpectraSheet {
  if (current === null) {
    try {
      const saved = window.localStorage.getItem(SHEET_KEY);
      current = isSpectraSheet(saved) ? saved : "window";
    } catch {
      current = "window";
    }
  }
  return current;
}

export function setSpectraSheet(sheet: SpectraSheet): void {
  current = sheet;
  try {
    window.localStorage.setItem(SHEET_KEY, sheet);
  } catch {
    // Private mode: the choice lasts for this session.
  }
  window.dispatchEvent(new Event(SHEET_EVENT));
}

export function onSpectraSheet(changed: () => void): () => void {
  window.addEventListener(SHEET_EVENT, changed);
  return () => window.removeEventListener(SHEET_EVENT, changed);
}

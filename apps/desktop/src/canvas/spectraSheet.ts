import { LOOK_SHOWN, readShown, writeShown } from "../copyLook";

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

const SHEET_EVENT = "bondsmith:spectra-sheet";
/** Only where nothing can be stored: the choice lasts for this session. */
let unstored: SpectraSheet = "window";

export const isSpectraSheet = (v: unknown): v is SpectraSheet => SPECTRA_SHEETS.some(([id]) => id === v);

export function readSpectraSheet(): SpectraSheet {
  try {
    const saved = readShown("sheet");
    return isSpectraSheet(saved) ? saved : unstored;
  } catch {
    return unstored;
  }
}

export function setSpectraSheet(sheet: SpectraSheet): void {
  try {
    writeShown("sheet", sheet);
  } catch {
    unstored = sheet;
  }
  window.dispatchEvent(new Event(SHEET_EVENT));
}

export function onSpectraSheet(changed: () => void): () => void {
  for (const event of [SHEET_EVENT, LOOK_SHOWN]) window.addEventListener(event, changed);
  return () => {
    for (const event of [SHEET_EVENT, LOOK_SHOWN]) window.removeEventListener(event, changed);
  };
}

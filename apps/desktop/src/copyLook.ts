import { useEffect, useState } from "react";

/**
 * The look of figures: saved and copied pictures. Once saved from any spectrum it is used for every picture, while the
 * screen keeps its own settings. It belongs to the program, not to a file.
 */
const KEY = "bondsmith.spectra.figureLook.v1";
const CHANGED = "bondsmith:spectra-figure-look";
const DISPLAY_KEY = "bondsmith.spectra.displayPrefs.v1";
const SHEET_KEY = "bondsmith.spectra.sheet.v1";
const KEYS = { display: DISPLAY_KEY, sheet: SHEET_KEY } as const;
type Part = keyof typeof KEYS;

interface Stored {
  readonly on: boolean;
  /** The settings as they were stored for the screen, as JSON. */
  readonly display?: string;
  /** The size of the sheet of a 1D spectrum. */
  readonly sheet?: string;
}

function read(): Stored {
  try {
    const s = JSON.parse(window.localStorage.getItem(KEY) ?? "null") as Partial<Stored> | null;
    const text = (v: unknown): string | undefined => (typeof v === "string" ? v : undefined);
    return { on: s?.on === true, display: text(s?.display), sheet: text(s?.sheet) };
  } catch {
    return { on: false };
  }
}

function write(next: Stored): void {
  try {
    window.localStorage.setItem(KEY, JSON.stringify(next));
  } catch {
    return;
  }
  window.dispatchEvent(new Event(CHANGED));
}

/** Keeps what is set for the screen now as the look of copies, and turns it on. */
export function saveCopyLook(): void {
  const now = (key: string): string => window.localStorage.getItem(key) ?? "{}";
  write({ on: true, display: now(DISPLAY_KEY), sheet: window.localStorage.getItem(SHEET_KEY) ?? "window" });
}

export function setCopyLook(on: boolean): void {
  const s = read();
  if (on && s.display === undefined) saveCopyLook();
  else write({ ...s, on });
}

/** The saved settings as JSON, or `null` when copies look like the screen. */
export function copyLook(): { readonly display: string; readonly sheet?: string } | null {
  const s = read();
  return s.on && s.display !== undefined ? { display: s.display, sheet: s.sheet } : null;
}

/** While `true` the screen shows the saved settings, and changes of the display go into them. */
let viewing = false;
/** The screen is to read its settings again. */
export const LOOK_SHOWN = "bondsmith:spectra-look-shown";

export function viewCopyLook(on: boolean): void {
  if (on && read().display === undefined) return;
  viewing = on;
  window.dispatchEvent(new Event(CHANGED));
  window.dispatchEvent(new Event(LOOK_SHOWN));
}

export const viewingCopyLook = (): boolean => viewing;

/** The saved settings become those of the screen. */
export function applyCopyLook(): void {
  const s = read();
  if (s.display === undefined) return;
  try {
    window.localStorage.setItem(DISPLAY_KEY, s.display);
    if (s.sheet !== undefined) window.localStorage.setItem(SHEET_KEY, s.sheet);
  } catch {
    return;
  }
  viewCopyLook(false);
}

/** What the screen shows now: its own settings, or the saved ones while they are viewed. */
export function readShown(part: Part): string | null {
  const saved = viewing ? read()[part] : undefined;
  return saved ?? window.localStorage.getItem(KEYS[part]);
}

export function writeShown(part: Part, value: string): void {
  if (viewing) write({ ...read(), [part]: value });
  else window.localStorage.setItem(KEYS[part], value);
}

export function useCopyLook(): { readonly on: boolean; readonly saved: boolean; readonly viewing: boolean } {
  const [state, setState] = useState(read);
  useEffect(() => {
    const again = (): void => setState({ ...read() });
    window.addEventListener(CHANGED, again);
    return () => window.removeEventListener(CHANGED, again);
  }, []);
  return { on: state.on, saved: state.display !== undefined, viewing };
}

import { useEffect, useState } from "react";

export const INTEGRAL_DECIMALS = [0, 1, 2, 3] as const;
export type IntegralDecimals = (typeof INTEGRAL_DECIMALS)[number];

export const SPECTRA_DISPLAY_PREFS_KEY = "bondsmith.spectra.displayPrefs.v1";
/** The display settings of the spectrum were changed. */
export const DISPLAY_SAVED = "bondsmith:spectra-display-saved";

export const asIntegralDecimals = (v: unknown): IntegralDecimals => INTEGRAL_DECIMALS.find((d) => d === v) ?? 1;

/** An integral as it is written everywhere: never "-0.0". */
export const integralText = (h: number, decimals: number): string => h.toFixed(decimals).replace(/^-(0(?:\.0+)?)$/, "$1");

function read(): IntegralDecimals {
  try {
    const saved = window.localStorage.getItem(SPECTRA_DISPLAY_PREFS_KEY);
    return asIntegralDecimals((JSON.parse(saved ?? "null") as { integralDecimals?: unknown } | null)?.integralDecimals);
  } catch {
    return 1;
  }
}

/** The decimals set for the spectrum, for the lists beside it. */
export function useIntegralDecimals(): IntegralDecimals {
  const [decimals, setDecimals] = useState(read);
  useEffect(() => {
    const again = (): void => setDecimals(read());
    window.addEventListener(DISPLAY_SAVED, again);
    return () => window.removeEventListener(DISPLAY_SAVED, again);
  }, []);
  return decimals;
}

import { useEffect, useState } from "react";
import { LOOK_SHOWN, readShown } from "./copyLook";

export const INTEGRAL_DECIMALS = [0, 1, 2, 3] as const;
export type IntegralDecimals = (typeof INTEGRAL_DECIMALS)[number];

/** The display settings of the spectrum were changed. */
export const DISPLAY_SAVED = "bondsmith:spectra-display-saved";

export const asIntegralDecimals = (v: unknown): IntegralDecimals => INTEGRAL_DECIMALS.find((d) => d === v) ?? 1;

/** An integral as it is written everywhere: never "-0.0". */
export const integralText = (h: number, decimals: number): string => h.toFixed(decimals).replace(/^-(0(?:\.0+)?)$/, "$1");

function read(): IntegralDecimals {
  try {
    return asIntegralDecimals((JSON.parse(readShown("display") ?? "null") as { integralDecimals?: unknown } | null)?.integralDecimals);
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
    window.addEventListener(LOOK_SHOWN, again);
    return () => {
      window.removeEventListener(DISPLAY_SAVED, again);
      window.removeEventListener(LOOK_SHOWN, again);
    };
  }, []);
  return decimals;
}

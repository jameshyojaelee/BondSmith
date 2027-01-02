import type { SpectrumOpenOptions } from "./ipc/client";

/** The steps a Bruker FID goes through when it is opened: command, name, example, numbers it takes. */
export const OPEN_STEPS: readonly (readonly [string, string, string, number])[] = [
  ["lb", "Line broadening, Hz (no number: usual for the nucleus)", "lb", 1],
  ["gm", "Gaussian window: LB, GB", "gm -1 0.2", 2],
  ["qsin", "Squared sine window: SSB", "qsin 2", 1],
  ["sinm", "Sine window: SSB", "sinm 2", 1],
  ["zf", "Zero-fill: 1, 2, 4 or 8 times", "zf 2", 1],
  ["ft", "Fourier transform", "ft", 0],
  ["apk", "Automatic phase", "apk", 0],
  ["abs", "Baseline (arPLS)", "abs", 0],
  ["sref", "Reference to the solvent", "sref", 0],
  ["pp", "Pick the peaks", "pp", 0],
  ["int", "Integrate", "int", 0],
];

export const DEFAULT_OPEN_STEPS: readonly string[] = ["lb", "ft", "apk", "abs", "sref"];

export function describeOpenStep(step: string): { readonly name: string; readonly ok: boolean } {
  const [verb = "", ...args] = step.trim().toLowerCase().split(/\s+/);
  const known = OPEN_STEPS.find(([v]) => v === verb);
  if (!known) return { name: verb ? `Unknown command "${verb}"` : "Empty step", ok: false };
  const ok =
    args.length <= known[3] &&
    args.every((a) => Number.isFinite(Number(a))) &&
    (verb !== "zf" || ["1", "2", "4", "8"].includes(args[0] ?? "")) &&
    (verb !== "lb" || !args[0] || (Number(args[0]) >= 0 && Number(args[0]) <= 50)) &&
    (verb !== "gm" || args.length === 2);
  return { name: known[1], ok };
}

/** The list that does the same as the boxes. */
export function stepsFromBoxes(o: Partial<SpectrumOpenOptions>): string[] {
  const zf = Number(o.zeroFill);
  return [
    ...(o.lineBroadening === false ? [] : ["lb"]),
    ...([1, 2, 4].includes(zf) ? [`zf ${zf}`] : []),
    "ft",
    ...(o.autoPhase === false ? [] : ["apk"]),
    ...(o.baseline === false ? [] : ["abs"]),
    ...(o.solventReference === false ? [] : ["sref"]),
  ];
}
